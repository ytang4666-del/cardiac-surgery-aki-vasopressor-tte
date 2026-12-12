"""Local SICdb release to V10 pre-canonical clone replay without writing restricted rows."""
import os
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, SIC_PROJECT, check_frozen_inputs
from run_sicdb_audit import RAW


def main():
    check_frozen_inputs()
    os.environ['SICDB_RAW_DIR']=str(RAW)
    import s0_feasibility
    s0_feasibility.SICDB_RAW_DIR=RAW
    from s1_2_outcome_assignment_repair import build_inputs,build_clones,build_assignment_panel
    manifest={}
    for line in (RAW/'SHA256SUMS.txt').read_text().splitlines():
        parts=line.split(maxsplit=1)
        if len(parts)==2:
            manifest[parts[1].lstrip('*')]=parts[0]
    from s2_frozen_effect_estimation import sha256_file
    for name in ['cases.csv.gz','medication.csv.gz','data_float_h.csv.gz','laboratory.csv.gz']:
        assert manifest[name]==sha256_file(RAW/name)
    _,_,_,_,pressor,maps,signals,decisions,_=build_inputs()
    clones=build_clones(decisions,pressor,maps,signals)
    panel=build_assignment_panel(clones)
    src=SIC_PROJECT/'outputs/phaseS1_2_outcome_assignment_repair'
    reference=pd.read_csv(src/'S12_05_clone_level_dataset.csv')
    z=clones.merge(reference,on='clone_id',suffixes=('_local','_frozen'),validate='one_to_one')
    assert len(z)==len(reference)==456==len(clones)
    columns=['decision_time','renal_event_time','death_time','alive_discharge_time','assignment_stop_time',
             'terminal_time','first_rescued_escalation_time','first_unrescued_escalation_time',
             'target_deviation_time','administrative_end_time']
    rows=[]
    for col in columns:
        match=np.isclose(z[col+'_local'],z[col+'_frozen'],rtol=0,atol=1e-6,equal_nan=True)
        rows.append(dict(comparison=col,compared_rows=len(match),rows_matching=int(match.sum()),
                         mismatch=len(match)-int(match.sum())))
    for col in ['terminal_type','assignment_status','artificial_censored','common_safety_branch']:
        match=z[col+'_local'].fillna('').eq(z[col+'_frozen'].fillna(''))
        rows.append(dict(comparison=col,compared_rows=len(match),rows_matching=int(match.sum()),
                         mismatch=len(match)-int(match.sum())))
    s=pd.read_csv(src/'S12_10_assignment_panel.csv')
    keys=['clone_id','interval_start','interval_end','row_type']
    h=panel.merge(s,on=keys,how='outer',indicator=True,validate='one_to_one')
    n=h._merge.eq('both').sum()
    rows.append(dict(comparison='assignment_panel_boundary_keys',compared_rows=len(h),rows_matching=n,
                     mismatch=len(h)-n))
    from s1_3_canonical_assignment_contract import canonicalize_clones,build_canonical_assignment_panel
    inputs=clones.assign(database='SICdb',strategy=clones.assigned_strategy,
                         renal_event_time=clones.first_primary_renal_event_time_7d_full)
    tracked=canonicalize_clones(inputs)
    canonical=build_canonical_assignment_panel(tracked)
    archived=pd.read_csv(SIC_PROJECT/'outputs/phaseS1_3r1_terminal_truncation_repair/S13_04_canonical_assignment_panel_sicdb.csv')
    keys=['clone_id','assignment_hour','row_start','row_end','row_type','row_type_order']
    matched=canonical.merge(archived,on=keys,how='outer',indicator=True,validate='one_to_one')
    good=matched._merge.eq('both')&matched.terminal_event_x.eq(matched.terminal_event_y)&matched.artificial_censor_next_x.eq(matched.artificial_censor_next_y)
    rows.append(dict(comparison='s13_canonical_assignment_and_event_flags',compared_rows=len(matched),
                     rows_matching=int(good.sum()),mismatch=int((~good).sum())))
    result=pd.DataFrame(rows)
    result.to_csv(HERE/'sicdb_raw_clone_replay_aggregate.csv',index=False)
    print(result.to_string(index=False),flush=True)
    assert result.mismatch.eq(0).all()


if __name__=='__main__':
    main()

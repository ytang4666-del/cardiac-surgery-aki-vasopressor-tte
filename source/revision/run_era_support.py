"""Describe supported era strata and measure empirical support for separation at h6."""
import numpy as np
import pandas as pd

from run_mimic_audit import HERE, ROOT, SIC_PROJECT, check_frozen_inputs, estimator
from run_sicdb_audit import RAW


def main():
    check_frozen_inputs()
    inputs=estimator.load_inputs()
    all_clones=inputs['clones']
    kept=all_clones[~all_clones.artificial_censor.eq(1)&
                    (all_clones.assignment_stop_time>=all_clones.decision_time+6*3600-1e-6)]
    maca=pd.read_csv(ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv',
                    usecols=['trial_id','h6_neq_dose','decision_neq_dose']).drop_duplicates()
    assert maca.trial_id.nunique()==len(maca)==2278
    maca=maca.assign(dose_ratio=maca.h6_neq_dose/maca.decision_neq_dose, database='MIMIC')
    # For SICdb obtain the h6 ratio from the recorded treatment intervals, not the
    # lagged censoring predictors. Agent exposure calculations retain the frozen
    # source strategy and round neither doses nor ratios.
    import os
    os.environ['SICDB_RAW_DIR']=str(RAW)
    import s0_feasibility
    from s1_exact_clone_censor import dose_at_case
    s0_feasibility.SICDB_RAW_DIR=RAW
    sic=all_clones[all_clones.database.eq('SICdb')]
    cases=pd.read_csv(RAW/'cases.csv.gz',usecols=['CaseID','WeightOnAdmission','ICUOffset'])
    cases=cases[cases.CaseID.isin(sic.CaseID)]
    meds,_,_=s0_feasibility.load_pressor_intervals(cases)
    groups={key:g for key,g in meds.groupby('CaseID')}
    d=pd.read_csv(SIC_PROJECT/'outputs/phaseS1_2_outcome_assignment_repair/S12_04_eligible_decision_rows.csv',
                  usecols=['trial_id','CaseID','decision_t_icu','decision_total_neq'])
    d['dose_ratio']=[dose_at_case(groups[r.CaseID],r.decision_t_icu+6*3600)/r.decision_total_neq
                      for r in d.itertuples(index=False)]
    e=pd.concat([maca[['trial_id','database','dose_ratio']],d[['trial_id','dose_ratio']].assign(database='SICdb')])
    merged=kept.merge(e,on=['database','trial_id'],validate='many_to_one')
    rows=[]
    # A candidate stringent split is A <=50%, B >=100% at h6.
    for (db,arm),g in merged.groupby(['database','strategy']):
        ratio=g.dose_ratio.fillna(0)
        narrow=ratio.le(.50+1e-9) if arm==estimator.STRATEGY_A else ratio.ge(1.-1e-9)
        selected=g.loc[narrow]
        rows.append(dict(database=db,strategy=arm,completed_h6_without_artificial_censoring=len(g),
                         patients_completing_h6=g.PatientID.nunique(),currently_off_at_h6=int(ratio.eq(0).sum()),
                         narrower_h6_threshold='A <=50% or B >=100% by arm',decisions_supported=len(selected),
                         patients_supported=selected.PatientID.nunique(),missing_h6_dose_or_no_active_infusion=int(g.dose_ratio.isna().sum())))
    summary=pd.DataFrame(rows)
    summary.to_csv(HERE/'narrower_strategy_feasibility_aggregate.csv',index=False)
    print(summary.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

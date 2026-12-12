"""Reconstruct the exact decision screening waterfall and local SICdb eligibility."""
from collections import Counter
import os
import pandas as pd
from run_mimic_audit import HERE, ROOT, check_frozen_inputs, estimator
from run_sicdb_audit import RAW


def mimic_flow(clones):
    path=ROOT/'output/csa_aki_deresus_phase0_5_r3_final_rescue_timing_20260925/15_decision_eligibility.csv'
    d=pd.read_csv(path)
    for col in ['decision_time','outtime','deathtime']:
        d[col]=pd.to_datetime(d[col],errors='coerce')
    masks=[
        ('active_low_dose_NEq',d.decision_neq_dose.gt(0)&d.decision_neq_dose.le(.20)),
        ('established_support_3h',d.established_support_ge3h.eq(1)),
        ('MAP_recorded_and_min_at_least_65',d.map_n_prev1h.ge(1)&d.map_min_prev1h.ge(65)),
        ('no_exclusionary_MCS',d.active_non_iabp_mcs_at_decision.eq(0)),
        ('no_stage2plus',d.stage2plus_before_decision.eq(0)),
        ('no_RRT',d.rrt_before_decision.eq(0)),
        ('alive',d.deathtime.isna()|d.deathtime.gt(d.decision_time)),
        ('before_ICU_exit',d.outtime.gt(d.decision_time)),
    ]
    selected=pd.Series(True,index=d.index)
    rows=[dict(database='MIMIC',gate='candidate_grid',decisions=len(d),patients=d.subject_id.nunique())]
    before=len(d)
    for name,passed in masks:
        selected &= passed
        n=int(selected.sum())
        rows.append(dict(database='MIMIC',gate=name,decisions=n,
                         decisions_excluded_at_step=before-n,patients=d.loc[selected,'subject_id'].nunique()))
        before=n
    assert selected.equals(d.phase05r3_eligible_decision.eq(1))
    d['trial_id']=d.stay_id.astype(str)+'_aki_h'+d.decision_hour_after_aki.astype(str)
    canonical=set(clones[clones.database.eq('MIMIC')].trial_id)
    here=set(d.loc[selected,'trial_id'])
    assert canonical==here,'V10 and archived eligibility decisions differ'
    return rows


def sicdb_flow(clones):
    os.environ['SICDB_RAW_DIR']=str(RAW)
    import s0_feasibility as source
    from s0_2_harmonized_pressor_gate import (CRRT_IDS,ECMO_IDS,active_signal,dose_at,first_signal_time,
                                                    load_hourly_signal_entries,support_covers_window)
    source.SICDB_RAW_DIR=RAW
    cases=source.read_member_csv(source.REQUIRED_MEMBERS['cases'])
    cardiac,_,_=source.build_cardiac_cohort(cases)
    scr=source.load_creatinine_labs(cardiac)
    cohort,_,_=source.build_aki(cardiac,scr)
    s=cohort[cohort.stage1_csa_aki]
    meds,_,_=source.load_pressor_intervals(s)
    map_entries,_,_=source.load_map_entries(s)
    signals=load_hourly_signal_entries(s,CRRT_IDS|ECMO_IDS)
    m=meds.groupby('CaseID')
    selected=[]
    groups={}
    order=['candidate_grid','before_case_end_legacy','no_stage2plus','no_RRT',
           'no_active_ECMO','active_low_dose_NEq','established_support_3h','MAP_recorded_and_min_at_least_65']
    for name in order:
        groups[name]=[0,set()]
    for r in s.itertuples(index=False):
        cid=int(r.CaseID)
        span=m.get_group(cid) if cid in m.groups else None
        for h in range(13):
            t=float(r.aki_onset_t_icu)+3600*h
            groups['candidate_grid'][0]+=1
            groups['candidate_grid'][1].add(r.PatientID)
            first_rrt=first_signal_time(signals,cid,CRRT_IDS)
            mr=source.prior_hour_map_min(map_entries,cid,t)
            v=dose_at(m,cid,t)
            checks=[pd.isna(r.TimeOfStay) or t<r.TimeOfStay,
                    pd.isna(r.first_stage2plus_t_icu) or t<r.first_stage2plus_t_icu,
                    pd.isna(first_rrt) or t<first_rrt,
                    not active_signal(signals,cid,t,ECMO_IDS),0<v<=.20,
                    support_covers_window(span,t-10800,t),
                    pd.notna(mr) and mr>=65]
            for state,passed in zip(order[1:],checks):
                if not passed:
                    break
                groups[state][0]+=1
                groups[state][1].add(r.PatientID)
            if all(checks):
                selected.append(f'SICDBS12_C{cid}_H{h}')
    canonical=set(clones[clones.database.eq('SICdb')].trial_id)
    ledger=[]
    earlier=None
    for name in order:
        n,people=groups[name]
        ledger.append(dict(database='SICdb',gate=name,decisions=n,
                           decisions_excluded_at_step=earlier-n if earlier is not None else None,patients=len(people)))
        earlier=n
    agreement=pd.DataFrame([dict(database='SICdb',reconstructed=len(selected),count_frozen=len(canonical),
                                 replay_only=len(set(selected)-canonical),frozen_only=len(canonical-set(selected)))])
    agreement.to_csv(HERE/'sicdb_screening_replay_agreement_aggregate.csv',index=False)
    if set(selected)!=canonical:
        print('SICdb replay differs from frozen final cohort',agreement.to_string(index=False),flush=True)
        return []
    return ledger


def main():
    check_frozen_inputs()
    clones=estimator.load_inputs()['clones']
    mimic=mimic_flow(clones)
    pd.DataFrame(mimic).to_csv(HERE/'mimic_exact_decision_screening_aggregate.csv',index=False)
    print(pd.DataFrame(mimic).to_string(index=False),flush=True)
    sic=sicdb_flow(clones)
    if sic:
        pd.DataFrame(sic).to_csv(HERE/'sicdb_exact_decision_screening_aggregate.csv',index=False)
        print(pd.DataFrame(sic).to_string(index=False),flush=True)


if __name__=='__main__':
    main()

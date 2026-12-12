"""Feasibility of stratified estimates, and an exact replay of the V10 censoring reasons."""
from pathlib import Path
import os
import pandas as pd
from run_mimic_audit import HERE, ROOT, SIC_PROJECT, check_frozen_inputs, estimator
from run_mimic_drug_composition import mimic, sicdb, PRIMARY_AGENTS
from run_clinical_baseline import sicdb as sicdb_baseline
from run_sicdb_audit import RAW


def main():
    check_frozen_inputs()
    inputs=estimator.load_inputs()
    outcomes=inputs['clones']
    by=outcomes[['clone_id','PatientID','trial_id','database','strategy','decision_time','terminal_time','artificial_censor','common_safety_branch','common_safety_reason']].copy()
    a=inputs['assignment'].loc[lambda d:d.artificial_censor_next.eq(1),
                               ['clone_id','assignment_hour','artificial_censor_reason']]
    linked=by[by.artificial_censor.eq(1)].merge(a,on='clone_id',validate='one_to_one')
    assert len(linked)==int(by.artificial_censor.sum())
    agg=linked.groupby(['database','strategy','assignment_hour','artificial_censor_reason'],as_index=False).agg(
            clones=('clone_id','size'),patients=('PatientID','nunique'))
    agg.to_csv(HERE/'artificial_censoring_by_boundary_aggregate.csv',index=False)
    safe=by[by.common_safety_branch.eq(1)].groupby(['database','strategy','common_safety_reason'],
          dropna=False,as_index=False).agg(clones=('clone_id','size'),patients=('PatientID','nunique'))
    safe.to_csv(HERE/'common_safety_events_aggregate.csv',index=False)

    scopes=[]
    for db in ['MIMIC','SICdb']:
        c=outcomes[outcomes.database.eq(db)]
        src,labels,agents=mimic() if db=='MIMIC' else sicdb(c)
        ne=next(code for code,label in labels.items() if label=='norepinephrine')
        trials=c[c.strategy.eq(estimator.STRATEGY_A)][['trial_id','CaseID','decision_time']]
        med=trials.merge(src,on='CaseID')
        entry=med[med.start.le(med.decision_time)&med.stop.gt(med.decision_time)&med.drug.isin(agents)]
        ne_entry=set(entry.loc[entry.drug.eq(ne),'trial_id'])-set(entry.loc[entry.drug.ne(ne),'trial_id'])
        no_extra=~med.drug.eq(ne)&med.drug.isin(agents)&med.start.lt(med.decision_time+21600)&med.stop.gt(med.decision_time)
        ne_full=ne_entry-set(med.loc[no_extra,'trial_id'])
        # The future-exposure screen informs feasibility only and must not select the analysis cohort.
        scopes.append(c.assign(support='NE-only at T0',selected=c.trial_id.isin(ne_entry)))
        scopes.append(c.assign(support='NE-only at T0 with no other mapped pressor over next 6h',
                               selected=c.trial_id.isin(ne_full)))
    sic=sicdb_baseline()
    c=outcomes[outcomes.database.eq('SICdb')].merge(sic[['CaseID','AdmissionYear']],on='CaseID',validate='many_to_one')
    for era in sorted(c.AdmissionYear.unique()):
        scopes.append(c.assign(support=f'SICdb admission year {era}',selected=c.AdmissionYear.eq(era)))
    all_scope=pd.concat(scopes,ignore_index=True)
    result=[]
    for (db,designation,strategy),g in all_scope.groupby(['database','support','strategy']):
        s=g[g.selected]
        h6=s[s.assignment_stop_time.ge(s.decision_time+21600-1e-6)&s.artificial_censor.eq(0)]
        result.append(dict(database=db,label=designation,strategy=strategy,
                           patients=s.PatientID.nunique(),decisions=s.trial_id.nunique(),
                           patients_compatible_through_h6=h6.PatientID.nunique(),
                           decisions_compatible_through_h6=h6.trial_id.nunique()))
    pd.DataFrame(result).to_csv(HERE/'subgroup_support_aggregate.csv',index=False)
    print('V10 censoring causes matched',len(linked),'clones',flush=True)


if __name__=='__main__':
    main()

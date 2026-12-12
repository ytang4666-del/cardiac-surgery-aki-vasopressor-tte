"""Aggregate weight support and strategy status without exporting trial identifiers."""
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, check_frozen_inputs, estimator


def main():
    check_frozen_inputs()
    data=estimator.load_inputs()
    final=estimator.apply_truncation(data['final'].assign(bootstrap_weight=1.0),'1_99')
    retained=final[final.retained_uncensored_clone.eq(1)].copy()
    weight='final_stabilized_ipcw_truncated_1_99'
    summary=[]
    for (database,strategy),group in retained.groupby(['database','strategy']):
        w=group.groupby('subject_id')[weight].sum().sort_values(ascending=False)
        summary.append({'database':database,'strategy':strategy,'retained_decisions':len(group),
                        'unique_retained_patients':len(w),'patient_effective_sample_size':estimator.ess(w),
                        'decision_effective_sample_size':estimator.ess(group[weight]),
                        'fraction_from_top_5_patients':float(w.iloc[:5].sum()/w.sum()),
                        'fraction_from_top_10_patients':float(w.iloc[:10].sum()/w.sum())})
    out=pd.DataFrame(summary)
    out.to_csv(HERE/'weight_concentration_aggregate.csv',index=False)
    print(out.to_string(index=False),flush=True)
    frame=data['clones'].copy()
    frame['time_to_stop_h']=(frame.assignment_stop_time-frame.decision_time)/3600
    diagnosis=[]
    for db,g in frame.groupby('database'):
        for h in range(1,7):
            early_exit=g.assignment_status.isin(['entered_common_safety_branch','terminal_before_strategy_resolution']) & g.time_to_stop_h.le(h)
            compatible=(~g.artificial_censor.eq(1)|g.time_to_stop_h.gt(h))&~early_exit
            paired=g[['trial_id','strategy']].assign(compatible=compatible,early_exit=early_exit).pivot(index='trial_id',columns='strategy',values=['compatible','early_exit'])
            excluded=paired.early_exit.any(axis=1)
            n=paired.compatible.sum(axis=1)
            diagnosis.append({'database':db,'hour':h,'original_decisions':len(paired),'early_outcome_or_safety_exit_in_either_clone':int(excluded.sum()),
                              'both_compatible':int((~excluded&n.eq(2)).sum()),
                              'only_A_compatible':int((~excluded&n.eq(1)&paired.compatible[estimator.STRATEGY_A]).sum()),
                              'only_B_compatible':int((~excluded&n.eq(1)&paired.compatible[estimator.STRATEGY_B]).sum()),
                              'neither_compatible':int((~excluded&n.eq(0)).sum())})
    diagnostic=pd.DataFrame(diagnosis)
    assert diagnostic.iloc[:,3:].sum(axis=1).eq(diagnostic.original_decisions).all()
    diagnostic.to_csv(HERE/'sequential_compatibility_aggregate.csv',index=False)
    print(diagnostic.to_string(index=False),flush=True)
    base,_,_,_,_=estimator.run_point_analysis(data,estimator.AnalysisConfig('v10_archived'))
    new,_,_,_,_=estimator.run_point_analysis(data,estimator.AnalysisConfig('v10_refit'),refit=True)
    out=base[['database','risk_difference']].merge(new[['database','risk_difference']],on='database',suffixes=('_archived','_refit'))
    out['refit_minus_archived']=out.risk_difference_refit-out.risk_difference_archived
    out.to_csv(HERE/'v10_refit_crosscheck.csv',index=False)
    print(out.to_string(index=False),flush=True)

if __name__=='__main__':
    main()

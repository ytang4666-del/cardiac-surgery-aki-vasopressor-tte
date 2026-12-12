"""Conditional descriptive intervals for matched-clock physiology in the local risk sets."""
from pathlib import Path
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, SIC_PROJECT, check_frozen_inputs, estimator

SEED=20261206


def estimate_subsets(frame, measures):
    rng=np.random.default_rng(SEED)
    for (db,hour),group in frame.groupby(['database','hour']):
        patients=sorted(group.subject_id.unique())
        counts=rng.multinomial(len(patients),np.repeat(1/len(patients),len(patients)),size=1000)
        count_labels=pd.Index(patients)
        for label,value,weight in measures:
            results=[]
            for arm in [estimator.STRATEGY_A,estimator.STRATEGY_B]:
                v=group[group.strategy.eq(arm)&group[value].notna()&group[weight].gt(0)].copy()
                assert not v.trial_id.duplicated().any()
                v['weighted']=v[value]*v[weight]
                values=v.groupby('subject_id')[[weight,'weighted']].sum().reindex(count_labels,fill_value=0)
                denominator=counts@values[weight].to_numpy()
                numerator=counts@values.weighted.to_numpy()
                draws=np.divide(numerator,denominator,out=np.full_like(numerator,np.nan),where=denominator>0)
                point=v.weighted.sum()/v[weight].sum() if not v.empty else np.nan
                results.append((len(v),v.subject_id.nunique(),point,draws))
            a,b=results
            diffs=a[3]-b[3]
            diffs=diffs[np.isfinite(diffs)]
            if len(diffs):
                lo,hi=np.quantile(diffs,[.025,.975])
            else:
                lo=hi=np.nan
            yield dict(database=db,hour=hour,measure=label,A_decisions=a[0],B_decisions=b[0],
                       A_patients=a[1],B_patients=b[1],A=a[2],B=b[2],A_minus_B=a[2]-b[2],
                       ci_low=lo,ci_high=hi,valid_draws=len(diffs),
                       conditional_fixed_fitted_weight_interval=True)


def main():
    check_frozen_inputs()
    out=SIC_PROJECT/'outputs/phaseS4r1_time_local_mechanistic_support'
    interval=pd.read_csv(out/'S4r1_03_time_local_interval_exposure_panel.csv')
    interval=interval.rename(columns={'assignment_hour':'hour'})
    for threshold in [65,60]:
        interval[f'map_lt{threshold}']=np.where(interval.prior_map_min.notna(),
                                               interval.prior_map_min.lt(threshold).astype(float),np.nan)
    measures=[('absolute_NEq','neq_at_row_start','interval_weight'),
              ('relative_NEq','neq_ratio','interval_weight'),
              ('prior_hour_MAP_lt65','map_lt65','point_weight'),
              ('prior_hour_MAP_lt60','map_lt60','point_weight')]
    evidence=list(estimate_subsets(interval,measures))
    locked=SIC_PROJECT/'outputs/phaseS4c_r1b_stable_cvp_sensitivity'
    subset=pd.read_csv(locked/'S4Cr1b_02_stable_cvp_mpp_trajectory.csv')
    subset.to_csv(HERE/'cvp_mpp_descriptive_denominators_aggregate.csv',index=False)
    result=pd.DataFrame(evidence)
    result.to_csv(HERE/'time_local_physiology_intervals_aggregate.csv',index=False)
    print('Physiology interval and denominator rows',len(result),len(subset),flush=True)


if __name__=='__main__':
    main()

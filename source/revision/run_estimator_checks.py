"""Check stored covariate timing and Aalen–Johansen event-time tolerance."""
import time
from unittest.mock import patch
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, check_frozen_inputs, estimator


def check_event_time_matching(segments):
    exact_isclose = np.isclose
    expected_times = ('renal','death','alive_discharge')
    rows=[]
    for (database, strategy), data in segments.groupby(['database','strategy']):
        endpoints=data.loc[data.event_cause.isin(expected_times),'end'].to_numpy()
        distinct=np.unique(endpoints)
        tolerance=1e-8+1e-5*np.abs(distinct)
        left=np.searchsorted(distinct,distinct-tolerance,side='left')
        right=np.searchsorted(distinct,distinct+tolerance,side='right')
        risk, original=estimator.weighted_aj(data,strategy)
        with patch.object(estimator.np,'isclose',lambda a,b,**kwargs:exact_isclose(a,b,rtol=0,atol=1e-8)):
            exact_risk, exact=estimator.weighted_aj(data,strategy)
        rows.append({'database':database,'strategy':strategy,'distinct_event_times':len(distinct),
                     'distinct_times_with_another_event_inside_default_tolerance':int(((right-left)>1).sum()),
                     'archived_renal_risk':risk,'exact_with_1e_8_hour_absolute_tolerance_renal_risk':exact_risk,
                     'archived_death_cif':original.death_cif.iloc[-1],'exact_death_cif':exact.death_cif.iloc[-1],
                     'archived_discharge_cif':original.alive_discharge_cif.iloc[-1],'exact_discharge_cif':exact.alive_discharge_cif.iloc[-1]})
    return pd.DataFrame(rows)


def main():
    check_frozen_inputs()
    inputs=estimator.load_inputs()
    _,_,segments,_,_=estimator.run_point_analysis(inputs,estimator.AnalysisConfig('frozen'))
    result=check_event_time_matching(segments)
    print(result.to_string(index=False),flush=True)
    result.to_csv(HERE/'event_time_tolerance_aggregate.csv',index=False)
    r=inputs['risk'].copy()
    r['lag_missing']=r.lagged_neq_source_time.isna()
    r['lag_future']=r.lagged_neq_source_time.gt(r.row_start)
    r['lag_same']=r.lagged_neq_source_time.eq(r.row_start)
    r['same_non_baseline']=r.lag_same & (~r.model_state.eq('risk_h0')|r.lagged_neq_source_time.ne(r.decision_time)|r.lagged_neq_ratio.ne(1.0))
    agg=r.groupby(['database','strategy']).agg(risk_rows=('row_start','size'),lag_missing=('lag_missing','sum'),lag_future=('lag_future','sum'),lag_same=('lag_same','sum'),same_non_baseline=('same_non_baseline','sum')).reset_index()
    print(agg.to_string(index=False),flush=True)
    agg.to_csv(HERE/'ipcw_lag_timing_aggregate.csv',index=False)
    config=estimator.AnalysisConfig('timing_benchmark',database='MIMIC',bootstrap_target=3,max_attempts=3,seed=20261206)
    start=time.monotonic(); reps,fail=estimator.bootstrap_analysis(inputs,config)
    print('full-refit bootstrap benchmarking',len(reps),'valid',len(fail),'failed',round(time.monotonic()-start,2),'s',flush=True)


if __name__ == '__main__':
    main()

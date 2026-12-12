"""Enumerate V10 risk sets and time-specific patient and decision ESS."""
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, check_frozen_inputs, estimator


def main():
    check_frozen_inputs()
    data=estimator.load_inputs()
    _,curves,segments,_,_=estimator.run_point_analysis(data,estimator.AnalysisConfig('V10'))
    keys=data['clones'][['clone_id','PatientID']]
    d=segments.merge(keys,on='clone_id',validate='many_to_one')
    rows=[]
    for (db,arm),g in d.groupby(['database','strategy']):
        for hour in [0,1,2,3,4,5,6,12,24,48,72,96,120,144,168]:
            r=g[g.start.lt(hour-1e-12)&g.end.ge(hour-1e-12)] if hour else g[g.start.abs().le(1e-12)]
            assert not r.trial_id.duplicated().any()
            rows.append(dict(database=db,strategy=arm,hour=hour,risk_side='left_limit' if hour else 'start',
                            decisions_at_risk=len(r),patients_at_risk=r.PatientID.nunique(),
                            decision_ESS=estimator.ess(r.weight),patient_ESS=estimator.ess(r.groupby('PatientID').weight.sum()),
                            weight_median=r.weight.median(),weight_p99=r.weight.quantile(.99)))
    pd.DataFrame(rows).to_csv(HERE/'risk_set_support_by_time_aggregate.csv',index=False)
    dense=[]
    for (db,arm),g in curves.groupby(['database','strategy']):
        g=g.sort_values('time_hours')
        grid=np.arange(169)
        a=g.iloc[np.searchsorted(g.time_hours,grid,side='right')-1].copy()
        dense.append(a[['database','strategy','renal_cif','death_cif','alive_discharge_cif','survival']].assign(hour=grid))
    pd.concat(dense,ignore_index=True).to_csv(HERE/'hourly_competing_cif_points_aggregate.csv',index=False)
    print('CIF hourly series and 60 time-specific risk set rows written',flush=True)


if __name__=='__main__':
    main()

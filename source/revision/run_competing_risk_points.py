"""Reuse the V10 estimator segments to tabulate first events and support by horizon."""
import pandas as pd
from run_mimic_audit import HERE, check_frozen_inputs, estimator


def main():
    check_frozen_inputs()
    inputs=estimator.load_inputs()
    _, curves, segments, _, _=estimator.run_point_analysis(inputs,estimator.AnalysisConfig('v10_frozen'))
    clones=inputs['clones'][['clone_id','PatientID','trial_id','renal_event_time','terminal_time',
                             'mimic_first_stage2plus_time_7d','mimic_first_new_crrt_time_7d_common']]
    segments=segments.merge(clones[['clone_id','PatientID']],on='clone_id',validate='many_to_one')
    out=[]
    for (database,strategy),s in segments.groupby(['database','strategy']):
        p=curves[curves.database.eq(database)&curves.strategy.eq(strategy)].sort_values('time_hours')
        for hours in (24,72,168):
            # Left-limit risk set, with failures at the horizon still at risk immediately before it.
            risk=s[s.start.lt(hours-1e-12)&s.end.ge(hours-1e-12)]
            assert not risk.clone_id.duplicated().any()
            step=p[p.time_hours.le(hours)].iloc[-1]
            out.append({'database':database,'strategy':strategy,'hours':hours,
                        'patients_at_risk':risk.PatientID.nunique(),'decisions_at_risk':risk.trial_id.nunique(),
                        'decision_effective_sample_size':estimator.ess(risk.weight),
                        'patient_effective_sample_size':estimator.ess(risk.groupby('PatientID').weight.sum()),
                        'renal_CIF':step.renal_cif,'death_CIF':step.death_cif,'live_discharge_CIF':step.alive_discharge_cif,
                        'renal_or_death_CIF':step.renal_cif+step.death_cif})
    out=pd.DataFrame(out)
    out.to_csv(HERE/'competing_risk_timepoints_aggregate.csv',index=False)
    print(out.to_string(index=False),flush=True)

if __name__=='__main__':
    main()

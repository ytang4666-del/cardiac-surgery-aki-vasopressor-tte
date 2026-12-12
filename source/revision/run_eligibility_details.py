"""Audit continued stage-1 eligibility, strict SICdb baseline, and screening bounds."""
import numpy as np
import pandas as pd

from run_mimic_audit import HERE, check_frozen_inputs, estimator, restrict_inputs
from run_observation_components import mimic_labs, sicdb_labs


def main():
    check_frozen_inputs()
    inputs=estimator.load_inputs()
    trials=inputs['clones'].loc[lambda d:d.strategy.eq(estimator.STRATEGY_A)]
    selected=[]
    strict_sic=None
    for database,release in [('MIMIC',mimic_labs()),('SICdb',sicdb_labs())]:
        source={case:g.sort_values('seconds') for case,g in release.groupby('CaseID')}
        d=trials[trials.database.eq(database)]
        historic=[]
        for item in d.itertuples(index=False):
            g=source[item.CaseID]
            before=g[g.seconds.le(item.decision_time)]
            assert not before.empty
            last=before[before.seconds.eq(before.seconds.max())].creatinine.max()
            ref=before.reference.iloc[0]
            below=bool((last-ref<.3-1e-10) and (last<1.5*ref-1e-10))
            historic.append(dict(trial=item.trial_id,patient=item.PatientID,
                                 below_stage_1=below,verified_preop=bool(g.reference_preoperatively_verified.iloc[0])))
        status=pd.DataFrame(historic)
        selected.append(dict(database=database,total_decisions=len(status),
            total_patients=status.patient.nunique(),
            latest_charted_scr_below_fixed_reference_stage1_decisions=int(status.below_stage_1.sum()),
            latest_charted_scr_below_fixed_reference_stage1_patients=status.loc[status.below_stage_1,'patient'].nunique()))
        if database=='SICdb':
            strict_sic=restrict_inputs(inputs,set(status.loc[status.verified_preop,'trial']))
    pd.DataFrame(selected).to_csv(HERE/'ongoing_stage1_eligibility_aggregate.csv',index=False)
    point,_,_,_,fit=estimator.run_point_analysis(strict_sic,estimator.AnalysisConfig(
        'sicdb_verified_preoperative_baseline',database='SICdb'),refit=True)
    assert fit.numerator_converged.all() and fit.denominator_converged.all()
    point=point.assign(patients=strict_sic['clones'].PatientID.nunique(),decisions=strict_sic['clones'].trial_id.nunique())
    point.to_csv(HERE/'sicdb_preoperative_baseline_sensitivity_aggregate.csv',index=False)
    print(pd.DataFrame(selected).to_string(index=False),flush=True)
    print(point.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

"""V10-aligned first-trial, verified-reference, and renal-measurement-delay sensitivity."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import time

import numpy as np
import pandas as pd

from run_mimic_audit import HERE, check_frozen_inputs, estimator, match_labs, restrict_inputs
from run_observation_components import mimic_labs

MODELS = {}
SEED = 20261206
DRAWS = 1000


def initialize(models):
    global MODELS
    MODELS = models


def fit_draws(label, begin, draws):
    inputs, config = MODELS[label]
    output = []
    for attempt, sample in enumerate(draws, begin):
        counts = pd.Series(sample).value_counts().astype(float)
        try:
            point, _, _, _, fit = estimator.run_point_analysis(inputs, config, sample_counts=counts, refit=True)
            result = point.iloc[0]
            rd = result.risk_difference
            if not np.isfinite(rd):
                raise ValueError('non_finite_rd')
            converged = bool(fit.numerator_converged.all() and fit.denominator_converged.all())
            if not converged:
                raise ValueError('model_nonconvergence')
            output.append(dict(attempt=attempt,RD=rd,RR=result.risk_ratio,failure=None))
        except (RuntimeError,ValueError,IndexError) as exc:
            reason = str(exc) if str(exc) in ['non_finite_rd','model_nonconvergence'] else type(exc).__name__
            output.append(dict(attempt=attempt,RD=np.nan,RR=np.nan,failure=reason))
    return label, output


def main():
    check_frozen_inputs()
    inputs = {key: frame[frame.database.eq('MIMIC')].copy()
              for key,frame in estimator.load_inputs().items()}
    checked_cases = mimic_labs().loc[lambda x:x.reference_preoperatively_verified,'CaseID'].unique()
    verified_trials = set(inputs['clones'].loc[inputs['clones'].CaseID.isin(checked_cases),'trial_id'])
    restricted = restrict_inputs(inputs,verified_trials)
    models = {
        'first_eligible_decision':(inputs,estimator.AnalysisConfig('first_eligible_decision',
                                                                  database='MIMIC',first_trial_only=True)),
        'verified_preoperative_reference':(restricted,estimator.AnalysisConfig('verified_preoperative_reference',
                                                                                database='MIMIC')),
    }
    # +1/+2 hours are measured from recorded qualifying SCr, with the original 12 h bound.
    lab = match_labs()
    elapsed = lab['delay_seconds'] + lab['seconds_from_available']
    extra = []
    for hours in [1,2]:
        label = f'qualifying_collection_plus_{hours}h'
        subset = restrict_inputs(inputs,set(lab.loc[elapsed.ge(3600*hours),'trial_id']))
        config = estimator.AnalysisConfig(label,database='MIMIC')
        point, _, _, _, fit = estimator.run_point_analysis(subset,config,refit=True)
        assert fit.numerator_converged.all() and fit.denominator_converged.all()
        row = point.iloc[0].to_dict()
        row.update(analysis=label,patients=subset['clones'].PatientID.nunique(),decisions=subset['clones'].trial_id.nunique())
        extra.append(row)
    pd.DataFrame(extra).to_csv(HERE/'assumed_result_delay_points_aggregate.csv',index=False)
    print('Hypothetical +1 h and +2 h point estimates:',pd.DataFrame(extra).to_string(index=False),flush=True)
    summary = {}
    arrays = {}
    rngs = {}
    for label,(subset,config) in models.items():
        point, _, _, final, fit = estimator.run_point_analysis(subset,config,refit=True)
        assert fit.numerator_converged.all() and fit.denominator_converged.all()
        subjects = estimator.subject_list_for_config(subset,config,'MIMIC')
        n_decisions = len(subjects) if config.first_trial_only else subset['clones'].trial_id.nunique()
        summary[label] = dict(point.iloc[0],analysis=label,patients=len(subjects),decisions=n_decisions)
        rngs[label] = np.random.default_rng(SEED)
        arrays[label] = (subjects,np.array([rngs[label].choice(subjects,len(subjects),replace=True)
                                           for _ in range(DRAWS)]))
    out = {label:[] for label in models}
    start = time.monotonic()
    with ProcessPoolExecutor(max_workers=5,initializer=initialize,initargs=(models,)) as pool:
        pending = [pool.submit(fit_draws,label,i+1,draws[i:i+25])
                   for label,(_,draws) in arrays.items() for i in range(0,DRAWS,25)]
        for index,task in enumerate(as_completed(pending),1):
            label,rows=task.result()
            out[label].extend(rows)
            if index%4==0 or index==len(pending):
                print({label:len(rows) for label,rows in out.items()},'elapsed',int(time.monotonic()-start),flush=True)
        for label,results in out.items():
            missing = DRAWS-sum(item['failure'] is None for item in results)
            while missing and len(results)<1500:
                subjects,_ = arrays[label]
                sample = [rngs[label].choice(subjects,len(subjects),replace=True) for _ in range(missing)]
                _, rows = pool.submit(fit_draws,label,len(results)+1,sample).result()
                results.extend(rows)
                missing = DRAWS-sum(item['failure'] is None for item in results)
    for label,results in out.items():
        frame = pd.DataFrame(results).sort_values('attempt')
        valid = frame[frame.failure.isna()]
        assert len(valid)==DRAWS
        rd = valid.RD.quantile([0.025,0.975])
        rr = valid.RR.quantile([0.025,0.975])
        summary[label].update(attempted=len(frame),valid=len(valid),failed=int(frame.failure.notna().sum()),
                              rd_lower=rd.iloc[0],rd_upper=rd.iloc[1],rr_valid=int(valid.RR.notna().sum()),
                              rr_lower=rr.iloc[0],rr_upper=rr.iloc[1])
        frame.to_csv(HERE/f'{label}_bootstrap_aggregate.csv',index=False)
    final = pd.DataFrame(summary.values())
    final.to_csv(HERE/'revision_sensitivity_intervals_aggregate.csv',index=False)
    print(final.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

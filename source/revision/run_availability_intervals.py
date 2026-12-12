"""Compute reproducible, parallel patient-cluster percentile intervals with the V10 estimator."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import time

import numpy as np
import pandas as pd
from run_mimic_audit import HERE, check_frozen_inputs, estimator, match_labs, restrict_inputs

INPUTS = None
CONFIG = None
SEED = 20261206


def init_worker(inputs, config):
    global INPUTS, CONFIG
    INPUTS = inputs
    CONFIG = config


def run_attempts(first_attempt, samples):
    rows, errors = [], []
    for attempt, sample in enumerate(samples, first_attempt):
        weights = pd.Series(sample).value_counts().astype(float)
        try:
            estimate, _, _, _, fit = estimator.run_point_analysis(INPUTS, CONFIG, sample_counts=weights, refit=True)
            result = estimate.iloc[0]
            if not np.isfinite(result[['strategy_A_risk_7d','strategy_B_risk_7d','risk_difference']].astype(float)).all():
                raise ValueError('invalid_strategy_risk_or_RD')
            rows.append({'attempt_id':attempt,'A_risk':result.strategy_A_risk_7d,'B_risk':result.strategy_B_risk_7d,
                         'RD':result.risk_difference,'RR':result.risk_ratio,
                         'all_models_converged':bool(fit.numerator_converged.all() and fit.denominator_converged.all())})
        except (RuntimeError,ValueError,IndexError) as exc:
            errors.append({'attempt_id':attempt,'failure':type(exc).__name__})
    return rows, errors


def main():
    check_frozen_inputs()
    linked=match_labs()
    inputs=restrict_inputs(estimator.load_inputs(),set(linked.loc[linked.seconds_from_available.ge(0),'trial_id']))
    config=estimator.AnalysisConfig('recorded_available_at_or_before',database='MIMIC',bootstrap_target=3,max_attempts=3,seed=SEED)
    subjects=estimator.subject_list_for_config(inputs,config,database='MIMIC')
    rng=np.random.default_rng(SEED)
    sample=np.vstack([rng.choice(subjects,size=len(subjects),replace=True) for _ in range(1000)])
    init_worker(inputs,config)
    trial_rows, trial_failures=run_attempts(1,sample[:3])
    original,fail=estimator.bootstrap_analysis(inputs,config)
    assert len(trial_rows)==len(original)==3 and not trial_failures and fail.empty
    numeric=['A_risk','B_risk','RD','RR']
    assert np.allclose(pd.DataFrame(trial_rows)[numeric],original[numeric],rtol=0,atol=1e-12)
    print('Parallel runner matches original bootstrap for first 3 draws',flush=True)
    rows,failures=trial_rows,[]
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=5,initializer=init_worker,initargs=(inputs,config)) as pool:
        pending=[pool.submit(run_attempts,i+1,sample[i:i+25]) for i in range(3,1000,25)]
        for j,done in enumerate(as_completed(pending),1):
            good,bad=done.result(); rows.extend(good); failures.extend(bad)
            if j%4==0 or j==len(pending):print('attempts',len(rows)+len(failures),'valid',len(rows),'elapsed',int(time.monotonic()-start),flush=True)
        while len(rows)<1000 and len(rows)+len(failures)<1500:
            n=min(1000-len(rows),1500-len(rows)-len(failures))
            extra=np.vstack([rng.choice(subjects,size=len(subjects),replace=True) for _ in range(n)])
            good,bad=pool.submit(run_attempts,len(rows)+len(failures)+1,extra).result()
            rows.extend(good); failures.extend(bad)
    result=pd.DataFrame(rows).sort_values('attempt_id').reset_index(drop=True)
    assert len(result)==1000 and result.attempt_id.is_unique
    result.insert(0,'replicate_id',np.arange(1,len(result)+1))
    result.to_csv(HERE/'availability_parallel_bootstrap.csv',index=False)
    out=result[['RD','RR','A_risk','B_risk']].quantile([.025,.975]).rename_axis('percentile').reset_index()
    out=out.assign(attempted=len(rows)+len(failures),valid=len(rows),failed=len(failures),
                   converged=int(result.all_models_converged.sum()))
    out.to_csv(HERE/'availability_intervals.csv',index=False)
    print(out.to_string(index=False),flush=True)

if __name__=='__main__':
    main()

"""One post hoc recovery-state model on the V10 MIMIC-IV decision cohort."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from pathlib import Path
import time

import numpy as np
import pandas as pd
from read_labs import HERE, check_frozen_inputs, estimator, source_labs
from build_features import TERMS, build_features, coverage_table

PRIOR_TERMS = ['selected_fluid_ml_prev1h','inotrope_active','respiratory_support_active']
ALL_TERMS = PRIOR_TERMS + TERMS
BINARY = {'inotrope_active','respiratory_support_active'}
CONFIG = estimator.AnalysisConfig('expanded_laboratory_recovery',database='MIMIC')
OLD_COLUMNS = estimator.DENOMINATOR_COMMON_TERMS.copy()
INPUTS = None
NEW_COLUMNS = None


def initialize(inputs, columns):
    global INPUTS, NEW_COLUMNS
    INPUTS, NEW_COLUMNS = inputs, columns


@contextmanager
def denominator(extra):
    original = estimator.DENOMINATOR_COMMON_TERMS
    estimator.DENOMINATOR_COMMON_TERMS = OLD_COLUMNS + list(extra)
    try:
        yield
    finally:
        estimator.DENOMINATOR_COMMON_TERMS = original


def prepare_covariates(hourly):
    result = hourly.copy()
    meta = []
    columns = []
    for v in ALL_TERMS:
        scaled = f'{v}_recovery_model'
        missing = f'{v}_recovery_missing'
        result[scaled] = np.nan
        result[missing] = result[v].isna().astype(int)
        columns += [scaled, missing]
        for strategy, indices in result.groupby('strategy').groups.items():
            stratum = result.loc[indices]
            risk = stratum.loc[stratum.risk_set_included.eq(1),v]
            median = risk.median()
            if pd.isna(median):
                raise RuntimeError(f'No eligible measurements for {v} in {strategy}')
            scale_input = risk.fillna(median)
            center = 0.0 if v in BINARY else scale_input.mean()
            scale = 1.0 if v in BINARY else scale_input.std(ddof=0)
            if not scale>0:
                raise RuntimeError(f'No variation for {v} in {strategy}')
            result.loc[indices,scaled] = (stratum[v].fillna(median)-center)/scale
            meta.append({'strategy':strategy,'variable':v,'rows':len(risk),'observed':risk.notna().sum(),
                         'missing':risk.isna().sum(),'fill':median,'center':center,'scale':scale})
    assert result[columns].notna().all().all()
    return result, columns, pd.DataFrame(meta)


def smd(x, y, weights):
    if not len(y):
        return np.nan
    if np.ptp(x) == 0 and np.ptp(y) == 0:
        return np.nan
    first, second = np.mean(x), np.average(y, weights=weights)
    var = (np.var(x)+np.average((y-second)**2,weights=weights))/2
    return (second-first)/np.sqrt(var) if var>0 else np.nan


def point(inputs, columns, label):
    hourly = inputs['hourly']
    with denominator(columns):
        risk, final, fit = estimator.refit_ipcw(hourly, truncation=CONFIG.truncation)
    assert fit.numerator_converged.all() and fit.denominator_converged.all()
    assert len(risk)==int(hourly.risk_set_included.eq(1).sum())
    assert tuple(inputs['clones'].groupby('strategy').size())==(2278,2278)
    estimate, _, _ = estimator.estimate_database(inputs['assignment'],risk,final,inputs['clones'],'MIMIC',CONFIG.truncation)
    diagnostics = estimator.final_estimator_diagnostics(final,risk)
    wcol = estimator.get_weight_column(CONFIG.truncation)
    for stratum, sub in final.groupby('strategy'):
        retained = sub[sub.retained_uncensored_clone.eq(1)]
        ix = diagnostics.strategy.eq(stratum)
        diagnostics.loc[ix,'patient_ESS'] = estimator.ess(retained.groupby('subject_id')[wcol].sum())
        diagnostics.loc[ix,'fraction_clipped_final_retained'] = float(retained[wcol].ne(retained.final_stabilized_ipcw_untruncated).mean())
    rows=[]
    for (stratum,state),g in risk.groupby(['strategy','model_state']):
        surv = g[g.uncensored.eq(1)]
        w = surv.cumulative_stabilized_ipcw.to_numpy()
        for v in ALL_TERMS:
            for col in (f'{v}_recovery_model', f'{v}_recovery_missing'):
                if not len(surv):
                    continue
                x,y=g[col].to_numpy(),surv[col].to_numpy()
                rows.append({'strategy':stratum,'state':state,'covariate':col,'risk_rows':len(g),'retained_rows':len(surv),
                             'smd_before':smd(x,y,np.ones(len(y))),'smd_weighted':smd(x,y,w)})
    return estimate | {'model':label}, diagnostics.assign(model=label), pd.DataFrame(rows).assign(model=label), fit.assign(model=label)


def run_draws(first, samples):
    rows, failures = [], []
    with denominator(NEW_COLUMNS):
        for attempt, sample in enumerate(samples, first):
            counts=pd.Series(sample).value_counts().astype(float)
            try:
                estimates, _, _, _, fit = estimator.run_point_analysis(INPUTS,CONFIG,sample_counts=counts,refit=True)
                e=estimates.iloc[0]
                if not np.isfinite([e.strategy_A_risk_7d,e.strategy_B_risk_7d,e.risk_difference,e.risk_ratio]).all():
                    raise ValueError('invalid_estimate')
                if not (fit.numerator_converged.all() and fit.denominator_converged.all()):
                    raise ValueError('nonconverged_ipcw')
                rows.append({'attempt_id':attempt,'A_risk':e.strategy_A_risk_7d,'B_risk':e.strategy_B_risk_7d,
                             'RD':e.risk_difference,'RR':e.risk_ratio})
            except (ValueError,RuntimeError,IndexError) as exc:
                failures.append({'attempt_id':attempt,'reason':type(exc).__name__})
    return rows,failures


def bootstrap(inputs, columns, bootstrap_n):
    # Match the archived MIMIC primary sampling sequence to compare the paired differences.
    subjects=estimator.subject_list_for_config(inputs,CONFIG,database='MIMIC')
    rng=np.random.default_rng(estimator.PRIMARY_SEED)
    attempts=np.vstack([rng.choice(subjects,size=len(subjects),replace=True) for _ in range(bootstrap_n)])
    archived_path=estimator.ROOT/'outputs/phaseS2r2_competing_risk_repair/S2r2_03_cluster_bootstrap_replicates.csv'
    archived=pd.read_csv(archived_path).query("database=='MIMIC'").set_index('attempt_id')
    checked_attempts=sorted({1, min(2,bootstrap_n),min(271,bootstrap_n),bootstrap_n})
    diffs=[]
    initialize(inputs,[])
    for j in checked_attempts:
        check, failed=run_draws(j,attempts[j-1:j])
        assert len(check)==1 and not failed
        diffs.append(abs(check[0]['RD']-archived.loc[j,'RD']))
    print('Archived paired bootstrap cross-check max RD discrepancy',max(diffs),flush=True)
    assert max(diffs)<5e-6
    rows, failures=[],[]
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=5, initializer=initialize,initargs=(inputs,columns)) as pool:
        pending=[pool.submit(run_draws,i+1,attempts[i:i+20]) for i in range(0,bootstrap_n,20)]
        for n,finished in enumerate(as_completed(pending),1):
            good,bad=finished.result(); rows.extend(good); failures.extend(bad)
            if n%5==0 or n==len(pending):
                print('Recovery bootstrap',len(rows),'valid',len(failures),'failed',int(time.monotonic()-start),'sec',flush=True)
        while len(rows)<bootstrap_n and len(rows)+len(failures)<1500:
            missing=min(bootstrap_n-len(rows),1500-len(rows)-len(failures))
            extra=np.vstack([rng.choice(subjects,size=len(subjects),replace=True) for _ in range(missing)])
            good,bad=pool.submit(run_draws,len(rows)+len(failures)+1,extra).result()
            rows.extend(good); failures.extend(bad)
    reps=pd.DataFrame(rows).sort_values('attempt_id')
    assert len(reps)==bootstrap_n and reps.attempt_id.is_unique
    reps['original_RD']=reps.attempt_id.map(archived.RD)
    reps['paired_RD_change']=reps.RD-reps.original_RD
    reps.to_csv(HERE/'recovery_bootstrap.csv',index=False)
    pd.DataFrame(failures,columns=['attempt_id','reason']).to_csv(HERE/'recovery_bootstrap_failures.csv',index=False)
    interval=reps[['A_risk','B_risk','RD','RR','paired_RD_change']].quantile([.025,.975]).rename_axis('percentile').reset_index()
    interval=interval.assign(valid=len(reps),failed=len(failures),paired_draws=reps.paired_RD_change.notna().sum(),
                             validation_max_original_RD_diff=max(diffs))
    interval.to_csv(HERE/'recovery_intervals.csv',index=False)
    print(interval.to_string(index=False),flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--bootstrap',type=int,default=1000)
    parser.add_argument('--points-only',action='store_true')
    option=parser.parse_args()
    check_frozen_inputs()
    orig=estimator.load_inputs()
    analysis={key:frame[frame.database.eq('MIMIC')].copy() if 'database' in frame else frame for key,frame in orig.items()}
    h=build_features(analysis['hourly'],source_labs())
    coverage=coverage_table(h)
    coverage.to_csv(HERE/'coverage.csv',index=False)
    h,columns,meta=prepare_covariates(h)
    meta.to_csv(HERE/'covariate_preprocessing.csv',index=False)
    analysis['hourly']=h
    estimates=[]
    diagnostics=[]
    balances=[]
    fits=[]
    for label, extra in [('same_sample_primary_refit',[]),('recovery_plus_laboratory',columns)]:
        e,d,b,f=point(analysis,extra,label)
        estimates.append(e); diagnostics.append(d); balances.append(b); fits.append(f)
    assert abs(estimates[0]['risk_difference']-(-.08112291049700973))<5e-6
    estimates=pd.DataFrame(estimates)
    estimates['n_patients']=422
    estimates['n_decisions']=2278
    estimates.to_csv(HERE/'recovery_point_estimates.csv',index=False)
    pd.concat(diagnostics).to_csv(HERE/'recovery_weight_diagnostics.csv',index=False)
    pd.concat(balances).to_csv(HERE/'recovery_balance.csv',index=False)
    pd.concat(fits).to_csv(HERE/'recovery_model_terms.csv',index=False)
    print(estimates.to_string(index=False),flush=True)
    if not option.points_only:
        bootstrap(analysis,columns,option.bootstrap)


if __name__=='__main__':
    main()

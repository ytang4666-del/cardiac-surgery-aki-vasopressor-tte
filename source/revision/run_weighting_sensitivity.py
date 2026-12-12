"""Bootstrap stronger truncation and unstabilized weighting under the V10 event rules."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

from run_mimic_audit import HERE, check_frozen_inputs, estimator

DATA = {}
ATTEMPTS = 1000
LABELS = ['stabilized_2_5_97_5','unstabilized_1_99']


def init_worker(inputs):
    global DATA
    DATA=inputs


def renal_risk(segments, strategy):
    """AJ on unchanged V10 segments using cumulative sums over at-risk intervals."""
    arm=segments[segments.strategy.eq(strategy)]
    causes=arm.event_cause
    observed=causes.isin(['renal','death','alive_discharge']) & arm.end.between(0,168)
    ev=arm[observed]
    if ev.empty:
        return 0.
    ends=ev.end.to_numpy()
    times, indices=np.unique(ends,return_inverse=True)
    distance=np.diff(times)
    assert (distance > 1e-8+1e-5*times[1:]).all(), 'V10 event tolerance would pool distinct times'
    start=arm.start.to_numpy()
    stop=arm.end.to_numpy()
    weights=arm.weight.to_numpy()
    starts_at=np.searchsorted(times,start+1e-12,side='right')
    prezero=(times[0]<=1e-12)&(start<=times[0]+1e-12)
    starts_at[prezero]=0
    stops_at=np.searchsorted(times,stop+1e-12,side='right')
    start_mass=np.bincount(starts_at,weights,minlength=len(times)+1)
    stop_mass=np.bincount(stops_at,weights,minlength=len(times)+1)
    risk_mass=np.cumsum(start_mass-stop_mass)[:-1]
    total=np.bincount(indices,ev.weight,minlength=len(times))
    renal=np.bincount(indices,ev.weight*ev.event_cause.eq('renal'),minlength=len(times))
    assert (risk_mass>0).all()
    survival_before=np.r_[1.,np.cumprod(np.maximum(0.,1-total/risk_mass))[:-1]]
    return np.sum(survival_before*renal/risk_mass)


def estimates(inputs, database, counts=None, verify=False):
    cfg=estimator.AnalysisConfig('revision_alternative_weights',database=database)
    clones=estimator.make_common_or_broader_outcomes(inputs['clones'],cfg.endpoint)
    hourly,clones=estimator.subset_to_config(inputs['hourly'],clones,cfg)
    risk,final,fit=estimator.refit_ipcw(hourly,sample_counts=counts)
    assert fit.numerator_converged.all() and fit.denominator_converged.all()
    args=(inputs['assignment'],risk,final,clones,database)
    arms=[estimator.STRATEGY_A,estimator.STRATEGY_B]
    if verify:
        sealed=estimator.build_person_time(*args,estimator.get_weight_column('1_99'),counts)
        for arm in arms:
            np.testing.assert_allclose(renal_risk(sealed,arm),estimator.weighted_aj(sealed,arm)[0],
                                       atol=1e-10,rtol=0)
    risk_u=risk.assign(previous_cumulative_stabilized_ipcw=risk.previous_cumulative_unstabilized_ipcw,
                       cumulative_stabilized_ipcw=risk.cumulative_unstabilized_ipcw)
    final_u=final.assign(final_stabilized_ipcw_untruncated=final.final_unstabilized_ipcw_untruncated)
    final_u=estimator.apply_truncation(final_u,'1_99')
    risk_columns=[(risk,final,'2_5_97_5'),(risk_u,final_u,'1_99')]
    rows=[]
    for label,(r,f,cuts) in zip(LABELS,risk_columns):
        col=estimator.get_weight_column(cuts)
        segments=estimator.build_person_time(inputs['assignment'],r,f,clones,database,col,counts)
        a,b=(renal_risk(segments,arm) for arm in arms)
        if verify:
            np.testing.assert_allclose([a,b],[estimator.weighted_aj(segments,arm)[0] for arm in arms],
                                       atol=1e-10,rtol=0)
        rows.append(dict(analysis=label,A_risk=a,B_risk=b,RD=a-b,RR=a/b if b>0 else np.nan))
    return rows


def refit(database,start,samples):
    rows=[]
    for attempt,sample in enumerate(samples,start):
        counts=pd.Series(sample).value_counts().astype(float)
        rows.extend({'attempt':attempt,**row} for row in estimates(DATA[database],database,counts))
    return database,rows


def main():
    check_frozen_inputs()
    inputs=estimator.load_inputs()
    data={db:{key:frame[frame.database.eq(db)].copy() for key,frame in inputs.items()}
          for db in ('MIMIC','SICdb')}
    point={}
    samples={}
    rng=np.random.default_rng(estimator.PRIMARY_SEED)
    for db,subset in data.items():
        subjects=estimator.subject_list_for_config(subset,estimator.AnalysisConfig('revision'),db)
        samples[db]=np.array([rng.choice(subjects,len(subjects),replace=True) for _ in range(ATTEMPTS)])
        point[db]=estimates(subset,db,verify=True)
        for sample in samples[db][:3]:
            estimates(subset,db,pd.Series(sample).value_counts().astype(float),verify=True)
    print('Matched full V10 Aalen–Johansen calculations for both arm risks in the test draws',flush=True)
    out={db:[] for db in data}
    with ProcessPoolExecutor(max_workers=4,initializer=init_worker,initargs=(data,)) as pool:
        pending=[pool.submit(refit,db,i+1,value[i:i+25]) for db,value in reversed(list(samples.items()))
                 for i in range(0,ATTEMPTS,25)]
        for index,task in enumerate(as_completed(pending),1):
            db,rows=task.result()
            out[db].extend(rows)
            if index%4==0 or index==len(pending):
                print({key:len(value)//2 for key,value in out.items()},flush=True)
    rows=[]
    for db,draws in out.items():
        frame=pd.DataFrame(draws).assign(database=db).sort_values(['analysis','attempt'])
        frame.to_csv(HERE/f'{db}_weighting_sensitivity_bootstrap_aggregate.csv',index=False)
        for result in point[db]:
            g=frame[frame.analysis.eq(result['analysis'])]
            assert g.attempt.is_unique and len(g)==ATTEMPTS and g.RD.notna().all()
            low,high=g.RD.quantile([.025,.975])
            rows.append(dict(database=db,**result,ci_lower=low,ci_upper=high,valid_draws=len(g),failed_draws=0))
    summary=pd.DataFrame(rows)
    summary.to_csv(HERE/'weighting_sensitivity_intervals_aggregate.csv',index=False)
    print(summary.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

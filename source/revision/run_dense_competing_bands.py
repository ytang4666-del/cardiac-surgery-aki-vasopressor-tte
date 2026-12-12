"""Hour-grid pointwise bands from the verified historical patient-cluster sampling."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, check_frozen_inputs, estimator
from run_competing_risk_intervals import ARCHIVE

DATA={}
GRID=np.arange(169)
OUTCOMES=['renal_cif','death_cif','alive_discharge_cif','renal_or_death_cif']


def init(data):
    global DATA
    DATA=data


def curve(segments, strategy, grid=GRID):
    g=segments[segments.strategy.eq(strategy)]
    causes=['renal','death','alive_discharge']
    ev=g[g.event_cause.isin(causes)&g.end.between(0,168)]
    if ev.empty:
        return np.zeros((len(grid),4))
    times,indices=np.unique(ev.end,return_inverse=True)
    assert (np.diff(times)>1e-8+1e-5*times[1:]).all()
    weight=g.weight.to_numpy()
    start=g.start.to_numpy()
    ends=g.end.to_numpy()
    entry=np.searchsorted(times,start+1e-12,side='right')
    entry[(times[0]<=1e-12)&(start<=times[0]+1e-12)]=0
    exit_at=np.searchsorted(times,ends+1e-12,side='right')
    risk=np.cumsum(np.bincount(entry,weights=weight,minlength=len(times)+1)-
                   np.bincount(exit_at,weights=weight,minlength=len(times)+1))[:-1]
    assert (risk>0).all()
    events=np.array([np.bincount(indices,ev.weight*ev.event_cause.eq(cause),minlength=len(times))
                     for cause in causes]).T
    survival=np.r_[1.,np.cumprod(np.maximum(0.,1-events.sum(axis=1)/risk))]
    cif=np.cumsum(survival[:-1,None]*events/risk[:,None],axis=0)
    np.testing.assert_allclose(cif.sum(axis=1)+survival[1:],1,atol=1e-9,rtol=0)
    grid_index=np.searchsorted(times,grid,side='right')
    dense=np.vstack([np.zeros((1,3)),cif])[grid_index]
    return np.c_[dense,dense[:,0]+dense[:,1]]


def compute(db,start,samples,reference):
    inputs=DATA[db]
    clones=estimator.make_common_or_broader_outcomes(inputs['clones'],'common')
    out=[]
    for attempt,(sample,expected) in enumerate(zip(samples,reference),start):
        multiplicity=pd.Series(sample).value_counts().astype(float)
        r,f,fit=estimator.refit_ipcw(inputs['hourly'],sample_counts=multiplicity)
        assert fit.denominator_converged.all() and fit.numerator_converged.all()
        seg=estimator.build_person_time(inputs['assignment'],r,f,clones,db,
                                        estimator.get_weight_column('1_99'),multiplicity)
        a,b=(curve(seg,k) for k in (estimator.STRATEGY_A,estimator.STRATEGY_B))
        np.testing.assert_allclose([a[-1,0],b[-1,0],a[-1,0]-b[-1,0]],expected,atol=1e-9,rtol=0)
        out.append((attempt,np.stack([a,b,a-b])))
    return db,out


def main():
    check_frozen_inputs()
    full=estimator.load_inputs()
    data={db:{k:v[v.database.eq(db)].copy() for k,v in full.items()} for db in ('MIMIC','SICdb')}
    archived=pd.read_csv(ARCHIVE)
    rng=np.random.default_rng(estimator.PRIMARY_SEED)
    files=[]
    init(data)
    for db,subset in data.items():
        subjects=estimator.subject_list_for_config(subset,estimator.AnalysisConfig('revision'),db)
        refs=archived[archived.database.eq(db)].sort_values('attempt_id')[['A_risk','B_risk','RD']].to_numpy()
        draws=np.array([rng.choice(subjects,len(subjects),replace=True) for _ in range(len(refs))])
        _,_,seg,_,_=estimator.run_point_analysis(subset,estimator.AnalysisConfig('revision',database=db))
        a,b=(curve(seg,arm) for arm in (estimator.STRATEGY_A,estimator.STRATEGY_B))
        point=np.stack([a,b,a-b])
        test_db,out=compute(db,1,draws[:2],refs[:2])
        assert test_db==db and len(out)==2
        files.append((db,draws,refs,point,out))
    result={db:out for db,_,_,_,out in files}
    with ProcessPoolExecutor(max_workers=5,initializer=init,initargs=(data,)) as pool:
        tasks=[pool.submit(compute,db,i+1,draws[i:i+25],refs[i:i+25])
               for db,draws,refs,_,_ in files for i in range(2,len(refs),25)]
        for i,task in enumerate(as_completed(tasks),1):
            db,draws=task.result()
            result[db].extend(draws)
            if i%8==0:
                print({k:len(v) for k,v in result.items()},flush=True)
    verified=pd.read_csv(HERE/'competing_risk_intervals_aggregate.csv')
    rows=[]
    for db,_,_,point,_ in files:
        exact=sorted(result[db],key=lambda k:k[0])
        np.testing.assert_array_equal([k for k,_ in exact],np.arange(1,1001))
        values=np.stack([value for _,value in exact])
        prior=np.load(HERE/f'{db}_competing_risk_bootstrap_aggregate.npz')
        np.testing.assert_allclose(values[:,:,prior['hours'],:],prior['claims'],atol=1e-9,rtol=0)
        lo,hi=np.quantile(values,[.025,.975],axis=0)
        for i,arm in enumerate(['A','B','A_minus_B']):
            for h in GRID:
                for j,cause in enumerate(OUTCOMES):
                    rows.append(dict(database=db,arm=arm,hour=h,outcome=cause,estimate=point[i,h,j],
                       ci_lower=lo[i,h,j],ci_upper=hi[i,h,j],valid_draws=len(values),
                       all_draws_identical=np.ptp(values[:,i,h,j])==0))
    table=pd.DataFrame(rows)
    table.to_csv(HERE/'hourly_competing_risk_bands_aggregate.csv',index=False)
    print('Hourly pointwise bands; all weekly-grid curves and original day-7 risks individually cross-checked',flush=True)


if __name__=='__main__':
    main()

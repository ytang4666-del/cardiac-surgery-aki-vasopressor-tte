"""Patient-cluster interval for SICdb under a preoperatively verified reference."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, check_frozen_inputs, estimator, restrict_inputs
from run_observation_components import sicdb_labs

INPUTS=None
CONFIG=estimator.AnalysisConfig('verified_preoperative_reference',database='SICdb')


def initialize(inputs):
    global INPUTS
    INPUTS=inputs


def evaluate(start,draws):
    rows=[]
    for attempt,sample in enumerate(draws,start):
        counts=pd.Series(sample).value_counts().astype(float)
        point,_,_,_,fit=estimator.run_point_analysis(INPUTS,CONFIG,counts,True)
        assert fit.numerator_converged.all() and fit.denominator_converged.all()
        record=point.iloc[0]
        assert np.isfinite(record.risk_difference)
        rows.append(dict(attempt=attempt,RD=record.risk_difference,RR=record.risk_ratio))
    return rows


def main():
    check_frozen_inputs()
    data=estimator.load_inputs()
    c=data['clones']
    legitimate=sicdb_labs().query('reference_preoperatively_verified').CaseID.unique()
    trials=set(c[c.database.eq('SICdb')&c.CaseID.isin(legitimate)].trial_id)
    inp=restrict_inputs({k:g[g.database.eq('SICdb')].copy() for k,g in data.items()},trials)
    subjects=estimator.subject_list_for_config(inp,CONFIG,'SICdb')
    assert len(subjects)==80 and len(trials)==226
    r=np.random.default_rng(20261206)
    draws=[r.choice(subjects,len(subjects),replace=True) for _ in range(1000)]
    output=[]
    with ProcessPoolExecutor(max_workers=3,initializer=initialize,initargs=(inp,)) as pool:
        tasks=[pool.submit(evaluate,i+1,draws[i:i+25]) for i in range(0,len(draws),25)]
        for task in as_completed(tasks):
            output.extend(task.result())
    d=pd.DataFrame(output).sort_values('attempt')
    assert len(d)==1000 and d.attempt.is_unique
    point=pd.read_csv(HERE/'sicdb_preoperative_baseline_sensitivity_aggregate.csv')
    point['rd_lower'],point['rd_upper']=d.RD.quantile([.025,.975])
    point['rr_lower'],point['rr_upper']=d.RR.quantile([.025,.975])
    point=point.assign(valid=len(d),failed=0)
    d.to_csv(HERE/'sicdb_preoperative_bootstrap_aggregate.csv',index=False)
    point.to_csv(HERE/'sicdb_preoperative_reference_intervals_aggregate.csv',index=False)
    print(point.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

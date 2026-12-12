"""Time-vetted MIMIC recovery sensitivity adding urine records and baseline clinical factors."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import sys

import numpy as np
import pandas as pd

from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, check_frozen_inputs, duckdb, estimator
from run_clinical_baseline import mimic
from run_weighting_sensitivity import renal_risk

sys.path.insert(0,str(HERE.parent/'recovery'))
import run_recovery_model as recovery
from build_features import build_features
from read_labs import source_labs

ADDED=['age','CABG','valve','prior_ckd','prior_diabetes','prior_hypertension','urine_1h_recorded']
DATA=None
COLS=None


def configure(inputs, columns):
    global DATA,COLS
    DATA,COLS=inputs,columns


def urine_for_risk_rows(hourly):
    keys=hourly[['case_id','row_start']].drop_duplicates()
    query="""WITH bounds AS (
       SELECT case_id,min(row_start)-3600 AS lo,max(row_start) AS hi FROM keys GROUP BY case_id
    ), uo AS (
       SELECT b.case_id,epoch(try_cast(e.charttime AS TIMESTAMP)) AS charted,
          epoch(try_cast(e.storetime AS TIMESTAMP)) AS stored,
          sum(CASE WHEN e.itemid='227488' AND try_cast(e.value AS DOUBLE)>0
              THEN -try_cast(e.value AS DOUBLE) ELSE try_cast(e.value AS DOUBLE) END) AS net_ml
       FROM mimiciv_icu.outputevents e JOIN bounds b ON e.stay_id=cast(b.case_id AS VARCHAR)
       WHERE e.charttime>=strftime(to_timestamp(b.lo),'%Y-%m-%d %H:%M:%S')
         AND e.charttime<=strftime(to_timestamp(b.hi),'%Y-%m-%d %H:%M:%S')
         AND e.itemid IN ('226559','226560','226561','226584','226563','226564','226565',
                           '226567','226557','226558','227488','227489')
         AND try_cast(e.storetime AS TIMESTAMP)>=try_cast(e.charttime AS TIMESTAMP)
         AND lower(e.valueuom)='ml'
       GROUP BY ALL
    ) SELECT k.case_id,k.row_start,sum(u.net_ml) AS urine_1h_recorded
       FROM keys k LEFT JOIN uo u ON k.case_id=u.case_id
         AND u.charted>k.row_start-3600 AND u.charted<k.row_start AND u.stored<k.row_start
       GROUP BY ALL"""
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as con:
        con.execute('SET threads=2')
        con.register('keys',keys)
        urine=con.execute(query).df()
    assert len(keys)==len(urine)
    urine.loc[urine.urine_1h_recorded.lt(0),'urine_1h_recorded']=np.nan
    return urine


def trials_in_original_order():
    inputs = {k:d[d.database.eq('MIMIC')].copy() for k,d in estimator.load_inputs().items()}
    panel=build_features(inputs['hourly'],source_labs())
    baseline=mimic()[['stay_id',*ADDED[:-1]]].rename(columns={'stay_id':'case_id'})
    for field in ADDED[1:-1]:
        baseline[field]=baseline[field].astype('Float64').astype(float)
    panel=panel.merge(baseline,on='case_id',validate='many_to_one')
    panel=panel.merge(urine_for_risk_rows(panel),on=['case_id','row_start'],validate='many_to_one')
    recovery.ALL_TERMS=recovery.ALL_TERMS+ADDED
    recovery.BINARY=recovery.BINARY|set(ADDED[1:-1])
    panel, cols, preprocessing=recovery.prepare_covariates(panel)
    inputs['hourly']=panel
    return inputs,cols,preprocessing


def replay(attempt, samples):
    rows=[]
    clones=estimator.make_common_or_broader_outcomes(DATA['clones'],'common')
    cfg=estimator.AnalysisConfig('revision')
    for index,sample in enumerate(samples,attempt):
        count=pd.Series(sample).value_counts().astype(float)
        with recovery.denominator(COLS):
            risk,final,fit=estimator.refit_ipcw(DATA['hourly'],sample_counts=count)
        assert fit.numerator_converged.all() and fit.denominator_converged.all()
        segments=estimator.build_person_time(DATA['assignment'],risk,final,clones,
                                             'MIMIC',estimator.get_weight_column('1_99'),count)
        a,b=(renal_risk(segments,arm) for arm in (estimator.STRATEGY_A,estimator.STRATEGY_B))
        rows.append(dict(attempt=index,A_risk=a,B_risk=b,RD=a-b,RR=a/b))
    return rows


def main():
    check_frozen_inputs()
    inputs,cols,meta=trials_in_original_order()
    meta.to_csv(HERE/'clinical_recovery_preprocessing_aggregate.csv',index=False)
    estimate,diagnostics,balance,term_audit=recovery.point(inputs,cols,'clinical_recovery_sensitivity')
    diagnostics.to_csv(HERE/'clinical_recovery_weights_aggregate.csv',index=False)
    balance.to_csv(HERE/'clinical_recovery_balance_aggregate.csv',index=False)
    term_audit.to_csv(HERE/'clinical_recovery_terms_aggregate.csv',index=False)
    print('Clinical-recovery point estimate',estimate,flush=True)
    rng=np.random.default_rng(estimator.PRIMARY_SEED)
    subjects=estimator.subject_list_for_config(inputs,estimator.AnalysisConfig('revision'),'MIMIC')
    draws=np.array([rng.choice(subjects,len(subjects),replace=True) for _ in range(1000)])
    configure(inputs,cols)
    for row,sampling in zip(replay(1,draws[:2]),draws[:2]):
        counts=pd.Series(sampling).value_counts().astype(float)
        with recovery.denominator(cols):
            verified=estimator.run_point_analysis(inputs,estimator.AnalysisConfig('revision'),counts,True)[0].iloc[0]
        np.testing.assert_allclose(row['RD'],verified.risk_difference,rtol=0,atol=1e-10)
    rows=[]
    with ProcessPoolExecutor(max_workers=4,initializer=configure,initargs=(inputs,cols)) as pool:
        pending=[pool.submit(replay,i+1,draws[i:i+25]) for i in range(0,len(draws),25)]
        for index,task in enumerate(as_completed(pending),1):
            rows.extend(task.result())
            if index%4==0:
                print('Clinical recovery',len(rows),'validated draws',flush=True)
    frame=pd.DataFrame(rows).sort_values('attempt')
    archive=pd.read_csv(estimator.ROOT/'outputs/phaseS2r2_competing_risk_repair/S2r2_03_cluster_bootstrap_replicates.csv')
    frame['paired_RD_change']=frame.RD-frame.attempt.map(archive.query("database=='MIMIC'").set_index('attempt_id').RD)
    assert len(frame)==1000 and frame.attempt.is_unique and frame.paired_RD_change.notna().all()
    frame.to_csv(HERE/'clinical_recovery_bootstrap_aggregate.csv',index=False)
    result=pd.DataFrame([estimate]).assign(valid_draws=len(frame),failed_draws=0)
    result['rd_lower'],result['rd_upper']=frame.RD.quantile([.025,.975])
    result['paired_change_lower'],result['paired_change_upper']=frame.paired_RD_change.quantile([.025,.975])
    result.to_csv(HERE/'clinical_recovery_intervals_aggregate.csv',index=False)
    print(result.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

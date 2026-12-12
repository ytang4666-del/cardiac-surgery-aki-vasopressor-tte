"""Refit the V9 denominator with time-ordered haemoglobin and blood-product records."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'substantive_followup'))
from bleeding_features import TERMS, measurements
from run_recovery_proxies import (
    KEYS, PROXIES, TERM, LOCAL_CATALOG, check_frozen_inputs, clinical, diagnose,
    duckdb, estimate, estimator, initialize, lactate_trends, match_labs,
    measurements as existing_measurements, replay, restrict_inputs, source_labs,
)


def main(out, comparator, workers):
    out.mkdir(parents=True,exist_ok=True)
    check_frozen_inputs()
    labs = source_labs()
    timing = match_labs()
    include = set(timing.loc[timing.seconds_from_available.ge(0),'trial_id'])
    with patch.object(clinical,'source_labs',return_value=labs):
        full, expanded, _ = clinical.trials_in_original_order()
    source = restrict_inputs(full,include)
    panel = source['hourly']
    catalog = LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'
    h0 = clinical.ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
    feature = measurements(panel,duckdb,catalog,h0)
    panel = panel.merge(existing_measurements(panel),on=KEYS,validate='many_to_one').merge(
        lactate_trends(panel,labs),on=['subject_id',*KEYS],validate='many_to_one').merge(feature,on=KEYS,validate='many_to_one')
    del labs
    risk=panel[panel.risk_set_included.eq(1)]
    t0=panel[panel.row_start.eq(panel.decision_time)].drop_duplicates('trial_id')
    report=[]
    for arm,g in [('T0',t0),*list(risk.groupby('strategy'))]:
        for key in TERMS:
            report.append(dict(scope=arm,feature=key,rows=len(g),documented=g[key].notna().sum(),
                               patients_with_record=g.loc[g[key].notna(),'subject_id'].nunique(),median=g[key].median()))
    pd.DataFrame(report).to_csv(out/'bleeding_coverage_aggregate.csv',index=False)
    with patch.object(clinical.recovery,'ALL_TERMS',[TERM,*PROXIES]):
        panel,prior_cols,_ = clinical.recovery.prepare_covariates(panel)
    with patch.object(clinical.recovery,'ALL_TERMS',TERMS):
        source['hourly'],new_cols,_ = clinical.recovery.prepare_covariates(panel)
    conf=estimator.AnalysisConfig('bleeding_sensitivity',database='MIMIC')
    subjects=estimator.subject_list_for_config(full,conf,'MIMIC')
    included=set(estimator.subject_list_for_config(source,conf,'MIMIC'))
    clones=estimator.make_common_or_broader_outcomes(source['clones'],conf.endpoint)
    assert (len(subjects),len(included),len(clones))==(422,395,4028)
    old_cols=[*expanded,*prior_cols]
    new_cols=[*old_cols,*new_cols]
    old=estimate(source,clones,old_cols,None,verify=True)
    assert np.isclose(old['RD'],-0.06536815170688653,atol=1e-10,rtol=0)
    new=estimate(source,clones,new_cols,None,verify=True)
    w,b=diagnose(source,new_cols,'bleeding_sensitivity')
    w.to_csv(out/'bleeding_weights_aggregate.csv',index=False)
    b.to_csv(out/'bleeding_balance_aggregate.csv',index=False)
    with clinical.recovery.denominator(new_cols):
        fitted,_,fit = estimator.refit_ipcw(source['hourly'])
    assert fit.numerator_converged.all() and fit.denominator_converged.all()
    balance=[]
    for (arm,state),group in fitted.groupby(['strategy','model_state']):
        kept=group[group.uncensored.eq(1)]
        for term in new_cols[-2*len(TERMS):]:
            balance.append(dict(strategy=arm,state=state,covariate=term,
                weighted_SMD=clinical.recovery.smd(group[term].to_numpy(),kept[term].to_numpy(),
                                                    kept.cumulative_stabilized_ipcw.to_numpy())))
    pd.DataFrame(balance).to_csv(out/'bleeding_new_terms_balance_aggregate.csv',index=False)
    print('Paired point estimates (proportions):',old['RD'],new['RD'],flush=True)
    archived=pd.read_csv(comparator).set_index('attempt').sort_index()
    assert len(archived)==1000 and archived.valid.eq(1).all()
    rng=np.random.default_rng(estimator.PRIMARY_SEED)
    draws=[(i,rng.choice(subjects,len(subjects),replace=True)) for i in range(1,1001)]
    for i in (1,500,1000):
        counts=pd.Series(draws[i-1][1]).value_counts().astype(float)
        prev=estimate(source,clones,old_cols,counts,verify=True)
        fields=['A_risk','B_risk','RD']
        np.testing.assert_allclose([prev[k] for k in fields],archived.loc[i,fields].astype(float),atol=1e-9,rtol=0)
    results=[]
    with ProcessPoolExecutor(max_workers=workers,initializer=initialize,
            initargs=({'bleeding_sensitivity':(source,clones,new_cols,included)},)) as pool:
        tasks=[pool.submit(replay,draws[i:i+20]) for i in range(0,1000,20)]
        for i,future in enumerate(as_completed(tasks),1):
            results.extend(future.result())
            if i%10==0:
                print('Completed draws:',len(results),flush=True)
    result=pd.DataFrame(results).set_index('attempt').sort_index()
    assert result.index.equals(archived.index)
    for k in ('sampled_patient_instances','distinct_sampled_patients'):
        np.testing.assert_array_equal(result[k],archived[k])
    result['comparator_RD']=archived.RD
    result['delta_RD']=result.RD-archived.RD
    result.to_csv(out/'bleeding_draws_aggregate.csv')
    good=result[result.valid.eq(1)]
    summary=dict(patients=395,decisions=2014,attempted=len(result),valid=len(good),failed=len(result)-len(good),
                 **new,comparator_RD=old['RD'],delta_RD=new['RD']-old['RD'])
    for k in ('A_risk','B_risk','RD','RR','delta_RD'):
        summary[k+'_lower'],summary[k+'_upper']=good[k].quantile([.025,.975])
    pd.DataFrame([summary]).to_csv(out/'bleeding_effect_aggregate.csv',index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--comparator',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=5)
    args=parser.parse_args()
    try:
        main(args.output,args.comparator,args.workers)
    except Exception as e:
        import traceback
        traceback.print_tb(e.__traceback__)
        raise SystemExit(type(e).__name__)

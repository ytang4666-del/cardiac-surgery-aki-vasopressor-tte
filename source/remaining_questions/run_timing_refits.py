"""Re-estimate the current-AKI and PACU-anchored sensitivities with clustered intervals."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'substantive_followup'))
from audit_pacu_and_discharge import CATALOG, H0, procedure_timing
from run_recovery_proxies import check_frozen_inputs, duckdb, estimator, initialize, replay, estimate, match_labs, restrict_inputs, source_labs
from run_observation_components import sicdb_labs
from run_sicdb_audit import RAW


def current_aki(trials,lab):
    groups={key:g.sort_values(['measured','val','available'],ascending=[False,False,True])
            for key,g in lab[lab.marker.eq('creatinine')].groupby('stay_id')}
    keep=[]
    for d in trials.itertuples(index=False):
        g=groups[d.CaseID]
        cutoff=pd.Timestamp(d.decision_time,unit='s')
        ref=g.loc[g.measured.lt(g.intime),'val'].iloc[0]
        eligible=g.measured.ge(g.intime)&g.available.ge(g.measured)&g.available.le(cutoff)
        latest=g.loc[eligible,'val'].iloc[0]
        if latest-ref>=.3-1e-10 or latest>=1.5*ref-1e-10:
            keep.append(d.trial_id)
    assert len(keep)==1970
    return set(keep)


def sic_timing(out,source):
    a=source['clones'].loc[lambda d:d.database.eq('SICdb')&d.strategy.eq(estimator.STRATEGY_A)]
    fields=['CaseID','ICUOffset','HeartSurgeryBeginOffset','HeartSurgeryEndOffset','HeartSurgeryCPBTime','HeartSurgeryCrossClampTime']
    joined=a.merge(pd.read_csv(RAW/'cases.csv.gz',usecols=fields),on='CaseID',validate='many_to_one')
    labs=sicdb_labs()
    fields=['CaseID','ICUOffset','HeartSurgeryBeginOffset','primary_baseline_offset']
    references=labs[fields].drop_duplicates('CaseID')[['CaseID','primary_baseline_offset']]
    joined=joined.merge(references,on='CaseID',validate='many_to_one')
    onset=pd.read_csv(RAW/'cases.csv.gz',usecols=['CaseID'])  # confirm release-case coverage without exporting keys
    assert joined.CaseID.isin(onset.CaseID).all()
    recorded=(joined.HeartSurgeryEndOffset.ge(joined.HeartSurgeryBeginOffset))
    qualifying_labs=labs[labs.creatinine.ge(labs.reference+.3)|labs.creatinine.ge(1.5*labs.reference)]
    first=qualifying_labs[qualifying_labs.seconds.ge(0)].groupby('CaseID').seconds.min()
    first_recorded=joined.CaseID.map(first)
    assert first_recorded.notna().all()
    rows=[]
    for metric,mask in [
        ('valid_surgery_interval',recorded),
        ('qualifying_creatinine_after_recorded_surgery_end',recorded & (first_recorded+joined.ICUOffset).gt(joined.HeartSurgeryEndOffset)),
        ('reference_before_surgery_begin',joined.primary_baseline_offset.lt(joined.HeartSurgeryBeginOffset)),
        ('recorded_positive_bypass_time',joined.HeartSurgeryCPBTime.gt(0)),
        ('recorded_positive_cross_clamp_time',joined.HeartSurgeryCrossClampTime.gt(0)),
    ]:
        rows.append(dict(metric=metric,decisions=int(mask.sum()),patients=joined.loc[mask,'PatientID'].nunique(),
                         total_decisions=len(joined),total_patients=joined.PatientID.nunique()))
    pd.DataFrame(rows).to_csv(out/'sicdb_actual_surgery_aggregate.csv',index=False)


def main(out,archive,workers):
    check_frozen_inputs()
    out.mkdir(parents=True,exist_ok=True)
    inputs=estimator.load_inputs()
    sic_timing(out,inputs)
    all_mimic={k:d[d.database.eq('MIMIC')].copy() for k,d in inputs.items()}
    arms=all_mimic['clones'].loc[lambda d:d.strategy.eq(estimator.STRATEGY_A)]
    linked=match_labs()
    available=set(linked.loc[linked.seconds_from_available.ge(0),'trial_id'])
    cleared=arms[arms.trial_id.isin(available)]
    still_aki=current_aki(cleared,source_labs())
    with duckdb.connect(str(CATALOG),read_only=True) as con:
        con.execute("SET threads=2")
        transfers=procedure_timing(out,con)
    cases=set(transfers.loc[transfers.n.eq(1)&transfers.aki_onset_time.gt(transfers.latest_pacu),'stay_id'])
    pacu=set(arms.loc[arms.CaseID.isin(cases),'trial_id'])
    scenarios={'aki_still_present_at_result_available_T0':still_aki,'pacu_exit_precedes_qualifying_specimen':pacu}
    bootstrap=pd.read_csv(archive).pivot(index='attempt',columns='analysis',values='RD').sort_index()
    references={'aki_still_present_at_result_available_T0':'available_original','pacu_exit_precedes_qualifying_specimen':'V10_original'}
    cfg=estimator.AnalysisConfig('timing_refits',database='MIMIC')
    subjects=estimator.subject_list_for_config(all_mimic,cfg,'MIMIC')
    rng=np.random.default_rng(estimator.PRIMARY_SEED)
    draws=[(i,rng.choice(subjects,len(subjects),replace=True)) for i in range(1,1001)]
    assert len(bootstrap)==1000
    refs={'V10_original':all_mimic,'available_original':restrict_inputs(all_mimic,available)}
    ref_est={}
    for label,data in refs.items():
        clones=estimator.make_common_or_broader_outcomes(data['clones'],cfg.endpoint)
        ref_est[label]=estimate(data,clones,[],None,verify=True)['RD']
        for idx in (1,500,1000):
            counts=pd.Series(draws[idx-1][1]).value_counts().astype(float)
            old=estimate(data,clones,[],counts,verify=True)
            np.testing.assert_allclose(old['RD'],bootstrap.loc[idx,label],atol=1e-9,rtol=0)
    work={}
    points={}
    for label,ids in scenarios.items():
        data=restrict_inputs(all_mimic,ids)
        clones=estimator.make_common_or_broader_outcomes(data['clones'],cfg.endpoint)
        patients=set(estimator.subject_list_for_config(data,cfg,'MIMIC'))
        point=estimate(data,clones,[],None,verify=True)
        pts=dict(analysis=label,comparator=references[label],patients=len(patients),decisions=len(ids),**point)
        print(label,len(patients),len(ids),point['RD'],flush=True)
        points[label]=pts
        work[label]=(data,clones,[],patients)
    rows=[]
    with ProcessPoolExecutor(max_workers=workers,initializer=initialize,initargs=(work,)) as pool:
        jobs=[pool.submit(replay,draws[i:i+20]) for i in range(0,1000,20)]
        for i,future in enumerate(as_completed(jobs),1):
            rows.extend(future.result())
            if i%10==0:
                print('Completed timing batches:',i,flush=True)
    all_results=pd.DataFrame(rows).sort_values(['analysis','attempt'])
    for label,point in points.items():
        result=all_results.loc[all_results.analysis.eq(label)].copy()
        comparator=references[label]
        result['comparator_RD']=result.attempt.map(bootstrap[comparator])
        result['delta_RD']=result.RD-result.comparator_RD
        all_results.loc[result.index,['comparator_RD','delta_RD']]=result[['comparator_RD','delta_RD']]
        good=result[result.valid.eq(1)]
        assert len(result)==1000
        point.update(attempted=len(result),valid=len(good),failed=len(result)-len(good),
                     comparator_RD=ref_est[comparator],delta_RD=point['RD']-ref_est[comparator])
        for metric in ('A_risk','B_risk','RD','RR','delta_RD'):
            point[metric+'_lower'],point[metric+'_upper']=good[metric].quantile([.025,.975])
    all_results.to_csv(out/'timing_draws_aggregate.csv',index=False)
    pd.DataFrame(points.values()).to_csv(out/'timing_effect_aggregate.csv',index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--comparator',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    try:
        main(args.output,args.comparator,args.workers)
    except Exception as e:
        import traceback
        traceback.print_tb(e.__traceback__)
        raise SystemExit(type(e).__name__)

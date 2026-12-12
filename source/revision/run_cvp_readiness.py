"""Replay historically defined prior-hour CVP/MPP with a local cache and bootstrap."""
import os
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, LOCAL_CATALOG, SIC_PROJECT, check_frozen_inputs, duckdb
from run_sicdb_audit import RAW
from run_physiology_intervals import estimate_subsets


def chart_source(trials):
    d=trials.loc[trials.database.eq('MIMIC'),['trial_id','stay_id','decision_time_dt']].copy()
    sql="""WITH windows AS (
      SELECT stay_id,min(decision_time_dt)-interval '1 hour' AS lo,max(decision_time_dt)+interval '6 hours' AS hi
      FROM d GROUP BY stay_id
    ), items AS (
      SELECT i.itemid,CASE WHEN i.itemid='220074' THEN 'CVP'
        WHEN lower(i.label) IN ('cardiac index','cardiac index (ci)') THEN 'cardiac_index'
        WHEN lower(i.label) LIKE '%cardiac output%' AND lower(i.label) NOT LIKE '%device%' THEN 'cardiac_output'
        WHEN lower(i.label) IN ('svo2','scvo2','mixed venous o2 saturation','central venous o2 saturation')
          THEN 'venous_saturation' END AS type
      FROM mimiciv_icu.d_items i
    )
    SELECT w.stay_id,try_cast(c.charttime AS TIMESTAMP) AS charttime,
           try_cast(c.storetime AS TIMESTAMP) AS storetime,try_cast(c.valuenum AS DOUBLE) AS valuenum,i.type
    FROM windows w JOIN mimiciv_icu.chartevents c ON c.stay_id=cast(w.stay_id AS VARCHAR)
    JOIN items i ON c.itemid=i.itemid AND i.type IS NOT NULL
    AND c.charttime>=strftime(w.lo,'%Y-%m-%d %H:%M:%S')
    AND c.charttime<=strftime(w.hi,'%Y-%m-%d %H:%M:%S')
    WHERE try_cast(c.valuenum AS DOUBLE) IS NOT NULL"""
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as c:
        c.execute('SET threads=2')
        c.register('d',d)
        rows=c.execute(sql).df()
    joined=d.merge(rows,on='stay_id',how='inner',validate='many_to_many')
    bounded=joined[joined.charttime.ge(joined.decision_time_dt-pd.Timedelta(hours=1))&
                   joined.charttime.le(joined.decision_time_dt+pd.Timedelta(hours=6))]
    t0=bounded[bounded.charttime.lt(bounded.decision_time_dt)&bounded.storetime.lt(bounded.decision_time_dt)]
    a=t0.groupby('type',as_index=False).agg(decisions_covered=('trial_id','nunique'),
                                         stays_covered=('stay_id','nunique')).set_index('type')
    a=a.reindex(['CVP','cardiac_index','cardiac_output','venous_saturation'],fill_value=0)
    a.assign(decisions_total=len(d),stays_total=d.stay_id.nunique()).to_csv(
        HERE/'mimic_predecision_perfusions_aggregate.csv')
    return bounded[bounded.type.eq('CVP')&bounded.valuenum.between(0,40)]


def main():
    check_frozen_inputs()
    os.environ['SICDB_RAW_DIR']=str(RAW)
    import s4c_r1_mpp_semantic_repair as legacy
    from s0_feasibility import load_map_entries
    legacy.SICDB_RAW_DIR=RAW
    trials=legacy.load_trial_info()
    points=legacy.load_point_rows()
    cvp=chart_source(trials)
    cases=pd.read_csv(RAW/'cases.csv.gz',usecols=['CaseID','ICUOffset'])
    sic=trials.loc[trials.database.eq('SICdb')]
    cases=cases[cases.CaseID.isin(sic.CaseID)].copy()
    cases['aki_onset_t_icu']=0. # load_map_entries uses fixed -6 to 90h filter.
    map_entries,_,_=load_map_entries(cases)
    offsets=cases.set_index('CaseID').ICUOffset.to_dict()
    sic_cvp=legacy.load_sicdb_cvp(set(offsets),offsets)
    panel=legacy.build_mpp_panel(points,trials,cvp,sic_cvp,map_entries)
    rebuilt=legacy.summarize_mpp_trajectory(panel)
    source=SIC_PROJECT/'outputs/phaseS4c_r1_mpp_semantic_repair/S4Cr1_03_time_local_mpp_trajectory.csv'
    original=pd.read_csv(source)
    audit=rebuilt.merge(original,on=['database','strategy','hour'],suffixes=('_local','_archive'),validate='one_to_one')
    nums=['mpp_observed_rows','unique_patients_observed','weighted_mean_cvp_mean','weighted_mean_mpp']
    delta=[]
    for key,g in audit.groupby('database'):
        for name in nums:
            delta.append(dict(database=key,metric=name,max_absolute_difference=(
                g[name+'_local']-g[name+'_archive']).abs().max()))
    pd.DataFrame(delta).to_csv(HERE/'cvp_mpp_archive_agreement_aggregate.csv',index=False)
    panel=panel.rename(columns={'assignment_hour':'hour'})
    panel['cvp_on_mpp_support']=panel.cvp_mean_prev1h.where(panel.mpp.notna())
    metrics=[('mean_CVP_on_MPP_support','cvp_on_mpp_support','point_weight'),
             ('mean_MPP','mpp','point_weight')]
    output=pd.DataFrame(estimate_subsets(panel,metrics))
    output.to_csv(HERE/'cvp_mpp_intervals_aggregate.csv',index=False)
    print(pd.DataFrame(delta).to_string(index=False),flush=True)


if __name__=='__main__':
    main()

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

import duckdb
import pandas as pd

HERE = Path(__file__).resolve().parent
revision = HERE.parent/'revision' if HERE.parent.name=='source' else HERE.parents[1]/'perioperative_revision_data_audit'
sys.path.insert(0,str(revision))
from run_mimic_audit import ROOT,estimator,match_labs,LOCAL_CATALOG,check_frozen_inputs

def connect():
    c=duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'), read_only=True)
    c.execute('SET threads=2')
    return c

def main(output):
    check_frozen_inputs()
    linked=match_labs()
    keep=set(linked.loc[linked.seconds_from_available.ge(0),'trial_id'])
    h=estimator.load_inputs()['hourly']
    h=h.loc[h.database.eq('MIMIC') & h.trial_id.isin(keep)].copy()
    cols=['trial_id','case_id','subject_id','strategy','model_state','row_start']
    t0=h.loc[h.row_start.eq(h.decision_time),cols].drop_duplicates('trial_id').assign(strategy='T0',model_state='T0')
    risk=h.loc[h.risk_set_included.eq(1),cols].copy()
    assert len(keep)==len(t0)==2014 and len(risk)==23475,(len(keep),len(t0),len(risk))
    cuts=pd.concat([t0,risk],ignore_index=True)
    cuts['m']=pd.to_datetime(cuts.row_start,unit='s')
    cuts['seq']=cuts.index
    bounds=cuts.groupby('case_id',as_index=False).agg(lo=('m','min'),hi=('m','max'))
    echo=pd.read_csv(ROOT/'output/csa_aki_deresus_phase3g_r1_echo_source_repair_20260926/04_decision_cardiac_function_by_trial.csv',
                     usecols=['trial_id','preicu_lvef','preicu_rv_abnormal','preicu_echo_time','admittime'])
    e=t0[['trial_id','subject_id']].merge(echo,on='trial_id',validate='one_to_one')
    et=pd.to_datetime(e.preicu_echo_time)
    admit=pd.to_datetime(e.admittime)
    prev=et.lt(admit)
    out=[]
    for label,ok in [('LVEF_before_ICU',e.preicu_lvef.notna()),('LVEF_before_admission',prev & e.preicu_lvef.notna()),
                     ('RV_before_admission',prev & e.preicu_rv_abnormal.notna())]:
        days=(admit[ok]-et[ok]).dt.total_seconds()/86400
        med=round(days.median(),2) if label!='LVEF_before_ICU' else None
        out.append(dict(scope='T0',state='all',measure=label,eligible_rows=len(e),
                        observed_rows=int(ok.sum()),patients_observed=e.loc[ok,'subject_id'].nunique(),
                        median_days_to_admission=med))

    def query(table, times, condition, select, fields, event_match):
        sql=f"""WITH src AS MATERIALIZED (
          SELECT b.case_id, {select}
          FROM bounds b JOIN mimiciv_icu.{table} src ON src.stay_id=cast(b.case_id AS VARCHAR)
          WHERE {times} AND {condition}
        )
        SELECT cut.seq,{fields} FROM cuts cut LEFT JOIN src v
          ON cut.case_id=v.case_id AND {event_match}
        GROUP BY cut.seq"""
        with connect() as c:
            c.register('cuts',cuts)
            c.register('bounds',bounds)
            return c.execute(sql).df()
    event_times="""src.charttime>=strftime(b.lo-INTERVAL '6 hours','%Y-%m-%d %H:%M:%S')
          AND src.charttime<strftime(b.hi,'%Y-%m-%d %H:%M:%S')"""
    prior="v.ct>=cut.m-INTERVAL '6 hours' AND v.ct<cut.m"
    entered="st>=ct AND st<cut.m"

    def chart():
        return query('chartevents',event_times,"src.itemid IN ('220074','220088','224842','228368','228369','223772','226541','227549')",
          """src.itemid AS id, try_cast(src.charttime AS TIMESTAMP) ct, try_cast(src.storetime AS TIMESTAMP) st,
             try_cast(src.valuenum AS DOUBLE) val, lower(trim(coalesce(src.valueuom,''))) AS unit""",
          f"""count(*) FILTER (WHERE id='220074' AND unit='mmhg' AND val BETWEEN 0 AND 40 AND ct>=cut.m-INTERVAL '1 hour' AND {entered}) AS CVP_1h,
          count(*) FILTER (WHERE id IN ('220088','224842','228369') AND unit='l/min' AND val BETWEEN .5 AND 20 AND {entered}) AS CO_6h,
          count(*) FILTER (WHERE id IN ('220088','224842','228369') AND unit='l/min' AND val BETWEEN .5 AND 20 AND ct>=cut.m-INTERVAL '1 hour' AND {entered}) AS CO_1h,
          count(*) FILTER (WHERE id='228368' AND unit IN ('l/min/m2','l/min/m²') AND val BETWEEN .5 AND 10 AND {entered}) AS CI_6h,
          count(*) FILTER (WHERE id IN ('223772','226541','227549') AND unit='%' AND val BETWEEN 20 AND 100 AND {entered}) AS Venous_6h""", prior)

    def outputs():
        drain="id IN ('226588','226589','226590','226591','226592','226593','226595','229413','229414')"
        urine="id IN ('226559','226560','226561','226584','226563','226564','226565','226567','226557','226558','227489')"
        return query('outputevents',event_times,"lower(trim(src.valueuom))='ml' AND try_cast(src.value AS DOUBLE)>=0",
          """src.itemid AS id, try_cast(src.charttime AS TIMESTAMP) ct, try_cast(src.storetime AS TIMESTAMP) st""",
          f"""count(*) FILTER (WHERE {drain}) AS Drain_chart_6h,
          count(*) FILTER (WHERE {drain} AND {entered}) AS Drain_entered_6h,
          count(distinct floor(epoch(cut.m-ct)/3600)) FILTER (WHERE {urine}) AS Urine_bins_charted,
          count(distinct floor(epoch(cut.m-ct)/3600)) FILTER (WHERE {urine} AND {entered}) AS Urine_bins_entered""",
          prior+" AND v.ct>cut.m-INTERVAL '6 hours'")

    def intakes():
        products="id IN ('220970','220996','225168','225170','225171','226368','226369','226370','226371')"
        return query('inputevents',"""src.starttime<strftime(b.hi,'%Y-%m-%d %H:%M:%S')
         AND src.endtime>=strftime(b.lo-INTERVAL '6 hours','%Y-%m-%d %H:%M:%S')""",
          """lower(trim(src.amountuom))='ml' AND try_cast(src.amount AS DOUBLE)>0
          AND lower(coalesce(src.statusdescription,'')) NOT IN ('rewritten','cancelled','canceled')""",
          """src.itemid AS id, try_cast(src.starttime AS TIMESTAMP) ct,
          try_cast(src.endtime AS TIMESTAMP) en, try_cast(src.storetime AS TIMESTAMP) st""",
          f"""count(*) FILTER (WHERE {products}) AS Transfusion_charted_6h,
          count(*) FILTER (WHERE {products} AND st<cut.m) AS Transfusion_entered_6h,
          count(*) FILTER (WHERE st<cut.m) AS Intake_records""",
          prior+" AND v.en>=v.ct AND v.en<cut.m")

    with ThreadPoolExecutor(max_workers=2) as pool:
        pending=[pool.submit(fn) for fn in (chart,outputs,intakes)]
        data=[f.result() for f in pending]
    g=cuts[['seq','strategy','model_state','subject_id']].copy()
    metrics=[]
    for a in data:
        g=g.merge(a,on='seq',validate='one_to_one')
        metrics.extend(c for c in a if c!='seq' and not c.startswith('Urine_bins') and c!='Intake_records')
    g['Urine_complete_entered']=g.Urine_bins_entered.eq(6)
    g['Urine_complete_charted']=g.Urine_bins_charted.eq(6)
    g['Urine_complete_with_intake_record']=g.Urine_complete_entered & g.Intake_records.gt(0)
    metrics.extend(['Urine_complete_charted','Urine_complete_entered','Urine_complete_with_intake_record'])
    for label, b in g.groupby('strategy',sort=False):
        periods = [('all',b)]
        if label != 'T0':
            periods.extend(b.groupby('model_state'))
        for state,batch in periods:
            for field in metrics:
                present=batch[field].gt(0)
                out.append(dict(scope=label,state=state,measure=field,eligible_rows=len(batch),
                                observed_rows=int(present.sum()),
                                patients_observed=batch.loc[present,'subject_id'].nunique()))
    pd.DataFrame(out).to_csv(output,index=False)
    print('Coverage audit complete. Exported aggregate counts.',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    try:
        main(args.output)
    except Exception as exc:
        print('Aggregate audit failed:',type(exc).__name__,file=sys.stderr,flush=True)
        raise SystemExit(1)

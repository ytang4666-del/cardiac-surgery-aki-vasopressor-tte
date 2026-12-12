"""Construct pre-assessment haemoglobin and completed blood-product features."""
from pathlib import Path

import pandas as pd

HGB = 'haemoglobin_latest_24h'
SLOPE = 'haemoglobin_change_per_h'
BLOOD = 'completed_blood_products_ml_6h'
TERMS = [HGB,SLOPE,BLOOD]
PRODUCTS = "'220970','220971','220996','221013','225168','225170','225171','226368','226369','226370','226371','227070','227071','227072'"


def measurements(panel, duckdb, catalog, h0):
    cut = panel[['case_id','row_start']].drop_duplicates().assign(moment=lambda d: pd.to_datetime(d.row_start,unit='s'))
    with duckdb.connect(str(catalog),read_only=True) as con:
        con.execute("SET threads=3")
        con.register('cut',cut)
        con.register('cohort',pd.read_csv(h0,usecols=['stay_id','subject_id','hadm_id']).drop_duplicates())
        hgb = con.execute("""
            WITH bounds AS (
              SELECT case_id, min(moment)-INTERVAL '24 hours' AS lo,max(moment) AS hi
              FROM cut GROUP BY 1
            ), source AS MATERIALIZED (
              SELECT b.case_id,try_cast(l.charttime AS TIMESTAMP) AS charted,
                try_cast(l.storetime AS TIMESTAMP) AS stored,try_cast(l.valuenum AS DOUBLE) AS val
              FROM bounds b JOIN cohort k ON k.stay_id=b.case_id
              JOIN mimiciv_hosp.labevents l ON l.subject_id=cast(k.subject_id AS VARCHAR)
              AND l.hadm_id=cast(k.hadm_id AS VARCHAR)
              WHERE l.itemid IN ('50811','51222','51640') AND lower(trim(l.valueuom))='g/dl'
                AND try_cast(l.valuenum AS DOUBLE) BETWEEN 2 AND 25
                AND l.charttime>=strftime(b.lo,'%Y-%m-%d %H:%M:%S')
                AND l.charttime<strftime(b.hi,'%Y-%m-%d %H:%M:%S')
            ), times AS (
              SELECT c.case_id,c.row_start,s.charted,median(DISTINCT s.val) AS val
              FROM cut c JOIN source s USING(case_id)
              WHERE s.charted>=c.moment-INTERVAL '24 hours' AND s.charted<c.moment
                AND s.stored>=s.charted AND s.stored<c.moment
              GROUP BY ALL
            ), latest AS (
              SELECT *, row_number() OVER (PARTITION BY case_id,row_start ORDER BY charted DESC) AS n
              FROM times
            ), two AS (
              SELECT case_id,row_start,max(val) FILTER(WHERE n=1) AS newest, max(val) FILTER(WHERE n=2) AS previous,
                epoch(max(charted)-min(charted))/3600 AS span
              FROM latest WHERE n<=2 GROUP BY ALL
            ) SELECT case_id,row_start,newest AS haemoglobin_latest_24h,
                CASE WHEN span>=1 THEN (newest-previous)/span END AS haemoglobin_change_per_h FROM two
        """).df()
        products = con.execute(f"""
            WITH bounds AS (
              SELECT case_id,min(moment)-INTERVAL '6 hours' AS lo,max(moment) AS hi FROM cut GROUP BY 1
            ), source AS MATERIALIZED (
              SELECT b.case_id,e.itemid,e.orderid,e.linkorderid,try_cast(e.starttime AS TIMESTAMP) AS started,
                try_cast(e.endtime AS TIMESTAMP) AS ended,try_cast(e.storetime AS TIMESTAMP) AS stored,
                try_cast(e.amount AS DOUBLE) AS amount
              FROM bounds b JOIN mimiciv_icu.inputevents e ON e.stay_id=cast(b.case_id AS VARCHAR)
              WHERE e.starttime>=strftime(b.lo,'%Y-%m-%d %H:%M:%S') AND e.starttime<strftime(b.hi,'%Y-%m-%d %H:%M:%S')
                AND e.itemid IN ({PRODUCTS}) AND lower(trim(e.amountuom))='ml' AND try_cast(e.amount AS DOUBLE)>0
                AND lower(coalesce(e.statusdescription,'')) NOT IN ('rewritten','cancelled','canceled')
            ), eligible AS (
              SELECT c.case_id,c.row_start,s.itemid,s.orderid,s.linkorderid,s.started,s.ended,s.stored,s.amount
              FROM cut c JOIN source s USING(case_id)
              WHERE s.started>=c.moment-INTERVAL '6 hours'
                AND s.ended>=s.started AND s.ended<c.moment AND s.stored>=s.started AND s.stored<c.moment
              QUALIFY stored=max(stored) OVER (
                PARTITION BY c.case_id,c.row_start,s.itemid,s.orderid,s.linkorderid,s.started,s.ended)
            ), dedup AS (
              SELECT case_id,row_start,itemid,orderid,linkorderid,started,ended,median(DISTINCT amount) AS amount
              FROM eligible GROUP BY ALL
            ) SELECT case_id,row_start,sum(amount) AS completed_blood_products_ml_6h
                FROM dedup GROUP BY ALL
        """).df()
    return cut[['case_id','row_start']].merge(hgb,on=['case_id','row_start'],how='left',validate='one_to_one').merge(
        products,on=['case_id','row_start'],how='left',validate='one_to_one'
    )

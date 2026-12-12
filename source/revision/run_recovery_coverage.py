"""Summarize decision-time laboratory availability using pre-decision system timestamps."""
from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, duckdb


def main():
    h0=ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
    query='''WITH trials AS (
        SELECT DISTINCT trial_id,subject_id,hadm_id,decision_time FROM read_csv_auto(?)
    ), bounds AS (
        SELECT subject_id,hadm_id,min(decision_time)-INTERVAL '24 hours' AS low,
            max(decision_time) AS high FROM trials GROUP BY ALL
    ), items AS (
        SELECT itemid,lower(label) AS marker FROM mimiciv_hosp.d_labitems
        WHERE lower(fluid)='blood' AND lower(label) IN ('creatinine','lactate')
    ), labs AS (
        SELECT b.subject_id,b.hadm_id,i.marker,try_cast(l.charttime AS TIMESTAMP) AS measured,
            try_cast(l.storetime AS TIMESTAMP) AS available
        FROM bounds b JOIN mimiciv_hosp.labevents l ON l.subject_id=cast(b.subject_id AS VARCHAR)
          AND l.hadm_id=cast(b.hadm_id AS VARCHAR) AND l.charttime>=strftime(b.low,'%Y-%m-%d %H:%M:%S')
          AND l.charttime<strftime(b.high,'%Y-%m-%d %H:%M:%S')
        JOIN items i ON l.itemid=i.itemid
        WHERE (i.marker='creatinine' AND try_cast(l.valuenum AS DOUBLE) BETWEEN 0.1 AND 20)
           OR (i.marker='lactate' AND try_cast(l.valuenum AS DOUBLE) BETWEEN 0.1 AND 30)
    ), counts AS (
        SELECT t.trial_id,t.subject_id,m.marker,
            count(DISTINCT l.measured) FILTER(WHERE l.available>=l.measured AND l.available<t.decision_time) AS usable_24h,
            count(DISTINCT l.measured) FILTER(WHERE l.available>=l.measured AND l.available<t.decision_time
                AND l.measured>=t.decision_time-INTERVAL '6 hours') AS usable_6h,
            count(DISTINCT l.measured) AS collected_24h
        FROM trials t CROSS JOIN (SELECT DISTINCT marker FROM items) m
        LEFT JOIN labs l ON l.subject_id=t.subject_id AND l.hadm_id=t.hadm_id AND l.marker=m.marker
          AND l.measured<t.decision_time AND l.measured>=t.decision_time-INTERVAL '24 hours'
        GROUP BY ALL
    ) SELECT marker,count(*) AS decisions,count(DISTINCT subject_id) AS patients,
        count(*) FILTER(WHERE collected_24h>0) AS decisions_collected_24h,
        count(*) FILTER(WHERE usable_24h>0) AS decisions_with_result_24h,
        count(*) FILTER(WHERE usable_6h>0) AS decisions_with_result_6h,
        count(*) FILTER(WHERE usable_24h>=2) AS decisions_with_two_times_24h,
        count(DISTINCT subject_id) FILTER(WHERE usable_24h>0) AS patients_with_result_24h
    FROM counts GROUP BY marker ORDER BY marker'''
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as c:
        c.execute('SET threads=2')
        coverage=c.execute(query,[str(h0)]).df()
    coverage.to_csv(HERE/'mimic_recovery_labs_coverage.csv',index=False)
    print(coverage.to_string(index=False),flush=True)

if __name__=='__main__':
    main()

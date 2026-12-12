"""Read MIMIC-IV 3.1 labs for frozen V10 stays. Rows stay in local process memory."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'revision'))
from run_mimic_audit import ROOT, LOCAL_CATALOG, duckdb, check_frozen_inputs, estimator


def source_labs():
    h0 = ROOT / 'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
    query = '''WITH frozen AS (
        SELECT DISTINCT subject_id, hadm_id, stay_id, decision_time FROM read_csv_auto(?)
    ), bounds AS (
        SELECT subject_id, hadm_id, stay_id, min(decision_time) AS first_decision,
            max(decision_time) + INTERVAL '6 hours' AS last_cutoff FROM frozen GROUP BY ALL
    ), selected AS (
        SELECT b.subject_id,b.hadm_id,b.stay_id,b.first_decision,b.last_cutoff,
            cast(i.intime AS TIMESTAMP) AS intime FROM bounds b JOIN mimiciv_icu.icustays i
            ON i.subject_id=cast(b.subject_id AS VARCHAR) AND i.hadm_id=cast(b.hadm_id AS VARCHAR)
            AND i.stay_id=cast(b.stay_id AS VARCHAR)
    ), items AS (
        SELECT itemid,lower(label) AS marker FROM mimiciv_hosp.d_labitems
        WHERE lower(fluid)='blood' AND lower(label) IN ('creatinine','lactate')
    ), labs AS (
        SELECT s.subject_id,s.hadm_id,s.stay_id,s.intime,i.marker,l.hadm_id AS lab_hadm_id,
            l.labevent_id,l.itemid,l.valueuom,try_cast(l.charttime AS TIMESTAMP) AS measured,
            try_cast(l.storetime AS TIMESTAMP) AS available,try_cast(l.valuenum AS DOUBLE) AS val
        FROM mimiciv_hosp.labevents l JOIN selected s ON l.subject_id=cast(s.subject_id AS VARCHAR)
        JOIN items i ON i.itemid=l.itemid
        WHERE l.charttime>=strftime(s.intime - INTERVAL '30 days','%Y-%m-%d %H:%M:%S')
          AND l.charttime<strftime(s.last_cutoff,'%Y-%m-%d %H:%M:%S')
          AND (i.marker='creatinine' OR l.hadm_id=cast(s.hadm_id AS VARCHAR))
    ) SELECT * FROM labs WHERE (marker='creatinine' AND val BETWEEN 0.1 AND 20)
            OR (marker='lactate' AND val BETWEEN 0.1 AND 30)'''
    catalog = LOCAL_CATALOG / 'catalog/clinical_raw_2026-11-23.duckdb'
    with duckdb.connect(str(catalog),read_only=True) as con:
        con.execute('SET threads=3')
        return con.execute(query,[str(h0)]).df()


if __name__=='__main__':
    check_frozen_inputs()
    labs=source_labs()
    print(labs.groupby('marker').agg(rows=('val','size'),patients=('subject_id','nunique')).to_string(),flush=True)

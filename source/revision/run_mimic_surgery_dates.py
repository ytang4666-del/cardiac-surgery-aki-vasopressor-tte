"""Reapply the V10 calendar-date cardiac surgery classification on frozen stays."""
import re
from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, duckdb, estimator


def procedure_query(source):
    marker = 'CREATE TABLE work.csa_vaso_tte_source_procedures AS\n'
    sql = source.split(marker, 1)[1].split(';', 1)[0]
    sql = sql.replace(':"hosp_schema".', 'mimiciv_hosp.')
    sql = sql.replace("regexp_replace(upper(p.icd_code::text), '[^0-9A-Z]', '', 'g')", "regexp_replace(upper(p.icd_code), '[^0-9A-Z]', '', 'g')")
    sql = sql.replace('p.icd_version,', 'cast(p.icd_version AS INTEGER) AS icd_version,')
    return re.sub(r"(\b(?:icd_clean|title_clean)\b)\s+(!?~)\s+('[^']*')",
                  lambda m: ('NOT ' if m[2]=='!~' else '') + f'regexp_matches({m[1]}, {m[3]})',sql)


def main():
    path=ROOT/'sql/56_csa_vaso_tte_v3_1_preccw_gate.sql'
    assert estimator.sha256_file(path)=='3c9df6282e2a54c2b8f63f2226ab527ac971b7f26f974ed7b61b72466f1e124c'
    h0=ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
    source=path.read_text()
    query='''WITH frozen AS (
        SELECT DISTINCT subject_id, hadm_id, stay_id, aki_onset_time FROM read_csv_auto(?)
    ), stays AS (
        SELECT f.*,try_cast(i.intime AS TIMESTAMP) AS intime
        FROM frozen f JOIN mimiciv_icu.icustays i ON i.stay_id=cast(f.stay_id AS VARCHAR)
          AND i.hadm_id=cast(f.hadm_id AS VARCHAR) AND i.subject_id=cast(f.subject_id AS VARCHAR)
    ), procedure_flags AS ('''+procedure_query(source)+'''), surgery AS (
        SELECT s.*,min(p.chartdate) AS procedure_chartdate
        FROM stays s LEFT JOIN procedure_flags p ON p.subject_id=cast(s.subject_id AS VARCHAR)
          AND p.hadm_id=cast(s.hadm_id AS VARCHAR) AND p.chartdate BETWEEN cast(s.intime AS DATE)-1 AND cast(s.intime AS DATE)
          AND (p.is_cabg OR p.is_valve OR p.is_aortic OR p.is_other_cardiac_surgery)
          AND NOT p.is_non_surgical_cardiac AND NOT p.is_support_or_transplant
        GROUP BY ALL
    ), baseline AS (
        SELECT s.stay_id,l.charttime
        FROM surgery s JOIN mimiciv_hosp.labevents l ON l.subject_id=cast(s.subject_id AS VARCHAR)
          AND l.charttime>=strftime(s.intime - INTERVAL '30 days','%Y-%m-%d %H:%M:%S')
          AND l.charttime<strftime(s.intime,'%Y-%m-%d %H:%M:%S')
          AND try_cast(l.valuenum AS DOUBLE) BETWEEN 0.1 AND 20
        JOIN mimiciv_hosp.d_labitems d ON d.itemid=l.itemid AND lower(d.label)='creatinine' AND lower(d.fluid)='blood'
        QUALIFY row_number() OVER(PARTITION BY s.stay_id ORDER BY l.charttime DESC,try_cast(l.valuenum AS DOUBLE) DESC)=1
    ) SELECT count(*) AS stays,count(s.procedure_chartdate) AS surgery_date_matched,
         count(*) FILTER(WHERE cast(s.intime AS DATE)=s.procedure_chartdate) AS surgery_same_calendar_day_as_icu,
         count(*) FILTER(WHERE cast(s.aki_onset_time AS DATE)=s.procedure_chartdate) AS onset_same_calendar_day_as_surgery,
         count(*) FILTER(WHERE cast(s.aki_onset_time AS DATE)>s.procedure_chartdate) AS onset_later_calendar_day_than_surgery,
         count(*) FILTER(WHERE cast(b.charttime AS DATE)<s.procedure_chartdate) AS baseline_before_surgery_date,
         count(*) FILTER(WHERE cast(b.charttime AS DATE)=s.procedure_chartdate) AS baseline_on_surgery_date,
         count(*) FILTER(WHERE cast(b.charttime AS DATE)>s.procedure_chartdate) AS baseline_after_surgery_date
    FROM surgery s LEFT JOIN baseline b USING(stay_id)'''
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as c:
        c.execute('SET threads=2')
        data=c.execute(query,[str(h0)]).df()
    print(data.to_string(index=False),flush=True)
    data.to_csv(HERE/'mimic_surgery_date_aggregate.csv',index=False)

if __name__=='__main__':
    main()

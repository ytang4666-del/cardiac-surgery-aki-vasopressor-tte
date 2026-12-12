"""Independently screen timestamped and billing ECMO records for the V10 MIMIC-IV cohort."""
import argparse
from pathlib import Path

from audit_pacu_and_discharge import CATALOG, H0
from run_mimic_audit import check_frozen_inputs, duckdb

AUDIT = """
WITH decisions AS MATERIALIZED (
    SELECT DISTINCT trial_id, subject_id, hadm_id, decision_time FROM read_csv_auto(?)
), bounds AS (
    SELECT hadm_id, min(decision_time) AS lo, max(decision_time)+INTERVAL '6 hours' AS hi
    FROM decisions GROUP BY 1
), procedure_records AS (
    SELECT b.hadm_id, try_cast(p.starttime AS TIMESTAMP) AS clock
    FROM bounds b JOIN mimiciv_icu.procedureevents p ON p.hadm_id=cast(b.hadm_id AS VARCHAR)
    WHERE p.itemid IN ('229529','229530')
      AND p.starttime<=strftime(b.hi,'%Y-%m-%d %H:%M:%S')
      AND coalesce(lower(p.statusdescription),'') NOT IN ('rewritten','cancelled','canceled')
), flow_records AS (
    SELECT b.hadm_id, try_cast(c.charttime AS TIMESTAMP) AS clock
    FROM bounds b JOIN mimiciv_icu.chartevents c ON c.hadm_id=cast(b.hadm_id AS VARCHAR)
    WHERE c.itemid='229270' AND try_cast(c.valuenum AS DOUBLE)>0
      AND c.charttime<=strftime(b.hi,'%Y-%m-%d %H:%M:%S')
), bill_records AS (
    SELECT b.hadm_id,try_cast(p.chartdate AS DATE) AS billed_date
    FROM bounds b JOIN mimiciv_hosp.procedures_icd p ON p.hadm_id=cast(b.hadm_id AS VARCHAR)
    WHERE (p.icd_version='9' AND trim(p.icd_code)='3965')
       OR (p.icd_version='10' AND trim(p.icd_code) IN ('5A15223','5A1522F','5A1522G','5A1522H'))
), matched AS (
    SELECT d.trial_id,d.subject_id,
       EXISTS(SELECT 1 FROM procedure_records r WHERE r.hadm_id=d.hadm_id AND r.clock<=d.decision_time) AS line_before,
       EXISTS(SELECT 1 FROM procedure_records r WHERE r.hadm_id=d.hadm_id AND r.clock>d.decision_time
          AND r.clock<=d.decision_time+INTERVAL '6 hours') AS line_in_window,
       EXISTS(SELECT 1 FROM flow_records r WHERE r.hadm_id=d.hadm_id AND r.clock<=d.decision_time) AS flow_before,
       EXISTS(SELECT 1 FROM flow_records r WHERE r.hadm_id=d.hadm_id AND r.clock>d.decision_time
          AND r.clock<=d.decision_time+INTERVAL '6 hours') AS flow_in_window,
       EXISTS(SELECT 1 FROM bill_records r WHERE r.hadm_id=d.hadm_id) AS bill_in_admission,
       EXISTS(SELECT 1 FROM bill_records r WHERE r.hadm_id=d.hadm_id AND
          r.billed_date BETWEEN cast(d.decision_time AS DATE) AND cast(d.decision_time+INTERVAL '6 hours' AS DATE))
          AS bill_on_window_date
    FROM decisions d
), flags AS (
    SELECT *, line_in_window OR flow_in_window AS any_timestamped_in_window
    FROM matched
)
SELECT metric,count(*) FILTER(WHERE present) AS decisions,count(DISTINCT subject_id) FILTER(WHERE present) AS patients,
       count(*) AS total_decisions,count(DISTINCT subject_id) AS total_patients
FROM flags
UNPIVOT (present FOR metric IN (line_before,line_in_window,flow_before,flow_in_window,
       bill_in_admission,bill_on_window_date,any_timestamped_in_window))
GROUP BY metric ORDER BY metric
"""


def main(output):
    check_frozen_inputs()
    with duckdb.connect(str(CATALOG),read_only=True) as con:
        con.execute("SET threads=3")
        results=con.execute(AUDIT,[str(H0)]).df()
    assert results.total_decisions.eq(2278).all() and results.total_patients.eq(422).all()
    assert len(results)==7
    results.to_csv(output,index=False)
    print(results.to_string(index=False),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    main(parser.parse_args().output)

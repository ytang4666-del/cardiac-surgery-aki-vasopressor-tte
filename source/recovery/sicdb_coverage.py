"""Measure collection-time coverage only. SICdb 1.0.8 has no result release time."""
from pathlib import Path

from read_labs import HERE, duckdb, estimator


def main():
    root=Path('/example/local/SICdb/raw/sicDB-1.0.8')
    lab=root/'laboratory.csv.gz'
    digest=next(line.split()[0] for line in (root/'SHA256SUMS.txt').read_text().splitlines() if line.rstrip().endswith(lab.name))
    assert estimator.sha256_file(lab)==digest
    outcomes=estimator.S13_OUT/'S13_16_clone_outcome_dataset.csv'
    with duckdb.connect(':memory:') as con:
        con.execute('SET threads=2')
        q=con.execute('''WITH decisions AS (
            SELECT DISTINCT trial_id,PatientID,CaseID,decision_time
            FROM read_csv_auto(?) WHERE database='SICdb'
        ), cases AS (SELECT CaseID, ICUOffset FROM read_csv_auto(?)),
        labs AS (
            SELECT CaseID,"Offset" AS lab_seconds,
                CASE WHEN LaboratoryID IN (367,368) THEN 'creatinine' ELSE 'lactate' END AS marker
            FROM read_csv_auto(?)
            WHERE (LaboratoryID IN (367,368) AND try_cast(LaboratoryValue AS DOUBLE) BETWEEN 0.2 AND 20)
               OR (LaboratoryID IN (454,465,657) AND try_cast(LaboratoryValue AS DOUBLE) BETWEEN 0.1 AND 30)
        ), flags AS (
            SELECT d.trial_id,d.PatientID,m.marker,count(DISTINCT l.lab_seconds) AS times_24h,
                count(DISTINCT l.lab_seconds) FILTER(WHERE l.lab_seconds>=d.decision_time+c.ICUOffset-21600) AS times_6h
            FROM decisions d JOIN cases c USING(CaseID)
            CROSS JOIN (VALUES ('creatinine'),('lactate')) m(marker)
            LEFT JOIN labs l ON d.CaseID=l.CaseID AND m.marker=l.marker
                AND l.lab_seconds<d.decision_time+c.ICUOffset AND l.lab_seconds>=d.decision_time+c.ICUOffset-86400
            GROUP BY ALL
        ) SELECT marker,count(*) AS decisions,count(DISTINCT PatientID) AS patients,
                 count(*) FILTER(WHERE times_24h>0) AS collection_before_t0_24h,
                 count(*) FILTER(WHERE times_6h>0) AS collection_before_t0_6h,
                 count(*) FILTER(WHERE times_24h>=2) AS two_different_collection_times_24h
            FROM flags GROUP BY marker ORDER BY marker''',[str(outcomes),str(root/'cases.csv.gz'),str(lab)]).df()
    assert q.decisions.eq(228).all() and q.patients.eq(81).all()
    q.to_csv(HERE/'sicdb_collection_time_coverage.csv',index=False)
    print(q.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

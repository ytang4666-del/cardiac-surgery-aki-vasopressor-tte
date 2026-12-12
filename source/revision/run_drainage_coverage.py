"""Quantify observed drainage before exit from the six-hour assignment window."""
import pandas as pd
from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, check_frozen_inputs, duckdb, estimator
from run_sicdb_audit import RAW
from s0_2_harmonized_pressor_gate import THORAX_DRAIN_IDS


def main():
    check_frozen_inputs()
    c=estimator.load_inputs()['clones']
    c=c[['database','clone_id','strategy','CaseID','PatientID','decision_time','assignment_stop_time']].copy()
    for db in ('MIMIC','SICdb'):
        d=c[c.database.eq(db)].copy()
        if db=='MIMIC':
            con=duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True)
            sql="""WITH recorded AS (
             SELECT d.clone_id,count(*) AS measurements FROM d
             JOIN mimiciv_icu.outputevents o ON o.stay_id=cast(d.CaseID AS VARCHAR)
              AND o.charttime>strftime(to_timestamp(d.decision_time),'%Y-%m-%d %H:%M:%S')
              AND o.charttime<=strftime(to_timestamp(d.assignment_stop_time),'%Y-%m-%d %H:%M:%S')
             JOIN mimiciv_icu.d_items i ON i.itemid=o.itemid
             WHERE regexp_matches(lower(coalesce(i.label,'')),'chest tube|mediastinal|pleural')
             AND try_cast(o.value AS DOUBLE)>=0 GROUP BY d.clone_id)
             SELECT d.*,coalesce(r.measurements,0) AS measurements FROM d LEFT JOIN recorded r USING(clone_id)"""
            params=[]
        else:
            con=duckdb.connect(':memory:')
            ids=','.join(str(x) for x in sorted(THORAX_DRAIN_IDS))
            sql="""WITH recorded AS (
              SELECT d.clone_id,count(*) AS measurements FROM read_csv_auto(?) o
              JOIN d USING(CaseID) JOIN read_csv_auto(?) cases USING(CaseID)
              WHERE DataID IN ("""+ids+""") AND try_cast(Val AS DOUBLE)>=0
              AND o.Offset>cases.ICUOffset+d.decision_time AND o.Offset<=cases.ICUOffset+d.assignment_stop_time
              GROUP BY d.clone_id)
              SELECT d.*,coalesce(r.measurements,0) AS measurements FROM d LEFT JOIN recorded r USING(clone_id)"""
            params=[str(RAW/'data_float_h.csv.gz'),str(RAW/'cases.csv.gz')]
        with con:
            con.execute('SET threads=2')
            con.register('d',d)
            result=con.execute(sql,params).df()
        assert len(result)==len(d)
        rows=[]
        for arm,g in result.groupby('strategy'):
            mask=g.measurements.gt(0)
            rows.append(dict(database=db,strategy=arm,assessment_clones=len(g),
                 assessment_patients=g.PatientID.nunique(),clones_with_drainage_record=int(mask.sum()),
                 patients_with_drainage_record=g.loc[mask,'PatientID'].nunique(),unit_scope='source_field_screen'))
        out=pd.DataFrame(rows)
        out.to_csv(HERE/f'{db.lower()}_drainage_coverage_aggregate.csv',index=False)
        print(out.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

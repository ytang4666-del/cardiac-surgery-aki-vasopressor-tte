"""Collect patient-level clinical baseline denominators and calendar coverage into aggregates."""
import numpy as np
import pandas as pd

from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, check_frozen_inputs, duckdb, estimator
from run_mimic_surgery_dates import procedure_query
from run_sicdb_audit import RAW

H0 = ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926'
ECHO = ROOT/'output/csa_aki_deresus_phase3g_r1_echo_source_repair_20260926'


def mimic():
    procedures=procedure_query((ROOT/'sql/56_csa_vaso_tte_v3_1_preccw_gate.sql').read_text())
    query="""WITH frozen AS (
        SELECT subject_id,hadm_id,stay_id,min(decision_time) AS t0
        FROM read_csv_auto(?) GROUP BY ALL
    ), cases AS (
        SELECT f.*, a.admittime AS admission_timestamp, p.gender,
          try_cast(p.anchor_age AS INTEGER)+year(try_cast(a.admittime AS TIMESTAMP))
          -try_cast(p.anchor_year AS INTEGER) AS age, p.anchor_year_group AS era_proxy,
          try_cast(i.intime AS TIMESTAMP) AS intime
        FROM frozen f JOIN mimiciv_hosp.patients p ON p.subject_id=cast(f.subject_id AS VARCHAR)
        JOIN mimiciv_hosp.admissions a ON a.subject_id=p.subject_id AND a.hadm_id=cast(f.hadm_id AS VARCHAR)
        JOIN mimiciv_icu.icustays i ON i.hadm_id=a.hadm_id AND i.stay_id=cast(f.stay_id AS VARCHAR)
    ), diagnoses AS (
        SELECT c.stay_id,
          bool_or((d.icd_version='10' AND starts_with(d.icd_code,'N18')) OR
                  (d.icd_version='9' AND starts_with(d.icd_code,'585'))) AS prior_ckd,
          bool_or((d.icd_version='10' AND left(d.icd_code,3) IN ('E08','E09','E10','E11','E13')) OR
                  (d.icd_version='9' AND left(d.icd_code,3) IN ('249','250'))) AS prior_diabetes,
          bool_or((d.icd_version='10' AND left(d.icd_code,3) IN ('I10','I11','I12','I13','I15','I16')) OR
                  (d.icd_version='9' AND left(d.icd_code,3) IN ('401','402','403','404','405'))) AS prior_hypertension
        FROM cases c JOIN mimiciv_hosp.admissions a ON a.subject_id=cast(c.subject_id AS VARCHAR)
          AND a.dischtime<c.admission_timestamp AND a.hadm_id<>cast(c.hadm_id AS VARCHAR)
        JOIN mimiciv_hosp.diagnoses_icd d ON d.hadm_id=a.hadm_id
        GROUP BY c.stay_id
    ), proc AS (""" + procedures + """), surgery AS (
        SELECT c.stay_id,bool_or(p.is_cabg) AS CABG,bool_or(p.is_valve) AS valve,
          bool_or(p.is_aortic) AS aortic,bool_or(p.is_other_cardiac_surgery) AS other_cardiac
        FROM cases c JOIN proc p ON p.hadm_id=cast(c.hadm_id AS VARCHAR)
          AND p.chartdate BETWEEN cast(c.intime AS DATE)-1 AND cast(c.intime AS DATE)
          AND (p.is_cabg OR p.is_valve OR p.is_aortic OR p.is_other_cardiac_surgery)
          AND NOT p.is_non_surgical_cardiac AND NOT p.is_support_or_transplant GROUP BY c.stay_id
    ) SELECT c.*,d.* EXCLUDE(stay_id),s.* EXCLUDE(stay_id) FROM cases c
      LEFT JOIN diagnoses d USING(stay_id) LEFT JOIN surgery s USING(stay_id)"""
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as c:
        c.execute('SET threads=2')
        base=c.execute(query,[str(H0/'01_clone_level_dataset.csv')]).df()
    assert len(base)==base.stay_id.nunique()==base.subject_id.nunique()==422
    echo=pd.read_csv(ECHO/'04_decision_cardiac_function_by_trial.csv',usecols=['stay_id','preicu_lvef','preicu_echo_available'])
    assert echo.groupby('stay_id').preicu_lvef.nunique(dropna=False).max()==1
    base=base.merge(echo.drop_duplicates('stay_id'),on='stay_id',how='left',validate='one_to_one')
    base['female']=base.gender.map({'F':True,'M':False})
    return base


def sicdb():
    use=['CaseID','PatientID','AdmissionYear','AgeOnAdmission','Sex','saps3','HeartSurgeryCPBTime']
    columns=['CaseID','PatientID']
    eligible=pd.read_csv(RAW/'cases.csv.gz',usecols=use)
    ids=estimator.load_inputs()['clones']
    ids=ids.loc[ids.database.eq('SICdb'),columns].drop_duplicates()
    base=ids.merge(eligible,on=columns,validate='one_to_one')
    assert len(base)==base.PatientID.nunique()==81
    base['age']=base.AgeOnAdmission
    return base


def main():
    check_frozen_inputs()
    mimic_base,sic_base=mimic(),sicdb()
    measures={'MIMIC':(mimic_base,['age','preicu_lvef'],['female','prior_ckd','prior_diabetes',
                 'prior_hypertension','CABG','valve','aortic','other_cardiac','preicu_echo_available']),
              'SICdb':(sic_base,['age','saps3','HeartSurgeryCPBTime'],[])}
    out=[]
    for label,(data,continuous,binary) in measures.items():
        for x in continuous:
            values=pd.to_numeric(data[x],errors='coerce').dropna()
            out.append(dict(database=label,field=x,patients=len(data),available=len(values),
                            statistic='median_Q1_Q3',summary=' / '.join(f'{v:.2f}' for v in
                            values.quantile([.5,.25,.75]))))
        for x in binary:
            values=data[x].dropna()
            out.append(dict(database=label,field=x,patients=len(data),available=len(values),
                            statistic='number_positive',summary=int(values.astype(bool).sum())))
    out=pd.DataFrame(out)
    out.to_csv(HERE/'clinical_baseline_aggregate.csv',index=False)
    rows=[]
    for db,series in [('MIMIC',mimic_base.era_proxy),('SICdb',sic_base.AdmissionYear)]:
        for period,n in series.value_counts(dropna=False).sort_index().items():
            rows.append(dict(database=db,period=period,period_semantics=(
                'patient_anchor_year_group_proxy' if db=='MIMIC' else 'admission_year'),
                patients=n))
    pd.DataFrame(rows).to_csv(HERE/'calendar_period_aggregate.csv',index=False)
    print(out.to_string(index=False),flush=True)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)


if __name__=='__main__':
    main()

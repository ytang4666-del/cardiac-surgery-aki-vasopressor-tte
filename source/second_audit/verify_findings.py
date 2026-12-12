"""Check the external audit against frozen inputs and release data. Print aggregates only."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'revision'))

from run_clinical_baseline import mimic
from run_mimic_audit import ROOT, LOCAL_CATALOG, duckdb, estimator, check_frozen_inputs, restrict_inputs
from run_mimic_surgery_dates import procedure_query


def compare_surgery_flags():
    history = ROOT/'output/csa_aki_nadir_rebound_secondary_package_20260909_v3_1/results/06_secondary_patient_dataset.csv'
    hist = pd.read_csv(history,usecols=['subject_id','stay_id','surgery_type'])
    data = mimic().merge(hist,on=['subject_id','stay_id'],how='left',validate='one_to_one')
    assert len(data) == 422 and data.surgery_type.notna().all()
    assert data.aortic.eq(data.surgery_type.eq('aortic')).all()
    rows = []
    for label,pattern,n_old,n_new in [('CABG','cabg',262,268),('valve','valve',221,243)]:
        old = data.surgery_type.str.contains(pattern)
        new = data[label]
        assert old.sum() == n_old and new.sum() == n_new
        assert not (old&~new).any() and data.loc[new&~old,'surgery_type'].eq('aortic').all()
        rows.append(dict(feature=label, patients=len(data), v10_descriptor_count=int(old.sum()),
                         direct_ICD_flag_count=int(new.sum()), common=int((old&new).sum()),
                         old_only=int((old&~new).sum()), new_only=int((new&~old).sum()),
                         new_only_with_v10_aortic_descriptor=int((new&~old&data.aortic).sum())))
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    pd.DataFrame(rows).to_csv(HERE/'surgery_flag_reconciliation_aggregate.csv',index=False)


def timing_trials():
    h0 = ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
    sql = (ROOT/'sql/56_csa_vaso_tte_v3_1_preccw_gate.sql').read_text()
    validated = procedure_query(sql)
    query = """WITH trials AS (
      SELECT DISTINCT trial_id,subject_id,hadm_id,stay_id,aki_onset_time FROM read_csv_auto(?)
    ), stays AS (
      SELECT DISTINCT t.subject_id,t.hadm_id,t.stay_id,t.aki_onset_time,try_cast(i.intime AS TIMESTAMP) AS intime
      FROM trials t JOIN mimiciv_icu.icustays i
      ON i.stay_id=cast(t.stay_id AS VARCHAR) AND i.subject_id=cast(t.subject_id AS VARCHAR)
      AND i.hadm_id=cast(t.hadm_id AS VARCHAR)
    ), procedures AS (""" + validated + """), surgical AS (
      SELECT s.stay_id,min(p.chartdate) AS surgery_date,max(p.chartdate) AS latest_surgery_date
      FROM stays s JOIN procedures p
      ON p.subject_id=cast(s.subject_id AS VARCHAR) AND p.hadm_id=cast(s.hadm_id AS VARCHAR)
      AND p.chartdate BETWEEN cast(s.intime AS DATE)-1 AND cast(s.intime AS DATE)
      AND (p.is_cabg OR p.is_valve OR p.is_aortic OR p.is_other_cardiac_surgery)
      AND NOT p.is_non_surgical_cardiac AND NOT p.is_support_or_transplant GROUP BY s.stay_id
    ), baseline AS (
      SELECT s.stay_id,try_cast(l.charttime AS TIMESTAMP) AS baseline_time
      FROM stays s JOIN mimiciv_hosp.labevents l ON l.subject_id=cast(s.subject_id AS VARCHAR)
      JOIN mimiciv_hosp.d_labitems d USING(itemid)
      WHERE lower(d.label)='creatinine' AND lower(d.fluid)='blood'
      AND l.charttime>=strftime(s.intime-interval '30 days','%Y-%m-%d %H:%M:%S')
      AND l.charttime<strftime(s.intime,'%Y-%m-%d %H:%M:%S')
      AND try_cast(l.valuenum AS DOUBLE) BETWEEN .1 AND 20
      QUALIFY row_number() OVER (PARTITION BY s.stay_id ORDER BY l.charttime DESC,try_cast(l.valuenum AS DOUBLE) DESC)=1
    ) SELECT t.trial_id,t.subject_id,
        date_diff('day',s.surgery_date,cast(t.aki_onset_time AS DATE)) AS onset_days,
        date_diff('day',s.latest_surgery_date,cast(t.aki_onset_time AS DATE)) AS days_after_latest,
        date_diff('day',s.surgery_date,cast(b.baseline_time AS DATE)) AS prior_days
      FROM trials t JOIN surgical s USING(stay_id) JOIN baseline b USING(stay_id)"""
    catalog = LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'
    with duckdb.connect(str(catalog),read_only=True) as c:
        c.execute('SET threads=2')
        data = c.execute(query,[str(h0)]).df()
    assert len(data)==2278 and data.trial_id.is_unique and data.subject_id.nunique()==422
    assert data.loc[data.onset_days.gt(0),'subject_id'].nunique()==324
    assert data.loc[data.prior_days.lt(0),'subject_id'].nunique()==273
    return data


def perioperative_timing():
    data = timing_trials()
    inputs = {key: frame[frame.database.eq('MIMIC')].copy() for key,frame in estimator.load_inputs().items()}
    rows = []
    for label,selector in [
            ('frozen_population',data.trial_id.notna()),
            ('onset_on_later_calendar_date',data.onset_days.gt(0)),
            ('prior_reference_AND_later_onset',data.prior_days.lt(0)&data.onset_days.gt(0)),
            ('same_day_onset_with_prior_reference',data.prior_days.lt(0)&data.onset_days.eq(0)),
            ('onset_later_than_latest_procedure_day',data.days_after_latest.gt(0)),
            ('prior_reference_AND_after_latest_procedure_day',data.prior_days.lt(0)&data.days_after_latest.gt(0))]:
        group = data[selector]
        row = dict(scope=label,patients=group.subject_id.nunique(),decisions=len(group))
        if label not in ('frozen_population','same_day_onset_with_prior_reference'):
            i = restrict_inputs(inputs,set(group.trial_id))
            cfg = estimator.AnalysisConfig('audit_'+label,database='MIMIC')
            point,_,_,_,fit = estimator.run_point_analysis(i,cfg,refit=True)
            assert fit.numerator_converged.all() and fit.denominator_converged.all()
            row.update(point.iloc[0].to_dict())
        rows.append(row)
    a = pd.DataFrame(rows)
    a.to_csv(HERE/'perioperative_timing_audit_aggregate.csv',index=False)
    print(a.to_string(index=False),flush=True)


def main():
    check_frozen_inputs()
    compare_surgery_flags()
    perioperative_timing()


if __name__=='__main__':
    main()

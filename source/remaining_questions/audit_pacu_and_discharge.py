"""Audit operative transfer landmarks and documented post-discharge creatinine."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'revision' if HERE.parent.name=='source'
                      else HERE.parents[1]/'perioperative_revision_data_audit'))
from run_mimic_audit import ROOT, LOCAL_CATALOG, check_frozen_inputs, duckdb, estimator
from run_mimic_surgery_dates import procedure_query

CATALOG=LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'
H0=ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
SELECT_STAYS = """
SELECT f.subject_id,f.hadm_id,f.stay_id,f.aki_onset_time,cast(i.intime AS TIMESTAMP) AS intime
FROM (SELECT DISTINCT subject_id,hadm_id,stay_id,aki_onset_time FROM read_csv_auto(?)) f
JOIN mimiciv_icu.icustays i ON i.stay_id=cast(f.stay_id AS VARCHAR)
AND i.hadm_id=cast(f.hadm_id AS VARCHAR) AND i.subject_id=cast(f.subject_id AS VARCHAR)
"""
PACU = """
SELECT DISTINCT s.stay_id,cast(t.intime AS TIMESTAMP) AS entered,cast(t.outtime AS TIMESTAMP) AS left_pacu
FROM stay s JOIN mimiciv_hosp.transfers t ON t.hadm_id=cast(s.hadm_id AS VARCHAR)
AND t.subject_id=cast(s.subject_id AS VARCHAR)
JOIN op_dates p ON p.stay_id=s.stay_id AND cast(t.intime AS DATE)=p.chartdate
WHERE lower(trim(t.careunit))='pacu' AND try_cast(t.outtime AS TIMESTAMP)>try_cast(t.intime AS TIMESTAMP)
AND try_cast(t.outtime AS TIMESTAMP)<=s.intime
"""
REFERENCE = """
SELECT s.stay_id,try_cast(l.charttime AS TIMESTAMP) AS baseline_time,try_cast(l.valuenum AS DOUBLE) AS ref
FROM stay s JOIN mimiciv_hosp.labevents l ON l.subject_id=cast(s.subject_id AS VARCHAR)
JOIN mimiciv_hosp.d_labitems d USING(itemid)
WHERE lower(d.label)='creatinine' AND lower(d.fluid)='blood'
AND l.charttime>=strftime(s.intime-INTERVAL '30 days','%Y-%m-%d %H:%M:%S')
AND l.charttime<strftime(s.intime,'%Y-%m-%d %H:%M:%S') AND try_cast(l.valuenum AS DOUBLE) BETWEEN .1 AND 20
QUALIFY row_number() OVER(PARTITION BY s.stay_id ORDER BY l.charttime DESC,try_cast(l.valuenum AS DOUBLE) DESC)=1
"""


def procedure_timing(output,con):
    p=procedure_query((ROOT/'sql/56_csa_vaso_tte_v3_1_preccw_gate.sql').read_text())
    data=con.execute(f"""
      WITH stay AS ({SELECT_STAYS}), proc AS ({p}), op_dates AS (
        SELECT DISTINCT s.stay_id,p.chartdate FROM stay s JOIN proc p ON p.hadm_id=cast(s.hadm_id AS VARCHAR)
        AND p.subject_id=cast(s.subject_id AS VARCHAR)
        AND p.chartdate BETWEEN cast(s.intime AS DATE)-1 AND cast(s.intime AS DATE)
        AND (p.is_cabg OR p.is_valve OR p.is_aortic OR p.is_other_cardiac_surgery)
        AND NOT p.is_non_surgical_cardiac AND NOT p.is_support_or_transplant
      ), pm AS ({PACU}), by_stay AS (
        SELECT stay_id,count(*) AS n,min(entered) AS earliest_pacu,max(left_pacu) AS latest_pacu FROM pm GROUP BY 1
      ), dates AS (SELECT stay_id,min(chartdate) AS first_doc_date,max(chartdate) AS last_doc_date FROM op_dates GROUP BY 1),
      baseline AS ({REFERENCE}), recovery_records AS (
        SELECT DISTINCT s.stay_id, p.itemid FROM stay s JOIN mimiciv_icu.outputevents p ON p.stay_id=cast(s.stay_id AS VARCHAR)
          AND p.itemid IN ('226628','226629','226630','226631') AND try_cast(p.value AS DOUBLE)>=0
          AND try_cast(p.storetime AS TIMESTAMP)>=try_cast(p.charttime AS TIMESTAMP)
          AND try_cast(p.storetime AS TIMESTAMP)<s.aki_onset_time
          AND p.charttime BETWEEN strftime(s.intime-INTERVAL '1 day','%Y-%m-%d %H:%M:%S')
                              AND strftime(s.aki_onset_time,'%Y-%m-%d %H:%M:%S')
      ) SELECT s.*,coalesce(m.n,0) AS n,m.earliest_pacu,m.latest_pacu,b.baseline_time,
          cast(s.aki_onset_time AS DATE)=d.last_doc_date AS same_day,
          EXISTS(SELECT 1 FROM recovery_records r WHERE r.stay_id=s.stay_id AND r.itemid='226629') AS pacu_ebl_entry,
          EXISTS(SELECT 1 FROM recovery_records r WHERE r.stay_id=s.stay_id AND r.itemid='226631') AS pacu_urine_entry
      FROM stay s JOIN dates d USING(stay_id) JOIN baseline b USING(stay_id) LEFT JOIN by_stay m USING(stay_id)
    """,[str(H0)]).df()
    assert len(data)==data.subject_id.nunique()==422
    rows=[]
    for cohort,g in [('V10',data),('same_calendar_day_as_last_cardiac_procedure',data[data.same_day])]:
        matched=g.n.gt(0)
        q=g[matched]
        for metric,mask in [
            ('matching_pacu_transfer',matched),
            ('multiple_matching_pacu_transfers',g.n.gt(1)),
            ('onset_before_pacu_entry',g.aki_onset_time.lt(g.earliest_pacu)),
            ('onset_from_pacu_entry_through_pacu_exit',g.aki_onset_time.ge(g.earliest_pacu) & g.aki_onset_time.le(g.latest_pacu)),
            ('onset_after_pacu_exit',g.aki_onset_time.gt(g.latest_pacu)),
            ('reference_before_pacu_entry',g.baseline_time.lt(g.earliest_pacu)),
            ('reference_from_pacu_entry_through_pacu_exit',g.baseline_time.ge(g.earliest_pacu) & g.baseline_time.le(g.latest_pacu)),
            ('reference_after_pacu_exit',g.baseline_time.gt(g.latest_pacu)),
            ('pacu_ebl_field_before_qualifying_specimen',g.pacu_ebl_entry),
            ('pacu_urine_field_before_qualifying_specimen',g.pacu_urine_entry),
        ]:
            assert mask.notna().all()
            rows.append(dict(scope=cohort,metric=metric,n_patients=int(mask.sum()),
                             total_patients=len(g),with_matched_pacu=len(q)))
    if output is not None:
        pd.DataFrame(rows).to_csv(output/'pacu_timing_aggregate.csv',index=False)
        print(pd.DataFrame(rows).to_string(index=False),flush=True)
    return data


def postdischarge_sources(con):
    return con.execute(f"""
    WITH stay AS ({SELECT_STAYS}), baseline AS ({REFERENCE}), decisions AS (
      SELECT DISTINCT trial_id,subject_id,hadm_id,stay_id,decision_time,alive_discharge_time_7d
      FROM read_csv_auto(?)
      WHERE alive_discharge_time_7d IS NOT NULL
    ), windows AS (
      SELECT subject_id,hadm_id,stay_id,alive_discharge_time_7d AS discharge,max(decision_time)+INTERVAL '7 days' AS until
      FROM decisions GROUP BY ALL
    ), creatinine AS (
      SELECT w.stay_id,try_cast(l.charttime AS TIMESTAMP) AS charted,
        try_cast(l.valuenum AS DOUBLE) AS scr,l.hadm_id AS lab_hadm,
        try_cast(a.admittime AS TIMESTAMP) AS return_admit
      FROM windows w JOIN mimiciv_hosp.labevents l ON l.subject_id=cast(w.subject_id AS VARCHAR)
      JOIN mimiciv_hosp.d_labitems d ON d.itemid=l.itemid
      LEFT JOIN mimiciv_hosp.admissions a ON l.hadm_id=a.hadm_id AND l.subject_id=a.subject_id
      WHERE lower(d.label)='creatinine' AND lower(d.fluid)='blood' AND lower(trim(l.valueuom))='mg/dl'
        AND l.charttime>strftime(w.discharge,'%Y-%m-%d %H:%M:%S')
        AND l.charttime<=strftime(w.until,'%Y-%m-%d %H:%M:%S')
        AND try_cast(l.valuenum AS DOUBLE) BETWEEN .1 AND 20
        AND (nullif(trim(l.hadm_id),'') IS NULL OR
            (l.hadm_id<>cast(w.hadm_id AS VARCHAR) AND try_cast(a.admittime AS TIMESTAMP)>w.discharge))
    ) SELECT k.trial_id, k.subject_id,epoch(k.alive_discharge_time_7d) AS departure,
      count(distinct c.charted) AS distinct_sample_times,
      count(*) FILTER (WHERE c.return_admit IS NOT NULL) AS samples_with_new_admission,
      count(*) FILTER (WHERE c.charted IS NOT NULL AND c.return_admit IS NULL) AS samples_without_admission,
      count(*) FILTER (WHERE c.scr>=2*b.ref OR (c.scr>=4 AND c.scr>=b.ref+.3)) AS threshold_crossings
    FROM decisions k JOIN baseline b USING(stay_id)
    LEFT JOIN creatinine c ON c.stay_id=k.stay_id AND c.charted<=k.decision_time+INTERVAL '7 days'
    GROUP BY ALL
    """,[str(H0),str(H0)]).df()


def weighted_departure(output,measure):
    inputs=estimator.load_inputs()
    before,curves,segments,*_=estimator.run_point_analysis(inputs,estimator.AnalysisConfig('v10_replay'))
    rows=[]
    for arm in (estimator.STRATEGY_A,estimator.STRATEGY_B):
        curve=curves[curves.database.eq('MIMIC')&curves.strategy.eq(arm)].sort_values('time_hours')
        departed=segments[segments.database.eq('MIMIC')&segments.strategy.eq(arm)&segments.event_cause.eq('alive_discharge')]
        d=departed.merge(measure,on='trial_id',how='left',validate='one_to_one')
        assert d.departure.notna().all()
        step=curve.loc[curve.alive_discharge_weight.gt(0),['time_hours','risk_weight','alive_discharge_weight']].copy()
        step['previous_survival']=curve.survival.shift(1)
        step['probability_per_weight']=step.previous_survival/step.risk_weight
        d=d.merge(step[['time_hours','probability_per_weight']],left_on='end',right_on='time_hours',validate='many_to_one')
        assert len(d)==len(departed)
        d['probability_mass']=d.weight*d.probability_per_weight
        risk,discharge=curve.iloc[-1][['renal_cif','alive_discharge_cif']]
        np.testing.assert_allclose(d.probability_mass.sum(),discharge,atol=1e-9,rtol=0)
        rows.append(dict(strategy=arm,departures=len(d),departure_patients=d.subject_id.nunique(),
            decisions_with_later_creatinine=int(d.distinct_sample_times.gt(0).sum()),
            patients_with_later_creatinine=d.loc[d.distinct_sample_times.gt(0),'subject_id'].nunique(),
            decisions_with_new_admission_creatinine=int(d.samples_with_new_admission.gt(0).sum()),
            decisions_with_unlinked_creatinine=int(d.samples_without_admission.gt(0).sum()),
            decisions_with_recorded_stage2_or_3_threshold=int(d.threshold_crossings.gt(0).sum()),
            recorded_renal_cif=risk,departure_cif=discharge,
            mass_with_creatinine=d.loc[d.distinct_sample_times.gt(0),'probability_mass'].sum(),
            mass_with_stage2_or_3=d.loc[d.threshold_crossings.gt(0),'probability_mass'].sum()))
    table=pd.DataFrame(rows)
    table.to_csv(output/'postdischarge_followup_aggregate.csv',index=False)
    a,b=rows
    delta=a['recorded_renal_cif']-b['recorded_renal_cif']
    a_mass,b_mass=a['departure_cif'],b['departure_cif']
    baseline=before.loc[before.database.eq('MIMIC'),'risk_difference'].item()
    np.testing.assert_allclose(delta,baseline,atol=1e-11,rtol=0)
    scenario=[]
    for fraction in (0,.05,.10,.20,.30,.50,1):
        scenario.append(dict(hypothetical_discharge_fraction_B=fraction,RD_if_fraction_equal=delta+fraction*(a_mass-b_mass),
                             fraction_A_to_erase_observed_RD=(b_mass*fraction-delta)/a_mass))
    pd.DataFrame(scenario).to_csv(output/'postdischarge_scenarios_aggregate.csv',index=False)
    print(table.to_string(index=False),flush=True)
    print(pd.DataFrame(scenario).to_string(index=False),flush=True)


def main(output):
    check_frozen_inputs()
    output.mkdir(parents=True,exist_ok=True)
    with duckdb.connect(str(CATALOG),read_only=True) as con:
        con.execute("SET threads=3")
        procedure_timing(output,con)
        measurements=postdischarge_sources(con)
    weighted_departure(output,measurements)


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--output',type=Path,required=True)
    args=a.parse_args()
    try:
        main(args.output)
    except Exception as exc:
        import traceback
        traceback.print_tb(exc.__traceback__)
        raise SystemExit(type(exc).__name__)

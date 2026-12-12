"""Audit V10 outcome components and creatinine observation opportunities locally."""
import os

import numpy as np
import pandas as pd

from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, SIC_PROJECT, check_frozen_inputs, duckdb, estimator
from run_sicdb_audit import RAW
from run_mimic_surgery_dates import procedure_query

HOUR = 3600
H0 = ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'


def mimic_labs():
    query = """WITH frozen AS (
        SELECT DISTINCT subject_id, hadm_id, stay_id FROM read_csv_auto(?)
    ), stay AS (
        SELECT f.*, cast(i.intime AS TIMESTAMP) AS intime, cast(a.dischtime AS TIMESTAMP) AS dischtime
        FROM frozen f JOIN mimiciv_icu.icustays i ON i.stay_id=cast(f.stay_id AS VARCHAR)
        AND i.hadm_id=cast(f.hadm_id AS VARCHAR) AND i.subject_id=cast(f.subject_id AS VARCHAR)
        JOIN mimiciv_hosp.admissions a ON a.hadm_id=i.hadm_id AND a.subject_id=i.subject_id
    ), items AS (
        SELECT itemid FROM mimiciv_hosp.d_labitems WHERE lower(label)='creatinine' AND lower(fluid)='blood'
    ), procedures AS (""" + procedure_query((ROOT/'sql/56_csa_vaso_tte_v3_1_preccw_gate.sql').read_text()) + """),
    surgical AS (
        SELECT s.stay_id,min(p.chartdate) AS procedure_date
        FROM stay s LEFT JOIN procedures p ON p.hadm_id=cast(s.hadm_id AS VARCHAR)
        AND p.subject_id=cast(s.subject_id AS VARCHAR)
        AND p.chartdate BETWEEN cast(s.intime AS DATE)-1 AND cast(s.intime AS DATE)
        AND (p.is_cabg OR p.is_valve OR p.is_aortic OR p.is_other_cardiac_surgery)
        AND NOT p.is_non_surgical_cardiac AND NOT p.is_support_or_transplant GROUP BY s.stay_id
    ), labs AS (
        SELECT s.stay_id AS CaseID, s.intime, surgical.procedure_date,
            try_cast(l.charttime AS TIMESTAMP) AS measured,
            try_cast(l.valuenum AS DOUBLE) AS creatinine
        FROM stay s JOIN mimiciv_hosp.labevents l ON l.subject_id=cast(s.subject_id AS VARCHAR)
        JOIN items USING(itemid) JOIN surgical ON surgical.stay_id=s.stay_id
        WHERE l.charttime>=strftime(s.intime-INTERVAL '30 days','%Y-%m-%d %H:%M:%S')
        AND l.charttime<strftime(least(s.dischtime,s.intime+INTERVAL '30 days'),'%Y-%m-%d %H:%M:%S')
        AND try_cast(l.valuenum AS DOUBLE) BETWEEN 0.1 AND 20
    ), baseline AS (
        SELECT CaseID, measured AS baseline_time,creatinine AS reference
        FROM labs WHERE measured<intime
        QUALIFY row_number() OVER (PARTITION BY CaseID ORDER BY measured DESC,creatinine DESC)=1
    ) SELECT l.CaseID, epoch(l.measured) AS seconds, l.creatinine, b.reference,
        date_diff('second', b.baseline_time, l.intime)/3600.0 AS reference_hours_before_icu,
        cast(b.baseline_time AS DATE)<l.procedure_date AS reference_preoperatively_verified,
        cast(b.baseline_time AS DATE)=l.procedure_date AS reference_same_surgery_day
      FROM labs l JOIN baseline b USING(CaseID) WHERE l.measured>=l.intime"""
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as connection:
        connection.execute('SET threads=2')
        return connection.execute(query,[str(H0)]).df()


def sicdb_labs():
    assert RAW.is_dir()
    os.environ['SICDB_RAW_DIR'] = str(RAW)
    from s0_feasibility import build_aki, build_cardiac_cohort, load_creatinine_labs, read_member_csv, REQUIRED_MEMBERS
    from s1_2_outcome_assignment_repair import build_scr_timeline

    cases = read_member_csv(REQUIRED_MEMBERS['cases'])
    cardiac, _, _ = build_cardiac_cohort(cases)
    labs = load_creatinine_labs(cardiac)
    cohort, _, _ = build_aki(cardiac,labs)
    source = cohort[cohort.stage1_csa_aki].copy()
    timings = source[['CaseID','baseline_source','primary_baseline_offset',
                      'HeartSurgeryBeginOffset','ICUOffset']].copy()
    timings['reference_preoperatively_verified'] = timings.primary_baseline_offset.lt(timings.HeartSurgeryBeginOffset)
    timings['reference_hours_before_icu'] = (timings.ICUOffset-timings.primary_baseline_offset)/HOUR
    timings['reference_same_surgery_day'] = False  # Hourly offset, so compare exact times above.
    timeline = build_scr_timeline(source,labs).rename(columns={
        't_icu':'seconds','LaboratoryValue':'creatinine','primary_baseline_scr':'reference'})
    return timeline.merge(timings, on=['CaseID','ICUOffset'],validate='many_to_one')


def renal_component(database, group, renal, scr_time, crrt_time):
    if np.isclose(renal,crrt_time,atol=1e-5,rtol=0) and np.isclose(renal,scr_time,atol=1e-5,rtol=0):
        return 'creatinine_and_new_CRRT_tied'
    if np.isclose(renal,crrt_time,atol=1e-5,rtol=0):
        return 'new_CRRT_first'
    assert np.isclose(renal,scr_time,atol=1e-5,rtol=0), 'Renal terminal mismatches both source times'
    match = group[np.isclose(group.seconds,renal,atol=1e-5,rtol=0)]
    assert not match.empty, 'Frozen creatinine event not found in source'
    scr, baseline = match.creatinine.max(), match.reference.iloc[0]
    cut = scr>=4 and (database=='SICdb' or scr>=baseline+0.3)
    if scr>=3*baseline or cut:
        return 'creatinine_stage_3_first'
    assert scr>=2*baseline-1e-10, 'Frozen creatinine event not classified as stage 2/3'
    return 'creatinine_stage_2_first'


def main():
    check_frozen_inputs()
    data = estimator.load_inputs()
    _, _, segments, _, _ = estimator.run_point_analysis(data,estimator.AnalysisConfig('v10'))
    labs = {'MIMIC':mimic_labs(), 'SICdb':sicdb_labs()}
    by_case = {db:{case:group for case,group in frame.groupby('CaseID')} for db,frame in labs.items()}
    clones = data['clones'].copy()
    sic = pd.read_csv(SIC_PROJECT/'outputs/phaseS1_2_outcome_assignment_repair/S12_05_clone_level_dataset.csv',
                      usecols=['clone_id','first_stage2plus_time_7d_full','first_rrt_time_7d_full'])
    clones = clones.merge(sic,on='clone_id',how='left',validate='one_to_one')
    seg = {key:group.sort_values(['start','end']) for key,group in segments.groupby('clone_id')}
    components, observations, reference_rows = [], [], []
    for row in clones.itertuples(index=False):
        group = by_case[row.database][row.CaseID]
        ref = group.iloc[0]
        reference_rows.append(dict(database=row.database,patient=row.PatientID,trial_id=row.trial_id,
                                   preoperative=ref.reference_preoperatively_verified,
                                   same_day=ref.reference_same_surgery_day,
                                   baseline_h_before_icu=ref.reference_hours_before_icu))
        path = seg.get(row.clone_id)
        if path is None:
            continue
        terminal = path.iloc[-1]
        event = terminal.event_cause
        if event in ['renal','death','alive_discharge']:
            component = event
            if event=='renal':
                scr = row.mimic_first_stage2plus_time_7d if row.database=='MIMIC' else row.first_stage2plus_time_7d_full
                crrt = row.mimic_first_new_crrt_time_7d_common if row.database=='MIMIC' else row.first_rrt_time_7d_full
                component = renal_component(row.database,group,row.renal_event_time,scr,crrt)
            components.append(dict(database=row.database,strategy=row.strategy,
                                   patient=row.PatientID,trial=row.trial_id,component=component,event=event))
        measured = group.loc[group.seconds.gt(row.decision_time), 'seconds'].drop_duplicates().to_numpy()
        for left,right in [(0,24),(24,72),(72,168)]:
            scope = path[path.start.lt(right)&path.end.gt(left)].copy()
            if scope.empty:
                continue
            duration = (scope.end.clip(upper=right)-scope.start.clip(lower=left))
            lab_times = (measured-row.decision_time)/HOUR
            lab_times = lab_times[(lab_times>left)&(lab_times<=right)&(lab_times<=float(terminal.end)+1e-8)]
            if not len(lab_times):
                weighted_n = 0.0
            else:
                ends = scope.end.to_numpy()
                positions = np.searchsorted(ends+1e-8,lab_times,side='left')
                assert positions.max()<len(scope)
                weighted_n = float(scope.weight.to_numpy()[positions].sum())
            observations.append(dict(database=row.database,strategy=row.strategy,
                left_hour=left,right_hour=right,patient=row.PatientID,trial=row.trial_id,
                observed_hours=duration.sum(),weighted_hours=(duration*scope.weight).sum(),
                measured_times=len(lab_times),weighted_measurements=weighted_n,
                last_measurement_hour=max(lab_times,default=np.nan)))
    df = pd.DataFrame(components)
    component_rows=[]
    for columns, values in [('component',df.component.unique()),('event',df.event.unique())]:
        for (db, arm), subset in df.groupby(['database','strategy']):
            for value in sorted(values):
                selected=subset[subset[columns].eq(value)]
                component_rows.append(dict(database=db,strategy=arm,level=columns,first_event=value,
                                           patients=selected.patient.nunique(),decision_clones=len(selected)))
    pd.DataFrame(component_rows).to_csv(HERE/'first_event_components_aggregate.csv',index=False)
    obs = pd.DataFrame(observations)
    out=[]
    for key,group in obs.groupby(['database','strategy','left_hour','right_hour']):
        out.append(dict(zip(['database','strategy','left_hour','right_hour'],key),
            patients_observable=group.patient.nunique(),decision_clones_observable=len(group),
            patients_with_measurement=group.loc[group.measured_times.gt(0),'patient'].nunique(),
            decision_clones_with_measurement=int(group.measured_times.gt(0).sum()),
            distinct_measurement_times_summed_over_clones=group.measured_times.sum(),
            weighted_measurement_rate_per_24h=24*group.weighted_measurements.sum()/group.weighted_hours.sum(),
            median_last_measurement_hour_in_measured_clones=group.last_measurement_hour.median()))
    pd.DataFrame(out).to_csv(HERE/'creatinine_observation_aggregate.csv',index=False)
    refs = pd.DataFrame(reference_rows).drop_duplicates()
    ref_summary = []
    for db,g in refs.groupby('database'):
        for label,mask in [('all_frozen',g.trial_id.notna()),('verified_pre_surgery',g.preoperative),
                           ('on_surgery_day_unresolved_mimic_only',g.same_day),
                           ('verified_pre_surgery_and_within_7d_of_icu',g.preoperative&g.baseline_h_before_icu.le(168))]:
            d=g[mask]
            t=d.drop_duplicates('patient').baseline_h_before_icu
            ref_summary.append(dict(database=db,group=label,patients=d.patient.nunique(),decisions=len(d),
                                    hours_before_icu_median=t.median(),hours_before_icu_p25=t.quantile(.25),
                                    hours_before_icu_p75=t.quantile(.75)))
    pd.DataFrame(ref_summary).to_csv(HERE/'baseline_source_aggregate.csv',index=False)
    print(pd.DataFrame(out).to_string(index=False),flush=True)
    print(pd.DataFrame(ref_summary).to_string(index=False),flush=True)


if __name__=='__main__':
    main()

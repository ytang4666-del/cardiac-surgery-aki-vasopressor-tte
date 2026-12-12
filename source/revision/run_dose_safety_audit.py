"""Dose separation and observed low MAP during the V10 assessment window."""
import os

import numpy as np
import pandas as pd

from run_mimic_audit import HERE, ROOT, LOCAL_CATALOG, SIC_PROJECT, check_frozen_inputs, duckdb, estimator
from run_sicdb_audit import RAW

HOUR = 3600
H0 = ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
VITALS_SOURCE = 'https://raw.githubusercontent.com/MIT-LCP/mimic-code/main/mimic-iv/concepts/measurement/vitalsign.sql'


def mimic_map():
    query = """WITH windows AS (
      SELECT stay_id,min(decision_time) AS start_time,max(decision_time)+interval '6 hours' AS end_time
      FROM read_csv_auto(?) GROUP BY stay_id
    ), points AS (
      SELECT w.stay_id,epoch(try_cast(c.charttime AS TIMESTAMP)) AS seconds,
        avg(try_cast(c.valuenum AS DOUBLE)) AS map
      FROM mimiciv_icu.chartevents c JOIN windows w
      ON c.stay_id=cast(w.stay_id AS VARCHAR)
      AND c.charttime>=strftime(w.start_time,'%Y-%m-%d %H:%M:%S')
      AND c.charttime<=strftime(w.end_time,'%Y-%m-%d %H:%M:%S')
      WHERE c.itemid IN ('220052','220181','225312') AND try_cast(c.valuenum AS DOUBLE)>0
        AND try_cast(c.valuenum AS DOUBLE)<300 GROUP BY ALL
    ) SELECT stay_id AS CaseID,seconds,map,'charted_value' AS resolution
      FROM points WHERE map BETWEEN 20 AND 200"""
    with duckdb.connect(str(LOCAL_CATALOG/'catalog/clinical_raw_2026-11-23.duckdb'),read_only=True) as conn:
        conn.execute('SET threads=2')
        return conn.execute(query,[str(H0)]).df()


def sicdb_measurements(clones):
    assert RAW.is_dir()
    os.environ['SICDB_RAW_DIR'] = str(RAW)
    from s0_feasibility import (ARTERIAL_MAP_ID, decode_raw_float_min, load_pressor_intervals, PRESSOR_DRUGS)
    cases = pd.read_csv(RAW/'cases.csv.gz',usecols=['CaseID','ICUOffset','WeightOnAdmission'])
    cases = cases[cases.CaseID.isin(clones.CaseID)]
    offsets = cases.set_index('CaseID').ICUOffset
    with duckdb.connect(':memory:') as conn:
        conn.execute('SET threads=2')
        conn.register('cases', cases[['CaseID']])
        df = conn.execute("""SELECT f.CaseID,f.Offset,f.Val,f.rawdata
          FROM read_csv_auto(?) f INNER JOIN cases USING(CaseID) WHERE f.DataID=?""",
                          [str(RAW/'data_float_h.csv.gz'),ARTERIAL_MAP_ID]).df()
    readings=[]
    for row in df.itertuples(index=False):
        start=row.Offset-offsets.loc[row.CaseID]
        values=decode_raw_float_min(row.rawdata)
        for index,value in enumerate(values[:60]):
            if np.isfinite(value) and 20<=value<=200:
                readings.append((row.CaseID,start+60*index,value,'decoded_minute_position'))
        if not values and pd.notna(row.Val) and 20<=row.Val<=200:
            readings.append((row.CaseID,start,row.Val,'hourly_summary_timestamp_proxy'))
    med, _, _ = load_pressor_intervals(cases)
    return pd.DataFrame(readings,columns=['CaseID','seconds','map','resolution']), med, PRESSOR_DRUGS


def descriptive_safety(clones, measures, database):
    by_case={case:g.sort_values('seconds') for case,g in measures.groupby('CaseID')}
    rows=[]
    for row in clones.itertuples(index=False):
        end=min(row.assignment_stop_time,row.decision_time+6*HOUR)
        data=by_case.get(row.CaseID)
        for interval in range(6):
            start=row.decision_time+HOUR*interval
            if start>=end:
                break
            upper=min(end,start+HOUR)
            # Positive follow-up before assignment stop; no measurements after stop.
            observed = data[(data.seconds>=start)&(data.seconds<upper)] if data is not None else measures.iloc[:0]
            observed=observed[observed.resolution.ne('hourly_summary_timestamp_proxy')]
            rows.append(dict(strategy=row.strategy,clone=row.clone_id,patient=row.PatientID,interval=interval,
                n_readings=len(observed),observed_ge1=bool(len(observed)),
                any_lt65=observed['map'].lt(65).any(),any_lt60=observed['map'].lt(60).any(),
                full_hour=np.isclose(upper,start+HOUR,atol=1e-6,rtol=0)))
    frame=pd.DataFrame(rows)
    out=[]
    groups=list(frame.groupby(['strategy','interval']))
    for arm,g in frame.groupby('strategy'):
        whole=g.groupby(['strategy','clone','patient'],as_index=False).agg(
            n_readings=('n_readings','sum'),observed_ge1=('observed_ge1','any'),any_lt65=('any_lt65','any'),
            any_lt60=('any_lt60','any'),full_hour=('full_hour','sum'))
        groups += [((arm,'0_to_6_any_eligible_time'),whole),
                   ((arm,'all_6_hours_assessed'),whole[whole.full_hour.eq(6)])]
    for (arm,window),g in groups:
        out.append(dict(database=database,strategy=arm,interval_start_hour=window,
            eligible_clones=len(g),eligible_patients=g.patient.nunique(),
            full_window_clones=int(g.full_hour.ge(6 if isinstance(window,str) else 1).sum()),
            clones_with_measured_MAP=int(g.observed_ge1.sum()),
            patients_with_measured_MAP=g.loc[g.observed_ge1,'patient'].nunique(),
            MAP_measurement_clone_pairs=int(g.n_readings.sum()),
            clones_with_any_MAP_lt65=int(g.any_lt65.sum()),
            clones_with_any_MAP_lt60=int(g.any_lt60.sum())))
    return out


def main():
    check_frozen_inputs()
    from s4r1_time_local_mechanistic_support import weighted_quantile

    data = estimator.load_inputs()
    s4 = SIC_PROJECT/'outputs/phaseS4r1_time_local_mechanistic_support'
    source = pd.read_csv(s4/'S4r1_03_time_local_interval_exposure_panel.csv')
    rows=[]
    for (database,arm,hour),g in source.groupby(['database','strategy','assignment_hour']):
        valid=g[g.neq_at_row_start.notna() & g.interval_weight.gt(0)].copy()
        valid['off'] = valid.neq_at_row_start.eq(0)
        q=[weighted_quantile(valid.neq_at_row_start,valid.interval_weight,p) for p in (.25,.5,.75)]
        ratio=[weighted_quantile(valid.neq_ratio,valid.interval_weight,p) for p in (.25,.5,.75)]
        rows.append(dict(database=database,strategy=arm,hour=hour,eligible_clones=len(g),
                         eligible_patients=g.subject_id.nunique(),dose_available_clones=len(valid),
                         dose_available_patients=valid.subject_id.nunique(),
                         weighted_q25_NEq=q[0],weighted_median_NEq=q[1],weighted_q75_NEq=q[2],
                         weighted_q25_relative_NEq=ratio[0],weighted_median_relative_NEq=ratio[1],
                         weighted_q75_relative_NEq=ratio[2],
                         weighted_currently_off=np.average(valid.off,weights=valid.interval_weight)))
    pd.DataFrame(rows).to_csv(HERE/'dose_separation_aggregate.csv',index=False)

    clones=data['clones']
    mimic=clones[clones.database.eq('MIMIC')]
    sic=clones[clones.database.eq('SICdb')]
    measurements, med, kinds=sicdb_measurements(sic)
    stats=descriptive_safety(sic,measurements,'SICdb')+descriptive_safety(mimic,mimic_map(),'MIMIC')
    output=pd.DataFrame(stats)
    output.to_csv(HERE/'map_during_assessment_aggregate.csv',index=False)
    print(output[output.interval_start_hour.astype(str).str.contains('_')].to_string(index=False),flush=True)
    rows=[]
    for drug,detail in kinds.items():
        trial = sic[sic.strategy.eq(estimator.STRATEGY_A)]
        joined=trial[['trial_id','PatientID','CaseID','decision_time']].merge(
            med[med.DrugID.eq(drug)][['CaseID','start_t_icu','end_t_icu']],on='CaseID',how='left')
        use=joined[joined.start_t_icu.le(joined.decision_time)&joined.end_t_icu.gt(joined.decision_time)]
        rows.append(dict(database='SICdb',drug=detail['class'],NEq_factor=detail['neq_factor'],
                         any_at_T0_decisions=use.trial_id.nunique(),any_at_T0_patients=use.PatientID.nunique()))
    pd.DataFrame(rows).to_csv(HERE/'sicdb_drug_composition_aggregate.csv',index=False)


if __name__=='__main__':
    main()

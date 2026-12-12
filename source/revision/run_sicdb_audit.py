"""Compare SICdb release fields with the sealed V10 event inputs and rules."""
from pathlib import Path
import os

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = Path(os.environ.get('PERIOP_SICDB_PROJECT', str(HERE.parent / 'historical' / 'sicdb')))
RAW = Path(os.environ.get('PERIOP_SICDB_RAW', '/example/local/SICdb/raw/sicDB-1.0.8'))
import duckdb

DAY = 86400.0
HOUR = 3600.0


def counts(flags, df, subject='PatientID', unit='trial_id'):
    rows = []
    for name, mask in flags.items():
        d = df[mask]
        rows.append({'check':name,'rows':len(d),'patients':d[subject].nunique(),'decisions':d[unit].nunique()})
    return rows


def main():
    h = pd.read_csv(PROJECT/'outputs/phaseS1_3r1_terminal_truncation_repair/S13_16_clone_outcome_dataset.csv')
    final = h[h.database.eq('SICdb')].copy()
    original = pd.read_csv(PROJECT/'outputs/phaseS1_2_outcome_assignment_repair/S12_05_clone_level_dataset.csv')
    assert set(final.clone_id) == set(original.clone_id)
    joined = final.merge(original[['clone_id','first_rescued_escalation_time','first_unrescued_escalation_time','target_deviation_time','hospital_discharge_day_start_t_icu','hospital_discharge_day_end_t_icu','alive_discharge_time_primary','first_rrt_time_7d_full']],on='clone_id',validate='one_to_one')
    trial = joined[joined.strategy.eq('A_deintensification')].copy()
    raw = pd.read_csv(RAW/'cases.csv.gz',usecols=['CaseID','PatientID','ICUOffset','TimeOfStay','HospitalDischargeDay','HospitalDischargeType','HospitalStayDays','OffsetOfDeath','HeartSurgeryBeginOffset','HeartSurgeryEndOffset'])
    trial = trial.merge(raw,on=['CaseID','PatientID'],validate='many_to_one')
    assert len(trial) == 228 and trial.PatientID.nunique() == 81
    start = trial.HospitalDischargeDay*DAY-trial.ICUOffset
    end = start+DAY
    legacy = np.fmax(end,trial.TimeOfStay)
    stay_icu = trial.TimeOfStay-trial.ICUOffset
    tmax = trial.decision_time+7*DAY
    death = trial.OffsetOfDeath-trial.ICUOffset
    death_code = trial.HospitalDischargeType.eq(3130)
    home = trial.HospitalDischargeType.isin([3129,3132])
    transfer = trial.HospitalDischargeType.eq(3131)
    known_live = home|transfer
    active_death = death.gt(trial.decision_time) & death.le(tmax)
    assert np.allclose(start,trial.hospital_discharge_day_start_t_icu,rtol=0,atol=1e-8,equal_nan=True)
    assert np.allclose(end,trial.hospital_discharge_day_end_t_icu,rtol=0,atol=1e-8,equal_nan=True)
    assert np.allclose(legacy,trial.alive_discharge_time_primary,rtol=0,atol=1e-8,equal_nan=True)
    stats = counts({
        'all_frozen_decisions':trial.trial_id.notna(), 'missing_discharge_day_or_type':trial.HospitalDischargeDay.isna()|trial.HospitalDischargeType.isna(),
        'source_ordinary_alive_discharge':home, 'source_external_transfer':transfer, 'source_death_discharge':death_code,
        'frozen_mapped_alive_discharge_by_day7':trial.alive_discharge_time.notna(),
        'day_end_or_case_end_legacy_by_day7':legacy.gt(trial.decision_time)&legacy.le(tmax),
        'legacy_by_day7_non_death_code':legacy.gt(trial.decision_time)&legacy.le(tmax)&known_live,
        'day_interval_straddles_day7_ordinary_discharge':home&start.le(tmax)&end.gt(tmax),
        'day_interval_straddles_day7_external_transfer':transfer&start.le(tmax)&end.gt(tmax),
        'uncapped_day_end_by_day7_alive_or_transfer':known_live&end.gt(trial.decision_time)&end.le(tmax),
        'case_origin_converted_case_close_before_T0':stay_icu.lt(trial.decision_time),
        'case_close_legacy_extends_discharge_day':trial.TimeOfStay.gt(end),
        'case_close_icu_relative_extends_discharge_day':stay_icu.gt(end),
        'death_by_day7_with_live_discharge_code':active_death&known_live,
        'death_by_day7_after_live_discharge_day_end':active_death&known_live&death.ge(end),
        'death_by_day7_within_live_discharge_day':active_death&known_live&death.ge(start)&death.lt(end),
        'death_by_day7_before_live_discharge_day_start':active_death&known_live&death.lt(start),
        'frozen_first_crrt_after_icu_relative_case_close':trial.first_rrt_time_7d_full.gt(stay_icu),
        'known_surgery_begin_and_end':trial.HeartSurgeryBeginOffset.notna()&trial.HeartSurgeryEndOffset.notna(),
    },trial)
    for strategy, d in joined.groupby('strategy'):
        rescue = d.first_rescued_escalation_time.notna() & d.first_rescued_escalation_time.le(d.assignment_stop_time)
        stage = d.target_deviation_time.notna() & np.isclose(d.terminal_time,d.target_deviation_time,rtol=0,atol=1e-6) & d.artificial_censor.eq(1)
        stats.extend(counts({
            strategy+'_MAP_rescue_by_assignment_stop':rescue,
            strategy+'_MAP_rescue_then_terminated_on_stage_boundary':rescue&stage,
            strategy+'_MAP_rescue_at_stage_boundary_and_terminated':rescue&stage&np.isclose(d.first_rescued_escalation_time,d.target_deviation_time,rtol=0,atol=1e-6),
            strategy+'_common_safety_branch':d.common_safety_branch.eq(1),
            strategy+'_renal_progression_after_common_safety':d.common_safety_branch.eq(1)&d.terminal_reason.eq('renal_progression')&d.terminal_time.gt(d.common_safety_time),
        },d))
    summary = pd.DataFrame(stats)
    summary.to_csv(HERE/'sicdb_discharge_rescue_aggregate.csv', index=False)
    print(summary.to_string(index=False),flush=True)
    with duckdb.connect(':memory:') as con:
        con.execute('SET threads=4')
        con.register('decision_input',trial[['CaseID','PatientID','ICUOffset','TimeOfStay','decision_time','trial_id']])
        obs = con.execute('''WITH labs AS (
            SELECT t.trial_id,t.PatientID,t.CaseID,t.TimeOfStay,
                   count(*) FILTER(WHERE l.Offset>t.TimeOfStay) AS after_case_close,
                   count(*) FILTER(WHERE l.Offset>t.ICUOffset+t.decision_time) AS after_t0
            FROM decision_input t LEFT JOIN read_csv_auto(?) l
            ON l.CaseID=t.CaseID AND l.LaboratoryID IN (367,368)
            AND try_cast(l.LaboratoryValue AS DOUBLE) BETWEEN 0.2 AND 20
            AND l.Offset>t.ICUOffset+t.decision_time
            AND l.Offset<=t.ICUOffset+t.decision_time+604800
            GROUP BY ALL
        ) SELECT count(*) FILTER(WHERE after_t0>0) AS decisions_with_follow_up_creatinine,
            count(DISTINCT PatientID) FILTER(WHERE after_t0>0) AS patients_with_follow_up_creatinine,
            count(*) FILTER(WHERE after_case_close>0) AS decisions_with_lab_after_case_close,
            count(DISTINCT PatientID) FILTER(WHERE after_case_close>0) AS patients_with_lab_after_case_close,
            sum(after_case_close) AS post_close_observation_decision_pairs FROM labs''',[str(RAW/'laboratory.csv.gz')]).df()
    obs.to_csv(HERE/'sicdb_lab_observability_aggregate.csv',index=False)
    print(obs.to_string(index=False),flush=True)


if __name__ == '__main__':
    main()

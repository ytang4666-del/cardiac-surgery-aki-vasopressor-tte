\set ON_ERROR_STOP on

\echo 'CSA-AKI de-resuscitation MIMIC-H0 IPCW: sequential IPCW covariate panel and diagnostics.'

DO $$
BEGIN
    IF current_database() <> 'mimiciv31' THEN
        RAISE EXCEPTION 'MIMIC-H0 IPCW sequential IPCW must run on mimiciv31, not %.', current_database();
    END IF;
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_aki_deresus_h0_assignment_panel'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_aki_deresus_h0_assignment_panel. Run sealed Phase1A-r8 first.';
    END IF;
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_aki_deresus_h0_clone_level_dataset'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_aki_deresus_h0_clone_level_dataset. Run sealed Phase1A-r8 first.';
    END IF;
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_aki_deresus_p05r3_eligible_trials'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_aki_deresus_p05r3_eligible_trials. Run sealed Phase0.5-r3 first.';
    END IF;
END $$;

SELECT coalesce((
    SELECT table_schema
    FROM information_schema.tables
    WHERE table_name = 'vitalsign'
      AND table_schema IN ('mimiciv_derived', 'derived')
    ORDER BY CASE table_schema WHEN 'mimiciv_derived' THEN 1 ELSE 2 END
    LIMIT 1
), 'missing') AS derived_schema \gset

SELECT coalesce((
    SELECT table_schema
    FROM information_schema.tables
    WHERE table_name = 'inputevents'
      AND table_schema IN ('mimiciv_icu', 'icu')
    ORDER BY CASE table_schema WHEN 'mimiciv_icu' THEN 1 ELSE 2 END
    LIMIT 1
), 'missing') AS icu_schema \gset

DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_version_passport;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_source_lock_ledger;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_protocol_weight_rules;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_censor_model_risk_set_summary;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_censor_model_risk_set;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_missingness_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_temporal_order_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_loop_diuretic_events;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_lactate_events;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_scr_events;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_urine_events;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_vitals_events;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_candidate_stays;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_resp_interval;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_inotrope_interval;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_loop_prev1h;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_cumulative_fluid_history;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_trial_inputs_prev1h;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_urine_prev1h;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_map_prev1h;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_last_lactate;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_last_scr;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_prior_neq_trajectory;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_neq_at_interval;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_ipcw_panel_base;

CREATE TABLE work.csa_aki_deresus_h0_ipcw_candidate_stays AS
SELECT DISTINCT stay_id
FROM work.csa_aki_deresus_h0_clone_level_dataset;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_candidate_stays_idx
    ON work.csa_aki_deresus_h0_ipcw_candidate_stays(stay_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_scr_events AS
SELECT
    s.subject_id,
    s.hadm_id,
    s.stay_id,
    s.charttime,
    s.scr,
    s.baseline_scr,
    s.scr_ratio
FROM work.csa_vaso_tte_scr_sequence s
JOIN work.csa_aki_deresus_h0_ipcw_candidate_stays cs USING (stay_id);

CREATE INDEX csa_aki_deresus_h0_ipcw_scr_events_idx
    ON work.csa_aki_deresus_h0_ipcw_scr_events(stay_id, charttime);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_lactate_events AS
SELECT
    l.subject_id,
    l.lab_hadm_id,
    l.index_hadm_id,
    l.stay_id,
    l.charttime,
    l.valuenum
FROM work.csa_vaso_tte_labs_relevant l
JOIN work.csa_aki_deresus_h0_ipcw_candidate_stays cs USING (stay_id)
WHERE l.variable = 'lactate';

CREATE INDEX csa_aki_deresus_h0_ipcw_lactate_events_idx
    ON work.csa_aki_deresus_h0_ipcw_lactate_events(stay_id, charttime);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_vitals_events AS
SELECT
    v.stay_id,
    v.charttime,
    coalesce(v.mbp, v.mbp_ni)::numeric AS map_value
FROM :"derived_schema".vitalsign v
JOIN work.csa_aki_deresus_h0_ipcw_candidate_stays cs USING (stay_id)
WHERE coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200;

CREATE INDEX csa_aki_deresus_h0_ipcw_vitals_events_idx
    ON work.csa_aki_deresus_h0_ipcw_vitals_events(stay_id, charttime);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_urine_events AS
SELECT
    uo.stay_id,
    uo.charttime,
    uo.urineoutput::numeric AS urineoutput
FROM :"derived_schema".urine_output uo
JOIN work.csa_aki_deresus_h0_ipcw_candidate_stays cs USING (stay_id)
WHERE uo.urineoutput >= 0;

CREATE INDEX csa_aki_deresus_h0_ipcw_urine_events_idx
    ON work.csa_aki_deresus_h0_ipcw_urine_events(stay_id, charttime);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_loop_diuretic_events AS
SELECT
    ie.stay_id,
    ie.starttime,
    coalesce(ie.endtime, ie.starttime) AS endtime,
    ie.amount,
    di.label
FROM :"icu_schema".inputevents ie
JOIN :"icu_schema".d_items di
  ON di.itemid = ie.itemid
JOIN work.csa_aki_deresus_h0_ipcw_candidate_stays cs
  ON cs.stay_id = ie.stay_id
WHERE lower(di.label) ~ '(furosemide|lasix|bumetanide|bumex|torsemide)'
  AND coalesce(ie.statusdescription, '') <> 'Rewritten';

CREATE INDEX csa_aki_deresus_h0_ipcw_loop_diuretic_events_idx
    ON work.csa_aki_deresus_h0_ipcw_loop_diuretic_events(stay_id, starttime, endtime);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_panel_base AS
SELECT
    row_number() OVER (ORDER BY p.assigned_strategy, p.clone_id, p.hour_after_decision, p.row_type_order, p.row_type)::bigint AS model_row_id,
    p.trial_row_id,
    p.trial_id,
    p.subject_id,
    p.hadm_id,
    p.stay_id,
    p.clone_id,
    p.assigned_strategy,
    p.hour_after_decision,
    p.row_type_order,
    p.row_type,
    p.decision_time,
    p.h3_time,
    p.h6_time,
    p.interval_start,
    p.interval_end,
    p.terminal_time,
    p.terminal_type,
    p.assignment_stop_time,
    p.renal_event_next,
    p.death_next,
    p.competing_discharge_next,
    p.observation_end_next,
    p.artificial_censor_next,
    p.intercurrent_next,
    CASE WHEN p.artificial_censor_next = 1 THEN 0 ELSE 1 END AS uncensored,
    e.aki_onset_time,
    e.decision_hour_after_aki,
    e.decision_neq_dose,
    e.map_n_pre3h,
    e.map_min_pre3h,
    e.map_mean_pre3h,
    e.map_n_prev1h AS map_n_entry_prev1h,
    e.map_min_prev1h AS map_min_entry_prev1h,
    e.map_mean_prev1h AS map_mean_entry_prev1h,
    e.map_lt60_count_prev1h AS map_lt60_count_entry_prev1h,
    e.active_iabp_at_decision,
    e.established_support_ge3h,
    CASE
        WHEN c.first_intercurrent_event_time_0_6h IS NOT NULL
         AND c.first_intercurrent_event_time_0_6h <= p.interval_start
        THEN 1 ELSE 0
    END AS major_rescue_started_before_interval_raw
FROM work.csa_aki_deresus_h0_assignment_panel p
JOIN work.csa_aki_deresus_h0_clone_level_dataset c
  ON c.clone_id = p.clone_id
JOIN work.csa_aki_deresus_p05r3_eligible_trials e
  ON e.trial_row_id = p.trial_row_id
 AND e.trial_id = p.trial_id
 AND e.stay_id = p.stay_id;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_panel_base_row_idx
    ON work.csa_aki_deresus_h0_ipcw_panel_base(model_row_id);
CREATE INDEX csa_aki_deresus_h0_ipcw_panel_base_trial_idx
    ON work.csa_aki_deresus_h0_ipcw_panel_base(trial_row_id, trial_id, stay_id);
CREATE INDEX csa_aki_deresus_h0_ipcw_panel_base_stay_time_idx
    ON work.csa_aki_deresus_h0_ipcw_panel_base(stay_id, interval_start);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_neq_at_interval AS
SELECT
    p.model_row_id,
    max(ne.neq_dose)::numeric AS neq_dose_at_interval_start
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN work.csa_aki_deresus_p05r3_neq_intervals ne
  ON ne.stay_id = p.stay_id
 AND ne.starttime <= p.interval_start
 AND ne.endtime > p.interval_start
GROUP BY p.model_row_id;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_neq_at_interval_idx
    ON work.csa_aki_deresus_h0_ipcw_neq_at_interval(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_prior_neq_trajectory AS
SELECT
    p.model_row_id,
    CASE
        WHEN p.hour_after_decision = 0 THEN p.decision_neq_dose
        ELSE max(ne.neq_dose) FILTER (
            WHERE ne.starttime <= p.interval_start - interval '1 hour'
              AND ne.endtime > p.interval_start - interval '1 hour'
        )::numeric
    END AS prior_neq_dose_source,
    CASE
        WHEN p.hour_after_decision <= 1 THEN p.decision_neq_dose
        ELSE max(ne.neq_dose) FILTER (
            WHERE ne.starttime <= p.interval_start - interval '2 hours'
              AND ne.endtime > p.interval_start - interval '2 hours'
        )::numeric
    END AS prior_neq_dose_prev2h_source,
    CASE
        WHEN p.hour_after_decision <= 2 THEN p.decision_neq_dose
        ELSE max(ne.neq_dose) FILTER (
            WHERE ne.starttime <= p.interval_start - interval '3 hours'
              AND ne.endtime > p.interval_start - interval '3 hours'
        )::numeric
    END AS prior_neq_dose_prev3h_source
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN work.csa_aki_deresus_p05r3_neq_intervals ne
  ON ne.stay_id = p.stay_id
 AND ne.starttime <= p.interval_start - interval '1 hour'
 AND ne.endtime > p.interval_start - interval '3 hours'
GROUP BY p.model_row_id, p.hour_after_decision, p.decision_neq_dose;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_prior_neq_trajectory_idx
    ON work.csa_aki_deresus_h0_ipcw_prior_neq_trajectory(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_last_scr AS
SELECT DISTINCT ON (p.model_row_id)
    p.model_row_id,
    s.scr::numeric AS last_scr_strict,
    s.charttime AS last_scr_time_strict,
    s.baseline_scr::numeric AS baseline_scr_at_last,
    CASE WHEN s.baseline_scr > 0 THEN (s.scr / s.baseline_scr)::numeric END AS last_scr_ratio_from_baseline
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN work.csa_aki_deresus_h0_ipcw_scr_events s
  ON s.stay_id = p.stay_id
 AND s.charttime < p.interval_start
ORDER BY p.model_row_id, s.charttime DESC NULLS LAST;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_last_scr_idx
    ON work.csa_aki_deresus_h0_ipcw_last_scr(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_last_lactate AS
SELECT DISTINCT ON (p.model_row_id)
    p.model_row_id,
    l.valuenum::numeric AS last_lactate_strict,
    l.charttime AS last_lactate_time_strict
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN work.csa_aki_deresus_h0_ipcw_lactate_events l
  ON l.stay_id = p.stay_id
 AND l.charttime < p.interval_start
ORDER BY p.model_row_id, l.charttime DESC NULLS LAST;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_last_lactate_idx
    ON work.csa_aki_deresus_h0_ipcw_last_lactate(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_map_prev1h AS
SELECT
    p.model_row_id,
    p.interval_start - interval '1 hour' AS map_prev1h_window_start_strict,
    max(v.charttime) AS map_prev1h_window_end_strict,
    count(v.*)::int AS map_n_prev1h_strict,
    min(v.map_value)::numeric AS map_min_prev1h_strict,
    avg(v.map_value)::numeric AS map_mean_prev1h_strict,
    count(v.*) FILTER (WHERE v.map_value < 65)::int AS map_lt65_count_prev1h_strict,
    count(v.*) FILTER (WHERE v.map_value < 60)::int AS map_lt60_count_prev1h_strict
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN work.csa_aki_deresus_h0_ipcw_vitals_events v
  ON v.stay_id = p.stay_id
 AND v.charttime > p.interval_start - interval '1 hour'
 AND v.charttime <= p.interval_start
GROUP BY p.model_row_id, p.interval_start;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_map_prev1h_idx
    ON work.csa_aki_deresus_h0_ipcw_map_prev1h(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_urine_prev1h AS
SELECT
    p.model_row_id,
    p.interval_start - interval '1 hour' AS urine_prev1h_window_start_strict,
    max(uo.charttime) AS urine_prev1h_window_end_strict,
    sum(uo.urineoutput)::numeric AS urine_output_ml_prev1h_strict
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN work.csa_aki_deresus_h0_ipcw_urine_events uo
  ON uo.stay_id = p.stay_id
 AND uo.charttime > p.interval_start - interval '1 hour'
 AND uo.charttime <= p.interval_start
GROUP BY p.model_row_id, p.interval_start;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_urine_prev1h_idx
    ON work.csa_aki_deresus_h0_ipcw_urine_prev1h(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_trial_inputs_prev1h AS
WITH apportioned AS (
    SELECT
        p.model_row_id,
        p.interval_start - interval '1 hour' AS input_prev1h_window_start,
        greatest(ie.clipped_start, p.interval_start - interval '1 hour') AS portion_start,
        least(ie.clipped_end, p.interval_start) AS portion_end,
        ie.clipped_end <= p.interval_start AS input_completed_before_interval_start,
        ie.primary_selected_resuscitation_fluid,
        ie.fluid_phenotype,
        ie.overlap_amount_ml,
        ie.nonrescue_primary_selected_fluid_ml,
        ie.rescue_primary_selected_fluid_ml,
        ie.carrier_or_diluent_fluid_ml,
        greatest(
            0::numeric,
            extract(epoch FROM (least(ie.clipped_end, p.interval_start) - greatest(ie.clipped_start, p.interval_start - interval '1 hour')))::numeric
            / nullif(extract(epoch FROM (ie.clipped_end - ie.clipped_start))::numeric, 0)
        ) AS portion_fraction
    FROM work.csa_aki_deresus_h0_ipcw_panel_base p
    LEFT JOIN work.csa_aki_deresus_p05r3_trial_inputevents ie
      ON ie.trial_row_id = p.trial_row_id
     AND ie.trial_id = p.trial_id
     AND ie.stay_id = p.stay_id
     AND ie.clipped_start < p.interval_start
     AND ie.clipped_end > p.interval_start - interval '1 hour'
), valid AS (
    SELECT *
    FROM apportioned
    WHERE portion_end > portion_start
)
SELECT
    p.model_row_id,
    p.interval_start - interval '1 hour' AS input_prev1h_window_start,
    max(v.portion_end) AS input_prev1h_window_end,
    coalesce(max(CASE WHEN v.primary_selected_resuscitation_fluid = 1 THEN 1 ELSE 0 END), 0)::int AS selected_fluid_any_prev1h,
    coalesce(sum(v.overlap_amount_ml * v.portion_fraction) FILTER (WHERE v.primary_selected_resuscitation_fluid = 1), 0)::numeric AS selected_fluid_ml_prev1h,
    coalesce(sum(v.nonrescue_primary_selected_fluid_ml * v.portion_fraction), 0)::numeric AS nonrescue_selected_fluid_ml_prev1h,
    coalesce(sum(v.rescue_primary_selected_fluid_ml * v.portion_fraction), 0)::numeric AS rescue_selected_fluid_ml_prev1h,
    coalesce(count(*) FILTER (WHERE v.fluid_phenotype = 'excluded_blood_product'), 0)::int AS blood_product_any_prev1h,
    coalesce(sum(v.overlap_amount_ml * v.portion_fraction) FILTER (WHERE v.fluid_phenotype = 'excluded_blood_product'), 0)::numeric AS blood_product_ml_prev1h,
    coalesce(sum(v.carrier_or_diluent_fluid_ml * v.portion_fraction), 0)::numeric AS carrier_or_diluent_fluid_ml_prev1h
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN valid v USING (model_row_id)
GROUP BY p.model_row_id, p.interval_start;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_trial_inputs_prev1h_idx
    ON work.csa_aki_deresus_h0_ipcw_trial_inputs_prev1h(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_cumulative_fluid_history AS
WITH apportioned AS (
    SELECT
        p.model_row_id,
        p.decision_time AS cumulative_fluid_window_start,
        greatest(ie.clipped_start, p.decision_time) AS portion_start,
        least(ie.clipped_end, p.interval_start) AS portion_end,
        ie.primary_selected_resuscitation_fluid,
        ie.fluid_phenotype,
        ie.overlap_amount_ml,
        ie.nonrescue_primary_selected_fluid_ml,
        ie.rescue_primary_selected_fluid_ml,
        ie.carrier_or_diluent_fluid_ml,
        greatest(
            0::numeric,
            extract(epoch FROM (least(ie.clipped_end, p.interval_start) - greatest(ie.clipped_start, p.decision_time)))::numeric
            / nullif(extract(epoch FROM (ie.clipped_end - ie.clipped_start))::numeric, 0)
        ) AS portion_fraction
    FROM work.csa_aki_deresus_h0_ipcw_panel_base p
    LEFT JOIN work.csa_aki_deresus_p05r3_trial_inputevents ie
      ON ie.trial_row_id = p.trial_row_id
     AND ie.trial_id = p.trial_id
     AND ie.stay_id = p.stay_id
     AND ie.clipped_start < p.interval_start
     AND ie.clipped_end > p.decision_time
), valid AS (
    SELECT *
    FROM apportioned
    WHERE portion_end > portion_start
)
SELECT
    p.model_row_id,
    p.decision_time AS cumulative_fluid_window_start,
    max(v.portion_end) AS cumulative_fluid_window_end,
    coalesce(sum(v.overlap_amount_ml * v.portion_fraction) FILTER (WHERE v.primary_selected_resuscitation_fluid = 1), 0)::numeric
        AS cumulative_selected_fluid_ml_to_interval_start,
    coalesce(sum(v.nonrescue_primary_selected_fluid_ml * v.portion_fraction), 0)::numeric
        AS cumulative_nonrescue_selected_fluid_ml_to_interval_start,
    coalesce(sum(v.rescue_primary_selected_fluid_ml * v.portion_fraction), 0)::numeric
        AS cumulative_rescue_selected_fluid_ml_to_interval_start,
    coalesce(sum(v.overlap_amount_ml * v.portion_fraction) FILTER (WHERE v.fluid_phenotype = 'excluded_blood_product'), 0)::numeric
        AS cumulative_blood_product_ml_to_interval_start,
    coalesce(sum(v.carrier_or_diluent_fluid_ml * v.portion_fraction), 0)::numeric
        AS cumulative_carrier_or_diluent_fluid_ml_to_interval_start
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN valid v USING (model_row_id)
GROUP BY p.model_row_id, p.decision_time;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_cumulative_fluid_history_idx
    ON work.csa_aki_deresus_h0_ipcw_cumulative_fluid_history(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_loop_prev1h AS
SELECT
    p.model_row_id,
    CASE WHEN count(ie.*) > 0 THEN 1 ELSE 0 END AS loop_diuretic_any_prev1h,
    coalesce(sum(ie.amount), 0)::numeric AS loop_diuretic_amount_raw_prev1h
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN work.csa_aki_deresus_h0_ipcw_loop_diuretic_events ie
  ON ie.stay_id = p.stay_id
 AND ie.starttime < p.interval_start
 AND ie.endtime > p.interval_start - interval '1 hour'
GROUP BY p.model_row_id;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_loop_prev1h_idx
    ON work.csa_aki_deresus_h0_ipcw_loop_prev1h(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_inotrope_interval AS
SELECT
    p.model_row_id,
    CASE
        WHEN max(coalesce(vi.dobutamine, 0)) > 0
          OR max(coalesce(vi.milrinone, 0)) > 0
        THEN 1 ELSE 0
    END AS inotrope_active
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN work.csa_vaso_tte_phase1a_vasoactive_intervals vi
  ON vi.stay_id = p.stay_id
 AND vi.starttime <= p.interval_start
 AND vi.endtime > p.interval_start
GROUP BY p.model_row_id;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_inotrope_interval_idx
    ON work.csa_aki_deresus_h0_ipcw_inotrope_interval(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_resp_interval AS
SELECT
    p.model_row_id,
    CASE WHEN count(vent.*) > 0 THEN 1 ELSE 0 END AS respiratory_support_active
FROM work.csa_aki_deresus_h0_ipcw_panel_base p
LEFT JOIN work.csa_vaso_tte_phase1a_ventilation_intervals vent
  ON vent.stay_id = p.stay_id
 AND vent.starttime <= p.interval_start
 AND vent.endtime > p.interval_start
 AND vent.ventilation_status IN ('InvasiveVent', 'NonInvasiveVent', 'HFNC', 'SupplementalOxygen')
GROUP BY p.model_row_id;

CREATE UNIQUE INDEX csa_aki_deresus_h0_ipcw_resp_interval_idx
    ON work.csa_aki_deresus_h0_ipcw_resp_interval(model_row_id);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel AS
WITH raw_panel AS (
    SELECT
        p.*,
        neq.neq_dose_at_interval_start,
        prior_neq.prior_neq_dose_source,
        prior_neq.prior_neq_dose_prev2h_source,
        prior_neq.prior_neq_dose_prev3h_source,
        scr.last_scr_strict,
        scr.last_scr_time_strict,
        scr.baseline_scr_at_last,
        scr.last_scr_ratio_from_baseline,
        extract(epoch FROM (p.interval_start - scr.last_scr_time_strict)) / 3600.0 AS hours_since_last_scr_strict,
        lac.last_lactate_strict,
        lac.last_lactate_time_strict,
        extract(epoch FROM (p.interval_start - lac.last_lactate_time_strict)) / 3600.0 AS hours_since_last_lactate_strict,
        map_prev.map_prev1h_window_start_strict,
        map_prev.map_prev1h_window_end_strict,
        map_prev.map_n_prev1h_strict,
        map_prev.map_min_prev1h_strict,
        map_prev.map_mean_prev1h_strict,
        map_prev.map_lt65_count_prev1h_strict,
        map_prev.map_lt60_count_prev1h_strict,
        urine.urine_prev1h_window_start_strict,
        urine.urine_prev1h_window_end_strict,
        urine.urine_output_ml_prev1h_strict,
        inputs.input_prev1h_window_start,
        inputs.input_prev1h_window_end,
        inputs.selected_fluid_any_prev1h,
        inputs.selected_fluid_ml_prev1h,
        inputs.nonrescue_selected_fluid_ml_prev1h,
        inputs.rescue_selected_fluid_ml_prev1h,
        inputs.blood_product_any_prev1h,
        inputs.blood_product_ml_prev1h,
        inputs.carrier_or_diluent_fluid_ml_prev1h,
        cumfluid.cumulative_fluid_window_start,
        cumfluid.cumulative_fluid_window_end,
        cumfluid.cumulative_selected_fluid_ml_to_interval_start,
        cumfluid.cumulative_nonrescue_selected_fluid_ml_to_interval_start,
        cumfluid.cumulative_rescue_selected_fluid_ml_to_interval_start,
        cumfluid.cumulative_blood_product_ml_to_interval_start,
        cumfluid.cumulative_carrier_or_diluent_fluid_ml_to_interval_start,
        loops.loop_diuretic_any_prev1h,
        loops.loop_diuretic_amount_raw_prev1h,
        ino.inotrope_active,
        resp.respiratory_support_active
    FROM work.csa_aki_deresus_h0_ipcw_panel_base p
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_neq_at_interval neq USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_prior_neq_trajectory prior_neq USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_last_scr scr USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_last_lactate lac USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_map_prev1h map_prev USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_urine_prev1h urine USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_trial_inputs_prev1h inputs USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_cumulative_fluid_history cumfluid USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_loop_prev1h loops USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_inotrope_interval ino USING (model_row_id)
    LEFT JOIN work.csa_aki_deresus_h0_ipcw_resp_interval resp USING (model_row_id)
), fill_values AS (
    SELECT
        percentile_cont(0.50) WITHIN GROUP (ORDER BY decision_hour_after_aki)::numeric AS decision_hour_after_aki_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY decision_neq_dose)::numeric AS decision_neq_dose_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY map_mean_pre3h)::numeric AS map_mean_pre3h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY map_min_pre3h)::numeric AS map_min_pre3h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY map_mean_entry_prev1h)::numeric AS map_mean_entry_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY map_min_entry_prev1h)::numeric AS map_min_entry_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY neq_dose_at_interval_start)::numeric AS neq_dose_at_interval_start_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY last_scr_strict)::numeric AS last_scr_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY baseline_scr_at_last)::numeric AS baseline_scr_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY last_scr_ratio_from_baseline)::numeric AS last_scr_ratio_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY hours_since_last_scr_strict)::numeric AS hours_since_last_scr_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY last_lactate_strict)::numeric AS last_lactate_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY hours_since_last_lactate_strict)::numeric AS hours_since_last_lactate_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY map_mean_prev1h_strict)::numeric AS map_mean_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY map_min_prev1h_strict)::numeric AS map_min_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY map_n_prev1h_strict)::numeric AS map_n_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY map_lt60_count_prev1h_strict)::numeric AS map_lt60_count_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY urine_output_ml_prev1h_strict)::numeric AS urine_output_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY selected_fluid_ml_prev1h)::numeric AS selected_fluid_ml_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY nonrescue_selected_fluid_ml_prev1h)::numeric AS nonrescue_selected_fluid_ml_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY rescue_selected_fluid_ml_prev1h)::numeric AS rescue_selected_fluid_ml_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY blood_product_ml_prev1h)::numeric AS blood_product_ml_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY carrier_or_diluent_fluid_ml_prev1h)::numeric AS carrier_or_diluent_fluid_ml_prev1h_median,
        percentile_cont(0.50) WITHIN GROUP (ORDER BY loop_diuretic_amount_raw_prev1h)::numeric AS loop_diuretic_amount_prev1h_median
    FROM raw_panel
)
SELECT
    r.*,
    CASE WHEN r.decision_neq_dose IS NULL THEN 1 ELSE 0 END AS decision_neq_dose_missing,
    CASE WHEN r.map_mean_pre3h IS NULL THEN 1 ELSE 0 END AS map_mean_pre3h_missing,
    CASE WHEN r.map_min_pre3h IS NULL THEN 1 ELSE 0 END AS map_min_pre3h_missing,
    CASE WHEN r.map_mean_entry_prev1h IS NULL THEN 1 ELSE 0 END AS map_mean_entry_prev1h_missing,
    CASE WHEN r.map_min_entry_prev1h IS NULL THEN 1 ELSE 0 END AS map_min_entry_prev1h_missing,
    CASE WHEN r.neq_dose_at_interval_start IS NULL THEN 1 ELSE 0 END AS neq_dose_at_interval_start_missing,
    CASE WHEN r.last_scr_strict IS NULL THEN 1 ELSE 0 END AS last_scr_missing,
    CASE WHEN r.hours_since_last_scr_strict IS NULL THEN 1 ELSE 0 END AS hours_since_last_scr_missing,
    CASE WHEN r.last_lactate_strict IS NULL THEN 1 ELSE 0 END AS last_lactate_missing,
    CASE WHEN r.hours_since_last_lactate_strict IS NULL THEN 1 ELSE 0 END AS hours_since_last_lactate_missing,
    CASE WHEN r.map_mean_prev1h_strict IS NULL THEN 1 ELSE 0 END AS map_prev1h_missing,
    CASE WHEN r.map_min_prev1h_strict IS NULL THEN 1 ELSE 0 END AS map_min_prev1h_missing,
    CASE WHEN r.urine_output_ml_prev1h_strict IS NULL THEN 1 ELSE 0 END AS urine_output_prev1h_missing,
    coalesce(r.decision_hour_after_aki, f.decision_hour_after_aki_median, 0)::numeric AS decision_hour_after_aki_model,
    coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric AS decision_neq_dose_model,
    coalesce(r.map_mean_pre3h, f.map_mean_pre3h_median, 70)::numeric AS map_mean_pre3h_model,
    coalesce(r.map_min_pre3h, f.map_min_pre3h_median, 65)::numeric AS map_min_pre3h_model,
    coalesce(r.map_mean_entry_prev1h, f.map_mean_entry_prev1h_median, 70)::numeric AS map_mean_entry_prev1h_model,
    coalesce(r.map_min_entry_prev1h, f.map_min_entry_prev1h_median, 65)::numeric AS map_min_entry_prev1h_model,
    coalesce(r.map_lt60_count_entry_prev1h, 0)::numeric AS map_lt60_count_entry_prev1h_model,
    coalesce(r.active_iabp_at_decision, 0)::int AS active_iabp_at_decision_model,
    coalesce(r.established_support_ge3h, 1)::int AS established_support_ge3h_model,
    coalesce(r.neq_dose_at_interval_start, f.neq_dose_at_interval_start_median, r.decision_neq_dose, 0.05)::numeric AS neq_dose_at_interval_start_model,
    CASE
        WHEN r.hour_after_decision = 0 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
        WHEN r.prior_neq_dose_source IS NULL THEN 0::numeric
        ELSE r.prior_neq_dose_source::numeric
    END AS prior_neq_dose_model,
    CASE
        WHEN r.hour_after_decision = 0 THEN 0
        WHEN r.prior_neq_dose_source IS NULL THEN 1
        ELSE 0
    END AS prior_off_support_model,
    (
        CASE
            WHEN r.hour_after_decision = 0 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
            WHEN r.prior_neq_dose_source IS NULL THEN 0::numeric
            ELSE r.prior_neq_dose_source::numeric
        END
        / nullif(coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05), 0)
    )::numeric AS prior_dose_ratio_model,
    CASE
        WHEN r.hour_after_decision <= 1 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
        WHEN r.prior_neq_dose_prev2h_source IS NULL THEN 0::numeric
        ELSE r.prior_neq_dose_prev2h_source::numeric
    END AS prior_neq_dose_prev2h_model,
    CASE
        WHEN r.hour_after_decision <= 1 THEN 0
        WHEN r.prior_neq_dose_prev2h_source IS NULL THEN 1
        ELSE 0
    END AS prior_off_support_prev2h_model,
    (
        CASE
            WHEN r.hour_after_decision <= 1 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
            WHEN r.prior_neq_dose_prev2h_source IS NULL THEN 0::numeric
            ELSE r.prior_neq_dose_prev2h_source::numeric
        END
        / nullif(coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05), 0)
    )::numeric AS prior_dose_ratio_prev2h_model,
    CASE
        WHEN r.hour_after_decision <= 2 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
        WHEN r.prior_neq_dose_prev3h_source IS NULL THEN 0::numeric
        ELSE r.prior_neq_dose_prev3h_source::numeric
    END AS prior_neq_dose_prev3h_model,
    CASE
        WHEN r.hour_after_decision <= 2 THEN 0
        WHEN r.prior_neq_dose_prev3h_source IS NULL THEN 1
        ELSE 0
    END AS prior_off_support_prev3h_model,
    (
        CASE
            WHEN r.hour_after_decision <= 2 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
            WHEN r.prior_neq_dose_prev3h_source IS NULL THEN 0::numeric
            ELSE r.prior_neq_dose_prev3h_source::numeric
        END
        / nullif(coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05), 0)
    )::numeric AS prior_dose_ratio_prev3h_model,
    (
        (
            CASE
                WHEN r.hour_after_decision = 0 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
                WHEN r.prior_neq_dose_source IS NULL THEN 0::numeric
                ELSE r.prior_neq_dose_source::numeric
            END
        )
        -
        (
            CASE
                WHEN r.hour_after_decision <= 1 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
                WHEN r.prior_neq_dose_prev2h_source IS NULL THEN 0::numeric
                ELSE r.prior_neq_dose_prev2h_source::numeric
            END
        )
    )::numeric / nullif(coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05), 0)
        AS prior_dose_ratio_change_1h_model,
    (
        (
            CASE
                WHEN r.hour_after_decision = 0 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
                WHEN r.prior_neq_dose_source IS NULL THEN 0::numeric
                ELSE r.prior_neq_dose_source::numeric
            END
        )
        -
        (
            CASE
                WHEN r.hour_after_decision <= 2 THEN coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05)::numeric
                WHEN r.prior_neq_dose_prev3h_source IS NULL THEN 0::numeric
                ELSE r.prior_neq_dose_prev3h_source::numeric
            END
        )
    )::numeric / (2 * nullif(coalesce(r.decision_neq_dose, f.decision_neq_dose_median, 0.05), 0))
        AS prior_dose_ratio_slope_3h_model,
    coalesce(r.last_scr_strict, f.last_scr_median, 1.0)::numeric AS last_scr_model,
    coalesce(r.baseline_scr_at_last, f.baseline_scr_median, 1.0)::numeric AS baseline_scr_model,
    coalesce(r.last_scr_ratio_from_baseline, f.last_scr_ratio_median, 1.0)::numeric AS last_scr_ratio_from_baseline_model,
    coalesce(r.hours_since_last_scr_strict, f.hours_since_last_scr_median, 0)::numeric AS hours_since_last_scr_model,
    coalesce(r.last_lactate_strict, f.last_lactate_median, 2.0)::numeric AS last_lactate_model,
    coalesce(r.hours_since_last_lactate_strict, f.hours_since_last_lactate_median, 999)::numeric AS hours_since_last_lactate_model,
    coalesce(r.map_mean_prev1h_strict, f.map_mean_prev1h_median, 70)::numeric AS map_mean_prev1h_model,
    coalesce(r.map_min_prev1h_strict, f.map_min_prev1h_median, 65)::numeric AS map_min_prev1h_model,
    coalesce(r.map_n_prev1h_strict, f.map_n_prev1h_median, 0)::numeric AS map_n_prev1h_model,
    coalesce(r.map_lt65_count_prev1h_strict, 0)::numeric AS map_lt65_count_prev1h_model,
    coalesce(r.map_lt60_count_prev1h_strict, f.map_lt60_count_prev1h_median, 0)::numeric AS map_lt60_count_prev1h_model,
    coalesce(r.urine_output_ml_prev1h_strict, f.urine_output_prev1h_median, 0)::numeric AS urine_output_ml_prev1h_model,
    coalesce(r.selected_fluid_any_prev1h, 0)::int AS selected_fluid_any_prev1h_model,
    coalesce(r.selected_fluid_ml_prev1h, f.selected_fluid_ml_prev1h_median, 0)::numeric AS selected_fluid_ml_prev1h_model,
    coalesce(r.nonrescue_selected_fluid_ml_prev1h, f.nonrescue_selected_fluid_ml_prev1h_median, 0)::numeric AS nonrescue_selected_fluid_ml_prev1h_model,
    coalesce(r.rescue_selected_fluid_ml_prev1h, f.rescue_selected_fluid_ml_prev1h_median, 0)::numeric AS rescue_selected_fluid_ml_prev1h_model,
    coalesce(r.blood_product_any_prev1h, 0)::int AS blood_product_any_prev1h_model,
    coalesce(r.blood_product_ml_prev1h, f.blood_product_ml_prev1h_median, 0)::numeric AS blood_product_ml_prev1h_model,
    coalesce(r.carrier_or_diluent_fluid_ml_prev1h, f.carrier_or_diluent_fluid_ml_prev1h_median, 0)::numeric AS carrier_or_diluent_fluid_ml_prev1h_model,
    coalesce(r.cumulative_selected_fluid_ml_to_interval_start, 0)::numeric AS cumulative_selected_fluid_ml_model,
    coalesce(r.cumulative_nonrescue_selected_fluid_ml_to_interval_start, 0)::numeric AS cumulative_nonrescue_selected_fluid_ml_model,
    coalesce(r.cumulative_rescue_selected_fluid_ml_to_interval_start, 0)::numeric AS cumulative_rescue_selected_fluid_ml_model,
    coalesce(r.cumulative_blood_product_ml_to_interval_start, 0)::numeric AS cumulative_blood_product_ml_model,
    coalesce(r.cumulative_carrier_or_diluent_fluid_ml_to_interval_start, 0)::numeric AS cumulative_carrier_or_diluent_fluid_ml_model,
    coalesce(r.loop_diuretic_any_prev1h, 0)::int AS loop_diuretic_any_prev1h_model,
    coalesce(r.loop_diuretic_amount_raw_prev1h, f.loop_diuretic_amount_prev1h_median, 0)::numeric AS loop_diuretic_amount_prev1h_model,
    coalesce(r.inotrope_active, 0)::int AS inotrope_active_model,
    coalesce(r.respiratory_support_active, 0)::int AS respiratory_support_active_model,
    coalesce(r.major_rescue_started_before_interval_raw, 0)::int AS major_rescue_started_before_interval_model,
    CASE
        WHEN coalesce(r.map_mean_prev1h_strict, f.map_mean_prev1h_median, 70) < 65
          OR coalesce(r.map_lt60_count_prev1h_strict, f.map_lt60_count_prev1h_median, 0) >= 1
        THEN 1 ELSE 0
    END AS rescue_state_prev1h_model
FROM raw_panel r
CROSS JOIN fill_values f;

CREATE INDEX csa_aki_deresus_h0_ipcw_hourly_covariate_panel_clone_idx
    ON work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel(clone_id, hour_after_decision);
CREATE INDEX csa_aki_deresus_h0_ipcw_hourly_covariate_panel_strategy_idx
    ON work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel(assigned_strategy, hour_after_decision);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_temporal_order_audit AS
SELECT *
FROM (
    SELECT 'last_scr_time_strict' AS covariate_name,
           count(*) FILTER (WHERE last_scr_time_strict IS NOT NULL)::bigint AS available_rows,
           count(*) FILTER (WHERE last_scr_time_strict >= interval_start)::bigint AS violation_rows
    FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL
    SELECT 'last_lactate_time_strict',
           count(*) FILTER (WHERE last_lactate_time_strict IS NOT NULL)::bigint,
           count(*) FILTER (WHERE last_lactate_time_strict >= interval_start)::bigint
    FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL
    SELECT 'map_prev1h_window_end_strict',
           count(*) FILTER (WHERE map_prev1h_window_end_strict IS NOT NULL)::bigint,
           count(*) FILTER (WHERE map_prev1h_window_end_strict > interval_start)::bigint
    FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL
    SELECT 'urine_prev1h_window_end_strict',
           count(*) FILTER (WHERE urine_prev1h_window_end_strict IS NOT NULL)::bigint,
           count(*) FILTER (WHERE urine_prev1h_window_end_strict > interval_start)::bigint
    FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL
    SELECT 'input_prev1h_window_end',
           count(*) FILTER (WHERE input_prev1h_window_end IS NOT NULL)::bigint,
           count(*) FILTER (WHERE input_prev1h_window_end > interval_start)::bigint
    FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL
    SELECT 'cumulative_fluid_window_end',
           count(*) FILTER (WHERE cumulative_fluid_window_end IS NOT NULL)::bigint,
           count(*) FILTER (WHERE cumulative_fluid_window_end > interval_start)::bigint
    FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
) v;

CREATE TABLE work.csa_aki_deresus_h0_ipcw_missingness_audit AS
WITH long_form AS (
    SELECT assigned_strategy, hour_after_decision, 'last_scr' AS variable_name, last_scr_missing AS missing FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL SELECT assigned_strategy, hour_after_decision, 'hours_since_last_scr', hours_since_last_scr_missing FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL SELECT assigned_strategy, hour_after_decision, 'last_lactate', last_lactate_missing FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL SELECT assigned_strategy, hour_after_decision, 'hours_since_last_lactate', hours_since_last_lactate_missing FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL SELECT assigned_strategy, hour_after_decision, 'map_prev1h', map_prev1h_missing FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL SELECT assigned_strategy, hour_after_decision, 'urine_output_prev1h', urine_output_prev1h_missing FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
    UNION ALL SELECT assigned_strategy, hour_after_decision, 'neq_dose_at_interval_start', neq_dose_at_interval_start_missing FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
)
SELECT
    assigned_strategy,
    hour_after_decision,
    variable_name,
    count(*)::bigint AS rows,
    sum(missing)::bigint AS missing_rows,
    (sum(missing)::numeric / nullif(count(*), 0))::numeric AS missing_fraction
FROM long_form
GROUP BY assigned_strategy, hour_after_decision, variable_name;

CREATE TABLE work.csa_aki_deresus_h0_ipcw_censor_model_risk_set AS
SELECT
    *,
    (
        prior_dose_ratio_model * rescue_state_prev1h_model
    )::numeric AS prior_dose_ratio_x_rescue_model,
    subject_id::text AS cluster_unit
FROM work.csa_aki_deresus_h0_ipcw_hourly_covariate_panel
WHERE row_type in ('risk_interval', 'staged_h3_boundary', 'staged_h4_boundary', 'staged_h5_boundary', 'grace_end_boundary')
  AND death_next = 0
  AND competing_discharge_next = 0
  AND observation_end_next = 0;

CREATE INDEX csa_aki_deresus_h0_ipcw_censor_model_risk_set_idx
    ON work.csa_aki_deresus_h0_ipcw_censor_model_risk_set(assigned_strategy, clone_id, hour_after_decision);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_censor_model_risk_set_summary AS
SELECT
    assigned_strategy,
    hour_after_decision,
    row_type,
    count(*)::bigint AS rows,
    count(DISTINCT trial_row_id)::bigint AS trial_rows,
    count(DISTINCT subject_id)::bigint AS patients,
    sum(artificial_censor_next)::bigint AS artificial_censor_rows,
    sum(uncensored)::bigint AS uncensored_rows
FROM work.csa_aki_deresus_h0_ipcw_censor_model_risk_set
GROUP BY assigned_strategy, hour_after_decision, row_type;

CREATE TABLE work.csa_aki_deresus_h0_ipcw_protocol_weight_rules AS
SELECT *
FROM (
    VALUES
        ('phase', 'MIMIC-H0 IPCW sequential IPCW diagnostics only; no treatment-effect estimation.'),
        ('risk_set', 'Rows are Phase1A-r8 risk intervals plus Strategy A h3/h4/h5 staged-boundary and h6 grace-end boundary rows; death, alive discharge, and observation-end intervals are excluded; artificial-censor intervals are retained.'),
        ('h3_boundary', 'The staged intermediate A target decision is represented by row_type = staged_h3_boundary and hour_after_decision = 3.'),
        ('h4_boundary', 'The delayed A de-intensification target decision requires support not above the decision dose and is represented by row_type = staged_h4_boundary and hour_after_decision = 4.'),
        ('h5_boundary', 'The delayed A de-intensification target decision requires support off/<=75% of the decision dose and is represented by row_type = staged_h5_boundary and hour_after_decision = 5.'),
        ('h6_boundary', 'The grace-end target decision is represented by row_type = grace_end_boundary and hour_after_decision = 6.'),
        ('time_order', 'Labs are strict < interval_start; vitals/urine windows end <= interval_start; inputevent history is clipped to information through interval_start.'),
        ('modeling', 'Strategy A uses separate h0-h2 early-deviation, h3 staged-target, h3 risk-interval, h4 staged-target, h4 risk-interval, h5 staged-target, h5 risk-interval, and h6 final-target censor models; Strategy B keeps one pooled h0-h6 model; fixed formula; no data-adaptive term dropping.'),
        ('numerator', 'uncensored ~ C(hour_after_decision) + C(decision_hour_after_aki).'),
        ('denominator', 'numerator + entry hemodynamics/support + prior dose path with off-support encoded as zero + kidney/lactate/MAP/urine/fluid/blood/diuretic/inotrope/respiratory support + cumulative non-rescue fluid + missingness indicators; A h3/h4/h5/h6 boundary models additionally include prior 2-3h pressor trajectory.'),
        ('weights', 'Final retained-clone IPCW equals the last completed cumulative stabilized censoring weight.'),
        ('clustering', 'Patient/subject_id is the repeated mini-trial cluster unit for later outcome inference.')
) AS x(component, locked_rule);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_source_lock_ledger AS
SELECT *
FROM (
    VALUES
        ('clone/censor source', 'work.csa_aki_deresus_h0_clone_level_dataset and assignment_panel', 'sealed_phase1a_r8_candidate', 'MIMIC-H0 IPCW does not reopen cohort, strategies, terminal ordering, or artificial-censor definitions.'),
        ('entry source', 'work.csa_aki_deresus_p05r3_eligible_trials', 'sealed_phase0_5_r3', 'Fresh AKI-onset sequential trial rows and entry hemodynamic eligibility.'),
        ('vasopressor history', 'work.csa_aki_deresus_p05r3_neq_intervals', 'sealed_phase0_5_r3', 'Prior NE-equivalent uses the previous hourly mark; no active interval is encoded as off support with dose 0.'),
        ('kidney labs', 'work.csa_vaso_tte_scr_sequence', 'candidate_phase1b', 'Most recent SCr strictly before interval_start; missingness indicator retained.'),
        ('lactate', 'work.csa_vaso_tte_labs_relevant', 'candidate_phase1b', 'Most recent lactate strictly before interval_start; missingness indicator retained.'),
        ('MAP', :'derived_schema' || '.vitalsign', 'candidate_phase1b', 'Prior-hour window ending at interval_start.'),
        ('urine output', :'derived_schema' || '.urine_output', 'candidate_phase1b', 'Prior-hour urine output ending at interval_start.'),
        ('fluids/blood history', 'work.csa_aki_deresus_p05r3_trial_inputevents', 'candidate_mimic_h0_ipcw', 'Prior-hour apportioned selected-fluid, carrier, and blood-product history plus cumulative non-rescue selected-fluid used before the current interval.'),
        ('cointerventions', :'icu_schema' || '.inputevents plus work vasoactive/ventilation intervals', 'candidate_phase1b', 'Loop diuretic, inotrope, and respiratory support history.')
) AS x(domain, source_table, status, note);

CREATE TABLE work.csa_aki_deresus_h0_ipcw_version_passport AS
SELECT *
FROM (
    VALUES
        ('phase_status', 'MIMIC-H0 IPCW sequential IPCW diagnostics; outcome effect estimation not run'),
        ('database_required', 'mimiciv31'),
        ('analysis_sql', 'sql/88_csa_aki_deresus_mimic_h0_ipcw_delayed_staged_ipcw_preflight.sql'),
        ('runner', 'scripts/run_csa_aki_deresus_mimic_h0_ipcw_delayed_staged_ipcw_preflight.sh'),
        ('effect_estimation', 'not run')
) AS x(field, value);

\echo 'CSA-AKI de-resuscitation MIMIC-H0 IPCW SQL complete.'

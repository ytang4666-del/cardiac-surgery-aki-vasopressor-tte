\set ON_ERROR_STOP on

SELECT coalesce((
    SELECT table_schema
    FROM information_schema.tables
    WHERE table_name = 'inputevents'
      AND table_schema IN ('mimiciv_icu', 'icu')
    ORDER BY CASE table_schema WHEN 'mimiciv_icu' THEN 1 ELSE 2 END
    LIMIT 1
), 'missing') AS icu_schema \gset

SELECT coalesce((
    SELECT table_schema
    FROM information_schema.tables
    WHERE table_name = 'norepinephrine_equivalent_dose'
      AND table_schema IN ('mimiciv_derived', 'derived')
    ORDER BY CASE table_schema WHEN 'mimiciv_derived' THEN 1 ELSE 2 END
    LIMIT 1
), 'missing') AS derived_schema \gset

DO $$
BEGIN
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_vaso_tte_outcomes'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_vaso_tte_outcomes. Run v3.1 pre-CCW gate first.';
    END IF;
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_vaso_tte_pressor_trajectory_patient_audit'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_vaso_tte_pressor_trajectory_patient_audit. Run v3.1 pre-CCW gate first.';
    END IF;
END $$;

DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_version_passport;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_source_lock_ledger;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_dynamic_strategy_candidate_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_eligibility_sensitivity_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_strategy_path_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_hourly_panel_coverage_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_patient_strategy_features;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_hourly_panel;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_hourly_intercurrent;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_hourly_cointerventions;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_hourly_kidney;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_hourly_hemodynamics;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_hourly_treatment;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_inputevents_hourly;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_urine_window;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_labs_window;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_vitals_window;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_ventilation_intervals;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_vasoactive_intervals;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_neq_intervals;
DROP TABLE IF EXISTS work.csa_vaso_tte_phase1a_hour_grid;

CREATE TABLE work.csa_vaso_tte_phase1a_hour_grid AS
SELECT
    o.subject_id,
    o.hadm_id,
    o.stay_id,
    o.aki_onset_time,
    o.t0_time,
    o.t0_hours_after_aki,
    o.neq_dose_t0,
    o.neq_dose_plus6,
    o.map_n_pre3h,
    o.map_min_pre3h,
    o.map_mean_pre3h,
    o.primary_renal_progression_7d,
    o.rrt_t0_to_7d,
    o.death_t0_to_7d,
    o.observed_strategy_proxy_6h,
    t.outtime AS index_icu_outtime,
    t.dischtime AS hospital_dischtime,
    t.deathtime AS admission_deathtime,
    t.map_first_time_pre3h,
    t.map_last_time_pre3h,
    extract(epoch FROM (t.map_last_time_pre3h - t.map_first_time_pre3h)) / 60.0 AS map_span_minutes_pre3h,
    gs.hour_after_t0::int,
    o.t0_time + (gs.hour_after_t0 || ' hours')::interval AS hour_start,
    o.t0_time + ((gs.hour_after_t0 + 1) || ' hours')::interval AS hour_end
FROM work.csa_vaso_tte_outcomes o
JOIN work.csa_vaso_tte_t0_cohort t USING (stay_id)
CROSS JOIN generate_series(0, 24) AS gs(hour_after_t0);

CREATE INDEX csa_vaso_tte_phase1a_hour_grid_stay_hour_idx
    ON work.csa_vaso_tte_phase1a_hour_grid(stay_id, hour_after_t0);
CREATE INDEX csa_vaso_tte_phase1a_hour_grid_stay_time_idx
    ON work.csa_vaso_tte_phase1a_hour_grid(stay_id, hour_start);

CREATE TABLE work.csa_vaso_tte_phase1a_neq_intervals AS
SELECT
    ne.stay_id,
    ne.starttime,
    ne.endtime,
    ne.norepinephrine_equivalent_dose::numeric AS neq_dose
FROM :"derived_schema".norepinephrine_equivalent_dose ne
JOIN (
    SELECT stay_id, min(t0_time) AS t0_time
    FROM work.csa_vaso_tte_outcomes
    GROUP BY stay_id
) c USING (stay_id)
WHERE ne.norepinephrine_equivalent_dose > 0
  AND ne.starttime < c.t0_time + interval '25 hours'
  AND coalesce(ne.endtime, ne.starttime) > c.t0_time - interval '6 hours';

CREATE INDEX csa_vaso_tte_phase1a_neq_intervals_stay_time_idx
    ON work.csa_vaso_tte_phase1a_neq_intervals(stay_id, starttime, endtime);

CREATE TABLE work.csa_vaso_tte_phase1a_vasoactive_intervals AS
SELECT
    va.stay_id,
    va.starttime,
    va.endtime,
    va.dopamine::numeric AS dopamine,
    va.epinephrine::numeric AS epinephrine,
    va.norepinephrine::numeric AS norepinephrine,
    va.phenylephrine::numeric AS phenylephrine,
    va.vasopressin::numeric AS vasopressin,
    va.dobutamine::numeric AS dobutamine,
    va.milrinone::numeric AS milrinone
FROM :"derived_schema".vasoactive_agent va
JOIN (
    SELECT stay_id, min(t0_time) AS t0_time
    FROM work.csa_vaso_tte_outcomes
    GROUP BY stay_id
) c USING (stay_id)
WHERE va.starttime < c.t0_time + interval '25 hours'
  AND coalesce(va.endtime, va.starttime) > c.t0_time - interval '6 hours';

CREATE INDEX csa_vaso_tte_phase1a_vasoactive_intervals_stay_time_idx
    ON work.csa_vaso_tte_phase1a_vasoactive_intervals(stay_id, starttime, endtime);

CREATE TABLE work.csa_vaso_tte_phase1a_ventilation_intervals AS
SELECT
    v.stay_id,
    v.starttime,
    v.endtime,
    v.ventilation_status
FROM :"derived_schema".ventilation v
JOIN (
    SELECT stay_id, min(t0_time) AS t0_time
    FROM work.csa_vaso_tte_outcomes
    GROUP BY stay_id
) c USING (stay_id)
WHERE v.starttime < c.t0_time + interval '25 hours'
  AND coalesce(v.endtime, v.starttime) > c.t0_time - interval '6 hours';

CREATE INDEX csa_vaso_tte_phase1a_ventilation_intervals_stay_time_idx
    ON work.csa_vaso_tte_phase1a_ventilation_intervals(stay_id, starttime, endtime);

CREATE TABLE work.csa_vaso_tte_phase1a_vitals_window AS
SELECT
    v.subject_id,
    v.stay_id,
    v.charttime,
    coalesce(v.mbp, v.mbp_ni)::numeric AS map_value,
    v.heart_rate::numeric AS heart_rate,
    v.sbp::numeric AS sbp,
    v.sbp_ni::numeric AS sbp_ni,
    v.dbp::numeric AS dbp,
    v.dbp_ni::numeric AS dbp_ni
FROM :"derived_schema".vitalsign v
JOIN (
    SELECT stay_id, min(t0_time) AS t0_time
    FROM work.csa_vaso_tte_outcomes
    GROUP BY stay_id
) c USING (stay_id)
WHERE v.charttime > c.t0_time - interval '7 hours'
  AND v.charttime <= c.t0_time + interval '25 hours'
  AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200;

CREATE INDEX csa_vaso_tte_phase1a_vitals_window_stay_time_idx
    ON work.csa_vaso_tte_phase1a_vitals_window(stay_id, charttime);

CREATE TABLE work.csa_vaso_tte_phase1a_labs_window AS
SELECT
    l.subject_id,
    l.index_hadm_id AS hadm_id,
    l.stay_id,
    l.variable,
    l.charttime,
    l.valuenum
FROM work.csa_vaso_tte_labs_relevant l
JOIN (
    SELECT stay_id, min(t0_time) AS t0_time
    FROM work.csa_vaso_tte_outcomes
    GROUP BY stay_id
) c USING (stay_id)
WHERE l.charttime > c.t0_time - interval '24 hours'
  AND l.charttime <= c.t0_time + interval '25 hours';

CREATE INDEX csa_vaso_tte_phase1a_labs_window_stay_var_time_idx
    ON work.csa_vaso_tte_phase1a_labs_window(stay_id, variable, charttime);

CREATE TABLE work.csa_vaso_tte_phase1a_urine_window AS
SELECT
    u.stay_id,
    u.charttime,
    u.urineoutput::numeric AS urineoutput
FROM :"derived_schema".urine_output u
JOIN (
    SELECT stay_id, min(t0_time) AS t0_time
    FROM work.csa_vaso_tte_outcomes
    GROUP BY stay_id
) c USING (stay_id)
WHERE u.charttime > c.t0_time - interval '6 hours'
  AND u.charttime <= c.t0_time + interval '25 hours'
  AND u.urineoutput >= 0;

CREATE INDEX csa_vaso_tte_phase1a_urine_window_stay_time_idx
    ON work.csa_vaso_tte_phase1a_urine_window(stay_id, charttime);

CREATE TABLE work.csa_vaso_tte_phase1a_inputevents_hourly AS
SELECT
    g.stay_id,
    g.hour_after_t0,
    max(CASE WHEN lower(di.label) ~ '(furosemide|lasix|bumetanide|bumex|torsemide)' THEN 1 ELSE 0 END)::int AS loop_diuretic_any,
    sum(CASE
        WHEN lower(di.label) ~ '(furosemide|lasix|bumetanide|bumex|torsemide)'
         AND ie.amount > 0
        THEN ie.amount ELSE 0 END)::numeric AS loop_diuretic_amount_raw,
    max(CASE WHEN lower(di.label) ~ '(red blood|packed red|rbc|platelet|fresh frozen|ffp|cryoprecipitate|plasma)' THEN 1 ELSE 0 END)::int AS blood_product_any,
    sum(CASE
        WHEN lower(di.label) ~ '(red blood|packed red|rbc|platelet|fresh frozen|ffp|cryoprecipitate|plasma)'
         AND lower(coalesce(ie.amountuom, '')) IN ('ml', 'l')
         AND ie.amount > 0
        THEN CASE WHEN lower(ie.amountuom) = 'l' THEN ie.amount * 1000 ELSE ie.amount END
        ELSE 0 END)::numeric AS blood_product_amount_ml,
    max(CASE WHEN lower(di.label) ~ '(albumin|normal saline|lactated|ringer|dextrose|crystalloid)' THEN 1 ELSE 0 END)::int AS fluid_input_any,
    sum(CASE
        WHEN lower(di.label) ~ '(albumin|normal saline|lactated|ringer|dextrose|crystalloid)'
         AND lower(coalesce(ie.amountuom, '')) IN ('ml', 'l')
         AND ie.amount > 0
        THEN CASE WHEN lower(ie.amountuom) = 'l' THEN ie.amount * 1000 ELSE ie.amount END
        ELSE 0 END)::numeric AS fluid_input_amount_ml
FROM work.csa_vaso_tte_phase1a_hour_grid g
LEFT JOIN :"icu_schema".inputevents ie
  ON ie.stay_id = g.stay_id
 AND ie.starttime >= g.hour_start
 AND ie.starttime < g.hour_end
LEFT JOIN :"icu_schema".d_items di
  ON ie.itemid = di.itemid
GROUP BY g.stay_id, g.hour_after_t0;

CREATE INDEX csa_vaso_tte_phase1a_inputevents_hourly_stay_hour_idx
    ON work.csa_vaso_tte_phase1a_inputevents_hourly(stay_id, hour_after_t0);

CREATE TABLE work.csa_vaso_tte_phase1a_hourly_treatment AS
SELECT
    g.stay_id,
    g.hour_after_t0,
    g.hour_start,
    g.neq_dose_t0,
    ne.neq_dose_hour,
    CASE WHEN ne.neq_dose_hour IS NOT NULL AND ne.neq_dose_hour > 0 THEN 1 ELSE 0 END AS pressor_active,
    CASE WHEN ne.neq_dose_hour IS NULL OR ne.neq_dose_hour <= 0 THEN 1 ELSE 0 END AS off_pressor_support,
    CASE WHEN ne.neq_dose_hour IS NOT NULL THEN ne.neq_dose_hour / nullif(g.neq_dose_t0, 0) END AS dose_ratio_from_t0,
    CASE WHEN ne.neq_dose_hour IS NULL OR ne.neq_dose_hour <= 0 THEN 1 ELSE 0 END AS dose_ratio_eq0_or_off,
    CASE WHEN ne.neq_dose_hour IS NOT NULL AND ne.neq_dose_hour <= g.neq_dose_t0 * 0.50 THEN 1 ELSE 0 END AS dose_le50_t0,
    CASE WHEN ne.neq_dose_hour IS NOT NULL AND ne.neq_dose_hour >= g.neq_dose_t0 * 0.75 THEN 1 ELSE 0 END AS dose_ge75_t0,
    CASE WHEN ne.neq_dose_hour IS NOT NULL AND ne.neq_dose_hour >= g.neq_dose_t0 * 1.25 THEN 1 ELSE 0 END AS dose_ge125_t0,
    CASE WHEN ne.neq_dose_hour IS NOT NULL AND ne.neq_dose_hour >= g.neq_dose_t0 * 1.50 THEN 1 ELSE 0 END AS dose_ge150_t0,
    CASE WHEN ne.neq_dose_hour IS NOT NULL AND ne.neq_dose_hour >= g.neq_dose_t0 * 2.00 THEN 1 ELSE 0 END AS dose_ge200_t0,
    CASE WHEN ne.neq_dose_hour IS NOT NULL AND ne.neq_dose_hour > 0.20 THEN 1 ELSE 0 END AS dose_gt020,
    va.norepinephrine,
    va.epinephrine,
    va.phenylephrine,
    va.vasopressin,
    va.dopamine,
    va.dobutamine,
    va.milrinone,
    CASE WHEN coalesce(va.dobutamine, 0) > 0 OR coalesce(va.milrinone, 0) > 0 THEN 1 ELSE 0 END AS inotrope_active
FROM work.csa_vaso_tte_phase1a_hour_grid g
LEFT JOIN LATERAL (
    SELECT max(neq_dose) AS neq_dose_hour
    FROM work.csa_vaso_tte_phase1a_neq_intervals ne
    WHERE ne.stay_id = g.stay_id
      AND ne.starttime <= g.hour_start
      AND coalesce(ne.endtime, ne.starttime) > g.hour_start
) ne ON true
LEFT JOIN LATERAL (
    SELECT
        max(norepinephrine) FILTER (WHERE norepinephrine > 0) AS norepinephrine,
        max(epinephrine) FILTER (WHERE epinephrine > 0) AS epinephrine,
        max(phenylephrine) FILTER (WHERE phenylephrine > 0) AS phenylephrine,
        max(vasopressin) FILTER (WHERE vasopressin > 0) AS vasopressin,
        max(dopamine) FILTER (WHERE dopamine > 0) AS dopamine,
        max(dobutamine) FILTER (WHERE dobutamine > 0) AS dobutamine,
        max(milrinone) FILTER (WHERE milrinone > 0) AS milrinone
    FROM work.csa_vaso_tte_phase1a_vasoactive_intervals va
    WHERE va.stay_id = g.stay_id
      AND va.starttime <= g.hour_start
      AND coalesce(va.endtime, va.starttime) > g.hour_start
) va ON true;

CREATE INDEX csa_vaso_tte_phase1a_hourly_treatment_stay_hour_idx
    ON work.csa_vaso_tte_phase1a_hourly_treatment(stay_id, hour_after_t0);

CREATE TABLE work.csa_vaso_tte_phase1a_hourly_hemodynamics AS
SELECT
    g.stay_id,
    g.hour_after_t0,
    count(v.*)::int AS map_n_prev1h,
    min(v.map_value)::numeric AS map_min_prev1h,
    avg(v.map_value)::numeric AS map_mean_prev1h,
    avg(v.heart_rate)::numeric AS heart_rate_mean_prev1h,
    max(CASE WHEN v.map_value < 65 THEN 1 ELSE 0 END)::int AS map_lt65_prev1h,
    max(CASE WHEN v.map_value < 60 THEN 1 ELSE 0 END)::int AS map_lt60_prev1h
FROM work.csa_vaso_tte_phase1a_hour_grid g
LEFT JOIN work.csa_vaso_tte_phase1a_vitals_window v
  ON v.stay_id = g.stay_id
 AND v.charttime > g.hour_start - interval '1 hour'
 AND v.charttime <= g.hour_start
GROUP BY g.stay_id, g.hour_after_t0;

CREATE INDEX csa_vaso_tte_phase1a_hourly_hemodynamics_stay_hour_idx
    ON work.csa_vaso_tte_phase1a_hourly_hemodynamics(stay_id, hour_after_t0);

CREATE TABLE work.csa_vaso_tte_phase1a_hourly_kidney AS
SELECT
    g.stay_id,
    g.hour_after_t0,
    scr.last_scr_prev,
    scr.last_scr_time_prev,
    CASE WHEN scr.last_scr_time_prev IS NOT NULL THEN extract(epoch FROM (g.hour_start - scr.last_scr_time_prev)) / 3600.0 END AS hours_since_last_scr,
    scrm.scr_measured_current_hour,
    scrm.scr_max_current_hour,
    lac.last_lactate_prev,
    lac.last_lactate_time_prev,
    CASE WHEN lac.last_lactate_time_prev IS NOT NULL THEN extract(epoch FROM (g.hour_start - lac.last_lactate_time_prev)) / 3600.0 END AS hours_since_last_lactate,
    coalesce(u.urine_output_current_hour_ml, 0)::numeric AS urine_output_current_hour_ml,
    CASE WHEN u.urine_output_current_hour_ml IS NOT NULL THEN 1 ELSE 0 END AS urine_measured_current_hour
FROM work.csa_vaso_tte_phase1a_hour_grid g
LEFT JOIN LATERAL (
    SELECT
        s.scr AS last_scr_prev,
        s.charttime AS last_scr_time_prev
    FROM work.csa_vaso_tte_scr_sequence s
    WHERE s.stay_id = g.stay_id
      AND s.charttime <= g.hour_start
    ORDER BY s.charttime DESC
    LIMIT 1
) scr ON true
LEFT JOIN LATERAL (
    SELECT
        count(*)::int AS scr_measured_current_hour,
        max(l.valuenum)::numeric AS scr_max_current_hour
    FROM work.csa_vaso_tte_phase1a_labs_window l
    WHERE l.stay_id = g.stay_id
      AND l.variable = 'creatinine'
      AND l.charttime > g.hour_start
      AND l.charttime <= g.hour_end
) scrm ON true
LEFT JOIN LATERAL (
    SELECT
        l.valuenum AS last_lactate_prev,
        l.charttime AS last_lactate_time_prev
    FROM work.csa_vaso_tte_phase1a_labs_window l
    WHERE l.stay_id = g.stay_id
      AND l.variable = 'lactate'
      AND l.charttime <= g.hour_start
    ORDER BY l.charttime DESC
    LIMIT 1
) lac ON true
LEFT JOIN LATERAL (
    SELECT sum(urineoutput)::numeric AS urine_output_current_hour_ml
    FROM work.csa_vaso_tte_phase1a_urine_window u
    WHERE u.stay_id = g.stay_id
      AND u.charttime > g.hour_start
      AND u.charttime <= g.hour_end
) u ON true;

CREATE INDEX csa_vaso_tte_phase1a_hourly_kidney_stay_hour_idx
    ON work.csa_vaso_tte_phase1a_hourly_kidney(stay_id, hour_after_t0);

CREATE TABLE work.csa_vaso_tte_phase1a_hourly_cointerventions AS
SELECT
    g.stay_id,
    g.hour_after_t0,
    vent.ventilation_status,
    CASE WHEN vent.ventilation_status IN ('InvasiveVent', 'NonInvasiveVent', 'HFNC', 'Tracheostomy') THEN 1 ELSE 0 END AS respiratory_support_active,
    CASE WHEN vent.ventilation_status IN ('InvasiveVent', 'Tracheostomy') THEN 1 ELSE 0 END AS invasive_vent_active,
    tr.inotrope_active,
    ie.loop_diuretic_any,
    ie.loop_diuretic_amount_raw,
    ie.blood_product_any,
    ie.blood_product_amount_ml,
    ie.fluid_input_any,
    ie.fluid_input_amount_ml
FROM work.csa_vaso_tte_phase1a_hour_grid g
LEFT JOIN LATERAL (
    SELECT v.ventilation_status
    FROM work.csa_vaso_tte_phase1a_ventilation_intervals v
    WHERE v.stay_id = g.stay_id
      AND v.starttime <= g.hour_start
      AND coalesce(v.endtime, v.starttime) > g.hour_start
    ORDER BY CASE v.ventilation_status
        WHEN 'InvasiveVent' THEN 1
        WHEN 'Tracheostomy' THEN 2
        WHEN 'NonInvasiveVent' THEN 3
        WHEN 'HFNC' THEN 4
        WHEN 'SupplementalOxygen' THEN 5
        ELSE 6 END
    LIMIT 1
) vent ON true
LEFT JOIN work.csa_vaso_tte_phase1a_hourly_treatment tr
  ON tr.stay_id = g.stay_id
 AND tr.hour_after_t0 = g.hour_after_t0
LEFT JOIN work.csa_vaso_tte_phase1a_inputevents_hourly ie
  ON ie.stay_id = g.stay_id
 AND ie.hour_after_t0 = g.hour_after_t0;

CREATE INDEX csa_vaso_tte_phase1a_hourly_cointerventions_stay_hour_idx
    ON work.csa_vaso_tte_phase1a_hourly_cointerventions(stay_id, hour_after_t0);

CREATE TABLE work.csa_vaso_tte_phase1a_hourly_intercurrent AS
SELECT
    g.stay_id,
    g.hour_after_t0,
    least(
        coalesce(o.first_stage2plus_time_t0_to_7d, 'infinity'::timestamp),
        coalesce(o.first_rrt_after_t0_to_7d, 'infinity'::timestamp)
    ) AS first_renal_progression_time,
    CASE
        WHEN least(coalesce(o.first_stage2plus_time_t0_to_7d, 'infinity'::timestamp), coalesce(o.first_rrt_after_t0_to_7d, 'infinity'::timestamp)) > g.hour_start
         AND least(coalesce(o.first_stage2plus_time_t0_to_7d, 'infinity'::timestamp), coalesce(o.first_rrt_after_t0_to_7d, 'infinity'::timestamp)) <= g.hour_end
        THEN 1 ELSE 0 END AS renal_progression_current_hour,
    CASE
        WHEN least(coalesce(o.first_stage2plus_time_t0_to_7d, 'infinity'::timestamp), coalesce(o.first_rrt_after_t0_to_7d, 'infinity'::timestamp)) <= g.hour_start
        THEN 1 ELSE 0 END AS renal_progression_before_hour,
    CASE WHEN g.index_icu_outtime > g.hour_start AND g.index_icu_outtime <= g.hour_end THEN 1 ELSE 0 END AS icu_discharge_current_hour,
    CASE WHEN g.index_icu_outtime <= g.hour_start THEN 1 ELSE 0 END AS icu_discharge_before_hour,
    CASE
        WHEN g.hospital_dischtime > g.hour_start
         AND g.hospital_dischtime <= g.hour_end
         AND (g.admission_deathtime IS NULL OR g.admission_deathtime > g.hospital_dischtime)
        THEN 1 ELSE 0 END AS alive_hospital_discharge_current_hour,
    CASE
        WHEN g.hospital_dischtime <= g.hour_start
         AND (g.admission_deathtime IS NULL OR g.admission_deathtime > g.hospital_dischtime)
        THEN 1 ELSE 0 END AS alive_hospital_discharge_before_hour,
    CASE WHEN g.admission_deathtime > g.hour_start AND g.admission_deathtime <= g.hour_end THEN 1 ELSE 0 END AS death_current_hour,
    CASE WHEN g.admission_deathtime <= g.hour_start THEN 1 ELSE 0 END AS death_before_hour
FROM work.csa_vaso_tte_phase1a_hour_grid g
JOIN work.csa_vaso_tte_outcomes o USING (stay_id);

CREATE INDEX csa_vaso_tte_phase1a_hourly_intercurrent_stay_hour_idx
    ON work.csa_vaso_tte_phase1a_hourly_intercurrent(stay_id, hour_after_t0);

CREATE TABLE work.csa_vaso_tte_phase1a_hourly_panel AS
SELECT
    g.subject_id,
    g.hadm_id,
    g.stay_id,
    g.aki_onset_time,
    g.t0_time,
    g.t0_hours_after_aki,
    g.hour_after_t0,
    g.hour_start,
    g.hour_end,
    g.observed_strategy_proxy_6h,
    g.neq_dose_t0,
    g.neq_dose_plus6,
    g.map_n_pre3h,
    g.map_min_pre3h,
    g.map_mean_pre3h,
    g.map_span_minutes_pre3h,
    tx.neq_dose_hour,
    tx.pressor_active,
    tx.off_pressor_support,
    tx.dose_ratio_from_t0,
    tx.dose_le50_t0,
    tx.dose_ge75_t0,
    tx.dose_ge125_t0,
    tx.dose_ge150_t0,
    tx.dose_ge200_t0,
    tx.dose_gt020,
    tx.norepinephrine,
    tx.epinephrine,
    tx.phenylephrine,
    tx.vasopressin,
    tx.dopamine,
    tx.dobutamine,
    tx.milrinone,
    h.map_n_prev1h,
    h.map_min_prev1h,
    h.map_mean_prev1h,
    h.heart_rate_mean_prev1h,
    h.map_lt65_prev1h,
    h.map_lt60_prev1h,
    k.last_scr_prev,
    k.last_scr_time_prev,
    k.hours_since_last_scr,
    k.scr_measured_current_hour,
    k.scr_max_current_hour,
    k.last_lactate_prev,
    k.last_lactate_time_prev,
    k.hours_since_last_lactate,
    k.urine_output_current_hour_ml,
    k.urine_measured_current_hour,
    c.ventilation_status,
    c.respiratory_support_active,
    c.invasive_vent_active,
    tx.inotrope_active,
    c.loop_diuretic_any,
    c.loop_diuretic_amount_raw,
    c.blood_product_any,
    c.blood_product_amount_ml,
    c.fluid_input_any,
    c.fluid_input_amount_ml,
    i.first_renal_progression_time,
    i.renal_progression_current_hour,
    i.renal_progression_before_hour,
    i.icu_discharge_current_hour,
    i.icu_discharge_before_hour,
    i.alive_hospital_discharge_current_hour,
    i.alive_hospital_discharge_before_hour,
    i.death_current_hour,
    i.death_before_hour,
    g.primary_renal_progression_7d,
    g.rrt_t0_to_7d,
    g.death_t0_to_7d
FROM work.csa_vaso_tte_phase1a_hour_grid g
JOIN work.csa_vaso_tte_phase1a_hourly_treatment tx USING (stay_id, hour_after_t0)
JOIN work.csa_vaso_tte_phase1a_hourly_hemodynamics h USING (stay_id, hour_after_t0)
JOIN work.csa_vaso_tte_phase1a_hourly_kidney k USING (stay_id, hour_after_t0)
JOIN work.csa_vaso_tte_phase1a_hourly_cointerventions c USING (stay_id, hour_after_t0)
JOIN work.csa_vaso_tte_phase1a_hourly_intercurrent i USING (stay_id, hour_after_t0);

CREATE INDEX csa_vaso_tte_phase1a_hourly_panel_stay_hour_idx
    ON work.csa_vaso_tte_phase1a_hourly_panel(stay_id, hour_after_t0);

CREATE TABLE work.csa_vaso_tte_phase1a_patient_strategy_features AS
WITH panel AS (
    SELECT *
    FROM work.csa_vaso_tte_phase1a_hourly_panel
), first_off AS (
    SELECT
        stay_id,
        min(hour_after_t0) FILTER (WHERE hour_after_t0 BETWEEN 0 AND 6 AND off_pressor_support = 1) AS first_off_hour_0_6,
        min(hour_after_t0) FILTER (WHERE hour_after_t0 BETWEEN 0 AND 24 AND off_pressor_support = 1) AS first_off_hour_0_24
    FROM panel
    GROUP BY stay_id
), restart AS (
    SELECT
        p.stay_id,
        min(p.hour_after_t0) AS first_restart_hour_after_first_off_0_24
    FROM panel p
    JOIN first_off f ON p.stay_id = f.stay_id
    WHERE f.first_off_hour_0_24 IS NOT NULL
      AND p.hour_after_t0 > f.first_off_hour_0_24
      AND p.hour_after_t0 <= 24
      AND p.pressor_active = 1
    GROUP BY p.stay_id
), off_seq AS (
    SELECT
        p.stay_id,
        p.hour_after_t0,
        p.off_pressor_support,
        lead(p.off_pressor_support, 1) OVER (PARTITION BY p.stay_id ORDER BY p.hour_after_t0) AS off_next1,
        lead(p.off_pressor_support, 2) OVER (PARTITION BY p.stay_id ORDER BY p.hour_after_t0) AS off_next2,
        lead(p.off_pressor_support, 3) OVER (PARTITION BY p.stay_id ORDER BY p.hour_after_t0) AS off_next3
    FROM panel p
), off_runs AS (
    SELECT
        stay_id,
        max(CASE
            WHEN hour_after_t0 <= 5
             AND off_pressor_support = 1
             AND off_next1 = 1
            THEN 1 ELSE 0 END) AS sustained_off_ge2h_by6,
        max(CASE
            WHEN hour_after_t0 <= 9
             AND off_pressor_support = 1
             AND off_next1 = 1
             AND off_next2 = 1
             AND off_next3 = 1
            THEN 1 ELSE 0 END) AS sustained_off_ge4h_by12
    FROM off_seq
    GROUP BY stay_id
), agg AS (
    SELECT
        p.stay_id,
        max(p.neq_dose_hour) FILTER (WHERE p.hour_after_t0 = 6) AS neq_dose_hour6,
        max(p.dose_ratio_from_t0) FILTER (WHERE p.hour_after_t0 = 6) AS dose_ratio_hour6,
        max(coalesce(p.dose_ratio_from_t0, 0)) FILTER (WHERE p.hour_after_t0 BETWEEN 0 AND 6) AS max_dose_ratio_0_6,
        min(coalesce(p.dose_ratio_from_t0, 0)) FILTER (WHERE p.hour_after_t0 BETWEEN 0 AND 6) AS min_dose_ratio_0_6,
        max(p.dose_ge125_t0) FILTER (WHERE p.hour_after_t0 BETWEEN 1 AND 6) AS any_ratio_ge125_0_6,
        max(p.dose_ge150_t0) FILTER (WHERE p.hour_after_t0 BETWEEN 1 AND 6) AS any_ratio_ge150_0_6,
        max(p.dose_ge200_t0) FILTER (WHERE p.hour_after_t0 BETWEEN 1 AND 6) AS any_ratio_ge200_0_6,
        max(p.dose_gt020) FILTER (WHERE p.hour_after_t0 BETWEEN 1 AND 6) AS any_neq_gt020_0_6,
        max(CASE WHEN p.hour_after_t0 BETWEEN 1 AND 6 AND p.dose_ge125_t0 = 1 AND p.map_min_prev1h < 65 THEN 1 ELSE 0 END) AS escalation_with_map_lt65_prev1h_0_6,
        max(CASE WHEN p.hour_after_t0 BETWEEN 1 AND 6 AND p.dose_ge125_t0 = 1 AND p.map_min_prev1h < 60 THEN 1 ELSE 0 END) AS escalation_with_map_lt60_prev1h_0_6,
        max(p.loop_diuretic_any) FILTER (WHERE p.hour_after_t0 BETWEEN 0 AND 6) AS loop_diuretic_any_0_6,
        max(p.inotrope_active) FILTER (WHERE p.hour_after_t0 BETWEEN 0 AND 6) AS inotrope_active_any_0_6,
        max(p.invasive_vent_active) FILTER (WHERE p.hour_after_t0 BETWEEN 0 AND 6) AS invasive_vent_any_0_6,
        sum(p.fluid_input_amount_ml) FILTER (WHERE p.hour_after_t0 BETWEEN 0 AND 6) AS fluid_input_ml_0_6,
        sum(p.blood_product_amount_ml) FILTER (WHERE p.hour_after_t0 BETWEEN 0 AND 6) AS blood_product_ml_0_6
    FROM panel p
    GROUP BY p.stay_id
)
SELECT
    o.subject_id,
    o.hadm_id,
    o.stay_id,
    o.t0_time,
    o.observed_strategy_proxy_6h,
    o.neq_dose_t0,
    o.neq_dose_plus6,
    o.neq_dose_plus6 / nullif(o.neq_dose_t0, 0) AS dose_ratio_plus6,
    CASE WHEN o.neq_dose_plus6 IS NOT NULL AND o.neq_dose_plus6 / nullif(o.neq_dose_t0, 0) >= 1.25 THEN 1 ELSE 0 END AS plus6_ratio_ge125,
    CASE WHEN o.neq_dose_plus6 IS NOT NULL AND o.neq_dose_plus6 / nullif(o.neq_dose_t0, 0) >= 1.50 THEN 1 ELSE 0 END AS plus6_ratio_ge150,
    CASE WHEN o.neq_dose_plus6 IS NOT NULL AND o.neq_dose_plus6 / nullif(o.neq_dose_t0, 0) >= 2.00 THEN 1 ELSE 0 END AS plus6_ratio_ge200,
    CASE WHEN o.neq_dose_plus6 IS NOT NULL AND o.neq_dose_plus6 > 0.20 THEN 1 ELSE 0 END AS plus6_neq_gt020,
    tr.neq_dose_tminus6,
    tr.neq_dose_tminus3,
    tr.neq_dose_tminus1,
    tr.pressor_trajectory_tminus3_to_t0,
    CASE WHEN tr.pressor_trajectory_tminus3_to_t0 = 'newly_initiated_or_restarted_last3h' THEN 0 ELSE 1 END AS established_support_ge3h,
    CASE WHEN tr.pressor_trajectory_tminus3_to_t0 IN ('stable', 'decreasing') THEN 1 ELSE 0 END AS stable_or_decreasing_support_pre_t0,
    agg.neq_dose_hour6,
    agg.dose_ratio_hour6,
    agg.max_dose_ratio_0_6,
    agg.min_dose_ratio_0_6,
    coalesce(agg.any_ratio_ge125_0_6, 0) AS any_ratio_ge125_0_6,
    coalesce(agg.any_ratio_ge150_0_6, 0) AS any_ratio_ge150_0_6,
    coalesce(agg.any_ratio_ge200_0_6, 0) AS any_ratio_ge200_0_6,
    coalesce(agg.any_neq_gt020_0_6, 0) AS any_neq_gt020_0_6,
    coalesce(agg.escalation_with_map_lt65_prev1h_0_6, 0) AS escalation_with_map_lt65_prev1h_0_6,
    coalesce(agg.escalation_with_map_lt60_prev1h_0_6, 0) AS escalation_with_map_lt60_prev1h_0_6,
    f.first_off_hour_0_6,
    f.first_off_hour_0_24,
    r.first_restart_hour_after_first_off_0_24,
    CASE WHEN r.first_restart_hour_after_first_off_0_24 IS NOT NULL AND r.first_restart_hour_after_first_off_0_24 <= coalesce(f.first_off_hour_0_24, 999) + 2 THEN 1 ELSE 0 END AS restart_within2h_after_first_off,
    coalesce(oruns.sustained_off_ge2h_by6, 0) AS sustained_off_ge2h_by6,
    coalesce(oruns.sustained_off_ge4h_by12, 0) AS sustained_off_ge4h_by12,
    coalesce(agg.loop_diuretic_any_0_6, 0) AS loop_diuretic_any_0_6,
    coalesce(agg.inotrope_active_any_0_6, 0) AS inotrope_active_any_0_6,
    coalesce(agg.invasive_vent_any_0_6, 0) AS invasive_vent_any_0_6,
    coalesce(agg.fluid_input_ml_0_6, 0) AS fluid_input_ml_0_6,
    coalesce(agg.blood_product_ml_0_6, 0) AS blood_product_ml_0_6,
    CASE
        WHEN o.observed_strategy_proxy_6h = 'observed_deesc50_or_stop_by_6h'
         AND coalesce(agg.any_ratio_ge125_0_6, 0) = 1
        THEN 'deesc_proxy_with_prior_escalation_ge125'
        WHEN o.observed_strategy_proxy_6h = 'observed_deesc50_or_stop_by_6h'
         AND r.first_restart_hour_after_first_off_0_24 IS NOT NULL
         AND r.first_restart_hour_after_first_off_0_24 <= 12
        THEN 'deesc_proxy_with_restart_by12h'
        WHEN o.observed_strategy_proxy_6h = 'observed_deesc50_or_stop_by_6h'
        THEN 'deesc_proxy_clean_no_ge125'
        WHEN o.observed_strategy_proxy_6h = 'observed_continued_ge75_by_6h'
         AND coalesce(agg.any_ratio_ge200_0_6, 0) = 1
        THEN 'continued_with_escalation_ge200'
        WHEN o.observed_strategy_proxy_6h = 'observed_continued_ge75_by_6h'
         AND coalesce(agg.any_ratio_ge150_0_6, 0) = 1
        THEN 'continued_with_escalation_ge150'
        WHEN o.observed_strategy_proxy_6h = 'observed_continued_ge75_by_6h'
         AND coalesce(agg.any_ratio_ge125_0_6, 0) = 1
        THEN 'continued_with_escalation_ge125'
        WHEN o.observed_strategy_proxy_6h = 'observed_continued_ge75_by_6h'
        THEN 'continued_maintenance_no_ge125'
        ELSE 'intermediate_or_unclassified'
    END AS observed_path_class,
    CASE
        WHEN o.observed_strategy_proxy_6h = 'observed_deesc50_or_stop_by_6h'
         AND coalesce(agg.any_ratio_ge125_0_6, 0) = 0
         AND (r.first_restart_hour_after_first_off_0_24 IS NULL OR r.first_restart_hour_after_first_off_0_24 > 12)
        THEN 1 ELSE 0 END AS candidate_clean_deesc_path,
    CASE
        WHEN o.observed_strategy_proxy_6h = 'observed_continued_ge75_by_6h'
         AND coalesce(agg.any_ratio_ge125_0_6, 0) = 0
         AND o.neq_dose_plus6 IS NOT NULL
         AND o.neq_dose_plus6 / nullif(o.neq_dose_t0, 0) <= 1.25
        THEN 1 ELSE 0 END AS candidate_clean_maintenance_path,
    CASE
        WHEN coalesce(agg.any_ratio_ge125_0_6, 0) = 1
         AND coalesce(agg.escalation_with_map_lt65_prev1h_0_6, 0) = 1
        THEN 1 ELSE 0 END AS candidate_rescue_escalation_map_related,
    o.primary_renal_progression_7d,
    o.rrt_t0_to_7d,
    o.death_t0_to_7d
FROM work.csa_vaso_tte_outcomes o
JOIN work.csa_vaso_tte_pressor_trajectory_patient_audit tr USING (stay_id)
JOIN agg USING (stay_id)
JOIN first_off f USING (stay_id)
LEFT JOIN restart r USING (stay_id)
LEFT JOIN off_runs oruns USING (stay_id);

CREATE INDEX csa_vaso_tte_phase1a_patient_strategy_features_stay_idx
    ON work.csa_vaso_tte_phase1a_patient_strategy_features(stay_id);

CREATE TABLE work.csa_vaso_tte_phase1a_hourly_panel_coverage_audit AS
SELECT
    hour_after_t0,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE neq_dose_hour IS NOT NULL)::bigint AS active_pressor_n,
    count(*) FILTER (WHERE map_n_prev1h > 0)::bigint AS map_prev1h_available_n,
    count(*) FILTER (WHERE last_scr_prev IS NOT NULL)::bigint AS scr_prev_available_n,
    count(*) FILTER (WHERE scr_measured_current_hour > 0)::bigint AS scr_current_hour_measured_n,
    count(*) FILTER (WHERE urine_measured_current_hour = 1)::bigint AS urine_current_hour_measured_n,
    count(*) FILTER (WHERE last_lactate_prev IS NOT NULL)::bigint AS lactate_prev_available_n,
    count(*) FILTER (WHERE inotrope_active = 1)::bigint AS inotrope_active_n,
    count(*) FILTER (WHERE respiratory_support_active = 1)::bigint AS respiratory_support_active_n,
    count(*) FILTER (WHERE renal_progression_before_hour = 1 OR renal_progression_current_hour = 1)::bigint AS renal_progression_by_hour_n,
    count(*) FILTER (WHERE alive_hospital_discharge_before_hour = 1 OR alive_hospital_discharge_current_hour = 1)::bigint AS alive_hospital_discharge_by_hour_n
FROM work.csa_vaso_tte_phase1a_hourly_panel
GROUP BY hour_after_t0
ORDER BY hour_after_t0;

CREATE TABLE work.csa_vaso_tte_phase1a_strategy_path_audit AS
SELECT
    observed_path_class,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE established_support_ge3h = 1)::bigint AS established_support_ge3h_n,
    count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint AS renal_progression_7d_n,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint AS new_rrt_7d_n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4) AS median_neq_dose_t0,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY dose_ratio_plus6)::numeric(12,4) AS median_dose_ratio_plus6
FROM work.csa_vaso_tte_phase1a_patient_strategy_features
GROUP BY observed_path_class
ORDER BY observed_path_class;

CREATE TABLE work.csa_vaso_tte_phase1a_eligibility_sensitivity_audit AS
WITH f AS (
    SELECT
        psf.*,
        CASE WHEN t.map_span_minutes_pre3h >= 120 THEN 1 ELSE 0 END AS map_span_ge120
    FROM work.csa_vaso_tte_phase1a_patient_strategy_features psf
    JOIN (
        SELECT DISTINCT stay_id, map_span_minutes_pre3h
        FROM work.csa_vaso_tte_phase1a_hour_grid
    ) t USING (stay_id)
), rows AS (
    SELECT 'broad_primary_12h' AS cohort_rule, * FROM f WHERE true
    UNION ALL SELECT 'established_support_ge3h', * FROM f WHERE established_support_ge3h = 1
    UNION ALL SELECT 'stable_or_decreasing_pre_t0', * FROM f WHERE stable_or_decreasing_support_pre_t0 = 1
    UNION ALL SELECT 'map_span_ge120', * FROM f WHERE map_span_ge120 = 1
    UNION ALL SELECT 'established_support_ge3h_and_map_span_ge120', * FROM f WHERE established_support_ge3h = 1 AND map_span_ge120 = 1
)
SELECT
    cohort_rule,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE observed_strategy_proxy_6h = 'observed_deesc50_or_stop_by_6h')::bigint AS deesc_proxy_n,
    count(*) FILTER (WHERE observed_strategy_proxy_6h = 'observed_continued_ge75_by_6h')::bigint AS continued_proxy_n,
    count(*) FILTER (WHERE observed_strategy_proxy_6h = 'observed_intermediate')::bigint AS intermediate_proxy_n,
    count(*) FILTER (WHERE candidate_clean_deesc_path = 1)::bigint AS candidate_clean_deesc_n,
    count(*) FILTER (WHERE candidate_clean_maintenance_path = 1)::bigint AS candidate_clean_maintenance_n,
    count(*) FILTER (WHERE candidate_rescue_escalation_map_related = 1)::bigint AS rescue_escalation_map_related_n,
    count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint AS renal_progression_7d_n,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint AS new_rrt_7d_n
FROM rows
GROUP BY cohort_rule
ORDER BY CASE cohort_rule
    WHEN 'broad_primary_12h' THEN 1
    WHEN 'established_support_ge3h' THEN 2
    WHEN 'stable_or_decreasing_pre_t0' THEN 3
    WHEN 'map_span_ge120' THEN 4
    ELSE 5 END;

CREATE TABLE work.csa_vaso_tte_phase1a_dynamic_strategy_candidate_audit AS
SELECT
    CASE WHEN established_support_ge3h = 1 THEN 'established_support_ge3h' ELSE 'recent_new_or_restart_last3h' END AS support_history,
    CASE
        WHEN candidate_clean_deesc_path = 1 THEN 'candidate_clean_deesc'
        WHEN candidate_clean_maintenance_path = 1 THEN 'candidate_clean_maintenance'
        WHEN candidate_rescue_escalation_map_related = 1 THEN 'rescue_escalation_map_related'
        WHEN any_ratio_ge125_0_6 = 1 THEN 'escalation_not_map_related_by_prev1h'
        ELSE 'intermediate_or_unclassified'
    END AS dynamic_path_candidate,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint AS renal_progression_7d_n,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint AS new_rrt_7d_n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4) AS median_neq_dose_t0
FROM work.csa_vaso_tte_phase1a_patient_strategy_features
GROUP BY support_history, dynamic_path_candidate
ORDER BY support_history, dynamic_path_candidate;

CREATE TABLE work.csa_vaso_tte_phase1a_source_lock_ledger AS
SELECT *
FROM (VALUES
    ('phase', 'Phase 1A hourly longitudinal treatment panel; no CCW/IPCW effect estimation', 'analysis design', 'locked_phase1a', 'Builds on v3.1 pre-CCW gate tables.'),
    ('time_grid', '0-24 hours after T0, one row per patient-hour at exact T0 + integer hour marks', 'work.csa_vaso_tte_phase1a_hour_grid', 'locked_phase1a', 'Assignment/grace-period engineering focuses on 0-6h; 0-24h captures restart/off-support durability.'),
    ('treatment', 'NE-equivalent active at hour_start plus individual vasoactive agents', 'mimiciv_derived.norepinephrine_equivalent_dose and vasoactive_agent', 'audit_ready', 'Hourly mark dose is a strategy-engineering proxy, not final adherence logic.'),
    ('hemodynamics', 'MAP and HR from the previous 1h window ending at hour_start', 'mimiciv_derived.vitalsign', 'time_order_guarded', 'Previous-hour window avoids same-interval leakage for future IPCW design.'),
    ('kidney', 'Last prior SCr/lactate, current-hour SCr measurement flag, current-hour urine output', 'v3.1 labs + mimiciv_derived.urine_output', 'audit_ready', 'SCr surveillance and lactate missingness remain explicit audit variables.'),
    ('cointerventions', 'Inotropes, ventilation, loop diuretics, fluids, blood-product proxies', 'derived vasoactive/ventilation + ICU inputevents/d_items', 'proxy_audit_only', 'Fluid/transfusion/diuretic quantities are proxies and need source-locking before IPCW.'),
    ('strategy_engineering', 'Clean de-escalation, clean maintenance, and rescue escalation candidate path classes', 'hourly panel derived features', 'not_final_strategy', 'These are feasibility classes for protocol engineering, not final trial arms.'),
    ('outcome', 'v3.1 in-hospital kidney progression/RRT/death outcomes carried into patient-level features', 'work.csa_vaso_tte_outcomes', 'unchanged_from_v3_1', 'No outcome modeling is performed in Phase 1A.')
) AS v(domain, definition, source, status, note);

CREATE TABLE work.csa_vaso_tte_phase1a_version_passport AS
SELECT *
FROM (VALUES
    ('analysis_sql', 'sql/57_csa_vaso_tte_phase1a_hourly_panel.sql'),
    ('phase1a_runner', 'scripts/run_csa_vaso_tte_phase1a_hourly_panel.sh'),
    ('prerequisite', 'v3.1 pre-CCW gate work tables in schema work'),
    ('icu_schema', :'icu_schema'),
    ('derived_schema', :'derived_schema'),
    ('panel_hours', '0-24 after T0 inclusive'),
    ('formal_ccw_ipcw_status', 'HOLD - not run in Phase 1A'),
    ('phase1a_status', 'hourly panel and dynamic strategy engineering audit')
) AS v(field, value);

SELECT 'CSA vaso TTE Phase 1A hourly panel complete' AS status;

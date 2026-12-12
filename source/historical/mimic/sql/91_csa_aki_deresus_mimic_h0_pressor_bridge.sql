\set ON_ERROR_STOP on

\echo 'CSA-AKI de-resuscitation MIMIC-H0: harmonized pressor-only bridge clone-censor engine.'

DO $$
BEGIN
    IF current_database() <> 'mimiciv31' THEN
        RAISE EXCEPTION 'MIMIC-H0 clone-censor must run on mimiciv31, not %.', current_database();
    END IF;
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_aki_deresus_p05r3_trial_strategy_classification'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_aki_deresus_p05r3_trial_strategy_classification. Run Phase0.5-r3 first.';
    END IF;
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_aki_deresus_p05r3_trial_inputevents'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_aki_deresus_p05r3_trial_inputevents. Run Phase0.5-r3 first.';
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

DROP TABLE IF EXISTS work.csa_aki_deresus_h0_version_passport;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_source_lock_ledger;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_common_rescue_mapping;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_estimand_lock;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_staged_strategy_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_crossing_time_delta_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_blood_product_overlap_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_selected_fluid_overlap_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_death_discharge_event_censor_timing_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_intercurrent_event_ordering_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_strategy_adherence_counts;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_assignment_panel_row_type_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_staged_strategy_support_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_artificial_censor_flow;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_clone_count_conservation;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_clone_level_dataset_summary;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_assignment_panel;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_clone_level_dataset;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_b_maintenance_deviation;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_a_staged_targets;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_major_rescue_events;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_blood_product_crossing;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing;
DROP TABLE IF EXISTS work.csa_aki_deresus_h0_unrescued_escalation;

CREATE TABLE work.csa_aki_deresus_h0_unrescued_escalation AS
WITH all_major_escalation_segments AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        e.decision_time,
        e.decision_neq_dose,
        greatest(ne.starttime, e.decision_time) AS candidate_escalation_time,
        ne.neq_dose
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    JOIN work.csa_aki_deresus_p05r3_neq_intervals ne
      ON ne.stay_id = e.stay_id
     AND ne.starttime < e.decision_time + interval '6 hours'
     AND ne.endtime > e.decision_time
     AND ne.neq_dose >= e.decision_neq_dose * 1.25
     AND ne.neq_dose - e.decision_neq_dose >= 0.02
), rescue_map AS (
    SELECT
        s.*,
        rm.pre_escalation_map_n,
        rm.pre_escalation_map_min,
        rm.pre_escalation_map_mean,
        rm.pre_escalation_map_lt60_count,
        CASE
            WHEN rm.pre_escalation_map_mean < 65 OR coalesce(rm.pre_escalation_map_lt60_count, 0) > 0
            THEN 1 ELSE 0
        END AS pre_escalation_rescue_trigger
    FROM all_major_escalation_segments s
    LEFT JOIN LATERAL (
        SELECT
            count(*)::int AS pre_escalation_map_n,
            min(coalesce(v.mbp, v.mbp_ni))::numeric AS pre_escalation_map_min,
            avg(coalesce(v.mbp, v.mbp_ni))::numeric AS pre_escalation_map_mean,
            count(*) FILTER (WHERE coalesce(v.mbp, v.mbp_ni) < 60)::int AS pre_escalation_map_lt60_count
        FROM :"derived_schema".vitalsign v
        WHERE v.stay_id = s.stay_id
          AND v.charttime > s.candidate_escalation_time - interval '1 hour'
          AND v.charttime < s.candidate_escalation_time
          AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200
    ) rm ON true
), unrescued AS (
    SELECT *
    FROM rescue_map
    WHERE coalesce(pre_escalation_rescue_trigger, 0) = 0
)
SELECT
    e.trial_row_id,
    e.trial_id,
    e.stay_id,
    min(u.candidate_escalation_time) AS first_unrescued_prohibited_escalation_time,
    count(u.*)::int AS unrescued_prohibited_escalation_intervals,
    count(r.*)::int AS all_major_escalation_intervals
FROM work.csa_aki_deresus_p05r3_eligible_trials e
LEFT JOIN rescue_map r USING (trial_row_id, trial_id, stay_id)
LEFT JOIN unrescued u USING (trial_row_id, trial_id, stay_id, candidate_escalation_time)
GROUP BY e.trial_row_id, e.trial_id, e.stay_id;

CREATE INDEX csa_aki_deresus_h0_unrescued_escalation_idx
    ON work.csa_aki_deresus_h0_unrescued_escalation(trial_row_id, stay_id);

CREATE TABLE work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing AS
WITH rows AS (
    SELECT
        trial_row_id,
        trial_id,
        stay_id,
        clipped_start,
        clipped_end,
        relevant_inputevent_id,
        nonrescue_primary_selected_fluid_ml AS nonrescue_fluid_ml,
        extract(epoch FROM (clipped_end - clipped_start))::numeric AS overlap_seconds,
        nonrescue_primary_selected_fluid_ml
            / nullif(extract(epoch FROM (clipped_end - clipped_start))::numeric, 0)
            AS nonrescue_fluid_rate_ml_per_second
    FROM work.csa_aki_deresus_p05r3_trial_inputevents
    WHERE primary_selected_resuscitation_fluid = 1
      AND nonrescue_primary_selected_fluid_ml > 0
), serial_cumulative AS (
    SELECT
        *,
        coalesce(sum(nonrescue_fluid_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY clipped_start, relevant_inputevent_id
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ), 0)::numeric AS prior_cumulative_nonrescue_fluid_ml,
        sum(nonrescue_fluid_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY clipped_start, relevant_inputevent_id
            ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
        ) AS cumulative_nonrescue_fluid_ml
    FROM rows
), serial_crossing AS (
    SELECT
        *,
        CASE
            WHEN prior_cumulative_nonrescue_fluid_ml <= 250
             AND cumulative_nonrescue_fluid_ml > 250
            THEN
                least(extract(epoch FROM (clipped_end - clipped_start))::numeric,
                      greatest(0::numeric,
                               (250 - prior_cumulative_nonrescue_fluid_ml)
                               * extract(epoch FROM (clipped_end - clipped_start))::numeric
                               / nullif(nonrescue_fluid_ml, 0)))
        END AS nonrescue_fluid_seconds_to_cap
    FROM serial_cumulative
), fluid_breakpoints AS (
    SELECT DISTINCT trial_row_id, trial_id, stay_id, clipped_start AS point_time
    FROM rows
    UNION
    SELECT DISTINCT trial_row_id, trial_id, stay_id, clipped_end AS point_time
    FROM rows
), fluid_segments AS (
    SELECT
        trial_row_id,
        trial_id,
        stay_id,
        point_time AS segment_start,
        lead(point_time) OVER (
            PARTITION BY trial_row_id
            ORDER BY point_time
        ) AS segment_end
    FROM fluid_breakpoints
), segment_rates AS (
    SELECT
        s.trial_row_id,
        s.trial_id,
        s.stay_id,
        s.segment_start,
        s.segment_end,
        extract(epoch FROM (s.segment_end - s.segment_start))::numeric AS segment_seconds,
        coalesce(sum(r.nonrescue_fluid_rate_ml_per_second), 0)::numeric AS nonrescue_fluid_rate_ml_per_second
    FROM fluid_segments s
    LEFT JOIN rows r
      ON r.trial_row_id = s.trial_row_id
     AND r.clipped_start < s.segment_end
     AND r.clipped_end > s.segment_start
    WHERE s.segment_end IS NOT NULL
      AND s.segment_end > s.segment_start
    GROUP BY s.trial_row_id, s.trial_id, s.stay_id, s.segment_start, s.segment_end
), segment_volumes AS (
    SELECT
        *,
        (nonrescue_fluid_rate_ml_per_second * segment_seconds)::numeric AS segment_nonrescue_fluid_ml
    FROM segment_rates
), concurrent_cumulative AS (
    SELECT
        *,
        coalesce(sum(segment_nonrescue_fluid_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY segment_start
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ), 0)::numeric AS prior_cumulative_nonrescue_fluid_ml,
        sum(segment_nonrescue_fluid_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY segment_start
            ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
        ) AS cumulative_nonrescue_fluid_ml
    FROM segment_volumes
), concurrent_crossing AS (
    SELECT
        *,
        CASE
            WHEN prior_cumulative_nonrescue_fluid_ml <= 250
             AND cumulative_nonrescue_fluid_ml > 250
             AND nonrescue_fluid_rate_ml_per_second > 0
            THEN
                least(segment_seconds,
                      greatest(0::numeric,
                               (250 - prior_cumulative_nonrescue_fluid_ml)
                               / nullif(nonrescue_fluid_rate_ml_per_second, 0)))
        END AS nonrescue_fluid_seconds_to_cap
    FROM concurrent_cumulative
), serial_summary AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        min(c.clipped_start + (c.nonrescue_fluid_seconds_to_cap::double precision * interval '1 second'))
            FILTER (WHERE c.nonrescue_fluid_seconds_to_cap IS NOT NULL)
            AS first_nonrescue_fluid_cap_crossing_time_serial
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    LEFT JOIN serial_crossing c USING (trial_row_id, trial_id, stay_id)
    GROUP BY e.trial_row_id, e.trial_id, e.stay_id
), concurrent_summary AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        min(c.segment_start + (c.nonrescue_fluid_seconds_to_cap::double precision * interval '1 second'))
            FILTER (WHERE c.nonrescue_fluid_seconds_to_cap IS NOT NULL)
            AS first_nonrescue_fluid_cap_crossing_time_concurrent
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    LEFT JOIN concurrent_crossing c USING (trial_row_id, trial_id, stay_id)
    GROUP BY e.trial_row_id, e.trial_id, e.stay_id
)
SELECT
    e.trial_row_id,
    e.trial_id,
    e.stay_id,
    coalesce(sum(r.nonrescue_fluid_ml), 0)::numeric AS nonrescue_primary_selected_fluid_ml_0_6,
    s.first_nonrescue_fluid_cap_crossing_time_serial AS first_nonrescue_fluid_cap_crossing_time_serial_raw,
    c.first_nonrescue_fluid_cap_crossing_time_concurrent AS first_nonrescue_fluid_cap_crossing_time_concurrent_raw,
    -- Strategy A allows <=250 mL. The total non-rescue selected fluid must exceed 250 mL before any crossing time is adopted.
    CASE
        WHEN coalesce(sum(r.nonrescue_fluid_ml), 0)::numeric > 250
        THEN s.first_nonrescue_fluid_cap_crossing_time_serial
    END AS first_nonrescue_fluid_cap_crossing_time_serial,
    CASE
        WHEN coalesce(sum(r.nonrescue_fluid_ml), 0)::numeric > 250
        THEN c.first_nonrescue_fluid_cap_crossing_time_concurrent
    END AS first_nonrescue_fluid_cap_crossing_time_concurrent,
    CASE
        WHEN coalesce(sum(r.nonrescue_fluid_ml), 0)::numeric > 250
        THEN c.first_nonrescue_fluid_cap_crossing_time_concurrent
    END AS first_nonrescue_fluid_cap_crossing_time
FROM work.csa_aki_deresus_p05r3_eligible_trials e
LEFT JOIN rows r USING (trial_row_id, trial_id, stay_id)
LEFT JOIN serial_summary s USING (trial_row_id, trial_id, stay_id)
LEFT JOIN concurrent_summary c USING (trial_row_id, trial_id, stay_id)
GROUP BY
    e.trial_row_id,
    e.trial_id,
    e.stay_id,
    s.first_nonrescue_fluid_cap_crossing_time_serial,
    c.first_nonrescue_fluid_cap_crossing_time_concurrent;

CREATE INDEX csa_aki_deresus_h0_nonrescue_fluid_cap_crossing_idx
    ON work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing(trial_row_id, stay_id);

CREATE TABLE work.csa_aki_deresus_h0_b_maintenance_deviation AS
WITH offsets AS (
    SELECT generate_series(1, 6) AS future_hour
), snapshots AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        o.future_hour,
        e.decision_time + (o.future_hour || ' hours')::interval AS snapshot_time,
        e.decision_neq_dose,
        dose.neq_dose_at_hour
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    CROSS JOIN offsets o
    LEFT JOIN LATERAL (
        SELECT max(ne.neq_dose)::numeric AS neq_dose_at_hour
        FROM work.csa_aki_deresus_p05r3_neq_intervals ne
        WHERE ne.stay_id = e.stay_id
          AND ne.starttime <= e.decision_time + (o.future_hour || ' hours')::interval
          AND ne.endtime > e.decision_time + (o.future_hour || ' hours')::interval
    ) dose ON true
), flagged AS (
    SELECT
        *,
        CASE
            WHEN coalesce(neq_dose_at_hour, 0) < decision_neq_dose * 0.75
            THEN 1 ELSE 0
        END AS below_maintenance_hour
    FROM snapshots
)
SELECT
    trial_row_id,
    trial_id,
    stay_id,
    min(snapshot_time) FILTER (WHERE below_maintenance_hour = 1) AS first_below_maintenance_time,
    count(*) FILTER (WHERE below_maintenance_hour = 1)::int AS below_maintenance_hour_n
FROM flagged
GROUP BY trial_row_id, trial_id, stay_id;

CREATE INDEX csa_aki_deresus_h0_b_maintenance_deviation_idx
    ON work.csa_aki_deresus_h0_b_maintenance_deviation(trial_row_id, stay_id);

CREATE TABLE work.csa_aki_deresus_h0_a_staged_targets AS
WITH offsets AS (
    SELECT *
    FROM (VALUES (3), (4), (5), (6)) AS h(future_hour)
), snapshots AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        o.future_hour,
        e.decision_time + (o.future_hour || ' hours')::interval AS snapshot_time,
        e.decision_neq_dose,
        dose.neq_dose_at_hour
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    CROSS JOIN offsets o
    LEFT JOIN LATERAL (
        SELECT max(ne.neq_dose)::numeric AS neq_dose_at_hour
        FROM work.csa_aki_deresus_p05r3_neq_intervals ne
        WHERE ne.stay_id = e.stay_id
          AND ne.starttime <= e.decision_time + (o.future_hour || ' hours')::interval
          AND ne.endtime > e.decision_time + (o.future_hour || ' hours')::interval
    ) dose ON true
)
SELECT
    e.trial_row_id,
    e.trial_id,
    e.stay_id,
    e.decision_time + interval '3 hours' AS h3_time,
    e.decision_time + interval '4 hours' AS h4_time,
    e.decision_time + interval '5 hours' AS h5_time,
    e.decision_time + interval '6 hours' AS h6_time,
    max(s.neq_dose_at_hour) FILTER (WHERE s.future_hour = 3) AS h3_neq_dose,
    max(s.neq_dose_at_hour / nullif(e.decision_neq_dose, 0)) FILTER (WHERE s.future_hour = 3) AS h3_dose_ratio,
    max(s.neq_dose_at_hour) FILTER (WHERE s.future_hour = 4) AS h4_neq_dose,
    max(s.neq_dose_at_hour / nullif(e.decision_neq_dose, 0)) FILTER (WHERE s.future_hour = 4) AS h4_dose_ratio,
    max(s.neq_dose_at_hour) FILTER (WHERE s.future_hour = 5) AS h5_neq_dose,
    max(s.neq_dose_at_hour / nullif(e.decision_neq_dose, 0)) FILTER (WHERE s.future_hour = 5) AS h5_dose_ratio,
    max(s.neq_dose_at_hour) FILTER (WHERE s.future_hour = 6) AS h6_neq_dose_recomputed,
    max(s.neq_dose_at_hour / nullif(e.decision_neq_dose, 0)) FILTER (WHERE s.future_hour = 6) AS h6_dose_ratio_recomputed,
    max(
        CASE
            WHEN s.future_hour = 3
             AND (s.neq_dose_at_hour IS NULL OR s.neq_dose_at_hour <= e.decision_neq_dose * 1.00)
            THEN 1 ELSE 0
        END
    )::int AS h3_off_or_le100,
    max(
        CASE
            WHEN s.future_hour = 4
             AND (s.neq_dose_at_hour IS NULL OR s.neq_dose_at_hour <= e.decision_neq_dose * 1.00)
            THEN 1 ELSE 0
        END
    )::int AS h4_off_or_le100,
    max(
        CASE
            WHEN s.future_hour = 5
             AND (s.neq_dose_at_hour IS NULL OR s.neq_dose_at_hour <= e.decision_neq_dose * 0.75)
            THEN 1 ELSE 0
        END
    )::int AS h5_off_or_le75,
    max(
        CASE
            WHEN s.future_hour = 6
             AND (s.neq_dose_at_hour IS NULL OR s.neq_dose_at_hour <= e.decision_neq_dose * 0.75)
            THEN 1 ELSE 0
        END
    )::int AS h6_off_or_le75_recomputed
FROM work.csa_aki_deresus_p05r3_eligible_trials e
LEFT JOIN snapshots s USING (trial_row_id, trial_id, stay_id)
GROUP BY e.trial_row_id, e.trial_id, e.stay_id, e.decision_time;

CREATE INDEX csa_aki_deresus_h0_a_staged_targets_idx
    ON work.csa_aki_deresus_h0_a_staged_targets(trial_row_id, stay_id);

CREATE TABLE work.csa_aki_deresus_h0_selected_fluid_overlap_audit AS
WITH fluid_rows AS (
    SELECT
        trial_row_id,
        stay_id,
        clipped_start,
        clipped_end,
        relevant_inputevent_id
    FROM work.csa_aki_deresus_p05r3_trial_inputevents
    WHERE primary_selected_resuscitation_fluid = 1
      AND nonrescue_primary_selected_fluid_ml > 0
), ordered AS (
    SELECT
        *,
        max(clipped_end) OVER (
            PARTITION BY trial_row_id
            ORDER BY clipped_start, clipped_end, relevant_inputevent_id
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) AS prior_running_end
    FROM fluid_rows
), flagged AS (
    SELECT
        *,
        CASE WHEN prior_running_end IS NOT NULL AND clipped_start < prior_running_end THEN 1 ELSE 0 END AS overlaps_prior
    FROM ordered
)
SELECT *
FROM (
    SELECT 'selected_nonrescue_fluid_records' AS metric, count(*)::bigint AS rows, count(DISTINCT trial_row_id)::bigint AS trial_rows, count(DISTINCT stay_id)::bigint AS patients
    FROM flagged
    UNION ALL
    SELECT 'selected_nonrescue_fluid_records_overlapping_prior', count(*)::bigint, count(DISTINCT trial_row_id)::bigint, count(DISTINCT stay_id)::bigint
    FROM flagged
    WHERE overlaps_prior = 1
    UNION ALL
    SELECT 'trial_rows_with_any_selected_nonrescue_fluid_overlap', count(DISTINCT trial_row_id)::bigint, count(DISTINCT trial_row_id)::bigint, count(DISTINCT stay_id)::bigint
    FROM flagged
    WHERE overlaps_prior = 1
) x;

CREATE TABLE work.csa_aki_deresus_h0_blood_product_overlap_audit AS
WITH blood_rows AS (
    SELECT
        trial_row_id,
        stay_id,
        clipped_start,
        clipped_end,
        relevant_inputevent_id
    FROM work.csa_aki_deresus_p05r3_trial_inputevents
    WHERE fluid_phenotype = 'excluded_blood_product'
      AND overlap_amount_ml > 0
), ordered AS (
    SELECT
        *,
        max(clipped_end) OVER (
            PARTITION BY trial_row_id
            ORDER BY clipped_start, clipped_end, relevant_inputevent_id
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) AS prior_running_end
    FROM blood_rows
), flagged AS (
    SELECT
        *,
        CASE WHEN prior_running_end IS NOT NULL AND clipped_start < prior_running_end THEN 1 ELSE 0 END AS overlaps_prior
    FROM ordered
)
SELECT *
FROM (
    SELECT 'blood_product_records' AS metric, count(*)::bigint AS rows, count(DISTINCT trial_row_id)::bigint AS trial_rows, count(DISTINCT stay_id)::bigint AS patients
    FROM flagged
    UNION ALL
    SELECT 'blood_product_records_overlapping_prior', count(*)::bigint, count(DISTINCT trial_row_id)::bigint, count(DISTINCT stay_id)::bigint
    FROM flagged
    WHERE overlaps_prior = 1
    UNION ALL
    SELECT 'trial_rows_with_any_blood_product_overlap', count(DISTINCT trial_row_id)::bigint, count(DISTINCT trial_row_id)::bigint, count(DISTINCT stay_id)::bigint
    FROM flagged
    WHERE overlaps_prior = 1
) x;

CREATE TABLE work.csa_aki_deresus_h0_blood_product_crossing AS
WITH rows AS (
    SELECT
        trial_row_id,
        trial_id,
        stay_id,
        clipped_start,
        clipped_end,
        relevant_inputevent_id,
        overlap_amount_ml AS blood_product_ml,
        extract(epoch FROM (clipped_end - clipped_start))::numeric AS overlap_seconds,
        overlap_amount_ml
            / nullif(extract(epoch FROM (clipped_end - clipped_start))::numeric, 0)
            AS blood_product_rate_ml_per_second
    FROM work.csa_aki_deresus_p05r3_trial_inputevents
    WHERE fluid_phenotype = 'excluded_blood_product'
      AND overlap_amount_ml > 0
), serial_cumulative AS (
    SELECT
        *,
        coalesce(sum(blood_product_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY clipped_start, relevant_inputevent_id
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ), 0)::numeric AS prior_cumulative_blood_product_ml,
        sum(blood_product_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY clipped_start, relevant_inputevent_id
            ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
        ) AS cumulative_blood_product_ml
    FROM rows
), serial_crossing AS (
    SELECT
        *,
        CASE
            WHEN prior_cumulative_blood_product_ml < 500
             AND cumulative_blood_product_ml >= 500
            THEN
                least(overlap_seconds,
                      greatest(0::numeric,
                               (500 - prior_cumulative_blood_product_ml)
                               * overlap_seconds
                               / nullif(blood_product_ml, 0)))
        END AS blood_product_seconds_to_threshold
    FROM serial_cumulative
), blood_breakpoints AS (
    SELECT DISTINCT trial_row_id, trial_id, stay_id, clipped_start AS point_time
    FROM rows
    UNION
    SELECT DISTINCT trial_row_id, trial_id, stay_id, clipped_end AS point_time
    FROM rows
), blood_segments AS (
    SELECT
        trial_row_id,
        trial_id,
        stay_id,
        point_time AS segment_start,
        lead(point_time) OVER (
            PARTITION BY trial_row_id
            ORDER BY point_time
        ) AS segment_end
    FROM blood_breakpoints
), segment_rates AS (
    SELECT
        s.trial_row_id,
        s.trial_id,
        s.stay_id,
        s.segment_start,
        s.segment_end,
        extract(epoch FROM (s.segment_end - s.segment_start))::numeric AS segment_seconds,
        coalesce(sum(r.blood_product_rate_ml_per_second), 0)::numeric AS blood_product_rate_ml_per_second
    FROM blood_segments s
    LEFT JOIN rows r
      ON r.trial_row_id = s.trial_row_id
     AND r.clipped_start < s.segment_end
     AND r.clipped_end > s.segment_start
    WHERE s.segment_end IS NOT NULL
      AND s.segment_end > s.segment_start
    GROUP BY s.trial_row_id, s.trial_id, s.stay_id, s.segment_start, s.segment_end
), segment_volumes AS (
    SELECT
        *,
        (blood_product_rate_ml_per_second * segment_seconds)::numeric AS segment_blood_product_ml
    FROM segment_rates
), concurrent_cumulative AS (
    SELECT
        *,
        coalesce(sum(segment_blood_product_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY segment_start
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ), 0)::numeric AS prior_cumulative_blood_product_ml,
        sum(segment_blood_product_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY segment_start
            ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
        ) AS cumulative_blood_product_ml
    FROM segment_volumes
), concurrent_crossing AS (
    SELECT
        *,
        CASE
            WHEN prior_cumulative_blood_product_ml < 500
             AND cumulative_blood_product_ml >= 500
             AND blood_product_rate_ml_per_second > 0
            THEN
                least(segment_seconds,
                      greatest(0::numeric,
                               (500 - prior_cumulative_blood_product_ml)
                               / nullif(blood_product_rate_ml_per_second, 0)))
        END AS blood_product_seconds_to_threshold
    FROM concurrent_cumulative
), serial_summary AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        min(c.clipped_start + (c.blood_product_seconds_to_threshold::double precision * interval '1 second'))
            FILTER (WHERE c.blood_product_seconds_to_threshold IS NOT NULL)
            AS first_blood_product_crossing_time_0_6h_serial
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    LEFT JOIN serial_crossing c USING (trial_row_id, trial_id, stay_id)
    GROUP BY e.trial_row_id, e.trial_id, e.stay_id
), concurrent_summary AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        min(c.segment_start + (c.blood_product_seconds_to_threshold::double precision * interval '1 second'))
            FILTER (WHERE c.blood_product_seconds_to_threshold IS NOT NULL)
            AS first_blood_product_crossing_time_0_6h_concurrent
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    LEFT JOIN concurrent_crossing c USING (trial_row_id, trial_id, stay_id)
    GROUP BY e.trial_row_id, e.trial_id, e.stay_id
)
SELECT
    e.trial_row_id,
    e.trial_id,
    e.stay_id,
    coalesce(sum(r.blood_product_ml), 0)::numeric AS blood_product_ml_0_6,
    s.first_blood_product_crossing_time_0_6h_serial,
    c.first_blood_product_crossing_time_0_6h_concurrent
FROM work.csa_aki_deresus_p05r3_eligible_trials e
LEFT JOIN rows r USING (trial_row_id, trial_id, stay_id)
LEFT JOIN serial_summary s USING (trial_row_id, trial_id, stay_id)
LEFT JOIN concurrent_summary c USING (trial_row_id, trial_id, stay_id)
GROUP BY
    e.trial_row_id,
    e.trial_id,
    e.stay_id,
    s.first_blood_product_crossing_time_0_6h_serial,
    c.first_blood_product_crossing_time_0_6h_concurrent;

CREATE INDEX csa_aki_deresus_h0_blood_product_crossing_idx
    ON work.csa_aki_deresus_h0_blood_product_crossing(trial_row_id, stay_id);

CREATE TABLE work.csa_aki_deresus_h0_major_rescue_events AS
SELECT
    m.trial_row_id,
    m.trial_id,
    m.stay_id,
    CASE WHEN b.first_blood_product_crossing_time_0_6h_concurrent IS NOT NULL THEN 1 ELSE 0 END AS major_blood_product_rescue,
    coalesce(b.blood_product_ml_0_6, 0)::numeric AS blood_product_ml_0_6,
    b.first_blood_product_crossing_time_0_6h_serial,
    b.first_blood_product_crossing_time_0_6h_concurrent,
    b.first_blood_product_crossing_time_0_6h_concurrent AS first_blood_product_crossing_time_0_6h,
    m.broad_chest_output_rescue_ge500ml_6h,
    m.chest_output_ml_0_6,
    m.first_chest_output_crossing_time_0_6h,
    m.new_mcs_rescue,
    m.first_new_mcs_time_0_6h,
    m.chest_reexploration_rescue,
    m.first_chest_reexploration_time_0_6h,
    NULLIF(
        least(
            coalesce(m.first_chest_output_crossing_time_0_6h, 'infinity'::timestamp),
            coalesce(m.first_new_mcs_time_0_6h, 'infinity'::timestamp)
        ),
        'infinity'::timestamp
    ) AS first_primary_major_rescue_time_0_6h_concurrent,
    NULLIF(
        least(
            coalesce(b.first_blood_product_crossing_time_0_6h_concurrent, 'infinity'::timestamp),
            coalesce(m.first_chest_output_crossing_time_0_6h, 'infinity'::timestamp),
            coalesce(m.first_new_mcs_time_0_6h, 'infinity'::timestamp),
            coalesce(m.first_chest_reexploration_time_0_6h, 'infinity'::timestamp)
        ),
        'infinity'::timestamp
    ) AS first_broad_major_rescue_time_0_6h_concurrent,
    CASE
        WHEN m.first_chest_output_crossing_time_0_6h IS NOT NULL
          OR m.first_new_mcs_time_0_6h IS NOT NULL
        THEN 1 ELSE 0
    END AS primary_major_rescue_during_grace_concurrent,
    CASE
        WHEN b.first_blood_product_crossing_time_0_6h_concurrent IS NOT NULL
          OR m.first_chest_output_crossing_time_0_6h IS NOT NULL
          OR m.first_new_mcs_time_0_6h IS NOT NULL
          OR m.first_chest_reexploration_time_0_6h IS NOT NULL
        THEN 1 ELSE 0
    END AS broad_major_rescue_during_grace_concurrent,
    CASE
        WHEN m.first_chest_output_crossing_time_0_6h IS NOT NULL
          OR m.first_new_mcs_time_0_6h IS NOT NULL
        THEN 1 ELSE 0
    END AS major_rescue_during_grace_concurrent,
    m.first_primary_major_rescue_time_0_6h AS first_primary_major_rescue_time_0_6h_serial,
    m.primary_major_rescue_during_grace AS primary_major_rescue_during_grace_serial
FROM work.csa_aki_deresus_p05r3_major_rescue_events m
JOIN work.csa_aki_deresus_h0_blood_product_crossing b USING (trial_row_id, trial_id, stay_id);

CREATE INDEX csa_aki_deresus_h0_major_rescue_events_idx
    ON work.csa_aki_deresus_h0_major_rescue_events(trial_row_id, stay_id);

CREATE TABLE work.csa_aki_deresus_h0_clone_level_dataset AS
WITH base AS (
    SELECT
        t.trial_row_id,
        t.trial_id,
        t.subject_id,
        t.hadm_id,
        t.stay_id,
        t.aki_onset_time,
        t.decision_hour_after_aki,
        t.decision_time,
        t.decision_neq_dose,
        st.h3_off_or_le100,
        st.h3_neq_dose,
        st.h3_dose_ratio,
        st.h4_off_or_le100,
        st.h4_neq_dose,
        st.h4_dose_ratio,
        st.h5_off_or_le75,
        st.h5_neq_dose,
        st.h5_dose_ratio,
        st.h6_off_or_le75_recomputed AS h6_off_or_le75,
        coalesce(st.h6_neq_dose_recomputed, t.h6_neq_dose) AS h6_neq_dose,
        coalesce(st.h6_dose_ratio_recomputed, t.h6_dose_ratio) AS h6_dose_ratio,
        f.nonrescue_primary_selected_fluid_ml_0_6,
        t.first_stage2plus_time_7d,
        t.first_rrt_time_7d,
        NULLIF(
            least(
                coalesce(t.first_stage2plus_time_7d, 'infinity'::timestamp),
                coalesce(t.first_rrt_time_7d, 'infinity'::timestamp)
            ),
            'infinity'::timestamp
        ) AS first_primary_renal_event_time_7d,
        t.death_time_7d,
        t.alive_discharge_time_7d,
        mr.first_primary_major_rescue_time_0_6h_concurrent AS first_intercurrent_event_time_0_6h,
        mr.primary_major_rescue_during_grace_concurrent AS primary_major_rescue_during_grace,
        e.outtime AS icu_discharge_time,
        e.dischtime AS hospital_discharge_time,
        e.deathtime AS in_hospital_death_time,
        u.first_unrescued_prohibited_escalation_time,
        f.first_nonrescue_fluid_cap_crossing_time_serial,
        f.first_nonrescue_fluid_cap_crossing_time_concurrent,
        f.first_nonrescue_fluid_cap_crossing_time_concurrent AS first_nonrescue_fluid_cap_crossing_time,
        mr.first_primary_major_rescue_time_0_6h_serial,
        mr.first_primary_major_rescue_time_0_6h_concurrent,
        mr.first_blood_product_crossing_time_0_6h_serial,
        mr.first_blood_product_crossing_time_0_6h_concurrent,
        b.first_below_maintenance_time,
        st.h3_time,
        st.h4_time,
        st.h5_time,
        t.decision_time + interval '6 hours' AS h6_time,
        t.decision_time + interval '7 days' AS administrative_end_time
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification t
    JOIN work.csa_aki_deresus_p05r3_eligible_trials e USING (trial_row_id, trial_id, stay_id)
    JOIN work.csa_aki_deresus_h0_unrescued_escalation u USING (trial_row_id, trial_id, stay_id)
    JOIN work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing f USING (trial_row_id, trial_id, stay_id)
    JOIN work.csa_aki_deresus_h0_b_maintenance_deviation b USING (trial_row_id, trial_id, stay_id)
    JOIN work.csa_aki_deresus_h0_a_staged_targets st USING (trial_row_id, trial_id, stay_id)
    JOIN work.csa_aki_deresus_h0_major_rescue_events mr USING (trial_row_id, trial_id, stay_id)
), enriched AS (
    SELECT
        *,
        CASE
            WHEN icu_discharge_time > decision_time
             AND icu_discharge_time <= h6_time
             AND (
                    first_intercurrent_event_time_0_6h IS NULL
                 OR icu_discharge_time <= first_intercurrent_event_time_0_6h
             )
            THEN icu_discharge_time
        END AS assignment_observation_end_time
    FROM base
), clones AS (
    SELECT
        e.*,
        s.assigned_strategy,
        CASE
            WHEN s.assigned_strategy = 'A_deintensification_target' THEN e.trial_row_id::text || '__A'
            ELSE e.trial_row_id::text || '__B'
        END AS clone_id
    FROM enriched e
    CROSS JOIN (
        VALUES
            ('A_deintensification_target'::text),
            ('B_deferred_maintenance'::text)
    ) AS s(assigned_strategy)
), planned AS (
    SELECT
        c.*,
        CASE
            WHEN c.assigned_strategy = 'A_deintensification_target' THEN
                NULLIF(
                    least(
                        coalesce(c.first_unrescued_prohibited_escalation_time, 'infinity'::timestamp),
                        CASE WHEN coalesce(c.h3_off_or_le100, 0) = 0 THEN c.h3_time ELSE 'infinity'::timestamp END,
                        CASE WHEN coalesce(c.h4_off_or_le100, 0) = 0 THEN c.h4_time ELSE 'infinity'::timestamp END,
                        CASE WHEN coalesce(c.h5_off_or_le75, 0) = 0 THEN c.h5_time ELSE 'infinity'::timestamp END,
                        CASE WHEN coalesce(c.h6_off_or_le75, 0) = 0 THEN c.h6_time ELSE 'infinity'::timestamp END
                    ),
                    'infinity'::timestamp
                )
            WHEN c.assigned_strategy = 'B_deferred_maintenance' THEN
                NULLIF(
                    least(
                        coalesce(c.first_unrescued_prohibited_escalation_time, 'infinity'::timestamp),
                        coalesce(c.first_below_maintenance_time, 'infinity'::timestamp)
                    ),
                    'infinity'::timestamp
                )
        END AS planned_artificial_censor_time
    FROM clones c
), planned_reason AS (
    SELECT
        p.*,
        CASE
            WHEN p.planned_artificial_censor_time IS NULL THEN NULL
            WHEN p.planned_artificial_censor_time = p.first_unrescued_prohibited_escalation_time THEN 'unrescued_prohibited_escalation'
            WHEN p.assigned_strategy = 'A_deintensification_target'
             AND p.planned_artificial_censor_time = p.h3_time THEN 'strategy_a_h3_target_not_met'
            WHEN p.assigned_strategy = 'A_deintensification_target'
             AND p.planned_artificial_censor_time = p.h4_time THEN 'strategy_a_h4_target_not_met'
            WHEN p.assigned_strategy = 'A_deintensification_target'
             AND p.planned_artificial_censor_time = p.h5_time THEN 'strategy_a_h5_target_not_met'
            WHEN p.assigned_strategy = 'A_deintensification_target'
             AND p.planned_artificial_censor_time = p.h6_time THEN 'strategy_a_h6_target_not_met'
            WHEN p.assigned_strategy = 'B_deferred_maintenance'
             AND p.planned_artificial_censor_time = p.first_below_maintenance_time THEN 'strategy_b_below_75_at_hourly_mark'
            ELSE 'strategy_deviation'
        END AS planned_artificial_censor_reason
    FROM planned p
), effective AS (
    SELECT
        *,
        CASE
            WHEN planned_artificial_censor_time IS NOT NULL
             AND (
                    first_intercurrent_event_time_0_6h IS NULL
                 OR planned_artificial_censor_time < first_intercurrent_event_time_0_6h
             )
            THEN planned_artificial_censor_time
        END AS effective_artificial_censor_time,
        CASE
            WHEN planned_artificial_censor_time IS NOT NULL
             AND first_intercurrent_event_time_0_6h IS NOT NULL
             AND first_intercurrent_event_time_0_6h <= planned_artificial_censor_time
            THEN 1 ELSE 0
        END AS artificial_censor_prevented_by_common_safety_branch
    FROM planned_reason
), terminal_candidates AS (
    SELECT clone_id, 'renal_progression'::text AS terminal_type, first_primary_renal_event_time_7d AS terminal_time, 1 AS priority
    FROM effective
    WHERE first_primary_renal_event_time_7d IS NOT NULL
    UNION ALL
    SELECT clone_id, 'death'::text, death_time_7d, 2
    FROM effective
    WHERE death_time_7d IS NOT NULL
    UNION ALL
    SELECT clone_id, 'alive_hospital_discharge'::text, alive_discharge_time_7d, 3
    FROM effective
    WHERE alive_discharge_time_7d IS NOT NULL
    UNION ALL
    SELECT clone_id, 'assignment_observation_end'::text, assignment_observation_end_time, 4
    FROM effective
    WHERE assignment_observation_end_time IS NOT NULL
    UNION ALL
    SELECT clone_id, 'artificial_censor'::text, effective_artificial_censor_time, 5
    FROM effective
    WHERE effective_artificial_censor_time IS NOT NULL
    UNION ALL
    SELECT clone_id, 'administrative_end'::text, administrative_end_time, 6
    FROM effective
), terminal_ranked AS (
    SELECT
        clone_id,
        terminal_type,
        terminal_time,
        row_number() OVER (
            PARTITION BY clone_id
            ORDER BY terminal_time, priority
        ) AS terminal_rank
    FROM terminal_candidates
)
SELECT
    e.*,
    NULLIF(
        least(
            coalesce(t.terminal_time, 'infinity'::timestamp),
            coalesce(e.first_intercurrent_event_time_0_6h, 'infinity'::timestamp),
            e.h6_time
        ),
        'infinity'::timestamp
    ) AS assignment_stop_time,
    t.terminal_time,
    t.terminal_type,
    CASE WHEN t.terminal_type = 'renal_progression' THEN 1 ELSE 0 END AS renal_event,
    CASE WHEN t.terminal_type = 'death' THEN 1 ELSE 0 END AS competing_death,
    CASE WHEN t.terminal_type = 'alive_hospital_discharge' THEN 1 ELSE 0 END AS competing_discharge,
    CASE WHEN t.terminal_type = 'assignment_observation_end' THEN 1 ELSE 0 END AS observation_censor,
    CASE WHEN t.terminal_type = 'artificial_censor' THEN 1 ELSE 0 END AS artificial_censor,
    CASE WHEN t.terminal_type = 'administrative_end' THEN 1 ELSE 0 END AS administrative_censor,
    CASE
        WHEN t.terminal_type = 'artificial_censor' THEN 'artificially_censored_for_strategy_deviation'
        WHEN e.first_intercurrent_event_time_0_6h IS NOT NULL
         AND e.first_intercurrent_event_time_0_6h <= coalesce(e.planned_artificial_censor_time, e.h6_time)
         AND e.first_intercurrent_event_time_0_6h < t.terminal_time
        THEN 'entered_common_safety_branch'
        WHEN t.terminal_type IN ('renal_progression', 'death', 'alive_hospital_discharge', 'assignment_observation_end') THEN 'terminal_event_before_strategy_deviation_or_admin'
        WHEN e.planned_artificial_censor_time IS NULL THEN 'strategy_compatible_through_grace'
        ELSE 'strategy_deviation_after_terminal_or_admin'
    END AS assignment_status
FROM effective e
JOIN terminal_ranked t
  ON t.clone_id = e.clone_id
 AND t.terminal_rank = 1;

CREATE UNIQUE INDEX csa_aki_deresus_h0_clone_level_dataset_clone_idx
    ON work.csa_aki_deresus_h0_clone_level_dataset(clone_id);
CREATE INDEX csa_aki_deresus_h0_clone_level_dataset_trial_idx
    ON work.csa_aki_deresus_h0_clone_level_dataset(trial_row_id, assigned_strategy);

CREATE TABLE work.csa_aki_deresus_h0_assignment_panel AS
WITH risk_grid AS (
    SELECT
        c.*,
        gs.hour_after_decision::int,
        1::int AS row_type_order,
        'risk_interval'::text AS row_type,
        c.decision_time + (gs.hour_after_decision || ' hours')::interval AS interval_start,
        c.decision_time + ((gs.hour_after_decision + 1) || ' hours')::interval AS interval_end
    FROM work.csa_aki_deresus_h0_clone_level_dataset c
    CROSS JOIN generate_series(0, 5) AS gs(hour_after_decision)
), staged_h3_boundary_grid AS (
    SELECT
        c.*,
        3::int AS hour_after_decision,
        0::int AS row_type_order,
        'staged_h3_boundary'::text AS row_type,
        c.h3_time AS interval_start,
        c.h3_time AS interval_end
    FROM work.csa_aki_deresus_h0_clone_level_dataset c
    WHERE c.assigned_strategy = 'A_deintensification_target'
      AND (
            c.assignment_stop_time >= c.h3_time
         OR (
                c.terminal_type = 'artificial_censor'
            AND c.terminal_time = c.h3_time
            AND c.planned_artificial_censor_reason = 'strategy_a_h3_target_not_met'
         )
      )
), staged_h4_boundary_grid AS (
    SELECT
        c.*,
        4::int AS hour_after_decision,
        0::int AS row_type_order,
        'staged_h4_boundary'::text AS row_type,
        c.h4_time AS interval_start,
        c.h4_time AS interval_end
    FROM work.csa_aki_deresus_h0_clone_level_dataset c
    WHERE c.assigned_strategy = 'A_deintensification_target'
      AND (
            c.assignment_stop_time >= c.h4_time
         OR (
                c.terminal_type = 'artificial_censor'
            AND c.terminal_time = c.h4_time
            AND c.planned_artificial_censor_reason = 'strategy_a_h4_target_not_met'
         )
      )
), staged_h5_boundary_grid AS (
    SELECT
        c.*,
        5::int AS hour_after_decision,
        0::int AS row_type_order,
        'staged_h5_boundary'::text AS row_type,
        c.h5_time AS interval_start,
        c.h5_time AS interval_end
    FROM work.csa_aki_deresus_h0_clone_level_dataset c
    WHERE c.assigned_strategy = 'A_deintensification_target'
      AND (
            c.assignment_stop_time >= c.h5_time
         OR (
                c.terminal_type = 'artificial_censor'
            AND c.terminal_time = c.h5_time
            AND c.planned_artificial_censor_reason = 'strategy_a_h5_target_not_met'
         )
      )
), boundary_grid AS (
    SELECT
        c.*,
        6::int AS hour_after_decision,
        0::int AS row_type_order,
        'grace_end_boundary'::text AS row_type,
        c.h6_time AS interval_start,
        c.h6_time AS interval_end
    FROM work.csa_aki_deresus_h0_clone_level_dataset c
    WHERE c.assignment_stop_time >= c.h6_time
       OR (
            c.terminal_type = 'artificial_censor'
            AND c.terminal_time = c.h6_time
       )
), grid AS (
    SELECT * FROM risk_grid
    UNION ALL
    SELECT * FROM staged_h3_boundary_grid
    UNION ALL
    SELECT * FROM staged_h4_boundary_grid
    UNION ALL
    SELECT * FROM staged_h5_boundary_grid
    UNION ALL
    SELECT * FROM boundary_grid
), retained AS (
    SELECT *
    FROM grid
    WHERE row_type IN ('staged_h3_boundary', 'staged_h4_boundary', 'staged_h5_boundary', 'grace_end_boundary')
       OR interval_start < assignment_stop_time
       OR (
            terminal_type = 'artificial_censor'
        AND interval_start = terminal_time
        AND planned_artificial_censor_reason NOT IN ('strategy_a_h3_target_not_met', 'strategy_a_h4_target_not_met', 'strategy_a_h5_target_not_met', 'strategy_a_h6_target_not_met')
       )
)
SELECT
    trial_row_id,
    trial_id,
    subject_id,
    hadm_id,
    stay_id,
    clone_id,
    assigned_strategy,
    hour_after_decision,
    row_type_order,
    row_type,
    decision_time,
    h3_time,
    h4_time,
    h5_time,
    h6_time,
    interval_start,
    interval_end,
    terminal_time,
    terminal_type,
    assignment_stop_time,
    first_intercurrent_event_time_0_6h,
    planned_artificial_censor_time,
    effective_artificial_censor_time,
    planned_artificial_censor_reason,
    CASE
        WHEN row_type = 'risk_interval'
         AND terminal_type = 'renal_progression'
         AND terminal_time > interval_start
         AND terminal_time <= interval_end THEN 1 ELSE 0
    END AS renal_event_next,
    CASE
        WHEN row_type = 'risk_interval'
         AND terminal_type = 'death'
         AND terminal_time > interval_start
         AND terminal_time <= interval_end THEN 1 ELSE 0
    END AS death_next,
    CASE
        WHEN row_type = 'risk_interval'
         AND terminal_type = 'alive_hospital_discharge'
         AND terminal_time > interval_start
         AND terminal_time <= interval_end THEN 1 ELSE 0
    END AS competing_discharge_next,
    CASE
        WHEN row_type = 'risk_interval'
         AND terminal_type = 'assignment_observation_end'
         AND terminal_time > interval_start
         AND terminal_time <= interval_end THEN 1 ELSE 0
    END AS observation_end_next,
    CASE
        WHEN terminal_type = 'artificial_censor'
         AND effective_artificial_censor_time >= interval_start
         AND (
              (row_type = 'risk_interval' AND effective_artificial_censor_time < interval_end)
              OR (row_type = 'staged_h3_boundary' AND effective_artificial_censor_time = interval_start)
              OR (row_type = 'staged_h4_boundary' AND effective_artificial_censor_time = interval_start)
              OR (row_type = 'staged_h5_boundary' AND effective_artificial_censor_time = interval_start)
              OR (row_type = 'grace_end_boundary' AND effective_artificial_censor_time = interval_start)
         )
        THEN 1 ELSE 0
    END AS artificial_censor_next,
    CASE
        WHEN first_intercurrent_event_time_0_6h IS NOT NULL
         AND first_intercurrent_event_time_0_6h > interval_start
         AND first_intercurrent_event_time_0_6h <= interval_end
        THEN 1 ELSE 0
    END AS intercurrent_next
FROM retained;

CREATE UNIQUE INDEX csa_aki_deresus_h0_assignment_panel_clone_hour_idx
    ON work.csa_aki_deresus_h0_assignment_panel(clone_id, hour_after_decision, row_type);

CREATE TABLE work.csa_aki_deresus_h0_clone_level_dataset_summary AS
SELECT
    assigned_strategy,
    terminal_type,
    assignment_status,
    count(*)::bigint AS clone_n,
    count(*) FILTER (WHERE renal_event = 1)::bigint AS renal_event_n,
    count(*) FILTER (WHERE competing_death = 1)::bigint AS competing_death_n,
    count(*) FILTER (WHERE competing_discharge = 1)::bigint AS competing_discharge_n,
    count(*) FILTER (WHERE observation_censor = 1)::bigint AS observation_censor_n,
    count(*) FILTER (WHERE artificial_censor = 1)::bigint AS artificial_censor_n
FROM work.csa_aki_deresus_h0_clone_level_dataset
GROUP BY assigned_strategy, terminal_type, assignment_status;

CREATE TABLE work.csa_aki_deresus_h0_clone_count_conservation AS
SELECT *
FROM (
    SELECT 'sequential_trial_rows' AS metric, count(DISTINCT trial_row_id)::bigint AS n
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    UNION ALL
    SELECT 'clones', count(*)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    UNION ALL
    SELECT 'strategy_a_clones', count(*)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
    UNION ALL
    SELECT 'strategy_b_clones', count(*)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'B_deferred_maintenance'
    UNION ALL
    SELECT 'assignment_panel_rows', count(*)::bigint
    FROM work.csa_aki_deresus_h0_assignment_panel
    UNION ALL
    SELECT 'risk_interval_rows', count(*)::bigint
    FROM work.csa_aki_deresus_h0_assignment_panel
    WHERE row_type = 'risk_interval'
    UNION ALL
    SELECT 'staged_h3_boundary_rows', count(*)::bigint
    FROM work.csa_aki_deresus_h0_assignment_panel
    WHERE row_type = 'staged_h3_boundary'
    UNION ALL
    SELECT 'staged_h4_boundary_rows', count(*)::bigint
    FROM work.csa_aki_deresus_h0_assignment_panel
    WHERE row_type = 'staged_h4_boundary'
    UNION ALL
    SELECT 'staged_h5_boundary_rows', count(*)::bigint
    FROM work.csa_aki_deresus_h0_assignment_panel
    WHERE row_type = 'staged_h5_boundary'
    UNION ALL
    SELECT 'grace_end_boundary_rows', count(*)::bigint
    FROM work.csa_aki_deresus_h0_assignment_panel
    WHERE row_type = 'grace_end_boundary'
) x;

CREATE TABLE work.csa_aki_deresus_h0_artificial_censor_flow AS
SELECT
    assigned_strategy,
    floor(extract(epoch FROM (terminal_time - decision_time)) / 3600.0)::int AS censor_hour_after_decision,
    planned_artificial_censor_reason,
    count(*)::bigint AS clone_n
FROM work.csa_aki_deresus_h0_clone_level_dataset
WHERE artificial_censor = 1
GROUP BY assigned_strategy, censor_hour_after_decision, planned_artificial_censor_reason;

CREATE TABLE work.csa_aki_deresus_h0_strategy_adherence_counts AS
SELECT
    assigned_strategy,
    count(*)::bigint AS clone_n,
    count(*) FILTER (WHERE planned_artificial_censor_time IS NOT NULL)::bigint AS planned_strategy_deviation_n,
    count(*) FILTER (WHERE effective_artificial_censor_time IS NOT NULL)::bigint AS effective_strategy_deviation_before_intercurrent_n,
    count(*) FILTER (WHERE artificial_censor = 1)::bigint AS actual_artificial_censor_n,
    count(*) FILTER (WHERE artificial_censor_prevented_by_common_safety_branch = 1)::bigint AS deviation_prevented_by_common_safety_branch_n,
    count(*) FILTER (WHERE assignment_status = 'entered_common_safety_branch')::bigint AS entered_common_safety_branch_n,
    count(*) FILTER (WHERE terminal_type = 'renal_progression')::bigint AS renal_event_terminal_n,
    count(*) FILTER (WHERE terminal_type = 'death')::bigint AS death_terminal_n,
    count(*) FILTER (WHERE terminal_type = 'alive_hospital_discharge')::bigint AS competing_discharge_terminal_n,
    count(*) FILTER (WHERE terminal_type = 'assignment_observation_end')::bigint AS observation_censor_terminal_n
FROM work.csa_aki_deresus_h0_clone_level_dataset
GROUP BY assigned_strategy;

CREATE TABLE work.csa_aki_deresus_h0_assignment_panel_row_type_audit AS
SELECT
    assigned_strategy,
    hour_after_decision,
    row_type,
    row_type_order,
    count(*)::bigint AS rows,
    count(DISTINCT trial_row_id)::bigint AS trial_rows,
    count(DISTINCT subject_id)::bigint AS patients,
    sum(artificial_censor_next)::bigint AS artificial_censor_rows
FROM work.csa_aki_deresus_h0_assignment_panel
GROUP BY assigned_strategy, hour_after_decision, row_type, row_type_order;

CREATE TABLE work.csa_aki_deresus_h0_staged_strategy_support_audit AS
SELECT *
FROM (
    SELECT
        'all_eligible_trial_rows' AS metric,
        count(*)::bigint AS rows,
        count(DISTINCT subject_id)::bigint AS patients
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
    UNION ALL
    SELECT
        'a_h3_off_or_le100_all',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND h3_off_or_le100 = 1
    UNION ALL
    SELECT
        'a_h3_and_h6_targets_all',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND h3_off_or_le100 = 1
      AND h6_off_or_le75 = 1
    UNION ALL
    SELECT
        'a_h3_h4_and_h6_targets_all',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND h3_off_or_le100 = 1
      AND h4_off_or_le100 = 1
      AND h6_off_or_le75 = 1
    UNION ALL
    SELECT
        'a_h3_h5_and_h6_targets_all',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND h3_off_or_le100 = 1
      AND h5_off_or_le75 = 1
      AND h6_off_or_le75 = 1
    UNION ALL
    SELECT
        'a_h3_h4_h5_and_h6_targets_all',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND h3_off_or_le100 = 1
      AND h4_off_or_le100 = 1
      AND h5_off_or_le75 = 1
      AND h6_off_or_le75 = 1
    UNION ALL
    SELECT
        'a_h3_h6_and_fluid_le250_all',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND h3_off_or_le100 = 1
      AND h6_off_or_le75 = 1
      AND nonrescue_primary_selected_fluid_ml_0_6 <= 250
    UNION ALL
    SELECT
        'a_h3_h4_h6_and_fluid_le250_all',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND h3_off_or_le100 = 1
      AND h4_off_or_le100 = 1
      AND h6_off_or_le75 = 1
      AND nonrescue_primary_selected_fluid_ml_0_6 <= 250
    UNION ALL
    SELECT
        'a_h3_h5_h6_and_fluid_le250_all',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND h3_off_or_le100 = 1
      AND h5_off_or_le75 = 1
      AND h6_off_or_le75 = 1
      AND nonrescue_primary_selected_fluid_ml_0_6 <= 250
    UNION ALL
    SELECT
        'a_h3_h4_h5_h6_and_fluid_le250_all',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND h3_off_or_le100 = 1
      AND h4_off_or_le100 = 1
      AND h5_off_or_le75 = 1
      AND h6_off_or_le75 = 1
      AND nonrescue_primary_selected_fluid_ml_0_6 <= 250
    UNION ALL
    SELECT
        'a_strategy_compatible_through_grace_or_safety',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'A_deintensification_target'
      AND assignment_status IN ('strategy_compatible_through_grace', 'entered_common_safety_branch')
    UNION ALL
    SELECT
        'b_maintenance_compatible_through_grace_or_safety',
        count(*)::bigint,
        count(DISTINCT subject_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset
    WHERE assigned_strategy = 'B_deferred_maintenance'
      AND assignment_status IN ('strategy_compatible_through_grace', 'entered_common_safety_branch')
) x;

CREATE TABLE work.csa_aki_deresus_h0_staged_strategy_audit AS
SELECT *
FROM (
    SELECT
        'fluid_le250_with_raw_concurrent_crossing' AS metric,
        count(*)::bigint AS n,
        count(DISTINCT stay_id)::bigint AS patients
    FROM work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing
    WHERE nonrescue_primary_selected_fluid_ml_0_6 <= 250
      AND first_nonrescue_fluid_cap_crossing_time_concurrent_raw IS NOT NULL
    UNION ALL
    SELECT
        'fluid_le250_with_adopted_crossing',
        count(*)::bigint,
        count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing
    WHERE nonrescue_primary_selected_fluid_ml_0_6 <= 250
      AND first_nonrescue_fluid_cap_crossing_time_concurrent IS NOT NULL
    UNION ALL
    SELECT
        'fluid_gt250_without_adopted_crossing',
        count(*)::bigint,
        count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing
    WHERE nonrescue_primary_selected_fluid_ml_0_6 > 250
      AND first_nonrescue_fluid_cap_crossing_time_concurrent IS NULL
    UNION ALL
    SELECT
        'fluid_eq250_with_raw_concurrent_crossing',
        count(*)::bigint,
        count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing
    WHERE nonrescue_primary_selected_fluid_ml_0_6 = 250
      AND first_nonrescue_fluid_cap_crossing_time_concurrent_raw IS NOT NULL
    UNION ALL
    SELECT
        'fluid_eq250_with_adopted_crossing',
        count(*)::bigint,
        count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing
    WHERE nonrescue_primary_selected_fluid_ml_0_6 = 250
      AND first_nonrescue_fluid_cap_crossing_time_concurrent IS NOT NULL
    UNION ALL
    SELECT
        'a_fluid_cap_planned_deviation_with_total_le250',
        count(*)::bigint,
        count(DISTINCT c.stay_id)::bigint
    FROM work.csa_aki_deresus_h0_clone_level_dataset c
    JOIN work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing f USING (trial_row_id, trial_id, stay_id)
    WHERE c.assigned_strategy = 'A_deintensification_target'
      AND c.planned_artificial_censor_reason = 'strategy_a_nonrescue_fluid_cap_exceeded'
      AND f.nonrescue_primary_selected_fluid_ml_0_6 <= 250
) x;

CREATE TABLE work.csa_aki_deresus_h0_crossing_time_delta_audit AS
SELECT
    'selected_nonrescue_fluid_250ml' AS crossing_domain,
    count(*)::bigint AS trial_rows,
    count(*) FILTER (
        WHERE first_nonrescue_fluid_cap_crossing_time_serial IS NOT NULL
           OR first_nonrescue_fluid_cap_crossing_time_concurrent IS NOT NULL
    )::bigint AS any_crossing_rows,
    count(*) FILTER (
        WHERE first_nonrescue_fluid_cap_crossing_time_serial IS NOT NULL
          AND first_nonrescue_fluid_cap_crossing_time_concurrent IS NOT NULL
          AND first_nonrescue_fluid_cap_crossing_time_serial IS DISTINCT FROM first_nonrescue_fluid_cap_crossing_time_concurrent
    )::bigint AS changed_crossing_time_rows,
    count(*) FILTER (
        WHERE first_nonrescue_fluid_cap_crossing_time_serial IS NULL
          AND first_nonrescue_fluid_cap_crossing_time_concurrent IS NOT NULL
    )::bigint AS serial_null_concurrent_present_rows,
    count(*) FILTER (
        WHERE first_nonrescue_fluid_cap_crossing_time_serial IS NOT NULL
          AND first_nonrescue_fluid_cap_crossing_time_concurrent IS NULL
    )::bigint AS serial_present_concurrent_null_rows,
    min(extract(epoch FROM (first_nonrescue_fluid_cap_crossing_time_concurrent - first_nonrescue_fluid_cap_crossing_time_serial)) / 60.0)
        FILTER (
            WHERE first_nonrescue_fluid_cap_crossing_time_serial IS NOT NULL
              AND first_nonrescue_fluid_cap_crossing_time_concurrent IS NOT NULL
        )::numeric AS min_delta_minutes,
    percentile_cont(0.5) WITHIN GROUP (
        ORDER BY extract(epoch FROM (first_nonrescue_fluid_cap_crossing_time_concurrent - first_nonrescue_fluid_cap_crossing_time_serial)) / 60.0
    ) FILTER (
        WHERE first_nonrescue_fluid_cap_crossing_time_serial IS NOT NULL
          AND first_nonrescue_fluid_cap_crossing_time_concurrent IS NOT NULL
    )::numeric AS median_delta_minutes,
    max(extract(epoch FROM (first_nonrescue_fluid_cap_crossing_time_concurrent - first_nonrescue_fluid_cap_crossing_time_serial)) / 60.0)
        FILTER (
            WHERE first_nonrescue_fluid_cap_crossing_time_serial IS NOT NULL
              AND first_nonrescue_fluid_cap_crossing_time_concurrent IS NOT NULL
        )::numeric AS max_delta_minutes
FROM work.csa_aki_deresus_h0_nonrescue_fluid_cap_crossing
UNION ALL
SELECT
    'blood_product_500ml' AS crossing_domain,
    count(*)::bigint AS trial_rows,
    count(*) FILTER (
        WHERE first_blood_product_crossing_time_0_6h_serial IS NOT NULL
           OR first_blood_product_crossing_time_0_6h_concurrent IS NOT NULL
    )::bigint AS any_crossing_rows,
    count(*) FILTER (
        WHERE first_blood_product_crossing_time_0_6h_serial IS NOT NULL
          AND first_blood_product_crossing_time_0_6h_concurrent IS NOT NULL
          AND first_blood_product_crossing_time_0_6h_serial IS DISTINCT FROM first_blood_product_crossing_time_0_6h_concurrent
    )::bigint AS changed_crossing_time_rows,
    count(*) FILTER (
        WHERE first_blood_product_crossing_time_0_6h_serial IS NULL
          AND first_blood_product_crossing_time_0_6h_concurrent IS NOT NULL
    )::bigint AS serial_null_concurrent_present_rows,
    count(*) FILTER (
        WHERE first_blood_product_crossing_time_0_6h_serial IS NOT NULL
          AND first_blood_product_crossing_time_0_6h_concurrent IS NULL
    )::bigint AS serial_present_concurrent_null_rows,
    min(extract(epoch FROM (first_blood_product_crossing_time_0_6h_concurrent - first_blood_product_crossing_time_0_6h_serial)) / 60.0)
        FILTER (
            WHERE first_blood_product_crossing_time_0_6h_serial IS NOT NULL
              AND first_blood_product_crossing_time_0_6h_concurrent IS NOT NULL
        )::numeric AS min_delta_minutes,
    percentile_cont(0.5) WITHIN GROUP (
        ORDER BY extract(epoch FROM (first_blood_product_crossing_time_0_6h_concurrent - first_blood_product_crossing_time_0_6h_serial)) / 60.0
    ) FILTER (
        WHERE first_blood_product_crossing_time_0_6h_serial IS NOT NULL
          AND first_blood_product_crossing_time_0_6h_concurrent IS NOT NULL
    )::numeric AS median_delta_minutes,
    max(extract(epoch FROM (first_blood_product_crossing_time_0_6h_concurrent - first_blood_product_crossing_time_0_6h_serial)) / 60.0)
        FILTER (
            WHERE first_blood_product_crossing_time_0_6h_serial IS NOT NULL
              AND first_blood_product_crossing_time_0_6h_concurrent IS NOT NULL
        )::numeric AS max_delta_minutes
FROM work.csa_aki_deresus_h0_blood_product_crossing;

CREATE TABLE work.csa_aki_deresus_h0_intercurrent_event_ordering_audit AS
SELECT
    assigned_strategy,
    CASE
        WHEN first_intercurrent_event_time_0_6h IS NULL THEN 'no_primary_intercurrent'
        WHEN planned_artificial_censor_time IS NULL THEN 'intercurrent_without_planned_deviation'
        WHEN first_intercurrent_event_time_0_6h <= planned_artificial_censor_time THEN 'intercurrent_before_or_at_planned_deviation'
        WHEN first_intercurrent_event_time_0_6h > planned_artificial_censor_time THEN 'planned_deviation_before_intercurrent'
    END AS intercurrent_vs_deviation,
    count(*)::bigint AS clone_n
FROM work.csa_aki_deresus_h0_clone_level_dataset
GROUP BY assigned_strategy, intercurrent_vs_deviation;

CREATE TABLE work.csa_aki_deresus_h0_death_discharge_event_censor_timing_audit AS
SELECT
    assigned_strategy,
    CASE
        WHEN death_time_7d IS NOT NULL
         AND effective_artificial_censor_time IS NOT NULL
         AND death_time_7d <= effective_artificial_censor_time THEN 'death_before_or_at_artificial_censor'
        WHEN alive_discharge_time_7d IS NOT NULL
         AND effective_artificial_censor_time IS NOT NULL
         AND alive_discharge_time_7d <= effective_artificial_censor_time THEN 'alive_discharge_before_or_at_artificial_censor'
        WHEN first_primary_renal_event_time_7d IS NOT NULL
         AND effective_artificial_censor_time IS NOT NULL
         AND first_primary_renal_event_time_7d <= effective_artificial_censor_time THEN 'renal_event_before_or_at_artificial_censor'
        WHEN effective_artificial_censor_time IS NOT NULL THEN 'artificial_censor_before_terminal_event'
        ELSE 'no_effective_artificial_censor'
    END AS timing_category,
    count(*)::bigint AS clone_n
FROM work.csa_aki_deresus_h0_clone_level_dataset
GROUP BY assigned_strategy, timing_category;

CREATE TABLE work.csa_aki_deresus_h0_estimand_lock AS
SELECT *
FROM (VALUES
    ('population', 'Each eligible AKI-onset anchored decision hour from Phase0.5-r3 enters a nested target trial.'),
    ('cloning', 'Every eligible sequential trial row is cloned to A_deintensification_target and B_deferred_maintenance at decision time.'),
    ('strategy_a', 'Harmonized pressor-only delayed staged de-intensification strategy: before a common safety branch, Strategy A artificial censoring occurs at the first ordinary deviation among unrescued prohibited escalation, h3 support not off/<=100% of decision dose, h4 support not off/<=100%, h5 support not off/<=75%, or h6 support not off/<=75% of decision dose. Fluid guardrail removed from adherence; selected fluid history retained as covariate.'),
    ('strategy_b', 'Artificial censoring for Strategy B occurs at the first ordinary deviation before a common safety branch: unrescued prohibited escalation or h1-h6 support <75% at a prespecified hourly mark.'),
    ('major_rescue_intercurrent_state', 'Harmonized common-source rescue branch uses MCS/new mechanical circulatory support and chest/thoracic drainage >=500 mL/6h. Blood-product timing is retained only for audit and is not in the harmonized primary rescue definition.'),
    ('terminal_ordering', 'Renal progression, death, alive hospital discharge, assignment observation end, artificial censoring, and administrative end are ordered chronologically; renal/death/discharge/observation events at the same time as artificial censoring win.'),
    ('assignment_panel', 'Risk intervals are h0-h5; Strategy A h3, h4, and h5 targets are staged boundary rows and h6 is a grace_end_boundary row. Assignment-panel rows stop after artificial censoring, terminal events, h6, or common safety branch, whichever occurs first.')
) AS v(component, definition);

CREATE TABLE work.csa_aki_deresus_h0_common_rescue_mapping AS
SELECT *
FROM (VALUES
    ('hypotension_map_rescue', 'vitalsign MAP in the strict hour before pressor escalation', 'SICdb arterial MAP DataID 703 minute/raw support', 'HIGH', 'yes', 'Used only to classify prohibited pressor escalation as rescued/unrescued in both databases.'),
    ('new_mcs_rescue', 'MIMIC source from Phase0.5-r3 new MCS during 0-6h', 'SICdb ECMO/MCS signal IDs available in S0.1', 'HIGH', 'yes', 'Common safety branch.'),
    ('thoracic_drainage_rescue', 'MIMIC chest tube/mediastinal output >=500 mL within 0-6h', 'SICdb thorax drain / DrainageSum available in S0.1', 'MODERATE', 'yes', 'Common safety branch for harmonized primary.'),
    ('blood_product_rescue', 'MIMIC blood product >=500 mL exact concurrent crossing', 'SICdb item-level blood-product timing unavailable in S0.1', 'LOW', 'no', 'Excluded from harmonized primary; retained only as MIMIC audit.'),
    ('chest_reexploration_rescue', 'MIMIC chest re-exploration signal', 'No locked SICdb equivalent in S0.1', 'LOW', 'no', 'Excluded from harmonized primary.')
) AS v(rescue_component, mimic_source, sicdb_source, fidelity, include_in_harmonized_primary, reason);

CREATE TABLE work.csa_aki_deresus_h0_source_lock_ledger AS
SELECT *
FROM (VALUES
    ('phase', 'MIMIC-H0 harmonized pressor-only bridge; fluid guardrail removed from adherence before outcome estimation', 'sql/91_csa_aki_deresus_mimic_h0_pressor_bridge.sql', 'candidate_mimic_h0', 'Uses Phase0.5-r3 eligibility/source lock and r8 delayed staged pressor targets.'),
    ('ordinary_pressor_deviation', 'first unrescued prohibited escalation is recomputed across all exact NE-equivalent intervals; no carry-forward rescue', 'p05r3_neq_intervals + vitalsign', 'sealed_mimic_h0_candidate', 'Does not rely solely on the first escalation summary.'),
    ('ordinary_fluid_deviation', 'removed from Strategy A adherence for harmonized pressor-only bridge; selected-fluid variables remain in history/confounding audits', 'p05r3_trial_inputevents overlap allocation', 'removed_h0', 'No artificial censoring is caused by 250 mL fluid cap in H0.'),
    ('staged_a_targets', 'Strategy A requires off/<=100% support at h3 and h4 and off/<=75% support at h5 and h6 unless a common safety branch has occurred first', 'p05r3_neq_intervals exact hourly marks', 'candidate_mimic_h0', 'The original h6-only endpoint strategy is superseded as primary by delayed staged de-intensification before outcome estimation.'),
    ('common_safety_branch', 'harmonized primary common safety branch uses new MCS and chest/thoracic drainage >=500 mL/6h; blood-product timing excluded because SICdb cannot high-fidelity replicate it', 'p05r3_major_rescue_events + SICdb S0.1 rescue ledger', 'candidate_mimic_h0', 'Outcome follow-up continues after intercurrent event.'),
    ('selected_fluid_overlap_audit', 'overlapping selected non-rescue fluid infusions are audited and handled by concurrent-rate crossing plus total >250 mL adoption gate', 'p05r3_trial_inputevents', 'sealed_mimic_h0_candidate', 'Supports the 250 mL Strategy A cap timing repair.'),
    ('blood_product_overlap_audit', 'overlapping blood-product infusions are audited and handled by concurrent-rate crossing for provenance only', 'p05r3_trial_inputevents', 'audit_only_h0', 'Not included in harmonized primary rescue branch.')
) AS v(domain, definition, source, status, note);

CREATE TABLE work.csa_aki_deresus_h0_version_passport AS
SELECT *
FROM (VALUES
    ('analysis_sql', 'sql/91_csa_aki_deresus_mimic_h0_pressor_bridge.sql'),
    ('runner', 'scripts/run_csa_aki_deresus_mimic_h0_pressor_bridge.sh'),
    ('phase_status', 'MIMIC-H0 harmonized pressor-only bridge clone-censor; IPCW/effect estimation handled by H0 runner after positivity gate'),
    ('effect_estimation', 'not run'),
    ('database_required', 'mimiciv31')
) AS v(field, value);

SELECT 'CSA-AKI de-resuscitation MIMIC-H0 sequential clone-censor complete' AS status;

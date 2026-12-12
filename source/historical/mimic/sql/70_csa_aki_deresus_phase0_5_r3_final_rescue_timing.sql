\set ON_ERROR_STOP on

\echo 'Fresh AKI-onset sequential resuscitation de-intensification Phase0.5-r3: source/rescue lock.'

DO $$
BEGIN
    IF current_database() <> 'mimiciv31' THEN
        RAISE EXCEPTION 'Phase0.5-r3 fresh source/rescue lock must run on mimiciv31, not %.', current_database();
    END IF;
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_vaso_tte_t0_candidates'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_vaso_tte_t0_candidates. Run sql/56_csa_vaso_tte_v3_1_preccw_gate.sql first.';
    END IF;
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_vaso_tte_scr_sequence'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_vaso_tte_scr_sequence.';
    END IF;
    IF NOT EXISTS (
        SELECT 1 FROM information_schema.tables
        WHERE table_schema = 'work'
          AND table_name = 'csa_vaso_tte_rrt_events_admission_hourly'
    ) THEN
        RAISE EXCEPTION 'Missing prerequisite work.csa_vaso_tte_rrt_events_admission_hourly.';
    END IF;
END $$;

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

SELECT :'icu_schema' AS icu_schema, :'derived_schema' AS derived_schema;

DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_version_passport;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_source_lock_ledger;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_estimand_lock;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_threshold_status;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_boundary_cases;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_fluid_rescue_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_escalation_rescue_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_major_rescue_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_active_mcs_at_entry_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_crude_signal_summary;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_hourly_strategy_support;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_strategy_support_counts;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_component_decomposition;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_fluid_distribution;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_fluid_phenotype_summary;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_carrier_fluid_audit;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_fluid_category_summary;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_fluid_item_ledger;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_fresh_cohort_flow;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_trial_strategy_classification;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_trial_event_times;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_major_rescue_events;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_pressor_escalation;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_future_pressor_path;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_future_fluid_by_trial;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_trial_inputevents;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_order_link_flags;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_inputevent_order_components CASCADE;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_order_component_source;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_relevant_order_keys;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_relevant_inputevents;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_eligible_trials;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_decision_eligibility;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_candidate_support_components;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_candidate_support_segments;
DROP TABLE IF EXISTS work.csa_aki_deresus_p05r3_neq_intervals;
DROP FUNCTION IF EXISTS work.csa_aki_deresus_p05r3_fluid_phenotype(integer, text, text, text, text, text, text, boolean);

CREATE OR REPLACE FUNCTION work.csa_aki_deresus_p05r3_fluid_phenotype(
    itemid integer,
    label text,
    category text,
    unitname text,
    ordercategoryname text,
    secondaryordercategoryname text,
    ordercomponenttypedescription text,
    linked_to_med_order boolean
) RETURNS text
LANGUAGE sql
IMMUTABLE
AS $$
    WITH norm AS (
        SELECT
            lower(coalesce(label, '')) AS label_lower,
            lower(coalesce(category, '')) AS category_lower,
            lower(coalesce(unitname, '')) AS unit_lower,
            lower(coalesce(ordercategoryname, '')) AS order_category_lower,
            lower(coalesce(secondaryordercategoryname, '')) AS secondary_order_category_lower,
            lower(coalesce(ordercomponenttypedescription, '')) AS component_lower,
            coalesce(linked_to_med_order, false) AS linked_to_med_order
    )
    SELECT CASE
        WHEN unit_lower NOT IN ('ml', 'l') THEN 'excluded_non_volume_unit'
        WHEN label_lower ~ '(dextrose|free water|sterile water|\\bwater\\b|flush|irrigant|pn|parenteral|humidifier)' THEN 'excluded_nonresuscitation_fluid'
        WHEN label_lower ~ '(packed red|red blood|\\brbc\\b|platelet|fresh frozen|\\bffp\\b|cryoprecipitate|\\bplasma\\b)' THEN 'excluded_blood_product'
        WHEN itemid = 226364 OR label_lower ~ 'or crystalloid' THEN 'excluded_or_crystalloid_sensitivity'
        WHEN itemid = 220862 OR label_lower ~ 'albumin 25' THEN 'albumin_25_sensitivity'
        WHEN label_lower ~ '(albumin 5|albumin|hetastarch|hexastarch|dextran)' THEN 'primary_selected_resuscitation_colloid'
        WHEN label_lower ~ '(nacl 0[\\.,]9|saline 0[\\.,]9|normal saline|(^|[^a-z])lr([^a-z]|$)|ringers|ringer|lactated|crystalloid|plasmalyte|plasma-lyte)' AND (
             linked_to_med_order
          OR component_lower = 'mixed solution'
          OR order_category_lower IN ('01-drips', '08-antibiotics (iv)')
          OR order_category_lower LIKE '%drip%'
          OR order_category_lower LIKE '%antibiotic%'
        ) THEN 'excluded_medication_carrier_or_diluent'
        WHEN label_lower ~ '(nacl 0[\\.,]9|saline 0[\\.,]9|normal saline|(^|[^a-z])lr([^a-z]|$)|ringers|ringer|lactated|crystalloid|plasmalyte|plasma-lyte)' THEN 'primary_selected_resuscitation_crystalloid'
        ELSE 'excluded_other_fluid_or_drug'
    END
    FROM norm
$$;

CREATE TABLE work.csa_aki_deresus_p05r3_neq_intervals AS
SELECT
    ne.stay_id,
    ne.starttime,
    coalesce(ne.endtime, ne.starttime) AS endtime,
    ne.norepinephrine_equivalent_dose::numeric AS neq_dose
FROM :"derived_schema".norepinephrine_equivalent_dose ne
JOIN (
    SELECT
        stay_id,
        min(aki_onset_time) AS aki_onset_time
    FROM work.csa_vaso_tte_t0_candidates
    GROUP BY stay_id
) c USING (stay_id)
WHERE ne.norepinephrine_equivalent_dose > 0
  AND ne.starttime < c.aki_onset_time + interval '18 hours'
  AND coalesce(ne.endtime, ne.starttime) > c.aki_onset_time - interval '3 hours';

CREATE INDEX csa_aki_deresus_p05r3_neq_intervals_idx
    ON work.csa_aki_deresus_p05r3_neq_intervals(stay_id, starttime, endtime);

CREATE TABLE work.csa_aki_deresus_p05r3_candidate_support_segments AS
WITH candidates AS (
    SELECT
        stay_id,
        hour_after_aki AS decision_hour_after_aki,
        candidate_t0 AS decision_time,
        candidate_t0 - interval '3 hours' AS support_window_start
    FROM work.csa_vaso_tte_t0_candidates
    WHERE hour_after_aki BETWEEN 0 AND 12
)
SELECT
    c.stay_id,
    c.decision_hour_after_aki,
    c.decision_time,
    c.support_window_start,
    greatest(ne.starttime, c.support_window_start) AS clipped_start,
    least(ne.endtime, c.decision_time) AS clipped_end
FROM candidates c
JOIN work.csa_aki_deresus_p05r3_neq_intervals ne
  ON ne.stay_id = c.stay_id
 AND ne.starttime < c.decision_time
 AND ne.endtime > c.support_window_start
WHERE least(ne.endtime, c.decision_time) > greatest(ne.starttime, c.support_window_start);

CREATE INDEX csa_aki_deresus_p05r3_candidate_support_segments_idx
    ON work.csa_aki_deresus_p05r3_candidate_support_segments(stay_id, decision_hour_after_aki, clipped_start, clipped_end);

CREATE TABLE work.csa_aki_deresus_p05r3_candidate_support_components AS
WITH ordered AS (
    SELECT
        s.*,
        max(clipped_end) OVER (
            PARTITION BY stay_id, decision_hour_after_aki
            ORDER BY clipped_start, clipped_end
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) AS prev_running_end
    FROM work.csa_aki_deresus_p05r3_candidate_support_segments s
), flagged AS (
    SELECT
        *,
        CASE
            WHEN prev_running_end IS NULL THEN 1
            WHEN clipped_start > prev_running_end THEN 1
            ELSE 0
        END AS new_component_flag
    FROM ordered
), components AS (
    SELECT
        *,
        sum(new_component_flag) OVER (
            PARTITION BY stay_id, decision_hour_after_aki
            ORDER BY clipped_start, clipped_end
            ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
        ) AS component_id
    FROM flagged
)
SELECT
    stay_id,
    decision_hour_after_aki,
    decision_time,
    support_window_start,
    component_id,
    min(clipped_start) AS component_start,
    max(clipped_end) AS component_end
FROM components
GROUP BY stay_id, decision_hour_after_aki, decision_time, support_window_start, component_id;

CREATE INDEX csa_aki_deresus_p05r3_candidate_support_components_idx
    ON work.csa_aki_deresus_p05r3_candidate_support_components(stay_id, decision_hour_after_aki, component_start, component_end);

CREATE TABLE work.csa_aki_deresus_p05r3_decision_eligibility AS
WITH support AS (
    SELECT
        stay_id,
        decision_hour_after_aki,
        min(component_start) FILTER (
            WHERE component_start <= support_window_start
              AND component_end >= decision_time
        ) AS continuous_support_start_pre3h,
        max(component_end) FILTER (
            WHERE component_start <= support_window_start
              AND component_end >= decision_time
        ) AS continuous_support_end_pre3h
    FROM work.csa_aki_deresus_p05r3_candidate_support_components
    GROUP BY stay_id, decision_hour_after_aki
), map_prev1 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki AS decision_hour_after_aki,
        count(*)::int AS map_n_prev1h,
        min(coalesce(v.mbp, v.mbp_ni))::numeric AS map_min_prev1h,
        avg(coalesce(v.mbp, v.mbp_ni))::numeric AS map_mean_prev1h,
        count(*) FILTER (WHERE coalesce(v.mbp, v.mbp_ni) < 60)::int AS map_lt60_count_prev1h
    FROM work.csa_vaso_tte_t0_candidates c
    LEFT JOIN :"derived_schema".vitalsign v
      ON v.stay_id = c.stay_id
     AND v.charttime > c.candidate_t0 - interval '1 hour'
     AND v.charttime <= c.candidate_t0
     AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200
    WHERE c.hour_after_aki BETWEEN 0 AND 12
    GROUP BY c.stay_id, c.hour_after_aki
), rrt AS (
    SELECT
        index_stay_id AS stay_id,
        min(rrt_time) AS first_post_icu_rrt_time
    FROM work.csa_vaso_tte_rrt_events_admission_hourly
    GROUP BY index_stay_id
), active_mcs_at_decision AS (
    SELECT
        c.stay_id,
        c.hour_after_aki AS decision_hour_after_aki,
        count(*) FILTER (
            WHERE lower(coalesce(di.label, '') || ' ' || coalesce(di.category, '')) ~
                  '(ecmo|impella|ventricular assist|(^|[^a-z])vad([^a-z]|$)|centrimag)'
        )::int AS active_non_iabp_mcs_at_decision,
        count(*) FILTER (
            WHERE lower(coalesce(di.label, '') || ' ' || coalesce(di.category, '')) ~
                  '(iabp|balloon pump)'
        )::int AS active_iabp_at_decision
    FROM work.csa_vaso_tte_t0_candidates c
    JOIN :"icu_schema".procedureevents p
      ON p.stay_id = c.stay_id
     AND p.starttime < c.candidate_t0
     AND coalesce(p.endtime, p.starttime + interval '1 minute') > c.candidate_t0
    JOIN :"icu_schema".d_items di
      ON di.itemid = p.itemid
    WHERE c.hour_after_aki BETWEEN 0 AND 12
      AND lower(coalesce(di.label, '') || ' ' || coalesce(di.category, '')) ~
          '(ecmo|iabp|impella|ventricular assist|(^|[^a-z])vad([^a-z]|$)|centrimag|balloon pump)'
    GROUP BY c.stay_id, c.hour_after_aki
), base AS (
    SELECT
        c.subject_id,
        c.hadm_id,
        c.stay_id,
        c.aki_onset_time,
        c.hour_after_aki AS decision_hour_after_aki,
        c.candidate_t0 AS decision_time,
        c.outtime,
        c.dischtime,
        c.deathtime,
        c.neq_dose_t0::numeric AS decision_neq_dose,
        c.map_n_pre3h,
        c.map_min_pre3h,
        c.map_mean_pre3h,
        m.map_n_prev1h,
        m.map_min_prev1h,
        m.map_mean_prev1h,
        m.map_lt60_count_prev1h,
        s.continuous_support_start_pre3h,
        s.continuous_support_end_pre3h,
        coalesce(am.active_non_iabp_mcs_at_decision, 0)::int AS active_non_iabp_mcs_at_decision,
        coalesce(am.active_iabp_at_decision, 0)::int AS active_iabp_at_decision,
        CASE
            WHEN coalesce(am.active_non_iabp_mcs_at_decision, 0) > 0
              OR coalesce(am.active_iabp_at_decision, 0) > 0
            THEN 1 ELSE 0
        END AS active_mcs_at_decision,
        CASE
            WHEN s.continuous_support_start_pre3h <= c.candidate_t0 - interval '3 hours'
             AND s.continuous_support_end_pre3h >= c.candidate_t0
            THEN 1 ELSE 0
        END AS established_support_ge3h,
        CASE WHEN EXISTS (
            SELECT 1
            FROM work.csa_vaso_tte_scr_sequence sq
            WHERE sq.stay_id = c.stay_id
              AND sq.charttime > c.aki_onset_time
              AND sq.charttime <= c.candidate_t0
              AND sq.fixed_reference_stage >= 2
        ) THEN 1 ELSE 0 END AS stage2plus_before_decision,
        CASE WHEN r.first_post_icu_rrt_time IS NOT NULL
               AND r.first_post_icu_rrt_time <= c.candidate_t0
             THEN 1 ELSE 0 END AS rrt_before_decision
    FROM work.csa_vaso_tte_t0_candidates c
    LEFT JOIN support s
      ON s.stay_id = c.stay_id
     AND s.decision_hour_after_aki = c.hour_after_aki
    LEFT JOIN map_prev1 m
      ON m.stay_id = c.stay_id
     AND m.decision_hour_after_aki = c.hour_after_aki
    LEFT JOIN rrt r
      ON r.stay_id = c.stay_id
    LEFT JOIN active_mcs_at_decision am
      ON am.stay_id = c.stay_id
     AND am.decision_hour_after_aki = c.hour_after_aki
    WHERE c.hour_after_aki BETWEEN 0 AND 12
      AND c.onset_aki_stage = 1
      AND c.primary_csa_attribution_72h_flag = 1
)
SELECT
    *,
    CASE
        WHEN decision_neq_dose > 0
         AND decision_neq_dose <= 0.20
         AND established_support_ge3h = 1
         AND map_n_prev1h >= 1
         AND map_min_prev1h >= 65
         AND active_non_iabp_mcs_at_decision = 0
         AND stage2plus_before_decision = 0
         AND rrt_before_decision = 0
         AND (deathtime IS NULL OR deathtime > decision_time)
         AND outtime > decision_time
        THEN 1 ELSE 0
    END AS phase05r3_eligible_decision
FROM base;

CREATE INDEX csa_aki_deresus_p05r3_decision_eligibility_idx
    ON work.csa_aki_deresus_p05r3_decision_eligibility(stay_id, decision_hour_after_aki);

CREATE TABLE work.csa_aki_deresus_p05r3_eligible_trials AS
SELECT
    row_number() OVER (ORDER BY stay_id, decision_hour_after_aki)::bigint AS trial_row_id,
    (stay_id::text || '_aki_h' || decision_hour_after_aki::text) AS trial_id,
    *
FROM work.csa_aki_deresus_p05r3_decision_eligibility
WHERE phase05r3_eligible_decision = 1;

CREATE INDEX csa_aki_deresus_p05r3_eligible_trials_idx
    ON work.csa_aki_deresus_p05r3_eligible_trials(stay_id, decision_hour_after_aki, decision_time);

CREATE TABLE work.csa_aki_deresus_p05r3_relevant_inputevents AS
WITH distinct_events AS (
    SELECT DISTINCT
        ie.stay_id,
        ie.itemid,
        di.label,
        di.category,
        di.unitname,
        lower(coalesce(ie.amountuom, di.unitname, '')) AS amountuom_lower,
        ie.orderid,
        ie.linkorderid,
        ie.ordercategoryname,
        ie.secondaryordercategoryname,
        ie.ordercomponenttypedescription,
        ie.ordercategorydescription,
        ie.rate::numeric AS rate,
        ie.rateuom,
        ie.starttime,
        coalesce(ie.endtime, ie.starttime) AS endtime,
        ie.amount::numeric AS amount
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    JOIN :"icu_schema".inputevents ie
      ON ie.stay_id = e.stay_id
     AND ie.starttime < e.decision_time + interval '6 hours'
     AND coalesce(ie.endtime, ie.starttime) > e.decision_time
    JOIN :"icu_schema".d_items di
      ON ie.itemid = di.itemid
    WHERE ie.amount IS NOT NULL
      AND lower(coalesce(ie.amountuom, di.unitname, '')) IN ('ml', 'l')
)
SELECT
    row_number() OVER (ORDER BY stay_id, starttime, endtime, itemid, amount, coalesce(orderid, -1), coalesce(linkorderid, -1))::bigint AS relevant_inputevent_id,
    *
FROM distinct_events;

CREATE INDEX csa_aki_deresus_p05r3_relevant_inputevents_idx
    ON work.csa_aki_deresus_p05r3_relevant_inputevents(stay_id, starttime, endtime);

CREATE INDEX csa_aki_deresus_p05r3_relevant_inputevents_order_idx
    ON work.csa_aki_deresus_p05r3_relevant_inputevents(stay_id, orderid, linkorderid);

CREATE TABLE work.csa_aki_deresus_p05r3_relevant_order_keys AS
SELECT DISTINCT relevant_inputevent_id, stay_id, itemid, orderid AS order_key
FROM work.csa_aki_deresus_p05r3_relevant_inputevents
WHERE orderid IS NOT NULL
UNION
SELECT DISTINCT relevant_inputevent_id, stay_id, itemid, linkorderid AS order_key
FROM work.csa_aki_deresus_p05r3_relevant_inputevents
WHERE linkorderid IS NOT NULL;

CREATE INDEX csa_aki_deresus_p05r3_relevant_order_keys_idx
    ON work.csa_aki_deresus_p05r3_relevant_order_keys(stay_id, order_key);

CREATE TABLE work.csa_aki_deresus_p05r3_order_component_source AS
SELECT DISTINCT
    ie.stay_id,
    ie.orderid,
    ie.linkorderid,
    ie.itemid,
    ie.ordercategoryname,
    di.category
FROM :"icu_schema".inputevents ie
JOIN (
    SELECT DISTINCT stay_id
    FROM work.csa_aki_deresus_p05r3_eligible_trials
) s USING (stay_id)
JOIN :"icu_schema".d_items di
  ON di.itemid = ie.itemid
WHERE ie.orderid IS NOT NULL
   OR ie.linkorderid IS NOT NULL;

CREATE INDEX csa_aki_deresus_p05r3_order_component_source_orderid_idx
    ON work.csa_aki_deresus_p05r3_order_component_source(stay_id, orderid);

CREATE INDEX csa_aki_deresus_p05r3_order_component_source_linkorderid_idx
    ON work.csa_aki_deresus_p05r3_order_component_source(stay_id, linkorderid);

CREATE TABLE work.csa_aki_deresus_p05r3_inputevent_order_components AS
WITH order_scope AS (
    SELECT DISTINCT stay_id, order_key
    FROM work.csa_aki_deresus_p05r3_relevant_order_keys
), order_component_candidates AS (
    SELECT
        r.stay_id,
        r.orderid AS order_key,
        r.itemid,
        r.ordercategoryname,
        r.category
    FROM work.csa_aki_deresus_p05r3_order_component_source r
    JOIN order_scope s
      ON s.stay_id = r.stay_id
     AND s.order_key = r.orderid
    WHERE r.orderid IS NOT NULL
    UNION
    SELECT
        r.stay_id,
        r.linkorderid AS order_key,
        r.itemid,
        r.ordercategoryname,
        r.category
    FROM work.csa_aki_deresus_p05r3_order_component_source r
    JOIN order_scope s
      ON s.stay_id = r.stay_id
     AND s.order_key = r.linkorderid
    WHERE r.linkorderid IS NOT NULL
), component_rows AS (
    SELECT
        c.stay_id,
        c.order_key,
        c.itemid,
        CASE
            WHEN c.category IN ('Medications', 'Antibiotics')
              OR lower(coalesce(c.ordercategoryname, '')) LIKE '%antibiotic%'
              OR lower(coalesce(c.ordercategoryname, '')) LIKE '%drip%'
            THEN 1 ELSE 0
        END AS is_med_order_component,
        CASE
            WHEN c.itemid IN (221662, 221289, 229617, 221906, 221749, 229632, 229631, 229630, 222315)
            THEN 1 ELSE 0
        END AS is_pressor_order_component
    FROM order_component_candidates c
)
SELECT
    stay_id,
    order_key,
    itemid,
    max(is_med_order_component)::int AS is_med_order_component,
    max(is_pressor_order_component)::int AS is_pressor_order_component
FROM component_rows
GROUP BY stay_id, order_key, itemid;

CREATE INDEX csa_aki_deresus_p05r3_inputevent_order_components_idx
    ON work.csa_aki_deresus_p05r3_inputevent_order_components(stay_id, order_key);

CREATE TABLE work.csa_aki_deresus_p05r3_order_link_flags AS
SELECT
    r.relevant_inputevent_id,
    coalesce(bool_or(c.itemid <> r.itemid AND c.is_med_order_component = 1), false) AS linked_to_med_order,
    coalesce(bool_or(c.is_pressor_order_component = 1), false) AS linked_to_pressor_order
FROM work.csa_aki_deresus_p05r3_relevant_order_keys r
LEFT JOIN work.csa_aki_deresus_p05r3_inputevent_order_components c
  ON c.stay_id = r.stay_id
 AND c.order_key = r.order_key
GROUP BY r.relevant_inputevent_id;

CREATE INDEX csa_aki_deresus_p05r3_order_link_flags_idx
    ON work.csa_aki_deresus_p05r3_order_link_flags(relevant_inputevent_id);

CREATE TABLE work.csa_aki_deresus_p05r3_trial_inputevents AS
WITH raw AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.subject_id,
        e.hadm_id,
        e.stay_id,
        e.decision_hour_after_aki,
        e.decision_time,
        ie.relevant_inputevent_id,
        ie.itemid,
        ie.label,
        ie.category,
        ie.unitname,
        ie.amountuom_lower,
        ie.orderid,
        ie.linkorderid,
        ie.ordercategoryname,
        ie.secondaryordercategoryname,
        ie.ordercomponenttypedescription,
        ie.ordercategorydescription,
        ie.rate,
        ie.rateuom,
        coalesce(flags.linked_to_med_order, false) AS linked_to_med_order,
        coalesce(flags.linked_to_pressor_order, false) AS linked_to_pressor_order,
        ie.starttime,
        ie.endtime,
        ie.amount,
        work.csa_aki_deresus_p05r3_fluid_phenotype(
            ie.itemid,
            ie.label,
            ie.category,
            ie.amountuom_lower,
            ie.ordercategoryname,
            ie.secondaryordercategoryname,
            ie.ordercomponenttypedescription,
            coalesce(flags.linked_to_med_order, false)
        ) AS fluid_phenotype,
	        greatest(ie.starttime, e.decision_time) AS rescue_fluid_starttime,
	        greatest(ie.starttime, e.decision_time) AS clipped_start,
	        least(ie.endtime, e.decision_time + interval '6 hours') AS clipped_end
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    JOIN work.csa_aki_deresus_p05r3_relevant_inputevents ie
      ON ie.stay_id = e.stay_id
     AND ie.starttime < e.decision_time + interval '6 hours'
     AND ie.endtime > e.decision_time
    LEFT JOIN work.csa_aki_deresus_p05r3_order_link_flags flags
      ON flags.relevant_inputevent_id = ie.relevant_inputevent_id
), allocated AS (
    SELECT
        raw.*,
        CASE
            WHEN endtime > starttime THEN
                (CASE WHEN amountuom_lower = 'l' THEN amount * 1000 ELSE amount END)
                * extract(epoch FROM (clipped_end - clipped_start))
                / nullif(extract(epoch FROM (endtime - starttime)), 0)
            WHEN starttime >= decision_time AND starttime < decision_time + interval '6 hours' THEN
                CASE WHEN amountuom_lower = 'l' THEN amount * 1000 ELSE amount END
            ELSE 0
        END::numeric AS overlap_amount_ml
    FROM raw
    WHERE clipped_end > clipped_start
), rescue_map AS (
    SELECT
        a.*,
        rm.pre_fluid_map_n,
        rm.pre_fluid_map_min,
        rm.pre_fluid_map_mean,
        rm.pre_fluid_map_lt60_count,
        CASE
            WHEN rm.pre_fluid_map_mean < 65 OR coalesce(rm.pre_fluid_map_lt60_count, 0) > 0
            THEN 1 ELSE 0
        END AS fluid_rescue_trigger
    FROM allocated a
    LEFT JOIN LATERAL (
        SELECT
            count(*)::int AS pre_fluid_map_n,
            min(coalesce(v.mbp, v.mbp_ni))::numeric AS pre_fluid_map_min,
            avg(coalesce(v.mbp, v.mbp_ni))::numeric AS pre_fluid_map_mean,
            count(*) FILTER (WHERE coalesce(v.mbp, v.mbp_ni) < 60)::int AS pre_fluid_map_lt60_count
        FROM :"derived_schema".vitalsign v
        WHERE v.stay_id = a.stay_id
          AND v.charttime > a.rescue_fluid_starttime - interval '1 hour'
          AND v.charttime < a.rescue_fluid_starttime
          AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200
    ) rm ON true
)
SELECT
    *,
    CASE WHEN fluid_phenotype LIKE 'primary_selected_resuscitation%' THEN 1 ELSE 0 END AS primary_selected_resuscitation_fluid,
    CASE WHEN fluid_phenotype LIKE 'primary_selected_resuscitation%' THEN 1 ELSE 0 END AS selected_resuscitation_fluid,
    CASE WHEN fluid_phenotype = 'excluded_medication_carrier_or_diluent' THEN 1 ELSE 0 END AS carrier_or_diluent_fluid,
    CASE WHEN fluid_phenotype = 'albumin_25_sensitivity' THEN 1 ELSE 0 END AS albumin_25_sensitivity_fluid,
    CASE WHEN fluid_phenotype = 'excluded_or_crystalloid_sensitivity' THEN 1 ELSE 0 END AS or_crystalloid_sensitivity_fluid,
    CASE
        WHEN fluid_phenotype LIKE 'primary_selected_resuscitation%' AND fluid_rescue_trigger = 1
        THEN overlap_amount_ml ELSE 0
    END::numeric AS rescue_primary_selected_fluid_ml,
    CASE
        WHEN fluid_phenotype LIKE 'primary_selected_resuscitation%' AND coalesce(fluid_rescue_trigger, 0) = 0
        THEN overlap_amount_ml ELSE 0
    END::numeric AS nonrescue_primary_selected_fluid_ml,
    CASE
        WHEN fluid_phenotype LIKE 'primary_selected_resuscitation%' AND fluid_rescue_trigger = 1
        THEN overlap_amount_ml ELSE 0
    END::numeric AS rescue_selected_fluid_ml,
    CASE
        WHEN fluid_phenotype LIKE 'primary_selected_resuscitation%' AND coalesce(fluid_rescue_trigger, 0) = 0
        THEN overlap_amount_ml ELSE 0
    END::numeric AS nonrescue_selected_fluid_ml,
    CASE WHEN fluid_phenotype = 'excluded_medication_carrier_or_diluent' THEN overlap_amount_ml ELSE 0 END::numeric AS carrier_or_diluent_fluid_ml,
    CASE WHEN fluid_phenotype = 'albumin_25_sensitivity' THEN overlap_amount_ml ELSE 0 END::numeric AS albumin_25_sensitivity_fluid_ml,
    CASE WHEN fluid_phenotype = 'excluded_or_crystalloid_sensitivity' THEN overlap_amount_ml ELSE 0 END::numeric AS or_crystalloid_sensitivity_fluid_ml
FROM rescue_map;

CREATE INDEX csa_aki_deresus_p05r3_trial_inputevents_idx
    ON work.csa_aki_deresus_p05r3_trial_inputevents(trial_row_id, itemid, starttime);

CREATE TABLE work.csa_aki_deresus_p05r3_future_fluid_by_trial AS
SELECT
    e.trial_row_id,
    e.trial_id,
    coalesce(sum(i.overlap_amount_ml) FILTER (WHERE i.primary_selected_resuscitation_fluid = 1), 0)::numeric AS primary_selected_fluid_ml_0_6,
    coalesce(sum(i.nonrescue_primary_selected_fluid_ml), 0)::numeric AS nonrescue_primary_selected_fluid_ml_0_6,
    coalesce(sum(i.rescue_primary_selected_fluid_ml), 0)::numeric AS rescue_primary_selected_fluid_ml_0_6,
    coalesce(count(*) FILTER (WHERE i.primary_selected_resuscitation_fluid = 1), 0)::int AS primary_selected_fluid_records_0_6,
    coalesce(count(*) FILTER (WHERE i.primary_selected_resuscitation_fluid = 1 AND i.fluid_rescue_trigger = 1), 0)::int AS rescue_primary_selected_fluid_records_0_6,
    coalesce(sum(i.overlap_amount_ml) FILTER (WHERE i.primary_selected_resuscitation_fluid = 1), 0)::numeric AS selected_fluid_ml_0_6,
    coalesce(sum(i.nonrescue_primary_selected_fluid_ml), 0)::numeric AS nonrescue_selected_fluid_ml_0_6,
    coalesce(sum(i.rescue_primary_selected_fluid_ml), 0)::numeric AS rescue_selected_fluid_ml_0_6,
    coalesce(count(*) FILTER (WHERE i.primary_selected_resuscitation_fluid = 1), 0)::int AS selected_fluid_records_0_6,
    coalesce(count(*) FILTER (WHERE i.primary_selected_resuscitation_fluid = 1 AND i.fluid_rescue_trigger = 1), 0)::int AS rescue_selected_fluid_records_0_6,
    coalesce(sum(i.carrier_or_diluent_fluid_ml), 0)::numeric AS carrier_or_diluent_fluid_ml_0_6,
    coalesce(sum(i.albumin_25_sensitivity_fluid_ml), 0)::numeric AS albumin_25_sensitivity_fluid_ml_0_6,
    coalesce(sum(i.or_crystalloid_sensitivity_fluid_ml), 0)::numeric AS or_crystalloid_sensitivity_fluid_ml_0_6
FROM work.csa_aki_deresus_p05r3_eligible_trials e
LEFT JOIN work.csa_aki_deresus_p05r3_trial_inputevents i USING (trial_row_id)
GROUP BY e.trial_row_id, e.trial_id;

CREATE TABLE work.csa_aki_deresus_p05r3_future_pressor_path AS
WITH offsets AS (
    SELECT generate_series(1, 6) AS future_hour
), snapshots AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        e.decision_neq_dose,
        o.future_hour,
        e.decision_time + (o.future_hour || ' hours')::interval AS snapshot_time,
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
    trial_row_id,
    trial_id,
    stay_id,
    max(neq_dose_at_hour) FILTER (WHERE future_hour = 6) AS h6_neq_dose,
    max(neq_dose_at_hour / nullif(decision_neq_dose, 0)) FILTER (WHERE future_hour = 6) AS h6_dose_ratio,
    min(CASE WHEN neq_dose_at_hour >= decision_neq_dose * 0.75 THEN 1 ELSE 0 END)::int AS maintained_ge75_all_h1_6,
    max(CASE WHEN future_hour = 6 AND (neq_dose_at_hour IS NULL OR neq_dose_at_hour <= decision_neq_dose * 0.50) THEN 1 ELSE 0 END)::int AS h6_off_or_le50,
    count(*) FILTER (WHERE neq_dose_at_hour IS NOT NULL AND neq_dose_at_hour > 0)::int AS active_snapshot_count_h1_6
FROM snapshots
GROUP BY trial_row_id, trial_id, stay_id;

CREATE TABLE work.csa_aki_deresus_p05r3_pressor_escalation AS
WITH thresholded AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        e.decision_time,
        e.decision_neq_dose,
        greatest(e.decision_neq_dose * 1.25, e.decision_neq_dose + 0.02)::numeric AS prohibited_escalation_threshold_dose
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
), major_segments AS (
    SELECT
        t.*,
        greatest(ne.starttime, t.decision_time) AS candidate_escalation_time,
        ne.neq_dose
    FROM thresholded t
    JOIN work.csa_aki_deresus_p05r3_neq_intervals ne
      ON ne.stay_id = t.stay_id
     AND ne.starttime < t.decision_time + interval '6 hours'
     AND ne.endtime > t.decision_time
     AND ne.neq_dose >= t.decision_neq_dose * 1.25
     AND ne.neq_dose - t.decision_neq_dose >= 0.02
), first_major AS (
    SELECT
        trial_row_id,
        trial_id,
        stay_id,
        decision_time,
        decision_neq_dose,
        prohibited_escalation_threshold_dose,
        min(candidate_escalation_time) AS first_prohibited_escalation_time,
        max(neq_dose) AS max_major_escalation_dose
    FROM major_segments
    GROUP BY trial_row_id, trial_id, stay_id, decision_time, decision_neq_dose, prohibited_escalation_threshold_dose
), rescue AS (
    SELECT
        pe.*,
        rm.pre_escalation_map_n,
        rm.pre_escalation_map_min,
        rm.pre_escalation_map_mean,
        rm.pre_escalation_map_lt60_count,
        CASE
            WHEN rm.pre_escalation_map_mean < 65 OR coalesce(rm.pre_escalation_map_lt60_count, 0) > 0
            THEN 1 ELSE 0
        END AS pre_escalation_rescue_trigger
    FROM first_major pe
    LEFT JOIN LATERAL (
        SELECT
            count(*)::int AS pre_escalation_map_n,
            min(coalesce(v.mbp, v.mbp_ni))::numeric AS pre_escalation_map_min,
            avg(coalesce(v.mbp, v.mbp_ni))::numeric AS pre_escalation_map_mean,
            count(*) FILTER (WHERE coalesce(v.mbp, v.mbp_ni) < 60)::int AS pre_escalation_map_lt60_count
        FROM :"derived_schema".vitalsign v
        WHERE v.stay_id = pe.stay_id
          AND v.charttime > pe.first_prohibited_escalation_time - interval '1 hour'
          AND v.charttime < pe.first_prohibited_escalation_time
          AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200
    ) rm ON true
)
SELECT
    e.trial_row_id,
    e.trial_id,
    e.stay_id,
    r.first_prohibited_escalation_time,
    r.prohibited_escalation_threshold_dose,
    r.max_major_escalation_dose,
    r.pre_escalation_map_n,
    r.pre_escalation_map_min,
    r.pre_escalation_map_mean,
    r.pre_escalation_map_lt60_count,
    CASE WHEN r.first_prohibited_escalation_time IS NOT NULL THEN 1 ELSE 0 END AS major_escalation,
    coalesce(r.pre_escalation_rescue_trigger, 0) AS rescued_major_escalation,
    CASE
        WHEN r.first_prohibited_escalation_time IS NOT NULL
         AND coalesce(r.pre_escalation_rescue_trigger, 0) = 0
        THEN 1 ELSE 0
    END AS unrescued_major_escalation
FROM work.csa_aki_deresus_p05r3_eligible_trials e
LEFT JOIN rescue r USING (trial_row_id, trial_id, stay_id);

CREATE TABLE work.csa_aki_deresus_p05r3_major_rescue_events AS
WITH blood_product_rows AS (
    SELECT
        trial_row_id,
        trial_id,
        stay_id,
        clipped_start,
        clipped_end,
        relevant_inputevent_id,
        overlap_amount_ml,
        extract(epoch FROM (clipped_end - clipped_start))::numeric AS overlap_seconds
    FROM work.csa_aki_deresus_p05r3_trial_inputevents
    WHERE fluid_phenotype = 'excluded_blood_product'
      AND overlap_amount_ml > 0
), blood_product_cumulative AS (
    SELECT
        *,
        coalesce(sum(overlap_amount_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY clipped_start, relevant_inputevent_id
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ), 0)::numeric AS prior_cumulative_blood_product_ml,
        sum(overlap_amount_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY clipped_start, relevant_inputevent_id
            ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
        ) AS cumulative_blood_product_ml
    FROM blood_product_rows
), blood_product_crossing AS (
    SELECT
        *,
        CASE
            WHEN prior_cumulative_blood_product_ml < 500
             AND cumulative_blood_product_ml >= 500
            THEN
                least(extract(epoch FROM (clipped_end - clipped_start))::numeric,
                      greatest(0::numeric,
                               (500 - prior_cumulative_blood_product_ml)
                               * extract(epoch FROM (clipped_end - clipped_start))::numeric
                               / nullif(overlap_amount_ml, 0)))
        END AS blood_product_seconds_to_threshold
    FROM blood_product_cumulative
), blood_product AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        coalesce(sum(b.overlap_amount_ml), 0)::numeric AS blood_product_ml_0_6,
        min(b.clipped_start + (b.blood_product_seconds_to_threshold::double precision * interval '1 second'))
            FILTER (WHERE b.blood_product_seconds_to_threshold IS NOT NULL)
            AS first_blood_product_crossing_time_0_6h
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    LEFT JOIN blood_product_crossing b USING (trial_row_id, trial_id, stay_id)
    GROUP BY e.trial_row_id, e.trial_id, e.stay_id
), chest_output_rows AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        o.charttime AS chest_output_time,
        o.itemid,
        coalesce(o.value, 0)::numeric AS chest_output_ml
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    JOIN :"icu_schema".outputevents o
      ON o.stay_id = e.stay_id
     AND o.charttime > e.decision_time
     AND o.charttime <= e.decision_time + interval '6 hours'
     AND o.itemid IN (226588, 226589, 229413, 229414, 226592)
     AND coalesce(o.value, 0) > 0
), chest_output_cumulative AS (
    SELECT
        *,
        sum(chest_output_ml) OVER (
            PARTITION BY trial_row_id
            ORDER BY chest_output_time, itemid
            ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
        ) AS cumulative_chest_output_ml
    FROM chest_output_rows
), chest_output AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        coalesce(sum(c.chest_output_ml), 0)::numeric AS chest_output_ml_0_6,
        min(c.chest_output_time) FILTER (WHERE c.cumulative_chest_output_ml >= 500) AS first_chest_output_crossing_time_0_6h
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    LEFT JOIN chest_output_cumulative c USING (trial_row_id, trial_id, stay_id)
    GROUP BY e.trial_row_id, e.trial_id, e.stay_id
), new_mcs AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        min(p.starttime) AS first_new_mcs_time_0_6h
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    JOIN :"icu_schema".procedureevents p
      ON p.stay_id = e.stay_id
     AND p.starttime > e.decision_time
     AND p.starttime <= e.decision_time + interval '6 hours'
    JOIN :"icu_schema".d_items di
      ON di.itemid = p.itemid
    WHERE lower(coalesce(di.label, '') || ' ' || coalesce(di.category, '')) ~
          '(ecmo|iabp|impella|ventricular assist|vad|centrimag|balloon pump)'
    GROUP BY e.trial_row_id, e.trial_id, e.stay_id
), chest_reexploration AS (
    SELECT
        e.trial_row_id,
        e.trial_id,
        e.stay_id,
        min(c.charttime) AS first_chest_reexploration_time_0_6h
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    JOIN :"icu_schema".chartevents c
      ON c.stay_id = e.stay_id
     AND c.charttime > e.decision_time
     AND c.charttime <= e.decision_time + interval '6 hours'
     AND c.itemid = 225467
    JOIN :"icu_schema".d_items di
      ON di.itemid = c.itemid
    WHERE lower(coalesce(di.label, '')) = 'chest opened'
    GROUP BY e.trial_row_id, e.trial_id, e.stay_id
)
SELECT
    e.trial_row_id,
    e.trial_id,
    e.stay_id,
    CASE WHEN bp.first_blood_product_crossing_time_0_6h IS NOT NULL THEN 1 ELSE 0 END AS major_blood_product_rescue,
    coalesce(bp.blood_product_ml_0_6, 0)::numeric AS blood_product_ml_0_6,
    bp.first_blood_product_crossing_time_0_6h,
    CASE WHEN co.first_chest_output_crossing_time_0_6h IS NOT NULL THEN 1 ELSE 0 END AS broad_chest_output_rescue_ge500ml_6h,
    coalesce(co.chest_output_ml_0_6, 0)::numeric AS chest_output_ml_0_6,
    co.first_chest_output_crossing_time_0_6h,
    CASE WHEN nm.first_new_mcs_time_0_6h IS NOT NULL THEN 1 ELSE 0 END AS new_mcs_rescue,
    nm.first_new_mcs_time_0_6h,
    CASE WHEN cr.first_chest_reexploration_time_0_6h IS NOT NULL THEN 1 ELSE 0 END AS chest_reexploration_rescue,
    cr.first_chest_reexploration_time_0_6h,
    NULLIF(
        least(
            coalesce(bp.first_blood_product_crossing_time_0_6h, 'infinity'::timestamp),
            coalesce(nm.first_new_mcs_time_0_6h, 'infinity'::timestamp),
            coalesce(cr.first_chest_reexploration_time_0_6h, 'infinity'::timestamp)
        ),
        'infinity'::timestamp
    ) AS first_primary_major_rescue_time_0_6h,
    NULLIF(
        least(
            coalesce(bp.first_blood_product_crossing_time_0_6h, 'infinity'::timestamp),
            coalesce(co.first_chest_output_crossing_time_0_6h, 'infinity'::timestamp),
            coalesce(nm.first_new_mcs_time_0_6h, 'infinity'::timestamp),
            coalesce(cr.first_chest_reexploration_time_0_6h, 'infinity'::timestamp)
        ),
        'infinity'::timestamp
    ) AS first_broad_major_rescue_time_0_6h,
    CASE
        WHEN bp.first_blood_product_crossing_time_0_6h IS NOT NULL
          OR nm.first_new_mcs_time_0_6h IS NOT NULL
          OR cr.first_chest_reexploration_time_0_6h IS NOT NULL
        THEN 1 ELSE 0
    END AS primary_major_rescue_during_grace,
    CASE
        WHEN bp.first_blood_product_crossing_time_0_6h IS NOT NULL
          OR co.first_chest_output_crossing_time_0_6h IS NOT NULL
          OR nm.first_new_mcs_time_0_6h IS NOT NULL
          OR cr.first_chest_reexploration_time_0_6h IS NOT NULL
        THEN 1 ELSE 0
    END AS broad_major_rescue_during_grace,
    CASE
        WHEN bp.first_blood_product_crossing_time_0_6h IS NOT NULL
          OR nm.first_new_mcs_time_0_6h IS NOT NULL
          OR cr.first_chest_reexploration_time_0_6h IS NOT NULL
        THEN 1 ELSE 0
    END AS major_rescue_during_grace
FROM work.csa_aki_deresus_p05r3_eligible_trials e
LEFT JOIN blood_product bp USING (trial_row_id, trial_id, stay_id)
LEFT JOIN chest_output co USING (trial_row_id, trial_id, stay_id)
LEFT JOIN new_mcs nm USING (trial_row_id, trial_id, stay_id)
LEFT JOIN chest_reexploration cr USING (trial_row_id, trial_id, stay_id);

CREATE INDEX csa_aki_deresus_p05r3_major_rescue_events_idx
    ON work.csa_aki_deresus_p05r3_major_rescue_events(trial_row_id, stay_id);

CREATE TABLE work.csa_aki_deresus_p05r3_trial_event_times AS
WITH stage2 AS (
    SELECT
        e.trial_row_id,
        min(s.charttime) AS first_stage2plus_time_7d
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    LEFT JOIN work.csa_vaso_tte_scr_sequence s
      ON s.stay_id = e.stay_id
     AND s.charttime > e.decision_time
     AND s.charttime <= e.decision_time + interval '7 days'
     AND s.fixed_reference_stage >= 2
    GROUP BY e.trial_row_id
), rrt AS (
    SELECT
        e.trial_row_id,
        min(r.rrt_time) AS first_rrt_time_7d
    FROM work.csa_aki_deresus_p05r3_eligible_trials e
    LEFT JOIN work.csa_vaso_tte_rrt_events_admission_hourly r
      ON r.index_stay_id = e.stay_id
     AND r.rrt_time > e.decision_time
     AND r.rrt_time <= e.decision_time + interval '7 days'
    GROUP BY e.trial_row_id
)
SELECT
    e.trial_row_id,
    e.trial_id,
    e.stay_id,
    s.first_stage2plus_time_7d,
    r.first_rrt_time_7d,
    CASE
        WHEN e.deathtime > e.decision_time AND e.deathtime <= e.decision_time + interval '7 days'
        THEN e.deathtime END AS death_time_7d,
    CASE
        WHEN e.dischtime > e.decision_time
         AND e.dischtime <= e.decision_time + interval '7 days'
         AND (e.deathtime IS NULL OR e.deathtime > e.dischtime)
        THEN e.dischtime END AS alive_discharge_time_7d,
    CASE
        WHEN e.outtime > e.decision_time
         AND e.outtime <= e.decision_time + interval '6 hours'
        THEN e.outtime END AS icu_discharge_time_0_6,
    NULLIF(
        least(
            coalesce(s.first_stage2plus_time_7d, 'infinity'::timestamp),
            coalesce(r.first_rrt_time_7d, 'infinity'::timestamp)
        ),
        'infinity'::timestamp
    ) AS first_primary_renal_event_time_7d,
    NULLIF(
        least(
            coalesce(s.first_stage2plus_time_7d, 'infinity'::timestamp),
            coalesce(r.first_rrt_time_7d, 'infinity'::timestamp),
            coalesce(e.deathtime, 'infinity'::timestamp),
            coalesce(e.outtime, 'infinity'::timestamp)
        ),
        'infinity'::timestamp
    ) AS first_grace_terminal_candidate_time
FROM work.csa_aki_deresus_p05r3_eligible_trials e
LEFT JOIN stage2 s USING (trial_row_id)
LEFT JOIN rrt r USING (trial_row_id);

CREATE TABLE work.csa_aki_deresus_p05r3_trial_strategy_classification AS
SELECT
    e.trial_row_id,
    e.trial_id,
    e.subject_id,
    e.hadm_id,
    e.stay_id,
    e.aki_onset_time,
    e.decision_hour_after_aki,
    e.decision_time,
    e.decision_neq_dose,
    e.map_min_prev1h,
    e.map_mean_prev1h,
    e.active_mcs_at_decision,
    e.active_non_iabp_mcs_at_decision,
    e.active_iabp_at_decision,
    fp.h6_neq_dose,
    fp.h6_dose_ratio,
	    fp.maintained_ge75_all_h1_6,
	    fp.h6_off_or_le50,
	    fp.active_snapshot_count_h1_6,
	    fl.primary_selected_fluid_ml_0_6,
	    fl.nonrescue_primary_selected_fluid_ml_0_6,
	    fl.rescue_primary_selected_fluid_ml_0_6,
	    fl.primary_selected_fluid_records_0_6,
	    fl.rescue_primary_selected_fluid_records_0_6,
	    fl.selected_fluid_ml_0_6,
	    fl.nonrescue_selected_fluid_ml_0_6,
	    fl.rescue_selected_fluid_ml_0_6,
	    fl.selected_fluid_records_0_6,
	    fl.rescue_selected_fluid_records_0_6,
	    fl.carrier_or_diluent_fluid_ml_0_6,
	    fl.albumin_25_sensitivity_fluid_ml_0_6,
	    fl.or_crystalloid_sensitivity_fluid_ml_0_6,
    pe.major_escalation,
    pe.rescued_major_escalation,
    pe.unrescued_major_escalation,
    pe.first_prohibited_escalation_time,
    ev.first_stage2plus_time_7d,
    ev.first_rrt_time_7d,
    ev.death_time_7d,
    ev.alive_discharge_time_7d,
    mr.major_blood_product_rescue,
    mr.blood_product_ml_0_6,
    mr.first_blood_product_crossing_time_0_6h,
    mr.broad_chest_output_rescue_ge500ml_6h,
    mr.chest_output_ml_0_6,
    mr.first_chest_output_crossing_time_0_6h,
    mr.new_mcs_rescue,
    mr.first_new_mcs_time_0_6h,
    mr.chest_reexploration_rescue,
    mr.first_chest_reexploration_time_0_6h,
    mr.first_primary_major_rescue_time_0_6h,
    mr.first_broad_major_rescue_time_0_6h,
    mr.first_primary_major_rescue_time_0_6h AS first_intercurrent_event_time_0_6h,
    mr.primary_major_rescue_during_grace,
    mr.broad_major_rescue_during_grace,
    mr.major_rescue_during_grace,
    CASE
        WHEN ev.first_primary_renal_event_time_7d > e.decision_time
         AND ev.first_primary_renal_event_time_7d <= e.decision_time + interval '6 hours'
        THEN 1
        WHEN ev.death_time_7d > e.decision_time
         AND ev.death_time_7d <= e.decision_time + interval '6 hours'
        THEN 1
        WHEN ev.icu_discharge_time_0_6 > e.decision_time
         AND ev.icu_discharge_time_0_6 <= e.decision_time + interval '6 hours'
        THEN 1
        ELSE 0
    END AS event_or_observation_end_during_grace,
    CASE
        WHEN mr.major_rescue_during_grace = 1 THEN 1
        WHEN ev.first_primary_renal_event_time_7d > e.decision_time
         AND ev.first_primary_renal_event_time_7d <= e.decision_time + interval '6 hours'
        THEN 1
        WHEN ev.death_time_7d > e.decision_time
         AND ev.death_time_7d <= e.decision_time + interval '6 hours'
        THEN 1
        WHEN ev.icu_discharge_time_0_6 > e.decision_time
         AND ev.icu_discharge_time_0_6 <= e.decision_time + interval '6 hours'
        THEN 1
        ELSE 0
    END AS terminal_or_major_rescue_during_grace,
	    CASE WHEN fp.h6_off_or_le50 = 1 AND fl.nonrescue_primary_selected_fluid_ml_0_6 <= 250 THEN 1 ELSE 0 END AS a_transition_lowfluid_le250,
	    CASE WHEN fp.h6_off_or_le50 = 1 AND fl.nonrescue_primary_selected_fluid_ml_0_6 <= 500 THEN 1 ELSE 0 END AS a_transition_lowfluid_le500,
	    CASE WHEN fp.h6_off_or_le50 = 1 AND fl.nonrescue_primary_selected_fluid_ml_0_6 <= 250 AND pe.unrescued_major_escalation = 0 THEN 1 ELSE 0 END AS a_clean_transition_lowfluid_le250,
	    CASE WHEN fp.h6_off_or_le50 = 1 AND fl.nonrescue_primary_selected_fluid_ml_0_6 <= 500 AND pe.unrescued_major_escalation = 0 THEN 1 ELSE 0 END AS a_clean_transition_lowfluid_le500,
	    CASE WHEN fp.maintained_ge75_all_h1_6 = 1 THEN 1 ELSE 0 END AS b_defer_anyfluid_raw,
	    CASE WHEN fp.maintained_ge75_all_h1_6 = 1 AND pe.unrescued_major_escalation = 0 THEN 1 ELSE 0 END AS b_clean_maintenance_anyfluid,
	    CASE WHEN fp.maintained_ge75_all_h1_6 = 1 AND fl.nonrescue_primary_selected_fluid_ml_0_6 > 250 THEN 1 ELSE 0 END AS b_highfluid_gt250_raw,
	    CASE WHEN fp.maintained_ge75_all_h1_6 = 1 AND fl.nonrescue_primary_selected_fluid_ml_0_6 > 500 THEN 1 ELSE 0 END AS b_highfluid_gt500_raw,
	    CASE WHEN fp.maintained_ge75_all_h1_6 = 1 AND fl.nonrescue_primary_selected_fluid_ml_0_6 > 250 AND pe.unrescued_major_escalation = 0 THEN 1 ELSE 0 END AS b_clean_highfluid_gt250,
	    CASE WHEN fp.maintained_ge75_all_h1_6 = 1 AND fl.nonrescue_primary_selected_fluid_ml_0_6 > 500 AND pe.unrescued_major_escalation = 0 THEN 1 ELSE 0 END AS b_clean_highfluid_gt500,
    CASE
        WHEN ev.first_primary_renal_event_time_7d IS NOT NULL THEN 1 ELSE 0
    END AS primary_renal_progression_7d,
    CASE WHEN ev.first_rrt_time_7d IS NOT NULL THEN 1 ELSE 0 END AS new_rrt_7d,
    CASE WHEN ev.death_time_7d IS NOT NULL THEN 1 ELSE 0 END AS in_hospital_death_7d
FROM work.csa_aki_deresus_p05r3_eligible_trials e
JOIN work.csa_aki_deresus_p05r3_future_pressor_path fp USING (trial_row_id, trial_id, stay_id)
JOIN work.csa_aki_deresus_p05r3_future_fluid_by_trial fl USING (trial_row_id, trial_id)
JOIN work.csa_aki_deresus_p05r3_pressor_escalation pe USING (trial_row_id, trial_id, stay_id)
JOIN work.csa_aki_deresus_p05r3_major_rescue_events mr USING (trial_row_id, trial_id, stay_id)
JOIN work.csa_aki_deresus_p05r3_trial_event_times ev USING (trial_row_id, trial_id, stay_id);

CREATE INDEX csa_aki_deresus_p05r3_trial_strategy_classification_idx
    ON work.csa_aki_deresus_p05r3_trial_strategy_classification(trial_row_id, stay_id, decision_hour_after_aki);

CREATE TABLE work.csa_aki_deresus_p05r3_fresh_cohort_flow AS
SELECT *
FROM (VALUES
    (1, 'stage1_csa_aki_candidates_from_v3_1', (SELECT count(*)::bigint FROM work.csa_vaso_tte_scr_aki_onset WHERE primary_csa_attribution_72h_flag = 1 AND onset_aki_stage = 1)),
    (2, 'aki_onset_hourly_decisions_0_12_before_phase05r3_eligibility', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_decision_eligibility)),
    (3, 'aki_onset_hourly_decision_patients_0_12_before_phase05r3_eligibility', (SELECT count(DISTINCT stay_id)::bigint FROM work.csa_aki_deresus_p05r3_decision_eligibility)),
    (4, 'active_lowdose_established_support_map_stable_eligible_rows', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_eligible_trials)),
    (5, 'eligible_patients', (SELECT count(DISTINCT stay_id)::bigint FROM work.csa_aki_deresus_p05r3_eligible_trials)),
    (6, 'terminal_or_observation_end_during_grace_rows', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE event_or_observation_end_during_grace = 1)),
    (7, 'primary_major_rescue_common_safety_branch_rows', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE primary_major_rescue_during_grace = 1)),
    (8, 'broad_major_rescue_including_chest_output_rows', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE broad_major_rescue_during_grace = 1)),
    (9, 'a250_clean_terminal_excluded_rows', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE event_or_observation_end_during_grace = 0 AND a_clean_transition_lowfluid_le250 = 1)),
    (10, 'b_clean_terminal_excluded_rows', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE event_or_observation_end_during_grace = 0 AND b_clean_maintenance_anyfluid = 1)),
    (11, 'a250_clean_terminal_primary_rescue_excluded_rows', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE event_or_observation_end_during_grace = 0 AND primary_major_rescue_during_grace = 0 AND a_clean_transition_lowfluid_le250 = 1)),
    (12, 'b_clean_terminal_primary_rescue_excluded_rows', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE event_or_observation_end_during_grace = 0 AND primary_major_rescue_during_grace = 0 AND b_clean_maintenance_anyfluid = 1))
) AS v(step_order, metric, n);

CREATE TABLE work.csa_aki_deresus_p05r3_fluid_item_ledger AS
SELECT
    itemid,
    label,
    category,
    unitname,
    ordercategoryname,
    secondaryordercategoryname,
    ordercomponenttypedescription,
    linked_to_med_order,
    linked_to_pressor_order,
    fluid_phenotype,
    primary_selected_resuscitation_fluid,
    carrier_or_diluent_fluid,
    albumin_25_sensitivity_fluid,
    or_crystalloid_sensitivity_fluid,
    count(*)::bigint AS inputevent_trial_records,
    count(DISTINCT trial_row_id)::bigint AS trial_rows_exposed,
    count(DISTINCT stay_id)::bigint AS patients_exposed,
    sum(overlap_amount_ml)::numeric AS overlap_amount_ml,
    sum(nonrescue_primary_selected_fluid_ml)::numeric AS nonrescue_primary_selected_fluid_ml,
    sum(rescue_primary_selected_fluid_ml)::numeric AS rescue_primary_selected_fluid_ml,
    sum(carrier_or_diluent_fluid_ml)::numeric AS carrier_or_diluent_fluid_ml,
    sum(albumin_25_sensitivity_fluid_ml)::numeric AS albumin_25_sensitivity_fluid_ml,
    sum(or_crystalloid_sensitivity_fluid_ml)::numeric AS or_crystalloid_sensitivity_fluid_ml
FROM work.csa_aki_deresus_p05r3_trial_inputevents
GROUP BY itemid, label, category, unitname, ordercategoryname, secondaryordercategoryname,
         ordercomponenttypedescription, linked_to_med_order, linked_to_pressor_order,
         fluid_phenotype, primary_selected_resuscitation_fluid, carrier_or_diluent_fluid,
         albumin_25_sensitivity_fluid, or_crystalloid_sensitivity_fluid
ORDER BY primary_selected_resuscitation_fluid DESC, overlap_amount_ml DESC NULLS LAST;

CREATE TABLE work.csa_aki_deresus_p05r3_fluid_phenotype_summary AS
SELECT
    fluid_phenotype,
    primary_selected_resuscitation_fluid,
    carrier_or_diluent_fluid,
    albumin_25_sensitivity_fluid,
    or_crystalloid_sensitivity_fluid,
    count(*)::bigint AS inputevent_trial_records,
    count(DISTINCT trial_row_id)::bigint AS trial_rows_exposed,
    count(DISTINCT stay_id)::bigint AS patients_exposed,
    sum(overlap_amount_ml)::numeric AS overlap_amount_ml,
    sum(nonrescue_primary_selected_fluid_ml)::numeric AS nonrescue_primary_selected_fluid_ml,
    sum(rescue_primary_selected_fluid_ml)::numeric AS rescue_primary_selected_fluid_ml,
    sum(carrier_or_diluent_fluid_ml)::numeric AS carrier_or_diluent_fluid_ml,
    sum(albumin_25_sensitivity_fluid_ml)::numeric AS albumin_25_sensitivity_fluid_ml,
    sum(or_crystalloid_sensitivity_fluid_ml)::numeric AS or_crystalloid_sensitivity_fluid_ml
FROM work.csa_aki_deresus_p05r3_trial_inputevents
GROUP BY fluid_phenotype, primary_selected_resuscitation_fluid, carrier_or_diluent_fluid,
         albumin_25_sensitivity_fluid, or_crystalloid_sensitivity_fluid
ORDER BY primary_selected_resuscitation_fluid DESC, overlap_amount_ml DESC NULLS LAST;

CREATE TABLE work.csa_aki_deresus_p05r3_fluid_category_summary AS
SELECT * FROM work.csa_aki_deresus_p05r3_fluid_phenotype_summary;

CREATE TABLE work.csa_aki_deresus_p05r3_carrier_fluid_audit AS
SELECT *
FROM (VALUES
    ('carrier_or_diluent_all', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE carrier_or_diluent_fluid = 1), (SELECT count(DISTINCT trial_row_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE carrier_or_diluent_fluid = 1), (SELECT count(DISTINCT stay_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE carrier_or_diluent_fluid = 1), (SELECT coalesce(sum(overlap_amount_ml), 0)::numeric FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE carrier_or_diluent_fluid = 1)),
    ('carrier_linked_to_pressor', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE carrier_or_diluent_fluid = 1 AND linked_to_pressor_order), (SELECT count(DISTINCT trial_row_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE carrier_or_diluent_fluid = 1 AND linked_to_pressor_order), (SELECT count(DISTINCT stay_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE carrier_or_diluent_fluid = 1 AND linked_to_pressor_order), (SELECT coalesce(sum(overlap_amount_ml), 0)::numeric FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE carrier_or_diluent_fluid = 1 AND linked_to_pressor_order)),
    ('primary_selected_fluid', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE primary_selected_resuscitation_fluid = 1), (SELECT count(DISTINCT trial_row_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE primary_selected_resuscitation_fluid = 1), (SELECT count(DISTINCT stay_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE primary_selected_resuscitation_fluid = 1), (SELECT coalesce(sum(overlap_amount_ml), 0)::numeric FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE primary_selected_resuscitation_fluid = 1)),
    ('albumin_25_sensitivity', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE albumin_25_sensitivity_fluid = 1), (SELECT count(DISTINCT trial_row_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE albumin_25_sensitivity_fluid = 1), (SELECT count(DISTINCT stay_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE albumin_25_sensitivity_fluid = 1), (SELECT coalesce(sum(overlap_amount_ml), 0)::numeric FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE albumin_25_sensitivity_fluid = 1)),
    ('or_crystalloid_sensitivity', (SELECT count(*)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE or_crystalloid_sensitivity_fluid = 1), (SELECT count(DISTINCT trial_row_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE or_crystalloid_sensitivity_fluid = 1), (SELECT count(DISTINCT stay_id)::bigint FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE or_crystalloid_sensitivity_fluid = 1), (SELECT coalesce(sum(overlap_amount_ml), 0)::numeric FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE or_crystalloid_sensitivity_fluid = 1))
) AS v(metric, inputevent_trial_records, trial_rows_exposed, patients_exposed, overlap_amount_ml);

CREATE TABLE work.csa_aki_deresus_p05r3_fluid_distribution AS
SELECT
    'all_eligible_trials' AS scope,
    count(*)::bigint AS trial_rows,
    count(DISTINCT stay_id)::bigint AS patients,
    percentile_cont(0.25) WITHIN GROUP (ORDER BY nonrescue_primary_selected_fluid_ml_0_6)::numeric(12,2) AS p25,
    percentile_cont(0.50) WITHIN GROUP (ORDER BY nonrescue_primary_selected_fluid_ml_0_6)::numeric(12,2) AS median,
    percentile_cont(0.75) WITHIN GROUP (ORDER BY nonrescue_primary_selected_fluid_ml_0_6)::numeric(12,2) AS p75,
    percentile_cont(0.90) WITHIN GROUP (ORDER BY nonrescue_primary_selected_fluid_ml_0_6)::numeric(12,2) AS p90
FROM work.csa_aki_deresus_p05r3_trial_strategy_classification;

CREATE TABLE work.csa_aki_deresus_p05r3_strategy_support_counts AS
WITH scopes AS (
    SELECT 'gross_complete_future6' AS scope, * FROM work.csa_aki_deresus_p05r3_trial_strategy_classification
    UNION ALL
    SELECT 'terminal_excluded', * FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE event_or_observation_end_during_grace = 0
    UNION ALL
    SELECT 'washed_terminal_excluded_no_unrescued_escalation', * FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE event_or_observation_end_during_grace = 0 AND unrescued_major_escalation = 0
    UNION ALL
    SELECT 'terminal_and_major_rescue_excluded' AS scope, * FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE event_or_observation_end_during_grace = 0 AND major_rescue_during_grace = 0
), arms AS (
    SELECT scope, 250 AS fluid_threshold_ml_0_6, 'A_transition_lowfluid' AS arm, trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE a_transition_lowfluid_le250 = 1
    UNION ALL
    SELECT scope, 250, 'A_clean_transition_lowfluid', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE a_clean_transition_lowfluid_le250 = 1
    UNION ALL
    SELECT scope, 250, 'B_defer_anyfluid_raw', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE b_defer_anyfluid_raw = 1
    UNION ALL
    SELECT scope, 250, 'B_clean_maintenance_anyfluid', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE b_clean_maintenance_anyfluid = 1
    UNION ALL
    SELECT scope, 250, 'B_highfluid_raw_sensitivity', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE b_highfluid_gt250_raw = 1
    UNION ALL
    SELECT scope, 250, 'B_clean_highfluid_sensitivity', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE b_clean_highfluid_gt250 = 1
    UNION ALL
    SELECT scope, 500, 'A_transition_lowfluid', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE a_transition_lowfluid_le500 = 1
    UNION ALL
    SELECT scope, 500, 'A_clean_transition_lowfluid', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE a_clean_transition_lowfluid_le500 = 1
    UNION ALL
    SELECT scope, 500, 'B_defer_anyfluid_raw', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE b_defer_anyfluid_raw = 1
    UNION ALL
    SELECT scope, 500, 'B_clean_maintenance_anyfluid', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE b_clean_maintenance_anyfluid = 1
    UNION ALL
    SELECT scope, 500, 'B_highfluid_raw_sensitivity', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE b_highfluid_gt500_raw = 1
    UNION ALL
    SELECT scope, 500, 'B_clean_highfluid_sensitivity', trial_row_id, stay_id, major_escalation, unrescued_major_escalation, major_rescue_during_grace
    FROM scopes WHERE b_clean_highfluid_gt500 = 1
)
SELECT
    scope,
    fluid_threshold_ml_0_6,
    arm,
    count(*)::bigint AS trial_rows,
    count(DISTINCT stay_id)::bigint AS patients,
    count(*) FILTER (WHERE major_escalation = 1)::bigint AS major_escalation_rows,
    count(*) FILTER (WHERE unrescued_major_escalation = 1)::bigint AS unrescued_escalation_rows,
    count(*) FILTER (WHERE major_rescue_during_grace = 1)::bigint AS major_rescue_rows
FROM arms
GROUP BY scope, fluid_threshold_ml_0_6, arm
ORDER BY scope, fluid_threshold_ml_0_6, arm;

CREATE TABLE work.csa_aki_deresus_p05r3_hourly_strategy_support AS
SELECT
    decision_hour_after_aki,
    count(*)::bigint AS eligible_rows,
    count(DISTINCT stay_id)::bigint AS patients,
    count(*) FILTER (WHERE a_transition_lowfluid_le250 = 1)::bigint AS a250_gross_rows,
    count(*) FILTER (WHERE b_defer_anyfluid_raw = 1)::bigint AS b_raw_gross_rows,
    count(*) FILTER (WHERE event_or_observation_end_during_grace = 0 AND a_transition_lowfluid_le250 = 1)::bigint AS a250_terminal_excluded_rows,
    count(*) FILTER (WHERE event_or_observation_end_during_grace = 0 AND b_defer_anyfluid_raw = 1)::bigint AS b_terminal_excluded_rows,
    count(*) FILTER (WHERE event_or_observation_end_during_grace = 0 AND a_clean_transition_lowfluid_le250 = 1)::bigint AS a250_washed_rows,
    count(*) FILTER (WHERE event_or_observation_end_during_grace = 0 AND b_clean_maintenance_anyfluid = 1)::bigint AS b_washed_rows,
    count(*) FILTER (WHERE major_rescue_during_grace = 1)::bigint AS major_rescue_rows,
    count(*) FILTER (WHERE event_or_observation_end_during_grace = 0 AND major_rescue_during_grace = 0 AND a_clean_transition_lowfluid_le250 = 1)::bigint AS a250_final_seal_rows,
    count(*) FILTER (WHERE event_or_observation_end_during_grace = 0 AND major_rescue_during_grace = 0 AND b_clean_maintenance_anyfluid = 1)::bigint AS b_final_seal_rows
FROM work.csa_aki_deresus_p05r3_trial_strategy_classification
GROUP BY decision_hour_after_aki
ORDER BY decision_hour_after_aki;

CREATE TABLE work.csa_aki_deresus_p05r3_component_decomposition AS
WITH base AS (
    SELECT *
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification
    WHERE event_or_observation_end_during_grace = 0
      AND major_rescue_during_grace = 0
      AND unrescued_major_escalation = 0
)
SELECT *
FROM (
    SELECT 'deintensification_low_primary_fluid' AS component_cell, count(*)::bigint AS trial_rows, count(DISTINCT stay_id)::bigint AS patients
    FROM base WHERE h6_off_or_le50 = 1 AND nonrescue_primary_selected_fluid_ml_0_6 <= 250
    UNION ALL
    SELECT 'deintensification_high_primary_fluid', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM base WHERE h6_off_or_le50 = 1 AND nonrescue_primary_selected_fluid_ml_0_6 > 250
    UNION ALL
    SELECT 'maintenance_low_primary_fluid', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM base WHERE b_clean_maintenance_anyfluid = 1 AND nonrescue_primary_selected_fluid_ml_0_6 <= 250
    UNION ALL
    SELECT 'maintenance_high_primary_fluid', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM base WHERE b_clean_maintenance_anyfluid = 1 AND nonrescue_primary_selected_fluid_ml_0_6 > 250
) x;

CREATE TABLE work.csa_aki_deresus_p05r3_crude_signal_summary AS
WITH clean_rows AS (
    SELECT *
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification
    WHERE event_or_observation_end_during_grace = 0
      AND primary_major_rescue_during_grace = 0
), first_eligible AS (
    SELECT DISTINCT ON (stay_id)
        *
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification
    ORDER BY stay_id, decision_time
), row_arm AS (
    SELECT 'row_clean_terminal_primary_rescue_excluded' AS scope, 'A_clean_transition_lowfluid_250' AS arm, clean_rows.*
    FROM clean_rows
    WHERE a_clean_transition_lowfluid_le250 = 1
    UNION ALL
    SELECT 'row_clean_terminal_primary_rescue_excluded', 'B_clean_maintenance_anyfluid', clean_rows.*
    FROM clean_rows
    WHERE b_clean_maintenance_anyfluid = 1
), first_arm AS (
    SELECT 'first_eligible_decision_then_arm' AS scope, 'A_clean_transition_lowfluid_250' AS arm, first_eligible.*
    FROM first_eligible
    WHERE event_or_observation_end_during_grace = 0
      AND primary_major_rescue_during_grace = 0
      AND a_clean_transition_lowfluid_le250 = 1
    UNION ALL
    SELECT 'first_eligible_decision_then_arm', 'B_clean_maintenance_anyfluid', first_eligible.*
    FROM first_eligible
    WHERE event_or_observation_end_during_grace = 0
      AND primary_major_rescue_during_grace = 0
      AND b_clean_maintenance_anyfluid = 1
), combined AS (
    SELECT * FROM row_arm
    UNION ALL
    SELECT * FROM first_arm
)
SELECT
    scope,
    arm,
    count(*)::bigint AS trial_rows,
    count(DISTINCT stay_id)::bigint AS patients,
    sum(primary_renal_progression_7d)::bigint AS renal_progression_events,
    (sum(primary_renal_progression_7d)::numeric / nullif(count(*), 0))::numeric(12,4) AS renal_progression_risk
FROM combined
GROUP BY scope, arm;

CREATE TABLE work.csa_aki_deresus_p05r3_escalation_rescue_audit AS
SELECT *
FROM (
    SELECT 'eligible_trials' AS metric, count(*)::bigint AS rows, count(DISTINCT stay_id)::bigint AS patients
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification
    UNION ALL
    SELECT 'major_escalation', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE major_escalation = 1
    UNION ALL
    SELECT 'rescued_major_escalation', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE rescued_major_escalation = 1
    UNION ALL
    SELECT 'unrescued_major_escalation', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE unrescued_major_escalation = 1
    UNION ALL
    SELECT 'raw_b_major_escalation', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE b_defer_anyfluid_raw = 1 AND major_escalation = 1
    UNION ALL
    SELECT 'raw_b_unrescued_escalation', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification WHERE b_defer_anyfluid_raw = 1 AND unrescued_major_escalation = 1
) x;

CREATE TABLE work.csa_aki_deresus_p05r3_fluid_rescue_audit AS
SELECT *
FROM (
    SELECT 'primary_selected_fluid_records' AS metric, count(*)::bigint AS rows, count(DISTINCT stay_id)::bigint AS patients, sum(overlap_amount_ml)::numeric AS ml
    FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE primary_selected_resuscitation_fluid = 1
    UNION ALL
    SELECT 'rescue_primary_selected_fluid_records', count(*)::bigint, count(DISTINCT stay_id)::bigint, sum(rescue_primary_selected_fluid_ml)::numeric
    FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE primary_selected_resuscitation_fluid = 1 AND fluid_rescue_trigger = 1
    UNION ALL
    SELECT 'nonrescue_primary_selected_fluid_records', count(*)::bigint, count(DISTINCT stay_id)::bigint, sum(nonrescue_primary_selected_fluid_ml)::numeric
    FROM work.csa_aki_deresus_p05r3_trial_inputevents WHERE primary_selected_resuscitation_fluid = 1 AND coalesce(fluid_rescue_trigger, 0) = 0
) x;

CREATE TABLE work.csa_aki_deresus_p05r3_major_rescue_audit AS
SELECT *
FROM (
    SELECT 'eligible_trials' AS metric, count(*)::bigint AS rows, count(DISTINCT stay_id)::bigint AS patients
    FROM work.csa_aki_deresus_p05r3_major_rescue_events
    UNION ALL
    SELECT 'primary_major_rescue_common_safety_branch', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_major_rescue_events WHERE primary_major_rescue_during_grace = 1
    UNION ALL
    SELECT 'broad_major_rescue_including_chest_output_sensitivity', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_major_rescue_events WHERE broad_major_rescue_during_grace = 1
    UNION ALL
    SELECT 'major_blood_product_rescue_ge500ml', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_major_rescue_events WHERE major_blood_product_rescue = 1
    UNION ALL
    SELECT 'broad_chest_output_rescue_ge500ml_6h', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_major_rescue_events WHERE broad_chest_output_rescue_ge500ml_6h = 1
    UNION ALL
    SELECT 'new_mcs_rescue', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_major_rescue_events WHERE new_mcs_rescue = 1
    UNION ALL
    SELECT 'chest_opened_reexploration_rescue', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_major_rescue_events WHERE chest_reexploration_rescue = 1
    UNION ALL
    SELECT 'terminal_excluded_any_major_rescue', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_trial_strategy_classification
    WHERE event_or_observation_end_during_grace = 0
      AND major_rescue_during_grace = 1
) x;

CREATE TABLE work.csa_aki_deresus_p05r3_active_mcs_at_entry_audit AS
SELECT *
FROM (
    SELECT 'decision_rows_active_non_iabp_mcs' AS metric, count(*)::bigint AS rows, count(DISTINCT stay_id)::bigint AS patients
    FROM work.csa_aki_deresus_p05r3_decision_eligibility
    WHERE active_non_iabp_mcs_at_decision > 0
    UNION ALL
    SELECT 'decision_rows_active_iabp', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_decision_eligibility
    WHERE active_iabp_at_decision > 0
    UNION ALL
    SELECT 'eligible_rows_active_non_iabp_mcs_exclusion_check', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_eligible_trials
    WHERE active_non_iabp_mcs_at_decision > 0
    UNION ALL
    SELECT 'eligible_rows_active_iabp_sensitivity_flag', count(*)::bigint, count(DISTINCT stay_id)::bigint
    FROM work.csa_aki_deresus_p05r3_eligible_trials
    WHERE active_iabp_at_decision > 0
) x;

CREATE TABLE work.csa_aki_deresus_p05r3_boundary_cases AS
SELECT *
FROM work.csa_aki_deresus_p05r3_trial_strategy_classification
WHERE decision_hour_after_aki IN (0, 12)
   OR abs(nonrescue_primary_selected_fluid_ml_0_6 - 250) <= 5
   OR abs(nonrescue_primary_selected_fluid_ml_0_6 - 500) <= 5
   OR abs(coalesce(h6_dose_ratio, 999) - 0.50) <= 0.02
   OR abs(coalesce(h6_dose_ratio, 999) - 0.75) <= 0.02
ORDER BY stay_id, decision_hour_after_aki
LIMIT 500;

CREATE TABLE work.csa_aki_deresus_p05r3_threshold_status AS
SELECT *
FROM (VALUES
    ('250 mL over next 6h', 'primary candidate', 'data-informed primary candidate threshold locked before formal causal estimation'),
    ('500 mL over next 6h', 'sensitivity', 'data-informed sensitivity threshold locked before formal causal estimation')
) AS v(threshold, role, status);

CREATE TABLE work.csa_aki_deresus_p05r3_estimand_lock AS
SELECT *
FROM (VALUES
    ('population', 'Hourly nested trials among adult cardiac-surgery ICU patients after fixed-reference stage-1 CSA-AKI onset, while alive, in ICU, without stage 2/3 AKI or RRT, receiving established low-dose vasopressor support, and with prior-hour MAP minimum >=65.'),
    ('time_zero', 'Each eligible decision hour from AKI onset through AKI+12h; eligibility, treatment assignment, and follow-up start are aligned at that hour.'),
    ('strategy_a', 'Resuscitation de-intensification target: at 6h, off vasopressor support or <=50% of decision-time NE-equivalent, with non-rescue selected independent resuscitation-type fluid input <=250 mL over 0-6h; unrescued pressor escalation is strategy deviation.'),
    ('strategy_b', 'Deferred de-intensification/usual-fluid comparator: active vasopressor support >=75% of decision-time NE-equivalent at every h1-h6 mark; fluid is usual care; unrescued pressor escalation is strategy deviation.'),
    ('fluid_source', 'Primary selected fluid is selected independent resuscitation-type fluid input: independent isotonic crystalloid/5% albumin input. Medication/pressor carrier or diluent solution, mixed-solution drips, antibiotic carrier, OR crystalloid and 25% albumin are excluded from the primary cap and retained in audit/sensitivity ledgers.'),
    ('fluid_rescue', 'Primary selected independent fluid started during a strict pre-action MAP rescue state is allowed and excluded from the 250 mL non-rescue fluid cap.'),
    ('major_rescue_intercurrent_state', 'Primary major rescue is a common safety branch, not an artificial censoring event. A/B adherence is assessed before the first intercurrent event; after first primary major rescue onset, ordinary 6-h A/B adherence assessment stops, rescue actions are not classified as deviations, and follow-up continues for renal outcomes.'),
    ('broad_bleeding_sensitivity', 'Chest tube/mediastinal output >=500 mL/6h is retained as broad bleeding sensitivity, not labeled as primary major bleeding.'),
    ('primary_event', 'KDIGO stage 2/3 renal progression or new RRT within 7 days after each decision-hour time zero.'),
    ('death', 'Competing event for the primary renal-progression estimand; not counted as primary renal progression.'),
    ('alive_hospital_discharge', 'Alive hospital discharge within 7 days after each decision-hour time zero is handled as a competing event for the primary renal-progression estimand before formal CCW/IPCW.'),
    ('death_composite_sensitivity', 'Supportive sensitivity outcome: KDIGO stage 2/3 renal progression, new RRT, or in-hospital death within 7 days after each decision-hour time zero.'),
    ('inference', 'Repeated trial entries require patient-level bootstrap or cluster-robust inference; trial rows are not independent patients.')
) AS v(component, definition);

CREATE TABLE work.csa_aki_deresus_p05r3_source_lock_ledger AS
SELECT *
FROM (VALUES
    ('phase', 'Phase0.5-r3 final rescue-timing seal; no treatment-effect estimation', 'sql/70_csa_aki_deresus_phase0_5_r3_final_rescue_timing.sql', 'phase0_5_r3_candidate_lock', 'Runs after raw-source v3.1 rebuild; does not depend on old T0 or repaired Phase1B panel.'),
    ('database', 'mimiciv31 only', 'current_database()', 'sealed_phase0_5_r3', 'SQL aborts on any other database.'),
    ('AKI onset source', 'fixed-reference SCr CSA-AKI operational phenotype from v3.1 raw-source rebuild', 'work.csa_vaso_tte_scr_aki_onset', 'inherited_v3_1', 'Primary phenotype remains fixed-reference, not complete rolling KDIGO.'),
    ('trial entry window', 'AKI onset through AKI+12h hourly nested decision trials', 'work.csa_vaso_tte_t0_candidates', 'sealed_phase0_5_r3', 'Fresh AKI-onset anchor; no old first-eligible T0 panel.'),
    ('decision eligibility', 'NE-equivalent >0 and <=0.20, continuous support >=3h, prior-hour MAP minimum >=65, no active non-IABP MCS, no stage2/3/RRT/death/ICU discharge before decision', 'MIMIC derived NE, vitalsign, SCr, RRT, ICU times, procedureevents', 'sealed_phase0_5_r3', 'Prior-hour MAP is used for sequential entry; pre3h support is exact interval-based; active IABP at entry remains audited for sensitivity.'),
    ('selected fluid source', 'selected independent resuscitation-type fluid input: independent isotonic crystalloid/5% albumin input only; dextrose, water, flushes, irrigants, PN, blood products, medication/pressor carrier or diluent solution, OR crystalloid, and 25% albumin excluded from primary cap', 'mimiciv_icu.inputevents + d_items + orderid/linkorderid/ordercomponent fields', 'sealed_phase0_5_r3_candidate', 'Carrier/diluent linkage uses an eligible-stay order-component source table before matching relevant orderid/linkorderid; OR crystalloid and 25% albumin retained in audit/sensitivity ledgers.'),
    ('fluid cap', 'non-rescue selected independent resuscitation-type fluid input over decision to +6h; 250 mL primary candidate and 500 mL sensitivity are data-informed locked thresholds', 'overlap-allocated inputevents after order-level carrier wash', 'sealed_phase0_5_r3_candidate', 'Thresholds are not represented as originally prespecified.'),
    ('fluid rescue', 'rescue fluid must start during strict prior-hour MAP rescue state: mean MAP <65 or any MAP <60 before fluid start', 'inputevents starttime + derived vitalsign', 'candidate_phase0_5_r3', 'MAP-only rescue; bleeding/reoperation rescue not yet captured.'),
    ('blood-product rescue timing', 'major blood-product transfusion >=500 mL during decision to +6h uses exact cumulative crossing time interpolated inside the transfusion interval', 'inputevents overlap volume and clipped start/end times', 'sealed_phase0_5_r3', 'Fixes Phase0.5-r2 event-start timing that could mark rescue too early.'),
    ('active MCS at entry', 'active ECMO/Impella/VAD/Centrimag at decision is excluded from primary trial entry; active IABP is audited for sensitivity rather than silently excluded', 'procedureevents intervals active at decision time', 'sealed_phase0_5_r3', 'Separates established low-dose pressor decisions from patients already supported by non-IABP mechanical circulatory support.'),
    ('major rescue intercurrent state', 'primary major rescue includes blood-product >=500 mL exact crossing, new MCS procedure, or Chest Opened during decision to +6h; it is a common safety branch and not an artificial censoring event, and follow-up continues for renal outcomes', 'inputevents/procedureevents/chartevents', 'sealed_phase0_5_r3_candidate', 'Formal clone engine should compare first deviation, event, discharge/death, and first intercurrent event times chronologically.'),
    ('broad bleeding sensitivity', 'chest tube/mediastinal output >=500 mL/6h is retained as broad bleeding sensitivity, not as primary major bleeding', 'outputevents', 'sealed_phase0_5_r3_candidate', 'Avoids overstating a broad chest-output signal as a validated major bleeding definition.'),
    ('pressor escalation', 'NE-equivalent >=125% of decision dose and absolute increase >=0.02 within 0-6h', 'exact norepinephrine-equivalent intervals', 'sealed_phase0_5_r3', 'Inherited from sealed pressor TTE semantics.'),
    ('pressor rescue', 'MAP rescue state in hour strictly before first prohibited-escalation timestamp', 'derived vitalsign strictly before escalation time', 'sealed_phase0_5_r3', 'No carry-forward rescue.'),
    ('terminal grace window', 'renal progression/RRT/death/ICU discharge during decision to +6h evaluated by event times >decision and <=decision+6h', 'event timestamps', 'repaired_phase0_5_r3', 'Avoids Phase0.3 h+1..h+6 terminal off-by-one.'),
    ('formal CCW/IPCW', 'not run', 'not applicable', 'hold', 'Proceed only after reviewing Phase0.5-r3 source/rescue lock outputs.')
) AS v(domain, definition, source, status, note);

CREATE TABLE work.csa_aki_deresus_p05r3_version_passport AS
SELECT *
FROM (VALUES
    ('analysis_sql', 'sql/70_csa_aki_deresus_phase0_5_r3_final_rescue_timing.sql'),
    ('base_rebuild_sql', 'sql/56_csa_vaso_tte_v3_1_preccw_gate.sql'),
    ('runner', 'scripts/run_csa_aki_deresus_phase0_5_r3_final_rescue_timing.sh'),
    ('database_required', 'mimiciv31'),
    ('effect_estimation', 'not run')
) AS v(field, value);

SELECT 'CSA-AKI de-resuscitation Phase0.5-r3 final rescue-timing seal complete' AS status;

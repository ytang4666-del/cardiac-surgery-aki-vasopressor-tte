\set ON_ERROR_STOP on

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: identify source schemas.'

SELECT COALESCE((
    SELECT table_schema
    FROM information_schema.tables
    WHERE table_name IN (
        'patients', 'admissions', 'diagnoses_icd', 'd_icd_diagnoses',
        'procedures_icd', 'd_icd_procedures', 'labevents', 'd_labitems'
    )
    GROUP BY table_schema
    HAVING count(DISTINCT table_name) = 8
    ORDER BY CASE table_schema WHEN 'mimiciv_hosp' THEN 1 WHEN 'hosp' THEN 2 WHEN 'public' THEN 3 ELSE 9 END
    LIMIT 1
), 'missing') AS hosp_schema \gset

SELECT COALESCE((
    SELECT table_schema
    FROM information_schema.tables
    WHERE table_name IN ('icustays', 'chartevents', 'd_items', 'inputevents', 'outputevents', 'procedureevents')
    GROUP BY table_schema
    HAVING count(DISTINCT table_name) = 6
    ORDER BY CASE table_schema WHEN 'mimiciv_icu' THEN 1 WHEN 'icu' THEN 2 WHEN 'public' THEN 3 ELSE 9 END
    LIMIT 1
), 'missing') AS icu_schema \gset

SELECT COALESCE((
    SELECT table_schema
    FROM information_schema.tables
    WHERE table_name IN ('norepinephrine_equivalent_dose', 'rrt', 'vitalsign')
    GROUP BY table_schema
    HAVING count(DISTINCT table_name) = 3
    ORDER BY CASE table_schema WHEN 'mimiciv_derived' THEN 1 WHEN 'derived' THEN 2 WHEN 'public' THEN 3 ELSE 9 END
    LIMIT 1
), 'missing') AS derived_schema \gset

SELECT :'hosp_schema' AS hosp_schema, :'icu_schema' AS icu_schema, :'derived_schema' AS derived_schema;

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: drop old rebuild tables.'

DROP TABLE IF EXISTS work.csa_vaso_tte_rolling_outcome_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_rolling_outcomes;
DROP TABLE IF EXISTS work.csa_vaso_tte_map_stability_sensitivity_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_strict_baseline_sensitivity_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_strict_baseline_outcomes;
DROP TABLE IF EXISTS work.csa_vaso_tte_strict_baseline_t0_cohort;
DROP TABLE IF EXISTS work.csa_vaso_tte_strict_baseline_t0_candidates;
DROP TABLE IF EXISTS work.csa_vaso_tte_strict_baseline_scr_aki_onset;
DROP TABLE IF EXISTS work.csa_vaso_tte_strict_baseline_scr_sequence;
DROP TABLE IF EXISTS work.csa_vaso_tte_strict_baseline;
DROP TABLE IF EXISTS work.csa_vaso_tte_pressor_trajectory_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_pressor_trajectory_patient_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_observation_discharge_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_observation_discharge_patient_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_plus6_null_decomposition_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_plus6_null_patient_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_admission_rrt_t0_window_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_version_passport;
DROP TABLE IF EXISTS work.csa_vaso_tte_t0_window_outcome_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_rrt_t0_window_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_map_coverage_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_cardiac_surgery_cohort_validation;
DROP TABLE IF EXISTS work.csa_vaso_tte_baseline_provenance_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_aki_concordance_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_outcomes_24h_sensitivity;
DROP TABLE IF EXISTS work.csa_vaso_tte_t0_cohort_24h_sensitivity;
DROP TABLE IF EXISTS work.csa_vaso_tte_rolling_t0_cohort;
DROP TABLE IF EXISTS work.csa_vaso_tte_rolling_t0_candidates;
DROP TABLE IF EXISTS work.csa_vaso_tte_rolling_scr_aki_onset;
DROP TABLE IF EXISTS work.csa_vaso_tte_boundary_cases;
DROP TABLE IF EXISTS work.csa_vaso_tte_data_availability_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_t0_definition_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_cohort_reconciliation_by_strategy;
DROP TABLE IF EXISTS work.csa_vaso_tte_cohort_reconciliation;
DROP TABLE IF EXISTS work.csa_vaso_tte_source_lock_ledger;
DROP TABLE IF EXISTS work.csa_vaso_tte_aki_definition_audit;
DROP TABLE IF EXISTS work.csa_vaso_tte_outcomes;
DROP TABLE IF EXISTS work.csa_vaso_tte_t0_cohort;
DROP TABLE IF EXISTS work.csa_vaso_tte_t0_candidates;
DROP TABLE IF EXISTS work.csa_vaso_tte_scr_aki_onset;
DROP TABLE IF EXISTS work.csa_vaso_tte_scr_sequence;
DROP TABLE IF EXISTS work.csa_vaso_tte_postop_creatinine;
DROP TABLE IF EXISTS work.csa_vaso_tte_baseline;
DROP TABLE IF EXISTS work.csa_vaso_tte_rrt_summary;
DROP TABLE IF EXISTS work.csa_vaso_tte_rrt_events_admission_hourly;
DROP TABLE IF EXISTS work.csa_vaso_tte_rrt_events_hourly;
DROP TABLE IF EXISTS work.csa_vaso_tte_labs_relevant;
DROP TABLE IF EXISTS work.csa_vaso_tte_lab_items;
DROP TABLE IF EXISTS work.csa_vaso_tte_cohort;
DROP TABLE IF EXISTS work.csa_vaso_tte_source_procedures;

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: create source-locked AKI helper functions.'

CREATE OR REPLACE FUNCTION work.csa_vaso_tte_onset_trigger_class(
    scr numeric,
    baseline_scr numeric,
    hours_from_icu numeric
) RETURNS text
LANGUAGE sql
IMMUTABLE
AS $$
    SELECT CASE
        WHEN scr IS NULL OR baseline_scr IS NULL OR baseline_scr <= 0 THEN 'missing_baseline_or_scr'
        WHEN hours_from_icu <= 48
         AND scr >= baseline_scr + 0.3
         AND scr / NULLIF(baseline_scr, 0) >= 1.5 THEN 'both_baseline_abs_0_48h_and_ratio_1_5'
        WHEN hours_from_icu <= 48
         AND scr >= baseline_scr + 0.3 THEN 'baseline_abs_0_48h'
        WHEN scr / NULLIF(baseline_scr, 0) >= 1.5 THEN 'ratio_1_5_0_7d'
        WHEN scr >= baseline_scr + 0.3 THEN 'baseline_abs_after_48h_not_onset'
        ELSE 'other_or_unclear'
    END
$$;

CREATE OR REPLACE FUNCTION work.csa_vaso_tte_baseline_onset_stage(
    scr numeric,
    baseline_scr numeric,
    hours_from_icu numeric
) RETURNS integer
LANGUAGE sql
IMMUTABLE
AS $$
    SELECT CASE
        WHEN scr IS NULL OR baseline_scr IS NULL OR baseline_scr <= 0 THEN NULL::integer
        WHEN scr / NULLIF(baseline_scr, 0) >= 3.0
          OR (scr >= 4.0 AND (
                (hours_from_icu <= 48 AND scr >= baseline_scr + 0.3)
                OR scr / NULLIF(baseline_scr, 0) >= 1.5
          )) THEN 3
        WHEN scr / NULLIF(baseline_scr, 0) >= 2.0 THEN 2
        WHEN (hours_from_icu <= 48 AND scr >= baseline_scr + 0.3)
          OR scr / NULLIF(baseline_scr, 0) >= 1.5 THEN 1
        ELSE 0
    END
$$;

CREATE OR REPLACE FUNCTION work.csa_vaso_tte_fixed_reference_stage(
    scr numeric,
    baseline_scr numeric
) RETURNS integer
LANGUAGE sql
IMMUTABLE
AS $$
    SELECT CASE
        WHEN scr IS NULL OR baseline_scr IS NULL OR baseline_scr <= 0 THEN NULL::integer
        WHEN scr / NULLIF(baseline_scr, 0) >= 3.0
          OR (scr >= 4.0 AND scr >= baseline_scr + 0.3) THEN 3
        WHEN scr / NULLIF(baseline_scr, 0) >= 2.0 THEN 2
        WHEN scr >= baseline_scr + 0.3
          OR scr / NULLIF(baseline_scr, 0) >= 1.5 THEN 1
        ELSE 0
    END
$$;

CREATE OR REPLACE FUNCTION work.csa_vaso_tte_dynamic_rolling_stage(
    scr numeric,
    baseline_scr numeric,
    prior48_min_scr numeric
) RETURNS integer
LANGUAGE sql
IMMUTABLE
AS $$
    SELECT CASE
        WHEN scr IS NULL OR baseline_scr IS NULL OR baseline_scr <= 0 THEN NULL::integer
        WHEN scr / NULLIF(baseline_scr, 0) >= 3.0
          OR (scr >= 4.0 AND (
                (prior48_min_scr IS NOT NULL AND scr - prior48_min_scr >= 0.3)
                OR scr / NULLIF(baseline_scr, 0) >= 1.5
          )) THEN 3
        WHEN scr / NULLIF(baseline_scr, 0) >= 2.0 THEN 2
        WHEN (prior48_min_scr IS NOT NULL AND scr - prior48_min_scr >= 0.3)
          OR scr / NULLIF(baseline_scr, 0) >= 1.5 THEN 1
        ELSE 0
    END
$$;

CREATE OR REPLACE FUNCTION work.csa_vaso_tte_rolling_reference_stage(
    scr numeric,
    prior48_min_scr numeric,
    prior7_min_scr numeric
) RETURNS integer
LANGUAGE sql
IMMUTABLE
AS $$
    SELECT CASE
        WHEN scr IS NULL THEN NULL::integer
        WHEN (prior7_min_scr IS NOT NULL AND prior7_min_scr > 0 AND scr / prior7_min_scr >= 3.0)
          OR (scr >= 4.0 AND prior48_min_scr IS NOT NULL AND scr - prior48_min_scr >= 0.3) THEN 3
        WHEN prior7_min_scr IS NOT NULL AND prior7_min_scr > 0 AND scr / prior7_min_scr >= 2.0 THEN 2
        WHEN (prior48_min_scr IS NOT NULL AND scr - prior48_min_scr >= 0.3)
          OR (prior7_min_scr IS NOT NULL AND prior7_min_scr > 0 AND scr / prior7_min_scr >= 1.5) THEN 1
        ELSE 0
    END
$$;

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: build adult cardiac-surgery ICU cohort from raw ICD procedures.'

CREATE TABLE work.csa_vaso_tte_source_procedures AS
WITH src AS (
    SELECT
        p.subject_id,
        p.hadm_id,
        p.seq_num,
        p.chartdate::date AS chartdate,
        p.icd_code,
        p.icd_version,
        d.long_title,
        regexp_replace(upper(p.icd_code::text), '[^0-9A-Z]', '', 'g') AS icd_clean,
        lower(coalesce(d.long_title, '')) AS title_clean
    FROM :"hosp_schema".procedures_icd p
    LEFT JOIN :"hosp_schema".d_icd_procedures d
        ON p.icd_code = d.icd_code
       AND p.icd_version = d.icd_version
)
SELECT
    *,
    (
        (icd_version = 9 AND icd_clean IN ('3610','3611','3612','3613','3614','3615','3616','3617','3619'))
        OR (icd_version = 10 AND icd_clean ~ '^021[0-3]')
        OR title_clean ~ '(coronary artery bypass|aortocoronary bypass)'
    ) AS is_cabg,
    (
        (icd_version = 9 AND icd_clean ~ '^35(0|1|2)')
        OR (icd_version = 10 AND icd_clean ~ '^02[QRU][FGHJKN]')
        OR title_clean ~ '(valve replacement|valve repair|valvuloplasty|valvotomy|aortic valve|mitral valve|tricuspid valve|pulmonary valve)'
    ) AS is_valve,
    (
        title_clean ~ '(ascending aorta|aortic arch|thoracic aorta|aortic root)'
        AND title_clean !~ '(aortocoronary|coronary)'
    ) AS is_aortic,
    (
        (icd_version = 9 AND icd_clean ~ '^37(3|4)')
        OR title_clean ~ '(repair of atrial septal defect|repair of ventricular septal defect|pericardiectomy|myectomy|aneurysmectomy of heart|excision of lesion of heart)'
    ) AS is_other_cardiac_surgery,
    (
        title_clean ~ '(percutaneous|transluminal|angioplasty|stent|catheter|catheterization|angiography|arteriography|pacemaker|defibrillator|cardioversion|ablation|intra-aortic balloon|extracorporeal membrane oxygenation|ecmo|ventricular assist|assist device|monitoring|lead insertion|lead removal)'
    ) AS is_non_surgical_cardiac,
    (
        title_clean ~ '(heart transplant|transplantation of heart|extracorporeal membrane oxygenation|ecmo|ventricular assist|assist device|cardiac output assistance)'
    ) AS is_support_or_transplant
FROM src
WHERE
    (icd_version = 9 AND (icd_clean ~ '^35' OR icd_clean ~ '^361' OR icd_clean ~ '^37(3|4)'))
    OR (icd_version = 10 AND icd_clean ~ '^02')
    OR title_clean ~ '(coronary artery bypass|aortocoronary bypass|valve replacement|valve repair|valvuloplasty|valvotomy|aortic valve|mitral valve|tricuspid valve|pulmonary valve|ascending aorta|aortic arch|thoracic aorta|aortic root|repair of atrial septal defect|repair of ventricular septal defect|pericardiectomy|myectomy|aneurysmectomy of heart|excision of lesion of heart)';

CREATE INDEX csa_vaso_tte_source_procedures_hadm_idx ON work.csa_vaso_tte_source_procedures(subject_id, hadm_id);

CREATE TABLE work.csa_vaso_tte_cohort AS
WITH eligible_procedure_stays AS (
    SELECT
        i.subject_id,
        i.hadm_id,
        i.stay_id,
        a.admittime,
        a.dischtime,
        a.deathtime,
        a.hospital_expire_flag,
        i.first_careunit,
        i.last_careunit,
        i.intime,
        i.outtime,
        coalesce(i.los::numeric, extract(epoch FROM (i.outtime - i.intime))::numeric / 86400.0) AS icu_los_days,
        p.gender,
        (p.anchor_age + extract(year FROM a.admittime)::int - p.anchor_year) AS age,
        min(sp.chartdate) AS procedure_chartdate,
        bool_or(sp.is_cabg) AS has_cabg,
        bool_or(sp.is_valve) AS has_valve,
        bool_or(sp.is_aortic) AS has_aortic,
        bool_or(sp.is_other_cardiac_surgery) AS has_other_cardiac_surgery,
        count(*) AS matched_procedure_rows
    FROM work.csa_vaso_tte_source_procedures sp
    JOIN :"hosp_schema".admissions a
        ON sp.subject_id = a.subject_id
       AND sp.hadm_id = a.hadm_id
    JOIN :"hosp_schema".patients p
        ON sp.subject_id = p.subject_id
    JOIN :"icu_schema".icustays i
        ON sp.subject_id = i.subject_id
       AND sp.hadm_id = i.hadm_id
    WHERE (p.anchor_age + extract(year FROM a.admittime)::int - p.anchor_year) >= 18
      AND sp.chartdate BETWEEN (i.intime::date - 1) AND i.intime::date
      AND (sp.is_cabg OR sp.is_valve OR sp.is_aortic OR sp.is_other_cardiac_surgery)
      AND NOT sp.is_non_surgical_cardiac
      AND NOT sp.is_support_or_transplant
    GROUP BY
        i.subject_id, i.hadm_id, i.stay_id, a.admittime, a.dischtime, a.deathtime,
        a.hospital_expire_flag, i.first_careunit, i.last_careunit, i.intime, i.outtime,
        i.los, p.gender, p.anchor_age, p.anchor_year
), ranked AS (
    SELECT
        *,
        CASE
            WHEN has_aortic THEN 'aortic'
            WHEN has_cabg AND has_valve THEN 'cabg_valve'
            WHEN has_cabg THEN 'cabg'
            WHEN has_valve THEN 'valve'
            ELSE 'other_cardiac'
        END AS surgery_type,
        row_number() OVER (
            PARTITION BY subject_id
            ORDER BY procedure_chartdate, intime, stay_id
        ) AS rn
    FROM eligible_procedure_stays
)
SELECT *
FROM ranked
WHERE rn = 1;

CREATE INDEX csa_vaso_tte_cohort_stay_idx ON work.csa_vaso_tte_cohort(stay_id);
CREATE INDEX csa_vaso_tte_cohort_subject_idx ON work.csa_vaso_tte_cohort(subject_id);

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: extract labs and RRT from raw source tables.'

CREATE TABLE work.csa_vaso_tte_lab_items AS
SELECT
    itemid,
    label,
    fluid,
    CASE
        WHEN lower(label) = 'creatinine' AND lower(coalesce(fluid, '')) = 'blood' THEN 'creatinine'
        WHEN lower(label) = 'lactate' AND lower(coalesce(fluid, '')) = 'blood' THEN 'lactate'
        WHEN lower(label) = 'hemoglobin' AND lower(coalesce(fluid, '')) = 'blood' THEN 'hemoglobin'
        WHEN lower(label) = 'hematocrit' AND lower(coalesce(fluid, '')) = 'blood' THEN 'hematocrit'
    END AS variable
FROM :"hosp_schema".d_labitems
WHERE lower(label) IN ('creatinine', 'lactate', 'hemoglobin', 'hematocrit')
  AND lower(coalesce(fluid, '')) = 'blood';

CREATE TABLE work.csa_vaso_tte_labs_relevant AS
SELECT
    c.subject_id,
    le.hadm_id AS lab_hadm_id,
    c.hadm_id AS index_hadm_id,
    c.stay_id,
    c.intime,
    c.outtime,
    c.dischtime,
    c.deathtime,
    li.variable,
    le.charttime,
    le.valuenum::numeric AS valuenum,
    extract(epoch FROM (le.charttime - c.intime)) / 3600.0 AS hours_from_icu
FROM work.csa_vaso_tte_cohort c
JOIN :"hosp_schema".labevents le
    ON le.subject_id = c.subject_id
JOIN work.csa_vaso_tte_lab_items li
    ON le.itemid = li.itemid
WHERE le.valuenum IS NOT NULL
  AND le.charttime >= c.intime - interval '30 days'
  AND le.charttime < least(coalesce(c.dischtime, c.intime + interval '30 days'), c.intime + interval '30 days')
  AND (
        (li.variable = 'creatinine' AND le.valuenum BETWEEN 0.1 AND 20)
        OR (li.variable = 'lactate' AND le.valuenum BETWEEN 0.1 AND 30)
        OR (li.variable = 'hemoglobin' AND le.valuenum BETWEEN 3 AND 25)
        OR (li.variable = 'hematocrit' AND le.valuenum BETWEEN 10 AND 75)
  );

CREATE INDEX csa_vaso_tte_labs_relevant_stay_var_time_idx ON work.csa_vaso_tte_labs_relevant(stay_id, variable, charttime);

CREATE TABLE work.csa_vaso_tte_rrt_events_hourly AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    r.charttime AS rrt_time,
    r.dialysis_present,
    r.dialysis_active,
    r.dialysis_type
FROM work.csa_vaso_tte_cohort c
JOIN :"derived_schema".rrt r
    ON c.stay_id = r.stay_id
WHERE r.charttime >= c.intime - interval '30 days'
  AND r.charttime < least(coalesce(c.dischtime, c.intime + interval '30 days'), c.intime + interval '30 days')
  AND coalesce(r.dialysis_active, r.dialysis_present, 0) = 1;

CREATE INDEX csa_vaso_tte_rrt_events_hourly_stay_time_idx ON work.csa_vaso_tte_rrt_events_hourly(stay_id, rrt_time);

CREATE TABLE work.csa_vaso_tte_rrt_events_admission_hourly AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id AS index_stay_id,
    i.stay_id AS source_stay_id,
    r.charttime AS rrt_time,
    r.dialysis_present,
    r.dialysis_active,
    r.dialysis_type
FROM work.csa_vaso_tte_cohort c
JOIN :"icu_schema".icustays i
    ON c.subject_id = i.subject_id
   AND c.hadm_id = i.hadm_id
JOIN :"derived_schema".rrt r
    ON i.stay_id = r.stay_id
WHERE r.charttime >= c.intime - interval '30 days'
  AND r.charttime < least(coalesce(c.dischtime, c.intime + interval '30 days'), c.intime + interval '30 days')
  AND coalesce(r.dialysis_active, r.dialysis_present, 0) = 1;

CREATE INDEX csa_vaso_tte_rrt_events_admission_hourly_idx
    ON work.csa_vaso_tte_rrt_events_admission_hourly(index_stay_id, rrt_time);

CREATE TABLE work.csa_vaso_tte_rrt_summary AS
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    min(r.rrt_time) FILTER (WHERE r.rrt_time < c.intime) AS first_preicu_rrt_time_hourly,
    min(r.rrt_time) FILTER (WHERE r.rrt_time >= c.intime) AS first_posticu_rrt_time_hourly,
    min(r.rrt_time) FILTER (WHERE r.rrt_time >= c.intime AND r.rrt_time < c.intime + interval '7 days') AS first_rrt_time_0_7d_hourly
FROM work.csa_vaso_tte_cohort c
LEFT JOIN work.csa_vaso_tte_rrt_events_admission_hourly r ON c.stay_id = r.index_stay_id
GROUP BY c.subject_id, c.hadm_id, c.stay_id;

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: construct baseline creatinine and renal eligibility.'

CREATE TABLE work.csa_vaso_tte_baseline AS
WITH preicu_creatinine AS (
    SELECT *
    FROM work.csa_vaso_tte_labs_relevant
    WHERE variable = 'creatinine'
      AND charttime < intime
), closest7 AS (
    SELECT *
    FROM (
        SELECT stay_id, valuenum AS scr, charttime, lab_hadm_id,
               row_number() OVER (PARTITION BY stay_id ORDER BY charttime DESC, valuenum DESC) AS rn
        FROM preicu_creatinine
        WHERE charttime >= intime - interval '7 days'
    ) x
    WHERE rn = 1
), closest30 AS (
    SELECT *
    FROM (
        SELECT stay_id, valuenum AS scr, charttime, lab_hadm_id,
               row_number() OVER (PARTITION BY stay_id ORDER BY charttime DESC, valuenum DESC) AS rn
        FROM preicu_creatinine
        WHERE charttime >= intime - interval '30 days'
    ) x
    WHERE rn = 1
), preicu_summary AS (
    SELECT
        stay_id,
        count(*) FILTER (WHERE charttime >= intime - interval '7 days') AS preicu_scr_n_7d,
        count(*) FILTER (WHERE charttime >= intime - interval '30 days') AS preicu_scr_n_30d,
        min(valuenum) FILTER (WHERE charttime >= intime - interval '30 days') AS preicu_min_scr_30d
    FROM preicu_creatinine
    GROUP BY stay_id
), last_preicu AS (
    SELECT *
    FROM (
        SELECT stay_id, valuenum AS last_preicu_scr, charttime AS last_preicu_scr_time,
               row_number() OVER (PARTITION BY stay_id ORDER BY charttime DESC, valuenum DESC) AS rn
        FROM preicu_creatinine
    ) x
    WHERE rn = 1
), active_refs AS (
    SELECT
        lp.stay_id,
        min(p48.valuenum) AS min_scr_prior48_before_last,
        min(p7.valuenum) AS min_scr_prior7_before_last
    FROM last_preicu lp
    LEFT JOIN preicu_creatinine p48
        ON p48.stay_id = lp.stay_id
       AND p48.charttime < lp.last_preicu_scr_time
       AND p48.charttime >= lp.last_preicu_scr_time - interval '48 hours'
    LEFT JOIN preicu_creatinine p7
        ON p7.stay_id = lp.stay_id
       AND p7.charttime < lp.last_preicu_scr_time
       AND p7.charttime >= lp.last_preicu_scr_time - interval '7 days'
    GROUP BY lp.stay_id
), esrd AS (
    SELECT c.stay_id, 1 AS esrd_diagnosis_flag
    FROM work.csa_vaso_tte_cohort c
    JOIN :"hosp_schema".diagnoses_icd dx
        ON c.subject_id = dx.subject_id
       AND c.hadm_id = dx.hadm_id
    LEFT JOIN :"hosp_schema".d_icd_diagnoses dd
        ON dx.icd_code = dd.icd_code
       AND dx.icd_version = dd.icd_version
    WHERE lower(coalesce(dd.long_title, '')) ~ '(end stage renal disease|end-stage renal disease|dependence on renal dialysis|dialysis status)'
    GROUP BY c.stay_id
)
SELECT
    c.*,
    c7.scr AS closest_scr_7d,
    c7.charttime AS closest_scr_7d_time,
    c7.lab_hadm_id AS closest_scr_7d_hadm_id,
    c30.scr AS closest_scr_30d,
    c30.charttime AS closest_scr_30d_time,
    c30.lab_hadm_id AS closest_scr_30d_hadm_id,
    coalesce(c7.scr, c30.scr) AS baseline_scr,
    coalesce(c7.charttime, c30.charttime) AS baseline_scr_time,
    CASE
        WHEN c7.scr IS NOT NULL THEN 'closest_preicu_7d_any_hadm'
        WHEN c30.scr IS NOT NULL THEN 'closest_preicu_30d_any_hadm'
        ELSE 'missing'
    END AS baseline_scr_source,
    extract(epoch FROM (c.intime - coalesce(c7.charttime, c30.charttime))) / 3600.0 AS baseline_scr_hours_before_icu,
    CASE
        WHEN coalesce(c7.charttime, c30.charttime) IS NULL THEN 'missing'
        WHEN extract(epoch FROM (c.intime - coalesce(c7.charttime, c30.charttime))) / 3600.0 < 2 THEN '<2h_before_icu'
        WHEN extract(epoch FROM (c.intime - coalesce(c7.charttime, c30.charttime))) / 3600.0 < 4 THEN '2_4h_before_icu'
        WHEN extract(epoch FROM (c.intime - coalesce(c7.charttime, c30.charttime))) / 3600.0 < 6 THEN '4_6h_before_icu'
        WHEN extract(epoch FROM (c.intime - coalesce(c7.charttime, c30.charttime))) / 3600.0 < 24 THEN '6_24h_before_icu'
        WHEN extract(epoch FROM (c.intime - coalesce(c7.charttime, c30.charttime))) / 3600.0 < 168 THEN '1_7d_before_icu'
        ELSE '7_30d_before_icu'
    END AS baseline_scr_timing_bucket,
    CASE
        WHEN coalesce(c7.lab_hadm_id, c30.lab_hadm_id) IS NULL THEN 'missing'
        WHEN coalesce(c7.lab_hadm_id, c30.lab_hadm_id) = c.hadm_id THEN 'same_index_hadm'
        ELSE 'prior_or_other_hadm'
    END AS baseline_hadm_relation,
    (coalesce(c7.charttime, c30.charttime)::date - c.procedure_chartdate)::int AS baseline_date_minus_procedure_date,
    CASE
        WHEN coalesce(c7.charttime, c30.charttime) IS NULL OR c.procedure_chartdate IS NULL THEN 'missing'
        WHEN coalesce(c7.charttime, c30.charttime)::date < c.procedure_chartdate THEN 'before_procedure_date'
        WHEN coalesce(c7.charttime, c30.charttime)::date = c.procedure_chartdate THEN 'same_procedure_date'
        ELSE 'after_procedure_date'
    END AS baseline_procedure_date_relation,
    coalesce(ps.preicu_scr_n_7d, 0) AS preicu_scr_n_7d,
    coalesce(ps.preicu_scr_n_30d, 0) AS preicu_scr_n_30d,
    ps.preicu_min_scr_30d,
    lp.last_preicu_scr,
    lp.last_preicu_scr_time,
    ar.min_scr_prior48_before_last,
    ar.min_scr_prior7_before_last,
    CASE WHEN esrd.esrd_diagnosis_flag = 1 THEN 1 ELSE 0 END AS esrd_diagnosis_flag,
    CASE WHEN rs.first_preicu_rrt_time_hourly IS NOT NULL THEN 1 ELSE 0 END AS preicu_rrt_hourly_flag,
    rs.first_preicu_rrt_time_hourly,
    rs.first_posticu_rrt_time_hourly,
    rs.first_rrt_time_0_7d_hourly,
    CASE
        WHEN lp.last_preicu_scr_time >= c.intime - interval '72 hours'
         AND (
              (ar.min_scr_prior48_before_last IS NOT NULL AND lp.last_preicu_scr - ar.min_scr_prior48_before_last >= 0.3)
              OR (ar.min_scr_prior7_before_last IS NOT NULL AND lp.last_preicu_scr / nullif(ar.min_scr_prior7_before_last, 0) >= 1.5)
         ) THEN 1
        ELSE 0
    END AS active_preicu_aki_flag,
    CASE
        WHEN coalesce(esrd.esrd_diagnosis_flag, 0) = 1 THEN 1
        WHEN rs.first_preicu_rrt_time_hourly IS NOT NULL THEN 1
        ELSE 0
    END AS esrd_or_preicu_rrt_exclusion,
    CASE
        WHEN coalesce(c7.scr, c30.scr) IS NOT NULL
         AND coalesce(esrd.esrd_diagnosis_flag, 0) = 0
         AND rs.first_preicu_rrt_time_hourly IS NULL
         AND NOT (
             lp.last_preicu_scr_time >= c.intime - interval '72 hours'
             AND (
                  (ar.min_scr_prior48_before_last IS NOT NULL AND lp.last_preicu_scr - ar.min_scr_prior48_before_last >= 0.3)
                  OR (ar.min_scr_prior7_before_last IS NOT NULL AND lp.last_preicu_scr / nullif(ar.min_scr_prior7_before_last, 0) >= 1.5)
             )
         )
        THEN 1 ELSE 0
    END AS renal_eligible_primary
FROM work.csa_vaso_tte_cohort c
LEFT JOIN closest7 c7 ON c.stay_id = c7.stay_id
LEFT JOIN closest30 c30 ON c.stay_id = c30.stay_id
LEFT JOIN preicu_summary ps ON c.stay_id = ps.stay_id
LEFT JOIN last_preicu lp ON c.stay_id = lp.stay_id
LEFT JOIN active_refs ar ON c.stay_id = ar.stay_id
LEFT JOIN esrd ON c.stay_id = esrd.stay_id
LEFT JOIN work.csa_vaso_tte_rrt_summary rs ON c.stay_id = rs.stay_id;

CREATE INDEX csa_vaso_tte_baseline_stay_idx ON work.csa_vaso_tte_baseline(stay_id);

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: compute fixed-reference and rolling-reference SCr AKI onset.'

CREATE TABLE work.csa_vaso_tte_postop_creatinine AS
SELECT
    b.subject_id,
    b.hadm_id,
    b.stay_id,
    b.intime,
    b.outtime,
    b.dischtime,
    b.deathtime,
    b.baseline_scr,
    b.renal_eligible_primary,
    l.charttime,
    l.valuenum AS scr,
    l.hours_from_icu
FROM work.csa_vaso_tte_baseline b
JOIN work.csa_vaso_tte_labs_relevant l
    ON b.stay_id = l.stay_id
   AND l.variable = 'creatinine'
WHERE l.charttime >= b.intime
  AND l.charttime < least(coalesce(b.dischtime, b.intime + interval '30 days'), b.intime + interval '30 days');

CREATE INDEX csa_vaso_tte_postop_creatinine_stay_time_idx ON work.csa_vaso_tte_postop_creatinine(stay_id, charttime);

CREATE TABLE work.csa_vaso_tte_scr_sequence AS
SELECT
    pc.*,
    prior.prior48_min_scr,
    prior.prior7_min_scr,
    CASE WHEN prior.prior48_min_scr IS NOT NULL THEN pc.scr - prior.prior48_min_scr END AS delta_from_prior48_min,
    CASE WHEN prior.prior7_min_scr IS NOT NULL THEN pc.scr / nullif(prior.prior7_min_scr, 0) END AS scr_ratio_from_prior7_min,
    CASE WHEN pc.baseline_scr IS NOT NULL THEN pc.scr / nullif(pc.baseline_scr, 0) END AS scr_ratio,
    work.csa_vaso_tte_baseline_onset_stage(pc.scr, pc.baseline_scr, pc.hours_from_icu) AS baseline_onset_stage,
    work.csa_vaso_tte_fixed_reference_stage(pc.scr, pc.baseline_scr) AS fixed_reference_stage,
    work.csa_vaso_tte_dynamic_rolling_stage(pc.scr, pc.baseline_scr, prior.prior48_min_scr) AS dynamic_rolling_stage,
    work.csa_vaso_tte_rolling_reference_stage(pc.scr, prior.prior48_min_scr, prior.prior7_min_scr) AS rolling_reference_stage,
    work.csa_vaso_tte_onset_trigger_class(pc.scr, pc.baseline_scr, pc.hours_from_icu) AS onset_trigger_class
FROM work.csa_vaso_tte_postop_creatinine pc
LEFT JOIN LATERAL (
    SELECT
        min(l.valuenum) FILTER (WHERE l.charttime >= pc.charttime - interval '48 hours') AS prior48_min_scr,
        min(l.valuenum) FILTER (WHERE l.charttime >= pc.charttime - interval '7 days') AS prior7_min_scr
    FROM work.csa_vaso_tte_labs_relevant l
    WHERE l.stay_id = pc.stay_id
      AND l.variable = 'creatinine'
      AND l.charttime < pc.charttime
      AND l.charttime >= pc.charttime - interval '7 days'
) prior ON true;

CREATE INDEX csa_vaso_tte_scr_sequence_stay_time_idx ON work.csa_vaso_tte_scr_sequence(stay_id, charttime);

CREATE TABLE work.csa_vaso_tte_scr_aki_onset AS
WITH onset_rows AS (
    SELECT *, row_number() OVER (PARTITION BY stay_id ORDER BY charttime, scr DESC) AS rn
    FROM work.csa_vaso_tte_scr_sequence
    WHERE renal_eligible_primary = 1
      AND charttime < intime + interval '7 days'
      AND baseline_onset_stage >= 1
)
SELECT
    subject_id,
    hadm_id,
    stay_id,
    intime,
    outtime,
    dischtime,
    deathtime,
    baseline_scr,
    charttime AS aki_onset_time,
    hours_from_icu AS aki_onset_hours,
    scr AS onset_scr,
    scr_ratio AS onset_scr_ratio,
    delta_from_prior48_min AS onset_delta_from_prior48_min,
    baseline_onset_stage AS onset_aki_stage,
    onset_trigger_class,
    CASE WHEN hours_from_icu <= 72 THEN 1 ELSE 0 END AS primary_csa_attribution_72h_flag
FROM onset_rows
WHERE rn = 1;

CREATE INDEX csa_vaso_tte_scr_aki_onset_stay_idx ON work.csa_vaso_tte_scr_aki_onset(stay_id);

CREATE TABLE work.csa_vaso_tte_rolling_scr_aki_onset AS
WITH onset_rows AS (
    SELECT *, row_number() OVER (PARTITION BY stay_id ORDER BY charttime, scr DESC) AS rn
    FROM work.csa_vaso_tte_scr_sequence
    WHERE renal_eligible_primary = 1
      AND charttime < intime + interval '7 days'
      AND rolling_reference_stage >= 1
)
SELECT
    subject_id,
    hadm_id,
    stay_id,
    intime,
    outtime,
    dischtime,
    deathtime,
    baseline_scr,
    charttime AS aki_onset_time,
    hours_from_icu AS aki_onset_hours,
    scr AS onset_scr,
    scr_ratio AS onset_scr_ratio,
    scr_ratio_from_prior7_min AS onset_scr_ratio_from_prior7_min,
    delta_from_prior48_min AS onset_delta_from_prior48_min,
    rolling_reference_stage AS onset_aki_stage,
    CASE WHEN work.csa_vaso_tte_fixed_reference_stage(scr, baseline_scr) = 0 THEN 1 ELSE 0 END AS rolling_onset_below_fixed_reference_stage_flag,
    CASE WHEN baseline_scr IS NOT NULL AND scr < baseline_scr THEN 1 ELSE 0 END AS onset_scr_below_baseline_flag,
    CASE WHEN hours_from_icu <= 72 THEN 1 ELSE 0 END AS primary_csa_attribution_72h_flag
FROM onset_rows
WHERE rn = 1;

CREATE INDEX csa_vaso_tte_rolling_scr_aki_onset_stay_idx ON work.csa_vaso_tte_rolling_scr_aki_onset(stay_id);

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: find first post-AKI stable low-dose vasopressor-supported decision state.'

CREATE TABLE work.csa_vaso_tte_t0_candidates AS
WITH base AS (
    SELECT
        o.*,
        rs.first_posticu_rrt_time_hourly
    FROM work.csa_vaso_tte_scr_aki_onset o
    LEFT JOIN work.csa_vaso_tte_rrt_summary rs ON o.stay_id = rs.stay_id
    WHERE o.primary_csa_attribution_72h_flag = 1
      AND o.onset_aki_stage = 1
      AND (rs.first_posticu_rrt_time_hourly IS NULL OR rs.first_posticu_rrt_time_hourly > o.aki_onset_time)
      AND (o.deathtime IS NULL OR o.deathtime > o.aki_onset_time)
), candidates AS (
    SELECT
        b.*,
        g.hour_after_aki,
        b.aki_onset_time + (g.hour_after_aki || ' hours')::interval AS candidate_t0
    FROM base b
    CROSS JOIN generate_series(0, 24) AS g(hour_after_aki)
    WHERE b.aki_onset_time + (g.hour_after_aki || ' hours')::interval <= b.outtime
      AND (b.deathtime IS NULL OR b.deathtime > b.aki_onset_time + (g.hour_after_aki || ' hours')::interval)
      AND (b.first_posticu_rrt_time_hourly IS NULL OR b.first_posticu_rrt_time_hourly > b.aki_onset_time + (g.hour_after_aki || ' hours')::interval)
      AND NOT EXISTS (
          SELECT 1
          FROM work.csa_vaso_tte_scr_sequence s
          WHERE s.stay_id = b.stay_id
            AND s.charttime > b.aki_onset_time
            AND s.charttime <= b.aki_onset_time + (g.hour_after_aki || ' hours')::interval
            AND s.fixed_reference_stage >= 2
      )
), neq_at_t0 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki,
        max(ne.norepinephrine_equivalent_dose)::numeric AS neq_dose_t0
    FROM candidates c
    JOIN :"derived_schema".norepinephrine_equivalent_dose ne
      ON ne.stay_id = c.stay_id
     AND ne.starttime <= c.candidate_t0
     AND coalesce(ne.endtime, ne.starttime) > c.candidate_t0
     AND ne.norepinephrine_equivalent_dose > 0
    GROUP BY c.stay_id, c.hour_after_aki
), neq_at_plus6 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki,
        max(ne.norepinephrine_equivalent_dose)::numeric AS neq_dose_plus6
    FROM candidates c
    JOIN :"derived_schema".norepinephrine_equivalent_dose ne
      ON ne.stay_id = c.stay_id
     AND ne.starttime <= c.candidate_t0 + interval '6 hours'
     AND coalesce(ne.endtime, ne.starttime) > c.candidate_t0 + interval '6 hours'
     AND ne.norepinephrine_equivalent_dose > 0
    GROUP BY c.stay_id, c.hour_after_aki
), map_pre3 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki,
        count(*)::int AS map_n_pre3h,
        min(coalesce(v.mbp, v.mbp_ni))::numeric AS map_min_pre3h,
        avg(coalesce(v.mbp, v.mbp_ni))::numeric AS map_mean_pre3h,
        min(v.charttime) AS map_first_time_pre3h,
        max(v.charttime) AS map_last_time_pre3h,
        avg(CASE WHEN coalesce(v.mbp, v.mbp_ni) < 60 THEN 1.0 ELSE 0.0 END)::numeric * 100 AS map_lt60_pct_pre3h
    FROM candidates c
    JOIN :"derived_schema".vitalsign v
      ON v.stay_id = c.stay_id
     AND v.charttime > c.candidate_t0 - interval '3 hours'
     AND v.charttime <= c.candidate_t0
     AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200
    GROUP BY c.stay_id, c.hour_after_aki
)
SELECT
    c.*,
    n.neq_dose_t0,
    n6.neq_dose_plus6,
    m.map_n_pre3h,
    m.map_min_pre3h,
    m.map_mean_pre3h,
    m.map_first_time_pre3h,
    m.map_last_time_pre3h,
    m.map_lt60_pct_pre3h,
    CASE WHEN n.neq_dose_t0 <= 0.20
           AND m.map_n_pre3h >= 2
           AND m.map_min_pre3h >= 65
         THEN 1 ELSE 0 END AS core_eligible_hour,
    CASE WHEN n.neq_dose_t0 <= 0.30
           AND m.map_n_pre3h >= 2
           AND m.map_mean_pre3h >= 65
           AND m.map_lt60_pct_pre3h = 0
         THEN 1 ELSE 0 END AS permissive_eligible_hour,
    CASE WHEN n.neq_dose_t0 IS NOT NULL
           AND (n6.neq_dose_plus6 IS NULL OR n6.neq_dose_plus6 <= n.neq_dose_t0 * 0.50)
         THEN 1 ELSE 0 END AS deesc50_or_stop_next6h,
    CASE WHEN n.neq_dose_t0 IS NOT NULL
           AND n6.neq_dose_plus6 IS NOT NULL
           AND n6.neq_dose_plus6 >= n.neq_dose_t0 * 0.75
         THEN 1 ELSE 0 END AS maintained_ge75_next6h
FROM candidates c
LEFT JOIN neq_at_t0 n USING (stay_id, hour_after_aki)
LEFT JOIN neq_at_plus6 n6 USING (stay_id, hour_after_aki)
LEFT JOIN map_pre3 m USING (stay_id, hour_after_aki);

CREATE INDEX csa_vaso_tte_t0_candidates_stay_hour_idx ON work.csa_vaso_tte_t0_candidates(stay_id, hour_after_aki);

CREATE TABLE work.csa_vaso_tte_t0_cohort AS
SELECT *
FROM (
    SELECT
        tc.*,
        row_number() OVER (PARTITION BY stay_id ORDER BY hour_after_aki) AS eligible_rank
    FROM work.csa_vaso_tte_t0_candidates tc
    WHERE core_eligible_hour = 1
      AND hour_after_aki <= 12
) x
WHERE eligible_rank = 1;

CREATE INDEX csa_vaso_tte_t0_cohort_stay_idx ON work.csa_vaso_tte_t0_cohort(stay_id);
CREATE INDEX csa_vaso_tte_t0_cohort_t0_idx ON work.csa_vaso_tte_t0_cohort(candidate_t0);

CREATE TABLE work.csa_vaso_tte_t0_cohort_24h_sensitivity AS
SELECT *
FROM (
    SELECT
        tc.*,
        row_number() OVER (PARTITION BY stay_id ORDER BY hour_after_aki) AS eligible_rank
    FROM work.csa_vaso_tte_t0_candidates tc
    WHERE core_eligible_hour = 1
) x
WHERE eligible_rank = 1;

CREATE INDEX csa_vaso_tte_t0_cohort_24h_sensitivity_stay_idx ON work.csa_vaso_tte_t0_cohort_24h_sensitivity(stay_id);

CREATE TABLE work.csa_vaso_tte_rolling_t0_candidates AS
WITH base AS (
    SELECT
        o.*,
        rs.first_posticu_rrt_time_hourly
    FROM work.csa_vaso_tte_rolling_scr_aki_onset o
    LEFT JOIN work.csa_vaso_tte_rrt_summary rs ON o.stay_id = rs.stay_id
    WHERE o.primary_csa_attribution_72h_flag = 1
      AND o.onset_aki_stage = 1
      AND (rs.first_posticu_rrt_time_hourly IS NULL OR rs.first_posticu_rrt_time_hourly > o.aki_onset_time)
      AND (o.deathtime IS NULL OR o.deathtime > o.aki_onset_time)
), candidates AS (
    SELECT
        b.*,
        g.hour_after_aki,
        b.aki_onset_time + (g.hour_after_aki || ' hours')::interval AS candidate_t0
    FROM base b
    CROSS JOIN generate_series(0, 24) AS g(hour_after_aki)
    WHERE b.aki_onset_time + (g.hour_after_aki || ' hours')::interval <= b.outtime
      AND (b.deathtime IS NULL OR b.deathtime > b.aki_onset_time + (g.hour_after_aki || ' hours')::interval)
      AND (b.first_posticu_rrt_time_hourly IS NULL OR b.first_posticu_rrt_time_hourly > b.aki_onset_time + (g.hour_after_aki || ' hours')::interval)
      AND NOT EXISTS (
          SELECT 1
          FROM work.csa_vaso_tte_scr_sequence s
          WHERE s.stay_id = b.stay_id
            AND s.charttime > b.aki_onset_time
            AND s.charttime <= b.aki_onset_time + (g.hour_after_aki || ' hours')::interval
            AND s.rolling_reference_stage >= 2
      )
), neq_at_t0 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki,
        max(ne.norepinephrine_equivalent_dose)::numeric AS neq_dose_t0
    FROM candidates c
    JOIN :"derived_schema".norepinephrine_equivalent_dose ne
      ON ne.stay_id = c.stay_id
     AND ne.starttime <= c.candidate_t0
     AND coalesce(ne.endtime, ne.starttime) > c.candidate_t0
     AND ne.norepinephrine_equivalent_dose > 0
    GROUP BY c.stay_id, c.hour_after_aki
), neq_at_plus6 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki,
        max(ne.norepinephrine_equivalent_dose)::numeric AS neq_dose_plus6
    FROM candidates c
    JOIN :"derived_schema".norepinephrine_equivalent_dose ne
      ON ne.stay_id = c.stay_id
     AND ne.starttime <= c.candidate_t0 + interval '6 hours'
     AND coalesce(ne.endtime, ne.starttime) > c.candidate_t0 + interval '6 hours'
     AND ne.norepinephrine_equivalent_dose > 0
    GROUP BY c.stay_id, c.hour_after_aki
), map_pre3 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki,
        count(*)::int AS map_n_pre3h,
        min(coalesce(v.mbp, v.mbp_ni))::numeric AS map_min_pre3h,
        avg(coalesce(v.mbp, v.mbp_ni))::numeric AS map_mean_pre3h,
        min(v.charttime) AS map_first_time_pre3h,
        max(v.charttime) AS map_last_time_pre3h,
        avg(CASE WHEN coalesce(v.mbp, v.mbp_ni) < 60 THEN 1.0 ELSE 0.0 END)::numeric * 100 AS map_lt60_pct_pre3h
    FROM candidates c
    JOIN :"derived_schema".vitalsign v
      ON v.stay_id = c.stay_id
     AND v.charttime > c.candidate_t0 - interval '3 hours'
     AND v.charttime <= c.candidate_t0
     AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200
    GROUP BY c.stay_id, c.hour_after_aki
)
SELECT
    c.*,
    n.neq_dose_t0,
    n6.neq_dose_plus6,
    m.map_n_pre3h,
    m.map_min_pre3h,
    m.map_mean_pre3h,
    m.map_first_time_pre3h,
    m.map_last_time_pre3h,
    m.map_lt60_pct_pre3h,
    CASE WHEN n.neq_dose_t0 <= 0.20
           AND m.map_n_pre3h >= 2
           AND m.map_min_pre3h >= 65
         THEN 1 ELSE 0 END AS core_eligible_hour,
    CASE WHEN n.neq_dose_t0 <= 0.30
           AND m.map_n_pre3h >= 2
           AND m.map_mean_pre3h >= 65
           AND m.map_lt60_pct_pre3h = 0
         THEN 1 ELSE 0 END AS permissive_eligible_hour,
    CASE WHEN n.neq_dose_t0 IS NOT NULL
           AND (n6.neq_dose_plus6 IS NULL OR n6.neq_dose_plus6 <= n.neq_dose_t0 * 0.50)
         THEN 1 ELSE 0 END AS deesc50_or_stop_next6h,
    CASE WHEN n.neq_dose_t0 IS NOT NULL
           AND n6.neq_dose_plus6 IS NOT NULL
           AND n6.neq_dose_plus6 >= n.neq_dose_t0 * 0.75
         THEN 1 ELSE 0 END AS maintained_ge75_next6h
FROM candidates c
LEFT JOIN neq_at_t0 n USING (stay_id, hour_after_aki)
LEFT JOIN neq_at_plus6 n6 USING (stay_id, hour_after_aki)
LEFT JOIN map_pre3 m USING (stay_id, hour_after_aki);

CREATE INDEX csa_vaso_tte_rolling_t0_candidates_stay_hour_idx ON work.csa_vaso_tte_rolling_t0_candidates(stay_id, hour_after_aki);

CREATE TABLE work.csa_vaso_tte_rolling_t0_cohort AS
SELECT *
FROM (
    SELECT
        tc.*,
        row_number() OVER (PARTITION BY stay_id ORDER BY hour_after_aki) AS eligible_rank
    FROM work.csa_vaso_tte_rolling_t0_candidates tc
    WHERE core_eligible_hour = 1
      AND hour_after_aki <= 12
) x
WHERE eligible_rank = 1;

CREATE INDEX csa_vaso_tte_rolling_t0_cohort_stay_idx ON work.csa_vaso_tte_rolling_t0_cohort(stay_id);

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: build outcome and audit tables.'

CREATE TABLE work.csa_vaso_tte_outcomes AS
WITH scr_outcomes AS (
    SELECT
        t.stay_id,
        max(s.fixed_reference_stage) FILTER (
            WHERE s.charttime >= t.candidate_t0
              AND s.charttime <= t.candidate_t0 + interval '7 days'
        ) AS peak_fixed_stage_t0_to_7d,
        min(s.charttime) FILTER (
            WHERE s.charttime > t.candidate_t0
              AND s.charttime <= t.candidate_t0 + interval '7 days'
              AND s.fixed_reference_stage >= 2
        ) AS first_stage2plus_time_t0_to_7d,
        count(s.charttime) FILTER (
            WHERE s.charttime > t.candidate_t0
              AND s.charttime <= t.candidate_t0 + interval '7 days'
        )::int AS scr_n_after_t0_7d
    FROM work.csa_vaso_tte_t0_cohort t
    LEFT JOIN work.csa_vaso_tte_scr_sequence s ON s.stay_id = t.stay_id
    GROUP BY t.stay_id
), rrt_outcomes AS (
    SELECT
        t.stay_id,
        min(r.rrt_time) AS first_rrt_after_t0_to_7d
    FROM work.csa_vaso_tte_t0_cohort t
    LEFT JOIN work.csa_vaso_tte_rrt_events_admission_hourly r
      ON r.index_stay_id = t.stay_id
     AND r.rrt_time > t.candidate_t0
     AND r.rrt_time <= t.candidate_t0 + interval '7 days'
    GROUP BY t.stay_id
)
SELECT
    t.subject_id,
    t.hadm_id,
    t.stay_id,
    t.aki_onset_time,
    t.candidate_t0 AS t0_time,
    t.hour_after_aki AS t0_hours_after_aki,
    t.neq_dose_t0,
    t.neq_dose_plus6,
    t.map_n_pre3h,
    t.map_min_pre3h,
    t.map_mean_pre3h,
    so.peak_fixed_stage_t0_to_7d,
    so.first_stage2plus_time_t0_to_7d,
    ro.first_rrt_after_t0_to_7d,
    so.scr_n_after_t0_7d,
    CASE WHEN coalesce(so.peak_fixed_stage_t0_to_7d, 0) >= 2 THEN 1 ELSE 0 END AS stage2plus_t0_to_7d,
    CASE WHEN ro.first_rrt_after_t0_to_7d IS NOT NULL THEN 1 ELSE 0 END AS rrt_t0_to_7d,
    CASE WHEN t.deathtime IS NOT NULL
           AND t.deathtime > t.candidate_t0
           AND t.deathtime <= t.candidate_t0 + interval '7 days'
         THEN 1 ELSE 0 END AS death_t0_to_7d,
    CASE WHEN coalesce(so.peak_fixed_stage_t0_to_7d, 0) >= 2
           OR ro.first_rrt_after_t0_to_7d IS NOT NULL
         THEN 1 ELSE 0 END AS primary_renal_progression_7d,
    CASE WHEN coalesce(so.peak_fixed_stage_t0_to_7d, 0) >= 2
           OR ro.first_rrt_after_t0_to_7d IS NOT NULL
           OR (t.deathtime IS NOT NULL
               AND t.deathtime > t.candidate_t0
               AND t.deathtime <= t.candidate_t0 + interval '7 days')
         THEN 1 ELSE 0 END AS kidney_adverse_composite_7d,
    CASE
        WHEN t.deesc50_or_stop_next6h = 1 THEN 'observed_deesc50_or_stop_by_6h'
        WHEN t.maintained_ge75_next6h = 1 THEN 'observed_continued_ge75_by_6h'
        ELSE 'observed_intermediate'
    END AS observed_strategy_proxy_6h
FROM work.csa_vaso_tte_t0_cohort t
LEFT JOIN scr_outcomes so ON t.stay_id = so.stay_id
LEFT JOIN rrt_outcomes ro ON t.stay_id = ro.stay_id;

CREATE TABLE work.csa_vaso_tte_outcomes_24h_sensitivity AS
WITH scr_outcomes AS (
    SELECT
        t.stay_id,
        max(s.fixed_reference_stage) FILTER (
            WHERE s.charttime >= t.candidate_t0
              AND s.charttime <= t.candidate_t0 + interval '7 days'
        ) AS peak_fixed_stage_t0_to_7d,
        min(s.charttime) FILTER (
            WHERE s.charttime > t.candidate_t0
              AND s.charttime <= t.candidate_t0 + interval '7 days'
              AND s.fixed_reference_stage >= 2
        ) AS first_stage2plus_time_t0_to_7d,
        count(s.charttime) FILTER (
            WHERE s.charttime > t.candidate_t0
              AND s.charttime <= t.candidate_t0 + interval '7 days'
        )::int AS scr_n_after_t0_7d
    FROM work.csa_vaso_tte_t0_cohort_24h_sensitivity t
    LEFT JOIN work.csa_vaso_tte_scr_sequence s ON s.stay_id = t.stay_id
    GROUP BY t.stay_id
), rrt_outcomes AS (
    SELECT
        t.stay_id,
        min(r.rrt_time) AS first_rrt_after_t0_to_7d
    FROM work.csa_vaso_tte_t0_cohort_24h_sensitivity t
    LEFT JOIN work.csa_vaso_tte_rrt_events_admission_hourly r
      ON r.index_stay_id = t.stay_id
     AND r.rrt_time > t.candidate_t0
     AND r.rrt_time <= t.candidate_t0 + interval '7 days'
    GROUP BY t.stay_id
)
SELECT
    t.subject_id,
    t.hadm_id,
    t.stay_id,
    t.aki_onset_time,
    t.candidate_t0 AS t0_time,
    t.hour_after_aki AS t0_hours_after_aki,
    t.neq_dose_t0,
    t.neq_dose_plus6,
    t.map_n_pre3h,
    t.map_min_pre3h,
    t.map_mean_pre3h,
    so.peak_fixed_stage_t0_to_7d,
    so.first_stage2plus_time_t0_to_7d,
    ro.first_rrt_after_t0_to_7d,
    so.scr_n_after_t0_7d,
    CASE WHEN coalesce(so.peak_fixed_stage_t0_to_7d, 0) >= 2 THEN 1 ELSE 0 END AS stage2plus_t0_to_7d,
    CASE WHEN ro.first_rrt_after_t0_to_7d IS NOT NULL THEN 1 ELSE 0 END AS rrt_t0_to_7d,
    CASE WHEN t.deathtime IS NOT NULL
           AND t.deathtime > t.candidate_t0
           AND t.deathtime <= t.candidate_t0 + interval '7 days'
         THEN 1 ELSE 0 END AS death_t0_to_7d,
    CASE WHEN coalesce(so.peak_fixed_stage_t0_to_7d, 0) >= 2
           OR ro.first_rrt_after_t0_to_7d IS NOT NULL
         THEN 1 ELSE 0 END AS primary_renal_progression_7d,
    CASE WHEN coalesce(so.peak_fixed_stage_t0_to_7d, 0) >= 2
           OR ro.first_rrt_after_t0_to_7d IS NOT NULL
           OR (t.deathtime IS NOT NULL
               AND t.deathtime > t.candidate_t0
               AND t.deathtime <= t.candidate_t0 + interval '7 days')
         THEN 1 ELSE 0 END AS kidney_adverse_composite_7d,
    CASE
        WHEN t.deesc50_or_stop_next6h = 1 THEN 'observed_deesc50_or_stop_by_6h'
        WHEN t.maintained_ge75_next6h = 1 THEN 'observed_continued_ge75_by_6h'
        ELSE 'observed_intermediate'
    END AS observed_strategy_proxy_6h
FROM work.csa_vaso_tte_t0_cohort_24h_sensitivity t
LEFT JOIN scr_outcomes so ON t.stay_id = so.stay_id
LEFT JOIN rrt_outcomes ro ON t.stay_id = ro.stay_id;

CREATE TABLE work.csa_vaso_tte_cohort_reconciliation AS
WITH rows AS (
    SELECT 1 AS step_order, '01_raw_major_cardiac_procedure_hadm' AS step, count(DISTINCT hadm_id)::bigint AS n
    FROM work.csa_vaso_tte_source_procedures
    WHERE (is_cabg OR is_valve OR is_aortic OR is_other_cardiac_surgery)
      AND NOT is_non_surgical_cardiac
      AND NOT is_support_or_transplant
    UNION ALL SELECT 2, '02_adult_time_matched_first_icu_stay', count(*)::bigint FROM work.csa_vaso_tte_cohort
    UNION ALL SELECT 3, '03_preicu_reference_scr_available', count(*) FILTER (WHERE baseline_scr IS NOT NULL)::bigint FROM work.csa_vaso_tte_baseline
    UNION ALL SELECT 4, '04_after_esrd_preicu_rrt_exclusion', count(*) FILTER (WHERE baseline_scr IS NOT NULL AND esrd_or_preicu_rrt_exclusion = 0)::bigint FROM work.csa_vaso_tte_baseline
    UNION ALL SELECT 5, '05_renal_eligible_after_active_preicu_aki_exclusion', count(*) FILTER (WHERE renal_eligible_primary = 1)::bigint FROM work.csa_vaso_tte_baseline
    UNION ALL SELECT 6, '06_scr_defined_kdigo_aki_0_7d', count(*)::bigint FROM work.csa_vaso_tte_scr_aki_onset
    UNION ALL SELECT 7, '07_scr_defined_primary_csa_aki_onset_le72h', count(*) FILTER (WHERE primary_csa_attribution_72h_flag = 1)::bigint FROM work.csa_vaso_tte_scr_aki_onset
    UNION ALL SELECT 8, '08_primary_csa_aki_stage1_alive_no_rrt_at_onset', count(*)::bigint FROM (
        SELECT o.stay_id
        FROM work.csa_vaso_tte_scr_aki_onset o
        LEFT JOIN work.csa_vaso_tte_rrt_summary rs ON o.stay_id = rs.stay_id
        WHERE o.primary_csa_attribution_72h_flag = 1
          AND o.onset_aki_stage = 1
          AND (rs.first_posticu_rrt_time_hourly IS NULL OR rs.first_posticu_rrt_time_hourly > o.aki_onset_time)
          AND (o.deathtime IS NULL OR o.deathtime > o.aki_onset_time)
    ) x
    UNION ALL SELECT 9, '09_first_stable_lowdose_vasopressor_state_0_12h_primary', count(*)::bigint FROM work.csa_vaso_tte_t0_cohort
    UNION ALL SELECT 10, '10_first_stable_lowdose_vasopressor_state_0_24h_sensitivity', count(*)::bigint FROM work.csa_vaso_tte_t0_cohort_24h_sensitivity
)
SELECT
    step_order,
    step,
    n,
    lag(n) OVER (ORDER BY step_order) AS previous_n,
    round(100.0 * n / nullif(lag(n) OVER (ORDER BY step_order), 0), 2) AS pct_previous
FROM rows
ORDER BY step_order;

CREATE TABLE work.csa_vaso_tte_cohort_reconciliation_by_strategy AS
SELECT
    observed_strategy_proxy_6h,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint AS primary_renal_progression_7d_n,
    round(100.0 * count(*) FILTER (WHERE primary_renal_progression_7d = 1) / nullif(count(*), 0), 2) AS primary_renal_progression_7d_pct,
    count(*) FILTER (WHERE kidney_adverse_composite_7d = 1)::bigint AS kidney_adverse_composite_7d_n,
    round(100.0 * count(*) FILTER (WHERE kidney_adverse_composite_7d = 1) / nullif(count(*), 0), 2) AS kidney_adverse_composite_7d_pct,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY t0_hours_after_aki)::numeric(12,2) AS median_t0_hours_after_aki,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4) AS median_neq_dose_t0
FROM work.csa_vaso_tte_outcomes
GROUP BY observed_strategy_proxy_6h;

CREATE TABLE work.csa_vaso_tte_t0_definition_audit AS
WITH exact_onset_core AS (
    SELECT
        stay_id,
        hour_after_aki,
        neq_dose_t0,
        map_min_pre3h,
        deesc50_or_stop_next6h,
        maintained_ge75_next6h
    FROM work.csa_vaso_tte_t0_candidates
    WHERE hour_after_aki = 0 AND core_eligible_hour = 1
), first_core_12h AS (
    SELECT
        stay_id,
        hour_after_aki,
        neq_dose_t0,
        map_min_pre3h,
        deesc50_or_stop_next6h,
        maintained_ge75_next6h
    FROM work.csa_vaso_tte_t0_cohort
), first_core_24h AS (
    SELECT
        stay_id,
        hour_after_aki,
        neq_dose_t0,
        map_min_pre3h,
        deesc50_or_stop_next6h,
        maintained_ge75_next6h
    FROM work.csa_vaso_tte_t0_cohort_24h_sensitivity
), first_perm_12h AS (
    SELECT
        stay_id,
        hour_after_aki,
        neq_dose_t0,
        map_min_pre3h,
        deesc50_or_stop_next6h,
        maintained_ge75_next6h
    FROM (
        SELECT tc.*, row_number() OVER (PARTITION BY stay_id ORDER BY hour_after_aki) AS rn
        FROM work.csa_vaso_tte_t0_candidates tc
        WHERE permissive_eligible_hour = 1
          AND hour_after_aki <= 12
    ) x
    WHERE rn = 1
), first_perm_24h AS (
    SELECT
        stay_id,
        hour_after_aki,
        neq_dose_t0,
        map_min_pre3h,
        deesc50_or_stop_next6h,
        maintained_ge75_next6h
    FROM (
        SELECT tc.*, row_number() OVER (PARTITION BY stay_id ORDER BY hour_after_aki) AS rn
        FROM work.csa_vaso_tte_t0_candidates tc
        WHERE permissive_eligible_hour = 1
    ) x
    WHERE rn = 1
), exact_perm AS (
    SELECT
        stay_id,
        hour_after_aki,
        neq_dose_t0,
        map_min_pre3h,
        deesc50_or_stop_next6h,
        maintained_ge75_next6h
    FROM work.csa_vaso_tte_t0_candidates
    WHERE hour_after_aki = 0 AND permissive_eligible_hour = 1
), rows AS (
    SELECT 'core_exact_aki_onset' AS t0_rule, * FROM exact_onset_core
    UNION ALL SELECT 'core_first_eligible_0_12h_primary', * FROM first_core_12h
    UNION ALL SELECT 'core_first_eligible_0_24h_sensitivity', * FROM first_core_24h
    UNION ALL SELECT 'permissive_exact_aki_onset', * FROM exact_perm
    UNION ALL SELECT 'permissive_first_eligible_0_12h_primary', * FROM first_perm_12h
    UNION ALL SELECT 'permissive_first_eligible_0_24h_sensitivity', * FROM first_perm_24h
)
SELECT
    t0_rule,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE hour_after_aki = 0)::bigint AS eligible_at_aki_onset_n,
    count(*) FILTER (WHERE hour_after_aki > 0)::bigint AS first_after_aki_onset_n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY hour_after_aki)::numeric(12,2) AS median_hour_after_aki,
    count(*) FILTER (WHERE hour_after_aki <= 6)::bigint AS within_6h_n,
    count(*) FILTER (WHERE hour_after_aki <= 12)::bigint AS within_12h_n,
    count(*) FILTER (WHERE deesc50_or_stop_next6h = 1)::bigint AS deesc50_or_stop_next6h_n,
    count(*) FILTER (WHERE maintained_ge75_next6h = 1)::bigint AS maintained_ge75_next6h_n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4) AS median_neq_dose_t0,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY map_min_pre3h)::numeric(12,2) AS median_map_min_pre3h
FROM rows
GROUP BY t0_rule;

CREATE TABLE work.csa_vaso_tte_aki_definition_audit AS
WITH renal AS (
    SELECT count(*)::bigint AS n FROM work.csa_vaso_tte_baseline WHERE renal_eligible_primary = 1
), scr AS (
    SELECT
        count(*)::bigint AS scr_aki_0_7d_n,
        count(*) FILTER (WHERE primary_csa_attribution_72h_flag = 1)::bigint AS scr_primary_72h_n,
        count(*) FILTER (WHERE primary_csa_attribution_72h_flag = 1 AND onset_aki_stage = 1)::bigint AS scr_primary_72h_stage1_n,
        count(*) FILTER (WHERE primary_csa_attribution_72h_flag = 1 AND onset_aki_stage >= 2)::bigint AS scr_primary_72h_stage2plus_at_onset_n
    FROM work.csa_vaso_tte_scr_aki_onset
), rolling AS (
    SELECT
        count(*)::bigint AS rolling_aki_0_7d_n,
        count(*) FILTER (WHERE primary_csa_attribution_72h_flag = 1)::bigint AS rolling_primary_72h_n,
        count(*) FILTER (WHERE primary_csa_attribution_72h_flag = 1 AND onset_aki_stage = 1)::bigint AS rolling_primary_72h_stage1_n
    FROM work.csa_vaso_tte_rolling_scr_aki_onset
), concordance AS (
    SELECT
        count(*) FILTER (WHERE f.stay_id IS NOT NULL AND r.stay_id IS NOT NULL)::bigint AS fixed_and_rolling_n,
        count(*) FILTER (WHERE f.stay_id IS NOT NULL AND r.stay_id IS NULL)::bigint AS fixed_only_n,
        count(*) FILTER (WHERE f.stay_id IS NULL AND r.stay_id IS NOT NULL)::bigint AS rolling_only_n,
        count(*) FILTER (WHERE f.stay_id IS NULL AND r.stay_id IS NOT NULL AND r.onset_scr_below_baseline_flag = 1)::bigint AS rolling_only_below_baseline_n
    FROM work.csa_vaso_tte_scr_aki_onset f
    FULL OUTER JOIN work.csa_vaso_tte_rolling_scr_aki_onset r USING (stay_id)
)
SELECT 'renal_eligible_primary' AS metric, n, 'denominator after baseline SCr, ESRD/pre-ICU RRT, active pre-ICU AKI exclusions' AS definition_note FROM renal
UNION ALL SELECT 'primary_fixed_reference_scr_aki_0_7d', scr_aki_0_7d_n, 'SCr-only operational CSA-AKI phenotype: fixed pre-ICU reference +0.3 within ICU 0-48h or ratio >=1.5 within ICU 0-7d; RRT not used as onset' FROM scr
UNION ALL SELECT 'primary_csa_aki_onset_le72h', scr_primary_72h_n, 'primary cardiac-surgery attribution window' FROM scr
UNION ALL SELECT 'primary_csa_aki_le72h_stage1_at_onset', scr_primary_72h_stage1_n, 'candidate pool for vasopressor-support TTE before T0 eligibility' FROM scr
UNION ALL SELECT 'primary_csa_aki_le72h_stage2plus_at_onset', scr_primary_72h_stage2plus_at_onset_n, 'excluded from stage-1 TTE entry' FROM scr
UNION ALL SELECT 'rolling_reference_scr_aki_0_7d_audit_only', rolling_aki_0_7d_n, 'rolling 48h/7d SCr-reference phenotype; audit only, not primary onset' FROM rolling
UNION ALL SELECT 'rolling_reference_csa_aki_le72h_audit_only', rolling_primary_72h_n, 'rolling phenotype within CSA attribution window; audit only' FROM rolling
UNION ALL SELECT 'rolling_reference_csa_aki_le72h_stage1_audit_only', rolling_primary_72h_stage1_n, 'rolling phenotype stage-1 pool before T0 eligibility; audit only' FROM rolling
UNION ALL SELECT 'fixed_and_rolling_intersection', fixed_and_rolling_n, 'patients meeting both fixed-reference and rolling-reference SCr AKI onset definitions within 0-7d' FROM concordance
UNION ALL SELECT 'fixed_only_not_rolling', fixed_only_n, 'fixed-reference only phenotype' FROM concordance
UNION ALL SELECT 'rolling_only_not_fixed', rolling_only_n, 'rolling-reference only phenotype; inspect for dilution/rebound' FROM concordance
UNION ALL SELECT 'rolling_only_below_baseline_at_onset', rolling_only_below_baseline_n, 'rolling-only patients whose onset SCr is still below fixed pre-ICU baseline' FROM concordance;

CREATE TABLE work.csa_vaso_tte_aki_concordance_audit AS
WITH f AS (
    SELECT stay_id, aki_onset_time AS fixed_onset_time, onset_aki_stage AS fixed_onset_stage
    FROM work.csa_vaso_tte_scr_aki_onset
), r AS (
    SELECT
        stay_id,
        aki_onset_time AS rolling_onset_time,
        onset_aki_stage AS rolling_onset_stage,
        onset_scr_below_baseline_flag,
        rolling_onset_below_fixed_reference_stage_flag
    FROM work.csa_vaso_tte_rolling_scr_aki_onset
), joined AS (
    SELECT
        coalesce(f.stay_id, r.stay_id) AS stay_id,
        f.fixed_onset_time,
        r.rolling_onset_time,
        f.fixed_onset_stage,
        r.rolling_onset_stage,
        r.onset_scr_below_baseline_flag,
        r.rolling_onset_below_fixed_reference_stage_flag,
        extract(epoch FROM (r.rolling_onset_time - f.fixed_onset_time)) / 3600.0 AS rolling_minus_fixed_hours
    FROM f
    FULL OUTER JOIN r USING (stay_id)
), rolling_t0 AS (
    SELECT
        count(*)::bigint AS n,
        count(*) FILTER (WHERE deesc50_or_stop_next6h = 1)::bigint AS deesc50_or_stop_next6h_n,
        count(*) FILTER (WHERE maintained_ge75_next6h = 1)::bigint AS maintained_ge75_next6h_n
    FROM work.csa_vaso_tte_rolling_t0_cohort
)
SELECT
    'fixed_and_rolling_intersection' AS metric,
    count(*) FILTER (WHERE fixed_onset_time IS NOT NULL AND rolling_onset_time IS NOT NULL)::bigint AS n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY rolling_minus_fixed_hours) FILTER (WHERE fixed_onset_time IS NOT NULL AND rolling_onset_time IS NOT NULL)::numeric(12,2) AS median_hours_rolling_minus_fixed,
    percentile_cont(0.25) WITHIN GROUP (ORDER BY rolling_minus_fixed_hours) FILTER (WHERE fixed_onset_time IS NOT NULL AND rolling_onset_time IS NOT NULL)::numeric(12,2) AS p25_hours_rolling_minus_fixed,
    percentile_cont(0.75) WITHIN GROUP (ORDER BY rolling_minus_fixed_hours) FILTER (WHERE fixed_onset_time IS NOT NULL AND rolling_onset_time IS NOT NULL)::numeric(12,2) AS p75_hours_rolling_minus_fixed,
    'negative values mean rolling onset occurred before fixed-reference onset' AS note
FROM joined
UNION ALL SELECT
    'rolling_before_fixed',
    count(*) FILTER (WHERE fixed_onset_time IS NOT NULL AND rolling_onset_time IS NOT NULL AND rolling_onset_time < fixed_onset_time)::bigint,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY rolling_minus_fixed_hours) FILTER (WHERE fixed_onset_time IS NOT NULL AND rolling_onset_time IS NOT NULL AND rolling_onset_time < fixed_onset_time)::numeric(12,2),
    percentile_cont(0.25) WITHIN GROUP (ORDER BY rolling_minus_fixed_hours) FILTER (WHERE fixed_onset_time IS NOT NULL AND rolling_onset_time IS NOT NULL AND rolling_onset_time < fixed_onset_time)::numeric(12,2),
    percentile_cont(0.75) WITHIN GROUP (ORDER BY rolling_minus_fixed_hours) FILTER (WHERE fixed_onset_time IS NOT NULL AND rolling_onset_time IS NOT NULL AND rolling_onset_time < fixed_onset_time)::numeric(12,2),
    'rolling onset precedes fixed-reference onset'
FROM joined
UNION ALL SELECT
    'fixed_only_not_rolling',
    count(*) FILTER (WHERE fixed_onset_time IS NOT NULL AND rolling_onset_time IS NULL)::bigint,
    NULL::numeric, NULL::numeric, NULL::numeric,
    'fixed-reference only phenotype'
FROM joined
UNION ALL SELECT
    'rolling_only_not_fixed',
    count(*) FILTER (WHERE fixed_onset_time IS NULL AND rolling_onset_time IS NOT NULL)::bigint,
    NULL::numeric, NULL::numeric, NULL::numeric,
    'rolling-reference only phenotype'
FROM joined
UNION ALL SELECT
    'rolling_only_below_baseline_at_onset',
    count(*) FILTER (WHERE fixed_onset_time IS NULL AND rolling_onset_time IS NOT NULL AND onset_scr_below_baseline_flag = 1)::bigint,
    NULL::numeric, NULL::numeric, NULL::numeric,
    'rolling-only onset SCr below fixed pre-ICU baseline'
FROM joined
UNION ALL SELECT
    'rolling_t0_core_first_eligible_0_12h',
    n,
    NULL::numeric, NULL::numeric, NULL::numeric,
    'rolling phenotype T0 cohort; de-escalation=' || deesc50_or_stop_next6h_n || ', continued=' || maintained_ge75_next6h_n
FROM rolling_t0;

CREATE TABLE work.csa_vaso_tte_data_availability_audit AS
WITH t AS (
    SELECT * FROM work.csa_vaso_tte_t0_cohort
), lactate AS (
    SELECT
        t.stay_id,
        max(CASE WHEN l.variable = 'lactate' AND l.charttime > t.candidate_t0 - interval '6 hours' AND l.charttime <= t.candidate_t0 THEN 1 ELSE 0 END) AS lactate_pre6h,
        max(CASE WHEN l.variable = 'lactate' AND l.charttime > t.candidate_t0 AND l.charttime <= t.candidate_t0 + interval '6 hours' THEN 1 ELSE 0 END) AS lactate_post6h
    FROM t
    LEFT JOIN work.csa_vaso_tte_labs_relevant l ON t.stay_id = l.stay_id
    GROUP BY t.stay_id
), urine AS (
    SELECT
        t.stay_id,
        max(CASE WHEN oe.charttime > t.candidate_t0 AND oe.charttime <= t.candidate_t0 + interval '6 hours' AND oe.value > 0 THEN 1 ELSE 0 END) AS urine_post6h
    FROM t
    LEFT JOIN :"icu_schema".outputevents oe ON t.stay_id = oe.stay_id
    LEFT JOIN :"icu_schema".d_items di ON oe.itemid = di.itemid
    WHERE oe.itemid IS NULL OR lower(coalesce(di.label, '')) ~ '(foley|void|condom cath|straight cath|suprapubic|nephrostomy|ileoconduit|or urine|pacu urine|urine)'
    GROUP BY t.stay_id
), map_post AS (
    SELECT
        t.stay_id,
        max(CASE WHEN v.charttime > t.candidate_t0 AND v.charttime <= t.candidate_t0 + interval '6 hours' AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200 THEN 1 ELSE 0 END) AS map_post6h
    FROM t
    LEFT JOIN :"derived_schema".vitalsign v ON t.stay_id = v.stay_id
    GROUP BY t.stay_id
)
SELECT 't0_map_pre3h_required' AS variable, count(*)::bigint AS denominator_n, count(*) FILTER (WHERE map_n_pre3h >= 2)::bigint AS available_n, round(100.0 * count(*) FILTER (WHERE map_n_pre3h >= 2) / nullif(count(*),0), 2) AS available_pct FROM t
UNION ALL SELECT 't0_neq_dose_required', count(*)::bigint, count(*) FILTER (WHERE neq_dose_t0 IS NOT NULL)::bigint, round(100.0 * count(*) FILTER (WHERE neq_dose_t0 IS NOT NULL) / nullif(count(*),0), 2) FROM t
UNION ALL SELECT 'map_post0_6h', count(*)::bigint, sum(map_post6h)::bigint, round(100.0 * avg(map_post6h), 2) FROM map_post
UNION ALL SELECT 'urine_post0_6h', count(*)::bigint, sum(urine_post6h)::bigint, round(100.0 * avg(urine_post6h), 2) FROM urine
UNION ALL SELECT 'lactate_pre6h', count(*)::bigint, sum(lactate_pre6h)::bigint, round(100.0 * avg(lactate_pre6h), 2) FROM lactate
UNION ALL SELECT 'lactate_post0_6h', count(*)::bigint, sum(lactate_post6h)::bigint, round(100.0 * avg(lactate_post6h), 2) FROM lactate;

CREATE TABLE work.csa_vaso_tte_baseline_provenance_audit AS
WITH denom AS (
    SELECT count(*) FILTER (WHERE baseline_scr IS NOT NULL)::numeric AS baseline_available_n
    FROM work.csa_vaso_tte_baseline
), rows AS (
    SELECT
        'baseline_source' AS audit_domain,
        baseline_scr_source AS stratum,
        count(*)::bigint AS n,
        count(*) FILTER (WHERE renal_eligible_primary = 1)::bigint AS renal_eligible_n,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2) AS median_hours_before_icu,
        percentile_cont(0.25) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2) AS p25_hours_before_icu,
        percentile_cont(0.75) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2) AS p75_hours_before_icu
    FROM work.csa_vaso_tte_baseline
    GROUP BY baseline_scr_source
    UNION ALL
    SELECT
        'baseline_timing_bucket',
        baseline_scr_timing_bucket,
        count(*)::bigint,
        count(*) FILTER (WHERE renal_eligible_primary = 1)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2),
        percentile_cont(0.25) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2),
        percentile_cont(0.75) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2)
    FROM work.csa_vaso_tte_baseline
    GROUP BY baseline_scr_timing_bucket
    UNION ALL
    SELECT
        'baseline_hadm_relation',
        baseline_hadm_relation,
        count(*)::bigint,
        count(*) FILTER (WHERE renal_eligible_primary = 1)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2),
        percentile_cont(0.25) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2),
        percentile_cont(0.75) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2)
    FROM work.csa_vaso_tte_baseline
    GROUP BY baseline_hadm_relation
    UNION ALL
    SELECT
        'baseline_procedure_date_relation',
        baseline_procedure_date_relation,
        count(*)::bigint,
        count(*) FILTER (WHERE renal_eligible_primary = 1)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2),
        percentile_cont(0.25) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2),
        percentile_cont(0.75) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2)
    FROM work.csa_vaso_tte_baseline
    GROUP BY baseline_procedure_date_relation
    UNION ALL
    SELECT
        'summary',
        'baseline_available',
        count(*)::bigint,
        count(*) FILTER (WHERE renal_eligible_primary = 1)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2),
        percentile_cont(0.25) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2),
        percentile_cont(0.75) WITHIN GROUP (ORDER BY baseline_scr_hours_before_icu)::numeric(12,2)
    FROM work.csa_vaso_tte_baseline
    WHERE baseline_scr IS NOT NULL
)
SELECT
    audit_domain,
    stratum,
    n,
    renal_eligible_n,
    round(100.0 * n / nullif(d.baseline_available_n, 0), 2) AS pct_of_baseline_available,
    median_hours_before_icu,
    p25_hours_before_icu,
    p75_hours_before_icu
FROM rows
CROSS JOIN denom d;

CREATE TABLE work.csa_vaso_tte_cardiac_surgery_cohort_validation AS
WITH denom AS (
    SELECT count(*)::numeric AS n FROM work.csa_vaso_tte_cohort
), base AS (
    SELECT
        *,
        (intime::date - procedure_chartdate)::int AS procedure_to_icu_date_diff,
        CASE
            WHEN first_careunit ~* '(cardiac|cardiovascular|coronary|csru|cvicu)' THEN 'cardiac_careunit_label'
            ELSE 'other_careunit_label'
        END AS cardiac_careunit_flag
    FROM work.csa_vaso_tte_cohort
), rows AS (
    SELECT 'surgery_type' AS audit_domain, surgery_type AS stratum, count(*)::bigint AS n,
           NULL::numeric AS median_procedure_to_icu_days,
           NULL::numeric AS p25_procedure_to_icu_days,
           NULL::numeric AS p75_procedure_to_icu_days
    FROM base
    GROUP BY surgery_type
    UNION ALL
    SELECT 'first_careunit', first_careunit, count(*)::bigint, NULL::numeric, NULL::numeric, NULL::numeric
    FROM base
    GROUP BY first_careunit
    UNION ALL
    SELECT 'cardiac_careunit_flag', cardiac_careunit_flag, count(*)::bigint, NULL::numeric, NULL::numeric, NULL::numeric
    FROM base
    GROUP BY cardiac_careunit_flag
    UNION ALL
    SELECT 'procedure_to_icu_date_diff', procedure_to_icu_date_diff::text, count(*)::bigint, NULL::numeric, NULL::numeric, NULL::numeric
    FROM base
    GROUP BY procedure_to_icu_date_diff
    UNION ALL
    SELECT
        'summary',
        'all_cohort',
        count(*)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY procedure_to_icu_date_diff)::numeric(12,2),
        percentile_cont(0.25) WITHIN GROUP (ORDER BY procedure_to_icu_date_diff)::numeric(12,2),
        percentile_cont(0.75) WITHIN GROUP (ORDER BY procedure_to_icu_date_diff)::numeric(12,2)
    FROM base
)
SELECT
    rows.audit_domain,
    rows.stratum,
    rows.n,
    round(100.0 * rows.n / nullif(d.n, 0), 2) AS pct_of_cohort,
    rows.median_procedure_to_icu_days,
    rows.p25_procedure_to_icu_days,
    rows.p75_procedure_to_icu_days
FROM rows
CROSS JOIN denom d;

CREATE TABLE work.csa_vaso_tte_map_coverage_audit AS
WITH map_points AS (
    SELECT
        t.stay_id,
        v.charttime,
        lag(v.charttime) OVER (PARTITION BY t.stay_id ORDER BY v.charttime) AS prev_charttime
    FROM work.csa_vaso_tte_t0_cohort t
    JOIN :"derived_schema".vitalsign v
      ON v.stay_id = t.stay_id
     AND v.charttime > t.candidate_t0 - interval '3 hours'
     AND v.charttime <= t.candidate_t0
     AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200
), per_stay AS (
    SELECT
        t.stay_id,
        count(mp.charttime)::int AS map_n_pre3h,
        extract(epoch FROM (max(mp.charttime) - min(mp.charttime))) / 60.0 AS map_span_minutes,
        max(extract(epoch FROM (mp.charttime - mp.prev_charttime)) / 60.0) AS map_max_gap_minutes
    FROM work.csa_vaso_tte_t0_cohort t
    LEFT JOIN map_points mp ON t.stay_id = mp.stay_id
    GROUP BY t.stay_id
), denom AS (
    SELECT count(*)::numeric AS n FROM per_stay
)
SELECT
    rows.metric,
    rows.n,
    round(100.0 * rows.n / nullif(d.n, 0), 2) AS pct_of_t0_cohort,
    rows.median_map_n_pre3h,
    rows.median_map_span_minutes,
    rows.median_map_max_gap_minutes
FROM (
    SELECT
        'map_n_pre3h_ge2' AS metric,
        count(*) FILTER (WHERE map_n_pre3h >= 2)::bigint AS n,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_n_pre3h)::numeric(12,2) AS median_map_n_pre3h,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_span_minutes)::numeric(12,2) AS median_map_span_minutes,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_max_gap_minutes)::numeric(12,2) AS median_map_max_gap_minutes
    FROM per_stay
    UNION ALL SELECT
        'map_span_ge120min',
        count(*) FILTER (WHERE map_span_minutes >= 120)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_n_pre3h)::numeric(12,2),
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_span_minutes)::numeric(12,2),
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_max_gap_minutes)::numeric(12,2)
    FROM per_stay
    UNION ALL SELECT
        'map_span_ge150min',
        count(*) FILTER (WHERE map_span_minutes >= 150)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_n_pre3h)::numeric(12,2),
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_span_minutes)::numeric(12,2),
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_max_gap_minutes)::numeric(12,2)
    FROM per_stay
    UNION ALL SELECT
        'map_max_gap_le60min',
        count(*) FILTER (WHERE map_max_gap_minutes <= 60)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_n_pre3h)::numeric(12,2),
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_span_minutes)::numeric(12,2),
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_max_gap_minutes)::numeric(12,2)
    FROM per_stay
    UNION ALL SELECT
        'map_max_gap_le90min',
        count(*) FILTER (WHERE map_max_gap_minutes <= 90)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_n_pre3h)::numeric(12,2),
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_span_minutes)::numeric(12,2),
        percentile_cont(0.5) WITHIN GROUP (ORDER BY map_max_gap_minutes)::numeric(12,2)
    FROM per_stay
) rows
CROSS JOIN denom d;

CREATE TABLE work.csa_vaso_tte_t0_window_outcome_audit AS
WITH primary_rows AS (
    SELECT 'primary_0_12h' AS t0_window, * FROM work.csa_vaso_tte_outcomes
), sensitivity_rows AS (
    SELECT 'sensitivity_0_24h' AS t0_window, * FROM work.csa_vaso_tte_outcomes_24h_sensitivity
), stacked AS (
    SELECT * FROM primary_rows
    UNION ALL
    SELECT * FROM sensitivity_rows
), grouped AS (
    SELECT
        t0_window,
        observed_strategy_proxy_6h,
        count(*)::bigint AS n,
        count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint AS renal_progression_7d_n,
        count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint AS new_rrt_7d_n,
        count(*) FILTER (WHERE death_t0_to_7d = 1)::bigint AS inhospital_death_7d_n,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY t0_hours_after_aki)::numeric(12,2) AS median_t0_hours_after_aki,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4) AS median_neq_dose_t0
    FROM stacked
    GROUP BY t0_window, observed_strategy_proxy_6h
    UNION ALL
    SELECT
        t0_window,
        'ALL',
        count(*)::bigint,
        count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint,
        count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint,
        count(*) FILTER (WHERE death_t0_to_7d = 1)::bigint,
        percentile_cont(0.5) WITHIN GROUP (ORDER BY t0_hours_after_aki)::numeric(12,2),
        percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4)
    FROM stacked
    GROUP BY t0_window
)
SELECT
    *,
    round(100.0 * renal_progression_7d_n / nullif(n, 0), 2) AS renal_progression_7d_pct,
    round(100.0 * new_rrt_7d_n / nullif(n, 0), 2) AS new_rrt_7d_pct,
    round(100.0 * inhospital_death_7d_n / nullif(n, 0), 2) AS inhospital_death_7d_pct
FROM grouped;

CREATE TABLE work.csa_vaso_tte_rrt_t0_window_audit AS
WITH event_truth AS (
    SELECT
        o.stay_id,
        min(r.rrt_time) AS first_rrt_after_t0_to_7d
    FROM work.csa_vaso_tte_outcomes o
    JOIN work.csa_vaso_tte_rrt_events_admission_hourly r
      ON r.index_stay_id = o.stay_id
     AND r.rrt_time > o.t0_time
     AND r.rrt_time <= o.t0_time + interval '7 days'
    GROUP BY o.stay_id
), expected AS (
    SELECT
        o.stay_id,
        o.rrt_t0_to_7d,
        CASE WHEN e.first_rrt_after_t0_to_7d IS NOT NULL THEN 1 ELSE 0 END AS expected_rrt_t0_to_7d
    FROM work.csa_vaso_tte_outcomes o
    LEFT JOIN event_truth e ON o.stay_id = e.stay_id
)
SELECT
    count(*) FILTER (WHERE rrt_t0_to_7d IS DISTINCT FROM expected_rrt_t0_to_7d)::bigint AS mismatch_n,
    count(*) FILTER (WHERE expected_rrt_t0_to_7d = 1)::bigint AS event_truth_rrt_n,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint AS outcome_rrt_n,
    'primary_0_12h outcome must match complete RRT events in T0 to T0+7d window' AS note
FROM expected;

CREATE TABLE work.csa_vaso_tte_admission_rrt_t0_window_audit AS
WITH index_truth AS (
    SELECT
        o.stay_id,
        min(r.rrt_time) AS first_index_rrt_after_t0_to_7d
    FROM work.csa_vaso_tte_outcomes o
    JOIN work.csa_vaso_tte_rrt_events_hourly r
      ON r.stay_id = o.stay_id
     AND r.rrt_time > o.t0_time
     AND r.rrt_time <= o.t0_time + interval '7 days'
    GROUP BY o.stay_id
), admission_truth AS (
    SELECT
        o.stay_id,
        min(r.rrt_time) AS first_admission_rrt_after_t0_to_7d
    FROM work.csa_vaso_tte_outcomes o
    JOIN work.csa_vaso_tte_rrt_events_admission_hourly r
      ON r.index_stay_id = o.stay_id
     AND r.rrt_time > o.t0_time
     AND r.rrt_time <= o.t0_time + interval '7 days'
    GROUP BY o.stay_id
), joined AS (
    SELECT
        o.stay_id,
        i.first_index_rrt_after_t0_to_7d,
        a.first_admission_rrt_after_t0_to_7d,
        o.rrt_t0_to_7d
    FROM work.csa_vaso_tte_outcomes o
    LEFT JOIN index_truth i ON o.stay_id = i.stay_id
    LEFT JOIN admission_truth a ON o.stay_id = a.stay_id
)
SELECT
    count(*) FILTER (WHERE first_index_rrt_after_t0_to_7d IS NOT NULL)::bigint AS index_stay_rrt_n,
    count(*) FILTER (WHERE first_admission_rrt_after_t0_to_7d IS NOT NULL)::bigint AS admission_level_rrt_n,
    count(*) FILTER (WHERE first_index_rrt_after_t0_to_7d IS NULL AND first_admission_rrt_after_t0_to_7d IS NOT NULL)::bigint AS added_by_admission_linkage_n,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint AS outcome_rrt_n,
    count(*) FILTER (
        WHERE rrt_t0_to_7d IS DISTINCT FROM CASE WHEN first_admission_rrt_after_t0_to_7d IS NOT NULL THEN 1 ELSE 0 END
    )::bigint AS mismatch_n
FROM joined;

CREATE TABLE work.csa_vaso_tte_plus6_null_patient_audit AS
WITH base AS (
    SELECT
        o.*,
        t.outtime AS icu_outtime,
        t.dischtime AS hospital_dischtime,
        t.deathtime AS admission_deathtime,
        o.t0_time + interval '6 hours' AS plus6_time
    FROM work.csa_vaso_tte_outcomes o
    JOIN work.csa_vaso_tte_t0_cohort t USING (stay_id)
), pressor_window AS (
    SELECT
        b.stay_id,
        max(ne.norepinephrine_equivalent_dose) FILTER (
            WHERE ne.starttime <= b.plus6_time
              AND coalesce(ne.endtime, ne.starttime) > b.plus6_time
        )::numeric AS neq_dose_plus6_rederived,
        min(ne.starttime) FILTER (
            WHERE ne.starttime < b.plus6_time
              AND coalesce(ne.endtime, ne.starttime) > b.t0_time
        ) AS first_pressor_start_t0_to_plus6,
        max(coalesce(ne.endtime, ne.starttime)) FILTER (
            WHERE ne.starttime < b.plus6_time
              AND coalesce(ne.endtime, ne.starttime) > b.t0_time
        ) AS last_pressor_observed_time_t0_to_plus6,
        count(*) FILTER (
            WHERE ne.starttime < b.plus6_time
              AND coalesce(ne.endtime, ne.starttime) > b.t0_time
        )::int AS pressor_interval_n_t0_to_plus6
    FROM base b
    LEFT JOIN :"derived_schema".norepinephrine_equivalent_dose ne
      ON ne.stay_id = b.stay_id
     AND ne.norepinephrine_equivalent_dose > 0
     AND ne.starttime < b.plus6_time
     AND coalesce(ne.endtime, ne.starttime) > b.t0_time
    GROUP BY b.stay_id
), renal_event AS (
    SELECT
        b.stay_id,
        least(
            coalesce(b.first_stage2plus_time_t0_to_7d, 'infinity'::timestamp),
            coalesce(b.first_rrt_after_t0_to_7d, 'infinity'::timestamp)
        ) AS first_renal_event_time_t0_to_7d
    FROM base b
)
SELECT
    b.subject_id,
    b.hadm_id,
    b.stay_id,
    b.t0_time,
    b.plus6_time,
    b.observed_strategy_proxy_6h,
    b.neq_dose_t0,
    b.neq_dose_plus6,
    pw.neq_dose_plus6_rederived,
    pw.first_pressor_start_t0_to_plus6,
    pw.last_pressor_observed_time_t0_to_plus6,
    pw.pressor_interval_n_t0_to_plus6,
    b.icu_outtime,
    b.hospital_dischtime,
    b.admission_deathtime,
    b.first_stage2plus_time_t0_to_7d,
    b.first_rrt_after_t0_to_7d,
    CASE WHEN b.neq_dose_plus6 IS NOT NULL THEN 'active_pressor_at_plus6' ELSE 'no_active_pressor_at_plus6' END AS plus6_status,
    CASE
        WHEN b.neq_dose_plus6 IS NOT NULL THEN NULL::text
        WHEN b.admission_deathtime IS NOT NULL AND b.admission_deathtime <= b.plus6_time THEN 'death_before_plus6'
        WHEN re.first_renal_event_time_t0_to_7d <= b.plus6_time THEN 'renal_progression_or_rrt_before_plus6'
        WHEN b.icu_outtime <= b.plus6_time THEN 'icu_discharge_before_plus6'
        WHEN pw.last_pressor_observed_time_t0_to_plus6 IS NOT NULL
         AND pw.last_pressor_observed_time_t0_to_plus6 <= b.plus6_time THEN 'source_observed_no_active_pressor_at_plus6_in_icu'
        ELSE 'unexplained_no_active_interval_at_plus6'
    END AS plus6_null_class
FROM base b
LEFT JOIN pressor_window pw ON b.stay_id = pw.stay_id
LEFT JOIN renal_event re ON b.stay_id = re.stay_id;

CREATE TABLE work.csa_vaso_tte_plus6_null_decomposition_audit AS
SELECT
    observed_strategy_proxy_6h,
    coalesce(plus6_null_class, plus6_status) AS plus6_class,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE neq_dose_plus6 IS NULL)::bigint AS plus6_null_n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4) AS median_neq_dose_t0
FROM work.csa_vaso_tte_plus6_null_patient_audit
GROUP BY observed_strategy_proxy_6h, coalesce(plus6_null_class, plus6_status);

CREATE TABLE work.csa_vaso_tte_observation_discharge_patient_audit AS
WITH base AS (
    SELECT
        o.*,
        t.outtime AS icu_outtime,
        t.dischtime AS hospital_dischtime,
        t.deathtime AS admission_deathtime,
        least(
            coalesce(o.first_stage2plus_time_t0_to_7d, 'infinity'::timestamp),
            coalesce(o.first_rrt_after_t0_to_7d, 'infinity'::timestamp)
        ) AS first_renal_event_time_t0_to_7d
    FROM work.csa_vaso_tte_outcomes o
    JOIN work.csa_vaso_tte_t0_cohort t USING (stay_id)
), last_scr AS (
    SELECT
        b.stay_id,
        max(s.charttime) AS last_scr_time_t0_to_7d
    FROM base b
    LEFT JOIN work.csa_vaso_tte_scr_sequence s
      ON s.stay_id = b.stay_id
     AND s.charttime > b.t0_time
     AND s.charttime <= b.t0_time + interval '7 days'
    GROUP BY b.stay_id
)
SELECT
    b.*,
    ls.last_scr_time_t0_to_7d,
    extract(epoch FROM (least(b.icu_outtime, b.t0_time + interval '7 days') - b.t0_time)) / 3600.0 AS icu_observable_hours_after_t0,
    extract(epoch FROM (least(coalesce(b.hospital_dischtime, b.t0_time + interval '7 days'), b.t0_time + interval '7 days') - b.t0_time)) / 3600.0 AS hospital_observable_hours_after_t0,
    CASE WHEN b.icu_outtime <= b.t0_time + interval '6 hours' THEN 1 ELSE 0 END AS icu_discharge_before_plus6,
    CASE WHEN b.icu_outtime <= b.t0_time + interval '7 days' THEN 1 ELSE 0 END AS icu_discharge_before_7d,
    CASE WHEN b.hospital_dischtime <= b.t0_time + interval '7 days'
           AND (b.admission_deathtime IS NULL OR b.admission_deathtime > b.hospital_dischtime)
         THEN 1 ELSE 0 END AS alive_hospital_discharge_before_7d,
    CASE WHEN b.hospital_dischtime <= b.t0_time + interval '7 days'
           AND (b.admission_deathtime IS NULL OR b.admission_deathtime > b.hospital_dischtime)
           AND b.hospital_dischtime < b.first_renal_event_time_t0_to_7d
         THEN 1 ELSE 0 END AS alive_hospital_discharge_before_renal_progression_7d
FROM base b
LEFT JOIN last_scr ls ON b.stay_id = ls.stay_id;

CREATE TABLE work.csa_vaso_tte_observation_discharge_audit AS
SELECT
    observed_strategy_proxy_6h,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE icu_discharge_before_plus6 = 1)::bigint AS icu_discharge_before_plus6_n,
    count(*) FILTER (WHERE alive_hospital_discharge_before_7d = 1)::bigint AS alive_hospital_discharge_before_7d_n,
    count(*) FILTER (WHERE alive_hospital_discharge_before_renal_progression_7d = 1)::bigint AS alive_hospital_discharge_before_renal_progression_7d_n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY scr_n_after_t0_7d)::numeric(12,2) AS median_scr_n_after_t0_7d,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY hospital_observable_hours_after_t0)::numeric(12,2) AS median_hospital_observable_hours_after_t0,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY icu_observable_hours_after_t0)::numeric(12,2) AS median_icu_observable_hours_after_t0
FROM work.csa_vaso_tte_observation_discharge_patient_audit
GROUP BY observed_strategy_proxy_6h;

CREATE TABLE work.csa_vaso_tte_pressor_trajectory_patient_audit AS
WITH tp AS (
    SELECT
        t.stay_id,
        h.offset_hour,
        t.candidate_t0 + (h.offset_hour || ' hours')::interval AS timepoint
    FROM work.csa_vaso_tte_t0_cohort t
    CROSS JOIN (VALUES (-6), (-3), (-1), (0)) AS h(offset_hour)
), dose AS (
    SELECT
        tp.stay_id,
        tp.offset_hour,
        max(ne.norepinephrine_equivalent_dose)::numeric AS neq_dose
    FROM tp
    LEFT JOIN :"derived_schema".norepinephrine_equivalent_dose ne
      ON ne.stay_id = tp.stay_id
     AND ne.starttime <= tp.timepoint
     AND coalesce(ne.endtime, ne.starttime) > tp.timepoint
     AND ne.norepinephrine_equivalent_dose > 0
    GROUP BY tp.stay_id, tp.offset_hour
), wide AS (
    SELECT
        stay_id,
        max(neq_dose) FILTER (WHERE offset_hour = -6) AS neq_dose_tminus6,
        max(neq_dose) FILTER (WHERE offset_hour = -3) AS neq_dose_tminus3,
        max(neq_dose) FILTER (WHERE offset_hour = -1) AS neq_dose_tminus1,
        max(neq_dose) FILTER (WHERE offset_hour = 0) AS neq_dose_t0_rederived
    FROM dose
    GROUP BY stay_id
)
SELECT
    o.stay_id,
    o.observed_strategy_proxy_6h,
    o.t0_time,
    o.neq_dose_t0,
    w.neq_dose_tminus6,
    w.neq_dose_tminus3,
    w.neq_dose_tminus1,
    w.neq_dose_t0_rederived,
    CASE
        WHEN coalesce(w.neq_dose_tminus3, 0) = 0 THEN 'newly_initiated_or_restarted_last3h'
        WHEN o.neq_dose_t0 <= w.neq_dose_tminus3 * 0.75 THEN 'decreasing'
        WHEN o.neq_dose_t0 >= w.neq_dose_tminus3 * 1.25 THEN 'increasing'
        ELSE 'stable'
    END AS pressor_trajectory_tminus3_to_t0
FROM work.csa_vaso_tte_outcomes o
LEFT JOIN wide w ON o.stay_id = w.stay_id;

CREATE TABLE work.csa_vaso_tte_pressor_trajectory_audit AS
SELECT
    p.pressor_trajectory_tminus3_to_t0,
    p.observed_strategy_proxy_6h,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint AS renal_progression_7d_n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY o.neq_dose_t0)::numeric(12,4) AS median_neq_dose_t0
FROM work.csa_vaso_tte_pressor_trajectory_patient_audit p
JOIN work.csa_vaso_tte_outcomes o USING (stay_id)
GROUP BY p.pressor_trajectory_tminus3_to_t0, p.observed_strategy_proxy_6h;

CREATE TABLE work.csa_vaso_tte_map_stability_sensitivity_audit AS
WITH eligible AS (
    SELECT
        o.*,
        extract(epoch FROM (t.map_last_time_pre3h - t.map_first_time_pre3h)) / 60.0 AS map_span_minutes
    FROM work.csa_vaso_tte_outcomes o
    JOIN work.csa_vaso_tte_t0_cohort t USING (stay_id)
    WHERE extract(epoch FROM (t.map_last_time_pre3h - t.map_first_time_pre3h)) / 60.0 >= 120
)
SELECT
    observed_strategy_proxy_6h,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint AS renal_progression_7d_n,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint AS new_rrt_7d_n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY map_span_minutes)::numeric(12,2) AS median_map_span_minutes,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4) AS median_neq_dose_t0
FROM eligible
GROUP BY observed_strategy_proxy_6h
UNION ALL
SELECT
    'ALL',
    count(*)::bigint,
    count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY map_span_minutes)::numeric(12,2),
    percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4)
FROM eligible;

CREATE TABLE work.csa_vaso_tte_rolling_outcomes AS
WITH scr_outcomes AS (
    SELECT
        t.stay_id,
        max(s.rolling_reference_stage) FILTER (
            WHERE s.charttime >= t.candidate_t0
              AND s.charttime <= t.candidate_t0 + interval '7 days'
        ) AS peak_rolling_stage_t0_to_7d,
        min(s.charttime) FILTER (
            WHERE s.charttime > t.candidate_t0
              AND s.charttime <= t.candidate_t0 + interval '7 days'
              AND s.rolling_reference_stage >= 2
        ) AS first_rolling_stage2plus_time_t0_to_7d
    FROM work.csa_vaso_tte_rolling_t0_cohort t
    LEFT JOIN work.csa_vaso_tte_scr_sequence s ON s.stay_id = t.stay_id
    GROUP BY t.stay_id
), rrt_outcomes AS (
    SELECT
        t.stay_id,
        min(r.rrt_time) AS first_rrt_after_t0_to_7d
    FROM work.csa_vaso_tte_rolling_t0_cohort t
    LEFT JOIN work.csa_vaso_tte_rrt_events_admission_hourly r
      ON r.index_stay_id = t.stay_id
     AND r.rrt_time > t.candidate_t0
     AND r.rrt_time <= t.candidate_t0 + interval '7 days'
    GROUP BY t.stay_id
)
SELECT
    t.subject_id,
    t.hadm_id,
    t.stay_id,
    t.candidate_t0 AS t0_time,
    t.hour_after_aki AS t0_hours_after_aki,
    t.neq_dose_t0,
    t.neq_dose_plus6,
    so.peak_rolling_stage_t0_to_7d,
    so.first_rolling_stage2plus_time_t0_to_7d,
    ro.first_rrt_after_t0_to_7d,
    CASE WHEN coalesce(so.peak_rolling_stage_t0_to_7d, 0) >= 2 THEN 1 ELSE 0 END AS rolling_stage2plus_t0_to_7d,
    CASE WHEN ro.first_rrt_after_t0_to_7d IS NOT NULL THEN 1 ELSE 0 END AS rrt_t0_to_7d,
    CASE WHEN coalesce(so.peak_rolling_stage_t0_to_7d, 0) >= 2 OR ro.first_rrt_after_t0_to_7d IS NOT NULL THEN 1 ELSE 0 END AS rolling_renal_progression_7d,
    CASE
        WHEN t.deesc50_or_stop_next6h = 1 THEN 'observed_deesc50_or_stop_by_6h'
        WHEN t.maintained_ge75_next6h = 1 THEN 'observed_continued_ge75_by_6h'
        ELSE 'observed_intermediate'
    END AS observed_strategy_proxy_6h
FROM work.csa_vaso_tte_rolling_t0_cohort t
LEFT JOIN scr_outcomes so ON t.stay_id = so.stay_id
LEFT JOIN rrt_outcomes ro ON t.stay_id = ro.stay_id;

CREATE TABLE work.csa_vaso_tte_rolling_outcome_audit AS
SELECT
    observed_strategy_proxy_6h,
    count(*)::bigint AS n,
    count(*) FILTER (WHERE rolling_renal_progression_7d = 1)::bigint AS rolling_renal_progression_7d_n,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint AS new_rrt_7d_n,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY t0_hours_after_aki)::numeric(12,2) AS median_t0_hours_after_aki,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4) AS median_neq_dose_t0
FROM work.csa_vaso_tte_rolling_outcomes
GROUP BY observed_strategy_proxy_6h
UNION ALL
SELECT
    'ALL',
    count(*)::bigint,
    count(*) FILTER (WHERE rolling_renal_progression_7d = 1)::bigint,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint,
    percentile_cont(0.5) WITHIN GROUP (ORDER BY t0_hours_after_aki)::numeric(12,2),
    percentile_cont(0.5) WITHIN GROUP (ORDER BY neq_dose_t0)::numeric(12,4)
FROM work.csa_vaso_tte_rolling_outcomes;

CREATE TABLE work.csa_vaso_tte_strict_baseline AS
WITH strict_ref AS (
    SELECT *
    FROM (
        SELECT
            b.stay_id,
            l.valuenum AS strict_baseline_scr,
            l.charttime AS strict_baseline_scr_time,
            l.lab_hadm_id AS strict_baseline_hadm_id,
            row_number() OVER (PARTITION BY b.stay_id ORDER BY l.charttime DESC, l.valuenum DESC) AS rn
        FROM work.csa_vaso_tte_baseline b
        JOIN work.csa_vaso_tte_labs_relevant l
          ON l.stay_id = b.stay_id
         AND l.variable = 'creatinine'
         AND l.charttime < b.intime
         AND l.charttime >= b.intime - interval '30 days'
         AND l.charttime::date < b.procedure_chartdate
    ) x
    WHERE rn = 1
)
SELECT
    b.*,
    sr.strict_baseline_scr,
    sr.strict_baseline_scr_time,
    sr.strict_baseline_hadm_id,
    extract(epoch FROM (b.intime - sr.strict_baseline_scr_time)) / 3600.0 AS strict_baseline_hours_before_icu,
    CASE
        WHEN sr.strict_baseline_scr IS NOT NULL
         AND b.esrd_or_preicu_rrt_exclusion = 0
         AND b.active_preicu_aki_flag = 0
        THEN 1 ELSE 0
    END AS strict_renal_eligible_primary
FROM work.csa_vaso_tte_baseline b
LEFT JOIN strict_ref sr ON b.stay_id = sr.stay_id;

CREATE TABLE work.csa_vaso_tte_strict_baseline_scr_sequence AS
SELECT
    sb.subject_id,
    sb.hadm_id,
    sb.stay_id,
    sb.intime,
    sb.outtime,
    sb.dischtime,
    sb.deathtime,
    sb.strict_baseline_scr,
    sb.strict_renal_eligible_primary,
    l.charttime,
    l.valuenum AS scr,
    l.hours_from_icu,
    CASE WHEN sb.strict_baseline_scr IS NOT NULL THEN l.valuenum / nullif(sb.strict_baseline_scr, 0) END AS scr_ratio,
    work.csa_vaso_tte_baseline_onset_stage(l.valuenum, sb.strict_baseline_scr, l.hours_from_icu) AS baseline_onset_stage,
    work.csa_vaso_tte_fixed_reference_stage(l.valuenum, sb.strict_baseline_scr) AS fixed_reference_stage
FROM work.csa_vaso_tte_strict_baseline sb
JOIN work.csa_vaso_tte_labs_relevant l
  ON sb.stay_id = l.stay_id
 AND l.variable = 'creatinine'
WHERE l.charttime >= sb.intime
  AND l.charttime < least(coalesce(sb.dischtime, sb.intime + interval '30 days'), sb.intime + interval '30 days');

CREATE INDEX csa_vaso_tte_strict_baseline_scr_sequence_stay_time_idx
    ON work.csa_vaso_tte_strict_baseline_scr_sequence(stay_id, charttime);

CREATE TABLE work.csa_vaso_tte_strict_baseline_scr_aki_onset AS
WITH onset_rows AS (
    SELECT *, row_number() OVER (PARTITION BY stay_id ORDER BY charttime, scr DESC) AS rn
    FROM work.csa_vaso_tte_strict_baseline_scr_sequence
    WHERE strict_renal_eligible_primary = 1
      AND charttime < intime + interval '7 days'
      AND baseline_onset_stage >= 1
)
SELECT
    subject_id,
    hadm_id,
    stay_id,
    intime,
    outtime,
    dischtime,
    deathtime,
    strict_baseline_scr,
    charttime AS aki_onset_time,
    hours_from_icu AS aki_onset_hours,
    scr AS onset_scr,
    scr_ratio AS onset_scr_ratio,
    baseline_onset_stage AS onset_aki_stage,
    CASE WHEN hours_from_icu <= 72 THEN 1 ELSE 0 END AS primary_csa_attribution_72h_flag
FROM onset_rows
WHERE rn = 1;

CREATE INDEX csa_vaso_tte_strict_baseline_scr_aki_onset_stay_idx
    ON work.csa_vaso_tte_strict_baseline_scr_aki_onset(stay_id);

CREATE TABLE work.csa_vaso_tte_strict_baseline_t0_candidates AS
WITH base AS (
    SELECT
        o.*,
        rs.first_posticu_rrt_time_hourly
    FROM work.csa_vaso_tte_strict_baseline_scr_aki_onset o
    LEFT JOIN work.csa_vaso_tte_rrt_summary rs ON o.stay_id = rs.stay_id
    WHERE o.primary_csa_attribution_72h_flag = 1
      AND o.onset_aki_stage = 1
      AND (rs.first_posticu_rrt_time_hourly IS NULL OR rs.first_posticu_rrt_time_hourly > o.aki_onset_time)
      AND (o.deathtime IS NULL OR o.deathtime > o.aki_onset_time)
), candidates AS (
    SELECT
        b.*,
        g.hour_after_aki,
        b.aki_onset_time + (g.hour_after_aki || ' hours')::interval AS candidate_t0
    FROM base b
    CROSS JOIN generate_series(0, 12) AS g(hour_after_aki)
    WHERE b.aki_onset_time + (g.hour_after_aki || ' hours')::interval <= b.outtime
      AND (b.deathtime IS NULL OR b.deathtime > b.aki_onset_time + (g.hour_after_aki || ' hours')::interval)
      AND (b.first_posticu_rrt_time_hourly IS NULL OR b.first_posticu_rrt_time_hourly > b.aki_onset_time + (g.hour_after_aki || ' hours')::interval)
      AND NOT EXISTS (
          SELECT 1
          FROM work.csa_vaso_tte_strict_baseline_scr_sequence s
          WHERE s.stay_id = b.stay_id
            AND s.charttime > b.aki_onset_time
            AND s.charttime <= b.aki_onset_time + (g.hour_after_aki || ' hours')::interval
            AND s.fixed_reference_stage >= 2
      )
), neq_at_t0 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki,
        max(ne.norepinephrine_equivalent_dose)::numeric AS neq_dose_t0
    FROM candidates c
    JOIN :"derived_schema".norepinephrine_equivalent_dose ne
      ON ne.stay_id = c.stay_id
     AND ne.starttime <= c.candidate_t0
     AND coalesce(ne.endtime, ne.starttime) > c.candidate_t0
     AND ne.norepinephrine_equivalent_dose > 0
    GROUP BY c.stay_id, c.hour_after_aki
), neq_at_plus6 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki,
        max(ne.norepinephrine_equivalent_dose)::numeric AS neq_dose_plus6
    FROM candidates c
    JOIN :"derived_schema".norepinephrine_equivalent_dose ne
      ON ne.stay_id = c.stay_id
     AND ne.starttime <= c.candidate_t0 + interval '6 hours'
     AND coalesce(ne.endtime, ne.starttime) > c.candidate_t0 + interval '6 hours'
     AND ne.norepinephrine_equivalent_dose > 0
    GROUP BY c.stay_id, c.hour_after_aki
), map_pre3 AS (
    SELECT
        c.stay_id,
        c.hour_after_aki,
        count(*)::int AS map_n_pre3h,
        min(coalesce(v.mbp, v.mbp_ni))::numeric AS map_min_pre3h
    FROM candidates c
    JOIN :"derived_schema".vitalsign v
      ON v.stay_id = c.stay_id
     AND v.charttime > c.candidate_t0 - interval '3 hours'
     AND v.charttime <= c.candidate_t0
     AND coalesce(v.mbp, v.mbp_ni) BETWEEN 20 AND 200
    GROUP BY c.stay_id, c.hour_after_aki
)
SELECT
    c.*,
    n.neq_dose_t0,
    n6.neq_dose_plus6,
    m.map_n_pre3h,
    m.map_min_pre3h,
    CASE WHEN n.neq_dose_t0 <= 0.20
           AND m.map_n_pre3h >= 2
           AND m.map_min_pre3h >= 65
         THEN 1 ELSE 0 END AS core_eligible_hour,
    CASE WHEN n.neq_dose_t0 IS NOT NULL
           AND (n6.neq_dose_plus6 IS NULL OR n6.neq_dose_plus6 <= n.neq_dose_t0 * 0.50)
         THEN 1 ELSE 0 END AS deesc50_or_stop_next6h,
    CASE WHEN n.neq_dose_t0 IS NOT NULL
           AND n6.neq_dose_plus6 IS NOT NULL
           AND n6.neq_dose_plus6 >= n.neq_dose_t0 * 0.75
         THEN 1 ELSE 0 END AS maintained_ge75_next6h
FROM candidates c
LEFT JOIN neq_at_t0 n USING (stay_id, hour_after_aki)
LEFT JOIN neq_at_plus6 n6 USING (stay_id, hour_after_aki)
LEFT JOIN map_pre3 m USING (stay_id, hour_after_aki);

CREATE TABLE work.csa_vaso_tte_strict_baseline_t0_cohort AS
SELECT *
FROM (
    SELECT
        tc.*,
        row_number() OVER (PARTITION BY stay_id ORDER BY hour_after_aki) AS eligible_rank
    FROM work.csa_vaso_tte_strict_baseline_t0_candidates tc
    WHERE core_eligible_hour = 1
) x
WHERE eligible_rank = 1;

CREATE TABLE work.csa_vaso_tte_strict_baseline_outcomes AS
WITH scr_outcomes AS (
    SELECT
        t.stay_id,
        max(s.fixed_reference_stage) FILTER (
            WHERE s.charttime >= t.candidate_t0
              AND s.charttime <= t.candidate_t0 + interval '7 days'
        ) AS peak_fixed_stage_t0_to_7d
    FROM work.csa_vaso_tte_strict_baseline_t0_cohort t
    LEFT JOIN work.csa_vaso_tte_strict_baseline_scr_sequence s ON s.stay_id = t.stay_id
    GROUP BY t.stay_id
), rrt_outcomes AS (
    SELECT
        t.stay_id,
        min(r.rrt_time) AS first_rrt_after_t0_to_7d
    FROM work.csa_vaso_tte_strict_baseline_t0_cohort t
    LEFT JOIN work.csa_vaso_tte_rrt_events_admission_hourly r
      ON r.index_stay_id = t.stay_id
     AND r.rrt_time > t.candidate_t0
     AND r.rrt_time <= t.candidate_t0 + interval '7 days'
    GROUP BY t.stay_id
)
SELECT
    t.stay_id,
    t.candidate_t0 AS t0_time,
    t.hour_after_aki,
    t.neq_dose_t0,
    t.neq_dose_plus6,
    CASE
        WHEN t.deesc50_or_stop_next6h = 1 THEN 'observed_deesc50_or_stop_by_6h'
        WHEN t.maintained_ge75_next6h = 1 THEN 'observed_continued_ge75_by_6h'
        ELSE 'observed_intermediate'
    END AS observed_strategy_proxy_6h,
    CASE WHEN coalesce(so.peak_fixed_stage_t0_to_7d, 0) >= 2 THEN 1 ELSE 0 END AS stage2plus_t0_to_7d,
    CASE WHEN ro.first_rrt_after_t0_to_7d IS NOT NULL THEN 1 ELSE 0 END AS rrt_t0_to_7d,
    CASE WHEN coalesce(so.peak_fixed_stage_t0_to_7d, 0) >= 2 OR ro.first_rrt_after_t0_to_7d IS NOT NULL THEN 1 ELSE 0 END AS primary_renal_progression_7d
FROM work.csa_vaso_tte_strict_baseline_t0_cohort t
LEFT JOIN scr_outcomes so ON t.stay_id = so.stay_id
LEFT JOIN rrt_outcomes ro ON t.stay_id = ro.stay_id;

CREATE TABLE work.csa_vaso_tte_strict_baseline_sensitivity_audit AS
WITH counts AS (
    SELECT
        (SELECT count(*) FROM work.csa_vaso_tte_strict_baseline WHERE strict_renal_eligible_primary = 1)::bigint AS strict_renal_eligible_n,
        (SELECT count(*) FROM work.csa_vaso_tte_strict_baseline_scr_aki_onset)::bigint AS strict_fixed_reference_aki_0_7d_n,
        (SELECT count(*) FROM work.csa_vaso_tte_strict_baseline_scr_aki_onset WHERE primary_csa_attribution_72h_flag = 1)::bigint AS strict_csa_aki_le72h_n,
        (SELECT count(*) FROM work.csa_vaso_tte_strict_baseline_scr_aki_onset WHERE primary_csa_attribution_72h_flag = 1 AND onset_aki_stage = 1)::bigint AS strict_csa_aki_stage1_le72h_n
)
SELECT
    'summary' AS audit_domain,
    'strict_preprocedure_baseline' AS stratum,
    strict_renal_eligible_n,
    strict_fixed_reference_aki_0_7d_n,
    strict_csa_aki_le72h_n,
    strict_csa_aki_stage1_le72h_n,
    (SELECT count(*)::bigint FROM work.csa_vaso_tte_strict_baseline_t0_cohort) AS t0_core_0_12h_n,
    (SELECT count(*) FILTER (WHERE observed_strategy_proxy_6h = 'observed_deesc50_or_stop_by_6h')::bigint FROM work.csa_vaso_tte_strict_baseline_outcomes) AS deesc50_or_stop_next6h_n,
    (SELECT count(*) FILTER (WHERE observed_strategy_proxy_6h = 'observed_continued_ge75_by_6h')::bigint FROM work.csa_vaso_tte_strict_baseline_outcomes) AS continued_ge75_next6h_n,
    (SELECT count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint FROM work.csa_vaso_tte_strict_baseline_outcomes) AS renal_progression_7d_n,
    (SELECT count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint FROM work.csa_vaso_tte_strict_baseline_outcomes) AS new_rrt_7d_n
FROM counts
UNION ALL
SELECT
    'strategy',
    observed_strategy_proxy_6h,
    NULL::bigint,
    NULL::bigint,
    NULL::bigint,
    NULL::bigint,
    count(*)::bigint,
    count(*) FILTER (WHERE observed_strategy_proxy_6h = 'observed_deesc50_or_stop_by_6h')::bigint,
    count(*) FILTER (WHERE observed_strategy_proxy_6h = 'observed_continued_ge75_by_6h')::bigint,
    count(*) FILTER (WHERE primary_renal_progression_7d = 1)::bigint,
    count(*) FILTER (WHERE rrt_t0_to_7d = 1)::bigint
FROM work.csa_vaso_tte_strict_baseline_outcomes
GROUP BY observed_strategy_proxy_6h;

CREATE TABLE work.csa_vaso_tte_boundary_cases AS
SELECT
    'dose_or_map_boundary' AS boundary_type,
    stay_id,
    hour_after_aki,
    candidate_t0,
    neq_dose_t0,
    map_n_pre3h,
    map_min_pre3h,
    core_eligible_hour,
    deesc50_or_stop_next6h,
    maintained_ge75_next6h
FROM work.csa_vaso_tte_t0_candidates
WHERE neq_dose_t0 IN (0.20, 0.30)
   OR map_min_pre3h IN (65, 60)
   OR hour_after_aki IN (0, 6, 12, 24)
ORDER BY stay_id, hour_after_aki
LIMIT 500;

CREATE TABLE work.csa_vaso_tte_source_lock_ledger AS
SELECT * FROM (VALUES
    ('cohort', 'adult cardiac surgery ICU stay', 'raw procedures_icd + icustays + admissions', 'amber_v3_1_audit_added', 'first qualifying ICU stay per subject; ICD/title screen; validation table added for surgery type, careunit, procedure-to-ICU date relation'),
    ('AKI onset', 'primary fixed-reference SCr CSA-AKI operational phenotype', 'labevents creatinine + pre-ICU baseline', 'amber_v3_1_dual_definition_audit', 'fixed-reference phenotype is primary; rolling-reference SCr phenotype has outcome audit; do not call primary complete KDIGO without qualification'),
    ('baseline SCr', 'closest pre-ICU SCr in 7d, fallback 30d', 'labevents before ICU intime', 'amber_v3_1_strict_sensitivity_added', 'baseline provenance audited; strict pre-procedure baseline sensitivity added; preoperative purity not fully sealed'),
    ('RRT outcome', 'new in-hospital RRT within 7d after T0 across index admission ICU stays', 'all ICU stay_ids under same hadm_id joined to mimiciv_derived.rrt', 'repaired_v3_1', 'v3.1 expands from index stay_id to admission-level ICU RRT ascertainment and tests T0-window concordance'),
    ('discharge/observation', 'in-hospital kidney progression with alive discharge and ICU discharge audited', 'admissions discharge/death time + SCr surveillance count', 'pre_ccw_gate_v3_1', 'discharge before +6h and before T0+7d exported by observed strategy'),
    ('T0', 'first stable low-dose vasopressor-supported state within 12h after stage-1 AKI onset', 'norepinephrine_equivalent_dose + vitalsign MAP + SCr/RRT/death exclusions', 'primary_v3_1_with_24h_sensitivity', 'core rule: NE-equivalent <=0.20, prior-3h MAP n>=2 and min>=65; MAP span>=120 sensitivity added'),
    ('MAP stability', 'prior-3h MAP min >=65 and n>=2', 'mimiciv_derived.vitalsign', 'amber_v3_1_strict_sensitivity_added', 'MAP span and maximum gap audited; span>=120 min sensitivity exported'),
    ('strategies', '6h observed proxy only at this stage with NULL decomposition', 'NE-equivalent dose at T0/T0+6h plus source interval audit', 'audit_only_pre_ccw_gate', 'formal hourly strategy compatibility and clone-censor rules not yet run; T0-preceding trajectory exported')
) AS t(domain, definition, source, status, note);

CREATE TABLE work.csa_vaso_tte_version_passport AS
SELECT * FROM (VALUES
    ('run_timestamp', now()::text),
    ('database_name', current_database()),
    ('database_user', current_user),
    ('postgres_version', version()),
    ('hosp_schema', :'hosp_schema'),
    ('icu_schema', :'icu_schema'),
    ('derived_schema', :'derived_schema'),
    ('analysis_sql', 'sql/56_csa_vaso_tte_v3_1_preccw_gate.sql'),
    ('runner', 'scripts/run_csa_vaso_tte_v3_1_preccw_gate.sh'),
    ('phase_status', 'v3.1 pre-CCW gate; formal CCW/IPCW still HOLD')
) AS t(field, value);

\echo 'CSA vasopressor-support TTE v3.1 pre-CCW gate: rebuild complete.'

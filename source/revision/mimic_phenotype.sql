WITH frozen AS (
    SELECT DISTINCT subject_id, hadm_id, stay_id, aki_onset_time
    FROM read_csv_auto(?)
), stay AS (
    SELECT f.*, try_cast(i.intime AS TIMESTAMP) AS intime,
        try_cast(a.dischtime AS TIMESTAMP) AS dischtime
    FROM frozen f
    JOIN mimiciv_icu.icustays i ON i.stay_id=cast(f.stay_id AS VARCHAR)
      AND i.subject_id=cast(f.subject_id AS VARCHAR) AND i.hadm_id=cast(f.hadm_id AS VARCHAR)
    JOIN mimiciv_hosp.admissions a ON a.hadm_id=i.hadm_id AND a.subject_id=i.subject_id
), qualifying_items AS (
    SELECT itemid FROM mimiciv_hosp.d_labitems WHERE lower(label)='creatinine' AND lower(fluid)='blood'
), candidate_labs AS (
    SELECT s.stay_id, s.intime, s.aki_onset_time, l.hadm_id AS lab_hadm_id,
        try_cast(l.charttime AS TIMESTAMP) AS charttime,
        try_cast(l.valuenum AS DECIMAL(10,3)) AS scr
    FROM stay s JOIN mimiciv_hosp.labevents l ON l.subject_id=cast(s.subject_id AS VARCHAR)
      AND l.charttime >= strftime(s.intime - INTERVAL '30 days', '%Y-%m-%d %H:%M:%S')
      AND l.charttime < strftime(least(s.dischtime,s.intime + INTERVAL '7 days'), '%Y-%m-%d %H:%M:%S')
      AND try_cast(l.valuenum AS DECIMAL(10,3)) BETWEEN 0.1 AND 20
    JOIN qualifying_items i USING(itemid)
), baseline AS (
    SELECT stay_id, charttime AS baseline_time, scr AS baseline_scr
    FROM candidate_labs WHERE charttime<intime
    QUALIFY row_number() OVER (PARTITION BY stay_id ORDER BY charttime DESC,scr DESC)=1
), first_onset AS (
    SELECT l.*,b.baseline_time,b.baseline_scr
    FROM candidate_labs l JOIN baseline b USING(stay_id)
    WHERE l.charttime>=l.intime AND (
        l.scr>=1.5*b.baseline_scr OR (l.charttime<=l.intime+INTERVAL '48 hours' AND l.scr>=b.baseline_scr+0.3)
    )
    QUALIFY row_number() OVER (PARTITION BY stay_id ORDER BY l.charttime,l.scr DESC)=1
)
SELECT count(*) AS original_stays,count(f.stay_id) AS reconstructed_onsets,
    count(*) FILTER(WHERE f.charttime=s.aki_onset_time) AS matching_onsets,
    count(*) FILTER(WHERE f.baseline_time<s.intime-INTERVAL '7 days') AS fallback_30d,
    count(*) FILTER(WHERE f.baseline_time>=s.intime-INTERVAL '7 days') AS closest_7d,
    count(*) FILTER(WHERE f.lab_hadm_id IS DISTINCT FROM cast(s.hadm_id AS VARCHAR)) AS onset_outside_index_hadm
FROM stay s LEFT JOIN first_onset f USING(stay_id)

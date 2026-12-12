WITH trial AS (
    SELECT DISTINCT trial_id, subject_id, hadm_id, aki_onset_time, decision_time
    FROM read_csv_auto(?)
), index_lab AS (
    SELECT a.subject_id, a.hadm_id, a.aki_onset_time,
        count(l.labevent_id) AS n_labs,
        count(try_cast(l.storetime AS TIMESTAMP)) AS n_times,
        min(try_cast(l.storetime AS TIMESTAMP)) AS storetime
    FROM (SELECT DISTINCT subject_id, hadm_id, aki_onset_time FROM trial) a
    LEFT JOIN mimiciv_hosp.labevents l
      ON l.subject_id=cast(a.subject_id AS VARCHAR)
      AND l.hadm_id=cast(a.hadm_id AS VARCHAR)
      AND l.charttime=strftime(a.aki_onset_time, '%Y-%m-%d %H:%M:%S')
      AND l.itemid IN ('50912', '52546')
      AND try_cast(l.valuenum AS DOUBLE)>0
    GROUP BY ALL
)
SELECT t.trial_id,t.subject_id,i.n_labs,i.n_times,
    date_diff('second',t.aki_onset_time,i.storetime) AS delay_seconds,
    date_diff('second',i.storetime,t.decision_time) AS seconds_from_available
FROM trial t JOIN index_lab i USING(subject_id,hadm_id,aki_onset_time)

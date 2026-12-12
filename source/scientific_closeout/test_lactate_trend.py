import pandas as pd
from run_lactate_trend import lactate_trends


def test_preassessment_lactate_uses_distinct_timely_samples():
    cutoff = pd.Timestamp("2000-01-02 12:00")
    hourly = pd.DataFrame({"subject_id": [1], "case_id": [1],
                           "row_start": [int(cutoff.timestamp())]})
    # A duplicate and a same-time release cannot replace a distinct earlier sample.
    labs = pd.DataFrame({
        "subject_id": [1]*5, "stay_id": [1]*5, "hadm_id": [1]*5,
        "lab_hadm_id": ["1"]*5, "marker": ["lactate"]*5, "valueuom": ["mmol/L"]*5,
        "labevent_id": list(range(5)), "val": [4., 2., 9., 20., 1.],
        "measured": pd.to_datetime(["2000-01-02 07:00", "2000-01-02 09:00",
                                    "2000-01-02 09:00", "2000-01-02 11:00", "2000-01-02 04:00"]),
        "available": pd.to_datetime(["2000-01-02 08:00", "2000-01-02 10:00",
                                     "2000-01-02 11:00", "2000-01-02 12:00", "2000-01-02 05:00"]),
    })
    out = lactate_trends(hourly, labs)
    assert out.lactate_change_per_h.item() == -1.0
    assert out.lactate_pair_hours.item() == 2.0
    assert out.lactate_latest_age_h.item() == 3.0
    assert pd.isna(lactate_trends(hourly, labs.iloc[[1, 2, 3]]).lactate_change_per_h.item())


def test_second_most_recent_sample_is_not_replaced_to_force_a_trend():
    cutoff = pd.Timestamp("2000-01-02 12:00")
    hourly = pd.DataFrame({"subject_id": [1], "case_id": [1],
                           "row_start": [int(cutoff.timestamp())]})
    labs = pd.DataFrame({
        "subject_id": [1]*3, "stay_id": [1]*3, "hadm_id": [1]*3,
        "lab_hadm_id": ["1"]*3, "marker": ["lactate"]*3, "valueuom": ["mmol/L"]*3,
        "labevent_id": list(range(3)), "val": [4., 3., 2.],
        "measured": pd.to_datetime(["2000-01-02 07:00", "2000-01-02 09:40", "2000-01-02 10:00"]),
        "available": pd.to_datetime(["2000-01-02 08:00", "2000-01-02 10:20", "2000-01-02 11:00"]),
    })
    assert pd.isna(lactate_trends(hourly, labs).lactate_change_per_h.item())

import pandas as pd

from audit_sicdb_eligibility import on_icu_clock


def test_case_closing_time_matches_icu_relative_decision_clock():
    cases = pd.DataFrame(
        {"TimeOfStay": [10800.0, 10800.0, None, 10800.0], "ICUOffset": [3600, -3600, 3600, 0]}
    )
    assert on_icu_clock(cases).TimeOfStay.fillna(-1).tolist() == [7200.0, 14400.0, -1.0, 10800.0]
    assert cases.TimeOfStay.iloc[0] == 10800.0

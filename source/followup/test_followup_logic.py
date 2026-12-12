import numpy as np
import pandas as pd

from followup_logic import e_value, normalized_patient_weights, ratio_support


def test_each_drawn_patient_is_equally_represented():
    decisions = pd.Series({'a': 4, 'b': 2, 'c': 1})
    count = pd.Series({'a': 2, 'b': 1})
    assert (normalized_patient_weights(decisions, count) * decisions).to_dict() == {'a': 2, 'b': 1, 'c': 0}


def test_support_requires_both_arms_and_fixed_baseline_bands():
    labels, supported = ratio_support(
        pd.Series([0.03, 0.03001, 0.06, 0.10, 0.12]), [20, 20, 19, 30], [10, 10, 12, 20], [10, 9, 12, 17])
    np.testing.assert_array_equal(labels, [0, 1, 1, 2, 3])
    np.testing.assert_array_equal(supported, [True, False, False, True])


def test_e_value_respects_null_and_protective_ratios():
    np.testing.assert_allclose(e_value(.5, .3, .9), [2 + np.sqrt(2), 1.4624752955742644])
    assert e_value(.75, .55, 1.04)[1] == 1

"""Fixed analysis rules for the reviewer-requested sensitivities."""

import numpy as np


def normalized_patient_weights(decision_counts, multiplicities):
    assert decision_counts.index.is_unique and decision_counts.gt(0).all()
    return multiplicities.reindex(decision_counts.index, fill_value=0).div(decision_counts)


def baseline_bands(doses):
    assert np.isfinite(doses).all() and doses.gt(0).all()
    return np.searchsorted([.03, .06, .10], doses.to_numpy(), side='left')


def ratio_support(doses, eligible_patients, arm_a_completers, arm_b_completers):
    keep = ((np.asarray(eligible_patients) >= 20) & (np.asarray(arm_a_completers) >= 10)
            & (np.asarray(arm_b_completers) >= 10))
    return baseline_bands(doses), keep


def e_value(rr, lower, upper):
    assert 0 < lower <= rr <= upper
    magnitude = lambda risk_ratio: risk_ratio + np.sqrt(risk_ratio * (risk_ratio - 1))
    point = magnitude(max(rr, 1 / rr))
    nearest = 1.0 if lower <= 1 <= upper else (1 / upper if upper < 1 else lower)
    return point, magnitude(nearest)

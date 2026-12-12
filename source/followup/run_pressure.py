"""Recover same-window MAP, CVP and MPP with a shared patient bootstrap."""

from pathlib import Path
import os
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'revision'))
from run_cvp_readiness import chart_source
from run_mimic_audit import SIC_PROJECT, check_frozen_inputs
from run_physiology_intervals import estimate_subsets
from run_sicdb_audit import RAW


def main():
    check_frozen_inputs()
    os.environ['SICDB_RAW_DIR'] = str(RAW)
    import s4c_r1_mpp_semantic_repair as legacy
    import s0_feasibility as raw
    legacy.SICDB_RAW_DIR = RAW
    raw.SICDB_RAW_DIR = RAW
    trials = legacy.load_trial_info()
    cvp = chart_source(trials)
    cases = pd.read_csv(RAW / 'cases.csv.gz', usecols=['CaseID', 'ICUOffset'])
    cases = cases[cases.CaseID.isin(trials.loc[trials.database.eq('SICdb'), 'CaseID'])]
    cases['aki_onset_t_icu'] = 0.
    maps, _, _ = raw.load_map_entries(cases)
    offsets = cases.set_index('CaseID').ICUOffset.to_dict()
    sic_cvp = legacy.load_sicdb_cvp(set(offsets), offsets)
    panel = legacy.build_mpp_panel(legacy.load_point_rows(), trials, cvp, sic_cvp, maps)
    compare = legacy.summarize_mpp_trajectory(panel).set_index(['database', 'strategy', 'hour'])
    ref = pd.read_csv(SIC_PROJECT / 'outputs/phaseS4c_r1_mpp_semantic_repair/S4Cr1_03_time_local_mpp_trajectory.csv')
    ref = ref.set_index(compare.index.names).loc[compare.index]
    cols = ['mpp_observed_rows', 'unique_patients_observed', 'weighted_mean_map_mean',
            'weighted_mean_cvp_mean', 'weighted_mean_mpp']
    np.testing.assert_allclose(compare[cols], ref[cols], atol=1e-10, rtol=0, equal_nan=True)
    panel = panel.rename(columns={'assignment_hour': 'hour'})
    panel['map_on_mpp_support'] = panel.map_mean_prev1h.where(panel.mpp.notna())
    panel['cvp_on_mpp_support'] = panel.cvp_mean_prev1h.where(panel.mpp.notna())
    np.testing.assert_allclose(panel.map_on_mpp_support - panel.cvp_on_mpp_support, panel.mpp,
                               atol=1e-10, rtol=0, equal_nan=True)
    metrics = [('mean_CVP_on_MPP_support', 'cvp_on_mpp_support', 'point_weight'),
               ('mean_MPP', 'mpp', 'point_weight'),
               ('mean_MAP_on_MPP_support', 'map_on_mpp_support', 'point_weight')]
    updated = pd.DataFrame(estimate_subsets(panel, metrics))
    old = pd.read_csv(HERE.parent / 'perioperative_revision_data_audit/cvp_mpp_intervals_aggregate.csv')
    pd.testing.assert_frame_equal(updated[updated.measure.isin(old.measure)].reset_index(drop=True), old,
                                  rtol=0, atol=1e-10)
    pivot = updated.pivot(index=['database', 'hour'], columns='measure', values='A_minus_B')
    np.testing.assert_allclose(pivot.mean_MAP_on_MPP_support - pivot.mean_CVP_on_MPP_support,
                               pivot.mean_MPP, atol=1e-10, rtol=0)
    for _, group in updated.groupby(['database', 'hour']):
        assert group[['A_decisions', 'B_decisions', 'A_patients', 'B_patients']].nunique().eq(1).all()
    updated.to_csv(HERE / 'same_panel_pressure_intervals_aggregate.csv', index=False)
    print(updated[updated.hour.eq(6)].to_string(index=False), flush=True)


if __name__ == '__main__':
    main()

"""Replay V10 patient-cluster draws and retain first-event CIFs on a common grid."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import time

import numpy as np
import pandas as pd

from run_mimic_audit import HERE, check_frozen_inputs, estimator

HOURS = np.arange(24, 169, 24)
CAUSES = ['renal_cif', 'death_cif', 'alive_discharge_cif', 'renal_or_death_cif']
ARCHIVE = estimator.ROOT / 'outputs/phaseS2r2_competing_risk_repair/S2r2_03_cluster_bootstrap_replicates.csv'
INPUTS = {}


def initialize(inputs):
    global INPUTS
    INPUTS = inputs


def cif_values(curve):
    ordered = []
    for strategy in (estimator.STRATEGY_A, estimator.STRATEGY_B):
        group = curve[curve.strategy.eq(strategy)].sort_values('time_hours', kind='stable')
        indices = np.searchsorted(group.time_hours, HOURS, side='right') - 1
        selected = group.iloc[indices].copy()
        selected['renal_or_death_cif'] = selected.renal_cif + selected.death_cif
        assert (selected[CAUSES].to_numpy() >= 0).all()
        np.testing.assert_allclose(
            selected[['renal_cif', 'death_cif', 'alive_discharge_cif', 'survival']].sum(axis=1),
            1, atol=1e-10, rtol=0)
        ordered.append(selected[CAUSES].to_numpy())
    return np.stack([*ordered, ordered[0] - ordered[1]])


def run_draws(database, start, samples, expected):
    config = estimator.AnalysisConfig('revision_competing_risk_intervals', database=database)
    assert len(samples) == len(expected)
    outputs = []
    for attempt, (sample, target) in enumerate(zip(samples, expected), start):
        counts = pd.Series(sample).value_counts().astype(float)
        point, curve, _, _, fit = estimator.run_point_analysis(
            INPUTS[database], config, sample_counts=counts, refit=True)
        np.testing.assert_allclose(
            point[['strategy_A_risk_7d', 'strategy_B_risk_7d', 'risk_difference']].iloc[0],
            target, atol=1e-9, rtol=0)
        assert fit.numerator_converged.all() and fit.denominator_converged.all()
        outputs.append((attempt, cif_values(curve)))
    return database, outputs


def main():
    check_frozen_inputs()
    data = estimator.load_inputs()
    archive = pd.read_csv(ARCHIVE)
    rng = np.random.default_rng(estimator.PRIMARY_SEED)
    databases = sorted(archive.database.unique())
    inputs = {database: {name: frame[frame.database.eq(database)].copy()
                         for name, frame in data.items()} for database in databases}
    initialize(inputs)
    files = []
    for database in databases:
        config = estimator.AnalysisConfig('revision_competing_risk_intervals', database=database)
        subjects = estimator.subject_list_for_config(inputs[database], config, database)
        expected = archive[archive.database.eq(database)].sort_values('attempt_id')
        np.testing.assert_array_equal(expected.attempt_id, np.arange(1, 1001))
        assert expected.valid.eq(1).all()
        samples = np.array([rng.choice(subjects, len(subjects), replace=True) for _ in range(len(expected))])
        targets = expected[['A_risk', 'B_risk', 'RD']].to_numpy()
        trial_database, trial = run_draws(database, 1, samples[:2], targets[:2])
        assert trial_database == database and len(trial) == 2
        point, curve, _, _, _ = estimator.run_point_analysis(inputs[database], config)
        files.append((database, samples, targets, trial, cif_values(curve)))
    all_draws = {database: trial for database, _, _, trial, _ in files}
    timer = time.monotonic()
    with ProcessPoolExecutor(max_workers=5, initializer=initialize, initargs=(inputs,)) as pool:
        pending = [pool.submit(run_draws, database, i+1, samples[i:i+25], targets[i:i+25])
                   for database, samples, targets, _, _ in reversed(files)
                   for i in range(2, len(samples), 25)]
        for index, future in enumerate(as_completed(pending), 1):
            database, rows = future.result()
            all_draws[database].extend(rows)
            if index % 4 == 0 or index == len(pending):
                print({db: len(draws) for db, draws in all_draws.items()},
                      'validated attempts, elapsed seconds', int(time.monotonic()-timer), flush=True)
    out = []
    for database, _, _, _, point, in files:
        draws = sorted(all_draws[database], key=lambda item: item[0])
        np.testing.assert_array_equal([attempt for attempt, _ in draws], np.arange(1, 1001))
        values = np.stack([value for _, value in draws])
        assert np.isfinite(values).all()
        limits = np.quantile(values, [.025, .975], axis=0)
        np.savez_compressed(HERE / f'{database}_competing_risk_bootstrap_aggregate.npz',
                            claims=values, hours=HOURS, causes=CAUSES, contrast=['A', 'B', 'A_minus_B'])
        for i, strategy in enumerate(['A', 'B', 'A_minus_B']):
            for j, hours in enumerate(HOURS):
                for k, outcome in enumerate(CAUSES):
                    degenerate = np.ptp(values[:, i, j, k]) == 0.0
                    out.append(dict(database=database, estimate_type=strategy, hours=hours, outcome=outcome,
                                    estimate=point[i, j, k], valid_draws=len(values), failed_draws=0,
                                    ci_lower=limits[0, i, j, k], ci_upper=limits[1, i, j, k],
                                    degenerate_draw_distribution=degenerate))
    result = pd.DataFrame(out)
    result.to_csv(HERE / 'competing_risk_intervals_aggregate.csv', index=False)
    print('PASS: each of 2,000 archived A/B/RD estimates reproduced', flush=True)
    print(result.query("hours in [24, 72, 168] and estimate_type == 'A_minus_B'").to_string(index=False), flush=True)


if __name__ == '__main__':
    main()

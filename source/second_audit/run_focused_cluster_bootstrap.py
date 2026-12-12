"""Paired MIMIC-IV patient-cluster sensitivity analysis using the V10 resamples."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

from verify_findings import HERE, timing_trials
from run_clinical_recovery_model import recovery, trials_in_original_order
from run_competing_risk_intervals import ARCHIVE
from run_mimic_audit import check_frozen_inputs, estimator, match_labs, restrict_inputs
from run_weighting_sensitivity import renal_risk

DATABASE = 'MIMIC'
ARMS = (estimator.STRATEGY_A, estimator.STRATEGY_B)
WEIGHT_COLUMN = estimator.get_weight_column('1_99')
MEASURES = ['A_risk', 'B_risk', 'RD', 'RR']
EXPECTED = {
    'available_original': (395, 2014, 'joint', 'available_original'),
    'available_expanded': (395, 2014, 'joint', 'available_expanded'),
    'later_calendar_date': (324, 1781, 'date', 'onset_later_than_latest_procedure_day'),
    'prior_reference_and_later_date': (205, 1083, 'date', 'prior_reference_AND_after_latest_procedure_day'),
}
WORK = {}


def initialize(work):
    global WORK
    WORK = work


def estimate(source, clones, extra, counts, verify=False):
    with recovery.denominator(extra):
        risk, final, fit = estimator.refit_ipcw(source['hourly'], sample_counts=counts)
    if not (len(fit) == 2 and fit.numerator_converged.all() and fit.denominator_converged.all()):
        raise RuntimeError('IPCW_numerical_convergence')
    segments = estimator.build_person_time(
        source['assignment'], risk, final, clones, DATABASE, WEIGHT_COLUMN, counts)
    a, b = [renal_risk(segments, arm) for arm in ARMS]
    if verify:
        np.testing.assert_allclose([a, b], [estimator.weighted_aj(segments, arm)[0] for arm in ARMS],
                                   atol=1e-10, rtol=0)
    if not (np.isfinite(a) and np.isfinite(b) and 0 <= a <= 1 and 0 < b <= 1):
        raise RuntimeError('Undefined_risk_or_risk_ratio')
    return dict(A_risk=a, B_risk=b, RD=a - b, RR=a / b)


def replay(batch):
    rows = []
    for attempt, sampled in batch:
        counts = pd.Series(sampled).value_counts().astype(float)
        for label, (source, clones, extra, patients) in WORK.items():
            eligible = counts[counts.index.isin(patients)]
            row = dict(attempt=attempt, analysis=label, sampled_patient_instances=int(eligible.sum()),
                       distinct_sampled_patients=len(eligible), valid=1, issue='')
            try:
                row.update(estimate(source, clones, extra, counts, verify=(attempt == 1)))
            except RuntimeError as exc:
                issue = str(exc)
                known = ('IPCW_numerical_convergence', 'Undefined_risk_or_risk_ratio')
                row.update(valid=0, issue=issue if issue in known else 'Estimator_RuntimeError')
            rows.append(row)
    return rows


def summarize(points, draws):
    wide = draws.pivot(index='attempt', columns='analysis', values='RD')
    rows = []
    for label, point in points.iterrows():
        result = dict(analysis=label, **point.to_dict())
        subset = draws[draws.analysis.eq(label)]
        valid = subset[subset.valid.eq(1)]
        result.update(attempted_draws=len(subset), valid_draws=len(valid), failed_draws=len(subset) - len(valid))
        for col in MEASURES:
            result[col + '_lower'], result[col + '_upper'] = valid[col].quantile([.025, .975])
        comparisons = {'vs_V10': 'V10_original'}
        if label == 'available_expanded':
            comparisons['vs_available_original'] = 'available_original'
        for suffix, comparator in comparisons.items():
            delta = (wide[label] - wide[comparator]).dropna()
            result['RD_' + suffix] = point.RD - points.at[comparator, 'RD']
            result['pair_count_' + suffix] = len(delta)
            result['RD_' + suffix + '_lower'], result['RD_' + suffix + '_upper'] = delta.quantile([.025, .975])
        rows.append(result)
    return pd.DataFrame(rows)


def main(attempt_limit):
    check_frozen_inputs()
    archive = pd.read_csv(ARCHIVE).query("database == @DATABASE").sort_values('attempt_id')
    np.testing.assert_array_equal(archive.attempt_id, np.arange(1, 1001))
    assert archive.valid.eq(1).all()
    labs = match_labs()
    timing = timing_trials()
    print('Validated frozen inputs, result times and procedure dates', flush=True)
    prepared, columns, _ = trials_in_original_order()
    eligible_time = set(labs.loc[labs.seconds_from_available.ge(0), 'trial_id'])
    later_date = timing.days_after_latest.gt(0)
    assert later_date.equals(timing.onset_days.gt(0))
    cohorts = {
        'available_original': eligible_time,
        'available_expanded': eligible_time,
        'later_calendar_date': set(timing.loc[later_date, 'trial_id']),
        'prior_reference_and_later_date': set(timing.loc[later_date & timing.prior_days.lt(0), 'trial_id']),
    }
    config = estimator.AnalysisConfig('focused_sensitivity', database=DATABASE)
    frozen, *_ = estimator.run_point_analysis(prepared, config, refit=False)
    v10 = frozen.iloc[0]
    points = {'V10_original': dict(patients=422, decisions=2278,
                                   A_risk=v10.strategy_A_risk_7d, B_risk=v10.strategy_B_risk_7d,
                                   RD=v10.risk_difference, RR=v10.risk_ratio)}
    previous_joint = pd.read_csv(HERE / 'joint_sensitivity_audit_points_aggregate.csv').set_index('scope')
    previous_dates = pd.read_csv(HERE / 'perioperative_timing_audit_aggregate.csv').set_index('scope')
    work = {}
    for label, trial_ids in cohorts.items():
        source = restrict_inputs(prepared, trial_ids)
        clones = estimator.make_common_or_broader_outcomes(source['clones'], config.endpoint)
        patients = set(estimator.subject_list_for_config(source, config, DATABASE))
        n, trials, prior_type, prior_key = EXPECTED[label]
        assert (n, trials) == (len(patients), len(trial_ids))
        extra = columns if label == 'available_expanded' else []
        work[label] = (source, clones, extra, patients)
        point = estimate(source, clones, extra, None, verify=True)
        prior = (previous_joint.loc[prior_key, ['A', 'B', 'RD']] if prior_type == 'joint' else
                 previous_dates.loc[prior_key, ['strategy_A_risk_7d', 'strategy_B_risk_7d', 'risk_difference']])
        np.testing.assert_allclose([point[k] for k in MEASURES[:3]], prior.astype(float), atol=1e-9, rtol=0)
        points[label] = dict(patients=n, decisions=trials, **point)
    print('All four points reproduce the earlier estimates', flush=True)
    subjects = estimator.subject_list_for_config(prepared, config, DATABASE)
    rng = np.random.default_rng(estimator.PRIMARY_SEED)
    sampled = [rng.choice(subjects, size=len(subjects), replace=True) for _ in range(attempt_limit)]
    v10_draws = archive.iloc[:attempt_limit].rename(columns={
        'attempt_id': 'attempt', 'sampled_unique_patient_instances': 'sampled_patient_instances',
        'sampled_distinct_patients': 'distinct_sampled_patients',
    }).assign(analysis='V10_original', issue='')
    np.testing.assert_array_equal(v10_draws.sampled_patient_instances, np.full(attempt_limit, len(subjects)))
    np.testing.assert_array_equal(v10_draws.distinct_sampled_patients, [len(set(draw)) for draw in sampled])
    clones = estimator.make_common_or_broader_outcomes(prepared['clones'], config.endpoint)
    for index in sorted({0, attempt_limit // 2, attempt_limit - 1}):
        counts = pd.Series(sampled[index]).value_counts().astype(float)
        result = estimate(prepared, clones, [], counts, verify=True)
        np.testing.assert_allclose([result[k] for k in MEASURES],
                                   v10_draws.iloc[index][MEASURES].astype(float), atol=1e-9, rtol=0)
    print('Reproduced archived V10 bootstrap draws and matched all sample-size counts', flush=True)

    batches = list(enumerate(sampled, 1))
    rows = []
    with ProcessPoolExecutor(max_workers=5, initializer=initialize, initargs=(work,)) as pool:
        tasks = [pool.submit(replay, batches[i:i + 10]) for i in range(0, attempt_limit, 10)]
        for index, task in enumerate(as_completed(tasks), 1):
            rows.extend(task.result())
            if index % 10 == 0 or index == len(tasks):
                print(f'Completed {len(rows) // len(work)} of {attempt_limit} shared draws', flush=True)
    cols = ['attempt', 'analysis', 'sampled_patient_instances', 'distinct_sampled_patients', 'valid', 'issue', *MEASURES]
    draws = pd.concat([v10_draws[cols], pd.DataFrame(rows, columns=cols)], ignore_index=True).sort_values(
        ['analysis', 'attempt'])
    assert len(draws) == attempt_limit * len(points)
    for _, group in draws.groupby('analysis'):
        np.testing.assert_array_equal(group.attempt, np.arange(1, attempt_limit + 1))
    results = summarize(pd.DataFrame.from_dict(points, orient='index'), draws)
    if attempt_limit == 1000:
        draws.to_csv(HERE / 'focused_cluster_replicates_aggregate.csv', index=False)
        results.to_csv(HERE / 'focused_cluster_results_aggregate.csv', index=False)
    print(results.to_string(index=False), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--attempts', type=int, default=1000, choices=range(1, 1001), metavar='1–1000')
    main(parser.parse_args().attempts)

"""Run locked reviewer-requested outcome sensitivities on the original patient draws."""

from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from followup_logic import baseline_bands, normalized_patient_weights, ratio_support

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'revision'))
from run_clinical_baseline import mimic as mimic_baseline
from run_competing_risk_intervals import ARCHIVE
from run_mimic_audit import estimator, check_frozen_inputs, restrict_inputs
from run_mimic_drug_composition import mimic as mimic_meds, sicdb as sicdb_meds
from run_weighting_sensitivity import renal_risk

ARMS = (estimator.STRATEGY_A, estimator.STRATEGY_B)
DBS = ('MIMIC', 'SICdb')
REGULAR_TERMS = estimator.DENOMINATOR_COMMON_TERMS.copy()
LABELS = ['≤0.03', '>0.03–0.06', '>0.06–0.10', '>0.10']
MEASURES = ['A_risk', 'B_risk', 'RD', 'RR']
WORK = {}


def initialize(jobs):
    global WORK
    WORK = jobs


def arm_support(clones, selected):
    subgroup = clones[clones.trial_id.isin(selected)]
    return [subgroup.PatientID.nunique(), subgroup.trial_id.nunique(), *[
        subgroup.loc[subgroup.strategy.eq(arm) & subgroup.artificial_censor.eq(0)
                     & subgroup.assignment_stop_time.ge(subgroup.decision_time + 21600 - 1e-6)
                     & subgroup.assignment_status.eq('strategy_completed'), 'PatientID'].nunique()
        for arm in ARMS]]


def ne_at_baseline(clones, trial):
    database = clones.database.iloc[0]
    meds, labels, agents = mimic_meds() if database == 'MIMIC' else sicdb_meds(clones)
    ne_id = next(key for key, label in labels.items() if label == 'norepinephrine')
    interval = trial[['trial_id', 'CaseID', 'decision_time']].merge(meds, on='CaseID', how='left')
    active = interval[interval.drug.isin(agents) & interval.start.le(interval.decision_time)
                      & interval.stop.gt(interval.decision_time)]
    return set(active.loc[active.drug.eq(ne_id), 'trial_id']) - set(active.loc[active.drug.ne(ne_id), 'trial_id'])


def prepare(inputs):
    support_rows, jobs = [], {}
    for database in DBS:
        source = {key: frame[frame.database.eq(database)].copy() for key, frame in inputs.items()}
        clones = source['clones']
        trial = clones[clones.strategy.eq(ARMS[0])].copy()
        doses = source['hourly'][['trial_id', 'decision_neq']].drop_duplicates()
        trial = trial.merge(doses, on='trial_id', validate='one_to_one')
        assert len(trial) == clones.trial_id.nunique() and len(clones) == 2 * len(trial)
        trial['band'] = baseline_bands(trial.decision_neq)
        table = [arm_support(clones, set(trial.loc[trial.band.eq(band), 'trial_id'])) for band in range(4)]
        patient_n, _, a_n, b_n = zip(*table)
        band, supported = ratio_support(trial.decision_neq, patient_n, a_n, b_n)
        assert np.array_equal(band, trial.band)

        def add_support(analysis, category, numbers, keep):
            patients, decisions, a_count, b_count = numbers
            support_rows.append(dict(database=database, analysis=analysis, category=category,
                                     patients=patients, decisions=decisions, A_completer_patients=a_count,
                                     B_completer_patients=b_count, kept_by_diagnostic=int(keep)))

        for idx, keep in enumerate(supported):
            add_support('baseline_dose_overlap', LABELS[idx], table[idx], keep)
        trial_key = 'database'
        decision_counts = trial.groupby([trial_key, 'PatientID']).trial_id.nunique()
        decision_counts.index = decision_counts.index.map(lambda idx: f'{idx[0]}::{idx[1]}')
        jobs[(database, 'patient_normalized')] = (source, [], decision_counts)
        subset = set(trial.loc[supported[band], 'trial_id'])
        if subset and not supported[band].all():
            jobs[(database, 'baseline_dose_overlap')] = (restrict_inputs(source, subset), [], None)
        ne = ne_at_baseline(clones, trial)
        numbers = arm_support(clones, ne)
        assert numbers[:2] == {'MIMIC': [68, 307], 'SICdb': [78, 208]}[database]
        eligible = numbers[0] >= 20 and min(numbers[2:]) >= 10
        add_support('norepinephrine_only_at_T0', 'all entry doses', numbers, eligible)
        if eligible:
            jobs[(database, 'norepinephrine_only_at_T0')] = (restrict_inputs(source, ne), [], None)
        if database == 'MIMIC':
            baseline = mimic_baseline()[['subject_id', 'era_proxy']]
            baseline['era_2017_2022'] = baseline.era_proxy.isin(['2017 - 2019', '2020 - 2022']).astype(float)
            assert baseline.era_proxy.notna().all() and baseline.era_2017_2022.sum() == 106
            hourly = source['hourly'].merge(baseline[['subject_id', 'era_2017_2022']],
                                            on='subject_id', validate='many_to_one', how='left')
            assert hourly.era_2017_2022.notna().all()
            jobs[(database, 'era_adjusted')] = ({**source, 'hourly': hourly}, ['era_2017_2022'], None)
    support = pd.DataFrame(support_rows)
    support.to_csv(HERE / 'additional_support_aggregate.csv', index=False)
    print(support.to_string(index=False), flush=True)
    return jobs


def estimate(database, job, counts=None, verify=False, horizon=168):
    inputs, extra, decision_counts = job
    effective = counts
    if decision_counts is not None:
        multiplicities = counts if counts is not None else pd.Series(1., index=decision_counts.index)
        effective = normalized_patient_weights(decision_counts, multiplicities) * decision_counts.mean()
    estimator.DENOMINATOR_COMMON_TERMS = REGULAR_TERMS + extra
    try:
        risk, final, fit = estimator.refit_ipcw(inputs['hourly'], sample_counts=effective)
    finally:
        estimator.DENOMINATOR_COMMON_TERMS = REGULAR_TERMS
    if not (len(fit) == 2 and fit.numerator_converged.all() and fit.denominator_converged.all()):
        raise RuntimeError('IPCW_nonconvergence')
    config = estimator.AnalysisConfig('reviewer_followup', database=database)
    clones = estimator.make_common_or_broader_outcomes(inputs['clones'], config.endpoint)
    weights = estimator.get_weight_column(config.truncation)
    segments = estimator.build_person_time(inputs['assignment'], risk, final, clones, database, weights, effective)
    if set(segments.strategy) != set(ARMS):
        raise RuntimeError('arm_without_person_time')
    if horizon != 168:
        segments['event_cause'] = segments.event_cause.where(segments.end.le(horizon), 'none')
    a, b = [renal_risk(segments, arm) for arm in ARMS]
    if verify:
        np.testing.assert_allclose([a, b], [estimator.weighted_aj(segments, arm)[0] for arm in ARMS],
                                   atol=1e-10, rtol=0)
    if not (np.isfinite(a) and np.isfinite(b) and 0 <= a <= 1 and 0 <= b <= 1):
        raise RuntimeError('invalid_risks')
    result = dict(A_risk=a, B_risk=b, RD=a-b, RR=a/b if b > 0 else np.nan)
    if verify and counts is None:
        for label, arm in zip(('A', 'B'), ARMS):
            sub = final[final.strategy.eq(arm) & final.retained_uncensored_clone.eq(1)]
            patient_mass = (sub[weights] * sub.bootstrap_weight).groupby(sub.subject_id).sum()
            result[label + '_patient_ESS'] = estimator.ess(patient_mass)
            result[label + '_min_p'] = risk.loc[risk.strategy.eq(arm), 'p_uncensored_denominator'].min()
    return result


def replay(key, first, samples, horizon=168):
    rows = []
    for attempt, sample in enumerate(samples, first):
        counts = pd.Series(sample).value_counts().astype(float)
        try:
            row = estimate(key[0], WORK[key], counts, verify=attempt == 1, horizon=horizon)
            rows.append(dict(attempt=attempt, valid=1, issue='', **row))
        except RuntimeError as exc:
            issue = str(exc)
            known = ('IPCW_nonconvergence', 'arm_without_person_time', 'invalid_risks')
            rows.append(dict(attempt=attempt, valid=0, issue=issue if issue in known else 'Estimator_runtime_error'))
    return key, rows


def main():
    check_frozen_inputs()
    data = estimator.load_inputs()
    jobs = prepare(data)
    old = pd.read_csv(ARCHIVE).set_index(['database', 'attempt_id']).sort_index()
    rng = np.random.default_rng(estimator.PRIMARY_SEED)
    samples = {}
    points = {}
    for database in DBS:
        ref = {key: table[table.database.eq(database)].copy() for key, table in data.items()}
        config = estimator.AnalysisConfig('revision_v10', database=database)
        subjects = estimator.subject_list_for_config(ref, config, database)
        samples[database] = [rng.choice(subjects, len(subjects), replace=True) for _ in range(1000)]
        np.testing.assert_array_equal(old.loc[database].index, np.arange(1,1001))
        assert old.loc[database].valid.eq(1).all()
        np.testing.assert_array_equal(old.loc[database].sampled_distinct_patients,
                                      [len(set(sample)) for sample in samples[database]])
        for idx in (0, 499, 999):
            counts = pd.Series(samples[database][idx]).value_counts().astype(float)
            point = estimate(database, (ref, [], None), counts, verify=True)
            np.testing.assert_allclose([point[m] for m in MEASURES],
                                       old.loc[(database, idx+1), MEASURES].astype(float), rtol=0, atol=1e-9)
        baseline, *_ = estimator.run_point_analysis(ref, config)
        for key, job in jobs.items():
            if key[0] == database:
                point = estimate(database, job, verify=True)
                point.update(patients=job[0]['clones'].PatientID.nunique(), decisions=job[0]['clones'].trial_id.nunique(),
                             RD_vs_V10=point['RD'] - baseline.risk_difference.iloc[0])
                points[key] = point
    pd.DataFrame([dict(database=key[0], analysis=key[1], **point) for key, point in points.items()]).to_csv(
        HERE / 'additional_point_estimates_aggregate.csv', index=False)
    print('Point checks complete; original patient-cluster draws reproduced', flush=True)
    all_rows = {key: [] for key in jobs}
    with ProcessPoolExecutor(max_workers=5, initializer=initialize, initargs=(jobs,)) as pool:
        futures = [pool.submit(replay, key, i+1, samples[key[0]][i:i+20])
                   for key in reversed(list(jobs)) for i in range(0,1000,20)]
        for index, task in enumerate(as_completed(futures), 1):
            key, rows = task.result()
            all_rows[key].extend(rows)
            if index % 25 == 0 or index == len(futures):
                print(f'{sum(map(len, all_rows.values()))}/{len(jobs)*1000} model draws complete', flush=True)
    output, summaries = [], []
    for key, rows in all_rows.items():
        database, label = key
        draws = pd.DataFrame(rows).sort_values('attempt').assign(database=database, analysis=label)
        np.testing.assert_array_equal(draws.attempt, np.arange(1,1001))
        draws['paired_RD_change'] = draws.RD - draws.attempt.map(old.loc[database].RD)
        valid = draws[draws.valid.eq(1)]
        point = dict(points[key], database=database, analysis=label, attempted=len(draws),
                     valid=len(valid), failed=len(draws)-len(valid))
        for metric in [*MEASURES, 'paired_RD_change']:
            point[metric+'_lower'], point[metric+'_upper'] = valid[metric].quantile([.025,.975])
        summaries.append(point)
        output.append(draws)
    pd.concat(output, ignore_index=True).to_csv(HERE / 'additional_bootstrap_aggregate.csv', index=False)
    summary = pd.DataFrame(summaries)
    summary.to_csv(HERE / 'additional_intervals_aggregate.csv', index=False)
    print(summary.to_string(index=False), flush=True)


if __name__ == '__main__':
    if sys.argv[1:] == ['--check-imports']:
        print('V4 module import check PASS. No database was opened.')
    elif len(sys.argv) == 1:
        main()
    else:
        raise SystemExit('Usage: run_additional_effects.py [--check-imports]')

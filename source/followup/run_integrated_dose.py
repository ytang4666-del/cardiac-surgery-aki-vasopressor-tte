"""Fixed-fitted-weight patient bootstrap for the original Figure 4A exposure."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'revision'))
from run_mimic_audit import SIC_PROJECT, check_frozen_inputs, estimator
from run_physiology_intervals import SEED


def main():
    check_frozen_inputs()
    source = SIC_PROJECT / 'outputs/phaseS4r1_time_local_mechanistic_support'
    cols = ['database', 'strategy', 'subject_id', 'trial_id', 'assignment_hour', 'interval_hours',
            'neq_at_row_start', 'neq_ratio', 'interval_weight']
    data = pd.read_csv(source / 'S4r1_03_time_local_interval_exposure_panel.csv', usecols=cols)
    reference = pd.read_csv(source / 'S4r1_05_time_integrated_exposure_summary.csv')
    rng = np.random.default_rng(SEED)
    summary, draws = [], []
    for database, database_rows in data.groupby('database'):
        patients = pd.Index(sorted(database_rows.subject_id.unique()))
        repeats = rng.multinomial(len(patients), np.full(len(patients), 1/len(patients)), size=1000)
        for field, original in [('neq_at_row_start', 'time_integrated_marginal_mean_neq_0_6h'),
                                ('neq_ratio', 'time_integrated_marginal_mean_ratio_0_6h')]:
            points, estimates, patient_counts, decision_counts = [], [], [], []
            for arm in (estimator.STRATEGY_A, estimator.STRATEGY_B):
                cohort = database_rows[database_rows.strategy.eq(arm)].copy()
                patient_counts.append(cohort.loc[cohort[field].notna(), 'subject_id'].nunique())
                decision_counts.append(cohort.loc[cohort[field].notna(), 'trial_id'].nunique())
                series, arm_points = [], []
                assert sorted(cohort.assignment_hour.unique()) == list(range(6))
                for _, hour in cohort.groupby('assignment_hour'):
                    observed = hour[hour[field].notna() & hour.interval_weight.gt(0)].copy()
                    observed['weighted_dose'] = observed[field] * observed.interval_weight
                    cells = observed.groupby('subject_id')[['interval_weight', 'weighted_dose']].sum().reindex(patients, fill_value=0)
                    duration = hour.groupby('subject_id').interval_hours.agg(['size', 'sum']).reindex(patients, fill_value=0)
                    weight, dose = cells.to_numpy().T
                    count, time = duration.to_numpy().T
                    totals = repeats @ weight
                    lengths = repeats @ count
                    value = np.divide(repeats @ dose, totals, out=np.full(len(repeats), np.nan), where=totals>0)
                    window = np.divide(repeats @ time, lengths, out=np.full(len(repeats), np.nan), where=lengths>0)
                    series.append(value * window)
                    arm_points.append(dose.sum()/weight.sum() * time.sum()/count.sum())
                points.append(sum(arm_points))
                estimates.append(np.sum(series, axis=0))
                target = reference[(reference.database == database) & (reference.strategy == arm)][original].iloc[0]
                np.testing.assert_allclose(points[-1], target, atol=1e-10, rtol=0)
            diff = estimates[0] - estimates[1]
            finite = np.isfinite(diff)
            lo, hi = np.quantile(diff[finite], [.025,.975])
            label = 'absolute_NEq' if field == 'neq_at_row_start' else 'relative_NEq'
            summary.append(dict(database=database, measure=label, A=points[0], B=points[1],
                                A_minus_B=points[0]-points[1], ci_low=lo, ci_high=hi, valid_draws=finite.sum(),
                                A_unique_patients=patient_counts[0], B_unique_patients=patient_counts[1],
                                A_unique_decisions=decision_counts[0], B_unique_decisions=decision_counts[1]))
            draws.extend(dict(database=database, measure=label, attempt=i+1, A=a, B=b, A_minus_B=d)
                         for i,(a,b,d) in enumerate(zip(*estimates,diff)))
    output = pd.DataFrame(summary)
    pd.DataFrame(draws).to_csv(HERE / 'integrated_dose_bootstrap_aggregate.csv', index=False)
    output.to_csv(HERE / 'integrated_dose_intervals_aggregate.csv', index=False)
    print(output.to_string(index=False), flush=True)


if __name__ == '__main__':
    main()

"""Calculate patient contribution and joint influence on V10, using local sealed inputs."""
import numpy as np
import pandas as pd

from run_mimic_audit import HERE, check_frozen_inputs, estimator


def main():
    check_frozen_inputs()
    inputs = estimator.load_inputs()
    primary, _, _, final, _ = estimator.run_point_analysis(inputs, estimator.AnalysisConfig('V10'))
    trials = inputs['clones'][['database', 'PatientID', 'trial_id']].drop_duplicates()
    rows = []
    for database, group in trials.groupby('database'):
        n = group.groupby('PatientID').trial_id.nunique()
        for count, count_of_patients in n.value_counts().sort_index().items():
            rows.append(dict(database=database, eligible_decisions_per_patient=count,
                             patients=count_of_patients, trial_count=count*count_of_patients,
                             fraction_of_decisions=count*count_of_patients/len(group)))
    pd.DataFrame(rows).to_csv(HERE/'decision_contributions_aggregate.csv', index=False)
    kept = final[final.retained_uncensored_clone.eq(1) & final.database.eq('SICdb')]
    weight = estimator.get_weight_column('1_99')
    by_patient = kept.groupby(['strategy', 'subject_id'])[weight].sum()
    original = primary[primary.database.eq('SICdb')].iloc[0]
    rows = []
    sic = {name: frame[frame.database.eq('SICdb')].copy() for name, frame in inputs.items()}
    for strategy in [estimator.STRATEGY_A, estimator.STRATEGY_B]:
        contributions = by_patient.loc[strategy].sort_values(ascending=False, kind='stable')
        for size in [1, 3, 5]:
            top = contributions.iloc[:size]
            remaining = ~sic['clones'].PatientID.isin(top.index)
            trials_left = sic['clones'].loc[remaining, ['PatientID', 'trial_id']].drop_duplicates()
            trial_ids = set(trials_left.trial_id)
            subset = {name: frame[frame.trial_id.isin(trial_ids)].copy() if 'trial_id' in frame else frame
                      for name, frame in sic.items()}
            assert not subset['clones'].PatientID.isin(top.index).any()
            config = estimator.AnalysisConfig('revision_omit_high_weight', database='SICdb')
            point, _, _, refit_weights, fits = estimator.run_point_analysis(subset, config, refit=True)
            point = point.iloc[0]
            ess = estimator.final_weight_diagnostics(refit_weights, '1_99')
            rows.append(dict(ranking_strategy=strategy, patients_omitted=size, trials_omitted=228-len(trials_left),
                             fraction_of_original_arm_weight=top.sum()/contributions.sum(),
                             patients_left=trials_left.PatientID.nunique(), decisions_left=len(trial_ids),
                             RD=point.risk_difference, change_in_RD=point.risk_difference-original.risk_difference,
                             A_risk=point.strategy_A_risk_7d, B_risk=point.strategy_B_risk_7d,
                             A_decision_ESS=ess[estimator.STRATEGY_A,'ess'],
                             B_decision_ESS=ess[estimator.STRATEGY_B,'ess'],
                             all_models_converged=bool(fits.numerator_converged.all()
                                                       and fits.denominator_converged.all())))
    out = pd.DataFrame(rows)
    out.to_csv(HERE/'sicdb_joint_influence_aggregate.csv', index=False)
    print(out.to_string(index=False), flush=True)
    rows = []
    for db in ('MIMIC', 'SICdb'):
        cfg = estimator.AnalysisConfig('same_v10_rules_first_decision', database=db, first_trial_only=True)
        _, clones = estimator.subset_to_config(inputs['hourly'], inputs['clones'], cfg)
        selected = clones[clones.database.eq(db)]
        assert selected.trial_id.nunique() == selected.PatientID.nunique()
        est, _, _, final, fit = estimator.run_point_analysis(inputs, cfg, refit=True)
        d = est.iloc[0].to_dict()
        d.update(n_patients=selected.PatientID.nunique(), n_trials=selected.trial_id.nunique(),
                 all_models_converged=bool(fit.numerator_converged.all() and fit.denominator_converged.all()))
        rows.append(d)
    first = pd.DataFrame(rows)
    first.to_csv(HERE/'v10_rules_first_decision_aggregate.csv', index=False)
    print(first.to_string(index=False), flush=True)


if __name__ == '__main__':
    main()

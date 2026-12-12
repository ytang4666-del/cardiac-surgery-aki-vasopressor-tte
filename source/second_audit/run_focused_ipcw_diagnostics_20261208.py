import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'revision'))
import numpy as np
import pandas as pd
from run_mimic_audit import check_frozen_inputs, estimator, match_labs, restrict_inputs
from run_clinical_recovery_model import recovery, trials_in_original_order
check_frozen_inputs()
labs = match_labs()
prepared, extra, _ = trials_in_original_order()
frozen = restrict_inputs(prepared, set(labs.loc[labs.seconds_from_available.ge(0), 'trial_id']))
cfg = estimator.AnalysisConfig('focused_review_diagnostics', database='MIMIC')
assert frozen['clones'].PatientID.nunique() == 395 and frozen['clones'].trial_id.nunique() == 2014
weight_col = estimator.get_weight_column(cfg.truncation)
summaries, smd_rows = [], []
targets = {'original': -0.07214268672999435, 'expanded': -0.05691398818495741}
for model, addition in [('original', []), ('expanded', extra)]:
    with recovery.denominator(addition):
        risk, final, fit = estimator.refit_ipcw(frozen['hourly'])
    assert fit.numerator_converged.all() and fit.denominator_converged.all()
    point, _, _ = estimator.estimate_database(frozen['assignment'], risk, final, frozen['clones'], 'MIMIC', cfg.truncation)
    assert abs(point['risk_difference'] - targets[model]) < 1e-9
    for strategy, stratum in risk.groupby('strategy'):
        retained = final.loc[final.strategy.eq(strategy) & final.retained_uncensored_clone.eq(1)]
        w = retained[weight_col]
        summaries.append(dict(model=model,strategy=strategy,risk_rows=len(stratum),retained_clones=len(retained),
            retained_patients=retained.subject_id.nunique(),min_p=stratum.p_uncensored_denominator.min(),
            weight_median=w.median(),weight_p95=w.quantile(.95),weight_max=w.max(),
            clone_ESS=estimator.ess(w),patient_ESS=estimator.ess(retained.groupby('subject_id')[weight_col].sum())))
    for (strategy, state), group in risk.groupby(['strategy','model_state']):
        survived = group[group.uncensored.eq(1)]
        if survived.empty:
            continue
        base_terms = estimator.DENOMINATOR_COMMON_TERMS + (estimator.A_STATE_INTERACTION_TERMS if strategy == estimator.STRATEGY_A else [])
        terms = {column:column for column in base_terms}
        for raw in recovery.ALL_TERMS:
            terms[f'{raw}_recovery_model'] = raw
            terms[f'{raw}_recovery_missing'] = raw
        weights = survived.cumulative_stabilized_ipcw.to_numpy()
        for column, source in terms.items():
            if group[column].isna().any():
                continue
            x,y = group[column].to_numpy(),survived[column].to_numpy()
            smd_rows.append(dict(model=model,strategy=strategy,model_state=state,covariate=column,source=source,risk_rows=len(x),
                observed_risk_rows=group[source].notna().sum(),uncensored_rows=len(y),
                observed_uncensored_rows=survived[source].notna().sum(),
                smd_before=recovery.smd(x,y,np.ones(len(y))),smd_weighted=recovery.smd(x,y,weights)))
out = Path('working/perioperative_second_audit')
s = pd.DataFrame(summaries)
b = pd.DataFrame(smd_rows)
assert len(s)==4 and b[['model','strategy','model_state','covariate']].duplicated().sum()==0
s.to_csv(out/'focused_ipcw_same_sample_weights_20261208.csv',index=False)
b.to_csv(out/'focused_ipcw_same_sample_balance_20261208.csv',index=False)
print(s.to_string(index=False))
print(b.assign(abs_smd=b.smd_weighted.abs()).groupby(['model','strategy']).abs_smd.agg(['max',lambda x:int(x.gt(.1).sum())]).to_string())
print(b.loc[b.covariate.eq('urine_1h_recorded_recovery_model') & b.model.eq('expanded')].groupby('strategy')[['risk_rows','observed_risk_rows']].sum().to_string())

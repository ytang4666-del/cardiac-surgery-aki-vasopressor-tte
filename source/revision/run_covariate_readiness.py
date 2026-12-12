"""Summarise availability of prior physiology and implications for additional models."""
import pandas as pd
from run_mimic_audit import HERE, ROOT, estimator, check_frozen_inputs
from run_clinical_baseline import H0, ECHO


def main():
    check_frozen_inputs()
    data=estimator.load_inputs()
    t0=data['clones'].loc[lambda d:d.database.eq('MIMIC') & d.strategy.eq(estimator.STRATEGY_A),
                          ['trial_id','PatientID']]
    h=pd.read_csv(H0/'02_hourly_covariate_panel.csv',usecols=[
        'trial_id','hour_after_decision','row_type','last_lactate_missing','urine_output_prev1h_missing',
        'last_scr_missing','selected_fluid_ml_prev1h','blood_product_ml_prev1h','inotrope_active',
        'respiratory_support_active','map_n_prev1h_strict'])
    h=h[h.hour_after_decision.eq(0)].copy()
    for key in ['trial_id','hour_after_decision']:
        assert h[key].notna().all()
    fields={
        'prior_1h_charted_urine_output':h.urine_output_prev1h_missing.eq(0),
        'prior_1h_charted_MAP':h.map_n_prev1h_strict.gt(0),
        'selected_fluid_volume_prior_1h_source_or_rule_zero':h.selected_fluid_ml_prev1h.notna(),
        'blood_product_volume_prior_1h_source_or_rule_zero':h.blood_product_ml_prev1h.notna(),
        'inotrope_flag_prior_or_active':h.inotrope_active.notna(),
        'respiratory_support_flag_prior_or_active':h.respiratory_support_active.notna(),
    }
    out=[]
    for name,flag in fields.items():
        count=t0.merge(h.loc[flag,['trial_id']].drop_duplicates(),on='trial_id',validate='one_to_one')
        out.append(dict(database='MIMIC',variable=name,decisions_total=len(t0),decisions_available=len(count),
                        patients_available=count.PatientID.nunique(),patients_total=t0.PatientID.nunique()))
    echo=pd.read_csv(ECHO/'04_decision_cardiac_function_by_trial.csv',usecols=['trial_id','preicu_lvef','predecision_lvef',
                         'preicu_rv_abnormal','preicu_echo_available','preicu_phtn_any'])
    for column in echo.columns.drop('trial_id'):
        flag=echo[column].notna() if column!='preicu_echo_available' else echo[column].eq(1)
        count=t0.merge(echo.loc[flag,['trial_id']].drop_duplicates(),on='trial_id',validate='one_to_one')
        out.append(dict(database='MIMIC',variable=column,decisions_total=len(t0),decisions_available=len(count),
                        patients_available=count.PatientID.nunique(),patients_total=t0.PatientID.nunique()))
    frame=pd.DataFrame(out)
    frame.to_csv(HERE/'clinical_covariate_coverage_aggregate.csv',index=False)
    print(frame.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

"""Replay supported boundary and rescue diagnostics on the sealed trial inputs."""
from pathlib import Path
import numpy as np
import pandas as pd
from run_mimic_audit import HERE, ROOT, SIC_PROJECT, check_frozen_inputs, estimator
from run_sicdb_audit import RAW, HOUR, DAY


def mimic_first_rescue(clones, assignment):
    h0 = ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
    parent = ROOT/'output/csa_aki_deresus_phase0_5_r3_final_rescue_timing_20260925/14_trial_strategy_classification.csv'
    keys = ['trial_id','subject_id','decision_time','decision_neq_dose']
    a = pd.read_csv(h0, usecols=keys+['clone_id','first_unrescued_prohibited_escalation_time'])
    b = pd.read_csv(parent, usecols=keys+['rescued_major_escalation','first_prohibited_escalation_time'])
    matches = a.merge(b,on=keys,validate='many_to_one')
    assert len(matches)==len(a) and matches.trial_id.nunique()==2278
    cols = ['clone_id','first_prohibited_escalation_time','first_unrescued_prohibited_escalation_time']
    for column in cols[1:]:
        matches[column] = (pd.to_datetime(matches[column],utc=True)-pd.Timestamp('1970-01-01',tz='UTC')).dt.total_seconds()
    d = clones[clones.database.eq('MIMIC')].merge(matches[cols+['rescued_major_escalation']],on='clone_id',validate='one_to_one')
    assert len(d)==len(matches)
    censor = assignment[assignment.database.eq('MIMIC') & assignment.artificial_censor_next.eq(1)]
    d = d.merge(censor[['clone_id','staged_target_failure','prohibited_escalation','artificial_censor_reason']],on='clone_id',how='left',validate='one_to_one')
    trial = d[d.strategy.eq(estimator.STRATEGY_A)]
    print('MIMIC first qualifying major escalation (raw trial-level)',{
        'rescued':int(trial.rescued_major_escalation.eq(1).sum()),
        'rescued_patients':trial.loc[trial.rescued_major_escalation.eq(1),'PatientID'].nunique(),
        'any_major':int(trial.first_prohibited_escalation_time.notna().sum())},flush=True)
    rows = []
    for strategy,g in d.groupby('strategy'):
        first = g.first_prohibited_escalation_time
        # Any later rescued event is outside this archival first-escalation check.
        rescued = g.rescued_major_escalation.eq(1)&first.le(g.assignment_stop_time)
        staged = g.artificial_censor.eq(1) & g.artificial_censor_reason.str.match(r'^[ab]_h[1-6]_(?:lt|gt)_',na=False)
        unrescued = g.artificial_censor.eq(1)&g.prohibited_escalation.eq(1)
        same = np.isclose(first,g.assignment_stop_time,rtol=0,atol=1e-6)
        n = lambda m: int(m.sum())
        rows.append({'strategy':strategy,'first_major_rescue_by_assignment_stop':n(rescued),
                     'first_major_rescue_then_stage_boundary_censor':n(rescued&staged),
                     'first_major_rescue_at_stage_boundary_censor':n(rescued&staged&same),
                     'first_major_rescue_classified_unrescued_censor_at_same_time':n(rescued&unrescued&same),
                     'first_major_before_any_frozen_unrescued':n(first.lt(g.first_unrescued_prohibited_escalation_time))})
    return pd.DataFrame(rows)


def sicdb_boundary(inputs):
    c=inputs['clones'].query("database=='SICdb'").copy()
    cases=pd.read_csv(RAW/'cases.csv.gz',usecols=['CaseID','ICUOffset','TimeOfStay','HospitalDischargeDay','HospitalDischargeType'])
    c=c.merge(cases,on='CaseID',validate='many_to_one')
    # Release docs define both offsets relative to the originating admission.
    start = c.HospitalDischargeDay*DAY-c.ICUOffset
    end = start+DAY
    case_end = c.TimeOfStay-c.ICUOffset
    known_alive=c.HospitalDischargeType.isin([3129,3131,3132])
    scenarios={'day_end_common_origin':np.fmax(end,case_end),
               'day_start_common_origin':np.fmax(start,case_end)}
    config=estimator.AnalysisConfig('sicdb_discharge_boundary',database='SICdb')
    results=[]
    for name, discharge in scenarios.items():
        x=c.copy()
        present=known_alive & discharge.gt(c.decision_time) & discharge.le(c.decision_time+7*DAY)
        assert ((discharge[present]-c.loc[present,'decision_time'])>6*HOUR).all()
        # The assessed alternatives never change assignment risk sets or early terminal events.
        x.loc[present,'alive_discharge_time']=discharge[present]
        earlier=present & discharge.lt(x.terminal_time)
        x.loc[earlier,'terminal_time']=discharge[earlier]
        x.loc[earlier,'terminal_reason']='alive_discharge_competing'
        point, curve, _, _, _=estimator.run_point_analysis({**inputs,'clones':x},config)
        at_day7 = curve.sort_values('time_hours').groupby('strategy').last()
        summary=point.assign(scenario=name,source_candidate_decisions=x.loc[present,'trial_id'].nunique(),
                             discharge_cif_A=float(at_day7.loc[estimator.STRATEGY_A,'alive_discharge_cif']),
                             discharge_cif_B=float(at_day7.loc[estimator.STRATEGY_B,'alive_discharge_cif']),
                             terminal_discharge_A=int((earlier&x.strategy.eq(estimator.STRATEGY_A)).sum()),
                             terminal_discharge_B=int((earlier&x.strategy.eq(estimator.STRATEGY_B)).sum()))
        results.append(summary)
    return pd.concat(results,ignore_index=True)


def main():
    check_frozen_inputs()
    inputs=estimator.load_inputs()
    rescue=mimic_first_rescue(inputs['clones'],inputs['assignment'])
    rescue.to_csv(HERE/'mimic_first_rescue_aggregate.csv',index=False)
    print(rescue.to_string(index=False),flush=True)
    alternative=sicdb_boundary(inputs)
    alternative.to_csv(HERE/'sicdb_discharge_boundary_points.csv',index=False)
    print(alternative.to_string(index=False),flush=True)


if __name__=='__main__':
    main()

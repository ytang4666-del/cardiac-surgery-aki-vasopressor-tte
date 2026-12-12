"""Reconcile frozen selection, eligibility gates and the applied 1/99 percentile clipping."""
import pandas as pd
from run_mimic_audit import HERE, ROOT, SIC_PROJECT, check_frozen_inputs, estimator


def main():
    check_frozen_inputs()
    inputs=estimator.load_inputs()
    primary, _, _, final, _=estimator.run_point_analysis(inputs,estimator.AnalysisConfig('v10'))
    rows=[]
    for (db,strategy),g in final.groupby(['database','strategy']):
        w=g.final_stabilized_ipcw_untruncated
        clipped=g.final_stabilized_ipcw_truncated_1_99
        for label,g0 in [('all_clones',g),('not_artificially_censored',g[g.retained_uncensored_clone.eq(1)])]:
            sel=g0.index
            rows.append(dict(database=db,strategy=strategy,population=label,clones=len(sel),
                             patients=g0.subject_id.nunique(),untruncated_min=w.loc[sel].min(),
                             untruncated_median=w.loc[sel].median(),untruncated_max=w.loc[sel].max(),
                             truncated_min=clipped.loc[sel].min(),truncated_max=clipped.loc[sel].max(),
                             clipped_lower=int((clipped.loc[sel]>w.loc[sel]).sum()),
                             clipped_upper=int((clipped.loc[sel]<w.loc[sel]).sum())))
    pd.DataFrame(rows).to_csv(HERE/'ipcw_truncation_aggregate.csv',index=False)
    src=ROOT/'output/csa_aki_deresus_phase0_5_r3_final_rescue_timing_20260925/15_decision_eligibility.csv'
    cases=pd.read_csv(src)
    for name in ['decision_time','deathtime','dischtime','outtime']:
        cases[name]=pd.to_datetime(cases[name],errors='coerce')
    gates={
        'alive_and_observable':(cases.deathtime.isna()|cases.decision_time.lt(cases.deathtime))
                               & cases.decision_time.lt(cases.dischtime)
                               & cases.decision_time.lt(cases.outtime),
        'active_dose_above_zero_and_no_more_than_0_20':cases.decision_neq_dose.gt(0)&cases.decision_neq_dose.le(.20),
        'continuous_pressors_in_previous_3_hours':cases.established_support_ge3h.eq(1),
        'no_stage2plus_before_or_at_decision':cases.stage2plus_before_decision.eq(0),
        'no_rrt_before_or_at_decision':cases.rrt_before_decision.eq(0),
        'frozen_overall_eligibility':cases.phase05r3_eligible_decision.eq(1),
    }
    # Report overlapping exclusions independently. A historical intermediate source
    # cannot be appended to the final H0 funnel without checking common identifiers.
    a=[]
    for name,mask in gates.items():
        selected=cases.loc[mask]
        a.append(dict(screen=name,total_candidates=len(cases),passed_decisions=len(selected),
                      not_passed_decisions=len(cases)-len(selected),patients_passing=selected.subject_id.nunique()))
    pd.DataFrame(a).to_csv(HERE/'historical_mimic_eligibility_screen_aggregate.csv',index=False)
    sources=[
        ('MIMIC','preccw','mixed_see_step_definition',ROOT/'output/csa_vaso_tte_v3_1_preccw_gate/01_cohort_reconciliation.csv'),
        ('MIMIC','h0','mixed_see_step_definition',ROOT/'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/H0_02_harmonized_eligibility_funnel.csv'),
        ('SICdb','cardiac_source','cases_and_patients',SIC_PROJECT/'outputs/phaseS0_2_harmonized_pressor_gate/S02_02_cardiac_population_funnel.csv'),
        ('SICdb','creatinine_phenotype','cases_and_patients',SIC_PROJECT/'outputs/phaseS0_feasibility/S0_08_aki_funnel.csv')]
    blocks=[]
    for db,stage,unit,path in sources:
        frame=pd.read_csv(path).rename(columns={'metric':'step'})
        frame.insert(0,'database',db)
        frame.insert(1,'phase',stage)
        frame.insert(2,'unit',unit)
        frame['source_filename']=path.name
        blocks.append(frame)
    final_path=SIC_PROJECT/'outputs/phaseS1_3r1_terminal_truncation_repair/S13_09_clone_flow_summary.csv'
    flow=pd.read_csv(final_path).rename(columns={'metric':'step'})
    verified=flow.pivot(index='database',columns='step',values='n')
    assert verified.loc['MIMIC','clones']==4556 and verified.loc['SICdb','clones']==456
    flow=flow.assign(phase='final_frozen_V10',unit='see_step_definition',source_filename=final_path.name)
    blocks.append(flow)
    pd.concat(blocks,ignore_index=True).to_csv(HERE/'screening_source_reconciliation_aggregate.csv',index=False)
    print('Frozen analysis flow and truncation reconciled for 2 databases',flush=True)


if __name__=='__main__':
    main()

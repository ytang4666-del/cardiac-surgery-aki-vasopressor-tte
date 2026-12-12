"""Audit result clocks and one lactate-trend sensitivity. Emit aggregates only."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
if HERE.parent.name == 'source':
    base, modules = HERE.parent, ('second_audit', 'revision', 'recovery')
else:
    base, modules = HERE.parents[1], ('perioperative_second_audit',
                                      'perioperative_revision_data_audit',
                                      'perioperative_recovery_model')
for folder in modules:
    sys.path.insert(0, str(base / folder))

from build_features import distinct_specimen_times

TERM = 'lactate_change_per_h'


def lactate_trends(hourly, labs):
    keys = ['subject_id', 'case_id', 'row_start']
    cutoffs = hourly[keys].drop_duplicates()
    samples = labs[labs.marker.eq('lactate')
                   & labs.valueuom.str.lower().eq('mmol/l')
                   & labs.lab_hadm_id.eq(labs.hadm_id.astype(str))
                   & labs.available.ge(labs.measured)]
    history = {k: distinct_specimen_times(x)
               for k, x in samples.groupby(['subject_id', 'stay_id'], sort=False)}
    groups = []
    for (patient, stay), at_case in cutoffs.groupby(keys[:2], sort=False):
        g = at_case.copy()
        measurements = history.get((patient, stay))
        rows = []
        for cutoff in pd.to_datetime(g.row_start, unit='s'):
            pair = None if measurements is None else measurements.loc[
                measurements.available.lt(cutoff)
                & measurements.measured.ge(cutoff - pd.Timedelta(hours=24))].tail(2)
            if pair is None or len(pair) < 2:
                rows.append((np.nan, np.nan, np.nan))
                continue
            first, last = pair.iloc[0], pair.iloc[1]
            span = (last.measured - first.measured).total_seconds() / 3600
            age = (cutoff - last.measured).total_seconds() / 3600
            slope = (last.val - first.val) / span if span >= 1 else np.nan
            assert 0 < age <= 24 and span > 0
            rows.append((slope, span, age))
        g[[TERM, 'lactate_pair_hours', 'lactate_latest_age_h']] = np.asarray(rows)
        groups.append(g)
    return pd.concat(groups, ignore_index=True)


def clock_audit(panel, labs, eligible, output):
    decisions = panel.loc[panel.row_start.eq(panel.decision_time),
                          ['subject_id','case_id','trial_id','row_start']].drop_duplicates()
    assert len(decisions) == 2278 and decisions.trial_id.is_unique
    all_labs = {k: g for k, g in labs[labs.marker.eq('creatinine')].groupby('stay_id')}
    rows = []
    for d in decisions.itertuples(index=False):
        g = all_labs[d.case_id].sort_values(['measured', 'val', 'available'],
                                             ascending=[False, False, True])
        cutoff = pd.Timestamp(d.row_start, unit='s')
        ref = g[g.measured.lt(g.intime)].iloc[0]
        history = g.loc[g.measured.ge(g.intime) & g.measured.le(cutoff)]
        stored = history[history.available.ge(history.measured) & history.available.le(cutoff)]
        v1, v2 = history.val.iloc[0], stored.val.iloc[0] if len(stored) else np.nan
        below = [np.isfinite(v) and v - ref.val < .3-1e-10 and v < 1.5*ref.val-1e-10
                 for v in (v1, v2)]
        if d.trial_id in eligible:
            assert np.isfinite(v2) and ref.measured <= ref.available <= cutoff
        rows.append((d.subject_id, d.trial_id in eligible, *below, np.isfinite(v2)))
    data = pd.DataFrame(rows, columns=['patient','result_in_system','below_chart','below_store','has_stored'])
    summaries = []
    for label, g in [('V10', data), ('result_in_system', data[data.result_in_system])]:
        assert g.below_chart.sum() == 69
        for col in ('below_chart','below_store'):
            summaries.append(dict(scope=label, clock=col.removeprefix('below_'),
                                  decisions=len(g), patients=g.patient.nunique(),
                                  below_decisions=int(g[col].sum()),
                                  below_patients=g.loc[g[col],'patient'].nunique(),
                                  missing_recent=int((~g.has_stored).sum()) if col=='below_store' else 0))
    frame = pd.DataFrame(summaries)
    assert frame.loc[frame.scope.eq('result_in_system') & frame.clock.eq('store'),'below_decisions'].item() == 44
    frame.to_csv(output/'creatinine_recovery_clock_aggregate.csv', index=False)
    print('Clock audit confirmed 69 by specimen time and 44 by result entry among 2,014 eligible decisions.', flush=True)


def support(panel, output):
    records = []
    risk = panel[panel.risk_set_included.eq(1)]
    decision = panel[panel.row_start.eq(panel.decision_time)].drop_duplicates('trial_id')
    for label, state, g in [('both','T0_decisions',decision), *[
        (s,'all_risk_rows',g) for s,g in risk.groupby('strategy')], *[
        (s,t,g) for (s,t),g in risk.groupby(['strategy','model_state'])]]:
        obs = g[g[TERM].notna()]
        uncensored = g[g.uncensored.eq(1)]
        records.append(dict(strategy=label,state=state,rows=len(g),observed=len(obs),
                            fraction=len(obs)/len(g), patients=g.subject_id.nunique(),
                            patients_observed=obs.subject_id.nunique(),
                            retained_rows=len(uncensored),retained_observed=uncensored[TERM].notna().sum(),
                            pair_q25_h=obs.lactate_pair_hours.quantile(.25),
                            pair_median_h=obs.lactate_pair_hours.median(),
                            pair_q75_h=obs.lactate_pair_hours.quantile(.75),
                            latest_age_median_h=obs.lactate_latest_age_h.median()))
    result = pd.DataFrame(records)
    result.to_csv(output/'lactate_trend_coverage_aggregate.csv', index=False)
    print(result.loc[result.state.isin(['all_risk_rows','T0_decisions']),
                     ['strategy','state','rows','observed','patients_observed','pair_median_h']].to_string(index=False),flush=True)
    return result.loc[result.state.eq('all_risk_rows'),'fraction'].ge(.5).all() and result.observed.gt(0).all()


def diagnostics(estimator, recovery, source, columns, label):
    with recovery.denominator(columns):
        risk, final, _ = estimator.refit_ipcw(source['hourly'])
    out = estimator.final_estimator_diagnostics(final, risk)
    for strategy, g in final[final.retained_uncensored_clone.eq(1)].groupby('strategy'):
        out.loc[out.strategy.eq(strategy),'patient_ESS'] = estimator.ess(
            g.groupby('subject_id').final_stabilized_ipcw_truncated_1_99.sum())
    balance = []
    for (strategy,state), g in risk.groupby(['strategy','model_state']):
        kept = g[g.uncensored.eq(1)]
        weights = kept.cumulative_stabilized_ipcw.to_numpy()
        for term in ('decision_neq_z', TERM+'_recovery_model', TERM+'_recovery_missing'):
            x, y = g[term].to_numpy(), kept[term].to_numpy()
            balance.append(dict(model=label,strategy=strategy,state=state,covariate=term,
                                risk_rows=len(g),retained_rows=len(kept),
                                SMD_before=recovery.smd(x,y,np.ones(len(y))),
                                SMD_weighted=recovery.smd(x,y,weights)))
    return out.assign(model=label), pd.DataFrame(balance)


def main(output, workers, focused_draws):
    import run_clinical_recovery_model as clinical
    from run_focused_cluster_bootstrap import estimate, initialize, replay
    from run_mimic_audit import estimator, match_labs, restrict_inputs, check_frozen_inputs
    from read_labs import source_labs

    output.mkdir(parents=True, exist_ok=True)
    check_frozen_inputs()
    matches = match_labs()
    eligible = set(matches.loc[matches.seconds_from_available.ge(0),'trial_id'])
    assert len(eligible) == 2014
    labs = source_labs()
    with patch.object(clinical, 'source_labs', return_value=labs):
        full, expanded, _ = clinical.trials_in_original_order()
    clock_audit(full['hourly'], labs, eligible, output)
    source = restrict_inputs(full, eligible)
    keys = ['subject_id','case_id','row_start']
    panel = source['hourly'].merge(lactate_trends(source['hourly'], labs),
                                   on=keys, validate='many_to_one')
    if not support(panel, output):
        print('Prespecified coverage check failed. No outcome model was fitted.',flush=True)
        return
    del labs
    recovery = clinical.recovery
    with patch.object(recovery, 'ALL_TERMS', [TERM]):
        source['hourly'], extension, preprocessing = recovery.prepare_covariates(panel)
    preprocessing.to_csv(output/'lactate_trend_preprocessing_aggregate.csv',index=False)
    new_columns = [*expanded,*extension]
    config = estimator.AnalysisConfig('r1_lactate_trend', database='MIMIC')
    patients = set(estimator.subject_list_for_config(source,config,'MIMIC'))
    clones = estimator.make_common_or_broader_outcomes(source['clones'],config.endpoint)
    assert len(patients) == 395 and len(clones) == 4028
    baseline = estimate(source,clones,expanded,None,verify=True)
    np.testing.assert_allclose(baseline['RD'],-0.056913988184957076,atol=1e-9,rtol=0)
    for label, columns in [('expanded',expanded),('expanded_plus_lactate_trend',new_columns)]:
        w,b = diagnostics(estimator,recovery,source,columns,label)
        w.to_csv(output/f'{label}_lactate_weight_diagnostics_aggregate.csv',index=False)
        b.to_csv(output/f'{label}_lactate_balance_aggregate.csv',index=False)
        print(w[['model','strategy','minimum_denominator_probability','patient_ESS','ESS']].to_string(index=False),flush=True)
    point = estimate(source,clones,new_columns,None,verify=True)
    print('Validated the same-sample comparator and fitted the lactate trend point estimate.',flush=True)
    subjects = estimator.subject_list_for_config(full,config,'MIMIC')
    rng = np.random.default_rng(estimator.PRIMARY_SEED)
    draws = [(i,rng.choice(subjects,len(subjects),replace=True)) for i in range(1,1001)]
    archived = pd.read_csv(focused_draws)
    comparator = archived[archived.analysis.eq('available_expanded')].set_index('attempt').sort_index()
    assert comparator.valid.eq(1).all()
    for i in (1,500,1000):
        counts = pd.Series(draws[i-1][1]).value_counts().astype(float)
        assert int(counts[counts.index.isin(patients)].sum()) == comparator.at[i,'sampled_patient_instances']
        checked = estimate(source,clones,expanded,counts,verify=True)
        np.testing.assert_allclose([checked[k] for k in ('A_risk','B_risk','RD')],
                                   comparator.loc[i,['A_risk','B_risk','RD']].astype(float),atol=1e-9,rtol=0)
    work = {'expanded_plus_lactate_trend':(source,clones,new_columns,patients)}
    reps = []
    with ProcessPoolExecutor(max_workers=workers,initializer=initialize,initargs=(work,)) as pool:
        tasks = [pool.submit(replay,draws[i:i+20]) for i in range(0,len(draws),20)]
        for j,done in enumerate(as_completed(tasks),1):
            reps.extend(done.result())
            if j % 10 == 0:
                print(f'Processed {len(reps)} of 1,000 cluster draws.',flush=True)
    result = pd.DataFrame(reps).set_index('attempt').sort_index()
    assert result.index.equals(comparator.index)
    for col in ('sampled_patient_instances','distinct_sampled_patients'):
        np.testing.assert_array_equal(result[col],comparator[col])
    result['expanded_RD'] = comparator.RD
    result['paired_change'] = result.get('RD',np.nan)-comparator.RD
    result.to_csv(output/'lactate_trend_cluster_draws_aggregate.csv')
    valid = result[result.valid.eq(1)]
    summary = dict(patients=395,decisions=2014,attempted=len(result),valid=len(valid),
                   failed=len(result)-len(valid),**point,expanded_RD=baseline['RD'],
                   paired_change=point['RD']-baseline['RD'])
    for term in ('A_risk','B_risk','RD','RR','paired_change'):
        summary[term+'_lower'],summary[term+'_upper']=valid[term].quantile([.025,.975])
    pd.DataFrame([summary]).to_csv(output/'lactate_trend_intervals_aggregate.csv',index=False)
    print(pd.DataFrame([summary]).to_string(index=False),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=5)
    parser.add_argument('--focused-draws',type=Path,required=True)
    args = parser.parse_args()
    main(args.output,args.workers,args.focused_draws)

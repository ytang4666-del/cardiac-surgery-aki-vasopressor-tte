"""Check observability of completed hourly SICdb urine bins around each decision."""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'revision'))
from run_mimic_audit import check_frozen_inputs, duckdb, estimator
from run_sicdb_audit import RAW
from run_additional_effects import arm_support, estimate, initialize, replay, ARCHIVE


def main():
    check_frozen_inputs()
    inputs = estimator.load_inputs()
    clones = inputs['clones']
    selected = clones[clones.database.eq('SICdb') & clones.strategy.eq(estimator.STRATEGY_A)]
    fields = ['CaseID', 'ICUOffset', 'WeightOnAdmission']
    cohort = selected.merge(pd.read_csv(RAW / 'cases.csv.gz', usecols=fields), on='CaseID', validate='many_to_one')
    assert (len(cohort), cohort.PatientID.nunique()) == (228, 81)
    with duckdb.connect(':memory:') as conn:
        conn.execute('SET threads=2')
        conn.register('cases', cohort[['CaseID']].drop_duplicates())
        records = conn.execute("""
            SELECT f.CaseID,f.Offset,try_cast(f.Val AS DOUBLE) AS val
              FROM read_csv_auto(?) f JOIN cases USING(CaseID)
             WHERE f.DataID=725
        """, [str(RAW / 'data_float_h.csv.gz')]).df()
    records = records[records.val.ge(0) & np.isfinite(records.val)].copy()
    records['bin'] = (records.Offset // 3600).astype(int)
    bins = records.groupby(['CaseID', 'bin']).val.agg(['nunique', 'min'])
    lookup = {key: group.droplevel('CaseID')['min'].to_dict()
              for key, group in bins[bins['nunique'].eq(1)].groupby(level='CaseID')}
    coverage_rows = []
    urine_selected = set()
    for rec in cohort.itertuples(index=False):
        rightmost = int((rec.decision_time + rec.ICUOffset) // 3600)
        measured = lookup.get(rec.CaseID, {})
        has_weight = pd.notna(rec.WeightOnAdmission) and rec.WeightOnAdmission > 0
        for n in (6, 12, 24):
            coverage_rows.append(dict(window=n, patient=rec.PatientID,
                                      recorded_all_bins=set(range(rightmost-n, rightmost)).issubset(measured),
                                      weight_recorded=has_weight))
        full = set(range(rightmost-12, rightmost)).issubset(measured)
        if full and has_weight:
            weight = rec.WeightOnAdmission / 1000
            six = sum(measured[hour] for hour in range(rightmost-6, rightmost)) / (6 * weight)
            twelve = sum(measured[hour] for hour in range(rightmost-12, rightmost)) / (12 * weight)
            if six < .5 <= twelve:
                urine_selected.add(rec.trial_id)
    frame = pd.DataFrame(coverage_rows)
    results = []
    for n, group in frame.groupby('window'):
        complete = group.recorded_all_bins
        with_weight = complete & group.weight_recorded
        results.append(dict(window_hours=n, eligible_decisions=len(group),
                            eligible_patients=group.patient.nunique(), complete_bins_decisions=complete.sum(),
                            complete_bins_patients=group.loc[complete, 'patient'].nunique(),
                            complete_bins_and_weight_decisions=with_weight.sum(),
                            complete_bins_and_weight_patients=group.loc[with_weight, 'patient'].nunique()))
    result = pd.DataFrame(results)
    assert result.complete_bins_decisions.is_monotonic_decreasing
    result.to_csv(HERE / 'sicdb_urine_window_coverage_aggregate.csv', index=False)
    print(result.to_string(index=False), flush=True)
    sicdb = clones[clones.database.eq('SICdb')]
    numbers = arm_support(sicdb, urine_selected)
    run = numbers[0] >= 20 and min(numbers[2:]) >= 10
    support = pd.DataFrame([dict(patients=numbers[0], decisions=numbers[1], A_completers=numbers[2],
                                 B_completers=numbers[3], estimate_supported=int(run))])
    support.to_csv(HERE / 'sicdb_urine_concordance_support_aggregate.csv', index=False)
    print(support.to_string(index=False), flush=True)
    if not run:
        return
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from run_mimic_audit import restrict_inputs
    bundle = {key: table[table.database.eq('SICdb')].copy() for key, table in inputs.items()}
    job = (restrict_inputs(bundle, urine_selected), [], None)
    label = ('SICdb', 'urine_concordant_at_T0')
    config = estimator.AnalysisConfig('urine_concordant_at_T0', database='SICdb')
    point = estimate('SICdb', job, verify=True)
    rng = np.random.default_rng(estimator.PRIMARY_SEED)
    mimic_subjects = estimator.subject_list_for_config(inputs, config.__class__('revision_v10'), 'MIMIC')
    _ = [rng.choice(mimic_subjects, len(mimic_subjects), replace=True) for _ in range(1000)]
    sic_subjects = estimator.subject_list_for_config(bundle, config, 'SICdb')
    draws = [rng.choice(sic_subjects, len(sic_subjects), replace=True) for _ in range(1000)]
    old = pd.read_csv(ARCHIVE).query("database=='SICdb'").set_index('attempt_id').sort_index()
    np.testing.assert_array_equal(old.sampled_distinct_patients, [len(set(draw)) for draw in draws])
    with ProcessPoolExecutor(max_workers=4, initializer=initialize, initargs=({label: job},)) as pool:
        tasks = [pool.submit(replay, label, i+1, draws[i:i+25]) for i in range(0,1000,25)]
        rows = [row for future in as_completed(tasks) for row in future.result()[1]]
    m = pd.DataFrame(rows).sort_values('attempt')
    assert len(m)==1000 and m.attempt.is_unique
    m['paired_RD_change'] = m.RD - m.attempt.map(old.RD)
    m.to_csv(HERE / 'sicdb_urine_sensitivity_bootstrap_aggregate.csv', index=False)
    valid = m[m.valid.eq(1)]
    point.update(patients=numbers[0], decisions=numbers[1], valid=len(valid), failed=1000-len(valid))
    for metric in ('RD', 'RR', 'paired_RD_change'):
        point[metric+'_lower'], point[metric+'_upper'] = valid[metric].quantile([.025,.975])
    pd.DataFrame([point]).to_csv(HERE / 'sicdb_urine_sensitivity_intervals_aggregate.csv', index=False)
    print(pd.DataFrame([point]).to_string(index=False), flush=True)


if __name__ == '__main__':
    main()

"""Read-only replay of V10 and result-availability restriction on frozen decisions."""
import argparse
import hashlib
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get('PERIOP_MIMIC_PROJECT', str(HERE.parents[1])))
SIC_PROJECT = Path(os.environ.get('PERIOP_SICDB_PROJECT', str(HERE.parent / 'historical' / 'sicdb')))
LOCAL_CATALOG = Path(os.environ.get('PERIOP_MIMIC_CATALOG_ROOT', '/example/local/ClinicalData_Local'))
sys.path.insert(0, str(HERE.parent / 'historical' / 'sicdb' / 'src'))
import duckdb
import s2_frozen_effect_estimation as estimator

if os.environ.get('PERIOP_SICDB_PROJECT'):
    estimator.ROOT = SIC_PROJECT
    estimator.S13_OUT = SIC_PROJECT / 'outputs' / 'phaseS1_3r1_terminal_truncation_repair'
    estimator.S14_OUT = SIC_PROJECT / 'outputs' / 'phaseS1_4r3_final_ipcw_seal'


def check_frozen_inputs():
    ledger = estimator.ROOT / 'outputs/phaseS2r2_competing_risk_repair/source_lock_ledger.csv'
    if not ledger.is_file():
        raise FileNotFoundError('Set PERIOP_SICDB_PROJECT to the authorised frozen SICdb analysis project. See README.md.')
    for row in pd.read_csv(ledger).itertuples():
        assert estimator.sha256_file(Path(row.source)) == row.sha256, row.component
    snapshot = next(ROOT.glob('tmp/manuscript_v2_sources_20260928_205118/*s2r2*/src/s2_frozen_effect_estimation.py'))
    import re
    # The public snapshot changes only the local review-output path.
    original, count = re.subn(
        rb'^REVIEW_DIR = Path\("[^\"\r\n]+/output/review_packages"\)$',
        b'REVIEW_DIR = Path("/example/local/Documents/mimic_cabg_aki_project/output/review_packages")',
        snapshot.read_bytes(), flags=re.MULTILINE)
    assert count == 1 and original == Path(estimator.__file__).read_bytes()
    return ledger


def match_labs():
    h0 = ROOT / 'output/csa_aki_deresus_mimic_h0_pressor_bridge_20260926/01_clone_level_dataset.csv'
    with duckdb.connect(str(LOCAL_CATALOG / 'catalog/clinical_raw_2026-11-23.duckdb'), read_only=True) as con:
        con.execute('SET threads=4')
        linked = con.execute((HERE / 'mimic_result_time.sql').read_text(), [str(h0)]).df()
    assert len(linked) == 2278 and linked.subject_id.nunique() == 422
    assert linked.trial_id.is_unique and linked.n_labs.eq(1).all() and linked.n_times.eq(1).all()
    assert linked.delay_seconds.ge(0).all()
    return linked


def restrict_inputs(inputs, trials):
    return {key: frame[frame.trial_id.isin(trials)].copy() if 'trial_id' in frame else frame
            for key, frame in inputs.items()}


def audit_early_events(clones, segments):
    event_columns = {
        'renal_progression': 'renal', 'death_competing': 'death',
        'alive_discharge_competing': 'alive_discharge',
    }
    cl = clones.assign(hours=(clones.terminal_time-clones.decision_time)/3600.0)
    terminals = cl[cl.hours.between(0, 6) & cl.terminal_reason.isin(event_columns)]
    counts = []
    for (database, strategy), group in cl.groupby(['database', 'strategy']):
        sel = terminals[terminals.database.eq(database) & terminals.strategy.eq(strategy)]
        seg = segments[segments.database.eq(database) & segments.strategy.eq(strategy)]
        for terminal, outcome in event_columns.items():
            x = sel[sel.terminal_reason.eq(terminal)]
            y = seg[seg.event_cause.eq(outcome) & seg.end.between(0, 6)]
            found = x.merge(y[['clone_id','end','segment_type']], on='clone_id', validate='one_to_one')
            assert np.allclose(found.hours, found.end, rtol=0, atol=1e-8)
            counts.append({'database':database,'strategy':strategy,'event':outcome,
                'candidate_early_events':int(((group[{'renal':'renal_event_time','death':'death_time','alive_discharge':'alive_discharge_time'}[outcome]]-group.decision_time)/3600.0).between(0,6).sum()),
                'terminal_early_events':len(x),'terminal_early_patients':x.PatientID.nunique(),
                'in_estimator':len(found),'in_assignment_person_time':sum(found.segment_type.eq('assignment')),
                'in_post_assignment_person_time':sum(found.segment_type.eq('post_assignment')), 'missing_from_estimator':len(x)-len(found)})
    return pd.DataFrame(counts)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--bootstrap', type=int, default=0)
    options = parser.parse_args()
    check_frozen_inputs()
    inputs = estimator.load_inputs()
    linked = match_labs()
    old = inputs['clones'].query("database == 'MIMIC'")
    assert set(old.trial_id) == set(linked.trial_id)
    assert old.groupby('trial_id').size().eq(2).all()
    print('Verified six frozen source hashes and replay code', flush=True)
    baseline, _, segments, _, _ = estimator.run_point_analysis(inputs, estimator.AnalysisConfig('v10_frozen'))
    sealed = pd.read_csv(SIC_PROJECT / 'outputs/phaseS2r2_competing_risk_repair/S2r2_01_primary_effect_estimates.csv')
    replay = baseline.merge(sealed, on='database', suffixes=('_replay', '_sealed'))
    assert len(replay) == 2 and np.allclose(replay.risk_difference_replay, replay.risk_difference_sealed, rtol=0, atol=1e-12)
    early = audit_early_events(inputs['clones'], segments)
    early.to_csv(HERE / 'early_events_aggregate.csv', index=False)
    print(early.to_string(index=False), flush=True)
    print('Verified original RD for both databases', flush=True)
    delays = linked.drop_duplicates('subject_id').delay_seconds / 60
    metrics = pd.Series({
        'matched_decisions':len(linked),'matched_patients':linked.subject_id.nunique(),
        'decisions_before_available':int(linked.seconds_from_available.lt(0).sum()),
        'patients_with_decisions_before_available':linked.loc[linked.seconds_from_available.lt(0),'subject_id'].nunique(),
        'decisions_at_available':int(linked.seconds_from_available.eq(0).sum()),
        'median_delay_minutes':delays.median(),'p25_delay_minutes':delays.quantile(.25),
        'p75_delay_minutes':delays.quantile(.75),'p95_delay_minutes':delays.quantile(.95),
    })
    metrics.rename('value').to_csv(HERE / 'mimic_result_time_aggregate.csv', header=True)
    print(metrics.to_string(), flush=True)
    points = [baseline]
    for label, mask in [('recorded_available_at_or_before',linked.seconds_from_available.ge(0)),
                        ('recorded_available_strictly_before',linked.seconds_from_available.gt(0))]:
        candidates = linked[mask]
        selected = restrict_inputs(inputs, set(candidates.trial_id))
        config = estimator.AnalysisConfig(label, database='MIMIC', bootstrap_target=options.bootstrap,
                                           max_attempts=max(options.bootstrap+50, int(options.bootstrap*1.5)), seed=20261206)
        point, _, _, _, fit = estimator.run_point_analysis(selected, config, refit=True)
        assert fit.numerator_converged.all() and fit.denominator_converged.all()
        point = point.assign(analysis=label, decisions=len(candidates), patients=candidates.subject_id.nunique())
        points.append(point)
        print(point.to_string(index=False), flush=True)
        if label == 'recorded_available_at_or_before':
            bootstrap_source, bootstrap_config = selected, config
    points[0] = points[0].assign(analysis='v10_frozen', decisions=[2278,228], patients=[422,81])
    pd.concat(points, ignore_index=True).to_csv(HERE / 'result_availability_points.csv', index=False)
    if options.bootstrap > 0:
        reps, failures = estimator.bootstrap_analysis(bootstrap_source, bootstrap_config)
        cols = ['database','replicate_id','attempt_id','A_risk','B_risk','RD','RR']
        reps[cols].to_csv(HERE / 'mimic_result_availability_bootstrap.csv', index=False)
        ci = reps.RD.quantile([.025,.975]).tolist()
        print('Availability bootstrap',len(reps),'valid',len(failures),'failed','RD 95% CI',ci,flush=True)


if __name__ == '__main__':
    main()

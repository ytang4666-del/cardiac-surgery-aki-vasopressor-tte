"""Rebuild SICdb clones and the assignment panel in memory, emitting totals only."""

import argparse
from hashlib import sha256
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw-dir', type=Path, required=True)
    parser.add_argument('--frozen-terminal-dir', type=Path, required=True)
    args = parser.parse_args()
    raw = args.raw_dir.resolve(strict=True)
    frozen = args.frozen_terminal_dir.resolve(strict=True)
    sys.path.insert(0, str(Path(__file__).resolve().parent / 'source/historical/sicdb/src'))
    os.environ['SICDB_RAW_DIR'] = str(raw)
    from s0_feasibility import sha256_file
    from s1_2_outcome_assignment_repair import build_inputs, build_clones
    from s1_3_canonical_assignment_contract import canonicalize_clones, build_canonical_assignment_panel

    checksums = {file.lstrip('*'): digest for digest, file in
                 (line.split(maxsplit=1) for line in (raw / 'SHA256SUMS.txt').read_text().splitlines() if line.strip())}
    for member in ('cases.csv.gz', 'medication.csv.gz', 'data_float_h.csv.gz', 'laboratory.csv.gz', 'd_references.csv.gz'):
        assert sha256_file(raw / member) == checksums[member], member
    _, _, _, _, pressor, maps, signals, decisions, _ = build_inputs()
    clones = build_clones(decisions, pressor, maps, signals)
    canonical_input = clones.assign(database='SICdb', strategy=clones.assigned_strategy,
                                    renal_event_time=clones.first_primary_renal_event_time_7d_full)
    original = canonicalize_clones(canonical_input)
    corrected_start = decisions.HospitalDischargeDay * 86400 - decisions.ICUOffset
    corrected_date = decisions.assign(candidate=corrected_start + 86400)
    comparison = canonical_input.merge(corrected_date[['trial_id', 'candidate', 'HospitalDischargeType']],
                                       on='trial_id', validate='many_to_one', sort=False)
    assert comparison.clone_id.equals(canonical_input.clone_id)
    candidate = comparison.candidate
    is_live = comparison.HospitalDischargeType.isin([3129, 3131, 3132])
    in_window = candidate.gt(comparison.decision_time) & candidate.le(comparison.administrative_end_time)
    corrected = canonicalize_clones(canonical_input.assign(alive_discharge_time=candidate.where(
        is_live & in_window & comparison.death_time.isna())))
    columns = ['terminal_time', 'terminal_reason', 'assignment_stop_time',
               'assignment_status', 'artificial_censor', 'common_safety_branch']
    assert corrected[columns].equals(original[columns]), 'Corrected terminal contract differs'
    panel = build_canonical_assignment_panel(corrected)

    reference = pd.read_csv(frozen / 'S13_16_clone_outcome_dataset.csv').query("database == 'SICdb'")
    ordered = reference.set_index('clone_id').reindex(corrected.clone_id)
    assert len(corrected) == len(reference) == 456 and ordered.terminal_time.notna().all()
    for col in ['terminal_time', 'assignment_stop_time']:
        assert np.allclose(ordered[col], corrected[col], atol=1e-6, rtol=0), col
    for col in ['terminal_reason', 'assignment_status', 'artificial_censor', 'common_safety_branch']:
        assert ordered[col].reset_index(drop=True).equals(corrected[col]), col

    reference_panel = pd.read_csv(frozen / 'S13_04_canonical_assignment_panel_sicdb.csv')
    keys = ['clone_id', 'assignment_hour', 'row_start', 'row_end', 'row_type', 'row_type_order']
    matches = panel.merge(reference_panel, on=keys, validate='one_to_one', suffixes=('_replay', '_frozen'))
    assert len(matches) == len(panel) == len(reference_panel) == 2652
    for flag in ('terminal_event', 'artificial_censor_next'):
        assert matches[f'{flag}_replay'].equals(matches[f'{flag}_frozen']), flag
    print('PASS: SICdb source checksums, corrected day-end mapping, 456 clones, 2652 assignment rows')


if __name__ == '__main__':
    main()

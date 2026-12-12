"""Compare the frozen SICdb eligibility set with a case-closing clock correction."""

import argparse
import csv
from pathlib import Path
import sys

import pandas as pd

from run_frozen_estimator_portable import INPUT_HASHES, digest


def on_icu_clock(cases):
    """Express the historical case-closing column on the decision clock."""
    return cases.assign(
        TimeOfStay=pd.to_numeric(cases.TimeOfStay, errors="raise")
        - pd.to_numeric(cases.ICUOffset, errors="raise")
    )


def eligible_keys(decisions):
    keys = [
        (f"SICDBS12_C{row.CaseID}_H{row.decision_hour_after_aki}",
         int(row.PatientID), int(row.CaseID), float(row.decision_t_icu))
        for row in decisions.itertuples(index=False)
    ]
    if len(set(keys)) != len(keys):
        raise ValueError("A replay produced duplicate eligibility keys")
    return set(keys)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, required=True)
    parser.add_argument("--frozen-terminal-dir", type=Path, required=True)
    args = parser.parse_args()

    raw = args.raw_dir.resolve(strict=True)
    frozen = args.frozen_terminal_dir / "S13_16_clone_outcome_dataset.csv"
    if digest(frozen) != INPUT_HASHES[frozen.name]:
        raise ValueError("The S13 frozen comparison file failed its SHA-256 check")
    checksums = dict(
        (name.lstrip("*"), checksum)
        for checksum, name in (line.split(maxsplit=1) for line in
                              (raw / "SHA256SUMS.txt").read_text().splitlines() if line.strip())
    )
    for name in ("cases.csv.gz", "laboratory.csv.gz", "medication.csv.gz", "data_float_h.csv.gz"):
        if digest(raw / name) != checksums[name]:
            raise ValueError(f"SICdb source checksum mismatch for {name}")
    root = Path(__file__).resolve().parent
    sys.path.insert(0, str(root / "source/historical/sicdb/src"))

    import s0_feasibility as source
    from s0_2_harmonized_pressor_gate import (
        CRRT_IDS, ECMO_IDS, build_harmonized_decisions, load_hourly_signal_entries,
    )

    source.SICDB_RAW_DIR = raw
    cases = source.read_member_csv(source.REQUIRED_MEMBERS["cases"])
    cardiac, _, _ = source.build_cardiac_cohort(cases)
    labs = source.load_creatinine_labs(cardiac)
    cohort, _, _ = source.build_aki(cardiac, labs)
    stage1 = cohort.loc[cohort.stage1_csa_aki].copy()
    pressors, _, _ = source.load_pressor_intervals(stage1)
    map_entries, _, _ = source.load_map_entries(stage1)
    signals = load_hourly_signal_entries(stage1, CRRT_IDS | ECMO_IDS)
    historic = eligible_keys(build_harmonized_decisions(stage1, pressors, map_entries, signals))
    corrected_cases = on_icu_clock(stage1)
    corrected = eligible_keys(build_harmonized_decisions(corrected_cases, pressors, map_entries, signals))

    reference = pd.read_csv(frozen, usecols=["database", "trial_id", "PatientID", "CaseID", "decision_time"])
    reference = reference.loc[reference.database.eq("SICdb"), ["trial_id", "PatientID", "CaseID", "decision_time"]]
    frozen_keys = {(trial, int(patient), int(case), float(time))
                   for trial, patient, case, time in reference.itertuples(index=False, name=None)}
    closure = corrected_cases.set_index("CaseID").TimeOfStay.to_dict()
    grid = corrected_cases.TimeOfStay - corrected_cases.aki_onset_t_icu
    exact_grid = grid.between(0, 12 * source.HOUR) & grid.mod(source.HOUR).eq(0)
    summary = {
        "candidate_grid_decisions": len(stage1) * 13,
        "historical_patients": len({row[1] for row in historic}),
        "corrected_patients": len({row[1] for row in corrected}),
        "historical_decisions": len(historic),
        "corrected_decisions": len(corrected),
        "frozen_decisions": len(frozen_keys),
        "historical_only": len(historic - corrected),
        "corrected_only": len(corrected - historic),
        "historical_only_vs_frozen": len(historic - frozen_keys),
        "frozen_only_vs_historical": len(frozen_keys - historic),
        "corrected_only_vs_frozen": len(corrected - frozen_keys),
        "frozen_only_vs_corrected": len(frozen_keys - corrected),
        "candidate_grid_at_corrected_close": int(exact_grid.sum()),
        "historically_eligible_at_corrected_close": sum(time == closure[case] for _, _, case, time in historic),
        "historically_eligible_after_corrected_close": sum(time > closure[case] for _, _, case, time in historic),
        "corrected_eligible_at_or_after_corrected_close": sum(time >= closure[case] for _, _, case, time in corrected),
        "missing_corrected_close_stage1_cases": int(corrected_cases.TimeOfStay.isna().sum()),
    }
    writer = csv.DictWriter(sys.stdout, fieldnames=list(summary), lineterminator="\n")
    writer.writeheader()
    writer.writerow(summary)
    return 0 if historic == corrected == frozen_keys else 1


if __name__ == "__main__":
    raise SystemExit(main())

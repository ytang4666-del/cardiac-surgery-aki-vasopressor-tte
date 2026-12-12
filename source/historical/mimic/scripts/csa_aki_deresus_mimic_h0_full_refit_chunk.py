#!/usr/bin/env python3
"""Parallelizable full-IPCW-refit bootstrap chunk for MIMIC H0."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import traceback
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PRIMARY_WEIGHT = "truncated_1_99"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run one H0 full-refit bootstrap chunk.")
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--target-successes", type=int, default=250)
    parser.add_argument("--max-attempts", type=int, default=330)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--chunk-id", type=int, required=True)
    return parser.parse_args()


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    if spec.loader is None:
        raise RuntimeError(f"Cannot load module from {path}.")
    spec.loader.exec_module(module)
    return module


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_manifest(outdir: Path) -> None:
    rows = []
    for path in sorted(outdir.glob("*")):
        if path.is_file() and path.name != "sha256_manifest.txt":
            rows.append({"file": path.name, "sha256": sha256_file(path)})
    pd.DataFrame(rows).to_csv(outdir / "sha256_manifest.txt", index=False)


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    phase1b = load_module(
        "phase1b_r8",
        ROOT / "scripts" / "csa_aki_deresus_phase1b_r8_delayed_staged_ipcw_weights.py",
    )
    phase3a = load_module(
        "phase3a_r1",
        ROOT / "scripts" / "csa_aki_deresus_phase3a_r1_dynamic_risk_set.py",
    )
    phase3b = load_module(
        "phase3b",
        ROOT / "scripts" / "csa_aki_deresus_phase3b_full_refit_bootstrap.py",
    )
    phase3b.PHASE1B_DIR = args.input_dir
    phase3b.PHASE3A_DIR = args.input_dir
    risk, clones, original_point, trial_counts = phase3b.load_inputs(phase1b)
    subjects = np.array(sorted(clones["subject_id"].unique()), dtype=int)
    subject_index = pd.Series(np.arange(len(subjects)), index=subjects)
    rng = np.random.default_rng(args.seed)

    result_rows = []
    failure_rows = []
    model_audit_rows = []
    weight_diag_rows = []
    copy_audit_rows = []
    successful = 0
    attempt = 0
    while successful < args.target_successes and attempt < args.max_attempts:
        attempt += 1
        sampled = rng.choice(subjects, size=len(subjects), replace=True)
        counts_array = np.bincount(subject_index.loc[sampled].to_numpy(), minlength=len(subjects))
        subject_counts = pd.Series(counts_array, index=subjects, dtype=float)
        try:
            estimate, model_audit, weight_diag = phase3b.evaluate_replicate(
                phase1b, phase3a, risk, clones, subject_counts
            )
            successful += 1
            global_rep = (args.chunk_id - 1) * args.target_successes + successful
            estimate.update(
                {
                    "chunk_id": args.chunk_id,
                    "bootstrap_replicate": global_rep,
                    "chunk_replicate": successful,
                    "attempt_id": attempt,
                    "cluster_unit": "subject_id",
                    "weight_version": PRIMARY_WEIGHT,
                    "ipcw_refit": 1,
                    "paired_clone_resampling": 1,
                    "dynamic_person_time_aj": 1,
                }
            )
            result_rows.append(estimate)
            model_audit = model_audit.copy()
            model_audit.insert(0, "chunk_id", args.chunk_id)
            model_audit.insert(1, "bootstrap_replicate", global_rep)
            model_audit.insert(2, "chunk_replicate", successful)
            model_audit.insert(3, "attempt_id", attempt)
            model_audit_rows.append(model_audit)
            weight_diag = weight_diag.copy()
            weight_diag["chunk_id"] = args.chunk_id
            weight_diag["bootstrap_replicate"] = global_rep
            weight_diag_rows.append(weight_diag)
            audit = phase3b.copy_audit(subject_counts, trial_counts, global_rep)
            audit["chunk_id"] = args.chunk_id
            audit["chunk_replicate"] = successful
            copy_audit_rows.append(audit)
            failure_rows.append(
                {
                    "chunk_id": args.chunk_id,
                    "attempt_id": attempt,
                    "bootstrap_replicate": global_rep,
                    "chunk_replicate": successful,
                    "status": "success",
                    "failure_reason": "",
                }
            )
            if successful % 25 == 0:
                print(f"h0_chunk={args.chunk_id} successes={successful} attempts={attempt}", flush=True)
        except Exception as exc:
            failure_rows.append(
                {
                    "chunk_id": args.chunk_id,
                    "attempt_id": attempt,
                    "bootstrap_replicate": np.nan,
                    "chunk_replicate": np.nan,
                    "status": "failed",
                    "failure_reason": str(exc),
                    "traceback": traceback.format_exc(limit=4),
                }
            )

    results = pd.DataFrame(result_rows)
    failures = pd.DataFrame(failure_rows)
    failed_n = int((failures["status"] == "failed").sum()) if not failures.empty else 0
    summary = phase3b.summarize_bootstrap(results, original_point, attempt, failed_n)
    results.to_csv(args.out_dir / "full_refit_bootstrap_results.csv", index=False)
    failures.to_csv(args.out_dir / "full_refit_failure_log.csv", index=False)
    summary.to_csv(args.out_dir / "full_refit_bootstrap_summary.csv", index=False)
    (pd.concat(model_audit_rows, ignore_index=True) if model_audit_rows else pd.DataFrame()).to_csv(
        args.out_dir / "full_refit_model_audit.csv", index=False
    )
    (pd.concat(weight_diag_rows, ignore_index=True) if weight_diag_rows else pd.DataFrame()).to_csv(
        args.out_dir / "full_refit_weight_diagnostics.csv", index=False
    )
    pd.DataFrame(copy_audit_rows).to_csv(args.out_dir / "full_refit_copy_audit.csv", index=False)
    metadata = {
        "chunk_id": args.chunk_id,
        "seed": args.seed,
        "target_successes": args.target_successes,
        "attempts": attempt,
        "successful": int(len(results)),
        "failed": failed_n,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "input_dir": str(args.input_dir),
    }
    (args.out_dir / "metadata.json").write_text(json.dumps(metadata, indent=2, sort_keys=True), encoding="utf-8")
    write_manifest(args.out_dir)
    print(f"Wrote {args.out_dir}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""MIMIC H0 harmonized pressor-only bridge for CSA-AKI sequential TTE.

This postprocesses the H0 clone/censor and IPCW SQL outputs, refits IPCW for
the pressor-only strategy, runs dynamic weighted AJ, and performs a patient-level
full-IPCW-refit bootstrap if the prespecified positivity gate passes.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import shutil
import traceback
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd


RUN_DATE = "20260926"
ROOT = Path(__file__).resolve().parents[1]
OUTDIR = ROOT / "output" / f"csa_aki_deresus_mimic_h0_pressor_bridge_{RUN_DATE}"
ZIP_PATH = ROOT / "output" / f"csa_aki_deresus_mimic_h0_pressor_bridge_{RUN_DATE}.zip"
A_STRATEGY = "A_deintensification_target"
B_STRATEGY = "B_deferred_maintenance"
PRIMARY_WEIGHT = "truncated_1_99"
WEIGHT_VERSIONS = ["untruncated", "truncated_1_99", "truncated_2_5_97_5"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build MIMIC H0 pressor-only bridge outputs.")
    parser.add_argument("--out-dir", type=Path, default=OUTDIR)
    parser.add_argument("--zip-path", type=Path, default=ZIP_PATH)
    parser.add_argument("--bootstrap-successes", type=int, default=1000)
    parser.add_argument("--max-bootstrap-attempts", type=int, default=1250)
    parser.add_argument("--bootstrap-seed", type=int, default=20260926)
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


def relpath(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path.resolve())


def copy_csv(src: Path, dst: Path) -> None:
    df = pd.read_csv(src)
    df.to_csv(dst, index=False)


def run_ipcw(args: argparse.Namespace, phase1b) -> None:
    phase1b.write_outputs(
        argparse.Namespace(
            risk_set=args.out_dir / "10_censor_model_risk_set.csv",
            clone_level=args.out_dir / "01_clone_level_dataset.csv",
            out_dir=args.out_dir,
        )
    )


def load_weight_limits(outdir: Path) -> dict[str, tuple[float, float]]:
    diag = pd.read_csv(outdir / "13_ipcw_weight_diagnostics.csv")
    limits = {}
    for version in WEIGHT_VERSIONS:
        row = diag[
            diag["weight_version"].eq(version)
            & diag["assigned_strategy"].eq("OVERALL")
        ].iloc[0]
        limits[version] = (float(row["lower_truncation_limit"]), float(row["upper_truncation_limit"]))
    return limits


def dynamic_aj_outputs(args: argparse.Namespace, phase3a) -> pd.DataFrame:
    clones = pd.read_csv(args.out_dir / "01_clone_level_dataset.csv")
    rows = pd.read_csv(args.out_dir / "15_ipcw_row_level_weights.csv")
    retained = pd.read_csv(args.out_dir / "14_final_applied_weight_by_clone.csv")
    clones = phase3a.parse_times(clones, ["decision_time", "terminal_time"])
    rows = phase3a.parse_times(rows, ["decision_time", "interval_start", "interval_end", "terminal_time"])
    retained = phase3a.parse_times(retained, ["decision_time", "assignment_stop_time", "terminal_time"])
    limits = load_weight_limits(args.out_dir)
    segments = phase3a.build_person_time(clones, rows, retained, limits)
    aj_events, aj_summary = phase3a.point_aj_results(segments)
    fixed_boot = phase3a.bootstrap_aj(segments)
    rd = phase3a.risk_difference_table(aj_summary, fixed_boot)
    curve = phase3a.build_hourly_curve(aj_events)

    segments.to_csv(args.out_dir / "28_dynamic_person_time.csv", index=False)
    aj_events.to_csv(args.out_dir / "02_aj_events.csv", index=False)
    aj_summary.to_csv(args.out_dir / "03_aj_summary.csv", index=False)
    rd.to_csv(args.out_dir / "03_aj_risk_difference.csv", index=False)
    fixed_boot.to_csv(args.out_dir / "29_fixed_weight_bootstrap.csv", index=False)
    curve.to_csv(args.out_dir / "H0_11_weighted_cif.csv", index=False)
    return rd


def positivity_gate(outdir: Path) -> tuple[bool, pd.DataFrame]:
    term = pd.read_csv(outdir / "11_censor_model_term_audit.csv")
    diag = pd.read_csv(outdir / "13_ipcw_weight_diagnostics.csv")
    tails_status = pd.read_csv(outdir / "19_probability_tails_by_uncensored_status.csv")
    final = pd.read_csv(outdir / "14_final_applied_weight_by_clone.csv")
    staged = pd.read_csv(outdir / "27_a_staged_boundary_positivity.csv")
    ess = pd.read_csv(outdir / "18_ipcw_ess_by_strategy_hour.csv")

    untruncated_strategy_diag = diag[
        diag["weight_version"].eq("untruncated")
        & diag["assigned_strategy"].isin([A_STRATEGY, B_STRATEGY])
    ]
    primary_strategy_diag = diag[
        diag["weight_version"].eq(PRIMARY_WEIGHT)
        & diag["assigned_strategy"].isin([A_STRATEGY, B_STRATEGY])
    ]
    h6_adherer = tails_status[
        tails_status["uncensored"].eq(1)
        & tails_status["row_type"].eq("grace_end_boundary")
        & tails_status["assigned_strategy"].eq(A_STRATEGY)
    ]
    checks = [
        ("models_converged", bool((term["numerator_converged"].eq(1)).all() and (term["denominator_converged"].eq(1)).all())),
        ("untruncated_max_weight_lt50", bool(float(untruncated_strategy_diag["max"].max()) < 50.0)),
        ("primary_truncated_max_weight_lt20", bool(float(primary_strategy_diag["max"].max()) < 20.0)),
        ("strategy_ess_gt100", bool(float(untruncated_strategy_diag["ess"].min()) > 100.0)),
        ("final_adherer_probability_no_lt001", bool((final["last_p_uncensored_denominator"].astype(float) < 0.001).sum() == 0)),
        ("a_staged_actual_adherer_no_p_lt001", bool(int(staged["actual_adherer_p_den_lt_0_01_n"].sum()) == 0)),
        ("a_h6_actual_adherer_min_p_ge001", bool(not h6_adherer.empty and float(h6_adherer["min_p_denominator"].min()) >= 0.001)),
        ("hourly_survivor_ess_gt50", bool(float(ess["survivor_cumulative_ess"].min()) > 50.0)),
    ]
    gate = pd.DataFrame(
        [{"check": name, "pass": int(value)} for name, value in checks]
    )
    return bool(gate["pass"].eq(1).all()), gate


def weighted_quantile(values: pd.Series, weights: pd.Series, q: float) -> float:
    x = np.asarray(values, dtype=float)
    w = np.asarray(weights, dtype=float)
    mask = np.isfinite(x) & np.isfinite(w) & (w > 0)
    x = x[mask]
    w = w[mask]
    if len(x) == 0:
        return float("nan")
    order = np.argsort(x)
    x = x[order]
    w = w[order]
    return float(x[np.searchsorted(np.cumsum(w), q * np.sum(w), side="left")])


def h0_full_refit_bootstrap(args: argparse.Namespace, phase1b, phase3a, phase3b) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    phase3b.PHASE1B_DIR = args.out_dir
    phase3b.PHASE3A_DIR = args.out_dir
    risk, clones, original_point, trial_counts = phase3b.load_inputs(phase1b)
    subjects = np.array(sorted(clones["subject_id"].unique()), dtype=int)
    subject_index = pd.Series(np.arange(len(subjects)), index=subjects)
    rng = np.random.default_rng(args.bootstrap_seed)

    result_rows = []
    failure_rows = []
    weight_rows = []
    audit_rows = []
    copy_rows = []
    successful = 0
    attempt = 0
    while successful < args.bootstrap_successes and attempt < args.max_bootstrap_attempts:
        attempt += 1
        sampled = rng.choice(subjects, size=len(subjects), replace=True)
        counts_array = np.bincount(subject_index.loc[sampled].to_numpy(), minlength=len(subjects))
        subject_counts = pd.Series(counts_array, index=subjects, dtype=float)
        try:
            estimate, model_audit, weight_diag = phase3b.evaluate_replicate(
                phase1b, phase3a, risk, clones, subject_counts
            )
            successful += 1
            estimate.update(
                {
                    "bootstrap_replicate": successful,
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
            model_audit.insert(0, "bootstrap_replicate", successful)
            model_audit.insert(1, "attempt_id", attempt)
            audit_rows.append(model_audit)
            weight_diag = weight_diag.copy()
            weight_diag["bootstrap_replicate"] = successful
            weight_rows.append(weight_diag)
            copy_rows.append(phase3b.copy_audit(subject_counts, trial_counts, successful))
            failure_rows.append({"attempt_id": attempt, "bootstrap_replicate": successful, "status": "success", "failure_reason": ""})
            if successful % 25 == 0:
                print(f"h0_full_refit_successes={successful} attempts={attempt}", flush=True)
        except Exception as exc:
            failure_rows.append(
                {
                    "attempt_id": attempt,
                    "bootstrap_replicate": np.nan,
                    "status": "failed",
                    "failure_reason": str(exc),
                    "traceback": traceback.format_exc(limit=4),
                }
            )

    results = pd.DataFrame(result_rows)
    failures = pd.DataFrame(failure_rows)
    summary = phase3b.summarize_bootstrap(
        results,
        original_point,
        attempt,
        int((failures["status"] == "failed").sum()) if not failures.empty else 0,
    )
    results.to_csv(args.out_dir / "30_full_refit_bootstrap_results.csv", index=False)
    summary.to_csv(args.out_dir / "31_full_refit_bootstrap_summary.csv", index=False)
    failures.to_csv(args.out_dir / "32_full_refit_failure_log.csv", index=False)
    (pd.concat(audit_rows, ignore_index=True) if audit_rows else pd.DataFrame()).to_csv(
        args.out_dir / "33_full_refit_model_audit.csv", index=False
    )
    (pd.concat(weight_rows, ignore_index=True) if weight_rows else pd.DataFrame()).to_csv(
        args.out_dir / "34_full_refit_weight_diagnostics.csv", index=False
    )
    pd.DataFrame(copy_rows).to_csv(args.out_dir / "35_full_refit_copy_audit.csv", index=False)
    return results, summary, failures


def classify_signal(primary: pd.Series, joint_rd: float) -> str:
    rd = float(primary["risk_difference_a_minus_b"])
    if rd < -0.05:
        return "HARMONIZED_SIGNAL_PRESERVED"
    if rd < 0:
        return "HARMONIZED_SIGNAL_ATTENUATED"
    return "HARMONIZED_SIGNAL_NOT_SUPPORTED"


def write_bridge_tables(args: argparse.Namespace, fixed_rd: pd.DataFrame, full_summary: pd.DataFrame | None) -> None:
    copy_csv(args.out_dir / "H0_01_common_rescue_mapping.csv", args.out_dir / "H0_01_common_rescue_mapping.csv")
    copy_csv(args.out_dir / "01_clone_level_dataset.csv", args.out_dir / "H0_05_clone_flow.csv")
    copy_csv(args.out_dir / "04_artificial_censor_flow.csv", args.out_dir / "H0_06_artificial_censor_by_strategy_hour.csv")
    copy_csv(args.out_dir / "12_censor_model_probability_tails.csv", args.out_dir / "H0_07_ipcw_probability_diagnostics.csv")
    copy_csv(args.out_dir / "13_ipcw_weight_diagnostics.csv", args.out_dir / "H0_08_ipcw_weight_diagnostics.csv")
    copy_csv(args.out_dir / "18_ipcw_ess_by_strategy_hour.csv", args.out_dir / "H0_09_ess_by_strategy_hour.csv")
    copy_csv(args.out_dir / "21_weighted_selection_balance_audit.csv", args.out_dir / "H0_10_weighted_balance.csv")
    copy_csv(args.out_dir / "10_source_lock_ledger.csv", args.out_dir / "source_lock_ledger.csv")
    copy_csv(args.out_dir / "15_version_passport.csv", args.out_dir / "version_passport.csv")

    spec = pd.DataFrame(
        [
            {
                "component": "Strategy A",
                "definition": "Delayed staged pressor-only de-intensification: h3/h4 off or <=100% decision dose, h5/h6 off or <=75%; unrescued prohibited escalation is deviation; fluid guardrail removed from adherence; selected fluid history retained as covariate.",
            },
            {
                "component": "Strategy B",
                "definition": "Deferred maintenance: support >=75% at each h1-h6 hourly mark; unrescued prohibited escalation is deviation; fluid usual care.",
            },
            {
                "component": "Common rescue",
                "definition": "MAP-based rescue for escalation plus harmonized common safety branch for new MCS or chest/thoracic drainage >=500 mL/6h; blood-product timing audit only.",
            },
        ]
    )
    spec.to_csv(args.out_dir / "H0_04_harmonized_strategy_specification.csv", index=False)

    joint = pd.read_csv(ROOT / "output" / "csa_aki_deresus_mimic_results_freeze_20260926" / "01_primary_full_refit_result.csv")
    joint_rd_row = joint[joint["estimand"].eq("risk_difference_a_minus_b")].iloc[0]
    primary = fixed_rd[fixed_rd["weight_version"].eq(PRIMARY_WEIGHT)].iloc[0].copy()
    label = classify_signal(primary, float(joint_rd_row["original_point_estimate"]))
    primary_effect = fixed_rd.copy()
    primary_effect["h0_interpretation"] = primary_effect["weight_version"].map(lambda _: label)

    if full_summary is not None and not full_summary.empty:
        rows = {}
        for estimand in full_summary["estimand"].unique():
            rows[estimand] = full_summary[full_summary["estimand"].eq(estimand)].iloc[0]
        rd = rows.get("risk_difference_a_minus_b")
        rr = rows.get("risk_ratio_a_over_b")
        primary_mask = primary_effect["weight_version"].eq(PRIMARY_WEIGHT)
        if rd is not None:
            rd_point = float(rd["original_point_estimate"])
            rd_upper = float(rd["ci_upper"])
            if rd_point >= 0:
                label = "HARMONIZED_SIGNAL_NOT_SUPPORTED"
            elif rd_upper >= 0:
                label = "HARMONIZED_SIGNAL_ATTENUATED"
            else:
                label = classify_signal(primary, float(joint_rd_row["original_point_estimate"]))
            primary_effect["h0_interpretation"] = primary_effect["weight_version"].map(lambda _: label)
            primary_effect.loc[primary_mask, "full_refit_ci_lower"] = float(rd["ci_lower"])
            primary_effect.loc[primary_mask, "full_refit_ci_upper"] = float(rd["ci_upper"])
            primary_effect.loc[primary_mask, "full_refit_bootstrap_p_approx"] = float(rd["bootstrap_two_sided_p_approx"])
            primary_effect.loc[primary_mask, "full_refit_successful_replicates"] = int(rd["successful_replicates"])
        if rr is not None:
            primary_effect.loc[primary_mask, "full_refit_rr_ci_lower"] = float(rr["ci_lower"])
            primary_effect.loc[primary_mask, "full_refit_rr_ci_upper"] = float(rr["ci_upper"])
    primary_effect.to_csv(args.out_dir / "H0_12_primary_effect.csv", index=False)

    joint_primary = {
        "analysis": "Original MIMIC joint primary",
        "risk_a": 0.24756,
        "risk_b": 0.35223,
        "risk_difference_a_minus_b": float(joint_rd_row["original_point_estimate"]),
        "risk_ratio_a_over_b": 0.702834,
        "ci_lower": float(joint_rd_row["ci_lower"]),
        "ci_upper": float(joint_rd_row["ci_upper"]),
    }
    h0_primary = primary_effect[primary_effect["weight_version"].eq(PRIMARY_WEIGHT)].iloc[0]
    comparison = pd.DataFrame(
        [
            joint_primary,
            {
                "analysis": "MIMIC harmonized pressor-only",
                "risk_a": float(h0_primary["risk_a"]),
                "risk_b": float(h0_primary["risk_b"]),
                "risk_difference_a_minus_b": float(h0_primary["risk_difference_a_minus_b"]),
                "risk_ratio_a_over_b": float(h0_primary["risk_ratio_a_over_b"]),
                "ci_lower": float(h0_primary.get("full_refit_ci_lower", h0_primary["bootstrap_ci_lower"])),
                "ci_upper": float(h0_primary.get("full_refit_ci_upper", h0_primary["bootstrap_ci_upper"])),
            },
        ]
    )
    h0_rd = float(comparison.loc[1, "risk_difference_a_minus_b"])
    joint_rd = float(comparison.loc[0, "risk_difference_a_minus_b"])
    comparison["absolute_rd_attenuation_vs_joint"] = [0.0, h0_rd - joint_rd]
    comparison["relative_rd_magnitude_vs_joint"] = [1.0, abs(h0_rd) / abs(joint_rd) if joint_rd else np.nan]
    comparison["direction_consistency"] = ["reference", "same_direction" if np.sign(h0_rd) == np.sign(joint_rd) else "different_direction"]
    comparison.to_csv(args.out_dir / "H0_13_joint_vs_harmonized_comparison.csv", index=False)


def write_readme(args: argparse.Namespace) -> None:
    effect = pd.read_csv(args.out_dir / "H0_12_primary_effect.csv")
    primary = effect[effect["weight_version"].eq(PRIMARY_WEIGHT)].iloc[0]
    text = f"""# MIMIC Harmonized Bridge H0: pressor-only common-component replication bridge

Interpretation: **{primary['h0_interpretation']}**

Primary 1/99 dynamic weighted AJ:

- A risk: {float(primary['risk_a']):.4f}
- B risk: {float(primary['risk_b']):.4f}
- RD: {float(primary['risk_difference_a_minus_b']):.4f}
- RR: {float(primary['risk_ratio_a_over_b']):.4f}

Full-refit bootstrap, if present, is patient-level and refits A/B IPCW models in
each replicate. This H0 analysis removes the 250 mL fluid adherence guardrail
from Strategy A; fluid history remains a time-varying confounder.

This package stops at MIMIC H0 and does not run SICdb outcome analysis.
"""
    (args.out_dir / "README.md").write_text(text, encoding="utf-8")


def write_dependency_ledgers(args: argparse.Namespace) -> None:
    inputs = [
        ROOT / "sql" / "56_csa_vaso_tte_v3_1_preccw_gate.sql",
        ROOT / "sql" / "70_csa_aki_deresus_phase0_5_r3_final_rescue_timing.sql",
        ROOT / "sql" / "91_csa_aki_deresus_mimic_h0_pressor_bridge.sql",
        ROOT / "sql" / "92_csa_aki_deresus_mimic_h0_ipcw_preflight.sql",
        ROOT / "scripts" / "csa_aki_deresus_phase1b_r8_delayed_staged_ipcw_weights.py",
        ROOT / "scripts" / "csa_aki_deresus_phase3a_r1_dynamic_risk_set.py",
        ROOT / "scripts" / "csa_aki_deresus_phase3b_full_refit_bootstrap.py",
        ROOT / "scripts" / "csa_aki_deresus_mimic_h0_pressor_bridge.py",
        ROOT / "scripts" / "csa_aki_deresus_mimic_h0_full_refit_chunk.py",
        ROOT / "scripts" / "csa_aki_deresus_mimic_h0_merge_bootstrap_chunks.py",
        ROOT / "output" / "csa_aki_deresus_mimic_results_freeze_20260926" / "01_primary_full_refit_result.csv",
        Path("/example/local/Documents/SICdb_CSA_AKI_TTE/outputs/phaseS0_1_full_replication_gate/S0_1_03_rescue_source_mapping.csv"),
    ]
    pd.DataFrame(
        [{"filename": path.name, "path": str(path), "sha256": sha256_file(path)} for path in inputs if path.exists()]
    ).to_csv(args.out_dir / "H0_14_dependency_hashes.csv", index=False)
    version = pd.read_csv(args.out_dir / "version_passport.csv")
    extra = pd.DataFrame(
        [
            {"field": "h0_script", "value": "scripts/csa_aki_deresus_mimic_h0_pressor_bridge.py"},
            {"field": "bootstrap_successes_requested", "value": str(args.bootstrap_successes)},
            {"field": "created_at_utc", "value": datetime.now(timezone.utc).isoformat()},
        ]
    )
    pd.concat([version, extra], ignore_index=True).to_csv(args.out_dir / "version_passport.csv", index=False)


def write_manifest(outdir: Path) -> None:
    rows = []
    for path in sorted(outdir.glob("*")):
        if path.is_file() and path.name != "sha256_manifest.txt":
            rows.append({"file": path.name, "sha256": sha256_file(path)})
    pd.DataFrame(rows).to_csv(outdir / "sha256_manifest.txt", index=False)


def zip_package(outdir: Path, zip_path: Path) -> None:
    if zip_path.exists():
        zip_path.unlink()
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(outdir.glob("*")):
            if path.is_file():
                zf.write(path, arcname=f"{outdir.name}/{path.name}")
        for rel in [
            "sql/91_csa_aki_deresus_mimic_h0_pressor_bridge.sql",
            "sql/92_csa_aki_deresus_mimic_h0_ipcw_preflight.sql",
            "scripts/csa_aki_deresus_mimic_h0_pressor_bridge.py",
            "scripts/csa_aki_deresus_mimic_h0_full_refit_chunk.py",
            "scripts/csa_aki_deresus_mimic_h0_merge_bootstrap_chunks.py",
            "scripts/run_csa_aki_deresus_mimic_h0_pressor_bridge.sh",
            "tests/test_csa_aki_deresus_mimic_h0_pressor_bridge.py",
        ]:
            path = ROOT / rel
            if path.exists():
                zf.write(path, arcname=rel)


def main() -> None:
    args = parse_args()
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

    run_ipcw(args, phase1b)
    gate_ok, gate = positivity_gate(args.out_dir)
    gate.to_csv(args.out_dir / "H0_15_positivity_gate.csv", index=False)
    if not gate_ok:
        pd.DataFrame(
            [
                {
                    "weight_version": PRIMARY_WEIGHT,
                    "h0_interpretation": "HARMONIZED_SIGNAL_NOT_SUPPORTED",
                    "reason": "Prespecified positivity gate failed before outcome analysis.",
                }
            ]
        ).to_csv(args.out_dir / "H0_12_primary_effect.csv", index=False)
        write_manifest(args.out_dir)
        raise SystemExit("H0 positivity gate failed; outcome analysis was not run.")

    fixed_rd = dynamic_aj_outputs(args, phase3a)
    _, full_summary, _ = h0_full_refit_bootstrap(args, phase1b, phase3a, phase3b)
    write_bridge_tables(args, fixed_rd, full_summary)
    write_readme(args)
    write_dependency_ledgers(args)
    write_manifest(args.out_dir)
    zip_package(args.out_dir, args.zip_path)
    print(f"Wrote {args.out_dir}")
    print(f"Wrote {args.zip_path}")


if __name__ == "__main__":
    main()

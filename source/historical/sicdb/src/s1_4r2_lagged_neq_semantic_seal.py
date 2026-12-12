#!/usr/bin/env python3
"""S1.4r2 lagged-NEq semantic seal.

This phase repairs one S1.4r1 IPCW covariate semantic mismatch:
lagged vasopressor support is rebuilt in both databases from the previous
prespecified hourly mark, not from row_start-epsilon.

No eligibility, strategy, outcome, or treatment-effect estimation is changed.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import s1_4r1_ipcw_model_repair as r1
from s0_feasibility import HOUR, ROOT, prior_hour_map_min
from s1_2_outcome_assignment_repair import build_inputs
from s1_exact_clone_censor import dose_at_case
from s1_3_canonical_assignment_contract import REVIEW_DIR


OUT = ROOT / "outputs" / "phaseS1_4r2_lagged_neq_semantic_seal"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_s1_4r2_lagged_neq_semantic_seal_20260927"


def log(msg: str) -> None:
    print(f"[S1.4r2-IPCW] {msg}", flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_csv(name: str, df: pd.DataFrame) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    df.to_csv(path, index=False)
    return path


def previous_mark_hour(assignment_hour: pd.Series | np.ndarray) -> np.ndarray:
    hour = pd.to_numeric(pd.Series(assignment_hour), errors="coerce").fillna(0).astype(int).to_numpy()
    return np.where(hour <= 0, 0, hour - 1)


def load_mimic_dynamic_covariates_previous_mark() -> pd.DataFrame:
    cov = r1.load_mimic_dynamic_covariates()
    dose = pd.read_csv(
        r1.MIMIC_H0_OUT / "02_hourly_covariate_panel.csv",
        usecols=[
            "clone_id",
            "hour_after_decision",
            "row_type",
            "neq_dose_at_interval_start_model",
            "decision_neq_dose_model",
        ],
    )
    dose = dose[dose["row_type"].eq("risk_interval")].copy()
    dose = dose.rename(
        columns={
            "hour_after_decision": "previous_mark_hour",
            "neq_dose_at_interval_start_model": "neq_at_previous_mark",
            "decision_neq_dose_model": "decision_neq_from_source",
        }
    )
    dose = dose.drop_duplicates(["clone_id", "previous_mark_hour"])

    cov["previous_mark_hour"] = previous_mark_hour(cov["assignment_hour"])
    cov = cov.merge(dose[["clone_id", "previous_mark_hour", "neq_at_previous_mark"]], on=["clone_id", "previous_mark_hour"], how="left")
    decision = pd.to_numeric(cov["decision_neq"], errors="coerce")
    prev = pd.to_numeric(cov["neq_at_previous_mark"], errors="coerce")
    ratio = prev / decision
    ratio = ratio.where(decision.gt(0))
    ratio = np.where(pd.to_numeric(cov["assignment_hour"], errors="coerce").fillna(0).astype(int).eq(0), 1.0, ratio)
    cov["lagged_neq_ratio"] = ratio
    cov["lagged_neq_source"] = "MIMIC NEq at previous prespecified hourly mark"
    cov["lagged_neq_source_definition"] = "previous_prespecified_hourly_mark"
    return cov


def sicdb_dynamic_covariates_previous_mark(panel: pd.DataFrame) -> pd.DataFrame:
    log("load SICdb source-locked MAP and pressor intervals for previous-mark lagged NEq")
    _, _, _, _, pressor, map_entries, _, _, _ = build_inputs()
    grouped = pressor.groupby("CaseID") if not pressor.empty else None
    dec = pd.read_csv(
        ROOT / "outputs" / "phaseS1_2_outcome_assignment_repair" / "S12_04_eligible_decision_rows.csv",
        usecols=["trial_id", "decision_hour_after_aki", "decision_total_neq", "prior_hour_map_min"],
    ).rename(columns={"decision_total_neq": "decision_neq", "prior_hour_map_min": "decision_prior_map_min"})
    sic = panel.loc[
        panel["database"].eq("SICdb"),
        ["database", "trial_id", "clone_id", "CaseID", "assignment_hour", "row_type", "row_type_order", "decision_time", "row_start"],
    ].copy()
    sic = sic.merge(dec, on="trial_id", how="left")
    rows = []
    for row in sic.itertuples(index=False):
        cid = int(row.CaseID)
        decision_neq = float(row.decision_neq) if pd.notna(row.decision_neq) else np.nan
        dtime = float(row.decision_time)
        ahour = int(row.assignment_hour)
        prev_hour = max(ahour - 1, 0)
        source_time = dtime + prev_hour * HOUR
        map_min = prior_hour_map_min(map_entries, cid, float(row.row_start))
        if pd.isna(map_min) and abs(float(row.row_start) - dtime) <= 1e-6:
            map_min = row.decision_prior_map_min
        if ahour == 0:
            lagged_dose = decision_neq
        else:
            case_intervals = grouped.get_group(cid) if grouped is not None and cid in grouped.groups else pd.DataFrame()
            lagged_dose = dose_at_case(case_intervals, source_time)
        ratio = lagged_dose / decision_neq if pd.notna(decision_neq) and decision_neq > 0 and pd.notna(lagged_dose) else np.nan
        rows.append(
            {
                "database": "SICdb",
                "trial_id": row.trial_id,
                "clone_id": row.clone_id,
                "assignment_hour": ahour,
                "row_type": row.row_type,
                "row_type_order": int(row.row_type_order),
                "decision_hour_after_aki": row.decision_hour_after_aki,
                "decision_neq": decision_neq,
                "decision_prior_map_min": row.decision_prior_map_min,
                "prior_map_min": map_min,
                "lagged_neq_ratio": ratio,
                "lagged_neq_source_time": source_time,
                "lagged_neq_source_definition": "previous_prespecified_hourly_mark",
                "prior_map_source": "[row_start-1h,row_start) arterial MAP minimum",
                "lagged_neq_source": "SICdb total NEq at previous prespecified hourly mark",
                "selected_fluid_ml_prev1h": np.nan,
                "inotrope_active": np.nan,
                "respiratory_support_active": np.nan,
            }
        )
    return pd.DataFrame(rows)


def build_dynamic_covariate_panel() -> pd.DataFrame:
    panel = r1.load_canonical_panel()
    mimic_panel = panel.loc[panel["database"].eq("MIMIC")].copy()
    mimic_cov = load_mimic_dynamic_covariates_previous_mark()
    mimic_panel = mimic_panel.merge(
        mimic_cov,
        on=["database", "clone_id", "assignment_hour", "row_type", "row_type_order"],
        how="left",
    )
    missing_mimic = mimic_panel["decision_neq"].isna()
    if missing_mimic.any():
        fallback = (
            mimic_cov.sort_values(["clone_id", "assignment_hour", "row_type_order"])
            .drop_duplicates("clone_id")[
                [
                    "clone_id",
                    "decision_hour_after_aki",
                    "decision_neq",
                    "decision_prior_map_min",
                    "prior_map_min",
                    "lagged_neq_ratio",
                ]
            ]
        )
        mimic_panel = mimic_panel.merge(fallback, on="clone_id", how="left", suffixes=("", "_h0"))
        for col in ["decision_hour_after_aki", "decision_neq", "decision_prior_map_min", "prior_map_min", "lagged_neq_ratio"]:
            mimic_panel[col] = mimic_panel[col].fillna(mimic_panel[f"{col}_h0"])
            mimic_panel = mimic_panel.drop(columns=[f"{col}_h0"])
    mimic_panel["lagged_neq_source_time"] = mimic_panel["decision_time"] + previous_mark_hour(mimic_panel["assignment_hour"]) * HOUR
    mimic_panel["lagged_neq_source_definition"] = "previous_prespecified_hourly_mark"

    sicdb_panel = panel.loc[panel["database"].eq("SICdb")].copy()
    sicdb_cov = sicdb_dynamic_covariates_previous_mark(panel)
    sicdb_panel = sicdb_panel.merge(
        sicdb_cov,
        on=["database", "trial_id", "clone_id", "assignment_hour", "row_type", "row_type_order"],
        how="left",
    )

    hourly = pd.concat([mimic_panel, sicdb_panel], ignore_index=True, sort=False)
    hourly["uncensored"] = (1 - hourly["artificial_censor_next"].astype(int)).astype(int)
    hourly["risk_set_included"] = (
        hourly["at_risk"].eq(1)
        & hourly["terminal_event"].eq(0)
        & hourly["common_safety"].eq(0)
    ).astype(int)
    for col in ["decision_hour_after_aki", "decision_neq", "prior_map_min", "decision_prior_map_min", "lagged_neq_ratio"]:
        hourly[col] = pd.to_numeric(hourly[col], errors="coerce")
    return hourly


def lagged_neq_semantic_audit(hourly: pd.DataFrame) -> pd.DataFrame:
    rows = []
    risk = hourly[hourly["risk_set_included"].eq(1)].copy()
    expected_source = np.where(
        risk["assignment_hour"].eq(0),
        risk["decision_time"],
        risk["decision_time"] + (risk["assignment_hour"] - 1) * HOUR,
    )
    risk["source_time_is_previous_mark"] = np.isclose(risk["lagged_neq_source_time"], expected_source, rtol=0, atol=1e-6)
    risk["source_time_is_row_start_epsilon"] = np.isclose(risk["lagged_neq_source_time"], risk["row_start"] - 1e-3, rtol=0, atol=1e-6)
    for (database, strategy), df in risk.groupby(["database", "strategy"]):
        h1 = df[df["assignment_hour"].eq(1)]
        same_hour = []
        for _, g in df[df["assignment_hour"].isin([3, 4, 5, 6])].groupby(["clone_id", "assignment_hour"]):
            if g["model_state"].nunique() > 1:
                same_hour.append(int(g["lagged_neq_ratio_filled"].round(10).nunique() == 1))
        rows.append(
            {
                "database": database,
                "strategy": strategy,
                "risk_rows": int(len(df)),
                "h1_rows": int(len(h1)),
                "h1_ratio_all_one": int(np.allclose(h1["lagged_neq_ratio_filled"], 1.0, atol=1e-8)) if len(h1) else 1,
                "source_time_previous_mark_all_rows": int(df["source_time_is_previous_mark"].all()),
                "boundary_risk_same_hour_groups": int(len(same_hour)),
                "boundary_risk_same_hour_lag_all_equal": int(all(same_hour)) if same_hour else 1,
                "row_start_epsilon_used_rows": int(df["source_time_is_row_start_epsilon"].sum()),
                "missing_lagged_neq_ratio_rows": int(df["lagged_neq_ratio"].isna().sum()),
                "source_definition": "h0=1; assignment hour k>=1 uses NEq at T0+(k-1)h divided by T0 NEq",
            }
        )
    return pd.DataFrame(rows)


def within_strategy_censor_balance(risk: pd.DataFrame) -> pd.DataFrame:
    rows = []
    covs = ["decision_neq", "prior_map_min", "lagged_neq_ratio"]
    for (database, strategy, state), df in risk.groupby(["database", "strategy", "model_state"]):
        survivors = df[df["uncensored"].eq(1)]
        if survivors.empty:
            continue
        for cov in covs:
            x = df[f"{cov}_filled"]
            y = survivors[f"{cov}_filled"]
            wx = pd.Series(1.0, index=df.index)
            wy = survivors["cumulative_stabilized_ipcw"]
            weighted = r1.smd(x, y, wx, wy)
            rows.append(
                {
                    "balance_type": "within_strategy_uncensored_vs_full_risk",
                    "database": database,
                    "strategy": strategy,
                    "model_state": state,
                    "covariate": cov,
                    "risk_rows": int(len(df)),
                    "uncensored_rows": int(len(survivors)),
                    "risk_mean": float(x.mean()),
                    "uncensored_mean_unweighted": float(y.mean()),
                    "uncensored_mean_weighted": r1.weighted_mean(y, wy),
                    "smd_unweighted": r1.smd(x, y),
                    "smd_weighted": weighted,
                    "abs_smd_weighted": abs(weighted),
                }
            )
    return pd.DataFrame(rows)


def positivity_gate(risk: pd.DataFrame, final: pd.DataFrame, terms: pd.DataFrame, diag: pd.DataFrame, balance: pd.DataFrame, calibration: pd.DataFrame, map_audit: pd.DataFrame, lag_audit: pd.DataFrame, within_balance: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for database in sorted(final["database"].unique()):
        dfr = risk[risk["database"].eq(database)]
        dff = final[final["database"].eq(database)]
        retained_ids = set(dff.loc[dff["retained_uncensored_clone"].eq(1), "clone_id"])
        dfr_retained = dfr[dfr["clone_id"].isin(retained_ids)]
        dft = terms[terms["database"].eq(database)]
        dfd = diag[
            (diag["database"].eq(database))
            & (diag["weight_version"].eq("truncated_1_99"))
            & (diag["diagnostic_population"].eq("retained_uncensored_clones"))
        ]
        dfb = balance[balance["database"].eq(database)]
        dfc = calibration[calibration["database"].eq(database)]
        dfl = lag_audit[lag_audit["database"].eq(database)]
        dfw = within_balance[within_balance["database"].eq(database)]
        min_den = float(dfr_retained["p_uncensored_denominator"].min()) if len(dfr_retained) else np.nan
        low_prob = int((dfr_retained["p_uncensored_denominator"] < 0.01).sum())
        low_prob_all_010 = int((dfr["p_uncensored_denominator"] < 0.10).sum())
        max_w = float(dfd["max"].max()) if len(dfd) else np.nan
        min_ess = float(dfd["ess"].min()) if len(dfd) else np.nan
        max_smd = float(dfb["abs_smd_weighted_1_99"].max()) if len(dfb) else np.nan
        max_cal = float(dfc["abs_calibration_error"].max()) if len(dfc) else np.nan
        max_within = float(dfw["abs_smd_weighted"].max()) if len(dfw) else np.nan
        converged = int((dft["denominator_converged"].eq(1) & dft["numerator_converged"].eq(1)).all())
        map_ok = int(map_audit.loc[map_audit["database"].eq(database), "all_rows_constant_from_decision_map"].iloc[0] == 0)
        lag_ok = int(
            dfl["h1_ratio_all_one"].eq(1).all()
            and dfl["source_time_previous_mark_all_rows"].eq(1).all()
            and dfl["boundary_risk_same_hour_lag_all_equal"].eq(1).all()
            and dfl["row_start_epsilon_used_rows"].eq(0).all()
        )
        if (not converged) or low_prob > 0 or min_den < 0.01 or not lag_ok:
            decision = "S1_4R2_IPCW_PREFLIGHT_BLOCKED"
        elif max_cal >= 0.15 or max_smd >= 0.25 or max_w > 20 or min_ess < 20 or not map_ok or low_prob_all_010 > 0:
            decision = "S1_4R2_IPCW_PREFLIGHT_AMBER_REVIEW"
        else:
            decision = "S1_4R2_IPCW_PREFLIGHT_PASS"
        rows.append(
            {
                "database": database,
                "decision": decision,
                "effect_estimation_unlocked": "NO",
                "risk_rows": int(len(dfr)),
                "clones": int(len(dff)),
                "retained_uncensored_clones": int(dff["retained_uncensored_clone"].sum()),
                "subjects": int(dff["subject_id"].nunique()),
                "min_denominator_probability": min_den,
                "n_denominator_probability_lt_0_01": low_prob,
                "n_denominator_probability_lt_0_10_all_risk_rows": low_prob_all_010,
                "max_truncated_1_99_weight_retained": max_w,
                "min_retained_strategy_ess_truncated_1_99": min_ess,
                "max_abs_weighted_smd_1_99_retained": max_smd,
                "max_abs_exact_state_calibration_error": max_cal,
                "max_abs_within_strategy_censor_balance_smd": max_within,
                "models_converged": converged,
                "dynamic_map_semantics_pass": map_ok,
                "lagged_neq_semantics_pass": lag_ok,
                "reason": "diagnostic preflight only; effect estimation remains locked pending review",
            }
        )
    overall = "S1_4R2_IPCW_PREFLIGHT_PASS" if all(r["decision"] == "S1_4R2_IPCW_PREFLIGHT_PASS" for r in rows) else (
        "S1_4R2_IPCW_PREFLIGHT_BLOCKED" if any(r["decision"] == "S1_4R2_IPCW_PREFLIGHT_BLOCKED" for r in rows) else "S1_4R2_IPCW_PREFLIGHT_AMBER_REVIEW"
    )
    rows.append(
        {
            "database": "overall",
            "decision": overall,
            "effect_estimation_unlocked": "NO",
            "risk_rows": int(len(risk)),
            "clones": int(len(final)),
            "retained_uncensored_clones": int(final["retained_uncensored_clone"].sum()),
            "subjects": int(final[["database", "subject_id"]].drop_duplicates().shape[0]),
            "min_denominator_probability": float(risk[risk["clone_id"].isin(set(final.loc[final["retained_uncensored_clone"].eq(1), "clone_id"]))]["p_uncensored_denominator"].min()),
            "n_denominator_probability_lt_0_01": int((risk[risk["clone_id"].isin(set(final.loc[final["retained_uncensored_clone"].eq(1), "clone_id"]))]["p_uncensored_denominator"] < 0.01).sum()),
            "n_denominator_probability_lt_0_10_all_risk_rows": int((risk["p_uncensored_denominator"] < 0.10).sum()),
            "max_truncated_1_99_weight_retained": float(diag.loc[(diag["diagnostic_population"].eq("retained_uncensored_clones")) & (diag["weight_version"].eq("truncated_1_99")), "max"].max()),
            "min_retained_strategy_ess_truncated_1_99": float(diag.loc[(diag["diagnostic_population"].eq("retained_uncensored_clones")) & (diag["weight_version"].eq("truncated_1_99")), "ess"].min()),
            "max_abs_weighted_smd_1_99_retained": float(balance["abs_smd_weighted_1_99"].max()),
            "max_abs_exact_state_calibration_error": float(calibration["abs_calibration_error"].max()),
            "max_abs_within_strategy_censor_balance_smd": float(within_balance["abs_smd_weighted"].max()),
            "models_converged": int((terms["denominator_converged"].eq(1) & terms["numerator_converged"].eq(1)).all()),
            "dynamic_map_semantics_pass": int(map_audit["all_rows_constant_from_decision_map"].eq(0).all()),
            "lagged_neq_semantics_pass": int(
                lag_audit["h1_ratio_all_one"].eq(1).all()
                and lag_audit["source_time_previous_mark_all_rows"].eq(1).all()
                and lag_audit["boundary_risk_same_hour_lag_all_equal"].eq(1).all()
                and lag_audit["row_start_epsilon_used_rows"].eq(0).all()
            ),
            "reason": "review diagnostics before outcome analysis",
        }
    )
    return pd.DataFrame(rows)


def no_effect_audit() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"check": "rd_rr_pvalue_cif_or_bootstrap_run", "pass": 1, "detail": "No treatment-effect estimate, CIF, RD, RR, p value, or bootstrap is computed in S1.4r2."},
            {"check": "outcome_model_run", "pass": 1, "detail": "No outcome regression, Cox model, Aalen-Johansen effect curve, or survival contrast is run."},
            {"check": "ipcw_preflight_only", "pass": 1, "detail": "Only assignment/censor-model probability and weight diagnostics are generated."},
        ]
    )


def source_lock_ledger() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"component": "S1.4r1 dependency", "source": str(ROOT / "outputs" / "csa_aki_deresus_s1_4r1_ipcw_model_repair_20260927.zip"), "status": "superseded_by_s1_4r2_lagged_neq_repair", "sha256": sha256_file(ROOT / "outputs" / "csa_aki_deresus_s1_4r1_ipcw_model_repair_20260927.zip")},
            {"component": "S1.3r1 canonical assignment dependency", "source": str(r1.S13R1_ZIP), "status": "sealed_dependency", "sha256": sha256_file(r1.S13R1_ZIP)},
            {"component": "S1.4 Step0r1 eligibility dependency", "source": str(r1.STEP0R1_ZIP), "status": "sealed_dependency", "sha256": sha256_file(r1.STEP0R1_ZIP)},
            {"component": "MIMIC H0 harmonized bridge dependency", "source": str(r1.MIMIC_H0_ZIP), "status": "sealed_dependency", "sha256": sha256_file(r1.MIMIC_H0_ZIP)},
            {"component": "lagged NEq ratio", "source": "MIMIC and SICdb source-locked pressor trajectory at previous prespecified hourly mark", "status": "repaired_s1_4r2", "definition": "h0=1; assignment hour k>=1 uses NEq at T0+(k-1)h divided by T0 NEq"},
            {"component": "effect estimation", "source": "not run", "status": "locked_out", "definition": "No RD/RR/CIF/p value/bootstrap in this phase"},
        ]
    )


def version_passport() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"key": "phase", "value": "S1.4r2 lagged-NEq semantic seal"},
            {"key": "created_at_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "python", "value": f"{__import__('sys').version_info.major}.{__import__('sys').version_info.minor}.{__import__('sys').version_info.micro}"},
            {"key": "pandas", "value": pd.__version__},
            {"key": "numpy", "value": np.__version__},
            {"key": "sklearn_logistic_l2_C", "value": str(r1.RIDGE_C)},
            {"key": "effect_estimation", "value": "not_run"},
            {"key": "bootstrap", "value": "not_run"},
            {"key": "truncation_scope", "value": "database_strategy_specific"},
        ]
    )


def make_manifest() -> pd.DataFrame:
    rows = []
    for path in sorted(OUT.iterdir()):
        if path.is_file() and path.name != "sha256_manifest.txt":
            rows.append({"file": path.name, "size": path.stat().st_size, "sha256": sha256_file(path)})
    return pd.DataFrame(rows)


def readme_text(gate: pd.DataFrame) -> str:
    overall = gate.loc[gate["database"].eq("overall")].iloc[0]
    lines = [
        "# S1.4r2 Lagged-NEq Semantic Seal",
        "",
        f"Decision: **{overall['decision']}**",
        "",
        "This package repairs only the lagged NE-equivalent semantic mismatch identified in S1.4r1.",
        "",
        "Repairs:",
        "- MIMIC and SICdb lagged NEq are rebuilt as the NEq dose at the previous prespecified hourly mark divided by T0 NEq.",
        "- h1 rows in both databases use baseline support, so lagged_neq_ratio = 1.",
        "- Boundary rows and ordinary risk rows at the same assignment hour share the same lagged NEq.",
        "- The old row_start-epsilon lag definition is removed.",
        "- A within-strategy censoring-balance diagnostic replaces post-treatment A-vs-B lagged-NEq balance.",
        "",
        "No treatment-effect estimate is calculated.",
        "",
        "## Gate Summary",
    ]
    for _, row in gate.iterrows():
        lines.append(
            f"- {row['database']}: {row['decision']}; min retained denominator p={row['min_denominator_probability']:.4f}; "
            f"all-risk p<0.10 rows={int(row['n_denominator_probability_lt_0_10_all_risk_rows'])}; "
            f"retained ESS min={row['min_retained_strategy_ess_truncated_1_99']:.1f}; "
            f"max retained SMD={row['max_abs_weighted_smd_1_99_retained']:.3f}; "
            f"max state calibration error={row['max_abs_exact_state_calibration_error']:.3f}"
        )
    return "\n".join(lines) + "\n"


def package_outputs() -> Path:
    package_path = ROOT / "outputs" / f"{PACKAGE_NAME}.zip"
    if package_path.exists():
        package_path.unlink()
    include = [
        OUT,
        ROOT / "src" / "s1_4r2_lagged_neq_semantic_seal.py",
        ROOT / "src" / "run_s1_4r2_lagged_neq_semantic_seal.sh",
        ROOT / "src" / "s1_4r1_ipcw_model_repair.py",
        ROOT / "src" / "s1_4_reduced_common_ipcw_preflight.py",
        ROOT / "src" / "s1_3_canonical_assignment_contract.py",
        ROOT / "src" / "s1_2_outcome_assignment_repair.py",
        ROOT / "src" / "s1_exact_clone_censor.py",
        ROOT / "src" / "s0_2_harmonized_pressor_gate.py",
        ROOT / "src" / "s0_feasibility.py",
        ROOT / "tests" / "test_s1_4r2_lagged_neq_semantic_seal.py",
    ]
    with zipfile.ZipFile(package_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for item in include:
            if item.is_dir():
                for path in sorted(item.rglob("*")):
                    if path.is_file():
                        zf.write(path, path.relative_to(ROOT))
            elif item.exists():
                zf.write(item, item.relative_to(ROOT))
    REVIEW_DIR.mkdir(parents=True, exist_ok=True)
    shutil.copy2(package_path, REVIEW_DIR / package_path.name)
    return package_path


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log("build dynamic covariate panel with previous-mark lagged NEq")
    hourly = build_dynamic_covariate_panel()
    hourly, missing, scaling = r1.fill_and_scale(hourly)
    hourly, state_terms = r1.add_state_dummies(hourly)
    log("fit exact-state reduced-common censor models")
    risk, terms = r1.add_ipcw_predictions(hourly, state_terms)
    final = r1.final_weights(hourly, risk)
    map_audit = r1.dynamic_map_audit(hourly)
    lag_audit = lagged_neq_semantic_audit(hourly)
    calibration = r1.exact_state_calibration(risk)
    prob = r1.probability_tails(risk)
    retained_prob = r1.retained_path_probability_tails(risk, final)
    diag = r1.weight_diagnostics(final)
    hour_state_ess = r1.ess_by_state(risk)
    balance = r1.balance_retained(final)
    within_balance = within_strategy_censor_balance(risk)
    influence = r1.influential_subjects(final)
    gate = positivity_gate(risk, final, terms, diag, balance, calibration, map_audit, lag_audit, within_balance)

    write_csv("S14r2_01_dynamic_covariate_panel.csv", hourly)
    write_csv("S14r2_02_censor_model_risk_set.csv", risk)
    write_csv("S14r2_03_dynamic_map_equivalence_audit.csv", map_audit)
    write_csv("S14r2_04_lagged_neq_semantic_audit.csv", lag_audit)
    write_csv("S14r2_05_censor_model_term_audit.csv", terms)
    write_csv("S14r2_06_exact_state_calibration.csv", calibration)
    write_csv("S14r2_07_denominator_probability_tails.csv", prob)
    write_csv("S14r2_07b_retained_path_denominator_probability_tails.csv", retained_prob)
    write_csv("S14r2_08_ipcw_weight_diagnostics.csv", diag)
    write_csv("S14r2_09_ess_by_strategy_hour_state.csv", hour_state_ess)
    write_csv("S14r2_10_weighted_balance_retained.csv", balance)
    write_csv("S14r2_11_within_strategy_censor_balance.csv", within_balance)
    write_csv("S14r2_12_influential_subjects_retained.csv", influence)
    write_csv("S14r2_13_final_applied_weight_by_clone.csv", final)
    write_csv("S14r2_14_positivity_gate.csv", gate)
    write_csv("S14r2_15_no_effect_estimation_audit.csv", no_effect_audit())
    write_csv("S14r2_16_missingness_audit.csv", missing)
    write_csv("S14r2_17_model_scaling_audit.csv", scaling)
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport())
    (OUT / "README.md").write_text(readme_text(gate), encoding="utf-8")
    write_csv("sha256_manifest.txt", make_manifest())

    log_path = LOG_DIR / f"s1_4r2_lagged_neq_semantic_seal_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"
    log_path.write_text(
        json.dumps(
            {
                "phase": "S1.4r2 lagged-NEq semantic seal",
                "created_at_utc": datetime.now(timezone.utc).isoformat(),
                "decision": gate.loc[gate["database"].eq("overall"), "decision"].iloc[0],
                "no_effect_estimation": True,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    package_path = package_outputs()
    log(f"wrote {package_path}")
    log(f"copied review package to {REVIEW_DIR / package_path.name}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""S1.4r3 final IPCW seal.

This phase keeps the S1.3 causal specification and S1.4r2 covariate
semantics fixed. It only repairs the final censor-model and diagnostic layer:

1. Add prespecified lagged-NEq piecewise terms with clinical knots 0.75/1.00.
2. Allow Strategy A staged-boundary state-specific lagged-NEq effects.
3. Correct within-strategy censor-balance to compare pre-row weighted risk sets
   with post-row weighted uncensored survivors.
4. Report empirical lagged-NEq positivity strata.

No treatment-effect estimate, CIF, RD/RR, Cox model, p value, or bootstrap is
computed in this phase.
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
import s1_4r2_lagged_neq_semantic_seal as r2
from s0_feasibility import ROOT
from s1_3_canonical_assignment_contract import REVIEW_DIR


OUT = ROOT / "outputs" / "phaseS1_4r3_final_ipcw_seal"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_s1_4r3_final_ipcw_seal_20260927"

LAGGED_NEQ_BASIS_TERMS = [
    "lagged_neq_piece_linear_z",
    "lagged_neq_hinge_0_75_z",
    "lagged_neq_hinge_1_00_z",
]
A_STATE_INTERACTION_TERMS = [
    f"{state}_x_{basis}"
    for state in ["state_staged_h3h4", "state_staged_h5", "state_grace_h6"]
    for basis in LAGGED_NEQ_BASIS_TERMS
]
SMD_ZERO_VARIANCE_TOL = 1e-8


def log(msg: str) -> None:
    print(f"[S1.4r3-IPCW] {msg}", flush=True)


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


def add_lagged_neq_piecewise_terms(hourly: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Create fixed clinical-knot lagged-NEq basis terms.

    Knots are not learned from the data. They match the prespecified treatment
    thresholds: 0.75 for maintenance/de-intensification and 1.00 for no
    reduction/increase.
    """

    hourly = hourly.copy()
    lag = pd.to_numeric(hourly["lagged_neq_ratio_filled"], errors="coerce").fillna(1.0)
    hourly["lagged_neq_piece_linear_raw"] = lag
    hourly["lagged_neq_hinge_0_75_raw"] = np.maximum(lag - 0.75, 0.0)
    hourly["lagged_neq_hinge_1_00_raw"] = np.maximum(lag - 1.00, 0.0)
    hourly["state_staged_h3h4"] = hourly["model_state"].isin(["staged_h3_boundary", "staged_h4_boundary"]).astype(int)
    hourly["state_staged_h5"] = hourly["model_state"].eq("staged_h5_boundary").astype(int)
    hourly["state_grace_h6"] = hourly["model_state"].eq("grace_end_boundary").astype(int)

    scaling_rows = []
    basis_raw = [
        ("lagged_neq_piece_linear_raw", "lagged_neq_piece_linear_z"),
        ("lagged_neq_hinge_0_75_raw", "lagged_neq_hinge_0_75_z"),
        ("lagged_neq_hinge_1_00_raw", "lagged_neq_hinge_1_00_z"),
    ]
    for (database, strategy), idx in hourly.groupby(["database", "strategy"]).groups.items():
        model_idx = hourly.index.isin(idx)
        risk_idx = model_idx & hourly["risk_set_included"].eq(1)
        for raw_col, z_col in basis_raw:
            raw = pd.to_numeric(hourly.loc[model_idx, raw_col], errors="coerce").fillna(0.0)
            risk_raw = pd.to_numeric(hourly.loc[risk_idx, raw_col], errors="coerce").fillna(0.0)
            center = float(risk_raw.mean()) if len(risk_raw) else float(raw.mean())
            scale = float(risk_raw.std(ddof=0)) if len(risk_raw) else float(raw.std(ddof=0))
            if not np.isfinite(scale) or scale < SMD_ZERO_VARIANCE_TOL:
                scale = 1.0
            hourly.loc[model_idx, z_col] = (raw - center) / scale
            scaling_rows.append(
                {
                    "database": database,
                    "strategy": strategy,
                    "variable": z_col,
                    "raw_variable": raw_col,
                    "clinical_knot_basis": "linear" if "linear" in z_col else ("hinge_0_75" if "0_75" in z_col else "hinge_1_00"),
                    "center": center,
                    "scale": scale,
                    "risk_rows": int(risk_idx.sum()),
                    "source": "lagged_neq_ratio at previous prespecified hourly mark",
                }
            )

    for state in ["state_staged_h3h4", "state_staged_h5", "state_grace_h6"]:
        for basis in LAGGED_NEQ_BASIS_TERMS:
            hourly[f"{state}_x_{basis}"] = hourly[state].astype(float) * hourly[basis].astype(float)
    return hourly, pd.DataFrame(scaling_rows)


def add_ipcw_predictions(hourly: pd.DataFrame, state_terms: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    risk = hourly.loc[hourly["risk_set_included"].eq(1)].copy()
    numerator_base = state_terms + ["decision_hour_after_aki_z"]
    denominator_common = numerator_base + [
        "decision_neq_z",
        "prior_map_min_z",
        "prior_map_min_missing",
        "lagged_neq_ratio_missing",
    ] + LAGGED_NEQ_BASIS_TERMS
    pred_frames = []
    fit_rows = []
    for (database, strategy), df in risk.groupby(["database", "strategy"], sort=True):
        y = df["uncensored"].astype(int)
        den_base = denominator_common.copy()
        if strategy == "A_deintensification":
            den_base += A_STATE_INTERACTION_TERMS
        num_terms, num_omit = r1.active_model_terms(df, numerator_base)
        den_terms, den_omit = r1.active_model_terms(df, den_base)
        p_num, num_method, num_conv, num_warn = r1.fit_logistic_stable(y, df[num_terms].astype(float))
        p_den, den_method, den_conv, den_warn = r1.fit_logistic_stable(y, df[den_terms].astype(float))
        tmp = df.copy()
        tmp["p_uncensored_numerator"] = p_num
        tmp["p_uncensored_denominator"] = p_den
        tmp["unstabilized_factor"] = 1.0 / tmp["p_uncensored_denominator"]
        tmp["stabilized_factor"] = tmp["p_uncensored_numerator"] / tmp["p_uncensored_denominator"]
        pred_frames.append(tmp)
        fit_rows.append(
            {
                "database": database,
                "strategy": strategy,
                "numerator_method": num_method,
                "denominator_method": den_method,
                "numerator_converged": num_conv,
                "denominator_converged": den_conv,
                "numerator_warning": num_warn,
                "denominator_warning": den_warn,
                "numerator_terms": " + ".join(num_terms),
                "denominator_terms": " + ".join(den_terms),
                "numerator_terms_omitted_a_priori": "; ".join(num_omit),
                "denominator_terms_omitted_a_priori": "; ".join(den_omit),
                "lagged_neq_basis": "linear + fixed hinges at 0.75 and 1.00",
                "strategy_a_state_specific_lagged_neq_terms": " + ".join(A_STATE_INTERACTION_TERMS)
                if strategy == "A_deintensification"
                else "",
            }
        )
    risk = pd.concat(pred_frames, ignore_index=True)
    risk = risk.sort_values(["database", "clone_id", "row_start", "row_type_order"]).copy()
    risk["cumulative_stabilized_ipcw"] = risk.groupby(["database", "clone_id"])["stabilized_factor"].cumprod()
    risk["cumulative_unstabilized_ipcw"] = risk.groupby(["database", "clone_id"])["unstabilized_factor"].cumprod()
    risk["previous_cumulative_stabilized_ipcw"] = (
        risk.groupby(["database", "clone_id"])["cumulative_stabilized_ipcw"].shift(1).fillna(1.0)
    )
    risk["previous_cumulative_unstabilized_ipcw"] = (
        risk.groupby(["database", "clone_id"])["cumulative_unstabilized_ipcw"].shift(1).fillna(1.0)
    )
    return risk, pd.DataFrame(fit_rows)


def weighted_var(x: pd.Series, w: pd.Series) -> float:
    m = r1.weighted_mean(x, w)
    x = pd.to_numeric(x, errors="coerce")
    w = pd.to_numeric(w, errors="coerce")
    mask = x.notna() & w.notna()
    if not mask.any() or float(w[mask].sum()) == 0:
        return np.nan
    return float((((x[mask] - m) ** 2) * w[mask]).sum() / w[mask].sum())


def smd_with_tolerance(
    a: pd.Series,
    b: pd.Series,
    wa: pd.Series,
    wb: pd.Series,
    tol: float = SMD_ZERO_VARIANCE_TOL,
) -> dict[str, float | int]:
    ma = r1.weighted_mean(a, wa)
    mb = r1.weighted_mean(b, wb)
    va = weighted_var(a, wa)
    vb = weighted_var(b, wb)
    denom = float(np.sqrt((va + vb) / 2)) if np.isfinite(va) and np.isfinite(vb) else np.nan
    if not np.isfinite(denom) or denom < tol:
        close = bool(np.isclose(ma, mb, atol=tol, rtol=0, equal_nan=True))
        return {
            "risk_mean_weighted": ma,
            "uncensored_mean_weighted": mb,
            "pooled_sd": denom,
            "smd_weighted": 0.0 if close else np.nan,
            "abs_smd_weighted": 0.0 if close else np.nan,
            "near_zero_variance_handled": 1,
            "smd_not_estimable": int(not close),
        }
    smd = float((ma - mb) / denom)
    return {
        "risk_mean_weighted": ma,
        "uncensored_mean_weighted": mb,
        "pooled_sd": denom,
        "smd_weighted": smd,
        "abs_smd_weighted": abs(smd),
        "near_zero_variance_handled": 0,
        "smd_not_estimable": 0,
    }


def within_strategy_censor_balance(risk: pd.DataFrame) -> pd.DataFrame:
    rows = []
    covs = ["decision_neq", "prior_map_min", "lagged_neq_ratio"]
    for (database, strategy, state), df in risk.groupby(["database", "strategy", "model_state"]):
        survivors = df[df["uncensored"].eq(1)]
        if survivors.empty:
            continue
        for cov in covs:
            out = smd_with_tolerance(
                df[f"{cov}_filled"],
                survivors[f"{cov}_filled"],
                df["previous_cumulative_stabilized_ipcw"],
                survivors["cumulative_stabilized_ipcw"],
            )
            rows.append(
                {
                    "balance_type": "within_strategy_uncensored_vs_full_risk",
                    "database": database,
                    "strategy": strategy,
                    "model_state": state,
                    "covariate": cov,
                    "risk_rows": int(len(df)),
                    "uncensored_rows": int(len(survivors)),
                    "risk_weight_layer": "previous_cumulative_stabilized_ipcw",
                    "survivor_weight_layer": "current_cumulative_stabilized_ipcw",
                    "risk_mean_unweighted": float(df[f"{cov}_filled"].mean()),
                    "uncensored_mean_unweighted": float(survivors[f"{cov}_filled"].mean()),
                    "smd_unweighted": r1.smd(df[f"{cov}_filled"], survivors[f"{cov}_filled"]),
                    **out,
                }
            )
    return pd.DataFrame(rows)


def lagged_neq_stratum(values: pd.Series) -> pd.Series:
    vals = pd.to_numeric(values, errors="coerce")
    return pd.Series(
        np.select(
            [vals.le(0.75), vals.gt(0.75) & vals.le(1.00), vals.gt(1.00)],
            ["<=0.75", "0.75-1.00", ">1.00"],
            default="missing",
        ),
        index=values.index,
    )


def empirical_lagged_neq_positivity(risk: pd.DataFrame, within_balance: pd.DataFrame) -> pd.DataFrame:
    df = risk.copy()
    df["lagged_neq_stratum"] = lagged_neq_stratum(df["lagged_neq_ratio_filled"])
    balance = within_balance[
        within_balance["covariate"].eq("lagged_neq_ratio")
    ][["database", "strategy", "model_state", "abs_smd_weighted", "smd_not_estimable"]]
    rows = []
    for (database, strategy, state, stratum), g in df.groupby(
        ["database", "strategy", "model_state", "lagged_neq_stratum"], dropna=False
    ):
        adherers = int(g["uncensored"].sum())
        risk_rows = int(len(g))
        rows.append(
            {
                "database": database,
                "strategy": strategy,
                "model_state": state,
                "lagged_neq_stratum": stratum,
                "risk_rows": risk_rows,
                "adherers": adherers,
                "censor_events": int(g["artificial_censor_next"].sum()),
                "unique_patients": int(g["subject_id"].nunique()),
                "unique_clones": int(g["clone_id"].nunique()),
                "observed_adherence_probability": float(adherers / risk_rows) if risk_rows else np.nan,
                "mean_fitted_denominator_probability": float(g["p_uncensored_denominator"].mean()),
                "min_fitted_denominator_probability": float(g["p_uncensored_denominator"].min()),
                "max_fitted_denominator_probability": float(g["p_uncensored_denominator"].max()),
                "mean_lagged_neq_ratio": float(g["lagged_neq_ratio_filled"].mean()),
            }
        )
    out = pd.DataFrame(rows)
    out = out.merge(balance, on=["database", "strategy", "model_state"], how="left")
    return out


def positivity_gate(
    risk: pd.DataFrame,
    final: pd.DataFrame,
    terms: pd.DataFrame,
    diag: pd.DataFrame,
    balance: pd.DataFrame,
    calibration: pd.DataFrame,
    map_audit: pd.DataFrame,
    lag_audit: pd.DataFrame,
    within_balance: pd.DataFrame,
    empirical: pd.DataFrame,
) -> pd.DataFrame:
    rows = []
    weak_groups = empirical[(empirical["risk_rows"].ge(10)) & (empirical["observed_adherence_probability"].lt(0.10))]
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
        weak_db = weak_groups[weak_groups["database"].eq(database)]
        min_den = float(dfr_retained["p_uncensored_denominator"].min()) if len(dfr_retained) else np.nan
        low_prob_retained = int((dfr_retained["p_uncensored_denominator"] < 0.01).sum())
        low_prob_all_010 = int((dfr["p_uncensored_denominator"] < 0.10).sum())
        max_w = float(dfd["max"].max()) if len(dfd) else np.nan
        min_ess = float(dfd["ess"].min()) if len(dfd) else np.nan
        max_smd = float(dfb["abs_smd_weighted_1_99"].max()) if len(dfb) else np.nan
        max_cal = float(dfc["abs_calibration_error"].max()) if len(dfc) else np.nan
        max_within = float(dfw.loc[dfw["smd_not_estimable"].eq(0), "abs_smd_weighted"].max()) if len(dfw) else np.nan
        converged = int((dft["denominator_converged"].eq(1) & dft["numerator_converged"].eq(1)).all())
        map_ok = int(map_audit.loc[map_audit["database"].eq(database), "all_rows_constant_from_decision_map"].iloc[0] == 0)
        lag_ok = int(
            dfl["h1_ratio_all_one"].eq(1).all()
            and dfl["source_time_previous_mark_all_rows"].eq(1).all()
            and dfl["boundary_risk_same_hour_lag_all_equal"].eq(1).all()
            and dfl["row_start_epsilon_used_rows"].eq(0).all()
        )
        if (not converged) or low_prob_retained > 0 or min_den < 0.01 or not lag_ok or not map_ok or max_w > 20 or min_ess < 20:
            decision = "S1_4R3_IPCW_FINAL_SEAL_BLOCKED"
        elif max_cal >= 0.15 or max_smd > 0.25 or max_within > 0.25 or low_prob_all_010 > 0 or len(weak_db) > 0:
            decision = "S1_4R3_IPCW_FINAL_SEAL_AMBER_WEAK_POSITIVITY"
        else:
            decision = "S1_4R3_IPCW_FINAL_SEAL_PASS"
        rows.append(
            {
                "database": database,
                "decision": decision,
                "effect_estimation_unlocked": "NO",
                "risk_rows": int(len(dfr)),
                "clones": int(len(dff)),
                "retained_uncensored_clones": int(dff["retained_uncensored_clone"].sum()),
                "subjects": int(dff["subject_id"].nunique()),
                "min_retained_denominator_probability": min_den,
                "n_retained_denominator_probability_lt_0_01": low_prob_retained,
                "n_denominator_probability_lt_0_10_all_risk_rows": low_prob_all_010,
                "max_truncated_1_99_weight_retained": max_w,
                "min_retained_strategy_ess_truncated_1_99": min_ess,
                "max_abs_weighted_smd_1_99_retained": max_smd,
                "max_abs_exact_state_calibration_error": max_cal,
                "max_abs_within_strategy_censor_balance_smd": max_within,
                "empirical_weak_positivity_groups_risk_ge_10_adherence_lt_0_10": int(len(weak_db)),
                "models_converged": converged,
                "dynamic_map_semantics_pass": map_ok,
                "lagged_neq_semantics_pass": lag_ok,
                "reason": "effect estimation remains locked; final review decides whether S2 may proceed with this frozen IPCW model",
            }
        )
    if any(r["decision"] == "S1_4R3_IPCW_FINAL_SEAL_BLOCKED" for r in rows):
        overall = "S1_4R3_IPCW_FINAL_SEAL_BLOCKED"
    elif any(r["decision"] == "S1_4R3_IPCW_FINAL_SEAL_AMBER_WEAK_POSITIVITY" for r in rows):
        overall = "S1_4R3_IPCW_FINAL_SEAL_AMBER_WEAK_POSITIVITY"
    else:
        overall = "S1_4R3_IPCW_FINAL_SEAL_PASS"
    retained_ids = set(final.loc[final["retained_uncensored_clone"].eq(1), "clone_id"])
    retained_risk = risk[risk["clone_id"].isin(retained_ids)]
    rows.append(
        {
            "database": "overall",
            "decision": overall,
            "effect_estimation_unlocked": "NO",
            "risk_rows": int(len(risk)),
            "clones": int(len(final)),
            "retained_uncensored_clones": int(final["retained_uncensored_clone"].sum()),
            "subjects": int(final[["database", "subject_id"]].drop_duplicates().shape[0]),
            "min_retained_denominator_probability": float(retained_risk["p_uncensored_denominator"].min()),
            "n_retained_denominator_probability_lt_0_01": int((retained_risk["p_uncensored_denominator"] < 0.01).sum()),
            "n_denominator_probability_lt_0_10_all_risk_rows": int((risk["p_uncensored_denominator"] < 0.10).sum()),
            "max_truncated_1_99_weight_retained": float(diag.loc[(diag["diagnostic_population"].eq("retained_uncensored_clones")) & (diag["weight_version"].eq("truncated_1_99")), "max"].max()),
            "min_retained_strategy_ess_truncated_1_99": float(diag.loc[(diag["diagnostic_population"].eq("retained_uncensored_clones")) & (diag["weight_version"].eq("truncated_1_99")), "ess"].min()),
            "max_abs_weighted_smd_1_99_retained": float(balance["abs_smd_weighted_1_99"].max()),
            "max_abs_exact_state_calibration_error": float(calibration["abs_calibration_error"].max()),
            "max_abs_within_strategy_censor_balance_smd": float(within_balance.loc[within_balance["smd_not_estimable"].eq(0), "abs_smd_weighted"].max()),
            "empirical_weak_positivity_groups_risk_ge_10_adherence_lt_0_10": int(len(weak_groups)),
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
            {"check": "rd_rr_pvalue_cif_or_bootstrap_run", "pass": 1, "detail": "No treatment-effect estimate, CIF, RD, RR, p value, or bootstrap is computed in S1.4r3."},
            {"check": "outcome_model_run", "pass": 1, "detail": "No outcome regression, Cox model, Aalen-Johansen effect curve, or survival contrast is run."},
            {"check": "ipcw_preflight_only", "pass": 1, "detail": "Only assignment/censor-model probability and weight diagnostics are generated."},
        ]
    )


def estimator_passport(gate: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "item": "phase_lock",
                "detail": "S1.4r3 is an IPCW diagnostic seal; effect estimation remains locked until external review accepts this frozen censor model.",
            },
            {
                "item": "lagged_neq_definition",
                "detail": "Lagged vasopressor support is NE-equivalent at the immediately previous prespecified hourly mark divided by T0 NEq; h1 therefore equals baseline ratio 1.0.",
            },
            {
                "item": "lagged_neq_basis",
                "detail": "Denominator model uses fixed clinical-knot basis: linear lagged NEq plus hinges at 0.75 and 1.00, with Strategy A state-specific effects for staged h3/h4, staged h5, and grace h6.",
            },
            {
                "item": "stabilized_numerator",
                "detail": "The stabilized numerator includes exact assignment state and decision_hour_after_aki; residual baseline decision-hour SMD should not be interpreted as a denominator-only failure.",
            },
            {
                "item": "within_strategy_balance",
                "detail": "Censoring balance compares row-entry risk sets weighted by previous cumulative stabilized IPCW versus uncensored survivors weighted by current cumulative stabilized IPCW.",
            },
            {
                "item": "s2_inference_requirement",
                "detail": "S2 must use patient-level cluster bootstrap because sequential mini-trials are nested within patients; trial-level bootstrap is not acceptable.",
            },
            {
                "item": "sicdb_small_sample_sensitivity",
                "detail": "SICdb S2 should include leave-one-patient-out influence analysis and first eligible trial per patient sensitivity before interpreting external replication precision.",
            },
            {
                "item": "gate_decision",
                "detail": str(gate.loc[gate["database"].eq("overall"), "decision"].iloc[0]),
            },
        ]
    )


def source_lock_ledger() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"component": "S1.4r2 dependency", "source": str(ROOT / "outputs" / "csa_aki_deresus_s1_4r2_lagged_neq_semantic_seal_20260927.zip"), "status": "sealed_dependency", "sha256": sha256_file(ROOT / "outputs" / "csa_aki_deresus_s1_4r2_lagged_neq_semantic_seal_20260927.zip")},
            {"component": "S1.3r1 canonical assignment dependency", "source": str(r1.S13R1_ZIP), "status": "sealed_dependency", "sha256": sha256_file(r1.S13R1_ZIP)},
            {"component": "S1.4 Step0r1 eligibility dependency", "source": str(r1.STEP0R1_ZIP), "status": "sealed_dependency", "sha256": sha256_file(r1.STEP0R1_ZIP)},
            {"component": "MIMIC H0 harmonized bridge dependency", "source": str(r1.MIMIC_H0_ZIP), "status": "sealed_dependency", "sha256": sha256_file(r1.MIMIC_H0_ZIP)},
            {"component": "lagged NEq model basis", "source": "fixed clinical knots at 0.75 and 1.00", "status": "s1_4r3_final_model_seal", "definition": "linear + hinge(lagged_neq-0.75) + hinge(lagged_neq-1.00); A state-specific interactions for staged h3/h4, h5, h6"},
            {"component": "effect estimation", "source": "not run", "status": "locked_out", "definition": "No RD/RR/CIF/p value/bootstrap in this phase"},
        ]
    )


def version_passport() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"key": "phase", "value": "S1.4r3 final IPCW seal"},
            {"key": "created_at_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "python", "value": f"{__import__('sys').version_info.major}.{__import__('sys').version_info.minor}.{__import__('sys').version_info.micro}"},
            {"key": "pandas", "value": pd.__version__},
            {"key": "numpy", "value": np.__version__},
            {"key": "sklearn_logistic_l2_C", "value": str(r1.RIDGE_C)},
            {"key": "lagged_neq_knots", "value": "0.75;1.00"},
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


def readme_text(gate: pd.DataFrame, empirical: pd.DataFrame) -> str:
    overall = gate.loc[gate["database"].eq("overall")].iloc[0]
    h5 = empirical[
        empirical["database"].eq("SICdb")
        & empirical["strategy"].eq("A_deintensification")
        & empirical["model_state"].eq("staged_h5_boundary")
    ]
    lines = [
        "# S1.4r3 Final IPCW Seal",
        "",
        f"Decision: **{overall['decision']}**",
        "",
        "This package freezes the reduced-common IPCW model before any S2 effect estimation.",
        "",
        "Repairs since S1.4r2:",
        "- Adds prespecified lagged-NEq piecewise basis terms with knots at 0.75 and 1.00.",
        "- Adds Strategy A state-specific lagged-NEq effects for staged h3/h4, staged h5, and grace h6.",
        "- Corrects within-strategy censor-balance to compare previous cumulative IPCW at row entry with current cumulative IPCW among survivors.",
        "- Adds empirical lagged-NEq positivity strata.",
        "- Keeps treatment-effect estimation locked.",
        "",
        "## Gate Summary",
    ]
    for _, row in gate.iterrows():
        lines.append(
            f"- {row['database']}: {row['decision']}; min retained denominator p={row['min_retained_denominator_probability']:.4f}; "
            f"all-risk p<0.10 rows={int(row['n_denominator_probability_lt_0_10_all_risk_rows'])}; "
            f"retained ESS min={row['min_retained_strategy_ess_truncated_1_99']:.1f}; "
            f"max retained SMD={row['max_abs_weighted_smd_1_99_retained']:.3f}; "
            f"max within-strategy censor SMD={row['max_abs_within_strategy_censor_balance_smd']:.3f}; "
            f"weak empirical positivity groups={int(row['empirical_weak_positivity_groups_risk_ge_10_adherence_lt_0_10'])}"
        )
    if not h5.empty:
        lines.extend(["", "## SICdb Strategy A h5 Empirical Positivity"])
        for _, row in h5.sort_values("lagged_neq_stratum").iterrows():
            lines.append(
                f"- {row['lagged_neq_stratum']}: risk rows={int(row['risk_rows'])}, "
                f"adherers={int(row['adherers'])}, patients={int(row['unique_patients'])}, "
                f"observed adherence={row['observed_adherence_probability']:.3f}, "
                f"mean fitted p={row['mean_fitted_denominator_probability']:.3f}"
            )
    lines.append("")
    lines.append("No RD, RR, CIF, p value, Cox model, or bootstrap was run.")
    return "\n".join(lines) + "\n"


def package_outputs() -> Path:
    package_path = ROOT / "outputs" / f"{PACKAGE_NAME}.zip"
    if package_path.exists():
        package_path.unlink()
    include = [
        OUT,
        ROOT / "src" / "s1_4r3_final_ipcw_seal.py",
        ROOT / "src" / "run_s1_4r3_final_ipcw_seal.sh",
        ROOT / "src" / "s1_4r2_lagged_neq_semantic_seal.py",
        ROOT / "src" / "s1_4r1_ipcw_model_repair.py",
        ROOT / "src" / "s1_4_reduced_common_ipcw_preflight.py",
        ROOT / "src" / "s1_3_canonical_assignment_contract.py",
        ROOT / "src" / "s1_2_outcome_assignment_repair.py",
        ROOT / "src" / "s1_exact_clone_censor.py",
        ROOT / "src" / "s0_2_harmonized_pressor_gate.py",
        ROOT / "src" / "s0_feasibility.py",
        ROOT / "tests" / "test_s1_4r3_final_ipcw_seal.py",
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
    log("build dynamic covariate panel using sealed S1.4r2 previous-mark lagged NEq")
    hourly = r2.build_dynamic_covariate_panel()
    hourly, missing, scaling = r1.fill_and_scale(hourly)
    hourly, state_terms = r1.add_state_dummies(hourly)
    hourly, piece_scaling = add_lagged_neq_piecewise_terms(hourly)
    log("fit final exact-state ridge censor models with fixed lagged-NEq clinical knots")
    risk, terms = add_ipcw_predictions(hourly, state_terms)
    final = r1.final_weights(hourly, risk)
    map_audit = r1.dynamic_map_audit(hourly)
    lag_audit = r2.lagged_neq_semantic_audit(hourly)
    calibration = r1.exact_state_calibration(risk)
    prob = r1.probability_tails(risk)
    retained_prob = r1.retained_path_probability_tails(risk, final)
    diag = r1.weight_diagnostics(final)
    hour_state_ess = r1.ess_by_state(risk)
    balance = r1.balance_retained(final)
    within_balance = within_strategy_censor_balance(risk)
    empirical = empirical_lagged_neq_positivity(risk, within_balance)
    influence = r1.influential_subjects(final)
    gate = positivity_gate(risk, final, terms, diag, balance, calibration, map_audit, lag_audit, within_balance, empirical)
    passport = estimator_passport(gate)

    write_csv("S14r3_01_dynamic_covariate_panel.csv", hourly)
    write_csv("S14r3_02_censor_model_risk_set.csv", risk)
    write_csv("S14r3_03_dynamic_map_equivalence_audit.csv", map_audit)
    write_csv("S14r3_04_lagged_neq_semantic_audit.csv", lag_audit)
    write_csv("S14r3_05_censor_model_term_audit.csv", terms)
    write_csv("S14r3_06_exact_state_calibration.csv", calibration)
    write_csv("S14r3_07_denominator_probability_tails.csv", prob)
    write_csv("S14r3_07b_retained_path_denominator_probability_tails.csv", retained_prob)
    write_csv("S14r3_08_ipcw_weight_diagnostics.csv", diag)
    write_csv("S14r3_09_ess_by_strategy_hour_state.csv", hour_state_ess)
    write_csv("S14r3_10_weighted_balance_retained.csv", balance)
    write_csv("S14r3_11_within_strategy_censor_balance.csv", within_balance)
    write_csv("S14r3_12_influential_subjects_retained.csv", influence)
    write_csv("S14r3_13_final_applied_weight_by_clone.csv", final)
    write_csv("S14r3_14_positivity_gate.csv", gate)
    write_csv("S14r3_15_no_effect_estimation_audit.csv", no_effect_audit())
    write_csv("S14r3_16_empirical_lagged_neq_positivity.csv", empirical)
    write_csv("S14r3_17_estimator_passport.csv", passport)
    write_csv("S14r3_18_missingness_audit.csv", missing)
    write_csv("S14r3_19_model_scaling_audit.csv", pd.concat([scaling, piece_scaling], ignore_index=True, sort=False))
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport())
    (OUT / "README.md").write_text(readme_text(gate, empirical), encoding="utf-8")
    write_csv("sha256_manifest.txt", make_manifest())

    log_path = LOG_DIR / f"s1_4r3_final_ipcw_seal_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"
    log_path.write_text(
        json.dumps(
            {
                "phase": "S1.4r3 final IPCW seal",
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

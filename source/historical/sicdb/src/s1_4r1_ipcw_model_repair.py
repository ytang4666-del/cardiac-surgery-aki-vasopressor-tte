#!/usr/bin/env python3
"""S1.4r1 IPCW model repair.

Repairs S1.4 IPCW preflight without changing the sealed causal specification:

1. Rebuild SICdb prior-hour MAP dynamically for each assignment row.
2. Add temporally valid lagged NE-equivalent ratio.
3. Use exact state categorical baseline hazard rather than generic boundary row.
4. Recompute calibration, retained-clone ESS, retained balance, and influence.

No treatment-effect estimate is calculated in this phase.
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
import statsmodels.api as sm
from sklearn.linear_model import LogisticRegression

from s0_feasibility import HOUR, ROOT, prior_hour_map_min
from s1_2_outcome_assignment_repair import build_inputs
from s1_exact_clone_censor import dose_at_case
from s1_3_canonical_assignment_contract import MIMIC_PROJECT, REVIEW_DIR
from s1_4_reduced_common_ipcw_preflight import (
    MIMIC_H0_OUT,
    MIMIC_H0_ZIP,
    S13R1_OUT,
    S13R1_ZIP,
    STEP0R1_ZIP,
    active_model_terms,
    ess,
    quantile,
    smd,
    weighted_mean,
)


OUT = ROOT / "outputs" / "phaseS1_4r1_ipcw_model_repair"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_s1_4r1_ipcw_model_repair_20260927"

CONTINUOUS_TERMS = [
    "decision_hour_after_aki",
    "decision_neq",
    "prior_map_min",
    "lagged_neq_ratio",
]
RIDGE_C = 0.25


def log(msg: str) -> None:
    print(f"[S1.4r1-IPCW] {msg}", flush=True)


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


def model_state(row: pd.Series) -> str:
    if row["row_type"] == "risk_interval":
        return f"risk_h{int(row['assignment_hour'])}"
    return str(row["row_type"])


def load_canonical_panel() -> pd.DataFrame:
    keep = [
        "database",
        "trial_id",
        "clone_id",
        "strategy",
        "decision_time",
        "row_type",
        "row_start",
        "row_end",
        "assignment_hour",
        "row_type_order",
        "at_risk",
        "artificial_censor_next",
        "artificial_censor_reason",
        "common_safety",
        "common_safety_reason",
        "terminal_event",
        "terminal_reason",
    ]
    mimic = pd.read_csv(S13R1_OUT / "S13_03_canonical_assignment_panel_mimic.csv", usecols=keep)
    sicdb = pd.read_csv(S13R1_OUT / "S13_04_canonical_assignment_panel_sicdb.csv", usecols=keep)
    panel = pd.concat([mimic, sicdb], ignore_index=True)
    outcomes = pd.read_csv(
        S13R1_OUT / "S13_16_clone_outcome_dataset.csv",
        usecols=["database", "trial_id", "clone_id", "PatientID", "CaseID"],
    ).drop_duplicates(["database", "trial_id", "clone_id"])
    panel = panel.merge(outcomes, on=["database", "trial_id", "clone_id"], how="left")
    panel["subject_id"] = panel["PatientID"]
    panel["case_id"] = panel["CaseID"]
    panel["model_state"] = panel.apply(model_state, axis=1)
    return panel


def load_mimic_dynamic_covariates() -> pd.DataFrame:
    cols = [
        "clone_id",
        "hour_after_decision",
        "row_type",
        "row_type_order",
        "decision_hour_after_aki_model",
        "decision_neq_dose_model",
        "map_min_prev1h_model",
        "map_min_entry_prev1h_model",
        "prior_dose_ratio_model",
        "selected_fluid_ml_prev1h_model",
        "inotrope_active_model",
        "respiratory_support_active_model",
    ]
    cov = pd.read_csv(MIMIC_H0_OUT / "02_hourly_covariate_panel.csv", usecols=cols)
    cov = cov.rename(
        columns={
            "hour_after_decision": "assignment_hour",
            "decision_hour_after_aki_model": "decision_hour_after_aki",
            "decision_neq_dose_model": "decision_neq",
            "map_min_prev1h_model": "prior_map_min",
            "map_min_entry_prev1h_model": "decision_prior_map_min",
            "prior_dose_ratio_model": "lagged_neq_ratio",
            "selected_fluid_ml_prev1h_model": "selected_fluid_ml_prev1h",
            "inotrope_active_model": "inotrope_active",
            "respiratory_support_active_model": "respiratory_support_active",
        }
    )
    cov["database"] = "MIMIC"
    cov["prior_map_source"] = "[row_start-1h,row_start) arterial MAP minimum"
    cov["lagged_neq_source"] = "sealed MIMIC H0 prior_dose_ratio_model"
    return cov


def sicdb_dynamic_covariates(panel: pd.DataFrame) -> pd.DataFrame:
    log("load SICdb source-locked MAP and pressor intervals for dynamic covariates")
    _, _, _, _, pressor, map_entries, _, _, _ = build_inputs()
    grouped = pressor.groupby("CaseID") if not pressor.empty else None
    dec = pd.read_csv(
        ROOT / "outputs" / "phaseS1_2_outcome_assignment_repair" / "S12_04_eligible_decision_rows.csv",
        usecols=["trial_id", "decision_hour_after_aki", "decision_total_neq", "prior_hour_map_min"],
    ).rename(columns={"decision_total_neq": "decision_neq", "prior_hour_map_min": "decision_prior_map_min"})
    sic = panel.loc[panel["database"].eq("SICdb"), ["database", "trial_id", "clone_id", "CaseID", "assignment_hour", "row_type", "row_type_order", "decision_time", "row_start"]].copy()
    sic = sic.merge(dec, on="trial_id", how="left")
    rows = []
    eps = 1e-3
    for row in sic.itertuples(index=False):
        cid = int(row.CaseID)
        decision_neq = float(row.decision_neq) if pd.notna(row.decision_neq) else np.nan
        rstart = float(row.row_start)
        dtime = float(row.decision_time)
        map_min = prior_hour_map_min(map_entries, cid, rstart)
        if pd.isna(map_min) and abs(rstart - dtime) <= 1e-6:
            map_min = row.decision_prior_map_min
        if abs(rstart - dtime) <= 1e-6:
            lagged_dose = decision_neq
            lagged_source_time = dtime
        else:
            case_intervals = grouped.get_group(cid) if grouped is not None and cid in grouped.groups else pd.DataFrame()
            lagged_source_time = rstart - eps
            lagged_dose = dose_at_case(case_intervals, lagged_source_time)
        ratio = lagged_dose / decision_neq if pd.notna(decision_neq) and decision_neq > 0 and pd.notna(lagged_dose) else np.nan
        rows.append(
            {
                "database": "SICdb",
                "trial_id": row.trial_id,
                "clone_id": row.clone_id,
                "assignment_hour": int(row.assignment_hour),
                "row_type": row.row_type,
                "row_type_order": int(row.row_type_order),
                "decision_hour_after_aki": row.decision_hour_after_aki,
                "decision_neq": decision_neq,
                "decision_prior_map_min": row.decision_prior_map_min,
                "prior_map_min": map_min,
                "lagged_neq_ratio": ratio,
                "lagged_neq_source_time": lagged_source_time,
                "prior_map_source": "[row_start-1h,row_start) arterial MAP minimum",
                "lagged_neq_source": "SICdb total NEq at row_start-epsilon; h0 uses decision baseline",
                "selected_fluid_ml_prev1h": np.nan,
                "inotrope_active": np.nan,
                "respiratory_support_active": np.nan,
            }
        )
    return pd.DataFrame(rows)


def build_dynamic_covariate_panel() -> pd.DataFrame:
    panel = load_canonical_panel()
    mimic_panel = panel.loc[panel["database"].eq("MIMIC")].copy()
    mimic_cov = load_mimic_dynamic_covariates()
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
                ["clone_id", "decision_hour_after_aki", "decision_neq", "decision_prior_map_min", "prior_map_min", "lagged_neq_ratio"]
            ]
        )
        mimic_panel = mimic_panel.merge(fallback, on="clone_id", how="left", suffixes=("", "_h0"))
        for col in ["decision_hour_after_aki", "decision_neq", "decision_prior_map_min", "prior_map_min", "lagged_neq_ratio"]:
            mimic_panel[col] = mimic_panel[col].fillna(mimic_panel[f"{col}_h0"])
            mimic_panel = mimic_panel.drop(columns=[f"{col}_h0"])
    mimic_panel["lagged_neq_source_time"] = np.where(
        np.isclose(mimic_panel["row_start"], mimic_panel["decision_time"]),
        mimic_panel["decision_time"],
        mimic_panel["row_start"] - 1e-3,
    )

    sicdb_panel = panel.loc[panel["database"].eq("SICdb")].copy()
    sicdb_cov = sicdb_dynamic_covariates(panel)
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


def fill_and_scale(hourly: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    hourly = hourly.copy()
    missing_rows = []
    scaling_rows = []
    for (database, strategy), idx in hourly.groupby(["database", "strategy"]).groups.items():
        model_idx = hourly.index.isin(idx)
        risk_idx = model_idx & hourly["risk_set_included"].eq(1)
        for col in CONTINUOUS_TERMS:
            miss = hourly.loc[risk_idx, col].isna()
            fill = float(hourly.loc[risk_idx, col].median()) if (~miss).any() else 0.0
            if not np.isfinite(fill):
                fill = 0.0
            raw = pd.to_numeric(hourly.loc[model_idx, col], errors="coerce").fillna(fill)
            risk_raw = raw.loc[hourly.loc[model_idx, "risk_set_included"].eq(1).values]
            mean = float(risk_raw.mean()) if len(risk_raw) else float(raw.mean())
            std = float(risk_raw.std(ddof=0)) if len(risk_raw) else float(raw.std(ddof=0))
            if not np.isfinite(std) or std == 0:
                std = 1.0
            hourly.loc[model_idx, f"{col}_filled"] = raw
            hourly.loc[model_idx, f"{col}_z"] = (raw - mean) / std
            hourly.loc[model_idx, f"{col}_missing"] = hourly.loc[model_idx, col].isna().astype(int)
            missing_rows.append(
                {
                    "database": database,
                    "strategy": strategy,
                    "variable": col,
                    "risk_rows": int(risk_idx.sum()),
                    "missing_risk_rows": int(miss.sum()),
                    "missing_percent": float(miss.mean() * 100) if len(miss) else 0.0,
                    "fill_value": fill,
                }
            )
            scaling_rows.append(
                {
                    "database": database,
                    "strategy": strategy,
                    "variable": col,
                    "center": mean,
                    "scale": std,
                    "risk_rows": int(risk_idx.sum()),
                }
            )
    return hourly, pd.DataFrame(missing_rows), pd.DataFrame(scaling_rows)


def add_state_dummies(hourly: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    states = sorted(hourly["model_state"].dropna().astype(str).unique())
    state_terms = []
    for state in states:
        term = "state_" + state.replace("-", "_").replace(" ", "_")
        hourly[term] = hourly["model_state"].eq(state).astype(int)
        state_terms.append(term)
    return hourly, state_terms


def fit_logistic_stable(y: pd.Series, x: pd.DataFrame) -> tuple[np.ndarray, str, int, str]:
    """Fit the reduced-common censor model with fixed ridge stabilization.

    S1.4r1 deliberately uses exact state dummies plus lagged pressor history.
    In the small SICdb replication set, and occasionally in MIMIC state strata,
    those terms can create quasi-separation. A single prespecified L2 logistic
    fit is used for numerator and denominator models so the preflight reflects
    the intended covariates without allowing near-zero probabilities to be a
    numerical artifact of separation.
    """

    y_arr = y.astype(int).to_numpy()
    if len(y_arr) == 0:
        return np.array([], dtype=float), "empty_risk_set", 0, "no rows"
    if len(np.unique(y_arr)) < 2:
        p = float(np.clip(y_arr.mean(), 1e-6, 1 - 1e-6))
        return np.repeat(p, len(y_arr)), "constant_probability_no_outcome_variation", 1, "uncensored outcome has one level"

    x_mat = x.astype(float).to_numpy()
    clf = LogisticRegression(penalty="l2", C=RIDGE_C, solver="liblinear", max_iter=2000)
    clf.fit(x_mat, y_arr)
    pred = np.clip(clf.predict_proba(x_mat)[:, 1], 1e-6, 1 - 1e-6)
    return pred, f"sklearn_logistic_l2_prespecified_C_{RIDGE_C:g}", int(clf.n_iter_[0] < clf.max_iter), ""


def add_ipcw_predictions(hourly: pd.DataFrame, state_terms: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    risk = hourly.loc[hourly["risk_set_included"].eq(1)].copy()
    numerator_base = state_terms + ["decision_hour_after_aki_z"]
    denominator_base = numerator_base + [
        "decision_neq_z",
        "prior_map_min_z",
        "lagged_neq_ratio_z",
        "prior_map_min_missing",
        "lagged_neq_ratio_missing",
    ]
    pred_frames = []
    fit_rows = []
    for (database, strategy), df in risk.groupby(["database", "strategy"], sort=True):
        y = df["uncensored"].astype(int)
        num_terms, num_omit = active_model_terms(df, numerator_base)
        den_terms, den_omit = active_model_terms(df, denominator_base)
        p_num, num_method, num_conv, num_warn = fit_logistic_stable(y, df[num_terms].astype(float))
        p_den, den_method, den_conv, den_warn = fit_logistic_stable(y, df[den_terms].astype(float))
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
            }
        )
    risk = pd.concat(pred_frames, ignore_index=True)
    risk = risk.sort_values(["database", "clone_id", "row_start", "row_type_order"]).copy()
    risk["cumulative_stabilized_ipcw"] = risk.groupby(["database", "clone_id"])["stabilized_factor"].cumprod()
    risk["cumulative_unstabilized_ipcw"] = risk.groupby(["database", "clone_id"])["unstabilized_factor"].cumprod()
    return risk, pd.DataFrame(fit_rows)


def dynamic_map_audit(hourly: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for database, df in hourly.groupby("database"):
        risk = df[df["risk_set_included"].eq(1)]
        nunique = risk.groupby("clone_id")["prior_map_min"].nunique(dropna=True)
        decision_map = risk.groupby("clone_id")["decision_prior_map_min"].first()
        constant_from_decision = []
        for clone_id, g in risk.groupby("clone_id"):
            dm = decision_map.get(clone_id, np.nan)
            vals = g["prior_map_min"].dropna()
            constant_from_decision.append(int(len(vals) > 0 and np.allclose(vals, dm, equal_nan=False)))
        rows.append(
            {
                "database": database,
                "prior_map_source": "[row_start-1h,row_start) arterial MAP minimum",
                "risk_clones": int(risk["clone_id"].nunique()),
                "percent_clones_with_time_varying_prior_map": float((nunique > 1).mean() * 100) if len(nunique) else np.nan,
                "all_rows_constant_from_decision_map": int(all(constant_from_decision)) if constant_from_decision else 0,
                "missing_prior_map_risk_rows": int(risk["prior_map_min"].isna().sum()),
            }
        )
    return pd.DataFrame(rows)


def lagged_neq_audit(hourly: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (database, strategy), df in hourly.groupby(["database", "strategy"]):
        risk = df[df["risk_set_included"].eq(1)].copy()
        baseline = np.isclose(risk["row_start"].astype(float), risk["decision_time"].astype(float))
        strict_or_baseline = (risk["lagged_neq_source_time"].astype(float) < risk["row_start"].astype(float)) | baseline
        rows.append(
            {
                "database": database,
                "strategy": strategy,
                "risk_rows": int(len(risk)),
                "strictly_before_or_decision_baseline": int(strict_or_baseline.all()),
                "same_time_leakage_rows": int((~strict_or_baseline).sum()),
                "missing_lagged_neq_ratio_rows": int(risk["lagged_neq_ratio"].isna().sum()),
                "source_definition": "h0 uses decision baseline; later rows use NEq immediately before row_start",
            }
        )
    return pd.DataFrame(rows)


def probability_tails(risk: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for keys, df in risk.groupby(["database", "strategy", "model_state"], dropna=False):
        vals = df["p_uncensored_denominator"]
        rows.append(
            {
                "database": keys[0],
                "strategy": keys[1],
                "model_state": keys[2],
                "risk_rows": int(len(df)),
                "censor_events": int(df["artificial_censor_next"].sum()),
                "min": float(vals.min()),
                "p01": quantile(vals, 0.01),
                "p05": quantile(vals, 0.05),
                "p50": quantile(vals, 0.50),
                "p95": quantile(vals, 0.95),
                "max": float(vals.max()),
                "n_lt_0_10": int((vals < 0.10).sum()),
                "n_lt_0_05": int((vals < 0.05).sum()),
                "n_lt_0_01": int((vals < 0.01).sum()),
                "n_lt_0_001": int((vals < 0.001).sum()),
            }
        )
    return pd.DataFrame(rows)


def retained_path_probability_tails(risk: pd.DataFrame, final: pd.DataFrame) -> pd.DataFrame:
    retained_ids = set(final.loc[final["retained_uncensored_clone"].eq(1), "clone_id"])
    retained_risk = risk[risk["clone_id"].isin(retained_ids)].copy()
    rows = []
    for keys, df in retained_risk.groupby(["database", "strategy"], dropna=False):
        vals = df["p_uncensored_denominator"]
        rows.append(
            {
                "database": keys[0],
                "strategy": keys[1],
                "retained_clones": int(df["clone_id"].nunique()),
                "retained_path_risk_rows": int(len(df)),
                "min": float(vals.min()) if len(vals) else np.nan,
                "p01": quantile(vals, 0.01),
                "p05": quantile(vals, 0.05),
                "p50": quantile(vals, 0.50),
                "p95": quantile(vals, 0.95),
                "max": float(vals.max()) if len(vals) else np.nan,
                "n_lt_0_10": int((vals < 0.10).sum()),
                "n_lt_0_05": int((vals < 0.05).sum()),
                "n_lt_0_01": int((vals < 0.01).sum()),
                "n_lt_0_001": int((vals < 0.001).sum()),
            }
        )
    return pd.DataFrame(rows)


def exact_state_calibration(risk: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for keys, df in risk.groupby(["database", "strategy", "model_state"], dropna=False):
        obs = float(df["uncensored"].mean())
        pred = float(df["p_uncensored_denominator"].mean())
        rows.append(
            {
                "database": keys[0],
                "strategy": keys[1],
                "model_state": keys[2],
                "risk_rows": int(len(df)),
                "censor_events": int(df["artificial_censor_next"].sum()),
                "observed_uncensored_probability": obs,
                "mean_predicted_denominator_probability": pred,
                "calibration_error": pred - obs,
                "abs_calibration_error": abs(pred - obs),
            }
        )
    return pd.DataFrame(rows)


def final_weights(hourly: pd.DataFrame, risk: pd.DataFrame) -> pd.DataFrame:
    last = (
        risk.sort_values(["database", "clone_id", "row_start", "row_type_order"])
        .groupby(["database", "clone_id"], as_index=False)
        .tail(1)
    )
    last = last[
        [
            "database",
            "trial_id",
            "clone_id",
            "strategy",
            "subject_id",
            "case_id",
            "cumulative_stabilized_ipcw",
            "cumulative_unstabilized_ipcw",
            "p_uncensored_denominator",
            "p_uncensored_numerator",
        ]
    ].rename(
        columns={
            "cumulative_stabilized_ipcw": "final_stabilized_ipcw_untruncated",
            "cumulative_unstabilized_ipcw": "final_unstabilized_ipcw_untruncated",
            "p_uncensored_denominator": "last_p_uncensored_denominator",
            "p_uncensored_numerator": "last_p_uncensored_numerator",
        }
    )
    clones = hourly[
        [
            "database",
            "trial_id",
            "clone_id",
            "strategy",
            "subject_id",
            "case_id",
            "decision_hour_after_aki",
            "decision_neq",
            "decision_prior_map_min",
        ]
    ].drop_duplicates(["database", "clone_id"])
    censor = hourly.groupby(["database", "clone_id"], as_index=False)["artificial_censor_next"].max()
    censor["retained_uncensored_clone"] = (1 - censor["artificial_censor_next"].astype(int)).astype(int)
    final = clones.merge(last, on=["database", "trial_id", "clone_id", "strategy", "subject_id", "case_id"], how="left")
    final = final.merge(censor[["database", "clone_id", "retained_uncensored_clone"]], on=["database", "clone_id"], how="left")
    for col in ["final_stabilized_ipcw_untruncated", "final_unstabilized_ipcw_untruncated"]:
        final[col] = final[col].fillna(1.0)
    final["last_p_uncensored_denominator"] = final["last_p_uncensored_denominator"].fillna(1.0)
    final["last_p_uncensored_numerator"] = final["last_p_uncensored_numerator"].fillna(1.0)
    final["retained_uncensored_clone"] = final["retained_uncensored_clone"].fillna(1).astype(int)

    for (database, strategy), idx in final.groupby(["database", "strategy"]).groups.items():
        w = final.loc[idx, "final_stabilized_ipcw_untruncated"]
        lo, hi = quantile(w, 0.01), quantile(w, 0.99)
        final.loc[idx, "final_stabilized_ipcw_truncated_1_99"] = w.clip(lower=lo, upper=hi)
        lo2, hi2 = quantile(w, 0.025), quantile(w, 0.975)
        final.loc[idx, "final_stabilized_ipcw_truncated_2_5_97_5"] = w.clip(lower=lo2, upper=hi2)
        final.loc[idx, "truncation_scope"] = "database_strategy_specific"
        final.loc[idx, "trunc_1_99_lower"] = lo
        final.loc[idx, "trunc_1_99_upper"] = hi
        final.loc[idx, "trunc_2_5_97_5_lower"] = lo2
        final.loc[idx, "trunc_2_5_97_5_upper"] = hi2
    return final


def weight_diagnostics(final: pd.DataFrame) -> pd.DataFrame:
    rows = []
    populations = {
        "all_clones": final,
        "retained_uncensored_clones": final[final["retained_uncensored_clone"].eq(1)],
    }
    weight_cols = [
        ("untruncated", "final_stabilized_ipcw_untruncated"),
        ("truncated_1_99", "final_stabilized_ipcw_truncated_1_99"),
        ("truncated_2_5_97_5", "final_stabilized_ipcw_truncated_2_5_97_5"),
    ]
    for pop, data in populations.items():
        for (database, strategy), df in data.groupby(["database", "strategy"]):
            for label, col in weight_cols:
                w = df[col].astype(float)
                rows.append(
                    {
                        "diagnostic_population": pop,
                        "database": database,
                        "strategy": strategy,
                        "weight_version": label,
                        "n_clones": int(len(df)),
                        "subjects": int(df["subject_id"].nunique()),
                        "min": float(w.min()),
                        "p01": quantile(w, 0.01),
                        "p05": quantile(w, 0.05),
                        "median": quantile(w, 0.50),
                        "mean": float(w.mean()),
                        "p95": quantile(w, 0.95),
                        "p99": quantile(w, 0.99),
                        "max": float(w.max()),
                        "cv": float(w.std(ddof=0) / w.mean()) if float(w.mean()) else np.nan,
                        "ess": ess(w),
                    }
                )
    return pd.DataFrame(rows)


def ess_by_state(risk: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (database, strategy, hour, state), df in risk.groupby(["database", "strategy", "assignment_hour", "model_state"]):
        rows.append(
            {
                "database": database,
                "strategy": strategy,
                "assignment_hour": int(hour),
                "model_state": state,
                "risk_rows": int(len(df)),
                "censor_events": int(df["artificial_censor_next"].sum()),
                "uncensored_rows": int(df["uncensored"].sum()),
                "ess_cumulative_stabilized": ess(df["cumulative_stabilized_ipcw"]),
                "max_cumulative_stabilized": float(df["cumulative_stabilized_ipcw"].max()),
                "min_denominator_probability": float(df["p_uncensored_denominator"].min()),
            }
        )
    return pd.DataFrame(rows)


def balance_retained(final: pd.DataFrame) -> pd.DataFrame:
    rows = []
    covs = ["decision_hour_after_aki", "decision_neq", "decision_prior_map_min"]
    for database, df in final[final["retained_uncensored_clone"].eq(1)].groupby("database"):
        a = df[df["strategy"].eq("A_deintensification")]
        b = df[df["strategy"].eq("B_maintenance")]
        for cov in covs:
            rows.append(
                {
                    "population": "retained_uncensored_clones",
                    "database": database,
                    "covariate": cov,
                    "a_n": int(len(a)),
                    "b_n": int(len(b)),
                    "a_mean_unweighted": float(a[cov].mean()),
                    "b_mean_unweighted": float(b[cov].mean()),
                    "smd_unweighted": smd(a[cov], b[cov]),
                    "a_mean_weighted_1_99": weighted_mean(a[cov], a["final_stabilized_ipcw_truncated_1_99"]),
                    "b_mean_weighted_1_99": weighted_mean(b[cov], b["final_stabilized_ipcw_truncated_1_99"]),
                    "smd_weighted_1_99": smd(
                        a[cov],
                        b[cov],
                        a["final_stabilized_ipcw_truncated_1_99"],
                        b["final_stabilized_ipcw_truncated_1_99"],
                    ),
                    "abs_smd_weighted_1_99": abs(
                        smd(
                            a[cov],
                            b[cov],
                            a["final_stabilized_ipcw_truncated_1_99"],
                            b["final_stabilized_ipcw_truncated_1_99"],
                        )
                    ),
                }
            )
    return pd.DataFrame(rows)


def balance_by_state(risk: pd.DataFrame) -> pd.DataFrame:
    rows = []
    covs = ["decision_neq", "prior_map_min", "lagged_neq_ratio"]
    # Diagnostic only: row-level cumulative weights; final truncation caps are not
    # re-used for row-level causal estimation in this preflight.
    for (database, state), df in risk.groupby(["database", "model_state"]):
        a = df[df["strategy"].eq("A_deintensification")]
        b = df[df["strategy"].eq("B_maintenance")]
        if a.empty or b.empty:
            continue
        for cov in covs:
            rows.append(
                {
                    "database": database,
                    "model_state": state,
                    "covariate": cov,
                    "a_rows": int(len(a)),
                    "b_rows": int(len(b)),
                    "smd_unweighted": smd(a[f"{cov}_filled"], b[f"{cov}_filled"]),
                    "smd_weighted": smd(
                        a[f"{cov}_filled"],
                        b[f"{cov}_filled"],
                        a["cumulative_stabilized_ipcw"],
                        b["cumulative_stabilized_ipcw"],
                    ),
                }
            )
    return pd.DataFrame(rows)


def influential_subjects(final: pd.DataFrame) -> pd.DataFrame:
    rows = []
    retained = final[final["retained_uncensored_clone"].eq(1)]
    for (database, subject_id), df in retained.groupby(["database", "subject_id"]):
        rows.append(
            {
                "database": database,
                "subject_id": subject_id,
                "retained_clones": int(len(df)),
                "retained_trials": int(df["trial_id"].nunique()),
                "sum_weight_1_99": float(df["final_stabilized_ipcw_truncated_1_99"].sum()),
                "max_weight_1_99": float(df["final_stabilized_ipcw_truncated_1_99"].max()),
                "sum_weight_untruncated": float(df["final_stabilized_ipcw_untruncated"].sum()),
                "max_weight_untruncated": float(df["final_stabilized_ipcw_untruncated"].max()),
            }
        )
    out = pd.DataFrame(rows)
    return out.sort_values(["database", "sum_weight_1_99"], ascending=[True, False])


def positivity_gate(risk: pd.DataFrame, final: pd.DataFrame, terms: pd.DataFrame, diag: pd.DataFrame, balance: pd.DataFrame, calibration: pd.DataFrame, map_audit: pd.DataFrame) -> pd.DataFrame:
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
        min_den_all = float(dfr["p_uncensored_denominator"].min()) if len(dfr) else np.nan
        low_prob_all = int((dfr["p_uncensored_denominator"] < 0.01).sum())
        min_den = float(dfr_retained["p_uncensored_denominator"].min()) if len(dfr_retained) else np.nan
        low_prob = int((dfr_retained["p_uncensored_denominator"] < 0.01).sum())
        max_w = float(dfd["max"].max()) if len(dfd) else np.nan
        min_ess = float(dfd["ess"].min()) if len(dfd) else np.nan
        max_smd = float(dfb["abs_smd_weighted_1_99"].max()) if len(dfb) else np.nan
        max_cal = float(dfc["abs_calibration_error"].max()) if len(dfc) else np.nan
        converged = int((dft["denominator_converged"].eq(1) & dft["numerator_converged"].eq(1)).all())
        map_ok = int(map_audit.loc[map_audit["database"].eq(database), "all_rows_constant_from_decision_map"].iloc[0] == 0)
        if (not converged) or low_prob > 0 or min_den < 0.01:
            decision = "S1_4R1_IPCW_PREFLIGHT_BLOCKED"
        elif max_cal >= 0.15 or max_smd >= 0.25 or max_w > 20 or min_ess < 20 or not map_ok:
            decision = "S1_4R1_IPCW_PREFLIGHT_AMBER_REVIEW"
        else:
            decision = "S1_4R1_IPCW_PREFLIGHT_PASS"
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
                "min_denominator_probability_all_risk_rows": min_den_all,
                "n_denominator_probability_lt_0_01_all_risk_rows": low_prob_all,
                "max_truncated_1_99_weight_retained": max_w,
                "min_retained_strategy_ess_truncated_1_99": min_ess,
                "max_abs_weighted_smd_1_99_retained": max_smd,
                "max_abs_exact_state_calibration_error": max_cal,
                "models_converged": converged,
                "dynamic_map_semantics_pass": map_ok,
                "reason": "diagnostic preflight only; effect estimation remains locked pending review",
            }
        )
    overall = "S1_4R1_IPCW_PREFLIGHT_PASS" if all(r["decision"] == "S1_4R1_IPCW_PREFLIGHT_PASS" for r in rows) else (
        "S1_4R1_IPCW_PREFLIGHT_BLOCKED" if any(r["decision"] == "S1_4R1_IPCW_PREFLIGHT_BLOCKED" for r in rows) else "S1_4R1_IPCW_PREFLIGHT_AMBER_REVIEW"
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
            "min_denominator_probability": float(
                risk[risk["clone_id"].isin(set(final.loc[final["retained_uncensored_clone"].eq(1), "clone_id"]))][
                    "p_uncensored_denominator"
                ].min()
            ),
            "n_denominator_probability_lt_0_01": int(
                (
                    risk[risk["clone_id"].isin(set(final.loc[final["retained_uncensored_clone"].eq(1), "clone_id"]))][
                        "p_uncensored_denominator"
                    ]
                    < 0.01
                ).sum()
            ),
            "min_denominator_probability_all_risk_rows": float(risk["p_uncensored_denominator"].min()),
            "n_denominator_probability_lt_0_01_all_risk_rows": int((risk["p_uncensored_denominator"] < 0.01).sum()),
            "max_truncated_1_99_weight_retained": float(diag.loc[(diag["diagnostic_population"].eq("retained_uncensored_clones")) & (diag["weight_version"].eq("truncated_1_99")), "max"].max()),
            "min_retained_strategy_ess_truncated_1_99": float(diag.loc[(diag["diagnostic_population"].eq("retained_uncensored_clones")) & (diag["weight_version"].eq("truncated_1_99")), "ess"].min()),
            "max_abs_weighted_smd_1_99_retained": float(balance["abs_smd_weighted_1_99"].max()),
            "max_abs_exact_state_calibration_error": float(calibration["abs_calibration_error"].max()),
            "models_converged": int((terms["denominator_converged"].eq(1) & terms["numerator_converged"].eq(1)).all()),
            "dynamic_map_semantics_pass": int(map_audit["all_rows_constant_from_decision_map"].eq(0).all()),
            "reason": "review diagnostics before outcome analysis",
        }
    )
    return pd.DataFrame(rows)


def no_effect_audit() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"check": "rd_rr_pvalue_cif_or_bootstrap_run", "pass": 1, "detail": "No treatment-effect estimate, CIF, RD, RR, p value, or bootstrap is computed in S1.4r1."},
            {"check": "outcome_model_run", "pass": 1, "detail": "No outcome regression, Cox model, Aalen-Johansen effect curve, or survival contrast is run."},
            {"check": "ipcw_preflight_only", "pass": 1, "detail": "Only assignment/censor-model probability and weight diagnostics are generated."},
        ]
    )


def source_lock_ledger() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"component": "S1.3r1 canonical assignment dependency", "source": str(S13R1_ZIP), "status": "sealed_dependency", "sha256": sha256_file(S13R1_ZIP) if S13R1_ZIP.exists() else ""},
            {"component": "S1.4 Step0r1 eligibility dependency", "source": str(STEP0R1_ZIP), "status": "sealed_dependency", "sha256": sha256_file(STEP0R1_ZIP) if STEP0R1_ZIP.exists() else ""},
            {"component": "MIMIC H0 harmonized bridge dependency", "source": str(MIMIC_H0_ZIP), "status": "sealed_dependency", "sha256": sha256_file(MIMIC_H0_ZIP) if MIMIC_H0_ZIP.exists() else ""},
            {"component": "dynamic prior MAP", "source": "MIMIC H0 map_min_prev1h_model; SICdb DataID 703 prior_hour_map_min rebuilt at row_start", "status": "repaired_s1_4r1", "definition": "[row_start-1h,row_start) arterial MAP minimum"},
            {"component": "lagged NEq ratio", "source": "MIMIC H0 prior_dose_ratio_model; SICdb total NEq at row_start-epsilon", "status": "new_s1_4r1", "definition": "temporal history strictly before censor-decision row except h0 baseline"},
            {"component": "baseline censor hazard", "source": "canonical assignment panel row_type/hour", "status": "repaired_s1_4r1", "definition": "exact model_state categorical dummies"},
            {"component": "censor model stabilization", "source": "sklearn LogisticRegression", "status": "prespecified_s1_4r1", "definition": f"L2 logistic regression with C={RIDGE_C:g} for small-sample/quasi-separation stability"},
            {"component": "effect estimation", "source": "not run", "status": "locked_out", "definition": "No RD/RR/CIF/p value/bootstrap in this phase"},
        ]
    )


def version_passport() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"key": "phase", "value": "S1.4r1 IPCW model repair"},
            {"key": "created_at_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "python", "value": f"{__import__('sys').version_info.major}.{__import__('sys').version_info.minor}.{__import__('sys').version_info.micro}"},
            {"key": "pandas", "value": pd.__version__},
            {"key": "numpy", "value": np.__version__},
            {"key": "statsmodels", "value": sm.__version__},
            {"key": "sklearn_logistic_l2_C", "value": str(RIDGE_C)},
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
        "# S1.4r1 IPCW Model Repair",
        "",
        f"Decision: **{overall['decision']}**",
        "",
        "This package repairs S1.4 IPCW diagnostics without changing eligibility, strategies, assignment semantics, or outcome definitions.",
        "",
        "Repairs:",
        "- SICdb prior-hour MAP is rebuilt dynamically for each canonical assignment row.",
        "- Lagged NE-equivalent ratio is added with strict pre-row timing.",
        "- Baseline censor hazard uses exact model-state categories.",
        "- ESS and balance are recomputed among retained uncensored clones.",
        "- The gate uses denominator tails along retained uncensored paths; all-risk-row tails, including rows censored at that step, remain transparently reported in S14r1_07.",
        "",
        "No treatment-effect estimate is calculated.",
        "",
        "## Gate Summary",
    ]
    for _, row in gate.iterrows():
        lines.append(
            f"- {row['database']}: {row['decision']}; min denominator p={row['min_denominator_probability']:.4f}; "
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
        ROOT / "src" / "s1_4r1_ipcw_model_repair.py",
        ROOT / "src" / "run_s1_4r1_ipcw_model_repair.sh",
        ROOT / "src" / "s1_4_reduced_common_ipcw_preflight.py",
        ROOT / "src" / "s1_4_step0r1_rrt_edge_case_closure.py",
        ROOT / "src" / "s1_4_step0_mimic_eligibility_gate.py",
        ROOT / "src" / "s1_3_canonical_assignment_contract.py",
        ROOT / "src" / "s1_2_outcome_assignment_repair.py",
        ROOT / "src" / "s1_exact_clone_censor.py",
        ROOT / "src" / "s0_2_harmonized_pressor_gate.py",
        ROOT / "src" / "s0_feasibility.py",
        ROOT / "tests" / "test_s1_4r1_ipcw_model_repair.py",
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
    log("build dynamic covariate panel")
    hourly = build_dynamic_covariate_panel()
    hourly, missing, scaling = fill_and_scale(hourly)
    hourly, state_terms = add_state_dummies(hourly)
    log("fit exact-state reduced-common censor models")
    risk, terms = add_ipcw_predictions(hourly, state_terms)
    final = final_weights(hourly, risk)
    map_audit = dynamic_map_audit(hourly)
    lag_audit = lagged_neq_audit(hourly)
    calibration = exact_state_calibration(risk)
    prob = probability_tails(risk)
    retained_prob = retained_path_probability_tails(risk, final)
    diag = weight_diagnostics(final)
    hour_state_ess = ess_by_state(risk)
    balance = balance_retained(final)
    state_balance = balance_by_state(risk)
    influence = influential_subjects(final)
    gate = positivity_gate(risk, final, terms, diag, balance, calibration, map_audit)

    write_csv("S14r1_01_dynamic_covariate_panel.csv", hourly)
    write_csv("S14r1_02_censor_model_risk_set.csv", risk)
    write_csv("S14r1_03_dynamic_map_equivalence_audit.csv", map_audit)
    write_csv("S14r1_04_lagged_neq_temporal_audit.csv", lag_audit)
    write_csv("S14r1_05_censor_model_term_audit.csv", terms)
    write_csv("S14r1_06_exact_state_calibration.csv", calibration)
    write_csv("S14r1_07_denominator_probability_tails.csv", prob)
    write_csv("S14r1_07b_retained_path_denominator_probability_tails.csv", retained_prob)
    write_csv("S14r1_08_ipcw_weight_diagnostics.csv", diag)
    write_csv("S14r1_09_ess_by_strategy_hour_state.csv", hour_state_ess)
    write_csv("S14r1_10_weighted_balance_retained.csv", balance)
    write_csv("S14r1_11_weighted_balance_by_state.csv", state_balance)
    write_csv("S14r1_12_influential_subjects_retained.csv", influence)
    write_csv("S14r1_13_final_applied_weight_by_clone.csv", final)
    write_csv("S14r1_14_positivity_gate.csv", gate)
    write_csv("S14r1_15_no_effect_estimation_audit.csv", no_effect_audit())
    write_csv("S14r1_16_missingness_audit.csv", missing)
    write_csv("S14r1_17_model_scaling_audit.csv", scaling)
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport())
    (OUT / "README.md").write_text(readme_text(gate), encoding="utf-8")
    write_csv("sha256_manifest.txt", make_manifest())

    log_path = LOG_DIR / f"s1_4r1_ipcw_model_repair_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"
    log_path.write_text(
        json.dumps(
            {
                "phase": "S1.4r1 IPCW model repair",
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

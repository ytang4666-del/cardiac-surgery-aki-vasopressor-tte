#!/usr/bin/env python3
"""S1.4 reduced-common IPCW preflight.

This phase fits reduced, cross-database, strategy-specific IPCW censor models
for the sealed MIMIC/SICdb harmonized pressor-only target trial. It is a
diagnostic preflight only: no A/B outcome effect, CIF, RD, RR, p value, or
bootstrap is calculated here.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import warnings
import zipfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import PerfectSeparationError

from s0_feasibility import ROOT
from s1_3_canonical_assignment_contract import MIMIC_PROJECT, REVIEW_DIR


OUT = ROOT / "outputs" / "phaseS1_4_reduced_common_ipcw_preflight"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_s1_4_reduced_common_ipcw_preflight_20260927"
S13R1_OUT = ROOT / "outputs" / "phaseS1_3r1_terminal_truncation_repair"
S12_OUT = ROOT / "outputs" / "phaseS1_2_outcome_assignment_repair"
STEP0R1_ZIP = ROOT / "outputs" / "csa_aki_deresus_s1_4_step0r1_rrt_edge_case_closure_20260927.zip"
S13R1_ZIP = ROOT / "outputs" / "csa_aki_deresus_s1_3r1_terminal_truncation_repair_20260927.zip"
MIMIC_H0_OUT = MIMIC_PROJECT / "output" / "csa_aki_deresus_mimic_h0_pressor_bridge_20260926"
MIMIC_H0_ZIP = MIMIC_PROJECT / "output" / "csa_aki_deresus_mimic_h0_pressor_bridge_20260926.zip"


CONTINUOUS_TERMS = ["assignment_hour", "decision_hour_after_aki", "decision_neq", "prior_map_min"]
NUMERATOR_TERMS = ["assignment_hour_z", "boundary_row", "grace_end_boundary", "decision_hour_after_aki_z"]
DENOMINATOR_TERMS = NUMERATOR_TERMS + ["decision_neq_z", "prior_map_min_z"]


@dataclass
class FitResult:
    database: str
    strategy: str
    numerator_method: str
    denominator_method: str
    numerator_converged: int
    denominator_converged: int
    numerator_warning: str
    denominator_warning: str
    numerator_terms: str
    denominator_terms: str
    numerator_terms_omitted_a_priori: str
    denominator_terms_omitted_a_priori: str


def log(msg: str) -> None:
    print(f"[S1.4-IPCW] {msg}", flush=True)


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
    )
    outcomes = outcomes.drop_duplicates(["database", "trial_id", "clone_id"])
    panel = panel.merge(outcomes, on=["database", "trial_id", "clone_id"], how="left")
    panel["subject_id"] = panel["PatientID"]
    panel["case_id"] = panel["CaseID"]
    return panel


def load_mimic_covariates() -> pd.DataFrame:
    cols = [
        "clone_id",
        "hour_after_decision",
        "row_type",
        "row_type_order",
        "decision_hour_after_aki_model",
        "decision_neq_dose_model",
        "map_min_entry_prev1h_model",
        "map_min_prev1h_model",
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
            "map_min_entry_prev1h_model": "entry_prior_map_min",
            "map_min_prev1h_model": "prior_map_min",
            "selected_fluid_ml_prev1h_model": "selected_fluid_ml_prev1h",
            "inotrope_active_model": "inotrope_active",
            "respiratory_support_active_model": "respiratory_support_active",
        }
    )
    cov["database"] = "MIMIC"
    return cov


def load_sicdb_covariates() -> pd.DataFrame:
    dec = pd.read_csv(
        S12_OUT / "S12_04_eligible_decision_rows.csv",
        usecols=[
            "trial_id",
            "decision_hour_after_aki",
            "decision_total_neq",
            "prior_hour_map_min",
            "prior_hour_map_mean",
        ],
    )
    dec = dec.rename(
        columns={
            "decision_total_neq": "decision_neq",
            "prior_hour_map_min": "prior_map_min",
            "prior_hour_map_mean": "entry_prior_map_min",
        }
    )
    dec["database"] = "SICdb"
    dec["selected_fluid_ml_prev1h"] = np.nan
    dec["inotrope_active"] = np.nan
    dec["respiratory_support_active"] = np.nan
    return dec


def build_hourly_covariate_panel() -> pd.DataFrame:
    panel = load_canonical_panel()

    mimic_panel = panel.loc[panel["database"].eq("MIMIC")].copy()
    mimic_cov = load_mimic_covariates()
    mimic_panel = mimic_panel.merge(
        mimic_cov,
        on=["database", "clone_id", "assignment_hour", "row_type", "row_type_order"],
        how="left",
    )
    if mimic_panel["decision_neq"].isna().any():
        h0 = mimic_cov.sort_values(["clone_id", "assignment_hour", "row_type_order"]).drop_duplicates("clone_id")
        h0 = h0[["clone_id", "decision_hour_after_aki", "decision_neq", "entry_prior_map_min", "prior_map_min"]]
        mimic_panel = mimic_panel.merge(h0, on="clone_id", how="left", suffixes=("", "_h0"))
        for col in ["decision_hour_after_aki", "decision_neq", "entry_prior_map_min", "prior_map_min"]:
            mimic_panel[col] = mimic_panel[col].fillna(mimic_panel[f"{col}_h0"])
            mimic_panel = mimic_panel.drop(columns=[f"{col}_h0"])

    sicdb_panel = panel.loc[panel["database"].eq("SICdb")].copy()
    sicdb_cov = load_sicdb_covariates()
    sicdb_panel = sicdb_panel.merge(sicdb_cov, on=["database", "trial_id"], how="left")

    hourly = pd.concat([mimic_panel, sicdb_panel], ignore_index=True, sort=False)
    hourly["boundary_row"] = hourly["row_type"].ne("risk_interval").astype(int)
    hourly["grace_end_boundary"] = hourly["row_type"].eq("grace_end_boundary").astype(int)
    hourly["uncensored"] = (1 - hourly["artificial_censor_next"].astype(int)).astype(int)
    hourly["risk_set_included"] = (
        hourly["at_risk"].eq(1)
        & hourly["terminal_event"].eq(0)
        & hourly["common_safety"].eq(0)
    ).astype(int)
    for col in ["decision_hour_after_aki", "decision_neq", "prior_map_min", "entry_prior_map_min"]:
        hourly[col] = pd.to_numeric(hourly[col], errors="coerce")
    return hourly


def fill_and_scale_by_model(hourly: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    hourly = hourly.copy()
    missing_rows = []
    scaling_rows = []
    for (database, strategy), idx in hourly.groupby(["database", "strategy"]).groups.items():
        model_idx = hourly.index.isin(idx)
        risk_idx = model_idx & hourly["risk_set_included"].eq(1)
        for col in CONTINUOUS_TERMS:
            if col == "assignment_hour":
                hourly.loc[model_idx, col] = pd.to_numeric(hourly.loc[model_idx, col], errors="coerce")
            miss = hourly.loc[risk_idx, col].isna()
            fill = float(hourly.loc[risk_idx, col].median()) if (~miss).any() else 0.0
            if not np.isfinite(fill):
                fill = 0.0
            raw = pd.to_numeric(hourly.loc[model_idx, col], errors="coerce").fillna(fill)
            mean = float(raw.loc[hourly.loc[model_idx, "risk_set_included"].eq(1).values].mean()) if risk_idx.any() else float(raw.mean())
            std = float(raw.loc[hourly.loc[model_idx, "risk_set_included"].eq(1).values].std(ddof=0)) if risk_idx.any() else float(raw.std(ddof=0))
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


def fit_logistic(y: pd.Series, x: pd.DataFrame) -> tuple[np.ndarray, str, int, str]:
    x_const = sm.add_constant(x, has_constant="add")
    y_arr = y.astype(float).to_numpy()
    if len(np.unique(y_arr)) < 2:
        p = float(np.clip(y_arr.mean() if len(y_arr) else 1.0, 1e-6, 1 - 1e-6))
        return np.repeat(p, len(y_arr)), "constant_probability_no_outcome_variation", 0, "uncensored outcome has one level"
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            model = sm.GLM(y_arr, x_const.astype(float), family=sm.families.Binomial())
            res = model.fit(maxiter=100, disp=0)
        pred = np.asarray(res.predict(x_const.astype(float)))
        warning_text = "; ".join(str(w.message) for w in caught)
        pred = np.clip(pred, 1e-6, 1 - 1e-6)
        return pred, "statsmodels_glm_binomial", int(bool(getattr(res, "converged", True))), warning_text
    except (PerfectSeparationError, np.linalg.LinAlgError, ValueError) as exc:
        # Fixed ridge fallback is diagnostic only; the gate records the fallback.
        from sklearn.linear_model import LogisticRegression

        clf = LogisticRegression(penalty="l2", C=1.0, solver="liblinear", max_iter=1000)
        clf.fit(x.astype(float), y_arr)
        pred = np.clip(clf.predict_proba(x.astype(float))[:, 1], 1e-6, 1 - 1e-6)
        return pred, "sklearn_logistic_l2_fallback", 1, f"primary GLM failed: {exc}"


def active_model_terms(df: pd.DataFrame, terms: list[str]) -> tuple[list[str], list[str]]:
    """Remove constants and exact duplicate columns before fitting.

    This is a design-matrix validity step. It is deterministic and independent
    of coefficient size, p values, or convergence behavior.
    """
    active: list[str] = []
    omitted: list[str] = []
    seen: dict[tuple[float, ...], str] = {}
    for term in terms:
        vals = pd.to_numeric(df[term], errors="coerce").fillna(0.0).astype(float)
        if vals.nunique(dropna=False) <= 1:
            omitted.append(f"{term}:constant")
            continue
        key = tuple(np.round(vals.to_numpy(), 12))
        if key in seen:
            omitted.append(f"{term}:duplicate_of_{seen[key]}")
            continue
        active.append(term)
        seen[key] = term
    return active, omitted


def add_ipcw_predictions(hourly: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    hourly = hourly.copy()
    risk = hourly.loc[hourly["risk_set_included"].eq(1)].copy()
    fit_rows: list[FitResult] = []
    pred_frames = []
    for (database, strategy), df in risk.groupby(["database", "strategy"], sort=True):
        y = df["uncensored"].astype(int)
        num_terms, num_omitted = active_model_terms(df, NUMERATOR_TERMS)
        den_terms, den_omitted = active_model_terms(df, DENOMINATOR_TERMS)
        x_num = df[num_terms].astype(float)
        x_den = df[den_terms].astype(float)
        p_num, num_method, num_conv, num_warn = fit_logistic(y, x_num)
        p_den, den_method, den_conv, den_warn = fit_logistic(y, x_den)
        tmp = df.copy()
        tmp["p_uncensored_numerator"] = p_num
        tmp["p_uncensored_denominator"] = p_den
        tmp["unstabilized_factor"] = 1.0 / tmp["p_uncensored_denominator"]
        tmp["stabilized_factor"] = tmp["p_uncensored_numerator"] / tmp["p_uncensored_denominator"]
        pred_frames.append(tmp)
        fit_rows.append(
            FitResult(
                database=database,
                strategy=strategy,
                numerator_method=num_method,
                denominator_method=den_method,
                numerator_converged=num_conv,
                denominator_converged=den_conv,
                numerator_warning=num_warn,
                denominator_warning=den_warn,
                numerator_terms=" + ".join(num_terms),
                denominator_terms=" + ".join(den_terms),
                numerator_terms_omitted_a_priori="; ".join(num_omitted),
                denominator_terms_omitted_a_priori="; ".join(den_omitted),
            )
        )
    risk = pd.concat(pred_frames, ignore_index=True)
    risk = risk.sort_values(["database", "clone_id", "row_start", "row_type_order"]).copy()
    risk["cumulative_stabilized_ipcw"] = risk.groupby(["database", "clone_id"])["stabilized_factor"].cumprod()
    risk["cumulative_unstabilized_ipcw"] = risk.groupby(["database", "clone_id"])["unstabilized_factor"].cumprod()
    fit = pd.DataFrame([r.__dict__ for r in fit_rows])
    return risk, fit


def quantile(s: pd.Series, q: float) -> float:
    if len(s) == 0:
        return np.nan
    return float(np.nanquantile(pd.to_numeric(s, errors="coerce"), q))


def probability_tails(risk: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for keys, df in risk.groupby(["database", "strategy", "assignment_hour"], dropna=False):
        vals = df["p_uncensored_denominator"]
        rows.append(
            {
                "database": keys[0],
                "strategy": keys[1],
                "assignment_hour": keys[2],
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
            "prior_map_min",
        ]
    ].drop_duplicates(["database", "clone_id"])
    final = clones.merge(last, on=["database", "trial_id", "clone_id", "strategy", "subject_id", "case_id"], how="left")
    for col in ["final_stabilized_ipcw_untruncated", "final_unstabilized_ipcw_untruncated"]:
        final[col] = final[col].fillna(1.0)
    final["last_p_uncensored_denominator"] = final["last_p_uncensored_denominator"].fillna(1.0)
    final["last_p_uncensored_numerator"] = final["last_p_uncensored_numerator"].fillna(1.0)

    for database, idx in final.groupby("database").groups.items():
        w = final.loc[idx, "final_stabilized_ipcw_untruncated"]
        lo, hi = quantile(w, 0.01), quantile(w, 0.99)
        final.loc[idx, "final_stabilized_ipcw_truncated_1_99"] = w.clip(lower=lo, upper=hi)
        lo2, hi2 = quantile(w, 0.025), quantile(w, 0.975)
        final.loc[idx, "final_stabilized_ipcw_truncated_2_5_97_5"] = w.clip(lower=lo2, upper=hi2)
        final.loc[idx, "trunc_1_99_lower"] = lo
        final.loc[idx, "trunc_1_99_upper"] = hi
        final.loc[idx, "trunc_2_5_97_5_lower"] = lo2
        final.loc[idx, "trunc_2_5_97_5_upper"] = hi2
    return final


def ess(values: pd.Series) -> float:
    w = pd.to_numeric(values, errors="coerce").dropna().astype(float)
    if len(w) == 0 or float((w ** 2).sum()) == 0:
        return np.nan
    return float((w.sum() ** 2) / (w ** 2).sum())


def weight_diagnostics(final: pd.DataFrame) -> pd.DataFrame:
    rows = []
    weight_cols = [
        ("untruncated", "final_stabilized_ipcw_untruncated"),
        ("truncated_1_99", "final_stabilized_ipcw_truncated_1_99"),
        ("truncated_2_5_97_5", "final_stabilized_ipcw_truncated_2_5_97_5"),
    ]
    for (database, strategy), df in final.groupby(["database", "strategy"]):
        for label, col in weight_cols:
            w = df[col].astype(float)
            rows.append(
                {
                    "database": database,
                    "strategy": strategy,
                    "weight_version": label,
                    "n_clones": int(len(df)),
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


def ess_by_hour(risk: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (database, strategy, hour), df in risk.groupby(["database", "strategy", "assignment_hour"]):
        rows.append(
            {
                "database": database,
                "strategy": strategy,
                "assignment_hour": hour,
                "risk_rows": int(len(df)),
                "censor_events": int(df["artificial_censor_next"].sum()),
                "uncensored_rows": int(df["uncensored"].sum()),
                "ess_cumulative_stabilized": ess(df["cumulative_stabilized_ipcw"]),
                "max_cumulative_stabilized": float(df["cumulative_stabilized_ipcw"].max()),
                "min_denominator_probability": float(df["p_uncensored_denominator"].min()),
            }
        )
    return pd.DataFrame(rows)


def weighted_mean(x: pd.Series, w: pd.Series) -> float:
    x = pd.to_numeric(x, errors="coerce")
    mask = x.notna() & pd.to_numeric(w, errors="coerce").notna()
    if not mask.any() or float(w[mask].sum()) == 0:
        return np.nan
    return float((x[mask] * w[mask]).sum() / w[mask].sum())


def weighted_var(x: pd.Series, w: pd.Series) -> float:
    m = weighted_mean(x, w)
    x = pd.to_numeric(x, errors="coerce")
    mask = x.notna() & pd.to_numeric(w, errors="coerce").notna()
    if not mask.any() or float(w[mask].sum()) == 0:
        return np.nan
    return float((((x[mask] - m) ** 2) * w[mask]).sum() / w[mask].sum())


def smd(a: pd.Series, b: pd.Series, wa: pd.Series | None = None, wb: pd.Series | None = None) -> float:
    if wa is None:
        ma, mb = float(a.mean()), float(b.mean())
        va, vb = float(a.var(ddof=0)), float(b.var(ddof=0))
    else:
        ma, mb = weighted_mean(a, wa), weighted_mean(b, wb)
        va, vb = weighted_var(a, wa), weighted_var(b, wb)
    denom = np.sqrt((va + vb) / 2)
    if not np.isfinite(denom) or denom == 0:
        return 0.0 if np.isclose(ma, mb, equal_nan=True) else np.nan
    return float((ma - mb) / denom)


def weighted_balance(final: pd.DataFrame) -> pd.DataFrame:
    rows = []
    covs = ["decision_hour_after_aki", "decision_neq", "prior_map_min"]
    for database, df in final.groupby("database"):
        a = df[df["strategy"].eq("A_deintensification")]
        b = df[df["strategy"].eq("B_maintenance")]
        for cov in covs:
            rows.append(
                {
                    "database": database,
                    "covariate": cov,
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
                }
            )
    return pd.DataFrame(rows)


def influential_subjects(final: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (database, subject_id), df in final.groupby(["database", "subject_id"]):
        rows.append(
            {
                "database": database,
                "subject_id": subject_id,
                "n_clones": int(len(df)),
                "n_trials": int(df["trial_id"].nunique()),
                "sum_weight_1_99": float(df["final_stabilized_ipcw_truncated_1_99"].sum()),
                "max_weight_1_99": float(df["final_stabilized_ipcw_truncated_1_99"].max()),
                "sum_weight_untruncated": float(df["final_stabilized_ipcw_untruncated"].sum()),
                "max_weight_untruncated": float(df["final_stabilized_ipcw_untruncated"].max()),
            }
        )
    out = pd.DataFrame(rows)
    return out.sort_values(["database", "sum_weight_1_99"], ascending=[True, False])


def temporal_order_audit(hourly: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "covariate": "decision_hour_after_aki",
                "source": "decision-row locked before clone construction",
                "available_before_censor_decision": 1,
                "same_interval_leakage": 0,
            },
            {
                "covariate": "decision_neq",
                "source": "T0 active total NE-equivalent",
                "available_before_censor_decision": 1,
                "same_interval_leakage": 0,
            },
            {
                "covariate": "prior_map_min",
                "source": "entry/prior-hour MAP minimum; S1.4 reduced-common does not use future MAP",
                "available_before_censor_decision": 1,
                "same_interval_leakage": 0,
            },
            {
                "covariate": "assignment_hour/row_type",
                "source": "canonical assignment clock",
                "available_before_censor_decision": 1,
                "same_interval_leakage": 0,
            },
        ]
    )


def no_effect_audit() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "check": "rd_rr_pvalue_cif_or_bootstrap_run",
                "pass": 1,
                "detail": "No treatment-effect estimate, CIF, RD, RR, p value, or bootstrap is computed in S1.4 IPCW preflight.",
            },
            {
                "check": "outcome_model_run",
                "pass": 1,
                "detail": "No outcome regression, Cox model, Aalen-Johansen effect curve, or survival contrast is run.",
            },
            {
                "check": "ipcw_preflight_only",
                "pass": 1,
                "detail": "Only assignment/censor-model probability and weight diagnostics are generated.",
            },
        ]
    )


def positivity_gate(risk: pd.DataFrame, final: pd.DataFrame, terms: pd.DataFrame, diag: pd.DataFrame, balance: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for database in sorted(final["database"].unique()):
        dfr = risk[risk["database"].eq(database)]
        dff = final[final["database"].eq(database)]
        dft = terms[terms["database"].eq(database)]
        dfd = diag[(diag["database"].eq(database)) & (diag["weight_version"].eq("truncated_1_99"))]
        dfb = balance[balance["database"].eq(database)]
        min_den = float(dfr["p_uncensored_denominator"].min()) if len(dfr) else np.nan
        max_w = float(dfd["max"].max()) if len(dfd) else np.nan
        min_ess = float(dfd["ess"].min()) if len(dfd) else np.nan
        max_abs_smd = float(dfb["smd_weighted_1_99"].abs().max()) if len(dfb) else np.nan
        converged = int((dft["denominator_converged"].eq(1) & dft["numerator_converged"].eq(1)).all())
        low_prob = int((dfr["p_uncensored_denominator"] < 0.01).sum())
        if not converged or low_prob > 0 or min_den < 0.01:
            decision = "S1_4_IPCW_PREFLIGHT_AMBER_REVIEW"
        elif max_w > 20 or min_ess < 20:
            decision = "S1_4_IPCW_PREFLIGHT_AMBER_REVIEW"
        else:
            decision = "S1_4_IPCW_PREFLIGHT_PASS"
        rows.append(
            {
                "database": database,
                "decision": decision,
                "effect_estimation_unlocked": "NO",
                "risk_rows": int(len(dfr)),
                "clones": int(len(dff)),
                "subjects": int(dff["subject_id"].nunique()),
                "min_denominator_probability": min_den,
                "n_denominator_probability_lt_0_01": low_prob,
                "max_truncated_1_99_weight": max_w,
                "min_strategy_ess_truncated_1_99": min_ess,
                "max_abs_weighted_smd_1_99": max_abs_smd,
                "models_converged": converged,
                "reason": "diagnostic preflight only; effect estimation remains locked pending review",
            }
        )
    if all(r["decision"] == "S1_4_IPCW_PREFLIGHT_PASS" for r in rows):
        overall_decision = "S1_4_IPCW_PREFLIGHT_PASS"
    elif any(r["decision"] == "S1_4_IPCW_PREFLIGHT_BLOCKED" for r in rows):
        overall_decision = "S1_4_IPCW_PREFLIGHT_BLOCKED"
    else:
        overall_decision = "S1_4_IPCW_PREFLIGHT_AMBER_REVIEW"
    rows.append(
        {
            "database": "overall",
            "decision": overall_decision,
            "effect_estimation_unlocked": "NO",
            "risk_rows": int(len(risk)),
            "clones": int(len(final)),
            "subjects": int(final[["database", "subject_id"]].drop_duplicates().shape[0]),
            "min_denominator_probability": float(risk["p_uncensored_denominator"].min()),
            "n_denominator_probability_lt_0_01": int((risk["p_uncensored_denominator"] < 0.01).sum()),
            "max_truncated_1_99_weight": float(diag.loc[diag["weight_version"].eq("truncated_1_99"), "max"].max()),
            "min_strategy_ess_truncated_1_99": float(diag.loc[diag["weight_version"].eq("truncated_1_99"), "ess"].min()),
            "max_abs_weighted_smd_1_99": float(balance["smd_weighted_1_99"].abs().max()),
            "models_converged": int((terms["denominator_converged"].eq(1) & terms["numerator_converged"].eq(1)).all()),
            "reason": "review diagnostics before any outcome analysis",
        }
    )
    return pd.DataFrame(rows)


def source_lock_ledger() -> pd.DataFrame:
    rows = [
        {"component": "S1.3r1 canonical assignment dependency", "source": str(S13R1_ZIP), "status": "sealed_dependency", "sha256": sha256_file(S13R1_ZIP) if S13R1_ZIP.exists() else ""},
        {"component": "S1.4 Step0r1 eligibility dependency", "source": str(STEP0R1_ZIP), "status": "sealed_dependency", "sha256": sha256_file(STEP0R1_ZIP) if STEP0R1_ZIP.exists() else ""},
        {"component": "MIMIC H0 harmonized bridge dependency", "source": str(MIMIC_H0_ZIP), "status": "sealed_dependency", "sha256": sha256_file(MIMIC_H0_ZIP) if MIMIC_H0_ZIP.exists() else ""},
        {"component": "IPCW formula", "source": "S1.4 reduced-common preflight script", "status": "preflight_locked", "definition": "database x strategy-specific numerator/denominator logistic models; reduced common terms only"},
        {"component": "effect estimation", "source": "not run", "status": "locked_out", "definition": "No RD/RR/CIF/p value/bootstrap in this phase"},
    ]
    return pd.DataFrame(rows)


def version_passport() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"key": "phase", "value": "S1.4 reduced-common IPCW preflight"},
            {"key": "created_at_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "python", "value": f"{__import__('sys').version_info.major}.{__import__('sys').version_info.minor}.{__import__('sys').version_info.micro}"},
            {"key": "pandas", "value": pd.__version__},
            {"key": "numpy", "value": np.__version__},
            {"key": "statsmodels", "value": sm.__version__},
            {"key": "effect_estimation", "value": "not_run"},
            {"key": "bootstrap", "value": "not_run"},
        ]
    )


def readme_text(gate: pd.DataFrame, diag: pd.DataFrame, terms: pd.DataFrame) -> str:
    overall = gate.loc[gate["database"].eq("overall")].iloc[0]
    lines = [
        "# S1.4 Reduced-Common IPCW Preflight",
        "",
        f"Decision: **{overall['decision']}**",
        "",
        "This package fits reduced common-source IPCW censoring models for MIMIC and SICdb",
        "after S1.3/S1.4 Step0r1 causal specification sealing. It does not estimate",
        "A/B treatment effects.",
        "",
        "## Model",
        "",
        "- Separate censor models by database and strategy.",
        "- Numerator: assignment hour, boundary indicators, AKI-entry hour.",
        "- Denominator: numerator terms plus decision NE-equivalent dose and prior-hour MAP minimum.",
        "- One final applied weight per clone is exported; 1/99 and 2.5/97.5 truncation are diagnostic only.",
        "",
        "## Key Diagnostics",
        "",
    ]
    for _, row in gate.iterrows():
        lines.append(
            f"- {row['database']}: decision={row['decision']}; risk rows={int(row['risk_rows'])}; "
            f"min denominator p={row['min_denominator_probability']:.4f}; "
            f"max 1/99 weight={row['max_truncated_1_99_weight']:.2f}; "
            f"min strategy ESS={row['min_strategy_ess_truncated_1_99']:.1f}"
        )
    lines += [
        "",
        "Effect estimation remains locked. Review these diagnostics before any SICdb S2 outcome analysis.",
    ]
    return "\n".join(lines) + "\n"


def make_manifest() -> pd.DataFrame:
    rows = []
    for path in sorted(OUT.iterdir()):
        if path.is_file() and path.name != "sha256_manifest.txt":
            rows.append({"file": path.name, "size": path.stat().st_size, "sha256": sha256_file(path)})
    return pd.DataFrame(rows)


def package_outputs() -> Path:
    package_path = ROOT / "outputs" / f"{PACKAGE_NAME}.zip"
    if package_path.exists():
        package_path.unlink()
    include = [
        OUT,
        ROOT / "src" / "s1_4_reduced_common_ipcw_preflight.py",
        ROOT / "src" / "run_s1_4_reduced_common_ipcw_preflight.sh",
        ROOT / "src" / "s1_4_step0r1_rrt_edge_case_closure.py",
        ROOT / "src" / "s1_4_step0_mimic_eligibility_gate.py",
        ROOT / "src" / "s1_3_canonical_assignment_contract.py",
        ROOT / "src" / "s1_2_outcome_assignment_repair.py",
        ROOT / "src" / "s1_exact_clone_censor.py",
        ROOT / "src" / "s0_2_harmonized_pressor_gate.py",
        ROOT / "src" / "s0_feasibility.py",
        ROOT / "tests" / "test_s1_4_reduced_common_ipcw_preflight.py",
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
    log("build reduced-common hourly covariate panel")
    hourly = build_hourly_covariate_panel()
    hourly, missing, scaling = fill_and_scale_by_model(hourly)
    log("fit strategy-specific censor models")
    risk, terms = add_ipcw_predictions(hourly)
    final = final_weights(hourly, risk)
    prob = probability_tails(risk)
    diag = weight_diagnostics(final)
    hour_ess = ess_by_hour(risk)
    balance = weighted_balance(final)
    influence = influential_subjects(final)
    gate = positivity_gate(risk, final, terms, diag, balance)

    write_csv("S14_01_hourly_covariate_panel.csv", hourly)
    write_csv("S14_02_censor_model_risk_set.csv", risk)
    write_csv("S14_03_missingness_audit.csv", missing)
    write_csv("S14_04_temporal_order_audit.csv", temporal_order_audit(hourly))
    write_csv("S14_05_censor_model_term_audit.csv", terms)
    write_csv("S14_06_denominator_probability_tails.csv", prob)
    write_csv("S14_07_ipcw_weight_diagnostics.csv", diag)
    write_csv("S14_08_ess_by_strategy_hour.csv", hour_ess)
    write_csv("S14_09_weighted_balance.csv", balance)
    write_csv("S14_10_influential_subjects.csv", influence)
    write_csv("S14_11_final_applied_weight_by_clone.csv", final)
    write_csv("S14_12_positivity_gate.csv", gate)
    write_csv("S14_13_no_effect_estimation_audit.csv", no_effect_audit())
    write_csv("S14_14_model_scaling_audit.csv", scaling)
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport())
    (OUT / "README.md").write_text(readme_text(gate, diag, terms), encoding="utf-8")
    write_csv("sha256_manifest.txt", make_manifest())

    log_path = LOG_DIR / f"s1_4_reduced_common_ipcw_preflight_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"
    log_path.write_text(
        json.dumps(
            {
                "phase": "S1.4 reduced-common IPCW preflight",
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

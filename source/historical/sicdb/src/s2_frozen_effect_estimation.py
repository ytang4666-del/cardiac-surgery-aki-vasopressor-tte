#!/usr/bin/env python3
"""S2 frozen primary effect estimation and harmonized replication.

This phase consumes the sealed S1.3r1 causal assignment/outcome contract and
the sealed S1.4r3 IPCW model specification. It estimates the frozen primary
weighted competing-risk cumulative incidence and prespecified sensitivities.

No S1 source files are modified here.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import shutil
import sys
import zipfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "phaseS2_frozen_effect_estimation"
LOG_DIR = ROOT / "logs"
REVIEW_DIR = Path("/example/local/Documents/mimic_cabg_aki_project/output/review_packages")

S13_OUT = ROOT / "outputs" / "phaseS1_3r1_terminal_truncation_repair"
S14_OUT = ROOT / "outputs" / "phaseS1_4r3_final_ipcw_seal"

SECONDS_PER_HOUR = 3600.0
HORIZON_HOURS = 168.0
HORIZON_SECONDS = HORIZON_HOURS * SECONDS_PER_HOUR
PRIMARY_C = 0.25
PRIMARY_SEED = 20260927
PRIMARY_BOOTSTRAP_TARGET = 1000
MAX_BOOTSTRAP_ATTEMPTS = 1500
ENDPOINT_COMMON = "SCr KDIGO stage2/3 OR new CRRT within T0+7d"
PACKAGE_NAME = "csa_aki_deresus_s2_frozen_effect_estimation_20260927"

STRATEGY_A = "A_deintensification"
STRATEGY_B = "B_maintenance"

EXACT_STATE_TERMS = [
    "state_grace_end_boundary",
    "state_risk_h0",
    "state_risk_h1",
    "state_risk_h2",
    "state_risk_h3",
    "state_risk_h4",
    "state_risk_h5",
    "state_staged_h3_boundary",
    "state_staged_h4_boundary",
    "state_staged_h5_boundary",
]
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
NUMERATOR_TERMS = EXACT_STATE_TERMS + ["decision_hour_after_aki_z"]
DENOMINATOR_COMMON_TERMS = NUMERATOR_TERMS + [
    "decision_neq_z",
    "prior_map_min_z",
    "prior_map_min_missing",
    "lagged_neq_ratio_missing",
] + LAGGED_NEQ_BASIS_TERMS


@dataclass(frozen=True)
class AnalysisConfig:
    analysis: str
    ridge_c: float = PRIMARY_C
    truncation: str = "1_99"
    database: str | None = None
    endpoint: str = "common"
    first_trial_only: bool = False
    omitted_subject: str | None = None
    bootstrap: bool = False
    bootstrap_target: int = PRIMARY_BOOTSTRAP_TARGET
    max_attempts: int = MAX_BOOTSTRAP_ATTEMPTS
    seed: int = PRIMARY_SEED


def log(msg: str) -> None:
    print(f"[S2] {msg}", flush=True)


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


def read_csv(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path)


def quantile(values: pd.Series | np.ndarray, q: float, weights: pd.Series | np.ndarray | None = None) -> float:
    x = np.asarray(values, dtype=float)
    mask = np.isfinite(x)
    if weights is None:
        if not mask.any():
            return float("nan")
        return float(np.quantile(x[mask], q))
    w = np.asarray(weights, dtype=float)
    mask &= np.isfinite(w) & (w > 0)
    if not mask.any():
        return float("nan")
    x = x[mask]
    w = w[mask]
    order = np.argsort(x)
    x = x[order]
    w = w[order]
    cdf = np.cumsum(w) / np.sum(w)
    return float(x[np.searchsorted(cdf, q, side="left")])


def ess(weights: pd.Series | np.ndarray) -> float:
    w = np.asarray(weights, dtype=float)
    w = w[np.isfinite(w) & (w > 0)]
    if len(w) == 0:
        return float("nan")
    denom = float(np.sum(w * w))
    return float((np.sum(w) ** 2) / denom) if denom else float("nan")


def active_model_terms(df: pd.DataFrame, terms: list[str], fit_weight: pd.Series | None = None) -> tuple[list[str], list[str]]:
    active: list[str] = []
    omitted: list[str] = []
    if fit_weight is not None:
        eligible = pd.to_numeric(fit_weight, errors="coerce").fillna(0.0).to_numpy() > 0
    else:
        eligible = np.repeat(True, len(df))
    seen: dict[tuple[float, ...], str] = {}
    for term in terms:
        vals = pd.to_numeric(df[term], errors="coerce").fillna(0.0).astype(float).to_numpy()
        vals_fit = vals[eligible]
        if len(vals_fit) == 0 or len(np.unique(np.round(vals_fit, 12))) <= 1:
            omitted.append(f"{term}:constant")
            continue
        key = tuple(np.round(vals_fit, 12))
        if key in seen:
            omitted.append(f"{term}:duplicate_of_{seen[key]}")
            continue
        active.append(term)
        seen[key] = term
    return active, omitted


def fit_logistic_weighted(
    df: pd.DataFrame,
    y: pd.Series,
    terms: list[str],
    c_value: float,
    sample_weight: pd.Series | None,
) -> tuple[np.ndarray, str, int, str, list[str], list[str]]:
    if sample_weight is None:
        sw = np.ones(len(df), dtype=float)
    else:
        sw = pd.to_numeric(sample_weight, errors="coerce").fillna(0.0).astype(float).to_numpy()
    terms_active, omitted = active_model_terms(df, terms, pd.Series(sw, index=df.index))
    y_arr = y.astype(int).to_numpy()
    fit_mask = sw > 0
    if not fit_mask.any():
        return np.repeat(np.nan, len(df)), "failed_no_positive_sample_weight", 0, "no sampled risk rows", terms_active, omitted
    y_fit = y_arr[fit_mask]
    if len(np.unique(y_fit)) < 2:
        p = float(np.clip(np.average(y_fit, weights=sw[fit_mask]), 1e-6, 1 - 1e-6))
        return np.repeat(p, len(df)), "constant_probability_no_outcome_variation", 1, "uncensored outcome has one level", terms_active, omitted
    if not terms_active:
        p = float(np.clip(np.average(y_fit, weights=sw[fit_mask]), 1e-6, 1 - 1e-6))
        return np.repeat(p, len(df)), "intercept_only_weighted_probability", 1, "all terms omitted", terms_active, omitted
    x = df[terms_active].astype(float).to_numpy()
    try:
        clf = LogisticRegression(penalty="l2", C=c_value, solver="liblinear", max_iter=4000)
        clf.fit(x[fit_mask], y_fit, sample_weight=sw[fit_mask])
        pred = np.clip(clf.predict_proba(x)[:, 1], 1e-6, 1 - 1e-6)
        converged = int(clf.n_iter_[0] < clf.max_iter)
        return pred, f"sklearn_logistic_l2_C_{c_value:g}_weighted", converged, "", terms_active, omitted
    except Exception as exc:  # noqa: BLE001 - failures are recorded by bootstrap.
        return np.repeat(np.nan, len(df)), "fit_failed", 0, str(exc), terms_active, omitted


def load_inputs() -> dict[str, pd.DataFrame]:
    mimic_panel = read_csv(S13_OUT / "S13_03_canonical_assignment_panel_mimic.csv")
    sicdb_panel = read_csv(S13_OUT / "S13_04_canonical_assignment_panel_sicdb.csv")
    assignment = pd.concat([mimic_panel, sicdb_panel], ignore_index=True, sort=False)
    clones = read_csv(S13_OUT / "S13_16_clone_outcome_dataset.csv")
    hourly = read_csv(S14_OUT / "S14r3_01_dynamic_covariate_panel.csv")
    risk = read_csv(S14_OUT / "S14r3_02_censor_model_risk_set.csv")
    final = read_csv(S14_OUT / "S14r3_13_final_applied_weight_by_clone.csv")
    weak = read_csv(S14_OUT / "S14r3_16_empirical_lagged_neq_positivity.csv")
    return {
        "assignment": assignment,
        "clones": clones,
        "hourly": hourly,
        "risk": risk,
        "final": final,
        "weak": weak,
    }


def normalize_subject_id(df: pd.DataFrame) -> pd.Series:
    return df["database"].astype(str) + "::" + df["subject_id"].astype(str)


def make_common_or_broader_outcomes(clones: pd.DataFrame, endpoint: str) -> pd.DataFrame:
    out = clones.copy()
    for col in [
        "decision_time",
        "renal_event_time",
        "death_time",
        "alive_discharge_time",
        "administrative_end_time",
        "common_safety_time",
        "terminal_time",
        "assignment_stop_time",
        "mimic_first_stage2plus_time_7d",
        "mimic_first_new_crrt_time_7d_common",
        "mimic_first_any_rrt_time_7d_sensitivity",
    ]:
        if col in out.columns:
            out[col] = pd.to_numeric(out[col], errors="coerce")
    if endpoint == "mimic_any_rrt":
        is_mimic = out["database"].eq("MIMIC")
        stage = out["mimic_first_stage2plus_time_7d"]
        any_rrt = out["mimic_first_any_rrt_time_7d_sensitivity"]
        out.loc[is_mimic, "renal_event_time"] = np.nanmin(
            np.vstack(
                [
                    stage.loc[is_mimic].fillna(np.inf).to_numpy(),
                    any_rrt.loc[is_mimic].fillna(np.inf).to_numpy(),
                ]
            ),
            axis=0,
        )
        out.loc[is_mimic & np.isinf(out["renal_event_time"]), "renal_event_time"] = np.nan
        out.loc[is_mimic, "terminal_time"] = out.loc[is_mimic].apply(first_outcome_time, axis=1)
        out.loc[is_mimic, "terminal_reason"] = out.loc[is_mimic].apply(first_outcome_reason, axis=1)
    return out


def first_outcome_time(row: pd.Series) -> float:
    candidates = []
    artificial_status = str(row.get("assignment_status")).startswith("artificial")
    artificial_flag = bool(row.get("artificial_censor", 0) == 1)
    if (artificial_status or artificial_flag) and pd.notna(row.get("assignment_stop_time")):
        candidates.append((float(row.get("assignment_stop_time")), "artificial_censor"))
    for reason, col in [
        ("renal_progression", "renal_event_time"),
        ("death", "death_time"),
        ("alive_discharge", "alive_discharge_time"),
        ("administrative_end", "administrative_end_time"),
    ]:
        value = row.get(col)
        if pd.notna(value):
            candidates.append((float(value), reason))
    if not candidates:
        return float(row.get("decision_time", 0.0) + HORIZON_HOURS)
    return min(candidates, key=lambda x: (x[0], x[1]))[0]


def first_outcome_reason(row: pd.Series) -> str:
    candidates = []
    artificial_status = str(row.get("assignment_status")).startswith("artificial")
    artificial_flag = bool(row.get("artificial_censor", 0) == 1)
    if (artificial_status or artificial_flag) and pd.notna(row.get("assignment_stop_time")):
        candidates.append((float(row.get("assignment_stop_time")), "artificial_censor"))
    for reason, col in [
        ("renal_progression", "renal_event_time"),
        ("death", "death_time"),
        ("alive_discharge", "alive_discharge_time"),
        ("administrative_end", "administrative_end_time"),
    ]:
        value = row.get(col)
        if pd.notna(value):
            candidates.append((float(value), reason))
    if not candidates:
        return "administrative_end"
    return min(candidates, key=lambda x: (x[0], x[1]))[1]


def refit_ipcw(
    hourly: pd.DataFrame,
    sample_counts: pd.Series | None = None,
    c_value: float = PRIMARY_C,
    truncation: str = "1_99",
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    hourly = hourly.copy()
    hourly["global_subject_id"] = normalize_subject_id(hourly)
    if sample_counts is None:
        hourly["bootstrap_weight"] = 1.0
    else:
        hourly["bootstrap_weight"] = hourly["global_subject_id"].map(sample_counts).fillna(0.0).astype(float)

    risk = hourly.loc[hourly["risk_set_included"].eq(1)].copy()
    pred_frames = []
    fit_rows = []
    for (database, strategy), df in risk.groupby(["database", "strategy"], sort=True):
        numerator_base = NUMERATOR_TERMS.copy()
        denominator = DENOMINATOR_COMMON_TERMS.copy()
        if strategy == STRATEGY_A:
            denominator += A_STATE_INTERACTION_TERMS
        sw = df["bootstrap_weight"]
        y = df["uncensored"].astype(int)
        p_num, num_method, num_conv, num_warn, num_terms, num_omit = fit_logistic_weighted(
            df, y, numerator_base, c_value, sw
        )
        p_den, den_method, den_conv, den_warn, den_terms, den_omit = fit_logistic_weighted(
            df, y, denominator, c_value, sw
        )
        if np.isnan(p_den).any() or np.isnan(p_num).any():
            raise RuntimeError(f"IPCW fit failed for {database}/{strategy}: {den_warn or num_warn}")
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
                "ridge_C": c_value,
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
    risk["previous_cumulative_stabilized_ipcw"] = (
        risk.groupby(["database", "clone_id"])["cumulative_stabilized_ipcw"].shift(1).fillna(1.0)
    )
    risk["previous_cumulative_unstabilized_ipcw"] = (
        risk.groupby(["database", "clone_id"])["cumulative_unstabilized_ipcw"].shift(1).fillna(1.0)
    )
    final = final_weights_from_risk(hourly, risk, truncation=truncation)
    return risk, final, pd.DataFrame(fit_rows)


def final_weights_from_risk(hourly: pd.DataFrame, risk: pd.DataFrame, truncation: str) -> pd.DataFrame:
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
            "bootstrap_weight",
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
    final = apply_truncation(final, truncation, sample_weight_col="bootstrap_weight")
    return final


def apply_truncation(final: pd.DataFrame, truncation: str, sample_weight_col: str = "bootstrap_weight") -> pd.DataFrame:
    final = final.copy()
    final["final_stabilized_ipcw_truncated_1_99"] = final["final_stabilized_ipcw_untruncated"]
    final["final_stabilized_ipcw_truncated_2_5_97_5"] = final["final_stabilized_ipcw_untruncated"]
    final["truncation_scope"] = "database_strategy_specific"
    for (database, strategy), idx in final.groupby(["database", "strategy"]).groups.items():
        w = final.loc[idx, "final_stabilized_ipcw_untruncated"].astype(float)
        sw = final.loc[idx, sample_weight_col].astype(float) if sample_weight_col in final.columns else None
        if truncation == "none":
            lo, hi = float(w.min()), float(w.max())
            lo2, hi2 = lo, hi
        else:
            lo, hi = quantile(w, 0.01, sw), quantile(w, 0.99, sw)
            lo2, hi2 = quantile(w, 0.025, sw), quantile(w, 0.975, sw)
        final.loc[idx, "final_stabilized_ipcw_truncated_1_99"] = w.clip(lower=lo, upper=hi)
        final.loc[idx, "final_stabilized_ipcw_truncated_2_5_97_5"] = w.clip(lower=lo2, upper=hi2)
        final.loc[idx, "trunc_1_99_lower"] = lo
        final.loc[idx, "trunc_1_99_upper"] = hi
        final.loc[idx, "trunc_2_5_97_5_lower"] = lo2
        final.loc[idx, "trunc_2_5_97_5_upper"] = hi2
    return final


def subset_to_config(
    hourly: pd.DataFrame,
    clones: pd.DataFrame,
    config: AnalysisConfig,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    h = hourly.copy()
    c = clones.copy()
    if config.database:
        h = h[h["database"].eq(config.database)].copy()
        c = c[c["database"].eq(config.database)].copy()
    if config.omitted_subject is not None:
        h = h[~normalize_subject_id(h).eq(config.omitted_subject)].copy()
        c = c[~(c["database"].astype(str) + "::" + c["PatientID"].astype(str)).eq(config.omitted_subject)].copy()
    if config.first_trial_only:
        trial_order = (
            c[["database", "trial_id", "PatientID", "decision_time"]]
            .drop_duplicates()
            .sort_values(["database", "PatientID", "decision_time", "trial_id"])
        )
        first_trials = set(trial_order.groupby(["database", "PatientID"], as_index=False).first()["trial_id"].astype(str))
        h = h[h["trial_id"].astype(str).isin(first_trials)].copy()
        c = c[c["trial_id"].astype(str).isin(first_trials)].copy()
    return h, c


def get_weight_column(truncation: str) -> str:
    if truncation == "none":
        return "final_stabilized_ipcw_untruncated"
    if truncation == "2_5_97_5":
        return "final_stabilized_ipcw_truncated_2_5_97_5"
    return "final_stabilized_ipcw_truncated_1_99"


def canonical_event_cause(terminal_reason: object) -> str:
    if terminal_reason is None or (isinstance(terminal_reason, float) and math.isnan(terminal_reason)):
        return "none"
    reason = str(terminal_reason)
    mapping = {
        "renal_progression": "renal",
        "death": "death",
        "death_competing": "death",
        "alive_discharge": "alive_discharge",
        "alive_discharge_competing": "alive_discharge",
        "administrative_end": "none",
        "artificial_censor": "censor",
        "artificial_censored": "censor",
    }
    return mapping.get(reason, "none")


def canonical_event_cause_series(series: pd.Series) -> pd.Series:
    return series.map(canonical_event_cause)


def build_person_time(
    assignment: pd.DataFrame,
    risk: pd.DataFrame,
    final: pd.DataFrame,
    clones: pd.DataFrame,
    database: str,
    weight_col: str,
    sample_counts: pd.Series | None = None,
) -> pd.DataFrame:
    assn = assignment[assignment["database"].eq(database)].copy()
    c = clones[clones["database"].eq(database)].copy()
    f = final[final["database"].eq(database)].copy()
    r = risk[risk["database"].eq(database)].copy()
    c["global_subject_id"] = c["database"].astype(str) + "::" + c["PatientID"].astype(str)
    if sample_counts is None:
        c["copy_weight"] = 1.0
    else:
        c["copy_weight"] = c["global_subject_id"].map(sample_counts).fillna(0.0).astype(float)
    c = c[c["copy_weight"].gt(0)].copy()
    if c.empty:
        return pd.DataFrame()
    clone_cols = [
        "database",
        "trial_id",
        "clone_id",
        "strategy",
        "decision_time",
        "terminal_time",
        "terminal_reason",
        "assignment_stop_time",
        "assignment_status",
        "copy_weight",
    ]
    clone_info = c[clone_cols].copy()
    clone_info["terminal_time"] = clone_info["terminal_time"].fillna(clone_info["decision_time"] + HORIZON_SECONDS)
    clone_info["assignment_stop_time"] = clone_info["assignment_stop_time"].fillna(
        np.minimum(clone_info["terminal_time"], clone_info["decision_time"] + 6 * SECONDS_PER_HOUR)
    )
    clone_info["terminal_rel"] = ((clone_info["terminal_time"] - clone_info["decision_time"]) / SECONDS_PER_HOUR).clip(
        lower=0.0, upper=HORIZON_HOURS
    )
    clone_info["assignment_stop_rel"] = (
        (clone_info["assignment_stop_time"] - clone_info["decision_time"]) / SECONDS_PER_HOUR
    ).clip(lower=0.0, upper=HORIZON_HOURS)

    key_cols = ["database", "clone_id", "row_start", "row_type", "row_type_order"]
    r_weights = r[
        key_cols
        + [
            "previous_cumulative_stabilized_ipcw",
            "cumulative_stabilized_ipcw",
        ]
    ].copy()
    rows = assn.merge(
        clone_info,
        on=["database", "trial_id", "clone_id", "strategy", "decision_time"],
        how="inner",
        suffixes=("_assignment", ""),
    )
    rows = rows.merge(r_weights, on=key_cols, how="left")
    rows = rows.sort_values(["clone_id", "row_start", "row_type_order"]).copy()
    rows["risk_cum_after"] = rows["cumulative_stabilized_ipcw"]
    rows["last_risk_cum_before"] = rows.groupby("clone_id")["risk_cum_after"].ffill().groupby(rows["clone_id"]).shift(1)
    rows["last_risk_cum_before"] = rows["last_risk_cum_before"].fillna(1.0)
    rows["weight_base"] = rows["previous_cumulative_stabilized_ipcw"].fillna(rows["last_risk_cum_before"])
    rows["start"] = ((rows["row_start"] - rows["decision_time"]) / SECONDS_PER_HOUR).clip(lower=0.0)
    rows["end"] = ((rows["row_end"] - rows["decision_time"]) / SECONDS_PER_HOUR)
    rows["end"] = np.minimum(np.minimum(np.minimum(rows["end"], rows["terminal_rel"]), rows["assignment_stop_rel"]), HORIZON_HOURS)
    rows = rows[rows["end"] > rows["start"] + 1e-12].copy()
    rows["event_cause"] = np.where(
        np.isclose(rows["end"], rows["terminal_rel"], atol=1e-8),
        canonical_event_cause_series(rows["terminal_reason"]),
        "none",
    )
    rows["weight"] = rows["weight_base"].astype(float) * rows["copy_weight"].astype(float)
    assignment_segments = rows[
        [
            "database",
            "trial_id",
            "clone_id",
            "strategy",
            "copy_weight",
            "start",
            "end",
            "event_cause",
            "weight",
        ]
    ].rename(columns={"copy_weight": "subject_instance_weight"})
    assignment_segments["segment_type"] = "assignment"

    f = f.merge(clone_info[["database", "clone_id", "copy_weight", "assignment_stop_rel", "terminal_rel", "terminal_reason", "assignment_status"]], on=["database", "clone_id"], how="inner")
    post = f[(f["terminal_rel"] > f["assignment_stop_rel"] + 1e-9) & (~f["assignment_status"].eq("artificial_censor"))].copy()
    if not post.empty:
        post["start"] = post["assignment_stop_rel"]
        post["end"] = post["terminal_rel"]
        post["event_cause"] = canonical_event_cause_series(post["terminal_reason"])
        post["weight"] = post[weight_col].astype(float) * post["copy_weight"].astype(float)
        post_segments = post[
            [
                "database",
                "trial_id",
                "clone_id",
                "strategy",
                "copy_weight",
                "start",
                "end",
                "event_cause",
                "weight",
            ]
        ].rename(columns={"copy_weight": "subject_instance_weight"})
        post_segments["segment_type"] = "post_assignment"
        return pd.concat([assignment_segments, post_segments], ignore_index=True, sort=False)
    return assignment_segments.reset_index(drop=True)


def event_cause_for_segment(start: float, end: float, terminal_rel: float, terminal_reason: str) -> str:
    if abs(end - terminal_rel) > 1e-8:
        return "none"
    return canonical_event_cause(terminal_reason)


def weighted_aj(segments: pd.DataFrame, strategy: str, horizon: float = HORIZON_HOURS) -> tuple[float, pd.DataFrame]:
    df = segments[segments["strategy"].eq(strategy)].copy()
    if df.empty:
        return float("nan"), pd.DataFrame()
    event_times = sorted(
        t
        for t in df.loc[df["event_cause"].isin(["renal", "death", "alive_discharge"]), "end"].astype(float).unique()
        if np.isfinite(t) and 0 <= t <= horizon
    )
    surv = 1.0
    cif_renal = 0.0
    cif_death = 0.0
    cif_discharge = 0.0
    rows = [
        {
            "time_hours": 0.0,
            "strategy": strategy,
            "survival": surv,
            "renal_cif": 0.0,
            "death_cif": 0.0,
            "alive_discharge_cif": 0.0,
            "total_probability": 1.0,
            "risk_weight": float(df["weight"].sum()),
        }
    ]
    for t in event_times:
        if t <= 1e-12:
            risk_mask = (df["start"] <= t + 1e-12) & (df["end"] >= t - 1e-12)
        else:
            risk_mask = (df["start"] < t - 1e-12) & (df["end"] >= t - 1e-12)
        risk = float(df.loc[risk_mask, "weight"].sum())
        if risk <= 0:
            continue
        renal = float(df.loc[(df["event_cause"].eq("renal")) & np.isclose(df["end"], t), "weight"].sum())
        death = float(df.loc[(df["event_cause"].eq("death")) & np.isclose(df["end"], t), "weight"].sum())
        discharge = float(df.loc[(df["event_cause"].eq("alive_discharge")) & np.isclose(df["end"], t), "weight"].sum())
        cif_renal += surv * (renal / risk)
        cif_death += surv * (death / risk)
        cif_discharge += surv * (discharge / risk)
        surv *= max(0.0, 1.0 - (renal + death + discharge) / risk)
        rows.append(
            {
                "time_hours": float(t),
                "strategy": strategy,
                "survival": surv,
                "renal_cif": cif_renal,
                "death_cif": cif_death,
                "alive_discharge_cif": cif_discharge,
                "total_probability": surv + cif_renal + cif_death + cif_discharge,
                "risk_weight": risk,
                "renal_event_weight": renal,
                "death_weight": death,
                "alive_discharge_weight": discharge,
            }
        )
    if not rows or rows[-1]["time_hours"] < horizon:
        risk_at_horizon = float(df.loc[(df["start"] < horizon + 1e-9) & (df["end"] >= horizon - 1e-9), "weight"].sum())
        rows.append(
            {
                "time_hours": horizon,
                "strategy": strategy,
                "survival": surv,
                "renal_cif": cif_renal,
                "death_cif": cif_death,
                "alive_discharge_cif": cif_discharge,
                "total_probability": surv + cif_renal + cif_death + cif_discharge,
                "risk_weight": risk_at_horizon,
                "renal_event_weight": 0.0,
                "death_weight": 0.0,
                "alive_discharge_weight": 0.0,
            }
        )
    curve = pd.DataFrame(rows).drop_duplicates(["time_hours", "strategy"], keep="last")
    return float(cif_renal), curve


def aj_riskset_duplicate_audit(segments: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (database, strategy), df in segments.groupby(["database", "strategy"], sort=True):
        event_times = sorted(
            t
            for t in df.loc[df["event_cause"].isin(["renal", "death", "alive_discharge"]), "end"].astype(float).unique()
            if np.isfinite(t)
        )
        duplicate_event_times = 0
        max_segments = 0
        max_risk_weight = 0.0
        for t in event_times:
            if t <= 1e-12:
                risk_mask = (df["start"] <= t + 1e-12) & (df["end"] >= t - 1e-12)
            else:
                risk_mask = (df["start"] < t - 1e-12) & (df["end"] >= t - 1e-12)
            risk = df.loc[risk_mask]
            if risk.empty:
                continue
            counts = risk.groupby("clone_id").size()
            local_max = int(counts.max())
            max_segments = max(max_segments, local_max)
            max_risk_weight = max(max_risk_weight, float(risk["weight"].sum()))
            if local_max > 1:
                duplicate_event_times += 1
        rows.append(
            {
                "database": database,
                "strategy": strategy,
                "event_times": int(len(event_times)),
                "duplicate_event_times": int(duplicate_event_times),
                "max_segments_per_clone_at_event_time": int(max_segments),
                "max_risk_weight": max_risk_weight,
                "risk_set_convention": "left_continuous_start_strict_end_inclusive",
            }
        )
    return pd.DataFrame(rows)


def aj_probability_closure_audit(curve: pd.DataFrame) -> pd.DataFrame:
    rows = []
    c = curve.copy()
    for col in ["renal_cif", "death_cif", "alive_discharge_cif", "survival"]:
        if col not in c.columns:
            c[col] = np.nan
    c["closure_total"] = c["renal_cif"] + c["death_cif"] + c["alive_discharge_cif"] + c["survival"]
    c["closure_error"] = (c["closure_total"] - 1.0).abs()
    group_cols = ["database", "strategy"]
    if "analysis" in c.columns:
        group_cols = ["analysis"] + group_cols
    for keys, group in c.groupby(group_cols, dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        rec = dict(zip(group_cols, keys))
        max_error = float(group["closure_error"].max())
        rec.update(
            {
                "rows": int(len(group)),
                "max_abs_closure_error": max_error,
                "pass": bool(max_error < 1e-8),
            }
        )
        rows.append(rec)
    return pd.DataFrame(rows)


def competing_event_cause_reconciliation(clones: pd.DataFrame, segments: pd.DataFrame, curve: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (database, strategy), source in clones.groupby(["database", "strategy"], sort=True):
        seg = segments[(segments["database"].eq(database)) & (segments["strategy"].eq(strategy))]
        cur = curve[(curve["database"].eq(database)) & (curve["strategy"].eq(strategy))]
        reasons = source["terminal_reason"].astype(str)
        rows.append(
            {
                "database": database,
                "strategy": strategy,
                "source_clones": int(len(source)),
                "source_renal_progression_clones": int(reasons.eq("renal_progression").sum()),
                "source_death_competing_clones": int(reasons.eq("death_competing").sum()),
                "source_death_bare_clones": int(reasons.eq("death").sum()),
                "source_alive_discharge_competing_clones": int(reasons.eq("alive_discharge_competing").sum()),
                "source_alive_discharge_bare_clones": int(reasons.eq("alive_discharge").sum()),
                "segment_renal_event_rows": int(seg["event_cause"].eq("renal").sum()),
                "segment_death_event_rows": int(seg["event_cause"].eq("death").sum()),
                "segment_alive_discharge_event_rows": int(seg["event_cause"].eq("alive_discharge").sum()),
                "aj_renal_weight_sum": float(cur["renal_event_weight"].sum(skipna=True)) if "renal_event_weight" in cur else 0.0,
                "aj_death_weight_sum": float(cur["death_weight"].sum(skipna=True)) if "death_weight" in cur else 0.0,
                "aj_alive_discharge_weight_sum": float(cur["alive_discharge_weight"].sum(skipna=True)) if "alive_discharge_weight" in cur else 0.0,
                "death_source_to_aj_pass": bool(
                    (reasons.isin(["death", "death_competing"]).sum() == 0)
                    or (float(cur["death_weight"].sum(skipna=True)) > 0.0)
                ),
                "alive_discharge_source_to_aj_pass": bool(
                    (reasons.isin(["alive_discharge", "alive_discharge_competing"]).sum() == 0)
                    or (float(cur["alive_discharge_weight"].sum(skipna=True)) > 0.0)
                ),
            }
        )
    return pd.DataFrame(rows)


def estimate_database(
    assignment: pd.DataFrame,
    risk: pd.DataFrame,
    final: pd.DataFrame,
    clones: pd.DataFrame,
    database: str,
    truncation: str,
    sample_counts: pd.Series | None = None,
) -> tuple[dict[str, float], pd.DataFrame, pd.DataFrame]:
    weight_col = get_weight_column(truncation)
    segments = build_person_time(assignment, risk, final, clones, database, weight_col, sample_counts)
    if segments.empty:
        raise RuntimeError(f"No person-time segments for {database}")
    risk_a, curve_a = weighted_aj(segments, STRATEGY_A)
    risk_b, curve_b = weighted_aj(segments, STRATEGY_B)
    rr = risk_a / risk_b if risk_b and risk_b > 0 else np.nan
    est = {
        "database": database,
        "strategy_A_risk_7d": risk_a,
        "strategy_B_risk_7d": risk_b,
        "risk_difference": risk_a - risk_b,
        "risk_ratio": rr,
    }
    curve = pd.concat([curve_a, curve_b], ignore_index=True)
    return est, curve, segments


def run_point_analysis(
    inputs: dict[str, pd.DataFrame],
    config: AnalysisConfig,
    sample_counts: pd.Series | None = None,
    refit: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    clones = make_common_or_broader_outcomes(inputs["clones"], config.endpoint)
    hourly, clones = subset_to_config(inputs["hourly"], clones, config)
    assignment = inputs["assignment"]
    assignment = assignment[assignment["clone_id"].isin(set(clones["clone_id"]))].copy()
    if refit:
        risk, final, fit = refit_ipcw(hourly, sample_counts=sample_counts, c_value=config.ridge_c, truncation=config.truncation)
    else:
        risk = inputs["risk"].copy()
        final = inputs["final"].copy()
        risk = risk[risk["clone_id"].isin(set(clones["clone_id"]))].copy()
        final = final[final["clone_id"].isin(set(clones["clone_id"]))].copy()
        final["bootstrap_weight"] = 1.0
        final = apply_truncation(final, config.truncation, sample_weight_col="bootstrap_weight")
        fit = pd.DataFrame()
    if sample_counts is not None and not final.empty:
        final["global_subject_id"] = final["database"].astype(str) + "::" + final["subject_id"].astype(str)
        final["bootstrap_weight"] = final["global_subject_id"].map(sample_counts).fillna(0.0).astype(float)
        risk["global_subject_id"] = risk["database"].astype(str) + "::" + risk["subject_id"].astype(str)
        risk["bootstrap_weight"] = risk["global_subject_id"].map(sample_counts).fillna(0.0).astype(float)

    databases = sorted(clones["database"].unique())
    estimates = []
    curves = []
    segments_all = []
    for db in databases:
        if config.database and db != config.database:
            continue
        est, curve, segments = estimate_database(
            assignment=assignment,
            risk=risk,
            final=final,
            clones=clones,
            database=db,
            truncation=config.truncation,
            sample_counts=sample_counts,
        )
        estimates.append(est)
        curves.append(curve.assign(database=db, analysis=config.analysis))
        segments_all.append(segments.assign(analysis=config.analysis))
    return pd.DataFrame(estimates), pd.concat(curves, ignore_index=True), pd.concat(segments_all, ignore_index=True), final, fit


def subject_list_for_config(inputs: dict[str, pd.DataFrame], config: AnalysisConfig, database: str | None = None) -> list[str]:
    clones = make_common_or_broader_outcomes(inputs["clones"], config.endpoint)
    hourly, clones = subset_to_config(inputs["hourly"], clones, config)
    if database is not None:
        clones = clones[clones["database"].eq(database)].copy()
    ids = (clones["database"].astype(str) + "::" + clones["PatientID"].astype(str)).drop_duplicates().sort_values()
    return ids.tolist()


def bootstrap_analysis(inputs: dict[str, pd.DataFrame], config: AnalysisConfig) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(config.seed)
    clones = make_common_or_broader_outcomes(inputs["clones"], config.endpoint)
    _, clones = subset_to_config(inputs["hourly"], clones, config)
    databases = sorted(clones["database"].unique())
    valid_rows = []
    failure_rows = []
    for database in databases:
        subjects = subject_list_for_config(inputs, config, database=database)
        if not subjects:
            raise RuntimeError(f"No {database} subjects for bootstrap {config.analysis}")
        db_config = AnalysisConfig(
            analysis=config.analysis,
            ridge_c=config.ridge_c,
            truncation=config.truncation,
            database=database,
            endpoint=config.endpoint,
            first_trial_only=config.first_trial_only,
            omitted_subject=config.omitted_subject,
            bootstrap=config.bootstrap,
            bootstrap_target=config.bootstrap_target,
            max_attempts=config.max_attempts,
            seed=config.seed,
        )
        attempts = 0
        valid_count = 0
        while valid_count < config.bootstrap_target and attempts < config.max_attempts:
            attempts += 1
            sampled = rng.choice(subjects, size=len(subjects), replace=True)
            counts = pd.Series(sampled).value_counts().astype(float)
            try:
                est, _, _, final, fit = run_point_analysis(inputs, db_config, sample_counts=counts, refit=True)
                if est.empty or est[["strategy_A_risk_7d", "strategy_B_risk_7d", "risk_difference"]].isna().any().any():
                    raise RuntimeError("empty_or_nan_estimate")
                valid_count += 1
                row = est.iloc[0]
                dff = final[(final["database"].eq(database)) & (final["bootstrap_weight"].gt(0))]
                diagnostics = final_weight_diagnostics(dff, config.truncation)
                valid_rows.append(
                    {
                        "analysis": config.analysis,
                        "database": database,
                        "replicate_id": valid_count,
                        "attempt_id": attempts,
                        "valid": 1,
                        "failure_reason": "",
                        "sampled_unique_patient_instances": int(len(sampled)),
                        "sampled_distinct_patients": int(pd.Series(sampled).nunique()),
                        "duplicated_patient_instances": int(len(sampled) - pd.Series(sampled).nunique()),
                        "patient_cluster_resampling": 1,
                        "ipcw_refit": 1,
                        "truncation_refit": 1,
                        "A_risk": row["strategy_A_risk_7d"],
                        "B_risk": row["strategy_B_risk_7d"],
                        "RD": row["risk_difference"],
                        "RR": row["risk_ratio"],
                        "A_ESS": diagnostics.get((STRATEGY_A, "ess"), np.nan),
                        "B_ESS": diagnostics.get((STRATEGY_B, "ess"), np.nan),
                        "A_max_weight": diagnostics.get((STRATEGY_A, "max"), np.nan),
                        "B_max_weight": diagnostics.get((STRATEGY_B, "max"), np.nan),
                        "ridge_C": config.ridge_c,
                        "weight_truncation": config.truncation,
                    }
                )
            except Exception as exc:  # noqa: BLE001 - audit and continue.
                failure_rows.append(
                    {
                        "analysis": config.analysis,
                        "database": database,
                        "attempt_id": attempts,
                        "valid": 0,
                        "failure_reason": str(exc),
                        "sampled_unique_patient_instances": int(len(sampled)),
                        "sampled_distinct_patients": int(pd.Series(sampled).nunique()),
                        "duplicated_patient_instances": int(len(sampled) - pd.Series(sampled).nunique()),
                    }
                )
    reps = pd.DataFrame(valid_rows)
    failures = pd.DataFrame(failure_rows)
    return reps, failures


def final_weight_diagnostics(final: pd.DataFrame, truncation: str) -> dict[tuple[str, str], float]:
    out: dict[tuple[str, str], float] = {}
    col = get_weight_column(truncation)
    retained = final[final["retained_uncensored_clone"].eq(1) & final.get("bootstrap_weight", 1).gt(0)]
    for strategy, df in retained.groupby("strategy"):
        w = df[col].astype(float) * df["bootstrap_weight"].astype(float)
        out[(strategy, "ess")] = ess(w)
        out[(strategy, "max")] = float(w.max()) if len(w) else np.nan
    return out


def bootstrap_summary(point: pd.DataFrame, reps: pd.DataFrame, failures: pd.DataFrame, seed: int) -> pd.DataFrame:
    rows = []
    estimands = [
        ("strategy_A_risk_7d", "A risk"),
        ("strategy_B_risk_7d", "B risk"),
        ("risk_difference", "RD"),
        ("risk_ratio", "RR"),
    ]
    for _, prow in point.iterrows():
        db = prow["database"]
        rep_db = reps[(reps["database"].eq(db)) & (reps["valid"].eq(1))]
        fail_db = failures[failures["database"].eq(db)] if not failures.empty and "database" in failures.columns else pd.DataFrame()
        attempted = int(rep_db["attempt_id"].max()) if not rep_db.empty else 0
        if not fail_db.empty:
            attempted = max(attempted, int(fail_db["attempt_id"].max()))
        for col, label in estimands:
            boot_col = {"strategy_A_risk_7d": "A_risk", "strategy_B_risk_7d": "B_risk", "risk_difference": "RD", "risk_ratio": "RR"}[col]
            vals = rep_db[boot_col].astype(float)
            vals = vals[np.isfinite(vals)]
            rows.append(
                {
                    "analysis": "primary",
                    "database": db,
                    "estimand": label,
                    "point_estimate": float(prow[col]),
                    "bootstrap_median": float(vals.median()) if len(vals) else np.nan,
                    "ci_lower_95": quantile(vals, 0.025) if len(vals) else np.nan,
                    "ci_upper_95": quantile(vals, 0.975) if len(vals) else np.nan,
                    "valid_replicates": int(len(vals)),
                    "attempted_replicates": attempted,
                    "failed_replicates": int(len(fail_db)),
                    "failure_rate": float(len(fail_db) / attempted) if attempted else 0.0,
                    "bootstrap_seed": seed,
                    "full_ipcw_refit": 1,
                    "fixed_weight_bootstrap": 0,
                }
            )
    return pd.DataFrame(rows)


def final_estimator_diagnostics(final: pd.DataFrame, risk: pd.DataFrame) -> pd.DataFrame:
    rows = []
    col = "final_stabilized_ipcw_truncated_1_99"
    retained = final[final["retained_uncensored_clone"].eq(1)].copy()
    for (db, strategy), df in retained.groupby(["database", "strategy"]):
        r = risk[(risk["database"].eq(db)) & (risk["strategy"].eq(strategy))]
        w_un = df["final_stabilized_ipcw_untruncated"].astype(float)
        w = df[col].astype(float)
        patient_mass = (
            df.assign(weight=w)
            .groupby("subject_id")["weight"]
            .sum()
            .sort_values(ascending=False)
        )
        total_mass = float(patient_mass.sum())
        rows.append(
            {
                "database": db,
                "strategy": strategy,
                "retained_clones": int(len(df)),
                "retained_unique_patients": int(df["subject_id"].nunique()),
                "untruncated_weight_p1": quantile(w_un, 0.01),
                "untruncated_weight_p50": quantile(w_un, 0.50),
                "untruncated_weight_p95": quantile(w_un, 0.95),
                "untruncated_weight_p99": quantile(w_un, 0.99),
                "untruncated_weight_max": float(w_un.max()),
                "truncated_weight_p1": quantile(w, 0.01),
                "truncated_weight_p50": quantile(w, 0.50),
                "truncated_weight_p95": quantile(w, 0.95),
                "truncated_weight_p99": quantile(w, 0.99),
                "truncated_weight_max": float(w.max()),
                "ESS": ess(w),
                "minimum_denominator_probability": float(r["p_uncensored_denominator"].min()) if len(r) else np.nan,
                "denominator_p_lt_0_10_n": int((r["p_uncensored_denominator"] < 0.10).sum()),
                "denominator_p_lt_0_10_prop": float((r["p_uncensored_denominator"] < 0.10).mean()) if len(r) else 0.0,
                "denominator_p_lt_0_05_n": int((r["p_uncensored_denominator"] < 0.05).sum()),
                "denominator_p_lt_0_05_prop": float((r["p_uncensored_denominator"] < 0.05).mean()) if len(r) else 0.0,
                "denominator_p_lt_0_01_n": int((r["p_uncensored_denominator"] < 0.01).sum()),
                "denominator_p_lt_0_01_prop": float((r["p_uncensored_denominator"] < 0.01).mean()) if len(r) else 0.0,
                "top_1_patient_weighted_mass_contribution": top_contribution(patient_mass, total_mass, 1),
                "top_3_patient_weighted_mass_contribution": top_contribution(patient_mass, total_mass, 3),
                "top_5_patient_weighted_mass_contribution": top_contribution(patient_mass, total_mass, 5),
                "top_10_patient_weighted_mass_contribution": top_contribution(patient_mass, total_mass, 10),
            }
        )
    return pd.DataFrame(rows)


def top_contribution(mass: pd.Series, total: float, n: int) -> float:
    if total <= 0 or mass.empty:
        return np.nan
    return float(mass.head(n).sum() / total)


def trial_counts(final: pd.DataFrame, db: str, strategy: str) -> dict[str, float]:
    df = final[(final["database"].eq(db)) & (final["strategy"].eq(strategy))]
    retained = df[df["retained_uncensored_clone"].eq(1)]
    w = retained["final_stabilized_ipcw_truncated_1_99"].astype(float)
    return {
        "n_trials": int(df["trial_id"].nunique()),
        "unique_patients": int(df["subject_id"].nunique()),
        "retained_clones": int(len(retained)),
        "ess": ess(w),
    }


def assemble_primary_table(point: pd.DataFrame, final: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, row in point.iterrows():
        db = row["database"]
        a = trial_counts(final, db, STRATEGY_A)
        b = trial_counts(final, db, STRATEGY_B)
        rows.append(
            {
                "database": db,
                "strategy_A_risk_7d": row["strategy_A_risk_7d"],
                "strategy_B_risk_7d": row["strategy_B_risk_7d"],
                "risk_difference": row["risk_difference"],
                "risk_ratio": row["risk_ratio"],
                "A_n_trials": a["n_trials"],
                "B_n_trials": b["n_trials"],
                "A_unique_patients": a["unique_patients"],
                "B_unique_patients": b["unique_patients"],
                "A_retained_clones": a["retained_clones"],
                "B_retained_clones": b["retained_clones"],
                "A_effective_sample_size": a["ess"],
                "B_effective_sample_size": b["ess"],
                "weight_truncation": "database_strategy_specific_1_99",
                "ridge_C": PRIMARY_C,
                "endpoint_definition": ENDPOINT_COMMON,
            }
        )
    return pd.DataFrame(rows)


def run_sensitivities(inputs: dict[str, pd.DataFrame]) -> pd.DataFrame:
    configs = [
        AnalysisConfig("primary_1_99_C0_25_common_endpoint", truncation="1_99", ridge_c=0.25),
        AnalysisConfig("no_truncation_C0_25_common_endpoint", truncation="none", ridge_c=0.25),
        AnalysisConfig("truncation_2_5_97_5_C0_25_common_endpoint", truncation="2_5_97_5", ridge_c=0.25),
        AnalysisConfig("ridge_C0_1_common_endpoint", truncation="1_99", ridge_c=0.1),
        AnalysisConfig("ridge_C1_0_common_endpoint", truncation="1_99", ridge_c=1.0),
        AnalysisConfig("mimic_broader_any_rrt_endpoint", truncation="1_99", ridge_c=0.25, database="MIMIC", endpoint="mimic_any_rrt"),
        AnalysisConfig("sicdb_first_trial_per_patient", truncation="1_99", ridge_c=0.25, database="SICdb", first_trial_only=True),
    ]
    rows = []
    for cfg in configs:
        refit = cfg.ridge_c != 0.25 or cfg.truncation == "none" or cfg.first_trial_only or cfg.endpoint != "common"
        point, _, _, final, _ = run_point_analysis(inputs, cfg, refit=refit)
        for _, row in point.iterrows():
            diag = final_weight_diagnostics(final[final["database"].eq(row["database"])], cfg.truncation)
            rows.append(
                {
                    "analysis": cfg.analysis,
                    "database": row["database"],
                    "A_risk": row["strategy_A_risk_7d"],
                    "B_risk": row["strategy_B_risk_7d"],
                    "RD": row["risk_difference"],
                    "RR": row["risk_ratio"],
                    "ridge_C": cfg.ridge_c,
                    "weight_truncation": cfg.truncation,
                    "endpoint": "stage2/3 or any RRT" if cfg.endpoint == "mimic_any_rrt" else ENDPOINT_COMMON,
                    "selected_post_hoc": 0,
                    "A_ESS": diag.get((STRATEGY_A, "ess"), np.nan),
                    "B_ESS": diag.get((STRATEGY_B, "ess"), np.nan),
                    "A_max_weight": diag.get((STRATEGY_A, "max"), np.nan),
                    "B_max_weight": diag.get((STRATEGY_B, "max"), np.nan),
                }
            )
    return pd.DataFrame(rows)


def sicdb_first_trial_sensitivity(inputs: dict[str, pd.DataFrame], bootstrap_target: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    cfg = AnalysisConfig(
        "sicdb_first_trial_per_patient",
        database="SICdb",
        first_trial_only=True,
        bootstrap=True,
        bootstrap_target=bootstrap_target,
        max_attempts=max(bootstrap_target + 200, 300),
        seed=PRIMARY_SEED + 101,
    )
    point, _, _, final, _ = run_point_analysis(inputs, cfg, refit=True)
    reps, failures = bootstrap_analysis(inputs, cfg)
    summary = bootstrap_summary(point, reps, failures, cfg.seed)
    row = point.iloc[0].to_dict()
    diag = final_weight_diagnostics(final[final["database"].eq("SICdb")], cfg.truncation)
    out = pd.DataFrame(
        [
            {
                "patients": int(final["subject_id"].nunique()),
                "A_support": int(final[(final["strategy"].eq(STRATEGY_A)) & (final["retained_uncensored_clone"].eq(1))]["subject_id"].nunique()),
                "B_support": int(final[(final["strategy"].eq(STRATEGY_B)) & (final["retained_uncensored_clone"].eq(1))]["subject_id"].nunique()),
                "A_risk": row["strategy_A_risk_7d"],
                "B_risk": row["strategy_B_risk_7d"],
                "RD": row["risk_difference"],
                "RR": row["risk_ratio"],
                "RD_ci_lower_95": summary[(summary["database"].eq("SICdb")) & (summary["estimand"].eq("RD"))]["ci_lower_95"].iloc[0],
                "RD_ci_upper_95": summary[(summary["database"].eq("SICdb")) & (summary["estimand"].eq("RD"))]["ci_upper_95"].iloc[0],
                "RR_ci_lower_95": summary[(summary["database"].eq("SICdb")) & (summary["estimand"].eq("RR"))]["ci_lower_95"].iloc[0],
                "RR_ci_upper_95": summary[(summary["database"].eq("SICdb")) & (summary["estimand"].eq("RR"))]["ci_upper_95"].iloc[0],
                "A_ESS": diag.get((STRATEGY_A, "ess"), np.nan),
                "B_ESS": diag.get((STRATEGY_B, "ess"), np.nan),
                "valid_bootstrap_replicates": int(reps[reps["valid"].eq(1)]["replicate_id"].nunique()) if not reps.empty else 0,
            }
        ]
    )
    return out, reps


def sicdb_leave_one_out(inputs: dict[str, pd.DataFrame]) -> pd.DataFrame:
    sic = inputs["clones"][inputs["clones"]["database"].eq("SICdb")].copy()
    subjects = sorted((sic["database"].astype(str) + "::" + sic["PatientID"].astype(str)).unique())
    rows = []
    for idx, subject in enumerate(subjects, start=1):
        cfg = AnalysisConfig("sicdb_leave_one_patient_out", database="SICdb", omitted_subject=subject)
        point, _, _, final, _ = run_point_analysis(inputs, cfg, refit=True)
        row = point.iloc[0]
        diag = final_weight_diagnostics(final[final["database"].eq("SICdb")], cfg.truncation)
        rows.append(
            {
                "omitted_patient_index": idx,
                "remaining_patients": int(final["subject_id"].nunique()),
                "RD": row["risk_difference"],
                "RR": row["risk_ratio"],
                "A_risk": row["strategy_A_risk_7d"],
                "B_risk": row["strategy_B_risk_7d"],
                "A_ESS": diag.get((STRATEGY_A, "ess"), np.nan),
                "B_ESS": diag.get((STRATEGY_B, "ess"), np.nan),
                "max_A_weight": diag.get((STRATEGY_A, "max"), np.nan),
                "max_B_weight": diag.get((STRATEGY_B, "max"), np.nan),
            }
        )
    return pd.DataFrame(rows)


def weak_positivity_context(inputs: dict[str, pd.DataFrame]) -> pd.DataFrame:
    weak = inputs["weak"].copy()
    risk = inputs["risk"].copy()
    risk["lagged_neq_stratum"] = np.select(
        [
            risk["lagged_neq_ratio_filled"].le(0.75),
            risk["lagged_neq_ratio_filled"].gt(0.75) & risk["lagged_neq_ratio_filled"].le(1.0),
            risk["lagged_neq_ratio_filled"].gt(1.0),
        ],
        ["<=0.75", "0.75-1.00", ">1.00"],
        default="missing",
    )
    extra = []
    for keys, df in risk.groupby(["database", "strategy", "model_state", "lagged_neq_stratum"]):
        if keys[0] != "SICdb":
            continue
        extra.append(
            {
                "database": keys[0],
                "strategy": keys[1],
                "model_state": keys[2],
                "lagged_neq_stratum": keys[3],
                "cumulative_weight_p50": quantile(df["cumulative_stabilized_ipcw"], 0.50),
                "cumulative_weight_p95": quantile(df["cumulative_stabilized_ipcw"], 0.95),
                "cumulative_weight_max": float(df["cumulative_stabilized_ipcw"].max()),
            }
        )
    out = weak.merge(pd.DataFrame(extra), on=["database", "strategy", "model_state", "lagged_neq_stratum"], how="left")
    return out[out["database"].eq("SICdb")].copy()


def cross_database_replication(primary: pd.DataFrame, boot_summary: pd.DataFrame, diag: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, row in primary.iterrows():
        db = row["database"]
        rd = boot_summary[(boot_summary["database"].eq(db)) & (boot_summary["estimand"].eq("RD"))].iloc[0]
        rr = boot_summary[(boot_summary["database"].eq(db)) & (boot_summary["estimand"].eq("RR"))].iloc[0]
        d = diag[diag["database"].eq(db)]
        rows.append(
            {
                "database": db,
                "patients": int(max(row["A_unique_patients"], row["B_unique_patients"])),
                "trials": int(max(row["A_n_trials"], row["B_n_trials"])),
                "A risk": row["strategy_A_risk_7d"],
                "B risk": row["strategy_B_risk_7d"],
                "RD": row["risk_difference"],
                "RD 95% CI": f"{rd['ci_lower_95']:.6f} to {rd['ci_upper_95']:.6f}",
                "RR": row["risk_ratio"],
                "RR 95% CI": f"{rr['ci_lower_95']:.6f} to {rr['ci_upper_95']:.6f}",
                "A ESS": row["A_effective_sample_size"],
                "B ESS": row["B_effective_sample_size"],
                "max retained weight": float(d["truncated_weight_max"].max()) if not d.empty else np.nan,
                "weak_positivity_flag": "SICdb A h5 weak positivity prespecified" if db == "SICdb" else "none",
            }
        )
    return pd.DataFrame(rows)


def integrity_audit(inputs: dict[str, pd.DataFrame], segments: pd.DataFrame, boot_reps: pd.DataFrame) -> pd.DataFrame:
    clones = inputs["clones"].copy()
    assignment = inputs["assignment"].copy()
    rows = []
    retained = inputs["final"][inputs["final"]["retained_uncensored_clone"].eq(1)]
    rows.append(check_row("retained_clone_valid_strategy_assignment", int((~retained["strategy"].isin([STRATEGY_A, STRATEGY_B])).sum()), 1))
    rows.append(check_row("segment_before_T0", int((segments["start"] < -1e-9).sum()), 1))
    rows.append(check_row("renal_event_after_T0_plus_7d", int((clones["renal_event_time"].notna() & ((clones["renal_event_time"] - clones["decision_time"]) > HORIZON_SECONDS + 1e-8)).sum()), 1))
    cens = clones[clones["assignment_status"].eq("artificial_censor")][["clone_id", "assignment_stop_time", "decision_time"]].copy()
    if not cens.empty:
        cens["censor_rel"] = cens["assignment_stop_time"] - cens["decision_time"]
        merged = segments.merge(cens[["clone_id", "censor_rel"]], on="clone_id", how="inner")
        v = int((merged["end"] > merged["censor_rel"] + 1e-8).sum())
    else:
        v = 0
    rows.append(check_row("artificial_censored_followup_after_censor_time", v, 1))
    stop_rows = assignment[(assignment["common_safety"].eq(1)) | (assignment["artificial_censor_next"].eq(1)) | (assignment["terminal_event"].eq(1))]
    if not stop_rows.empty:
        first = stop_rows.sort_values(["database", "clone_id", "row_start", "row_type_order"]).groupby(["database", "clone_id"], as_index=False).first()
        later = assignment.merge(first[["database", "clone_id", "row_start"]], on=["database", "clone_id"], suffixes=("", "_first"))
        v = int((later["row_start"] > later["row_start_first"] + 1e-9).sum())
    else:
        v = 0
    rows.append(check_row("post_stop_assignment_row_leakage", v, 1))
    rows.append(check_row("bootstrap_patient_cluster_resampling_not_marked", int((boot_reps["patient_cluster_resampling"] != 1).sum()) if not boot_reps.empty else 1, 1))
    rows.append(check_row("bootstrap_duplicate_instances_without_unique_attempts", int((boot_reps["duplicated_patient_instances"] < 0).sum()) if not boot_reps.empty else 1, 1))
    publication_files = [
        OUT / "S2_05_sicdb_leave_one_patient_out.csv",
        OUT / "S2_07_cross_database_replication.csv",
    ]
    forbidden = {"subject_id", "PatientID", "CaseID", "case_id"}
    leak = 0
    for path in publication_files:
        if path.exists():
            leak += len(forbidden.intersection(pd.read_csv(path, nrows=1).columns))
    rows.append(check_row("raw_identifier_columns_in_publication_exports", leak, 1))
    return pd.DataFrame(rows)


def check_row(check: str, violations: int, hard: int) -> dict[str, int | str]:
    return {"check": check, "violations": int(violations), "hard_gate": hard, "pass": int(violations == 0)}


def plot_cif(curve: pd.DataFrame, database: str, path: Path) -> None:
    df = curve[curve["database"].eq(database)]
    plt.figure(figsize=(7, 5))
    for strategy, label, color in [(STRATEGY_A, "Strategy A", "#1f77b4"), (STRATEGY_B, "Strategy B", "#d62728")]:
        g = df[df["strategy"].eq(strategy)].sort_values("time_hours")
        plt.step(g["time_hours"] / 24.0, g["renal_cif"] * 100.0, where="post", label=label, color=color, linewidth=2)
    plt.xlabel("Days since T0")
    plt.ylabel("Weighted cumulative incidence (%)")
    plt.title(f"{database} weighted 7-day renal progression")
    plt.xlim(0, 7)
    plt.ylim(bottom=0)
    plt.legend(frameon=False)
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()


def make_readme(primary: pd.DataFrame, boot_summary: pd.DataFrame, gate: str, phase_label: str = "S2") -> str:
    lines = [
        f"# {phase_label} Frozen Primary Effect Estimation and Harmonized Replication",
        "",
        f"Gate decision: **{gate}**",
        "",
        "S2 consumed sealed S1.3r1 and S1.4r3 outputs. Eligibility, strategies, assignment semantics, outcome definitions, and IPCW model structure were not modified.",
        "",
        "Primary endpoint: SCr-defined KDIGO stage 2/3 OR new CRRT within 7 days after T0.",
        "",
        "Primary estimator: dynamic IPCW-weighted competing-risk Aalen-Johansen, with patient-cluster full-refit bootstrap.",
        "",
        "## Primary Estimates",
    ]
    for _, row in primary.iterrows():
        db = row["database"]
        rd = boot_summary[(boot_summary["database"].eq(db)) & (boot_summary["estimand"].eq("RD"))].iloc[0]
        rr = boot_summary[(boot_summary["database"].eq(db)) & (boot_summary["estimand"].eq("RR"))].iloc[0]
        lines.append(
            f"- {db}: A {row['strategy_A_risk_7d']*100:.2f}% vs B {row['strategy_B_risk_7d']*100:.2f}%; "
            f"RD {row['risk_difference']*100:.2f} pp (95% CI {rd['ci_lower_95']*100:.2f} to {rd['ci_upper_95']*100:.2f}); "
            f"RR {row['risk_ratio']:.3f} (95% CI {rr['ci_lower_95']:.3f} to {rr['ci_upper_95']:.3f})"
        )
    return "\n".join(lines) + "\n"


def make_report(primary: pd.DataFrame, boot_summary: pd.DataFrame, sens: pd.DataFrame, loo: pd.DataFrame, gate: str, phase_label: str = "S2") -> str:
    def ci(db: str, estimand: str) -> tuple[float, float]:
        row = boot_summary[(boot_summary["database"].eq(db)) & (boot_summary["estimand"].eq(estimand))].iloc[0]
        return float(row["ci_lower_95"]), float(row["ci_upper_95"])

    lines = [
        f"# {phase_label} Effect Estimation Report",
        "",
        "## A. Frozen estimand",
        "",
        "Among eligible sequential target trials after stage-1 CSA-AKI, compare early staged vasopressor-support de-intensification (A) with maintenance/delayed de-intensification (B). The common endpoint is SCr-defined KDIGO stage 2/3 or new CRRT within 7 days, with death and alive discharge handled as competing events.",
        "",
        "## B. Primary MIMIC result",
    ]
    for db in ["MIMIC", "SICdb"]:
        row = primary[primary["database"].eq(db)].iloc[0]
        rd_l, rd_u = ci(db, "RD")
        rr_l, rr_u = ci(db, "RR")
        section = "Primary MIMIC result" if db == "MIMIC" else "SICdb harmonized replication"
        if db == "SICdb":
            lines.extend(["", "## C. SICdb harmonized replication"])
        lines.append(
            f"{db}: A risk {row['strategy_A_risk_7d']*100:.2f}%, B risk {row['strategy_B_risk_7d']*100:.2f}%, "
            f"RD {row['risk_difference']*100:.2f} percentage points (95% CI {rd_l*100:.2f} to {rd_u*100:.2f}), "
            f"RR {row['risk_ratio']:.3f} (95% CI {rr_l:.3f} to {rr_u:.3f}). "
            f"A ESS {row['A_effective_sample_size']:.1f}, B ESS {row['B_effective_sample_size']:.1f}."
        )
        if db == "SICdb":
            lines.append("SICdb interpretation retains the prespecified late Strategy-A h5 weak-positivity warning.")
    lines.extend(["", "## D. Cross-database comparison"])
    rd_m = primary.loc[primary["database"].eq("MIMIC"), "risk_difference"].iloc[0]
    rd_s = primary.loc[primary["database"].eq("SICdb"), "risk_difference"].iloc[0]
    if np.sign(rd_m) == np.sign(rd_s):
        comp = "directionally concordant"
    else:
        comp = "directionally discordant"
    lines.append(f"The database-specific RD estimates are {comp}. SICdb is interpreted as an external harmonized replication, not as a stand-alone significance gate.")
    lines.extend(["", "## E. Sensitivity analyses"])
    for _, row in sens.iterrows():
        lines.append(f"- {row['analysis']} / {row['database']}: RD {row['RD']*100:.2f} pp, RR {row['RR']:.3f}.")
    lines.extend(["", "## F. Influence analysis"])
    lines.append(
        f"SICdb leave-one-patient-out RD range {loo['RD'].min()*100:.2f} to {loo['RD'].max()*100:.2f} pp; "
        f"same-direction proportion {(np.sign(loo['RD']) == np.sign(rd_s)).mean():.3f}."
    )
    lines.extend(["", "## G. Methodological warnings"])
    lines.append("SICdb has a small sample and repeated sequential trials; patient-cluster bootstrap is mandatory. The late h5 Strategy-A boundary has prespecified empirical weak positivity. Residual model dependence should be reported transparently.")
    lines.extend(["", "## H. S2 gate decision", "", f"**{gate}**"])
    return "\n".join(lines) + "\n"


def determine_gate(primary: pd.DataFrame, boot_summary: pd.DataFrame, diag: pd.DataFrame, loo: pd.DataFrame) -> str:
    if diag["ESS"].min() < 20 or diag["truncated_weight_max"].max() > 20:
        return "S2_RED_EFFECT_ESTIMATION_UNSTABLE"
    sicdb = primary[primary["database"].eq("SICdb")].iloc[0]
    mimic = primary[primary["database"].eq("MIMIC")].iloc[0]
    if np.sign(sicdb["risk_difference"]) != np.sign(mimic["risk_difference"]):
        return "S2_AMBER_EFFECT_ESTIMATION_INTERPRETABLE_WITH_LIMITATIONS"
    if loo["RD"].notna().mean() < 0.95:
        return "S2_AMBER_EFFECT_ESTIMATION_INTERPRETABLE_WITH_LIMITATIONS"
    if "SICdb" in set(primary["database"]):
        return "S2_AMBER_EFFECT_ESTIMATION_INTERPRETABLE_WITH_LIMITATIONS"
    return "S2_GREEN_EFFECT_ESTIMATION_STABLE"


def source_lock_ledger() -> pd.DataFrame:
    deps = [
        S13_OUT / "S13_16_clone_outcome_dataset.csv",
        S13_OUT / "S13_03_canonical_assignment_panel_mimic.csv",
        S13_OUT / "S13_04_canonical_assignment_panel_sicdb.csv",
        S14_OUT / "S14r3_01_dynamic_covariate_panel.csv",
        S14_OUT / "S14r3_02_censor_model_risk_set.csv",
        S14_OUT / "S14r3_13_final_applied_weight_by_clone.csv",
    ]
    rows = []
    for p in deps:
        rows.append({"component": p.name, "source": str(p), "sha256": sha256_file(p), "status": "sealed_input"})
    return pd.DataFrame(rows)


def version_passport(args: argparse.Namespace) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"key": "phase", "value": "S2 frozen primary effect estimation"},
            {"key": "created_at_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "python", "value": sys.version.replace("\n", " ")},
            {"key": "pandas", "value": pd.__version__},
            {"key": "numpy", "value": np.__version__},
            {"key": "primary_ridge_C", "value": str(PRIMARY_C)},
            {"key": "primary_bootstrap_target", "value": str(args.bootstrap_target)},
            {"key": "primary_bootstrap_max_attempts", "value": str(args.max_attempts)},
            {"key": "seed", "value": str(args.seed)},
            {"key": "primary_truncation", "value": "database_strategy_specific_1_99"},
            {"key": "common_endpoint", "value": ENDPOINT_COMMON},
        ]
    )


def write_manifest() -> pd.DataFrame:
    rows = []
    for path in sorted(OUT.iterdir()):
        if path.is_file() and path.name != "sha256_manifest.txt":
            rows.append({"sha256": sha256_file(path), "file": path.name, "size": path.stat().st_size})
    text = "\n".join(f"{r['sha256']} {r['file']}" for r in rows) + "\n"
    (OUT / "sha256_manifest.txt").write_text(text)
    return pd.DataFrame(rows)


def alias_outputs_for_prefix(prefix: str) -> None:
    if prefix == "S2":
        return
    for path in sorted(OUT.iterdir()):
        if not path.is_file():
            continue
        if path.name.startswith("S2_"):
            target = OUT / (prefix + "_" + path.name[len("S2_") :])
            shutil.copy2(path, target)
        elif path.name.startswith("S2_Fig"):
            target = OUT / (prefix + "_Fig" + path.name[len("S2_Fig") :])
            shutil.copy2(path, target)
        elif path.name == "S2_EFFECT_ESTIMATION_REPORT.md":
            shutil.copy2(path, OUT / f"{prefix}_EFFECT_ESTIMATION_REPORT.md")


def package_outputs() -> Path:
    package = ROOT / "outputs" / f"{PACKAGE_NAME}.zip"
    if package.exists():
        package.unlink()
    include = [
        OUT,
        ROOT / "src" / "s2_frozen_effect_estimation.py",
        ROOT / "src" / "run_s2_frozen_effect_estimation.sh",
        ROOT / "src" / "run_s2r1_inference_repair.sh",
        ROOT / "src" / "run_s2r2_competing_risk_repair.sh",
        ROOT / "tests" / "test_s2_frozen_effect_estimation.py",
        ROOT / "tests" / "test_s2r1_inference_repair.py",
        ROOT / "tests" / "test_s2r2_competing_risk_repair.py",
        ROOT / "docs" / "superpowers" / "plans" / "2026-09-27-s2-frozen-effect-estimation.md",
    ]
    with zipfile.ZipFile(package, "w", zipfile.ZIP_DEFLATED) as zf:
        for item in include:
            if item.is_dir():
                for path in sorted(item.rglob("*")):
                    if path.is_file():
                        zf.write(path, path.relative_to(ROOT))
            elif item.exists():
                zf.write(item, item.relative_to(ROOT))
    REVIEW_DIR.mkdir(parents=True, exist_ok=True)
    shutil.copy2(package, REVIEW_DIR / package.name)
    return package


def main() -> None:
    global OUT, PACKAGE_NAME
    parser = argparse.ArgumentParser()
    parser.add_argument("--bootstrap-target", type=int, default=PRIMARY_BOOTSTRAP_TARGET)
    parser.add_argument("--max-attempts", type=int, default=MAX_BOOTSTRAP_ATTEMPTS)
    parser.add_argument("--seed", type=int, default=PRIMARY_SEED)
    parser.add_argument("--first-trial-bootstrap-target", type=int, default=300)
    parser.add_argument("--output-dir", default=str(OUT))
    parser.add_argument("--package-name", default=PACKAGE_NAME)
    parser.add_argument("--output-prefix", default="S2")
    args = parser.parse_args()

    out_arg = Path(args.output_dir)
    OUT = out_arg if out_arg.is_absolute() else (ROOT / out_arg)
    PACKAGE_NAME = args.package_name
    OUT.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log("loading sealed S1.3r1/S1.4r3 inputs")
    inputs = load_inputs()

    primary_cfg = AnalysisConfig(
        "primary",
        bootstrap_target=args.bootstrap_target,
        max_attempts=args.max_attempts,
        seed=args.seed,
    )
    log("computing primary point estimates from sealed final weights")
    point, curve, segments, final, _ = run_point_analysis(inputs, primary_cfg, refit=False)
    primary = assemble_primary_table(point, final)
    write_csv("S2_01_primary_effect_estimates.csv", primary)
    write_csv("S2_11_weighted_cif_curve.csv", curve)
    duplicate_audit = aj_riskset_duplicate_audit(segments)
    write_csv("S2_12_aj_riskset_duplicate_audit.csv", duplicate_audit)
    _, clones_for_reconciliation = subset_to_config(
        inputs["hourly"],
        make_common_or_broader_outcomes(inputs["clones"], primary_cfg.endpoint),
        primary_cfg,
    )
    cause_reconciliation = competing_event_cause_reconciliation(clones_for_reconciliation, segments, curve)
    write_csv("S2_13_competing_event_cause_reconciliation.csv", cause_reconciliation)
    closure_audit = aj_probability_closure_audit(curve)
    write_csv("S2_14_aj_probability_closure_audit.csv", closure_audit)
    if not closure_audit["pass"].all():
        raise RuntimeError("Aalen-Johansen probability closure failed")
    if not (
        cause_reconciliation["death_source_to_aj_pass"].all()
        and cause_reconciliation["alive_discharge_source_to_aj_pass"].all()
    ):
        raise RuntimeError("Competing-event cause reconciliation failed")

    log(f"running full-refit patient-cluster bootstrap: target={args.bootstrap_target}")
    reps, failures = bootstrap_analysis(inputs, primary_cfg)
    if reps.empty or reps.groupby("database")["replicate_id"].nunique().min() < args.bootstrap_target:
        raise RuntimeError("Primary bootstrap did not reach target valid replicates for each database")
    summary = bootstrap_summary(point, reps, failures, args.seed)
    write_csv("S2_02_cluster_bootstrap_summary.csv", summary)
    write_csv("S2_03_cluster_bootstrap_replicates.csv", reps)
    if not failures.empty:
        write_csv("S2_03b_cluster_bootstrap_failures.csv", failures)

    log("running prespecified sensitivity analyses")
    sens = run_sensitivities(inputs)
    write_csv("S2_10_sensitivity_effect_estimates.csv", sens)

    log("running SICdb first-trial and leave-one-patient-out analyses")
    first_trial, first_reps = sicdb_first_trial_sensitivity(inputs, args.first_trial_bootstrap_target)
    write_csv("S2_04_sicdb_first_trial_sensitivity.csv", first_trial)
    if not first_reps.empty:
        write_csv("S2_04b_sicdb_first_trial_bootstrap_replicates.csv", first_reps)
    loo = sicdb_leave_one_out(inputs)
    write_csv("S2_05_sicdb_leave_one_patient_out.csv", loo)

    weak = weak_positivity_context(inputs)
    write_csv("S2_06_sicdb_weak_positivity_context.csv", weak)

    diag = final_estimator_diagnostics(inputs["final"], inputs["risk"])
    write_csv("S2_08_final_estimator_diagnostics.csv", diag)
    cross = cross_database_replication(primary, summary, diag)
    write_csv("S2_07_cross_database_replication.csv", cross)

    integrity = integrity_audit(inputs, segments, reps)
    write_csv("S2_09_estimator_integrity_audit.csv", integrity)
    if integrity.loc[integrity["hard_gate"].eq(1), "violations"].sum() != 0:
        raise RuntimeError("S2 integrity audit hard-gate violation")

    plot_cif(curve, "MIMIC", OUT / "S2_Fig1_MIMIC_weighted_CIF.png")
    plot_cif(curve, "SICdb", OUT / "S2_Fig2_SICdb_weighted_CIF.png")

    gate = determine_gate(primary, summary, diag, loo)
    (OUT / "README.md").write_text(make_readme(primary, summary, gate, args.output_prefix))
    (OUT / "S2_EFFECT_ESTIMATION_REPORT.md").write_text(make_report(primary, summary, sens, loo, gate, args.output_prefix))
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport(args))
    alias_outputs_for_prefix(args.output_prefix)
    write_manifest()
    package = package_outputs()
    log(f"complete: {package}")


if __name__ == "__main__":
    main()

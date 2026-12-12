#!/usr/bin/env python3
"""S4r1 time-local mechanistic and CVP source-lock repair.

This phase does not estimate renal treatment effects. It repairs S4 trajectory
semantics by using time-local assignment risk sets and time-local cumulative
IPCW rather than final retained-clone weights, and it audits MIMIC CVP coverage
for a future MPP analysis.
"""

from __future__ import annotations

import hashlib
import os
import shutil
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from s0_feasibility import HOUR, ROOT, SICDB_RAW_DIR, read_member_csv
from s1_2_outcome_assignment_repair import build_inputs
from s1_3_canonical_assignment_contract import mimic_psql_csv
from s1_exact_clone_censor import dose_at_case


OUT = ROOT / "outputs" / "phaseS4r1_time_local_mechanistic_support"
PACKAGE_NAME = "csa_aki_deresus_s4r1_time_local_mechanistic_support_20260927"

S13_OUT = ROOT / "outputs" / "phaseS1_3r1_terminal_truncation_repair"
S14_OUT = ROOT / "outputs" / "phaseS1_4r3_final_ipcw_seal"
S4_OUT = ROOT / "outputs" / "phaseS4_mechanistic_hemodynamic_support"
MIMIC_PROJECT = Path("/example/local/Documents/mimic_cabg_aki_project")
MIMIC_H0_DIR = MIMIC_PROJECT / "output" / "csa_aki_deresus_mimic_h0_pressor_bridge_20260926"
MIMIC_H0_PANEL = MIMIC_H0_DIR / "02_hourly_covariate_panel.csv"
MIMIC_CVP_ITEM_AUDIT = MIMIC_PROJECT / "Frontiers_submission_package" / "tables" / "OnlineResource8_map_cvp_itemid_audit.csv"

S13_ZIP = ROOT / "outputs" / "csa_aki_deresus_s1_3r1_terminal_truncation_repair_20260927.zip"
S14_ZIP = ROOT / "outputs" / "csa_aki_deresus_s1_4r3_final_ipcw_seal_20260927.zip"
S2R2_ZIP = ROOT / "outputs" / "csa_aki_deresus_s2r2_competing_risk_repair_20260927.zip"
S4_ZIP = ROOT / "outputs" / "csa_aki_deresus_s4_mechanistic_hemodynamic_support_20260927.zip"

MIMIC_STRATEGY_MAP = {
    "A_deintensification_target": "A_deintensification",
    "B_deferred_maintenance": "B_maintenance",
}

STRATEGY_LABELS = {
    "A_deintensification": "A: early de-intensification",
    "B_maintenance": "B: maintenance",
}

ROW_PRIORITY = {
    "grace_end_boundary": 0,
    "staged_h3_boundary": 0,
    "staged_h4_boundary": 0,
    "staged_h5_boundary": 0,
    "risk_interval": 1,
}


def log(message: str) -> None:
    print(f"[S4r1] {message}", flush=True)


def read_csv(path: Path, **kwargs) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path, **kwargs)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def weighted_mean(values: pd.Series, weights: pd.Series) -> float:
    v = pd.to_numeric(values, errors="coerce")
    w = pd.to_numeric(weights, errors="coerce")
    mask = v.notna() & w.notna() & (w >= 0)
    if not mask.any() or w[mask].sum() <= 0:
        return float("nan")
    return float(np.average(v[mask], weights=w[mask]))


def weighted_quantile(values: pd.Series, weights: pd.Series, q: float) -> float:
    v = pd.to_numeric(values, errors="coerce")
    w = pd.to_numeric(weights, errors="coerce")
    mask = v.notna() & w.notna() & (w > 0)
    if not mask.any():
        return float("nan")
    order = np.argsort(v[mask].to_numpy())
    xs = v[mask].to_numpy()[order]
    ws = w[mask].to_numpy()[order]
    cdf = np.cumsum(ws) / ws.sum()
    return float(xs[np.searchsorted(cdf, q, side="left")])


def write_csv(name: str, df: pd.DataFrame) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / name, index=False)


def load_risk_rows() -> pd.DataFrame:
    cols = [
        "database",
        "trial_id",
        "clone_id",
        "strategy",
        "decision_time",
        "row_type",
        "row_start",
        "row_end",
        "assignment_hour",
        "at_risk",
        "artificial_censor_next",
        "common_safety",
        "terminal_event",
        "subject_id",
        "case_id",
        "decision_hour_after_aki",
        "decision_neq",
        "decision_prior_map_min",
        "prior_map_min",
        "inotrope_active",
        "uncensored",
        "risk_set_included",
        "previous_cumulative_stabilized_ipcw",
        "cumulative_stabilized_ipcw",
    ]
    rows = read_csv(S14_OUT / "S14r3_02_censor_model_risk_set.csv", usecols=cols)
    rows = rows[rows["risk_set_included"].eq(1) & rows["assignment_hour"].between(0, 6)].copy()
    rows["assignment_hour"] = rows["assignment_hour"].astype(int)
    rows["point_weight"] = pd.to_numeric(rows["previous_cumulative_stabilized_ipcw"], errors="coerce").fillna(1.0)
    rows["interval_weight"] = pd.to_numeric(rows["cumulative_stabilized_ipcw"], errors="coerce").fillna(rows["point_weight"])
    rows["row_priority"] = rows["row_type"].map(ROW_PRIORITY).fillna(9).astype(int)
    return rows


def choose_point_rows(rows: pd.DataFrame) -> pd.DataFrame:
    out = rows.sort_values(["database", "clone_id", "assignment_hour", "row_priority", "row_start"]).copy()
    out = out.drop_duplicates(["database", "clone_id", "assignment_hour"], keep="first")
    return out.drop(columns=["row_priority"])


def load_mimic_hourly_measurements() -> pd.DataFrame:
    cols = [
        "trial_id",
        "clone_id",
        "subject_id",
        "hadm_id",
        "stay_id",
        "assigned_strategy",
        "hour_after_decision",
        "row_type",
        "decision_time",
        "interval_start",
        "neq_dose_at_interval_start_model",
        "decision_neq_dose_model",
        "map_min_prev1h_model",
        "map_lt65_count_prev1h_model",
        "map_lt60_count_prev1h_model",
        "last_lactate_model",
        "last_lactate_missing",
        "urine_output_ml_prev1h_model",
        "urine_output_prev1h_missing",
        "inotrope_active_model",
    ]
    available = read_csv(MIMIC_H0_PANEL, nrows=0).columns
    usecols = [c for c in cols if c in available]
    m = read_csv(MIMIC_H0_PANEL, usecols=usecols)
    m["database"] = "MIMIC"
    m["strategy"] = m["assigned_strategy"].map(MIMIC_STRATEGY_MAP)
    m = m[m["strategy"].notna() & m["hour_after_decision"].between(0, 6)].copy()
    m = m.rename(
        columns={
            "hour_after_decision": "assignment_hour",
            "neq_dose_at_interval_start_model": "neq_at_row_start",
            "decision_neq_dose_model": "decision_neq_source",
            "map_min_prev1h_model": "prior_map_min_mimic",
            "map_lt65_count_prev1h_model": "map_lt65_count_prev1h",
            "map_lt60_count_prev1h_model": "map_lt60_count_prev1h",
            "last_lactate_model": "lactate_model",
            "urine_output_ml_prev1h_model": "urine_output_ml_prev1h",
            "inotrope_active_model": "inotrope_active_mimic",
        }
    )
    m["assignment_hour"] = m["assignment_hour"].astype(int)
    m["row_priority"] = m["row_type"].map(ROW_PRIORITY).fillna(9).astype(int)
    m = m.sort_values(["clone_id", "assignment_hour", "row_priority", "interval_start"]).drop_duplicates(
        ["clone_id", "strategy", "assignment_hour", "row_type"], keep="first"
    )
    return m.drop(columns=["row_priority"])


def attach_mimic_measurements(rows: pd.DataFrame) -> pd.DataFrame:
    mimic = rows[rows["database"].eq("MIMIC")].copy()
    if mimic.empty:
        return mimic
    m = load_mimic_hourly_measurements()
    merged = mimic.merge(
        m,
        on=["database", "trial_id", "clone_id", "strategy", "subject_id", "assignment_hour", "row_type"],
        how="left",
    )
    missing = merged["neq_at_row_start"].isna()
    if missing.any():
        fallback = (
            m.sort_values(["clone_id", "strategy", "assignment_hour", "row_type"])
            .drop_duplicates(["clone_id", "strategy", "assignment_hour"], keep="first")
            .drop(columns=["row_type"])
        )
        missing_idx = merged.index[missing]
        base_cols = [c for c in mimic.columns if c in merged.columns]
        fill = merged.loc[missing_idx, base_cols].merge(
            fallback,
            on=["database", "trial_id", "clone_id", "strategy", "subject_id", "assignment_hour"],
            how="left",
            suffixes=("", "_fb"),
        )
        for col in [c for c in fill.columns if c not in mimic.columns and c in merged.columns]:
            merged.loc[missing, col] = fill[col].to_numpy()
        for col in ["neq_at_row_start", "map_lt65_count_prev1h", "map_lt60_count_prev1h", "lactate_model", "urine_output_ml_prev1h"]:
            if col in fill.columns:
                merged.loc[missing_idx, col] = fill[col].to_numpy()
    merged["neq_at_row_start"] = pd.to_numeric(merged["neq_at_row_start"], errors="coerce")
    merged["dose_source"] = "MIMIC sealed H0 hourly interval-start NEq"
    return merged


def attach_sicdb_measurements(rows: pd.DataFrame) -> pd.DataFrame:
    sic = rows[rows["database"].eq("SICdb")].copy()
    if sic.empty:
        return sic
    log("loading SICdb source-locked pressor intervals")
    _, _, _, _, pressor, _, _, _, _ = build_inputs()
    grouped = pressor.groupby("CaseID") if not pressor.empty else None
    doses: list[float] = []
    for rec in sic.itertuples(index=False):
        cid = int(rec.case_id) if pd.notna(rec.case_id) else None
        case_intervals = grouped.get_group(cid) if cid is not None and grouped is not None and cid in grouped.groups else pd.DataFrame()
        doses.append(dose_at_case(case_intervals, float(rec.row_start)))
    sic["neq_at_row_start"] = doses
    sic["map_lt65_count_prev1h"] = np.nan
    sic["map_lt60_count_prev1h"] = np.nan
    sic["lactate_model"] = np.nan
    sic["last_lactate_missing"] = np.nan
    sic["urine_output_ml_prev1h"] = np.nan
    sic["urine_output_prev1h_missing"] = np.nan
    sic["dose_source"] = "SICdb source-locked medication intervals at row_start"
    return sic


def build_point_panel(point_rows: pd.DataFrame) -> pd.DataFrame:
    panel = pd.concat([attach_mimic_measurements(point_rows), attach_sicdb_measurements(point_rows)], ignore_index=True, sort=False)
    panel["decision_neq"] = pd.to_numeric(panel["decision_neq"], errors="coerce")
    panel["neq_ratio"] = panel["neq_at_row_start"] / panel["decision_neq"]
    panel.loc[panel["decision_neq"].le(0), "neq_ratio"] = np.nan
    panel["map_lt65_indicator"] = pd.to_numeric(panel["prior_map_min"], errors="coerce").lt(65)
    panel["map_lt60_indicator"] = pd.to_numeric(panel["prior_map_min"], errors="coerce").lt(60)
    panel["point_weight_definition"] = "previous_cumulative_stabilized_ipcw_at_row_start"
    return panel


def summarize_point_trajectory(panel: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (db, strategy, hour), g in panel.groupby(["database", "strategy", "assignment_hour"], sort=True):
        w = g["point_weight"]
        rows.append(
            {
                "database": db,
                "strategy": strategy,
                "hour": int(hour),
                "risk_set_clones_at_hour": int(g["clone_id"].nunique()),
                "unique_patients_at_hour": int(g["subject_id"].nunique()),
                "weight_sum": float(w.sum()),
                "weighted_mean_neq_mcgkgmin": weighted_mean(g["neq_at_row_start"], w),
                "weighted_median_neq_mcgkgmin": weighted_quantile(g["neq_at_row_start"], w, 0.5),
                "weighted_q25_neq_mcgkgmin": weighted_quantile(g["neq_at_row_start"], w, 0.25),
                "weighted_q75_neq_mcgkgmin": weighted_quantile(g["neq_at_row_start"], w, 0.75),
                "weighted_mean_neq_ratio": weighted_mean(g["neq_ratio"], w),
                "weighted_median_neq_ratio": weighted_quantile(g["neq_ratio"], w, 0.5),
                "weighted_q25_neq_ratio": weighted_quantile(g["neq_ratio"], w, 0.25),
                "weighted_q75_neq_ratio": weighted_quantile(g["neq_ratio"], w, 0.75),
                "weighted_mean_prior_map_min": weighted_mean(g["prior_map_min"], w),
                "weighted_any_prior_hour_map_lt65": weighted_mean(g["map_lt65_indicator"].astype(float), w),
                "weighted_any_prior_hour_map_lt60": weighted_mean(g["map_lt60_indicator"].astype(float), w),
                "weight_definition": "time-local previous cumulative IPCW",
                "scope": "time-local assignment risk set at scheduled hour; not final retained clone backfill",
            }
        )
    return pd.DataFrame(rows)


def build_interval_panel(risk_rows: pd.DataFrame) -> pd.DataFrame:
    rows = risk_rows[
        risk_rows["row_type"].eq("risk_interval")
        & risk_rows["assignment_hour"].between(0, 5)
        & risk_rows["uncensored"].eq(1)
        & risk_rows["common_safety"].eq(0)
        & risk_rows["terminal_event"].eq(0)
    ].copy()
    panel = pd.concat([attach_mimic_measurements(rows), attach_sicdb_measurements(rows)], ignore_index=True, sort=False)
    panel["interval_hours"] = (pd.to_numeric(panel["row_end"], errors="coerce") - pd.to_numeric(panel["row_start"], errors="coerce")) / HOUR
    panel["interval_hours"] = panel["interval_hours"].clip(lower=0, upper=1)
    panel["neq_interval_exposure"] = pd.to_numeric(panel["neq_at_row_start"], errors="coerce") * panel["interval_hours"]
    panel["neq_ratio"] = pd.to_numeric(panel["neq_at_row_start"], errors="coerce") / pd.to_numeric(panel["decision_neq"], errors="coerce")
    panel["ratio_interval_exposure"] = panel["neq_ratio"] * panel["interval_hours"]
    panel["interval_weight_definition"] = "cumulative_stabilized_ipcw_after_passing_interval_start_censor_decision"
    return panel


def summarize_interval_exposure(intervals: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    by_hour = []
    for (db, strategy, hour), g in intervals.groupby(["database", "strategy", "assignment_hour"], sort=True):
        w = g["interval_weight"]
        by_hour.append(
            {
                "database": db,
                "strategy": strategy,
                "interval_start_hour": int(hour),
                "strategy_compatible_interval_rows": int(len(g)),
                "unique_patients": int(g["subject_id"].nunique()),
                "weight_sum": float(w.sum()),
                "weighted_mean_neq_mcgkgmin": weighted_mean(g["neq_at_row_start"], w),
                "weighted_mean_neq_ratio": weighted_mean(g["neq_ratio"], w),
                "interval_hours": float(g["interval_hours"].mean()),
                "weight_definition": "time-local current cumulative IPCW",
            }
        )
    by_hour_df = pd.DataFrame(by_hour)
    summary = []
    for (db, strategy), g in by_hour_df.groupby(["database", "strategy"], sort=True):
        summary.append(
            {
                "database": db,
                "strategy": strategy,
                "time_integrated_marginal_mean_neq_0_6h": float((g["weighted_mean_neq_mcgkgmin"] * g["interval_hours"]).sum()),
                "time_integrated_marginal_mean_ratio_0_6h": float((g["weighted_mean_neq_ratio"] * g["interval_hours"]).sum()),
                "mean_interval_rows_per_hour": float(g["strategy_compatible_interval_rows"].mean()),
                "min_interval_rows": int(g["strategy_compatible_interval_rows"].min()),
                "source_definition": "hourly step-function dose-time exposure using row-start NEq and time-local current cumulative IPCW",
            }
        )
    return by_hour_df, pd.DataFrame(summary)


def exposure_contrast(summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for db, g in summary.groupby("database"):
        a = g[g["strategy"].eq("A_deintensification")].iloc[0]
        b = g[g["strategy"].eq("B_maintenance")].iloc[0]
        rows.append(
            {
                "database": db,
                "A_minus_B_time_integrated_marginal_mean_neq_0_6h": float(
                    a["time_integrated_marginal_mean_neq_0_6h"] - b["time_integrated_marginal_mean_neq_0_6h"]
                ),
                "A_minus_B_time_integrated_marginal_mean_ratio_0_6h": float(
                    a["time_integrated_marginal_mean_ratio_0_6h"] - b["time_integrated_marginal_mean_ratio_0_6h"]
                ),
                "contrast_scope": "supportive_time_local_A_minus_B_exposure_difference_not_renal_effect",
            }
        )
    return pd.DataFrame(rows)


def sql_literal(value) -> str:
    return "'" + str(value).replace("'", "''") + "'"


def fetch_mimic_cvp_chartevents(tinfo: pd.DataFrame, chunk_size: int = 500) -> pd.DataFrame:
    cols = ["trial_id", "stay_id", "decision_time", "charttime", "itemid", "label", "unit", "valuenum", "valueuom"]
    valid = tinfo[["trial_id", "stay_id", "decision_time_dt"]].dropna().drop_duplicates("trial_id")
    out = []
    for start in range(0, len(valid), chunk_size):
        chunk = valid.iloc[start : start + chunk_size]
        values = []
        for rec in chunk.itertuples(index=False):
            decision = pd.Timestamp(rec.decision_time_dt).strftime("%Y-%m-%d %H:%M:%S")
            values.append(f"({sql_literal(rec.trial_id)}, {int(rec.stay_id)}, TIMESTAMP {sql_literal(decision)})")
        if not values:
            continue
        query = f"""
        WITH trial_windows(trial_id, stay_id, decision_time) AS (
            VALUES {",".join(values)}
        )
        SELECT
            tw.trial_id,
            tw.stay_id,
            tw.decision_time,
            ce.charttime,
            ce.itemid,
            di.label,
            COALESCE(di.unitname, ce.valueuom) AS unit,
            ce.valuenum,
            ce.valueuom
        FROM trial_windows tw
        JOIN mimiciv_icu.chartevents ce
          ON ce.stay_id = tw.stay_id
         AND ce.itemid = 220074
         AND ce.charttime >= tw.decision_time - INTERVAL '1 hour'
         AND ce.charttime <= tw.decision_time + INTERVAL '6 hours'
        LEFT JOIN mimiciv_icu.d_items di
          ON di.itemid = ce.itemid
        WHERE ce.valuenum IS NOT NULL
        ORDER BY tw.trial_id, ce.charttime
        """
        out.append(mimic_psql_csv(query))
    if not out:
        return pd.DataFrame(columns=cols)
    raw = pd.concat(out, ignore_index=True)
    for col in cols:
        if col not in raw.columns:
            raw[col] = np.nan
    return raw[cols]


def mimic_cvp_source_lock() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    h0_cols = ["trial_id", "subject_id", "hadm_id", "stay_id", "decision_time", "decision_hour_after_aki_model"]
    h0 = read_csv(MIMIC_H0_PANEL, usecols=[c for c in h0_cols if c in read_csv(MIMIC_H0_PANEL, nrows=0).columns])
    trials = read_csv(S14_OUT / "S14r3_13_final_applied_weight_by_clone.csv", usecols=["database", "trial_id", "decision_neq", "decision_prior_map_min"])
    trials = trials[trials["database"].eq("MIMIC")].drop_duplicates("trial_id")
    tinfo = h0.drop_duplicates("trial_id").merge(trials, on="trial_id", how="inner")
    tinfo["decision_time_dt"] = pd.to_datetime(tinfo["decision_time"], errors="coerce")
    cvp = fetch_mimic_cvp_chartevents(tinfo)
    cvp["charttime_dt"] = pd.to_datetime(cvp["charttime"], errors="coerce")
    cvp["valuenum"] = pd.to_numeric(cvp["valuenum"], errors="coerce")
    cvp["valid_cvp"] = cvp["valuenum"].between(0, 40)

    grouped = cvp[cvp["valid_cvp"]].groupby("trial_id") if not cvp.empty else None
    records = []
    for rec in tinfo.itertuples(index=False):
        rows = grouped.get_group(str(rec.trial_id)) if grouped is not None and str(rec.trial_id) in grouped.groups else pd.DataFrame()
        t0 = rec.decision_time_dt
        if pd.isna(t0) or rows.empty:
            records.append(
                {
                    "trial_id": rec.trial_id,
                    "stay_id": rec.stay_id,
                    "decision_hour_after_aki": rec.decision_hour_after_aki_model,
                    "decision_neq": rec.decision_neq,
                    "decision_prior_map_min": rec.decision_prior_map_min,
                    "cvp_t0_pm1h_available": 0,
                    "cvp_0_6h_available": 0,
                    "cvp_hourly_windows_available_0_6h": 0,
                    "nearest_t0_cvp": np.nan,
                    "nearest_t0_abs_minutes": np.nan,
                }
            )
            continue
        delta_min = (rows["charttime_dt"] - t0).dt.total_seconds() / 60.0
        t0_pm = rows[delta_min.abs().le(60)]
        win06 = rows[(delta_min >= 0) & (delta_min <= 360)]
        hourly_available = 0
        for h in range(7):
            low = h * 60 - 30
            high = h * 60 + 30
            hourly_available += int(rows[(delta_min >= low) & (delta_min <= high)].shape[0] > 0)
        nearest = rows.iloc[(delta_min.abs()).argsort()[:1]]
        records.append(
            {
                "trial_id": rec.trial_id,
                "stay_id": rec.stay_id,
                "decision_hour_after_aki": rec.decision_hour_after_aki_model,
                "decision_neq": rec.decision_neq,
                "decision_prior_map_min": rec.decision_prior_map_min,
                "cvp_t0_pm1h_available": int(not t0_pm.empty),
                "cvp_0_6h_available": int(not win06.empty),
                "cvp_hourly_windows_available_0_6h": int(hourly_available),
                "nearest_t0_cvp": float(nearest["valuenum"].iloc[0]) if not nearest.empty else np.nan,
                "nearest_t0_abs_minutes": float(abs((nearest["charttime_dt"].iloc[0] - t0).total_seconds() / 60.0)) if not nearest.empty else np.nan,
            }
        )
    trial_cov = pd.DataFrame(records)
    total = len(trial_cov)
    valid_rows = int(cvp["valid_cvp"].sum()) if not cvp.empty else 0
    source = pd.DataFrame(
        [
            {
                "database": "MIMIC",
                "component": "CVP",
                "source": "mimiciv_icu.chartevents direct current-TTE-window query",
                "direct_database_query_available": 1,
                "itemid": 220074,
                "label": cvp["label"].dropna().iloc[0] if "label" in cvp.columns and cvp["label"].notna().any() else "Central Venous Pressure",
                "unit": cvp["unit"].dropna().iloc[0] if "unit" in cvp.columns and cvp["unit"].notna().any() else "mmHg",
                "candidate_rows_in_current_stays": int(len(cvp)),
                "valid_rows_0_to_40_mmhg": valid_rows,
                "invalid_or_extreme_rows": int(len(cvp) - valid_rows),
                "eligible_trials": total,
                "trials_with_cvp_t0_pm1h": int(trial_cov["cvp_t0_pm1h_available"].sum()),
                "pct_trials_with_cvp_t0_pm1h": float(100 * trial_cov["cvp_t0_pm1h_available"].mean()) if total else np.nan,
                "trials_with_cvp_0_6h": int(trial_cov["cvp_0_6h_available"].sum()),
                "pct_trials_with_cvp_0_6h": float(100 * trial_cov["cvp_0_6h_available"].mean()) if total else np.nan,
                "trials_with_all_7_hourly_windows": int((trial_cov["cvp_hourly_windows_available_0_6h"] >= 7).sum()),
                "pct_trials_with_all_7_hourly_windows": float(100 * (trial_cov["cvp_hourly_windows_available_0_6h"] >= 7).mean()) if total else np.nan,
                "mpp_unlock_recommended": int(
                    total > 0
                    and trial_cov["cvp_t0_pm1h_available"].mean() >= 0.80
                    and trial_cov["cvp_0_6h_available"].mean() >= 0.80
                    and (valid_rows / len(cvp) if len(cvp) else 0) >= 0.95
                ),
                "audit_note": "direct PostgreSQL query from mimiciv_icu.chartevents for current harmonized TTE trial windows; raw CVP rows not exported",
            }
        ]
    )
    trial_cov["entry_hour_bin"] = pd.cut(trial_cov["decision_hour_after_aki"], [-0.1, 0, 3, 6, 12, np.inf], labels=["0", "1-3", "4-6", "7-12", ">12"])
    trial_cov["decision_neq_bin"] = pd.qcut(trial_cov["decision_neq"].rank(method="first"), 3, labels=["low", "mid", "high"])
    miss = (
        trial_cov.groupby(["entry_hour_bin", "decision_neq_bin"], observed=False)
        .agg(
            trials=("trial_id", "nunique"),
            t0_pm1h_coverage=("cvp_t0_pm1h_available", "mean"),
            zero_to_6h_coverage=("cvp_0_6h_available", "mean"),
            mean_hourly_windows_available=("cvp_hourly_windows_available_0_6h", "mean"),
            mean_decision_neq=("decision_neq", "mean"),
            mean_decision_prior_map_min=("decision_prior_map_min", "mean"),
        )
        .reset_index()
    )
    return source, trial_cov, miss


def plot_exposure(traj: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharey=True)
    colors = {"A_deintensification": "#1b7837", "B_maintenance": "#762a83"}
    for ax, db in zip(axes, ["MIMIC", "SICdb"]):
        sub = traj[traj["database"].eq(db)]
        for strategy, g in sub.groupby("strategy"):
            g = g.sort_values("hour")
            ax.plot(g["hour"], g["weighted_mean_neq_mcgkgmin"], marker="o", color=colors[strategy], label=STRATEGY_LABELS[strategy])
            ax.fill_between(g["hour"], g["weighted_q25_neq_mcgkgmin"], g["weighted_q75_neq_mcgkgmin"], color=colors[strategy], alpha=0.14)
        ax.set_title(db)
        ax.set_xlabel("Hours since T0")
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("Time-local IPCW-weighted NE-equivalent (mcg/kg/min)")
    axes[1].legend(frameon=False, loc="upper right")
    fig.suptitle("Time-local vasopressor exposure among assignment-risk-set clones", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT / "S4r1_Fig1_time_local_NEq_exposure.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_map(traj: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharey=True)
    colors = {"A_deintensification": "#1b7837", "B_maintenance": "#762a83"}
    handles = labels = None
    for ax, db in zip(axes, ["MIMIC", "SICdb"]):
        sub = traj[traj["database"].eq(db)]
        for strategy, g in sub.groupby("strategy"):
            g = g.sort_values("hour")
            ax.plot(g["hour"], 100 * g["weighted_any_prior_hour_map_lt65"], marker="o", color=colors[strategy], label=f"{STRATEGY_LABELS[strategy]} MAP<65")
            ax.plot(g["hour"], 100 * g["weighted_any_prior_hour_map_lt60"], marker="s", ls="--", alpha=0.65, color=colors[strategy], label=f"{STRATEGY_LABELS[strategy]} MAP<60")
        handles, labels = ax.get_legend_handles_labels()
        ax.set_title(db)
        ax.set_xlabel("Hours since T0")
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("Time-local weighted proportion with prior-hour MAP below threshold (%)")
    if handles:
        fig.legend(handles, labels, frameon=False, loc="lower center", ncol=2, fontsize=7)
    fig.suptitle("Time-local hemodynamic safety signals", y=0.98)
    fig.tight_layout(rect=[0, 0.12, 1, 0.94])
    fig.savefig(OUT / "S4r1_Fig2_time_local_MAP_safety.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_docs(contrast: pd.DataFrame, cvp_source: pd.DataFrame) -> None:
    lines = ["# S4r1 Time-Local Mechanistic Support", ""]
    lines.append("S4r1 is supportive physiology only. It does not re-estimate S2 renal effects or alter sealed IPCW/outcome definitions.")
    lines.append("")
    lines.append("## Time-local exposure")
    for rec in contrast.itertuples(index=False):
        lines.append(
            f"- {rec.database}: A-B time-integrated marginal mean NEq exposure = "
            f"{rec.A_minus_B_time_integrated_marginal_mean_neq_0_6h:.3f} mcg/kg/min-hours; "
            f"A-B ratio exposure = {rec.A_minus_B_time_integrated_marginal_mean_ratio_0_6h:.3f}."
        )
    lines.append("")
    lines.append("## MIMIC CVP source-lock")
    c = cvp_source.iloc[0]
    lines.append(
        f"- MIMIC itemid {c.itemid} ({c.label}, {c.unit}) had CVP within T0+/-1h in "
        f"{c.trials_with_cvp_t0_pm1h}/{c.eligible_trials} trials ({c.pct_trials_with_cvp_t0_pm1h:.1f}%) and within 0-6h in "
        f"{c.trials_with_cvp_0_6h}/{c.eligible_trials} trials ({c.pct_trials_with_cvp_0_6h:.1f}%)."
    )
    if int(c.mpp_unlock_recommended):
        lines.append("- MPP source-lock status: UNLOCK_RECOMMENDED for a separate, prespecified MPP phase.")
    else:
        lines.append(
            "- MPP source-lock status: LOCKED. The available local MIMIC CVP extract does not cover enough "
            "of the current harmonized TTE trials/time windows to support MPP analysis; build a current-cohort "
            "raw chartevents extract before estimating MPP."
        )
    lines.append("")
    lines.append("Do not use S4r1 to modify S2. MPP interaction/effect-modification analysis remains a separate future phase if source-lock is accepted.")
    (OUT / "S4r1_REPORT.md").write_text("\n".join(lines) + "\n")
    (OUT / "README.md").write_text(
        "# S4r1 time-local mechanistic support package\n\n"
        "Contains time-local NEq/MAP supportive physiology and MIMIC CVP source-lock audit. No renal treatment-effect estimation is performed.\n"
    )


def write_passport() -> None:
    rows = [
        {"key": "phase", "value": "S4r1 time-local mechanistic support + MIMIC CVP source-lock"},
        {"key": "treatment_effect_reestimated", "value": "0"},
        {"key": "ipcw_refit", "value": "0"},
        {"key": "renal_outcome_compared", "value": "0"},
        {"key": "trajectory_weighting", "value": "time-local risk set and time-local cumulative IPCW"},
        {"key": "s2r2_status", "value": "SEALED_UNCHANGED"},
    ]
    write_csv("S4r1_00_analysis_passport.csv", pd.DataFrame(rows))


def source_path(path: Path) -> str:
    try:
        if path.exists() and path.is_relative_to(ROOT):
            return str(path.relative_to(ROOT))
    except AttributeError:
        pass
    return path.name


def write_source_lock() -> None:
    deps = [
        ("S13_zip", S13_ZIP),
        ("S14r3_zip", S14_ZIP),
        ("S2r2_zip", S2R2_ZIP),
        ("S4_zip", S4_ZIP),
        ("MIMIC_H0_hourly_panel", MIMIC_H0_PANEL),
        ("MIMIC_CVP_itemid_audit", MIMIC_CVP_ITEM_AUDIT),
    ]
    rows = []
    rows.append(
        {
            "dependency": "MIMIC_CVP_chartevents_direct_query",
            "path": "mimiciv_icu.chartevents itemid=220074 joined to current TTE trial windows",
            "exists": 1,
            "sha256": "database_query_not_file",
        }
    )
    for dep, path in deps:
        rows.append(
            {
                "dependency": dep,
                "path": source_path(path),
                "exists": int(path.exists()),
                "sha256": sha256_file(path) if path.exists() and path.is_file() else "missing",
            }
        )
    write_csv("source_lock_ledger.csv", pd.DataFrame(rows))
    write_csv(
        "version_passport.csv",
        pd.DataFrame(
            [
                {"key": "phase", "value": "S4r1"},
                {"key": "package", "value": PACKAGE_NAME},
                {"key": "date", "value": "2026-09-27"},
            ]
        ),
    )


def write_manifest() -> None:
    rows = []
    for path in sorted(OUT.glob("*")):
        if path.is_file() and path.name != "sha256_manifest.txt":
            rows.append(f"{sha256_file(path)}  {path.name}")
    (OUT / "sha256_manifest.txt").write_text("\n".join(rows) + "\n")


def package_outputs() -> Path:
    zip_path = ROOT / "outputs" / f"{PACKAGE_NAME}.zip"
    if zip_path.exists():
        zip_path.unlink()
    files = [p for p in OUT.glob("*") if p.is_file()]
    extras = [
        ROOT / "src" / "s4r1_time_local_mechanistic_support.py",
        ROOT / "src" / "run_s4r1_time_local_mechanistic_support.sh",
        ROOT / "tests" / "test_s4r1_time_local_mechanistic_support.py",
    ]
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for p in files:
            zf.write(p, p.relative_to(ROOT))
        for p in extras:
            if p.exists():
                zf.write(p, p.relative_to(ROOT))
    review_dir = Path(os.environ.get("S4_REVIEW_DIR", "/example/local/Documents/mimic_cabg_aki_project/output/review_packages"))
    if review_dir.exists():
        shutil.copy2(zip_path, review_dir / zip_path.name)
    return zip_path


def main() -> None:
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True, exist_ok=True)
    write_passport()
    log("loading S14r3 time-local risk rows")
    risk = load_risk_rows()
    points = choose_point_rows(risk)
    log("building time-local point trajectory")
    point_panel = build_point_panel(points)
    write_csv("S4r1_01_time_local_point_panel_audit.csv", point_panel)
    traj = summarize_point_trajectory(point_panel)
    write_csv("S4r1_02_time_local_trajectory.csv", traj)
    log("building time-local interval exposure")
    intervals = build_interval_panel(risk)
    write_csv("S4r1_03_time_local_interval_exposure_panel.csv", intervals)
    by_hour, exposure_summary = summarize_interval_exposure(intervals)
    write_csv("S4r1_04_interval_exposure_by_hour.csv", by_hour)
    write_csv("S4r1_05_time_integrated_exposure_summary.csv", exposure_summary)
    contrast = exposure_contrast(exposure_summary)
    write_csv("S4r1_06_exposure_contrast.csv", contrast)
    log("auditing MIMIC CVP source-lock")
    cvp_source, cvp_trial, cvp_missing = mimic_cvp_source_lock()
    write_csv("S4r1_07_mimic_cvp_source_lock.csv", cvp_source)
    write_csv("S4r1_08_mimic_cvp_trial_coverage_audit.csv", cvp_trial)
    write_csv("S4r1_09_mimic_cvp_missingness_by_entry_severity.csv", cvp_missing)
    plot_exposure(traj)
    plot_map(traj)
    write_docs(contrast, cvp_source)
    write_source_lock()
    write_manifest()
    zip_path = package_outputs()
    log(f"complete: {zip_path}")


if __name__ == "__main__":
    main()

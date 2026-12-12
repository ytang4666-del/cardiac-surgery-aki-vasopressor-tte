#!/usr/bin/env python3
"""S4C-r1 MPP semantic repair.

This phase repairs the supportive MPP physiology definition only. It does not
change the sealed S2 renal effect, the IPCW model, treatment strategies, or
bootstrap inference.

Canonical supportive definition:
    MPP_h = mean MAP in [row_start-1h,row_start)
            - mean CVP in [row_start-1h,row_start)

Baseline h0 therefore uses [T0-1h,T0) only; post-T0 CVP is never used for the
baseline MPP stratification.
"""

from __future__ import annotations

import hashlib
import shutil
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from s0_feasibility import HOUR, ROOT, SICDB_RAW_DIR
from s0_2_harmonized_pressor_gate import prior_hour_map_mean
from s1_2_outcome_assignment_repair import build_inputs
from s2_frozen_effect_estimation import estimate_database
from s4r1_time_local_mechanistic_support import (
    MIMIC_H0_PANEL,
    fetch_mimic_cvp_chartevents,
    weighted_mean,
    weighted_quantile,
)


OUT = ROOT / "outputs" / "phaseS4c_r1_mpp_semantic_repair"
PACKAGE_NAME = "csa_aki_deresus_s4c_r1_mpp_semantic_repair_20260927"

S13_OUT = ROOT / "outputs" / "phaseS1_3r1_terminal_truncation_repair"
S14_OUT = ROOT / "outputs" / "phaseS1_4r3_final_ipcw_seal"
S2R2_OUT = ROOT / "outputs" / "phaseS2r2_competing_risk_repair"
S4C_OUT = ROOT / "outputs" / "phaseS4c_mpp_mechanistic_statistics"

S13_ZIP = ROOT / "outputs" / "csa_aki_deresus_s1_3r1_terminal_truncation_repair_20260927.zip"
S14_ZIP = ROOT / "outputs" / "csa_aki_deresus_s1_4r3_final_ipcw_seal_20260927.zip"
S2R2_ZIP = ROOT / "outputs" / "csa_aki_deresus_s2r2_competing_risk_repair_20260927.zip"
S4C_ZIP = ROOT / "outputs" / "csa_aki_deresus_s4c_mpp_mechanistic_statistics_20260927.zip"

MIMIC_STRATEGY_MAP = {
    "A_deintensification_target": "A_deintensification",
    "B_deferred_maintenance": "B_maintenance",
}
ROW_PRIORITY = {
    "grace_end_boundary": 0,
    "staged_h3_boundary": 0,
    "staged_h4_boundary": 0,
    "staged_h5_boundary": 0,
    "risk_interval": 1,
}


def log(message: str) -> None:
    print(f"[S4C-r1] {message}", flush=True)


def read_csv(path: Path, **kwargs) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path, **kwargs)


def write_csv(name: str, df: pd.DataFrame) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    df.to_csv(path, index=False)
    return path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def window_mean_datetime(rows: pd.DataFrame, end_time: pd.Timestamp, value_col: str = "valuenum") -> float:
    if rows.empty or pd.isna(end_time):
        return np.nan
    charttime = pd.to_datetime(rows["charttime"], errors="coerce")
    start = end_time - pd.Timedelta(hours=1)
    mask = (charttime >= start) & (charttime < end_time)
    vals = pd.to_numeric(rows.loc[mask, value_col], errors="coerce")
    vals = vals[np.isfinite(vals)]
    return float(vals.mean()) if len(vals) else np.nan


def window_mean_numeric(entries: pd.DataFrame, end_time: float, time_col: str = "t_icu_start", value_col: str = "Val") -> float:
    if entries.empty or pd.isna(end_time):
        return np.nan
    start = float(end_time) - HOUR
    t = pd.to_numeric(entries[time_col], errors="coerce")
    vals = pd.to_numeric(entries[value_col], errors="coerce")
    mask = t.ge(start) & t.lt(float(end_time)) & vals.notna()
    vals = vals[mask]
    return float(vals.mean()) if len(vals) else np.nan


def load_trial_info() -> pd.DataFrame:
    h0_cols = ["trial_id", "subject_id", "hadm_id", "stay_id", "decision_time", "decision_hour_after_aki_model"]
    header = read_csv(MIMIC_H0_PANEL, nrows=0).columns
    mimic = read_csv(MIMIC_H0_PANEL, usecols=[c for c in h0_cols if c in header]).drop_duplicates("trial_id")
    mimic = mimic.rename(columns={"decision_hour_after_aki_model": "decision_hour_after_aki"})
    mimic["database"] = "MIMIC"
    mimic["PatientID"] = mimic["subject_id"]
    mimic["CaseID"] = mimic["stay_id"]
    mimic["decision_time_dt"] = pd.to_datetime(mimic["decision_time"], errors="coerce")
    mimic["decision_time_numeric"] = np.nan

    sic = read_csv(
        ROOT / "outputs" / "phaseS1_2_outcome_assignment_repair" / "S12_04_eligible_decision_rows.csv",
        usecols=["trial_id", "CaseID", "PatientID", "decision_hour_after_aki", "decision_t_icu", "ICUOffset", "prior_hour_map_mean"],
    )
    sic["database"] = "SICdb"
    sic["subject_id"] = sic["PatientID"]
    sic["stay_id"] = sic["CaseID"]
    sic["decision_time"] = sic["decision_t_icu"]
    sic["decision_time_numeric"] = pd.to_numeric(sic["decision_t_icu"], errors="coerce")
    sic["decision_time_dt"] = pd.NaT

    cols = [
        "database",
        "trial_id",
        "PatientID",
        "CaseID",
        "subject_id",
        "stay_id",
        "decision_time",
        "decision_time_numeric",
        "decision_time_dt",
        "decision_hour_after_aki",
        "ICUOffset",
        "prior_hour_map_mean",
    ]
    for df in [mimic, sic]:
        for col in cols:
            if col not in df.columns:
                df[col] = np.nan
    return pd.concat([mimic[cols], sic[cols]], ignore_index=True, sort=False)


def load_final_weights() -> pd.DataFrame:
    return read_csv(S14_OUT / "S14r3_13_final_applied_weight_by_clone.csv")


def load_point_rows() -> pd.DataFrame:
    cols = [
        "database",
        "trial_id",
        "clone_id",
        "strategy",
        "decision_time",
        "row_type",
        "row_start",
        "assignment_hour",
        "risk_set_included",
        "subject_id",
        "case_id",
        "previous_cumulative_stabilized_ipcw",
    ]
    rows = read_csv(S14_OUT / "S14r3_02_censor_model_risk_set.csv", usecols=cols)
    rows = rows[rows["risk_set_included"].eq(1) & rows["assignment_hour"].between(0, 6)].copy()
    rows["assignment_hour"] = rows["assignment_hour"].astype(int)
    rows["row_priority"] = rows["row_type"].map(ROW_PRIORITY).fillna(9).astype(int)
    rows = rows.sort_values(["database", "clone_id", "assignment_hour", "row_priority", "row_start"])
    rows = rows.drop_duplicates(["database", "clone_id", "assignment_hour"], keep="first")
    rows["point_weight"] = pd.to_numeric(rows["previous_cumulative_stabilized_ipcw"], errors="coerce").fillna(1.0)
    return rows.drop(columns=["row_priority"])


def load_mimic_map_means() -> pd.DataFrame:
    cols = [
        "trial_id",
        "clone_id",
        "subject_id",
        "assigned_strategy",
        "hour_after_decision",
        "row_type",
        "interval_start",
        "map_mean_prev1h_model",
    ]
    available = read_csv(MIMIC_H0_PANEL, nrows=0).columns
    df = read_csv(MIMIC_H0_PANEL, usecols=[c for c in cols if c in available])
    df["database"] = "MIMIC"
    df["strategy"] = df["assigned_strategy"].map(MIMIC_STRATEGY_MAP)
    df = df[df["strategy"].notna() & df["hour_after_decision"].between(0, 6)].copy()
    df = df.rename(
        columns={
            "hour_after_decision": "assignment_hour",
            "map_mean_prev1h_model": "map_mean_prev1h",
        }
    )
    df["assignment_hour"] = df["assignment_hour"].astype(int)
    df["row_priority"] = df["row_type"].map(ROW_PRIORITY).fillna(9).astype(int)
    df = df.sort_values(["clone_id", "assignment_hour", "row_priority", "interval_start"])
    exact = df.drop_duplicates(["clone_id", "strategy", "assignment_hour", "row_type"], keep="first")
    fallback = df.drop_duplicates(["clone_id", "strategy", "assignment_hour"], keep="first")
    return exact.drop(columns=["row_priority"]), fallback.drop(columns=["row_priority", "row_type"])


def load_mimic_trial_baseline_map_mean() -> pd.DataFrame:
    cols = ["trial_id", "hour_after_decision", "map_mean_prev1h_model"]
    available = read_csv(MIMIC_H0_PANEL, nrows=0).columns
    df = read_csv(MIMIC_H0_PANEL, usecols=[c for c in cols if c in available])
    df = df[df["hour_after_decision"].eq(0)].copy()
    df["baseline_map_mean"] = pd.to_numeric(df["map_mean_prev1h_model"], errors="coerce")
    return df.sort_values("trial_id").drop_duplicates("trial_id")[["trial_id", "baseline_map_mean"]]


def attach_mimic_map_mean(rows: pd.DataFrame) -> pd.DataFrame:
    mimic = rows[rows["database"].eq("MIMIC")].copy()
    if mimic.empty:
        return mimic
    exact, fallback = load_mimic_map_means()
    merged = mimic.merge(
        exact[
            [
                "database",
                "trial_id",
                "clone_id",
                "strategy",
                "subject_id",
                "assignment_hour",
                "row_type",
                "map_mean_prev1h",
            ]
        ],
        on=["database", "trial_id", "clone_id", "strategy", "subject_id", "assignment_hour", "row_type"],
        how="left",
    )
    missing = merged["map_mean_prev1h"].isna()
    if missing.any():
        fill = merged.loc[missing, ["database", "trial_id", "clone_id", "strategy", "subject_id", "assignment_hour"]].merge(
            fallback[["database", "trial_id", "clone_id", "strategy", "subject_id", "assignment_hour", "map_mean_prev1h"]],
            on=["database", "trial_id", "clone_id", "strategy", "subject_id", "assignment_hour"],
            how="left",
        )
        merged.loc[missing, "map_mean_prev1h"] = fill["map_mean_prev1h"].to_numpy()
    return merged


def load_sicdb_cvp(case_ids: set[int], icu_offsets: dict[int, float]) -> pd.DataFrame:
    chunks: list[pd.DataFrame] = []
    path = SICDB_RAW_DIR / "data_float_h.csv.gz"
    for chunk in pd.read_csv(path, chunksize=500_000, usecols=["CaseID", "DataID", "Offset", "Val", "cnt"]):
        chunk = chunk[chunk["DataID"].eq(2018) & chunk["CaseID"].isin(case_ids)].copy()
        if chunk.empty:
            continue
        chunk["Offset"] = pd.to_numeric(chunk["Offset"], errors="coerce")
        chunk["Val"] = pd.to_numeric(chunk["Val"], errors="coerce")
        chunk["ICUOffset"] = chunk["CaseID"].map(icu_offsets)
        chunk["t_icu_start"] = chunk["Offset"] - pd.to_numeric(chunk["ICUOffset"], errors="coerce")
        chunk = chunk[chunk["Val"].between(0, 40) & chunk["t_icu_start"].notna()].copy()
        if not chunk.empty:
            chunks.append(chunk)
    if not chunks:
        return pd.DataFrame(columns=["CaseID", "Offset", "t_icu_start", "Val", "cnt"])
    return pd.concat(chunks, ignore_index=True).sort_values(["CaseID", "t_icu_start"])


def build_cvp_sources(trials: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    mimic_trials = trials[trials["database"].eq("MIMIC")].copy()
    mimic_cvp = fetch_mimic_cvp_chartevents(mimic_trials)
    if not mimic_cvp.empty:
        mimic_cvp["valuenum"] = pd.to_numeric(mimic_cvp["valuenum"], errors="coerce")
        mimic_cvp = mimic_cvp[mimic_cvp["valuenum"].between(0, 40)].copy()
        mimic_cvp["charttime"] = pd.to_datetime(mimic_cvp["charttime"], errors="coerce")
        mimic_cvp["trial_id"] = mimic_cvp["trial_id"].astype(str)

    sic_trials = trials[trials["database"].eq("SICdb")].copy()
    offsets = sic_trials.dropna(subset=["CaseID"]).drop_duplicates("CaseID").set_index("CaseID")["ICUOffset"].to_dict()
    offsets = {int(k): float(v) for k, v in offsets.items() if pd.notna(v)}
    sic_cvp = load_sicdb_cvp(set(offsets.keys()), offsets)
    return mimic_cvp, sic_cvp


def attach_sicdb_map_mean(rows: pd.DataFrame, map_entries) -> pd.DataFrame:
    sic = rows[rows["database"].eq("SICdb")].copy()
    if sic.empty:
        return sic
    vals = []
    for rec in sic.itertuples(index=False):
        vals.append(prior_hour_map_mean(map_entries, int(rec.case_id), float(rec.row_start)))
    sic["map_mean_prev1h"] = vals
    return sic


def build_mpp_panel(point_rows: pd.DataFrame, trials: pd.DataFrame, mimic_cvp: pd.DataFrame, sic_cvp: pd.DataFrame, map_entries) -> pd.DataFrame:
    info_cols = ["database", "trial_id", "decision_time_dt", "decision_time_numeric"]
    panel = point_rows.merge(trials[info_cols].drop_duplicates("trial_id"), on=["database", "trial_id"], how="left")
    panel = pd.concat([attach_mimic_map_mean(panel), attach_sicdb_map_mean(panel, map_entries)], ignore_index=True, sort=False)
    mimic_groups = mimic_cvp.groupby("trial_id") if not mimic_cvp.empty else None
    sic_groups = sic_cvp.groupby("CaseID") if not sic_cvp.empty else None
    cvp_vals = []
    cvp_sources = []
    window_starts = []
    window_ends = []
    for rec in panel.itertuples(index=False):
        if rec.database == "MIMIC":
            g = mimic_groups.get_group(str(rec.trial_id)) if mimic_groups is not None and str(rec.trial_id) in mimic_groups.groups else pd.DataFrame()
            end = pd.Timestamp(rec.decision_time_dt) + pd.to_timedelta(float(rec.row_start) - float(rec.decision_time), unit="s")
            cvp_vals.append(window_mean_datetime(g, end))
            cvp_sources.append("mimic_cvp_point_measurements_mean_in_prior_hour")
            window_starts.append(-60.0)
            window_ends.append(0.0)
        else:
            g = sic_groups.get_group(int(rec.case_id)) if sic_groups is not None and int(rec.case_id) in sic_groups.groups else pd.DataFrame()
            cvp_vals.append(window_mean_numeric(g, float(rec.row_start)))
            cvp_sources.append("sicdb_data_float_h_hourly_mean_cvp_in_prior_hour")
            window_starts.append(-60.0)
            window_ends.append(0.0)
    panel["cvp_mean_prev1h"] = cvp_vals
    panel["cvp_source"] = cvp_sources
    panel["cvp_window_start_relative_minutes"] = window_starts
    panel["cvp_window_end_relative_minutes"] = window_ends
    panel["mpp"] = pd.to_numeric(panel["map_mean_prev1h"], errors="coerce") - pd.to_numeric(panel["cvp_mean_prev1h"], errors="coerce")
    panel["mpp_lt60"] = panel["mpp"].lt(60).where(panel["mpp"].notna(), np.nan)
    panel["mpp_definition"] = "prior-hour mean MAP - prior-hour mean CVP"
    return panel


def build_baseline_mpp(
    trials: pd.DataFrame,
    final: pd.DataFrame,
    mimic_cvp: pd.DataFrame,
    sic_cvp: pd.DataFrame,
) -> pd.DataFrame:
    base = trials.copy()
    decision_neq = final[["database", "trial_id", "decision_neq"]].drop_duplicates(["database", "trial_id"])
    base = base.merge(decision_neq, on=["database", "trial_id"], how="left")

    mimic_map = load_mimic_trial_baseline_map_mean()
    base = base.merge(mimic_map.assign(database="MIMIC"), on=["database", "trial_id"], how="left")
    sic_mask = base["database"].eq("SICdb")
    base.loc[sic_mask, "baseline_map_mean"] = pd.to_numeric(base.loc[sic_mask, "prior_hour_map_mean"], errors="coerce")

    mimic_groups = mimic_cvp.groupby("trial_id") if not mimic_cvp.empty else None
    sic_groups = sic_cvp.groupby("CaseID") if not sic_cvp.empty else None
    cvp_vals = []
    for rec in base.itertuples(index=False):
        if rec.database == "MIMIC":
            g = mimic_groups.get_group(str(rec.trial_id)) if mimic_groups is not None and str(rec.trial_id) in mimic_groups.groups else pd.DataFrame()
            cvp_vals.append(window_mean_datetime(g, pd.Timestamp(rec.decision_time_dt)))
        else:
            g = sic_groups.get_group(int(rec.CaseID)) if sic_groups is not None and int(rec.CaseID) in sic_groups.groups else pd.DataFrame()
            cvp_vals.append(window_mean_numeric(g, float(rec.decision_time_numeric)))
    base["baseline_cvp_mean"] = cvp_vals
    base["baseline_mpp"] = pd.to_numeric(base["baseline_map_mean"], errors="coerce") - pd.to_numeric(base["baseline_cvp_mean"], errors="coerce")
    base["baseline_mpp_observed"] = base["baseline_mpp"].notna().astype(int)
    base["baseline_future_cvp_used"] = 0
    base["mpp_stratum"] = np.where(base["baseline_mpp"].lt(60), "<60", ">=60")
    base.loc[base["baseline_mpp"].isna(), "mpp_stratum"] = "missing"
    keep = [
        "database",
        "trial_id",
        "PatientID",
        "baseline_map_mean",
        "baseline_cvp_mean",
        "baseline_mpp",
        "baseline_mpp_observed",
        "baseline_future_cvp_used",
        "decision_hour_after_aki",
        "decision_neq",
        "mpp_stratum",
    ]
    return base[keep]


def summarize_baseline_mpp(base: pd.DataFrame, final: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    for db, g in base.groupby("database"):
        obs = g[g["baseline_mpp_observed"].eq(1)]
        rows.append(
            {
                "database": db,
                "eligible_trials": int(len(g)),
                "trials_with_baseline_mpp": int(len(obs)),
                "pct_trials_with_baseline_mpp": float(100 * len(obs) / len(g)) if len(g) else np.nan,
                "median_baseline_map_mean": float(obs["baseline_map_mean"].median()) if len(obs) else np.nan,
                "median_baseline_cvp_mean": float(obs["baseline_cvp_mean"].median()) if len(obs) else np.nan,
                "median_baseline_mpp": float(obs["baseline_mpp"].median()) if len(obs) else np.nan,
                "p25_baseline_mpp": float(obs["baseline_mpp"].quantile(0.25)) if len(obs) else np.nan,
                "p75_baseline_mpp": float(obs["baseline_mpp"].quantile(0.75)) if len(obs) else np.nan,
                "pct_mpp_lt60": float(100 * obs["baseline_mpp"].lt(60).mean()) if len(obs) else np.nan,
                "baseline_future_cvp_used": int(g["baseline_future_cvp_used"].max()) if len(g) else 0,
            }
        )
    weights = final[final["retained_uncensored_clone"].eq(1)][
        ["database", "trial_id", "strategy", "final_stabilized_ipcw_truncated_1_99"]
    ].copy()
    merged = weights.merge(base[["database", "trial_id", "mpp_stratum", "baseline_mpp_observed"]], on=["database", "trial_id"], how="left")
    merged = merged[merged["baseline_mpp_observed"].eq(1)]
    strata = []
    for (db, strategy, st), g in merged.groupby(["database", "strategy", "mpp_stratum"], sort=True):
        strata.append(
            {
                "database": db,
                "strategy": strategy,
                "mpp_stratum": st,
                "retained_clones": int(len(g)),
                "unique_trials": int(g["trial_id"].nunique()),
                "weighted_mass": float(g["final_stabilized_ipcw_truncated_1_99"].sum()),
                "analysis_scope": "exploratory_complete_case_mpp_distribution",
            }
        )
    return pd.DataFrame(rows), pd.DataFrame(strata)


def source_lock(base_summary: pd.DataFrame, mimic_cvp: pd.DataFrame, sic_cvp: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for db, source, raw_rows in [
        ("MIMIC", "mimiciv_icu.chartevents itemid=220074 Central Venous Pressure mmHg; point values averaged within window", len(mimic_cvp)),
        ("SICdb", "data_float_h DataID=2018 CentralVenousPressure mmHg; hourly aggregate Val treated as window mean", len(sic_cvp)),
    ]:
        s = base_summary[base_summary["database"].eq(db)].iloc[0]
        rows.append(
            {
                "database": db,
                "source": source,
                "eligible_trials": int(s["eligible_trials"]),
                "trials_with_baseline_mpp": int(s["trials_with_baseline_mpp"]),
                "pct_trials_with_baseline_mpp": float(s["pct_trials_with_baseline_mpp"]),
                "raw_valid_cvp_rows": int(raw_rows),
                "baseline_future_cvp_used": int(s["baseline_future_cvp_used"]),
                "mpp_window_definition": "[row_start-1h,row_start) mean MAP minus mean CVP",
                "mpp_analysis_unlocked": int(float(s["pct_trials_with_baseline_mpp"]) >= 70.0 and int(s["baseline_future_cvp_used"]) == 0),
            }
        )
    rows.append(
        {
            "database": "cross_database_common_gate",
            "source": "MIMIC itemid 220074 + SICdb DataID 2018",
            "eligible_trials": int(base_summary["eligible_trials"].sum()),
            "trials_with_baseline_mpp": int(base_summary["trials_with_baseline_mpp"].sum()),
            "pct_trials_with_baseline_mpp": float(base_summary["trials_with_baseline_mpp"].sum() / base_summary["eligible_trials"].sum() * 100),
            "raw_valid_cvp_rows": int(len(mimic_cvp) + len(sic_cvp)),
            "baseline_future_cvp_used": int(base_summary["baseline_future_cvp_used"].max()),
            "mpp_window_definition": "[row_start-1h,row_start) mean MAP minus mean CVP",
            "mpp_analysis_unlocked": int((base_summary["pct_trials_with_baseline_mpp"] >= 70).all() and int(base_summary["baseline_future_cvp_used"].max()) == 0),
        }
    )
    return pd.DataFrame(rows)


def summarize_mpp_trajectory(panel: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (db, strategy, hour), g in panel.groupby(["database", "strategy", "assignment_hour"], sort=True):
        obs = g[g["mpp"].notna()].copy()
        w = obs["point_weight"].astype(float) if not obs.empty else pd.Series(dtype=float)
        rows.append(
            {
                "database": db,
                "strategy": strategy,
                "hour": int(hour),
                "risk_rows": int(len(g)),
                "mpp_observed_rows": int(len(obs)),
                "mpp_coverage_percent": float(100 * len(obs) / len(g)) if len(g) else np.nan,
                "unique_patients_observed": int(obs["subject_id"].nunique()) if "subject_id" in obs else np.nan,
                "weighted_mean_map_mean": weighted_mean(obs["map_mean_prev1h"], w) if len(obs) else np.nan,
                "weighted_mean_cvp_mean": weighted_mean(obs["cvp_mean_prev1h"], w) if len(obs) else np.nan,
                "weighted_mean_mpp": weighted_mean(obs["mpp"], w) if len(obs) else np.nan,
                "weighted_median_mpp": weighted_quantile(obs["mpp"], w, 0.5) if len(obs) else np.nan,
                "weighted_mpp_lt60_proportion": weighted_mean(obs["mpp_lt60"].astype(float), w) if len(obs) else np.nan,
                "weight_definition": "time-local previous cumulative IPCW",
                "mpp_definition": "mean MAP - mean CVP in same prior-hour window",
                "analysis_scope": "supportive_mpp_trajectory_not_mediator_adjusted",
            }
        )
    return pd.DataFrame(rows)


def component_contrast(traj: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (db, hour), g in traj.groupby(["database", "hour"], sort=True):
        if set(g["strategy"]) < {"A_deintensification", "B_maintenance"}:
            continue
        a = g[g["strategy"].eq("A_deintensification")].iloc[0]
        b = g[g["strategy"].eq("B_maintenance")].iloc[0]
        rows.append(
            {
                "database": db,
                "hour": int(hour),
                "A_minus_B_MAP_mean": float(a["weighted_mean_map_mean"] - b["weighted_mean_map_mean"]),
                "A_minus_B_CVP_mean": float(a["weighted_mean_cvp_mean"] - b["weighted_mean_cvp_mean"]),
                "A_minus_B_MPP": float(a["weighted_mean_mpp"] - b["weighted_mean_mpp"]),
                "A_minus_B_MPP_lt60_proportion": float(a["weighted_mpp_lt60_proportion"] - b["weighted_mpp_lt60_proportion"]),
                "analysis_scope": "descriptive_time_local_component_contrast",
            }
        )
    return pd.DataFrame(rows)


def supportive_mpp_effect_table(base: pd.DataFrame) -> pd.DataFrame:
    assignment = pd.concat(
        [
            read_csv(S13_OUT / "S13_03_canonical_assignment_panel_mimic.csv"),
            read_csv(S13_OUT / "S13_04_canonical_assignment_panel_sicdb.csv"),
        ],
        ignore_index=True,
        sort=False,
    )
    risk = read_csv(S14_OUT / "S14r3_02_censor_model_risk_set.csv")
    final = read_csv(S14_OUT / "S14r3_13_final_applied_weight_by_clone.csv")
    clones = read_csv(S13_OUT / "S13_16_clone_outcome_dataset.csv")
    observed = base[base["baseline_mpp_observed"].eq(1)].copy()
    rows = []
    for db in ["MIMIC", "SICdb"]:
        db_base = observed[observed["database"].eq(db)]
        strata = {
            "observed_overall": set(db_base["trial_id"]),
            "<60": set(db_base.loc[db_base["baseline_mpp"].lt(60), "trial_id"]),
            ">=60": set(db_base.loc[db_base["baseline_mpp"].ge(60), "trial_id"]),
        }
        for st, trial_ids in strata.items():
            if not trial_ids:
                continue
            a = assignment[assignment["database"].eq(db) & assignment["trial_id"].isin(trial_ids)].copy()
            r = risk[risk["database"].eq(db) & risk["trial_id"].isin(trial_ids)].copy()
            f = final[final["database"].eq(db) & final["trial_id"].isin(trial_ids)].copy()
            c = clones[clones["database"].eq(db) & clones["trial_id"].isin(trial_ids)].copy()
            if a.empty or f.empty or c.empty:
                continue
            est, _, _ = estimate_database(a, r, f, c, db, "1_99")
            rows.append(
                {
                    "database": db,
                    "mpp_stratum": st,
                    "observed_trials": int(len(trial_ids)),
                    "observed_patients": int(db_base.loc[db_base["trial_id"].isin(trial_ids), "PatientID"].nunique()),
                    "A_risk_percent": float(100 * est["strategy_A_risk_7d"]),
                    "B_risk_percent": float(100 * est["strategy_B_risk_7d"]),
                    "RD_percentage_points": float(100 * est["risk_difference"]),
                    "RR": float(est["risk_ratio"]),
                    "analysis_scope": "exploratory_supportive_mpp_stratified_reuse_of_sealed_S2_AJ_no_new_bootstrap",
                }
            )
    return pd.DataFrame(rows)


def plot_components(traj: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0), sharex=True)
    colors = {"A_deintensification": "#1b7837", "B_maintenance": "#762a83"}
    metrics = [
        ("weighted_mean_map_mean", "Mean MAP (mmHg)"),
        ("weighted_mean_cvp_mean", "Mean CVP (mmHg)"),
        ("weighted_mean_mpp", "MPP = MAP - CVP (mmHg)"),
    ]
    for ax, (metric, ylabel) in zip(axes, metrics):
        for db, ls in [("MIMIC", "-"), ("SICdb", "--")]:
            sub = traj[traj["database"].eq(db)]
            for strategy, g in sub.groupby("strategy"):
                label = f"{db} {strategy}" if metric == "weighted_mean_mpp" else None
                ax.plot(g["hour"], g[metric], marker="o", linestyle=ls, color=colors[strategy], alpha=0.85, label=label)
        if metric == "weighted_mean_mpp":
            ax.axhline(60, color="#555555", linestyle=":", linewidth=1)
        ax.set_xlabel("Hours since T0")
        ax.set_ylabel(ylabel)
        ax.grid(alpha=0.2)
    handles, labels = axes[-1].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="lower center", ncol=2)
    fig.tight_layout(rect=[0, 0.16, 1, 0.98])
    fig.savefig(OUT / "S4Cr1_Fig1_mean_window_MPP_components.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_passport() -> None:
    write_csv(
        "S4Cr1_00_analysis_passport.csv",
        pd.DataFrame(
            [
                {"key": "phase", "value": "S4C-r1 MPP semantic repair"},
                {"key": "analysis_role", "value": "supportive_mpp_mechanistic_statistics"},
                {"key": "primary_s2_effect_modified", "value": "0"},
                {"key": "primary_ipcw_modified", "value": "0"},
                {"key": "new_bootstrap_inference", "value": "0"},
                {"key": "mpp_definition", "value": "prior-hour mean MAP minus prior-hour mean CVP"},
                {"key": "baseline_cvp_window", "value": "[T0-1h,T0)"},
                {"key": "trajectory_window", "value": "[row_start-1h,row_start)"},
                {"key": "future_baseline_cvp_allowed", "value": "0"},
                {"key": "mpp_strata_role", "value": "exploratory_supportive_not_confirmatory_effect_modification"},
            ]
        ),
    )


def write_docs(base_summary: pd.DataFrame, contrast: pd.DataFrame, effect: pd.DataFrame) -> None:
    lines = ["# S4C-r1 MPP Semantic Repair", ""]
    lines.append("This phase repairs MPP semantics only. The sealed S2r2 renal effect, IPCW model, and bootstrap inference are unchanged.")
    lines.append("")
    lines.append("## Definition")
    lines.append("- Baseline h0 MPP uses only [T0-1h,T0).")
    lines.append("- Time-local MPP uses mean MAP and mean CVP from the same prior-hour window: [row_start-1h,row_start).")
    lines.append("- MPP-stratified renal estimates remain exploratory/supportive and introduce no new P values or bootstrap inference.")
    lines.append("")
    lines.append("## Baseline MPP Coverage")
    for rec in base_summary.itertuples(index=False):
        lines.append(
            f"- {rec.database}: {rec.trials_with_baseline_mpp}/{rec.eligible_trials} trials "
            f"({rec.pct_trials_with_baseline_mpp:.1f}%) have baseline MPP; median MPP {rec.median_baseline_mpp:.1f} mmHg."
        )
    lines.append("")
    lines.append("## h6 Component Contrast (A-B)")
    h6 = contrast[contrast["hour"].eq(6)]
    for rec in h6.itertuples(index=False):
        lines.append(
            f"- {rec.database}: MAP {rec.A_minus_B_MAP_mean:+.2f} mmHg, CVP {rec.A_minus_B_CVP_mean:+.2f} mmHg, "
            f"MPP {rec.A_minus_B_MPP:+.2f} mmHg."
        )
    lines.append("")
    lines.append("## Exploratory MPP-Stratified Renal Estimates")
    for rec in effect.itertuples(index=False):
        lines.append(f"- {rec.database} {rec.mpp_stratum}: RD {rec.RD_percentage_points:.1f} pp, RR {rec.RR:.2f}.")
    lines.append("")
    lines.append("Interpretation: MPP results support physiologic plausibility only; they do not prove mediation or define a confirmatory effect modifier.")
    (OUT / "S4Cr1_REPORT.md").write_text("\n".join(lines) + "\n")
    (OUT / "README.md").write_text(
        "# S4C-r1 MPP semantic repair\n\n"
        "Supportive mean-window MPP physiology analysis. S2r2 primary effect remains sealed and unchanged.\n"
    )
    (OUT / "version_passport.csv").write_text(
        "key,value\nphase,S4C-r1 MPP semantic repair\nprimary_s2_effect_modified,0\nprimary_ipcw_modified,0\n"
    )


def write_source_lock() -> None:
    deps = [
        ("S13_zip", S13_ZIP),
        ("S14r3_zip", S14_ZIP),
        ("S2r2_zip", S2R2_ZIP),
        ("S4C_original_zip", S4C_ZIP),
    ]
    rows = [
        {
            "dependency": "MIMIC_CVP_chartevents_direct_query",
            "path": "mimiciv_icu.chartevents itemid=220074",
            "exists": 1,
            "sha256": "database_query_not_file",
        },
        {
            "dependency": "SICdb_CVP_raw_data_float_h",
            "path": "raw/sicDB-1.0.8/data_float_h.csv.gz DataID=2018",
            "exists": 1,
            "sha256": "restricted_raw_not_packaged",
        },
    ]
    for dep, path in deps:
        rows.append(
            {
                "dependency": dep,
                "path": str(path.relative_to(ROOT)) if path.exists() and str(path).startswith(str(ROOT)) else str(path),
                "exists": int(path.exists()),
                "sha256": sha256_file(path) if path.exists() else "missing",
            }
        )
    write_csv("source_lock_ledger.csv", pd.DataFrame(rows))


def write_manifest_and_zip() -> Path:
    manifest = []
    for path in sorted(OUT.iterdir()):
        if path.is_file() and path.name != "sha256_manifest.txt":
            manifest.append(f"{sha256_file(path)} {path.name}")
    (OUT / "sha256_manifest.txt").write_text("\n".join(manifest) + "\n")
    zip_path = ROOT / "outputs" / f"{PACKAGE_NAME}.zip"
    if zip_path.exists():
        zip_path.unlink()
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as z:
        for path in sorted(OUT.iterdir()):
            if path.is_file():
                z.write(path, arcname=f"{OUT.name}/{path.name}")
        for rel in [
            "src/s4c_r1_mpp_semantic_repair.py",
            "src/s4r1_time_local_mechanistic_support.py",
            "tests/test_s4c_r1_mpp_semantic_repair.py",
        ]:
            z.write(ROOT / rel, arcname=rel)
    return zip_path


def main() -> None:
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True, exist_ok=True)

    log("loading sealed trial, weight, and assignment-risk inputs")
    trials = load_trial_info()
    final = load_final_weights()
    point_rows = load_point_rows()

    log("loading source-locked CVP and SICdb MAP entries")
    mimic_cvp, sic_cvp = build_cvp_sources(trials)
    _, _, _, _, _, map_entries, _, _, _ = build_inputs()

    log("building same-window mean MAP/CVP/MPP panel")
    mpp_panel = build_mpp_panel(point_rows, trials, mimic_cvp, sic_cvp, map_entries)
    base = build_baseline_mpp(trials, final, mimic_cvp, sic_cvp)
    base_summary, strata = summarize_baseline_mpp(base, final)
    lock = source_lock(base_summary, mimic_cvp, sic_cvp)
    traj = summarize_mpp_trajectory(mpp_panel)
    contrast = component_contrast(traj)

    log("building exploratory MPP-stratified supportive renal estimates")
    effect = supportive_mpp_effect_table(base)

    write_passport()
    write_csv("S4Cr1_01_mpp_source_lock.csv", lock)
    write_csv("S4Cr1_02_baseline_mpp_summary.csv", base_summary)
    write_csv("S4Cr1_02b_baseline_mpp_strata.csv", strata)
    write_csv("S4Cr1_03_time_local_mpp_trajectory.csv", traj)
    write_csv("S4Cr1_04_mpp_component_contrast.csv", contrast)
    write_csv("S4Cr1_05_exploratory_mpp_stratified_estimates.csv", effect)
    plot_components(traj)
    write_docs(base_summary, contrast, effect)
    write_source_lock()
    zip_path = write_manifest_and_zip()
    log(f"complete: {zip_path}")


if __name__ == "__main__":
    main()

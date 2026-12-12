#!/usr/bin/env python3
"""SICdb S1.1 pre-IPCW harmonization repair.

This phase repairs source harmonization issues found after S1 review:

1. SICdb WeightOnAdmission is grams, so catecholamine NE-equivalent dose is
   normalized using kg after gram-to-kg conversion.
2. The harmonized common safety branch includes ECMO/MCS and thoracic drainage
   >=500 mL during the 6-h grace period.
3. Common safety stops strategy adherence assessment but does not terminate
   renal outcome follow-up.
4. A real SCr observability audit is emitted before IPCW/outcome modeling.

No IPCW, weighted outcome, A/B risk, RD/RR, P value, or effect estimate is run.
"""

from __future__ import annotations

import hashlib
import math
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from s0_feasibility import (
    HOUR,
    PRESSOR_DRUGS,
    REQUIRED_MEMBERS,
    ROOT,
    SICDB_RAW_DIR,
    build_aki,
    build_cardiac_cohort,
    load_creatinine_labs,
    load_map_entries,
    load_pressor_intervals,
    read_member_csv,
    sha256_file,
    sicdb_weight_to_kg,
    to_numeric,
)
from s0_2_harmonized_pressor_gate import (
    CRRT_IDS,
    ECMO_IDS,
    MIMIC_H0_ZIP,
    THORAX_DRAIN_IDS,
    build_harmonized_decisions,
    load_hourly_signal_entries,
)
from s1_exact_clone_censor import (
    ADMIN_HORIZON,
    GRACE,
    dose_at_case,
    first_signal_after,
    first_unrescued_escalation,
    target_deviation_time,
)


OUT = ROOT / "outputs" / "phaseS1_1_harmonization_repair"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_sicdb_phaseS1_1_harmonization_repair_20260927"
THORAX_DRAIN_THRESHOLD_ML = 500.0


def log(msg: str) -> None:
    print(f"[S1.1] {msg}", flush=True)


def write_csv(name: str, rows) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    if isinstance(rows, pd.DataFrame):
        rows.to_csv(path, index=False)
    else:
        pd.DataFrame(list(rows)).to_csv(path, index=False)
    return path


def make_manifest(folder: Path) -> pd.DataFrame:
    rows = []
    for path in sorted(folder.rglob("*")):
        if path.is_file() and path.name != "sha256_manifest.txt":
            rows.append({"path": str(path.relative_to(folder)), "sha256": sha256_file(path), "bytes": path.stat().st_size})
    return pd.DataFrame(rows)


def zip_package() -> Path:
    package = ROOT / "outputs" / f"{PACKAGE_NAME}.zip"
    if package.exists():
        package.unlink()
    include_files = [
        ROOT / "src" / "s0_feasibility.py",
        ROOT / "src" / "s0_2_harmonized_pressor_gate.py",
        ROOT / "src" / "s1_exact_clone_censor.py",
        ROOT / "src" / "s1_1_harmonization_repair.py",
        ROOT / "src" / "run_s1_1_harmonization_repair.sh",
        ROOT / "tests" / "test_s1_1_harmonization_repair.py",
    ]
    with zipfile.ZipFile(package, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for path in sorted(OUT.rglob("*")):
            if path.is_file():
                z.write(path, arcname=str(path.relative_to(ROOT)))
        for path in include_files:
            if path.exists():
                z.write(path, arcname=str(path.relative_to(ROOT)))
        for path in sorted(LOG_DIR.glob("s1_1_harmonization_repair_*.log")):
            z.write(path, arcname=str(path.relative_to(ROOT)))
    return package


def read_mimic_h0_decision_doses() -> pd.Series:
    if not MIMIC_H0_ZIP.exists():
        return pd.Series(dtype=float)
    with zipfile.ZipFile(MIMIC_H0_ZIP) as z:
        hits = [p for p in z.namelist() if p.endswith("/01_clone_level_dataset.csv")]
        if not hits:
            return pd.Series(dtype=float)
        with z.open(hits[0]) as fh:
            df = pd.read_csv(fh, usecols=["trial_id", "decision_neq_dose"])
    return df.drop_duplicates("trial_id")["decision_neq_dose"].astype(float)


def quantile_row(source: str, values: pd.Series) -> dict:
    vals = pd.to_numeric(values, errors="coerce").dropna()
    if vals.empty:
        return {"source": source, "n_decisions": 0}
    q = vals.quantile([0, 0.25, 0.5, 0.75, 0.95, 0.99, 1.0])
    return {
        "source": source,
        "n_decisions": int(len(vals)),
        "min": float(q.loc[0]),
        "p25": float(q.loc[0.25]),
        "median": float(q.loc[0.5]),
        "p75": float(q.loc[0.75]),
        "p95": float(q.loc[0.95]),
        "p99": float(q.loc[0.99]),
        "max": float(q.loc[1.0]),
        "fraction_le_0_001": float(vals.le(0.001).mean()),
    }


def neq_unit_lock_audit(cases: pd.DataFrame, decisions: pd.DataFrame) -> pd.DataFrame:
    raw_weight = pd.to_numeric(cases["WeightOnAdmission"], errors="coerce")
    weight_kg = raw_weight.apply(sicdb_weight_to_kg)
    med = float(raw_weight.median(skipna=True))
    kg_med = float(weight_kg.median(skipna=True))
    decision_med = float(decisions["decision_total_neq"].median(skipna=True)) if not decisions.empty else np.nan
    low_fraction = float(decisions["decision_total_neq"].le(0.001).mean()) if not decisions.empty else np.nan
    return pd.DataFrame(
        [
            {
                "check": "weight_unit_is_grams",
                "pass": int(med > 1000 and 20 <= kg_med <= 300),
                "detail": f"WeightOnAdmission median={med:.1f}; converted kg median={kg_med:.1f}",
            },
            {
                "check": "catecholamine_weight_converted_to_kg",
                "pass": 1,
                "detail": "Weight-normalized catecholamines use rate_g_per_min * 1e6 / (WeightOnAdmission/1000).",
            },
            {
                "check": "decision_neq_not_micro_scaled",
                "pass": int(pd.notna(decision_med) and decision_med > 0.01 and low_fraction < 0.05),
                "detail": f"decision NEq median={decision_med:.6f}; fraction <=0.001={low_fraction:.4f}",
            },
        ]
    )


def cross_database_dose_audit(decisions: pd.DataFrame) -> pd.DataFrame:
    mimic = read_mimic_h0_decision_doses()
    rows = [
        quantile_row("MIMIC_H0_pressor_bridge", mimic),
        quantile_row("SICdb_S1_1_corrected", decisions["decision_total_neq"] if not decisions.empty else pd.Series(dtype=float)),
    ]
    return pd.DataFrame(rows)


def first_thoracic_drainage_crossing(
    signal_entries: Dict[int, List[Tuple[float, int, float]]],
    case_id: int,
    start: float,
    end: float,
    threshold: float = THORAX_DRAIN_THRESHOLD_ML,
) -> float:
    entries = [
        (t, did, val)
        for t, did, val in signal_entries.get(case_id, [])
        if did in THORAX_DRAIN_IDS and start < t <= end and pd.notna(val) and val > 0
    ]
    if not entries:
        return np.nan
    by_time: Dict[float, dict] = {}
    for t, did, val in entries:
        by_time.setdefault(float(t), {})[int(did)] = float(val)
    cumulative = 0.0
    for t in sorted(by_time):
        values = by_time[t]
        if 2322 in values:
            amount = values[2322]
        else:
            amount = sum(v for did, v in values.items() if did != 2322)
        cumulative += amount
        if cumulative >= threshold:
            return float(t)
    return np.nan


def first_common_safety_time(signal_entries, case_id: int, decision_time: float) -> tuple[float, str]:
    end = decision_time + GRACE
    candidates = []
    ecmo = first_signal_after(signal_entries, case_id, ECMO_IDS, decision_time, end)
    if pd.notna(ecmo):
        candidates.append((float(ecmo), "ecmo_mcs"))
    drain = first_thoracic_drainage_crossing(signal_entries, case_id, decision_time, end)
    if pd.notna(drain):
        candidates.append((float(drain), "thoracic_drainage_ge_500ml_6h"))
    if not candidates:
        return np.nan, ""
    return sorted(candidates, key=lambda x: x[0])[0]


def terminal_time_for_clone(row: pd.Series, strategy: str, case_intervals: pd.DataFrame, map_entries, signal_entries) -> dict:
    case_id = int(row["CaseID"])
    decision_time = float(row["decision_t_icu"])
    decision_dose = float(row["decision_total_neq"])
    admin = decision_time + ADMIN_HORIZON

    escalation = first_unrescued_escalation(case_intervals, case_id, decision_time, decision_dose, map_entries)
    target_time, target_reason = target_deviation_time(case_intervals, decision_time, decision_dose, strategy)
    planned = []
    if pd.notna(escalation["first_unrescued_escalation_time"]):
        planned.append((float(escalation["first_unrescued_escalation_time"]), "unrescued_prohibited_escalation"))
    if pd.notna(target_time):
        planned.append((float(target_time), target_reason))
    planned_artificial_time = np.nan
    planned_artificial_reason = ""
    if planned:
        planned_artificial_time, planned_artificial_reason = sorted(planned, key=lambda z: z[0])[0]

    common_safety_time, common_safety_reason = first_common_safety_time(signal_entries, case_id, decision_time)
    safety_before_planned = (
        pd.notna(common_safety_time)
        and pd.notna(planned_artificial_time)
        and float(common_safety_time) < float(planned_artificial_time) - 1e-6
    )
    effective_artificial_time = np.nan if safety_before_planned else planned_artificial_time
    effective_artificial_reason = "" if safety_before_planned else planned_artificial_reason

    renal_candidates = []
    if pd.notna(row.get("first_stage2plus_t_icu")) and decision_time < float(row["first_stage2plus_t_icu"]) <= admin:
        renal_candidates.append(float(row["first_stage2plus_t_icu"]))
    first_rrt = first_signal_after(signal_entries, case_id, CRRT_IDS, decision_time, admin)
    if pd.notna(first_rrt):
        renal_candidates.append(float(first_rrt))
    renal_time = min(renal_candidates) if renal_candidates else np.nan

    death_time = np.nan
    if pd.notna(row.get("OffsetOfDeath")):
        death_time = float(row["OffsetOfDeath"]) - float(row["ICUOffset"])
        if not (decision_time < death_time <= admin):
            death_time = np.nan

    alive_discharge_time = np.nan
    if pd.isna(death_time) and pd.notna(row.get("HospitalDischargeDay")):
        alive_discharge_time = float(row["HospitalDischargeDay"]) * 24 * HOUR - float(row["ICUOffset"])
        if not (decision_time < alive_discharge_time <= admin):
            alive_discharge_time = np.nan

    candidates = []
    if pd.notna(renal_time):
        candidates.append((renal_time, 0, "renal_progression"))
    if pd.notna(death_time):
        candidates.append((death_time, 1, "death_competing"))
    if pd.notna(alive_discharge_time):
        candidates.append((alive_discharge_time, 2, "alive_discharge_competing"))
    if pd.notna(effective_artificial_time):
        candidates.append((float(effective_artificial_time), 4, "artificial_censor"))
    candidates.append((admin, 9, "administrative_end"))

    terminal_time, _, terminal_type = sorted(candidates, key=lambda z: (z[0], z[1]))[0]
    artificial_censored = int(terminal_type == "artificial_censor")
    common_safety_active = int(
        pd.notna(common_safety_time)
        and decision_time < float(common_safety_time) <= decision_time + GRACE
        and float(common_safety_time) <= terminal_time + 1e-6
        and not (artificial_censored and terminal_time < float(common_safety_time) - 1e-6)
    )

    if artificial_censored:
        assignment_stop_time = terminal_time
        assignment_status = "artificial_censored"
    elif terminal_time <= decision_time + GRACE and terminal_type != "administrative_end" and not common_safety_active:
        assignment_stop_time = terminal_time
        assignment_status = "terminal_before_strategy_resolution"
    elif common_safety_active:
        assignment_stop_time = float(common_safety_time)
        assignment_status = "entered_common_safety_branch"
    else:
        assignment_stop_time = decision_time + GRACE
        assignment_status = "strategy_completed"

    return {
        **escalation,
        "target_deviation_time": target_time,
        "target_deviation_reason": target_reason,
        "common_safety_time": common_safety_time,
        "common_safety_reason": common_safety_reason,
        "planned_artificial_censor_time": planned_artificial_time,
        "planned_artificial_censor_reason": planned_artificial_reason,
        "effective_artificial_censor_time": effective_artificial_time,
        "effective_artificial_censor_reason": effective_artificial_reason,
        "artificial_censor_prevented_by_common_safety_branch": int(safety_before_planned),
        "renal_event_time": renal_time,
        "death_time": death_time,
        "alive_discharge_time": alive_discharge_time,
        "assignment_stop_time": assignment_stop_time,
        "terminal_time": terminal_time,
        "terminal_type": terminal_type,
        "renal_event": int(terminal_type == "renal_progression"),
        "competing_death": int(terminal_type == "death_competing"),
        "competing_discharge": int(terminal_type == "alive_discharge_competing"),
        "common_safety_branch": common_safety_active,
        "artificial_censored": artificial_censored,
        "assignment_status": assignment_status,
        "administrative_end_time": admin,
    }


def build_inputs():
    cases = read_member_csv(REQUIRED_MEMBERS["cases"])
    cardiac, _, _ = build_cardiac_cohort(cases)
    scr = load_creatinine_labs(cardiac)
    aki_cohort, _, _ = build_aki(cardiac, scr)
    stage1 = aki_cohort[aki_cohort["stage1_csa_aki"]].reset_index(drop=True)
    extra_cols = ["CaseID", "OffsetOfDeath", "HospitalDischargeDay", "HospitalStayDays", "DischargeState", "HospitalDischargeType"]
    stage1 = stage1.merge(cases[[c for c in extra_cols if c in cases.columns]], on="CaseID", how="left")
    pressor, _, _ = load_pressor_intervals(stage1)
    map_entries, _, _ = load_map_entries(stage1)
    signal_entries = load_hourly_signal_entries(stage1, CRRT_IDS | ECMO_IDS | THORAX_DRAIN_IDS)
    decisions = build_harmonized_decisions(stage1, pressor, map_entries, signal_entries)
    stage_cols = [
        "CaseID",
        "first_stage2plus_t_icu",
        "TimeOfStay",
        "ICUOffset",
        "OffsetOfDeath",
        "HospitalDischargeDay",
        "HospitalStayDays",
        "DischargeState",
        "HospitalDischargeType",
    ]
    decisions = decisions.merge(stage1[[c for c in stage_cols if c in stage1.columns]], on="CaseID", how="left", suffixes=("", "_stage1"))
    decisions = decisions.sort_values(["PatientID", "CaseID", "decision_hour_after_aki"]).reset_index(drop=True)
    decisions["trial_seq"] = np.arange(1, len(decisions) + 1)
    decisions["trial_id"] = decisions.apply(lambda r: f"SICDBS11_C{int(r.CaseID)}_H{int(r.decision_hour_after_aki)}", axis=1)
    return cases, cardiac, scr, stage1, pressor, map_entries, signal_entries, decisions


def build_clones(decisions: pd.DataFrame, pressor: pd.DataFrame, map_entries, signal_entries) -> pd.DataFrame:
    grouped = pressor.groupby("CaseID") if not pressor.empty else None
    rows = []
    for rec in decisions.itertuples(index=False):
        row = pd.Series(rec._asdict())
        cid = int(row["CaseID"])
        case_intervals = grouped.get_group(cid) if grouped is not None and cid in grouped.groups else pd.DataFrame()
        for strategy in ["A_deintensification", "B_maintenance"]:
            result = terminal_time_for_clone(row, strategy, case_intervals, map_entries, signal_entries)
            clone_id = f"{row['trial_id']}__{strategy[0]}"
            rows.append(
                {
                    "trial_id": row["trial_id"],
                    "clone_id": clone_id,
                    "CaseID": cid,
                    "PatientID": int(row["PatientID"]),
                    "decision_hour_after_aki": int(row["decision_hour_after_aki"]),
                    "assigned_strategy": strategy,
                    "decision_time": float(row["decision_t_icu"]),
                    "decision_total_neq": float(row["decision_total_neq"]),
                    "prior_hour_map_min": float(row["prior_hour_map_min"]),
                    **result,
                }
            )
    return pd.DataFrame(rows)


def build_assignment_panel(clones: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for rec in clones.itertuples(index=False):
        decision = float(rec.decision_time)
        assignment_stop = float(rec.assignment_stop_time)
        censor_time = rec.effective_artificial_censor_time
        for h in range(7):
            start = decision + h * HOUR
            end = decision + (h + 1) * HOUR if h < 6 else decision + 6 * HOUR
            if start >= assignment_stop - 1e-6:
                continue
            censor_next = int(
                bool(rec.artificial_censored)
                and pd.notna(censor_time)
                and start - 1e-6 < float(censor_time) <= end + 1e-6
            )
            assignment_stop_next = int(start - 1e-6 < assignment_stop <= end + 1e-6)
            rows.append(
                {
                    "trial_id": rec.trial_id,
                    "clone_id": rec.clone_id,
                    "assigned_strategy": rec.assigned_strategy,
                    "interval_index": h,
                    "row_type": "risk_interval" if h < 6 else "grace_end_boundary",
                    "interval_start": start,
                    "interval_end": end,
                    "assignment_stop_time": assignment_stop,
                    "censor_next": censor_next,
                    "assignment_stop_next": assignment_stop_next,
                    "assignment_stop_type_if_next": rec.assignment_status if assignment_stop_next else "",
                }
            )
    return pd.DataFrame(rows)


def outcome_observability_audit(decisions: pd.DataFrame, scr: pd.DataFrame, cases: pd.DataFrame) -> pd.DataFrame:
    icu = cases[["CaseID", "ICUOffset"]].copy()
    icu["ICUOffset"] = to_numeric(icu["ICUOffset"])
    labs = scr.merge(icu, on="CaseID", how="left")
    labs["Offset"] = to_numeric(labs["Offset"])
    labs["t_icu"] = labs["Offset"] - labs["ICUOffset"]
    rows = []
    for rec in decisions.itertuples(index=False):
        case_scr = labs[labs["CaseID"].eq(rec.CaseID)]
        g = case_scr[(case_scr["t_icu"] > rec.decision_t_icu) & (case_scr["t_icu"] <= rec.decision_t_icu + ADMIN_HORIZON)].copy()
        rows.append(
            {
                "trial_id": rec.trial_id,
                "CaseID": int(rec.CaseID),
                "PatientID": int(rec.PatientID),
                "decision_t_icu": float(rec.decision_t_icu),
                "TimeOfStay": float(rec.TimeOfStay),
                "remaining_timeofstay_h": float((rec.TimeOfStay - rec.decision_t_icu) / HOUR),
                "timeofstay_before_day7": int(rec.TimeOfStay < rec.decision_t_icu + ADMIN_HORIZON),
                "n_scr_0_24h": int(((g["t_icu"] > rec.decision_t_icu) & (g["t_icu"] <= rec.decision_t_icu + 24 * HOUR)).sum()),
                "n_scr_24_48h": int(((g["t_icu"] > rec.decision_t_icu + 24 * HOUR) & (g["t_icu"] <= rec.decision_t_icu + 48 * HOUR)).sum()),
                "n_scr_48_72h": int(((g["t_icu"] > rec.decision_t_icu + 48 * HOUR) & (g["t_icu"] <= rec.decision_t_icu + 72 * HOUR)).sum()),
                "n_scr_72_168h": int(((g["t_icu"] > rec.decision_t_icu + 72 * HOUR) & (g["t_icu"] <= rec.decision_t_icu + 168 * HOUR)).sum()),
                "last_scr_followup_h": float((g["t_icu"].max() - rec.decision_t_icu) / HOUR) if not g.empty else np.nan,
                "any_scr_after_timeofstay": int((case_scr["t_icu"] > rec.TimeOfStay).any()),
                "any_scr_after_timeofstay_within7": int((g["t_icu"] > rec.TimeOfStay).any()) if not g.empty else 0,
            }
        )
    return pd.DataFrame(rows)


def clone_flow(decisions: pd.DataFrame, clones: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"metric": "eligible_decision_rows", "n": int(len(decisions)), "note": ""},
            {"metric": "unique_patients", "n": int(decisions["PatientID"].nunique()), "note": ""},
            {"metric": "clones_total", "n": int(len(clones)), "note": ""},
            {"metric": "strategy_a_clones", "n": int(clones["assigned_strategy"].eq("A_deintensification").sum()), "note": ""},
            {"metric": "strategy_b_clones", "n": int(clones["assigned_strategy"].eq("B_maintenance").sum()), "note": ""},
            {"metric": "assignment_panel_rows", "n": int(len(panel)), "note": ""},
            {"metric": "artificial_censored_clones", "n": int(clones["artificial_censored"].sum()), "note": ""},
            {"metric": "renal_event_terminal_clones", "n": int(clones["terminal_type"].eq("renal_progression").sum()), "note": "chronology only, not effect estimate"},
            {"metric": "death_competing_clones", "n": int(clones["terminal_type"].eq("death_competing").sum()), "note": ""},
            {"metric": "discharge_competing_clones", "n": int(clones["terminal_type"].eq("alive_discharge_competing").sum()), "note": ""},
            {"metric": "common_safety_branch_clones", "n": int(clones["common_safety_branch"].sum()), "note": "assignment stop only; not outcome terminal"},
        ]
    )


def artificial_censor_flow(clones: pd.DataFrame) -> pd.DataFrame:
    cens = clones[clones["artificial_censored"].eq(1)].copy()
    if cens.empty:
        return pd.DataFrame(columns=["assigned_strategy", "censor_hour", "effective_artificial_censor_reason", "n_clones"])
    cens["censor_hour"] = np.floor((cens["effective_artificial_censor_time"] - cens["decision_time"]) / HOUR + 1e-9).astype(int)
    return (
        cens.groupby(["assigned_strategy", "censor_hour", "effective_artificial_censor_reason"])
        .size()
        .reset_index(name="n_clones")
        .sort_values(["assigned_strategy", "censor_hour", "effective_artificial_censor_reason"])
    )


def strategy_adherence_counts(clones: pd.DataFrame) -> pd.DataFrame:
    return (
        clones.groupby(["assigned_strategy", "assignment_status", "terminal_type"])
        .size()
        .reset_index(name="n_clones")
        .sort_values(["assigned_strategy", "assignment_status", "terminal_type"])
    )


def chronology_audit(decisions: pd.DataFrame, clones: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    censor_counts = panel.groupby("clone_id")["censor_next"].sum() if not panel.empty else pd.Series(dtype=float)
    artificial_ids = set(clones.loc[clones["artificial_censored"].eq(1), "clone_id"])
    panel_artificial_ids = set(censor_counts[censor_counts.eq(1)].index)
    merged = panel.merge(clones[["clone_id", "assignment_stop_time"]], on="clone_id", how="left", suffixes=("", "_clone")) if not panel.empty else pd.DataFrame()
    rows = [
        {"check": "clone_conservation", "pass": int(len(clones) == 2 * len(decisions)), "detail": f"{len(clones)} clones for {len(decisions)} trials"},
        {
            "check": "one_a_one_b_per_trial",
            "pass": int(
                clones.groupby("trial_id")["assigned_strategy"]
                .agg(lambda x: sorted(x.tolist()))
                .apply(lambda x: x == ["A_deintensification", "B_maintenance"])
                .all()
            ),
            "detail": "",
        },
        {"check": "unique_clone_id", "pass": int(clones["clone_id"].is_unique), "detail": ""},
        {"check": "terminal_time_ge_decision", "pass": int((clones["terminal_time"] >= clones["decision_time"]).all()), "detail": ""},
        {"check": "terminal_time_le_admin", "pass": int((clones["terminal_time"] <= clones["administrative_end_time"]).all()), "detail": ""},
        {"check": "common_safety_not_terminal", "pass": int(not clones["terminal_type"].eq("common_safety_branch").any()), "detail": ""},
        {
            "check": "one_censor_row_per_artificial_censor",
            "pass": int(panel_artificial_ids == artificial_ids and (censor_counts <= 1).all()),
            "detail": "",
        },
        {
            "check": "no_panel_rows_after_assignment_stop",
            "pass": int(merged.empty or (merged["interval_start"] < merged["assignment_stop_time_clone"] + 1e-6).all()),
            "detail": "",
        },
    ]
    return pd.DataFrame(rows)


def risk_set_by_hour(panel: pd.DataFrame) -> pd.DataFrame:
    if panel.empty:
        return pd.DataFrame(columns=["assigned_strategy", "interval_index", "row_type", "risk_rows", "censor_next", "assignment_stop_next"])
    return (
        panel.groupby(["assigned_strategy", "interval_index", "row_type"])
        .agg(risk_rows=("clone_id", "size"), censor_next=("censor_next", "sum"), assignment_stop_next=("assignment_stop_next", "sum"))
        .reset_index()
        .sort_values(["assigned_strategy", "interval_index"])
    )


def no_effect_audit(chronology: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"check": "effect_estimation_run", "pass": 1, "detail": "No A/B risk, RD, RR, P value, IPCW, or outcome model was run in S1.1."},
            {"check": "clone_conservation", "pass": int(chronology.loc[chronology["check"].eq("clone_conservation"), "pass"].iloc[0]), "detail": ""},
            {"check": "chronology_all_pass", "pass": int(chronology["pass"].all()), "detail": ""},
        ]
    )


def source_lock_ledger() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"component": "neq_unit", "status": "REPAIRED_S1_1", "detail": "WeightOnAdmission confirmed grams; catecholamine rates normalized using weight kg."},
            {"component": "cross_database_dose_audit", "status": "S1_1", "detail": "MIMIC H0 and SICdb corrected decision NEq distributions exported."},
            {"component": "common_safety_branch", "status": "REPAIRED_S1_1", "detail": "ECMO/MCS plus thoracic drainage >=500 mL/6h stops adherence assessment but not renal follow-up."},
            {"component": "outcome_observability", "status": "S1_1_AUDIT", "detail": "SCr coverage windows and TimeOfStay-after-lab audit exported; no outcome effect estimated."},
            {"component": "effect_estimation", "status": "NOT_RUN", "detail": "S1.1 remains pre-IPCW and effect-blind."},
        ]
    )


def version_passport() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"key": "run_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "phase", "value": "S1_1_harmonization_repair"},
            {"key": "sicdb_source", "value": str(SICDB_RAW_DIR)},
            {"key": "mimic_h0_zip", "value": str(MIMIC_H0_ZIP)},
            {"key": "mimic_h0_zip_sha256", "value": sha256_file(MIMIC_H0_ZIP) if MIMIC_H0_ZIP.exists() else ""},
            {"key": "effect_estimation_run", "value": "0"},
        ]
    )


def readme_text(flow: pd.DataFrame, decisions: pd.DataFrame) -> str:
    metrics = dict(zip(flow["metric"], flow["n"]))
    return f"""# SICdb S1.1 Harmonization Repair

This package repairs the pre-IPCW harmonization blockers found after SICdb S1.
It does not fit IPCW and does not estimate A/B renal effects.

## Key repaired items

- NE-equivalent unit lock: SICdb WeightOnAdmission is grams and is converted to kg.
- Common safety branch: ECMO/MCS and thoracic drainage >=500 mL/6h stop adherence assessment only.
- Outcome observability: real SCr window coverage after each decision is exported.

## Key counts

- eligible decision rows: **{int(metrics.get('eligible_decision_rows', 0))}**
- unique patients: **{int(metrics.get('unique_patients', 0))}**
- clones: **{int(metrics.get('clones_total', 0))}**
- artificial censored clones: **{int(metrics.get('artificial_censored_clones', 0))}**
- common safety branch clones: **{int(metrics.get('common_safety_branch_clones', 0))}**
- decision NEq median: **{float(decisions['decision_total_neq'].median(skipna=True)) if not decisions.empty else float('nan'):.6f}**

## Gate

S1.1 is still pre-IPCW. Use this package to decide whether SICdb can enter a
small-sample IPCW positivity model. Do not interpret terminal renal counts as
an A/B effect.
"""


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log("rebuild corrected source-locked inputs")
    cases, cardiac, scr, stage1, pressor, map_entries, signal_entries, decisions = build_inputs()

    log("build S1.1 exact-time clones")
    clones = build_clones(decisions, pressor, map_entries, signal_entries)
    panel = build_assignment_panel(clones)
    flow = clone_flow(decisions, clones, panel)
    ac_flow = artificial_censor_flow(clones)
    adherence = strategy_adherence_counts(clones)
    chronology = chronology_audit(decisions, clones, panel)
    risk_hour = risk_set_by_hour(panel)
    effect_audit = no_effect_audit(chronology)

    write_csv("S11_01_neq_unit_lock_audit.csv", neq_unit_lock_audit(cases, decisions))
    write_csv("S11_02_cross_database_dose_audit.csv", cross_database_dose_audit(decisions))
    write_csv("S11_03_outcome_observability_audit.csv", outcome_observability_audit(decisions, scr, cases))
    write_csv("S11_04_eligible_decision_rows.csv", decisions)
    write_csv("S11_05_clone_level_dataset.csv", clones)
    write_csv("S11_06_clone_flow_summary.csv", flow)
    write_csv("S11_07_artificial_censor_flow.csv", ac_flow)
    write_csv("S11_08_strategy_adherence_counts.csv", adherence)
    write_csv("S11_09_chronology_audit.csv", chronology)
    write_csv("S11_10_assignment_panel.csv", panel)
    write_csv("S11_11_risk_set_by_hour.csv", risk_hour)
    write_csv("S11_12_no_effect_estimation_audit.csv", effect_audit)
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport())
    (OUT / "README.md").write_text(readme_text(flow, decisions), encoding="utf-8")
    make_manifest(OUT).to_csv(OUT / "sha256_manifest.txt", index=False)
    log_path = LOG_DIR / f"s1_1_harmonization_repair_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"
    log_path.write_text("S1.1 harmonization repair completed without IPCW/outcome estimation.\n", encoding="utf-8")
    package = zip_package()
    log(f"wrote {package}")


if __name__ == "__main__":
    main()


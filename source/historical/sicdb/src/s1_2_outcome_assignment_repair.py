#!/usr/bin/env python3
"""SICdb S1.2 outcome and assignment-panel isomorphism repair.

This phase repairs the two pre-IPCW blockers found after S1.1:

1. Renal progression is rebuilt separately for each decision using all SCr
   observations after the decision through decision + 7 days, not the
   eligibility-only ICU 0-72 h AKI construction field.
2. The assignment panel is rebuilt to match the MIMIC H0 staged boundary
   structure, including zero-length h3/h4/h5 and grace-end boundary rows.

It also locks a day-end hospital discharge convention and exports RRT/MCS source
dictionary rows. No IPCW, A/B risk, RD/RR, P value, or weighted outcome model is
run in this phase.
"""

from __future__ import annotations

import json
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

from s0_feasibility import (
    HOUR,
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
from s1_1_harmonization_repair import (
    cross_database_dose_audit,
    first_common_safety_time,
    neq_unit_lock_audit,
)


OUT = ROOT / "outputs" / "phaseS1_2_outcome_assignment_repair"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_sicdb_phaseS1_2_outcome_assignment_repair_20260927"

A_STRATEGY = "A_deintensification"
B_STRATEGY = "B_maintenance"
A_BOUNDARY_REASON_TO_ROW = {
    "a_h3_gt_100pct": "staged_h3_boundary",
    "a_h4_gt_100pct": "staged_h4_boundary",
    "a_h5_gt_75pct": "staged_h5_boundary",
    "a_h6_gt_75pct": "grace_end_boundary",
}
B_BOUNDARY_REASON_TO_ROW = {
    "b_h6_lt_75pct": "grace_end_boundary",
}


def log(msg: str) -> None:
    print(f"[S1.2] {msg}", flush=True)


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
            rows.append(
                {
                    "path": str(path.relative_to(folder)),
                    "sha256": sha256_file(path),
                    "bytes": path.stat().st_size,
                }
            )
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
        ROOT / "src" / "s1_2_outcome_assignment_repair.py",
        ROOT / "src" / "run_s1_2_outcome_assignment_repair.sh",
        ROOT / "tests" / "test_s1_2_outcome_assignment_repair.py",
    ]
    with zipfile.ZipFile(package, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for path in sorted(OUT.rglob("*")):
            if path.is_file():
                z.write(path, arcname=str(path.relative_to(ROOT)))
        for path in include_files:
            if path.exists():
                z.write(path, arcname=str(path.relative_to(ROOT)))
        for path in sorted(LOG_DIR.glob("s1_2_outcome_assignment_repair_*.log")):
            z.write(path, arcname=str(path.relative_to(ROOT)))
    return package


def build_scr_timeline(stage1: pd.DataFrame, scr: pd.DataFrame) -> pd.DataFrame:
    keys = stage1[
        [
            "CaseID",
            "ICUOffset",
            "primary_baseline_scr",
        ]
    ].copy()
    keys["CaseID"] = keys["CaseID"].astype(int)
    labs = scr.merge(keys, on="CaseID", how="inner")
    labs["Offset"] = to_numeric(labs["Offset"])
    labs["LaboratoryValue"] = to_numeric(labs["LaboratoryValue"])
    labs["t_icu"] = labs["Offset"] - labs["ICUOffset"]
    labs["scr_ratio"] = labs["LaboratoryValue"] / labs["primary_baseline_scr"]
    labs["scr_stage_fixed"] = 0
    labs.loc[(labs["LaboratoryValue"] - labs["primary_baseline_scr"] >= 0.3) | (labs["scr_ratio"] >= 1.5), "scr_stage_fixed"] = 1
    labs.loc[labs["scr_ratio"] >= 2.0, "scr_stage_fixed"] = 2
    labs.loc[(labs["scr_ratio"] >= 3.0) | (labs["LaboratoryValue"] >= 4.0), "scr_stage_fixed"] = 3
    return labs.sort_values(["CaseID", "t_icu", "Offset"]).reset_index(drop=True)


def build_decision_renal_outcomes(
    decisions: pd.DataFrame,
    scr_timeline: pd.DataFrame,
    signal_entries: Dict[int, List[Tuple[float, int, float]]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    by_case = {cid: g for cid, g in scr_timeline.groupby("CaseID")}
    for rec in decisions.itertuples(index=False):
        decision = float(rec.decision_t_icu)
        admin = decision + ADMIN_HORIZON
        cid = int(rec.CaseID)
        g = by_case.get(cid, pd.DataFrame())
        stage2 = np.nan
        if not g.empty:
            x = g[(g["t_icu"] > decision) & (g["t_icu"] <= admin) & (g["scr_stage_fixed"] >= 2)]
            if not x.empty:
                stage2 = float(x["t_icu"].iloc[0])
        rrt = first_signal_after(signal_entries, cid, CRRT_IDS, decision, admin)
        candidates = [t for t in [stage2, rrt] if pd.notna(t)]
        primary = float(min(candidates)) if candidates else np.nan
        legacy = rec.first_stage2plus_t_icu if hasattr(rec, "first_stage2plus_t_icu") else np.nan
        legacy_after_decision = (
            float(legacy)
            if pd.notna(legacy) and decision < float(legacy) <= admin
            else np.nan
        )
        missed = int(pd.notna(stage2) and (pd.isna(legacy_after_decision) or abs(float(stage2) - float(legacy_after_decision)) > 1e-6))
        rows.append(
            {
                "trial_id": rec.trial_id,
                "CaseID": cid,
                "PatientID": int(rec.PatientID),
                "decision_t_icu": decision,
                "first_stage2plus_t_icu_legacy_0_72h": legacy,
                "first_stage2plus_time_7d_full": stage2,
                "first_rrt_time_7d_full": rrt,
                "first_primary_renal_event_time_7d_full": primary,
                "legacy_window_missed_stage2plus_7d": missed,
                "scr_stage2plus_source": "full_decision_to_7d_scr",
            }
        )
    audit = pd.DataFrame(rows)
    decisions = decisions.merge(
        audit[
            [
                "trial_id",
                "first_stage2plus_time_7d_full",
                "first_rrt_time_7d_full",
                "first_primary_renal_event_time_7d_full",
            ]
        ],
        on="trial_id",
        how="left",
    )
    return decisions, audit


def discharge_time_audit(decisions: pd.DataFrame) -> pd.DataFrame:
    d = decisions.copy()
    day = pd.to_numeric(d.get("HospitalDischargeDay"), errors="coerce")
    icu = pd.to_numeric(d.get("ICUOffset"), errors="coerce")
    tos = pd.to_numeric(d.get("TimeOfStay"), errors="coerce")
    d["hospital_discharge_day_start_t_icu"] = day * 24 * HOUR - icu
    d["hospital_discharge_day_end_t_icu"] = (day + 1) * 24 * HOUR - icu
    d["alive_discharge_time_primary"] = np.fmax(d["hospital_discharge_day_end_t_icu"], tos)
    rows = [
        {
            "metric": "decision_rows",
            "n": int(len(d)),
            "value": "",
        },
        {
            "metric": "day_start_before_timeofstay",
            "n": int((d["hospital_discharge_day_start_t_icu"] < tos).sum()),
            "value": "",
        },
        {
            "metric": "day_end_before_timeofstay",
            "n": int((d["hospital_discharge_day_end_t_icu"] < tos).sum()),
            "value": "",
        },
        {
            "metric": "primary_before_timeofstay",
            "n": int((d["alive_discharge_time_primary"] < tos).sum()),
            "value": "",
        },
        {
            "metric": "primary_convention",
            "n": 0,
            "value": "max((HospitalDischargeDay + 1)*24h - ICUOffset, TimeOfStay)",
        },
    ]
    out = pd.DataFrame(rows)
    for col in ["day_start_before_timeofstay", "day_end_before_timeofstay", "primary_before_timeofstay"]:
        out[col] = np.where(out["metric"].eq(col), out["n"], 0)
    return out


def add_discharge_times(decisions: pd.DataFrame) -> pd.DataFrame:
    out = decisions.copy()
    day = pd.to_numeric(out.get("HospitalDischargeDay"), errors="coerce")
    icu = pd.to_numeric(out.get("ICUOffset"), errors="coerce")
    tos = pd.to_numeric(out.get("TimeOfStay"), errors="coerce")
    out["hospital_discharge_day_start_t_icu"] = day * 24 * HOUR - icu
    out["hospital_discharge_day_end_t_icu"] = (day + 1) * 24 * HOUR - icu
    out["alive_discharge_time_primary"] = np.fmax(out["hospital_discharge_day_end_t_icu"], tos)
    return out


def source_dictionary() -> pd.DataFrame:
    refs = read_member_csv(REQUIRED_MEMBERS["d_references"])
    ids = sorted(CRRT_IDS | ECMO_IDS | THORAX_DRAIN_IDS)
    cols = [
        "ReferenceGlobalID",
        "ReferenceValue",
        "ReferenceName",
        "ReferenceUnit",
        "ReferenceDescription",
        "LOINC_code",
        "LOINC_short",
        "LOINC_long",
    ]
    available = [c for c in cols if c in refs.columns]
    x = refs[refs["ReferenceGlobalID"].isin(ids)][available].copy()
    domains = []
    for rid in x["ReferenceGlobalID"].astype(int):
        if rid in CRRT_IDS:
            domains.append("RRT")
        elif rid in ECMO_IDS:
            domains.append("MCS")
        elif rid in THORAX_DRAIN_IDS:
            domains.append("thoracic_drainage")
        else:
            domains.append("unknown")
    x.insert(0, "domain", domains)
    x["include_in_harmonized_primary"] = "yes"
    x["mapping_note"] = np.where(
        x["domain"].eq("MCS"),
        "Harmonized primary MCS uses ECMO-only mapping in SICdb.",
        np.where(x["domain"].eq("RRT"), "SICdb available signal is treated as new acute RRT/CRRT candidate.", "Used for common safety branch."),
    )
    return x.sort_values(["domain", "ReferenceGlobalID"])


def terminal_time_for_clone(
    row: pd.Series,
    strategy: str,
    case_intervals: pd.DataFrame,
    map_entries,
    signal_entries,
) -> dict:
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

    renal_time = row.get("first_primary_renal_event_time_7d_full")
    if pd.isna(renal_time) or not (decision_time < float(renal_time) <= admin):
        renal_time = np.nan

    death_time = np.nan
    if pd.notna(row.get("OffsetOfDeath")):
        death_time = float(row["OffsetOfDeath"]) - float(row["ICUOffset"])
        if not (decision_time < death_time <= admin):
            death_time = np.nan

    alive_discharge_time = np.nan
    if pd.isna(death_time) and pd.notna(row.get("alive_discharge_time_primary")):
        alive_discharge_time = float(row["alive_discharge_time_primary"])
        if not (decision_time < alive_discharge_time <= admin):
            alive_discharge_time = np.nan

    candidates = []
    if pd.notna(renal_time):
        candidates.append((float(renal_time), 0, "renal_progression"))
    if pd.notna(death_time):
        candidates.append((float(death_time), 1, "death_competing"))
    if pd.notna(alive_discharge_time):
        candidates.append((float(alive_discharge_time), 2, "alive_discharge_competing"))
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
    extra_cols = [
        "CaseID",
        "OffsetOfDeath",
        "HospitalDischargeDay",
        "HospitalStayDays",
        "DischargeState",
        "HospitalDischargeType",
    ]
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
    decisions["trial_id"] = decisions.apply(lambda r: f"SICDBS12_C{int(r.CaseID)}_H{int(r.decision_hour_after_aki)}", axis=1)
    decisions = add_discharge_times(decisions)
    scr_timeline = build_scr_timeline(stage1, scr)
    decisions, renal_audit = build_decision_renal_outcomes(decisions, scr_timeline, signal_entries)
    return cases, cardiac, scr, stage1, pressor, map_entries, signal_entries, decisions, renal_audit


def build_clones(decisions: pd.DataFrame, pressor: pd.DataFrame, map_entries, signal_entries) -> pd.DataFrame:
    grouped = pressor.groupby("CaseID") if not pressor.empty else None
    rows = []
    for rec in decisions.itertuples(index=False):
        row = pd.Series(rec._asdict())
        cid = int(row["CaseID"])
        case_intervals = grouped.get_group(cid) if grouped is not None and cid in grouped.groups else pd.DataFrame()
        for strategy in [A_STRATEGY, B_STRATEGY]:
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
                    "timeofstay": float(row["TimeOfStay"]),
                    "hospital_discharge_day_start_t_icu": row.get("hospital_discharge_day_start_t_icu"),
                    "hospital_discharge_day_end_t_icu": row.get("hospital_discharge_day_end_t_icu"),
                    "alive_discharge_time_primary": row.get("alive_discharge_time_primary"),
                    "first_stage2plus_t_icu_legacy_0_72h": row.get("first_stage2plus_t_icu"),
                    "first_stage2plus_time_7d_full": row.get("first_stage2plus_time_7d_full"),
                    "first_rrt_time_7d_full": row.get("first_rrt_time_7d_full"),
                    "first_primary_renal_event_time_7d_full": row.get("first_primary_renal_event_time_7d_full"),
                    **result,
                }
            )
    return pd.DataFrame(rows)


def artificial_censor_on_row(rec, row_type: str, start: float, end: float) -> int:
    if not bool(rec.artificial_censored) or pd.isna(rec.effective_artificial_censor_time):
        return 0
    t = float(rec.effective_artificial_censor_time)
    reason = rec.effective_artificial_censor_reason
    if rec.assigned_strategy == A_STRATEGY and reason in A_BOUNDARY_REASON_TO_ROW:
        return int(row_type == A_BOUNDARY_REASON_TO_ROW[reason] and abs(t - start) <= 1e-6)
    if rec.assigned_strategy == B_STRATEGY and reason in B_BOUNDARY_REASON_TO_ROW:
        return int(row_type == B_BOUNDARY_REASON_TO_ROW[reason] and abs(t - start) <= 1e-6)
    if row_type != "risk_interval":
        return 0
    return int(start - 1e-6 <= t <= end + 1e-6)


def event_on_interval(event_time, start: float, end: float, row_type: str) -> int:
    if row_type != "risk_interval" or pd.isna(event_time):
        return 0
    return int(start - 1e-6 < float(event_time) <= end + 1e-6)


def add_panel_row(rows: list, rec, h: int, row_type_order: int, row_type: str, start: float, end: float) -> None:
    if row_type == "risk_interval" and start >= float(rec.assignment_stop_time) - 1e-6:
        return
    if row_type != "risk_interval" and start > float(rec.assignment_stop_time) + 1e-6:
        return
    rows.append(
        {
            "trial_id": rec.trial_id,
            "clone_id": rec.clone_id,
            "CaseID": int(rec.CaseID),
            "PatientID": int(rec.PatientID),
            "assigned_strategy": rec.assigned_strategy,
            "hour_after_decision": h,
            "row_type_order": row_type_order,
            "row_type": row_type,
            "decision_time": float(rec.decision_time),
            "h3_time": float(rec.decision_time + 3 * HOUR),
            "h4_time": float(rec.decision_time + 4 * HOUR),
            "h5_time": float(rec.decision_time + 5 * HOUR),
            "h6_time": float(rec.decision_time + 6 * HOUR),
            "interval_start": start,
            "interval_end": end,
            "terminal_time": float(rec.terminal_time),
            "terminal_type": rec.terminal_type,
            "assignment_stop_time": float(rec.assignment_stop_time),
            "planned_artificial_censor_time": rec.planned_artificial_censor_time,
            "effective_artificial_censor_time": rec.effective_artificial_censor_time,
            "planned_artificial_censor_reason": rec.planned_artificial_censor_reason,
            "renal_event_next": event_on_interval(rec.renal_event_time, start, end, row_type),
            "death_next": event_on_interval(rec.death_time, start, end, row_type),
            "competing_discharge_next": event_on_interval(rec.alive_discharge_time, start, end, row_type),
            "observation_end_next": 0,
            "artificial_censor_next": artificial_censor_on_row(rec, row_type, start, end),
            "intercurrent_next": event_on_interval(rec.common_safety_time, start, end, row_type),
        }
    )


def build_assignment_panel(clones: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for rec in clones.itertuples(index=False):
        decision = float(rec.decision_time)
        for h in range(6):
            start = decision + h * HOUR
            end = decision + (h + 1) * HOUR
            add_panel_row(rows, rec, h, 1, "risk_interval", start, end)
            if rec.assigned_strategy == A_STRATEGY and h + 1 in {3, 4, 5}:
                boundary_h = h + 1
                btime = decision + boundary_h * HOUR
                add_panel_row(rows, rec, boundary_h, 0, f"staged_h{boundary_h}_boundary", btime, btime)
        h6 = decision + 6 * HOUR
        add_panel_row(rows, rec, 6, 0, "grace_end_boundary", h6, h6)
    panel = pd.DataFrame(rows)
    if not panel.empty:
        panel = panel.sort_values(["trial_id", "clone_id", "hour_after_decision", "row_type_order"]).reset_index(drop=True)
    return panel


def outcome_observability_audit(decisions: pd.DataFrame, scr_timeline: pd.DataFrame) -> pd.DataFrame:
    by_case = {cid: g for cid, g in scr_timeline.groupby("CaseID")}
    rows = []
    for rec in decisions.itertuples(index=False):
        g0 = by_case.get(int(rec.CaseID), pd.DataFrame())
        decision = float(rec.decision_t_icu)
        admin = decision + ADMIN_HORIZON
        g = g0[(g0["t_icu"] > decision) & (g0["t_icu"] <= admin)].copy() if not g0.empty else pd.DataFrame()
        rows.append(
            {
                "trial_id": rec.trial_id,
                "CaseID": int(rec.CaseID),
                "PatientID": int(rec.PatientID),
                "decision_t_icu": decision,
                "TimeOfStay": float(rec.TimeOfStay),
                "remaining_timeofstay_h": float((rec.TimeOfStay - decision) / HOUR),
                "timeofstay_before_day7": int(rec.TimeOfStay < admin),
                "n_scr_0_24h": int(((g["t_icu"] > decision) & (g["t_icu"] <= decision + 24 * HOUR)).sum()) if not g.empty else 0,
                "n_scr_24_48h": int(((g["t_icu"] > decision + 24 * HOUR) & (g["t_icu"] <= decision + 48 * HOUR)).sum()) if not g.empty else 0,
                "n_scr_48_72h": int(((g["t_icu"] > decision + 48 * HOUR) & (g["t_icu"] <= decision + 72 * HOUR)).sum()) if not g.empty else 0,
                "n_scr_72_168h": int(((g["t_icu"] > decision + 72 * HOUR) & (g["t_icu"] <= decision + 168 * HOUR)).sum()) if not g.empty else 0,
                "last_scr_followup_h": float((g["t_icu"].max() - decision) / HOUR) if not g.empty else np.nan,
                "any_scr_after_timeofstay": int((g0["t_icu"] > rec.TimeOfStay).any()) if not g0.empty else 0,
                "any_scr_after_timeofstay_within7": int((g["t_icu"] > rec.TimeOfStay).any()) if not g.empty else 0,
                "first_stage2plus_time_7d_full": rec.first_stage2plus_time_7d_full,
                "first_primary_renal_event_time_7d_full": rec.first_primary_renal_event_time_7d_full,
            }
        )
    return pd.DataFrame(rows)


def clone_flow(decisions: pd.DataFrame, clones: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"metric": "eligible_decision_rows", "n": int(len(decisions)), "note": ""},
            {"metric": "unique_patients", "n": int(decisions["PatientID"].nunique()), "note": ""},
            {"metric": "strategy_a_observed_support_rows", "n": int(decisions["strategy_a_harmonized_support"].sum()), "note": "gross observed support; not effect"},
            {"metric": "strategy_a_observed_support_unique_patients", "n": int(decisions.loc[decisions["strategy_a_harmonized_support"].eq(1), "PatientID"].nunique()), "note": ""},
            {"metric": "strategy_b_observed_support_rows", "n": int(decisions["strategy_b_harmonized_support"].sum()), "note": "gross observed support; not effect"},
            {"metric": "strategy_b_observed_support_unique_patients", "n": int(decisions.loc[decisions["strategy_b_harmonized_support"].eq(1), "PatientID"].nunique()), "note": ""},
            {"metric": "clones_total", "n": int(len(clones)), "note": ""},
            {"metric": "strategy_a_clones", "n": int(clones["assigned_strategy"].eq(A_STRATEGY).sum()), "note": ""},
            {"metric": "strategy_b_clones", "n": int(clones["assigned_strategy"].eq(B_STRATEGY).sum()), "note": ""},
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
    censor_counts = panel.groupby("clone_id")["artificial_censor_next"].sum() if not panel.empty else pd.Series(dtype=float)
    artificial_ids = set(clones.loc[clones["artificial_censored"].eq(1), "clone_id"])
    panel_artificial_ids = set(censor_counts[censor_counts.eq(1)].index)
    merged = panel.copy() if not panel.empty else pd.DataFrame()
    risk_rows = merged[merged["row_type"].eq("risk_interval")] if not merged.empty else pd.DataFrame()
    boundary_rows = merged[merged["row_type"].str.contains("boundary", na=False)] if not merged.empty else pd.DataFrame()
    rows = [
        {"check": "clone_conservation", "pass": int(len(clones) == 2 * len(decisions)), "detail": f"{len(clones)} clones for {len(decisions)} trials"},
        {
            "check": "one_a_one_b_per_trial",
            "pass": int(
                clones.groupby("trial_id")["assigned_strategy"]
                .agg(lambda x: sorted(x.tolist()))
                .apply(lambda x: x == [A_STRATEGY, B_STRATEGY])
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
            "check": "risk_rows_before_assignment_stop",
            "pass": int(risk_rows.empty or (risk_rows["interval_start"] < risk_rows["assignment_stop_time"] + 1e-6).all()),
            "detail": "",
        },
        {
            "check": "boundary_rows_not_after_assignment_stop",
            "pass": int(boundary_rows.empty or (boundary_rows["interval_start"] <= boundary_rows["assignment_stop_time"] + 1e-6).all()),
            "detail": "",
        },
        {
            "check": "mimic_isomorphic_boundary_rows_present",
            "pass": int({"staged_h3_boundary", "staged_h4_boundary", "staged_h5_boundary", "grace_end_boundary"}.issubset(set(panel["row_type"]))),
            "detail": "",
        },
    ]
    return pd.DataFrame(rows)


def risk_set_by_hour(panel: pd.DataFrame) -> pd.DataFrame:
    if panel.empty:
        return pd.DataFrame(columns=["assigned_strategy", "hour_after_decision", "row_type", "risk_rows", "artificial_censor_next"])
    return (
        panel.groupby(["assigned_strategy", "hour_after_decision", "row_type"])
        .agg(
            risk_rows=("clone_id", "size"),
            renal_event_next=("renal_event_next", "sum"),
            death_next=("death_next", "sum"),
            competing_discharge_next=("competing_discharge_next", "sum"),
            artificial_censor_next=("artificial_censor_next", "sum"),
            intercurrent_next=("intercurrent_next", "sum"),
        )
        .reset_index()
        .sort_values(["assigned_strategy", "hour_after_decision", "row_type"])
    )


def no_effect_audit(chronology: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"check": "effect_estimation_run", "pass": 1, "detail": "No A/B risk, RD, RR, P value, IPCW, or outcome model was run in S1.2."},
            {"check": "clone_conservation", "pass": int(chronology.loc[chronology["check"].eq("clone_conservation"), "pass"].iloc[0]), "detail": ""},
            {"check": "chronology_all_pass", "pass": int(chronology["pass"].all()), "detail": ""},
        ]
    )


def source_lock_ledger() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"component": "neq_unit", "status": "REPAIRED_S1_1_REUSED", "detail": "WeightOnAdmission grams conversion retained."},
            {"component": "renal_outcome", "status": "REPAIRED_S1_2", "detail": "Decision-specific full T0-to-7d SCr plus RRT outcome rebuilt; eligibility 0-72h field no longer used as outcome."},
            {"component": "assignment_panel", "status": "REPAIRED_S1_2", "detail": "MIMIC-isomorphic staged h3/h4/h5 and grace-end boundary rows exported."},
            {"component": "alive_discharge", "status": "REPAIRED_S1_2", "detail": "Primary convention uses day-end discharge time, not earlier than TimeOfStay."},
            {"component": "rrt_mcs_dictionary", "status": "S1_2_AUDIT", "detail": "RRT, ECMO-only MCS, and thoracic drainage source IDs exported."},
            {"component": "phase_gate", "status": "HARMONIZED_AMBER_PRE_IPCW", "detail": "B observed support remains below 40 unique patients; continue only to reduced-common IPCW after review."},
            {"component": "effect_estimation", "status": "NOT_RUN", "detail": "S1.2 remains pre-IPCW and effect-blind."},
        ]
    )


def version_passport() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"key": "run_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "phase", "value": "S1_2_outcome_assignment_repair"},
            {"key": "sicdb_source", "value": str(SICDB_RAW_DIR)},
            {"key": "mimic_h0_zip", "value": str(MIMIC_H0_ZIP)},
            {"key": "mimic_h0_zip_sha256", "value": sha256_file(MIMIC_H0_ZIP) if MIMIC_H0_ZIP.exists() else ""},
            {"key": "python", "value": sys.version.split()[0]},
            {"key": "pandas", "value": pd.__version__},
            {"key": "effect_estimation_run", "value": "0"},
        ]
    )


def readme_text(flow: pd.DataFrame, renal_audit: pd.DataFrame) -> str:
    metrics = dict(zip(flow["metric"], flow["n"]))
    missed = int(renal_audit["legacy_window_missed_stage2plus_7d"].sum()) if "legacy_window_missed_stage2plus_7d" in renal_audit else 0
    return f"""# SICdb S1.2 Outcome + Assignment-Panel Repair

This package repairs the remaining pre-IPCW harmonization blockers. It does not
fit IPCW and does not estimate A/B renal effects.

## Repairs

- Renal progression is rebuilt from all SCr observations after each decision
  through decision + 7 days, plus new RRT/CRRT.
- The assignment panel now includes MIMIC-isomorphic staged boundary rows:
  h3, h4, h5, and grace-end h6.
- Alive hospital discharge uses a day-end convention and is not allowed to
  precede TimeOfStay.
- RRT/MCS/thoracic drainage source IDs are exported.

## Key counts

- eligible decision rows: **{int(metrics.get('eligible_decision_rows', 0))}**
- unique patients: **{int(metrics.get('unique_patients', 0))}**
- A observed support: **{int(metrics.get('strategy_a_observed_support_unique_patients', 0))} patients**
- B observed support: **{int(metrics.get('strategy_b_observed_support_unique_patients', 0))} patients**
- clones: **{int(metrics.get('clones_total', 0))}**
- assignment panel rows: **{int(metrics.get('assignment_panel_rows', 0))}**
- legacy 0-72h SCr field missed decision-specific 7d stage2+ events: **{missed} decision rows**

## Gate

S1.2 is **HARMONIZED_AMBER_PRE_IPCW** because B support remains small. If this
package passes review, the next phase should be a reduced-common SICdb IPCW
positivity model. Do not interpret terminal renal counts as A/B effects.
"""


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log("rebuild corrected S1.2 inputs")
    cases, cardiac, scr, stage1, pressor, map_entries, signal_entries, decisions, renal_audit = build_inputs()
    scr_timeline = build_scr_timeline(stage1, scr)

    log("build decision-specific 7-day renal outcomes and exact-time clones")
    clones = build_clones(decisions, pressor, map_entries, signal_entries)
    panel = build_assignment_panel(clones)
    flow = clone_flow(decisions, clones, panel)
    ac_flow = artificial_censor_flow(clones)
    adherence = strategy_adherence_counts(clones)
    chronology = chronology_audit(decisions, clones, panel)
    risk_hour = risk_set_by_hour(panel)
    obs = outcome_observability_audit(decisions, scr_timeline)
    effect_audit = no_effect_audit(chronology)

    write_csv("S12_00_neq_unit_lock_audit.csv", neq_unit_lock_audit(cases, decisions))
    write_csv("S12_00_cross_database_dose_audit.csv", cross_database_dose_audit(decisions))
    write_csv("S12_01_renal_outcome_rebuild_audit.csv", renal_audit)
    write_csv("S12_02_hospital_discharge_timing_audit.csv", discharge_time_audit(decisions))
    write_csv("S12_03_rrt_mcs_source_dictionary.csv", source_dictionary())
    write_csv("S12_04_eligible_decision_rows.csv", decisions)
    write_csv("S12_05_clone_level_dataset.csv", clones)
    write_csv("S12_06_clone_flow_summary.csv", flow)
    write_csv("S12_07_artificial_censor_flow.csv", ac_flow)
    write_csv("S12_08_strategy_adherence_counts.csv", adherence)
    write_csv("S12_09_chronology_audit.csv", chronology)
    write_csv("S12_10_assignment_panel.csv", panel)
    write_csv("S12_11_risk_set_by_hour.csv", risk_hour)
    write_csv("S12_12_outcome_observability_audit.csv", obs)
    write_csv("S12_13_no_effect_estimation_audit.csv", effect_audit)
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport())
    (OUT / "README.md").write_text(readme_text(flow, renal_audit), encoding="utf-8")
    make_manifest(OUT).to_csv(OUT / "sha256_manifest.txt", index=False)
    log_path = LOG_DIR / f"s1_2_outcome_assignment_repair_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"
    log_path.write_text(json.dumps({"phase": "S1_2_outcome_assignment_repair", "effect_estimation_run": 0}, indent=2), encoding="utf-8")
    package = zip_package()
    log(f"wrote {package}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

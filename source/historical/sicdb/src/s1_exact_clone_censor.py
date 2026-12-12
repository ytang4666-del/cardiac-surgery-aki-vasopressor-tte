#!/usr/bin/env python3
"""SICdb S1 exact-time sequential clone-censor engine.

This phase implements clone creation and artificial-censor chronology for the
sealed S0.2 harmonized pressor-only target trial. It is effect-blind: no IPCW,
no weighted outcome model, and no A/B effect estimate are produced.
"""

from __future__ import annotations

import json
import math
import sys
import textwrap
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
    iter_member_csv,
    load_creatinine_labs,
    load_map_entries,
    load_pressor_intervals,
    prior_hour_map_min,
    read_member_csv,
    sha256_file,
    support_covers_window,
    to_numeric,
)
from s0_2_harmonized_pressor_gate import (
    CRRT_IDS,
    ECMO_IDS,
    MIMIC_H0_ZIP,
    active_signal,
    build_harmonized_decisions,
    load_hourly_signal_entries,
    prior_hour_map_mean,
    protocol_mapping,
)


OUT = ROOT / "outputs" / "phaseS1_exact_clone_censor"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_sicdb_phaseS1_exact_clone_censor_20260926"
ADMIN_HORIZON = 7 * 24 * HOUR
GRACE = 6 * HOUR


def log(msg: str) -> None:
    print(f"[S1] {msg}", flush=True)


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
    with zipfile.ZipFile(package, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for base in [OUT, ROOT / "src", ROOT / "tests", ROOT / "docs", LOG_DIR]:
            if not base.exists():
                continue
            for path in base.rglob("*"):
                if path.is_file() and path.suffix != ".gz":
                    z.write(path, arcname=str(path.relative_to(ROOT)))
    return package


def dose_at_case(case_intervals: pd.DataFrame, t: float) -> float:
    if case_intervals is None or case_intervals.empty:
        return 0.0
    x = case_intervals[
        case_intervals["included_in_total_neq"].eq(True)
        & (case_intervals["start_t_icu"] <= t)
        & (case_intervals["end_t_icu"] > t)
        & case_intervals["neq_mcgkgmin"].notna()
    ]
    return float(x["neq_mcgkgmin"].sum()) if not x.empty else 0.0


def first_signal_after(signal_entries: Dict[int, List[Tuple[float, int, float]]], case_id: int, ids: set[int], start: float, end: float) -> float:
    times = [
        t
        for t, did, val in signal_entries.get(case_id, [])
        if did in ids and start < t <= end and (pd.isna(val) or val > 0)
    ]
    return float(min(times)) if times else np.nan


def first_unrescued_escalation(
    case_intervals: pd.DataFrame,
    case_id: int,
    decision_time: float,
    decision_dose: float,
    map_entries,
) -> dict:
    end = decision_time + GRACE
    threshold_relative = 1.25 * decision_dose
    threshold_absolute = decision_dose + 0.02
    times = set()
    if case_intervals is not None and not case_intervals.empty:
        x = case_intervals[
            case_intervals["included_in_total_neq"].eq(True)
            & (case_intervals["end_t_icu"] > decision_time)
            & (case_intervals["start_t_icu"] <= end)
        ]
        for a, b in zip(x["start_t_icu"], x["end_t_icu"]):
            if decision_time < float(a) <= end:
                times.add(float(a))
            if decision_time < float(b) <= end:
                times.add(float(b))
    first_any = np.nan
    first_rescued = np.nan
    first_unrescued = np.nan
    for t in sorted(times):
        dose = dose_at_case(case_intervals, t)
        escalated = dose >= threshold_relative and dose >= threshold_absolute
        if not escalated:
            continue
        if pd.isna(first_any):
            first_any = t
        rescued = bool(
            (pd.notna(prior_hour_map_min(map_entries, case_id, t)) and prior_hour_map_min(map_entries, case_id, t) < 60)
            or (pd.notna(prior_hour_map_mean(map_entries, case_id, t)) and prior_hour_map_mean(map_entries, case_id, t) < 65)
        )
        if rescued and pd.isna(first_rescued):
            first_rescued = t
        if not rescued:
            first_unrescued = t
            break
    return {
        "first_prohibited_escalation_time": first_any,
        "first_rescued_escalation_time": first_rescued,
        "first_unrescued_escalation_time": first_unrescued,
    }


def target_deviation_time(case_intervals: pd.DataFrame, decision_time: float, decision_dose: float, strategy: str) -> tuple[float, str]:
    if strategy == "A_deintensification":
        checks = [(3, 1.00, "a_h3_gt_100pct"), (4, 1.00, "a_h4_gt_100pct"), (5, 0.75, "a_h5_gt_75pct"), (6, 0.75, "a_h6_gt_75pct")]
        for h, ratio, reason in checks:
            t = decision_time + h * HOUR
            if dose_at_case(case_intervals, t) > ratio * decision_dose:
                return t, reason
        return np.nan, ""
    checks = [(h, 0.75, f"b_h{h}_lt_75pct") for h in range(1, 7)]
    for h, ratio, reason in checks:
        t = decision_time + h * HOUR
        if dose_at_case(case_intervals, t) < ratio * decision_dose:
            return t, reason
    return np.nan, ""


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
    artificial_time = np.nan
    artificial_reason = ""
    if planned:
        artificial_time, artificial_reason = sorted(planned, key=lambda z: z[0])[0]

    common_safety_time = first_signal_after(signal_entries, case_id, ECMO_IDS, decision_time, decision_time + GRACE)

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

    observation_end_time = np.nan
    if pd.notna(row.get("TimeOfStay")):
        observation_end_time = float(row["TimeOfStay"])
        if not (decision_time < observation_end_time <= decision_time + GRACE):
            observation_end_time = np.nan

    candidates = []
    if pd.notna(renal_time):
        candidates.append((renal_time, 0, "renal_progression"))
    if pd.notna(death_time):
        candidates.append((death_time, 1, "death_competing"))
    if pd.notna(alive_discharge_time):
        candidates.append((alive_discharge_time, 2, "alive_discharge_competing"))
    if pd.notna(observation_end_time):
        candidates.append((observation_end_time, 2, "observation_end_during_grace"))
    if pd.notna(common_safety_time):
        candidates.append((common_safety_time, 3, "common_safety_branch"))
    if pd.notna(artificial_time):
        candidates.append((float(artificial_time), 4, "artificial_censor"))
    candidates.append((admin, 9, "administrative_end"))

    terminal_time, _, terminal_type = sorted(candidates, key=lambda z: (z[0], z[1]))[0]
    artificial_censored = int(terminal_type == "artificial_censor")
    renal_event = int(terminal_type == "renal_progression")
    competing_death = int(terminal_type == "death_competing")
    competing_discharge = int(terminal_type in {"alive_discharge_competing", "observation_end_during_grace"})
    common_safety = int(terminal_type == "common_safety_branch")
    if artificial_censored:
        assignment_status = "artificial_censored"
    elif terminal_time <= decision_time + GRACE and terminal_type != "administrative_end":
        assignment_status = "terminal_before_strategy_resolution"
    else:
        assignment_status = "strategy_completed"
    return {
        **escalation,
        "target_deviation_time": target_time,
        "target_deviation_reason": target_reason,
        "common_safety_time": common_safety_time,
        "renal_event_time": renal_time,
        "death_time": death_time,
        "alive_discharge_time": alive_discharge_time,
        "observation_end_time": observation_end_time,
        "artificial_censor_time": artificial_time,
        "artificial_censor_reason": artificial_reason,
        "terminal_time": terminal_time,
        "terminal_type": terminal_type,
        "renal_event": renal_event,
        "competing_death": competing_death,
        "competing_discharge": competing_discharge,
        "common_safety_branch": common_safety,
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
    signal_entries = load_hourly_signal_entries(stage1, CRRT_IDS | ECMO_IDS)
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
    decisions["trial_id"] = decisions.apply(lambda r: f"SICDBS1_C{int(r.CaseID)}_H{int(r.decision_hour_after_aki)}", axis=1)
    return cases, stage1, pressor, map_entries, signal_entries, decisions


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
        terminal = float(rec.terminal_time)
        censor_time = rec.artificial_censor_time
        for h in range(7):
            start = decision + h * HOUR
            end = decision + (h + 1) * HOUR if h < 6 else decision + 6 * HOUR
            # Treat risk intervals as left-open/right-closed for terminal
            # assignment. A deviation exactly at h+1 belongs to the interval
            # that just ended, not to both adjacent rows.
            if start >= terminal - 1e-6:
                continue
            censor_next = int(
                bool(rec.artificial_censored)
                and pd.notna(censor_time)
                and start - 1e-6 < float(censor_time) <= end + 1e-6
            )
            terminal_next = int(start - 1e-6 <= terminal <= end + 1e-6)
            rows.append(
                {
                    "trial_id": rec.trial_id,
                    "clone_id": rec.clone_id,
                    "assigned_strategy": rec.assigned_strategy,
                    "interval_index": h,
                    "row_type": "risk_interval" if h < 6 else "grace_end_boundary",
                    "interval_start": start,
                    "interval_end": end,
                    "censor_next": censor_next,
                    "terminal_next": terminal_next,
                    "terminal_type_if_next": rec.terminal_type if terminal_next else "",
                }
            )
    return pd.DataFrame(rows)


def clone_flow(decisions: pd.DataFrame, clones: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    rows = [
        {"metric": "eligible_decision_rows", "n": int(len(decisions)), "note": ""},
        {"metric": "unique_patients", "n": int(decisions["PatientID"].nunique()), "note": ""},
        {"metric": "clones_total", "n": int(len(clones)), "note": ""},
        {"metric": "strategy_a_clones", "n": int(clones["assigned_strategy"].eq("A_deintensification").sum()), "note": ""},
        {"metric": "strategy_b_clones", "n": int(clones["assigned_strategy"].eq("B_maintenance").sum()), "note": ""},
        {"metric": "assignment_panel_rows", "n": int(len(panel)), "note": ""},
        {"metric": "artificial_censored_clones", "n": int(clones["artificial_censored"].sum()), "note": ""},
        {"metric": "renal_event_terminal_clones", "n": int(clones["terminal_type"].eq("renal_progression").sum()), "note": "chronology only, not effect estimate"},
        {"metric": "death_competing_clones", "n": int(clones["terminal_type"].eq("death_competing").sum()), "note": ""},
        {"metric": "discharge_or_observation_competing_clones", "n": int(clones["terminal_type"].isin(["alive_discharge_competing", "observation_end_during_grace"]).sum()), "note": ""},
        {"metric": "common_safety_branch_clones", "n": int(clones["terminal_type"].eq("common_safety_branch").sum()), "note": ""},
    ]
    return pd.DataFrame(rows)


def artificial_censor_flow(clones: pd.DataFrame) -> pd.DataFrame:
    cens = clones[clones["artificial_censored"].eq(1)].copy()
    if cens.empty:
        return pd.DataFrame(columns=["assigned_strategy", "censor_hour", "artificial_censor_reason", "n_clones"])
    cens["censor_hour"] = np.floor((cens["artificial_censor_time"] - cens["decision_time"]) / HOUR + 1e-9).astype(int)
    return (
        cens.groupby(["assigned_strategy", "censor_hour", "artificial_censor_reason"])
        .size()
        .reset_index(name="n_clones")
        .sort_values(["assigned_strategy", "censor_hour", "artificial_censor_reason"])
    )


def adherence_counts(clones: pd.DataFrame) -> pd.DataFrame:
    return (
        clones.groupby(["assigned_strategy", "assignment_status", "terminal_type"])
        .size()
        .reset_index(name="n_clones")
        .sort_values(["assigned_strategy", "assignment_status", "terminal_type"])
    )


def chronology_audit(decisions: pd.DataFrame, clones: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    per_trial = clones.groupby("trial_id")["assigned_strategy"].agg(lambda x: sorted(x.tolist()))
    censor_counts = panel.groupby("clone_id")["censor_next"].sum()
    rows = [
        {"check": "clone_conservation", "pass": int(len(clones) == 2 * len(decisions)), "detail": f"{len(clones)} clones for {len(decisions)} trials"},
        {"check": "one_a_one_b_per_trial", "pass": int(per_trial.apply(lambda x: x == ["A_deintensification", "B_maintenance"]).all()), "detail": ""},
        {"check": "unique_clone_id", "pass": int(clones["clone_id"].is_unique), "detail": ""},
        {"check": "terminal_time_ge_decision", "pass": int((clones["terminal_time"] >= clones["decision_time"]).all()), "detail": ""},
        {"check": "terminal_time_le_admin", "pass": int((clones["terminal_time"] <= clones["administrative_end_time"]).all()), "detail": ""},
        {"check": "one_censor_row_per_artificial_censor", "pass": int(set(censor_counts[censor_counts.eq(1)].index) == set(clones.loc[clones["artificial_censored"].eq(1), "clone_id"]) and (censor_counts <= 1).all()), "detail": ""},
        {"check": "no_panel_rows_after_terminal", "pass": int((panel.merge(clones[["clone_id", "terminal_time"]], on="clone_id")["interval_start"] <= panel.merge(clones[["clone_id", "terminal_time"]], on="clone_id")["terminal_time"] + 1e-6).all()), "detail": ""},
    ]
    return pd.DataFrame(rows)


def risk_set_by_hour(panel: pd.DataFrame) -> pd.DataFrame:
    return (
        panel.groupby(["assigned_strategy", "interval_index", "row_type"])
        .agg(risk_rows=("clone_id", "size"), censor_next=("censor_next", "sum"), terminal_next=("terminal_next", "sum"))
        .reset_index()
        .sort_values(["assigned_strategy", "interval_index"])
    )


def boundary_cases(clones: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for reason in ["a_h3_gt_100pct", "a_h4_gt_100pct", "a_h5_gt_75pct", "a_h6_gt_75pct", "b_h1_lt_75pct", "b_h6_lt_75pct", "unrescued_prohibited_escalation"]:
        x = clones[clones["artificial_censor_reason"].eq(reason)].head(5)
        for rec in x.itertuples(index=False):
            rows.append(
                {
                    "clone_id": rec.clone_id,
                    "assigned_strategy": rec.assigned_strategy,
                    "reason": reason,
                    "decision_total_neq": rec.decision_total_neq,
                    "artificial_censor_time_from_decision_h": (rec.artificial_censor_time - rec.decision_time) / HOUR if pd.notna(rec.artificial_censor_time) else np.nan,
                    "terminal_type": rec.terminal_type,
                }
            )
    return pd.DataFrame(rows)


def no_effect_audit(decisions: pd.DataFrame, clones: pd.DataFrame, panel: pd.DataFrame, chronology: pd.DataFrame) -> pd.DataFrame:
    checks = [
        {"check": "effect_estimation_run", "pass": 1, "detail": "No A/B risk, RD, RR, P value, IPCW, or outcome model was run in S1."},
        {"check": "clone_conservation", "pass": int(len(clones) == 2 * len(decisions)), "detail": ""},
        {"check": "panel_has_censor_rows", "pass": int("censor_next" in panel.columns), "detail": ""},
        {"check": "chronology_all_pass", "pass": int(chronology["pass"].eq(1).all()), "detail": ""},
    ]
    return pd.DataFrame(checks)


def source_lock_ledger() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"component": "input_gate", "status": "SEALED_S0_2_FULL_HARMONIZED_GREEN", "detail": "Uses S0.2 pressor-only gate; fluid guardrail excluded from adherence."},
            {"component": "clone_creation", "status": "S1", "detail": "Two clones per eligible sequential decision row."},
            {"component": "exact_escalation", "status": "S1", "detail": "Medication interval change-points scanned for >=125% and +0.02 NE-equivalent escalation."},
            {"component": "rescue", "status": "S1", "detail": "MAP rescue applied to prohibited escalation; ECMO common safety branch recorded."},
            {"component": "outcome_effect", "status": "NOT_RUN", "detail": "S1 is effect-blind."},
        ]
    )


def readme_text(flow: pd.DataFrame) -> str:
    metrics = dict(zip(flow["metric"], flow["n"]))
    return textwrap.dedent(
        f"""
        # SICdb S1 Exact-Time Sequential Clone-Censor

        This package implements exact-time clone/censor chronology for the
        SICdb harmonized pressor-only replication. It does not fit IPCW and does
        not estimate A/B renal effects.

        ## Key counts

        - eligible decision rows: **{int(metrics.get('eligible_decision_rows', 0))}**
        - unique patients: **{int(metrics.get('unique_patients', 0))}**
        - clones: **{int(metrics.get('clones_total', 0))}**
        - artificial censored clones: **{int(metrics.get('artificial_censored_clones', 0))}**
        - common safety branch clones: **{int(metrics.get('common_safety_branch_clones', 0))}**

        ## Interpretation

        S1 upgrades the S0.2 hourly support gate to an exact-time clone-censor
        dataset. Prohibited pressor escalation is detected from SICdb medication
        interval change-points. The 250 mL fluid guardrail remains excluded from
        strategy adherence. Renal progression, RRT, death, and discharge are
        used only for chronology; this is not an effect analysis.
        """
    ).strip() + "\n"


def write_version() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"key": "run_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "phase", "value": "S1_exact_clone_censor"},
            {"key": "sicdb_source", "value": str(SICDB_RAW_DIR)},
            {"key": "mimic_h0_zip", "value": str(MIMIC_H0_ZIP)},
            {"key": "mimic_h0_zip_sha256", "value": sha256_file(MIMIC_H0_ZIP) if MIMIC_H0_ZIP.exists() else "missing"},
            {"key": "python", "value": sys.version.split()[0]},
            {"key": "pandas", "value": pd.__version__},
            {"key": "effect_estimation_run", "value": "0"},
        ]
    )


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log_path = LOG_DIR / f"s1_exact_clone_censor_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"

    log("rebuild S0.2 source-locked inputs")
    _, _, pressor, map_entries, signal_entries, decisions = build_inputs()
    decisions.to_csv(OUT / "S1_01_eligible_decision_rows.csv", index=False)

    log("build exact-time clones")
    clones = build_clones(decisions, pressor, map_entries, signal_entries)
    panel = build_assignment_panel(clones)
    flow = clone_flow(decisions, clones, panel)
    ac_flow = artificial_censor_flow(clones)
    adherence = adherence_counts(clones)
    chronology = chronology_audit(decisions, clones, panel)
    risk_hour = risk_set_by_hour(panel)
    boundaries = boundary_cases(clones)
    audit = no_effect_audit(decisions, clones, panel, chronology)

    write_csv("S1_02_clone_level_dataset.csv", clones)
    write_csv("S1_03_clone_flow_summary.csv", flow)
    write_csv("S1_04_artificial_censor_flow.csv", ac_flow)
    write_csv("S1_05_strategy_adherence_counts.csv", adherence)
    write_csv("S1_06_chronology_audit.csv", chronology)
    write_csv("S1_07_assignment_panel.csv", panel)
    write_csv("S1_08_risk_set_by_hour.csv", risk_hour)
    write_csv("S1_09_boundary_cases.csv", boundaries)
    write_csv("S1_10_no_effect_estimation_audit.csv", audit)
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", write_version())
    (OUT / "README.md").write_text(readme_text(flow), encoding="utf-8")
    log_path.write_text(json.dumps({"phase": "S1_exact_clone_censor", "created_at_utc": datetime.now(timezone.utc).isoformat()}, indent=2), encoding="utf-8")
    write_csv("sha256_manifest.txt", make_manifest(OUT))
    package = zip_package()
    log(f"wrote {package}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

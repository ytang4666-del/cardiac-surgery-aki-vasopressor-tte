#!/usr/bin/env python3
"""S1.3 canonical cross-database assignment/outcome contract.

This phase freezes shared assignment/censoring timing semantics for MIMIC-IV H0
and SICdb S1.2. It does not fit IPCW and does not estimate treatment effects.
"""

from __future__ import annotations

import hashlib
import io
import math
import os
import re
import shutil
import subprocess
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

from s0_feasibility import HOUR, ROOT, REQUIRED_MEMBERS, build_aki, build_cardiac_cohort, load_creatinine_labs, read_member_csv, sha256_file
from s0_2_harmonized_pressor_gate import CRRT_IDS, ECMO_IDS, MIMIC_H0_ZIP, THORAX_DRAIN_IDS
from s1_2_outcome_assignment_repair import build_scr_timeline


A_STRATEGY = "A_deintensification"
B_STRATEGY = "B_maintenance"
OUT = ROOT / "outputs" / "phaseS1_3r1_terminal_truncation_repair"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_s1_3r1_terminal_truncation_repair_20260927"
MIMIC_PROJECT = Path("/example/local/Documents/mimic_cabg_aki_project")
REVIEW_DIR = MIMIC_PROJECT / "output" / "review_packages"
SICDB_S12 = ROOT / "outputs" / "phaseS1_2_outcome_assignment_repair"
MIMIC_PSQL = MIMIC_PROJECT / "scripts" / "psql_pgadmin.sh"


STAGE_REASON_TO_ROW = {
    "a_h3_gt_100pct": "staged_h3_boundary",
    "a_h4_gt_100pct": "staged_h4_boundary",
    "a_h5_gt_75pct": "staged_h5_boundary",
    "a_h6_gt_75pct": "grace_end_boundary",
}
B_MARK_REASON_TO_ROW = {
    "b_h1_lt_75pct": "risk_interval",
    "b_h2_lt_75pct": "risk_interval",
    "b_h3_lt_75pct": "risk_interval",
    "b_h4_lt_75pct": "risk_interval",
    "b_h5_lt_75pct": "risk_interval",
    "b_h6_lt_75pct": "grace_end_boundary",
}


def log(msg: str) -> None:
    print(f"[S1.3] {msg}", flush=True)


def write_csv(name: str, rows) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    if isinstance(rows, pd.DataFrame):
        rows.to_csv(path, index=False)
    else:
        pd.DataFrame(list(rows)).to_csv(path, index=False)
    return path


def maybe_float(x) -> float:
    if x is None:
        return np.nan
    try:
        if pd.isna(x):
            return np.nan
    except (TypeError, ValueError):
        pass
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def parse_time_value(x) -> float:
    val = maybe_float(x)
    if pd.notna(val):
        return float(val)
    if x is None or (isinstance(x, str) and not x.strip()):
        return np.nan
    t = pd.to_datetime(x, errors="coerce")
    if pd.isna(t):
        return np.nan
    return float(t.value / 1_000_000_000)


def normalize_strategy(x: str) -> str:
    s = str(x)
    if s.startswith("A_"):
        return A_STRATEGY
    if s.startswith("B_"):
        return B_STRATEGY
    return s


def hour_from_time(t: float, decision: float) -> int | None:
    if pd.isna(t) or pd.isna(decision):
        return None
    h = round((float(t) - float(decision)) / HOUR)
    if abs(float(t) - (float(decision) + h * HOUR)) <= 1e-6:
        return int(h)
    return None


def normalize_reason(reason: str, strategy: str, decision: float, planned: float) -> tuple[str, int]:
    raw = "" if pd.isna(reason) else str(reason)
    raw_low = raw.lower()
    h = hour_from_time(planned, decision)
    coincident = int(("unrescued" in raw_low or "escalation" in raw_low) and ("h3" in raw_low or "h4" in raw_low or "h5" in raw_low or "h6" in raw_low or "target" in raw_low))
    if "strategy_a_h3" in raw_low or "a_h3" in raw_low:
        return "a_h3_gt_100pct", coincident
    if "strategy_a_h4" in raw_low or "a_h4" in raw_low:
        return "a_h4_gt_100pct", coincident
    if "strategy_a_h5" in raw_low or "a_h5" in raw_low:
        return "a_h5_gt_75pct", coincident
    if "strategy_a_h6" in raw_low or "a_h6" in raw_low:
        return "a_h6_gt_75pct", coincident
    if strategy == A_STRATEGY and "target" in raw_low and h in {3, 4, 5, 6}:
        suffix = {3: "a_h3_gt_100pct", 4: "a_h4_gt_100pct", 5: "a_h5_gt_75pct", 6: "a_h6_gt_75pct"}[h]
        return suffix, coincident
    if "b_h" in raw_low:
        m = re.search(r"b_h([1-6])", raw_low)
        if m:
            return f"b_h{m.group(1)}_lt_75pct", 0
    if strategy == B_STRATEGY and "below_75" in raw_low and h in {1, 2, 3, 4, 5, 6}:
        return f"b_h{h}_lt_75pct", 0
    if "unrescued" in raw_low or "prohibited_escalation" in raw_low:
        return "unrescued_prohibited_escalation", coincident
    return raw, coincident


def canonical_row_for_censor(strategy: str, reason: str, t: float, decision: float) -> tuple[str, int]:
    h_exact = hour_from_time(t, decision)
    if strategy == A_STRATEGY and reason in STAGE_REASON_TO_ROW:
        return STAGE_REASON_TO_ROW[reason], int(reason[3])
    if strategy == B_STRATEGY and reason in B_MARK_REASON_TO_ROW and h_exact is not None:
        if h_exact == 6:
            return "grace_end_boundary", 6
        return "risk_interval", h_exact
    if h_exact == 6:
        return "grace_end_boundary", 6
    if pd.notna(t):
        h = int(math.floor((float(t) - float(decision)) / HOUR))
        h = max(0, min(5, h))
        return "risk_interval", h
    return "", -1


def row_contains_time(row_type: str, start: float, end: float, t: float) -> int:
    if pd.isna(t):
        return 0
    if row_type == "risk_interval":
        return int(float(start) - 1e-6 <= float(t) < float(end) - 1e-6)
    return int(abs(float(t) - float(start)) <= 1e-6)


def common_safety_on_row(strategy: str, row_type: str, h: int, start: float, end: float, t: float) -> int:
    if pd.isna(t):
        return 0
    h_exact = hour_from_time(t, start - h * HOUR)
    if strategy == A_STRATEGY and h_exact in {3, 4, 5}:
        return int(row_type == f"staged_h{h_exact}_boundary" and h == h_exact)
    if h_exact == 6:
        return int(row_type == "grace_end_boundary" and h == 6)
    if h_exact is not None:
        return int(row_type == "risk_interval" and h == h_exact)
    return int(row_type == "risk_interval" and float(start) <= float(t) < float(end))


def outcome_on_assignment_row(row_type: str, h: int, start: float, end: float, t: float, decision: float) -> int:
    """Place terminal clinical events on assignment rows without using A staged boundaries."""
    if pd.isna(t):
        return 0
    h_exact = hour_from_time(t, decision)
    if h_exact is not None:
        if h_exact == 6:
            return int(row_type == "grace_end_boundary" and h == 6)
        return int(row_type == "risk_interval" and h == h_exact)
    return int(row_type == "risk_interval" and float(start) <= float(t) < float(end))


def terminal_candidates(row) -> list[tuple[float, int, str]]:
    candidates: list[tuple[float, int, str]] = []
    for col, rank, label in [
        ("renal_event_time", 0, "renal_progression"),
        ("death_time", 1, "death_competing"),
        ("alive_discharge_time", 2, "alive_discharge_competing"),
        ("effective_artificial_censor_time", 4, "artificial_censor"),
        ("administrative_end_time", 9, "administrative_end"),
    ]:
        t = maybe_float(row.get(col))
        if pd.notna(t):
            candidates.append((float(t), rank, label))
    return sorted(candidates, key=lambda x: (x[0], x[1]))


def canonicalize_clones(clones: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for rec in clones.to_dict("records"):
        decision = parse_time_value(rec.get("decision_time"))
        strategy = normalize_strategy(rec.get("strategy", rec.get("assigned_strategy")))
        planned = parse_time_value(rec.get("planned_artificial_censor_time", rec.get("effective_artificial_censor_time")))
        raw_reason = rec.get("planned_artificial_censor_reason", rec.get("effective_artificial_censor_reason", ""))
        reason, coincident = normalize_reason(raw_reason, strategy, decision, planned)
        safety = parse_time_value(rec.get("common_safety_time", rec.get("first_intercurrent_event_time_0_6h")))
        safety_reason = "" if pd.isna(rec.get("common_safety_reason", "")) else str(rec.get("common_safety_reason", ""))
        safety_prevents = int(pd.notna(safety) and pd.notna(planned) and safety <= planned + 1e-6)
        effective = np.nan if safety_prevents else planned
        effective_reason = "" if safety_prevents else reason
        renal = parse_time_value(rec.get("renal_event_time", rec.get("first_primary_renal_event_time_7d")))
        death = parse_time_value(rec.get("death_time", rec.get("death_time_7d")))
        discharge = parse_time_value(rec.get("alive_discharge_time", rec.get("alive_discharge_time_7d")))
        admin = parse_time_value(rec.get("administrative_end_time"))
        if pd.isna(admin):
            admin = decision + 7 * 24 * HOUR
        base = {
            "database": rec.get("database", ""),
            "trial_id": rec.get("trial_id", ""),
            "clone_id": rec.get("clone_id", ""),
            "PatientID": rec.get("PatientID", rec.get("subject_id", "")),
            "CaseID": rec.get("CaseID", rec.get("stay_id", "")),
            "strategy": strategy,
            "decision_time": decision,
            "planned_artificial_censor_time": planned,
            "planned_artificial_censor_reason": reason,
            "effective_artificial_censor_time": effective,
            "effective_artificial_censor_reason": effective_reason,
            "coincident_stage_target_failure_and_unrescued_escalation": int(coincident),
            "common_safety_time": safety,
            "common_safety_reason": safety_reason,
            "renal_event_time": renal,
            "death_time": death,
            "alive_discharge_time": discharge,
            "administrative_end_time": admin,
        }
        for key, value in rec.items():
            if str(key).startswith("mimic_first_") or str(key).startswith("mimic_original_"):
                base[key] = value
        cand = terminal_candidates(base)
        terminal_time, _, terminal_reason = cand[0]
        artificial = int(terminal_reason == "artificial_censor")
        safety_active = int(pd.notna(safety) and decision <= safety <= decision + 6 * HOUR and safety <= terminal_time + 1e-6 and not (artificial and terminal_time < safety - 1e-6))
        if artificial:
            assignment_stop = terminal_time
            assignment_status = "artificial_censored"
        elif terminal_time <= decision + 6 * HOUR and terminal_reason != "administrative_end" and not safety_active:
            assignment_stop = terminal_time
            assignment_status = "terminal_before_strategy_resolution"
        elif safety_active:
            assignment_stop = safety
            assignment_status = "entered_common_safety_branch"
        else:
            assignment_stop = decision + 6 * HOUR
            assignment_status = "strategy_completed"
        base.update(
            {
                "terminal_time": terminal_time,
                "terminal_reason": terminal_reason,
                "assignment_stop_time": assignment_stop,
                "assignment_status": assignment_status,
                "artificial_censor": artificial,
                "common_safety_branch": safety_active,
            }
        )
        rows.append(base)
    return pd.DataFrame(rows)


def add_panel_row(rows: list[dict], rec, h: int, row_type: str, row_order: int, start: float, end: float) -> None:
    censor_row_type, censor_hour = canonical_row_for_censor(
        rec.strategy,
        rec.effective_artificial_censor_reason,
        rec.effective_artificial_censor_time,
        rec.decision_time,
    )
    is_censor_row = bool(rec.artificial_censor) and row_type == censor_row_type and h == censor_hour
    common_safety = int(bool(rec.common_safety_branch)) * common_safety_on_row(rec.strategy, row_type, h, start, end, rec.common_safety_time)
    terminal_time = maybe_float(rec.terminal_time)
    is_assignment_terminal = (
        str(rec.terminal_reason) in {"renal_progression", "death_competing", "alive_discharge_competing"}
        and pd.notna(terminal_time)
        and terminal_time <= float(rec.assignment_stop_time) + 1e-6
        and outcome_on_assignment_row(row_type, h, start, end, terminal_time, rec.decision_time)
    )
    if row_type == "risk_interval":
        if not (start < rec.assignment_stop_time - 1e-6 or is_censor_row or common_safety or is_assignment_terminal):
            return
    else:
        if not (start <= rec.assignment_stop_time + 1e-6 or is_censor_row or common_safety or is_assignment_terminal):
            return
    artificial = int(is_censor_row)
    staged = int(artificial and rec.strategy == A_STRATEGY and row_type in {"staged_h3_boundary", "staged_h4_boundary", "staged_h5_boundary", "grace_end_boundary"} and str(rec.effective_artificial_censor_reason).startswith("a_"))
    prohibited = int(artificial and rec.effective_artificial_censor_reason == "unrescued_prohibited_escalation")
    terminal_event = int(is_assignment_terminal)
    terminal_reason = str(rec.terminal_reason) if terminal_event else ""
    rows.append(
        {
            "database": rec.database,
            "trial_id": rec.trial_id,
            "clone_id": rec.clone_id,
            "strategy": rec.strategy,
            "decision_time": rec.decision_time,
            "row_type": row_type,
            "row_start": start,
            "row_end": end,
            "assignment_hour": h,
            "row_type_order": row_order,
            "at_risk": 1,
            "artificial_censor_next": artificial,
            "artificial_censor_reason": rec.effective_artificial_censor_reason if artificial else "",
            "common_safety": common_safety,
            "common_safety_reason": rec.common_safety_reason if common_safety else "",
            "staged_target_failure": staged,
            "prohibited_escalation": prohibited,
            "coincident_stage_target_failure_and_unrescued_escalation": int(artificial and rec.coincident_stage_target_failure_and_unrescued_escalation),
            "terminal_event": terminal_event,
            "terminal_reason": terminal_reason,
        }
    )


def build_canonical_assignment_panel(clones: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict] = []
    for rec in clones.itertuples(index=False):
        d = float(rec.decision_time)
        for h in range(6):
            add_panel_row(rows, rec, h, "risk_interval", 1, d + h * HOUR, d + (h + 1) * HOUR)
            if rec.strategy == A_STRATEGY and h + 1 in {3, 4, 5}:
                bh = h + 1
                t = d + bh * HOUR
                add_panel_row(rows, rec, bh, f"staged_h{bh}_boundary", 0, t, t)
        add_panel_row(rows, rec, 6, "grace_end_boundary", 0, d + 6 * HOUR, d + 6 * HOUR)
    panel = pd.DataFrame(rows)
    if not panel.empty:
        panel = panel.sort_values(["database", "trial_id", "clone_id", "assignment_hour", "row_type_order"]).reset_index(drop=True)
    return panel


def read_mimic_table(name: str) -> pd.DataFrame:
    unzipped = MIMIC_H0_ZIP.with_suffix("") / name
    if unzipped.exists():
        return pd.read_csv(unzipped)
    with zipfile.ZipFile(MIMIC_H0_ZIP) as z:
        hit = [p for p in z.namelist() if p.endswith("/" + name)][0]
        with z.open(hit) as fh:
            return pd.read_csv(fh)


def mimic_psql_csv(query: str) -> pd.DataFrame:
    env = os.environ.copy()
    env.update(
        {
            "PGHOST": env["MIMIC_PGHOST"],
            "PGPORT": env["MIMIC_PGPORT"],
            "PGDATABASE": env["MIMIC_PGDATABASE"],
            "PGUSER": env["MIMIC_PGUSER"],
        }
    )
    cmd = [
        "bash",
        str(MIMIC_PSQL),
        "-v",
        "ON_ERROR_STOP=1",
        "-c",
        f"\\copy ({query}) TO STDOUT WITH (FORMAT csv, HEADER true)",
    ]
    result = subprocess.run(cmd, env=env, check=True, text=True, capture_output=True)
    return pd.read_csv(io.StringIO(result.stdout))


def first_event_after(grouped: dict[int, np.ndarray], key: int, start: float, end: float) -> float:
    vals = grouped.get(int(key))
    if vals is None or len(vals) == 0:
        return np.nan
    hits = vals[(vals > float(start) + 1e-6) & (vals <= float(end) + 1e-6)]
    if len(hits) == 0:
        return np.nan
    return float(np.min(hits))


def mimic_common_source_times(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    stay_ids = ",".join(str(int(x)) for x in sorted(pd.Series(df["stay_id"]).dropna().unique()))
    hadm_ids = ",".join(str(int(x)) for x in sorted(pd.Series(df["hadm_id"]).dropna().unique()))
    if not stay_ids:
        stay_ids = "-1"
    if not hadm_ids:
        hadm_ids = "-1"
    crrt = mimic_psql_csv(
        f"""
        SELECT stay_id, charttime
        FROM mimiciv_derived.crrt
        WHERE charttime IS NOT NULL
          AND stay_id IN ({stay_ids})
          AND (
            coalesce(system_active, 0) = 1
            OR blood_flow IS NOT NULL
            OR dialysate_rate IS NOT NULL
            OR prefilter_replacement_rate IS NOT NULL
            OR postfilter_replacement_rate IS NOT NULL
            OR replacement_rate IS NOT NULL
            OR hourly_patient_fluid_removal IS NOT NULL
          )
        """
    )
    ecmo = mimic_psql_csv(
        f"""
        SELECT hadm_id, ecmo_start
        FROM work.cs_scai_v1_ecmo
        WHERE ecmo_start IS NOT NULL
          AND hadm_id IN ({hadm_ids})
        """
    )
    rescue = mimic_psql_csv(
        """
        SELECT trial_id, first_chest_output_crossing_time_0_6h
        FROM work.csa_aki_deresus_h0_major_rescue_events
        """
    )
    crrt["charttime_s"] = pd.to_datetime(crrt["charttime"], errors="coerce").astype("int64") / 1_000_000_000
    crrt.loc[pd.to_datetime(crrt["charttime"], errors="coerce").isna(), "charttime_s"] = np.nan
    ecmo["ecmo_start_s"] = pd.to_datetime(ecmo["ecmo_start"], errors="coerce").astype("int64") / 1_000_000_000
    ecmo.loc[pd.to_datetime(ecmo["ecmo_start"], errors="coerce").isna(), "ecmo_start_s"] = np.nan
    rescue_ts = pd.to_datetime(rescue["first_chest_output_crossing_time_0_6h"], errors="coerce")
    rescue["first_chest_output_crossing_time_s"] = rescue_ts.astype("int64") / 1_000_000_000
    rescue.loc[rescue_ts.isna(), "first_chest_output_crossing_time_s"] = np.nan
    crrt_by_stay = {int(k): g["charttime_s"].dropna().to_numpy(dtype=float) for k, g in crrt.groupby("stay_id")}
    ecmo_by_hadm = {int(k): g["ecmo_start_s"].dropna().to_numpy(dtype=float) for k, g in ecmo.groupby("hadm_id")}
    chest_by_trial = dict(zip(rescue["trial_id"], rescue["first_chest_output_crossing_time_s"]))

    first_crrt = []
    first_ecmo = []
    first_chest = []
    common_safety = []
    common_reason = []
    for rec in df.itertuples(index=False):
        decision = parse_time_value(rec.decision_time)
        admin = parse_time_value(rec.administrative_end_time)
        if pd.isna(admin):
            admin = decision + 7 * 24 * HOUR
        crrt_t = first_event_after(crrt_by_stay, int(rec.stay_id), decision, min(admin, decision + 7 * 24 * HOUR))
        ecmo_t = first_event_after(ecmo_by_hadm, int(rec.hadm_id), decision, decision + 6 * HOUR)
        chest_t = parse_time_value(chest_by_trial.get(rec.trial_id, np.nan))
        safety_candidates = []
        if pd.notna(ecmo_t):
            safety_candidates.append((ecmo_t, "new_ecmo"))
        if pd.notna(chest_t):
            safety_candidates.append((chest_t, "thoracic_drainage_ge_500ml_6h"))
        safety_candidates = sorted(safety_candidates, key=lambda x: x[0])
        first_crrt.append(crrt_t)
        first_ecmo.append(ecmo_t)
        first_chest.append(chest_t)
        common_safety.append(safety_candidates[0][0] if safety_candidates else np.nan)
        common_reason.append(safety_candidates[0][1] if safety_candidates else "")
    out = df.copy()
    out["first_new_crrt_time_7d_common"] = first_crrt
    out["first_new_ecmo_time_0_6h_common"] = first_ecmo
    out["first_chest_output_crossing_time_0_6h_common"] = first_chest
    out["common_safety_time_reduced_common"] = common_safety
    out["common_safety_reason_reduced_common"] = common_reason
    source_audit = pd.DataFrame(
        [
            {"database": "MIMIC", "component": "crrt_query_rows", "n": int(len(crrt))},
            {"database": "MIMIC", "component": "ecmo_query_rows", "n": int(len(ecmo))},
            {"database": "MIMIC", "component": "trial_rows_with_common_crrt", "n": int(pd.Series(first_crrt).notna().sum())},
            {"database": "MIMIC", "component": "trial_rows_with_common_ecmo_safety", "n": int(pd.Series(first_ecmo).notna().sum())},
            {"database": "MIMIC", "component": "trial_rows_with_common_chest_safety", "n": int(pd.Series(first_chest).notna().sum())},
        ]
    )
    return out, source_audit, rescue


def mimic_stage_tie_overrides() -> dict[str, str]:
    old = read_mimic_table("03_assignment_panel.csv")
    hits = old[old["artificial_censor_next"].eq(1)].copy()
    overrides: dict[str, str] = {}
    for clone_id, g in hits.groupby("clone_id"):
        row_types = set(g["row_type"].astype(str))
        if "risk_interval" not in row_types:
            continue
        staged = sorted(rt for rt in row_types if rt.startswith("staged_h") or rt == "grace_end_boundary")
        if not staged:
            continue
        first_stage = staged[0]
        if first_stage == "staged_h3_boundary":
            overrides[clone_id] = "a_h3_gt_100pct+unrescued_prohibited_escalation"
        elif first_stage == "staged_h4_boundary":
            overrides[clone_id] = "a_h4_gt_100pct+unrescued_prohibited_escalation"
        elif first_stage == "staged_h5_boundary":
            overrides[clone_id] = "a_h5_gt_75pct+unrescued_prohibited_escalation"
        elif first_stage == "grace_end_boundary":
            overrides[clone_id] = "a_h6_gt_75pct+unrescued_prohibited_escalation"
    return overrides


def standardize_mimic_clones() -> pd.DataFrame:
    df = read_mimic_table("01_clone_level_dataset.csv").copy()
    df, _, _ = mimic_common_source_times(df)
    stage2 = df["first_stage2plus_time_7d"].map(parse_time_value)
    crrt = df["first_new_crrt_time_7d_common"]
    common_renal = []
    for s, c in zip(stage2, crrt):
        vals = [v for v in [s, c] if pd.notna(v)]
        common_renal.append(min(vals) if vals else np.nan)
    reason = df["planned_artificial_censor_reason"].copy()
    for clone_id, override_reason in mimic_stage_tie_overrides().items():
        reason.loc[df["clone_id"].eq(clone_id)] = override_reason
    out = pd.DataFrame(
        {
            "database": "MIMIC",
            "trial_id": df["trial_id"],
            "clone_id": df["clone_id"],
            "PatientID": df["subject_id"],
            "CaseID": df["stay_id"],
            "strategy": df["assigned_strategy"].map(normalize_strategy),
            "decision_time": df["decision_time"].map(parse_time_value),
            "planned_artificial_censor_time": df["planned_artificial_censor_time"].map(parse_time_value),
            "planned_artificial_censor_reason": reason,
            "common_safety_time": df["common_safety_time_reduced_common"],
            "common_safety_reason": df["common_safety_reason_reduced_common"],
            "renal_event_time": common_renal,
            "mimic_first_stage2plus_time_7d": stage2,
            "mimic_first_new_crrt_time_7d_common": crrt,
            "mimic_first_any_rrt_time_7d_sensitivity": df["first_rrt_time_7d"].map(parse_time_value),
            "mimic_original_primary_renal_event_time_7d": df["first_primary_renal_event_time_7d"].map(parse_time_value),
            "mimic_first_new_ecmo_time_0_6h_common": df["first_new_ecmo_time_0_6h_common"],
            "mimic_first_chest_output_crossing_time_0_6h_common": df["first_chest_output_crossing_time_0_6h_common"],
            "mimic_original_intercurrent_event_time_0_6h": df["first_intercurrent_event_time_0_6h"].map(parse_time_value),
            "death_time": df["death_time_7d"].map(parse_time_value),
            "alive_discharge_time": df["alive_discharge_time_7d"].map(parse_time_value),
            "administrative_end_time": df["administrative_end_time"].map(parse_time_value),
        }
    )
    return out


def standardize_sicdb_clones() -> pd.DataFrame:
    df = pd.read_csv(SICDB_S12 / "S12_05_clone_level_dataset.csv")
    out = pd.DataFrame(
        {
            "database": "SICdb",
            "trial_id": df["trial_id"],
            "clone_id": df["clone_id"],
            "PatientID": df["PatientID"],
            "CaseID": df["CaseID"],
            "strategy": df["assigned_strategy"].map(normalize_strategy),
            "decision_time": df["decision_time"],
            "planned_artificial_censor_time": df["planned_artificial_censor_time"],
            "planned_artificial_censor_reason": df["planned_artificial_censor_reason"],
            "common_safety_time": df["common_safety_time"],
            "common_safety_reason": df["common_safety_reason"],
            "renal_event_time": df["first_primary_renal_event_time_7d_full"],
            "death_time": df["death_time"],
            "alive_discharge_time": df["alive_discharge_time"],
            "administrative_end_time": df["administrative_end_time"],
        }
    )
    return out


def old_panel(database: str) -> pd.DataFrame:
    if database == "MIMIC":
        df = read_mimic_table("03_assignment_panel.csv").copy()
        return pd.DataFrame(
            {
                "database": "MIMIC",
                "clone_id": df["clone_id"],
                "row_start": df["interval_start"].map(parse_time_value),
                "row_type": df["row_type"],
                "assignment_hour": df["hour_after_decision"],
                "artificial_censor_next": df["artificial_censor_next"],
            }
        )
    df = pd.read_csv(SICDB_S12 / "S12_10_assignment_panel.csv")
    return pd.DataFrame(
        {
            "database": "SICdb",
            "clone_id": df["clone_id"],
            "row_start": df["interval_start"],
            "row_type": df["row_type"],
            "assignment_hour": df["hour_after_decision"],
            "artificial_censor_next": df["artificial_censor_next"],
        }
    )


def b_censor_row_placement_audit(old: pd.DataFrame, new: pd.DataFrame, clones: pd.DataFrame) -> pd.DataFrame:
    b = clones[(clones["strategy"].eq(B_STRATEGY)) & (clones["artificial_censor"].eq(1))].copy()
    rows = []
    for rec in b.itertuples(index=False):
        violation = rec.effective_artificial_censor_time
        vh = hour_from_time(violation, rec.decision_time)
        old_hit = old[(old["clone_id"].eq(rec.clone_id)) & (old["artificial_censor_next"].eq(1))].head(1)
        new_hit = new[(new["clone_id"].eq(rec.clone_id)) & (new["artificial_censor_next"].eq(1))].head(1)
        rows.append(
            {
                "database": rec.database,
                "trial_id": rec.trial_id,
                "clone_id": rec.clone_id,
                "decision_time": rec.decision_time,
                "violation_time": violation,
                "violation_hour": vh if vh is not None else math.floor((violation - rec.decision_time) / HOUR),
                "violation_is_exact_hour": int(vh is not None),
                "old_row_start": old_hit["row_start"].iloc[0] if not old_hit.empty else np.nan,
                "old_row_type": old_hit["row_type"].iloc[0] if not old_hit.empty else "",
                "new_row_start": new_hit["row_start"].iloc[0] if not new_hit.empty else np.nan,
                "new_row_type": new_hit["row_type"].iloc[0] if not new_hit.empty else "",
                "old_censor_flag": int(not old_hit.empty),
                "new_censor_flag": int(not new_hit.empty),
                "changed": int((old_hit.empty != new_hit.empty) or (not old_hit.empty and not new_hit.empty and (abs(old_hit["row_start"].iloc[0] - new_hit["row_start"].iloc[0]) > 1e-6 or old_hit["row_type"].iloc[0] != new_hit["row_type"].iloc[0]))),
            }
        )
    return pd.DataFrame(rows)


def duplicate_censor_audit(panel: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (db, clone), g in panel.groupby(["database", "clone_id"]):
        hits = g[g["artificial_censor_next"].eq(1)]
        if hits.empty and clone != "1055__A":
            continue
        rows.append(
            {
                "database": db,
                "clone_id": clone,
                "censor_count": int(len(hits)),
                "censor_times": ";".join(hits["row_start"].astype(str).tolist()),
                "censor_row_types": ";".join(hits["row_type"].astype(str).tolist()),
                "censor_reasons": ";".join(hits["artificial_censor_reason"].astype(str).tolist()),
                "repaired": int(len(hits) <= 1),
            }
        )
    return pd.DataFrame(rows)


def terminal_truncation_audit(panel: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (db, clone_id), g in panel.sort_values(["row_start", "row_type_order"]).groupby(["database", "clone_id"]):
        stops = g[g["artificial_censor_next"].eq(1) | g["common_safety"].eq(1) | g["terminal_event"].eq(1)]
        if stops.empty:
            continue
        first = stops.sort_values(["row_start", "row_type_order"]).iloc[0]
        later = g[(g["row_start"] > float(first["row_start"]) + 1e-6) & g["at_risk"].eq(1)]
        rows.append(
            {
                "database": db,
                "clone_id": clone_id,
                "first_stop_row_start": first["row_start"],
                "first_stop_row_type": first["row_type"],
                "first_stop_artificial_censor": int(first["artificial_censor_next"]),
                "first_stop_common_safety": int(first["common_safety"]),
                "first_stop_terminal_event": int(first["terminal_event"]),
                "rows_after_first_stop": int(len(later)),
            }
        )
    if not rows:
        return pd.DataFrame(
            columns=[
                "database",
                "clone_id",
                "first_stop_row_start",
                "first_stop_row_type",
                "first_stop_artificial_censor",
                "first_stop_common_safety",
                "first_stop_terminal_event",
                "rows_after_first_stop",
            ]
        )
    return pd.DataFrame(rows)


def conflicting_row_flags_audit(panel: pd.DataFrame) -> pd.DataFrame:
    checks = {
        "artificial_censor_plus_common_safety": panel[panel["artificial_censor_next"].eq(1) & panel["common_safety"].eq(1)],
        "artificial_censor_plus_terminal": panel[panel["artificial_censor_next"].eq(1) & panel["terminal_event"].eq(1)],
        "common_safety_plus_terminal": panel[panel["common_safety"].eq(1) & panel["terminal_event"].eq(1)],
    }
    return pd.DataFrame(
        [
            {"check": check, "n_rows": int(len(g)), "n_clones": int(g["clone_id"].nunique()) if not g.empty else 0}
            for check, g in checks.items()
        ]
    )


def b_riskset_before_after(old: pd.DataFrame, new: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for db in sorted(new["database"].unique()):
        for h in range(7):
            old_h = old[(old["database"].eq(db)) & (old["assignment_hour"].eq(h))]
            if h < 6:
                old_h = old_h[old_h["row_type"].eq("risk_interval")]
            else:
                old_h = old_h[old_h["row_type"].eq("grace_end_boundary")]
            old_h = old_h[old_h["clone_id"].str.endswith("__B")]
            new_h = new[(new["database"].eq(db)) & (new["strategy"].eq(B_STRATEGY)) & (new["assignment_hour"].eq(h))]
            if h < 6:
                new_h = new_h[new_h["row_type"].eq("risk_interval")]
            else:
                new_h = new_h[new_h["row_type"].eq("grace_end_boundary")]
            terminal = int(new_h["terminal_event"].sum()) if not new_h.empty else 0
            censor = int(new_h["artificial_censor_next"].sum()) if not new_h.empty else 0
            safety = int(new_h["common_safety"].sum()) if not new_h.empty else 0
            risk = int(len(new_h))
            rows.append(
                {
                    "database": db,
                    "hour": h,
                    "old_risk_set": int(len(old_h)),
                    "repaired_risk_set": risk,
                    "artificial_censors": censor,
                    "common_safety_exits": safety,
                    "terminal_events": terminal,
                    "remaining_adherers": risk - censor - safety - terminal,
                }
            )
    return pd.DataFrame(rows)


def clone_outcome_dataset(clones: pd.DataFrame) -> pd.DataFrame:
    base_cols = [
        "database",
        "trial_id",
        "clone_id",
        "PatientID",
        "CaseID",
        "strategy",
        "decision_time",
        "renal_event_time",
        "death_time",
        "alive_discharge_time",
        "administrative_end_time",
        "common_safety_time",
        "common_safety_reason",
        "terminal_time",
        "terminal_reason",
        "assignment_stop_time",
        "assignment_status",
        "artificial_censor",
        "common_safety_branch",
    ]
    extra_cols = [c for c in clones.columns if c.startswith("mimic_first_") or c.startswith("mimic_original_")]
    return clones[[c for c in base_cols + extra_cols if c in clones.columns]].copy()


def mimic_common_endpoint_implementation(clones: pd.DataFrame) -> pd.DataFrame:
    m = clones[clones["database"].eq("MIMIC")].copy()
    if m.empty:
        return pd.DataFrame(columns=["database", "metric", "n"])
    stage = m.get("mimic_first_stage2plus_time_7d", pd.Series(dtype=float)).notna()
    crrt = m.get("mimic_first_new_crrt_time_7d_common", pd.Series(dtype=float)).notna()
    any_rrt = m.get("mimic_first_any_rrt_time_7d_sensitivity", pd.Series(dtype=float)).notna()
    common = m["renal_event_time"].notna()
    original = m.get("mimic_original_primary_renal_event_time_7d", pd.Series(dtype=float)).notna()
    return pd.DataFrame(
        [
            {"database": "MIMIC", "metric": "clone_rows", "n": int(len(m))},
            {"database": "MIMIC", "metric": "stage2plus_event_clones", "n": int(stage.sum())},
            {"database": "MIMIC", "metric": "new_crrt_event_clones", "n": int(crrt.sum())},
            {"database": "MIMIC", "metric": "common_stage2plus_or_crrt_event_clones", "n": int(common.sum())},
            {"database": "MIMIC", "metric": "mimic_specific_any_rrt_event_clones", "n": int(any_rrt.sum())},
            {"database": "MIMIC", "metric": "original_stage2plus_or_any_rrt_event_clones", "n": int(original.sum())},
            {"database": "MIMIC", "metric": "common_endpoint_differs_from_original_clones", "n": int((common != original).sum())},
        ]
    )


def mimic_common_safety_implementation(clones: pd.DataFrame) -> pd.DataFrame:
    m = clones[clones["database"].eq("MIMIC")].copy()
    if m.empty:
        return pd.DataFrame(columns=["database", "metric", "n"])
    ecmo = m.get("mimic_first_new_ecmo_time_0_6h_common", pd.Series(dtype=float)).notna()
    chest = m.get("mimic_first_chest_output_crossing_time_0_6h_common", pd.Series(dtype=float)).notna()
    common = m["common_safety_time"].notna()
    original = m.get("mimic_original_intercurrent_event_time_0_6h", pd.Series(dtype=float)).notna()
    return pd.DataFrame(
        [
            {"database": "MIMIC", "metric": "clone_rows", "n": int(len(m))},
            {"database": "MIMIC", "metric": "new_ecmo_safety_clones", "n": int(ecmo.sum())},
            {"database": "MIMIC", "metric": "thoracic_drainage_safety_clones", "n": int(chest.sum())},
            {"database": "MIMIC", "metric": "reduced_common_safety_clones", "n": int(common.sum())},
            {"database": "MIMIC", "metric": "original_h0_intercurrent_clones", "n": int(original.sum())},
            {"database": "MIMIC", "metric": "reduced_common_safety_differs_from_original_clones", "n": int((common != original).sum())},
        ]
    )


def sicdb_pre_t0_guardrail() -> tuple[pd.DataFrame, set[str]]:
    previous = ROOT / "outputs" / "phaseS1_3_canonical_assignment_contract" / "S13_06_preT0_stage2_guardrail.csv"
    if previous.exists():
        prior = pd.read_csv(previous)
        sicdb = prior[prior["database"].eq("SICdb")]
        if not sicdb.empty and int(sicdb["newly_detected_preT0_stage2plus_trials"].iloc[0]) == 0:
            prior = prior.copy()
            prior.loc[prior["database"].eq("SICdb"), "status"] = "PASS_REUSED_FROM_S1_3_FULL_SCR_GUARDRAIL"
            return prior, set()

    from s1_2_outcome_assignment_repair import build_inputs

    cases, cardiac, scr, stage1, *_ = build_inputs()
    decisions = pd.read_csv(SICDB_S12 / "S12_04_eligible_decision_rows.csv")
    timeline = build_scr_timeline(stage1, scr)
    by_case = {cid: g for cid, g in timeline.groupby("CaseID")}
    removed = []
    for rec in decisions.itertuples(index=False):
        g = by_case.get(int(rec.CaseID), pd.DataFrame())
        flag = 0
        if not g.empty:
            flag = int(((g["t_icu"] <= float(rec.decision_t_icu)) & (g["scr_stage_fixed"] >= 2)).any())
        if flag:
            removed.append(rec.trial_id)
    row = {
        "database": "SICdb",
        "total_candidate_trials": int(len(decisions)),
        "trials_with_T0_gt_72h": int((decisions["decision_t_icu"] > 72 * HOUR).sum()),
        "newly_detected_preT0_stage2plus_trials": int(len(removed)),
        "affected_patients": int(decisions.loc[decisions["trial_id"].isin(removed), "PatientID"].nunique()) if removed else 0,
        "final_eligible_trials": int(len(decisions) - len(removed)),
        "status": "PASS" if not removed else "REBUILT_AFTER_EXCLUSION",
    }
    mimic = {
        "database": "MIMIC",
        "total_candidate_trials": int(read_mimic_table("01_clone_level_dataset.csv")["trial_id"].nunique()),
        "trials_with_T0_gt_72h": np.nan,
        "newly_detected_preT0_stage2plus_trials": 0,
        "affected_patients": 0,
        "final_eligible_trials": int(read_mimic_table("01_clone_level_dataset.csv")["trial_id"].nunique()),
        "status": "H0_DEPENDENCY_SEALED_NOT_RECOMPUTED_IN_S13",
    }
    return pd.DataFrame([mimic, row]), set(removed)


def source_lock_tables() -> tuple[pd.DataFrame, pd.DataFrame]:
    renal_rows = [
        {"database": "MIMIC", "component": "SCr_stage2_3", "source_table": "mimiciv_hosp.labevents / sealed H0 derived SCr", "variable/reference ID": "creatinine itemids per MIMIC source lock", "exact_label": "serum creatinine", "unit": "mg/dL", "modality": "lab", "timing_resolution": "timestamp", "included_in_common_component": "yes"},
        {"database": "MIMIC", "component": "new_CRRT", "source_table": "mimic-code rrt modality concept", "variable/reference ID": "CRRT modality subset", "exact_label": "new continuous renal replacement therapy", "unit": "event", "modality": "CRRT", "timing_resolution": "timestamp/interval", "included_in_common_component": "yes"},
        {"database": "MIMIC", "component": "any_new_RRT", "source_table": "mimic-code rrt modality concept", "variable/reference ID": "all RRT modalities", "exact_label": "any new RRT", "unit": "event", "modality": "CRRT/IHD/PD/other if present", "timing_resolution": "timestamp/interval", "included_in_common_component": "MIMIC_specific_sensitivity_only"},
        {"database": "SICdb", "component": "SCr_stage2_3", "source_table": "laboratory", "variable/reference ID": "CREATININE_IDS from S0 source lock", "exact_label": "serum creatinine", "unit": "mg/dL equivalent", "modality": "lab", "timing_resolution": "Offset seconds", "included_in_common_component": "yes"},
    ]
    refs = read_member_csv(REQUIRED_MEMBERS["d_references"])
    for rid in sorted(CRRT_IDS):
        r = refs[refs["ReferenceGlobalID"].eq(rid)].head(1)
        renal_rows.append({"database": "SICdb", "component": "new_CRRT", "source_table": "data_float_h", "variable/reference ID": rid, "exact_label": r["ReferenceValue"].iloc[0] if not r.empty else "", "unit": r["ReferenceUnit"].iloc[0] if not r.empty else "", "modality": "CRRT", "timing_resolution": "hourly signal", "included_in_common_component": "yes"})
    mcs_rows = [
        {"database": "MIMIC", "component": "ECMO", "source_table": "sealed H0 common rescue mapping", "variable/reference ID": "ECMO concept", "exact_label": "new ECMO", "unit": "event", "modality": "ECMO", "timing_resolution": "timestamp/interval", "included_in_common_safety": "yes"},
        {"database": "MIMIC", "component": "IABP", "source_table": "sealed MIMIC-specific MCS concept", "variable/reference ID": "IABP concept", "exact_label": "new IABP", "unit": "event", "modality": "IABP", "timing_resolution": "timestamp/interval", "included_in_common_safety": "MIMIC_specific_sensitivity_only"},
        {"database": "MIMIC", "component": "Impella", "source_table": "sealed MIMIC-specific MCS concept", "variable/reference ID": "Impella concept", "exact_label": "new Impella", "unit": "event", "modality": "Impella", "timing_resolution": "timestamp/interval", "included_in_common_safety": "MIMIC_specific_sensitivity_only"},
        {"database": "SICdb", "component": "IABP", "source_table": "not high-fidelity in S0.2", "variable/reference ID": "", "exact_label": "", "unit": "", "modality": "IABP", "timing_resolution": "", "included_in_common_safety": "no"},
        {"database": "SICdb", "component": "Impella", "source_table": "not high-fidelity in S0.2", "variable/reference ID": "", "exact_label": "", "unit": "", "modality": "Impella", "timing_resolution": "", "included_in_common_safety": "no"},
    ]
    for rid in sorted(ECMO_IDS):
        r = refs[refs["ReferenceGlobalID"].eq(rid)].head(1)
        mcs_rows.append({"database": "SICdb", "component": "ECMO", "source_table": "data_float_h", "variable/reference ID": rid, "exact_label": r["ReferenceValue"].iloc[0] if not r.empty else "", "unit": r["ReferenceUnit"].iloc[0] if not r.empty else "", "modality": "ECMO", "timing_resolution": "hourly signal", "included_in_common_safety": "yes"})
    return pd.DataFrame(renal_rows), pd.DataFrame(mcs_rows)


def flow_summary(clones: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for db, g in clones.groupby("database"):
        gp = panel[panel["database"].eq(db)]
        rows.extend(
            [
                {"database": db, "metric": "trials", "n": int(g["trial_id"].nunique())},
                {"database": db, "metric": "patients", "n": int(pd.Series(g["PatientID"]).nunique())},
                {"database": db, "metric": "clones", "n": int(len(g))},
                {"database": db, "metric": "artificial_censored_clones", "n": int(g["artificial_censor"].sum())},
                {"database": db, "metric": "common_safety_branch_clones", "n": int(g["common_safety_branch"].sum())},
                {"database": db, "metric": "assignment_panel_rows", "n": int(len(gp))},
            ]
        )
    return pd.DataFrame(rows)


def chronology_audit(clones: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    censor_counts = panel.groupby(["database", "clone_id"])["artificial_censor_next"].sum()
    leakage = terminal_truncation_audit(panel)
    conflicts = conflicting_row_flags_audit(panel)
    rows = [
        {"check": "no_duplicate_artificial_censor_per_clone", "pass": int(censor_counts.max() <= 1), "detail": f"max={int(censor_counts.max())}"},
        {"check": "a_boundaries_explicit", "pass": int({"staged_h3_boundary", "staged_h4_boundary", "staged_h5_boundary", "grace_end_boundary"}.issubset(set(panel["row_type"]))), "detail": ""},
        {"check": "common_safety_not_terminal_reason", "pass": int(not clones["terminal_reason"].eq("common_safety_branch").any()), "detail": ""},
        {"check": "clone_conservation", "pass": int(clones.groupby(["database", "trial_id"])["strategy"].nunique().eq(2).all()), "detail": ""},
        {"check": "no_assignment_rows_after_first_stop", "pass": int(leakage.empty or leakage["rows_after_first_stop"].max() == 0), "detail": f"max={0 if leakage.empty else int(leakage['rows_after_first_stop'].max())}"},
        {"check": "no_conflicting_stop_flags_on_same_row", "pass": int(conflicts.empty or conflicts["n_rows"].sum() == 0), "detail": f"n={0 if conflicts.empty else int(conflicts['n_rows'].sum())}"},
    ]
    return pd.DataFrame(rows)


def no_effect_audit() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"check": "effect_estimation_run", "pass": 1, "detail": "S1.3 produced assignment/source-lock artifacts only; no RD/RR/CIF/P value/bootstrap/IPCW was run."},
            {"check": "ipcw_run", "pass": 1, "detail": "IPCW remains locked until S1.4."},
        ]
    )


def contract_text() -> str:
    return """# S1.3 Canonical Assignment + Outcome Contract

This contract governs both MIMIC-IV H0 and SICdb external replication.

## Eligibility Clock

Sequential mini-trials begin at hourly decision times from CSA-AKI stage-1 onset
through AKI+12h. Eligibility requires alive/observable status, no pre-T0
KDIGO stage >=2 by full available SCr history, no RRT/CRRT before T0, active
low/moderate total NE-equivalent support, established support >=3h, MAP
stability, and no active exclusionary ECMO/MCS state.

## Time Zero and Timing Marks

For every mini-trial, T0 is the decision time. h0=T0, h1=T0+1h, ..., h6=T0+6h.
Ordinary risk intervals are half-open: [h_k, h_{k+1}). Events exactly at h_k
belong to the row starting at h_k, not the preceding interval.

## Strategy A

Early staged pressor de-intensification: explicit targets are evaluated at h3,
h4, h5, and h6. Strategy A staged failures are represented on zero-length
boundary rows: staged_h3_boundary, staged_h4_boundary, staged_h5_boundary, and
grace_end_boundary.

## Strategy B

Deferred maintenance: pressor support must remain >=75% of decision dose at
h1-h6. Violations at h1-h5 are placed on the ordinary risk row that starts at
that same hourly mark. Violations at h6 are placed on grace_end_boundary.

## Prohibited Escalation and Ties

Unrescued prohibited escalation is a strategy deviation. If an A staged-target
failure and unrescued prohibited escalation occur at the same timestamp, only
one artificial censor is created on the staged boundary row and
coincident_stage_target_failure_and_unrescued_escalation is flagged.

## Common Safety

If common_safety_time <= artificial_deviation_time, common safety takes
precedence. Common safety stops further strategy-adherence evaluation, is not a
renal outcome, and renal follow-up continues whenever observable.

## Assignment Versus Outcome Layers

The assignment/IPCW panel stops at the first assignment-process stopping event:
artificial censor, common safety branch, or renal/death/discharge event during
the assignment window. Outcome follow-up after common safety is stored in the
clone outcome dataset and must not re-enter the assignment/IPCW risk panel.

## Renal Outcome

The cross-database common renal endpoint is SCr-defined KDIGO stage 2/3 or new
CRRT within T0+7d. MIMIC-specific sensitivity may additionally use any new RRT.
SICdb CRRT signals are not labeled all-RRT.

## Competing Events and Discharge

Death and alive hospital discharge are competing events. SICdb alive hospital
discharge uses max((HospitalDischargeDay+1)*24h - ICUOffset, TimeOfStay).

## MCS Safety

The cross-database common MCS safety component is new ECMO. Broader MIMIC MCS
coverage, including IABP or Impella, is MIMIC-specific sensitivity unless
SICdb high-fidelity sources are established.
"""


def make_manifest(folder: Path) -> pd.DataFrame:
    rows = []
    for path in sorted(folder.rglob("*")):
        if path.is_file() and path.name != "sha256_manifest.txt":
            rows.append({"path": str(path.relative_to(folder)), "sha256": sha256_file(path), "bytes": path.stat().st_size})
    return pd.DataFrame(rows)


def source_lock_ledger() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"component": "assignment_interval", "status": "SEALED_S1_3R1", "detail": "Ordinary rows use [start,end); exact hourly events belong to row_start."},
            {"component": "strategy_b_censor_placement", "status": "REPAIRED_S1_3R1", "detail": "B h1-h5 exact mark violations placed on corresponding risk row; h6 on grace boundary."},
            {"component": "terminal_process_truncation", "status": "REPAIRED_S1_3R1", "detail": "Assignment/IPCW panel stops after first artificial censor, common safety, or assignment-window terminal event."},
            {"component": "clone_outcome_layer", "status": "ADDED_S1_3R1", "detail": "Outcome follow-up after common safety is retained in clone outcome dataset, not assignment panel."},
            {"component": "duplicate_censor", "status": "REPAIRED_S1_3R1", "detail": "Canonical panel enforces <=1 artificial censor per clone and preserves coincident staged/escalation semantics."},
            {"component": "common_safety_tie", "status": "SEALED_S1_3R1", "detail": "common_safety_time <= artificial_deviation_time takes priority."},
            {"component": "renal_common_component", "status": "IMPLEMENTED_S1_3R1", "detail": "Cross-database renal endpoint: SCr stage2/3 or new CRRT."},
            {"component": "mcs_common_component", "status": "IMPLEMENTED_S1_3R1", "detail": "MCS subcomponent is new ECMO; thoracic drainage is separate common safety where source-locked."},
            {"component": "effect_estimation", "status": "NOT_RUN", "detail": "S1.3r1 remains pre-IPCW and effect-blind."},
        ]
    )


def version_passport() -> pd.DataFrame:
    deps = {
        "mimic_h0_zip": str(MIMIC_H0_ZIP),
        "mimic_h0_zip_sha256": sha256_file(MIMIC_H0_ZIP) if MIMIC_H0_ZIP.exists() else "",
        "sicdb_s12_zip": str(ROOT / "outputs" / "csa_aki_deresus_sicdb_phaseS1_2_outcome_assignment_repair_20260927.zip"),
    }
    rows = [
        {"key": "run_utc", "value": datetime.now(timezone.utc).isoformat()},
        {"key": "phase", "value": "S1_3r1_terminal_truncation_repair"},
        {"key": "python", "value": sys.version.split()[0]},
        {"key": "pandas", "value": pd.__version__},
        {"key": "effect_estimation_run", "value": "0"},
    ] + [{"key": k, "value": v} for k, v in deps.items()]
    return pd.DataFrame(rows)


def readme_text(flow: pd.DataFrame, guard: pd.DataFrame) -> str:
    b_sicdb = int(flow[(flow["database"].eq("SICdb")) & (flow["metric"].eq("trials"))]["n"].iloc[0])
    removed = int(guard.loc[guard["database"].eq("SICdb"), "newly_detected_preT0_stage2plus_trials"].iloc[0])
    return f"""# S1.3r1 Terminal Truncation + Common Endpoint Implementation

This package freezes cross-database assignment timing and common outcome/source
semantics for MIMIC-IV H0 and SICdb. It does not run IPCW or treatment effects.

Key repairs:

- B h1-h5 exact hourly violations now censor on the row starting at that hour.
- A h3/h4/h5/h6 staged failures remain explicit boundary rows.
- Assignment rows stop after first artificial censor, common safety, or
  assignment-window terminal event.
- Outcome follow-up after common safety is retained in the clone outcome layer,
  not the assignment/IPCW risk panel.
- Common safety ties use common_safety_time <= artificial_deviation_time.
- One artificial censor per clone is enforced.
- SICdb full pre-T0 SCr stage>=2 guardrail removed {removed} trials.
- Cross-database renal common endpoint is implemented as SCr KDIGO stage2/3 or
  new CRRT.
- Cross-database MCS subcomponent is implemented as new ECMO; thoracic drainage
  remains a separate common safety component where source-locked.

SICdb candidate trials after guardrail audit: {b_sicdb}.

Gate: IPCW remains locked. Next phase is S1.4 reduced-common IPCW preflight.
"""


def zip_package() -> Path:
    package = ROOT / "outputs" / f"{PACKAGE_NAME}.zip"
    if package.exists():
        package.unlink()
    include_files = [
        ROOT / "src" / "s1_3_canonical_assignment_contract.py",
        ROOT / "src" / "run_s1_3_canonical_assignment_contract.sh",
        ROOT / "src" / "s0_feasibility.py",
        ROOT / "src" / "s0_2_harmonized_pressor_gate.py",
        ROOT / "src" / "s1_2_outcome_assignment_repair.py",
        ROOT / "tests" / "test_s1_3_canonical_assignment_contract.py",
    ]
    with zipfile.ZipFile(package, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for path in sorted(OUT.rglob("*")):
            if path.is_file():
                z.write(path, arcname=str(path.relative_to(ROOT)))
        for path in include_files:
            if path.exists():
                z.write(path, arcname=str(path.relative_to(ROOT)))
        for pattern in ("s1_3_canonical_assignment_contract_*.log", "s1_3r1_terminal_truncation_repair_*.log"):
            for path in sorted(LOG_DIR.glob(pattern)):
                z.write(path, arcname=str(path.relative_to(ROOT)))
    REVIEW_DIR.mkdir(parents=True, exist_ok=True)
    shutil.copy2(package, REVIEW_DIR / package.name)
    return package


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log("load MIMIC H0 and SICdb S1.2 clones")
    mimic_clones = canonicalize_clones(standardize_mimic_clones())
    sicdb_clones = canonicalize_clones(standardize_sicdb_clones())
    guard, removed_sicdb = sicdb_pre_t0_guardrail()
    if removed_sicdb:
        sicdb_clones = sicdb_clones[~sicdb_clones["trial_id"].isin(removed_sicdb)].reset_index(drop=True)
    clones = pd.concat([mimic_clones, sicdb_clones], ignore_index=True)

    log("build canonical panels")
    panel = build_canonical_assignment_panel(clones)
    mimic_panel = panel[panel["database"].eq("MIMIC")].copy()
    sicdb_panel = panel[panel["database"].eq("SICdb")].copy()
    old = pd.concat([old_panel("MIMIC"), old_panel("SICdb")], ignore_index=True)

    b_audit = pd.concat(
        [
            b_censor_row_placement_audit(old[old["database"].eq("MIMIC")], mimic_panel, mimic_clones),
            b_censor_row_placement_audit(old[old["database"].eq("SICdb")], sicdb_panel, sicdb_clones),
        ],
        ignore_index=True,
    )
    dup = duplicate_censor_audit(panel)
    risk = b_riskset_before_after(old, panel)
    renal_lock, mcs_lock = source_lock_tables()
    flow = flow_summary(clones, panel)
    chrono = chronology_audit(clones, panel)
    no_effect = no_effect_audit()

    write_csv("S13_01_B_censor_row_placement_audit.csv", b_audit)
    write_csv("S13_02_duplicate_censor_audit.csv", dup)
    write_csv("S13_03_canonical_assignment_panel_mimic.csv", mimic_panel)
    write_csv("S13_04_canonical_assignment_panel_sicdb.csv", sicdb_panel)
    write_csv("S13_05_B_riskset_before_after.csv", risk)
    write_csv("S13_06_preT0_stage2_guardrail.csv", guard)
    write_csv("S13_07_renal_source_lock.csv", renal_lock)
    write_csv("S13_08_mcs_source_lock.csv", mcs_lock)
    write_csv("S13_09_clone_flow_summary.csv", flow)
    write_csv("S13_10_chronology_audit.csv", chrono)
    write_csv("S13_11_no_effect_estimation_audit.csv", no_effect)
    (OUT / "S13_CANONICAL_ASSIGNMENT_OUTCOME_CONTRACT.md").write_text(contract_text(), encoding="utf-8")
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport())
    (OUT / "README.md").write_text(readme_text(flow, guard), encoding="utf-8")
    make_manifest(OUT).to_csv(OUT / "sha256_manifest.txt", index=False)
    write_csv("S13_12_terminal_truncation_audit.csv", terminal_truncation_audit(panel))
    write_csv("S13_13_conflicting_row_flags_audit.csv", conflicting_row_flags_audit(panel))
    write_csv("S13_14_mimic_common_endpoint_implementation.csv", mimic_common_endpoint_implementation(clones))
    write_csv("S13_15_mimic_common_safety_implementation.csv", mimic_common_safety_implementation(clones))
    write_csv("S13_16_clone_outcome_dataset.csv", clone_outcome_dataset(clones))
    make_manifest(OUT).to_csv(OUT / "sha256_manifest.txt", index=False)
    log_path = LOG_DIR / f"s1_3r1_terminal_truncation_repair_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"
    log_path.write_text("S1.3r1 completed without IPCW or treatment-effect estimation.\n", encoding="utf-8")
    package = zip_package()
    log(f"wrote {package}")
    log(f"copied review package to {REVIEW_DIR / package.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

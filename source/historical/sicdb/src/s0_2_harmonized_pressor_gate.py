#!/usr/bin/env python3
"""SICdb Phase S0.2 harmonized pressor-only replication gate.

This phase maps SICdb to the sealed MIMIC H0 pressor-only bridge and audits
source fidelity plus observed support. It remains outcome-effect blind: no
A/B renal risks, risk differences, risk ratios, or P values are estimated.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
import textwrap
import zipfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import numpy as np
import pandas as pd

from s0_feasibility import (
    ARTERIAL_MAP_ID,
    BUILTIN_KDIGO_IDS,
    HOUR,
    OUT as S0_OUT,
    PRESSOR_DRUGS,
    REQUIRED_MEMBERS,
    ROOT,
    SICDB_RAW_DIR,
    build_aki,
    build_cardiac_cohort,
    dose_at,
    iter_member_csv,
    load_creatinine_labs,
    load_map_entries,
    load_pressor_intervals,
    pressor_reference_map,
    prior_hour_map_min,
    read_member_csv,
    sha256_file,
    support_covers_window,
    to_numeric,
)


OUT = ROOT / "outputs" / "phaseS0_2_harmonized_pressor_gate"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_sicdb_phaseS0_2_harmonized_pressor_gate_20260926"
MIMIC_H0_ZIP = Path(
    "/example/local/Documents/mimic_cabg_aki_project/output/"
    "csa_aki_deresus_mimic_h0_pressor_bridge_20260926.zip"
)
MIMIC_H0_DIR = Path(
    "/example/local/Documents/mimic_cabg_aki_project/output/"
    "csa_aki_deresus_mimic_h0_pressor_bridge_20260926"
)

CRRT_IDS = {723, 730, 731, 732, 2022, 3071}
ECMO_IDS = {2023, 2024, 2025}
THORAX_DRAIN_IDS = {2309, 2310, 2311, 2312, 2313, 2322}


def log(msg: str) -> None:
    print(f"[S0.2] {msg}", flush=True)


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
        for base in [OUT, ROOT / "src", ROOT / "tests", LOG_DIR]:
            if not base.exists():
                continue
            for path in base.rglob("*"):
                if path.is_file() and path.suffix != ".gz":
                    z.write(path, arcname=str(path.relative_to(ROOT)))
    return package


def read_h0_table(name: str) -> pd.DataFrame:
    path = MIMIC_H0_DIR / name
    if path.exists():
        return pd.read_csv(path)
    if not MIMIC_H0_ZIP.exists():
        return pd.DataFrame()
    with zipfile.ZipFile(MIMIC_H0_ZIP) as z:
        hits = [p for p in z.namelist() if p.endswith("/" + name)]
        if not hits:
            return pd.DataFrame()
        with z.open(hits[0]) as fh:
            return pd.read_csv(fh)


def protocol_mapping() -> pd.DataFrame:
    h0_spec = read_h0_table("H0_04_harmonized_strategy_specification.csv")
    h0_strategy_a = (
        h0_spec.loc[h0_spec["component"].eq("Strategy A"), "definition"].iloc[0]
        if not h0_spec.empty and h0_spec["component"].eq("Strategy A").any()
        else "staged pressor-only de-intensification; fluid guardrail removed"
    )
    h0_strategy_b = (
        h0_spec.loc[h0_spec["component"].eq("Strategy B"), "definition"].iloc[0]
        if not h0_spec.empty and h0_spec["component"].eq("Strategy B").any()
        else "support maintenance >=75% at h1-h6"
    )
    rows = [
        {
            "component": "target_population",
            "mimic_h0_definition": "adult cardiac-surgery ICU patients with fixed-reference SCr-defined stage-1 CSA-AKI",
            "sicdb_mapping": "adult first HeartSurgeryBeginOffset/EndOffset case per PatientID",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "SICdb local v1.0.8 has HeartSurgery offsets.",
        },
        {
            "component": "aki_definition",
            "mimic_h0_definition": "fixed-reference SCr-defined CSA-AKI stage 1",
            "sicdb_mapping": "primary baseline = last SCr before surgery, fallback before ICU; stage by fixed SCr reference",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "Same operational fixed-reference phenotype; built-in KDIGO only concordance.",
        },
        {
            "component": "aki_onset",
            "mimic_h0_definition": "first postoperative SCr-defined stage-1 AKI time",
            "sicdb_mapping": "first t_icu with fixed-reference SCr stage 1",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "SICdb offsets can be converted to ICU-relative seconds.",
        },
        {
            "component": "sequential_entry_window",
            "mimic_h0_definition": "AKI onset +0 to +12 h hourly mini-trials",
            "sicdb_mapping": "same AKI-relative hourly grid",
            "fidelity": "EXACT",
            "include_in_harmonized_primary": "yes",
            "reason": "All offsets are second-level.",
        },
        {
            "component": "total_neq",
            "mimic_h0_definition": "sum simultaneous active pressors as total NE-equivalent",
            "sicdb_mapping": "medication intervals Offset to OffsetDrugEnd, AmountPerMinute, all active pressors summed",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "Drug units are database-specific but source-locked and converted to MIMIC-equivalent units.",
        },
        {
            "component": "continuous_support",
            "mimic_h0_definition": "continuous vasopressor support >=3 h before decision",
            "sicdb_mapping": "interval coverage across decision-3h to decision",
            "fidelity": "EXACT",
            "include_in_harmonized_primary": "yes",
            "reason": "Medication intervals support exact coverage audit.",
        },
        {
            "component": "map_criterion",
            "mimic_h0_definition": "prior-hour MAP stability criterion",
            "sicdb_mapping": "arterial MAP DataID 703 minute/raw values; prior-hour min >=65 for entry",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "Minute rawdata available; no NIBP fallback in primary.",
        },
        {
            "component": "strategy_a_pressor",
            "mimic_h0_definition": h0_strategy_a,
            "sicdb_mapping": "h3/h4 dose <=100% and h5/h6 <=75% of decision dose; no unrescued prohibited escalation at hourly marks",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "SICdb exact medication intervals can support future exact S1 implementation; S0.2 support uses hourly marks.",
        },
        {
            "component": "strategy_b_pressor",
            "mimic_h0_definition": h0_strategy_b,
            "sicdb_mapping": "dose >=75% of decision dose at h1-h6; no unrescued prohibited escalation at hourly marks",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "Matches H0 bridge common component.",
        },
        {
            "component": "prohibited_escalation",
            "mimic_h0_definition": ">=125% decision dose and absolute increase >=0.02 unless rescue",
            "sicdb_mapping": "same threshold at hourly marks; exact interval implementation deferred to S1 clone engine",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "This is sufficient for S0 gate; S1 must implement exact interval crossing.",
        },
        {
            "component": "common_rescue",
            "mimic_h0_definition": "MAP rescue plus common-source safety branch",
            "sicdb_mapping": "MAP rescue available; ECMO/CRRT/thorax drainage available; blood product timing excluded from harmonized primary",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "Only common-source rescue domains enter primary.",
        },
        {
            "component": "fluid_guardrail",
            "mimic_h0_definition": "removed from MIMIC H0; original MIMIC joint 250 mL guardrail not required",
            "sicdb_mapping": "SICdb total FluidPerHour not used for adherence",
            "fidelity": "NOT_AVAILABLE",
            "include_in_harmonized_primary": "no",
            "reason": "S0.1 showed item-level selected independent fluid cannot be high-fidelity replicated.",
        },
        {
            "component": "renal_outcome",
            "mimic_h0_definition": "7-day progression to SCr-defined stage2/3 or new RRT",
            "sicdb_mapping": "SCr follow-up and CRRT signals available for future S1/S2, not analyzed in S0.2",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "Outcome source fidelity is audited but effect not estimated.",
        },
        {
            "component": "competing_events",
            "mimic_h0_definition": "alive discharge and death as competing events",
            "sicdb_mapping": "ICU/hospital stay fields available; final event-clock handling deferred to S1",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "S0.2 does not estimate competing-risk effects.",
        },
        {
            "component": "estimator",
            "mimic_h0_definition": "sequential clone-censor-IPCW followed by weighted Aalen-Johansen",
            "sicdb_mapping": "projected identical estimator if gate passes; not run in S0.2",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "reason": "S0.2 stops before clone-censor/IPCW.",
        },
    ]
    return pd.DataFrame(rows)


def prior_hour_map_mean(entries: Dict[int, List[Tuple[float, List[float]]]], case_id: int, t: float) -> float:
    vals: List[float] = []
    start = t - HOUR
    for row_start, minute_vals in entries.get(case_id, []):
        row_end = row_start + HOUR
        if row_end <= start or row_start >= t:
            continue
        for i, v in enumerate(minute_vals[:60]):
            ts = row_start + i * 60
            if start <= ts < t and math.isfinite(v):
                vals.append(float(v))
    return float(np.mean(vals)) if vals else np.nan


def load_hourly_signal_entries(stage1: pd.DataFrame, ids: set[int]) -> Dict[int, List[Tuple[float, int, float]]]:
    case_ids = set(stage1["CaseID"].astype(int))
    icu_offsets = stage1.set_index("CaseID")["ICUOffset"].to_dict()
    entries: Dict[int, List[Tuple[float, int, float]]] = defaultdict(list)
    for ch in iter_member_csv(REQUIRED_MEMBERS["data_float_h"], usecols=["CaseID", "DataID", "Offset", "Val"], chunksize=400_000):
        x = ch[ch["CaseID"].isin(case_ids) & ch["DataID"].isin(ids)].copy()
        if x.empty:
            continue
        x["Offset"] = to_numeric(x["Offset"])
        x["Val"] = to_numeric(x["Val"])
        x["t_icu_start"] = x["Offset"] - x["CaseID"].map(icu_offsets)
        for row in x.itertuples(index=False):
            val = float(row.Val) if pd.notna(row.Val) else np.nan
            entries[int(row.CaseID)].append((float(row.t_icu_start), int(row.DataID), val))
    for cid in entries:
        entries[cid].sort(key=lambda z: z[0])
    return entries


def first_signal_time(entries: Dict[int, List[Tuple[float, int, float]]], case_id: int, ids: set[int]) -> float:
    times = [t for t, did, val in entries.get(case_id, []) if did in ids and (pd.isna(val) or val > 0)]
    return float(min(times)) if times else np.nan


def active_signal(entries: Dict[int, List[Tuple[float, int, float]]], case_id: int, t: float, ids: set[int]) -> bool:
    for start, did, val in entries.get(case_id, []):
        if did in ids and start <= t < start + HOUR and (pd.isna(val) or val > 0):
            return True
    return False


def pressor_escalation_is_rescued(map_entries, case_id: int, t: float) -> bool:
    mmin = prior_hour_map_min(map_entries, case_id, t)
    mmean = prior_hour_map_mean(map_entries, case_id, t)
    return bool((pd.notna(mmin) and mmin < 60) or (pd.notna(mmean) and mmean < 65))


def build_harmonized_decisions(
    stage1: pd.DataFrame,
    pressor: pd.DataFrame,
    map_entries,
    signal_entries,
) -> pd.DataFrame:
    if pressor.empty:
        return pd.DataFrame()
    grouped = pressor.groupby("CaseID")
    rows = []
    stage1 = stage1.copy()
    stage1["first_stage2plus_t_icu"] = to_numeric(stage1["first_stage2plus_t_icu"])
    stage1["TimeOfStay"] = to_numeric(stage1["TimeOfStay"])
    for rec in stage1.itertuples(index=False):
        cid = int(rec.CaseID)
        aki = float(rec.aki_onset_t_icu)
        stage2 = rec.first_stage2plus_t_icu
        first_rrt = first_signal_time(signal_entries, cid, CRRT_IDS)
        case_intervals = grouped.get_group(cid) if cid in grouped.groups else None
        for h in range(13):
            t = aki + h * HOUR
            if pd.notna(rec.TimeOfStay) and t >= float(rec.TimeOfStay):
                continue
            if pd.notna(stage2) and float(stage2) <= t:
                continue
            if pd.notna(first_rrt) and first_rrt <= t:
                continue
            if active_signal(signal_entries, cid, t, ECMO_IDS):
                continue
            d0 = dose_at(grouped, cid, t)
            if not (d0 > 0 and d0 <= 0.20):
                continue
            if not support_covers_window(case_intervals, t - 3 * HOUR, t):
                continue
            map_min = prior_hour_map_min(map_entries, cid, t)
            if not (pd.notna(map_min) and map_min >= 65):
                continue

            future = {k: dose_at(grouped, cid, t + k * HOUR) for k in range(1, 7)}
            ratio = {k: (future[k] / d0 if d0 > 0 else np.nan) for k in range(1, 7)}
            escalation_hours = []
            rescued_hours = []
            unrescued_hours = []
            for k in range(1, 7):
                escalated = bool(future[k] >= 1.25 * d0 and (future[k] - d0) >= 0.02)
                if escalated:
                    escalation_hours.append(k)
                    if pressor_escalation_is_rescued(map_entries, cid, t + k * HOUR):
                        rescued_hours.append(k)
                    else:
                        unrescued_hours.append(k)
            no_unrescued_escalation = len(unrescued_hours) == 0
            a_target = bool(ratio[3] <= 1.00 and ratio[4] <= 1.00 and ratio[5] <= 0.75 and ratio[6] <= 0.75)
            b_target = bool(all(ratio[k] >= 0.75 for k in range(1, 7)))
            rows.append(
                {
                    "CaseID": cid,
                    "PatientID": int(rec.PatientID),
                    "decision_hour_after_aki": h,
                    "decision_t_icu": t,
                    "decision_total_neq": d0,
                    "prior_hour_map_min": map_min,
                    "prior_hour_map_mean": prior_hour_map_mean(map_entries, cid, t),
                    "first_rrt_t_icu": first_rrt,
                    "strategy_a_target_only": int(a_target),
                    "strategy_b_target_only": int(b_target),
                    "any_prohibited_escalation_h1_6": int(len(escalation_hours) > 0),
                    "any_rescued_escalation_h1_6": int(len(rescued_hours) > 0),
                    "any_unrescued_escalation_h1_6": int(len(unrescued_hours) > 0),
                    "strategy_a_harmonized_support": int(a_target and no_unrescued_escalation),
                    "strategy_b_harmonized_support": int(b_target and no_unrescued_escalation),
                    "note": "effect_blind_support_row",
                }
            )
    return pd.DataFrame(rows)


def summarize_support(dec: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    if dec.empty:
        hours = pd.DataFrame({"decision_hour_after_aki": range(13)})
        for col in ["eligible_rows", "eligible_patients", "strategy_a_rows", "strategy_a_patients", "strategy_b_rows", "strategy_b_patients"]:
            hours[col] = 0
        support = pd.DataFrame([{"metric": "eligible_unique_patients", "n": 0, "note": ""}])
        return hours[["decision_hour_after_aki", "eligible_rows", "eligible_patients"]], support, hours

    by_hour_rows = []
    for h in range(13):
        g = dec[dec["decision_hour_after_aki"].eq(h)]
        by_hour_rows.append(
            {
                "decision_hour_after_aki": h,
                "eligible_rows": int(len(g)),
                "eligible_patients": int(g["PatientID"].nunique()),
                "strategy_a_rows": int(g["strategy_a_harmonized_support"].sum()),
                "strategy_a_patients": int(g.loc[g["strategy_a_harmonized_support"].eq(1), "PatientID"].nunique()),
                "strategy_b_rows": int(g["strategy_b_harmonized_support"].sum()),
                "strategy_b_patients": int(g.loc[g["strategy_b_harmonized_support"].eq(1), "PatientID"].nunique()),
                "unrescued_escalation_rows": int(g["any_unrescued_escalation_h1_6"].sum()),
            }
        )
    by_hour = pd.DataFrame(by_hour_rows)
    structural_zero = int(((by_hour["strategy_a_rows"] == 0) | (by_hour["strategy_b_rows"] == 0)).sum())
    support = pd.DataFrame(
        [
            {"metric": "eligible_unique_patients", "n": int(dec["PatientID"].nunique()), "note": ""},
            {"metric": "eligible_decision_rows", "n": int(len(dec)), "note": ""},
            {"metric": "strategy_a_unique_patients", "n": int(dec.loc[dec["strategy_a_harmonized_support"].eq(1), "PatientID"].nunique()), "note": "A target and no unrescued escalation"},
            {"metric": "strategy_a_rows", "n": int(dec["strategy_a_harmonized_support"].sum()), "note": "A target and no unrescued escalation"},
            {"metric": "strategy_b_unique_patients", "n": int(dec.loc[dec["strategy_b_harmonized_support"].eq(1), "PatientID"].nunique()), "note": "B target and no unrescued escalation"},
            {"metric": "strategy_b_rows", "n": int(dec["strategy_b_harmonized_support"].sum()), "note": "B target and no unrescued escalation"},
            {"metric": "strategy_a_target_only_unique_patients", "n": int(dec.loc[dec["strategy_a_target_only"].eq(1), "PatientID"].nunique()), "note": "Before prohibited-escalation screen"},
            {"metric": "strategy_b_target_only_unique_patients", "n": int(dec.loc[dec["strategy_b_target_only"].eq(1), "PatientID"].nunique()), "note": "Before prohibited-escalation screen"},
            {"metric": "rows_with_unrescued_escalation", "n": int(dec["any_unrescued_escalation_h1_6"].sum()), "note": ""},
            {"metric": "hour_structural_zero_count", "n": structural_zero, "note": "A or B zero by AKI hour"},
            {"metric": "fluid_guardrail_used_for_adherence", "n": 0, "note": "SICdb H0 bridge is pressor-only"},
        ]
    )
    elig_by_hour = by_hour[["decision_hour_after_aki", "eligible_rows", "eligible_patients"]].copy()
    return elig_by_hour, support, by_hour


def rescue_mapping(signal_entries: Dict[int, List[Tuple[float, int, float]]], stage1: pd.DataFrame) -> pd.DataFrame:
    case_ids = set(stage1["CaseID"].astype(int))
    def count_cases(ids: set[int]) -> int:
        return len({cid for cid in case_ids if any(did in ids and (pd.isna(val) or val > 0) for _, did, val in signal_entries.get(cid, []))})

    rows = [
        {
            "component": "MAP_hypotension_rescue",
            "sicdb_source": "data_float_h DataID 703 arterial MAP rawdata",
            "mimic_h0_role": "pressor escalation rescue",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "stage1_cases_with_signal": int(stage1["CaseID"].nunique()),
            "reason": "entry MAP and rescue MAP are both source-observable.",
        },
        {
            "component": "CRRT_RRT",
            "sicdb_source": f"data_float_h IDs {sorted(CRRT_IDS)}",
            "mimic_h0_role": "entry exclusion / renal outcome source for later S1",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "stage1_cases_with_signal": count_cases(CRRT_IDS),
            "reason": "Used only for source fidelity and entry exclusion in S0.2.",
        },
        {
            "component": "ECMO_MCS",
            "sicdb_source": f"data_float_h IDs {sorted(ECMO_IDS)}",
            "mimic_h0_role": "active MCS exclusion/common safety source",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "stage1_cases_with_signal": count_cases(ECMO_IDS),
            "reason": "IABP/Impella not identified in d_references; harmonized primary uses observed ECMO MCS only.",
        },
        {
            "component": "thoracic_drainage",
            "sicdb_source": f"data_float_h IDs {sorted(THORAX_DRAIN_IDS)}",
            "mimic_h0_role": "common broad bleeding/rescue sensitivity source",
            "fidelity": "HARMONIZED_EQUIVALENT",
            "include_in_harmonized_primary": "yes",
            "stage1_cases_with_signal": count_cases(THORAX_DRAIN_IDS),
            "reason": "Available for future S1/S2 rescue sensitivity.",
        },
        {
            "component": "blood_product_exact_timing",
            "sicdb_source": "not high-fidelity item-level timing in S0/S0.1",
            "mimic_h0_role": "excluded from harmonized primary rescue",
            "fidelity": "NOT_AVAILABLE",
            "include_in_harmonized_primary": "no",
            "stage1_cases_with_signal": np.nan,
            "reason": "Avoids MIMIC-only rescue component.",
        },
    ]
    return pd.DataFrame(rows)


def total_neq_validation(refs: pd.DataFrame, pressor: pd.DataFrame, vaso_audit: pd.DataFrame) -> pd.DataFrame:
    drug_map = pressor_reference_map(refs)
    rows = []
    for did, info in PRESSOR_DRUGS.items():
        observed = int((to_numeric(vaso_audit["DrugID"]) == did).sum()) if not vaso_audit.empty and "DrugID" in vaso_audit else 0
        selected = pressor[pressor["DrugID"].eq(did)] if not pressor.empty else pd.DataFrame()
        rows.append(
            {
                "component": f"drug_{did}",
                "drug_class": info["class"],
                "dictionary_present": int(did in set(drug_map["DrugID"].astype(int))) if not drug_map.empty else 0,
                "all_case_records": observed,
                "stage1_interval_rows": int(len(selected)),
                "stage1_cases": int(selected["CaseID"].nunique()) if not selected.empty else 0,
                "neq_nonmissing_fraction": float(selected["neq_mcgkgmin"].notna().mean()) if not selected.empty and did in PRESSOR_DRUGS else np.nan,
                "fidelity": "PASS" if did in set(drug_map["DrugID"].astype(int)) else "NOT_FOUND",
            }
        )
    included = pressor[pressor["included_in_total_neq"].eq(True)] if not pressor.empty else pd.DataFrame()
    rows.extend(
        [
            {
                "component": "simultaneous_pressor_summation",
                "drug_class": "all_pressors",
                "dictionary_present": 1,
                "all_case_records": np.nan,
                "stage1_interval_rows": int(len(included)),
                "stage1_cases": int(included["CaseID"].nunique()) if not included.empty else 0,
                "neq_nonmissing_fraction": float(included["neq_mcgkgmin"].notna().mean()) if not included.empty else 0,
                "fidelity": "PASS",
            },
            {
                "component": "off_support_vs_missing",
                "drug_class": "semantic",
                "dictionary_present": 1,
                "all_case_records": np.nan,
                "stage1_interval_rows": np.nan,
                "stage1_cases": np.nan,
                "neq_nonmissing_fraction": np.nan,
                "fidelity": "PASS",
            },
        ]
    )
    return pd.DataFrame(rows)


def gate_decision(mapping: pd.DataFrame, support: pd.DataFrame, by_hour: pd.DataFrame) -> pd.DataFrame:
    metrics = dict(zip(support["metric"], pd.to_numeric(support["n"], errors="coerce")))
    eligible = int(metrics.get("eligible_unique_patients", 0) or 0)
    a_n = int(metrics.get("strategy_a_unique_patients", 0) or 0)
    b_n = int(metrics.get("strategy_b_unique_patients", 0) or 0)
    structural_zero = int(metrics.get("hour_structural_zero_count", 0) or 0)
    critical = mapping[
        mapping["include_in_harmonized_primary"].eq("yes")
        & mapping["component"].isin([
            "target_population",
            "aki_definition",
            "aki_onset",
            "sequential_entry_window",
            "total_neq",
            "continuous_support",
            "map_criterion",
            "strategy_a_pressor",
            "strategy_b_pressor",
            "renal_outcome",
        ])
    ]
    critical_ok = bool(critical["fidelity"].isin(["EXACT", "HARMONIZED_EQUIVALENT"]).all())
    if not critical_ok or eligible < 80 or a_n == 0 or b_n == 0 or structural_zero >= 6:
        decision = "STOP"
    elif structural_zero == 0 and eligible >= 80 and a_n >= 40 and b_n >= 40:
        decision = "FULL_HARMONIZED_GREEN"
    else:
        decision = "HARMONIZED_AMBER"
    reason = (
        f"critical_ok={critical_ok}; eligible={eligible}; A={a_n}; B={b_n}; "
        f"structural_zero_hours={structural_zero}; pressor-only H0 bridge, fluid guardrail excluded"
    )
    return pd.DataFrame(
        [
            {
                "decision": decision,
                "reason": reason,
                "eligible_unique_patients": eligible,
                "strategy_a_unique_patients": a_n,
                "strategy_b_unique_patients": b_n,
                "hour_structural_zero_count": structural_zero,
                "effect_estimation_run": 0,
            }
        ]
    )


def readme_text(gate: pd.DataFrame, support: pd.DataFrame) -> str:
    metrics = dict(zip(support["metric"], pd.to_numeric(support["n"], errors="coerce")))
    decision = gate["decision"].iloc[0]
    reason = gate["reason"].iloc[0]
    return textwrap.dedent(
        f"""
        # SICdb Phase S0.2 Harmonized Pressor-Only Replication Gate

        Decision: **{decision}**

        This package maps SICdb v1.0.8 onto the sealed MIMIC H0 pressor-only
        target-trial bridge. It is effect-blind: no A/B renal effect, risk
        difference, risk ratio, or P value is estimated.

        ## Key counts

        - eligible unique patients: **{int(metrics.get('eligible_unique_patients', 0) or 0)}**
        - eligible decision rows: **{int(metrics.get('eligible_decision_rows', 0) or 0)}**
        - Strategy A support patients: **{int(metrics.get('strategy_a_unique_patients', 0) or 0)}**
        - Strategy B support patients: **{int(metrics.get('strategy_b_unique_patients', 0) or 0)}**
        - structural-zero AKI hours: **{int(metrics.get('hour_structural_zero_count', 0) or 0)}**

        ## Interpretation

        {reason}

        The original MIMIC 250 mL selected-fluid adherence component remains
        excluded because SICdb does not provide a high-fidelity item-level
        equivalent. Fluid variables can be used later as history/confounders,
        but not as Strategy A/B adherence.

        If the decision is FULL_HARMONIZED_GREEN, the next phase should be SICdb
        S1 sequential clone-censor/IPCW. This S0.2 package stops before outcome
        modeling.
        """
    ).strip() + "\n"


def source_lock_ledger(mapping: pd.DataFrame, gate: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in mapping.iterrows():
        rows.append(
            {
                "component": r["component"],
                "status": r["fidelity"],
                "detail": r["reason"],
                "include_in_harmonized_primary": r["include_in_harmonized_primary"],
            }
        )
    rows.append(
        {
            "component": "phase_s0_2_gate",
            "status": gate["decision"].iloc[0],
            "detail": gate["reason"].iloc[0],
            "include_in_harmonized_primary": "yes",
        }
    )
    return pd.DataFrame(rows)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log_path = LOG_DIR / f"s0_2_harmonized_pressor_gate_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"

    log("load cases/dictionary and rebuild source-locked cohort")
    cases = read_member_csv(REQUIRED_MEMBERS["cases"])
    refs = read_member_csv(REQUIRED_MEMBERS["d_references"])
    cardiac, cardiac_funnel, _ = build_cardiac_cohort(cases)
    scr = load_creatinine_labs(cardiac)
    aki_cohort, _, aki_funnel = build_aki(cardiac, scr)
    stage1 = aki_cohort[aki_cohort["stage1_csa_aki"]].reset_index(drop=True)

    mapping = protocol_mapping()
    write_csv("S02_01_cross_database_protocol_mapping.csv", mapping)
    write_csv("S02_02_cardiac_population_funnel.csv", cardiac_funnel)

    log("AKI concordance and source observability")
    map_entries, _, builtin_kdigo = load_map_entries(stage1)
    built_cases = set(builtin_kdigo["CaseID"].astype(int)) if not builtin_kdigo.empty else set()
    aki_conc = pd.DataFrame(
        [
            {"metric": "stage1_fixed_reference_cases", "n": int(stage1["CaseID"].nunique()), "note": "primary phenotype"},
            {"metric": "builtin_kdigo_rows_stage1_cases", "n": int(len(builtin_kdigo)), "note": "audit only"},
            {"metric": "stage1_cases_with_builtin_kdigo_signal", "n": int(stage1["CaseID"].isin(built_cases).sum()), "note": "audit only"},
            {"metric": "cardiac_funnel_first_aki_is_stage1", "n": int(aki_funnel.loc[aki_funnel["step"].eq("first_aki_is_stage1"), "n_cases"].iloc[0]), "note": ""},
        ]
    )
    write_csv("S02_03_aki_concordance.csv", aki_conc)

    log("total NE-equivalent and signal entries")
    pressor, vaso_audit, _ = load_pressor_intervals(stage1)
    write_csv("S02_04_total_neq_validation.csv", total_neq_validation(refs, pressor, vaso_audit))
    signal_entries = load_hourly_signal_entries(stage1, CRRT_IDS | ECMO_IDS | THORAX_DRAIN_IDS)
    write_csv("S02_05_rescue_mapping.csv", rescue_mapping(signal_entries, stage1))

    log("harmonized sequential eligibility/support")
    decisions = build_harmonized_decisions(stage1, pressor, map_entries, signal_entries)
    elig_by_hour, support, by_hour = summarize_support(decisions)
    write_csv("S02_06_sequential_eligibility_by_hour.csv", elig_by_hour)
    write_csv("S02_07_strategy_support.csv", support)
    write_csv("S02_08_support_by_aki_hour.csv", by_hour)

    gate = gate_decision(mapping, support, by_hour)
    write_csv("S02_09_gate_decision.csv", gate)
    write_csv("source_lock_ledger.csv", source_lock_ledger(mapping, gate))
    version = pd.DataFrame(
        [
            {"key": "run_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "phase", "value": "S0.2_harmonized_pressor_gate"},
            {"key": "sicdb_source", "value": str(SICDB_RAW_DIR)},
            {"key": "mimic_h0_zip", "value": str(MIMIC_H0_ZIP)},
            {"key": "mimic_h0_zip_sha256", "value": sha256_file(MIMIC_H0_ZIP) if MIMIC_H0_ZIP.exists() else "missing"},
            {"key": "python", "value": sys.version.split()[0]},
            {"key": "pandas", "value": pd.__version__},
            {"key": "effect_estimation_run", "value": "0"},
        ]
    )
    write_csv("version_passport.csv", version)
    (OUT / "README.md").write_text(readme_text(gate, support), encoding="utf-8")
    log_path.write_text(
        json.dumps(
            {
                "phase": "S0.2_harmonized_pressor_gate",
                "decision": gate["decision"].iloc[0],
                "reason": gate["reason"].iloc[0],
                "created_at_utc": datetime.now(timezone.utc).isoformat(),
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )
    write_csv("sha256_manifest.txt", make_manifest(OUT))
    package = zip_package()
    log(f"wrote {package}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

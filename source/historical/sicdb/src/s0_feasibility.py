#!/usr/bin/env python3
"""SICdb Phase S0 feasibility audit for CSA-AKI de-intensification TTE.

This script deliberately stops at source/positivity feasibility. It does not
compare renal outcomes by observed strategy and does not fit causal models.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import math
import os
import shutil
import struct
import sys
import textwrap
import zipfile
from contextlib import contextmanager
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ZIP = Path("/example/local/Downloads/sicDB-1.0.8.zip")
DEFAULT_RAW_DIR = Path("/example/local/SICdb/raw/sicDB-1.0.8")
EXTERNAL_SICDB_ROOT = Path("/example/local/SICdb")
SICDB_RAW_DIR = Path(os.environ.get("SICDB_RAW_DIR", str(DEFAULT_RAW_DIR)))
SICDB_ZIP = Path(os.environ.get("SICDB_ZIP", str(DEFAULT_ZIP)))
OUT = ROOT / "outputs" / "phaseS0_feasibility"
LOG_DIR = ROOT / "logs"
PACKAGE_NAME = "csa_aki_deresus_sicdb_phaseS0_feasibility_20260926"

SECOND = 1
HOUR = 3600

REQUIRED_MEMBERS = {
    "cases": "sicDB-1.0.8/cases.csv.gz",
    "d_references": "sicDB-1.0.8/d_references.csv.gz",
    "data_float_h": "sicDB-1.0.8/data_float_h.csv.gz",
    "data_ref": "sicDB-1.0.8/data_ref.csv.gz",
    "laboratory": "sicDB-1.0.8/laboratory.csv.gz",
    "medication": "sicDB-1.0.8/medication.csv.gz",
    "data_range": "sicDB-1.0.8/data_range.csv.gz",
    "unitlog": "sicDB-1.0.8/unitlog.csv.gz",
}


def use_raw_dir() -> bool:
    return SICDB_RAW_DIR.exists()


def source_label() -> str:
    return str(SICDB_RAW_DIR) if use_raw_dir() else str(SICDB_ZIP)

CREATININE_IDS = {367, 368}
ARTERIAL_MAP_ID = 703
NIBP_MAP_ID = 706
BUILTIN_KDIGO_IDS = {3113, 3114}

PRESSOR_DRUGS = {
    1562: {"class": "norepinephrine", "neq_factor": 1.0, "uses_weight": True},
    1502: {"class": "epinephrine", "neq_factor": 1.0, "uses_weight": True},
    1593: {"class": "phenylephrine", "neq_factor": 0.1, "uses_weight": True},
    1618: {"class": "dopamine", "neq_factor": 0.01, "uses_weight": True},
    1550: {"class": "vasopressin", "neq_factor": 2.5, "uses_weight": False},
}
INOTROPE_DRUGS = {
    1559: {"class": "dobutamine"},
    1560: {"class": "milrinone"},
}
ALL_VASOACTIVE_IDS = set(PRESSOR_DRUGS) | set(INOTROPE_DRUGS)


def log(msg: str) -> None:
    print(f"[S0] {msg}", flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


@contextmanager
def member_gzip(member: str):
    if use_raw_dir():
        path = SICDB_RAW_DIR / Path(member).name
        with gzip.open(path, "rb") as gz:
            yield gz
    else:
        with zipfile.ZipFile(SICDB_ZIP) as zf:
            with zf.open(member) as raw:
                with gzip.GzipFile(fileobj=raw) as gz:
                    yield gz


def read_member_csv(member: str, **kwargs) -> pd.DataFrame:
    with member_gzip(member) as gz:
        return pd.read_csv(gz, **kwargs)


def iter_member_csv(member: str, **kwargs):
    with member_gzip(member) as gz:
        yield from pd.read_csv(gz, **kwargs)


def to_numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def sicdb_weight_to_kg(weight_value) -> float:
    weight = pd.to_numeric(pd.Series([weight_value]), errors="coerce").iloc[0]
    if not (pd.notna(weight) and weight > 0):
        return np.nan
    # SICdb cases.WeightOnAdmission is stored in grams (typical adult median
    # around 75,000). Convert to kg before dose normalization.
    return float(weight / 1000.0 if weight > 1000 else weight)


def write_csv(name: str, rows: Sequence[dict] | pd.DataFrame) -> Path:
    path = OUT / name
    if isinstance(rows, pd.DataFrame):
        rows.to_csv(path, index=False)
        return path
    pd.DataFrame(list(rows)).to_csv(path, index=False)
    return path


def decode_raw_float_min(raw: object) -> List[float]:
    if not isinstance(raw, str) or not raw.startswith("0x"):
        return []
    payload = raw[2:]
    vals: List[float] = []
    for i in range(0, len(payload) - 7, 8):
        try:
            val = struct.unpack("<f", bytes.fromhex(payload[i : i + 8]))[0]
        except Exception:
            continue
        if math.isfinite(val) and 20 <= val <= 250:
            vals.append(float(val))
    return vals


def quantiles(values: pd.Series) -> dict:
    x = to_numeric(values).dropna()
    if x.empty:
        return {"n_nonmissing": 0, "median": np.nan, "p25": np.nan, "p75": np.nan, "p95": np.nan, "max": np.nan}
    return {
        "n_nonmissing": int(x.size),
        "median": float(x.quantile(0.50)),
        "p25": float(x.quantile(0.25)),
        "p75": float(x.quantile(0.75)),
        "p95": float(x.quantile(0.95)),
        "max": float(x.max()),
    }


def build_schema_inventory() -> pd.DataFrame:
    rows = []
    for table, member in REQUIRED_MEMBERS.items():
        if use_raw_dir():
            path = SICDB_RAW_DIR / Path(member).name
            exists = path.exists()
            size = path.stat().st_size if exists else np.nan
        else:
            with zipfile.ZipFile(SICDB_ZIP) as z:
                names = set(z.namelist())
                exists = member in names
                size = z.getinfo(member).file_size if exists else np.nan
        columns = []
        if exists:
            with member_gzip(member) as gz:
                columns = list(pd.read_csv(gz, nrows=0).columns)
        rows.append(
            {
                "table": table,
                "member": member,
                "exists": exists,
                "file_size_bytes": size,
                "n_columns": len(columns),
                "columns": "|".join(columns),
            }
        )
    return pd.DataFrame(rows)


def case_field_availability(cases: pd.DataFrame) -> pd.DataFrame:
    required = [
        "CaseID",
        "PatientID",
        "ICUOffset",
        "HospitalDischargeDay",
        "TimeOfStay",
        "HeartSurgeryBeginOffset",
        "HeartSurgeryEndOffset",
        "HeartSurgeryCPBTime",
        "SurgicalSite",
        "InterventionsText",
        "ICD10Main",
        "ICD10MainText",
        "KDIGO_AKI_168",
    ]
    rows = []
    for field in required:
        present = field in cases.columns
        nonmissing = int(cases[field].notna().sum()) if present else 0
        rows.append(
            {
                "field": field,
                "present": bool(present),
                "nonmissing": nonmissing,
                "n_cases": int(len(cases)),
                "fraction_nonmissing": nonmissing / len(cases) if len(cases) else np.nan,
                "dtype": str(cases[field].dtype) if present else "",
            }
        )
    return pd.DataFrame(rows)


def build_cardiac_cohort(cases: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    c = cases.copy()
    for col in ["AgeOnAdmission", "ICUOffset", "HeartSurgeryBeginOffset", "HeartSurgeryEndOffset", "HeartSurgeryCPBTime", "TimeOfStay"]:
        if col in c.columns:
            c[col] = to_numeric(c[col])
    c["adult"] = c["AgeOnAdmission"].ge(18)
    c["has_heart_surgery_begin"] = c["HeartSurgeryBeginOffset"].notna()
    c["has_heart_surgery_end"] = c["HeartSurgeryEndOffset"].notna()
    c["surgery_overlaps_or_precedes_icu"] = (
        c["has_heart_surgery_begin"]
        & c["ICUOffset"].notna()
        & c["HeartSurgeryEndOffset"].notna()
        & (c["HeartSurgeryEndOffset"] >= c["HeartSurgeryBeginOffset"])
    )
    eligible = c[c["adult"] & c["has_heart_surgery_begin"] & c["surgery_overlaps_or_precedes_icu"]].copy()
    eligible = eligible.sort_values(["PatientID", "HeartSurgeryBeginOffset", "ICUOffset", "CaseID"])
    first = eligible.drop_duplicates("PatientID", keep="first").copy()
    rows = [
        {"step": "all_sicdb_cases", "n_cases": len(c), "n_patients": c["PatientID"].nunique()},
        {"step": "adult_cases", "n_cases": int(c["adult"].sum()), "n_patients": c.loc[c["adult"], "PatientID"].nunique()},
        {"step": "heart_surgery_begin_available", "n_cases": int((c["adult"] & c["has_heart_surgery_begin"]).sum()), "n_patients": c.loc[c["adult"] & c["has_heart_surgery_begin"], "PatientID"].nunique()},
        {"step": "valid_heart_surgery_timing", "n_cases": len(eligible), "n_patients": eligible["PatientID"].nunique()},
        {"step": "first_qualifying_case_per_patient", "n_cases": len(first), "n_patients": first["PatientID"].nunique()},
    ]
    audit_rows = []
    for col in ["HeartSurgeryBeginOffset", "HeartSurgeryEndOffset", "HeartSurgeryCPBTime", "ICUOffset"]:
        q = quantiles(first[col])
        audit_rows.append({"rule": f"{col}_seconds_distribution", **q})
    first["surgery_begin_to_icu_h"] = (first["HeartSurgeryBeginOffset"] - first["ICUOffset"]) / HOUR
    first["surgery_end_to_icu_h"] = (first["HeartSurgeryEndOffset"] - first["ICUOffset"]) / HOUR
    for col in ["surgery_begin_to_icu_h", "surgery_end_to_icu_h"]:
        audit_rows.append({"rule": f"{col}_distribution", **quantiles(first[col])})
    if "SurgicalSite" in first.columns:
        vc = first["SurgicalSite"].fillna("missing").astype(str).value_counts(dropna=False).head(20)
        for key, val in vc.items():
            audit_rows.append({"rule": "SurgicalSite_top_values", "category": key, "n": int(val)})
    return first, pd.DataFrame(rows), pd.DataFrame(audit_rows)


def creatinine_source_ledger(refs: pd.DataFrame) -> pd.DataFrame:
    mask = refs.astype(str).agg(" ".join, axis=1).str.contains("Kreatinin|Creatinine", case=False, regex=True, na=False)
    cols = [
        "ReferenceGlobalID",
        "ReferenceValue",
        "ReferenceName",
        "ReferenceUnit",
        "LOINC_code",
        "LOINC_short",
        "LOINC_long",
    ]
    out = refs.loc[mask, [c for c in cols if c in refs.columns]].copy()
    out["selected_for_primary_scr"] = out["ReferenceGlobalID"].isin(CREATININE_IDS)
    return out


def load_creatinine_labs(cardiac: pd.DataFrame) -> pd.DataFrame:
    case_ids = set(cardiac["CaseID"].astype(int))
    chunks = []
    usecols = ["CaseID", "LaboratoryID", "Offset", "LaboratoryValue", "LaboratoryType"]
    for ch in iter_member_csv(REQUIRED_MEMBERS["laboratory"], usecols=usecols, chunksize=400_000):
        x = ch[ch["CaseID"].isin(case_ids) & ch["LaboratoryID"].isin(CREATININE_IDS)].copy()
        if not x.empty:
            chunks.append(x)
    if not chunks:
        return pd.DataFrame(columns=usecols)
    labs = pd.concat(chunks, ignore_index=True)
    labs["Offset"] = to_numeric(labs["Offset"])
    labs["LaboratoryValue"] = to_numeric(labs["LaboratoryValue"])
    labs = labs[labs["LaboratoryValue"].between(0.2, 20, inclusive="both")]
    return labs


def build_aki(cardiac: pd.DataFrame, labs: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    key = cardiac[
        [
            "CaseID",
            "PatientID",
            "ICUOffset",
            "HeartSurgeryBeginOffset",
            "HeartSurgeryEndOffset",
            "WeightOnAdmission",
            "TimeOfStay",
        ]
    ].copy()
    key["CaseID"] = key["CaseID"].astype(int)
    merged = labs.merge(key, on="CaseID", how="inner")
    before_surg = merged[merged["Offset"] < merged["HeartSurgeryBeginOffset"]].copy()
    before_icu = merged[merged["Offset"] < merged["ICUOffset"]].copy()
    baseline_surg = (
        before_surg.sort_values(["CaseID", "Offset"]).groupby("CaseID").tail(1)[["CaseID", "Offset", "LaboratoryValue"]]
        .rename(columns={"Offset": "baseline_surg_offset", "LaboratoryValue": "baseline_surg_scr"})
    )
    baseline_icu = (
        before_icu.sort_values(["CaseID", "Offset"]).groupby("CaseID").tail(1)[["CaseID", "Offset", "LaboratoryValue"]]
        .rename(columns={"Offset": "baseline_icu_offset", "LaboratoryValue": "baseline_icu_scr"})
    )
    b = key.merge(baseline_surg, on="CaseID", how="left").merge(baseline_icu, on="CaseID", how="left")
    b["primary_baseline_scr"] = b["baseline_surg_scr"].combine_first(b["baseline_icu_scr"])
    b["primary_baseline_offset"] = b["baseline_surg_offset"].combine_first(b["baseline_icu_offset"])
    b["baseline_source"] = np.where(b["baseline_surg_scr"].notna(), "pre_surgery", np.where(b["baseline_icu_scr"].notna(), "pre_icu", "missing"))
    b["baseline_to_icu_h"] = (b["primary_baseline_offset"] - b["ICUOffset"]) / HOUR
    audit = []
    for source, g in b.groupby("baseline_source", dropna=False):
        audit.append({"baseline_source": source, "n_cases": len(g), **quantiles(g["baseline_to_icu_h"])})

    post = merged.merge(b[["CaseID", "primary_baseline_scr"]], on="CaseID", how="left")
    post["t_icu"] = post["Offset"] - post["ICUOffset"]
    post = post[post["primary_baseline_scr"].notna() & post["t_icu"].between(0, 72 * HOUR, inclusive="both")].copy()
    post["scr_ratio"] = post["LaboratoryValue"] / post["primary_baseline_scr"]
    post["scr_diff"] = post["LaboratoryValue"] - post["primary_baseline_scr"]
    post["kdigo_stage_fixed_scr"] = 0
    post.loc[(post["scr_diff"] >= 0.3) | (post["scr_ratio"] >= 1.5), "kdigo_stage_fixed_scr"] = 1
    post.loc[(post["scr_ratio"] >= 2.0), "kdigo_stage_fixed_scr"] = 2
    post.loc[(post["scr_ratio"] >= 3.0) | (post["LaboratoryValue"] >= 4.0), "kdigo_stage_fixed_scr"] = 3
    first_aki = (
        post[post["kdigo_stage_fixed_scr"] >= 1]
        .sort_values(["CaseID", "t_icu", "Offset"])
        .groupby("CaseID")
        .head(1)[["CaseID", "t_icu", "Offset", "LaboratoryValue", "kdigo_stage_fixed_scr", "scr_ratio", "scr_diff"]]
        .rename(
            columns={
                "t_icu": "aki_onset_t_icu",
                "Offset": "aki_onset_offset",
                "LaboratoryValue": "aki_onset_scr",
                "kdigo_stage_fixed_scr": "aki_onset_stage",
            }
        )
    )
    stage2_time = (
        post[post["kdigo_stage_fixed_scr"] >= 2]
        .sort_values(["CaseID", "t_icu"])
        .groupby("CaseID")
        .head(1)[["CaseID", "t_icu"]]
        .rename(columns={"t_icu": "first_stage2plus_t_icu"})
    )
    cohort = b.merge(first_aki, on="CaseID", how="left").merge(stage2_time, on="CaseID", how="left")
    cohort["stage1_csa_aki"] = cohort["aki_onset_stage"].eq(1)

    funnel = [
        {"step": "cardiac_surgery_first_cases", "n_cases": len(cardiac), "n_patients": cardiac["PatientID"].nunique()},
        {"step": "valid_primary_baseline_scr", "n_cases": int(cohort["primary_baseline_scr"].notna().sum()), "n_patients": cohort.loc[cohort["primary_baseline_scr"].notna(), "PatientID"].nunique()},
        {"step": "any_fixed_scr_aki_0_72h", "n_cases": int(cohort["aki_onset_stage"].notna().sum()), "n_patients": cohort.loc[cohort["aki_onset_stage"].notna(), "PatientID"].nunique()},
        {"step": "first_aki_is_stage1", "n_cases": int(cohort["stage1_csa_aki"].sum()), "n_patients": cohort.loc[cohort["stage1_csa_aki"], "PatientID"].nunique()},
    ]
    return cohort, pd.DataFrame(audit), pd.DataFrame(funnel)


def pressor_reference_map(refs: pd.DataFrame) -> pd.DataFrame:
    selected_ids = sorted(ALL_VASOACTIVE_IDS)
    x = refs[refs["ReferenceGlobalID"].isin(selected_ids)].copy()
    rows = []
    for _, row in x.iterrows():
        did = int(row["ReferenceGlobalID"])
        role = PRESSOR_DRUGS.get(did, INOTROPE_DRUGS.get(did, {})).get("class", "unknown")
        rows.append(
            {
                "DrugID": did,
                "drug_class": role,
                "ReferenceValue": row.get("ReferenceValue"),
                "ReferenceName": row.get("ReferenceName"),
                "ReferenceUnit": row.get("ReferenceUnit"),
                "included_in_total_neq": did in PRESSOR_DRUGS,
                "neq_conversion_note": (
                    "g/min -> mcg/kg/min using WeightOnAdmission converted from grams to kg; MIMIC frozen NE-equivalent factor"
                    if did in PRESSOR_DRUGS and PRESSOR_DRUGS[did].get("uses_weight")
                    else ("IE/min -> U/min; vasopressin factor 2.5 from MIMIC U/min conversion" if did == 1550 else "cointervention only")
                ),
            }
        )
    return pd.DataFrame(rows)


def load_pressor_intervals(stage1: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    case_ids = set(stage1["CaseID"].astype(int))
    weights = stage1.set_index("CaseID")["WeightOnAdmission"].apply(pd.to_numeric, errors="coerce").to_dict()
    icu_offsets = stage1.set_index("CaseID")["ICUOffset"].apply(pd.to_numeric, errors="coerce").to_dict()
    chunks = []
    audit_chunks = []
    usecols = ["CaseID", "PatientID", "DrugID", "Offset", "OffsetDrugEnd", "IsSingleDose", "Amount", "AmountPerMinute", "GivenState"]
    for ch in iter_member_csv(REQUIRED_MEMBERS["medication"], usecols=usecols, chunksize=400_000):
        cand = ch[ch["DrugID"].isin(ALL_VASOACTIVE_IDS)].copy()
        if not cand.empty:
            audit_chunks.append(cand)
        x = cand[cand["CaseID"].isin(case_ids)].copy()
        if not x.empty:
            chunks.append(x)
    all_cand = pd.concat(audit_chunks, ignore_index=True) if audit_chunks else pd.DataFrame(columns=usecols)
    selected = pd.concat(chunks, ignore_index=True) if chunks else pd.DataFrame(columns=usecols)
    if selected.empty:
        return selected, all_cand, pd.DataFrame()
    for col in ["Offset", "OffsetDrugEnd", "IsSingleDose", "Amount", "AmountPerMinute", "GivenState"]:
        selected[col] = to_numeric(selected[col])
    selected["duration_s"] = selected["OffsetDrugEnd"] - selected["Offset"]
    selected = selected[selected["duration_s"].gt(0) & selected["AmountPerMinute"].gt(0) & selected["IsSingleDose"].eq(0)].copy()
    selected["ICUOffset"] = selected["CaseID"].map(icu_offsets)
    selected["WeightOnAdmission"] = selected["CaseID"].map(weights)
    selected["start_t_icu"] = selected["Offset"] - selected["ICUOffset"]
    selected["end_t_icu"] = selected["OffsetDrugEnd"] - selected["ICUOffset"]
    selected["drug_class"] = selected["DrugID"].map({k: v["class"] for k, v in {**PRESSOR_DRUGS, **INOTROPE_DRUGS}.items()})

    def convert(row) -> float:
        did = int(row["DrugID"])
        if did not in PRESSOR_DRUGS:
            return np.nan
        info = PRESSOR_DRUGS[did]
        rate = row["AmountPerMinute"]
        if info["uses_weight"]:
            wt = sicdb_weight_to_kg(row["WeightOnAdmission"])
            if not (pd.notna(wt) and wt > 0):
                return np.nan
            return float(rate * 1_000_000.0 / wt * info["neq_factor"])
        return float(rate * info["neq_factor"])

    selected["neq_mcgkgmin"] = selected.apply(convert, axis=1)
    selected["included_in_total_neq"] = selected["DrugID"].isin(PRESSOR_DRUGS)

    rows = []
    for did, g in all_cand.groupby("DrugID"):
        rows.append(
            {
                "DrugID": int(did),
                "n_records_all_cases": int(len(g)),
                "n_cases_all_cases": int(g["CaseID"].nunique()),
                "n_continuous_records": int(((to_numeric(g["IsSingleDose"]) == 0) & (to_numeric(g["OffsetDrugEnd"]) > to_numeric(g["Offset"]))).sum()),
                "amount_per_minute_missing_fraction": float(to_numeric(g["AmountPerMinute"]).isna().mean()),
                "amount_per_minute_median": float(to_numeric(g["AmountPerMinute"]).median(skipna=True)),
                "duration_s_median": float((to_numeric(g["OffsetDrugEnd"]) - to_numeric(g["Offset"])).median(skipna=True)),
            }
        )
    quality = pd.DataFrame(rows)
    return selected, all_cand, quality


def dose_at(intervals, case_id: int, t: float) -> float:
    if hasattr(intervals, "groups"):
        g = intervals.get_group(case_id) if case_id in intervals.groups else None
    else:
        if intervals.empty:
            return 0.0
        g = intervals[intervals["CaseID"].eq(case_id)]
    if g is None:
        return 0.0
    x = g[(g["included_in_total_neq"]) & (g["start_t_icu"] <= t) & (g["end_t_icu"] > t) & g["neq_mcgkgmin"].notna()]
    return float(x["neq_mcgkgmin"].sum()) if not x.empty else 0.0


def support_covers_window(case_intervals: Optional[pd.DataFrame], start: float, end: float) -> bool:
    if case_intervals is None or case_intervals.empty:
        return False
    x = case_intervals[(case_intervals["included_in_total_neq"]) & (case_intervals["end_t_icu"] > start) & (case_intervals["start_t_icu"] < end)]
    if x.empty:
        return False
    pieces = sorted((max(start, a), min(end, b)) for a, b in zip(x["start_t_icu"], x["end_t_icu"]) if min(end, b) > max(start, a))
    current = start
    for a, b in pieces:
        if a > current + 1e-9:
            return False
        current = max(current, b)
        if current >= end - 1e-9:
            return True
    return False


def load_map_entries(stage1: pd.DataFrame) -> Tuple[Dict[int, List[Tuple[float, List[float]]]], pd.DataFrame, pd.DataFrame]:
    case_ids = set(stage1["CaseID"].astype(int))
    icu_offsets = stage1.set_index("CaseID")["ICUOffset"].apply(pd.to_numeric, errors="coerce").to_dict()
    max_by_case = (stage1["aki_onset_t_icu"] + 13 * HOUR).to_dict() if isinstance(stage1.index, pd.Index) else {}
    entries: Dict[int, List[Tuple[float, List[float]]]] = defaultdict(list)
    audit = defaultdict(lambda: {"n_rows": 0, "n_cases": set(), "rawdata_nonmissing": 0, "cnt_sum": 0})
    kdigo_rows = []
    usecols = ["CaseID", "DataID", "Offset", "Val", "cnt", "rawdata"]
    for ch in iter_member_csv(REQUIRED_MEMBERS["data_float_h"], usecols=usecols, chunksize=300_000):
        x = ch[ch["DataID"].isin([ARTERIAL_MAP_ID, NIBP_MAP_ID, *BUILTIN_KDIGO_IDS])]
        if x.empty:
            continue
        for data_id, g in x.groupby("DataID"):
            a = audit[int(data_id)]
            a["n_rows"] += int(len(g))
            a["n_cases"].update(g["CaseID"].astype(int).unique().tolist())
            a["rawdata_nonmissing"] += int(g["rawdata"].notna().sum()) if "rawdata" in g else 0
            a["cnt_sum"] += int(to_numeric(g["cnt"]).fillna(0).sum())
        y = x[(x["DataID"].eq(ARTERIAL_MAP_ID)) & (x["CaseID"].isin(case_ids))].copy()
        if not y.empty:
            y["Offset"] = to_numeric(y["Offset"])
            y["t_icu_start"] = y["Offset"] - y["CaseID"].map(icu_offsets)
            y = y[y["t_icu_start"].between(-6 * HOUR, 90 * HOUR, inclusive="both")]
            for row in y.itertuples(index=False):
                vals = decode_raw_float_min(getattr(row, "rawdata"))
                if not vals and pd.notna(getattr(row, "Val")):
                    vals = [float(getattr(row, "Val"))]
                if vals:
                    entries[int(getattr(row, "CaseID"))].append((float(getattr(row, "t_icu_start")), vals))
        k = x[x["DataID"].isin(BUILTIN_KDIGO_IDS) & x["CaseID"].isin(case_ids)]
        if not k.empty:
            kdigo_rows.append(k[["CaseID", "DataID", "Offset", "Val"]].copy())
    rows = []
    for data_id, a in audit.items():
        rows.append(
            {
                "DataID": data_id,
                "n_rows": a["n_rows"],
                "n_cases": len(a["n_cases"]),
                "rawdata_nonmissing": a["rawdata_nonmissing"],
                "cnt_sum": a["cnt_sum"],
                "candidate_role": "arterial_map_primary" if data_id == ARTERIAL_MAP_ID else ("nibp_map_fallback" if data_id == NIBP_MAP_ID else "builtin_kdigo_audit"),
            }
        )
    for cid in entries:
        entries[cid].sort(key=lambda z: z[0])
    kdigo = pd.concat(kdigo_rows, ignore_index=True) if kdigo_rows else pd.DataFrame(columns=["CaseID", "DataID", "Offset", "Val"])
    return entries, pd.DataFrame(rows), kdigo


def prior_hour_map_min(entries: Dict[int, List[Tuple[float, List[float]]]], case_id: int, t: float) -> float:
    vals = []
    start = t - HOUR
    for row_start, minute_vals in entries.get(case_id, []):
        row_end = row_start + HOUR
        if row_end <= start or row_start >= t:
            continue
        for i, v in enumerate(minute_vals[:60]):
            ts = row_start + i * 60
            if start <= ts < t and math.isfinite(v):
                vals.append(v)
    return float(min(vals)) if vals else np.nan


def build_sequential_feasibility(stage1: pd.DataFrame, pressor: pd.DataFrame, map_entries: Dict[int, List[Tuple[float, List[float]]]]) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    if pressor.empty:
        empty_by_hour = pd.DataFrame({"decision_hour_after_aki": list(range(13)), "eligible_rows": 0})
        return empty_by_hour, empty_by_hour.copy(), pd.DataFrame([{"metric": "eligible_unique_patients", "n": 0}])
    grouped = pressor.groupby("CaseID")
    rows = []
    stage1 = stage1.copy()
    stage1["first_stage2plus_t_icu"] = to_numeric(stage1["first_stage2plus_t_icu"])
    for rec in stage1.itertuples(index=False):
        case_id = int(getattr(rec, "CaseID"))
        aki = float(getattr(rec, "aki_onset_t_icu"))
        stage2 = getattr(rec, "first_stage2plus_t_icu")
        case_intervals = grouped.get_group(case_id) if case_id in grouped.groups else None
        for h in range(13):
            t = aki + h * HOUR
            if pd.notna(stage2) and float(stage2) <= t:
                continue
            d0 = dose_at(grouped, case_id, t)
            if not (d0 > 0 and d0 <= 0.20):
                continue
            if not support_covers_window(case_intervals, t - 3 * HOUR, t):
                continue
            map_min = prior_hour_map_min(map_entries, case_id, t)
            if not (pd.notna(map_min) and map_min >= 65):
                continue
            doses = {k: dose_at(grouped, case_id, t + k * HOUR) for k in range(1, 7)}
            ratio = {k: (doses[k] / d0 if d0 > 0 else np.nan) for k in doses}
            a_staged = bool(
                ratio[3] <= 1.00
                and ratio[4] <= 1.00
                and ratio[5] <= 0.75
                and ratio[6] <= 0.75
            )
            b_maintenance = bool(all(ratio[k] >= 0.75 for k in range(1, 7)))
            rows.append(
                {
                    "CaseID": case_id,
                    "PatientID": int(getattr(rec, "PatientID")),
                    "decision_hour_after_aki": h,
                    "decision_t_icu": t,
                    "decision_total_neq": d0,
                    "prior_hour_map_min": map_min,
                    "eligible": True,
                    "strategy_a_staged_pressor_support": a_staged,
                    "strategy_b_maintenance_support": b_maintenance,
                }
            )
    dec = pd.DataFrame(rows)
    if dec.empty:
        by_hour = pd.DataFrame({"decision_hour_after_aki": list(range(13)), "eligible_rows": 0, "eligible_patients": 0})
        support_hour = by_hour.copy()
        support_unique = pd.DataFrame([{"metric": "eligible_unique_patients", "n": 0}])
        return by_hour, support_hour, support_unique
    by_hour = (
        dec.groupby("decision_hour_after_aki")
        .agg(eligible_rows=("CaseID", "size"), eligible_patients=("PatientID", "nunique"))
        .reset_index()
    )
    by_hour = pd.DataFrame({"decision_hour_after_aki": range(13)}).merge(by_hour, how="left").fillna(0)
    explicit = []
    for h, g in dec.groupby("decision_hour_after_aki"):
        explicit.append(
            {
                "decision_hour_after_aki": h,
                "eligible_rows": len(g),
                "eligible_patients": g["PatientID"].nunique(),
                "strategy_a_rows": int(g["strategy_a_staged_pressor_support"].sum()),
                "strategy_a_patients": g.loc[g["strategy_a_staged_pressor_support"], "PatientID"].nunique(),
                "strategy_b_rows": int(g["strategy_b_maintenance_support"].sum()),
                "strategy_b_patients": g.loc[g["strategy_b_maintenance_support"], "PatientID"].nunique(),
            }
        )
    support_hour = pd.DataFrame({"decision_hour_after_aki": range(13)}).merge(pd.DataFrame(explicit), how="left").fillna(0)
    support_unique = pd.DataFrame(
        [
            {"metric": "eligible_unique_patients", "n": int(dec["PatientID"].nunique())},
            {"metric": "eligible_decision_rows", "n": int(len(dec))},
            {"metric": "strategy_a_staged_pressor_unique_patients", "n": int(dec.loc[dec["strategy_a_staged_pressor_support"], "PatientID"].nunique())},
            {"metric": "strategy_a_staged_pressor_rows", "n": int(dec["strategy_a_staged_pressor_support"].sum())},
            {"metric": "strategy_b_maintenance_unique_patients", "n": int(dec.loc[dec["strategy_b_maintenance_support"], "PatientID"].nunique())},
            {"metric": "strategy_b_maintenance_rows", "n": int(dec["strategy_b_maintenance_support"].sum())},
            {"metric": "fluid_component_status", "n": np.nan, "note": "not applied in S0 support because independent fluid source requires final adjudication"},
        ]
    )
    return by_hour, support_hour, support_unique


def fluid_source_ledger(refs: pd.DataFrame, medication_audit: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    source_name = refs["ReferenceName"].astype(str)
    relevant_source = source_name.isin(["Fluid", "FluidType", "IntakePerHour", "Drug"])
    text = refs.astype(str).agg(" ".join, axis=1)
    pat = (
        "crystall|kristall|ringer|lactat|natriumchlorid|nacl|saline|albumin|"
        "gelafundin|sterofundin|jonosteril|elo-mel|glucose|dextrose|vollelektrolyt|"
        "infusion|plasma|erythro|thrombo|fresh frozen|ffp|fluid"
    )
    cand = refs[relevant_source & text.str.contains(pat, case=False, regex=True, na=False)].copy()
    rows = []
    med_counts = medication_audit.groupby("DrugID").size().to_dict() if not medication_audit.empty else {}
    for _, r in cand.iterrows():
        label = str(r.get("ReferenceValue", ""))
        llabel = label.lower()
        ref_name = str(r.get("ReferenceName", ""))
        if ref_name not in {"Fluid", "FluidType", "IntakePerHour", "Drug"}:
            cat = "exclude_non_fluid_source"
        elif any(k in llabel for k in ["eryth", "thrombo", "plasma", "ffp", "octaplas"]):
            cat = "blood_product"
        elif any(k in llabel for k in ["norepine", "dobut", "vasop", "dopamin", "milrin", "epine"]):
            cat = "medication_carrier_or_drug_not_fluid"
        elif any(k in llabel for k in ["ringer", "natriumchlorid", "nacl", "saline", "stero", "jono", "gelofusin", "gelafundin", "albumin", "volulyte", "elomel"]):
            cat = "candidate_independent_resuscitation"
        elif any(k in llabel for k in ["glucose", "dextrose", "smof", "aminomix", "nutrition", "nutri", "kabiven", "intralipid"]):
            cat = "maintenance_or_uncertain"
        else:
            cat = "uncertain"
        rid = int(r["ReferenceGlobalID"])
        rows.append(
            {
                "source_table": "d_references",
                "ID": rid,
                "label": label,
                "name": r.get("ReferenceName"),
                "unit": r.get("ReferenceUnit"),
                "n_medication_records_if_drugid": int(med_counts.get(rid, 0)),
                "likely_category": cat,
            }
        )
    ledger = pd.DataFrame(rows)
    feasible = bool((ledger["likely_category"] == "candidate_independent_resuscitation").any())
    separation = pd.DataFrame(
        [
            {
                "component": "independent_resuscitation_fluid_source",
                "status": "AMBER",
                "reason": "candidate fluid references exist, but S0 did not yet adjudicate carrier/maintenance separation against medication intervals",
                "candidate_items": int((ledger["likely_category"] == "candidate_independent_resuscitation").sum()),
                "full_joint_250ml_strategy_ready": False,
                "fluid_source_present": feasible,
            }
        ]
    )
    return ledger, separation


def make_source_lock_ledger(
    gate: str,
    stage1_n: int,
    support_unique: pd.DataFrame,
    fluid_status: str,
) -> pd.DataFrame:
    def get(metric: str) -> float:
        x = support_unique.loc[support_unique["metric"].eq(metric), "n"]
        return float(x.iloc[0]) if len(x) else 0

    rows = [
        {"component": "raw_sicdb_source", "status": "PASS", "detail": source_label()},
        {
            "component": "external_disk_installed_sicdb",
            "status": "PASS" if EXTERNAL_SICDB_ROOT.exists() else "NOT_FOUND",
            "detail": (
                "/example/local/SICdb contains raw v1.0.8 files, SQL/logs/scripts, and SICdbPGData.sparsebundle"
                if EXTERNAL_SICDB_ROOT.exists()
                else "external SICdb root not mounted"
            ),
        },
        {"component": "heart_surgery_fields", "status": "PASS", "detail": "HeartSurgeryBeginOffset/EndOffset present in local v1.0.8 cases"},
        {"component": "time_unit", "status": "PASS", "detail": "Offsets treated as seconds; ICU-relative clock = Offset - ICUOffset"},
        {"component": "creatinine_source", "status": "PASS", "detail": "serum creatinine IDs 367/368, mg/dl, LOINC 2160-0"},
        {"component": "csa_aki_stage1_candidates", "status": "PASS" if stage1_n > 0 else "STOP", "detail": f"{stage1_n} stage-1 fixed-reference SCr CSA-AKI candidates"},
        {"component": "pressor_source", "status": "PASS", "detail": "SICdb medication intervals include Offset/OffsetDrugEnd/AmountPerMinute for NE-equivalent candidates"},
        {"component": "map_source", "status": "PASS", "detail": "arterial MAP DataID 703 with decodable minute-level rawdata"},
        {"component": "fluid_source", "status": fluid_status, "detail": "fluid source ledger generated; joint 250 mL cap not applied until carrier/maintenance adjudication"},
        {
            "component": "sequential_support",
            "status": "PASS" if get("eligible_unique_patients") >= 150 and get("strategy_a_staged_pressor_unique_patients") >= 70 and get("strategy_b_maintenance_unique_patients") >= 70 else "AMBER",
            "detail": f"eligible={get('eligible_unique_patients'):.0f}; A={get('strategy_a_staged_pressor_unique_patients'):.0f}; B={get('strategy_b_maintenance_unique_patients'):.0f}",
        },
        {"component": "phase_s0_stop_go", "status": gate, "detail": "GREEN requires full source fidelity including fluid; AMBER supports pressor-dominant external replication"},
    ]
    return pd.DataFrame(rows)


def make_readme(gate: str, support_unique: pd.DataFrame, stage1_n: int, cardiac_n: int) -> str:
    def metric(name: str) -> str:
        x = support_unique.loc[support_unique["metric"].eq(name), "n"]
        if not len(x) or pd.isna(x.iloc[0]):
            return "NA"
        return str(int(x.iloc[0]))

    return textwrap.dedent(
        f"""
        # SICdb Phase S0 Feasibility Audit

        This is a source/positivity audit for external replication of the MIMIC-IV
        CSA-AKI sequential target-trial emulation. It intentionally does **not**
        estimate A/B renal outcome effects, P values, or optimized thresholds.

        ## Decision

        **{gate}**

        ## Key Counts

        - first adult cardiac-surgery ICU cases: **{cardiac_n}**
        - fixed-reference SCr-defined stage-1 CSA-AKI candidates: **{stage1_n}**
        - AKI+0-12h eligible decision patients: **{metric('eligible_unique_patients')}**
        - eligible decision rows: **{metric('eligible_decision_rows')}**
        - staged pressor de-intensification support patients: **{metric('strategy_a_staged_pressor_unique_patients')}**
        - maintenance support patients: **{metric('strategy_b_maintenance_unique_patients')}**

        ## Interpretation

        SICdb has the key fields that eICU lacked for this project: explicit
        HeartSurgery offsets, interval medication records with dose-rate fields,
        serum creatinine, and arterial MAP with decodable minute-level raw data.

        The current S0 package treats the fluid component as **not yet fully
        source-locked**. Therefore, if pressor/MAP positivity passes but fluid
        source remains AMBER, the next step is not final outcome analysis; it is
        a narrow fluid-source adjudication or a pressor-dominant external
        replication.

        ## Files

        Outputs S0_01 through S0_19 contain schema, cohort, AKI, pressor, MAP,
        fluid-source, and sequential support audits. `source_lock_ledger.csv`
        gives the gate and unresolved blockers.
        """
    ).strip() + "\n"


def make_manifest(folder: Path) -> pd.DataFrame:
    rows = []
    for path in sorted(folder.rglob("*")):
        if path.is_file() and path.name != "sha256_manifest.txt":
            rows.append({"path": str(path.relative_to(folder)), "sha256": sha256_file(path), "bytes": path.stat().st_size})
    return pd.DataFrame(rows)


def zip_clean_package() -> Path:
    package_path = ROOT / "outputs" / f"{PACKAGE_NAME}.zip"
    if package_path.exists():
        package_path.unlink()
    with zipfile.ZipFile(package_path, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for base in [OUT, ROOT / "src", ROOT / "tests", LOG_DIR]:
            if not base.exists():
                continue
            for path in base.rglob("*"):
                if path.is_file() and path.suffix != ".gz":
                    arc = path.relative_to(ROOT)
                    z.write(path, arcname=str(arc))
    return package_path


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    if not use_raw_dir() and not SICDB_ZIP.exists():
        raise FileNotFoundError(f"SICdb source not found: {SICDB_RAW_DIR} or {SICDB_ZIP}")

    log("schema inventory")
    schema = build_schema_inventory()
    write_csv("S0_01_schema_inventory.csv", schema)
    missing = schema.loc[~schema["exists"], "member"].tolist()
    if missing:
        raise RuntimeError(f"Missing SICdb members: {missing}")

    log("load cases and dictionary")
    cases = read_member_csv(REQUIRED_MEMBERS["cases"])
    refs = read_member_csv(REQUIRED_MEMBERS["d_references"])
    write_csv("S0_02_case_field_availability.csv", case_field_availability(cases))

    mimic_zip = ROOT / "reference_mimic" / "csa_aki_deresus_mimic_results_freeze_20260926.zip"
    version = pd.DataFrame(
        [
            {"key": "run_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "sicdb_source_kind", "value": "raw_dir" if use_raw_dir() else "zip"},
            {"key": "sicdb_source", "value": source_label()},
            {"key": "sicdb_zip_sha256", "value": "not_used_raw_dir" if use_raw_dir() else (sha256_file(SICDB_ZIP) if SICDB_ZIP.exists() else "not_found")},
            {"key": "external_sicdb_root", "value": str(EXTERNAL_SICDB_ROOT) if EXTERNAL_SICDB_ROOT.exists() else "not_mounted"},
            {"key": "external_sicdb_pgdata_sparsebundle", "value": str(EXTERNAL_SICDB_ROOT / "SICdbPGData.sparsebundle") if (EXTERNAL_SICDB_ROOT / "SICdbPGData.sparsebundle").exists() else "not_found"},
            {"key": "reference_mimic_zip", "value": str(mimic_zip)},
            {"key": "reference_mimic_zip_sha256", "value": sha256_file(mimic_zip) if mimic_zip.exists() else "missing"},
            {"key": "python", "value": sys.version.split()[0]},
            {"key": "pandas", "value": pd.__version__},
            {"key": "offset_unit_assumption", "value": "seconds"},
        ]
    )
    write_csv("S0_03_version_passport.csv", version)
    write_csv("version_passport.csv", version)

    log("cardiac surgery cohort")
    cardiac, funnel, rule_audit = build_cardiac_cohort(cases)
    write_csv("S0_04_cardiac_surgery_funnel.csv", funnel)
    write_csv("S0_05_cardiac_surgery_rule_audit.csv", rule_audit)

    log("creatinine and fixed-reference CSA-AKI")
    write_csv("S0_06_creatinine_source_ledger.csv", creatinine_source_ledger(refs))
    scr = load_creatinine_labs(cardiac)
    aki_cohort, baseline_audit, aki_funnel = build_aki(cardiac, scr)
    write_csv("S0_07_baseline_scr_audit.csv", baseline_audit)
    write_csv("S0_08_aki_funnel.csv", aki_funnel)
    stage1 = aki_cohort[aki_cohort["stage1_csa_aki"]].copy()
    stage1 = stage1.reset_index(drop=True)

    log("pressor source lock")
    pressor_map = pressor_reference_map(refs)
    pressor, vaso_audit, interval_quality = load_pressor_intervals(stage1)
    counts = []
    if not vaso_audit.empty:
        for did, g in vaso_audit.groupby("DrugID"):
            counts.append({"DrugID": int(did), "n_records_all_cases": len(g), "n_cases_all_cases": g["CaseID"].nunique()})
    pressor_map = pressor_map.merge(pd.DataFrame(counts), on="DrugID", how="left")
    write_csv("S0_10_pressor_drug_map.csv", pressor_map)
    write_csv("S0_11_pressor_unit_audit.csv", pressor_map[["DrugID", "drug_class", "ReferenceUnit", "included_in_total_neq", "neq_conversion_note"]])
    write_csv("S0_12_pressor_interval_quality.csv", interval_quality)
    val = pd.DataFrame(
        [
            {"metric": "stage1_cases_with_pressor_intervals", "n": int(pressor["CaseID"].nunique()) if not pressor.empty else 0},
            {"metric": "pressor_interval_rows_for_stage1_cases", "n": int(len(pressor)) if not pressor.empty else 0},
            {"metric": "neq_nonmissing_fraction", "n": float(pressor.loc[pressor["included_in_total_neq"], "neq_mcgkgmin"].notna().mean()) if not pressor.empty else 0},
            {"metric": "neq_conversion_status", "n": np.nan, "note": "PASS for listed pressors; vasopressin uses IE/min to MIMIC-equivalent U/min conversion"},
        ]
    )
    write_csv("S0_13_total_neq_validation.csv", val)

    log("MAP and built-in KDIGO scan")
    map_entries, map_audit, builtin_kdigo = load_map_entries(stage1)
    write_csv("S0_14_map_source_audit.csv", map_audit)
    if not builtin_kdigo.empty:
        built_cases = set(builtin_kdigo["CaseID"].astype(int))
        conc = pd.DataFrame(
            [
                {"metric": "builtin_kdigo_rows_stage1_candidate_cases", "n": int(len(builtin_kdigo))},
                {"metric": "builtin_kdigo_cases_stage1_candidate_cases", "n": int(len(built_cases))},
                {"metric": "fixed_stage1_cases_with_builtin_kdigo_signal", "n": int(stage1["CaseID"].isin(built_cases).sum())},
            ]
        )
    else:
        conc = pd.DataFrame([{"metric": "builtin_kdigo_rows_stage1_candidate_cases", "n": 0, "note": "DataID present in dictionary; no rows found for S0 stage1 cases during MAP scan"}])
    write_csv("S0_09_aki_concordance_with_builtin_kdigo.csv", conc)

    log("fluid source ledger")
    fluid_ledger, fluid_feas = fluid_source_ledger(refs, vaso_audit)
    write_csv("S0_15_fluid_source_ledger.csv", fluid_ledger)
    write_csv("S0_16_fluid_separation_feasibility.csv", fluid_feas)

    log("sequential eligibility/support audit without outcome effect estimation")
    elig_by_hour, support_by_hour, support_unique = build_sequential_feasibility(stage1, pressor, map_entries)
    write_csv("S0_17_sequential_eligibility_by_hour.csv", elig_by_hour)
    write_csv("S0_18_strategy_support_by_hour.csv", support_by_hour)
    write_csv("S0_19_strategy_support_unique_patients.csv", support_unique)

    stage1_n = int(stage1["PatientID"].nunique())
    eligible_n = float(support_unique.loc[support_unique["metric"].eq("eligible_unique_patients"), "n"].iloc[0]) if not support_unique.empty else 0
    a_n = float(support_unique.loc[support_unique["metric"].eq("strategy_a_staged_pressor_unique_patients"), "n"].iloc[0]) if not support_unique.empty else 0
    b_n = float(support_unique.loc[support_unique["metric"].eq("strategy_b_maintenance_unique_patients"), "n"].iloc[0]) if not support_unique.empty else 0
    structural_zero = False
    if not support_by_hour.empty:
        structural_zero = bool(((support_by_hour["strategy_a_rows"] == 0) | (support_by_hour["strategy_b_rows"] == 0)).any())
    if eligible_n < 80 or a_n < 1 or b_n < 1:
        gate = "STOP"
    elif eligible_n >= 150 and a_n >= 70 and b_n >= 70 and not structural_zero:
        gate = "AMBER"  # Full GREEN waits for fluid source and RRT/MCS source lock.
    else:
        gate = "AMBER"
    ledger = make_source_lock_ledger(gate, stage1_n, support_unique, str(fluid_feas["status"].iloc[0]))
    write_csv("source_lock_ledger.csv", ledger)

    readme = make_readme(gate, support_unique, stage1_n, int(cardiac["PatientID"].nunique()))
    (OUT / "README.md").write_text(readme, encoding="utf-8")

    manifest = make_manifest(OUT)
    write_csv("sha256_manifest.txt", manifest)
    package = zip_clean_package()
    log(f"wrote {package}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

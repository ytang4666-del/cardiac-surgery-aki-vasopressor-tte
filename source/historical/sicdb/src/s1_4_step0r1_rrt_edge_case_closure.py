#!/usr/bin/env python3
"""S1.4 Step0r1 RRT edge-case closure.

This phase only closes the remaining MIMIC pre-T0 RRT semantic edge case:
CRRT mode is included as a true CRRT signal, and dialysis_present-only rows are
exported for disambiguation. It does not fit IPCW or estimate treatment effects.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from s0_2_harmonized_pressor_gate import MIMIC_H0_ZIP
from s1_3_canonical_assignment_contract import LOG_DIR, REVIEW_DIR, ROOT, mimic_psql_csv
from s1_4_step0_mimic_eligibility_gate import OUT as STEP0_OUT


OUT = ROOT / "outputs" / "phaseS1_4_step0r1_rrt_edge_case_closure"
PACKAGE_NAME = "csa_aki_deresus_s1_4_step0r1_rrt_edge_case_closure_20260927"
S13R1_ZIP = ROOT / "outputs" / "csa_aki_deresus_s1_3r1_terminal_truncation_repair_20260927.zip"
STEP0_ZIP = ROOT / "outputs" / "csa_aki_deresus_s1_4_step0_mimic_eligibility_gate_20260927.zip"


def log(msg: str) -> None:
    print(f"[S1.4-Step0r1] {msg}", flush=True)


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


def rrt_trial_audit() -> pd.DataFrame:
    query = """
    WITH decisions AS (
        SELECT DISTINCT
            trial_id,
            subject_id,
            hadm_id,
            stay_id,
            decision_time
        FROM work.csa_aki_deresus_h0_clone_level_dataset
    ),
    crrt AS (
        SELECT
            d.trial_id,
            count(c.*) FILTER (
                WHERE
                    c.crrt_mode IS NOT NULL
                    OR coalesce(c.system_active, 0) = 1
                    OR c.blood_flow IS NOT NULL
                    OR c.dialysate_rate IS NOT NULL
                    OR c.prefilter_replacement_rate IS NOT NULL
                    OR c.postfilter_replacement_rate IS NOT NULL
                    OR c.replacement_rate IS NOT NULL
                    OR c.hourly_patient_fluid_removal IS NOT NULL
            )::bigint AS true_crrt_before_or_at_t0_n,
            count(c.*) FILTER (WHERE c.crrt_mode IS NOT NULL)::bigint AS crrt_mode_before_or_at_t0_n,
            min(c.charttime) FILTER (
                WHERE
                    c.crrt_mode IS NOT NULL
                    OR coalesce(c.system_active, 0) = 1
                    OR c.blood_flow IS NOT NULL
                    OR c.dialysate_rate IS NOT NULL
                    OR c.prefilter_replacement_rate IS NOT NULL
                    OR c.postfilter_replacement_rate IS NOT NULL
                    OR c.replacement_rate IS NOT NULL
                    OR c.hourly_patient_fluid_removal IS NOT NULL
            ) AS first_true_crrt_before_or_at_t0,
            min(c.charttime) FILTER (WHERE c.crrt_mode IS NOT NULL) AS first_crrt_mode_before_or_at_t0
        FROM decisions d
        LEFT JOIN mimiciv_derived.crrt c
          ON c.stay_id = d.stay_id
         AND c.charttime <= d.decision_time
        GROUP BY d.trial_id
    ),
    rrt AS (
        SELECT
            d.trial_id,
            count(r.*) FILTER (WHERE coalesce(r.dialysis_active, 0) = 1)::bigint AS active_rrt_before_or_at_t0_n,
            count(r.*) FILTER (WHERE coalesce(r.dialysis_present, 0) = 1)::bigint AS present_rrt_before_or_at_t0_n,
            count(r.*) FILTER (
                WHERE coalesce(r.dialysis_present, 0) = 1
                  AND coalesce(r.dialysis_active, 0) <> 1
            )::bigint AS dialysis_present_only_before_or_at_t0_n,
            min(r.charttime) FILTER (WHERE coalesce(r.dialysis_active, 0) = 1) AS first_active_rrt_before_or_at_t0,
            min(r.charttime) FILTER (
                WHERE coalesce(r.dialysis_present, 0) = 1
                  AND coalesce(r.dialysis_active, 0) <> 1
            ) AS first_present_only_rrt_before_or_at_t0
        FROM decisions d
        LEFT JOIN mimiciv_derived.rrt r
          ON r.stay_id = d.stay_id
         AND r.charttime <= d.decision_time
        GROUP BY d.trial_id
    )
    SELECT
        d.trial_id,
        d.subject_id,
        d.hadm_id,
        d.stay_id,
        d.decision_time,
        coalesce(crrt.true_crrt_before_or_at_t0_n, 0) AS true_crrt_before_or_at_t0_n,
        coalesce(crrt.crrt_mode_before_or_at_t0_n, 0) AS crrt_mode_before_or_at_t0_n,
        crrt.first_true_crrt_before_or_at_t0,
        crrt.first_crrt_mode_before_or_at_t0,
        coalesce(rrt.active_rrt_before_or_at_t0_n, 0) AS active_rrt_before_or_at_t0_n,
        coalesce(rrt.present_rrt_before_or_at_t0_n, 0) AS present_rrt_before_or_at_t0_n,
        coalesce(rrt.dialysis_present_only_before_or_at_t0_n, 0) AS dialysis_present_only_before_or_at_t0_n,
        rrt.first_active_rrt_before_or_at_t0,
        rrt.first_present_only_rrt_before_or_at_t0,
        CASE WHEN coalesce(crrt.true_crrt_before_or_at_t0_n, 0) > 0 THEN 1 ELSE 0 END AS true_crrt_before_or_at_t0,
        CASE
            WHEN coalesce(crrt.true_crrt_before_or_at_t0_n, 0) > 0
              OR coalesce(rrt.active_rrt_before_or_at_t0_n, 0) > 0
            THEN 1 ELSE 0
        END AS true_any_rrt_before_or_at_t0
    FROM decisions d
    LEFT JOIN crrt ON crrt.trial_id = d.trial_id
    LEFT JOIN rrt ON rrt.trial_id = d.trial_id
    ORDER BY d.trial_id
    """
    return mimic_psql_csv(query)


def present_only_disambiguation() -> pd.DataFrame:
    query = """
    WITH decisions AS (
        SELECT DISTINCT
            trial_id,
            subject_id,
            hadm_id,
            stay_id,
            decision_time
        FROM work.csa_aki_deresus_h0_clone_level_dataset
    ),
    present_only AS (
        SELECT
            d.trial_id,
            d.subject_id,
            d.hadm_id,
            d.stay_id,
            d.decision_time,
            r.charttime AS rrt_charttime,
            r.dialysis_present,
            r.dialysis_active,
            r.dialysis_type,
            c.crrt_mode,
            c.system_active,
            c.blood_flow,
            c.dialysate_rate,
            c.prefilter_replacement_rate,
            c.postfilter_replacement_rate,
            c.replacement_rate,
            c.hourly_patient_fluid_removal,
            row_number() OVER (PARTITION BY d.trial_id ORDER BY r.charttime) AS rn
        FROM decisions d
        JOIN mimiciv_derived.rrt r
          ON r.stay_id = d.stay_id
         AND r.charttime <= d.decision_time
         AND coalesce(r.dialysis_present, 0) = 1
         AND coalesce(r.dialysis_active, 0) <> 1
        LEFT JOIN mimiciv_derived.crrt c
          ON c.stay_id = r.stay_id
         AND c.charttime = r.charttime
    )
    SELECT
        trial_id,
        subject_id,
        hadm_id,
        stay_id,
        decision_time,
        rrt_charttime,
        dialysis_present,
        dialysis_active,
        dialysis_type,
        crrt_mode,
        system_active,
        blood_flow,
        dialysate_rate,
        prefilter_replacement_rate,
        postfilter_replacement_rate,
        replacement_rate,
        hourly_patient_fluid_removal,
        'mimiciv_derived.rrt; same-timestamp mimiciv_derived.crrt if present' AS procedure_source,
        CASE
            WHEN coalesce(dialysis_active, 0) = 1
              OR crrt_mode IS NOT NULL
              OR coalesce(system_active, 0) = 1
              OR blood_flow IS NOT NULL
              OR dialysate_rate IS NOT NULL
              OR prefilter_replacement_rate IS NOT NULL
              OR postfilter_replacement_rate IS NOT NULL
              OR replacement_rate IS NOT NULL
              OR hourly_patient_fluid_removal IS NOT NULL
            THEN 1 ELSE 0
        END AS true_rrt_before_t0,
        CASE
            WHEN coalesce(dialysis_active, 0) = 1
              OR crrt_mode IS NOT NULL
              OR coalesce(system_active, 0) = 1
              OR blood_flow IS NOT NULL
              OR dialysate_rate IS NOT NULL
              OR prefilter_replacement_rate IS NOT NULL
              OR postfilter_replacement_rate IS NOT NULL
              OR replacement_rate IS NOT NULL
              OR hourly_patient_fluid_removal IS NOT NULL
            THEN 'true_rrt_activity_before_t0'
            ELSE 'present_only_non_active_documentation'
        END AS classification,
        CASE
            WHEN coalesce(dialysis_active, 0) <> 1
             AND crrt_mode IS NULL
             AND coalesce(system_active, 0) <> 1
             AND blood_flow IS NULL
             AND dialysate_rate IS NULL
             AND prefilter_replacement_rate IS NULL
             AND postfilter_replacement_rate IS NULL
             AND replacement_rate IS NULL
             AND hourly_patient_fluid_removal IS NULL
            THEN 'dialysis_present without active dialysis/CRRT mode/flow/rate; treated as non-active documentation for eligibility gate'
            ELSE 'active treatment signal present'
        END AS adjudication_note
    FROM present_only
    WHERE rn = 1
    ORDER BY trial_id
    """
    return mimic_psql_csv(query)


def guardrail_summary(trial_audit: pd.DataFrame, edge: pd.DataFrame) -> pd.DataFrame:
    true_crrt = trial_audit["true_crrt_before_or_at_t0"].eq(1)
    true_any = trial_audit["true_any_rrt_before_or_at_t0"].eq(1)
    present_only = trial_audit["dialysis_present_only_before_or_at_t0_n"].gt(0)
    true_from_present = edge["true_rrt_before_t0"].eq(1) if not edge.empty else pd.Series(dtype=bool)
    return pd.DataFrame(
        [
            {
                "database": "MIMIC",
                "total_mimic_trials": int(len(trial_audit)),
                "total_mimic_patients": int(trial_audit["subject_id"].nunique()),
                "true_crrt_before_or_at_t0_trials": int(true_crrt.sum()),
                "true_crrt_before_or_at_t0_patients": int(trial_audit.loc[true_crrt, "subject_id"].nunique()),
                "crrt_mode_before_or_at_t0_trials": int(trial_audit["crrt_mode_before_or_at_t0_n"].gt(0).sum()),
                "active_rrt_before_or_at_t0_trials": int(trial_audit["active_rrt_before_or_at_t0_n"].gt(0).sum()),
                "true_any_rrt_before_or_at_t0_trials": int(true_any.sum()),
                "true_any_rrt_before_or_at_t0_patients": int(trial_audit.loc[true_any, "subject_id"].nunique()),
                "dialysis_present_only_trials": int(present_only.sum()),
                "dialysis_present_only_patients": int(trial_audit.loc[present_only, "subject_id"].nunique()),
                "true_rrt_from_present_only_trials": int(true_from_present.sum()) if len(true_from_present) else 0,
                "true_rrt_from_present_only_patients": int(edge.loc[edge["true_rrt_before_t0"].eq(1), "subject_id"].nunique()) if not edge.empty else 0,
                "status": "PASS" if int(true_any.sum()) == 0 and (edge.empty or int(edge["true_rrt_before_t0"].sum()) == 0) else "BLOCKED_REBUILD_REQUIRED",
            }
        ]
    )


def dependency_concordance(trial_audit: pd.DataFrame) -> pd.DataFrame:
    step0 = pd.read_csv(STEP0_OUT / "S14_00_mimic_preT0_trial_audit.csv")
    s13 = pd.read_csv(ROOT / "outputs" / "phaseS1_3r1_terminal_truncation_repair" / "S13_16_clone_outcome_dataset.csv")
    audit_trials = set(trial_audit["trial_id"].astype(str).unique())
    step0_trials = set(step0["trial_id"].astype(str).unique())
    s13_trials = set(s13.loc[s13["database"].eq("MIMIC"), "trial_id"].astype(str).unique())
    return pd.DataFrame(
        [
            {
                "check": "mimic_trial_ids_match_step0",
                "pass": int(audit_trials == step0_trials),
                "reference_trials": len(step0_trials),
                "step0r1_trials": len(audit_trials),
                "missing_from_step0r1": len(step0_trials - audit_trials),
                "extra_in_step0r1": len(audit_trials - step0_trials),
            },
            {
                "check": "mimic_trial_ids_match_s13r1",
                "pass": int(audit_trials == s13_trials),
                "reference_trials": len(s13_trials),
                "step0r1_trials": len(audit_trials),
                "missing_from_step0r1": len(s13_trials - audit_trials),
                "extra_in_step0r1": len(audit_trials - s13_trials),
            },
        ]
    )


def gate_decision(summary: pd.DataFrame, dep: pd.DataFrame) -> pd.DataFrame:
    row = summary.loc[0]
    ok = (
        int(row["true_any_rrt_before_or_at_t0_trials"]) == 0
        and int(row["true_rrt_from_present_only_trials"]) == 0
        and dep["pass"].eq(1).all()
    )
    return pd.DataFrame(
        [
            {
                "phase": "S1.4 Step0r1",
                "decision": "S1_4_STEP0R1_PASS" if ok else "S1_4_STEP0R1_BLOCKED",
                "unlock_next_phase": "S1.4 reduced-common IPCW preflight" if ok else "NO - rebuild after true pre-T0 RRT exclusions first",
                "effect_estimation_allowed": "NO",
                "ipcw_allowed_next": "YES" if ok else "NO",
                "reason": "CRRT mode-inclusive pre-T0 true RRT violations are zero; dialysis_present-only edge cases are non-active documentation." if ok else "One or more pre-T0 true RRT violations remain.",
            }
        ]
    )


def no_effect_audit() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "check": "rd_rr_pvalue_cif_or_bootstrap_run",
                "pass": 1,
                "detail": "No RD, RR, CIF, p value, bootstrap, or A/B treatment-effect estimate is calculated in S1.4 Step0r1.",
            },
            {
                "check": "ipcw_model_run",
                "pass": 1,
                "detail": "No IPCW model is fit in S1.4 Step0r1; this is only the RRT edge-case eligibility closure.",
            },
        ]
    )


def source_lock_ledger() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"component": "MIMIC Step0 dependency", "source": str(STEP0_ZIP), "status": "sealed_dependency", "sha256": sha256_file(STEP0_ZIP) if STEP0_ZIP.exists() else ""},
            {"component": "MIMIC S1.3r1 dependency", "source": str(S13R1_ZIP), "status": "sealed_dependency", "sha256": sha256_file(S13R1_ZIP) if S13R1_ZIP.exists() else ""},
            {"component": "MIMIC H0 dependency", "source": str(MIMIC_H0_ZIP), "status": "sealed_dependency", "sha256": sha256_file(MIMIC_H0_ZIP) if MIMIC_H0_ZIP.exists() else ""},
            {"component": "pre-T0 true CRRT gate", "source": "mimiciv_derived.crrt", "status": "computed_in_step0r1", "definition": "crrt_mode is not null OR system_active=1 OR blood/flow/rate/removal signal"},
            {"component": "pre-T0 true any-RRT gate", "source": "mimiciv_derived.rrt + mimiciv_derived.crrt", "status": "computed_in_step0r1", "definition": "dialysis_active=1 OR true CRRT gate"},
            {"component": "dialysis_present-only disambiguation", "source": "mimiciv_derived.rrt left joined to same-time mimiciv_derived.crrt", "status": "computed_in_step0r1", "definition": "dialysis_present=1, dialysis_active!=1, no crrt_mode/active flow/rate signal"},
        ]
    )


def version_passport() -> pd.DataFrame:
    try:
        pg_version = mimic_psql_csv("SELECT version() AS version")["version"].iloc[0]
    except Exception as exc:  # pragma: no cover
        pg_version = f"unavailable: {exc}"
    return pd.DataFrame(
        [
            {"key": "phase", "value": "S1.4 Step0r1 RRT edge-case closure"},
            {"key": "created_at_utc", "value": datetime.now(timezone.utc).isoformat()},
            {"key": "python", "value": f"{__import__('sys').version_info.major}.{__import__('sys').version_info.minor}.{__import__('sys').version_info.micro}"},
            {"key": "pandas", "value": pd.__version__},
            {"key": "postgres", "value": pg_version},
            {"key": "effect_estimation", "value": "not_run"},
            {"key": "ipcw", "value": "not_run"},
        ]
    )


def readme_text(summary: pd.DataFrame, gate: pd.DataFrame) -> str:
    row = summary.loc[0]
    decision = gate.loc[0, "decision"]
    return f"""# S1.4 Step0r1 RRT Edge-Case Closure

Decision: **{decision}**

This package closes the remaining MIMIC pre-T0 RRT semantic edge case before
reduced-common IPCW preflight. It does not fit IPCW and does not estimate A/B
effects.

## Results

- MIMIC trials audited: {int(row['total_mimic_trials'])}
- MIMIC patients audited: {int(row['total_mimic_patients'])}
- True CRRT before/at T0, including `crrt_mode IS NOT NULL`: {int(row['true_crrt_before_or_at_t0_trials'])} trials
- CRRT mode before/at T0: {int(row['crrt_mode_before_or_at_t0_trials'])} trials
- True any-RRT before/at T0: {int(row['true_any_rrt_before_or_at_t0_trials'])} trials
- Dialysis-present-only trials: {int(row['dialysis_present_only_trials'])}
- Present-only trials adjudicated as true RRT: {int(row['true_rrt_from_present_only_trials'])}

If true RRT violation counts are zero, the eligibility gate is closed and S1.4
reduced-common IPCW preflight may proceed.
"""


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
        ROOT / "src" / "s1_4_step0r1_rrt_edge_case_closure.py",
        ROOT / "src" / "run_s1_4_step0r1_rrt_edge_case_closure.sh",
        ROOT / "src" / "s1_4_step0_mimic_eligibility_gate.py",
        ROOT / "src" / "s1_3_canonical_assignment_contract.py",
        ROOT / "src" / "s1_2_outcome_assignment_repair.py",
        ROOT / "src" / "s0_2_harmonized_pressor_gate.py",
        ROOT / "src" / "s0_feasibility.py",
        ROOT / "tests" / "test_s1_4_step0r1_rrt_edge_case_closure.py",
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
    log("recompute CRRT mode-inclusive pre-T0 RRT guardrail")
    trial = rrt_trial_audit()
    edge = present_only_disambiguation()
    summary = guardrail_summary(trial, edge)
    dep = dependency_concordance(trial)
    gate = gate_decision(summary, dep)

    write_csv("S14_00r1_mimic_preT0_rrt_trial_audit.csv", trial)
    write_csv("S14_00r1_mimic_preT0_rrt_guardrail.csv", summary)
    write_csv("S14_00r1_preT0_rrt_present_disambiguation.csv", edge)
    write_csv("S14_00r1_dependency_concordance.csv", dep)
    write_csv("S14_00r1_gate_decision.csv", gate)
    write_csv("S14_00r1_no_effect_estimation_audit.csv", no_effect_audit())
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport())
    (OUT / "README.md").write_text(readme_text(summary, gate), encoding="utf-8")
    write_csv("sha256_manifest.txt", make_manifest())

    log_path = LOG_DIR / f"s1_4_step0r1_rrt_edge_case_closure_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"
    log_path.write_text(
        json.dumps(
            {
                "phase": "S1.4 Step0r1 RRT edge-case closure",
                "created_at_utc": datetime.now(timezone.utc).isoformat(),
                "decision": gate.loc[0, "decision"],
                "summary": summary.to_dict(orient="records")[0],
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

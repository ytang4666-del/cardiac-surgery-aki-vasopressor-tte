#!/usr/bin/env python3
"""S1.4 Step 0 MIMIC eligibility re-audit gate.

This phase does not fit IPCW and does not estimate treatment effects. It only
recomputes the remaining MIMIC pre-T0 eligibility guardrails requested before
unlocking reduced-common IPCW preflight.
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
from s1_3_canonical_assignment_contract import (
    LOG_DIR,
    OUT as S13R1_OUT,
    REVIEW_DIR,
    ROOT,
    mimic_psql_csv,
)


OUT = ROOT / "outputs" / "phaseS1_4_step0_mimic_eligibility_gate"
PACKAGE_NAME = "csa_aki_deresus_s1_4_step0_mimic_eligibility_gate_20260927"
S13R1_ZIP = ROOT / "outputs" / "csa_aki_deresus_s1_3r1_terminal_truncation_repair_20260927.zip"


def log(msg: str) -> None:
    print(f"[S1.4-Step0] {msg}", flush=True)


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


def mimic_pre_t0_trial_audit() -> pd.DataFrame:
    """Recompute MIMIC trial-level pre-T0 SCr stage2+ and active CRRT/RRT."""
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
    scr AS (
        SELECT
            d.trial_id,
            count(s.*)::bigint AS scr_records_at_or_before_t0,
            max(s.charttime) AS last_scr_time_at_or_before_t0,
            count(*) FILTER (
                WHERE
                    coalesce(s.fixed_reference_stage, 0) >= 2
                    OR (s.baseline_scr > 0 AND s.scr / s.baseline_scr >= 2.0)
                    OR s.scr >= 4.0
            )::bigint AS full_scr_stage2plus_before_or_at_t0_n,
            min(s.charttime) FILTER (
                WHERE
                    coalesce(s.fixed_reference_stage, 0) >= 2
                    OR (s.baseline_scr > 0 AND s.scr / s.baseline_scr >= 2.0)
                    OR s.scr >= 4.0
            ) AS first_full_scr_stage2plus_before_or_at_t0
        FROM decisions d
        LEFT JOIN work.csa_vaso_tte_scr_sequence s
          ON s.stay_id = d.stay_id
         AND s.charttime <= d.decision_time
        GROUP BY d.trial_id
    ),
    crrt AS (
        SELECT
            d.trial_id,
            count(c.*)::bigint AS active_crrt_before_or_at_t0_n,
            min(c.charttime) AS first_active_crrt_before_or_at_t0
        FROM decisions d
        LEFT JOIN mimiciv_derived.crrt c
          ON c.stay_id = d.stay_id
         AND c.charttime <= d.decision_time
         AND (
            coalesce(c.system_active, 0) = 1
            OR c.blood_flow IS NOT NULL
            OR c.dialysate_rate IS NOT NULL
            OR c.prefilter_replacement_rate IS NOT NULL
            OR c.postfilter_replacement_rate IS NOT NULL
            OR c.replacement_rate IS NOT NULL
            OR c.hourly_patient_fluid_removal IS NOT NULL
         )
        GROUP BY d.trial_id
    ),
    rrt AS (
        SELECT
            d.trial_id,
            count(*) FILTER (WHERE coalesce(r.dialysis_active, 0) = 1)::bigint AS active_rrt_before_or_at_t0_n,
            count(*) FILTER (WHERE coalesce(r.dialysis_present, 0) = 1)::bigint AS present_rrt_before_or_at_t0_n,
            min(r.charttime) FILTER (WHERE coalesce(r.dialysis_active, 0) = 1) AS first_active_rrt_before_or_at_t0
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
        coalesce(scr.scr_records_at_or_before_t0, 0)::bigint AS scr_records_at_or_before_t0,
        scr.last_scr_time_at_or_before_t0,
        coalesce(scr.full_scr_stage2plus_before_or_at_t0_n, 0)::bigint AS full_scr_stage2plus_before_or_at_t0_n,
        scr.first_full_scr_stage2plus_before_or_at_t0,
        CASE WHEN coalesce(scr.full_scr_stage2plus_before_or_at_t0_n, 0) > 0 THEN 1 ELSE 0 END AS full_scr_stage2plus_before_or_at_t0,
        coalesce(crrt.active_crrt_before_or_at_t0_n, 0)::bigint AS active_crrt_before_or_at_t0_n,
        crrt.first_active_crrt_before_or_at_t0,
        CASE WHEN coalesce(crrt.active_crrt_before_or_at_t0_n, 0) > 0 THEN 1 ELSE 0 END AS active_crrt_before_or_at_t0,
        coalesce(rrt.active_rrt_before_or_at_t0_n, 0)::bigint AS active_rrt_before_or_at_t0_n,
        coalesce(rrt.present_rrt_before_or_at_t0_n, 0)::bigint AS present_rrt_before_or_at_t0_n,
        rrt.first_active_rrt_before_or_at_t0,
        CASE
            WHEN coalesce(rrt.active_rrt_before_or_at_t0_n, 0) > 0
              OR coalesce(crrt.active_crrt_before_or_at_t0_n, 0) > 0
            THEN 1 ELSE 0
        END AS active_any_rrt_before_or_at_t0
    FROM decisions d
    LEFT JOIN scr ON scr.trial_id = d.trial_id
    LEFT JOIN crrt ON crrt.trial_id = d.trial_id
    LEFT JOIN rrt ON rrt.trial_id = d.trial_id
    ORDER BY d.trial_id
    """
    return mimic_psql_csv(query)


def guardrail_summary(audit: pd.DataFrame) -> pd.DataFrame:
    violation = (
        audit["full_scr_stage2plus_before_or_at_t0"].eq(1)
        | audit["active_crrt_before_or_at_t0"].eq(1)
        | audit["active_any_rrt_before_or_at_t0"].eq(1)
    )
    return pd.DataFrame(
        [
            {
                "database": "MIMIC",
                "total_mimic_trials": int(len(audit)),
                "total_mimic_patients": int(audit["subject_id"].nunique()),
                "full_scr_stage2plus_before_or_at_t0_trials": int(audit["full_scr_stage2plus_before_or_at_t0"].sum()),
                "full_scr_stage2plus_before_or_at_t0_patients": int(audit.loc[audit["full_scr_stage2plus_before_or_at_t0"].eq(1), "subject_id"].nunique()),
                "active_crrt_before_or_at_t0_trials": int(audit["active_crrt_before_or_at_t0"].sum()),
                "active_crrt_before_or_at_t0_patients": int(audit.loc[audit["active_crrt_before_or_at_t0"].eq(1), "subject_id"].nunique()),
                "active_any_rrt_before_or_at_t0_trials": int(audit["active_any_rrt_before_or_at_t0"].sum()),
                "active_any_rrt_before_or_at_t0_patients": int(audit.loc[audit["active_any_rrt_before_or_at_t0"].eq(1), "subject_id"].nunique()),
                "any_pre_t0_eligibility_violation_trials": int(violation.sum()),
                "any_pre_t0_eligibility_violation_patients": int(audit.loc[violation, "subject_id"].nunique()),
                "status": "PASS" if int(violation.sum()) == 0 else "BLOCKED_REBUILD_REQUIRED",
            }
        ]
    )


def dependency_concordance(audit: pd.DataFrame) -> pd.DataFrame:
    s13 = pd.read_csv(S13R1_OUT / "S13_16_clone_outcome_dataset.csv")
    s13_mimic_trials = set(s13.loc[s13["database"].eq("MIMIC"), "trial_id"].astype(str).unique())
    audit_trials = set(audit["trial_id"].astype(str).unique())
    return pd.DataFrame(
        [
            {
                "check": "mimic_trial_ids_match_s13r1",
                "pass": int(s13_mimic_trials == audit_trials),
                "s13r1_trials": int(len(s13_mimic_trials)),
                "step0_trials": int(len(audit_trials)),
                "missing_from_step0": int(len(s13_mimic_trials - audit_trials)),
                "extra_in_step0": int(len(audit_trials - s13_mimic_trials)),
            },
            {
                "check": "s13r1_dependency_present",
                "pass": int((S13R1_OUT / "S13_16_clone_outcome_dataset.csv").exists()),
                "s13r1_trials": int(len(s13_mimic_trials)),
                "step0_trials": int(len(audit_trials)),
                "missing_from_step0": 0,
                "extra_in_step0": 0,
            },
        ]
    )


def gate_decision(summary: pd.DataFrame, dep: pd.DataFrame) -> pd.DataFrame:
    ok = (
        int(summary.loc[0, "any_pre_t0_eligibility_violation_trials"]) == 0
        and dep.loc[dep["check"].eq("mimic_trial_ids_match_s13r1"), "pass"].iloc[0] == 1
    )
    return pd.DataFrame(
        [
            {
                "phase": "S1.4 Step 0",
                "decision": "S1_4_STEP0_PASS" if ok else "S1_4_STEP0_BLOCKED",
                "unlock_next_phase": "S1.4 reduced-common IPCW preflight" if ok else "NO - rebuild after exclusions first",
                "effect_estimation_allowed": "NO",
                "ipcw_allowed_next": "YES" if ok else "NO",
                "reason": "MIMIC full-SCr pre-T0 stage2+ and active pre-T0 CRRT/RRT violations are zero." if ok else "One or more MIMIC eligibility guardrails failed.",
            }
        ]
    )


def no_effect_audit() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "check": "rd_rr_pvalue_cif_or_bootstrap_run",
                "pass": 1,
                "detail": "No RD, RR, CIF, p value, bootstrap, or A/B treatment-effect estimate is calculated in S1.4 Step 0.",
            },
            {
                "check": "ipcw_model_run",
                "pass": 1,
                "detail": "No IPCW model is fit in S1.4 Step 0; this is only the eligibility re-audit gate.",
            },
        ]
    )


def source_lock_ledger() -> pd.DataFrame:
    rows = [
        {
            "component": "MIMIC S1.3r1 canonical assignment dependency",
            "source": str(S13R1_ZIP),
            "status": "sealed_dependency",
            "sha256": sha256_file(S13R1_ZIP) if S13R1_ZIP.exists() else "",
        },
        {
            "component": "MIMIC H0 pressor-only bridge dependency",
            "source": str(MIMIC_H0_ZIP),
            "status": "sealed_dependency",
            "sha256": sha256_file(MIMIC_H0_ZIP) if MIMIC_H0_ZIP.exists() else "",
        },
        {
            "component": "full SCr pre-T0 stage2+ guardrail",
            "source": "work.csa_vaso_tte_scr_sequence",
            "status": "computed_in_step0",
            "sha256": "",
        },
        {
            "component": "pre-T0 active CRRT guardrail",
            "source": "mimiciv_derived.crrt",
            "status": "computed_in_step0",
            "sha256": "",
        },
        {
            "component": "pre-T0 active any-RRT guardrail",
            "source": "mimiciv_derived.rrt",
            "status": "computed_in_step0",
            "sha256": "",
        },
    ]
    return pd.DataFrame(rows)


def version_passport() -> pd.DataFrame:
    try:
        pg_version = mimic_psql_csv("SELECT version() AS version")["version"].iloc[0]
    except Exception as exc:  # pragma: no cover - defensive metadata only
        pg_version = f"unavailable: {exc}"
    return pd.DataFrame(
        [
            {"key": "phase", "value": "S1.4 Step 0 MIMIC eligibility re-audit gate"},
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
    return f"""# S1.4 Step 0 MIMIC Eligibility Re-audit Gate

Decision: **{decision}**

This package performs only the remaining MIMIC eligibility verification before
reduced-common IPCW preflight. It does not estimate A/B effects and does not fit
IPCW models.

## Guardrails

- MIMIC trials audited: {int(row['total_mimic_trials'])}
- MIMIC patients audited: {int(row['total_mimic_patients'])}
- Full-SCr stage >=2 before or at T0: {int(row['full_scr_stage2plus_before_or_at_t0_trials'])} trials
- Active CRRT before or at T0: {int(row['active_crrt_before_or_at_t0_trials'])} trials
- Active any RRT before or at T0: {int(row['active_any_rrt_before_or_at_t0_trials'])} trials
- Any pre-T0 eligibility violation: {int(row['any_pre_t0_eligibility_violation_trials'])} trials

If all violation counts are zero, S1.3 causal specification can be considered
sealed and the next phase may be S1.4 reduced-common IPCW preflight.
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
        ROOT / "src" / "s1_4_step0_mimic_eligibility_gate.py",
        ROOT / "src" / "run_s1_4_step0_mimic_eligibility_gate.sh",
        ROOT / "src" / "s1_3_canonical_assignment_contract.py",
        ROOT / "src" / "s1_2_outcome_assignment_repair.py",
        ROOT / "src" / "s0_2_harmonized_pressor_gate.py",
        ROOT / "src" / "s0_feasibility.py",
        ROOT / "tests" / "test_s1_4_step0_mimic_eligibility_gate.py",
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

    log("recompute MIMIC pre-T0 SCr stage2+ and active CRRT/RRT guardrails")
    audit = mimic_pre_t0_trial_audit()
    summary = guardrail_summary(audit)
    dep = dependency_concordance(audit)
    gate = gate_decision(summary, dep)

    write_csv("S14_00_mimic_preT0_trial_audit.csv", audit)
    write_csv("S14_00_mimic_preT0_eligibility_guardrail.csv", summary)
    write_csv("S14_00_dependency_concordance.csv", dep)
    write_csv("S14_00_gate_decision.csv", gate)
    write_csv("S14_00_no_effect_estimation_audit.csv", no_effect_audit())
    write_csv("source_lock_ledger.csv", source_lock_ledger())
    write_csv("version_passport.csv", version_passport())
    (OUT / "README.md").write_text(readme_text(summary, gate), encoding="utf-8")
    write_csv("sha256_manifest.txt", make_manifest())
    log_path = LOG_DIR / f"s1_4_step0_mimic_eligibility_gate_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.log"
    log_path.write_text(
        json.dumps(
            {
                "phase": "S1.4 Step 0 MIMIC eligibility re-audit gate",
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

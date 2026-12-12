# Early vasopressor de-intensification after cardiac surgery-associated AKI

Source-only archive prepared 8 December 2026 for R1-M5 and R2-M14. The archive contains source and execution notes. Dataset access is obtained individually through PhysioNet. Restricted inputs, patient-level data and derivatives, credentials, training certificates and internal session logs remain in their authorized environments.

## Locate the journal comparators

Download and extract Additional file 2 (Reproducibility code and aggregate
outputs) outside this source checkout. Replace `/path/to/journal_attachment`
in the commands below with the absolute path to the extracted directory
containing `revision_aggregate/`. The comparator files are archived aggregate
estimates from the corresponding patient-cluster draws. Work in the authorised
local environment described below and use the corresponding frozen inputs.

## Reproduce V10 from authorized frozen inputs

Python 3.9.6 and the pinned libraries were used in the original replay. Use an authorized local environment and point to the frozen S13 and S14 directories. The entry point checks the SHA-256 of the six analysis inputs, then emits aggregate estimates. The loader also requires S14r3_16_empirical_lagged_neq_positivity.csv in the weights directory. Set `--draws 1000` for the complete original patient-cluster replay or use `--draws 3` for a short execution check.

```sh
python -m pip install -r requirements.txt
python run_frozen_estimator_portable.py \
  --estimator-dir source/historical/sicdb/src \
  --terminal-dir /path/to/authorized/S13 \
  --weights-dir /path/to/authorized/S14 \
  --output-dir /path/to/authorized/outputs/results_v10 \
  --draws 3
```

The existing synthetic tests exercise competing-event classification and probability closure.

```sh
PYTHONPATH=source/historical/sicdb/src python -m pytest -q \
  source/historical/sicdb/tests/test_s2r2_competing_risk_repair.py \
  -k 'terminal_reason or weighted_aj'
```

## Verify the SICdb source-to-assignment step

Use individually approved SICdb 1.0.8 release files and the frozen S13 comparison directory. This entry point checks source hashes and rebuilds the original clones and panel in memory. It also tests the corrected hospital-day-end clock against the frozen first-event contract. The entry point prints only aggregate validation counts.

```sh
python replay_sicdb_raw.py \
  --raw-dir /path/to/authorized/sicDB-1.0.8 \
  --frozen-terminal-dir /path/to/authorized/S13
```

## Source map and coverage

| Step | Code location | Reproduction status |
| --- | --- | --- |
| MIMIC-IV 3.1 cohort, phenotype, rescue and clone preparation | `source/historical/mimic/sql/`, in phase order 56, 57, 70, 91, 92, with matching Python bridges | Historical PostgreSQL and MIMIC-code concept schemas required. Targeted phenotype, timing and covariate checks used MIMIC-IV 3.1 views queried in DuckDB. A full raw-to-frozen reconstruction has not been verified. |
| SICdb eligibility and strategy rules | `source/historical/sicdb/src/s0_feasibility.py`, `s0_2_harmonized_pressor_gate.py`, `s1_exact_clone_censor.py`, `s1_2_outcome_assignment_repair.py` | Source-to-canonical clone and assignment replay verified against S13. |
| Harmonised outcomes and IPCW | `s1_3_canonical_assignment_contract.py`, `s1_4r3_final_ipcw_seal.py` and earlier model dependencies in the same directory | Original method and stage dependencies archived. |
| Aalen–Johansen and patient-cluster bootstrap | `s2_frozen_effect_estimation.py` with the root replay entry point above | Frozen point estimates and the original 1,000 per-database replicates have been reconciled in the internal evidence audit. |
| Revision diagnostics and paired sensitivity | `source/revision/`, `source/recovery/` and `source/second_audit/` | Author-side scripts rely on the as-run project structure, frozen inputs and the local DuckDB catalogue. They are included for provenance. Example paths in historical source represent locations to map in an authorized environment. The focused entry point uses the joint and perioperative point tables provided in the separate evidence package. |

The MIMIC cross-database event build reads `work.cs_scai_v1_ecmo` and `work.csa_aki_deresus_h0_major_rescue_events`. SQL 91 includes the latter table's historical build, but that build and the upstream ECMO inputs have yet to be re-established and validated in an equivalent PostgreSQL concept environment. The journal attachment provides the source and aggregate audit materials.


## Upstream SQL and historical scripts

[MIMIC-IV SQL dependencies](MIMIC_IV_SQL_Dependencies.md) lists the run order,
the upstream tables and the status of their reconstruction. The parent
directory of the requested frozen-estimator output must already exist
outside the source tree. Historical main programs under source/historical
may write restricted analysis intermediates. Run them only in a separate,
authorised working copy whose outputs and logs stay outside this checkout.

## SICdb eligibility clock verification

The historical screening script compares ICU-relative decision time with
TimeOfStay measured from MetaVision entry. audit_sicdb_eligibility.py uses
the same historical builders twice and supplies TimeOfStay minus ICUOffset
to the corrected run. The strict requirement to occur before case closing
excludes decisions exactly at closure. The comparison uses the full eligible
decision keys and the frozen S13 reference in memory and emits aggregate
counts only. This is a targeted verification entry point. replay_sicdb_raw.py
separately verifies day-end hospital discharge handling for the frozen cohort.

```sh
python audit_sicdb_eligibility.py \
  --raw-dir /path/to/authorized/sicDB-1.0.8 \
  --frozen-terminal-dir /path/to/authorized/S13
```


## 11 December same-decision lactate trend

With the authorised input configuration for the earlier recovery analyses, run:

    python source/scientific_closeout/run_lactate_trend.py --output /path/to/authorised/aggregates --focused-draws "/path/to/journal_attachment/revision_aggregate/audit_followup/aggregate/focused_cluster_replicates_aggregate.csv"

This audit uses the original patient draws and verifies three paired comparator
replicates. It reports the specimen and result-entry clocks and adds one
pre-assessment lactate trajectory term on the result-available sample.
The comparison and diagnostics are under revision_aggregate/scientific_closeout.


## 12 December reviewer follow-up audits

The renal component audit partitions each existing weighted first renal event
under the V10 risk sets. The coverage audit reads the previously authorised
MIMIC-IV 3.1 source and the archived echocardiography linkage and writes
aggregate counts. The echo audit requires the original validated local linkage
file under the MIMIC project output tree.

    python source/reviewer_followup/audit_renal_components.py --output /path/to/authorised/renal_components.csv
    python source/reviewer_followup/audit_covariate_coverage.py --output /path/to/authorised/recovery_coverage.csv

The aggregate evidence is under revision_aggregate/reviewer_followup.


## Additional recovery adjustment and six-hour support

Configure the same authorised MIMIC-IV catalogue and frozen inputs as for
the lactate analysis. The policy screen also uses SICdb 1.0.8 pressor
intervals and the S12 eligible-decision file. Run:

    python source/substantive_followup/run_recovery_proxies.py --output /path/to/authorised/aggregates --comparator "/path/to/journal_attachment/revision_aggregate/scientific_closeout/lactate_trend_cluster_draws_aggregate.csv"
    python source/substantive_followup/audit_six_hour_support.py --output /path/to/authorised/six_hour_policy_support_aggregate.csv

The new paired model refits IPCW on the result-available decisions and
produces aggregate effect, coverage, weight and balance diagnostics. The
support screen generates outcome-free summaries of observed dose
compatibility. The journal supplement supplies the aggregate comparator
and evidence under revision_aggregate.


## Follow-up of unresolved reviewer questions

Use the documented authorised local release paths and frozen intermediates.
The shared patient-draw comparators are in the journal supplement.

    python source/remaining_questions/run_bleeding_sensitivity.py --output /path/to/authorised/aggregates --comparator "/path/to/journal_attachment/revision_aggregate/substantive_followup/recovery_proxy_draws_aggregate.csv"
    python source/remaining_questions/run_timing_refits.py --output /path/to/authorised/aggregates --comparator "/path/to/journal_attachment/revision_aggregate/audit_followup/aggregate/focused_cluster_replicates_aggregate.csv"
    python source/remaining_questions/audit_pacu_and_discharge.py --output /path/to/authorised/aggregates
    python source/remaining_questions/audit_safety_source.py --output /path/to/authorised/safety_aggregate.csv
    python source/remaining_questions/audit_ecmo_source.py --output /path/to/authorised/ecmo_aggregate.csv

The output tables contain only summary estimates and counts. The discharge
scenarios are conditional on specified hypothetical fractions. The safety
source audit checks a defined component of the historical MIMIC-IV build.
The ECMO check reports independent timestamped ICU records and admission
billing dates without substituting them into the frozen estimator.

## Revision entry points

The revision scripts under `source/revision/`, `source/recovery/`,
`source/second_audit/` and `source/followup/` assume the corresponding as-run
intermediate outputs. Where supported, set `PERIOP_MIMIC_PROJECT` and
`PERIOP_SICDB_PROJECT` to the authorised local analysis roots,
`PERIOP_MIMIC_CATALOG_ROOT` to the documented DuckDB catalogue, and
`PERIOP_SICDB_RAW` to the approved SICdb 1.0.8 release. Historical paths in the
SICdb lock ledger must resolve to byte-identical frozen files. The focused
bootstrap also requires the point tables from the journal supplement. Map any
remaining example paths in an authorised working copy before a row-level replay.

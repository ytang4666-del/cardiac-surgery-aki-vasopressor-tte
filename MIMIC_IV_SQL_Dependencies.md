# MIMIC-IV 3.1 SQL dependencies

**Run the historical SQL only in an isolated, authorised PostgreSQL working
database.** SQL 57 executes `DROP TABLE IF EXISTS work.…` before rebuilding
its tables. It stops on an SQL error. Earlier successful statements can
already have committed. Check the connection and `work` schema before
execution.

The archive preserves the original psql scripts and stage logic.

| File | Role and immediate prerequisites |
| --- | --- |
| `56_csa_vaso_tte_v3_1_preccw_gate.sql` | Builds cohort, creatinine phenotype and early-decision source work tables, including `work.csa_vaso_tte_outcomes` and `work.csa_vaso_tte_pressor_trajectory_patient_audit`. Requires the MIMIC-IV 3.1 hospital and ICU schemas and the derived `norepinephrine_equivalent_dose`, `rrt` and `vitalsign` concepts. |
| `57_csa_vaso_tte_phase1a_hourly_panel.sql` | Run after SQL 56. Uses its outcome and pressor-trajectory tables, ICU `inputevents` and `d_items`, and derived `vasoactive_agent`, `ventilation`, `norepinephrine_equivalent_dose`, `urine_output` and `vitalsign`. Creates `work.csa_vaso_tte_phase1a_vasoactive_intervals` and `work.csa_vaso_tte_phase1a_ventilation_intervals`, both consumed by SQL 92. |
| `70_csa_aki_deresus_phase0_5_r3_final_rescue_timing.sql` | Uses the pre-CCW source tables and mapped ICU medication, observation and procedure events to construct the rescue and decision-history branch. |
| `91_csa_aki_deresus_mimic_h0_pressor_bridge.sql` | Uses the aligned decision-history and rescue work tables, clips treatment and follow-up to the common outcome rules, and includes historical creation of `work.csa_aki_deresus_h0_major_rescue_events`. |
| `92_csa_aki_deresus_mimic_h0_ipcw_preflight.sql` | Run after the bridge and both interval tables from SQL 57 are available. Uses the derived `vitalsign` and `urine_output` concepts and ICU inputs to assemble the time-varying preflight panel. |

Execution order for the archived stages is **56 → 57 → 70 → 91 → 92** once
their source concepts and ancillary inputs are available. SQL 57 is the
archived dependency source. Equivalence of a newly rebuilt historical
PostgreSQL environment remains unverified. In particular, the provenance and
re-creation of the ancillary `work.cs_scai_v1_ecmo` input remains unresolved.
The R1 drainage audit reproduced the original five-channel SQL 70 threshold
clock for every frozen decision from the authorised MIMIC-IV 3.1 output view.
The accompanying ECMO source audit checks independently available ICU procedure
and circuit-flow records and hospital billing dates for the same decisions.
The historical ECMO table and its derivation are required for exact reconstruction.
The exact historical derived-concept environment has not been
sealed in this archive. The validated frozen-input replay is documented
separately.

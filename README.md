# Early vasopressor de-intensification after cardiac surgery-associated AKI

Study-specific Python and SQL for the sequential target-trial emulation prepared for
*Perioperative Medicine*. This release contains source, synthetic unit tests,
dependency pins and execution notes. The release identifier is `r1-v10-final-docs`. This documentation update retains the analysis source from `r1-v10-final`.

## Data access

The analyses use [MIMIC-IV 3.1](https://physionet.org/content/mimiciv/3.1/) and
[SICdb 1.0.8](https://physionet.org/content/sicdb/1.0.8/). Request access directly
from PhysioNet and work in an environment permitted by the respective data use
agreement. This repository does not distribute database extracts, analytic panels,
patient-level derivatives, resamples or result tables. Keep authorised inputs and
any generated outputs outside the repository.

## Installation and tests

Use Python 3.9 in a virtual environment outside the checkout.

```sh
python -m venv ../perio-vaso-env
. ../perio-vaso-env/bin/activate
python -m pip install -r requirements.txt -r requirements-revision.txt
python -m pytest -q
python source/followup/run_additional_effects.py --check-imports
```

The public tests use synthetic inputs or import modules. The historical
output check is marked `integration` and skips when the authorised S2r2
output path is unset. To run it against the original files, set
`PERIOP_SICDB_HISTORICAL_OUTPUTS` to their directory outside this checkout
and run `python -m pytest -m integration -q`.

## Entry points

- `audit_sicdb_eligibility.py` compares eligible decisions before and after
  aligning the case-closure clock. `replay_sicdb_raw.py` checks day-end
  discharge, first events and the assignment panel against frozen S13.
- `run_frozen_estimator_portable.py` checks the frozen inputs for both
  databases and writes aggregate outputs to an external working directory.
- The files under `source/historical/` preserve the as-run logic, including
  the original SICdb clock comparisons. Use the replay entry points above
  for the corrected checks.
- **SQL 57 drops and rebuilds tables in `work`.** Run it only in an isolated,
  authorised PostgreSQL working database. Review the [SQL dependencies](MIMIC_IV_SQL_Dependencies.md)
  before running the historical stages.

See [Execution and
reproducibility](README_Code_Archive.md) for the exact commands, input directories
and dependencies for the restricted-data replays. Extract Additional file 2 from the journal submission or article to a separate directory for the archived aggregate comparators used by the paired sensitivity commands.

## What can be reproduced

| Stage | Verified scope and inputs |
| --- | --- |
| Original estimates and patient-cluster bootstrap | Verified in the study environment from the matching frozen terminal and IPCW inputs for both databases. The portable estimator checks the input hashes. Those intermediates are restricted and are required for this replay. |
| SICdb source-to-assignment | The eligibility-clock audit compares the historical and corrected membership against S13. The discharge replay compares the first-event and canonical assignment contract. Both require the authorised SICdb 1.0.8 release and matching frozen comparison directory. |
| MIMIC-IV source-to-frozen inputs | Targeted phenotype, timing and covariate checks used authorised MIMIC-IV 3.1 views. SQL 57 restores the source definitions for the vasoactive and ventilation interval prerequisites of SQL 92. A complete raw-to-frozen replay remains unverified. See [MIMIC-IV SQL dependencies](MIMIC_IV_SQL_Dependencies.md). |
| Revision sensitivity and diagnostic analyses | The code documents the as-run methods. Replays require the matching local catalogues, frozen outputs and project layout described in the execution notes. |
| Numerical audit of reported summaries | The aggregate-output audit runs against the original and revision aggregate files in the separate journal supplement. Those files are outside the scope of this source release. |

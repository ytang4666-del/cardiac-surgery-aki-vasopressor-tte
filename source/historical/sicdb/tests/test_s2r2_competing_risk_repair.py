from os import environ
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import s2_frozen_effect_estimation as s2


def test_terminal_reason_canonicalization_includes_competing_suffixes():
    assert s2.canonical_event_cause("renal_progression") == "renal"
    assert s2.canonical_event_cause("death") == "death"
    assert s2.canonical_event_cause("death_competing") == "death"
    assert s2.canonical_event_cause("alive_discharge") == "alive_discharge"
    assert s2.canonical_event_cause("alive_discharge_competing") == "alive_discharge"
    assert s2.canonical_event_cause("administrative_end") == "none"
    assert s2.canonical_event_cause("artificial_censor") == "censor"


def test_weighted_aj_tracks_competing_cifs_and_closes_probability():
    segments = pd.DataFrame(
        [
            {
                "database": "toy",
                "trial_id": "1",
                "clone_id": "renal",
                "strategy": s2.STRATEGY_A,
                "start": 0.0,
                "end": 1.0,
                "event_cause": "renal",
                "weight": 1.0,
            },
            {
                "database": "toy",
                "trial_id": "2",
                "clone_id": "death",
                "strategy": s2.STRATEGY_A,
                "start": 0.0,
                "end": 2.0,
                "event_cause": "death",
                "weight": 1.0,
            },
            {
                "database": "toy",
                "trial_id": "3",
                "clone_id": "discharge",
                "strategy": s2.STRATEGY_A,
                "start": 0.0,
                "end": 3.0,
                "event_cause": "alive_discharge",
                "weight": 1.0,
            },
            {
                "database": "toy",
                "trial_id": "4",
                "clone_id": "administrative",
                "strategy": s2.STRATEGY_A,
                "start": 0.0,
                "end": 4.0,
                "event_cause": "none",
                "weight": 1.0,
            },
        ]
    )
    risk, curve = s2.weighted_aj(segments, s2.STRATEGY_A, horizon=4.0)
    final = curve.sort_values("time_hours").iloc[-1]
    assert np.isclose(risk, 0.25)
    assert final["renal_cif"] > 0
    assert final["death_cif"] > 0
    assert final["alive_discharge_cif"] > 0
    total = final["renal_cif"] + final["death_cif"] + final["alive_discharge_cif"] + final["survival"]
    assert np.isclose(total, 1.0)


@pytest.mark.integration
def test_s2r2_outputs_have_competing_events_and_probability_closure():
    configured = environ.get("PERIOP_SICDB_HISTORICAL_OUTPUTS")
    if not configured:
        pytest.skip("Set PERIOP_SICDB_HISTORICAL_OUTPUTS to the authorised as-run S2r2 output directory.")
    output = Path(configured).resolve(strict=True)
    if output.is_relative_to(Path(__file__).resolve().parents[4]):
        pytest.fail("Use an authorised historical output directory outside this checkout.")
    required = [
        "S2r2_01_primary_effect_estimates.csv",
        "S2r2_02_cluster_bootstrap_summary.csv",
        "S2r2_03_cluster_bootstrap_replicates.csv",
        "S2r2_11_weighted_cif_curve.csv",
        "S2r2_13_competing_event_cause_reconciliation.csv",
        "S2r2_14_aj_probability_closure_audit.csv",
        "sha256_manifest.txt",
    ]
    for name in required:
        assert (output / name).is_file(), name

    curve = pd.read_csv(output / "S2r2_11_weighted_cif_curve.csv")
    assert {"death_cif", "alive_discharge_cif", "total_probability"}.issubset(curve.columns)
    assert curve["death_weight"].sum() > 0
    assert curve["alive_discharge_weight"].sum() > 0

    closure = pd.read_csv(output / "S2r2_14_aj_probability_closure_audit.csv")
    assert closure["max_abs_closure_error"].max() < 1e-8
    assert closure["pass"].all()

    recon = pd.read_csv(output / "S2r2_13_competing_event_cause_reconciliation.csv")
    assert recon["source_death_competing_clones"].sum() > 0
    assert recon["source_alive_discharge_competing_clones"].sum() > 0
    assert recon["aj_death_weight_sum"].sum() > 0
    assert recon["aj_alive_discharge_weight_sum"].sum() > 0

    summary = pd.read_csv(output / "S2r2_02_cluster_bootstrap_summary.csv")
    primary = summary[(summary["analysis"].eq("primary")) & (summary["estimand"].eq("RD"))]
    assert primary.groupby("database")["valid_replicates"].first().to_dict() == {"MIMIC": 1000, "SICdb": 1000}

"""Bind the useful-output contract to its literal oracle and complete ledgers."""

import hashlib
import json
import os
from pathlib import Path

import pytest

from ..chemistry_qpe.future_demo import _fingerprint, controlled_base

ROOT = Path(__file__).resolve().parents[2]
FOLDER = Path(
    os.environ.get(
        "GRAPH_FACTORY_FUTURE_RESULTS",
        ROOT / "resource_estimates/chemistry_qpe/future-demo-results",
    )
).resolve()


def read(name):
    return json.loads((FOLDER / name).read_text(encoding="utf-8"))


def test_future_demo_hashes_and_full_oracle_match_current_inputs():
    manifest = read("manifest.json")
    for relative, expected in manifest["source_sha256"].items():
        assert hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() == expected
    for relative, expected in manifest["sha256"].items():
        assert hashlib.sha256((FOLDER / relative).read_bytes()).hexdigest() == expected
    oracle = read("controlled-U.json")
    circuit = controlled_base()
    assert oracle["width"] == 13
    assert oracle["instruction_sha256"] == _fingerprint(circuit)
    assert len(oracle["rotations"]) == len(circuit.rotations) == 10048


def test_full_future_program_meets_its_accuracy_and_executed_work_contract():
    accuracy = read("accuracy.json")
    canonical = accuracy["canonical_configuration"]
    assert canonical["phase_bits"] == 15
    assert canonical["minimum_odd_repetitions_at_most_999"] == 5
    assert canonical["total_controlled_U_calls"] == 163835
    assert canonical["one_grid_plus_systematic_within_tolerance"]
    assert canonical["success_lower_bound_with_allocated_nonideal_budget"] >= 0.99
    assert not accuracy["algorithm_uses_FCI_energy_for_decoding"]
    schedule = read("schedule.json")
    calls = schedule["complete_program_controlled_U_calls"]
    assert schedule["complete_program_controlled_Pauli_rotations"] == 1646214080
    for scenario in schedule["results"].values():
        assert (
            scenario["on_demand"]["resident_physical_interface_ions"]
            == scenario["graph_factory"]["resident_physical_interface_ions"]
        )
        for route in ("on_demand", "graph_factory"):
            result = scenario[route]
            assert not result["algorithm_postselection"]
            assert result["complete_QPE_shots"] == 5
            work = result["expected_total_executed_work"]
            assert work["factory_window_flushes"] == calls
            assert work["phase_readout_channels"] == 75
            assert work["molecule_initial_reset_channels"] == 60
            assert work["executed_adaptive_Rz_updates"] < 5 * 14
            trials = scenario["complete_window_trials"]
            expected = sum(
                calls * row[route]["window"]["executed_work_all_attempts"]["optical_attempts"]
                for row in trials
            ) / len(trials)
            assert work["optical_attempts"] == pytest.approx(expected)
            assert result["space_ledger"]["active_data_and_algorithm_ancillas"] == 13
            assert result["expected_complete_program_seconds"] == pytest.approx(
                result["expected_live_data_source_wait_seconds"]
                + result["local_and_assembly_floor_seconds"]
            )
        before = scenario["on_demand"]["expected_complete_program_seconds"]
        after = scenario["graph_factory"]["expected_complete_program_seconds"]
        assert scenario["quantum_time_saving"]["ratio_of_means"] == pytest.approx(
            1 - after / before
        )

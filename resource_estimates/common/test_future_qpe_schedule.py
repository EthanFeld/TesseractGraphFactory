"""Live-input preservation and executed-work checks for the full QPE schedule."""

import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

import pytest

from ..chemistry_qpe.future_demo import (
    GROUPS,
    controlled_base,
    protocol_overhead,
    run_window,
    schedule_profile,
)
from .circuit import Circuit
from .model import IonProfile


def _window_circuit():
    circuit = Circuit(13).rz(12, 0.19)
    for _ in range(20):
        circuit.pauli("ZIIXIIIIIIIII", 0.3)
        circuit.pauli("IIIIIIXIIYIII", -0.4)
    return circuit


def test_controlled_base_preserves_the_zero_control_branch_and_removes_scalar_offset():
    circuit = controlled_base()
    assert circuit.width == 13
    assert circuit.rotations and len(circuit.rotations) % 2 == 0
    assert sorted(q for group in GROUPS for q in group) == list(range(13))
    for first, second in zip(circuit.rotations[::2], circuit.rotations[1::2], strict=True):
        assert len(first.word) == len(second.word) == 13
        assert first.word[:-1] == second.word[:-1]
        assert any(letter != "I" for letter in first.word[:-1])
        assert first.word[-1] == "I" and second.word[-1] == "Z"
        assert first.theta == -second.theta


def test_controlled_base_has_the_pinned_hamiltonian_generator_and_full_evolution_time():
    data = Path(__file__).with_name("data")
    hamiltonian = json.loads((data / "lih-pauli-hamiltonian.json").read_text())
    reference = json.loads((data / "lih-qpe-program-v1.json").read_text())
    expected = {
        term["pauli_q0_first"]: reference["tau_inverse_Ha"] * term["coefficient_Ha"]
        for term in hamiltonian["terms"]
        if any(letter != "I" for letter in term["pauli_q0_first"])
        and abs(Fraction(term["exact_dyadic_coefficient"])) >= Fraction(1, 10**12)
    }
    actual = defaultdict(float)
    for rotation in controlled_base().rotations:
        if rotation.word[-1] == "I":
            actual[rotation.word[:-1]] += rotation.theta
    assert len(expected) == 630
    assert dict(actual) == pytest.approx(expected, rel=1e-13, abs=1e-15)


@pytest.mark.parametrize("factory", [False, True])
def test_window_preserves_live_algorithm_input_and_conserves_every_bell_pair(factory):
    profile = replace(IonProfile(), modules=4, success_probability=1)
    result = run_window(_window_circuit(), profile, 29, factory=factory)
    work = result["executed_work_all_attempts"]
    assert result["live_algorithm_state_resets"] == 0
    assert result["algorithm_terminal_measurements"] == 0
    assert work.get("algorithm_input_reset_channels", 0) == 0
    assert work.get("final_algorithm_readout_channels", 0) == 0
    assert result["space_ledger"]["active_data_and_algorithm_ancillas"] == 13
    assert result["remote_rotations"] == 40
    assert work["consumed_Bell_pairs"] == 60
    assert result["seconds"] == pytest.approx(
        result["live_data_source_wait_seconds"] + result["local_and_assembly_seconds"]
    )
    assert work["accepted_Bell_pairs"] == (
        work["consumed_Bell_pairs"]
        + work.get("expired_Bell_pairs", 0)
        + work.get("unused_accepted_Bell_pairs", 0)
    )
    assert work["Ca_memory_resets"] >= 2 * work["raw_heralds"]
    assert work["optical_attempts"] >= work["raw_heralds"]
    ports = result["space_ledger"]["cat_Ca_workspace"]
    assert work["helper_initial_reset_channels"] == 2 * ports
    assert work["factory_window_flushes"] == 1
    assert work["factory_window_flush_reset_channels"] == (
        result["resident_physical_interface_ions"] - 13
    )
    assert result["factory_flush_seconds"] == profile.reset_ns / 1e9


@pytest.mark.parametrize("factory", [False, True])
def test_rejected_storage_transfers_remain_in_window_work_and_elapsed_time(factory):
    profile = replace(IonProfile(), modules=4, success_probability=1)
    perfect = run_window(_window_circuit(), profile, 13, factory=factory)
    rejected = run_window(
        _window_circuit(), replace(profile, transfer_acceptance=0.25), 13, factory=factory
    )
    work = rejected["executed_work_all_attempts"]
    assert work["rejected_storage_transfers"] > 0
    completed = work["accepted_Bell_pairs"] + work["rejected_storage_transfers"]
    assert work["raw_heralds"] >= completed
    assert work["storage_CX"] >= 4 * completed
    assert work["optical_attempts"] > work["consumed_Bell_pairs"]
    assert work.get("live_data_wait_DD_pi_pulses", 0) % 13 == 0
    assert rejected["seconds"] > perfect["seconds"]
    assert rejected["remote_rotations"] == perfect["remote_rotations"]


@pytest.mark.parametrize("factory", [False, True])
def test_failed_optical_attempts_charge_network_initialization_and_recooling(factory):
    profile = replace(IonProfile(), modules=4)
    result = run_window(_window_circuit(), profile, 29, factory=factory)
    work = result["executed_work_all_attempts"]
    assert work["optical_attempts"] > work["raw_heralds"]
    assert work["Sr_network_initializations"] == 2 * work["optical_attempts"]
    assert work["source_recooling_ns"] > 0
    assert work["live_data_wait_DD_pi_pulses"] > 0
    assert work["live_data_wait_DD_pi_pulses"] % 13 == 0


@pytest.mark.parametrize("factory", [False, True])
def test_window_init_and_flush_restore_odd_data_dd_parity(factory):
    profile = replace(
        IonProfile(), modules=4, success_probability=1, reset_ns=IonProfile().dd_ns + 1000
    )
    result = run_window(_window_circuit(), profile, 31, factory=factory)
    work = result["executed_work_all_attempts"]
    for phase in ("window_init", "flush"):
        assert work[f"live_data_{phase}_DD_pi_pulses"] == 13
        assert work[f"live_data_{phase}_DD_compensations"] == 13
    assert result["factory_flush_seconds"] == (profile.reset_ns + profile.one_ns) / 1e9
    assert result["seconds"] == pytest.approx(
        result["live_data_source_wait_seconds"] + result["local_and_assembly_seconds"]
    )


def test_protocol_feedback_charges_actual_nonzero_angle_probabilities():
    profile = replace(IonProfile(), modules=4)
    probabilities = [0, 0.25, 0.5, 0.75, 0.125]
    result = protocol_overhead(profile, 5, probabilities, resource_ions=55)
    zero_feedback = protocol_overhead(profile, 5, [0] * 5, resource_ions=55)
    work = result["executed_work"]
    assert work["executed_adaptive_Rz_updates"] == sum(probabilities)
    assert work["executed_adaptive_Rz_updates"] < 5 * 4 / 2
    assert result["seconds"] - zero_feedback["seconds"] == pytest.approx(
        sum(probabilities) * (profile.one_ns + profile.feedback_ns) / 1e9
    )
    assert work["molecule_initial_reset_channels"] == 12
    assert work["phase_ancilla_reset_channels"] == work["phase_readout_channels"] == 5
    assert work["final_molecule_discard_reset_channels"] == 12
    assert result["resident_ion_seconds"] == 55 * result["seconds"]


def test_full_program_counts_every_controlled_window_and_each_complete_qpe_shot():
    probabilities = [0, 0.25, 0.75]
    accuracy = {
        "canonical_configuration": {
            "phase_bits": 3,
            "minimum_odd_repetitions_at_most_999": 5,
            "total_controlled_U_calls": 5 * (2**3 - 1),
            "recycled_ancilla_feedback": [
                {"probability_nonzero_adaptive_Rz": probability} for probability in probabilities
            ],
        }
    }
    profile = replace(IonProfile(), modules=4, success_probability=1, transfer_acceptance=0.25)
    result = schedule_profile(_window_circuit(), accuracy, profile, seeds=[13, 31])
    for route in ("on_demand", "graph_factory"):
        work = result[route]["expected_total_executed_work"]
        assert result[route]["controlled_U_calls"] == 35
        assert result[route]["complete_QPE_shots"] == 5
        assert result[route]["algorithm_postselection"] is False
        assert work["factory_window_flushes"] == 35
        assert work["molecule_initial_reset_channels"] == 5 * 12
        assert work["phase_ancilla_reset_channels"] == 5 * 3
        assert work["executed_adaptive_Rz_updates"] == 5 * sum(probabilities)
        assert work["rejected_storage_transfers"] > 0
        expected_seconds = []
        for trial in result["complete_window_trials"]:
            row = trial[route]
            total = 35 * row["window"]["seconds"] + 5 * row["QPE_overhead_per_shot"]["seconds"]
            assert row["complete_program_seconds"] == total
            expected_seconds.append(total)
        assert result[route]["expected_complete_program_seconds"] == pytest.approx(
            sum(expected_seconds) / len(expected_seconds)
        )

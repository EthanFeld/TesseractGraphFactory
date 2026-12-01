"""Independent checks for the five retained application implementations."""

import hashlib
import json
import math
import random
from collections import defaultdict
from fractions import Fraction

import numpy as np
import pytest

from .selected import (
    INPUT,
    _controlled_evolution,
    build_all,
    qaoa_circuit,
    qubo_values,
    shared_truncation,
    tsp_objective,
    tsp_qubo,
    unit_commitment_objective,
    unit_commitment_qubo,
)

EXPECTED_PROGRAMS = {
    "chemistry_adapt": "b44bfcd4ebbf1572dd2e61c83b4a490d1c1cc33c283981f1f41d0f121da826e0",
    "chemistry_qpe": "4aae4d54fc96fd249f6017451b664661bc6dadaa08d05a20ea674ceb33b2c9ee",
    "materials_hubbard_qpe": "3de32ec36480a0f365f7451ae7f12afe5ba8e6c9fccce6e6e618fe5ff759d06b",
    "logistics_QAOA_9_cities_8_layers": "3a97e985695a72ef98a42a981c9424417c34113507c9647b1a67b7e1bb0037b4",
    "energy_QAOA_16_generators_4_periods_8_layers": "c5ba22b82976c874c486048df06b2ddd1121577465e717fe1764daf48a64358f",
}


@pytest.fixture(scope="module")
def selected():
    return {case["key"]: case for case in build_all()}


@pytest.mark.parametrize("key", list(EXPECTED_PROGRAMS))
def test_retained_programs_match_their_existing_evidence_exactly(selected, key):
    """The circuit stream and invocation count survive the consolidation."""
    case = selected[key]
    digest = hashlib.sha256()
    for batch in case["batches"]:
        circuit = batch["circuit"]
        digest.update((str(circuit.width) + "|" + str(batch.get("repeats", 1)) + "\n").encode())
        for rotation in circuit.rotations:
            digest.update(
                (
                    rotation.word + "\0" + rotation.theta.hex() + "\0" + rotation.stage + "\n"
                ).encode()
            )
    assert digest.hexdigest() == EXPECTED_PROGRAMS[key]
    assert len(selected) == 5


def test_task_aware_layouts_are_retained(selected):
    energy = selected["energy_QAOA_16_generators_4_periods_8_layers"]
    route = selected["logistics_QAOA_9_cities_8_layers"]
    assert energy["module_groups"] == [[g * 4 + t for g in range(16)] for t in range(4)]
    assert route["module_groups"] == [
        [city * 8 + p for city in range(8) for p in range(2 * m, 2 * m + 2)] for m in range(4)
    ]
    for case in selected.values():
        groups = case["module_groups"]
        flattened = [q for group in groups for q in group]
        assert len(groups) <= 4
        assert len(set(flattened)) == len(flattened)


def test_adapt_retains_full_trace_and_independent_state_check(selected):
    case = selected["chemistry_adapt"]
    assert case["validation"]["stopping_criterion_satisfied"]
    assert case["validation"]["statevector_difference_norm"] < 1e-10
    assert (
        sum(batch["repeats"] for batch in case["batches"])
        == case["validation"]["finite_plan_totals"]["state_preparations"]
    )
    assert case["validation"]["selected_excitations"] == 34
    assert case["common_readout_basis_operations"]["H"] > 0


def test_adapt_cross_module_metadata_matches_current_placement_and_executed_ledgers(selected):
    case = selected["chemistry_adapt"]
    assert case["module_groups"] == [list(range(i, i + 4)) for i in (0, 4, 8)]
    group_masks = [sum(1 << q for q in group) for group in case["module_groups"]]
    cross_module = 0
    for batch in case["batches"]:
        for rotation in batch["circuit"].rotations:
            support = sum(1 << q for q, letter in enumerate(rotation.word) if letter != "I")
            if sum(bool(support & mask) for mask in group_masks) > 1:
                cross_module += batch["repeats"]
    assert cross_module == 57_418_853_240_000
    assert (
        case["validation"]["finite_plan_totals"]["cross_module_coherent_pauli_rotations"]
        == cross_module
    )

    source = json.loads((INPUT / "lih-measurement-plan-v1.json").read_text())
    source_scope = case["validation"]["source_measurement_plan"]
    assert source_scope["module_partition"] == source["module_partition"]
    assert source_scope["module_partition"] != case["module_groups"]
    assert (
        source_scope["cross_module_coherent_pauli_rotations"]
        == source["totals"]["cross_module_coherent_pauli_rotations"]
        == 56_810_876_680_000
    )

    saved = json.loads((INPUT.parent.parent / "adapt_vqe/evidence.json").read_text())
    for trial in saved["complete_timing_trials"]:
        for route in ("on_demand", "graph_factory"):
            executed_remote = sum(
                batch["expected_complete_attempts_including_rejects"]
                * batch["attempt"]["remote_rotations"]
                for batch in trial[route]["batches"]
            )
            assert executed_remote == cross_module


def test_hamiltonian_identity_phase_is_preserved_through_complete_qpe():
    circuit = _controlled_evolution(1, 3, [("I", 0.7), ("Z", 1.1)], 1, [0])
    state = circuit.state()
    probabilities = np.bincount(np.arange(len(state)) >> 1, weights=abs(state) ** 2)
    eigenvalue = np.exp(0.2j)
    reference = abs(np.fft.fft(eigenvalue ** np.arange(8)) / 8) ** 2
    assert np.max(abs(probabilities - reference)) < 1e-12
    omitted_identity = abs(np.fft.fft(np.exp(0.55j) ** np.arange(8)) / 8) ** 2
    assert np.max(abs(probabilities - omitted_identity)) > 0.1


def test_shared_chemistry_truncation_has_an_exact_error_budget():
    full = json.loads((INPUT / "lih-pauli-hamiltonian.json").read_text())
    kept, receipt = shared_truncation(full)
    assert len(kept["terms"]) == 631
    assert Fraction(receipt["exact_discarded_coefficient_l1_bound_Ha"]) < Fraction(1, 10**13)
    assert any(term["x_mask"] == term["z_mask"] == 0 for term in kept["terms"])


def test_qaoa_objective_generators_match_independent_costs_on_all_small_inputs():
    polynomial, distances = tsp_qubo()
    actual = qubo_values(polynomial, 9)
    independent = np.array([tsp_objective(basis, distances)[0] for basis in range(512)])
    assert np.max(abs(actual - independent)) == 0
    feasible = [cost for basis, cost in enumerate(actual) if tsp_objective(basis, distances)[1]]
    assert min(feasible) == 18
    polynomial, problem = unit_commitment_qubo()
    actual = qubo_values(polynomial, 4)
    independent = np.array([unit_commitment_objective(basis, problem)[0] for basis in range(16)])
    assert np.max(abs(actual - independent)) < 1e-12
    assert min(actual) == pytest.approx(4)


def test_qaoa_circuit_matches_direct_diagonal_cost_and_tensor_mixer():
    polynomial, problem = unit_commitment_qubo()
    gamma, beta = 0.027, 0.33
    circuit = qaoa_circuit(polynomial, 4, [gamma], [beta])
    energies = np.array([unit_commitment_objective(b, problem)[0] for b in range(16)])
    reference = np.exp(-1j * gamma * energies) / 4
    indices = np.arange(16)
    for q in range(4):
        reference = math.cos(beta) * reference - 1j * math.sin(beta) * reference[indices ^ (1 << q)]
    assert np.linalg.norm(circuit.state() - reference) < 1e-12


def _ladder(state, mode, create):
    occupied = bool((state >> mode) & 1)
    if occupied == create:
        return None
    sign = -1 if (state & ((1 << mode) - 1)).bit_count() & 1 else 1
    return state ^ (1 << mode), sign


def _fermionic_hubbard_action(basis):
    result = defaultdict(Fraction)
    result[basis] += 8 * sum(((basis >> (2 * site)) & 3) == 3 for site in range(16))
    for row in range(4):
        for column in range(4):
            site = 4 * row + column
            neighbors = ([site + 1] if column < 3 else []) + ([site + 4] if row < 3 else [])
            for neighbor in neighbors:
                for spin in (0, 1):
                    for first, second in [
                        (2 * site + spin, 2 * neighbor + spin),
                        (2 * neighbor + spin, 2 * site + spin),
                    ]:
                        removed = _ladder(basis, second, False)
                        added = _ladder(removed[0], first, True) if removed else None
                        if added:
                            result[added[0]] -= removed[1] * added[1]
    return {key: value for key, value in result.items() if value}


def test_selected_32_mode_hubbard_matches_independent_fermion_action():
    """Exact sparse Fock probes avoid constructing a 2^32 state vector."""
    source = json.loads((INPUT / "hubbard-4x4-hamiltonian-v1.json").read_text())
    rng = random.Random(20261115)
    probes = [
        0,
        (1 << 32) - 1,
        *[1 << q for q in range(32)],
        *[rng.getrandbits(32) for _ in range(32)],
    ]
    for basis in probes:
        result = defaultdict(Fraction)
        for term in source["terms"]:
            x, z = term["x_mask"], term["z_mask"]
            phase = (1j) ** ((x & z).bit_count()) * (-1 if (basis & z).bit_count() & 1 else 1)
            assert phase.imag == 0
            result[basis ^ x] += Fraction(term["coefficient_exact"]) * int(phase.real)
        assert {key: value for key, value in result.items() if value} == _fermionic_hubbard_action(
            basis
        )

"""Useful energy accuracy, phase decoding and finite-median validation."""

import itertools
import json
import math

import numpy as np
import pytest

from resource_estimates.chemistry_qpe.future_accuracy import (
    DATA,
    TAU,
    build_reference,
    median_failure_probability,
    phase_distribution,
    precision_result,
    semiclassical_phase_probability,
)

from .selected import _controlled_evolution


@pytest.fixture(scope="module")
def reference():
    return build_reference()


def test_independent_sector_reconstruction_and_fixed_phase_window(reference):
    receipt = reference.receipt
    assert receipt["sector_dimension"] == 225
    assert receipt["retained_Paulis"] == 631
    assert receipt["commuting_flip_mask_blocks"] == 84
    assert receipt["Hamiltonian_reconstruction_norm_against_saved_sector"] < 1e-12
    assert receipt["unitary_residual_norm"] < 1e-12
    assert receipt["maximum_forbidden_sector_block_amplitude"] < 1e-14
    assert receipt["product_formula_unitary_operator_error_norm"] == pytest.approx(
        0.00012589632380808754, abs=1e-12
    )
    lower, upper = receipt["fixed_decoder_energy_window_Ha"]
    expanded_low, expanded_high = receipt["spectral_error_expanded_band_Ha"]
    assert lower < expanded_low < expanded_high < upper
    assert receipt["FCI_ground_energy_Ha"] == pytest.approx(-7.88098231482569, abs=1e-12)
    assert receipt["HF_product_formula_ground_overlap_squared"] > 0.9785
    assert (
        receipt["maximum_sorted_energy_error_Ha"]
        < receipt["product_formula_spectral_error_bound_Ha"]
    )


def test_full_spectral_distribution_matches_pinned_eight_bit_reference(reference):
    saved = json.loads((DATA / "lih-qpe-program-v1.json").read_text())
    probabilities = phase_distribution(reference, 8, shift_identity=False)
    assert np.max(abs(probabilities - saved["QPE_output_probabilities"])) < 1e-11
    assert sum(branch["HF_weight"] for branch in reference.receipt["eigenphase_branches"]) == (
        pytest.approx(1, abs=1e-12)
    )


def test_finite_phase_convention_retains_controlled_identity_in_explicit_qpe():
    # U on |1> has exp(+0.2i), including the identity contribution. This
    # independent tiny state-vector checks little-endian IQFT and phase sign.
    circuit = _controlled_evolution(1, 5, [("I", 0.7), ("Z", 1.1)], 1, [0])
    probabilities = np.bincount(np.arange(64) >> 1, weights=abs(circuit.state()) ** 2)
    phases = np.arange(32) / 32
    direct = (
        np.sinc(32 * (0.2 / (2 * math.pi) - phases)) / np.sinc(0.2 / (2 * math.pi) - phases)
    ) ** 2
    assert np.max(abs(probabilities - direct)) < 1e-12
    assert np.argmax(probabilities) == 1


def test_exact_median_tails_match_enumeration_of_all_terminal_classes():
    low, good, high = 0.13, 0.7, 0.17
    expected = 0
    for classes in itertools.product(range(3), repeat=5):
        if sorted(classes)[2] != 1:
            expected += math.prod((low, good, high)[value] for value in classes)
    assert median_failure_probability(5, low, high) == pytest.approx(expected, abs=1e-15)
    with pytest.raises(ValueError, match="odd"):
        median_failure_probability(4, low, high)


@pytest.mark.parametrize("bits", [5, 8])
def test_recycled_ancilla_executed_branches_equal_complete_coherent_qpe(reference, bits):
    probabilities = np.array(
        [
            sum(
                weight * semiclassical_phase_probability(phase, bits, outcome)
                for phase, weight in zip(reference.phase_cycles, reference.branch_weights)
            )
            for outcome in range(2**bits)
        ]
    )
    assert np.max(abs(probabilities - phase_distribution(reference, bits))) < 1e-12
    assert probabilities.sum() == pytest.approx(1, abs=1e-12)


def test_energy_target_requires_valid_bins_and_charges_complete_repetitions(reference):
    coarse, _ = precision_result(reference, 12)
    assert coarse["acceptable_phase_bins"] == []
    assert coarse["minimum_odd_repetitions_at_most_999"] is None
    row, _ = precision_result(reference, 14)
    assert row["minimum_odd_repetitions_at_most_999"] == 5
    assert row["total_controlled_U_calls"] == 5 * (2**14 - 1) == 81915
    assert row["median_failure_probability"] == pytest.approx(0.003006053801069, abs=1e-10)
    assert row["acceptable_phase_bins"][0]["bin"] == 2473
    assert row["single_run_success_probability"] == pytest.approx(0.904768078904, abs=1e-9)
    assert row["acceptable_phase_bins"][0]["energy_Ha"] == pytest.approx(
        reference.identity_offset - 2 * math.pi * 2473 / (TAU * 2**14), abs=1e-14
    )
    assert (
        median_failure_probability(
            3, row["probability_below_energy_target"], row["probability_above_energy_target"]
        )
        > 0.01
    )


def test_fine_grid_five_run_output_and_nonideal_failure_allowance(reference):
    row, probabilities = precision_result(reference, 15)
    assert row["minimum_odd_repetitions_at_most_999"] == 5
    assert row["total_controlled_U_calls"] == 163835
    assert row["phase_grid_Ha"] == pytest.approx(0.0007669903939428206)
    assert row["single_run_success_probability"] == pytest.approx(0.887476382997, abs=1e-9)
    assert row["median_success_probability"] == pytest.approx(0.996290638071, abs=1e-9)
    assert row["allocated_failure_budget_for_all_nonideal_effects"] == 0.005
    assert row["success_lower_bound_with_allocated_nonideal_budget"] > 0.99
    assert row["one_grid_plus_systematic_within_tolerance"]
    assert row["data_plus_recycled_phase_qubits"] == 13
    assert probabilities.sum() == pytest.approx(1, abs=1e-12)

"""Numerical useful-output validation of the complete LiH QPE program.

The independent reference acts on the 225-dimensional two-alpha/two-beta
sector. It evaluates the full phase distribution without expanding the
12 + m qubit state or the repeated controlled-product-formula circuit.
Run with ``python -m resource_estimates.chemistry_qpe.future_accuracy --output PATH``.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur
from scipy.stats import binom

DATA = Path(__file__).resolve().parents[1] / "common" / "data"
TAU = 0.25
SUBDIVISIONS = 4
ENERGY_TOLERANCE_HA = 0.0016
IDEAL_FAILURE_BUDGET = 0.005
NONIDEAL_FAILURE_BUDGET = 0.005


@dataclass
class Reference:
    basis: np.ndarray
    hamiltonian: np.ndarray
    unitary: np.ndarray
    exact_energies: np.ndarray
    product_formula_energies: np.ndarray
    phase_cycles: np.ndarray
    branch_weights: np.ndarray
    identity_offset: float
    receipt: dict


def _sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _expected_sector():
    """Interleaved alpha/beta spin modes, two electrons of each spin."""
    return sorted(
        sum(1 << (2 * q) for q in alpha) + sum(1 << (2 * q + 1) for q in beta)
        for alpha in itertools.combinations(range(6), 2)
        for beta in itertools.combinations(range(6), 2)
    )


def build_reference():
    """Reconstruct and diagonalize the declared Hamiltonian and Strang unitary."""
    source_path = DATA / "lih-pauli-hamiltonian.json"
    sector_path = DATA / "lih-hamiltonian.npz"
    source = json.loads(source_path.read_text())
    with np.load(sector_path) as saved:
        basis = saved["sector_basis"].copy()
        saved_hamiltonian = saved["sector_hamiltonian"].copy()
        saved_energies = saved["eigenvalues"].copy()
    if list(basis) != _expected_sector():
        raise ValueError("The input basis is not the declared complete spin/number sector")
    positions = {int(state): index for index, state in enumerate(basis)}
    blocks = {}
    discarded = Fraction()
    identity = Fraction()
    nonidentity_l1 = Fraction()
    retained = 0
    for term in source["terms"]:
        coefficient = Fraction(term["exact_dyadic_coefficient"])
        if float(coefficient) != term["coefficient_Ha"]:
            raise ValueError("The floating coefficient differs from its exact dyadic source")
        word = term["pauli_q0_first"]
        x = sum(1 << q for q, p in enumerate(word) if p in "XY")
        z = sum(1 << q for q, p in enumerate(word) if p in "YZ")
        if len(word) != 12 or (x, z) != (term["x_mask"], term["z_mask"]):
            raise ValueError("The Hamiltonian Pauli word and masks disagree")
        if (x, z) == (0, 0):
            identity += coefficient
        else:
            nonidentity_l1 += abs(coefficient)
        if abs(coefficient) < Fraction(1, 10**12) and (x, z) != (0, 0):
            discarded += abs(coefficient)
            continue
        retained += 1
        values = blocks.setdefault(x, np.zeros(len(basis), complex))
        values += (
            float(coefficient)
            * 1j ** (x & z).bit_count()
            * np.array([(-1) ** (int(state) & z).bit_count() for state in basis])
        )
    hamiltonian = np.zeros((len(basis), len(basis)), complex)
    compiled = []
    forbidden = 0.0
    for x in sorted(blocks):
        coefficients = blocks[x]
        missing = np.array([int(state) ^ x not in positions for state in basis])
        forbidden = max(forbidden, float(np.max(abs(coefficients[missing]), initial=0)))
        if forbidden > 1e-12 or np.max(abs(coefficients.imag)) > 1e-12:
            raise ValueError("A complete flip-mask block leaves the declared real sector")
        coefficients = coefficients.real.copy()
        coefficients[missing] = 0
        permutation = np.array(
            [positions.get(int(state) ^ x, index) for index, state in enumerate(basis)]
        )
        if np.max(abs(coefficients - coefficients[permutation])) > 1e-12:
            raise ValueError("The reconstructed block is not Hermitian")
        hamiltonian[permutation, np.arange(len(basis))] += coefficients
        compiled.append((coefficients, permutation))
    exact_energies, exact_vectors = np.linalg.eigh(hamiltonian)
    identity_offset = float(identity)
    if Fraction(1, 4) * nonidentity_l1 >= Fraction(25, 8):
        raise ValueError("The exact coefficient bound does not exclude phase aliasing")
    unitary = np.eye(len(basis), dtype=complex)
    indices = [*range(len(compiled) - 1), len(compiled) - 1, *reversed(range(len(compiled) - 1))]
    for index in indices:
        coefficients, permutation = compiled[index]
        # Compile H-cI and return c in the classical energy decoder. The
        # omitted identity therefore has a specified algorithmic treatment.
        if index == 0:
            coefficients = coefficients - identity_offset
        time = TAU / SUBDIVISIONS * (1 if index == len(compiled) - 1 else 0.5)
        unitary = (
            np.cos(time * coefficients)[:, None] * unitary
            - 1j * np.sin(time * coefficients)[:, None] * unitary[permutation]
        )
    unitary = np.linalg.matrix_power(unitary, SUBDIVISIONS)
    triangular, vectors = schur(unitary, output="complex")
    values = np.diag(triangular)
    off_diagonal = float(np.linalg.norm(triangular - np.diag(values), 2))
    unitary_residual = float(np.linalg.norm(unitary.conj().T @ unitary - np.eye(len(basis)), 2))
    operator_error = float(
        np.linalg.norm(
            unitary - expm(-1j * TAU * (hamiltonian - identity_offset * np.eye(len(basis)))), 2
        )
    )
    if max(off_diagonal, unitary_residual) > 1e-10:
        raise ValueError("The numerical unitary/eigenvector residual exceeds tolerance")
    # U = exp(-i tau (H-cI)). The exact coefficient L1 bound is global: it
    # selects the principal phase branch without a ground-energy oracle.
    phase_cycles = np.mod(np.angle(values) / (2 * math.pi), 1)
    product_energies = identity_offset - np.angle(values) / TAU
    order = np.argsort(product_energies)
    product_energies, phase_cycles = product_energies[order], phase_cycles[order]
    vectors = vectors[:, order]
    hf_index = positions[15]
    weights = abs(vectors[hf_index, :]) ** 2
    phase_error_bound = 2 * math.asin(min(1, operator_error / 2)) / TAU
    # Weyl/chord spectral perturbation applies on this single phase branch.
    # The full exact band and its error neighbourhood must avoid both ends.
    lower_window = identity_offset - math.pi / TAU
    upper_window = identity_offset + math.pi / TAU
    band_low = float(exact_energies[0] - phase_error_bound)
    band_high = float(exact_energies[-1] + phase_error_bound)
    if not lower_window < band_low <= band_high < upper_window:
        raise ValueError("The fixed energy decoding interval does not exclude phase aliasing")
    receipt = {
        "source_sha256": {
            "common/data/lih-pauli-hamiltonian.json": _sha256(source_path),
            "common/data/lih-hamiltonian.npz": _sha256(sector_path),
            "common/data/lih-qpe-program-v1.json": _sha256(DATA / "lih-qpe-program-v1.json"),
            "chemistry_qpe/future_accuracy.py": _sha256(Path(__file__)),
        },
        "data_qubits": 12,
        "sector_dimension": len(basis),
        "sector": "two alpha and two beta electrons in six spatial orbitals",
        "retained_Paulis": retained,
        "commuting_flip_mask_blocks": len(compiled),
        "tau_inverse_Ha": TAU,
        "Strang_subdivisions_per_U": SUBDIVISIONS,
        "exact_discarded_coefficient_l1_Ha": str(discarded),
        "discarded_coefficient_l1_Ha": float(discarded),
        "identity_energy_offset_exact_Ha": str(identity),
        "identity_energy_offset_Ha": identity_offset,
        "full_nonidentity_coefficient_l1_exact_Ha": str(nonidentity_l1),
        "full_nonidentity_coefficient_l1_Ha": float(nonidentity_l1),
        "tau_times_nonidentity_l1_exact": str(Fraction(1, 4) * nonidentity_l1),
        "tau_times_nonidentity_l1": float(Fraction(1, 4) * nonidentity_l1),
        "global_alias_rational_upper_bound": "25/8",
        "global_alias_argument": "For H-cI, every Pauli has operator norm one, so tau*||H-cI|| <= tau*sum_nonidentity|coefficient| < 25/8 < pi. The fixed identity coefficient c is added only in the classical decoder.",
        "Hamiltonian_reconstruction_norm_against_saved_sector": float(
            np.linalg.norm(hamiltonian - saved_hamiltonian, 2)
        ),
        "maximum_energy_difference_against_saved_sector_Ha": float(
            max(abs(exact_energies - saved_energies))
        ),
        "maximum_forbidden_sector_block_amplitude": forbidden,
        "unitary_residual_norm": unitary_residual,
        "Schur_off_diagonal_operator_norm": off_diagonal,
        "product_formula_unitary_operator_error_norm": operator_error,
        "product_formula_spectral_error_bound_Ha": phase_error_bound,
        "maximum_sorted_energy_error_Ha": float(max(abs(product_energies - exact_energies))),
        "FCI_ground_energy_Ha": float(exact_energies[0]),
        "product_formula_ground_energy_Ha": float(product_energies[0]),
        "product_formula_ground_bias_Ha": float(product_energies[0] - exact_energies[0]),
        "HF_exact_ground_overlap_squared": float(abs(exact_vectors[hf_index, 0]) ** 2),
        "HF_product_formula_ground_overlap_squared": float(weights[0]),
        "exact_and_product_formula_ground_vector_overlap_squared": float(
            abs(np.vdot(exact_vectors[:, 0], vectors[:, 0])) ** 2
        ),
        "fixed_decoder_energy_window_Ha": [lower_window, upper_window],
        "exact_sector_energy_band_Ha": [float(exact_energies[0]), float(exact_energies[-1])],
        "spectral_error_expanded_band_Ha": [band_low, band_high],
        "decoder": "E(y)=c-2*pi*signed(y/2^m)/tau, with signed(q)=q for q<1/2 and q-1 otherwise; c is the exact Hamiltonian identity coefficient, independent of FCI energy.",
        "eigenphase_branches": [
            {
                "energy_Ha": float(energy),
                "phase_cycles": float(phase),
                "HF_weight": float(weight),
            }
            for energy, phase, weight in zip(product_energies, phase_cycles, weights)
        ],
        "numerical_scope": "Binary64 225-dimensional reference; exact coefficient truncation bound and numerical matrix residuals are reported separately.",
    }
    return Reference(
        basis,
        hamiltonian,
        unitary,
        exact_energies,
        product_energies,
        phase_cycles,
        weights,
        identity_offset,
        receipt,
    )


def phase_distribution(reference, phase_bits, *, shift_identity=True):
    """Trace out every eigenstate branch using the finite QPE Dirichlet kernel."""
    if not isinstance(phase_bits, int) or not 1 <= phase_bits <= 22:
        raise ValueError("Use an integer phase register size from 1 through 22")
    size = 2**phase_bits
    probabilities = np.empty(size)
    phases = reference.phase_cycles
    if not shift_identity:
        phases = np.mod(phases - TAU * reference.identity_offset / (2 * math.pi), 1)
    # Bound working memory rather than allocating sector_dimension * 2**m.
    for start in range(0, size, 2048):
        stop = min(start + 2048, size)
        delta = phases[:, None] - np.arange(start, stop)[None, :] / size
        # Both sinc arguments have their removable singularity defined at zero.
        kernels = (np.sinc(size * delta) / np.sinc(delta)) ** 2
        probabilities[start:stop] = reference.branch_weights @ kernels
    if abs(float(probabilities.sum()) - 1) > 1e-10 or probabilities.min() < -1e-14:
        raise ValueError("The complete phase distribution fails normalization")
    return probabilities


def semiclassical_phase_probability(phase_cycles, phase_bits, outcome):
    """One eigenbranch's actual recycled-ancilla measurement probabilities.

    Powers run from 2^(m-1) down to 1. Previous outcomes feed a Z phase
    correction into the next |+> ancilla before its final H and measurement.
    The first measured outcome is the least significant output bit.
    """
    if not 1 <= phase_bits <= 22 or not 0 <= outcome < 2**phase_bits:
        raise ValueError("Invalid finite semiclassical QPE outcome")
    probability = 1.0
    for measured in range(phase_bits):
        power = 2 ** (phase_bits - 1 - measured)
        earlier = outcome % (2**measured)
        corrected_phase = power * phase_cycles - earlier / 2 ** (measured + 1)
        bit = (outcome >> measured) & 1
        probability *= (1 + (-1) ** bit * math.cos(2 * math.pi * corrected_phase)) / 2
    return probability


def median_failure_probability(repetitions, probability_low, probability_high):
    """Exact disjoint tails for the median of independent complete QPE runs."""
    if repetitions < 1 or repetitions % 2 != 1:
        raise ValueError("The median uses a positive odd number of runs")
    if not 0 <= probability_low <= 1 or not 0 <= probability_high <= 1:
        raise ValueError("Tail probabilities must be in [0,1]")
    if probability_low + probability_high > 1 + 1e-12:
        raise ValueError("The two disjoint energy tails exceed total probability one")
    return float(
        binom.sf(repetitions // 2, repetitions, probability_low)
        + binom.sf(repetitions // 2, repetitions, probability_high)
    )


def precision_result(reference, phase_bits, *, confidence=0.995, tolerance=ENERGY_TOLERANCE_HA):
    """Choose the cheapest odd repetition count at one declared phase precision."""
    if not 0 < confidence < 1 or tolerance <= 0:
        raise ValueError("Positive tolerance and confidence strictly between zero and one required")
    probabilities = phase_distribution(reference, phase_bits)
    phases = np.arange(len(probabilities)) / len(probabilities)
    signed_phases = np.where(phases < 0.5, phases, phases - 1)
    energies = reference.identity_offset - 2 * math.pi * signed_phases / TAU
    target = float(reference.exact_energies[0])
    low = float(probabilities[energies < target - tolerance].sum())
    high = float(probabilities[energies > target + tolerance].sum())
    good = abs(energies - target) <= tolerance
    runs = None
    if np.any(good):
        for candidate in range(1, 1000, 2):
            if median_failure_probability(candidate, low, high) <= 1 - confidence:
                runs = candidate
                break
    failure = None if runs is None else median_failure_probability(runs, low, high)
    phase_grid = 2 * math.pi / (TAU * len(probabilities))
    grid_and_systematic = (
        phase_grid
        + reference.receipt["product_formula_spectral_error_bound_Ha"]
        + reference.receipt["discarded_coefficient_l1_Ha"]
    )
    row = {
        "phase_bits": phase_bits,
        "data_plus_phase_qubits": 12 + phase_bits,
        "data_plus_recycled_phase_qubits": 13,
        "energy_tolerance_Ha": tolerance,
        "required_success_probability": confidence,
        "phase_grid_Ha": phase_grid,
        "one_grid_plus_systematic_error_budget_Ha": grid_and_systematic,
        "one_grid_plus_systematic_within_tolerance": grid_and_systematic <= tolerance,
        "controlled_U_calls_per_run": len(probabilities) - 1,
        "probability_below_energy_target": low,
        "probability_above_energy_target": high,
        "single_run_success_probability": float(probabilities[good].sum()),
        "minimum_odd_repetitions_at_most_999": runs,
        "median_failure_probability": failure,
        "median_success_probability": None if failure is None else 1 - failure,
        "total_controlled_U_calls": None if runs is None else runs * (len(probabilities) - 1),
        "allocated_failure_budget_for_all_nonideal_effects": NONIDEAL_FAILURE_BUDGET,
        "per_run_nonideal_failure_budget_by_union_bound": (
            None if runs is None else NONIDEAL_FAILURE_BUDGET / runs
        ),
        "success_lower_bound_with_allocated_nonideal_budget": (
            None if failure is None else max(0.0, 1 - failure - NONIDEAL_FAILURE_BUDGET)
        ),
        "acceptable_phase_bins": [
            {
                "bin": int(index),
                "energy_Ha": float(energies[index]),
                "probability": float(probabilities[index]),
            }
            for index in np.flatnonzero(good)
        ],
        "distribution_normalization_error": float(abs(probabilities.sum() - 1)),
        "recycled_ancilla_feedback": [
            {
                "measurement_step": measured,
                "controlled_U_power": 2 ** (phase_bits - 1 - measured),
                "output_bit_index": measured,
                "probability_nonzero_adaptive_Rz": float(
                    probabilities[np.arange(len(probabilities)) % (2**measured) != 0].sum()
                ),
                "probability_measurement_one": float(
                    probabilities[(np.arange(len(probabilities)) >> measured) & 1 == 1].sum()
                ),
            }
            for measured in range(phase_bits)
        ],
    }
    return row, probabilities


def build_report(phase_bits=range(12, 19), *, confidence=0.995):
    if confidence < 1 - IDEAL_FAILURE_BUDGET:
        raise ValueError("The ideal terminal failure target must fit the allocated 0.005 budget")
    reference = build_reference()
    scan, distributions = [], {}
    for bits in phase_bits:
        row, probabilities = precision_result(reference, bits, confidence=confidence)
        scan.append(row)
        distributions[bits] = probabilities
    feasible = [row for row in scan if row["total_controlled_U_calls"] is not None]
    if not feasible:
        raise ValueError("No scanned phase register meets the declared success target")
    selected = min(feasible, key=lambda row: row["total_controlled_U_calls"])
    canonical = next((row for row in feasible if row["phase_bits"] == 15), None)
    if canonical is None or not canonical["one_grid_plus_systematic_within_tolerance"]:
        raise ValueError("The canonical 15-bit useful-output configuration is absent")
    # A separately reported fine-grid control exposes the alignment-sensitive
    # calibration at the minimum-call point instead of hiding that difference.
    retained = {selected["phase_bits"]} | ({15} & set(distributions))
    old = json.loads((DATA / "lih-qpe-program-v1.json").read_text())
    old_probabilities = phase_distribution(reference, 8, shift_identity=False)
    old_difference = float(
        np.max(abs(old_probabilities - np.array(old["QPE_output_probabilities"])))
    )
    if old_difference > 1e-10:
        raise ValueError("The full phase distribution differs from the pinned eight-bit reference")
    convention_difference = 0.0
    for bits in (5, 8):
        semiclassical = np.array(
            [
                sum(
                    weight * semiclassical_phase_probability(phase, bits, outcome)
                    for phase, weight in zip(reference.phase_cycles, reference.branch_weights)
                )
                for outcome in range(2**bits)
            ]
        )
        convention_difference = max(
            convention_difference,
            float(np.max(abs(semiclassical - phase_distribution(reference, bits)))),
        )
    if convention_difference > 1e-10:
        raise ValueError("The adaptive recycled-ancilla distribution differs from coherent QPE")
    return {
        "schema": "lih-future-qpe-useful-output-numerical-v1",
        "output_contract": "Median energy estimate within 0.0016 Ha of the declared LiH Hamiltonian's FCI ground energy. The canonical 15-bit point allocates at most 0.005 ideal terminal failure and 0.005 total nonideal failure, giving at least 0.99 success under that nonideal budget; repeated full QPE runs begin from the HF state.",
        "algorithm_uses_FCI_energy_for_decoding": False,
        "precision_selection": "Minimum total controlled U calls over the explicit precision scan, calibrated on this fixed validation instance. The FCI value assesses success; it is not a circuit parameter or decoder offset.",
        "reference": reference.receipt,
        "pinned_eight_bit_distribution_maximum_difference": old_difference,
        "five_and_eight_bit_semiclassical_distribution_maximum_difference": (convention_difference),
        "phase_precision_scan": scan,
        "minimum_call_configuration": selected,
        "canonical_configuration": canonical,
        "canonical_precision_rule": "The 15-bit register is the first scanned precision for which one energy grid plus the numerical product-formula spectral bound and exact coefficient truncation bound is at most 0.0016 Ha. Its minimum odd repetition count satisfies the separate ideal terminal failure budget.",
        "ideal_terminal_failure_budget": IDEAL_FAILURE_BUDGET,
        "total_nonideal_failure_budget": NONIDEAL_FAILURE_BUDGET,
        "full_output_distributions": {
            str(bits): distributions[bits].tolist() for bits in sorted(retained)
        },
        "nonideal_scope": "The reference assumes ideal quantum operations and exact declared rotation angles. Logical faults, angle synthesis, state-preparation errors and readout errors must jointly fit the allocated nonideal failure budget; no measured physical success probability is assigned.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--confidence", type=float, default=0.995)
    arguments = parser.parse_args()
    report = build_report(confidence=arguments.confidence)
    # Existing evidence is immutable: the caller chooses a new output path.
    with arguments.output.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps(report["minimum_call_configuration"], indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

"""Independent coherent-input check of the complete controlled LiH oracle."""

import numpy as np
import pytest

from ..chemistry_qpe.future_accuracy import build_reference
from ..chemistry_qpe.future_demo import controlled_base


@pytest.fixture(scope="module")
def compiled_reference():
    return controlled_base(), build_reference()


def test_complete_oracle_preserves_both_branches_of_an_arbitrary_coherent_input(
    compiled_reference,
):
    circuit, reference = compiled_reference
    assert circuit.width == 13
    assert len(circuit.rotations) == 10_048
    rng = np.random.default_rng(77113)
    zero_branch = rng.normal(size=225) + 1j * rng.normal(size=225)
    one_branch = rng.normal(size=225) + 1j * rng.normal(size=225)
    normalization = np.sqrt(
        np.vdot(zero_branch, zero_branch).real + np.vdot(one_branch, one_branch).real
    )
    zero_branch /= normalization
    one_branch /= normalization
    state = np.zeros(2**13, dtype=complex)
    state[reference.basis] = zero_branch
    state[2**12 + reference.basis] = one_branch
    expected = np.zeros_like(state)
    expected[reference.basis] = zero_branch
    expected[2**12 + reference.basis] = reference.unitary @ one_branch

    # Execute the literal full-register Pauli sequence. The independent
    # reference exponentiates complete commuting blocks in the spin sector.
    actual = circuit.apply(state)
    assert np.linalg.norm(actual - expected) < 1e-10
    # An omitted relative scalar phase would survive this absolute comparison.
    assert np.linalg.norm(actual[reference.basis] - zero_branch) < 1e-10
    assert abs(np.linalg.norm(actual) - 1) < 1e-10
    allowed = np.zeros(2**13, dtype=bool)
    allowed[reference.basis] = True
    allowed[2**12 + reference.basis] = True
    assert np.linalg.norm(actual[~allowed]) < 1e-10

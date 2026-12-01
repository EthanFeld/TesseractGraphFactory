import math

import numpy as np
import pytest

from .circuit import Circuit


def test_native_gates_keep_their_exact_global_phase():
    h = Circuit(1).h(0)
    matrix = np.column_stack([h.state(i) for i in range(2)])
    assert np.allclose(matrix, np.array([[1, 1], [1, -1]]) / math.sqrt(2), atol=1e-14)
    x = Circuit(1).x(0)
    assert np.allclose(np.column_stack([x.state(i) for i in range(2)]), [[0, 1], [1, 0]])
    y = Circuit(1).ry(0, math.pi)
    assert np.allclose(y.state(), [0, 1])


def test_cnot_and_toffoli_on_all_basis_states():
    for controls, target in [((0,), 1), ((0, 1), 2)]:
        c = Circuit(target + 1).mcx(controls, target)
        for basis in range(1 << c.width):
            expected = basis ^ (1 << target) if all((basis >> q) & 1 for q in controls) else basis
            vector = np.zeros(1 << c.width)
            vector[expected] = 1
            assert np.allclose(c.state(basis), vector, atol=1e-13)


def test_pattern_projector_rotation_and_phase_are_not_unpriced_oracles():
    c = Circuit(3).ry_pattern(2, 0.7, (0, 1), (0, 1))
    assert len(c.rotations) == 4
    for basis in range(8):
        vector = np.zeros(8, complex)
        if basis & 3 == 2:
            vector[basis] = math.cos(0.35)
            vector[basis ^ 4] = (-1 if basis & 4 else 1) * math.sin(0.35)
        else:
            vector[basis] = 1
        assert np.allclose(c.state(basis), vector)
    p = Circuit(3).phase_pattern((0, 1, 2), (1, 0, 1), 0.6)
    assert len(p.rotations) == 8
    for basis in range(8):
        assert np.allclose(p.state(basis)[basis], np.exp(0.6j) if basis == 5 else 1)


def test_controlled_composite_preserves_phase_on_coherent_control():
    original = Circuit(3).h(1).cp(1, 2, 0.38).ry(2, 0.7).phase(0.23)
    controlled = original.controlled((0,))
    rng = np.random.default_rng(19)
    state = rng.normal(size=8) + 1j * rng.normal(size=8)
    state /= np.linalg.norm(state)
    on = np.zeros_like(state)
    on[1::2] = state[1::2]
    off = state.copy()
    off[1::2] = 0
    assert np.allclose(controlled.apply(state), off + original.apply(on), atol=1e-13)
    assert np.linalg.norm(controlled.apply(state)) == pytest.approx(1)


def test_inverse_and_wire_remapping_preserve_arbitrary_complex_inputs():
    c = Circuit(3).h(0).cx(0, 1).ry(2, 0.83).cp(1, 2, -0.41)
    state = np.random.default_rng(22).normal(size=8).astype(complex)
    state[3] += 0.4j
    state /= np.linalg.norm(state)
    assert np.allclose(c.inverse().apply(c.apply(state)), state)
    mapped = c.remap([2, 0, 1], 3)
    for basis in range(8):
        source = sum(((basis >> q) & 1) << dest for q, dest in enumerate([2, 0, 1]))
        expected = np.zeros(8, complex)
        for b, amp in enumerate(c.state(basis)):
            dest = sum(((b >> q) & 1) << target for q, target in enumerate([2, 0, 1]))
            expected[dest] = amp
        assert np.allclose(mapped.state(source), expected)


def test_only_exact_zero_rotations_are_eliminated():
    c = Circuit(1).rx(0, 0).phase(0)
    assert not c.rotations
    c.rx(0, 2 * math.pi)
    assert np.allclose(c.state(), [-1, 0])
    assert len(c.rotations) == 1


def test_controls_cannot_overlap_target_support():
    with pytest.raises(ValueError):
        Circuit(2).rx(0, 0.5).controlled((0,))

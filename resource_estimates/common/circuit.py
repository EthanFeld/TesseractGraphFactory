"""Explicit Pauli-rotation programs, retaining phases inside controlled calls.

Every gate/oracle expands into literal rotations. No unpriced matrix oracle
is accepted by the resource compiler. State-vector execution is a small-input
correctness check, distinct from trapped-ion timing estimates.
"""

from __future__ import annotations

import cmath
import itertools
import math
from dataclasses import dataclass
from functools import lru_cache

import numpy as np


@dataclass(frozen=True)
class Rotation:
    word: str
    theta: float
    stage: str = ""

    def __post_init__(self):
        if not self.word or set(self.word) - set("IXYZ"):
            raise ValueError("A nonempty full-width Pauli word is required")
        if not math.isfinite(self.theta):
            raise ValueError("Finite angle required")

    @property
    def support(self):
        return tuple(i for i, p in enumerate(self.word) if p != "I")


@lru_cache(maxsize=256)
def _pauli_indices(word):
    x = sum(1 << i for i, p in enumerate(word) if p in "XY")
    z = sum(1 << i for i, p in enumerate(word) if p in "YZ")
    indices = np.arange(1 << len(word), dtype=np.int64)
    incoming = indices ^ x
    parity = np.bitwise_count((incoming & z).astype(np.uint64)) & 1
    phase = (1j ** word.count("Y")) * (1 - 2 * parity.astype(np.int8))
    return incoming, phase


class Circuit:
    def __init__(self, width: int):
        if width < 1:
            raise ValueError("Positive register width required")
        self.width = width
        self.rotations: list[Rotation] = []

    def pauli(self, word, theta, stage=""):
        if len(word) != self.width:
            raise ValueError("Pauli width must match the program register")
        if theta == 0:
            return self
        self.rotations.append(Rotation(word, float(theta), stage))
        return self

    def _word(self, labels):
        word = ["I"] * self.width
        for q, letter in labels.items():
            if not 0 <= q < self.width:
                raise ValueError("Qubit index outside register")
            word[q] = letter
        return "".join(word)

    def rx(self, q, theta):
        return self.pauli(self._word({q: "X"}), theta)

    def ry(self, q, theta):
        return self.pauli(self._word({q: "Y"}), theta)

    def rz(self, q, theta):
        return self.pauli(self._word({q: "Z"}), theta)

    def phase(self, phi):
        return self.pauli("I" * self.width, -2 * phi, "global phase")

    def h(self, q):
        # Ry(pi/2) Rz(pi) = -i H; preserve the compensating i exactly.
        return self.rz(q, math.pi).ry(q, math.pi / 2).phase(math.pi / 2)

    def x(self, q):
        return self.rx(q, math.pi).phase(math.pi / 2)

    def z(self, q):
        return self.rz(q, math.pi).phase(math.pi / 2)

    def phase_pattern(self, bits, values, phi):
        bits, values = tuple(bits), tuple(values)
        if len(set(bits)) != len(bits) or len(bits) != len(values):
            raise ValueError("Distinct condition bits and one value per bit required")
        if any(value not in (0, 1) for value in values):
            raise ValueError("Condition values must be bits")
        for subset in itertools.product((0, 1), repeat=len(bits)):
            labels = {q: "Z" for q, use in zip(bits, subset) if use}
            sign = math.prod((-1 if value else 1) for value, use in zip(values, subset) if use)
            self.pauli(
                self._word(labels), -2 * phi * sign / 2 ** len(bits), "diagonal projector phase"
            )
        return self

    def cp(self, control, target, phi):
        return self.phase_pattern((control, target), (1, 1), phi)

    def cx(self, control, target):
        if control == target:
            raise ValueError("Control and target must be distinct")
        return self.h(target).cp(control, target, math.pi).h(target)

    def mcx(self, controls, target):
        controls = tuple(controls)
        if target in controls:
            raise ValueError("Control and target must be distinct")
        return (
            self.h(target)
            .phase_pattern((*controls, target), (1,) * (len(controls) + 1), math.pi)
            .h(target)
        )

    def ry_pattern(self, target, theta, controls, values):
        source = Circuit(self.width).ry(target, theta)
        return self.extend(source.controlled(controls, values))

    def extend(self, other):
        if other.width != self.width:
            raise ValueError("Circuit widths must match")
        self.rotations.extend(other.rotations)
        return self

    def inverse(self):
        result = Circuit(self.width)
        result.rotations = [Rotation(r.word, -r.theta, r.stage) for r in reversed(self.rotations)]
        return result

    def controlled(self, controls, values=None):
        controls = tuple(controls)
        values = (1,) * len(controls) if values is None else tuple(values)
        if len(set(controls)) != len(controls) or len(controls) != len(values):
            raise ValueError("Distinct controls with matching values required")
        if any(q < 0 or q >= self.width for q in controls) or any(v not in (0, 1) for v in values):
            raise ValueError("Invalid control pattern")
        result = Circuit(self.width)
        for rotation in self.rotations:
            if any(rotation.word[q] != "I" for q in controls):
                raise ValueError("Controlled subcircuit must leave every control untouched")
            for subset in itertools.product((0, 1), repeat=len(controls)):
                word = list(rotation.word)
                sign = 1
                for q, value, use in zip(controls, values, subset):
                    if use:
                        word[q] = "Z"
                        sign *= -1 if value else 1
                result.pauli(
                    "".join(word), rotation.theta * sign / 2 ** len(controls), rotation.stage
                )
        return result

    def apply(self, state):
        if self.width > 20:
            raise ValueError("Dense validation is restricted to at most 20 qubits")
        state = np.asarray(state, dtype=complex).copy()
        if state.shape != (1 << self.width,):
            raise ValueError("Input vector has the wrong dimension")
        for rotation in self.rotations:
            if not rotation.support:
                state *= cmath.exp(-0.5j * rotation.theta)
            else:
                incoming, phase = _pauli_indices(rotation.word)
                state = (
                    math.cos(rotation.theta / 2) * state
                    - 1j * math.sin(rotation.theta / 2) * phase * state[incoming]
                )
        return state

    def state(self, initial_basis=0):
        if self.width > 20 or not 0 <= initial_basis < 1 << self.width:
            raise ValueError("Invalid small-instance basis initialization")
        state = np.zeros(1 << self.width, complex)
        state[initial_basis] = 1
        return self.apply(state)

    def remap(self, mapping, width):
        if isinstance(mapping, dict):
            mapping = [mapping[q] for q in range(self.width)]
        if len(mapping) != self.width or len(set(mapping)) != len(mapping):
            raise ValueError("Injective complete wire map required")
        result = Circuit(width)
        for rotation in self.rotations:
            result.pauli(
                result._word({mapping[q]: p for q, p in enumerate(rotation.word) if p != "I"}),
                rotation.theta,
                rotation.stage,
            )
        return result

    def to_dict(self):
        return {
            "width": self.width,
            "rotations": [
                {"word": r.word, "theta": r.theta, "stage": r.stage} for r in self.rotations
            ],
        }

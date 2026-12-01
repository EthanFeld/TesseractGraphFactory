"""Guppy graph extraction, arbitrary-input consumption and package checks."""

import cmath
import json
import math
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]


def test_three_link_extraction_is_a_product_of_graph_edges_for_measurement_branches():
    metadata = json.loads(
        (
            ROOT / "packages/tesseract_graph_factory/tesseract_graph_factory/metadata.json"
        ).read_text()
    )
    kept = [1, 5, 2, 10, 3, 15]
    removed = [q for q in range(16) if q not in kept]
    edges = metadata["graph_edges"]
    for outcomes in (0, 1, 23, 127, 511, 1023):
        fixed = sum(((outcomes >> j) & 1) << q for j, q in enumerate(removed))
        frame = 0
        for a, b in edges:
            for v, k in ((a, b), (b, a)):
                if v in removed and k in kept and (fixed >> v) & 1:
                    frame ^= 1 << kept.index(k)
        actual, expected = [], []
        for bits in range(64):
            assignment = fixed | sum(((bits >> j) & 1) << q for j, q in enumerate(kept))
            sign = sum(((assignment >> a) & 1) * ((assignment >> b) & 1) for a, b in edges)
            actual.append((-1) ** (sign + (frame & bits).bit_count()) / 8)
            expected.append(
                (-1) ** sum(((bits >> j) & 1) * ((bits >> (j + 1)) & 1) for j in (0, 2, 4)) / 8
            )
        assert abs(np.vdot(actual, expected)) == pytest.approx(1)


@pytest.mark.parametrize("theta", [0, math.pi / 4, -math.pi / 7, 0.37])
def test_rotation_consumer_preserves_arbitrary_inputs_in_every_measurement_branch(theta):
    # Derive the actual three-qubit measurement Kraus operator, not one chosen input.
    target = np.diag([cmath.exp(-0.5j * theta), cmath.exp(0.5j * theta)])
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    for first in (0, 1):
        for second in (0, 1):
            kraus = np.zeros((2, 2), complex)
            for input_bit in (0, 1):
                for output_bit in (0, 1):
                    for middle in (0, 1):
                        sign = (
                            middle * output_bit
                            + input_bit * middle
                            + first * input_bit
                            + second * middle
                        )
                        kraus[output_bit, input_bit] += (
                            (-1) ** sign * target[input_bit, input_bit] / 4
                        )
            correction = (x if second else np.eye(2)) @ (z if first else np.eye(2))
            recovered = correction @ kraus
            phase = (target.conj().T @ recovered)[0, 0]
            assert abs(phase) == pytest.approx(0.5)
            assert np.allclose(recovered, phase * target)


def test_packaged_primitive_imports_and_typechecks():
    import sys

    sys.path.insert(0, str(ROOT / "packages/tesseract_graph_factory"))
    from tesseract_graph_factory import extract_links, graph_resource, rz_via_link

    graph_resource.check()
    extract_links.check()
    rz_via_link.check()

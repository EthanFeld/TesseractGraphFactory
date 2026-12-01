"""Pauli-product measurements and exact CSS single-error corrections."""

from functools import lru_cache

import numpy as np
import stim

from src.graph_factory.core import inputs


def mpp(circuit, p):
    targets = []
    for q, value in enumerate(p):
        if value:
            if targets:
                targets.append(stim.target_combiner())
            target = (stim.target_x, stim.target_y, stim.target_z)[value - 1](q)
            if not targets and p.sign.real < 0:
                target = stim.target_inv(target)
            targets.append(target)
    circuit.append("MPP", targets)


def parity(words):
    values = words.copy()
    for shift in (8, 4, 2, 1):
        values ^= values >> shift
    return (values & 1).astype(bool)


@lru_cache(None)
def full_syndrome_tables():
    words = np.arange(65536, dtype=np.uint32)
    tables = []
    for axis in ("x", "z"):
        value = np.zeros(65536, np.uint16)
        for i, label in enumerate(inputs()["center"]):
            p = stim.PauliString(label)
            mask = sum((v in ((2, 3) if axis == "x" else (1, 2))) << q for q, v in enumerate(p))
            value |= parity(words & mask).astype(np.uint16) << i
        tables.append(value)
    return tables


@lru_cache(None)
def css_corrections():
    """Independent distance-four CSS decoders, including X/Z on different sites."""
    xt, zt = full_syndrome_tables()
    result = {}
    for x in (0,) + tuple(1 << q for q in range(16)):
        for z in (0,) + tuple(1 << q for q in range(16)):
            key = int(xt[x] ^ zt[z])
            error = x | (z << 16)
            if key in result and result[key] != error:
                raise ValueError("CSS syndrome collision")
            result[key] = error
    return result

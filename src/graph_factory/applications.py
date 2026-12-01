"""Embed a protected logical Pauli in a physical register."""

import stim

from .core import inputs


def logical_pauli(axis, index, offset=0, width=41):
    x = stim.PauliString(inputs()["logical_x"][index])
    z = stim.PauliString(inputs()["logical_z"][index])
    p = x if axis == "X" else z if axis == "Z" else 1j * x * z
    result = stim.PauliString(width)
    for q in range(16):
        result[q + offset] = p[q]
    result.sign = p.sign
    return result

"""Pauli channel signatures modulo the subsystem gauge group."""

from functools import lru_cache

import stim

from .core import inputs


@lru_cache(None)
def channel_masks():
    """Output classes modulo the subsystem gauge group, not a known answer."""
    labels = inputs()["center"] + inputs()["logical_x"] + inputs()["logical_z"]
    return tuple(
        (
            sum((v in (1, 2)) << q for q, v in enumerate(stim.PauliString(p))),
            sum((v in (2, 3)) << q for q, v in enumerate(stim.PauliString(p))),
        )
        for p in labels
    )


def channel_signature(error):
    x, z = error & 65535, error >> 16
    return sum(
        (((x & zm).bit_count() ^ (z & xm).bit_count()) & 1) << i
        for i, (xm, zm) in enumerate(channel_masks())
    )

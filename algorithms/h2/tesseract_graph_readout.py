"""Fixed Tesseract output readout decoder, independent of Bell references.

This improves the terminal measured computation. It does not correct a live
quantum output, change heralding, or estimate isolated arbitrary-input gate error.
Uncorrectable syndromes count as computation failures, never as removed shots.
"""

from functools import lru_cache

from src.graph_factory.applications import logical_pauli
from src.graph_factory.core import inputs


@lru_cache(None)
def checks(axis):
    if axis not in ("X", "Z"):
        raise ValueError("Unknown readout basis")
    return tuple(
        sum(1 << q for q, c in enumerate(s[1:]) if c == axis)
        for s in inputs()["center"]
        if axis in s and set(s[1:]) <= {axis, "_"}
    )


def syndrome(word, axis):
    return sum(((word & mask).bit_count() & 1) << j for j, mask in enumerate(checks(axis)))


@lru_cache(None)
def single_bit_table(axis):
    table = {}
    for q in range(16):
        value = syndrome(1 << q, axis)
        if value == 0 or value in table:
            raise ValueError("Code no longer has unique single-bit syndromes")
        table[value] = 1 << q
    return table


def decode_output(data_word, basis):
    if type(data_word) is not int or not 0 <= data_word < 65536 or basis not in (0, 1):
        raise ValueError("Need the sixteen output bits and X/Z setting")
    axis = "X" if basis == 0 else "Z"
    value = syndrome(data_word, axis)
    correction = 0 if value == 0 else single_bit_table(axis).get(value)
    return dict(
        syndrome=value,
        correctable=correction is not None,
        correction=correction,
        corrected_word=data_word ^ correction if correction is not None else None,
    )


@lru_cache(None)
def logical_masks(axis):
    return tuple(
        sum(1 << q for q, v in enumerate(logical_pauli(axis, j, width=16)) if v) for j in range(4)
    )


def score_teleport_readout(registers):
    if not registers["accepted"]:
        return None
    word = registers["terminal"]
    basis = registers["coin"]
    axis = "X" if basis == 0 else "Z"
    decoded = decode_output(word & 65535, basis)
    raw_wrong = [
        j
        for j, mask in enumerate(logical_masks(axis))
        if ((word & mask).bit_count() & 1) != ((word >> (16 + j)) & 1)
    ]
    if not decoded["correctable"]:
        return dict(
            **decoded,
            computation_bad=1,
            wrong_logical_bits=None,
            raw_logical_bad=int(bool(raw_wrong)),
        )
    # Only this scoring step reads references, after correction is fixed.
    wrong = [
        j
        for j, mask in enumerate(logical_masks(axis))
        if ((decoded["corrected_word"] & mask).bit_count() & 1) != ((word >> (16 + j)) & 1)
    ]
    return dict(
        **decoded,
        computation_bad=int(bool(wrong)),
        wrong_logical_bits=wrong,
        raw_logical_bad=int(bool(raw_wrong)),
    )

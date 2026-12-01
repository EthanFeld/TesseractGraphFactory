"""X-center check masks and the corresponding physical readout syndrome."""

from functools import lru_cache

from .core import inputs


@lru_cache(None)
def x_checks():
    return tuple(
        sum(1 << q for q, c in enumerate(label[1:]) if c == "X")
        for label in inputs()["center"]
        if "X" in label and set(label[1:]) <= {"X", "_"}
    )


def syndrome(word):
    return sum(((word & check).bit_count() % 2) << i for i, check in enumerate(x_checks()))

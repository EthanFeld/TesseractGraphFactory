"""Local constructors for the graph-factory and control circuits."""

from functools import lru_cache

from algorithms.h2.compact_graph_factory import (
    CompactGraphProgram,
    recipes,
    wasm_bank,
)
from algorithms.h2.compact_graph_factory import (
    train_recovery as old_train,
)
from algorithms.h2.tesseract_graph_program import GraphProgram
from algorithms.h2.yield_graph_factory import YieldGraphProgram, train_recovery

NAMES = ("shared_post", "old_post", "direct_post", "fault_post")


@lru_cache(None)
def tables():
    """Preserve all three decoder-bank entries and their original indices."""
    indices = recipes()["rows8"]
    return [
        train_recovery(indices, "axis"),
        train_recovery(indices, "last_axis"),
        old_train(indices),
    ]


class DirectControl(GraphProgram):
    def wasm(self):
        return wasm_bank(tables(), self.patterns)


def base_constructor(name):
    if name == "graph_cz":
        return DirectControl("graph_cz", "resource_dfe")
    indices = recipes()["rows8"]
    if name == "old_flagged8":
        return CompactGraphProgram(indices, tables=tables(), which=2, name=name)
    if name not in ("shared_axis", "last_axis"):
        raise ValueError("Undeclared experimental arm")
    return YieldGraphProgram(
        indices,
        strategy="axis" if name == "shared_axis" else "last_axis",
        tables=tables(),
        which=("shared_axis", "last_axis").index(name),
        name=name,
    )


def constructor(name):
    """Build a post-herald factory or a control circuit."""
    if name not in NAMES:
        raise ValueError("Undeclared arm")
    if name == "fault_post":
        return YieldGraphProgram(
            recipes()["rows8"],
            strategy="axis",
            tables=tables(),
            which=0,
            source_fault=[("Z", 0), ("Z", 8)],
            name=name,
        )
    base = {"shared": "shared_axis", "old": "old_flagged8", "direct": "graph_cz"}[
        name.split("_")[0]
    ]
    program = base_constructor(base)
    program.name = name
    return program

"""Tests use actual native circuits, Wasm and separately serialized TKET replay."""

import copy

import pytest

from algorithms.h2.tesseract_graph_factory import specification
from algorithms.h2.tesseract_graph_program import GraphProgram, observed_bad, replay_graph, variants
from algorithms.h2.tesseract_graph_validation import GraphReplay


@pytest.mark.parametrize("name", list(variants()))
@pytest.mark.parametrize("mode", ["resource", "teleport"])
def test_ideal_and_independent_serialization(tmp_path, name, mode):
    f = tmp_path / "program"
    m = GraphProgram(name, mode).export(f)
    assert m["runtime_qubits"] <= 56
    v = GraphReplay(f)
    for seed in range(8):
        r = replay_graph(f, seed)["registers"]
        assert r["accepted"] == 1
        assert observed_bad(m, r) == 0
        v.validate(r)
    # Journal corruption is rejected before it becomes scientific evidence.
    corrupted = copy.deepcopy(r)
    corrupted["accepted"] ^= 1
    with pytest.raises(ValueError):
        v.validate(corrupted)


@pytest.mark.parametrize("name", ["partial_A", "partial_AB", "full_A", "full_B", "full_AB"])
def test_checks_detect_preparation_fault_without_terminal_filter(tmp_path, name):
    selected = {q for check in variants()[name]["checks"] for q in check}
    for q in range(16):
        f = tmp_path / f"fault-{q}"
        GraphProgram(name, source_fault=("Z", q)).export(f)
        for seed in range(2):
            r = replay_graph(f, seed)["registers"]
            assert r["resource_ready"] == int(q not in selected)
            assert r["accepted"] == r["resource_ready"]
        GraphReplay(f).validate(r)


def test_common_module_and_early_abort(tmp_path):
    first = GraphProgram(
        "partial_AB", "teleport", source_fault=("Z", specification()["colors"][0][1])
    )
    patterns = first.patterns
    second = GraphProgram("direct21", "teleport", patterns)
    assert first.wasm()[1] == second.wasm()[1]
    f = tmp_path / "reject"
    first.export(f)
    r = replay_graph(f, 31)
    assert r["registers"]["accepted"] == 0
    assert r["online_costs"] == [0, 0, 0]
    assert not any(x["stage"].startswith("online_") for x in r["ledger"])
    assert r["costs"][1] > 21
    GraphReplay(f).validate(r["registers"])

import json
from types import SimpleNamespace

import pytest
import stim
import wasmtime
from pytket import Circuit

from algorithms.h2.compact_graph_factory import (
    audit,
    compile_instrument,
    record_key,
    sample,
    structural_counts,
)
from algorithms.h2.native_backend import offline_backend
from algorithms.h2.precision_faults import catalog, replay
from algorithms.h2.tesseract_graph_program import observed_bad, replay_graph, wasm_runtime
from algorithms.h2.tesseract_graph_validation import GraphReplay
from algorithms.h2.yield_graph_factory import program, squash_native
from src.graph_factory.simulation import gate_circuit


def test_squashed_native_stages_preserve_the_complete_clifford_tableau():
    from algorithms.h2.compact_graph_factory import extraction, recipes
    from src.graph_factory.core import published_preparation

    for operations in (
        published_preparation(False, logical_plus=False),
        extraction(recipes()["rows8"], True),
    ):
        circuits = []
        for ops in (operations, squash_native(operations)):
            c = stim.Circuit()
            for o in ops:
                c += gate_circuit(o["kind"], tuple(o["params"]), tuple(o["qubits"]))
            circuits.append(c)
        assert stim.Tableau.from_circuit(circuits[0]) == stim.Tableau.from_circuit(circuits[1])


@pytest.mark.parametrize("strategy", ["axis", "last_axis"])
def test_shared_flags_preserve_target_and_every_incoming_single_pauli(strategy):
    p = program(strategy)
    ideal = sample(p, 256, 125609, ideal=True)
    assert ideal["accepted"] == 256 and ideal["accepted_bad"] == 0
    accepted = rejected = 0
    for axis in "XYZ":
        for q in range(16):
            r = sample(program(strategy, source_fault=(axis, q)), 2, 126007 + q, ideal=True)
            assert r["accepted_bad"] == 0, (axis, q, r)
            accepted += r["accepted"]
            rejected += 2 - r["accepted"]
    assert accepted + rejected == 96 and rejected > 0
    result = audit(p)
    assert result["accepted_nonzero_record_bad"] == 0
    assert result["outcomes"]["accepted_state_bad"] > 0


def test_actual_wasm_all_physical_records_and_fail_closed_unused_flag_bits():
    p = program("axis")
    engine, module = wasm_runtime(p.wasm()[1])
    store = wasmtime.Store(engine)
    f = wasmtime.Instance(store, module, []).exports(store)
    table = p.tables[0]
    for key in range(65536):
        args = [key & 255, key >> 8, 8, 0]
        assert f["compact_keep"](store, *args) == int(key in table)
        assert f["compact_frame"](store, *args) == table.get(key, 0)


@pytest.mark.parametrize("strategy", ["axis", "last_axis"])
@pytest.mark.parametrize("mode", ["resource_dfe", "teleport"])
def test_literal_exports_and_actual_recovery_consumption(tmp_path, strategy, mode):
    p = program(strategy, mode=mode, source_fault=[("Z", 0), ("Z", 8)])
    folder = tmp_path / (strategy + mode)
    m = p.export(folder)
    circuit = Circuit.from_dict(json.loads((folder / "program.json").read_text()))
    assert all(pred.verify(circuit) for pred in offline_backend().required_predicates)
    validator = GraphReplay(folder)
    for seed in range(6):
        r = replay_graph(folder, 127103 + seed, ideal=seed < 4)
        validator.validate(r["registers"])
        if seed < 4:
            assert r["registers"]["accepted"] and r["registers"]["graph_frame"] == 257
            assert r["resource_diagnostic"]["bad"] == 0
            assert observed_bad(m, r["registers"]) == 0
    corrupted = dict(r["registers"])
    corrupted["graph_frame"] ^= 1
    with pytest.raises(ValueError):
        validator.validate(corrupted)


def test_lower_size_and_executed_rejected_work_are_real():
    p = program("axis")
    c = structural_counts(p)
    assert c["entanglers"] == 69 and c["factory_qubits"] == 26
    assert c["physical_1q"] == 91 and c["helper_measurements"] == 10
    q = program("last_axis")
    d = structural_counts(q)
    assert d["entanglers"] == 61 and d["factory_qubits"] == 25
    assert d["physical_1q"] == 81 and d["helper_measurements"] == 9
    for p, n in ((p, 69), (q, 61)):
        r = sample(p, 4096, 128099)
        assert 0 < r["accepted"] < 4096
        assert r["executed_native_counts"][1] == n * 4096
        assert r["entanglers_per_accepted"] == n * 4096 / r["accepted"]
        for i in p.ir[: p.factory_stop]:
            if i["kind"] == "wasm":
                assert not {"sample", "terminal"}.intersection(i["args"])
                assert all(p.registers[arg] <= 16 for arg in i["args"])


def test_independent_forward_fault_injection_matches_shared_flag_reverse_decoder():
    p = program("axis")
    c, records, start = compile_instrument(p)
    protocol = SimpleNamespace(
        config={"readin": "zero"},
        circuit=c,
        diagnostic_start=start,
        stages=[],
        detector_masks=[1 << j for j in range(start)],
    )
    events = catalog(protocol)["events"]
    table = p.tables[0]
    recovered = [e for e in events if table.get(record_key(e["response"], records, 8), 0)]
    assert recovered
    for event in events[:: max(1, len(events) // 10)][:10] + recovered[:5]:
        result = replay(protocol, [event])
        assert result["matched"]
        key = record_key(result["detector"], records, 8)
        if key in table and key:
            assert result["observable"] ^ table[key] == 0

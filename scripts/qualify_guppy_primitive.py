"""Run the real Guppy/Selene primitive locally, including live-qubit consumption."""

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "packages/tesseract_graph_factory"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    build = out / "build"
    build.mkdir()
    os.environ.update(
        TEMP=str(build), TMP=str(build), ZIG_GLOBAL_CACHE_DIR=str(ROOT / ".cache-guppy-zig")
    )
    import wasmtime
    from guppylang.emulator import EmulatorBuilder

    from examples.guppy_primitive_validation import validate

    emu = (
        validate.emulator(26, builder=EmulatorBuilder().with_build_dir(build))
        .stabilizer_sim()
        .with_n_processes(1)
    )
    records = []
    for mask in (0, 257):
        for generator in range(16):
            rows = (
                emu.with_shots(8)
                .with_seed(20261114 + generator)
                .run(mode=0, generator=generator, fault_mask=mask, cap=1)
                .collated_shots()
            )
            assert all(
                r["accepted"] == [1] and r["passed"] == [1] and r["attempts"] == [1] for r in rows
            )
            records.append(
                dict(mode="all_generator_tests", fault_mask=mask, generator=generator, rows=rows)
            )
    for mode in (1, 3):
        for mask in (0, 257):
            rows = (
                emu.with_shots(32)
                .with_seed(20271114 + mask)
                .run(mode=mode, generator=0, fault_mask=mask, cap=1)
                .collated_shots()
            )
            field, expected = ("passed", [1]) if mode == 1 else ("link_passed", [1, 1, 1])
            assert all(r[field] == expected and r["accepted"] == [1] for r in rows)
            records.append(
                dict(
                    mode="entangled_input_rotation"
                    if mode == 1
                    else "three_entangled_input_rotations",
                    fault_mask=mask,
                    rows=rows,
                )
            )
    for cap, mask in ((0, 0), (3, 1)):
        rows = (
            emu.with_shots(8)
            .with_seed(20281114)
            .run(mode=0, generator=0, fault_mask=mask, cap=cap)
            .collated_shots()
        )
        assert all(r["accepted"] == [0] and r["attempts"] == [cap] for r in rows)
        records.append(dict(mode="bounded_failure", cap=cap, fault_mask=mask, rows=rows))
    decisions = (
        emu.with_shots(1)
        .run(mode=2, generator=0, fault_mask=0, cap=0)
        .collated_shots()[0]["decision"]
    )
    assert len(decisions) == 65536
    from algorithms.h2.factory_programs import constructor

    wasm = constructor("shared_post").wasm()[1]
    engine = wasmtime.Engine()
    store = wasmtime.Store(engine)
    funcs = wasmtime.Instance(store, wasmtime.Module(engine, wasm), []).exports(store)
    for key, (keep, frame) in enumerate(decisions):
        inputs = [key & 255, key >> 8, 8, 0]
        assert keep == funcs["compact_keep"](store, *inputs)
        assert frame == funcs["compact_frame"](store, *inputs)
    files = [
        "packages/tesseract_graph_factory/tesseract_graph_factory/primitive.py",
        "packages/tesseract_graph_factory/tesseract_graph_factory/metadata.json",
        "examples/guppy_primitive_validation.py",
        "scripts/qualify_guppy_primitive.py",
    ]
    report = dict(
        status="PASS",
        backend="Actual local Guppy 1.1.3 -> HUGR -> Selene stabilizer",
        complete_quantum_shots=400,
        graph_stabilizer_shots=256,
        single_port_entangled_input_shots=64,
        three_port_entangled_input_shots=64,
        bounded_failure_shots=16,
        compiled_decoder_inputs_checked=65536,
        wasm_sha256=hashlib.sha256(wasm).hexdigest(),
        source_sha256={p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in files},
        quantum_records=records,
        compiled_decision_sha256=hashlib.sha256(json.dumps(decisions).encode()).hexdigest(),
        hardware_jobs=0,
        hosted_emulator_jobs=0,
        syntax_jobs=0,
        limitations="New Guppy binding is local-only. Integer lookup is compiled Guppy, not a Wasm foreign call. Ideal tests do not qualify hardware scheduling or noisy gate fidelity.",
    )
    (out / "qualification.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {k: v for k, v in report.items() if k not in ("quantum_records", "source_sha256")},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()

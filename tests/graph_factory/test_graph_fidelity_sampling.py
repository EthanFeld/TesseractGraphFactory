import random

import stim
import wasmtime

from algorithms.h2.graph_fidelity_sampling import descriptor
from algorithms.h2.tesseract_graph_factory import graph_generators
from algorithms.h2.tesseract_graph_program import (
    GraphProgram,
    observed_bad,
    replay_graph,
    wasm_runtime,
)
from algorithms.h2.tesseract_graph_validation import GraphReplay


def test_stabilizer_products_and_actual_wasm(tmp_path):
    p = GraphProgram("partial_AB", "resource_dfe")
    f = tmp_path / "dfe"
    m = p.export(f)
    engine, module = wasm_runtime((f / "decoder.wasm").read_bytes())
    store = wasmtime.Store(engine)
    functions = wasmtime.Instance(store, module, []).exports(store)
    gens = graph_generators()
    rng = random.Random(72)
    for seed in [
        0,
        65535,
        *[1 << q for q in range(16)],
        *[rng.randrange(65536) for _ in range(1024)],
    ]:
        target = stim.PauliString(16)
        for q in range(16):
            if seed >> q & 1:
                target *= gens[q]
        d = descriptor(seed)
        assert all(int(functions[k](store, seed)) == value for k, value in d.items())
        letters = "".join(
            "Y"
            if d["dfe_y"] >> q & 1
            else "X"
            if d["dfe_x"] >> q & 1
            else "Z"
            if d["dfe_mask"] >> q & 1
            else "I"
            for q in range(16)
        )
        assert stim.PauliString(("-" if d["dfe_sign"] else "+") + letters) == target
    v = GraphReplay(f)
    for seed in range(32):
        r = replay_graph(f, seed)["registers"]
        assert r["accepted"] == 1 and observed_bad(m, r) == 0
        v.validate(r)

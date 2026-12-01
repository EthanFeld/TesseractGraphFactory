# WebAssembly decoder

The shared-flag factory measures eight syndrome bits and two flags with
the graph qubits still live. The table is generated from a circuit-level
single-Pauli fault catalog, rather than from device outcomes.

| Export | Input | Output |
|---|---|---|
| `compact_keep` | Syndrome, flags, check width, table index | 1 for an accepted signature, otherwise 0 |
| `compact_frame` | Same inputs | A sixteen-bit Z-correction mask, or 0 for an absent entry |
| `dfe_x`, `dfe_y`, `dfe_mask`, `dfe_sign` | Stabilizer label | Basis, parity mask and sign for the optional terminal assay |

The lookup key is `syndrome | (flags << width)`. The primary table has
23 accepted signatures. A zero signature is accepted with no correction.
Syndrome 5 with flags 0 returns frame 257 and selects Z corrections on graph
qubits 0 and 8. The terminal assay has no role in the keep or frame decision.

The [decoder source](../algorithms/h2/compact_graph_factory.py) emits Wasm
text and assembles the binary. The [test suite](../tests/graph_factory/test_yield_graph_factory.py)
checks all 65,536 packed syndrome/flag combinations and exercises local
fault injection. The [local demo](../scripts/demo.py) exports its circuits,
Wasm and synthetic records to the output directory.

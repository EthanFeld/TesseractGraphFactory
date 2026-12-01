# Graph factory architecture

The circuit prepares a Tesseract-based state, converts it to a connected
16-vertex graph, and measures helper qubits while leaving the graph live.
A decoder maps the helper syndrome and flags to a keep decision and a
physical Z-correction mask. A separate terminal stabilizer assay can test
an accepted graph. It is not used for admission or correction.

```mermaid
flowchart TD
    P["Prepare Tesseract graph"] --> M["Measure eight syndromes and two flags"]
    M --> D["Decode in Wasm"]
    D --> K{"Keep graph?"}
    K -- No --> R["Discard or retry"]
    K -- Yes --> C["Apply indicated Z corrections"]
    C --> G["Return live graph"]
    G --> A["Optional terminal assay"]
```

## Sources and implementation

The [Tesseract preparation paper](https://arxiv.org/abs/2409.04628v2)
and the [reference encoding circuit](../reference/encoding_9a.stim)
describe the starting state. The [graph specification](../algorithms/h2/tesseract_graph_factory.py)
derives the graph generators and local Clifford conversion.
The [native shared-flag factory](../algorithms/h2/yield_graph_factory.py)
uses 26 qubits and 69 native entangling gates per preparation attempt.
It derives the fixed recovery table from a modeled single-Pauli fault catalog.

[Tket serialization](../algorithms/h2/tesseract_graph_program.py)
exports the circuit, the Wasm binary, and an explicit classical controller.
[GraphReplay](../algorithms/h2/tesseract_graph_validation.py) checks that
the serialized circuit and controller agree on caller-supplied measurement
records. The [local demo](../scripts/demo.py) creates synthetic records.

The [Guppy interface](guppy-primitive.md) implements a compiled lookup
equivalent to the Wasm table and exposes an accepted graph to live-qubit
consumers. Its optional extraction returns three disjoint graph edges.

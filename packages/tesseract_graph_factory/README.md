# Tesseract graph factory for Guppy

The reusable Guppy binding exposes live graph resources and rotation consumers.
Installation uses Python 3.12:

```text
pip install ./packages/tesseract_graph_factory
```

```python
from guppylang import guppy
from guppylang.std.angles import pi
from guppylang.std.quantum import qubit, h, measure
from tesseract_graph_factory import graph_resource, rz_via_graph

@guppy
def application() -> None:
    maybe_graph, attempts = graph_resource(3)
    if maybe_graph.is_some():
        graph = maybe_graph.unwrap()
        data = qubit()
        h(data)
        result = rz_via_graph(data, graph, pi / 2)
        measure(result)
    else:
        maybe_graph.unwrap_nothing()
        # The caller decides whether to retry, return failure or abort.
```

`graph_resource(max_attempts)` returns `(Option[array[qubit,16]], attempts)`.
Accepted graph qubits remain live and belong to the caller. Rejected attempts
are reset before retry; exhausted attempts are discarded and return `nothing`.
The counter includes every attempt. A cap below one returns nothing with zero
attempts. Peak factory allocation is 26 qubits, plus the caller's other live
qubits. This factory prepares a **known resource**.

`prepare_once(data)` overwrites a borrowed 16-qubit array and returns
`(keep, syndrome, flags, correction_frame)`. Consumers must check `keep` before
using its output as an accepted resource. `extract_edge(graph)` consumes the
16-qubit graph by Z-measuring 14 vertices, handles measurement byproducts, and
returns the live two-qubit graph edge 0--5. `rz_via_graph` consumes an unknown
input and a graph, teleports Rz(theta), and returns the output qubit. The angle
rotation executes online. Native direct Rz uses zero two-qubit entanglers;
the rotation port uses one online CZ and two measurements.

For higher resource utilization, `extract_links(graph)` instead Z-measures ten
vertices and returns six live qubits: edges (1,5), (2,10), (3,15), in that order.
Pair adjacent entries and pass each pair to `rz_via_link(input, edge, theta)`.
One factory graph then supports **three** arbitrary-angle rotation consumers.
The ports share the original graph's resource-error state.
The [three-port example](../../docs/guppy-primitive.md) guards resource use on
acceptance.

The generated factory uses 69 ZZPhase gates, 91 PhasedX gates and a fixed
23-signature decoder. The Guppy binding implements compiled lookup logic,
rather than calling Wasm. It releases the helper qubits after measurement.

See the [Guppy guide](../../docs/guppy-primitive.md) for the local validation
procedure.

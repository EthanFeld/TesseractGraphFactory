# Reusable Guppy graph-factory primitive

The [installable package](../packages/tesseract_graph_factory/README.md) turns the
current factory into a composable Guppy function returning **live qubits**.
Python 3.12 and Guppy 1.1.3 are the tested versions.

```text
pip install ./packages/tesseract_graph_factory
```

```python
from guppylang import guppy
from guppylang.std.angles import pi
from guppylang.std.builtins import array, output
from guppylang.std.quantum import qubit, h, measure
from tesseract_graph_factory import graph_resource, extract_links, rz_via_link

@guppy
def use_factory() -> None:
    resource, attempts = graph_resource(3)
    output("attempts", attempts)
    if resource.is_some():
        links = extract_links(resource.unwrap())
        for port in range(3):
            data = qubit()
            h(data)
            edge = array(links.take(2*port), links.take(2*port+1))
            result = rz_via_link(data, edge, pi/2)
            output("result", measure(result))
        links.discard_all_taken()
    else:
        resource.unwrap_nothing()
```

The application allocates its consumer input **after** successful preparation.
Every rejected attempt is counted. Return types enforce ownership: consumers
must use or discard every live qubit, and must handle exhausted retries.

| Function | Contract |
|---|---|
| `graph_resource(cap)` | `(Option[array[qubit,16]], attempts)`; 26-qubit peak factory returning a live graph |
| `prepare_once(data)` | Overwrite a borrowed 16-qubit array; return `(keep, syndrome, flags, frame)` |
| `extract_links(graph)` | Consume the graph, Z-delete ten vertices with byproduct correction, return six qubits representing three disjoint edges |
| `extract_edge(graph)` | Single-port convenience extraction of edge0--5; uses one full graph |
| `rz_via_link(input, edge, theta)` | Consume input/edge, return live Rz(theta) output with measurement feed-forward |
| `rz_via_graph(input, graph, theta)` | Single-port convenience wrapper |

The 69-entangler/91-pulse Tesseract preparation and shared-flag extraction are
generated from the locally generated controller. The fixed integer decoder is
compiled **Guppy logic**. The locally generated Wasm
remains the source of equivalence checks. Helpers are destructively measured
and released; barriers are omitted in this binding.

## Local verification

The Python tests verify extraction geometry and rotation-consumer behavior,
including arbitrary-input measurement branches. To run the compiled Guppy
qualification with a working local Selene/Zig environment:

```sh
uv run --frozen --group hardware python -m scripts.qualify_guppy_primitive --output guppy-qualification
```

This compiles local simulations, checks the keep/frame outputs against Wasm
and writes a new simulation receipt. It does not submit a device job.

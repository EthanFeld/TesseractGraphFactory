# Tesseract Graph Factory

A 16-qubit graph-state factory built from the Tesseract code. The circuit
measures eight syndrome bits and two flags while preserving the graph.
A WebAssembly decoder returns a keep decision and a correction mask.
The [Guppy package](packages/tesseract_graph_factory/README.md) exposes
accepted graphs as live qubits and can extract three independent rotation
ports from one graph.

This public edition contains the implementation, synthetic simulation and
replay tools, and independent application resource models. It contains no
provider measurements, job metadata, or hardware-derived results. Model and
simulation outputs are not measurements of hardware performance.

## Try it locally

Use Python 3.12 and uv 0.9.18 or later. From the repository root:

```sh
uv sync --frozen --group hardware
uv run --frozen --group hardware python -m scripts.demo --output demo-output
uv run --frozen --group hardware python -m pytest --import-mode=importlib -q tests/graph_factory resource_estimates/common
```

The demo generates an ordinary circuit and a deliberately fault-injected one,
simulates both locally, then replays their synthetic measurement records
through the serialized controller and Wasm. It uses no provider credentials.
The dependency group named `hardware` supplies the optional backend SDK used
by local gate-set validation. The example does not contact or submit to it.

- [Architecture](docs/architecture.md) explains the preparation and control loop.
- [Wasm decoder](docs/decoder.md) documents the keep/frame interface.
- [Guppy guide](docs/guppy-primitive.md) shows how to consume live graph qubits.
- [Application resource estimates](resource_estimates/README.md) describe the
  separate modular trapped-ion timing model.

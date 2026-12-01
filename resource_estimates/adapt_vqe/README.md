# Molecular energy with ADAPT-VQE

ADAPT-VQE builds a molecular trial state by selecting operators from measured
gradients, then reoptimizing the growing state. This **12-qubit LiH** example
contains a recorded 34-excitation fermionic ADAPT trajectory and its full declared
finite measurement plan: screening, parameter-shift evaluations, rejected
optimizer evaluations, state preparation and destructive Pauli readout.

The graph factory overlaps remote-resource preparation with the local circuit.
Both routes use the same trajectory, measurement plan and placement with
**58 allocated physical-interface ions**. The ledger charges local readout
basis gates and destructive Pauli measurements separately.

| Metric per complete recorded measurement plan | On-demand preparation | Graph factory |
|---|---:|---:|
| Modeled quantum execution latency | 232,092 years | 165,421 years |
| Live-data source waiting | 218,373 years | 151,701 years |
| Total executed optical attempts | 5.43 × 10¹⁷ | 5.75 × 10¹⁷ |
| Measurement-state preparations | 341.9 billion | 341.9 billion |

**28.73% less modeled quantum latency** (approximate Monte Carlo 95% interval:
28.45–29.01%), with **5.82% more optical attempts**. Both routes start empty
and receive the same memory allocation; the factory holds up to four accepted
resources per link in advance. Costs include all declared evaluations and
executed source attempts. One year is 365.25 days.
[Supply and accounting model](../README.md).

The declared measurement plan requires **165,421 years** with factory supply
on this interface profile. The saved ideal trajectory has energy error
8.81 × 10⁻⁶ Ha. Its recorded operator selections, screening evaluations,
parameter shifts and optimizer evaluations determine the finite invocation
counts. Timing uses exact operator-prefix buckets with the saved final angles
and angle-independent service costs.
The current placement counts **57,418,853,240,000 cross-module rotations**.
The original measurement plan's partition and count are retained separately
under `validation.source_measurement_plan`.
[Primitive and finite ADAPT contracts](../common/formal/README.md) ·
[Timing model and accounting](../README.md#model-and-accounting).

[Evidence, measurement totals and timing trials](evidence.json) · [Explicit circuit prefixes](program.jsonl.gz)

Algorithm: [Grimsley et al., ADAPT-VQE](https://arxiv.org/abs/1812.11173v2).
Industrial context: [electronic structure and drug-metabolism chemistry](https://pmc.ncbi.nlm.nih.gov/articles/PMC9499570/).

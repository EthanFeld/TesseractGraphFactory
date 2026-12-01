# Application resource estimates

**Graph factories reduce modeled quantum execution time by 25–46% across five
selected application workloads on a modular trapped-ion architecture.** The
improvement comes from preparing entangled resources in parallel with useful
computation, then assembling and consuming them when a remote operation needs
them. Optical preparation work increases; time and total work are reported
separately.

These five workloads cover three algorithm families: QAOA, phase estimation
(QPE), and ADAPT-VQE. Literal circuits, finite invocation counts and recorded
scheduling trials define each benchmark.

The [worked chemistry demonstration](chemistry_qpe/future-demo.md) develops one
useful-output target in full: 1.6-mHa phase estimation, an exact finite confidence
budget, a recycled-ancilla program and complete trapped-ion resource ledgers.

![Quantum execution time and optical preparation work](figures/overview.png)

## Results

Both routes execute the same complete circuit, with the same placement,
native local gates, allocated interface space and input/output contract.
**On-demand preparation** starts a resource request when its consumer needs
it. The **graph factory** maintains up to four accepted link resources per
needed edge, overlapping preparation with other operations. All trials start
with empty inventory.

| Application and implementation | On-demand time | Factory time | Time reduction | Optical-attempt increase | Interface ions |
|---|---:|---:|---:|---:|---:|
| [Energy: commitment QAOA](energy_qaoa/README.md), 64 variables | 56.37 s | 30.30 s | **46.24%** | 3.68% | 106 |
| [Routing: TSP QAOA](routing_qaoa/README.md), 9 cities / 64 variables | 407.60 s | 236.25 s | **42.04%** | 8.67% | 106 |
| [Chemistry: LiH QPE](chemistry_qpe/README.md), 12 data + 5 phase qubits | 14.70 h | 9.63 h | **34.48%** | 7.26% | 75 |
| [Chemistry: ADAPT-VQE](adapt_vqe/README.md), full recorded trace | 232,092 yr | 165,421 yr | **28.73%** | 5.82% | 58 |
| [Materials: Hubbard QPE](materials_qpe/README.md), 32 data + 5 phase qubits | 90.77 min | 67.94 min | **25.16%** | 32.40% | 89 |

Means use four paired stochastic-source trials. Years use 365.25 days.
The comparison concerns quantum execution, including source waits and the
declared measurements; classical optimization and processing time is
additional. With equal allocated ions, the fractional reduction in resident
ion-time equals the time reduction. Interface ions allocate data registers,
resource memory, optical-network ions, cat workspace and readout ports.

The QAOA rows each produce one raw sample from a fixed eight-layer circuit.
Chemistry QPE returns a spectral sample on a 0.7854-Ha phase grid; materials
QPE uses a 4πt grid. ADAPT includes its full 341,909,120,000-state-preparation
measurement budget, producing a factory runtime of 165,421 years in this
profile. Each percentage applies to the linked literal program and its
declared invocation count.

## Why the factory helps

Remote Pauli rotations consume a small entangled cat graph assembled from
heralded ion–ion Bell links. Network photons establish the links; ions hold
the computational state and stored resources. Link generation is stochastic.
Preparing resources during local work and earlier remote operations reduces
the time live data waits for the next link. Finite inventory also absorbs
some variation in link latency.

The energy circuit places each time period in one module. The routing
circuit places neighboring route positions together. Both policies use these
same placements, so their comparison isolates resource supply. Native
within-module operations remain charged. The factory changes the schedule
of preparation and consumption; both routes execute the same algorithm
queries on the declared modular topology.

The source stops at the final coherent operation. Failed heralds, rejected
transfers, executed retries, expired and unused resources, partial final
attempts, resets, readout, correction, transport/cooling and dynamical
decoupling all remain in total work. Total work also includes factory
resources left unused at the end of the program.

## Model and accounting

The [scheduler](common/model.py) and [native-gate adapter](common/backend.py)
define a four-module star with only required links enabled. The profile uses
1.168-µs optical attempts with herald probability 0.000141, 200-µs bursts and
2.254-ms cooling. Other declared clocks are 315-µs CNOT, 300-µs native ZZ/MS,
5-µs single-ion operations, 500-µs readout, 450-µs reset and 1-ms move/cool.
Stored resources expire after one second. The 7.4-ms decoupling interval and
all conditional corrections are charged when executed. The adapter prices
a within-module Pauli rotation of weight greater than two as two 300-µs
collective MS gates plus three 5-µs single-ion clocks.

The profile combines modular-ion experimental ingredients, including
[Main et al.](https://arxiv.org/abs/2407.00835v1), into a four-module timing
scenario. Set clocks and source probabilities in `IonProfile` and rerun the
estimator to evaluate another profile. Angle-independent service times permit
ADAPT prefix buckets to share timing representatives; the saved trace includes all
executed screening, parameter-shift and optimizer evaluations.

Each workload directory contains:

- `README.md`: problem, implementation, results and output contract.
- `program.jsonl.gz`: literal Pauli rotations, coherent controls, preparation,
  inverse transforms and finite invocation counts.
- `evidence.json`: all four trials, source seeds, timing breakdowns, executed
  work counters, per-batch online work and space allocations.

`comparison.*.mean_total_executed_work` includes preparation and consumption.
`mean_online_data_and_consumer_work` and `mean_source_and_resource_work`
separately expose the two work ledgers. Individual executed counters remain
available in each trial's batches. Requested outputs are
weighted by their justified success probabilities, counting rejected whole
attempts. The QAOA and QPE output contracts count raw bitstrings and spectral
samples. Cost per valid solution or ground-state result requires the
corresponding application success probability.

The comparison is `1 − mean(factory seconds)/mean(on-demand seconds)`.
Paired jackknife standard errors in each receipt describe Monte Carlo
variation in this model. The approximate intervals quantify variation across
four trials at the fixed hardware-profile parameters.

## Correctness and accuracy

[Independent local checks](common/test_selected.py) cover circuit semantics,
coherent identity phases in complete QPE, QAOA objectives, the ADAPT state and
measurement plan, and exact sparse Fock-space probes of the selected Hubbard
Hamiltonian. Exact program fingerprints bind the estimates to their literal
circuits. Shared data and builders live in [common](common/selected.py).

The [Lean proof package](common/formal/README.md) checks direct and
graph-assisted Pauli-rotation channels and finite ADAPT/QPE program
composition. Its 23 fixed contracts preserve arbitrary inputs, external
references, executed measurement branches and terminal probabilities for the
specified ideal graph consumer. The proofs establish semantic replacement;
the scheduler calculates timing, and the numerical checks evaluate the
application circuits.

**Tesseract remains the target code.** The timing ledger covers a physical
modular Bell/cat interface. Logical encoding, QEC, arbitrary-angle synthesis,
physical source/gate errors and classical application runtime are outside
this cost model. The evidence stores resource purity, arbitrary-input gate
error, consumed-CCZ logical error and measured computation error as `null`.
The [three-port Guppy primitive](../docs/guppy-primitive.md) supplies a local
consumer interface. Its circuit is distinct from this timing model.
The resource comparison here measures on-demand preparation against factory
supply for the same quantum program.

## Reproduce locally

From the repository root, using Python 3.12:

```text
python -m pip install -r resource_estimates/requirements.txt
python -m pytest resource_estimates/common --import-mode=importlib
python -m resource_estimates.run --output resource_estimates/replication --trials 4
python -m resource_estimates.render --results resource_estimates/replication
```

The estimator refuses an existing output directory. Use `--case energy_qaoa`
to reproduce one workload. Each coherent program is scheduled in full.
Repeated independent ADAPT shots use
their recorded finite counts. The figure renderer reads all five receipts
from `--results` and writes that run's plots and CSV into its `figures` folder.
The same run's manifest records hashes for those outputs and its renderer
snapshot. Chart captions use the trial counts in the selected receipts.
Lean setup and its pinned dependencies are documented in the
[proof guide](common/formal/README.md).

[Machine-readable summary](figures/summary.csv) ·
[Source and evidence hashes](manifest.json)

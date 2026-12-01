# Energy scheduling with QAOA

Generator commitment balances operating and startup costs against electricity
demand. This example implements a simplified commitment objective for **16
generators over four periods**, encoded as 64 binary variables. Eight explicit
QAOA cost/mixer layers produce one raw sample at fixed parameters. The objective
contains running costs, startup transitions and a quadratic demand penalty.

The graph factory overlaps remote-resource preparation with the circuit's
ongoing local work. Both routes use the same period-based placement of variables,
native operations and **106 allocated physical-interface ions**. The comparison
therefore measures source scheduling at a fixed placement.

| Metric per sampling circuit | On-demand preparation | Graph factory |
|---|---:|---:|
| Modeled quantum execution latency | 56.37 s | 30.30 s |
| Live-data source waiting | 52.48 s | 26.42 s |
| Total executed optical attempts | 4.53 million | 4.69 million |

**46.24% less modeled quantum latency** (approximate Monte Carlo 95% interval:
45.12–47.35%), with **3.68% more optical attempts**. Both routes start empty
and receive the same memory allocation; the factory holds up to four accepted
resources per link in advance. Failed attempts, expired pairs and executed
corrections are included. [Supply and accounting model](../README.md).

The benchmark returns one 64-bit raw sample at fixed parameters. The
commitment objective contains running costs, startup transitions and a
quadratic demand penalty. A complete dispatch workflow adds ramping,
minimum-up/down constraints, continuous dispatch, parameter optimization
and a sampling-to-solution budget. Independent checks enumerate small
objective instances and compare their circuits with direct diagonal-cost
and tensor-mixer calculations.
[Timing model and accounting](../README.md#model-and-accounting).

[Evidence and timing trials](evidence.json) · [Explicit circuit program](program.jsonl.gz)
· [QAOA algorithm: Farhi, Goldstone and Gutmann](https://arxiv.org/abs/1411.4028v1)

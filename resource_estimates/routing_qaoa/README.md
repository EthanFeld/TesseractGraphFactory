# Route planning with QAOA

Route optimization is a standard logistics task. This implementation fixes the
depot in a **nine-city travelling-salesperson problem** and encodes the remaining
city/position choices in 64 binary variables. Its objective combines route length
with one-hot penalties for city visits and route positions. Eight explicit QAOA
cost/mixer layers produce one raw sample at fixed parameters.

The graph factory supplies remote resources while other circuit operations run.
Both routes use the same position-aware layout and **106 allocated
physical-interface ions**. The comparison isolates resource supply at this
shared layout.

| Metric per sampling circuit | On-demand preparation | Graph factory |
|---|---:|---:|
| Modeled quantum execution latency | 407.60 s | 236.25 s |
| Live-data source waiting | 386.67 s | 215.32 s |
| Total executed optical attempts | 32.60 million | 35.43 million |

**42.04% less modeled quantum latency** (approximate Monte Carlo 95% interval:
41.30–42.78%), with **8.67% more optical attempts**. Both routes start empty
and receive the same memory allocation; the factory holds up to four accepted
resources per link in advance. Failed attempts, expired pairs and executed
corrections are included. [Supply and accounting model](../README.md).

The benchmark returns one 64-bit raw sample at fixed parameters. A
route-solving workflow adds parameter optimization and the shot budget
determined by its valid-tour success probability. Independent checks
enumerate the small routing objective and compare small QAOA circuits with
direct diagonal-cost and tensor-mixer calculations.
[Timing model and accounting](../README.md#model-and-accounting).

[Evidence and timing trials](evidence.json) · [Explicit circuit program](program.jsonl.gz)
· [QAOA algorithm: Farhi, Goldstone and Gutmann](https://arxiv.org/abs/1411.4028v1)

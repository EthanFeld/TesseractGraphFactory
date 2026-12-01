# Correlated materials with phase estimation

The Fermi–Hubbard model is a standard quantum-simulation target for strongly
correlated electronic materials. This implementation uses a **doped 4 × 4 lattice
with 14 electrons**, 32 fermionic modes and five phase qubits. An exact-rational
Jordan–Wigner construction produces 145 Hamiltonian Pauli terms. The explicit
program prepares the declared product input, applies product-formula controlled
powers and finishes with the inverse Fourier transform and readout.

The graph factory produces remote resources ahead of their use. Both routes
execute the same program on the same placement with **89 allocated
physical-interface ions**.

| Metric per spectral sample | On-demand preparation | Graph factory |
|---|---:|---:|
| Modeled quantum execution latency | 90.77 min | 67.94 min |
| Live-data source waiting | 85.15 min | 62.31 min |
| Total executed optical attempts | 408.13 million | 540.36 million |

**25.16% less modeled quantum latency** (approximate Monte Carlo 95% interval:
24.70–25.62%), with **32.40% more optical attempts**. Both routes start empty
and receive the same memory allocation; the factory holds up to four accepted
resources per link in advance. Expired resources and all executed attempts
remain in total work. [Supply and accounting model](../README.md).

The output is a spectral sample on a **4πt energy grid** from the declared
14-electron product occupation. Independent sparse Fock-space checks compare
the selected 32-mode Hamiltonian with direct fermionic action on basis probes.
For `m` phase bits, the controlled-unitary count is `2^m − 1`.
[Primitive and QPE contracts](../common/formal/README.md) ·
[Timing model and accounting](../README.md#model-and-accounting).

[Evidence, construction checks and timing trials](evidence.json) · [Explicit circuit program](program.jsonl.gz)

Primary baselines: [Campbell, early fault-tolerant Hubbard simulations](https://arxiv.org/abs/2012.09238v4)
and [Kan and Symons, resource-optimized Hubbard and superconductor simulations](https://arxiv.org/abs/2411.02160v2).
These sources provide optimized Hubbard simulation methods. This benchmark
schedules its own explicit Pauli product-formula program.

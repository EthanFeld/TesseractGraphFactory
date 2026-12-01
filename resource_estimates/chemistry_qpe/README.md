# Molecular energy with phase estimation

Electronic-energy calculations support molecular and catalyst research. This
example implements coherent phase estimation for **LiH on 12 data qubits and
five phase qubits**, using a shared 631-term Hamiltonian and an explicit Strang
product formula. The program includes Hartree–Fock preparation, all 31 controlled
unitary calls, controlled scalar phases, the inverse Fourier transform and
terminal measurements.

The graph factory overlaps remote-resource production with ongoing computation.
Both routes execute the same controlled rotations on the same placement with
**75 allocated physical-interface ions**.

The [worked future demonstration](future-demo.md) extends this reference to a
1.6-mHa energy target and a complete five-shot estimator. It supplies the
controlled program, exact success calculation, trapped-ion sensitivity sweep
and future service requirements.

| Metric per spectral sample | On-demand preparation | Graph factory |
|---|---:|---:|
| Modeled quantum execution latency | 14.70 h | 9.63 h |
| Live-data source waiting | 13.92 h | 8.85 h |
| Total executed optical attempts | 5.14 billion | 5.51 billion |

**34.48% less modeled quantum latency** (approximate Monte Carlo 95% interval:
34.37–34.58%), with **7.26% more optical attempts**. Both routes start empty
and receive the same memory allocation; the factory holds up to four accepted
resources per link in advance. All executed preparation attempts and retries
are counted. [Supply and accounting model](../README.md).

The independent 225-dimensional unitary reference agrees to a residual of
9.78 × 10⁻¹⁵; the recorded product-formula operator error is 1.26 × 10⁻⁴.
The output is a spectral sample on a **0.7854-Ha phase grid**. The saved ideal
reference records **97.86% ground-state weight** for the Hartree–Fock input.
For `m` phase bits, the controlled-unitary count is `2^m − 1`.
[Primitive and QPE contracts](../common/formal/README.md) ·
[Timing model and accounting](../README.md#model-and-accounting).

[Evidence, reference checks and timing trials](evidence.json) · [Explicit circuit program](program.jsonl.gz)

Industrial context: [electronic structure and drug-metabolism chemistry](https://pmc.ncbi.nlm.nih.gov/articles/PMC9499570/).
Modern algorithm baseline: [Low et al., spectrum amplification](https://arxiv.org/abs/2502.15882v1).
Low et al. provide a factorized chemistry method. The implementation timed
here uses the explicit 631-term Pauli Hamiltonian and Strang product formula.

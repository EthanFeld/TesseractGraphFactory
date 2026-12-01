# Future demo: chemical-accuracy phase estimation

**Return a LiH ground-state energy within 1.6 mHa with at least 99% success,
and compare the complete quantum cost with on-demand and factory supply.**
The worked instance gives an exact reference for an accuracy-budgeted chemistry
workflow. The industrial destination is larger active-space catalyst and
P450 drug-metabolism calculations. LiH is the validation instance for that
workflow; each larger Hamiltonian has its own compilation and accuracy budget.

## Fully specified output

| Contract | Value |
|---|---:|
| Molecule register | 12 modes; four electrons, two of each spin |
| Independent reference sector | 225 basis states |
| Classical reference ground energy | -7.880982314825690 Ha |
| Returned quantity | Median of five independently prepared QPE energy samples |
| Energy tolerance | 0.0016 Ha = 1.6 mHa |
| Phase precision | 15 bits, one recycled phase ancilla |
| Live algorithm register | 13 qubits |
| Base evolution time | 0.25 Ha^-1 |
| Strang subdivisions per base U | 4 |
| Base-U calls per QPE shot | 32,767 |
| Base-U calls across the complete experiment | 163,835 |
| Compiled Pauli rotations per controlled-U body | 10,048 |
| Compiled Pauli rotations across the experiment | 1,646,214,080 |
| Ideal median success probability | 99.6290638071% |
| Allocated total nonideal failure | 0.5% |
| Success bound under the qualified-service contract | 99.1290638071% |

All five energy samples enter the median. The algorithm performs no terminal
energy postselection and no retry conditioned on the classical reference.
Optical failures, rejected source transfers and expired inventory are charged
within resource preparation. The runtime tables describe the expected quantum
execution time of the complete five-shot experiment, rather than a hard deadline.
The complete distribution, precision scan and reference residuals are saved in
[accuracy.json](future-demo-results/accuracy.json).

## Hamiltonian and accuracy calculation

The [Hamiltonian](../common/data/lih-pauli-hamiltonian.json) supplies exact dyadic
Pauli coefficients. The numerical implementation reconstructs all 631 retained
terms and independently checks the stored sector matrix. The exact discarded
coefficient L1 sum is 6.47746e-15 Ha.

Fix the energy offset to the identity coefficient before choosing precision:

```text
c = -4.087119676453726 Ha
U = Strang_4(exp(-i * 0.25 * (H - c I)))
E(y) = c - 2*pi*principal(y / 2^15) / 0.25
```

`principal` maps phases into [-1/2, 1/2). The exact nonidentity coefficient
L1 sum gives `tau * ||H-cI|| <= 3.09229239018 < 25/8 < pi`, establishing the
alias-free energy window. The offset comes from the input Hamiltonian; the
FCI ground energy is used only to evaluate the returned answer.

The independent matrix calculation gives a product-formula unitary error norm
of 1.25896323808e-4. The eigenphase-distance conversion gives a 0.503585 mHa
spectral energy bound. One phase-grid spacing is 0.766990 mHa; their sum,
including coefficient truncation, is 1.270576 mHa. The actual ground-energy
bias in this reference calculation is 0.00734672 mHa.

The calculation retains all 225 Hartree-Fock eigenbranch weights. It sums the
finite-QPE distribution's lower and upper energy tails, then evaluates the two
exact binomial median tails for five independent shots. The ideal failure
probability is 0.0037093619294254. Adding the allocated 0.005 implementation
failure gives the stated success bound. The 15-bit point is the first scanned
precision satisfying the one-grid-plus-systematic budget; the scan also records
the lower-cost instance-calibrated 14-bit alternative.

[future_accuracy.py](future_accuracy.py) performs the calculation.
[Accuracy tests](../common/test_future_qpe_accuracy.py) check reconstruction,
phase signs, energy unwrapping, probability normalization and median tails.
The semiclassical branch probabilities agree with coherent QPE to
1.78e-15 on the five- and eight-bit independent checks. The construction follows
[Griffiths and Niu's semiclassical Fourier transform](https://arxiv.org/abs/quant-ph/9511007).

## Complete program and factory schedule

The literal [controlled-U body](future-demo-results/controlled-U.json) has 13
wires. It implements 5,024 controlled Pauli rotations as 10,048 ordinary Pauli
IR entries, paired with I/Z support on the control wire. The schedule counter
`complete_program_controlled_Pauli_rotations` counts these compiled IR entries. A finite loop executes its powers 2^14 through 1. Each bit round prepares
the phase ancilla, applies the controlled power, applies the accumulated phase
feedback when its angle is nonzero, then measures the ancilla. All measurement
outcomes contribute to the feedback probabilities. The expected number of
executed nonzero adaptive Rz updates is 13.2570281655 per shot.

The allocation uses four modules: `[phase,0,1,2]`, `[3,4,5]`, `[6,7,8]` and
`[9,10,11]`. Both supply policies allocate the same 71 physical-interface ions:
13 algorithm ions, 24 resource-memory ions, six network ions, 14 cat-workspace
ions and 14 readout ions. These interface counts describe the timing scenario.
The future fault-tolerant backend must separately supply its Tesseract encoding,
qualified logical operations and synthesis resources.

On-demand supply starts a resource request at its consumer. Factory supply
prepares resources concurrently and stores up to four accepted Bell links per
required edge. Each complete base-U invocation starts with empty inventory.
At its end, production stops, all executed source prefixes are charged, and
source/workspace qubits are flushed and reset. **The molecule and phase ancilla
remain coherent across these boundaries.** Only the phase-bit rounds and new
complete QPE shots reset the algorithm registers specified by the protocol.

These explicit boundaries make the full expected cost additive: 163,835 complete
oracle-window costs plus five complete preparation/feedback/readout sequences.
Each window schedules all 10,048 rotations. Preparation rejects, expired and
unused pairs, conditional corrections, dynamical decoupling and boundary resets
remain in total work. The initial molecule reset overlaps the first phase-ancilla
reset; the final molecule discard has its own reset clock.

The [coherent compiler test](../common/test_future_qpe_compilation.py) compares
the complete controlled body on both control branches against the independent
shifted unitary, including relative phase and sector leakage. Its state-norm
residual is 3.61e-14. [Schedule tests](../common/test_future_qpe_schedule.py)
check live-state preservation, branch-weighted feedback, source failures,
Bell-pair conservation and finite-program aggregation. The existing
[23 Lean contracts](../common/formal/README.md) prove the ideal direct/graph
Pauli-channel replacement used by this consumer; numerical chemistry checks
supply the Hamiltonian and finite-precision validation.

## Resource result

![Complete chemical-accuracy QPE resource comparison](future-demo-results/overview.png)

| Complete five-shot experiment | On-demand supply | Factory supply |
|---|---:|---:|
| Declared modular-ion profile | 3,067.38 days | 2,080.41 days |
| Future service-clock target | 50.133 days | 25.573 days |
| Future-target live-data source waiting | 33.864 days | 9.304 days |
| Future-target local/assembly floor | 16.269 days | 16.270 days |
| Future-target allocated ion-seconds | 307,536,044 | 156,876,127 |
| Future-target optical attempts | 1.571405e12 | 1.572032e12 |
| Consumed Bell pairs, either profile | 3,544,078,720 | 3,544,078,720 |
| Allocated physical-interface ions | 71 | 71 |

At the future service-clock target, factory supply reduces quantum time and
allocated ion-time by **48.989%**, saving **24.560 days**, with **0.0399% more
optical attempts**. The paired Monte Carlo interval for the time reduction is
48.895–49.083%. The base profile gives a 32.176% time reduction. Every profile
uses 16 complete paired oracle-window trials and the exact finite invocation
count. The intervals quantify uncertainty in the estimated scheduling mean at
fixed inputs; the profile sweep evaluates parameter sensitivity.

The future target sets the herald probability to 0.002256, 16 times the base
0.000141. It sets cooling, reset, CNOT, ZZ/MS, single-ion, readout, feedback and
move/cool service durations to one tenth of the base profile. For example:
31.5-us CNOT, 30-us ZZ/MS, 0.5-us single-ion, 50-us readout, 45-us reset,
0.5-us feedback, 100-us move/cool and 225.4-us recooling. Optical attempt and
burst clocks remain 1.168 us and 200 us; storage lifetime remains one second.
These are explicit future engineering targets for the resource comparison.
The base clocks and modular networking model follow the declared scenario
motivated by [Main et al.](https://arxiv.org/abs/2407.00835v1).

| Sensitivity point | Time reduction | Optical-work increase |
|---|---:|---:|
| Base profile | 32.18% | 10.48% |
| Herald probability x0.25 | 25.39% | 41.47% |
| Herald probability x4 | 40.41% | 1.74% |
| Herald probability x16 | 51.58% | 0.166% |
| Herald probability x64 | 30.98% | 0.139% |
| Storage lifetime 100 ms | 24.80% | 38.72% |
| Storage lifetime 10 seconds | 32.52% | 0.198% |
| Future service-clock target | 48.99% | 0.0399% |

The full [schedule and work ledgers](future-demo-results/schedule.json) report
online work alongside total-work counters, source waits, physical
allocation and the local-gate floor. Correct-output-normalized quantum time
uses the complete-experiment success bound; it includes all five shots and
performs no correctness-conditioned retry. Common classical median processing
is recorded separately from quantum execution time.

## Qualification targets for the future machine

The complete nonideal budget is 0.005: 0.0025 for algorithm rotation channels,
0.001 for logical memory, 0.001 for angle-synthesis channel distance and 0.0005
for preparation/reset/readout. A sufficient uniform target across the declared
algorithm rotations is **1.519e-12 effective channel error per rotation** and
**6.075e-13 synthesis channel distance per rotation**. These targets include
source and consumer faults in the qualified arbitrary-input channel.

The [graph factory](../../docs/architecture.md) and
[Guppy primitive](../../docs/guppy-primitive.md) provide the preparation,
decoder and live-consumer implementation path. The Guppy extraction supplies
three physical graph edges per accepted 16-qubit graph. A future network adapter
must qualify transfer/fusion and logical Bell/cat delivery, including its joint
resource-error state. Its measured service clocks, decoder latency, yield and
arbitrary-input channel error become inputs to this experiment's ledger.

Progression to the future demonstration has four completion gates:

1. **Local numerical gate:** reconstruct the Hamiltonian, verify phase/median
   accuracy and reproduce the controlled program and resource receipts.
2. **Consumer gate:** verify direct and graph-assisted arbitrary-input channels,
   external-reference behavior and actual decoder/controller branches.
3. **Trapped-ion service gate:** measure accepted resource supply, storage,
   network transfer, complete consumer channel and decoder latency on the proposed
   module layout. Count every executed reject, retry and correction.
4. **Logical-program gate:** supply the encoding/synthesis mapping, satisfy the
   allocated error budgets, execute all five complete QPE shots and evaluate the
   returned median against the independently stored reference.

The industrial extension replaces LiH with a published larger active-space
Hamiltonian, regenerates the oracle and state-preparation analysis, and repeats
the same accuracy and cost protocol. [Goings et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9499570/)
provide the P450 chemistry motivation and application-scale resource context.

## Reproduce locally

From the repository root in the documented Python 3.12 environment:

```powershell
python -m pip install -r resource_estimates/requirements.txt
$futureResults = "resource_estimates/chemistry_qpe/my-future-demo"
python -m resource_estimates.chemistry_qpe.future_demo --output $futureResults --trials 16
python -m resource_estimates.chemistry_qpe.future_plot --results $futureResults
$env:GRAPH_FACTORY_FUTURE_RESULTS = $futureResults
python -m pytest resource_estimates/common/test_future_qpe_accuracy.py resource_estimates/common/test_future_qpe_compilation.py resource_estimates/common/test_future_qpe_schedule.py resource_estimates/common/test_future_qpe_evidence.py --import-mode=importlib
Remove-Item Env:GRAPH_FACTORY_FUTURE_RESULTS
```

Choose a new output directory. Generation, plotting and receipt checks use that
same directory. The result includes the full oracle, exact
phase distributions, all complete scheduling trials, profile inputs, source
hashes and separate work ledgers. [Hashes](future-demo-results/manifest.json)
bind the current result files and implementation.

# Ideal graph-consumer verification

This proof package checks **23 fixed contracts** for direct and graph-assisted
Pauli rotations and finite ADAPT/QPE programs. It contains the complete local
source dependency closure.

The direct circuit computes a parity, rotates it and uncomputes. The graph
instrument consumes an ideal cat resource, measures its leaves, adjusts the
root rotation and physically applies the required Pauli correction. Lean
checks the exact branch amplitudes, normalization and resulting density
channel on arbitrary inputs and external references. Coherent controls retain
their relative phases. Finite programs with reset, measurements and classical
feedback preserve the same terminal probabilities; QPE includes literal
controlled powers, phase preparation and inverse Fourier transformation.

These ideal semantic contracts prove replacement of direct Pauli-rotation
channels by the specified graph consumer. The five workload estimates use
numerical circuit checks and a separate timing model. Source quality,
Tesseract consumed-CCZ error, optimizer convergence and chemistry accuracy
are separate experimental or numerical endpoints.

`NewHamiltonianSpec`, `QPESpecification` and `FactorySpecification/Proof`
provide finite registers, Fourier definitions and graph algebra.

## Reproduction

The toolchain is Lean **4.8.0**. `lakefile.lean` pins Mathlib to commit
`b5eba595428809e96f3ed113bc7ba776c5f801ac`. From this directory, use a
Lean/Elan installation to prepare and build the package:

```powershell
lake update
lake exe cache get
lake build
```

To use an existing installation, provide its executable and Mathlib
directory explicitly:

```powershell
& ./check.ps1 -LeanExe 'C:/path/to/lean.exe' -MathlibRoot 'C:/path/to/mathlib'
```

The equivalent environment variables are `GRAPH_FACTORY_LEAN_BIN` and
`GRAPH_FACTORY_MATHLIB`. The script is independent of the repository location.
`-CheckImportedProofs` additionally rechecks imported proof terms for the
audit modules. The saved verification record
states which mode was actually run and identifies source and tool hashes.

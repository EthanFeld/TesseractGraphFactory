import PauliRotationProof

noncomputable section
open scoped BigOperators ComplexConjugate
open NewP450Hamiltonian P450FactoryKernel IonPauliRotation

example : ∀ width root leaves,
    sourceCircuit width root leaves = hadamardAmplitude * ghzNumerator width root leaves :=
  source_preparation

example : ∀ (width : Nat) (Reference : Type) (word : Word width)
    (input : IonPauliRotation.Input width Reference), pauli word (pauli word input) = input :=
  @pauli_twice

example : DirectCircuitContract := direct_circuit
example : CorrectedBranchContract := corrected_branch
example : BranchMassContract := branch_mass
example : DensityChannelContract := density_channel

example : ∀ (width : Nat) (Reference : Type) [Fintype Reference] (word : Word width)
    (angles : Bool → ℝ) (input : IonPauliRotation.Input width Reference),
    IonPauliRotation.stateMass (pauliRotation word angles input) = IonPauliRotation.stateMass input :=
  @rotation_mass

example : ∀ (width : Nat) (Reference : Type) [Fintype Reference] (word : Word width)
    (angles : Bool → ℝ) (input : IonPauliRotation.Input width Reference),
    (∑ outcome : Bool, ∑ leaves : Bits width,
      IonPauliRotation.stateMass (IonPauliRotation.correctedBranch word angles leaves outcome input)) =
        IonPauliRotation.stateMass input := @IonPauliRotation.complete_instrument

example : ∀ (width : Nat) (Reference : Type) (word : Word width) (theta : ℝ)
    (leaves : Bits width) (outcome : Bool) (input : IonPauliRotation.Input width Reference)
    (control : Bool) (bits : Bits width) (reference : Reference),
    IonPauliRotation.correctedBranch word (controlledAngles theta) leaves outcome input control bits reference =
      (branchFactor width * sign (outcome && parity leaves)) *
        (if control then pauliRotation word (fun _ => theta) input control bits reference
         else input control bits reference) := @controlled_graph_branch

example : ∀ (width : Nat),
    (∑ outcome : Bool, ∑ leaves : Bits width,
      ‖branchFactor width * sign (outcome && parity leaves)‖ ^ 2) = (1 : ℝ) :=
  branch_weights_complete

example : ∀ (width : Nat) (Reference : Type) [Fintype Reference] (scalar : ℂ)
    (input : IonPauliRotation.Input width Reference),
    IonPauliRotation.stateMass (fun control bits reference => scalar * input control bits reference) =
      ‖scalar‖ ^ 2 * IonPauliRotation.stateMass input := @stateMass_scale

example : ∀ (width : Nat) (Reference : Type) (word : Word width) (angles : Bool → ℝ)
    (scalar : ℂ) (input : IonPauliRotation.Input width Reference),
    pauliRotation word angles (fun control bits reference => scalar * input control bits reference) =
      fun control bits reference => scalar * pauliRotation word angles input control bits reference :=
  @rotation_scale

example : ∀ (width : Nat) (Reference : Type) (word : Word width) (angles : Bool → ℝ)
    (first second : IonPauliRotation.Input width Reference),
    pauliRotation word angles (first + second) =
      pauliRotation word angles first + pauliRotation word angles second := @rotation_add

example : ∀ (width : Nat) (Reference : Type) [Fintype Reference] (word : Word width)
    (angles : Bool → ℝ) (input : IonPauliRotation.Input width Reference),
    IonPauliRotation.stateMass input = 1 →
    (∑ outcome : Bool, ∑ leaves : Bits width,
      (IonPauliRotation.correctionCount word outcome : ℝ) *
        IonPauliRotation.stateMass (IonPauliRotation.correctedBranch word angles leaves outcome input)) =
      (weight word : ℝ) / 2 := @executed_correction_expectation

#print axioms IonPauliRotation.source_preparation
#print axioms IonPauliRotation.pauli_twice
#print axioms IonPauliRotation.direct_circuit
#print axioms IonPauliRotation.corrected_branch
#print axioms IonPauliRotation.branch_mass
#print axioms IonPauliRotation.density_channel
#print axioms IonPauliRotation.rotation_mass
#print axioms IonPauliRotation.complete_instrument
#print axioms IonPauliRotation.controlled_graph_branch
#print axioms IonPauliRotation.branch_weights_complete
#print axioms IonPauliRotation.stateMass_scale
#print axioms IonPauliRotation.rotation_scale
#print axioms IonPauliRotation.rotation_add
#print axioms IonPauliRotation.executed_correction_expectation

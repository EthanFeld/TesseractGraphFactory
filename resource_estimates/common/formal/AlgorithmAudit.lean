import AlgorithmComposition

noncomputable section
open scoped BigOperators ComplexConjugate
open NewP450Hamiltonian IonPauliRotation IonAlgorithmComposition

example : ∀ (width : Nat) (Reference Outcome : Type)
    [Fintype Reference] [DecidableEq Outcome]
    (program : Algorithm width Reference Outcome)
    (input : State width Reference) (target : Outcome),
    factoryProbability program input target = directProbability program input target :=
  @finite_algorithm_probability

example : ∀ (width : Nat) (Reference Outcome : Type)
    [Fintype Reference] [DecidableEq Outcome]
    (program : Algorithm width Reference Outcome)
    (input : State width Reference) (target : Outcome),
    directProbability program input target = idealProbability program input target :=
  @direct_algorithm_target

example : ∀ (width : Nat) (Reference Outcome : Type)
    [Fintype Reference] [DecidableEq Outcome]
    (program : Algorithm width Reference Outcome)
    (input : State width Reference) (target : Outcome),
    factoryProbability program input target = idealProbability program input target :=
  @factory_algorithm_target

example : ∀ (width : Nat) (Reference : Type) [Fintype Reference]
    (initial : Bits width) (ansatz : ADAPTHistory width → RotationBlock width)
    (basis : ADAPTHistory width → State width Reference →ₗ[ℂ] State width Reference)
    (stop : ADAPTHistory width → Bool) (shots : Nat) (history target : ADAPTHistory width)
    (input : State width Reference),
    factoryProbability (adaptiveShots initial ansatz basis stop shots history) input target =
      idealProbability (adaptiveShots initial ansatz basis stop shots history) input target :=
  @finite_adapt_policy_target

example : ∀ (width : Nat) (Reference : Type) [Fintype Reference]
    (phaseBits : Nat) (steps : RotationBlock width) (input : Bits width → Reference → ℂ)
    (outcome : Fin (2 ^ phaseBits)),
    factoryProbability (qpeProgram phaseBits steps) (qpeInitial phaseBits input) outcome =
      idealProbability (qpeProgram phaseBits steps) (qpeInitial phaseBits input) outcome :=
  @complete_qpe_target

example : ∀ (width : Nat) (Reference Outcome : Type)
    [Fintype Reference] [DecidableEq Outcome] (steps : RotationBlock width) (count : Nat)
    (tail : Algorithm width Reference Outcome) (input : State width Reference) (target : Outcome),
    directProbability (repeatedControlledBlock steps count tail) input target =
      directProbability tail ((controlledBlockMap steps ^ count) input) target :=
  @direct_controlled_power_operator

example : ∀ (width : Nat) (Reference Outcome : Type)
    [Fintype Reference] [DecidableEq Outcome] (steps : RotationBlock width) (count : Nat)
    (tail : Algorithm width Reference Outcome) (input : State width Reference) (target : Outcome),
    factoryProbability (repeatedControlledBlock steps count tail) input target =
      directProbability tail ((controlledBlockMap steps ^ count) input) target :=
  @factory_controlled_power_operator

example : ∀ (width size : Nat) (Reference : Type)
    (input : State width (Fin size × Reference)) (control : Bool)
    (bits : Bits width) (outcome : Fin size) (reference : Reference),
    inverseFourierGate size input control bits (outcome, reference) =
      P450QPE.inverseFourier size (fun index => input control bits (index, reference)) outcome :=
  @inverseFourierGate_apply

example : ∀ (width size : Nat) (Reference : Type) (bit : Nat)
    (input : State width (Fin size × Reference)),
    copyPhaseControl bit (copyPhaseControl bit input) = input := @copyPhaseControl_twice

#print axioms IonAlgorithmComposition.finite_algorithm_probability
#print axioms IonAlgorithmComposition.direct_algorithm_target
#print axioms IonAlgorithmComposition.factory_algorithm_target
#print axioms IonAlgorithmComposition.finite_adapt_policy_target
#print axioms IonAlgorithmComposition.complete_qpe_target
#print axioms IonAlgorithmComposition.direct_controlled_power_operator
#print axioms IonAlgorithmComposition.factory_controlled_power_operator
#print axioms IonAlgorithmComposition.inverseFourierGate_apply
#print axioms IonAlgorithmComposition.copyPhaseControl_twice

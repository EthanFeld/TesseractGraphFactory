import PauliRotationProof
import QPESpecification

/-!
Finite algorithm replacement for ADAPT-VQE and phase-estimation programs.

The direct semantics executes the proved direct circuit.  The factory
semantics executes every corrected graph branch and marginalizes its
internal readout.  Shared linear operations and external measurements are
identical.  Classical continuations may depend on every external outcome.
No claim about chemistry accuracy, optimization convergence, physical noise,
or scheduling cost is contained in this file.
-/

noncomputable section
open scoped BigOperators ComplexConjugate

namespace IonAlgorithmComposition
open IonPauliRotation NewP450Hamiltonian P450FactoryKernel

abbrev State (width : Nat) (Reference : Type) := IonPauliRotation.Input width Reference

def directStep {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (input : State width Reference) : State width Reference :=
  directCircuit word angles input false

theorem directStep_eq {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (input : State width Reference) :
    directStep word angles input = pauliRotation word angles input := by
  funext control bits reference
  exact direct_circuit width Reference word angles input false control bits reference

theorem rotation_smul {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (scalar : ℂ) (input : State width Reference) :
    pauliRotation word angles (scalar • input) = scalar • pauliRotation word angles input := by
  funext control bits reference
  simp only [pauliRotation, pauli, Pi.smul_apply, smul_eq_mul]
  ring

theorem directStep_smul {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (scalar : ℂ) (input : State width Reference) :
    directStep word angles (scalar • input) = scalar • directStep word angles input := by
  simp only [directStep_eq, rotation_smul]

theorem mass_smul {width : Nat} {Reference : Type} [Fintype Reference]
    (scalar : ℂ) (input : State width Reference) :
    IonPauliRotation.stateMass (scalar • input) =
      ‖scalar‖ ^ 2 * IonPauliRotation.stateMass input := by
  unfold IonPauliRotation.stateMass
  simp only [Pi.smul_apply, smul_eq_mul, norm_mul, mul_pow]
  simp_rw [Finset.mul_sum]

def branchScalar (width : Nat) (leaves : Bits width) (root : Bool) : ℂ :=
  branchFactor width * sign (root && parity leaves)

theorem branch_as_smul {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (leaves : Bits width) (root : Bool)
    (input : State width Reference) :
    correctedBranch word angles leaves root input =
      branchScalar width leaves root • directStep word angles input := by
  funext control bits reference
  rw [directStep_eq]
  exact corrected_branch width Reference word angles leaves root input control bits reference

theorem branch_scalar_weights (width : Nat) :
    (∑ root : Bool, ∑ leaves : Bits width, ‖branchScalar width leaves root‖ ^ 2) = 1 := by
  simp only [branchScalar, norm_mul, sign_norm, mul_one, branchFactor_norm_square]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_bool, bits_card, nsmul_eq_mul]
  push_cast
  rw [pow_succ]
  field_simp
  ring

inductive Algorithm (width : Nat) (Reference Outcome : Type) where
  | finish (outcome : Outcome)
  | shared (gate : State width Reference →ₗ[ℂ] State width Reference)
      (next : Algorithm width Reference Outcome)
  | rotate (word : Word width) (angles : Bool → ℝ)
      (next : Algorithm width Reference Outcome)
  | measure (count : Nat)
      (branches : Fin count → State width Reference →ₗ[ℂ] State width Reference)
      (next : Fin count → Algorithm width Reference Outcome)

def directProbability {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome] :
    Algorithm width Reference Outcome → State width Reference → Outcome → ℝ
  | .finish outcome, input, target =>
      if outcome = target then IonPauliRotation.stateMass input else 0
  | .shared gate next, input, target => directProbability next (gate input) target
  | .rotate word angles next, input, target =>
      directProbability next (directStep word angles input) target
  | .measure count branches next, input, target =>
      ∑ branch : Fin count, directProbability (next branch) (branches branch input) target

def factoryProbability {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome] :
    Algorithm width Reference Outcome → State width Reference → Outcome → ℝ
  | .finish outcome, input, target =>
      if outcome = target then IonPauliRotation.stateMass input else 0
  | .shared gate next, input, target => factoryProbability next (gate input) target
  | .rotate word angles next, input, target =>
      ∑ root : Bool, ∑ leaves : Bits width,
        factoryProbability next (correctedBranch word angles leaves root input) target
  | .measure count branches next, input, target =>
      ∑ branch : Fin count, factoryProbability (next branch) (branches branch input) target

theorem direct_probability_smul {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome]
    (program : Algorithm width Reference Outcome) (scalar : ℂ)
    (input : State width Reference) (target : Outcome) :
    directProbability program (scalar • input) target =
      ‖scalar‖ ^ 2 * directProbability program input target := by
  induction program generalizing input with
  | finish outcome =>
      simp only [directProbability]
      split_ifs <;> simp [mass_smul]
  | shared gate next ih =>
      simpa only [directProbability, map_smul] using ih (gate input)
  | rotate word angles next ih =>
      simpa only [directProbability, directStep_smul] using ih (directStep word angles input)
  | measure count branches next ih =>
      simp only [directProbability, map_smul, ih]
      rw [Finset.mul_sum]

theorem finite_algorithm_probability {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome]
    (program : Algorithm width Reference Outcome)
    (input : State width Reference) (target : Outcome) :
    factoryProbability program input target = directProbability program input target := by
  induction program generalizing input with
  | finish outcome => rfl
  | shared gate _next ih => exact ih (gate input)
  | rotate word angles _next ih =>
      simp only [factoryProbability, directProbability, ih, branch_as_smul,
        direct_probability_smul]
      simp_rw [← Finset.sum_mul]
      rw [branch_scalar_weights, one_mul]
  | measure count branches next ih =>
      simp only [factoryProbability, directProbability, ih]

abbrev RotationBlock (width : Nat) := List (Word width × ℝ)

def rotationBlock {width : Nat} {Reference Outcome : Type}
    (steps : RotationBlock width) (tail : Algorithm width Reference Outcome) :
    Algorithm width Reference Outcome :=
  steps.foldr (fun step next => .rotate step.1 (fun _ => step.2) next) tail

def controlledBlock {width : Nat} {Reference Outcome : Type}
    (steps : RotationBlock width) (tail : Algorithm width Reference Outcome) :
    Algorithm width Reference Outcome :=
  steps.foldr (fun step next => .rotate step.1 (controlledAngles step.2) next) tail

def repeatedControlledBlock {width : Nat} {Reference Outcome : Type}
    (steps : RotationBlock width) : Nat → Algorithm width Reference Outcome →
    Algorithm width Reference Outcome
  | 0, tail => tail
  | count + 1, tail => controlledBlock steps (repeatedControlledBlock steps count tail)

theorem finite_rotation_sequence_probability {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome] (steps : RotationBlock width)
    (tail : Algorithm width Reference Outcome) (input : State width Reference) (target : Outcome) :
    factoryProbability (rotationBlock steps tail) input target =
      directProbability (rotationBlock steps tail) input target :=
  finite_algorithm_probability _ _ _

theorem controlled_power_probability {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome] (steps : RotationBlock width) (count : Nat)
    (tail : Algorithm width Reference Outcome) (input : State width Reference) (target : Outcome) :
    factoryProbability (repeatedControlledBlock steps count tail) input target =
      directProbability (repeatedControlledBlock steps count tail) input target :=
  finite_algorithm_probability _ _ _

def resetBasisBranch {width : Nat} {Reference : Type} (initial : Bits width)
    (observed : Bool × Bits width) : State width Reference →ₗ[ℂ] State width Reference where
  toFun input := fun control bits reference =>
    if control = false ∧ bits = initial then input observed.1 observed.2 reference else 0
  map_add' left right := by
    funext control bits reference
    by_cases condition : control = false ∧ bits = initial <;> simp [condition]
  map_smul' scalar input := by
    funext control bits reference
    by_cases condition : control = false ∧ bits = initial <;> simp [condition]

def dataProjection {width : Nat} {Reference : Type} (selected : Bits width) :
    State width Reference →ₗ[ℂ] State width Reference := by
  classical
  exact {
    toFun := fun input control bits reference => if bits = selected then input control bits reference else 0
    map_add' := by
      intro left right
      funext control bits reference
      by_cases condition : bits = selected <;> simp [condition]
    map_smul' := by
      intro scalar input
      funext control bits reference
      by_cases condition : bits = selected <;> simp [condition] }

abbrev ADAPTHistory (width : Nat) := List (Fin (Fintype.card (Bits width)))

/- Each shot resets the data by actual rank-one Kraus branches, preserving
   the external reference. Classical policy may choose the complete ansatz,
   its angles, readout basis, and stopping decision from all previous shots. -/
def adaptiveShots {width : Nat} {Reference : Type} (initial : Bits width)
    (ansatz : ADAPTHistory width → RotationBlock width)
    (basis : ADAPTHistory width → State width Reference →ₗ[ℂ] State width Reference)
    (stop : ADAPTHistory width → Bool) : Nat → ADAPTHistory width →
      Algorithm width Reference (ADAPTHistory width)
  | 0, history => .finish history
  | remaining + 1, history =>
      if stop history then .finish history else
      .measure (Fintype.card (Bool × Bits width))
        (fun observed => resetBasisBranch initial ((Fintype.equivFin _).symm observed))
        (fun _ => rotationBlock (ansatz history)
          (.shared (basis history)
            (.measure (Fintype.card (Bits width))
              (fun observed => dataProjection ((Fintype.equivFin _).symm observed))
              (fun observed => adaptiveShots initial ansatz basis stop remaining (history ++ [observed])))))

theorem finite_adapt_policy_probability {width : Nat} {Reference : Type} [Fintype Reference]
    (initial : Bits width) (ansatz : ADAPTHistory width → RotationBlock width)
    (basis : ADAPTHistory width → State width Reference →ₗ[ℂ] State width Reference)
    (stop : ADAPTHistory width → Bool) (shots : Nat) (history target : ADAPTHistory width)
    (input : State width Reference) :
    factoryProbability (adaptiveShots initial ansatz basis stop shots history) input target =
      directProbability (adaptiveShots initial ansatz basis stop shots history) input target :=
  finite_algorithm_probability _ _ _

def phaseMatrixGate {width size : Nat} {Reference : Type}
    (matrix : Fin size → Fin size → ℂ) :
    State width (Fin size × Reference) →ₗ[ℂ] State width (Fin size × Reference) where
  toFun input := fun control bits reference =>
    ∑ index : Fin size, matrix reference.1 index * input control bits (index, reference.2)
  map_add' left right := by
    funext control bits reference
    simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib]
  map_smul' scalar input := by
    funext control bits reference
    simp only [Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro index _
    simp only [RingHom.id_apply]
    ring

def walshSign (phaseBits row column : Nat) : ℂ :=
  sign ((List.range phaseBits).foldl
    (fun accumulated bit => Bool.xor accumulated (row.testBit bit && column.testBit bit)) false)

def phaseHadamards {width : Nat} {Reference : Type} (phaseBits : Nat) :
    State width (Fin (2 ^ phaseBits) × Reference) →ₗ[ℂ]
      State width (Fin (2 ^ phaseBits) × Reference) :=
  phaseMatrixGate (fun row column => P450QPE.fourierScale (2 ^ phaseBits) *
    walshSign phaseBits row.val column.val)

def inverseFourierGate {width : Nat} {Reference : Type} (size : Nat) :
    State width (Fin size × Reference) →ₗ[ℂ] State width (Fin size × Reference) :=
  phaseMatrixGate (fun row column => P450QPE.fourierScale size *
    P450QPE.fourierKernel size row column)

theorem inverseFourierGate_apply {width size : Nat} {Reference : Type}
    (input : State width (Fin size × Reference)) (control : Bool)
    (bits : Bits width) (outcome : Fin size) (reference : Reference) :
    inverseFourierGate size input control bits (outcome, reference) =
      P450QPE.inverseFourier size (fun index => input control bits (index, reference)) outcome := by
  simp only [inverseFourierGate, phaseMatrixGate, LinearMap.coe_mk, AddHom.coe_mk,
    P450QPE.inverseFourier, smul_eq_mul, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro index _
  ring

/- The explicit auxiliary control receives one selected phase-register bit,
   controls the full repeated block, and is then uncopied. This avoids
   identifying a phase-relative scalar with an ignorable global phase. -/
def copyPhaseControl {width size : Nat} {Reference : Type} (bit : Nat) :
    State width (Fin size × Reference) →ₗ[ℂ] State width (Fin size × Reference) where
  toFun input := fun control bits reference =>
    input (Bool.xor control (reference.1.val.testBit bit)) bits reference
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

theorem copyPhaseControl_twice {width size : Nat} {Reference : Type} (bit : Nat)
    (input : State width (Fin size × Reference)) :
    copyPhaseControl bit (copyPhaseControl bit input) = input := by
  funext control bits reference
  change input (Bool.xor (Bool.xor control (reference.1.val.testBit bit))
    (reference.1.val.testBit bit)) bits reference = input control bits reference
  cases control <;> cases reference.1.val.testBit bit <;> rfl

def phaseProjection {width size : Nat} {Reference : Type} (selected : Fin size) :
    State width (Fin size × Reference) →ₗ[ℂ] State width (Fin size × Reference) where
  toFun input := fun control bits reference =>
    if reference.1 = selected then input control bits reference else 0
  map_add' left right := by
    funext control bits reference
    by_cases condition : reference.1 = selected <;> simp [condition]
  map_smul' scalar input := by
    funext control bits reference
    by_cases condition : reference.1 = selected <;> simp [condition]

def qpeControlledQueries {width : Nat} {Reference Outcome : Type} (phaseBits : Nat)
    (steps : RotationBlock width)
    (tail : Algorithm width (Fin (2 ^ phaseBits) × Reference) Outcome) :
    Algorithm width (Fin (2 ^ phaseBits) × Reference) Outcome :=
  (List.range phaseBits).foldr
    (fun bit next => .shared (copyPhaseControl bit)
      (repeatedControlledBlock steps (2 ^ bit) (.shared (copyPhaseControl bit) next))) tail

def qpeProgram {width : Nat} {Reference : Type} (phaseBits : Nat)
    (steps : RotationBlock width) :
    Algorithm width (Fin (2 ^ phaseBits) × Reference) (Fin (2 ^ phaseBits)) :=
  .shared (phaseHadamards phaseBits)
    (qpeControlledQueries phaseBits steps
      (.shared (inverseFourierGate (2 ^ phaseBits))
        (.measure (2 ^ phaseBits) (fun outcome => phaseProjection outcome)
          (fun outcome => .finish outcome))))

def qpeInitial {width : Nat} {Reference : Type} (phaseBits : Nat)
    (input : Bits width → Reference → ℂ) : State width (Fin (2 ^ phaseBits) × Reference) :=
  fun control bits reference =>
    if control = false ∧ reference.1.val = 0 then input bits reference.2 else 0

theorem complete_qpe_probability {width : Nat} {Reference : Type} [Fintype Reference]
    (phaseBits : Nat) (steps : RotationBlock width) (input : Bits width → Reference → ℂ)
    (outcome : Fin (2 ^ phaseBits)) :
    factoryProbability (qpeProgram phaseBits steps) (qpeInitial phaseBits input) outcome =
      directProbability (qpeProgram phaseBits steps) (qpeInitial phaseBits input) outcome :=
  finite_algorithm_probability _ _ _

/- The ideal target has the mathematical Pauli exponential at rotation nodes;
   it does not call either implementation. This separately verifies the
   direct implementation instead of only comparing two implementations. -/
def idealProbability {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome] :
    Algorithm width Reference Outcome → State width Reference → Outcome → ℝ
  | .finish outcome, input, target =>
      if outcome = target then IonPauliRotation.stateMass input else 0
  | .shared gate next, input, target => idealProbability next (gate input) target
  | .rotate word angles next, input, target =>
      idealProbability next (pauliRotation word angles input) target
  | .measure count branches next, input, target =>
      ∑ branch : Fin count, idealProbability (next branch) (branches branch input) target

theorem direct_algorithm_target {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome]
    (program : Algorithm width Reference Outcome) (input : State width Reference) (target : Outcome) :
    directProbability program input target = idealProbability program input target := by
  induction program generalizing input with
  | finish outcome => rfl
  | shared gate _next ih => exact ih (gate input)
  | rotate word angles next ih =>
      simp only [directProbability, idealProbability, directStep_eq, ih]
  | measure count branches next ih =>
      simp only [directProbability, idealProbability, ih]

theorem factory_algorithm_target {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome]
    (program : Algorithm width Reference Outcome) (input : State width Reference) (target : Outcome) :
    factoryProbability program input target = idealProbability program input target := by
  rw [finite_algorithm_probability, direct_algorithm_target]

theorem finite_adapt_policy_target {width : Nat} {Reference : Type} [Fintype Reference]
    (initial : Bits width) (ansatz : ADAPTHistory width → RotationBlock width)
    (basis : ADAPTHistory width → State width Reference →ₗ[ℂ] State width Reference)
    (stop : ADAPTHistory width → Bool) (shots : Nat) (history target : ADAPTHistory width)
    (input : State width Reference) :
    factoryProbability (adaptiveShots initial ansatz basis stop shots history) input target =
      idealProbability (adaptiveShots initial ansatz basis stop shots history) input target :=
  factory_algorithm_target _ _ _

theorem complete_qpe_target {width : Nat} {Reference : Type} [Fintype Reference]
    (phaseBits : Nat) (steps : RotationBlock width) (input : Bits width → Reference → ℂ)
    (outcome : Fin (2 ^ phaseBits)) :
    factoryProbability (qpeProgram phaseBits steps) (qpeInitial phaseBits input) outcome =
      idealProbability (qpeProgram phaseBits steps) (qpeInitial phaseBits input) outcome :=
  factory_algorithm_target _ _ _

def rotationLinear {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) : State width Reference →ₗ[ℂ] State width Reference where
  toFun := pauliRotation word angles
  map_add' := rotation_add word angles
  map_smul' scalar input := by
    simpa only [RingHom.id_apply] using rotation_smul word angles scalar input

def controlledBlockMap {width : Nat} {Reference : Type} : RotationBlock width →
    State width Reference →ₗ[ℂ] State width Reference
  | [] => LinearMap.id
  | step :: rest => (controlledBlockMap rest).comp
      (rotationLinear step.1 (controlledAngles step.2))

theorem direct_controlled_block_operator {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome] (steps : RotationBlock width)
    (tail : Algorithm width Reference Outcome) (input : State width Reference) (target : Outcome) :
    directProbability (controlledBlock steps tail) input target =
      directProbability tail (controlledBlockMap steps input) target := by
  induction steps generalizing input with
  | nil => rfl
  | cons step rest ih =>
      change directProbability (controlledBlock rest tail)
        (directStep step.1 (controlledAngles step.2) input) target = _
      rw [ih, directStep_eq]
      rfl

theorem controlled_block_false_identity {width : Nat} {Reference : Type}
    (steps : RotationBlock width) (input : State width Reference)
    (bits : Bits width) (reference : Reference) :
    controlledBlockMap steps input false bits reference = input false bits reference := by
  induction steps generalizing input with
  | nil => rfl
  | cons step rest ih =>
      change controlledBlockMap rest
        (pauliRotation step.1 (controlledAngles step.2) input) false bits reference = _
      rw [ih]
      exact controlled_false_identity step.1 step.2 input bits reference

theorem direct_controlled_power_operator {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome] (steps : RotationBlock width) (count : Nat)
    (tail : Algorithm width Reference Outcome) (input : State width Reference) (target : Outcome) :
    directProbability (repeatedControlledBlock steps count tail) input target =
      directProbability tail ((controlledBlockMap steps ^ count) input) target := by
  induction count generalizing input with
  | zero => simp [repeatedControlledBlock]
  | succ count ih =>
      change directProbability (controlledBlock steps (repeatedControlledBlock steps count tail))
        input target = _
      rw [direct_controlled_block_operator, ih, pow_succ]
      rfl

theorem factory_controlled_power_operator {width : Nat} {Reference Outcome : Type}
    [Fintype Reference] [DecidableEq Outcome] (steps : RotationBlock width) (count : Nat)
    (tail : Algorithm width Reference Outcome) (input : State width Reference) (target : Outcome) :
    factoryProbability (repeatedControlledBlock steps count tail) input target =
      directProbability tail ((controlledBlockMap steps ^ count) input) target := by
  rw [finite_algorithm_probability, direct_controlled_power_operator]

end IonAlgorithmComposition

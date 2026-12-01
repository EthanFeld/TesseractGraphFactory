import PauliRotationSpecification

noncomputable section
open scoped BigOperators ComplexConjugate

namespace IonPauliRotation
open NewP450Hamiltonian P450FactoryKernel

theorem xor_zero (width : Nat) (mask : Bits width) :
    xorBits mask (constantBits width false) = mask := by
  induction width with
  | zero => cases mask; rfl
  | succ width ih =>
    rcases mask with ⟨bit,bits⟩
    cases bit <;> simp [xorBits, constantBits, ih]

theorem xor_self (width : Nat) (mask : Bits width) :
    xorBits mask mask = constantBits width false := by
  induction width with
  | zero => rfl
  | succ width ih =>
    rcases mask with ⟨bit,bits⟩
    cases bit <;> simp [xorBits, constantBits, ih]

theorem xor_eq_zero_iff (width : Nat) (mask bits : Bits width) :
    xorBits mask bits = constantBits width false ↔ bits = mask := by
  constructor
  · intro equality
    have transformed := congrArg (fun value => xorBits mask value) equality
    simpa only [xorBits_twice, xor_zero] using transformed
  · rintro rfl
    exact xor_self width _

theorem source_preparation (width : Nat) (root : Bool) (leaves : Bits width) :
    sourceCircuit width root leaves = hadamardAmplitude * ghzNumerator width root leaves := by
  by_cases equality : leaves = constantBits width root
  · have transformed := (xor_eq_zero_iff width (constantBits width root) leaves).mpr equality
    simp [sourceCircuit, ghzNumerator, equality, transformed, xor_self]
  · have transformed : xorBits (constantBits width root) leaves ≠ constantBits width false := by
      intro contradiction
      exact equality ((xor_eq_zero_iff width (constantBits width root) leaves).mp contradiction)
    simp [sourceCircuit, ghzNumerator, equality, transformed]

theorem localFlip_twice (letter : Letter) (bit : Bool) :
    localFlip letter (localFlip letter bit) = bit := by
  cases letter <;> cases bit <;> rfl

theorem localPhase_product (letter : Letter) (bit : Bool) :
    localPhase letter bit * localPhase letter (localFlip letter bit) = 1 := by
  cases letter <;> cases bit <;> norm_num [localPhase, localFlip, sign, Complex.I_sq]

theorem localPhase_norm (letter : Letter) (bit : Bool) : ‖localPhase letter bit‖ = 1 := by
  cases letter <;> cases bit <;> norm_num [localPhase, sign]

theorem wordFlip_twice (width : Nat) (word : Word width) (bits : Bits width) :
    wordFlip word (wordFlip word bits) = bits := by
  induction width with
  | zero => cases bits; rfl
  | succ width ih =>
    rcases word with ⟨letter,word⟩
    rcases bits with ⟨bit,bits⟩
    simp only [wordFlip, localFlip_twice, ih]

theorem wordPhase_product (width : Nat) (word : Word width) (bits : Bits width) :
    wordPhase word bits * wordPhase word (wordFlip word bits) = 1 := by
  induction width with
  | zero => simp [wordPhase]
  | succ width ih =>
    rcases word with ⟨letter,word⟩
    rcases bits with ⟨bit,bits⟩
    change (localPhase letter bit * wordPhase word bits) *
      (localPhase letter (localFlip letter bit) * wordPhase word (wordFlip word bits)) = 1
    calc
      _ = (localPhase letter bit * localPhase letter (localFlip letter bit)) *
          (wordPhase word bits * wordPhase word (wordFlip word bits)) := by ring
      _ = 1 := by rw [localPhase_product, ih]; simp

theorem wordPhase_norm (width : Nat) (word : Word width) (bits : Bits width) :
    ‖wordPhase word bits‖ = 1 := by
  induction width with
  | zero => norm_num [wordPhase]
  | succ width ih =>
    rcases word with ⟨letter,word⟩
    rcases bits with ⟨bit,bits⟩
    simp only [wordPhase, norm_mul, localPhase_norm, ih, one_mul]

theorem pauli_twice {width : Nat} {Reference : Type} (word : Word width)
    (input : Input width Reference) : pauli word (pauli word input) = input := by
  funext control bits reference
  simp only [pauli, wordFlip_twice, ← mul_assoc, wordPhase_product, one_mul]

theorem contact_constant_flip (width : Nat) (word : Word width)
    (root : Bool) (bits : Bits width) :
    contactFlip word (constantBits width root) bits = if root then wordFlip word bits else bits := by
  induction width with
  | zero => cases bits; cases root <;> rfl
  | succ width ih =>
    rcases word with ⟨letter,word⟩
    rcases bits with ⟨bit,bits⟩
    cases root <;> simp [constantBits, contactFlip, localContactFlip, wordFlip, ih]

theorem contact_constant_phase (width : Nat) (word : Word width)
    (root : Bool) (bits : Bits width) :
    contactPhase word (constantBits width root) bits = if root then wordPhase word bits else 1 := by
  induction width with
  | zero => cases root <;> rfl
  | succ width ih =>
    rcases word with ⟨letter,word⟩
    rcases bits with ⟨bit,bits⟩
    cases root <;> simp [constantBits, contactPhase, localContactPhase, wordPhase, ih]

theorem leaf_measured {width : Nat} {Reference : Type} (word : Word width)
    (outcomes : Bits width) (input : Input width Reference) (root : Bool)
    (control : Bool) (bits : Bits width) (reference : Reference) :
    leafMeasuredNumerator word outcomes input root control bits reference =
      sign (root && parity outcomes) *
        (if root then pauli word input control bits reference else input control bits reference) := by
  unfold leafMeasuredNumerator coupledNumerator ghzNumerator
  simp only [mul_ite, mul_one, mul_zero, ite_mul, zero_mul]
  rw [Finset.sum_ite_eq']
  simp only [Finset.mem_univ, if_true, xBra_constant, contact_constant_phase,
    contact_constant_flip]
  cases root <;> simp [pauli, mul_assoc]

theorem root_measured {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (outcomes : Bits width) (rootOutcome : Bool)
    (input : Input width Reference) (control : Bool) (bits : Bits width)
    (reference : Reference) :
    rootMeasuredNumerator word angles outcomes rootOutcome input control bits reference =
      if rootOutcome then
        sign (parity outcomes) *
          ((Real.cos (angles control / 2) : ℂ) * pauli word input control bits reference -
            Complex.I * (Real.sin (angles control / 2) : ℂ) * input control bits reference)
      else pauliRotation word angles input control bits reference := by
  unfold rootMeasuredNumerator
  rw [Fintype.sum_bool]
  simp only [leaf_measured]
  cases rootOutcome <;> cases h : parity outcomes <;>
    simp [rxEntry, signedAngle, h, sign, pauliRotation, neg_div, Real.cos_neg,
      Real.sin_neg] <;> ring

theorem corrected_numerator {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (outcomes : Bits width) (rootOutcome : Bool)
    (input : Input width Reference) (control : Bool) (bits : Bits width)
    (reference : Reference) :
    correctedNumerator word angles outcomes rootOutcome input control bits reference =
      sign (rootOutcome && parity outcomes) * pauliRotation word angles input control bits reference := by
  cases rootOutcome with
  | false => simp [correctedNumerator, root_measured, sign]
  | true =>
    simp only [correctedNumerator, Bool.true_eq, if_true, pauli]
    rw [root_measured]
    simp only [Bool.true_eq, if_true, pauli, wordFlip_twice]
    unfold pauliRotation pauli
    have phaseProduct := wordPhase_product width word bits
    simp only [Bool.true_and]
    linear_combination
      (sign (parity outcomes) * (Real.cos (angles control / 2) : ℂ) *
        input control bits reference) * phaseProduct

theorem corrected_branch : CorrectedBranchContract := by
  intro width Reference word angles outcomes rootOutcome input control bits reference
  unfold correctedBranch
  rw [corrected_numerator]
  ring

theorem hadamard_square : hadamardAmplitude ^ 2 = (1 / 2 : ℂ) := by
  have squared : (Real.sqrt 2 : ℂ) ^ 2 = 2 := by
    exact_mod_cast Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)
  unfold hadamardAmplitude
  rw [inv_pow, squared]
  norm_num

theorem direct_circuit : DirectCircuitContract := by
  intro width Reference word angles input root control bits reference
  have phaseProduct := wordPhase_product width word bits
  have fourth : hadamardAmplitude ^ 4 = (1 / 4 : ℂ) := by
    calc
      _ = (hadamardAmplitude ^ 2) ^ 2 := by ring
      _ = _ := by rw [hadamard_square]; norm_num
  have expansion : directCircuit word angles input root control bits reference =
      hadamardAmplitude ^ 4 *
        ((2 * (Real.cos (angles control / 2) : ℂ)) *
          (input control bits reference + sign root *
            (wordPhase word bits * wordPhase word (wordFlip word bits)) * input control bits reference) -
          (2 * Complex.I * (Real.sin (angles control / 2) : ℂ)) * (1 + sign root) *
            wordPhase word bits * input control (wordFlip word bits) reference) := by
    cases root <;>
      simp only [directCircuit, rootHadamard, rootControlledPauli, rootRz, zeroJoint,
        pauli, sign, wordFlip_twice, Bool.false_eq_true, Bool.true_eq, if_false,
        if_true, Pi.zero_apply] <;> ring
  rw [expansion, phaseProduct, fourth]
  cases root <;> simp only [Bool.false_eq_true, Bool.true_eq, if_false, if_true, sign,
    pauliRotation, pauli] <;> ring

theorem controlled_false_identity {width : Nat} {Reference : Type}
    (word : Word width) (theta : ℝ) (input : Input width Reference)
    (bits : Bits width) (reference : Reference) :
    pauliRotation word (controlledAngles theta) input false bits reference =
      input false bits reference := by
  simp [pauliRotation, controlledAngles]

theorem controlled_graph_branch {width : Nat} {Reference : Type}
    (word : Word width) (theta : ℝ) (outcomes : Bits width) (rootOutcome : Bool)
    (input : Input width Reference) (control : Bool) (bits : Bits width)
    (reference : Reference) :
    correctedBranch word (controlledAngles theta) outcomes rootOutcome input control bits reference =
      (branchFactor width * sign (rootOutcome && parity outcomes)) *
        (if control then pauliRotation word (fun _ => theta) input control bits reference
         else input control bits reference) := by
  rw [corrected_branch]
  cases control <;> simp [pauliRotation, controlledAngles]

def flipEquiv {width : Nat} (word : Word width) : Bits width ≃ Bits width where
  toFun := wordFlip word
  invFun := wordFlip word
  left_inv := wordFlip_twice width word
  right_inv := wordFlip_twice width word

theorem pauli_mass {width : Nat} {Reference : Type} [Fintype Reference]
    (word : Word width) (input : Input width Reference) :
    stateMass (pauli word input) = stateMass input := by
  unfold stateMass pauli
  simp_rw [norm_mul, mul_pow, wordPhase_norm, one_pow, one_mul]
  apply Finset.sum_congr rfl
  intro control _
  exact (flipEquiv word).sum_comp (fun bits => ∑ reference : Reference,
    ‖input control bits reference‖ ^ 2)

theorem root_controlled_mass {width : Nat} {Reference : Type} [Fintype Reference]
    (word : Word width) (input : Joint width Reference) :
    jointMass (rootControlledPauli word input) = jointMass input := by
  unfold jointMass
  rw [Fintype.sum_bool, Fintype.sum_bool]
  simp only [rootControlledPauli, Bool.true_eq, if_true, Bool.false_eq_true, if_false]
  rw [pauli_mass]

theorem rz_scalar_norm (theta : ℝ) (root : Bool) :
    ‖(Real.cos (theta / 2) : ℂ) - Complex.I * (Real.sin (theta / 2) : ℂ) * sign root‖ ^ 2 = 1 := by
  rw [← Complex.normSq_eq_norm_sq]
  cases root <;>
    simp only [Complex.normSq_apply, sign, Bool.false_eq_true, Bool.true_eq, if_false,
      if_true, Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.mul_im,
      Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im,
      Complex.one_re, Complex.one_im, Complex.neg_re, Complex.neg_im] <;>
    norm_num <;>
    nlinarith [Real.sin_sq_add_cos_sq (theta / 2)]

theorem root_rz_mass {width : Nat} {Reference : Type} [Fintype Reference]
    (angles : Bool → ℝ) (input : Joint width Reference) :
    jointMass (rootRz angles input) = jointMass input := by
  unfold jointMass stateMass rootRz
  simp_rw [norm_mul, mul_pow, rz_scalar_norm, one_mul]

theorem hadamard_norm_square : ‖hadamardAmplitude‖ ^ 2 = (1 / 2 : ℝ) := by
  simpa [branchFactor] using branchFactor_norm_square 0

theorem root_hadamard_mass {width : Nat} {Reference : Type} [Fintype Reference]
    (input : Joint width Reference) :
    jointMass (rootHadamard input) = jointMass input := by
  unfold jointMass
  rw [Fintype.sum_bool, Fintype.sum_bool]
  unfold stateMass rootHadamard
  simp only [sign, Bool.true_eq, if_true, Bool.false_eq_true, if_false,
    neg_one_mul, one_mul, norm_mul, mul_pow, hadamard_norm_square]
  simp_rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro control _
  apply Finset.sum_congr rfl
  intro bits _
  apply Finset.sum_congr rfl
  intro reference _
  have para := parallelogram_law_with_norm ℂ
    (input false control bits reference) (input true control bits reference)
  simp only [sub_eq_add_neg] at para
  nlinarith [para]

theorem direct_mass {width : Nat} {Reference : Type} [Fintype Reference]
    (word : Word width) (angles : Bool → ℝ) (input : Input width Reference) :
    jointMass (directCircuit word angles input) = stateMass input := by
  unfold directCircuit
  rw [root_hadamard_mass, root_controlled_mass, root_hadamard_mass,
    root_rz_mass, root_hadamard_mass, root_controlled_mass, root_hadamard_mass]
  simp [jointMass, zeroJoint, stateMass]

theorem rotation_mass {width : Nat} {Reference : Type} [Fintype Reference]
    (word : Word width) (angles : Bool → ℝ) (input : Input width Reference) :
    stateMass (pauliRotation word angles input) = stateMass input := by
  have mass := direct_mass word angles input
  unfold jointMass stateMass at mass
  simp_rw [direct_circuit width Reference word angles input] at mass
  simpa [stateMass] using mass

theorem branch_mass : BranchMassContract := by
  intro width Reference inst word angles outcomes rootOutcome input
  calc
    _ = ‖branchFactor width‖ ^ 2 * stateMass (pauliRotation word angles input) := by
      unfold stateMass
      simp_rw [corrected_branch width Reference word angles outcomes rootOutcome input,
        norm_mul, sign_norm, mul_one, mul_pow]
      simp_rw [Finset.mul_sum]
    _ = _ := by rw [rotation_mass, branchFactor_norm_square]

theorem complete_instrument {width : Nat} {Reference : Type} [Fintype Reference]
    (word : Word width) (angles : Bool → ℝ) (input : Input width Reference) :
    (∑ rootOutcome : Bool, ∑ outcomes : Bits width,
      stateMass (correctedBranch word angles outcomes rootOutcome input)) = stateMass input := by
  simp_rw [branch_mass width Reference word angles]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_bool, bits_card, nsmul_eq_mul]
  push_cast
  rw [pow_succ]
  field_simp
  ring

theorem branch_correlation {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (outcomes : Bits width) (rootOutcome : Bool)
    (input : Input width Reference) (control firstControl : Bool)
    (bits firstBits : Bits width) (reference firstReference : Reference) :
    correctedBranch word angles outcomes rootOutcome input control bits reference *
        conj (correctedBranch word angles outcomes rootOutcome input firstControl firstBits firstReference) =
      ((2 : ℂ) ^ (width + 1))⁻¹ *
        (pauliRotation word angles input control bits reference *
          conj (pauliRotation word angles input firstControl firstBits firstReference)) := by
  have scalar_norm : ‖branchFactor width * sign (rootOutcome && parity outcomes)‖ ^ 2 =
      ((2 : ℝ) ^ (width + 1))⁻¹ := by
    rw [norm_mul, mul_pow, sign_norm, one_pow, mul_one, branchFactor_norm_square]
  have scalar_square :
      (branchFactor width * sign (rootOutcome && parity outcomes)) *
        conj (branchFactor width * sign (rootOutcome && parity outcomes)) =
          ((2 : ℂ) ^ (width + 1))⁻¹ := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
    simpa using congrArg (fun value : ℝ => (value : ℂ)) scalar_norm
  rw [corrected_branch width Reference word angles outcomes rootOutcome input control bits reference,
    corrected_branch width Reference word angles outcomes rootOutcome input firstControl firstBits firstReference]
  calc
    _ = ((branchFactor width * sign (rootOutcome && parity outcomes)) *
        conj (branchFactor width * sign (rootOutcome && parity outcomes))) *
        (pauliRotation word angles input control bits reference *
          conj (pauliRotation word angles input firstControl firstBits firstReference)) := by
      rw [map_mul]
      ring
    _ = _ := by rw [scalar_square]

theorem density_channel : DensityChannelContract := by
  intro width Reference word angles input control firstControl bits firstBits reference firstReference
  simp_rw [branch_correlation]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_bool, bits_card, nsmul_eq_mul]
  push_cast
  rw [pow_succ]
  field_simp
  ring

theorem rotation_scale {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (scalar : ℂ) (input : Input width Reference) :
    pauliRotation word angles (fun control bits reference => scalar * input control bits reference) =
      fun control bits reference => scalar * pauliRotation word angles input control bits reference := by
  funext control bits reference
  simp only [pauliRotation, pauli]
  ring

theorem rotation_add {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (first second : Input width Reference) :
    pauliRotation word angles (first + second) =
      pauliRotation word angles first + pauliRotation word angles second := by
  funext control bits reference
  simp only [pauliRotation, pauli, Pi.add_apply]
  ring

theorem stateMass_scale {width : Nat} {Reference : Type} [Fintype Reference]
    (scalar : ℂ) (input : Input width Reference) :
    stateMass (fun control bits reference => scalar * input control bits reference) =
      ‖scalar‖ ^ 2 * stateMass input := by
  unfold stateMass
  simp_rw [norm_mul, mul_pow, Finset.mul_sum]

theorem branch_weights_complete (width : Nat) :
    (∑ outcome : Bool, ∑ leaves : Bits width,
      ‖branchFactor width * sign (outcome && parity leaves)‖ ^ 2) = (1 : ℝ) := by
  simp_rw [norm_mul, mul_pow, sign_norm, one_pow, mul_one, branchFactor_norm_square]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_bool, bits_card, nsmul_eq_mul]
  push_cast
  rw [pow_succ]
  field_simp
  ring

theorem correction_count_total (width : Nat) (word : Word width) :
    (∑ outcome : Bool, ∑ _leaves : Bits width, correctionCount word outcome) =
      2 ^ width * weight word := by
  simp [Fintype.sum_bool, correctionCount, bits_card]

theorem executed_correction_expectation {width : Nat} {Reference : Type} [Fintype Reference]
    (word : Word width) (angles : Bool → ℝ) (input : Input width Reference)
    (normalized : stateMass input = 1) :
    (∑ outcome : Bool, ∑ leaves : Bits width,
      (correctionCount word outcome : ℝ) *
        stateMass (correctedBranch word angles leaves outcome input)) =
      (weight word : ℝ) / 2 := by
  simp_rw [branch_mass width Reference word angles, normalized, mul_one]
  have factorization :
      (∑ outcome : Bool, ∑ _leaves : Bits width,
        (correctionCount word outcome : ℝ) * ((2 : ℝ) ^ (width + 1))⁻¹) =
      (∑ outcome : Bool, ∑ _leaves : Bits width,
        (correctionCount word outcome : ℝ)) * ((2 : ℝ) ^ (width + 1))⁻¹ := by
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro outcome _
    rw [Finset.sum_mul]
  rw [factorization]
  have total : (∑ outcome : Bool, ∑ _leaves : Bits width,
      (correctionCount word outcome : ℝ)) = ((2 ^ width * weight word : Nat) : ℝ) := by
    exact_mod_cast correction_count_total width word
  rw [total]
  push_cast
  rw [pow_succ]
  field_simp
  ring

end IonPauliRotation

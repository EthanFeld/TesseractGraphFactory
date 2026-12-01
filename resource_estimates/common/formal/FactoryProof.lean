import FactorySpecification

noncomputable section
open scoped BigOperators ComplexConjugate

namespace P450FactoryKernel

open NewP450Hamiltonian

theorem xorBits_twice (width : Nat) (mask target : Bits width) :
    xorBits mask (xorBits mask target) = target := by
  induction width with
  | zero => cases target; rfl
  | succ width ih =>
    rcases mask with ⟨bit,rest⟩
    rcases target with ⟨value,tail⟩
    cases bit <;> cases value <;> simp [xorBits, ih]

theorem constant_xor (width : Nat) (first second : Bool) (target : Bits width) :
    xorBits (constantBits width first) (xorBits (constantBits width second) target) =
      xorBits (constantBits width (Bool.xor first second)) target := by
  induction width with
  | zero => rfl
  | succ width ih =>
    rcases target with ⟨value,tail⟩
    cases first <;> cases second <;> cases value <;> simp [xorBits, constantBits, ih]

theorem xBra_constant (width : Nat) (outcomes : Bits width) (value : Bool) :
    xBraNumerator outcomes (constantBits width value) = sign (value && parity outcomes) := by
  induction width with
  | zero => cases outcomes; cases value <;> simp [xBraNumerator, constantBits, parity, sign]
  | succ width ih =>
    rcases outcomes with ⟨head,tail⟩
    rw [constantBits, xBraNumerator, ih]
    cases value <;> cases head <;> cases h : parity tail <;> simp [parity, sign, h]

theorem measured_branch {width : Nat} {Reference : Type} (rootOutcome : Bool)
    (xOutcomes : Bits width) (input : Input width Reference)
    (control : Bool) (targets : Bits width) (reference : Reference) :
    measuredNumerator rootOutcome xOutcomes input control targets reference =
      sign ((Bool.xor rootOutcome control) && parity xOutcomes) *
        input control (xorBits (constantBits width (Bool.xor rootOutcome control)) targets) reference := by
  unfold measuredNumerator coupledNumerator ghzNumerator
  simp only [mul_ite, mul_one, mul_zero, ite_mul, zero_mul]
  rw [Finset.sum_ite_eq']
  simp only [Finset.mem_univ, if_true, xBra_constant, one_mul]

theorem corrected_branch {width : Nat} {Reference : Type} (rootOutcome : Bool)
    (xOutcomes : Bits width) (input : Input width Reference)
    (control : Bool) (targets : Bits width) (reference : Reference) :
    correctedBranch rootOutcome xOutcomes input control targets reference =
      (branchFactor width * sign (rootOutcome && parity xOutcomes)) *
        fanout input control targets reference := by
  unfold correctedBranch correctedNumerator
  rw [measured_branch, constant_xor]
  cases rootOutcome <;> cases control <;> cases h : parity xOutcomes <;>
    simp [sign, h, fanout, mul_assoc]

theorem branchFactor_norm_square (width : Nat) :
    ‖branchFactor width‖ ^ 2 = ((2 : ℝ) ^ (width + 1))⁻¹ := by
  have base : ‖hadamardAmplitude‖ ^ 2 = (1 / 2 : ℝ) := by
    unfold hadamardAmplitude
    rw [norm_inv, inv_pow]
    have squared : ‖(Real.sqrt 2 : ℂ)‖ ^ 2 = (2 : ℝ) := by
      simpa using Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)
    rw [squared]
    norm_num
  unfold branchFactor
  rw [← pow_succ', norm_pow, ← pow_mul, Nat.mul_comm (width + 1) 2, pow_mul, base]
  simp only [one_div, inv_pow]

theorem sign_norm (bit : Bool) : ‖sign bit‖ = 1 := by cases bit <;> norm_num [sign]

def xorEquiv (width : Nat) (mask : Bits width) : Bits width ≃ Bits width where
  toFun := xorBits mask
  invFun := xorBits mask
  left_inv := xorBits_twice width mask
  right_inv := xorBits_twice width mask

theorem fanout_mass {width : Nat} {Reference : Type} [Fintype Reference]
    (input : Input width Reference) : stateMass (fanout input) = stateMass input := by
  unfold stateMass fanout
  apply Finset.sum_congr rfl
  intro control _
  exact (xorEquiv width (constantBits width control)).sum_comp
    (fun targets => ∑ reference : Reference, ‖input control targets reference‖ ^ 2)

theorem branch_mass {width : Nat} {Reference : Type} [Fintype Reference]
    (rootOutcome : Bool) (xOutcomes : Bits width) (input : Input width Reference) :
    stateMass (correctedBranch rootOutcome xOutcomes input) =
      ((2 : ℝ) ^ (width + 1))⁻¹ * stateMass input := by
  calc
    _ = ‖branchFactor width‖ ^ 2 * stateMass (fanout input) := by
      unfold stateMass
      simp_rw [corrected_branch, norm_mul, sign_norm, mul_one, mul_pow]
      simp_rw [Finset.mul_sum]
    _ = _ := by rw [fanout_mass, branchFactor_norm_square]

theorem bits_card (width : Nat) : Fintype.card (Bits width) = 2 ^ width := by
  induction width with
  | zero => rfl
  | succ width ih =>
    change Fintype.card (Bool × Bits width) = _
    rw [Fintype.card_prod, Fintype.card_bool, ih, pow_succ]
    ring

theorem complete_instrument {width : Nat} {Reference : Type} [Fintype Reference]
    (input : Input width Reference) :
    (∑ rootOutcome : Bool, ∑ xOutcomes : Bits width,
      stateMass (correctedBranch rootOutcome xOutcomes input)) = stateMass input := by
  simp_rw [branch_mass]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_bool, bits_card, nsmul_eq_mul]
  push_cast
  rw [pow_succ]
  field_simp
  ring

theorem parity_count (width : Nat) :
    (∑ outcomes : Bits (width + 1), if parity outcomes then (1 : Nat) else 0) = 2 ^ width := by
  change (∑ outcomes : Bool × Bits width, if Bool.xor outcomes.1 (parity outcomes.2) then 1 else 0) = _
  rw [Fintype.sum_prod_type, Fintype.sum_bool, ← Finset.sum_add_distrib]
  calc
    _ = ∑ _outcomes : Bits width, (1 : Nat) := by
      apply Finset.sum_congr rfl
      intro outcomes _
      cases h : parity outcomes <;> simp [h]
    _ = _ := by simp [bits_card]

theorem correction_count_total (width : Nat) :
    (∑ rootOutcome : Bool, ∑ outcomes : Bits (width + 1),
      correctionCount (width + 1) rootOutcome outcomes) = (width + 2) * 2 ^ (width + 1) := by
  unfold correctionCount
  simp only [Finset.sum_add_distrib]
  rw [Fintype.sum_bool]
  simp only [Bool.true_eq, Bool.false_eq_true, if_true, if_false, zero_add]
  rw [parity_count]
  simp [bits_card, pow_succ, nsmul_eq_mul]
  <;> ring

theorem correction_round_total (width : Nat) :
    (∑ rootOutcome : Bool, ∑ outcomes : Bits (width + 1),
      correctionRound rootOutcome outcomes) = 3 * 2 ^ width := by
  rw [Fintype.sum_bool]
  simp only [correctionRound, Bool.true_or, Bool.false_or, Bool.true_eq, if_true]
  rw [parity_count]
  simp [bits_card, pow_succ]
  <;> ring

theorem contactPort_injective (width : Nat) (first second : Fin (width + 1)) (a b : Bool)
    (equality : contactPort width first a = contactPort width second b) : first = second ∧ a = b := by
  have values := congrArg Fin.val equality
  have firstValue := first.isLt
  have secondValue := second.isLt
  cases a <;> cases b <;> simp only [contactPort, Bool.true_eq, Bool.false_eq_true,
    if_true, if_false] at values
  · constructor
    · apply Fin.ext; omega
    · rfl
  · omega
  · omega
  · constructor
    · apply Fin.ext; omega
    · rfl

theorem contacts_count (width : Nat) : (contacts width).length = onlineTwoQubit width := by
  simp [contacts, onlineTwoQubit]

theorem coneStep_card {ports : Nat} (partner : Fin ports → Fin ports) (cone : Finset (Fin ports)) :
    (coneStep partner cone).card ≤ 2 * cone.card := by
  apply (Finset.card_union_le _ _).trans
  have imageBound := Finset.card_image_le (s := cone) (f := partner)
  omega

theorem coneAfter_card {ports : Nat} (layers : List (Fin ports → Fin ports))
    (cone : Finset (Fin ports)) :
    (coneAfter layers cone).card ≤ 2 ^ layers.length * cone.card := by
  induction layers generalizing cone with
  | nil => simp [coneAfter]
  | cons partner rest ih =>
    have stepBound := coneStep_card partner cone
    have remainder := ih (coneStep partner cone)
    simp only [coneAfter, List.length_cons, pow_succ]
    calc
      _ ≤ 2 ^ rest.length * (coneStep partner cone).card := remainder
      _ ≤ 2 ^ rest.length * (2 * cone.card) := Nat.mul_le_mul_left _ stepBound
      _ = _ := by ring

theorem fanout_depth_bound {ports : Nat} (layers : List (Fin ports → Fin ports))
    (control : Fin ports) (outputs : Finset (Fin ports))
    (causal : outputs ⊆ coneAfter layers {control}) :
    outputs.card ≤ 2 ^ layers.length := by
  have bound := (Finset.card_le_card causal).trans (coneAfter_card layers {control})
  simpa using bound

end P450FactoryKernel

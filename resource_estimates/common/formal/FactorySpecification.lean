import NewHamiltonianSpec
import QPESpecification

noncomputable section
open scoped BigOperators ComplexConjugate

namespace P450FactoryKernel

open NewP450Hamiltonian

def constantBits : (width : Nat) → Bool → Bits width
  | 0, _ => ()
  | width + 1, value => (value, constantBits width value)

def xorBits : {width : Nat} → Bits width → Bits width → Bits width
  | 0, _, _ => ()
  | _ + 1, (first,rest), (second,tail) => (Bool.xor first second, xorBits rest tail)

def parity : {width : Nat} → Bits width → Bool
  | 0, _ => false
  | _ + 1, (head,tail) => Bool.xor head (parity tail)

def sign (value : Bool) : ℂ := if value then -1 else 1

def xBraNumerator : {width : Nat} → Bits width → Bits width → ℂ
  | 0, _, _ => 1
  | _ + 1, (outcome,rest), (input,tail) =>
      sign (outcome && input) * xBraNumerator rest tail

def ghzNumerator (width : Nat) (root : Bool) (copies : Bits width) : ℂ :=
  if copies = constantBits width root then 1 else 0

def hadamardAmplitude : ℂ := (Real.sqrt 2 : ℂ)⁻¹

def branchFactor (width : Nat) : ℂ := hadamardAmplitude * hadamardAmplitude ^ width

abbrev Input (width : Nat) (Reference : Type) := Bool → Bits width → Reference → ℂ

def fanout {width : Nat} {Reference : Type} (input : Input width Reference) : Input width Reference :=
  fun control targets reference => input control (xorBits (constantBits width control) targets) reference

def coupledNumerator {width : Nat} {Reference : Type} (input : Input width Reference)
    (control : Bool) (targets : Bits width) (root : Bool) (copies : Bits width)
    (reference : Reference) : ℂ :=
  ghzNumerator width (Bool.xor root control) copies *
    input control (xorBits copies targets) reference

def measuredNumerator {width : Nat} {Reference : Type} (rootOutcome : Bool)
    (xOutcomes : Bits width) (input : Input width Reference) : Input width Reference :=
  fun control targets reference => ∑ copies : Bits width,
    xBraNumerator xOutcomes copies * coupledNumerator input control targets rootOutcome copies reference

def correctedNumerator {width : Nat} {Reference : Type} (rootOutcome : Bool)
    (xOutcomes : Bits width) (input : Input width Reference) : Input width Reference :=
  fun control targets reference =>
    sign (control && parity xOutcomes) *
      measuredNumerator rootOutcome xOutcomes input control
        (xorBits (constantBits width rootOutcome) targets) reference

def correctedBranch {width : Nat} {Reference : Type} (rootOutcome : Bool)
    (xOutcomes : Bits width) (input : Input width Reference) : Input width Reference :=
  fun control targets reference => branchFactor width *
    correctedNumerator rootOutcome xOutcomes input control targets reference

def stateMass {width : Nat} {Reference : Type} [Fintype Reference] (input : Input width Reference) : ℝ :=
  ∑ control : Bool, ∑ targets : Bits width, ∑ reference : Reference,
    ‖input control targets reference‖ ^ 2

def correctionCount (width : Nat) (rootOutcome : Bool) (xOutcomes : Bits width) : Nat :=
  (if rootOutcome then width else 0) + if parity xOutcomes then 1 else 0

def correctionRound {width : Nat} (rootOutcome : Bool) (xOutcomes : Bits width) : Nat :=
  if rootOutcome || parity xOutcomes then 1 else 0

def sourceTwoQubit (width : Nat) : Nat := width
def onlineTwoQubit (width : Nat) : Nat := width + 1
def onlineHadamards (width : Nat) : Nat := width
def onlineMeasurements (width : Nat) : Nat := width + 1

def contactPort (width : Nat) (index : Fin (width + 1)) (target : Bool) :
    Fin (2 * (width + 1)) :=
  ⟨2 * (index : Nat) + if target then 1 else 0, by
    have bound := index.isLt
    cases target <;> simp <;> omega⟩

def contacts (width : Nat) : List (Fin (2 * (width + 1)) × Fin (2 * (width + 1))) :=
  List.ofFn (fun index : Fin (width + 1) => (contactPort width index false, contactPort width index true))

def coneStep {ports : Nat} (partner : Fin ports → Fin ports) (cone : Finset (Fin ports)) :
    Finset (Fin ports) := cone ∪ cone.image partner

def coneAfter {ports : Nat} : List (Fin ports → Fin ports) → Finset (Fin ports) → Finset (Fin ports)
  | [], cone => cone
  | partner :: rest, cone => coneAfter rest (coneStep partner cone)

end P450FactoryKernel

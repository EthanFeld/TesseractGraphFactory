import FactoryProof

noncomputable section
open scoped BigOperators ComplexConjugate

namespace IonPauliRotation
open NewP450Hamiltonian P450FactoryKernel

inductive Letter where
  | I | X | Y | Z
  deriving DecidableEq

def Word : Nat → Type
  | 0 => Unit
  | width + 1 => Letter × Word width

def localFlip : Letter → Bool → Bool
  | .I, bit => bit
  | .X, bit => !bit
  | .Y, bit => !bit
  | .Z, bit => bit

def localPhase : Letter → Bool → ℂ
  | .I, _ => 1
  | .X, _ => 1
  | .Y, false => -Complex.I
  | .Y, true => Complex.I
  | .Z, bit => sign bit

def wordFlip : {width : Nat} → Word width → Bits width → Bits width
  | 0, _, bits => bits
  | _ + 1, (letter,word), (head,tail) =>
      (localFlip letter head, wordFlip word tail)

def wordPhase : {width : Nat} → Word width → Bits width → ℂ
  | 0, _, _ => 1
  | _ + 1, (letter,word), (head,tail) =>
      localPhase letter head * wordPhase word tail

abbrev Input (width : Nat) (Reference : Type) := Bool → Bits width → Reference → ℂ

def sourceCircuit (width : Nat) (root : Bool) (leaves : Bits width) : ℂ :=
  hadamardAmplitude *
    (if xorBits (constantBits width root) leaves = constantBits width false then 1 else 0)

def pauli {width : Nat} {Reference : Type} (word : Word width)
    (input : Input width Reference) : Input width Reference :=
  fun control bits reference => wordPhase word bits *
    input control (wordFlip word bits) reference

def localContactFlip (letter : Letter) (leaf data : Bool) : Bool :=
  if leaf then localFlip letter data else data

def localContactPhase (letter : Letter) (leaf data : Bool) : ℂ :=
  if leaf then localPhase letter data else 1

def contactFlip : {width : Nat} → Word width → Bits width → Bits width → Bits width
  | 0, _, _, bits => bits
  | _ + 1, (letter,word), (leaf,leaves), (bit,bits) =>
      (localContactFlip letter leaf bit, contactFlip word leaves bits)

def contactPhase : {width : Nat} → Word width → Bits width → Bits width → ℂ
  | 0, _, _, _ => 1
  | _ + 1, (letter,word), (leaf,leaves), (bit,bits) =>
      localContactPhase letter leaf bit * contactPhase word leaves bits

def coupledNumerator {width : Nat} {Reference : Type} (word : Word width)
    (input : Input width Reference) (root : Bool) (leaves : Bits width)
    (control : Bool) (bits : Bits width) (reference : Reference) : ℂ :=
  ghzNumerator width root leaves * contactPhase word leaves bits *
    input control (contactFlip word leaves bits) reference

def leafMeasuredNumerator {width : Nat} {Reference : Type} (word : Word width)
    (outcomes : Bits width) (input : Input width Reference) (root : Bool)
    (control : Bool) (bits : Bits width) (reference : Reference) : ℂ :=
  ∑ leaves : Bits width, xBraNumerator outcomes leaves *
    coupledNumerator word input root leaves control bits reference

def signedAngle (negative : Bool) (theta : ℝ) : ℝ := if negative then -theta else theta

def rxEntry (theta : ℝ) (output input : Bool) : ℂ :=
  if output = input then (Real.cos (theta / 2) : ℂ)
  else -Complex.I * (Real.sin (theta / 2) : ℂ)

def rootMeasuredNumerator {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (outcomes : Bits width) (rootOutcome : Bool)
    (input : Input width Reference) : Input width Reference :=
  fun control bits reference => ∑ root : Bool,
    rxEntry (signedAngle (parity outcomes) (angles control)) rootOutcome root *
    leafMeasuredNumerator word outcomes input root control bits reference

def correctedNumerator {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (outcomes : Bits width) (rootOutcome : Bool)
    (input : Input width Reference) : Input width Reference :=
  if rootOutcome then pauli word (rootMeasuredNumerator word angles outcomes rootOutcome input)
  else rootMeasuredNumerator word angles outcomes rootOutcome input

def pauliRotation {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (input : Input width Reference) : Input width Reference :=
  fun control bits reference =>
    (Real.cos (angles control / 2) : ℂ) * input control bits reference -
      Complex.I * (Real.sin (angles control / 2) : ℂ) * pauli word input control bits reference

def correctedBranch {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (outcomes : Bits width) (rootOutcome : Bool)
    (input : Input width Reference) : Input width Reference :=
  fun control bits reference => branchFactor width *
    correctedNumerator word angles outcomes rootOutcome input control bits reference

def controlledAngles (theta : ℝ) : Bool → ℝ := fun control => if control then theta else 0

abbrev Joint (width : Nat) (Reference : Type) := Bool → Input width Reference

def rootHadamard {width : Nat} {Reference : Type}
    (input : Joint width Reference) : Joint width Reference :=
  fun root control bits reference => hadamardAmplitude *
    (input false control bits reference + sign root * input true control bits reference)

def rootControlledPauli {width : Nat} {Reference : Type} (word : Word width)
    (input : Joint width Reference) : Joint width Reference :=
  fun root => if root then pauli word (input root) else input root

def rootRz {width : Nat} {Reference : Type} (angles : Bool → ℝ)
    (input : Joint width Reference) : Joint width Reference :=
  fun root control bits reference =>
    ((Real.cos (angles control / 2) : ℂ) -
      Complex.I * (Real.sin (angles control / 2) : ℂ) * sign root) *
        input root control bits reference

def zeroJoint {width : Nat} {Reference : Type}
    (input : Input width Reference) : Joint width Reference :=
  fun root => if root then 0 else input

def directCircuit {width : Nat} {Reference : Type} (word : Word width)
    (angles : Bool → ℝ) (input : Input width Reference) : Joint width Reference :=
  let first := rootHadamard (zeroJoint input)
  let coupled := rootControlledPauli word first
  let parity := rootHadamard coupled
  let rotated := rootRz angles parity
  rootHadamard (rootControlledPauli word (rootHadamard rotated))

def DirectCircuitContract : Prop :=
  ∀ (width : Nat) (Reference : Type) (word : Word width) (angles : Bool → ℝ)
    (input : Input width Reference) (root control : Bool) (bits : Bits width)
    (reference : Reference),
    directCircuit word angles input root control bits reference =
      if root then 0 else pauliRotation word angles input control bits reference

def stateMass {width : Nat} {Reference : Type} [Fintype Reference]
    (input : Input width Reference) : ℝ :=
  ∑ control : Bool, ∑ bits : Bits width, ∑ reference : Reference,
    ‖input control bits reference‖ ^ 2

def jointMass {width : Nat} {Reference : Type} [Fintype Reference]
    (input : Joint width Reference) : ℝ := ∑ root : Bool, stateMass (input root)

def weight : {width : Nat} → Word width → Nat
  | 0, _ => 0
  | _ + 1, (letter,word) => (if letter = .I then 0 else 1) + weight word

def correctionCount {width : Nat} (word : Word width) (rootOutcome : Bool) : Nat :=
  if rootOutcome then weight word else 0

def sourceTwoIon (width : Nat) : Nat := width
def onlineTwoIon {width : Nat} (word : Word width) : Nat := weight word
def onlineMeasurements (width : Nat) : Nat := width + 1
def onlineReadoutRounds : Nat := 2
def liveAndSourceIons (width : Nat) : Nat := 2 * width + 1
def controlledRxFixedCZ : Nat := 2
def controlledRxNativeArbitraryZZ : Nat := 1

def CorrectedBranchContract : Prop :=
  ∀ (width : Nat) (Reference : Type) (word : Word width) (angles : Bool → ℝ)
    (outcomes : Bits width) (rootOutcome : Bool) (input : Input width Reference)
    (control : Bool) (bits : Bits width) (reference : Reference),
    correctedBranch word angles outcomes rootOutcome input control bits reference =
      (branchFactor width * sign (rootOutcome && parity outcomes)) *
        pauliRotation word angles input control bits reference

def BranchMassContract : Prop :=
  ∀ (width : Nat) (Reference : Type) [Fintype Reference] (word : Word width)
    (angles : Bool → ℝ) (outcomes : Bits width) (rootOutcome : Bool)
    (input : Input width Reference),
    stateMass (correctedBranch word angles outcomes rootOutcome input) =
      ((2 : ℝ) ^ (width + 1))⁻¹ * stateMass input

def DensityChannelContract : Prop :=
  ∀ (width : Nat) (Reference : Type) (word : Word width) (angles : Bool → ℝ)
    (input : Input width Reference) (control firstControl : Bool)
    (bits firstBits : Bits width) (reference firstReference : Reference),
    (∑ outcome : Bool, ∑ leaves : Bits width,
      correctedBranch word angles leaves outcome input control bits reference *
        conj (correctedBranch word angles leaves outcome input firstControl firstBits firstReference)) =
      pauliRotation word angles input control bits reference *
        conj (pauliRotation word angles input firstControl firstBits firstReference)

end IonPauliRotation

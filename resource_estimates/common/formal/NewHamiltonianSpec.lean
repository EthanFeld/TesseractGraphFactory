import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.Data.Matrix.Kronecker
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

noncomputable section
open scoped BigOperators ComplexConjugate Kronecker Matrix

namespace NewP450Hamiltonian

inductive Pauli where
  | i | x | y | z
  deriving DecidableEq, Repr

def localPauli : Pauli → Matrix Bool Bool ℂ
  | .i => 1
  | .x => fun row col => if row = !col then 1 else 0
  | .y => fun row col => if row = !col then (if col then -Complex.I else Complex.I) else 0
  | .z => fun row col => if row = col then (if col then -1 else 1) else 0

def Bits : Nat → Type
  | 0 => Unit
  | n + 1 => Bool × Bits n

instance bitsFintype : (n : Nat) → Fintype (Bits n)
  | 0 => inferInstanceAs (Fintype Unit)
  | n + 1 => @instFintypeProd Bool (Bits n) inferInstance (bitsFintype n)

instance bitsDecidableEq : (n : Nat) → DecidableEq (Bits n)
  | 0 => inferInstanceAs (DecidableEq Unit)
  | n + 1 => @instDecidableEqProd Bool (Bits n) inferInstance (bitsDecidableEq n)

def pauliWord : {n : Nat} → (Fin n → Pauli) → Matrix (Bits n) (Bits n) ℂ
  | 0, _ => 1
  | _ + 1, word => localPauli (word 0) ⊗ₖ pauliWord (fun k => word k.succ)

def jordanWignerWord (n : Nat) (mode : Fin n) (last : Pauli) : Fin n → Pauli :=
  fun position => if position < mode then .z else if position = mode then last else .i

def jordanWignerAnnihilator (n : Nat) (mode : Fin n) : Matrix (Bits n) (Bits n) ℂ :=
  (1 / 2 : ℂ) • pauliWord (jordanWignerWord n mode .x) +
    (Complex.I / 2 : ℂ) • pauliWord (jordanWignerWord n mode .y)

section LCU
variable {J S : Type} [Fintype J] [DecidableEq J] [Fintype S] [DecidableEq S]

def hamiltonian (coefficient : J → ℝ) (terms : J → Matrix S S ℂ) : Matrix S S ℂ :=
  ∑ j, (coefficient j : ℂ) • terms j

def normalizer (coefficient : J → ℝ) : ℝ := ∑ j, |coefficient j|

def signedTerm (coefficient : J → ℝ) (terms : J → Matrix S S ℂ) (j : J) : Matrix S S ℂ :=
  if coefficient j < 0 then -terms j else terms j

def preparationAmplitude (coefficient : J → ℝ) (j : J) : ℂ :=
  (Real.sqrt (|coefficient j| / normalizer coefficient) : ℂ)

/- This is the actual preparation isometry |a> tensor I, not an assumed
   block-encoding property. An implementation must synthesize its reflection. -/
def prepare (amplitude : J → ℂ) : Matrix (J × S) S ℂ :=
  fun row col => amplitude row.1 * if row.2 = col then 1 else 0

def select (terms : J → Matrix S S ℂ) : Matrix (J × S) (J × S) ℂ :=
  fun row col => if row.1 = col.1 then terms row.1 row.2 col.2 else 0

def compressed (amplitude : J → ℂ) (terms : J → Matrix S S ℂ) : Matrix S S ℂ :=
  (prepare amplitude)ᴴ * select terms * prepare amplitude

def reflection (amplitude : J → ℂ) : Matrix (J × S) (J × S) ℂ :=
  (2 : ℂ) • (prepare amplitude * (prepare amplitude)ᴴ) - 1

def walk (coefficient : J → ℝ) (terms : J → Matrix S S ℂ) : Matrix (J × S) (J × S) ℂ :=
  reflection (preparationAmplitude coefficient) * select (signedTerm coefficient terms)

end LCU

section DFTHC
variable {S O B K : Type} [Fintype S] [DecidableEq S]
  [Fintype O] [Fintype B] [Fintype K]

def orbitalAnnihilator (annihilator : O → Matrix S S ℂ) (vector : O → ℝ) : Matrix S S ℂ :=
  ∑ p, (vector p : ℂ) • annihilator p

def orbitalNumber (annihilator : O → Matrix S S ℂ) (vector : O → ℝ) : Matrix S S ℂ :=
  (orbitalAnnihilator annihilator vector)ᴴ * orbitalAnnihilator annihilator vector

def oneBody (annihilator : O → Matrix S S ℂ) (h : O → O → ℝ) : Matrix S S ℂ :=
  ∑ p, ∑ q, ((h p q / 2 : ℝ) : ℂ) •
    ((annihilator p)ᴴ * annihilator q + ((annihilator p)ᴴ * annihilator q)ᴴ)

def squareComponent (annihilator : O → Matrix S S ℂ) (vector : B → O → ℝ)
    (weight : B → ℝ) (shift : ℝ) : Matrix S S ℂ :=
  (shift : ℂ) • 1 + ∑ b, (weight b : ℂ) • orbitalNumber annihilator (vector b)

def dfthcHamiltonian (annihilator : O → Matrix S S ℂ) (h : O → O → ℝ)
    (vector : K → B → O → ℝ) (weight : K → B → ℝ) (shift : K → ℝ) : Matrix S S ℂ :=
  oneBody annihilator h + ∑ k, (1 / 2 : ℂ) •
    (squareComponent annihilator (vector k) (weight k) (shift k)) ^ 2

end DFTHC
end NewP450Hamiltonian

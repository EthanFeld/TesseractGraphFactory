import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Complex.Circle
import Mathlib.LinearAlgebra.Matrix.ToLin
import Mathlib.RingTheory.RootsOfUnity.Complex
import Mathlib.Tactic

noncomputable section

open scoped BigOperators ComplexConjugate

namespace P450QPE

def phase (theta : ℝ) : ℂ := Complex.exp ((theta : ℂ) * Complex.I)

def root (size : Nat) : ℂ := Complex.exp (2 * Real.pi * Complex.I / size)

def clockPhase (size : Nat) (outcome : Fin size) : ℂ := root size ^ (outcome : Nat)

def fourierKernel (size : Nat) (outcome index : Fin size) : ℂ :=
  (clockPhase size outcome)⁻¹ ^ (index : Nat)

def fourierScale (size : Nat) : ℂ := (Real.sqrt size : ℂ)⁻¹

def inverseFourier {V : Type} [AddCommMonoid V] [Module ℂ V]
    (size : Nat) (state : Fin size → V) (outcome : Fin size) : V :=
  fourierScale size • ∑ index : Fin size, fourierKernel size outcome index • state index

def controlledPowers {V : Type} [AddCommMonoid V] [Module ℂ V]
    (size : Nat) (U : V →ₗ[ℂ] V) (weights : Fin size → ℂ) (psi : V) : Fin size → V :=
  fun index => weights index • ((U ^ (index : Nat)) psi)

def circuit {V : Type} [AddCommMonoid V] [Module ℂ V]
    (size : Nat) (U : V →ₗ[ℂ] V) (weights : Fin size → ℂ) (psi : V) : Fin size → V :=
  inverseFourier size (controlledPowers size U weights psi)

def eigenAmplitude (size : Nat) (weights : Fin size → ℂ) (eigenvalue : ℂ)
    (outcome : Fin size) : ℂ :=
  fourierScale size * ∑ index : Fin size,
    fourierKernel size outcome index * weights index * eigenvalue ^ (index : Nat)

def eigenProbability (size : Nat) (weights : Fin size → ℂ) (eigenvalue : ℂ)
    (outcome : Fin size) : ℝ :=
  ‖eigenAmplitude size weights eigenvalue outcome‖ ^ 2

def uniformWeights (size : Nat) : Fin size → ℂ := fun _ => fourierScale size

def uniformProbability (size : Nat) (eigenvalue : ℂ) (outcome : Fin size) : ℝ :=
  eigenProbability size (uniformWeights size) eigenvalue outcome

def sosDecoder (offset scale : ℝ) (size : Nat) (outcome : Fin size) : ℝ :=
  offset + scale * (1 + (clockPhase size outcome).re)

def uniformSOSMSE (offset scale top : ℝ) (size : Nat) (eigenvalue : ℂ) : ℝ :=
  ∑ outcome, uniformProbability size eigenvalue outcome *
    (min (sosDecoder offset scale size outcome) top -
      min (offset + scale * (1 + eigenvalue.re)) top) ^ 2

def circuitMSE {V : Type} [NormedAddCommGroup V] [NormedSpace ℂ V]
    (offset scale top energy : ℝ) (size : Nat) (U : V →ₗ[ℂ] V) (psi : V) : ℝ :=
  ∑ outcome, ‖circuit size U (uniformWeights size) psi outcome‖ ^ 2 *
    (min (sosDecoder offset scale size outcome) top - min energy top) ^ 2

def energyDecoder (offset scale : ℝ) (bits : Nat) (outcome : Fin (2 ^ bits)) : ℝ :=
  offset + scale * |Real.cos (Real.pi * (outcome : Nat) / (2 ^ bits : Nat))|

def clippedDecoder (offset scale top : ℝ) (bits : Nat)
    (outcome : Fin (2 ^ bits)) : ℝ :=
  min (energyDecoder offset scale bits outcome) top

def clippedMSE (offset scale top energy : ℝ) (bits : Nat)
    (probability : Fin (2 ^ bits) → ℝ) : ℝ :=
  ∑ outcome, probability outcome *
    (clippedDecoder offset scale top bits outcome - min energy top) ^ 2

def spectralEnergy (offset scale phi : ℝ) : ℝ :=
  offset + scale * |Real.cos phi|

def ClippedRMSContract (offset scale top energy epsilon : ℝ) (bits : Nat)
    (probability : Fin (2 ^ bits) → ℝ) : Prop :=
  clippedMSE offset scale top energy bits probability ≤ epsilon ^ 2

def sineWeights (length size : Nat) (index : Fin size) : ℂ :=
  if (index : Nat) < length then
    ((Real.sqrt (2 / (length + 1 : ℝ)) *
      Real.sin (Real.pi * ((index : Nat) + 1) / (length + 1 : ℝ)) : ℝ) : ℂ)
  else 0

end P450QPE

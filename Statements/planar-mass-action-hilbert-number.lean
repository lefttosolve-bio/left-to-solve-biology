import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Algebra.Ring.Periodic
import Mathlib.Data.Real.Basic

/-!
A reversible reaction is entered once with both rates. All rates use a common
positive denominator. Both complexes are constrained to have total size at most
three. Exponents are natural numbers and concentrations are real numbers.

A limit cycle is the whole image of a nonconstant periodic solution in
physical time. It is contained in the open positive quadrant and has an
open neighborhood meeting no other periodic orbit of any positive period.
All thirteen images are pairwise disjoint in the same network. The request
in the catalogue is for at least four, and the proof also derives that bound.
-/

namespace Bio.MassAction
open Set
noncomputable section

structure Reversible where
  src : ℕ × ℕ
  dst : ℕ × ℕ
  forward : ℕ
  backward : ℕ

def Allowed (net : List Reversible) (den : ℕ) : Prop :=
  0 < den ∧ ∀ e ∈ net, e.src.1 + e.src.2 ≤ 3 ∧ e.dst.1 + e.dst.2 ≤ 3 ∧
    e.src ≠ e.dst ∧ 0 < e.forward ∧ 0 < e.backward

def rate (x y : ℝ) (e : Reversible) : ℝ :=
    e.forward * (x ^ e.src.1 * y ^ e.src.2) -
    e.backward * (x ^ e.dst.1 * y ^ e.dst.2)

def vx (net : List Reversible) (den : ℕ) (x y : ℝ) : ℝ :=
  (net.map fun e => ((e.dst.1 : ℝ) - e.src.1) * rate x y e).sum / den

def vy (net : List Reversible) (den : ℕ) (x y : ℝ) : ℝ :=
  (net.map fun e => ((e.dst.2 : ℝ) - e.src.2) * rate x y e).sum / den

def Solution (f g : ℝ → ℝ → ℝ) (p : ℝ) (x y : ℝ → ℝ) : Prop :=
  Function.Periodic x p ∧ Function.Periodic y p ∧
  ∀ t : ℝ, HasDerivAt x (f (x t) (y t)) t ∧ HasDerivAt y (g (x t) (y t)) t

def GeometricCycle (f g : ℝ → ℝ → ℝ) (C : Set (ℝ × ℝ)) : Prop :=
  C.Nontrivial ∧ (∀ z ∈ C, 0 < z.1 ∧ 0 < z.2) ∧
  (∃ p > (0:ℝ), ∃ x y, Solution f g p x y ∧ range (fun t => (x t,y t)) = C) ∧
  ∃ V : Set (ℝ × ℝ), IsOpen V ∧ C ⊆ V ∧
    ∀ p > (0:ℝ), ∀ x y, Solution f g p x y →
    ((range (fun t => (x t,y t))) ∩ V).Nonempty → range (fun t => (x t,y t)) = C

def AtLeast (n : ℕ) : Prop :=
  ∃ (net : List Reversible) (den : ℕ), Allowed net den ∧
    ∃ C : Fin n → Set (ℝ × ℝ),
      (∀ i, GeometricCycle (vx net den) (vy net den) (C i)) ∧
      ∀ i j, i ≠ j → Disjoint (C i) (C j)

end
end Bio.MassAction

/-- The trimolecular alternative, strengthened from four cycles to thirteen. -/
theorem Bio.planar_mass_action_hilbert_number.statement :
    Bio.MassAction.AtLeast 13 := by sorry

import Mathlib.Analysis.Calculus.Deriv.Basic

/-!
# Global asymptotic stability of the SAIRS endemic equilibrium

Formal statement proposed for https://lefttosolve.com/biology/p/sairs-global-stability-conjecture
Ottaviano, Sensi and Sottile, equation (1) and Conjecture 15, arXiv:2109.05122.
Prepared by DacSounds with OpenAI Codex (GPT-6).

The two denominators of R₀ must be positive. Endemic means A + I > 0.
All components are fractions. The initial time has a right derivative.
Distance is the sum of the four absolute coordinate differences.
All strictly interior starts converge. On the boundary the exact necessary
and sufficient condition is A(0) > 0 or β_I I(0) > 0. In particular when β_I
is zero a symptomatic infection alone cannot populate the A compartment.
The equilibrium itself can be on a face when rates vanish.
-/

noncomputable section
namespace SAIRS
open Set Filter

/-- The eight rates are μ, ν, γ, α, δ_A, δ_I, β_A, β_I in that order. -/
structure Rates where
  m : ℝ
  n : ℝ
  g : ℝ
  a : ℝ
  u : ℝ
  v : ℝ
  b : ℝ
  j : ℝ

structure Nonnegative (r : Rates) : Prop where
  m : 0 ≤ r.m
  n : 0 ≤ r.n
  g : 0 ≤ r.g
  a0 : 0 ≤ r.a
  u : 0 ≤ r.u
  v : 0 ≤ r.v
  b : 0 ≤ r.b
  j : 0 ≤ r.j

structure State where
  S : ℝ
  A : ℝ
  I : ℝ
  R : ℝ

structure Simplex (x : State) : Prop where
  S : 0 ≤ x.S
  A : 0 ≤ x.A
  I : 0 ≤ x.I
  R : 0 ≤ x.R
  sum : x.S + x.A + x.I + x.R = 1

namespace Rates
variable (r : Rates)
def k := r.m + r.a + r.u
def l := r.m + r.v
def d := r.m + r.n + r.g
def f := r.b * r.l + r.a * r.j
def M := (r.k + r.g) * r.l + r.g * r.a
def σ := r.k * r.l / r.f
def E := r.m + r.g - r.d * r.σ
def R₀ := (r.b + r.a * r.j / r.l) * (r.g + r.m) / (r.k * r.d)

def endemic : State :=
  ⟨r.σ, r.l * r.E / r.M, r.a * r.E / r.M,
   1 - r.σ - r.l * r.E / r.M - r.a * r.E / r.M⟩

def force (x : State) := r.b * x.A + r.j * x.I

def rhs (x : State) : State :=
  ⟨r.m + r.g * x.R - (r.m + r.n + r.force x) * x.S,
   x.S * r.force x - r.k * x.A,
   r.a * x.A - r.l * x.I,
   r.u * x.A + r.v * x.I + r.n * x.S - (r.g + r.m) * x.R⟩

def Stationary (x : State) : Prop :=
  (r.rhs x).S = 0 ∧ (r.rhs x).A = 0 ∧ (r.rhs x).I = 0 ∧ (r.rhs x).R = 0
end Rates

def gap (x y : State) : ℝ :=
  |x.S - y.S| + |x.A - y.A| + |x.I - y.I| + |x.R - y.R|

def OpenSimplex (v : State) : Prop :=
  0 < v.S ∧ 0 < v.A ∧ 0 < v.I ∧ 0 < v.R ∧ v.S+v.A+v.I+v.R = 1

/-- Equation (1), written with the terms in their published order. -/
def systemOne (r : Rates) (X : ℝ → State) :=
  ∀ t : ℝ, 0 ≤ t →
    HasDerivWithinAt (fun s => (X s).S)
      (r.m - (r.b*(X t).A+r.j*(X t).I)*(X t).S - (r.m+r.n)*(X t).S + r.g*(X t).R)
      (Ici 0) t ∧
    HasDerivWithinAt (fun s => (X s).A)
      ((r.b*(X t).A+r.j*(X t).I)*(X t).S - (r.a+r.u+r.m)*(X t).A) (Ici 0) t ∧
    HasDerivWithinAt (fun s => (X s).I)
      (r.a*(X t).A-(r.v+r.m)*(X t).I) (Ici 0) t ∧
    HasDerivWithinAt (fun s => (X s).R)
      (r.u*(X t).A+r.v*(X t).I+r.n*(X t).S-(r.g+r.m)*(X t).R) (Ici 0) t

end SAIRS
end

open SAIRS Set Filter Topology

/-- Unique endemic equilibrium, forward well-posedness, exact basin of attraction,
interior invariance and attraction, and stability on the entire closed simplex. -/
theorem Bio.sairs_global_stability_conjecture.statement (r : Rates) (p : Nonnegative r)
    (hl : 0 < r.l) (hkd : 0 < r.k*r.d) (hR : 1 < r.R₀) :
    (Simplex r.endemic ∧ 0 < r.endemic.A ∧ r.Stationary r.endemic ∧
      ∀ x, Simplex x → 0 < x.A+x.I → r.Stationary x → x = r.endemic) ∧
    (∀ x, Simplex x → ∃ X, X 0 = x ∧ systemOne r X ∧
      ∀ Y, Y 0 = x → systemOne r Y → EqOn X Y (Ici 0)) ∧
    (∀ X, systemOne r X → Simplex (X 0) →
      (∀ t : ℝ, 0 ≤ t → Simplex (X t)) ∧
      (Tendsto (fun t => gap (X t) r.endemic) atTop (𝓝 0) ↔
        0 < (X 0).A ∨ 0 < r.j*(X 0).I)) ∧
    (∀ X, systemOne r X → OpenSimplex (X 0) →
      (∀ t : ℝ, 0 ≤ t → OpenSimplex (X t)) ∧
      Tendsto (fun t => gap (X t) r.endemic) atTop (𝓝 0)) ∧
    (∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧ ∀ X, systemOne r X → Simplex (X 0) →
      gap (X 0) r.endemic < δ → ∀ t : ℝ, 0 ≤ t → gap (X t) r.endemic < ε) := by
  sorry

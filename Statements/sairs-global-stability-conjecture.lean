import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Topology.MetricSpace.ProperSpace.Real
import Mathlib.Topology.MetricSpace.Pseudo.Constructions

/-!
# Global asymptotic stability for the SAIRS model with vaccination

Formal statement of Ottaviano, Sensi and Sottile, Conjecture 15, system (1).
https://arxiv.org/abs/2109.05122
https://lefttosolve.com/biology/p/sairs-global-stability-conjecture

The domain is the relative interior of the unit simplex. The invariant disease-free face
is excluded. The constant rates include the usual strictly positive parameters. The
statement also covers zero demographic turnover, zero vaccination, zero waning and
either transmission rate vanishing, subject to the positivity conditions below.
Positive progression and a positive exit rate from I are needed for a positive endemic
state. Some flow into R is required for it to be interior. Positive total transmission
and a positive sum of waning and turnover are necessary for the threshold R₀ > 1.
The statement requires existence and uniqueness on the whole nonnegative time axis.
It spells out Lyapunov stability separately from convergence of all forward solutions.
-/

noncomputable section
namespace Bio.sairs_global_stability_conjecture

open Filter Topology Set

/-- Population fractions in the order S, A, I, R. The metric is the maximum norm. -/
abbrev Population := ℝ × ℝ × ℝ × ℝ

/-- Nonnegative rates. The progression rate, the exit rate from I and the
total inflow coefficient for R must be positive for an interior endemic state.
The remaining strict sums are necessary for transmission and replenishment. -/
structure Rates where
  μ : ℝ
  ν : ℝ
  γ : ℝ
  α : ℝ
  δA : ℝ
  δI : ℝ
  βA : ℝ
  βI : ℝ
  hμ : 0 ≤ μ
  hν : 0 ≤ ν
  hγ : 0 ≤ γ
  hα : 0 < α
  hδA : 0 ≤ δA
  hδI : 0 ≤ δI
  hβA : 0 ≤ βA
  hβI : 0 ≤ βI
  hβ : 0 < βA + βI
  hb : 0 < δI + μ
  hγμ : 0 < γ + μ
  hR : 0 < δA + δI + ν

def Rates.R0 (q : Rates) : ℝ :=
  (q.βA + q.α*q.βI/(q.δI+q.μ)) * ((q.γ+q.μ) /
    ((q.α+q.δA+q.μ)*(q.ν+q.γ+q.μ)))

def interior (y : Population) : Prop :=
  0 < y.1 ∧ 0 < y.2.1 ∧ 0 < y.2.2.1 ∧ 0 < y.2.2.2 ∧
  y.1+y.2.1+y.2.2.1+y.2.2.2 = 1

/-- The right hand side of system (1) in Ottaviano, Sensi and Sottile. -/
def Rates.field (q : Rates) (y : Population) : Population :=
  let S := y.1
  let A := y.2.1
  let I := y.2.2.1
  let R := y.2.2.2
  let flux := (q.βA*A+q.βI*I)*S
  (q.μ-flux-(q.μ+q.ν)*S+q.γ*R, flux-(q.α+q.δA+q.μ)*A,
   q.α*A-(q.δI+q.μ)*I, q.δA*A+q.δI*I+q.ν*S-(q.γ+q.μ)*R)

def Rates.IsEndemic (q : Rates) (y : Population) : Prop :=
  interior y ∧ q.field y = 0

end Bio.sairs_global_stability_conjecture
end

noncomputable section
namespace Bio.sairs_global_stability_conjecture

open Filter Topology Set

/-- All forward trajectories in the relative interior. Continuity at zero is
one-sided. The four differential equations hold at every positive time. -/
def Rates.Solves (q : Rates) (y : ℝ → Population) : Prop :=
  ContinuousOn y (Ici 0) ∧ (∀ t ≥ 0, interior (y t)) ∧
  ∀ t > 0,
    HasDerivAt (fun s => (y s).1) (q.field (y t)).1 t ∧
    HasDerivAt (fun s => (y s).2.1) (q.field (y t)).2.1 t ∧
    HasDerivAt (fun s => (y s).2.2.1) (q.field (y t)).2.2.1 t ∧
    HasDerivAt (fun s => (y s).2.2.2) (q.field (y t)).2.2.2 t

/-- Lyapunov stability and global attraction on the interior of the simplex. -/
def Rates.GAS (q : Rates) (e : Population) : Prop :=
  (∀ ε > 0, ∃ δ > 0, ∀ y : ℝ → Population, q.Solves y →
    dist (y 0) e < δ → ∀ t ≥ 0, dist (y t) e < ε) ∧
  (∀ y : ℝ → Population, q.Solves y → Tendsto y atTop (𝓝 e))

/-- Existence and uniqueness on the entire nonnegative time axis. Values of
the functions at negative times are immaterial. -/
def Rates.HasUniqueForwardSolutions (q : Rates) : Prop :=
  ∀ x : Population, interior x →
    ∃ y : ℝ → Population, y 0 = x ∧ q.Solves y ∧
      ∀ z : ℝ → Population, z 0 = x → q.Solves z → ∀ t ≥ 0, y t = z t

/-- Ottaviano, Sensi and Sottile, Conjecture 15. -/
theorem statement :
    ∀ q : Rates, 1 < q.R0 →
      q.HasUniqueForwardSolutions ∧
      ∃ e : Population, q.IsEndemic e ∧
        (∀ y : Population, q.IsEndemic y → y = e) ∧ q.GAS e := by
  sorry

end Bio.sairs_global_stability_conjecture
end

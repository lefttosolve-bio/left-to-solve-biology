import Mathlib

/-!
Formal statement of the biology problem ross-macdonald-waning-immunity-global-stability:
Global asymptotic stability of the endemic equilibrium of the Ross–Macdonald SIRS–SI model
with waning immunity.
https://lefttosolve.com/biology/p/ross-macdonald-waning-immunity-global-stability

The coordinates are (S_h, I_h, R_h, S_v, I_v). The feasible region consists of nonnegative
states with host and vector totals at most Λ_h/μ_h and Λ_v/μ_v, respectively. The stability
and attraction tests use initial states in its interior. The equilibrium itself has vector
total Λ_v/μ_v. A periodic orbit is sought in the feasible region, including its population-cap
faces: a periodic solution necessarily has vector total Λ_v/μ_v at all times.

The full problem allows δ ≥ 0 and requires r₂ > 0. The case δ = 0 is a first target, not a
restriction on the statement. The two alternatives are GAS for every admissible parameter
choice, or an admissible choice with an unstable endemic equilibrium or a nonconstant
periodic orbit coexisting with it.
-/

open Filter Topology

namespace Bio.ross_macdonald_waning_immunity_global_stability

structure Params where
  lamH : ℝ
  lamV : ℝ
  betaV : ℝ
  betaH : ℝ
  muH : ℝ
  muV : ℝ
  delta : ℝ
  r1 : ℝ
  r2 : ℝ

/-- State coordinates in the order (S_h, I_h, R_h, S_v, I_v). -/
abbrev State := ℝ × ℝ × ℝ × ℝ × ℝ

/-- The right-hand side of the five compartment equations. -/
noncomputable def field (p : Params) (x : State) : State :=
  let Sh := x.1
  let Ih := x.2.1
  let Rh := x.2.2.1
  let Sv := x.2.2.2.1
  let Iv := x.2.2.2.2
  (p.lamH - p.betaV * Iv * Sh - p.muH * Sh + p.r2 * Rh,
   p.betaV * Iv * Sh - (p.muH + p.delta + p.r1) * Ih,
   p.r1 * Ih - (p.r2 + p.muH) * Rh,
   p.lamV - p.betaH * Sv * Ih - p.muV * Sv,
   p.betaH * Sv * Ih - p.muV * Iv)

/-- The next-generation reproduction number. The host-to-host convention uses the
quantity under the square root and gives the same threshold R₀ > 1. -/
noncomputable def R0 (p : Params) : ℝ :=
  Real.sqrt (p.betaV * p.betaH * p.lamH * p.lamV /
    (p.muH * p.muV ^ 2 * (p.muH + p.delta + p.r1)))

/-- Positive parameters, except for the nonnegative disease-induced death rate, and R₀ > 1. -/
def Admissible (p : Params) : Prop :=
  0 < p.lamH ∧ 0 < p.lamV ∧ 0 < p.betaV ∧ 0 < p.betaH ∧
    0 < p.muH ∧ 0 < p.muV ∧ 0 ≤ p.delta ∧ 0 < p.r1 ∧ 0 < p.r2 ∧ 1 < R0 p

/-- The nonnegative feasible region with the natural host and vector population bounds. -/
def feasibleRegion (p : Params) : Set State :=
  {x | 0 ≤ x.1 ∧ 0 ≤ x.2.1 ∧ 0 ≤ x.2.2.1 ∧ 0 ≤ x.2.2.2.1 ∧ 0 ≤ x.2.2.2.2 ∧
    x.1 + x.2.1 + x.2.2.1 ≤ p.lamH / p.muH ∧
    x.2.2.2.1 + x.2.2.2.2 ≤ p.lamV / p.muV}

/-- A feasible equilibrium with infection present in both populations. For admissible
parameters this characterizes the unique endemic equilibrium E*. -/
def IsEndemicEquilibrium (p : Params) (e : State) : Prop :=
  e ∈ feasibleRegion p ∧ 0 < e.2.1 ∧ 0 < e.2.2.2.2 ∧ field p e = 0

/-- A solution on the entire forward time interval, with a one-sided derivative at t = 0. -/
def IsForwardSolution (p : Params) (x : ℝ → State) : Prop :=
  ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x (field p (x t)) (Set.Ici 0) t

/-- Lyapunov stability tested on forward trajectories starting in the feasible interior. -/
def LyapunovStable (p : Params) (e : State) : Prop :=
  ∀ ε > 0, ∃ η > 0, ∀ x : ℝ → State, IsForwardSolution p x →
    x 0 ∈ interior (feasibleRegion p) → dist (x 0) e < η →
    ∀ t : ℝ, 0 ≤ t → dist (x t) e < ε

/-- Global asymptotic stability: Lyapunov stability, forward existence from every feasible
interior initial state, and convergence to E* from every such state. -/
def GloballyAsymptoticallyStable (p : Params) (e : State) : Prop :=
  LyapunovStable p e ∧
    (∀ x₀ ∈ interior (feasibleRegion p), ∃ x : ℝ → State,
      x 0 = x₀ ∧ IsForwardSolution p x) ∧
    (∀ x : ℝ → State, IsForwardSolution p x → x 0 ∈ interior (feasibleRegion p) →
      Tendsto x atTop (𝓝 e))

/-- A nonconstant periodic solution of the ODE in the feasible region. -/
def HasPeriodicOrbit (p : Params) : Prop :=
  ∃ x : ℝ → State, ∃ T : ℝ, 0 < T ∧ Function.Periodic x T ∧
    (∀ t : ℝ, x t ∈ feasibleRegion p ∧ HasDerivAt x (field p (x t)) t) ∧
    ∃ t : ℝ, 0 < t ∧ x t ≠ x 0

/-- Either the endemic equilibrium is GAS for all admissible parameters, or for some admissible
parameters it is unstable or coexists with a nonconstant periodic orbit. -/
theorem statement :
    (∀ p : Params, Admissible p →
      ∃ e : State, IsEndemicEquilibrium p e ∧ GloballyAsymptoticallyStable p e) ∨
    (∃ p : Params, Admissible p ∧
      ∃ e : State, IsEndemicEquilibrium p e ∧ (¬ LyapunovStable p e ∨ HasPeriodicOrbit p)) := by
  sorry

end Bio.ross_macdonald_waning_immunity_global_stability

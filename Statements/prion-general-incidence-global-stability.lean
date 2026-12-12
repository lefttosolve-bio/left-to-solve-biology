import Mathlib

/-!
Formal statement of the biology problem prion-general-incidence-global-stability: Global stability of the endemic state in the reduced prion model with general (saturating) incidence
https://lefttosolve.com/biology/p/prion-general-incidence-global-stability
State the problem EXACTLY (same system, quantities, limits and conventions). The body of the theorem stays `sorry`:
people review the statement word by word before any proof counts. Written by @Taprooted.

With k = 1/γ, p ≥ 0 and f(I) = τ/(1 + ω M_p I), the limiting autonomous system (ε_p = 0) on V, W, Q > 0 is
  V' = λ − V (δ + f(W^{kp} Q) W^k Q),  W' = γ W (f(W^{kp} Q) V − μ W),  Q' = μ Q (W − 1).
R₀ = λτ/(δμ) > 1, endemic equilibrium (V∞, 1, Q∞), V∞ = (μ + λωM_p)/(τ + δωM_p), Q∞ = (R₀ − 1)/(τ/δ + ωM_p).
The problem asks to prove that the endemic equilibrium is globally asymptotically stable (GAS) also when p < 1
or δ < μ, and otherwise to exhibit parameters with a periodic orbit. The statement is that disjunction:
either GAS holds for all parameters of that region with R₀ > 1, or some parameters of that region with R₀ > 1
have a non-constant periodic solution in the open positive octant.
GAS means Lyapunov stability plus convergence of every forward solution in the open positive octant.
Conventions: lam stands for λ; λ, τ, δ, μ, γ and the moment M_p are positive, ω ≥ 0 (ω = 0 is the
non-saturating case), and W^k, W^{kp} are real powers of W > 0.
-/

open Filter Topology

namespace Bio.prion_general_incidence_global_stability

/-- The incidence function f(I) = τ / (1 + ω M_p I). -/
noncomputable def incidence (τ ω Mp I : ℝ) : ℝ := τ / (1 + ω * Mp * I)

/-- The right-hand side at (V, W, Q), with k = 1/γ; lam stands for λ. -/
noncomputable def field (lam τ δ μ ω Mp γ p : ℝ) (x : ℝ × ℝ × ℝ) : ℝ × ℝ × ℝ :=
  let k := 1 / γ
  let V := x.1
  let W := x.2.1
  let Q := x.2.2
  let g := incidence τ ω Mp (W ^ (k * p) * Q)
  (lam - V * (δ + g * W ^ k * Q), γ * W * (g * V - μ * W), μ * Q * (W - 1))

/-- The open positive octant V, W, Q > 0. -/
def octant : Set (ℝ × ℝ × ℝ) := {x | 0 < x.1 ∧ 0 < x.2.1 ∧ 0 < x.2.2}

/-- A forward solution: in the octant and solving the system for every t ≥ 0 (one-sided at t = 0). -/
def IsForwardSolution (lam τ δ μ ω Mp γ p : ℝ) (x : ℝ → ℝ × ℝ × ℝ) : Prop :=
  ∀ t : ℝ, 0 ≤ t → x t ∈ octant ∧
    HasDerivWithinAt x (field lam τ δ μ ω Mp γ p (x t)) (Set.Ici 0) t

/-- The basic reproduction number R₀ = λτ/(δμ). -/
noncomputable def R0 (lam τ δ μ : ℝ) : ℝ := lam * τ / (δ * μ)

/-- The endemic equilibrium (V∞, 1, Q∞). -/
noncomputable def endemic (lam τ δ μ ω Mp : ℝ) : ℝ × ℝ × ℝ :=
  ((μ + lam * ω * Mp) / (τ + δ * ω * Mp), 1, (R0 lam τ δ μ - 1) / (τ / δ + ω * Mp))

/-- Global asymptotic stability on the open octant: Lyapunov stability and convergence of every
forward solution. -/
def GloballyAsymptoticallyStable (lam τ δ μ ω Mp γ p : ℝ) : Prop :=
  (∀ ε > 0, ∃ η > 0, ∀ x : ℝ → ℝ × ℝ × ℝ, IsForwardSolution lam τ δ μ ω Mp γ p x →
      dist (x 0) (endemic lam τ δ μ ω Mp) < η →
      ∀ t : ℝ, 0 ≤ t → dist (x t) (endemic lam τ δ μ ω Mp) < ε) ∧
  (∀ x : ℝ → ℝ × ℝ × ℝ, IsForwardSolution lam τ δ μ ω Mp γ p x →
      Tendsto x atTop (𝓝 (endemic lam τ δ μ ω Mp)))

/-- The parameter region left open by Gabriel (2015), above threshold: positive rates, moment and
exponent γ, ω ≥ 0, p ≥ 0, (p < 1 or δ < μ), R₀ > 1. -/
def Admissible (lam τ δ μ ω Mp γ p : ℝ) : Prop :=
  0 < lam ∧ 0 < τ ∧ 0 < δ ∧ 0 < μ ∧ 0 ≤ ω ∧ 0 < Mp ∧ 0 < γ ∧ 0 ≤ p ∧
    (p < 1 ∨ δ < μ) ∧ 1 < R0 lam τ δ μ

/-- A non-constant periodic solution: a forward solution, periodic with some period T > 0, that
is not constant in forward time. -/
def HasPeriodicOrbit (lam τ δ μ ω Mp γ p : ℝ) : Prop :=
  ∃ x : ℝ → ℝ × ℝ × ℝ, ∃ T : ℝ, 0 < T ∧ IsForwardSolution lam τ δ μ ω Mp γ p x ∧
    Function.Periodic x T ∧ ∃ t : ℝ, 0 < t ∧ x t ≠ x 0

/-- Either the endemic equilibrium is GAS throughout the region (p < 1 or δ < μ, R₀ > 1), or some
parameters of that region have a periodic orbit. -/
theorem statement :
    (∀ lam τ δ μ ω Mp γ p : ℝ, Admissible lam τ δ μ ω Mp γ p →
        GloballyAsymptoticallyStable lam τ δ μ ω Mp γ p) ∨
    (∃ lam τ δ μ ω Mp γ p : ℝ, Admissible lam τ δ μ ω Mp γ p ∧
        HasPeriodicOrbit lam τ δ μ ω Mp γ p) := by
  sorry

end Bio.prion_general_incidence_global_stability

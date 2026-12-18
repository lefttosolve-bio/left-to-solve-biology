import Mathlib

/-!
Formal statement of the biology problem glucose-insulin-sdm-global-stability:
Global stability of the glucose-insulin single-delay model at the fitted parameters of subjects 7 and 27.
https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability

The system is G'(t) = b − e G(t) − a G(t) I(t), I'(t) = d f(G(t − τ)) − c I(t),
where f(x) = x^γ / (α^γ + x^γ). The claim is global asymptotic stability of the unique
positive equilibrium at both fitted delays, for all strictly positive continuous histories.
The question about other delays below the Hopf threshold is a separate stretch goal.
-/

open Filter Topology

namespace Bio.glucose_insulin_sdm_global_stability

structure Parameters where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ
  e : ℝ
  α : ℝ
  γ : ℝ
  τ : ℝ

/-- The fitted parameter set for subject 7, with exact decimal values. -/
noncomputable def subject7 : Parameters where
  a := 0.000369212
  b := 1.24217
  c := 0.18146
  d := 18.9992
  e := 0.0000010081
  α := 102.628
  γ := 3.31137
  τ := 10.1688

/-- The fitted parameter set for subject 27, with exact decimal values. -/
noncomputable def subject27 : Parameters where
  a := 0.0000637576
  b := 0.246901
  c := 0.09
  d := 32.3333
  e := 0.00005
  α := 160
  γ := 3.2
  τ := 21.25

/-- The secretion response, using real powers. -/
noncomputable def response (p : Parameters) (x : ℝ) : ℝ :=
  x ^ p.γ / (p.α ^ p.γ + x ^ p.γ)

/-- The right-hand side at the current state (G, I) and delayed glucose gDelay. -/
noncomputable def field (p : Parameters) (z : ℝ × ℝ) (gDelay : ℝ) : ℝ × ℝ :=
  (p.b - p.e * z.1 - p.a * z.1 * z.2, p.d * response p gDelay - p.c * z.2)

/-- The open positive quadrant G, I > 0. -/
def quadrant : Set (ℝ × ℝ) := {z | 0 < z.1 ∧ 0 < z.2}

/-- A constant positive state is an equilibrium if its right-hand side vanishes. -/
def IsPositiveEquilibrium (p : Parameters) (z : ℝ × ℝ) : Prop :=
  z ∈ quadrant ∧ field p z z.1 = (0, 0)

/-- History times relative to the current time. -/
def historyInterval (p : Parameters) : Set ℝ := Set.Icc (-p.τ) 0

/-- A history is only used on [−τ, 0], where it is continuous and strictly positive. -/
def IsPositiveHistory (p : Parameters) (φ : ℝ → ℝ × ℝ) : Prop :=
  ContinuousOn φ (historyInterval p) ∧ ∀ s ∈ historyInterval p, φ s ∈ quadrant

/-- A global forward solution with positive continuous history, satisfying the equation for
all t ≥ 0, with a right derivative at t = 0. -/
def IsForwardSolution (p : Parameters) (x : ℝ → ℝ × ℝ) : Prop :=
  IsPositiveHistory p x ∧ ∀ t : ℝ, 0 ≤ t → x t ∈ quadrant ∧
    HasDerivWithinAt x (field p (x t) (x (t - p.τ)).1) (Set.Ici 0) t

/-- The solution segment at time t is within radius r of the constant history z in the
sup metric (for continuous segments on the compact history interval). -/
def SegmentClose (p : Parameters) (x : ℝ → ℝ × ℝ) (t : ℝ) (z : ℝ × ℝ) (r : ℝ) : Prop :=
  ∀ s ∈ historyInterval p, dist (x (t + s)) z < r

/-- Global existence for every positive continuous history, Lyapunov stability in the history
space, and convergence of all forward solutions. Convergence of the state to a constant also
implies uniform convergence of the history segments to that constant since the delay is fixed. -/
def GloballyAsymptoticallyStable (p : Parameters) (z : ℝ × ℝ) : Prop :=
  (∀ φ : ℝ → ℝ × ℝ, IsPositiveHistory p φ →
    ∃ x : ℝ → ℝ × ℝ, Set.EqOn x φ (historyInterval p) ∧ IsForwardSolution p x) ∧
  (∀ ε > 0, ∃ η > 0, ∀ x : ℝ → ℝ × ℝ, IsForwardSolution p x →
    SegmentClose p x 0 z η → ∀ t : ℝ, 0 ≤ t → SegmentClose p x t z ε) ∧
  (∀ x : ℝ → ℝ × ℝ, IsForwardSolution p x → Tendsto x atTop (𝓝 z))

/-- The unique positive equilibrium (G_b, I_b) is GAS for each fitted subject. -/
theorem statement :
    (∃ z : ℝ × ℝ, IsPositiveEquilibrium subject7 z ∧
      (∀ w : ℝ × ℝ, IsPositiveEquilibrium subject7 w → w = z) ∧
      GloballyAsymptoticallyStable subject7 z) ∧
    (∃ z : ℝ × ℝ, IsPositiveEquilibrium subject27 z ∧
      (∀ w : ℝ × ℝ, IsPositiveEquilibrium subject27 w → w = z) ∧
      GloballyAsymptoticallyStable subject27 z) := by
  sorry

end Bio.glucose_insulin_sdm_global_stability

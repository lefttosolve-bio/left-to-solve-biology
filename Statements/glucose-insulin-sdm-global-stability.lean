import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Calculus.Deriv.Basic

/-!
Formal statement of the biology problem glucose-insulin-sdm-global-stability:
Global stability of the glucose-insulin single-delay model (SDM) at the fitted parameters of subjects 7 and 27
https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability

The single-delay model (Panunzi–Palumbo–De Gaetano 2007; Li et al. 2012) is the 2D DDE
  G'(t) = b - e * G(t) - a * G(t) * I(t),
  I'(t) = d * f(G(t - τ)) - c * I(t),
with Hill secretion function f(x) = x ^ γ / (α ^ γ + x ^ γ), γ > 1, all parameters positive,
and positive continuous initial history on [-τ, 0].

We state that for both fitted parameter sets (Subject 7 and Subject 27 from Li et al. 2012),
there exists a unique positive equilibrium (Gb, Ib) and it is globally asymptotically stable
for all positive continuous initial histories (both Lyapunov stable in the sup norm on [-τ, 0]
and globally attractive as t → +∞).
-/

open Filter Topology

namespace Bio.glucose_insulin_sdm_global_stability

/-- Parameters of the glucose-insulin single-delay model (SDM). -/
structure Params where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ
  e : ℝ
  α : ℝ
  γ : ℝ
  τ : ℝ

/-- Fitted parameters of Subject 7 (Li et al. 2012):
a = 0.000369212, b = 1.24217, c = 0.18146, d = 18.9992,
e = 1.0081e-6, α = 102.628, γ = 3.31137, τ = 10.1688. -/
noncomputable def subject7 : Params where
  a := 369212 / 1000000000
  b := 124217 / 100000
  c := 18146 / 100000
  d := 189992 / 10000
  e := 10081 / 10000000000
  α := 102628 / 1000
  γ := 331137 / 100000
  τ := 101688 / 10000

/-- Fitted parameters of Subject 27 (Li et al. 2012):
a = 6.37576e-5, b = 0.246901, c = 0.09, d = 32.3333,
e = 5e-5, α = 160, γ = 3.2, τ = 21.25. -/
noncomputable def subject27 : Params where
  a := 637576 / 10000000000
  b := 246901 / 1000000
  c := 9 / 100
  d := 323333 / 10000
  e := 5 / 100000
  α := 160
  γ := 32 / 10
  τ := 2125 / 100

/-- The Hill insulin-secretion function f(x) = x ^ γ / (α ^ γ + x ^ γ). -/
noncomputable def hill (α γ x : ℝ) : ℝ :=
  x ^ γ / (α ^ γ + x ^ γ)

/-- A positive equilibrium (Gb, Ib) of the SDM. -/
def IsEquilibrium (p : Params) (eq : ℝ × ℝ) : Prop :=
  0 < eq.1 ∧ 0 < eq.2 ∧
  p.b - p.e * eq.1 - p.a * eq.1 * eq.2 = 0 ∧
  p.d * hill p.α p.γ eq.1 - p.c * eq.2 = 0

/-- A forward solution of the SDM with positive continuous initial history on [-τ, 0]. -/
def IsForwardSolution (p : Params) (G I : ℝ → ℝ) : Prop :=
  ContinuousOn G (Set.Icc (-p.τ) 0) ∧
  (∀ s ∈ Set.Icc (-p.τ) 0, 0 < G s) ∧
  0 < I 0 ∧
  ∀ t : ℝ, 0 ≤ t →
    HasDerivWithinAt G (p.b - p.e * G t - p.a * G t * I t) (Set.Ici 0) t ∧
    HasDerivWithinAt I (p.d * hill p.α p.γ (G (t - p.τ)) - p.c * I t) (Set.Ici 0) t

/-- Existence and uniqueness of the positive equilibrium, together with Lyapunov stability
and global attractivity for all positive continuous initial histories. -/
def GloballyAsymptoticallyStable (p : Params) : Prop :=
  ∃ eq : ℝ × ℝ, IsEquilibrium p eq ∧
    (∀ eq' : ℝ × ℝ, IsEquilibrium p eq' → eq' = eq) ∧
    (∀ ε > 0, ∃ η > 0, ∀ G I : ℝ → ℝ, IsForwardSolution p G I →
      (∀ s ∈ Set.Icc (-p.τ) 0, |G s - eq.1| < η) →
      |I 0 - eq.2| < η →
      ∀ t : ℝ, 0 ≤ t → |G t - eq.1| < ε ∧ |I t - eq.2| < ε) ∧
    (∀ G I : ℝ → ℝ, IsForwardSolution p G I →
      Tendsto G atTop (𝓝 eq.1) ∧ Tendsto I atTop (𝓝 eq.2))

/-- For both fitted parameter sets (Subject 7 and Subject 27), the unique positive equilibrium
of the glucose-insulin single-delay model is globally asymptotically stable. -/
theorem statement :
    GloballyAsymptoticallyStable subject7 ∧ GloballyAsymptoticallyStable subject27 := by
  sorry

end Bio.glucose_insulin_sdm_global_stability

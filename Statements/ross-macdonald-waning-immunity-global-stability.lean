import Mathlib.Data.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

/-!
Formal statement of the biology problem ross-macdonald-waning-immunity-global-stability
(explicitly cited Routh–Hurwitz local stability sub-target for all r₂ > 0, δ ≥ 0, R₀ > 1):
Global asymptotic stability of the endemic equilibrium of the Ross-Macdonald SIRS-SI model with waning immunity
https://lefttosolve.com/biology/p/ross-macdonald-waning-immunity-global-stability

The 5D Ross–Macdonald SIRS–SI system with waning immunity (Djaoue–Richard–Perasso–Damakoa 2026) is:
  S_h' = Λ_h - β_v I_v S_h - μ_h S_h + r_2 R_h,
  I_h' = β_v I_v S_h - (μ_h + δ + r_1) I_h,
  R_h' = r_1 I_h - (r_2 + μ_h) R_h,
  S_v' = Λ_v - β_h S_v I_h - μ_v S_v,
  I_v' = β_h S_v I_h - μ_v I_v,
with Λ_h, Λ_v, β_v, β_h, μ_h, μ_v, r_1, r_2 > 0 and δ ≥ 0.

The problem specification notes:
"When R₀ > 1 there is a unique endemic equilibrium E*. ... (Local stability of E* for r₂ > 0
is not proved in the source either; it may be an easy Routh-Hurwitz sub-target.)"

We state both:
1. Existence and uniqueness of the positive endemic equilibrium E* whenever R₀² > 1; and
2. Local asymptotic stability (hyperbolicity) of E* for ALL positive parameters with r₂ > 0,
   δ ≥ 0, and R₀² > 1: every complex root z of det(z I - J(E*)) = 0 satisfies Re(z) < 0,
   where J(E*) is the exact 5 × 5 Jacobian matrix of the ODE vector field at E*.
-/

namespace Bio.ross_macdonald_waning_immunity_global_stability

/-- Parameters of the 5D Ross–Macdonald SIRS–SI model with waning immunity. -/
structure Params where
  Λh : ℝ
  Λv : ℝ
  βv : ℝ
  βh : ℝ
  μh : ℝ
  μv : ℝ
  r1 : ℝ
  r2 : ℝ
  δ : ℝ

/-- Admissible parameter regime above the epidemic threshold R₀ > 1 (i.e. R₀² > 1), with r₂ > 0 and δ ≥ 0. -/
def Admissible (p : Params) : Prop :=
  0 < p.Λh ∧ 0 < p.Λv ∧ 0 < p.βv ∧ 0 < p.βh ∧
  0 < p.μh ∧ 0 < p.μv ∧ 0 < p.r1 ∧ 0 < p.r2 ∧ 0 ≤ p.δ ∧
  1 < (p.βv * p.βh * (p.Λh / p.μh) * (p.Λv / p.μv)) / ((p.μh + p.δ + p.r1) * p.μv)

/-- A 5-tuple (Sh, Ih, Rh, Sv, Iv) representing the positive endemic equilibrium E*. -/
structure State where
  Sh : ℝ
  Ih : ℝ
  Rh : ℝ
  Sv : ℝ
  Iv : ℝ

/-- E* is a strictly positive equilibrium of the 5D Ross–Macdonald ODE. -/
def IsEndemicEquilibrium (p : Params) (s : State) : Prop :=
  0 < s.Sh ∧ 0 < s.Ih ∧ 0 < s.Rh ∧ 0 < s.Sv ∧ 0 < s.Iv ∧
  p.Λh - p.βv * s.Iv * s.Sh - p.μh * s.Sh + p.r2 * s.Rh = 0 ∧
  p.βv * s.Iv * s.Sh - (p.μh + p.δ + p.r1) * s.Ih = 0 ∧
  p.r1 * s.Ih - (p.r2 + p.μh) * s.Rh = 0 ∧
  p.Λv - p.βh * s.Sv * s.Ih - p.μv * s.Sv = 0 ∧
  p.βh * s.Sv * s.Ih - p.μv * s.Iv = 0

/-- The exact 5 × 5 Jacobian matrix J(s) of the Ross–Macdonald ODE at state s, cast to ℂ. -/
def jacobianC (p : Params) (s : State) : Matrix (Fin 5) (Fin 5) ℂ :=
  !![(-(p.βv * s.Iv + p.μh) : ℂ), 0, (p.r2 : ℂ), 0, (-(p.βv * s.Sh) : ℂ);
     (p.βv * s.Iv : ℂ), (-(p.μh + p.δ + p.r1) : ℂ), 0, 0, (p.βv * s.Sh : ℂ);
     0, (p.r1 : ℂ), (-(p.r2 + p.μh) : ℂ), 0, 0;
     0, (-(p.βh * s.Sv) : ℂ), 0, (-(p.βh * s.Ih + p.μv) : ℂ), 0;
     0, (p.βh * s.Sv : ℂ), 0, (p.βh * s.Ih : ℂ), (-(p.μv) : ℂ)]

/-- For all admissible positive parameters with r₂ > 0, δ ≥ 0, and R₀ > 1, there is a unique
positive endemic equilibrium E*, and every complex eigenvalue of the 5 × 5 Jacobian J(E*)
has strictly negative real part (so E* is locally asymptotically stable). -/
theorem statement :
    ∀ p : Params, Admissible p →
      ∃ s : State, IsEndemicEquilibrium p s ∧
        (∀ s' : State, IsEndemicEquilibrium p s' → s' = s) ∧
        (∀ z : ℂ, Matrix.det (z • (1 : Matrix (Fin 5) (Fin 5) ℂ) - jacobianC p s) = 0 →
          z.re < 0) := by
  sorry

end Bio.ross_macdonald_waning_immunity_global_stability

import Mathlib

open Filter Topology

/-!
Formal statement of the biology problem `ross-macdonald-waning-immunity-global-stability`.

Ross-Macdonald SIRS-SI malaria model with waning immunity:
`S_h' = Λ_h - β_v I_v S_h - μ_h S_h + r_2 R_h`,
`I_h' = β_v I_v S_h - (μ_h + δ + r_1) I_h`,
`R_h' = r_1 I_h - (r_2 + μ_h) R_h`,
`S_v' = Λ_v - β_h S_v I_h - μ_v S_v`,
`I_v' = β_h S_v I_h - μ_v I_v`, with all parameters positive (`δ ≥ 0`).

The statement: if the endemic equilibrium `E*` is the unique positive equilibrium,
then `E*` is globally asymptotically stable in the interior of the feasible region.
The source assumes `R_0 > 1` for uniqueness; that hypothesis is not needed here since
uniqueness is stated directly.
-/

namespace Bio

/-- Parameters of the Ross-Macdonald SIRS-SI model with waning immunity. -/
structure RMParams where
  Λh : ℝ
  βv : ℝ
  μh : ℝ
  r2 : ℝ
  δ : ℝ
  r1 : ℝ
  Λv : ℝ
  βh : ℝ
  μv : ℝ
  hΛh : 0 < Λh
  hβv : 0 < βv
  hμh : 0 < μh
  hr2 : 0 < r2
  hδ : 0 ≤ δ
  hr1 : 0 < r1
  hΛv : 0 < Λv
  hβh : 0 < βh
  hμv : 0 < μv

/-- A trajectory of the Ross-Macdonald SIRS-SI model. -/
def IsSolution (p : RMParams) (Sh Ih Rh Sv Iv : ℝ → ℝ) : Prop :=
  (∀ t, HasDerivAt Sh (p.Λh - p.βv * Iv t * Sh t - p.μh * Sh t + p.r2 * Rh t) t) ∧
    (∀ t, HasDerivAt Ih (p.βv * Iv t * Sh t - (p.μh + p.δ + p.r1) * Ih t) t) ∧
      (∀ t, HasDerivAt Rh (p.r1 * Ih t - (p.r2 + p.μh) * Rh t) t) ∧
        (∀ t, HasDerivAt Sv (p.Λv - p.βh * Sv t * Ih t - p.μv * Sv t) t) ∧
          ∀ t, HasDerivAt Iv (p.βh * Sv t * Ih t - p.μv * Iv t) t

/-- A strictly positive endemic equilibrium. -/
def IsEndemic (p : RMParams) (Sh Ih Rh Sv Iv : ℝ) : Prop :=
  0 < Sh ∧ 0 < Ih ∧ 0 < Rh ∧ 0 < Sv ∧ 0 < Iv ∧
    p.Λh - p.βv * Iv * Sh - p.μh * Sh + p.r2 * Rh = 0 ∧
      p.βv * Iv * Sh - (p.μh + p.δ + p.r1) * Ih = 0 ∧
        p.r1 * Ih - (p.r2 + p.μh) * Rh = 0 ∧
          p.Λv - p.βh * Sv * Ih - p.μv * Sv = 0 ∧
            p.βh * Sv * Ih - p.μv * Iv = 0

/-- If the endemic equilibrium is unique, it is globally asymptotically stable in the
interior of the feasible region (all coordinates stay positive). -/
theorem ross_macdonald_waning_immunity_global_stability.statement :
    ∀ (p : RMParams) (Sh Ih Rh Sv Iv : ℝ → ℝ)
      (e : ℝ × ℝ × ℝ × ℝ × ℝ),
      IsSolution p Sh Ih Rh Sv Iv →
      (∀ t, 0 ≤ t → 0 < Sh t ∧ 0 < Ih t ∧ 0 < Rh t ∧ 0 < Sv t ∧ 0 < Iv t) →
      IsEndemic p e.1 e.2.1 e.2.2.1 e.2.2.2.1 e.2.2.2.2 →
      (∀ e' : ℝ × ℝ × ℝ × ℝ × ℝ,
        IsEndemic p e'.1 e'.2.1 e'.2.2.1 e'.2.2.2.1 e'.2.2.2.2 → e' = e) →
      Tendsto (fun t => (Sh t, Ih t, Rh t, Sv t, Iv t)) atTop (𝓝 e) := by
  sorry

end Bio

import Mathlib

/-!
# Ross-Macdonald model with waning immunity: global stability of the endemic equilibrium

With all parameters positive (except the disease-induced death rate `δ ≥ 0`), and
waning-immunity rate `r₂ > 0`, the Ross-Macdonald system with immunity loss is

`S_h' = Λ_h - β_v * I_v * S_h - μ_h * S_h + r₂ * R_h`
`I_h' = β_v * I_v * S_h - (μ_h + δ + r₁) * I_h`
`R_h' = r₁ * I_h - (r₂ + μ_h) * R_h`
`S_v' = Λ_v - β_h * S_v * I_h - μ_v * S_v`
`I_v' = β_h * S_v * I_h - μ_v * I_v`

When `R₀ > 1` (equivalently `β_v * β_h * Λ_v * Λ_h > μ_h * μ_v² * (μ_h + δ + r₁)`)
there is a unique endemic equilibrium, i.e. a strictly positive equilibrium with
`I_h > 0`. The statement asserts that this equilibrium is globally asymptotically
stable in the interior of the feasible region: every solution trajectory staying
strictly positive converges to it as `t → +∞`, for all parameter values with
`r₂ > 0` (including `δ = 0`). Formulating the endemic equilibrium by its defining
equations and uniqueness, the hypothesis is vacuous exactly when no endemic
equilibrium exists (`R₀ ≤ 1`).
-/

namespace Bio
namespace ross_macdonald_waning_immunity_global_stability

theorem statement :
    ∀ (Λh βv μh r2 δ r1 Λv βh μv : ℝ), 0 < Λh → 0 < βv → 0 < μh → 0 < r2 →
      0 ≤ δ → 0 < r1 → 0 < Λv → 0 < βh → 0 < μv →
      (∃! (E : ℝ × ℝ × ℝ × ℝ × ℝ),
        0 < E.1 ∧ 0 < E.2.1 ∧ 0 < E.2.2.1 ∧ 0 < E.2.2.2.1 ∧ 0 < E.2.2.2.2 ∧
        Λh - βv * E.2.2.2.2 * E.1 - μh * E.1 + r2 * E.2.2.1 = 0 ∧
        βv * E.2.2.2.2 * E.1 - (μh + δ + r1) * E.2.1 = 0 ∧
        r1 * E.2.1 - (r2 + μh) * E.2.2.1 = 0 ∧
        Λv - βh * E.2.2.2.1 * E.2.1 - μv * E.2.2.2.1 = 0 ∧
        βh * E.2.2.2.1 * E.2.1 - μv * E.2.2.2.2 = 0) →
      ∀ E : ℝ × ℝ × ℝ × ℝ × ℝ,
        (0 < E.1 ∧ 0 < E.2.1 ∧ 0 < E.2.2.1 ∧ 0 < E.2.2.2.1 ∧ 0 < E.2.2.2.2 ∧
          Λh - βv * E.2.2.2.2 * E.1 - μh * E.1 + r2 * E.2.2.1 = 0 ∧
          βv * E.2.2.2.2 * E.1 - (μh + δ + r1) * E.2.1 = 0 ∧
          r1 * E.2.1 - (r2 + μh) * E.2.2.1 = 0 ∧
          Λv - βh * E.2.2.2.1 * E.2.1 - μv * E.2.2.2.1 = 0 ∧
          βh * E.2.2.2.1 * E.2.1 - μv * E.2.2.2.2 = 0) →
      ∀ (S I R Sv Iv : ℝ → ℝ),
        (∀ t, HasDerivAt S (Λh - βv * Iv t * S t - μh * S t + r2 * R t) t) →
        (∀ t, HasDerivAt I (βv * Iv t * S t - (μh + δ + r1) * I t) t) →
        (∀ t, HasDerivAt R (r1 * I t - (r2 + μh) * R t) t) →
        (∀ t, HasDerivAt Sv (Λv - βh * Sv t * I t - μv * Sv t) t) →
        (∀ t, HasDerivAt Iv (βh * Sv t * I t - μv * Iv t) t) →
        (∀ t, 0 ≤ t → 0 < S t ∧ 0 < I t ∧ 0 < R t ∧ 0 < Sv t ∧ 0 < Iv t) →
        Filter.Tendsto (fun t => (S t, I t, R t, Sv t, Iv t)) Filter.atTop (nhds E) := by
  sorry

end ross_macdonald_waning_immunity_global_stability
end Bio

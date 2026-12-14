import Mathlib

/-!
# Glucose-insulin single-delay model (SDM): global stability at the fitted parameters

The SDM is the delay system

`G' (t) = b - e * G t - a * G t * I t`
`I' (t) = d * f (G (t - τ)) - c * I t`,   `f x = x ^ γ / (α ^ γ + x ^ γ)`,

with all parameters positive and positive continuous initial histories on
`[-τ, 0]`. There is a unique positive equilibrium `(G_b, I_b)`. For the fitted
parameter sets of Li et al. (2012) subjects 7 and 27 (below, as exact decimals),
the statement asserts that this equilibrium is globally asymptotically stable:
every solution with positive continuous initial history converges to it as
`t → +∞`. Solutions are quantified over all pairs of functions `G, I` that are
continuous on `[-τ, 0]`, positive there and for all `t ≥ 0`, and satisfy the
delay equations for `t > 0` (real powers in `f`). The equilibrium is introduced
by its defining equations and uniqueness, so no closed form is needed.
-/

namespace Bio
namespace glucose_insulin_sdm_global_stability

/-- The Hill secretion function `f x = x ^ γ / (α ^ γ + x ^ γ)`. -/
noncomputable def hill (α γ x : ℝ) : ℝ := x ^ γ / (α ^ γ + x ^ γ)

/-- A positive equilibrium of the SDM: both coordinates positive and both
right-hand sides vanish. -/
def Equil (a b c d e α γ Gb Ib : ℝ) : Prop :=
  0 < Gb ∧ 0 < Ib ∧ b - e * Gb - a * Gb * Ib = 0 ∧ d * hill α γ Gb - c * Ib = 0

/-- Global asymptotic stability of the positive equilibrium for the SDM with the
given parameters and delay `τ`. -/
def GAS (a b c d e α γ τ : ℝ) : Prop :=
  (∃! E : ℝ × ℝ, Equil a b c d e α γ E.1 E.2) →
  ∀ E : ℝ × ℝ, Equil a b c d e α γ E.1 E.2 →
  ∀ G I : ℝ → ℝ,
    ContinuousOn G (Set.Icc (-τ) 0) → ContinuousOn I (Set.Icc (-τ) 0) →
    (∀ s ∈ Set.Icc (-τ) 0, 0 < G s ∧ 0 < I s) →
    (∀ t, 0 < t → HasDerivAt G (b - e * G t - a * G t * I t) t) →
    (∀ t, 0 < t → HasDerivAt I (d * hill α γ (G (t - τ)) - c * I t) t) →
    (∀ t, 0 ≤ t → 0 < G t ∧ 0 < I t) →
    Filter.Tendsto (fun t => (G t, I t)) Filter.atTop (nhds E)

theorem statement :
    GAS (369212 / 1000000000) (124217 / 100000) (18146 / 100000) (189992 / 10000)
        (10081 / 10000000000) (102628 / 1000) (331137 / 100000) (101688 / 10000) ∧
    GAS (637576 / 10000000000) (246901 / 1000000) (9 / 100) (323333 / 10000)
        (5 / 100000) 160 (16 / 5) (85 / 4) := by
  sorry

end glucose_insulin_sdm_global_stability
end Bio

import Mathlib.Analysis.Calculus.Deriv.Basic

/-!
# The Wilhelm–Heinrich oscillator

Proposed formal statement of the full uniqueness question. Time and concentrations
are unscaled, and the rate constants follow the order in the problem file.
No assumption of stability, isolation or a preferred phase is imposed.
-/

namespace Bio.wilhelm_heinrich_oscillator_unique_limit_cycle

/-- A nonconstant positive solution on the whole real line with a common
positive period for all three concentrations. The period need not be minimal. -/
def IsCycle (k₁ k₂ k₃ k₄ k₅ : ℝ) (x y z : ℝ → ℝ) : Prop :=
  (∀ t : ℝ, 0 < x t ∧ 0 < y t ∧ 0 < z t) ∧
  (∀ t : ℝ,
    HasDerivAt x ((k₁ - k₄) * x t - k₂ * x t * y t) t ∧
    HasDerivAt y (k₅ * z t - k₃ * y t) t ∧
    HasDerivAt z (k₄ * x t - k₅ * z t) t) ∧
  (∃ T : ℝ, 0 < T ∧ ∀ t : ℝ,
    x (t + T) = x t ∧ y (t + T) = y t ∧ z (t + T) = z t) ∧
  (∃ s t : ℝ, x s ≠ x t ∨ y s ≠ y t ∨ z s ≠ z t)

/-- Above the Hopf threshold there exists one positive periodic orbit.
Every other positive nonconstant periodic solution is a time translate of it. -/
theorem statement (k₁ k₂ k₃ k₄ k₅ : ℝ)
    (h₁ : 0 < k₁) (h₂ : 0 < k₂) (h₃ : 0 < k₃) (h₄ : 0 < k₄) (h₅ : 0 < k₅)
    (hosc : k₃ + k₅ < k₁ - k₄) :
    ∃ x y z : ℝ → ℝ, IsCycle k₁ k₂ k₃ k₄ k₅ x y z ∧
      ∀ u v w : ℝ → ℝ, IsCycle k₁ k₂ k₃ k₄ k₅ u v w →
        ∃ τ : ℝ, ∀ t : ℝ,
          u t = x (t + τ) ∧ v t = y (t + τ) ∧ w t = z (t + τ) := by
  sorry

end Bio.wilhelm_heinrich_oscillator_unique_limit_cycle

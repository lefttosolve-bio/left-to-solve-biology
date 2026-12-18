import Mathlib

/-!
Formal statement of the biology problem luria-delbruck-dsd-threshold: Critical values for
 the mode of the canonical sequence of discretised Lea–Coulson (Luria–Delbrück) mutant-number laws.
https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold

For γ > 0, set ψ_γ(x) = x (x^(-γ) - (x+1)^(-γ)). The critical value γᵢ is the
unique positive γ for which ψ_γ(i+1) = ψ_γ(i+2). The critical values strictly decrease
to zero, and when γ is strictly between γᵢ₊₁ and γᵢ the mode is at n = i+2.

The warm-up is the nonincrease of ψ_γ on the positive integers for γ > γ₀.
By the stated DSD criterion, this also gives DSD for every truncation K ≥ 2:
the canonical sequence rⱼ = θ ψ_γ(j+1), for 0 ≤ j ≤ K−2, is then nonincreasing.
-/

open Filter Topology

namespace Bio.luria_delbruck_dsd_threshold

/-- The canonical sequence is obtained by sampling this function at positive integers
and multiplying by the scale θ. -/
noncomputable def psi (γ x : ℝ) : ℝ :=
  x * (Real.rpow x (-γ) - Real.rpow (x + 1) (-γ))

/-- Only positive roots count; the equality at γ = 0 does not define a threshold. -/
def IsThreshold (i : ℕ) (γ : ℝ) : Prop :=
  0 < γ ∧ psi γ ((i : ℝ) + 1) = psi γ ((i : ℝ) + 2)

/-- The unique positive thresholds strictly decrease to zero. Between successive
thresholds the integer sequence increases up to `i + 2` and is nonincreasing thereafter.
Above the first threshold it is nonincreasing on all positive integers. -/
theorem statement :
    ∃ critical : ℕ → ℝ,
      (∀ i : ℕ, IsThreshold i (critical i) ∧
        ∀ γ : ℝ, IsThreshold i γ → γ = critical i) ∧
      StrictAnti critical ∧
      Tendsto critical atTop (𝓝 0) ∧
      (∀ (i : ℕ) (γ : ℝ), critical (i + 1) < γ → γ < critical i →
        (∀ n : ℕ, 1 ≤ n → n < i + 2 → psi γ (n : ℝ) < psi γ ((n : ℝ) + 1)) ∧
        (∀ n : ℕ, i + 2 ≤ n → psi γ ((n : ℝ) + 1) ≤ psi γ (n : ℝ))) ∧
      (∀ (γ : ℝ), critical 0 < γ →
        ∀ n : ℕ, 1 ≤ n → psi γ ((n : ℝ) + 1) ≤ psi γ (n : ℝ)) := by
  sorry

end Bio.luria_delbruck_dsd_threshold

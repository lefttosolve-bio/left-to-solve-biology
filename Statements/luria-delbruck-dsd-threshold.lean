import Mathlib

/-!
Formal statement of the biology problem luria-delbruck-dsd-threshold:
Critical values for the mode of the canonical sequence of discretised
Lea-Coulson (Luria-Delbruck) mutant-number laws.
https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold

For gamma > 0 and real x >= 1, psi gamma x is
x * (x^(-gamma) - (x+1)^(-gamma)), with real powers (Real.rpow, written
with the ^ notation in the definition below). Only gamma > 0 and x >= 1
(in the sequence clauses, integer n >= 1) are quantified over.

The statement asserts: for each i >= 0 there is a unique gamma > 0 with
psi gamma (i+1) = psi gamma (i+2); naming this gamma by gamma_i gives a
strictly decreasing sequence of positive reals tending to 0; for gamma
strictly between gamma_{i+1} and gamma_i, the integer sequence
n ↦ psi gamma n (n >= 1) strictly increases up to its maximum at
n = i+2 and is nonincreasing afterwards; and (warm-up) for every
gamma > gamma_0 the integer sequence is nonincreasing.
-/

namespace Bio.luria_delbruck_dsd_threshold

/-- The function psi_gamma(x) = x * (x^(-gamma) - (x+1)^(-gamma)),
for real gamma and x (only gamma > 0 and x >= 1 are used below). -/
noncomputable def psi (γ x : ℝ) : ℝ :=
  x * (x ^ (-γ) - (x + 1) ^ (-γ))

theorem statement :
    ∃ γ : ℕ → ℝ,
      (∀ i : ℕ, ∃! g : ℝ, 0 < g ∧
        psi g ((i + 1 : ℕ) : ℝ) = psi g ((i + 2 : ℕ) : ℝ)) ∧
      (∀ i : ℕ, 0 < γ i ∧
        psi (γ i) ((i + 1 : ℕ) : ℝ) = psi (γ i) ((i + 2 : ℕ) : ℝ)) ∧
      (∀ i : ℕ, γ (i + 1) < γ i) ∧
      Filter.Tendsto γ Filter.atTop (nhds 0) ∧
      (∀ i : ℕ, ∀ g : ℝ, γ (i + 1) < g → g < γ i →
        (∀ n : ℕ, 1 ≤ n → n < i + 2 →
          psi g (n : ℝ) < psi g ((n + 1 : ℕ) : ℝ)) ∧
        (∀ n : ℕ, i + 2 ≤ n →
          psi g ((n + 1 : ℕ) : ℝ) ≤ psi g (n : ℝ)) ∧
        (∀ n : ℕ, 1 ≤ n →
          psi g (n : ℝ) ≤ psi g ((i + 2 : ℕ) : ℝ))) ∧
      (∀ g : ℝ, γ 0 < g → ∀ n : ℕ, 1 ≤ n →
        psi g ((n + 1 : ℕ) : ℝ) ≤ psi g (n : ℝ)) := by
  sorry

end Bio.luria_delbruck_dsd_threshold

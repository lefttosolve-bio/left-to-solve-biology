import Mathlib

/-!
Formal statement of the biology problem `multitype-final-size-detailed-balance-k3`.

Multitype SIR final-size with detailed balance, Bizzotto-Ball-Britton
Conjecture 3.1, first target `k = 3`.  Types `j = 1,2,3` have population
fractions `π_j > 0` and a mean-contact matrix `M = (m_ij) ≥ 0` with row sums
`r_i` and detailed balance `π_i m_ij = π_j m_ji`.  The final attack fractions
`τ` are the largest solution of
`1 - τ_j = exp(-∑_i π_i τ_i m_ij / π_j)`, and `τ̄ = ∑_j π_j τ_j`.

The conjecture: if the maximiser of `τ̄` over the detailed-balance admissible
set lies in the interior (all entries of `M` positive), then the final attack
fractions satisfy `τ_i > 0` and `1/(1 - τ_i) - r_i = c` for one constant `c > 0`.
-/

open scoped BigOperators

namespace Bio

/-- The detailed-balance admissible set for `k = 3`: nonnegative matrices with
the given row sums `r` and satisfying `π_i m_ij = π_j m_ji`. -/
def Admissible (π r : Fin 3 → ℝ) (M : Matrix (Fin 3) (Fin 3) ℝ) : Prop :=
  (∀ i j, 0 ≤ M i j) ∧
    (∀ i, ∑ j, M i j = r i) ∧
      (∀ i j, π i * M i j = π j * M j i)

/-- The final attack fractions: the largest solution in `[0,1]^3` of the
final-size equations `1 - τ_j = exp(-∑_i π_i τ_i m_ij / π_j)`. -/
def IsFinalAttack (π : Fin 3 → ℝ) (M : Matrix (Fin 3) (Fin 3) ℝ)
    (τ : Fin 3 → ℝ) : Prop :=
  (∀ j, 0 ≤ τ j ∧ τ j ≤ 1) ∧
    (∀ j, 1 - τ j = Real.exp (-(∑ i, π i * τ i * M i j) / π j)) ∧
      ∀ σ : Fin 3 → ℝ, (∀ j, 0 ≤ σ j ∧ σ j ≤ 1) →
        (∀ j, 1 - σ j = Real.exp (-(∑ i, π i * σ i * M i j) / π j)) →
        ∀ j, σ j ≤ τ j

/-- The overall attack rate `τ̄ = ∑_j π_j τ_j`. -/
noncomputable def attackRate (π τ : Fin 3 → ℝ) : ℝ :=
  ∑ j, π j * τ j

/-- Bizzotto-Ball-Britton Conjecture 3.1 for `k = 3`: at an interior maximiser
of the attack rate over the detailed-balance admissible set, the final attack
fractions satisfy `τ_i > 0` and `1/(1 - τ_i) - r_i = c` for one `c > 0`. -/
theorem multitype_final_size_detailed_balance_k3.statement :
    ∀ (π r : Fin 3 → ℝ) (M : Matrix (Fin 3) (Fin 3) ℝ) (τ : Fin 3 → ℝ),
      (∀ j, 0 < π j) →
      (∀ i, 0 < r i) →
      Admissible π r M →
      (∀ i j, 0 < M i j) →
      IsFinalAttack π M τ →
      (∀ (M' : Matrix (Fin 3) (Fin 3) ℝ) (τ' : Fin 3 → ℝ),
        Admissible π r M' → IsFinalAttack π M' τ' →
          attackRate π τ' ≤ attackRate π τ) →
      ∃ c : ℝ, 0 < c ∧ ∀ i, 0 < τ i ∧ 1 / (1 - τ i) - r i = c := by
  sorry

end Bio

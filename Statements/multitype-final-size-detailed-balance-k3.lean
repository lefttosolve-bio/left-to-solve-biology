import Mathlib

/-!
Formal statement of the biology problem multitype-final-size-detailed-balance-k3:
Interior maximisers of the multitype SIR final size under detailed balance
(Bizzotto–Ball–Britton, Conjecture 3.1, with k = |A| = 3).
https://lefttosolve.com/biology/p/multitype-final-size-detailed-balance-k3

Here A consists of all three types, so it imposes no additional zero entries and there
are no conditions on types outside A. Interior is relative to the affine span of the
admissible set, since detailed balance and the fixed row sums impose affine constraints.
-/

open scoped BigOperators

namespace Bio.multitype_final_size_detailed_balance_k3

abbrev GroupVector := Fin 3 → ℝ
abbrev ContactMatrix := Matrix (Fin 3) (Fin 3) ℝ

/-- Nonnegative contact matrices with row sums r and detailed balance with respect to π. -/
def admissible (π r : GroupVector) : Set ContactMatrix :=
  {M | (∀ i j, 0 ≤ M i j) ∧
    (∀ i, (∑ j, M i j) = r i) ∧
    (∀ i j, π i * M i j = π j * M j i)}

/-- Solutions of the final-size equation in the cube of attack fractions. -/
def finalSizeSolutions (π : GroupVector) (M : ContactMatrix) : Set GroupVector :=
  {τ | (∀ j, 0 ≤ τ j ∧ τ j ≤ 1) ∧
    (∀ j, 1 - τ j = Real.exp (-((∑ i, π i * τ i * M i j) / π j)))}

/-- The attack fractions are given by the greatest solution in the pointwise order. -/
def IsFinalSize (π : GroupVector) (M : ContactMatrix) (τ : GroupVector) : Prop :=
  IsGreatest (finalSizeSolutions π M) τ

/-- The overall attack fraction. -/
noncomputable def overallAttack (π τ : GroupVector) : ℝ :=
  ∑ i, π i * τ i

/-- The scalar balance obtained by taking logs and summing the final-size equations
with weights π, using the row sums r. -/
noncomputable def aggregateBalance (π r τ : GroupVector) : ℝ :=
  ∑ i, π i * (-Real.log (1 - τ i) - r i * τ i)

/-- The threshold vector used in the bound of Theorem 3.5. -/
noncomputable def thresholdAttack (r : GroupVector) (c : ℝ) : GroupVector :=
  fun i => if 1 < c + r i then 1 - 1 / (c + r i) else 0

/-- The bound τ* of Theorem 3.5 in scalar-balance form. If some r i > 1, the
threshold vector at the unique positive zero of the aggregate balance gives τ*.
If all r i ≤ 1, the bound is zero. -/
noncomputable def tauStar (π r : GroupVector) : ℝ :=
  sSup ({0} ∪ {z : ℝ | ∃ c > 0,
    aggregateBalance π r (thresholdAttack r c) = 0 ∧
      z = overallAttack π (thresholdAttack r c)})

/-- A global maximiser compared with the greatest final-size solution of every
admissible matrix. -/
def IsMaximiser (π r : GroupVector) (M : ContactMatrix) (τ : GroupVector) : Prop :=
  M ∈ admissible π r ∧ IsFinalSize π M τ ∧
    ∀ N ∈ admissible π r, ∀ σ, IsFinalSize π N σ →
      overallAttack π σ ≤ overallAttack π τ

/-- The full-support, three-type case of the interior-maximiser claim. -/
theorem statement :
    ∀ π r : GroupVector, (∀ i, 0 < π i) → (∑ i, π i) = 1 → (∀ i, 0 < r i) →
    ∀ (M : ContactMatrix) (τ : GroupVector),
      IsMaximiser π r M τ → M ∈ intrinsicInterior ℝ (admissible π r) →
      (∃ c : ℝ, 0 < c ∧ ∀ i, 0 < τ i ∧ 1 / (1 - τ i) - r i = c) ∧
        overallAttack π τ = tauStar π r := by
  sorry

end Bio.multitype_final_size_detailed_balance_k3

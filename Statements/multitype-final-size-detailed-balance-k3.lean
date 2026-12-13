import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Fin.VecNotation

/-!
Formal statement of the biology problem multitype-final-size-detailed-balance-k3:
Interior maximisers of the multitype SIR final size under detailed balance
(Bizzotto-Ball-Britton Conjecture 3.1, k = 3, |A| = 3).
https://lefttosolve.com/biology/p/multitype-final-size-detailed-balance-k3

For k = 3 types with population fractions π_j > 0 (∑_j π_j = 1) and row sums r_j > 0,
an admissible mean-contact matrix M = (m_{ij}) ≥ 0 satisfies detailed balance
π_i m_{ij} = π_j m_{ji} and ∑_j m_{ij} = r_i.
The final attack fractions τ = (τ_1, τ_2, τ_3) ∈ [0, 1]^3 are the largest solution to
  1 - τ_j = exp(- ∑_i π_i τ_i m_{ij} / π_j),
and the overall final epidemic size is τ̄ = ∑_j π_j τ_j.

The Theorem 3.5 upper bound τ* is the supremum of ∑_j π_j τ_j over all τ ∈ [0, 1)^3
satisfying ∑_j π_j (-log(1 - τ_j) - r_j τ_j) ≤ 0.

Conjecture 3.1 (for k = 3, |A| = 3, in the supercritical regime ∃ j, 1 < r_j):
if M lies in the interior of the admissible set (all m_{ij} > 0) and maximises τ̄ over
all admissible matrices, then τ_j ∈ (0, 1) and 1 / (1 - τ_j) - r_j = c for all j
(for some c > 0), and τ̄ equals τ*.
-/

open scoped BigOperators

namespace Bio.multitype_final_size_detailed_balance_k3

/-- Population fractions π in the open 3-simplex: π_j > 0 and ∑_j π_j = 1. -/
def IsSimplex (π : Fin 3 → ℝ) : Prop :=
  (∀ j : Fin 3, 0 < π j) ∧ ∑ j : Fin 3, π j = 1

/-- Admissible detailed-balance mean-contact matrices M^{DB}_{π, r}. -/
def Admissible (π r : Fin 3 → ℝ) (M : Fin 3 → Fin 3 → ℝ) : Prop :=
  (∀ i j : Fin 3, 0 ≤ M i j) ∧
  (∀ i j : Fin 3, π i * M i j = π j * M j i) ∧
  (∀ i : Fin 3, ∑ j : Fin 3, M i j = r i)

/-- Interior of M^{DB}_{π, r} (the |A| = 3 case): all entries strictly positive. -/
def InInterior (π r : Fin 3 → ℝ) (M : Fin 3 → Fin 3 → ℝ) : Prop :=
  Admissible π r M ∧ ∀ i j : Fin 3, 0 < M i j

/-- A solution τ ∈ [0, 1]^3 to the multitype SIR final-size equation. -/
def IsFinalSizeSol (π : Fin 3 → ℝ) (M : Fin 3 → Fin 3 → ℝ) (τ : Fin 3 → ℝ) : Prop :=
  (∀ j : Fin 3, 0 ≤ τ j ∧ τ j ≤ 1) ∧
  ∀ j : Fin 3, 1 - τ j = Real.exp (-(∑ i : Fin 3, π i * τ i * M i j / π j))

/-- The maximal (componentwise largest) solution to the final-size equation. -/
def IsMaxFinalSize (π : Fin 3 → ℝ) (M : Fin 3 → Fin 3 → ℝ) (τ : Fin 3 → ℝ) : Prop :=
  IsFinalSizeSol π M τ ∧ ∀ σ : Fin 3 → ℝ, IsFinalSizeSol π M σ → ∀ j : Fin 3, σ j ≤ τ j

/-- Overall final epidemic size τ̄ = ∑_j π_j τ_j. -/
def overallFinalSize (π τ : Fin 3 → ℝ) : ℝ :=
  ∑ j : Fin 3, π j * τ j

/-- Relaxed feasible set for the Theorem 3.5 upper bound. -/
def RelaxedFeasible (π r : Fin 3 → ℝ) (τ : Fin 3 → ℝ) : Prop :=
  (∀ j : Fin 3, 0 ≤ τ j ∧ τ j < 1) ∧
  ∑ j : Fin 3, π j * (-Real.log (1 - τ j) - r j * τ j) ≤ 0

/-- The upper bound τ* of Theorem 3.5. -/
noncomputable def tauStar (π r : Fin 3 → ℝ) : ℝ :=
  sSup { x : ℝ | ∃ τ : Fin 3 → ℝ, RelaxedFeasible π r τ ∧ x = overallFinalSize π τ }

/-- Main theorem: existence and uniqueness of the maximal final-size solution, and the
interior-maximiser property of Bizzotto-Ball-Britton Conjecture 3.1 for k = 3, |A| = 3. -/
theorem statement :
    ∀ (π r : Fin 3 → ℝ), IsSimplex π → (∀ j : Fin 3, 0 < r j) →
      (∀ M : Fin 3 → Fin 3 → ℝ, Admissible π r M → ∃! τ : Fin 3 → ℝ, IsMaxFinalSize π M τ) ∧
      ((∃ j : Fin 3, 1 < r j) →
        ∀ (M : Fin 3 → Fin 3 → ℝ) (τ : Fin 3 → ℝ),
          InInterior π r M →
          IsMaxFinalSize π M τ →
          (∀ (M' : Fin 3 → Fin 3 → ℝ) (τ' : Fin 3 → ℝ),
            Admissible π r M' → IsMaxFinalSize π M' τ' →
              overallFinalSize π τ' ≤ overallFinalSize π τ) →
          (∀ j : Fin 3, 0 < τ j ∧ τ j < 1) ∧
          (∃ c : ℝ, 0 < c ∧ ∀ j : Fin 3, 1 / (1 - τ j) - r j = c) ∧
          overallFinalSize π τ = tauStar π r) := by
  sorry

end Bio.multitype_final_size_detailed_balance_k3

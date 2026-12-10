import Mathlib

/-!
# Multitype SIR final size under detailed balance: interior maximisers for `k = 3`

Types `j = 1, 2, 3` have population fractions `π j > 0`, `∑ π = 1`, and a
mean-contact matrix `m ≥ 0` satisfying detailed balance `π i * m i j = π j * m j i`
and row sums `r i > 0`. The final attack fractions `τ` are the largest solution of
`1 - τ j = exp (-(∑ i, π i * τ i * m i j) / π j)`, and `τ̄ = ∑ i, π i * τ i`.
Here `τ` is taken as the componentwise supremum of all subsolutions in `[0, 1]^3`
(the greatest fixed point, by Knaster-Tarski, of the monotone final-size map).

Conjecture 3.1 of Bizzotto-Ball-Britton asserts that if a maximiser of `τ̄` over
the admissible class lies in the interior of the admissible class (here, with
`A = {1, 2, 3}`, the whole class, interior taken relative to the detailed-balance
and row-sum constraints), then `1 / (1 - τ i) - r i = c` for a constant `c > 0`
(and `τ i > 0`), and `τ̄` attains the upper bound `τ*` of their Theorem 3.5:
`τ* = 0` if all `r i ≤ 1`, else
`τ* = ∑ i, π i * max (1 - λ* / (1 + λ* * r i)) 0`, where `λ* > 0` is the unique
positive solution of
`∑ i, π i * max (log ((1 + λ * r i) / λ)) 0
  = ∑ i, r i * π i * max (1 - λ / (1 + λ * r i)) 0`
(Theorem 3.5 of the paper; `λ*` is defined here as the supremum of its solution
set, which is the unique solution when some `r i > 1`).

The statement is the case `k = 3`, `|A| = 3` of the conjecture.
-/

namespace Bio
namespace multitype_final_size_detailed_balance_k3

/-- The admissible mixing matrices: nonnegative, detailed balance with weights
`π`, and row sums `r`. -/
def Adm (π r : Fin 3 → ℝ) (m : Matrix (Fin 3) (Fin 3) ℝ) : Prop :=
  (∀ i j, 0 ≤ m i j) ∧ (∀ i j, π i * m i j = π j * m j i) ∧
    (∀ i, ∑ j, m i j = r i)

/-- Directions preserving detailed balance and the row sums. -/
def Dir (π : Fin 3 → ℝ) (S : Matrix (Fin 3) (Fin 3) ℝ) : Prop :=
  (∀ i j, π i * S i j = π j * S j i) ∧ (∀ i, ∑ j, S i j = 0)

/-- The final-size map `x ↦ fun j => 1 - exp (-(∑ i, π i * x i * m i j) / π j)`. -/
noncomputable def Fmap (π : Fin 3 → ℝ) (m : Matrix (Fin 3) (Fin 3) ℝ)
    (x : Fin 3 → ℝ) : Fin 3 → ℝ :=
  fun j => 1 - Real.exp (-(∑ i, π i * x i * m i j) / π j)

/-- Subsolutions of the final-size map in `[0, 1]^3`. -/
def Sub (π : Fin 3 → ℝ) (m : Matrix (Fin 3) (Fin 3) ℝ) (x : Fin 3 → ℝ) : Prop :=
  (∀ k, 0 ≤ x k ∧ x k ≤ 1) ∧ (∀ k, x k ≤ Fmap π m x k)

/-- The final attack fractions: the componentwise supremum of all subsolutions of
the final-size map in `[0, 1]^3`, i.e. its greatest fixed point. -/
noncomputable def tau (π : Fin 3 → ℝ) (m : Matrix (Fin 3) (Fin 3) ℝ) : Fin 3 → ℝ :=
  fun j => sSup {y | ∃ x : Fin 3 → ℝ, Sub π m x ∧ y = x j}

/-- The overall final attack fraction `τ̄ = ∑ i, π i * τ i`. -/
noncomputable def taubar (π : Fin 3 → ℝ) (m : Matrix (Fin 3) (Fin 3) ℝ) : ℝ :=
  ∑ i, π i * tau π m i

/-- The solution set of equation (11) of Theorem 3.5. -/
noncomputable def lamSet (π r : Fin 3 → ℝ) : Set ℝ :=
  {lam | 0 < lam ∧ (∑ i, π i * max (Real.log ((1 + lam * r i) / lam)) 0) =
    ∑ i, r i * π i * max (1 - lam / (1 + lam * r i)) 0}

/-- The unique positive solution `λ*` of equation (11), as the supremum of its
solution set. -/
noncomputable def lamStar (π r : Fin 3 → ℝ) : ℝ :=
  sSup (lamSet π r)

/-- The upper bound `τ*` of Theorem 3.5. -/
noncomputable def tauStar (π r : Fin 3 → ℝ) : ℝ :=
  if ∀ i, r i ≤ 1 then 0
  else ∑ i, π i * max (1 - lamStar π r / (1 + lamStar π r * r i)) 0

theorem statement :
    ∀ (π r : Fin 3 → ℝ), (∀ i, 0 < π i) → (∑ i, π i = 1) → (∀ i, 0 < r i) →
    ∀ m : Matrix (Fin 3) (Fin 3) ℝ, Adm π r m →
    (∀ m' : Matrix (Fin 3) (Fin 3) ℝ, Adm π r m' → taubar π m' ≤ taubar π m) →
    (∃ ε : ℝ, 0 < ε ∧ ∀ S : Matrix (Fin 3) (Fin 3) ℝ, (∀ i j, |S i j| ≤ ε) → Dir π S →
      Adm π r (m + S)) →
    (∃ c : ℝ, 0 < c ∧ ∀ i, 0 < tau π m i ∧ 1 / (1 - tau π m i) - r i = c) ∧
    taubar π m = tauStar π r := by
  sorry

end multitype_final_size_detailed_balance_k3
end Bio

import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Data.Complex.Basic

namespace Five

/-- CTLN weights in the missing-edge convention. -/
noncomputable def weight (N : Fin 5 → Fin 5 → ℤ) (ε δ : ℝ) (i j : Fin 5) : ℝ :=
  if i = j then 0 else if N i j = 1 then -1-δ else -1+ε

/-- zI − J for the active CTLN Jacobian J = −I + W. -/
noncomputable def charMatrix (N : Fin 5 → Fin 5 → ℤ) (ε δ : ℝ) (z : ℂ) :
    Matrix (Fin 5) (Fin 5) ℂ :=
  Matrix.of fun i j => (if i = j then z+1 else 0) - (weight N ε δ i j : ℂ)

end Five

/-- Part (a). On a full support of size five, there is no outside
target. This is the five-active-vertex case singled out by the question.
The result holds for real legal parameters. -/
def Five.cliqueRule : Prop :=
  ∀ (N : Fin 5 → Fin 5 → ℤ) (ε δ θ : ℝ) (x : Fin 5 → ℝ),
    (∀ i, N i i = 0) → (∀ i j, N i j = 0 ∨ N i j = 1) →
    0 < ε → 0 < δ → ε < δ / (1 + δ) → 0 < θ →
    (∀ i, 0 < x i) →
    (∀ i, x i = max 0 (θ + ∑ j, Five.weight N ε δ i j * x j)) →
    (∀ z : ℂ, (Five.charMatrix N ε δ z).det = 0 → z.re < 0) →
    ∀ i j, N i j = 0

namespace Nine

/-- Standard CTLN weights. N i j = 1 means j → i is missing. -/
noncomputable def weight (N : Fin 9 → Fin 9 → ℤ) (i j : Fin 9) : ℝ :=
  if i = j then 0 else if N i j = 1 then -1-(1/2) else -1+(1/4)

/-- Characteristic matrix zI − J with J = −I + W. -/
noncomputable def charMatrix (N : Fin 9 → Fin 9 → ℤ) (z : ℂ) :
    Matrix (Fin 9) (Fin 9) ℂ :=
  Matrix.of fun i j => (if i = j then z+1 else 0) - (weight N i j : ℂ)

/-- A nine-vertex example at ε = 1/4, δ = 1/2 and θ = 1.
All vertices are active, so there are no off-support inequalities.
A missing arc between distinct vertices rules out a clique. -/
def standardExample (N : Fin 9 → Fin 9 → ℤ) (x : Fin 9 → ℝ) : Prop :=
  (∀ i, N i i = 0) ∧
  (∀ i j, N i j = 0 ∨ N i j = 1) ∧
  (∃ i j, i ≠ j ∧ N i j = 1) ∧
  (∀ i, 0 < x i) ∧
  (∀ i, x i = max 0 (1 + ∑ j, weight N i j * x j)) ∧
  (∀ z : ℂ, (charMatrix N z).det = 0 → z.re < 0)

end Nine

/-- Five active neurons require a clique. At the standard weights a
counterexample exists with nine active neurons. The latter is an
existence claim and makes no minimality assertion at those weights. -/
theorem Bio.ctln_target_free_clique_smallest_counterexample.statement :
    Five.cliqueRule ∧ ∃ (N : Fin 9 → Fin 9 → ℤ) (x : Fin 9 → ℝ), Nine.standardExample N x := by sorry

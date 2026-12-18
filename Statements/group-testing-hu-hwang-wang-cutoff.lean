import Mathlib

/-!
Formal statement of the Hu–Hwang–Wang cutoff problem in adaptive group testing.
https://lefttosolve.com/biology/p/group-testing-hu-hwang-wang-cutoff

Among `n` items there are exactly `d` defectives, with `0 < d < n`. A pooled test
is positive exactly when the pool contains a defective. The minimax test count
`M d n` is at most `n - 1` by individual testing, and the conjecture is that
this bound is attained whenever `n ≤ 3 * d`.

The requested progress is a uniform cutoff strictly above `21 / 8`, exact
minimax values in the five listed cases (the exhaustive-search alternative),
or a decision tree refuting the conjecture.
-/

namespace Bio.group_testing_hu_hwang_wang_cutoff

/-- A deterministic adaptive strategy. Each node tests its pool and follows the
positive or negative branch. Each leaf names the predicted defective set. -/
inductive Strategy (n : ℕ) where
  | leaf (prediction : Finset (Fin n))
  | test (pool : Finset (Fin n)) (positive negative : Strategy n)

/-- Run the strategy on the true defective set, returning the prediction and
 the number of tests along the path actually taken. -/
def Strategy.run {n : ℕ} (t : Strategy n) (D : Finset (Fin n)) : Finset (Fin n) × ℕ :=
  match t with
  | .leaf prediction => (prediction, 0)
  | .test pool positive negative =>
    let result := if pool ∩ D = ∅ then negative.run D else positive.run D
    (result.1, result.2 + 1)

/-- A single strategy must be correct and use at most `k` tests for every
possible defective set of size exactly `d`. -/
def CanIdentifyWithin (d n k : ℕ) : Prop :=
  ∃ t : Strategy n, ∀ D : Finset (Fin n), D.card = d →
    (t.run D).1 = D ∧ (t.run D).2 ≤ k

/-- The least worst-case budget. For `d ≤ n` the budget set is nonempty, since
individual tests can always identify the defective set. -/
noncomputable def M (d n : ℕ) : ℕ :=
  sInf {k : ℕ | CanIdentifyWithin d n k}

/-- Exhibit a rational cutoff `c > 21 / 8` valid uniformly for all `d ≥ 1`,
certify the five small-case minimax values, or exhibit a counterexample tree
using at most `n - 2` tests in the conjectured range. -/
theorem statement :
    (∃ c : ℚ, (21 : ℚ) / 8 < c ∧
      ∀ d n : ℕ, 0 < d → d < n → (n : ℚ) ≤ c * (d : ℚ) → M d n = n - 1) ∨
    (M 2 6 = 5 ∧ M 3 8 = 7 ∧ M 3 9 = 8 ∧ M 4 11 = 10 ∧ M 4 12 = 11) ∨
    (∃ d n : ℕ, 0 < d ∧ d < n ∧ n ≤ 3 * d ∧ CanIdentifyWithin d n (n - 2)) := by
  sorry

end Bio.group_testing_hu_hwang_wang_cutoff

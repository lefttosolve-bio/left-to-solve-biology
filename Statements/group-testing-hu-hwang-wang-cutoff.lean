import Mathlib.Data.Fintype.Basic
import Mathlib.Data.Finset.Card

/- Hu–Hwang–Wang cutoff conjecture, refutation alternative.
https://lefttosolve.com/biology/p/group-testing-hu-hwang-wang-cutoff
A test is an arbitrary subset, with the negative branch taken exactly for
disjointness. The unknown set has the specified cardinality. The strategy
must recover every such set using at most n - 2 tests on every path.
Written by @NickPlaysCrypto with Codex assistance. -/

namespace GroupCutoff

/-- A leaf identifies a subset. A test branches on whether its pool hits the positives. -/
inductive Strategy (n : ℕ)
  | leaf (guess : Finset (Fin n))
  | test (pool : Finset (Fin n)) (negative positive : Strategy n)

namespace Strategy

def result {n : ℕ} (s : Strategy n) (positives : Finset (Fin n)) : Finset (Fin n) :=
  match s with
  | .leaf guess => guess
  | .test pool no yes =>
    if Disjoint positives pool then no.result positives else yes.result positives

def height {n : ℕ} : Strategy n → ℕ
  | .leaf _ => 0
  | .test _ no yes => max no.height yes.height + 1

end Strategy
end GroupCutoff

theorem Bio.group_testing_hu_hwang_wang_cutoff.statement :
    ∃ d n : ℕ, 0 < d ∧ d < n ∧ n ≤ 3 * d ∧
      ∃ s : GroupCutoff.Strategy n, s.height + 2 ≤ n ∧
        ∀ A : Finset (Fin n), A.card = d → s.result A = A := by
  sorry

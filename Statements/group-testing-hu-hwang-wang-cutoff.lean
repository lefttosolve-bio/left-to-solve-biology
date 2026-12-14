import Mathlib.Data.Finset.Card
import Mathlib.Order.Lattice.Nat

/-!
Formal statement of the biology problem group-testing-hu-hwang-wang-cutoff
(accepted warm-up + universal baseline scope per `problems/group-testing-hu-hwang-wang-cutoff.json`):
Hu-Hwang-Wang cutoff conjecture in adaptive group testing.
https://lefttosolve.com/biology/p/group-testing-hu-hwang-wang-cutoff

A population of `n` items (`Fin n`) contains an unknown defective set `D : Finset (Fin n)`
of exact cardinality `d`. An adaptive group-testing algorithm is a binary decision tree
`Strategy n` whose internal nodes query a pool `Q : Finset (Fin n)`, branching to `pos`
when `(Q ∩ D).Nonempty` and to `neg` otherwise, and whose leaves output a predicted
defective set `ans : Finset (Fin n)`. The minimax test number `M d n` is the minimum
worst-case depth of a valid strategy identifying every `d`-element subset of `Fin n`.

Individual testing yields `M d n ≤ n - 1` for all `0 < d < n`. The Hu-Hwang-Wang
conjecture states `M d n = n - 1` whenever `n ≤ 3 d`.

This statement formalises:
1. The general individual-testing upper bound `M d n ≤ n - 1` for all `0 < d < n`;
2. The universal all-`d` adversary lower bound `M d n ≥ min (n - 1) (2 * d)`, hence
   `M d n = n - 1` for all `0 < d < n` with `n ≤ 2 * d + 1`;
3. Exact minimax optimality `M d n = n - 1` for three of the explicitly listed warm-up
   cases in the open range `21 / 8 < n / d ≤ 3`: `(d, n) = (2, 6), (3, 8), (3, 9)`
   (including two tight boundary cases `n = 3 d`).
-/

namespace Bio.group_testing_hu_hwang_wang_cutoff

/-- Adaptive group testing decision tree on `n` items (`Fin n`). -/
inductive Strategy (n : ℕ) : Type
  | guess (ans : Finset (Fin n)) : Strategy n
  | test (Q : Finset (Fin n)) (pos neg : Strategy n) : Strategy n

/-- Outcome of running strategy `s` when the true defective set is `D`. -/
def Strategy.eval {n : ℕ} : Strategy n → Finset (Fin n) → Finset (Fin n)
  | .guess ans, _ => ans
  | .test Q pos neg, D => if (Q ∩ D).Nonempty then pos.eval D else neg.eval D

/-- Worst-case number of tests (tree depth) of strategy `s`. -/
def Strategy.depth {n : ℕ} : Strategy n → ℕ
  | .guess _ => 0
  | .test _ pos neg => 1 + max pos.depth neg.depth

/-- Strategy `s` is valid for `(d, n)` if it identifies every `d`-element subset of `Fin n`. -/
def Strategy.Valid (d n : ℕ) (s : Strategy n) : Prop :=
  ∀ D : Finset (Fin n), D.card = d → s.eval D = D

/-- Minimax number of adaptive tests `M(d, n)` needed to identify `d` defectives among `n` items. -/
noncomputable def M (d n : ℕ) : ℕ :=
  sInf { k : ℕ | ∃ s : Strategy n, s.Valid d n ∧ s.depth ≤ k }

/-- Individual testing upper bound, universal `n ≤ 2d + 1` adversary bound, and exact
minimax optimality `M(d, n) = n - 1` for the listed warm-up cases `(2, 6)`, `(3, 8)`, `(3, 9)`. -/
theorem statement :
    (∀ d n : ℕ, 0 < d → d < n → M d n ≤ n - 1) ∧
    (∀ d n : ℕ, 0 < d → d < n → n ≤ 2 * d + 1 → M d n = n - 1) ∧
    M 2 6 = 5 ∧ M 3 8 = 7 ∧ M 3 9 = 8 := by
  sorry

end Bio.group_testing_hu_hwang_wang_cutoff

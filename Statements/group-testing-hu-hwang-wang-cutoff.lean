import Mathlib

/-!
Formal statement of the biology problem group-testing-hu-hwang-wang-cutoff:
Hu-Hwang-Wang cutoff conjecture in adaptive group testing: is individual
testing optimal whenever n ≤ 3d?
https://lefttosolve.com/biology/p/group-testing-hu-hwang-wang-cutoff

Encoding used below, for reviewer scrutiny. The items are the elements
of Fin n. A hidden defective set is a Finset (Fin n) of cardinality d.
A test is a Finset (Fin n); its outcome is positive when the test and
the defective set have a common element, and negative otherwise. The
follow function walks a decision tree under these outcomes: at a node
it goes to the positive subtree when the intersection of the test and
the defective set is nonempty, written here as test ∩ defective ≠ ∅,
and to the negative subtree when the intersection is empty. A leaf
carries the claimed defective set. ValidFor d tree says that walking
the tree under every defective set of cardinality d ends at the leaf
claiming that very set, so the tree identifies the defectives exactly.
The depth of a tree is the worst case number of tests on a root to
leaf path: 0 at a leaf and 1 + max (depth neg) (depth pos) at a node.

ExactMinimax d n says that the minimax worst case number of tests
equals n - 1, without introducing a separate minimax function. The
first conjunct says every valid tree has depth at least n - 1, so no
adaptive strategy uses fewer than n - 1 tests in the worst case. The
second conjunct says some valid tree has depth at most n - 1, so
n - 1 tests always suffice. In the theorem below the subtraction
n - 1 is truncated natural subtraction; the guards 1 ≤ d and d < n
give n ≥ 2, so it is the ordinary predecessor there.

Main-target shape (verify_note): there is an explicit rational
constant c with 21/8 < c ≤ 3 such that, for every d ≥ 1 and every
n with d < n and (n : ℚ) ≤ c * (d : ℚ), ExactMinimax d n holds.
The casts to ℚ make n ≤ c * d an exact rational inequality with
no division and no rounding. The guard d < n is essential and is
not in the literal main-target wording: at n = d ≥ 2 the unique
defective set is univ, identified by a depth-0 leaf, and for
d > n there is no defective set of cardinality d at all, so the
equality is false in those excluded cases. The bound c ≤ 3 is
also imposed: for n > 3d individual testing is known not to be
optimal, so a witness c > 3 would range over false instances.

Relation to the five certified pairs (2,6), (3,8), (3,9), (4,11),
(4,12): this statement does NOT by itself imply them. A pair
(d, n) follows only when its ratio n/d is at most the chosen
witness c. The pairs (3,8) and (4,11) would follow from any
witness c ≥ 11/4, but (2,6), (3,9) and (4,12) have ratio exactly
3, so they follow only from a witness c ≥ 3, which with c ≤ 3
means c = 3. No witness c ≥ 3 is assumed or justified here; an
existential witness merely known to exceed 21/8 could be, for
example, below 11/4, and then none of the five pairs follows.

Relation to the full conjecture: the conjecture is ExactMinimax
for all 0 < d < n with n ≤ 3d. That is exactly the c = 3 case of
the shape below. For a witness c < 3 this statement is strictly
weaker than the conjecture, since it says nothing about ratios
in (c, 3]. For c = 3 it is the conjecture itself. No test is
excluded: empty tests, repeated tests and tests of already
resolved items are allowed as nodes, and leaves may claim any
Finset; such choices only waste tests, and the lower bound
conjunct must rule out every valid tree, wasteful ones included.
Leaves never reached under a defective set of cardinality d are
unconstrained, as they should be. The theorem body is left open;
it is the obligation a later proof file must discharge. Note
that no cited result supplies a uniform witness c > 21/8 valid
for all d ≥ 1 (21/8 itself is the Du-Hwang bound, and the
stronger cited bounds require large d), so this is a faithful
statement of the main target, not a claim that it is presently
provable.

Attribution and status. The conjecture is Hu-Hwang-Wang's;
Scheidweiler-Triesch (2020, arXiv:2012.02630) states it as open
(Conjecture 1.1), and the problem text records the known partial
ranges (`n / d ≤ 21/8` by Du-Hwang; `43/16` for large `d`; and a
range near `log_{3/2} 3` for large `d`) as background, not as
results claimed here. The computable encoding below follows this
repository's PR #77 candidate; the community PR #55 encoding used
a noncomputable `M` defined by `sInf`, which is not used here.
This is a statement encoding only.
-/

namespace Bio.group_testing_hu_hwang_wang_cutoff

/-- Adaptive decision tree for items indexed by Fin n: a leaf claims a
defective set, a node tests a set and continues in the negative or
positive subtree according to the outcome. -/
inductive DecisionTree (n : ℕ) where
  | leaf (claimed : Finset (Fin n)) : DecisionTree n
  | node (test : Finset (Fin n)) (neg : DecisionTree n)
      (pos : DecisionTree n) : DecisionTree n

/-- Worst case number of tests on a root to leaf path. -/
def depth {n : ℕ} : DecisionTree n → ℕ
  | .leaf _ => 0
  | .node _ neg pos => 1 + max (depth neg) (depth pos)

/-- The leaf claim reached when the hidden defective set is the
second argument: a test is positive exactly when it meets the
defective set. -/
def follow {n : ℕ} : DecisionTree n → Finset (Fin n) → Finset (Fin n)
  | .leaf claimed, _ => claimed
  | .node test neg pos, defective =>
      if (test ∩ defective) = ∅ then follow neg defective
      else follow pos defective

/-- The tree identifies exactly d defectives: every defective set of
cardinality d reaches the leaf claiming itself. -/
def ValidFor (d : ℕ) {n : ℕ} (tree : DecisionTree n) : Prop :=
  ∀ defective : Finset (Fin n), defective.card = d →
    follow tree defective = defective

/-- The exact minimax worst case number of tests for n items with
exactly d defectives equals n - 1: every valid tree needs depth at
least n - 1, and some valid tree has depth at most n - 1. -/
def ExactMinimax (d n : ℕ) : Prop :=
  (∀ tree : DecisionTree n, ValidFor d tree → n - 1 ≤ depth tree) ∧
    (∃ tree : DecisionTree n, ValidFor d tree ∧ depth tree ≤ n - 1)

end Bio.group_testing_hu_hwang_wang_cutoff

theorem Bio.group_testing_hu_hwang_wang_cutoff.statement :
    ∃ c : ℚ, 21 / 8 < c ∧ c ≤ 3 ∧
      ∀ d n : ℕ, 1 ≤ d → d < n → (n : ℚ) ≤ c * (d : ℚ) →
        Bio.group_testing_hu_hwang_wang_cutoff.ExactMinimax d n := by
  sorry

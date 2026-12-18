import Mathlib

/-!
Formal statement of the biology problem random-edge-auso-semismooth-fitness-landscape:
Expected length of Random-Edge on semismooth fitness landscapes / acyclic unique sink orientations.
https://lefttosolve.com/biology/p/random-edge-auso-semismooth-fitness-landscape

The vertices of the n-cube are bit vectors, and each edge joins vertices differing in one
coordinate. An AUSO orients the edges acyclically and has a unique sink on every face, including
the whole cube. Random-Edge chooses a uniformly random outgoing edge and stops at a sink.
E(n) is the maximum expected number of steps, over all AUSOs and all starting vertices.

The known bounds are 2^{Ω(√(n log n))} and O(1.8^n). The verification note gives two ways
to improve them: a family with expected length at least 2^{c n^α} for c > 0 and α > 1/2,
or an upper bound with exponential base strictly less than 1.8. The question E(n) = 2^{o(n)}
asks whether the upper bound holds with every base strictly greater than one.
-/

open Filter
open scoped BigOperators

namespace Bio.random_edge_auso_semismooth_fitness_landscape

/-- A vertex of the n-dimensional Boolean cube. -/
abbrev Vertex (n : ℕ) := Fin n → Bool

/-- Cube adjacency: the two vertices differ in exactly one coordinate. -/
def Adjacent {n : ℕ} (u v : Vertex n) : Prop :=
  ∃ i : Fin n, u i ≠ v i ∧ ∀ j : Fin n, j ≠ i → u j = v j

/-- A candidate directed edge relation, with `true` indicating an edge. -/
abbrev Orientation (n : ℕ) := Vertex n → Vertex n → Bool

/-- The face with free coordinates `free`, and all other coordinates fixed by `base`. -/
def OnFace {n : ℕ} (free : Finset (Fin n)) (base v : Vertex n) : Prop :=
  ∀ i : Fin n, i ∉ free → v i = base i

/-- There is exactly one direction per cube edge, no other edges, no directed cycle, and
exactly one sink in each face with respect to the edges within that face. -/
def IsAUSO {n : ℕ} (O : Orientation n) : Prop :=
  (∀ u v, O u v = true → Adjacent u v) ∧
  (∀ u v, Adjacent u v → (O u v = true ↔ O v u = false)) ∧
  (∀ v, ¬ Relation.TransGen (fun u w => O u w = true) v v) ∧
  (∀ (free : Finset (Fin n)) (base : Vertex n),
    ∃! v : Vertex n, OnFace free base v ∧
      ∀ w : Vertex n, OnFace free base w → O v w = false)

/-- All outgoing neighbours of `v`. -/
def outNeighbors {n : ℕ} (O : Orientation n) (v : Vertex n) : Finset (Vertex n) :=
  Finset.univ.filter (fun w => O v w = true)

/-- Expected number of steps when stopped at a sink or after the allotted number of steps,
whichever comes first. Each outgoing neighbour has probability `1 / N.card`. -/
noncomputable def expectedWithin {n : ℕ} (O : Orientation n) : ℕ → Vertex n → ℝ
  | 0, _ => 0
  | k + 1, v =>
    let N := outNeighbors O v
    if N.card = 0 then 0
    else 1 + (∑ w ∈ N, expectedWithin O k w) / (N.card : ℝ)

/-- On an AUSO no directed walk repeats a vertex, so `2^n - 1` steps suffice to reach the
unique sink of the whole cube. The cutoff thus gives the exact hitting-time expectation. -/
noncomputable def expectedSteps {n : ℕ} (O : Orientation n) (v : Vertex n) : ℝ :=
  expectedWithin O (2 ^ n - 1) v

/-- The maximum over all AUSOs and starting vertices. The set of candidate expectations is
finite and nonempty: for example, direct each edge from bit `false` to bit `true` in its
changing coordinate. Thus the supremum is a maximum. -/
noncomputable def E (n : ℕ) : ℝ :=
  sSup {t : ℝ | ∃ O : Orientation n, IsAUSO O ∧
    ∃ v : Vertex n, t = expectedSteps O v}

/-- The subexponential-growth question `E(n) = 2^{o(n)}`. -/
def Subexponential : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ᶠ (n : ℕ) in atTop, E n ≤ (2 : ℝ) ^ (ε * (n : ℝ))

/-- Either give a family beating the known lower bound with a power α > 1/2 in the
exponent, or give an eventual upper bound with base b < 1.8. Since b can be increased
slightly while staying below 1.8, the latter is equivalent to allowing a constant factor. -/
theorem statement :
    (∃ (O : (n : ℕ) → Orientation n) (v : (n : ℕ) → Vertex n) (c α : ℝ),
      (∀ n, IsAUSO (O n)) ∧ 0 < c ∧ (1 / 2 : ℝ) < α ∧
      (∀ᶠ (n : ℕ) in atTop,
        (2 : ℝ) ^ (c * (n : ℝ) ^ α) ≤ expectedSteps (O n) (v n))) ∨
    (∃ b : ℝ, 1 < b ∧ b < (9 / 5 : ℝ) ∧ (∀ᶠ (n : ℕ) in atTop, E n ≤ b ^ n)) := by
  sorry

end Bio.random_edge_auso_semismooth_fitness_landscape

import Mathlib

/-!
Formal statement of the biology problem `random-edge-auso-semismooth-fitness-landscape`.

An acyclic unique sink orientation (AUSO) of the `n`-cube is a semismooth fitness
landscape on `n` biallelic loci (no reciprocal sign epistasis on any face).
Random-Edge moves from the current vertex to a uniformly random out-neighbour.
`E(n)` is the maximum, over AUSOs `O` and starting vertices, of the expected number
of steps to the sink.

The statement records the open question of the source: whether `E(n) = 2^{o(n)}`.
-/

open Filter Topology
open scoped BigOperators

namespace Bio

variable {n : ℕ}

/-- The vertices of the `n`-cube. -/
abbrev Cube (n : ℕ) := Fin n → Bool

/-- Two cube vertices are adjacent when they differ in exactly one coordinate. -/
def CubeAdj (u v : Cube n) : Prop :=
  ∃ i : Fin n, u i ≠ v i ∧ ∀ j : Fin n, j ≠ i → u j = v j

/-- An orientation of the cube edges. -/
structure Orientation (n : ℕ) where
  dir : Cube n → Cube n → Bool
  antisymm : ∀ u v, CubeAdj u v → dir u v ≠ dir v u

/-- The face with free coordinates `S` and fixed coordinates given by `a`
(on the complement of `S`). -/
def face (S : Finset (Fin n)) (a : Cube n) : Set (Cube n) :=
  {v | ∀ i, i ∉ S → v i = a i}

/-- `v` is the sink of the face `S` with fixed coordinates `a`. -/
def IsSinkIn (O : Orientation n) (S : Finset (Fin n)) (a v : Cube n) : Prop :=
  v ∈ face S a ∧ ∀ u, u ∈ face S a → CubeAdj u v → O.dir u v = true

/-- An acyclic unique sink orientation: every face has a unique sink. -/
def IsAUSO (O : Orientation n) : Prop :=
  ∀ (S : Finset (Fin n)) (a : Cube n), ∃! v, IsSinkIn O S a v

/-- The out-neighbours of a vertex in the orientation. -/
noncomputable def outNeighbors (O : Orientation n) (v : Cube n) : Finset (Cube n) := by
  classical
  exact Finset.univ.filter fun u => CubeAdj v u ∧ O.dir v u = true

/-- The sink of the whole cube. -/
def IsSink (O : Orientation n) (v : Cube n) : Prop :=
  ∀ u, CubeAdj v u → O.dir u v = true

/-- A function on vertices is the expected number of Random-Edge steps to the sink. -/
def IsExpectedSteps (O : Orientation n) (e : Cube n → ℝ) : Prop :=
  (∀ v, IsSink O v → e v = 0) ∧
    ∀ v, ¬ IsSink O v →
      e v = 1 + (1 / ((outNeighbors O v).card : ℝ)) * ∑ u ∈ outNeighbors O v, e u

/-- The Random-Edge value `E(n)`, the maximum expected number of steps over all
AUSOs and starting vertices. -/
noncomputable def randomEdgeValue (n : ℕ) : ℝ :=
  sSup {r : ℝ | ∃ (O : Orientation n) (e : Cube n → ℝ) (v : Cube n),
    IsAUSO O ∧ IsExpectedSteps O e ∧ r = e v}

/-- The source's open question: is the Random-Edge value subexponential in `n`? -/
theorem random_edge_auso_semismooth_fitness_landscape.statement :
    ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ n : ℕ, N ≤ n → randomEdgeValue n ≤ Real.rpow 2 (ε * n) := by
  sorry

end Bio

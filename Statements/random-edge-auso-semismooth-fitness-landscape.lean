import Mathlib

/-!
# Random-Edge on AUSOs of the cube: an improved upper bound on expected hitting time

An acyclic unique-sink orientation (AUSO) of the `n`-cube `{0,1}^n` is an orientation
of the cube graph such that every face (subcube) has a unique sink, and the oriented
graph is acyclic. Here an orientation is given by `O v i = true` iff the edge between
`v` and `v` with coordinate `i` flipped is oriented out of `v`; antisymmetry says each
undirected edge is oriented exactly one way. Acyclicity is witnessed by a rank
function strictly increasing along out-edges. Random-Edge moves from the current
vertex to a uniformly chosen out-neighbour; `E n` is the maximum, over all AUSOs of
the `n`-cube and all starting vertices, of the expected number of steps to reach the
sink.

Known bounds are `2 ^ (Ω (sqrt (n log n))) ≤ E n ≤ O (1.8 ^ n)`. The statement
asserts the upper-bound improvement of the problem's verify note: some constant
`c < 1.8` with `E n ≤ c ^ n` for all `n`.

The expected hitting time is defined by the usual recursion
`E v = 0` at sinks and `E v = 1 +` (average of `E` over out-neighbours) elsewhere,
computed by fuel recursion with fuel `sup ρ` for a rank function `ρ` (sufficient
whenever `ρ` strictly increases along out-edges, since every directed path then has
length at most `sup ρ`); `ExpVal` is the supremum over all such rank functions.
-/

namespace Bio
namespace random_edge_auso_semismooth_fitness_landscape

/-- Flip coordinate `i` of a cube vertex. -/
def flipv {n : ℕ} (v : Fin n → Bool) (i : Fin n) : Fin n → Bool :=
  Function.update v i (!(v i))

/-- Fuel recursion for the expected hitting time. -/
noncomputable def expAux {n : ℕ} (O : (Fin n → Bool) → Fin n → Bool)
    (ρ : (Fin n → Bool) → ℕ) : ℕ → (Fin n → Bool) → ℝ
  | 0, _ => 0
  | fuel + 1, v =>
      if (Finset.univ.filter (fun i => O v i = true)).Nonempty then
        1 + (∑ i ∈ Finset.univ.filter (fun i => O v i = true),
          expAux O ρ fuel (flipv v i)) /
          ((Finset.univ.filter (fun i => O v i = true)).card : ℝ)
      else 0

/-- Expected Random-Edge steps from `v` to the sink, computed with fuel `sup ρ`. -/
noncomputable def expSteps {n : ℕ} (O : (Fin n → Bool) → Fin n → Bool)
    (ρ : (Fin n → Bool) → ℕ) (v : Fin n → Bool) : ℝ :=
  expAux O ρ (Finset.univ.sup ρ) v

/-- Antisymmetry: every undirected cube edge is oriented exactly one way. -/
def Antisymm {n : ℕ} (O : (Fin n → Bool) → Fin n → Bool) : Prop :=
  ∀ v i, O (flipv v i) i = !(O v i)

/-- Every face has a unique sink: for every set `S` of free coordinates and every
choice `b` of the remaining coordinates, there is a unique vertex of the face with
no out-edge inside the face. -/
def FaceSink {n : ℕ} (O : (Fin n → Bool) → Fin n → Bool) : Prop :=
  ∀ (S : Finset (Fin n)) (b : Fin n → Bool), ∃! v,
    (∀ i, i ∉ S → v i = b i) ∧ (∀ i ∈ S, O v i = false)

/-- Acyclicity, witnessed by a rank function strictly increasing along out-edges. -/
def AcyclicRank {n : ℕ} (O : (Fin n → Bool) → Fin n → Bool) : Prop :=
  ∃ ρ : (Fin n → Bool) → ℕ, ∀ v i, O v i = true → ρ v < ρ (flipv v i)

/-- An acyclic unique-sink orientation of the `n`-cube. -/
def Auso {n : ℕ} (O : (Fin n → Bool) → Fin n → Bool) : Prop :=
  Antisymm O ∧ FaceSink O ∧ AcyclicRank O

/-- The expected Random-Edge hitting time from `v` under `O`: the supremum, over all
rank functions witnessing acyclicity, of the fuel-recursion values (all equal when
the rank function respects `O`, as the fuel `sup ρ` then exceeds every directed
path length). -/
noncomputable def ExpVal {n : ℕ} (O : (Fin n → Bool) → Fin n → Bool)
    (v : Fin n → Bool) : ℝ :=
  sSup {y | ∃ ρ : (Fin n → Bool) → ℕ,
    (∀ v i, O v i = true → ρ v < ρ (flipv v i)) ∧ y = expSteps O ρ v}

/-- `E n`: the maximum expected Random-Edge hitting time over all AUSOs of the
`n`-cube and all starting vertices. -/
noncomputable def En (n : ℕ) : ℝ :=
  sSup {y | ∃ (O : (Fin n → Bool) → Fin n → Bool) (v : Fin n → Bool),
    Auso O ∧ y = ExpVal O v}

theorem statement :
    ∃ c : ℝ, 0 ≤ c ∧ c < 9 / 5 ∧ ∀ n : ℕ, En n ≤ c ^ n := by
  sorry

end random_edge_auso_semismooth_fitness_landscape
end Bio

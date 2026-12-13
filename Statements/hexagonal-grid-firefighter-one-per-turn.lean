import Mathlib

/-!
# Firefighter on the hexagonal grid with one vaccination per turn: formal statement

The hexagonal grid is the 3-regular honeycomb graph: two triangular sublattices
`A(i, j)` and `B(i, j)` (`i, j ∈ ℤ`), where `A(i, j)` is adjacent to `B(i, j)`,
`B(i - 1, j)` and `B(i, j - 1)` (and symmetrically for `B`). Vertices are encoded
as `(i, j, ε)` with `ε = 0` for the `A` sublattice and `ε = 1` for `B`.

The firefighter game: initially one vertex is infected (by vertex-transitivity,
take the origin `(0, 0, 0)`) and none is protected. Each turn the defender protects
one not-yet-infected vertex; then the infection spreads to every unprotected
neighbour of an infected vertex. The defender is a strategy choosing the protected
vertex from the turn number and the current infected and protected sets, and the
grid is `1`-containable when some strategy reaches a state in which every infected
vertex has all neighbours protected or infected (the spread has stopped) after
finitely many turns.

Messinger's conjecture (Conjecture 5 of Gavenciak-Kratochvil-Praleat) asserts that
one protection per turn does not suffice even on the hexagonal grid. The statement
below is that conjecture: the hexagonal grid is not `1`-containable.
-/

namespace Bio
namespace hexagonal_grid_firefighter_one_per_turn

/-- Vertices of the hexagonal grid: `(i, j, ε)`, `ε = 0` for sublattice `A`,
`ε = 1` for sublattice `B`. -/
abbrev V := ℤ × ℤ × Fin 2

/-- The three neighbours of a vertex in the honeycomb graph. -/
def nbrs (x : V) : Finset V :=
  if x.2.2 = 0 then
    {(x.1, x.2.1, 1), (x.1 - 1, x.2.1, 1), (x.1, x.2.1 - 1, 1)}
  else
    {(x.1, x.2.1, 0), (x.1 + 1, x.2.1, 0), (x.1, x.2.1 + 1, 0)}

/-- One turn of the game: the defender protects the vertex chosen by the strategy
(no effect if the strategy illegally chooses an infected vertex), then the
infection spreads to all unprotected neighbours of infected vertices. -/
def step (strat : ℕ → Finset V → Finset V → V) (t : ℕ)
    (st : Finset V × Finset V) : Finset V × Finset V :=
  let v := strat t st.1 st.2
  let prot' := if v ∈ st.1 then st.2 else insert v st.2
  (st.1 ∪ ((st.1.biUnion nbrs) \ prot'), prot')

/-- The play of a strategy: at time `0` the origin `(0, 0, 0)` is infected and
nothing is protected; each step is one turn (protect, then spread). -/
def play (strat : ℕ → Finset V → Finset V → V) : ℕ → Finset V × Finset V
  | 0 => ({(0, 0, 0)}, ∅)
  | t + 1 => step strat t (play strat t)

/-- A state is contained when every neighbour of every infected vertex is
protected or already infected: the spread has stopped. -/
def Contained (st : Finset V × Finset V) : Prop :=
  ∀ u ∈ st.1, ∀ w ∈ nbrs u, w ∈ st.1 ∨ w ∈ st.2

theorem statement :
    ¬ ∃ strat : ℕ → Finset V → Finset V → V, ∃ t : ℕ, Contained (play strat t) := by
  sorry

end hexagonal_grid_firefighter_one_per_turn
end Bio

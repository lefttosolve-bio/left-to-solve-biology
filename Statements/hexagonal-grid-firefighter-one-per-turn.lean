import Mathlib

/-!
# One vaccination per turn against an outbreak on the hexagonal grid

Formal statement of the biology problem `hexagonal-grid-firefighter-one-per-turn`
(https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn).

## The game

The board is the infinite hexagonal (honeycomb) grid: the 1-skeleton of the hexagonal tiling, a
3-regular graph. The infection starts at one vertex `start`. Turns are numbered `0, 1, 2, ...`.
On turn `t` the defender vaccinates one vertex `p t` that is not infected at that moment (a vertex
may be vaccinated before it is ever reached; vaccination is permanent), and then the infection
spreads: every unprotected neighbour of an infected vertex becomes infected. The defender wins if
the infection stops spreading after finitely many turns, i.e. if from some turn on the infected
set no longer changes. The grid is `1`-containable if some such schedule wins.

This is the firefighter game of Finbow, King, MacGillivray and Rundle on the hexagonal grid with
one vaccination per turn, the question of Messinger (PhD thesis, Dalhousie 2004) and Conjecture 5
of Gavenciak, Kratochvil and Pralat: they proved containment when two extra vaccinations are
allowed at some turns, and Dean and coauthors reduced the problem to one extra vaccination on a
single turn. The conjecture is that the hexagonal grid is **not** `1`-containable, so the
statement below is the negative resolution; a positive answer would be a finite schedule
(`p` together with the turn after which the infected set is constant), which is easily checked by
simulation, and it would refute the statement.

## The model of the grid

A vertex is a point `(i, j)` of the integer lattice, and the edges are the brick-wall
representation of the hexagonal tiling, which is the honeycomb lattice:

* the horizontal edges `(i, j)`--`(i + 1, j)`, for every `(i, j)`;
* the vertical edges `(i, j)`--`(i, j + 1)`, for `i + j` even.

Every vertex has exactly three neighbours (one horizontal neighbour is added by `(i, j)` and one
by `(i - 1, j)` when `(i - 1, j)` is the left end of a horizontal edge, plus exactly one vertical
edge), and the faces are hexagons: this is the hexagonal tiling drawn as a brick wall, the
standard picture of the honeycomb lattice. The two kinds of edges are the two disjuncts below.

## Formalization conventions

* A schedule is any function `p : ℕ → Point`; the vertex `p t` is the one vaccinated on turn `t`.
  Nothing forces `p` to be injective: vaccinating an already vaccinated vertex is allowed by the
  definition and never helps the defender, so allowing it only makes the negative statement
  stronger (fewer winning schedules).
* `infected p t` is the set of infected vertices at the start of turn `t` (`t` spreads have
  happened): `infected p 0` is the initial vertex, and `infected p (t + 1)` is the union of
  `infected p t` and its neighbourhood, minus the vertices vaccinated on turns `0, ..., t`.
* The defender's constraint `p t ∉ infected p t` is part of a winning schedule: only an
  uninfected vertex can be vaccinated.
* Winning means that from some turn `T` on the infection is constant: `infected p (t + 1)` equals
  `infected p t` for every `t >= T`. In particular the infected set may become empty, and then it
  stays empty.
-/

namespace Bio.hexagonal_grid_firefighter_one_per_turn

/-- The vertices of the hexagonal grid: the points of the integer lattice. -/
abbrev Point : Type := ℤ × ℤ

/-- The adjacency relation of the hexagonal grid in its brick-wall representation: horizontal
edges `(i, j)`--`(i + 1, j)` for every `(i, j)`, and vertical edges `(i, j)`--`(i, j + 1)` for
`i + j` even. The relation is symmetric, and every vertex has three neighbours. -/
def Adj (u v : Point) : Prop :=
  (v.1 = u.1 + 1 ∧ v.2 = u.2) ∨ (v.1 = u.1 - 1 ∧ v.2 = u.2) ∨
    (Even (u.1 + u.2) ∧ v.1 = u.1 ∧ v.2 = u.2 + 1) ∨
      (Even (v.1 + v.2) ∧ u.1 = v.1 ∧ u.2 = v.2 + 1)

/-- The vertex where the infection starts. -/
def start : Point := (0, 0)

/-- The vertices vaccinated on the first `t` turns (turns `0` to `t - 1`), for a schedule `p`. -/
def vaccinated (p : ℕ → Point) (t : ℕ) : Set Point := {v : Point | ∃ s : ℕ, s < t ∧ p s = v}

/-- The infected set at the start of turn `t`: the infection starts at `start` and, on each turn,
the vertex vaccinated on that turn is protected before the infection spreads to every unprotected
neighbour of an infected vertex. -/
def infected (p : ℕ → Point) : ℕ → Set Point
  | 0 => {start}
  | (t + 1) =>
    (infected p t ∪ {w : Point | ∃ v : Point, v ∈ infected p t ∧ Adj v w}) \ vaccinated p (t + 1)

/-- A schedule `p` wins if it only vaccinates uninfected vertices and the infected set is constant
from some turn on (the infection has stopped spreading). -/
def Wins (p : ℕ → Point) : Prop :=
  (∀ t : ℕ, p t ∉ infected p t) ∧
    ∃ T : ℕ, ∀ t : ℕ, T ≤ t → infected p (t + 1) = infected p t

/-- The hexagonal grid is `1`-containable: some schedule wins. -/
def OneContainable : Prop := ∃ p : ℕ → Point, Wins p

/-- **The statement.** The hexagonal grid is not `1`-containable: no schedule of one vaccination
per turn stops the outbreak. This is the negative resolution of the problem (Conjecture 5 of
Gavenciak, Kratochvil and Pralat, after Messinger); a schedule that does contain the infection
would refute it, and such a schedule is a finite object, checkable by simulation. -/
theorem statement : ¬ OneContainable := by
  sorry

end Bio.hexagonal_grid_firefighter_one_per_turn

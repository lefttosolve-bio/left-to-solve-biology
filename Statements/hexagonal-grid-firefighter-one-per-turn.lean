import Mathlib

/-!
Formal statement of the biology problem hexagonal-grid-firefighter-one-per-turn:
Can one vaccination per turn contain a single outbreak on the infinite hexagonal grid?
https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn

The Lean target is the negative answer (Messinger's conjecture): no finite sequence of
legal vaccinations contains the outbreak. A positive answer instead gives an explicit
list of vertices that passes `checkCertificate`, refuting the conjecture. A classical
case split on containability would not supply either answer.
-/

namespace Bio.hexagonal_grid_firefighter_one_per_turn

abbrev Vertex := ℤ × ℤ

/-- Brick-wall coordinates for the hexagonal tiling graph. Each vertex has two
horizontal neighbours and one vertical neighbour. If the coordinate sum is even,
the vertical neighbour is one row up; if odd, it is one row down. -/
def neighbors (v : Vertex) : Finset Vertex :=
  {(v.1 - 1, v.2), (v.1 + 1, v.2),
    (v.1, if (v.1 + v.2) % 2 = 0 then v.2 + 1 else v.2 - 1)}

/-- The cumulative infected and vaccinated sets after a finite number of turns. -/
structure State where
  infected : Finset Vertex
  vaccinated : Finset Vertex

/-- Initially only the starting vertex is infected and no vertex is vaccinated. -/
def initial (start : Vertex) : State :=
  ⟨{start}, ∅⟩

/-- Reject vaccination of an infected vertex. Otherwise vaccinate the selected vertex
first, then spread simultaneously from the previously infected set to all its
unvaccinated neighbours. Selecting an already vaccinated vertex just wastes the turn's
vaccination. Both infection and vaccination are permanent. -/
def turn (s : State) (v : Vertex) : Option State :=
  if v ∈ s.infected then none
  else
    let vaccinated := insert v s.vaccinated
    some ⟨s.infected ∪ (s.infected.biUnion neighbors \ vaccinated), vaccinated⟩

/-- Simulate one such turn per list entry, aborting on an illegal move. -/
def play (start : Vertex) (moves : List Vertex) : Option State :=
  moves.foldlM turn (initial start)

/-- Check that the play is legal and every neighbour outside the final infected set
is vaccinated whenever it is adjacent to an infected vertex. -/
def checkCertificate (start : Vertex) (moves : List Vertex) : Bool :=
  match play start moves with
  | none => false
  | some s => decide (s.infected.biUnion neighbors ⊆ s.infected ∪ s.vaccinated)

/-- One-containability: there is a finite successful play from the origin. This suffices
for an arbitrary single starting vertex: translations by vectors of even coordinate sum
and the symmetry `(x, y) ↦ (x, 1 - y)` act transitively. A finite list captures the
moves of any successful strategy because spread is deterministic. -/
def OneContainable : Prop :=
  ∃ moves : List Vertex, checkCertificate (0, 0) moves = true

/-- The conjectured negative answer: one vaccination per turn does not suffice. -/
theorem statement : ¬ OneContainable := by
  sorry

end Bio.hexagonal_grid_firefighter_one_per_turn

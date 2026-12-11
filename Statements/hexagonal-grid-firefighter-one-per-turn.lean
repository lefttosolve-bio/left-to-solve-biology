import Mathlib

/-!
Formal statement of the biology problem `hexagonal-grid-firefighter-one-per-turn`.

Firefighter (vaccination) game on the infinite hexagonal grid. The grid is the
bipartite honeycomb graph on `Z x Z`: vertices `(i,j)` with `i+j` even are
connected to `(i+1,j)`, `(i,j+1)`, `(i-1,j+1)`. The infection starts at
`(0,0)`; each turn the defender protects one uninfected vertex, then the
infection spreads to every unprotected neighbour of an infected vertex.

The statement is Messinger's conjecture (Gavenciak-Kratochvil-Pralat,
Conjecture 5): one vaccination per turn does not contain the infection.
-/

namespace Bio

/-- The three neighbours of a vertex of the even class. -/
def neighborSet (u : ℤ × ℤ) : Set (ℤ × ℤ) :=
  {v | v = (u.1 + 1, u.2) ∨ v = (u.1, u.2 + 1) ∨ v = (u.1 - 1, u.2 + 1)}

/-- The adjacency relation of the hexagonal grid (honeycomb): an edge joins an
even-class vertex to one of its three neighbours. -/
def HoneycombAdj (u v : ℤ × ℤ) : Prop :=
  (Even (u.1 + u.2) ∧ v ∈ neighborSet u) ∨ (Even (v.1 + v.2) ∧ u ∈ neighborSet v)

lemma honeycombAdj_symm : Std.Symm HoneycombAdj where
  symm := fun u v h => by
    rcases h with h | h
    · exact Or.inr h
    · exact Or.inl h

lemma honeycombAdj_loopless : Std.Irrefl HoneycombAdj where
  irrefl := fun u h => by
    rcases u with ⟨x, y⟩
    rcases h with ⟨-, h | h | h⟩ | ⟨-, h | h | h⟩ <;> simp at h

/-- The hexagonal grid as a simple graph. -/
def HoneycombGraph : SimpleGraph (ℤ × ℤ) where
  Adj := HoneycombAdj
  symm := honeycombAdj_symm
  loopless := honeycombAdj_loopless

/-- The set of vertices protected in the first `n` turns. -/
noncomputable def protectedSet (σ : ℕ → ℤ × ℤ) (n : ℕ) : Set (ℤ × ℤ) :=
  {v | ∃ k < n, σ k = v}

/-- The infected set after `n` turns, starting from the single vertex `(0,0)`. -/
noncomputable def infected (σ : ℕ → ℤ × ℤ) : ℕ → Set (ℤ × ℤ) :=
  fun n =>
    Nat.rec (motive := fun _ => Set (ℤ × ℤ))
      ({((0 : ℤ), (0 : ℤ))} : Set (ℤ × ℤ))
      (fun k Ih => Ih ∪ {v | ∃ u, u ∈ Ih ∧ HoneycombAdj u v ∧ v ∉ protectedSet σ (k + 1)}) n

/-- A strategy may protect only uninfected vertices. -/
def IsLegal (σ : ℕ → ℤ × ℤ) : Prop :=
  ∀ n, σ n ∉ infected σ n

/-- After finitely many turns, every unprotected neighbour of an infected vertex
is already infected: the spread has stopped. -/
def Contains (σ : ℕ → ℤ × ℤ) : Prop :=
  ∃ N : ℕ, ∀ v : ℤ × ℤ, (∃ u, u ∈ infected σ N ∧ HoneycombAdj u v) →
    v ∈ infected σ N ∨ v ∈ protectedSet σ N

/-- The hexagonal grid is 1-containable. -/
def OneContainable : Prop :=
  ∃ σ : ℕ → ℤ × ℤ, IsLegal σ ∧ Contains σ

/-- Messinger's conjecture: one vaccination per turn does not contain the
infection on the hexagonal grid. -/
theorem hexagonal_grid_firefighter_one_per_turn.statement :
    ¬ OneContainable := by
  sorry

end Bio

import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Powerset
import Mathlib.Data.Fintype.Sum
import Mathlib.Data.Fintype.Prod
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-!
# Are all ℓ-graphs suppressors of selection for the Birth–death Moran process?

`ℓ_{2n+2}` (`n ≥ 2`): the complete graph `K_{2n}` split into two halves `A`, `B` of `n` vertices each,
a hub `a` adjacent to every vertex of `A` and to `b`, and a hub `b` adjacent to every vertex of `B`
and to `a`. It has `N = 2n + 2` vertices.

Vertices: `Sum.inl (k, false)` is the `k`-th vertex of `A`, `Sum.inl (k, true)` the `k`-th vertex of `B`,
`Sum.inr false` is the hub `a`, `Sum.inr true` is the hub `b`.

Birth–death updating with mutant fitness `r`: a state is the set `S` of mutant vertices. In one step
a vertex `u` is chosen to reproduce with probability proportional to its fitness (`r` for a mutant,
`1` for a resident), and its offspring replaces a neighbour `v` of `u` chosen uniformly at random.

The fixation probability `x S` from state `S` is the absorption probability at the all-mutant state.
It is characterised as the solution of the first-step equations: `x ∅ = 0`, `x univ = 1`, and
`x S = Σ_T P(S, T) · x T` for every other `S`. The statement asserts that this solution exists and is
unique, and that under uniform initialisation (one mutant at a uniformly random vertex) the fixation
probability is strictly below `Φ₀(r) = (1 - r⁻¹) / (1 - r⁻ᴺ)`, the value for the complete graph, for
every `r > 1`.
-/

namespace Bio.ell_graph_suppressors_moran_bd

open Finset

/-- Vertices of `ℓ_{2n+2}`. -/
abbrev V (n : ℕ) := (Fin n × Bool) ⊕ Bool

/-- Adjacency of `ℓ_{2n+2}`. -/
def Adj {n : ℕ} : V n → V n → Prop
  | .inl p, .inl q => p ≠ q
  | .inl p, .inr h => p.2 = h
  | .inr h, .inl q => q.2 = h
  | .inr h, .inr h' => h ≠ h'

instance {n : ℕ} : DecidableRel (@Adj n) := fun u v => by
  cases u <;> cases v <;> unfold Adj <;> infer_instance

/-- Degree of a vertex. -/
def deg {n : ℕ} (v : V n) : ℕ := (univ.filter (Adj v)).card

/-- Fitness of vertex `u` in state `S`. -/
noncomputable def fitness {n : ℕ} (r : ℝ) (S : Finset (V n)) (u : V n) : ℝ := if u ∈ S then r else 1

/-- The state after `u` reproduces and its offspring replaces `v`. -/
def replace {n : ℕ} (S : Finset (V n)) (u v : V n) : Finset (V n) := if u ∈ S then insert v S else S.erase v

/-- One-step transition probability `S → T` of the Birth–death process. -/
noncomputable def P {n : ℕ} (r : ℝ) (S T : Finset (V n)) : ℝ :=
  ∑ u, ∑ v, if Adj u v ∧ replace S u v = T then fitness r S u / (∑ w, fitness r S w) / deg u else 0

/-- `x` solves the first-step equations of the fixation probability. -/
def IsFixationProb {n : ℕ} (r : ℝ) (x : Finset (V n) → ℝ) : Prop :=
  x ∅ = 0 ∧ x univ = 1 ∧ ∀ S : Finset (V n), S ≠ ∅ → S ≠ univ → x S = ∑ T, P r S T * x T

/-- Fixation probability of a single mutant on the complete graph with `N` vertices (Moran). -/
noncomputable def phi0 (r : ℝ) (N : ℕ) : ℝ := (1 - r⁻¹) / (1 - r⁻¹ ^ N)

/-- Every `ℓ`-graph is a suppressor of selection for the Birth–death Moran process. -/
theorem statement : ∀ n : ℕ, 2 ≤ n → ∀ r : ℝ, 1 < r →
    ∃! x : Finset (V n) → ℝ, IsFixationProb r x ∧
      (∑ v, x {v}) / ((2 * n + 2 : ℕ) : ℝ) < phi0 r (2 * n + 2) := by
  sorry

end Bio.ell_graph_suppressors_moran_bd

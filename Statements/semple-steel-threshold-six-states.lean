import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Max

/-!
# The Semple–Steel threshold for binary phylogenetic trees

Proposed formal statement of Li and Long, Conjecture 7.1 (arXiv:2606.06905).
The six-state question is the specialization r = 6. We quantify over every
state bound r ≥ 4 and include a uniform construction for numbered cores.
-/

namespace SempleSteel
open Finset
open scoped Classical

/-- Vertices in V are internal. A fixed root and a parent map with decreasing
rank present a finite tree when V is finite. The root is only an orientation.
The map tip : X → V attaches one pendant edge for each distinct leaf label. -/
structure Core (V : Type) where
  root : V
  up : V → V
  depth : V → ℕ
  fixed : up root = root
  decreases : ∀ x, x ≠ root → depth (up x) < depth x

namespace Core

def Adj {V : Type} (T : Core V) (x y : V) : Prop :=
  (x ≠ T.root ∧ T.up x = y) ∨ (y ≠ T.root ∧ T.up y = x)

noncomputable def degree {V X : Type} (T : Core V) [Fintype X] [Fintype V]
    (tip : X → V) (v : V) :=
  (univ.filter (fun l => tip l = v)).card + (univ.filter (T.Adj v)).card

def Phylo {V X : Type} (T : Core V) [Fintype X] [Fintype V] (tip : X → V) : Prop :=
  ∀ v, 3 ≤ T.degree tip v

def Binary {V X : Type} (T : Core V) [Fintype X] [Fintype V] (tip : X → V) : Prop :=
  ∀ v, T.degree tip v = 3

/-- A walk entirely inside the vertex set P. -/
inductive Within {V : Type} (T : Core V) (P : V → Prop) : V → V → Prop
  | stay {v} : P v → Within T P v v
  | next {v w z} : Within T P v w → T.Adj w z → P z → Within T P v z

def Joined {V : Type} (T : Core V) (P : V → Prop) : Prop :=
  ∀ ⦃x y⦄, P x → P y → T.Within P x y

end Core

/-- An isomorphism preserves undirected adjacency and each labelled leaf's
attachment. No preservation of the orientation or rank is required. -/
def SameTree {X V W : Type} (T : Core V) (U : Core W) (tip : X → V) (tip' : X → W) : Prop :=
  ∃ f : V ≃ W, (∀ x y, T.Adj x y ↔ U.Adj (f x) (f y)) ∧ ∀ l, f (tip l) = tip' l

/-- A family χ encodes a partition for each coordinate i by equality of values. -/
def Repeated {X C S : Type} (χ : X → C → S) (i : C) (s : S) :=
  ∃ l m, l ≠ m ∧ χ l i = s ∧ χ m i = s

/-- The internal vertices of the subtree spanning a state form the intersection
of all connected sets containing the required leaf neighbours. A singleton
spans only its own leaf, so it has empty internal hull. -/
def Hull {X V C S : Type} (T : Core V) (tip : X → V) (χ : X → C → S)
    (i : C) (s : S) (x : V) : Prop :=
  ∀ P : V → Prop, T.Joined P →
    (∀ l, χ l i = s → Repeated χ i s → P (tip l)) → P x

def DisjointHulls {X V C S : Type} (T : Core V) (tip : X → V) (χ : X → C → S) : Prop :=
  ∀ i s t x, Hull T tip χ i s x → Hull T tip χ i t x → s = t

/-- Uniqueness among all phylogenetic competitors, including nonbinary ones. -/
def Determines {X V C S : Type} [Fintype X] (T : Core V) (tip : X → V)
    (χ : X → C → S) : Prop :=
  DisjointHulls T tip χ ∧ ∀ (W : Type) [Fintype W] (U : Core W) (tip' : X → W),
    U.Phylo tip' → DisjointHulls U tip' χ → SameTree T U tip tip'

/-- Each character uses at most r states on the leaves. -/
def StateBound {X C S : Type} [Fintype X] (χ : X → C → S) (r : ℕ) : Prop :=
  ∀ i, (univ.image (fun l => χ l i)).card ≤ r

/-- For n ≥ 4 and r ≥ 2 this is the ceiling of (n-3)/(r-1). -/
def target (n r : ℕ) := (n-4)/(r-1) + 1

/-- Arbitrary state names are allowed. Indexing permits duplicate constraints,
which can be removed from any minimum family. -/
def HasFamily {X V : Type} [Fintype X] (T : Core V) (tip : X → V) (r k : ℕ) : Prop :=
  ∃ (S : Type) (χ : X → Fin k → S), StateBound χ r ∧ Determines T tip χ

/-- On every binary tree with n leaves the minimum equals the counting bound. -/
def Uniform (n r : ℕ) : Prop :=
  ∀ (X V : Type) [Fintype X] [Fintype V] (T : Core V) (tip : X → V),
    Fintype.card X = n → T.Binary tip →
      HasFamily T tip r (target n r) ∧ ∀ k, HasFamily T tip r k → target n r ≤ k

/-- A single procedure on numbered internal vertices. Its output names states
by vertices. Arbitrary competing families in Uniform have no such restriction. -/
abbrev Constructor := ∀ (X : Type) [Fintype X] (m r : ℕ),
  Core (Fin m) → (X → Fin m) → X → Fin (target (Fintype.card X) r) → Fin m

def Correct (build : Constructor) : Prop :=
  ∀ (X : Type) [Fintype X] (m r : ℕ) (T : Core (Fin m)) (tip : X → Fin m),
    4 ≤ r → 3*r+1 ≤ Fintype.card X → T.Binary tip →
      StateBound (build X m r T tip) r ∧ Determines T tip (build X m r T tip)

end SempleSteel

/-- The first size from which the counting bound always suffices is exactly
3r+1. The second conjunct asks for a uniform witness above the threshold. -/
theorem Bio.semple_steel_threshold_six_states.statement :
    (∀ r N : ℕ, 4 ≤ r → ((∀ n, N ≤ n → SempleSteel.Uniform n r) ↔ 3*r+1 ≤ N)) ∧
    (∃ build : SempleSteel.Constructor, SempleSteel.Correct build) := by
  sorry

import Mathlib

/-!
Formal statement of the biology problem persistent-phylogeny-1-dollo-complexity: Complexity of the 1-Dollo (persistent) phylogeny problem
https://lefttosolve.com/biology/p/persistent-phylogeny-1-dollo-complexity
State the problem EXACTLY (same system, quantities, limits and conventions). The body of the theorem stays `sorry`:
people review the statement word by word before any proof counts. Written by @mt211211.

## The problem

Given a binary matrix `B ∈ {0,1}^{m×n}` (rows: cells or clones, columns: characters/mutations), decide whether
there is a rooted tree whose leaves are the rows of `B` such that each character is gained exactly once and lost
at most once along the tree (the 1-Dollo, or persistent perfect phylogeny, model). Is this decision problem in P,
or is it NP-complete?

## How it is formalised

* **Instances.** A matrix is given as the list of its rows, `rows : List (List Bool)` (`true` = state 1). A list
  whose rows do not all have the same length is not a matrix and is a no-instance.

* **1-Dollo phylogeny** (`Bio.Dollo1.IsPhylogeny`, following El-Kebir, SPhyR, Bioinformatics 34(17) 2018, and
  Bonizzoni et al., arXiv:1611.01017). A rooted tree on the vertices `Fin (N + 1)` is given by parent pointers:
  vertex `0` is the root and every other vertex `v` has a parent `parent v < v` (so the graph is a tree rooted
  at `0`; the value `parent 0` is irrelevant). Each vertex `v` carries a state `label v : Fin n → Bool`; the root
  is all zeros. Character `c` is *gained* on the edge `parent v → v` when it goes from `false` to `true`, and
  *lost* when it goes from `true` to `false`. The conditions are:
  - every character is gained on exactly one edge, and lost on at most one edge;
  - the leaves (vertices without children) are exactly the rows: every row is the state of some leaf, and the
    state of every leaf is a row.
  Edges along which no character changes are allowed, so repeated rows are harmless. For `m ≥ 1` this is
  equivalent to the variant where each row labels a vertex and each character is gained at most once.
  With `m = 0` there is no phylogeny (a finite tree has a leaf, and it must be a row).

* **Complexity.** Mathlib's polynomial-time computability, `Turing.TM2ComputableInPolyTime` (multi-stack Turing
  machines, `Mathlib.Computability.TMComputable`), on the natural encoding of the instance: each row written
  over the alphabet `Option Bool` as `some b₁ … some bₙ` followed by the separator `none` (`matrixEncoding`).
  - `InP e L`: a polynomial-time machine computes the characteristic function of `L` (into `Bool`).
  - `InNP e L`: there are a polynomial `p` and a polynomial-time verifier `V` on words over `Γ ⊕ Bool` (the
    encoded instance followed by a certificate, `Computability.encodingProd`) such that `L x` holds iff some
    certificate `w : List Bool` of length at most `p (|encode x|)` makes `V` accept.
  - `NPHard e L`: every language in NP (on any type with an encoding over a finite alphabet) has a
    polynomial-time many-one reduction to `L`.
  - `NPComplete e L := InNP e L ∧ NPHard e L`.

The statement is the disjunction asked for: the 1-Dollo phylogeny problem is in P, or it is NP-complete.
(If P ≠ NP, at most one of the two holds.)
-/

namespace Bio.Dollo1

/-- The encoding of a binary matrix given by its rows: each row `b₁ … bₙ` is written `some b₁ … some bₙ none`. -/
def encodeRows (rows : List (List Bool)) : List (Option Bool) :=
  rows.flatMap fun r => r.map some ++ [none]

/-- Parsing helper: `acc` is the row read so far (not yet terminated by `none`). -/
def decodeAux : List (Option Bool) → List Bool → Option (List (List Bool))
  | [], [] => some []
  | [], _ :: _ => none
  | some b :: t, acc => decodeAux t (acc ++ [b])
  | none :: t, acc => (decodeAux t []).map (acc :: ·)

theorem decodeAux_row (r : List Bool) (rest : List (Option Bool)) (acc : List Bool) :
    decodeAux (r.map some ++ none :: rest) acc = (decodeAux rest []).map ((acc ++ r) :: ·) := by
  induction r generalizing acc with
  | nil => simp [decodeAux]
  | cons b r ih => simp [decodeAux, ih]

theorem decodeAux_encodeRows (rows : List (List Bool)) : decodeAux (encodeRows rows) [] = some rows := by
  induction rows with
  | nil => rfl
  | cons r rows ih =>
    have h := decodeAux_row r (encodeRows rows) []
    simp only [encodeRows, List.flatMap_cons, List.append_assoc, List.singleton_append] at h ih ⊢
    rw [h, ih]
    rfl

/-- The natural encoding of a binary matrix, row by row, over the finite alphabet `Option Bool`
(it is injective: `decode` inverts it). -/
def matrixEncoding : Computability.Encoding (List (List Bool)) (Option Bool) where
  encode := encodeRows
  decode := fun w => decodeAux w []
  decode_encode := decodeAux_encodeRows

/-- `v` has no child: it is a leaf of the tree given by `parent` (rooted at `0`). -/
def IsLeaf {N : ℕ} (parent : Fin (N + 1) → Fin (N + 1)) (v : Fin (N + 1)) : Prop :=
  ∀ w, w ≠ 0 → parent w ≠ v

/-- A 1-Dollo (persistent perfect) phylogeny for the binary matrix with rows `rows`, each of length `n`:
a tree rooted at `0` given by parent pointers on `Fin (N + 1)`, with a binary state on each vertex, the root
all zeros, each character gained (`false → true`) on exactly one edge and lost (`true → false`) on at most one
edge, and whose leaves are exactly the rows. -/
def IsPhylogeny (n : ℕ) (rows : List (List Bool)) {N : ℕ} (parent : Fin (N + 1) → Fin (N + 1))
    (label : Fin (N + 1) → Fin n → Bool) : Prop :=
  (∀ v : Fin (N + 1), v ≠ 0 → parent v < v) ∧
  (∀ c, label 0 c = false) ∧
  (∀ c, ∃! v : Fin (N + 1), v ≠ 0 ∧ label (parent v) c = false ∧ label v c = true) ∧
  (∀ c, ∀ v w : Fin (N + 1), v ≠ 0 → w ≠ 0 →
    label (parent v) c = true → label v c = false →
    label (parent w) c = true → label w c = false → v = w) ∧
  (∀ r ∈ rows, ∃ v, IsLeaf parent v ∧ List.ofFn (label v) = r) ∧
  (∀ v, IsLeaf parent v → List.ofFn (label v) ∈ rows)

/-- The 1-Dollo phylogeny problem: the rows all have the same length `n`, and some 1-Dollo phylogeny has
exactly these rows as leaves. -/
def OneDollo (rows : List (List Bool)) : Prop :=
  ∃ n : ℕ, (∀ r ∈ rows, r.length = n) ∧
    ∃ (N : ℕ) (parent : Fin (N + 1) → Fin (N + 1)) (label : Fin (N + 1) → Fin n → Bool),
      IsPhylogeny n rows parent label

/-- `L` is decidable in polynomial time (class P): a polynomial-time machine computes its characteristic
function (answer written as one bit). -/
def InP {α Γ : Type} (e : Computability.Encoding α Γ) (L : α → Prop) : Prop :=
  ∃ f : α → Bool, Nonempty (Turing.TM2ComputableInPolyTime e.encode Computability.encodeBool f) ∧
    ∀ x, L x ↔ f x = true

/-- `L` is in NP: membership has certificates `w : List Bool` of polynomial length, checked in polynomial
time. The verifier reads the pair (instance, certificate) encoded by `Computability.encodingProd`: the
encoded instance followed by the certificate, as one word over `Γ ⊕ Bool`. -/
def InNP {α Γ : Type} (e : Computability.Encoding α Γ) (L : α → Prop) : Prop :=
  ∃ (p : Polynomial ℕ) (V : α × List Bool → Bool),
    Nonempty (Turing.TM2ComputableInPolyTime
      (Computability.encodingProd e (Computability.encodingList Bool)).encode Computability.encodeBool V) ∧
    ∀ x, L x ↔ ∃ w : List Bool, w.length ≤ p.eval (e.encode x).length ∧ V (x, w) = true

/-- `L` is NP-hard: every language in NP (on any type with an encoding over a finite alphabet) has a
polynomial-time many-one reduction to `L`. -/
def NPHard {α Γ : Type} (e : Computability.Encoding α Γ) (L : α → Prop) : Prop :=
  ∀ (β Δ : Type) [Fintype Δ] (e' : Computability.Encoding β Δ) (L' : β → Prop), InNP e' L' →
    ∃ f : β → α, Nonempty (Turing.TM2ComputableInPolyTime e'.encode e.encode f) ∧ ∀ y, L' y ↔ L (f y)

/-- `L` is NP-complete. -/
def NPComplete {α Γ : Type} (e : Computability.Encoding α Γ) (L : α → Prop) : Prop :=
  InNP e L ∧ NPHard e L

end Bio.Dollo1

/-- The 1-Dollo (persistent perfect) phylogeny problem is in P, or it is NP-complete. -/
theorem Bio.persistent_phylogeny_1_dollo_complexity.statement :
    Bio.Dollo1.InP Bio.Dollo1.matrixEncoding Bio.Dollo1.OneDollo ∨
      Bio.Dollo1.NPComplete Bio.Dollo1.matrixEncoding Bio.Dollo1.OneDollo := by
  sorry

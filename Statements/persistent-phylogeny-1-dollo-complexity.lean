import Mathlib

/-!
Formal statement of the biology problem persistent-phylogeny-1-dollo-complexity:
Complexity of the 1-Dollo (persistent) phylogeny problem
https://lefttosolve.com/biology/p/persistent-phylogeny-1-dollo-complexity

The leaves are indexed bijectively by the rows of the input binary matrix, even when rows
coincide. Each column has exactly one gain edge and at most one loss edge in the entire
tree. The root starts with all characters absent; unary vertices are allowed, so an
initial gain can be put on a stem edge below this all-zero root. A loss can only follow
the gain on a lineage, as enforced by the vertex states and the edge transitions.

The question is whether the resulting decision problem is in P or is NP-complete.
We use Mathlib's finite Turing machines with explicit polynomial step bounds, and
express NP-hardness by a polynomial-time many-one reduction from 3-SAT.
-/

namespace Bio.persistent_phylogeny_1_dollo_complexity

/-- A finite rooted tree given by the immediate parent of each non-root vertex.
Every vertex is reachable from the root by following parent-to-child edges. -/
structure RootedTree where
  size : ℕ
  root : Fin size
  parent : Fin size → Option (Fin size)
  root_parent : parent root = none
  reachable : ∀ v, Relation.ReflTransGen (fun u w => parent w = some u) root v

/-- A leaf is a vertex with no children. -/
def RootedTree.IsLeaf (T : RootedTree) (v : Fin T.size) : Prop :=
  ∀ w : Fin T.size, T.parent w ≠ some v

/-- A change of character `j` on the edge into `v`. Since each vertex has at most
one parent, counting these vertices counts the edges bearing that change. -/
def RootedTree.IsEvent {n : ℕ} (T : RootedTree) (state : Fin T.size → Fin n → Bool)
    (j : Fin n) (before after : Bool) (v : Fin T.size) : Prop :=
  ∃ u, T.parent v = some u ∧ state u j = before ∧ state v j = after

/-- Existence of a rooted tree displaying the matrix, with one gain and at most
one loss for each character across the whole tree. -/
def HasPersistentPhylogeny {m n : ℕ} (B : Matrix (Fin m) (Fin n) Bool) : Prop :=
  ∃ T : RootedTree, ∃ leaf : Fin m ≃ {v : Fin T.size // T.IsLeaf v},
    ∃ state : Fin T.size → Fin n → Bool,
      (∀ j, state T.root j = false) ∧
      (∀ i j, state (leaf i).val j = B i j) ∧
      ∀ j, (∃! v, T.IsEvent state j false true v) ∧
        (∀ v w, T.IsEvent state j true false v → T.IsEvent state j true false w → v = w)

abbrev Word := List Bool

/-- The dimensions in unary, each terminated by a zero, followed by the entries
in row-major order. Keeping both dimensions handles empty matrices as well. -/
def encodeMatrix {m n : ℕ} (B : Matrix (Fin m) (Fin n) Bool) : Word :=
  List.replicate m true ++ [false] ++ List.replicate n true ++ [false] ++
    (List.ofFn fun i : Fin m => List.ofFn (B i)).flatten

/-- The language of encodings of matrices having a persistent phylogeny.
Words that do not encode any matrix are rejected. -/
def PersistentLanguage (x : Word) : Prop :=
  ∃ m n : ℕ, ∃ B : Matrix (Fin m) (Fin n) Bool,
    encodeMatrix B = x ∧ HasPersistentPhylogeny B

/-- A polynomial-time Boolean decider, correct on every input word. -/
def InP (L : Word → Prop) : Prop :=
  ∃ decideL : Word → Bool,
    Nonempty (Turing.TM2ComputableInPolyTime id Computability.encodeBool decideL) ∧
    ∀ x, decideL x = true ↔ L x

/-- A polynomial-time verifier with polynomially bounded binary certificates.
The verifier input is the word followed by the certificate, in disjoint alphabets. -/
def InNP (L : Word → Prop) : Prop :=
  ∃ verify : Word × Word → Bool, ∃ bound : Polynomial ℕ,
    Nonempty (Turing.TM2ComputableInPolyTime
      (Computability.encodingProd (Computability.encodingList Bool)
        (Computability.encodingList Bool)).encode Computability.encodeBool verify) ∧
    ∀ x, L x ↔ ∃ w : Word, w.length ≤ bound.eval x.length ∧ verify (x, w) = true

/-- A polynomial-time many-one reduction preserving both yes and no instances. -/
def ReducesInPolyTime (L K : Word → Prop) : Prop :=
  ∃ f : Word → Word, Nonempty (Turing.TM2ComputableInPolyTime id id f) ∧
    ∀ x, L x ↔ K (f x)

/-- A formula in 3-CNF. Each literal consists of a variable index and the
Boolean value for which that literal is true. Repeated literals are allowed. -/
abbrev ThreeCNF := List (Fin 3 → ℕ × Bool)

/-- Encode each literal by the unary bit length of its binary index, a zero
separator, its sign bit, and the index bits. Group consecutive literals in triples. -/
def encodeThreeCNF (F : ThreeCNF) : Word :=
  (F.map fun C => (List.ofFn fun i : Fin 3 =>
    let (index, sign) := C i
    let bits := Computability.encodeNat index
    List.replicate bits.length true ++ [false, sign] ++ bits).flatten).flatten

/-- 3-SAT in the given binary encoding, rejecting malformed words. -/
def ThreeSAT (x : Word) : Prop :=
  ∃ F : ThreeCNF, encodeThreeCNF F = x ∧
    ∃ assignment : ℕ → Bool, ∀ C ∈ F, ∃ i : Fin 3, assignment (C i).1 = (C i).2

/-- NP-completeness via the standard equivalent criterion of NP membership and
polynomial-time many-one reducibility from the NP-complete language 3-SAT. -/
def NPComplete (L : Word → Prop) : Prop :=
  InNP L ∧ ReducesInPolyTime ThreeSAT L

/-- The persistent phylogeny problem is in P or is NP-complete. -/
theorem statement : InP PersistentLanguage ∨ NPComplete PersistentLanguage := by
  sorry

end Bio.persistent_phylogeny_1_dollo_complexity

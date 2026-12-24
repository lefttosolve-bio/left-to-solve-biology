# Do repeated rows require separate leaves in 1-Dollo recognition?

Supplementary verification note for the [unrestricted 1-Dollo problem](https://lefttosolve.com/biology/p/persistent-phylogeny-1-dollo-complexity). Contributed by Jinxboy with Codex (gpt-6). The Lean source and finite tests are included below for independent review.

**Both proposed tree definitions give the same feasibility answer for every finite Boolean matrix.** The difference matters for review because [#69](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/69) requires equality of the sets of values seen at the leaves and in the input, while [#1165](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1165) requires a bijection between row indices and leaves. For example, on two copies of the row `[1]`, a single leaf carrying `[1]` witnesses the first condition. The second needs two leaves. Both can share the single gain on their common stem.

## What the additional Lean proof establishes

- `IndexedAudit.sameTrees` proves `Bio.Dollo1.OneDollo (rowsOf B) ↔ HasPersistentPhylogeny B` for every `B : Matrix (Fin m) (Fin n) Bool`. The right-hand side is the actual tree predicate from #1165.
- `IndexedAudit.indexed_iff` proves equivalence on arbitrary lists of rows, including ragged lists.
- `IndexedAudit.indexedInP` transfers the polynomial-time machine of [#588](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/588) to the indexed-leaf predicate under **#69’s row-terminated encoding**. The separate language in #1165 has unary dimensions and a condition on malformed bit strings. A machine translating that encoding is outside this proof.

For the direction from #1165 to #69, reachability gives a terminating parent chain. The least number of steps to the root decreases along parent pointers. This supplies the rank for `Dollo.encode_tree`. The leaf bijection supplies both conditions on values.

In the reverse direction, choose a matching leaf for each input row index. Identical rows may select the same leaf. Use `Dollo.from_tree` from #588 to recover a display on the indices and `Dollo.exists_hierarchy` to build a hierarchy containing every singleton. The map sending index i to the tip for {i} is injective by equality of singletons and surjective by `terminal_iff`. The existing event-pair construction supplies the labels. The proof checks that renumbering preserves the edges, root, labels, unique gains and loss bounds.

This includes empty dimensions. With no rows there is no witness because a finite rooted tree has a leaf. A nonempty collection of empty rows is feasible. An all-zero character gains and then loses on successive stem edges. These conventions allow unchanged edges and unary vertices.

## Sources and attribution

| Input | Author and revision | Use |
|---|---|---|
| Statement #69 | [mt211211, d1bfe86b](https://github.com/mt211211/left-to-solve-biology/blob/d1bfe86beef58c972a9e8490ac538395d078f9d8/Statements/persistent-phylogeny-1-dollo-complexity.lean) | Parent pointers, list encoding and complexity predicate |
| Statement #1165 | [bigdegenenergy, 8f495a55](https://github.com/bigdegenenergy/left-to-solve-biology/blob/8f495a55cb348b176ec2e95d9f073508425ea77f/Statements/persistent-phylogeny-1-dollo-complexity.lean#L19-L48) | Rooted tree with optional parent and indexed leaves |
| Proof #588 | [ttabernacki, f803e766](https://github.com/ttabernacki/left-to-solve-biology/blob/f803e76644a309c9840d922e04c11a41d0a9d2f7/proofs/persistent-phylogeny-1-dollo-complexity.lean) | Display, reconstruction and polynomial-time machine |
| Proof #1180 | [davidhartis-blip, a2dfe924](https://github.com/davidhartis-blip/left-to-solve-biology/blob/a2dfe9240f58acc6c824e8cfb91618e5e57ddd0d/proofs/persistent-phylogeny-1-dollo-complexity.lean) | Verified byte-identical to #588 |

The recognition result comes from the work credited in #588, including [Qian Peng and Peiwei Wu’s clade method](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/340) (zxcipo753), darbybailey’s parallel deletion in desk note 4911, [zebramaster’s Lean recognition argument](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/481), and the [PaperLib machine constructions](https://github.com/google-deepmind/formal-papers/tree/6fbdced1be1cb1154052f19f5ca64052e32dc819/PaperLib/Computability/Complexity). See also [Peng and Wu’s manuscript](https://hexagonmath.org/2612.07256v1) and the [earlier report to maintainers](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/1273).

For prior verification, see [staseen5’s review of #588](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/588#issuecomment-7915955018), cgaray’s desk notes 20052–20053 and mettavector’s handoff 20097. The additional contribution here is the machine-checked link between the two tree definitions and its application to the indexed-leaf decision problem.

## Local verification

I used [biology main at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5), Lean 4.33.1 on Windows and Mathlib `0df444a360eaa60ab8c11dca51a86af692955474`. All nine dependencies matched the repository manifest. The unmodified `tools/guard.py` accepted the statement from #69 for review, then accepted the proof from #588 against it. I compiled the comparison separately with both implicit-variable options disabled. No placeholder occurs in the dependencies of the following three results.

```text
'Bio.persistent_phylogeny_1_dollo_complexity.proof' depends on axioms: [propext, Classical.choice, Quot.sound]
'IndexedAudit.sameTrees' depends on axioms: [propext, Classical.choice, Quot.sound]
'IndexedAudit.indexedInP' depends on axioms: [propext, Classical.choice, Quot.sound]
```

The statement placeholder in #69 is present by design. The proof file hash is `cbe278ec421a5cad73e25749c29ae9a3b0b0eccbc6572ffea699edf1e40cbec0`. The SHA-256 of the additional Lean block saved with LF line endings and a final newline is `fd7ad634e44935a1ca5bf87cb5e31151815b40e98e72f833f40916585bd59eaa`.

This note requests review of a translation question. It includes a local replay, makes no priority claim for recognition and leaves the official statement decision to the maintainers.

## Finite cross-check

The Python implementation tests the parallel deletion criterion. A separate oracle enumerates rooted full binary topologies on **indexed** tips, assigns internal states independently for each column and counts gains and losses. Each topology is represented by a bit. Intersecting the bit sets for the columns tests whether a common topology exists. Multifurcations can be resolved with unchanged edges. Two stem edges accommodate gains followed by losses for absent characters.

| Rows | Topologies | Families tested | Yes | No | Disagreements |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 4 | 4 | 0 | 0 |
| 2 | 1 | 16 | 16 | 0 | 0 |
| 3 | 3 | 256 | 256 | 0 | 0 |
| 4 | 15 | 65,536 | 55,296 | 10,240 | 0 |
| 5 | 105 | 21,700 | 15,051 | 6,649 | 0 |
| 6 | 945 | 251,176 | 222,076 | 29,100 | 0 |
| **Total** | | **338,688** | **292,699** | **45,989** | **0** |

Through four rows the test covers every family of distinct supports. For five and six rows the oracle first identifies supports displayed on every topology. After omitting those, the test covers all subsets of up to five of the 20 remaining supports and up to four of the 50 remaining supports, respectively. Nine additional checks exercise the input interface. These are finite tests of independent Python code. The general equivalence rests on Lean.

## Reproduction

Save the following three source blocks with their heading filenames in the same directory. With Python 3.10 or later, run `python dollo.py --test`. To replay Lean, use Git, Lean and Lake 4.33.1 and a new build directory. The script retrieves public files from fixed commits, checks their hashes, and builds the pinned dependencies. The option `--prepare-only` stops after source preparation. A full replay requires network access and several gigabytes of space.

```text
python replay.py audit-build
```

The replay extracts the tree definitions before `abbrev Word` in #1165 into `IndexedModel.lean`, then closes the namespace. This avoids importing two statements with the same name. The proof in #588 imports #69 unchanged. I ran the build steps individually and tested the script’s source preparation separately. The local guard used `lake env lean`. The comparison used the same libraries through an explicit `LEAN_PATH`. The script uses Lake for both.

### IndexedLeaves.lean

```lean
import proofs.«persistent-phylogeny-1-dollo-complexity»
import IndexedModel

/-!
# Do repeated rows need distinct leaves?

This audit compares the two proposed *tree predicates* for 1-Dollo.
It imports mt211211's statement (#69) through ttabernacki's proof (#588)
and the tree definitions from bigdegenenergy's proposed statement (#1165).
See the accompanying report for exact revisions and build instructions.
The proof below does not use the placeholder theorem of either statement.

The final time bound is on #69's row-terminated encoding. No theorem here
assumes that translating the bit strings of #1165 costs one machine step.
-/

namespace IndexedAudit

open Bio.Dollo1 Bio.persistent_phylogeny_1_dollo_complexity

variable {m n : ℕ}

def rowsOf (B : Matrix (Fin m) (Fin n) Bool) : List (List Bool) :=
  List.ofFn (fun i => List.ofFn (B i))

/-- Reachability implies a nonroot vertex has a parent. -/
private theorem parentSpec (T : Bio.persistent_phylogeny_1_dollo_complexity.RootedTree) (v : Fin T.size) (h : v ≠ T.root) :
    T.parent v = some ((T.parent v).getD T.root) := by
  rcases (T.reachable v).cases_tail with e | ⟨u, _, hu⟩
  · exact (h e).elim
  · change T.parent v = some u at hu
    simp [hu]

/-- The smallest number of parent steps to the root gives the rank required
by the numbered-tree representation. The root's total parent points to itself. -/
private theorem ranking (T : Bio.persistent_phylogeny_1_dollo_complexity.RootedTree) :
    ∃ d : Fin T.size → ℕ, ∀ v, v ≠ T.root → d ((T.parent v).getD T.root) < d v := by
  classical
  let p (v : Fin T.size) := (T.parent v).getD T.root
  have terminates (v : Fin T.size) : ∃ k : ℕ, p^[k] v = T.root := by
    induction T.reachable v with
    | refl => exact ⟨0, rfl⟩
    | @tail u w _ edge ih =>
      obtain ⟨k, hk⟩ := ih
      change T.parent w = some u at edge
      have hp : p w = u := by simp [p, edge]
      exact ⟨k + 1, by rw [Function.iterate_succ_apply, hp, hk]⟩
  refine ⟨fun v => Nat.find (terminates v), ?_⟩
  intro v hv
  change Nat.find (terminates (p v)) < Nat.find (terminates v)
  have h := Nat.find_spec (terminates v)
  cases e : Nat.find (terminates v) with
  | zero => rw [e] at h; exact (hv h).elim
  | succ k =>
    rw [e, Function.iterate_succ_apply] at h
    exact Nat.lt_succ_of_le (Nat.find_min' (terminates (p v)) h)

/-- Forgetting the indexing is harmless, including when rows coincide. -/
theorem forget {B : Matrix (Fin m) (Fin n) Bool} (h : HasPersistentPhylogeny B) :
    OneDollo (rowsOf B) := by
  obtain ⟨T, leaf, s, hz, values, events⟩ := h
  let p (v : Fin T.size) := (T.parent v).getD T.root
  obtain ⟨d, hd⟩ := ranking T
  have child (v w : Fin T.size) :
      T.parent w = some v ↔ w ≠ T.root ∧ p w = v := by
    constructor
    · intro hw
      exact ⟨fun e => by rw [e, T.root_parent] at hw; contradiction, by simp [p, hw]⟩
    · rintro ⟨hn, rfl⟩
      exact parentSpec T w hn
  have tip (v : Fin T.size) : T.IsLeaf v ↔ Dollo.Leaf p T.root v := by
    simp only [Bio.persistent_phylogeny_1_dollo_complexity.RootedTree.IsLeaf, Dollo.Leaf, ne_eq, child, not_and]
  have evt (j : Fin n) (a b : Bool) (v : Fin T.size) :
      T.IsEvent s j a b v ↔ v ≠ T.root ∧ s (p v) j = a ∧ s v j = b := by
    constructor
    · rintro ⟨u, hu, ha, hb⟩
      obtain ⟨hne, rfl⟩ := (child u v).mp hu
      exact ⟨hne, ha, hb⟩
    · rintro ⟨hne, ha, hb⟩
      exact ⟨p v, (child _ _).mpr ⟨hne, rfl⟩, ha, hb⟩
  have row (i : Fin m) : List.ofFn (s (leaf i).val) = List.ofFn (B i) :=
    congrArg List.ofFn (funext (values i))
  refine ⟨n, ?_, Dollo.encode_tree (p := p) (r := T.root) (l := s) (rank := d)
    ⟨hd, hz, ?_, ?_, ?_, ?_⟩⟩
  · intro a ha
    obtain ⟨i, rfl⟩ := List.mem_ofFn.mp ha
    exact List.length_ofFn
  · intro j
    obtain ⟨v, hv, unique⟩ := (events j).1
    exact ⟨v, (evt j false true v).mp hv, fun w hw => unique w ((evt j false true w).mpr hw)⟩
  · intro j v w hv hw
    exact (events j).2 v w ((evt j true false v).mpr hv) ((evt j true false w).mpr hw)
  · intro a ha
    obtain ⟨i, rfl⟩ := List.mem_ofFn.mp ha
    exact ⟨_, (tip _).mp (leaf i).property, row i⟩
  · intro v hv
    obtain ⟨i, hi⟩ := leaf.surjective ⟨v, (tip _).mpr hv⟩
    have he : (leaf i).val = v := congrArg Subtype.val hi
    rw [← he, row]
    exact List.mem_ofFn.mpr ⟨i, rfl⟩

/-- Renumber any ranked parent tree as a tree with optional parents.
Each edge and its orientation are preserved. -/
private theorem number {V : Type} [Finite V] (r : V) (p : V → V) (d : V → ℕ)
    (hd : ∀ v, v ≠ r → d (p v) < d v) :
    ∃ T : Bio.persistent_phylogeny_1_dollo_complexity.RootedTree, ∃ e : V ≃ Fin T.size, e r = T.root ∧
      ∀ u v, T.parent (e v) = some (e u) ↔ v ≠ r ∧ p v = u := by
  classical
  let _ := Fintype.ofFinite V
  let e := Fintype.equivFin V
  let q (i : Fin (Fintype.card V)) :=
    if e.symm i = r then none else some (e (p (e.symm i)))
  have edge (u v : V) : q (e v) = some (e u) ↔ v ≠ r ∧ p v = u := by
    by_cases eq : v = r <;> simp [q, eq]
  have visits (v : V) :
      Relation.ReflTransGen (fun a b => q b = some a) (e r) (e v) := by
    induction v using (measure d).wf.induction
    rename_i v ih
    by_cases hv : v = r
    · subst v
      exact .refl
    · exact (ih (p v) (hd v hv)).tail ((edge _ v).mpr ⟨hv, rfl⟩)
  let T : Bio.persistent_phylogeny_1_dollo_complexity.RootedTree := {
    size := Fintype.card V
    root := e r
    parent := q
    root_parent := by simp [q]
    reachable := by
      intro i
      obtain ⟨v, rfl⟩ := e.surjective i
      exact visits v }
  exact ⟨T, e, rfl, edge⟩

/-- Rebuild the tree from the display on row *indices*. The singleton clades
give a bijection even if two rows have exactly the same Boolean values. -/
private theorem rebuild (B : Matrix (Fin m) (Fin n) Bool) [Nonempty (Fin m)]
    (hf : Dollo.Feasible (Dollo.columns B) ∅) : HasPersistentPhylogeny B := by
  classical
  obtain ⟨C, lam, _, shown⟩ := hf
  obtain ⟨t, incl⟩ := Dollo.exists_hierarchy lam
  obtain ⟨T, e, er, edge⟩ := number none t.parent t.depth t.decreases
  have terminal (v : t.Node) : T.IsLeaf (e v) ↔ Dollo.Leaf t.parent none v := by
    constructor
    · intro h w hw he
      exact h (e w) ((edge v w).mpr ⟨hw, he⟩)
    · intro h i
      obtain ⟨w, rfl⟩ := e.surjective i
      intro he
      obtain ⟨hw, eq⟩ := (edge v w).mp he
      exact h w hw eq
  let f (i : Fin m) : {v : Fin T.size // T.IsLeaf v} :=
    ⟨e (t.node (t.tip i)), (terminal _).mpr ((t.terminal_iff _).mpr ⟨i, rfl⟩)⟩
  have bij : Function.Bijective f := by
    constructor
    · intro i j he
      have ht : t.node (t.tip i) = t.node (t.tip j) := e.injective (congrArg Subtype.val he)
      have hs : ({i} : Set (Fin m)) = {j} :=
        congrArg Subtype.val (Option.some.inj (Option.some.inj ht))
      exact Set.singleton_injective hs
    · rintro ⟨w, hw⟩
      obtain ⟨v, rfl⟩ := e.surjective w
      obtain ⟨i, rfl⟩ := (t.terminal_iff v).mp ((terminal v).mp hw)
      exact ⟨i, rfl⟩
  have existsFit (j : Fin n) : ∃ P, t.Fits {i | B i j = true} P :=
    t.fits_display incl (shown ⟨j, rfl⟩)
  choose P hp using existsFit
  let s (v : Fin T.size) (j : Fin n) := decide (P j (e.symm v))
  have ev (j : Fin n) (a b : Bool) (v : t.Node) :
      T.IsEvent s j a b (e v) ↔
        v ≠ none ∧ decide (P j (t.parent v)) = a ∧ decide (P j v) = b := by
    constructor
    · rintro ⟨w, hw, ha, hb⟩
      obtain ⟨u, rfl⟩ := e.surjective w
      obtain ⟨hv, rfl⟩ := (edge u v).mp hw
      exact ⟨hv, by simpa [s] using ha, by simpa [s] using hb⟩
    · rintro ⟨hv, ha, hb⟩
      exact ⟨_, (edge _ v).mpr ⟨hv, rfl⟩, by simpa [s] using ha, by simpa [s] using hb⟩
  refine ⟨T, Equiv.ofBijective f bij, s, ?_, ?_, ?_⟩
  · intro j
    rw [← er]
    simp [s, (hp j).1]
  · intro i j
    change s (e (t.node (t.tip i))) j = B i j
    apply Bool.eq_iff_iff.mpr
    simp only [s, e.symm_apply_apply, decide_eq_true_eq]
    exact (hp j).2.2.2 i
  · intro j
    constructor
    · obtain ⟨v, hv, unique⟩ := (hp j).2.1
      refine ⟨e v, ?_, ?_⟩
      · simpa only [ev, decide_eq_true_eq, decide_eq_false_iff_not] using hv
      · intro w hw
        obtain ⟨u, rfl⟩ := e.surjective w
        simp only [ev, decide_eq_true_eq, decide_eq_false_iff_not] at hw
        exact congrArg e (unique u hw)
    · intro v w hv hw
      obtain ⟨a, rfl⟩ := e.surjective v
      obtain ⟨b, rfl⟩ := e.surjective w
      simp only [ev, decide_eq_true_eq, decide_eq_false_iff_not] at hv hw
      exact congrArg e ((hp j).2.2.1 a b hv hw)

/-- Values need not be unique in the input list. A sample may use the same
leaf twice. Reconstruction then separates the indices when it forms tips. -/
theorem restore {B : Matrix (Fin m) (Fin n) Bool} (h : OneDollo (rowsOf B)) :
    HasPersistentPhylogeny B := by
  classical
  have hne := ((Dollo.oneDollo_iff _).mp h).1
  have hm : m ≠ 0 := by
    intro h0
    subst m
    exact hne (by simp [rowsOf])
  let _ : NeZero m := ⟨hm⟩
  have mem (i : Fin m) : List.ofFn (B i) ∈ rowsOf B := List.mem_ofFn.mpr ⟨i, rfl⟩
  obtain ⟨k, hk, N, p, s, ok⟩ := h
  have nk := hk _ (mem 0)
  rw [List.length_ofFn] at nk
  subst k
  have hit (i : Fin m) : ∃ v, IsLeaf p v ∧ List.ofFn (s v) = List.ofFn (B i) :=
    ok.2.2.2.2.1 _ (mem i)
  choose v _leaf lab using hit
  have eq : (fun i => s (v i)) = fun i => B i :=
    funext fun i => List.ofFn_injective (lab i)
  have display := Dollo.from_tree ok v
  rw [eq] at display
  exact rebuild B display

theorem sameTrees (B : Matrix (Fin m) (Fin n) Bool) :
    OneDollo (rowsOf B) ↔ HasPersistentPhylogeny B :=
  ⟨restore, forget⟩

/-- The binary decision problem with *one distinct leaf per input index*,
using the same row-terminated instance encoding as #69. -/
def Indexed (rows : List (List Bool)) : Prop :=
  ∃ a b : ℕ, ∃ B : Matrix (Fin a) (Fin b) Bool,
    rowsOf B = rows ∧ HasPersistentPhylogeny B

theorem indexed_iff (rows : List (List Bool)) : Indexed rows ↔ OneDollo rows := by
  constructor
  · rintro ⟨a, b, B, rfl, hb⟩
    exact forget hb
  · intro h
    obtain ⟨_, k, M, rep, _⟩ := (Dollo.oneDollo_iff rows).mp h
    let B : Matrix (Fin rows.length) (Fin k) Bool := Matrix.of M
    have eq : rowsOf B = rows := by
      change List.ofFn (fun i => List.ofFn (M i)) = rows
      simp only [rep, List.ofFn_get]
    exact ⟨_, _, B, eq, restore (eq.symm ▸ h)⟩

theorem indexedInP : InP matrixEncoding Indexed := by
  obtain ⟨f, machine, correct⟩ := DolloLean.Machine.inP
  exact ⟨f, machine, fun rows => (indexed_iff rows).trans (correct rows)⟩

end IndexedAudit

#print axioms IndexedAudit.sameTrees
#print axioms IndexedAudit.indexedInP
```

### dollo.py

```python
"""1-Dollo decision and independent finite tests, using only Python 3.10+.

Run python dollo.py --test, or python dollo.py '[[1,0],[0,1]]'.
The decision procedure implements the parallel deletion criterion of
lefttosolve-bio/left-to-solve-biology PRs #481 and #588. Each bit indexes
a row occurrence, including repeated rows. This is an independent port,
not extracted Lean code. See the accompanying verification report.
"""
import json
from functools import cache
from itertools import combinations, product
import sys


def cross(a, b):
    return bool(a & b and a & ~b and b & ~a)


def passes(active, s):
    # Find the union of all supports connected to s by intersection.
    w = s
    while True:
        old = w
        for t in active:
            if w & t:
                w |= t
        if w == old:
            break

    # A different closure is tried for each s. Add one clade at a time
    # and reject immediately on a crossing, so the buffer stays small.
    q = [w]
    if w != w & ~s:
        q.append(w & ~s)
    for d in q:  # Python lists visit newly appended entries too.
        for t in active:
            if cross(d, t):
                for new in (d | t, d & ~t):
                    if new not in q:
                        if any(cross(new, existing) for existing in q):
                            return False
                        q.append(new)
    return True


def recognizes(supports):
    active = set(supports)
    while active:
        remaining = {s for s in active if not passes(active, s)}
        if len(remaining) == len(active):
            return False
        active = remaining
    return True


def one_dollo(rows):
    """Decide feasibility for a list of 0/1 rows. No rows and ragged inputs fail."""
    if not isinstance(rows, list) or not rows or not all(isinstance(r, list) for r in rows):
        return False
    if any(len(r) != len(rows[0]) for r in rows):
        return False
    if any(type(x) not in (int, bool) or x not in (0, 1) for r in rows for x in r):
        return False
    return recognizes(sum(x << i for i, x in enumerate(col)) for col in zip(*rows))


# Independent test oracle. Enumerate all full binary topologies with labelled
# tips. For each topology, enumerate vertex states on ONE character, capping
# the gain and loss counters at one. This does not use clades or deletion.
@cache
def trees(mask):
    if mask.bit_count() == 1:
        return (mask,)
    result = []
    a = (mask - 1) & mask
    while a:
        if a & (mask & -mask):  # put the least numbered tip on the left
            result.extend(product(trees(a), trees(mask ^ a)))
        a = (a - 1) & mask
    return tuple(result)


@cache
def events(tree, parent):
    # Each returned triple records the positive tips, gains and losses
    # below the incoming edge, including transitions on that edge.
    out = set()
    for state in (0, 1):
        g, loss = int(parent < state), int(parent > state)
        if isinstance(tree, int):
            out.add((tree * state, g, loss))
            continue
        for x, gx, lx in events(tree[0], state):
            for y, gy, ly in events(tree[1], state):
                if g + gx + gy <= 1 and loss + lx + ly <= 1:
                    out.add((x | y, g + gx + gy, loss + lx + ly))
    return out


def oracle(m):
    # A zero root and one intermediate node sit above the binary tree.
    # The two stem edges accommodate a gain and loss even for a single tip.
    witnesses = [0] * (1 << m)
    for k, tree in enumerate(trees((1 << m) - 1)):
        for stem in (0, 1):
            for mask, gains, losses in events(tree, stem):
                if stem + gains == 1 and losses <= 1:
                    witnesses[mask] |= 1 << k
    return witnesses


def test():
    for x, expected in [
        ([], False), ([[]], True), ([[], []], True), ([[0]], True),
        ([[1], [1], [1]], True), ([[1], []], False), ([[2]], False),
        ([[1, 0], [1, 0], [0, 0], [0, 1]], True),
        ([[1, 1, 1, 1], [1, 0, 0, 0], [0, 1, 0, 0],
          [0, 0, 1, 0], [0, 0, 0, 1]], False),
    ]:
        if one_dollo(x) != expected:
            raise AssertionError(x)
    print("9 explicit input checks passed")
    for m, limit in [(1, 2), (2, 4), (3, 8), (4, 16), (5, 5), (6, 4)]:
        w = oracle(m)
        count = len(trees((1 << m) - 1))
        if count != (1, 1, 3, 15, 105, 945)[m-1]:
            raise AssertionError("tree enumeration failed")
        all_trees = (1 << count) - 1
        # On the larger cases omit universally displayable columns. The
        # oracle identifies these without sharing any code with passes().
        cols = [s for s, ok in enumerate(w) if m <= 4 or ok != all_trees]
        yes = no = 0
        for k in range(limit + 1):
            for f in combinations(cols, k):
                compatible = all_trees
                for s in f:
                    compatible &= w[s]
                if recognizes(f) != bool(compatible):
                    raise AssertionError((m, f, compatible))
                if compatible:
                    yes += 1
                else:
                    no += 1
        print(f"{m} rows, {count} trees, {len(cols)} supports, up to {limit} columns:"
              f" {yes} yes, {no} no, {yes+no} tested, 0 mismatches", flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    if sys.argv[1] == "--test":
        test()
    else:
        print(json.dumps(one_dollo(json.loads(sys.argv[1]))))
```

### replay.py

```python
"""Reproduce the local 1-Dollo audit using Python 3.10+, Git, Lake and Lean.

Run "python replay.py DIRECTORY" with a new directory for the build.
The script downloads public sources pinned by commit and SHA-256 and builds
their Mathlib dependencies. Nothing is submitted or published. Use
"--prepare-only" to stop after fetching the verified source files.
"""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
import argparse
import json
import os
import shutil
import subprocess
import sys

PID = "persistent-phylogeny-1-dollo-complexity"
STMT = f"Statements/{PID}.lean"
PROOF = f"proofs/{PID}.lean"
BASE = ("lefttosolve-bio", "40df138ebc9826807c54e5fa3d291dab0bddc7f5")
SOURCES = {
    "tools/guard.py": (*BASE, "398f1b8cabbe94e3b27a992ac33f0bed991af4dcfa1a197569f19c9b537afe22"),
    "lean-toolchain": (*BASE, "3aac669c7a910ec2389f4e4f921b605adf6ebf2d1e0c9b9cd0be4d33f3f5db71"),
    "lake-manifest.json": (*BASE, "ca43c682eeb15dd6c3e5d932575a27198bf92d48fc602d5561a7388f12e5a59d"),
    "lakefile.toml": (*BASE, "126ee0d8ebaba4c571873cca04eaf259d6067b29ceea47f499a4afcc87e96396"),
    f"problems/{PID}.json": (*BASE, "8a583c8b43c2ad3734f3f969f9d058ac0fe968aa854ead733512a9c717ef4c33"),
    STMT: ("mt211211", "d1bfe86beef58c972a9e8490ac538395d078f9d8",
           "650278ae33d2115166c3dcf2e3325391faf2ac79727a6efce694bed58d6638d1"),
    PROOF: ("ttabernacki", "f803e76644a309c9840d922e04c11a41d0a9d2f7",
            "cbe278ec421a5cad73e25749c29ae9a3b0b0eccbc6572ffea699edf1e40cbec0"),
    "AltFull.lean": ("bigdegenenergy", "8f495a55cb348b176ec2e95d9f073508425ea77f",
                     "470e19be82d828d99860208b70d66219f0ed62f86a599fdb0fc7d0708d15dc80"),
}


def verify(name, data, expected):
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Hash check failed for {name}")
    return data


def prepare(root):
    root.mkdir(parents=True, exist_ok=False)
    for name, (owner, commit, digest) in SOURCES.items():
        path = STMT if name == "AltFull.lean" else name
        url = f"https://raw.githubusercontent.com/{owner}/left-to-solve-biology/{commit}/{path}"
        with urlopen(url, timeout=60) as response:
            data = response.read().replace(b"\r\n", b"\n")
        dest = root / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(verify(name, data, digest))
        print("Verified", name, flush=True)
    # Only the first 48 lines of #1165 are needed. Its statement has the
    # same name as the one in #69, so leave all later definitions out.
    model = (root / "AltFull.lean").read_bytes().split(b"abbrev Word", 1)[0]
    model += b"end Bio.persistent_phylogeny_1_dollo_complexity\n"
    (root / "IndexedModel.lean").write_bytes(verify("model", model,
        "7464f44e41d2d5dcf5f263a1ed248ba6f66513997cdeaa370483ac5fdf6f62bd"))
    shutil.copyfile(Path(__file__).with_name("IndexedLeaves.lean"), root / "IndexedLeaves.lean")


def build(root):
    def run(*args, capture=False):
        print("+", *args, flush=True)
        result = subprocess.run(args, cwd=root, encoding="utf-8",
                                stdout=subprocess.PIPE if capture else None)
        if capture:
            print(result.stdout)
        result.check_returncode()
        return result.stdout

    def guard(path, static=False):
        flags = ["--static-only"] if static else []
        ans = run(sys.executable, "-X", "utf8", "-I", "tools/guard.py", *flags, path, capture=True)
        if json.loads(ans)["verdict"] != "accepted":
            raise RuntimeError(ans)

    guard(STMT, True)
    guard(PROOF, True)
    for pkg in json.loads((root / "lake-manifest.json").read_text())["packages"]:
        dest = ".lake/packages/" + pkg["name"]
        run("git", "init", "-q", dest)
        git = ["git", "-C", dest, "-c", "core.longpaths=true", "-c", "core.autocrlf=false"]
        run(*git, "remote", "add", "origin", pkg["url"])
        run(*git, "fetch", "--quiet", "--depth=1", "--no-tags", "origin", pkg["rev"])
        run(*git, "checkout", "--quiet", "--detach", pkg["rev"])
        if run(*git, "rev-parse", "HEAD", capture=True).strip() != pkg["rev"]:
            raise RuntimeError("Wrong revision for " + dest)
    os.environ["MATHLIB_CACHE_DIR"] = str(root / "cache")
    run("lake", "exe", "cache", "get")
    guard(STMT)
    run("lake", "build", "Statements")
    guard(PROOF)
    folder = ".lake/build/lib/lean/"
    (root / folder / "proofs").mkdir(exist_ok=True)
    lean = ["lake", "env", "lean", "-DautoImplicit=false", "-DrelaxedAutoImplicit=false"]
    run(*lean, "-o", folder + "IndexedModel.olean", "IndexedModel.lean")
    run(*lean, "-o", folder + f"proofs/{PID}.olean", PROOF)
    audit = run(*lean, "IndexedLeaves.lean", capture=True)
    for name in ["sameTrees", "indexedInP"]:
        result = f"'IndexedAudit.{name}' depends on axioms: [propext, Classical.choice, Quot.sound]"
        if result not in " ".join(audit.split()):
            raise RuntimeError("Check the reported axioms for " + name)
    print("Both local audits passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    directory = args.directory.resolve()
    prepare(directory)
    if not args.prepare_only:
        build(directory)
```

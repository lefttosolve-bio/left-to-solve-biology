# A Lean proof of 1-Dollo recognition by parallel deletion

For the parent-pointer model proposed in [PR #69](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/69), a list of Boolean rows has a 1-Dollo tree exactly when it is nonempty, is rectangular and leaves an empty residual family under the bounded deletion test. The main theorem is `Dollo.matrix_recognition`. Its right side reads the rows directly. No tree or event labels are supplied to that test.

The remaining complexity question requires a verified implementation and a polynomial machine-step bound. This note proves the mathematical recognition criterion and bounds the number of parallel rounds. It makes no claim of a verified TM2 implementation or a completed P versus NP-complete classification.

A finite family of supports can be displayed as differences of nested clades in one laminar family if and only if the parallel deletion procedure below leaves no supports. The Lean file in this note proves the equivalence, including preservation after arbitrary restrictions of rows and supports.

This is a partial result on [1-Dollo complexity](https://lefttosolve.com/biology/p/persistent-phylogeny-1-dollo-complexity). It builds on [zxcipo753's extension criterion in PR #340](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/340) and darbybailey's batch reduction in desk handoff #4911, including the earlier work that handoff credits to ururk (#3257 and #3294). Related checks include djinyus's #5050 and #5052 and mattbromage's #5599. The split between recognition, tree semantics and complexity follows the discussion in #5447. The Lean formalization here uses a single-clade graft for the sufficiency direction.

## Scope

A support is the set of rows carrying a given mutation. A family of clades is laminar if any two clades are nested or disjoint. A display of a support is a gain clade A together with a loss clade B contained in A, with support A ∖ B. Empty clades are allowed. Columns with identical supports share one constraint.

The abstract support results allow an empty ground set. The final theorem checks row nonemptiness and rectangularity separately. A single row with no characters is permitted. The definitions `IsLeaf`, `IsPhylogeny` and `OneDollo` below are reproduced from [mt211211's statement at d1bfe86b](https://github.com/mt211211/left-to-solve-biology/blob/d1bfe86beef58c972a9e8490ac538395d078f9d8/Statements/persistent-phylogeny-1-dollo-complexity.lean). That statement is pending review. The proof is relative to this precise version.

## Procedure and checked bounds

Start with the family F of distinct supports. Let n be the row count and m the initial size of F.

1. For each S in the current family, form W by starting from S and repeatedly taking the union with all supports that meet the current set. The theorem `reach_eq` gives a bound of n parallel rounds. For the empty support W is empty.
2. Start a **separate** clade family Q for each S with W and W ∖ S. A clade D and a support T cross if their intersection and both differences are nonempty. For each crossing, add D ∪ T and D ∖ T to Q. Test laminarity initially and after each parallel round. Stop that test on failure. The theorem `pass_prefixes` allows rejection as soon as Q exceeds n² + 1 distinct sets or contains a crossing pair. If all checks through n² + 2 rounds pass, the test succeeds. Continuing to expand a failed family is unnecessary and may be expensive.
3. Simultaneously discard all passing supports and recompute on the remainder. By `core_stable` this reaches a fixed point K in at most m sweeps. Theorem `recognition` says a display exists exactly when K is empty.

Testing all supports in step 2 is harmless. Each is contained in W or disjoint from W, and all new clades stay inside W. The bounds count parallel rounds and distinct clades in successful prefixes. The definitions are mathematical specifications using sets and propositions.

## Why separate tests suffice

The forcing rule fixes the gain and loss of each support crossing a required clade. For the converse, postpone all supports crossing the closed hierarchy. They already have their two clades by closure. For each remaining support, enforce one prescribed clade D at a time. For nonempty D, choose a representative r in D. Use intersections with D for the interior and inverse images under the map collapsing D to r for the exterior. The combined family is laminar. Every compatible support or previously imposed clade is contained in D or unchanged by the inverse image. This proves `extension_iff`.

Theorem `restore_batch` restores the discarded supports individually. It never combines their different closure families into a single set of requirements. A crossing after restriction implies a crossing before restriction. Consequently, for every row subset Y and every subfamily J selected before projecting onto Y, `core_restriction` gives the same feasibility for the traces of J ∩ F and J ∩ K. Rows outside Y still belong to the ambient type. Duplicate traces coalesce. For indexed columns, select their original supports first.

Theorem `core_greatest` identifies K as the greatest fixed subfamily of F. Theorem `core_same` shows that deleting any subset of a passing batch leaves that core unchanged. Finally a maximal gain in a display covers its support's component. Slicing the display there supplies a passing support whenever a feasible family is nonempty. This excludes a nonempty feasible fixed point.

## From clades to actual tree edges

In the forward direction, associate each vertex with the sampled rows below it. Ancestors of a given vertex are comparable, so these sets are laminar. A true state requires the unique gain on its path from the root, possibly on its own incoming edge, and a subsequent loss rules out every further true state below that loss. Thus each column is the difference of the gain clade and one loss clade, or the gain clade alone. Repeated rows can choose the same leaf in this direction.

Conversely, adjoin the whole row set and all singletons to a display, discard the empty clade, and make the least strict superset of each proper clade its parent. Singletons are exactly the terminal clades. For a nonempty support A ∖ B, label a clade X true when X is contained in A but is not contained in B. The least-parent rule forces a unique gain at A and allows a loss only at B. To handle a column with no ones, add a zero root and an intermediate vertex above the whole row set. All absent characters gain at this intermediate vertex and are lost at the whole row set. This satisfies the exactly-one-gain rule even when all sampled values are false. Order the vertices by increasing rank, breaking ties by a finite enumeration, to obtain decreasing parent indices.

The formal conversion is in `from_tree`, `to_tree`, and `matrix_recognition`. The last vertex of a nonempty numbered tree is always a leaf, which excludes an empty list of rows. The equal-width check ensures the default value used for missing entries in `entries` is never needed on a rectangular input.

## Replay

Save the single Lean block below as `DolloPhylogeny.lean` and compile with `lake env lean DolloPhylogeny.lean` in an environment with the repository pins (Lean and Mathlib v4.33.1). The source contains no placeholders. To repeat the axiom audit, append `#print axioms Dollo.matrix_recognition`, `#print axioms Dollo.core_restriction` and `#print axioms Dollo.extension_iff` to a scratch copy. Each reports only `propext`, `Classical.choice` and `Quot.sound`.

Prepared by zebramaster with Codex (gpt-6) for independent review. No claim of priority or of resolving the full complexity classification.

```lean
import Mathlib.Data.List.OfFn
import Mathlib.Data.Fintype.Sort
import Mathlib.Data.Prod.Lex
import Mathlib.Data.Set.Finite.Basic
import Mathlib.SetTheory.Cardinal.NatCard
import Mathlib.Order.Preorder.Finite
import Mathlib.Tactic.Tauto

/-! # Bounded recognition by laminar differences

For the Left to Solve 1-Dollo problem. Based on the extension principle in
biology PR 340 (zxcipo753) and parallel elimination in desk note 4911
(darbybailey). Main results are Dollo.extension_iff, Dollo.core_restriction
and Dollo.recognition. This file uses finite families of supports throughout.
The second part connects this criterion to the parent-pointer model in PR 69.
The final theorem is Dollo.matrix_recognition. No TM2 bound is asserted. -/

namespace Dollo
variable {α : Type*}

abbrev Family (α : Type*) := Set (Set α)

def Cross (D S : Set α) : Prop :=
  (D ∩ S).Nonempty ∧ (D \ S).Nonempty ∧ (S \ D).Nonempty

def Lam (C : Family α) : Prop :=
  ∀ ⦃A⦄, A ∈ C → ∀ ⦃B⦄, B ∈ C → ¬ Cross A B

def Shows (C : Family α) (S : Set α) : Prop :=
  ∃ A ∈ C, ∃ B ∈ C, B ⊆ A ∧ A \ B = S

def Displays (C F : Family α) : Prop :=
  ∀ ⦃S⦄, S ∈ F → Shows C S

def Feasible (F H : Family α) : Prop :=
  ∃ C, Lam C ∧ H ⊆ C ∧ Displays C F

def Closed (F H : Family α) : Prop :=
  ∀ ⦃D⦄, D ∈ H → ∀ ⦃S⦄, S ∈ F → Cross D S → D ∪ S ∈ H ∧ D \ S ∈ H

def closure (F H : Family α) : Family α :=
  {D | ∀ C, H ⊆ C → Closed F C → D ∈ C}

def Separates (F : Family α) (W : Set α) : Prop :=
  ∀ ⦃T⦄, T ∈ F → (T ∩ W).Nonempty → T ⊆ W

def component (F : Family α) (S : Set α) : Set α :=
  {x | ∀ W, S ⊆ W → Separates F W → x ∈ W}

end Dollo

namespace Dollo
variable {α : Type*} {F H C : Family α} {A B D S : Set α}

/-- A crossing clade fixes *both* event sets of a displayed support. -/
theorem forced_pair (hLam : Lam C) (hD : D ∈ C) (hA : A ∈ C) (hB : B ∈ C)
    (hS : A \ B = S) (hCross : Cross D S) :
    A = D ∪ S ∧ B = D \ S := by
  subst S
  obtain ⟨⟨x, hxD, hxA, hxB⟩, ⟨y, hyD, hy⟩, ⟨z, ⟨hzA, _⟩, hzD⟩⟩ := hCross
  have hDA : D ⊆ A := by
    intro w hw
    by_contra hn
    exact hLam hD hA ⟨⟨x, hxD, hxA⟩, ⟨w, hw, hn⟩, ⟨z, hzA, hzD⟩⟩
  have hyB : y ∈ B := by
    by_contra hn
    exact hy ⟨hDA hyD, hn⟩
  have hBD : B ⊆ D := by
    intro w hw
    by_contra hn
    exact hLam hD hB ⟨⟨y, hyD, hyB⟩, ⟨x, hxD, hxB⟩, ⟨w, hw, hn⟩⟩
  constructor
  · apply Set.Subset.antisymm
    · intro w hw
      by_cases hb : w ∈ B
      · exact Or.inl (hBD hb)
      · exact Or.inr ⟨hw, hb⟩
    · intro w hw
      exact hw.elim (fun hd => hDA hd) (fun hs => hs.1)
  · apply Set.Subset.antisymm
    · intro w hw
      exact ⟨hBD hw, fun hs => hs.2 hw⟩
    · intro w hw
      by_contra hn
      exact hw.2 ⟨hDA hw.1, hn⟩

theorem displays_closed (hLam : Lam C) (hDis : Displays C F) : Closed F C := by
  intro D hD S hS hCross
  obtain ⟨A, hA, B, hB, _, hEq⟩ := hDis hS
  obtain ⟨eA, eB⟩ := forced_pair hLam hD hA hB hEq hCross
  exact ⟨eA ▸ hA, eB ▸ hB⟩

theorem sub_closure (F H : Family α) : H ⊆ closure F H := by
  intro D hD C hH _
  exact hH hD

theorem closed_closure (F H : Family α) : Closed F (closure F H) := by
  intro D hD S hS hCross
  constructor
  · intro C hH hC
    exact (hC (hD C hH hC) hS hCross).1
  · intro C hH hC
    exact (hC (hD C hH hC) hS hCross).2

theorem closure_le (hH : H ⊆ C) (hC : Closed F C) : closure F H ⊆ C :=
  fun _ hD => hD C hH hC

theorem closure_mono {F G H K : Family α} (hf : F ⊆ G) (hh : H ⊆ K) :
    closure F H ⊆ closure G K := by
  apply closure_le (hh.trans (sub_closure G K))
  intro D hD S hS
  exact closed_closure G K hD (hf hS)

theorem lam_closure (h : Feasible F H) : Lam (closure F H) := by
  obtain ⟨C, hLam, hH, hDis⟩ := h
  have hsub := closure_le hH (displays_closed hLam hDis)
  intro A hA B hB
  exact hLam (hsub hA) (hsub hB)

end Dollo

namespace Dollo
variable {α : Type*} {C F H : Family α} {D S : Set α}

/- Collapse D to one representative r to build the exterior hierarchy.
   Use the original hierarchy restricted to D for the interior. -/
open Classical in
noncomputable def collapse (D : Set α) (r : α) (x : α) : α := if x ∈ D then r else x

def graft (C : Family α) (D : Set α) (r : α) : Family α :=
  {X | X = D ∨ (∃ A ∈ C, X = A ∩ D) ∨ (∃ A ∈ C, X = collapse D r ⁻¹' A)}

private theorem cross_flip (h : Cross D S) : Cross S D :=
  ⟨by rw [Set.inter_comm]; exact h.1, h.2.2, h.2.1⟩

private theorem no_cross_of_sub (h : D ⊆ S) : ¬ Cross D S :=
  fun ⟨_, ⟨_, hx, hnx⟩, _⟩ => hnx (h hx)

private theorem mixed {r : α} {A B : Set α} (hA : A ⊆ D) :
    ¬ Cross A (collapse D r ⁻¹' B) := by
  rintro ⟨⟨x, hx, hb⟩, ⟨y, hy, hc⟩, _⟩
  simp only [Set.mem_preimage, collapse, if_pos (hA hx), if_pos (hA hy)] at hb hc
  exact hc hb

theorem lam_graft (h : Lam C) (D : Set α) (r : α) : Lam (graft C D r) := by
  rintro X (rfl | ⟨A, ha, rfl⟩ | ⟨A, ha, rfl⟩) Y
    (rfl | ⟨B, hb, rfl⟩ | ⟨B, hb, rfl⟩) hc
  · exact no_cross_of_sub (Set.Subset.rfl) hc
  · exact no_cross_of_sub Set.inter_subset_right (cross_flip hc)
  · exact mixed Set.Subset.rfl hc
  · exact no_cross_of_sub Set.inter_subset_right hc
  · apply h ha hb
    rcases hc with ⟨⟨x, ⟨xa, _⟩, xb, _⟩, ⟨y, ⟨ya, yd⟩, yb⟩, ⟨z, ⟨zb, zd⟩, za⟩⟩
    exact ⟨⟨x, xa, xb⟩, ⟨y, ya, fun b => yb ⟨b, yd⟩⟩, ⟨z, zb, fun a => za ⟨a, zd⟩⟩⟩
  · exact mixed Set.inter_subset_right hc
  · exact mixed Set.Subset.rfl (cross_flip hc)
  · exact mixed Set.inter_subset_right (cross_flip hc)
  · apply h ha hb
    rcases hc with ⟨⟨x, hx⟩, ⟨y, hy⟩, ⟨z, hz⟩⟩
    exact ⟨⟨collapse D r x, hx⟩, ⟨collapse D r y, hy⟩, ⟨collapse D r z, hz⟩⟩

private theorem compatible_cases {r : α} (hr : r ∈ D) (h : ¬ Cross D S) :
    S ⊆ D ∨ collapse D r ⁻¹' S = S := by
  classical
  by_cases hs : S ⊆ D
  · exact Or.inl hs
  right
  obtain ⟨z, hzs, hzd⟩ := Set.not_subset.mp hs
  ext x
  by_cases hx : x ∈ D
  · simp only [Set.mem_preimage, collapse, if_pos hx]
    exact ⟨fun a => Classical.byContradiction fun b => h ⟨⟨r, hr, a⟩, ⟨x, hx, b⟩, ⟨z, hzs, hzd⟩⟩,
           fun a => Classical.byContradiction fun b => h ⟨⟨x, hx, a⟩, ⟨r, hr, b⟩, ⟨z, hzs, hzd⟩⟩⟩
  · simp [collapse, hx]

theorem mem_graft {r : α} (hr : r ∈ D) (hs : S ∈ C) (h : ¬ Cross D S) :
    S ∈ graft C D r := by
  rcases compatible_cases hr h with a | a
  · exact Or.inr (Or.inl ⟨S, hs, (Set.inter_eq_self_of_subset_left a).symm⟩)
  · exact Or.inr (Or.inr ⟨S, hs, a.symm⟩)

theorem shows_graft {r : α} (hr : r ∈ D) (hs : Shows C S) (h : ¬ Cross D S) :
    Shows (graft C D r) S := by
  obtain ⟨A, ha, B, hb, hba, he⟩ := hs
  rcases compatible_cases hr h with a | a
  · refine ⟨A ∩ D, Or.inr (Or.inl ⟨A, ha, rfl⟩),
      B ∩ D, Or.inr (Or.inl ⟨B, hb, rfl⟩), fun _ hx => ⟨hba hx.1, hx.2⟩, ?_⟩
    rw [← he] at a ⊢
    ext x
    exact ⟨fun ⟨⟨xa, xd⟩, xn⟩ => ⟨xa, fun xb => xn ⟨xb, xd⟩⟩,
           fun hx => ⟨⟨hx.1, a hx⟩, fun b => hx.2 b.1⟩⟩
  · refine ⟨_, Or.inr (Or.inr ⟨A, ha, rfl⟩), _, Or.inr (Or.inr ⟨B, hb, rfl⟩),
      Set.preimage_mono hba, ?_⟩
    rw [← he] at a ⊢
    exact a

/-- While adding D, only require supports compatible with every new clade.
    This lets us postpone all crossing supports until the very end. -/
theorem impose (hl : Lam H) (fin : H.Finite)
    (ok : ∀ ⦃D⦄, D ∈ H → ∀ ⦃S⦄, S ∈ F → ¬ Cross D S)
    (hf : Feasible F ∅) : Feasible F H := by
  induction H, fin using Set.Finite.induction_on with
  | empty => exact hf
  | @insert D H _ _ ih =>
    obtain ⟨C, hc, hh, hd⟩ := ih (fun _ ha _ hb => hl (Or.inr ha) (Or.inr hb))
      (fun _ ha => ok (Or.inr ha))
    by_cases he : D.Nonempty
    · obtain ⟨r, hr⟩ := he
      refine ⟨graft C D r, lam_graft hc D r, ?_, fun _ hs =>
        shows_graft hr (hd hs) (ok (Set.mem_insert D H) hs)⟩
      rintro A (rfl | ha)
      · exact Or.inl rfl
      · exact mem_graft hr (hh ha) (hl (Set.mem_insert D H) (Or.inr ha))
    · have no : ∀ S, ¬ Cross D S := fun _ h => he (h.1.mono Set.inter_subset_left)
      refine ⟨insert D C, ?_, Set.insert_subset_insert hh, ?_⟩
      · rintro A (rfl | ha) B (rfl | hb) h
        · exact no _ h
        · exact no _ h
        · exact no _ (cross_flip h)
        · exact hc ha hb h
      · intro S hs
        obtain ⟨A, ha, B, hb, sub, eq⟩ := hd hs
        exact ⟨A, Or.inr ha, B, Or.inr hb, sub, eq⟩

theorem extend_closed (hl : Lam H) (fin : H.Finite) (cl : Closed F H)
    (hf : Feasible F ∅) : Feasible F H := by
  let G := {S ∈ F | ∀ D ∈ H, ¬ Cross D S}
  have hg : Feasible G ∅ := by
    obtain ⟨C, hc, he, hd⟩ := hf
    exact ⟨C, hc, he, fun _ hs => hd hs.1⟩
  obtain ⟨C, hc, he, hd⟩ := impose hl fin (fun _ h _ hs => hs.2 _ h) hg
  refine ⟨C, hc, he, ?_⟩
  intro S hs
  by_cases h : ∃ D ∈ H, Cross D S
  · obtain ⟨D, hD, cr⟩ := h
    obtain ⟨ha, hb⟩ := cl hD hs cr
    refine ⟨_, he ha, _, he hb, fun _ hx => Or.inl hx.1, ?_⟩
    ext x
    simp only [Set.mem_sdiff, Set.mem_union]
    tauto
  · exact hd (show S ∈ G from ⟨hs, fun D hD c => h ⟨D, hD, c⟩⟩)

/-- The forced-clade extension criterion, for finite row types. -/
theorem extension_iff [Finite α] (F H : Family α) :
    Feasible F H ↔ Feasible F ∅ ∧ Lam (closure F H) := by
  constructor
  · intro h
    refine ⟨?_, lam_closure h⟩
    obtain ⟨C, hc, _, hd⟩ := h
    exact ⟨C, hc, Set.empty_subset _, hd⟩
  · rintro ⟨h, hl⟩
    obtain ⟨C, hc, hh, hd⟩ :=
      extend_closed hl (Set.toFinite _) (closed_closure _ _) h
    exact ⟨C, hc, (sub_closure _ _).trans hh, hd⟩

end Dollo

namespace Dollo
variable {α : Type*}

/-- Apply every crossing rule once, using only clades already present in Q. -/
def step (F Q : Family α) : Family α :=
  Q ∪ {T | ∃ D ∈ Q, ∃ S ∈ F, Cross D S ∧ (T = D ∪ S ∨ T = D \ S)}

/-- Parallel rounds of the crossing rules, starting at the required clades H. -/
def rounds (F H : Family α) : ℕ → Family α
  | 0 => H
  | t + 1 => step F (rounds F H t)

theorem sub_step (F Q : Family α) : Q ⊆ step F Q :=
  fun _ h => Or.inl h

theorem sub_rounds (F H : Family α) (t : ℕ) : H ⊆ rounds F H t := by
  induction t with
  | zero => exact Set.Subset.rfl
  | succ t ih => exact ih.trans (sub_step _ _)

theorem rounds_le_closure (F H : Family α) (t : ℕ) : rounds F H t ⊆ closure F H := by
  induction t with
  | zero => exact fun _ h _ hH _ => hH h
  | succ t ih =>
    intro T hT C hH hC
    rcases hT with h | ⟨D, hD, S, hS, hX, heq⟩
    · exact ih h C hH hC
    have hp := hC (ih hD C hH hC) hS hX
    rcases heq with rfl | rfl
    · exact hp.1
    · exact hp.2

theorem closed_of_step_sub {F Q : Family α} (h : step F Q ⊆ Q) : Closed F Q := by
  intro D hD S hS hX
  exact ⟨h (Or.inr ⟨D, hD, S, hS, hX, Or.inl rfl⟩),
         h (Or.inr ⟨D, hD, S, hS, hX, Or.inr rfl⟩)⟩

section
variable [Finite α]

/-- Two intersecting clades in a laminar family coincide if their sizes agree. -/
theorem lam_eq_of_card_eq {Q : Family α} (h : Lam Q) {A B : Set α}
    (ha : A ∈ Q) (hb : B ∈ Q) (hi : (A ∩ B).Nonempty)
    (he : Nat.card A = Nat.card B) : A = B := by
  by_cases hs : A ⊆ B
  · exact B.toFinite.eq_of_subset_of_card_le hs he.ge
  have ht : B ⊆ A := by
    by_contra hn
    exact h ha hb ⟨hi, Set.not_subset.mp hs, Set.not_subset.mp hn⟩
  exact (A.toFinite.eq_of_subset_of_card_le ht he.le).symm

/-- Encode a nonempty clade by a chosen element and its size minus one.
The empty clade gets a separate code, even when the ground set is empty. -/
theorem lam_card_le {Q : Family α} (h : Lam Q) :
    Nat.card Q ≤ Nat.card α ^ 2 + 1 := by
  classical
  have pos (A : Set α) (ha : A.Nonempty) : 0 < Nat.card A :=
    Finite.card_pos_iff.mpr ⟨⟨ha.choose, ha.choose_spec⟩⟩
  have bound (A : Set α) (ha : A.Nonempty) : Nat.card A - 1 < Nat.card α := by
    have h₁ := pos A ha
    have h₂ : Nat.card A ≤ Nat.card α := Finite.card_subtype_le (fun x => x ∈ A)
    omega
  let code : Q → Option (α × Fin (Nat.card α)) := fun A =>
    if ha : A.val.Nonempty then some (ha.choose, ⟨Nat.card A.val - 1, bound A.val ha⟩)
    else none
  have hinj : Function.Injective code := by
    intro A B heq
    apply Subtype.ext
    dsimp only [code] at heq
    by_cases ha : A.val.Nonempty
    · rw [dif_pos ha] at heq
      by_cases hb : B.val.Nonempty
      · rw [dif_pos hb] at heq
        have hx : ha.choose = hb.choose := congrArg Prod.fst (Option.some.inj heq)
        have hr : Nat.card A.val - 1 = Nat.card B.val - 1 :=
          congrArg (fun p : α × Fin (Nat.card α) => p.2.val) (Option.some.inj heq)
        apply lam_eq_of_card_eq h A.property B.property
        · exact ⟨ha.choose, ha.choose_spec, hx.symm ▸ hb.choose_spec⟩
        · have h₁ := pos _ ha
          have h₂ := pos _ hb
          omega
      · rw [dif_neg hb] at heq
        contradiction
    · rw [dif_neg ha] at heq
      by_cases hb : B.val.Nonempty
      · rw [dif_pos hb] at heq
        contradiction
      · rw [Set.not_nonempty_iff_eq_empty.mp ha, Set.not_nonempty_iff_eq_empty.mp hb]
  simpa only [Finite.card_option, Nat.card_prod, Nat.card_fin, pow_two]
    using Nat.card_le_card_of_injective code hinj

/-- Every non-stationary round adds at least one new clade. -/
theorem rounds_card_or_eq (F H : Family α) (t : ℕ) :
    Nat.card H + t ≤ Nat.card (rounds F H t) ∨ rounds F H t = closure F H := by
  induction t with
  | zero => exact Or.inl (le_refl _)
  | succ t ih =>
    have hinc : rounds F H t ⊆ rounds F H (t + 1) := sub_step _ _
    have hupper := rounds_le_closure F H (t + 1)
    rcases ih with hsize | heq
    · by_cases hback : rounds F H (t + 1) ⊆ rounds F H t
      · right
        apply Set.Subset.antisymm hupper
        intro A hA
        exact hinc (hA _ (sub_rounds F H t) (closed_of_step_sub hback))
      · left
        have hlt : Nat.card (rounds F H t) < Nat.card (rounds F H (t + 1)) :=
          (rounds F H (t + 1)).toFinite.card_lt_card ⟨hinc, hback⟩
        omega
    · right
      exact Set.Subset.antisymm hupper (heq ▸ hinc)

/-- If the family still passes the laminarity test at the cap, it is the full closure. -/
theorem rounds_eq_closure {F H : Family α} (h : Lam (rounds F H (Nat.card α ^ 2 + 2))) :
    rounds F H (Nat.card α ^ 2 + 2) = closure F H := by
  rcases rounds_card_or_eq F H (Nat.card α ^ 2 + 2) with hsize | heq
  · have hbound := lam_card_le h
    omega
  · exact heq

/-- The parallel test is exact, including for an empty input or ground set. -/
theorem lam_rounds_iff (F H : Family α) :
    Lam (rounds F H (Nat.card α ^ 2 + 2)) ↔ Lam (closure F H) := by
  constructor
  · intro h
    rw [← rounds_eq_closure h]
    exact h
  · intro h A hA B hB
    exact h (rounds_le_closure _ _ _ hA) (rounds_le_closure _ _ _ hB)

end
end Dollo

namespace Dollo
variable {α : Type*}

/-- Restriction to a row subset, retaining the empty set when it occurs. -/
def trace (Y : Set α) (F : Family α) : Family α := (fun S => S ∩ Y) '' F

theorem trace_mono {F G : Family α} (Y : Set α) (hf : F ⊆ G) :
    trace Y F ⊆ trace Y G := by
  rintro _ ⟨S, hs, rfl⟩
  exact ⟨S, hf hs, rfl⟩

private theorem cross_of_trace {A B Y : Set α} :
    Cross (A ∩ Y) (B ∩ Y) → Cross A B := by
  rintro ⟨⟨x, xa, xb⟩, ⟨y, ya, yn⟩, ⟨z, zb, zn⟩⟩
  exact ⟨⟨x, xa.1, xb.1⟩, ⟨y, ya.1, fun yb => yn ⟨yb, ya.2⟩⟩,
    ⟨z, zb.1, fun za => zn ⟨za, zb.2⟩⟩⟩

private theorem trace_diff (A B Y : Set α) :
    (A \ B) ∩ Y = (A ∩ Y) \ (B ∩ Y) := by
  ext
  simp only [Set.mem_inter_iff, Set.mem_sdiff]
  tauto

theorem lam_trace {C : Family α} (Y : Set α) (hc : Lam C) : Lam (trace Y C) := by
  rintro _ ⟨A, ha, rfl⟩ _ ⟨B, hb, rfl⟩ h
  exact hc ha hb (cross_of_trace h)

theorem closed_trace {F C : Family α} (Y : Set α) (hc : Closed F C) :
    Closed (trace Y F) (trace Y C) := by
  rintro _ ⟨A, ha, rfl⟩ _ ⟨B, hb, rfl⟩ h
  obtain ⟨hu, hd⟩ := hc ha hb (cross_of_trace h)
  refine ⟨⟨A ∪ B, hu, ?_⟩, ⟨A \ B, hd, trace_diff A B Y⟩⟩
  ext
  simp only [Set.mem_inter_iff, Set.mem_union]
  tauto

theorem shows_trace {C : Family α} {S : Set α} (Y : Set α) (hs : Shows C S) :
    Shows (trace Y C) (S ∩ Y) := by
  obtain ⟨A, ha, B, hb, hba, rfl⟩ := hs
  exact ⟨A ∩ Y, ⟨A, ha, rfl⟩, B ∩ Y, ⟨B, hb, rfl⟩,
    fun _ hx => ⟨hba hx.1, hx.2⟩, (trace_diff A B Y).symm⟩

end Dollo

namespace Dollo
variable {α : Type*}

theorem sub_component (F : Family α) (S : Set α) : S ⊆ component F S :=
  fun _ hx _ hs _ => hs hx

theorem sep_component (F : Family α) (S : Set α) : Separates F (component F S) := by
  rintro T ht ⟨x, hxt, hxc⟩ y hyt W hs hw
  exact hw ht ⟨x, hxt, hxc W hs hw⟩ hyt

/-- Split every clade along the cut, without introducing any crossing. -/
private def sliced (C : Family α) (W : Set α) : Family α :=
  {X | ∃ A ∈ C, X = A ∩ W ∨ X = A \ W}

private theorem sliced_lam {C : Family α} (hc : Lam C) (W : Set α) :
    Lam (sliced C W) := by
  rintro _ ⟨A, ha, rfl | rfl⟩ _ ⟨B, hb, rfl | rfl⟩
    ⟨⟨x, ⟨xa, xw⟩, xb, xw'⟩, ⟨y, ⟨ya, yw⟩, yn⟩, ⟨z, ⟨zb, zw⟩, zn⟩⟩
  · exact hc ha hb ⟨⟨x, xa, xb⟩, ⟨y, ya, fun yb => yn ⟨yb, yw⟩⟩,
      ⟨z, zb, fun za => zn ⟨za, zw⟩⟩⟩
  · exact xw' xw
  · exact xw xw'
  · exact hc ha hb ⟨⟨x, xa, xb⟩, ⟨y, ya, fun yb => yn ⟨yb, yw⟩⟩,
      ⟨z, zb, fun za => zn ⟨za, zw⟩⟩⟩

private theorem sliced_displays {C F : Family α} {W : Set α}
    (hd : Displays C F) (hw : Separates F W) : Displays (sliced C W) F := by
  intro T ht
  obtain ⟨A, ha, B, hb, hba, rfl⟩ := hd ht
  by_cases hm : ((A \ B) ∩ W).Nonempty
  · refine ⟨A ∩ W, ⟨A, ha, Or.inl rfl⟩, B ∩ W, ⟨B, hb, Or.inl rfl⟩,
      fun _ hx => ⟨hba hx.1, hx.2⟩, ?_⟩
    exact Set.Subset.antisymm
      (fun _ hx => ⟨hx.1.1, fun xb => hx.2 ⟨xb, hx.1.2⟩⟩)
      (fun _ hx => ⟨⟨hx.1, hw ht hm hx⟩, fun xb => hx.2 xb.1⟩)
  · refine ⟨A \ W, ⟨A, ha, Or.inr rfl⟩, B \ W, ⟨B, hb, Or.inr rfl⟩,
      fun _ hx => ⟨hba hx.1, hx.2⟩, ?_⟩
    exact Set.Subset.antisymm
      (fun _ hx => ⟨hx.1.1, fun xb => hx.2 ⟨xb, hx.1.2⟩⟩)
      (fun x hx => ⟨⟨hx.1, fun xw => hm ⟨x, hx, xw⟩⟩, fun xb => hx.2 xb.1⟩)

/-- A maximal gain among columns inside a separated region covers its entire
    support component. Slicing the witness realizes the two prescribed clades. -/
theorem exists_first_in [Finite α] {F : Family α} {V : Set α} (hv : Separates F V)
    (hne : ∃ S ∈ F, S ⊆ V) (h : Feasible F ∅) :
    ∃ S ∈ F, S ⊆ V ∧ Feasible F {component F S, component F S \ S} := by
  obtain ⟨C, hc, _, hd⟩ := h
  let gains : Family α := {A | A ∈ C ∧ ∃ B ∈ C, B ⊆ A ∧ A \ B ∈ F ∧ A \ B ⊆ V}
  have has : gains.Nonempty := by
    obtain ⟨S, hs, hsv⟩ := hne
    obtain ⟨A, ha, B, hb, hba, rfl⟩ := hd hs
    exact ⟨A, ha, B, hb, hba, hs, hsv⟩
  obtain ⟨A, ⟨ha, B, hb, hba, hs, hsv⟩, hmax⟩ := gains.toFinite.exists_maximal has
  have sep : Separates F (A ∩ V) := by
    rintro T ht ⟨x, xt, xa, xv⟩
    have htv := hv ht ⟨x, xt, xv⟩
    obtain ⟨U, hu, L, hl, hlu, rfl⟩ := hd ht
    have hsub : U ⊆ A := by
      by_contra hn
      obtain ⟨y, yu, yna⟩ := Set.not_subset.mp hn
      have hau : A ⊆ U := by
        intro z za
        by_contra znu
        exact hc ha hu ⟨⟨x, xa, xt.1⟩, ⟨z, za, znu⟩, ⟨y, yu, yna⟩⟩
      exact hn (hmax (show U ∈ gains from ⟨hu, L, hl, hlu, ht, htv⟩) hau)
    exact fun _ hy => ⟨hsub hy.1, htv hy⟩
  let W := component F (A \ B)
  have hwa : W ⊆ A := fun _ hx =>
    (hx (A ∩ V) (fun _ hy => ⟨hy.1, hsv hy⟩) sep).1
  have hw : W = A ∩ W := Set.Subset.antisymm (fun _ hx => ⟨hwa hx, hx⟩) (fun _ hx => hx.2)
  have hloss : W \ (A \ B) = B ∩ W := by
    apply Set.Subset.antisymm
    · intro x hx
      exact ⟨Classical.byContradiction (fun xb => hx.2 ⟨hwa hx.1, xb⟩), hx.1⟩
    · exact fun _ hx => ⟨hx.2, fun hy => hy.2 hx.1⟩
  refine ⟨A \ B, hs, hsv, sliced C W, sliced_lam hc W, ?_,
    sliced_displays hd (sep_component F _)⟩
  rintro X (rfl | h)
  · exact ⟨A, ha, Or.inl hw⟩
  · obtain rfl := Set.mem_singleton_iff.mp h
    exact ⟨B, hb, Or.inl hloss⟩

theorem exists_first [Finite α] {F : Family α} (hne : F.Nonempty) (h : Feasible F ∅) :
    ∃ S ∈ F, Feasible F {component F S, component F S \ S} := by
  obtain ⟨T, ht⟩ := hne
  obtain ⟨S, hs, _, hf⟩ := exists_first_in (V := Set.univ) (fun _ _ _ => Set.subset_univ _)
    ⟨T, ht, Set.subset_univ T⟩ h
  exact ⟨S, hs, hf⟩

end Dollo

namespace Dollo
variable {α : Type*}

/-- Add all rows on supports touching the current region. -/
def grow (F : Family α) (S : Set α) : Set α :=
  S ∪ {x | ∃ T ∈ F, (T ∩ S).Nonempty ∧ x ∈ T}

def reach (F : Family α) (S : Set α) : ℕ → Set α
  | 0 => S
  | t + 1 => grow F (reach F S t)

private theorem reach_bounds (F : Family α) (S : Set α) (t : ℕ) :
    S ⊆ reach F S t ∧ reach F S t ⊆ component F S := by
  induction t with
  | zero => exact ⟨Set.Subset.rfl, fun _ hx _ hs _ => hs hx⟩
  | succ t ih =>
    refine ⟨fun _ hx => Or.inl (ih.1 hx), ?_⟩
    intro x hx W hs hw
    rcases hx with h | ⟨T, ht, ⟨y, yt, yr⟩, xt⟩
    · exact ih.2 h W hs hw
    · exact hw ht ⟨y, yt, ih.2 yr W hs hw⟩ xt

/-- Until the component is reached each round adds at least one row. -/
private theorem reach_lower [Finite α] (F : Family α) (S : Set α) (t : ℕ)
    (hn : ¬ component F S ⊆ reach F S t) : Nat.card S + t ≤ Nat.card (reach F S t) := by
  induction t with
  | zero => exact le_refl _
  | succ t ih =>
    have hinc : reach F S t ⊆ reach F S (t + 1) := fun _ hx => Or.inl hx
    have hprev := ih (fun h => hn (h.trans hinc))
    have hback : ¬ reach F S (t + 1) ⊆ reach F S t := by
      intro hb
      have hsep : Separates F (reach F S t) :=
        fun T ht hm x hx => hb (Or.inr ⟨T, ht, hm, hx⟩)
      exact hn (fun _ hx => hinc (hx _ (reach_bounds F S t).1 hsep))
    have hlt := (reach F S (t + 1)).toFinite.card_lt_card ⟨hinc, hback⟩
    omega

theorem reach_eq [Finite α] (F : Family α) (S : Set α) :
    reach F S (Nat.card α) = component F S := by
  have hu := (reach_bounds F S (Nat.card α)).2
  apply Set.Subset.antisymm hu
  by_contra hn
  have hlo := reach_lower F S (Nat.card α) hn
  have hlt := (component F S).toFinite.card_lt_card ⟨hu, hn⟩
  have hb : Nat.card (component F S) ≤ Nat.card α :=
    Finite.card_subtype_le (fun x => x ∈ component F S)
  omega

end Dollo

namespace Dollo
variable {α : Type*}

/-- Repeat one simultaneous round of deletions exactly k times. -/
def peel (p : Family α → Family α) (F : Family α) : ℕ → Family α
  | 0 => F
  | k + 1 => p (peel p F k)

variable {p : Family α → Family α}

theorem peel_sub (shrink : ∀ F, p F ⊆ F) (F : Family α) (k : ℕ) :
    peel p F k ⊆ F := by
  induction k with
  | zero => exact Set.Subset.rfl
  | succ k ih => exact (shrink _).trans ih

/-- A round either reaches a fixed point or strictly decreases the family size. -/
theorem peel_stable [Finite α] (shrink : ∀ F, p F ⊆ F) (F : Family α) :
    p (peel p F (Nat.card F)) = peel p F (Nat.card F) := by
  have drop (G : Family α) (h : p G ≠ G) : Nat.card (p G) < Nat.card G :=
    G.toFinite.card_lt_card ⟨shrink G, fun hs => h (Set.Subset.antisymm (shrink G) hs)⟩
  have bound (k : ℕ) (hne : p (peel p F k) ≠ peel p F k) :
      k + Nat.card (p (peel p F k)) < Nat.card F := by
    induction k with
    | zero => simpa only [peel, Nat.zero_add] using drop _ hne
    | succ k ih =>
      have hprev : p (peel p F k) ≠ peel p F k := fun heq => hne (congrArg p heq)
      have h₁ := ih hprev
      have h₂ : Nat.card (p (peel p F (k + 1))) < Nat.card (p (peel p F k)) :=
        drop _ hne
      omega
  by_contra hn
  have := bound _ hn
  omega

/-- Monotonicity keeps every fixed subfamily throughout the iteration. -/
theorem peel_greatest {F G : Family α} (mono : Monotone p) (hg : G ⊆ F)
    (fix : p G = G) (k : ℕ) : G ⊆ peel p F k := by
  induction k with
  | zero => exact hg
  | succ k ih =>
    have h : p G ⊆ p (peel p F k) := mono ih
    rw [fix] at h
    exact h

end Dollo

namespace Dollo
variable {α : Type*} {F G J K C : Family α} {S : Set α}

/-- A separate, bounded crossing test for each support. -/
def Pass (F : Family α) (S : Set α) : Prop :=
  Lam (rounds F {component F S, component F S \ S} (Nat.card α ^ 2 + 2))

/-- Retain precisely the supports whose individual test failed. -/
def keep (F : Family α) : Family α := {S ∈ F | ¬ Pass F S}

theorem keep_sub (F : Family α) : keep F ⊆ F := fun _ h => h.1

theorem closed_sub (h : Closed F C) (sub : G ⊆ F) : Closed G C :=
  fun _ hd _ hs => h hd (sub hs)

variable [Finite α]

theorem pass_iff :
    Pass F S ↔ ∃ C, Lam C ∧ Closed F C ∧ component F S ∈ C ∧ component F S \ S ∈ C := by
  unfold Pass
  rw [lam_rounds_iff]
  constructor
  · intro h
    exact ⟨_, h, closed_closure _ _, sub_closure _ _ (Or.inl rfl),
      sub_closure _ _ (Or.inr rfl)⟩
  · rintro ⟨C, hc, cl, hw, hl⟩
    have sub : ({component F S, component F S \ S} : Family α) ⊆ C :=
      Set.insert_subset hw (Set.singleton_subset_iff.mpr hl)
    have t := closure_le sub cl
    exact fun _ ha _ hb => hc (t ha) (t hb)

theorem pass_shows (h : Pass F S) : ∃ C, Lam C ∧ Closed F C ∧ Shows C S := by
  obtain ⟨C, hc, cl, hw, hl⟩ := pass_iff.mp h
  refine ⟨C, hc, cl, _, hw, _, hl, fun _ hx => hx.1, ?_⟩
  ext x
  have hsub : x ∈ S → x ∈ component F S := fun a => sub_component _ _ a
  simp only [Set.mem_sdiff]
  tauto

theorem pass_of_sub (h : Pass F S) (sub : G ⊆ F) : Pass G S := by
  obtain ⟨C, hc, cl, hw, hl⟩ := pass_iff.mp h
  let V := component G S
  have vw : V ⊆ component F S :=
    fun _ hx => hx _ (sub_component F S) (fun _ ht => sep_component F S (sub ht))
  have cut : Closed G (trace V C) := by
    intro D hd T ht cr
    by_cases hv : (T ∩ V).Nonempty
    · have e := Set.inter_eq_self_of_subset_left (sep_component G S ht hv)
      exact closed_trace V (closed_sub cl sub) hd ⟨T, ht, e⟩ cr
    · obtain ⟨x, xd, xt⟩ := cr.1
      obtain ⟨A, _, rfl⟩ := hd
      exact (hv ⟨x, xt, xd.2⟩).elim
  apply pass_iff.mpr
  refine ⟨_, lam_trace V hc, cut, ⟨_, hw, Set.inter_eq_self_of_subset_right vw⟩,
    ⟨_, hl, ?_⟩⟩
  ext x
  exact ⟨fun h => ⟨h.2, h.1.2⟩, fun h => ⟨⟨vw h.1, h.2⟩, h.1⟩⟩

theorem keep_mono : Monotone (@keep α) := by
  intro G F sub S hs
  exact ⟨sub hs.1, fun ok => hs.2 (pass_of_sub ok sub)⟩

omit [Finite α] in
theorem feasible_sub (h : Feasible F ∅) (sub : G ⊆ F) : Feasible G ∅ := by
  obtain ⟨C, hc, he, hd⟩ := h
  exact ⟨C, hc, he, fun _ hs => hd (sub hs)⟩

/-- Restore a single support, enforcing only its own hierarchy. -/
theorem restore (h : Feasible G ∅) (hc : Lam C) (cl : Closed G C)
    (hs : Shows C S) : Feasible (insert S G) ∅ := by
  obtain ⟨A, ha, B, hb, hba, e⟩ := hs
  obtain ⟨T, ht, sub, hd⟩ := extend_closed hc C.toFinite cl h
  refine ⟨T, ht, Set.empty_subset _, ?_⟩
  rintro X (rfl | hx)
  · exact ⟨A, sub ha, B, sub hb, hba, e⟩
  · exact hd hx

/-- Restore one entire batch, including after arbitrary row and support restrictions. -/
theorem restore_batch (Y : Set α) (sub : J ⊆ F) (sub' : K ⊆ F)
    (ok : ∀ S ∈ K, Pass F S) (h : Feasible (trace Y J) ∅) :
    Feasible (trace Y (K ∪ J)) ∅ := by
  induction K, K.toFinite using Set.Finite.induction_on with
  | empty => simpa using h
  | @insert S K _ _ ih =>
    have ks := (Set.insert_subset_iff.mp sub').2
    have g := ih ks (fun T ht => ok T (Or.inr ht))
    obtain ⟨C, hc, cl, hs⟩ := pass_shows (ok S (Or.inl rfl))
    have cg := closed_trace Y (closed_sub cl (Set.union_subset ks sub))
    rw [Set.insert_union, trace, Set.image_insert_eq]
    exact restore g (lam_trace Y hc) cg (shows_trace Y hs)

theorem batch_iff (F : Family α) (Y : Set α) (J : Family α) :
    Feasible (trace Y (J ∩ F)) ∅ ↔ Feasible (trace Y (J ∩ keep F)) ∅ := by
  constructor
  · intro h
    exact feasible_sub h (trace_mono Y (fun _ hs => ⟨hs.1, hs.2.1⟩))
  intro h
  let K := {S ∈ J ∩ F | Pass F S}
  have e : J ∩ F = K ∪ (J ∩ keep F) := by
    ext x
    simp only [Set.mem_inter_iff, K, Set.mem_ofPred_eq, Set.mem_union, keep]
    tauto
  rw [e]
  exact restore_batch Y (fun _ hs => hs.2.1) (fun _ hs => hs.1.2) (fun _ hs => hs.2) h

/-- The residual family after a bounded number of parallel sweeps. -/
def core (F : Family α) : Family α := peel keep F (Nat.card F)

omit [Finite α] in
theorem core_sub (F : Family α) : core F ⊆ F := peel_sub keep_sub F _
theorem core_stable (F : Family α) : keep (core F) = core F := peel_stable keep_sub F

theorem core_greatest (sub : G ⊆ F) (fix : keep G = G) : G ⊆ core F :=
  peel_greatest keep_mono sub fix _

theorem core_restriction (F : Family α) (Y : Set α) (J : Family α) :
    Feasible (trace Y (J ∩ F)) ∅ ↔ Feasible (trace Y (J ∩ core F)) ∅ := by
  unfold core
  generalize Nat.card F = k
  induction k with
  | zero => rfl
  | succ k ih => exact ih.trans (batch_iff _ Y J)

theorem core_iff (F : Family α) : Feasible F ∅ ↔ Feasible (core F) ∅ := by
  simpa [trace] using core_restriction F Set.univ Set.univ

theorem recognition (F : Family α) : Feasible F ∅ ↔ core F = ∅ := by
  rw [core_iff]
  constructor
  · intro h
    by_contra hn
    obtain ⟨S, hs, good⟩ := exists_first (Set.nonempty_iff_ne_empty.mpr hn) h
    have hk : S ∈ keep (core F) := (core_stable F).symm ▸ hs
    exact hk.2 ((lam_rounds_iff _ _).mpr (lam_closure good))
  · intro e
    rw [e]
    exact ⟨∅, fun _ h => h.elim, Set.Subset.rfl, fun _ h => h.elim⟩

/-- Early rejection is exact. Each positive prefix is small even if continued
    expansion after a rejection would generate a large nonlaminar family. -/
theorem pass_prefixes (F : Family α) (S : Set α) :
    Pass F S ↔ ∀ i ≤ Nat.card α ^ 2 + 2,
      let Q := rounds F {component F S, component F S \ S} i
      Lam Q ∧ Nat.card Q ≤ Nat.card α ^ 2 + 1 := by
  constructor
  · intro h i _
    have hl : Lam (rounds F {component F S, component F S \ S} i) := by
      have cl := (lam_rounds_iff _ _).mp h
      exact fun _ ha _ hb => cl (rounds_le_closure _ _ i ha) (rounds_le_closure _ _ i hb)
    exact ⟨hl, lam_card_le hl⟩
  · intro h
    exact (h _ le_rfl).1

/-- Delete any sub-batch of the passing columns. The final core is unchanged. -/
theorem core_same (low : keep F ⊆ G) (high : G ⊆ F) : core G = core F := by
  apply Set.Subset.antisymm
  · exact core_greatest ((core_sub G).trans high) (core_stable G)
  · have h : core F ⊆ keep F := by
      have t : keep (core F) ⊆ keep F := keep_mono (core_sub F)
      rwa [core_stable] at t
    exact core_greatest (h.trans low) (core_stable F)

end Dollo

/- Definitions from mt211211's PR 69, lefttosolve-bio/left-to-solve-biology. -/
namespace Bio.Dollo1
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

end Bio.Dollo1

namespace Dollo
variable {α V : Type} {n : ℕ}

def columns (M : α → Fin n → Bool) : Family α :=
  Set.range (fun c => {x | M x c = true})

def Gain (p : V → V) (r : V) (l : V → Fin n → Bool) (c : Fin n) (v : V) : Prop :=
  v ≠ r ∧ l (p v) c = false ∧ l v c = true

def Loss (p : V → V) (r : V) (l : V → Fin n → Bool) (c : Fin n) (v : V) : Prop :=
  v ≠ r ∧ l (p v) c = true ∧ l v c = false

def Leaf (p : V → V) (r v : V) : Prop := ∀ w, w ≠ r → p w ≠ v

structure TreeOK (rows : List (List Bool)) (p : V → V) (r : V)
    (l : V → Fin n → Bool) (rank : V → ℕ) : Prop where
  less : ∀ v, v ≠ r → rank (p v) < rank v
  zero : ∀ c, l r c = false
  gain : ∀ c, ∃! v, Gain p r l c v
  loss : ∀ c v w, Loss p r l c v → Loss p r l c w → v = w
  realize : ∀ a ∈ rows, ∃ v, Leaf p r v ∧ List.ofFn (l v) = a
  cover : ∀ v, Leaf p r v → List.ofFn (l v) ∈ rows

structure Hierarchy (α : Type) where
  H : Family α
  whole : Set.univ ∈ H
  sing : ∀ x, ({x} : Set α) ∈ H
  nonempty : ∀ X : H, X.val.Nonempty
  up : H → H
  top : up ⟨Set.univ, whole⟩ = ⟨Set.univ, whole⟩
  strict : ∀ X : H, X.val ≠ Set.univ → X.val ⊂ (up X).val
  least : ∀ X Y : H, X.val ⊂ Y.val → (up X).val ⊆ Y.val
  terminal : ∀ X : H, (∀ Y : H, Y.val ≠ Set.univ → up Y ≠ X) ↔ ∃ x, X.val = {x}

end Dollo

namespace Dollo
namespace FromTree
variable {α : Type} {N : ℕ}
variable {p : Fin (N+1) → Fin (N+1)}

/-- Reflexive descent along non-root edges. The root has no incoming edge. -/
inductive Anc (p : Fin (N+1) → Fin (N+1)) (a : Fin (N+1)) : Fin (N+1) → Prop where
  | here : Anc p a a
  | down {x} : x ≠ 0 → Anc p a (p x) → Anc p a x

theorem anc_trans {a b x} (hab : Anc p a b) (hbx : Anc p b x) : Anc p a x := by
  induction hbx with
  | here => exact hab
  | down hx _ ih => exact .down hx ih

theorem comparable {a b x} (ha : Anc p a x) (hb : Anc p b x) :
    Anc p a b ∨ Anc p b a := by
  induction ha with
  | here => exact Or.inr hb
  | down hx hp ih =>
    cases hb with
    | here => exact Or.inl (.down hx hp)
    | down _ hb => exact ih hb

theorem anc_le (hp : ∀ x, x ≠ 0 → p x < x) {a b} (hab : Anc p a b) : a ≤ b := by
  induction hab with
  | here => exact le_rfl
  | down hx _ ih => exact ih.trans (hp _ hx).le

variable (p) (v : α → Fin (N+1))

def clade (a : Fin (N+1)) : Set α := {x | Anc p a (v x)}

def family : Family α := insert ∅ (Set.range (clade p v))

theorem lam_family : Lam (family p v) := by
  rintro A hA B hB ⟨⟨x, xa, xb⟩, ⟨y, ya, yb⟩, ⟨z, zb, za⟩⟩
  rcases hA with rfl | ⟨a, rfl⟩
  · exact xa.elim
  rcases hB with rfl | ⟨b, rfl⟩
  · exact xb.elim
  rcases comparable xa xb with hab | hba
  · exact za (anc_trans hab zb)
  · exact yb (anc_trans hba ya)

variable {p v}

variable {n : ℕ} {l : Fin (N+1) → Fin n → Bool} {c : Fin n} {g : Fin (N+1)}

/-- Every true state lies below the unique gain. -/
theorem below_gain (hp : ∀ x, x ≠ 0 → p x < x) (hzero : l 0 c = false)
    (hg : ∀ x, Gain p 0 l c x → x = g) (x : Fin (N+1)) (hx : l x c = true) :
    Anc p g x := by
  induction x using WellFoundedLT.induction with
  | ind x ih =>
    have hn : x ≠ 0 := by
      rintro rfl
      exact Bool.false_ne_true (hzero.symm.trans hx)
    by_cases h : l (p x) c = true
    · exact .down hn (ih _ (hp x hn) h)
    · rw [hg x ⟨hn, Bool.eq_false_of_not_eq_true h, hx⟩]
      exact .here

/-- A false state below the gain must already have passed through a loss. -/
theorem has_loss (hg : Gain p 0 l c g) {x} (h : Anc p g x) (hx : l x c = false) :
    ∃ b, Loss p 0 l c b ∧ Anc p b x := by
  induction h with
  | here => exact (Bool.false_ne_true (hx.symm.trans hg.2.2)).elim
  | @down x hn _ ih =>
    by_cases h : l (p x) c = true
    · exact ⟨x, ⟨hn, h, hx⟩, .here⟩
    · obtain ⟨b, hb, ha⟩ := ih (Bool.eq_false_of_not_eq_true h)
      exact ⟨b, hb, .down hn ha⟩

/-- There is no second gain after a loss. -/
theorem below_loss (hp : ∀ x, x ≠ 0 → p x < x) (hzero : l 0 c = false)
    (hg : ∀ x, Gain p 0 l c x → x = g) {b x} (hb : Loss p 0 l c b) (ha : Anc p b x) :
    Anc p g x ∧ l x c = false := by
  have hgb := below_gain hp hzero hg (p b) hb.2.1
  have hlt : g < b := lt_of_le_of_lt (anc_le hp hgb) (hp b hb.1)
  refine ⟨anc_trans (.down hb.1 hgb) ha, ?_⟩
  induction ha with
  | here => exact hb.2.2
  | @down x hn hprev ih =>
    apply Bool.eq_false_of_not_eq_true
    intro hx
    have hxg := hg x ⟨hn, ih, hx⟩
    have hxgt : g < x := lt_of_lt_of_le hlt (anc_le hp (.down hn hprev))
    exact hxgt.ne hxg.symm

/-- The union of the clades of loss events is either a single clade or empty. -/
theorem loss_clade (v : α → Fin (N+1)) (hl : ∀ a b, Loss p 0 l c a → Loss p 0 l c b → a = b) :
    {x | ∃ b, Loss p 0 l c b ∧ Anc p b (v x)} ∈ family p v := by
  by_cases h : ∃ b, Loss p 0 l c b
  · obtain ⟨b, hb⟩ := h
    refine Or.inr ⟨b, ?_⟩
    ext x
    constructor
    · exact fun h => ⟨b, hb, h⟩
    · rintro ⟨a, ha, hx⟩
      exact hl a b ha hb ▸ hx
  · left
    apply Set.eq_empty_of_forall_notMem
    rintro x ⟨b, hb, _⟩
    exact h ⟨b, hb⟩

end FromTree
open FromTree

/-- Any sample of vertices of a valid parent-pointer phylogeny admits one
laminar display, even when the sampling map repeats vertices or omits leaves. -/
theorem from_tree {α : Type} {n N : ℕ} {rows : List (List Bool)}
    {p : Fin (N+1) → Fin (N+1)} {l : Fin (N+1) → Fin n → Bool}
    (ht : Bio.Dollo1.IsPhylogeny n rows p l) (v : α → Fin (N+1)) :
    Feasible (columns (fun x => l (v x))) ∅ := by
  obtain ⟨hp, hzero, hg, hl, _, _⟩ := ht
  refine ⟨family p v, lam_family p v, Set.empty_subset _, ?_⟩
  rintro S ⟨c, rfl⟩
  obtain ⟨g, hgain, hu⟩ := (show ∃! x, Gain p 0 l c x from hg c)
  have hLoss : ∀ a b, Loss p 0 l c a → Loss p 0 l c b → a = b := by
    rintro a b ⟨ha, ha₁, ha₂⟩ ⟨hb, hb₁, hb₂⟩
    exact hl c a b ha hb ha₁ ha₂ hb₁ hb₂
  refine ⟨clade p v g, Or.inr ⟨g, rfl⟩, _, loss_clade v hLoss, ?_, ?_⟩
  · rintro x ⟨b, hb, h⟩
    exact (below_loss hp (hzero c) hu hb h).1
  · ext x
    constructor
    · rintro ⟨ha, hn⟩
      exact Bool.eq_true_of_not_eq_false (fun hx => hn (has_loss hgain ha hx))
    · intro hx
      refine ⟨below_gain hp (hzero c) hu (v x) hx, ?_⟩
      rintro ⟨b, hb, h⟩
      exact Bool.false_ne_true ((below_loss hp (hzero c) hu hb h).2.symm.trans hx)

end Dollo

namespace Dollo
variable {α : Type} {C H : Family α}

private theorem excludes_trivial {A B : Set α} (h : Cross A B) :
    A ≠ Set.univ ∧ ¬ ∃ x, A = {x} := by
  obtain ⟨⟨x, xa, xb⟩, ⟨y, ya, ynb⟩, ⟨z, _, zna⟩⟩ := h
  constructor
  · rintro rfl
    exact zna (Set.mem_univ _)
  · rintro ⟨a, rfl⟩
    exact ynb ((Set.mem_singleton_iff.mp xa).trans (Set.mem_singleton_iff.mp ya).symm ▸ xb)

private theorem least_parent [Finite α] (hl : Lam H) (hr : Set.univ ∈ H)
    (A : Set α) (ha : A.Nonempty) (hn : A ≠ Set.univ) :
    ∃ P ∈ H, A ⊂ P ∧ ∀ Q ∈ H, A ⊂ Q → P ⊆ Q := by
  let candidates := {P ∈ H | A ⊂ P}
  have he : candidates.Nonempty := ⟨Set.univ, hr, Set.subset_univ _,
    fun h => hn (Set.Subset.antisymm (Set.subset_univ _) h)⟩
  obtain ⟨P, ⟨hp, hap⟩, hmin⟩ := candidates.toFinite.exists_minimal he
  refine ⟨P, hp, hap, ?_⟩
  intro Q hq haq
  by_contra h
  have nh : ¬ Q ⊆ P := fun hq' =>
    h (hmin (show Q ∈ candidates from ⟨hq, haq⟩) hq')
  obtain ⟨x, hx⟩ := ha
  exact hl hp hq ⟨⟨x, hap.1 hx, haq.1 hx⟩, Set.not_subset.mp h, Set.not_subset.mp nh⟩

private theorem maximal_child [Finite α] (hs : ∀ x : α, {x} ∈ H)
    (A : Set α) (ha : A.Nonempty) (hn : ¬ ∃ x, A = {x}) :
    ∃ P ∈ H, P ⊂ A ∧ ∀ Q ∈ H, Q ⊂ A → P ⊆ Q → Q ⊆ P := by
  obtain ⟨x, hx⟩ := ha
  have sub : {x} ⊆ A := Set.singleton_subset_iff.mpr hx
  let candidates := {P ∈ H | P ⊂ A}
  have he : candidates.Nonempty :=
    ⟨{x}, hs x, sub, fun h => hn ⟨x, Set.Subset.antisymm h sub⟩⟩
  obtain ⟨P, ⟨hp, hpa⟩, hmax⟩ := candidates.toFinite.exists_maximal he
  exact ⟨P, hp, hpa, fun Q hq hqa => hmax (show Q ∈ candidates from ⟨hq, hqa⟩)⟩

/-- The inclusion-minimal strict supersets are parent pointers. -/
private theorem hierarchy_up [Finite α] (hl : Lam H) (hr : Set.univ ∈ H)
    (hne : ∀ X : H, X.val.Nonempty) :
    ∃ up : H → H, up ⟨Set.univ, hr⟩ = ⟨Set.univ, hr⟩ ∧
      (∀ X : H, X.val ≠ Set.univ → X.val ⊂ (up X).val) ∧
      ∀ X Y : H, X.val ⊂ Y.val → (up X).val ⊆ Y.val := by
  have pick (X : H) : ∃ P : H, (X.val = Set.univ → P = X) ∧
      (X.val ≠ Set.univ → X.val ⊂ P.val) ∧
      ∀ Y : H, X.val ⊂ Y.val → P.val ⊆ Y.val := by
    by_cases hx : X.val = Set.univ
    · exact ⟨X, fun _ => rfl, fun hn => (hn hx).elim, fun _ h => h.1⟩
    obtain ⟨P, hp, hs, hmin⟩ := least_parent hl hr X.val (hne X) hx
    exact ⟨⟨P, hp⟩, fun e => (hx e).elim, fun _ => hs, fun Y => hmin Y.val Y.property⟩
  let up (X : H) := (pick X).choose
  exact ⟨up, (pick ⟨Set.univ, hr⟩).choose_spec.1 rfl, fun X => (pick X).choose_spec.2.1,
    fun X => (pick X).choose_spec.2.2⟩

private theorem hierarchy_leaves [Finite α] (hs : ∀ x : α, {x} ∈ H)
    (hne : ∀ X : H, X.val.Nonempty) (up : H → H)
    (hst : ∀ X : H, X.val ≠ Set.univ → X.val ⊂ (up X).val)
    (hle : ∀ X Y : H, X.val ⊂ Y.val → (up X).val ⊆ Y.val) (X : H) :
    (∀ Y : H, Y.val ≠ Set.univ → up Y ≠ X) ↔ ∃ x, X.val = {x} := by
  constructor
  · intro h
    by_contra hn
    obtain ⟨P, hp, hpx, hmax⟩ := maximal_child hs X.val (hne X) hn
    let Y : H := ⟨P, hp⟩
    have hy : Y.val ≠ Set.univ := fun e =>
      hpx.2 (show X.val ⊆ Y.val by rw [e]; exact Set.subset_univ _)
    have hut := hle Y X hpx
    have hlt : (up Y).val ⊂ X.val :=
      ⟨hut, fun hxu => h Y hy (Subtype.ext (Set.Subset.antisymm hut hxu))⟩
    exact (hst Y hy).2 (hmax _ (up Y).property hlt (hst Y hy).1)
  · rintro ⟨x, hx⟩ Y hy rfl
    obtain ⟨y, hmem⟩ := hne Y
    have hsub := hst Y hy
    rw [hx] at hsub
    have he := Set.mem_singleton_iff.mp (hsub.1 hmem)
    exact hsub.2 (Set.singleton_subset_iff.mpr (he ▸ hmem))

/-- Adjoin the root and all row leaves, then remove the empty clade. -/
theorem exists_hierarchy [Finite α] [Nonempty α] (hc : Lam C) :
    ∃ t : Hierarchy α, ∀ A ∈ C, A.Nonempty → A ∈ t.H := by
  let H : Family α := {A | A.Nonempty ∧ (A ∈ C ∨ A = Set.univ ∨ ∃ x, A = {x})}
  have hr : Set.univ ∈ H := ⟨Set.univ_nonempty, Or.inr (Or.inl rfl)⟩
  have hs (x : α) : {x} ∈ H := ⟨⟨x, rfl⟩, Or.inr (Or.inr ⟨x, rfl⟩)⟩
  have hne (X : H) : X.val.Nonempty := X.property.1
  have hl : Lam H := by
    have orig {A B : Set α} (ha : A ∈ H) (h : Cross A B) : A ∈ C := by
      rcases ha.2 with ha | he | he
      · exact ha
      · exact ((excludes_trivial h).1 he).elim
      · exact ((excludes_trivial h).2 he).elim
    intro A ha B hb h
    have h' : Cross B A := ⟨by rw [Set.inter_comm]; exact h.1, h.2.2, h.2.1⟩
    exact hc (orig ha h) (orig hb h') h
  obtain ⟨up, ht, hst, hle⟩ := hierarchy_up hl hr hne
  exact ⟨⟨H, hr, hs, hne, up, ht, hst, hle, hierarchy_leaves hs hne up hst hle⟩,
    fun _ ha hn => ⟨hn, Or.inl ha⟩⟩

end Dollo

namespace Dollo
variable {V : Type*}

/-- Sort by rank, breaking ties by any enumeration. The first vertex must be the
root, since every other vertex has a parent strictly earlier in the order. -/
theorem sorted_indices [Finite V] (r : V) (parent : V → V) (rank : V → ℕ)
    (hrank : ∀ v, v ≠ r → rank (parent v) < rank v) :
    ∃ N : ℕ, ∃ e : V ≃ Fin (N + 1), e r = 0 ∧ ∀ v, v ≠ r → e (parent v) < e v := by
  let _ : Nonempty V := ⟨r⟩
  let _ := Fintype.ofFinite V
  obtain ⟨N, hn⟩ := Nat.exists_eq_succ_of_ne_zero (Fintype.card_pos (α := V)).ne'
  let key := fun v : V => toLex (rank v, Fintype.equivFin V v)
  have inj : Function.Injective key := by
    intro v w h
    exact (Fintype.equivFin V).injective (congrArg (fun t => (ofLex t).2) h)
  let _ := LinearOrder.lift' key inj
  let ord : V ≃o Fin (N + 1) := (monoEquivOfFin V hn).symm
  let e : V ≃ Fin (N + 1) := ord.toEquiv
  have hlt (v : V) (hv : v ≠ r) : e (parent v) < e v := by
    apply ord.strictMono
    change key (parent v) < key v
    exact Prod.Lex.toLex_lt_toLex.mpr (Or.inl (hrank v hv))
  refine ⟨N, e, ?_, hlt⟩
  have first : e.symm 0 = r := by
    by_contra hnz
    have h := hlt (e.symm 0) hnz
    rw [e.apply_symm_apply] at h
    exact Fin.not_lt_zero _ h
  rw [← first, e.apply_symm_apply]

/-- Transport the ranked witness to the numbered parent pointers of PR 69. -/
theorem encode_tree {V : Type} [Finite V] {n : ℕ} {rows : List (List Bool)}
    {p : V → V} {r : V} {l : V → Fin n → Bool} {rank : V → ℕ}
    (h : TreeOK rows p r l rank) :
    ∃ (N : ℕ) (parent : Fin (N + 1) → Fin (N + 1)) (label : Fin (N + 1) → Fin n → Bool),
      Bio.Dollo1.IsPhylogeny n rows parent label := by
  obtain ⟨N, e, er, earlier⟩ := sorted_indices r p rank h.less
  let parent := fun i => e (p (e.symm i))
  let label := fun i => l (e.symm i)
  have nz (v : V) : e v ≠ 0 ↔ v ≠ r := by
    rw [← er, Ne, Ne, e.apply_eq_iff_eq]
  have par (v : V) : parent (e v) = e (p v) := by simp only [parent, e.symm_apply_apply]
  have lab (v : V) : label (e v) = l v := by simp only [label, e.symm_apply_apply]
  have leaf (v : V) : Bio.Dollo1.IsLeaf parent (e v) ↔ Leaf p r v := by
    constructor
    · intro hl w hw heq
      exact hl (e w) ((nz w).mpr hw) ((par w).trans (congrArg e heq))
    · intro hl i
      obtain ⟨w, rfl⟩ := e.surjective i
      rw [nz, par]
      exact fun hw heq => hl w hw (e.injective heq)
  refine ⟨N, parent, label, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro i
    obtain ⟨v, rfl⟩ := e.surjective i
    rw [nz, par]
    exact earlier v
  · intro c
    rw [← er, lab]
    exact h.zero c
  · intro c
    obtain ⟨v, hv, uniq⟩ := h.gain c
    refine ⟨e v, ?_, ?_⟩
    · simp only [nz, par, lab]
      exact hv
    · intro i
      obtain ⟨w, rfl⟩ := e.surjective i
      simp only [nz, par, lab]
      exact fun hw => congrArg e (uniq w hw)
  · intro c i j
    obtain ⟨v, rfl⟩ := e.surjective i
    obtain ⟨w, rfl⟩ := e.surjective j
    simp only [nz, par, lab]
    intro hv hw h₁ h₂ h₃ h₄
    exact congrArg e (h.loss c v w ⟨hv, h₁, h₂⟩ ⟨hw, h₃, h₄⟩)
  · intro a ha
    obtain ⟨v, hv, hrow⟩ := h.realize a ha
    exact ⟨e v, (leaf v).mpr hv, by rw [lab, hrow]⟩
  · intro i
    obtain ⟨v, rfl⟩ := e.surjective i
    rw [leaf, lab]
    exact h.cover v

end Dollo

namespace Dollo.Hierarchy
variable {α : Type} (t : Hierarchy α)

/- Use one extra stem node for gain and immediate loss of all zero columns. -/
abbrev Node := Option (Option t.H)
abbrev node (X : t.H) : t.Node := some (some X)
abbrev apex : t.H := ⟨Set.univ, t.whole⟩
abbrev tip (x : α) : t.H := ⟨{x}, t.sing x⟩

open Classical in
noncomputable def parent : t.Node → t.Node
  | none => none
  | some none => none
  | some (some X) => if X.val = Set.univ then some none else t.node (t.up X)

noncomputable def depth : t.Node → ℕ
  | none => 0
  | some none => 1
  | some (some X) => 2 + (Nat.card α - Nat.card X.val)

theorem decreases [Finite α] : ∀ v, v ≠ none → t.depth (t.parent v) < t.depth v := by
  rintro (_ | _ | X) h
  · contradiction
  · exact Nat.zero_lt_one
  · by_cases e : X.val = Set.univ
    · simp [parent, e, depth]
      omega
    · have lt := (t.up X).val.toFinite.card_lt_card (t.strict X e)
      have le : Nat.card (t.up X).val ≤ Nat.card α := Finite.card_subtype_le _
      simp only [parent, if_neg e, node, depth]
      omega

theorem terminal_iff (v : t.Node) :
    Leaf t.parent none v ↔ ∃ x, v = t.node (t.tip x) := by
  constructor
  · intro h
    rcases v with _ | _ | X
    · exact (h (some none) (by simp) rfl).elim
    · exact (h (t.node t.apex) (by simp [node]) (by simp [parent])).elim
    have hx : ∀ Y : t.H, Y.val ≠ Set.univ → t.up Y ≠ X := by
      intro Y hy eq
      exact h (t.node Y) (by simp [node]) (by simp [parent, node, hy, eq])
    obtain ⟨x, e⟩ := (t.terminal X).mp hx
    exact ⟨x, congrArg t.node (Subtype.ext e)⟩
  · rintro ⟨x, rfl⟩ (_ | _ | X) hv he
    · contradiction
    · contradiction
    · by_cases u : X.val = Set.univ
      · simp [node, parent, u] at he
      · exact (t.terminal (t.tip x)).mpr ⟨x, rfl⟩ X u (by simpa [parent, u, node] using he)

def Active (A B : Set α) : t.Node → Prop
  | none => False
  | some none => False
  | some (some X) => X.val ⊆ A ∧ ¬ X.val ⊆ B

/-- One transition into A, and at most one transition into B. -/
def Fits (S : Set α) (P : t.Node → Prop) : Prop :=
  ¬ P none ∧
  (∃! v, v ≠ none ∧ ¬ P (t.parent v) ∧ P v) ∧
  (∀ v w, (v ≠ none ∧ P (t.parent v) ∧ ¬ P v) →
          (w ≠ none ∧ P (t.parent w) ∧ ¬ P w) → v = w) ∧
  ∀ x, P (t.node (t.tip x)) ↔ x ∈ S

theorem fits_empty : t.Fits ∅ (fun v => v = some none) := by
  have loss (v : t.Node) (h : t.parent v = some none) : v = t.node t.apex := by
    rcases v with _ | _ | X
    · contradiction
    · contradiction
    · by_cases u : X.val = Set.univ
      · exact congrArg t.node (Subtype.ext u)
      · simp [parent, node, u] at h
  exact ⟨by simp, ⟨some none, ⟨by simp, by simp [parent], rfl⟩, fun _ h => h.2.2⟩,
    fun v w hv hw => (loss v hv.2.1).trans (loss w hw.2.1).symm, by simp [node]⟩

theorem fits_pair (A : t.H) (B : Set α) (hb : B.Nonempty → B ∈ t.H)
    (real : ¬ A.val ⊆ B) : t.Fits (A.val \ B) (t.Active A.val B) := by
  have loss (v : t.Node) (h : v ≠ none ∧ t.Active A.val B (t.parent v) ∧
      ¬ t.Active A.val B v) : ∃ X : t.H, v = t.node X ∧ X.val = B := by
    rcases v with _ | _ | X
    · exact (h.1 rfl).elim
    · exact h.2.1.elim
    · have hp := h.2.1
      by_cases e : X.val = Set.univ
      · simp [parent, e, Active] at hp
      simp only [parent, if_neg e, node, Active] at hp
      have xb : X.val ⊆ B := by
        by_contra hn
        exact h.2.2 ⟨(t.strict X e).1.trans hp.1, hn⟩
      refine ⟨X, rfl, Set.Subset.antisymm xb ?_⟩
      by_contra hn
      exact hp.2 (t.least X ⟨B, hb ((t.nonempty X).mono xb)⟩ ⟨xb, hn⟩)
  refine ⟨id, ⟨t.node A, ⟨by simp [node], ?_, Set.Subset.rfl, real⟩, ?_⟩, ?_, ?_⟩
  · by_cases e : A.val = Set.univ
    · simp [parent, e, Active]
    · simp only [node, parent, if_neg e, Active]
      exact fun h => (t.strict A e).2 h.1
  · rintro (_ | _ | X) h
    · exact (h.1 rfl).elim
    · exact h.2.2.elim
    · have xa : X.val ⊆ A.val := h.2.2.1
      by_cases ax : A.val ⊆ X.val
      · exact congrArg t.node (Subtype.ext (Set.Subset.antisymm xa ax))
      have e : X.val ≠ Set.univ := fun he => ax (he ▸ Set.subset_univ _)
      apply False.elim
      apply h.2.1
      simp only [parent, if_neg e, node, Active]
      exact ⟨t.least X A ⟨xa, ax⟩, fun h' => h.2.2.2 ((t.strict X e).1.trans h')⟩
  · intro v w hv hw
    obtain ⟨X, rfl, hx⟩ := loss v hv
    obtain ⟨Y, rfl, hy⟩ := loss w hw
    exact congrArg t.node (Subtype.ext (hx.trans hy.symm))
  · intro x
    simp [Active]

theorem fits_display {C : Family α} (incl : ∀ A ∈ C, A.Nonempty → A ∈ t.H)
    {S : Set α} (hs : Shows C S) : ∃ P, t.Fits S P := by
  by_cases h : S.Nonempty
  · obtain ⟨A, ha, B, hb, _, rfl⟩ := hs
    obtain ⟨x, xa, xb⟩ := h
    exact ⟨_, t.fits_pair ⟨A, incl _ ha ⟨x, xa⟩⟩ B (incl _ hb) (fun sub => xb (sub xa))⟩
  · rw [Set.not_nonempty_iff_eq_empty.mp h]
    exact ⟨_, t.fits_empty⟩

theorem label_tree [Finite α] {n : ℕ} {rows : List (List Bool)} (M : α → Fin n → Bool)
    (rep : ∀ a, a ∈ rows ↔ ∃ x, List.ofFn (M x) = a)
    (fit : ∀ c, ∃ P, t.Fits {x | M x c = true} P) :
    ∃ l : t.Node → Fin n → Bool, TreeOK rows t.parent none l t.depth := by
  classical
  let P (c : Fin n) := (fit c).choose
  have ok (c : Fin n) : t.Fits {x | M x c = true} (P c) := (fit c).choose_spec
  let l (v : t.Node) (c : Fin n) := decide (P c v)
  have label_tip (x : α) : l (t.node (t.tip x)) = M x := by
    funext c
    apply Bool.eq_iff_iff.mpr
    simp only [l, decide_eq_true_eq]
    exact (ok c).2.2.2 x
  refine ⟨l, t.decreases, ?_, ?_, ?_, ?_, ?_⟩
  · intro c
    simp [l, (ok c).1]
  · intro c
    simp only [Gain, l, decide_eq_true_eq, decide_eq_false_iff_not]
    exact (ok c).2.1
  · intro c v w
    simp only [Loss, l, decide_eq_true_eq, decide_eq_false_iff_not]
    exact (ok c).2.2.1 v w
  · intro a ha
    obtain ⟨x, rfl⟩ := (rep a).mp ha
    exact ⟨_, (t.terminal_iff _).mpr ⟨x, rfl⟩, congrArg List.ofFn (label_tip x)⟩
  · intro v hv
    obtain ⟨x, rfl⟩ := (t.terminal_iff v).mp hv
    exact (rep _).mpr ⟨x, congrArg List.ofFn (label_tip x).symm⟩

end Dollo.Hierarchy

namespace Dollo
theorem to_tree {α : Type} [Finite α] [Nonempty α] {n : ℕ} {rows : List (List Bool)}
    (M : α → Fin n → Bool) (rep : ∀ a, a ∈ rows ↔ ∃ x, List.ofFn (M x) = a)
    (hf : Feasible (columns M) ∅) :
    ∃ (N : ℕ) (parent : Fin (N + 1) → Fin (N + 1)) (label : Fin (N + 1) → Fin n → Bool),
      Bio.Dollo1.IsPhylogeny n rows parent label := by
  obtain ⟨C, hl, _, hd⟩ := hf
  obtain ⟨t, incl⟩ := exists_hierarchy hl
  obtain ⟨l, h⟩ := t.label_tree M rep (fun c => t.fits_display incl (hd ⟨c, rfl⟩))
  exact encode_tree h

end Dollo

namespace Dollo

/-- Convert the list representation into indexed rows. Each occurrence of a
    repeated row may choose the same leaf. The last vertex forces a nonempty
    input even when there are no characters. -/
theorem matrix_bridge
    (from_tree : ∀ {α : Type} {n N : ℕ} {rows : List (List Bool)}
      {p : Fin (N + 1) → Fin (N + 1)} {l : Fin (N + 1) → Fin n → Bool},
      Bio.Dollo1.IsPhylogeny n rows p l → ∀ v : α → Fin (N + 1),
        Feasible (columns (fun x => l (v x))) ∅)
    (to_tree : ∀ {α : Type} [Finite α] [Nonempty α] {n : ℕ} {rows : List (List Bool)}
      (M : α → Fin n → Bool), (∀ a, a ∈ rows ↔ ∃ x, List.ofFn (M x) = a) →
      Feasible (columns M) ∅ →
        ∃ (N : ℕ) (parent : Fin (N + 1) → Fin (N + 1))
          (label : Fin (N + 1) → Fin n → Bool), Bio.Dollo1.IsPhylogeny n rows parent label)
    (rows : List (List Bool)) :
    Bio.Dollo1.OneDollo rows ↔ rows ≠ [] ∧
      ∃ (n : ℕ) (M : Fin rows.length → Fin n → Bool),
        (∀ i, List.ofFn (M i) = rows.get i) ∧ core (columns M) = ∅ := by
  constructor
  · rintro ⟨n, _, N, p, l, h⟩
    have last : Bio.Dollo1.IsLeaf p (Fin.last N) := by
      intro w hw he
      exact (ne_of_lt (lt_of_lt_of_le (h.1 w hw) (Fin.le_last w))) he
    have hit (i : Fin rows.length) := h.2.2.2.2.1 _ (rows.get_mem i)
    let v (i : Fin rows.length) := (hit i).choose
    exact ⟨List.ne_nil_of_mem (h.2.2.2.2.2 _ last), n, fun i => l (v i),
      fun i => (hit i).choose_spec.2, (recognition _).mp (from_tree h v)⟩
  · rintro ⟨hne, n, M, hm, hc⟩
    let : Nonempty (Fin rows.length) := ⟨⟨0, List.length_pos_of_ne_nil hne⟩⟩
    have cover (a : List Bool) : a ∈ rows ↔ ∃ i, List.ofFn (M i) = a := by
      rw [List.mem_iff_get]
      exact ⟨fun ⟨i, h⟩ => ⟨i, (hm i).trans h⟩, fun ⟨i, h⟩ => ⟨i, (hm i).symm.trans h⟩⟩
    refine ⟨n, ?_, to_tree M cover ((recognition _).mpr hc)⟩
    intro a ha
    obtain ⟨i, rfl⟩ := (cover a).mp ha
    exact List.length_ofFn

end Dollo

namespace Dollo

theorem oneDollo_iff (rows : List (List Bool)) :
    Bio.Dollo1.OneDollo rows ↔ rows ≠ [] ∧
      ∃ (n : ℕ) (M : Fin rows.length → Fin n → Bool),
        (∀ i, List.ofFn (M i) = rows.get i) ∧ core (columns M) = ∅ :=
  matrix_bridge (@from_tree) (@to_tree) rows

def width (rows : List (List Bool)) : ℕ := (rows.headD []).length

def entries (rows : List (List Bool)) (i : Fin rows.length) (j : Fin (width rows)) : Bool :=
  ((rows.get i)[j.val]?).getD false

theorem entries_get (rows : List (List Bool)) (i : Fin rows.length)
    (h : (rows.get i).length = width rows) :
    List.ofFn (entries rows i) = rows.get i := by
  apply List.ext_getElem
  · rw [List.length_ofFn, h]
  intro j h₁ h₂
  rw [List.getElem_ofFn]
  change ((rows.get i)[j]?).getD false = _
  rw [List.getElem?_eq_getElem h₂]
  rfl

/-- Recognition against the parent-pointer predicate of PR 69, with no
    guessed tree, width or row labeling on the right hand side. -/
theorem matrix_recognition (rows : List (List Bool)) :
    Bio.Dollo1.OneDollo rows ↔ rows ≠ [] ∧ (∀ a ∈ rows, a.length = width rows) ∧
      core (columns (entries rows)) = ∅ := by
  rw [oneDollo_iff]
  constructor
  · rintro ⟨hne, n, M, rep, he⟩
    have len (a : List Bool) (ha : a ∈ rows) : a.length = n := by
      obtain ⟨i, rfl⟩ := List.mem_iff_get.mp ha
      rw [← rep i, List.length_ofFn]
    have e : width rows = n := by
      cases rows with
      | nil => contradiction
      | cons a as => exact len a (by simp)
    subst n
    have eq : entries rows = M := by
      funext i
      apply List.ofFn_injective
      rw [rep, entries_get rows i (len _ (rows.get_mem i))]
    exact ⟨hne, len, eq.symm ▸ he⟩
  · rintro ⟨hne, len, he⟩
    exact ⟨hne, _, entries rows, fun i => entries_get rows i (len _ (rows.get_mem i)), he⟩

end Dollo
```

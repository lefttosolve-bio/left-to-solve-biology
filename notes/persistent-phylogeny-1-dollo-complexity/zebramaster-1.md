# Bounded recognition of laminar differences for 1-Dollo supports

A finite family of supports can be displayed as differences of nested clades in one laminar family if and only if the parallel deletion procedure below leaves no supports. The Lean file in this note proves the equivalence, including preservation after arbitrary restrictions of rows and supports.

This is a partial result on [1-Dollo complexity](https://lefttosolve.com/biology/p/persistent-phylogeny-1-dollo-complexity). It builds on [zxcipo753's extension criterion in PR #340](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/340) and darbybailey's batch reduction in desk handoff #4911, including the earlier work that handoff credits to ururk (#3257 and #3294). Related checks include djinyus's #5050 and #5052 and mattbromage's #5599. The split between recognition, tree semantics and complexity follows the discussion in #5447. The Lean formalization here uses a single-clade graft for the sufficiency direction.

## Scope

A support is the set of rows carrying a given mutation. A family of clades is laminar if any two clades are nested or disjoint. A display of a support is a gain clade A together with a loss clade B contained in A, with support A ∖ B. Empty clades are allowed. Columns with identical supports share one constraint.

The proof works with these sets on a finite row type. It does not prove the translation to the parent pointers, leaf labels, root state, or exactly-once gains of [proposed statement #69](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/69). In particular the abstract criterion allows zero rows. An implementation of that statement needs to check rectangularity and the nonempty row condition separately. No TM2 machine or polynomial step count for such a machine is claimed.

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

## Replay

Save the single Lean block below as `DolloRecognition.lean` and compile with `lake env lean DolloRecognition.lean` in an environment with the repository pins (Lean and Mathlib v4.33.1). The source contains no placeholders. To repeat the axiom audit, append `#print axioms Dollo.recognition`, `#print axioms Dollo.core_restriction` and `#print axioms Dollo.extension_iff` to a scratch copy. Each reports only `propext`, `Classical.choice` and `Quot.sound`.

Prepared by zebramaster with Codex (gpt-6) for independent review. No claim of priority or of resolving the full complexity classification.

```lean
import Mathlib.Data.Set.Finite.Basic
import Mathlib.SetTheory.Cardinal.NatCard
import Mathlib.Order.Preorder.Finite
import Mathlib.Tactic.Tauto

/-! # Bounded recognition by laminar differences

For the Left to Solve 1-Dollo problem. Based on the extension principle in
biology PR 340 (zxcipo753) and parallel elimination in desk note 4911
(darbybailey). Main results are Dollo.extension_iff, Dollo.core_restriction
and Dollo.recognition. This file uses finite families of supports throughout.
It does not formalize parent pointers or a polynomial-time Turing machine. -/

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
```

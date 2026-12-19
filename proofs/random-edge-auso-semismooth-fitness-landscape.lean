import Mathlib
import Statements.«random-edge-auso-semismooth-fitness-landscape»

/-!
Random-Edge upper bound by @jamesl34j. See TiltNumbers.both at the end.
In dimensions up to seven the first successor has empty recipients. The proof
uses this fact in FamilyWalk.first_transfer. FamilyWalk.sweepR saves a second
credit when only the sink remains after the transfer.
Theorem TiltNumbers.degree_one uses an exact reduction to the opposite facet.
The AUSO core below is adapted from @DataCraftsmanAU (#441, #447), for
@ChaloupeMusic's definitions in #12. The small-dimension argument uses
a spline potential with distance-dependent pair terms. The larger dimensions
use the suffix entropy method with a quadratic remainder and the unused mass
of each label at the sink.

The suffix method builds on #690 and #696, @tgg6956g2z-bot's entropy
and local estimates (#7388, #7391, #9586), and @UplinkDimitri's transport
identity, scalar and finite estimates (#11228, #11255, #12965). The latter
were reconstructed from notes #12959 through #12964. The quadratic
entropy refinement and two-knot estimate are by @jamesl34j.
-/
namespace SuffixAUSO

open Bio.RandomEdgeAUSO

/-! ## Section 1: AUSO Core, Bellman Recursion, Outmap Bijection, Rank, Parity -/

lemma flipAt_self {n : ℕ} (v : Cube n) (i : Fin n) :
    flipAt v i i = !(v i) := by
  simp [flipAt]

lemma flipAt_ne_coord {n : ℕ} (v : Cube n) {i j : Fin n} (h : j ≠ i) :
    flipAt v i j = v j := by
  simp [flipAt, h]

lemma flipAt_involutive {n : ℕ} (v : Cube n) (i : Fin n) :
    flipAt (flipAt v i) i = v := by
  funext j
  by_cases h : j = i
  · subst h; simp [flipAt]
  · simp [flipAt, h]

lemma flipAt_ne {n : ℕ} (v : Cube n) (i : Fin n) :
    flipAt v i ≠ v := by
  intro h
  have := congrFun h i
  simp [flipAt] at this

lemma flipAt_inj {n : ℕ} (v : Cube n) {i j : Fin n}
    (h : flipAt v i = flipAt v j) : i = j := by
  by_contra hne
  have hi := congrFun h i
  simp [flipAt, hne] at hi

lemma flipAt_comm {n : ℕ} (v : Cube n) (i j : Fin n) :
    flipAt (flipAt v i) j = flipAt (flipAt v j) i := by
  funext k
  by_cases h1 : k = i <;> by_cases h2 : k = j
  · subst h1; subst h2; simp [flipAt]
  · subst h1; simp [flipAt, h2]
  · subst h2; simp [flipAt, h1]
  · simp [flipAt, h1, h2]

lemma mem_outIdx_iff {n : ℕ} (O : AUSO n) (v : Cube n) (i : Fin n) :
    i ∈ outIdx O v ↔ O.orient v i = true := by
  simp [outIdx]

lemma expAux_nonneg {n : ℕ} (O : AUSO n) :
    ∀ k v, (0 : ℝ) ≤ expAux O k v
  | 0, _ => le_rfl
  | k + 1, v => by
      simp only [expAux]
      split_ifs
      · exact le_rfl
      · have hsum : (0 : ℝ) ≤ ∑ i ∈ outIdx O v, expAux O k (flipAt v i) :=
          Finset.sum_nonneg (fun i _ => expAux_nonneg O k (flipAt v i))
        positivity

lemma expAux_stable_aux {n : ℕ} (O : AUSO n) :
    ∀ m k v, 2 ^ n - 1 - O.rank v ≤ m → m ≤ k →
      expAux O k v = expAux O m v
  | 0, k, v, hm, _ => by
      have hcard : (outIdx O v).card = 0 := by
        rw [Finset.card_eq_zero, Finset.eq_empty_iff_forall_notMem]
        intro i hi
        have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
        have hlt2 := O.rank_lt (flipAt v i)
        omega
      cases k with
      | zero => rfl
      | succ k' => simp [expAux, hcard]
  | m + 1, k, v, hm, hmk => by
      obtain ⟨k', rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
      simp only [expAux]
      split_ifs with h0
      · rfl
      · congr 1
        congr 1
        apply Finset.sum_congr rfl
        intro i hi
        have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
        have hlt2 := O.rank_lt (flipAt v i)
        exact expAux_stable_aux O m k' (flipAt v i) (by omega) (by omega)

lemma expAux_eq_expSteps {n : ℕ} (O : AUSO n) {k : ℕ} {v : Cube n}
    (hk : 2 ^ n - 1 - O.rank v ≤ k) :
    expAux O k v = expSteps O v := by
  unfold expSteps
  have h1 : 2 ^ n - 1 - O.rank v ≤ 2 ^ n := (Nat.sub_le _ _).trans (Nat.sub_le _ _)
  have hle : k ≤ 2 ^ n ∨ 2 ^ n ≤ k := le_total k (2 ^ n)
  rcases hle with h | h
  · exact (expAux_stable_aux O k (2 ^ n) v hk h).symm
  · exact expAux_stable_aux O (2 ^ n) k v h1 h

lemma expSteps_nonneg {n : ℕ} (O : AUSO n) (v : Cube n) :
    (0 : ℝ) ≤ expSteps O v :=
  expAux_nonneg O (2 ^ n) v

lemma expSteps_eq_zero_of_card_zero {n : ℕ} (O : AUSO n) {v : Cube n}
    (h0 : (outIdx O v).card = 0) :
    expSteps O v = 0 := by
  unfold expSteps
  have hpos : 0 < 2 ^ n := by positivity
  obtain ⟨m, hm⟩ : ∃ m, 2 ^ n = m + 1 := ⟨2 ^ n - 1, by omega⟩
  rw [hm, expAux, if_pos h0]

lemma expSteps_bellman {n : ℕ} (O : AUSO n) {v : Cube n}
    (hne : (outIdx O v).card ≠ 0) :
    expSteps O v =
      1 + (∑ i ∈ outIdx O v, expSteps O (flipAt v i)) / ((outIdx O v).card : ℝ) := by
  have hpos : 0 < 2 ^ n := by positivity
  obtain ⟨m, hm⟩ : ∃ m, 2 ^ n = m + 1 := ⟨2 ^ n - 1, by omega⟩
  change expAux O (2 ^ n) v = _
  rw [hm, expAux, if_neg hne]
  congr 1
  congr 1
  apply Finset.sum_congr rfl
  intro i hi
  have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
  have hlt2 := O.rank_lt (flipAt v i)
  have hlt3 := O.rank_lt v
  exact expAux_eq_expSteps O (k := m) (v := flipAt v i) (by omega)

lemma expSteps_le_rank_gap {n : ℕ} (O : AUSO n) :
    ∀ m v, 2 ^ n - 1 - O.rank v ≤ m → expSteps O v ≤ (m : ℝ)
  | 0, v, hm => by
      have h0 : (outIdx O v).card = 0 := by
        rw [Finset.card_eq_zero, Finset.eq_empty_iff_forall_notMem]
        intro i hi
        have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
        have hlt2 := O.rank_lt (flipAt v i)
        omega
      rw [expSteps_eq_zero_of_card_zero O h0]
      simp
  | m + 1, v, hm => by
      by_cases h0 : (outIdx O v).card = 0
      · rw [expSteps_eq_zero_of_card_zero O h0]
        positivity
      · rw [expSteps_bellman O h0]
        have hpos : (0 : ℝ) < ((outIdx O v).card : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero h0)
        have hsum : ∑ i ∈ outIdx O v, expSteps O (flipAt v i) ≤
            ∑ _i ∈ outIdx O v, (m : ℝ) := by
          apply Finset.sum_le_sum
          intro i hi
          have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
          have hlt2 := O.rank_lt (flipAt v i)
          exact expSteps_le_rank_gap O m (flipAt v i) (by omega)
        rw [Finset.sum_const, nsmul_eq_mul] at hsum
        have hdiv : (∑ i ∈ outIdx O v, expSteps O (flipAt v i)) / ((outIdx O v).card : ℝ) ≤ m := by
          rw [div_le_iff₀ hpos]
          linarith
        push_cast
        linarith

lemma expSteps_le_pow_sub_one {n : ℕ} (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ (2 ^ n - 1 : ℕ) :=
  expSteps_le_rank_gap O (2 ^ n - 1) v (by omega)

/-! ### Global sink and Szabó–Welzl partial reversal / outmap bijection -/

def IsUSO {n : ℕ} (orient : Cube n → Fin n → Bool) : Prop :=
  (∀ v i, orient (flipAt v i) i = !(orient v i)) ∧
  (∀ p : Fin n → Option Bool, ∃! v, IsSinkIn orient p v)

lemma uso_of_auso {n : ℕ} (O : AUSO n) : IsUSO O.orient :=
  ⟨O.consistent, O.face_unique_sink⟩

def reverseCoord {n : ℕ} (orient : Cube n → Fin n → Bool) (j : Fin n) :
    Cube n → Fin n → Bool :=
  fun v i => if i = j then !(orient v i) else orient v i

lemma isUSO_reverseCoord {n : ℕ} {orient : Cube n → Fin n → Bool}
    (hU : IsUSO orient) (j : Fin n) : IsUSO (reverseCoord orient j) := by
  refine ⟨?_, ?_⟩
  · intro v i
    simp only [reverseCoord]
    split_ifs with h
    · rw [hU.1 v i]
    · exact hU.1 v i
  · intro p
    cases hpj : p j with
    | some b =>
      obtain ⟨v, hv, huniq⟩ := hU.2 p
      refine ⟨v, ?_, ?_⟩
      · refine ⟨hv.1, fun i hi => ?_⟩
        have hne : i ≠ j := by intro heq; subst heq; rw [hpj] at hi; cases hi
        simp [reverseCoord, hne, hv.2 i hi]
      · intro w hw
        apply huniq w
        refine ⟨hw.1, fun i hi => ?_⟩
        have hne : i ≠ j := by intro heq; subst heq; rw [hpj] at hi; cases hi
        have := hw.2 i hi
        simp [reverseCoord, hne] at this
        exact this
    | none =>
      let p0 : Fin n → Option Bool := Function.update p j (some false)
      let p1 : Fin n → Option Bool := Function.update p j (some true)
      obtain ⟨s0, hs0, hu0⟩ := hU.2 p0
      obtain ⟨s1, hs1, hu1⟩ := hU.2 p1
      obtain ⟨s, hs, hus⟩ := hU.2 p
      have hs0_j : s0 j = false := hs0.1 j false (by simp [p0])
      have hs1_j : s1 j = true := hs1.1 j true (by simp [p1])
      have hs0_ne_s1 : s0 ≠ s1 := by
        intro h; have := congrFun h j; rw [hs0_j, hs1_j] at this; cases this
      have sub_sink : ∀ w, IsSinkIn (reverseCoord orient j) p w ↔
          (w = s0 ∨ w = s1) ∧ orient w j = true := by
        intro w
        constructor
        · intro hw
          have hw_sub : w = s0 ∨ w = s1 := by
            cases hwb : w j
            · left
              apply hu0 w
              refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
              · by_cases hij : i = j
                · subst hij; simp [p0] at hib; subst hib; exact hwb
                · simp [p0, hij] at hib; exact hw.1 i b hib
              · have hij : i ≠ j := by intro h; subst h; simp [p0] at hi
                simp [p0, hij] at hi
                have := hw.2 i hi
                simp [reverseCoord, hij] at this
                exact this
            · right
              apply hu1 w
              refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
              · by_cases hij : i = j
                · subst hij; simp [p1] at hib; subst hib; exact hwb
                · simp [p1, hij] at hib; exact hw.1 i b hib
              · have hij : i ≠ j := by intro h; subst h; simp [p1] at hi
                simp [p1, hij] at hi
                have := hw.2 i hi
                simp [reverseCoord, hij] at this
                exact this
          have hwj := hw.2 j hpj
          simp [reverseCoord] at hwj
          exact ⟨hw_sub, hwj⟩
        · rintro ⟨rfl | rfl, htrue⟩
          · refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
            · have hij : i ≠ j := by intro h; subst h; rw [hpj] at hib; cases hib
              exact hs0.1 i b (by simp [p0, hij, hib])
            · by_cases hij : i = j
              · subst hij; simp [reverseCoord, htrue]
              · simp [reverseCoord, hij, hs0.2 i (by simp [p0, hij, hi])]
          · refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
            · have hij : i ≠ j := by intro h; subst h; rw [hpj] at hib; cases hib
              exact hs1.1 i b (by simp [p1, hij, hib])
            · by_cases hij : i = j
              · subst hij; simp [reverseCoord, htrue]
              · simp [reverseCoord, hij, hs1.2 i (by simp [p1, hij, hi])]
      -- Show exactly one of s0, s1 has orient _ j = true
      have hs_eq : s = s0 ∨ s = s1 := by
        cases hsb : s j
        · left
          apply hu0 s
          refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
          · by_cases hij : i = j
            · subst hij; simp [p0] at hib; subst hib; exact hsb
            · simp [p0, hij] at hib; exact hs.1 i b hib
          · have hij : i ≠ j := by intro h; subst h; simp [p0] at hi
            simp [p0, hij] at hi; exact hs.2 i hi
        · right
          apply hu1 s
          refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
          · by_cases hij : i = j
            · subst hij; simp [p1] at hib; subst hib; exact hsb
            · simp [p1, hij] at hib; exact hs.1 i b hib
          · have hij : i ≠ j := by intro h; subst h; simp [p1] at hi
            simp [p1, hij] at hi; exact hs.2 i hi
      have s0_or_s1_sink : ∀ w, (w = s0 ∨ w = s1) → orient w j = false → w = s := by
        intro w hw hfalse
        apply hus w
        rcases hw with rfl | rfl
        · refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
          · have hij : i ≠ j := by intro h; subst h; rw [hpj] at hib; cases hib
            exact hs0.1 i b (by simp [p0, hij, hib])
          · by_cases hij : i = j
            · subst hij; exact hfalse
            · exact hs0.2 i (by simp [p0, hij, hi])
        · refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
          · have hij : i ≠ j := by intro h; subst h; rw [hpj] at hib; cases hib
            exact hs1.1 i b (by simp [p1, hij, hib])
          · by_cases hij : i = j
            · subst hij; exact hfalse
            · exact hs1.2 i (by simp [p1, hij, hi])
      rcases hs_eq with hss0 | hss1
      · -- s = s0, so orient s0 j = false, and orient s1 j must be true
        have h0f : orient s0 j = false := hss0 ▸ hs.2 j hpj
        have h1t : orient s1 j = true := by
          cases h1 : orient s1 j with
          | true => rfl
          | false =>
            have h1s := s0_or_s1_sink s1 (Or.inr rfl) h1
            exact absurd (h1s.trans hss0).symm hs0_ne_s1
        refine ⟨s1, (sub_sink s1).mpr ⟨Or.inr rfl, h1t⟩, fun w hw => ?_⟩
        obtain ⟨rfl | rfl, hwt⟩ := (sub_sink w).mp hw
        · rw [h0f] at hwt; cases hwt
        · rfl
      · -- s = s1, so orient s1 j = false, and orient s0 j must be true
        have h1f : orient s1 j = false := hss1 ▸ hs.2 j hpj
        have h0t : orient s0 j = true := by
          cases h0 : orient s0 j with
          | true => rfl
          | false =>
            have h0s := s0_or_s1_sink s0 (Or.inl rfl) h0
            exact absurd (h0s.trans hss1) hs0_ne_s1
        refine ⟨s0, (sub_sink s0).mpr ⟨Or.inl rfl, h0t⟩, fun w hw => ?_⟩
        obtain ⟨rfl | rfl, hwt⟩ := (sub_sink w).mp hw
        · rfl
        · rw [h1f] at hwt; cases hwt

def reverseSet {n : ℕ} (orient : Cube n → Fin n → Bool) (S : Finset (Fin n)) :
    Cube n → Fin n → Bool :=
  fun v i => if i ∈ S then !(orient v i) else orient v i

lemma isUSO_reverseSet {n : ℕ} {orient : Cube n → Fin n → Bool}
    (hU : IsUSO orient) (S : Finset (Fin n)) : IsUSO (reverseSet orient S) := by
  classical
  induction S using Finset.induction_on with
  | empty =>
    convert hU using 1
    funext v i; simp [reverseSet]
  | insert j S hj ih =>
    have hstep := isUSO_reverseCoord ih j
    convert hstep using 1
    funext v i
    by_cases hij : i = j
    · subst hij; simp [reverseSet, reverseCoord, hj]
    · simp [reverseSet, reverseCoord, hij]

lemma outIdx_bijective {n : ℕ} (O : AUSO n) :
    Function.Bijective (outIdx O) := by
  classical
  have huniq : ∀ S : Finset (Fin n), ∃! v : Cube n, outIdx O v = S := by
    intro S
    obtain ⟨v, hv, hu⟩ := (isUSO_reverseSet (uso_of_auso O) S).2 (fun _ => none)
    have hiff : ∀ w, IsSinkIn (reverseSet O.orient S) (fun _ => none) w ↔ outIdx O w = S := by
      intro w
      constructor
      · intro hw
        ext i
        rw [mem_outIdx_iff]
        have hi := hw.2 i rfl
        simp only [reverseSet] at hi
        by_cases h : i ∈ S
        · simp [h] at hi
          exact ⟨fun _ => h, fun _ => hi⟩
        · simp [h] at hi
          exact ⟨fun ht => (by rw [hi] at ht; cases ht), fun h' => absurd h' h⟩
      · intro heq
        refine ⟨fun i b h => (by cases h), fun i _ => ?_⟩
        simp only [reverseSet]
        by_cases h : i ∈ S
        · have ht : O.orient w i = true := (mem_outIdx_iff O w i).mp (heq.symm ▸ h)
          simp [h, ht]
        · have hf : O.orient w i = false := by
            cases ho : O.orient w i with
            | false => rfl
            | true => exact absurd (heq ▸ (mem_outIdx_iff O w i).mpr ho) h
          simp [h, hf]
    exact ⟨v, (hiff v).mp hv, fun w hw => hu w ((hiff w).mpr hw)⟩
  refine ⟨?_, ?_⟩
  · intro u v huv
    obtain ⟨w, _, hu⟩ := huniq (outIdx O v)
    exact (hu u huv).trans (hu v rfl).symm
  · intro S
    obtain ⟨v, hv, _⟩ := huniq S
    exact ⟨v, hv⟩

lemma card_deg_eq_choose {n : ℕ} (O : AUSO n) (d : ℕ) :
    (Finset.univ.filter (fun v : Cube n => (outIdx O v).card = d)).card = n.choose d := by
  classical
  let e : Cube n ≃ Finset (Fin n) := Equiv.ofBijective (outIdx O) (outIdx_bijective O)
  have h1 : (Finset.univ.filter (fun v : Cube n => (outIdx O v).card = d)).card =
      (Finset.univ.filter (fun S : Finset (Fin n) => S.card = d)).card := by
    apply Finset.card_bij (fun v _ => outIdx O v)
    · intro v hv
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hv ⊢
      exact hv
    · intro u _ v _ huv
      exact (outIdx_bijective O).1 huv
    · intro S hS
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hS
      obtain ⟨v, hv⟩ := (outIdx_bijective O).2 S
      exact ⟨v, by simp [hv, hS], hv⟩
  rw [h1]
  have h2 : Finset.univ.filter (fun S : Finset (Fin n) => S.card = d) =
      (Finset.univ : Finset (Fin n)).powersetCard d := by
    ext S; simp [Finset.mem_powersetCard]
  rw [h2, Finset.card_powersetCard, Finset.card_fin]

noncomputable def globalSink {n : ℕ} (O : AUSO n) : Cube n :=
  Classical.choose ((outIdx_bijective O).2 ∅)

lemma outIdx_globalSink {n : ℕ} (O : AUSO n) :
    outIdx O (globalSink O) = ∅ :=
  Classical.choose_spec ((outIdx_bijective O).2 ∅)

lemma outIdx_eq_empty_iff {n : ℕ} (O : AUSO n) (v : Cube n) :
    outIdx O v = ∅ ↔ v = globalSink O := by
  constructor
  · intro h
    exact (outIdx_bijective O).1 (h.trans (outIdx_globalSink O).symm)
  · rintro rfl; exact outIdx_globalSink O

lemma card_outIdx_eq_zero_iff {n : ℕ} (O : AUSO n) (v : Cube n) :
    (outIdx O v).card = 0 ↔ v = globalSink O := by
  rw [Finset.card_eq_zero, outIdx_eq_empty_iff]

/-! ### Hypercube parity and bijective topological rank -/

def parity {n : ℕ} (v : Cube n) : Bool :=
  (Finset.univ.filter (fun i : Fin n => v i = true)).card % 2 == 1

lemma parity_flipAt {n : ℕ} (v : Cube n) (i : Fin n) :
    parity (flipAt v i) = !(parity v) := by
  classical
  unfold parity
  let S := Finset.univ.filter (fun j : Fin n => v j = true)
  let S' := Finset.univ.filter (fun j : Fin n => flipAt v i j = true)
  have hcard : S'.card = if v i = true then S.card - 1 else S.card + 1 := by
    cases hvi : v i
    · have hS' : S' = insert i S := by
        ext j
        by_cases hij : j = i
        · subst hij; simp [S, S', flipAt, hvi]
        · dsimp only [S, S']
          rw [Finset.mem_insert, Finset.mem_filter, Finset.mem_filter]
          simp [hij, flipAt_ne_coord v hij]
      have hiS : i ∉ S := by simp [S, hvi]
      simp [hS', Finset.card_insert_of_notMem hiS]
    · have hS : S = insert i S' := by
        ext j
        by_cases hij : j = i
        · subst hij; simp [S, S', flipAt, hvi]
        · dsimp only [S, S']
          rw [Finset.mem_insert, Finset.mem_filter, Finset.mem_filter]
          simp [hij, flipAt_ne_coord v hij]
      have hiS' : i ∉ S' := by simp [S', flipAt, hvi]
      have := Finset.card_insert_of_notMem hiS'
      rw [← hS] at this
      simp [this]
  cases hvi : v i
  · simp only [hvi, Bool.false_eq_true, ↓reduceIte] at hcard
    change (S'.card % 2 == 1) = !(S.card % 2 == 1)
    rw [hcard]
    rcases Nat.mod_two_eq_zero_or_one S.card with hm | hm <;> simp [Nat.add_mod, hm]
  · simp only [hvi, ↓reduceIte] at hcard
    have hpos : 1 ≤ S.card := Finset.card_pos.mpr ⟨i, by simp [S, hvi]⟩
    change (S'.card % 2 == 1) = !(S.card % 2 == 1)
    rw [hcard]
    obtain ⟨m, hm⟩ : ∃ m, S.card = m + 1 := ⟨S.card - 1, by omega⟩
    rw [hm, Nat.add_sub_cancel]
    rcases Nat.mod_two_eq_zero_or_one m with hm' | hm' <;> simp [Nat.add_mod, hm']

lemma card_cube (n : ℕ) : Fintype.card (Cube n) = 2 ^ n := by
  simp [Cube]

/-- A bijective topological ordering `topoEquiv O : Fin (2 ^ n) ≃ Cube n`
sorted by increasing `O.rank`. -/
noncomputable def topoEquiv {n : ℕ} (O : AUSO n) : Fin (2 ^ n) ≃ Cube n := by
  classical
  let e0 : Cube n ≃ Fin (2 ^ n) := Fintype.equivFinOfCardEq (card_cube n)
  let key : Cube n → ℕ := fun v => O.rank v * 2 ^ n + (e0 v).val
  have hkey_inj : Function.Injective key := by
    intro u v huv
    have hmod : (e0 u).val = (e0 v).val := by
      have := congrArg (· % 2 ^ n) huv
      simp only [key, Nat.mul_add_mod_self_right] at this
      rwa [Nat.mod_eq_of_lt (e0 u).isLt, Nat.mod_eq_of_lt (e0 v).isLt] at this
    exact e0.injective (Fin.ext hmod)
  let S : Finset ℕ := Finset.univ.image key
  have hScard : S.card = 2 ^ n := by
    rw [Finset.card_image_of_injective _ hkey_inj, Finset.card_univ, card_cube]
  let iso := S.orderIsoOfFin hScard
  refine Equiv.ofBijective (fun k : Fin (2 ^ n) =>
    Classical.choose (Finset.mem_image.mp (iso k).2)) ?_
  have hspec : ∀ k, key (Classical.choose (Finset.mem_image.mp (iso k).2)) = (iso k).1 :=
    fun k => (Classical.choose_spec (Finset.mem_image.mp (iso k).2)).2
  constructor
  · intro a b hab
    dsimp only at hab
    have h1 : (iso a).1 = (iso b).1 := by rw [← hspec a, ← hspec b, hab]
    exact iso.injective (Subtype.ext h1)
  · intro v
    have hvS : key v ∈ S := Finset.mem_image_of_mem key (Finset.mem_univ v)
    refine ⟨iso.symm ⟨key v, hvS⟩, ?_⟩
    apply hkey_inj
    rw [hspec]
    simp

noncomputable def topoRank {n : ℕ} (O : AUSO n) (v : Cube n) : Fin (2 ^ n) :=
  (topoEquiv O).symm v

lemma topoRank_lt_of_orient {n : ℕ} (O : AUSO n) {v : Cube n} {i : Fin n}
    (h : O.orient v i = true) :
    (topoRank O v : ℕ) < (topoRank O (flipAt v i) : ℕ) := by
  classical
  -- Unpack the key monotonicity of topoEquiv
  let e0 : Cube n ≃ Fin (2 ^ n) := Fintype.equivFinOfCardEq (card_cube n)
  let key : Cube n → ℕ := fun u => O.rank u * 2 ^ n + (e0 u).val
  have hkey_inj : Function.Injective key := by
    intro u w huw
    have hmod : (e0 u).val = (e0 w).val := by
      have := congrArg (· % 2 ^ n) huw
      simp only [key, Nat.mul_add_mod_self_right] at this
      rwa [Nat.mod_eq_of_lt (e0 u).isLt, Nat.mod_eq_of_lt (e0 w).isLt] at this
    exact e0.injective (Fin.ext hmod)
  let S : Finset ℕ := Finset.univ.image key
  have hScard : S.card = 2 ^ n := by
    rw [Finset.card_image_of_injective _ hkey_inj, Finset.card_univ, card_cube]
  let iso := S.orderIsoOfFin hScard
  have hkey_eq : ∀ k : Fin (2 ^ n), key (topoEquiv O k) = (iso k).1 := by
    intro k
    exact (Classical.choose_spec (Finset.mem_image.mp (iso k).2)).2
  have hlt_key : key v < key (flipAt v i) := by
    have hr := O.rank_mono v i h
    have h1 := (e0 v).isLt
    have h2 := (e0 (flipAt v i)).isLt
    dsimp only [key]
    have hmul : O.rank v * 2 ^ n + 2 ^ n ≤ O.rank (flipAt v i) * 2 ^ n := by
      have := Nat.mul_le_mul_right (2 ^ n) hr
      rwa [Nat.succ_mul] at this
    omega
  have h1 : (iso (topoRank O v)).1 < (iso (topoRank O (flipAt v i))).1 := by
    rw [← hkey_eq, ← hkey_eq]
    simp only [topoRank, Equiv.apply_symm_apply]
    exact hlt_key
  exact Fin.lt_def.mp ((iso.lt_iff_lt).mp (Subtype.mk_lt_mk.mpr h1))

lemma topoRank_globalSink {n : ℕ} (O : AUSO n) :
    (topoRank O (globalSink O) : ℕ) = 2 ^ n - 1 := by
  -- Every vertex v != globalSink has an out-neighbor of strictly larger topoRank,
  -- so the vertex of maximum topoRank must be globalSink.
  have hpos : 0 < 2 ^ n := by positivity
  let vmax := topoEquiv O ⟨2 ^ n - 1, by omega⟩
  have hvmax_rank : (topoRank O vmax : ℕ) = 2 ^ n - 1 := by
    simp [topoRank, vmax]
  have hvmax_sink : vmax = globalSink O := by
    rw [← card_outIdx_eq_zero_iff, Finset.card_eq_zero, Finset.eq_empty_iff_forall_notMem]
    intro i hi
    have hlt := topoRank_lt_of_orient O ((mem_outIdx_iff O vmax i).mp hi)
    have hbound := (topoRank O (flipAt vmax i)).isLt
    omega
  rw [← hvmax_sink, hvmax_rank]

end SuffixAUSO

-- Overlapping suffixes, finite large-dimension bound and walk connection by @jamesl34j.
-- Uses EdgeEntropy results by @tgg6956g2z-bot as credited below.

open Finset Real

namespace SuffixRows
noncomputable section

def c (x : ℕ → ℝ) (j : ℕ) : ℝ := if j = 0 then 1 else x j

def b (x : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, j => if j = 0 then 1 else 0
  | i+1, j => (if j = i+1 then 1 else b x i j) / (1 + x (i+1))

def u (x : ℕ → ℝ) (i : ℕ) : ℝ :=
  ∑ j ∈ range (i+1), c x j * b x i j * (-log (b x i j))

private theorem sum_div (s : Finset ℕ) (f : ℕ → ℝ) (y : ℝ) :
    (∑ i ∈ s, f i) / y = ∑ i ∈ s, f i / y := by
  simp only [div_eq_mul_inv, sum_mul]

theorem positiveDen {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i : ℕ) : 0 < 1 + x i := by
  exact add_pos_of_pos_of_nonneg one_pos (hx i)

theorem nonneg {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i j : ℕ) : 0 ≤ b x i j := by
  induction i with
  | zero => simp [b]; split <;> simp
  | succ i ih =>
    rw [b]
    exact div_nonneg (by split <;> simp [ih]) (positiveDen hx _).le

theorem row {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i : ℕ) : ∑ j ∈ range (i+1), c x j * b x i j = 1 := by
  induction i with
  | zero => simp [c,b]
  | succ i ih =>
    rw [sum_range_succ]
    have old : ∑ j ∈ range (i+1), c x j * b x (i+1) j =
        (∑ j ∈ range (i+1), c x j * b x i j) / (1+x (i+1)) := by
      rw [sum_div]
      apply sum_congr rfl
      intro j hj
      rw [b, if_neg (mem_range.mp hj).ne, mul_div_assoc]
    rw [old, ih, b, if_pos rfl]
    simp only [c, Nat.succ_ne_zero, if_false]
    have hp := (positiveDen hx (i+1)).ne'
    field_simp

theorem birth {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i j : ℕ) : b x (i+1) j * (1+x (i+1)) =
    b x i j + (if j=i+1 then 1 else 0) := by
  have past : ∀ n : ℕ, n < j → b x n j = 0 := by
    intro n
    induction n with
    | zero =>
      intro h
      simp [b, Nat.ne_of_gt h]
    | succ n ih =>
      intro h
      rw [b, if_neg (Nat.ne_of_gt h), ih (by omega), zero_div]
  rw [b, div_mul_cancel₀ _ (positiveDen hx _).ne']
  by_cases e : j=i+1
  · subst j
    simp [past i (by omega)]
  · simp [e]

theorem entropy_step {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i : ℕ) :
    u x (i+1) = u x i / (1+x (i+1)) + log (1+x (i+1)) := by
  have splitTerm : ∀ j : ℕ, j < i+1 →
      c x j * b x (i+1) j * (-log (b x (i+1) j)) =
      c x j * b x i j * (-log (b x i j)) / (1+x (i+1)) +
      c x j * b x (i+1) j * log (1+x (i+1)) := by
    intro j hj
    rw [b, if_neg hj.ne]
    by_cases e : b x i j = 0
    · simp [e]
    · rw [log_div e (positiveDen hx _).ne']
      ring
  have newTerm : -log (b x (i+1) (i+1)) = log (1+x (i+1)) := by
    rw [b, if_pos rfl, one_div, log_inv, neg_neg]
  have hrow := row hx (i+1)
  rw [sum_range_succ] at hrow
  unfold u
  rw [sum_range_succ, newTerm]
  have eq := sum_congr (s₁ := range (i+1)) rfl (fun j hj => splitTerm j (mem_range.mp hj))
  rw [eq, sum_add_distrib, ← sum_div, ← sum_mul, add_assoc, ← add_mul, hrow, one_mul]

def prefixCost (x : ℕ → ℝ) (n : ℕ) : ℝ :=
  ∑ i ∈ range n, log (1 + x (i+1))

theorem ratio {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i k j : ℕ) (hik : i ≤ k) (hji : j ≤ i) (hne : b x i j ≠ 0) :
    b x k j ≠ 0 ∧ log (b x i j) - log (b x k j) = prefixCost x k - prefixCost x i := by
  induction k, hik using Nat.le_induction with
  | base => simp [hne]
  | succ k hik ih =>
    rw [b, if_neg (show j ≠ k+1 by omega)]
    refine ⟨div_ne_zero ih.1 (positiveDen hx _).ne', ?_⟩
    rw [log_div ih.1 (positiveDen hx _).ne']
    have step : prefixCost x (k+1) = prefixCost x k + log (1+x (k+1)) := by
      unfold prefixCost
      rw [sum_range_succ]
    rw [step]
    linarith only [ih.2]

theorem edge_cost {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i k : ℕ) (hik : i ≤ k) (a d : ℝ) (ha : a ≠ 0) (hd : d ≠ 0) :
    ∑ j ∈ range (i+1), c x j * b x i j * log ((a*b x i j)/(d*b x k j)) =
    (log a - prefixCost x i) - (log d - prefixCost x k) := by
  let y := (log a - prefixCost x i) - (log d - prefixCost x k)
  calc
    _ = ∑ j ∈ range (i+1), c x j * b x i j * y := by
      apply sum_congr rfl
      intro j hj
      by_cases h : b x i j = 0
      · simp [h]
      have H := ratio hx i k j hik (Nat.le_of_lt_succ (mem_range.mp hj)) h
      rw [log_div (mul_ne_zero ha h) (mul_ne_zero hd H.1), log_mul ha h, log_mul hd H.1]
      congr 1
      unfold y
      linarith only [H.2]
    _ = _ := by rw [← sum_mul, row hx, one_mul]

end
end SuffixRows

namespace SuffixConstants
open Real Set Finset
noncomputable section

private def gap (x : ℝ) :=
  2*x/(2+x) + x^3/(6*(1+x)*(2+x)) - log (1+x)

private theorem gap_deriv (x : ℝ) (hx : 0 ≤ x) :
    HasDerivAt gap (x^4 / (6*(1+x)^2*(2+x)^2)) x := by
  have f := hasDerivAt_id' x
  have g := f.const_add (1:ℝ)
  have h := f.const_add (2:ℝ)
  have a := (f.const_mul (2:ℝ)).div h (by positivity : (2:ℝ)+x ≠ 0)
  have b := (f.pow 3).div ((g.const_mul (6:ℝ)).mul h)
    (by positivity : (6:ℝ)*(1+x)*(2+x) ≠ 0)
  have H := (a.add b).sub (g.log (by positivity : (1:ℝ)+x ≠ 0))
  apply HasDerivAt.congr_deriv H
  simp only [Pi.mul_apply, Pi.pow_apply]
  field_simp
  ring

theorem log_cost (x : ℝ) (hx : 0 ≤ x) :
    (2+x)*log (1+x) ≤ 2*x + x^3/(6*(1+x)) := by
  have hd : DifferentiableOn ℝ gap (Ici 0) := fun t ht =>
    (gap_deriv t ht).differentiableAt.differentiableWithinAt
  have mono : MonotoneOn gap (Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici _) hd.continuousOn
      (hd.mono interior_subset) ?_
    intro t ht
    have ht' : 0 ≤ t := interior_subset ht
    rw [(gap_deriv t ht').deriv]
    positivity
  have he := mono (mem_Ici.mpr (le_refl (0:ℝ))) (mem_Ici.mpr hx) hx
  have hzero : gap 0 = 0 := by norm_num [gap]
  rw [hzero] at he
  unfold gap at he
  apply le_trans (mul_le_mul_of_nonneg_left (sub_nonneg.mp he) (by positivity : (0:ℝ) ≤ 2+x))
  apply le_of_eq
  field_simp

end
end SuffixConstants

namespace SuffixTransport
open Finset Real SuffixRows
noncomputable section

theorem off {x : ℕ → ℝ} (i j : ℕ) (h : i < j) : b x i j = 0 := by
  induction i with
  | zero => simp [b, Nat.ne_of_gt h]
  | succ i ih => rw [b, if_neg (Nat.ne_of_gt h), ih (by omega), zero_div]

theorem extend {x : ℕ → ℝ} {i m : ℕ} (hi : i ≤ m) (f : ℕ → ℝ) :
    ∑ j ∈ range (m+1), c x j * b x i j * f j =
    ∑ j ∈ range (i+1), c x j * b x i j * f j := by
  symm
  apply sum_subset (range_mono (Nat.succ_le_succ hi))
  intro j _ hj
  have lt : i < j := by simp only [mem_range] at hj; omega
  simp [off (x := x) i j lt]

theorem rowFull {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) {i m : ℕ} (hi : i ≤ m) :
    ∑ j ∈ range (m+1), c x j * b x i j = 1 := by
  simpa using (extend (x := x) hi (fun _ => 1)).trans (by simpa using row hx i)

def drift {E : Type} [Fintype E] (x w : ℕ → ℝ) (p q : E → ℕ) (j : ℕ) :=
  ∑ e, w (p e)*b x (p e) j * log ((w (p e)*b x (p e) j)/(w (q e)*b x (q e) j))

theorem transport_exact {E : Type} [Fintype E] (m s : ℕ) (x w : ℕ → ℝ) (p q : E → ℕ)
    (hx : ∀ i, 0 ≤ x i) (sink : w m = 1)
    (hp : ∀ e, p e ≤ m) (ho : ∀ e, p e ≤ q e)
    (reach : ∀ e, w (p e) ≠ 0 → w (q e) ≠ 0)
    (balance : ∀ f : ℕ → ℝ, ∑ e, w (p e) * (f (p e) - f (q e)) = f s - f m) :
    ∑ j ∈ range (m+1), c x j * drift x w p q j = prefixCost x m - (prefixCost x s - log (w s)) := by
  let f := fun i => log (w i) - prefixCost x i
  have he : ∀ e : E,
      ∑ j ∈ range (m+1), c x j * (w (p e)*b x (p e) j *
        log ((w (p e)*b x (p e) j)/(w (q e)*b x (q e) j))) =
        w (p e) * (f (p e) - f (q e)) := by
    intro e
    by_cases hz : w (p e) = 0
    · simp [hz]
    let g := fun j => log ((w (p e)*b x (p e) j)/(w (q e)*b x (q e) j))
    calc
      _ = w (p e) * ∑ j ∈ range (m+1), c x j * b x (p e) j * g j := by
        rw [mul_sum]
        apply sum_congr rfl
        intro j _
        dsimp [g]
        ring
      _ = _ := by
        rw [extend (x := x) (hp e) g]
        exact congrArg (fun r => w (p e) * r)
          (edge_cost hx (p e) (q e) (ho e) _ _ hz (reach e hz))
  unfold drift
  simp_rw [mul_sum]
  rw [sum_comm]
  simp_rw [he]
  rw [balance f]
  dsimp [f]
  rw [sink, log_one]
  ring

end
end SuffixTransport

namespace SuffixFlow
open Finset Real SuffixRows SuffixTransport SuffixConstants
noncomputable section

def steps {E : Type} [Fintype E] (x w : ℕ → ℝ) (p : E → ℕ) (j : ℕ) :=
  ∑ e, w (p e) * b x (p e) j

end
end SuffixFlow

-- Source: Left to Solve desk note #7388 by @tgg6956g2z-bot
open Real Set

namespace EdgeEntropy
noncomputable section

def h (a b : ℝ) := (a+b)*log (a+b) - a*log a - b*log b

private def g (t : ℝ) := t * (log (1+t) - log t)
private def f (t : ℝ) := h 1 t - (2+log t)*log 2

private theorem dg {t : ℝ} (ht : 0 < t) :
    HasDerivAt g (log (1+t) - log t + t * (1 / (1+t) - t⁻¹)) t := by
  have h1 := (((hasDerivAt_id' t).const_add 1).log (by dsimp; linarith : 1+t ≠ 0))
  rw [← one_mul (log (1+t) - log t)]
  exact (hasDerivAt_id' t).mul (h1.sub (hasDerivAt_log ht.ne'))

private theorem gm : MonotoneOn g (Ioi 0) := by
  have hd : DifferentiableOn ℝ g (Ioi 0) :=
    fun _ ht => (dg ht).differentiableAt.differentiableWithinAt
  refine monotoneOn_of_deriv_nonneg (convex_Ioi _) hd.continuousOn
    (hd.mono interior_subset) ?_
  intro t ht
  have hp : 0 < t := interior_subset ht
  rw [(dg hp).deriv]
  have h1 : 0 < 1+t := by linarith
  have k := one_sub_inv_le_log_of_pos (div_pos h1 hp)
  rw [log_div h1.ne' hp.ne', inv_div] at k
  field_simp at k ⊢
  linarith

private theorem df {t : ℝ} (ht : 0 < t) :
    HasDerivAt f ((g t - log 2)/t) t := by
  have h1 := (hasDerivAt_id' t).const_add 1
  have h2 := hasDerivAt_log ht.ne'
  have H := (((h1.mul (h1.log (by dsimp; linarith : 1+t ≠ 0))).sub_const (1*log 1)).sub
    ((hasDerivAt_id' t).mul h2)).sub ((h2.const_add 2).mul_const (log 2))
  apply HasDerivAt.congr_deriv H
  unfold g
  field_simp
  ring

private theorem f_nonneg {t : ℝ} (ht : 0 < t) : 0 ≤ f t := by
  have h1 : (0:ℝ) < 1 := by norm_num
  have hg : g 1 = log 2 := by norm_num [g]
  have hf : f 1 = 0 := by norm_num [f,h]
  have hd : DifferentiableOn ℝ f (Ioi 0) :=
    fun _ hx => (df hx).differentiableAt.differentiableWithinAt
  rw [← hf]
  rcases le_total t 1 with hle | hle
  · have hd' := hd.mono (show Ioc (0:ℝ) 1 ⊆ Ioi 0 from fun _ hx => hx.1)
    have hanti : AntitoneOn f (Ioc 0 1) := by
      refine antitoneOn_of_deriv_nonpos (convex_Ioc _ _) hd'.continuousOn
        (hd'.mono interior_subset) ?_
      intro x hx
      have h' : x ∈ Ioc (0:ℝ) 1 := interior_subset hx
      rw [(df h'.1).deriv, ← hg]
      exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (gm h'.1 h1 h'.2)) h'.1.le
    exact hanti ⟨ht,hle⟩ ⟨h1,le_rfl⟩ hle
  · have hd' := hd.mono (show Ici (1:ℝ) ⊆ Ioi 0 from fun _ hx => lt_of_lt_of_le h1 hx)
    have hmono : MonotoneOn f (Ici 1) := by
      refine monotoneOn_of_deriv_nonneg (convex_Ici _) hd'.continuousOn
        (hd'.mono interior_subset) ?_
      intro x hx
      have h' : 1 ≤ x := interior_subset hx
      have hx' := h1.trans_le h'
      rw [(df hx').deriv, ← hg]
      exact div_nonneg (sub_nonneg.mpr (gm h1 hx' h')) hx'.le
    exact hmono (mem_Ici.mpr le_rfl) (mem_Ici.mpr hle) hle

theorem entropy_edge (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (2*a - a*log (a/b))*log 2 ≤ h a b := by
  have H := mul_nonneg ha.le (f_nonneg (div_pos hb ha))
  unfold f h at H
  rw [show (1:ℝ)+b/a=(a+b)/a by field_simp, log_div (by positivity) ha.ne',
      log_div hb.ne' ha.ne', log_one] at H
  unfold h
  rw [log_div ha.ne' hb.ne']
  field_simp at H
  linarith

end
end EdgeEntropy

-- Source: Left to Solve desk note #7391 by @tgg6956g2z-bot
open Real Finset
namespace EdgeEntropy
noncomputable section

theorem log_sum {ι : Type} [Fintype ι] (w z : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hz : ∀ i, 0 ≤ z i)
    (hs : ∀ i, 0 < w i → 0 < z i) :
    ∑ i, w i * (log (z i) - log (w i)) ≤
    (∑ i, w i) * (log (∑ i, z i) - log (∑ i, w i)) := by
  by_cases h0 : ∀ i, w i = 0
  · simp [h0]
  obtain ⟨j,hj⟩ := not_forall.mp h0
  have hj' := lt_of_le_of_ne (hw j) (Ne.symm hj)
  let W := ∑ i, w i
  let Z := ∑ i, z i
  have hW : 0 < W := sum_pos' (fun i _ => hw i) ⟨j, mem_univ j, hj'⟩
  have hZ : 0 < Z := sum_pos' (fun i _ => hz i) ⟨j, mem_univ j, hs j hj'⟩
  have hsingle (i : ι) : w i * (log (z i) - log (w i)) ≤
      w i * (log Z - log W) + z i * (W / Z) - w i := by
    rcases (hw i).eq_or_lt with h | h
    · rw [← h, zero_mul, zero_mul, zero_add, sub_zero]
      exact mul_nonneg (hz i) (by positivity)
    have hi := hs i h
    have aux := log_le_sub_one_of_pos (div_pos (mul_pos hi hW) (mul_pos h hZ))
    rw [log_div (by positivity) (by positivity), log_mul hi.ne' hW.ne',
      log_mul h.ne' hZ.ne'] at aux
    have H := mul_le_mul_of_nonneg_left aux h.le
    rw [mul_sub, mul_sub, show w i * (z i * W / (w i * Z)) = z i * (W / Z) by field_simp] at H
    linarith
  refine le_trans (sum_le_sum (fun i _ => hsingle i)) ?_
  rw [sum_sub_distrib, sum_add_distrib, ← sum_mul, ← sum_mul]
  change W * _ + Z * (W / Z) - W ≤ W * (log Z - log W)
  rw [show Z * (W / Z) = W by field_simp]
  exact le_of_eq (by ring)

theorem merge {ι : Type} [Fintype ι] (a b : ι → ℝ) (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i) :
    ∑ i, h (a i) (b i) ≤ h (∑ i, a i) (∑ i, b i) := by
  let z := fun i => a i + b i
  have hz : ∀ i, 0 ≤ z i := fun i => add_nonneg (ha i) (hb i)
  have A := log_sum a z ha hz (fun i hi => add_pos_of_pos_of_nonneg hi (hb i))
  have B := log_sum b z hb hz (fun i hi => add_pos_of_nonneg_of_pos (ha i) hi)
  calc
    _ = ∑ i, (a i * (log (z i) - log (a i)) + b i * (log (z i) - log (b i))) := by
      apply sum_congr rfl
      intro i _
      unfold h z
      ring
    _ ≤ _ := by
      rw [sum_add_distrib]
      refine le_trans (add_le_add A B) ?_
      unfold z h
      rw [sum_add_distrib]
      exact le_of_eq (by ring)

abbrev Cube (n : ℕ) := Fin n → Bool

def side {n : ℕ} (w : Cube (n+1) → ℝ) (b : Bool) (x : Cube n) : ℝ :=
  w (Fin.cons (α := fun _ => Bool) b x)

theorem split_sum {n : ℕ} (w : Cube (n+1) → ℝ) :
    ∑ x, w x = (∑ x, side w true x) + ∑ x, side w false x := by
  let e := Fin.consEquiv (fun _ : Fin (n+1) => Bool)
  rw [← Equiv.sum_comp e w, Fintype.sum_prod_type, Fintype.sum_bool]
  rfl

def cubeEdges : (n : ℕ) → (Cube n → ℝ) → ℝ
  | 0, _ => 0
  | n+1, w => cubeEdges n (side w true) + cubeEdges n (side w false) +
    ∑ x, h (side w true x) (side w false x)

theorem cube_entropy (n : ℕ) (w : Cube n → ℝ) (hw : ∀ x, 0 ≤ w x) :
    cubeEdges n w ≤ (∑ x, w x) * log (∑ x, w x) - ∑ x, w x * log (w x) := by
  induction n with
  | zero => simp [cubeEdges, Cube]
  | succ n ih =>
    have hs (b : Bool) : ∀ x, 0 ≤ side w b x := fun x => hw _
    have H := add_le_add (add_le_add (ih _ (hs true)) (ih _ (hs false)))
      (merge _ _ (hs true) (hs false))
    rw [cubeEdges, split_sum w, split_sum (fun x => w x * log (w x))]
    refine le_trans H ?_
    unfold h side
    exact le_of_eq (by ring)

theorem cube_gibbs {n : ℕ} (w z : Cube n → ℝ) (hw : ∀ i, 0 ≤ w i)
    (hz : ∀ i, 0 ≤ z i) (hs : ∀ i, 0 < w i → 0 < z i) :
    cubeEdges n w ≤ (∑ i, w i) * log (∑ i, z i) - ∑ i, w i * log (z i) := by
  have H := log_sum w z hw hz hs
  simp_rw [mul_sub, sum_sub_distrib] at H
  linarith only [H, cube_entropy n w hw]
end
end EdgeEntropy

namespace OrderedWalk
open Finset Real
noncomputable section

private theorem sum_div_custom {E : Type} (s : Finset E) (f : E → ℝ) (y : ℝ) :
    (∑ i ∈ s, f i) / y = ∑ i ∈ s, f i / y := by
  simp only [div_eq_mul_inv, sum_mul]

def out {E : Type} [Fintype E] (p : E → ℕ) (s : ℕ) := univ.filter (fun e => p e = s)

def Good {E : Type} [Fintype E] (p q : E → ℕ) (m s : ℕ) (w : ℕ → ℝ) : Prop :=
  (∀ i, 0 ≤ w i) ∧ (∀ i, w i ≤ 1) ∧ (∀ i, i < s → w i = 0) ∧
  0 < w s ∧ w m = 1 ∧
  ∀ f : ℕ → ℝ, ∑ e, w (p e) * (f (p e) - f (q e)) = f s - f m

theorem exists_flow {E : Type} [Fintype E] (p q : E → ℕ) (m : ℕ)
    (order : ∀ e, p e < q e) (endpt : ∀ e, q e ≤ m)
    (live : ∀ i, 1 ≤ i → i < m → (out p i).Nonempty)
    (s : ℕ) (hs : 1 ≤ s) (hm : s ≤ m) : ∃ w, Good p q m s w := by
  classical
  suffices aux : ∀ k i : ℕ, 1 ≤ i → i ≤ m → m-i ≤ k → ∃ w, Good p q m i w from
    aux (m-s) s hs hm le_rfl
  have last : ∃ w, Good p q m m w := by
    refine ⟨fun i => if i=m then 1 else 0, ?_, ?_, ?_, by simp, by simp, ?_⟩
    · intro i; dsimp only; split <;> norm_num
    · intro i; dsimp only; split <;> norm_num
    · intro i hi; simp [hi.ne]
    · intro f
      have he : ∀ e, p e ≠ m := fun e => (lt_of_lt_of_le (order e) (endpt e)).ne
      simp [he]
  intro k
  induction k with
  | zero =>
    intro i hi hle hk
    have h : i = m := by omega
    exact h.symm ▸ last
  | succ k ih =>
    intro i hi hle hk
    by_cases h : i = m
    · subst i; exact last
    have hl : i < m := by omega
    let A := out p i
    have hA : 0 < (A.card : ℝ) := Nat.cast_pos.mpr (card_pos.mpr (live i hi hl))
    have hq : ∀ e ∈ A, i < q e := by
      intro e he
      exact (mem_filter.mp he).2 ▸ order e
    have ex : ∀ e : E, ∃ g, e ∈ A → Good p q m (q e) g := by
      intro e
      by_cases he : e ∈ A
      · have he' := hq e he
        obtain ⟨g,hg⟩ := ih (q e) (by omega) (endpt e) (by omega)
        exact ⟨g,fun _ => hg⟩
      · exact ⟨fun _ => 0,fun t => (he t).elim⟩
    choose g hg using ex
    let w := fun a : ℕ => ((if a=i then 1 else 0) + ∑ e ∈ A, g e a) / (A.card : ℝ)
    have hz : ∀ a, a ≤ i → (∑ e ∈ A, g e a) = 0 := by
      intro a ha
      exact sum_eq_zero fun e he => (hg e he).2.2.1 a (lt_of_le_of_lt ha (hq e he))
    refine ⟨w, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · intro a
      exact div_nonneg (add_nonneg (by split <;> norm_num)
        (sum_nonneg fun e he => (hg e he).1 a)) hA.le
    · intro a
      unfold w
      rw [div_le_iff₀ hA, one_mul]
      by_cases ha : a=i
      · subst a
        rw [if_pos rfl, hz i le_rfl, add_zero]
        exact_mod_cast (show 1 ≤ A.card from card_pos.mpr (live i hi hl))
      · rw [if_neg ha, zero_add]
        simpa using (sum_le_sum (s := A) fun e he => (hg e he).2.1 a)
    · intro a ha
      simp [w, ha.ne, hz a ha.le]
    · simp only [w, hz i le_rfl, add_zero]
      exact div_pos one_pos hA
    · unfold w
      have hm' : ∑ e ∈ A, g e m = ∑ _e ∈ A, (1:ℝ) :=
        sum_congr rfl fun e he => (hg e he).2.2.2.2.1
      simp [hl.ne',hm',hA.ne']
    · intro f
      let y := fun e => f (p e) - f (q e)
      have hsum : ∑ e, ((if p e=i then (1:ℝ) else 0) * y e) =
          ∑ e ∈ A, (f i - f (q e)) := by
        simp only [ite_mul, one_mul, zero_mul, ← sum_filter]
        apply sum_congr rfl
        intro e he
        unfold y
        rw [(mem_filter.mp he).2]
      have hrest : ∑ e, (∑ a ∈ A, g a (p e)) * y e =
          ∑ a ∈ A, (f (q a) - f m) := by
        simp_rw [sum_mul]
        rw [sum_comm]
        exact sum_congr rfl fun a ha => (hg a ha).2.2.2.2.2 f
      have htotal : ∑ e, w (p e)*y e = f i - f m := by
        unfold w
        simp_rw [div_mul_eq_mul_div, add_mul, ← sum_div_custom]
        rw [sum_add_distrib, hsum, hrest, ← sum_add_distrib]
        simp [sum_const]
        rw [← mul_sub, mul_div_cancel_left₀ _ hA.ne']
      exact htotal
theorem reach {E : Type} [Fintype E] {p q : E → ℕ} {m s : ℕ} {w : ℕ → ℝ}
    (h : Good p q m s w) (e : E) (he : w (p e) ≠ 0) : w (q e) ≠ 0 := by
  classical
  intro hz
  obtain ⟨hw,_,_,hs,hm,hb⟩ := h
  have hne : m ≠ q e := by
    intro h'
    rw [← h',hm] at hz
    exact one_ne_zero hz
  let f := fun i : ℕ => if i=q e then (1:ℝ) else 0
  have hz' (a : E) : w (p a)*f (p a) = 0 := by
    by_cases ht : p a=q e
    · simp [ht,hz]
    · simp [f,ht]
  have hpos : 0 < ∑ a, w (p a)*f (q a) := by
    apply sum_pos'
    · intro a _
      exact mul_nonneg (hw _) (by unfold f; split <;> norm_num)
    · exact ⟨e,mem_univ e,by simpa [f] using (lt_of_le_of_ne (hw _) (Ne.symm he))⟩
  have hbal := hb f
  simp only [mul_sub, hz', sum_sub_distrib, sum_const_zero] at hbal
  have hf : f m = 0 := if_neg hne
  have hf' : 0 ≤ f s := by unfold f; split <;> norm_num
  linarith

theorem expected {E : Type} [Fintype E] {p q : E → ℕ} {m s : ℕ} {w : ℕ → ℝ}
    (h : Good p q m s w) (f : ℕ → ℝ) (sink : f m = 0)
    (bellman : ∀ i : ℕ, ∑ e ∈ out p i, (f i - f (q e) - 1) = 0) :
    f s = ∑ e, w (p e) := by
  classical
  have hsum : ∑ e, w (p e) * (f (p e)-f (q e)-1) = 0 := by
    rw [← sum_fiberwise_of_maps_to (s := univ) (t := univ.image p) (g := p)
      (fun a ha => mem_image_of_mem p ha)]
    apply sum_eq_zero
    intro i _
    refine Eq.trans ?_ (show w i * (∑ e ∈ out p i, (f i-f (q e)-1)) = 0 by rw [bellman, mul_zero])
    rw [mul_sum]
    apply sum_congr rfl
    intro e he
    rw [(mem_filter.mp he).2]
  have hb := h.2.2.2.2.2 f
  simp only [mul_sub, mul_one, sum_sub_distrib] at hsum hb
  linarith only [hsum,hb,sink]
end
end OrderedWalk

namespace SuffixAUSO
open Bio.RandomEdgeAUSO Finset
open EdgeEntropy (h cubeEdges side)
noncomputable section

def prefixBit {n : ℕ} (a : Bool) (v : Cube n) : Cube (n+1) :=
  Fin.cons (α := fun _ => Bool) a v

theorem flip_zero {n : ℕ} (a : Bool) (v : Cube n) :
    flipAt (prefixBit a v) 0 = prefixBit (!a) v := by
  funext j
  cases j using Fin.cases with
  | zero => simp [prefixBit,flipAt]
  | succ j => simp [prefixBit,flipAt]

theorem flip_succ {n : ℕ} (a : Bool) (v : Cube n) (i : Fin n) :
    flipAt (prefixBit a v) i.succ = prefixBit a (flipAt v i) := by
  funext j
  cases j using Fin.cases with
  | zero => rw [flipAt, Function.update_of_ne (Ne.symm (Fin.succ_ne_zero i))]; simp [prefixBit]
  | succ j =>
    by_cases hh : j = i
    · subst j; simp [prefixBit,flipAt]
    · simp [prefixBit,flipAt,hh]

theorem h_comm (a b : ℝ) : h a b = h b a := by
  unfold h
  rw [add_comm a b]
  ring

def oriented {n : ℕ} (o : Cube n → Fin n → Bool) (w : Cube n → ℝ) (v : Cube n) :=
  ∑ i, if o v i then h (w v) (w (flipAt v i)) else 0

theorem cube_sum (n : ℕ) (o : Cube n → Fin n → Bool) (w : Cube n → ℝ)
    (ho : ∀ v i, o (flipAt v i) i = !(o v i)) :
    ∑ v, oriented o w v = cubeEdges n w := by
  induction n with
  | zero => simp [oriented,cubeEdges]
  | succ n ih =>
    let t := fun (a : Bool) (v : Cube n) (i : Fin n) => o (prefixBit a v) i.succ
    have ht (a : Bool) : ∀ v i, t a (flipAt v i) i = !(t a v i) := by
      intro v i
      unfold t
      rw [← flip_succ, ho]
    have ev (a : Bool) (v : Cube n) :
        side (oriented o w) a v =
        (if o (prefixBit a v) 0 then h (side w a v) (side w (!a) v) else 0) +
          oriented (t a) (side w a) v := by
      change oriented o w (prefixBit a v) = _
      unfold oriented
      rw [Fin.sum_univ_succ, flip_zero]
      simp_rw [flip_succ]
      rfl
    have pair (v : Cube n) :
        side (oriented o w) true v + side (oriented o w) false v =
        oriented (t true) (side w true) v + oriented (t false) (side w false) v +
        h (side w true v) (side w false v) := by
      have e := ho (prefixBit true v) 0
      rw [flip_zero] at e
      rw [ev, ev]
      cases hk : o (prefixBit true v) 0 <;>
        simp [hk] at e <;> simp [e,h_comm (side w false v) (side w true v)] <;> ring
    rw [EdgeEntropy.split_sum, ← sum_add_distrib]
    simp_rw [pair, sum_add_distrib, ih _ _ (ht true), ih _ _ (ht false)]
    rfl

abbrev Arc {n : ℕ} (O : AUSO n) := Σ v : Cube n, ↥(outIdx O v)

def idx {n : ℕ} (O : AUSO n) (v : Cube n) := (topoRank O v).val+1

def src {n : ℕ} (O : AUSO n) (e : Arc O) := idx O e.1

def dst {n : ℕ} (O : AUSO n) (e : Arc O) := idx O (flipAt e.1 e.2.val)

def atRank {n : ℕ} {α : Type} [Zero α] (O : AUSO n) (f : Cube n → α) (i : ℕ) : α :=
  if h : i-1 < 2^n then f (topoEquiv O ⟨i-1,h⟩) else 0

theorem read_idx {n : ℕ} {α : Type} [Zero α] (O : AUSO n) (f : Cube n → α) (v : Cube n) :
    atRank O f (idx O v) = f v := by
  simp [atRank,idx,topoRank]

theorem idx_inj {n : ℕ} (O : AUSO n) : Function.Injective (idx O) := by
  intro u v h
  apply (topoEquiv O).symm.injective
  exact Fin.ext (Nat.succ.inj h)

theorem idx_last {n : ℕ} (O : AUSO n) : idx O (globalSink O) = 2^n := by
  unfold idx
  rw [topoRank_globalSink]
  have : 0 < 2^n := by positivity
  omega

theorem sum_idx {n : ℕ} (O : AUSO n) (f : ℕ → ℝ) :
    ∑ i ∈ range (2^n), f (i+1) = ∑ v : Cube n, f (idx O v) := by
  rw [← Fin.sum_univ_eq_sum_range]
  exact (Equiv.sum_comp (topoEquiv O).symm (fun i => f (i.val+1))).symm

theorem sum_arc {n : ℕ} (O : AUSO n) (f : Cube n → Fin n → ℝ) :
    ∑ e : Arc O, f e.1 e.2.val = ∑ v : Cube n, ∑ i ∈ outIdx O v, f v i := by
  rw [Fintype.sum_sigma]
  apply sum_congr rfl
  intro v _
  exact Finset.sum_coe_sort (outIdx O v) (f v)

def degrees {n : ℕ} (O : AUSO n) := atRank O (fun v => (outIdx O v).card)

theorem count_arc {n : ℕ} (O : AUSO n) (f : ℕ → ℝ) :
    ∑ e, f (src O e) = ∑ i ∈ range (2^n), (degrees O (i+1):ℝ)*f (i+1) := by
  unfold src
  rw [sum_idx O (fun i => (degrees O i:ℝ)*f i),
      sum_arc O (fun v _ => f (idx O v))]
  simp [degrees,read_idx]

theorem histogram {n : ℕ} (O : AUSO n) (t : ℝ) :
    ∑ i ∈ range (2^n), t^(degrees O (i+1)) = (1+t)^n := by
  rw [sum_idx O (fun i => t^(degrees O i))]
  simp only [degrees,read_idx]
  let e := Equiv.ofBijective (outIdx O) (outIdx_bijective O)
  have eq : (∑ v, t^(outIdx O v).card) = ∑ s : Finset (Fin n), t^s.card :=
    Equiv.sum_comp e (fun s => t^s.card)
  rw [eq]
  have hp : (Finset.univ : Finset (Fin n)).powerset = Finset.univ := by ext; simp
  simpa [hp] using (Finset.prod_one_add (f := fun _ : Fin n => t) Finset.univ).symm

theorem edge_match {n : ℕ} (O : AUSO n) (f : ℕ → ℝ) :
    ∑ e, h (f (src O e)) (f (dst O e)) =
      cubeEdges n (fun v => f (idx O v)) := by
  unfold src dst
  rw [← cube_sum n O.orient _ O.consistent,
    sum_arc O (fun v i => h (f (idx O v)) (f (idx O (flipAt v i))))]
  simp only [oriented,outIdx,sum_filter]

theorem arc_order {n : ℕ} (O : AUSO n) (e : Arc O) : src O e < dst O e := by
  exact Nat.succ_lt_succ (topoRank_lt_of_orient O (mem_filter.mp e.2.property).2)

theorem live_arc {n : ℕ} (O : AUSO n) (i : ℕ) (hi : 1 ≤ i) (hi' : i < 2^n) :
    (OrderedWalk.out (src O) i).Nonempty := by
  let v := topoEquiv O ⟨i-1,by omega⟩
  have e : idx O v = i := by simp [idx,topoRank,v]; omega
  have hd : (outIdx O v).card ≠ 0 := by
    rw [Ne, card_outIdx_eq_zero_iff]
    intro h
    rw [h,idx_last] at e
    omega
  obtain ⟨j,hj⟩ := card_pos.mp (Nat.pos_of_ne_zero hd)
  exact ⟨⟨v,j,hj⟩,mem_filter.mpr ⟨mem_univ _,e⟩⟩

def value {n : ℕ} (O : AUSO n) := atRank O (expSteps O)

theorem walk_sink {n : ℕ} (O : AUSO n) : value O (2^n) = 0 := by
  rw [← idx_last O]
  unfold value
  rw [read_idx]
  exact expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O _).mpr rfl)

theorem walk_bellman {n : ℕ} (O : AUSO n) (i : ℕ) :
    ∑ e ∈ OrderedWalk.out (src O) i, (value O i - value O (dst O e) - 1) = 0 := by
  unfold OrderedWalk.out
  rw [sum_filter]
  let y := fun v j => if idx O v = i then
    value O i - value O (idx O (flipAt v j)) - 1 else 0
  change ∑ e : Arc O, y e.1 e.2.val = 0
  rw [sum_arc O y]
  apply sum_eq_zero
  intro v _
  by_cases hi : idx O v = i
  · subst i
    simp only [y, if_pos rfl, value, read_idx]
    by_cases h0 : (outIdx O v).card = 0
    · rw [card_eq_zero.mp h0, sum_empty]
    have hb := expSteps_bellman O h0
    have hc : ((outIdx O v).card:ℝ) ≠ 0 := Nat.cast_ne_zero.mpr h0
    rw [sum_sub_distrib, sum_sub_distrib, sum_const, sum_const, nsmul_eq_mul, nsmul_eq_mul]
    rw [hb]
    field_simp
    ring
  · simp [y,hi]

end
end SuffixAUSO

namespace LocalFlow
open Real Finset SuffixRows SuffixTransport SuffixFlow EdgeEntropy
open Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

def penalty (x : ℝ) (k : ℕ) := log x + 2 * log 2 * k

theorem upper_log (x : ℝ) (hx : 0 ≤ x) :
    log (1+x) ≤ x - x^2/(2*(1+x)) := by
  apply le_of_mul_le_mul_left _ (show 0 < 2+x by positivity)
  refine (SuffixConstants.log_cost x hx).trans ?_
  field_simp
  nlinarith only [pow_nonneg hx 3]

theorem power_saving (n : ℕ) (hn : 0 < (n:ℝ)) :
    (1+1/(n:ℝ))^n * (1+1/(2*(n+1:ℝ))) ≤ exp 1 := by
  let r := 1/(2*((n:ℝ)+1))
  have hr : 0 < r := by unfold r; positivity
  have a := mul_le_mul_of_nonneg_left (upper_log (1/(n:ℝ)) (by positivity)) hn.le
  have b : (n:ℝ) * log (1+1/(n:ℝ)) + r ≤ 1 := by
    refine (add_le_add_left a r).trans_eq ?_
    unfold r
    field_simp; ring
  have e := exp_le_exp.mpr b
  rw [exp_add,exp_nat_mul,exp_log (by positivity)] at e
  exact le_trans (mul_le_mul_of_nonneg_left (by linarith only [add_one_le_exp r] : 1+r ≤ exp r)
    (by positivity)) e

end
end LocalFlow

namespace EarlierCutoff
open Real Set Bio.RandomEdgeAUSO

theorem log_lower_cubic (x : ℝ) (hx : 0 ≤ x) :
    2*x/(2+x) + 2/3*(x/(2+x))^3 ≤ log (1+x) := by
  let f := fun t : ℝ => log (1+t) - (2*t/(2+t) + 2/3*(t/(2+t))^3)
  have hd (t : ℝ) (ht : 0 ≤ t) : HasDerivAt f (t^4/((1+t)*(2+t)^4)) t := by
    have a := hasDerivAt_id' t
    have b := a.const_add (2:ℝ)
    have nn : 2+t ≠ 0 := by positivity
    have h := ((a.const_add 1).log (by positivity)).sub
      (((a.const_mul 2).div b nn).add (((a.div b nn).pow 3).const_mul (2/3:ℝ)))
    apply HasDerivAt.congr_deriv h
    simp only [Pi.div_apply, show (3 : ℕ) - 1 = 2 by decide]
    field_simp
    ring
  have hf : DifferentiableOn ℝ f (Ici 0) := fun t ht =>
    (hd t ht).differentiableAt.differentiableWithinAt
  have mono : MonotoneOn f (Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici _) hf.continuousOn
      (hf.mono interior_subset) ?_
    intro t ht
    have ht' : 0 ≤ t := interior_subset ht
    rw [(hd t ht').deriv]
    positivity
  have h := mono (mem_Ici.mpr (le_refl (0:ℝ))) (mem_Ici.mpr hx) hx
  rw [show f 0 = 0 by norm_num [f]] at h
  exact sub_nonneg.mp h

end EarlierCutoff

namespace AllSizes
open Finset Real SuffixRows SuffixTransport LocalFlow OrderedWalk
open SuffixAUSO Bio.RandomEdgeAUSO

theorem end_entropy {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (n : ℕ) (hn : 0 < n) :
    ∑ i ∈ range n, x (i+1) * u x (i+1) + log (1+x n) ≤
    ∑ i ∈ range n, (1+x (i+1)) * log (1+x (i+1)) := by
  have hu : ∀ i, 0 ≤ u x i := by
    intro i
    induction i with
    | zero => simp [u,c,b]
    | succ i ih =>
      rw [entropy_step hx]
      exact add_nonneg (div_nonneg ih (positiveDen hx _).le)
        (log_nonneg (le_add_of_nonneg_right (hx _)))
  have eq : ∀ m, (∑ i ∈ range m, x (i+1) * u x (i+1)) + u x m =
      ∑ i ∈ range m, (1+x (i+1)) * log (1+x (i+1)) := by
    intro m
    induction m with
    | zero => simp [u,c,b]
    | succ m ih =>
      rw [sum_range_succ, sum_range_succ]
      have h := congrArg (fun r => r * (1+x (m+1))) (entropy_step hx m)
      rw [add_mul, div_mul_cancel₀ _ (positiveDen hx _).ne'] at h
      linarith only [ih,h]
  refine (add_le_add le_rfl ?_).trans_eq (eq n)
  cases n with
  | zero => omega
  | succ k =>
    rw [entropy_step hx]
    exact le_add_of_nonneg_left (div_nonneg (hu k) (positiveDen hx _).le)

end AllSizes

namespace EarlierCutoff
open Real Bio.RandomEdgeAUSO
theorem geom (n : ℕ) (hn : 54 ≤ n) :
    11/24*((n:ℝ)+5/2)^2*(409/500:ℝ)^n ≤ 1/32 := by
  induction n, hn using Nat.le_induction with
  | base => norm_num
  | succ n hn ih =>
    have h : (54:ℝ) ≤ n := by exact_mod_cast hn
    push_cast
    rw [pow_succ (409/500:ℝ) n, ← mul_assoc, mul_right_comm _ ((409/500:ℝ)^n)]
    refine le_trans (mul_le_mul_of_nonneg_right ?_ (by positivity)) ih
    nlinarith [mul_le_mul_of_nonneg_right h (Nat.cast_nonneg n : (0:ℝ) ≤ n)]

end EarlierCutoff


/-! This version uses the distance and spline approach of @darbybailey
(desk #13139, 682cf893). The mass spline becomes linear beyond one half.
A separate degree-one estimate pays for the last pair of siblings.
The fee calculation now excludes the entire up-set of the starting
outmap via OrderFilter.antitone. No orientation search is used. -/
namespace MetricWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

def hinge (t x : ℝ) := (max (x-t) 0)^2

theorem inc (t x a r : ℝ) (ha : 0 ≤ a) (hr : 0 ≤ r) (hr' : r ≤ 1) :
    2*r*a*(x-t) + (2*r-r^2)*a^2 ≤ hinge t (x+a) - hinge t x := by
  unfold hinge
  have h : 0 ≤ 1-r := sub_nonneg.mpr hr'
  by_cases ht : t ≤ x
  · rw [max_eq_left (show 0 ≤ x+a-t by linarith),max_eq_left (sub_nonneg.mpr ht)]
    linarith only [mul_nonneg (mul_nonneg ha h) (sub_nonneg.mpr ht),sq_nonneg (a*(1-r))]
  rw [max_eq_right (sub_nonpos.mpr (le_of_not_ge ht))]
  have hs : x+a-t ≤ max (x+a-t) 0 := le_max_left _ _
  linarith only [sq_nonneg (max (x+a-t) 0-r*a),
    mul_le_mul_of_nonneg_left hs (mul_nonneg hr ha)]

def F (x : ℝ) := 403/125*x^2 - 39/50*hinge (3/20) x - 611/250*hinge (1/2) x

@[simp] theorem F_zero : F 0 = 0 := by norm_num [F,hinge,max_def]

def left : ℕ → ℝ
  | 2 => 1
  | _ => 0

def right (_ : ℕ) : ℝ := 0

def excess : ℕ → ℝ
  | 1 => 1222
  | 2 => 2444
  | 3 => 2784
  | 4 => 2228
  | 5 => 1856
  | 6 => 1591
  | 7 => 1393
  | _ => 0
def extra (d : ℕ) := excess d / (1000*d)

def slope (d : ℕ) := 806/125 - 39/25*left d - 611/125*right d
def curve (d : ℕ) :=
  403/125 - 39/50*(2*left d-(left d)^2) - 611/250*(2*right d-(right d)^2)
def offset (d : ℕ) := 39/25*left d*(3/20) + 611/125*right d*(1/2)

theorem recipient (d : ℕ) (hd : 1 ≤ d) (hn : d ≤ 7)
    (x a : ℝ) (ha : 0 ≤ a) :
    F (x+a) - F x ≤ slope d*a*x + (curve d*a^2 + offset d*a) := by
  have h : 0 ≤ left d ∧ left d ≤ 1 ∧ 0 ≤ right d ∧ right d ≤ 1 := by
    interval_cases d <;> norm_num [left,right]
  have e := inc (3/20) x a (left d) ha h.1 h.2.1
  have g := inc (1/2) x a (right d) ha h.2.2.1 h.2.2.2
  unfold F slope curve offset
  linarith only [e,g]

theorem spline_sum {n : ℕ} (p : Cube n → ℝ) (T : Finset (Cube n))
    (hd : 1 ≤ T.card) (hn : T.card ≤ 7) (q : ℝ) (hq : 0 ≤ q) :
    (∑ u ∈ T, (F (p u + q/(T.card:ℝ))-F (p u))) ≤
      q * (slope T.card/T.card*(∑ u ∈ T, p u) + curve T.card/T.card*q + offset T.card) := by
  have hp : 0 < (T.card:ℝ) := by exact_mod_cast (show 0 < T.card by omega)
  refine (sum_le_sum (s := T) fun u _ =>
    recipient T.card hd hn (p u) (q/T.card) (div_nonneg hq hp.le)).trans_eq ?_
  rw [sum_add_distrib,← mul_sum,sum_const,nsmul_eq_mul]
  field_simp
  ring

/-- Use either the chord or a nonpositive derivative on the final piece.
Bounding the first hinge by a full square lets these two tests cover all q. -/
theorem envelope (A D C q : ℝ) (hq : q ≤ 1)
    (hd : 39/50 < D) (hu : D ≤ 39/50+611/250 ∨ (39/50+611/250 ≤ D ∧ A-117/500 ≤ 2*(D-39/50)*(1/2)))
    (mid : (A - 117/500)^2 ≤ 4*(D - 39/50)*(C - 351/20000))
    (last : A-D + 39/50*(1-3/20)^2 + 611/250*(1-1/2)^2 ≤ C) :
    A*q-D*q^2 + 39/50*hinge (3/20) q + 611/250*hinge (1/2) q ≤ C := by
  have low (x : ℝ) : A*x-D*x^2 + 39/50*(x-3/20)^2 ≤ C := by
    apply le_of_mul_le_mul_left _ (show 0 < 4*(D-39/50) by linarith only [hd])
    linarith only [mid,sq_nonneg (2*(D-39/50)*x-(A-117/500))]
  have ht : hinge (3/20) q ≤ (q-3/20)^2 := by
    unfold hinge
    rw [max_def]
    split
    · simp [sq_nonneg]
    · exact le_rfl
  rcases le_total q (1/2) with h|h
  · have e : hinge (1/2) q = 0 := by
      unfold hinge
      rw [max_eq_right (sub_nonpos.mpr h)]
      norm_num
    rw [e]
    linarith only [low q,ht]
  have e : hinge (1/2) q = (q-1/2)^2 := by
    unfold hinge
    rw [max_eq_left (sub_nonneg.mpr h)]
  rw [e]
  rcases hu with hu | ⟨hu,hb⟩
  case inr =>
    linarith only [ht,low (1/2),
      mul_le_mul_of_nonneg_right hb (sub_nonneg.mpr h),
      mul_nonneg (sub_nonneg.mpr hu) (sq_nonneg (q-1/2))]
  have z := mul_nonneg (sub_nonneg.mpr hu)
    (mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hq))
  linarith only [ht,z,mul_le_mul_of_nonneg_right (low (1/2)) (sub_nonneg.mpr hq),
    mul_le_mul_of_nonneg_right last (sub_nonneg.mpr h)]

end
end MetricWalk

namespace MetricWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

def axes {n : ℕ} (u w : Cube n) := univ.filter (fun i => u i ≠ w i)

def J : ℕ → ℝ
  | 0 => 0
  | 1 => 1222
  | 2 => 0
  | 3 => -928
  | 4 => -7424/5
  | 5 => -1856
  | 6 => -106057/50
  | _ => -2320

def K {n : ℕ} (u w : Cube n) := J (axes u w).card

theorem symmK {n : ℕ} (u w : Cube n) : K u w = K w u := by
  have h : axes u w = axes w u := by ext i; simp [axes,ne_comm]
  rw [K,K,h]

@[simp] theorem axes_self {n : ℕ} (u : Cube n) : axes u u = ∅ := by simp [axes]
@[simp] theorem zeroK {n : ℕ} (u : Cube n) : K u u = 0 := by simp [K,J]

theorem flip_card {n : ℕ} (v w : Cube n) (i : Fin n) :
    (axes (flipAt v i) w).card = if i ∈ axes v w then (axes v w).card - 1
      else (axes v w).card + 1 := by
  by_cases ha : i ∈ axes v w
  · rw [if_pos ha]
    have he : axes (flipAt v i) w = (axes v w).erase i := by
      ext j
      by_cases h : j = i
      · subst j
        have hx : v i ≠ w i := (mem_filter.mp ha).2
        cases hv : v i <;> cases hw : w i <;> simp [axes,flipAt_self,hv,hw] at hx ⊢
      simp [axes,h,flipAt_ne_coord v h]
    rw [he,card_erase_of_mem ha]
  rw [if_neg ha]
  have he : axes (flipAt v i) w = insert i (axes v w) := by
    ext j
    by_cases h : j = i
    · subst j
      have hx : v i = w i := by simpa [axes] using ha
      simp [axes,flipAt_self,hx]
    simp [axes,h,flipAt_ne_coord v h]
  rw [he,card_insert_of_notMem ha]

theorem edgeK {n : ℕ} (v : Cube n) (A : Finset (Fin n))
    (u : Cube n) (hu : u ∈ A.image (flipAt v)) : K v u = 1222 := by
  obtain ⟨i,_,rfl⟩ := mem_image.mp hu
  rw [symmK,K,flip_card,axes_self]
  simp [J]

theorem sameK {n : ℕ} (v : Cube n) (A : Finset (Fin n))
    {u w : Cube n} (hu : u ∈ A.image (flipAt v)) (hw : w ∈ A.image (flipAt v)) :
    K u w = 0 := by
  obtain ⟨i,_,rfl⟩ := mem_image.mp hu
  obtain ⟨j,_,rfl⟩ := mem_image.mp hw
  have h : (axes v (flipAt v j)).card = 1 := by
    have e : axes v (flipAt v j) = axes (flipAt v j) v := by ext k; simp [axes,ne_comm]
    rw [e,flip_card,axes_self]
    simp
  rw [K,flip_card,h]
  split <;> norm_num [J]

set_option maxHeartbeats 3800000 in
theorem matrix (d w h : ℕ) (hd : 1 ≤ d) (hn : d ≤ 7) (hw : 1 ≤ w) (hw' : w ≤ 7)
    (hh : h ≤ d) (hu : h ≤ w) :
    (h:ℝ) * (J (w-1) - J (w+1)) + d * (J (w+1) - J w) ≤ excess d := by
  have hv : (h:ℝ) ≤ min (d:ℝ) w := le_min (by exact_mod_cast hh) (by exact_mod_cast hu)
  have hp : 0 ≤ J (w-1) - J (w+1) := by interval_cases w <;> norm_num [J]
  refine le_trans (add_le_add_left (mul_le_mul_of_nonneg_right hv hp) _) ?_
  interval_cases d <;> interval_cases w <;> norm_num [min_def,J,excess]

theorem row {n : ℕ} (v w : Cube n) (A : Finset (Fin n))
    (hd : 1 ≤ A.card) (hn : n ≤ 7) (hne : w ≠ v) :
    (∑ u ∈ A.image (flipAt v), K u w) - (A.card:ℝ) * K v w ≤ excess A.card := by
  have hz : 1 ≤ (axes v w).card := by
    by_contra! hh
    have he : axes v w = ∅ := card_eq_zero.mp (by omega)
    apply hne
    funext i
    by_contra h
    have hi : i ∈ axes v w := mem_filter.mpr ⟨mem_univ _,Ne.symm h⟩
    simp [he] at hi
  have small (B : Finset (Fin n)) : B.card ≤ 7 :=
    (card_le_univ B).trans ((Fintype.card_fin n).le.trans hn)
  let B := A.filter (fun i => i ∈ axes v w)
  have sub : B ⊆ axes v w := fun _ hi => (mem_filter.mp hi).2
  have m := matrix A.card _ B.card hd (small A) hz (small _) (card_filter_le _ _) (Finset.card_le_card sub)
  let a := J ((axes v w).card-1)
  let b := J ((axes v w).card+1)
  have hs (i : Fin n) : K (flipAt v i) w =
      (if i ∈ axes v w then a-b else 0) + b := by
    rw [K,flip_card]
    split <;> simp [a,b]
  rw [sum_image (fun _ _ _ _ h => flipAt_inj v h)]
  simp_rw [hs]
  rw [sum_add_distrib,← sum_filter,sum_const,sum_const,nsmul_eq_mul,nsmul_eq_mul]
  unfold a b K
  unfold B at m
  linarith only [m]

def send {n : ℕ} (p : Cube n → ℝ) (v : Cube n) (T : Finset (Cube n)) (u : Cube n) :=
  if u = v then 0 else if u ∈ T then p u + p v / (T.card:ℝ) else p u

theorem effect {n : ℕ} (p : Cube n → ℝ) (v : Cube n) (T : Finset (Cube n))
    (hv : v ∉ T) (f : Cube n → ℝ → ℝ) :
    (∑ u, f u (send p v T u)) =
      (∑ u, f u (p u)) + (f v 0 - f v (p v)) +
        ∑ u ∈ T, (f u (p u + p v / (T.card:ℝ)) - f u (p u)) := by
  have h (u : Cube n) : f u (send p v T u) =
      f u (p u) + (if u = v then f u 0 - f u (p u) else 0) +
        (if u ∈ T then f u (p u + p v / (T.card:ℝ)) - f u (p u) else 0) := by
    by_cases he : u = v
    · subst u; simp [send,hv]
    by_cases hu : u ∈ T
    · simp [send,he,hu]
    · simp [send,he,hu]
  simp_rw [h]
  rw [sum_add_distrib,sum_add_distrib,sum_ite_eq',← sum_filter]
  simp

theorem linear {n : ℕ} (p : Cube n → ℝ) (v : Cube n) (T : Finset (Cube n))
    (hv : v ∉ T) (f : Cube n → ℝ) :
    (∑ u, send p v T u * f u) = (∑ u, p u * f u) - p v * f v +
      p v / (T.card:ℝ) * ∑ u ∈ T, f u := by
  rw [effect p v T hv (fun u x => x * f u),mul_sum]
  simp [add_mul,sub_eq_add_neg]

def weight {n : ℕ} (p : Cube n → ℝ) (v : Cube n) := ∑ u, p u * K v u

def pair {n : ℕ} (p r : Cube n → ℝ) := ∑ u, p u * weight r u

theorem pair_comm {n : ℕ} (p r : Cube n → ℝ) : pair p r = pair r p := by
  unfold pair weight
  simp_rw [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by rw [symmK]; ring

theorem vanish {n : ℕ} {p : Cube n → ℝ}
    (h : ∀ u w, p u ≠ 0 → p w ≠ 0 → K u w = 0) : pair p p = 0 := by
  apply sum_eq_zero
  intro u _
  by_cases hu : p u = 0
  · simp [hu]
  refine mul_eq_zero_of_right _ (sum_eq_zero fun w _ => ?_)
  by_cases hw : p w = 0
  · simp [hw]
  rw [h u w hu hw,mul_zero]

def pot {n : ℕ} (p : Cube n → ℝ) := (∑ u, F (p u)) + pair p p / 2000

def nextSet {n : ℕ} (O : AUSO n) (v : Cube n) :=
  (outIdx O v).image (flipAt v)

theorem count_next {n : ℕ} (O : AUSO n) (v : Cube n) :
    (nextSet O v).card = (outIdx O v).card :=
  card_image_of_injective _ (fun _ _ h => flipAt_inj v h)

theorem ahead {n : ℕ} {O : AUSO n} {v w : Cube n} (hw : w ∈ nextSet O v) :
    (topoRank O v).val < (topoRank O w).val ∧ parity w = !(parity v) := by
  obtain ⟨i,hi,rfl⟩ := mem_image.mp hw
  exact ⟨topoRank_lt_of_orient O ((mem_outIdx_iff O v i).mp hi),parity_flipAt v i⟩

theorem next_exp {n : ℕ} (O : AUSO n) (v : Cube n) (hd : (outIdx O v).card ≠ 0) :
    expSteps O v = 1 + (∑ u ∈ nextSet O v, expSteps O u) / ((nextSet O v).card:ℝ) := by
  rw [expSteps_bellman O hd,count_next]
  unfold nextSet
  rw [sum_image (fun _ _ _ _ h => flipAt_inj v h)]

theorem terminal {n : ℕ} (O : AUSO n) (p : Cube n → ℝ) (hp : ∑ u, p u = 1)
    (hs : ∀ u, u ≠ globalSink O → p u = 0) :
    (∑ u, p u * expSteps O u) + F 1 = pot p := by
  have hsum (g : Cube n → ℝ → ℝ) (h : ∀ u, g u 0 = 0) :
      (∑ u, g u (p u)) = g (globalSink O) (p (globalSink O)) :=
    sum_eq_single (globalSink O) (fun u _ hu => by rw [hs u hu,h]) (by simp)
  have h1 : p (globalSink O) = 1 := (hsum (fun _ x => x) (by simp)).symm.trans hp
  have he := expSteps_eq_zero_of_card_zero O
    ((card_outIdx_eq_zero_iff O (globalSink O)).mpr rfl)
  have hpair : pair p p = 0 := by
    apply vanish
    intro u w hu hw
    have a : u = globalSink O := by by_contra h; exact hu (hs _ h)
    have b : w = globalSink O := by by_contra h; exact hw (hs _ h)
    rw [a,b,zeroK]
  unfold pot
  rw [hsum (fun u x => x * expSteps O u) (by simp),hsum (fun _ x => F x) (by simp),
    h1,he,hpair]
  ring

end
end MetricWalk

/-! We call the immediate successors of any vertex siblings. Each pair
shares a processed common neighbor. While three or more siblings remain,
spread_rank gives the earliest sibling at least two outgoing edges, so
sharper saves a degree-dependent coefficient times the product of masses on each such pair. -/

namespace SiblingWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO MetricWalk
noncomputable section

theorem separate {n : ℕ} (O : AUSO n) (v w : Cube n) (S : Finset (Fin n))
    (hfix : ∀ i ∉ S, w i = v i) (hori : ∀ i ∈ S, O.orient w i = O.orient v i) :
    w = v := by
  let p : Fin n → Option Bool := fun i => if i ∈ S then none else some (v i)
  obtain ⟨u,_,uniq⟩ := (isUSO_reverseSet (uso_of_auso O) (outIdx O v)).2 p
  have claim (a : Cube n) (ha : ∀ i ∉ S, a i = v i)
      (ho : ∀ i ∈ S, O.orient a i = O.orient v i) : a = u := by
    apply uniq
    constructor
    · intro i b hb
      by_cases hi : i ∈ S
      · simp [p,hi] at hb
      simp [p,hi] at hb
      exact (ha i hi).trans hb
    intro i hi
    have he : i ∈ S := by simpa [p] using hi
    simp only [reverseSet,mem_outIdx_iff,ho i he]
    cases O.orient v i <;> simp
  exact (claim w hfix hori).trans (claim v (fun _ _ => rfl) (fun _ _ => rfl)).symm

theorem square {n : ℕ} (O : AUSO n) (v : Cube n) {i j : Fin n} (hne : i ≠ j)
    {b : Bool} (hi : O.orient v i = b) (hj : O.orient v j = b) :
    O.orient (flipAt v i) j = b ∨ O.orient (flipAt v j) i = b := by
  by_contra! h
  have hf (p : Bool) (hp : p ≠ b) : (!p) = b := by cases p <;> cases b <;> first | rfl | exact False.elim (hp rfl)
  have es : flipAt (flipAt v i) j = v := by
    apply separate O v _ {i,j}
    · intro k hk
      simp only [Finset.mem_insert,Finset.mem_singleton,not_or] at hk
      rw [flipAt_ne_coord _ hk.2,flipAt_ne_coord _ hk.1]
    intro k hk
    rcases Finset.mem_insert.mp hk with rfl | h'
    · rw [flipAt_comm v _ _,O.consistent,hf _ h.2,hi]
    obtain rfl := Finset.mem_singleton.mp h'
    rw [O.consistent,hf _ h.1,hj]
  have e := congrFun es i
  rw [flipAt_ne_coord _ hne,flipAt_self] at e
  cases he : v i <;> simp [he] at e

theorem back {n : ℕ} (O : AUSO n) {v : Cube n} {i : Fin n} (hi : O.orient v i = false) :
    (topoRank O (flipAt v i)).val < (topoRank O v).val := by
  have h := topoRank_lt_of_orient O (show O.orient (flipAt v i) i = true by
    rw [O.consistent,hi]; rfl)
  rwa [flipAt_involutive] at h

theorem first {n : ℕ} (O : AUSO n) (v : Cube n) {i j : Fin n} (hne : i ≠ j)
    (hi : i ∈ outIdx O v) (hj : j ∈ outIdx O v)
    (hr : (topoRank O (flipAt v i)).val ≤ (topoRank O (flipAt v j)).val) :
    j ∈ outIdx O (flipAt v i) := by
  rw [mem_outIdx_iff] at hi hj ⊢
  rcases square O v hne hi hj with h|h
  · exact h
  by_contra hn
  have h' : O.orient (flipAt v i) j = false := by exact Bool.eq_false_iff.mpr hn
  have t := topoRank_lt_of_orient O h
  have t' := back O h'
  rw [flipAt_comm v _ _] at t'
  exact (not_lt_of_ge hr) (t.trans t')

theorem two_axes {n : ℕ} (v : Cube n) {i j : Fin n} (hne : i ≠ j) :
    axes (flipAt v i) (flipAt v j) = {i,j} := by
  ext k
  by_cases hi : k = i
  · subst k
    simp [axes,flipAt_self,flipAt_ne_coord v hne]
  by_cases hj : k = j
  · subst k
    simp [axes,flipAt_self,flipAt_ne_coord v hne.symm]
  simp [axes,hi,hj,flipAt_ne_coord v hi,flipAt_ne_coord v hj]

theorem spread_rank {n : ℕ} (O : AUSO n) {s v : Cube n} {R : Finset (Cube n)}
    (hr : R ⊆ nextSet O s) (hv : v ∈ R)
    (ht : ∀ w ∈ R, (topoRank O v).val ≤ (topoRank O w).val) :
    (R.erase v).card ≤ (outIdx O v).card := by
  have sub : R.erase v ⊆ (outIdx O v).image (flipAt s) := by
    intro w hw
    obtain ⟨i,hi,rfl⟩ := mem_image.mp (hr hv)
    obtain ⟨j,hj,rfl⟩ := mem_image.mp (hr (mem_of_mem_erase hw))
    have hne : i ≠ j := fun e => (mem_erase.mp hw).1 (by rw [e])
    exact mem_image.mpr ⟨j,first O s hne hi hj (ht _ (mem_of_mem_erase hw)),rfl⟩
  exact (Finset.card_le_card sub).trans (card_image_le)

def saving : ℕ → ℝ
  | 2 => 2150/2000
  | 3 => 3418/3000
  | 4 => 3790/4000
  | 5 => 4346/5000
  | 6 => 5009/6000
  | 7 => 5739/7000
  | _ => 0

theorem saving_nonneg (d : ℕ) : 0 ≤ saving d := by
  unfold saving
  split <;> norm_num

theorem sharper {n : ℕ} (O : AUSO n) {s v w : Cube n} (hs : v ∈ nextSet O s)
    (hw : w ∈ nextSet O s) (hne : w ≠ v)
    (hd : 1 ≤ (outIdx O v).card) (hu : (outIdx O v).card ≤ 7) :
    (∑ u ∈ nextSet O v, K u w) - (outIdx O v).card * K v w ≤
      excess (outIdx O v).card - 1000*saving (outIdx O v).card*(outIdx O v).card := by
  have hz := sameK s (outIdx O s) hs hw
  rw [hz,mul_zero,sub_zero]
  obtain ⟨i,hi,rfl⟩ := mem_image.mp hs
  obtain ⟨j,hj,rfl⟩ := mem_image.mp hw
  have hn : i ≠ j := fun e => hne (by rw [e])
  let A := outIdx O (flipAt s i)
  have hni : i ∉ A := by
    rw [show A = outIdx O (flipAt s i) from rfl,mem_outIdx_iff,O.consistent,
      (mem_outIdx_iff O s i).mp hi]
    decide
  have h (k : Fin n) (hk : k ∈ A) :
      K (flipAt (flipAt s i) k) (flipAt s j) =
        (if k = j then (2150:ℝ) else 0) - 928 := by
    have hki : k ≠ i := fun e => hni (e ▸ hk)
    rw [K,flip_card,two_axes s hn]
    by_cases hkj : k = j <;> norm_num [hn,hki,hkj,J]
  change (∑ u ∈ A.image (flipAt (flipAt s i)), K u (flipAt s j)) ≤
    excess A.card - 1000*saving A.card*A.card
  rw [sum_image (fun _ _ _ _ e => flipAt_inj _ e),sum_congr rfl h,sum_sub_distrib,
    sum_ite_eq',sum_const,nsmul_eq_mul]
  have b (d : ℕ) (h1 : 1 ≤ d) (h2 : d ≤ 7) :
      2150 - (d:ℝ)*928 ≤ excess d - 1000*saving d*d := by
    interval_cases d <;> norm_num [excess,saving]
  refine le_trans ?_ (b A.card hd hu)
  split <;> linarith

theorem transferS {n : ℕ} (p : Cube n → ℝ) (v : Cube n) (T : Finset (Cube n))
    (hd : 1 ≤ T.card) (hn : n ≤ 7) (hp : ∑ u, p u = 1) (h0 : ∀ u, 0 ≤ p u)
    (A : Finset (Fin n)) (hT : T = A.image (flipAt v))
    (W : Finset (Cube n)) (hW : ∀ w ∈ W, w ≠ v ∧ w ∉ T ∧
      (∑ u ∈ T, K u w) - T.card * K v w ≤ excess T.card - 1000 * saving T.card * T.card) :
    (∑ u ∈ T, weight p u) - (T.card:ℝ) * weight p v ≤
      excess T.card * (1 - p v - ∑ u ∈ T, p u) +
        1222 * T.card * (p v - ∑ u ∈ T, p u) - 1000 * saving T.card * T.card * (∑ w ∈ W, p w) := by
  have hc : T.card = A.card := by
    rw [hT,card_image_of_injective _ (fun _ _ h => flipAt_inj v h)]
  have hv : v ∉ T := by
    rw [hT]
    intro h
    obtain ⟨i,_,hi⟩ := mem_image.mp h
    exact flipAt_ne v i hi
  have hK (u : Cube n) (hu : u ∈ T) : K v u = 1222 :=
    edgeK v A u (hT ▸ hu)
  have bound (w : Cube n) :
      (∑ u ∈ T, p w * K u w) - (T.card:ℝ) * (p w * K v w) ≤
        excess T.card * (p w - (if w = v then p w else 0) - (if w ∈ T then p w else 0)) +
        1222 * T.card * ((if w = v then p w else 0) - (if w ∈ T then p w else 0)) -
        1000 * saving T.card * T.card * (if w ∈ W then p w else 0) := by
    rw [← mul_sum]
    by_cases h : w ∈ W
    · obtain ⟨a,b,c⟩ := hW w h
      rw [if_neg a,if_neg b,if_pos h]
      linarith only [mul_le_mul_of_nonneg_left c (h0 w)]
    rw [if_neg h,mul_zero,sub_zero]
    by_cases e : w = v
    · subst w
      have he : (∑ u ∈ T, K u v) = T.card * (1222:ℝ) := by
        rw [sum_congr rfl (fun u hu => (symmK u v).trans (hK u hu)),sum_const,nsmul_eq_mul]
      rw [he,zeroK,if_pos rfl,if_neg hv]
      exact le_of_eq (by ring)
    rw [if_neg e]
    by_cases hw : w ∈ T
    · have hz : ∑ u ∈ T, K u w = 0 := sum_eq_zero fun u hu =>
        sameK v A (hT ▸ hu) (hT ▸ hw)
      rw [hz,hK w hw,if_pos hw]
      exact le_of_eq (by ring)
    rw [if_neg hw]
    have m := row v w A (hc ▸ hd) hn e
    rw [← hc,← hT] at m
    linarith only [mul_le_mul_of_nonneg_left m (h0 w)]
  unfold weight
  rw [sum_comm,mul_sum,← sum_sub_distrib]
  refine (sum_le_sum (s := univ) fun w _ => bound w).trans_eq ?_
  rw [sum_sub_distrib, sum_add_distrib,← mul_sum,← mul_sum,← mul_sum,sum_sub_distrib,sum_sub_distrib,sum_sub_distrib,
    hp,sum_ite_eq',← sum_filter,← sum_filter]
  simp

theorem changeS {n : ℕ} (p : Cube n → ℝ) (v : Cube n) (T : Finset (Cube n))
    (hv : v ∉ T) (hd : 1 ≤ T.card) (hn : n ≤ 7) (hp : ∑ u, p u = 1)
    (h0 : ∀ u, 0 ≤ p u) (A : Finset (Fin n)) (hT : T = A.image (flipAt v))
    (W : Finset (Cube n)) (hW : ∀ w ∈ W, w ≠ v ∧ w ∉ T ∧
      (∑ u ∈ T, K u w) - T.card * K v w ≤ excess T.card - 1000 * saving T.card * T.card) :
    pair (send p v T) (send p v T) / 2000 + saving T.card * p v * (∑ w ∈ W, p w) ≤ pair p p / 2000 +
      p v * (extra T.card * (1 - p v - ∑ u ∈ T, p u) - 1222/1000 * ∑ u ∈ T, p u) := by
  have hdp : 0 < (T.card:ℝ) := by exact_mod_cast (show 0 < T.card by omega)
  have hK (u : Cube n) (hu : u ∈ T) : K v u = 1222 := edgeK v A u (hT ▸ hu)
  have add (r : Cube n → ℝ) : pair (send p v T) r =
      pair p r - p v * weight r v + p v / (T.card:ℝ) * ∑ u ∈ T, weight r u :=
    linear p v T hv (weight r)
  have src : weight (send p v T) v = weight p v + 1222 * p v := by
    unfold weight
    rw [linear p v T hv (K v),zeroK,mul_zero,sub_zero,sum_congr rfl hK,sum_const,nsmul_eq_mul]
    field_simp
  have dst (u : Cube n) (hu : u ∈ T) : weight (send p v T) u = weight p u - 1222 * p v := by
    unfold weight
    rw [linear p v T hv (K u),symmK u v,hK u hu,
      sum_eq_zero (s := T) (fun i hi => sameK v A (hT ▸ hu) (hT ▸ hi)),mul_zero,add_zero,mul_comm (p v)]
  have hsum : (∑ u ∈ T, weight (send p v T) u) =
      (∑ u ∈ T, weight p u) - T.card * (1222 * p v) := by
    rw [sum_congr rfl dst,sum_sub_distrib,sum_const,nsmul_eq_mul]
  rw [add,MetricWalk.pair_comm p (send p v T),add,src,hsum]
  have h := mul_le_mul_of_nonneg_left (transferS p v T hd hn hp h0 A hT W hW) (h0 v)
  unfold extra
  field_simp
  linarith only [h]

def increment : ℕ → ℝ
  | 1 => 398/1000
  | 2 => 665/1000
  | 3 => 831/1000
  | 4 => 954/1000
  | 5 => 1055/1000
  | 6 => 1150/1000
  | _ => 0

def rate : ℕ → ℝ
  | 0 => 0
  | k+1 => rate k + increment k

def bonus (k : ℕ) (q : ℝ) : ℝ := rate k * q

theorem rise (k : ℕ) : rate (k+1) = rate k + increment k := by rw [rate]

theorem no_bonus (k : ℕ) (hk : k ≤ 1) (q : ℝ) : bonus k q = 0 := by
  interval_cases k <;> norm_num [bonus,rate,increment]


end
end SiblingWalk
/-! Every transfer leaves a family of equal shares. Debit the bonus
on those shares when a family shrinks. Even the transition from two
members to one can pay a bonus. At degree one the surviving member's
mass is disjoint from the sender and its only recipient. -/

namespace FamilyWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO MetricWalk SiblingWalk
noncomputable section

def costR : ℕ → ℝ
  | 1 => 1104609/1000000
  | 2 => 436181/1000000
  | 3 => 237203/1000000
  | 4 => 157753/1000000
  | 5 => 120047/1000000
  | 6 => 99120/1000000
  | 7 => 85875/1000000
  | _ => 0

def credit (d : ℕ) (q : ℝ) := if d = 1 then (398:ℝ)/1000 else saving d*q

theorem credit_nonneg (d : ℕ) {q : ℝ} (hq : 0 ≤ q) : 0 ≤ credit d q := by
  unfold credit
  split
  · norm_num
  exact mul_nonneg (saving_nonneg d) hq

def adjustment (d : ℕ) (q : ℝ) (k : ℕ) := increment k - credit d q*k

/-- At degree one, bound the change using the maximum slope of F. -/
theorem lastSlope (q y : ℝ) (hy : 0 ≤ y) :
    F (y+q) - F q ≤ 1339/500*y := by
  have h := inc (3/20) q y 1 hy (by norm_num) le_rfl
  have g := inc (1/2) q y 1 hy (by norm_num) le_rfl
  rw [add_comm y q]
  unfold F
  linarith only [h,g]

theorem floorF (y : ℝ) (hu : y ≤ 1) :
    611/500*y^2 + 57/125*y - 25967/1000000 ≤ F y := by
  unfold F hinge
  by_cases h : 1/2 ≤ y
  · rw [max_eq_left (show 0 ≤ y - 3/20 by linarith),max_eq_left (sub_nonneg.mpr h)]
    linarith only [h, mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hu)]
  rw [max_eq_right (show y - 1/2 ≤ 0 by linarith)]
  rcases le_total y (3/20) with a|a
  · rw [max_eq_right (sub_nonpos.mpr a)]
    linarith only [sq_nonneg (y-114/1001)]
  rw [max_eq_left (sub_nonneg.mpr a)]
  linarith only [a, sq_nonneg (y-3/20)]

/-- When only the sink and its predecessor remain, q+y=1 and the
unused mass in the last transfer vanishes. -/
def closeCredit : ℝ := 7864/100000

theorem lone (q y w : ℝ) (hy : 0 ≤ y) (hu : y ≤ 1) (hw : w ≤ 1-q-y)
    (c : ℝ) (hc : c = 0 ∨ (q+y = 1 ∧ c = closeCredit)) :
    q + (F (y+q) - F y) - F q + q*(611/500*(1-q-y) - 611/500*y) +
      398/1000*w + c ≤ costR 1 := by
  rw [costR]
  rcases hc with rfl|⟨h,rfl⟩
  · linarith only [lastSlope q y hy, floorF y hu, hw, sq_nonneg (q+y-456/611)]
  unfold closeCredit
  linarith only [lastSlope q y hy, floorF y hu, hw, h, congrArg (fun x : ℝ => x^2) h]

/- For fixed d and sender mass q we only need the maximum over
k = 0,...,d. The k = 0 choice always supplies a nonnegative adjustment. -/
set_option maxHeartbeats 9000000 in
theorem capR (d : ℕ) (hd : 2 ≤ d) (hn : d ≤ 7) (k : ℕ) (hk : k ≤ d)
    (q y : ℝ) (hq : 0 ≤ q) (h1 : q ≤ 1) (hy : 0 ≤ y) :
    q - F q + q * (MetricWalk.slope d/d*y + curve d/d*q + offset d) +
      q * (extra d * (1-q-y) - 611/500*y) + adjustment d q k*q ≤
      costR d + bonus d (q/d) := by
  let A := 1+extra d+offset d - rate d/d + increment k
  let D := 403/125+extra d-curve d/d+saving d*k
  have h : MetricWalk.slope d/d ≤ 611/500+extra d ∧
      39/50 < D ∧ (D ≤ 39/50+611/250 ∨ (39/50+611/250 ≤ D ∧ A-117/500 ≤ 2*(D-39/50)*(1/2))) ∧
      (A - 117/500)^2 ≤ 4*(D - 39/50)*(costR d - 351/20000) ∧
      A-D + 39/50*(1-3/20)^2 + 611/250*(1-1/2)^2 ≤ costR d := by
    unfold A D
    interval_cases d <;> interval_cases k <;> norm_num [MetricWalk.slope,curve,offset,left,right,
      costR,extra,excess,rate,increment,saving]
  have e := envelope A D (costR d) q h1 h.2.1 h.2.2.1 h.2.2.2.1 h.2.2.2.2
  unfold A D at e
  unfold F bonus adjustment
  rw [credit,if_neg (show d ≠ 1 by omega)]
  rw [show rate d * (q/(d:ℝ)) = rate d/(d:ℝ)*q by ring]
  linarith only [e,mul_le_mul_of_nonneg_right h.1 (mul_nonneg hq hy)]

theorem localR {n : ℕ} (p : Cube n → ℝ) (v : Cube n) (T : Finset (Cube n))
    (hv : v ∉ T) (hd : 1 ≤ T.card) (hn : T.card ≤ 7)
    (hp : ∑ u, p u = 1) (h0 : ∀ u, 0 ≤ p u)
    (hsmall : n ≤ 7) (A : Finset (Fin n)) (hT : T = A.image (flipAt v))
    (W : Finset (Cube n)) (hW : ∀ w ∈ W, w ≠ v ∧ w ∉ T ∧
      (∑ u ∈ T, K u w) - T.card * K v w ≤ excess T.card - 1000 * saving T.card * T.card)
    (k : ℕ) (hk : k ≤ T.card) (c : ℝ)
    (hc : c = 0 ∨ (T.card = 1 ∧ p v + (∑ u ∈ T, p u) = 1 ∧ c = closeCredit)) :
    p v + pot (send p v T) + credit T.card (p v) * (∑ w ∈ W, p w) +
      adjustment T.card (p v) k*p v + c ≤ costR T.card + pot p + bonus T.card (p v/T.card) := by
  have hdp : 0 < (T.card:ℝ) := by exact_mod_cast (show 0 < T.card by omega)
  let y := ∑ u ∈ T, p u
  have hy : 0 ≤ y := sum_nonneg fun _ _ => h0 _
  have hq : p v ≤ 1 := (single_le_sum (s := univ) (f := p)
    (fun u _ => h0 u) (mem_univ v)).trans_eq hp
  unfold pot
  rw [effect p v T hv (fun _ x => F x),F_zero]
  have g := changeS p v T hv hd hsmall hp h0 A hT W hW
  by_cases h1 : T.card = 1
  · obtain ⟨u,hu⟩ := Finset.card_eq_one.mp h1
    have huw : u ∉ W := fun hw => (hW u hw).2.1 (by simp [hu])
    have hvw : v ∉ W := fun hw => (hW v hw).1 rfl
    have hne : v ≠ u := by intro he; apply hv; simp [hu,he]
    have htotal : ∑ w ∈ insert v (insert u W), p w ≤ 1 :=
      (sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun w _ _ => h0 w)).trans_eq hp
    rw [sum_insert (by simp [hne,hvw]),sum_insert huw] at htotal
    have hupper : p u ≤ 1 := (single_le_sum (s := univ) (f := p)
      (fun w _ => h0 w) (mem_univ u)).trans_eq hp
    have hh := lone (p v) (p u) (∑ w ∈ W, p w) (h0 u) hupper (by linarith only [htotal]) c (by
      rcases hc with hc|hc
      · exact Or.inl hc
      exact Or.inr ⟨by simpa only [hu,sum_singleton] using hc.2.1,hc.2.2⟩)
    have had : adjustment T.card (p v) k = 0 := by
      rw [h1] at hk ⊢
      interval_cases k <;> norm_num [adjustment,increment,credit]
    rw [had, no_bonus T.card h1.le _, h1]
    rw [h1] at g
    simp only [hu,sum_singleton,Nat.cast_one,div_one] at g ⊢
    norm_num [extra,excess,saving,credit] at g ⊢
    linarith only [hh,g]
  rw [hc.resolve_right (fun h => h1 h.1),add_zero]
  have z := spline_sum p T hd hn (p v) (h0 v)
  have c := capR T.card (by omega) hn k hk (p v) y (h0 v) hq hy
  rw [credit,if_neg h1]
  unfold y at c
  linarith only [z,c,g]

noncomputable def qualified {n : ℕ} (v : Cube n) (T : Finset (Cube n)) := by
  classical
  exact univ.filter (fun w => w ≠ v ∧ w ∉ T ∧
    (∑ u ∈ T, K u w) - T.card * K v w ≤ excess T.card - 1000 * saving T.card * T.card)

theorem debit {n : ℕ} (O : AUSO n)
    (s v : Cube n) (p : Cube n → ℝ) (q : ℝ) (hq : 0 ≤ q)
    (hpv : 0 ≤ p v)
    (R : Finset (Cube n)) (hr : R ⊆ nextSet O s)
    (ht : ∀ w ∈ R, (topoRank O v).val ≤ (topoRank O w).val)
    (hu : (nextSet O v).card ≤ 7) (g : ℝ) (hg : 0 ≤ g)
    (hmax : ∀ k ≤ (nextSet O v).card, adjustment (nextSet O v).card (p v) k ≤ g) :
    bonus R.card q ≤ bonus (R.erase v).card q +
      credit (nextSet O v).card (p v) *
        (∑ w ∈ qualified v (nextSet O v), if w ∈ R then q else 0) +
      g * (if v ∈ R then q else 0) := by
  have hcoef := credit_nonneg (nextSet O v).card hpv
  by_cases e : v ∈ R ∧ 2 ≤ R.card
  · obtain ⟨he,hr3⟩ := e
    have size := spread_rank O hr he ht
    have cn := card_erase_of_mem he
    have d2 : 1 ≤ (outIdx O v).card := by omega
    have hW (w : Cube n) (hw : w ∈ R.erase v) :
        w ≠ v ∧ w ∉ nextSet O v ∧
        (∑ u ∈ nextSet O v, K u w) - (nextSet O v).card * K v w ≤
          excess (nextSet O v).card - 1000 * saving (nextSet O v).card * (nextSet O v).card := by
      obtain ⟨hne,hwr⟩ := mem_erase.mp hw
      refine ⟨hne,?_,?_⟩
      · intro hy
        have a := edgeK v (outIdx O v) w hy
        have b := sameK s (outIdx O s) (hr he) (hr hwr)
        linarith only [a,b]
      rw [count_next] at hu ⊢
      exact sharper O (hr he) (hr hwr) hne d2 hu
    have sub : R.erase v ⊆ qualified v (nextSet O v) :=
      fun w hw => mem_filter.mpr ⟨mem_univ _,hW w hw⟩
    have masses : (R.erase v).card*q ≤
        ∑ w ∈ qualified v (nextSet O v), if w ∈ R then q else 0 := by
      have z := sum_le_sum_of_subset_of_nonneg sub
        (f := fun w => if w ∈ R then q else 0) (fun _ _ _ => by split <;> positivity)
      have eq (w : Cube n) (hw : w ∈ R.erase v) : (if w ∈ R then q else 0) = q :=
        if_pos (mem_of_mem_erase hw)
      rw [sum_congr rfl eq,sum_const,nsmul_eq_mul] at z
      exact z
    have upper := hmax (R.erase v).card (by rw [count_next]; exact size)
    unfold adjustment at upper
    have eq := rise (R.erase v).card
    rw [show (R.erase v).card+1 = R.card by omega] at eq
    rw [if_pos he]
    unfold bonus
    rw [eq]
    linarith only [mul_le_mul_of_nonneg_right upper hq,
      mul_le_mul_of_nonneg_left masses hcoef]
  have he : bonus R.card q = bonus (R.erase v).card q := by
    by_cases h : v ∈ R
    · have hh : ¬2 ≤ R.card := fun a => e ⟨h,a⟩
      have := card_erase_of_mem h
      rw [no_bonus _ (by omega) q,no_bonus _ (by omega) q]
    rw [erase_eq_of_notMem h]
  rw [he]
  exact (le_add_of_nonneg_right (mul_nonneg hcoef (sum_nonneg fun _ _ =>
    by split <;> positivity))).trans
      (le_add_of_nonneg_right (mul_nonneg hg (by split <;> positivity)))

set_option maxHeartbeats 2000000 in

theorem sweepR {n : ℕ} (O : AUSO n) (hn : n ≤ 7)
    (S : Finset (Cube n))
    (p : Cube n → ℝ) (hp : ∑ u, p u = 1) (h0 : ∀ u, 0 ≤ p u)
    (hs : ∀ u, u ∉ S → u ≠ globalSink O → p u = 0)
    (hnos : globalSink O ∉ S)
    (hclosed : ∀ v ∈ S, ∀ w, (topoRank O v).val < (topoRank O w).val →
      w ≠ globalSink O → w ∈ S)
    (I : Type) [Fintype I] (s : I → Cube n) (q : I → ℝ) (hq : ∀ i, 0 ≤ q i)
    (R : I → Finset (Cube n)) (hr : ∀ i, R i ⊆ nextSet O (s i))
    (hpay : ∀ u, (∑ i, if u ∈ R i then q i else 0) ≤ p u)
    (hR : ∀ i, ∀ u ∈ R i, u ≠ globalSink O → u ∈ S) :
    (∑ u, p u * expSteps O u) + F 1 + (∑ i, bonus (R i).card (q i)) +
      (if S = ∅ then 0 else closeCredit) ≤
      (∑ u ∈ S, costR (outIdx O u).card) + pot p := by
  classical
  induction S using Finset.strongInductionOn generalizing p I with
  | _ S ih =>
    rcases S.eq_empty_or_nonempty with e | hS
    · subst S
      have hg (i : I) : bonus (R i).card (q i) = 0 := by
        have hsub : R i ⊆ {globalSink O} := by
          intro u hu
          rw [Finset.mem_singleton]
          exact Classical.byContradiction fun he => notMem_empty _ (hR i u hu he)
        have hsize := Finset.card_le_card hsub
        rw [Finset.card_singleton] at hsize
        exact no_bonus _ (by omega) _
      rw [if_pos rfl, add_zero, sum_empty,zero_add,sum_eq_zero (fun i _ => hg i),add_zero]
      exact (terminal O p hp (fun u hu => hs u (notMem_empty _) hu)).le
    obtain ⟨v,hv,hmin⟩ := exists_min_image S (fun u => (topoRank O u).val) hS
    have hd : (outIdx O v).card ≠ 0 := fun h => hnos
      (((card_outIdx_eq_zero_iff O v).mp h) ▸ hv)
    let T := nextSet O v
    have hl : 1 ≤ T.card := by unfold T; rw [count_next]; omega
    have hm : T.card ≤ 7 := by
      unfold T
      rw [count_next]
      exact ((card_le_univ _).trans_eq (Fintype.card_fin n)).trans hn
    have hd' : 0 < (T.card:ℝ) := by exact_mod_cast (show 0 < T.card by omega)
    have hvt : v ∉ T := fun h => (lt_irrefl _) (ahead h).1
    have hp' := linear p v T hvt (fun _ => 1)
    simp only [mul_one,sum_const,nsmul_eq_mul,hp,div_mul_cancel₀ _ hd'.ne',sub_add_cancel] at hp'
    have h0' (u : Cube n) : 0 ≤ send p v T u := by
      unfold send
      split
      · exact le_rfl
      split
      · exact add_nonneg (h0 _) (div_nonneg (h0 _) hd'.le)
      exact h0 _
    have hs' (u : Cube n) (hu : u ∉ S.erase v) (hg : u ≠ globalSink O) :
        send p v T u = 0 := by
      by_cases he : u = v
      · simp [send,he]
      have h : u ∉ S := fun h => hu (mem_erase.mpr ⟨he,h⟩)
      have ht : u ∉ T := fun hx => h (hclosed v hv u (ahead hx).1 hg)
      simp [send,he,ht,hs u h hg]
    have hc (u : Cube n) (hu : u ∈ S.erase v) (w : Cube n)
        (hw : (topoRank O u).val < (topoRank O w).val) (hg : w ≠ globalSink O) :
        w ∈ S.erase v := by
      have hh := (mem_erase.mp hu).2
      refine mem_erase.mpr ⟨?_,hclosed u hh w hw hg⟩
      intro he
      subst w
      exact (not_lt_of_ge (hmin u hh)) hw
    have ht (i : I) (w : Cube n) (hw : w ∈ R i) :
        (topoRank O v).val ≤ (topoRank O w).val := by
      by_cases hg : w = globalSink O
      · rw [hg,topoRank_globalSink]
        have := (topoRank O v).isLt
        omega
      exact hmin w (hR i w hw hg)
    let W := qualified v T
    obtain ⟨k,hk,hmax⟩ := exists_max_image (range (T.card+1)) (adjustment T.card (p v))
      ⟨0,mem_range.mpr (by omega)⟩
    let g := adjustment T.card (p v) k
    have hgmax (j : ℕ) (hj : j ≤ T.card) : adjustment T.card (p v) j ≤ g :=
      hmax j (mem_range.mpr (Nat.lt_succ_of_le hj))
    have hg : 0 ≤ g := by
      simpa [adjustment,increment] using hgmax 0 (Nat.zero_le _)
    have all := sum_le_sum (s := univ) fun i _ =>
      debit O (s i) v p (q i) (hq i) (h0 v) (R i) (hr i) (ht i) hm g hg hgmax
    have swap : (∑ i, ∑ w ∈ W, if w ∈ R i then q i else 0) =
        ∑ w ∈ W, ∑ i, if w ∈ R i then q i else 0 := sum_comm
    rw [sum_add_distrib,sum_add_distrib,← mul_sum,← mul_sum,swap] at all
    have bound := mul_le_mul_of_nonneg_left (hpay v) hg
    have bound' := mul_le_mul_of_nonneg_left (sum_le_sum (s := W) fun w _ => hpay w)
      (credit_nonneg T.card (h0 v))
    let c := if S.erase v = ∅ then closeCredit else 0
    have ready : c = 0 ∨
        (T.card = 1 ∧ p v + (∑ u ∈ T, p u) = 1 ∧ c = closeCredit) := by
      by_cases he : S.erase v = ∅
      · have e : T ⊆ {globalSink O} := by
          intro u hu
          rw [Finset.mem_singleton]
          by_contra hu'
          have a := hclosed v hv u (ahead (show u ∈ nextSet O v from hu)).1 hu'
          have b : u ≠ v := by rintro rfl; exact hvt hu
          exact notMem_empty u (he ▸ (mem_erase.mpr ⟨b,a⟩ : u ∈ S.erase v))
        have ee : T = {globalSink O} := eq_of_subset_of_card_le e (by simpa using hl)
        refine Or.inr ⟨by rw [ee,Finset.card_singleton],?_,if_pos he⟩
        rw [← sum_insert hvt, ← hp]
        apply sum_subset (subset_univ _)
        intro u _ hu
        have ne : u ≠ v := fun h => hu (mem_insert.mpr (Or.inl h))
        apply hs u
        · intro a
          exact notMem_empty u (he ▸ (mem_erase.mpr ⟨ne,a⟩ : u ∈ S.erase v))
        · rintro rfl
          exact hu (mem_insert.mpr (Or.inr (by rw [ee]; simp)))
      · exact Or.inl (if_neg he)
    have z := localR p v T hvt hl hm hp h0 hn (outIdx O v) rfl W
      (fun w hw => (mem_filter.mp hw).2) k (Nat.le_of_lt_succ (mem_range.mp hk)) c ready
    let s' : Option I → Cube n := fun i => i.elim v s
    let q' : Option I → ℝ := fun i => i.elim (p v/T.card) q
    let R' : Option I → Finset (Cube n) := fun i => i.elim T (fun j => (R j).erase v)
    have hq' : ∀ i, 0 ≤ q' i := by
      rintro (_ | i)
      · exact div_nonneg (h0 _) hd'.le
      exact hq i
    have hr' : ∀ i, R' i ⊆ nextSet O (s' i) := by
      rintro (_ | i)
      · exact fun _ h => h
      exact fun _ h => hr i (mem_of_mem_erase h)
    have hpay' (w : Cube n) : (∑ i, if w ∈ R' i then q' i else 0) ≤ send p v T w := by
      rw [Fintype.sum_option]
      by_cases he : w = v
      · subst w
        simp [R',hvt,send]
      simp only [R',q',Option.elim_none,Option.elim_some,mem_erase,he,ne_eq,
        not_false_eq_true,true_and,send,if_false]
      by_cases hw : w ∈ T
      · have e : (if w ∈ T then p v/T.card else 0) = p v/T.card := if_pos hw
        rw [if_pos hw,add_comm]
        exact add_le_add (hpay w) e.le
      simpa [hw] using hpay w
    have hR' : ∀ i, ∀ w ∈ R' i, w ≠ globalSink O → w ∈ S.erase v := by
      rintro (_ | i) w hw hg
      · exact mem_erase.mpr ⟨fun e => hvt (e ▸ (show w ∈ T from hw)),
          hclosed v hv w (ahead (show w ∈ T from hw)).1 hg⟩
      exact mem_erase.mpr ⟨(mem_erase.mp hw).1,hR i w (mem_of_mem_erase hw) hg⟩
    have step := ih (S.erase v) (erase_ssubset hv) (send p v T) hp' h0' hs'
      (fun he => hnos (mem_of_mem_erase he)) hc (Option I) s' q' hq' R' hr' hpay' hR'
    rw [Fintype.sum_option] at step
    simp only [R',q',Option.elim_none,Option.elim_some] at step
    have drop : (∑ u, send p v T u * expSteps O u) =
        (∑ u, p u * expSteps O u) - p v := by
      rw [linear p v T hvt (expSteps O),next_exp O v hd]
      change _ - p v * (1+(∑ u ∈ T, expSteps O u)/(T.card:ℝ)) + _ = _
      ring
    rw [drop] at step
    have bills := sum_erase_add _ (fun u => costR (outIdx O u).card) hv
    have idT : T.card = (outIdx O v).card := count_next O v
    rw [← idT] at bills
    have addC : c + (if S.erase v = ∅ then 0 else closeCredit) = closeCredit := by
      unfold c
      split <;> simp
    rw [if_neg (ne_empty_of_mem hv)]
    linarith only [step,bills,z,all,bound,bound',addC]

theorem afterR {n : ℕ} (O : AUSO n) (hn : n ≤ 7)
    (v : Cube n) (hd : (outIdx O v).card ≠ 0) :
    expSteps O v + F 1 + bonus (outIdx O v).card (1/((outIdx O v).card:ℝ)) ≤
      (∑ u ∈ (univ.filter (fun u => (topoRank O v).val < (topoRank O u).val)).erase
        (globalSink O), costR (outIdx O u).card) + 1 +
        (outIdx O v).card * F (1/((outIdx O v).card:ℝ)) := by
  classical
  let T := nextSet O v
  let p := fun u => if u ∈ T then 1/(T.card:ℝ) else 0
  let S := (univ.filter (fun u => (topoRank O v).val < (topoRank O u).val)).erase (globalSink O)
  have hdp : 0 < (T.card:ℝ) := by
    unfold T
    rw [count_next]
    exact Nat.cast_pos.mpr (Nat.pos_of_ne_zero hd)
  have hp : ∑ u, p u = 1 := by
    unfold p
    rw [← sum_filter,show univ.filter (fun u => u ∈ T) = T by ext; simp,sum_const,nsmul_eq_mul]
    exact mul_div_cancel₀ 1 hdp.ne'
  have h0 (u : Cube n) : 0 ≤ p u := by unfold p; split <;> positivity
  have hs (u : Cube n) (hu : u ∉ S) (h : u ≠ globalSink O) : p u = 0 := by
    apply if_neg
    intro h'
    exact hu (mem_erase.mpr ⟨h,mem_filter.mpr ⟨mem_univ _,(ahead h').1⟩⟩)
  have hc (u : Cube n) (hu : u ∈ S) (w : Cube n)
      (hw : (topoRank O u).val < (topoRank O w).val) (hg : w ≠ globalSink O) : w ∈ S :=
    mem_erase.mpr ⟨hg,mem_filter.mpr ⟨mem_univ _,lt_trans (mem_filter.mp (mem_erase.mp hu).2).2 hw⟩⟩
  have hz := sweepR O hn S p hp h0 hs (notMem_erase _ _) hc
    Unit (fun _ => v) (fun _ => 1/(T.card:ℝ)) (fun _ => by positivity) (fun _ => T)
    (fun _ _ h => h) (fun u => by simp [p])
    (fun _ u hu h => mem_erase.mpr ⟨h,mem_filter.mpr ⟨mem_univ _,(ahead hu).1⟩⟩)
  rw [Fintype.sum_unique (ι := Unit)] at hz
  have hpair : pair p p = 0 := by
    apply vanish
    intro u w hu hw
    have a : u ∈ T := by by_contra h; exact hu (if_neg h)
    have b : w ∈ T := by by_contra h; exact hw (if_neg h)
    exact sameK v (outIdx O v) a b
  have hpot : pot p = (outIdx O v).card * F (1/((outIdx O v).card:ℝ)) := by
    rw [pot,hpair,zero_div,add_zero]
    have he (u : Cube n) : F (p u) = if u ∈ T then F (1/(T.card:ℝ)) else 0 := by
      by_cases ht : u ∈ T <;> simp [p,ht]
    simp_rw [he]
    rw [← sum_filter,show univ.filter (fun u => u ∈ T) = T by ext; simp,sum_const,nsmul_eq_mul]
    unfold T
    rw [count_next]
  have he : expSteps O v = 1 + ∑ u, p u * expSteps O u := by
    rw [next_exp O v hd]
    unfold p
    simp_rw [ite_mul,zero_mul]
    rw [← sum_filter,show univ.filter (fun u => u ∈ T) = T by ext; simp,← mul_sum]
    unfold T
    ring
  rw [hpot,show T.card = (outIdx O v).card from count_next O v] at hz
  change _ ≤ (∑ u ∈ S, costR (outIdx O u).card) + 1 + _
  have cp : 0 ≤ (if S = ∅ then (0 : ℝ) else closeCredit) := by
    unfold closeCredit
    split <;> norm_num
  linarith only [hz,he,cp]


end
end FamilyWalk

/-!
Quadratic entropy correction for Random-Edge by @jamesl34j.
Starts from @UplinkDimitri's #12965, assembled from #12959 through #12964
on PR #696 (43ac7020). Earlier steps include #11228, #11255 and @tgg6956g2z-bot's
#9586. The expanded scale interval below reuses the scalar proof of #12965.

For a positive edge ratio t = head / tail, keeping a quadratic remainder
in log t on [3/10,1] yields an affine lower bound for h(1,t) at any
parameter r in [0,2/5]. The scale is L-gain*r and the loss in the intercept
is only gain*r^2/2, where L = log 2. Rescale the suffix labels to match.
Theorems TiltFlow.estimate_more and TiltNumbers.degree_bound use this saving.
-/

namespace TiltEdge
open Real Set EdgeEntropy
noncomputable section

def gain : ℝ := 193147 / 1000000
def slope (r : ℝ) := log 2 - gain*r
def loss (r : ℝ) := gain*r^2/2

theorem gain_pos : 0 < gain := by norm_num [gain]

private def gap (t : ℝ) := h 1 t - (2+log t)*log 2 - gain*(t-1-log t)

private theorem derivative {t : ℝ} (ht : 0 < t) :
    HasDerivAt gap (log (1+t) - log t - log 2 / t - gain*(1-1/t)) t := by
  have h1 := (hasDerivAt_id' t).const_add 1
  have h2 := hasDerivAt_log ht.ne'
  have H := ((((h1.mul (h1.log (by dsimp; linarith : 1+t ≠ 0))).sub_const (1*log 1)).sub
    ((hasDerivAt_id' t).mul h2)).sub ((h2.const_add 2).mul_const (log 2))).sub
      ((((hasDerivAt_id' t).sub_const 1).sub h2).const_mul gain)
  apply HasDerivAt.congr_deriv H
  field_simp
  ring

theorem remainder {t : ℝ} (ht : 0 < t) (hu : t ≤ 1) :
    gain*(t-1-log t) ≤ h 1 t - (2+log t)*log 2 := by
  have hd : DifferentiableOn ℝ gap (Ioc 0 1) := fun _ hx =>
    (derivative hx.1).differentiableAt.differentiableWithinAt
  have anti : AntitoneOn gap (Ioc 0 1) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ioc _ _) hd.continuousOn
      (hd.mono interior_subset) ?_
    intro x hx
    have hh : x ∈ Ioc (0:ℝ) 1 := interior_subset hx
    have hp := hh.1
    rw [(derivative hp).deriv]
    have b := log_le_sub_one_of_pos (show 0 < (1+x)/(2*x) by positivity)
    rw [log_div (by positivity) (by positivity), log_mul (by norm_num) hp.ne'] at b
    have g : gain ≤ log 2 - 1/2 := by unfold gain; linarith only [log_two_gt_d9]
    have c := mul_le_mul_of_nonneg_right g (sub_nonneg.mpr hh.2)
    field_simp at b ⊢
    nlinarith only [b,c]
  have a := anti (mem_Ioc.mpr ⟨ht,hu⟩) (mem_Ioc.mpr ⟨zero_lt_one,le_rfl⟩) hu
  rw [show gap 1 = 0 by norm_num [gap,h]] at a
  exact sub_nonneg.mp a

private def diff (x : ℝ) := x*(log (1+x)-log x) - gain*log x

private theorem diff_deriv {x : ℝ} (hx : 0 < x) :
    HasDerivAt diff (log (1+x)-log x - 1/(1+x) - gain/x) x := by
  have a := hasDerivAt_id' x
  have b := (a.const_add 1).log (by positivity)
  have d := hasDerivAt_log hx.ne'
  apply HasDerivAt.congr_deriv ((a.mul (b.sub d)).sub (d.const_mul gain))
  simp only [Pi.sub_apply]
  field_simp
  ring

private theorem compare {x : ℝ} (hl : 3/10 ≤ x) (hu : x ≤ 1) :
    diff x ≤ log 2 := by
  have hd : DifferentiableOn ℝ diff (Icc (3/10) 1) := fun t ht =>
    (diff_deriv (show 0 < t by linarith only [ht.1])).differentiableAt.differentiableWithinAt
  have mono : MonotoneOn diff (Icc (3/10) 1) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc _ _) hd.continuousOn (hd.mono interior_subset) ?_
    intro t ht
    obtain ⟨hl',hu'⟩ := (show t ∈ Icc (3/10:ℝ) 1 from interior_subset ht)
    have hp : 0 < t := by linarith
    rw [(diff_deriv hp).deriv]
    have h0 : 0 ≤ (1-t)/(2*t) := div_nonneg (by linarith) (by positivity)
    have h1 := EarlierCutoff.log_lower_cubic _ h0
    rw [show 1+(1-t)/(2*t) = (1+t)/(2*t) by field_simp; ring,
      log_div (by positivity) (by positivity),log_mul (by norm_num) hp.ne'] at h1
    have h2 : 2*(1-t)/(1+3*t) ≤ log (1+t)-(log 2+log t) := by
      refine le_trans (le_of_eq ?_) ((le_add_of_nonneg_right (by positivity)).trans h1)
      field_simp
      ring
    have h3 : 0 ≤ -193147+727412*t-79441*t^2 := by
      nlinarith only [hl',mul_nonneg hp.le (sub_nonneg.mpr hu')]
    have h4 : 0 ≤ 693147/1000000 + 2*(1-t)/(1+3*t) - 1/(1+t) - gain/t := by
      unfold gain
      field_simp
      nlinarith only [mul_nonneg (sub_nonneg.mpr hu') h3]
    linarith only [log_two_gt_d9,h2,h4]
  have hh := mono (mem_Icc.mpr ⟨hl,hu⟩) (mem_Icc.mpr ⟨by norm_num,le_rfl⟩) hu
  simpa [diff,show (1:ℝ)+1=2 by norm_num] using hh

private def quad (x : ℝ) := h 1 x - (2+log x)*log 2 - gain*(log x)^2/2

private theorem quad_deriv {x : ℝ} (hx : 0 < x) :
    HasDerivAt quad ((diff x - log 2)/x) x := by
  have h1 := (hasDerivAt_id' x).const_add 1
  have h2 := hasDerivAt_log hx.ne'
  have H := ((((h1.mul (h1.log (by dsimp; linarith : 1+x ≠ 0))).sub_const (1*log 1)).sub
    ((hasDerivAt_id' x).mul h2)).sub ((h2.const_add 2).mul_const (log 2))).sub
      (((h2.pow 2).const_mul gain).div_const 2)
  apply HasDerivAt.congr_deriv H
  unfold diff
  norm_num
  field_simp
  ring

theorem quadratic {x : ℝ} (hl : 3/10 ≤ x) (hu : x ≤ 1) :
    gain*(log x)^2/2 ≤ h 1 x - (2+log x)*log 2 := by
  have hd : DifferentiableOn ℝ quad (Icc (3/10) 1) := fun t ht =>
    (quad_deriv (show 0 < t by linarith only [ht.1])).differentiableAt.differentiableWithinAt
  have anti : AntitoneOn quad (Icc (3/10) 1) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc _ _) hd.continuousOn (hd.mono interior_subset) ?_
    intro t ht
    obtain ⟨ll,uu⟩ := (show t ∈ Icc (3/10:ℝ) 1 from interior_subset ht)
    have hp : 0 < t := by linarith
    rw [(quad_deriv hp).deriv]
    exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (compare ll uu)) hp.le
  have hh := anti (mem_Icc.mpr ⟨hl,hu⟩) (mem_Icc.mpr ⟨by norm_num,le_rfl⟩) hu
  rw [show quad 1 = 0 by norm_num [quad,h]] at hh
  exact sub_nonneg.mp hh

theorem tangent {t r : ℝ} (ht : 0 < t) (hr : 0 ≤ r) (hu : r ≤ 2/5) :
    (2*log 2-loss r) + slope r*log t ≤ h 1 t := by
  have hg := gain_pos
  have hl : 0 ≤ loss r := by unfold loss; positivity
  by_cases hle : t ≤ 1
  · by_cases hb : 3/10 ≤ t
    · have a := mul_nonneg hg.le (sq_nonneg (log t+r))
      unfold slope loss
      linarith only [a,quadratic hb hle]
    · have a := log_le_sub_one_of_pos (show 0 < 10/3*t by positivity)
      rw [log_mul (by norm_num) ht.ne'] at a
      have b := EarlierCutoff.log_lower_cubic (7/3) (by norm_num)
      rw [show (1:ℝ)+7/3=10/3 by norm_num] at b
      have c : 0 ≤ t-1-(1-r)*log t := by
        linarith only [a,b,not_le.mp hb,mul_nonneg_of_nonpos_of_nonpos
          (sub_nonpos.mpr hu) (log_nonpos ht.le hle)]
      have d := mul_nonneg hg.le c
      unfold slope
      linarith only [hl,d,remainder ht hle]
  · have e := entropy_edge 1 t zero_lt_one ht
    rw [one_div, log_inv] at e
    have g := mul_nonneg (mul_nonneg hg.le hr) (log_nonneg (not_le.mp hle).le)
    unfold slope
    linarith only [hl,e,g]

theorem edge (a b r : ℝ) (ha : 0 < a) (hb : 0 < b) (hr : 0 ≤ r) (hu : r ≤ 2/5) :
    (2*log 2-loss r)*a - slope r*(a*log (a/b)) ≤ h a b := by
  have z := mul_le_mul_of_nonneg_left (tangent (div_pos hb ha) hr hu) ha.le
  unfold h at z ⊢
  rw [show (1:ℝ)+b/a=(a+b)/a by field_simp, log_div (show a+b ≠ 0 by positivity) ha.ne',
      log_div hb.ne' ha.ne', log_one] at z
  rw [log_div ha.ne' hb.ne']
  field_simp at z
  linarith only [z]

end
end TiltEdge

/- A variable slope in the per-edge entropy inequality.
   The transport and row accounting here adapt LocalFlow and AllSizes from
   desk #12965 (@UplinkDimitri), building on #9586 and PR #696. -/
namespace TiltFlow
open Real Finset SuffixRows SuffixTransport SuffixFlow EdgeEntropy TiltEdge
open Bio.RandomEdgeAUSO SuffixAUSO OrderedWalk
noncomputable section

def fee (t : ℝ) (x : ℕ → ℝ) (m j : ℕ) :=
  ∑ i ∈ range m, slope t * x (i+1) * b x (i+1) j * (-log (b x (i+1) j))

theorem fee_sum (t : ℝ) (x : ℕ → ℝ) (m : ℕ) :
    ∑ j ∈ range (m+1), c x j * fee t x m j =
      slope t * ∑ i ∈ range m, x (i+1) * u x (i+1) := by
  unfold fee
  simp_rw [mul_sum]
  rw [sum_comm]
  apply sum_congr rfl
  intro i hi
  have he := extend (x := x) (show i+1 ≤ m from mem_range.mp hi)
    (fun j => -log (b x (i+1) j))
  unfold u
  rw [← he, mul_sum, mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem edge_sum (t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 2/5) {E : Type} [Fintype E] (p q : E → ℕ) (x w : ℕ → ℝ) (j : ℕ)
    (hx : ∀ i, 0 ≤ x i) (hw : ∀ i, 0 ≤ w i)
    (ho : ∀ e, p e ≤ q e) (reach : ∀ e, w (p e) ≠ 0 → w (q e) ≠ 0) :
    (2*log 2-loss t)*steps x w p j - slope t*drift x w p q j ≤
      ∑ e, h (w (p e)*b x (p e) j) (w (q e)*b x (q e) j) := by
  unfold steps drift
  rw [mul_sum, mul_sum, ← sum_sub_distrib]
  apply sum_le_sum
  intro e _
  by_cases ha : w (p e)*b x (p e) j = 0
  · simp [ha,h]
  have hp := left_ne_zero_of_mul ha
  have hj := right_ne_zero_of_mul ha
  have hj' : j ≤ p e := le_of_not_gt (fun ht => hj (off _ _ ht))
  have hne := (ratio hx (p e) (q e) j (ho e) hj' hj).1
  exact TiltEdge.edge _ _ t (lt_of_le_of_ne (mul_nonneg (hw _) (SuffixRows.nonneg hx _ _)) (Ne.symm ha))
    (mul_pos (lt_of_le_of_ne (hw _) (reach e hp).symm)
      (lt_of_le_of_ne (SuffixRows.nonneg hx _ _) hne.symm)) ht hu

def levy (t x : ℝ) (k : ℕ) := log x + (2*log 2 - loss t)*k

def debt (t : ℝ) (x w : ℕ → ℝ) (d : ℕ → ℕ) (m j : ℕ) :=
  ∑ i ∈ range m, levy t (x (i+1)) (d (i+1)) * (w (i+1)*b x (i+1) j)

theorem refund {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (m j : ℕ)
    (hm : 0 < m) (hj : j ≤ m) (hl : 10/7 ≤ x m) :
    let R := ∑ i ∈ range m, x (i+1) * b x (i+1) j
    R * log R ≤ -(20/27)*b x m j := by
  intro R
  have eq : R + b x m j = 1 := by
    have aux : ∀ k : ℕ, (∑ i ∈ range k, x (i+1) * b x (i+1) j) + b x k j =
        if j ≤ k then 1 else 0 := by
      intro k
      induction k with
      | zero => simp [b]
      | succ k ih =>
        rw [sum_range_succ]
        have h := birth hx k j
        by_cases e : j = k+1
        · subst j
          simp only [if_pos,le_refl,Nat.not_succ_le_self,if_false] at ih h ⊢
          linarith
        rw [if_neg e] at h
        simp only [show (j ≤ k+1) ↔ (j ≤ k) by omega]
        linarith
    exact (aux m).trans (if_pos hj)
  have hb := SuffixRows.nonneg hx m j
  have floor : x m * b x m j ≤ R := by
    unfold R
    cases m with
    | zero => omega
    | succ k =>
      rw [sum_range_succ]
      exact le_add_of_nonneg_left (sum_nonneg fun i _ =>
        mul_nonneg (hx _) (SuffixRows.nonneg hx _ _))
  have hR : 10/17 ≤ R := by linarith only [floor,eq,mul_le_mul_of_nonneg_right hl hb]
  have hp : 0 < R := by linarith
  have h0 : 0 ≤ b x m j / R := div_nonneg hb hp.le
  have q := EarlierCutoff.log_lower_cubic _ h0
  have he : 1+b x m j / R = R⁻¹ := by field_simp; linarith only [eq]
  rw [he,log_inv] at q
  have he' : 2*b x m j/(1+R) ≤ -log R := by
    refine le_trans (le_of_eq ?_) ((le_add_of_nonneg_right (by positivity)).trans q)
    field_simp
    nlinarith only [congrArg (fun z => z*b x m j) eq]
  have h : 20/27*b x m j ≤ R*(2*b x m j/(1+R)) := by
    field_simp
    linarith only [mul_le_mul_of_nonneg_right hR hb]
  linarith only [h,mul_le_mul_of_nonneg_left he' hp.le]

theorem per_label (t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 2/5) (hL : 0 < slope t) {E : Type} [Fintype E] (n m j : ℕ) (r : Bio.RandomEdgeAUSO.Cube n ≃ Fin m)
    (p q : E → ℕ) (d : ℕ → ℕ) (x w : ℕ → ℝ)
    (hx : ∀ i, 0 ≤ x i) (hw : ∀ i, w i = slope t * x i)
    (ho : ∀ e, p e ≤ q e) (reach : ∀ e, w (p e) ≠ 0 → w (q e) ≠ 0)
    (deg : ∀ f : ℕ → ℝ, ∑ e, f (p e) =
      ∑ i ∈ range m, (d (i+1):ℝ) * f (i+1))
    (graph : ∀ f : ℕ → ℝ, ∑ e, h (f (p e)) (f (q e)) =
      cubeEdges n (fun v => f ((r v).val+1))) :
    0 < m → j ≤ m → 10/7 ≤ x m →
    debt t x w d m j + slope t * (20/27*b x m j) ≤ fee t x m j + slope t * drift x w p q j := by
  intro hm hj hl
  let a := fun i => w i * b x i j
  let y := fun i => x i * b x i j
  have hwp : ∀ i, 0 ≤ w i := fun i => (hw i).symm ▸ mul_nonneg hL.le (hx i)
  have ha : ∀ i, 0 ≤ a i := fun i => mul_nonneg (hwp i) (SuffixRows.nonneg hx i j)
  have hy : ∀ i, 0 ≤ y i := fun i => mul_nonneg (hx i) (SuffixRows.nonneg hx i j)
  have hs : ∀ i, 0 < a i → 0 < y i := by
    intro i hi
    unfold a at hi
    rw [hw, mul_assoc] at hi
    exact pos_of_mul_pos_right hi hL.le
  have hg := cube_gibbs (fun v => a ((r v).val+1)) (fun v => y ((r v).val+1))
    (fun _ => ha _) (fun _ => hy _) (fun _ => hs _)
  have sumR (f : ℕ → ℝ) : (∑ v, f ((r v).val+1)) = ∑ i ∈ range m, f (i+1) := by
    rw [← Fin.sum_univ_eq_sum_range]
    exact Equiv.sum_comp r (fun i => f (i.val+1))
  rw [sumR a, sumR y, sumR (fun i => a i * log (y i))] at hg
  have he := edge_sum t ht hu p q x w j hx hwp ho reach
  rw [graph a] at he
  have hc : (∑ i ∈ range m, a (i+1)) * log (∑ i ∈ range m, y (i+1)) ≤
      -(slope t)*(20/27*b x m j) := by
    have e : (∑ i ∈ range m, a (i+1)) = slope t * ∑ i ∈ range m, y (i+1) := by
      rw [mul_sum]
      exact sum_congr rfl fun i _ => by unfold a y; rw [hw]; ring
    rw [e,mul_assoc]
    refine (mul_le_mul_of_nonneg_left (refund hx m j hm hj hl) hL.le).trans_eq ?_
    ring
  have eq : (∑ i ∈ range m, a (i+1) * log (y (i+1))) =
      debt t x w d m j - fee t x m j - (2*log 2 - loss t)*steps x w p j := by
    unfold steps debt fee
    rw [deg (fun i => w i * b x i j), mul_sum, ← sum_sub_distrib, ← sum_sub_distrib]
    apply sum_congr rfl
    intro i _
    dsimp only [a,y,levy]
    rw [hw]
    by_cases hx0 : x (i+1) = 0
    · simp [hx0]
    by_cases hb0 : b x (i+1) j = 0
    · simp [hb0]
    rw [log_mul hx0 hb0]
    ring
  rw [eq] at hg
  linarith only [hg,he,hc]

/-- The last immediate predecessor can have at most one more outgoing
edge than v. Apply this twice to find two distinct unused vertices. -/
theorem predecessor {n : ℕ} (O : AUSO n) (v : Bio.RandomEdgeAUSO.Cube n) (hv : (outIdx O v).card < n) :
    ∃ u, idx O u < idx O v ∧ 1 ≤ (outIdx O u).card ∧
      (outIdx O u).card ≤ (outIdx O v).card + 1 := by
  classical
  let T := (outIdx O v)ᶜ
  have hc : T.Nonempty := by
    rw [← card_pos]
    unfold T
    rw [card_compl,Fintype.card_fin]
    omega
  obtain ⟨i, hi, hmax⟩ := exists_max_image T (fun j => (topoRank O (flipAt v j)).val) hc
  have f {a : Fin n} (ha : a ∈ T) : O.orient v a = false :=
    Bool.eq_false_iff.mpr (mt (mem_outIdx_iff O v a).mpr (mem_compl.mp ha))
  refine ⟨flipAt v i,Nat.succ_lt_succ (SiblingWalk.back O (f hi)),?_,?_⟩
  · apply card_pos.mpr
    exact ⟨i, (mem_outIdx_iff O _ i).mpr (by rw [O.consistent,f hi]; rfl)⟩
  have sub : outIdx O (flipAt v i) ⊆ insert i (outIdx O v) := by
    intro j hj
    rw [Finset.mem_insert]
    by_contra! h
    have hj' : j ∈ T := mem_compl.mpr h.2
    rw [mem_outIdx_iff] at hj
    rcases SiblingWalk.square O v h.1.symm (f hi) (f hj') with hc|hc
    · simp [hj] at hc
    have a := topoRank_lt_of_orient O hj
    have b := SiblingWalk.back O hc
    rw [flipAt_comm v _ _] at a
    exact (not_lt_of_ge (hmax j hj')) (a.trans b)
  exact (Finset.card_le_card sub).trans (card_insert_le _ _)

theorem source_bound {n : ℕ} (O : AUSO n) (v : Bio.RandomEdgeAUSO.Cube n) (w : ℕ → ℝ)
    (hw : ∀ i, i < idx O v → w i = 0)
    (hb : ∀ f : ℕ → ℝ, ∑ e, w (src O e) * (f (src O e) - f (dst O e)) =
      f (idx O v) - f (2^n)) :
    (outIdx O v).card * w (idx O v) ≤ 1 := by
  classical
  let s := idx O v
  let f (i : ℕ) : ℝ := if i = s then 1 else 0
  let p (i : ℕ) : ℝ := if i = s then w s else 0
  have aux (e : Arc O) : w (src O e) * (f (src O e) - f (dst O e)) = p (src O e) := by
    have lt := arc_order O e
    by_cases he : src O e = s
    · have hn : dst O e ≠ s := by omega
      simp [p,f,he,hn]
    by_cases ht : dst O e = s
    · rw [hw _ (lt.trans_eq ht)]
      simp [p,he]
    simp [p,f,he,ht]
  have A := hb f
  simp_rw [aux] at A
  rw [count_arc, sum_idx O (fun i => (degrees O i:ℝ) * p i)] at A
  have eq (u : Bio.RandomEdgeAUSO.Cube n) : idx O u = s ↔ u = v := by
    constructor
    · intro h
      apply (topoEquiv O).symm.injective
      exact Fin.ext (Nat.succ.inj h)
    rintro rfl
    rfl
  simp only [degrees,read_idx,p,eq,mul_ite,mul_zero,sum_ite_eq',Finset.mem_univ,if_true] at A
  change _ * w s ≤ _
  rw [A]
  have hn : 0 ≤ f (2^n) := by unfold f; split <;> norm_num
  have h : f (idx O v) = 1 := if_pos rfl
  linarith only [hn,h]

def opening (d : ℕ) : ℝ :=
  if 5 ≤ d then 92/100 else if 4 ≤ d then 76/100 else
  if 3 ≤ d then 56/100 else if 2 ≤ d then 322/1000 else 0

theorem start_more (t : ℝ) (s m : ℕ) (hs : 0 < s) (x w : ℕ → ℝ)
    (hx : ∀ i, 0 ≤ x i) (hw : ∀ i, w i = slope t * x i) (hp : 0 < w s)
    (h1 : w s ≤ 1) (sink : w m = 1) (d : ℕ) (hd : d*w s ≤ 1) (hm : x m ≤ 13/8) :
    opening d + log (1+x m) ≤ prefixCost x s - log (w s) := by
  have pref : log (1+x s) ≤ prefixCost x s := by
    cases s with
    | zero => omega
    | succ k =>
      unfold prefixCost
      rw [sum_range_succ]
      exact le_add_of_nonneg_left (sum_nonneg fun i _ =>
        log_nonneg (le_add_of_nonneg_right (hx _)))
  have one : slope t * x m = 1 := (hw m).symm.trans sink
  have eq : x m * w s = x s := by
    rw [hw,mul_left_comm,← mul_assoc,one,one_mul]
  have base : 1+x m ≤ (1+x s)/w s := by
    rw [le_div_iff₀ hp,add_mul,one_mul,eq]
    exact add_le_add h1 le_rfl
  have imp (c : ℝ) (hc : 0 ≤ c) (d' : ℝ) (bound : d'*w s ≤ 1)
      (e : c * (1+13/8) + 1 ≤ d') :
      log (1+c) + log (1+x m) ≤ log ((1+x s)/w s) := by
    rw [← log_mul (by positivity) (by have := hx m; positivity)]
    apply log_le_log (by have := hx m; positivity)
    rw [le_div_iff₀ hp]
    have b : c * (1+x m) + 1 ≤ d' := by
      linarith only [e,mul_le_mul_of_nonneg_left hm hc]
    have g := (mul_le_mul_of_nonneg_right b hp.le).trans bound
    linarith only [g,eq]
  have h3 : opening d + log (1+x m) ≤ log ((1+x s)/w s) := by
    unfold opening
    split
    next he =>
      have h : (5:ℝ) ≤ d := by exact_mod_cast he
      have a := imp (32/21) (by norm_num) d hd (by linarith only [h])
      rw [show (1:ℝ)+32/21 = 2*(1+11/42) by norm_num,log_mul (by norm_num) (by norm_num)] at a
      linarith only [a,log_two_gt_d9,EarlierCutoff.log_lower_cubic (11/42) (by norm_num)]
    split
    next he =>
      have h : (4:ℝ) ≤ d := by exact_mod_cast he
      have a := imp (8/7) (by norm_num) d hd (by linarith only [h])
      rw [show (1:ℝ)+8/7 = 2*(1+1/14) by norm_num,log_mul (by norm_num) (by norm_num)] at a
      linarith only [a,log_two_gt_d9,EarlierCutoff.log_lower_cubic (1/14) (by norm_num)]
    split
    next he =>
      have h : (3:ℝ) ≤ d := by exact_mod_cast he
      have a := imp (16/21) (by norm_num) d hd (by linarith only [h])
      linarith only [a,EarlierCutoff.log_lower_cubic (16/21) (by norm_num)]
    split
    next he =>
      have h : (2:ℝ) ≤ d := by exact_mod_cast he
      have a := imp (8/21) (by norm_num) d hd (by linarith only [h])
      linarith only [a,EarlierCutoff.log_lower_cubic (8/21) (by norm_num)]
    rw [zero_add]
    exact log_le_log (add_pos_of_pos_of_nonneg zero_lt_one (hx m)) base
  rw [log_div (add_pos_of_pos_of_nonneg zero_lt_one (hx s)).ne' hp.ne'] at h3
  linarith only [pref,h3]

theorem account_more (t : ℝ) (L : 0 < slope t) {E : Type} [Fintype E] (m s : ℕ) (hm : 0 < m) (hs0 : 0 < s) (x w : ℕ → ℝ) (p q : E → ℕ) (d : ℕ → ℕ)
    (hx : ∀ i, 0 ≤ x i) (hw : ∀ i, w i = slope t * x i)
    (hs : 0 < w s) (h1 : w s ≤ 1) (sink : w m = 1)
    (hd : d s*w s ≤ 1) (hmx : x m ≤ 13/8)
    (hp : ∀ e, p e ≤ m) (ho : ∀ e, p e ≤ q e)
    (reach : ∀ e, w (p e) ≠ 0 → w (q e) ≠ 0)
    (balance : ∀ f : ℕ → ℝ, ∑ e, w (p e) * (f (p e) - f (q e)) = f s - f m)
    (hl : ∀ j, j ≤ m → debt t x w d m j + slope t * (20/27*b x m j) ≤ fee t x m j + slope t * drift x w p q j) :
    ∑ i ∈ range m, x (i+1)*levy t (x (i+1)) (d (i+1)) + opening (d s) + log (1+x m) + (log (1+x m)+20/27) ≤
      ∑ i ∈ range m, (2+x (i+1))*log (1+x (i+1)) := by
  have hc (j : ℕ) : 0 ≤ c x j := by
    unfold c
    split
    · exact zero_le_one
    · exact hx _
  have a := sum_le_sum (s := range (m+1)) fun j hj => mul_le_mul_of_nonneg_left (hl j (Nat.le_of_lt_succ (mem_range.mp hj))) (hc j)
  have eq : (∑ j ∈ range (m+1), c x j * debt t x w d m j) =
      slope t * ∑ i ∈ range m, x (i+1)*levy t (x (i+1)) (d (i+1)) := by
    unfold debt
    simp_rw [mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro i hi
    conv_rhs => rw [← mul_one (slope t * _), ← rowFull hx (show i+1 ≤ m from mem_range.mp hi), mul_sum]
    apply sum_congr rfl
    intro j _
    rw [hw]
    ring
  simp only [eq, mul_add, mul_left_comm (c x _) (slope t), sum_add_distrib, ← mul_sum, fee_sum, mul_left_comm (c x _) (20/27:ℝ), row hx m] at a
  have b := (transport_exact m s x w p q hx sink hp ho reach balance).le
  have g := start_more t s m hs0 x w hx hw hs h1 sink (d s) hd hmx
  apply le_of_mul_le_mul_left _ L
  rw [mul_add]
  have e := mul_le_mul_of_nonneg_left (AllSizes.end_entropy hx m hm) L.le
  have tr := mul_le_mul_of_nonneg_left b L.le
  have comb : (∑ i ∈ range m, (2+x (i+1))*log (1+x (i+1))) =
      (∑ i ∈ range m, (1+x (i+1))*log (1+x (i+1))) + prefixCost x m := by
    unfold prefixCost
    rw [← sum_add_distrib]
    exact sum_congr rfl fun i _ => by ring
  rw [comb]
  linarith only [a,e,tr,mul_le_mul_of_nonneg_left g L.le]

theorem end_cost (x : ℝ) (hx : 0 < x) (hm : x ≤ 13/8) :
    (2+x)*log (1+x) - 2*log (1+x) - x*log x ≤ 20/27 + 1/20 := by
  have a := EarlierCutoff.log_lower_cubic (5/21) (by norm_num)
  rw [show (1:ℝ)+5/21 = 2/(21/13) by norm_num,log_div (by norm_num) (by norm_num)] at a
  have h : log (21/13) ≤ 481/1000 := by linarith only [a,log_two_lt_d9]
  have g := log_le_sub_one_of_pos (show 0 < (1+x)/((21/13)*x) by positivity)
  rw [log_div (by positivity) (by positivity),log_mul (by norm_num) hx.ne'] at g
  have r := mul_le_mul_of_nonneg_left g hx.le
  rw [mul_sub,mul_sub,show x * ((1+x)/((21/13)*x)) = (1+x)*(13/21) by field_simp] at r
  linarith only [r,hm,mul_le_mul_of_nonneg_left h hx.le]

set_option maxHeartbeats 800000 in
theorem scalar (x t : ℝ) (hx : 0 ≤ x) (hm : x ≤ 13/8) (ht : 0 < t) :
    (2+x)*log (1+x) - x*(log x + 1 - log t) ≤ t + 1/6*t^3 := by
  rcases hx.eq_or_lt with h|h
  · rw [← h]
    simp only [add_zero, log_one, mul_zero, zero_mul, sub_zero]
    positivity
  have a := SuffixConstants.log_cost x hx
  by_cases hs : x ≤ t
  · have b := log_le_sub_one_of_pos (div_pos ht h)
    rw [log_div ht.ne' h.ne'] at b
    have c := mul_le_mul_of_nonneg_left b hx
    rw [mul_sub, mul_sub, mul_div_cancel₀ _ h.ne'] at c
    have e : x^3 / (6*(1+x)) ≤ 1/6*t^3 := by
      rw [div_le_iff₀ (by positivity)]
      nlinarith only [pow_le_pow_left₀ hx hs 3, mul_nonneg (pow_nonneg ht.le 3) hx]
    linarith
  have hu : 0 ≤ x-t := sub_nonneg.mpr (not_le.mp hs).le
  have b : 2*(x-t)/(x+t) ≤ log x - log t := by
    have g := EarlierCutoff.log_lower_cubic (x/t-1) (sub_nonneg.mpr ((one_le_div ht).mpr
      (not_le.mp hs).le))
    rw [show (1:ℝ)+(x/t-1) = x/t by ring, log_div h.ne' ht.ne'] at g
    have dh : 0 ≤ x/t-1 := sub_nonneg.mpr ((one_le_div ht).mpr (not_le.mp hs).le)
    refine le_trans ?_ g
    refine le_trans (le_of_eq ?_) (le_add_of_nonneg_right (by positivity))
    field_simp
    ring
  refine le_trans (sub_le_sub a (mul_le_mul_of_nonneg_left
    (show 2*(x-t)/(x+t)+1 ≤ log x + 1 - log t by linarith only [b]) hx)) ?_
  let C := 6 + 5*x^2
  have hq : 0 ≤ 12-9*x+x^2 := by nlinarith [sq_nonneg (x-13/8)]
  have hr : 0 ≤ 3-x^2 := by nlinarith
  have hc : 0 < C := by unfold C; positivity
  apply sub_nonneg.mp
  apply nonneg_of_mul_nonneg_right _ (show 0 < 12*x^2*(1+x)*C*(x+t) by positivity)
  refine le_trans (show 0 ≤
    x*(x+t)*((1+x)*(C*(x-t)-3*x^3)^2 + x^5*(12-9*x+x^2)) +
      (1+x)*C*((x+t)*(x-t)^2*(x^2*t+(3-x^2)*(x-t))+3*(x-t)^4) by positivity)
    (le_of_eq ?_)
  unfold C
  field_simp
  ring

theorem major (x θ : ℝ) (k : ℕ) (hx : 0 ≤ x) (hm : x ≤ 13/8) :
    θ*(k*x) ≤ exp 1*(exp θ/4)^k + 1/6*(exp 1)^3*((exp θ/4)^3)^k +
      x * LocalFlow.penalty x k - (2+x)*log (1+x) := by
  have h := scalar x (exp 1*(exp θ/4)^k) hx hm (by positivity)
  rw [log_mul (by positivity) (by positivity), log_exp, log_pow,
    log_div (by positivity) (by norm_num), log_exp,
    show log 4 = 2 * log 2 by rw [show (4:ℝ) = 2^2 by norm_num, log_pow]; norm_num,
    mul_pow, ← pow_mul, mul_comm k, pow_mul] at h
  unfold LocalFlow.penalty
  linarith

theorem bulk (t x θ : ℝ) (k : ℕ) (hx : 0 ≤ x) (hm : x ≤ 13/8) :
    (θ - loss t)*(k*x) ≤ exp 1*(exp θ/4)^k + 1/6*(exp 1)^3*((exp θ/4)^3)^k +
      x * levy t x k - (2+x)*log (1+x) := by
  have h := major x θ k hx hm
  unfold LocalFlow.penalty at h
  unfold levy
  linarith only [h]

theorem single_tangent {x z y : ℝ} (hx : 0 ≤ x) (hz : 0 < z) (hy : 0 < y) :
    (x+z)*log (x+z) - z*log z - x*log x + log (x+z) - log z ≤ (1+z)*log (1+y/z) - y/(z+y) +
      (log (1+z/y) + 1/(z+y))*x := by
  have a := add_pos_of_nonneg_of_pos hx hz
  have b := add_pos hy hz
  have hz' : 1+y/z = (y+z)/z := by field_simp; ring
  have hy' : 1+z/y = (y+z)/y := by field_simp
  have one : x * (log (x+z) - log (y+z) + log y - log x) ≤
      (x+z)*y/(y+z) - x := by
    rcases hx.eq_or_lt with h|h
    · subst x
      simp
      positivity
    have l := Real.log_le_sub_one_of_pos (div_pos (mul_pos a hy) (mul_pos b h))
    rw [Real.log_div (mul_pos a hy).ne' (mul_pos b h).ne',
      Real.log_mul a.ne' hy.ne',Real.log_mul b.ne' h.ne'] at l
    have m := mul_le_mul_of_nonneg_left l hx
    have e : x * ((x+z)*y / ((y+z)*x)-1) = (x+z)*y/(y+z)-x := by
      field_simp
    rw [e] at m
    linarith only [m]
  have two := Real.log_le_sub_one_of_pos (div_pos a b)
  rw [Real.log_div a.ne' b.ne'] at two
  have three := mul_le_mul_of_nonneg_left two hz.le
  rw [hz',hy',Real.log_div b.ne' hz.ne',Real.log_div b.ne' hy.ne',add_comm z y]
  have eq : (x+z)*y/(y+z)-x + z*((x+z)/(y+z)-1) = 0 := by
    field_simp
    ring
  have eq' : (x+z)/(y+z)-1 = 1/(y+z)*x - y/(y+z) := by field_simp; ring
  linarith only [one,two,three,eq,eq']

/-- At tilt log(38/25) the first row can use a supporting line at 11/8.
The saving is uniform in the mass and is paid once per degree-one vertex. -/
theorem single (x : ℝ) (hx : 0 ≤ x) (hm : x ≤ 13/8) :
    log (1+13/25)*x + 64/1000 ≤ exp 1*(exp (log (1+13/25))/4) +
      1/6*(exp 1)^3*(exp (log (1+13/25))/4)^3 +
      x * LocalFlow.penalty x 1 - (2+x)*log (1+x) := by
  have h := single_tangent hx (show (0:ℝ) < 1 by norm_num) (show (0:ℝ) < 11/8 by norm_num)
  rw [log_one,add_comm x 1] at h
  have h4 : log 4 = 2*log 2 := by
    rw [show (4:ℝ)=2^2 by norm_num,log_pow]
    norm_num
  have a := EarlierCutoff.log_lower_cubic (13/19) (by norm_num)
  rw [show (1:ℝ)+13/19 = 4/(1+(11/8)/1) by norm_num,log_div (by norm_num) (by norm_num),h4] at a
  have b := EarlierCutoff.log_lower_cubic (189/361) (by norm_num)
  rw [show (1:ℝ)+189/361 = 4/((1+13/25)*(1+1/(11/8))) by norm_num,
    log_div (by norm_num) (by norm_num),h4,log_mul (by norm_num) (by norm_num)] at b
  have c : log (1+13/25)*x + (2+x)*log (1+x) - x*LocalFlow.penalty x 1 ≤ 11523/10000 := by
    unfold LocalFlow.penalty
    push_cast
    linarith only [h,a,log_two_lt_d9,hm,mul_le_mul_of_nonneg_right b hx]
  rw [exp_log (by norm_num)]
  linarith only [c,exp_one_gt_d9,pow_le_pow_left₀ (by norm_num) exp_one_gt_d9.le 3]

theorem bulk_credit (t x θ : ℝ) (k : ℕ) (hx : 0 ≤ x) (hm : x ≤ 13/8)
    (δ : ℝ) (hc : ∀ x : ℝ, 0 ≤ x → x ≤ 13/8 →
      θ*x + δ ≤ exp 1*(exp θ/4) + 1/6*(exp 1)^3*(exp θ/4)^3 +
        x * LocalFlow.penalty x 1 - (2+x)*log (1+x)) :
    (θ - loss t)*(k*x) + (if k = 1 then δ else 0) ≤
      exp 1*(exp θ/4)^k + 1/6*(exp 1)^3*((exp θ/4)^3)^k +
      x * levy t x k - (2+x)*log (1+x) := by
  by_cases h : k = 1
  · subst k
    have c := hc x hx hm
    unfold LocalFlow.penalty at c
    unfold levy
    simp only [if_true, Nat.cast_one, pow_one] at c ⊢
    linarith only [c]
  rw [if_neg h,add_zero]
  exact bulk t x θ k hx hm

theorem singles {n : ℕ} (O : AUSO n) (δ : ℝ) :
    (∑ i ∈ range (2^n), if degrees O (i+1) = 1 then δ else 0) = n*δ := by
  rw [sum_idx O (fun i => if degrees O i = 1 then δ else 0)]
  simp only [degrees,read_idx]
  rw [← sum_filter,sum_const,nsmul_eq_mul,card_deg_eq_choose,Nat.choose_one_right]

theorem early_credit (t x θ : ℝ) (k : ℕ) (hx : 0 ≤ x) (hm : x ≤ 13/8)
    (δ : ℝ) (hc : ∀ x : ℝ, 0 ≤ x → x ≤ 13/8 →
      θ*x + δ ≤ exp 1*(exp θ/4) + 1/6*(exp 1)^3*(exp θ/4)^3 +
        x * LocalFlow.penalty x 1 - (2+x)*log (1+x))
    (P : ℕ → ℝ) (hP : ∀ k : ℕ, (if k=1 then δ else 0) + P k ≤
      exp 1*(exp θ/4)^k + 1/6*(exp 1)^3*((exp θ/4)^3)^k)
    (i s : ℕ) (he : i < s → x=0) :
    (θ - loss t)*(k*x) + (if k = 1 then δ else 0) + (if i<s then P k else 0) ≤
      exp 1*(exp θ/4)^k + 1/6*(exp 1)^3*((exp θ/4)^3)^k +
      x * levy t x k - (2+x)*log (1+x) := by
  by_cases h : i < s
  · rw [if_pos h,he h]
    simpa only [mul_zero,zero_add,zero_mul,add_zero,log_one,sub_zero] using hP k
  rw [if_neg h,add_zero]
  exact bulk_credit t x θ k hx hm δ hc

theorem row_more (t : ℝ) (m : ℕ) (θ : ℝ) (x : ℕ → ℝ) (d : ℕ → ℕ)
    (hx : ∀ i, 0 ≤ x i) (hm : ∀ i, x i ≤ 13/8)
    (hp : 0 < m) (hl : 0 < x m) (hd : d m = 0)
    (δ : ℝ) (hc : ∀ x : ℝ, 0 ≤ x → x ≤ 13/8 →
      θ*x + δ ≤ exp 1*(exp θ/4) + 1/6*(exp 1)^3*(exp θ/4)^3 +
        x * LocalFlow.penalty x 1 - (2+x)*log (1+x))
    (P : ℕ → ℝ) (hP : ∀ k : ℕ, (if k=1 then δ else 0) + P k ≤
      exp 1*(exp θ/4)^k + 1/6*(exp 1)^3*((exp θ/4)^3)^k)
    (s : ℕ) (hs : s ≤ m) (he : ∀ i, i < s → x i = 0)
    (ha : ∑ i ∈ range m, x (i+1)*levy t (x (i+1)) (d (i+1)) + opening (d s) + log (1+x m) + (log (1+x m)+20/27) ≤
      ∑ i ∈ range m, (2+x (i+1))*log (1+x (i+1))) :
    (θ - loss t) * (∑ i ∈ range m, (d (i+1):ℝ)*x (i+1)) +
      (∑ i ∈ range m, if d (i+1) = 1 then δ else 0) +
      ((∑ i ∈ range m, if i+1 < s then P (d (i+1)) else 0) + opening (d s)) ≤
      exp 1*((∑ i ∈ range m, (exp θ/4)^(d (i+1)))-1) + 1/20 +
      1/6*(exp 1)^3*((∑ i ∈ range m, ((exp θ/4)^3)^(d (i+1)))-1) := by
  cases m with
  | zero => omega
  | succ k =>
    have S := sum_le_sum (s := range k) fun i _ =>
      early_credit t (x (i+1)) θ (d (i+1)) (hx _) (hm _) δ hc P hP (i+1) s (he _)
    rw [sum_add_distrib, sum_add_distrib, sum_sub_distrib, sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum,
      ← mul_sum] at S
    simp only [sum_range_succ,not_lt_of_ge hs, hd, Nat.zero_ne_one, if_false, Nat.cast_zero, pow_zero, zero_mul, add_zero] at ha ⊢
    rw [show levy t (x (k+1)) 0 = log (x (k+1)) by simp [levy]] at ha
    linarith only [S,ha,end_cost _ hl (hm _)]

theorem estimate_more {n : ℕ} (O : AUSO n) (v : Bio.RandomEdgeAUSO.Cube n) (θ t : ℝ)
    (ht0 : 0 ≤ t) (htu : t ≤ 2/5) (htl : 8/13 ≤ slope t)
    (δ : ℝ) (hc : ∀ x : ℝ, 0 ≤ x → x ≤ 13/8 →
      θ*x + δ ≤ exp 1*(exp θ/4) + 1/6*(exp 1)^3*(exp θ/4)^3 +
        x * LocalFlow.penalty x 1 - (2+x)*log (1+x))
    (P : ℕ → ℝ) (hP : ∀ k : ℕ, (if k=1 then δ else 0) + P k ≤
      exp 1*(exp θ/4)^k + 1/6*(exp 1)^3*((exp θ/4)^3)^k) (G : ℝ)
    (hG : G ≤ (∑ i ∈ range (2^n), if i+1 < idx O v then P (degrees O (i+1)) else 0) +
      opening (degrees O (idx O v))) :
    (θ - loss t) * expSteps O v ≤ slope t * (exp 1*((1+exp θ/4)^n-1) + 1/20 +
      1/6*(exp 1)^3*((1+(exp θ/4)^3)^n-1) - n*δ - G) := by
  have ht (e : Arc O) : dst O e ≤ 2^n := (topoRank O (flipAt e.1 e.2.val)).isLt
  obtain ⟨w, hw⟩ := exists_flow (src O) (dst O) (2^n) (arc_order O) ht
    (live_arc O) (idx O v) (Nat.succ_pos _) (topoRank O v).isLt
  have he := expected hw (value O) (walk_sink O) (walk_bellman O)
  rw [value, read_idx, count_arc] at he
  have hr := reach hw
  obtain ⟨hw0,hw1,early,hs,sink,hb⟩ := hw
  let x := fun i => w i / slope t
  have L : 0 < slope t := by linarith only [htl]
  have hx : ∀ i, 0 ≤ x i := fun i => div_nonneg (hw0 i) L.le
  have hm : ∀ i, x i ≤ 13/8 := fun i => (div_le_iff₀ L).mpr (by linarith only [hw1 i,htl])
  have sc (i : ℕ) : w i = slope t * x i := (mul_div_cancel₀ (w i) L.ne').symm
  have hp : 0 < 2^n := by positivity
  have ho (e : Arc O) := (arc_order O e).le
  have hxm : 10/7 ≤ x (2^n) := by
    unfold x
    rw [sink, le_div_iff₀ L]
    unfold TiltEdge.slope
    linarith only [log_two_lt_d9,mul_nonneg gain_pos.le ht0]
  have sv : (degrees O (idx O v):ℝ)*w (idx O v) ≤ 1 := by
    rw [degrees,read_idx]
    exact source_bound O v w early hb
  have A := account_more t L (2^n) (idx O v) hp (Nat.succ_pos _) x w (src O) (dst O) (degrees O) hx sc hs
    (hw1 _) sink sv (hm _) (fun e => (ho e).trans (ht e)) ho hr hb
    (fun j hj => per_label t ht0 htu L n _ j (topoEquiv O).symm _ _ _ x w hx sc ho hr
      (count_arc O) (edge_match O) hp hj hxm)
  have hl : 0 < x (2^n) := by unfold x; rw [sink]; positivity
  have hd : degrees O (2^n) = 0 := by
    rw [degrees, ← idx_last O, read_idx, outIdx_globalSink, Finset.card_empty]
  have B := row_more t _ θ _ _ hx hm hp hl hd δ hc P hP (idx O v)
    (topoRank O v).isLt (fun i hi => by unfold x; rw [early i hi,zero_div]) A
  rw [histogram, histogram, singles] at B
  have eq : expSteps O v = slope t * ∑ i ∈ range (2^n), (degrees O (i+1):ℝ)*x (i+1) := by
    rw [he, mul_sum]
    exact sum_congr rfl fun i _ => by rw [sc]; ring
  rw [eq, mul_left_comm]
  apply mul_le_mul_of_nonneg_left _ L.le
  linarith only [B,hG]

end
end TiltFlow

/-! A strict superset of the starting outmap forces a vertex to be
earlier. Their generating function (earlier) recovers the factor
1 - (1/5)^d for a start of degree d, without changing the remainder
199/200 in the asymptotic bound. -/
namespace OrderFilter
open Finset Bio.RandomEdgeAUSO SuffixAUSO SiblingWalk
noncomputable section

/-- A vertex pointing outward along a whole face precedes every
vertex of that face. A vertex pointing inward comes after them. -/
theorem extreme {n : ℕ} (O : AUSO n) (v w : Cube n) (S : Finset (Fin n))
    (hfix : ∀ i ∉ S, w i = v i) (b : Bool) (hb : ∀ i ∈ S, O.orient v i = b) :
    if b then idx O v ≤ idx O w else idx O w ≤ idx O v := by
  classical
  let T := univ.filter fun y : Cube n => ∀ i ∉ S, y i = v i
  have hw : w ∈ T := mem_filter.mpr ⟨Finset.mem_univ _, hfix⟩
  have stays (u : Cube n) (hu : u ∈ T) (j : Fin n) (hj : j ∈ S) : flipAt u j ∈ T := by
    refine mem_filter.mpr ⟨Finset.mem_univ _,fun i hi => ?_⟩
    rw [flipAt_ne_coord _ (show i ≠ j by rintro rfl; contradiction)]
    exact (mem_filter.mp hu).2 i hi
  cases b
  · obtain ⟨u,hu,he⟩ := exists_max_image T (idx O) ⟨w,hw⟩
    have e : u = v := by
      apply separate O v u S (mem_filter.mp hu).2
      intro i hi
      rw [hb i hi]
      apply Bool.eq_false_iff.mpr
      intro h
      exact (not_lt_of_ge (he _ (stays u hu i hi)))
        (Nat.succ_lt_succ (topoRank_lt_of_orient O h))
    subst u
    exact he w hw
  obtain ⟨u,hu,he⟩ := exists_min_image T (idx O) ⟨w,hw⟩
  have e : u = v := by
    apply separate O v u S (mem_filter.mp hu).2
    intro i hi
    rw [hb i hi]
    by_contra h
    exact (not_lt_of_ge (he _ (stays u hu i hi)))
      (Nat.succ_lt_succ (back O (Bool.eq_false_iff.mpr h)))
  subst u
  exact he w hw

/-- Any linear extension of the directed graph orders the outmaps by
reverse inclusion. Splice coordinates on opposite sides of the cut. -/
theorem antitone {n : ℕ} (O : AUSO n) {u v : Cube n}
    (h : outIdx O v ⊆ outIdx O u) : idx O u ≤ idx O v := by
  let w : Cube n := fun i => if i ∈ outIdx O v then v i else u i
  have a : idx O u ≤ idx O w := extreme O u w (outIdx O u)
    (fun i hi => if_neg (mt (fun hv => h hv) hi)) true (fun i hi => (mem_outIdx_iff O u i).mp hi)
  have b : idx O w ≤ idx O v := extreme O v w (outIdx O v)ᶜ
    (fun i hi => if_pos (by simpa using hi)) false
    (fun i hi => Bool.eq_false_iff.mpr (mt (mem_outIdx_iff O v i).mpr (Finset.mem_compl.mp hi)))
  exact a.trans b

theorem strict {n : ℕ} (O : AUSO n) {u v : Cube n}
    (h : outIdx O v ⊆ outIdx O u) (hne : u ≠ v) : idx O u < idx O v := by
  refine lt_of_le_of_ne (antitone O h) ?_
  intro e
  exact hne ((topoEquiv O).symm.injective (Fin.ext (Nat.succ.inj e)))

theorem supersets {n : ℕ} (S : Finset (Fin n)) (y : ℝ) :
    (∑ T : Finset (Fin n), if S ⊆ T then y^T.card else 0) =
      y^S.card * (1+y)^(n-S.card) := by
  classical
  have h : ((1+y)^(n-S.card)) = ∑ U ∈ Sᶜ.powerset, y^U.card := by
    simpa [Finset.card_compl] using (Finset.prod_one_add (f := fun _ : Fin n => y) Sᶜ)
  rw [h,mul_sum,← sum_filter]
  symm
  refine sum_bij (fun U _ => S ∪ U) ?_ ?_ ?_ ?_
  · intro U _
    exact mem_filter.mpr ⟨Finset.mem_univ _,Finset.subset_union_left⟩
  · intro U hu V hv he
    have du := mem_powerset.mp hu
    have dv := mem_powerset.mp hv
    ext i
    have e := Finset.ext_iff.mp he i
    rw [Finset.mem_union,Finset.mem_union] at e
    by_cases h : i ∈ S
    · exact iff_of_false (fun h' => Finset.mem_compl.mp (du h') h) (fun h' => Finset.mem_compl.mp (dv h') h)
    simpa [h] using e
  · intro T ht
    exact ⟨T \ S,mem_powerset.mpr (fun _ hu => Finset.mem_compl.mpr (Finset.mem_sdiff.mp hu).2),
      Finset.union_sdiff_of_subset (mem_filter.mp ht).2⟩
  intro U hu
  have hd : Disjoint S U := Finset.disjoint_left.mpr fun _ hi hj =>
    Finset.mem_compl.mp ((mem_powerset.mp hu) hj) hi
  rw [Finset.card_union_of_disjoint hd,pow_add]

def missed (n d : ℕ) (y : ℝ) := y^d*((1+y)^(n-d)-1)

theorem earlier {n : ℕ} (O : AUSO n) (v : Cube n) (y : ℝ) (hy : 0 ≤ y) :
    missed n (outIdx O v).card y ≤
      ∑ u, if idx O u < idx O v then y^(outIdx O u).card else 0 := by
  classical
  let e := Equiv.ofBijective (outIdx O) (outIdx_bijective O)
  have ss := e.sum_comp (fun T => if outIdx O v ⊆ T then y^T.card else 0)
  rw [supersets] at ss
  have all : (∑ u, if outIdx O v ⊆ outIdx O u then y^(outIdx O u).card else 0) ≤
      ∑ u, ((if idx O u < idx O v then y^(outIdx O u).card else 0) +
        (if v = u then y^(outIdx O v).card else 0)) := by
    apply sum_le_sum
    intro u _
    by_cases he : u = v
    · subst u
      simp
    rw [if_neg (Ne.symm he),add_zero]
    split
    next h =>
      rw [if_pos (strict O h he)]
    split <;> positivity
  rw [sum_add_distrib,sum_ite_eq,if_pos (Finset.mem_univ v)] at all
  change (∑ u, if outIdx O v ⊆ outIdx O u then y^(outIdx O u).card else 0) = _ at ss
  unfold missed
  linarith only [ss,all]

def portion (s : ℕ) := (1/5:ℝ)^s
def driftRate (n : ℕ) := 4/((n:ℝ)+5/2)

open Real TiltEdge TiltFlow

theorem start_piece (s : ℕ) (hs : 1 ≤ s) (y : ℝ) (hy : 0 ≤ y) (hu : y ≤ 2/5) :
    exp 1*y^s ≤ opening s + portion s*11 := by
  have a : exp 1 ≤ 11/4 := by linarith only [exp_one_lt_d9]
  refine le_trans (mul_le_mul a (pow_le_pow_left₀ hy hu s) (by positivity) (by norm_num)) ?_
  by_cases t : 3 ≤ s
  · have h := pow_le_pow_of_le_one (by norm_num : (0:ℝ) ≤ 2/5) (by norm_num) t
    have ho : (56:ℝ)/100 ≤ opening s := by
      unfold opening
      split
      · norm_num
      split
      · norm_num
      exact le_rfl
    have hh : 0 ≤ portion s := by unfold portion; positivity
    linarith only [h,hh,ho]
  have u : s ≤ 2 := by omega
  interval_cases s <;> norm_num [opening,portion]

theorem drift_nonneg (n : ℕ) : 0 ≤ driftRate n := by unfold driftRate; positivity

theorem displaced (n s : ℕ) (hs : 1 ≤ s) (hn : s ≤ n) (y : ℝ) (hy : 0 ≤ y)
    (h : (1+y)*(1/5)*(1+driftRate n) ≤ y) :
    portion s * ((1+y)^n * (1+driftRate n)) ≤ y^s * (1+y)^(n-s) := by
  have d := drift_nonneg n
  have h1 : 1+driftRate n ≤ (1+driftRate n)^s := by
    simpa using pow_le_pow_right₀ (show (1:ℝ) ≤ 1+driftRate n by linarith only [d]) hs
  have q := pow_le_pow_left₀ (by positivity) h s
  rw [mul_pow,mul_pow] at q
  have main := mul_le_mul_of_nonneg_right
    ((mul_le_mul_of_nonneg_left h1 (by positivity)).trans q)
    (show 0 ≤ (1+y)^(n-s) by positivity)
  refine le_trans (le_of_eq ?_) main
  rw [show (1+y)^n = (1+y)^s*(1+y)^(n-s) by rw [← pow_add,Nat.add_sub_of_le hn]]
  unfold portion
  ring

def budgetAt (n : ℕ) (y : ℝ) :=
  exp 1*((1+y)^n-1) + 1/20 + 1/6*(exp 1)^3*((1+y^3)^n-1)

theorem adjusted (n s : ℕ) (hs : 1 ≤ s) (hn : s ≤ n) (y : ℝ) (hy : 0 ≤ y) (hu : y ≤ 2/5)
    (h : (1+y)*(1/5)*(1+driftRate n) ≤ y)
    (hm : 11+1/20+3.35*((1+y^3)^n-1) ≤ 2.7*(1+driftRate n*(1+y)^n)) :
    portion s * budgetAt n y ≤ exp 1 * missed n s y + opening s := by
  have d := drift_nonneg n
  have h3 : 1/6*(exp 1)^3 ≤ 3.35 := by
    linarith only [pow_le_pow_left₀ (exp_pos _).le exp_one_lt_d9.le 3]
  have he : (2.7:ℝ) ≤ exp 1 := by linarith only [exp_one_gt_d9]
  have h1 := mul_le_mul_of_nonneg_left (displaced n s hs hn y hy h) (exp_pos 1).le
  have p : 0 ≤ portion s := by unfold portion; positivity
  have h2 := mul_le_mul_of_nonneg_left (hm.trans
    (mul_le_mul_of_nonneg_right he (by positivity))) p
  have h4 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right h3
    (sub_nonneg.mpr (one_le_pow₀ (n := n) (show 1 ≤ 1+y^3 by linarith [pow_nonneg hy 3])))) p
  unfold budgetAt missed
  linarith only [h1,h2,h4,start_piece s hs y hy hu]

theorem by_degree {n : ℕ} (O : AUSO n) (v : Cube n)
    (θ t : ℝ) (ht0 : 0 ≤ t) (htu : t ≤ 2/5) (htl : 8/13 ≤ slope t) :
    (θ - loss t) * expSteps O v ≤ slope t *
      (budgetAt n (exp θ/4) - (exp 1 * missed n (outIdx O v).card (exp θ/4) +
        opening (outIdx O v).card)) := by
  let y := exp θ/4
  have hy : 0 ≤ y := by unfold y; positivity
  have c (x : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 13/8) :
      θ*x + 0 ≤ exp 1*y + 1/6*(exp 1)^3*y^3 + x*LocalFlow.penalty x 1 - (2+x)*log (1+x) := by
    simpa [y] using major x θ 1 hx hx'
  let P := fun k : ℕ => exp 1*y^k
  have hP (k : ℕ) : (if k=1 then (0:ℝ) else 0) + P k ≤
      exp 1*y^k + 1/6*(exp 1)^3*(y^3)^k := by
    rw [ite_self,zero_add]
    exact le_add_of_nonneg_right (by positivity)
  have g : exp 1 * missed n (outIdx O v).card y + opening (outIdx O v).card ≤
      (∑ i ∈ range (2^n), if i+1 < idx O v then P (degrees O (i+1)) else 0) +
        opening (degrees O (idx O v)) := by
    rw [sum_idx O (fun i => if i < idx O v then P (degrees O i) else 0)]
    simp only [degrees,read_idx,P]
    apply add_le_add _ le_rfl
    have a := mul_le_mul_of_nonneg_left (earlier O v y hy) (exp_pos 1).le
    simpa only [mul_sum,mul_ite,mul_zero] using a
  simpa only [budgetAt,mul_zero,sub_zero] using estimate_more O v θ t ht0 htu htl 0 c P hP _ g

theorem remaining_nonneg (s : ℕ) : 0 ≤ 1-portion s := by
  unfold portion
  exact sub_nonneg.mpr (pow_le_one₀ (by norm_num) (by norm_num))

theorem reduced {n : ℕ} (O : AUSO n) (v : Cube n) (hd : 1 ≤ (outIdx O v).card)
    (θ t : ℝ) (ht0 : 0 ≤ t) (htu : t ≤ 2/5) (htl : 8/13 ≤ slope t)
    (y : ℝ) (eq : exp θ/4 = y) (hu : y ≤ 2/5)
    (h : (1+y)*(1/5)*(1+driftRate n) ≤ y)
    (hm : 11+1/20+3.35*((1+y^3)^n-1) ≤ 2.7*(1+driftRate n*(1+y)^n)) :
    (θ - loss t) * expSteps O v ≤
      (1 - portion (outIdx O v).card) * (slope t * budgetAt n y) := by
  have z := by_degree O v θ t ht0 htu htl
  have hy : 0 ≤ y := by rw [← eq]; positivity
  rw [eq] at z
  have hn : (outIdx O v).card ≤ n :=
    (card_le_univ _).trans_eq (Fintype.card_fin _)
  rw [mul_left_comm]
  refine z.trans (mul_le_mul_of_nonneg_left ?_ (by linarith only [htl]))
  linarith only [adjusted n _ hd hn y hy hu h hm]

set_option maxHeartbeats 4000000 in
theorem medium (n : ℕ) (hl : 7 ≤ n) (hu : n ≤ 53) :
    let y := (1+5/((n:ℝ)+3/2))/4
    y ≤ 2/5 ∧ (1+y)*(1/5)*(1+driftRate n) ≤ y ∧
    11+1/20+3.35*((1+y^3)^n-1) ≤ 2.7*(1+driftRate n*(1+y)^n) := by
  dsimp only
  unfold driftRate
  interval_cases n <;> norm_num

theorem tail_growth (n : ℕ) (hn : 54 ≤ n) :
    ((n:ℝ)+5/2)*(12 + 3.35*(133/125:ℝ)^n) ≤ 10*(5/4:ℝ)^n := by
  induction n,hn using Nat.le_induction with
  | base => norm_num
  | succ n hn ih =>
    have a : (54:ℝ) ≤ n := by exact_mod_cast hn
    rw [pow_succ,pow_succ,Nat.cast_succ]
    linarith only [ih,a,mul_le_mul_of_nonneg_right a (show 0 ≤ (133/125:ℝ)^n by positivity),
      show 0 ≤ (133/125:ℝ)^n by positivity]

theorem high (n : ℕ) (hn : 54 ≤ n) :
    let y := (1+5/(n:ℝ))/4
    y ≤ 2/5 ∧ (1+y)*(1/5)*(1+driftRate n) ≤ y ∧
    11+1/20+3.35*((1+y^3)^n-1) ≤ 2.7*(1+driftRate n*(1+y)^n) := by
  intro y
  have h : (54:ℝ) ≤ n := by exact_mod_cast hn
  have hl : 0 < (n:ℝ) := by linarith only [h]
  have hn' : 0 < (n:ℝ)+5/2 := by positivity
  have hu : y ≤ 2/5 := by unfold y; field_simp; linarith only [h]
  refine ⟨hu,?_,?_⟩
  · unfold y driftRate
    field_simp
    linarith only [h]
  have hy : 0 < y := by unfold y; positivity
  have z : 1+y^3 ≤ 133/125 := by
    linarith only [pow_le_pow_left₀ hy.le hu 3]
  have z' : 5/4 ≤ 1+y := by unfold y; linarith only [show 0 ≤ 5/(n:ℝ) by positivity]
  have g := tail_growth n hn
  have sm := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) z n) hn'.le
  have lg := pow_le_pow_left₀ (by norm_num) z' n
  have c : 12 + 3.35*(1+y^3)^n ≤ driftRate n*(1+y)^n * 2.7 := by
    unfold driftRate
    field_simp
    linarith only [g,sm,lg,show 0 ≤ (1+y)^n by positivity]
  linarith only [c]

end
end OrderFilter

namespace FamilyWalk
open Real Finset Bio.RandomEdgeAUSO MetricWalk SuffixAUSO SiblingWalk
noncomputable section

/-- Total price on all labels containing a fixed s-element set. -/
def binSum (F : ℕ → ℝ) (n s : ℕ) :=
  ∑ j ∈ range (n-s+1), ((n-s).choose j : ℝ)*F (s+j)

theorem by_sets {n : ℕ} (S : Finset (Fin n)) (F : ℕ → ℝ) :
    (∑ T : Finset (Fin n), if S ⊆ T then F T.card else 0) = binSum F n S.card := by
  classical
  have a : ∑ U ∈ Sᶜ.powerset, F (S.card + U.card) = binSum F n S.card := by
    have maps : ∀ U ∈ Sᶜ.powerset, U.card ∈ range (n-S.card+1) := by
      intro U hu
      have b := Finset.card_le_card (mem_powerset.mp hu)
      rw [card_compl,Fintype.card_fin] at b
      exact mem_range.mpr (Nat.lt_succ_of_le b)
    unfold binSum
    rw [← sum_fiberwise_of_maps_to maps]
    apply sum_congr rfl
    intro j _
    have eq : Sᶜ.powerset.filter (fun U => U.card = j) = Sᶜ.powersetCard j := by
      ext U
      simp [mem_powersetCard]
    rw [sum_congr rfl (fun U hu => show F (S.card + U.card) = F (S.card + j) by
      rw [(mem_filter.mp hu).2]),sum_const,eq,nsmul_eq_mul,card_powersetCard,card_compl,
      Fintype.card_fin]
  rw [← a,← sum_filter]
  symm
  refine sum_bij (fun U _ => S ∪ U) ?_ ?_ ?_ ?_
  · intro U _
    exact mem_filter.mpr ⟨Finset.mem_univ _,Finset.subset_union_left⟩
  · intro U hu V hv he
    have du := mem_powerset.mp hu
    have dv := mem_powerset.mp hv
    ext i
    have e := Finset.ext_iff.mp he i
    rw [Finset.mem_union,Finset.mem_union] at e
    by_cases h : i ∈ S
    · exact iff_of_false (fun h' => Finset.mem_compl.mp (du h') h) (fun h' => Finset.mem_compl.mp (dv h') h)
    simpa [h] using e
  · intro T ht
    exact ⟨T \ S,mem_powerset.mpr (fun _ hu => Finset.mem_compl.mpr (Finset.mem_sdiff.mp hu).2),
      Finset.union_sdiff_of_subset (mem_filter.mp ht).2⟩
  intro U hu
  have hd : Disjoint S U := Finset.disjoint_left.mpr fun _ hi hj =>
    Finset.mem_compl.mp ((mem_powerset.mp hu) hj) hi
  rw [Finset.card_union_of_disjoint hd]

def degree {n : ℕ} (O : AUSO n) (u : Cube n) := (outIdx O u).card

theorem after_price {n : ℕ} (O : AUSO n) (a : Cube n) (F : ℕ → ℝ) (hf : ∀ d ≤ n, 0 ≤ F d) :
    (∑ u, if idx O a < idx O u then F (degree O u) else 0) ≤
      binSum F n 0 - binSum F n (degree O a) := by
  classical
  let e := Equiv.ofBijective (outIdx O) (outIdx_bijective O)
  have tot : ∑ u, F (degree O u) = binSum F n 0 := by
    have b := by_sets (n := n) ∅ F
    simpa [degree,e] using (e.sum_comp (fun S => F S.card)).trans (by simpa using b)
  have omitSum :
      (∑ u, if outIdx O a ⊆ outIdx O u then F (degree O u) else 0) =
        binSum F n (degree O a) :=
    (e.sum_comp (fun S => if outIdx O a ⊆ S then F S.card else 0)).trans (by_sets _ F)
  rw [← tot,← omitSum,le_sub_iff_add_le,← sum_add_distrib]
  apply sum_le_sum
  intro u _
  have h := hf (degree O u) ((card_le_univ _).trans_eq (Fintype.card_fin n))
  by_cases hsub : outIdx O a ⊆ outIdx O u
  · rw [if_pos hsub,if_neg (not_lt_of_ge (OrderFilter.antitone O hsub)),zero_add]
  rw [if_neg hsub,add_zero]
  split <;> first | exact le_rfl | exact h


/-- A uniform exponential base, reduced when the start has at most
four outgoing edges. A start of degree zero is already the sink. -/
def startBase (d : ℕ) : ℝ :=
  if d ≤ 1 then 791/500 else if d = 2 then 16305/10000 else if d = 3 then 16423/10000
  else if d = 4 then 16445/10000 else 16449/10000

theorem cap_base (d : ℕ) : 0 ≤ startBase d ∧ startBase d ≤ 16449/10000 := by
  unfold startBase
  split_ifs <;> norm_num

/-- Guaranteed saving at the first processed successor. -/
def rebate : ℕ → ℝ
  | 2 => 100108/1000000
  | 3 => 59875/1000000
  | 4 => 34194/1000000
  | 5 => 18903/1000000
  | 6 => 13074/1000000
  | 7 => 9490/1000000
  | _ => 0

set_option maxHeartbeats 9000000 in
theorem rebate_ok (d e : ℕ) (hd : 2 ≤ d) (hu : d ≤ 7) (he : d-1 ≤ e) (ht : e ≤ 7) :
    let q := 1/(d:ℝ)
    q - F q + e*F (q/e) + q*((extra e - saving e)*(1-q)) +
      bonus d q + rebate d ≤ costR e + bonus (d-1) q + bonus e (q/e) := by
  interval_cases d <;> interval_cases e <;>
    norm_num [costR,F,hinge,max_def,extra,excess,saving,bonus,rate,increment,rebate]

def finalCredit (d : ℕ) : ℝ := if d = 1 then 0 else closeCredit

set_option maxHeartbeats 6000000 in
theorem tabulateR (m d : ℕ) (hn : 1 ≤ m) (hn' : m ≤ 7) (hd : 1 ≤ d) (hd' : d ≤ m) :
    binSum costR m 0 - binSum costR m d +
      1 + d*F (1/(d:ℝ)) - F 1 - bonus d (1/(d:ℝ)) - rebate d -
        finalCredit d ≤ startBase d ^ m := by
  interval_cases m <;> interval_cases d <;>
    norm_num [rebate,finalCredit,closeCredit,startBase,binSum,sum_range_succ,Nat.choose,costR,F,hinge,max_def,bonus,rate,increment]

/-- At the first successor all the mass lies on one family. The recipients
are empty, and the other members together carry exactly the complementary
mass. Both facts are lost in the general per-vertex estimate. -/
theorem first_transfer {n : ℕ} (O : AUSO n) (hn : n ≤ 7)
    (s v : Cube n) (R T : Finset (Cube n))
    (hR : R = nextSet O s) (hT : T = nextSet O v)
    (p : Cube n → ℝ) (hdef : ∀ w, p w = if w ∈ R then 1/(R.card:ℝ) else 0)
    (hp : ∑ u, p u = 1) (h0 : ∀ u, 0 ≤ p u)
    (hv : v ∈ R) (hd : 2 ≤ R.card) (he : R.card-1 ≤ T.card) :
    p v + pot (send p v T) + bonus R.card (p v) + rebate R.card ≤
      costR T.card + pot p + bonus (R.erase v).card (p v) + bonus T.card (p v/T.card) := by
  classical
  subst R T
  let R := nextSet O s
  let T := nextSet O v
  have hvt : v ∉ T := fun h => (lt_irrefl _) (ahead h).1
  have dis (w : Cube n) (hw : w ∈ R) : w ∉ T := by
    intro h
    have g := edgeK v (outIdx O v) w h
    have f := sameK s (outIdx O s) hv hw
    linarith
  have zero (w : Cube n) (hw : w ∈ T) : p w = 0 :=
    (hdef w).trans (if_neg (fun a => dis w a hw))
  have ur : R.card ≤ 7 := by
    unfold R
    rw [count_next]
    exact ((card_le_univ _).trans_eq (Fintype.card_fin n)).trans hn
  have ut : T.card ≤ 7 := by
    unfold T
    rw [count_next]
    exact ((card_le_univ _).trans_eq (Fintype.card_fin n)).trans hn
  have pos : 1 ≤ T.card := by change R.card - 1 ≤ T.card at he; change 2 ≤ R.card at hd; omega
  have pos' : 1 ≤ (outIdx O v).card := by rw [← count_next]; exact pos
  have ut' : (outIdx O v).card ≤ 7 := by rw [← count_next]; exact ut
  have c := changeS p v T hvt pos hn hp h0 (outIdx O v) rfl (R.erase v)
    (fun w hw => by
      obtain ⟨ne,mem⟩ := mem_erase.mp hw
      refine ⟨ne,dis w mem,?_⟩
      unfold T
      rw [count_next]
      exact sharper O hv mem ne pos' ut')
  have wt : ∑ u ∈ R.erase v, p u = 1 - p v := by
    have all : ∑ u ∈ R, p u = 1 := by
      rw [← hp]
      apply sum_subset (subset_univ _)
      exact fun u _ hu => (hdef u).trans (if_neg hu)
    exact eq_sub_of_add_eq ((sum_erase_add _ p hv).trans all)
  rw [wt,sum_eq_zero zero] at c
  have num := rebate_ok R.card T.card hd ur he ut
  have pv : p v = 1 / (R.card:ℝ) := (hdef v).trans (if_pos hv)
  dsimp only at num
  rw [← pv] at num
  have diff : (∑ u ∈ T, (F (p u + p v / (T.card:ℝ)) - F (p u))) =
      (T.card:ℝ) * F (p v / T.card) := by
    rw [← nsmul_eq_mul,← sum_const]
    exact sum_congr rfl fun u hu => by rw [zero u hu,F_zero,zero_add,sub_zero]
  change p v + pot (send p v T) + bonus R.card (p v) + rebate R.card ≤
    costR T.card + pot p + bonus (R.erase v).card (p v) + bonus T.card (p v/T.card)
  unfold pot
  rw [effect p v T hvt (fun _ x => F x),F_zero,diff,card_erase_of_mem hv]
  linarith only [c,num]

theorem first_sweep {n : ℕ} (O : AUSO n) (hn : n ≤ 7) (s : Cube n)
    (R : Finset (Cube n)) (hR : R = nextSet O s) (p : Cube n → ℝ)
    (hdef : ∀ w, p w = if w ∈ R then 1/(R.card:ℝ) else 0)
    (hp : ∑ u, p u = 1) (h0 : ∀ u, 0 ≤ p u) (sz : 2 ≤ R.card) :
    (∑ u, p u * expSteps O u) + F 1 + bonus R.card (1/(R.card:ℝ)) + rebate R.card + closeCredit ≤
      (∑ u ∈ (univ.filter (fun u => (topoRank O s).val < (topoRank O u).val)).erase
        (globalSink O), costR (outIdx O u).card) + pot p := by
  classical
  let A := (univ.filter (fun u => (topoRank O s).val < (topoRank O u).val)).erase (globalSink O)
  obtain ⟨v,hv,hmin⟩ := exists_min_image R (fun w => (topoRank O w).val)
    (card_pos.mp (by omega))
  have sub : R ⊆ nextSet O s := hR.subset
  have ne := spread_rank O sub hv hmin
  rw [card_erase_of_mem hv] at ne
  have hd : (outIdx O v).card ≠ 0 := by omega
  let S := A.filter fun w => (topoRank O v).val ≤ (topoRank O w).val
  have keep (w : Cube n) (hw : w ∈ R) (hg : w ≠ globalSink O) : w ∈ S :=
    mem_filter.mpr ⟨mem_erase.mpr ⟨hg,mem_filter.mpr ⟨mem_univ _,(ahead (sub hw)).1⟩⟩,hmin w hw⟩
  have hvS := keep v hv (fun e => hd ((card_outIdx_eq_zero_iff O v).mpr e))
  have hnos : globalSink O ∉ S := fun h => notMem_erase _ _ (mem_filter.mp h).1
  have hs (u : Cube n) (hu : u ∉ S) (hg : u ≠ globalSink O) : p u = 0 :=
    (hdef u).trans (if_neg (fun h => hu (keep u h hg)))
  have hclosed (u : Cube n) (hu : u ∈ S) (w : Cube n)
      (hw : (topoRank O u).val < (topoRank O w).val) (hg : w ≠ globalSink O) : w ∈ S := by
    obtain ⟨ha,le⟩ := mem_filter.mp hu
    exact mem_filter.mpr ⟨mem_erase.mpr ⟨hg,mem_filter.mpr ⟨mem_univ _,
      lt_trans (mem_filter.mp (mem_erase.mp ha).2).2 hw⟩⟩,le.trans hw.le⟩
  let T := nextSet O v
  have ht : R.card-1 ≤ T.card := by unfold T; rw [count_next]; exact ne
  have z := first_transfer O hn s v R T hR rfl p hdef hp h0 hv sz ht
  have hd' : 0 < (T.card:ℝ) := by exact_mod_cast (show 0 < T.card by omega)
  have hvt : v ∉ T := fun h => (lt_irrefl _) (ahead h).1
  have hp' := linear p v T hvt (fun _ => 1)
  simp only [mul_one,sum_const,nsmul_eq_mul,hp,div_mul_cancel₀ _ hd'.ne',sub_add_cancel] at hp'
  have h0' (u : Cube n) : 0 ≤ send p v T u := by
    unfold send
    split
    · exact le_rfl
    split
    · exact add_nonneg (h0 _) (div_nonneg (h0 _) hd'.le)
    exact h0 _
  have hs' (u : Cube n) (hu : u ∉ S.erase v) (hg : u ≠ globalSink O) :
      send p v T u = 0 := by
    by_cases he : u = v
    · simp [send,he]
    have h : u ∉ S := fun h => hu (mem_erase.mpr ⟨he,h⟩)
    have ht : u ∉ T := fun hx => h (hclosed v hvS u (ahead hx).1 hg)
    simp [send,he,ht,hs u h hg]
  have hc (u : Cube n) (hu : u ∈ S.erase v) (w : Cube n)
      (hw : (topoRank O u).val < (topoRank O w).val) (hg : w ≠ globalSink O) :
      w ∈ S.erase v := by
    have hh := (mem_erase.mp hu).2
    refine mem_erase.mpr ⟨?_,hclosed u hh w hw hg⟩
    intro he
    subst w
    exact (not_lt_of_ge ((mem_filter.mp hh).2)) hw
  let src : Bool → Cube n := fun b => if b then v else s
  let q : Bool → ℝ := fun b => if b then p v/T.card else p v
  let members : Bool → Finset (Cube n) := fun b => if b then T else R.erase v
  have hq : ∀ b, 0 ≤ q b := by
    intro b
    unfold q
    split
    · exact div_nonneg (h0 _) hd'.le
    exact h0 _
  have hr : ∀ b, members b ⊆ nextSet O (src b) := by
    rintro (_|_)
    · exact (erase_subset _ _).trans sub
    exact fun _ h => h
  have pv : p v = 1/(R.card:ℝ) := (hdef v).trans (if_pos hv)
  have pay (w : Cube n) : (∑ b, if w ∈ members b then q b else 0) ≤ send p v T w := by
    rw [Fintype.sum_bool]
    by_cases he : w = v
    · subst w
      simp [members,send,hvt]
    have eq : (if w ∈ R.erase v then p v else 0) = p w := by
      rw [pv,hdef w]
      simp [he]
    change (if w ∈ T then p v/T.card else 0) + (if w ∈ R.erase v then p v else 0) ≤ _
    rw [eq,add_comm]
    by_cases hit : w ∈ T <;> simp [send,he,hit]
  have left : ∀ b, ∀ w ∈ members b, w ≠ globalSink O → w ∈ S.erase v := by
    rintro (_|_) w hw hg
    · exact mem_erase.mpr ⟨(mem_erase.mp hw).1,keep _ (mem_of_mem_erase hw) hg⟩
    exact mem_erase.mpr ⟨fun e => hvt (e ▸ (show w ∈ T from hw)),
      hclosed v hvS w (ahead (show w ∈ T from hw)).1 hg⟩
  have step := sweepR O hn (S.erase v) (send p v T) hp' h0' hs'
    (fun he => hnos (mem_of_mem_erase he)) hc Bool src q hq members hr pay left
  have hrem : S.erase v ≠ ∅ := by
    obtain ⟨w,hw⟩ := Finset.card_pos.mp (show 0 < (R.erase v).card by
      rw [card_erase_of_mem hv]; omega)
    obtain ⟨u,hu⟩ := Finset.card_pos.mp (show 0 < T.card by omega)
    by_cases hg : u = globalSink O
    · have hne : w ≠ globalSink O := by
        intro hwg
        have hh : w ∈ T := by rw [hwg,← hg]; exact hu
        have a := sameK s (outIdx O s) (sub hv) (sub (mem_of_mem_erase hw))
        have b := edgeK v (outIdx O v) w hh
        linarith
      exact ne_empty_of_mem (left false w hw hne)
    exact ne_empty_of_mem (left true u hu hg)
  rw [if_neg hrem,Fintype.sum_bool] at step
  simp only [members,q,if_true,Bool.false_eq_true,if_false] at step
  have drop : (∑ u, send p v T u * expSteps O u) =
      (∑ u, p u * expSteps O u) - p v := by
    rw [linear p v T hvt (expSteps O),next_exp O v hd]
    change _ - p v * (1+(∑ u ∈ T, expSteps O u)/(T.card:ℝ)) + _ = _
    ring
  rw [drop] at step
  have bills := sum_erase_add _ (fun u => costR (outIdx O u).card) hvS
  have idT : T.card = (outIdx O v).card := count_next O v
  rw [← idT] at bills
  have mono : (∑ u ∈ S, costR (outIdx O u).card) ≤ ∑ u ∈ A, costR (outIdx O u).card := by
    apply sum_le_sum_of_subset_of_nonneg (filter_subset _ _)
    intro u _ _
    unfold costR
    split <;> norm_num
  rw [← pv]
  linarith only [step,bills,z,mono]

theorem first_bound {n : ℕ} (O : AUSO n) (hn : n ≤ 7)
    (v : Cube n) (hd : (outIdx O v).card ≠ 0) :
    expSteps O v + F 1 + bonus (outIdx O v).card (1/((outIdx O v).card:ℝ)) +
      rebate (outIdx O v).card + finalCredit (outIdx O v).card ≤
      (∑ u ∈ (univ.filter (fun u => (topoRank O v).val < (topoRank O u).val)).erase
        (globalSink O), costR (outIdx O u).card) + 1 +
        (outIdx O v).card * F (1/((outIdx O v).card:ℝ)) := by
  classical
  by_cases hl : (outIdx O v).card = 1
  · rw [finalCredit,if_pos hl,add_zero,show rebate (outIdx O v).card = 0 by rw [hl]; rfl,add_zero]
    exact afterR O hn v hd
  rw [finalCredit,if_neg hl]
  let T := nextSet O v
  let p := fun u => if u ∈ T then 1/(T.card:ℝ) else 0
  let S := (univ.filter (fun u => (topoRank O v).val < (topoRank O u).val)).erase (globalSink O)
  have hdp : 0 < (T.card:ℝ) := by
    unfold T
    rw [count_next]
    exact Nat.cast_pos.mpr (Nat.pos_of_ne_zero hd)
  have hp : ∑ u, p u = 1 := by
    unfold p
    rw [← sum_filter,show univ.filter (fun u => u ∈ T) = T by ext; simp,sum_const,nsmul_eq_mul]
    exact mul_div_cancel₀ 1 hdp.ne'
  have h0 (u : Cube n) : 0 ≤ p u := by unfold p; split <;> positivity
  have sz : 2 ≤ T.card := by unfold T; rw [count_next]; omega
  have hz := first_sweep O hn v T rfl p (fun _ => rfl) hp h0 sz
  have hpair : pair p p = 0 := by
    apply vanish
    intro u w hu hw
    have a : u ∈ T := by by_contra h; exact hu (if_neg h)
    have b : w ∈ T := by by_contra h; exact hw (if_neg h)
    exact sameK v (outIdx O v) a b
  have hpot : pot p = (outIdx O v).card * F (1/((outIdx O v).card:ℝ)) := by
    rw [pot,hpair,zero_div,add_zero]
    have he (u : Cube n) : F (p u) = if u ∈ T then F (1/(T.card:ℝ)) else 0 := by
      by_cases ht : u ∈ T <;> simp [p,ht]
    simp_rw [he]
    rw [← sum_filter,show univ.filter (fun u => u ∈ T) = T by ext; simp,sum_const,nsmul_eq_mul]
    unfold T
    rw [count_next]
  have he : expSteps O v = 1 + ∑ u, p u * expSteps O u := by
    rw [next_exp O v hd]
    unfold p
    simp_rw [ite_mul,zero_mul]
    rw [← sum_filter,show univ.filter (fun u => u ∈ T) = T by ext; simp,← mul_sum]
    unfold T
    ring
  rw [hpot,show T.card = (outIdx O v).card from count_next O v] at hz
  change _ ≤ (∑ u ∈ S, costR (outIdx O u).card) + 1 + _
  linarith only [hz,he]


theorem small_by_start {n : ℕ} (O : AUSO n) (hn : n ≤ 7) (v : Cube n) :
    expSteps O v ≤ startBase (outIdx O v).card ^ n := by
  classical
  by_cases hd : (outIdx O v).card = 0
  · rw [expSteps_eq_zero_of_card_zero O hd]
    exact pow_nonneg (cap_base _).1 _
  have hl : 1 ≤ degree O v := Nat.pos_of_ne_zero hd
  have hu : degree O v ≤ n := (card_le_univ _).trans_eq (Fintype.card_fin n)
  have h := first_bound O hn v hd
  let B := univ.filter fun u => (topoRank O v).val < (topoRank O u).val
  have eq : (∑ u ∈ B.erase (globalSink O), costR (outIdx O u).card) =
      ∑ u, if idx O v < idx O u then costR (degree O u) else 0 := by
    have a : costR (outIdx O (globalSink O)).card = 0 := by
      rw [outIdx_globalSink]; rfl
    have eqB : (∑ u ∈ B.erase (globalSink O), costR (outIdx O u).card) =
        ∑ u ∈ B, costR (outIdx O u).card := by
      by_cases hB : globalSink O ∈ B
      · have he := sum_erase_add B (fun u => costR (outIdx O u).card) hB
        rw [a,add_zero] at he
        exact he
      rw [erase_eq_of_notMem hB]
    rw [eqB]
    unfold B degree
    rw [sum_filter]
    simp only [idx,Nat.succ_lt_succ_iff]
  rw [eq] at h
  have t := tabulateR n (degree O v) (hl.trans hu) hn hl hu
  have p := after_price O v costR (by
    intro d de
    have du : d ≤ 7 := de.trans hn
    interval_cases d <;> norm_num [costR])
  simp only [degree] at p t h
  linarith only [p,t,h]


theorem smallR {n : ℕ} (O : AUSO n) (hn : n ≤ 7) (v : Cube n) :
    expSteps O v ≤ (16449/10000:ℝ)^n :=
  (small_by_start O hn v).trans (pow_le_pow_left₀ (cap_base _).1 (cap_base _).2 _)

end
end FamilyWalk

namespace TiltNumbers
open Real TiltEdge

theorem factor (r : ℝ) (hr : 0 ≤ r) :
    slope r ≤ log 2 * (1-193147/693148*r) := by
  have h : log 2 ≤ 693148/1000000 := by linarith only [log_two_lt_d9]
  unfold TiltEdge.slope gain
  linarith only [mul_le_mul_of_nonneg_right h hr]

theorem admissible (r : ℝ) (hr : r ≤ 2/5) : 8/13 ≤ slope r := by
  unfold TiltEdge.slope gain
  linarith only [hr,log_two_gt_d9]

set_option maxHeartbeats 1500000 in
theorem budget (x : ℝ) (hx : 54 ≤ x) :
    let r := 721/100/(x+1)
    let a := 1+1/(2*(x+1))
    let m := x+5/2
    let z := 1+25/(12*m^2)
    (1-193147/693148*r) * (1/a+1/32/m^2) ≤ (5/m*z - loss r) * ((x+199/200)/5) := by
  dsimp only
  unfold loss gain
  obtain ⟨t, ht, eq⟩ := exists_nonneg_add_of_le hx
  rw [← eq]
  apply sub_nonneg.mp
  field_simp
  ring_nf
  positivity

end TiltNumbers

namespace TiltNumbers
open Real TiltEdge EarlierCutoff Bio.RandomEdgeAUSO

theorem middle_numbers (n : ℕ) (hn : 6 ≤ n) (hu : n ≤ 53) :
    let x := 5/((n:ℝ)+3/2)
    let r := min (2/5:ℝ) (721/100/((n:ℝ)+1))
    let y := (1+x)/4
    let low := 2*x/(2+x) + 2/3*(x/(2+x))^3 - loss r
    0 < low ∧ (1-193147/693148*r) *
      (2.7183*((1+y)^n-1) + 1/20 + 3.348*((1+y^3)^n-1)) ≤
      low * (7.389/5*((n:ℝ)+199/200)*(5/4:ℝ)^n) := by
  dsimp only
  unfold loss gain
  interval_cases n <;> norm_num [min_def]

open Real Bio.RandomEdgeAUSO TiltEdge OrderFilter EarlierCutoff SuffixAUSO

theorem dlarge {n : ℕ} (O : AUSO n) (v : Cube n) (hn : 54 ≤ n) (hd : 1 ≤ (outIdx O v).card) :
    expSteps O v ≤ (1-portion (outIdx O v).card) *
      (log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n) := by
  have h54 : (54:ℝ) ≤ n := by exact_mod_cast hn
  have np : 0 < (n:ℝ) := by linarith
  let θ := log (1+5/(n:ℝ))
  let y := exp θ/4
  let B := (5/4:ℝ)^n
  let a := 1 + 1/(2*((n:ℝ)+1))
  let m := (n:ℝ)+5/2
  let z := 1+25/(12*m^2)
  have ha : 0 < a := by unfold a; positivity
  have hB : 0 < B := by unfold B; positivity
  have hm : 0 < m := by unfold m; positivity
  have hz : 0 < z := by unfold z; positivity
  have hl := log_pos (by norm_num : (1:ℝ)<2)
  have ht : 5/m*z ≤ θ := by
    refine le_trans ?_ (log_lower_cubic (5/(n:ℝ)) (by positivity))
    apply le_of_eq
    unfold z m
    field_simp
    ring
  have hy : y = (1+5/(n:ℝ))/4 := by unfold y θ; rw [exp_log (by positivity)]
  have hmain : (1+y)^n ≤ B * exp 1 * (1/a) := by
    rw [hy, show 1+(1+5/(n:ℝ))/4 = 5/4*(1+1/(n:ℝ)) by ring, mul_pow, mul_assoc]
    apply mul_le_mul_of_nonneg_left _ hB.le
    rw [← mul_div_assoc, mul_one, le_div_iff₀ ha]
    exact LocalFlow.power_saving n np
  have hsmall : (1+y^3)^n ≤ B * (409/500:ℝ)^n := by
    unfold B
    rw [← mul_pow]
    have yb : y ≤ 11/39 := by rw [hy]; field_simp; linarith
    have yp : 0 ≤ y := by unfold y; positivity
    apply pow_le_pow_left₀ (by positivity)
    linarith only [pow_le_pow_left₀ yp yb 3]
  have he : 1/6*(exp 1)^3 ≤ (exp 1)^2*(11/24) := by
    have e : exp 1 ≤ 11/4 := by linarith only [exp_one_lt_d9]
    nlinarith only [mul_le_mul_of_nonneg_left e (sq_nonneg (exp 1))]
  let r := 721/100/((n:ℝ)+1)
  have hr : 0 ≤ r := by unfold r; positivity
  have hr' : r ≤ 2/5 := by
    unfold r
    rw [div_le_iff₀ (by positivity)]
    linarith only [h54]
  have hlr := admissible r hr'
  have hpos : 0 < slope r := by linarith only [hlr]
  obtain ⟨hu,hp₁,hp₂⟩ := high n hn
  rw [← hy] at hu hp₁ hp₂
  have h := reduced O v hd θ r hr hr' hlr y rfl hu hp₁ hp₂
  have right : budgetAt n y ≤ exp 1*(1+y)^n + 1/6*(exp 1)^3*(1+y^3)^n := by
    unfold budgetAt
    linarith only [exp_one_gt_d9,pow_nonneg (exp_pos 1).le 3]
  have e := (mul_le_mul_of_nonneg_left right hpos.le).trans
    (mul_le_mul_of_nonneg_left
      (add_le_add (mul_le_mul_of_nonneg_left hmain (exp_pos 1).le)
        (mul_le_mul he hsmall (by positivity) (by positivity))) hpos.le)
  have hg : 11/24*(409/500:ℝ)^n ≤ 1/32/m^2 := by
    rw [le_div_iff₀ (by positivity)]
    refine le_trans (le_of_eq ?_) (EarlierCutoff.geom n hn)
    unfold m
    ring
  have hb : (1-193147/693148*r) * (1/a+1/32/m^2) ≤
      (5/m*z-loss r)*(((n:ℝ)+199/200)/5) := TiltNumbers.budget n h54
  have hf : 0 < 1-193147/693148*r := by linarith only [hr']
  have hp : 0 < 5/m*z-loss r := pos_of_mul_pos_left
    (lt_of_lt_of_le (by positivity) hb) (by positivity)
  have hs : 5/m*z-loss r ≤ θ-loss r := by linarith only [ht]
  apply le_of_mul_le_mul_left _ (hp.trans_le hs)
  rw [mul_left_comm]
  refine h.trans (mul_le_mul_of_nonneg_left (e.trans ?_) (remaining_nonneg _))
  rw [show exp 2 = exp 1 ^ 2 by rw [sq, ← exp_add]; norm_num]
  calc
    _ = slope r * (exp 1 ^ 2 * B * (1/a + 11/24*(409/500:ℝ)^n)) := by ring
    _ ≤ (log 2 * (1-193147/693148*r)) * (exp 1 ^ 2 * B * (1/a + 1/32/m^2)) :=
        mul_le_mul (factor r hr) (mul_le_mul_of_nonneg_left (add_le_add le_rfl hg)
          (by positivity)) (by positivity) (by positivity)
    _ = (log 2 * exp 1 ^ 2 * B) * ((1-193147/693148*r)*(1/a+1/32/m^2)) := by ring
    _ ≤ (log 2 * exp 1 ^ 2 * B) * ((θ-loss r)*(((n:ℝ)+199/200)/5)) :=
        mul_le_mul_of_nonneg_left (hb.trans (mul_le_mul_of_nonneg_right hs
          (by positivity))) (by positivity)
    _ = _ := by unfold B; ring

theorem dmiddle {n : ℕ} (O : AUSO n) (v : Cube n) (hn : 7 ≤ n) (hu : n ≤ 53) (hd : 1 ≤ (outIdx O v).card) :
    expSteps O v ≤ (1-portion (outIdx O v).card) *
      (log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n) := by
  let x := 5/((n:ℝ)+3/2)
  let r := min (2/5:ℝ) (721/100/((n:ℝ)+1))
  let y := (1+x)/4
  let low := 2*x/(2+x) + 2/3*(x/(2+x))^3 - loss r
  let θ := log (1+x)
  have hx : 0 ≤ x := by unfold x; positivity
  have hy : 0 ≤ y := by unfold y; positivity
  have hr : 0 ≤ r := by unfold r; positivity
  have hr' : r ≤ 2/5 := min_le_left _ _
  have hf : 0 < 1-193147/693148*r := by linarith only [hr']
  have hl := log_pos (by norm_num : (1:ℝ) < 2)
  have ht : low ≤ θ - loss r := by
    unfold low θ
    linarith only [EarlierCutoff.log_lower_cubic x hx]
  have eq : exp θ/4 = y := by unfold θ y; rw [exp_log (by positivity)]
  obtain ⟨hp,hm⟩ := middle_numbers n (by omega) hu
  change 0 < low at hp
  have e1 : exp 1 ≤ 2.7183 := by linarith only [exp_one_lt_d9]
  have e2 : 7.389 ≤ exp 2 := by
    rw [show (2:ℝ) = 1+1 by norm_num, exp_add]
    nlinarith only [exp_one_gt_d9]
  have e3 : 1/6*(exp 1)^3 ≤ 3.348 := by
    linarith only [pow_le_pow_left₀ (exp_pos _).le e1 3]
  have a : 0 ≤ (1+y)^n-1 := sub_nonneg.mpr (one_le_pow₀ (le_add_of_nonneg_right hy))
  have b : 0 ≤ (1+y^3)^n-1 := sub_nonneg.mpr (one_le_pow₀ (le_add_of_nonneg_right
      (pow_nonneg hy 3)))
  obtain ⟨hyu,hy1,hy2⟩ := medium n hn hu
  have h := reduced O v hd θ r hr hr' (admissible r hr') y eq hyu hy1 hy2
  apply le_of_mul_le_mul_left _ (hp.trans_le ht)
  rw [mul_left_comm]
  refine h.trans (mul_le_mul_of_nonneg_left ?_ (remaining_nonneg _))
  unfold budgetAt
  refine le_trans (mul_le_mul (factor r hr) (add_le_add (add_le_add
    (mul_le_mul_of_nonneg_right e1 a) (le_refl (1/20:ℝ))) (mul_le_mul_of_nonneg_right e3 b))
    (by positivity) (by positivity)) ?_
  rw [mul_assoc]
  refine le_trans (mul_le_mul_of_nonneg_left hm hl.le) ?_
  refine le_trans (mul_le_mul_of_nonneg_left (mul_le_mul ht
    (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (div_le_div_of_nonneg_right e2 (by norm_num)) (by positivity)) (by positivity))
    (by positivity) (hp.trans_le ht).le) hl.le) ?_
  apply le_of_eq
  ring

theorem dsmall (n : ℕ) (hl : 1 ≤ n) (hu : n ≤ 6) (s : ℕ) (hs : 1 ≤ s) :
    (16449/10000:ℝ)^n ≤ (1-portion s) * (log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n) := by
  have e2 : 7.389 ≤ exp 2 := by
    rw [show (2:ℝ) = 1+1 by norm_num, exp_add]
    nlinarith only [exp_one_gt_d9]
  have h2 : 0.693 ≤ log 2 := by linarith only [log_two_gt_d9]
  have hp : (4/5:ℝ) ≤ 1-portion s := by
    unfold portion
    have h := pow_le_pow_of_le_one (by norm_num : (0:ℝ) ≤ 1/5) (by norm_num) hs
    linarith only [h]
  refine le_trans ?_ (mul_le_mul hp (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
    (div_le_div_of_nonneg_right (mul_le_mul h2 e2 (by norm_num) (by positivity)) (by norm_num))
    (by positivity)) (by positivity)) (by positivity) (remaining_nonneg _))
  interval_cases n <;> norm_num

theorem degree_bound {n : ℕ} (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ (1-portion (outIdx O v).card) *
      (log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n) := by
  by_cases hd : (outIdx O v).card = 0
  · rw [expSteps_eq_zero_of_card_zero O hd,hd]
    simp [portion]
  have hd' : 1 ≤ (outIdx O v).card := Nat.pos_of_ne_zero hd
  by_cases h : 54 ≤ n
  · exact dlarge O v h hd'
  by_cases h' : 7 ≤ n
  · exact dmiddle O v h' (by omega) hd'
  have hl := (Finset.card_le_univ (outIdx O v)).trans_eq (Fintype.card_fin n)
  exact (FamilyWalk.smallR O (by omega) v).trans (dsmall n (hd'.trans hl) (by omega) _ hd')

theorem all_dimensions {n : ℕ} (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n := by
  have hl := log_pos (by norm_num : (1:ℝ) < 2)
  have h : 1 - portion (outIdx O v).card ≤ 1 := sub_le_self _ (by unfold portion; positivity)
  exact (degree_bound O v).trans (mul_le_of_le_one_left (by positivity) h)

end TiltNumbers

namespace TiltNumbers
open Real TiltEdge Bio.RandomEdgeAUSO

open Finset SuffixAUSO TiltFlow
noncomputable section

def saved (k : ℕ) : ℝ := 2.718 * ((1+13/25)/4)^k

theorem charge_saved (k : ℕ) :
    (if k=1 then (64:ℝ)/1000 else 0) + saved k ≤
      exp 1*(exp (log (1+13/25))/4)^k + 1/6*(exp 1)^3*((exp (log (1+13/25))/4)^3)^k := by
  rw [exp_log (by norm_num),add_comm]
  have h : (2.718:ℝ) ≤ exp 1 := by linarith only [exp_one_gt_d9]
  refine add_le_add (mul_le_mul_of_nonneg_right h (by positivity)) ?_
  split
  next e =>
    subst k
    refine le_trans ?_ (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left
      (pow_le_pow_left₀ (by norm_num) h 3) (by norm_num)) (by positivity))
    norm_num
  positivity

open FamilyWalk

def cut (d : ℕ) : ℝ :=
  if d ≤ 1 then 881/100 else if d = 2 then 264/100 else 908/1000

theorem get_earlier (O : AUSO 8) (v : Bio.RandomEdgeAUSO.Cube 8) :
    cut (outIdx O v).card ≤ (∑ i ∈ range (2^8), if i+1 < idx O v then saved (degrees O (i+1)) else 0)
      + opening (degrees O (idx O v)) := by
  rw [sum_idx O (fun i => if i < idx O v then saved (degrees O i) else 0)]
  simp only [degrees,read_idx,saved]
  let y : ℝ := (1+13/25)/4
  have b : cut (outIdx O v).card ≤
      2.718 * OrderFilter.missed 8 (outIdx O v).card y + opening (outIdx O v).card := by
    have hu : (outIdx O v).card ≤ 8 := (card_le_univ _).trans_eq (Fintype.card_fin 8)
    interval_cases (outIdx O v).card <;> norm_num [cut,OrderFilter.missed,opening,y]
  refine b.trans (add_le_add ?_ le_rfl)
  have a := mul_le_mul_of_nonneg_left (OrderFilter.earlier O v y (by unfold y; norm_num))
    (show (0:ℝ) ≤ 2.718 by norm_num)
  simpa only [mul_sum,mul_ite,mul_zero] using a

def price8 (d : ℕ) : ℝ :=
  if d ≤ 1 then 391/10 else if d = 2 then 49 else 511/10

theorem eight_price (O : AUSO 8) (v : Cube 8) : expSteps O v ≤ price8 (outIdx O v).card := by
  let θ := log (1+13/25)
  let r : ℝ := 2/5
  have sl := TiltNumbers.admissible r le_rfl
  have hp : 0 < slope r := by linarith only [sl]
  have hu : slope r ≤ 0.61589 := by
    unfold TiltEdge.slope r gain
    linarith only [log_two_lt_d9]
  have ht : 40323/100000 ≤ θ-loss r := by
    have a := EarlierCutoff.log_lower_cubic (1/4) (by norm_num)
    have b := EarlierCutoff.log_lower_cubic (27/125) (by norm_num)
    unfold θ loss gain r
    rw [show (1:ℝ)+13/25=(1+1/4)*(1+27/125) by norm_num,log_mul (by norm_num) (by norm_num)]
    linarith only [a,b]
  have h := estimate_more O v θ r (by unfold r; norm_num) le_rfl sl (64/1000) TiltFlow.single
    saved charge_saved (cut (outIdx O v).card) (get_earlier O v)
  rw [show exp θ = (1:ℝ)+13/25 by unfold θ; rw [exp_log (by norm_num)]] at h
  have e1 : exp 1 ≤ 2.7183 := by linarith only [exp_one_lt_d9]
  have e3 : 1/6*(exp 1)^3 ≤ 3.348 := by
    linarith only [pow_le_pow_left₀ (exp_pos _).le e1 3]
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < 40323/100000 by norm_num)
  refine le_trans (mul_le_mul_of_nonneg_right ht (SuffixAUSO.expSteps_nonneg O v)) (h.trans ?_)
  refine le_trans (mul_le_mul_of_nonneg_left (sub_le_sub (sub_le_sub (add_le_add (add_le_add
    (mul_le_mul_of_nonneg_right e1 (by norm_num)) (le_refl _))
    (mul_le_mul_of_nonneg_right e3 (by norm_num))) (le_refl _)) (le_refl _)) hp.le) ?_
  refine le_trans (mul_le_mul_of_nonneg_right hu (by unfold cut; split_ifs <;> norm_num)) ?_
  unfold cut price8
  split_ifs <;> norm_num

theorem eight (O : AUSO 8) (v : Cube 8) : expSteps O v ≤ startBase (outIdx O v).card ^ 8 := by
  refine (eight_price O v).trans ?_
  unfold price8 startBase
  split_ifs <;> norm_num

end

open FamilyWalk

theorem growth (n : ℕ) (hn : 9 ≤ n) (d : ℕ) :
    (1 - (1/5:ℝ)^d) * (log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n) ≤ startBase d ^ n := by
  have hd : 0 ≤ 1 - (1/5:ℝ)^d := OrderFilter.remaining_nonneg _
  have hr : (79:ℝ)/50 ≤ startBase d := by unfold startBase; split_ifs <;> norm_num
  induction n,hn using Nat.le_induction with
  | base =>
    have h2 : log 2 ≤ 694/1000 := by linarith only [log_two_lt_d9]
    have he : exp 2 ≤ 37/5 := by
      rw [show (2:ℝ)=1+1 by norm_num,exp_add]
      linarith only [pow_le_pow_left₀ (exp_pos _).le exp_one_lt_d9.le 2,
        show exp 1 * exp 1 = exp 1 ^ 2 from (sq _).symm]
    refine le_trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (div_le_div_of_nonneg_right (mul_le_mul h2 he (exp_pos _).le (by norm_num)) (by norm_num))
      (by positivity)) (by positivity)) hd) ?_
    unfold startBase
    split
    next h => interval_cases d <;> norm_num
    have e : 1 - (1/5:ℝ)^d ≤ 1 := sub_le_self _ (by positivity)
    refine le_trans (mul_le_mul_of_nonneg_right e (by positivity)) ?_
    split_ifs <;> norm_num
  | succ n hn ih =>
    have nh : (9:ℝ) ≤ n := by exact_mod_cast hn
    have hl : 0 < log 2 := log_pos (by norm_num)
    rw [pow_succ,pow_succ]
    refine le_trans ?_ (mul_le_mul_of_nonneg_right ih (cap_base d).1)
    push_cast
    have z : 0 ≤ (n:ℝ)+199/200 := by positivity
    have a : ((n:ℝ)+1+199/200)*(5/4) ≤ ((n:ℝ)+199/200)*startBase d := by
      linarith only [nh,mul_le_mul_of_nonneg_left hr z]
    linarith only [mul_le_mul_of_nonneg_left a
      (show (0:ℝ) ≤ (1-(1/5:ℝ)^d) * (log 2 * exp 2 / 5 * (5/4:ℝ)^n) by positivity)]

end TiltNumbers

/- Restricting Random-Edge to a facet. A degree-one vertex is the sink
of its own facet. The walk after its one obligatory move is exactly
the walk in the opposite facet. -/
namespace FacetWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO OrderFilter
noncomputable section

def ins {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) : Cube (n+1) :=
  Fin.insertNth i b x

@[simp] theorem same {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) : ins i b x i = b :=
  by simp [ins]

@[simp] theorem other {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) (j : Fin n) :
    ins i b x (i.succAbove j) = x j := by simp [ins]

theorem write {n : ℕ} (i : Fin (n+1)) (v : Cube (n+1)) : ins i (v i) (v ∘ i.succAbove) = v := by
  funext j
  rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩ <;> simp

theorem move {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) (j : Fin n) :
    ins i b (flipAt x j) = flipAt (ins i b x) (i.succAbove j) := by
  funext k
  rcases i.eq_self_or_eq_succAbove k with rfl|⟨l,rfl⟩
  · rw [flipAt_ne_coord _ (Fin.succAbove_ne _ _).symm,same,same]
  by_cases e : l = j
  · subst l
    rw [other,flipAt_self,flipAt_self,other]
  rw [other,flipAt_ne_coord _ e,flipAt_ne_coord _ (show i.succAbove l ≠ i.succAbove j from fun h => e (Fin.succAbove_right_injective h)),other]

theorem cross {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) :
    flipAt (ins i b x) i = ins i (!b) x := by
  funext j
  rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
  · rw [flipAt_self,same,same]
  rw [flipAt_ne_coord _ (Fin.succAbove_ne _ _),other,other]


def faceDir {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (x : Cube n) (j : Fin n) := O.orient (ins i b x) (i.succAbove j)

theorem lift_sink {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (p : Fin n → Option Bool) (x : Cube n) :
    IsSinkIn (faceDir O i b) p x ↔
    IsSinkIn O.orient (Fin.insertNth i (some b) p) (ins i b x) := by
  constructor
  · rintro ⟨f,g⟩
    constructor
    · intro j t h
      rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
      · rw [Fin.insertNth_apply_same,Option.some.injEq] at h
        exact (same _ _ _).trans h
      rw [Fin.insertNth_apply_succAbove] at h
      exact (other _ _ _ _).trans (f _ _ h)
    intro j h
    rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
    · simp at h
    rw [Fin.insertNth_apply_succAbove] at h
    exact g _ h
  rintro ⟨f,g⟩
  constructor
  · intro j t h
    rw [← other i b x j]
    exact f _ t (by rw [Fin.insertNth_apply_succAbove,h])
  intro j h
  exact g (i.succAbove j) (by rw [Fin.insertNth_apply_succAbove,h])

def past {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (x : Cube n) :=
  univ.filter fun y : Cube n => O.rank (ins i b y) < O.rank (ins i b x)

def facet {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) : AUSO n where
  orient := faceDir O i b
  consistent x j := by unfold faceDir; rw [move,O.consistent]
  rank x := (past O i b x).card
  rank_lt x := by
    rw [← card_cube,← Finset.card_univ]
    apply Finset.card_lt_card
    refine ⟨Finset.subset_univ _,fun e => ?_⟩
    exact (lt_irrefl _) (Finset.mem_filter.mp (e (Finset.mem_univ x))).2
  rank_mono x j hj := by
    have a := O.rank_mono (ins i b x) (i.succAbove j) hj
    rw [← move] at a
    apply Finset.card_lt_card
    refine ⟨fun y hy => Finset.mem_filter.mpr ⟨Finset.mem_univ _,((Finset.mem_filter.mp hy).2).trans a⟩,?_⟩
    intro e
    have t := e (Finset.mem_filter.mpr ⟨Finset.mem_univ x,a⟩)
    exact (lt_irrefl _) (Finset.mem_filter.mp t).2
  face_unique_sink p := by
    obtain ⟨v,h,unique⟩ := O.face_unique_sink (Fin.insertNth i (some b) p)
    have ve : ins i b (v ∘ i.succAbove) = v := by
      have g := h.1 i b (Fin.insertNth_apply_same _ _ _)
      rw [← g,write]
    refine ⟨v ∘ i.succAbove,(lift_sink O i b p _).mpr (by rw [ve]; exact h),?_⟩
    intro x hx
    have e := unique _ ((lift_sink O i b p _).mp hx)
    funext j
    rw [Function.comp_apply,← e,other]

theorem mask {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (x : Cube n) (h : i ∉ outIdx O (ins i b x)) :
    outIdx O (ins i b x) = (outIdx (facet O i b) x).image i.succAbove := by
  ext j
  rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
  · exact iff_of_false h (by rintro g; obtain ⟨l,_,he⟩ := Finset.mem_image.mp g; exact Fin.succAbove_ne _ _ he)
  have e : i.succAbove k ∈ Finset.image i.succAbove (outIdx (facet O i b) x) ↔ k ∈ outIdx (facet O i b) x := by
    constructor
    · intro he
      obtain ⟨l,hl,eh⟩ := Finset.mem_image.mp he
      rwa [← Fin.succAbove_right_injective eh]
    exact fun h => Finset.mem_image_of_mem _ h
  rw [e,mem_outIdx_iff,mem_outIdx_iff]
  rfl

/- A suffix lying in the displayed facet has the same Bellman solution there. -/
theorem tail {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (r : ℕ) (hr : ∀ y, r ≤ idx O y → y i = b) (x : Cube n)
    (h : r ≤ idx O (ins i b x)) :
    expSteps O (ins i b x) = expSteps (facet O i b) x := by
  suffices ∀ m : ℕ, ∀ z : Cube n, r ≤ idx O (ins i b z) →
      O.rank (ins i b z) + m ≥ 2^(n+1) →
      expSteps O (ins i b z) = expSteps (facet O i b) z from
    this (2^(n+1)) x h (by omega)
  intro m
  induction m with
  | zero =>
    intro z _ e
    have := O.rank_lt (ins i b z)
    omega
  | succ m ih =>
    intro z hz he
    have inside : i ∉ outIdx O (ins i b z) := by
      intro e
      have step := Nat.succ_lt_succ (topoRank_lt_of_orient O ((mem_outIdx_iff _ _ _).mp e))
      have bad := hr _ (le_trans hz step.le)
      rw [cross,same] at bad
      cases b <;> contradiction
    have ho := mask O i b z inside
    have hc := congrArg Finset.card ho
    rw [Finset.card_image_of_injective _ (show Function.Injective i.succAbove from Fin.succAbove_right_injective)] at hc
    by_cases hzero : (outIdx (facet O i b) z).card = 0
    · rw [expSteps_eq_zero_of_card_zero O (hc.trans hzero),
        expSteps_eq_zero_of_card_zero _ hzero]
    rw [expSteps_bellman O (hc.trans_ne hzero), expSteps_bellman _ hzero, hc, ho,
      Finset.sum_image (show Function.Injective i.succAbove from Fin.succAbove_right_injective).injOn]
    congr 2
    apply Finset.sum_congr rfl
    intro j hj
    have hj' : O.orient (ins i b z) (i.succAbove j) = true :=
      (mem_outIdx_iff (facet O i b) z j).mp hj
    have a := O.rank_mono _ _ hj'
    have c := Nat.succ_lt_succ (topoRank_lt_of_orient O hj')
    rw [← move] at a c ⊢
    exact ih _ (le_trans hz c.le) (by omega)

theorem reduce {n : ℕ} (O : AUSO (n+1)) (v : Cube (n+1)) (hv : (outIdx O v).card = 1) :
    ∃ (P : AUSO n) (x : Cube n), expSteps O v = 1 + expSteps P x := by
  obtain ⟨j,hj⟩ := Finset.card_eq_one.mp hv
  have step := Nat.succ_lt_succ (topoRank_lt_of_orient O
    ((mem_outIdx_iff O v j).mp (by simp [hj])))
  have cut (y : Cube (n+1)) (hy : idx O (flipAt v j) ≤ idx O y) : y j = !(v j) := by
    by_contra hn
    have he : y j = v j := by
      cases h : y j <;> cases g : v j <;> simp [h,g] at hn ⊢
    have e : idx O y ≤ idx O v := by
      refine extreme O v y (univ.erase j) ?_ false ?_
      · intro a ha
        have : a = j := by simpa using ha
        rwa [this]
      intro a ha
      apply Bool.eq_false_iff.mpr
      intro ht
      have e := (mem_outIdx_iff O v a).mpr ht
      rw [hj,Finset.mem_singleton] at e
      exact (Finset.mem_erase.mp ha).1 e
    exact (not_lt_of_ge (hy.trans e)) step
  let x := v ∘ j.succAbove
  have hflip : ins j (!(v j)) x = flipAt v j := by
    rw [← cross]
    unfold x
    rw [write]
  refine ⟨facet O j (!(v j)), x, ?_⟩
  rw [expSteps_bellman _ (by omega : (outIdx O v).card ≠ 0), hj,
    Finset.sum_singleton, Finset.card_singleton, Nat.cast_one, div_one]
  rw [← tail O j (!(v j)) _ cut x (by rw [hflip]),hflip]

end
end FacetWalk


namespace TiltNumbers
open Real Bio.RandomEdgeAUSO FamilyWalk

theorem by_start {n : ℕ} (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ startBase (outIdx O v).card ^ n := by
  by_cases h : n ≤ 7
  · exact small_by_start O h v
  by_cases h8 : n = 8
  · subst n
    exact eight O v
  exact (degree_bound O v).trans (growth n (by omega) _)

theorem uniform {n : ℕ} (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ (16449/10000:ℝ)^n :=
  (by_start O v).trans (pow_le_pow_left₀ (cap_base _).1 (cap_base _).2 _)


/-- One mandatory step followed by the general entropy estimate. -/
theorem tail_price (n : ℕ) (hn : 9 ≤ n) :
    1 + log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n ≤ (15516/10000:ℝ)^(n+1) := by
  have hl : 0 < log 2 := log_pos (by norm_num)
  induction n,hn using Nat.le_induction with
  | base =>
    have h2 : log 2 ≤ 694/1000 := by linarith only [log_two_lt_d9]
    have he : exp 2 ≤ 37/5 := by
      rw [show (2:ℝ)=1+1 by norm_num,exp_add]
      linarith only [pow_le_pow_left₀ (exp_pos _).le exp_one_lt_d9.le 2,
        show exp 1 * exp 1 = exp 1 ^ 2 from (sq _).symm]
    refine le_trans (add_le_add (le_refl (1:ℝ)) (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (div_le_div_of_nonneg_right (mul_le_mul h2 he (exp_pos _).le (by norm_num)) (by norm_num))
      (by positivity)) (by positivity))) ?_
    norm_num
  | succ n hn ih =>
    have en : (9:ℝ) ≤ n := by exact_mod_cast hn
    rw [pow_succ (5/4:ℝ),pow_succ (15516/10000:ℝ) (n+1)]
    refine le_trans ?_ (mul_le_mul_of_nonneg_right ih (by norm_num))
    push_cast
    have a : ((n:ℝ)+1+199/200)*(5/4) ≤ ((n:ℝ)+199/200)*(15516/10000) := by
      linarith only [en]
    linarith only [mul_le_mul_of_nonneg_left a
      (show (0:ℝ) ≤ log 2 * exp 2 / 5 * (5/4:ℝ)^n by positivity)]

theorem degree_one {n : ℕ} (O : AUSO n) (v : Cube n) (hv : (outIdx O v).card = 1) :
    expSteps O v ≤ (15516/10000:ℝ)^n := by
  cases n with
  | zero =>
    have h := (Finset.card_le_univ (outIdx O v)).trans_eq (Fintype.card_fin 0)
    omega
  | succ n =>
    obtain ⟨P,x,e⟩ := FacetWalk.reduce O v hv
    rw [e]
    by_cases h : n ≤ 1
    · refine (add_le_add (le_refl (1:ℝ)) (SuffixAUSO.expSteps_le_pow_sub_one P x)).trans ?_
      interval_cases n <;> norm_num
    by_cases h' : n ≤ 7
    · have hl : 2 ≤ n := by omega
      refine (add_le_add (le_refl (1:ℝ)) (uniform P x)).trans ?_
      interval_cases n <;> norm_num
    by_cases h8 : n = 8
    · subst n
      refine (add_le_add (le_refl (1:ℝ)) (eight_price P x)).trans ?_
      unfold price8
      split_ifs <;> norm_num
    exact (add_le_add (le_refl (1:ℝ)) (all_dimensions P x)).trans (tail_price n (by omega))

theorem both {n : ℕ} (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ min ((16449/10000:ℝ)^n)
      ((1 - (1/5:ℝ)^(outIdx O v).card) *
       (log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n)) :=
  le_min (uniform O v) (degree_bound O v)

end TiltNumbers

theorem Bio.random_edge_auso_semismooth_fitness_landscape.proof :
    type_of% @Bio.random_edge_auso_semismooth_fitness_landscape.statement :=
  Or.inr ⟨(16449:ℝ)/10000, by norm_num, by norm_num,
    fun _ O v => (TiltNumbers.both O v).trans (min_le_left _ _)⟩

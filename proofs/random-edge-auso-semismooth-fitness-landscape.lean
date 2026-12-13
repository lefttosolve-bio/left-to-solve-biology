import Mathlib
import Statements.«random-edge-auso-semismooth-fitness-landscape»

/-!
# Proof of an improved upper bound for Random-Edge on AUSOs of the `n`-cube

We prove the upper branch of
`Bio.random_edge_auso_semismooth_fitness_landscape.statement`:
with `c = 1799 / 1000` (strictly less than `9 / 5`), for every `n : ℕ`,
every AUSO `O` of the `n`-cube, and every starting vertex `v`,
`expSteps O v ≤ (1799 / 1000 : ℝ) ^ n`.

Sections:
1. AUSO core: `flipAt` algebra, `expAux` stabilization, Bellman recursion,
   global sink, Szabó–Welzl partial reversal and outmap bijection
   (`|{v | deg(v) = d}| = n.choose d`), hypercube parity, and bijective
   topological rank.
2. Regime 1 (`n ≤ 15`): Bipartite 2-norm exponential potential bound.
3. Visit probabilities and the 6-line Halved-Budget Parity Telescoping Theorem.
4. Regimes 2 & 3 (`16 ≤ n ≤ 55`): Degree-weighted Cauchy–Schwarz `L²` bound
   at horizons `t = 2` and `t = 4`.
5. Regimes 4 & 5 (`56 ≤ n ≤ 249`): Halved-budget zero-waste `L∞` bound
   via sorting-free Legendre duality and 1-line closed-form bound.
6. Regime 6 (`n ≥ 250`): Uniform elementary analytic tail bound and assembly.
-/

namespace RandomEdgeAUSOProof

open Bio.RandomEdgeAUSO

/-! ## Section 1: AUSO Core, Bellman Recursion, Outmap Bijection, Rank, Parity -/

private lemma flipAt_self {n : ℕ} (v : Cube n) (i : Fin n) :
    flipAt v i i = !(v i) := by
  simp [flipAt]

private lemma flipAt_ne_coord {n : ℕ} (v : Cube n) {i j : Fin n} (h : j ≠ i) :
    flipAt v i j = v j := by
  simp [flipAt, h]

private lemma flipAt_involutive {n : ℕ} (v : Cube n) (i : Fin n) :
    flipAt (flipAt v i) i = v := by
  funext j
  by_cases h : j = i
  · subst h; simp [flipAt]
  · simp [flipAt, h]

private lemma flipAt_ne {n : ℕ} (v : Cube n) (i : Fin n) :
    flipAt v i ≠ v := by
  intro h
  have := congrFun h i
  simp [flipAt] at this

private lemma flipAt_inj {n : ℕ} (v : Cube n) {i j : Fin n}
    (h : flipAt v i = flipAt v j) : i = j := by
  by_contra hne
  have hi := congrFun h i
  simp [flipAt, hne] at hi

private lemma flipAt_comm {n : ℕ} (v : Cube n) (i j : Fin n) :
    flipAt (flipAt v i) j = flipAt (flipAt v j) i := by
  funext k
  by_cases h1 : k = i <;> by_cases h2 : k = j
  · subst h1; subst h2; simp [flipAt]
  · subst h1; simp [flipAt, h2]
  · subst h2; simp [flipAt, h1]
  · simp [flipAt, h1, h2]

private lemma mem_outIdx_iff {n : ℕ} (O : AUSO n) (v : Cube n) (i : Fin n) :
    i ∈ outIdx O v ↔ O.orient v i = true := by
  simp [outIdx]

private lemma expAux_nonneg {n : ℕ} (O : AUSO n) :
    ∀ k v, (0 : ℝ) ≤ expAux O k v
  | 0, _ => le_rfl
  | k + 1, v => by
      simp only [expAux]
      split_ifs
      · exact le_rfl
      · have hsum : (0 : ℝ) ≤ ∑ i ∈ outIdx O v, expAux O k (flipAt v i) :=
          Finset.sum_nonneg (fun i _ => expAux_nonneg O k (flipAt v i))
        positivity

private lemma expAux_stable_aux {n : ℕ} (O : AUSO n) :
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

private lemma expAux_eq_expSteps {n : ℕ} (O : AUSO n) {k : ℕ} {v : Cube n}
    (hk : 2 ^ n - 1 - O.rank v ≤ k) :
    expAux O k v = expSteps O v := by
  unfold expSteps
  have h1 : 2 ^ n - 1 - O.rank v ≤ 2 ^ n := (Nat.sub_le _ _).trans (Nat.sub_le _ _)
  have hle : k ≤ 2 ^ n ∨ 2 ^ n ≤ k := le_total k (2 ^ n)
  rcases hle with h | h
  · exact (expAux_stable_aux O k (2 ^ n) v hk h).symm
  · exact expAux_stable_aux O (2 ^ n) k v h1 h

private lemma expSteps_nonneg {n : ℕ} (O : AUSO n) (v : Cube n) :
    (0 : ℝ) ≤ expSteps O v :=
  expAux_nonneg O (2 ^ n) v

private lemma expSteps_eq_zero_of_card_zero {n : ℕ} (O : AUSO n) {v : Cube n}
    (h0 : (outIdx O v).card = 0) :
    expSteps O v = 0 := by
  unfold expSteps
  have hpos : 0 < 2 ^ n := by positivity
  obtain ⟨m, hm⟩ : ∃ m, 2 ^ n = m + 1 := ⟨2 ^ n - 1, by omega⟩
  rw [hm, expAux, if_pos h0]

private lemma expSteps_bellman {n : ℕ} (O : AUSO n) {v : Cube n}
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

private lemma expSteps_le_rank_gap {n : ℕ} (O : AUSO n) :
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

private lemma expSteps_le_pow_sub_one {n : ℕ} (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ (2 ^ n - 1 : ℕ) :=
  expSteps_le_rank_gap O (2 ^ n - 1) v (by omega)

/-! ### Global sink and Szabó–Welzl partial reversal / outmap bijection -/

private def IsUSO {n : ℕ} (orient : Cube n → Fin n → Bool) : Prop :=
  (∀ v i, orient (flipAt v i) i = !(orient v i)) ∧
  (∀ p : Fin n → Option Bool, ∃! v, IsSinkIn orient p v)

private lemma uso_of_auso {n : ℕ} (O : AUSO n) : IsUSO O.orient :=
  ⟨O.consistent, O.face_unique_sink⟩

private def reverseCoord {n : ℕ} (orient : Cube n → Fin n → Bool) (j : Fin n) :
    Cube n → Fin n → Bool :=
  fun v i => if i = j then !(orient v i) else orient v i

private lemma isUSO_reverseCoord {n : ℕ} {orient : Cube n → Fin n → Bool}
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

private def reverseSet {n : ℕ} (orient : Cube n → Fin n → Bool) (S : Finset (Fin n)) :
    Cube n → Fin n → Bool :=
  fun v i => if i ∈ S then !(orient v i) else orient v i

private lemma isUSO_reverseSet {n : ℕ} {orient : Cube n → Fin n → Bool}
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

private lemma outIdx_bijective {n : ℕ} (O : AUSO n) :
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

private lemma card_deg_eq_choose {n : ℕ} (O : AUSO n) (d : ℕ) :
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

private noncomputable def globalSink {n : ℕ} (O : AUSO n) : Cube n :=
  Classical.choose ((outIdx_bijective O).2 ∅)

private lemma outIdx_globalSink {n : ℕ} (O : AUSO n) :
    outIdx O (globalSink O) = ∅ :=
  Classical.choose_spec ((outIdx_bijective O).2 ∅)

private lemma outIdx_eq_empty_iff {n : ℕ} (O : AUSO n) (v : Cube n) :
    outIdx O v = ∅ ↔ v = globalSink O := by
  constructor
  · intro h
    exact (outIdx_bijective O).1 (h.trans (outIdx_globalSink O).symm)
  · rintro rfl; exact outIdx_globalSink O

private lemma card_outIdx_eq_zero_iff {n : ℕ} (O : AUSO n) (v : Cube n) :
    (outIdx O v).card = 0 ↔ v = globalSink O := by
  rw [Finset.card_eq_zero, outIdx_eq_empty_iff]

/-! ### Hypercube parity and bijective topological rank -/

private def parity {n : ℕ} (v : Cube n) : Bool :=
  (Finset.univ.filter (fun i : Fin n => v i = true)).card % 2 == 1

private lemma parity_flipAt {n : ℕ} (v : Cube n) (i : Fin n) :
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

private lemma card_cube (n : ℕ) : Fintype.card (Cube n) = 2 ^ n := by
  simp [Cube]

/-- A bijective topological ordering `topoEquiv O : Fin (2 ^ n) ≃ Cube n`
sorted by increasing `O.rank`. -/
private noncomputable def topoEquiv {n : ℕ} (O : AUSO n) : Fin (2 ^ n) ≃ Cube n := by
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

private noncomputable def topoRank {n : ℕ} (O : AUSO n) (v : Cube n) : Fin (2 ^ n) :=
  (topoEquiv O).symm v

private lemma topoRank_lt_of_orient {n : ℕ} (O : AUSO n) {v : Cube n} {i : Fin n}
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

private lemma topoRank_globalSink {n : ℕ} (O : AUSO n) :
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

/-! ## Section 2: Regime 1 (`n ≤ 15`) — Bipartite 2-Norm Exponential Potential -/

private lemma bipartite_step_sq {A B a : ℝ} (_hA : 0 ≤ A) (_hB : 0 ≤ B) (ha : 0 ≤ a) :
    (A + a * B) ^ 2 + B ^ 2 ≤
      (a / 2 + Real.sqrt (1 + a ^ 2 / 4)) ^ 2 * (A ^ 2 + B ^ 2) := by
  set s := Real.sqrt (1 + a ^ 2 / 4)
  have hs_nn : 0 ≤ s := Real.sqrt_nonneg _
  have hs_sq : s ^ 2 = 1 + a ^ 2 / 4 := Real.sq_sqrt (by positivity)
  have hsp : 0 < s + a / 2 := by nlinarith [hs_sq]
  have hident :
      (s + a / 2) * ((a / 2 + s) ^ 2 * (A ^ 2 + B ^ 2) - ((A + a * B) ^ 2 + B ^ 2)) =
      a * ((s + a / 2) * A - B) ^ 2 := by
    have hs3 : s ^ 3 = s * (1 + a ^ 2 / 4) := by
      calc s ^ 3 = s * s ^ 2 := by ring
        _ = s * (1 + a ^ 2 / 4) := by rw [hs_sq]
    ring_nf
    rw [hs3, hs_sq]
    ring
  have hnonneg : 0 ≤ a * ((s + a / 2) * A - B) ^ 2 := by positivity
  nlinarith

private lemma bipartite_step_sq_swap {A B a : ℝ} (hA : 0 ≤ A) (hB : 0 ≤ B) (ha : 0 ≤ a) :
    A ^ 2 + (B + a * A) ^ 2 ≤
      (a / 2 + Real.sqrt (1 + a ^ 2 / 4)) ^ 2 * (A ^ 2 + B ^ 2) := by
  have h := bipartite_step_sq hB hA ha
  linarith

private lemma exp_bellman_le {n : ℕ} (O : AUSO n) {v : Cube n} {lam : ℝ}
    (hne : (outIdx O v).card ≠ 0) :
    Real.exp (lam * expSteps O v) ≤
      (Real.exp lam / ((outIdx O v).card : ℝ)) *
        ∑ i ∈ outIdx O v, Real.exp (lam * expSteps O (flipAt v i)) := by
  have hcard_pos : (0 : ℝ) < ((outIdx O v).card : ℝ) :=
    Nat.cast_pos.mpr (Nat.pos_of_ne_zero hne)
  rw [expSteps_bellman O hne, mul_add, mul_one, Real.exp_add]
  have hw_nonneg : ∀ i ∈ outIdx O v, (0 : ℝ) ≤ 1 / ((outIdx O v).card : ℝ) :=
    fun _ _ => by positivity
  have hw_sum : ∑ _i ∈ outIdx O v, (1 / ((outIdx O v).card : ℝ)) = 1 := by
    rw [Finset.sum_const, nsmul_eq_mul, mul_one_div_cancel (ne_of_gt hcard_pos)]
  have hjensen := convexOn_exp.map_sum_le hw_nonneg hw_sum
    (fun i _ => Set.mem_univ (lam * expSteps O (flipAt v i)))
  have harg :
      lam * ((∑ i ∈ outIdx O v, expSteps O (flipAt v i)) / ((outIdx O v).card : ℝ)) =
      ∑ i ∈ outIdx O v, (1 / ((outIdx O v).card : ℝ)) * (lam * expSteps O (flipAt v i)) := by
    rw [← Finset.mul_sum, ← Finset.mul_sum]
    ring
  rw [harg]
  have hstep :
      Real.exp (∑ i ∈ outIdx O v, (1 / ((outIdx O v).card : ℝ)) * (lam * expSteps O (flipAt v i))) ≤
      (1 / ((outIdx O v).card : ℝ)) * ∑ i ∈ outIdx O v, Real.exp (lam * expSteps O (flipAt v i)) := by
    calc Real.exp (∑ i ∈ outIdx O v, (1 / ((outIdx O v).card : ℝ)) * (lam * expSteps O (flipAt v i)))
        ≤ ∑ i ∈ outIdx O v, (1 / ((outIdx O v).card : ℝ)) * Real.exp (lam * expSteps O (flipAt v i)) := by
          simpa [smul_eq_mul] using hjensen
      _ = (1 / ((outIdx O v).card : ℝ)) * ∑ i ∈ outIdx O v, Real.exp (lam * expSteps O (flipAt v i)) := by
          rw [Finset.mul_sum]
  calc Real.exp lam * Real.exp (∑ i ∈ outIdx O v,
          (1 / ((outIdx O v).card : ℝ)) * (lam * expSteps O (flipAt v i)))
      ≤ Real.exp lam * ((1 / ((outIdx O v).card : ℝ)) *
          ∑ i ∈ outIdx O v, Real.exp (lam * expSteps O (flipAt v i))) :=
        mul_le_mul_of_nonneg_left hstep (Real.exp_nonneg _)
    _ = (Real.exp lam / ((outIdx O v).card : ℝ)) *
          ∑ i ∈ outIdx O v, Real.exp (lam * expSteps O (flipAt v i)) := by ring

private noncomputable def bipFactor (lam : ℝ) (d : ℕ) : ℝ :=
  Real.exp lam / (2 * (d : ℝ)) + Real.sqrt (1 + (Real.exp lam / (2 * (d : ℝ))) ^ 2)

private lemma bipFactor_pos (lam : ℝ) (d : ℕ) : 0 < bipFactor lam d := by
  unfold bipFactor
  have h1 : 0 ≤ Real.exp lam / (2 * (d : ℝ)) := by positivity
  have h2 : 0 < Real.sqrt (1 + (Real.exp lam / (2 * (d : ℝ))) ^ 2) :=
    Real.sqrt_pos.mpr (by positivity)
  linarith

private lemma bipartite_two_norm_bound {n : ℕ} (O : AUSO n) (v0 : Cube n)
    {lam : ℝ} (hlam : 0 < lam) :
    expSteps O v0 ≤
      (1 / lam) * ∑ d ∈ Finset.Icc 1 n, (n.choose d : ℝ) * Real.log (bipFactor lam d) := by
  classical
  let topSet : ℕ → Finset (Cube n) := fun m =>
    Finset.univ.filter (fun v : Cube n => 2 ^ n - m ≤ (topoRank O v : ℕ))
  let S_part : Bool → ℕ → ℝ := fun b m =>
    ∑ v ∈ (topSet m).filter (fun v => parity v = b), Real.exp (lam * expSteps O v)
  have hS_nn : ∀ b m, 0 ≤ S_part b m := fun b m =>
    Finset.sum_nonneg (fun _ _ => Real.exp_nonneg _)
  let prodFac : ℕ → ℝ := fun m =>
    ∏ v ∈ (topSet m).erase (globalSink O), bipFactor lam (outIdx O v).card
  have hinv : ∀ m, 1 ≤ m → m ≤ 2 ^ n →
      (S_part false m) ^ 2 + (S_part true m) ^ 2 ≤ (prodFac m) ^ 2 := by
    intro m hm1 hmn
    induction m with
    | zero => omega
    | succ m ih =>
      by_cases hm0 : m = 0
      · subst hm0
        -- m + 1 = 1: topSet 1 = {globalSink O}
        have htop1 : topSet 1 = {globalSink O} := by
          ext v
          simp only [topSet, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_singleton]
          constructor
          · intro hv
            have hlt := (topoRank O v).isLt
            have heq : (topoRank O v : ℕ) = (topoRank O (globalSink O) : ℕ) := by
              rw [topoRank_globalSink]; omega
            exact (topoEquiv O).symm.injective (Fin.ext heq)
          · rintro rfl; rw [topoRank_globalSink]
        have hprod1 : prodFac 1 = 1 := by simp [prodFac, htop1]
        have hgs0 : Real.exp (lam * expSteps O (globalSink O)) = 1 := by
          rw [expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O _).mpr rfl),
              mul_zero, Real.exp_zero]
        rw [hprod1]
        cases hp : parity (globalSink O)
        · have hf : (topSet 1).filter (fun v => parity v = false) = {globalSink O} := by
            rw [htop1]; ext v
            simp only [Finset.mem_filter, Finset.mem_singleton]
            exact ⟨fun h => h.1, fun h => ⟨h, h ▸ hp⟩⟩
          have ht : (topSet 1).filter (fun v => parity v = true) = ∅ := by
            rw [htop1]; ext v
            simp only [Finset.mem_filter, Finset.mem_singleton, Finset.notMem_empty, iff_false]
            rintro ⟨rfl, h2⟩; rw [hp] at h2; cases h2
          simp [S_part, hf, ht, hgs0]
        · have hf : (topSet 1).filter (fun v => parity v = false) = ∅ := by
            rw [htop1]; ext v
            simp only [Finset.mem_filter, Finset.mem_singleton, Finset.notMem_empty, iff_false]
            rintro ⟨rfl, h2⟩; rw [hp] at h2; cases h2
          have ht : (topSet 1).filter (fun v => parity v = true) = {globalSink O} := by
            rw [htop1]; ext v
            simp only [Finset.mem_filter, Finset.mem_singleton]
            exact ⟨fun h => h.1, fun h => ⟨h, h ▸ hp⟩⟩
          simp [S_part, hf, ht, hgs0]
      · have hm_ge : 1 ≤ m := by omega
        have hm_lt : m < 2 ^ n := by omega
        have hih := ih hm_ge (le_of_lt hm_lt)
        let u : Cube n := topoEquiv O ⟨2 ^ n - 1 - m, by omega⟩
        have hu_rank : (topoRank O u : ℕ) = 2 ^ n - 1 - m := by
          simp [u, topoRank]
        have hu_not_mem : u ∉ topSet m := by
          simp only [topSet, Finset.mem_filter, Finset.mem_univ, true_and]
          rw [hu_rank]; omega
        have hu_ne_sink : u ≠ globalSink O := by
          intro h
          have := congrArg (fun x => (topoRank O x : ℕ)) h
          rw [hu_rank, topoRank_globalSink] at this
          omega
        have htop_succ : topSet (m + 1) = insert u (topSet m) := by
          ext v
          simp only [topSet, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_insert]
          constructor
          · intro hv
            by_cases heq : (topoRank O v : ℕ) = 2 ^ n - 1 - m
            · left
              exact (topoEquiv O).symm.injective
                (Fin.ext (by change (topoRank O v : ℕ) = (topoRank O u : ℕ); rw [heq, hu_rank]))
            · right; omega
          · rintro (rfl | hv)
            · rw [hu_rank]; omega
            · omega
        have hd_ne : (outIdx O u).card ≠ 0 :=
          fun h0 => hu_ne_sink ((card_outIdx_eq_zero_iff O u).mp h0)
        have hd_pos : (0 : ℝ) < ((outIdx O u).card : ℝ) :=
          Nat.cast_pos.mpr (Nat.pos_of_ne_zero hd_ne)
        -- Out-neighbors of u lie in topSet m with opposite parity
        have hsum_opp :
            ∑ i ∈ outIdx O u, Real.exp (lam * expSteps O (flipAt u i)) ≤
            S_part (!(parity u)) m := by
          have himg : (outIdx O u).image (flipAt u) ⊆
              (topSet m).filter (fun w => parity w = !(parity u)) := by
            intro w hw
            obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hw
            simp only [Finset.mem_filter, topSet, Finset.mem_univ, true_and]
            refine ⟨?_, parity_flipAt u i⟩
            have hlt := topoRank_lt_of_orient O ((mem_outIdx_iff O u i).mp hi)
            rw [hu_rank] at hlt
            omega
          calc ∑ i ∈ outIdx O u, Real.exp (lam * expSteps O (flipAt u i))
              = ∑ w ∈ (outIdx O u).image (flipAt u), Real.exp (lam * expSteps O w) := by
                rw [Finset.sum_image (fun i _ j _ h => flipAt_inj u h)]
            _ ≤ S_part (!(parity u)) m :=
                Finset.sum_le_sum_of_subset_of_nonneg himg (fun _ _ _ => Real.exp_nonneg _)
        set a : ℝ := Real.exp lam / ((outIdx O u).card : ℝ)
        have ha_nn : 0 ≤ a := by positivity
        have hu_exp : Real.exp (lam * expSteps O u) ≤ a * S_part (!(parity u)) m :=
          (exp_bellman_le O hd_ne).trans (mul_le_mul_of_nonneg_left hsum_opp ha_nn)
        have ha_half : a / 2 = Real.exp lam / (2 * ((outIdx O u).card : ℝ)) := by
          simp only [a]; ring
        have hfac_eq : a / 2 + Real.sqrt (1 + a ^ 2 / 4) = bipFactor lam (outIdx O u).card := by
          unfold bipFactor
          rw [← ha_half]
          congr 2; ring
        have hprod_succ : prodFac (m + 1) = bipFactor lam (outIdx O u).card * prodFac m := by
          simp only [prodFac, htop_succ, Finset.erase_insert_of_ne hu_ne_sink]
          rw [Finset.prod_insert (by intro h; exact hu_not_mem (Finset.mem_of_mem_erase h))]
        have hS_same : S_part (parity u) (m + 1) =
            Real.exp (lam * expSteps O u) + S_part (parity u) m := by
          simp only [S_part, htop_succ, Finset.filter_insert, ↓reduceIte]
          rw [Finset.sum_insert (by intro h; exact hu_not_mem (Finset.mem_filter.mp h).1)]
        have hS_other : S_part (!(parity u)) (m + 1) = S_part (!(parity u)) m := by
          have hne_p : parity u ≠ !(parity u) := by cases parity u <;> decide
          simp only [S_part, htop_succ, Finset.filter_insert, hne_p, ↓reduceIte]
        rw [hprod_succ, mul_pow]
        cases hp : parity u
        · rw [hp] at hS_same hS_other hu_exp
          simp only [Bool.not_false] at hS_other hu_exp
          rw [hS_same, hS_other]
          have h1 : (Real.exp (lam * expSteps O u) + S_part false m) ^ 2 + (S_part true m) ^ 2 ≤
              (S_part false m + a * S_part true m) ^ 2 + (S_part true m) ^ 2 := by
            nlinarith [hS_nn false m, Real.exp_nonneg (lam * expSteps O u)]
          have h2 := bipartite_step_sq (hS_nn false m) (hS_nn true m) ha_nn
          rw [hfac_eq] at h2
          calc (Real.exp (lam * expSteps O u) + S_part false m) ^ 2 + (S_part true m) ^ 2
              ≤ (S_part false m + a * S_part true m) ^ 2 + (S_part true m) ^ 2 := h1
            _ ≤ (bipFactor lam (outIdx O u).card) ^ 2 *
                  ((S_part false m) ^ 2 + (S_part true m) ^ 2) := h2
            _ ≤ (bipFactor lam (outIdx O u).card) ^ 2 * (prodFac m) ^ 2 :=
                mul_le_mul_of_nonneg_left hih (sq_nonneg _)
        · rw [hp] at hS_same hS_other hu_exp
          simp only [Bool.not_true] at hS_other hu_exp
          rw [hS_same, hS_other]
          have h1 : (S_part false m) ^ 2 + (Real.exp (lam * expSteps O u) + S_part true m) ^ 2 ≤
              (S_part false m) ^ 2 + (S_part true m + a * S_part false m) ^ 2 := by
            nlinarith [hS_nn true m, Real.exp_nonneg (lam * expSteps O u)]
          have h2 := bipartite_step_sq_swap (hS_nn false m) (hS_nn true m) ha_nn
          rw [hfac_eq] at h2
          calc (S_part false m) ^ 2 + (Real.exp (lam * expSteps O u) + S_part true m) ^ 2
              ≤ (S_part false m) ^ 2 + (S_part true m + a * S_part false m) ^ 2 := h1
            _ ≤ (bipFactor lam (outIdx O u).card) ^ 2 *
                  ((S_part false m) ^ 2 + (S_part true m) ^ 2) := h2
            _ ≤ (bipFactor lam (outIdx O u).card) ^ 2 * (prodFac m) ^ 2 :=
                mul_le_mul_of_nonneg_left hih (sq_nonneg _)
  -- Extract exp(lam * expSteps O v0) <= prodFac (2^n)
  have htop_full : topSet (2 ^ n) = Finset.univ := by
    ext v; simp [topSet]
  have hfull := hinv (2 ^ n) Nat.one_le_two_pow le_rfl
  have hv0_le_part : Real.exp (lam * expSteps O v0) ≤ S_part (parity v0) (2 ^ n) := by
    dsimp only [S_part]
    exact Finset.single_le_sum (f := fun v => Real.exp (lam * expSteps O v))
      (fun _ _ => Real.exp_nonneg _) (by simp [htop_full])
  have hv0_sq : (Real.exp (lam * expSteps O v0)) ^ 2 ≤ (prodFac (2 ^ n)) ^ 2 := by
    cases hp : parity v0
    · rw [hp] at hv0_le_part
      nlinarith [hS_nn false (2 ^ n), hS_nn true (2 ^ n), Real.exp_nonneg (lam * expSteps O v0)]
    · rw [hp] at hv0_le_part
      nlinarith [hS_nn false (2 ^ n), hS_nn true (2 ^ n), Real.exp_nonneg (lam * expSteps O v0)]
  have hprod_pos : 0 < prodFac (2 ^ n) :=
    Finset.prod_pos (fun v _ => bipFactor_pos lam (outIdx O v).card)
  have hv0_le_prod : Real.exp (lam * expSteps O v0) ≤ prodFac (2 ^ n) := by
    nlinarith [Real.exp_nonneg (lam * expSteps O v0)]
  -- Take log and group by out-degree via card_deg_eq_choose
  have hlog : lam * expSteps O v0 ≤ Real.log (prodFac (2 ^ n)) := by
    rw [← Real.log_exp (lam * expSteps O v0)]
    exact Real.log_le_log (Real.exp_pos _) hv0_le_prod
  have hlog_prod :
      Real.log (prodFac (2 ^ n)) =
      ∑ v ∈ Finset.univ.erase (globalSink O), Real.log (bipFactor lam (outIdx O v).card) := by
    simp only [prodFac, htop_full]
    exact Real.log_prod (fun v _ => ne_of_gt (bipFactor_pos lam (outIdx O v).card))
  have hgroup :
      ∑ v ∈ Finset.univ.erase (globalSink O), Real.log (bipFactor lam (outIdx O v).card) =
      ∑ d ∈ Finset.Icc 1 n, (n.choose d : ℝ) * Real.log (bipFactor lam d) := by
    have hmaps : ∀ v ∈ Finset.univ.erase (globalSink O), (outIdx O v).card ∈ Finset.Icc 1 n := by
      intro v hv
      rw [Finset.mem_Icc]
      refine ⟨Nat.pos_of_ne_zero ?_, ?_⟩
      · intro h0; exact (Finset.mem_erase.mp hv).1 ((card_outIdx_eq_zero_iff O v).mp h0)
      · calc (outIdx O v).card ≤ (Finset.univ : Finset (Fin n)).card := Finset.card_le_univ _
          _ = n := Finset.card_fin n
    rw [← Finset.sum_fiberwise_of_maps_to hmaps]
    apply Finset.sum_congr rfl
    intro d hd
    have hd_pos : 1 ≤ d := (Finset.mem_Icc.mp hd).1
    have hfilt :
        (Finset.univ.erase (globalSink O)).filter (fun v => (outIdx O v).card = d) =
        Finset.univ.filter (fun v : Cube n => (outIdx O v).card = d) := by
      ext v
      simp only [Finset.mem_filter, Finset.mem_erase, Finset.mem_univ, and_true, true_and]
      constructor
      · exact fun h => h.2
      · intro h
        refine ⟨?_, h⟩
        intro hsink
        have h0 := (card_outIdx_eq_zero_iff O v).mpr hsink
        omega
    rw [Finset.sum_congr rfl (fun v hv => by rw [(Finset.mem_filter.mp hv).2])]
    rw [Finset.sum_const, hfilt, card_deg_eq_choose O d, nsmul_eq_mul]
  rw [hlog_prod, hgroup] at hlog
  rw [one_div, inv_mul_eq_div, le_div_iff₀' hlam]
  exact hlog

/-! ### Explicit rational verification of Regime 1 (`n ≤ 15`) with `lam = 23 / 20` -/

private lemma exp_23_div_40_le : Real.exp (23 / 40 : ℝ) ≤ 1777132 / 1000000 := by
  have hx : |(23 / 40 : ℝ)| ≤ 1 := by norm_num
  have hb := Real.exp_bound hx (n := 9) (by omega)
  have hle : Real.exp (23 / 40 : ℝ) ≤
      (∑ m ∈ Finset.range 9, (23 / 40 : ℝ) ^ m / (m.factorial : ℝ)) +
      |(23 / 40 : ℝ)| ^ 9 * ((9 + 1 : ℕ) / ((9 : ℕ).factorial * 9 : ℝ)) := by
    linarith [(abs_sub_le_iff.mp hb).1]
  refine hle.trans ?_
  norm_num [Finset.sum_range_succ, Nat.factorial]

private lemma exp_23_div_20_le : Real.exp (23 / 20 : ℝ) ≤ 31582 / 10000 := by
  have hsplit : (23 / 20 : ℝ) = (23 / 40 : ℝ) + (23 / 40 : ℝ) := by norm_num
  rw [hsplit, Real.exp_add]
  have h1 := exp_23_div_40_le
  have hnn : 0 ≤ Real.exp (23 / 40 : ℝ) := Real.exp_nonneg _
  nlinarith

private lemma log_bipFactor_mono {x y : ℝ} (hxy : x ≤ y) (hx : 0 ≤ x) :
    Real.log (x + Real.sqrt (1 + x ^ 2)) ≤ Real.log (y + Real.sqrt (1 + y ^ 2)) := by
  apply Real.log_le_log
  · have : 0 < Real.sqrt (1 + x ^ 2) := Real.sqrt_pos.mpr (by positivity)
    linarith
  · have : Real.sqrt (1 + x ^ 2) ≤ Real.sqrt (1 + y ^ 2) :=
      Real.sqrt_le_sqrt (by nlinarith)
    linarith

private lemma log_asinh_le_of_taylor {x u : ℝ} (hx : 0 ≤ x) (hu : 0 ≤ u)
    (h1 : x ≤ ∑ j ∈ Finset.range 9, u ^ j / (j.factorial : ℝ))
    (h2 : 1 + x ^ 2 ≤ ((∑ j ∈ Finset.range 9, u ^ j / (j.factorial : ℝ)) - x) ^ 2) :
    Real.log (x + Real.sqrt (1 + x ^ 2)) ≤ u := by
  have hpos : 0 < x + Real.sqrt (1 + x ^ 2) := by
    have : 0 < Real.sqrt (1 + x ^ 2) := Real.sqrt_pos.mpr (by positivity)
    linarith
  rw [Real.log_le_iff_le_exp hpos]
  have hsum_le : ∑ j ∈ Finset.range 9, u ^ j / (j.factorial : ℝ) ≤ Real.exp u :=
    Real.sum_le_exp_of_nonneg hu 9
  have hsqrt : Real.sqrt (1 + x ^ 2) ≤ (∑ j ∈ Finset.range 9, u ^ j / (j.factorial : ℝ)) - x := by
    rw [Real.sqrt_le_left (by linarith)]
    exact h2
  linarith

private def r1U : ℕ → ℚ
  | 1 => 12380 / 10000
  | 2 => 7246 / 10000
  | 3 => 5048 / 10000
  | 4 => 3853 / 10000
  | 5 => 3109 / 10000
  | 6 => 2604 / 10000
  | 7 => 2239 / 10000
  | 8 => 1963 / 10000
  | 9 => 1747 / 10000
  | 10 => 1574 / 10000
  | 11 => 1432 / 10000
  | 12 => 1314 / 10000
  | 13 => 1213 / 10000
  | 14 => 1127 / 10000
  | 15 => 1052 / 10000
  | _ => 0

private lemma r1U_taylor_ok :
    ∀ d ∈ Finset.Icc 1 15,
      0 ≤ (r1U d : ℝ) ∧
      (31582 / 10000 : ℝ) / (2 * (d : ℝ)) ≤
        ∑ j ∈ Finset.range 9, ((r1U d : ℝ)) ^ j / (j.factorial : ℝ) ∧
      1 + ((31582 / 10000 : ℝ) / (2 * (d : ℝ))) ^ 2 ≤
        ((∑ j ∈ Finset.range 9, ((r1U d : ℝ)) ^ j / (j.factorial : ℝ)) -
          (31582 / 10000 : ℝ) / (2 * (d : ℝ))) ^ 2 := by
  intro d hd
  rw [Finset.mem_Icc] at hd
  obtain ⟨hd1, hd2⟩ := hd
  interval_cases d <;> norm_num [r1U, Finset.sum_range_succ, Nat.factorial]

private lemma log_bipFactor_le_r1U {d : ℕ} (hd : d ∈ Finset.Icc 1 15) :
    Real.log (bipFactor (23 / 20) d) ≤ (r1U d : ℝ) := by
  have hq := r1U_taylor_ok d hd
  have hd_pos : (0 : ℝ) < (d : ℝ) := Nat.cast_pos.mpr (by have := (Finset.mem_Icc.mp hd).1; omega)
  have hxle : Real.exp (23 / 20 : ℝ) / (2 * (d : ℝ)) ≤ (31582 / 10000 : ℝ) / (2 * (d : ℝ)) :=
    div_le_div_of_nonneg_right exp_23_div_20_le (by positivity)
  refine (log_bipFactor_mono hxle (by positivity)).trans ?_
  exact log_asinh_le_of_taylor (by positivity) hq.1 hq.2.1 hq.2.2

private lemma r1_sum_ok :
    ∀ n ∈ Finset.Icc 3 15,
      ∑ d ∈ Finset.Icc 1 n, (n.choose d : ℝ) * (r1U d : ℝ) ≤
        (23 / 20 : ℝ) * (1799 / 1000 : ℝ) ^ n := by
  intro n hn
  rw [Finset.mem_Icc] at hn
  obtain ⟨hn1, hn2⟩ := hn
  interval_cases n <;>
    norm_num [Finset.sum_Icc_succ_top, r1U, Nat.choose]

private lemma bound_regime1 {n : ℕ} (hn : n ≤ 15) (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ (1799 / 1000 : ℝ) ^ n := by
  by_cases h2 : n ≤ 2
  · have htriv := expSteps_le_pow_sub_one O v
    interval_cases n
    · norm_num at htriv ⊢; linarith
    · norm_num at htriv ⊢; linarith
    · norm_num at htriv ⊢; linarith
  · have hn_mem : n ∈ Finset.Icc 3 15 := Finset.mem_Icc.mpr ⟨by omega, hn⟩
    have hmain := bipartite_two_norm_bound O v (lam := 23 / 20) (by norm_num)
    have hsum :
        ∑ d ∈ Finset.Icc 1 n, (n.choose d : ℝ) * Real.log (bipFactor (23 / 20) d) ≤
        ∑ d ∈ Finset.Icc 1 n, (n.choose d : ℝ) * (r1U d : ℝ) := by
      apply Finset.sum_le_sum
      intro d hd
      apply mul_le_mul_of_nonneg_left _ (Nat.cast_nonneg _)
      exact log_bipFactor_le_r1U (Finset.mem_Icc.mpr
        ⟨(Finset.mem_Icc.mp hd).1, (Finset.mem_Icc.mp hd).2.trans hn⟩)
    have hq := r1_sum_ok n hn_mem
    calc expSteps O v
        ≤ (1 / (23 / 20 : ℝ)) *
            ∑ d ∈ Finset.Icc 1 n, (n.choose d : ℝ) * Real.log (bipFactor (23 / 20) d) := hmain
      _ ≤ (1 / (23 / 20 : ℝ)) *
            ∑ d ∈ Finset.Icc 1 n, (n.choose d : ℝ) * (r1U d : ℝ) :=
          mul_le_mul_of_nonneg_left hsum (by positivity)
      _ ≤ (1 / (23 / 20 : ℝ)) * ((23 / 20 : ℝ) * (1799 / 1000 : ℝ) ^ n) :=
          mul_le_mul_of_nonneg_left hq (by positivity)
      _ = (1799 / 1000 : ℝ) ^ n := by ring

/-! ## Section 3: Visit Probabilities and Halved-Budget Parity Telescoping -/

private noncomputable def transP {n : ℕ} (O : AUSO n) (u w : Cube n) : ℝ :=
  ∑ i ∈ outIdx O u, if flipAt u i = w then (1 : ℝ) / ((outIdx O u).card : ℝ) else 0

private lemma transP_nonneg {n : ℕ} (O : AUSO n) (u w : Cube n) :
    0 ≤ transP O u w :=
  Finset.sum_nonneg (fun _ _ => by split_ifs <;> positivity)

private lemma transP_sink_left {n : ℕ} (O : AUSO n) (w : Cube n) :
    transP O (globalSink O) w = 0 := by
  simp [transP, outIdx_globalSink]

private lemma transP_flipAt_of_mem {n : ℕ} (O : AUSO n) {u : Cube n} {i : Fin n}
    (hi : i ∈ outIdx O u) :
    transP O u (flipAt u i) = (1 : ℝ) / ((outIdx O u).card : ℝ) := by
  unfold transP
  rw [Finset.sum_eq_single i]
  · simp
  · intro j _ hji
    have hne : flipAt u j ≠ flipAt u i := fun h => hji (flipAt_inj u h)
    simp [hne]
  · intro h; exact absurd hi h

private lemma transP_ne_zero_imp {n : ℕ} (O : AUSO n) {u w : Cube n}
    (h : transP O u w ≠ 0) :
    ∃ i ∈ outIdx O u, flipAt u i = w := by
  obtain ⟨i, hi, hne⟩ := Finset.exists_ne_zero_of_sum_ne_zero h
  refine ⟨i, hi, ?_⟩
  by_contra hfl
  simp [hfl] at hne

private lemma transP_ne_zero_rank_parity {n : ℕ} (O : AUSO n) {u w : Cube n}
    (h : transP O u w ≠ 0) :
    (topoRank O u : ℕ) < (topoRank O w : ℕ) ∧ parity w = !(parity u) := by
  obtain ⟨i, hi, rfl⟩ := transP_ne_zero_imp O h
  exact ⟨topoRank_lt_of_orient O ((mem_outIdx_iff O u i).mp hi), parity_flipAt u i⟩

private lemma sum_transP_mul {n : ℕ} (O : AUSO n) (u : Cube n) (f : Cube n → ℝ) :
    ∑ w : Cube n, transP O u w * f w =
      (∑ i ∈ outIdx O u, f (flipAt u i)) / ((outIdx O u).card : ℝ) := by
  unfold transP
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm]
  have hterm : ∀ i ∈ outIdx O u,
      (∑ w : Cube n, (if flipAt u i = w then (1 : ℝ) / ((outIdx O u).card : ℝ) else 0) * f w) =
      (1 : ℝ) / ((outIdx O u).card : ℝ) * f (flipAt u i) := by
    intro i _
    rw [Finset.sum_eq_single (flipAt u i)]
    · simp
    · intro w _ hne; simp [hne.symm]
    · intro h; exact absurd (Finset.mem_univ _) h
  rw [Finset.sum_congr rfl hterm, ← Finset.mul_sum]
  ring

private lemma sum_transP_eq_one {n : ℕ} (O : AUSO n) {u : Cube n}
    (hu : u ≠ globalSink O) :
    ∑ w : Cube n, transP O u w = 1 := by
  have h := sum_transP_mul O u (fun _ => (1 : ℝ))
  simp only [mul_one, Finset.sum_const, nsmul_eq_mul] at h
  have hne : (outIdx O u).card ≠ 0 := fun h0 => hu ((card_outIdx_eq_zero_iff O u).mp h0)
  have hpos : ((outIdx O u).card : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hne
  rw [h, div_self hpos]

private lemma sum_transP_le_one {n : ℕ} (O : AUSO n) (u : Cube n) :
    ∑ w : Cube n, transP O u w ≤ 1 := by
  by_cases hu : u = globalSink O
  · subst hu; simp [transP_sink_left]
  · exact le_of_eq (sum_transP_eq_one O hu)

private noncomputable def transPow {n : ℕ} (O : AUSO n) : ℕ → Cube n → Cube n → ℝ
  | 0, u, w => if u = w then 1 else 0
  | r + 1, u, w => ∑ z : Cube n, transP O u z * transPow O r z w

private lemma transPow_nonneg {n : ℕ} (O : AUSO n) :
    ∀ r u w, 0 ≤ transPow O r u w
  | 0, u, w => by simp only [transPow]; split_ifs <;> norm_num
  | r + 1, u, w =>
      Finset.sum_nonneg (fun z _ => mul_nonneg (transP_nonneg O u z) (transPow_nonneg O r z w))

private lemma transPow_succ_right {n : ℕ} (O : AUSO n) :
    ∀ r u w, transPow O (r + 1) u w = ∑ z : Cube n, transPow O r u z * transP O z w
  | 0, u, w => by
      simp only [transPow]
      rw [Finset.sum_eq_single w, Finset.sum_eq_single u]
      · simp
      · intro z _ hzu; simp [hzu.symm]
      · intro h; exact absurd (Finset.mem_univ _) h
      · intro z _ hzw; simp [hzw]
      · intro h; exact absurd (Finset.mem_univ _) h
  | r + 1, u, w => by
      calc transPow O (r + 2) u w
          = ∑ z : Cube n, transP O u z * transPow O (r + 1) z w := rfl
        _ = ∑ z : Cube n, transP O u z * (∑ y : Cube n, transPow O r z y * transP O y w) := by
            apply Finset.sum_congr rfl
            intro z _; rw [transPow_succ_right O r z w]
        _ = ∑ y : Cube n, (∑ z : Cube n, transP O u z * transPow O r z y) * transP O y w := by
            simp_rw [Finset.mul_sum, Finset.sum_mul, mul_assoc]
            rw [Finset.sum_comm]
        _ = ∑ y : Cube n, transPow O (r + 1) u y * transP O y w := rfl

private lemma transPow_add {n : ℕ} (O : AUSO n) :
    ∀ r s u w, transPow O (r + s) u w = ∑ z : Cube n, transPow O r u z * transPow O s z w
  | 0, s, u, w => by
      simp only [Nat.zero_add, transPow]
      rw [Finset.sum_eq_single u]
      · simp
      · intro z _ hzu; simp [hzu.symm]
      · intro h; exact absurd (Finset.mem_univ _) h
  | r + 1, s, u, w => by
      rw [Nat.succ_add]
      calc transPow O (r + s + 1) u w
          = ∑ z : Cube n, transP O u z * transPow O (r + s) z w := rfl
        _ = ∑ z : Cube n, transP O u z * (∑ y : Cube n, transPow O r z y * transPow O s y w) := by
            apply Finset.sum_congr rfl
            intro z _; rw [transPow_add O r s z w]
        _ = ∑ y : Cube n, (∑ z : Cube n, transP O u z * transPow O r z y) * transPow O s y w := by
            simp_rw [Finset.mul_sum, Finset.sum_mul, mul_assoc]
            rw [Finset.sum_comm]
        _ = ∑ y : Cube n, transPow O (r + 1) u y * transPow O s y w := rfl

private lemma transPow_ne_zero_rank_parity {n : ℕ} (O : AUSO n) :
    ∀ r u w, transPow O r u w ≠ 0 →
      (topoRank O u : ℕ) + r ≤ (topoRank O w : ℕ) ∧
      parity w = (if r % 2 = 0 then parity u else !(parity u))
  | 0, u, w, h => by
      simp only [transPow] at h
      have heq : u = w := by by_contra hne; simp [hne] at h
      subst heq; simp
  | r + 1, u, w, h => by
      obtain ⟨z, _, hnz⟩ := Finset.exists_ne_zero_of_sum_ne_zero h
      have hp1 : transP O u z ≠ 0 := left_ne_zero_of_mul hnz
      have hp2 : transPow O r z w ≠ 0 := right_ne_zero_of_mul hnz
      obtain ⟨hr1, hpar1⟩ := transP_ne_zero_rank_parity O hp1
      obtain ⟨hr2, hpar2⟩ := transPow_ne_zero_rank_parity O r z w hp2
      refine ⟨by omega, ?_⟩
      rw [hpar2, hpar1]
      rcases Nat.mod_two_eq_zero_or_one r with hm | hm <;> simp [Nat.add_mod, hm]

private lemma transPow_eq_zero_of_ge {n : ℕ} (O : AUSO n) {r : ℕ} (hr : 2 ^ n ≤ r)
    (u w : Cube n) : transPow O r u w = 0 := by
  by_contra h
  have h1 := (transPow_ne_zero_rank_parity O r u w h).1
  have h2 := (topoRank O w).isLt
  omega

private noncomputable def visitProb {n : ℕ} (O : AUSO n) (v0 u : Cube n) : ℝ :=
  ∑ r ∈ Finset.range (2 ^ n), transPow O r v0 u

private lemma visitProb_nonneg {n : ℕ} (O : AUSO n) (v0 u : Cube n) :
    0 ≤ visitProb O v0 u :=
  Finset.sum_nonneg (fun r _ => transPow_nonneg O r v0 u)

private lemma visitProb_bellman_left {n : ℕ} (O : AUSO n) (v0 u : Cube n) :
    visitProb O v0 u =
      (if v0 = u then 1 else 0) + ∑ w : Cube n, transP O v0 w * visitProb O w u := by
  unfold visitProb
  have h2n_pos : 0 < 2 ^ n := by positivity
  obtain ⟨m, hm⟩ : ∃ m, 2 ^ n = m + 1 := ⟨2 ^ n - 1, by omega⟩
  conv_lhs => rw [hm, Finset.sum_range_succ']
  simp only [transPow]
  rw [add_comm]
  congr 1
  simp_rw [Finset.mul_sum]
  conv_rhs => rw [Finset.sum_comm]
  have hrhs : ∑ r ∈ Finset.range (2 ^ n), ∑ x : Cube n, transP O v0 x * transPow O r x u =
      ∑ r ∈ Finset.range m, ∑ x : Cube n, transP O v0 x * transPow O r x u := by
    rw [hm, Finset.sum_range_succ]
    have hzero : ∑ x : Cube n, transP O v0 x * transPow O m x u = 0 := by
      change transPow O (m + 1) v0 u = 0
      exact transPow_eq_zero_of_ge O (by omega) v0 u
    rw [hzero, add_zero]
  rw [hrhs]

private lemma visitProb_bellman_right {n : ℕ} (O : AUSO n) (v0 y : Cube n) :
    visitProb O v0 y =
      (if v0 = y then 1 else 0) + ∑ u : Cube n, visitProb O v0 u * transP O u y := by
  unfold visitProb
  have h2n_pos : 0 < 2 ^ n := by positivity
  obtain ⟨m, hm⟩ : ∃ m, 2 ^ n = m + 1 := ⟨2 ^ n - 1, by omega⟩
  conv_lhs => rw [hm, Finset.sum_range_succ']
  simp only [transPow]
  rw [add_comm]
  congr 1
  simp_rw [Finset.sum_mul]
  conv_rhs => rw [Finset.sum_comm]
  have hrhs : ∑ r ∈ Finset.range (2 ^ n), ∑ u : Cube n, transPow O r v0 u * transP O u y =
      ∑ r ∈ Finset.range m, ∑ u : Cube n, transPow O r v0 u * transP O u y := by
    rw [hm, Finset.sum_range_succ]
    have hzero : ∑ u : Cube n, transPow O m v0 u * transP O u y = 0 := by
      rw [← transPow_succ_right]
      exact transPow_eq_zero_of_ge O (by omega) v0 y
    rw [hzero, add_zero]
  rw [hrhs]
  apply Finset.sum_congr rfl
  intro r _
  exact transPow_succ_right O r v0 y

private lemma visitProb_eq_zero_of_rank_lt {n : ℕ} (O : AUSO n) {v0 u : Cube n}
    (hlt : (topoRank O u : ℕ) < (topoRank O v0 : ℕ)) :
    visitProb O v0 u = 0 := by
  apply Finset.sum_eq_zero
  intro r _
  by_contra h
  have := (transPow_ne_zero_rank_parity O r v0 u h).1
  omega

private lemma visitProb_le_one_aux {n : ℕ} (O : AUSO n) (u : Cube n) :
    ∀ m v0, 2 ^ n - 1 - (topoRank O v0 : ℕ) ≤ m → visitProb O v0 u ≤ 1
  | 0, v0, hm => by
      rw [visitProb_bellman_left]
      have hs : v0 = globalSink O := by
        have h1 := (topoRank O v0).isLt
        have heq : (topoRank O v0 : ℕ) = (topoRank O (globalSink O) : ℕ) := by
          rw [topoRank_globalSink]; omega
        exact (topoEquiv O).symm.injective (Fin.ext heq)
      subst hs
      simp only [transP_sink_left, zero_mul, Finset.sum_const_zero, add_zero]
      split_ifs <;> norm_num
  | m + 1, v0, hm => by
      rw [visitProb_bellman_left]
      by_cases heq : v0 = u
      · subst heq
        have hsum0 : ∑ w : Cube n, transP O v0 w * visitProb O w v0 = 0 := by
          apply Finset.sum_eq_zero
          intro w _
          by_cases hp : transP O v0 w = 0
          · simp [hp]
          · have hlt := (transP_ne_zero_rank_parity O hp).1
            rw [visitProb_eq_zero_of_rank_lt O hlt, mul_zero]
        simp [hsum0]
      · simp only [heq, ↓reduceIte, zero_add]
        calc ∑ w : Cube n, transP O v0 w * visitProb O w u
            ≤ ∑ w : Cube n, transP O v0 w * 1 := by
              apply Finset.sum_le_sum
              intro w _
              by_cases hp : transP O v0 w = 0
              · simp [hp]
              · apply mul_le_mul_of_nonneg_left _ (transP_nonneg O v0 w)
                have hlt := (transP_ne_zero_rank_parity O hp).1
                exact visitProb_le_one_aux O u m w (by omega)
          _ = ∑ w : Cube n, transP O v0 w := by simp
          _ ≤ 1 := sum_transP_le_one O v0

private lemma visitProb_le_one {n : ℕ} (O : AUSO n) (v0 u : Cube n) :
    visitProb O v0 u ≤ 1 :=
  visitProb_le_one_aux O u (2 ^ n) v0 (by omega)

private lemma sum_visitProb_eq_expSteps_aux {n : ℕ} (O : AUSO n) :
    ∀ m v0, 2 ^ n - 1 - (topoRank O v0 : ℕ) ≤ m →
      ∑ u ∈ Finset.univ.erase (globalSink O), visitProb O v0 u = expSteps O v0
  | 0, v0, hm => by
      have hs : v0 = globalSink O := by
        have h1 := (topoRank O v0).isLt
        have heq : (topoRank O v0 : ℕ) = (topoRank O (globalSink O) : ℕ) := by
          rw [topoRank_globalSink]; omega
        exact (topoEquiv O).symm.injective (Fin.ext heq)
      subst hs
      rw [expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O _).mpr rfl)]
      apply Finset.sum_eq_zero
      intro u hu
      have hne : u ≠ globalSink O := (Finset.mem_erase.mp hu).1
      have hlt : (topoRank O u : ℕ) < (topoRank O (globalSink O) : ℕ) := by
        rw [topoRank_globalSink]
        have hlt1 := (topoRank O u).isLt
        have hne_rk : (topoRank O u : ℕ) ≠ 2 ^ n - 1 := by
          intro h
          apply hne
          exact (topoEquiv O).symm.injective
            (Fin.ext (by change (topoRank O u : ℕ) = (topoRank O (globalSink O) : ℕ)
                         rw [topoRank_globalSink, h]))
        omega
      exact visitProb_eq_zero_of_rank_lt O hlt
  | m + 1, v0, hm => by
      by_cases hs : v0 = globalSink O
      · subst hs
        exact sum_visitProb_eq_expSteps_aux O 0 (globalSink O) (by rw [topoRank_globalSink]; omega)
      · have hd_ne : (outIdx O v0).card ≠ 0 :=
          fun h0 => hs ((card_outIdx_eq_zero_iff O v0).mp h0)
        rw [expSteps_bellman O hd_ne]
        have hbell : ∑ u ∈ Finset.univ.erase (globalSink O), visitProb O v0 u =
            1 + ∑ w : Cube n, transP O v0 w *
              ∑ u ∈ Finset.univ.erase (globalSink O), visitProb O w u := by
          conv_lhs =>
            arg 2; ext u; rw [visitProb_bellman_left]
          rw [Finset.sum_add_distrib]
          congr 1
          · rw [Finset.sum_eq_single v0]
            · simp
            · intro u _ huv; simp [huv.symm]
            · intro h; exact absurd (Finset.mem_erase.mpr ⟨hs, Finset.mem_univ v0⟩) h
          · rw [Finset.sum_comm]
            apply Finset.sum_congr rfl
            intro w _; rw [Finset.mul_sum]
        rw [hbell]
        congr 1
        have hrepl :
            ∑ w : Cube n, transP O v0 w * ∑ u ∈ Finset.univ.erase (globalSink O), visitProb O w u =
            ∑ w : Cube n, transP O v0 w * expSteps O w := by
          apply Finset.sum_congr rfl
          intro w _
          by_cases hp : transP O v0 w = 0
          · simp [hp]
          · congr 1
            have hlt := (transP_ne_zero_rank_parity O hp).1
            exact sum_visitProb_eq_expSteps_aux O m w (by omega)
        rw [hrepl, sum_transP_mul]

private lemma sum_visitProb_eq_expSteps {n : ℕ} (O : AUSO n) (v0 : Cube n) :
    ∑ u ∈ Finset.univ.erase (globalSink O), visitProb O v0 u = expSteps O v0 :=
  sum_visitProb_eq_expSteps_aux O (2 ^ n) v0 (by omega)

private lemma visitProb_globalSink {n : ℕ} (O : AUSO n) (v0 : Cube n) :
    visitProb O v0 (globalSink O) = 1 := by
  have hsum : ∑ y : Cube n, visitProb O v0 y =
      1 + ∑ u ∈ Finset.univ.erase (globalSink O), visitProb O v0 u := by
    conv_lhs => arg 2; ext y; rw [visitProb_bellman_right]
    rw [Finset.sum_add_distrib]
    congr 1
    · rw [Finset.sum_eq_single v0]
      · simp
      · intro y _ hyv; simp [hyv.symm]
      · intro h; exact absurd (Finset.mem_univ _) h
    · rw [Finset.sum_comm]
      have hterm : ∀ u : Cube n, (∑ y : Cube n, visitProb O v0 u * transP O u y) =
          if u = globalSink O then 0 else visitProb O v0 u := by
        intro u
        rw [← Finset.mul_sum]
        split_ifs with hu
        · subst hu; simp [transP_sink_left]
        · rw [sum_transP_eq_one O hu, mul_one]
      rw [Finset.sum_congr rfl (fun u _ => hterm u)]
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ (globalSink O))]
      simp only [↓reduceIte, zero_add]
      apply Finset.sum_congr rfl
      intro u hu
      have hne : u ≠ globalSink O := (Finset.mem_erase.mp hu).1
      simp [hne]
  rw [← Finset.add_sum_erase _ _ (Finset.mem_univ (globalSink O))] at hsum
  linarith

private lemma p_transP_le {n : ℕ} (O : AUSO n) (v0 y : Cube n) :
    ∑ u : Cube n, visitProb O v0 u * transP O u y ≤ visitProb O v0 y := by
  have h := visitProb_bellman_right O v0 y
  have hnn : (0 : ℝ) ≤ if v0 = y then 1 else 0 := by split_ifs <;> norm_num
  linarith

private lemma p_transPow_le {n : ℕ} (O : AUSO n) (v0 : Cube n) :
    ∀ r y, ∑ x : Cube n, visitProb O v0 x * transPow O r x y ≤ visitProb O v0 y
  | 0, y => by
      simp only [transPow]
      rw [Finset.sum_eq_single y]
      · simp
      · intro x _ hxy; simp [hxy]
      · intro h; exact absurd (Finset.mem_univ _) h
  | r + 1, y => by
      calc ∑ x : Cube n, visitProb O v0 x * transPow O (r + 1) x y
          = ∑ x : Cube n, visitProb O v0 x * (∑ z : Cube n, transPow O r x z * transP O z y) := by
            apply Finset.sum_congr rfl
            intro x _; rw [transPow_succ_right]
        _ = ∑ z : Cube n, (∑ x : Cube n, visitProb O v0 x * transPow O r x z) * transP O z y := by
            simp_rw [Finset.mul_sum, Finset.sum_mul, mul_assoc]
            rw [Finset.sum_comm]
        _ ≤ ∑ z : Cube n, visitProb O v0 z * transP O z y := by
            apply Finset.sum_le_sum
            intro z _
            exact mul_le_mul_of_nonneg_right (p_transPow_le O v0 r z) (transP_nonneg O z y)
        _ ≤ visitProb O v0 y := p_transP_le O v0 y

/-! ### Absorbing walk, parity-split rank, and Halved-Budget Parity Telescoping -/

private noncomputable def transAbs {n : ℕ} (O : AUSO n) (u w : Cube n) : ℝ :=
  if u = globalSink O then (if w = globalSink O then 1 else 0) else transP O u w

private noncomputable def transAbsPow {n : ℕ} (O : AUSO n) : ℕ → Cube n → Cube n → ℝ
  | 0, u, w => if u = w then 1 else 0
  | r + 1, u, w => ∑ z : Cube n, transAbs O u z * transAbsPow O r z w

private lemma transAbs_nonneg {n : ℕ} (O : AUSO n) (u w : Cube n) :
    0 ≤ transAbs O u w := by
  unfold transAbs
  split_ifs
  · norm_num
  · norm_num
  · exact transP_nonneg O u w

private lemma sum_transAbs_eq_one {n : ℕ} (O : AUSO n) (u : Cube n) :
    ∑ w : Cube n, transAbs O u w = 1 := by
  unfold transAbs
  split_ifs with hu
  · rw [Finset.sum_eq_single (globalSink O)]
    · simp
    · intro w _ hw; simp [hw]
    · intro h; exact absurd (Finset.mem_univ _) h
  · exact sum_transP_eq_one O hu

private lemma transAbsPow_nonneg {n : ℕ} (O : AUSO n) :
    ∀ r u w, 0 ≤ transAbsPow O r u w
  | 0, u, w => by simp only [transAbsPow]; split_ifs <;> norm_num
  | r + 1, u, w =>
      Finset.sum_nonneg (fun z _ => mul_nonneg (transAbs_nonneg O u z) (transAbsPow_nonneg O r z w))

private lemma transAbsPow_succ_right {n : ℕ} (O : AUSO n) :
    ∀ r u w, transAbsPow O (r + 1) u w = ∑ z : Cube n, transAbsPow O r u z * transAbs O z w
  | 0, u, w => by
      simp only [transAbsPow]
      rw [Finset.sum_eq_single w, Finset.sum_eq_single u]
      · simp
      · intro z _ hzu; simp [hzu.symm]
      · intro h; exact absurd (Finset.mem_univ _) h
      · intro z _ hzw; simp [hzw]
      · intro h; exact absurd (Finset.mem_univ _) h
  | r + 1, u, w => by
      calc transAbsPow O (r + 2) u w
          = ∑ z : Cube n, transAbs O u z * transAbsPow O (r + 1) z w := rfl
        _ = ∑ z : Cube n, transAbs O u z * (∑ y : Cube n, transAbsPow O r z y * transAbs O y w) := by
            apply Finset.sum_congr rfl
            intro z _; rw [transAbsPow_succ_right O r z w]
        _ = ∑ y : Cube n, (∑ z : Cube n, transAbs O u z * transAbsPow O r z y) * transAbs O y w := by
            simp_rw [Finset.mul_sum, Finset.sum_mul, mul_assoc]
            rw [Finset.sum_comm]
        _ = ∑ y : Cube n, transAbsPow O (r + 1) u y * transAbs O y w := rfl

private lemma transAbsPow_eq_transPow_of_ne_sink {n : ℕ} (O : AUSO n) :
    ∀ r u w, w ≠ globalSink O → transAbsPow O r u w = transPow O r u w
  | 0, u, w, _ => rfl
  | r + 1, u, w, hw => by
      rw [transAbsPow_succ_right, transPow_succ_right]
      apply Finset.sum_congr rfl
      intro z _
      by_cases hz : z = globalSink O
      · subst hz
        simp [transAbs, transP_sink_left, hw]
      · rw [transAbsPow_eq_transPow_of_ne_sink O r u z hz]
        simp [transAbs, hz]

private noncomputable def phiParity {n : ℕ} (O : AUSO n) (c : Bool) (u : Cube n) : ℝ :=
  ((Finset.univ.filter (fun v : Cube n =>
      parity v = c ∧ (topoRank O v : ℕ) ≤ (topoRank O u : ℕ))).card : ℝ)

private lemma phiParity_add {n : ℕ} (O : AUSO n) (u : Cube n) :
    phiParity O false u + phiParity O true u = ((topoRank O u : ℕ) : ℝ) + 1 := by
  classical
  unfold phiParity
  have hdisj : Disjoint
      (Finset.univ.filter (fun v : Cube n => parity v = false ∧ (topoRank O v : ℕ) ≤ (topoRank O u : ℕ)))
      (Finset.univ.filter (fun v : Cube n => parity v = true ∧ (topoRank O v : ℕ) ≤ (topoRank O u : ℕ))) := by
    rw [Finset.disjoint_filter]
    intro v _ h1 h2; rw [h1.1] at h2; cases h2.1
  have hunion :
      Finset.univ.filter (fun v : Cube n => parity v = false ∧ (topoRank O v : ℕ) ≤ (topoRank O u : ℕ)) ∪
      Finset.univ.filter (fun v : Cube n => parity v = true ∧ (topoRank O v : ℕ) ≤ (topoRank O u : ℕ)) =
      Finset.univ.filter (fun v : Cube n => (topoRank O v : ℕ) ≤ (topoRank O u : ℕ)) := by
    ext v
    simp only [Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and]
    cases parity v <;> simp
  have hcard :
      (Finset.univ.filter (fun v : Cube n => (topoRank O v : ℕ) ≤ (topoRank O u : ℕ))).card =
      (Finset.range ((topoRank O u : ℕ) + 1)).card := by
    apply Finset.card_bij (fun v _ => (topoRank O v : ℕ))
    · intro v hv
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hv
      rw [Finset.mem_range]; omega
    · intro v1 _ v2 _ h
      exact (topoEquiv O).symm.injective (Fin.ext h)
    · intro k hk
      rw [Finset.mem_range] at hk
      have hklt : k < 2 ^ n := lt_of_lt_of_le hk (topoRank O u).isLt
      refine ⟨topoEquiv O ⟨k, hklt⟩, ?_, ?_⟩
      · rw [Finset.mem_filter]
        refine ⟨Finset.mem_univ _, ?_⟩
        change ((topoEquiv O).symm (topoEquiv O ⟨k, hklt⟩) : ℕ) ≤ (topoRank O u : ℕ)
        rw [Equiv.symm_apply_apply]
        exact Nat.le_of_lt_succ hk
      · simp [topoRank]
  have hnat :
      (Finset.univ.filter (fun v : Cube n => parity v = false ∧ (topoRank O v : ℕ) ≤ (topoRank O u : ℕ))).card +
      (Finset.univ.filter (fun v : Cube n => parity v = true ∧ (topoRank O v : ℕ) ≤ (topoRank O u : ℕ))).card =
      (topoRank O u : ℕ) + 1 := by
    rw [← Finset.card_union_of_disjoint hdisj, hunion, hcard, Finset.card_range]
  exact_mod_cast hnat

private lemma phiParity_mono {n : ℕ} (O : AUSO n) (c : Bool) {u w : Cube n}
    (h : (topoRank O u : ℕ) ≤ (topoRank O w : ℕ)) :
    phiParity O c u ≤ phiParity O c w := by
  unfold phiParity
  exact_mod_cast Finset.card_le_card (fun v hv => by
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hv ⊢
    exact ⟨hv.1, hv.2.trans h⟩)

private lemma phiParity_step_nonneg {n : ℕ} (O : AUSO n) (c : Bool) (y : Cube n) :
    0 ≤ ∑ w : Cube n, transP O y w * (phiParity O c w - phiParity O c y) := by
  apply Finset.sum_nonneg
  intro w _
  by_cases hp : transP O y w = 0
  · simp [hp]
  · apply mul_nonneg (transP_nonneg O y w)
    have hlt := (transP_ne_zero_rank_parity O hp).1
    linarith [phiParity_mono O c (le_of_lt hlt)]

private lemma one_step_telescope {n : ℕ} (O : AUSO n) (v0 : Cube n) (f : Cube n → ℝ) :
    ∑ u ∈ Finset.univ.erase (globalSink O),
      visitProb O v0 u * (∑ w : Cube n, transP O u w * (f w - f u)) =
    f (globalSink O) - f v0 := by
  have h1 : ∀ u ∈ Finset.univ.erase (globalSink O),
      visitProb O v0 u * (∑ w : Cube n, transP O u w * (f w - f u)) =
      (∑ w : Cube n, visitProb O v0 u * transP O u w * f w) - visitProb O v0 u * f u := by
    intro u hu
    have hne : u ≠ globalSink O := (Finset.mem_erase.mp hu).1
    have hsub : ∑ w : Cube n, transP O u w * (f w - f u) =
        (∑ w : Cube n, transP O u w * f w) - f u := by
      simp_rw [mul_sub]
      rw [Finset.sum_sub_distrib, ← Finset.sum_mul, sum_transP_eq_one O hne, one_mul]
    rw [hsub, mul_sub, Finset.mul_sum]
    congr 1
    apply Finset.sum_congr rfl
    intro w _; ring
  rw [Finset.sum_congr rfl h1, Finset.sum_sub_distrib]
  -- Extend first sum from erase (globalSink O) to univ since transP (globalSink O) w = 0
  have hext :
      ∑ u ∈ Finset.univ.erase (globalSink O), ∑ w : Cube n, visitProb O v0 u * transP O u w * f w =
      ∑ u : Cube n, ∑ w : Cube n, visitProb O v0 u * transP O u w * f w := by
    rw [← Finset.add_sum_erase _ _ (Finset.mem_univ (globalSink O))]
    simp [transP_sink_left]
  rw [hext, Finset.sum_comm]
  have hflow : ∀ w : Cube n,
      (∑ u : Cube n, visitProb O v0 u * transP O u w * f w) =
      (visitProb O v0 w - if v0 = w then 1 else 0) * f w := by
    intro w
    rw [← Finset.sum_mul]
    congr 1
    linarith [visitProb_bellman_right O v0 w]
  rw [Finset.sum_congr rfl (fun w _ => hflow w)]
  simp_rw [sub_mul]
  rw [Finset.sum_sub_distrib]
  have hind : ∑ w : Cube n, (if v0 = w then (1 : ℝ) else 0) * f w = f v0 := by
    rw [Finset.sum_eq_single v0]
    · simp
    · intro w _ hw; simp [hw.symm]
    · intro h; exact absurd (Finset.mem_univ _) h
  rw [hind, ← Finset.add_sum_erase _ _ (Finset.mem_univ (globalSink O)),
      visitProb_globalSink O v0, one_mul]
  ring

private lemma t_step_abs_expand {n : ℕ} (O : AUSO n) (f : Cube n → ℝ) :
    ∀ t x,
      ∑ w : Cube n, transAbsPow O t x w * (f w - f x) =
      ∑ r ∈ Finset.range t, ∑ y ∈ Finset.univ.erase (globalSink O),
        transPow O r x y * (∑ w : Cube n, transP O y w * (f w - f y))
  | 0, x => by
      simp only [transAbsPow, Finset.range_zero, Finset.sum_empty]
      rw [Finset.sum_eq_single x]
      · simp
      · intro w _ hw; simp [hw.symm]
      · intro h; exact absurd (Finset.mem_univ _) h
  | t + 1, x => by
      rw [Finset.sum_range_succ, ← t_step_abs_expand O f t x]
      have hstep :
          ∑ w : Cube n, transAbsPow O (t + 1) x w * (f w - f x) =
          (∑ y : Cube n, transAbsPow O t x y * (f y - f x)) +
          ∑ y : Cube n, transAbsPow O t x y * (∑ w : Cube n, transAbs O y w * (f w - f y)) := by
        calc ∑ w : Cube n, transAbsPow O (t + 1) x w * (f w - f x)
            = ∑ w : Cube n, (∑ y : Cube n, transAbsPow O t x y * transAbs O y w) * (f w - f x) := by
              apply Finset.sum_congr rfl; intro w _; rw [transAbsPow_succ_right]
          _ = ∑ y : Cube n, transAbsPow O t x y *
                (∑ w : Cube n, transAbs O y w * ((f y - f x) + (f w - f y))) := by
              simp_rw [Finset.sum_mul, Finset.mul_sum]
              rw [Finset.sum_comm]
              apply Finset.sum_congr rfl; intro y _
              apply Finset.sum_congr rfl; intro w _; ring
          _ = ∑ y : Cube n, (transAbsPow O t x y * (f y - f x) +
                transAbsPow O t x y * (∑ w : Cube n, transAbs O y w * (f w - f y))) := by
              apply Finset.sum_congr rfl; intro y _
              simp_rw [mul_add]
              rw [Finset.sum_add_distrib, ← Finset.sum_mul, sum_transAbs_eq_one O y, one_mul, mul_add]
          _ = _ := Finset.sum_add_distrib
      rw [hstep]
      congr 1
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ (globalSink O))]
      have hsink0 : ∑ w : Cube n, transAbs O (globalSink O) w * (f w - f (globalSink O)) = 0 := by
        rw [Finset.sum_eq_single (globalSink O)]
        · simp
        · intro w _ hw; simp [transAbs, hw]
        · intro h; exact absurd (Finset.mem_univ _) h
      rw [hsink0, mul_zero, zero_add]
      apply Finset.sum_congr rfl
      intro y hy
      have hne : y ≠ globalSink O := (Finset.mem_erase.mp hy).1
      rw [transAbsPow_eq_transPow_of_ne_sink O t x y hne]
      congr 1
      apply Finset.sum_congr rfl
      intro w _; simp [transAbs, hne]

/-- **Halved-Budget Parity Telescoping Theorem**: for every even horizon `2 * m`,
the visit-weighted expected same-parity rank jump is at most `m * (2^n - 1)` —
half of the standard `2 * m * (2^n - 1)` budget. -/
private lemma halved_parity_telescoping {n : ℕ} (O : AUSO n) (v0 : Cube n) (m : ℕ) :
    ∑ x ∈ Finset.univ.erase (globalSink O),
      visitProb O v0 x *
        (∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x)) ≤
    (m : ℝ) * ((2 ^ n : ℝ) - 1) := by
  let Δ : Bool → Cube n → ℝ := fun c y =>
    ∑ w : Cube n, transP O y w * (phiParity O c w - phiParity O c y)
  have hΔ_nn : ∀ c y, 0 ≤ Δ c y := fun c y => phiParity_step_nonneg O c y
  have hexp :
      ∑ x ∈ Finset.univ.erase (globalSink O),
        visitProb O v0 x *
          (∑ w : Cube n, transAbsPow O (2 * m) x w *
            (phiParity O (parity x) w - phiParity O (parity x) x)) =
      ∑ r ∈ Finset.range (2 * m),
        ∑ y ∈ Finset.univ.erase (globalSink O),
          (∑ x ∈ Finset.univ.erase (globalSink O), visitProb O v0 x * transPow O r x y) *
            Δ (if r % 2 = 0 then parity y else !(parity y)) y := by
    conv_lhs =>
      arg 2; ext x
      rw [t_step_abs_expand O (phiParity O (parity x)) (2 * m) x, Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro r _
    conv_lhs =>
      arg 2; ext x; rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro y _
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro x _
    by_cases hp : transPow O r x y = 0
    · simp [hp]
    · have hpar := (transPow_ne_zero_rank_parity O r x y hp).2
      have hpx : parity x = if r % 2 = 0 then parity y else !(parity y) := by
        rcases Nat.mod_two_eq_zero_or_one r with hm | hm
        · simp [hm] at hpar ⊢; exact hpar.symm
        · simp [hm] at hpar ⊢; rw [hpar, Bool.not_not]
      rw [hpx, mul_assoc]
  rw [hexp]
  -- Bound each r-term using (p P^r)(y) <= p(y)
  have hbound_r : ∀ r ∈ Finset.range (2 * m),
      ∑ y ∈ Finset.univ.erase (globalSink O),
        (∑ x ∈ Finset.univ.erase (globalSink O), visitProb O v0 x * transPow O r x y) *
          Δ (if r % 2 = 0 then parity y else !(parity y)) y ≤
      ∑ y ∈ Finset.univ.erase (globalSink O),
        visitProb O v0 y * Δ (if r % 2 = 0 then parity y else !(parity y)) y := by
    intro r _
    apply Finset.sum_le_sum
    intro y _
    apply mul_le_mul_of_nonneg_right _ (hΔ_nn _ y)
    calc ∑ x ∈ Finset.univ.erase (globalSink O), visitProb O v0 x * transPow O r x y
        ≤ ∑ x : Cube n, visitProb O v0 x * transPow O r x y :=
          Finset.sum_le_univ_sum_of_nonneg (fun x => mul_nonneg (visitProb_nonneg O v0 x) (transPow_nonneg O r x y))
      _ ≤ visitProb O v0 y := p_transPow_le O v0 r y
  refine (Finset.sum_le_sum hbound_r).trans ?_
  -- Pair consecutive steps (2j, 2j+1) for j ∈ range m!
  have hpair :
      ∑ r ∈ Finset.range (2 * m),
        ∑ y ∈ Finset.univ.erase (globalSink O),
          visitProb O v0 y * Δ (if r % 2 = 0 then parity y else !(parity y)) y =
      (m : ℝ) * ∑ y ∈ Finset.univ.erase (globalSink O),
          visitProb O v0 y * (Δ (parity y) y + Δ (!(parity y)) y) := by
    clear hexp hbound_r
    induction m with
    | zero => simp
    | succ k ih =>
      have h2k : 2 * (k + 1) = 2 * k + 2 := by omega
      rw [h2k, Finset.sum_range_succ, Finset.sum_range_succ, ih]
      have hev : (2 * k) % 2 = 0 := by omega
      have hod : (2 * k + 1) % 2 = 1 := by omega
      simp only [hev, hod, ↓reduceIte, one_ne_zero]
      push_cast
      rw [add_assoc, ← Finset.sum_add_distrib]
      have hcomb : ∀ y ∈ Finset.univ.erase (globalSink O),
          visitProb O v0 y * Δ (parity y) y + visitProb O v0 y * Δ (!(parity y)) y =
          visitProb O v0 y * (Δ (parity y) y + Δ (!(parity y)) y) :=
        fun y _ => (mul_add _ _ _).symm
      rw [Finset.sum_congr rfl hcomb]
      ring
  rw [hpair]
  -- Evaluate ∑ y ≠ s, p(y) * (Δ(parity y) y + Δ(!parity y) y) = topoRank(sink) - topoRank(v0) <= 2^n - 1
  have htot :
      ∑ y ∈ Finset.univ.erase (globalSink O),
        visitProb O v0 y * (Δ (parity y) y + Δ (!(parity y)) y) =
      ((topoRank O (globalSink O) : ℕ) : ℝ) - ((topoRank O v0 : ℕ) : ℝ) := by
    have hsum_eq : ∀ y ∈ Finset.univ.erase (globalSink O),
        Δ (parity y) y + Δ (!(parity y)) y =
        ∑ w : Cube n, transP O y w * (((topoRank O w : ℕ) : ℝ) - ((topoRank O y : ℕ) : ℝ)) := by
      intro y _
      dsimp only [Δ]
      rw [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro w _
      rw [← mul_add]
      congr 1
      have h1 := phiParity_add O w
      have h2 := phiParity_add O y
      cases parity y <;> simp <;> linarith
    rw [Finset.sum_congr rfl (fun y hy => by rw [hsum_eq y hy])]
    exact one_step_telescope O v0 (fun u => ((topoRank O u : ℕ) : ℝ))
  rw [htot, topoRank_globalSink]
  have h1 : (1 : ℕ) ≤ 2 ^ n := Nat.one_le_two_pow
  have hcast : ((2 ^ n - 1 : ℕ) : ℝ) = (2 ^ n : ℝ) - 1 := by
    rw [Nat.cast_sub h1]; push_cast; rfl
  rw [hcast]
  have hnn : (0 : ℝ) ≤ ((topoRank O v0 : ℕ) : ℝ) := Nat.cast_nonneg _
  have hm_nn : (0 : ℝ) ≤ (m : ℝ) := Nat.cast_nonneg _
  nlinarith

/-- Rank-counting lemma: if `S` is a finset of vertices of parity `c` all strictly
after `x` in topological order, then sorting `S` by `topoRank O` gives an enumeration
`ord : Fin S.card ≃ S` with `(j + 1 : ℝ) ≤ phiParity O c (ord j) - phiParity O c x`. -/
private lemma rank_counting_phiParity {n : ℕ} (O : AUSO n) (x : Cube n) (c : Bool)
    (S : Finset (Cube n))
    (hS : ∀ w ∈ S, parity w = c ∧ (topoRank O x : ℕ) < (topoRank O w : ℕ)) :
    ∃ ord : Fin S.card ≃ S, ∀ j : Fin S.card,
      ((j : ℕ) + 1 : ℝ) ≤ phiParity O c (ord j).1 - phiParity O c x := by
  classical
  let rk : Cube n → ℕ := fun v => (topoRank O v : ℕ)
  have hrk_inj : Function.Injective rk := fun u v h => (topoEquiv O).symm.injective (Fin.ext h)
  let T : Finset ℕ := S.image rk
  have hTcard : T.card = S.card := Finset.card_image_of_injective S hrk_inj
  let iso := T.orderIsoOfFin hTcard
  let toS : Fin S.card → S := fun j =>
    ⟨Classical.choose (Finset.mem_image.mp (iso j).2),
     (Classical.choose_spec (Finset.mem_image.mp (iso j).2)).1⟩
  have hspec : ∀ j : Fin S.card, rk (toS j).1 = (iso j).1 :=
    fun j => (Classical.choose_spec (Finset.mem_image.mp (iso j).2)).2
  have hbij : Function.Bijective toS := by
    constructor
    · intro a b hab
      have h1 : (iso a).1 = (iso b).1 := by
        rw [← hspec a, ← hspec b, congrArg Subtype.val hab]
      exact iso.injective (Subtype.ext h1)
    · rintro ⟨w, hw⟩
      have hwT : rk w ∈ T := Finset.mem_image_of_mem rk hw
      refine ⟨iso.symm ⟨rk w, hwT⟩, Subtype.ext ?_⟩
      apply hrk_inj
      rw [hspec]
      simp
  let ord : Fin S.card ≃ S := Equiv.ofBijective toS hbij
  refine ⟨ord, fun j => ?_⟩
  have hord_rk : ∀ i : Fin S.card, rk (ord i).1 = (iso i).1 := hspec
  -- Subset of {v | parity v = c ∧ rk x < rk v ≤ rk (ord j)} has size >= j + 1
  let A_x := Finset.univ.filter (fun v : Cube n => parity v = c ∧ rk v ≤ rk x)
  let A_w := Finset.univ.filter (fun v : Cube n => parity v = c ∧ rk v ≤ rk (ord j).1)
  let Diff := Finset.univ.filter (fun v : Cube n => parity v = c ∧ rk x < rk v ∧ rk v ≤ rk (ord j).1)
  have hdisj : Disjoint A_x Diff := by
    rw [Finset.disjoint_filter]; intro v _ h1 h2; omega
  have hunion : A_x ∪ Diff = A_w := by
    have hj_lt : rk x < rk (ord j).1 := (hS (ord j).1 (ord j).2).2
    ext v
    simp only [A_x, Diff, A_w, Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and]
    constructor
    · rintro (⟨h1, h2⟩ | ⟨h1, _, h3⟩)
      · exact ⟨h1, by omega⟩
      · exact ⟨h1, h3⟩
    · rintro ⟨h1, h2⟩
      by_cases hle : rk v ≤ rk x
      · exact Or.inl ⟨h1, hle⟩
      · exact Or.inr ⟨h1, by omega, h2⟩
  have hcard_eq : A_w.card = A_x.card + Diff.card := by
    rw [← hunion, Finset.card_union_of_disjoint hdisj]
  have hsub : (Finset.univ.filter (fun i : Fin S.card => i ≤ j)).image (fun i => (ord i).1) ⊆ Diff := by
    intro v hv
    obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hv
    have hij : i ≤ j := (Finset.mem_filter.mp hi).2
    have hiso : (iso i).1 ≤ (iso j).1 := iso.monotone hij
    have hmemS := hS (ord i).1 (ord i).2
    simp only [Diff, Finset.mem_filter, Finset.mem_univ, true_and]
    refine ⟨hmemS.1, hmemS.2, ?_⟩
    rw [hord_rk i, hord_rk j]
    exact hiso
  have himg_card :
      ((Finset.univ.filter (fun i : Fin S.card => i ≤ j)).image (fun i => (ord i).1)).card =
      (j : ℕ) + 1 := by
    rw [Finset.card_image_of_injective _ (fun a b h => ord.injective (Subtype.ext h))]
    have hfilt : (Finset.univ.filter (fun i : Fin S.card => i ≤ j)).card =
        (Finset.range ((j : ℕ) + 1)).card := by
      apply Finset.card_bij (fun (i : Fin S.card) _ => i.val)
      · intro i hi
        have hij : i ≤ j := (Finset.mem_filter.mp hi).2
        rw [Finset.mem_range]; exact Nat.lt_succ_of_le hij
      · intro a _ b _ h; exact Fin.ext h
      · intro k hk
        rw [Finset.mem_range] at hk
        refine ⟨⟨k, lt_of_lt_of_le hk j.isLt⟩, ?_, rfl⟩
        simp only [Finset.mem_filter, Finset.mem_univ, true_and]
        exact Nat.le_of_lt_succ hk
    rw [hfilt, Finset.card_range]
  have hle_diff : (j : ℕ) + 1 ≤ Diff.card := by
    rw [← himg_card]; exact Finset.card_le_card hsub
  have hphi : phiParity O c (ord j).1 - phiParity O c x = (Diff.card : ℝ) := by
    change (A_w.card : ℝ) - (A_x.card : ℝ) = (Diff.card : ℝ)
    rw [hcard_eq]; push_cast; ring
  rw [hphi]
  exact_mod_cast hle_diff

/-! ## Section 4: Pure Algebraic L² Bound, Shared Walk Space, and Regimes 2–3 (`t = 2, 4`) -/

private lemma step_max_sq_le_cube (x : ℝ) (hx : 0 ≤ x) :
    (max 0 (x - 1 / 2)) ^ 2 ≤ (x ^ 3 - (max 0 (x - 1)) ^ 3) / 3 := by
  by_cases h1 : x ≤ 1 / 2
  · have hm1 : max 0 (x - 1 / 2) = 0 := max_eq_left (by linarith)
    have hm2 : max 0 (x - 1) = 0 := max_eq_left (by linarith)
    rw [hm1, hm2]
    have hx3 : 0 ≤ x ^ 3 := pow_nonneg hx 3
    linarith
  · push Not at h1
    have hm1 : max 0 (x - 1 / 2) = x - 1 / 2 := max_eq_right (by linarith)
    rw [hm1]
    by_cases h2 : x ≤ 1
    · have hm2 : max 0 (x - 1) = 0 := max_eq_left (by linarith)
      rw [hm2]
      have hcube : x ^ 3 - 3 * (x - 1 / 2) ^ 2 = (x - 1) ^ 3 + 1 / 4 := by ring
      have hge : (-1 / 2 : ℝ) ^ 3 ≤ (x - 1) ^ 3 := by
        have ha : -1 / 2 ≤ x - 1 := by linarith
        nlinarith [sq_nonneg (x - 1)]
      nlinarith
    · push Not at h2
      have hm2 : max 0 (x - 1) = x - 1 := max_eq_right (by linarith)
      rw [hm2]
      nlinarith

private lemma sum_max_sq_le_cube_aux (a : ℝ) (ha : 0 ≤ a) :
    ∀ q : ℕ, ∑ j ∈ Finset.range q, (max 0 (a - ((j : ℝ) + 1 / 2))) ^ 2 ≤
      (a ^ 3 - (max 0 (a - (q : ℝ))) ^ 3) / 3
  | 0 => by simp [max_eq_right ha]
  | q + 1 => by
      rw [Finset.sum_range_succ]
      have ih := sum_max_sq_le_cube_aux a ha q
      set x : ℝ := max 0 (a - (q : ℝ))
      have hx : 0 ≤ x := le_max_left _ _
      have hstep := step_max_sq_le_cube x hx
      have heq1 : max 0 (x - 1 / 2) = max 0 (a - ((q : ℝ) + 1 / 2)) := by
        by_cases hq : a ≤ (q : ℝ)
        · have hx0 : x = 0 := max_eq_left (by linarith)
          rw [hx0, max_eq_left (by norm_num), max_eq_left (by linarith)]
        · push Not at hq
          have hx1 : x = a - (q : ℝ) := max_eq_right (by linarith)
          rw [hx1]; congr 1; ring
      have heq2 : max 0 (x - 1) = max 0 (a - ((q + 1 : ℕ) : ℝ)) := by
        push_cast
        by_cases hq : a ≤ (q : ℝ)
        · have hx0 : x = 0 := max_eq_left (by linarith)
          rw [hx0, max_eq_left (by norm_num), max_eq_left (by linarith)]
        · push Not at hq
          have hx1 : x = a - (q : ℝ) := max_eq_right (by linarith)
          rw [hx1]; congr 1; ring
      rw [heq1, heq2] at hstep
      linarith

private lemma sum_max_sq_le_cube_div_three (a : ℝ) (ha : 0 ≤ a) (q : ℕ) :
    ∑ j ∈ Finset.range q, (max 0 (a - ((j : ℝ) + 1 / 2))) ^ 2 ≤ a ^ 3 / 3 := by
  have h := sum_max_sq_le_cube_aux a ha q
  have hnn : 0 ≤ (max 0 (a - (q : ℝ))) ^ 3 := pow_nonneg (le_max_left _ _) 3
  linarith

/-- Integral-free pure-algebraic L² skipping bound:
for any nonnegative `r : Fin q → ℝ` with sum `M` and sum of squares `S2 > 0`,
`4 * M^3 / (9 * S2) + M / 2 ≤ ∑ j : Fin q, (j + 1) * r j`. -/
private lemma l2_jump_bound {q : ℕ} (r : Fin q → ℝ) (hr : ∀ j, 0 ≤ r j)
    (hS2 : 0 < ∑ j : Fin q, (r j) ^ 2) :
    let M := ∑ j : Fin q, r j
    let S2 := ∑ j : Fin q, (r j) ^ 2
    4 * M ^ 3 / (9 * S2) + M / 2 ≤ ∑ j : Fin q, ((j : ℕ) + 1 : ℝ) * r j := by
  intro M S2
  have hM : 0 ≤ M := Finset.sum_nonneg (fun j _ => hr j)
  set a : ℝ := 4 * M ^ 2 / (3 * S2)
  have ha : 0 ≤ a := by positivity
  let w : Fin q → ℝ := fun j => max 0 (a - (((j : ℕ) : ℝ) + 1 / 2))
  have hw_nn : ∀ j, 0 ≤ w j := fun j => le_max_left _ _
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin q)) w r
  have hw_sq : ∑ j : Fin q, (w j) ^ 2 ≤ a ^ 3 / 3 := by
    have hfin : ∑ j : Fin q, (w j) ^ 2 =
        ∑ j ∈ Finset.range q, (max 0 (a - ((j : ℝ) + 1 / 2))) ^ 2 := by
      rw [Fin.sum_univ_eq_sum_range (fun j => (max 0 (a - ((j : ℝ) + 1 / 2))) ^ 2)]
    rw [hfin]
    exact sum_max_sq_le_cube_div_three a ha q
  have hwr_sq : (∑ j : Fin q, w j * r j) ^ 2 ≤ (8 * M ^ 3 / (9 * S2)) ^ 2 := by
    calc (∑ j : Fin q, w j * r j) ^ 2
        ≤ (∑ j : Fin q, (w j) ^ 2) * S2 := hcs
      _ ≤ (a ^ 3 / 3) * S2 := mul_le_mul_of_nonneg_right hw_sq (le_of_lt hS2)
      _ = (8 * M ^ 3 / (9 * S2)) ^ 2 := by
          dsimp only [a]; field_simp; ring
  have hwr : ∑ j : Fin q, w j * r j ≤ 8 * M ^ 3 / (9 * S2) := by
    have hnn1 : 0 ≤ ∑ j : Fin q, w j * r j := Finset.sum_nonneg (fun j _ => mul_nonneg (hw_nn j) (hr j))
    have hnn2 : 0 ≤ 8 * M ^ 3 / (9 * S2) := by positivity
    nlinarith
  have hlin : a * M - ∑ j : Fin q, (((j : ℕ) : ℝ) + 1 / 2) * r j ≤ ∑ j : Fin q, w j * r j := by
    have h1 : a * M - ∑ j : Fin q, (((j : ℕ) : ℝ) + 1 / 2) * r j =
        ∑ j : Fin q, (a - (((j : ℕ) : ℝ) + 1 / 2)) * r j := by
      dsimp only [M]
      rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl; intro j _; ring
    rw [h1]
    apply Finset.sum_le_sum
    intro j _
    exact mul_le_mul_of_nonneg_right (le_max_right _ _) (hr j)
  have hhalf : ∑ j : Fin q, ((j : ℕ) + 1 : ℝ) * r j =
      (∑ j : Fin q, (((j : ℕ) : ℝ) + 1 / 2) * r j) + M / 2 := by
    dsimp only [M]
    rw [Finset.sum_div, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl; intro j _; ring
  have hident : a * M - 8 * M ^ 3 / (9 * S2) = 4 * M ^ 3 / (9 * S2) := by
    dsimp only [a]; field_simp; ring
  linarith

private lemma l2_amgm_bound {M S2 nu gam d : ℝ}
    (hM : 0 ≤ M) (hS2 : 0 < S2) (hnu : 0 ≤ nu) (hgam : 0 ≤ gam) (hd : 0 < d) :
    (4 / 3 : ℝ) * Real.sqrt (nu * gam * d) * (M * Real.sqrt M) ≤
      nu * (4 * M ^ 3 / (9 * S2)) + gam * (d * S2) := by
  have h1 : 0 ≤ nu * (4 * M ^ 3 / (9 * S2)) := by positivity
  have h2 : 0 ≤ gam * (d * S2) := by positivity
  have hprod :
      (nu * (4 * M ^ 3 / (9 * S2))) * (gam * (d * S2)) =
      ((2 / 3 : ℝ) * Real.sqrt (nu * gam * d) * (M * Real.sqrt M)) ^ 2 := by
    have hsq1 : Real.sqrt (nu * gam * d) ^ 2 = nu * gam * d := Real.sq_sqrt (by positivity)
    have hsq2 : Real.sqrt M ^ 2 = M := Real.sq_sqrt hM
    have hS2ne : S2 ≠ 0 := ne_of_gt hS2
    field_simp
    rw [hsq1, hsq2]
    ring
  have ham : 2 * ((2 / 3 : ℝ) * Real.sqrt (nu * gam * d) * (M * Real.sqrt M)) ≤
      nu * (4 * M ^ 3 / (9 * S2)) + gam * (d * S2) := by
    have hsq_nn : 0 ≤ (Real.sqrt (nu * (4 * M ^ 3 / (9 * S2))) -
        Real.sqrt (gam * (d * S2))) ^ 2 := sq_nonneg _
    have hmul : Real.sqrt (nu * (4 * M ^ 3 / (9 * S2))) * Real.sqrt (gam * (d * S2)) =
        (2 / 3 : ℝ) * Real.sqrt (nu * gam * d) * (M * Real.sqrt M) := by
      rw [← Real.sqrt_mul h1, hprod, Real.sqrt_sq (by positivity)]
    nlinarith [Real.sq_sqrt h1, Real.sq_sqrt h2]
  linarith

private lemma cubic_zero_sqrt_le {a b u : ℝ} (ha : 0 ≤ a) (hb : 0 < b) (hu : 0 ≤ u) :
    a * u ^ 2 - b * u ^ 3 ≤ 4 * a ^ 3 / (27 * b ^ 2) := by
  have h : 0 ≤ (3 * b * u - 2 * a) ^ 2 * (3 * b * u + a) := by positivity
  rw [le_div_iff₀ (by positivity)]
  nlinarith

private lemma amgm_three {a b c : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    a * b * c ≤ (a ^ 3 + b ^ 3 + c ^ 3) / 3 := by
  have h1 : a ^ 3 + b ^ 3 + c ^ 3 - 3 * a * b * c =
      (a + b + c) * ((a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2) / 2 := by ring
  have h2 : 0 ≤ (a + b + c) * ((a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2) / 2 := by positivity
  linarith

/-! ### Shared Walk Space (`walkPos`, `walkProb`, `hitProb`, factorial path count) -/

private def walkPos {n : ℕ} (x : Cube n) : ∀ {t : ℕ}, (Fin t → Fin n) → ℕ → Cube n
  | 0, _, _ => x
  | _ + 1, _, 0 => x
  | _ + 1, σ, s + 1 => walkPos (flipAt x (σ 0)) (Fin.tail σ) s

private lemma walkPos_zero {n t : ℕ} (x : Cube n) (σ : Fin t → Fin n) :
    walkPos x σ 0 = x := by
  cases t <;> rfl

private lemma walkPos_parity {n : ℕ} :
    ∀ {t : ℕ} (x : Cube n) (σ : Fin t → Fin n) (s : ℕ), s ≤ t →
      parity (walkPos x σ s) = if s % 2 = 0 then parity x else !(parity x)
  | 0, x, σ, s, hs => by
      have : s = 0 := by omega
      subst this; simp [walkPos]
  | t + 1, x, σ, 0, _ => by simp [walkPos]
  | t + 1, x, σ, s + 1, hs => by
      simp only [walkPos]
      rw [walkPos_parity (flipAt x (σ 0)) (Fin.tail σ) s (by omega), parity_flipAt]
      rcases Nat.mod_two_eq_zero_or_one s with hm | hm <;> simp [Nat.add_mod, hm]

private noncomputable def walkProb {n : ℕ} (O : AUSO n) (x : Cube n) :
    ∀ {t : ℕ}, (Fin t → Fin n) → ℝ
  | 0, _ => 1
  | _ + 1, σ =>
      (if σ 0 ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
        walkProb O (flipAt x (σ 0)) (Fin.tail σ)

private lemma walkProb_nonneg {n : ℕ} (O : AUSO n) :
    ∀ {t : ℕ} (x : Cube n) (σ : Fin t → Fin n), 0 ≤ walkProb O x σ
  | 0, _, _ => by simp [walkProb]
  | t + 1, x, σ => by
      unfold walkProb
      apply mul_nonneg
      · split_ifs <;> positivity
      · exact walkProb_nonneg O (flipAt x (σ 0)) (Fin.tail σ)

private lemma walkProb_ne_zero_step {n : ℕ} (O : AUSO n) :
    ∀ {t : ℕ} (x : Cube n) (σ : Fin t → Fin n), walkProb O x σ ≠ 0 →
      ∀ (s : Fin t), σ s ∈ outIdx O (walkPos x σ s.1)
  | 0, _, _, _, s => Fin.elim0 s
  | t + 1, x, σ, hne, s => by
      unfold walkProb at hne
      have h1 := left_ne_zero_of_mul hne
      have h2 := right_ne_zero_of_mul hne
      have h0 : σ 0 ∈ outIdx O x := by by_contra hm; simp [hm] at h1
      refine Fin.cases ?_ ?_ s
      · simpa [walkPos] using h0
      · intro j
        simpa [walkPos, Fin.tail] using walkProb_ne_zero_step O (flipAt x (σ 0)) (Fin.tail σ) h2 j

private lemma walkProb_ne_zero_rank_mono {n : ℕ} (O : AUSO n) :
    ∀ {t : ℕ} (x : Cube n) (σ : Fin t → Fin n), walkProb O x σ ≠ 0 →
      ∀ s r, s < r → r ≤ t → (topoRank O (walkPos x σ s) : ℕ) < (topoRank O (walkPos x σ r) : ℕ)
  | 0, _, _, _, s, r, hsr, hrt => by omega
  | t + 1, x, σ, hne, s, r, hsr, hrt => by
      have hstep := walkProb_ne_zero_step O x σ hne
      have h2 := right_ne_zero_of_mul (by unfold walkProb at hne; exact hne)
      cases s with
      | zero =>
        cases r with
        | zero => omega
        | succ r' =>
          have h0 : (topoRank O x : ℕ) < (topoRank O (flipAt x (σ 0)) : ℕ) :=
            topoRank_lt_of_orient O ((mem_outIdx_iff O x (σ 0)).mp (hstep 0))
          simp only [walkPos]
          cases r' with
          | zero => simpa [walkPos_zero] using h0
          | succ r'' =>
            have htail := walkProb_ne_zero_rank_mono O (flipAt x (σ 0)) (Fin.tail σ) h2
              0 (r'' + 1) (by omega) (by omega)
            rw [walkPos_zero] at htail
            exact h0.trans htail
      | succ s' =>
        cases r with
        | zero => omega
        | succ r' =>
          simp only [walkPos]
          exact walkProb_ne_zero_rank_mono O (flipAt x (σ 0)) (Fin.tail σ) h2
            s' r' (by omega) (by omega)

private lemma walkProb_ne_zero_ne_succ {n : ℕ} (O : AUSO n) {t : ℕ} {x : Cube n}
    {σ : Fin t → Fin n} (hne : walkProb O x σ ≠ 0) {s : ℕ} (hs : s + 1 < t) :
    σ ⟨s + 1, hs⟩ ≠ σ ⟨s, by omega⟩ := by
  have hstep := walkProb_ne_zero_step O x σ hne
  have h1 : O.orient (walkPos x σ s) (σ ⟨s, by omega⟩) = true :=
    (mem_outIdx_iff O _ _).mp (hstep ⟨s, by omega⟩)
  have h2 : O.orient (walkPos x σ (s + 1)) (σ ⟨s + 1, hs⟩) = true :=
    (mem_outIdx_iff O _ _).mp (hstep ⟨s + 1, hs⟩)
  have hpos_step : walkPos x σ (s + 1) = flipAt (walkPos x σ s) (σ ⟨s, by omega⟩) := by
    clear h1 h2 hstep hne
    induction t generalizing x s with
    | zero => omega
    | succ t' ih =>
      cases s with
      | zero => simp [walkPos, walkPos_zero]
      | succ s' =>
        simp only [walkPos]
        exact ih (x := flipAt x (σ 0)) (σ := Fin.tail σ) (by omega)
  intro heq
  rw [heq, hpos_step, O.consistent, h1] at h2
  cases h2

private lemma consEquiv_pair {n t : ℕ} (i : Fin n) (τ : Fin t → Fin n) :
    Fin.consEquiv (fun _ : Fin (t + 1) => Fin n) (i, τ) = Fin.cons i τ := by
  funext k; simp [Fin.consEquiv_apply]

private lemma sum_walkProb_mul {n : ℕ} (O : AUSO n) :
    ∀ {t : ℕ} (x : Cube n) (f : Cube n → ℝ),
      ∑ σ : Fin t → Fin n, walkProb O x σ * f (walkPos x σ t) =
      ∑ w : Cube n, transPow O t x w * f w
  | 0, x, f => by
      simp only [walkProb, walkPos, one_mul, transPow]
      rw [Fintype.sum_unique, Finset.sum_eq_single x]
      · simp
      · intro w _ hwx; simp [hwx.symm]
      · intro h; exact absurd (Finset.mem_univ _) h
  | t + 1, x, f => by
      have hsplit :
          ∑ σ : Fin (t + 1) → Fin n, walkProb O x σ * f (walkPos x σ (t + 1)) =
          ∑ i : Fin n,
            (if i ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
            ∑ τ : Fin t → Fin n, walkProb O (flipAt x i) τ * f (walkPos (flipAt x i) τ t) := by
        rw [← (Fin.consEquiv (fun _ : Fin (t + 1) => Fin n)).sum_comp]
        rw [Fintype.sum_prod_type]
        apply Finset.sum_congr rfl
        intro i _
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro τ _
        simp only [consEquiv_pair, walkProb, walkPos, Fin.cons_zero, Fin.tail_cons]
        ring
      rw [hsplit]
      have hih : ∀ i : Fin n,
          ∑ τ : Fin t → Fin n, walkProb O (flipAt x i) τ * f (walkPos (flipAt x i) τ t) =
          ∑ w : Cube n, transPow O t (flipAt x i) w * f w :=
        fun i => sum_walkProb_mul O (flipAt x i) f
      simp_rw [hih]
      have hmain :
          ∑ i : Fin n, (if i ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
            (∑ w : Cube n, transPow O t (flipAt x i) w * f w) =
          ∑ z : Cube n, transP O x z * (∑ w : Cube n, transPow O t z w * f w) := by
        rw [sum_transP_mul O x (fun z => ∑ w : Cube n, transPow O t z w * f w)]
        have h1 : ∀ i : Fin n,
            (if i ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
              (∑ w : Cube n, transPow O t (flipAt x i) w * f w) =
            if i ∈ outIdx O x then
              (1 : ℝ) / ((outIdx O x).card : ℝ) * (∑ w : Cube n, transPow O t (flipAt x i) w * f w)
            else 0 := fun i => by split_ifs <;> ring
        rw [Finset.sum_congr rfl (fun i _ => h1 i), Finset.sum_ite_mem, Finset.univ_inter,
            ← Finset.mul_sum]
        ring
      rw [hmain]
      simp_rw [Finset.mul_sum, ← mul_assoc]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro w _
      rw [← Finset.sum_mul]
      rfl

/-- Number of injective `L`-step coordinate tuples taking `x` to `w` is at most `L!`. -/
private lemma walkPos_apply_inj {n : ℕ} :
    ∀ {L : ℕ} (x : Cube n) (τ : Fin L → Fin n), Function.Injective τ →
      ∀ j : Fin n, walkPos x τ L j = if j ∈ Finset.univ.image τ then !(x j) else x j
  | 0, x, τ, _, j => by simp [walkPos]
  | L + 1, x, τ, hinj, j => by
      simp only [walkPos]
      have htail_inj : Function.Injective (Fin.tail τ) :=
        fun a b h => Fin.succ_injective _ (hinj h)
      rw [walkPos_apply_inj (flipAt x (τ 0)) (Fin.tail τ) htail_inj j]
      have hnotmem : τ 0 ∉ Finset.univ.image (Fin.tail τ) := by
        intro hm
        obtain ⟨a, _, ha⟩ := Finset.mem_image.mp hm
        have := hinj ha
        exact Fin.succ_ne_zero a this
      have himg : Finset.univ.image τ = insert (τ 0) (Finset.univ.image (Fin.tail τ)) := by
        ext k
        simp only [Finset.mem_image, Finset.mem_univ, true_and, Finset.mem_insert]
        constructor
        · rintro ⟨a, rfl⟩
          refine Fin.cases (Or.inl rfl) (fun b => Or.inr ⟨b, rfl⟩) a
        · rintro (rfl | ⟨b, rfl⟩)
          · exact ⟨0, rfl⟩
          · exact ⟨b.succ, rfl⟩
      simp only [himg, Finset.mem_insert]
      by_cases hj : j = τ 0
      · subst hj
        simp [hnotmem, flipAt_self]
      · simp [hj, flipAt_ne_coord x hj]

private lemma card_inj_walks_le_factorial {n L : ℕ} (x w : Cube n) :
    (Finset.univ.filter (fun τ : Fin L → Fin n =>
      Function.Injective τ ∧ walkPos x τ L = w)).card ≤ L.factorial := by
  classical
  let D : Finset (Fin n) := Finset.univ.filter (fun j : Fin n => x j ≠ w j)
  let F := Finset.univ.filter (fun τ : Fin L → Fin n =>
    Function.Injective τ ∧ walkPos x τ L = w)
  change F.card ≤ L.factorial
  by_cases hD : D.card = L
  · have hmem : ∀ τ ∈ F, ∀ a : Fin L, τ a ∈ D := by
      intro τ hτ a
      obtain ⟨hinj, hpos⟩ := (Finset.mem_filter.mp hτ).2
      simp only [D, Finset.mem_filter, Finset.mem_univ, true_and]
      have hja := walkPos_apply_inj x τ hinj (τ a)
      rw [hpos] at hja
      have hm : τ a ∈ Finset.univ.image τ := Finset.mem_image_of_mem τ (Finset.mem_univ a)
      simp only [hm, ↓reduceIte] at hja
      intro heq; rw [hja] at heq; cases x (τ a) <;> simp at heq
    let toEquiv : ∀ τ ∈ F, Fin L ≃ D := fun τ hτ => by
      have hinj := (Finset.mem_filter.mp hτ).2.1
      let f : Fin L → D := fun a => ⟨τ a, hmem τ hτ a⟩
      have hfinj : Function.Injective f := fun a b h => hinj (congrArg Subtype.val h)
      have hcard_eq : Fintype.card (Fin L) = Fintype.card D := by
        simp [Fintype.card_coe, hD]
      exact Equiv.ofBijective f ((Fintype.bijective_iff_injective_and_card f).mpr ⟨hfinj, hcard_eq⟩)
    have hle : F.card ≤ Fintype.card (Fin L ≃ D) := by
      rw [← Finset.card_univ]
      apply Finset.card_le_card_of_injOn (fun τ =>
        if hτ : τ ∈ F then toEquiv τ hτ else
          (Fintype.equivOfCardEq (by simp [Fintype.card_coe, hD])))
      · intro _ _; exact Finset.mem_univ _
      · intro τ1 h1 τ2 h2 heq
        dsimp only at heq
        have h1' : τ1 ∈ F := Finset.mem_coe.mp h1
        have h2' : τ2 ∈ F := Finset.mem_coe.mp h2
        rw [dif_pos h1', dif_pos h2'] at heq
        funext a
        exact congrArg Subtype.val (Equiv.congr_fun heq a)
    calc F.card ≤ Fintype.card (Fin L ≃ D) := hle
      _ = L.factorial := by
          have eD : D ≃ Fin L := Fintype.equivFinOfCardEq (by simp [Fintype.card_coe, hD])
          rw [Fintype.card_congr (Equiv.equivCongr (Equiv.refl (Fin L)) eD),
              Fintype.card_perm, Fintype.card_fin]
  · have hemp : F = ∅ := by
      rw [Finset.eq_empty_iff_forall_notMem]
      intro τ hτ
      obtain ⟨hinj, hpos⟩ := (Finset.mem_filter.mp hτ).2
      have hDeq : D = Finset.univ.image τ := by
        ext j
        simp only [D, Finset.mem_filter, Finset.mem_univ, true_and]
        have hj := walkPos_apply_inj x τ hinj j
        rw [hpos] at hj
        by_cases hm : j ∈ Finset.univ.image τ
        · simp only [hm, ↓reduceIte] at hj
          rw [hj]; cases x j <;> simp [hm]
        · simp only [hm, ↓reduceIte] at hj
          simp [hm, hj]
      have hcard : D.card = L := by
        rw [hDeq, Finset.card_image_of_injective _ hinj, Finset.card_univ, Fintype.card_fin]
      exact hD hcard
    rw [hemp]; simp

/-! ### Good walks, early-hit budget, and master L² bound -/

private def stayGood {n : ℕ} (O : AUSO n) (k : ℕ) (x : Cube n) :
    ∀ {t : ℕ}, (Fin t → Fin n) → Prop
  | 0, _ => True
  | 1, _ => True
  | _ + 2, σ => k ≤ (outIdx O (flipAt x (σ 0))).card ∧
      stayGood O k (flipAt x (σ 0)) (Fin.tail σ)

private instance instDecidableStayGood {n : ℕ} (O : AUSO n) (k : ℕ) :
    ∀ {t : ℕ} (x : Cube n) (σ : Fin t → Fin n), Decidable (stayGood O k x σ)
  | 0, _, _ => isTrue trivial
  | 1, _, _ => isTrue trivial
  | _ + 2, x, σ => by
      dsimp only [stayGood]
      haveI := instDecidableStayGood O k (flipAt x (σ 0)) (Fin.tail σ)
      exact instDecidableAnd

private lemma stayGood_iff_forall {n : ℕ} (O : AUSO n) (k : ℕ) :
    ∀ {t : ℕ} (x : Cube n) (σ : Fin t → Fin n),
      stayGood O k x σ ↔ ∀ s : ℕ, 1 ≤ s → s < t → k ≤ (outIdx O (walkPos x σ s)).card
  | 0, x, σ => by simp [stayGood]
  | 1, x, σ => by
      simp only [stayGood, true_iff]
      intro s h1 h2; omega
  | t + 2, x, σ => by
      simp only [stayGood, stayGood_iff_forall O k (flipAt x (σ 0)) (Fin.tail σ)]
      constructor
      · rintro ⟨h1, hrest⟩ s hs1 hst
        cases s with
        | zero => omega
        | succ s' =>
          cases s' with
          | zero => simpa [walkPos, walkPos_zero] using h1
          | succ s'' =>
            simpa [walkPos] using hrest (s'' + 1) (by omega) (by omega)
      · intro hall
        refine ⟨?_, ?_⟩
        · simpa [walkPos, walkPos_zero] using hall 1 (by omega) (by omega)
        · intro s hs1 hst
          simpa [walkPos] using hall (s + 1) (by omega) (by omega)

private noncomputable def goodProb {n : ℕ} (O : AUSO n) (k : ℕ) {t : ℕ}
    (x : Cube n) (σ : Fin t → Fin n) : ℝ :=
  if stayGood O k x σ then walkProb O x σ else 0

private lemma goodProb_nonneg {n t : ℕ} (O : AUSO n) (k : ℕ) (x : Cube n) (σ : Fin t → Fin n) :
    0 ≤ goodProb O k x σ := by
  unfold goodProb; split_ifs
  · exact walkProb_nonneg O x σ
  · exact le_rfl

private lemma goodProb_le_walkProb {n t : ℕ} (O : AUSO n) (k : ℕ) (x : Cube n)
    (σ : Fin t → Fin n) : goodProb O k x σ ≤ walkProb O x σ := by
  unfold goodProb; split_ifs
  · exact le_rfl
  · exact walkProb_nonneg O x σ

private noncomputable def hitProb {n : ℕ} (O : AUSO n) (k t : ℕ) (x : Cube n) : ℝ :=
  1 - ∑ σ : Fin t → Fin n, goodProb O k x σ

private lemma sum_goodProb_le_one {n t : ℕ} (O : AUSO n) (k : ℕ) (x : Cube n) :
    ∑ σ : Fin t → Fin n, goodProb O k x σ ≤ 1 := by
  calc ∑ σ : Fin t → Fin n, goodProb O k x σ
      ≤ ∑ σ : Fin t → Fin n, walkProb O x σ * 1 := by
        apply Finset.sum_le_sum
        intro σ _; rw [mul_one]; exact goodProb_le_walkProb O k x σ
    _ = ∑ w : Cube n, transPow O t x w * 1 := sum_walkProb_mul O x (fun _ => 1)
    _ ≤ 1 := by
        simp only [mul_one]
        induction t generalizing x with
        | zero =>
          simp only [transPow]
          rw [Finset.sum_eq_single x]
          · simp
          · intro w _ hwx; simp [hwx.symm]
          · intro h; exact absurd (Finset.mem_univ _) h
        | succ r ih =>
          calc ∑ w : Cube n, transPow O (r + 1) x w
              = ∑ z : Cube n, transP O x z * ∑ w : Cube n, transPow O r z w := by
                simp only [transPow]
                rw [Finset.sum_comm]
                apply Finset.sum_congr rfl; intro z _; rw [Finset.mul_sum]
            _ ≤ ∑ z : Cube n, transP O x z * 1 := by
                apply Finset.sum_le_sum
                intro z _; exact mul_le_mul_of_nonneg_left (ih z) (transP_nonneg O x z)
            _ = ∑ z : Cube n, transP O x z := by simp
            _ ≤ 1 := sum_transP_le_one O x

private lemma hitProb_nonneg {n t : ℕ} (O : AUSO n) (k : ℕ) (x : Cube n) :
    0 ≤ hitProb O k t x := by
  unfold hitProb; linarith [sum_goodProb_le_one O k x (t := t)]

private lemma hitProb_le_one {n t : ℕ} (O : AUSO n) (k : ℕ) (x : Cube n) :
    hitProb O k t x ≤ 1 := by
  unfold hitProb
  have hnn : 0 ≤ ∑ σ : Fin t → Fin n, goodProb O k x σ :=
    Finset.sum_nonneg (fun σ _ => goodProb_nonneg O k x σ)
  linarith

private lemma hitProb_le_bad_sum {n : ℕ} (O : AUSO n) {k : ℕ} (hk : 1 ≤ k) :
    ∀ t x, k ≤ (outIdx O x).card →
      hitProb O k t x ≤
        ∑ s ∈ Finset.Ico 1 t,
          ∑ b ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card < k),
            transPow O s x b
  | 0, x, _ => by simp [hitProb, goodProb, walkProb, stayGood]
  | 1, x, hx => by
      simp only [Finset.Ico_self, Finset.sum_empty]
      unfold hitProb
      have h1 : ∑ σ : Fin 1 → Fin n, goodProb O k x σ = 1 := by
        have hg : ∀ σ : Fin 1 → Fin n, goodProb O k x σ = walkProb O x σ * 1 := by
          intro σ; simp [goodProb, stayGood]
        rw [Finset.sum_congr rfl (fun σ _ => hg σ), sum_walkProb_mul O x (fun _ => 1)]
        simp only [mul_one, transPow]
        have hsum1 : ∀ z : Cube n, ∑ w : Cube n, transP O x z * (if z = w then 1 else 0) =
            transP O x z := by
          intro z
          rw [Finset.sum_eq_single z]
          · simp
          · intro w _ hwz; simp [hwz.symm]
          · intro h; exact absurd (Finset.mem_univ _) h
        rw [Finset.sum_comm, Finset.sum_congr rfl (fun z _ => hsum1 z)]
        exact sum_transP_eq_one O (fun hs => by
          have := (card_outIdx_eq_zero_iff O x).mpr hs; omega)
      linarith
  | t + 2, x, hx => by
      have hx_ne : x ≠ globalSink O := fun hs => by
        have := (card_outIdx_eq_zero_iff O x).mpr hs; omega
      -- Expand ∑ σ : Fin (t+2) → Fin n, goodProb O k x σ via Fin.consEquiv
      have hsplit :
          ∑ σ : Fin (t + 2) → Fin n, goodProb O k x σ =
          ∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
            transP O x w * (∑ τ : Fin (t + 1) → Fin n, goodProb O k w τ) := by
        rw [← (Fin.consEquiv (fun _ : Fin (t + 2) => Fin n)).sum_comp, Fintype.sum_prod_type]
        have hstep1 : ∀ i : Fin n,
            ∑ τ : Fin (t + 1) → Fin n, goodProb O k x (Fin.cons i τ) =
            (if i ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
              (if k ≤ (outIdx O (flipAt x i)).card then
                ∑ τ : Fin (t + 1) → Fin n, goodProb O k (flipAt x i) τ else 0) := by
          intro i
          by_cases hgood : k ≤ (outIdx O (flipAt x i)).card
          · simp only [hgood, ↓reduceIte, Finset.mul_sum]
            apply Finset.sum_congr rfl
            intro τ _
            simp only [goodProb, stayGood, walkProb, Fin.cons_zero, Fin.tail_cons, hgood, true_and]
            split_ifs <;> ring
          · simp only [hgood, ↓reduceIte, mul_zero]
            apply Finset.sum_eq_zero
            intro τ _
            simp [goodProb, stayGood, Fin.cons_zero, hgood]
        simp only [consEquiv_pair]
        rw [Finset.sum_congr rfl (fun i _ => hstep1 i)]
        have hfilt_sum :
            ∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
              transP O x w * (∑ τ : Fin (t + 1) → Fin n, goodProb O k w τ) =
            ∑ w : Cube n, transP O x w *
              (if k ≤ (outIdx O w).card then ∑ τ : Fin (t + 1) → Fin n, goodProb O k w τ else 0) := by
          rw [Finset.sum_filter]
          apply Finset.sum_congr rfl; intro w _; split_ifs <;> ring
        rw [hfilt_sum, sum_transP_mul]
        have h2 : ∀ i : Fin n,
            (if i ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
              (if k ≤ (outIdx O (flipAt x i)).card then
                ∑ τ : Fin (t + 1) → Fin n, goodProb O k (flipAt x i) τ else 0) =
            if i ∈ outIdx O x then
              (1 : ℝ) / ((outIdx O x).card : ℝ) *
                (if k ≤ (outIdx O (flipAt x i)).card then
                  ∑ τ : Fin (t + 1) → Fin n, goodProb O k (flipAt x i) τ else 0)
            else 0 := fun i => by split_ifs <;> ring
        rw [Finset.sum_congr rfl (fun i _ => h2 i), Finset.sum_ite_mem, Finset.univ_inter,
            ← Finset.mul_sum]
        ring
      -- Now hitProb O k (t+2) x = ∑_{b bad} transP O x b + ∑_{w good} transP O x w * hitProb O k (t+1) w!
      have hdecomp :
          hitProb O k (t + 2) x =
          (∑ b ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card < k), transP O x b) +
          (∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
            transP O x w * hitProb O k (t + 1) w) := by
        unfold hitProb
        rw [hsplit]
        have h1 : (1 : ℝ) =
            (∑ b ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card < k), transP O x b) +
            (∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card), transP O x w) := by
          rw [← sum_transP_eq_one O hx_ne, ← Finset.sum_filter_add_sum_filter_not _ (fun v => (outIdx O v).card < k)]
          congr 2; ext v; simp [not_lt]
        have h2 :
            (∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
              transP O x w * (1 - ∑ τ : Fin (t + 1) → Fin n, goodProb O k w τ)) =
            (∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card), transP O x w) -
            (∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
              transP O x w * (∑ τ : Fin (t + 1) → Fin n, goodProb O k w τ)) := by
          simp_rw [mul_sub, mul_one]; rw [Finset.sum_sub_distrib]
        linarith
      rw [hdecomp]
      -- Split Ico 1 (t + 2) into s = 1 and s ∈ Ico 2 (t + 2)
      have hIco : Finset.Ico 1 (t + 2) = insert 1 (Finset.Ico 2 (t + 2)) := by
        ext s; simp only [Finset.mem_Ico, Finset.mem_insert]; omega
      rw [hIco, Finset.sum_insert (by simp)]
      have htrans1 : ∀ b : Cube n, transPow O 1 x b = transP O x b := by
        intro b; simp only [transPow]
        rw [Finset.sum_eq_single b]
        · simp
        · intro z _ hzb; simp [hzb]
        · intro h; exact absurd (Finset.mem_univ _) h
      simp_rw [htrans1]
      gcongr
      -- Apply IH on each good w
      have hih_w :
          ∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
            transP O x w * hitProb O k (t + 1) w ≤
          ∑ w : Cube n, transP O x w *
            (∑ s ∈ Finset.Ico 1 (t + 1),
              ∑ b ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card < k),
                transPow O s w b) := by
        calc ∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
              transP O x w * hitProb O k (t + 1) w
            ≤ ∑ w ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
                transP O x w * (∑ s ∈ Finset.Ico 1 (t + 1),
                  ∑ b ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card < k),
                    transPow O s w b) := by
              apply Finset.sum_le_sum
              intro w hw
              exact mul_le_mul_of_nonneg_left
                (hitProb_le_bad_sum O hk (t + 1) w (Finset.mem_filter.mp hw).2)
                (transP_nonneg O x w)
          _ ≤ ∑ w : Cube n, transP O x w * (∑ s ∈ Finset.Ico 1 (t + 1),
                  ∑ b ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card < k),
                    transPow O s w b) := by
              apply Finset.sum_le_univ_sum_of_nonneg
              intro w
              exact mul_nonneg (transP_nonneg O x w)
                (Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => transPow_nonneg O _ _ _)))
      refine hih_w.trans_eq ?_
      -- Swap sums and shift s ∈ Ico 1 (t+1) to s+1 ∈ Ico 2 (t+2)
      simp_rw [Finset.mul_sum]
      rw [Finset.sum_comm]
      have hshift :
          ∑ s ∈ Finset.Ico 1 (t + 1),
            ∑ w : Cube n, ∑ b ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card < k),
              transP O x w * transPow O s w b =
          ∑ s ∈ Finset.Ico 2 (t + 2),
            ∑ b ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card < k),
              transPow O s x b := by
        apply Finset.sum_bij (fun s _ => s + 1)
        · intro s hs; rw [Finset.mem_Ico] at hs ⊢; omega
        · intro a _ b _ h; omega
        · intro s hs; rw [Finset.mem_Ico] at hs
          exact ⟨s - 1, Finset.mem_Ico.mpr (by omega), by omega⟩
        · intro s _
          rw [Finset.sum_comm]
          rfl
      exact hshift

private noncomputable def layerSum {n : ℕ} (O : AUSO n) (v0 : Cube n) (d : ℕ) : ℝ :=
  ∑ x ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card = d), visitProb O v0 x

private lemma layerSum_nonneg {n : ℕ} (O : AUSO n) (v0 : Cube n) (d : ℕ) :
    0 ≤ layerSum O v0 d :=
  Finset.sum_nonneg (fun x _ => visitProb_nonneg O v0 x)

private lemma layerSum_le_choose {n : ℕ} (O : AUSO n) (v0 : Cube n) (d : ℕ) :
    layerSum O v0 d ≤ (n.choose d : ℝ) := by
  unfold layerSum
  calc ∑ x ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card = d), visitProb O v0 x
      ≤ ∑ _x ∈ Finset.univ.filter (fun v : Cube n => (outIdx O v).card = d), (1 : ℝ) :=
        Finset.sum_le_sum (fun x _ => visitProb_le_one O v0 x)
    _ = ((Finset.univ.filter (fun v : Cube n => (outIdx O v).card = d)).card : ℝ) := by
        rw [Finset.sum_const, nsmul_eq_mul, mul_one]
    _ = (n.choose d : ℝ) := by rw [card_deg_eq_choose O d]

private lemma sum_layerSum_eq_expSteps {n : ℕ} (O : AUSO n) (v0 : Cube n) :
    ∑ d ∈ Finset.Icc 1 n, layerSum O v0 d = expSteps O v0 := by
  rw [← sum_visitProb_eq_expSteps O v0]
  have hmaps : ∀ v ∈ Finset.univ.erase (globalSink O), (outIdx O v).card ∈ Finset.Icc 1 n := by
    intro v hv
    rw [Finset.mem_Icc]
    refine ⟨Nat.pos_of_ne_zero (fun h0 => (Finset.mem_erase.mp hv).1
      ((card_outIdx_eq_zero_iff O v).mp h0)), ?_⟩
    calc (outIdx O v).card ≤ (Finset.univ : Finset (Fin n)).card := Finset.card_le_univ _
      _ = n := Finset.card_fin n
  rw [← Finset.sum_fiberwise_of_maps_to hmaps]
  apply Finset.sum_congr rfl
  intro d hd
  have hd1 : 1 ≤ d := (Finset.mem_Icc.mp hd).1
  unfold layerSum
  apply Finset.sum_congr _ (fun _ _ => rfl)
  ext v
  simp only [Finset.mem_filter, Finset.mem_erase, Finset.mem_univ, and_true, true_and]
  exact ⟨fun h => ⟨fun hs => by have := (card_outIdx_eq_zero_iff O v).mpr hs; omega, h⟩, fun h => h.2⟩

private lemma hitProb_global_budget {n : ℕ} (O : AUSO n) (v0 : Cube n)
    {k t : ℕ} (hk : 1 ≤ k) (_ht : 1 ≤ t) :
    ∑ x ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
      visitProb O v0 x * hitProb O k t x ≤
    ((t - 1 : ℕ) : ℝ) * (1 + ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) := by
  let B0 := Finset.univ.filter (fun v : Cube n => (outIdx O v).card < k)
  have hstep1 :
      ∑ x ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
        visitProb O v0 x * hitProb O k t x ≤
      ∑ s ∈ Finset.Ico 1 t, ∑ b ∈ B0, visitProb O v0 b := by
    calc ∑ x ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
          visitProb O v0 x * hitProb O k t x
        ≤ ∑ x ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
            visitProb O v0 x * (∑ s ∈ Finset.Ico 1 t, ∑ b ∈ B0, transPow O s x b) := by
          apply Finset.sum_le_sum
          intro x hx
          exact mul_le_mul_of_nonneg_left
            (hitProb_le_bad_sum O hk t x (Finset.mem_filter.mp hx).2) (visitProb_nonneg O v0 x)
      _ ≤ ∑ x : Cube n, visitProb O v0 x * (∑ s ∈ Finset.Ico 1 t, ∑ b ∈ B0, transPow O s x b) := by
          apply Finset.sum_le_univ_sum_of_nonneg
          intro x
          exact mul_nonneg (visitProb_nonneg O v0 x)
            (Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => transPow_nonneg O _ _ _)))
      _ = ∑ s ∈ Finset.Ico 1 t, ∑ b ∈ B0, ∑ x : Cube n, visitProb O v0 x * transPow O s x b := by
          simp_rw [Finset.mul_sum]
          rw [Finset.sum_comm]
          apply Finset.sum_congr rfl; intro s _
          rw [Finset.sum_comm]
      _ ≤ ∑ s ∈ Finset.Ico 1 t, ∑ b ∈ B0, visitProb O v0 b := by
          apply Finset.sum_le_sum; intro s _
          apply Finset.sum_le_sum; intro b _
          exact p_transPow_le O v0 s b
  refine hstep1.trans_eq ?_
  rw [Finset.sum_const, Nat.card_Ico, nsmul_eq_mul]
  congr 1
  -- Decompose ∑ b ∈ B0, visitProb O v0 b = 1 + ∑ d ∈ Ico 1 k, layerSum O v0 d
  have hgs_mem : globalSink O ∈ B0 := by
    simp only [B0, Finset.mem_filter, Finset.mem_univ, true_and]
    rw [(card_outIdx_eq_zero_iff O _).mpr rfl]; omega
  rw [← Finset.add_sum_erase _ _ hgs_mem, visitProb_globalSink O v0]
  congr 1
  have hmaps : ∀ b ∈ B0.erase (globalSink O), (outIdx O b).card ∈ Finset.Ico 1 k := by
    intro b hb
    rw [Finset.mem_Ico]
    have hne : b ≠ globalSink O := (Finset.mem_erase.mp hb).1
    have hlt : (outIdx O b).card < k := (Finset.mem_filter.mp (Finset.mem_erase.mp hb).2).2
    exact ⟨Nat.pos_of_ne_zero (fun h0 => hne ((card_outIdx_eq_zero_iff O b).mp h0)), hlt⟩
  rw [← Finset.sum_fiberwise_of_maps_to hmaps]
  apply Finset.sum_congr rfl
  intro d hd
  have hd1 := (Finset.mem_Ico.mp hd).1
  have hd2 := (Finset.mem_Ico.mp hd).2
  unfold layerSum
  apply Finset.sum_congr _ (fun _ _ => rfl)
  ext b
  simp only [B0, Finset.mem_filter, Finset.mem_erase, Finset.mem_univ, true_and]
  constructor
  · exact fun h => h.2
  · intro h
    refine ⟨⟨fun hs => by have := (card_outIdx_eq_zero_iff O b).mpr hs; omega, by omega⟩, h⟩

/-- Connecting `goodProb` with any stopping index `stop σ ≤ t` to the absorbing walk's rank jump! -/
private lemma goodProb_stop_le_abs_jump {n t : ℕ} (O : AUSO n) {k : ℕ} (_hk : 1 ≤ k)
    {x : Cube n} (_hx : k ≤ (outIdx O x).card) (stop : (Fin t → Fin n) → ℕ)
    (hstop : ∀ σ, goodProb O k x σ ≠ 0 → stop σ ≤ t) :
    ∑ σ : Fin t → Fin n,
      goodProb O k x σ * (phiParity O (parity x) (walkPos x σ (stop σ)) - phiParity O (parity x) x) ≤
    ∑ w : Cube n, transAbsPow O t x w * (phiParity O (parity x) w - phiParity O (parity x) x) := by
  -- Step 1: monotonicity along σ from stop σ to t
  have h1 :
      ∑ σ : Fin t → Fin n,
        goodProb O k x σ * (phiParity O (parity x) (walkPos x σ (stop σ)) - phiParity O (parity x) x) ≤
      ∑ σ : Fin t → Fin n,
        goodProb O k x σ * (phiParity O (parity x) (walkPos x σ t) - phiParity O (parity x) x) := by
    apply Finset.sum_le_sum
    intro σ _
    by_cases hg : goodProb O k x σ = 0
    · simp [hg]
    · apply mul_le_mul_of_nonneg_left _ (goodProb_nonneg O k x σ)
      have hw : walkProb O x σ ≠ 0 := by
        intro h; apply hg; unfold goodProb; simp [h]
      have hle := hstop σ hg
      by_cases heq : stop σ = t
      · rw [heq]
      · have hlt := walkProb_ne_zero_rank_mono O x σ hw (stop σ) t (by omega) le_rfl
        linarith [phiParity_mono O (parity x) (le_of_lt hlt)]
  refine h1.trans ?_
  -- Step 2: replace goodProb by walkProb (nonneg jump) and walkProb by transPow, then transPow <= transAbsPow!
  have h2 :
      ∑ σ : Fin t → Fin n,
        goodProb O k x σ * (phiParity O (parity x) (walkPos x σ t) - phiParity O (parity x) x) ≤
      ∑ σ : Fin t → Fin n,
        walkProb O x σ * (phiParity O (parity x) (walkPos x σ t) - phiParity O (parity x) x) := by
    apply Finset.sum_le_sum
    intro σ _
    by_cases hw : walkProb O x σ = 0
    · have hg : goodProb O k x σ = 0 := by unfold goodProb; simp [hw]
      simp [hg, hw]
    · apply mul_le_mul_of_nonneg_right (goodProb_le_walkProb O k x σ)
      cases t with
      | zero => simp [walkPos]
      | succ t' =>
        have hlt := walkProb_ne_zero_rank_mono O x σ hw 0 (t' + 1) (by omega) le_rfl
        rw [walkPos_zero] at hlt
        linarith [phiParity_mono O (parity x) (le_of_lt hlt)]
  refine h2.trans ?_
  rw [sum_walkProb_mul O x (fun w => phiParity O (parity x) w - phiParity O (parity x) x)]
  apply Finset.sum_le_sum
  intro w _
  by_cases hw_s : w = globalSink O
  · subst hw_s
    -- At globalSink O: transPow O t x s <= transAbsPow O t x s, and phiParity(s) >= phiParity(x)
    have hle_rk : (topoRank O x : ℕ) ≤ (topoRank O (globalSink O) : ℕ) := by
      rw [topoRank_globalSink]; have := (topoRank O x).isLt; omega
    have hdiff_nn : 0 ≤ phiParity O (parity x) (globalSink O) - phiParity O (parity x) x := by
      linarith [phiParity_mono O (parity x) hle_rk]
    have htp_le : transPow O t x (globalSink O) ≤ transAbsPow O t x (globalSink O) := by
      -- Prove transPow O r u w <= transAbsPow O r u w for all r u w by induction on r!
      have hgen : ∀ r u v, transPow O r u v ≤ transAbsPow O r u v := by
        intro r
        induction r with
        | zero => intro u v; exact le_rfl
        | succ r ih =>
          intro u v
          simp only [transPow, transAbsPow]
          apply Finset.sum_le_sum
          intro z _
          have hP : transP O u z ≤ transAbs O u z := by
            unfold transAbs; split_ifs with hu hz
            · subst hu; rw [transP_sink_left]; norm_num
            · subst hu; rw [transP_sink_left]
            · exact le_rfl
          exact mul_le_mul hP (ih z v) (transPow_nonneg O r z v) (transAbs_nonneg O u z)
      exact hgen t x (globalSink O)
    exact mul_le_mul_of_nonneg_right htp_le hdiff_nn
  · rw [transAbsPow_eq_transPow_of_ne_sink O t x w hw_s]

/-- **Master L² Bound** (covers BOTH Regime 2 `t = 2` and Regime 3 `t = 4`, zero `Real.sqrt` in the final rational expression!). -/
private lemma l2_master_bound {n k m : ℕ} (O : AUSO n) (v0 : Cube n)
    (hk : 1 ≤ k) (hm : 1 ≤ m)
    (K : ℕ → ℝ) (_hK_nn : ∀ d, 0 ≤ K d)
    (hdata : ∃ (r : Cube n → Cube n → ℝ) (Omega : Cube n → ℝ),
      (∀ x, k ≤ (outIdx O x).card → ∀ w, 0 ≤ r x w) ∧
      (∀ x, k ≤ (outIdx O x).card → ∀ w, r x w ≠ 0 →
        parity w = parity x ∧ (topoRank O x : ℕ) < (topoRank O w : ℕ)) ∧
      (∀ x, k ≤ (outIdx O x).card → ∑ w : Cube n, r x w = 1 - hitProb O k (2 * m) x) ∧
      (∀ x, k ≤ (outIdx O x).card →
        ∑ w : Cube n, r x w * (phiParity O (parity x) w - phiParity O (parity x) x) ≤
        ∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x)) ∧
      (∀ x, k ≤ (outIdx O x).card → 0 ≤ Omega x) ∧
      (∀ x, k ≤ (outIdx O x).card →
        ((outIdx O x).card : ℝ) * (∑ w : Cube n, (r x w) ^ 2) ≤ Omega x) ∧
      (∑ x ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
          visitProb O v0 x * Omega x ≤
        ∑ d ∈ Finset.Icc k n, layerSum O v0 d * K d))
    {lam gam nu : ℝ} (hlam : 0 < lam) (hgam : 0 < gam) (hnu : 0 < nu)
    (hln : nu / 2 ≤ lam) :
    expSteps O v0 ≤
      lam * ((2 * m - 1 : ℕ) : ℝ) +
      nu * (m : ℝ) * ((2 ^ n : ℝ) - 1) +
      ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) +
      ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
        max 0 (1 + gam * K d - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) := by
  classical
  obtain ⟨r, Omega, hr_nn, hr_supp, hr_sum, hr_jump, hOm_nn, hS2_le, hOm_glob⟩ := hdata
  let G := Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card)
  -- Pointwise lower bound for every x ∈ G:
  have hpt_G : ∀ x ∈ G,
      1 - lam * hitProb O k (2 * m) x -
        nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x)) -
        gam * Omega x ≤
      1 - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * ((outIdx O x).card : ℝ)) := by
    intro x hx
    have hdeg_ge : k ≤ (outIdx O x).card := (Finset.mem_filter.mp hx).2
    have hd_pos : (0 : ℝ) < ((outIdx O x).card : ℝ) := Nat.cast_pos.mpr (by omega)
    set M : ℝ := 1 - hitProb O k (2 * m) x
    have hM_nn : 0 ≤ M := by dsimp only [M]; linarith [hitProb_le_one O k x (t := 2 * m)]
    have hM_le : M ≤ 1 := by dsimp only [M]; linarith [hitProb_nonneg O k x (t := 2 * m)]
    -- Apply rank_counting_phiParity + l2_jump_bound + l2_amgm_bound!
    let S := Finset.univ.filter (fun w : Cube n => r x w ≠ 0)
    have hS_cond : ∀ w ∈ S, parity w = parity x ∧ (topoRank O x : ℕ) < (topoRank O w : ℕ) :=
      fun w hw => hr_supp x hdeg_ge w (Finset.mem_filter.mp hw).2
    obtain ⟨ord, hord⟩ := rank_counting_phiParity O x (parity x) S hS_cond
    let rS : Fin S.card → ℝ := fun j => r x (ord j).1
    have hrS_nn : ∀ j, 0 ≤ rS j := fun j => hr_nn x hdeg_ge (ord j).1
    have hsum_rS : ∑ j : Fin S.card, rS j = M := by
      calc ∑ j : Fin S.card, r x (ord j).1
          = ∑ w : S, r x w.1 := Equiv.sum_comp ord (fun w : S => r x w.1)
        _ = ∑ w ∈ S, r x w := Finset.sum_coe_sort S (fun w => r x w)
        _ = ∑ w : Cube n, r x w := by
            rw [Finset.sum_filter]
            apply Finset.sum_congr rfl; intro w _; by_cases h : r x w = 0 <;> simp [h]
        _ = M := hr_sum x hdeg_ge
    have hsq_rS : ∑ j : Fin S.card, (rS j) ^ 2 = ∑ w : Cube n, (r x w) ^ 2 := by
      calc ∑ j : Fin S.card, (r x (ord j).1) ^ 2
          = ∑ w : S, (r x w.1) ^ 2 := Equiv.sum_comp ord (fun w : S => (r x w.1) ^ 2)
        _ = ∑ w ∈ S, (r x w) ^ 2 := Finset.sum_coe_sort S (fun w => (r x w) ^ 2)
        _ = ∑ w : Cube n, (r x w) ^ 2 := by
            rw [Finset.sum_filter]
            apply Finset.sum_congr rfl; intro w _; by_cases h : r x w = 0 <;> simp [h]
    have hjump_ge : ∑ j : Fin S.card, ((j : ℕ) + 1 : ℝ) * rS j ≤
        ∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x) := by
      calc ∑ j : Fin S.card, ((j : ℕ) + 1 : ℝ) * rS j
          ≤ ∑ j : Fin S.card, (phiParity O (parity x) (ord j).1 - phiParity O (parity x) x) * rS j := by
            apply Finset.sum_le_sum
            intro j _; exact mul_le_mul_of_nonneg_right (hord j) (hrS_nn j)
        _ = ∑ w : S, r x w.1 * (phiParity O (parity x) w.1 - phiParity O (parity x) x) := by
            rw [← Equiv.sum_comp ord (fun w : S => r x w.1 *
              (phiParity O (parity x) w.1 - phiParity O (parity x) x))]
            apply Finset.sum_congr rfl; intro j _; ring
        _ = ∑ w ∈ S, r x w * (phiParity O (parity x) w - phiParity O (parity x) x) :=
            Finset.sum_coe_sort S (fun w => r x w * (phiParity O (parity x) w - phiParity O (parity x) x))
        _ = ∑ w : Cube n, r x w * (phiParity O (parity x) w - phiParity O (parity x) x) := by
            rw [Finset.sum_filter]
            apply Finset.sum_congr rfl; intro w _; by_cases h : r x w = 0 <;> simp [h]
        _ ≤ _ := hr_jump x hdeg_ge
    -- Now combine: nu * jump + gam * Omega >= (4/3)*sqrt(nu*gam*d)*M*sqrt(M) + (nu/2)*M!
    have hcomb :
        (4 / 3 : ℝ) * Real.sqrt (nu * gam * ((outIdx O x).card : ℝ)) * (M * Real.sqrt M) +
          (nu / 2) * M ≤
        nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x)) + gam * Omega x := by
      by_cases hM0 : M = 0
      · rw [hM0]; simp only [zero_mul, mul_zero, add_zero]
        have h1 : 0 ≤ ∑ j : Fin S.card, ((j : ℕ) + 1 : ℝ) * rS j :=
          Finset.sum_nonneg (fun j _ => mul_nonneg (by positivity) (hrS_nn j))
        have h2 := hOm_nn x hdeg_ge
        nlinarith
      · have hM_pos : 0 < M := lt_of_le_of_ne hM_nn (Ne.symm hM0)
        have hS2_pos : 0 < ∑ j : Fin S.card, (rS j) ^ 2 := by
          by_contra hle0
          push Not at hle0
          have hzero : ∑ j : Fin S.card, (rS j) ^ 2 = 0 :=
            le_antisymm hle0 (Finset.sum_nonneg (fun j _ => sq_nonneg _))
          have hall0 : ∀ j : Fin S.card, rS j = 0 := by
            intro j
            have := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg (rS i))).mp hzero j (Finset.mem_univ j)
            exact sq_eq_zero_iff.mp this
          have : M = 0 := by rw [← hsum_rS]; exact Finset.sum_eq_zero (fun j _ => hall0 j)
          exact hM0 this
        have hl2 := l2_jump_bound rS hrS_nn hS2_pos
        rw [hsum_rS] at hl2
        have ham := l2_amgm_bound hM_nn hS2_pos (le_of_lt hnu) (le_of_lt hgam) hd_pos
        have hOm_ge : ((outIdx O x).card : ℝ) * (∑ j : Fin S.card, (rS j) ^ 2) ≤ Omega x := by
          rw [hsq_rS]; exact hS2_le x hdeg_ge
        nlinarith
    -- Now apply cubic_zero_sqrt_le with u = Real.sqrt M, a = lam - nu/2, b = (4/3)*sqrt(nu*gam*d)!
    set u : ℝ := Real.sqrt M
    have hu_nn : 0 ≤ u := Real.sqrt_nonneg _
    have hu_sq : u ^ 2 = M := Real.sq_sqrt hM_nn
    have hu_cu : u ^ 3 = M * Real.sqrt M := by
      calc u ^ 3 = u ^ 2 * u := by ring
        _ = M * Real.sqrt M := by rw [hu_sq]
    set a : ℝ := lam - nu / 2
    have ha_nn : 0 ≤ a := by dsimp only [a]; linarith
    set b : ℝ := (4 / 3 : ℝ) * Real.sqrt (nu * gam * ((outIdx O x).card : ℝ))
    have hb_pos : 0 < b := by
      dsimp only [b]; positivity
    have hcub := cubic_zero_sqrt_le ha_nn hb_pos hu_nn
    have hb_sq : 27 * b ^ 2 = 48 * nu * gam * ((outIdx O x).card : ℝ) := by
      dsimp only [b]
      rw [mul_pow, Real.sq_sqrt (by positivity)]
      ring
    have hcub' : a * M - b * (M * u) ≤
        a ^ 3 / (12 * nu * gam * ((outIdx O x).card : ℝ)) := by
      calc a * M - b * (M * u)
          = a * u ^ 2 - b * u ^ 3 := by rw [hu_sq, hu_cu]
        _ ≤ 4 * a ^ 3 / (27 * b ^ 2) := hcub
        _ = a ^ 3 / (12 * nu * gam * ((outIdx O x).card : ℝ)) := by
            rw [hb_sq]; field_simp; ring
    have hhit : hitProb O k (2 * m) x = 1 - M := by dsimp only [M]; ring
    rw [hhit]
    have hlin : 1 - lam * (1 - M) - (b * (M * u) + nu / 2 * M) =
        1 - lam + (a * M - b * (M * u)) := by dsimp only [a]; ring
    linarith
  -- Now sum over all x ≠ globalSink O using the three global budgets!
  have hG_sub : G ⊆ Finset.univ.erase (globalSink O) := by
    intro x hx
    rw [Finset.mem_erase]
    exact ⟨fun hs => by
      have h1 := (Finset.mem_filter.mp hx).2
      have h0 := (card_outIdx_eq_zero_iff O x).mpr hs
      omega, Finset.mem_univ x⟩
  have htel := halved_parity_telescoping O v0 m
  have hhit_bud := hitProb_global_budget O v0 hk (t := 2 * m) (by omega)
  -- For x ∈ erase(s) \ G, rank jump is >= 0!
  have hjump_nn_all : ∀ x ∈ Finset.univ.erase (globalSink O),
      0 ≤ ∑ w : Cube n, transAbsPow O (2 * m) x w *
        (phiParity O (parity x) w - phiParity O (parity x) x) := by
    intro x _
    rw [t_step_abs_expand O (phiParity O (parity x)) (2 * m) x]
    apply Finset.sum_nonneg; intro r _
    apply Finset.sum_nonneg; intro y _
    exact mul_nonneg (transPow_nonneg O r x y) (phiParity_step_nonneg O (parity x) y)
  have htel_G :
      ∑ x ∈ G, visitProb O v0 x *
        (∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x)) ≤
      (m : ℝ) * ((2 ^ n : ℝ) - 1) := by
    calc ∑ x ∈ G, visitProb O v0 x *
          (∑ w : Cube n, transAbsPow O (2 * m) x w *
            (phiParity O (parity x) w - phiParity O (parity x) x))
        ≤ ∑ x ∈ Finset.univ.erase (globalSink O), visitProb O v0 x *
          (∑ w : Cube n, transAbsPow O (2 * m) x w *
            (phiParity O (parity x) w - phiParity O (parity x) x)) :=
          Finset.sum_le_sum_of_subset_of_nonneg hG_sub
            (fun x hx _ => mul_nonneg (visitProb_nonneg O v0 x) (hjump_nn_all x hx))
      _ ≤ (m : ℝ) * ((2 ^ n : ℝ) - 1) := htel
  -- Split expSteps O v0 = ∑ d ∈ Ico 1 k, layerSum + ∑ x ∈ G, visitProb O v0 x
  have hG_eq : ∑ x ∈ G, visitProb O v0 x = ∑ d ∈ Finset.Icc k n, layerSum O v0 d := by
    have hmaps : ∀ x ∈ G, (outIdx O x).card ∈ Finset.Icc k n := by
      intro x hx
      rw [Finset.mem_Icc]
      exact ⟨(Finset.mem_filter.mp hx).2,
        (Finset.card_le_univ _).trans_eq (Finset.card_fin n)⟩
    rw [← Finset.sum_fiberwise_of_maps_to hmaps]
    apply Finset.sum_congr rfl
    intro d hd
    have hdk := (Finset.mem_Icc.mp hd).1
    unfold layerSum
    apply Finset.sum_congr _ (fun _ _ => rfl)
    ext x
    simp only [G, Finset.mem_filter, Finset.mem_univ, true_and]
    exact ⟨fun h => h.2, fun h => ⟨by omega, h⟩⟩
  have hE_split :
      expSteps O v0 = (∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) + ∑ x ∈ G, visitProb O v0 x := by
    rw [← sum_layerSum_eq_expSteps O v0, hG_eq]
    by_cases hkn : k ≤ n + 1
    · have hpart : Finset.Icc 1 n = Finset.Ico 1 k ∪ Finset.Icc k n := by
        ext d; simp only [Finset.mem_Icc, Finset.mem_union, Finset.mem_Ico]; omega
      have hdisj : Disjoint (Finset.Ico 1 k) (Finset.Icc k n) := by
        rw [Finset.disjoint_left]; intro d h1 h2
        rw [Finset.mem_Ico] at h1; rw [Finset.mem_Icc] at h2; omega
      rw [hpart, Finset.sum_union hdisj]
    · have hG0 : Finset.Icc k n = ∅ := Finset.Icc_eq_empty (by omega)
      have hsub : Finset.Icc 1 n ⊆ Finset.Ico 1 k := by
        intro d hd; rw [Finset.mem_Icc] at hd; rw [Finset.mem_Ico]; omega
      rw [hG0, Finset.sum_empty, add_zero]
      apply Finset.sum_subset hsub
      intro d _ hd_not
      unfold layerSum
      apply Finset.sum_eq_zero
      intro x hx
      exfalso
      have hdeg := (Finset.mem_filter.mp hx).2
      have hle : (outIdx O x).card ≤ n := (Finset.card_le_univ _).trans_eq (Finset.card_fin n)
      have hd1 : 1 ≤ d := (Finset.mem_Ico.mp (by assumption)).1
      exact hd_not (Finset.mem_Icc.mpr ⟨hd1, by omega⟩)
  -- Sum the pointwise inequality on G, weighted by visitProb O v0 x!
  have hsum_G :
      ∑ x ∈ G, visitProb O v0 x -
        lam * (∑ x ∈ G, visitProb O v0 x * hitProb O k (2 * m) x) -
        nu * (∑ x ∈ G, visitProb O v0 x *
          (∑ w : Cube n, transAbsPow O (2 * m) x w *
            (phiParity O (parity x) w - phiParity O (parity x) x))) -
        gam * (∑ x ∈ G, visitProb O v0 x * Omega x) ≤
      ∑ d ∈ Finset.Icc k n, layerSum O v0 d *
        (1 - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) := by
    have hlhs :
        ∑ x ∈ G, visitProb O v0 x -
          lam * (∑ x ∈ G, visitProb O v0 x * hitProb O k (2 * m) x) -
          nu * (∑ x ∈ G, visitProb O v0 x *
            (∑ w : Cube n, transAbsPow O (2 * m) x w *
              (phiParity O (parity x) w - phiParity O (parity x) x))) -
          gam * (∑ x ∈ G, visitProb O v0 x * Omega x) =
        ∑ x ∈ G, visitProb O v0 x *
          (1 - lam * hitProb O k (2 * m) x -
            nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
              (phiParity O (parity x) w - phiParity O (parity x) x)) -
            gam * Omega x) := by
      rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum,
          ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl; intro x _; ring
    rw [hlhs]
    have hmaps : ∀ x ∈ G, (outIdx O x).card ∈ Finset.Icc k n := by
      intro x hx
      rw [Finset.mem_Icc]
      exact ⟨(Finset.mem_filter.mp hx).2,
        (Finset.card_le_univ _).trans_eq (Finset.card_fin n)⟩
    calc ∑ x ∈ G, visitProb O v0 x *
          (1 - lam * hitProb O k (2 * m) x -
            nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
              (phiParity O (parity x) w - phiParity O (parity x) x)) -
            gam * Omega x)
        ≤ ∑ x ∈ G, visitProb O v0 x *
            (1 - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * ((outIdx O x).card : ℝ))) := by
          apply Finset.sum_le_sum
          intro x hx
          exact mul_le_mul_of_nonneg_left (hpt_G x hx) (visitProb_nonneg O v0 x)
      _ = ∑ d ∈ Finset.Icc k n, layerSum O v0 d *
            (1 - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) := by
          rw [← Finset.sum_fiberwise_of_maps_to hmaps]
          apply Finset.sum_congr rfl
          intro d hd
          have hdk := (Finset.mem_Icc.mp hd).1
          unfold layerSum
          rw [Finset.sum_mul]
          apply Finset.sum_congr _ (fun x hx => by
            have := (Finset.mem_filter.mp hx).2; rw [this])
          ext x
          simp only [G, Finset.mem_filter, Finset.mem_univ, true_and]
          exact ⟨fun h => h.2, fun h => ⟨by omega, h⟩⟩
  -- Combine all pieces!
  have hcombine :
      expSteps O v0 ≤
      lam * ((2 * m - 1 : ℕ) : ℝ) +
      nu * (m : ℝ) * ((2 ^ n : ℝ) - 1) +
      ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) +
      ∑ d ∈ Finset.Icc k n, layerSum O v0 d *
        (1 + gam * K d - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) := by
    have hB_eq :
        ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) =
        (∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) +
        lam * ((2 * m - 1 : ℕ) : ℝ) * (∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro d _; ring
    have hG_eq2 :
        ∑ d ∈ Finset.Icc k n, layerSum O v0 d *
          (1 + gam * K d - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) =
        (∑ d ∈ Finset.Icc k n, layerSum O v0 d *
          (1 - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ)))) +
        gam * (∑ d ∈ Finset.Icc k n, layerSum O v0 d * K d) := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro d _; ring
    rw [hE_split, hB_eq, hG_eq2]
    nlinarith [mul_le_mul_of_nonneg_left hhit_bud (le_of_lt hlam),
               mul_le_mul_of_nonneg_left htel_G (le_of_lt hnu),
               mul_le_mul_of_nonneg_left hOm_glob (le_of_lt hgam)]
  refine hcombine.trans ?_
  have hB_le :
      ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) ≤
      ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) := by
    apply Finset.sum_le_sum
    intro d _
    exact mul_le_mul_of_nonneg_right (layerSum_le_choose O v0 d) (by positivity)
  have hG_le :
      ∑ d ∈ Finset.Icc k n, layerSum O v0 d *
        (1 + gam * K d - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) ≤
      ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
        max 0 (1 + gam * K d - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) := by
    apply Finset.sum_le_sum
    intro d _
    calc layerSum O v0 d *
            (1 + gam * K d - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ)))
        ≤ layerSum O v0 d *
            max 0 (1 + gam * K d - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) :=
          mul_le_mul_of_nonneg_left (le_max_right _ _) (layerSum_nonneg O v0 d)
      _ ≤ (n.choose d : ℝ) *
            max 0 (1 + gam * K d - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) :=
          mul_le_mul_of_nonneg_right (layerSum_le_choose O v0 d) (le_max_left _ _)
  linarith

/-! ### Instantiation 1: Horizon `t = 2` (`K d = 2 / d`) for Regime 2 (`n = 16..22`) -/

private lemma l2_bound_t2 {n k : ℕ} (O : AUSO n) (v0 : Cube n) (hk : 1 ≤ k)
    {lam gam nu : ℝ} (hlam : 0 < lam) (hgam : 0 < gam) (hnu : 0 < nu) (hln : nu / 2 ≤ lam) :
    expSteps O v0 ≤
      lam + nu * ((2 ^ n : ℝ) - 1) +
      ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) * (1 + lam) +
      ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
        max 0 (1 + gam * (2 / (d : ℝ)) - lam + (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) := by
  classical
  have hmain := l2_master_bound O v0 hk (m := 1) (by omega)
    (fun d => 2 / (d : ℝ)) (fun d => by positivity) ?_ hlam hgam hnu hln
  · simpa using hmain
  · let r : Cube n → Cube n → ℝ := fun x w =>
      ∑ σ ∈ Finset.univ.filter (fun σ : Fin 2 → Fin n => walkPos x σ 2 = w), goodProb O k x σ
    let Omega : Cube n → ℝ := fun x =>
      2 * ∑ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
        transP O x u / ((outIdx O u).card : ℝ)
    refine ⟨r, Omega, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · intro x _ w
      exact Finset.sum_nonneg (fun σ _ => goodProb_nonneg O k x σ)
    · intro x _ w hne
      obtain ⟨σ, hσ, hgp⟩ := Finset.exists_ne_zero_of_sum_ne_zero hne
      have hpos : walkPos x σ 2 = w := (Finset.mem_filter.mp hσ).2
      have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
      rw [← hpos]
      refine ⟨?_, ?_⟩
      · simpa using walkPos_parity x σ 2 le_rfl
      · have := walkProb_ne_zero_rank_mono O x σ hwp 0 2 (by omega) le_rfl
        rwa [walkPos_zero] at this
    · intro x _
      dsimp only [r]
      rw [Finset.sum_fiberwise_of_maps_to (s := (Finset.univ : Finset (Fin 2 → Fin n)))
        (t := (Finset.univ : Finset (Cube n))) (g := fun σ => walkPos x σ 2)
        (fun _ _ => Finset.mem_univ _)]
      unfold hitProb; ring
    · intro x hx
      dsimp only [r]
      have hrewrite :
          ∑ w : Cube n,
            (∑ σ ∈ Finset.univ.filter (fun σ : Fin 2 → Fin n => walkPos x σ 2 = w),
              goodProb O k x σ) * (phiParity O (parity x) w - phiParity O (parity x) x) =
          ∑ σ : Fin 2 → Fin n,
            goodProb O k x σ * (phiParity O (parity x) (walkPos x σ 2) - phiParity O (parity x) x) := by
        have h1 : ∀ w : Cube n,
            (∑ σ ∈ Finset.univ.filter (fun σ : Fin 2 → Fin n => walkPos x σ 2 = w),
              goodProb O k x σ) * (phiParity O (parity x) w - phiParity O (parity x) x) =
            ∑ σ ∈ Finset.univ.filter (fun σ : Fin 2 → Fin n => walkPos x σ 2 = w),
              goodProb O k x σ * (phiParity O (parity x) (walkPos x σ 2) - phiParity O (parity x) x) := by
          intro w; rw [Finset.sum_mul]
          apply Finset.sum_congr rfl; intro σ hσ; rw [(Finset.mem_filter.mp hσ).2]
        rw [Finset.sum_congr rfl (fun w _ => h1 w)]
        exact Finset.sum_fiberwise_of_maps_to (fun _ _ => Finset.mem_univ _) _
      rw [hrewrite]
      exact goodProb_stop_le_abs_jump O hk hx (fun _ => 2) (fun _ _ => le_rfl)
    · intro x _
      exact mul_nonneg (by norm_num)
        (Finset.sum_nonneg (fun u _ => div_nonneg (transP_nonneg O x u) (Nat.cast_nonneg _)))
    · intro x hx
      have hd_pos : (0 : ℝ) < ((outIdx O x).card : ℝ) := Nat.cast_pos.mpr (by omega)
      -- For each w, only injective σ have goodProb ≠ 0 (since σ 1 ≠ σ 0 by antisymmetry!)
      have hsq_w : ∀ w : Cube n, (r x w) ^ 2 ≤
          2 * ∑ σ ∈ Finset.univ.filter (fun σ : Fin 2 → Fin n => walkPos x σ 2 = w),
            (goodProb O k x σ) ^ 2 := by
        intro w
        let S_w := Finset.univ.filter (fun σ : Fin 2 → Fin n =>
          Function.Injective σ ∧ walkPos x σ 2 = w)
        have hr_eq : r x w = ∑ σ ∈ S_w, goodProb O k x σ := by
          dsimp only [r]
          symm
          apply Finset.sum_subset
          · intro σ hσ
            have hσ' := (Finset.mem_filter.mp hσ).2
            exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hσ'.2⟩
          · intro σ hσ hnot
            by_contra hgp
            have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
            have hne01 : σ 1 ≠ σ 0 := walkProb_ne_zero_ne_succ O hwp (s := 0) (by omega)
            have hinj : Function.Injective σ := by
              intro a b hab
              fin_cases a <;> fin_cases b
              · rfl
              · exact absurd hab.symm hne01
              · exact absurd hab hne01
              · rfl
            exact hnot (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hinj, (Finset.mem_filter.mp hσ).2⟩)
        rw [hr_eq]
        have hcs : (∑ σ ∈ S_w, goodProb O k x σ) ^ 2 ≤
            (S_w.card : ℝ) * ∑ σ ∈ S_w, (goodProb O k x σ) ^ 2 := by
          have h := Finset.sum_mul_sq_le_sq_mul_sq S_w (fun _ => (1 : ℝ)) (fun σ => goodProb O k x σ)
          simpa using h
        have hcard : (S_w.card : ℝ) ≤ 2 := by
          have := card_inj_walks_le_factorial (L := 2) x w
          exact_mod_cast this
        calc (∑ σ ∈ S_w, goodProb O k x σ) ^ 2
            ≤ (S_w.card : ℝ) * ∑ σ ∈ S_w, (goodProb O k x σ) ^ 2 := hcs
          _ ≤ 2 * ∑ σ ∈ S_w, (goodProb O k x σ) ^ 2 :=
              mul_le_mul_of_nonneg_right hcard (Finset.sum_nonneg (fun _ _ => sq_nonneg _))
          _ ≤ 2 * ∑ σ ∈ Finset.univ.filter (fun σ : Fin 2 → Fin n => walkPos x σ 2 = w),
                (goodProb O k x σ) ^ 2 := by
              apply mul_le_mul_of_nonneg_left _ (by norm_num)
              apply Finset.sum_le_sum_of_subset_of_nonneg
              · intro σ hσ; simp only [S_w, Finset.mem_filter, Finset.mem_univ, true_and] at hσ ⊢
                exact hσ.2
              · intro _ _ _; exact sq_nonneg _
      calc ((outIdx O x).card : ℝ) * ∑ w : Cube n, (r x w) ^ 2
          ≤ ((outIdx O x).card : ℝ) * ∑ w : Cube n,
              (2 * ∑ σ ∈ Finset.univ.filter (fun σ : Fin 2 → Fin n => walkPos x σ 2 = w),
                (goodProb O k x σ) ^ 2) :=
            mul_le_mul_of_nonneg_left (Finset.sum_le_sum (fun w _ => hsq_w w)) (le_of_lt hd_pos)
        _ = 2 * (((outIdx O x).card : ℝ) * ∑ σ : Fin 2 → Fin n, (goodProb O k x σ) ^ 2) := by
            rw [← Finset.mul_sum, Finset.sum_fiberwise_of_maps_to (fun _ _ => Finset.mem_univ _)]
            ring
        _ = Omega x := by
            -- Expand ∑ σ : Fin 2 → Fin n, (goodProb O k x σ)^2 via Fin.consEquiv!
            have hexp :
                ((outIdx O x).card : ℝ) * ∑ σ : Fin 2 → Fin n, (goodProb O k x σ) ^ 2 =
                ∑ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
                  transP O x u / ((outIdx O u).card : ℝ) := by
              rw [← (Fin.consEquiv (fun _ : Fin 2 => Fin n)).sum_comp, Fintype.sum_prod_type]
              have hinner : ∀ i : Fin n,
                  ∑ τ : Fin 1 → Fin n, (goodProb O k x (Fin.cons i τ)) ^ 2 =
                  if i ∈ outIdx O x ∧ k ≤ (outIdx O (flipAt x i)).card then
                    ((1 : ℝ) / ((outIdx O x).card : ℝ)) ^ 2 / ((outIdx O (flipAt x i)).card : ℝ)
                  else 0 := by
                intro i
                by_cases hcond : i ∈ outIdx O x ∧ k ≤ (outIdx O (flipAt x i)).card
                · rw [if_pos hcond]
                  have h1 : ∀ τ : Fin 1 → Fin n,
                      (goodProb O k x (Fin.cons i τ)) ^ 2 =
                      ((1 : ℝ) / ((outIdx O x).card : ℝ)) ^ 2 *
                        if τ 0 ∈ outIdx O (flipAt x i) then
                          ((1 : ℝ) / ((outIdx O (flipAt x i)).card : ℝ)) ^ 2
                        else 0 := by
                    intro τ
                    simp only [goodProb, stayGood, walkProb, Fin.cons_zero, Fin.tail_cons,
                      hcond.1, hcond.2, and_self, mul_one]
                    split_ifs <;> ring
                  rw [Finset.sum_congr rfl (fun τ _ => h1 τ), ← Finset.mul_sum]
                  have hfin1 :
                      ∑ τ : Fin 1 → Fin n,
                        (if τ 0 ∈ outIdx O (flipAt x i) then
                          ((1 : ℝ) / ((outIdx O (flipAt x i)).card : ℝ)) ^ 2 else 0) =
                      ∑ j : Fin n,
                        (if j ∈ outIdx O (flipAt x i) then
                          ((1 : ℝ) / ((outIdx O (flipAt x i)).card : ℝ)) ^ 2 else 0) :=
                    (Equiv.funUnique (Fin 1) (Fin n)).sum_comp
                      (fun j : Fin n => if j ∈ outIdx O (flipAt x i) then
                        ((1 : ℝ) / ((outIdx O (flipAt x i)).card : ℝ)) ^ 2 else 0)
                  rw [hfin1, Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
                  have hu_pos : ((outIdx O (flipAt x i)).card : ℝ) ≠ 0 :=
                    Nat.cast_ne_zero.mpr (by omega)
                  field_simp
                · rw [if_neg hcond]
                  apply Finset.sum_eq_zero; intro τ _
                  simp only [goodProb, stayGood, walkProb, Fin.cons_zero, Fin.tail_cons]
                  by_cases hi : i ∈ outIdx O x
                  · have hng : ¬ k ≤ (outIdx O (flipAt x i)).card := fun h => hcond ⟨hi, h⟩
                    simp [hng]
                  · simp [hi]
              simp only [consEquiv_pair]
              rw [Finset.sum_congr rfl (fun i _ => hinner i), Finset.mul_sum]
              have hfilt_eq :
                  ∑ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
                    transP O x u / ((outIdx O u).card : ℝ) =
                  ∑ u : Cube n, transP O x u *
                    (if k ≤ (outIdx O u).card then 1 / ((outIdx O u).card : ℝ) else 0) := by
                rw [Finset.sum_filter]
                apply Finset.sum_congr rfl; intro u _; split_ifs <;> ring
              rw [hfilt_eq, sum_transP_mul]
              have hsimp : ∀ i : Fin n,
                  ((outIdx O x).card : ℝ) *
                    (if i ∈ outIdx O x ∧ k ≤ (outIdx O (flipAt x i)).card then
                      ((1 : ℝ) / ((outIdx O x).card : ℝ)) ^ 2 / ((outIdx O (flipAt x i)).card : ℝ)
                    else 0) =
                  if i ∈ outIdx O x then
                    (if k ≤ (outIdx O (flipAt x i)).card then 1 / ((outIdx O (flipAt x i)).card : ℝ) else 0) /
                      ((outIdx O x).card : ℝ)
                  else 0 := by
                intro i
                by_cases hi : i ∈ outIdx O x <;> by_cases hg : k ≤ (outIdx O (flipAt x i)).card
                · simp only [hi, hg, and_self, ↓reduceIte]; field_simp
                · simp [hi, hg]
                · simp [hi, hg]
                · simp [hi, hg]
              rw [Finset.sum_congr rfl (fun i _ => hsimp i), Finset.sum_ite_mem, Finset.univ_inter,
                  Finset.sum_div]
            rw [hexp]
    · -- Global budget for Omega: 2 * ∑ x ∈ G, p(x) * ∑ u ∈ G, transP O x u / deg u <= ∑ d ∈ Icc k n, layerSum * (2/d)
      dsimp only [Omega]
      simp_rw [← mul_assoc]
      calc ∑ x ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
            visitProb O v0 x * 2 *
              ∑ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
                transP O x u / ((outIdx O u).card : ℝ)
          = 2 * ∑ x ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
              ∑ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
                visitProb O v0 x * transP O x u / ((outIdx O u).card : ℝ) := by
            rw [Finset.mul_sum]
            apply Finset.sum_congr rfl; intro x _
            rw [Finset.mul_sum, Finset.mul_sum]
            apply Finset.sum_congr rfl; intro u _; ring
        _ = 2 * ∑ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
              (∑ x ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
                visitProb O v0 x * transP O x u) / ((outIdx O u).card : ℝ) := by
            rw [Finset.sum_comm]
            congr 1; apply Finset.sum_congr rfl; intro u _; rw [Finset.sum_div]
        _ ≤ 2 * ∑ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
              visitProb O v0 u / ((outIdx O u).card : ℝ) := by
            apply mul_le_mul_of_nonneg_left _ (by norm_num)
            apply Finset.sum_le_sum; intro u _
            apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
            exact (Finset.sum_le_univ_sum_of_nonneg (fun x =>
              mul_nonneg (visitProb_nonneg O v0 x) (transP_nonneg O x u))).trans (p_transP_le O v0 u)
        _ = ∑ d ∈ Finset.Icc k n, layerSum O v0 d * (2 / (d : ℝ)) := by
            have hmaps : ∀ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
                (outIdx O u).card ∈ Finset.Icc k n := by
              intro u hu; rw [Finset.mem_Icc]
              exact ⟨(Finset.mem_filter.mp hu).2, (Finset.card_le_univ _).trans_eq (Finset.card_fin n)⟩
            rw [Finset.mul_sum, ← Finset.sum_fiberwise_of_maps_to hmaps]
            apply Finset.sum_congr rfl; intro d hd
            have hdk := (Finset.mem_Icc.mp hd).1
            unfold layerSum
            rw [Finset.sum_mul]
            apply Finset.sum_congr _ (fun u hu => by rw [(Finset.mem_filter.mp hu).2]; ring)
            ext u; simp only [Finset.mem_filter, Finset.mem_univ, true_and]
            exact ⟨fun h => h.2, fun h => ⟨by omega, h⟩⟩

/-! ### Instantiation 2: Horizon `t = 4` (`K d = 42 / d^3`) for Regime 3 (`n = 23..55`) -/

private def hammingCard {n : ℕ} (x w : Cube n) : ℕ :=
  (Finset.univ.filter (fun j : Fin n => x j ≠ w j)).card

private lemma hammingCard_walkPos_inj {n L : ℕ} (x : Cube n) (τ : Fin L → Fin n)
    (hinj : Function.Injective τ) :
    hammingCard x (walkPos x τ L) = L := by
  unfold hammingCard
  have hEq : Finset.univ.filter (fun j : Fin n => x j ≠ walkPos x τ L j) =
      Finset.univ.image τ := by
    ext j
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    rw [walkPos_apply_inj x τ hinj j]
    by_cases hm : j ∈ Finset.univ.image τ
    · simp only [hm, ↓reduceIte, iff_true]
      cases x j <;> decide
    · simp [hm]
  rw [hEq, Finset.card_image_of_injective _ hinj, Finset.card_univ, Fintype.card_fin]

private lemma sum_transPow_le_one {n : ℕ} (O : AUSO n) :
    ∀ (t : ℕ) (x : Cube n), ∑ w : Cube n, transPow O t x w ≤ 1
  | 0, x => by
      simp only [transPow]
      rw [Finset.sum_eq_single x]
      · simp
      · intro w _ hwx; simp [hwx.symm]
      · intro h; exact absurd (Finset.mem_univ _) h
  | t + 1, x => by
      calc ∑ w : Cube n, transPow O (t + 1) x w
          = ∑ z : Cube n, transP O x z * ∑ w : Cube n, transPow O t z w := by
            simp only [transPow]
            rw [Finset.sum_comm]
            apply Finset.sum_congr rfl; intro z _; rw [Finset.mul_sum]
        _ ≤ ∑ z : Cube n, transP O x z * 1 := by
            apply Finset.sum_le_sum
            intro z _; exact mul_le_mul_of_nonneg_left (sum_transPow_le_one O t z) (transP_nonneg O x z)
        _ = ∑ z : Cube n, transP O x z := by simp
        _ ≤ 1 := sum_transP_le_one O x

private lemma sum_walkProb_at_step {n : ℕ} (O : AUSO n) :
    ∀ {s t : ℕ}, s ≤ t → ∀ (x : Cube n) (f : Cube n → ℝ), (∀ v, 0 ≤ f v) →
      ∑ σ : Fin t → Fin n, walkProb O x σ * f (walkPos x σ s) ≤
      ∑ u : Cube n, transPow O s x u * f u
  | 0, t, _, x, f, hf => by
      have h0 : ∑ σ : Fin t → Fin n, walkProb O x σ * f (walkPos x σ 0) =
          (∑ σ : Fin t → Fin n, walkProb O x σ * 1) * f x := by
        simp only [walkPos_zero, mul_one, Finset.sum_mul]
      rw [h0, sum_walkProb_mul O x (fun _ => 1)]
      simp only [mul_one]
      have hrhs : ∑ u : Cube n, transPow O 0 x u * f u = f x := by
        simp only [transPow]
        rw [Finset.sum_eq_single x]
        · simp
        · intro u _ hux; simp [hux.symm]
        · intro h; exact absurd (Finset.mem_univ _) h
      rw [hrhs]
      calc (∑ w : Cube n, transPow O t x w) * f x
          ≤ 1 * f x := mul_le_mul_of_nonneg_right (sum_transPow_le_one O t x) (hf x)
        _ = f x := one_mul _
  | s + 1, 0, hst, _, _, _ => by omega
  | s + 1, t + 1, hst, x, f, hf => by
      have hsplit :
          ∑ σ : Fin (t + 1) → Fin n, walkProb O x σ * f (walkPos x σ (s + 1)) =
          ∑ i : Fin n,
            (if i ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
            ∑ τ : Fin t → Fin n, walkProb O (flipAt x i) τ * f (walkPos (flipAt x i) τ s) := by
        rw [← (Fin.consEquiv (fun _ : Fin (t + 1) => Fin n)).sum_comp, Fintype.sum_prod_type]
        apply Finset.sum_congr rfl; intro i _
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl; intro τ _
        simp only [consEquiv_pair, walkProb, walkPos, Fin.cons_zero, Fin.tail_cons]
        ring
      rw [hsplit]
      calc ∑ i : Fin n,
              (if i ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
              ∑ τ : Fin t → Fin n, walkProb O (flipAt x i) τ * f (walkPos (flipAt x i) τ s)
          ≤ ∑ i : Fin n,
              (if i ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
              ∑ u : Cube n, transPow O s (flipAt x i) u * f u := by
            apply Finset.sum_le_sum; intro i _
            apply mul_le_mul_of_nonneg_left (sum_walkProb_at_step O (by omega) (flipAt x i) f hf)
            split_ifs <;> positivity
        _ = ∑ z : Cube n, transP O x z * ∑ u : Cube n, transPow O s z u * f u := by
            rw [sum_transP_mul O x (fun z => ∑ u : Cube n, transPow O s z u * f u)]
            have h1 : ∀ i : Fin n,
                (if i ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) *
                  (∑ u : Cube n, transPow O s (flipAt x i) u * f u) =
                if i ∈ outIdx O x then
                  (1 : ℝ) / ((outIdx O x).card : ℝ) * (∑ u : Cube n, transPow O s (flipAt x i) u * f u)
                else 0 := fun i => by split_ifs <;> ring
            rw [Finset.sum_congr rfl (fun i _ => h1 i), Finset.sum_ite_mem, Finset.univ_inter,
                ← Finset.mul_sum]
            ring
        _ = ∑ u : Cube n, transPow O (s + 1) x u * f u := by
            simp_rw [Finset.mul_sum, ← mul_assoc]
            rw [Finset.sum_comm]
            apply Finset.sum_congr rfl; intro u _
            rw [← Finset.sum_mul]; rfl

private def mkWalk4 {n : ℕ} (τ : Fin 2 → Fin n) (i2 i3 : Fin n) : Fin 4 → Fin n :=
  Fin.cons (τ 0) (Fin.cons (τ 1) (Fin.cons i2 (fun _ : Fin 1 => i3)))

private def split4Equiv (n : ℕ) : (Fin 4 → Fin n) ≃ (Fin 2 → Fin n) × Fin n × Fin n where
  toFun σ := (fun i => σ ⟨i.1, by omega⟩, σ 2, σ 3)
  invFun p := mkWalk4 p.1 p.2.1 p.2.2
  left_inv σ := by
    funext k
    fin_cases k <;> rfl
  right_inv p := by
    rcases p with ⟨τ, i2, i3⟩
    refine Prod.ext (funext fun k => by fin_cases k <;> rfl) rfl

private lemma tail_zero_eq_one {n t : ℕ} (σ : Fin (t + 2) → Fin n) :
    Fin.tail σ 0 = σ 1 := rfl

private lemma mkWalk4_walkPos2 {n : ℕ} (x : Cube n) (τ : Fin 2 → Fin n) (i2 i3 : Fin n) :
    walkPos x (mkWalk4 τ i2 i3) 2 = walkPos x τ 2 := by
  simp [walkPos, mkWalk4, tail_zero_eq_one]

private lemma mkWalk4_walkProb {n : ℕ} (O : AUSO n) (x : Cube n) (τ : Fin 2 → Fin n) (i2 i3 : Fin n) :
    walkProb O x (mkWalk4 τ i2 i3) =
      walkProb O x τ *
        (if i2 ∈ outIdx O (walkPos x τ 2) then (1 : ℝ) / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0) *
        (if i3 ∈ outIdx O (flipAt (walkPos x τ 2) i2) then
          (1 : ℝ) / ((outIdx O (flipAt (walkPos x τ 2) i2)).card : ℝ) else 0) := by
  simp only [walkProb, walkPos, mkWalk4, Fin.cons_zero, Fin.tail_cons, mul_one]
  simp only [tail_zero_eq_one, mul_assoc]
  rfl

private lemma mkWalk4_stayGood {n : ℕ} (O : AUSO n) (k : ℕ) (x : Cube n)
    (τ : Fin 2 → Fin n) (i2 i3 : Fin n) :
    stayGood O k x (mkWalk4 τ i2 i3) ↔
      k ≤ (outIdx O (flipAt x (τ 0))).card ∧
      k ≤ (outIdx O (walkPos x τ 2)).card ∧
      k ≤ (outIdx O (flipAt (walkPos x τ 2) i2)).card := by
  simp [stayGood, walkPos, mkWalk4, tail_zero_eq_one]

private lemma walkProb2_sq_mul_deg {n : ℕ} (O : AUSO n) (x : Cube n) (τ : Fin 2 → Fin n) :
    ((outIdx O x).card : ℝ) * (walkProb O x τ) ^ 2 ≤
      walkProb O x τ / ((outIdx O (flipAt x (τ 0))).card : ℝ) := by
  simp only [walkProb, tail_zero_eq_one, mul_one]
  by_cases h0 : τ 0 ∈ outIdx O x
  · have hd0 : ((outIdx O x).card : ℝ) ≠ 0 :=
      Nat.cast_ne_zero.mpr (Finset.card_pos.mpr ⟨τ 0, h0⟩).ne'
    by_cases h1 : τ 1 ∈ outIdx O (flipAt x (τ 0))
    · simp only [h0, h1, ↓reduceIte]
      have hd1 : ((outIdx O (flipAt x (τ 0))).card : ℝ) ≠ 0 :=
        Nat.cast_ne_zero.mpr (Finset.card_pos.mpr ⟨τ 1, h1⟩).ne'
      apply le_of_eq
      field_simp
    · simp [h0, h1]
  · simp [h0]

private lemma walkProb4_sq_mul_deg {n : ℕ} (O : AUSO n) (x : Cube n) (σ : Fin 4 → Fin n) :
    ((outIdx O x).card : ℝ) * (walkProb O x σ) ^ 2 ≤
      walkProb O x σ /
        (((outIdx O (walkPos x σ 1)).card : ℝ) *
         ((outIdx O (walkPos x σ 2)).card : ℝ) *
         ((outIdx O (walkPos x σ 3)).card : ℝ)) := by
  by_cases h0 : walkProb O x σ = 0
  · simp [h0]
  · have hs := walkProb_ne_zero_step O x σ h0
    have hstep0 : σ 0 ∈ outIdx O x := by simpa [walkPos] using hs 0
    have hstep1 : σ 1 ∈ outIdx O (walkPos x σ 1) := hs 1
    have hstep2 : σ 2 ∈ outIdx O (walkPos x σ 2) := hs 2
    have hstep3 : σ 3 ∈ outIdx O (walkPos x σ 3) := hs 3
    have hd0 : ((outIdx O x).card : ℝ) ≠ 0 :=
      Nat.cast_ne_zero.mpr (Finset.card_pos.mpr ⟨σ 0, hstep0⟩).ne'
    have hwp : walkProb O x σ =
        1 / (((outIdx O x).card : ℝ) *
          ((outIdx O (walkPos x σ 1)).card : ℝ) *
          ((outIdx O (walkPos x σ 2)).card : ℝ) *
          ((outIdx O (walkPos x σ 3)).card : ℝ)) := by
      have ht1 : Fin.tail σ 0 = σ 1 := rfl
      have ht2 : Fin.tail (Fin.tail σ) 0 = σ 2 := rfl
      have ht3 : Fin.tail (Fin.tail (Fin.tail σ)) 0 = σ 3 := rfl
      have hpos1 : walkPos x σ 1 = flipAt x (σ 0) := by simp [walkPos]
      have hpos2 : walkPos x σ 2 = flipAt (flipAt x (σ 0)) (σ 1) := by
        simp [walkPos, ht1]
      have hpos3 : walkPos x σ 3 = flipAt (flipAt (flipAt x (σ 0)) (σ 1)) (σ 2) := by
        simp [walkPos, ht1, ht2]
      rw [hpos1] at hstep1; rw [hpos2] at hstep2; rw [hpos3] at hstep3
      rw [hpos1, hpos2, hpos3]
      simp only [walkProb, ht1, ht2, ht3, hstep0, hstep1, hstep2, hstep3, ↓reduceIte, mul_one]
      ring
    rw [hwp]
    apply le_of_eq
    have hd1 : ((outIdx O (walkPos x σ 1)).card : ℝ) ≠ 0 :=
      Nat.cast_ne_zero.mpr (Finset.card_pos.mpr ⟨σ 1, hs 1⟩).ne'
    have hd2 : ((outIdx O (walkPos x σ 2)).card : ℝ) ≠ 0 :=
      Nat.cast_ne_zero.mpr (Finset.card_pos.mpr ⟨σ 2, hs 2⟩).ne'
    have hd3 : ((outIdx O (walkPos x σ 3)).card : ℝ) ≠ 0 :=
      Nat.cast_ne_zero.mpr (Finset.card_pos.mpr ⟨σ 3, hs 3⟩).ne'
    field_simp

private lemma sum_transP_mul_sq_le {n : ℕ} (O : AUSO n) (w : Cube n)
    (S : Finset (Cube n)) (f : Cube n → ℝ) (_hf : ∀ u, 0 ≤ f u) :
    (∑ u ∈ S, transP O w u * f u) ^ 2 ≤ ∑ u ∈ S, transP O w u * (f u) ^ 2 := by
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq S
    (fun u => Real.sqrt (transP O w u))
    (fun u => Real.sqrt (transP O w u) * f u)
  have hlhs : ∑ u ∈ S, Real.sqrt (transP O w u) * (Real.sqrt (transP O w u) * f u) =
      ∑ u ∈ S, transP O w u * f u := by
    apply Finset.sum_congr rfl; intro u _
    rw [← mul_assoc, Real.mul_self_sqrt (transP_nonneg O w u)]
  have hr1 : ∑ u ∈ S, (Real.sqrt (transP O w u)) ^ 2 ≤ 1 := by
    calc ∑ u ∈ S, (Real.sqrt (transP O w u)) ^ 2
        = ∑ u ∈ S, transP O w u := by
          apply Finset.sum_congr rfl; intro u _; exact Real.sq_sqrt (transP_nonneg O w u)
      _ ≤ ∑ u : Cube n, transP O w u :=
          Finset.sum_le_univ_sum_of_nonneg (fun u => transP_nonneg O w u)
      _ ≤ 1 := sum_transP_le_one O w
  have hr2 : ∑ u ∈ S, (Real.sqrt (transP O w u) * f u) ^ 2 =
      ∑ u ∈ S, transP O w u * (f u) ^ 2 := by
    apply Finset.sum_congr rfl; intro u _
    rw [mul_pow, Real.sq_sqrt (transP_nonneg O w u)]
  rw [hlhs, hr2] at hcs
  have hnn : 0 ≤ ∑ u ∈ S, transP O w u * (f u) ^ 2 :=
    Finset.sum_nonneg (fun u _ => mul_nonneg (transP_nonneg O w u) (sq_nonneg _))
  calc (∑ u ∈ S, transP O w u * f u) ^ 2
      ≤ (∑ u ∈ S, (Real.sqrt (transP O w u)) ^ 2) * ∑ u ∈ S, transP O w u * (f u) ^ 2 := hcs
    _ ≤ 1 * ∑ u ∈ S, transP O w u * (f u) ^ 2 := mul_le_mul_of_nonneg_right hr1 hnn
    _ = ∑ u ∈ S, transP O w u * (f u) ^ 2 := one_mul _

private lemma E_step_global_budget {n k s : ℕ} (O : AUSO n) (v0 : Cube n) :
    ∑ x ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
      visitProb O v0 x *
        (∑ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
          transPow O s x u / ((outIdx O u).card : ℝ) ^ 3) ≤
    ∑ d ∈ Finset.Icc k n, layerSum O v0 d / ((d : ℝ) ^ 3) := by
  let G := Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card)
  calc ∑ x ∈ G, visitProb O v0 x * ∑ u ∈ G, transPow O s x u / ((outIdx O u).card : ℝ) ^ 3
      = ∑ x ∈ G, ∑ u ∈ G, visitProb O v0 x * transPow O s x u / ((outIdx O u).card : ℝ) ^ 3 := by
        apply Finset.sum_congr rfl; intro x _
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl; intro u _; ring
    _ = ∑ u ∈ G, (∑ x ∈ G, visitProb O v0 x * transPow O s x u) / ((outIdx O u).card : ℝ) ^ 3 := by
        rw [Finset.sum_comm]
        apply Finset.sum_congr rfl; intro u _; rw [Finset.sum_div]
    _ ≤ ∑ u ∈ G, visitProb O v0 u / ((outIdx O u).card : ℝ) ^ 3 := by
        apply Finset.sum_le_sum; intro u _
        apply div_le_div_of_nonneg_right _ (by positivity)
        exact (Finset.sum_le_univ_sum_of_nonneg (fun x =>
          mul_nonneg (visitProb_nonneg O v0 x) (transPow_nonneg O s x u))).trans
          (p_transPow_le O v0 s u)
    _ = ∑ d ∈ Finset.Icc k n, layerSum O v0 d / ((d : ℝ) ^ 3) := by
        have hmaps : ∀ u ∈ G, (outIdx O u).card ∈ Finset.Icc k n := by
          intro u hu; rw [Finset.mem_Icc]
          exact ⟨(Finset.mem_filter.mp hu).2, (Finset.card_le_univ _).trans_eq (Finset.card_fin n)⟩
        rw [← Finset.sum_fiberwise_of_maps_to hmaps]
        apply Finset.sum_congr rfl; intro d hd
        have hdk := (Finset.mem_Icc.mp hd).1
        unfold layerSum
        rw [Finset.sum_div]
        apply Finset.sum_congr _ (fun u hu => by rw [(Finset.mem_filter.mp hu).2])
        ext u; simp only [G, Finset.mem_filter, Finset.mem_univ, true_and]
        exact ⟨fun h => h.2, fun h => ⟨by omega, h⟩⟩

set_option maxHeartbeats 800000 in
private lemma l2_bound_t4 {n k : ℕ} (O : AUSO n) (v0 : Cube n) (hk : 1 ≤ k)
    {lam gam nu : ℝ} (hlam : 0 < lam) (hgam : 0 < gam) (hnu : 0 < nu) (hln : nu / 2 ≤ lam) :
    expSteps O v0 ≤
      lam * 3 + nu * 2 * ((2 ^ n : ℝ) - 1) +
      ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) * (1 + lam * 3) +
      ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
        max 0 (1 + gam * (42 / ((d : ℝ) ^ 3)) - lam +
          (lam - nu / 2) ^ 3 / (12 * nu * gam * (d : ℝ))) := by
  classical
  have hmain := l2_master_bound O v0 hk (m := 2) (by omega)
    (fun d => 42 / ((d : ℝ) ^ 3)) (fun d => by positivity) ?_ hlam hgam hnu hln
  · convert hmain using 2; norm_num
  · let G := Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card)
    let stop4 : (Fin 4 → Fin n) → ℕ := fun σ => if Function.Injective σ then 4 else 2
    let r : Cube n → Cube n → ℝ := fun x w =>
      ∑ σ ∈ Finset.univ.filter (fun σ : Fin 4 → Fin n => walkPos x σ (stop4 σ) = w),
        goodProb O k x σ
    let Estep : ℕ → Cube n → ℝ := fun s x =>
      ∑ u ∈ G, transPow O s x u / ((outIdx O u).card : ℝ) ^ 3
    let Omega : Cube n → ℝ := fun x =>
      14 * Estep 1 x + 12 * Estep 2 x + 16 * Estep 3 x
    have hEstep_nn : ∀ s x, 0 ≤ Estep s x := fun s x =>
      Finset.sum_nonneg (fun u _ => div_nonneg (transPow_nonneg O s x u) (by positivity))
    refine ⟨r, Omega, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · intro x _ w
      exact Finset.sum_nonneg (fun σ _ => goodProb_nonneg O k x σ)
    · intro x _ w hne
      obtain ⟨σ, hσ, hgp⟩ := Finset.exists_ne_zero_of_sum_ne_zero hne
      have hpos : walkPos x σ (stop4 σ) = w := (Finset.mem_filter.mp hσ).2
      have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
      rw [← hpos]
      have hstop_le : stop4 σ ≤ 4 := by dsimp only [stop4]; split_ifs <;> omega
      have hstop_pos : 0 < stop4 σ := by dsimp only [stop4]; split_ifs <;> omega
      have hstop_even : stop4 σ % 2 = 0 := by dsimp only [stop4]; split_ifs <;> omega
      refine ⟨?_, ?_⟩
      · have hp := walkPos_parity x σ (stop4 σ) hstop_le
        simpa [hstop_even] using hp
      · have := walkProb_ne_zero_rank_mono O x σ hwp 0 (stop4 σ) hstop_pos hstop_le
        rwa [walkPos_zero] at this
    · intro x _
      dsimp only [r]
      rw [Finset.sum_fiberwise_of_maps_to (s := (Finset.univ : Finset (Fin 4 → Fin n)))
        (t := (Finset.univ : Finset (Cube n))) (g := fun σ => walkPos x σ (stop4 σ))
        (fun _ _ => Finset.mem_univ _)]
      unfold hitProb; ring
    · intro x hx
      dsimp only [r]
      have hrewrite :
          ∑ w : Cube n,
            (∑ σ ∈ Finset.univ.filter (fun σ : Fin 4 → Fin n => walkPos x σ (stop4 σ) = w),
              goodProb O k x σ) * (phiParity O (parity x) w - phiParity O (parity x) x) =
          ∑ σ : Fin 4 → Fin n,
            goodProb O k x σ *
              (phiParity O (parity x) (walkPos x σ (stop4 σ)) - phiParity O (parity x) x) := by
        have h1 : ∀ w : Cube n,
            (∑ σ ∈ Finset.univ.filter (fun σ : Fin 4 → Fin n => walkPos x σ (stop4 σ) = w),
              goodProb O k x σ) * (phiParity O (parity x) w - phiParity O (parity x) x) =
            ∑ σ ∈ Finset.univ.filter (fun σ : Fin 4 → Fin n => walkPos x σ (stop4 σ) = w),
              goodProb O k x σ *
                (phiParity O (parity x) (walkPos x σ (stop4 σ)) - phiParity O (parity x) x) := by
          intro w; rw [Finset.sum_mul]
          apply Finset.sum_congr rfl; intro σ hσ; rw [(Finset.mem_filter.mp hσ).2]
        rw [Finset.sum_congr rfl (fun w _ => h1 w)]
        exact Finset.sum_fiberwise_of_maps_to (fun _ _ => Finset.mem_univ _) _
      rw [hrewrite]
      exact goodProb_stop_le_abs_jump O hk hx stop4 (fun σ _ => by dsimp only [stop4]; split_ifs <;> omega)
    · intro x _
      dsimp only [Omega]
      linarith [hEstep_nn 1 x, hEstep_nn 2 x, hEstep_nn 3 x]
    · -- Core pointwise L² bound: d(x) * ∑ w, (r x w)^2 ≤ 14 E_1 + 12 E_2 + 16 E_3!
      intro x hx
      have hd_pos : (0 : ℝ) < ((outIdx O x).card : ℝ) := Nat.cast_pos.mpr (by omega)
      -- Split ∑ w, (r x w)^2 into hammingCard = 4 and hammingCard = 2 (others have r x w = 0)
      let W4 := Finset.univ.filter (fun w : Cube n => hammingCard x w = 4)
      let W2 := Finset.univ.filter (fun w : Cube n => hammingCard x w = 2)
      have hdisjW : Disjoint W4 W2 := by
        rw [Finset.disjoint_left]; intro w h4 h2
        have h4' := (Finset.mem_filter.mp h4).2
        have h2' := (Finset.mem_filter.mp h2).2
        omega
      have hr_zero_other : ∀ w : Cube n, w ∉ W4 ∪ W2 → r x w = 0 := by
        intro w hnot
        dsimp only [r]
        apply Finset.sum_eq_zero; intro σ hσ
        by_contra hgp
        have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
        have hpos : walkPos x σ (stop4 σ) = w := (Finset.mem_filter.mp hσ).2
        by_cases hinj : Function.Injective σ
        · have h4 : hammingCard x w = 4 := by
            rw [← hpos]; simp only [stop4, hinj, ↓reduceIte]
            exact hammingCard_walkPos_inj x σ hinj
          exact hnot (Finset.mem_union_left _ (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h4⟩))
        · have hne01 : σ 1 ≠ σ 0 := walkProb_ne_zero_ne_succ O hwp (s := 0) (by omega)
          let τ : Fin 2 → Fin n := fun i => σ ⟨i.1, by omega⟩
          have hτ_inj : Function.Injective τ := by
            intro a b hab
            fin_cases a <;> fin_cases b
            · rfl
            · exact absurd hab.symm hne01
            · exact absurd hab hne01
            · rfl
          have hpos2 : walkPos x τ 2 = w := by
            rw [← hpos]; simp only [stop4, hinj, ↓reduceIte, walkPos, tail_zero_eq_one, τ]
            rfl
          have h2 : hammingCard x w = 2 := by
            rw [← hpos2]; exact hammingCard_walkPos_inj x τ hτ_inj
          exact hnot (Finset.mem_union_right _ (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h2⟩))
      have hsum_split :
          ∑ w : Cube n, (r x w) ^ 2 =
            (∑ w ∈ W4, (r x w) ^ 2) + (∑ w ∈ W2, (r x w) ^ 2) := by
        rw [← Finset.sum_union hdisjW]
        symm
        apply Finset.sum_subset (Finset.subset_univ _)
        intro w _ hnot
        rw [hr_zero_other w hnot]; ring
      -- Part 1: Bound d(x) * ∑ w ∈ W4, (r x w)^2 ≤ 8 * (E_1 + E_2 + E_3)
      have hPart1 :
          ((outIdx O x).card : ℝ) * ∑ w ∈ W4, (r x w) ^ 2 ≤
            8 * Estep 1 x + 8 * Estep 2 x + 8 * Estep 3 x := by
        have hsq4 : ∀ w ∈ W4, (r x w) ^ 2 ≤
            24 * ∑ σ ∈ Finset.univ.filter (fun σ : Fin 4 → Fin n => walkPos x σ 4 = w),
              (goodProb O k x σ) ^ 2 := by
          intro w hw
          have hw4 : hammingCard x w = 4 := (Finset.mem_filter.mp hw).2
          let S4 := Finset.univ.filter (fun σ : Fin 4 → Fin n =>
            Function.Injective σ ∧ walkPos x σ 4 = w)
          have hr_eq : r x w = ∑ σ ∈ S4, goodProb O k x σ := by
            dsimp only [r]
            symm
            apply Finset.sum_subset
            · intro σ hσ
              obtain ⟨hinj, hp4⟩ := (Finset.mem_filter.mp hσ).2
              exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, by simp [stop4, hinj, hp4]⟩
            · intro σ hσ hnot
              by_contra hgp
              have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
              have hpos : walkPos x σ (stop4 σ) = w := (Finset.mem_filter.mp hσ).2
              by_cases hinj : Function.Injective σ
              · have hp4 : walkPos x σ 4 = w := by simpa [stop4, hinj] using hpos
                exact hnot (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hinj, hp4⟩)
              · have hne01 : σ 1 ≠ σ 0 := walkProb_ne_zero_ne_succ O hwp (s := 0) (by omega)
                let τ : Fin 2 → Fin n := fun i => σ ⟨i.1, by omega⟩
                have hτ_inj : Function.Injective τ := by
                  intro a b hab
                  fin_cases a <;> fin_cases b
                  · rfl
                  · exact absurd hab.symm hne01
                  · exact absurd hab hne01
                  · rfl
                have hpos2 : walkPos x τ 2 = w := by
                  rw [← hpos]; simp only [stop4, hinj, ↓reduceIte, walkPos, tail_zero_eq_one, τ]
                  rfl
                have h2 : hammingCard x w = 2 := by
                  rw [← hpos2]; exact hammingCard_walkPos_inj x τ hτ_inj
                omega
          rw [hr_eq]
          have hcs := Finset.sum_mul_sq_le_sq_mul_sq S4 (fun _ => (1 : ℝ)) (fun σ => goodProb O k x σ)
          have hcard : (S4.card : ℝ) ≤ 24 := by
            have := card_inj_walks_le_factorial (L := 4) x w
            exact_mod_cast this
          calc (∑ σ ∈ S4, goodProb O k x σ) ^ 2
              ≤ (S4.card : ℝ) * ∑ σ ∈ S4, (goodProb O k x σ) ^ 2 := by simpa using hcs
            _ ≤ 24 * ∑ σ ∈ S4, (goodProb O k x σ) ^ 2 :=
                mul_le_mul_of_nonneg_right hcard (Finset.sum_nonneg (fun _ _ => sq_nonneg _))
            _ ≤ 24 * ∑ σ ∈ Finset.univ.filter (fun σ : Fin 4 → Fin n => walkPos x σ 4 = w),
                  (goodProb O k x σ) ^ 2 := by
                apply mul_le_mul_of_nonneg_left _ (by norm_num)
                apply Finset.sum_le_sum_of_subset_of_nonneg
                · intro σ hσ; simp only [S4, Finset.mem_filter, Finset.mem_univ, true_and] at hσ ⊢
                  exact hσ.2
                · intro _ _ _; exact sq_nonneg _
        have hstep_E : ∀ s : ℕ, 1 ≤ s → s < 4 →
            ∑ σ : Fin 4 → Fin n,
              goodProb O k x σ / ((outIdx O (walkPos x σ s)).card : ℝ) ^ 3 ≤ Estep s x := by
          intro s hs1 hs4
          let f : Cube n → ℝ := fun u => if k ≤ (outIdx O u).card then 1 / ((outIdx O u).card : ℝ) ^ 3 else 0
          have hpt : ∀ σ : Fin 4 → Fin n,
              goodProb O k x σ / ((outIdx O (walkPos x σ s)).card : ℝ) ^ 3 ≤
              walkProb O x σ * f (walkPos x σ s) := by
            intro σ
            by_cases hsg : stayGood O k x σ
            · have hk_s : k ≤ (outIdx O (walkPos x σ s)).card :=
                (stayGood_iff_forall O k x σ).mp hsg s hs1 hs4
              simp only [goodProb, hsg, ↓reduceIte, f, hk_s]; ring_nf; exact le_rfl
            · simp only [goodProb, hsg, ↓reduceIte, zero_div]
              exact mul_nonneg (walkProb_nonneg O x σ) (by dsimp only [f]; split_ifs <;> positivity)
          calc ∑ σ : Fin 4 → Fin n,
                goodProb O k x σ / ((outIdx O (walkPos x σ s)).card : ℝ) ^ 3
              ≤ ∑ σ : Fin 4 → Fin n, walkProb O x σ * f (walkPos x σ s) :=
                Finset.sum_le_sum (fun σ _ => hpt σ)
            _ ≤ ∑ u : Cube n, transPow O s x u * f u :=
                sum_walkProb_at_step O (by omega) x f (fun u => by dsimp only [f]; split_ifs <;> positivity)
            _ = Estep s x := by
                dsimp only [Estep, G, f]
                rw [Finset.sum_filter]
                apply Finset.sum_congr rfl; intro u _; split_ifs <;> ring
        have hpt4 : ∀ σ : Fin 4 → Fin n,
            24 * (((outIdx O x).card : ℝ) * (goodProb O k x σ) ^ 2) ≤
            8 * (goodProb O k x σ / ((outIdx O (walkPos x σ 1)).card : ℝ) ^ 3 +
                 goodProb O k x σ / ((outIdx O (walkPos x σ 2)).card : ℝ) ^ 3 +
                 goodProb O k x σ / ((outIdx O (walkPos x σ 3)).card : ℝ) ^ 3) := by
          intro σ
          by_cases hsg : stayGood O k x σ
          · simp only [goodProb, hsg, ↓reduceIte]
            have hsq := walkProb4_sq_mul_deg O x σ
            have ham := amgm_three
              (a := 1 / ((outIdx O (walkPos x σ 1)).card : ℝ))
              (b := 1 / ((outIdx O (walkPos x σ 2)).card : ℝ))
              (c := 1 / ((outIdx O (walkPos x σ 3)).card : ℝ))
              (by positivity) (by positivity) (by positivity)
            have hmul := mul_le_mul_of_nonneg_left ham (walkProb_nonneg O x σ)
            have hrew : walkProb O x σ /
                (((outIdx O (walkPos x σ 1)).card : ℝ) *
                 ((outIdx O (walkPos x σ 2)).card : ℝ) *
                 ((outIdx O (walkPos x σ 3)).card : ℝ)) =
                walkProb O x σ *
                  ((1 / ((outIdx O (walkPos x σ 1)).card : ℝ)) *
                   (1 / ((outIdx O (walkPos x σ 2)).card : ℝ)) *
                   (1 / ((outIdx O (walkPos x σ 3)).card : ℝ))) := by ring
            have hrhs_eq : 24 * (walkProb O x σ *
                (((1 / ((outIdx O (walkPos x σ 1)).card : ℝ)) ^ 3 +
                  (1 / ((outIdx O (walkPos x σ 2)).card : ℝ)) ^ 3 +
                  (1 / ((outIdx O (walkPos x σ 3)).card : ℝ)) ^ 3) / 3)) =
                8 * (walkProb O x σ / ((outIdx O (walkPos x σ 1)).card : ℝ) ^ 3 +
                     walkProb O x σ / ((outIdx O (walkPos x σ 2)).card : ℝ) ^ 3 +
                     walkProb O x σ / ((outIdx O (walkPos x σ 3)).card : ℝ) ^ 3) := by ring
            linarith
          · simp [goodProb, hsg]
        calc ((outIdx O x).card : ℝ) * ∑ w ∈ W4, (r x w) ^ 2
            ≤ ((outIdx O x).card : ℝ) * ∑ w ∈ W4,
                (24 * ∑ σ ∈ Finset.univ.filter (fun σ : Fin 4 → Fin n => walkPos x σ 4 = w),
                  (goodProb O k x σ) ^ 2) :=
              mul_le_mul_of_nonneg_left (Finset.sum_le_sum (fun w hw => hsq4 w hw)) (le_of_lt hd_pos)
          _ ≤ ((outIdx O x).card : ℝ) * ∑ w : Cube n,
                (24 * ∑ σ ∈ Finset.univ.filter (fun σ : Fin 4 → Fin n => walkPos x σ 4 = w),
                  (goodProb O k x σ) ^ 2) := by
              apply mul_le_mul_of_nonneg_left _ (le_of_lt hd_pos)
              exact Finset.sum_le_univ_sum_of_nonneg (fun w =>
                mul_nonneg (by norm_num) (Finset.sum_nonneg (fun _ _ => sq_nonneg _)))
          _ = ∑ σ : Fin 4 → Fin n, 24 * (((outIdx O x).card : ℝ) * (goodProb O k x σ) ^ 2) := by
              rw [← Finset.mul_sum, Finset.sum_fiberwise_of_maps_to (fun _ _ => Finset.mem_univ _),
                  Finset.mul_sum, Finset.mul_sum]
              apply Finset.sum_congr rfl; intro σ _; ring
          _ ≤ ∑ σ : Fin 4 → Fin n,
                8 * (goodProb O k x σ / ((outIdx O (walkPos x σ 1)).card : ℝ) ^ 3 +
                     goodProb O k x σ / ((outIdx O (walkPos x σ 2)).card : ℝ) ^ 3 +
                     goodProb O k x σ / ((outIdx O (walkPos x σ 3)).card : ℝ) ^ 3) :=
              Finset.sum_le_sum (fun σ _ => hpt4 σ)
          _ = 8 * (∑ σ : Fin 4 → Fin n, goodProb O k x σ / ((outIdx O (walkPos x σ 1)).card : ℝ) ^ 3) +
              8 * (∑ σ : Fin 4 → Fin n, goodProb O k x σ / ((outIdx O (walkPos x σ 2)).card : ℝ) ^ 3) +
              8 * (∑ σ : Fin 4 → Fin n, goodProb O k x σ / ((outIdx O (walkPos x σ 3)).card : ℝ) ^ 3) := by
              rw [← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_add_distrib]; ring
          _ ≤ 8 * Estep 1 x + 8 * Estep 2 x + 8 * Estep 3 x := by
              linarith [hstep_E 1 (by omega) (by omega),
                        hstep_E 2 (by omega) (by omega),
                        hstep_E 3 (by omega) (by omega)]
      -- Part 2: Bound d(x) * ∑ w ∈ W2, (r x w)^2 ≤ 6 E_1 + 4 E_2 + 8 E_3!
      let S2 : Cube n → Finset (Fin 2 → Fin n) := fun w =>
        Finset.univ.filter (fun τ : Fin 2 → Fin n => Function.Injective τ ∧ walkPos x τ 2 = w)
      let r2a : Cube n → ℝ := fun w =>
        ∑ τ ∈ S2 w, ∑ i3 : Fin n, goodProb O k x (mkWalk4 τ (τ 0) i3)
      let r2b : Cube n → ℝ := fun w =>
        ∑ τ ∈ S2 w, ∑ i2 : Fin n,
          (goodProb O k x (mkWalk4 τ i2 (τ 0)) + goodProb O k x (mkWalk4 τ i2 (τ 1)))
      have hr2_le : ∀ w ∈ W2, r x w ≤ r2a w + r2b w := by
        intro w hw
        have hw2 : hammingCard x w = 2 := (Finset.mem_filter.mp hw).2
        dsimp only [r, r2a, r2b]
        rw [Finset.sum_filter, ← (split4Equiv n).symm.sum_comp, Fintype.sum_prod_type]
        simp_rw [Fintype.sum_prod_type]
        have hzero_tau : ∀ τ : Fin 2 → Fin n, τ ∉ S2 w →
            ∑ i2 : Fin n, ∑ i3 : Fin n,
              (if walkPos x (mkWalk4 τ i2 i3) (stop4 (mkWalk4 τ i2 i3)) = w then
                goodProb O k x (mkWalk4 τ i2 i3) else 0) = 0 := by
          intro τ hnot
          apply Finset.sum_eq_zero; intro i2 _
          apply Finset.sum_eq_zero; intro i3 _
          split_ifs with hpos
          · by_contra hgp
            have hwp : walkProb O x (mkWalk4 τ i2 i3) ≠ 0 := fun h => hgp (by simp [goodProb, h])
            by_cases hinj : Function.Injective (mkWalk4 τ i2 i3)
            · have h4 : hammingCard x w = 4 := by
                rw [← hpos]; simp only [stop4, hinj, ↓reduceIte]
                exact hammingCard_walkPos_inj x (mkWalk4 τ i2 i3) hinj
              omega
            · have hne01 : mkWalk4 τ i2 i3 1 ≠ mkWalk4 τ i2 i3 0 :=
                walkProb_ne_zero_ne_succ O hwp (s := 0) (by omega)
              have hτ_inj : Function.Injective τ := by
                intro a b hab
                fin_cases a <;> fin_cases b
                · rfl
                · exact absurd hab.symm hne01
                · exact absurd hab hne01
                · rfl
              have hp2 : walkPos x τ 2 = w := by
                rw [← mkWalk4_walkPos2 x τ i2 i3]
                simpa [stop4, hinj] using hpos
              exact hnot (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hτ_inj, hp2⟩)
          · rfl
        have hsum_S2 :
            ∑ τ : Fin 2 → Fin n, ∑ i2 : Fin n, ∑ i3 : Fin n,
              (if walkPos x (mkWalk4 τ i2 i3) (stop4 (mkWalk4 τ i2 i3)) = w then
                goodProb O k x (mkWalk4 τ i2 i3) else 0) =
            ∑ τ ∈ S2 w, ∑ i2 : Fin n, ∑ i3 : Fin n,
              (if walkPos x (mkWalk4 τ i2 i3) (stop4 (mkWalk4 τ i2 i3)) = w then
                goodProb O k x (mkWalk4 τ i2 i3) else 0) := by
          symm; apply Finset.sum_subset (Finset.subset_univ _)
          intro τ _ hnot; exact hzero_tau τ hnot
        -- Note (split4Equiv n).symm (τ, i2, i3) = mkWalk4 τ i2 i3 by rfl!
        change ∑ τ : Fin 2 → Fin n, ∑ i2 : Fin n, ∑ i3 : Fin n,
          (if walkPos x (mkWalk4 τ i2 i3) (stop4 (mkWalk4 τ i2 i3)) = w then
            goodProb O k x (mkWalk4 τ i2 i3) else 0) ≤ _
        rw [hsum_S2, ← Finset.sum_add_distrib]
        apply Finset.sum_le_sum; intro τ _
        have hinner :
            ∑ i2 : Fin n, ∑ i3 : Fin n,
              (if walkPos x (mkWalk4 τ i2 i3) (stop4 (mkWalk4 τ i2 i3)) = w then
                goodProb O k x (mkWalk4 τ i2 i3) else 0) ≤
            ∑ i2 : Fin n, ∑ i3 : Fin n,
              ((if i2 = τ 0 then goodProb O k x (mkWalk4 τ i2 i3) else 0) +
               ((if i3 = τ 0 then goodProb O k x (mkWalk4 τ i2 i3) else 0) +
                (if i3 = τ 1 then goodProb O k x (mkWalk4 τ i2 i3) else 0))) := by
          apply Finset.sum_le_sum; intro i2 _
          apply Finset.sum_le_sum; intro i3 _
          have hnn := goodProb_nonneg O k x (mkWalk4 τ i2 i3)
          by_cases hpos : walkPos x (mkWalk4 τ i2 i3) (stop4 (mkWalk4 τ i2 i3)) = w
          · rw [if_pos hpos]
            by_cases h20 : i2 = τ 0
            · rw [if_pos h20]
              have ha : 0 ≤ (if i3 = τ 0 then goodProb O k x (mkWalk4 τ i2 i3) else 0) := by split_ifs <;> linarith
              have hb : 0 ≤ (if i3 = τ 1 then goodProb O k x (mkWalk4 τ i2 i3) else 0) := by split_ifs <;> linarith
              linarith
            · by_cases h30 : i3 = τ 0
              · rw [if_pos h30]
                have ha : 0 ≤ (if i2 = τ 0 then goodProb O k x (mkWalk4 τ i2 i3) else 0) := by rw [if_neg h20]
                have hb : 0 ≤ (if i3 = τ 1 then goodProb O k x (mkWalk4 τ i2 i3) else 0) := by split_ifs <;> linarith
                linarith
              · by_cases h31 : i3 = τ 1
                · rw [if_pos h31]
                  have ha : 0 ≤ (if i2 = τ 0 then goodProb O k x (mkWalk4 τ i2 i3) else 0) := by rw [if_neg h20]
                  have hb : 0 ≤ (if i3 = τ 0 then goodProb O k x (mkWalk4 τ i2 i3) else 0) := by rw [if_neg h30]
                  linarith
                · by_cases hgp : goodProb O k x (mkWalk4 τ i2 i3) = 0
                  · simp [hgp]
                  · exfalso
                    have hwp : walkProb O x (mkWalk4 τ i2 i3) ≠ 0 := fun h => hgp (by simp [goodProb, h])
                    have hne01 : τ 1 ≠ τ 0 := by
                      have h := walkProb_ne_zero_ne_succ O hwp (s := 0) (by omega)
                      exact h
                    have hne12 : i2 ≠ τ 1 := by
                      have h := walkProb_ne_zero_ne_succ O hwp (s := 1) (by omega)
                      exact h
                    have hne23 : i3 ≠ i2 := by
                      have h := walkProb_ne_zero_ne_succ O hwp (s := 2) (by omega)
                      exact h
                    have hinj : Function.Injective (mkWalk4 τ i2 i3) := by
                      intro a b hab
                      fin_cases a <;> fin_cases b <;> dsimp only [mkWalk4] at hab <;>
                        first | rfl | exact absurd hab hne01 | exact absurd hab.symm hne01
                              | exact absurd hab hne12 | exact absurd hab.symm hne12
                              | exact absurd hab hne23 | exact absurd hab.symm hne23
                              | exact absurd hab h20 | exact absurd hab.symm h20
                              | exact absurd hab h30 | exact absurd hab.symm h30
                              | exact absurd hab h31 | exact absurd hab.symm h31
                    have h4 : hammingCard x w = 4 := by
                      rw [← hpos]; simp only [stop4, hinj, ↓reduceIte]
                      exact hammingCard_walkPos_inj x (mkWalk4 τ i2 i3) hinj
                    omega
          · rw [if_neg hpos]
            have ha : 0 ≤ (if i2 = τ 0 then goodProb O k x (mkWalk4 τ i2 i3) else 0) := by split_ifs <;> linarith
            have hb : 0 ≤ (if i3 = τ 0 then goodProb O k x (mkWalk4 τ i2 i3) else 0) := by split_ifs <;> linarith
            have hc : 0 ≤ (if i3 = τ 1 then goodProb O k x (mkWalk4 τ i2 i3) else 0) := by split_ifs <;> linarith
            linarith
        refine hinner.trans_eq ?_
        simp_rw [Finset.sum_add_distrib]
        congr 1
        · rw [Finset.sum_comm]
          apply Finset.sum_congr rfl; intro i3 _
          rw [Finset.sum_ite_eq' Finset.univ (τ 0) (fun i2 => goodProb O k x (mkWalk4 τ i2 i3))]
          simp
        · congr 1
          · apply Finset.sum_congr rfl; intro i2 _
            rw [Finset.sum_ite_eq' Finset.univ (τ 0) (fun i3 => goodProb O k x (mkWalk4 τ i2 i3))]
            simp
          · apply Finset.sum_congr rfl; intro i2 _
            rw [Finset.sum_ite_eq' Finset.univ (τ 1) (fun i3 => goodProb O k x (mkWalk4 τ i2 i3))]
            simp
      -- Part 2a: 3 * d(x) * ∑ w ∈ W2, (r2a w)^2 ≤ 2 E_1 + 4 E_2
      have hPart2a :
          3 * (((outIdx O x).card : ℝ) * ∑ w ∈ W2, (r2a w) ^ 2) ≤
            2 * Estep 1 x + 4 * Estep 2 x := by
        have hr2a_sq : ∀ w : Cube n, (r2a w) ^ 2 ≤
            2 * ∑ τ ∈ S2 w,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                (walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 2 else 0) := by
          intro w
          have hτ_le : ∀ τ ∈ S2 w,
              ∑ i3 : Fin n, goodProb O k x (mkWalk4 τ (τ 0) i3) ≤
              if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0 := by
            intro τ _
            let v3 := flipAt (walkPos x τ 2) (τ 0)
            have hi3 : ∀ i3 : Fin n,
                goodProb O k x (mkWalk4 τ (τ 0) i3) ≤
                (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                  walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0) *
                (if i3 ∈ outIdx O v3 then (1 : ℝ) / ((outIdx O v3).card : ℝ) else 0) := by
              intro i3
              unfold goodProb
              by_cases hsg : stayGood O k x (mkWalk4 τ (τ 0) i3)
              · rw [if_pos hsg, mkWalk4_walkProb]
                have hsg' := (mkWalk4_stayGood O k x τ (τ 0) i3).mp hsg
                conv_rhs => rw [if_pos ⟨hsg'.1, hsg'.2.1⟩]
                have h1 : (if τ 0 ∈ outIdx O (walkPos x τ 2) then
                    (1 : ℝ) / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0) ≤
                    (1 : ℝ) / ((outIdx O (walkPos x τ 2)).card : ℝ) := by
                  split_ifs
                  · exact le_rfl
                  · positivity
                have h2 : 0 ≤ (if i3 ∈ outIdx O v3 then (1 : ℝ) / ((outIdx O v3).card : ℝ) else 0) := by
                  split_ifs <;> positivity
                have hmul := mul_le_mul_of_nonneg_right
                  (mul_le_mul_of_nonneg_left h1 (walkProb_nonneg O x τ)) h2
                refine hmul.trans_eq ?_
                ring
              · rw [if_neg hsg]
                apply mul_nonneg
                · split_ifs
                  · exact div_nonneg (walkProb_nonneg O x τ) (Nat.cast_nonneg _)
                  · exact le_rfl
                · split_ifs <;> positivity
            have hsum_i3 : ∑ i3 : Fin n,
                (if i3 ∈ outIdx O v3 then (1 : ℝ) / ((outIdx O v3).card : ℝ) else 0) ≤ 1 := by
              rw [Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
              by_cases h0 : (outIdx O v3).card = 0
              · simp [h0]
              · have hne : ((outIdx O v3).card : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr h0
                rw [mul_one_div_cancel hne]
            calc ∑ i3 : Fin n, goodProb O k x (mkWalk4 τ (τ 0) i3)
                ≤ (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                    walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0) *
                  ∑ i3 : Fin n, (if i3 ∈ outIdx O v3 then (1 : ℝ) / ((outIdx O v3).card : ℝ) else 0) := by
                  rw [Finset.mul_sum]; exact Finset.sum_le_sum (fun i3 _ => hi3 i3)
              _ ≤ (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                    walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0) * 1 := by
                  apply mul_le_mul_of_nonneg_left hsum_i3
                  split_ifs
                  · exact div_nonneg (walkProb_nonneg O x τ) (Nat.cast_nonneg _)
                  · exact le_rfl
              _ = _ := mul_one _
          have hr2a_nn : 0 ≤ r2a w :=
            Finset.sum_nonneg (fun τ _ => Finset.sum_nonneg (fun i3 _ => goodProb_nonneg O k x _))
          have hsum_le : r2a w ≤ ∑ τ ∈ S2 w,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0) :=
            Finset.sum_le_sum hτ_le
          have hsq_le : (r2a w) ^ 2 ≤ (∑ τ ∈ S2 w,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0)) ^ 2 := by
            nlinarith
          have hcs := Finset.sum_mul_sq_le_sq_mul_sq (S2 w) (fun _ => (1 : ℝ))
            (fun τ => if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
              walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0)
          have hcard : ((S2 w).card : ℝ) ≤ 2 := by
            have := card_inj_walks_le_factorial (L := 2) x w
            exact_mod_cast this
          have hsq_ite : ∀ τ : Fin 2 → Fin n,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0) ^ 2 =
              if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                (walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 2 else 0 := fun τ => by
            split_ifs <;> ring
          calc (r2a w) ^ 2
              ≤ ((S2 w).card : ℝ) * ∑ τ ∈ S2 w,
                  (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                    (walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 2 else 0) := by
                refine hsq_le.trans ?_
                have hcs' : (∑ τ ∈ S2 w,
                    (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                      walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0)) ^ 2 ≤
                    ((S2 w).card : ℝ) * ∑ τ ∈ S2 w,
                      (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                        walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ) else 0) ^ 2 := by
                  simpa using hcs
                simpa only [hsq_ite] using hcs'
            _ ≤ 2 * ∑ τ ∈ S2 w,
                  (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                    (walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 2 else 0) :=
                mul_le_mul_of_nonneg_right hcard (Finset.sum_nonneg (fun _ _ => by split_ifs <;> positivity))
        let f1 : Cube n → ℝ := fun u => if k ≤ (outIdx O u).card then 1 / ((outIdx O u).card : ℝ) ^ 3 else 0
        have hpt2a : ∀ τ : Fin 2 → Fin n,
            6 * (((outIdx O x).card : ℝ) *
              (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                (walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 2 else 0)) ≤
            2 * (walkProb O x τ * f1 (walkPos x τ 1)) +
            4 * (walkProb O x τ * f1 (walkPos x τ 2)) := by
          intro τ
          by_cases hcond : k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card
          · rw [if_pos hcond]
            have hp1 : walkPos x τ 1 = flipAt x (τ 0) := by simp [walkPos]
            have hf1_1 : f1 (walkPos x τ 1) = 1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3 := by
              rw [hp1]; dsimp only [f1]; rw [if_pos hcond.1]
            have hf1_2 : f1 (walkPos x τ 2) = 1 / ((outIdx O (walkPos x τ 2)).card : ℝ) ^ 3 := by
              dsimp only [f1]; rw [if_pos hcond.2]
            rw [hf1_1, hf1_2]
            have hsq := walkProb2_sq_mul_deg O x τ
            have ham := amgm_three
              (a := 1 / ((outIdx O (flipAt x (τ 0))).card : ℝ))
              (b := 1 / ((outIdx O (walkPos x τ 2)).card : ℝ))
              (c := 1 / ((outIdx O (walkPos x τ 2)).card : ℝ))
              (by positivity) (by positivity) (by positivity)
            have hmul := mul_le_mul_of_nonneg_left ham (walkProb_nonneg O x τ)
            have hsq' : ((outIdx O x).card : ℝ) * (walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 2 ≤
                walkProb O x τ *
                  ((1 / ((outIdx O (flipAt x (τ 0))).card : ℝ)) *
                   (1 / ((outIdx O (walkPos x τ 2)).card : ℝ)) *
                   (1 / ((outIdx O (walkPos x τ 2)).card : ℝ))) := by
              have hl : ((outIdx O x).card : ℝ) * (walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 2 =
                  (((outIdx O x).card : ℝ) * (walkProb O x τ) ^ 2) / ((outIdx O (walkPos x τ 2)).card : ℝ) ^ 2 := by ring
              have hr : walkProb O x τ *
                  ((1 / ((outIdx O (flipAt x (τ 0))).card : ℝ)) *
                   (1 / ((outIdx O (walkPos x τ 2)).card : ℝ)) *
                   (1 / ((outIdx O (walkPos x τ 2)).card : ℝ))) =
                  (walkProb O x τ / ((outIdx O (flipAt x (τ 0))).card : ℝ)) / ((outIdx O (walkPos x τ 2)).card : ℝ) ^ 2 := by ring
              rw [hl, hr]
              exact div_le_div_of_nonneg_right hsq (sq_nonneg _)
            have hrhs_eq : 6 * (walkProb O x τ *
                (((1 / ((outIdx O (flipAt x (τ 0))).card : ℝ)) ^ 3 +
                  (1 / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 3 +
                  (1 / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 3) / 3)) =
                2 * (walkProb O x τ * (1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3)) +
                4 * (walkProb O x τ * (1 / ((outIdx O (walkPos x τ 2)).card : ℝ) ^ 3)) := by ring
            linarith
          · rw [if_neg hcond, mul_zero, mul_zero]
            have hf1_nn : ∀ u, 0 ≤ f1 u := fun u => by dsimp only [f1]; split_ifs <;> positivity
            linarith [mul_nonneg (walkProb_nonneg O x τ) (hf1_nn (walkPos x τ 1)),
                      mul_nonneg (walkProb_nonneg O x τ) (hf1_nn (walkPos x τ 2))]
        have hE1 : ∑ τ : Fin 2 → Fin n, walkProb O x τ * f1 (walkPos x τ 1) ≤ Estep 1 x := by
          refine (sum_walkProb_at_step O (by omega) x f1 (fun u => by dsimp only [f1]; split_ifs <;> positivity)).trans_eq ?_
          dsimp only [Estep, G, f1]; rw [Finset.sum_filter]
          apply Finset.sum_congr rfl; intro u _; split_ifs <;> ring
        have hE2 : ∑ τ : Fin 2 → Fin n, walkProb O x τ * f1 (walkPos x τ 2) ≤ Estep 2 x := by
          refine (sum_walkProb_at_step O (by omega) x f1 (fun u => by dsimp only [f1]; split_ifs <;> positivity)).trans_eq ?_
          dsimp only [Estep, G, f1]; rw [Finset.sum_filter]
          apply Finset.sum_congr rfl; intro u _; split_ifs <;> ring
        calc 3 * (((outIdx O x).card : ℝ) * ∑ w ∈ W2, (r2a w) ^ 2)
            ≤ 3 * (((outIdx O x).card : ℝ) * ∑ w : Cube n,
                (2 * ∑ τ ∈ Finset.univ.filter (fun τ : Fin 2 → Fin n => walkPos x τ 2 = w),
                  (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                    (walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 2 else 0))) := by
              apply mul_le_mul_of_nonneg_left _ (by norm_num)
              apply mul_le_mul_of_nonneg_left _ (le_of_lt hd_pos)
              refine (Finset.sum_le_sum (fun w _ => (hr2a_sq w).trans ?_)).trans
                (Finset.sum_le_univ_sum_of_nonneg (fun w =>
                  mul_nonneg (by norm_num) (Finset.sum_nonneg (fun _ _ => by split_ifs <;> positivity))))
              apply mul_le_mul_of_nonneg_left _ (by norm_num)
              apply Finset.sum_le_sum_of_subset_of_nonneg
              · intro τ hτ; simp only [S2, Finset.mem_filter, Finset.mem_univ, true_and] at hτ ⊢
                exact hτ.2
              · intro _ _ _; split_ifs <;> positivity
          _ = ∑ τ : Fin 2 → Fin n, 6 * (((outIdx O x).card : ℝ) *
                (if k ≤ (outIdx O (flipAt x (τ 0))).card ∧ k ≤ (outIdx O (walkPos x τ 2)).card then
                  (walkProb O x τ / ((outIdx O (walkPos x τ 2)).card : ℝ)) ^ 2 else 0)) := by
              rw [← Finset.mul_sum, Finset.sum_fiberwise_of_maps_to (fun _ _ => Finset.mem_univ _),
                  Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
              apply Finset.sum_congr rfl; intro τ _; ring
          _ ≤ ∑ τ : Fin 2 → Fin n,
                (2 * (walkProb O x τ * f1 (walkPos x τ 1)) +
                 4 * (walkProb O x τ * f1 (walkPos x τ 2))) :=
              Finset.sum_le_sum (fun τ _ => hpt2a τ)
          _ = 2 * (∑ τ : Fin 2 → Fin n, walkProb O x τ * f1 (walkPos x τ 1)) +
              4 * (∑ τ : Fin 2 → Fin n, walkProb O x τ * f1 (walkPos x τ 2)) := by
              rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
          _ ≤ 2 * Estep 1 x + 4 * Estep 2 x := by linarith
      -- Part 2b: (3/2) * d(x) * ∑ w ∈ W2, (r2b w)^2 ≤ 4 E_1 + 8 E_3
      have hPart2b :
          (3 / 2 : ℝ) * (((outIdx O x).card : ℝ) * ∑ w ∈ W2, (r2b w) ^ 2) ≤
            4 * Estep 1 x + 8 * Estep 3 x := by
        let hG : Cube n → ℝ := fun w => ∑ u ∈ G, transP O w u * (1 / ((outIdx O u).card : ℝ))
        let hG2 : Cube n → ℝ := fun w => ∑ u ∈ G, transP O w u * (1 / ((outIdx O u).card : ℝ)) ^ 2
        have hhG_sq : ∀ w : Cube n, (hG w) ^ 2 ≤ hG2 w := fun w =>
          sum_transP_mul_sq_le O w G (fun u => 1 / ((outIdx O u).card : ℝ)) (fun _ => by positivity)
        have hr2b_sq : ∀ w : Cube n, (r2b w) ^ 2 ≤
            8 * hG2 w * ∑ τ ∈ S2 w,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0) := by
          intro w
          have hτ_le : ∀ τ ∈ S2 w,
              ∑ i2 : Fin n,
                (goodProb O k x (mkWalk4 τ i2 (τ 0)) + goodProb O k x (mkWalk4 τ i2 (τ 1))) ≤
              2 * hG w * (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0) := by
            intro τ hτ
            have hpw : walkPos x τ 2 = w := (Finset.mem_filter.mp hτ).2.2
            have hstep_j : ∀ (i2 j : Fin n),
                goodProb O k x (mkWalk4 τ i2 j) ≤
                (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0) *
                ((if i2 ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                 (if k ≤ (outIdx O (flipAt w i2)).card then
                   (1 : ℝ) / ((outIdx O (flipAt w i2)).card : ℝ) else 0)) := by
              intro i2 j
              unfold goodProb
              by_cases hsg : stayGood O k x (mkWalk4 τ i2 j)
              · rw [if_pos hsg, mkWalk4_walkProb, hpw]
                have hsg' := (mkWalk4_stayGood O k x τ i2 j).mp hsg
                rw [hpw] at hsg'
                conv_rhs => rw [if_pos hsg'.1, if_pos hsg'.2.2]
                have h1 : (if j ∈ outIdx O (flipAt w i2) then
                    (1 : ℝ) / ((outIdx O (flipAt w i2)).card : ℝ) else 0) ≤
                    (1 : ℝ) / ((outIdx O (flipAt w i2)).card : ℝ) := by
                  split_ifs
                  · exact le_rfl
                  · positivity
                have h2 : 0 ≤ walkProb O x τ *
                    (if i2 ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) :=
                  mul_nonneg (walkProb_nonneg O x τ) (by split_ifs <;> positivity)
                have hmul := mul_le_mul_of_nonneg_left h1 h2
                refine hmul.trans_eq ?_
                ring
              · rw [if_neg hsg]
                apply mul_nonneg
                · split_ifs
                  · exact walkProb_nonneg O x τ
                  · exact le_rfl
                · apply mul_nonneg <;> split_ifs <;> positivity
            have hsum_i2 :
                ∑ i2 : Fin n,
                  (if i2 ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                  (if k ≤ (outIdx O (flipAt w i2)).card then
                    (1 : ℝ) / ((outIdx O (flipAt w i2)).card : ℝ) else 0) = hG w := by
              dsimp only [hG, G]
              have hf : ∑ u ∈ Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card),
                  transP O w u * (1 / ((outIdx O u).card : ℝ)) =
                  ∑ u : Cube n, transP O w u *
                    (if k ≤ (outIdx O u).card then 1 / ((outIdx O u).card : ℝ) else 0) := by
                rw [Finset.sum_filter]; apply Finset.sum_congr rfl; intro u _; split_ifs <;> ring
              rw [hf, sum_transP_mul]
              have h1 : ∀ i2 : Fin n,
                  (if i2 ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                  (if k ≤ (outIdx O (flipAt w i2)).card then
                    (1 : ℝ) / ((outIdx O (flipAt w i2)).card : ℝ) else 0) =
                  if i2 ∈ outIdx O w then
                    (1 : ℝ) / ((outIdx O w).card : ℝ) *
                    (if k ≤ (outIdx O (flipAt w i2)).card then
                      (1 : ℝ) / ((outIdx O (flipAt w i2)).card : ℝ) else 0)
                  else 0 := fun i2 => by split_ifs <;> ring
              rw [Finset.sum_congr rfl (fun i2 _ => h1 i2), Finset.sum_ite_mem, Finset.univ_inter,
                  ← Finset.mul_sum]
              ring
            calc ∑ i2 : Fin n,
                  (goodProb O k x (mkWalk4 τ i2 (τ 0)) + goodProb O k x (mkWalk4 τ i2 (τ 1)))
                ≤ ∑ i2 : Fin n,
                    (2 * (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0)) *
                    ((if i2 ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                     (if k ≤ (outIdx O (flipAt w i2)).card then
                       (1 : ℝ) / ((outIdx O (flipAt w i2)).card : ℝ) else 0)) := by
                  apply Finset.sum_le_sum; intro i2 _
                  linarith [hstep_j i2 (τ 0), hstep_j i2 (τ 1)]
              _ = (2 * (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0)) * hG w := by
                  rw [← Finset.mul_sum, hsum_i2]
              _ = 2 * hG w * (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0) := by
                  ring
          have hr2b_nn : 0 ≤ r2b w :=
            Finset.sum_nonneg (fun τ _ => Finset.sum_nonneg (fun i2 _ =>
              add_nonneg (goodProb_nonneg O k x _) (goodProb_nonneg O k x _)))
          have hsum_le : r2b w ≤ 2 * hG w * ∑ τ ∈ S2 w,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0) := by
            rw [Finset.mul_sum]; exact Finset.sum_le_sum hτ_le
          have hsq_le : (r2b w) ^ 2 ≤ (2 * hG w) ^ 2 * (∑ τ ∈ S2 w,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0)) ^ 2 := by
            have h1 : (r2b w) ^ 2 ≤ (2 * hG w * ∑ τ ∈ S2 w,
                (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0)) ^ 2 := by
              nlinarith
            linarith [show (2 * hG w * ∑ τ ∈ S2 w,
                (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0)) ^ 2 =
                (2 * hG w) ^ 2 * (∑ τ ∈ S2 w,
                (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0)) ^ 2 by ring]
          have hcs := Finset.sum_mul_sq_le_sq_mul_sq (S2 w) (fun _ => (1 : ℝ))
            (fun τ => if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0)
          have hcard : ((S2 w).card : ℝ) ≤ 2 := by
            have := card_inj_walks_le_factorial (L := 2) x w
            exact_mod_cast this
          have hsq_ite : ∀ τ : Fin 2 → Fin n,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0) ^ 2 =
              if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0 := fun τ => by
            split_ifs <;> ring
          have hcs2 : (∑ τ ∈ S2 w,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0)) ^ 2 ≤
              2 * ∑ τ ∈ S2 w,
                (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0) := by
            have hcs' : (∑ τ ∈ S2 w,
                (if k ≤ (outIdx O (flipAt x (τ 0))).card then walkProb O x τ else 0)) ^ 2 ≤
                ((S2 w).card : ℝ) * ∑ τ ∈ S2 w,
                  (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0) := by
              simpa [hsq_ite] using hcs
            exact hcs'.trans (mul_le_mul_of_nonneg_right hcard
              (Finset.sum_nonneg (fun _ _ => by split_ifs <;> positivity)))
          have hhG2_le : (2 * hG w) ^ 2 ≤ 4 * hG2 w := by
            have := hhG_sq w; linarith [show (2 * hG w) ^ 2 = 4 * (hG w) ^ 2 by ring]
          have hsum_nn : 0 ≤ ∑ τ ∈ S2 w,
              (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0) :=
            Finset.sum_nonneg (fun _ _ => by split_ifs <;> positivity)
          calc (r2b w) ^ 2
              ≤ (2 * hG w) ^ 2 * (2 * ∑ τ ∈ S2 w,
                  (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0)) :=
                hsq_le.trans (mul_le_mul_of_nonneg_left hcs2 (sq_nonneg _))
            _ ≤ (4 * hG2 w) * (2 * ∑ τ ∈ S2 w,
                  (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0)) :=
                mul_le_mul_of_nonneg_right hhG2_le (by positivity)
            _ = 8 * hG2 w * ∑ τ ∈ S2 w,
                  (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0) := by
                ring
        let f1 : Cube n → ℝ := fun u => if k ≤ (outIdx O u).card then 1 / ((outIdx O u).card : ℝ) ^ 3 else 0
        let g3 : Cube n → ℝ := fun w => ∑ u ∈ G, transP O w u / ((outIdx O u).card : ℝ) ^ 3
        have hpt2b : ∀ τ : Fin 2 → Fin n,
            12 * hG2 (walkPos x τ 2) * (((outIdx O x).card : ℝ) *
              (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0)) ≤
            4 * (walkProb O x τ * f1 (walkPos x τ 1)) +
            8 * (walkProb O x τ * g3 (walkPos x τ 2)) := by
          intro τ
          by_cases hk1 : k ≤ (outIdx O (flipAt x (τ 0))).card
          · rw [if_pos hk1]
            have hp1 : walkPos x τ 1 = flipAt x (τ 0) := by simp [walkPos]
            have hf1_1 : f1 (walkPos x τ 1) = 1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3 := by
              rw [hp1]; dsimp only [f1]; rw [if_pos hk1]
            rw [hf1_1]
            have hsq := walkProb2_sq_mul_deg O x τ
            have hhG2_nn : 0 ≤ hG2 (walkPos x τ 2) :=
              Finset.sum_nonneg (fun u _ => mul_nonneg (transP_nonneg O _ u) (sq_nonneg _))
            have h1 : 12 * hG2 (walkPos x τ 2) * (((outIdx O x).card : ℝ) * (walkProb O x τ) ^ 2) ≤
                12 * hG2 (walkPos x τ 2) * (walkProb O x τ / ((outIdx O (flipAt x (τ 0))).card : ℝ)) :=
              mul_le_mul_of_nonneg_left hsq (by positivity)
            refine h1.trans ?_
            have hexp :
                12 * hG2 (walkPos x τ 2) * (walkProb O x τ / ((outIdx O (flipAt x (τ 0))).card : ℝ)) =
                ∑ u ∈ G, 12 * walkProb O x τ * transP O (walkPos x τ 2) u *
                  ((1 / ((outIdx O (flipAt x (τ 0))).card : ℝ)) *
                   (1 / ((outIdx O u).card : ℝ)) *
                   (1 / ((outIdx O u).card : ℝ))) := by
              dsimp only [hG2]
              rw [Finset.mul_sum, Finset.sum_mul]
              apply Finset.sum_congr rfl; intro u _; ring
            rw [hexp]
            have hsum_am :
                ∑ u ∈ G, 12 * walkProb O x τ * transP O (walkPos x τ 2) u *
                  ((1 / ((outIdx O (flipAt x (τ 0))).card : ℝ)) *
                   (1 / ((outIdx O u).card : ℝ)) *
                   (1 / ((outIdx O u).card : ℝ))) ≤
                ∑ u ∈ G, (4 * walkProb O x τ * transP O (walkPos x τ 2) u *
                    (1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3) +
                  8 * walkProb O x τ * (transP O (walkPos x τ 2) u / ((outIdx O u).card : ℝ) ^ 3)) := by
              apply Finset.sum_le_sum; intro u _
              have ham := amgm_three
                (a := 1 / ((outIdx O (flipAt x (τ 0))).card : ℝ))
                (b := 1 / ((outIdx O u).card : ℝ))
                (c := 1 / ((outIdx O u).card : ℝ))
                (by positivity) (by positivity) (by positivity)
              have hc : 0 ≤ 12 * walkProb O x τ * transP O (walkPos x τ 2) u :=
                mul_nonneg (mul_nonneg (by norm_num) (walkProb_nonneg O x τ)) (transP_nonneg O _ u)
              have hmul := mul_le_mul_of_nonneg_left ham hc
              linarith [show 12 * walkProb O x τ * transP O (walkPos x τ 2) u *
                  (((1 / ((outIdx O (flipAt x (τ 0))).card : ℝ)) ^ 3 +
                    (1 / ((outIdx O u).card : ℝ)) ^ 3 +
                    (1 / ((outIdx O u).card : ℝ)) ^ 3) / 3) =
                  4 * walkProb O x τ * transP O (walkPos x τ 2) u *
                    (1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3) +
                  8 * walkProb O x τ * (transP O (walkPos x τ 2) u / ((outIdx O u).card : ℝ) ^ 3) by ring]
            refine hsum_am.trans ?_
            rw [Finset.sum_add_distrib]
            have hpartA :
                ∑ u ∈ G, 4 * walkProb O x τ * transP O (walkPos x τ 2) u *
                  (1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3) ≤
                4 * (walkProb O x τ * (1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3)) := by
              have hfac :
                  ∑ u ∈ G, 4 * walkProb O x τ * transP O (walkPos x τ 2) u *
                    (1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3) =
                  (∑ u ∈ G, transP O (walkPos x τ 2) u) *
                    (4 * (walkProb O x τ * (1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3))) := by
                rw [Finset.sum_mul]; apply Finset.sum_congr rfl; intro u _; ring
              rw [hfac]
              have hle1 : ∑ u ∈ G, transP O (walkPos x τ 2) u ≤ 1 :=
                (Finset.sum_le_univ_sum_of_nonneg (fun u => transP_nonneg O _ u)).trans
                  (sum_transP_le_one O _)
              have hnn : 0 ≤ 4 * (walkProb O x τ * (1 / ((outIdx O (flipAt x (τ 0))).card : ℝ) ^ 3)) :=
                mul_nonneg (by norm_num) (mul_nonneg (walkProb_nonneg O x τ) (by positivity))
              nlinarith
            have hpartB :
                ∑ u ∈ G, 8 * walkProb O x τ * (transP O (walkPos x τ 2) u / ((outIdx O u).card : ℝ) ^ 3) =
                8 * (walkProb O x τ * g3 (walkPos x τ 2)) := by
              dsimp only [g3]; rw [← Finset.mul_sum]; ring
            linarith
          · rw [if_neg hk1, mul_zero, mul_zero]
            have hf1_nn : ∀ u, 0 ≤ f1 u := fun u => by dsimp only [f1]; split_ifs <;> positivity
            have hg3_nn : ∀ w, 0 ≤ g3 w := fun w =>
              Finset.sum_nonneg (fun u _ => div_nonneg (transP_nonneg O w u) (by positivity))
            linarith [mul_nonneg (walkProb_nonneg O x τ) (hf1_nn (walkPos x τ 1)),
                      mul_nonneg (walkProb_nonneg O x τ) (hg3_nn (walkPos x τ 2))]
        have hE1 : ∑ τ : Fin 2 → Fin n, walkProb O x τ * f1 (walkPos x τ 1) ≤ Estep 1 x := by
          refine (sum_walkProb_at_step O (by omega) x f1 (fun u => by dsimp only [f1]; split_ifs <;> positivity)).trans_eq ?_
          dsimp only [Estep, G, f1]; rw [Finset.sum_filter]
          apply Finset.sum_congr rfl; intro u _; split_ifs <;> ring
        have hE3 : ∑ τ : Fin 2 → Fin n, walkProb O x τ * g3 (walkPos x τ 2) = Estep 3 x := by
          rw [sum_walkProb_mul O x g3]
          dsimp only [g3, Estep]
          simp_rw [Finset.mul_sum]
          rw [Finset.sum_comm]
          apply Finset.sum_congr rfl; intro u _
          have : ∑ w : Cube n, transPow O 2 x w * (transP O w u / ((outIdx O u).card : ℝ) ^ 3) =
              (∑ w : Cube n, transPow O 2 x w * transP O w u) / ((outIdx O u).card : ℝ) ^ 3 := by
            rw [Finset.sum_div]; apply Finset.sum_congr rfl; intro w _; ring
          rw [this, ← transPow_succ_right]
        calc (3 / 2 : ℝ) * (((outIdx O x).card : ℝ) * ∑ w ∈ W2, (r2b w) ^ 2)
            ≤ (3 / 2 : ℝ) * (((outIdx O x).card : ℝ) * ∑ w : Cube n,
                (8 * hG2 w * ∑ τ ∈ Finset.univ.filter (fun τ : Fin 2 → Fin n => walkPos x τ 2 = w),
                  (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0))) := by
              apply mul_le_mul_of_nonneg_left _ (by norm_num)
              apply mul_le_mul_of_nonneg_left _ (le_of_lt hd_pos)
              refine (Finset.sum_le_sum (fun w _ => (hr2b_sq w).trans ?_)).trans
                (Finset.sum_le_univ_sum_of_nonneg (fun w =>
                  mul_nonneg (mul_nonneg (by norm_num)
                    (Finset.sum_nonneg (fun u _ => mul_nonneg (transP_nonneg O w u) (sq_nonneg _))))
                    (Finset.sum_nonneg (fun _ _ => by split_ifs <;> positivity))))
              apply mul_le_mul_of_nonneg_left _
                (mul_nonneg (by norm_num)
                  (Finset.sum_nonneg (fun u _ => mul_nonneg (transP_nonneg O w u) (sq_nonneg _))))
              apply Finset.sum_le_sum_of_subset_of_nonneg
              · intro τ hτ; simp only [S2, Finset.mem_filter, Finset.mem_univ, true_and] at hτ ⊢
                exact hτ.2
              · intro _ _ _; split_ifs <;> positivity
          _ = ∑ τ : Fin 2 → Fin n, 12 * hG2 (walkPos x τ 2) * (((outIdx O x).card : ℝ) *
                (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0)) := by
              have hrew : ∀ w : Cube n,
                  (3 / 2 : ℝ) * (((outIdx O x).card : ℝ) *
                    (8 * hG2 w * ∑ τ ∈ Finset.univ.filter (fun τ : Fin 2 → Fin n => walkPos x τ 2 = w),
                      (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0))) =
                  ∑ τ ∈ Finset.univ.filter (fun τ : Fin 2 → Fin n => walkPos x τ 2 = w),
                    12 * hG2 (walkPos x τ 2) * (((outIdx O x).card : ℝ) *
                      (if k ≤ (outIdx O (flipAt x (τ 0))).card then (walkProb O x τ) ^ 2 else 0)) := by
                intro w; rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
                apply Finset.sum_congr rfl; intro τ hτ
                rw [(Finset.mem_filter.mp hτ).2]; ring
              rw [Finset.mul_sum, Finset.mul_sum, Finset.sum_congr rfl (fun w _ => hrew w)]
              exact Finset.sum_fiberwise_of_maps_to (fun _ _ => Finset.mem_univ _) _
          _ ≤ ∑ τ : Fin 2 → Fin n,
                (4 * (walkProb O x τ * f1 (walkPos x τ 1)) +
                 8 * (walkProb O x τ * g3 (walkPos x τ 2))) :=
              Finset.sum_le_sum (fun τ _ => hpt2b τ)
          _ = 4 * (∑ τ : Fin 2 → Fin n, walkProb O x τ * f1 (walkPos x τ 1)) +
              8 * (∑ τ : Fin 2 → Fin n, walkProb O x τ * g3 (walkPos x τ 2)) := by
              rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
          _ ≤ 4 * Estep 1 x + 8 * Estep 3 x := by linarith
      -- Combine Part 1, Part 2a, Part 2b using (r2a + r2b)^2 ≤ 3 r2a^2 + (3/2) r2b^2!
      have hPart2 :
          ((outIdx O x).card : ℝ) * ∑ w ∈ W2, (r x w) ^ 2 ≤
            6 * Estep 1 x + 4 * Estep 2 x + 8 * Estep 3 x := by
        have hsq2 : ∑ w ∈ W2, (r x w) ^ 2 ≤
            3 * (∑ w ∈ W2, (r2a w) ^ 2) + (3 / 2 : ℝ) * (∑ w ∈ W2, (r2b w) ^ 2) := by
          rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
          apply Finset.sum_le_sum; intro w hw
          have hr_nn : 0 ≤ r x w :=
            Finset.sum_nonneg (fun _ _ => goodProb_nonneg O k x _)
          have hle := hr2_le w hw
          nlinarith [sq_nonneg (2 * r2a w - r2b w)]
        have hmul := mul_le_mul_of_nonneg_left hsq2 (le_of_lt hd_pos)
        linarith
      rw [hsum_split, mul_add]
      dsimp only [Omega]
      linarith
    · -- Global budget for Omega: 14 E_1 + 12 E_2 + 16 E_3 ≤ 42 * ∑ layerSum / d^3!
      dsimp only [Omega]
      have h1 := E_step_global_budget O v0 (k := k) (s := 1)
      have h2 := E_step_global_budget O v0 (k := k) (s := 2)
      have h3 := E_step_global_budget O v0 (k := k) (s := 3)
      have hsplit :
          ∑ x ∈ G, visitProb O v0 x * (14 * Estep 1 x + 12 * Estep 2 x + 16 * Estep 3 x) =
          14 * (∑ x ∈ G, visitProb O v0 x * Estep 1 x) +
          12 * (∑ x ∈ G, visitProb O v0 x * Estep 2 x) +
          16 * (∑ x ∈ G, visitProb O v0 x * Estep 3 x) := by
        rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum,
            ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
        apply Finset.sum_congr rfl; intro x _; ring
      have hrhs :
          42 * ∑ d ∈ Finset.Icc k n, layerSum O v0 d / ((d : ℝ) ^ 3) =
          ∑ d ∈ Finset.Icc k n, layerSum O v0 d * (42 / ((d : ℝ) ^ 3)) := by
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl; intro d _; ring
      rw [hsplit, ← hrhs]
      linarith

/-! ## Section 5: Halved-Budget Zero-Waste L∞ Engine (Regimes 4, 5, and 6) -/

private def hasRepeatBefore {n t : ℕ} (σ : Fin t → Fin n) (L : ℕ) : Prop :=
  ∃ (a b : Fin t), a.1 < b.1 ∧ b.1 < L ∧ σ a = σ b

private instance instDecidableHasRepeatBefore {n t : ℕ} (σ : Fin t → Fin n) (L : ℕ) :
    Decidable (hasRepeatBefore σ L) := by
  unfold hasRepeatBefore
  infer_instance

private lemma hasRepeatBefore_mono {n t : ℕ} {σ : Fin t → Fin n} {L1 L2 : ℕ}
    (hL : L1 ≤ L2) (h : hasRepeatBefore σ L1) : hasRepeatBefore σ L2 := by
  rcases h with ⟨a, b, hab, hb, heq⟩
  exact ⟨a, b, hab, by omega, heq⟩

private lemma not_hasRepeatBefore_iff_inj {n t : ℕ} (σ : Fin t → Fin n) :
    ¬ hasRepeatBefore σ t ↔ Function.Injective σ := by
  constructor
  · intro h a b hab
    by_contra hne
    rcases lt_or_gt_of_ne (Fin.val_ne_of_ne hne) with hlt | hgt
    · exact h ⟨a, b, hlt, b.2, hab⟩
    · exact h ⟨b, a, hgt, a.2, hab.symm⟩
  · intro hinj ⟨a, b, hab, _, heq⟩
    have := hinj heq
    exact absurd (congrArg Fin.val this) (ne_of_lt hab)

private lemma not_hasRepeatBefore_two {n t : ℕ} (O : AUSO n) {x : Cube n}
    {σ : Fin t → Fin n} (hwp : walkProb O x σ ≠ 0) : ¬ hasRepeatBefore σ 2 := by
  rintro ⟨a, b, hab, hb, heq⟩
  have ha0 : a.1 = 0 := by omega
  have hb1 : b.1 = 1 := by omega
  have ht2 : 1 < t := by have := b.2; omega
  have ha_eq : a = ⟨0, by omega⟩ := Fin.ext ha0
  have hb_eq : b = ⟨1, ht2⟩ := Fin.ext hb1
  have h1 : σ a = σ ⟨0, by omega⟩ := congrArg σ ha_eq
  have h2 : σ b = σ ⟨1, ht2⟩ := congrArg σ hb_eq
  exact walkProb_ne_zero_ne_succ O hwp (s := 0) ht2 (h2.symm.trans (heq.symm.trans h1))

private def zwStopAux {n t : ℕ} (σ : Fin t → Fin n) : ℕ → ℕ
  | 0 => 0
  | r + 1 => if hasRepeatBefore σ (2 * r + 2) then zwStopAux σ r else 2 * (r + 1)

private lemma zwStopAux_le {n t : ℕ} (σ : Fin t → Fin n) :
    ∀ m, zwStopAux σ m ≤ 2 * m
  | 0 => by simp [zwStopAux]
  | r + 1 => by
      dsimp only [zwStopAux]
      split_ifs
      · have := zwStopAux_le σ r; omega
      · omega

private lemma zwStopAux_even {n t : ℕ} (σ : Fin t → Fin n) :
    ∀ m, zwStopAux σ m % 2 = 0
  | 0 => by simp [zwStopAux]
  | r + 1 => by
      dsimp only [zwStopAux]
      split_ifs
      · exact zwStopAux_even σ r
      · omega

private lemma zwStopAux_pos {n t : ℕ} {σ : Fin t → Fin n} (h2 : ¬ hasRepeatBefore σ 2) :
    ∀ m, 1 ≤ m → 2 ≤ zwStopAux σ m
  | 0, hm => by omega
  | 1, _ => by simp [zwStopAux, h2]
  | r + 2, _ => by
      change 2 ≤ if hasRepeatBefore σ (2 * (r + 1) + 2) then zwStopAux σ (r + 1) else 2 * (r + 2)
      by_cases h : hasRepeatBefore σ (2 * (r + 1) + 2)
      · rw [if_pos h]; exact zwStopAux_pos h2 (r + 1) (by omega)
      · rw [if_neg h]; omega

private lemma zwStopAux_eq_top_iff {n t : ℕ} (σ : Fin t → Fin n) {m : ℕ} (hm : 1 ≤ m) :
    zwStopAux σ m = 2 * m ↔ ¬ hasRepeatBefore σ (2 * m) := by
  obtain ⟨r, rfl⟩ : ∃ r, m = r + 1 := ⟨m - 1, by omega⟩
  dsimp only [zwStopAux]
  by_cases h : hasRepeatBefore σ (2 * r + 2)
  · rw [if_pos h]
    have hle := zwStopAux_le σ r
    have heq : 2 * (r + 1) = 2 * r + 2 := by omega
    rw [heq]
    exact ⟨fun he => by omega, fun hn => absurd h hn⟩
  · rw [if_neg h]
    have heq : 2 * (r + 1) = 2 * r + 2 := by omega
    rw [heq]
    exact ⟨fun _ => h, fun _ => rfl⟩

private lemma zwStopAux_le_iff {n t : ℕ} {σ : Fin t → Fin n} :
    ∀ m R, 1 ≤ R → R < m → (zwStopAux σ m ≤ 2 * R ↔ hasRepeatBefore σ (2 * R + 2))
  | 0, _, _, hRm => by omega
  | m' + 1, R, hR1, hRm => by
      dsimp only [zwStopAux]
      by_cases hEq : R = m'
      · subst hEq
        by_cases h : hasRepeatBefore σ (2 * R + 2)
        · rw [if_pos h]
          exact ⟨fun _ => h, fun _ => zwStopAux_le σ R⟩
        · rw [if_neg h]
          exact ⟨fun hle => by omega, fun h' => absurd h' h⟩
      · have hRlt : R < m' := by omega
        by_cases h : hasRepeatBefore σ (2 * m' + 2)
        · rw [if_pos h]
          exact zwStopAux_le_iff m' R hR1 hRlt
        · rw [if_neg h]
          constructor
          · intro hle; omega
          · intro hR
            exact absurd (hasRepeatBefore_mono (by omega) hR) h

private lemma zwStopAux_eq_mid_iff {n t : ℕ} {σ : Fin t → Fin n}
    (h2 : ¬ hasRepeatBefore σ 2) :
    ∀ m r, 1 ≤ r → r < m →
      (zwStopAux σ m = 2 * r ↔ ¬ hasRepeatBefore σ (2 * r) ∧ hasRepeatBefore σ (2 * r + 2))
  | 0, _, _, hrm => by omega
  | m' + 1, r, hr1, hrm => by
      dsimp only [zwStopAux]
      by_cases hEq : r = m'
      · subst hEq
        by_cases h : hasRepeatBefore σ (2 * r + 2)
        · rw [if_pos h, zwStopAux_eq_top_iff σ hr1]
          exact ⟨fun hn => ⟨hn, h⟩, fun p => p.1⟩
        · rw [if_neg h]
          exact ⟨fun he => by omega, fun p => absurd p.2 h⟩
      · have hrlt : r < m' := by omega
        by_cases h : hasRepeatBefore σ (2 * m' + 2)
        · rw [if_pos h]
          exact zwStopAux_eq_mid_iff h2 m' r hr1 hrlt
        · rw [if_neg h]
          exact ⟨fun he => by omega, fun p => absurd (hasRepeatBefore_mono (by omega) p.2) h⟩

/-! ### Prefix splitting (`appendWalk`) and `walkProb` upper bound -/

private def appendWalk {n : ℕ} :
    ∀ {a b : ℕ}, (Fin a → Fin n) → (Fin b → Fin n) → (Fin (a + b) → Fin n)
  | 0, _, _, ρ => fun k => ρ ⟨k.1, by have := k.2; omega⟩
  | a + 1, b, τ, ρ => fun k =>
      if h : k.1 = 0 then τ 0
      else appendWalk (Fin.tail τ) ρ ⟨k.1 - 1, by have := k.2; omega⟩

private lemma appendWalk_left {n : ℕ} :
    ∀ {a b : ℕ} (τ : Fin a → Fin n) (ρ : Fin b → Fin n) (i : Fin a),
      appendWalk τ ρ ⟨i.1, by omega⟩ = τ i
  | 0, _, _, _, i => Fin.elim0 i
  | a + 1, b, τ, ρ, i => by
      refine Fin.cases ?_ ?_ i
      · simp [appendWalk]
      · intro j
        simp only [appendWalk, Fin.val_succ, Nat.succ_ne_zero, ↓reduceDIte, Nat.add_sub_cancel]
        exact appendWalk_left (Fin.tail τ) ρ j

private lemma appendWalk_right {n : ℕ} :
    ∀ {a b : ℕ} (τ : Fin a → Fin n) (ρ : Fin b → Fin n) (j : Fin b),
      appendWalk τ ρ ⟨a + j.1, by omega⟩ = ρ j
  | 0, _, _, ρ, j => by simp [appendWalk]
  | a + 1, b, τ, ρ, j => by
      simp only [appendWalk, show a + 1 + j.1 ≠ 0 by omega, ↓reduceDIte,
        show a + 1 + j.1 - 1 = a + j.1 by omega]
      exact appendWalk_right (Fin.tail τ) ρ j

private def splitWalk {n : ℕ} (a b : ℕ) :
    (Fin (a + b) → Fin n) ≃ (Fin a → Fin n) × (Fin b → Fin n) where
  toFun σ := (fun i => σ ⟨i.1, by omega⟩, fun j => σ ⟨a + j.1, by omega⟩)
  invFun p := appendWalk p.1 p.2
  left_inv σ := by
    funext k
    by_cases h : k.1 < a
    · exact appendWalk_left (fun i => σ ⟨i.1, by omega⟩) (fun j => σ ⟨a + j.1, by omega⟩) ⟨k.1, h⟩
    · have hk : k = ⟨a + (k.1 - a), by omega⟩ := Fin.ext (by dsimp; omega)
      let τ : Fin a → Fin n := fun i => σ ⟨i.1, by omega⟩
      let ρ : Fin b → Fin n := fun j => σ ⟨a + j.1, by omega⟩
      change appendWalk τ ρ k = σ k
      conv_lhs => rw [hk]
      have hres := appendWalk_right τ ρ ⟨k.1 - a, by omega⟩
      simpa [ρ, ← hk] using hres
  right_inv p := by
    rcases p with ⟨τ, ρ⟩
    refine Prod.ext ?_ ?_
    · funext i; exact appendWalk_left τ ρ i
    · funext j; exact appendWalk_right τ ρ j

private lemma walkPos_step_eq {n t : ℕ} (x : Cube n) (σ : Fin t → Fin n) :
    ∀ (s : ℕ) (hs : s < t), walkPos x σ (s + 1) = flipAt (walkPos x σ s) (σ ⟨s, hs⟩) := by
  induction t generalizing x with
  | zero => intro s hs; omega
  | succ t' ih =>
    intro s hs
    cases s with
    | zero => simp [walkPos, walkPos_zero]
    | succ s' =>
      simp only [walkPos]
      exact ih (flipAt x (σ 0)) (Fin.tail σ) s' (by omega)

private lemma walkPos_appendWalk_le {n : ℕ} :
    ∀ {a b : ℕ} (x : Cube n) (τ : Fin a → Fin n) (ρ : Fin b → Fin n) (s : ℕ),
      s ≤ a → walkPos x (appendWalk τ ρ) s = walkPos x τ s := by
  intro a b x τ ρ s
  induction s with
  | zero => intro _; simp [walkPos_zero]
  | succ s ih =>
    intro hs
    rw [walkPos_step_eq x (appendWalk τ ρ) s (by omega),
        walkPos_step_eq x τ s (by omega), ih (by omega),
        appendWalk_left τ ρ ⟨s, by omega⟩]

private lemma walkPos_appendWalk_add {n : ℕ} :
    ∀ {a b : ℕ} (x : Cube n) (τ : Fin a → Fin n) (ρ : Fin b → Fin n) (s : ℕ),
      s ≤ b → walkPos x (appendWalk τ ρ) (a + s) = walkPos (walkPos x τ a) ρ s := by
  intro a b x τ ρ s
  induction s with
  | zero => intro _; simpa [walkPos_zero] using walkPos_appendWalk_le x τ ρ a le_rfl
  | succ s ih =>
    intro hs
    rw [show a + (s + 1) = (a + s) + 1 by omega,
        walkPos_step_eq x (appendWalk τ ρ) (a + s) (by omega),
        walkPos_step_eq (walkPos x τ a) ρ s (by omega),
        ih (by omega), appendWalk_right τ ρ ⟨s, by omega⟩]

private lemma walkProb_eq_prod {n : ℕ} (O : AUSO n) :
    ∀ {t : ℕ} (x : Cube n) (σ : Fin t → Fin n),
      walkProb O x σ =
      ∏ s : Fin t, (if σ s ∈ outIdx O (walkPos x σ s.1) then
        (1 : ℝ) / ((outIdx O (walkPos x σ s.1)).card : ℝ) else 0)
  | 0, x, σ => by simp [walkProb]
  | t + 1, x, σ => by
      rw [walkProb, Fin.prod_univ_succ, walkProb_eq_prod O (flipAt x (σ 0)) (Fin.tail σ)]
      congr 1

private lemma walkProb_appendWalk {n a b : ℕ} (O : AUSO n) (x : Cube n)
    (τ : Fin a → Fin n) (ρ : Fin b → Fin n) :
    walkProb O x (appendWalk τ ρ) = walkProb O x τ * walkProb O (walkPos x τ a) ρ := by
  rw [walkProb_eq_prod, walkProb_eq_prod, walkProb_eq_prod, Fin.prod_univ_add]
  congr 1
  · apply Finset.prod_congr rfl; intro i _
    have hi1 : appendWalk τ ρ (Fin.castAdd b i) = τ i := appendWalk_left τ ρ i
    have hi2 : walkPos x (appendWalk τ ρ) (Fin.castAdd b i).1 = walkPos x τ i.1 :=
      walkPos_appendWalk_le x τ ρ i.1 (le_of_lt i.2)
    simp only [hi1, hi2]
  · apply Finset.prod_congr rfl; intro j _
    have hj1 : appendWalk τ ρ (Fin.natAdd a j) = ρ j := appendWalk_right τ ρ j
    have hj2 : walkPos x (appendWalk τ ρ) (Fin.natAdd a j).1 =
        walkPos (walkPos x τ a) ρ j.1 :=
      walkPos_appendWalk_add x τ ρ j.1 (le_of_lt j.2)
    simp only [hj1, hj2]

private lemma walkProb_le_inv_pow {n : ℕ} (O : AUSO n) {k : ℕ} (hk : 1 ≤ k) :
    ∀ {t : ℕ} (x : Cube n) (σ : Fin t → Fin n), 1 ≤ t → stayGood O k x σ →
      walkProb O x σ ≤ (1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (t - 1)
  | 0, _, _, ht, _ => by omega
  | 1, x, σ, _, _ => by
      simp only [walkProb, mul_one, Nat.sub_self, pow_zero]
      split_ifs
      · exact le_rfl
      · positivity
  | t + 2, x, σ, _, hsg => by
      simp only [stayGood] at hsg
      have ih := walkProb_le_inv_pow O hk (flipAt x (σ 0)) (Fin.tail σ) (by omega) hsg.2
      have hdeg_le : (1 : ℝ) / ((outIdx O (flipAt x (σ 0))).card : ℝ) ≤ 1 / (k : ℝ) := by
        apply one_div_le_one_div_of_le (Nat.cast_pos.mpr (by omega))
        exact_mod_cast hsg.1
      have htail : walkProb O (flipAt x (σ 0)) (Fin.tail σ) ≤ (1 / (k : ℝ)) ^ (t + 1) := by
        calc walkProb O (flipAt x (σ 0)) (Fin.tail σ)
            ≤ (1 / ((outIdx O (flipAt x (σ 0))).card : ℝ)) * (1 / (k : ℝ)) ^ t := by
              simpa using ih
          _ ≤ (1 / (k : ℝ)) * (1 / (k : ℝ)) ^ t :=
              mul_le_mul_of_nonneg_right hdeg_le (by positivity)
          _ = (1 / (k : ℝ)) ^ (t + 1) := by ring
      have h0 : (if σ 0 ∈ outIdx O x then (1 : ℝ) / ((outIdx O x).card : ℝ) else 0) ≤
          1 / ((outIdx O x).card : ℝ) := by
        split_ifs
        · exact le_rfl
        · positivity
      rw [show t + 2 - 1 = t + 1 by omega]
      conv_lhs => unfold walkProb
      exact mul_le_mul h0 htail (walkProb_nonneg O _ _) (by positivity)

private lemma sum_walkProb_le_one {n t : ℕ} (O : AUSO n) (x : Cube n) :
    ∑ σ : Fin t → Fin n, walkProb O x σ ≤ 1 := by
  have h1 : ∑ σ : Fin t → Fin n, walkProb O x σ = ∑ w : Cube n, transPow O t x w := by
    have := sum_walkProb_mul O (t := t) x (fun _ => 1)
    simpa using this
  rw [h1]
  exact sum_transPow_le_one O t x

/-! ### Survival Probability `survA` and Backward Induction for Repeat Probabilities -/

private noncomputable def survA (k L : ℕ) : ℝ :=
  ∏ j ∈ Finset.range (L - 1), (1 - (j : ℝ) / (k : ℝ))

private noncomputable def tailProd (k m s : ℕ) : ℝ :=
  ∏ j ∈ Finset.range s, (1 - ((m + j : ℕ) : ℝ) / (k : ℝ))

private lemma tailProd_zero (k m : ℕ) : tailProd k m 0 = 1 := by
  simp [tailProd]

private lemma tailProd_succ (k m s : ℕ) :
    tailProd k m (s + 1) = (1 - (m : ℝ) / (k : ℝ)) * tailProd k (m + 1) s := by
  unfold tailProd
  rw [Finset.prod_range_succ']
  simp only [Nat.add_zero, mul_comm]
  congr 1
  apply Finset.prod_congr rfl; intro j _
  have : m + (j + 1) = m + 1 + j := by omega
  rw [this]

private lemma tailProd_nonneg {k m s : ℕ} (h : m + s ≤ k) : 0 ≤ tailProd k m s := by
  unfold tailProd
  apply Finset.prod_nonneg
  intro j hj
  have hlt : j < s := Finset.mem_range.mp hj
  by_cases hk0 : k = 0
  · subst hk0; simp
  · have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
    have hle : ((m + j : ℕ) : ℝ) / (k : ℝ) ≤ 1 := by
      rw [div_le_one hk_pos]; exact_mod_cast (by omega : m + j ≤ k)
    linarith

private lemma tailProd_le_one {k m s : ℕ} (h : m + s ≤ k) : tailProd k m s ≤ 1 := by
  unfold tailProd
  apply Finset.prod_le_one
  · intro j hj
    have hlt : j < s := Finset.mem_range.mp hj
    by_cases hk0 : k = 0
    · subst hk0; simp
    · have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
      have hle : ((m + j : ℕ) : ℝ) / (k : ℝ) ≤ 1 := by
        rw [div_le_one hk_pos]; exact_mod_cast (by omega : m + j ≤ k)
      linarith
  · intro j _
    have : 0 ≤ ((m + j : ℕ) : ℝ) / (k : ℝ) := by positivity
    linarith

private lemma survA_eq_tailProd (k L : ℕ) : survA k L = tailProd k 0 (L - 1) := by
  unfold survA tailProd
  apply Finset.prod_congr rfl; intro j _; simp

private lemma survA_pos {k L : ℕ} (h : L ≤ k + 1) (hk : 1 ≤ k) : 0 < survA k L := by
  unfold survA
  apply Finset.prod_pos
  intro j hj
  have hlt : j < L - 1 := Finset.mem_range.mp hj
  have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
  have hlt_r : (j : ℝ) / (k : ℝ) < 1 := by
    rw [div_lt_one hk_pos]; exact_mod_cast (by omega : j < k)
  linarith

private lemma survA_two (k : ℕ) : survA k 2 = 1 := by
  simp [survA]

private def badEvent {n t : ℕ} (prev : Finset (Fin n)) (L : ℕ) (σ : Fin t → Fin n) : Prop :=
  (∃ a : Fin t, a.1 < L ∧ σ a ∈ prev) ∨ hasRepeatBefore σ L

private instance instDecidableBadEvent {n t : ℕ} (prev : Finset (Fin n)) (L : ℕ)
    (σ : Fin t → Fin n) : Decidable (badEvent prev L σ) := by
  unfold badEvent
  infer_instance

private lemma badEvent_cons_iff {n t : ℕ} (prev : Finset (Fin n)) (s : ℕ)
    (i : Fin n) (hi : i ∉ prev) (τ : Fin t → Fin n) :
    badEvent prev (s + 1) (Fin.cons i τ) ↔ badEvent (insert i prev) s τ := by
  constructor
  · rintro (⟨a, ha, hmem⟩ | ⟨a, b, hab, hb, heq⟩)
    · refine Fin.cases ?_ ?_ a ha hmem
      · intro _ hm; exact absurd hm hi
      · intro b' hb' hm
        exact Or.inl ⟨b', by simpa using hb', Finset.mem_insert_of_mem (by simpa using hm)⟩
    · refine Fin.cases ?_ ?_ a hab heq
      · intro hab0 heq0
        refine Fin.cases ?_ ?_ b hab0 hb heq0
        · intro h0 _ _; simp at h0
        · intro b' _ hb' heq'
          simp only [Fin.cons_zero, Fin.cons_succ] at heq'
          exact Or.inl ⟨b', by simpa using hb', by rw [← heq']; exact Finset.mem_insert_self i prev⟩
      · intro a' hab' heq'
        refine Fin.cases ?_ ?_ b hab' hb heq'
        · intro h0 _ _; simp at h0
        · intro b' hab'' hb' heq''
          simp only [Fin.cons_succ] at heq''
          exact Or.inr ⟨a', b', by simpa using hab'', by simpa using hb', heq''⟩
  · rintro (⟨b, hb, hmem⟩ | ⟨a, b, hab, hb, heq⟩)
    · rcases Finset.mem_insert.mp hmem with hbi | hbp
      · exact Or.inr ⟨0, b.succ, by simp, by simp [hb], by simp [hbi]⟩
      · exact Or.inl ⟨b.succ, by simp [hb], by simpa using hbp⟩
    · exact Or.inr ⟨a.succ, b.succ, by simp [hab], by simp [hb], by simpa using heq⟩

private lemma goodProb_badEvent_le {n : ℕ} (O : AUSO n) {k : ℕ} (hk : 1 ≤ k) :
    ∀ (s t m : ℕ), s ≤ t → m + s ≤ k →
      ∀ (y : Cube n), k ≤ (outIdx O y).card →
      ∀ (prev : Finset (Fin n)), (outIdx O y ∩ prev).card ≤ m → prev.card ≤ m + 1 →
      ∑ σ ∈ Finset.univ.filter (fun σ : Fin t → Fin n => badEvent prev s σ),
        goodProb O k y σ ≤ 1 - tailProd k m s
  | 0, t, m, _, _, y, _, prev, _, _ => by
      have hemp : Finset.univ.filter (fun σ : Fin t → Fin n => badEvent prev 0 σ) = ∅ := by
        rw [Finset.eq_empty_iff_forall_notMem]
        intro σ hσ
        rcases (Finset.mem_filter.mp hσ).2 with ⟨_, ha, _⟩ | ⟨_, _, _, hb, _⟩ <;> omega
      rw [hemp, Finset.sum_empty, tailProd_zero]; norm_num
  | s + 1, 0, _, hst, _, _, _, _, _, _ => by omega
  | s + 1, t' + 1, m, hst, hmk, y, hy, prev, hcap, hcard => by
      have hd_pos : (0 : ℝ) < ((outIdx O y).card : ℝ) := Nat.cast_pos.mpr (by omega)
      rw [Finset.sum_filter, ← (Fin.consEquiv (fun _ : Fin (t' + 1) => Fin n)).sum_comp,
          Fintype.sum_prod_type]
      simp only [consEquiv_pair]
      -- Bound inner sum over τ for each i : Fin n!
      have hinner : ∀ i : Fin n,
          ∑ τ : Fin t' → Fin n,
            (if badEvent prev (s + 1) (Fin.cons i τ) then goodProb O k y (Fin.cons i τ) else 0) ≤
          if i ∈ outIdx O y then
            (1 / ((outIdx O y).card : ℝ)) *
              (if i ∈ prev then 1 else 1 - tailProd k (m + 1) s)
          else 0 := by
        intro i
        by_cases hi_out : i ∈ outIdx O y
        · rw [if_pos hi_out]
          by_cases hi_prev : i ∈ prev
          · rw [if_pos hi_prev, mul_one]
            calc ∑ τ : Fin t' → Fin n,
                  (if badEvent prev (s + 1) (Fin.cons i τ) then goodProb O k y (Fin.cons i τ) else 0)
                ≤ ∑ τ : Fin t' → Fin n, goodProb O k y (Fin.cons i τ) := by
                  apply Finset.sum_le_sum; intro τ _
                  split_ifs
                  · exact le_rfl
                  · exact goodProb_nonneg O k y _
              _ ≤ ∑ τ : Fin t' → Fin n, walkProb O y (Fin.cons i τ) :=
                  Finset.sum_le_sum (fun τ _ => goodProb_le_walkProb O k y _)
              _ = (1 / ((outIdx O y).card : ℝ)) * ∑ τ : Fin t' → Fin n, walkProb O (flipAt y i) τ := by
                  rw [Finset.mul_sum]
                  apply Finset.sum_congr rfl; intro τ _
                  simp [walkProb, hi_out]
              _ ≤ (1 / ((outIdx O y).card : ℝ)) * 1 :=
                  mul_le_mul_of_nonneg_left (sum_walkProb_le_one O (flipAt y i)) (by positivity)
              _ = 1 / ((outIdx O y).card : ℝ) := mul_one _
          · rw [if_neg hi_prev]
            -- Rewrite badEvent prev (s+1) (Fin.cons i τ) to badEvent (insert i prev) s τ
            have hrew :
                ∑ τ : Fin t' → Fin n,
                  (if badEvent prev (s + 1) (Fin.cons i τ) then goodProb O k y (Fin.cons i τ) else 0) =
                ∑ τ ∈ Finset.univ.filter (fun τ : Fin t' → Fin n => badEvent (insert i prev) s τ),
                  goodProb O k y (Fin.cons i τ) := by
              rw [Finset.sum_filter]
              apply Finset.sum_congr rfl; intro τ _
              simp only [badEvent_cons_iff prev s i hi_prev τ]
            rw [hrew]
            cases t' with
            | zero =>
              have hs0 : s = 0 := by omega
              subst hs0
              have hemp : Finset.univ.filter (fun τ : Fin 0 → Fin n => badEvent (insert i prev) 0 τ) = ∅ := by
                rw [Finset.eq_empty_iff_forall_notMem]
                intro τ hτ
                rcases (Finset.mem_filter.mp hτ).2 with ⟨_, ha, _⟩ | ⟨_, _, _, hb, _⟩ <;> omega
              rw [hemp, Finset.sum_empty, tailProd_zero]; simp
            | succ t'' =>
              by_cases hgood : k ≤ (outIdx O (flipAt y i)).card
              · have hgp : ∀ τ : Fin (t'' + 1) → Fin n,
                    goodProb O k y (Fin.cons i τ) =
                    (1 / ((outIdx O y).card : ℝ)) * goodProb O k (flipAt y i) τ := by
                  intro τ
                  simp only [goodProb, stayGood, walkProb, Fin.cons_zero, Fin.tail_cons,
                    hi_out, hgood, true_and, ↓reduceIte]
                  split_ifs <;> ring
                rw [Finset.sum_congr rfl (fun τ _ => hgp τ), ← Finset.mul_sum]
                apply mul_le_mul_of_nonneg_left _ (by positivity)
                -- Key AUSO antisymmetry step: i ∉ outIdx O (flipAt y i)!
                have hi_not_out' : i ∉ outIdx O (flipAt y i) := by
                  intro hm
                  have h1 : O.orient y i = true := (mem_outIdx_iff O y i).mp hi_out
                  have h2 : O.orient (flipAt y i) i = true := (mem_outIdx_iff O (flipAt y i) i).mp hm
                  rw [O.consistent, h1] at h2; cases h2
                have hsub : outIdx O (flipAt y i) ∩ insert i prev ⊆ prev := by
                  intro j hj
                  have hj1 := (Finset.mem_inter.mp hj).1
                  have hj2 := (Finset.mem_inter.mp hj).2
                  rcases Finset.mem_insert.mp hj2 with rfl | hp
                  · exact absurd hj1 hi_not_out'
                  · exact hp
                have hcap' : (outIdx O (flipAt y i) ∩ insert i prev).card ≤ m + 1 :=
                  (Finset.card_le_card hsub).trans hcard
                have hcard' : (insert i prev).card ≤ (m + 1) + 1 :=
                  (Finset.card_insert_le i prev).trans (by omega)
                exact goodProb_badEvent_le O hk s (t'' + 1) (m + 1) (by omega) (by omega)
                  (flipAt y i) hgood (insert i prev) hcap' hcard'
              · have hzero : ∀ τ : Fin (t'' + 1) → Fin n, goodProb O k y (Fin.cons i τ) = 0 := by
                  intro τ; simp [goodProb, stayGood, Fin.cons_zero, hgood]
                rw [Finset.sum_congr rfl (fun τ _ => hzero τ), Finset.sum_const_zero]
                have htp := tailProd_le_one (k := k) (m := m + 1) (s := s) (by omega)
                exact mul_nonneg (by positivity) (by linarith)
        · rw [if_neg hi_out]
          apply le_of_eq
          apply Finset.sum_eq_zero; intro τ _
          split_ifs
          · simp [goodProb, walkProb, hi_out]
          · rfl
      refine (Finset.sum_le_sum (fun i _ => hinner i)).trans ?_
      -- Evaluate ∑ i ∈ outIdx O y, (1/d) * (if i ∈ prev then 1 else 1 - tailProd k (m+1) s)
      rw [Finset.sum_ite_mem, Finset.univ_inter, ← Finset.mul_sum]
      set tp := tailProd k (m + 1) s
      have htp_nn : 0 ≤ tp := tailProd_nonneg (by omega)
      have hsplit_sum :
          ∑ i ∈ outIdx O y, (if i ∈ prev then (1 : ℝ) else 1 - tp) =
          ((outIdx O y).card : ℝ) -
            (((outIdx O y).card : ℝ) - ((outIdx O y ∩ prev).card : ℝ)) * tp := by
        have hpt : ∀ i ∈ outIdx O y,
            (if i ∈ prev then (1 : ℝ) else 1 - tp) =
            1 - tp + (if i ∈ prev then tp else 0) := by
          intro i _; split_ifs <;> ring
        rw [Finset.sum_congr rfl hpt, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul,
            Finset.sum_ite_mem, Finset.sum_const, nsmul_eq_mul]
        ring
      rw [hsplit_sum, tailProd_succ]
      have hd_ne : ((outIdx O y).card : ℝ) ≠ 0 := ne_of_gt hd_pos
      have hLHS : (1 / ((outIdx O y).card : ℝ)) *
          (((outIdx O y).card : ℝ) - (((outIdx O y).card : ℝ) - ((outIdx O y ∩ prev).card : ℝ)) * tp) =
          1 - (1 - ((outIdx O y ∩ prev).card : ℝ) / ((outIdx O y).card : ℝ)) * tp := by
        field_simp
      rw [hLHS]
      have hfrac : ((outIdx O y ∩ prev).card : ℝ) / ((outIdx O y).card : ℝ) ≤ (m : ℝ) / (k : ℝ) := by
        have h1 : ((outIdx O y ∩ prev).card : ℝ) ≤ (m : ℝ) := by exact_mod_cast hcap
        have h2 : (k : ℝ) ≤ ((outIdx O y).card : ℝ) := by exact_mod_cast hy
        have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
        calc ((outIdx O y ∩ prev).card : ℝ) / ((outIdx O y).card : ℝ)
            ≤ (m : ℝ) / ((outIdx O y).card : ℝ) := div_le_div_of_nonneg_right h1 (le_of_lt hd_pos)
          _ ≤ (m : ℝ) / (k : ℝ) := div_le_div_of_nonneg_left (Nat.cast_nonneg m) hk_pos h2
      nlinarith

private lemma sum_goodProb_hasRepeatBefore_le {n t L : ℕ} (O : AUSO n) {k : ℕ} (hk : 1 ≤ k)
    (hLt : L ≤ t) (hLk : L ≤ k + 1) {x : Cube n} (hx : k ≤ (outIdx O x).card) :
    ∑ σ ∈ Finset.univ.filter (fun σ : Fin t → Fin n => hasRepeatBefore σ L),
      goodProb O k x σ ≤ 1 - survA k L := by
  cases L with
  | zero =>
    have hemp : Finset.univ.filter (fun σ : Fin t → Fin n => hasRepeatBefore σ 0) = ∅ := by
      rw [Finset.eq_empty_iff_forall_notMem]
      intro σ hσ; rcases (Finset.mem_filter.mp hσ).2 with ⟨_, _, _, hb, _⟩; omega
    rw [hemp, Finset.sum_empty]; simp [survA]
  | succ L' =>
    cases L' with
    | zero =>
      have hemp : Finset.univ.filter (fun σ : Fin t → Fin n => hasRepeatBefore σ 1) = ∅ := by
        rw [Finset.eq_empty_iff_forall_notMem]
        intro σ hσ; rcases (Finset.mem_filter.mp hσ).2 with ⟨_, _, hab, hb, _⟩; omega
      rw [hemp, Finset.sum_empty]; simp [survA]
    | succ L'' =>
      -- L = L'' + 2 ≥ 2, so t = t' + 2 ≥ 2!
      obtain ⟨t', rfl⟩ : ∃ t', t = t' + 2 := ⟨t - 2, by omega⟩
      have hd_pos : (0 : ℝ) < ((outIdx O x).card : ℝ) := Nat.cast_pos.mpr (by omega)
      rw [Finset.sum_filter, ← (Fin.consEquiv (fun _ : Fin (t' + 2) => Fin n)).sum_comp,
          Fintype.sum_prod_type]
      simp only [consEquiv_pair]
      have hinner : ∀ i : Fin n,
          ∑ τ : Fin (t' + 1) → Fin n,
            (if hasRepeatBefore (Fin.cons i τ) (L'' + 2) then goodProb O k x (Fin.cons i τ) else 0) ≤
          if i ∈ outIdx O x then
            (1 / ((outIdx O x).card : ℝ)) * (1 - tailProd k 0 (L'' + 1))
          else 0 := by
        intro i
        by_cases hi_out : i ∈ outIdx O x
        · rw [if_pos hi_out]
          have hiff : ∀ τ : Fin (t' + 1) → Fin n,
              hasRepeatBefore (Fin.cons i τ) (L'' + 2) ↔ badEvent {i} (L'' + 1) τ := by
            intro τ
            have h1 := badEvent_cons_iff (prev := (∅ : Finset (Fin n))) (s := L'' + 1) i (by simp) τ
            simpa [badEvent] using h1
          have hrew :
              ∑ τ : Fin (t' + 1) → Fin n,
                (if hasRepeatBefore (Fin.cons i τ) (L'' + 2) then goodProb O k x (Fin.cons i τ) else 0) =
              ∑ τ ∈ Finset.univ.filter (fun τ : Fin (t' + 1) → Fin n => badEvent {i} (L'' + 1) τ),
                goodProb O k x (Fin.cons i τ) := by
            rw [Finset.sum_filter]
            apply Finset.sum_congr rfl; intro τ _; simp only [hiff τ]
          rw [hrew]
          by_cases hgood : k ≤ (outIdx O (flipAt x i)).card
          · have hgp : ∀ τ : Fin (t' + 1) → Fin n,
                goodProb O k x (Fin.cons i τ) =
                (1 / ((outIdx O x).card : ℝ)) * goodProb O k (flipAt x i) τ := by
              intro τ
              simp only [goodProb, stayGood, walkProb, Fin.cons_zero, Fin.tail_cons,
                hi_out, hgood, true_and, ↓reduceIte]
              split_ifs <;> ring
            rw [Finset.sum_congr rfl (fun τ _ => hgp τ), ← Finset.mul_sum]
            apply mul_le_mul_of_nonneg_left _ (by positivity)
            have hi_not_out' : i ∉ outIdx O (flipAt x i) := by
              intro hm
              have h1 : O.orient x i = true := (mem_outIdx_iff O x i).mp hi_out
              have h2 : O.orient (flipAt x i) i = true := (mem_outIdx_iff O (flipAt x i) i).mp hm
              rw [O.consistent, h1] at h2; cases h2
            have hcap0 : (outIdx O (flipAt x i) ∩ ({i} : Finset (Fin n))).card ≤ 0 := by
              have hemp : outIdx O (flipAt x i) ∩ ({i} : Finset (Fin n)) = ∅ := by
                rw [Finset.eq_empty_iff_forall_notMem]
                intro j hj
                have hj1 := (Finset.mem_inter.mp hj).1
                have hj2 := Finset.mem_singleton.mp (Finset.mem_inter.mp hj).2
                subst hj2; exact hi_not_out' hj1
              rw [hemp]; simp
            exact goodProb_badEvent_le O hk (L'' + 1) (t' + 1) 0 (by omega) (by omega)
              (flipAt x i) hgood {i} hcap0 (by simp)
          · have hzero : ∀ τ : Fin (t' + 1) → Fin n, goodProb O k x (Fin.cons i τ) = 0 := by
              intro τ; simp [goodProb, stayGood, Fin.cons_zero, hgood]
            rw [Finset.sum_congr rfl (fun τ _ => hzero τ), Finset.sum_const_zero]
            have htp := tailProd_le_one (k := k) (m := 0) (s := L'' + 1) (by omega)
            exact mul_nonneg (by positivity) (by linarith)
        · rw [if_neg hi_out]
          apply le_of_eq; apply Finset.sum_eq_zero; intro τ _
          split_ifs
          · simp [goodProb, walkProb, hi_out]
          · rfl
      refine (Finset.sum_le_sum (fun i _ => hinner i)).trans ?_
      rw [Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul, survA_eq_tailProd]
      have hd_ne : ((outIdx O x).card : ℝ) ≠ 0 := ne_of_gt hd_pos
      have hsub : L'' + 2 - 1 = L'' + 1 := by omega
      rw [hsub]
      apply le_of_eq; field_simp

/-! ### Pointwise L∞ Caps for Injective and Repeat Distance Buckets -/

private lemma zw_cap_top {n t : ℕ} (O : AUSO n) {k : ℕ} (hk : 1 ≤ k) (ht : 1 ≤ t)
    (x w : Cube n) :
    ∑ σ ∈ Finset.univ.filter (fun σ : Fin t → Fin n =>
        Function.Injective σ ∧ walkPos x σ t = w),
      goodProb O k x σ ≤
    (t.factorial : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ (t - 1)) := by
  let S := Finset.univ.filter (fun σ : Fin t → Fin n =>
    Function.Injective σ ∧ walkPos x σ t = w)
  have hpt : ∀ σ ∈ S, goodProb O k x σ ≤
      (1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (t - 1) := by
    intro σ _
    unfold goodProb
    by_cases hsg : stayGood O k x σ
    · rw [if_pos hsg]; exact walkProb_le_inv_pow O hk x σ ht hsg
    · rw [if_neg hsg]; positivity
  calc ∑ σ ∈ S, goodProb O k x σ
      ≤ ∑ _σ ∈ S, (1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (t - 1) :=
        Finset.sum_le_sum hpt
    _ = (S.card : ℝ) * ((1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (t - 1)) := by
        rw [Finset.sum_const, nsmul_eq_mul]
    _ ≤ (t.factorial : ℝ) * ((1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (t - 1)) := by
        apply mul_le_mul_of_nonneg_right _ (by positivity)
        exact_mod_cast card_inj_walks_le_factorial (L := t) x w
    _ = (t.factorial : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ (t - 1)) := by
        rw [one_div_pow]; ring

set_option maxHeartbeats 800000 in
private lemma zw_cap_mid_aux {n t a : ℕ} (O : AUSO n) {k : ℕ} (hk : 1 ≤ k)
    (ha : 1 ≤ a) (hat : a + 2 ≤ t) (x w : Cube n) :
    ∑ σ ∈ Finset.univ.filter (fun σ : Fin t → Fin n =>
        ¬ hasRepeatBefore σ a ∧ hasRepeatBefore σ (a + 2) ∧ walkPos x σ a = w),
      goodProb O k x σ ≤
    ((2 * a - 1 : ℕ) : ℝ) * (a.factorial : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ a) := by
  classical
  obtain ⟨b, rfl⟩ : ∃ b, t = a + (b + 2) := ⟨t - a - 2, by omega⟩
  rw [Finset.sum_filter, ← (splitWalk a (b + 2)).symm.sum_comp, Fintype.sum_prod_type]
  change ∑ τ : Fin a → Fin n, ∑ ρ : Fin (b + 2) → Fin n,
    (if ¬ hasRepeatBefore (appendWalk τ ρ) a ∧ hasRepeatBefore (appendWalk τ ρ) (a + 2) ∧
        walkPos x (appendWalk τ ρ) a = w
      then goodProb O k x (appendWalk τ ρ) else 0) ≤ _
  let Sa := Finset.univ.filter (fun τ : Fin a → Fin n =>
    Function.Injective τ ∧ walkPos x τ a = w)
  have hzero_tau : ∀ τ : Fin a → Fin n, τ ∉ Sa →
      ∑ ρ : Fin (b + 2) → Fin n,
        (if ¬ hasRepeatBefore (appendWalk τ ρ) a ∧ hasRepeatBefore (appendWalk τ ρ) (a + 2) ∧
            walkPos x (appendWalk τ ρ) a = w
          then goodProb O k x (appendWalk τ ρ) else 0) = 0 := by
    intro τ hnot
    apply Finset.sum_eq_zero; intro ρ _
    split_ifs with hcond
    · exfalso
      have hpos : walkPos x τ a = w := by
        rw [← walkPos_appendWalk_le x τ ρ a le_rfl]; exact hcond.2.2
      have hinj : Function.Injective τ := by
        rw [← not_hasRepeatBefore_iff_inj]
        rintro ⟨i1, i2, h12, _, heq⟩
        apply hcond.1
        refine ⟨⟨i1.1, by omega⟩, ⟨i2.1, by omega⟩, h12, i2.2, ?_⟩
        rw [appendWalk_left τ ρ i1, appendWalk_left τ ρ i2]; exact heq
      exact hnot (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hinj, hpos⟩)
    · rfl
  have hsum_Sa :
      ∑ τ : Fin a → Fin n, ∑ ρ : Fin (b + 2) → Fin n,
        (if ¬ hasRepeatBefore (appendWalk τ ρ) a ∧ hasRepeatBefore (appendWalk τ ρ) (a + 2) ∧
            walkPos x (appendWalk τ ρ) a = w
          then goodProb O k x (appendWalk τ ρ) else 0) =
      ∑ τ ∈ Sa, ∑ ρ : Fin (b + 2) → Fin n,
        (if ¬ hasRepeatBefore (appendWalk τ ρ) a ∧ hasRepeatBefore (appendWalk τ ρ) (a + 2) ∧
            walkPos x (appendWalk τ ρ) a = w
          then goodProb O k x (appendWalk τ ρ) else 0) := by
    symm; apply Finset.sum_subset (Finset.subset_univ _)
    intro τ _ hnot; exact hzero_tau τ hnot
  rw [hsum_Sa]
  -- Bound the ρ-sum for each τ ∈ Sa!
  have htau_le : ∀ τ ∈ Sa,
      ∑ ρ : Fin (b + 2) → Fin n,
        (if ¬ hasRepeatBefore (appendWalk τ ρ) a ∧ hasRepeatBefore (appendWalk τ ρ) (a + 2) ∧
            walkPos x (appendWalk τ ρ) a = w
          then goodProb O k x (appendWalk τ ρ) else 0) ≤
      ((2 * a - 1 : ℕ) : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ a) := by
    intro τ hτ
    have hτ_inj : Function.Injective τ := (Finset.mem_filter.mp hτ).2.1
    have hτ_pos : walkPos x τ a = w := (Finset.mem_filter.mp hτ).2.2
    let lastCoord : Fin n := τ ⟨a - 1, by omega⟩
    let E1 : Finset (Fin n) := (Finset.univ.image τ).erase lastCoord
    let E2 : Finset (Fin n) := Finset.univ.image τ
    have hE1_card : E1.card ≤ a - 1 := by
      have hm : lastCoord ∈ Finset.univ.image τ :=
        Finset.mem_image_of_mem τ (Finset.mem_univ _)
      rw [Finset.card_erase_of_mem hm, Finset.card_image_of_injective _ hτ_inj,
          Finset.card_univ, Fintype.card_fin]
    have hE2_card : E2.card ≤ a := by
      rw [Finset.card_image_of_injective _ hτ_inj, Finset.card_univ, Fintype.card_fin]
    -- Split ρ = Fin.cons i (Fin.cons j η) via Fin.consEquiv twice!
    rw [← (Fin.consEquiv (fun _ : Fin (b + 2) => Fin n)).sum_comp, Fintype.sum_prod_type]
    simp only [consEquiv_pair]
    have hsplit2 : ∀ i : Fin n,
        ∑ ρ' : Fin (b + 1) → Fin n,
          (if ¬ hasRepeatBefore (appendWalk τ (Fin.cons i ρ')) a ∧
              hasRepeatBefore (appendWalk τ (Fin.cons i ρ')) (a + 2) ∧
              walkPos x (appendWalk τ (Fin.cons i ρ')) a = w
            then goodProb O k x (appendWalk τ (Fin.cons i ρ')) else 0) =
        ∑ j : Fin n, ∑ η : Fin b → Fin n,
          (if ¬ hasRepeatBefore (appendWalk τ (Fin.cons i (Fin.cons j η))) a ∧
              hasRepeatBefore (appendWalk τ (Fin.cons i (Fin.cons j η))) (a + 2) ∧
              walkPos x (appendWalk τ (Fin.cons i (Fin.cons j η))) a = w
            then goodProb O k x (appendWalk τ (Fin.cons i (Fin.cons j η))) else 0) := by
      intro i
      rw [← (Fin.consEquiv (fun _ : Fin (b + 1) => Fin n)).sum_comp, Fintype.sum_prod_type]
      simp only [consEquiv_pair]
    rw [Finset.sum_congr rfl (fun i _ => hsplit2 i)]
    -- Pointwise bound on each (i, j, η) using E1 (i repeats) + E2 (j repeats)!
    have hpt : ∀ (i j : Fin n) (η : Fin b → Fin n),
        (if ¬ hasRepeatBefore (appendWalk τ (Fin.cons i (Fin.cons j η))) a ∧
            hasRepeatBefore (appendWalk τ (Fin.cons i (Fin.cons j η))) (a + 2) ∧
            walkPos x (appendWalk τ (Fin.cons i (Fin.cons j η))) a = w
          then goodProb O k x (appendWalk τ (Fin.cons i (Fin.cons j η))) else 0) ≤
        ((1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (a - 1)) *
          ((if i ∈ E1 then
              (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0) +
           ((if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
            (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0))) := by
      intro i j η
      let σ := appendWalk τ (Fin.cons i (Fin.cons j η))
      change (if ¬ hasRepeatBefore σ a ∧ hasRepeatBefore σ (a + 2) ∧ walkPos x σ a = w
        then goodProb O k x σ else 0) ≤ _
      have hC_nn : 0 ≤ (1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (a - 1) := by positivity
      have hB1_nn : 0 ≤ (if i ∈ E1 then (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0) := by
        split_ifs
        · exact mul_nonneg (by positivity) (walkProb_nonneg O _ _)
        · exact le_rfl
      have hB2_nn : 0 ≤ (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
          (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0) := by
        apply mul_nonneg
        · split_ifs <;> positivity
        · split_ifs
          · exact mul_nonneg (by positivity) (walkProb_nonneg O _ _)
          · exact le_rfl
      by_cases hcond : ¬ hasRepeatBefore σ a ∧ hasRepeatBefore σ (a + 2) ∧ walkPos x σ a = w
      · rw [if_pos hcond]
        by_cases hgp : goodProb O k x σ = 0
        · rw [hgp]; exact mul_nonneg hC_nn (add_nonneg hB1_nn hB2_nn)
        · have hsg : stayGood O k x σ := by
            by_contra hn; exact hgp (by simp [goodProb, hn])
          have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
          rw [show goodProb O k x σ = walkProb O x σ by simp [goodProb, hsg]]
          -- Extract stayGood for τ, w, and flipAt w i!
          have hsg_all := (stayGood_iff_forall O k x σ).mp hsg
          have hsg_tau : stayGood O k x τ := by
            rw [stayGood_iff_forall]
            intro s hs1 hsa
            rw [← walkPos_appendWalk_le x τ (Fin.cons i (Fin.cons j η)) s (le_of_lt hsa)]
            exact hsg_all s hs1 (by omega)
          have hk_w : k ≤ (outIdx O w).card := by
            have := hsg_all a ha (by omega)
            rwa [walkPos_appendWalk_le x τ _ a le_rfl, hτ_pos] at this
          have hk_wi : k ≤ (outIdx O (flipAt w i)).card := by
            have := hsg_all (a + 1) (by omega) (by omega)
            have hp1 : walkPos x σ (a + 1) = flipAt w i := by
              have hadd := walkPos_appendWalk_add x τ (Fin.cons i (Fin.cons j η)) 1 (by omega)
              simpa [hτ_pos, walkPos, walkPos_zero] using hadd
            rwa [hp1] at this
          -- Walk probability upper bound for τ!
          have htau_bd : walkProb O x τ ≤
              (1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (a - 1) :=
            walkProb_le_inv_pow O hk x τ ha hsg_tau
          -- Show i ∈ E1 ∨ j ∈ E2 from ¬ hasRepeatBefore σ a ∧ hasRepeatBefore σ (a+2)!
          have hrep : i ∈ E1 ∨ j ∈ E2 := by
            rcases hcond.2.1 with ⟨c1, c2, h12, hc2, heq⟩
            have hc2_ge : a ≤ c2.1 := by
              by_contra hlt; exact hcond.1 ⟨c1, c2, h12, by omega, heq⟩
            by_cases hc2_a : c2.1 = a
            · left
              have hc1_lt : c1.1 < a := by omega
              have hne_prev : σ ⟨a, by omega⟩ ≠ σ ⟨a - 1, by omega⟩ := by
                have := walkProb_ne_zero_ne_succ O hwp (s := a - 1) (by omega)
                simpa [show a - 1 + 1 = a by omega] using this
              have hc2_eq : σ c2 = i := by
                have hc2_fin : c2 = ⟨a + 0, by omega⟩ := Fin.ext (by dsimp; omega)
                exact (congrArg σ hc2_fin).trans
                  (by simpa using appendWalk_right τ (Fin.cons i (Fin.cons j η)) (0 : Fin (b + 2)))
              have hc1_eq : σ c1 = τ ⟨c1.1, hc1_lt⟩ := by
                have hc1_fin : c1 = ⟨(⟨c1.1, hc1_lt⟩ : Fin a).1, by omega⟩ := Fin.ext rfl
                exact (congrArg σ hc1_fin).trans (appendWalk_left τ (Fin.cons i (Fin.cons j η)) ⟨c1.1, hc1_lt⟩)
              have hlast_eq : σ ⟨a - 1, by omega⟩ = lastCoord :=
                appendWalk_left τ (Fin.cons i (Fin.cons j η)) ⟨a - 1, by omega⟩
              have ha_eq : σ ⟨a, by omega⟩ = i := by
                have h' : (⟨a, by omega⟩ : Fin (a + (b + 2))) = c2 := Fin.ext (by dsimp; omega)
                exact (congrArg σ h').trans hc2_eq
              have hne_last : i ≠ lastCoord := fun h => hne_prev (by rw [ha_eq, hlast_eq, h])
              refine Finset.mem_erase.mpr ⟨hne_last, ?_⟩
              rw [← hc2_eq, ← heq, hc1_eq]
              exact Finset.mem_image_of_mem τ (Finset.mem_univ _)
            · right
              have hc2_a1 : c2.1 = a + 1 := by omega
              have hne_prev : σ ⟨a + 1, by omega⟩ ≠ σ ⟨a, by omega⟩ :=
                walkProb_ne_zero_ne_succ O hwp (s := a) (by omega)
              have hc1_lt : c1.1 < a := by
                by_contra hge
                have hc1_a : c1.1 = a := by omega
                have h1 : σ c1 = σ ⟨a, by omega⟩ := congrArg σ (Fin.ext hc1_a)
                have h2 : σ c2 = σ ⟨a + 1, by omega⟩ := congrArg σ (Fin.ext hc2_a1)
                exact hne_prev (h2.symm.trans (heq.symm.trans h1))
              have hc2_eq : σ c2 = j := by
                have hc2_fin : c2 = ⟨a + 1, by omega⟩ := Fin.ext hc2_a1
                exact (congrArg σ hc2_fin).trans
                  (by simpa using appendWalk_right τ (Fin.cons i (Fin.cons j η)) (1 : Fin (b + 2)))
              have hc1_eq : σ c1 = τ ⟨c1.1, hc1_lt⟩ := by
                have hc1_fin : c1 = ⟨(⟨c1.1, hc1_lt⟩ : Fin a).1, by omega⟩ := Fin.ext rfl
                exact (congrArg σ hc1_fin).trans (appendWalk_left τ (Fin.cons i (Fin.cons j η)) ⟨c1.1, hc1_lt⟩)
              rw [← hc2_eq, ← heq, hc1_eq]
              exact Finset.mem_image_of_mem τ (Finset.mem_univ _)
          -- Factor walkProb O x σ = walkProb O x τ * walkProb O w (Fin.cons i (Fin.cons j η))!
          have hfac : walkProb O x σ = walkProb O x τ *
              ((if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
               walkProb O (flipAt w i) (Fin.cons j η)) := by
            dsimp only [σ]
            rw [walkProb_appendWalk, hτ_pos]
            simp only [walkProb, Fin.cons_zero, Fin.tail_cons]
          have hdeg_w : (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) ≤
              1 / (k : ℝ) := by
            split_ifs
            · apply one_div_le_one_div_of_le (Nat.cast_pos.mpr (by omega))
              exact_mod_cast hk_w
            · exact div_nonneg zero_le_one (Nat.cast_nonneg _)
          have hdeg_wi : (if j ∈ outIdx O (flipAt w i) then
              (1 : ℝ) / ((outIdx O (flipAt w i)).card : ℝ) else 0) ≤ 1 / (k : ℝ) := by
            split_ifs
            · apply one_div_le_one_div_of_le (Nat.cast_pos.mpr (by omega))
              exact_mod_cast hk_wi
            · exact div_nonneg zero_le_one (Nat.cast_nonneg _)
          have hi_nn : 0 ≤ (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) := by
            split_ifs
            · exact div_nonneg zero_le_one (Nat.cast_nonneg _)
            · exact le_rfl
          have hj_nn : 0 ≤ (if j ∈ outIdx O (flipAt w i) then
              (1 : ℝ) / ((outIdx O (flipAt w i)).card : ℝ) else 0) := by
            split_ifs
            · exact div_nonneg zero_le_one (Nat.cast_nonneg _)
            · exact le_rfl
          rcases hrep with hi1 | hj2
          · have h1 : walkProb O x σ ≤ ((1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (a - 1)) *
                ((1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η)) := by
              rw [hfac]
              exact mul_le_mul htau_bd
                (mul_le_mul_of_nonneg_right hdeg_w (walkProb_nonneg O _ _))
                (mul_nonneg hi_nn (walkProb_nonneg O _ _)) hC_nn
            refine h1.trans (mul_le_mul_of_nonneg_left ?_ hC_nn)
            rw [if_pos hi1]
            exact le_add_of_nonneg_right hB2_nn
          · have hfac2 : walkProb O x σ = walkProb O x τ *
                ((if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                 ((if j ∈ outIdx O (flipAt w i) then
                    (1 : ℝ) / ((outIdx O (flipAt w i)).card : ℝ) else 0) *
                  walkProb O (flipAt (flipAt w i) j) η)) := by
              rw [hfac]; simp only [walkProb, Fin.cons_zero, Fin.tail_cons]
            have h1 : walkProb O x σ ≤ ((1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (a - 1)) *
                ((if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                 ((1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η)) := by
              rw [hfac2]
              exact mul_le_mul htau_bd
                (mul_le_mul_of_nonneg_left
                  (mul_le_mul_of_nonneg_right hdeg_wi (walkProb_nonneg O _ _)) hi_nn)
                (mul_nonneg hi_nn (mul_nonneg hj_nn (walkProb_nonneg O _ _))) hC_nn
            refine h1.trans (mul_le_mul_of_nonneg_left ?_ hC_nn)
            rw [if_pos hj2]
            exact le_add_of_nonneg_left hB1_nn
      · rw [if_neg hcond]
        exact mul_nonneg hC_nn (add_nonneg hB1_nn hB2_nn)
    -- Sum hpt over i, j, η!
    have hsum1 :
        ∑ i : Fin n, ∑ j : Fin n, ∑ η : Fin b → Fin n,
          (if i ∈ E1 then (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0) ≤
        ((a - 1 : ℕ) : ℝ) / (k : ℝ) := by
      have hinner1 : ∀ i : Fin n,
          ∑ j : Fin n, ∑ η : Fin b → Fin n,
            (if i ∈ E1 then (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0) ≤
          if i ∈ E1 then 1 / (k : ℝ) else 0 := by
        intro i
        by_cases hi : i ∈ E1
        · rw [if_pos hi]
          simp only [if_pos hi, ← Finset.mul_sum]
          have hprob : ∑ j : Fin n, ∑ η : Fin b → Fin n, walkProb O (flipAt w i) (Fin.cons j η) ≤ 1 := by
            have heq : ∑ j : Fin n, ∑ η : Fin b → Fin n, walkProb O (flipAt w i) (Fin.cons j η) =
                ∑ ρ' : Fin (b + 1) → Fin n, walkProb O (flipAt w i) ρ' := by
              rw [← (Fin.consEquiv (fun _ : Fin (b + 1) => Fin n)).sum_comp, Fintype.sum_prod_type]
              simp only [consEquiv_pair]
            rw [heq]; exact sum_walkProb_le_one O (flipAt w i)
          calc (1 / (k : ℝ)) * ∑ j : Fin n, ∑ η : Fin b → Fin n, walkProb O (flipAt w i) (Fin.cons j η)
              ≤ (1 / (k : ℝ)) * 1 := mul_le_mul_of_nonneg_left hprob (by positivity)
            _ = 1 / (k : ℝ) := mul_one _
        · simp [hi]
      calc ∑ i : Fin n, ∑ j : Fin n, ∑ η : Fin b → Fin n,
            (if i ∈ E1 then (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0)
          ≤ ∑ i : Fin n, (if i ∈ E1 then (1 : ℝ) / (k : ℝ) else 0) :=
            Finset.sum_le_sum (fun i _ => hinner1 i)
        _ = (E1.card : ℝ) * (1 / (k : ℝ)) := by
            rw [Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
        _ ≤ ((a - 1 : ℕ) : ℝ) * (1 / (k : ℝ)) :=
            mul_le_mul_of_nonneg_right (by exact_mod_cast hE1_card) (by positivity)
        _ = ((a - 1 : ℕ) : ℝ) / (k : ℝ) := by ring
    have hsum2 :
        ∑ i : Fin n, ∑ j : Fin n, ∑ η : Fin b → Fin n,
          (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
          (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0) ≤
        (a : ℝ) / (k : ℝ) := by
      have hinner2 : ∀ i : Fin n,
          ∑ j : Fin n, ∑ η : Fin b → Fin n,
            (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0) ≤
          (a : ℝ) / (k : ℝ) := by
        intro i
        have hj_le : ∀ j : Fin n,
            ∑ η : Fin b → Fin n,
              (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0) ≤
            if j ∈ E2 then 1 / (k : ℝ) else 0 := by
          intro j
          by_cases hj : j ∈ E2
          · simp only [if_pos hj, ← Finset.mul_sum]
            calc (1 / (k : ℝ)) * ∑ η : Fin b → Fin n, walkProb O (flipAt (flipAt w i) j) η
                ≤ (1 / (k : ℝ)) * 1 :=
                  mul_le_mul_of_nonneg_left (sum_walkProb_le_one O _) (by positivity)
              _ = 1 / (k : ℝ) := mul_one _
          · simp [hj]
        calc ∑ j : Fin n, ∑ η : Fin b → Fin n,
              (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0)
            ≤ ∑ j : Fin n, (if j ∈ E2 then (1 : ℝ) / (k : ℝ) else 0) :=
              Finset.sum_le_sum (fun j _ => hj_le j)
          _ = (E2.card : ℝ) * (1 / (k : ℝ)) := by
              rw [Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
          _ ≤ (a : ℝ) * (1 / (k : ℝ)) :=
              mul_le_mul_of_nonneg_right (by exact_mod_cast hE2_card) (by positivity)
          _ = (a : ℝ) / (k : ℝ) := by ring
      have hsum_i : ∑ i : Fin n,
          (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) ≤ 1 := by
        rw [Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
        by_cases h0 : (outIdx O w).card = 0
        · simp [h0]
        · rw [mul_one_div_cancel (Nat.cast_ne_zero.mpr h0)]
      calc ∑ i : Fin n, ∑ j : Fin n, ∑ η : Fin b → Fin n,
            (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
            (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0)
          = ∑ i : Fin n, (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
              ∑ j : Fin n, ∑ η : Fin b → Fin n,
                (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0) := by
            apply Finset.sum_congr rfl; intro i _; simp_rw [← Finset.mul_sum]
        _ ≤ ∑ i : Fin n, (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
              ((a : ℝ) / (k : ℝ)) := by
            apply Finset.sum_le_sum; intro i _
            exact mul_le_mul_of_nonneg_left (hinner2 i) (by split_ifs <;> positivity)
        _ = (∑ i : Fin n, (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0)) *
              ((a : ℝ) / (k : ℝ)) := (Finset.sum_mul _ _ _).symm
        _ ≤ 1 * ((a : ℝ) / (k : ℝ)) := mul_le_mul_of_nonneg_right hsum_i (by positivity)
        _ = (a : ℝ) / (k : ℝ) := one_mul _
    calc ∑ i : Fin n, ∑ j : Fin n, ∑ η : Fin b → Fin n,
          (if ¬ hasRepeatBefore (appendWalk τ (Fin.cons i (Fin.cons j η))) a ∧
              hasRepeatBefore (appendWalk τ (Fin.cons i (Fin.cons j η))) (a + 2) ∧
              walkPos x (appendWalk τ (Fin.cons i (Fin.cons j η))) a = w
            then goodProb O k x (appendWalk τ (Fin.cons i (Fin.cons j η))) else 0)
        ≤ ∑ i : Fin n, ∑ j : Fin n, ∑ η : Fin b → Fin n,
            ((1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (a - 1)) *
              ((if i ∈ E1 then
                  (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0) +
               ((if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0))) :=
          Finset.sum_le_sum (fun i _ => Finset.sum_le_sum (fun j _ => Finset.sum_le_sum (fun η _ => hpt i j η)))
      _ = ((1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (a - 1)) *
            ((∑ i : Fin n, ∑ j : Fin n, ∑ η : Fin b → Fin n,
                (if i ∈ E1 then (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0)) +
             (∑ i : Fin n, ∑ j : Fin n, ∑ η : Fin b → Fin n,
                (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0))) := by
          set C : ℝ := (1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (a - 1)
          have h1 : ∀ i : Fin n, ∀ j : Fin n,
              ∑ η : Fin b → Fin n, C *
                ((if i ∈ E1 then (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0) +
                 (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                 (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0)) =
              C * ((∑ η : Fin b → Fin n,
                      if i ∈ E1 then (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0) +
                   (∑ η : Fin b → Fin n,
                      (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                      (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0))) := by
            intro i j; rw [← Finset.mul_sum, Finset.sum_add_distrib]
          have h2 : ∀ i : Fin n,
              ∑ j : Fin n, C * ((∑ η : Fin b → Fin n,
                  if i ∈ E1 then (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0) +
                (∑ η : Fin b → Fin n,
                  (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                  (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0))) =
              C * ((∑ j : Fin n, ∑ η : Fin b → Fin n,
                      if i ∈ E1 then (1 / (k : ℝ)) * walkProb O (flipAt w i) (Fin.cons j η) else 0) +
                   (∑ j : Fin n, ∑ η : Fin b → Fin n,
                      (if i ∈ outIdx O w then (1 : ℝ) / ((outIdx O w).card : ℝ) else 0) *
                      (if j ∈ E2 then (1 / (k : ℝ)) * walkProb O (flipAt (flipAt w i) j) η else 0))) := by
            intro i; rw [← Finset.mul_sum, Finset.sum_add_distrib]
          simp_rw [h1, h2]
          rw [← Finset.mul_sum, Finset.sum_add_distrib]
      _ ≤ ((1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ)) ^ (a - 1)) *
            (((a - 1 : ℕ) : ℝ) / (k : ℝ) + (a : ℝ) / (k : ℝ)) :=
          mul_le_mul_of_nonneg_left (add_le_add hsum1 hsum2) (by positivity)
      _ = ((2 * a - 1 : ℕ) : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ a) := by
          have ha_cast : (((a - 1 : ℕ) : ℝ) + (a : ℝ)) = ((2 * a - 1 : ℕ) : ℝ) := by
            have : (a - 1) + a = 2 * a - 1 := by omega
            exact_mod_cast this
          have hpow : (k : ℝ) ^ (a - 1) * (k : ℝ) = (k : ℝ) ^ a := by
            rw [← pow_succ, show a - 1 + 1 = a by omega]
          rw [one_div_pow]
          have h1 : ((a - 1 : ℕ) : ℝ) / (k : ℝ) + (a : ℝ) / (k : ℝ) =
              ((2 * a - 1 : ℕ) : ℝ) / (k : ℝ) := by rw [← add_div, ha_cast]
          rw [h1]
          calc (1 / ((outIdx O x).card : ℝ)) * (1 / (k : ℝ) ^ (a - 1)) *
                (((2 * a - 1 : ℕ) : ℝ) / (k : ℝ))
              = ((2 * a - 1 : ℕ) : ℝ) / (((outIdx O x).card : ℝ) * ((k : ℝ) ^ (a - 1) * (k : ℝ))) := by
                ring
            _ = ((2 * a - 1 : ℕ) : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ a) := by rw [hpow]
  calc ∑ τ ∈ Sa, ∑ ρ : Fin (b + 2) → Fin n,
        (if ¬ hasRepeatBefore (appendWalk τ ρ) a ∧ hasRepeatBefore (appendWalk τ ρ) (a + 2) ∧
            walkPos x (appendWalk τ ρ) a = w
          then goodProb O k x (appendWalk τ ρ) else 0)
      ≤ ∑ _τ ∈ Sa, ((2 * a - 1 : ℕ) : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ a) :=
        Finset.sum_le_sum htau_le
    _ = (Sa.card : ℝ) * (((2 * a - 1 : ℕ) : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ a)) := by
        rw [Finset.sum_const, nsmul_eq_mul]
    _ ≤ (a.factorial : ℝ) * (((2 * a - 1 : ℕ) : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ a)) := by
        apply mul_le_mul_of_nonneg_right _ (by positivity)
        exact_mod_cast card_inj_walks_le_factorial (L := a) x w
    _ = ((2 * a - 1 : ℕ) : ℝ) * (a.factorial : ℝ) / (((outIdx O x).card : ℝ) * (k : ℝ) ^ a) := by
        ring

/-! ### Sorting-Free 4-Line Legendre Dual & Abel Summation (Regime 4) -/

private lemma sum_max_zero_sub_le (N : ℕ) {u : ℝ} (hu : 1 / 2 ≤ u) :
    ∑ j : Fin N, max 0 (u - ((j : ℕ) + 1 : ℝ)) ≤ (u - 1 / 2) ^ 2 / 2 := by
  let q : ℕ := Nat.floor u
  have hq_le : (q : ℝ) ≤ u := Nat.floor_le (by linarith)
  have hlt_q : ∀ j : Fin N, max 0 (u - ((j : ℕ) + 1 : ℝ)) ≤
      if j.1 < q then u - ((j : ℕ) + 1 : ℝ) else 0 := by
    intro j
    by_cases h : j.1 < q
    · rw [if_pos h]
      have h1 : ((j : ℕ) + 1 : ℝ) ≤ (q : ℝ) := by exact_mod_cast (by omega : j.1 + 1 ≤ q)
      rw [max_eq_right (by linarith)]
    · rw [if_neg h]
      have h1 : u < ((j : ℕ) + 1 : ℝ) := by
        have hlt : u < (q : ℝ) + 1 := Nat.lt_floor_add_one u
        have hge : (q : ℝ) ≤ (j : ℝ) := by exact_mod_cast (by omega : q ≤ j.1)
        linarith
      rw [max_eq_left (by linarith)]
  have hsum_range : ∑ i ∈ Finset.range q, (u - ((i : ℕ) + 1 : ℝ)) =
      (q : ℝ) * u - (q : ℝ) * ((q : ℝ) + 1) / 2 := by
    induction q with
    | zero => simp
    | succ q' ih =>
      rw [Finset.sum_range_succ, ih]
      push_cast; ring
  have hsub : ∑ j : Fin N, (if j.1 < q then u - ((j : ℕ) + 1 : ℝ) else 0) ≤
      ∑ i ∈ Finset.range q, (u - ((i : ℕ) + 1 : ℝ)) := by
    let f : ℕ → ℝ := fun i => if i < q then u - ((i : ℕ) + 1 : ℝ) else 0
    have h1 : ∑ j : Fin N, (if j.1 < q then u - ((j : ℕ) + 1 : ℝ) else 0) =
        ∑ i ∈ Finset.range N, f i := by
      rw [Fin.sum_univ_eq_sum_range f N]
    rw [h1]
    have h2 : ∑ i ∈ Finset.range q, (u - ((i : ℕ) + 1 : ℝ)) =
        ∑ i ∈ Finset.range q, f i := by
      apply Finset.sum_congr rfl; intro i hi
      simp [f, Finset.mem_range.mp hi]
    rw [h2]
    by_cases hNq : N ≤ q
    · apply Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono hNq)
      intro i hi _
      dsimp only [f]
      have hlt : i < q := Finset.mem_range.mp hi
      rw [if_pos hlt]
      have h1' : ((i : ℕ) + 1 : ℝ) ≤ (q : ℝ) := by exact_mod_cast (by omega : i + 1 ≤ q)
      linarith
    · rw [← Finset.sum_subset (Finset.range_mono (le_of_not_ge hNq))]
      intro i _ hnot
      dsimp only [f]
      rw [if_neg (by simpa [Finset.mem_range] using hnot)]
  calc ∑ j : Fin N, max 0 (u - ((j : ℕ) + 1 : ℝ))
      ≤ ∑ j : Fin N, (if j.1 < q then u - ((j : ℕ) + 1 : ℝ) else 0) :=
        Finset.sum_le_sum (fun j _ => hlt_q j)
    _ ≤ ∑ i ∈ Finset.range q, (u - ((i : ℕ) + 1 : ℝ)) := hsub
    _ = (q : ℝ) * u - (q : ℝ) * ((q : ℝ) + 1) / 2 := hsum_range
    _ ≤ (u - 1 / 2) ^ 2 / 2 := by nlinarith [sq_nonneg (u - (q : ℝ) - 1 / 2)]

private lemma abel_sum_le :
    ∀ (K : ℕ) (w a b : ℕ → ℝ),
      (∀ i, i < K → 0 ≤ w i) →
      (∀ i, i + 1 < K → w (i + 1) ≤ w i) →
      (∀ R, R < K → ∑ i ∈ Finset.range (R + 1), a i ≤ ∑ i ∈ Finset.range (R + 1), b i) →
      ∑ i ∈ Finset.range K, w i * a i ≤ ∑ i ∈ Finset.range K, w i * b i
  | 0, _, _, _, _, _, _ => by simp
  | 1, w, a, b, hw_nn, _, hpref => by
      simp only [Finset.sum_range_one]
      have h0 : a 0 ≤ b 0 := by simpa using hpref 0 (by omega)
      exact mul_le_mul_of_nonneg_left h0 (hw_nn 0 (by omega))
  | K + 2, w, a, b, hw_nn, hw_anti, hpref => by
      let w' : ℕ → ℝ := fun i => w i - w (K + 1)
      have hw'_nn : ∀ i, i < K + 1 → 0 ≤ w' i := by
        intro i hi
        dsimp only [w']
        have hstep : ∀ d, i + d ≤ K + 1 → w (i + d) ≤ w i := by
          intro d
          induction d with
          | zero => intro _; exact le_rfl
          | succ d ih =>
            intro hd
            exact (hw_anti (i + d) (by omega)).trans (ih (by omega))
        have := hstep (K + 1 - i) (by omega)
        rw [show i + (K + 1 - i) = K + 1 by omega] at this
        linarith
      have hw'_anti : ∀ i, i + 1 < K + 1 → w' (i + 1) ≤ w' i := by
        intro i hi; dsimp only [w']; linarith [hw_anti i (by omega)]
      have hih := abel_sum_le (K + 1) w' a b hw'_nn hw'_anti (fun R hR => hpref R (by omega))
      have hlast := hpref (K + 1) (by omega)
      have hrew_a : ∑ i ∈ Finset.range (K + 2), w i * a i =
          (∑ i ∈ Finset.range (K + 1), w' i * a i) +
          w (K + 1) * ∑ i ∈ Finset.range (K + 2), a i := by
        rw [Finset.sum_range_succ, Finset.sum_range_succ (f := a), mul_add, Finset.mul_sum]
        dsimp only [w']
        simp_rw [sub_mul]
        rw [Finset.sum_sub_distrib]
        ring
      have hrew_b : ∑ i ∈ Finset.range (K + 2), w i * b i =
          (∑ i ∈ Finset.range (K + 1), w' i * b i) +
          w (K + 1) * ∑ i ∈ Finset.range (K + 2), b i := by
        rw [Finset.sum_range_succ, Finset.sum_range_succ (f := b), mul_add, Finset.mul_sum]
        dsimp only [w']
        simp_rw [sub_mul]
        rw [Finset.sum_sub_distrib]
        ring
      rw [hrew_a, hrew_b]
      have hmul := mul_le_mul_of_nonneg_left hlast (hw_nn (K + 1) (by omega))
      linarith

set_option maxHeartbeats 800000 in
private lemma zw_linf_legendre_bound {n k m : ℕ} (O : AUSO n) (v0 : Cube n)
    (hk : 1 ≤ k) (hm : 2 ≤ m) (hmk : 2 * m ≤ k + 1)
    {lam nu : ℝ} (hlam : 0 < lam) (hnu : 0 < nu) (hs : 1 / 2 ≤ lam / nu)
    (u : ℕ → ℕ → ℝ)
    (hu_bd : ∀ d ∈ Finset.Icc k n, ∀ i < m - 1, 1 / 2 ≤ u d i ∧ u d i ≤ lam / nu)
    (hu_mono : ∀ d ∈ Finset.Icc k n, ∀ i, i + 1 < m - 1 → u d i ≤ u d (i + 1)) :
    expSteps O v0 ≤
      lam * ((2 * m - 1 : ℕ) : ℝ) +
      nu * (m : ℝ) * ((2 ^ n : ℝ) - 1) +
      ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) +
      ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
        max 0 (1 - lam + nu * (
          ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) * (lam / nu - 1 / 2) ^ 2 / 2 +
          ∑ i ∈ Finset.range (m - 1),
            ((lam / nu - u d i) * (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) +
             max 0 (((4 * (i + 1) - 1 : ℕ) : ℝ) * ((2 * (i + 1)).factorial : ℝ) /
                 ((d : ℝ) * (k : ℝ) ^ (2 * (i + 1))) -
               ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) *
               (u d i - 1 / 2) ^ 2 / 2))) := by
  classical
  let G := Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card)
  let s : ℝ := lam / nu
  let capTop : ℕ → ℝ := fun d => ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))
  let capMid : ℕ → ℕ → ℝ := fun d i =>
    ((4 * (i + 1) - 1 : ℕ) : ℝ) * ((2 * (i + 1)).factorial : ℝ) /
      ((d : ℝ) * (k : ℝ) ^ (2 * (i + 1)))
  let exc : ℕ → ℝ := fun d =>
    1 - lam + nu * (
      capTop d * (s - 1 / 2) ^ 2 / 2 +
      ∑ i ∈ Finset.range (m - 1),
        ((s - u d i) * (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) +
         max 0 (capMid d i - capTop d) * (u d i - 1 / 2) ^ 2 / 2))
  -- Pointwise bound on every x ∈ G!
  have hpt_G : ∀ x ∈ G,
      1 - lam * hitProb O k (2 * m) x -
        nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x)) ≤
      exc (outIdx O x).card := by
    intro x hx
    have hdeg_ge : k ≤ (outIdx O x).card := (Finset.mem_filter.mp hx).2
    have hdeg_mem : (outIdx O x).card ∈ Finset.Icc k n :=
      Finset.mem_Icc.mpr ⟨hdeg_ge, (Finset.card_le_univ _).trans_eq (Finset.card_fin n)⟩
    set d : ℕ := (outIdx O x).card
    let rx : Cube n → ℝ := fun w =>
      ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
        walkPos x σ (zwStopAux σ m) = w), goodProb O k x σ
    have hrx_nn : ∀ w, 0 ≤ rx w := fun w =>
      Finset.sum_nonneg (fun _ _ => goodProb_nonneg O k x _)
    have hrx_sum : ∑ w : Cube n, rx w = 1 - hitProb O k (2 * m) x := by
      dsimp only [rx]
      rw [Finset.sum_fiberwise_of_maps_to (s := (Finset.univ : Finset (Fin (2 * m) → Fin n)))
        (t := (Finset.univ : Finset (Cube n))) (g := fun σ => walkPos x σ (zwStopAux σ m))
        (fun _ _ => Finset.mem_univ _)]
      unfold hitProb; ring
    -- Every w with rx w ≠ 0 has parity w = parity x, rank w > rank x, and hammingCard x w = 2*r for some 1 ≤ r ≤ m!
    have hrx_supp : ∀ w : Cube n, rx w ≠ 0 →
        parity w = parity x ∧ (topoRank O x : ℕ) < (topoRank O w : ℕ) := by
      intro w hne
      obtain ⟨σ, hσ, hgp⟩ := Finset.exists_ne_zero_of_sum_ne_zero hne
      have hpos : walkPos x σ (zwStopAux σ m) = w := (Finset.mem_filter.mp hσ).2
      have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
      have h2 : ¬ hasRepeatBefore σ 2 := not_hasRepeatBefore_two O hwp
      have hle : zwStopAux σ m ≤ 2 * m := zwStopAux_le σ m
      have hge2 : 2 ≤ zwStopAux σ m := zwStopAux_pos h2 m (by omega)
      have hev : zwStopAux σ m % 2 = 0 := zwStopAux_even σ m
      rw [← hpos]
      refine ⟨?_, ?_⟩
      · simpa [hev] using walkPos_parity x σ (zwStopAux σ m) hle
      · have := walkProb_ne_zero_rank_mono O x σ hwp 0 (zwStopAux σ m) (by omega) hle
        rwa [walkPos_zero] at this
    -- Connecting rx to transAbsPow rank jump!
    have hrx_jump :
        ∑ w : Cube n, rx w * (phiParity O (parity x) w - phiParity O (parity x) x) ≤
        ∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x) := by
      have hrew :
          ∑ w : Cube n, rx w * (phiParity O (parity x) w - phiParity O (parity x) x) =
          ∑ σ : Fin (2 * m) → Fin n,
            goodProb O k x σ *
              (phiParity O (parity x) (walkPos x σ (zwStopAux σ m)) - phiParity O (parity x) x) := by
        dsimp only [rx]
        have h1 : ∀ w : Cube n,
            (∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => walkPos x σ (zwStopAux σ m) = w),
              goodProb O k x σ) * (phiParity O (parity x) w - phiParity O (parity x) x) =
            ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => walkPos x σ (zwStopAux σ m) = w),
              goodProb O k x σ *
                (phiParity O (parity x) (walkPos x σ (zwStopAux σ m)) - phiParity O (parity x) x) := by
          intro w; rw [Finset.sum_mul]
          apply Finset.sum_congr rfl; intro σ hσ; rw [(Finset.mem_filter.mp hσ).2]
        rw [Finset.sum_congr rfl (fun w _ => h1 w)]
        exact Finset.sum_fiberwise_of_maps_to (fun _ _ => Finset.mem_univ _) _
      rw [hrew]
      exact goodProb_stop_le_abs_jump O hk hdeg_ge (fun σ => zwStopAux σ m)
        (fun σ _ => zwStopAux_le σ m)
    -- Every walk with goodProb ≠ 0 lands at hammingCard = zwStopAux σ m!
    have hham_zw : ∀ σ : Fin (2 * m) → Fin n, goodProb O k x σ ≠ 0 →
        hammingCard x (walkPos x σ (zwStopAux σ m)) = zwStopAux σ m := by
      intro σ hgp
      have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
      have h2 : ¬ hasRepeatBefore σ 2 := not_hasRepeatBefore_two O hwp
      have hle : zwStopAux σ m ≤ 2 * m := zwStopAux_le σ m
      have hge2 : 2 ≤ zwStopAux σ m := zwStopAux_pos h2 m (by omega)
      have hev : zwStopAux σ m % 2 = 0 := zwStopAux_even σ m
      let L := zwStopAux σ m
      have hno : ¬ hasRepeatBefore σ L := by
        by_cases htop : L = 2 * m
        · rw [htop]; exact (zwStopAux_eq_top_iff σ (by omega)).mp htop
        · obtain ⟨r, hr⟩ : ∃ r, L = 2 * r := ⟨L / 2, by omega⟩
          have hr1 : 1 ≤ r := by omega
          have hrm : r < m := by omega
          have := (zwStopAux_eq_mid_iff h2 m r hr1 hrm).mp hr
          rw [hr]; exact this.1
      let τ : Fin L → Fin n := fun i => σ ⟨i.1, by omega⟩
      have hτ_inj : Function.Injective τ := by
        intro a b hab
        by_contra hne
        rcases lt_or_gt_of_ne (Fin.val_ne_of_ne hne) with hlt | hgt
        · exact hno ⟨⟨a.1, by omega⟩, ⟨b.1, by omega⟩, hlt, b.2, hab⟩
        · exact hno ⟨⟨b.1, by omega⟩, ⟨a.1, by omega⟩, hgt, a.2, hab.symm⟩
      have hpos_eq : walkPos x σ L = walkPos x τ L := by
        have hstep : ∀ s, s ≤ L → walkPos x σ s = walkPos x τ s := by
          intro s
          induction s with
          | zero => intro _; simp [walkPos_zero]
          | succ s' ih =>
            intro hs'
            rw [walkPos_step_eq x σ s' (by omega), walkPos_step_eq x τ s' (by omega), ih (by omega)]
        exact hstep L le_rfl
      rw [hpos_eq]
      exact hammingCard_walkPos_inj x τ hτ_inj
    -- Pointwise cap bounds on rx w by hammingCard x w!
    have hrx_cap_top : ∀ w : Cube n, hammingCard x w = 2 * m → rx w ≤ capTop d := by
      intro w hw
      dsimp only [rx, capTop]
      have hsub : ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
            walkPos x σ (zwStopAux σ m) = w), goodProb O k x σ ≤
          ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
            Function.Injective σ ∧ walkPos x σ (2 * m) = w), goodProb O k x σ := by
        rw [Finset.sum_filter, Finset.sum_filter]
        apply Finset.sum_le_sum; intro σ _
        by_cases hgp : goodProb O k x σ = 0
        · simp [hgp]
        · split_ifs with h1 h2
          · exact le_rfl
          · exfalso; apply h2
            have hzw_eq : zwStopAux σ m = 2 * m := by rw [← hham_zw σ hgp, h1, hw]
            have hinj : Function.Injective σ :=
              (not_hasRepeatBefore_iff_inj σ).mp ((zwStopAux_eq_top_iff σ (by omega)).mp hzw_eq)
            rw [hzw_eq] at h1
            exact ⟨hinj, h1⟩
          · exact goodProb_nonneg O k x σ
          · exact le_rfl
      exact hsub.trans (zw_cap_top O hk (by omega) x w)
    have hrx_cap_mid : ∀ w : Cube n, ∀ i < m - 1,
        hammingCard x w = 2 * (i + 1) → rx w ≤ capMid d i := by
      intro w i hi hw
      dsimp only [rx, capMid]
      have hsub : ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
            walkPos x σ (zwStopAux σ m) = w), goodProb O k x σ ≤
          ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
            ¬ hasRepeatBefore σ (2 * (i + 1)) ∧ hasRepeatBefore σ (2 * (i + 1) + 2) ∧
            walkPos x σ (2 * (i + 1)) = w), goodProb O k x σ := by
        rw [Finset.sum_filter, Finset.sum_filter]
        apply Finset.sum_le_sum; intro σ _
        by_cases hgp : goodProb O k x σ = 0
        · simp [hgp]
        · split_ifs with h1 h2
          · exact le_rfl
          · exfalso; apply h2
            have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
            have h2' : ¬ hasRepeatBefore σ 2 := not_hasRepeatBefore_two O hwp
            have hzw_eq : zwStopAux σ m = 2 * (i + 1) := by rw [← hham_zw σ hgp, h1, hw]
            have hmid := (zwStopAux_eq_mid_iff h2' m (i + 1) (by omega) (by omega)).mp hzw_eq
            exact ⟨hmid.1, hmid.2, by rwa [← hzw_eq]⟩
          · exact goodProb_nonneg O k x σ
          · exact le_rfl
      have hcap := zw_cap_mid_aux O hk (t := 2 * m) (a := 2 * (i + 1)) (by omega) (by omega) x w
      have h4 : 2 * (2 * (i + 1)) - 1 = 4 * (i + 1) - 1 := by omega
      rw [h4] at hcap
      exact hsub.trans hcap
    -- Rank counting on S = {w | rx w ≠ 0}!
    let S := Finset.univ.filter (fun w : Cube n => rx w ≠ 0)
    obtain ⟨ord, hord⟩ := rank_counting_phiParity O x (parity x) S
      (fun w hw => hrx_supp w (Finset.mem_filter.mp hw).2)
    let rS : Fin S.card → ℝ := fun j => rx (ord j).1
    have hrS_nn : ∀ j, 0 ≤ rS j := fun j => hrx_nn (ord j).1
    have hsum_rS : ∑ j : Fin S.card, rS j = 1 - hitProb O k (2 * m) x := by
      calc ∑ j : Fin S.card, rx (ord j).1
          = ∑ w : S, rx w.1 := Equiv.sum_comp ord (fun w : S => rx w.1)
        _ = ∑ w ∈ S, rx w := Finset.sum_coe_sort S (fun w => rx w)
        _ = ∑ w : Cube n, rx w := by
            rw [Finset.sum_filter]
            apply Finset.sum_congr rfl; intro w _; by_cases h : rx w = 0 <;> simp [h]
        _ = 1 - hitProb O k (2 * m) x := hrx_sum
    have hjump_ge : ∑ j : Fin S.card, ((j : ℕ) + 1 : ℝ) * rS j ≤
        ∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x) := by
      calc ∑ j : Fin S.card, ((j : ℕ) + 1 : ℝ) * rS j
          ≤ ∑ j : Fin S.card, (phiParity O (parity x) (ord j).1 - phiParity O (parity x) x) * rS j :=
            Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_right (hord j) (hrS_nn j))
        _ = ∑ w : S, rx w.1 * (phiParity O (parity x) w.1 - phiParity O (parity x) x) := by
            rw [← Equiv.sum_comp ord (fun w : S => rx w.1 *
              (phiParity O (parity x) w.1 - phiParity O (parity x) x))]
            apply Finset.sum_congr rfl; intro j _; ring
        _ = ∑ w ∈ S, rx w * (phiParity O (parity x) w - phiParity O (parity x) x) :=
            Finset.sum_coe_sort S (fun w => rx w * (phiParity O (parity x) w - phiParity O (parity x) x))
        _ = ∑ w : Cube n, rx w * (phiParity O (parity x) w - phiParity O (parity x) x) := by
            rw [Finset.sum_filter]
            apply Finset.sum_congr rfl; intro w _; by_cases h : rx w = 0 <;> simp [h]
        _ ≤ _ := hrx_jump
    -- Step 1 of Legendre dual: 1 - lam * hitProb - nu * jump <= 1 - lam + nu * ∑ max 0 (s - (j+1)) * rS j!
    have hstep1 :
        1 - lam * hitProb O k (2 * m) x -
          nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
            (phiParity O (parity x) w - phiParity O (parity x) x)) ≤
        1 - lam + nu * ∑ j : Fin S.card, max 0 (s - ((j : ℕ) + 1 : ℝ)) * rS j := by
      have hid : 1 - lam * hitProb O k (2 * m) x -
          nu * ∑ j : Fin S.card, ((j : ℕ) + 1 : ℝ) * rS j =
          1 - lam + nu * ∑ j : Fin S.card, (s - ((j : ℕ) + 1 : ℝ)) * rS j := by
        have hhit : hitProb O k (2 * m) x = 1 - ∑ j : Fin S.card, rS j := by linarith
        rw [hhit, Finset.mul_sum, Finset.mul_sum]
        have h1 : lam * (1 - ∑ j : Fin S.card, rS j) = lam - ∑ j : Fin S.card, lam * rS j := by
          rw [mul_sub, mul_one, Finset.mul_sum]
        rw [h1]
        have h2 : ∑ j : Fin S.card, nu * ((s - ((j : ℕ) + 1 : ℝ)) * rS j) =
            (∑ j : Fin S.card, lam * rS j) - ∑ j : Fin S.card, nu * (((j : ℕ) + 1 : ℝ) * rS j) := by
          rw [← Finset.sum_sub_distrib]
          apply Finset.sum_congr rfl; intro j _
          dsimp only [s]; field_simp
        linarith
      have hmax : ∑ j : Fin S.card, (s - ((j : ℕ) + 1 : ℝ)) * rS j ≤
          ∑ j : Fin S.card, max 0 (s - ((j : ℕ) + 1 : ℝ)) * rS j :=
        Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_right (le_max_right _ _) (hrS_nn j))
      nlinarith
    -- Step 2: Split rS j = min (rS j) (capTop d) + max 0 (rS j - capTop d) and partition by bucket!
    let M : ℕ → ℝ := fun i =>
      ∑ j ∈ Finset.univ.filter (fun j : Fin S.card => hammingCard x (ord j).1 = 2 * (i + 1)), rS j
    have hsplit_r :
        ∑ j : Fin S.card, max 0 (s - ((j : ℕ) + 1 : ℝ)) * rS j ≤
        capTop d * (s - 1 / 2) ^ 2 / 2 +
        ∑ i ∈ Finset.range (m - 1),
          ((s - u d i) * M i + max 0 (capMid d i - capTop d) * (u d i - 1 / 2) ^ 2 / 2) := by
      have hdecomp : ∀ j : Fin S.card,
          rS j = min (rS j) (capTop d) + max 0 (rS j - capTop d) := by
        intro j
        rcases le_total (rS j) (capTop d) with hle | hge
        · rw [min_eq_left hle, max_eq_left (by linarith)]; ring
        · rw [min_eq_right hge, max_eq_right (by linarith)]; ring
      have hcapTop_nn : 0 ≤ capTop d :=
        div_nonneg (Nat.cast_nonneg _) (mul_nonneg (Nat.cast_nonneg _) (pow_nonneg (Nat.cast_nonneg _) _))
      have hpt_j : ∀ j : Fin S.card,
          max 0 (s - ((j : ℕ) + 1 : ℝ)) * rS j =
          max 0 (s - ((j : ℕ) + 1 : ℝ)) * min (rS j) (capTop d) +
          max 0 (s - ((j : ℕ) + 1 : ℝ)) * max 0 (rS j - capTop d) := by
        intro j; conv_lhs => rw [hdecomp j, mul_add]
      rw [Finset.sum_congr rfl (fun j _ => hpt_j j), Finset.sum_add_distrib]
      apply add_le_add
      · -- Term 0: ∑ max 0 (s - (j+1)) * min (rS j) (capTop d) ≤ capTop d * (s - 1/2)^2 / 2
        calc ∑ j : Fin S.card, max 0 (s - ((j : ℕ) + 1 : ℝ)) * min (rS j) (capTop d)
            ≤ ∑ j : Fin S.card, max 0 (s - ((j : ℕ) + 1 : ℝ)) * capTop d :=
              Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_left (min_le_right _ _) (le_max_left _ _))
          _ = (∑ j : Fin S.card, max 0 (s - ((j : ℕ) + 1 : ℝ))) * capTop d := (Finset.sum_mul _ _ _).symm
          _ ≤ ((s - 1 / 2) ^ 2 / 2) * capTop d :=
              mul_le_mul_of_nonneg_right (sum_max_zero_sub_le S.card hs) hcapTop_nn
          _ = capTop d * (s - 1 / 2) ^ 2 / 2 := by ring
      · -- Repeat buckets: every j with max 0 (rS j - capTop d) ≠ 0 has hammingCard = 2*(i+1) for some i < m-1!
        have hzero_other : ∀ j : Fin S.card,
            (∀ i < m - 1, hammingCard x (ord j).1 ≠ 2 * (i + 1)) →
            max 0 (rS j - capTop d) = 0 := by
          intro j hall
          have hne : rx (ord j).1 ≠ 0 := (Finset.mem_filter.mp (ord j).2).2
          obtain ⟨σ, hσ, hgp⟩ := Finset.exists_ne_zero_of_sum_ne_zero hne
          have hpos : walkPos x σ (zwStopAux σ m) = (ord j).1 := (Finset.mem_filter.mp hσ).2
          have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
          have h2 : ¬ hasRepeatBefore σ 2 := not_hasRepeatBefore_two O hwp
          have hham : hammingCard x (ord j).1 = zwStopAux σ m := by rw [← hpos]; exact hham_zw σ hgp
          have hle := zwStopAux_le σ m
          have hge2 := zwStopAux_pos h2 m (by omega)
          have hev := zwStopAux_even σ m
          have htop : hammingCard x (ord j).1 = 2 * m := by
            by_contra hnt
            have hi_lt : zwStopAux σ m / 2 - 1 < m - 1 := by omega
            have hEq : hammingCard x (ord j).1 = 2 * ((zwStopAux σ m / 2 - 1) + 1) := by omega
            exact hall (zwStopAux σ m / 2 - 1) hi_lt hEq
          have hbd := hrx_cap_top (ord j).1 htop
          exact max_eq_left (by linarith)
        have hpart_j :
            ∑ j : Fin S.card, max 0 (s - ((j : ℕ) + 1 : ℝ)) * max 0 (rS j - capTop d) =
            ∑ i ∈ Finset.range (m - 1),
              ∑ j ∈ Finset.univ.filter (fun j : Fin S.card => hammingCard x (ord j).1 = 2 * (i + 1)),
                max 0 (s - ((j : ℕ) + 1 : ℝ)) * max 0 (rS j - capTop d) := by
          rw [← Finset.sum_biUnion]
          · symm; apply Finset.sum_subset (Finset.subset_univ _)
            intro j _ hnot
            have hall : ∀ i < m - 1, hammingCard x (ord j).1 ≠ 2 * (i + 1) := by
              intro i hi heq
              exact hnot (Finset.mem_biUnion.mpr ⟨i, Finset.mem_range.mpr hi,
                Finset.mem_filter.mpr ⟨Finset.mem_univ _, heq⟩⟩)
            rw [hzero_other j hall, mul_zero]
          · intro i1 _ i2 _ hne
            dsimp only [Function.onFun]
            rw [Finset.disjoint_left]
            intro j h1 h2
            have e1 := (Finset.mem_filter.mp h1).2
            have e2 := (Finset.mem_filter.mp h2).2
            omega
        rw [hpart_j]
        apply Finset.sum_le_sum; intro i hi
        have hi_lt : i < m - 1 := Finset.mem_range.mp hi
        obtain ⟨hu_lo, hu_hi⟩ := hu_bd d hdeg_mem i hi_lt
        let Bi := Finset.univ.filter (fun j : Fin S.card => hammingCard x (ord j).1 = 2 * (i + 1))
        have hpt_i : ∀ j ∈ Bi,
            max 0 (s - ((j : ℕ) + 1 : ℝ)) * max 0 (rS j - capTop d) ≤
            (s - u d i) * rS j +
            max 0 (capMid d i - capTop d) * max 0 (u d i - ((j : ℕ) + 1 : ℝ)) := by
          intro j hj
          have hham : hammingCard x (ord j).1 = 2 * (i + 1) := (Finset.mem_filter.mp hj).2
          have hcap_j : rS j ≤ capMid d i := hrx_cap_mid (ord j).1 i hi_lt hham
          have hcut : max 0 (s - ((j : ℕ) + 1 : ℝ)) ≤
              (s - u d i) + max 0 (u d i - ((j : ℕ) + 1 : ℝ)) := by
            apply max_le
            · linarith [le_max_left (0 : ℝ) (u d i - ((j : ℕ) + 1 : ℝ))]
            · linarith [le_max_right (0 : ℝ) (u d i - ((j : ℕ) + 1 : ℝ))]
          have hex_le_r : max 0 (rS j - capTop d) ≤ rS j := by
            apply max_le (hrS_nn j)
            linarith
          have hex_le_cap : max 0 (rS j - capTop d) ≤ max 0 (capMid d i - capTop d) :=
            max_le_max_left 0 (by linarith)
          calc max 0 (s - ((j : ℕ) + 1 : ℝ)) * max 0 (rS j - capTop d)
              ≤ ((s - u d i) + max 0 (u d i - ((j : ℕ) + 1 : ℝ))) * max 0 (rS j - capTop d) :=
                mul_le_mul_of_nonneg_right hcut (le_max_left _ _)
            _ = (s - u d i) * max 0 (rS j - capTop d) +
                max 0 (rS j - capTop d) * max 0 (u d i - ((j : ℕ) + 1 : ℝ)) := by ring
            _ ≤ (s - u d i) * rS j +
                max 0 (capMid d i - capTop d) * max 0 (u d i - ((j : ℕ) + 1 : ℝ)) :=
                add_le_add (mul_le_mul_of_nonneg_left hex_le_r (by linarith))
                  (mul_le_mul_of_nonneg_right hex_le_cap (le_max_left _ _))
        calc ∑ j ∈ Bi, max 0 (s - ((j : ℕ) + 1 : ℝ)) * max 0 (rS j - capTop d)
            ≤ ∑ j ∈ Bi, ((s - u d i) * rS j +
                max 0 (capMid d i - capTop d) * max 0 (u d i - ((j : ℕ) + 1 : ℝ))) :=
              Finset.sum_le_sum hpt_i
          _ = (s - u d i) * M i +
              max 0 (capMid d i - capTop d) * ∑ j ∈ Bi, max 0 (u d i - ((j : ℕ) + 1 : ℝ)) := by
              rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
          _ ≤ (s - u d i) * M i +
              max 0 (capMid d i - capTop d) * ∑ j : Fin S.card, max 0 (u d i - ((j : ℕ) + 1 : ℝ)) := by
              apply add_le_add le_rfl
              apply mul_le_mul_of_nonneg_left _ (le_max_left _ _)
              exact Finset.sum_le_univ_sum_of_nonneg (fun _ => le_max_left _ _)
          _ ≤ (s - u d i) * M i +
              max 0 (capMid d i - capTop d) * ((u d i - 1 / 2) ^ 2 / 2) := by
              apply add_le_add le_rfl
              exact mul_le_mul_of_nonneg_left (sum_max_zero_sub_le S.card hu_lo) (le_max_left _ _)
          _ = (s - u d i) * M i + max 0 (capMid d i - capTop d) * (u d i - 1 / 2) ^ 2 / 2 := by ring
    -- Step 3: Abel summation on ∑ i ∈ range (m - 1), (s - u d i) * M i!
    have hpref_M : ∀ R < m - 1,
        ∑ i ∈ Finset.range (R + 1), M i ≤
        ∑ i ∈ Finset.range (R + 1), (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) := by
      intro R hR
      have htele : ∑ i ∈ Finset.range (R + 1),
          (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) =
          1 - survA k (2 * (R + 1) + 2) := by
        induction R with
        | zero => simp [survA_two]
        | succ R' ih =>
          rw [Finset.sum_range_succ, ih (by omega)]
          have : 2 * (R' + 1) + 2 = 2 * (R' + 1 + 1) := by omega
          rw [this]; ring
      rw [htele]
      -- Identify ∑ i ∈ range (R + 1), M i with ∑ σ with hasRepeatBefore σ (2*(R+1)+2), goodProb!
      have hM_sum_le : ∑ i ∈ Finset.range (R + 1), M i ≤
          ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
            hasRepeatBefore σ (2 * (R + 1) + 2)), goodProb O k x σ := by
        -- Rewrite M i as sum over w ∈ Cube n with hammingCard x w = 2*(i+1)!
        have hM_eq : ∀ i, M i =
            ∑ w ∈ Finset.univ.filter (fun w : Cube n => hammingCard x w = 2 * (i + 1)), rx w := by
          intro i
          dsimp only [M, rS]
          have h1 : ∑ j ∈ Finset.univ.filter (fun j : Fin S.card => hammingCard x (ord j).1 = 2 * (i + 1)),
              rx (ord j).1 =
              ∑ j : Fin S.card, if hammingCard x (ord j).1 = 2 * (i + 1) then rx (ord j).1 else 0 :=
            Finset.sum_filter _ _
          rw [h1, Equiv.sum_comp ord (fun w : S => if hammingCard x w.1 = 2 * (i + 1) then rx w.1 else 0),
              Finset.sum_coe_sort S (fun w => if hammingCard x w = 2 * (i + 1) then rx w else 0),
              Finset.sum_filter, Finset.sum_filter]
          apply Finset.sum_congr rfl; intro w _
          by_cases hr0 : rx w = 0 <;> by_cases hh : hammingCard x w = 2 * (i + 1) <;> simp [hr0, hh]
        rw [Finset.sum_congr rfl (fun i _ => hM_eq i)]
        have hdisjW : Set.PairwiseDisjoint (Finset.range (R + 1) : Set ℕ)
            (fun i => Finset.univ.filter (fun w : Cube n => hammingCard x w = 2 * (i + 1))) := by
          intro i1 _ i2 _ hne
          dsimp only [Function.onFun]
          rw [Finset.disjoint_left]; intro w h1 h2
          have e1 := (Finset.mem_filter.mp h1).2
          have e2 := (Finset.mem_filter.mp h2).2
          omega
        rw [← Finset.sum_biUnion hdisjW]
        -- Expand rx w and use fiberwise sum!
        let W := (Finset.range (R + 1)).biUnion
          (fun i => Finset.univ.filter (fun w : Cube n => hammingCard x w = 2 * (i + 1)))
        calc ∑ w ∈ W, rx w
            = ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
                walkPos x σ (zwStopAux σ m) ∈ W), goodProb O k x σ := by
              dsimp only [rx]
              rw [← Finset.sum_biUnion]
              · apply Finset.sum_congr _ (fun _ _ => rfl)
                ext σ; simp only [Finset.mem_biUnion, Finset.mem_filter, Finset.mem_univ, true_and]
                exact ⟨fun ⟨w, hw, hp⟩ => by rwa [hp], fun h => ⟨walkPos x σ (zwStopAux σ m), h, rfl⟩⟩
              · intro w1 _ w2 _ hne
                dsimp only [Function.onFun]
                rw [Finset.disjoint_left]; intro σ h1 h2
                have e1 := (Finset.mem_filter.mp h1).2
                have e2 := (Finset.mem_filter.mp h2).2
                exact hne (e1.symm.trans e2)
          _ ≤ ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
                hasRepeatBefore σ (2 * (R + 1) + 2)), goodProb O k x σ := by
              rw [Finset.sum_filter, Finset.sum_filter]
              apply Finset.sum_le_sum; intro σ _
              by_cases hgp : goodProb O k x σ = 0
              · simp [hgp]
              · split_ifs with h1 h2
                · exact le_rfl
                · exfalso; apply h2
                  obtain ⟨i, hi, hw⟩ := Finset.mem_biUnion.mp h1
                  have hi_lt : i < R + 1 := Finset.mem_range.mp hi
                  have hham : hammingCard x (walkPos x σ (zwStopAux σ m)) = 2 * (i + 1) :=
                    (Finset.mem_filter.mp hw).2
                  have hzw_le : zwStopAux σ m ≤ 2 * (R + 1) := by
                    rw [← hham_zw σ hgp, hham]; omega
                  exact (zwStopAux_le_iff m (R + 1) (by omega) (by omega)).mp hzw_le
                · exact goodProb_nonneg O k x σ
                · exact le_rfl
      exact hM_sum_le.trans (sum_goodProb_hasRepeatBefore_le O hk (by omega) (by omega) hdeg_ge)
    have habel := abel_sum_le (m - 1) (fun i => s - u d i) M
      (fun i => survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2))
      (fun i hi => by linarith [(hu_bd d hdeg_mem i hi).2])
      (fun i hi => by linarith [hu_mono d hdeg_mem i hi])
      hpref_M
    have harea :
        ∑ j : Fin S.card, max 0 (s - ((j : ℕ) + 1 : ℝ)) * rS j ≤
        capTop d * (s - 1 / 2) ^ 2 / 2 +
        ∑ i ∈ Finset.range (m - 1),
          ((s - u d i) * (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) +
           max 0 (capMid d i - capTop d) * (u d i - 1 / 2) ^ 2 / 2) := by
      refine hsplit_r.trans ?_
      rw [Finset.sum_add_distrib, Finset.sum_add_distrib]
      linarith
    dsimp only [exc]
    nlinarith
  -- Sum hpt_G over G using hitProb_global_budget and halved_parity_telescoping!
  have hG_sub : G ⊆ Finset.univ.erase (globalSink O) := by
    intro x hx; rw [Finset.mem_erase]
    exact ⟨fun hs => by have h1 := (Finset.mem_filter.mp hx).2; have h0 := (card_outIdx_eq_zero_iff O x).mpr hs; omega,
      Finset.mem_univ x⟩
  have htel := halved_parity_telescoping O v0 m
  have hhit_bud := hitProb_global_budget O v0 hk (t := 2 * m) (by omega)
  have hjump_nn_all : ∀ x ∈ Finset.univ.erase (globalSink O),
      0 ≤ ∑ w : Cube n, transAbsPow O (2 * m) x w *
        (phiParity O (parity x) w - phiParity O (parity x) x) := by
    intro x _
    rw [t_step_abs_expand O (phiParity O (parity x)) (2 * m) x]
    apply Finset.sum_nonneg; intro r _
    apply Finset.sum_nonneg; intro y _
    exact mul_nonneg (transPow_nonneg O r x y) (phiParity_step_nonneg O (parity x) y)
  have htel_G :
      ∑ x ∈ G, visitProb O v0 x *
        (∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x)) ≤
      (m : ℝ) * ((2 ^ n : ℝ) - 1) :=
    (Finset.sum_le_sum_of_subset_of_nonneg hG_sub
      (fun x hx _ => mul_nonneg (visitProb_nonneg O v0 x) (hjump_nn_all x hx))).trans htel
  have hG_eq : ∑ x ∈ G, visitProb O v0 x = ∑ d ∈ Finset.Icc k n, layerSum O v0 d := by
    have hmaps : ∀ x ∈ G, (outIdx O x).card ∈ Finset.Icc k n := by
      intro x hx; rw [Finset.mem_Icc]
      exact ⟨(Finset.mem_filter.mp hx).2, (Finset.card_le_univ _).trans_eq (Finset.card_fin n)⟩
    rw [← Finset.sum_fiberwise_of_maps_to hmaps]
    apply Finset.sum_congr rfl; intro d hd
    have hdk := (Finset.mem_Icc.mp hd).1
    unfold layerSum
    apply Finset.sum_congr _ (fun _ _ => rfl)
    ext x; simp only [G, Finset.mem_filter, Finset.mem_univ, true_and]
    exact ⟨fun h => h.2, fun h => ⟨by omega, h⟩⟩
  have hE_split :
      expSteps O v0 = (∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) + ∑ x ∈ G, visitProb O v0 x := by
    rw [← sum_layerSum_eq_expSteps O v0, hG_eq]
    by_cases hkn : k ≤ n + 1
    · have hpart : Finset.Icc 1 n = Finset.Ico 1 k ∪ Finset.Icc k n := by
        ext d; simp only [Finset.mem_Icc, Finset.mem_union, Finset.mem_Ico]; omega
      have hdisj : Disjoint (Finset.Ico 1 k) (Finset.Icc k n) := by
        rw [Finset.disjoint_left]; intro d h1 h2
        rw [Finset.mem_Ico] at h1; rw [Finset.mem_Icc] at h2; omega
      rw [hpart, Finset.sum_union hdisj]
    · have hG0 : Finset.Icc k n = ∅ := Finset.Icc_eq_empty (by omega)
      have hsub : Finset.Icc 1 n ⊆ Finset.Ico 1 k := by
        intro d hd; rw [Finset.mem_Icc] at hd; rw [Finset.mem_Ico]; omega
      rw [hG0, Finset.sum_empty, add_zero]
      apply Finset.sum_subset hsub
      intro d hd hd_not
      unfold layerSum; apply Finset.sum_eq_zero; intro x hx; exfalso
      have hdeg := (Finset.mem_filter.mp hx).2
      have hle : (outIdx O x).card ≤ n := (Finset.card_le_univ _).trans_eq (Finset.card_fin n)
      have hd1 : 1 ≤ d := (Finset.mem_Ico.mp hd).1
      exact hd_not (Finset.mem_Icc.mpr ⟨hd1, by omega⟩)
  have hsum_G :
      ∑ x ∈ G, visitProb O v0 x -
        lam * (∑ x ∈ G, visitProb O v0 x * hitProb O k (2 * m) x) -
        nu * (∑ x ∈ G, visitProb O v0 x *
          (∑ w : Cube n, transAbsPow O (2 * m) x w *
            (phiParity O (parity x) w - phiParity O (parity x) x))) ≤
      ∑ d ∈ Finset.Icc k n, layerSum O v0 d * exc d := by
    have hlhs :
        ∑ x ∈ G, visitProb O v0 x -
          lam * (∑ x ∈ G, visitProb O v0 x * hitProb O k (2 * m) x) -
          nu * (∑ x ∈ G, visitProb O v0 x *
            (∑ w : Cube n, transAbsPow O (2 * m) x w *
              (phiParity O (parity x) w - phiParity O (parity x) x))) =
        ∑ x ∈ G, visitProb O v0 x *
          (1 - lam * hitProb O k (2 * m) x -
            nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
              (phiParity O (parity x) w - phiParity O (parity x) x))) := by
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl; intro x _; ring
    rw [hlhs]
    have hmaps : ∀ x ∈ G, (outIdx O x).card ∈ Finset.Icc k n := by
      intro x hx; rw [Finset.mem_Icc]
      exact ⟨(Finset.mem_filter.mp hx).2, (Finset.card_le_univ _).trans_eq (Finset.card_fin n)⟩
    calc ∑ x ∈ G, visitProb O v0 x *
          (1 - lam * hitProb O k (2 * m) x -
            nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
              (phiParity O (parity x) w - phiParity O (parity x) x)))
        ≤ ∑ x ∈ G, visitProb O v0 x * exc (outIdx O x).card :=
          Finset.sum_le_sum (fun x hx => mul_le_mul_of_nonneg_left (hpt_G x hx) (visitProb_nonneg O v0 x))
      _ = ∑ d ∈ Finset.Icc k n, layerSum O v0 d * exc d := by
          rw [← Finset.sum_fiberwise_of_maps_to hmaps]
          apply Finset.sum_congr rfl; intro d hd
          have hdk := (Finset.mem_Icc.mp hd).1
          unfold layerSum; rw [Finset.sum_mul]
          apply Finset.sum_congr _ (fun x hx => by rw [(Finset.mem_filter.mp hx).2])
          ext x; simp only [G, Finset.mem_filter, Finset.mem_univ, true_and]
          exact ⟨fun h => h.2, fun h => ⟨by omega, h⟩⟩
  have hB_le :
      ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) ≤
      ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) :=
    Finset.sum_le_sum (fun d _ => mul_le_mul_of_nonneg_right (layerSum_le_choose O v0 d) (by positivity))
  have hG_le :
      ∑ d ∈ Finset.Icc k n, layerSum O v0 d * exc d ≤
      ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) * max 0 (exc d) := by
    apply Finset.sum_le_sum; intro d _
    calc layerSum O v0 d * exc d
        ≤ layerSum O v0 d * max 0 (exc d) :=
          mul_le_mul_of_nonneg_left (le_max_right _ _) (layerSum_nonneg O v0 d)
      _ ≤ (n.choose d : ℝ) * max 0 (exc d) :=
          mul_le_mul_of_nonneg_right (layerSum_le_choose O v0 d) (le_max_left _ _)
  have hB_eq :
      ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) =
      (∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) +
      lam * ((2 * m - 1 : ℕ) : ℝ) * (∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl; intro d _; ring
  have hcombine :
      expSteps O v0 ≤
      lam * ((2 * m - 1 : ℕ) : ℝ) + nu * (m : ℝ) * ((2 ^ n : ℝ) - 1) +
      ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) +
      ∑ d ∈ Finset.Icc k n, layerSum O v0 d * exc d := by
    rw [hE_split, hB_eq]
    nlinarith [mul_le_mul_of_nonneg_left hhit_bud (le_of_lt hlam),
               mul_le_mul_of_nonneg_left htel_G (le_of_lt hnu)]
  dsimp only [exc, capTop, capMid, s] at hG_le hcombine
  linarith

/-! ### 1-Line Closed-Form L∞ Bound (Regimes 5 and 6, `n ≥ 88`) -/

private lemma linf_jump_lower {N : ℕ} (r : Fin N → ℝ) {δ : ℝ} (hδ : 0 < δ)
    (hr : ∀ j, 0 ≤ r j ∧ r j ≤ δ) :
    (∑ j : Fin N, r j) ^ 2 / (2 * δ) ≤ ∑ j : Fin N, ((j : ℕ) + 1 : ℝ) * r j := by
  set M := ∑ j : Fin N, r j
  have hM_nn : 0 ≤ M := Finset.sum_nonneg (fun j _ => (hr j).1)
  by_cases hsmall : M / δ < 1 / 2
  · have hM_lt : M < δ / 2 := by
      have := (div_lt_iff₀ hδ).mp hsmall; linarith
    have h1 : M ^ 2 / (2 * δ) ≤ M := by
      rw [div_le_iff₀ (by positivity)]
      nlinarith
    have h2 : M ≤ ∑ j : Fin N, ((j : ℕ) + 1 : ℝ) * r j := by
      dsimp only [M]
      apply Finset.sum_le_sum; intro j _
      have hge1 : (1 : ℝ) ≤ (j : ℕ) + 1 := by exact_mod_cast (Nat.succ_pos j.1)
      nlinarith [(hr j).1]
    linarith
  · push Not at hsmall
    set u := M / δ
    have h1 : u * M - ∑ j : Fin N, max 0 (u - ((j : ℕ) + 1 : ℝ)) * r j ≤
        ∑ j : Fin N, ((j : ℕ) + 1 : ℝ) * r j := by
      have hid : u * M - ∑ j : Fin N, (u - ((j : ℕ) + 1 : ℝ)) * r j =
          ∑ j : Fin N, ((j : ℕ) + 1 : ℝ) * r j := by
        dsimp only [M]; rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl; intro j _; ring
      have hle : ∑ j : Fin N, (u - ((j : ℕ) + 1 : ℝ)) * r j ≤
          ∑ j : Fin N, max 0 (u - ((j : ℕ) + 1 : ℝ)) * r j :=
        Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_right (le_max_right _ _) (hr j).1)
      linarith
    have h2 : ∑ j : Fin N, max 0 (u - ((j : ℕ) + 1 : ℝ)) * r j ≤ δ * (u ^ 2 / 2) := by
      calc ∑ j : Fin N, max 0 (u - ((j : ℕ) + 1 : ℝ)) * r j
          ≤ ∑ j : Fin N, max 0 (u - ((j : ℕ) + 1 : ℝ)) * δ :=
            Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_left (hr j).2 (le_max_left _ _))
        _ = (∑ j : Fin N, max 0 (u - ((j : ℕ) + 1 : ℝ))) * δ := (Finset.sum_mul _ _ _).symm
        _ ≤ ((u - 1 / 2) ^ 2 / 2) * δ :=
            mul_le_mul_of_nonneg_right (sum_max_zero_sub_le N hsmall) (le_of_lt hδ)
        _ ≤ (u ^ 2 / 2) * δ := by
            apply mul_le_mul_of_nonneg_right _ (le_of_lt hδ)
            nlinarith
        _ = δ * (u ^ 2 / 2) := by ring
    have h3 : u * M - δ * (u ^ 2 / 2) = M ^ 2 / (2 * δ) := by
      dsimp only [u]; field_simp; ring
    linarith

private lemma closed_linf_bound {n k m : ℕ} (O : AUSO n) (v0 : Cube n)
    (hk : 1 ≤ k) (hm : 1 ≤ m) (hmk : 2 * m ≤ k) :
    expSteps O v0 ≤
      (1 + 2 * ((2 * m - 1 : ℕ) : ℝ) / survA k (2 * m)) *
        (∑ d ∈ Finset.range k, (n.choose d : ℝ)) +
      (((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) /
        ((survA k (2 * m)) ^ 2 * (k : ℝ) ^ (2 * m))) * (2 : ℝ) ^ n := by
  classical
  let G := Finset.univ.filter (fun v : Cube n => k ≤ (outIdx O v).card)
  set A : ℝ := survA k (2 * m)
  have hA_pos : 0 < A := survA_pos (by omega) hk
  set δ : ℝ := ((2 * m).factorial : ℝ) / ((k : ℝ) ^ (2 * m))
  have hδ_pos : 0 < δ := by
    dsimp only [δ]; positivity
  set lam : ℝ := 2 / A
  set nu : ℝ := 2 * δ / A ^ 2
  have hlam_pos : 0 < lam := by dsimp only [lam]; positivity
  have hnu_pos : 0 < nu := by dsimp only [nu]; positivity
  -- Pointwise bound on every x ∈ G: 1 ≤ lam * hitProb x + nu * rankJump x!
  have hpt_G : ∀ x ∈ G,
      1 ≤ lam * hitProb O k (2 * m) x +
        nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x)) := by
    intro x hx
    have hdeg_ge : k ≤ (outIdx O x).card := (Finset.mem_filter.mp hx).2
    let rInj : Cube n → ℝ := fun w =>
      ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
        Function.Injective σ ∧ walkPos x σ (2 * m) = w), goodProb O k x σ
    have hr_nn : ∀ w, 0 ≤ rInj w := fun w =>
      Finset.sum_nonneg (fun _ _ => goodProb_nonneg O k x _)
    have hr_cap : ∀ w, rInj w ≤ δ := by
      intro w
      refine (zw_cap_top O hk (by omega) x w).trans ?_
      dsimp only [δ]
      apply div_le_div_of_nonneg_left (by positivity) (by positivity)
      have hdk : (k : ℝ) ≤ ((outIdx O x).card : ℝ) := by exact_mod_cast hdeg_ge
      have hpow : (k : ℝ) * (k : ℝ) ^ (2 * m - 1) = (k : ℝ) ^ (2 * m) := by
        rw [mul_comm, ← pow_succ, show 2 * m - 1 + 1 = 2 * m by omega]
      rw [← hpow]
      exact mul_le_mul_of_nonneg_right hdk (by positivity)
    have hr_supp : ∀ w, rInj w ≠ 0 →
        parity w = parity x ∧ (topoRank O x : ℕ) < (topoRank O w : ℕ) := by
      intro w hne
      obtain ⟨σ, hσ, hgp⟩ := Finset.exists_ne_zero_of_sum_ne_zero hne
      have hpos : walkPos x σ (2 * m) = w := (Finset.mem_filter.mp hσ).2.2
      have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
      rw [← hpos]
      refine ⟨?_, ?_⟩
      · simpa [Nat.mul_mod_right] using walkPos_parity x σ (2 * m) le_rfl
      · have := walkProb_ne_zero_rank_mono O x σ hwp 0 (2 * m) (by omega) le_rfl
        rwa [walkPos_zero] at this
    -- Lower bound on M_inj = ∑ w, rInj w ≥ A - hitProb x!
    have hM_ge : A - hitProb O k (2 * m) x ≤ ∑ w : Cube n, rInj w := by
      have hsum_eq : ∑ w : Cube n, rInj w =
          ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => Function.Injective σ),
            goodProb O k x σ := by
        dsimp only [rInj]
        have hrew : ∀ w : Cube n,
            Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
              Function.Injective σ ∧ walkPos x σ (2 * m) = w) =
            (Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => Function.Injective σ)).filter
              (fun σ => walkPos x σ (2 * m) = w) := by
          intro w; ext σ; simp
        simp_rw [hrew]
        exact Finset.sum_fiberwise_of_maps_to (fun _ _ => Finset.mem_univ _) _
      rw [hsum_eq]
      have htot :
          (∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => Function.Injective σ),
            goodProb O k x σ) +
          (∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => hasRepeatBefore σ (2 * m)),
            goodProb O k x σ) = 1 - hitProb O k (2 * m) x := by
        have hcomp : Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => hasRepeatBefore σ (2 * m)) =
            Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => ¬ Function.Injective σ) := by
          ext σ; simp [← not_hasRepeatBefore_iff_inj]
        rw [hcomp, Finset.sum_filter_add_sum_filter_not]
        unfold hitProb; ring
      have hrep := sum_goodProb_hasRepeatBefore_le O hk (t := 2 * m) (L := 2 * m) le_rfl (by omega) hdeg_ge
      linarith
    -- Jump lower bound via rank_counting_phiParity + linf_jump_lower!
    have hr_jump :
        ∑ w : Cube n, rInj w * (phiParity O (parity x) w - phiParity O (parity x) x) ≤
        ∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x) := by
      have hrew :
          ∑ w : Cube n, rInj w * (phiParity O (parity x) w - phiParity O (parity x) x) =
          ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => Function.Injective σ),
            goodProb O k x σ *
              (phiParity O (parity x) (walkPos x σ (2 * m)) - phiParity O (parity x) x) := by
        dsimp only [rInj]
        have h1 : ∀ w : Cube n,
            (∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n =>
                Function.Injective σ ∧ walkPos x σ (2 * m) = w),
              goodProb O k x σ) * (phiParity O (parity x) w - phiParity O (parity x) x) =
            ∑ σ ∈ (Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => Function.Injective σ)).filter
                (fun σ => walkPos x σ (2 * m) = w),
              goodProb O k x σ *
                (phiParity O (parity x) (walkPos x σ (2 * m)) - phiParity O (parity x) x) := by
          intro w; rw [Finset.sum_mul]
          apply Finset.sum_congr
          · ext σ; simp
          · intro σ hσ; rw [(Finset.mem_filter.mp hσ).2]
        rw [Finset.sum_congr rfl (fun w _ => h1 w)]
        exact Finset.sum_fiberwise_of_maps_to (fun _ _ => Finset.mem_univ _) _
      rw [hrew]
      have hsub :
          ∑ σ ∈ Finset.univ.filter (fun σ : Fin (2 * m) → Fin n => Function.Injective σ),
            goodProb O k x σ *
              (phiParity O (parity x) (walkPos x σ (2 * m)) - phiParity O (parity x) x) ≤
          ∑ σ : Fin (2 * m) → Fin n,
            goodProb O k x σ *
              (phiParity O (parity x) (walkPos x σ (2 * m)) - phiParity O (parity x) x) := by
        apply Finset.sum_le_univ_sum_of_nonneg
        intro σ
        by_cases hgp : goodProb O k x σ = 0
        · simp [hgp]
        · apply mul_nonneg (goodProb_nonneg O k x σ)
          have hwp : walkProb O x σ ≠ 0 := fun h => hgp (by simp [goodProb, h])
          have hlt := walkProb_ne_zero_rank_mono O x σ hwp 0 (2 * m) (by omega) le_rfl
          rw [walkPos_zero] at hlt
          linarith [phiParity_mono O (parity x) (le_of_lt hlt)]
      exact hsub.trans (goodProb_stop_le_abs_jump O hk hdeg_ge (fun _ => 2 * m) (fun _ _ => le_rfl))
    let S := Finset.univ.filter (fun w : Cube n => rInj w ≠ 0)
    obtain ⟨ord, hord⟩ := rank_counting_phiParity O x (parity x) S
      (fun w hw => hr_supp w (Finset.mem_filter.mp hw).2)
    let rS : Fin S.card → ℝ := fun j => rInj (ord j).1
    have hsum_rS : ∑ j : Fin S.card, rS j = ∑ w : Cube n, rInj w := by
      calc ∑ j : Fin S.card, rInj (ord j).1
          = ∑ w : S, rInj w.1 := Equiv.sum_comp ord (fun w : S => rInj w.1)
        _ = ∑ w ∈ S, rInj w := Finset.sum_coe_sort S _
        _ = ∑ w : Cube n, rInj w := by
            rw [Finset.sum_filter]
            apply Finset.sum_congr rfl; intro w _; by_cases h : rInj w = 0 <;> simp [h]
    have hjump_sq : (∑ w : Cube n, rInj w) ^ 2 / (2 * δ) ≤
        ∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x) := by
      rw [← hsum_rS]
      refine (linf_jump_lower rS hδ_pos (fun j => ⟨hr_nn _, hr_cap _⟩)).trans ?_
      calc ∑ j : Fin S.card, ((j : ℕ) + 1 : ℝ) * rS j
          ≤ ∑ j : Fin S.card, (phiParity O (parity x) (ord j).1 - phiParity O (parity x) x) * rS j :=
            Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_right (hord j) (hr_nn _))
        _ = ∑ w : S, rInj w.1 * (phiParity O (parity x) w.1 - phiParity O (parity x) x) := by
            rw [← Equiv.sum_comp ord (fun w : S => rInj w.1 *
              (phiParity O (parity x) w.1 - phiParity O (parity x) x))]
            apply Finset.sum_congr rfl; intro j _; ring
        _ = ∑ w ∈ S, rInj w * (phiParity O (parity x) w - phiParity O (parity x) x) :=
            Finset.sum_coe_sort S (fun w => rInj w * (phiParity O (parity x) w - phiParity O (parity x) x))
        _ = ∑ w : Cube n, rInj w * (phiParity O (parity x) w - phiParity O (parity x) x) := by
            rw [Finset.sum_filter]
            apply Finset.sum_congr rfl; intro w _; by_cases h : rInj w = 0 <;> simp [h]
        _ ≤ _ := hr_jump
    -- 1-line quadratic inequality: 1 - 2*(h/A) - (max 0 (1 - h/A))^2 ≤ 0!
    set h := hitProb O k (2 * m) x
    set M := ∑ w : Cube n, rInj w
    have hM_nn : 0 ≤ M := Finset.sum_nonneg (fun w _ => hr_nn w)
    have hquad : 1 ≤ lam * h + nu * (M ^ 2 / (2 * δ)) := by
      have hterm : nu * (M ^ 2 / (2 * δ)) = (M / A) ^ 2 := by
        dsimp only [nu]; field_simp
      rw [hterm]
      by_cases hleA : h ≤ A
      · have hMA : 1 - h / A ≤ M / A := by
          have : (A - h) / A ≤ M / A := div_le_div_of_nonneg_right hM_ge (le_of_lt hA_pos)
          have heq : (A - h) / A = 1 - h / A := by field_simp
          linarith
        have h1h_nn : 0 ≤ 1 - h / A := by
          have : h / A ≤ 1 := (div_le_one hA_pos).mpr hleA
          linarith
        have hsq : (1 - h / A) ^ 2 ≤ (M / A) ^ 2 := by nlinarith
        have hlamh : lam * h = 2 * (h / A) := by dsimp only [lam]; ring
        rw [hlamh]
        nlinarith [sq_nonneg (h / A)]
      · have hlamh : 2 ≤ lam * h := by
          dsimp only [lam]
          have : 1 ≤ h / A := (one_le_div hA_pos).mpr (le_of_not_ge hleA)
          linarith [show 2 / A * h = 2 * (h / A) by ring]
        nlinarith [sq_nonneg (M / A)]
    nlinarith
  -- Sum hpt_G over G using hitProb_global_budget and halved_parity_telescoping!
  have hG_sub : G ⊆ Finset.univ.erase (globalSink O) := by
    intro x hx; rw [Finset.mem_erase]
    exact ⟨fun hs => by have h1 := (Finset.mem_filter.mp hx).2; have h0 := (card_outIdx_eq_zero_iff O x).mpr hs; omega,
      Finset.mem_univ x⟩
  have htel := halved_parity_telescoping O v0 m
  have hhit_bud := hitProb_global_budget O v0 hk (t := 2 * m) (by omega)
  have hjump_nn_all : ∀ x ∈ Finset.univ.erase (globalSink O),
      0 ≤ ∑ w : Cube n, transAbsPow O (2 * m) x w *
        (phiParity O (parity x) w - phiParity O (parity x) x) := by
    intro x _
    rw [t_step_abs_expand O (phiParity O (parity x)) (2 * m) x]
    apply Finset.sum_nonneg; intro r _
    apply Finset.sum_nonneg; intro y _
    exact mul_nonneg (transPow_nonneg O r x y) (phiParity_step_nonneg O (parity x) y)
  have htel_G :
      ∑ x ∈ G, visitProb O v0 x *
        (∑ w : Cube n, transAbsPow O (2 * m) x w *
          (phiParity O (parity x) w - phiParity O (parity x) x)) ≤
      (m : ℝ) * ((2 ^ n : ℝ) - 1) :=
    (Finset.sum_le_sum_of_subset_of_nonneg hG_sub
      (fun x hx _ => mul_nonneg (visitProb_nonneg O v0 x) (hjump_nn_all x hx))).trans htel
  have hG_le :
      ∑ x ∈ G, visitProb O v0 x ≤
      lam * ((2 * m - 1 : ℕ) : ℝ) * (1 + ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) +
      nu * (m : ℝ) * ((2 ^ n : ℝ) - 1) := by
    calc ∑ x ∈ G, visitProb O v0 x
        = ∑ x ∈ G, visitProb O v0 x * 1 := by simp
      _ ≤ ∑ x ∈ G, visitProb O v0 x *
            (lam * hitProb O k (2 * m) x +
              nu * (∑ w : Cube n, transAbsPow O (2 * m) x w *
                (phiParity O (parity x) w - phiParity O (parity x) x))) :=
          Finset.sum_le_sum (fun x hx => mul_le_mul_of_nonneg_left (hpt_G x hx) (visitProb_nonneg O v0 x))
      _ = lam * (∑ x ∈ G, visitProb O v0 x * hitProb O k (2 * m) x) +
          nu * (∑ x ∈ G, visitProb O v0 x *
            (∑ w : Cube n, transAbsPow O (2 * m) x w *
              (phiParity O (parity x) w - phiParity O (parity x) x))) := by
          rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
          apply Finset.sum_congr rfl; intro x _; ring
      _ ≤ _ := by
          nlinarith [mul_le_mul_of_nonneg_left hhit_bud (le_of_lt hlam_pos),
                     mul_le_mul_of_nonneg_left htel_G (le_of_lt hnu_pos)]
  have hG_eq : ∑ x ∈ G, visitProb O v0 x = ∑ d ∈ Finset.Icc k n, layerSum O v0 d := by
    have hmaps : ∀ x ∈ G, (outIdx O x).card ∈ Finset.Icc k n := by
      intro x hx; rw [Finset.mem_Icc]
      exact ⟨(Finset.mem_filter.mp hx).2, (Finset.card_le_univ _).trans_eq (Finset.card_fin n)⟩
    rw [← Finset.sum_fiberwise_of_maps_to hmaps]
    apply Finset.sum_congr rfl; intro d hd
    have hdk := (Finset.mem_Icc.mp hd).1
    unfold layerSum
    apply Finset.sum_congr _ (fun _ _ => rfl)
    ext x; simp only [G, Finset.mem_filter, Finset.mem_univ, true_and]
    exact ⟨fun h => h.2, fun h => ⟨by omega, h⟩⟩
  have hE_split :
      expSteps O v0 = (∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) + ∑ x ∈ G, visitProb O v0 x := by
    rw [← sum_layerSum_eq_expSteps O v0, hG_eq]
    by_cases hkn : k ≤ n + 1
    · have hpart : Finset.Icc 1 n = Finset.Ico 1 k ∪ Finset.Icc k n := by
        ext d; simp only [Finset.mem_Icc, Finset.mem_union, Finset.mem_Ico]; omega
      have hdisj : Disjoint (Finset.Ico 1 k) (Finset.Icc k n) := by
        rw [Finset.disjoint_left]; intro d h1 h2
        rw [Finset.mem_Ico] at h1; rw [Finset.mem_Icc] at h2; omega
      rw [hpart, Finset.sum_union hdisj]
    · have hG0 : Finset.Icc k n = ∅ := Finset.Icc_eq_empty (by omega)
      have hsub : Finset.Icc 1 n ⊆ Finset.Ico 1 k := by
        intro d hd; rw [Finset.mem_Icc] at hd; rw [Finset.mem_Ico]; omega
      rw [hG0, Finset.sum_empty, add_zero]
      apply Finset.sum_subset hsub
      intro d hd hd_not
      unfold layerSum; apply Finset.sum_eq_zero; intro x hx; exfalso
      have hdeg := (Finset.mem_filter.mp hx).2
      have hle : (outIdx O x).card ≤ n := (Finset.card_le_univ _).trans_eq (Finset.card_fin n)
      have hd1 : 1 ≤ d := (Finset.mem_Ico.mp hd).1
      exact hd_not (Finset.mem_Icc.mpr ⟨hd1, by omega⟩)
  have hB_le : 1 + ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d ≤
      ∑ d ∈ Finset.range k, (n.choose d : ℝ) := by
    have hrange : Finset.range k = insert 0 (Finset.Ico 1 k) := by
      ext d; simp only [Finset.mem_range, Finset.mem_insert, Finset.mem_Ico]; omega
    rw [hrange, Finset.sum_insert (by simp), Nat.choose_zero_right, Nat.cast_one]
    apply add_le_add le_rfl
    exact Finset.sum_le_sum (fun d _ => layerSum_le_choose O v0 d)
  have hterm1 :
      (∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) +
        lam * ((2 * m - 1 : ℕ) : ℝ) * (1 + ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) ≤
      (1 + 2 * ((2 * m - 1 : ℕ) : ℝ) / A) * (∑ d ∈ Finset.range k, (n.choose d : ℝ)) := by
    have h1 : (∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) +
        lam * ((2 * m - 1 : ℕ) : ℝ) * (1 + ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) ≤
        (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) * (1 + ∑ d ∈ Finset.Ico 1 k, layerSum O v0 d) := by
      linarith
    have hlam_eq : 1 + lam * ((2 * m - 1 : ℕ) : ℝ) = 1 + 2 * ((2 * m - 1 : ℕ) : ℝ) / A := by
      dsimp only [lam]; ring
    rw [hlam_eq] at h1
    exact h1.trans (mul_le_mul_of_nonneg_left hB_le (by positivity))
  have hterm2 :
      nu * (m : ℝ) * ((2 ^ n : ℝ) - 1) ≤
      (((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) / (A ^ 2 * (k : ℝ) ^ (2 * m))) * (2 : ℝ) ^ n := by
    have heq : nu * (m : ℝ) = (((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) /
        (A ^ 2 * (k : ℝ) ^ (2 * m))) := by
      dsimp only [nu, δ]; push_cast; ring
    rw [heq]
    have hcoeff : 0 ≤ (((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) /
        (A ^ 2 * (k : ℝ) ^ (2 * m))) := by positivity
    nlinarith
  linarith

/-! ## Section 6A: Uniform Elementary Analytic Tail Bound (Regime 6: `n ≥ 450`) -/

private lemma one_sub_ge_exp_quad {u : ℝ} (hu0 : 0 ≤ u) (hu1 : u ≤ 1 / 2) :
    Real.exp (-u - u ^ 2) ≤ 1 - u := by
  set y : ℝ := u + u ^ 2
  have hy0 : 0 ≤ y := by dsimp only [y]; positivity
  have hsum := Real.sum_le_exp_of_nonneg hy0 3
  have hsum' : 1 + y + y ^ 2 / 2 ≤ Real.exp y := by
    simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial, Nat.cast_one,
      pow_zero, pow_one, div_one, zero_add] at hsum
    linarith
  have hpoly : 1 ≤ (1 - u) * (1 + y + y ^ 2 / 2) := by
    have hdiff : (1 - u) * (1 + y + y ^ 2 / 2) - 1 = (u ^ 2 / 2) * (1 - u - u ^ 2 - u ^ 3) := by
      dsimp only [y]; ring
    have hu2 : u ^ 2 ≤ 1 / 4 := by nlinarith
    have hu3 : u ^ 3 ≤ 1 / 8 := by nlinarith
    have hfac : 0 ≤ 1 - u - u ^ 2 - u ^ 3 := by linarith
    have hnn : 0 ≤ (u ^ 2 / 2) * (1 - u - u ^ 2 - u ^ 3) := mul_nonneg (by positivity) hfac
    linarith
  have hmul : 1 ≤ (1 - u) * Real.exp y :=
    hpoly.trans (mul_le_mul_of_nonneg_left hsum' (by linarith))
  have hexp_pos : 0 < Real.exp (-y) := Real.exp_pos (-y)
  have h1 := mul_le_mul_of_nonneg_left hmul (le_of_lt hexp_pos)
  have hinv : Real.exp (-y) * ((1 - u) * Real.exp y) = 1 - u := by
    calc Real.exp (-y) * ((1 - u) * Real.exp y)
        = (1 - u) * (Real.exp (-y) * Real.exp y) := by ring
      _ = (1 - u) * Real.exp (-y + y) := by rw [← Real.exp_add]
      _ = 1 - u := by simp
  have hneg : -y = -u - u ^ 2 := by dsimp only [y]; ring
  rw [hinv, mul_one, hneg] at h1
  exact h1

private lemma exp_le_inv_one_sub_pow {y : ℝ} {M : ℕ} (hM : 1 ≤ M) (_hy0 : 0 ≤ y)
    (hyM : y < (M : ℝ)) :
    Real.exp y ≤ (1 / (1 - y / (M : ℝ))) ^ M := by
  have hM_pos : (0 : ℝ) < (M : ℝ) := Nat.cast_pos.mpr (by omega)
  have hsub_pos : 0 < 1 - y / (M : ℝ) := by
    have : y / (M : ℝ) < 1 := (div_lt_one hM_pos).mpr hyM
    linarith
  have h1 : 1 - y / (M : ℝ) ≤ Real.exp (-(y / (M : ℝ))) := by
    have := Real.add_one_le_exp (-(y / (M : ℝ)))
    linarith
  have h2 : Real.exp (y / (M : ℝ)) ≤ 1 / (1 - y / (M : ℝ)) := by
    rw [one_div, ← inv_inv (Real.exp (y / (M : ℝ))), ← Real.exp_neg]
    exact inv_anti₀ hsub_pos h1
  have hpow := pow_le_pow_left₀ (le_of_lt (Real.exp_pos _)) h2 M
  rw [← Real.exp_nat_mul] at hpow
  have hmy : (M : ℝ) * (y / (M : ℝ)) = y := by
    have hM_ne : (M : ℝ) ≠ 0 := ne_of_gt hM_pos
    field_simp
  rwa [hmy] at hpow

private lemma factorial_le_exp_mul :
    ∀ t : ℕ, 1 ≤ t → (t.factorial : ℝ) ≤ Real.exp 1 * (t : ℝ) * ((t : ℝ) / Real.exp 1) ^ t
  | 0, ht => by omega
  | 1, _ => by
      simp only [Nat.factorial_one, Nat.cast_one, mul_one, pow_one]
      rw [mul_one_div_cancel (ne_of_gt (Real.exp_pos 1))]
  | r + 2, _ => by
      have ih := factorial_le_exp_mul (r + 1) (by omega)
      set k : ℕ := r + 1
      have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
      have hk1_pos : (0 : ℝ) < (k : ℝ) + 1 := by linarith
      have he_pos : (0 : ℝ) < Real.exp 1 := Real.exp_pos 1
      have hratio : ((k : ℝ) / ((k : ℝ) + 1)) ^ (k + 1) ≤ Real.exp (-1) := by
        have h1 : (k : ℝ) / ((k : ℝ) + 1) ≤ Real.exp (-1 / ((k : ℝ) + 1)) := by
          have heq : (k : ℝ) / ((k : ℝ) + 1) = (-1 / ((k : ℝ) + 1)) + 1 := by
            have hne : (k : ℝ) + 1 ≠ 0 := ne_of_gt hk1_pos
            field_simp; ring
          rw [heq]
          exact Real.add_one_le_exp _
        have hpow := pow_le_pow_left₀ (by positivity) h1 (k + 1)
        rw [← Real.exp_nat_mul] at hpow
        have hmul : ((k + 1 : ℕ) : ℝ) * (-1 / ((k : ℝ) + 1)) = -1 := by
          push_cast
          have hne : (k : ℝ) + 1 ≠ 0 := ne_of_gt hk1_pos
          field_simp
        rwa [hmul] at hpow
      have he_ratio : Real.exp 1 * ((k : ℝ) / ((k : ℝ) + 1)) ^ (k + 1) ≤ 1 := by
        calc Real.exp 1 * ((k : ℝ) / ((k : ℝ) + 1)) ^ (k + 1)
            ≤ Real.exp 1 * Real.exp (-1) := mul_le_mul_of_nonneg_left hratio (le_of_lt he_pos)
          _ = 1 := by rw [← Real.exp_add]; simp
      have hfac_eq : ((k + 1).factorial : ℝ) = ((k : ℝ) + 1) * (k.factorial : ℝ) := by
        rw [Nat.factorial_succ]; push_cast; ring
      have halg : ((k : ℝ) + 1) * (Real.exp 1 * (k : ℝ) * ((k : ℝ) / Real.exp 1) ^ k) =
          Real.exp 1 * ((k : ℝ) + 1) * (((k : ℝ) + 1) / Real.exp 1) ^ (k + 1) *
            (Real.exp 1 * ((k : ℝ) / ((k : ℝ) + 1)) ^ (k + 1)) := by
        have hne1 : (k : ℝ) + 1 ≠ 0 := ne_of_gt hk1_pos
        have hnee : Real.exp 1 ≠ 0 := ne_of_gt he_pos
        rw [div_pow, div_pow, div_pow, pow_succ ((k : ℝ) + 1) k, pow_succ (Real.exp 1) k, pow_succ (k : ℝ) k]
        field_simp
      change ((k + 1).factorial : ℝ) ≤
        Real.exp 1 * ((k + 1 : ℕ) : ℝ) * (((k + 1 : ℕ) : ℝ) / Real.exp 1) ^ (k + 1)
      push_cast
      rw [hfac_eq]
      calc ((k : ℝ) + 1) * (k.factorial : ℝ)
          ≤ ((k : ℝ) + 1) * (Real.exp 1 * (k : ℝ) * ((k : ℝ) / Real.exp 1) ^ k) :=
            mul_le_mul_of_nonneg_left ih (le_of_lt hk1_pos)
        _ = Real.exp 1 * ((k : ℝ) + 1) * (((k : ℝ) + 1) / Real.exp 1) ^ (k + 1) *
              (Real.exp 1 * ((k : ℝ) / ((k : ℝ) + 1)) ^ (k + 1)) := halg
        _ ≤ Real.exp 1 * ((k : ℝ) + 1) * (((k : ℝ) + 1) / Real.exp 1) ^ (k + 1) * 1 :=
            mul_le_mul_of_nonneg_left he_ratio (by positivity)
        _ = Real.exp 1 * ((k : ℝ) + 1) * (((k : ℝ) + 1) / Real.exp 1) ^ (k + 1) := mul_one _

private lemma sum_choose_chernoff (n k : ℕ) {x : ℝ} (hx0 : 0 < x) (hx1 : x ≤ 1) :
    ∑ d ∈ Finset.range k, (n.choose d : ℝ) ≤ (1 / x) ^ k * (1 + x) ^ n := by
  have hx_ne : x ≠ 0 := ne_of_gt hx0
  have h1 : ∀ d ∈ Finset.range k, (n.choose d : ℝ) ≤ (1 / x) ^ k * ((n.choose d : ℝ) * x ^ d) := by
    intro d hd
    have hdk : d ≤ k := le_of_lt (Finset.mem_range.mp hd)
    have hpow : x ^ k ≤ x ^ d := pow_le_pow_of_le_one (le_of_lt hx0) hx1 hdk
    have hmul : 1 ≤ (1 / x) ^ k * x ^ d := by
      calc (1 : ℝ) = (1 / x) ^ k * x ^ k := by rw [one_div_pow, one_div_mul_cancel (pow_ne_zero k hx_ne)]
        _ ≤ (1 / x) ^ k * x ^ d := mul_le_mul_of_nonneg_left hpow (by positivity)
    have hcn : (0 : ℝ) ≤ (n.choose d : ℝ) := Nat.cast_nonneg _
    nlinarith
  have h2 : ∑ d ∈ Finset.range k, (n.choose d : ℝ) * x ^ d ≤
      ∑ d ∈ Finset.range (n + 1), (n.choose d : ℝ) * x ^ d := by
    by_cases hkn : k ≤ n + 1
    · exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono hkn) (fun _ _ _ => by positivity)
    · have hle : n + 1 ≤ k := by omega
      apply le_of_eq
      symm
      apply Finset.sum_subset (Finset.range_mono hle)
      intro d _ hnot
      have hgt : n < d := by simp only [Finset.mem_range] at hnot; omega
      rw [Nat.choose_eq_zero_of_lt hgt]; simp
  have hbinom : ∑ d ∈ Finset.range (n + 1), (n.choose d : ℝ) * x ^ d = (1 + x) ^ n := by
    rw [add_comm (1 : ℝ) x, add_pow]
    apply Finset.sum_congr rfl; intro d _; simp [mul_comm]
  calc ∑ d ∈ Finset.range k, (n.choose d : ℝ)
      ≤ ∑ d ∈ Finset.range k, (1 / x) ^ k * ((n.choose d : ℝ) * x ^ d) := Finset.sum_le_sum h1
    _ = (1 / x) ^ k * ∑ d ∈ Finset.range k, (n.choose d : ℝ) * x ^ d := (Finset.mul_sum _ _ _).symm
    _ ≤ (1 / x) ^ k * ∑ d ∈ Finset.range (n + 1), (n.choose d : ℝ) * x ^ d :=
        mul_le_mul_of_nonneg_left h2 (by positivity)
    _ = (1 / x) ^ k * (1 + x) ^ n := by rw [hbinom]

private lemma sum_range_id_le (L : ℕ) :
    ∑ j ∈ Finset.range L, (j : ℝ) ≤ (L : ℝ) ^ 2 / 2 := by
  induction L with
  | zero => simp
  | succ L ih =>
    rw [Finset.sum_range_succ]
    push_cast
    linarith

private lemma sum_range_sq_le (L : ℕ) :
    ∑ j ∈ Finset.range L, ((j : ℝ) ^ 2) ≤ (L : ℝ) ^ 3 / 3 := by
  induction L with
  | zero => simp
  | succ L ih =>
    rw [Finset.sum_range_succ]
    push_cast
    have hL : (0 : ℝ) ≤ (L : ℝ) := Nat.cast_nonneg L
    nlinarith

private lemma survA_lower_third {m : ℕ} (hm : 1 ≤ m) :
    Real.exp (-((11 : ℝ) / 27 * (m : ℝ))) ≤ survA (6 * m) (2 * m) := by
  unfold survA
  have hm_pos : (0 : ℝ) < (m : ℝ) := Nat.cast_pos.mpr (by omega)
  have hprod :
      ∏ j ∈ Finset.range (2 * m - 1),
        Real.exp (-((j : ℝ) / ((6 * m : ℕ) : ℝ)) - ((j : ℝ) / ((6 * m : ℕ) : ℝ)) ^ 2) ≤
      ∏ j ∈ Finset.range (2 * m - 1), (1 - (j : ℝ) / ((6 * m : ℕ) : ℝ)) := by
    apply Finset.prod_le_prod
    · intro _ _; exact le_of_lt (Real.exp_pos _)
    · intro j hj
      have hlt : j < 2 * m - 1 := Finset.mem_range.mp hj
      have hu0 : 0 ≤ (j : ℝ) / ((6 * m : ℕ) : ℝ) := by positivity
      have hu1 : (j : ℝ) / ((6 * m : ℕ) : ℝ) ≤ 1 / 2 := by
        rw [div_le_div_iff₀ (Nat.cast_pos.mpr (by omega)) (by norm_num)]
        exact_mod_cast (by omega : j * 2 ≤ 1 * (6 * m))
      exact one_sub_ge_exp_quad hu0 hu1
  rw [← Real.exp_sum] at hprod
  refine (Real.exp_le_exp.mpr ?_).trans hprod
  have h1 : ∑ j ∈ Finset.range (2 * m - 1), (j : ℝ) ≤ ((2 * m : ℕ) : ℝ) ^ 2 / 2 := by
    calc ∑ j ∈ Finset.range (2 * m - 1), (j : ℝ)
        ≤ ((2 * m - 1 : ℕ) : ℝ) ^ 2 / 2 := sum_range_id_le (2 * m - 1)
      _ ≤ ((2 * m : ℕ) : ℝ) ^ 2 / 2 := by
          have hle : ((2 * m - 1 : ℕ) : ℝ) ≤ ((2 * m : ℕ) : ℝ) := by exact_mod_cast (by omega : 2 * m - 1 ≤ 2 * m)
          nlinarith
  have h2 : ∑ j ∈ Finset.range (2 * m - 1), ((j : ℝ) ^ 2) ≤ ((2 * m : ℕ) : ℝ) ^ 3 / 3 := by
    calc ∑ j ∈ Finset.range (2 * m - 1), ((j : ℝ) ^ 2)
        ≤ ((2 * m - 1 : ℕ) : ℝ) ^ 3 / 3 := sum_range_sq_le (2 * m - 1)
      _ ≤ ((2 * m : ℕ) : ℝ) ^ 3 / 3 := by
          have hle : ((2 * m - 1 : ℕ) : ℝ) ≤ ((2 * m : ℕ) : ℝ) := by exact_mod_cast (by omega : 2 * m - 1 ≤ 2 * m)
          have hnn : 0 ≤ ((2 * m - 1 : ℕ) : ℝ) := Nat.cast_nonneg _
          nlinarith [pow_le_pow_left₀ hnn hle 3]
  have hsum_eq :
      ∑ j ∈ Finset.range (2 * m - 1),
        (-((j : ℝ) / ((6 * m : ℕ) : ℝ)) - ((j : ℝ) / ((6 * m : ℕ) : ℝ)) ^ 2) =
      -((∑ j ∈ Finset.range (2 * m - 1), (j : ℝ)) / ((6 * m : ℕ) : ℝ) +
        (∑ j ∈ Finset.range (2 * m - 1), (j : ℝ) ^ 2) / ((6 * m : ℕ) : ℝ) ^ 2) := by
    rw [Finset.sum_div, Finset.sum_div, ← Finset.sum_add_distrib, ← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl; intro j _; ring
  rw [hsum_eq]
  have h6m_pos : (0 : ℝ) < ((6 * m : ℕ) : ℝ) := Nat.cast_pos.mpr (by omega)
  have hb1 : (∑ j ∈ Finset.range (2 * m - 1), (j : ℝ)) / ((6 * m : ℕ) : ℝ) ≤ (m : ℝ) / 3 := by
    calc (∑ j ∈ Finset.range (2 * m - 1), (j : ℝ)) / ((6 * m : ℕ) : ℝ)
        ≤ (((2 * m : ℕ) : ℝ) ^ 2 / 2) / ((6 * m : ℕ) : ℝ) :=
          div_le_div_of_nonneg_right h1 (le_of_lt h6m_pos)
      _ = (m : ℝ) / 3 := by push_cast; field_simp; ring
  have hb2 : (∑ j ∈ Finset.range (2 * m - 1), (j : ℝ) ^ 2) / ((6 * m : ℕ) : ℝ) ^ 2 ≤
      2 * (m : ℝ) / 27 := by
    calc (∑ j ∈ Finset.range (2 * m - 1), (j : ℝ) ^ 2) / ((6 * m : ℕ) : ℝ) ^ 2
        ≤ (((2 * m : ℕ) : ℝ) ^ 3 / 3) / ((6 * m : ℕ) : ℝ) ^ 2 :=
          div_le_div_of_nonneg_right h2 (by positivity)
      _ = 2 * (m : ℝ) / 27 := by push_cast; field_simp; ring
  linarith

private def fastPowAux (a : ℕ) : ℕ → ℕ → ℕ
  | 0, _ => 1
  | fuel + 1, n =>
      if n = 0 then 1
      else
        let h := fastPowAux a fuel (n / 2)
        if n % 2 = 0 then h * h else a * (h * h)

private lemma fastPowAux_eq (a : ℕ) :
    ∀ fuel n, n < 2 ^ fuel → fastPowAux a fuel n = a ^ n
  | 0, n, hn => by
      have hn0 : n = 0 := by simp at hn; omega
      subst hn0; simp [fastPowAux]
  | fuel + 1, n, hn => by
      dsimp only [fastPowAux]
      by_cases h0 : n = 0
      · subst h0; simp
      · rw [if_neg h0]
        have hlt : n / 2 < 2 ^ fuel := by
          rw [pow_succ'] at hn; omega
        rw [fastPowAux_eq a fuel (n / 2) hlt]
        by_cases hev : n % 2 = 0
        · rw [if_pos hev, ← pow_add, show n / 2 + n / 2 = n by omega]
        · rw [if_neg hev, ← pow_add, ← pow_succ', show n / 2 + n / 2 + 1 = n by omega]

private lemma tail_poly1_le :
    ∀ n : ℕ, 450 ≤ n → (4 / 25 : ℝ) * (n : ℝ) * ((1765 : ℝ) / 1799) ^ n ≤ 1 / 10 := by
  intro n hn
  induction n, hn using Nat.le_induction with
  | base =>
    have hnat_fast : 720 * fastPowAux 1765 10 450 ≤ fastPowAux 1799 10 450 := by decide
    have hnat : 720 * 1765 ^ 450 ≤ 1799 ^ 450 := by
      rwa [fastPowAux_eq 1765 10 450 (by norm_num), fastPowAux_eq 1799 10 450 (by norm_num)] at hnat_fast
    have hreal : (720 : ℝ) * ((1765 ^ 450 : ℕ) : ℝ) ≤ ((1799 ^ 450 : ℕ) : ℝ) := by exact_mod_cast hnat
    have h1 : ((1765 : ℝ) / 1799) ^ 450 = ((1765 ^ 450 : ℕ) : ℝ) / ((1799 ^ 450 : ℕ) : ℝ) := by
      rw [div_pow, Nat.cast_pow, Nat.cast_pow]; norm_num
    rw [h1]
    set P1 : ℝ := ((1765 ^ 450 : ℕ) : ℝ)
    set P2 : ℝ := ((1799 ^ 450 : ℕ) : ℝ)
    have hden : 0 < P2 := by dsimp only [P2]; exact Nat.cast_pos.mpr (pow_pos (by omega) _)
    rw [mul_div_assoc', div_le_iff₀ hden]
    have h450 : (4 / 25 : ℝ) * ((450 : ℕ) : ℝ) = 72 := by norm_num
    rw [h450]; linarith
  | succ k hk ih =>
    have hstep : (((k + 1 : ℕ) : ℝ) / (k : ℝ)) * ((1765 : ℝ) / 1799) ≤ 1 := by
      have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
      have hk450 : (450 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
      rw [div_mul_eq_mul_div, div_le_one (by positivity)]
      push_cast; linarith
    have hk_ne : (k : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have heq : (4 / 25 : ℝ) * ((k + 1 : ℕ) : ℝ) * ((1765 : ℝ) / 1799) ^ (k + 1) =
        ((4 / 25 : ℝ) * (k : ℝ) * ((1765 : ℝ) / 1799) ^ k) *
          ((((k + 1 : ℕ) : ℝ) / (k : ℝ)) * ((1765 : ℝ) / 1799)) := by
      rw [pow_succ]; field_simp
    rw [heq]
    calc ((4 / 25 : ℝ) * (k : ℝ) * ((1765 : ℝ) / 1799) ^ k) *
          ((((k + 1 : ℕ) : ℝ) / (k : ℝ)) * ((1765 : ℝ) / 1799))
        ≤ ((4 / 25 : ℝ) * (k : ℝ) * ((1765 : ℝ) / 1799) ^ k) * 1 :=
          mul_le_mul_of_nonneg_left hstep (by positivity)
      _ ≤ 1 / 10 := by linarith

private lemma tail_poly2_le :
    ∀ n : ℕ, 450 ≤ n → (720 / 625 : ℝ) * (n : ℝ) ^ 2 * ((1749 : ℝ) / 1799) ^ n ≤ 9 / 10 := by
  intro n hn
  induction n, hn using Nat.le_induction with
  | base =>
    have hnat_fast : 2332800 * fastPowAux 1749 10 450 ≤ 9 * fastPowAux 1799 10 450 := by decide
    have hnat : 2332800 * 1749 ^ 450 ≤ 9 * 1799 ^ 450 := by
      rwa [fastPowAux_eq 1749 10 450 (by norm_num), fastPowAux_eq 1799 10 450 (by norm_num)] at hnat_fast
    have hreal : (2332800 : ℝ) * ((1749 ^ 450 : ℕ) : ℝ) ≤ 9 * ((1799 ^ 450 : ℕ) : ℝ) := by
      exact_mod_cast hnat
    have h1 : ((1749 : ℝ) / 1799) ^ 450 = ((1749 ^ 450 : ℕ) : ℝ) / ((1799 ^ 450 : ℕ) : ℝ) := by
      rw [div_pow, Nat.cast_pow, Nat.cast_pow]; norm_num
    rw [h1]
    set P1 : ℝ := ((1749 ^ 450 : ℕ) : ℝ)
    set P2 : ℝ := ((1799 ^ 450 : ℕ) : ℝ)
    have hden : 0 < P2 := by dsimp only [P2]; exact Nat.cast_pos.mpr (pow_pos (by omega) _)
    rw [mul_div_assoc', div_le_iff₀ hden]
    have h450 : (720 / 625 : ℝ) * ((450 : ℕ) : ℝ) ^ 2 = 233280 := by norm_num
    rw [h450]; linarith
  | succ k hk ih =>
    have hstep : ((((k + 1 : ℕ) : ℝ) / (k : ℝ)) ^ 2) * ((1749 : ℝ) / 1799) ≤ 1 := by
      have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
      have hk450 : (450 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
      rw [div_pow, div_mul_eq_mul_div, div_le_one (by positivity)]
      push_cast; nlinarith
    have hk_ne : (k : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have heq : (720 / 625 : ℝ) * ((k + 1 : ℕ) : ℝ) ^ 2 * ((1749 : ℝ) / 1799) ^ (k + 1) =
        ((720 / 625 : ℝ) * (k : ℝ) ^ 2 * ((1749 : ℝ) / 1799) ^ k) *
          (((((k + 1 : ℕ) : ℝ) / (k : ℝ)) ^ 2) * ((1749 : ℝ) / 1799)) := by
      rw [pow_succ]; field_simp; ring
    rw [heq]
    calc ((720 / 625 : ℝ) * (k : ℝ) ^ 2 * ((1749 : ℝ) / 1799) ^ k) *
          (((((k + 1 : ℕ) : ℝ) / (k : ℝ)) ^ 2) * ((1749 : ℝ) / 1799))
        ≤ ((720 / 625 : ℝ) * (k : ℝ) ^ 2 * ((1749 : ℝ) / 1799) ^ k) * 1 :=
          mul_le_mul_of_nonneg_left hstep (by positivity)
      _ ≤ 9 / 10 := by linarith

private lemma bound_regime6 {n : ℕ} (hn : 450 ≤ n) (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  let m : ℕ := n / 25
  let k : ℕ := 6 * m
  have hm_ge : 18 ≤ m := by omega
  have h25m_le : 25 * m ≤ n := by omega
  have hn_le : n ≤ 25 * m + 24 := by omega
  have hmain := closed_linf_bound O v0 (k := k) (m := m) (by omega) (by omega) (by omega)
  set A : ℝ := survA k (2 * m)
  have hA_pos : 0 < A := survA_pos (by omega) (by omega)
  have hA_le1 : A ≤ 1 := by
    dsimp only [A]; rw [survA_eq_tailProd]; exact tailProd_le_one (by omega)
  have hA_inv : A⁻¹ ≤ Real.exp ((11 : ℝ) / 675 * (n : ℝ)) := by
    have hlow := survA_lower_third (m := m) (by omega)
    have hexp_le : Real.exp (-((11 : ℝ) / 675 * (n : ℝ))) ≤ A := by
      refine (Real.exp_le_exp.mpr ?_).trans hlow
      have hm_r : 25 * (m : ℝ) ≤ (n : ℝ) := by exact_mod_cast h25m_le
      linarith
    rw [← inv_inv (Real.exp ((11 : ℝ) / 675 * (n : ℝ))), ← Real.exp_neg]
    exact inv_anti₀ (Real.exp_pos _) hexp_le
  -- Bound Term 1 ≤ (4/25) * n * (1765/1000)^n
  have hT1 :
      (1 + 2 * ((2 * m - 1 : ℕ) : ℝ) / A) * (∑ d ∈ Finset.range k, (n.choose d : ℝ)) ≤
      (4 / 25 : ℝ) * (n : ℝ) * ((1765 : ℝ) / 1000) ^ n := by
    have hfac1 : 1 + 2 * ((2 * m - 1 : ℕ) : ℝ) / A ≤ (4 / 25 : ℝ) * (n : ℝ) * A⁻¹ := by
      have h1le : 1 ≤ A⁻¹ := (one_le_inv₀ hA_pos).mpr hA_le1
      have h2m : ((2 * m - 1 : ℕ) : ℝ) = 2 * (m : ℝ) - 1 := by
        have h1 : 1 ≤ 2 * m := by omega
        rw [Nat.cast_sub h1]; push_cast; ring
      have hm_r : 25 * (m : ℝ) ≤ (n : ℝ) := by exact_mod_cast h25m_le
      rw [h2m, div_eq_mul_inv]
      nlinarith
    have hch := sum_choose_chernoff n k (x := 6 / 19) (by norm_num) (by norm_num)
    have hinv_S : A⁻¹ * (∑ d ∈ Finset.range k, (n.choose d : ℝ)) ≤ ((1765 : ℝ) / 1000) ^ n := by
      apply le_of_pow_le_pow_left₀ (by norm_num : 25 ≠ 0) (by positivity)
      have h1 : (A⁻¹ * ∑ d ∈ Finset.range k, (n.choose d : ℝ)) ^ 25 ≤
          (Real.exp ((11 : ℝ) / 675 * (n : ℝ)) * (((19 : ℝ) / 6) ^ k * ((25 : ℝ) / 19) ^ n)) ^ 25 := by
        apply pow_le_pow_left₀ (mul_nonneg (inv_nonneg.mpr (le_of_lt hA_pos))
          (Finset.sum_nonneg (fun _ _ => Nat.cast_nonneg _)))
        have hch' : ∑ d ∈ Finset.range k, (n.choose d : ℝ) ≤ ((19 : ℝ) / 6) ^ k * ((25 : ℝ) / 19) ^ n := by
          convert hch using 2 <;> norm_num
        exact mul_le_mul hA_inv hch' (Finset.sum_nonneg (fun _ _ => Nat.cast_nonneg _))
          (le_of_lt (Real.exp_pos _))
      refine h1.trans ?_
      have hexp25 : (Real.exp ((11 : ℝ) / 675 * (n : ℝ))) ^ 25 = (Real.exp ((11 : ℝ) / 27)) ^ n := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]; congr 1; ring
      have hpow_k : (((19 : ℝ) / 6) ^ k) ^ 25 ≤ (((19 : ℝ) / 6) ^ 6) ^ n := by
        rw [← pow_mul, ← pow_mul]
        exact pow_le_pow_right₀ (by norm_num) (by omega : k * 25 ≤ 6 * n)
      have hexp_bd : Real.exp ((11 : ℝ) / 27) ≤ ((432 : ℝ) / 421) ^ 16 := by
        have := exp_le_inv_one_sub_pow (y := 11 / 27) (M := 16) (by omega) (by norm_num) (by norm_num)
        convert this using 2; norm_num
      have hbase : Real.exp ((11 : ℝ) / 27) * ((19 : ℝ) / 6) ^ 6 * ((25 : ℝ) / 19) ^ 25 ≤
          ((1765 : ℝ) / 1000) ^ 25 := by
        calc Real.exp ((11 : ℝ) / 27) * ((19 : ℝ) / 6) ^ 6 * ((25 : ℝ) / 19) ^ 25
            ≤ ((432 : ℝ) / 421) ^ 16 * ((19 : ℝ) / 6) ^ 6 * ((25 : ℝ) / 19) ^ 25 := by
              gcongr
          _ ≤ ((1765 : ℝ) / 1000) ^ 25 := by norm_num
      calc (Real.exp ((11 : ℝ) / 675 * (n : ℝ)) * (((19 : ℝ) / 6) ^ k * ((25 : ℝ) / 19) ^ n)) ^ 25
          = (Real.exp ((11 : ℝ) / 675 * (n : ℝ))) ^ 25 * ((((19 : ℝ) / 6) ^ k) ^ 25 * (((25 : ℝ) / 19) ^ n) ^ 25) := by
            rw [mul_pow, mul_pow]
        _ ≤ (Real.exp ((11 : ℝ) / 27)) ^ n * ((((19 : ℝ) / 6) ^ 6) ^ n * (((25 : ℝ) / 19) ^ 25) ^ n) := by
            rw [hexp25, ← pow_mul ((25 : ℝ) / 19), mul_comm n 25, pow_mul ((25 : ℝ) / 19)]
            exact mul_le_mul_of_nonneg_left
              (mul_le_mul_of_nonneg_right hpow_k (by positivity))
              (pow_nonneg (le_of_lt (Real.exp_pos _)) _)
        _ = (Real.exp ((11 : ℝ) / 27) * ((19 : ℝ) / 6) ^ 6 * ((25 : ℝ) / 19) ^ 25) ^ n := by
            rw [mul_pow, mul_pow]; ring
        _ ≤ (((1765 : ℝ) / 1000) ^ 25) ^ n :=
            pow_le_pow_left₀ (mul_nonneg (mul_nonneg (le_of_lt (Real.exp_pos _)) (by positivity))
              (by positivity)) hbase n
        _ = (((1765 : ℝ) / 1000) ^ n) ^ 25 := by rw [← pow_mul, mul_comm 25 n, pow_mul]
    calc (1 + 2 * ((2 * m - 1 : ℕ) : ℝ) / A) * ∑ d ∈ Finset.range k, (n.choose d : ℝ)
        ≤ ((4 / 25 : ℝ) * (n : ℝ) * A⁻¹) * ∑ d ∈ Finset.range k, (n.choose d : ℝ) :=
          mul_le_mul_of_nonneg_right hfac1 (Finset.sum_nonneg (fun _ _ => Nat.cast_nonneg _))
      _ = (4 / 25 : ℝ) * (n : ℝ) * (A⁻¹ * ∑ d ∈ Finset.range k, (n.choose d : ℝ)) := by ring
      _ ≤ (4 / 25 : ℝ) * (n : ℝ) * ((1765 : ℝ) / 1000) ^ n :=
          mul_le_mul_of_nonneg_left hinv_S (by positivity)
  -- Bound Term 2 ≤ (720/625) * n^2 * (1749/1000)^n
  have hT2 :
      (((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) / (A ^ 2 * (k : ℝ) ^ (2 * m))) * (2 : ℝ) ^ n ≤
      (720 / 625 : ℝ) * (n : ℝ) ^ 2 * ((1749 : ℝ) / 1000) ^ n := by
    have he_lo : (271 : ℝ) / 100 ≤ Real.exp 1 := by linarith [Real.exp_one_gt_d9]
    have he_hi : Real.exp 1 ≤ (272 : ℝ) / 100 := by linarith [Real.exp_one_lt_d9]
    have he_pos : 0 < Real.exp 1 := Real.exp_pos 1
    have hfac := factorial_le_exp_mul (2 * m) (by omega)
    have htk : (((2 * m : ℕ) : ℝ) / Real.exp 1) ^ (2 * m) / ((k : ℝ) ^ (2 * m)) =
        (1 / (3 * Real.exp 1)) ^ (2 * m) := by
      rw [← div_pow]
      congr 1
      have hm_ne : (m : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
      have he_ne : Real.exp 1 ≠ 0 := ne_of_gt he_pos
      dsimp only [k]; push_cast; field_simp; ring
    have hstep1 :
        (((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) / (A ^ 2 * (k : ℝ) ^ (2 * m))) * (2 : ℝ) ^ n ≤
        Real.exp 1 * (((2 * m : ℕ) : ℝ) ^ 2) *
          ((1 / (3 * Real.exp 1)) ^ (2 * m) * (A⁻¹) ^ 2 * (2 : ℝ) ^ n) := by
      have hrew :
          (((2 * m : ℕ) : ℝ) * (Real.exp 1 * ((2 * m : ℕ) : ℝ) * (((2 * m : ℕ) : ℝ) / Real.exp 1) ^ (2 * m)) /
            (A ^ 2 * (k : ℝ) ^ (2 * m))) * (2 : ℝ) ^ n =
          Real.exp 1 * (((2 * m : ℕ) : ℝ) ^ 2) *
            (((((2 * m : ℕ) : ℝ) / Real.exp 1) ^ (2 * m) / ((k : ℝ) ^ (2 * m))) * (A⁻¹) ^ 2 * (2 : ℝ) ^ n) := by
        rw [inv_pow]; ring
      rw [← htk, ← hrew]
      gcongr
    -- Bound (1 / (3*e))^(2*m) * (A⁻¹)^2 * 2^n ≤ 60 * (1749/1000)^n via 25th powers!
    have hexp_core :
        (1 / (3 * Real.exp 1)) ^ (2 * m) * (A⁻¹) ^ 2 * (2 : ℝ) ^ n ≤
        60 * ((1749 : ℝ) / 1000) ^ n := by
      apply le_of_pow_le_pow_left₀ (by norm_num : 25 ≠ 0) (by positivity)
      have h3e_ge1 : (1 : ℝ) ≤ 3 * Real.exp 1 := by linarith
      have hpow_m : ((1 / (3 * Real.exp 1)) ^ (2 * m)) ^ 25 ≤
          (3 * Real.exp 1) ^ 48 * ((1 / (3 * Real.exp 1)) ^ 2) ^ n := by
        rw [← pow_mul, ← pow_mul]
        have hle : 2 * m * 25 ≤ 2 * n := by omega
        have hsub : 2 * n - 2 * m * 25 ≤ 48 := by omega
        have h1 : (3 * Real.exp 1) ^ (2 * n - 2 * m * 25) ≤ (3 * Real.exp 1) ^ 48 :=
          pow_le_pow_right₀ h3e_ge1 hsub
        have h3e_ne : 3 * Real.exp 1 ≠ 0 := by linarith
        have heq : (1 / (3 * Real.exp 1)) ^ (2 * m * 25) =
            (3 * Real.exp 1) ^ (2 * n - 2 * m * 25) * (1 / (3 * Real.exp 1)) ^ (2 * n) := by
          rw [one_div_pow, one_div_pow, mul_one_div, eq_div_iff (pow_ne_zero _ h3e_ne),
              one_div_mul_eq_div, div_eq_iff (pow_ne_zero _ h3e_ne),
              ← pow_add, add_comm (2 * n - 2 * m * 25), Nat.add_sub_cancel' hle]
        rw [heq]
        exact mul_le_mul_of_nonneg_right h1 (by positivity)
      have h48_bd : (3 * Real.exp 1) ^ 48 ≤ (60 : ℝ) ^ 25 := by
        calc (3 * Real.exp 1) ^ 48 ≤ (3 * ((272 : ℝ) / 100)) ^ 48 :=
              pow_le_pow_left₀ (by positivity) (by linarith) 48
          _ ≤ (60 : ℝ) ^ 25 := by norm_num
      have hA2_25 : ((A⁻¹) ^ 2) ^ 25 ≤ (Real.exp ((22 : ℝ) / 27)) ^ n := by
        calc ((A⁻¹) ^ 2) ^ 25 ≤ ((Real.exp ((11 : ℝ) / 675 * (n : ℝ))) ^ 2) ^ 25 :=
              pow_le_pow_left₀ (by positivity)
                (pow_le_pow_left₀ (inv_nonneg.mpr (le_of_lt hA_pos)) hA_inv 2) 25
          _ = (Real.exp ((22 : ℝ) / 27)) ^ n := by
              rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_nat_mul]
              congr 1; push_cast; ring
      have hexp22 : Real.exp ((22 : ℝ) / 27) ≤ ((432 : ℝ) / 410) ^ 16 := by
        have := exp_le_inv_one_sub_pow (y := 22 / 27) (M := 16) (by omega) (by norm_num) (by norm_num)
        convert this using 2; norm_num
      have hbase2 : (1 / (3 * Real.exp 1)) ^ 2 * Real.exp ((22 : ℝ) / 27) * (2 : ℝ) ^ 25 ≤
          ((1749 : ℝ) / 1000) ^ 25 := by
        have h3e_inv : 1 / (3 * Real.exp 1) ≤ (100 : ℝ) / (3 * 271) := by
          have : 3 * ((271 : ℝ) / 100) ≤ 3 * Real.exp 1 := by linarith
          calc 1 / (3 * Real.exp 1) ≤ 1 / (3 * ((271 : ℝ) / 100)) :=
                one_div_le_one_div_of_le (by norm_num) this
            _ = (100 : ℝ) / (3 * 271) := by ring
        calc (1 / (3 * Real.exp 1)) ^ 2 * Real.exp ((22 : ℝ) / 27) * (2 : ℝ) ^ 25
            ≤ ((100 : ℝ) / (3 * 271)) ^ 2 * ((432 : ℝ) / 410) ^ 16 * (2 : ℝ) ^ 25 := by
              gcongr
          _ ≤ ((1749 : ℝ) / 1000) ^ 25 := by norm_num
      calc ((1 / (3 * Real.exp 1)) ^ (2 * m) * (A⁻¹) ^ 2 * (2 : ℝ) ^ n) ^ 25
          = ((1 / (3 * Real.exp 1)) ^ (2 * m)) ^ 25 * (((A⁻¹) ^ 2) ^ 25 * ((2 : ℝ) ^ n) ^ 25) := by
            rw [mul_pow, mul_pow, mul_assoc]
        _ ≤ ((3 * Real.exp 1) ^ 48 * ((1 / (3 * Real.exp 1)) ^ 2) ^ n) *
              ((Real.exp ((22 : ℝ) / 27)) ^ n * ((2 : ℝ) ^ 25) ^ n) := by
            rw [← pow_mul (2 : ℝ), mul_comm n 25, pow_mul (2 : ℝ)]
            exact mul_le_mul hpow_m
              (mul_le_mul_of_nonneg_right hA2_25 (pow_nonneg (by norm_num : (0 : ℝ) ≤ (2 : ℝ) ^ 25) n))
              (mul_nonneg (pow_nonneg (sq_nonneg _) _) (pow_nonneg (by norm_num : (0 : ℝ) ≤ (2 : ℝ) ^ 25) n))
              (mul_nonneg (pow_nonneg (by linarith) _) (pow_nonneg (sq_nonneg _) _))
        _ = (3 * Real.exp 1) ^ 48 *
              ((1 / (3 * Real.exp 1)) ^ 2 * Real.exp ((22 : ℝ) / 27) * (2 : ℝ) ^ 25) ^ n := by
            rw [mul_pow, mul_pow]; ring
        _ ≤ (60 : ℝ) ^ 25 * (((1749 : ℝ) / 1000) ^ 25) ^ n :=
            mul_le_mul h48_bd (pow_le_pow_left₀
              (mul_nonneg (mul_nonneg (sq_nonneg _) (le_of_lt (Real.exp_pos _))) (by positivity))
              hbase2 n) (pow_nonneg (mul_nonneg (mul_nonneg (sq_nonneg _) (le_of_lt (Real.exp_pos _)))
              (by positivity)) _) (by positivity)
        _ = (60 * ((1749 : ℝ) / 1000) ^ n) ^ 25 := by
            rw [mul_pow, ← pow_mul, mul_comm 25 n, pow_mul]
    have h2m_sq : (((2 * m : ℕ) : ℝ) ^ 2) ≤ (4 / 625 : ℝ) * (n : ℝ) ^ 2 := by
      have hm_r : 25 * (m : ℝ) ≤ (n : ℝ) := by exact_mod_cast h25m_le
      push_cast; nlinarith
    have he3 : Real.exp 1 ≤ 3 := by linarith
    calc (((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) / (A ^ 2 * (k : ℝ) ^ (2 * m))) * (2 : ℝ) ^ n
        ≤ Real.exp 1 * (((2 * m : ℕ) : ℝ) ^ 2) *
            ((1 / (3 * Real.exp 1)) ^ (2 * m) * (A⁻¹) ^ 2 * (2 : ℝ) ^ n) := hstep1
      _ ≤ 3 * ((4 / 625 : ℝ) * (n : ℝ) ^ 2) * (60 * ((1749 : ℝ) / 1000) ^ n) :=
          mul_le_mul (mul_le_mul he3 h2m_sq (by positivity) (by norm_num))
            hexp_core (by positivity) (by positivity)
      _ = (720 / 625 : ℝ) * (n : ℝ) ^ 2 * ((1749 : ℝ) / 1000) ^ n := by ring
  -- Combine hT1 and hT2 using tail_poly1_le and tail_poly2_le!
  have hp1 := tail_poly1_le n hn
  have hp2 := tail_poly2_le n hn
  have h1 : (4 / 25 : ℝ) * (n : ℝ) * ((1765 : ℝ) / 1000) ^ n ≤
      (1 / 10 : ℝ) * ((1799 : ℝ) / 1000) ^ n := by
    have heq : (4 / 25 : ℝ) * (n : ℝ) * ((1765 : ℝ) / 1000) ^ n =
        ((4 / 25 : ℝ) * (n : ℝ) * ((1765 : ℝ) / 1799) ^ n) * ((1799 : ℝ) / 1000) ^ n := by
      have hp : ((1765 : ℝ) / 1000) ^ n = ((1765 : ℝ) / 1799) ^ n * ((1799 : ℝ) / 1000) ^ n := by
        rw [← mul_pow]; congr 1; norm_num
      rw [hp]; ring
    rw [heq]
    exact mul_le_mul_of_nonneg_right hp1 (by positivity)
  have h2 : (720 / 625 : ℝ) * (n : ℝ) ^ 2 * ((1749 : ℝ) / 1000) ^ n ≤
      (9 / 10 : ℝ) * ((1799 : ℝ) / 1000) ^ n := by
    have heq : (720 / 625 : ℝ) * (n : ℝ) ^ 2 * ((1749 : ℝ) / 1000) ^ n =
        ((720 / 625 : ℝ) * (n : ℝ) ^ 2 * ((1749 : ℝ) / 1799) ^ n) * ((1799 : ℝ) / 1000) ^ n := by
      have hp : ((1749 : ℝ) / 1000) ^ n = ((1749 : ℝ) / 1799) ^ n * ((1799 : ℝ) / 1000) ^ n := by
        rw [← mul_pow]; congr 1; norm_num
      rw [hp]; ring
    rw [heq]
    exact mul_le_mul_of_nonneg_right hp2 (by positivity)
  linarith

/-! ## Section 6B: Computable Pure-`Nat` Certificate Checkers (Regimes 2–5: `n = 16..449`) -/

private def sumChooseLoop (n : ℕ) (f : ℕ → ℕ) : ℕ → ℕ → ℕ → ℕ → ℕ
  | 0, _, _, acc => acc
  | steps + 1, d, c, acc =>
      sumChooseLoop n f steps (d + 1) (c * (n - d) / (d + 1)) (acc + c * f d)

private lemma chooseStep_eq (n d : ℕ) :
    n.choose d * (n - d) / (d + 1) = n.choose (d + 1) := by
  rw [← Nat.choose_succ_right_eq, Nat.mul_div_cancel _ (Nat.succ_pos d)]

private lemma sumChooseLoop_eq (n : ℕ) (f : ℕ → ℕ) :
    ∀ steps d acc,
      sumChooseLoop n f steps d (n.choose d) acc =
      acc + ∑ j ∈ Finset.range steps, n.choose (d + j) * f (d + j)
  | 0, d, acc => by simp [sumChooseLoop]
  | steps + 1, d, acc => by
      simp only [sumChooseLoop, chooseStep_eq, sumChooseLoop_eq n f steps (d + 1),
        Finset.sum_range_succ']
      have hshift : ∑ j ∈ Finset.range steps, n.choose (d + 1 + j) * f (d + 1 + j) =
          ∑ j ∈ Finset.range steps, n.choose (d + (j + 1)) * f (d + (j + 1)) := by
        apply Finset.sum_congr rfl; intro j _
        rw [show d + 1 + j = d + (j + 1) by omega]
      rw [hshift]; simp only [Nat.add_zero]; omega

private lemma sumChooseLoop_zero (n : ℕ) (f : ℕ → ℕ) (steps : ℕ) :
    sumChooseLoop n f steps 0 1 0 = ∑ d ∈ Finset.range steps, n.choose d * f d := by
  have h := sumChooseLoop_eq n f steps 0 0
  simp only [Nat.choose_zero_right, zero_add] at h
  exact h

private lemma nat_le_ceil_div_mul {a b : ℕ} (hb : 0 < b) :
    a ≤ ((a + b - 1) / b) * b := by
  have h1 := Nat.div_add_mod (a + b - 1) b
  have h2 := Nat.mod_lt (a + b - 1) hb
  rw [mul_comm] at h1
  omega

private lemma max_zero_nat_sub_cast (a b : ℕ) :
    max (0 : ℝ) ((a : ℝ) - (b : ℝ)) = ((a - b : ℕ) : ℝ) := by
  by_cases h : b ≤ a
  · have h' : (b : ℝ) ≤ (a : ℝ) := Nat.cast_le.mpr h
    rw [Nat.cast_sub h, max_eq_right (by linarith)]
  · have hlt : a ≤ b := by omega
    have h' : (a : ℝ) ≤ (b : ℝ) := Nat.cast_le.mpr hlt
    rw [Nat.sub_eq_zero_of_le hlt, Nat.cast_zero, max_eq_left (by linarith)]

private def survNumLoop (k : ℕ) : ℕ → ℕ
  | 0 => 1
  | s + 1 => survNumLoop k s * (k - s)

private def survNum (k L : ℕ) : ℕ := survNumLoop k (L - 1)

private lemma survNumLoop_eq_prod (k : ℕ) :
    ∀ s, s ≤ k → ((survNumLoop k s : ℕ) : ℝ) / ((k : ℝ) ^ s) =
      ∏ j ∈ Finset.range s, (1 - (j : ℝ) / (k : ℝ))
  | 0, _ => by simp [survNumLoop]
  | s + 1, hsk => by
      have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
      have hk_ne : (k : ℝ) ≠ 0 := ne_of_gt hk_pos
      rw [Finset.prod_range_succ, ← survNumLoop_eq_prod k s (by omega)]
      simp only [survNumLoop, Nat.cast_mul, pow_succ]
      have hsub : ((k - s : ℕ) : ℝ) = (k : ℝ) - (s : ℝ) := Nat.cast_sub (by omega)
      rw [hsub]
      field_simp

private lemma survA_eq_survNum {k L : ℕ} (h : L ≤ k + 1) :
    survA k L = (survNum k L : ℝ) / ((k : ℝ) ^ (L - 1)) := by
  unfold survA survNum
  exact (survNumLoop_eq_prod k (L - 1) (by omega)).symm

private lemma survNumLoop_step2_le (k s : ℕ) :
    survNumLoop k (s + 2) ≤ survNumLoop k s * k ^ 2 := by
  simp only [survNumLoop, sq]
  have h1 : k - s ≤ k := Nat.sub_le k s
  have h2 : k - (s + 1) ≤ k := Nat.sub_le k (s + 1)
  calc survNumLoop k s * (k - s) * (k - (s + 1))
      ≤ survNumLoop k s * k * k :=
        Nat.mul_le_mul (Nat.mul_le_mul_left _ h1) h2
    _ = survNumLoop k s * (k * k) := Nat.mul_assoc _ _ _

private lemma survNum_step2_le (k L : ℕ) (hL : 1 ≤ L) :
    survNum k (L + 2) ≤ survNum k L * k ^ 2 := by
  unfold survNum
  rw [show L + 2 - 1 = (L - 1) + 2 by omega]
  exact survNumLoop_step2_le k (L - 1)

private def checkListFrom {α : Type} (P : ℕ → α → Bool) : ℕ → List α → Bool
  | _, [] => true
  | idx, c :: cs => P idx c && checkListFrom P (idx + 1) cs

private lemma checkListFrom_sound {α : Type} (P : ℕ → α → Bool) :
    ∀ (start : ℕ) (L : List α), checkListFrom P start L = true →
      ∀ n, start ≤ n → n < start + L.length →
        ∃ c, P n c = true
  | _, [], _, _, h1, h2 => by simp at h2; omega
  | start, c :: cs, h, n, h1, h2 => by
      simp only [checkListFrom, Bool.and_eq_true] at h
      by_cases heq : n = start
      · subst heq; exact ⟨c, h.1⟩
      · simp only [List.length_cons] at h2
        exact checkListFrom_sound P (start + 1) cs h.2 n (by omega) (by omega)

private def checkRangeFrom (P : ℕ → Bool) : ℕ → ℕ → Bool
  | _, 0 => true
  | start, len + 1 => P start && checkRangeFrom P (start + 1) len

private lemma checkRangeFrom_sound (P : ℕ → Bool) :
    ∀ (start len : ℕ), checkRangeFrom P start len = true →
      ∀ n, start ≤ n → n < start + len → P n = true
  | _, 0, _, _, h1, h2 => by omega
  | start, len + 1, h, n, h1, h2 => by
      simp only [checkRangeFrom, Bool.and_eq_true] at h
      by_cases heq : n = start
      · subst heq; exact h.1
      · exact checkRangeFrom_sound P (start + 1) len h.2 n (by omega) (by omega)

/-! ### Checker for Regimes 2 (`n = 16..22`, `t = 2`) and 3 (`n = 23..55`, `t = 4`) -/

private def l2LayerCeil (CK p k lp lq gp gq np nq d : ℕ) : ℕ :=
  if d < k then 0
  else
    let M := 2 * lp * nq - np * lq
    let DG := 96 * lq ^ 3 * nq ^ 2 * np * gp * gq * d ^ p
    let pos := 96 * lq ^ 3 * nq ^ 2 * np * gp * gq * d ^ p +
               96 * lq ^ 3 * nq ^ 2 * np * gp ^ 2 * CK +
               M ^ 3 * gq ^ 2 * d ^ (p - 1)
    let neg := 96 * lp * lq ^ 2 * nq ^ 2 * np * gp * gq * d ^ p
    if pos ≤ neg then 0 else ((pos - neg) * 1000000 + DG - 1) / DG

private def checkL2Cert (m CK p n k lp lq gp gq np nq : ℕ) : Bool :=
  decide (1 ≤ k) && decide (k ≤ n) && decide (1 ≤ m) && decide (1 ≤ p) &&
  decide (1 ≤ lp) && decide (1 ≤ lq) && decide (1 ≤ gp) && decide (1 ≤ gq) &&
  decide (1 ≤ np) && decide (1 ≤ nq) && decide (np * lq ≤ 2 * lp * nq) &&
  let S_B1 := sumChooseLoop n (fun d => if 1 ≤ d then 1 else 0) k 0 1 0
  let S_G_Q := sumChooseLoop n (l2LayerCeil CK p k lp lq gp gq np nq) (n + 1) 0 1 0
  decide ((1000 ^ n) * (
    lp * (2 * m - 1) * nq * 1000000 +
    np * m * (2 ^ n - 1) * lq * 1000000 +
    S_B1 * (lq + lp * (2 * m - 1)) * nq * 1000000 +
    S_G_Q * lq * nq) ≤ lq * nq * 1000000 * (1799 ^ n))

private lemma l2LayerCeil_sound {CK p k lp lq gp gq np nq d : ℕ}
    (hk : 1 ≤ k) (hp : 1 ≤ p) (hd : k ≤ d)
    (hlq : 1 ≤ lq) (hgp : 1 ≤ gp) (hgq : 1 ≤ gq) (hnp : 1 ≤ np) (hnq : 1 ≤ nq)
    (hln : np * lq ≤ 2 * lp * nq) :
    max 0 (1 + ((gp : ℝ) / (gq : ℝ)) * ((CK : ℝ) / ((d : ℝ) ^ p)) - ((lp : ℝ) / (lq : ℝ)) +
      (((lp : ℝ) / (lq : ℝ)) - ((np : ℝ) / (nq : ℝ)) / 2) ^ 3 /
        (12 * ((np : ℝ) / (nq : ℝ)) * ((gp : ℝ) / (gq : ℝ)) * (d : ℝ))) ≤
    (l2LayerCeil CK p k lp lq gp gq np nq d : ℝ) / 1000000 := by
  let M : ℕ := 2 * lp * nq - np * lq
  let DG : ℕ := 96 * lq ^ 3 * nq ^ 2 * np * gp * gq * d ^ p
  let pos : ℕ := 96 * lq ^ 3 * nq ^ 2 * np * gp * gq * d ^ p +
                 96 * lq ^ 3 * nq ^ 2 * np * gp ^ 2 * CK +
                 M ^ 3 * gq ^ 2 * d ^ (p - 1)
  let neg : ℕ := 96 * lp * lq ^ 2 * nq ^ 2 * np * gp * gq * d ^ p
  have hDG_pos : 0 < DG := by
    dsimp only [DG]
    have hd_pos : 0 < d := by omega
    positivity
  have hM_cast : (M : ℝ) = 2 * (lp : ℝ) * (nq : ℝ) - (np : ℝ) * (lq : ℝ) := by
    dsimp only [M]; rw [Nat.cast_sub hln]; push_cast; ring
  have hdp : (d : ℝ) * (d : ℝ) ^ (p - 1) = (d : ℝ) ^ p := by
    rw [mul_comm, ← pow_succ, show p - 1 + 1 = p by omega]
  have h_id :
      1 + ((gp : ℝ) / (gq : ℝ)) * ((CK : ℝ) / ((d : ℝ) ^ p)) - ((lp : ℝ) / (lq : ℝ)) +
        (((lp : ℝ) / (lq : ℝ)) - ((np : ℝ) / (nq : ℝ)) / 2) ^ 3 /
          (12 * ((np : ℝ) / (nq : ℝ)) * ((gp : ℝ) / (gq : ℝ)) * (d : ℝ)) =
      ((pos : ℝ) - (neg : ℝ)) / (DG : ℝ) := by
    have hlq' : (lq : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have hgp' : (gp : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have hgq' : (gq : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have hnp' : (np : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have hnq' : (nq : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have hd' : (d : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have hdiff : ((lp : ℝ) / (lq : ℝ)) - ((np : ℝ) / (nq : ℝ)) / 2 =
        (M : ℝ) / (2 * (lq : ℝ) * (nq : ℝ)) := by
      rw [hM_cast]; field_simp
    rw [hdiff]
    dsimp only [pos, neg, DG]
    push_cast
    rw [← hdp]
    have hpow_ne : (d : ℝ) ^ (p - 1) ≠ 0 := pow_ne_zero (p - 1) hd'
    field_simp
    ring
  rw [h_id]
  have hdef : l2LayerCeil CK p k lp lq gp gq np nq d =
      if pos ≤ neg then 0 else ((pos - neg) * 1000000 + DG - 1) / DG := by
    unfold l2LayerCeil; rw [if_neg (by omega)]
  rw [hdef]
  by_cases hpn : pos ≤ neg
  · rw [if_pos hpn, Nat.cast_zero, zero_div]
    apply max_le le_rfl
    apply div_nonpos_of_nonpos_of_nonneg _ (Nat.cast_nonneg _)
    have : (pos : ℝ) ≤ (neg : ℝ) := by exact_mod_cast hpn
    linarith
  · rw [if_neg hpn]
    have hle_nat := nat_le_ceil_div_mul (a := (pos - neg) * 1000000) (b := DG) hDG_pos
    have hle_r : (((pos - neg) * 1000000 : ℕ) : ℝ) ≤
        ((((pos - neg) * 1000000 + DG - 1) / DG : ℕ) : ℝ) * (DG : ℝ) := by
      exact_mod_cast hle_nat
    have hsub_r : ((pos - neg : ℕ) : ℝ) = (pos : ℝ) - (neg : ℝ) := Nat.cast_sub (by omega)
    rw [Nat.cast_mul, hsub_r] at hle_r
    have hDG_r : (0 : ℝ) < (DG : ℝ) := Nat.cast_pos.mpr hDG_pos
    apply max_le (by positivity)
    rw [div_le_div_iff₀ hDG_r (by norm_num)]
    linarith

private lemma checkL2Cert_eval_le {m CK p n k lp lq gp gq np nq : ℕ}
    (hc : checkL2Cert m CK p n k lp lq gp gq np nq = true) :
    ((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ) +
    ((np : ℝ) / (nq : ℝ)) * (m : ℝ) * ((2 ^ n : ℝ) - 1) +
    ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) * (1 + ((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ)) +
    ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
      max 0 (1 + ((gp : ℝ) / (gq : ℝ)) * ((CK : ℝ) / ((d : ℝ) ^ p)) - ((lp : ℝ) / (lq : ℝ)) +
        (((lp : ℝ) / (lq : ℝ)) - ((np : ℝ) / (nq : ℝ)) / 2) ^ 3 /
          (12 * ((np : ℝ) / (nq : ℝ)) * ((gp : ℝ) / (gq : ℝ)) * (d : ℝ))) ≤
    ((1799 : ℝ) / 1000) ^ n := by
  simp only [checkL2Cert, Bool.and_eq_true, decide_eq_true_eq] at hc
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨hk, hkn⟩, hm⟩, hp⟩, hlp⟩, hlq⟩, hgp⟩, hgq⟩, hnp⟩, hnq⟩, hln⟩, hmain_nat⟩ := hc
  set S_B1 := sumChooseLoop n (fun d => if 1 ≤ d then 1 else 0) k 0 1 0
  set S_G_Q := sumChooseLoop n (l2LayerCeil CK p k lp lq gp gq np nq) (n + 1) 0 1 0
  have hSB1 : ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) = (S_B1 : ℝ) := by
    dsimp only [S_B1]; rw [sumChooseLoop_zero, Nat.cast_sum]
    have hrange : Finset.range k = insert 0 (Finset.Ico 1 k) := by
      ext d; simp only [Finset.mem_range, Finset.mem_insert, Finset.mem_Ico]; omega
    rw [hrange, Finset.sum_insert (by simp)]
    simp only [show ¬ (1 ≤ 0) by omega, ↓reduceIte, mul_zero, zero_add, Nat.cast_zero]
    apply Finset.sum_congr rfl; intro d hd
    have hd1 : 1 ≤ d := (Finset.mem_Ico.mp hd).1
    simp [hd1]
  have hSG :
      ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
        max 0 (1 + ((gp : ℝ) / (gq : ℝ)) * ((CK : ℝ) / ((d : ℝ) ^ p)) - ((lp : ℝ) / (lq : ℝ)) +
          (((lp : ℝ) / (lq : ℝ)) - ((np : ℝ) / (nq : ℝ)) / 2) ^ 3 /
            (12 * ((np : ℝ) / (nq : ℝ)) * ((gp : ℝ) / (gq : ℝ)) * (d : ℝ))) ≤
      (S_G_Q : ℝ) / 1000000 := by
    calc ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
          max 0 (1 + ((gp : ℝ) / (gq : ℝ)) * ((CK : ℝ) / ((d : ℝ) ^ p)) - ((lp : ℝ) / (lq : ℝ)) +
            (((lp : ℝ) / (lq : ℝ)) - ((np : ℝ) / (nq : ℝ)) / 2) ^ 3 /
              (12 * ((np : ℝ) / (nq : ℝ)) * ((gp : ℝ) / (gq : ℝ)) * (d : ℝ)))
        ≤ ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
            ((l2LayerCeil CK p k lp lq gp gq np nq d : ℝ) / 1000000) := by
          apply Finset.sum_le_sum; intro d hd
          exact mul_le_mul_of_nonneg_left
            (l2LayerCeil_sound hk hp (Finset.mem_Icc.mp hd).1 hlq hgp hgq hnp hnq hln)
            (Nat.cast_nonneg _)
      _ = (∑ d ∈ Finset.Icc k n, ((n.choose d * l2LayerCeil CK p k lp lq gp gq np nq d : ℕ) : ℝ)) / 1000000 := by
          rw [Finset.sum_div]
          apply Finset.sum_congr rfl; intro d _; push_cast; ring
      _ = (S_G_Q : ℝ) / 1000000 := by
          congr 1
          dsimp only [S_G_Q]; rw [sumChooseLoop_zero, Nat.cast_sum]
          apply Finset.sum_subset
          · intro d hd; rw [Finset.mem_Icc] at hd; rw [Finset.mem_range]; omega
          · intro d hd hnot
            have hlt : d < k := by
              rw [Finset.mem_range] at hd; rw [Finset.mem_Icc] at hnot; omega
            have hz : l2LayerCeil CK p k lp lq gp gq np nq d = 0 := by
              unfold l2LayerCeil; rw [if_pos hlt]
            simp [hz]
  have hB_sum : ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) *
      (1 + ((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ)) =
      (S_B1 : ℝ) * (1 + ((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ)) := by
    rw [← Finset.sum_mul, hSB1]
  have h2n : ((2 ^ n - 1 : ℕ) : ℝ) = (2 ^ n : ℝ) - 1 := by
    rw [Nat.cast_sub (Nat.one_le_pow n 2 (by omega))]; push_cast; ring
  have hnat_r :
      ((1000 : ℝ) ^ n) * (
        (lp : ℝ) * ((2 * m - 1 : ℕ) : ℝ) * (nq : ℝ) * 1000000 +
        (np : ℝ) * (m : ℝ) * ((2 ^ n : ℝ) - 1) * (lq : ℝ) * 1000000 +
        (S_B1 : ℝ) * ((lq : ℝ) + (lp : ℝ) * ((2 * m - 1 : ℕ) : ℝ)) * (nq : ℝ) * 1000000 +
        (S_G_Q : ℝ) * (lq : ℝ) * (nq : ℝ)) ≤
      (lq : ℝ) * (nq : ℝ) * 1000000 * ((1799 : ℝ) ^ n) := by
    have h0 : (((1000 ^ n) * (
        lp * (2 * m - 1) * nq * 1000000 +
        np * m * (2 ^ n - 1) * lq * 1000000 +
        S_B1 * (lq + lp * (2 * m - 1)) * nq * 1000000 +
        S_G_Q * lq * nq) : ℕ) : ℝ) ≤ ((lq * nq * 1000000 * (1799 ^ n) : ℕ) : ℝ) := by
      exact_mod_cast hmain_nat
    push_cast [h2n] at h0
    linarith
  have hlq_pos : (0 : ℝ) < (lq : ℝ) := Nat.cast_pos.mpr (by omega)
  have hnq_pos : (0 : ℝ) < (nq : ℝ) := Nat.cast_pos.mpr (by omega)
  have hden_pos : (0 : ℝ) < (lq : ℝ) * (nq : ℝ) * 1000000 * ((1000 : ℝ) ^ n) := by positivity
  have hmain_r :
      ((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ) +
      ((np : ℝ) / (nq : ℝ)) * (m : ℝ) * ((2 ^ n : ℝ) - 1) +
      (S_B1 : ℝ) * (1 + ((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ)) +
      (S_G_Q : ℝ) / 1000000 ≤
      ((1799 : ℝ) / 1000) ^ n := by
    have hlq_ne : (lq : ℝ) ≠ 0 := ne_of_gt hlq_pos
    have hnq_ne : (nq : ℝ) ≠ 0 := ne_of_gt hnq_pos
    have h1000_ne : ((1000 : ℝ) ^ n) ≠ 0 := by positivity
    rw [div_pow (1799 : ℝ) 1000 n, ← mul_le_mul_iff_left₀ hden_pos]
    have hLHS :
        (((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ) +
         ((np : ℝ) / (nq : ℝ)) * (m : ℝ) * ((2 ^ n : ℝ) - 1) +
         (S_B1 : ℝ) * (1 + ((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ)) +
         (S_G_Q : ℝ) / 1000000) * ((lq : ℝ) * (nq : ℝ) * 1000000 * ((1000 : ℝ) ^ n)) =
        ((1000 : ℝ) ^ n) * (
          (lp : ℝ) * ((2 * m - 1 : ℕ) : ℝ) * (nq : ℝ) * 1000000 +
          (np : ℝ) * (m : ℝ) * ((2 ^ n : ℝ) - 1) * (lq : ℝ) * 1000000 +
          (S_B1 : ℝ) * ((lq : ℝ) + (lp : ℝ) * ((2 * m - 1 : ℕ) : ℝ)) * (nq : ℝ) * 1000000 +
          (S_G_Q : ℝ) * (lq : ℝ) * (nq : ℝ)) := by
      field_simp
    have hRHS :
        ((1799 : ℝ) ^ n / (1000 : ℝ) ^ n) * ((lq : ℝ) * (nq : ℝ) * 1000000 * ((1000 : ℝ) ^ n)) =
        (lq : ℝ) * (nq : ℝ) * 1000000 * ((1799 : ℝ) ^ n) := by
      field_simp
    rw [hLHS, hRHS]
    exact hnat_r
  rw [hB_sum]
  linarith

private lemma checkL2Cert_t2_sound {n k lp lq gp gq np nq : ℕ}
    (hc : checkL2Cert 1 2 1 n k lp lq gp gq np nq = true) (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  have heval := checkL2Cert_eval_le hc
  simp only [checkL2Cert, Bool.and_eq_true, decide_eq_true_eq] at hc
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨hk, _⟩, _⟩, _⟩, hlp⟩, hlq⟩, hgp⟩, hgq⟩, hnp⟩, hnq⟩, hln⟩, _⟩ := hc
  have hln_r : ((np : ℝ) / (nq : ℝ)) / 2 ≤ (lp : ℝ) / (lq : ℝ) := by
    have hlq_pos : (0 : ℝ) < (lq : ℝ) := Nat.cast_pos.mpr (by omega)
    have hnq_pos : (0 : ℝ) < (nq : ℝ) := Nat.cast_pos.mpr (by omega)
    rw [div_div, div_le_div_iff₀ (by positivity) hlq_pos]
    have h : (np : ℝ) * (lq : ℝ) ≤ 2 * (lp : ℝ) * (nq : ℝ) := by exact_mod_cast hln
    linarith
  have hbd := l2_bound_t2 O v0 hk
    (lam := (lp : ℝ) / (lq : ℝ)) (gam := (gp : ℝ) / (gq : ℝ)) (nu := (np : ℝ) / (nq : ℝ))
    (div_pos (Nat.cast_pos.mpr (by omega)) (Nat.cast_pos.mpr (by omega)))
    (div_pos (Nat.cast_pos.mpr (by omega)) (Nat.cast_pos.mpr (by omega)))
    (div_pos (Nat.cast_pos.mpr (by omega)) (Nat.cast_pos.mpr (by omega)))
    hln_r
  refine hbd.trans ?_
  simpa using heval

private lemma checkL2Cert_t4_sound {n k lp lq gp gq np nq : ℕ}
    (hc : checkL2Cert 2 42 3 n k lp lq gp gq np nq = true) (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  have heval := checkL2Cert_eval_le hc
  simp only [checkL2Cert, Bool.and_eq_true, decide_eq_true_eq] at hc
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨hk, _⟩, _⟩, _⟩, hlp⟩, hlq⟩, hgp⟩, hgq⟩, hnp⟩, hnq⟩, hln⟩, _⟩ := hc
  have hln_r : ((np : ℝ) / (nq : ℝ)) / 2 ≤ (lp : ℝ) / (lq : ℝ) := by
    have hlq_pos : (0 : ℝ) < (lq : ℝ) := Nat.cast_pos.mpr (by omega)
    have hnq_pos : (0 : ℝ) < (nq : ℝ) := Nat.cast_pos.mpr (by omega)
    rw [div_div, div_le_div_iff₀ (by positivity) hlq_pos]
    have h : (np : ℝ) * (lq : ℝ) ≤ 2 * (lp : ℝ) * (nq : ℝ) := by exact_mod_cast hln
    linarith
  have hbd := l2_bound_t4 O v0 hk
    (lam := (lp : ℝ) / (lq : ℝ)) (gam := (gp : ℝ) / (gq : ℝ)) (nu := (np : ℝ) / (nq : ℝ))
    (div_pos (Nat.cast_pos.mpr (by omega)) (Nat.cast_pos.mpr (by omega)))
    (div_pos (Nat.cast_pos.mpr (by omega)) (Nat.cast_pos.mpr (by omega)))
    (div_pos (Nat.cast_pos.mpr (by omega)) (Nat.cast_pos.mpr (by omega)))
    hln_r
  refine hbd.trans ?_
  have heval' :
      ((lp : ℝ) / (lq : ℝ)) * 3 + ((np : ℝ) / (nq : ℝ)) * 2 * ((2 ^ n : ℝ) - 1) +
      ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) * (1 + ((lp : ℝ) / (lq : ℝ)) * 3) +
      ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
        max 0 (1 + ((gp : ℝ) / (gq : ℝ)) * (42 / ((d : ℝ) ^ 3)) - ((lp : ℝ) / (lq : ℝ)) +
          (((lp : ℝ) / (lq : ℝ)) - ((np : ℝ) / (nq : ℝ)) / 2) ^ 3 /
            (12 * ((np : ℝ) / (nq : ℝ)) * ((gp : ℝ) / (gq : ℝ)) * (d : ℝ))) ≤
      ((1799 : ℝ) / 1000) ^ n := by
    simpa [show 2 * 2 - 1 = 3 by rfl] using heval
  exact heval'

/-! ### Checker for Regime 4 (`n = 56..87`, Zero-Waste L∞ Legendre Dual) -/

private def r4RawU (k m lp lq np nq d i : ℕ) : ℕ :=
  let r := i + 1
  let cmNum := (4 * r - 1) * (2 * r).factorial * k ^ (2 * m - 1 - 2 * r)
  let ctNum := (2 * m).factorial
  if cmNum ≤ ctNum then (lp * nq) / (lq * np)
  else
    let psNum := survNum k (2 * r) * k ^ 2 - survNum k (2 * r + 2)
    (psNum * d * k ^ (2 * m - 2 - 2 * r)) / (cmNum - ctNum)

private def r4U (k m lp lq np nq d : ℕ) : ℕ → ℕ
  | 0 => min ((lp * nq) / (lq * np)) (max 1 (r4RawU k m lp lq np nq d 0))
  | i + 1 => min ((lp * nq) / (lq * np))
      (max (r4U k m lp lq np nq d i) (r4RawU k m lp lq np nq d (i + 1)))

private lemma r4U_bounds (k m lp lq np nq d : ℕ) (hs1 : 1 ≤ (lp * nq) / (lq * np)) :
    ∀ i, 1 ≤ r4U k m lp lq np nq d i ∧ r4U k m lp lq np nq d i ≤ (lp * nq) / (lq * np)
  | 0 => by
      dsimp only [r4U]
      exact ⟨le_min hs1 (le_max_left _ _), min_le_left _ _⟩
  | i + 1 => by
      have ih := r4U_bounds k m lp lq np nq d hs1 i
      dsimp only [r4U]
      exact ⟨le_min hs1 (ih.1.trans (le_max_left _ _)), min_le_left _ _⟩

private lemma r4U_mono (k m lp lq np nq d : ℕ) (hs1 : 1 ≤ (lp * nq) / (lq * np)) (i : ℕ) :
    r4U k m lp lq np nq d i ≤ r4U k m lp lq np nq d (i + 1) := by
  have hb := r4U_bounds k m lp lq np nq d hs1 i
  dsimp only [r4U]
  exact le_min hb.2 (le_max_left _ _)

private def r4BucketNum (k m lp lq np nq d i : ℕ) : ℕ :=
  let r := i + 1
  let u := r4U k m lp lq np nq d i
  let psNum := survNum k (2 * r) * k ^ 2 - survNum k (2 * r + 2)
  let cmNum := (4 * r - 1) * (2 * r).factorial * k ^ (2 * m - 1 - 2 * r)
  let ctNum := (2 * m).factorial
  (lp * nq - u * lq * np) * psNum * (8 * lq * np * d * k ^ (2 * m - 2 - 2 * r)) +
  (cmNum - ctNum) * (2 * u - 1) ^ 2 * (lq ^ 2 * np ^ 2)

private def r4InnerSum (k m lp lq np nq d : ℕ) : ℕ → ℕ
  | 0 => 0
  | i + 1 => r4InnerSum k m lp lq np nq d i + r4BucketNum k m lp lq np nq d i

private lemma r4InnerSum_eq (k m lp lq np nq d : ℕ) :
    ∀ K, r4InnerSum k m lp lq np nq d K =
      ∑ i ∈ Finset.range K, r4BucketNum k m lp lq np nq d i
  | 0 => by simp [r4InnerSum]
  | K + 1 => by
      rw [r4InnerSum, Finset.sum_range_succ, r4InnerSum_eq k m lp lq np nq d K]

private def r4LayerCeil (k m lp lq np nq d : ℕ) : ℕ :=
  if d < k then 0
  else
    let D4 := 8 * lq ^ 2 * np * nq * d * k ^ (2 * m - 1)
    let pos4 := D4 + (2 * m).factorial * (2 * lp * nq - lq * np) ^ 2 +
                r4InnerSum k m lp lq np nq d (m - 1)
    let neg4 := 8 * lp * lq * np * nq * d * k ^ (2 * m - 1)
    if pos4 ≤ neg4 then 0 else ((pos4 - neg4) * 1000000 + D4 - 1) / D4

private def checkR4Cert (n k m lp lq np nq : ℕ) : Bool :=
  decide (1 ≤ k) && decide (k ≤ n) && decide (2 ≤ m) && decide (2 * m ≤ k + 1) &&
  decide (1 ≤ lp) && decide (1 ≤ lq) && decide (1 ≤ np) && decide (1 ≤ nq) &&
  decide (lq * np ≤ 2 * lp * nq) && decide (1 ≤ (lp * nq) / (lq * np)) &&
  let S_B1 := sumChooseLoop n (fun d => if 1 ≤ d then 1 else 0) k 0 1 0
  let S_G_Q := sumChooseLoop n (r4LayerCeil k m lp lq np nq) (n + 1) 0 1 0
  decide ((1000 ^ n) * (
    lp * (2 * m - 1) * nq * 1000000 +
    np * m * (2 ^ n - 1) * lq * 1000000 +
    S_B1 * (lq + lp * (2 * m - 1)) * nq * 1000000 +
    S_G_Q * lq * nq) ≤ lq * nq * 1000000 * (1799 ^ n))

private lemma r4LayerCeil_sound {k m lp lq np nq d : ℕ}
    (hk : 1 ≤ k) (hm : 2 ≤ m) (hmk : 2 * m ≤ k + 1) (hd : k ≤ d)
    (hlq : 1 ≤ lq) (hnp : 1 ≤ np) (hnq : 1 ≤ nq)
    (hs_half : lq * np ≤ 2 * lp * nq) (hs1 : 1 ≤ (lp * nq) / (lq * np)) :
    let lam : ℝ := (lp : ℝ) / (lq : ℝ)
    let nu : ℝ := (np : ℝ) / (nq : ℝ)
    max 0 (1 - lam + nu * (
      ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) * (lam / nu - 1 / 2) ^ 2 / 2 +
      ∑ i ∈ Finset.range (m - 1),
        ((lam / nu - (r4U k m lp lq np nq d i : ℝ)) *
          (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) +
         max 0 (((4 * (i + 1) - 1 : ℕ) : ℝ) * ((2 * (i + 1)).factorial : ℝ) /
             ((d : ℝ) * (k : ℝ) ^ (2 * (i + 1))) -
           ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) *
           ((r4U k m lp lq np nq d i : ℝ) - 1 / 2) ^ 2 / 2))) ≤
    (r4LayerCeil k m lp lq np nq d : ℝ) / 1000000 := by
  intro lam nu
  let D4 : ℕ := 8 * lq ^ 2 * np * nq * d * k ^ (2 * m - 1)
  let pos4 : ℕ := D4 + (2 * m).factorial * (2 * lp * nq - lq * np) ^ 2 +
                  r4InnerSum k m lp lq np nq d (m - 1)
  let neg4 : ℕ := 8 * lp * lq * np * nq * d * k ^ (2 * m - 1)
  have hd_pos : 0 < d := by omega
  have hD4_pos : 0 < D4 := by dsimp only [D4]; positivity
  have hlq' : (lq : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hnp' : (np : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hnq' : (nq : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hd' : (d : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hk' : (k : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  -- Check each bucket term i < m - 1 equals (r4BucketNum ... i : ℝ) / (D4 : ℝ)!
  have hbucket : ∀ i ∈ Finset.range (m - 1),
      nu * ((lam / nu - (r4U k m lp lq np nq d i : ℝ)) *
          (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) +
         max 0 (((4 * (i + 1) - 1 : ℕ) : ℝ) * ((2 * (i + 1)).factorial : ℝ) /
             ((d : ℝ) * (k : ℝ) ^ (2 * (i + 1))) -
           ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) *
           ((r4U k m lp lq np nq d i : ℝ) - 1 / 2) ^ 2 / 2) =
      (r4BucketNum k m lp lq np nq d i : ℝ) / (D4 : ℝ) := by
    intro i hi
    have hi_lt : i < m - 1 := Finset.mem_range.mp hi
    set r : ℕ := i + 1
    set u : ℕ := r4U k m lp lq np nq d i
    have hu_bd := r4U_bounds k m lp lq np nq d hs1 i
    have hu_mul : u * lq * np ≤ lp * nq := by
      have h1 : u * (lq * np) ≤ ((lp * nq) / (lq * np)) * (lq * np) :=
        Nat.mul_le_mul_right _ hu_bd.2
      have h2 := Nat.div_mul_le_self (lp * nq) (lq * np)
      linarith [show u * lq * np = u * (lq * np) by ring]
    have hps_le : survNum k (2 * r + 2) ≤ survNum k (2 * r) * k ^ 2 :=
      survNum_step2_le k (2 * r) (by omega)
    have hsurv1 : survA k (2 * r) = (survNum k (2 * r) : ℝ) / ((k : ℝ) ^ (2 * r - 1)) :=
      survA_eq_survNum (by omega)
    have hsurv2 : survA k (2 * r + 2) = (survNum k (2 * r + 2) : ℝ) / ((k : ℝ) ^ (2 * r + 1)) := by
      have := survA_eq_survNum (k := k) (L := 2 * r + 2) (by omega)
      simpa [show 2 * r + 2 - 1 = 2 * r + 1 by omega] using this
    have hsurv_diff :
        survA k (2 * r) - survA k (2 * r + 2) =
        ((survNum k (2 * r) * k ^ 2 - survNum k (2 * r + 2) : ℕ) : ℝ) / ((k : ℝ) ^ (2 * r + 1)) := by
      rw [hsurv1, hsurv2, Nat.cast_sub hps_le]
      push_cast
      have hpow : (k : ℝ) ^ (2 * r - 1) * (k : ℝ) ^ 2 = (k : ℝ) ^ (2 * r + 1) := by
        rw [← pow_add, show 2 * r - 1 + 2 = 2 * r + 1 by omega]
      have hk21 : (k : ℝ) ^ (2 * r + 1) ≠ 0 := pow_ne_zero _ hk'
      have hk2m1 : (k : ℝ) ^ (2 * r - 1) ≠ 0 := pow_ne_zero _ hk'
      rw [← hpow]; field_simp
    have hpartA :
        nu * ((lam / nu - (u : ℝ)) * (survA k (2 * r) - survA k (2 * r + 2))) =
        (((lp * nq - u * lq * np) * (survNum k (2 * r) * k ^ 2 - survNum k (2 * r + 2)) *
          (8 * lq * np * d * k ^ (2 * m - 2 - 2 * r)) : ℕ) : ℝ) / (D4 : ℝ) := by
      rw [hsurv_diff]
      have hsub1 : ((lp * nq - u * lq * np : ℕ) : ℝ) =
          (lp : ℝ) * (nq : ℝ) - (u : ℝ) * (lq : ℝ) * (np : ℝ) := by
        rw [Nat.cast_sub hu_mul]; push_cast; ring
      have hpow_k : (k : ℝ) ^ (2 * r + 1) * (k : ℝ) ^ (2 * m - 2 - 2 * r) =
          (k : ℝ) ^ (2 * m - 1) := by
        rw [← pow_add, show 2 * r + 1 + (2 * m - 2 - 2 * r) = 2 * m - 1 by omega]
      dsimp only [lam, nu, D4]
      push_cast [hsub1]
      have h1 : (k : ℝ) ^ (2 * r + 1) ≠ 0 := pow_ne_zero _ hk'
      have h2 : (k : ℝ) ^ (2 * m - 1) ≠ 0 := pow_ne_zero _ hk'
      rw [← hpow_k]; field_simp
    have hcap_diff :
        max 0 (((4 * r - 1 : ℕ) : ℝ) * ((2 * r).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * r)) -
          ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) =
        (((4 * r - 1) * (2 * r).factorial * k ^ (2 * m - 1 - 2 * r) - (2 * m).factorial : ℕ) : ℝ) /
          ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) := by
      have hpow_k : (k : ℝ) ^ (2 * r) * (k : ℝ) ^ (2 * m - 1 - 2 * r) =
          (k : ℝ) ^ (2 * m - 1) := by
        rw [← pow_add, show 2 * r + (2 * m - 1 - 2 * r) = 2 * m - 1 by omega]
      have hden_pos : (0 : ℝ) < (d : ℝ) * (k : ℝ) ^ (2 * m - 1) := by positivity
      have heq_in :
          ((4 * r - 1 : ℕ) : ℝ) * ((2 * r).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * r)) -
            ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) =
          ((((4 * r - 1) * (2 * r).factorial * k ^ (2 * m - 1 - 2 * r) : ℕ) : ℝ) -
            (((2 * m).factorial : ℕ) : ℝ)) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) := by
        push_cast
        have h1 : (k : ℝ) ^ (2 * r) ≠ 0 := pow_ne_zero _ hk'
        have h2 : (k : ℝ) ^ (2 * m - 1) ≠ 0 := pow_ne_zero _ hk'
        rw [← hpow_k]; field_simp
      rw [heq_in, ← max_zero_nat_sub_cast]
      by_cases hnonneg : 0 ≤ (((4 * r - 1) * (2 * r).factorial * k ^ (2 * m - 1 - 2 * r) : ℕ) : ℝ) -
          (((2 * m).factorial : ℕ) : ℝ)
      · rw [max_eq_right (div_nonneg hnonneg (le_of_lt hden_pos)), max_eq_right hnonneg]
      · push Not at hnonneg
        rw [max_eq_left (div_nonpos_of_nonpos_of_nonneg (le_of_lt hnonneg) (le_of_lt hden_pos)),
            max_eq_left (le_of_lt hnonneg), zero_div]
    have hpartB :
        nu * (max 0 (((4 * r - 1 : ℕ) : ℝ) * ((2 * r).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * r)) -
          ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) * ((u : ℝ) - 1 / 2) ^ 2 / 2) =
        ((((4 * r - 1) * (2 * r).factorial * k ^ (2 * m - 1 - 2 * r) - (2 * m).factorial) *
          (2 * u - 1) ^ 2 * (lq ^ 2 * np ^ 2) : ℕ) : ℝ) / (D4 : ℝ) := by
      rw [hcap_diff]
      have hu2 : ((2 * u - 1 : ℕ) : ℝ) = 2 * (u : ℝ) - 1 := by
        rw [Nat.cast_sub (by have := hu_bd.1; omega)]; push_cast; ring
      dsimp only [nu, D4]
      push_cast [hu2]
      have h2 : (k : ℝ) ^ (2 * m - 1) ≠ 0 := pow_ne_zero _ hk'
      field_simp; ring
    have hsplit : nu * ((lam / nu - (u : ℝ)) * (survA k (2 * r) - survA k (2 * r + 2)) +
        max 0 (((4 * r - 1 : ℕ) : ℝ) * ((2 * r).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * r)) -
          ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) * ((u : ℝ) - 1 / 2) ^ 2 / 2) =
        nu * ((lam / nu - (u : ℝ)) * (survA k (2 * r) - survA k (2 * r + 2))) +
        nu * (max 0 (((4 * r - 1 : ℕ) : ℝ) * ((2 * r).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * r)) -
          ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) * ((u : ℝ) - 1 / 2) ^ 2 / 2) := by
      ring
    rw [hsplit, hpartA, hpartB, ← add_div]
    congr 1
    dsimp only [r4BucketNum, r, u]
    push_cast; rfl
  -- Assemble the full identity exc d = ((pos4 : ℝ) - (neg4 : ℝ)) / (D4 : ℝ)!
  have htop :
      1 - lam + nu * (((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) *
        (lam / nu - 1 / 2) ^ 2 / 2) =
      (((D4 : ℝ) + ((2 * m).factorial : ℝ) * ((2 * lp * nq - lq * np : ℕ) : ℝ) ^ 2) - (neg4 : ℝ)) /
        (D4 : ℝ) := by
    have hsub : ((2 * lp * nq - lq * np : ℕ) : ℝ) =
        2 * (lp : ℝ) * (nq : ℝ) - (lq : ℝ) * (np : ℝ) := by
      rw [Nat.cast_sub hs_half]; push_cast; ring
    dsimp only [lam, nu, D4, neg4]
    push_cast [hsub]
    have hk2m : (k : ℝ) ^ (2 * m - 1) ≠ 0 := pow_ne_zero _ hk'
    field_simp; ring
  have h_id :
      1 - lam + nu * (
        ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) * (lam / nu - 1 / 2) ^ 2 / 2 +
        ∑ i ∈ Finset.range (m - 1),
          ((lam / nu - (r4U k m lp lq np nq d i : ℝ)) *
            (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) +
           max 0 (((4 * (i + 1) - 1 : ℕ) : ℝ) * ((2 * (i + 1)).factorial : ℝ) /
               ((d : ℝ) * (k : ℝ) ^ (2 * (i + 1))) -
             ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) *
             ((r4U k m lp lq np nq d i : ℝ) - 1 / 2) ^ 2 / 2)) =
      ((pos4 : ℝ) - (neg4 : ℝ)) / (D4 : ℝ) := by
    have hrew :
        1 - lam + nu * (
          ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) * (lam / nu - 1 / 2) ^ 2 / 2 +
          ∑ i ∈ Finset.range (m - 1),
            ((lam / nu - (r4U k m lp lq np nq d i : ℝ)) *
              (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) +
             max 0 (((4 * (i + 1) - 1 : ℕ) : ℝ) * ((2 * (i + 1)).factorial : ℝ) /
                 ((d : ℝ) * (k : ℝ) ^ (2 * (i + 1))) -
               ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) *
               ((r4U k m lp lq np nq d i : ℝ) - 1 / 2) ^ 2 / 2)) =
        (1 - lam + nu * (((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) *
          (lam / nu - 1 / 2) ^ 2 / 2)) +
        ∑ i ∈ Finset.range (m - 1),
          nu * ((lam / nu - (r4U k m lp lq np nq d i : ℝ)) *
            (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) +
           max 0 (((4 * (i + 1) - 1 : ℕ) : ℝ) * ((2 * (i + 1)).factorial : ℝ) /
               ((d : ℝ) * (k : ℝ) ^ (2 * (i + 1))) -
             ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) *
             ((r4U k m lp lq np nq d i : ℝ) - 1 / 2) ^ 2 / 2) := by
      rw [mul_add, Finset.mul_sum]; ring
    rw [hrew, htop, Finset.sum_congr rfl hbucket, ← Finset.sum_div, ← add_div]
    congr 1
    dsimp only [pos4]
    rw [r4InnerSum_eq]
    push_cast; ring
  rw [h_id]
  have hdef : r4LayerCeil k m lp lq np nq d =
      if pos4 ≤ neg4 then 0 else ((pos4 - neg4) * 1000000 + D4 - 1) / D4 := by
    unfold r4LayerCeil; rw [if_neg (by omega)]
  rw [hdef]
  by_cases hpn : pos4 ≤ neg4
  · rw [if_pos hpn, Nat.cast_zero, zero_div]
    apply max_le le_rfl
    apply div_nonpos_of_nonpos_of_nonneg _ (Nat.cast_nonneg _)
    have : (pos4 : ℝ) ≤ (neg4 : ℝ) := by exact_mod_cast hpn
    linarith
  · rw [if_neg hpn]
    have hle_nat := nat_le_ceil_div_mul (a := (pos4 - neg4) * 1000000) (b := D4) hD4_pos
    have hle_r : (((pos4 - neg4) * 1000000 : ℕ) : ℝ) ≤
        ((((pos4 - neg4) * 1000000 + D4 - 1) / D4 : ℕ) : ℝ) * (D4 : ℝ) := by
      exact_mod_cast hle_nat
    have hsub_r : ((pos4 - neg4 : ℕ) : ℝ) = (pos4 : ℝ) - (neg4 : ℝ) := Nat.cast_sub (by omega)
    rw [Nat.cast_mul, hsub_r] at hle_r
    have hD4_r : (0 : ℝ) < (D4 : ℝ) := Nat.cast_pos.mpr hD4_pos
    apply max_le (by positivity)
    rw [div_le_div_iff₀ hD4_r (by norm_num)]
    linarith

private lemma checkR4Cert_sound {n k m lp lq np nq : ℕ}
    (hc : checkR4Cert n k m lp lq np nq = true) (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  simp only [checkR4Cert, Bool.and_eq_true, decide_eq_true_eq] at hc
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨hk, hkn⟩, hm⟩, hmk⟩, hlp⟩, hlq⟩, hnp⟩, hnq⟩, hsh⟩, hs1⟩, hmain_nat⟩ := hc
  set lam : ℝ := (lp : ℝ) / (lq : ℝ)
  set nu : ℝ := (np : ℝ) / (nq : ℝ)
  have hlq_pos : (0 : ℝ) < (lq : ℝ) := Nat.cast_pos.mpr (by omega)
  have hnp_pos : (0 : ℝ) < (np : ℝ) := Nat.cast_pos.mpr (by omega)
  have hnq_pos : (0 : ℝ) < (nq : ℝ) := Nat.cast_pos.mpr (by omega)
  have hlam_pos : 0 < lam := div_pos (Nat.cast_pos.mpr (by omega)) hlq_pos
  have hnu_pos : 0 < nu := div_pos hnp_pos hnq_pos
  have hs_ge : 1 / 2 ≤ lam / nu := by
    dsimp only [lam, nu]
    rw [div_div_div_eq, div_le_div_iff₀ (by norm_num) (by positivity)]
    have h : (lq : ℝ) * (np : ℝ) ≤ 2 * (lp : ℝ) * (nq : ℝ) := by exact_mod_cast hsh
    linarith
  have hu_bd : ∀ d ∈ Finset.Icc k n, ∀ i < m - 1,
      1 / 2 ≤ (r4U k m lp lq np nq d i : ℝ) ∧ (r4U k m lp lq np nq d i : ℝ) ≤ lam / nu := by
    intro d _ i _
    have hb := r4U_bounds k m lp lq np nq d hs1 i
    have hb1_r : (1 : ℝ) ≤ (r4U k m lp lq np nq d i : ℝ) := by
      simpa using (Nat.cast_le (α := ℝ)).mpr hb.1
    refine ⟨by linarith, ?_⟩
    have hmul : r4U k m lp lq np nq d i * (lq * np) ≤ lp * nq :=
      (Nat.mul_le_mul_right _ hb.2).trans (Nat.div_mul_le_self _ _)
    dsimp only [lam, nu]
    rw [div_div_div_eq, le_div_iff₀ (by positivity)]
    have h : (r4U k m lp lq np nq d i : ℝ) * ((lq : ℝ) * (np : ℝ)) ≤ (lp : ℝ) * (nq : ℝ) := by
      exact_mod_cast hmul
    linarith
  have hu_mono : ∀ d ∈ Finset.Icc k n, ∀ i, i + 1 < m - 1 →
      (r4U k m lp lq np nq d i : ℝ) ≤ (r4U k m lp lq np nq d (i + 1) : ℝ) := fun d _ i _ => by
    exact_mod_cast r4U_mono k m lp lq np nq d hs1 i
  have hbd := zw_linf_legendre_bound O v0 hk hm hmk hlam_pos hnu_pos hs_ge
    (fun d i => (r4U k m lp lq np nq d i : ℝ)) hu_bd hu_mono
  set S_B1 := sumChooseLoop n (fun d => if 1 ≤ d then 1 else 0) k 0 1 0
  set S_G_Q := sumChooseLoop n (r4LayerCeil k m lp lq np nq) (n + 1) 0 1 0
  have hSB1 : ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) = (S_B1 : ℝ) := by
    dsimp only [S_B1]; rw [sumChooseLoop_zero, Nat.cast_sum]
    have hrange : Finset.range k = insert 0 (Finset.Ico 1 k) := by
      ext d; simp only [Finset.mem_range, Finset.mem_insert, Finset.mem_Ico]; omega
    rw [hrange, Finset.sum_insert (by simp)]
    simp only [show ¬ (1 ≤ 0) by omega, ↓reduceIte, mul_zero, zero_add, Nat.cast_zero]
    apply Finset.sum_congr rfl; intro d hd
    have hd1 : 1 ≤ d := (Finset.mem_Ico.mp hd).1
    simp [hd1]
  have hSG :
      ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) *
        max 0 (1 - lam + nu * (
          ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1)) * (lam / nu - 1 / 2) ^ 2 / 2 +
          ∑ i ∈ Finset.range (m - 1),
            ((lam / nu - (r4U k m lp lq np nq d i : ℝ)) *
              (survA k (2 * (i + 1)) - survA k (2 * (i + 1) + 2)) +
             max 0 (((4 * (i + 1) - 1 : ℕ) : ℝ) * ((2 * (i + 1)).factorial : ℝ) /
                 ((d : ℝ) * (k : ℝ) ^ (2 * (i + 1))) -
               ((2 * m).factorial : ℝ) / ((d : ℝ) * (k : ℝ) ^ (2 * m - 1))) *
               ((r4U k m lp lq np nq d i : ℝ) - 1 / 2) ^ 2 / 2))) ≤
      (S_G_Q : ℝ) / 1000000 := by
    calc _ ≤ ∑ d ∈ Finset.Icc k n, (n.choose d : ℝ) * ((r4LayerCeil k m lp lq np nq d : ℝ) / 1000000) := by
          apply Finset.sum_le_sum; intro d hd
          exact mul_le_mul_of_nonneg_left
            (r4LayerCeil_sound hk hm hmk (Finset.mem_Icc.mp hd).1 hlq hnp hnq hsh hs1)
            (Nat.cast_nonneg _)
      _ = (∑ d ∈ Finset.Icc k n, ((n.choose d * r4LayerCeil k m lp lq np nq d : ℕ) : ℝ)) / 1000000 := by
          rw [Finset.sum_div]; apply Finset.sum_congr rfl; intro d _; push_cast; ring
      _ = (S_G_Q : ℝ) / 1000000 := by
          congr 1; dsimp only [S_G_Q]; rw [sumChooseLoop_zero, Nat.cast_sum]
          apply Finset.sum_subset
          · intro d hd; rw [Finset.mem_Icc] at hd; rw [Finset.mem_range]; omega
          · intro d hd hnot
            have hlt : d < k := by rw [Finset.mem_range] at hd; rw [Finset.mem_Icc] at hnot; omega
            have hz : r4LayerCeil k m lp lq np nq d = 0 := by unfold r4LayerCeil; rw [if_pos hlt]
            simp [hz]
  have hB_sum : ∑ d ∈ Finset.Ico 1 k, (n.choose d : ℝ) * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) =
      (S_B1 : ℝ) * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) := by
    rw [← Finset.sum_mul, hSB1]
  have h2n : ((2 ^ n - 1 : ℕ) : ℝ) = (2 ^ n : ℝ) - 1 := by
    rw [Nat.cast_sub (Nat.one_le_pow n 2 (by omega))]; push_cast; ring
  have hnat_r :
      ((1000 : ℝ) ^ n) * (
        (lp : ℝ) * ((2 * m - 1 : ℕ) : ℝ) * (nq : ℝ) * 1000000 +
        (np : ℝ) * (m : ℝ) * ((2 ^ n : ℝ) - 1) * (lq : ℝ) * 1000000 +
        (S_B1 : ℝ) * ((lq : ℝ) + (lp : ℝ) * ((2 * m - 1 : ℕ) : ℝ)) * (nq : ℝ) * 1000000 +
        (S_G_Q : ℝ) * (lq : ℝ) * (nq : ℝ)) ≤
      (lq : ℝ) * (nq : ℝ) * 1000000 * ((1799 : ℝ) ^ n) := by
    have h0 : (((1000 ^ n) * (
        lp * (2 * m - 1) * nq * 1000000 +
        np * m * (2 ^ n - 1) * lq * 1000000 +
        S_B1 * (lq + lp * (2 * m - 1)) * nq * 1000000 +
        S_G_Q * lq * nq) : ℕ) : ℝ) ≤ ((lq * nq * 1000000 * (1799 ^ n) : ℕ) : ℝ) := by
      exact_mod_cast hmain_nat
    push_cast [h2n] at h0; linarith
  have hden_pos : (0 : ℝ) < (lq : ℝ) * (nq : ℝ) * 1000000 * ((1000 : ℝ) ^ n) := by positivity
  have hmain_r :
      lam * ((2 * m - 1 : ℕ) : ℝ) + nu * (m : ℝ) * ((2 ^ n : ℝ) - 1) +
      (S_B1 : ℝ) * (1 + lam * ((2 * m - 1 : ℕ) : ℝ)) + (S_G_Q : ℝ) / 1000000 ≤
      ((1799 : ℝ) / 1000) ^ n := by
    dsimp only [lam, nu]
    have hlq_ne : (lq : ℝ) ≠ 0 := ne_of_gt hlq_pos
    have hnq_ne : (nq : ℝ) ≠ 0 := ne_of_gt hnq_pos
    have h1000_ne : ((1000 : ℝ) ^ n) ≠ 0 := by positivity
    rw [div_pow (1799 : ℝ) 1000 n, ← mul_le_mul_iff_left₀ hden_pos]
    have hLHS :
        (((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ) +
         ((np : ℝ) / (nq : ℝ)) * (m : ℝ) * ((2 ^ n : ℝ) - 1) +
         (S_B1 : ℝ) * (1 + ((lp : ℝ) / (lq : ℝ)) * ((2 * m - 1 : ℕ) : ℝ)) +
         (S_G_Q : ℝ) / 1000000) * ((lq : ℝ) * (nq : ℝ) * 1000000 * ((1000 : ℝ) ^ n)) =
        ((1000 : ℝ) ^ n) * (
          (lp : ℝ) * ((2 * m - 1 : ℕ) : ℝ) * (nq : ℝ) * 1000000 +
          (np : ℝ) * (m : ℝ) * ((2 ^ n : ℝ) - 1) * (lq : ℝ) * 1000000 +
          (S_B1 : ℝ) * ((lq : ℝ) + (lp : ℝ) * ((2 * m - 1 : ℕ) : ℝ)) * (nq : ℝ) * 1000000 +
          (S_G_Q : ℝ) * (lq : ℝ) * (nq : ℝ)) := by
      field_simp
    have hRHS :
        ((1799 : ℝ) ^ n / (1000 : ℝ) ^ n) * ((lq : ℝ) * (nq : ℝ) * 1000000 * ((1000 : ℝ) ^ n)) =
        (lq : ℝ) * (nq : ℝ) * 1000000 * ((1799 : ℝ) ^ n) := by
      field_simp
    rw [hLHS, hRHS]; exact hnat_r
  rw [hB_sum] at hbd
  linarith

/-! ### Checker for Regime 5 (`n = 88..449`, Closed-Form L∞ Bound) -/

private def checkR5Cert (n k m : ℕ) : Bool :=
  decide (1 ≤ k) && decide (1 ≤ m) && decide (2 * m ≤ k) && decide (n < 1024) &&
  let P := survNum k (2 * m)
  let S_B := sumChooseLoop n (fun _ => 1) k 0 1 0
  decide (0 < P) &&
  decide (fastPowAux 1000 10 n * (P * (P + 2 * (2 * m - 1) * k ^ (2 * m - 1)) * S_B +
    (2 * m) * (2 * m).factorial * k ^ (2 * m - 2) * fastPowAux 2 10 n) ≤
    P ^ 2 * fastPowAux 1799 10 n)

private lemma checkR5Cert_sound {n k m : ℕ} (hc : checkR5Cert n k m = true)
    (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  simp only [checkR5Cert, Bool.and_eq_true, decide_eq_true_eq] at hc
  obtain ⟨⟨⟨⟨hk, hm⟩, hmk⟩, hn1024⟩, hP_pos, hmain_fast⟩ := hc
  have hmain_nat :
      (1000 ^ n) * (survNum k (2 * m) * (survNum k (2 * m) + 2 * (2 * m - 1) * k ^ (2 * m - 1)) *
        sumChooseLoop n (fun _ => 1) k 0 1 0 +
      (2 * m) * (2 * m).factorial * k ^ (2 * m - 2) * 2 ^ n) ≤
      survNum k (2 * m) ^ 2 * 1799 ^ n := by
    have hlt : n < 2 ^ 10 := by omega
    rwa [fastPowAux_eq 1000 10 n hlt, fastPowAux_eq 2 10 n hlt,
         fastPowAux_eq 1799 10 n hlt] at hmain_fast
  set P := survNum k (2 * m)
  set S_B := sumChooseLoop n (fun _ => 1) k 0 1 0
  have hbd := closed_linf_bound O v0 hk hm hmk
  have hSB : ∑ d ∈ Finset.range k, (n.choose d : ℝ) = (S_B : ℝ) := by
    dsimp only [S_B]; rw [sumChooseLoop_zero, Nat.cast_sum]
    apply Finset.sum_congr rfl; intro d _; simp
  have hA : survA k (2 * m) = (P : ℝ) / ((k : ℝ) ^ (2 * m - 1)) :=
    survA_eq_survNum (by omega)
  rw [hSB, hA] at hbd
  refine hbd.trans ?_
  have hP_r : (0 : ℝ) < (P : ℝ) := Nat.cast_pos.mpr hP_pos
  have hk_r : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
  have hden_pos : (0 : ℝ) < (P : ℝ) ^ 2 * ((1000 : ℝ) ^ n) := by positivity
  rw [div_pow (1799 : ℝ) 1000 n, ← mul_le_mul_iff_left₀ hden_pos]
  have hP_ne : (P : ℝ) ≠ 0 := ne_of_gt hP_r
  have hk_ne : (k : ℝ) ≠ 0 := ne_of_gt hk_r
  have h1000_ne : ((1000 : ℝ) ^ n) ≠ 0 := by positivity
  have hpow_k : (k : ℝ) ^ (2 * m - 2) * (k : ℝ) ^ (2 * m) = ((k : ℝ) ^ (2 * m - 1)) ^ 2 := by
    rw [← pow_add, ← pow_mul, show 2 * m - 2 + 2 * m = (2 * m - 1) * 2 by omega]
  have hLHS :
      ((1 + 2 * ((2 * m - 1 : ℕ) : ℝ) / ((P : ℝ) / (k : ℝ) ^ (2 * m - 1))) * (S_B : ℝ) +
       ((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) /
         (((P : ℝ) / (k : ℝ) ^ (2 * m - 1)) ^ 2 * (k : ℝ) ^ (2 * m)) * (2 : ℝ) ^ n) *
        ((P : ℝ) ^ 2 * (1000 : ℝ) ^ n) =
      ((1000 : ℝ) ^ n) * (
        (P : ℝ) * ((P : ℝ) + 2 * ((2 * m - 1 : ℕ) : ℝ) * (k : ℝ) ^ (2 * m - 1)) * (S_B : ℝ) +
        ((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) * (k : ℝ) ^ (2 * m - 2) * (2 : ℝ) ^ n) := by
    have hk2m1 : (k : ℝ) ^ (2 * m - 1) ≠ 0 := pow_ne_zero _ hk_ne
    have hk2m : (k : ℝ) ^ (2 * m) ≠ 0 := pow_ne_zero _ hk_ne
    rw [div_pow]
    field_simp
    have hmul : ((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) * (2 : ℝ) ^ n *
        ((k : ℝ) ^ (2 * m - 1)) ^ 2 =
        ((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) * (k : ℝ) ^ (2 * m - 2) *
          (2 : ℝ) ^ n * (k : ℝ) ^ (2 * m) := by
      rw [← hpow_k]; ring
    linarith [show (1000 : ℝ) ^ n *
        ((P : ℝ) * ((P : ℝ) + 2 * ((2 * m - 1 : ℕ) : ℝ) * (k : ℝ) ^ (2 * m - 1)) * (S_B : ℝ) +
         ((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) * (k : ℝ) ^ (2 * m - 2) * (2 : ℝ) ^ n) *
        (k : ℝ) ^ (2 * m) =
        (1000 : ℝ) ^ n *
        ((P : ℝ) * ((P : ℝ) + 2 * ((2 * m - 1 : ℕ) : ℝ) * (k : ℝ) ^ (2 * m - 1)) * (S_B : ℝ) *
          (k : ℝ) ^ (2 * m) +
         ((2 * m : ℕ) : ℝ) * ((2 * m).factorial : ℝ) * (k : ℝ) ^ (2 * m - 2) * (2 : ℝ) ^ n *
          (k : ℝ) ^ (2 * m)) by ring]
  have hRHS :
      ((1799 : ℝ) ^ n / (1000 : ℝ) ^ n) * ((P : ℝ) ^ 2 * (1000 : ℝ) ^ n) =
      (P : ℝ) ^ 2 * (1799 : ℝ) ^ n := by
    field_simp
  rw [hLHS, hRHS]
  have h0 : (((1000 ^ n) * (P * (P + 2 * (2 * m - 1) * k ^ (2 * m - 1)) * S_B +
      (2 * m) * (2 * m).factorial * k ^ (2 * m - 2) * 2 ^ n) : ℕ) : ℝ) ≤
      ((P ^ 2 * 1799 ^ n : ℕ) : ℝ) := by
    exact_mod_cast hmain_nat
  push_cast at h0 ⊢
  exact h0

/-! ### Verified Certificate Tables (`n = 16..449`) -/

private def r2Certs : List (ℕ × ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) := [
  (2, 21, 10, 56222, 34077, 1209, 9367),
  (2, 2237, 999, 12284, 6609, 658, 5289),
  (2, 1935, 934, 134996, 71957, 976, 9955),
  (2, 2160, 997, 166063, 81349, 775, 8148),
  (3, 124, 53, 219129, 93478, 569, 6219),
  (3, 1621, 781, 37255, 17319, 189, 2480),
  (3, 2085, 968, 30719, 13321, 547, 7367)
]

private def r3CertsA : List (ℕ × ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) := [
  (4, 233, 115, 487793, 91656, 1, 37),
  (4, 1261, 599, 1123, 193, 1, 38),
  (4, 663, 352, 506612, 82721, 1, 53),
  (4, 563, 303, 335051, 56115, 1, 52),
  (4, 1819, 880, 14928, 1885, 1, 60),
  (4, 802, 365, 796100, 86321, 1, 63),
  (4, 15, 8, 483573, 57427, 1, 81),
  (5, 696, 329, 610731, 52936, 1, 93),
  (5, 1004, 475, 548546, 47511, 1, 93),
  (5, 1657, 862, 794507, 66613, 1, 122),
  (5, 1395, 704, 481452, 37205, 1, 127),
  (5, 1397, 629, 1401952, 80769, 1, 142),
  (5, 1773, 799, 1054143, 61288, 1, 141),
  (5, 1805, 886, 1538656, 83877, 1, 185),
  (5, 1308, 617, 1581167, 78205, 1, 193),
  (5, 1701, 797, 1990020, 98891, 1, 193),
  (6, 15, 7, 1453271, 60791, 1, 236)
]

private def r3CertsB : List (ℕ × ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) := [
  (6, 329, 157, 654569, 26488, 1, 262),
  (6, 1429, 634, 2959147, 98037, 1, 279),
  (6, 1987, 820, 2857520, 82209, 1, 291),
  (6, 593, 273, 2946673, 86905, 1, 364),
  (7, 2333, 1000, 3172524, 79535, 1, 382),
  (6, 1227, 541, 3636122, 95859, 1, 376),
  (7, 1013, 477, 113846, 2895, 1, 469),
  (7, 2329, 994, 4844903, 97520, 1, 504),
  (7, 1843, 804, 4019160, 85133, 1, 498),
  (7, 415, 167, 2824623, 50044, 1, 520),
  (7, 1087, 482, 733777, 13369, 1, 637),
  (7, 31, 13, 117975, 1873, 1, 660),
  (8, 2338, 961, 4792026, 73465, 1, 665),
  (8, 606, 263, 4858909, 69810, 1, 824),
  (8, 30, 13, 4214331, 61222, 1, 822),
  (8, 1549, 626, 4360831, 54004, 1, 853)
]

private def r4CertsA : List (ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) := [
  (14, 3, 2452, 885, 1, 1633),
  (14, 3, 1695, 593, 1, 1655),
  (15, 3, 1737, 638, 1, 2422),
  (15, 3, 2100, 767, 1, 2432),
  (15, 3, 2463, 878, 1, 2583),
  (15, 3, 2275, 778, 1, 2640),
  (16, 3, 1283, 469, 1, 3764),
  (16, 3, 1273, 448, 1, 3844),
  (16, 3, 2363, 804, 1, 4087),
  (16, 3, 2263, 765, 1, 4094),
  (17, 3, 1311, 472, 1, 5774),
  (17, 3, 2246, 791, 1, 6109),
  (17, 4, 2162, 683, 1, 9191),
  (17, 4, 2043, 634, 1, 9294),
  (17, 4, 859, 211, 1, 10090),
  (18, 4, 960, 307, 1, 14718)
]

private def r4CertsB : List (ℕ × ℕ × ℕ × ℕ × ℕ × ℕ) := [
  (18, 4, 2508, 755, 1, 15272),
  (18, 4, 263, 73, 1, 16064),
  (18, 4, 4059, 985, 1, 17053),
  (19, 4, 2959, 900, 1, 24365),
  (19, 4, 3496, 991, 1, 25527),
  (19, 4, 1112, 309, 1, 26040),
  (19, 4, 2179, 511, 1, 28543),
  (20, 4, 3323, 978, 1, 40246),
  (20, 4, 3797, 989, 1, 43466),
  (20, 4, 3049, 735, 1, 44894),
  (20, 4, 2493, 571, 1, 45938),
  (21, 4, 2467, 659, 1, 68106),
  (21, 4, 3424, 875, 1, 69768),
  (21, 4, 3424, 875, 1, 69869),
  (21, 4, 3374, 795, 1, 74475),
  (22, 4, 3419, 978, 1, 102000)
]

private def r5CertsA : List (ℕ × ℕ) := [
  (22, 4), (22, 4), (23, 4), (23, 4), (23, 4), (23, 4), (24, 4), (24, 4), (24, 4), (24, 4),
  (25, 4), (25, 4), (25, 4), (25, 4), (26, 4), (26, 4), (26, 5), (26, 5), (26, 5), (26, 5),
  (27, 5), (27, 5), (27, 5), (27, 5), (28, 5), (28, 5), (28, 5), (29, 5), (29, 5), (29, 5),
  (29, 5), (30, 5), (30, 5), (30, 5), (30, 5), (31, 5), (31, 5), (31, 5), (31, 6), (31, 6),
  (32, 5)
]

private def r5CertsB : List (ℕ × ℕ) := [
  (32, 6), (32, 6), (32, 6), (32, 6), (33, 6), (33, 6), (33, 6), (33, 6), (34, 6), (34, 6),
  (34, 6), (34, 6), (35, 6), (35, 6), (35, 6), (36, 6), (36, 6), (36, 6), (36, 6), (37, 6),
  (37, 6), (37, 6), (37, 7), (37, 7), (37, 7), (38, 7), (38, 7), (38, 7), (38, 7), (39, 7),
  (39, 7), (39, 7), (39, 7), (40, 7), (40, 7), (40, 7), (40, 7), (41, 7), (41, 7), (41, 7),
  (41, 7)
]

private def r5CertsC : List (ℕ × ℕ) := [
  (42, 7), (42, 7), (42, 7), (43, 7), (43, 7), (43, 7), (43, 8), (43, 8), (43, 8), (43, 8),
  (44, 8), (44, 8), (44, 8), (44, 8), (45, 8), (45, 8), (45, 8), (46, 8), (46, 8), (46, 8),
  (46, 8), (47, 8), (47, 8), (47, 8), (47, 8), (48, 8), (48, 8), (48, 8), (48, 9), (48, 9),
  (49, 8), (49, 8), (49, 9), (49, 9), (49, 9), (50, 9), (50, 9), (50, 9), (50, 9), (51, 9)
]

private def r5CertsD : List (ℕ × ℕ) := [
  (51, 9), (51, 9), (51, 9), (52, 9), (52, 9), (52, 9), (52, 9), (53, 9), (53, 9), (53, 9),
  (54, 9), (54, 9), (54, 9), (54, 9), (54, 10), (54, 10), (55, 9), (55, 10), (55, 10), (55, 10),
  (55, 10), (56, 10), (56, 10), (56, 10), (57, 10), (57, 10), (57, 10), (57, 10), (58, 10), (58, 10),
  (58, 10), (58, 10), (59, 10), (59, 10), (59, 10), (59, 10), (60, 10), (60, 10), (60, 10), (60, 11)
]

private lemma r2Certs_ok :
    checkListFrom (fun n c => checkL2Cert 1 2 1 n c.1 c.2.1 c.2.2.1 c.2.2.2.1 c.2.2.2.2.1
      c.2.2.2.2.2.1 c.2.2.2.2.2.2) 16 r2Certs = true := by decide

private lemma r3CertsA_ok :
    checkListFrom (fun n c => checkL2Cert 2 42 3 n c.1 c.2.1 c.2.2.1 c.2.2.2.1 c.2.2.2.2.1
      c.2.2.2.2.2.1 c.2.2.2.2.2.2) 23 r3CertsA = true := by decide

private lemma r3CertsB_ok :
    checkListFrom (fun n c => checkL2Cert 2 42 3 n c.1 c.2.1 c.2.2.1 c.2.2.2.1 c.2.2.2.2.1
      c.2.2.2.2.2.1 c.2.2.2.2.2.2) 40 r3CertsB = true := by decide

private lemma r4CertsA_ok :
    checkListFrom (fun n c => checkR4Cert n c.1 c.2.1 c.2.2.1 c.2.2.2.1 c.2.2.2.2.1
      c.2.2.2.2.2) 56 r4CertsA = true := by decide

private lemma r4CertsB_ok :
    checkListFrom (fun n c => checkR4Cert n c.1 c.2.1 c.2.2.1 c.2.2.2.1 c.2.2.2.2.1
      c.2.2.2.2.2) 72 r4CertsB = true := by decide

private lemma r5CertsA_ok :
    checkListFrom (fun n c => checkR5Cert n c.1 c.2) 88 r5CertsA = true := by decide

private lemma r5CertsB_ok :
    checkListFrom (fun n c => checkR5Cert n c.1 c.2) 129 r5CertsB = true := by decide

private lemma r5CertsC_ok :
    checkListFrom (fun n c => checkR5Cert n c.1 c.2) 170 r5CertsC = true := by decide

private lemma r5CertsD_ok :
    checkListFrom (fun n c => checkR5Cert n c.1 c.2) 210 r5CertsD = true := by decide

private lemma r5Range1_ok :
    checkRangeFrom (fun n => checkR5Cert n ((6 * n + 24) / 25) ((n + 24) / 25)) 250 50 = true := by
  decide

private lemma r5Range2_ok :
    checkRangeFrom (fun n => checkR5Cert n ((6 * n + 24) / 25) ((n + 24) / 25)) 300 50 = true := by
  decide

set_option maxRecDepth 2000 in
private lemma r5Range3_ok :
    checkRangeFrom (fun n => checkR5Cert n ((6 * n + 24) / 25) ((n + 24) / 25)) 350 50 = true := by
  decide

set_option maxRecDepth 2000 in
private lemma r5Range4_ok :
    checkRangeFrom (fun n => checkR5Cert n ((6 * n + 24) / 25) ((n + 24) / 25)) 400 50 = true := by
  decide

private lemma bound_regime2 {n : ℕ} (h1 : 16 ≤ n) (h2 : n ≤ 22) (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  obtain ⟨c, hc⟩ := checkListFrom_sound _ 16 r2Certs r2Certs_ok n h1 (by simp [r2Certs]; omega)
  exact checkL2Cert_t2_sound hc O v0

private lemma bound_regime3 {n : ℕ} (h1 : 23 ≤ n) (h2 : n ≤ 55) (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  by_cases hmid : n ≤ 39
  · obtain ⟨c, hc⟩ := checkListFrom_sound _ 23 r3CertsA r3CertsA_ok n h1 (by simp [r3CertsA]; omega)
    exact checkL2Cert_t4_sound hc O v0
  · obtain ⟨c, hc⟩ := checkListFrom_sound _ 40 r3CertsB r3CertsB_ok n (by omega) (by simp [r3CertsB]; omega)
    exact checkL2Cert_t4_sound hc O v0

private lemma bound_regime4 {n : ℕ} (h1 : 56 ≤ n) (h2 : n ≤ 87) (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  by_cases hmid : n ≤ 71
  · obtain ⟨c, hc⟩ := checkListFrom_sound _ 56 r4CertsA r4CertsA_ok n h1 (by simp [r4CertsA]; omega)
    exact checkR4Cert_sound hc O v0
  · obtain ⟨c, hc⟩ := checkListFrom_sound _ 72 r4CertsB r4CertsB_ok n (by omega) (by simp [r4CertsB]; omega)
    exact checkR4Cert_sound hc O v0

private lemma bound_regime5 {n : ℕ} (h1 : 88 ≤ n) (h2 : n ≤ 449) (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  by_cases ha : n ≤ 128
  · obtain ⟨c, hc⟩ := checkListFrom_sound _ 88 r5CertsA r5CertsA_ok n h1 (by simp [r5CertsA]; omega)
    exact checkR5Cert_sound hc O v0
  · by_cases hb : n ≤ 169
    · obtain ⟨c, hc⟩ := checkListFrom_sound _ 129 r5CertsB r5CertsB_ok n (by omega) (by simp [r5CertsB]; omega)
      exact checkR5Cert_sound hc O v0
    · by_cases hc_le : n ≤ 209
      · obtain ⟨c, hc⟩ := checkListFrom_sound _ 170 r5CertsC r5CertsC_ok n (by omega) (by simp [r5CertsC]; omega)
        exact checkR5Cert_sound hc O v0
      · by_cases hd : n ≤ 249
        · obtain ⟨c, hc⟩ := checkListFrom_sound _ 210 r5CertsD r5CertsD_ok n (by omega) (by simp [r5CertsD]; omega)
          exact checkR5Cert_sound hc O v0
        · by_cases he : n ≤ 299
          · exact checkR5Cert_sound (checkRangeFrom_sound _ 250 50 r5Range1_ok n (by omega) (by omega)) O v0
          · by_cases hf : n ≤ 349
            · exact checkR5Cert_sound (checkRangeFrom_sound _ 300 50 r5Range2_ok n (by omega) (by omega)) O v0
            · by_cases hg : n ≤ 399
              · exact checkR5Cert_sound (checkRangeFrom_sound _ 350 50 r5Range3_ok n (by omega) (by omega)) O v0
              · exact checkR5Cert_sound (checkRangeFrom_sound _ 400 50 r5Range4_ok n (by omega) (by omega)) O v0

theorem bound_all_n (n : ℕ) (O : AUSO n) (v0 : Cube n) :
    expSteps O v0 ≤ ((1799 : ℝ) / 1000) ^ n := by
  by_cases h1 : n ≤ 15
  · exact bound_regime1 h1 O v0
  · by_cases h2 : n ≤ 22
    · exact bound_regime2 (by omega) h2 O v0
    · by_cases h3 : n ≤ 55
      · exact bound_regime3 (by omega) h3 O v0
      · by_cases h4 : n ≤ 87
        · exact bound_regime4 (by omega) h4 O v0
        · by_cases h5 : n ≤ 449
          · exact bound_regime5 (by omega) h5 O v0
          · exact bound_regime6 (by omega) O v0

end RandomEdgeAUSOProof

/-! ## Section 7: Final Main Theorem -/

namespace Bio

theorem random_edge_auso_semismooth_fitness_landscape.proof :
    (∃ c α : ℝ, 0 < c ∧ 1 / 2 < α ∧ ∀ᶠ n : ℕ in Filter.atTop,
      ∃ O : RandomEdgeAUSO.AUSO n, ∃ v : RandomEdgeAUSO.Cube n,
        (2 : ℝ) ^ (c * (n : ℝ) ^ α) ≤ RandomEdgeAUSO.expSteps O v) ∨
    (∃ c : ℝ, 1 < c ∧ c < 9 / 5 ∧ ∀ n : ℕ, ∀ O : RandomEdgeAUSO.AUSO n,
      ∀ v : RandomEdgeAUSO.Cube n, RandomEdgeAUSO.expSteps O v ≤ c ^ n) :=
  Or.inr ⟨(1799 : ℝ) / 1000, by norm_num, by norm_num, RandomEdgeAUSOProof.bound_all_n⟩

end Bio

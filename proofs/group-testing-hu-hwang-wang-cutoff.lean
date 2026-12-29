import Mathlib
import Statements.«group-testing-hu-hwang-wang-cutoff»

/-!
# Individual testing is optimal for `n ≤ (218/83) d`

`218/83 = 2.6265… > 21/8`. Outline:

* `Sep k F`: some adaptive strategy with `k` further tests tells the members of `F` apart.
* `Sep.leu` (after Leu): if `k` tests suffice when a pool with at least two items is known to be positive, then `k - 1` suffice
  when one item of it is known to be positive. The induction carries all other information as a predicate on the items outside the pool.
* `Sep.step`: if `t ≤ n - 2` tests suffice for `d` positives among `n` items, then `t - 2` tests suffice for
  `d - 1` positives among `n - 1` items.
* `Sep.hhw`: iterating and counting leaves gives the Hu-Hwang-Wang inequality `4 ^ l * C(n - l, d - l) ≤ 2 ^ t`, `l < d`.
* `num`: for `d < n ≤ (218/83) d` some `l < d` violates it with `t = n - 2`: 83 small cases at `n = ⌊218 d / 83⌋` with
  `l = d / 2`, the Vandermonde block `2 ^ 218 ≤ 4 ^ 41 * C(177, 42)` for larger `d`, and monotonicity in `n`.

The inequality is due to Hu, Hwang and Wang, *A boundary problem for group testing* (1981). A Lean proof
of the cutoff `133/50` for another form of the statement is in pull request #163 (AkiRA-COM-FP), and #92 (NickPlaysCrypto)
gives a computer-assisted proof of `27/10`; this file was written independently of both.
-/

namespace GT

theorem choose_block (a b p q : ℕ) : a.choose p * b.choose q ≤ (a + b).choose (p + q) := by
  rw [Nat.add_choose_eq]
  exact Finset.single_le_sum (f := fun ij : ℕ × ℕ ↦ a.choose ij.1 * b.choose ij.2) (a := (p, q)) (fun _ _ ↦ Nat.zero_le _) (by simp)

theorem num_block : 2 ^ 218 ≤ 4 ^ 41 * Nat.choose 177 42 := by
  simp only [Nat.choose_eq_descFactorial_div_factorial]
  norm_num [Nat.descFactorial, Nat.factorial]

/-- Along `n = ⌊218 d / 83⌋`: 83 small cases, then one Vandermonde block `(83, 218, 41)`. -/
theorem num_top : ∀ d : ℕ, 0 < d → ∃ l < d, 2 ^ (218 * d / 83 - 2) < 4 ^ l * (218 * d / 83 - l).choose (d - l)
  | d, hd => by
    by_cases h : d ≤ 83
    · refine ⟨d / 2, by omega, ?_⟩
      have : ∀ d < 84, 0 < d → 2 ^ (218 * d / 83 - 2) * (d - d / 2).factorial < 4 ^ (d / 2) * (218 * d / 83 - d / 2).descFactorial (d - d / 2) := by
        decide +kernel
      have := this d (by omega) hd
      rw [Nat.descFactorial_eq_factorial_mul_choose] at this
      exact lt_of_mul_lt_mul_right (this.trans_eq (by rw [mul_assoc, mul_comm (Nat.choose _ _)])) (Nat.zero_le _)
    · obtain ⟨e, rfl⟩ := Nat.exists_eq_add_of_lt (not_le.1 h)
      obtain ⟨l, hl, h⟩ := num_top (e + 1) (by omega)
      refine ⟨l + 41, by omega, ?_⟩
      have := choose_block (218 * (e + 1) / 83 - l) 177 (e + 1 - l) 42
      rw [show 218 * (83 + e + 1) / 83 - 2 = 218 * (e + 1) / 83 - 2 + 218 by omega, pow_add, pow_add,
        show 218 * (83 + e + 1) / 83 - (l + 41) = 218 * (e + 1) / 83 - l + 177 by omega, show 83 + e + 1 - (l + 41) = e + 1 - l + 42 by omega]
      calc _ < _ := Nat.mul_lt_mul_of_lt_of_le h num_block (lt_of_lt_of_le (by positivity) num_block)
        _ = 4 ^ l * 4 ^ 41 * ((218 * (e + 1) / 83 - l).choose (e + 1 - l) * Nat.choose 177 42) := by ring
        _ ≤ _ := Nat.mul_le_mul_left _ this

theorem num_down {d l m : ℕ} (hm : 2 * d ≤ m) (hd : 0 < d) (hl : l < d) : ∀ k, 2 ^ (m + k - 2) < 4 ^ l * (m + k - l).choose (d - l) →
    2 ^ (m - 2) < 4 ^ l * (m - l).choose (d - l)
  | 0, h => h
  | k + 1, h => by
    refine num_down hm hd hl k ?_
    have h1 := Nat.choose_mul_succ_eq (m + k - l) (d - l)
    have h2 : (m + k - l + 1).choose (d - l) ≤ 2 * (m + k - l).choose (d - l) := by
      refine Nat.le_of_mul_le_mul_right (c := m + k - l + 1 - (d - l)) (h1.symm.trans_le ?_) (by omega)
      rw [mul_comm 2, mul_assoc]
      exact Nat.mul_le_mul_left _ (by omega)
    rw [show m + (k + 1) - 2 = m + k - 2 + 1 by omega, show m + (k + 1) - l = m + k - l + 1 by omega, pow_succ] at h
    have := Nat.mul_le_mul_left (4 ^ l) h2
    linarith

theorem num {d n : ℕ} (hd : 0 < d) (hn : d < n) (h : 83 * n ≤ 218 * d) : ∃ l < d, 2 ^ (n - 2) < 4 ^ l * (n - l).choose (d - l) := by
  by_cases h2 : 2 * d ≤ n
  · obtain ⟨l, hl, h1⟩ := num_top d hd
    obtain ⟨k, hk⟩ := Nat.exists_eq_add_of_le (show n ≤ 218 * d / 83 by omega)
    exact ⟨l, hl, num_down h2 hd hl k (hk ▸ h1)⟩
  · refine ⟨d - 1, by omega, ?_⟩
    rw [show d - (d - 1) = 1 by omega, Nat.choose_one_right, show 4 = 2 ^ 2 by rfl, ← pow_mul]
    calc 2 ^ (n - 2) ≤ 2 ^ (2 * (d - 1)) := Nat.pow_le_pow_right (by omega) (by omega)
      _ < _ := lt_mul_of_one_lt_right (by positivity) (by omega)


/-- `k` further tests can separate all members of `F`. -/
def Sep {α : Type*} [DecidableEq α] : ℕ → Set (Finset α) → Prop
  | 0, F => F.Subsingleton
  | k + 1, F => ∃ s : Finset α, Sep k {D ∈ F | (s ∩ D).Nonempty} ∧ Sep k {D ∈ F | ¬(s ∩ D).Nonempty}

theorem Sep.pull {α : Type*} [DecidableEq α] {φ : Finset α → Finset α} (hφ : ∀ s : Finset α, (∃ s' : Finset α, ∀ D, (s ∩ φ D).Nonempty ↔ (s' ∩ D).Nonempty) ∨
    ∀ D, (s ∩ φ D).Nonempty) : ∀ {k F G}, Sep k G → Set.InjOn φ F → Set.MapsTo φ F G → Sep k F
  | 0, _, _, h, hi, hm => fun _ ha _ hb ↦ hi ha hb (h (hm ha) (hm hb))
  | k + 1, F, G, ⟨s, hp, hn⟩, hi, hm => by
    rcases hφ s with ⟨s', hs⟩ | hs
    · exact ⟨s', hp.pull hφ (hi.mono fun _ h ↦ h.1) fun D hD ↦ And.intro (hm hD.1) ((hs D).2 hD.2),
        hn.pull hφ (hi.mono fun _ h ↦ h.1) fun D hD ↦ And.intro (hm hD.1) fun h ↦ hD.2 ((hs D).1 h)⟩
    · exact ⟨∅, hp.pull hφ (hi.mono fun _ h ↦ h.1) fun D hD ↦ And.intro (hm hD.1) (hs D),
        hp.pull hφ (hi.mono fun _ h ↦ h.1) fun D hD ↦ And.intro (hm hD.1) (hs D)⟩

theorem Sep.mono {α : Type*} [DecidableEq α] {k} {F G : Set (Finset α)} (hG : Sep k G) (h : F ⊆ G) : Sep k F :=
  hG.pull (φ := id) (fun s ↦ .inl ⟨s, fun _ ↦ .rfl⟩) (Set.injOn_id _) h

theorem Sep.le {α : Type*} [DecidableEq α] {k m} {F : Set (Finset α)} (h : Sep k F) (hkm : k ≤ m) : Sep m F :=
  Nat.le_induction h (fun _ _ h ↦ ⟨∅, h.mono fun _ h ↦ h.1, h.mono fun _ h ↦ h.1⟩) m hkm

theorem Sep.ncard_le {α : Type*} [DecidableEq α] [Finite α] : ∀ {k} {F : Set (Finset α)}, Sep k F → F.ncard ≤ 2 ^ k
  | 0, _, h => Set.ncard_le_one_iff_subsingleton.2 h
  | k + 1, F, ⟨s, hp, hn⟩ => by
    rw [← Set.inter_union_compl F {D | (s ∩ D).Nonempty}, pow_succ, mul_two]
    exact (Set.ncard_union_le _ _).trans (add_le_add hp.ncard_le hn.ncard_le)

theorem insert_mem {α : Type*} [DecidableEq α] {G : Finset α} {d : ℕ} {Q : Finset α → Prop} {w : α} (hw : w ∈ G) {D : Finset α} (hD : D.card = d ∧ w ∉ D ∧ Q (D \ G)) :
    insert w D ∈ {D | D.card = d + 1 ∧ (G ∩ D).Nonempty ∧ Q (D \ G)} :=
  ⟨by rw [Finset.card_insert_of_notMem hD.2.1, hD.1], ⟨w, by simp [hw]⟩, by rw [Finset.insert_sdiff_of_mem _ hw]; exact hD.2.2⟩

theorem insert_inj' {α : Type*} [DecidableEq α] {x : α} {D E : Finset α} (hD : x ∉ D) (hE : x ∉ E) (h : insert x D = insert x E) : D = E := by
  rw [← Finset.erase_insert hD, h, Finset.erase_insert hE]

/-- The base case of Leu's lemma: one test `s` that misses `G` separates nothing new. -/
theorem leu_one {α : Type*} [DecidableEq α] {G s : Finset α} {x y : α} (hx : x ∈ G) (hy : y ∈ G) (hxy : y ≠ x) (hz : ∀ z ∈ s, z ∉ G) {d : ℕ} {Q : Finset α → Prop}
    (hQ : ∀ E E', Q E → Q E' → ∀ b ∈ E', Q (insert b E))
    (hp : {D ∈ {D | D.card = d + 1 ∧ (G ∩ D).Nonempty ∧ Q (D \ G)} | (s ∩ D).Nonempty}.Subsingleton)
    (hn : {D ∈ {D | D.card = d + 1 ∧ (G ∩ D).Nonempty ∧ Q (D \ G)} | ¬(s ∩ D).Nonempty}.Subsingleton) :
    {D | D.card = d ∧ x ∉ D ∧ Q (D \ G)}.Subsingleton := by
  have C {D E : Finset α} (hD : D.card = d ∧ x ∉ D ∧ Q (D \ G)) (hE : E.card = d ∧ x ∉ E ∧ Q (E \ G)) (h : (s ∩ D).Nonempty) : D = E := by
    by_contra hne
    obtain ⟨b, hbE, hbD⟩ := Finset.not_subset.1 fun h ↦ hne (Finset.eq_of_subset_of_card_le h (by omega)).symm
    have hi (w) : (s ∩ insert w D).Nonempty := h.mono (Finset.inter_subset_inter_left (Finset.subset_insert _ _))
    have h1 {w} (hw : w ∈ G) (hwD : w ∉ D) : w = x := by
      have := hp ⟨insert_mem hx hD, hi x⟩ ⟨insert_mem hw ⟨hD.1, hwD, hD.2.2⟩, hi w⟩
      exact (Finset.mem_insert.1 (this ▸ Finset.mem_insert_self w D)).resolve_right hwD
    have hyD : y ∈ D := by_contra fun h ↦ hxy (h1 hy h)
    have hbG : b ∉ G := fun h ↦ hE.2.1 (h1 h hbD ▸ hbE)
    have hyb : y ≠ b := fun h ↦ hbG (h ▸ hy)
    have hxb : x ≠ b := fun h ↦ hbG (h ▸ hx)
    have he : insert x (insert b (D.erase y)) \ G = insert b (D \ G) := by
      rw [Finset.insert_sdiff_of_mem _ hx, Finset.insert_sdiff_of_notMem _ hbG, Finset.erase_sdiff_comm, Finset.erase_eq_of_notMem (by simp [hy])]
    have h2 : y ∈ insert x (insert b (D.erase y)) := by
      rw [← @hp _ ⟨insert_mem hx hD, hi x⟩ (insert x (insert b (D.erase y))) ⟨⟨?_, ⟨x, ?_⟩, ?_⟩, ?_⟩]
      · simp [hyD]
      · rw [Finset.card_insert_of_notMem (by simp [hxb, hD.2.1]), Finset.card_insert_of_notMem (by simp [hbD]), Finset.card_erase_add_one hyD, hD.1]
      · simp [hx]
      · rw [he]
        exact hQ _ _ hD.2.2 hE.2.2 b (by simp [hbE, hbG])
      · obtain ⟨a, ha⟩ := h
        rw [Finset.mem_inter] at ha
        exact ⟨a, by simp [ha, show a ≠ y from fun h ↦ hz a ha.1 (h ▸ hy)]⟩
    simp [hxy, hyb] at h2
  intro D hD E hE
  by_cases h1 : (s ∩ D).Nonempty
  · exact C hD hE h1
  by_cases h2 : (s ∩ E).Nonempty
  · exact (C hE hD h2).symm
  have hx' (D : Finset α) (h : ¬(s ∩ D).Nonempty) : ¬(s ∩ insert x D).Nonempty := by
    rwa [Finset.inter_insert_of_notMem fun h ↦ hz x h hx]
  exact insert_inj' hD.2.1 hE.2.1 (hn ⟨insert_mem hx hD, hx' D h1⟩ ⟨insert_mem hx hE, hx' E h2⟩)

/-- Leu's pool lemma: knowing that a pool `G` with two items is positive saves no test over knowing one positive item. -/
theorem Sep.leu {α : Type*} [DecidableEq α] {G : Finset α} {x y : α} (hx : x ∈ G) (hy : y ∈ G) (hxy : y ≠ x) {d : ℕ} : ∀ {k} {Q : Finset α → Prop},
    (∀ E E', Q E → Q E' → ∀ b ∈ E', Q (insert b E)) →
    Sep k {D | D.card = d + 1 ∧ (G ∩ D).Nonempty ∧ Q (D \ G)} → Sep (k - 1) {D | D.card = d ∧ x ∉ D ∧ Q (D \ G)}
  | 0, Q, hQ, h => fun D hD E hE ↦ insert_inj' hD.2.1 hE.2.1 (h (insert_mem hx hD) (insert_mem hx hE))
  | k + 1, Q, hQ, ⟨s, hp, hn⟩ => by
    by_cases hz : ∃ z ∈ s, z ∈ G
    · obtain ⟨z, hzs, hzG⟩ := hz
      have hz {D : Finset α} (hD : x ∉ D) : z ∉ D.image (Equiv.swap x z) := by
        simpa [Equiv.swap_apply_eq_iff] using hD
      refine hp.pull (φ := fun D ↦ insert z (D.image (Equiv.swap x z))) (fun t ↦ ?_) (fun D hD E hE h ↦ ?_) fun D hD ↦ ⟨⟨?_, ?_, ?_⟩, z, ?_⟩
      · by_cases ht : z ∈ t
        · exact .inr fun D ↦ ⟨z, by simp [ht]⟩
        · refine .inl ⟨t.image (Equiv.swap x z), fun D ↦ ?_⟩
          rw [Finset.inter_insert_of_notMem ht]
          constructor <;> rintro ⟨a, ha⟩ <;> refine ⟨Equiv.swap x z a, ?_⟩ <;> simp only [Finset.mem_inter, Finset.mem_image] at ha ⊢
          · obtain ⟨h, b, hb, rfl⟩ := ha
            exact ⟨⟨_, h, rfl⟩, by simpa⟩
          · obtain ⟨⟨b, hb, rfl⟩, h⟩ := ha
            exact ⟨by simpa, _, h, rfl⟩
      · refine Finset.image_injective (Equiv.swap x z).injective ?_
        simpa only [Finset.erase_insert (hz hD.2.1), Finset.erase_insert (hz hE.2.1)] using congrArg (Finset.erase · z) h
      · rw [Finset.card_insert_of_notMem (hz hD.2.1), Finset.card_image_of_injective _ (Equiv.swap x z).injective, hD.1]
      · exact ⟨z, by simp [hzG]⟩
      · rw [Finset.insert_sdiff_of_mem _ hzG]
        convert hD.2.2 using 1
        ext a
        simp only [Finset.mem_sdiff, and_congr_left_iff, Finset.mem_image]
        intro ha
        have h1 : Equiv.swap x z a = a := Equiv.swap_apply_of_ne_of_ne (fun h ↦ ha (h ▸ hx)) fun h ↦ ha (h ▸ hzG)
        exact ⟨fun ⟨b, hb, h⟩ ↦ (Equiv.swap x z).injective (h.trans h1.symm) ▸ hb, fun h ↦ ⟨a, h, h1⟩⟩
      · simp [hzs]
    · simp only [not_exists, not_and] at hz
      have hs (D) : (s ∩ (D \ G)).Nonempty ↔ (s ∩ D).Nonempty := by
        rw [show s ∩ (D \ G) = s ∩ D by ext a; have := hz a; simp; tauto]
      cases k with
      | zero => exact leu_one hx hy hxy hz hQ hp hn
      | succ k =>
        have hp' := Sep.leu (Q := fun E ↦ Q E ∧ (s ∩ E).Nonempty) hx hy hxy (d := d) (fun E E' h h' b hb ↦ ⟨hQ E E' h.1 h'.1 b hb,
          h.2.mono (Finset.inter_subset_inter_left (Finset.subset_insert _ _))⟩) (hp.mono fun D hD ↦ ⟨⟨hD.1, hD.2.1, hD.2.2.1⟩, (hs D).1 hD.2.2.2⟩)
        have hn' := Sep.leu (Q := fun E ↦ Q E ∧ ¬(s ∩ E).Nonempty) hx hy hxy (d := d) (fun E E' h h' b hb ↦ ⟨hQ E E' h.1 h'.1 b hb, by
          rw [Finset.inter_insert_of_notMem fun hs ↦ h'.2 ⟨b, Finset.mem_inter.2 ⟨hs, hb⟩⟩]; exact h.2⟩)
          (hn.mono fun D hD ↦ ⟨⟨hD.1, hD.2.1, hD.2.2.1⟩, fun h ↦ hD.2.2.2 ((hs D).2 h)⟩)
        exact ⟨s, hp'.mono fun D hD ↦ ⟨hD.1.1, hD.1.2.1, hD.1.2.2, (hs D).2 hD.2⟩,
          hn'.mono fun D hD ↦ ⟨hD.1.1, hD.1.2.1, hD.1.2.2, fun h ↦ hD.2 ((hs D).1 h)⟩⟩

/-- The `d`-element subsets of `U`. -/
def Fam {α : Type*} (U : Finset α) (d : ℕ) : Set (Finset α) := {D | D ⊆ U ∧ D.card = d}

theorem Sep.transport {α : Type*} [DecidableEq α] [Fintype α] {k d : ℕ} {U V : Finset α} (hc : V.card = U.card) (h : Sep k (Fam U d)) : Sep k (Fam V d) := by
  rcases isEmpty_or_nonempty α with hα | hα
  · rwa [Subsingleton.elim V U]
  obtain ⟨f, hf⟩ := V.finite_toSet.exists_bijOn_of_encard_eq (t := (U : Set α)) (by simp [Set.encard_coe_eq_coe_finsetCard, hc])
  refine h.pull (φ := Finset.image f) (fun s ↦ .inl ⟨Finset.univ.filter (f · ∈ s), fun D ↦ ?_⟩) (fun D hD E hE h ↦ ?_) fun D hD ↦ ⟨?_, ?_⟩
  · simp only [Finset.Nonempty, Finset.mem_inter, Finset.mem_image, Finset.mem_filter, Finset.mem_univ, true_and]
    grind
  · exact Finset.image_injOn_powerset_of_injOn hf.injOn (by simpa using hD.1) (by simpa using hE.1) h
  · exact Finset.image_subset_iff.2 fun a ha ↦ hf.mapsTo (hD.1 ha)
  · rw [Finset.card_image_of_injOn (hf.injOn.mono (by exact_mod_cast hD.1)), hD.2]

theorem single {α : Type*} [DecidableEq α] {a : α} {D : Finset α} : ({a} ∩ D).Nonempty ↔ a ∈ D := by
  simp [Finset.Nonempty]

theorem Sep.split {α : Type*} [DecidableEq α] {k d : ℕ} {U : Finset α} {a : α} (h1 : Sep k (Fam (U.erase a) d)) (h2 : Sep k (Fam (U.erase a) (d + 1))) :
    Sep (k + 1) (Fam U (d + 1)) := by
  refine ⟨{a}, h1.pull (φ := (Finset.erase · a)) (fun s ↦ .inl ⟨s.erase a, fun D ↦ ?_⟩) (fun D hD E hE h ↦ ?_) fun D hD ↦ ?_, h2.mono fun D hD ↦ ?_⟩
  · rw [Finset.erase_inter, Finset.inter_erase]
  · have ha : a ∈ D := single.1 hD.2
    have hb : a ∈ E := single.1 hE.2
    rw [← Finset.insert_erase ha, ← Finset.insert_erase hb]
    exact congrArg _ h
  · have ha : a ∈ D := single.1 hD.2
    exact ⟨Finset.erase_subset_erase a hD.1.1, by rw [Finset.card_erase_of_mem ha, hD.1.2]; rfl⟩
  · have ha : a ∉ D := fun h ↦ hD.2 (single.2 h)
    exact ⟨Finset.subset_erase.2 ⟨hD.1.1, ha⟩, hD.1.2⟩

theorem Sep.known {α : Type*} [DecidableEq α] {k d : ℕ} {U : Finset α} {a : α} (ha : a ∈ U) (h : Sep k {D ∈ Fam U (d + 1) | a ∈ D}) : Sep k (Fam (U.erase a) d) := by
  have hn {D} (hD : D ∈ Fam (U.erase a) d) : a ∉ D := fun h ↦ by simpa using hD.1 h
  refine h.pull (φ := insert a) (fun s ↦ ?_) (fun D hD E hE h ↦ insert_inj' (hn hD) (hn hE) h) fun D hD ↦ ⟨⟨?_, ?_⟩, by simp⟩
  · by_cases hs : a ∈ s
    · exact .inr fun D ↦ ⟨a, by simp [hs]⟩
    · exact .inl ⟨s, fun D ↦ by rw [Finset.inter_insert_of_notMem hs]⟩
  · exact Finset.insert_subset ha (hD.1.trans (Finset.erase_subset _ _))
  · rw [Finset.card_insert_of_notMem (hn hD), hD.2]

theorem fam_ncard {α : Type*} [DecidableEq α] (U : Finset α) (d : ℕ) : (Fam U d).ncard = U.card.choose d := by
  rw [← Finset.card_powersetCard, ← Set.ncard_coe_finset]
  congr 1
  ext D
  simp [Fam, Finset.mem_powersetCard]

theorem le_choose : ∀ {n k : ℕ}, k + 1 < n → n ≤ n.choose (k + 1)
  | n + 1, k, h => by
    have := Nat.choose_pos (n := n) (k := k) (by omega)
    rw [Nat.choose_succ_succ']
    rcases (show k + 1 ≤ n by omega).lt_or_eq with h | rfl
    · have := le_choose h
      omega
    · simp

/-- Saving a test on `d + 1` positives among the items of `U` saves two more tests when one positive is given away. -/
theorem Sep.step {α : Type*} [DecidableEq α] [Fintype α] : ∀ {t d : ℕ} {U : Finset α}, d + 1 < U.card → t + 2 ≤ U.card → Sep t (Fam U (d + 1)) →
    2 ≤ t ∧ ∀ V : Finset α, V.card + 1 = U.card → Sep (t - 2) (Fam V d)
  | t, d, U, hd, ht, h => by
    have h2 : 2 ≤ t := by
      have h1 := h.ncard_le
      rw [fam_ncard] at h1
      have := (le_choose hd).trans h1
      by_contra! h3
      interval_cases t <;> omega
    refine ⟨h2, fun V hV ↦ ?_⟩
    match t, h with
    | k + 1, ⟨s, hp, hn⟩ =>
      rcases Nat.lt_trichotomy (s ∩ U).card 1 with h0 | h1 | h2
      · have h0 : s ∩ U = ∅ := by simpa using h0
        refine ((Sep.step hd (by omega) (hn.mono fun D hD ↦ ⟨hD, fun h ↦ ?_⟩)).2 V hV).le (by omega)
        have := h.mono (Finset.inter_subset_inter_left hD.1)
        simp [h0] at this
      · obtain ⟨a, ha⟩ := Finset.card_eq_one.1 h1
        have hs {D} (hD : D ⊆ U) : (s ∩ D).Nonempty ↔ a ∈ D := by
          rw [← Finset.inter_eq_right.2 hD, ← Finset.inter_assoc, ha, Finset.inter_eq_right.2 hD]
          exact single
        have haU : a ∈ U := Finset.mem_of_mem_inter_right (ha ▸ Finset.mem_singleton_self a)
        have hc := Finset.card_erase_add_one haU
        have hP : Sep k (Fam (U.erase a) d) := Sep.known haU (hp.mono fun D hD ↦ ⟨hD.1, (hs hD.1.1).2 hD.2⟩)
        have hN : Sep k (Fam (U.erase a) (d + 1)) := hn.mono fun D hD ↦
          ⟨⟨hD.1.trans (Finset.erase_subset _ _), hD.2⟩, fun h ↦ by simpa using hD.1 ((hs (hD.1.trans (Finset.erase_subset _ _))).1 h)⟩
        cases d with
        | zero => exact Sep.le (k := 0) (fun D hD E hE ↦ by rw [Finset.card_eq_zero.1 hD.2, Finset.card_eq_zero.1 hE.2]) (by omega)
        | succ e =>
          obtain ⟨hk, hP⟩ := Sep.step (by omega) (by omega) hP
          obtain ⟨b, hb⟩ : V.Nonempty := Finset.card_pos.1 (by omega)
          have hb := Finset.card_erase_add_one hb
          have hN : Sep (k - 2) (Fam (V.erase b) (e + 1)) := by
            by_cases he : e + 1 + 1 < (U.erase a).card
            · exact (Sep.step he (by omega) hN).2 _ (by omega)
            · exact Sep.le (k := 0) (fun D hD E hE ↦ by
                rw [Finset.eq_of_subset_of_card_le hD.1 (by rw [hD.2]; omega), Finset.eq_of_subset_of_card_le hE.1 (by rw [hE.2]; omega)]) (by omega)
          exact (Sep.split (hP _ (by omega)) hN).le (by omega)
      · obtain ⟨x, hx, y, hy, hxy⟩ := Finset.one_lt_card.1 h2
        have hxU := Finset.mem_of_mem_inter_right hx
        have := Finset.card_erase_add_one hxU
        have h3 := Sep.leu hx hy hxy.symm (d := d) (k := k) (Q := (· ⊆ U)) (fun E E' h h' b hb ↦ Finset.insert_subset (h' hb) h)
          (hp.mono fun D hD ↦ ⟨⟨?_, hD.1⟩, hD.2.1.mono (Finset.inter_subset_inter_right Finset.inter_subset_left)⟩)
        · refine Sep.transport (U := U.erase x) (by omega) (h3.mono fun D hD ↦ ⟨hD.2, fun h ↦ by simpa using hD.1 h, ?_⟩)
          exact Finset.sdiff_subset.trans (hD.1.trans (Finset.erase_subset _ _))
        · intro a ha
          by_cases h : a ∈ s ∩ U
          · exact Finset.mem_of_mem_inter_right h
          · exact hD.2.2 (Finset.mem_sdiff.2 ⟨ha, h⟩)
  termination_by t => t

/-- The Hu-Hwang-Wang inequality: a strategy that saves a test on `d` positives among `n` items has at least
`2 l + log₂ C(n - l, d - l)` tests, for every `l < d`. -/
theorem Sep.hhw {α : Type*} [DecidableEq α] [Fintype α] : ∀ {l t d : ℕ} {U : Finset α}, l < d → d < U.card → t + 2 ≤ U.card → Sep t (Fam U d) →
    4 ^ l * (U.card - l).choose (d - l) ≤ 2 ^ t
  | 0, t, d, U, _, _, _, h => by simpa [fam_ncard] using h.ncard_le
  | l + 1, t, d + 1, U, hl, hd, ht, h => by
    obtain ⟨a, ha⟩ : U.Nonempty := Finset.card_pos.1 (by omega)
    have hc := Finset.card_erase_add_one ha
    obtain ⟨h2, h⟩ := h.step hd ht
    have := Sep.hhw (l := l) (by omega) (by omega) (by omega) (h (U.erase a) hc)
    obtain ⟨t, rfl⟩ := Nat.exists_eq_add_of_le h2
    rw [show U.card - (l + 1) = (U.erase a).card - l by omega, Nat.add_sub_add_right, pow_succ, pow_add]
    rw [Nat.add_sub_cancel_left] at this
    linarith

theorem Sep.upper {α : Type*} [DecidableEq α] : ∀ {m d : ℕ} {U : Finset α}, U.card ≤ m + 1 → Sep m (Fam U d)
  | m, 0, U, _ => Sep.le (k := 0) (fun D hD E hE ↦ by rw [Finset.card_eq_zero.1 hD.2, Finset.card_eq_zero.1 hE.2]) (Nat.zero_le _)
  | 0, d + 1, U, h => fun D hD E hE ↦ by
      have h1 := Finset.card_le_card hD.1
      rw [Finset.eq_of_subset_of_card_le hD.1 (by have := hD.2; omega), Finset.eq_of_subset_of_card_le hE.1 (by have := hE.2; omega)]
  | m + 1, d + 1, U, h => by
      rcases U.eq_empty_or_nonempty with rfl | ⟨a, ha⟩
      · exact Sep.le (k := 0) (fun D hD ↦ by have := hD.2; rw [Finset.subset_empty.1 hD.1] at this; simp at this) (Nat.zero_le _)
      · have := Finset.card_erase_add_one ha
        exact Sep.split (a := a) (Sep.upper (by omega)) (Sep.upper (by omega))

end GT

namespace Bio.group_testing_hu_hwang_wang_cutoff

open GT

theorem sep_of_run {n : ℕ} : ∀ (T : Tree n) {F : Set (Finset (Fin n))}, (∀ D ∈ F, T.run D = D) → Sep T.depth F
  | .leaf L, F, h => fun D hD E hE ↦ (h D hD).symm.trans (h E hE)
  | .node s t f, F, h => by
    rw [Tree.depth, add_comm]
    refine ⟨s, (sep_of_run t fun D hD ↦ ?_).le (le_max_left _ _), (sep_of_run f fun D hD ↦ ?_).le (le_max_right _ _)⟩
    · simpa only [Tree.run, if_neg hD.2.ne_empty] using h D hD.1
    · simpa only [Tree.run, if_pos (Finset.not_nonempty_iff_eq_empty.1 hD.2)] using h D hD.1

theorem run_of_sep {n : ℕ} : ∀ {k : ℕ} {F : Set (Finset (Fin n))}, Sep k F → ∃ T : Tree n, T.depth ≤ k ∧ ∀ D ∈ F, T.run D = D
  | 0, F, h => by
    rcases F.eq_empty_or_nonempty with rfl | ⟨E, hE⟩
    · exact ⟨.leaf ∅, le_rfl, by simp⟩
    · exact ⟨.leaf E, le_rfl, fun D hD ↦ h hE hD⟩
  | k + 1, F, ⟨s, hp, hn⟩ => by
    obtain ⟨t, ht, h1⟩ := run_of_sep hp
    obtain ⟨f, hf, h2⟩ := run_of_sep hn
    refine ⟨.node s t f, by simp only [Tree.depth]; omega, fun D hD ↦ ?_⟩
    by_cases h : (s ∩ D).Nonempty
    · rw [Tree.run, if_neg h.ne_empty, h1 D ⟨hD, h⟩]
    · rw [Tree.run, if_pos (Finset.not_nonempty_iff_eq_empty.1 h), h2 D ⟨hD, h⟩]

end Bio.group_testing_hu_hwang_wang_cutoff

open GT in
theorem Bio.group_testing_hu_hwang_wang_cutoff.proof :
    type_of% @Bio.group_testing_hu_hwang_wang_cutoff.statement := by
  refine ⟨218 / 83, by norm_num, fun d n hd hn h ↦ ?_⟩
  have h : 83 * n ≤ 218 * d := by
    have : (83 * n : ℚ) ≤ 218 * d := by linarith
    exact_mod_cast this
  have hU {T : Tree n} : Correct d T ↔ ∀ D ∈ Fam Finset.univ d, T.run D = D := by simp [Correct, Fam]
  obtain ⟨T, hT, hc⟩ := run_of_sep (Sep.upper (m := n - 1) (d := d) (U := (Finset.univ : Finset (Fin n))) (by simp; omega))
  refine le_antisymm (Nat.sInf_le ⟨T, hU.2 hc, hT⟩) (le_csInf ⟨_, T, hU.2 hc, hT⟩ ?_)
  rintro k ⟨T, hc, hT⟩
  by_contra! hk
  obtain ⟨l, hl, h1⟩ := num hd hn h
  have h2 := ((sep_of_run T (hU.1 hc)).le hT).hhw hl (by simpa) (by simp; omega)
  rw [Finset.card_univ, Fintype.card_fin] at h2
  exact absurd (h1.trans_le h2) (not_lt.2 (Nat.pow_le_pow_right (by omega) (by omega)))

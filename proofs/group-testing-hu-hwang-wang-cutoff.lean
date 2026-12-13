import Mathlib
import Statements.«group-testing-hu-hwang-wang-cutoff»

/-!
Self-contained Lean 4 proof of Bio.group_testing_hu_hwang_wang_cutoff.statement
with explicit uniform cutoff c = 133 / 50 = 2.66 valid for every d ≥ 1.

Main ingredients, all proved from scratch with zero external axioms:
1. Individual-testing upper bound: ∃ t, ValidFor d t ∧ depth t ≤ n - 1.
2. Leaf-counting (information) lower bound on arbitrary families of defective sets.
3. Self-contained inductive proof of Leu's pool-splitting lemma (Lemma 2.7) via
   Equiv.swap and positive-item substitution substPos.
4. Exact minimax bound for n ≤ 2 * d and the Hu-Hwang-Wang (1981) inequality
   2 ^ L < 2 * 4 ^ q * choose (m - q) (d - q) → LowerBound d m L, together with
   downward monotonicity in m keeping q fixed.
5. Fast kernel-verified binomial chooseFast proved equal to Nat.choose:
   - Vandermonde block (D, N, Q) = (150, 399, 67) + 150 base cases d ∈ [51..200]
     covering every d ≥ 51 and d < n ≤ 133 * d / 50.
   - 1-step split certificates for the 14 small pairs (d, 133 * d / 50) (d ≤ 50)
     where pure Hu-Hwang-Wang is 1 test short, plus direct HHW checks for all
     remaining d ≤ 50.
-/

namespace GroupTestingHHWProof

open Bio.group_testing_hu_hwang_wang_cutoff

/-! ### Section 1: Individual-testing upper bound (`depth ≤ n - 1`) -/

private def indivAux {n : ℕ} (d : ℕ) (hn : 0 < n) :
    (k : ℕ) → k ≤ n - 1 → Finset (Fin n) → DecisionTree n
  | 0, _, acc =>
      let last : Fin n := ⟨n - 1, Nat.sub_lt hn Nat.one_pos⟩
      .leaf (if acc.card = d then acc else insert last acc)
  | k + 1, hk, acc =>
      let x : Fin n := ⟨k, by omega⟩
      .node {x}
        (indivAux d hn k (by omega) acc)
        (indivAux d hn k (by omega) (insert x acc))

private lemma depth_indivAux {n : ℕ} (d : ℕ) (hn : 0 < n) :
    ∀ (k : ℕ) (hk : k ≤ n - 1) (acc : Finset (Fin n)),
      depth (indivAux d hn k hk acc) = k
  | 0, _, _ => rfl
  | k + 1, hk, acc => by
      simp only [indivAux, depth, depth_indivAux d hn k (by omega), max_self]
      omega

private lemma follow_indivAux {n : ℕ} (d : ℕ) (hn : 0 < n) (hd : 1 ≤ d)
    (D : Finset (Fin n)) (hD : D.card = d) :
    ∀ (k : ℕ) (hk : k ≤ n - 1) (acc : Finset (Fin n)),
      acc = D.filter (fun i : Fin n => k ≤ i.val ∧ i.val < n - 1) →
      follow (indivAux d hn k hk acc) D = D
  | 0, _, acc, hacc => by
      let last : Fin n := ⟨n - 1, Nat.sub_lt hn Nat.one_pos⟩
      have hacc_eq : acc = D.erase last := by
        rw [hacc]
        ext i
        simp only [Finset.mem_filter, Finset.mem_erase, Nat.zero_le, true_and]
        constructor
        · rintro ⟨hiD, hilt⟩
          refine ⟨?_, hiD⟩
          intro hEq
          have : i.val = n - 1 := congrArg Fin.val hEq
          omega
        · rintro ⟨hne, hiD⟩
          refine ⟨hiD, ?_⟩
          have hlt : i.val < n := i.isLt
          have hvalne : i.val ≠ n - 1 := by
            intro hval
            exact hne (Fin.ext hval)
          omega
      simp only [indivAux, follow]
      by_cases hmem : last ∈ D
      · have hcard : acc.card ≠ d := by
          rw [hacc_eq, Finset.card_erase_of_mem hmem, hD]
          omega
        rw [if_neg hcard, hacc_eq, Finset.insert_erase hmem]
      · have haccD : acc = D := by
          rw [hacc_eq, Finset.erase_eq_of_notMem hmem]
        rw [if_pos (by rw [haccD, hD]), haccD]
  | k + 1, hk, acc, hacc => by
      let x : Fin n := ⟨k, by omega⟩
      simp only [indivAux, follow]
      by_cases hx : x ∈ D
      · have hne : ({x} ∩ D : Finset (Fin n)) ≠ ∅ := by
          intro hempty
          have : x ∈ ({x} ∩ D : Finset (Fin n)) := Finset.mem_inter.mpr ⟨Finset.mem_singleton_self x, hx⟩
          rw [hempty] at this
          exact Finset.notMem_empty x this
        rw [if_neg hne]
        apply follow_indivAux d hn hd D hD k (by omega) (insert x acc)
        rw [hacc]
        ext i
        simp only [Finset.mem_insert, Finset.mem_filter]
        constructor
        · rintro (rfl | ⟨hiD, h1, h2⟩)
          · exact ⟨hx, le_rfl, by show k < n - 1; omega⟩
          · exact ⟨hiD, by omega, h2⟩
        · rintro ⟨hiD, h1, h2⟩
          by_cases hik : i.val = k
          · left; exact Fin.ext hik
          · right; exact ⟨hiD, by omega, h2⟩
      · have hempty : ({x} ∩ D : Finset (Fin n)) = ∅ := by
          ext i
          simp only [Finset.mem_inter, Finset.mem_singleton, Finset.notMem_empty, iff_false, not_and]
          rintro rfl
          exact hx
        rw [if_pos hempty]
        apply follow_indivAux d hn hd D hD k (by omega) acc
        rw [hacc]
        ext i
        simp only [Finset.mem_filter]
        constructor
        · rintro ⟨hiD, h1, h2⟩
          exact ⟨hiD, by omega, h2⟩
        · rintro ⟨hiD, h1, h2⟩
          have hik : i.val ≠ k := by
            intro hval
            have hix : i = x := Fin.ext hval
            exact hx (hix ▸ hiD)
          exact ⟨hiD, by omega, h2⟩

private lemma exists_valid_depth_le (d n : ℕ) (hd : 1 ≤ d) (hnd : d < n) :
    ∃ t : DecisionTree n, ValidFor d t ∧ depth t ≤ n - 1 := by
  have hn : 0 < n := by omega
  refine ⟨indivAux d hn (n - 1) le_rfl ∅, ?_, ?_⟩
  · intro D hD
    apply follow_indivAux d hn hd D hD (n - 1) le_rfl ∅
    ext i
    simp only [Finset.notMem_empty, Finset.mem_filter, false_iff, not_and]
    intro _ hge
    omega
  · rw [depth_indivAux]

/-! ### Section 2: Families, leaf counting, and tree transformations -/

private def Distinguishes {n : ℕ} (F : Finset (Finset (Fin n))) (t : DecisionTree n) : Prop :=
  ∀ D ∈ F, follow t D = D

private lemma card_le_two_pow_depth {n : ℕ} (t : DecisionTree n) :
    ∀ (F : Finset (Finset (Fin n))), Distinguishes F t → F.card ≤ 2 ^ depth t := by
  induction t with
  | leaf c =>
      intro F hF
      simp only [depth, pow_zero]
      rw [Finset.card_le_one]
      intro A hA B hB
      have h1 : c = A := hF A hA
      have h2 : c = B := hF B hB
      exact h1.symm.trans h2
  | node S neg pos ih_neg ih_pos =>
      intro F hF
      let Fneg := F.filter (fun D => S ∩ D = ∅)
      let Fpos := F.filter (fun D => S ∩ D ≠ ∅)
      have hsplit : F.card = Fneg.card + Fpos.card :=
        (Finset.card_filter_add_card_filter_not (s := F) (p := fun D => S ∩ D = ∅)).symm
      have hneg : Fneg.card ≤ 2 ^ depth neg := by
        apply ih_neg
        intro D hD
        rw [Finset.mem_filter] at hD
        have h := hF D hD.1
        simp only [follow, if_pos hD.2] at h
        exact h
      have hpos : Fpos.card ≤ 2 ^ depth pos := by
        apply ih_pos
        intro D hD
        rw [Finset.mem_filter] at hD
        have h := hF D hD.1
        simp only [follow, if_neg hD.2] at h
        exact h
      have hmax1 : 2 ^ depth neg ≤ 2 ^ max (depth neg) (depth pos) :=
        Nat.pow_le_pow_right (by omega) (le_max_left _ _)
      have hmax2 : 2 ^ depth pos ≤ 2 ^ max (depth neg) (depth pos) :=
        Nat.pow_le_pow_right (by omega) (le_max_right _ _)
      simp only [depth]
      rw [Nat.pow_add, pow_one, hsplit]
      omega

private lemma depth_ge_of_pow_lt_two_mul_card {n L : ℕ} {F : Finset (Finset (Fin n))}
    {t : DecisionTree n} (hF : Distinguishes F t) (hpow : 2 ^ L < 2 * F.card) :
    L ≤ depth t := by
  have hcard := card_le_two_pow_depth t F hF
  by_contra hlt
  push Not at hlt
  have h1 : 2 ^ (depth t + 1) ≤ 2 ^ L := Nat.pow_le_pow_right (by omega) hlt
  rw [Nat.pow_succ] at h1
  omega

private lemma exists_leaf_of_card_le_one {n : ℕ} (F : Finset (Finset (Fin n)))
    (hcard : F.card ≤ 1) :
    ∃ t : DecisionTree n, Distinguishes F t ∧ depth t = 0 := by
  rcases F.eq_empty_or_nonempty with rfl | ⟨D₀, hD₀⟩
  · exact ⟨.leaf ∅, fun D hD => absurd hD (Finset.notMem_empty D), rfl⟩
  · refine ⟨.leaf D₀, ?_, rfl⟩
    intro D hD
    simp only [follow]
    exact Finset.card_le_one.mp hcard D₀ hD₀ D hD

private def family {n : ℕ} (U : Finset (Fin n)) (d : ℕ) (P : List (Finset (Fin n))) :
    Finset (Finset (Fin n)) :=
  (U.powersetCard d).filter (fun D => ∀ E ∈ P, (E ∩ D).Nonempty)

private def ValidOn {n : ℕ} (U : Finset (Fin n)) (d : ℕ) (P : List (Finset (Fin n)))
    (t : DecisionTree n) : Prop :=
  ∀ D : Finset (Fin n), D ⊆ U → D.card = d →
    (∀ E ∈ P, (E ∩ D).Nonempty) → follow t D = D

private lemma validOn_iff_distinguishes {n : ℕ} (U : Finset (Fin n)) (d : ℕ)
    (P : List (Finset (Fin n))) (t : DecisionTree n) :
    ValidOn U d P t ↔ Distinguishes (family U d P) t := by
  constructor
  · intro h D hD
    simp only [family, Finset.mem_filter, Finset.mem_powersetCard] at hD
    exact h D hD.1.1 hD.1.2 hD.2
  · intro h D hDU hDc hP
    apply h D
    simp only [family, Finset.mem_filter, Finset.mem_powersetCard]
    exact ⟨⟨hDU, hDc⟩, hP⟩

private def permTree {n : ℕ} (σ : Equiv.Perm (Fin n)) : DecisionTree n → DecisionTree n
  | .leaf c => .leaf (c.map σ.toEmbedding)
  | .node S neg pos => .node (S.map σ.toEmbedding) (permTree σ neg) (permTree σ pos)

private lemma depth_permTree {n : ℕ} (σ : Equiv.Perm (Fin n)) :
    ∀ t : DecisionTree n, depth (permTree σ t) = depth t
  | .leaf _ => rfl
  | .node _ neg pos => by simp [permTree, depth, depth_permTree σ neg, depth_permTree σ pos]

private lemma map_inter_eq_empty_iff {n : ℕ} (σ : Equiv.Perm (Fin n))
    (S D : Finset (Fin n)) :
    S.map σ.toEmbedding ∩ D.map σ.toEmbedding = ∅ ↔ S ∩ D = ∅ := by
  rw [← Finset.map_inter, Finset.map_eq_empty]

private lemma follow_permTree {n : ℕ} (σ : Equiv.Perm (Fin n)) :
    ∀ (t : DecisionTree n) (D : Finset (Fin n)),
      follow (permTree σ t) (D.map σ.toEmbedding) = (follow t D).map σ.toEmbedding
  | .leaf _, _ => rfl
  | .node S neg pos, D => by
      simp only [permTree, follow, map_inter_eq_empty_iff]
      split_ifs
      · exact follow_permTree σ neg D
      · exact follow_permTree σ pos D

private def substPos {n : ℕ} (u : Fin n) : DecisionTree n → DecisionTree n
  | .leaf c => .leaf (c.erase u)
  | .node S neg pos =>
      if u ∈ S then substPos u pos
      else .node S (substPos u neg) (substPos u pos)

private lemma depth_substPos_le {n : ℕ} (u : Fin n) :
    ∀ t : DecisionTree n, depth (substPos u t) ≤ depth t
  | .leaf _ => le_rfl
  | .node S neg pos => by
      simp only [substPos, depth]
      split_ifs
      · have h := depth_substPos_le u pos
        omega
      · simp only [depth]
        have h1 := depth_substPos_le u neg
        have h2 := depth_substPos_le u pos
        omega

private lemma follow_substPos {n : ℕ} (u : Fin n) :
    ∀ (t : DecisionTree n) (D : Finset (Fin n)), u ∉ D →
      follow (substPos u t) D = (follow t (insert u D)).erase u
  | .leaf _, _, _ => rfl
  | .node S neg pos, D, hu => by
      simp only [substPos, follow]
      by_cases huS : u ∈ S
      · rw [if_pos huS]
        have hne : S ∩ insert u D ≠ ∅ := by
          intro h
          have : u ∈ S ∩ insert u D := Finset.mem_inter.mpr ⟨huS, Finset.mem_insert_self u D⟩
          rw [h] at this
          exact Finset.notMem_empty u this
        rw [if_neg hne]
        exact follow_substPos u pos D hu
      · rw [if_neg huS]
        have hinter : S ∩ insert u D = S ∩ D := by
          ext x
          simp only [Finset.mem_inter, Finset.mem_insert]
          constructor
          · rintro ⟨hxS, rfl | hxD⟩
            · exact absurd hxS huS
            · exact ⟨hxS, hxD⟩
          · rintro ⟨hxS, hxD⟩
            exact ⟨hxS, Or.inr hxD⟩
        simp only [follow, hinter]
        split_ifs
        · exact follow_substPos u neg D hu
        · exact follow_substPos u pos D hu

/-! ### Section 3: Self-contained proof of Leu's pool-splitting lemma (Lemma 2.7) -/

private lemma card_family_erase_le {n d : ℕ} (U T : Finset (Fin n)) (P : List (Finset (Fin n)))
    (u₀ : Fin n) (hTU : T ⊆ U) (hu₀ : u₀ ∈ T) (hd : 1 ≤ d) :
    (family (U.erase u₀) (d - 1) P).card ≤ (family U d (T :: P)).card := by
  let G := family (U.erase u₀) (d - 1) P
  let F := family U d (T :: P)
  have hsub : G.image (insert u₀) ⊆ F := by
    intro D hD
    rcases Finset.mem_image.mp hD with ⟨D', hD', rfl⟩
    simp only [G, F, family, Finset.mem_filter, Finset.mem_powersetCard] at hD' ⊢
    have hu₀D' : u₀ ∉ D' := fun h => (Finset.mem_erase.mp (hD'.1.1 h)).1 rfl
    refine ⟨⟨?_, ?_⟩, ?_⟩
    · intro x hx
      rcases Finset.mem_insert.mp hx with rfl | hxD'
      · exact hTU hu₀
      · exact Finset.erase_subset u₀ U (hD'.1.1 hxD')
    · rw [Finset.card_insert_of_notMem hu₀D', hD'.1.2]
      omega
    · intro E hE
      rcases List.mem_cons.mp hE with rfl | hEP
      · exact ⟨u₀, Finset.mem_inter.mpr ⟨hu₀, Finset.mem_insert_self u₀ D'⟩⟩
      · rcases hD'.2 E hEP with ⟨y, hy⟩
        rw [Finset.mem_inter] at hy
        exact ⟨y, Finset.mem_inter.mpr ⟨hy.1, Finset.mem_insert_of_mem hy.2⟩⟩
  have hinj : Set.InjOn (insert u₀) (G : Set (Finset (Fin n))) := by
    intro A hA B hB hEq
    simp only [Finset.mem_coe, G, family, Finset.mem_filter, Finset.mem_powersetCard] at hA hB
    have huA : u₀ ∉ A := fun h => (Finset.mem_erase.mp (hA.1.1 h)).1 rfl
    have huB : u₀ ∉ B := fun h => (Finset.mem_erase.mp (hB.1.1 h)).1 rfl
    have := congrArg (fun S : Finset (Fin n) => S.erase u₀) hEq
    simpa [Finset.erase_insert huA, Finset.erase_insert huB] using this
  calc G.card = (G.image (insert u₀)).card := (Finset.card_image_of_injOn hinj).symm
    _ ≤ F.card := Finset.card_le_card hsub

private lemma card_family_erase_lt {n d : ℕ} (U T : Finset (Fin n)) (P : List (Finset (Fin n)))
    (u₀ : Fin n) (hTU : T ⊆ U) (hTcard : 2 ≤ T.card) (hu₀ : u₀ ∈ T)
    (hd : 1 ≤ d) (hdu : d < U.card)
    (hGne : (family (U.erase u₀) (d - 1) P).Nonempty) :
    (family (U.erase u₀) (d - 1) P).card + 1 ≤ (family U d (T :: P)).card := by
  let G := family (U.erase u₀) (d - 1) P
  let F := family U d (T :: P)
  have hsub : G.image (insert u₀) ⊆ F := by
    intro D hD
    rcases Finset.mem_image.mp hD with ⟨D', hD', rfl⟩
    simp only [G, F, family, Finset.mem_filter, Finset.mem_powersetCard] at hD' ⊢
    have hu₀D' : u₀ ∉ D' := fun h => (Finset.mem_erase.mp (hD'.1.1 h)).1 rfl
    refine ⟨⟨?_, ?_⟩, ?_⟩
    · intro x hx
      rcases Finset.mem_insert.mp hx with rfl | hxD'
      · exact hTU hu₀
      · exact Finset.erase_subset u₀ U (hD'.1.1 hxD')
    · rw [Finset.card_insert_of_notMem hu₀D', hD'.1.2]
      omega
    · intro E hE
      rcases List.mem_cons.mp hE with rfl | hEP
      · exact ⟨u₀, Finset.mem_inter.mpr ⟨hu₀, Finset.mem_insert_self u₀ D'⟩⟩
      · rcases hD'.2 E hEP with ⟨y, hy⟩
        rw [Finset.mem_inter] at hy
        exact ⟨y, Finset.mem_inter.mpr ⟨hy.1, Finset.mem_insert_of_mem hy.2⟩⟩
  have hinj : Set.InjOn (insert u₀) (G : Set (Finset (Fin n))) := by
    intro A hA B hB hEq
    simp only [Finset.mem_coe, G, family, Finset.mem_filter, Finset.mem_powersetCard] at hA hB
    have huA : u₀ ∉ A := fun h => (Finset.mem_erase.mp (hA.1.1 h)).1 rfl
    have huB : u₀ ∉ B := fun h => (Finset.mem_erase.mp (hB.1.1 h)).1 rfl
    have := congrArg (fun S : Finset (Fin n) => S.erase u₀) hEq
    simpa [Finset.erase_insert huA, Finset.erase_insert huB] using this
  rcases hGne with ⟨D', hD'⟩
  have hD'p := hD'
  simp only [family, Finset.mem_filter, Finset.mem_powersetCard] at hD'p
  have hu₀D' : u₀ ∉ D' := fun h => (Finset.mem_erase.mp (hD'p.1.1 h)).1 rfl
  have hTe : (T.erase u₀).Nonempty := by
    rw [← Finset.card_pos, Finset.card_erase_of_mem hu₀]
    omega
  rcases hTe with ⟨v, hv⟩
  rw [Finset.mem_erase] at hv
  obtain ⟨Dstar, hDstarF, hu₀Dstar⟩ : ∃ Dstar ∈ F, u₀ ∉ Dstar := by
    by_cases hvD' : v ∈ D'
    · have hUecard : (U.erase u₀).card = U.card - 1 := Finset.card_erase_of_mem (hTU hu₀)
      have hsdiff : ((U.erase u₀) \ D').Nonempty := by
        rw [← Finset.card_pos, Finset.card_sdiff_of_subset hD'p.1.1, hUecard, hD'p.1.2]
        omega
      rcases hsdiff with ⟨w, hw⟩
      rw [Finset.mem_sdiff, Finset.mem_erase] at hw
      refine ⟨insert w D', ?_, ?_⟩
      · simp only [F, family, Finset.mem_filter, Finset.mem_powersetCard]
        refine ⟨⟨?_, ?_⟩, ?_⟩
        · intro x hx
          rcases Finset.mem_insert.mp hx with rfl | hxD'
          · exact hw.1.2
          · exact Finset.erase_subset u₀ U (hD'p.1.1 hxD')
        · rw [Finset.card_insert_of_notMem hw.2, hD'p.1.2]
          omega
        · intro E hE
          rcases List.mem_cons.mp hE with rfl | hEP
          · exact ⟨v, Finset.mem_inter.mpr ⟨hv.2, Finset.mem_insert_of_mem hvD'⟩⟩
          · rcases hD'p.2 E hEP with ⟨y, hy⟩
            rw [Finset.mem_inter] at hy
            exact ⟨y, Finset.mem_inter.mpr ⟨hy.1, Finset.mem_insert_of_mem hy.2⟩⟩
      · intro h
        rcases Finset.mem_insert.mp h with hEq | huin
        · exact hw.1.1 hEq.symm
        · exact hu₀D' huin
    · refine ⟨insert v D', ?_, ?_⟩
      · simp only [F, family, Finset.mem_filter, Finset.mem_powersetCard]
        refine ⟨⟨?_, ?_⟩, ?_⟩
        · intro x hx
          rcases Finset.mem_insert.mp hx with rfl | hxD'
          · exact hTU hv.2
          · exact Finset.erase_subset u₀ U (hD'p.1.1 hxD')
        · rw [Finset.card_insert_of_notMem hvD', hD'p.1.2]
          omega
        · intro E hE
          rcases List.mem_cons.mp hE with rfl | hEP
          · exact ⟨v, Finset.mem_inter.mpr ⟨hv.2, Finset.mem_insert_self v D'⟩⟩
          · rcases hD'p.2 E hEP with ⟨y, hy⟩
            rw [Finset.mem_inter] at hy
            exact ⟨y, Finset.mem_inter.mpr ⟨hy.1, Finset.mem_insert_of_mem hy.2⟩⟩
      · intro h
        rcases Finset.mem_insert.mp h with hEq | huin
        · exact hv.1 hEq.symm
        · exact hu₀D' huin
  have hnotmem : Dstar ∉ G.image (insert u₀) := by
    intro hmem
    rcases Finset.mem_image.mp hmem with ⟨A, _, hEq⟩
    exact hu₀Dstar (hEq ▸ Finset.mem_insert_self u₀ A)
  have hsub2 : insert Dstar (G.image (insert u₀)) ⊆ F :=
    Finset.insert_subset hDstarF hsub
  calc G.card + 1 = (G.image (insert u₀)).card + 1 := by rw [Finset.card_image_of_injOn hinj]
    _ = (insert Dstar (G.image (insert u₀))).card := (Finset.card_insert_of_notMem hnotmem).symm
    _ ≤ F.card := Finset.card_le_card hsub2

private lemma leu_lemma_2_7 {n : ℕ} :
    ∀ (h : ℕ) (d : ℕ) (U T : Finset (Fin n)) (P : List (Finset (Fin n))) (u₀ : Fin n)
      (t : DecisionTree n),
      T ⊆ U → 2 ≤ T.card → u₀ ∈ T →
      (∀ E ∈ P, Disjoint E T) →
      1 ≤ d → d < U.card →
      ValidOn U d (T :: P) t → depth t ≤ h →
      ∃ t' : DecisionTree n, ValidOn (U.erase u₀) (d - 1) P t' ∧ depth t' ≤ h - 1
  | 0, d, U, T, P, u₀, t, hTU, _, hu₀, _, hd, _, ht, hdep => by
      have hFcard : (family U d (T :: P)).card ≤ 1 := by
        have h := card_le_two_pow_depth t (family U d (T :: P))
          ((validOn_iff_distinguishes U d (T :: P) t).mp ht)
        have h0 : depth t = 0 := Nat.eq_zero_of_le_zero hdep
        rw [h0, pow_zero] at h
        exact h
      have hGcard : (family (U.erase u₀) (d - 1) P).card ≤ 1 :=
        le_trans (card_family_erase_le U T P u₀ hTU hu₀ hd) hFcard
      rcases exists_leaf_of_card_le_one (family (U.erase u₀) (d - 1) P) hGcard with ⟨t', ht', hd'⟩
      exact ⟨t', (validOn_iff_distinguishes (U.erase u₀) (d - 1) P t').mpr ht', by omega⟩
  | 1, d, U, T, P, u₀, t, hTU, hTcard, hu₀, _, hd, hdu, ht, hdep => by
      have hFcard : (family U d (T :: P)).card ≤ 2 := by
        have h := card_le_two_pow_depth t (family U d (T :: P))
          ((validOn_iff_distinguishes U d (T :: P) t).mp ht)
        have hpow : 2 ^ depth t ≤ 2 ^ 1 := Nat.pow_le_pow_right (by omega) hdep
        omega
      have hGcard : (family (U.erase u₀) (d - 1) P).card ≤ 1 := by
        by_contra hgt
        push Not at hgt
        have hGne : (family (U.erase u₀) (d - 1) P).Nonempty := by
          rw [← Finset.card_pos]
          omega
        have hlt := card_family_erase_lt U T P u₀ hTU hTcard hu₀ hd hdu hGne
        omega
      rcases exists_leaf_of_card_le_one (family (U.erase u₀) (d - 1) P) hGcard with ⟨t', ht', hd'⟩
      exact ⟨t', (validOn_iff_distinguishes (U.erase u₀) (d - 1) P t').mpr ht', by omega⟩
  | k + 2, d, U, T, P, u₀, t, hTU, hTcard, hu₀, hPdisj, hd, hdu, ht, hdep => by
      cases t with
      | leaf c =>
          have hFcard : (family U d (T :: P)).card ≤ 1 := by
            have h := card_le_two_pow_depth (.leaf c) (family U d (T :: P))
              ((validOn_iff_distinguishes U d (T :: P) (.leaf c)).mp ht)
            simpa [depth] using h
          have hGcard : (family (U.erase u₀) (d - 1) P).card ≤ 1 :=
            le_trans (card_family_erase_le U T P u₀ hTU hu₀ hd) hFcard
          rcases exists_leaf_of_card_le_one (family (U.erase u₀) (d - 1) P) hGcard with ⟨t', ht', hd'⟩
          exact ⟨t', (validOn_iff_distinguishes (U.erase u₀) (d - 1) P t').mpr ht', by omega⟩
      | node S neg pos =>
          simp only [depth] at hdep
          have hneg_dep : depth neg ≤ k + 1 := by omega
          have hpos_dep : depth pos ≤ k + 1 := by omega
          by_cases hST : (S ∩ T).Nonempty
          · rcases hST with ⟨u, huST⟩
            rw [Finset.mem_inter] at huST
            let σ : Equiv.Perm (Fin n) := Equiv.swap u u₀
            refine ⟨substPos u₀ (permTree σ pos), ?_, ?_⟩
            · intro D' hD'U hD'c hD'P
              have hu₀D' : u₀ ∉ D' := fun h => (Finset.mem_erase.mp (hD'U h)).1 rfl
              rw [follow_substPos u₀ (permTree σ pos) D' hu₀D']
              let D₁ := insert u₀ D'
              let D₂ := D₁.map σ.toEmbedding
              have hσ_invol : ∀ x : Fin n, σ (σ x) = x := Equiv.swap_apply_self u u₀
              have hD₂_map : D₂.map σ.toEmbedding = D₁ := by
                ext x
                simp only [D₂, Finset.mem_map, Equiv.coe_toEmbedding]
                constructor
                · rintro ⟨y, ⟨z, hz, rfl⟩, rfl⟩
                  simpa [hσ_invol] using hz
                · intro hx
                  exact ⟨σ x, ⟨x, hx, rfl⟩, hσ_invol x⟩
              have hD₂U : D₂ ⊆ U := by
                intro x hx
                rcases Finset.mem_map.mp hx with ⟨y, hy, rfl⟩
                have hyU : y ∈ U := by
                  rcases Finset.mem_insert.mp hy with rfl | hyD'
                  · exact hTU hu₀
                  · exact Finset.erase_subset u₀ U (hD'U hyD')
                change σ y ∈ U
                by_cases h1 : y = u
                · subst h1; simpa [σ] using hTU hu₀
                · by_cases h2 : y = u₀
                  · subst h2; simpa [σ] using hTU huST.2
                  · rwa [Equiv.swap_apply_of_ne_of_ne h1 h2]
              have hD₂c : D₂.card = d := by
                simp only [D₂, Finset.card_map, D₁, Finset.card_insert_of_notMem hu₀D', hD'c]
                omega
              have huD₂ : u ∈ D₂ := by
                refine Finset.mem_map.mpr ⟨u₀, Finset.mem_insert_self u₀ D', ?_⟩
                change σ u₀ = u
                exact Equiv.swap_apply_right u u₀
              have hD₂P : ∀ E ∈ T :: P, (E ∩ D₂).Nonempty := by
                intro E hE
                rcases List.mem_cons.mp hE with rfl | hEP
                · exact ⟨u, Finset.mem_inter.mpr ⟨huST.2, huD₂⟩⟩
                · rcases hD'P E hEP with ⟨y, hy⟩
                  rw [Finset.mem_inter] at hy
                  have hdisj : Disjoint E T := hPdisj E hEP
                  have hyu : y ≠ u := fun h => Finset.disjoint_left.mp hdisj hy.1 (h ▸ huST.2)
                  have hyu₀ : y ≠ u₀ := fun h => Finset.disjoint_left.mp hdisj hy.1 (h ▸ hu₀)
                  refine ⟨y, Finset.mem_inter.mpr ⟨hy.1, ?_⟩⟩
                  refine Finset.mem_map.mpr ⟨y, Finset.mem_insert_of_mem hy.2, ?_⟩
                  change σ y = y
                  exact Equiv.swap_apply_of_ne_of_ne hyu hyu₀
              have hSD₂ : S ∩ D₂ ≠ ∅ := by
                intro h
                have : u ∈ S ∩ D₂ := Finset.mem_inter.mpr ⟨huST.1, huD₂⟩
                rw [h] at this
                exact Finset.notMem_empty u this
              have hposD₂ : follow pos D₂ = D₂ := by
                have h := ht D₂ hD₂U hD₂c hD₂P
                simp only [follow, if_neg hSD₂] at h
                exact h
              have hperm : follow (permTree σ pos) D₁ = D₁ := by
                rw [← hD₂_map, follow_permTree σ pos D₂, hposD₂]
              rw [hperm]
              exact Finset.erase_insert hu₀D'
            · calc depth (substPos u₀ (permTree σ pos))
                  ≤ depth (permTree σ pos) := depth_substPos_le u₀ _
                _ = depth pos := depth_permTree σ pos
                _ ≤ k + 1 := hpos_dep
          · have hdisjST : Disjoint S T := by
              rw [Finset.disjoint_iff_inter_eq_empty]
              exact Finset.not_nonempty_iff_eq_empty.mp hST
            -- Positive branch: add S to P
            have hpos_valid : ValidOn U d (T :: (S :: P)) pos := by
              intro D hDU hDc hDP
              have hSD : (S ∩ D).Nonempty := hDP S (List.mem_cons_of_mem T (List.mem_cons_self))
              have hSDne : S ∩ D ≠ ∅ := Finset.nonempty_iff_ne_empty.mp hSD
              have h := ht D hDU hDc (fun E hE => by
                rcases List.mem_cons.mp hE with rfl | hEP
                · exact hDP E List.mem_cons_self
                · exact hDP E (List.mem_cons_of_mem T (List.mem_cons_of_mem S hEP)))
              simp only [follow, if_neg hSDne] at h
              exact h
            have hSPdisj : ∀ E ∈ S :: P, Disjoint E T := by
              intro E hE
              rcases List.mem_cons.mp hE with rfl | hEP
              · exact hdisjST
              · exact hPdisj E hEP
            rcases leu_lemma_2_7 (k + 1) d U T (S :: P) u₀ pos
                hTU hTcard hu₀ hSPdisj hd hdu hpos_valid hpos_dep with ⟨Bpos, hBpos_v, hBpos_d⟩
            -- Negative branch: shrink U to U' = U \ S and P to P' = P.map (· \ S)
            let U' := U \ S
            let P' := P.map (fun E => E \ S)
            have hTU' : T ⊆ U' := by
              intro x hx
              exact Finset.mem_sdiff.mpr ⟨hTU hx, fun hxS => Finset.disjoint_left.mp hdisjST hxS hx⟩
            have hP'disj : ∀ E' ∈ P', Disjoint E' T := by
              intro E' hE'
              rcases List.mem_map.mp hE' with ⟨E, hEP, rfl⟩
              exact Disjoint.mono_left Finset.sdiff_subset (hPdisj E hEP)
            have hneg_valid : ValidOn U' d (T :: P') neg := by
              intro D hDU' hDc hDP'
              have hDU : D ⊆ U := hDU'.trans Finset.sdiff_subset
              have hSD : S ∩ D = ∅ := by
                ext x
                simp only [Finset.mem_inter, Finset.notMem_empty, iff_false, not_and]
                intro hxS hxD
                exact (Finset.mem_sdiff.mp (hDU' hxD)).2 hxS
              have hDP : ∀ E ∈ T :: P, (E ∩ D).Nonempty := by
                intro E hE
                rcases List.mem_cons.mp hE with rfl | hEP
                · exact hDP' E List.mem_cons_self
                · rcases hDP' (E \ S) (List.mem_cons_of_mem T (List.mem_map_of_mem hEP)) with ⟨y, hy⟩
                  rw [Finset.mem_inter, Finset.mem_sdiff] at hy
                  exact ⟨y, Finset.mem_inter.mpr ⟨hy.1.1, hy.2⟩⟩
              have h := ht D hDU hDc hDP
              simp only [follow, if_pos hSD] at h
              exact h
            obtain ⟨Bneg, hBneg_v, hBneg_d⟩ :
                ∃ Bneg : DecisionTree n, ValidOn (U'.erase u₀) (d - 1) P' Bneg ∧ depth Bneg ≤ k := by
              by_cases hdu' : d < U'.card
              · exact leu_lemma_2_7 (k + 1) d U' T P' u₀ neg
                  hTU' hTcard hu₀ hP'disj hd hdu' hneg_valid hneg_dep
              · have hG'card : (family (U'.erase u₀) (d - 1) P').card ≤ 1 := by
                  have h1 : (family (U'.erase u₀) (d - 1) P').card ≤
                      ((U'.erase u₀).powersetCard (d - 1)).card :=
                    Finset.card_le_card (Finset.filter_subset _ _)
                  rw [Finset.card_powersetCard, Finset.card_erase_of_mem (hTU' hu₀)] at h1
                  have hle : U'.card - 1 ≤ d - 1 := by omega
                  by_cases heq : U'.card - 1 = d - 1
                  · rw [heq, Nat.choose_self] at h1; exact h1
                  · have hlt : U'.card - 1 < d - 1 := by omega
                    rw [Nat.choose_eq_zero_of_lt hlt] at h1; omega
                rcases exists_leaf_of_card_le_one _ hG'card with ⟨Bneg, hBv, hBd⟩
                exact ⟨Bneg, (validOn_iff_distinguishes _ _ _ _).mpr hBv, by omega⟩
            refine ⟨.node S Bneg Bpos, ?_, ?_⟩
            · intro D' hD'U hD'c hD'P
              simp only [follow]
              by_cases hSD' : S ∩ D' = ∅
              · rw [if_pos hSD']
                apply hBneg_v D'
                · intro x hx
                  have hxU := Finset.mem_erase.mp (hD'U hx)
                  refine Finset.mem_erase.mpr ⟨hxU.1, Finset.mem_sdiff.mpr ⟨hxU.2, ?_⟩⟩
                  intro hxS
                  have : x ∈ S ∩ D' := Finset.mem_inter.mpr ⟨hxS, hx⟩
                  rw [hSD'] at this
                  exact Finset.notMem_empty x this
                · exact hD'c
                · intro E' hE'
                  rcases List.mem_map.mp hE' with ⟨E, hEP, rfl⟩
                  rcases hD'P E hEP with ⟨y, hy⟩
                  rw [Finset.mem_inter] at hy
                  refine ⟨y, Finset.mem_inter.mpr ⟨Finset.mem_sdiff.mpr ⟨hy.1, ?_⟩, hy.2⟩⟩
                  intro hyS
                  have : y ∈ S ∩ D' := Finset.mem_inter.mpr ⟨hyS, hy.2⟩
                  rw [hSD'] at this
                  exact Finset.notMem_empty y this
              · rw [if_neg hSD']
                apply hBpos_v D' hD'U hD'c
                intro E hE
                rcases List.mem_cons.mp hE with rfl | hEP
                · exact Finset.nonempty_iff_ne_empty.mpr hSD'
                · exact hD'P E hEP
            · simp only [depth]
              omega

private lemma depth_pos_ge_one_of_pool {n d : ℕ} {U T : Finset (Fin n)} {t : DecisionTree n}
    (hTU : T ⊆ U) (hTcard : 2 ≤ T.card) (hd : 1 ≤ d) (hdu : d < U.card)
    (ht : ValidOn U d [T] t) :
    1 ≤ depth t := by
  have hTne : T.Nonempty := Finset.card_pos.mp (by omega)
  rcases hTne with ⟨u₀, hu₀⟩
  have hGne : (family (U.erase u₀) (d - 1) []).Nonempty := by
    rw [← Finset.card_pos]
    have hEq : family (U.erase u₀) (d - 1) [] = (U.erase u₀).powersetCard (d - 1) := by
      simp [family]
    rw [hEq, Finset.card_powersetCard, Finset.card_erase_of_mem (hTU hu₀)]
    exact Nat.choose_pos (by omega)
  have hFcard : 2 ≤ (family U d [T]).card := by
    have h1 := card_family_erase_lt U T [] u₀ hTU hTcard hu₀ hd hdu hGne
    have h2 : 1 ≤ (family (U.erase u₀) (d - 1) []).card := Finset.card_pos.mpr hGne
    omega
  have hpow := card_le_two_pow_depth t (family U d [T])
    ((validOn_iff_distinguishes U d [T] t).mp ht)
  by_contra h0
  push Not at h0
  have hd0 : depth t = 0 := Nat.eq_zero_of_le_zero (by omega)
  rw [hd0, pow_zero] at hpow
  omega

/-! ### Section 4: `LowerBound`, monotonicity, `n ≤ 2 * d`, and Hu-Hwang-Wang -/

private def LowerBound (d m L : ℕ) : Prop :=
  ∀ (n : ℕ) (U : Finset (Fin n)), U.card = m →
    ∀ t : DecisionTree n, ValidOn U d [] t → L ≤ depth t

private lemma lowerBound_zero (d m : ℕ) : LowerBound d m 0 :=
  fun _ _ _ _ _ => Nat.zero_le _

private lemma lowerBound_mono_L {d m L₁ L₂ : ℕ} (h12 : L₁ ≤ L₂) (h : LowerBound d m L₂) :
    LowerBound d m L₁ :=
  fun n U hU t ht => le_trans h12 (h n U hU t ht)

private lemma lowerBound_mono_m {d m₁ m₂ L : ℕ} (h12 : m₁ ≤ m₂) (h : LowerBound d m₁ L) :
    LowerBound d m₂ L := by
  intro n U hU t ht
  rcases Finset.exists_subset_card_eq (hU.symm ▸ h12) with ⟨U₁, hU₁U, hU₁c⟩
  exact h n U₁ hU₁c t (fun D hD hDc hP => ht D (hD.trans hU₁U) hDc hP)

private lemma lowerBound_info {d m L : ℕ} (hpow : 2 ^ L < 2 * Nat.choose m d) :
    LowerBound d m L := by
  intro n U hU t ht
  have hdist : Distinguishes (U.powersetCard d) t := by
    intro D hD
    rw [Finset.mem_powersetCard] at hD
    exact ht D hD.1 hD.2 (fun _ h => nomatch h)
  apply depth_ge_of_pow_lt_two_mul_card hdist
  rw [Finset.card_powersetCard, hU]
  exact hpow

private lemma validOn_neg_of_node {n d : ℕ} {U S : Finset (Fin n)} {neg pos : DecisionTree n}
    (ht : ValidOn U d [] (.node S neg pos)) :
    ValidOn (U \ (S ∩ U)) d [] neg := by
  intro D hDU hDc _
  have hSD : S ∩ D = ∅ := by
    ext x
    simp only [Finset.mem_inter, Finset.notMem_empty, iff_false, not_and]
    intro hxS hxD
    have hx := Finset.mem_sdiff.mp (hDU hxD)
    exact hx.2 (Finset.mem_inter.mpr ⟨hxS, hx.1⟩)
  have h := ht D (hDU.trans Finset.sdiff_subset) hDc (fun _ h => nomatch h)
  simp only [follow, if_pos hSD] at h
  exact h

private lemma validOn_pos_pool_of_node {n d : ℕ} {U S : Finset (Fin n)} {neg pos : DecisionTree n}
    (ht : ValidOn U d [] (.node S neg pos)) :
    ValidOn U d [S ∩ U] pos := by
  intro D hDU hDc hDP
  have hne : (S ∩ U ∩ D).Nonempty := hDP (S ∩ U) List.mem_cons_self
  have hSD : S ∩ D ≠ ∅ := by
    intro h
    rcases hne with ⟨x, hx⟩
    rw [Finset.mem_inter, Finset.mem_inter] at hx
    have : x ∈ S ∩ D := Finset.mem_inter.mpr ⟨hx.1.1, hx.2⟩
    rw [h] at this
    exact Finset.notMem_empty x this
  have h := ht D hDU hDc (fun _ h => nomatch h)
  simp only [follow, if_neg hSD] at h
  exact h

private lemma validOn_pos_singleton_of_node {n d : ℕ} {U S : Finset (Fin n)} {u : Fin n}
    {neg pos : DecisionTree n} (hu : u ∈ U) (hSU : S ∩ U = {u}) (hd : 1 ≤ d)
    (ht : ValidOn U d [] (.node S neg pos)) :
    ValidOn (U.erase u) (d - 1) [] (substPos u pos) := by
  intro D' hD'U hD'c _
  have huD' : u ∉ D' := fun h => (Finset.mem_erase.mp (hD'U h)).1 rfl
  rw [follow_substPos u pos D' huD']
  have huS : u ∈ S := (Finset.mem_inter.mp (hSU ▸ Finset.mem_singleton_self u)).1
  have hSD : S ∩ insert u D' ≠ ∅ := by
    intro h
    have : u ∈ S ∩ insert u D' := Finset.mem_inter.mpr ⟨huS, Finset.mem_insert_self u D'⟩
    rw [h] at this
    exact Finset.notMem_empty u this
  have h := ht (insert u D')
    (Finset.insert_subset hu (hD'U.trans (Finset.erase_subset u U)))
    (by rw [Finset.card_insert_of_notMem huD', hD'c]; omega)
    (fun _ h => nomatch h)
  simp only [follow, if_neg hSD] at h
  rw [h, Finset.erase_insert huD']

private lemma validOn_pos_all_of_card_gt {n d : ℕ} {U S : Finset (Fin n)} {neg pos : DecisionTree n}
    (hgt : U.card - d < (S ∩ U).card) (ht : ValidOn U d [] (.node S neg pos)) :
    ValidOn U d [] pos := by
  intro D hDU hDc _
  have hSD : S ∩ D ≠ ∅ := by
    intro h
    have hsub : D ⊆ U \ (S ∩ U) := by
      intro x hx
      refine Finset.mem_sdiff.mpr ⟨hDU hx, fun hxSU => ?_⟩
      have hxS := (Finset.mem_inter.mp hxSU).1
      have : x ∈ S ∩ D := Finset.mem_inter.mpr ⟨hxS, hx⟩
      rw [h] at this
      exact Finset.notMem_empty x this
    have hc := Finset.card_le_card hsub
    have hleU : (S ∩ U).card ≤ U.card := Finset.card_le_card Finset.inter_subset_right
    rw [Finset.card_sdiff_of_subset Finset.inter_subset_right, hDc] at hc
    omega
  have h := ht D hDU hDc (fun _ h => nomatch h)
  simp only [follow, if_neg hSD] at h
  exact h

private lemma card_pos_pool {n d : ℕ} {U S' : Finset (Fin n)} (hS' : S' ⊆ U) :
    (family U d [S']).card = Nat.choose U.card d - Nat.choose (U.card - S'.card) d := by
  let A := U.powersetCard d
  let B := (U \ S').powersetCard d
  have hBA : B ⊆ A := Finset.powersetCard_mono Finset.sdiff_subset
  have hEq : family U d [S'] = A \ B := by
    ext D
    simp only [family, A, B, Finset.mem_filter, Finset.mem_sdiff, Finset.mem_powersetCard,
      List.mem_singleton, forall_eq]
    constructor
    · rintro ⟨⟨hDU, hDc⟩, ⟨x, hx⟩⟩
      refine ⟨⟨hDU, hDc⟩, ?_⟩
      rintro ⟨hDsdiff, _⟩
      rw [Finset.mem_inter] at hx
      exact (Finset.mem_sdiff.mp (hDsdiff hx.2)).2 hx.1
    · rintro ⟨⟨hDU, hDc⟩, hnot⟩
      refine ⟨⟨hDU, hDc⟩, ?_⟩
      by_contra hempty
      apply hnot
      refine ⟨?_, hDc⟩
      intro x hxD
      refine Finset.mem_sdiff.mpr ⟨hDU hxD, fun hxS' => hempty ⟨x, Finset.mem_inter.mpr ⟨hxS', hxD⟩⟩⟩
  rw [hEq, Finset.card_sdiff_of_subset hBA, Finset.card_powersetCard, Finset.card_powersetCard,
    Finset.card_sdiff_of_subset hS']

private lemma depth_pos_ge_of_leu {n d L : ℕ} {U S : Finset (Fin n)} {neg pos : DecisionTree n}
    (hS2 : 2 ≤ (S ∩ U).card) (hd : 1 ≤ d) (hdu : d < U.card)
    (ht : ValidOn U d [] (.node S neg pos))
    (hLB : LowerBound (d - 1) (U.card - 1) L) :
    L + 2 ≤ depth (.node S neg pos) := by
  have hpos_pool := validOn_pos_pool_of_node ht
  have hSsub : S ∩ U ⊆ U := Finset.inter_subset_right
  have hSne : (S ∩ U).Nonempty := Finset.card_pos.mp (by omega)
  rcases hSne with ⟨u₀, hu₀⟩
  have hpos_ge1 : 1 ≤ depth pos := depth_pos_ge_one_of_pool hSsub hS2 hd hdu hpos_pool
  rcases leu_lemma_2_7 (depth pos) d U (S ∩ U) [] u₀ pos
      hSsub hS2 hu₀ (fun _ h => nomatch h) hd hdu hpos_pool le_rfl with ⟨t', ht', ht'd⟩
  have hL : L ≤ depth t' :=
    hLB n (U.erase u₀) (Finset.card_erase_of_mem (hSsub hu₀)) t' ht'
  simp only [depth]
  omega

private lemma two_le_choose : ∀ (a b : ℕ), 1 ≤ b → b < a → 2 ≤ Nat.choose a b
  | 0, _, _, h => by omega
  | a + 1, 0, hb, _ => by omega
  | a + 1, b + 1, _, hba => by
      by_cases hb0 : b = 0
      · subst hb0; rw [Nat.choose_one_right]; omega
      · by_cases htop : b + 1 = a
        · rw [htop, Nat.choose_succ_self_right]; omega
        · rw [Nat.choose_succ_succ]
          simp only [Nat.succ_eq_add_one]
          have h1 := two_le_choose a (b + 1) (by omega) (by omega)
          omega

/-- Single-step diagonal reduction: M(d, m) ≥ L from M(d, m-1) ≥ L-1 and M(d-1, m-1) ≥ L-2. -/
private lemma lowerBound_diag_step {d m L : ℕ} (hd : 1 ≤ d) (hdm : d < m) (hL : 2 ≤ L)
    (hleft : LowerBound d (m - 1) (L - 1))
    (hdiag : LowerBound (d - 1) (m - 1) (L - 2)) :
    LowerBound d m L := by
  intro n U hU t ht
  induction t with
  | leaf c =>
      have hcard := card_le_two_pow_depth (.leaf c) (U.powersetCard d) (fun D hD => by
        rw [Finset.mem_powersetCard] at hD
        exact ht D hD.1 hD.2 (fun _ h => nomatch h))
      rw [Finset.card_powersetCard, hU, depth, pow_zero] at hcard
      have hge2 : 2 ≤ Nat.choose m d := two_le_choose m d hd hdm
      omega
  | node S neg pos ih_neg _ =>
      let S' := S ∩ U
      have hS'sub : S' ⊆ U := Finset.inter_subset_right
      by_cases h0 : S'.card = 0
      · have hS'e : S' = ∅ := Finset.card_eq_zero.mp h0
        have hneg : ValidOn U d [] neg := by
          have h := validOn_neg_of_node ht
          simpa [S', hS'e] using h
        have := ih_neg hneg
        simp only [depth]; omega
      · by_cases h1 : S'.card = 1
        · have hneg := validOn_neg_of_node ht
          have hUc : (U \ S').card = m - 1 := by
            rw [Finset.card_sdiff_of_subset hS'sub, hU, h1]
          have hL1 := hleft n (U \ S') hUc neg hneg
          simp only [depth]; omega
        · have h2 : 2 ≤ S'.card := by omega
          have hstep := depth_pos_ge_of_leu h2 hd (hU.symm ▸ hdm) ht (hU.symm ▸ hdiag)
          omega

/-- Exact minimax for all n ≤ 2 * d. -/
private lemma exact_le_two_mul_strong (m : ℕ) :
    ∀ (d : ℕ), 1 ≤ d → d < m → m ≤ 2 * d → LowerBound d m (m - 1) := by
  induction m using Nat.strongRecOn with
  | ind m ihm =>
      intro d hd hdm hle2 n U hU t ht
      induction t with
      | leaf c =>
          have hcard := card_le_two_pow_depth (.leaf c) (U.powersetCard d) (fun D hD => by
            rw [Finset.mem_powersetCard] at hD
            exact ht D hD.1 hD.2 (fun _ h => nomatch h))
          rw [Finset.card_powersetCard, hU, depth, pow_zero] at hcard
          have hch : 2 ≤ Nat.choose m d := two_le_choose m d hd hdm
          omega
      | node S neg pos ih_neg _ =>
          let S' := S ∩ U
          have hS'sub : S' ⊆ U := Finset.inter_subset_right
          by_cases h0 : S'.card = 0
          · have hS'e : S' = ∅ := Finset.card_eq_zero.mp h0
            have hneg : ValidOn U d [] neg := by
              have h := validOn_neg_of_node ht
              simpa [S', hS'e] using h
            have := ih_neg hneg
            simp only [depth]; omega
          · by_cases h1 : S'.card = 1
            · by_cases htop : m = d + 1
              · rcases Finset.card_eq_one.mp h1 with ⟨u, hu⟩
                have huU : u ∈ U := hS'sub (hu ▸ Finset.mem_singleton_self u)
                have hpos := validOn_pos_singleton_of_node huU hu hd ht
                by_cases hd1 : d = 1
                · simp only [depth]; omega
                · have hL := ihm (m - 1) (by omega) (d - 1) (by omega) (by omega) (by omega)
                    n (U.erase u) (by rw [Finset.card_erase_of_mem huU, hU])
                    (substPos u pos) hpos
                  have hsub := depth_substPos_le u pos
                  simp only [depth]; omega
              · have hneg := validOn_neg_of_node ht
                have hL := ihm (m - 1) (by omega) d hd (by omega) (by omega)
                  n (U \ S') (by rw [Finset.card_sdiff_of_subset hS'sub, hU, h1]) neg hneg
                simp only [depth]; omega
            · have h2 : 2 ≤ S'.card := by omega
              by_cases hd1 : d = 1
              · simp only [depth]; omega
              · by_cases hle2' : m - 1 ≤ 2 * (d - 1)
                · have hLB : LowerBound (d - 1) (m - 1) (m - 2) :=
                    ihm (m - 1) (by omega) (d - 1) (by omega) (by omega) hle2'
                  have hstep := depth_pos_ge_of_leu h2 hd (hU.symm ▸ hdm) ht
                    (by simpa [hU] using hLB)
                  omega
                · -- m = 2 * d, so m - 2 = 2 * (d - 1) < m - 1; apply lowerBound_mono_m
                  have hLB0 : LowerBound (d - 1) (m - 2) (m - 3) :=
                    ihm (m - 2) (by omega) (d - 1) (by omega) (by omega) (by omega)
                  have hLB : LowerBound (d - 1) (m - 1) (m - 3) :=
                    lowerBound_mono_m (by omega) hLB0
                  have hstep := depth_pos_ge_of_leu h2 hd (hU.symm ▸ hdm) ht
                    (by simpa [hU] using hLB)
                  omega

private lemma choose_le_two_mul_choose_pred {A B : ℕ} (hAB : B < A) (hle : A ≤ 2 * (A - B)) :
    Nat.choose A B ≤ 2 * Nat.choose (A - 1) B := by
  have hAeq : A = (A - 1) + 1 := by omega
  have habs : A * Nat.choose (A - 1) B = (A - B) * Nat.choose A B := by
    cases B with
    | zero =>
        simp
    | succ k =>
        have hstep : Nat.choose A (k + 1) = Nat.choose (A - 1) k + Nat.choose (A - 1) (k + 1) := by
          conv_lhs => rw [hAeq]
          rw [Nat.choose_succ_succ]
        have hright := Nat.choose_succ_right_eq (A - 1) k
        have hdiff : A - 1 - k = A - (k + 1) := by omega
        rw [hdiff] at hright
        have h1 : (A - (k + 1)) * Nat.choose A (k + 1) =
            (A - (k + 1)) * Nat.choose (A - 1) k + (A - (k + 1)) * Nat.choose (A - 1) (k + 1) := by
          rw [hstep, mul_add]
        have h2 : (A - (k + 1)) * Nat.choose (A - 1) k = (k + 1) * Nat.choose (A - 1) (k + 1) := by
          linarith
        have h3 : (k + 1) + (A - (k + 1)) = A := by omega
        calc A * Nat.choose (A - 1) (k + 1)
            = ((k + 1) + (A - (k + 1))) * Nat.choose (A - 1) (k + 1) := by rw [h3]
          _ = (k + 1) * Nat.choose (A - 1) (k + 1) + (A - (k + 1)) * Nat.choose (A - 1) (k + 1) := by
              rw [add_mul]
          _ = (A - (k + 1)) * Nat.choose (A - 1) k + (A - (k + 1)) * Nat.choose (A - 1) (k + 1) := by
              rw [h2]
          _ = (A - (k + 1)) * Nat.choose A (k + 1) := h1.symm
  have hmul : A * Nat.choose A B ≤ A * (2 * Nat.choose (A - 1) B) := by
    calc A * Nat.choose A B ≤ (2 * (A - B)) * Nat.choose A B :=
          Nat.mul_le_mul_right _ hle
      _ = 2 * ((A - B) * Nat.choose A B) := by ring
      _ = 2 * (A * Nat.choose (A - 1) B) := by rw [habs]
      _ = A * (2 * Nat.choose (A - 1) B) := by ring
  exact Nat.le_of_mul_le_mul_left hmul (by omega)

/-- Hu-Hwang-Wang (1981) lower bound. -/
private lemma hhw_lb :
    ∀ (q d m L : ℕ),
      q ≤ d → d < m → 2 * d ≤ m + q → L ≤ m - 1 →
      2 ^ L < 2 * 4 ^ q * Nat.choose (m - q) (d - q) →
      LowerBound d m L := by
  intro q
  induction q with
  | zero =>
      intro d m L _ _ _ _ hpow
      simp only [pow_zero, mul_one, Nat.sub_zero] at hpow
      exact lowerBound_info hpow
  | succ q ihq =>
      intro d m
      induction m using Nat.strongRecOn with
      | ind m ihm =>
          intro L hqd hdm h2d hLm hpow
          by_cases hle2d : m ≤ 2 * d
          · exact lowerBound_mono_L hLm (exact_le_two_mul_strong m d (by omega) hdm hle2d)
          · by_cases hL0 : L = 0
            · subst hL0; exact lowerBound_zero d m
            · by_cases hL1 : L = 1
              · subst hL1
                apply lowerBound_info
                have hch : 2 ≤ Nat.choose m d := two_le_choose m d (by omega) hdm
                omega
              · have hL2 : 2 ≤ L := by omega
                apply lowerBound_diag_step (by omega) hdm hL2
                · -- Left branch (d, m - 1, L - 1) with same q + 1
                  apply ihm (m - 1) (by omega) (L - 1) hqd (by omega) (by omega) (by omega)
                  have hA : m - (q + 1) ≤ 2 * ((m - (q + 1)) - (d - (q + 1))) := by omega
                  have hch := choose_le_two_mul_choose_pred (A := m - (q + 1)) (B := d - (q + 1))
                    (by omega) hA
                  have heqA : m - (q + 1) - 1 = m - 1 - (q + 1) := by omega
                  rw [heqA] at hch
                  have hpowL : 2 ^ L = 2 * 2 ^ (L - 1) := by
                    conv_lhs => rw [show L = (L - 1) + 1 by omega, Nat.pow_succ]
                    ring
                  have hmul : 2 * 2 ^ (L - 1) < 2 * (2 * 4 ^ (q + 1) * Nat.choose (m - 1 - (q + 1)) (d - (q + 1))) := by
                    calc 2 * 2 ^ (L - 1) = 2 ^ L := hpowL.symm
                      _ < 2 * 4 ^ (q + 1) * Nat.choose (m - (q + 1)) (d - (q + 1)) := hpow
                      _ ≤ 2 * 4 ^ (q + 1) * (2 * Nat.choose (m - 1 - (q + 1)) (d - (q + 1))) :=
                            Nat.mul_le_mul_left _ hch
                      _ = 2 * (2 * 4 ^ (q + 1) * Nat.choose (m - 1 - (q + 1)) (d - (q + 1))) := by ring
                  omega
                · -- Diagonal branch (d - 1, m - 1, L - 2) with q
                  apply ihq (d - 1) (m - 1) (L - 2) (by omega) (by omega) (by omega) (by omega)
                  have heqm : m - 1 - q = m - (q + 1) := by omega
                  have heqd : d - 1 - q = d - (q + 1) := by omega
                  rw [heqm, heqd]
                  have hpowL : 2 ^ L = 4 * 2 ^ (L - 2) := by
                    conv_lhs => rw [show L = (L - 2) + 2 by omega, Nat.pow_add]
                    ring
                  have h4q : 4 ^ (q + 1) = 4 * 4 ^ q := by rw [Nat.pow_succ]; ring
                  rw [hpowL, h4q] at hpow
                  linarith

/-- Downward monotonicity of HHW exact-minimax bound in `m` keeping `q` fixed. -/
private lemma hhw_exact_all_le {q d m_hi : ℕ}
    (hd : 1 ≤ d) (hqd : q ≤ d) (h2d : 2 * d ≤ m_hi + q)
    (hpow : 2 ^ (m_hi - 1) < 2 * 4 ^ q * Nat.choose (m_hi - q) (d - q)) :
    ∀ m : ℕ, d < m → m ≤ m_hi → LowerBound d m (m - 1) := by
  -- Induct on `k = m_hi - m` to descend from `m_hi` down to `m` while `m > 2 * d`.
  suffices hstep : ∀ k : ℕ, ∀ m : ℕ, m + k = m_hi → d < m → LowerBound d m (m - 1) by
    intro m hdm hmle
    exact hstep (m_hi - m) m (by omega) hdm
  suffices hdesc : ∀ k : ℕ, ∀ m : ℕ, m + k = m_hi → 2 * d < m →
      2 ^ (m - 1) < 2 * 4 ^ q * Nat.choose (m - q) (d - q) by
    intro k m hmk hdm
    by_cases hle2 : m ≤ 2 * d
    · exact exact_le_two_mul_strong m d hd hdm hle2
    · exact hhw_lb q d m (m - 1) hqd hdm (by omega) le_rfl (hdesc k m hmk (by omega))
  intro k
  induction k with
  | zero =>
      intro m hmk _
      have heq : m = m_hi := by omega
      subst heq
      exact hpow
  | succ k ihk =>
      intro m hmk hgt2
      have hprev := ihk (m + 1) (by omega) (by omega)
      have hA : (m + 1) - q ≤ 2 * (((m + 1) - q) - (d - q)) := by omega
      have hch := choose_le_two_mul_choose_pred (A := (m + 1) - q) (B := d - q) (by omega) hA
      have heqA : (m + 1) - q - 1 = m - q := by omega
      rw [heqA] at hch
      have hpow1 : 2 ^ m = 2 * 2 ^ (m - 1) := by
        conv_lhs => rw [show m = (m - 1) + 1 by omega, Nat.pow_succ]
        ring
      have hprev' : 2 * 2 ^ (m - 1) < 2 * (2 * 4 ^ q * Nat.choose (m - q) (d - q)) := by
        calc 2 * 2 ^ (m - 1) = 2 ^ m := hpow1.symm
          _ = 2 ^ ((m + 1) - 1) := by simp
          _ < 2 * 4 ^ q * Nat.choose ((m + 1) - q) (d - q) := hprev
          _ ≤ 2 * 4 ^ q * (2 * Nat.choose (m - q) (d - q)) := Nat.mul_le_mul_left _ hch
          _ = 2 * (2 * 4 ^ q * Nat.choose (m - q) (d - q)) := by ring
      omega

/-- One-step split lemma: proves `LowerBound d m L` by branching on root test size `k`. -/
private lemma lowerBound_split {d m L : ℕ} (hd : 1 ≤ d) (hdm : d < m) (hL : 1 ≤ L)
    (hk1 : LowerBound d (m - 1) (L - 1))
    (hk2 : ∀ k : ℕ, 2 ≤ k → k ≤ m - d →
      2 ^ L < 4 * (Nat.choose m d - Nat.choose (m - k) d) ∨
      LowerBound d (m - k) (L - 1)) :
    LowerBound d m L := by
  intro n U hU t ht
  induction t with
  | leaf c =>
      have hcard := card_le_two_pow_depth (.leaf c) (U.powersetCard d) (fun D hD => by
        rw [Finset.mem_powersetCard] at hD
        exact ht D hD.1 hD.2 (fun _ h => nomatch h))
      rw [Finset.card_powersetCard, hU, depth, pow_zero] at hcard
      have hch : 2 ≤ Nat.choose m d := two_le_choose m d hd hdm
      omega
  | node S neg pos ih_neg ih_pos =>
      let S' := S ∩ U
      have hS'sub : S' ⊆ U := Finset.inter_subset_right
      by_cases h0 : S'.card = 0
      · have hS'e : S' = ∅ := Finset.card_eq_zero.mp h0
        have hneg : ValidOn U d [] neg := by
          have h := validOn_neg_of_node ht
          simpa [S', hS'e] using h
        have := ih_neg hneg
        simp only [depth]; omega
      · by_cases h1 : S'.card = 1
        · have hneg := validOn_neg_of_node ht
          have hL1 := hk1 n (U \ S') (by rw [Finset.card_sdiff_of_subset hS'sub, hU, h1]) neg hneg
          simp only [depth]; omega
        · by_cases hgt : m - d < S'.card
          · have hpos := validOn_pos_all_of_card_gt (hU.symm ▸ hgt) ht
            have := ih_pos hpos
            simp only [depth]; omega
          · rcases hk2 S'.card (by omega) (by omega) with hpos_info | hneg_lb
            · have hpos_pool := validOn_pos_pool_of_node ht
              have hcard := card_pos_pool (d := d) hS'sub
              rw [hU] at hcard
              have hpow' : 2 ^ (L - 1) < 2 * (family U d [S']).card := by
                rw [hcard]
                have h2L : 2 ^ L = 2 * 2 ^ (L - 1) := by
                  conv_lhs => rw [show L = (L - 1) + 1 by omega, Nat.pow_succ]
                  ring
                omega
              have hdep := depth_ge_of_pow_lt_two_mul_card
                ((validOn_iff_distinguishes U d [S'] pos).mp hpos_pool) hpow'
              simp only [depth]; omega
            · have hneg := validOn_neg_of_node ht
              have hL1 := hneg_lb n (U \ S') (by rw [Finset.card_sdiff_of_subset hS'sub, hU]) neg hneg
              simp only [depth]; omega

/-- Iterated diagonal chain: descends `q` steps `(d, m, L) ↦ (d - q, m - q, L - 2 * q)`. -/
private lemma lowerBound_diag_chain :
    ∀ (q d m L : ℕ),
      q < d → d < m → 2 * q ≤ L →
      (∀ j : ℕ, j < q → LowerBound (d - j) (m - j - 1) (L - 2 * j - 1)) →
      LowerBound (d - q) (m - q) (L - 2 * q) →
      LowerBound d m L
  | 0, d, m, L, _, _, _, _, hbase => by simpa using hbase
  | q + 1, d, m, L, hqd, hdm, h2q, hleft, hbase => by
      apply lowerBound_diag_step (by omega) hdm (by omega)
      · exact hleft 0 (Nat.zero_lt_succ q)
      · apply lowerBound_diag_chain q (d - 1) (m - 1) (L - 2) (by omega) (by omega) (by omega)
        · intro j hj
          have h := hleft (j + 1) (by omega)
          have h1 : d - (j + 1) = d - 1 - j := by omega
          have h2 : m - (j + 1) - 1 = m - 1 - j - 1 := by omega
          have h3 : L - 2 * (j + 1) - 1 = L - 2 - 2 * j - 1 := by omega
          rwa [h1, h2, h3] at h
        · have h1 : d - (q + 1) = d - 1 - q := by omega
          have h2 : m - (q + 1) = m - 1 - q := by omega
          have h3 : L - 2 * (q + 1) = L - 2 - 2 * q := by omega
          rwa [h1, h2, h3] at hbase

/-! ### Section 5: Fast kernel binomial `chooseFast` and Vandermonde inequality -/

private def chooseFastAux (n k : ℕ) : ℕ → ℕ → ℕ
  | 0, acc => acc
  | r + 1, acc =>
      let i := k - (r + 1)
      chooseFastAux n k r (acc * (n - i) / (i + 1))

private lemma chooseFastAux_eq (n k : ℕ) :
    ∀ (r : ℕ), r ≤ k → chooseFastAux n k r (Nat.choose n (k - r)) = Nat.choose n k
  | 0, _ => by simp [chooseFastAux]
  | r + 1, hr => by
      simp only [chooseFastAux]
      have hstep : Nat.choose n (k - (r + 1)) * (n - (k - (r + 1))) / ((k - (r + 1)) + 1) =
          Nat.choose n (k - r) := by
        have h := Nat.choose_succ_right_eq n (k - (r + 1))
        have hidx : (k - (r + 1)) + 1 = k - r := by omega
        rw [hidx] at h ⊢
        rw [← h, Nat.mul_div_cancel _ (by omega)]
      rw [hstep]
      exact chooseFastAux_eq n k r (by omega)

private def chooseFast (n k : ℕ) : ℕ :=
  if k ≤ n then
    let j := min k (n - k)
    chooseFastAux n j j 1
  else 0

private lemma chooseFast_eq (n k : ℕ) : chooseFast n k = Nat.choose n k := by
  unfold chooseFast
  split_ifs with h
  · dsimp only
    have h1 : chooseFastAux n (min k (n - k)) (min k (n - k)) 1 = Nat.choose n (min k (n - k)) := by
      simpa using chooseFastAux_eq n (min k (n - k)) (min k (n - k)) le_rfl
    rw [h1]
    by_cases hmin : k ≤ n - k
    · rw [min_eq_left hmin]
    · rw [min_eq_right (by omega), Nat.choose_symm h]
  · exact (Nat.choose_eq_zero_of_lt (by omega)).symm

private def powFastAux (b : ℕ) : ℕ → ℕ → ℕ
  | 0, _ => 1
  | fuel + 1, n =>
      if n = 0 then 1
      else
        let h := powFastAux b fuel (n / 2)
        if n % 2 = 0 then h * h else b * (h * h)

private lemma powFastAux_eq (b : ℕ) :
    ∀ (fuel n : ℕ), n < 2 ^ fuel → powFastAux b fuel n = b ^ n
  | 0, n, hn => by
      have hn0 : n = 0 := by omega
      subst hn0; rfl
  | fuel + 1, n, hn => by
      simp only [powFastAux]
      by_cases hn0 : n = 0
      · subst hn0; simp
      · rw [if_neg hn0]
        have hlt : n / 2 < 2 ^ fuel := by
          rw [Nat.pow_succ] at hn; omega
        rw [powFastAux_eq b fuel (n / 2) hlt]
        have hdiv := Nat.div_add_mod n 2
        by_cases heven : n % 2 = 0
        · rw [if_pos heven, ← Nat.pow_add]
          congr 1; omega
        · rw [if_neg heven, ← Nat.pow_add, ← Nat.pow_succ']
          congr 1; omega

private def powFast (b n : ℕ) : ℕ :=
  if n < 1024 then powFastAux b 12 n else b ^ n

private lemma powFast_eq (b n : ℕ) : powFast b n = b ^ n := by
  unfold powFast
  split_ifs with h
  · exact powFastAux_eq b 12 n (by omega)
  · rfl

private lemma choose_mul_choose_le (n₁ k₁ : ℕ) :
    ∀ (n₂ k₂ : ℕ), Nat.choose n₁ k₁ * Nat.choose n₂ k₂ ≤ Nat.choose (n₁ + n₂) (k₁ + k₂)
  | 0, 0 => by simp
  | 0, k₂ + 1 => by simp
  | n₂ + 1, 0 => by
      simp only [Nat.choose_zero_right, mul_one, Nat.add_zero]
      exact Nat.choose_le_choose k₁ (by omega)
  | n₂ + 1, k₂ + 1 => by
      rw [Nat.choose_succ_succ n₂ k₂, mul_add]
      have h1 := choose_mul_choose_le n₁ k₁ n₂ k₂
      have h2 := choose_mul_choose_le n₁ k₁ n₂ (k₂ + 1)
      have heq1 : n₁ + (n₂ + 1) = (n₁ + n₂) + 1 := by omega
      have heq2 : k₁ + (k₂ + 1) = (k₁ + k₂) + 1 := by omega
      rw [heq1, heq2, Nat.choose_succ_succ]
      simp only [Nat.succ_eq_add_one] at h1 h2 ⊢
      have heq3 : k₁ + k₂ + 1 = k₁ + (k₂ + 1) := by omega
      rw [heq3]
      omega

/-! ### Section 6: Computable kernel checkers for c = 133 / 50 -/

private def hhwQOk (d m L q : ℕ) : Bool :=
  decide (q ≤ d) && decide (d < m) && decide (2 * d ≤ m + q) && decide (L ≤ m - 1) &&
  decide (powFast 2 L < 2 * powFast 4 q * chooseFast (m - q) (d - q))

private lemma hhwQOk_sound {d m L q : ℕ} (h : hhwQOk d m L q = true) :
    LowerBound d m L := by
  simp only [hhwQOk, Bool.and_eq_true, decide_eq_true_eq] at h
  rcases h with ⟨⟨⟨⟨hqd, hdm⟩, h2d⟩, hLm⟩, hpow⟩
  rw [powFast_eq, powFast_eq, chooseFast_eq] at hpow
  exact hhw_lb q d m L hqd hdm h2d hLm hpow

private def hhwFast (d m L : ℕ) : Bool :=
  if L == 0 then true
  else if 1 ≤ d && d < m && m ≤ 2 * d && L ≤ m - 1 then true
  else
    let q0 := (4 * d - m) / 3
    hhwQOk d m L 0 ||
    hhwQOk d m L (q0 - 2) ||
    hhwQOk d m L (q0 - 1) ||
    hhwQOk d m L q0 ||
    hhwQOk d m L (q0 + 1) ||
    hhwQOk d m L (q0 + 2)

private lemma hhwFast_sound {d m L : ℕ} (h : hhwFast d m L = true) :
    LowerBound d m L := by
  unfold hhwFast at h
  split_ifs at h with hL0 h2d
  · simp only [beq_iff_eq] at hL0
    subst hL0
    exact lowerBound_zero d m
  · simp only [Bool.and_eq_true, decide_eq_true_eq] at h2d
    rcases h2d with ⟨⟨⟨hd1, hdm⟩, hm2d⟩, hLm⟩
    exact lowerBound_mono_L hLm (exact_le_two_mul_strong m d hd1 hdm hm2d)
  · simp only [Bool.or_eq_true] at h
    rcases h with (((((h0 | h1) | h2) | h3) | h4) | h5)
    · exact hhwQOk_sound h0
    · exact hhwQOk_sound h1
    · exact hhwQOk_sound h2
    · exact hhwQOk_sound h3
    · exact hhwQOk_sound h4
    · exact hhwQOk_sound h5

private def allRangeAux (p : ℕ → Bool) : ℕ → ℕ → ℕ → Bool
  | 0, lo, hi => if hi ≤ lo then true else p lo
  | fuel + 1, lo, hi =>
      if hi ≤ lo then true
      else if lo + 1 = hi then p lo
      else
        let mid := (lo + hi) / 2
        allRangeAux p fuel lo mid && allRangeAux p fuel mid hi

private lemma allRangeAux_sound (p : ℕ → Bool) :
    ∀ (fuel lo hi : ℕ), hi - lo ≤ 2 ^ fuel → allRangeAux p fuel lo hi = true →
      ∀ j : ℕ, lo ≤ j → j < hi → p j = true
  | 0, lo, hi, hle, h, j, hlo, hhi => by
      simp only [allRangeAux, if_neg (show ¬ hi ≤ lo by omega)] at h
      have hjeq : j = lo := by omega
      subst hjeq; exact h
  | fuel + 1, lo, hi, hle, h, j, hlo, hhi => by
      simp only [allRangeAux] at h
      rw [if_neg (by omega)] at h
      by_cases h1 : lo + 1 = hi
      · rw [if_pos h1] at h
        have hjeq : j = lo := by omega
        subst hjeq; exact h
      · rw [if_neg h1, Bool.and_eq_true] at h
        rw [Nat.pow_succ] at hle
        by_cases hj : j < (lo + hi) / 2
        · exact allRangeAux_sound p fuel lo ((lo + hi) / 2) (by omega) h.1 j hlo hj
        · exact allRangeAux_sound p fuel ((lo + hi) / 2) hi (by omega) h.2 j (by omega) hhi

private def allNatBelow (bound : ℕ) (p : ℕ → Bool) : Bool :=
  allRangeAux p 10 0 bound

private lemma allNatBelow_sound {bound : ℕ} {p : ℕ → Bool} (hb : bound ≤ 1024)
    (h : allNatBelow bound p = true) : ∀ j : ℕ, j < bound → p j = true := by
  intro j hj
  exact allRangeAux_sound p 10 0 bound (by omega) h j (Nat.zero_le j) hj

private def splitCheckHHW (d m L : ℕ) : Bool :=
  decide (1 ≤ d) && decide (d < m) && decide (1 ≤ L) &&
  decide (m - d + 1 ≤ 1024) &&
  hhwFast d (m - 1) (L - 1) &&
  let c_md := chooseFast m d
  let pL := powFast 2 L
  allNatBelow (m - d + 1) (fun k =>
    if k < 2 then true
    else decide (pL < 4 * (c_md - chooseFast (m - k) d)) || hhwFast d (m - k) (L - 1))

private lemma splitCheckHHW_sound {d m L : ℕ} (h : splitCheckHHW d m L = true) :
    LowerBound d m L := by
  simp only [splitCheckHHW, Bool.and_eq_true, decide_eq_true_eq] at h
  rcases h with ⟨⟨⟨⟨⟨hd, hdm⟩, hL⟩, hbd⟩, hk1⟩, hall⟩
  apply lowerBound_split hd hdm hL (hhwFast_sound hk1)
  intro k hk2 hkle
  have hk := allNatBelow_sound hbd hall k (by omega)
  rw [if_neg (by omega), Bool.or_eq_true, decide_eq_true_eq] at hk
  rcases hk with hinfo | hneg
  · left
    rwa [powFast_eq, chooseFast_eq, chooseFast_eq] at hinfo
  · right
    exact hhwFast_sound hneg

private def singleSplitCaseOk (d m q : ℕ) : Bool :=
  decide (q < d) && decide (d < m) && decide (2 * q ≤ m - 1) && decide (q ≤ 1024) &&
  allNatBelow q (fun j => hhwFast (d - j) (m - j - 1) (m - 1 - 2 * j - 1)) &&
  splitCheckHHW (d - q) (m - q) (m - 1 - 2 * q)

private lemma singleSplitCaseOk_sound {d m q : ℕ} (h : singleSplitCaseOk d m q = true) :
    LowerBound d m (m - 1) := by
  simp only [singleSplitCaseOk, Bool.and_eq_true, decide_eq_true_eq] at h
  rcases h with ⟨⟨⟨⟨⟨hqd, hdm⟩, h2q⟩, hqb⟩, hleft⟩, hbase⟩
  exact lowerBound_diag_chain q d m (m - 1) hqd hdm h2q
    (fun j hj => hhwFast_sound (allNatBelow_sound hqb hleft j hj))
    (splitCheckHHW_sound hbase)

/-- All 13 single-split cases (d, m, q) for d ≤ 50, m = 133 * d / 50. -/
private def singleSplitCases : List (ℕ × ℕ × ℕ) :=
  [(14, 37, 5), (17, 45, 6), (20, 53, 8), (23, 61, 10), (26, 69, 11),
   (29, 77, 12), (31, 82, 12), (35, 93, 15), (38, 101, 16), (41, 109, 17),
   (44, 117, 18), (47, 125, 19), (50, 133, 20)]

private lemma singleSplitCases_ok :
    singleSplitCases.all (fun p => singleSplitCaseOk p.1 p.2.1 p.2.2) = true := by
  decide

private lemma lowerBound_of_mem_singleSplit {d m q : ℕ} (hmem : (d, m, q) ∈ singleSplitCases) :
    LowerBound d m (m - 1) := by
  have hall := singleSplitCases_ok
  rw [List.all_eq_true] at hall
  exact singleSplitCaseOk_sound (hall (d, m, q) hmem)

/-- Special case (d = 32, m = 85) via (15, 66) ≥ 49 → (17, 68) ≥ 53 → (17, 70) ≥ 54 → (32, 85) ≥ 84. -/
private lemma lb_15_66 : LowerBound 15 66 49 :=
  splitCheckHHW_sound (by decide)

private lemma lb_17_68 : LowerBound 17 68 53 := by
  have hleft : allNatBelow 2 (fun j => hhwFast (17 - j) (68 - j - 1) (53 - 2 * j - 1)) = true := by
    decide
  exact lowerBound_diag_chain 2 17 68 53 (by omega) (by omega) (by omega)
    (fun j hj => hhwFast_sound (allNatBelow_sound (by omega) hleft j hj))
    lb_15_66

private lemma lb_17_70 : LowerBound 17 70 54 := by
  have hk1 : hhwFast 17 69 53 = true := by decide
  have hk3 : allNatBelow (70 - 17 + 1) (fun k =>
      if k < 3 then true
      else decide (powFast 2 54 < 4 * (chooseFast 70 17 - chooseFast (70 - k) 17)) ||
           hhwFast 17 (70 - k) 53) = true := by
    decide
  apply lowerBound_split (by omega) (by omega) (by omega) (hhwFast_sound hk1)
  intro k hk2 hkle
  by_cases hkeq2 : k = 2
  · right
    subst hkeq2
    exact lb_17_68
  · have hk := allNatBelow_sound (by omega) hk3 k (by omega)
    rw [if_neg (by omega), Bool.or_eq_true, decide_eq_true_eq] at hk
    rcases hk with hinfo | hneg
    · left
      rwa [powFast_eq, chooseFast_eq, chooseFast_eq] at hinfo
    · right
      exact hhwFast_sound hneg

private lemma lb_32_85 : LowerBound 32 85 84 := by
  have hleft : allNatBelow 15 (fun j => hhwFast (32 - j) (85 - j - 1) (84 - 2 * j - 1)) = true := by
    decide
  exact lowerBound_diag_chain 15 32 85 84 (by omega) (by omega) (by omega)
    (fun j hj => hhwFast_sound (allNatBelow_sound (by omega) hleft j hj))
    lb_17_70

/-- Checker for all d ≤ 50 (direct HHW up to m_hi, where m_hi is 133 * d / 50 or 133 * d / 50 - 1
    for the 14 special pairs). -/
private def hhwExactAllCheck (d m_hi : ℕ) : Bool :=
  if m_hi ≤ 2 * d then true
  else
    let q0 := (4 * d - m_hi) / 3
    hhwQOk d m_hi (m_hi - 1) 0 ||
    hhwQOk d m_hi (m_hi - 1) (q0 - 2) ||
    hhwQOk d m_hi (m_hi - 1) (q0 - 1) ||
    hhwQOk d m_hi (m_hi - 1) q0 ||
    hhwQOk d m_hi (m_hi - 1) (q0 + 1) ||
    hhwQOk d m_hi (m_hi - 1) (q0 + 2)

private lemma hhwExactAllCheck_sound {d m_hi : ℕ} (hd : 1 ≤ d)
    (h : hhwExactAllCheck d m_hi = true) :
    ∀ m : ℕ, d < m → m ≤ m_hi → LowerBound d m (m - 1) := by
  unfold hhwExactAllCheck at h
  split_ifs at h with hle2
  · intro m hdm hmle
    exact exact_le_two_mul_strong m d hd hdm (by omega)
  · simp only [Bool.or_eq_true] at h
    have hex : ∃ q : ℕ, hhwQOk d m_hi (m_hi - 1) q = true := by
      rcases h with (((((h0 | h1) | h2) | h3) | h4) | h5)
      · exact ⟨_, h0⟩
      · exact ⟨_, h1⟩
      · exact ⟨_, h2⟩
      · exact ⟨_, h3⟩
      · exact ⟨_, h4⟩
      · exact ⟨_, h5⟩
    rcases hex with ⟨q, hq⟩
    simp only [hhwQOk, Bool.and_eq_true, decide_eq_true_eq] at hq
    rcases hq with ⟨⟨⟨⟨hqd, _⟩, h2d⟩, _⟩, hpow⟩
    rw [powFast_eq, powFast_eq, chooseFast_eq] at hpow
    exact hhw_exact_all_le hd hqd h2d hpow

private def isSpecialD (d : ℕ) : Bool :=
  d == 14 || d == 17 || d == 20 || d == 23 || d == 26 || d == 29 || d == 31 ||
  d == 32 || d == 35 || d == 38 || d == 41 || d == 44 || d == 47 || d == 50

private lemma smallD_hhw_ok :
    allNatBelow 51 (fun d =>
      if d = 0 then true
      else
        let m_hi := 133 * d / 50
        if isSpecialD d then hhwExactAllCheck d (m_hi - 1)
        else hhwExactAllCheck d m_hi) = true := by
  decide

private lemma lowerBound_small_d {d m : ℕ} (hd1 : 1 ≤ d) (hd50 : d ≤ 50)
    (hdm : d < m) (hm : 50 * m ≤ 133 * d) :
    LowerBound d m (m - 1) := by
  have hmle : m ≤ 133 * d / 50 := by omega
  have hchk := allNatBelow_sound (by omega) smallD_hhw_ok d (by omega)
  rw [if_neg (by omega)] at hchk
  dsimp only at hchk
  by_cases hsp : isSpecialD d = true
  · rw [if_pos hsp] at hchk
    by_cases htop : m = 133 * d / 50
    · subst htop
      simp only [isSpecialD, Bool.or_eq_true, beq_iff_eq] at hsp
      rcases hsp with (((((((((((((rfl | rfl) | rfl) | rfl) | rfl) | rfl) | rfl) | rfl) | rfl) | rfl) | rfl) | rfl) | rfl) | rfl)
      · exact lowerBound_of_mem_singleSplit (by decide : (14, 37, 5) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (17, 45, 6) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (20, 53, 8) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (23, 61, 10) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (26, 69, 11) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (29, 77, 12) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (31, 82, 12) ∈ singleSplitCases)
      · exact lb_32_85
      · exact lowerBound_of_mem_singleSplit (by decide : (35, 93, 15) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (38, 101, 16) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (41, 109, 17) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (44, 117, 18) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (47, 125, 19) ∈ singleSplitCases)
      · exact lowerBound_of_mem_singleSplit (by decide : (50, 133, 20) ∈ singleSplitCases)
    · exact hhwExactAllCheck_sound hd1 hchk m hdm (by omega)
  · rw [if_neg hsp] at hchk
    exact hhwExactAllCheck_sound hd1 hchk m hdm hmle

/-! ### Section 7: Vandermonde tail certificate for all d ≥ 51 -/

set_option maxRecDepth 4096 in
private lemma vandermonde_block_ok :
    powFast 2 399 ≤ powFast 4 67 * chooseFast (399 - 67) (150 - 67) := by
  decide

set_option maxRecDepth 4096 in
private lemma tail_base_ok :
    allNatBelow 150 (fun idx =>
      let d := idx + 51
      let m := 133 * d / 50
      let q := (4 * d - m) / 3
      hhwQOk d m (m - 1) q) = true := by
  decide

private lemma tail_hhw_witness :
    ∀ d : ℕ, 51 ≤ d →
      ∃ q : ℕ, q ≤ d ∧ 2 * d ≤ 133 * d / 50 + q ∧
        2 ^ (133 * d / 50 - 1) < 2 * 4 ^ q * Nat.choose (133 * d / 50 - q) (d - q) := by
  intro d
  induction d using Nat.strongRecOn with
  | ind d ihd =>
      intro hd51
      by_cases hd200 : d ≤ 200
      · have hchk := allNatBelow_sound (by omega) tail_base_ok (d - 51) (by omega)
        have hdeq : d - 51 + 51 = d := by omega
        dsimp only at hchk
        rw [hdeq] at hchk
        simp only [hhwQOk, Bool.and_eq_true, decide_eq_true_eq] at hchk
        rcases hchk with ⟨⟨⟨⟨hqd, _⟩, h2d⟩, _⟩, hpow⟩
        rw [powFast_eq, powFast_eq, chooseFast_eq] at hpow
        exact ⟨(4 * d - 133 * d / 50) / 3, hqd, h2d, hpow⟩
      · have hd'51 : 51 ≤ d - 150 := by omega
        rcases ihd (d - 150) (by omega) hd'51 with ⟨q', hq'd, h2d', hpow'⟩
        let d' := d - 150
        let m' := 133 * d' / 50
        have hd_eq : d = d' + 150 := by omega
        have hm_eq : 133 * d / 50 = m' + 399 := by
          have : 133 * d = 133 * d' + 399 * 50 := by omega
          rw [this, Nat.add_mul_div_right _ _ (by omega)]
        refine ⟨q' + 67, by omega, by omega, ?_⟩
        rw [hm_eq]
        have hpow_split : 2 ^ (m' + 399 - 1) = 2 ^ (m' - 1) * 2 ^ 399 := by
          have hge1 : 1 ≤ m' := by omega
          have heq : m' + 399 - 1 = (m' - 1) + 399 := by omega
          rw [heq]
          exact pow_add 2 (m' - 1) 399
        have h4_split : 4 ^ (q' + 67) = 4 ^ q' * 4 ^ 67 := Nat.pow_add 4 q' 67
        have hpos399 : 0 < 2 ^ 399 := pow_pos (by omega : 0 < 2) 399
        have hblock : 2 ^ 399 ≤ 4 ^ 67 * Nat.choose (399 - 67) (150 - 67) := by
          have h := vandermonde_block_ok
          rwa [powFast_eq, powFast_eq, chooseFast_eq] at h
        have hvand : Nat.choose (m' - q') (d' - q') * Nat.choose (399 - 67) (150 - 67) ≤
            Nat.choose (m' + 399 - (q' + 67)) (d - (q' + 67)) := by
          have h1 : (m' - q') + (399 - 67) = m' + 399 - (q' + 67) := by clear hblock hpow_split hpos399; omega
          have h2 : (d' - q') + (150 - 67) = d - (q' + 67) := by clear hblock hpow_split hpos399; omega
          rw [← h1, ← h2]
          exact choose_mul_choose_le (m' - q') (d' - q') (399 - 67) (150 - 67)
        calc 2 ^ (m' + 399 - 1)
            = 2 ^ (m' - 1) * 2 ^ 399 := hpow_split
          _ < (2 * 4 ^ q' * Nat.choose (m' - q') (d' - q')) * 2 ^ 399 :=
              Nat.mul_lt_mul_of_pos_right hpow' hpos399
          _ ≤ (2 * 4 ^ q' * Nat.choose (m' - q') (d' - q')) *
                (4 ^ 67 * Nat.choose (399 - 67) (150 - 67)) :=
              Nat.mul_le_mul_left _ hblock
          _ = 2 * (4 ^ q' * 4 ^ 67) *
                (Nat.choose (m' - q') (d' - q') * Nat.choose (399 - 67) (150 - 67)) := by ring
          _ = 2 * 4 ^ (q' + 67) *
                (Nat.choose (m' - q') (d' - q') * Nat.choose (399 - 67) (150 - 67)) := by
              rw [h4_split]
          _ ≤ 2 * 4 ^ (q' + 67) * Nat.choose (m' + 399 - (q' + 67)) (d - (q' + 67)) :=
              Nat.mul_le_mul_left _ hvand

private lemma lowerBound_all_d {d m : ℕ} (hd : 1 ≤ d) (hdm : d < m) (hm : 50 * m ≤ 133 * d) :
    LowerBound d m (m - 1) := by
  by_cases hd50 : d ≤ 50
  · exact lowerBound_small_d hd hd50 hdm hm
  · rcases tail_hhw_witness d (by omega) with ⟨q, hqd, h2d, hpow⟩
    exact hhw_exact_all_le hd hqd h2d hpow m hdm (by omega)

private lemma exactMinimax_of_ratio {d n : ℕ} (hd : 1 ≤ d) (hnd : d < n)
    (hratio : (n : ℚ) ≤ (133 / 50 : ℚ) * (d : ℚ)) :
    ExactMinimax d n := by
  have h50 : 50 * n ≤ 133 * d := by
    have hq : ((50 * n : ℕ) : ℚ) ≤ ((133 * d : ℕ) : ℚ) := by
      push_cast
      linarith
    exact_mod_cast hq
  refine ⟨?_, exists_valid_depth_le d n hd hnd⟩
  intro t ht
  have hLB := lowerBound_all_d hd hnd h50
  exact hLB n Finset.univ (Finset.card_fin n) t (fun D _ hDc _ => ht D hDc)

end GroupTestingHHWProof

theorem Bio.group_testing_hu_hwang_wang_cutoff.proof :
    ∃ c : ℚ, 21 / 8 < c ∧ c ≤ 3 ∧
      ∀ d n : ℕ, 1 ≤ d → d < n → (n : ℚ) ≤ c * (d : ℚ) →
        Bio.group_testing_hu_hwang_wang_cutoff.ExactMinimax d n :=
  ⟨133 / 50, by norm_num, by norm_num, fun _ _ hd hnd hr =>
    GroupTestingHHWProof.exactMinimax_of_ratio hd hnd hr⟩

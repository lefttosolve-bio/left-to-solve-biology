import Mathlib
import Statements.«random-edge-auso-semismooth-fitness-landscape»

/-!
# Random-Edge on multiallelic (`k`-ary) grid AUSOs and the binary hypercube

Proves a strictly stronger higher-level generalization of
`Bio.random_edge_auso_semismooth_fitness_landscape.statement` (merged in PR #12):

1. **Grid outdegree-vector bijection (`KaryAUSO.degree_genfun`,
   `KaryAUSO.refinedIndex_bijective`).** For every `k ≥ 1`, `n : ℕ`, and
   every acyclic unique-sink orientation `O` of the `k`-ary grid
   `{0, …, k - 1}^n` (a multiallelic semismooth fitness landscape), a
   subgrid-sink binomial counting identity gives the generating function
   `∑ v, ∏ i, y i ^ outdegIn O v i = ∏ i, ∑ d < k, y i ^ d`, and base-`k`
   polynomial coefficient comparison proves the refined-index bijection
   `v ↦ (fun i => ⟨outdegIn O v i, outdegIn_lt hk O v i⟩)`.

2. **`GL(m, ZMod 2)` pairwise entropy inequality
   (`KaryAUSO.pow_two_pairwise_entropy`).** Averaging the cube entropy
   inequality over all invertible `ZMod 2`-linear maps gives, for every
   `m ≥ 1` and `a : (Fin m → ZMod 2) → ℝ` with `∀ x, 0 ≤ a x`,
   `(1/2) * ∑ x, ∑ y ∈ univ.erase x, bh (a x) (a y) ≤ ((2^m - 1) / m) * fiberH a`
   (attained at constant `a ≡ 1`, though sharpness is not formalized separately).
   Padding arbitrary `k ≥ 2` to `K = 2 ^ Nat.clog 2 k` yields a fiber-entropy
   lower bound with `sK k = m * log 2 / (K - 1)` and `cK k = 2 * sK k`.

3. **Higher-level multiallelic Random-Edge upper bound
   (`KaryAUSO.entropy_bound`, `KaryAUSO.binary_asymptotic_bound`).**
   For every `k ≥ 2`, `n ≥ 1`, every `k`-ary grid AUSO `O`, and every start `v`,
   `expSteps O v ≤ exp 2 * (k - 1) * (sK k + 1) * n * (B_K k)^n`,
   where `B_K k = ∑_{d=0}^{k-1} (2 ^ Nat.clog 2 k) ^ (-2d / (2 ^ Nat.clog 2 k - 1))`.
   Notable cases (with `B_K 2 = 5/4` formalized in `B_K_two` and
   `binary_asymptotic_bound`; larger-`k` asymptotics are analytic remarks):
   * `k = 2` (biallelic): `B_K 2 = 5/4 = 1.25` (giving `O(n · (5/4)^n)`);
   * `k = 4` (DNA nucleotides): `B_K 4 = 1 + 4^{-2/3} + 4^{-4/3} + 4^{-2} ≈ 1.617`;
   * `k = 2^m` as `m → ∞`: `B_K k ~ k / (2 log k) ≪ k`.

4. **Binary hypercube corollary
   (`Bio.random_edge_auso_semismooth_fitness_landscape.proof`).**
   Specializing `KaryAUSO` at `k = 2` with the exact tangent at `t₀ = 1/2`
   (slope `(1/2) log 3`, intercept `(3/2) log 3 - log 2 + (1/2) log 3 · log 2`),
   exact sink-boundary cancellation, the co-face missed-vertex bound
   (`n = 4, d = 2, 3`), and the forced-step facet drop (`n = 1` and `d = 1`
   at `n = 4, 5`), we prove the upper branch of the official statement with
   explicit `c = 44/25 = 1.76 < 9/5` for all `n`, `O`, and `v`.
   (Whether `E(n) = 2^{o(n)}` and improving lower bounds remain open.)

All proofs are self-contained and verified with zero `sorry`, no custom
axioms (only `propext`, `Classical.choice`, `Quot.sound`), and zero
`native_decide`. The official statement file is from merged PR #12
(`@ChaloupeMusic`, also referencing community PR #91).
-/

namespace KaryAUSO

open Real Finset
open scoped BigOperators

/-! ## Section 1: Ordered DAG flow and suffix entropy matrix -/

def flowOut {E : Type} [Fintype E] (p : E → ℕ) (i : ℕ) : Finset E :=
  Finset.univ.filter (fun e => p e = i)

def GoodFlow {E : Type} [Fintype E] (p q : E → ℕ) (m s : ℕ) (w : ℕ → ℝ) : Prop :=
  (∀ i, 0 ≤ w i) ∧ (∀ i, w i ≤ 1) ∧ (∀ i, i < s → w i = 0) ∧
  0 < w s ∧ w m = 1 ∧
  ∀ f : ℕ → ℝ, ∑ e, w (p e) * (f (p e) - f (q e)) = f s - f m

private lemma sum_div_eq {E : Type} (S : Finset E) (g : E → ℝ) (y : ℝ) :
    (∑ e ∈ S, g e) / y = ∑ e ∈ S, g e / y := by
  simp only [div_eq_mul_inv, Finset.sum_mul]

lemma exists_goodFlow {E : Type} [Fintype E] (p q : E → ℕ) (m : ℕ)
    (hord : ∀ e, p e < q e) (hend : ∀ e, q e ≤ m)
    (hlive : ∀ i, 1 ≤ i → i < m → (flowOut p i).Nonempty)
    (s : ℕ) (hs : 1 ≤ s) (hm : s ≤ m) : ∃ w, GoodFlow p q m s w := by
  classical
  suffices aux : ∀ k i : ℕ, 1 ≤ i → i ≤ m → m - i ≤ k → ∃ w, GoodFlow p q m i w from
    aux (m - s) s hs hm le_rfl
  have hlast : ∃ w, GoodFlow p q m m w := by
    refine ⟨fun i => if i = m then 1 else 0, ?_, ?_, ?_, by simp, by simp, ?_⟩
    · intro i; dsimp only; split_ifs <;> norm_num
    · intro i; dsimp only; split_ifs <;> norm_num
    · intro i hi; simp [hi.ne]
    · intro f
      have hne : ∀ e, p e ≠ m := fun e => (lt_of_lt_of_le (hord e) (hend e)).ne
      simp [hne]
  intro k
  induction k with
  | zero =>
    intro i hi hle hk
    have : i = m := by omega
    exact this ▸ hlast
  | succ k ih =>
    intro i hi hle hk
    by_cases heq : i = m
    · exact heq ▸ hlast
    have hlt : i < m := by omega
    let A := flowOut p i
    have hApos : 0 < (A.card : ℝ) := Nat.cast_pos.mpr (Finset.card_pos.mpr (hlive i hi hlt))
    have hq : ∀ e ∈ A, i < q e := fun e he => (Finset.mem_filter.mp he).2 ▸ hord e
    have hex : ∀ e : E, ∃ g, e ∈ A → GoodFlow p q m (q e) g := by
      intro e
      by_cases he : e ∈ A
      · have hqi := hq e he
        obtain ⟨g, hg⟩ := ih (q e) (by omega) (hend e) (by omega)
        exact ⟨g, fun _ => hg⟩
      · exact ⟨fun _ => 0, fun h => (he h).elim⟩
    choose g hg using hex
    let w : ℕ → ℝ := fun a => ((if a = i then (1 : ℝ) else 0) + ∑ e ∈ A, g e a) / (A.card : ℝ)
    have hzero : ∀ a, a ≤ i → ∑ e ∈ A, g e a = 0 := fun a ha =>
      Finset.sum_eq_zero fun e he => (hg e he).2.2.1 a (lt_of_le_of_lt ha (hq e he))
    refine ⟨w, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · intro a
      exact div_nonneg (add_nonneg (by split_ifs <;> norm_num)
        (Finset.sum_nonneg fun e he => (hg e he).1 a)) hApos.le
    · intro a
      dsimp only [w]
      rw [div_le_iff₀ hApos, one_mul]
      by_cases ha : a = i
      · subst ha
        rw [if_pos rfl, hzero a le_rfl, add_zero]
        exact_mod_cast (show 1 ≤ A.card from Finset.card_pos.mpr (hlive a hi hlt))
      · rw [if_neg ha, zero_add]
        calc ∑ e ∈ A, g e a ≤ ∑ _e ∈ A, (1 : ℝ) := Finset.sum_le_sum fun e he => (hg e he).2.1 a
          _ = (A.card : ℝ) := by simp
    · intro a ha
      simp [w, ha.ne, hzero a ha.le]
    · dsimp only [w]
      rw [if_pos rfl, hzero i le_rfl, add_zero]
      exact div_pos one_pos hApos
    · dsimp only [w]
      have hsum : ∑ e ∈ A, g e m = ∑ _e ∈ A, (1 : ℝ) :=
        Finset.sum_congr rfl fun e he => (hg e he).2.2.2.2.1
      simp [hlt.ne', hsum, hApos.ne']
    · intro f
      let y : E → ℝ := fun e => f (p e) - f (q e)
      have h1 : ∑ e, (if p e = i then (1 : ℝ) else 0) * y e = ∑ e ∈ A, (f i - f (q e)) := by
        simp only [ite_mul, one_mul, zero_mul, ← Finset.sum_filter]
        refine Finset.sum_congr rfl fun e he => ?_
        dsimp only [y]
        rw [(Finset.mem_filter.mp he).2]
      have h2 : ∑ e, (∑ a ∈ A, g a (p e)) * y e = ∑ a ∈ A, (f (q a) - f m) := by
        simp_rw [Finset.sum_mul]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun a ha => (hg a ha).2.2.2.2.2 f
      calc ∑ e, w (p e) * y e
          = (∑ e, (if p e = i then (1 : ℝ) else 0) * y e +
             ∑ e, (∑ a ∈ A, g a (p e)) * y e) / (A.card : ℝ) := by
              rw [← Finset.sum_add_distrib, sum_div_eq]
              refine Finset.sum_congr rfl fun e _ => ?_
              dsimp only [w]; ring
        _ = (∑ e ∈ A, (f i - f m)) / (A.card : ℝ) := by
              rw [h1, h2, ← Finset.sum_add_distrib]
              congr 1; exact Finset.sum_congr rfl fun e _ => by ring
        _ = f i - f m := by
              rw [Finset.sum_const, nsmul_eq_mul, mul_div_cancel_left₀ _ hApos.ne']

lemma goodFlow_reach {E : Type} [Fintype E] {p q : E → ℕ} {m s : ℕ} {w : ℕ → ℝ}
    (hw : GoodFlow p q m s w) (e : E) (he : w (p e) ≠ 0) : w (q e) ≠ 0 := by
  classical
  intro hz
  obtain ⟨hnn, _, _, hs, hm, hbal⟩ := hw
  have hne : m ≠ q e := fun h => one_ne_zero (hm.symm.trans (h ▸ hz))
  let f : ℕ → ℝ := fun i => if i = q e then 1 else 0
  have hpf : ∀ a : E, w (p a) * f (p a) = 0 := fun a => by
    by_cases h : p a = q e <;> simp [f, h, hz]
  have hpos : 0 < ∑ a, w (p a) * f (q a) :=
    Finset.sum_pos' (fun a _ => mul_nonneg (hnn _) (by dsimp only [f]; split_ifs <;> norm_num))
      ⟨e, Finset.mem_univ e, by
        simpa [f] using lt_of_le_of_ne (hnn _) (Ne.symm he)⟩
  have hb := hbal f
  simp only [mul_sub, hpf, Finset.sum_sub_distrib, Finset.sum_const_zero] at hb
  have hfm : f m = 0 := if_neg hne
  have hfs : 0 ≤ f s := by dsimp only [f]; split_ifs <;> norm_num
  linarith

lemma goodFlow_expected {E : Type} [Fintype E] {p q : E → ℕ} {m s : ℕ} {w : ℕ → ℝ}
    (hw : GoodFlow p q m s w) (f : ℕ → ℝ) (hsink : f m = 0)
    (hbell : ∀ i, ∑ e ∈ flowOut p i, (f i - f (q e) - 1) = 0) :
    f s = ∑ e, w (p e) := by
  classical
  have hsum : ∑ e, w (p e) * (f (p e) - f (q e) - 1) = 0 := by
    rw [← Finset.sum_fiberwise_of_maps_to (s := Finset.univ) (t := Finset.univ.image p) (g := p)
      (fun a ha => Finset.mem_image_of_mem p ha)]
    refine Finset.sum_eq_zero fun i _ => ?_
    calc ∑ e ∈ Finset.univ.filter (fun e => p e = i), w (p e) * (f (p e) - f (q e) - 1)
        = w i * ∑ e ∈ flowOut p i, (f i - f (q e) - 1) := by
            rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun e he => ?_
            rw [(Finset.mem_filter.mp he).2]
      _ = 0 := by rw [hbell i, mul_zero]
  have hb := hw.2.2.2.2.2 f
  simp only [mul_sub, mul_one, Finset.sum_sub_distrib] at hsum hb
  linarith

lemma goodFlow_zero_of_unreach {E : Type} [Fintype E] {p q : E → ℕ} {m s : ℕ} {w : ℕ → ℝ}
    (hw : GoodFlow p q m s w) (hord : ∀ e, p e < q e) (i : ℕ)
    (hno_in : ∀ e, q e = i → w (p e) = 0) (hne : i ≠ s) (hlt : i < m)
    (hlive : (flowOut p i).Nonempty) : w i = 0 := by
  classical
  let f : ℕ → ℝ := fun j => if j = i then 1 else 0
  have hb := hw.2.2.2.2.2 f
  have hterm : ∀ e, w (p e) * (f (p e) - f (q e)) = if p e = i then w i else 0 := fun e => by
    by_cases h1 : p e = i
    · have h2 : q e ≠ i := by have := hord e; omega
      simp [f, h1, h2]
    · by_cases h2 : q e = i
      · rw [hno_in e h2]; simp [h1]
      · simp [f, h1, h2]
  simp_rw [hterm] at hb
  rw [← Finset.sum_filter, show Finset.univ.filter (fun e => p e = i) = flowOut p i from rfl,
    Finset.sum_const, nsmul_eq_mul] at hb
  have hfs : f s = 0 := if_neg hne.symm
  have hfm : f m = 0 := if_neg hlt.ne'
  rw [hfs, hfm, sub_zero] at hb
  have hpos : (0 : ℝ) < ((flowOut p i).card : ℝ) := Nat.cast_pos.mpr (Finset.card_pos.mpr hlive)
  exact (mul_eq_zero.mp hb).resolve_left hpos.ne'

lemma goodFlow_source_eq {E : Type} [Fintype E] {p q : E → ℕ} {m s : ℕ} {w : ℕ → ℝ}
    (hw : GoodFlow p q m s w) (hord : ∀ e, p e < q e) (hlt : s < m) :
    ((flowOut p s).card : ℝ) * w s = 1 := by
  classical
  let f : ℕ → ℝ := fun i => if i = s then 1 else 0
  have hb := hw.2.2.2.2.2 f
  have hterm : ∀ e, w (p e) * (f (p e) - f (q e)) = if p e = s then w s else 0 := fun e => by
    have hlt_e := hord e
    by_cases h1 : p e = s
    · have h2 : q e ≠ s := by omega
      simp [f, h1, h2]
    · by_cases h2 : q e = s
      · rw [hw.2.2.1 _ (hlt_e.trans_eq h2)]; simp [f, h1]
      · simp [f, h1, h2]
  simp_rw [hterm] at hb
  rw [← Finset.sum_filter, show Finset.univ.filter (fun e => p e = s) = flowOut p s from rfl,
    Finset.sum_const, nsmul_eq_mul] at hb
  have hfm : f m = 0 := if_neg hlt.ne'
  have hfs : f s = 1 := if_pos rfl
  linarith

/-- Derivative-free monotonicity past the peak: if `f'(xlo) ≤ 0`, then `f(x) ≤ f(xlo)` for all `x ≥ xlo`. -/
lemma entropy_term_le_of_ge {x xlo A : ℝ} (hxlo : 0 < xlo) (hge : xlo ≤ x)
    (hA : Real.log (1 + 1 / xlo) + 1 / (1 + xlo) ≤ A) :
    (2 + x) * Real.log (1 + x) - x * Real.log x - A * x ≤
      (2 + xlo) * Real.log (1 + xlo) - xlo * Real.log xlo - A * xlo := by
  let f : ℝ → ℝ := fun u => (2 + u) * Real.log (1 + u) - u * Real.log u - A * u
  have hd : ∀ u : ℝ, 0 < u → HasDerivAt f (Real.log (1 + 1 / u) + 1 / (1 + u) - A) u := by
    intro u hu
    have h1u : 0 < 1 + u := by linarith
    have d1 := ((hasDerivAt_const u (2 : ℝ)).add (hasDerivAt_id u)).mul
      (((hasDerivAt_const u (1 : ℝ)).add (hasDerivAt_id u)).log h1u.ne')
    have d2 := (hasDerivAt_id u).mul (Real.hasDerivAt_log hu.ne')
    have d3 := (hasDerivAt_id u).const_mul A
    refine HasDerivAt.congr_deriv ((d1.sub d2).sub d3) ?_
    have heq : Real.log (1 + 1 / u) = Real.log (1 + u) - Real.log u := by
      rw [show 1 + 1 / u = (1 + u) / u by field_simp; ring,
        Real.log_div h1u.ne' hu.ne']
    rw [heq]; simp only [Pi.add_apply, id_eq]; field_simp; ring
  have hanti : AntitoneOn f (Set.Ici xlo) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ici xlo) ?_ ?_ ?_
    · intro u hu; exact (hd u (lt_of_lt_of_le hxlo hu)).continuousAt.continuousWithinAt
    · intro u hu; exact (hd u (lt_of_lt_of_le hxlo (interior_subset hu))).differentiableAt.differentiableWithinAt
    · intro u hu
      have hu' : xlo ≤ u := interior_subset hu
      have hup : 0 < u := lt_of_lt_of_le hxlo hu'
      rw [(hd u hup).deriv]
      have hl : Real.log (1 + 1 / u) ≤ Real.log (1 + 1 / xlo) :=
        Real.log_le_log (by positivity) (by
          have : 1 / u ≤ 1 / xlo := one_div_le_one_div_of_le hxlo hu'
          linarith)
      have hinv : 1 / (1 + u) ≤ 1 / (1 + xlo) :=
        one_div_le_one_div_of_le (by linarith) (by linarith)
      linarith
  exact hanti (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hge) hge

/-! ## Section 2: Suffix entropy matrix and scalar entropy bounds -/

noncomputable def smat (x : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, j => if j = 0 then 1 else 0
  | i + 1, j => (if j = i + 1 then 1 else smat x i j) / (1 + x (i + 1))

noncomputable def sweight (x : ℕ → ℝ) (j : ℕ) : ℝ :=
  if j = 0 then 1 else x j

noncomputable def slogSum (x : ℕ → ℝ) (n : ℕ) : ℝ :=
  ∑ i ∈ Finset.range n, Real.log (1 + x (i + 1))

noncomputable def sent (x : ℕ → ℝ) (i : ℕ) : ℝ :=
  ∑ j ∈ Finset.range (i + 1), sweight x j * smat x i j * (-Real.log (smat x i j))

lemma smat_nonneg {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i j : ℕ) : 0 ≤ smat x i j := by
  induction i with
  | zero => dsimp only [smat]; split_ifs <;> norm_num
  | succ i ih =>
    dsimp only [smat]
    exact div_nonneg (by split_ifs <;> linarith [ih]) (by linarith [hx (i + 1)])

lemma smat_off {x : ℕ → ℝ} (i j : ℕ) (h : i < j) : smat x i j = 0 := by
  induction i with
  | zero => simp [smat, show j ≠ 0 by omega]
  | succ i ih =>
    rw [smat, if_neg (by omega), ih (by omega), zero_div]

lemma sweight_nonneg {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (j : ℕ) : 0 ≤ sweight x j := by
  dsimp only [sweight]; split_ifs <;> [norm_num; exact hx j]

lemma smat_row {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i : ℕ) :
    ∑ j ∈ Finset.range (i + 1), sweight x j * smat x i j = 1 := by
  induction i with
  | zero => simp [sweight, smat]
  | succ i ih =>
    rw [Finset.sum_range_succ]
    have hprev : ∑ j ∈ Finset.range (i + 1), sweight x j * smat x (i + 1) j =
        (∑ j ∈ Finset.range (i + 1), sweight x j * smat x i j) / (1 + x (i + 1)) := by
      rw [Finset.sum_div]
      refine Finset.sum_congr rfl fun j hj => ?_
      rw [smat, if_neg (Finset.mem_range.mp hj).ne, mul_div_assoc]
    rw [hprev, ih, smat, if_pos rfl, sweight, if_neg (Nat.succ_ne_zero i)]
    have hpos : 0 < 1 + x (i + 1) := by linarith [hx (i + 1)]
    field_simp

lemma smat_row_ext {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) {i m : ℕ} (hi : i ≤ m) :
    ∑ j ∈ Finset.range (m + 1), sweight x j * smat x i j = 1 := by
  rw [← Finset.sum_subset (Finset.range_mono (Nat.succ_le_succ hi))]
  · exact smat_row hx i
  · intro j _ hj
    rw [smat_off i j (by simp only [Finset.mem_range] at hj; omega), mul_zero]

lemma smat_row_ext_mul {x : ℕ → ℝ} (_hx : ∀ i, 0 ≤ x i) {i m : ℕ} (hi : i ≤ m) (f : ℕ → ℝ) :
    ∑ j ∈ Finset.range (m + 1), sweight x j * smat x i j * f j =
    ∑ j ∈ Finset.range (i + 1), sweight x j * smat x i j * f j := by
  symm
  refine Finset.sum_subset (Finset.range_mono (Nat.succ_le_succ hi)) fun j _ hj => ?_
  rw [smat_off i j (by simp only [Finset.mem_range] at hj; omega), mul_zero, zero_mul]

lemma smat_birth {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i j : ℕ) :
    smat x (i + 1) j * (1 + x (i + 1)) = smat x i j + if j = i + 1 then 1 else 0 := by
  have hpos : 0 < 1 + x (i + 1) := by linarith [hx (i + 1)]
  rw [smat, div_mul_cancel₀ _ hpos.ne']
  by_cases h : j = i + 1
  · subst h; rw [if_pos rfl, if_pos rfl, smat_off i (i + 1) (by omega), zero_add]
  · rw [if_neg h, if_neg h, add_zero]

lemma smat_partial_sum {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (m j : ℕ) :
    (∑ i ∈ Finset.range m, x (i + 1) * smat x (i + 1) j) + smat x m j =
      if j ≤ m then 1 else 0 := by
  induction m with
  | zero => simp [smat]
  | succ m ih =>
    rw [Finset.sum_range_succ]
    have hb := smat_birth hx m j
    by_cases h : j = m + 1
    · subst h
      rw [if_pos rfl, smat_off m (m + 1) (by omega)] at hb
      simp only [le_refl, if_pos, Nat.not_succ_le_self, if_false,
        smat_off m (m + 1) (by omega), add_zero] at ih ⊢
      linarith
    · rw [if_neg h] at hb
      simp only [show (j ≤ m + 1) ↔ (j ≤ m) by omega]
      linarith

lemma smat_le_inv_one_add {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (m j : ℕ) (hm : 0 < m) (hj : j ≤ m) :
    smat x m j ≤ 1 / (1 + x m) := by
  have hsum := smat_partial_sum hx m j
  rw [if_pos hj] at hsum
  have hlow : x m * smat x m j ≤ ∑ i ∈ Finset.range m, x (i + 1) * smat x (i + 1) j := by
    cases m with
    | zero => omega
    | succ k =>
      rw [Finset.sum_range_succ]
      exact le_add_of_nonneg_left (Finset.sum_nonneg fun i _ =>
        mul_nonneg (hx _) (smat_nonneg hx _ _))
  have hpos : 0 < 1 + x m := by linarith [hx m]
  rw [le_div_iff₀ hpos]
  linarith

lemma smat_ratio {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i k j : ℕ) (hik : i ≤ k)
    (hne : smat x i j ≠ 0) :
    smat x k j ≠ 0 ∧ Real.log (smat x i j) - Real.log (smat x k j) =
      slogSum x k - slogSum x i := by
  have hji : j ≤ i := le_of_not_gt fun h => hne (smat_off i j h)
  induction k, hik using Nat.le_induction with
  | base => exact ⟨hne, by ring⟩
  | succ k hik ih =>
    have hpos : 0 < 1 + x (k + 1) := by linarith [hx (k + 1)]
    rw [smat, if_neg (by omega)]
    refine ⟨div_ne_zero ih.1 hpos.ne', ?_⟩
    rw [Real.log_div ih.1 hpos.ne']
    have hs : slogSum x (k + 1) = slogSum x k + Real.log (1 + x (k + 1)) := by
      unfold slogSum; rw [Finset.sum_range_succ]
    linarith [ih.2, hs]

lemma smat_edge_cost {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i k : ℕ) (hik : i ≤ k)
    (a d : ℝ) (ha : a ≠ 0) (hd : d ≠ 0) :
    ∑ j ∈ Finset.range (i + 1), sweight x j * smat x i j *
      Real.log ((a * smat x i j) / (d * smat x k j)) =
    (Real.log a - slogSum x i) - (Real.log d - slogSum x k) := by
  let y := (Real.log a - slogSum x i) - (Real.log d - slogSum x k)
  calc ∑ j ∈ Finset.range (i + 1), sweight x j * smat x i j *
        Real.log ((a * smat x i j) / (d * smat x k j))
      = ∑ j ∈ Finset.range (i + 1), sweight x j * smat x i j * y := by
          refine Finset.sum_congr rfl fun j _ => ?_
          by_cases h : smat x i j = 0
          · simp [h]
          obtain ⟨hk, hl⟩ := smat_ratio hx i k j hik h
          rw [Real.log_div (mul_ne_zero ha h) (mul_ne_zero hd hk),
            Real.log_mul ha h, Real.log_mul hd hk]
          congr 1; dsimp only [y]; linarith
    _ = y := by rw [← Finset.sum_mul, smat_row hx i, one_mul]

lemma sent_nonneg {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i : ℕ) : 0 ≤ sent x i := by
  refine Finset.sum_nonneg fun j _ => ?_
  have hb := smat_nonneg hx i j
  have hb1 : smat x i j ≤ 1 := by
    have h := smat_partial_sum hx i j
    have hnn : 0 ≤ ∑ r ∈ Finset.range i, x (r + 1) * smat x (r + 1) j :=
      Finset.sum_nonneg fun r _ => mul_nonneg (hx _) (smat_nonneg hx _ _)
    split_ifs at h <;> linarith
  have hlog : Real.log (smat x i j) ≤ 0 := by
    rcases hb.eq_or_lt with h0 | hpos
    · rw [← h0, Real.log_zero]
    · exact Real.log_nonpos hpos.le hb1
  exact mul_nonneg (mul_nonneg (sweight_nonneg hx j) hb) (neg_nonneg.mpr hlog)

lemma sent_step {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (i : ℕ) :
    sent x (i + 1) = sent x i / (1 + x (i + 1)) + Real.log (1 + x (i + 1)) := by
  have hpos : 0 < 1 + x (i + 1) := by linarith [hx (i + 1)]
  have hsplit : ∀ j ∈ Finset.range (i + 1),
      sweight x j * smat x (i + 1) j * (-Real.log (smat x (i + 1) j)) =
      sweight x j * smat x i j * (-Real.log (smat x i j)) / (1 + x (i + 1)) +
      sweight x j * smat x (i + 1) j * Real.log (1 + x (i + 1)) := by
    intro j hj
    rw [smat, if_neg (Finset.mem_range.mp hj).ne]
    by_cases h0 : smat x i j = 0
    · simp [h0]
    · rw [Real.log_div h0 hpos.ne']; ring
  have hnew : -Real.log (smat x (i + 1) (i + 1)) = Real.log (1 + x (i + 1)) := by
    rw [smat, if_pos rfl, one_div, Real.log_inv, neg_neg]
  have hrow := smat_row hx (i + 1)
  rw [Finset.sum_range_succ] at hrow
  unfold sent
  rw [Finset.sum_range_succ, hnew, Finset.sum_congr rfl hsplit,
    Finset.sum_add_distrib, ← Finset.sum_div, ← Finset.sum_mul, add_assoc, ← add_mul,
    hrow, one_mul]

lemma sum_mul_sent {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (m : ℕ) :
    ∑ i ∈ Finset.range m, x (i + 1) * sent x (i + 1) =
    (∑ i ∈ Finset.range m, (1 + x (i + 1)) * Real.log (1 + x (i + 1))) - sent x m := by
  induction m with
  | zero => simp [sent, smat]
  | succ m ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ, ih]
    have hst := sent_step hx m
    have hpos : 0 < 1 + x (m + 1) := by linarith [hx (m + 1)]
    have hmul : (1 + x (m + 1)) * sent x (m + 1) =
        sent x m + (1 + x (m + 1)) * Real.log (1 + x (m + 1)) := by
      rw [hst]; field_simp
    linarith

/-- Two-line exact sink-boundary cancellation: for every `x_m > 0`,
`∑_{j ≤ m} c_j * ((1 - b_{m,j}) log(1 - b_{m,j}) + b_{m,j} log b_{m,j})
  + ((1 + x_m) log(1 + x_m) - x_m log x_m) ≤ 0`. -/
lemma end_entropy_cancel {x : ℕ → ℝ} (hx : ∀ i, 0 ≤ x i) (m : ℕ) (hm : 0 < m) (hxm : 0 < x m) :
    (∑ j ∈ Finset.range (m + 1), sweight x j *
      ((1 - smat x m j) * Real.log (1 - smat x m j) + smat x m j * Real.log (smat x m j))) +
    ((1 + x m) * Real.log (1 + x m) - x m * Real.log (x m)) ≤ 0 := by
  let b0 := 1 / (1 + x m)
  have h1p : 0 < 1 + x m := by linarith
  have hb0pos : 0 < b0 := by unfold b0; positivity
  have hb0lt : b0 < 1 := by unfold b0; rw [div_lt_one h1p]; linarith
  have hrat : ∀ t : ℝ, 0 ≤ t → t ≤ b0 →
      (1 - t) * Real.log (1 - t) + t * Real.log t ≤
        -((1 + x m) * Real.log (1 + x m) - x m * Real.log (x m)) * t := by
    intro t ht0 htb
    rcases ht0.eq_or_lt with rfl | htpos
    · simp
    have h1t : 0 < 1 - t := by linarith
    have h1b0 : 0 < 1 - b0 := by linarith
    have hl1 : Real.log (t / b0) ≤ t / b0 - 1 :=
      Real.log_le_sub_one_of_pos (div_pos htpos hb0pos)
    have hl2 : Real.log ((1 - t) / (1 - b0)) ≤ (1 - t) / (1 - b0) - 1 :=
      Real.log_le_sub_one_of_pos (div_pos h1t h1b0)
    -- Use monotonicity of f(t)/t = log t + ((1-t)/t) log(1-t) on (0, 1)
    let g : ℝ → ℝ := fun u => Real.log u + (1 - u) / u * Real.log (1 - u)
    have hd : ∀ u : ℝ, 0 < u → u < 1 →
        HasDerivAt g (-Real.log (1 - u) / u ^ 2) u := by
      intro u hu hu1
      have h1u : 0 < 1 - u := by linarith
      have d1 := Real.hasDerivAt_log hu.ne'
      have d2 := (((hasDerivAt_const u (1 : ℝ)).sub (hasDerivAt_id u)).div (hasDerivAt_id u) hu.ne')
      have d3 := ((hasDerivAt_const u (1 : ℝ)).sub (hasDerivAt_id u)).log h1u.ne'
      refine HasDerivAt.congr_deriv (d1.add (d2.mul d3)) ?_
      simp only [id_eq, Pi.sub_apply, Pi.div_apply]
      field_simp; ring
    have hmono : MonotoneOn g (Set.Ioc 0 b0) := by
      refine monotoneOn_of_deriv_nonneg (convex_Ioc 0 b0) ?_ ?_ ?_
      · intro u hu
        exact (hd u hu.1 (lt_of_le_of_lt hu.2 hb0lt)).continuousAt.continuousWithinAt
      · intro u hu
        have hmem : u ∈ Set.Ioc 0 b0 := interior_subset hu
        exact (hd u hmem.1 (lt_of_le_of_lt hmem.2 hb0lt)).differentiableAt.differentiableWithinAt
      · intro u hu
        have hmem : u ∈ Set.Ioc 0 b0 := interior_subset hu
        have hu1 : u < 1 := lt_of_le_of_lt hmem.2 hb0lt
        rw [(hd u hmem.1 hu1).deriv]
        have hlu : Real.log (1 - u) ≤ 0 := Real.log_nonpos (by linarith [hu1]) (by linarith [hmem.1])
        exact div_nonneg (neg_nonneg.mpr hlu) (sq_nonneg u)
    have hg := hmono (Set.mem_Ioc.mpr ⟨htpos, htb⟩) (Set.mem_Ioc.mpr ⟨hb0pos, le_rfl⟩) htb
    have hmul := mul_le_mul_of_nonneg_right hg htpos.le
    have hlhs : g t * t = (1 - t) * Real.log (1 - t) + t * Real.log t := by
      dsimp only [g]; field_simp; ring
    have hgb0 : g b0 = -((1 + x m) * Real.log (1 + x m) - x m * Real.log (x m)) := by
      dsimp only [g, b0]
      have h1mb0 : 1 - 1 / (1 + x m) = x m / (1 + x m) := by field_simp; ring
      rw [h1mb0, Real.log_div one_ne_zero h1p.ne', Real.log_one,
        Real.log_div hxm.ne' h1p.ne']
      field_simp; ring
    rw [hlhs, hgb0] at hmul
    exact hmul
  have hsum := Finset.sum_le_sum (s := Finset.range (m + 1)) fun j hj =>
    mul_le_mul_of_nonneg_left
      (hrat (smat x m j) (smat_nonneg hx m j)
        (smat_le_inv_one_add hx m j hm (Nat.le_of_lt_succ (Finset.mem_range.mp hj))))
      (sweight_nonneg hx j)
  calc (∑ j ∈ Finset.range (m + 1), sweight x j *
          ((1 - smat x m j) * Real.log (1 - smat x m j) + smat x m j * Real.log (smat x m j))) +
        ((1 + x m) * Real.log (1 + x m) - x m * Real.log (x m))
      ≤ (∑ j ∈ Finset.range (m + 1), sweight x j *
          (-((1 + x m) * Real.log (1 + x m) - x m * Real.log (x m)) * smat x m j)) +
        ((1 + x m) * Real.log (1 + x m) - x m * Real.log (x m)) := add_le_add hsum le_rfl
    _ = -((1 + x m) * Real.log (1 + x m) - x m * Real.log (x m)) *
          (∑ j ∈ Finset.range (m + 1), sweight x j * smat x m j) +
        ((1 + x m) * Real.log (1 + x m) - x m * Real.log (x m)) := by
          congr 1; rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun j _ => by ring
    _ = 0 := by rw [smat_row hx m]; ring

/-- Simple 2-line universal upper bound for ALL `x ∈ [0, M]` and ALL `A ∈ ℝ`. -/
lemma entropy_term_le_exp {x M A : ℝ} (hx : 0 ≤ x) (hM : x ≤ M) (_hM0 : 0 ≤ M) :
    (2 + x) * Real.log (1 + x) - x * Real.log x - A * x ≤
      Real.exp 1 * (1 + M) * Real.exp (-A) := by
  have h1 : 2 * Real.log (1 + x) ≤ 2 * x := by
    linarith [Real.log_le_sub_one_of_pos (show 0 < 1 + x by linarith)]
  have h2 : x * Real.log (1 + x) ≤ x * Real.log (1 + M) :=
    mul_le_mul_of_nonneg_left (Real.log_le_log (by linarith) (by linarith)) hx
  have h3 : x * (2 + Real.log (1 + M) - A - Real.log x) ≤
      Real.exp (1 + Real.log (1 + M) - A) := by
    rcases hx.eq_or_lt with rfl | hxp
    · simp; positivity
    have hl := Real.log_le_sub_one_of_pos
      (div_pos (Real.exp_pos (1 + Real.log (1 + M) - A)) hxp)
    rw [Real.log_div (Real.exp_pos _).ne' hxp.ne', Real.log_exp] at hl
    have hm := mul_le_mul_of_nonneg_left hl hxp.le
    have hmuldiv : x * (Real.exp (1 + Real.log (1 + M) - A) / x) =
        Real.exp (1 + Real.log (1 + M) - A) := mul_div_cancel₀ _ hxp.ne'
    linarith [hm, hmuldiv]
  have heq : Real.exp (1 + Real.log (1 + M) - A) = Real.exp 1 * (1 + M) * Real.exp (-A) := by
    rw [show 1 + Real.log (1 + M) - A = 1 + Real.log (1 + M) + (-A) by ring,
      Real.exp_add, Real.exp_add, Real.exp_log (by linarith)]
  linarith

/-- Two-line derivative-free exact tangent bound at any witness `x0 > 0`. -/
lemma entropy_term_le_at_root {x x0 A : ℝ} (hx : 0 ≤ x) (hx0 : 0 < x0)
    (hA : Real.log (1 + 1 / x0) + 1 / (1 + x0) ≤ A) :
    (2 + x) * Real.log (1 + x) - x * Real.log x - A * x ≤
      2 * Real.log (1 + x0) - x0 / (1 + x0) := by
  have h1x0 : 0 < 1 + x0 := by linarith
  have h1x : 0 < 1 + x := by linarith
  have h1 : Real.log (1 + x) ≤ Real.log (1 + x0) + (x - x0) / (1 + x0) := by
    have hl := Real.log_le_sub_one_of_pos (div_pos h1x h1x0)
    rw [Real.log_div h1x.ne' h1x0.ne'] at hl
    have : (1 + x) / (1 + x0) - 1 = (x - x0) / (1 + x0) := by field_simp; ring
    linarith
  rcases hx.eq_or_lt with rfl | hxp
  · simp only [add_zero, Real.log_one, mul_zero, sub_zero, zero_mul]
    have hl := Real.log_le_sub_one_of_pos (div_pos one_pos h1x0)
    rw [Real.log_div one_ne_zero h1x0.ne', Real.log_one] at hl
    have hlow : x0 / (1 + x0) ≤ Real.log (1 + x0) := by
      have : 1 - 1 / (1 + x0) = x0 / (1 + x0) := by field_simp; ring
      linarith
    have hnn : 0 ≤ x0 / (1 + x0) := by positivity
    linarith
  have h2 : Real.log ((1 + x) / x) - Real.log ((1 + x0) / x0) ≤ (x0 - x) / (x * (1 + x0)) := by
    have hl := Real.log_le_sub_one_of_pos
      (div_pos (div_pos h1x hxp) (div_pos h1x0 hx0))
    rw [Real.log_div (div_pos h1x hxp).ne' (div_pos h1x0 hx0).ne'] at hl
    have : (1 + x) / x / ((1 + x0) / x0) - 1 = (x0 - x) / (x * (1 + x0)) := by
      field_simp; ring
    linarith
  have h2' := mul_le_mul_of_nonneg_left h2 hxp.le
  have hsimp : x * ((x0 - x) / (x * (1 + x0))) = (x0 - x) / (1 + x0) := by
    field_simp
  rw [Real.log_div h1x.ne' hxp.ne', show (1 + x0) / x0 = 1 + 1 / x0 by field_simp; ring, hsimp] at h2'
  have hA' := mul_le_mul_of_nonneg_right hA hxp.le
  have hcomb : 2 * ((x - x0) / (1 + x0)) + (x0 - x) / (1 + x0) - x / (1 + x0) =
      -(x0 / (1 + x0)) := by field_simp; ring
  have hdiv : x * (1 / (1 + x0)) = x / (1 + x0) := by ring
  have h1' : 2 * Real.log (1 + x) ≤ 2 * Real.log (1 + x0) + 2 * ((x - x0) / (1 + x0)) := by linarith
  have hlhs_eq : (2 + x) * Real.log (1 + x) - x * Real.log x - A * x =
      2 * Real.log (1 + x) + x * (Real.log (1 + x) - Real.log x - Real.log (1 + 1 / x0)) +
      (x * Real.log (1 + 1 / x0) - A * x) := by ring
  have hA'' : x * Real.log (1 + 1 / x0) - A * x ≤ -(x / (1 + x0)) := by
    rw [← hdiv]; linarith
  linarith [hlhs_eq, h1', h2', hA'', hcomb]

/-- Three-line bound for ALL `A ≥ 1` and ALL `x ≥ 0`:
`(2 + x) log(1 + x) - x log x - A x ≤ exp(1 - A) + exp(2(1 - A))`. -/
lemma entropy_term_le_quad {x A : ℝ} (hx : 0 ≤ x) (hA : 1 ≤ A) :
    (2 + x) * Real.log (1 + x) - x * Real.log x - A * x ≤
      Real.exp (1 - A) + Real.exp (2 * (1 - A)) := by
  let t := Real.exp (1 - A)
  have ht0 : 0 < t := Real.exp_pos _
  have ht1 : t ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  let x0 := t + t ^ 2
  have hx0 : 0 < x0 := by positivity
  have hcond : Real.log (1 + 1 / x0) + 1 / (1 + x0) ≤ A := by
    have heq : 1 + 1 / x0 = (1 / t) * (1 + t ^ 2 / (1 + t)) := by
      dsimp only [x0]; field_simp; ring
    rw [heq, Real.log_mul (by positivity) (by positivity),
      one_div, Real.log_inv, Real.log_exp]
    have hl : Real.log (1 + t ^ 2 / (1 + t)) ≤ t ^ 2 / (1 + t) := by
      linarith [Real.log_le_sub_one_of_pos (show 0 < 1 + t ^ 2 / (1 + t) by positivity)]
    have hfrac : t ^ 2 / (1 + t) ≤ x0 / (1 + x0) := by
      dsimp only [x0]
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      have : t * (1 + t) ^ 2 - t ^ 2 * (1 + (t + t ^ 2)) = t * (1 + t - t ^ 3) := by ring
      have hc : 0 ≤ 1 + t - t ^ 3 := by nlinarith [sq_nonneg (1 - t)]
      nlinarith
    have hsum : 1 / (1 + x0) + x0 / (1 + x0) = 1 := by field_simp
    linarith
  have hmain := entropy_term_le_at_root hx hx0 hcond
  have hrhs : 2 * Real.log (1 + x0) - x0 / (1 + x0) ≤ x0 := by
    let g : ℝ → ℝ := fun u => u - (2 * Real.log (1 + u) - u / (1 + u))
    have hd : ∀ u : ℝ, 0 ≤ u → HasDerivAt g (u ^ 2 / (1 + u) ^ 2) u := by
      intro u hu
      have h1u : 0 < 1 + u := by linarith
      have d1 := hasDerivAt_id u
      have d2 := (((hasDerivAt_const u (1 : ℝ)).add (hasDerivAt_id u)).log h1u.ne').const_mul 2
      have d3 := (hasDerivAt_id u).div ((hasDerivAt_const u (1 : ℝ)).add (hasDerivAt_id u)) h1u.ne'
      refine HasDerivAt.congr_deriv (d1.sub (d2.sub d3)) ?_
      simp only [Pi.add_apply, id_eq]; field_simp; ring
    have hmono : MonotoneOn g (Set.Ici 0) := by
      refine monotoneOn_of_deriv_nonneg (convex_Ici 0) ?_ ?_ ?_
      · intro u hu; exact (hd u hu).continuousAt.continuousWithinAt
      · intro u hu; exact (hd u (interior_subset hu)).differentiableAt.differentiableWithinAt
      · intro u hu
        rw [(hd u (interior_subset hu)).deriv]
        positivity
    have hg := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hx0.le) hx0.le
    dsimp only [g] at hg
    simp at hg; linarith
  have hexp : t ^ 2 = Real.exp (2 * (1 - A)) := by
    dsimp only [t]; rw [← Real.exp_nat_mul]; norm_num
  dsimp only [x0] at hrhs
  linarith [hmain, hrhs, hexp]

/-! ## Section 3: Binary entropy, `GL(m, ZMod 2)` pairwise bound, and `GridAUSO` -/

noncomputable def bh (a b : ℝ) : ℝ :=
  (a + b) * Real.log (a + b) - a * Real.log a - b * Real.log b

lemma bh_comm (a b : ℝ) : bh a b = bh b a := by unfold bh; ring

lemma bh_nonneg {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ bh a b := by
  unfold bh
  rcases ha.eq_or_lt with rfl | ha'
  · simp
  rcases hb.eq_or_lt with rfl | hb'
  · simp
  have h1 := mul_le_mul_of_nonneg_left (Real.log_le_log ha' (show a ≤ a + b by linarith)) ha'.le
  have h2 := mul_le_mul_of_nonneg_left (Real.log_le_log hb' (show b ≤ a + b by linarith)) hb'.le
  linarith

lemma bh_zero_left (b : ℝ) : bh 0 b = 0 := by simp [bh]
lemma bh_zero_right (a : ℝ) : bh a 0 = 0 := by simp [bh]

/-- General tangent inequality for `bh 1 t` at any `t0 > 0`:
`c + s * log t ≤ bh 1 t` for all `t > 0`, where `s = t0 * log (1 + 1/t0)` and
`c = bh 1 t0 - s * log t0`. -/
lemma bh_tangent {t0 t : ℝ} (ht0 : 0 < t0) (ht : 0 < t) :
    let s := t0 * Real.log (1 + 1 / t0)
    let c := bh 1 t0 - s * Real.log t0
    c + s * Real.log t ≤ bh 1 t := by
  intro s c
  let p : ℝ → ℝ := fun u => u * Real.log (1 + 1 / u)
  have hp_deriv : ∀ u : ℝ, 0 < u → HasDerivAt p (Real.log (1 + 1 / u) - 1 / (1 + u)) u := by
    intro u hu
    have h1u : 0 < 1 + u := by linarith
    have hq : 0 < 1 + 1 / u := by positivity
    have d1 := hasDerivAt_id u
    have d2 := ((hasDerivAt_const u (1 : ℝ)).add ((hasDerivAt_const u (1 : ℝ)).div (hasDerivAt_id u) hu.ne')).log hq.ne'
    refine HasDerivAt.congr_deriv (d1.mul d2) ?_
    simp only [Pi.add_apply, Pi.div_apply, id_eq]; field_simp; ring
  have hp_mono : MonotoneOn p (Set.Ioi 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioi 0) ?_ ?_ ?_
    · intro u hu; exact (hp_deriv u hu).continuousAt.continuousWithinAt
    · intro u hu; exact (hp_deriv u (interior_subset hu)).differentiableAt.differentiableWithinAt
    · intro u hu
      have hu' : 0 < u := interior_subset hu
      rw [(hp_deriv u hu').deriv]
      have hl := Real.log_le_sub_one_of_pos (div_pos hu' (show 0 < 1 + u by linarith))
      rw [Real.log_div hu'.ne' (by linarith)] at hl
      have heq : Real.log (1 + 1 / u) = Real.log (1 + u) - Real.log u := by
        rw [show 1 + 1 / u = (1 + u) / u by field_simp; ring,
          Real.log_div (by linarith) hu'.ne']
      have hsub : 1 - u / (1 + u) = 1 / (1 + u) := by field_simp; ring
      linarith
  let f : ℝ → ℝ := fun u => bh 1 u - (c + s * Real.log u)
  have hf_deriv : ∀ u : ℝ, 0 < u → HasDerivAt f ((p u - p t0) / u) u := by
    intro u hu
    have h1u : 0 < 1 + u := by linarith
    have d1 := ((hasDerivAt_const u (1 : ℝ)).add (hasDerivAt_id u)).mul
      (((hasDerivAt_const u (1 : ℝ)).add (hasDerivAt_id u)).log h1u.ne')
    have d2 := (hasDerivAt_id u).mul (Real.hasDerivAt_log hu.ne')
    have d3 := (Real.hasDerivAt_log hu.ne').const_mul s
    refine HasDerivAt.congr_deriv (((d1.sub_const (1 * Real.log 1)).sub d2).sub
      ((hasDerivAt_const u c).add d3)) ?_
    dsimp only [p, s]
    have heq : Real.log (1 + 1 / u) = Real.log (1 + u) - Real.log u := by
      rw [show 1 + 1 / u = (1 + u) / u by field_simp; ring,
        Real.log_div (by linarith) hu.ne']
    rw [heq]; simp only [Pi.add_apply, id_eq]; field_simp; ring
  have hft0 : f t0 = 0 := by dsimp only [f, c]; ring
  suffices hnn : 0 ≤ f t by dsimp only [f] at hnn; linarith
  rw [← hft0]
  rcases le_total t0 t with hle | hle
  · refine monotoneOn_of_deriv_nonneg (convex_Ici t0) ?_ ?_ ?_
      (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hle) hle
    · intro u hu; exact (hf_deriv u (lt_of_lt_of_le ht0 hu)).continuousAt.continuousWithinAt
    · intro u hu; exact (hf_deriv u (lt_of_lt_of_le ht0 (interior_subset hu))).differentiableAt.differentiableWithinAt
    · intro u hu
      have hu' : t0 ≤ u := interior_subset hu
      rw [(hf_deriv u (lt_of_lt_of_le ht0 hu')).deriv]
      exact div_nonneg (sub_nonneg.mpr (hp_mono ht0 (lt_of_lt_of_le ht0 hu') hu'))
        (lt_of_lt_of_le ht0 hu').le
  · refine antitoneOn_of_deriv_nonpos (convex_Ioc 0 t0) ?_ ?_ ?_
      (Set.mem_Ioc.mpr ⟨ht, hle⟩) (Set.mem_Ioc.mpr ⟨ht0, le_rfl⟩) hle
    · intro u hu; exact (hf_deriv u hu.1).continuousAt.continuousWithinAt
    · intro u hu; exact (hf_deriv u (interior_subset hu).1).differentiableAt.differentiableWithinAt
    · intro u hu
      have hmem : u ∈ Set.Ioc 0 t0 := interior_subset hu
      rw [(hf_deriv u hmem.1).deriv]
      exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (hp_mono hmem.1 ht0 hmem.2)) hmem.1.le

lemma bh_edge_tangent {t0 a b : ℝ} (ht0 : 0 < t0) (ha : 0 < a) (hb : 0 < b) :
    let s := t0 * Real.log (1 + 1 / t0)
    let c := bh 1 t0 - s * Real.log t0
    c * a - s * (a * Real.log (a / b)) ≤ bh a b := by
  intro s c
  have h := mul_le_mul_of_nonneg_left (bh_tangent ht0 (div_pos hb ha)) ha.le
  dsimp only [bh] at h ⊢
  rw [show (1 : ℝ) + b / a = (a + b) / a by field_simp] at h
  rw [Real.log_div hb.ne' ha.ne', Real.log_div (by linarith : a + b ≠ 0) ha.ne', Real.log_one] at h
  rw [Real.log_div ha.ne' hb.ne']
  have hring : a * ((a + b) / a * (Real.log (a + b) - Real.log a) - 1 * 0 - b / a * (Real.log b - Real.log a)) =
      (a + b) * Real.log (a + b) - a * Real.log a - b * Real.log b := by
    field_simp; ring
  rw [hring] at h
  have hlin : c * a - s * (a * (Real.log a - Real.log b)) =
      a * ((1 + t0) * Real.log (1 + t0) - 1 * 0 - t0 * Real.log t0 -
        t0 * Real.log (1 + 1 / t0) * Real.log t0 +
        t0 * Real.log (1 + 1 / t0) * (Real.log b - Real.log a)) := by
    dsimp only [c, s, bh]; rw [Real.log_one]; ring
  rw [hlin]; exact h

noncomputable def fiberH {ι : Type*} [Fintype ι] (w : ι → ℝ) : ℝ :=
  (∑ i, w i) * Real.log (∑ i, w i) - ∑ i, w i * Real.log (w i)

lemma log_sum_ineq {ι : Type*} [Fintype ι] (w z : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hz : ∀ i, 0 ≤ z i) (hs : ∀ i, 0 < w i → 0 < z i) :
    ∑ i, w i * (Real.log (z i) - Real.log (w i)) ≤
      (∑ i, w i) * (Real.log (∑ i, z i) - Real.log (∑ i, w i)) := by
  by_cases h0 : ∀ i, w i = 0
  · simp [h0]
  obtain ⟨j, hj⟩ := not_forall.mp h0
  have hj' : 0 < w j := lt_of_le_of_ne (hw j) (Ne.symm hj)
  let W := ∑ i, w i
  let Z := ∑ i, z i
  have hW : 0 < W := Finset.sum_pos' (fun i _ => hw i) ⟨j, Finset.mem_univ j, hj'⟩
  have hZ : 0 < Z := Finset.sum_pos' (fun i _ => hz i) ⟨j, Finset.mem_univ j, hs j hj'⟩
  have hpt : ∀ i, w i * (Real.log (z i) - Real.log (w i)) ≤
      w i * (Real.log Z - Real.log W) + z i * (W / Z) - w i := by
    intro i
    rcases (hw i).eq_or_lt with h | h
    · rw [← h]; simp; exact mul_nonneg (hz i) (by positivity)
    have hi := hs i h
    have hl := Real.log_le_sub_one_of_pos (div_pos (mul_pos hi hW) (mul_pos h hZ))
    rw [Real.log_div (mul_pos hi hW).ne' (mul_pos h hZ).ne',
      Real.log_mul hi.ne' hW.ne', Real.log_mul h.ne' hZ.ne'] at hl
    have hm := mul_le_mul_of_nonneg_left hl h.le
    have he : w i * (z i * W / (w i * Z)) = z i * (W / Z) := by field_simp
    linarith [hm, he]
  refine (Finset.sum_le_sum fun i _ => hpt i).trans ?_
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.sum_mul]
  change W * (Real.log Z - Real.log W) + Z * (W / Z) - W ≤ W * (Real.log Z - Real.log W)
  rw [show Z * (W / Z) = W by field_simp]
  linarith

lemma fiberH_nonneg {ι : Type*} [Fintype ι] {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) : 0 ≤ fiberH w := by
  unfold fiberH
  have h := Finset.sum_le_sum (s := Finset.univ) fun i _ => by
    show w i * Real.log (w i) ≤ w i * Real.log (∑ j, w j)
    rcases (hw i).eq_or_lt with h0 | hp
    · rw [← h0]; simp
    · exact mul_le_mul_of_nonneg_left
        (Real.log_le_log hp (Finset.single_le_sum (fun j _ => hw j) (Finset.mem_univ i))) hp.le
  rw [← Finset.sum_mul] at h
  linarith

lemma fiberH_merge {ι κ : Type*} [Fintype ι] [Fintype κ] (w : κ → ι → ℝ)
    (hw : ∀ a i, 0 ≤ w a i) :
    ∑ i, fiberH (fun a => w a i) ≤ fiberH (fun a => ∑ i, w a i) := by
  let Z : κ → ℝ := fun a => ∑ i, w a i
  have hZ : ∀ a, 0 ≤ Z a := fun a => Finset.sum_nonneg fun i _ => hw a i
  have hstep : ∀ i, ∑ a, w a i * (Real.log (Z a) - Real.log (w a i)) ≤
      (∑ a, w a i) * (Real.log (∑ a, Z a) - Real.log (∑ a, w a i)) := fun i =>
    log_sum_ineq (fun a => w a i) Z (fun a => hw a i) hZ
      (fun a ha => Finset.sum_pos' (fun j _ => hw a j) ⟨i, Finset.mem_univ i, ha⟩)
  have hsum := Finset.sum_le_sum (s := Finset.univ) fun i _ => hstep i
  simp only [mul_sub, Finset.sum_sub_distrib] at hsum
  rw [Finset.sum_comm] at hsum
  have hL : ∑ a, ∑ i, w a i * Real.log (Z a) = ∑ a, Z a * Real.log (Z a) :=
    Finset.sum_congr rfl fun a _ => by rw [← Finset.sum_mul]
  have hR : ∑ i, (∑ a, w a i) * Real.log (∑ a, Z a) = (∑ a, Z a) * Real.log (∑ a, Z a) := by
    rw [← Finset.sum_mul, Finset.sum_comm]
  rw [hL, hR] at hsum
  unfold fiberH
  rw [Finset.sum_sub_distrib]
  dsimp only [Z] at hsum ⊢
  have hc2 : (∑ i, ∑ a, w a i * Real.log (w a i)) = ∑ a, ∑ i, w a i * Real.log (w a i) :=
    Finset.sum_comm
  linarith [hsum, hc2]

lemma bh_merge {ι : Type*} [Fintype ι] (a b : ι → ℝ) (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i) :
    ∑ i, bh (a i) (b i) ≤ bh (∑ i, a i) (∑ i, b i) := by
  let w : Bool → ι → ℝ := fun c i => if c then a i else b i
  have h := fiberH_merge w (fun c i => by dsimp only [w]; split_ifs <;> [exact ha i; exact hb i])
  have hl : ∑ i, fiberH (fun c => w c i) = ∑ i, bh (a i) (b i) :=
    Finset.sum_congr rfl fun i _ => by simp [fiberH, w, bh]; ring
  have hr : fiberH (fun c => ∑ i, w c i) = bh (∑ i, a i) (∑ i, b i) := by
    simp [fiberH, w, bh]; ring
  linarith

/-! ### Cube entropy on `Fin m → ZMod 2` and `GL(m, ZMod 2)` pairwise averaging -/

private lemma cube_entropy_zmod : ∀ (m : ℕ) (w : (Fin m → ZMod 2) → ℝ), (∀ x, 0 ≤ w x) →
    (1 / 2 : ℝ) * ∑ i : Fin m, ∑ x : Fin m → ZMod 2,
      bh (w x) (w (x + Pi.single i 1)) ≤ fiberH w
  | 0, w, _ => by simp [fiberH]
  | m + 1, w, hw => by
    let s : ZMod 2 → (Fin m → ZMod 2) → ℝ := fun b x => w (Fin.cons b x)
    have hs : ∀ b x, 0 ≤ s b x := fun b x => hw _
    have ih0 := cube_entropy_zmod m (s 0) (hs 0)
    have ih1 := cube_entropy_zmod m (s 1) (hs 1)
    have hm := bh_merge (s 0) (s 1) (hs 0) (hs 1)
    have hsplit_sum : ∀ f : (Fin (m + 1) → ZMod 2) → ℝ,
        ∑ x, f x = (∑ x, f (Fin.cons 0 x)) + ∑ x, f (Fin.cons 1 x) := by
      intro f
      rw [← Equiv.sum_comp (Fin.consEquiv (fun _ : Fin (m + 1) => ZMod 2)) f,
        Fintype.sum_prod_type]
      have hz2 : ∀ g : ZMod 2 → ℝ, ∑ b : ZMod 2, g b = g 0 + g 1 := by
        intro g
        rw [show (Finset.univ : Finset (ZMod 2)) = {0, 1} by decide,
          Finset.sum_pair (by decide)]
      simp only [hz2]; rfl
    have h0 : ∑ x : Fin m → ZMod 2, bh (w (Fin.cons 0 x)) (w (Fin.cons 0 x + Pi.single 0 1)) =
        ∑ x, bh (s 0 x) (s 1 x) := Finset.sum_congr rfl fun x _ => by
      congr 2; funext j; refine Fin.cases ?_ ?_ j <;> simp
    have h1 : ∑ x : Fin m → ZMod 2, bh (w (Fin.cons 1 x)) (w (Fin.cons 1 x + Pi.single 0 1)) =
        ∑ x, bh (s 0 x) (s 1 x) := Finset.sum_congr rfl fun x _ => by
      rw [bh_comm]; congr 2; funext j; refine Fin.cases ?_ ?_ j
      · show (1 : ZMod 2) + 1 = 0; decide
      · intro k; simp
    have hsucc : ∀ k : Fin m,
        ∑ x : Fin (m + 1) → ZMod 2, bh (w x) (w (x + Pi.single k.succ 1)) =
        (∑ x, bh (s 0 x) (s 0 (x + Pi.single k 1))) +
        (∑ x, bh (s 1 x) (s 1 (x + Pi.single k 1))) := by
      intro k
      rw [hsplit_sum]
      congr 1 <;> refine Finset.sum_congr rfl fun x _ => ?_ <;>
        (congr 2; funext j; refine Fin.cases ?_ ?_ j <;> simp [Pi.single_apply])
    rw [Fin.sum_univ_succ]
    have hsp0 := hsplit_sum (fun x => bh (w x) (w (x + Pi.single 0 1)))
    rw [hsp0, h0, h1]
    simp_rw [hsucc, Finset.sum_add_distrib]
    have hf : fiberH w = fiberH (s 0) + fiberH (s 1) + bh (∑ x, s 0 x) (∑ x, s 1 x) := by
      unfold fiberH bh
      rw [hsplit_sum w, hsplit_sum (fun x => w x * Real.log (w x))]
      dsimp only [s]; ring
    linarith

private lemma exists_zmod_equiv_single_eq {m : ℕ} (i : Fin m) {v : Fin m → ZMod 2} (hv : v ≠ 0) :
    ∃ f : (Fin m → ZMod 2) ≃ₗ[ZMod 2] (Fin m → ZMod 2), f (Pi.single i 1) = v := by
  have hex : ∃ j : Fin m, v j ≠ 0 := by
    by_contra h; push Not at h; exact hv (funext h)
  obtain ⟨j, hj⟩ := hex
  have hvj : v j = 1 := by
    have hz : ∀ x : ZMod 2, x ≠ 0 → x = 1 := by decide
    exact hz (v j) hj
  let sw : (Fin m → ZMod 2) ≃ₗ[ZMod 2] (Fin m → ZMod 2) :=
    LinearEquiv.piCongrLeft' (ZMod 2) (fun _ => ZMod 2) (Equiv.swap i j)
  have hsw : sw (Pi.single i 1) = Pi.single j 1 := by
    funext k
    change Pi.single (M := fun _ => ZMod 2) i 1 ((Equiv.swap i j).symm k) =
      Pi.single (M := fun _ => ZMod 2) j 1 k
    rw [Equiv.symm_swap]
    by_cases h : k = j
    · subst h; simp
    · have hne : Equiv.swap i j k ≠ i := fun he => h (by
        have := congrArg (Equiv.swap i j) he; simpa using this)
      simp [h, hne]
  let d : Fin m → ZMod 2 := v + Pi.single j 1
  have hdj : d j = 0 := by dsimp only [d]; simp [hvj]; decide
  let φ : (Fin m → ZMod 2) →ₗ[ZMod 2] (Fin m → ZMod 2) :=
    { toFun := fun x => x + x j • d
      map_add' := fun x y => by ext k; simp [add_smul]; ring
      map_smul' := fun r x => by ext k; simp [mul_smul]; ring }
  have hinv : Function.Involutive φ := by
    intro x; ext k
    simp only [φ, LinearMap.coe_mk, AddHom.coe_mk, Pi.add_apply, Pi.smul_apply, hdj,
      smul_zero, add_zero]
    rw [add_assoc, show x j • d k + x j • d k = (2 : ZMod 2) * (x j * d k) by simp [smul_eq_mul]; ring]
    simp [show (2 : ZMod 2) = 0 by decide]
  let g : (Fin m → ZMod 2) ≃ₗ[ZMod 2] (Fin m → ZMod 2) := LinearEquiv.ofInvolutive φ hinv
  refine ⟨sw.trans g, ?_⟩
  rw [LinearEquiv.trans_apply, hsw]
  ext k
  change Pi.single (M := fun _ => ZMod 2) j 1 k +
    (Pi.single (M := fun _ => ZMod 2) j 1 j) • (v k + Pi.single (M := fun _ => ZMod 2) j 1 k) = v k
  simp only [Pi.single_eq_same, one_smul]
  rw [show Pi.single (M := fun _ => ZMod 2) j 1 k + (v k + Pi.single (M := fun _ => ZMod 2) j 1 k) =
    v k + (2 : ZMod 2) * Pi.single (M := fun _ => ZMod 2) j 1 k by ring]
  simp [show (2 : ZMod 2) = 0 by decide]

/-- `GL(m, ZMod 2)` pairwise entropy inequality (exact/sharp for every `m ≥ 1`):
`∑_{x ≠ y} (1/2) * bh (a x) (a y) ≤ ((2^m - 1) / m) * fiberH a`. -/
lemma pow_two_pairwise_entropy {m : ℕ} (hm : 0 < m) (a : (Fin m → ZMod 2) → ℝ)
    (ha : ∀ x, 0 ≤ a x) :
    (1 / 2 : ℝ) * ∑ x : Fin m → ZMod 2, ∑ y ∈ Finset.univ.erase x, bh (a x) (a y) ≤
      (((2 : ℝ) ^ m - 1) / (m : ℝ)) * fiberH a := by
  classical
  let V := Fin m → ZMod 2
  let G := V ≃ₗ[ZMod 2] V
  let : Fintype G := Fintype.ofInjective (fun e : G => (e : V → V)) DFunLike.coe_injective
  have hcardG_pos : (0 : ℝ) < (Fintype.card G : ℝ) :=
    Nat.cast_pos.mpr (Fintype.card_pos_iff.mpr ⟨LinearEquiv.refl (ZMod 2) V⟩)
  have hsingle : ∀ e : G,
      (1 / 2 : ℝ) * ∑ i : Fin m, ∑ x : V, bh (a x) (a (x + e (Pi.single i 1))) ≤ fiberH a := by
    intro e
    have hc := cube_entropy_zmod m (fun x => a (e x)) (fun x => ha _)
    have hl : ∑ i : Fin m, ∑ x : V, bh (a (e x)) (a (e (x + Pi.single i 1))) =
        ∑ i : Fin m, ∑ x : V, bh (a x) (a (x + e (Pi.single i 1))) :=
      Finset.sum_congr rfl fun i _ => by
        rw [← Equiv.sum_comp e.toEquiv (fun x => bh (a x) (a (x + e (Pi.single i 1))))]
        exact Finset.sum_congr rfl fun x _ => by simp [map_add]
    have hr : fiberH (fun x => a (e x)) = fiberH a := by
      unfold fiberH; dsimp only
      have h1 : ∑ x : V, a (e x) = ∑ x : V, a x := Equiv.sum_comp e.toEquiv a
      have h2 : ∑ x : V, a (e x) * Real.log (a (e x)) = ∑ x : V, a x * Real.log (a x) :=
        Equiv.sum_comp e.toEquiv (fun x => a x * Real.log (a x))
      rw [h1, h2]
    linarith
  have hsum := Finset.sum_le_sum (s := (Finset.univ : Finset G)) fun e _ => hsingle e
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← Finset.mul_sum] at hsum
  -- For fixed i and nonzero v, the count of e : G with e (e_i) = v is independent of v
  let cnt : Fin m → V → ℕ := fun i v =>
    (Finset.univ.filter (fun e : G => e (Pi.single i 1) = v)).card
  have hcnt_eq : ∀ (i : Fin m) {v₁ v₂ : V}, v₁ ≠ 0 → v₂ ≠ 0 → cnt i v₁ = cnt i v₂ := by
    intro i v₁ v₂ hv₁ hv₂
    obtain ⟨f₁, hf₁⟩ := exists_zmod_equiv_single_eq i hv₁
    obtain ⟨f₂, hf₂⟩ := exists_zmod_equiv_single_eq i hv₂
    let t := f₁.symm.trans f₂
    have ht : t v₁ = v₂ := by dsimp only [t]; rw [LinearEquiv.trans_apply, ← hf₁, f₁.symm_apply_apply, hf₂]
    refine Finset.card_bij (fun e _ => e.trans t) ?_ ?_ ?_
    · intro e he
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at he ⊢
      rw [LinearEquiv.trans_apply, he, ht]
    · intro e₁ _ e₂ _ heq
      apply LinearEquiv.ext; intro x
      have := congrArg (fun φ : G => t.symm (φ x)) heq
      change t.symm (t (e₁ x)) = t.symm (t (e₂ x)) at this
      simpa using this
    · intro e he
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at he
      refine ⟨e.trans t.symm, ?_, ?_⟩
      · simp only [Finset.mem_filter, Finset.mem_univ, true_and]
        rw [LinearEquiv.trans_apply, he, ← ht, t.symm_apply_apply]
      · ext x; simp
  have hcnt_val : ∀ (i : Fin m) {v : V}, v ≠ 0 →
      (cnt i v : ℝ) * ((2 : ℝ) ^ m - 1) = (Fintype.card G : ℝ) := by
    intro i v hv
    have hsum_all : ∑ u ∈ Finset.univ.erase (0 : V), cnt i u = Fintype.card G := by
      have hz : cnt i 0 = 0 := by
        refine Finset.card_eq_zero.mpr (Finset.filter_eq_empty_iff.mpr fun e _ he => ?_)
        have h1 : Pi.single i (1 : ZMod 2) = 0 := e.injective (he.trans e.map_zero.symm)
        have := congrFun h1 i; simp at this
      have htot : ∑ u : V, cnt i u = Fintype.card G := by
        have := Finset.card_eq_sum_card_fiberwise
          (s := (Finset.univ : Finset G)) (t := (Finset.univ : Finset V))
          (f := fun e : G => e (Pi.single i 1)) (fun _ _ => Finset.mem_univ _)
        simpa [cnt] using this.symm
      rw [← Finset.add_sum_erase Finset.univ (cnt i) (Finset.mem_univ (0 : V)), hz, zero_add] at htot
      exact htot
    have hconst : ∑ u ∈ Finset.univ.erase (0 : V), cnt i u =
        (Finset.univ.erase (0 : V)).card * cnt i v := by
      calc ∑ u ∈ Finset.univ.erase (0 : V), cnt i u
          = ∑ _u ∈ Finset.univ.erase (0 : V), cnt i v :=
              Finset.sum_congr rfl fun u hu => hcnt_eq i (Finset.ne_of_mem_erase hu) hv
        _ = (Finset.univ.erase (0 : V)).card * cnt i v := by simp
    have hcardV : (Finset.univ.erase (0 : V)).card = 2 ^ m - 1 := by
      rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ]
      simp [V, Fintype.card_pi, ZMod.card]
    have hnat : cnt i v * (2 ^ m - 1) = Fintype.card G := by
      rw [← hcardV, mul_comm, ← hconst, hsum_all]
    have hcast : ((2 ^ m - 1 : ℕ) : ℝ) = (2 : ℝ) ^ m - 1 := by
      rw [Nat.cast_sub (Nat.one_le_two_pow), Nat.cast_pow, Nat.cast_ofNat, Nat.cast_one]
    rw [← hcast, ← Nat.cast_mul, hnat]
  have hrew : ∑ e : G, ∑ i : Fin m, ∑ x : V, bh (a x) (a (x + e (Pi.single i 1))) =
      ((Fintype.card G : ℝ) / ((2 : ℝ) ^ m - 1)) * (m : ℝ) *
      ∑ x : V, ∑ y ∈ Finset.univ.erase x, bh (a x) (a y) := by
    have hden_pos : (0 : ℝ) < (2 : ℝ) ^ m - 1 := by
      have : (2 : ℕ) ≤ 2 ^ m := by
        calc 2 = 2 ^ 1 := by norm_num
          _ ≤ 2 ^ m := Nat.pow_le_pow_right (by norm_num) hm
      have : (2 : ℝ) ≤ (2 : ℝ) ^ m := by exact_mod_cast this
      linarith
    have hpair_sum : ∀ i : Fin m,
        ∑ e : G, ∑ x : V, bh (a x) (a (x + e (Pi.single i 1))) =
        ((Fintype.card G : ℝ) / ((2 : ℝ) ^ m - 1)) *
        ∑ x : V, ∑ y ∈ Finset.univ.erase x, bh (a x) (a y) := by
      intro i
      rw [Finset.sum_comm]
      have hinner : ∀ x : V,
          ∑ e : G, bh (a x) (a (x + e (Pi.single i 1))) =
          ((Fintype.card G : ℝ) / ((2 : ℝ) ^ m - 1)) *
          ∑ y ∈ Finset.univ.erase x, bh (a x) (a y) := by
        intro x
        rw [← Finset.sum_fiberwise_of_maps_to (s := Finset.univ) (t := Finset.univ.erase 0)
          (g := fun e : G => e (Pi.single i 1)) (fun e _ => Finset.mem_erase.mpr
            ⟨fun h => by
              have h1 : Pi.single i (1 : ZMod 2) = 0 := e.injective (h.trans e.map_zero.symm)
              have := congrFun h1 i; simp at this, Finset.mem_univ _⟩)]
        calc ∑ v ∈ Finset.univ.erase (0 : V),
              ∑ e ∈ Finset.univ.filter (fun e : G => e (Pi.single i 1) = v),
                bh (a x) (a (x + e (Pi.single i 1)))
            = ∑ v ∈ Finset.univ.erase (0 : V), (cnt i v : ℝ) * bh (a x) (a (x + v)) := by
                refine Finset.sum_congr rfl fun v _ => ?_
                have : ∀ e ∈ Finset.univ.filter (fun e : G => e (Pi.single i 1) = v),
                    bh (a x) (a (x + e (Pi.single i 1))) = bh (a x) (a (x + v)) :=
                  fun e he => by rw [(Finset.mem_filter.mp he).2]
                rw [Finset.sum_congr rfl this, Finset.sum_const, nsmul_eq_mul]
          _ = ((Fintype.card G : ℝ) / ((2 : ℝ) ^ m - 1)) *
                ∑ v ∈ Finset.univ.erase (0 : V), bh (a x) (a (x + v)) := by
                rw [Finset.mul_sum]
                refine Finset.sum_congr rfl fun v hv => ?_
                have hc : (cnt i v : ℝ) = (Fintype.card G : ℝ) / ((2 : ℝ) ^ m - 1) :=
                  eq_div_of_mul_eq hden_pos.ne' (hcnt_val i (Finset.ne_of_mem_erase hv))
                rw [hc]
          _ = ((Fintype.card G : ℝ) / ((2 : ℝ) ^ m - 1)) *
                ∑ y ∈ Finset.univ.erase x, bh (a x) (a y) := by
                congr 1
                refine Finset.sum_bij (fun v _ => x + v) ?_ ?_ ?_ ?_
                · intro v hv
                  refine Finset.mem_erase.mpr ⟨fun h => ?_, Finset.mem_univ _⟩
                  exact (Finset.ne_of_mem_erase hv) (by
                    have := congrArg (fun z => z - x) h; simpa using this)
                · intro v₁ _ v₂ _ h; exact add_left_cancel h
                · intro y hy
                  refine ⟨y - x, Finset.mem_erase.mpr ⟨sub_ne_zero.mpr (Finset.ne_of_mem_erase hy),
                    Finset.mem_univ _⟩, add_sub_cancel x y⟩
                · intro _ _; rfl
      simp_rw [hinner, ← Finset.mul_sum]
    rw [Finset.sum_comm]
    simp_rw [hpair_sum, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    ring
  rw [hrew] at hsum
  have hm_pos : (0 : ℝ) < (m : ℝ) := Nat.cast_pos.mpr hm
  have hden_pos : (0 : ℝ) < (2 : ℝ) ^ m - 1 := by
    have : (2 : ℕ) ≤ 2 ^ m := by
      calc 2 = 2 ^ 1 := by norm_num
        _ ≤ 2 ^ m := Nat.pow_le_pow_right (by norm_num) hm
    have : (2 : ℝ) ≤ (2 : ℝ) ^ m := by exact_mod_cast this
    linarith
  have hdiv : ((Fintype.card G : ℝ) / ((2 : ℝ) ^ m - 1)) * (m : ℝ) > 0 := by positivity
  have hstep := mul_le_mul_of_nonneg_left hsum
    (show (0 : ℝ) ≤ ((2 : ℝ) ^ m - 1) / ((Fintype.card G : ℝ) * (m : ℝ)) by positivity)
  have hsimpL : ((2 : ℝ) ^ m - 1) / ((Fintype.card G : ℝ) * (m : ℝ)) *
      ((1 / 2 : ℝ) * (((Fintype.card G : ℝ) / ((2 : ℝ) ^ m - 1)) * (m : ℝ) *
        ∑ x : V, ∑ y ∈ Finset.univ.erase x, bh (a x) (a y))) =
      (1 / 2 : ℝ) * ∑ x : V, ∑ y ∈ Finset.univ.erase x, bh (a x) (a y) := by field_simp
  have hsimpR : ((2 : ℝ) ^ m - 1) / ((Fintype.card G : ℝ) * (m : ℝ)) *
      ((Fintype.card G : ℝ) * fiberH a) = (((2 : ℝ) ^ m - 1) / (m : ℝ)) * fiberH a := by field_simp
  linarith

/-- Padded pairwise entropy inequality for ALL `k ≥ 2` (exact at every `k = 2^m`). -/
lemma kary_pairwise_entropy {k : ℕ} (hk : 2 ≤ k) (a : Fin k → ℝ) (ha : ∀ r, 0 ≤ a r) :
    let m := Nat.clog 2 k
    (1 / 2 : ℝ) * ∑ r : Fin k, ∑ s ∈ Finset.univ.erase r, bh (a r) (a s) ≤
      (((2 : ℝ) ^ m - 1) / (m : ℝ)) * fiberH a := by
  intro m
  have hm : 0 < m := Nat.clog_pos (by norm_num) (by omega)
  have hk_le : k ≤ 2 ^ m := Nat.le_pow_clog (by norm_num) k
  let emb : Fin k ↪ (Fin m → ZMod 2) :=
    (Fin.castLEEmb hk_le).trans
      (Fintype.equivOfCardEq (by simp [Fintype.card_pi, ZMod.card])).toEmbedding
  let pad : (Fin m → ZMod 2) → ℝ := fun x =>
    if h : ∃ r : Fin k, emb r = x then a h.choose else 0
  have hpad_emb : ∀ r : Fin k, pad (emb r) = a r := by
    intro r
    have h : ∃ r' : Fin k, emb r' = emb r := ⟨r, rfl⟩
    simp only [pad, dif_pos h]
    exact congrArg a (emb.injective h.choose_spec)
  have hpad_off : ∀ x, x ∉ Finset.univ.image emb → pad x = 0 := by
    intro x hx
    have h : ¬ ∃ r : Fin k, emb r = x := fun ⟨r, hr⟩ =>
      hx (Finset.mem_image.mpr ⟨r, Finset.mem_univ r, hr⟩)
    simp [pad, h]
  have hpad_nn : ∀ x, 0 ≤ pad x := fun x => by
    dsimp only [pad]; split_ifs <;> [exact ha _; exact le_rfl]
  have hpw := pow_two_pairwise_entropy hm pad hpad_nn
  have hsum_pad : ∀ f : ℝ → ℝ, f 0 = 0 → ∑ x, f (pad x) = ∑ r : Fin k, f (a r) := by
    intro f hf0
    rw [← Finset.sum_subset (Finset.subset_univ (Finset.univ.image emb))]
    · rw [Finset.sum_image (fun r₁ _ r₂ _ h => emb.injective h)]
      exact Finset.sum_congr rfl fun r _ => by rw [hpad_emb]
    · intro x _ hx; rw [hpad_off x hx, hf0]
  have hfib : fiberH pad = fiberH a := by
    unfold fiberH
    rw [show (∑ i, pad i) = ∑ i, a i from hsum_pad id rfl,
      hsum_pad (fun t => t * Real.log t) (by simp)]
  have hpairs : ∑ x, ∑ y ∈ Finset.univ.erase x, bh (pad x) (pad y) =
      ∑ r : Fin k, ∑ s ∈ Finset.univ.erase r, bh (a r) (a s) := by
    rw [← Finset.sum_subset (Finset.subset_univ (Finset.univ.image emb))]
    · rw [Finset.sum_image (fun r₁ _ r₂ _ h => emb.injective h)]
      refine Finset.sum_congr rfl fun r _ => ?_
      rw [hpad_emb]
      rw [← Finset.sum_subset (show (Finset.univ.erase r).image emb ⊆ Finset.univ.erase (emb r) by
        intro y hy
        obtain ⟨s, hs, rfl⟩ := Finset.mem_image.mp hy
        exact Finset.mem_erase.mpr ⟨fun he => (Finset.ne_of_mem_erase hs) (emb.injective he),
          Finset.mem_univ _⟩)]
      · rw [Finset.sum_image (fun r₁ _ r₂ _ h => emb.injective h)]
        exact Finset.sum_congr rfl fun s _ => by rw [hpad_emb]
      · intro y _ hy
        have hnot2 : ¬ ∃ s : Fin k, emb s = y := by
          intro ⟨s, hs⟩
          by_cases hsr : s = r
          · subst hsr; exact (Finset.notMem_erase (emb s) Finset.univ) (by rwa [hs] at *)
          · exact hy (Finset.mem_image.mpr ⟨s, Finset.mem_erase.mpr ⟨hsr, Finset.mem_univ _⟩, hs⟩)
        simp [pad, hnot2, bh_zero_right]
    · intro x _ hx; rw [hpad_off x hx]; simp [bh_zero_left]
  rw [hpairs, hfib] at hpw
  exact hpw

/-- Base parameters for general `k ≥ 2` (`m = Nat.clog 2 k`, `K = 2^m`). -/
noncomputable def sK (k : ℕ) : ℝ :=
  let m := Nat.clog 2 k
  (m : ℝ) * Real.log 2 / ((2 : ℝ) ^ m - 1)

noncomputable def cK (k : ℕ) : ℝ := 2 * sK k

noncomputable def B_K (k : ℕ) : ℝ :=
  ∑ d ∈ Finset.range k, (Real.exp (-cK k)) ^ d

lemma sK_pos {k : ℕ} (hk : 2 ≤ k) : 0 < sK k := by
  unfold sK
  have hm : 0 < Nat.clog 2 k := Nat.clog_pos (by norm_num) (by omega)
  have hden : (0 : ℝ) < (2 : ℝ) ^ Nat.clog 2 k - 1 := by
    have : (2 : ℕ) ≤ 2 ^ Nat.clog 2 k := by
      calc 2 = 2 ^ 1 := by norm_num
        _ ≤ 2 ^ Nat.clog 2 k := Nat.pow_le_pow_right (by norm_num) hm
    have : (2 : ℝ) ≤ (2 : ℝ) ^ Nat.clog 2 k := by exact_mod_cast this
    linarith
  have hl := Real.log_pos (by norm_num : (1 : ℝ) < 2)
  positivity

lemma sK_two : sK 2 = Real.log 2 := by
  unfold sK
  have : Nat.clog 2 2 = 1 := by decide
  rw [this]; norm_num

lemma B_K_two : B_K 2 = 5 / 4 := by
  unfold B_K cK
  rw [sK_two, Finset.sum_range_succ, Finset.sum_range_one]
  have he : Real.exp (-(2 * Real.log 2)) = 1 / 4 := by
    rw [Real.exp_neg, show 2 * Real.log 2 = Real.log (2 ^ 2 : ℝ) by rw [Real.log_pow]; norm_num,
      Real.exp_log (by norm_num)]
    norm_num
  rw [he]; norm_num

/-! ### `GridAUSO`, degree generating function, and refined-index bijection -/

abbrev Grid (k n : ℕ) := Fin n → Fin k

def updateCoord {k n : ℕ} (v : Grid k n) (i : Fin n) (a : Fin k) : Grid k n :=
  Function.update v i a

def IsGridSinkIn {k n : ℕ} (orient : Grid k n → Fin n → Fin k → Bool)
    (T : Fin n → Finset (Fin k)) (v : Grid k n) : Prop :=
  (∀ i, v i ∈ T i) ∧ (∀ i a, a ∈ T i → a ≠ v i → orient v i a = false)

/-- An acyclic unique-sink orientation of the `k`-ary grid `{0, …, k-1}^n`
(equivalently, a multiallelic semismooth fitness landscape on `n` loci with
`k` alleles each). -/
structure GridAUSO (k n : ℕ) where
  orient : Grid k n → Fin n → Fin k → Bool
  consistent : ∀ v i a, a ≠ v i → orient (updateCoord v i a) i (v i) = !(orient v i a)
  rank : Grid k n → ℕ
  rank_lt : ∀ v, rank v < k ^ n
  rank_mono : ∀ v i a, a ≠ v i → orient v i a = true → rank v < rank (updateCoord v i a)
  subgrid_unique_sink : ∀ T : Fin n → Finset (Fin k),
    (∀ i, (T i).Nonempty) → ∃! v, IsGridSinkIn orient T v

def outIn {k n : ℕ} (O : GridAUSO k n) (v : Grid k n) (i : Fin n) : Finset (Fin k) :=
  (Finset.univ.erase (v i)).filter (fun a => O.orient v i a = true)

def inIn {k n : ℕ} (O : GridAUSO k n) (v : Grid k n) (i : Fin n) : Finset (Fin k) :=
  (Finset.univ.erase (v i)).filter (fun a => O.orient v i a = false)

def outdegIn {k n : ℕ} (O : GridAUSO k n) (v : Grid k n) (i : Fin n) : ℕ :=
  (outIn O v i).card

def totalOutdeg {k n : ℕ} (O : GridAUSO k n) (v : Grid k n) : ℕ :=
  ∑ i : Fin n, outdegIn O v i

lemma outdegIn_add_inIn {k n : ℕ} (O : GridAUSO k n) (v : Grid k n) (i : Fin n) :
    outdegIn O v i + (inIn O v i).card = k - 1 := by
  have hd : Disjoint (outIn O v i) (inIn O v i) := by
    rw [Finset.disjoint_left]; intro a h1 h2
    have a1 := (Finset.mem_filter.mp h1).2
    have a2 := (Finset.mem_filter.mp h2).2
    simp [a1] at a2
  have hu : outIn O v i ∪ inIn O v i = Finset.univ.erase (v i) := by
    ext a; simp only [Finset.mem_union, outIn, inIn, Finset.mem_filter]
    constructor
    · rintro (⟨h, _⟩ | ⟨h, _⟩) <;> exact h
    · intro h
      cases h' : O.orient v i a
      · right; exact ⟨h, rfl⟩
      · left; exact ⟨h, rfl⟩
  rw [outdegIn, ← Finset.card_union_of_disjoint hd, hu,
    Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_fin]

lemma outdegIn_lt {k n : ℕ} (hk : 0 < k) (O : GridAUSO k n) (v : Grid k n) (i : Fin n) :
    outdegIn O v i < k := by
  have := outdegIn_add_inIn O v i; omega

/-- The 5-line subgrid-sink binomial generating function identity (valid for ALL
`k ≥ 1`, `n : ℕ`, every `GridAUSO k n`, and every `y : Fin n → ℝ`). -/
theorem degree_genfun {k n : ℕ} (hk : 0 < k) (O : GridAUSO k n) (y : Fin n → ℝ) :
    ∑ v : Grid k n, ∏ i : Fin n, y i ^ outdegIn O v i =
      ∏ i : Fin n, ∑ d ∈ Finset.range k, y i ^ d := by
  -- First prove the identity for all nonzero `z : Fin n → ℝ` via subgrid-sink double counting
  have hnz : ∀ z : Fin n → ℝ, (∀ i, z i ≠ 0) →
      ∑ v : Grid k n, ∏ i : Fin n, z i ^ outdegIn O v i =
        ∏ i : Fin n, ∑ d ∈ Finset.range k, z i ^ d := by
    intro z hz
    let t : Fin n → ℝ := fun i => (z i)⁻¹
    let subgrids : Finset (Fin n → Finset (Fin k)) :=
      Finset.univ.filter (fun T : Fin n → Finset (Fin k) => ∀ i, (T i).Nonempty)
    have hway1 : ∑ T ∈ subgrids, ∏ i : Fin n, (t i - 1) ^ ((T i).card - 1) =
        ∏ i : Fin n, ∑ d ∈ Finset.range k, t i ^ d := by
      have hfactor : ∀ i : Fin n,
          ∑ A ∈ Finset.univ.filter (fun S : Finset (Fin k) => S.Nonempty),
            (t i - 1) ^ (A.card - 1) = ∑ d ∈ Finset.range k, t i ^ d := by
        intro i
        have hbin : ∑ A : Finset (Fin k), (t i - 1) ^ A.card = t i ^ k := by
          have := add_pow (t i - 1) (1 : ℝ) k
          rw [show t i - 1 + 1 = t i by ring] at this
          rw [this]
          calc ∑ A : Finset (Fin k), (t i - 1) ^ A.card
              = ∑ r ∈ Finset.range (k + 1),
                  ∑ A ∈ (Finset.univ : Finset (Fin k)).powersetCard r, (t i - 1) ^ r := by
                  rw [← Finset.powerset_univ, Finset.sum_powerset]
                  simp only [Finset.card_univ, Fintype.card_fin]
                  refine Finset.sum_congr rfl fun r _ =>
                    Finset.sum_congr rfl fun A hA => by rw [(Finset.mem_powersetCard.mp hA).2]
            _ = ∑ r ∈ Finset.range (k + 1), (t i - 1) ^ r * 1 ^ (k - r) * (Nat.choose k r : ℝ) := by
                  refine Finset.sum_congr rfl fun r _ => ?_
                  rw [Finset.sum_const, Finset.card_powersetCard, Finset.card_fin, nsmul_eq_mul]
                  ring
        have hsplit := Finset.add_sum_erase (Finset.univ : Finset (Finset (Fin k)))
          (fun A => (t i - 1) ^ A.card) (Finset.mem_univ (∅ : Finset (Fin k)))
        rw [Finset.card_empty, pow_zero] at hsplit
        have hne_eq : Finset.univ.erase (∅ : Finset (Fin k)) =
            Finset.univ.filter (fun S : Finset (Fin k) => S.Nonempty) := by
          ext S; simp [Finset.nonempty_iff_ne_empty]
        rw [hne_eq] at hsplit
        have hgeom : (t i - 1) * ∑ d ∈ Finset.range k, t i ^ d = t i ^ k - 1 := by
          have := geom_sum_mul (t i) k; linarith
        by_cases ht1 : t i - 1 = 0
        · have hti1 : t i = 1 := by linarith
          simp only [hti1, one_pow, Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_one,
            sub_self]
          have hcard1 : ∀ A ∈ Finset.univ.filter (fun S : Finset (Fin k) => S.Nonempty),
              (0 : ℝ) ^ (A.card - 1) = if A.card = 1 then 1 else 0 := fun A hA => by
            have hp : 0 < A.card := Finset.card_pos.mpr (Finset.mem_filter.mp hA).2
            by_cases h1 : A.card = 1
            · rw [h1]; norm_num
            · rw [if_neg h1, zero_pow (by omega)]
          rw [Finset.sum_congr rfl hcard1, ← Finset.sum_filter]
          have hfilt : (Finset.univ.filter (fun S : Finset (Fin k) => S.Nonempty)).filter
              (fun A => A.card = 1) = Finset.univ.powersetCard 1 := by
            ext A; simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_powersetCard,
              Finset.subset_univ]
            exact ⟨fun h => h.2, fun h => ⟨Finset.card_pos.mp (h ▸ Nat.one_pos), h⟩⟩
          rw [hfilt, Finset.sum_const, Finset.card_powersetCard, Finset.card_fin, Nat.choose_one_right,
            nsmul_eq_mul, mul_one]
        · apply mul_left_cancel₀ ht1
          rw [Finset.mul_sum, hgeom]
          have hpow : ∀ A ∈ Finset.univ.filter (fun S : Finset (Fin k) => S.Nonempty),
              (t i - 1) * (t i - 1) ^ (A.card - 1) = (t i - 1) ^ A.card := fun A hA => by
            have hp := Finset.card_pos.mpr (Finset.mem_filter.mp hA).2
            rw [← pow_succ', Nat.sub_add_cancel hp]
          rw [Finset.sum_congr rfl hpow]; linarith [hbin, hsplit]
      have hprod := Fintype.prod_sum (fun (i : Fin n) (A : {S : Finset (Fin k) // S.Nonempty}) =>
        (t i - 1) ^ (A.1.card - 1))
      have hsub_eq : ∑ T ∈ subgrids, ∏ i : Fin n, (t i - 1) ^ ((T i).card - 1) =
          ∑ T : Fin n → {S : Finset (Fin k) // S.Nonempty},
            ∏ i : Fin n, (t i - 1) ^ ((T i).1.card - 1) := by
        symm
        refine Finset.sum_bij (fun T _ => fun i => (T i).1) ?_ ?_ ?_ ?_
        · intro T _; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun i => (T i).2⟩
        · intro T₁ _ T₂ _ h; funext i; exact Subtype.ext (congrFun h i)
        · intro T hT
          refine ⟨fun i => ⟨T i, (Finset.mem_filter.mp hT).2 i⟩, Finset.mem_univ _, rfl⟩
        · intro _ _; rfl
      rw [hsub_eq, ← hprod]
      refine Finset.prod_congr rfl fun i _ => ?_
      have hsub_sum : ∑ A : {S : Finset (Fin k) // S.Nonempty}, (t i - 1) ^ (A.1.card - 1) =
          ∑ A ∈ Finset.univ.filter (fun S : Finset (Fin k) => S.Nonempty),
            (t i - 1) ^ (A.card - 1) := by
        refine Finset.sum_bij (fun A _ => A.1) ?_ ?_ ?_ ?_
        · intro A _; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, A.2⟩
        · intro A₁ _ A₂ _ h; exact Subtype.ext h
        · intro A hA; exact ⟨⟨A, (Finset.mem_filter.mp hA).2⟩, Finset.mem_univ _, rfl⟩
        · intro _ _; rfl
      rw [hsub_sum, hfactor i]
    have hway2 : ∑ T ∈ subgrids, ∏ i : Fin n, (t i - 1) ^ ((T i).card - 1) =
        ∑ v : Grid k n, ∏ i : Fin n, t i ^ (k - 1 - outdegIn O v i) := by
      let sinkOf : (Fin n → Finset (Fin k)) → Grid k n := fun T =>
        if h : ∀ i, (T i).Nonempty then (O.subgrid_unique_sink T h).choose
        else fun _ => ⟨0, hk⟩
      rw [← Finset.sum_fiberwise_of_maps_to (s := subgrids) (t := Finset.univ)
        (g := sinkOf) (fun _ _ => Finset.mem_univ _)]
      refine Finset.sum_congr rfl fun v _ => ?_
      have hfib : subgrids.filter (fun T => sinkOf T = v) =
          Finset.univ.filter (fun T : Fin n → Finset (Fin k) =>
            ∀ i, v i ∈ T i ∧ T i \ {v i} ⊆ inIn O v i) := by
        ext T; simp only [Finset.mem_filter, Finset.mem_univ, true_and, subgrids]
        constructor
        · rintro ⟨hT, hs⟩
          simp only [sinkOf, dif_pos hT] at hs
          have hspec := (O.subgrid_unique_sink T hT).choose_spec.1
          rw [hs] at hspec
          intro i; refine ⟨hspec.1 i, fun a ha => ?_⟩
          simp only [Finset.mem_sdiff, Finset.mem_singleton] at ha
          exact Finset.mem_filter.mpr ⟨Finset.mem_erase.mpr ⟨ha.2, Finset.mem_univ _⟩,
            hspec.2 i a ha.1 ha.2⟩
        · intro h
          have hT : ∀ i, (T i).Nonempty := fun i => ⟨v i, (h i).1⟩
          refine ⟨hT, ?_⟩
          simp only [sinkOf, dif_pos hT]
          exact ((O.subgrid_unique_sink T hT).choose_spec.2 v ⟨fun i => (h i).1,
            fun i a ha hne => (Finset.mem_filter.mp ((h i).2
              (Finset.mem_sdiff.mpr ⟨ha, Finset.notMem_singleton.mpr hne⟩))).2⟩).symm
      rw [hfib]
      have hbij : ∑ T ∈ Finset.univ.filter (fun T : Fin n → Finset (Fin k) =>
            ∀ i, v i ∈ T i ∧ T i \ {v i} ⊆ inIn O v i),
            ∏ i : Fin n, (t i - 1) ^ ((T i).card - 1) =
          ∑ A : ∀ i : Fin n, {S : Finset (Fin k) // S ⊆ inIn O v i},
            ∏ i : Fin n, (t i - 1) ^ (A i).1.card := by
        symm
        refine Finset.sum_bij (fun A _ => fun i => insert (v i) (A i).1) ?_ ?_ ?_ ?_
        · intro A _
          refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun i => ⟨Finset.mem_insert_self _ _, ?_⟩⟩
          intro a ha
          simp only [Finset.mem_sdiff, Finset.mem_insert, Finset.mem_singleton] at ha
          rcases ha.1 with rfl | hmem
          · exact (ha.2 rfl).elim
          · exact (A i).2 hmem
        · intro A₁ _ A₂ _ heq
          funext i; apply Subtype.ext
          have hi : insert (v i) (A₁ i).1 = insert (v i) (A₂ i).1 := congrFun heq i
          have hn1 : v i ∉ (A₁ i).1 := fun hm =>
            (Finset.ne_of_mem_erase (Finset.mem_filter.mp ((A₁ i).2 hm)).1) rfl
          have hn2 : v i ∉ (A₂ i).1 := fun hm =>
            (Finset.ne_of_mem_erase (Finset.mem_filter.mp ((A₂ i).2 hm)).1) rfl
          ext a
          by_cases h : a = v i
          · subst h; simp [hn1, hn2]
          · have := congrArg (fun S : Finset (Fin k) => a ∈ S) hi
            simpa [h] using this
        · intro T hT
          have h := (Finset.mem_filter.mp hT).2
          refine ⟨fun i => ⟨T i \ {v i}, (h i).2⟩, Finset.mem_univ _, ?_⟩
          funext i; ext a
          simp only [Finset.mem_insert, Finset.mem_sdiff, Finset.mem_singleton]
          by_cases ha : a = v i
          · subst ha; simp [(h i).1]
          · simp [ha]
        · intro A _
          refine Finset.prod_congr rfl fun i _ => ?_
          have hn : v i ∉ (A i).1 := fun hm =>
            (Finset.ne_of_mem_erase (Finset.mem_filter.mp ((A i).2 hm)).1) rfl
          rw [Finset.card_insert_of_notMem hn]; simp
      rw [hbij]
      have hps := (Fintype.prod_sum (fun (i : Fin n) (A : {S : Finset (Fin k) // S ⊆ inIn O v i}) =>
        (t i - 1) ^ A.1.card)).symm
      rw [hps]
      refine Finset.prod_congr rfl fun i _ => ?_
      have hin : (inIn O v i).card = k - 1 - outdegIn O v i := by
        have := outdegIn_add_inIn O v i; omega
      rw [← hin]
      have hpow : ∑ A : {S : Finset (Fin k) // S ⊆ inIn O v i}, (t i - 1) ^ A.1.card =
          ∑ A ∈ (inIn O v i).powerset, (t i - 1) ^ A.card := by
        refine Finset.sum_bij (fun A _ => A.1) ?_ ?_ ?_ ?_
        · intro A _; exact Finset.mem_powerset.mpr A.2
        · intro A₁ _ A₂ _ h; exact Subtype.ext h
        · intro A hA; exact ⟨⟨A, Finset.mem_powerset.mp hA⟩, Finset.mem_univ _, rfl⟩
        · intro _ _; rfl
      rw [hpow, Finset.sum_powerset]
      calc ∑ r ∈ Finset.range ((inIn O v i).card + 1),
            ∑ A ∈ (inIn O v i).powersetCard r, (t i - 1) ^ A.card
          = ∑ r ∈ Finset.range ((inIn O v i).card + 1),
              (t i - 1) ^ r * 1 ^ ((inIn O v i).card - r) * (Nat.choose (inIn O v i).card r : ℝ) := by
              refine Finset.sum_congr rfl fun r _ => ?_
              rw [Finset.sum_congr rfl fun A hA => by rw [(Finset.mem_powersetCard.mp hA).2],
                Finset.sum_const, Finset.card_powersetCard, nsmul_eq_mul]
              ring
        _ = (t i - 1 + 1) ^ (inIn O v i).card := (add_pow (t i - 1) 1 _).symm
        _ = t i ^ (inIn O v i).card := by ring
    have heq := hway2.symm.trans hway1
    have hmul := congrArg (fun x => (∏ i : Fin n, z i ^ (k - 1)) * x) heq
    rw [Finset.mul_sum, ← Finset.prod_mul_distrib] at hmul
    convert hmul using 1
    · refine Finset.sum_congr rfl fun v _ => ?_
      rw [← Finset.prod_mul_distrib]
      refine Finset.prod_congr rfl fun i _ => ?_
      have hd : outdegIn O v i ≤ k - 1 := by
        have := outdegIn_add_inIn O v i; omega
      dsimp only [t]
      rw [inv_pow, show z i ^ (k - 1) = z i ^ outdegIn O v i * z i ^ (k - 1 - outdegIn O v i) by
        rw [← pow_add, Nat.add_sub_of_le hd]]
      field_simp [hz i]
    · refine Finset.prod_congr rfl fun i _ => ?_
      have hrev := Finset.sum_range_reflect (fun d => z i ^ d) k
      rw [← hrev, Finset.mul_sum]
      refine Finset.sum_congr rfl fun d hd => ?_
      have hd' : d ≤ k - 1 := by have := Finset.mem_range.mp hd; omega
      dsimp only [t]
      rw [inv_pow, show z i ^ (k - 1) = z i ^ (k - 1 - d) * z i ^ d by
        rw [← pow_add, Nat.sub_add_cancel hd']]
      field_simp [hz i]
  -- Extend from nonzero `z` to arbitrary `y` via continuity along `y + ε`
  have hL : Filter.Tendsto (fun ε : ℝ => ∑ v : Grid k n, ∏ i : Fin n, (y i + ε) ^ outdegIn O v i)
      (nhds 0) (nhds (∑ v : Grid k n, ∏ i : Fin n, y i ^ outdegIn O v i)) := by
    have hc : Continuous (fun ε : ℝ => ∑ v : Grid k n, ∏ i : Fin n, (y i + ε) ^ outdegIn O v i) := by
      fun_prop
    simpa using (hc.continuousAt (x := (0 : ℝ))).tendsto
  have hR : Filter.Tendsto (fun ε : ℝ => ∏ i : Fin n, ∑ d ∈ Finset.range k, (y i + ε) ^ d)
      (nhds 0) (nhds (∏ i : Fin n, ∑ d ∈ Finset.range k, y i ^ d)) := by
    have hc : Continuous (fun ε : ℝ => ∏ i : Fin n, ∑ d ∈ Finset.range k, (y i + ε) ^ d) := by
      fun_prop
    simpa using (hc.continuousAt (x := (0 : ℝ))).tendsto
  have hev : (fun ε : ℝ => ∑ v : Grid k n, ∏ i : Fin n, (y i + ε) ^ outdegIn O v i)
      =ᶠ[nhdsWithin 0 ({0}ᶜ)]
      (fun ε : ℝ => ∏ i : Fin n, ∑ d ∈ Finset.range k, (y i + ε) ^ d) := by
    have hmem : ∀ᶠ ε : ℝ in nhdsWithin 0 ({0}ᶜ), ∀ i : Fin n, y i + ε ≠ 0 := by
      refine Filter.eventually_all.mpr fun i => ?_
      by_cases hy : y i = 0
      · filter_upwards [self_mem_nhdsWithin] with ε hε
        rw [hy, zero_add]; exact hε
      · have hopen : IsOpen ({ε : ℝ | y i + ε ≠ 0}) :=
          isOpen_ne.preimage (continuous_const.add continuous_id)
        exact nhdsWithin_le_nhds (hopen.mem_nhds (by simp [hy]))
    filter_upwards [hmem] with ε hε
    exact hnz (fun i => y i + ε) hε
  exact tendsto_nhds_unique
    (hL.mono_left nhdsWithin_le_nhds)
    ((hR.mono_left nhdsWithin_le_nhds).congr' hev.symm)

/-- Base-`k` polynomial encoding of a refined index vector. -/
private def baseKCode {k n : ℕ} (d : Grid k n) : ℕ :=
  ∑ i : Fin n, (d i).val * k ^ i.val

private lemma baseKCode_lt {k n : ℕ} (hk : 0 < k) (d : Grid k n) : baseKCode d < k ^ n := by
  unfold baseKCode
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Fin.sum_univ_castSucc]
    have hprev : ∑ i : Fin n, (d i.castSucc).val * k ^ i.val < k ^ n :=
      ih (fun i => d i.castSucc)
    have hlast : (d (Fin.last n)).val ≤ k - 1 := by omega
    have hpow : k ^ (n + 1) = k ^ n + (k - 1) * k ^ n := by
      rw [pow_succ]; cases k with | zero => omega | succ k' => simp; ring
    simp only [Fin.val_castSucc, Fin.val_last]
    nlinarith [Nat.pow_pos hk (n := n)]

private lemma baseKCode_inj {k n : ℕ} (hk : 0 < k) : Function.Injective (@baseKCode k n) := by
  induction n with
  | zero => intro d₁ d₂ _; funext i; exact Fin.elim0 i
  | succ n ih =>
    intro d₁ d₂ h
    unfold baseKCode at h
    rw [Fin.sum_univ_castSucc, Fin.sum_univ_castSucc] at h
    have hlt1 : ∑ i : Fin n, (d₁ i.castSucc).val * k ^ i.val < k ^ n :=
      baseKCode_lt hk (fun i => d₁ i.castSucc)
    have hlt2 : ∑ i : Fin n, (d₂ i.castSucc).val * k ^ i.val < k ^ n :=
      baseKCode_lt hk (fun i => d₂ i.castSucc)
    have hlast : (d₁ (Fin.last n)).val = (d₂ (Fin.last n)).val := by
      have hm1 := congrArg (· / k ^ n) h
      simp only [Fin.val_castSucc, Fin.val_last] at hm1
      rw [Nat.add_mul_div_right _ _ (Nat.pow_pos hk), Nat.add_mul_div_right _ _ (Nat.pow_pos hk),
        Nat.div_eq_of_lt hlt1, Nat.div_eq_of_lt hlt2, zero_add, zero_add] at hm1
      exact hm1
    have hrest : baseKCode (fun i => d₁ i.castSucc) = baseKCode (fun i => d₂ i.castSucc) := by
      unfold baseKCode; simp only [Fin.val_castSucc, Fin.val_last, hlast] at h ⊢; omega
    have hcast := ih hrest
    funext i
    refine Fin.lastCases ?_ ?_ i
    · exact Fin.ext hlast
    · intro j; exact congrFun hcast j

/-- **Refined-index bijection theorem** (Gärtner–Morris–Rüst) for every
`k`-ary grid AUSO `O` on `{0, …, k - 1}^n`. -/
theorem refinedIndex_bijective {k n : ℕ} (hk : 0 < k) (O : GridAUSO k n) :
    Function.Bijective (fun v : Grid k n =>
      (fun i : Fin n => (⟨outdegIn O v i, outdegIn_lt hk O v i⟩ : Fin k))) := by
  let r : Grid k n → Grid k n := fun v i => ⟨outdegIn O v i, outdegIn_lt hk O v i⟩
  -- Polynomial identity: ∑ v, X ^ baseKCode (r v) = ∑ m < k^n, X ^ m
  have hpoly : ∀ t : ℝ, ∑ v : Grid k n, t ^ baseKCode (r v) = ∑ m ∈ Finset.range (k ^ n), t ^ m := by
    intro t
    have hg := degree_genfun hk O (fun i : Fin n => t ^ (k ^ i.val))
    have hL : ∑ v : Grid k n, ∏ i : Fin n, (t ^ k ^ i.val) ^ outdegIn O v i =
        ∑ v : Grid k n, t ^ baseKCode (r v) := by
      refine Finset.sum_congr rfl fun v _ => ?_
      unfold baseKCode
      have hpw : ∀ i : Fin n, (t ^ k ^ i.val) ^ outdegIn O v i = t ^ (outdegIn O v i * k ^ i.val) :=
        fun i => by rw [← pow_mul, mul_comm]
      simp_rw [hpw]; rw [Finset.prod_pow_eq_pow_sum]
    have hR : ∏ i : Fin n, ∑ d ∈ Finset.range k, (t ^ k ^ i.val) ^ d =
        ∑ m ∈ Finset.range (k ^ n), t ^ m := by
      have hrew : ∑ f : Fin n → Fin k, ∏ i : Fin n, (t ^ k ^ i.val) ^ (f i).val =
          ∏ i : Fin n, ∑ d : Fin k, (t ^ k ^ i.val) ^ d.val :=
        (Fintype.prod_sum (fun (i : Fin n) (d : Fin k) => (t ^ k ^ i.val) ^ d.val)).symm
      have hsub : ∑ f : Fin n → Fin k, ∏ i : Fin n, (t ^ k ^ i.val) ^ (f i).val =
          ∑ f : Grid k n, t ^ baseKCode f := by
        refine Finset.sum_congr rfl fun f _ => ?_
        unfold baseKCode
        have : ∀ i : Fin n, (t ^ k ^ i.val) ^ (f i).val = t ^ ((f i).val * k ^ i.val) :=
          fun i => by rw [← pow_mul, mul_comm]
        simp_rw [this]; rw [Finset.prod_pow_eq_pow_sum]
      rw [show (∏ i : Fin n, ∑ d ∈ Finset.range k, (t ^ k ^ i.val) ^ d) =
          ∏ i : Fin n, ∑ d : Fin k, (t ^ k ^ i.val) ^ d.val from
          Finset.prod_congr rfl fun i _ => (Fin.sum_univ_eq_sum_range (fun d => (t ^ k ^ i.val) ^ d) k).symm,
        ← hrew, hsub]
      refine Finset.sum_bij (fun f _ => baseKCode f) ?_ ?_ ?_ ?_
      · intro f _; exact Finset.mem_range.mpr (baseKCode_lt hk f)
      · intro f₁ _ f₂ _ h; exact baseKCode_inj hk h
      · intro m hm
        have hcard : (Finset.univ.image (@baseKCode k n)).card = (Finset.range (k ^ n)).card := by
          rw [Finset.card_image_of_injective _ (baseKCode_inj hk), Finset.card_univ,
            Finset.card_range]
          simp [Grid, Fintype.card_pi]
        have hsub' : Finset.univ.image (@baseKCode k n) ⊆ Finset.range (k ^ n) := by
          intro x hx; obtain ⟨f, _, rfl⟩ := Finset.mem_image.mp hx
          exact Finset.mem_range.mpr (baseKCode_lt hk f)
        have heq := Finset.eq_of_subset_of_card_le hsub' hcard.ge
        rw [← heq] at hm
        obtain ⟨f, _, rfl⟩ := Finset.mem_image.mp hm
        exact ⟨f, Finset.mem_univ _, rfl⟩
      · intro _ _; rfl
    rw [← hL, ← hR]; exact hg
  let P : Polynomial ℝ := ∑ v : Grid k n, Polynomial.X ^ baseKCode (r v)
  let Q : Polynomial ℝ := ∑ m ∈ Finset.range (k ^ n), Polynomial.X ^ m
  have hPQ : P = Q := Polynomial.funext fun t => by
    simp only [P, Q, Polynomial.eval_finsetSum, Polynomial.eval_pow, Polynomial.eval_X]
    exact hpoly t
  have hsurj : Function.Surjective r := by
    intro target
    have hc := congrArg (fun p : Polynomial ℝ => p.coeff (baseKCode target)) hPQ
    simp only [P, Q, Polynomial.finsetSum_coeff, Polynomial.coeff_X_pow] at hc
    have hrhs : ∑ m ∈ Finset.range (k ^ n), (if baseKCode target = m then (1 : ℝ) else 0) = 1 := by
      simp [Finset.mem_range.mpr (baseKCode_lt hk target)]
    rw [hrhs] at hc
    by_contra hno
    push Not at hno
    have hzero : ∑ v : Grid k n, (if baseKCode target = baseKCode (r v) then (1 : ℝ) else 0) = 0 :=
      Finset.sum_eq_zero fun v _ => if_neg fun he => hno v (baseKCode_inj hk he.symm)
    linarith
  exact ⟨Finite.injective_iff_surjective.mpr hsurj, hsurj⟩

/-! ### Multiallelic grid Shannon subadditivity -/

noncomputable def gridEdges : (k n : ℕ) → (Grid k n → ℝ) → ℝ
  | _, 0, _ => 0
  | k, n + 1, w =>
      (∑ b : Fin k, gridEdges k n (fun x => w (Fin.cons b x))) +
      ∑ x : Grid k n, fiberH (fun b : Fin k => w (Fin.cons b x))

lemma grid_entropy : ∀ (k n : ℕ) (w : Grid k n → ℝ), (∀ v, 0 ≤ w v) →
    gridEdges k n w ≤ fiberH w
  | _, 0, w, _ => by simp [gridEdges, fiberH, Grid]
  | k, n + 1, w, hw => by
    let s : Fin k → Grid k n → ℝ := fun b x => w (Fin.cons b x)
    have ih : ∑ b : Fin k, gridEdges k n (s b) ≤ ∑ b : Fin k, fiberH (s b) :=
      Finset.sum_le_sum fun b _ => grid_entropy k n (s b) (fun x => hw _)
    have hm : ∑ x : Grid k n, fiberH (fun b : Fin k => s b x) ≤
        fiberH (fun b : Fin k => ∑ x : Grid k n, s b x) :=
      fiberH_merge s (fun b x => hw _)
    have hsplit : ∀ f : Grid k (n + 1) → ℝ, ∑ v, f v = ∑ b : Fin k, ∑ x : Grid k n, f (Fin.cons b x) := by
      intro f
      rw [← Equiv.sum_comp (Fin.consEquiv (fun _ : Fin (n + 1) => Fin k)) f, Fintype.sum_prod_type]
      rfl
    have heq : (∑ b : Fin k, fiberH (s b)) + fiberH (fun b : Fin k => ∑ x : Grid k n, s b x) =
        fiberH w := by
      unfold fiberH
      rw [Finset.sum_sub_distrib, hsplit w, hsplit (fun v => w v * Real.log (w v))]
      dsimp only [s]; ring
    rw [gridEdges]; linarith

/-- Rewrite `gridEdges` as a sum over all coordinates `i` and fiber base points `x`. -/
lemma gridEdges_eq_sum_coords : ∀ (k n : ℕ) (hk : 0 < k) (w : Grid k n → ℝ),
    gridEdges k n w = ∑ i : Fin n, ∑ v : Grid k n,
      (if v i = ⟨0, hk⟩ then fiberH (fun a : Fin k => w (updateCoord v i a)) else 0)
  | _, 0, _, _ => by simp [gridEdges]
  | k, n + 1, hk, w => by
    let z0 : Fin k := ⟨0, hk⟩
    have hsucc_case : ∀ i : Fin n,
        (∑ v : Grid k (n + 1),
          if v i.succ = z0 then fiberH (fun a : Fin k => w (updateCoord v i.succ a)) else 0) =
        ∑ b : Fin k, ∑ x : Grid k n,
          if x i = z0 then fiberH (fun a : Fin k => w (Fin.cons b (updateCoord x i a))) else 0 := by
      intro i
      rw [← Equiv.sum_comp (Fin.consEquiv (fun _ : Fin (n + 1) => Fin k)), Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun x _ => ?_
      change (if (Fin.cons (α := fun _ : Fin (n + 1) => Fin k) b x) i.succ = z0
        then fiberH (fun a : Fin k => w (updateCoord (Fin.cons (α := fun _ : Fin (n + 1) => Fin k) b x) i.succ a))
        else 0) = _
      rw [Fin.cons_succ]
      split_ifs with h
      · congr 1; funext a; congr 1; funext j
        refine Fin.cases ?_ ?_ j
        · simp [updateCoord, (Fin.succ_ne_zero i).symm]
        · intro l; simp [updateCoord, Function.update_apply]
      · rfl
    rw [gridEdges.eq_def]
    simp only [Fin.sum_univ_succ]
    simp_rw [gridEdges_eq_sum_coords k n hk]
    rw [Finset.sum_comm]
    have hz : ∑ x : Grid k n, fiberH (fun b : Fin k => w (Fin.cons b x)) =
        ∑ v : Grid k (n + 1),
          if v 0 = z0 then fiberH (fun a : Fin k => w (updateCoord v 0 a)) else 0 := by
      rw [← Equiv.sum_comp (Fin.consEquiv (fun _ : Fin (n + 1) => Fin k)),
        Fintype.sum_prod_type]
      symm
      calc ∑ b : Fin k, ∑ x : Grid k n,
            (if (Fin.cons (α := fun _ : Fin (n + 1) => Fin k) b x) 0 = z0
             then fiberH (fun a => w (updateCoord (Fin.cons (α := fun _ : Fin (n + 1) => Fin k) b x) 0 a)) else 0)
          = ∑ x : Grid k n, ∑ b : Fin k,
              if b = z0 then fiberH (fun a => w (updateCoord (Fin.cons (α := fun _ : Fin (n + 1) => Fin k) b x) 0 a)) else 0 := by
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun b _ => ?_
                have h0 : (Fin.cons (α := fun _ : Fin (n + 1) => Fin k) b x) 0 = b :=
                  Fin.cons_zero (α := fun _ : Fin (n + 1) => Fin k) b x
                rw [h0]
        _ = ∑ x : Grid k n, fiberH (fun a => w (Fin.cons a x)) := by
              refine Finset.sum_congr rfl fun x _ => ?_
              rw [Finset.sum_ite_eq', if_pos (Finset.mem_univ _)]
              congr 1; funext a; congr 1; funext j
              refine Fin.cases ?_ ?_ j <;> simp [updateCoord]
    rw [add_comm]; congr 1
    exact Finset.sum_congr rfl fun i _ => (hsucc_case i).symm

/-! ## Section 4: `expSteps` basic lemmas and ordered-walk reduction for `GridAUSO` -/

noncomputable def expAux {k n : ℕ} (O : GridAUSO k n) : ℕ → Grid k n → ℝ
  | 0, _ => 0
  | t + 1, v =>
      if totalOutdeg O v = 0 then 0
      else 1 + (∑ i : Fin n, ∑ a ∈ outIn O v i, expAux O t (updateCoord v i a)) /
        (totalOutdeg O v : ℝ)

noncomputable def expSteps {k n : ℕ} (O : GridAUSO k n) (v : Grid k n) : ℝ :=
  expAux O (k ^ n) v

lemma expAux_nonneg {k n : ℕ} (O : GridAUSO k n) : ∀ t v, 0 ≤ expAux O t v
  | 0, _ => le_rfl
  | t + 1, v => by
      dsimp only [expAux]; split_ifs
      · exact le_rfl
      · have : 0 ≤ ∑ i : Fin n, ∑ a ∈ outIn O v i, expAux O t (updateCoord v i a) :=
          Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun a _ => expAux_nonneg O t _
        positivity

lemma expAux_stable {k n : ℕ} (O : GridAUSO k n) :
    ∀ t v, k ^ n - O.rank v ≤ t → expAux O t v = expAux O (k ^ n) v := by
  have hgen : ∀ t₁ t₂ v, k ^ n - O.rank v ≤ t₁ → k ^ n - O.rank v ≤ t₂ →
      expAux O t₁ v = expAux O t₂ v := by
    intro t₁
    induction t₁ with
    | zero =>
      intro t₂ v h1 _
      have := O.rank_lt v; omega
    | succ t₁ ih =>
      intro t₂ v h1 h2
      cases t₂ with
      | zero => have := O.rank_lt v; omega
      | succ t₂ =>
        dsimp only [expAux]; split_ifs
        · rfl
        · congr 2; refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun a ha => ?_
          have hmem := Finset.mem_filter.mp ha
          have hne : a ≠ v i := Finset.ne_of_mem_erase hmem.1
          have hlt := O.rank_mono v i a hne hmem.2
          exact ih t₂ _ (by have := O.rank_lt (updateCoord v i a); omega)
            (by have := O.rank_lt (updateCoord v i a); omega)
  intro t v h
  exact hgen t (k ^ n) v h (by omega)

lemma expSteps_eq_zero_of_outdeg_zero {k n : ℕ} (O : GridAUSO k n) {v : Grid k n}
    (h : totalOutdeg O v = 0) : expSteps O v = 0 := by
  unfold expSteps
  have hlt := O.rank_lt v
  cases hk : k ^ n with
  | zero => omega
  | succ t => simp [expAux, h]

lemma expSteps_bellman {k n : ℕ} (O : GridAUSO k n) {v : Grid k n}
    (h : totalOutdeg O v ≠ 0) :
    expSteps O v = 1 + (∑ i : Fin n, ∑ a ∈ outIn O v i, expSteps O (updateCoord v i a)) /
      (totalOutdeg O v : ℝ) := by
  unfold expSteps
  have hlt := O.rank_lt v
  cases hk : k ^ n with
  | zero => omega
  | succ t =>
    dsimp only [expAux]; rw [if_neg h]; congr 2
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun a ha => ?_
    have hmem := Finset.mem_filter.mp ha
    have hne : a ≠ v i := Finset.ne_of_mem_erase hmem.1
    have hmono := O.rank_mono v i a hne hmem.2
    have hr := O.rank_lt (updateCoord v i a)
    have hst := expAux_stable O t (updateCoord v i a) (by rw [hk] at hr ⊢; omega)
    rw [hk] at hst; exact hst

/-- Every `GridAUSO` has a unique global sink (with `totalOutdeg = 0`). -/
lemma exists_globalSink {k n : ℕ} (hk : 0 < k) (O : GridAUSO k n) :
    ∃! v : Grid k n, totalOutdeg O v = 0 := by
  obtain ⟨v, hv, huniq⟩ := O.subgrid_unique_sink (fun _ => Finset.univ)
    (fun _ => ⟨⟨0, hk⟩, Finset.mem_univ _⟩)
  refine ⟨v, ?_, fun u hu => huniq u ⟨fun _ => Finset.mem_univ _, fun i a _ hne => ?_⟩⟩
  · unfold totalOutdeg outdegIn outIn
    refine Finset.sum_eq_zero fun i _ => Finset.card_eq_zero.mpr
      (Finset.filter_eq_empty_iff.mpr fun a ha => ?_)
    simp [hv.2 i a (Finset.mem_univ _) (Finset.ne_of_mem_erase ha)]
  · have hzero : ∀ j : Fin n, (outIn O u j).card = 0 := fun j =>
      Nat.eq_zero_of_le_zero ((Finset.single_le_sum (fun _ _ => Nat.zero_le _)
        (Finset.mem_univ j)).trans_eq hu)
    have hemp := Finset.card_eq_zero.mp (hzero i)
    by_contra htrue
    have hf : O.orient u i a = true := by
      cases h' : O.orient u i a <;> simp_all
    have : a ∈ outIn O u i := Finset.mem_filter.mpr ⟨Finset.mem_erase.mpr ⟨hne, Finset.mem_univ _⟩, hf⟩
    rw [hemp] at this; exact Finset.notMem_empty _ this

/-! ### Higher-level `k`-ary entropy upper bound (ALL `k ≥ 2`, ALL `n ≥ 1`) -/

/-- Reusable suffix-entropy reduction for any `GridAUSO k n` (`k ≥ 2`) and any
edge-entropy tangent `(s, c)` satisfying `c * a - s * a * log(a/b) ≤ (sK k / log 2) * bh a b`. -/
lemma grid_suffix_entropy {k n : ℕ} (hk : 2 ≤ k) (O : GridAUSO k n) (v : Grid k n)
    (hvs : totalOutdeg O v ≠ 0) {s c : ℝ} (hs : 0 < s)
    (hpair : ∀ a b : ℝ, 0 < a → 0 < b →
      c * a - s * (a * Real.log (a / b)) ≤ (sK k / Real.log 2) * bh a b) :
    ∃ (posOf : Grid k n → ℕ) (x : ℕ → ℝ),
      (∀ u, 1 ≤ posOf u ∧ posOf u ≤ k ^ n) ∧
      Function.Injective posOf ∧
      (∀ i, 1 ≤ i → i ≤ k ^ n → ∃ u, posOf u = i) ∧
      (∀ u w, O.rank u < O.rank w → posOf u < posOf w) ∧
      (∀ u, totalOutdeg O u = 0 → posOf u = k ^ n) ∧
      (∀ i, 0 ≤ x i ∧ x i ≤ 1 / s) ∧
      x (posOf v) = 1 / ((totalOutdeg O v : ℝ) * s) ∧
      (∀ u, u ≠ v → O.rank u ≤ O.rank v → x (posOf u) = 0) ∧
      expSteps O v = s * ∑ u ∈ Finset.univ.filter (fun u => totalOutdeg O u ≠ 0),
        (totalOutdeg O u : ℝ) * x (posOf u) ∧
      c * expSteps O v +
        s * Real.log (((totalOutdeg O v : ℝ) * s + 1) / (s + 1)) ≤
      s * ∑ u ∈ Finset.univ.filter (fun u => totalOutdeg O u ≠ 0),
        ((2 + x (posOf u)) * Real.log (1 + x (posOf u)) -
          x (posOf u) * Real.log (x (posOf u))) := by
  classical
  have hk0 : 0 < k := by omega
  let N := k ^ n
  have hNpos : 0 < N := Nat.pow_pos hk0
  -- Topological sort of Grid k n ordered by ASCENDING rank (min-rank first, sink last at N)
  let verts : List (Grid k n) :=
    (Finset.univ : Finset (Grid k n)).toList.mergeSort (fun u w => decide (O.rank u ≤ O.rank w))
  have hperm : verts.Perm (Finset.univ : Finset (Grid k n)).toList := List.mergeSort_perm _ _
  have hlen : verts.length = N := by
    rw [hperm.length_eq, Finset.length_toList, Finset.card_univ]; simp [Grid, Fintype.card_pi, N]
  have hsorted : verts.Pairwise (fun u w => decide (O.rank u ≤ O.rank w) = true) :=
    List.pairwise_mergeSort (fun _ _ _ hab hbc => by
      simp only [decide_eq_true_eq] at hab hbc ⊢; exact le_trans hab hbc)
      (fun a b => by simp only [Bool.or_eq_true, decide_eq_true_eq]; exact le_total _ _) _
  let posOf : Grid k n → ℕ := fun u => verts.idxOf u + 1
  have hpos_le : ∀ u, 1 ≤ posOf u ∧ posOf u ≤ N := fun u => by
    have hmem : u ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ u))
    have hi : verts.idxOf u < verts.length := List.idxOf_lt_length_of_mem hmem
    exact ⟨Nat.succ_pos _, by dsimp only [posOf]; rw [hlen] at hi; omega⟩
  have hpos_inj : Function.Injective posOf := by
    intro u w h
    have hi : verts.idxOf u = verts.idxOf w := Nat.succ.inj h
    have hu : u ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ u))
    have hw : w ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ w))
    have := congrArg (fun idx => verts[idx]?) hi
    rw [List.getElem?_eq_getElem (List.idxOf_lt_length_of_mem hu),
      List.getElem?_eq_getElem (List.idxOf_lt_length_of_mem hw),
      List.getElem_idxOf, List.getElem_idxOf] at this
    exact Option.some.inj this
  have hpos_lt : ∀ u w, O.rank u < O.rank w → posOf u < posOf w := by
    intro u w hr
    have hu : u ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ u))
    have hw : w ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ w))
    have hiu := List.idxOf_lt_length_of_mem hu
    have hiw := List.idxOf_lt_length_of_mem hw
    by_contra hge
    have hle : verts.idxOf w ≤ verts.idxOf u := by dsimp only [posOf] at hge; omega
    rcases hle.eq_or_lt with heq | hlt
    · have : u = w := hpos_inj (congrArg Nat.succ heq.symm)
      subst this; exact lt_irrefl _ hr
    · have hp := List.pairwise_iff_getElem.mp hsorted _ _ hiw hiu hlt
      rw [List.getElem_idxOf, List.getElem_idxOf, decide_eq_true_eq] at hp
      exact not_le_of_gt hr hp
  have hcard_pos : (Finset.univ.image posOf).card = N := by
    rw [Finset.card_image_of_injective _ hpos_inj, Finset.card_univ]
    simp [Grid, Fintype.card_pi, N]
  have hpos_surj : ∀ i, 1 ≤ i → i ≤ N → ∃ u, posOf u = i := by
    intro i hi1 hiN
    have hsub : Finset.univ.image posOf ⊆ Finset.Icc 1 N := by
      intro x hx; obtain ⟨u, _, rfl⟩ := Finset.mem_image.mp hx
      exact Finset.mem_Icc.mpr (hpos_le u)
    have heq := Finset.eq_of_subset_of_card_le hsub (by rw [hcard_pos, Nat.card_Icc]; omega)
    have : i ∈ Finset.univ.image posOf := heq ▸ Finset.mem_Icc.mpr ⟨hi1, hiN⟩
    obtain ⟨u, _, hu⟩ := Finset.mem_image.mp this
    exact ⟨u, hu⟩
  obtain ⟨sink, hsink0, hsink_uniq⟩ := exists_globalSink hk0 O
  have hmax_rank : ∀ u, u ≠ sink → O.rank u < O.rank sink := by
    intro u hu
    have hreach : ∀ t w, k ^ n - O.rank w ≤ t → w ≠ sink → O.rank w < O.rank sink := by
      intro t; induction t with
      | zero => intro w h _; have := O.rank_lt w; omega
      | succ t ih =>
        intro w hw hws
        have hposd : totalOutdeg O w ≠ 0 := fun hz => hws (hsink_uniq w hz)
        have hex : ∃ i : Fin n, (outIn O w i).Nonempty := by
          by_contra hall; push Not at hall
          exact hposd (Finset.sum_eq_zero fun i _ =>
            Finset.card_eq_zero.mpr (hall i))
        obtain ⟨i, a, ha⟩ := hex
        have hmem := Finset.mem_filter.mp ha
        have hmono := O.rank_mono w i a (Finset.ne_of_mem_erase hmem.1) hmem.2
        by_cases he : updateCoord w i a = sink
        · rwa [← he]
        · exact lt_trans hmono (ih _ (by have := O.rank_lt (updateCoord w i a); omega) he)
    exact hreach (k ^ n) u (by omega) hu
  have hsink_pos : posOf sink = N := by
    have hpos_ge : ∀ u, posOf u ≤ posOf sink := fun u => by
      by_cases h : u = sink
      · rw [h]
      · exact (hpos_lt u sink (hmax_rank u h)).le
    have hsub : Finset.univ.image posOf ⊆ Finset.Icc 1 (posOf sink) := by
      intro x hx; obtain ⟨u, _, rfl⟩ := Finset.mem_image.mp hx
      exact Finset.mem_Icc.mpr ⟨(hpos_le u).1, hpos_ge u⟩
    have hle := Finset.card_le_card hsub
    rw [hcard_pos, Nat.card_Icc] at hle
    have := (hpos_le sink).2
    omega
  have hsink_pos_all : ∀ u, totalOutdeg O u = 0 → posOf u = N := fun u hu => by
    rw [hsink_uniq u hu, hsink_pos]
  let Arc := {p : Grid k n × Fin n × Fin k // p.2.2 ∈ outIn O p.1 p.2.1}
  let pArc : Arc → ℕ := fun e => posOf e.1.1
  let qArc : Arc → ℕ := fun e => posOf (updateCoord e.1.1 e.1.2.1 e.1.2.2)
  have hord : ∀ e : Arc, pArc e < qArc e := fun e => by
    have hm := Finset.mem_filter.mp e.2
    exact hpos_lt _ _ (O.rank_mono _ _ _ (Finset.ne_of_mem_erase hm.1) hm.2)
  have hend : ∀ e : Arc, qArc e ≤ N := fun e => (hpos_le _).2
  have hlive : ∀ i, 1 ≤ i → i < N → (flowOut pArc i).Nonempty := by
    intro i hi1 hiN
    obtain ⟨u, hu⟩ := hpos_surj i hi1 hiN.le
    have hne : u ≠ sink := fun h => by rw [h, hsink_pos] at hu; omega
    have hdeg : totalOutdeg O u ≠ 0 := fun hz => hne (hsink_uniq u hz)
    have hex : ∃ j : Fin n, (outIn O u j).Nonempty := by
      by_contra hall; push Not at hall
      exact hdeg (Finset.sum_eq_zero fun j _ =>
        Finset.card_eq_zero.mpr (hall j))
    obtain ⟨j, a, ha⟩ := hex
    exact ⟨⟨(u, j, a), ha⟩, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hu⟩⟩
  obtain ⟨w, hw⟩ := exists_goodFlow pArc qArc N hord hend hlive (posOf v) (hpos_le v).1 (hpos_le v).2
  have hflow_card : ∀ u, (flowOut pArc (posOf u)).card = totalOutdeg O u := fun u => by
    unfold totalOutdeg outdegIn; rw [← Finset.card_sigma]
    refine Finset.card_bij (fun e _ => ⟨e.1.2.1, e.1.2.2⟩) ?_ ?_ ?_
    · intro e he
      have heu := hpos_inj (Finset.mem_filter.mp he).2
      exact Finset.mem_sigma.mpr ⟨Finset.mem_univ _, by rw [← heu]; exact e.2⟩
    · intro e₁ he₁ e₂ he₂ heq
      have h1 := hpos_inj (Finset.mem_filter.mp he₁).2
      have h2 := hpos_inj (Finset.mem_filter.mp he₂).2
      apply Subtype.ext; exact Prod.ext (h1.trans h2.symm)
        (Prod.ext (congrArg Sigma.fst heq) (by have := congrArg Sigma.snd heq; simpa using this))
    · intro p hp
      exact ⟨⟨(u, p.1, p.2), (Finset.mem_sigma.mp hp).2⟩,
        Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩, rfl⟩
  have hExp : expSteps O v = ∑ e : Arc, w (pArc e) := by
    let f : ℕ → ℝ := fun i =>
      if h : ∃ u, posOf u = i then expSteps O h.choose else 0
    have hf_eq : ∀ u, f (posOf u) = expSteps O u := fun u => by
      have h : ∃ u', posOf u' = posOf u := ⟨u, rfl⟩
      simp only [f, dif_pos h]; exact congrArg (expSteps O) (hpos_inj h.choose_spec)
    have hsink_f : f N = 0 := by
      rw [← hsink_pos, hf_eq, expSteps_eq_zero_of_outdeg_zero O hsink0]
    have hbell_f : ∀ i, ∑ e ∈ flowOut pArc i, (f i - f (qArc e) - 1) = 0 := by
      intro i
      by_cases hi : 1 ≤ i ∧ i < N
      · obtain ⟨u, hu⟩ := hpos_surj i hi.1 hi.2.le
        have hne : u ≠ sink := fun h => by rw [h, hsink_pos] at hu; omega
        have hdeg : totalOutdeg O u ≠ 0 := fun hz => hne (hsink_uniq u hz)
        have hcard : (flowOut pArc i).card = totalOutdeg O u := by rw [← hu]; exact hflow_card u
        have hsum_q : ∑ e ∈ flowOut pArc i, f (qArc e) =
            ∑ j : Fin n, ∑ a ∈ outIn O u j, expSteps O (updateCoord u j a) := by
          have hsig : ∑ j : Fin n, ∑ a ∈ outIn O u j, expSteps O (updateCoord u j a) =
              ∑ p ∈ (Finset.univ : Finset (Fin n)).sigma (fun j => outIn O u j),
                expSteps O (updateCoord u p.1 p.2) :=
            Finset.sum_sigma' Finset.univ (fun j => outIn O u j)
              (fun j a => expSteps O (updateCoord u j a))
          rw [hsig]
          refine Finset.sum_bij (fun e _ => ⟨e.1.2.1, e.1.2.2⟩) ?_ ?_ ?_ ?_
          · intro e he
            have heu := hpos_inj ((Finset.mem_filter.mp he).2.trans hu.symm)
            exact Finset.mem_sigma.mpr ⟨Finset.mem_univ _, by rw [← heu]; exact e.2⟩
          · intro e₁ he₁ e₂ he₂ heq
            have h1 := hpos_inj ((Finset.mem_filter.mp he₁).2.trans hu.symm)
            have h2 := hpos_inj ((Finset.mem_filter.mp he₂).2.trans hu.symm)
            apply Subtype.ext; exact Prod.ext (h1.trans h2.symm)
              (Prod.ext (congrArg Sigma.fst heq) (by have := congrArg Sigma.snd heq; simpa using this))
          · intro p hp
            exact ⟨⟨(u, p.1, p.2), (Finset.mem_sigma.mp hp).2⟩,
              Finset.mem_filter.mpr ⟨Finset.mem_univ _, hu⟩, rfl⟩
          · intro e he
            have heu := hpos_inj ((Finset.mem_filter.mp he).2.trans hu.symm)
            dsimp only [qArc]; rw [hf_eq, heu]
        have hb := expSteps_bellman O hdeg
        have hd_pos : (0 : ℝ) < (totalOutdeg O u : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero hdeg)
        have hmul : (totalOutdeg O u : ℝ) * expSteps O u =
            (totalOutdeg O u : ℝ) + ∑ j : Fin n, ∑ a ∈ outIn O u j, expSteps O (updateCoord u j a) := by
          rw [hb]; field_simp
        rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, Finset.sum_const, Finset.sum_const,
          nsmul_eq_mul, nsmul_eq_mul, hcard, mul_one, hsum_q, ← hu, hf_eq]
        linarith
      · refine Finset.sum_eq_zero fun e he => ?_
        have hp : posOf e.1.1 = i := (Finset.mem_filter.mp he).2
        have hb1 : 1 ≤ posOf e.1.1 := (hpos_le e.1.1).1
        have hb2 : posOf e.1.1 < N := lt_of_lt_of_le (hord e) (hend e)
        exact absurd ⟨by omega, by omega⟩ hi
    have := goodFlow_expected hw f hsink_f hbell_f
    rwa [hf_eq] at this
  have hExp_v : expSteps O v = ∑ u : Grid k n, (totalOutdeg O u : ℝ) * w (posOf u) := by
    rw [hExp]
    rw [← Finset.sum_fiberwise_of_maps_to (s := Finset.univ) (t := Finset.univ)
      (g := fun e : Arc => e.1.1) (fun _ _ => Finset.mem_univ _)]
    refine Finset.sum_congr rfl fun u _ => ?_
    have hconst : ∀ e ∈ Finset.univ.filter (fun e : Arc => e.1.1 = u),
        w (pArc e) = w (posOf u) := fun e he => by
      dsimp only [pArc]; rw [(Finset.mem_filter.mp he).2]
    rw [Finset.sum_congr rfl hconst, Finset.sum_const, nsmul_eq_mul]
    congr 1; exact_mod_cast (by
      rw [← hflow_card u]
      refine Finset.card_bij (fun e _ => e) ?_ ?_ ?_
      · intro e he; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _,
          congrArg posOf (Finset.mem_filter.mp he).2⟩
      · intro _ _ _ _ h; exact h
      · intro e he; exact ⟨e, Finset.mem_filter.mpr ⟨Finset.mem_univ _,
          hpos_inj (Finset.mem_filter.mp he).2⟩, rfl⟩)
  let x : ℕ → ℝ := fun i => w i / s
  have hx_nn : ∀ i, 0 ≤ x i := fun i => div_nonneg (hw.1 i) hs.le
  have hx_le : ∀ i, x i ≤ 1 / s := fun i => div_le_div_of_nonneg_right (hw.2.1 i) hs.le
  have hxN : x N = 1 / s := by dsimp only [x]; rw [hw.2.2.2.2.1]
  have hvs_ne : v ≠ sink := fun h => hvs (h ▸ hsink0)
  have hpos_v_lt : posOf v < N := by
    rw [← hsink_pos]; exact hpos_lt v sink (hmax_rank v hvs_ne)
  have hw_unreach : ∀ u, u ≠ v → O.rank u ≤ O.rank v → w (posOf u) = 0 := by
    intro u
    induction u using (measure O.rank).wf.induction with
    | h u ih =>
      intro huv hru
      have hus : u ≠ sink := fun h => by
        subst h; exact not_lt_of_ge hru (hmax_rank v hvs_ne)
      have hp_lt : posOf u < N := by rw [← hsink_pos]; exact hpos_lt u sink (hmax_rank u hus)
      refine goodFlow_zero_of_unreach hw hord (posOf u) (fun e he => ?_)
        (fun h => huv (hpos_inj h)) hp_lt (hlive (posOf u) (hpos_le u).1 hp_lt)
      have hdst : updateCoord e.1.1 e.1.2.1 e.1.2.2 = u := hpos_inj he
      have hm := Finset.mem_filter.mp e.2
      have hrm : O.rank e.1.1 < O.rank u := by
        have := O.rank_mono e.1.1 e.1.2.1 e.1.2.2 (Finset.ne_of_mem_erase hm.1) hm.2
        rwa [hdst] at this
      exact ih e.1.1 hrm (fun h => by subst h; exact not_lt_of_ge hru hrm) (hrm.le.trans hru)
  have hwv_eq : w (posOf v) = 1 / (totalOutdeg O v : ℝ) := by
    have hd_pos : (0 : ℝ) < (totalOutdeg O v : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero hvs)
    have hmul := goodFlow_source_eq hw hord hpos_v_lt
    rw [hflow_card v] at hmul
    exact eq_div_of_mul_eq hd_pos.ne' (by linarith)
  have hxv : x (posOf v) = 1 / ((totalOutdeg O v : ℝ) * s) := by
    dsimp only [x]; rw [hwv_eq]; field_simp
  -- Suffix entropy inequality using `hpair`
  have hmain_ent : c * expSteps O v + s * (slogSum x (posOf v) - Real.log (w (posOf v)) - slogSum x N) ≤
      s * ((∑ j ∈ Finset.range (N + 1), sweight x j *
          ((1 - smat x N j) * Real.log (1 - smat x N j) + smat x N j * Real.log (smat x N j))) +
        ∑ i ∈ Finset.range N, ((1 + x (i + 1)) * Real.log (1 + x (i + 1)) -
          x (i + 1) * Real.log (x (i + 1)))) := by
    have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
    have hratio : sK k / Real.log 2 = (Nat.clog 2 k : ℝ) / ((2 : ℝ) ^ Nat.clog 2 k - 1) := by
      dsimp only [sK]; field_simp
    have hfor_j : ∀ j ∈ Finset.range (N + 1),
        (c * ∑ e : Arc, w (pArc e) * smat x (pArc e) j) -
        (s * ∑ e : Arc, w (pArc e) * smat x (pArc e) j *
          Real.log ((w (pArc e) * smat x (pArc e) j) / (w (qArc e) * smat x (qArc e) j))) ≤
        fiberH (fun u : Grid k n => w (posOf u) * smat x (posOf u) j) := by
      intro j _
      let Wj : Grid k n → ℝ := fun u => w (posOf u) * smat x (posOf u) j
      have hWj_nn : ∀ u, 0 ≤ Wj u := fun u => mul_nonneg (hw.1 _) (smat_nonneg hx_nn _ _)
      have hedge : ∀ e : Arc,
          c * (w (pArc e) * smat x (pArc e) j) -
          s * (w (pArc e) * smat x (pArc e) j *
            Real.log ((w (pArc e) * smat x (pArc e) j) / (w (qArc e) * smat x (qArc e) j))) ≤
          (sK k / Real.log 2) * bh (w (pArc e) * smat x (pArc e) j) (w (qArc e) * smat x (qArc e) j) := by
        intro e
        by_cases ha : w (pArc e) * smat x (pArc e) j = 0
        · simp [ha, bh_zero_left]
        have hwp : w (pArc e) ≠ 0 := left_ne_zero_of_mul ha
        have hbp : smat x (pArc e) j ≠ 0 := right_ne_zero_of_mul ha
        have hbq := (smat_ratio hx_nn (pArc e) (qArc e) j (hord e).le hbp).1
        have hwq := goodFlow_reach hw e hwp
        exact hpair _ _
          (lt_of_le_of_ne (mul_nonneg (hw.1 _) (smat_nonneg hx_nn _ _)) (Ne.symm ha))
          (mul_pos (lt_of_le_of_ne (hw.1 _) hwq.symm)
            (lt_of_le_of_ne (smat_nonneg hx_nn _ _) hbq.symm))
      have hsum_e := Finset.sum_le_sum (s := Finset.univ) fun e _ => hedge e
      rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum] at hsum_e
      refine hsum_e.trans ?_
      have hfib_sum : ∑ e : Arc, bh (w (pArc e) * smat x (pArc e) j) (w (qArc e) * smat x (qArc e) j) ≤
          ((2 : ℝ) ^ Nat.clog 2 k - 1) / (Nat.clog 2 k : ℝ) * gridEdges k n Wj := by
        let z0 : Fin k := ⟨0, hk0⟩
        have hcoord : ∀ i : Fin n,
            ∑ e ∈ Finset.univ.filter (fun e : Arc => e.1.2.1 = i),
              bh (Wj e.1.1) (Wj (updateCoord e.1.1 i e.1.2.2)) =
            ∑ u : Grid k n, if u i = z0 then
              (1 / 2 : ℝ) * ∑ r : Fin k, ∑ t ∈ Finset.univ.erase r,
                bh (Wj (updateCoord u i r)) (Wj (updateCoord u i t)) else 0 := by
          intro i
          have h1 : ∑ e ∈ Finset.univ.filter (fun e : Arc => e.1.2.1 = i),
                bh (Wj e.1.1) (Wj (updateCoord e.1.1 i e.1.2.2)) =
              ∑ u : Grid k n, if u i = z0 then
                ∑ r : Fin k, ∑ a ∈ outIn O (updateCoord u i r) i,
                  bh (Wj (updateCoord u i r)) (Wj (updateCoord u i a)) else 0 := by
            rw [← Finset.sum_fiberwise_of_maps_to
              (s := Finset.univ.filter (fun e : Arc => e.1.2.1 = i))
              (t := Finset.univ.filter (fun u : Grid k n => u i = z0))
              (g := fun e : Arc => updateCoord e.1.1 i z0)
              (fun _ _ => Finset.mem_filter.mpr ⟨Finset.mem_univ _, by simp [updateCoord]⟩),
              Finset.sum_filter]
            refine Finset.sum_congr rfl fun u _ => ?_
            split_ifs with hu
            · have hsig : ∑ r : Fin k, ∑ a ∈ outIn O (updateCoord u i r) i,
                  bh (Wj (updateCoord u i r)) (Wj (updateCoord u i a)) =
                  ∑ p ∈ (Finset.univ : Finset (Fin k)).sigma (fun r => outIn O (updateCoord u i r) i),
                    bh (Wj (updateCoord u i p.1)) (Wj (updateCoord u i p.2)) :=
                Finset.sum_sigma' Finset.univ (fun r => outIn O (updateCoord u i r) i)
                  (fun r a => bh (Wj (updateCoord u i r)) (Wj (updateCoord u i a)))
              rw [hsig]
              refine Finset.sum_bij (fun e _ => ⟨e.1.1 i, e.1.2.2⟩) ?_ ?_ ?_ ?_
              · intro e he
                have hmem := Finset.mem_filter.mp he
                have h1' := (Finset.mem_filter.mp hmem.1).2
                have h2' := hmem.2
                have heu : updateCoord u i (e.1.1 i) = e.1.1 := by
                  funext j; by_cases hji : j = i
                  · subst hji; simp [updateCoord]
                  · have hfj := congrFun h2' j
                    simp only [updateCoord, Function.update_of_ne hji] at hfj ⊢
                    exact hfj.symm
                refine Finset.mem_sigma.mpr ⟨Finset.mem_univ _, ?_⟩
                rw [heu, ← h1']; exact e.2
              · intro e₁ he₁ e₂ he₂ heq
                have h1i := (Finset.mem_filter.mp (Finset.mem_filter.mp he₁).1).2
                have h2i := (Finset.mem_filter.mp (Finset.mem_filter.mp he₂).1).2
                have h1u := (Finset.mem_filter.mp he₁).2
                have h2u := (Finset.mem_filter.mp he₂).2
                have hv : e₁.1.1 = e₂.1.1 := by
                  funext j; by_cases hji : j = i
                  · subst hji; exact congrArg Sigma.fst heq
                  · have := congrFun (h1u.trans h2u.symm) j
                    simpa [updateCoord, hji] using this
                have ha : e₁.1.2.2 = e₂.1.2.2 := by
                  have := congrArg Sigma.snd heq; simpa using this
                apply Subtype.ext; exact Prod.ext hv (Prod.ext (h1i.trans h2i.symm) ha)
              · intro p hp
                have h2 := (Finset.mem_sigma.mp hp).2
                refine ⟨⟨(updateCoord u i p.1, i, p.2), h2⟩, ?_, ?_⟩
                · refine Finset.mem_filter.mpr ⟨Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩, ?_⟩
                  funext j; by_cases hji : j = i
                  · subst hji; simp [updateCoord, hu]
                  · simp [updateCoord, hji]
                · refine Sigma.ext (by simp [updateCoord]) ?_
                  exact heq_of_eq rfl
              · intro e he
                have h2' := (Finset.mem_filter.mp he).2
                have heu : updateCoord u i (e.1.1 i) = e.1.1 := by
                  funext j; by_cases hji : j = i
                  · subst hji; simp [updateCoord]
                  · have hfj := congrFun h2' j
                    simp only [updateCoord, Function.update_of_ne hji] at hfj ⊢
                    exact hfj.symm
                have heu2 : updateCoord e.1.1 i e.1.2.2 = updateCoord u i e.1.2.2 := by
                  rw [← heu]; simp [updateCoord, Function.update_idem]
                dsimp only; rw [heu2, heu]
            · rfl
          have h2 : ∀ u : Grid k n,
              ∑ r : Fin k, ∑ a ∈ outIn O (updateCoord u i r) i,
                bh (Wj (updateCoord u i r)) (Wj (updateCoord u i a)) =
              (1 / 2 : ℝ) * ∑ r : Fin k, ∑ t ∈ Finset.univ.erase r,
                bh (Wj (updateCoord u i r)) (Wj (updateCoord u i t)) := by
            intro u
            let f : Fin k → Fin k → ℝ := fun r t => bh (Wj (updateCoord u i r)) (Wj (updateCoord u i t))
            have hf_symm : ∀ r t, f r t = f t r := fun r t => bh_comm _ _
            have hA : ∑ r : Fin k, ∑ a ∈ outIn O (updateCoord u i r) i, f r a =
                ∑ r : Fin k, ∑ a ∈ Finset.univ.erase r,
                  if O.orient (updateCoord u i r) i a = true then f r a else 0 :=
              Finset.sum_congr rfl fun r _ => by
                unfold outIn; rw [Finset.sum_filter, show updateCoord u i r i = r by simp [updateCoord]]
            have htot : (∑ r : Fin k, ∑ a ∈ Finset.univ.erase r,
                  if O.orient (updateCoord u i r) i a = true then f r a else 0) +
                (∑ r : Fin k, ∑ a ∈ Finset.univ.erase r,
                  if O.orient (updateCoord u i a) i r = true then f r a else 0) =
                ∑ r : Fin k, ∑ a ∈ Finset.univ.erase r, f r a := by
              simp_rw [← Finset.sum_add_distrib]
              refine Finset.sum_congr rfl fun r _ => Finset.sum_congr rfl fun a ha => ?_
              have hne : a ≠ r := Finset.ne_of_mem_erase ha
              have hc := O.consistent (updateCoord u i r) i a (by simp [updateCoord, hne])
              have hup : updateCoord (updateCoord u i r) i a = updateCoord u i a := by
                funext j; by_cases hji : j = i
                · subst hji; simp [updateCoord]
                · simp [updateCoord, hji]
              rw [hup, show updateCoord u i r i = r by simp [updateCoord]] at hc
              rw [hc]; cases O.orient (updateCoord u i r) i a <;> simp
            have hswap : ∑ r : Fin k, ∑ a ∈ Finset.univ.erase r,
                  (if O.orient (updateCoord u i a) i r = true then f r a else 0) =
                ∑ r : Fin k, ∑ a ∈ Finset.univ.erase r,
                  (if O.orient (updateCoord u i r) i a = true then f r a else 0) := by
              let g : Fin k → Fin k → ℝ := fun r a =>
                if a ≠ r ∧ O.orient (updateCoord u i a) i r = true then f r a else 0
              have hl1 : ∀ r, ∑ a ∈ Finset.univ.erase r,
                  (if O.orient (updateCoord u i a) i r = true then f r a else 0) =
                  ∑ a : Fin k, g r a := fun r => by
                rw [← Finset.sum_subset (Finset.subset_univ _)]
                · exact Finset.sum_congr rfl fun a ha => by simp [g, Finset.ne_of_mem_erase ha]
                · intro a _ ha; have : a = r := by simpa using ha
                  subst this; simp [g]
              have hr1 : ∀ r, ∑ a ∈ Finset.univ.erase r,
                  (if O.orient (updateCoord u i r) i a = true then f r a else 0) =
                  ∑ a : Fin k, g a r := fun r => by
                rw [← Finset.sum_subset (Finset.subset_univ _)]
                · exact Finset.sum_congr rfl fun a ha => by
                    simp [g, (Finset.ne_of_mem_erase ha).symm, hf_symm]
                · intro a _ ha; have : a = r := by simpa using ha
                  subst this; simp [g]
              simp_rw [hl1, hr1]; exact Finset.sum_comm
            rw [hA]; linarith
          rw [h1]; exact Finset.sum_congr rfl fun u _ => by
            split_ifs with hu
            · exact h2 u
            · rfl
        have hsum_all : ∑ e : Arc, bh (Wj e.1.1) (Wj (updateCoord e.1.1 e.1.2.1 e.1.2.2)) =
            ∑ i : Fin n, ∑ e ∈ Finset.univ.filter (fun e : Arc => e.1.2.1 = i),
              bh (Wj e.1.1) (Wj (updateCoord e.1.1 i e.1.2.2)) := by
          rw [← Finset.sum_fiberwise_of_maps_to (s := Finset.univ) (t := Finset.univ)
            (g := fun e : Arc => e.1.2.1) (fun _ _ => Finset.mem_univ _)]
          refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun e he => ?_
          rw [(Finset.mem_filter.mp he).2]
        rw [hsum_all]
        simp_rw [hcoord]
        rw [gridEdges_eq_sum_coords k n hk0, Finset.mul_sum]
        refine Finset.sum_le_sum fun i _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_le_sum fun u _ => ?_
        split_ifs
        · exact kary_pairwise_entropy hk (fun r => Wj (updateCoord u i r)) (fun r => hWj_nn _)
        · simp
      have hmul := mul_le_mul_of_nonneg_left hfib_sum (div_nonneg (sK_pos hk).le hlog2.le)
      have hcancel : (sK k / Real.log 2) * (((2 : ℝ) ^ Nat.clog 2 k - 1) / (Nat.clog 2 k : ℝ) *
          gridEdges k n Wj) = gridEdges k n Wj := by
        have hm0 : (Nat.clog 2 k : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.clog_pos (by norm_num) (by omega)).ne'
        have hd0 : (2 : ℝ) ^ Nat.clog 2 k - 1 ≠ 0 := by
          have : (2 : ℕ) ≤ 2 ^ Nat.clog 2 k := by
            calc 2 = 2 ^ 1 := by norm_num
              _ ≤ 2 ^ Nat.clog 2 k := Nat.pow_le_pow_right (by norm_num) (Nat.clog_pos (by norm_num) (by omega))
          have : (2 : ℝ) ≤ (2 : ℝ) ^ Nat.clog 2 k := by exact_mod_cast this
          linarith
        rw [hratio]; field_simp [hm0, hd0]
      exact hmul.trans ((hcancel.le).trans (grid_entropy k n Wj hWj_nn))
    have hS := Finset.sum_le_sum fun j hj =>
      mul_le_mul_of_nonneg_left (hfor_j j hj) (sweight_nonneg hx_nn j)
    have hL1 : ∑ j ∈ Finset.range (N + 1), sweight x j * (c * ∑ e : Arc, w (pArc e) * smat x (pArc e) j) =
        c * expSteps O v := by
      rw [hExp]
      calc ∑ j ∈ Finset.range (N + 1), sweight x j * (c * ∑ e : Arc, w (pArc e) * smat x (pArc e) j)
          = c * ∑ j ∈ Finset.range (N + 1), ∑ e : Arc, sweight x j * (w (pArc e) * smat x (pArc e) j) := by
              rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun j _ => ?_
              rw [← mul_assoc, mul_comm (sweight x j) c, mul_assoc, Finset.mul_sum]
        _ = c * ∑ e : Arc, ∑ j ∈ Finset.range (N + 1), sweight x j * (w (pArc e) * smat x (pArc e) j) := by
              rw [Finset.sum_comm]
        _ = c * ∑ e : Arc, w (pArc e) := by
              congr 1; refine Finset.sum_congr rfl fun e _ => ?_
              calc ∑ j ∈ Finset.range (N + 1), sweight x j * (w (pArc e) * smat x (pArc e) j)
                  = w (pArc e) * ∑ j ∈ Finset.range (N + 1), sweight x j * smat x (pArc e) j := by
                      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
                _ = w (pArc e) := by rw [smat_row_ext hx_nn (lt_of_lt_of_le (hord e) (hend e)).le, mul_one]
    have hL2 : ∑ j ∈ Finset.range (N + 1), sweight x j *
          (s * ∑ e : Arc, w (pArc e) * smat x (pArc e) j *
            Real.log ((w (pArc e) * smat x (pArc e) j) / (w (qArc e) * smat x (qArc e) j))) =
        s * ((Real.log (w (posOf v)) - slogSum x (posOf v)) - (Real.log (w N) - slogSum x N)) := by
      rw [← hw.2.2.2.2.2 (fun i => Real.log (w i) - slogSum x i)]
      calc ∑ j ∈ Finset.range (N + 1), sweight x j *
              (s * ∑ e : Arc, w (pArc e) * smat x (pArc e) j *
                Real.log ((w (pArc e) * smat x (pArc e) j) / (w (qArc e) * smat x (qArc e) j)))
          = s * ∑ j ∈ Finset.range (N + 1), ∑ e : Arc, sweight x j *
              (w (pArc e) * smat x (pArc e) j *
                Real.log ((w (pArc e) * smat x (pArc e) j) / (w (qArc e) * smat x (qArc e) j))) := by
              rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun j _ => ?_
              rw [← mul_assoc, mul_comm (sweight x j) s, mul_assoc, Finset.mul_sum]
        _ = s * ∑ e : Arc, ∑ j ∈ Finset.range (N + 1), sweight x j *
              (w (pArc e) * smat x (pArc e) j *
                Real.log ((w (pArc e) * smat x (pArc e) j) / (w (qArc e) * smat x (qArc e) j))) := by
              rw [Finset.sum_comm]
        _ = s * ∑ e : Arc, w (pArc e) * ((Real.log (w (pArc e)) - slogSum x (pArc e)) -
              (Real.log (w (qArc e)) - slogSum x (qArc e))) := by
              congr 1; refine Finset.sum_congr rfl fun e _ => ?_
              by_cases hwp : w (pArc e) = 0
              · simp [hwp]
              have hwq := goodFlow_reach hw e hwp
              calc ∑ j ∈ Finset.range (N + 1), sweight x j *
                      (w (pArc e) * smat x (pArc e) j *
                        Real.log ((w (pArc e) * smat x (pArc e) j) / (w (qArc e) * smat x (qArc e) j)))
                  = w (pArc e) * ∑ j ∈ Finset.range (N + 1), sweight x j * smat x (pArc e) j *
                      Real.log ((w (pArc e) * smat x (pArc e) j) / (w (qArc e) * smat x (qArc e) j)) := by
                      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
                _ = w (pArc e) * ((Real.log (w (pArc e)) - slogSum x (pArc e)) -
                      (Real.log (w (qArc e)) - slogSum x (qArc e))) := by
                      congr 1
                      rw [smat_row_ext_mul hx_nn (lt_of_lt_of_le (hord e) (hend e)).le]
                      exact smat_edge_cost hx_nn (pArc e) (qArc e) (hord e).le _ _ hwp hwq
    have hR : ∑ j ∈ Finset.range (N + 1), sweight x j *
          fiberH (fun u : Grid k n => w (posOf u) * smat x (posOf u) j) =
        s * ((∑ j ∈ Finset.range (N + 1), sweight x j *
            ((1 - smat x N j) * Real.log (1 - smat x N j) + smat x N j * Real.log (smat x N j))) +
          ∑ i ∈ Finset.range N, ((1 + x (i + 1)) * Real.log (1 + x (i + 1)) -
            x (i + 1) * Real.log (x (i + 1)))) := by
      have hreidx : ∀ j, ∑ u : Grid k n, w (posOf u) * smat x (posOf u) j =
          ∑ i ∈ Finset.range N, w (i + 1) * smat x (i + 1) j := fun j => by
        refine Finset.sum_bij (fun u _ => posOf u - 1) ?_ ?_ ?_ ?_
        · intro u _; have := hpos_le u; exact Finset.mem_range.mpr (by omega)
        · intro u₁ _ u₂ _ h; have h1 := (hpos_le u₁).1; have h2 := (hpos_le u₂).1
          exact hpos_inj (by omega)
        · intro i hi; obtain ⟨u, hu⟩ := hpos_surj (i + 1) (by omega) (by have := Finset.mem_range.mp hi; omega)
          exact ⟨u, Finset.mem_univ _, by omega⟩
        · intro u _; rw [Nat.sub_add_cancel (hpos_le u).1]
      have hreidx2 : ∀ j, ∑ u : Grid k n,
            w (posOf u) * smat x (posOf u) j * Real.log (w (posOf u) * smat x (posOf u) j) =
          ∑ i ∈ Finset.range N,
            w (i + 1) * smat x (i + 1) j * Real.log (w (i + 1) * smat x (i + 1) j) := fun j => by
        refine Finset.sum_bij (fun u _ => posOf u - 1) ?_ ?_ ?_ ?_
        · intro u _; have := hpos_le u; exact Finset.mem_range.mpr (by omega)
        · intro u₁ _ u₂ _ h; have h1 := (hpos_le u₁).1; have h2 := (hpos_le u₂).1
          exact hpos_inj (by omega)
        · intro i hi; obtain ⟨u, hu⟩ := hpos_surj (i + 1) (by omega) (by have := Finset.mem_range.mp hi; omega)
          exact ⟨u, Finset.mem_univ _, by omega⟩
        · intro u _; rw [Nat.sub_add_cancel (hpos_le u).1]
      have hW_eq : ∀ j ∈ Finset.range (N + 1),
          ∑ i ∈ Finset.range N, w (i + 1) * smat x (i + 1) j = s * (1 - smat x N j) := by
        intro j hj
        have hsj := smat_partial_sum hx_nn N j
        rw [if_pos (Nat.le_of_lt_succ (Finset.mem_range.mp hj))] at hsj
        have : ∑ i ∈ Finset.range N, w (i + 1) * smat x (i + 1) j =
            s * ∑ i ∈ Finset.range N, x (i + 1) * smat x (i + 1) j := by
          rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_
          dsimp only [x]; field_simp
        rw [this]; nlinarith [hsj, hs]
      have hsplitR : ∀ j ∈ Finset.range (N + 1),
          sweight x j * fiberH (fun u : Grid k n => w (posOf u) * smat x (posOf u) j) =
          s * (sweight x j * ((1 - smat x N j) * Real.log (1 - smat x N j)) +
            ∑ i ∈ Finset.range N, sweight x j *
              (x (i + 1) * smat x (i + 1) j * (-Real.log (x (i + 1)) - Real.log (smat x (i + 1) j)))) := by
        intro j hj
        unfold fiberH
        rw [hreidx j, hreidx2 j, hW_eq j hj]
        have h1m : 0 ≤ 1 - smat x N j := by
          have := smat_le_inv_one_add hx_nn N j hNpos (Nat.le_of_lt_succ (Finset.mem_range.mp hj))
          have hpos : 1 ≤ 1 + x N := by linarith [hx_nn N]
          have : 1 / (1 + x N) ≤ 1 := by rw [div_le_one (by linarith)]; exact hpos
          linarith
        have hlog1 : s * (1 - smat x N j) * Real.log (s * (1 - smat x N j)) =
            s * (1 - smat x N j) * Real.log s + s * ((1 - smat x N j) * Real.log (1 - smat x N j)) := by
          rcases h1m.eq_or_lt with h0 | hp
          · rw [← h0]; simp
          · rw [Real.log_mul hs.ne' hp.ne']; ring
        have hlog2_eq : ∑ i ∈ Finset.range N,
              w (i + 1) * smat x (i + 1) j * Real.log (w (i + 1) * smat x (i + 1) j) =
            s * (1 - smat x N j) * Real.log s +
            s * ∑ i ∈ Finset.range N, x (i + 1) * smat x (i + 1) j *
              (Real.log (x (i + 1)) + Real.log (smat x (i + 1) j)) := by
          have hpt : ∀ i ∈ Finset.range N,
              w (i + 1) * smat x (i + 1) j * Real.log (w (i + 1) * smat x (i + 1) j) =
              w (i + 1) * smat x (i + 1) j * Real.log s +
              s * (x (i + 1) * smat x (i + 1) j *
                (Real.log (x (i + 1)) + Real.log (smat x (i + 1) j))) := by
            intro i _
            have hwi : w (i + 1) = s * x (i + 1) := by dsimp only [x]; field_simp
            by_cases hx0 : x (i + 1) = 0
            · simp [hwi, hx0]
            by_cases hb0 : smat x (i + 1) j = 0
            · simp [hb0]
            have hxp : 0 < x (i + 1) := lt_of_le_of_ne (hx_nn _) (Ne.symm hx0)
            have hbp : 0 < smat x (i + 1) j := lt_of_le_of_ne (smat_nonneg hx_nn _ _) (Ne.symm hb0)
            rw [hwi, show s * x (i + 1) * smat x (i + 1) j = s * (x (i + 1) * smat x (i + 1) j) by ring,
              Real.log_mul hs.ne' (mul_pos hxp hbp).ne',
              Real.log_mul hxp.ne' hbp.ne']
            ring
          rw [Finset.sum_congr rfl hpt, Finset.sum_add_distrib, ← Finset.sum_mul, hW_eq j hj,
            ← Finset.mul_sum]
        rw [hlog1, hlog2_eq]
        have hdiff : s * (1 - smat x N j) * Real.log s +
              s * ((1 - smat x N j) * Real.log (1 - smat x N j)) -
              (s * (1 - smat x N j) * Real.log s +
              s * ∑ i ∈ Finset.range N, x (i + 1) * smat x (i + 1) j *
                (Real.log (x (i + 1)) + Real.log (smat x (i + 1) j))) =
            s * ((1 - smat x N j) * Real.log (1 - smat x N j) +
              ∑ i ∈ Finset.range N, x (i + 1) * smat x (i + 1) j *
                (-Real.log (x (i + 1)) - Real.log (smat x (i + 1) j))) := by
          have hneg : ∑ i ∈ Finset.range N,
                x (i + 1) * smat x (i + 1) j * (Real.log (x (i + 1)) + Real.log (smat x (i + 1) j)) =
              -(∑ i ∈ Finset.range N, x (i + 1) * smat x (i + 1) j *
                (-Real.log (x (i + 1)) - Real.log (smat x (i + 1) j))) := by
            rw [← Finset.sum_neg_distrib]
            exact Finset.sum_congr rfl fun i _ => by ring
          rw [hneg]; ring
        rw [hdiff]
        rw [mul_left_comm (sweight x j) s, mul_add, Finset.mul_sum]
      rw [Finset.sum_congr rfl hsplitR, ← Finset.mul_sum]
      congr 1
      rw [Finset.sum_add_distrib, Finset.sum_comm]
      have hmid : ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range (N + 1),
            sweight x j * (x (i + 1) * smat x (i + 1) j *
              (-Real.log (x (i + 1)) - Real.log (smat x (i + 1) j))) =
          ∑ i ∈ Finset.range N, x (i + 1) * (-Real.log (x (i + 1)) + sent x (i + 1)) := by
        refine Finset.sum_congr rfl fun i hi => ?_
        have hiN : i + 1 ≤ N := Finset.mem_range.mp hi
        have h1 : ∑ j ∈ Finset.range (N + 1),
              sweight x j * (x (i + 1) * smat x (i + 1) j * (-Real.log (x (i + 1)))) =
            x (i + 1) * (-Real.log (x (i + 1))) := by
          calc _ = x (i + 1) * (-Real.log (x (i + 1))) *
                ∑ j ∈ Finset.range (N + 1), sweight x j * smat x (i + 1) j := by
                rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
            _ = _ := by rw [smat_row_ext hx_nn hiN, mul_one]
        have h2 : ∑ j ∈ Finset.range (N + 1),
              sweight x j * (x (i + 1) * smat x (i + 1) j * (-Real.log (smat x (i + 1) j))) =
            x (i + 1) * sent x (i + 1) := by
          calc _ = x (i + 1) *
                ∑ j ∈ Finset.range (N + 1),
                  sweight x j * smat x (i + 1) j * (-Real.log (smat x (i + 1) j)) := by
                rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
            _ = x (i + 1) * sent x (i + 1) := by
                congr 1; exact smat_row_ext_mul hx_nn hiN (fun j => -Real.log (smat x (i + 1) j))
        have hsp : ∀ j, sweight x j * (x (i + 1) * smat x (i + 1) j *
              (-Real.log (x (i + 1)) - Real.log (smat x (i + 1) j))) =
            sweight x j * (x (i + 1) * smat x (i + 1) j * (-Real.log (x (i + 1)))) +
            sweight x j * (x (i + 1) * smat x (i + 1) j * (-Real.log (smat x (i + 1) j))) :=
          fun j => by ring
        simp_rw [hsp, Finset.sum_add_distrib, h1, h2]; ring
      rw [hmid]
      have hsent : ∑ i ∈ Finset.range N, x (i + 1) * (-Real.log (x (i + 1)) + sent x (i + 1)) =
          (∑ i ∈ Finset.range N, ((1 + x (i + 1)) * Real.log (1 + x (i + 1)) -
            x (i + 1) * Real.log (x (i + 1)))) - sent x N := by
        have hsp : ∀ i, x (i + 1) * (-Real.log (x (i + 1)) + sent x (i + 1)) =
            -(x (i + 1) * Real.log (x (i + 1))) + x (i + 1) * sent x (i + 1) := fun i => by ring
        simp_rw [hsp, Finset.sum_add_distrib, sum_mul_sent hx_nn N]
        have hneg : ∑ i ∈ Finset.range N, -(x (i + 1) * Real.log (x (i + 1))) =
            -(∑ i ∈ Finset.range N, x (i + 1) * Real.log (x (i + 1))) :=
          Finset.sum_neg_distrib (fun i => x (i + 1) * Real.log (x (i + 1)))
        rw [hneg, Finset.sum_sub_distrib]; ring
      rw [hsent]
      have hsentN : sent x N = -(∑ j ∈ Finset.range (N + 1),
          sweight x j * (smat x N j * Real.log (smat x N j))) := by
        unfold sent
        rw [← Finset.sum_neg_distrib]
        exact Finset.sum_congr rfl fun j _ => by ring
      rw [hsentN, sub_neg_eq_add]
      have hcomb : (∑ j ∈ Finset.range (N + 1), sweight x j * ((1 - smat x N j) * Real.log (1 - smat x N j))) +
          (∑ j ∈ Finset.range (N + 1), sweight x j * (smat x N j * Real.log (smat x N j))) =
          ∑ j ∈ Finset.range (N + 1), sweight x j *
            ((1 - smat x N j) * Real.log (1 - smat x N j) + smat x N j * Real.log (smat x N j)) := by
        rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun j _ => by ring
      linarith [hcomb]
    simp only [mul_sub, Finset.sum_sub_distrib] at hS
    rw [hL1, hL2, hR] at hS
    have hlogN : Real.log (w N) = 0 := by rw [hw.2.2.2.2.1, Real.log_one]
    rw [hlogN] at hS
    linarith [hS]
  have hcancel := end_entropy_cancel hx_nn N hNpos (by rw [hxN]; positivity)
  have hopen : Real.log (1 + x N) + Real.log (((totalOutdeg O v : ℝ) * s + 1) / (s + 1)) ≤
      slogSum x (posOf v) - Real.log (w (posOf v)) := by
    have hp1 : Real.log (1 + x (posOf v)) ≤ slogSum x (posOf v) := by
      cases hp : posOf v with
      | zero => exact absurd hp (by have := (hpos_le v).1; omega)
      | succ r =>
        unfold slogSum; rw [Finset.sum_range_succ]
        exact le_add_of_nonneg_left (Finset.sum_nonneg fun i _ =>
          Real.log_nonneg (by linarith [hx_nn (i + 1)]))
    have hd_pos : (0 : ℝ) < (totalOutdeg O v : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero hvs)
    have hlog_eq : Real.log (1 + x N) + Real.log (((totalOutdeg O v : ℝ) * s + 1) / (s + 1)) =
        Real.log (1 + x (posOf v)) - Real.log (w (posOf v)) := by
      have hp1 : 0 < 1 + x N := by linarith [hx_nn N]
      have hp2 : 0 < ((totalOutdeg O v : ℝ) * s + 1) / (s + 1) := by positivity
      have hp3 : 0 < 1 + x (posOf v) := by linarith [hx_nn (posOf v)]
      have hp4 : 0 < w (posOf v) := by rw [hwv_eq]; positivity
      rw [← Real.log_mul hp1.ne' hp2.ne', ← Real.log_div hp3.ne' hp4.ne']
      congr 1; rw [hxN, hxv, hwv_eq]; field_simp
    linarith
  have hred_range : c * expSteps O v +
      s * Real.log (((totalOutdeg O v : ℝ) * s + 1) / (s + 1)) ≤
      s * ∑ i ∈ Finset.range (N - 1),
        ((2 + x (i + 1)) * Real.log (1 + x (i + 1)) - x (i + 1) * Real.log (x (i + 1))) := by
    have hsp_add : (∑ i ∈ Finset.range N, ((1 + x (i + 1)) * Real.log (1 + x (i + 1)) -
          x (i + 1) * Real.log (x (i + 1)))) + slogSum x N =
        ∑ i ∈ Finset.range N, ((2 + x (i + 1)) * Real.log (1 + x (i + 1)) -
          x (i + 1) * Real.log (x (i + 1))) := by
      unfold slogSum; rw [← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    have hsplitN : ∑ i ∈ Finset.range N, ((2 + x (i + 1)) * Real.log (1 + x (i + 1)) -
          x (i + 1) * Real.log (x (i + 1))) =
        (∑ i ∈ Finset.range (N - 1), ((2 + x (i + 1)) * Real.log (1 + x (i + 1)) -
          x (i + 1) * Real.log (x (i + 1)))) +
        (((1 + x N) * Real.log (1 + x N) - x N * Real.log (x N)) + Real.log (1 + x N)) := by
      cases hN : N with
      | zero => omega
      | succ r => simp only [Nat.succ_sub_one, Finset.sum_range_succ]; ring
    nlinarith [hmain_ent, hsp_add, hsplitN, hcancel, hopen, hs]
  have hsum_range_eq : ∀ g : ℕ → ℝ,
      ∑ i ∈ Finset.range (N - 1), g (i + 1) =
      ∑ u ∈ Finset.univ.filter (fun u => totalOutdeg O u ≠ 0), g (posOf u) := by
    intro g; symm
    refine Finset.sum_bij (fun u _ => posOf u - 1) ?_ ?_ ?_ ?_
    · intro u hu
      have hne : u ≠ sink := fun h => (Finset.mem_filter.mp hu).2 (h ▸ hsink0)
      have hp := hpos_le u
      have hns : posOf u ≠ N := fun h => hne (hpos_inj (h.trans hsink_pos.symm))
      exact Finset.mem_range.mpr (by omega)
    · intro u₁ _ u₂ _ h; have h1 := (hpos_le u₁).1; have h2 := (hpos_le u₂).1
      exact hpos_inj (by omega)
    · intro i hi
      obtain ⟨u, hu⟩ := hpos_surj (i + 1) (by omega) (by have := Finset.mem_range.mp hi; omega)
      have hne : totalOutdeg O u ≠ 0 := fun hz => by
        have := hsink_pos_all u hz; rw [hu] at this; have := Finset.mem_range.mp hi; omega
      exact ⟨u, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hne⟩, by omega⟩
    · intro u _; rw [Nat.sub_add_cancel (hpos_le u).1]
  refine ⟨posOf, x, hpos_le, hpos_inj, hpos_surj, hpos_lt, hsink_pos_all,
    fun i => ⟨hx_nn i, hx_le i⟩, hxv,
    fun u huv hru => by dsimp only [x]; rw [hw_unreach u huv hru, zero_div], ?_, ?_⟩
  · rw [hExp_v]
    have : ∑ u : Grid k n, (totalOutdeg O u : ℝ) * w (posOf u) =
        ∑ u ∈ Finset.univ.filter (fun u => totalOutdeg O u ≠ 0), (totalOutdeg O u : ℝ) * w (posOf u) := by
      symm; refine Finset.sum_subset (Finset.filter_subset _ _) fun u _ hu => ?_
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, not_not] at hu
      simp [hu]
    rw [this, Finset.mul_sum]
    refine Finset.sum_congr rfl fun u _ => by dsimp only [x]; field_simp
  · rwa [hsum_range_eq (fun i => (2 + x i) * Real.log (1 + x i) - x i * Real.log (x i))] at hred_range

/-- General `GridAUSO` upper bound via suffix flow + `grid_entropy` + `GL(m, ZMod 2)`
pairwise entropy: for every `k ≥ 2`, `n ≥ 1`, `O : GridAUSO k n`, and `v : Grid k n`,
`expSteps O v ≤ exp 2 * (k - 1) * (sK k + 1) * n * (B_K k)^n`. -/
theorem entropy_bound {k n : ℕ} (hk : 2 ≤ k) (hn : 1 ≤ n) (O : GridAUSO k n) (v : Grid k n) :
    expSteps O v ≤ Real.exp 2 * ((k : ℝ) - 1) * (sK k + 1) * (n : ℝ) * (B_K k) ^ n := by
  have hk0 : 0 < k := by omega
  let s := sK k
  let c := cK k
  have hs_pos : 0 < s := sK_pos hk
  have hk1_pos : (0 : ℝ) < (k : ℝ) - 1 := by
    have : (2 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
    linarith
  have hn_pos : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr hn
  by_cases hvs : totalOutdeg O v = 0
  · rw [expSteps_eq_zero_of_outdeg_zero O hvs]
    have : 0 ≤ B_K k := Finset.sum_nonneg fun d _ => by positivity
    positivity
  have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hpair : ∀ a b : ℝ, 0 < a → 0 < b →
      c * a - s * (a * Real.log (a / b)) ≤ (sK k / Real.log 2) * bh a b := by
    intro a b ha hb
    have hbt := bh_edge_tangent zero_lt_one ha hb
    simp only [bh, one_add_one_eq_two, Real.log_one, mul_zero, sub_zero, one_mul] at hbt
    rw [show (1 : ℝ) + 1 / 1 = 2 by norm_num] at hbt
    have hmul := mul_le_mul_of_nonneg_left hbt (div_nonneg hs_pos.le hlog2.le)
    have hL : (s / Real.log 2) * (2 * Real.log 2 * a - Real.log 2 * (a * Real.log (a / b))) =
        c * a - s * (a * Real.log (a / b)) := by
      dsimp only [c, cK, s]; field_simp
    rwa [hL] at hmul
  obtain ⟨posOf, x, _, _, _, _, _, hx_bnd, _, _, hExp_x, hred⟩ :=
    grid_suffix_entropy hk O v hvs hs_pos hpair
  have hopen_nn : 0 ≤ Real.log (((totalOutdeg O v : ℝ) * s + 1) / (s + 1)) := by
    refine Real.log_nonneg ?_
    rw [one_le_div (by linarith)]
    have : (1 : ℝ) ≤ (totalOutdeg O v : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero hvs
    nlinarith
  have hred' : c * expSteps O v ≤ s * ∑ u ∈ Finset.univ.filter (fun u => totalOutdeg O u ≠ 0),
      ((2 + x (posOf u)) * Real.log (1 + x (posOf u)) - x (posOf u) * Real.log (x (posOf u))) := by
    nlinarith [hred, hopen_nn, hs_pos]
  let θ : ℝ := 1 / (((k : ℝ) - 1) * (n : ℝ))
  have hθ_pos : 0 < θ := by unfold θ; positivity
  let S := Finset.univ.filter (fun u : Grid k n => totalOutdeg O u ≠ 0)
  have hshift : θ * expSteps O v ≤ s * ∑ u ∈ S,
      ((2 + x (posOf u)) * Real.log (1 + x (posOf u)) - x (posOf u) * Real.log (x (posOf u)) -
        (c - θ) * (totalOutdeg O u : ℝ) * x (posOf u)) := by
    rw [Finset.sum_sub_distrib]
    have : ∑ u ∈ S, (c - θ) * (totalOutdeg O u : ℝ) * x (posOf u) =
        (c - θ) * (expSteps O v / s) := by
      rw [hExp_x, mul_div_cancel_left₀ _ hs_pos.ne', Finset.mul_sum]
      exact Finset.sum_congr rfl fun u _ => by ring
    rw [this]
    have : s * ((c - θ) * (expSteps O v / s)) = (c - θ) * expSteps O v := by field_simp
    linarith
  have hbound : ∑ u ∈ S,
        ((2 + x (posOf u)) * Real.log (1 + x (posOf u)) - x (posOf u) * Real.log (x (posOf u)) -
          (c - θ) * (totalOutdeg O u : ℝ) * x (posOf u)) ≤
      Real.exp 1 * (1 + 1 / s) * ∑ u : Grid k n, (Real.exp (θ - c)) ^ totalOutdeg O u := by
    calc ∑ u ∈ S, _
        ≤ ∑ u ∈ S, Real.exp 1 * (1 + 1 / s) * (Real.exp (θ - c)) ^ totalOutdeg O u := by
            refine Finset.sum_le_sum fun u _ => ?_
            have he := entropy_term_le_exp (hx_bnd (posOf u)).1 (hx_bnd (posOf u)).2
              (by positivity : 0 ≤ 1 / s) (A := (c - θ) * (totalOutdeg O u : ℝ))
            have hpow : Real.exp (-((c - θ) * (totalOutdeg O u : ℝ))) =
                (Real.exp (θ - c)) ^ totalOutdeg O u := by
              rw [← Real.exp_nat_mul]; congr 1; ring
            rwa [hpow] at he
      _ = Real.exp 1 * (1 + 1 / s) * ∑ u ∈ S, (Real.exp (θ - c)) ^ totalOutdeg O u :=
            (Finset.mul_sum _ _ _).symm
      _ ≤ Real.exp 1 * (1 + 1 / s) * ∑ u : Grid k n, (Real.exp (θ - c)) ^ totalOutdeg O u :=
            mul_le_mul_of_nonneg_left
              (Finset.sum_le_univ_sum_of_nonneg fun _ => by positivity) (by positivity)
  have hgen : ∑ u : Grid k n, (Real.exp (θ - c)) ^ totalOutdeg O u =
      (∑ d ∈ Finset.range k, (Real.exp (θ - c)) ^ d) ^ n := by
    have hg := degree_genfun hk0 O (fun _ : Fin n => Real.exp (θ - c))
    rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin] at hg
    rw [← hg]
    exact Finset.sum_congr rfl fun u _ => by rw [Finset.prod_pow_eq_pow_sum]; rfl
  have hbase_le : ∑ d ∈ Finset.range k, (Real.exp (θ - c)) ^ d ≤ Real.exp (1 / (n : ℝ)) * B_K k := by
    rw [B_K, Finset.mul_sum]
    refine Finset.sum_le_sum fun d hd => ?_
    have hd_le : (d : ℝ) ≤ (k : ℝ) - 1 := by
      have : d ≤ k - 1 := by have := Finset.mem_range.mp hd; omega
      have hcast : ((k - 1 : ℕ) : ℝ) = (k : ℝ) - 1 := by
        rw [Nat.cast_sub (by omega : 1 ≤ k), Nat.cast_one]
      rw [← hcast]; exact_mod_cast this
    have he : (Real.exp (θ - c)) ^ d = Real.exp (θ * (d : ℝ)) * (Real.exp (-c)) ^ d := by
      rw [← Real.exp_nat_mul, ← Real.exp_nat_mul, ← Real.exp_add]; congr 1; ring
    rw [he]
    refine mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr ?_) (by positivity)
    have : θ * (d : ℝ) ≤ θ * ((k : ℝ) - 1) := mul_le_mul_of_nonneg_left hd_le hθ_pos.le
    have : θ * ((k : ℝ) - 1) = 1 / (n : ℝ) := by dsimp only [θ]; field_simp
    linarith
  have hpow_le : (∑ d ∈ Finset.range k, (Real.exp (θ - c)) ^ d) ^ n ≤ Real.exp 1 * (B_K k) ^ n := by
    calc (∑ d ∈ Finset.range k, (Real.exp (θ - c)) ^ d) ^ n
        ≤ (Real.exp (1 / (n : ℝ)) * B_K k) ^ n :=
            pow_le_pow_left₀ (Finset.sum_nonneg fun _ _ => by positivity) hbase_le n
      _ = Real.exp 1 * (B_K k) ^ n := by
            rw [mul_pow, ← Real.exp_nat_mul, mul_one_div_cancel hn_pos.ne']
  have hθ_ineq := hshift.trans (mul_le_mul_of_nonneg_left hbound hs_pos.le)
  rw [hgen] at hθ_ineq
  have hfinal := hθ_ineq.trans (mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left hpow_le (by positivity)) hs_pos.le)
  have hdiv : expSteps O v ≤
      (s * (Real.exp 1 * (1 + 1 / s) * (Real.exp 1 * B_K k ^ n))) / θ := by
    rw [le_div_iff₀ hθ_pos]; linarith [hfinal]
  refine hdiv.trans_eq ?_
  have hs1 : s * (1 + 1 / s) = s + 1 := by field_simp
  have he2 : Real.exp 1 * Real.exp 1 = Real.exp 2 := by rw [← Real.exp_add]; norm_num
  dsimp only [θ]; field_simp [hs_pos.ne', hk1_pos.ne', hn_pos.ne']
  have hsq : Real.exp 1 ^ 2 = Real.exp 2 := by rw [sq, he2]
  rw [hsq]; dsimp only [s]; ring

/-! ### Exact reduction of `Bio.RandomEdgeAUSO.AUSO n` to `GridAUSO 2 n` -/

private def boolToFin2 : Bool ≃ Fin 2 where
  toFun b := if b then 1 else 0
  invFun a := a.val == 1
  left_inv b := by cases b <;> rfl
  right_inv a := by fin_cases a <;> rfl

def toGrid {n : ℕ} (v : Bio.RandomEdgeAUSO.Cube n) : Grid 2 n :=
  fun i => boolToFin2 (v i)

def ofGrid {n : ℕ} (v : Grid 2 n) : Bio.RandomEdgeAUSO.Cube n :=
  fun i => boolToFin2.symm (v i)

private lemma toGrid_flipAt {n : ℕ} (v : Bio.RandomEdgeAUSO.Cube n) (i : Fin n) (a : Fin 2)
    (ha : a ≠ boolToFin2 (v i)) :
    updateCoord (toGrid v) i a = toGrid (Bio.RandomEdgeAUSO.flipAt v i) := by
  funext j
  by_cases hj : j = i
  · subst hj
    simp only [updateCoord, Function.update_self, toGrid, Bio.RandomEdgeAUSO.flipAt]
    cases hv : v j <;> fin_cases a <;> simp [boolToFin2, hv] at ha ⊢
  · simp [updateCoord, toGrid, Bio.RandomEdgeAUSO.flipAt, hj]

def ofBinaryAUSO {n : ℕ} (O : Bio.RandomEdgeAUSO.AUSO n) : GridAUSO 2 n where
  orient v i a := if a = v i then false else O.orient (ofGrid v) i
  consistent v i a hne := by
    have hv : ofGrid (updateCoord v i a) = Bio.RandomEdgeAUSO.flipAt (ofGrid v) i := by
      funext j; by_cases hj : j = i
      · subst hj
        simp only [ofGrid, updateCoord, Function.update_self, Bio.RandomEdgeAUSO.flipAt]
        generalize hb : v j = b
        fin_cases a <;> fin_cases b <;> simp_all [boolToFin2]
      · simp [ofGrid, updateCoord, Bio.RandomEdgeAUSO.flipAt, hj]
    have h1 : v i ≠ updateCoord v i a i := by simp [updateCoord, hne.symm]
    rw [if_neg h1, if_neg hne, hv, O.consistent]
  rank v := O.rank (ofGrid v)
  rank_lt v := O.rank_lt (ofGrid v)
  rank_mono v i a hne ht := by
    rw [if_neg hne] at ht
    have hv : ofGrid (updateCoord v i a) = Bio.RandomEdgeAUSO.flipAt (ofGrid v) i := by
      funext j; by_cases hj : j = i
      · subst hj
        simp only [ofGrid, updateCoord, Function.update_self, Bio.RandomEdgeAUSO.flipAt]
        generalize hb : v j = b
        fin_cases a <;> fin_cases b <;> simp_all [boolToFin2]
      · simp [ofGrid, updateCoord, Bio.RandomEdgeAUSO.flipAt, hj]
    rw [hv]; exact O.rank_mono (ofGrid v) i ht
  subgrid_unique_sink T hT := by
    let p : Fin n → Option Bool := fun i =>
      if (0 : Fin 2) ∈ T i ∧ (1 : Fin 2) ∈ T i then none
      else if (0 : Fin 2) ∈ T i then some false else some true
    obtain ⟨w, hw, huniq⟩ := O.face_unique_sink p
    have hof : ∀ v : Grid 2 n, IsGridSinkIn (fun v i a => if a = v i then false else O.orient (ofGrid v) i) T v ↔
        Bio.RandomEdgeAUSO.IsSinkIn O.orient p (ofGrid v) := by
      intro v
      constructor
      · intro hv
        refine ⟨?_, ?_⟩
        · intro i b hp
          by_cases h0 : (0 : Fin 2) ∈ T i <;> by_cases h1 : (1 : Fin 2) ∈ T i <;>
            simp only [p, h0, h1, and_self, and_false, false_and, ↓reduceIte,
              Option.some.injEq, reduceCtorEq] at hp
          · subst hp
            have hmem := hv.1 i
            by_cases hvi : v i = 0
            · simp [ofGrid, hvi, boolToFin2]
            · have hv1 : v i = 1 := by generalize hc : v i = c at hvi ⊢; fin_cases c <;> simp_all
              exact (h1 (hv1 ▸ hmem)).elim
          · subst hp
            have hmem := hv.1 i
            by_cases hvi : v i = 1
            · simp [ofGrid, hvi, boolToFin2]
            · have hv0 : v i = 0 := by generalize hc : v i = c at hvi ⊢; fin_cases c <;> simp_all
              exact (h0 (hv0 ▸ hmem)).elim
          · obtain ⟨a, ha⟩ := hT i; fin_cases a <;> contradiction
        · intro i hp
          by_cases h0 : (0 : Fin 2) ∈ T i <;> by_cases h1 : (1 : Fin 2) ∈ T i <;>
            simp only [p, h0, h1, and_self, and_false, false_and, ↓reduceIte, reduceCtorEq] at hp
          by_cases hvi : v i = 0
          · have hne1 : (1 : Fin 2) ≠ v i := by rw [hvi]; decide
            have := hv.2 i 1 h1 hne1
            change (if (1 : Fin 2) = v i then false else O.orient (ofGrid v) i) = false at this
            rwa [if_neg hne1] at this
          · have hv1 : v i = 1 := by generalize hc : v i = c at hvi ⊢; fin_cases c <;> simp_all
            have hne0 : (0 : Fin 2) ≠ v i := by rw [hv1]; decide
            have := hv.2 i 0 h0 hne0
            change (if (0 : Fin 2) = v i then false else O.orient (ofGrid v) i) = false at this
            rwa [if_neg hne0] at this
      · intro hv
        refine ⟨?_, ?_⟩
        · intro i
          by_cases h0 : (0 : Fin 2) ∈ T i <;> by_cases h1 : (1 : Fin 2) ∈ T i
          · by_cases hvi : v i = 0
            · rwa [hvi]
            · have hv1 : v i = 1 := by generalize hc : v i = c at hvi ⊢; fin_cases c <;> simp_all
              rwa [hv1]
          · have hf := hv.1 i false (by simp [p, h0, h1])
            have hv0 : v i = 0 := by
              by_contra hvi
              have hv1 : v i = 1 := by generalize hc : v i = c at hvi ⊢; fin_cases c <;> simp_all
              simp [ofGrid, hv1, boolToFin2] at hf
            rwa [hv0]
          · have ht := hv.1 i true (by simp [p, h0, h1])
            have hv1 : v i = 1 := by
              by_contra hvi
              have hv0 : v i = 0 := by generalize hc : v i = c at hvi ⊢; fin_cases c <;> simp_all
              simp [ofGrid, hv0, boolToFin2] at ht
            rwa [hv1]
          · obtain ⟨a, ha⟩ := hT i; fin_cases a <;> contradiction
        · intro i a ha hne
          change (if a = v i then false else O.orient (ofGrid v) i) = false
          rw [if_neg hne]
          have hboth : (0 : Fin 2) ∈ T i ∧ (1 : Fin 2) ∈ T i := by
            have hvi : v i ∈ T i := by
              by_cases h0 : (0 : Fin 2) ∈ T i <;> by_cases h1 : (1 : Fin 2) ∈ T i
              · by_cases h' : v i = 0
                · rwa [h']
                · have hv1 : v i = 1 := by generalize hc : v i = c at h' ⊢; fin_cases c <;> simp_all
                  rwa [hv1]
              · have hf := hv.1 i false (by simp [p, h0, h1])
                have hv0 : v i = 0 := by
                  by_contra h'
                  have hv1 : v i = 1 := by generalize hc : v i = c at h' ⊢; fin_cases c <;> simp_all
                  simp [ofGrid, hv1, boolToFin2] at hf
                rwa [hv0]
              · have ht := hv.1 i true (by simp [p, h0, h1])
                have hv1 : v i = 1 := by
                  by_contra h'
                  have hv0 : v i = 0 := by generalize hc : v i = c at h' ⊢; fin_cases c <;> simp_all
                  simp [ofGrid, hv0, boolToFin2] at ht
                rwa [hv1]
              · fin_cases a <;> contradiction
            by_cases ha0 : a = 0
            · have hv1 : v i = 1 := by generalize hc : v i = c at hne ⊢; fin_cases c <;> simp_all
              exact ⟨ha0 ▸ ha, hv1 ▸ hvi⟩
            · have ha1 : a = 1 := by fin_cases a <;> simp_all
              have hv0 : v i = 0 := by generalize hc : v i = c at hne ⊢; fin_cases c <;> simp_all
              exact ⟨hv0 ▸ hvi, ha1 ▸ ha⟩
          exact hv.2 i (by simp [p, hboth])
    have hw' : Bio.RandomEdgeAUSO.IsSinkIn O.orient p (ofGrid (toGrid w)) := by
      have : ofGrid (toGrid w) = w := by funext i; simp [ofGrid, toGrid]
      rwa [this]
    refine ⟨toGrid w, (hof (toGrid w)).mpr hw', fun u hu => ?_⟩
    have heq := huniq (ofGrid u) ((hof u).mp hu)
    funext i; have := congrFun heq i
    dsimp only [toGrid, ofGrid] at this ⊢
    simpa using congrArg boolToFin2 this

lemma expAux_ofBinaryAUSO {n : ℕ} (O : Bio.RandomEdgeAUSO.AUSO n) :
    ∀ t v, expAux (ofBinaryAUSO O) t (toGrid v) = Bio.RandomEdgeAUSO.expAux O t v
  | 0, _ => rfl
  | t + 1, v => by
    have hcard_i : ∀ i : Fin n,
        (outIn (ofBinaryAUSO O) (toGrid v) i).card = if O.orient v i = true then 1 else 0 := by
      intro i
      have hof : ofGrid (toGrid v) = v := by funext j; simp [ofGrid, toGrid]
      cases h : O.orient v i
      · simp only [Bool.false_eq_true, if_false, Finset.card_eq_zero, Finset.eq_empty_iff_forall_notMem]
        intro a ha
        have hm := Finset.mem_filter.mp ha
        have hne : a ≠ toGrid v i := Finset.ne_of_mem_erase hm.1
        have ht := hm.2
        simp only [ofBinaryAUSO, if_neg hne, hof, h] at ht
        cases ht
      · simp only [if_true]
        let a0 : Fin 2 := boolToFin2 (!(v i))
        have hne0 : a0 ≠ toGrid v i := by
          dsimp only [a0, toGrid]; cases v i <;> decide
        have hset : outIn (ofBinaryAUSO O) (toGrid v) i = {a0} := by
          ext a; simp only [outIn, Finset.mem_filter, Finset.mem_erase, Finset.mem_univ, and_true,
            Finset.mem_singleton]
          constructor
          · rintro ⟨hne, _⟩
            dsimp only [a0, toGrid] at hne ⊢
            cases hv : v i <;> fin_cases a <;> simp [hv, boolToFin2] at hne ⊢
          · rintro rfl
            exact ⟨hne0, by simp only [ofBinaryAUSO, hof, h, if_neg hne0]⟩
        rw [hset, Finset.card_singleton]
    have htot : totalOutdeg (ofBinaryAUSO O) (toGrid v) = (Bio.RandomEdgeAUSO.outIdx O v).card := by
      unfold totalOutdeg outdegIn Bio.RandomEdgeAUSO.outIdx
      simp_rw [hcard_i, Finset.card_filter]
    have hsum : ∑ i : Fin n, ∑ a ∈ outIn (ofBinaryAUSO O) (toGrid v) i,
          expAux (ofBinaryAUSO O) t (updateCoord (toGrid v) i a) =
        ∑ i ∈ Bio.RandomEdgeAUSO.outIdx O v, Bio.RandomEdgeAUSO.expAux O t (Bio.RandomEdgeAUSO.flipAt v i) := by
      rw [Bio.RandomEdgeAUSO.outIdx, Finset.sum_filter]
      refine Finset.sum_congr rfl fun i _ => ?_
      have hof : ofGrid (toGrid v) = v := by funext j; simp [ofGrid, toGrid]
      cases h : O.orient v i
      · simp only [Bool.false_eq_true, if_false]
        refine Finset.sum_eq_zero fun a ha => ?_
        have hm := Finset.mem_filter.mp ha
        have hne : a ≠ toGrid v i := Finset.ne_of_mem_erase hm.1
        have ht := hm.2
        simp only [ofBinaryAUSO, if_neg hne, hof, h] at ht; cases ht
      · simp only [if_true]
        let a0 : Fin 2 := boolToFin2 (!(v i))
        have hne0 : a0 ≠ toGrid v i := by dsimp only [a0, toGrid]; cases v i <;> decide
        have hset : outIn (ofBinaryAUSO O) (toGrid v) i = {a0} := by
          ext a; simp only [outIn, Finset.mem_filter, Finset.mem_erase, Finset.mem_univ, and_true,
            Finset.mem_singleton]
          constructor
          · rintro ⟨hne, _⟩; dsimp only [a0, toGrid] at hne ⊢
            cases hv : v i <;> fin_cases a <;> simp [hv, boolToFin2] at hne ⊢
          · rintro rfl; exact ⟨hne0, by simp only [ofBinaryAUSO, hof, h, if_neg hne0]⟩
        rw [hset, Finset.sum_singleton, toGrid_flipAt v i a0 hne0, expAux_ofBinaryAUSO O t]
    simp only [expAux, Bio.RandomEdgeAUSO.expAux, htot, hsum]

theorem expSteps_ofBinaryAUSO {n : ℕ} (O : Bio.RandomEdgeAUSO.AUSO n) (v : Bio.RandomEdgeAUSO.Cube n) :
    expSteps (ofBinaryAUSO O) (toGrid v) = Bio.RandomEdgeAUSO.expSteps O v :=
  expAux_ofBinaryAUSO O (2 ^ n) v

/-- `k = 2` corollary of `KaryAUSO.entropy_bound`: `O(n · (5/4)^n)` for every `n ≥ 1`. -/
theorem binary_asymptotic_bound {n : ℕ} (hn : 1 ≤ n)
    (O : Bio.RandomEdgeAUSO.AUSO n) (v : Bio.RandomEdgeAUSO.Cube n) :
    Bio.RandomEdgeAUSO.expSteps O v ≤
      Real.exp 2 * (Real.log 2 + 1) * (n : ℝ) * (5 / 4 : ℝ) ^ n := by
  have h := entropy_bound (k := 2) (by norm_num) hn (ofBinaryAUSO O) (toGrid v)
  rw [expSteps_ofBinaryAUSO, sK_two, B_K_two] at h
  norm_num at h
  linarith

end KaryAUSO

/-! ## Section 5: Binary upper bound `expSteps O v ≤ (44/25)^n` for ALL `n`, `O`, `v` -/

namespace BinaryBounds

open Real Finset Bio.RandomEdgeAUSO
open KaryAUSO hiding expAux expSteps

/-! ### Degree-5 `atanh` log bounds and `t0 = 1/2` tangent parameters -/

private lemma log_lower_5 {x : ℝ} (hx : 1 ≤ x) :
    let u := (x - 1) / (x + 1)
    2 * (u + u ^ 3 / 3 + u ^ 5 / 5) ≤ Real.log x := by
  intro u
  have hu0 : 0 ≤ u := div_nonneg (by linarith) (by linarith)
  have hu1 : u < 1 := by dsimp only [u]; rw [div_lt_one (by linarith)]; linarith
  have hxeq : x = (1 + u) / (1 - u) := by dsimp only [u]; field_simp; ring
  rw [hxeq]
  let g : ℝ → ℝ := fun t => Real.log ((1 + t) / (1 - t)) - 2 * (t + t ^ 3 / 3 + t ^ 5 / 5)
  have hd : ∀ t : ℝ, 0 ≤ t → t < 1 → HasDerivAt g (2 * t ^ 6 / (1 - t ^ 2)) t := by
    intro t ht ht1
    have h1 : 0 < 1 + t := by linarith
    have h2 : 0 < 1 - t := by linarith
    have d1 := (((hasDerivAt_const t (1 : ℝ)).add (hasDerivAt_id t)).log h1.ne').sub
      (((hasDerivAt_const t (1 : ℝ)).sub (hasDerivAt_id t)).log h2.ne')
    have d2 := (((hasDerivAt_id t).add (((hasDerivAt_id t).pow 3).div_const 3)).add
      (((hasDerivAt_id t).pow 5).div_const 5)).const_mul 2
    have hfun : g =ᶠ[nhds t]
        (fun s => (Real.log (1 + s) - Real.log (1 - s)) - 2 * (s + s ^ 3 / 3 + s ^ 5 / 5)) := by
      filter_upwards [(isOpen_Ioo.mem_nhds ⟨by linarith, ht1⟩ : Set.Ioo (-1 : ℝ) 1 ∈ nhds t)] with s hs
      dsimp only [g]; rw [Real.log_div (by linarith [hs.1]) (by linarith [hs.2])]
    refine (HasDerivAt.congr_of_eventuallyEq (d1.sub d2) hfun).congr_deriv ?_
    have h12 : 1 - t ^ 2 ≠ 0 := by nlinarith
    simp only [Pi.add_apply, Pi.sub_apply, id_eq, Nat.cast_ofNat, Nat.reduceSub]
    field_simp; ring
  have hmono : MonotoneOn g (Set.Icc 0 u) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc 0 u) ?_ ?_ ?_
    · intro t ht; exact (hd t ht.1 (lt_of_le_of_lt ht.2 hu1)).continuousAt.continuousWithinAt
    · intro t ht; have hm : t ∈ Set.Icc 0 u := interior_subset ht
      exact (hd t hm.1 (lt_of_le_of_lt hm.2 hu1)).differentiableAt.differentiableWithinAt
    · intro t ht; have hm : t ∈ Set.Icc 0 u := interior_subset ht
      rw [(hd t hm.1 (lt_of_le_of_lt hm.2 hu1)).deriv]
      have : 0 < 1 - t ^ 2 := by have := lt_of_le_of_lt hm.2 hu1; nlinarith [hm.1]
      positivity
  have hg := hmono (Set.mem_Icc.mpr ⟨le_rfl, hu0⟩) (Set.mem_Icc.mpr ⟨hu0, le_rfl⟩) hu0
  dsimp only [g] at hg; simp at hg; linarith

private lemma log_upper_5 {x : ℝ} (hx : 1 ≤ x) :
    let u := (x - 1) / (x + 1)
    Real.log x ≤ 2 * (u + u ^ 3 / 3 + u ^ 5 / 5 + u ^ 7 / (7 * (1 - u ^ 2))) := by
  intro u
  have hu0 : 0 ≤ u := div_nonneg (by linarith) (by linarith)
  have hu1 : u < 1 := by dsimp only [u]; rw [div_lt_one (by linarith)]; linarith
  have h1u2 : 0 < 1 - u ^ 2 := by nlinarith
  have hxeq : x = (1 + u) / (1 - u) := by dsimp only [u]; field_simp; ring
  rw [hxeq]
  let g : ℝ → ℝ := fun t => 2 * (t + t ^ 3 / 3 + t ^ 5 / 5 + t ^ 7 / (7 * (1 - u ^ 2))) -
    Real.log ((1 + t) / (1 - t))
  have hd : ∀ t : ℝ, 0 ≤ t → t ≤ u →
      HasDerivAt g (2 * t ^ 6 * (u ^ 2 - t ^ 2) / ((1 - u ^ 2) * (1 - t ^ 2))) t := by
    intro t ht htu
    have ht1 : t < 1 := lt_of_le_of_lt htu hu1
    have h1t2 : 0 < 1 - t ^ 2 := by nlinarith
    have d1 := ((((hasDerivAt_id t).add (((hasDerivAt_id t).pow 3).div_const 3)).add
      (((hasDerivAt_id t).pow 5).div_const 5)).add
      (((hasDerivAt_id t).pow 7).div_const (7 * (1 - u ^ 2)))).const_mul 2
    have d2 := (((hasDerivAt_const t (1 : ℝ)).add (hasDerivAt_id t)).log (by linarith : 1 + t ≠ 0)).sub
      (((hasDerivAt_const t (1 : ℝ)).sub (hasDerivAt_id t)).log (by linarith : 1 - t ≠ 0))
    have hfun : g =ᶠ[nhds t] (fun s => 2 * (s + s ^ 3 / 3 + s ^ 5 / 5 + s ^ 7 / (7 * (1 - u ^ 2))) -
        (Real.log (1 + s) - Real.log (1 - s))) := by
      filter_upwards [(isOpen_Ioo.mem_nhds ⟨by linarith, ht1⟩ : Set.Ioo (-1 : ℝ) 1 ∈ nhds t)] with s hs
      dsimp only [g]; rw [Real.log_div (by linarith [hs.1]) (by linarith [hs.2])]
    refine (HasDerivAt.congr_of_eventuallyEq (d1.sub d2) hfun).congr_deriv ?_
    have h1t : 1 + t ≠ 0 := by linarith
    have h2t : 1 - t ≠ 0 := by linarith
    simp only [Pi.add_apply, Pi.sub_apply, id_eq, Nat.cast_ofNat, Nat.reduceSub]
    field_simp; ring
  have hmono : MonotoneOn g (Set.Icc 0 u) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc 0 u) ?_ ?_ ?_
    · intro t ht; exact (hd t ht.1 ht.2).continuousAt.continuousWithinAt
    · intro t ht; have hm : t ∈ Set.Icc 0 u := interior_subset ht
      exact (hd t hm.1 hm.2).differentiableAt.differentiableWithinAt
    · intro t ht; have hm : t ∈ Set.Icc 0 u := interior_subset ht
      rw [(hd t hm.1 hm.2).deriv]
      have h1t2 : 0 < 1 - t ^ 2 := by have := lt_of_le_of_lt hm.2 hu1; nlinarith [hm.1]
      have : 0 ≤ u ^ 2 - t ^ 2 := by nlinarith [hm.1, hm.2]
      positivity
  have hg := hmono (Set.mem_Icc.mpr ⟨le_rfl, hu0⟩) (Set.mem_Icc.mpr ⟨hu0, le_rfl⟩) hu0
  dsimp only [g] at hg; simp at hg; linarith

private lemma log_le_direct (a : ℤ) (x r b : ℝ) (hr : 1 ≤ r) (hx : x = (2 : ℝ) ^ a * r)
    (hb : (a : ℝ) * (if 0 ≤ a then (69314719 / 100000000 : ℝ) else (69314718 / 100000000 : ℝ)) +
      (let u := (r - 1) / (r + 1); 2 * (u + u ^ 3 / 3 + u ^ 5 / 5 + u ^ 7 / (7 * (1 - u ^ 2)))) ≤ b) :
    Real.log x ≤ b := by
  rw [hx, Real.log_mul (zpow_ne_zero a two_ne_zero) (by linarith), Real.log_zpow]
  have h1 := log_upper_5 hr
  have h2 : (a : ℝ) * Real.log 2 ≤
      (a : ℝ) * (if 0 ≤ a then (69314719 / 100000000 : ℝ) else (69314718 / 100000000 : ℝ)) := by
    split_ifs with ha
    · exact mul_le_mul_of_nonneg_left (by linarith [Real.log_two_lt_d9]) (by exact_mod_cast ha)
    · exact mul_le_mul_of_nonpos_left (by linarith [Real.log_two_gt_d9])
        (Int.cast_nonpos.mpr (by omega : a ≤ 0))
  linarith

private lemma log_le_inv (a : ℤ) (x y b : ℝ) (hy : 1 ≤ y) (hx : x = (2 : ℝ) ^ a / y)
    (hb : (a : ℝ) * (if 0 ≤ a then (69314719 / 100000000 : ℝ) else (69314718 / 100000000 : ℝ)) -
      (let u := (y - 1) / (y + 1); 2 * (u + u ^ 3 / 3 + u ^ 5 / 5)) ≤ b) :
    Real.log x ≤ b := by
  rw [hx, Real.log_div (zpow_ne_zero a two_ne_zero) (by linarith), Real.log_zpow]
  have h1 := log_lower_5 hy
  have h2 : (a : ℝ) * Real.log 2 ≤
      (a : ℝ) * (if 0 ≤ a then (69314719 / 100000000 : ℝ) else (69314718 / 100000000 : ℝ)) := by
    split_ifs with ha
    · exact mul_le_mul_of_nonneg_left (by linarith [Real.log_two_lt_d9]) (by exact_mod_cast ha)
    · exact mul_le_mul_of_nonpos_left (by linarith [Real.log_two_gt_d9])
        (Int.cast_nonpos.mpr (by omega : a ≤ 0))
  linarith

private lemma le_log_direct (a : ℤ) (x r b : ℝ) (hr : 1 ≤ r) (hx : x = (2 : ℝ) ^ a * r)
    (hb : b ≤ (a : ℝ) * (if 0 ≤ a then (69314718 / 100000000 : ℝ) else (69314719 / 100000000 : ℝ)) +
      (let u := (r - 1) / (r + 1); 2 * (u + u ^ 3 / 3 + u ^ 5 / 5))) :
    b ≤ Real.log x := by
  rw [hx, Real.log_mul (zpow_ne_zero a two_ne_zero) (by linarith), Real.log_zpow]
  have h1 := log_lower_5 hr
  have h2 : (a : ℝ) * (if 0 ≤ a then (69314718 / 100000000 : ℝ) else (69314719 / 100000000 : ℝ)) ≤
      (a : ℝ) * Real.log 2 := by
    split_ifs with ha
    · exact mul_le_mul_of_nonneg_left (by linarith [Real.log_two_gt_d9]) (by exact_mod_cast ha)
    · exact mul_le_mul_of_nonpos_left (by linarith [Real.log_two_lt_d9])
        (Int.cast_nonpos.mpr (by omega : a ≤ 0))
  linarith

private lemma le_log_inv (a : ℤ) (x y b : ℝ) (hy : 1 ≤ y) (hx : x = (2 : ℝ) ^ a / y)
    (hb : b ≤ (a : ℝ) * (if 0 ≤ a then (69314718 / 100000000 : ℝ) else (69314719 / 100000000 : ℝ)) -
      (let u := (y - 1) / (y + 1); 2 * (u + u ^ 3 / 3 + u ^ 5 / 5 + u ^ 7 / (7 * (1 - u ^ 2))))) :
    b ≤ Real.log x := by
  rw [hx, Real.log_div (zpow_ne_zero a two_ne_zero) (by linarith), Real.log_zpow]
  have h1 := log_upper_5 hy
  have h2 : (a : ℝ) * (if 0 ≤ a then (69314718 / 100000000 : ℝ) else (69314719 / 100000000 : ℝ)) ≤
      (a : ℝ) * Real.log 2 := by
    split_ifs with ha
    · exact mul_le_mul_of_nonneg_left (by linarith [Real.log_two_gt_d9]) (by exact_mod_cast ha)
    · exact mul_le_mul_of_nonpos_left (by linarith [Real.log_two_lt_d9])
        (Int.cast_nonpos.mpr (by omega : a ≤ 0))
  linarith

private lemma log_nine_eighths_bounds :
    (1177830 / 10000000 : ℝ) ≤ Real.log (9 / 8) ∧ Real.log (9 / 8) ≤ (1177831 / 10000000 : ℝ) :=
  ⟨le_log_direct 0 (9 / 8) (9 / 8) _ (by norm_num) (by norm_num) (by norm_num),
   log_le_direct 0 (9 / 8) (9 / 8) _ (by norm_num) (by norm_num) (by norm_num)⟩

private lemma log_three_bounds :
    (10986122 / 10000000 : ℝ) ≤ Real.log 3 ∧ Real.log 3 ≤ (10986124 / 10000000 : ℝ) := by
  have hrel : Real.log (9 / 8) = 2 * Real.log 3 - 3 * Real.log 2 := by
    rw [Real.log_div (by norm_num) (by norm_num),
      show (9 : ℝ) = 3 ^ 2 by norm_num, show (8 : ℝ) = 2 ^ 3 by norm_num,
      Real.log_pow, Real.log_pow]; norm_num
  constructor <;> linarith [log_nine_eighths_bounds.1, log_nine_eighths_bounds.2,
    Real.log_two_gt_d9, Real.log_two_lt_d9]

noncomputable def sHalf : ℝ := (1 / 2 : ℝ) * Real.log 3
noncomputable def cHalf : ℝ := (3 / 2 : ℝ) * Real.log 3 - Real.log 2 + (1 / 2 : ℝ) * Real.log 3 * Real.log 2

lemma sHalf_pos : 0 < sHalf := by unfold sHalf; linarith [Real.log_pos (by norm_num : (1 : ℝ) < 3)]

lemma sHalf_bounds : (5493061 / 10000000 : ℝ) ≤ sHalf ∧ sHalf ≤ (5493062 / 10000000 : ℝ) := by
  unfold sHalf; constructor <;> linarith [log_three_bounds.1, log_three_bounds.2]

lemma cHalf_bounds : (1335521 / 1000000 : ℝ) ≤ cHalf ∧ cHalf ≤ (1335522 / 1000000 : ℝ) := by
  unfold cHalf
  have h2l := Real.log_two_gt_d9
  have h2u := Real.log_two_lt_d9
  have h3l := log_three_bounds.1
  have h3u := log_three_bounds.2
  have hp1 : 0.69314718 * 1.0986122 ≤ Real.log 2 * Real.log 3 := by nlinarith
  have hp2 : Real.log 2 * Real.log 3 ≤ 0.69314719 * 1.0986124 := by nlinarith
  constructor <;> nlinarith

lemma bh_edge_half {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    cHalf * a - sHalf * (a * Real.log (a / b)) ≤ bh a b := by
  have h := bh_edge_tangent (t0 := (1 / 2 : ℝ)) (by norm_num) ha hb
  have hs : (1 / 2 : ℝ) * Real.log (1 + 1 / (1 / 2 : ℝ)) = sHalf := by
    unfold sHalf; norm_num
  have hc : bh 1 (1 / 2) - sHalf * Real.log (1 / 2) = cHalf := by
    unfold bh sHalf cHalf
    rw [show (1 : ℝ) + 1 / 2 = 3 / 2 by norm_num,
      Real.log_div (by norm_num) (by norm_num),
      Real.log_div one_ne_zero (by norm_num), Real.log_one]
    ring
  dsimp only at h
  rw [hs, hc] at h
  exact h

private lemma f_le_of_root {x x0 A B cHi vHi : ℝ} (hx : 0 ≤ x) (hx0 : 0 < x0)
    (hc : Real.log (1 + 1 / x0) ≤ cHi) (hA : cHi + 1 / (1 + x0) ≤ A)
    (hv : Real.log (1 + x0) ≤ vHi) (hB : 2 * vHi - x0 / (1 + x0) ≤ B) :
    (2 + x) * Real.log (1 + x) - x * Real.log x - A * x ≤ B :=
  (entropy_term_le_at_root hx hx0 (by linarith)).trans (by linarith)

private lemma f_le_of_xlo {x xlo A B cHi v1Hi v0Lo : ℝ} (hxlo : 0 < xlo) (hge : xlo ≤ x)
    (hc : Real.log (1 + 1 / xlo) ≤ cHi) (hA : cHi + 1 / (1 + xlo) ≤ A)
    (hv1 : Real.log (1 + xlo) ≤ v1Hi) (hv0 : v0Lo ≤ Real.log xlo)
    (hB : (2 + xlo) * v1Hi - xlo * v0Lo - A * xlo ≤ B) :
    (2 + x) * Real.log (1 + x) - x * Real.log x - A * x ≤ B :=
  (entropy_term_le_of_ge hxlo hge (by linarith)).trans (by nlinarith)

/-! ### Basic binary `AUSO` lemmas, outmap bijection, in/out faces, co-face exclusion -/

private lemma flipAt_self {n : ℕ} (v : Cube n) (i : Fin n) : flipAt v i i = !(v i) := by simp [flipAt]
private lemma flipAt_ne_coord {n : ℕ} (v : Cube n) {i j : Fin n} (h : j ≠ i) :
    flipAt v i j = v j := by simp [flipAt, h]
private lemma flipAt_invol {n : ℕ} (v : Cube n) (i : Fin n) : flipAt (flipAt v i) i = v := by
  funext j; by_cases h : j = i <;> [subst h; skip] <;> simp [flipAt, *]

lemma expAux_stable_bin {n : ℕ} (O : AUSO n) :
    ∀ k v, 2 ^ n - O.rank v ≤ k → expAux O k v = expSteps O v := by
  have hg : ∀ k₁ k₂ v, 2 ^ n - O.rank v ≤ k₁ → 2 ^ n - O.rank v ≤ k₂ →
      expAux O k₁ v = expAux O k₂ v := by
    intro k₁; induction k₁ with
    | zero => intro k₂ v h1 _; have := O.rank_lt v; omega
    | succ k₁ ih =>
      intro k₂ v h1 h2; cases k₂ with
      | zero => have := O.rank_lt v; omega
      | succ k₂ =>
        dsimp only [expAux]; split_ifs
        · rfl
        · congr 2; refine Finset.sum_congr rfl fun i hi => ?_
          have hm := (Finset.mem_filter.mp hi).2
          have hr := O.rank_mono v i hm
          exact ih k₂ _ (by have := O.rank_lt (flipAt v i); omega)
            (by have := O.rank_lt (flipAt v i); omega)
  intro k v h; exact hg k (2 ^ n) v h (Nat.sub_le _ _)

lemma expSteps_zero_of_card_zero {n : ℕ} (O : AUSO n) {v : Cube n} (h : (outIdx O v).card = 0) :
    expSteps O v = 0 := by
  unfold expSteps; cases hk : 2 ^ n with
  | zero => exact absurd hk (by positivity)
  | succ k => simp [expAux, h]

lemma expSteps_bellman_bin {n : ℕ} (O : AUSO n) {v : Cube n} (h : (outIdx O v).card ≠ 0) :
    expSteps O v = 1 + (∑ i ∈ outIdx O v, expSteps O (flipAt v i)) / ((outIdx O v).card : ℝ) := by
  unfold expSteps; cases hk : 2 ^ n with
  | zero => exact absurd hk (by positivity)
  | succ k =>
    change (if (outIdx O v).card = 0 then 0 else
      1 + (∑ i ∈ outIdx O v, expAux O k (flipAt v i)) / ((outIdx O v).card : ℝ)) = _
    rw [if_neg h]; congr 2
    refine Finset.sum_congr rfl fun i hi => ?_
    have hr := O.rank_mono v i (Finset.mem_filter.mp hi).2
    have hlt := O.rank_lt (flipAt v i)
    exact (expAux_stable_bin O k (flipAt v i) (by rw [hk] at hlt ⊢; omega)).trans
      (by unfold expSteps; rw [hk])

lemma expSteps_nonneg_bin {n : ℕ} (O : AUSO n) (v : Cube n) : 0 ≤ expSteps O v := by
  suffices h : ∀ k u, 0 ≤ expAux O k u from h (2 ^ n) v
  intro k; induction k with
  | zero => intro _; exact le_rfl
  | succ k ih =>
    intro u; dsimp only [expAux]; split_ifs
    · exact le_rfl
    · have : 0 ≤ ∑ i ∈ outIdx O u, expAux O k (flipAt u i) :=
        Finset.sum_nonneg fun i _ => ih _
      positivity

private lemma outdegIn_ofBinary {n : ℕ} (O : AUSO n) (u : Cube n) (i : Fin n) :
    outdegIn (ofBinaryAUSO O) (toGrid u) i = if O.orient u i = true then 1 else 0 := by
  unfold outdegIn
  have hof : ofGrid (toGrid u) = u := by funext j; simp [ofGrid, toGrid]
  cases h : O.orient u i
  · simp only [Bool.false_eq_true, if_false, Finset.card_eq_zero, Finset.eq_empty_iff_forall_notMem]
    intro a ha; have hm := Finset.mem_filter.mp ha
    have hne : a ≠ toGrid u i := Finset.ne_of_mem_erase hm.1
    have ht := hm.2; simp only [ofBinaryAUSO, if_neg hne, hof, h] at ht; cases ht
  · simp only [if_true]
    let a0 : Fin 2 := if u i then 0 else 1
    have hne0 : a0 ≠ toGrid u i := by dsimp only [a0, toGrid]; cases u i <;> decide
    have hset : outIn (ofBinaryAUSO O) (toGrid u) i = {a0} := by
      ext a; simp only [outIn, Finset.mem_filter, Finset.mem_erase, Finset.mem_univ, and_true,
        Finset.mem_singleton]
      constructor
      · rintro ⟨hne, _⟩; dsimp only [a0, toGrid] at hne ⊢
        cases hu : u i <;> fin_cases a <;> simp [hu, boolToFin2] at hne ⊢
      · rintro rfl; exact ⟨hne0, by simp only [ofBinaryAUSO, hof, h, if_neg hne0]⟩
    rw [hset, Finset.card_singleton]

private lemma totalOutdeg_ofBinary {n : ℕ} (O : AUSO n) (u : Cube n) :
    totalOutdeg (ofBinaryAUSO O) (toGrid u) = (outIdx O u).card := by
  unfold totalOutdeg outIdx
  simp_rw [outdegIn_ofBinary, Finset.card_filter]

/-- Exact outmap bijection for `AUSO n` (corollary of `KaryAUSO.refinedIndex_bijective` at `k = 2`). -/
lemma outIdx_bijective {n : ℕ} (O : AUSO n) : Function.Bijective (outIdx O) := by
  have hbij := KaryAUSO.refinedIndex_bijective (k := 2) (by norm_num) (ofBinaryAUSO O)
  have hinj : Function.Injective (outIdx O) := by
    intro u v huv
    have htu : (fun i : Fin n => (⟨outdegIn (ofBinaryAUSO O) (toGrid u) i,
        outdegIn_lt (by norm_num) _ _ _⟩ : Fin 2)) =
        (fun i : Fin n => (⟨outdegIn (ofBinaryAUSO O) (toGrid v) i,
        outdegIn_lt (by norm_num) _ _ _⟩ : Fin 2)) := by
      funext i; apply Fin.ext
      have hmem : i ∈ outIdx O u ↔ i ∈ outIdx O v := by rw [huv]
      simp only [outIdx, Finset.mem_filter, Finset.mem_univ, true_and] at hmem
      simp only [outdegIn_ofBinary]
      cases hu : O.orient u i <;> cases hv : O.orient v i <;> simp_all
    have ht := hbij.1 htu
    funext i; have := congrFun ht i
    have hinv : ofGrid (toGrid u) i = ofGrid (toGrid v) i := congrArg (fun x => (x.val == 1)) this
    simpa [ofGrid, toGrid] using hinv
  exact (Fintype.bijective_iff_injective_and_card (outIdx O)).mpr
    ⟨hinj, by simp [Cube, Fintype.card_fin]⟩

/-- Restrict an `AUSO n` to the subface keeping coordinates in `S` free and fixing `i ∉ S` to `base i`. -/
private noncomputable def restrictAUSO {n : ℕ} (O : AUSO n) (S : Finset (Fin n)) (base : Cube n)
    (e : Fin S.card ≃ {i : Fin n // i ∈ S}) :
    let emb : Cube S.card → Cube n := fun x i =>
      if h : i ∈ S then x (e.symm ⟨i, h⟩) else base i
    { O' : AUSO S.card // ∀ x j, O'.orient x j = O.orient (emb x) (e j).1 ∧
        ∀ y, O.rank (emb y) < O.rank (emb x) → O'.rank y < O'.rank x } := by
  intro emb
  have hemb_inj : Function.Injective emb := by
    intro x y h; funext j
    have := congrFun h (e j).1
    simp [emb, (e j).2] at this; exact this
  have hemb_flip : ∀ (x : Cube S.card) (j : Fin S.card),
      emb (flipAt x j) = flipAt (emb x) (e j).1 := by
    intro x j; funext i
    by_cases hi : i ∈ S
    · by_cases hje : i = (e j).1
      · subst hje; simp [emb, (e j).2, flipAt]
      · have hne : e.symm ⟨i, hi⟩ ≠ j := fun h => hje (by
          have := congrArg (fun t => (e t).1) h; simpa using this)
        simp [emb, hi, flipAt, hje, hne]
    · have hne : i ≠ (e j).1 := fun h => hi (h ▸ (e j).2)
      simp [emb, hi, flipAt, hne]
  let rk : Cube S.card → ℕ := fun x =>
    ((Finset.univ : Finset (Cube S.card)).filter (fun y => O.rank (emb y) < O.rank (emb x))).card
  let O' : AUSO S.card := {
    orient := fun x j => O.orient (emb x) (e j).1
    consistent := fun x j => by rw [hemb_flip, O.consistent]
    rank := rk
    rank_lt := fun x => by
      have hsub : Finset.univ.filter (fun y : Cube S.card => O.rank (emb y) < O.rank (emb x)) ⊂
          Finset.univ := Finset.ssubset_univ_iff.mpr fun he => by
        have hmem : x ∈ Finset.univ.filter (fun y : Cube S.card => O.rank (emb y) < O.rank (emb x)) := by
          rw [he]; exact Finset.mem_univ x
        exact lt_irrefl _ (Finset.mem_filter.mp hmem).2
      calc rk x < (Finset.univ : Finset (Cube S.card)).card := Finset.card_lt_card hsub
        _ = 2 ^ S.card := by simp [Cube]
    rank_mono := fun x j ht => by
      have hlt := O.rank_mono (emb x) (e j).1 ht
      rw [← hemb_flip] at hlt
      refine Finset.card_lt_card (Finset.ssubset_iff_of_subset ?_ |>.mpr ⟨x, ?_, ?_⟩)
      · intro y hy; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _,
          lt_trans (Finset.mem_filter.mp hy).2 hlt⟩
      · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hlt⟩
      · simp
    face_unique_sink := fun p => by
      let q : Fin n → Option Bool := fun i =>
        if h : i ∈ S then p (e.symm ⟨i, h⟩) else some (base i)
      obtain ⟨w, hw, huniq⟩ := O.face_unique_sink q
      let w' : Cube S.card := fun j => w (e j).1
      have hw'_emb : emb w' = w := by
        funext i; by_cases hi : i ∈ S
        · simp [emb, hi, w']
        · simp only [emb, dif_neg hi]
          exact (hw.1 i (base i) (by simp [q, hi])).symm
      refine ⟨w', ⟨fun j c hj => ?_, fun j hj => ?_⟩, fun x hx => ?_⟩
      · exact hw.1 (e j).1 c (by simp [q, (e j).2, hj])
      · change O.orient (emb w') (e j).1 = false
        rw [hw'_emb]; exact hw.2 (e j).1 (by simp [q, (e j).2, hj])
      · have hxs : IsSinkIn O.orient q (emb x) := ⟨fun i c hi => by
          by_cases hS : i ∈ S
          · simp only [q, dif_pos hS] at hi; simp only [emb, dif_pos hS]; exact hx.1 _ c hi
          · simp only [q, dif_neg hS] at hi; simp only [emb, dif_neg hS]
            exact Option.some.inj hi, fun i hi => by
          by_cases hS : i ∈ S
          · simp only [q, dif_pos hS] at hi
            have := hx.2 (e.symm ⟨i, hS⟩) hi
            simpa using this
          · simp [q, hS] at hi⟩
        exact hemb_inj (hw'_emb.symm ▸ huniq (emb x) hxs)
  }
  exact ⟨O', fun x j => ⟨rfl, fun y hlt => by
    refine Finset.card_lt_card (Finset.ssubset_iff_of_subset ?_ |>.mpr ⟨y, ?_, ?_⟩)
    · intro z hz; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _,
        lt_trans (Finset.mem_filter.mp hz).2 hlt⟩
    · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hlt⟩
    · simp⟩⟩

/-- In-face lemma: every vertex agreeing with `u` on `outIdx O u` has strictly smaller rank (unless equal). -/
lemma in_face_rank_lt {n : ℕ} (O : AUSO n) (u w : Cube n)
    (hagree : ∀ i ∈ outIdx O u, w i = u i) (hne : w ≠ u) : O.rank w < O.rank u := by
  let p : Fin n → Option Bool := fun i => if i ∈ outIdx O u then some (u i) else none
  have hsink_u : IsSinkIn O.orient p u := by
    refine ⟨fun i c hc => ?_, fun i hi => ?_⟩
    · dsimp only [p] at hc; split_ifs at hc with h
      exact Option.some.inj hc
    · dsimp only [p] at hi; split_ifs at hi with h
      cases h' : O.orient u i
      · rfl
      · exact (h (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h'⟩)).elim
  have huniq := (O.face_unique_sink p).choose_spec.2
  have hreach : ∀ t z, 2 ^ n - O.rank z ≤ t → (∀ i ∈ outIdx O u, z i = u i) → z ≠ u →
      O.rank z < O.rank u := by
    intro t; induction t with
    | zero => intro z h _ _; have := O.rank_lt z; omega
    | succ t ih =>
      intro z hz hag hzu
      have hns : ¬ IsSinkIn O.orient p z := fun hs => hzu ((huniq z hs).trans (huniq u hsink_u).symm)
      have hex : ∃ k : Fin n, k ∉ outIdx O u ∧ O.orient z k = true := by
        by_contra hall; push Not at hall; apply hns
        refine ⟨fun k c hk => ?_, fun k hk => ?_⟩
        · dsimp only [p] at hk; split_ifs at hk with h
          exact (hag k h).trans (Option.some.inj hk)
        · dsimp only [p] at hk; split_ifs at hk with h
          cases h' : O.orient z k
          · rfl
          · exact (hall k h h').elim
      obtain ⟨k, hkn, hzk⟩ := hex
      have hmono := O.rank_mono z k hzk
      have hag' : ∀ i ∈ outIdx O u, flipAt z k i = u i := fun i hi => by
        rw [flipAt_ne_coord _ (fun he => hkn (by rw [← he]; exact hi)), hag i hi]
      by_cases he : flipAt z k = u
      · rwa [← he]
      · exact lt_trans hmono (ih _ (by have := O.rank_lt (flipAt z k); omega) hag' he)
  exact hreach (2 ^ n) w (Nat.sub_le _ _) hagree hne

/-- Out-face lemma: every vertex agreeing with `u` outside `outIdx O u` has strictly larger rank (unless equal). -/
lemma out_face_rank_gt {n : ℕ} (O : AUSO n) (u w : Cube n)
    (hagree : ∀ i ∉ outIdx O u, w i = u i) (hne : w ≠ u) : O.rank u < O.rank w := by
  let S := outIdx O u
  let e : Fin S.card ≃ {i : Fin n // i ∈ S} := (Fintype.equivFinOfCardEq (Fintype.card_coe S)).symm
  let emb : Cube S.card → Cube n := fun x i =>
    if h : i ∈ S then x (e.symm ⟨i, h⟩) else u i
  obtain ⟨O', hO'⟩ := restrictAUSO O S u e
  have hbij := outIdx_bijective O'
  have hxu_all : outIdx O' (fun j => u (e j).1) = Finset.univ := by
    ext j; simp only [outIdx, Finset.mem_filter, Finset.mem_univ, true_and, iff_true]
    rw [(hO' _ j).1]
    have heu : emb (fun j => u (e j).1) = u := by
      funext i; by_cases hi : i ∈ S <;> simp [emb, hi]
    change O.orient (emb (fun j => u (e j).1)) (e j).1 = true
    rw [heu]; exact (Finset.mem_filter.mp (e j).2).2
  have hreach : ∀ z : Cube n, (∀ i ∉ S, z i = u i) → z ≠ u → O.rank u < O.rank z := by
    intro z
    induction z using (measure O.rank).wf.induction with
    | h z ih =>
      intro hag hzu
      let xz : Cube S.card := fun j => z (e j).1
      have hxz_emb : emb xz = z := by
        funext i; by_cases hi : i ∈ S
        · simp [emb, hi, xz]
        · simp [emb, hi, hag i hi]
      have hne_x : xz ≠ fun j => u (e j).1 := fun h => hzu (by
        rw [← hxz_emb, h]; funext i; by_cases hi : i ∈ S <;> simp [emb, hi])
      have hne_out : outIdx O' xz ≠ Finset.univ := by
        rw [← hxu_all]; exact fun h => hne_x (hbij.1 h)
      obtain ⟨j, hj⟩ : ∃ j : Fin S.card, j ∉ outIdx O' xz := by
        by_contra hall; push Not at hall; exact hne_out (Finset.eq_univ_iff_forall.mpr hall)
      have hf : O.orient z (e j).1 = false := by
        simp only [outIdx, Finset.mem_filter, Finset.mem_univ, true_and, (hO' xz j).1] at hj
        change O.orient (emb xz) (e j).1 ≠ true at hj
        rw [hxz_emb] at hj
        cases h' : O.orient z (e j).1 <;> simp_all
      have ht : O.orient (flipAt z (e j).1) (e j).1 = true := by rw [O.consistent, hf]; rfl
      have hmono := O.rank_mono (flipAt z (e j).1) (e j).1 ht
      rw [flipAt_invol] at hmono
      have hag' : ∀ i ∉ S, flipAt z (e j).1 i = u i := fun i hi => by
        rw [flipAt_ne_coord _ (fun he => hi (by rw [he]; exact (e j).2)), hag i hi]
      by_cases he : flipAt z (e j).1 = u
      · rwa [← he]
      · exact lt_trans (ih _ hmono hag' he) hmono
  exact hreach w hagree hne

/-- Three-line co-face exclusion: if `O.rank v < O.rank u`, then `outIdx O v` is NOT a subset of `outIdx O u`. -/
lemma coface_excluded {n : ℕ} (O : AUSO n) {v u : Cube n} (hlt : O.rank v < O.rank u) :
    ¬ (outIdx O v ⊆ outIdx O u) := by
  intro hsub
  let w : Cube n := fun i => if i ∈ outIdx O u then v i else u i
  have h1 : O.rank w ≤ O.rank v := by
    by_cases hwv : w = v
    · rw [hwv]
    · exact (in_face_rank_lt O v w (fun i hi => by dsimp only [w]; rw [if_pos (hsub hi)]) hwv).le
  have h2 : O.rank u ≤ O.rank w := by
    by_cases hwu : w = u
    · rw [hwu]
    · exact (out_face_rank_gt O u w (fun i hi => by dsimp only [w]; rw [if_neg hi]) hwu).le
  omega

/-- Cardinality of vertices in a face fixing coordinates in `F` to `u`. -/
private lemma card_subface {n : ℕ} (u : Cube n) (F : Finset (Fin n)) :
    (Finset.univ.filter (fun w : Cube n => ∀ i ∈ F, w i = u i)).card = 2 ^ (n - F.card) := by
  let G := Fᶜ
  have hbij : (Finset.univ.filter (fun w : Cube n => ∀ i ∈ F, w i = u i)).card = G.powerset.card := by
    refine Finset.card_bij (fun w _ => G.filter (fun i => w i ≠ u i)) ?_ ?_ ?_
    · intro _ _; exact Finset.mem_powerset.mpr (Finset.filter_subset _ _)
    · intro w₁ hw₁ w₂ hw₂ heq
      funext i
      by_cases hi : i ∈ F
      · exact ((Finset.mem_filter.mp hw₁).2 i hi).trans ((Finset.mem_filter.mp hw₂).2 i hi).symm
      · have hiG : i ∈ G := Finset.mem_compl.mpr hi
        have := congrArg (fun T => i ∈ T) heq
        simp only [Finset.mem_filter, hiG, true_and] at this
        cases h1 : w₁ i <;> cases h2 : w₂ i <;> cases hu : u i <;> simp_all
    · intro T hT
      let w : Cube n := fun i => if i ∈ T then !(u i) else u i
      refine ⟨w, Finset.mem_filter.mpr ⟨Finset.mem_univ _, fun i hi => by
        dsimp only [w]
        rw [if_neg fun h => (Finset.mem_compl.mp (Finset.mem_powerset.mp hT h)) hi]⟩, ?_⟩
      ext i; simp only [Finset.mem_filter, w]
      constructor
      · rintro ⟨_, hne⟩; by_contra hni; rw [if_neg hni] at hne; exact hne rfl
      · intro hiT; exact ⟨Finset.mem_powerset.mp hT hiT, by rw [if_pos hiT]; cases u i <;> decide⟩
  rw [hbij, Finset.card_powerset, show G.card = n - F.card by
    simp [G, Finset.card_compl, Fintype.card_fin]]

/-- Forced-step facet drop: if `(outIdx O v).card = 1`, then `expSteps O v ≤ 1 + B`. -/
lemma expSteps_degree_one_le' {n : ℕ} (O : AUSO (n + 1)) (v : Cube (n + 1))
    (hd : (outIdx O v).card = 1) (B : ℝ)
    (hB : ∀ (O' : AUSO n) (v' : Cube n), expSteps O' v' ≤ B) :
    expSteps O v ≤ 1 + B := by
  obtain ⟨i, hi⟩ := Finset.card_eq_one.mp hd
  have hmem : i ∈ outIdx O v := hi ▸ Finset.mem_singleton_self i
  have htrue : O.orient v i = true := (Finset.mem_filter.mp hmem).2
  let b : Bool := !(v i)
  let emb : Cube n → Cube (n + 1) := fun u => i.insertNth (α := fun _ => Bool) b u
  have hemb_i : ∀ u : Cube n, emb u i = b := fun u =>
    Fin.insertNth_apply_same (α := fun _ => Bool) i b u
  have hemb_ne : ∀ (u : Cube n) (j : Fin n), emb u (i.succAbove j) = u j :=
    fun u j => Fin.insertNth_apply_succAbove (α := fun _ => Bool) i b u j
  have hemb_flip : ∀ (u : Cube n) (j : Fin n),
      emb (flipAt u j) = flipAt (emb u) (i.succAbove j) := by
    intro u j; funext k; refine i.succAboveCases ?_ ?_ k
    · rw [hemb_i, flipAt_ne_coord _ (Fin.succAbove_ne i j).symm, hemb_i]
    · intro l; rw [hemb_ne]
      by_cases hlj : l = j
      · subst hlj; rw [flipAt_self, flipAt_self, hemb_ne]
      · rw [flipAt_ne_coord _ hlj, flipAt_ne_coord _ (fun h => hlj (Fin.succAbove_right_injective h)),
          hemb_ne]
  have hface_rank : ∀ u : Cube (n + 1), u i = v i → O.rank u ≤ O.rank v := by
    intro u hui
    by_cases huv : u = v
    · rw [huv]
    · exact (in_face_rank_lt O v u (fun k hk => by
        rw [hi, Finset.mem_singleton] at hk; rwa [hk]) huv).le
  let rk : Cube n → ℕ := fun u =>
    ((Finset.univ : Finset (Cube n)).filter (fun w => O.rank (emb w) < O.rank (emb u))).card
  have hemb_inj : Function.Injective emb := by
    intro u w h; funext j; have := congrFun h (i.succAbove j); rwa [hemb_ne, hemb_ne] at this
  let O' : AUSO n := {
    orient := fun u j => O.orient (emb u) (i.succAbove j)
    consistent := fun u j => by rw [hemb_flip, O.consistent]
    rank := rk
    rank_lt := fun u => by
      have hsub : Finset.univ.filter (fun w : Cube n => O.rank (emb w) < O.rank (emb u)) ⊂
          Finset.univ := Finset.ssubset_univ_iff.mpr fun he => by
        have hmem : u ∈ Finset.univ.filter (fun w : Cube n => O.rank (emb w) < O.rank (emb u)) := by
          rw [he]; exact Finset.mem_univ u
        exact lt_irrefl _ (Finset.mem_filter.mp hmem).2
      calc rk u < (Finset.univ : Finset (Cube n)).card := Finset.card_lt_card hsub
        _ = 2 ^ n := by simp [Cube]
    rank_mono := fun u j ht => by
      have hlt := O.rank_mono (emb u) (i.succAbove j) ht
      rw [← hemb_flip] at hlt
      refine Finset.card_lt_card (Finset.ssubset_iff_of_subset ?_ |>.mpr ⟨u, ?_, ?_⟩)
      · intro w hw; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _,
          lt_trans (Finset.mem_filter.mp hw).2 hlt⟩
      · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hlt⟩
      · simp
    face_unique_sink := fun p => by
      let q : Fin (n + 1) → Option Bool := i.insertNth (some b) p
      obtain ⟨w, hw, huniq⟩ := O.face_unique_sink q
      have hwi : w i = b := hw.1 i b (by simp [q])
      let w' : Cube n := fun j => w (i.succAbove j)
      have hw'_emb : emb w' = w := by
        funext k; refine i.succAboveCases ?_ ?_ k
        · rw [hemb_i, hwi]
        · intro j; rw [hemb_ne]
      refine ⟨w', ⟨fun j c hj => ?_, fun j hj => ?_⟩, fun u hu => ?_⟩
      · have := hw.1 (i.succAbove j) c (by simp [q, hj])
        rwa [← hemb_ne w' j, hw'_emb]
      · change O.orient (emb w') (i.succAbove j) = false
        rw [hw'_emb]; exact hw.2 (i.succAbove j) (by simp [q, hj])
      · have hu_sink : IsSinkIn O.orient q (emb u) := by
          refine ⟨fun k c hk => ?_, fun k hk => ?_⟩
          · revert hk
            refine i.succAboveCases ?_ ?_ k
            · intro hk; rw [hemb_i]
              simp only [q, Fin.insertNth_apply_same, Option.some.injEq] at hk; exact hk
            · intro j hk; rw [hemb_ne]
              simp only [q, Fin.insertNth_apply_succAbove] at hk; exact hu.1 j c hk
          · revert hk
            refine i.succAboveCases ?_ ?_ k
            · intro hk; simp [q] at hk
            · intro j hk; simp only [q, Fin.insertNth_apply_succAbove] at hk
              exact hu.2 j hk
        exact hemb_inj (hw'_emb.symm ▸ huniq (emb u) hu_sink)
  }
  have hmatch : ∀ u : Cube n, O.rank v < O.rank (emb u) → expSteps O (emb u) = expSteps O' u := by
    intro u
    induction u using (measure fun w : Cube n => 2 ^ (n + 1) - O.rank (emb w)).wf.induction with
    | h u ih =>
      intro hgt
      have hno_i : O.orient (emb u) i = false := by
        by_contra ht
        have htu : O.orient (emb u) i = true := by cases h' : O.orient (emb u) i <;> simp_all
        have hr1 := O.rank_mono (emb u) i htu
        have hfi : flipAt (emb u) i i = v i := by rw [flipAt_self, hemb_i]; dsimp only [b]; cases v i <;> rfl
        have hr2 := hface_rank (flipAt (emb u) i) hfi
        omega
      have hset : outIdx O (emb u) = (outIdx O' u).map (Fin.succAboveEmb i) := by
        ext k; refine i.succAboveCases ?_ ?_ k
        · simp [outIdx, hno_i]
        · intro j; simp [outIdx, O']
      have hcard : (outIdx O (emb u)).card = (outIdx O' u).card := by rw [hset, Finset.card_map]
      by_cases hc : (outIdx O' u).card = 0
      · rw [expSteps_zero_of_card_zero O (hcard.trans hc), expSteps_zero_of_card_zero O' hc]
      · rw [expSteps_bellman_bin O (hcard ▸ hc), expSteps_bellman_bin O' hc, hcard, hset,
          Finset.sum_map]
        congr 2; refine Finset.sum_congr rfl fun j hj => ?_
        have htj : O.orient (emb u) (i.succAbove j) = true := (Finset.mem_filter.mp hj).2
        have hmono := O.rank_mono (emb u) (i.succAbove j) htj
        have hlt_m : 2 ^ (n + 1) - O.rank (emb (flipAt u j)) < 2 ^ (n + 1) - O.rank (emb u) := by
          rw [hemb_flip]; have := O.rank_lt (flipAt (emb u) (i.succAbove j)); omega
        change expSteps O (flipAt (emb u) (i.succAbove j)) = expSteps O' (flipAt u j)
        rw [← hemb_flip]
        exact ih (flipAt u j) hlt_m (lt_trans hgt (by rwa [hemb_flip]))
  let v' : Cube n := fun j => flipAt v i (i.succAbove j)
  have hv'_emb : emb v' = flipAt v i := by
    funext k; refine i.succAboveCases ?_ ?_ k
    · rw [hemb_i, flipAt_self]
    · intro j; rw [hemb_ne]
  have h1 : expSteps O v = 1 + expSteps O (flipAt v i) := by
    rw [expSteps_bellman_bin O (by rw [hd]; norm_num), hi]; simp
  rw [h1, ← hv'_emb, hmatch v' (by rw [hv'_emb]; exact O.rank_mono v i htrue)]
  linarith [hB O' v']

/-! ### Exact small-dimension bounds `n = 0, 1, 2, 3` -/

lemma bound_n0 (O : AUSO 0) (v : Cube 0) : expSteps O v ≤ 1 := by
  have h0 : (outIdx O v).card = 0 := by simp [outIdx]
  rw [expSteps_zero_of_card_zero O h0]; norm_num

lemma bound_n1 (O : AUSO 1) (v : Cube 1) : expSteps O v ≤ 1 := by
  by_cases h0 : (outIdx O v).card = 0
  · rw [expSteps_zero_of_card_zero O h0]; norm_num
  have h1 : (outIdx O v).card = 1 := by
    have := Finset.card_le_univ (outIdx O v); simp at this; omega
  linarith [expSteps_degree_one_le' O v h1 0 (fun O' v' => by
    have hz : (outIdx O' v').card = 0 := by simp [outIdx]
    rw [expSteps_zero_of_card_zero O' hz])]

lemma bound_n2 (O : AUSO 2) (v : Cube 2) : expSteps O v ≤ 2 := by
  have hbij := outIdx_bijective O
  obtain ⟨sink, hsink⟩ := hbij.2 ∅
  have hsink0 : (outIdx O sink).card = 0 := by rw [hsink]; simp
  have hEsink : expSteps O sink = 0 := expSteps_zero_of_card_zero O hsink0
  have hnb : ∀ i : Fin 2, O.orient (flipAt sink i) i = true := fun i => by
    have hf : O.orient sink i = false := by
      by_contra ht
      have hti : O.orient sink i = true := by cases h' : O.orient sink i <;> simp_all
      have hm : i ∈ outIdx O sink := Finset.mem_filter.mpr ⟨Finset.mem_univ _, hti⟩
      rw [hsink] at hm; exact Finset.notMem_empty _ hm
    rw [O.consistent, hf]; rfl
  let u0 : Cube 2 := flipAt sink 0
  let u1 : Cube 2 := flipAt sink 1
  let opp : Cube 2 := flipAt u0 1
  have hopp_eq : opp = flipAt u1 0 := by
    funext k; fin_cases k <;> simp [opp, u0, u1, flipAt]
  have hne01 : u0 ≠ u1 := fun h => by
    have := congrFun h 0; simp [u0, u1, flipAt] at this
  have hne0s : u0 ≠ sink := fun h => by have := congrFun h 0; simp [u0, flipAt] at this
  have hne1s : u1 ≠ sink := fun h => by have := congrFun h 1; simp [u1, flipAt] at this
  have hneos : opp ≠ sink := fun h => by have := congrFun h 0; simp [opp, u0, flipAt] at this
  have hneo0 : opp ≠ u0 := fun h => by have := congrFun h 1; simp [opp, u0, flipAt] at this
  have hneo1 : opp ≠ u1 := fun h => by have := congrFun h 0; simp [opp, u0, u1, flipAt] at this
  have hcases : ∀ x : Cube 2, x = sink ∨ x = u0 ∨ x = u1 ∨ x = opp := fun x => by
    by_cases h0 : x 0 = sink 0 <;> by_cases h1 : x 1 = sink 1
    · left; funext k; fin_cases k <;> assumption
    · right; right; left; funext k; fin_cases k
      · simp [u1, flipAt, h0]
      · simp [u1, flipAt]; cases hx : x 1 <;> cases hs : sink 1 <;> simp_all
    · right; left; funext k; fin_cases k
      · simp [u0, flipAt]; cases hx : x 0 <;> cases hs : sink 0 <;> simp_all
      · simp [u0, flipAt, h1]
    · right; right; right; funext k; fin_cases k
      · simp [opp, u0, flipAt]; cases hx : x 0 <;> cases hs : sink 0 <;> simp_all
      · simp [opp, u0, flipAt]; cases hx : x 1 <;> cases hs : sink 1 <;> simp_all
  have hd_pos : ∀ x : Cube 2, x ≠ sink → 1 ≤ (outIdx O x).card := fun x hx => by
    by_contra h0; push Not at h0
    have he : outIdx O x = ∅ := Finset.card_eq_zero.mp (by omega)
    exact hx (hbij.1 (he.trans hsink.symm))
  have hd_le2 : ∀ x : Cube 2, (outIdx O x).card ≤ 2 := fun x =>
    (Finset.card_le_univ _).trans_eq (by simp)
  have hdeg_one_step : ∀ (x : Cube 2) (i : Fin 2), (outIdx O x).card = 1 → i ∈ outIdx O x →
      expSteps O x = 1 + expSteps O (flipAt x i) := fun x i hc hi => by
    have hs : outIdx O x = {i} := by
      symm; exact Finset.eq_of_subset_of_card_le (Finset.singleton_subset_iff.mpr hi) (by rw [hc]; simp)
    rw [expSteps_bellman_bin O (by omega), hs]; simp
  have hdeg_two_step : ∀ x : Cube 2, (outIdx O x).card = 2 →
      expSteps O x = 1 + (expSteps O (flipAt x 0) + expSteps O (flipAt x 1)) / 2 := fun x hc => by
    have hall : outIdx O x = Finset.univ := Finset.eq_univ_of_card (outIdx O x) (by rw [hc]; simp)
    rw [expSteps_bellman_bin O (by omega), hall]; simp [Fin.sum_univ_two]
  have hu0_pos : (0 : Fin 2) ∈ outIdx O u0 := Finset.mem_filter.mpr ⟨Finset.mem_univ _, hnb 0⟩
  have hu1_pos : (1 : Fin 2) ∈ outIdx O u1 := Finset.mem_filter.mpr ⟨Finset.mem_univ _, hnb 1⟩
  have hnot_both2 : ∀ a b : Cube 2, a ≠ b → ¬ ((outIdx O a).card = 2 ∧ (outIdx O b).card = 2) :=
    fun a b hab ⟨ha, hb⟩ => hab (hbij.1 (by
      rw [Finset.eq_univ_of_card (outIdx O a) (by rw [ha]; simp),
          Finset.eq_univ_of_card (outIdx O b) (by rw [hb]; simp)]))
  have hAll : expSteps O sink ≤ 2 ∧ expSteps O u0 ≤ 2 ∧ expSteps O u1 ≤ 2 ∧ expSteps O opp ≤ 2 := by
    have h0b := hd_pos u0 hne0s; have h0u := hd_le2 u0
    have h1b := hd_pos u1 hne1s; have h1u := hd_le2 u1
    have hob := hd_pos opp hneos; have hou := hd_le2 opp
    interval_cases hd0 : (outIdx O u0).card
    · have hEu0 : expSteps O u0 = 1 := by
        rw [hdeg_one_step u0 0 hd0 hu0_pos, show flipAt u0 0 = sink from flipAt_invol sink 0, hEsink]; norm_num
      interval_cases hd1 : (outIdx O u1).card
      · have hEu1 : expSteps O u1 = 1 := by
          rw [hdeg_one_step u1 1 hd1 hu1_pos, show flipAt u1 1 = sink from flipAt_invol sink 1, hEsink]; norm_num
        have hEopp : expSteps O opp ≤ 2 := by
          interval_cases hdo : (outIdx O opp).card
          · obtain ⟨i, hi⟩ := Finset.card_eq_one.mp hdo
            have hmem : i ∈ outIdx O opp := hi ▸ Finset.mem_singleton_self i
            rw [hdeg_one_step opp i hdo hmem]
            fin_cases i
            · change 1 + expSteps O (flipAt opp 0) ≤ 2
              rw [show flipAt opp 0 = u1 by rw [hopp_eq, flipAt_invol], hEu1]; norm_num
            · change 1 + expSteps O (flipAt opp 1) ≤ 2
              rw [show flipAt opp 1 = u0 from flipAt_invol u0 1, hEu0]; norm_num
          · rw [hdeg_two_step opp hdo, show flipAt opp 0 = u1 by rw [hopp_eq, flipAt_invol],
              show flipAt opp 1 = u0 from flipAt_invol u0 1, hEu0, hEu1]; norm_num
        exact ⟨by linarith, by linarith, by linarith, hEopp⟩
      · have hdo : (outIdx O opp).card = 1 := by
          have := hnot_both2 u1 opp hneo1.symm; omega
        have hno0 : O.orient opp 0 = false := by
          have h1_0 : O.orient u1 0 = true := by
            have hall : outIdx O u1 = Finset.univ := Finset.eq_univ_of_card (outIdx O u1) (by rw [hd1]; simp)
            have hm : (0 : Fin 2) ∈ outIdx O u1 := by rw [hall]; exact Finset.mem_univ 0
            exact (Finset.mem_filter.mp hm).2
          rw [hopp_eq, O.consistent, h1_0]; rfl
        have hmem1 : (1 : Fin 2) ∈ outIdx O opp := by
          obtain ⟨i, hi⟩ := Finset.card_eq_one.mp hdo
          have hm := (Finset.mem_filter.mp (hi ▸ Finset.mem_singleton_self i)).2
          fin_cases i
          · simp [hno0] at hm
          · exact hi ▸ Finset.mem_singleton_self 1
        have hEopp : expSteps O opp = 2 := by
          rw [hdeg_one_step opp 1 hdo hmem1, show flipAt opp 1 = u0 from flipAt_invol u0 1, hEu0]; norm_num
        have hEu1 : expSteps O u1 = 2 := by
          rw [hdeg_two_step u1 hd1, show flipAt u1 0 = opp from hopp_eq.symm,
            show flipAt u1 1 = sink from flipAt_invol sink 1, hEopp, hEsink]; norm_num
        exact ⟨by linarith, by linarith, by linarith, by linarith⟩
    · have hd1 : (outIdx O u1).card = 1 := by
        have := hnot_both2 u0 u1 hne01; omega
      have hdo : (outIdx O opp).card = 1 := by
        have := hnot_both2 u0 opp hneo0.symm; omega
      have hEu1 : expSteps O u1 = 1 := by
        rw [hdeg_one_step u1 1 hd1 hu1_pos, show flipAt u1 1 = sink from flipAt_invol sink 1, hEsink]; norm_num
      have hno1 : O.orient opp 1 = false := by
        have h0_1 : O.orient u0 1 = true := by
          have hall : outIdx O u0 = Finset.univ := Finset.eq_univ_of_card (outIdx O u0) (by rw [hd0]; simp)
          have hm : (1 : Fin 2) ∈ outIdx O u0 := by rw [hall]; exact Finset.mem_univ 1
          exact (Finset.mem_filter.mp hm).2
        rw [O.consistent, h0_1]; rfl
      have hmem0 : (0 : Fin 2) ∈ outIdx O opp := by
        obtain ⟨i, hi⟩ := Finset.card_eq_one.mp hdo
        have hm := (Finset.mem_filter.mp (hi ▸ Finset.mem_singleton_self i)).2
        fin_cases i
        · exact hi ▸ Finset.mem_singleton_self 0
        · simp [hno1] at hm
      have hEopp : expSteps O opp = 2 := by
        rw [hdeg_one_step opp 0 hdo hmem0, show flipAt opp 0 = u1 by rw [hopp_eq, flipAt_invol], hEu1]; norm_num
      have hEu0 : expSteps O u0 = 2 := by
        rw [hdeg_two_step u0 hd0, show flipAt u0 0 = sink from flipAt_invol sink 0,
          show flipAt u0 1 = opp from rfl, hEopp, hEsink]; norm_num
      exact ⟨by linarith, by linarith, by linarith, by linarith⟩
  rcases hcases v with rfl | rfl | rfl | rfl
  · exact hAll.1
  · exact hAll.2.1
  · exact hAll.2.2.1
  · exact hAll.2.2.2

/-- Exact 15-line proof for `n = 3`: `expSteps O v ≤ 21/4 = 5.25 < (44/25)^3`. -/
lemma bound_n3 (O : AUSO 3) (v : Cube 3) : expSteps O v ≤ 21 / 4 := by
  let verts : List (Cube 3) := (Finset.univ : Finset (Cube 3)).toList.mergeSort (fun u w => decide (O.rank u ≤ O.rank w))
  have hperm : verts.Perm (Finset.univ : Finset (Cube 3)).toList := List.mergeSort_perm _ _
  have hlen : verts.length = 8 := by
    rw [hperm.length_eq, Finset.length_toList, Finset.card_univ]; simp [Cube]
  have hsorted : verts.Pairwise (fun u w => decide (O.rank u ≤ O.rank w) = true) :=
    List.pairwise_mergeSort (fun _ _ _ hab hbc => by
      simp only [decide_eq_true_eq] at hab hbc ⊢; exact le_trans hab hbc)
      (fun a b => by simp only [Bool.or_eq_true, decide_eq_true_eq]; exact le_total _ _) _
  let posOf : Cube 3 → ℕ := fun u => verts.idxOf u + 1
  have hpos_le : ∀ u, 1 ≤ posOf u ∧ posOf u ≤ 8 := fun u => by
    have hmem : u ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ u))
    have hi := List.idxOf_lt_length_of_mem hmem
    exact ⟨Nat.succ_pos _, by dsimp only [posOf]; rw [hlen] at hi; omega⟩
  have hpos_inj : Function.Injective posOf := fun u w h => by
    have hi : verts.idxOf u = verts.idxOf w := Nat.succ.inj h
    have hu : u ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ u))
    have hw : w ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ w))
    have := congrArg (fun idx => verts[idx]?) hi
    rw [List.getElem?_eq_getElem (List.idxOf_lt_length_of_mem hu),
      List.getElem?_eq_getElem (List.idxOf_lt_length_of_mem hw),
      List.getElem_idxOf, List.getElem_idxOf] at this
    exact Option.some.inj this
  have hpos_lt : ∀ u w, O.rank u < O.rank w → posOf u < posOf w := fun u w hr => by
    have hu : u ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ u))
    have hw : w ∈ verts := hperm.mem_iff.mpr (Finset.mem_toList.mpr (Finset.mem_univ w))
    have hiu := List.idxOf_lt_length_of_mem hu
    have hiw := List.idxOf_lt_length_of_mem hw
    by_contra hge
    have hle : verts.idxOf w ≤ verts.idxOf u := by dsimp only [posOf] at hge; omega
    rcases hle.eq_or_lt with heq | hlt
    · have : u = w := hpos_inj (congrArg Nat.succ heq.symm)
      subst this; exact lt_irrefl _ hr
    · have hp := List.pairwise_iff_getElem.mp hsorted _ _ hiw hiu hlt
      rw [List.getElem_idxOf, List.getElem_idxOf, decide_eq_true_eq] at hp
      exact not_le_of_gt hr hp
  have hin_pos : ∀ u : Cube 3, 2 ^ (3 - (outIdx O u).card) ≤ posOf u := fun u => by
    let F := Finset.univ.filter (fun w : Cube 3 => ∀ i ∈ outIdx O u, w i = u i)
    have hsub : F.image posOf ⊆ Finset.Icc 1 (posOf u) := by
      intro x hx; obtain ⟨w, hw, rfl⟩ := Finset.mem_image.mp hx
      refine Finset.mem_Icc.mpr ⟨(hpos_le w).1, ?_⟩
      by_cases hwu : w = u
      · rw [hwu]
      · exact (hpos_lt w u (in_face_rank_lt O u w (Finset.mem_filter.mp hw).2 hwu)).le
    have hle := Finset.card_le_card hsub
    rw [Finset.card_image_of_injective _ hpos_inj, card_subface, Nat.card_Icc] at hle
    omega
  have hout_pos : ∀ u : Cube 3, posOf u ≤ 9 - 2 ^ (outIdx O u).card := fun u => by
    let F := Finset.univ.filter (fun w : Cube 3 => ∀ i ∈ (outIdx O u)ᶜ, w i = u i)
    have hsub : F.image posOf ⊆ Finset.Icc (posOf u) 8 := by
      intro x hx; obtain ⟨w, hw, rfl⟩ := Finset.mem_image.mp hx
      refine Finset.mem_Icc.mpr ⟨?_, (hpos_le w).2⟩
      by_cases hwu : w = u
      · rw [hwu]
      · exact (hpos_lt u w (out_face_rank_gt O u w
          (fun i hi => (Finset.mem_filter.mp hw).2 i (Finset.mem_compl.mpr hi)) hwu)).le
    have hle := Finset.card_le_card hsub
    rw [Finset.card_image_of_injective _ hpos_inj, card_subface, Nat.card_Icc] at hle
    have hcard_c : (outIdx O u)ᶜ.card = 3 - (outIdx O u).card := by
      simp [Finset.card_compl, Fintype.card_fin]
    have hle3 : (outIdx O u).card ≤ 3 := (Finset.card_le_univ _).trans_eq (by simp)
    have hpow : 2 ^ (3 - (3 - (outIdx O u).card)) = 2 ^ (outIdx O u).card := by congr 1; omega
    rw [hcard_c, hpow] at hle
    have h2pos := Nat.one_le_two_pow (n := (outIdx O u).card)
    omega
  have hd_le3 : ∀ u : Cube 3, (outIdx O u).card ≤ 3 := fun u =>
    (Finset.card_le_univ _).trans_eq (by simp)
  have hnb_gt : ∀ u i, i ∈ outIdx O u → posOf u < posOf (flipAt u i) := fun u i hi =>
    hpos_lt u _ (O.rank_mono u i (Finset.mem_filter.mp hi).2)
  have hcard_d1_le3 : (Finset.univ.filter (fun u : Cube 3 => (outIdx O u).card = 1)).card ≤ 3 := by
    have hsub : (Finset.univ.filter (fun u : Cube 3 => (outIdx O u).card = 1)).image (outIdx O) ⊆
        (Finset.univ : Finset (Fin 3)).powersetCard 1 := by
      intro S hS; obtain ⟨u, hu, rfl⟩ := Finset.mem_image.mp hS
      exact Finset.mem_powersetCard.mpr ⟨Finset.subset_univ _, (Finset.mem_filter.mp hu).2⟩
    have := Finset.card_le_card hsub
    rwa [Finset.card_image_of_injective _ (outIdx_bijective O).1, Finset.card_powersetCard,
      Finset.card_fin, Nat.choose_one_right] at this
  have hpos_surj : ∀ i, 1 ≤ i → i ≤ 8 → ∃ u, posOf u = i := fun i h1 h8 => by
    have hcard : (Finset.univ.image posOf).card = 8 := by
      rw [Finset.card_image_of_injective _ hpos_inj, Finset.card_univ]; simp [Cube]
    have hsub : Finset.univ.image posOf ⊆ Finset.Icc 1 8 := by
      intro x hx; obtain ⟨u, _, rfl⟩ := Finset.mem_image.mp hx; exact Finset.mem_Icc.mpr (hpos_le u)
    have heq := Finset.eq_of_subset_of_card_le hsub (by rw [hcard, Nat.card_Icc])
    obtain ⟨u, _, hu⟩ := Finset.mem_image.mp (heq ▸ Finset.mem_Icc.mpr ⟨h1, h8⟩)
    exact ⟨u, hu⟩
  have hpos_d : ∀ u : Cube 3,
      (posOf u = 8 → (outIdx O u).card = 0) ∧
      (posOf u = 7 → (outIdx O u).card = 1) ∧
      (posOf u = 6 → (outIdx O u).card = 1) ∧
      (posOf u = 5 → (outIdx O u).card = 1 ∨ (outIdx O u).card = 2) ∧
      (posOf u = 4 → (outIdx O u).card = 1 ∨ (outIdx O u).card = 2) ∧
      (posOf u = 3 → (outIdx O u).card = 2) ∧
      (posOf u = 2 → (outIdx O u).card = 2) ∧
      (posOf u = 1 → (outIdx O u).card = 3) := by
    intro u
    have h1 := hin_pos u; have h2 := hout_pos u; have h3 := hd_le3 u
    interval_cases hd : (outIdx O u).card <;> norm_num at h1 h2 <;>
      refine ⟨fun _ => by omega, fun _ => by omega, fun _ => by omega, fun _ => by omega,
        fun _ => by omega, fun _ => by omega, fun _ => by omega, fun _ => by omega⟩
  have hE8 : ∀ u, posOf u = 8 → expSteps O u = 0 := fun u hu =>
    expSteps_zero_of_card_zero O ((hpos_d u).1 hu)
  have hE7 : ∀ u, posOf u = 7 → expSteps O u ≤ 1 := fun u hu => by
    have hd := (hpos_d u).2.1 hu
    rw [expSteps_bellman_bin O (by omega), hd]
    have hs : ∑ i ∈ outIdx O u, expSteps O (flipAt u i) ≤ 0 := by
      refine Finset.sum_nonpos fun i hi => ?_
      have hp := hnb_gt u i hi; have hle := (hpos_le (flipAt u i)).2
      rw [hE8 _ (by omega)]
    norm_num; linarith
  have hE6 : ∀ u, posOf u = 6 → expSteps O u ≤ 2 := fun u hu => by
    have hd := (hpos_d u).2.2.1 hu
    rw [expSteps_bellman_bin O (by omega), hd]
    have hs : ∑ i ∈ outIdx O u, expSteps O (flipAt u i) ≤ 1 := by
      obtain ⟨i, hi⟩ := Finset.card_eq_one.mp hd
      rw [hi, Finset.sum_singleton]
      have hp := hnb_gt u i (hi ▸ Finset.mem_singleton_self i)
      have hle := (hpos_le (flipAt u i)).2
      by_cases h7 : posOf (flipAt u i) = 7
      · exact hE7 _ h7
      · rw [hE8 _ (by omega)]; norm_num
    norm_num; linarith
  have havg2 : ∀ (u : Cube 3) (k : ℕ) (a b : ℝ),
      posOf u = k - 1 → (outIdx O u).card = 2 → a ≥ b → b ≥ 0 →
      (∀ w, posOf w = k → expSteps O w ≤ a) →
      (∀ w, k < posOf w → expSteps O w ≤ b) →
      expSteps O u ≤ 1 + (a + b) / 2 := by
    intro u k a b hpk hd hab hb0 ha hb
    rw [expSteps_bellman_bin O (by omega), hd]
    obtain ⟨i, j, hij, hs⟩ := Finset.card_eq_two.mp hd
    rw [hs, Finset.sum_pair hij]
    have hpi : k ≤ posOf (flipAt u i) := by
      have := hnb_gt u i (hs ▸ Finset.mem_insert_self _ _); omega
    have hpj : k ≤ posOf (flipAt u j) := by
      have := hnb_gt u j (hs ▸ Finset.mem_insert_of_mem (Finset.mem_singleton_self _)); omega
    have hne : posOf (flipAt u i) ≠ posOf (flipAt u j) := fun he => by
      have := hpos_inj he
      have := congrFun this i; simp [flipAt, hij] at this
    by_cases hi : posOf (flipAt u i) = k
    · have hj : k < posOf (flipAt u j) := by omega
      have := ha _ hi; have := hb _ hj; norm_num; linarith
    · have := hb _ (by omega : k < posOf (flipAt u i))
      by_cases hj : posOf (flipAt u j) = k
      · have := ha _ hj; norm_num; linarith
      · have := hb _ (by omega : k < posOf (flipAt u j)); norm_num; linarith
  have hE5_le3 : ∀ u, posOf u = 5 → expSteps O u ≤ 3 := fun u hu => by
    rcases (hpos_d u).2.2.2.1 hu with h1 | h2
    · rw [expSteps_bellman_bin O (by omega), h1]
      obtain ⟨i, hi⟩ := Finset.card_eq_one.mp h1
      rw [hi, Finset.sum_singleton]
      have hp := hnb_gt u i (hi ▸ Finset.mem_singleton_self i)
      have hle := (hpos_le (flipAt u i)).2
      have h6 : expSteps O (flipAt u i) ≤ 2 := by
        by_cases h6' : posOf (flipAt u i) = 6
        · exact hE6 _ h6'
        · by_cases h7' : posOf (flipAt u i) = 7
          · linarith [hE7 _ h7']
          · rw [hE8 _ (by omega)]; norm_num
      norm_num; linarith
    · have h := havg2 u 6 2 1 (by omega) h2 (by norm_num) (by norm_num) hE6 (fun w hw => by
        have hle := (hpos_le w).2
        by_cases h7 : posOf w = 7
        · exact hE7 _ h7
        · rw [hE8 _ (by omega)]; norm_num)
      linarith
  have hnot_both_d1 : ∀ u5 u4, posOf u5 = 5 → posOf u4 = 4 →
      ¬ ((outIdx O u5).card = 1 ∧ (outIdx O u4).card = 1) := by
    intro u5 u4 h5 h4 ⟨hd5, hd4⟩
    obtain ⟨u6, h6⟩ := hpos_surj 6 (by norm_num) (by norm_num)
    obtain ⟨u7, h7⟩ := hpos_surj 7 (by norm_num) (by norm_num)
    let S : Finset (Cube 3) := {u4, u5, u6, u7}
    have hsub : S ⊆ Finset.univ.filter (fun u : Cube 3 => (outIdx O u).card = 1) := by
      intro w hw; refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
      simp only [S, Finset.mem_insert, Finset.mem_singleton] at hw
      rcases hw with h | h | h | h <;> rw [h]
      · exact hd4
      · exact hd5
      · exact (hpos_d u6).2.2.1 h6
      · exact (hpos_d u7).2.1 h7
    have hcard4 : S.card = 4 := by
      have hn1 : u4 ≠ u5 := fun h => by rw [h, h5] at h4; omega
      have hn2 : u4 ≠ u6 := fun h => by rw [h, h6] at h4; omega
      have hn3 : u4 ≠ u7 := fun h => by rw [h, h7] at h4; omega
      have hn4 : u5 ≠ u6 := fun h => by rw [h, h6] at h5; omega
      have hn5 : u5 ≠ u7 := fun h => by rw [h, h7] at h5; omega
      have hn6 : u6 ≠ u7 := fun h => by rw [h, h7] at h6; omega
      simp [S, hn1, hn2, hn3, hn4, hn5, hn6]
    have := Finset.card_le_card hsub; omega
  have hE_ge6 : ∀ w, 6 ≤ posOf w → expSteps O w ≤ 2 := fun w hw => by
    have hle := (hpos_le w).2
    interval_cases hp : posOf w
    · exact hE6 w hp
    · linarith [hE7 w hp]
    · rw [hE8 w hp]; norm_num
  have hE4 : ∀ u, posOf u = 4 → expSteps O u ≤ 7 / 2 := fun u hu => by
    obtain ⟨u5, h5⟩ := hpos_surj 5 (by norm_num) (by norm_num)
    rcases (hpos_d u).2.2.2.2.1 hu with h1 | h2
    · have h5_2 : (outIdx O u5).card = 2 :=
        ((hpos_d u5).2.2.2.1 h5).resolve_left fun hd5 => hnot_both_d1 u5 u h5 hu ⟨hd5, h1⟩
      have hE5' : expSteps O u5 ≤ 5 / 2 := by
        have h := havg2 u5 6 2 1 (by omega) h5_2 (by norm_num) (by norm_num) hE6 (fun w hw => by
          have hle := (hpos_le w).2
          by_cases h7 : posOf w = 7
          · exact hE7 _ h7
          · rw [hE8 _ (by omega)]; norm_num)
        linarith
      rw [expSteps_bellman_bin O (by omega), h1]
      obtain ⟨i, hi⟩ := Finset.card_eq_one.mp h1
      rw [hi, Finset.sum_singleton]
      have hp := hnb_gt u i (hi ▸ Finset.mem_singleton_self i)
      have hle : expSteps O (flipAt u i) ≤ 5 / 2 := by
        by_cases he : posOf (flipAt u i) = 5
        · rwa [hpos_inj (he.trans h5.symm)]
        · linarith [hE_ge6 (flipAt u i) (by omega)]
      norm_num; linarith
    · have h := havg2 u 5 3 2 (by omega) h2 (by norm_num) (by norm_num) hE5_le3 hE_ge6
      linarith
  have hE_ge5 : ∀ w, 5 ≤ posOf w → expSteps O w ≤ 3 := fun w hw => by
    by_cases h5 : posOf w = 5
    · exact hE5_le3 w h5
    · linarith [hE_ge6 w (by omega)]
  have hE3 : ∀ u, posOf u = 3 → expSteps O u ≤ 17 / 4 := fun u hu => by
    have h := havg2 u 4 (7 / 2) 3 (by omega) ((hpos_d u).2.2.2.2.2.1 hu) (by norm_num) (by norm_num) hE4 hE_ge5
    linarith
  have hE_ge4 : ∀ w, 4 ≤ posOf w → expSteps O w ≤ 7 / 2 := fun w hw => by
    by_cases h4 : posOf w = 4
    · exact hE4 w h4
    · linarith [hE_ge5 w (by omega)]
  have hE2 : ∀ u, posOf u = 2 → expSteps O u ≤ 39 / 8 := fun u hu => by
    have h := havg2 u 3 (17 / 4) (7 / 2) (by omega) ((hpos_d u).2.2.2.2.2.2.1 hu) (by norm_num) (by norm_num) hE3 hE_ge4
    linarith
  have hE_ge3 : ∀ w, 3 ≤ posOf w → expSteps O w ≤ 17 / 4 := fun w hw => by
    by_cases h3 : posOf w = 3
    · exact hE3 w h3
    · linarith [hE_ge4 w (by omega)]
  have hE1 : ∀ u, posOf u = 1 → expSteps O u ≤ 21 / 4 := fun u hu => by
    have hd := (hpos_d u).2.2.2.2.2.2.2 hu
    rw [expSteps_bellman_bin O (by omega), hd]
    have hall : outIdx O u = Finset.univ := Finset.eq_univ_of_card (outIdx O u) (by rw [hd]; simp)
    rw [hall, Fin.sum_univ_three]
    have hge : ∀ i : Fin 3, 2 ≤ posOf (flipAt u i) := fun i => by
      have hm : i ∈ outIdx O u := by rw [hall]; exact Finset.mem_univ i
      have := hnb_gt u i hm; omega
    have hne : ∀ i j : Fin 3, i ≠ j → posOf (flipAt u i) ≠ posOf (flipAt u j) := fun i j hij he => by
      have := congrFun (hpos_inj he) i; simp [flipAt, hij] at this
    have hbound_triple : ∀ a b c : ℕ, 2 ≤ a → 2 ≤ b → 2 ≤ c → a ≠ b → a ≠ c → b ≠ c →
        (if a = 2 then (39 / 8 : ℝ) else if a = 3 then 17 / 4 else 7 / 2) +
        (if b = 2 then 39 / 8 else if b = 3 then 17 / 4 else 7 / 2) +
        (if c = 2 then 39 / 8 else if c = 3 then 17 / 4 else 7 / 2) ≤ 39 / 8 + 17 / 4 + 7 / 2 := by
      intro a b c ha hb hc hab hac hbc
      split_ifs <;> first | omega | norm_num
    have hpt : ∀ i : Fin 3, expSteps O (flipAt u i) ≤
        (if posOf (flipAt u i) = 2 then (39 / 8 : ℝ)
         else if posOf (flipAt u i) = 3 then 17 / 4 else 7 / 2) := fun i => by
      split_ifs with h2 h3
      · exact hE2 _ h2
      · exact hE3 _ h3
      · exact hE_ge4 _ (by have := hge i; omega)
    have htr := hbound_triple _ _ _ (hge 0) (hge 1) (hge 2)
      (hne 0 1 (by decide)) (hne 0 2 (by decide)) (hne 1 2 (by decide))
    norm_num; linarith [hpt 0, hpt 1, hpt 2, htr]
  have hp1 := (hpos_le v).1; have hp2 := (hpos_le v).2
  interval_cases h : posOf v
  · exact hE1 v h
  · linarith [hE2 v h]
  · linarith [hE3 v h]
  · linarith [hE4 v h]
  · linarith [hE5_le3 v h]
  · linarith [hE6 v h]
  · linarith [hE7 v h]
  · rw [hE8 v h]; norm_num

/-! ### Binary specialization of `grid_suffix_entropy` with `t0 = 1/2` -/

private lemma binary_suffix_half {n : ℕ} (O : AUSO n) (v : Cube n) (hd : (outIdx O v).card ≠ 0) :
    ∃ (x : Cube n → ℝ),
      (∀ u, 0 ≤ x u) ∧
      x v = 1 / ((outIdx O v).card : ℝ) / sHalf ∧
      (∀ u, O.rank v < O.rank u → outIdx O v ⊆ outIdx O u → x u = 0) ∧
      (∀ u, u ≠ v → O.rank u ≤ O.rank v → x u = 0) ∧
      expSteps O v = sHalf * ∑ u ∈ Finset.univ.filter (fun u => (outIdx O u).card ≠ 0),
        ((outIdx O u).card : ℝ) * x u ∧
      cHalf * expSteps O v +
        sHalf * Real.log (((outIdx O v).card : ℝ) * sHalf + 1) -
        sHalf * Real.log (sHalf + 1) ≤
      sHalf * ∑ u ∈ Finset.univ.filter (fun u => (outIdx O u).card ≠ 0),
        ((2 + x u) * Real.log (1 + x u) - x u * Real.log (x u)) := by
  have hvs : totalOutdeg (ofBinaryAUSO O) (toGrid v) ≠ 0 := by rwa [totalOutdeg_ofBinary]
  have hpair : ∀ a b : ℝ, 0 < a → 0 < b →
      cHalf * a - sHalf * (a * Real.log (a / b)) ≤ (sK 2 / Real.log 2) * bh a b := by
    intro a b ha hb
    rw [sK_two, div_self (Real.log_pos (by norm_num)).ne', one_mul]
    exact bh_edge_half ha hb
  obtain ⟨posOf, x', _, _, _, _, _, hx_bnd, hxv, hunr, hExp_x, hred⟩ :=
    grid_suffix_entropy (k := 2) (by norm_num) (ofBinaryAUSO O) (toGrid v) hvs sHalf_pos hpair
  let x : Cube n → ℝ := fun u => x' (posOf (toGrid u))
  have hsum_eq : ∀ g : Grid 2 n → ℝ,
      ∑ u ∈ Finset.univ.filter (fun u : Grid 2 n => totalOutdeg (ofBinaryAUSO O) u ≠ 0), g u =
      ∑ u ∈ Finset.univ.filter (fun u : Cube n => (outIdx O u).card ≠ 0), g (toGrid u) := fun g => by
    symm
    refine Finset.sum_bij (fun u _ => toGrid u) ?_ ?_ ?_ ?_
    · intro u hu; refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
      rw [totalOutdeg_ofBinary]; exact (Finset.mem_filter.mp hu).2
    · intro u₁ _ u₂ _ h; funext i; exact boolToFin2.injective (congrFun h i)
    · intro u hu
      refine ⟨ofGrid u, Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩, by
        funext i; simp [toGrid, ofGrid]⟩
      have htg : toGrid (ofGrid u) = u := by funext i; simp [toGrid, ofGrid]
      rw [← totalOutdeg_ofBinary, htg]; exact (Finset.mem_filter.mp hu).2
    · intro _ _; rfl
  refine ⟨x, fun u => (hx_bnd _).1, ?_, fun u hlt hsub => (coface_excluded O hlt hsub).elim,
    fun u huv hru => hunr (toGrid u) (fun h => huv (by
      funext i; have := congrFun h i; dsimp only [toGrid] at this; exact boolToFin2.injective this))
      (by
        change O.rank (ofGrid (toGrid u)) ≤ O.rank (ofGrid (toGrid v))
        have hu : ofGrid (toGrid u) = u := by funext i; simp [ofGrid, toGrid]
        have hv : ofGrid (toGrid v) = v := by funext i; simp [ofGrid, toGrid]
        rwa [hu, hv]), ?_, ?_⟩
  · dsimp only [x]; rw [hxv, totalOutdeg_ofBinary]; ring
  · rw [← expSteps_ofBinaryAUSO, hExp_x, hsum_eq]
    congr 1; exact Finset.sum_congr rfl fun u _ => by rw [totalOutdeg_ofBinary]
  · rw [show KaryAUSO.expSteps (ofBinaryAUSO O) (toGrid v) = expSteps O v from
      KaryAUSO.expSteps_ofBinaryAUSO O v] at hred
    rw [totalOutdeg_ofBinary, hsum_eq] at hred
    have hlog : Real.log (((outIdx O v).card : ℝ) * sHalf + 1) - Real.log (sHalf + 1) =
        Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) := by
      have hp1 : 0 < ((outIdx O v).card : ℝ) * sHalf + 1 := by linarith [mul_nonneg (Nat.cast_nonneg (outIdx O v).card) sHalf_pos.le]
      have hp2 : 0 < sHalf + 1 := by linarith [sHalf_pos]
      exact (Real.log_div hp1.ne' hp2.ne').symm
    rw [← hlog] at hred; linarith

private lemma binary_th_ineq {n : ℕ} (O : AUSO n) (v : Cube n) (hd : (outIdx O v).card ≠ 0)
    (th : ℝ) :
    ∃ (x : Cube n → ℝ),
      (∀ u, 0 ≤ x u) ∧
      x v = 1 / ((outIdx O v).card : ℝ) / sHalf ∧
      th * expSteps O v ≤
        sHalf * (∑ u ∈ Finset.univ.filter (fun u => (outIdx O u).card ≠ 0),
          ((2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
            (cHalf - th) * ((outIdx O u).card : ℝ) * x u)) -
        sHalf * Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) := by
  obtain ⟨x, hxnn, hxv, _, _, hExp, hred⟩ := binary_suffix_half O v hd
  refine ⟨x, hxnn, hxv, ?_⟩
  let S := Finset.univ.filter (fun u : Cube n => (outIdx O u).card ≠ 0)
  rw [Finset.sum_sub_distrib]
  have hsub : sHalf * ∑ u ∈ S, (cHalf - th) * ((outIdx O u).card : ℝ) * x u =
      (cHalf - th) * expSteps O v := by
    rw [hExp, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
    exact Finset.sum_congr rfl fun u _ => by ring
  have hlog : Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) =
      Real.log (((outIdx O v).card : ℝ) * sHalf + 1) - Real.log (sHalf + 1) := by
    have hp1 : 0 < ((outIdx O v).card : ℝ) * sHalf + 1 := by
      linarith [mul_nonneg (Nat.cast_nonneg (outIdx O v).card) sHalf_pos.le]
    exact Real.log_div hp1.ne' (by linarith [sHalf_pos])
  rw [mul_sub, hsub, hlog]; linarith

private lemma binary_th_ineq_coface {n : ℕ} (O : AUSO n) (v : Cube n) (hd : (outIdx O v).card ≠ 0)
    (th : ℝ) :
    ∃ (x : Cube n → ℝ),
      (∀ u, 0 ≤ x u) ∧
      x v = 1 / ((outIdx O v).card : ℝ) / sHalf ∧
      th * expSteps O v ≤
        sHalf * (∑ u ∈ Finset.univ.filter (fun u =>
            (outIdx O u).card ≠ 0 ∧ ¬ (outIdx O v ⊂ outIdx O u)),
          ((2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
            (cHalf - th) * ((outIdx O u).card : ℝ) * x u)) -
        sHalf * Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) := by
  obtain ⟨x, hxnn, hxv, _, hunr, hExp, hred⟩ := binary_suffix_half O v hd
  let S := Finset.univ.filter (fun u : Cube n => (outIdx O u).card ≠ 0)
  let T := Finset.univ.filter (fun u : Cube n =>
    (outIdx O u).card ≠ 0 ∧ ¬ (outIdx O v ⊂ outIdx O u))
  have hzero : ∀ u ∈ S, u ∉ T → x u = 0 := by
    intro u hu hnt
    have hss : outIdx O v ⊂ outIdx O u := by
      simp only [T, Finset.mem_filter, Finset.mem_univ, true_and, not_and, not_not] at hnt
      exact hnt (Finset.mem_filter.mp hu).2
    have hne : u ≠ v := fun h => hss.ne (congrArg (outIdx O) h.symm)
    by_contra hnz
    have hgt : O.rank v < O.rank u := by
      by_contra hle; exact hnz (hunr u hne (by omega))
    exact coface_excluded O hgt hss.subset
  have hsum_drop : ∑ u ∈ S, ((2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
        (cHalf - th) * ((outIdx O u).card : ℝ) * x u) =
      ∑ u ∈ T, ((2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
        (cHalf - th) * ((outIdx O u).card : ℝ) * x u) := by
    symm; refine Finset.sum_subset (fun u hu => Finset.mem_filter.mpr
      ⟨Finset.mem_univ _, (Finset.mem_filter.mp hu).2.1⟩) fun u hu hnt => ?_
    rw [hzero u hu hnt]; simp
  refine ⟨x, hxnn, hxv, ?_⟩
  rw [← hsum_drop, Finset.sum_sub_distrib]
  have hsub : sHalf * ∑ u ∈ S, (cHalf - th) * ((outIdx O u).card : ℝ) * x u =
      (cHalf - th) * expSteps O v := by
    rw [hExp, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
    exact Finset.sum_congr rfl fun u _ => by ring
  have hlog : Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) =
      Real.log (((outIdx O v).card : ℝ) * sHalf + 1) - Real.log (sHalf + 1) := by
    have hp1 : 0 < ((outIdx O v).card : ℝ) * sHalf + 1 := by
      linarith [mul_nonneg (Nat.cast_nonneg (outIdx O v).card) sHalf_pos.le]
    exact Real.log_div hp1.ne' (by linarith [sHalf_pos])
  rw [mul_sub, hsub, hlog]; linarith

/-- Exact count of vertices of degree `d` NOT strictly containing `outIdx O v`. -/
private lemma card_deg_no_superset {n : ℕ} (O : AUSO n) (v : Cube n) (d : ℕ) :
    (Finset.univ.filter (fun u : Cube n =>
      (outIdx O u).card = d ∧ ¬ (outIdx O v ⊂ outIdx O u))).card =
    Nat.choose n d - (if (outIdx O v).card < d then Nat.choose (n - (outIdx O v).card) (d - (outIdx O v).card) else 0) := by
  let hbij := outIdx_bijective O
  let S0 := outIdx O v
  let A := Finset.univ.filter (fun u : Cube n => (outIdx O u).card = d ∧ ¬ (S0 ⊂ outIdx O u))
  let B := Finset.univ.filter (fun S : Finset (Fin n) => S.card = d ∧ ¬ (S0 ⊂ S))
  have heq_card : A.card = B.card :=
    Finset.card_bij (fun u _ => outIdx O u)
      (fun u hu => Finset.mem_filter.mpr ⟨Finset.mem_univ _, (Finset.mem_filter.mp hu).2⟩)
      (fun _ _ _ _ h => hbij.1 h)
      (fun S hS => by
        obtain ⟨u, hu⟩ := hbij.2 S
        exact ⟨u, Finset.mem_filter.mpr ⟨Finset.mem_univ _, by rw [hu]; exact (Finset.mem_filter.mp hS).2⟩, hu⟩)
  rw [heq_card]
  let All := (Finset.univ : Finset (Fin n)).powersetCard d
  let Sup := All.filter (fun S => S0 ⊂ S)
  have hB : B = All \ Sup := by
    ext S; simp only [B, All, Sup, Finset.mem_filter, Finset.mem_univ, true_and,
      Finset.mem_powersetCard, Finset.subset_univ, Finset.mem_sdiff, not_and]
    exact ⟨fun ⟨h1, h2⟩ => ⟨h1, fun _ => h2⟩, fun ⟨h1, h2⟩ => ⟨h1, h2 h1⟩⟩
  rw [hB, Finset.card_sdiff, Finset.inter_eq_left.mpr (Finset.filter_subset _ _),
    Finset.card_powersetCard, Finset.card_fin]
  congr 1
  split_ifs with hlt
  · have hbij2 : Sup.card = (S0ᶜ.powersetCard (d - S0.card)).card := by
      refine Finset.card_bij (fun S _ => S \ S0) ?_ ?_ ?_
      · intro S hS
        have hm := Finset.mem_filter.mp hS
        have hcd := (Finset.mem_powersetCard.mp hm.1).2
        refine Finset.mem_powersetCard.mpr ⟨fun i hi => Finset.mem_compl.mpr (Finset.mem_sdiff.mp hi).2, ?_⟩
        rw [Finset.card_sdiff, Finset.inter_eq_left.mpr hm.2.subset, hcd]
      · intro S₁ hS₁ S₂ hS₂ heq
        have h1 := (Finset.mem_filter.mp hS₁).2.subset
        have h2 := (Finset.mem_filter.mp hS₂).2.subset
        calc S₁ = (S₁ \ S0) ∪ S0 := (Finset.sdiff_union_of_subset h1).symm
          _ = (S₂ \ S0) ∪ S0 := by rw [heq]
          _ = S₂ := Finset.sdiff_union_of_subset h2
      · intro T hT
        have hm := Finset.mem_powersetCard.mp hT
        have hdisj : Disjoint T S0 := Finset.disjoint_left.mpr fun i hiT hiS =>
          (Finset.mem_compl.mp (hm.1 hiT)) hiS
        refine ⟨T ∪ S0, Finset.mem_filter.mpr ⟨Finset.mem_powersetCard.mpr ⟨Finset.subset_univ _, by
          rw [Finset.card_union_of_disjoint hdisj, hm.2, Nat.sub_add_cancel hlt.le]⟩,
          Finset.ssubset_iff_subset_ne.mpr ⟨Finset.subset_union_right, fun he => by
            have hcd : (T ∪ S0).card = d := by
              rw [Finset.card_union_of_disjoint hdisj, hm.2, Nat.sub_add_cancel hlt.le]
            rw [← he] at hcd; have hS0 : S0.card = (outIdx O v).card := rfl; omega⟩⟩,
          Finset.union_sdiff_cancel_right hdisj⟩
    rw [hbij2, Finset.card_powersetCard, Finset.card_compl, Fintype.card_fin]
  · refine Finset.card_eq_zero.mpr (Finset.filter_eq_empty_iff.mpr fun S hS hss => ?_)
    have h1 := (Finset.mem_powersetCard.mp hS).2
    have h2 := Finset.card_lt_card hss
    have hS0 : S0.card = (outIdx O v).card := rfl
    omega

private lemma card_deg_eq {n : ℕ} (O : AUSO n) (d : ℕ) :
    (Finset.univ.filter (fun u : Cube n => (outIdx O u).card = d)).card = Nat.choose n d := by
  have hbij := outIdx_bijective O
  calc (Finset.univ.filter (fun u : Cube n => (outIdx O u).card = d)).card
      = ((Finset.univ : Finset (Fin n)).powersetCard d).card :=
          Finset.card_bij (fun u _ => outIdx O u)
            (fun u hu => Finset.mem_powersetCard.mpr ⟨Finset.subset_univ _, (Finset.mem_filter.mp hu).2⟩)
            (fun _ _ _ _ h => hbij.1 h)
            (fun S hS => by
              obtain ⟨u, hu⟩ := hbij.2 S
              exact ⟨u, Finset.mem_filter.mpr ⟨Finset.mem_univ _,
                hu ▸ (Finset.mem_powersetCard.mp hS).2⟩, hu⟩)
    _ = Nat.choose n d := by rw [Finset.card_powersetCard, Finset.card_fin]

/-! ### Closing `n = 4, 5, 6, 7` and `n ≥ 8` with explicit `c = 44/25 = 1.76` -/

lemma bound_n4_deg_ge2 (O : AUSO 4) (v : Cube 4) (hd : 2 ≤ (outIdx O v).card) :
    expSteps O v ≤ (44 / 25 : ℝ) ^ 4 := by
  have hle4 : (outIdx O v).card ≤ 4 := (Finset.card_le_univ _).trans_eq (by simp)
  have hSL := sHalf_bounds.1; have hSU := sHalf_bounds.2; have hCL := cHalf_bounds.1
  interval_cases hd0 : (outIdx O v).card
  · -- d0 = 2, th = 11/20, NO xlo needed!
    obtain ⟨x, hxnn, _, hth⟩ := binary_th_ineq_coface O v (by omega) (11 / 20)
    rw [hd0] at hth
    have hopen : (75867 / 250000 : ℝ) ≤ Real.log ((2 * sHalf + 1) / (sHalf + 1)) := by
      have hrat : (3497687 / 2582177 : ℝ) ≤ (2 * sHalf + 1) / (sHalf + 1) := by
        rw [div_le_div_iff₀ (by norm_num) (by linarith [sHalf_pos])]; nlinarith
      exact (le_log_direct 0 (3497687 / 2582177) (3497687 / 2582177) (75867 / 250000)
        (by norm_num) (by norm_num) (by norm_num)).trans (Real.log_le_log (by norm_num) hrat)
    let T := Finset.univ.filter (fun u : Cube 4 => (outIdx O u).card ≠ 0 ∧ ¬ (outIdx O v ⊂ outIdx O u))
    let f : Cube 4 → ℝ := fun u => (2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
      (cHalf - 11 / 20) * ((outIdx O u).card : ℝ) * x u
    let g : ℕ → ℝ := fun d => if d = 1 then 1.440941 else if d = 2 then 0.586317 else 0.259895
    have hpt : ∀ u ∈ T, f u ≤ g (outIdx O u).card := fun u hu => by
      have hm := (Finset.mem_filter.mp hu).2
      have hdu_le : (outIdx O u).card ≤ 4 := (Finset.card_le_univ _).trans_eq (Fintype.card_fin 4)
      have hnot4 : (outIdx O u).card ≠ 4 := fun h4 =>
        hm.2 (Finset.ssubset_iff_subset_ne.mpr
          ⟨by rw [Finset.eq_univ_of_card (outIdx O u) (by rw [h4, Fintype.card_fin])]; exact Finset.subset_univ _,
           fun he => by have := congrArg Finset.card he; omega⟩)
      have hpos : 0 < (outIdx O u).card := Nat.pos_of_ne_zero hm.1
      interval_cases hdu : (outIdx O u).card <;> dsimp only [f, g] <;> simp only [hdu]
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 18421 / 10000)
          (log_le_inv 1 (1 + 1 / (18421 / 10000)) (36842 / 28421) (216819 / 500000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 1 (1 + 18421 / 10000) (28421 / 20000) (16321 / 15625) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 6249 / 10000)
          (log_le_direct 1 (1 + 1 / (6249 / 10000)) (16249 / 12498) (95561 / 100000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_inv 1 (1 + 6249 / 10000) (20000 / 16249) (485447 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 1321 / 5000)
          (log_le_direct 2 (1 + 1 / (1321 / 5000)) (6321 / 5284) (1565489 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 1321 / 5000) (6321 / 5000) (5861 / 25000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · omega
    have hsum_le : ∑ u ∈ T, f u ≤ 4 * 1.440941 + 6 * 0.586317 + 2 * 0.259895 := by
      refine (Finset.sum_le_sum hpt).trans (le_of_eq ?_)
      rw [← Finset.sum_fiberwise_of_maps_to (s := T) (t := ({1, 2, 3} : Finset ℕ))
        (g := fun u => (outIdx O u).card) (fun u hu => by
          have hm := (Finset.mem_filter.mp hu).2
          have hle := (Finset.card_le_univ (outIdx O u)).trans_eq (Fintype.card_fin 4)
          have hnot4 : (outIdx O u).card ≠ 4 := fun h4 =>
            hm.2 (Finset.ssubset_iff_subset_ne.mpr
              ⟨by rw [Finset.eq_univ_of_card (outIdx O u) (by rw [h4, Fintype.card_fin])]; exact Finset.subset_univ _,
               fun he => by have := congrArg Finset.card he; omega⟩)
          simp only [Finset.mem_insert, Finset.mem_singleton]; omega)]
      have hcnt : ∀ d ∈ ({1, 2, 3} : Finset ℕ),
          (T.filter (fun u => (outIdx O u).card = d)).card =
          Nat.choose 4 d - (if 2 < d then Nat.choose 2 (d - 2) else 0) := fun d hd' => by
        have hcd := card_deg_no_superset O v d
        rw [hd0] at hcd; rw [← hcd]; congr 1; ext u
        simp only [T, Finset.mem_filter, Finset.mem_univ, true_and]
        exact ⟨fun h => ⟨h.2, h.1.2⟩, fun h => ⟨⟨by
          have : 0 < d := by simp only [Finset.mem_insert, Finset.mem_singleton] at hd'; omega
          omega, h.2⟩, h.1⟩⟩
      calc ∑ d ∈ ({1, 2, 3} : Finset ℕ), ∑ u ∈ T.filter (fun u => (outIdx O u).card = d), g (outIdx O u).card
          = ∑ d ∈ ({1, 2, 3} : Finset ℕ), ((T.filter (fun u => (outIdx O u).card = d)).card : ℝ) * g d :=
              Finset.sum_congr rfl fun d _ => by
                rw [Finset.sum_congr rfl fun u hu => by rw [(Finset.mem_filter.mp hu).2],
                  Finset.sum_const, nsmul_eq_mul]
        _ = 4 * 1.440941 + 6 * 0.586317 + 2 * 0.259895 := by
              rw [Finset.sum_congr rfl fun d hd' => by rw [hcnt d hd']]
              norm_num [g, Nat.choose]
    change (11 / 20 : ℝ) * expSteps O v ≤ sHalf * (∑ u ∈ T, f u) -
      sHalf * Real.log ((2 * sHalf + 1) / (sHalf + 1)) at hth
    norm_num at hsum_le ⊢
    nlinarith [sHalf_pos, hSL, hSU, hopen, hsum_le, hth,
      mul_le_mul_of_nonneg_left hsum_le sHalf_pos.le,
      mul_le_mul_of_nonneg_left hopen sHalf_pos.le]
  · -- d0 = 3, th = 1/2, with xlo = 30341/50000 at v!
    obtain ⟨x, hxnn, hxv, hth⟩ := binary_th_ineq_coface O v (by omega) (1 / 2)
    rw [hd0] at hth hxv
    have hopen : (267983 / 500000 : ℝ) ≤ Real.log ((3 * sHalf + 1) / (sHalf + 1)) := by
      have hrat : (26479183 / 15493062 : ℝ) ≤ (3 * sHalf + 1) / (sHalf + 1) := by
        rw [div_le_div_iff₀ (by norm_num) (by linarith [sHalf_pos])]; nlinarith
      exact (le_log_inv 1 (26479183 / 15493062) (30986124 / 26479183) (267983 / 500000)
        (by norm_num) (by norm_num) (by norm_num)).trans (Real.log_le_log (by norm_num) hrat)
    let T := Finset.univ.filter (fun u : Cube 4 => (outIdx O u).card ≠ 0 ∧ ¬ (outIdx O v ⊂ outIdx O u))
    let f : Cube 4 → ℝ := fun u => (2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
      (cHalf - 1 / 2) * ((outIdx O u).card : ℝ) * x u
    have hv_mem : v ∈ T := Finset.mem_filter.mpr ⟨Finset.mem_univ _, by omega, fun h => h.ne rfl⟩
    have hv_val : f v ≤ 0.018394 := by
      have hxge : (30341 / 50000 : ℝ) ≤ x v := by
        rw [hxv, div_div, le_div_iff₀ (by positivity)]; nlinarith
      dsimp only [f]; rw [hd0]
      exact f_le_of_xlo (by norm_num : (0 : ℝ) < 30341 / 50000) hxge
        (log_le_direct 1 (1 + 1 / (30341 / 50000)) (80341 / 60682) (973781 / 1000000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num; linarith)
        (log_le_inv 1 (1 + 30341 / 50000) (100000 / 80341) (237129 / 500000) (by norm_num) (by norm_num) (by norm_num))
        (le_log_direct (-1) (30341 / 50000) (30341 / 25000) (-124881 / 250000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num; linarith)
    let g : ℕ → ℝ := fun d => if d = 1 then 1.352646 else if d = 2 then 0.527348 else 0.223273
    have hpt : ∀ u ∈ T.erase v, f u ≤ g (outIdx O u).card := fun u hu => by
      have hm := (Finset.mem_filter.mp (Finset.mem_of_mem_erase hu)).2
      have hdu_le : (outIdx O u).card ≤ 4 := (Finset.card_le_univ _).trans_eq (Fintype.card_fin 4)
      have hnot4 : (outIdx O u).card ≠ 4 := fun h4 =>
        hm.2 (Finset.ssubset_iff_subset_ne.mpr
          ⟨by rw [Finset.eq_univ_of_card (outIdx O u) (by rw [h4, Fintype.card_fin])]; exact Finset.subset_univ _,
           fun he => by have := congrArg Finset.card he; omega⟩)
      have hpos : 0 < (outIdx O u).card := Nat.pos_of_ne_zero hm.1
      interval_cases hdu : (outIdx O u).card <;> dsimp only [f, g] <;> simp only [hdu]
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 1693 / 1000)
          (log_le_inv 1 (1 + 1 / (1693 / 1000)) (3386 / 2693) (232077 / 500000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 1 (1 + 1693 / 1000) (2693 / 2000) (15479 / 15625) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 1113 / 2000)
          (log_le_direct 1 (1 + 1 / (1113 / 2000)) (3113 / 2226) (64283 / 62500) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_inv 1 (1 + 1113 / 2000) (4000 / 3113) (11061 / 25000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 2261 / 10000)
          (log_le_direct 2 (1 + 1 / (2261 / 10000)) (12261 / 9044) (1690617 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 2261 / 10000) (12261 / 10000) (203839 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · omega
    have hsum_other : ∑ u ∈ T.erase v, f u ≤ 4 * 1.352646 + 6 * 0.527348 + 3 * 0.223273 := by
      refine (Finset.sum_le_sum hpt).trans (le_of_eq ?_)
      rw [← Finset.sum_fiberwise_of_maps_to (s := T.erase v) (t := ({1, 2, 3} : Finset ℕ))
        (g := fun u => (outIdx O u).card) (fun u hu => by
          have hm := (Finset.mem_filter.mp (Finset.mem_of_mem_erase hu)).2
          have hle := (Finset.card_le_univ (outIdx O u)).trans_eq (Fintype.card_fin 4)
          have hnot4 : (outIdx O u).card ≠ 4 := fun h4 =>
            hm.2 (Finset.ssubset_iff_subset_ne.mpr
              ⟨by rw [Finset.eq_univ_of_card (outIdx O u) (by rw [h4, Fintype.card_fin])]; exact Finset.subset_univ _,
               fun he => by have := congrArg Finset.card he; omega⟩)
          simp only [Finset.mem_insert, Finset.mem_singleton]; omega)]
      have hcnt : ∀ d ∈ ({1, 2, 3} : Finset ℕ),
          ((T.erase v).filter (fun u => (outIdx O u).card = d)).card =
          (Nat.choose 4 d - (if 3 < d then Nat.choose 1 (d - 3) else 0)) - (if d = 3 then 1 else 0) := fun d hd' => by
        have heq_f : T.filter (fun u => (outIdx O u).card = d) =
            Finset.univ.filter (fun u : Cube 4 => (outIdx O u).card = d ∧ ¬ (outIdx O v ⊂ outIdx O u)) := by
          ext u; simp only [T, Finset.mem_filter, Finset.mem_univ, true_and]
          exact ⟨fun h => ⟨h.2, h.1.2⟩, fun h => ⟨⟨by
            have : 0 < d := by simp only [Finset.mem_insert, Finset.mem_singleton] at hd'; omega
            omega, h.2⟩, h.1⟩⟩
        have hcd_all : (T.filter (fun u => (outIdx O u).card = d)).card =
            Nat.choose 4 d - (if 3 < d then Nat.choose 1 (d - 3) else 0) := by
          rw [heq_f, card_deg_no_superset O v d, hd0]
        rw [← hcd_all]
        have hfe : (T.erase v).filter (fun u => (outIdx O u).card = d) =
            (T.filter (fun u => (outIdx O u).card = d)).erase v := by
          ext u; simp [and_left_comm, and_comm]
        rw [hfe]
        by_cases h3 : d = 3
        · rw [if_pos h3, Finset.card_erase_of_mem (Finset.mem_filter.mpr ⟨hv_mem, h3 ▸ hd0⟩)]
        · rw [if_neg h3, Nat.sub_zero, Finset.erase_eq_of_notMem (by
            intro hm; exact h3 ((Finset.mem_filter.mp hm).2.symm.trans hd0))]
      calc ∑ d ∈ ({1, 2, 3} : Finset ℕ),
            ∑ u ∈ (T.erase v).filter (fun u => (outIdx O u).card = d), g (outIdx O u).card
          = ∑ d ∈ ({1, 2, 3} : Finset ℕ),
              (((T.erase v).filter (fun u => (outIdx O u).card = d)).card : ℝ) * g d :=
              Finset.sum_congr rfl fun d _ => by
                rw [Finset.sum_congr rfl fun u hu => by rw [(Finset.mem_filter.mp hu).2],
                  Finset.sum_const, nsmul_eq_mul]
        _ = 4 * 1.352646 + 6 * 0.527348 + 3 * 0.223273 := by
              rw [Finset.sum_congr rfl fun d hd' => by rw [hcnt d hd']]
              norm_num [g, Nat.choose]
    have hsum_le : ∑ u ∈ T, f u ≤ 0.018394 + (4 * 1.352646 + 6 * 0.527348 + 3 * 0.223273) := by
      rw [← Finset.add_sum_erase T f hv_mem]; linarith
    change (1 / 2 : ℝ) * expSteps O v ≤ sHalf * (∑ u ∈ T, f u) -
      sHalf * Real.log ((3 * sHalf + 1) / (sHalf + 1)) at hth
    norm_num at hsum_le ⊢
    nlinarith [sHalf_pos, hSL, hSU, hopen, hsum_le, hth,
      mul_le_mul_of_nonneg_left hsum_le sHalf_pos.le,
      mul_le_mul_of_nonneg_left hopen sHalf_pos.le]
  · -- d0 = 4, th = 47/100, with xlo = 45511/100000 at v!
    obtain ⟨x, hxnn, hxv, hth⟩ := binary_th_ineq O v (by omega) (47 / 100)
    rw [hd0] at hth hxv
    have hopen : (28979 / 40000 : ℝ) ≤ Real.log ((4 * sHalf + 1) / (sHalf + 1)) := by
      have hrat : (15986122 / 7746531 : ℝ) ≤ (4 * sHalf + 1) / (sHalf + 1) := by
        rw [div_le_div_iff₀ (by norm_num) (by linarith [sHalf_pos])]; nlinarith
      exact (le_log_direct 1 (15986122 / 7746531) (7993061 / 7746531) (28979 / 40000)
        (by norm_num) (by norm_num) (by norm_num)).trans (Real.log_le_log (by norm_num) hrat)
    let T := Finset.univ.filter (fun u : Cube 4 => (outIdx O u).card ≠ 0)
    let f : Cube 4 → ℝ := fun u => (2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
      (cHalf - 47 / 100) * ((outIdx O u).card : ℝ) * x u
    have hv_mem : v ∈ T := Finset.mem_filter.mpr ⟨Finset.mem_univ _, by omega⟩
    have hv_val : f v ≤ -0.296491 := by
      have hxge : (45511 / 100000 : ℝ) ≤ x v := by
        rw [hxv, div_div, le_div_iff₀ (by positivity)]; nlinarith
      dsimp only [f]; rw [hd0]
      exact f_le_of_xlo (by norm_num : (0 : ℝ) < 45511 / 100000) hxge
        (log_le_inv 2 (1 + 1 / (45511 / 100000)) (182044 / 145511) (581149 / 500000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num; linarith)
        (log_le_direct 0 (1 + 45511 / 100000) (145511 / 100000) (187541 / 500000) (by norm_num) (by norm_num) (by norm_num))
        (le_log_inv (-1) (45511 / 100000) (50000 / 45511) (-787217 / 1000000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num; linarith)
    let g : ℕ → ℝ := fun d => if d = 1 then 1.303083 else if d = 2 then 0.495053 else 0.203808
    have hpt : ∀ u ∈ T.erase v, f u ≤ g (outIdx O u).card := fun u hu => by
      have hne_v : u ≠ v := Finset.ne_of_mem_erase hu
      have hpos : 0 < (outIdx O u).card := Nat.pos_of_ne_zero (Finset.mem_filter.mp (Finset.mem_of_mem_erase hu)).2
      have hle := (Finset.card_le_univ (outIdx O u)).trans_eq (Fintype.card_fin 4)
      have hnot4 : (outIdx O u).card ≠ 4 := fun h4 => hne_v ((outIdx_bijective O).1 (by
        rw [Finset.eq_univ_of_card (outIdx O u) (by rw [h4, Fintype.card_fin]),
          Finset.eq_univ_of_card (outIdx O v) (by rw [hd0, Fintype.card_fin])]))
      interval_cases hdu : (outIdx O u).card <;> dsimp only [f, g] <;> simp only [hdu]
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 403 / 250)
          (log_le_inv 1 (1 + 1 / (403 / 250)) (806 / 653) (482641 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 1 (1 + 403 / 250) (653 / 500) (960117 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 5197 / 10000)
          (log_le_direct 1 (1 + 1 / (5197 / 10000)) (15197 / 10394) (1073017 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_inv 1 (1 + 5197 / 10000) (20000 / 15197) (209257 / 500000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 103 / 500)
          (log_le_direct 2 (1 + 1 / (103 / 500)) (603 / 412) (1767189 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 103 / 500) (603 / 500) (18731 / 100000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · omega
    have hsum_other : ∑ u ∈ T.erase v, f u ≤ 4 * 1.303083 + 6 * 0.495053 + 4 * 0.203808 := by
      refine (Finset.sum_le_sum hpt).trans (le_of_eq ?_)
      rw [← Finset.sum_fiberwise_of_maps_to (s := T.erase v) (t := ({1, 2, 3} : Finset ℕ))
        (g := fun u => (outIdx O u).card) (fun u hu => by
          have hne_v := Finset.ne_of_mem_erase hu
          have hpos := Nat.pos_of_ne_zero (Finset.mem_filter.mp (Finset.mem_of_mem_erase hu)).2
          have hle := (Finset.card_le_univ (outIdx O u)).trans_eq (Fintype.card_fin 4)
          have hnot4 : (outIdx O u).card ≠ 4 := fun h4 => hne_v ((outIdx_bijective O).1 (by
            rw [Finset.eq_univ_of_card (outIdx O u) (by rw [h4, Fintype.card_fin]),
              Finset.eq_univ_of_card (outIdx O v) (by rw [hd0, Fintype.card_fin])]))
          simp only [Finset.mem_insert, Finset.mem_singleton]; omega)]
      have hcnt : ∀ d ∈ ({1, 2, 3} : Finset ℕ),
          ((T.erase v).filter (fun u => (outIdx O u).card = d)).card = Nat.choose 4 d := fun d hd' => by
        rw [← card_deg_eq O d]; congr 1; ext u
        simp only [T, Finset.mem_filter, Finset.mem_erase, Finset.mem_univ, true_and]
        constructor
        · exact fun h => h.2
        · intro hdu
          refine ⟨⟨fun he => by rw [he, hd0] at hdu; simp only [Finset.mem_insert, Finset.mem_singleton] at hd'; omega, ?_⟩, hdu⟩
          simp only [Finset.mem_insert, Finset.mem_singleton] at hd'; omega
      calc ∑ d ∈ ({1, 2, 3} : Finset ℕ),
            ∑ u ∈ (T.erase v).filter (fun u => (outIdx O u).card = d), g (outIdx O u).card
          = ∑ d ∈ ({1, 2, 3} : Finset ℕ),
              (((T.erase v).filter (fun u => (outIdx O u).card = d)).card : ℝ) * g d :=
              Finset.sum_congr rfl fun d _ => by
                rw [Finset.sum_congr rfl fun u hu => by rw [(Finset.mem_filter.mp hu).2],
                  Finset.sum_const, nsmul_eq_mul]
        _ = 4 * 1.303083 + 6 * 0.495053 + 4 * 0.203808 := by
              rw [Finset.sum_congr rfl fun d hd' => by rw [hcnt d hd']]
              norm_num [g, Nat.choose]
    have hsum_le : ∑ u ∈ T, f u ≤ -0.296491 + (4 * 1.303083 + 6 * 0.495053 + 4 * 0.203808) := by
      rw [← Finset.add_sum_erase T f hv_mem]; linarith
    change (47 / 100 : ℝ) * expSteps O v ≤ sHalf * (∑ u ∈ T, f u) -
      sHalf * Real.log ((4 * sHalf + 1) / (sHalf + 1)) at hth
    norm_num at hsum_le ⊢
    nlinarith [sHalf_pos, hSL, hSU, hopen, hsum_le, hth,
      mul_le_mul_of_nonneg_left hsum_le sHalf_pos.le,
      mul_le_mul_of_nonneg_left hopen sHalf_pos.le]

/-- For `n = 5` and all `d ≥ 2`: passes with `th = 1/2`, NO opening, NO co-face, NO `xlo`! -/
lemma bound_n5_deg_ge2 (O : AUSO 5) (v : Cube 5) (hd : 2 ≤ (outIdx O v).card) :
    expSteps O v ≤ (44 / 25 : ℝ) ^ 5 := by
  have hSU := sHalf_bounds.2; have hCL := cHalf_bounds.1
  obtain ⟨x, hxnn, _, hth⟩ := binary_th_ineq O v (by omega) (1 / 2)
  have hopen_nn : 0 ≤ Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) := by
    refine Real.log_nonneg ?_; rw [one_le_div (by linarith [sHalf_pos])]
    have : (1 : ℝ) ≤ (outIdx O v).card := by exact_mod_cast (by omega : 1 ≤ (outIdx O v).card)
    nlinarith [sHalf_pos]
  let T := Finset.univ.filter (fun u : Cube 5 => (outIdx O u).card ≠ 0)
  let f : Cube 5 → ℝ := fun u => (2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
    (cHalf - 1 / 2) * ((outIdx O u).card : ℝ) * x u
  let g : ℕ → ℝ := fun d =>
    if d = 1 then 1.352646 else if d = 2 then 0.527348 else if d = 3 then 0.223273
    else if d = 4 then 0.096340 else 0.041778
  have hpt : ∀ u ∈ T, f u ≤ g (outIdx O u).card := fun u hu => by
    have hpos := Nat.pos_of_ne_zero (Finset.mem_filter.mp hu).2
    have hle : (outIdx O u).card ≤ 5 := (Finset.card_le_univ _).trans_eq (Fintype.card_fin 5)
    interval_cases hdu : (outIdx O u).card <;> dsimp only [f, g] <;> simp only [hdu]
    · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 1693 / 1000)
        (log_le_inv 1 (1 + 1 / (1693 / 1000)) (3386 / 2693) (232077 / 500000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num; linarith)
        (log_le_direct 1 (1 + 1693 / 1000) (2693 / 2000) (15479 / 15625) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num)
    · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 1113 / 2000)
        (log_le_direct 1 (1 + 1 / (1113 / 2000)) (3113 / 2226) (64283 / 62500) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num; linarith)
        (log_le_inv 1 (1 + 1113 / 2000) (4000 / 3113) (11061 / 25000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num)
    · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 2261 / 10000)
        (log_le_direct 2 (1 + 1 / (2261 / 10000)) (12261 / 9044) (1690617 / 1000000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num; linarith)
        (log_le_direct 0 (1 + 2261 / 10000) (12261 / 10000) (203839 / 1000000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num)
    · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 483 / 5000)
        (log_le_direct 3 (1 + 1 / (483 / 5000)) (5483 / 3864) (151837 / 62500) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num; linarith)
        (log_le_direct 0 (1 + 483 / 5000) (5483 / 5000) (18443 / 200000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num)
    · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 209 / 5000)
        (log_le_inv 5 (1 + 1 / (209 / 5000)) (6688 / 5209) (321581 / 100000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num; linarith)
        (log_le_direct 0 (1 + 209 / 5000) (5209 / 5000) (819 / 20000) (by norm_num) (by norm_num) (by norm_num))
        (by norm_num)
  have hsum_le : ∑ u ∈ T, f u ≤ 5 * 1.352646 + 10 * 0.527348 + 10 * 0.223273 + 5 * 0.096340 + 1 * 0.041778 := by
    refine (Finset.sum_le_sum hpt).trans (le_of_eq ?_)
    rw [← Finset.sum_fiberwise_of_maps_to (s := T) (t := ({1, 2, 3, 4, 5} : Finset ℕ))
      (g := fun u => (outIdx O u).card) (fun u hu => by
        have hpos := Nat.pos_of_ne_zero (Finset.mem_filter.mp hu).2
        have hle := (Finset.card_le_univ (outIdx O u)).trans_eq (Fintype.card_fin 5)
        simp only [Finset.mem_insert, Finset.mem_singleton]; omega)]
    calc ∑ d ∈ ({1, 2, 3, 4, 5} : Finset ℕ), ∑ u ∈ T.filter (fun u => (outIdx O u).card = d), g (outIdx O u).card
        = ∑ d ∈ ({1, 2, 3, 4, 5} : Finset ℕ), ((Nat.choose 5 d : ℕ) : ℝ) * g d :=
            Finset.sum_congr rfl fun d hd' => by
              rw [Finset.sum_congr rfl fun u hu => by rw [(Finset.mem_filter.mp hu).2],
                Finset.sum_const, nsmul_eq_mul, ← card_deg_eq O d]
              refine congrArg (fun S : Finset (Cube 5) => (S.card : ℝ) * g d) ?_
              ext u; simp only [T, Finset.mem_filter, Finset.mem_univ, true_and]
              exact ⟨fun h => h.2, fun h => ⟨by simp only [Finset.mem_insert, Finset.mem_singleton] at hd'; omega, h⟩⟩
      _ = 5 * 1.352646 + 10 * 0.527348 + 10 * 0.223273 + 5 * 0.096340 + 1 * 0.041778 := by
            norm_num [g, Nat.choose]
  change (1 / 2 : ℝ) * expSteps O v ≤ sHalf * (∑ u ∈ T, f u) -
    sHalf * Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) at hth
  norm_num at hsum_le ⊢; nlinarith [sHalf_pos, hSU, hopen_nn, hsum_le, hth]

/-- For ALL `n ≥ 6`, `expSteps O v ≤ (44/25)^n` (`n = 6, 7` via `th = 9/20`, `n ≥ 8` via `th = 1/3`). -/
lemma bound_ge6 {n : ℕ} (hn : 6 ≤ n) (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ (44 / 25 : ℝ) ^ n := by
  by_cases hd0 : (outIdx O v).card = 0
  · rw [expSteps_zero_of_card_zero O hd0]; positivity
  have hSU := sHalf_bounds.2; have hCL := cHalf_bounds.1
  by_cases hn6 : n = 6
  · subst hn6
    obtain ⟨x, hxnn, _, hth⟩ := binary_th_ineq O v hd0 (9 / 20)
    have hopen_nn : 0 ≤ Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) := by
      refine Real.log_nonneg ?_; rw [one_le_div (by linarith [sHalf_pos])]
      have : (1 : ℝ) ≤ (outIdx O v).card := by exact_mod_cast Nat.pos_of_ne_zero hd0
      nlinarith [sHalf_pos]
    let T := Finset.univ.filter (fun u : Cube 6 => (outIdx O u).card ≠ 0)
    let f : Cube 6 → ℝ := fun u => (2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
      (cHalf - 9 / 20) * ((outIdx O u).card : ℝ) * x u
    let g : ℕ → ℝ := fun d =>
      if d = 1 then 1.271332 else if d = 2 then 0.474752 else if d = 3 then 0.191848
      else if d = 4 then 0.078855 else if d = 5 then 0.032492 else 0.013402
    have hpt : ∀ u ∈ T, f u ≤ g (outIdx O u).card := fun u hu => by
      have hpos := Nat.pos_of_ne_zero (Finset.mem_filter.mp hu).2
      have hle : (outIdx O u).card ≤ 6 := (Finset.card_le_univ _).trans_eq (Fintype.card_fin 6)
      interval_cases hdu : (outIdx O u).card <;> dsimp only [f, g] <;> simp only [hdu]
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 15611 / 10000)
          (log_le_inv 1 (1 + 1 / (15611 / 10000)) (31222 / 25611) (495047 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 1 (1 + 15611 / 10000) (25611 / 20000) (940437 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 621 / 1250)
          (log_le_inv 2 (1 + 1 / (621 / 1250)) (2484 / 1871) (551449 / 500000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 621 / 1250) (1871 / 1250) (40333 / 100000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 1937 / 10000)
          (log_le_inv 3 (1 + 1 / (1937 / 10000)) (15496 / 11937) (1818503 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 1937 / 10000) (11937 / 10000) (88529 / 500000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 79 / 1000)
          (log_le_inv 4 (1 + 1 / (79 / 1000)) (1264 / 1079) (2614343 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 79 / 1000) (1079 / 1000) (15207 / 200000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 13 / 400)
          (log_le_inv 5 (1 + 1 / (13 / 400)) (416 / 413) (3458499 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 13 / 400) (413 / 400) (1999 / 62500) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 67 / 5000)
          (log_le_direct 6 (1 + 1 / (67 / 5000)) (5067 / 4288) (1081453 / 250000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 67 / 5000) (5067 / 5000) (208 / 15625) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
    have hsum_le : ∑ u ∈ T, f u ≤
        6 * 1.271332 + 15 * 0.474752 + 20 * 0.191848 + 15 * 0.078855 + 6 * 0.032492 + 1 * 0.013402 := by
      refine (Finset.sum_le_sum hpt).trans (le_of_eq ?_)
      rw [← Finset.sum_fiberwise_of_maps_to (s := T) (t := ({1, 2, 3, 4, 5, 6} : Finset ℕ))
        (g := fun u => (outIdx O u).card) (fun u hu => by
          have hpos := Nat.pos_of_ne_zero (Finset.mem_filter.mp hu).2
          have hle := (Finset.card_le_univ (outIdx O u)).trans_eq (Fintype.card_fin 6)
          simp only [Finset.mem_insert, Finset.mem_singleton]; omega)]
      calc ∑ d ∈ ({1, 2, 3, 4, 5, 6} : Finset ℕ), ∑ u ∈ T.filter (fun u => (outIdx O u).card = d), g (outIdx O u).card
          = ∑ d ∈ ({1, 2, 3, 4, 5, 6} : Finset ℕ), ((Nat.choose 6 d : ℕ) : ℝ) * g d :=
              Finset.sum_congr rfl fun d hd' => by
                rw [Finset.sum_congr rfl fun u hu => by rw [(Finset.mem_filter.mp hu).2],
                  Finset.sum_const, nsmul_eq_mul, ← card_deg_eq O d]
                refine congrArg (fun S : Finset (Cube 6) => (S.card : ℝ) * g d) ?_
                ext u; simp only [T, Finset.mem_filter, Finset.mem_univ, true_and]
                exact ⟨fun h => h.2, fun h => ⟨by simp only [Finset.mem_insert, Finset.mem_singleton] at hd'; omega, h⟩⟩
        _ = 6 * 1.271332 + 15 * 0.474752 + 20 * 0.191848 + 15 * 0.078855 + 6 * 0.032492 + 1 * 0.013402 := by
              norm_num [g, Nat.choose]
    change (9 / 20 : ℝ) * expSteps O v ≤ sHalf * (∑ u ∈ T, f u) -
      sHalf * Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) at hth
    norm_num at hsum_le ⊢; nlinarith [sHalf_pos, hSU, hopen_nn, hsum_le, hth]
  by_cases hn7 : n = 7
  · subst hn7
    obtain ⟨x, hxnn, _, hth⟩ := binary_th_ineq O v hd0 (9 / 20)
    have hopen_nn : 0 ≤ Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) := by
      refine Real.log_nonneg ?_; rw [one_le_div (by linarith [sHalf_pos])]
      have : (1 : ℝ) ≤ (outIdx O v).card := by exact_mod_cast Nat.pos_of_ne_zero hd0
      nlinarith [sHalf_pos]
    let T := Finset.univ.filter (fun u : Cube 7 => (outIdx O u).card ≠ 0)
    let f : Cube 7 → ℝ := fun u => (2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
      (cHalf - 9 / 20) * ((outIdx O u).card : ℝ) * x u
    let g : ℕ → ℝ := fun d =>
      if d = 1 then 1.271332 else if d = 2 then 0.474752 else if d = 3 then 0.191848
      else if d = 4 then 0.078855 else if d = 5 then 0.032492 else if d = 6 then 0.013402 else 0.005602
    have hpt : ∀ u ∈ T, f u ≤ g (outIdx O u).card := fun u hu => by
      have hpos := Nat.pos_of_ne_zero (Finset.mem_filter.mp hu).2
      have hle : (outIdx O u).card ≤ 7 := (Finset.card_le_univ _).trans_eq (Fintype.card_fin 7)
      interval_cases hdu : (outIdx O u).card <;> dsimp only [f, g] <;> simp only [hdu]
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 15611 / 10000)
          (log_le_inv 1 (1 + 1 / (15611 / 10000)) (31222 / 25611) (495047 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 1 (1 + 15611 / 10000) (25611 / 20000) (940437 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 621 / 1250)
          (log_le_inv 2 (1 + 1 / (621 / 1250)) (2484 / 1871) (551449 / 500000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 621 / 1250) (1871 / 1250) (40333 / 100000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 1937 / 10000)
          (log_le_inv 3 (1 + 1 / (1937 / 10000)) (15496 / 11937) (1818503 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 1937 / 10000) (11937 / 10000) (88529 / 500000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 79 / 1000)
          (log_le_inv 4 (1 + 1 / (79 / 1000)) (1264 / 1079) (2614343 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 79 / 1000) (1079 / 1000) (15207 / 200000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 13 / 400)
          (log_le_inv 5 (1 + 1 / (13 / 400)) (416 / 413) (3458499 / 1000000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 13 / 400) (413 / 400) (1999 / 62500) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 67 / 5000)
          (log_le_direct 6 (1 + 1 / (67 / 5000)) (5067 / 4288) (1081453 / 250000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 67 / 5000) (5067 / 5000) (208 / 15625) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
      · exact f_le_of_root (hxnn u) (by norm_num : (0 : ℝ) < 7 / 1250)
          (log_le_direct 7 (1 + 1 / (7 / 1250)) (1257 / 896) (2595287 / 500000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num; linarith)
          (log_le_direct 0 (1 + 7 / 1250) (1257 / 1250) (1117 / 200000) (by norm_num) (by norm_num) (by norm_num))
          (by norm_num)
    have hsum_le : ∑ u ∈ T, f u ≤
        7 * 1.271332 + 21 * 0.474752 + 35 * 0.191848 + 35 * 0.078855 + 21 * 0.032492 +
          7 * 0.013402 + 1 * 0.005602 := by
      refine (Finset.sum_le_sum hpt).trans (le_of_eq ?_)
      rw [← Finset.sum_fiberwise_of_maps_to (s := T) (t := ({1, 2, 3, 4, 5, 6, 7} : Finset ℕ))
        (g := fun u => (outIdx O u).card) (fun u hu => by
          have hpos := Nat.pos_of_ne_zero (Finset.mem_filter.mp hu).2
          have hle := (Finset.card_le_univ (outIdx O u)).trans_eq (Fintype.card_fin 7)
          simp only [Finset.mem_insert, Finset.mem_singleton]; omega)]
      calc ∑ d ∈ ({1, 2, 3, 4, 5, 6, 7} : Finset ℕ), ∑ u ∈ T.filter (fun u => (outIdx O u).card = d), g (outIdx O u).card
          = ∑ d ∈ ({1, 2, 3, 4, 5, 6, 7} : Finset ℕ), ((Nat.choose 7 d : ℕ) : ℝ) * g d :=
              Finset.sum_congr rfl fun d hd' => by
                rw [Finset.sum_congr rfl fun u hu => by rw [(Finset.mem_filter.mp hu).2],
                  Finset.sum_const, nsmul_eq_mul, ← card_deg_eq O d]
                refine congrArg (fun S : Finset (Cube 7) => (S.card : ℝ) * g d) ?_
                ext u; simp only [T, Finset.mem_filter, Finset.mem_univ, true_and]
                exact ⟨fun h => h.2, fun h => ⟨by simp only [Finset.mem_insert, Finset.mem_singleton] at hd'; omega, h⟩⟩
        _ = 7 * 1.271332 + 21 * 0.474752 + 35 * 0.191848 + 35 * 0.078855 + 21 * 0.032492 +
              7 * 0.013402 + 1 * 0.005602 := by norm_num [g, Nat.choose]
    change (9 / 20 : ℝ) * expSteps O v ≤ sHalf * (∑ u ∈ T, f u) -
      sHalf * Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) at hth
    norm_num at hsum_le ⊢; nlinarith [sHalf_pos, hSU, hopen_nn, hsum_le, hth]
  -- All n ≥ 8: th = 1/3, cHalf - 1/3 ≥ 1, entropy_term_le_quad, exp(-1) ≤ 37/100!
  have hn8 : 8 ≤ n := by omega
  obtain ⟨x, hxnn, _, hth⟩ := binary_th_ineq O v hd0 (1 / 3)
  have hopen_nn : 0 ≤ Real.log ((((outIdx O v).card : ℝ) * sHalf + 1) / (sHalf + 1)) := by
    refine Real.log_nonneg ?_; rw [one_le_div (by linarith [sHalf_pos])]
    have : (1 : ℝ) ≤ (outIdx O v).card := by exact_mod_cast Nat.pos_of_ne_zero hd0
    nlinarith [sHalf_pos]
  let T := Finset.univ.filter (fun u : Cube n => (outIdx O u).card ≠ 0)
  have hsum_le : ∑ u ∈ T,
        ((2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
          (cHalf - 1 / 3) * ((outIdx O u).card : ℝ) * x u) ≤
      (272 / 100 : ℝ) * (137 / 100 : ℝ) ^ n + (740 / 100 : ℝ) * (114 / 100 : ℝ) ^ n := by
    have hpt : ∀ u ∈ T,
        (2 + x u) * Real.log (1 + x u) - x u * Real.log (x u) -
          (cHalf - 1 / 3) * ((outIdx O u).card : ℝ) * x u ≤
        (272 / 100 : ℝ) * (37 / 100 : ℝ) ^ (outIdx O u).card +
        (740 / 100 : ℝ) * (14 / 100 : ℝ) ^ (outIdx O u).card := fun u hu => by
      have hd1 : (1 : ℝ) ≤ (outIdx O u).card := by exact_mod_cast Nat.pos_of_ne_zero (Finset.mem_filter.mp hu).2
      have hA : 1 ≤ (cHalf - 1 / 3) * ((outIdx O u).card : ℝ) := by nlinarith
      have hq := entropy_term_le_quad (hxnn u) hA
      have he1_le : Real.exp 1 ≤ 272 / 100 := by linarith [Real.exp_one_lt_d9]
      have he2_le : Real.exp 2 ≤ 740 / 100 := by
        rw [show (2 : ℝ) = 1 + 1 by norm_num, Real.exp_add]
        nlinarith [Real.exp_pos 1, he1_le]
      have hy_le : Real.exp (1 / 3 - cHalf) ≤ 37 / 100 := by
        have : Real.exp (1 / 3 - cHalf) ≤ Real.exp (-1) := Real.exp_le_exp.mpr (by linarith)
        have hinv : Real.exp (-1) ≤ 37 / 100 := by
          rw [Real.exp_neg, inv_eq_one_div, div_le_iff₀ (Real.exp_pos 1)]
          linarith [Real.exp_one_gt_d9]
        exact this.trans hinv
      have hterm1 : Real.exp (1 - (cHalf - 1 / 3) * ((outIdx O u).card : ℝ)) ≤
          (272 / 100 : ℝ) * (37 / 100 : ℝ) ^ (outIdx O u).card := by
        rw [show 1 - (cHalf - 1 / 3) * ((outIdx O u).card : ℝ) =
          1 + ((outIdx O u).card : ℝ) * (1 / 3 - cHalf) by ring, Real.exp_add, Real.exp_nat_mul]
        exact mul_le_mul he1_le (pow_le_pow_left₀ (Real.exp_pos _).le hy_le _)
          (by positivity) (by norm_num)
      have hterm2 : Real.exp (2 * (1 - (cHalf - 1 / 3) * ((outIdx O u).card : ℝ))) ≤
          (740 / 100 : ℝ) * (14 / 100 : ℝ) ^ (outIdx O u).card := by
        rw [show 2 * (1 - (cHalf - 1 / 3) * ((outIdx O u).card : ℝ)) =
          2 + ((outIdx O u).card : ℝ) * (2 * (1 / 3 - cHalf)) by ring, Real.exp_add, Real.exp_nat_mul]
        have hy2 : Real.exp (2 * (1 / 3 - cHalf)) ≤ 14 / 100 := by
          rw [show 2 * (1 / 3 - cHalf) = (1 / 3 - cHalf) + (1 / 3 - cHalf) by ring, Real.exp_add]
          nlinarith [Real.exp_pos (1 / 3 - cHalf), hy_le]
        exact mul_le_mul he2_le (pow_le_pow_left₀ (Real.exp_pos _).le hy2 _)
          (by positivity) (by norm_num)
      linarith
    have hgen_y : ∀ y : ℝ, 0 ≤ y → ∑ u : Cube n, y ^ (outIdx O u).card = (1 + y) ^ n := fun y _ => by
      have hg := degree_genfun (k := 2) (by norm_num) (ofBinaryAUSO O) (fun _ : Fin n => y)
      rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin,
        Finset.sum_range_succ, Finset.sum_range_one, pow_zero, pow_one] at hg
      rw [← hg]
      refine Finset.sum_bij (fun u _ => toGrid u) (fun _ _ => Finset.mem_univ _)
        (fun _ _ _ _ h => funext fun i => boolToFin2.injective (congrFun h i))
        (fun g _ => ⟨ofGrid g, Finset.mem_univ _, funext fun i => by simp [toGrid, ofGrid]⟩)
        (fun u _ => by rw [Finset.prod_pow_eq_pow_sum]; change y ^ (outIdx O u).card = y ^ totalOutdeg (ofBinaryAUSO O) (toGrid u); rw [totalOutdeg_ofBinary])
    calc ∑ u ∈ T, _
        ≤ ∑ u ∈ T, ((272 / 100 : ℝ) * (37 / 100 : ℝ) ^ (outIdx O u).card +
            (740 / 100 : ℝ) * (14 / 100 : ℝ) ^ (outIdx O u).card) := Finset.sum_le_sum hpt
      _ ≤ ∑ u : Cube n, ((272 / 100 : ℝ) * (37 / 100 : ℝ) ^ (outIdx O u).card +
            (740 / 100 : ℝ) * (14 / 100 : ℝ) ^ (outIdx O u).card) :=
            Finset.sum_le_univ_sum_of_nonneg fun _ => by positivity
      _ = (272 / 100 : ℝ) * ∑ u : Cube n, (37 / 100 : ℝ) ^ (outIdx O u).card +
          (740 / 100 : ℝ) * ∑ u : Cube n, (14 / 100 : ℝ) ^ (outIdx O u).card := by
            rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      _ = (272 / 100 : ℝ) * (137 / 100 : ℝ) ^ n + (740 / 100 : ℝ) * (114 / 100 : ℝ) ^ n := by
            rw [hgen_y _ (by norm_num), hgen_y _ (by norm_num)]; norm_num
  have hpow : (165 / 100 : ℝ) * ((272 / 100 : ℝ) * (137 / 100 : ℝ) ^ n +
      (740 / 100 : ℝ) * (114 / 100 : ℝ) ^ n) ≤ (44 / 25 : ℝ) ^ n := by
    have haux : ∀ m : ℕ, 8 ≤ m → (165 / 100 : ℝ) * ((272 / 100 : ℝ) * (137 / 100 : ℝ) ^ m +
        (740 / 100 : ℝ) * (114 / 100 : ℝ) ^ m) ≤ (44 / 25 : ℝ) ^ m := fun m hm => by
      induction m, hm using Nat.le_induction with
      | base => norm_num
      | succ m _ ih =>
        have h1 : (137 / 100 : ℝ) ^ (m + 1) = (137 / 100 : ℝ) * (137 / 100 : ℝ) ^ m := by ring
        have h2 : (114 / 100 : ℝ) ^ (m + 1) = (114 / 100 : ℝ) * (114 / 100 : ℝ) ^ m := by ring
        have h3 : (44 / 25 : ℝ) ^ (m + 1) = (44 / 25 : ℝ) * (44 / 25 : ℝ) ^ m := by ring
        rw [h1, h2, h3]
        calc (165 / 100 : ℝ) * ((272 / 100 : ℝ) * ((137 / 100 : ℝ) * (137 / 100 : ℝ) ^ m) +
                (740 / 100 : ℝ) * ((114 / 100 : ℝ) * (114 / 100 : ℝ) ^ m))
            ≤ (44 / 25 : ℝ) * ((165 / 100 : ℝ) * ((272 / 100 : ℝ) * (137 / 100 : ℝ) ^ m +
                (740 / 100 : ℝ) * (114 / 100 : ℝ) ^ m)) := by
              nlinarith [pow_nonneg (by norm_num : (0 : ℝ) ≤ 137 / 100) m,
                pow_nonneg (by norm_num : (0 : ℝ) ≤ 114 / 100) m]
          _ ≤ (44 / 25 : ℝ) * (44 / 25 : ℝ) ^ m :=
              mul_le_mul_of_nonneg_left ih (by norm_num)
    exact haux n hn8
  have h3s : 3 * sHalf ≤ 165 / 100 := by linarith
  have hpos_rhs : 0 ≤ (272 / 100 : ℝ) * (137 / 100 : ℝ) ^ n + (740 / 100 : ℝ) * (114 / 100 : ℝ) ^ n := by
    positivity
  have hstep : expSteps O v ≤ 3 * sHalf *
      ((272 / 100 : ℝ) * (137 / 100 : ℝ) ^ n + (740 / 100 : ℝ) * (114 / 100 : ℝ) ^ n) := by
    nlinarith [hth, hsum_le, hopen_nn, sHalf_pos]
  exact hstep.trans ((mul_le_mul_of_nonneg_right h3s hpos_rhs).trans hpow)

end BinaryBounds

/-- Proof of the official statement `Bio.random_edge_auso_semismooth_fitness_landscape.statement`:
upper branch (ii) with explicit `c = 44/25 = 1.76 < 9/5` for every `n`, `O`, and `v`,
derived from our general multiallelic `KaryAUSO` framework. -/
theorem Bio.random_edge_auso_semismooth_fitness_landscape.proof :
    type_of% @Bio.random_edge_auso_semismooth_fitness_landscape.statement := by
  refine Or.inr ⟨44 / 25, by norm_num, by norm_num, fun n O v => ?_⟩
  by_cases h0 : n = 0
  · subst h0; simpa using BinaryBounds.bound_n0 O v
  by_cases h1 : n = 1
  · subst h1; linarith [BinaryBounds.bound_n1 O v]
  by_cases h2 : n = 2
  · subst h2; have := BinaryBounds.bound_n2 O v; norm_num; linarith
  by_cases h3 : n = 3
  · subst h3; have := BinaryBounds.bound_n3 O v; norm_num; linarith
  by_cases h4 : n = 4
  · subst h4
    by_cases hd : (Bio.RandomEdgeAUSO.outIdx O v).card = 0
    · rw [BinaryBounds.expSteps_zero_of_card_zero O hd]; positivity
    by_cases hd1 : (Bio.RandomEdgeAUSO.outIdx O v).card = 1
    · have h := BinaryBounds.expSteps_degree_one_le' O v hd1 (21 / 4) BinaryBounds.bound_n3
      norm_num; linarith
    exact BinaryBounds.bound_n4_deg_ge2 O v (by omega)
  by_cases h5 : n = 5
  · subst h5
    by_cases hd : (Bio.RandomEdgeAUSO.outIdx O v).card = 0
    · rw [BinaryBounds.expSteps_zero_of_card_zero O hd]; positivity
    by_cases hd1 : (Bio.RandomEdgeAUSO.outIdx O v).card = 1
    · have h4 : ∀ (O' : Bio.RandomEdgeAUSO.AUSO 4) (v' : Bio.RandomEdgeAUSO.Cube 4),
          Bio.RandomEdgeAUSO.expSteps O' v' ≤ (44 / 25 : ℝ) ^ 4 := fun O' v' => by
        by_cases hz : (Bio.RandomEdgeAUSO.outIdx O' v').card = 0
        · rw [BinaryBounds.expSteps_zero_of_card_zero O' hz]; positivity
        by_cases h1' : (Bio.RandomEdgeAUSO.outIdx O' v').card = 1
        · have := BinaryBounds.expSteps_degree_one_le' O' v' h1' (21 / 4) BinaryBounds.bound_n3
          norm_num; linarith
        exact BinaryBounds.bound_n4_deg_ge2 O' v' (by omega)
      have h := BinaryBounds.expSteps_degree_one_le' O v hd1 ((44 / 25 : ℝ) ^ 4) h4
      norm_num at h ⊢; linarith
    exact BinaryBounds.bound_n5_deg_ge2 O v (by omega)
  exact BinaryBounds.bound_ge6 (by omega) O v

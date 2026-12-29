import Statements.«ross-macdonald-waning-immunity-global-stability»
import Mathlib

open Filter Topology

namespace Bio.ross_macdonald_waning_immunity_global_stability

/-!
## Part 1: Elementary analytic & algebraic helpers
-/

private noncomputable def vol (s : ℝ) : ℝ := s - 1 - Real.log s

private lemma vol_nonneg {s : ℝ} (hs : 0 < s) : 0 ≤ vol s := by
  unfold vol
  have h := Real.log_le_sub_one_of_pos hs
  linarith

private lemma vol_eq_zero_iff {s : ℝ} (hs : 0 < s) : vol s = 0 ↔ s = 1 := by
  constructor
  · intro h
    by_contra hne
    unfold vol at h
    have h1 : Real.log s < s - 1 := Real.log_lt_sub_one_of_pos hs hne
    linarith
  · rintro rfl
    simp [vol]

private lemma vol_upper_bound {s C : ℝ} (hs : 0 < s) (hC : vol s ≤ C) :
    s ≤ 2 * (C + 1) := by
  have h1 : Real.log (s / 2) ≤ s / 2 - 1 := Real.log_le_sub_one_of_pos (by linarith)
  have h2 : Real.log (s / 2) = Real.log s - Real.log 2 := Real.log_div hs.ne' (by norm_num)
  have hlog2 : Real.log 2 ≤ 1 := by
    have := Real.log_le_sub_one_of_pos (show (0 : ℝ) < 2 by norm_num)
    linarith
  unfold vol at hC
  linarith

private lemma vol_lower_bound {s C : ℝ} (hs : 0 < s) (hC : vol s ≤ C) :
    Real.exp (-(C + 1)) ≤ s := by
  unfold vol at hC
  have hlog : -(C + 1) ≤ Real.log s := by linarith
  have := Real.exp_le_exp.mpr hlog
  rwa [Real.exp_log hs] at this

private lemma hasDerivAt_vol {s : ℝ} (hs : 0 < s) :
    HasDerivAt vol (1 - s⁻¹) s := by
  have h1 : HasDerivAt (fun x : ℝ => x - 1) 1 s := (hasDerivAt_id s).sub_const 1
  have h2 : HasDerivAt Real.log s⁻¹ s := Real.hasDerivAt_log hs.ne'
  exact h1.sub h2

private lemma continuousOn_vol : ContinuousOn vol (Set.Ioi 0) :=
  fun _ hs => (hasDerivAt_vol hs).continuousAt.continuousWithinAt

private lemma vol_quad_lower {s : ℝ} (hs : 0 < s) (hs2 : s ≤ 2) :
    (s - 1) ^ 2 / 4 ≤ vol s := by
  let g : ℝ → ℝ := fun t => vol t - (t - 1) ^ 2 / 4
  have hg_deriv : ∀ t : ℝ, 0 < t →
      HasDerivAt g ((t - 1) * (2 - t) / (2 * t)) t := by
    intro t ht
    have h1 : HasDerivAt vol (1 - t⁻¹) t := hasDerivAt_vol ht
    have h2 : HasDerivAt (fun x : ℝ => (x - 1) ^ 2 / 4) ((t - 1) / 2) t := by
      have hsq : HasDerivAt (fun x : ℝ => (x - 1) ^ 2) (2 * (t - 1) ^ 1 * 1) t :=
        ((hasDerivAt_id t).sub_const 1).pow 2
      have hdiv := hsq.div_const 4
      exact hdiv.congr_deriv (by ring)
    exact (h1.sub h2).congr_deriv (by field_simp [ht.ne'])
  have hg1 : g 1 = 0 := by simp [g, vol]
  rcases le_total s 1 with hle | hge
  · have hanti : AntitoneOn g (Set.Icc s 1) := by
      apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc s 1)
      · intro t ht
        exact (hg_deriv t (lt_of_lt_of_le hs ht.1)).continuousAt.continuousWithinAt
      · intro t ht
        rw [interior_Icc] at ht
        exact (hg_deriv t (lt_trans hs ht.1)).hasDerivWithinAt
      · intro t ht
        rw [interior_Icc] at ht
        have htpos : 0 < t := lt_trans hs ht.1
        have hnum : (t - 1) * (2 - t) ≤ 0 := by nlinarith [ht.2]
        exact div_nonpos_of_nonpos_of_nonneg hnum (by linarith)
    have := hanti ⟨le_rfl, hle⟩ ⟨hle, le_rfl⟩ hle
    dsimp only [g] at this hg1
    linarith
  · have hmono : MonotoneOn g (Set.Icc 1 s) := by
      apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc 1 s)
      · intro t ht
        exact (hg_deriv t (lt_of_lt_of_le zero_lt_one ht.1)).continuousAt.continuousWithinAt
      · intro t ht
        rw [interior_Icc] at ht
        exact (hg_deriv t (lt_trans zero_lt_one ht.1)).hasDerivWithinAt
      · intro t ht
        rw [interior_Icc] at ht
        have htpos : 0 < t := lt_trans zero_lt_one ht.1
        have hnum : 0 ≤ (t - 1) * (2 - t) := by nlinarith [ht.1, ht.2, hs2]
        exact div_nonneg hnum (by linarith)
    have := hmono ⟨le_rfl, hge⟩ ⟨hge, le_rfl⟩ hge
    dsimp only [g] at this hg1
    linarith

private lemma vol_ge_quarter_of_ge_two {s : ℝ} (hs2 : 2 ≤ s) :
    (1 : ℝ) / 4 ≤ vol s := by
  have hmono : MonotoneOn vol (Set.Ici 1) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 1)
    · intro t ht
      exact (hasDerivAt_vol (lt_of_lt_of_le zero_lt_one ht)).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      exact (hasDerivAt_vol (lt_trans zero_lt_one ht)).hasDerivWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      have hinv : t⁻¹ ≤ 1 := inv_le_one_of_one_le₀ ht.le
      linarith
  have h2 : vol 2 ≤ vol s := hmono (Set.mem_Ici.mpr (by norm_num)) (Set.mem_Ici.mpr (by linarith)) hs2
  have hq : (1 : ℝ) / 4 ≤ vol 2 := by
    have := vol_quad_lower (s := 2) (by norm_num) le_rfl
    linarith
  linarith

/-!
### Smooth auxiliary functions `Phi2` and `Psi4`
-/

private noncomputable def Phi2 (Nh0 Nh : ℝ) : ℝ :=
  if Nh0 < Nh then
    (Nh - Nh0) - 2 * Nh0 * Real.log (Nh / Nh0) + Nh0 * (1 - Nh0 / Nh)
  else 0

private lemma Phi2_eq_zero_of_le {Nh0 Nh : ℝ} (h : Nh ≤ Nh0) : Phi2 Nh0 Nh = 0 := by
  unfold Phi2
  rw [if_neg (not_lt.mpr h)]

private lemma hasDerivAt_Phi2_raw {Nh0 u : ℝ} (h0 : 0 < Nh0) (hu : 0 < u) :
    HasDerivAt (fun x : ℝ => (x - Nh0) - 2 * Nh0 * Real.log (x / Nh0) + Nh0 * (1 - Nh0 / x))
      ((1 - Nh0 / u) ^ 2) u := by
  have h1 : HasDerivAt (fun x : ℝ => x - Nh0) 1 u := (hasDerivAt_id u).sub_const Nh0
  have hlog : HasDerivAt (fun x : ℝ => Real.log (x / Nh0)) u⁻¹ u := by
    have hd : HasDerivAt (fun x : ℝ => x / Nh0) (1 / Nh0) u := (hasDerivAt_id u).div_const Nh0
    exact (hd.log (div_pos hu h0).ne').congr_deriv (by field_simp [hu.ne', h0.ne'])
  have h2 : HasDerivAt (fun x : ℝ => 2 * Nh0 * Real.log (x / Nh0)) (2 * Nh0 * u⁻¹) u :=
    hlog.const_mul (2 * Nh0)
  have hinv : HasDerivAt (fun x : ℝ => Nh0 / x) (-(Nh0 / u ^ 2)) u := by
    have h := (hasDerivAt_inv hu.ne').const_mul Nh0
    exact (h.congr_of_eventuallyEq (Filter.Eventually.of_forall (fun x => by ring))).congr_deriv (by ring)
  have h3 : HasDerivAt (fun x : ℝ => Nh0 * (1 - Nh0 / x)) (Nh0 ^ 2 / u ^ 2) u := by
    have h := (hinv.const_sub 1).const_mul Nh0
    exact h.congr_deriv (by ring)
  exact ((h1.sub h2).add h3).congr_deriv (by field_simp [hu.ne']; ring)

private lemma Phi2_nonneg {Nh0 Nh : ℝ} (h0 : 0 < Nh0) :
    0 ≤ Phi2 Nh0 Nh := by
  unfold Phi2
  split_ifs with hlt
  · let f : ℝ → ℝ := fun u => (u - Nh0) - 2 * Nh0 * Real.log (u / Nh0) + Nh0 * (1 - Nh0 / u)
    have hmono : MonotoneOn f (Set.Icc Nh0 Nh) := by
      apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc Nh0 Nh)
      · intro u hu
        exact (hasDerivAt_Phi2_raw h0 (lt_of_lt_of_le h0 hu.1)).continuousAt.continuousWithinAt
      · intro u hu
        rw [interior_Icc] at hu
        exact (hasDerivAt_Phi2_raw h0 (lt_trans h0 hu.1)).hasDerivWithinAt
      · intro u _
        positivity
    have hf0 : f Nh0 = 0 := by simp [f, div_self h0.ne']
    have := hmono ⟨le_rfl, hlt.le⟩ ⟨hlt.le, le_rfl⟩ hlt.le
    linarith
  · exact le_rfl

private lemma hasDerivAt_Phi2 {Nh0 Nh : ℝ} (h0 : 0 < Nh0) (hN : 0 < Nh) :
    HasDerivAt (Phi2 Nh0) ((max 0 (1 - Nh0 / Nh)) ^ 2) Nh := by
  let f : ℝ → ℝ := fun u => (u - Nh0) - 2 * Nh0 * Real.log (u / Nh0) + Nh0 * (1 - Nh0 / u)
  rcases lt_trichotomy Nh0 Nh with hlt | heq | hgt
  · have hmax : max 0 (1 - Nh0 / Nh) = 1 - Nh0 / Nh := by
      apply max_eq_right
      have : Nh0 / Nh < 1 := (div_lt_one hN).mpr hlt
      linarith
    rw [hmax]
    refine (hasDerivAt_Phi2_raw h0 hN).congr_of_eventuallyEq ?_
    filter_upwards [eventually_gt_nhds hlt] with u hu
    simp [Phi2, hu]
  · subst heq
    have hmax : (max 0 (1 - Nh0 / Nh0)) ^ 2 = 0 := by
      rw [div_self h0.ne']; simp
    rw [hmax, hasDerivAt_iff_tendsto_slope_zero, Metric.tendsto_nhds]
    intro ε hε
    rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff]
    refine ⟨min (Nh0 / 2) (Nh0 * Real.sqrt ε),
      lt_min (by linarith) (mul_pos h0 (Real.sqrt_pos.mpr hε)), ?_⟩
    intro t ht hne
    rw [Real.dist_eq, sub_zero] at ht ⊢
    have ht_lt_half : |t| < Nh0 / 2 := lt_of_lt_of_le ht (min_le_left _ _)
    have ht_lt_sq : |t| < Nh0 * Real.sqrt ε := lt_of_lt_of_le ht (min_le_right _ _)
    have hPhi0 : Phi2 Nh0 Nh0 = 0 := Phi2_eq_zero_of_le le_rfl
    rw [hPhi0, sub_zero, smul_eq_mul]
    rcases le_or_gt t 0 with htle | htpos
    · have : Phi2 Nh0 (Nh0 + t) = 0 := Phi2_eq_zero_of_le (by linarith)
      rw [this, mul_zero, abs_zero]
      exact hε
    · have hPhi_eq : Phi2 Nh0 (Nh0 + t) = f (Nh0 + t) := by
        simp [Phi2, f, htpos]
      rw [hPhi_eq]
      have hpos_t : 0 < Nh0 + t := by linarith
      have hf0 : f Nh0 = 0 := by simp [f, div_self h0.ne']
      have h_le : f (Nh0 + t) ≤ t * (1 - Nh0 / (Nh0 + t)) ^ 2 := by
        have hupper : ∀ u ∈ Set.Icc Nh0 (Nh0 + t),
            (1 - Nh0 / u) ^ 2 ≤ (1 - Nh0 / (Nh0 + t)) ^ 2 := by
          intro u hu
          have hu_pos : 0 < u := lt_of_lt_of_le h0 hu.1
          have h1 : 0 ≤ 1 - Nh0 / u := by
            have : Nh0 / u ≤ 1 := (div_le_one hu_pos).mpr hu.1
            linarith
          have h2 : 1 - Nh0 / u ≤ 1 - Nh0 / (Nh0 + t) := by
            have : Nh0 / (Nh0 + t) ≤ Nh0 / u := div_le_div_of_nonneg_left h0.le hu_pos hu.2
            linarith
          nlinarith
        have hmono : MonotoneOn (fun u => (1 - Nh0 / (Nh0 + t)) ^ 2 * (u - Nh0) - f u)
            (Set.Icc Nh0 (Nh0 + t)) := by
          apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc Nh0 (Nh0 + t))
          · intro u hu
            have hu_pos : 0 < u := lt_of_lt_of_le h0 hu.1
            have hc1 : ContinuousAt (fun x : ℝ => (1 - Nh0 / (Nh0 + t)) ^ 2 * (x - Nh0)) u :=
              continuousAt_const.mul (continuousAt_id.sub continuousAt_const)
            exact (hc1.sub (hasDerivAt_Phi2_raw h0 hu_pos).continuousAt).continuousWithinAt
          · intro u hu
            rw [interior_Icc] at hu
            have hu_pos : 0 < u := lt_trans h0 hu.1
            have hd1 : HasDerivAt (fun x : ℝ => (1 - Nh0 / (Nh0 + t)) ^ 2 * (x - Nh0))
                ((1 - Nh0 / (Nh0 + t)) ^ 2) u :=
              (((hasDerivAt_id u).sub_const Nh0).const_mul ((1 - Nh0 / (Nh0 + t)) ^ 2)).congr_deriv (by ring)
            exact (hd1.sub (hasDerivAt_Phi2_raw h0 hu_pos)).hasDerivWithinAt
          · intro u hu
            rw [interior_Icc] at hu
            linarith [hupper u ⟨hu.1.le, hu.2.le⟩]
        have hval := hmono ⟨le_rfl, by linarith⟩ ⟨by linarith, le_rfl⟩ (by linarith : Nh0 ≤ Nh0 + t)
        simp only [sub_self, mul_zero, hf0, add_sub_cancel_left] at hval
        linarith
      have hf_nonneg : 0 ≤ f (Nh0 + t) := by
        rw [← hPhi_eq]
        exact Phi2_nonneg h0
      have hdiv_nonneg : 0 ≤ t⁻¹ * f (Nh0 + t) := mul_nonneg (inv_nonneg.mpr htpos.le) hf_nonneg
      rw [abs_of_nonneg hdiv_nonneg]
      have h1 : t⁻¹ * f (Nh0 + t) ≤ (1 - Nh0 / (Nh0 + t)) ^ 2 := by
        have := mul_le_mul_of_nonneg_left h_le (inv_nonneg.mpr htpos.le)
        rwa [← mul_assoc, inv_mul_cancel₀ htpos.ne', one_mul] at this
      have h2 : 1 - Nh0 / (Nh0 + t) = t / (Nh0 + t) := by
        field_simp [hpos_t.ne']; ring
      rw [h2] at h1
      have h3 : t / (Nh0 + t) < Real.sqrt ε := by
        have ht_abs : t < Nh0 * Real.sqrt ε := by rwa [abs_of_pos htpos] at ht_lt_sq
        rw [div_lt_iff₀ hpos_t]
        have : 0 ≤ Real.sqrt ε := Real.sqrt_nonneg ε
        nlinarith
      have h4 : (t / (Nh0 + t)) ^ 2 < ε := by
        have hnn : 0 ≤ t / (Nh0 + t) := div_nonneg htpos.le hpos_t.le
        calc (t / (Nh0 + t)) ^ 2 < (Real.sqrt ε) ^ 2 := sq_lt_sq' (by linarith) h3
          _ = ε := Real.sq_sqrt hε.le
      linarith
  · have hmax : max 0 (1 - Nh0 / Nh) = 0 := by
      apply max_eq_left
      have : 1 ≤ Nh0 / Nh := (one_le_div hN).mpr hgt.le
      linarith
    rw [hmax, zero_pow (by norm_num)]
    refine (hasDerivAt_const Nh (0 : ℝ)).congr_of_eventuallyEq ?_
    filter_upwards [eventually_lt_nhds hgt] with u hu
    exact Phi2_eq_zero_of_le hu.le

private noncomputable def Psi4 (R0 R : ℝ) : ℝ :=
  (max 0 (R0 - R)) ^ 5 / (5 * R0 ^ 4)

private lemma Psi4_nonneg {R0 R : ℝ} (h0 : 0 < R0) : 0 ≤ Psi4 R0 R := by
  unfold Psi4
  positivity

private lemma hasDerivAt_posPart_pow5 (u : ℝ) :
    HasDerivAt (fun x : ℝ => (max 0 x) ^ 5 / 5) ((max 0 u) ^ 4) u := by
  rcases lt_trichotomy (0 : ℝ) u with hpos | rfl | hneg
  · have h1 : HasDerivAt (fun x : ℝ => x ^ 5 / 5) (u ^ 4) u :=
      (((hasDerivAt_id' u).pow 5).div_const 5).congr_deriv (by ring)
    rw [max_eq_right hpos.le]
    refine h1.congr_of_eventuallyEq ?_
    filter_upwards [eventually_gt_nhds hpos] with x hx
    rw [max_eq_right hx.le]
  · simp only [max_self, zero_pow (by norm_num : 4 ≠ 0)]
    rw [hasDerivAt_iff_tendsto_slope_zero, Metric.tendsto_nhds]
    intro ε hε
    rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff]
    refine ⟨min 1 (ε / 2), lt_min zero_lt_one (half_pos hε), ?_⟩
    intro t ht hne
    rw [Real.dist_eq, sub_zero] at ht ⊢
    simp only [zero_add, max_self, zero_pow (by norm_num : 5 ≠ 0), zero_div, sub_zero, smul_eq_mul]
    rcases le_or_gt t 0 with htle | htpos
    · rw [max_eq_left htle, zero_pow (by norm_num : 5 ≠ 0), zero_div, mul_zero, abs_zero]
      exact hε
    · rw [max_eq_right htpos.le]
      have h1 : t⁻¹ * (t ^ 5 / 5) = t ^ 4 / 5 := by field_simp [htpos.ne']
      rw [h1, abs_of_nonneg (by positivity)]
      have ht1 : t < 1 := by
        have := lt_of_lt_of_le ht (min_le_left _ _)
        rwa [abs_of_pos htpos] at this
      have hte : t < ε / 2 := by
        have := lt_of_lt_of_le ht (min_le_right _ _)
        rwa [abs_of_pos htpos] at this
      have ht2 : t ^ 2 ≤ t := by nlinarith
      have ht4 : t ^ 4 ≤ t := by nlinarith
      linarith
  · rw [max_eq_left hneg.le, zero_pow (by norm_num : 4 ≠ 0)]
    refine (hasDerivAt_const u (0 : ℝ)).congr_of_eventuallyEq ?_
    filter_upwards [eventually_lt_nhds hneg] with x hx
    rw [max_eq_left hx.le, zero_pow (by norm_num : 5 ≠ 0), zero_div]

private lemma hasDerivAt_Psi4 {R0 R : ℝ} :
    HasDerivAt (Psi4 R0) (-((max 0 (R0 - R)) ^ 4 / R0 ^ 4)) R := by
  have h1 : HasDerivAt (fun x : ℝ => R0 - x) (-1) R := (hasDerivAt_id R).const_sub R0
  have h2 := (hasDerivAt_posPart_pow5 (R0 - R)).comp R h1
  have h3 := h2.div_const (R0 ^ 4)
  refine (h3.congr_of_eventuallyEq (Filter.Eventually.of_forall (fun x => by
    show Psi4 R0 x = ((max 0 (R0 - x)) ^ 5 / 5) / R0 ^ 4
    unfold Psi4; ring))).congr_deriv (by ring)

/-!
### Elementary AM-GM inequalities
-/

private lemma amgm3_cube {a b c : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    3 * a * b * c ≤ a ^ 3 + b ^ 3 + c ^ 3 := by
  have h : a ^ 3 + b ^ 3 + c ^ 3 - 3 * a * b * c =
      (a + b + c) * ((a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2) / 2 := by ring
  have hnn : 0 ≤ (a + b + c) * ((a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2) / 2 := by positivity
  linarith

private lemma amgm3_eq_iff {a b c : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    a ^ 3 + b ^ 3 + c ^ 3 = 3 * a * b * c ↔ a = b ∧ b = c := by
  constructor
  · intro heq
    have h : (a + b + c) * ((a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2) / 2 = 0 := by linarith
    have hsum : (a - b) ^ 2 + (b - c) ^ 2 + (c - a) ^ 2 = 0 := by nlinarith
    exact ⟨by nlinarith [sq_nonneg (a - b), sq_nonneg (b - c), sq_nonneg (c - a)],
           by nlinarith [sq_nonneg (a - b), sq_nonneg (b - c), sq_nonneg (c - a)]⟩
  · rintro ⟨rfl, rfl⟩; ring

private lemma amgm4_fourth (a b c d : ℝ) :
    4 * a * b * c * d ≤ a ^ 4 + b ^ 4 + c ^ 4 + d ^ 4 := by
  have h1 : 0 ≤ (a ^ 2 - b ^ 2) ^ 2 := sq_nonneg _
  have h2 : 0 ≤ (c ^ 2 - d ^ 2) ^ 2 := sq_nonneg _
  have h3 : 0 ≤ (a * b - c * d) ^ 2 := sq_nonneg _
  nlinarith

private lemma exists_pos_cube_root {x : ℝ} (hx : 0 < x) :
    ∃ t : ℝ, 0 < t ∧ t ^ 3 = x := by
  refine ⟨x ^ ((1 : ℝ) / 3), Real.rpow_pos_of_pos hx _, ?_⟩
  rw [← Real.rpow_natCast, ← Real.rpow_mul hx.le]
  norm_num

private lemma exists_pos_fourth_root {x : ℝ} (hx : 0 < x) :
    ∃ s : ℝ, 0 < s ∧ s ^ 4 = x := by
  refine ⟨x ^ ((1 : ℝ) / 4), Real.rpow_pos_of_pos hx _, ?_⟩
  rw [← Real.rpow_natCast, ← Real.rpow_mul hx.le]
  norm_num

private lemma amgm3_pos {p q r : ℝ} (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    ∃ t : ℝ, 0 < t ∧ t ^ 3 = p * q * r ∧ 3 * t ≤ p + q + r := by
  obtain ⟨a, ha, rfl⟩ := exists_pos_cube_root hp
  obtain ⟨b, hb, rfl⟩ := exists_pos_cube_root hq
  obtain ⟨c, hc, rfl⟩ := exists_pos_cube_root hr
  refine ⟨a * b * c, by positivity, by ring, ?_⟩
  have := amgm3_cube ha.le hb.le hc.le
  linarith

/-!
## Part 2: Existence and uniqueness of the endemic equilibrium
-/

private lemma R0_gt_one_iff {P : Params} (hP : P.Legal) :
    1 < R0 P ↔ P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1) < P.betah * P.betav * P.Lamh * P.Lamv := by
  obtain ⟨hLh, hLv, hbh, hbv, hmh, hmv, hd, hr1, hr2⟩ := hP
  have hden : 0 < P.muh * P.muv ^ 2 * (P.muh + P.delt + P.r1) := by positivity
  unfold R0
  rw [show (1 : ℝ) = Real.sqrt 1 by norm_num, Real.sqrt_lt_sqrt_iff (by norm_num)]
  exact one_lt_div hden

private theorem endemicEq_existsUnique (P : Params) (hP : P.Legal) (hR : 1 < R0 P) :
    ∃! e : State, EndemicEq P e := by
  have hR_ineq := (R0_gt_one_iff hP).mp hR
  obtain ⟨hLh, hLv, hbh, hbv, hmh, hmv, hd, hr1, hr2⟩ := hP
  set a : ℝ := P.muh + P.delt + P.r1
  set b : ℝ := P.r2 + P.muh
  have ha : 0 < a := by positivity
  have hb : 0 < b := by positivity
  have hab_sub : 0 < a * b - P.r1 * P.r2 := by
    dsimp only [a, b]
    nlinarith
  set numI : ℝ := b * (P.betah * P.betav * P.Lamh * P.Lamv - P.muh * P.muv ^ 2 * a)
  set denI : ℝ := P.betah * (P.betav * P.Lamv * (a * b - P.r1 * P.r2) + P.muh * a * P.muv * b)
  have hnumI : 0 < numI := mul_pos hb (by linarith)
  have hdenI : 0 < denI := by positivity
  set I0 : ℝ := numI / denI
  have hI0 : 0 < I0 := div_pos hnumI hdenI
  set R0s : ℝ := P.r1 * I0 / b
  have hR0s : 0 < R0s := div_pos (mul_pos hr1 hI0) hb
  set Sv0 : ℝ := P.Lamv / (P.betah * I0 + P.muv)
  have hSv_den : 0 < P.betah * I0 + P.muv := by positivity
  have hSv0 : 0 < Sv0 := div_pos hLv hSv_den
  set Iv0 : ℝ := P.betah * Sv0 * I0 / P.muv
  have hIv0 : 0 < Iv0 := div_pos (by positivity) hmv
  set S0 : ℝ := a * I0 / (P.betav * Iv0)
  have hS0 : 0 < S0 := div_pos (mul_pos ha hI0) (mul_pos hbv hIv0)
  let e : State := ![S0, I0, R0s, Sv0, Iv0]
  have he_int : InInterior e := by
    intro i
    fin_cases i <;> simpa [e]
  have he_eq : field P e = 0 := by
    ext i
    fin_cases i
    · change P.Lamh - P.betav * Iv0 * S0 - P.muh * S0 + P.r2 * R0s = 0
      have hIvS : P.betav * Iv0 * S0 = a * I0 := by
        dsimp only [S0]; field_simp [hbv.ne', hIv0.ne']
      have hS0_alt : S0 = a * P.muv * (P.betah * I0 + P.muv) / (P.betav * P.betah * P.Lamv) := by
        dsimp only [S0, Iv0, Sv0]
        field_simp [hbv.ne', hbh.ne', hLv.ne', hmv.ne', hI0.ne', hSv_den.ne']
      rw [hIvS, hS0_alt]
      dsimp only [R0s, I0, numI, denI]
      field_simp [hb.ne', hbv.ne', hbh.ne', hLv.ne', hdenI.ne']
      ring
    · change P.betav * Iv0 * S0 - a * I0 = 0
      dsimp only [S0]; field_simp [hbv.ne', hIv0.ne']; ring
    · change P.r1 * I0 - b * R0s = 0
      dsimp only [R0s]; field_simp [hb.ne']; ring
    · change P.Lamv - P.betah * Sv0 * I0 - P.muv * Sv0 = 0
      dsimp only [Sv0]; field_simp [hSv_den.ne']; ring
    · change P.betah * Sv0 * I0 - P.muv * Iv0 = 0
      dsimp only [Iv0]; field_simp [hmv.ne']; ring
  refine ⟨e, ⟨he_eq, he_int⟩, ?_⟩
  intro y ⟨hy_eq, hy_int⟩
  have h0 : P.Lamh - P.betav * y 4 * y 0 - P.muh * y 0 + P.r2 * y 2 = 0 := by
    have := congr_fun hy_eq 0; simpa [field] using this
  have h1 : P.betav * y 4 * y 0 - a * y 1 = 0 := by
    have := congr_fun hy_eq 1; simpa [field, a] using this
  have h2 : P.r1 * y 1 - b * y 2 = 0 := by
    have := congr_fun hy_eq 2; simpa [field, b] using this
  have h3 : P.Lamv - P.betah * y 3 * y 1 - P.muv * y 3 = 0 := by
    have := congr_fun hy_eq 3; simpa [field] using this
  have h4 : P.betah * y 3 * y 1 - P.muv * y 4 = 0 := by
    have := congr_fun hy_eq 4; simpa [field] using this
  have hy1 : 0 < y 1 := hy_int 1
  have hy4 : 0 < y 4 := hy_int 4
  have hy2_eq : y 2 = P.r1 * y 1 / b := by
    field_simp [hb.ne']; linarith
  have hy3_den : 0 < P.betah * y 1 + P.muv := by positivity
  have hy3_eq : y 3 = P.Lamv / (P.betah * y 1 + P.muv) := by
    field_simp [hy3_den.ne']; linarith
  have hy4_eq : y 4 = P.betah * y 3 * y 1 / P.muv := by
    field_simp [hmv.ne']; linarith
  have hy0_eq : y 0 = a * y 1 / (P.betav * y 4) := by
    field_simp [hbv.ne', hy4.ne']; linarith
  have hy0_alt : y 0 = a * P.muv * (P.betah * y 1 + P.muv) / (P.betav * P.betah * P.Lamv) := by
    rw [hy0_eq, hy4_eq, hy3_eq]
    field_simp [hbv.ne', hbh.ne', hLv.ne', hmv.ne', hy1.ne', hy3_den.ne']
  have hy1_eq : y 1 = I0 := by
    have h0' : P.Lamh - a * y 1 - P.muh * y 0 + P.r2 * y 2 = 0 := by linarith
    rw [hy0_alt, hy2_eq] at h0'
    have hlin : denI * y 1 = numI := by
      dsimp only [denI, numI]
      have hmul : P.betah * P.betav * P.Lamv * b *
          (P.Lamh - a * y 1 - P.muh * (a * P.muv * (P.betah * y 1 + P.muv) /
            (P.betav * P.betah * P.Lamv)) + P.r2 * (P.r1 * y 1 / b)) = 0 := by
        rw [h0', mul_zero]
      field_simp [hb.ne', hbv.ne', hbh.ne', hLv.ne'] at hmul
      linarith
    dsimp only [I0]
    field_simp [hdenI.ne']
    linarith
  ext i
  fin_cases i
  · change y 0 = S0
    rw [hy0_eq, hy4_eq, hy3_eq, hy1_eq]
  · change y 1 = I0
    exact hy1_eq
  · change y 2 = R0s
    rw [hy2_eq, hy1_eq]
  · change y 3 = Sv0
    rw [hy3_eq, hy1_eq]
  · change y 4 = Iv0
    rw [hy4_eq, hy3_eq, hy1_eq]

private def evalPoly : List ℤ → ℝ → ℝ
  | [], _ => 0
  | c :: cs, x => (c : ℝ) + x * evalPoly cs x

private def polyAdd : List ℤ → List ℤ → List ℤ
  | [], q => q
  | p, [] => p
  | a :: ps, b :: qs => (a + b) :: polyAdd ps qs

private def polyScale (c : ℤ) : List ℤ → List ℤ
  | [] => []
  | a :: ps => (c * a) :: polyScale c ps

private def polyMulLin (a b : ℤ) (p : List ℤ) : List ℤ :=
  polyAdd (polyScale a p) (0 :: polyScale b p)

private def polyHomAux (a b d : ℤ) : List ℤ → List ℤ × List ℤ
  | [] => ([], [1])
  | [c] => ([c], [1])
  | c :: cs =>
    let r := polyHomAux a b d cs
    let ypow' := polyMulLin d d r.2
    (polyAdd (polyScale c ypow') (polyMulLin a b r.1), ypow')

private def polyHomTrans (a b d : ℤ) (cs : List ℤ) : List ℤ :=
  (polyHomAux a b d cs).1

private def polyRayAux (a d : ℤ) : List ℤ → List ℤ × ℤ
  | [] => ([], 1)
  | [c] => ([c], 1)
  | c :: cs =>
    let r := polyRayAux a d cs
    let dpow' := d * r.2
    (polyAdd [c * dpow'] (polyMulLin a 1 r.1), dpow')

private def polyRayTrans (a d : ℤ) (cs : List ℤ) : List ℤ :=
  (polyRayAux a d cs).1

private lemma evalPoly_add (p q : List ℤ) (u : ℝ) :
    evalPoly (polyAdd p q) u = evalPoly p u + evalPoly q u := by
  induction p generalizing q with
  | nil => simp [polyAdd, evalPoly]
  | cons a ps ih =>
    cases q with
    | nil => simp [polyAdd, evalPoly]
    | cons b qs =>
      simp only [polyAdd, evalPoly, Int.cast_add, ih qs]
      ring

private lemma evalPoly_scale (c : ℤ) (p : List ℤ) (u : ℝ) :
    evalPoly (polyScale c p) u = (c : ℝ) * evalPoly p u := by
  induction p with
  | nil => simp [polyScale, evalPoly]
  | cons a ps ih =>
    simp only [polyScale, evalPoly, Int.cast_mul, ih]
    ring

private lemma evalPoly_mulLin (a b : ℤ) (p : List ℤ) (u : ℝ) :
    evalPoly (polyMulLin a b p) u = ((a : ℝ) + (b : ℝ) * u) * evalPoly p u := by
  unfold polyMulLin
  rw [evalPoly_add, evalPoly_scale]
  simp only [evalPoly, Int.cast_zero, zero_add, evalPoly_scale]
  ring

private lemma evalPoly_nonneg_of_all {p : List ℤ} {u : ℝ} (hu : 0 ≤ u)
    (hall : p.all (fun c => decide (0 ≤ c)) = true) :
    0 ≤ evalPoly p u := by
  induction p with
  | nil => simp [evalPoly]
  | cons c ps ih =>
    simp only [List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at hall
    simp only [evalPoly]
    have hc : (0 : ℝ) ≤ (c : ℝ) := by exact_mod_cast hall.1
    exact add_nonneg hc (mul_nonneg hu (ih hall.2))

private lemma evalPoly_homAux (a b d : ℤ) (cs : List ℤ) (x u : ℝ)
    (hys : ((d : ℝ) + (d : ℝ) * u) * x = (a : ℝ) + (b : ℝ) * u) :
    evalPoly (polyHomAux a b d cs).1 u = ((d : ℝ) + (d : ℝ) * u) ^ (cs.length - 1) * evalPoly cs x ∧
    evalPoly (polyHomAux a b d cs).2 u = ((d : ℝ) + (d : ℝ) * u) ^ (cs.length - 1) := by
  induction cs with
  | nil => simp [polyHomAux, evalPoly]
  | cons c cs ih =>
    cases cs with
    | nil => simp [polyHomAux, evalPoly]
    | cons c2 cs2 =>
      simp only [polyHomAux, List.length_cons] at ih ⊢
      rcases ih with ⟨ih1, ih2⟩
      have hlen : (cs2.length + 1 + 1 - 1) = (cs2.length + 1 - 1) + 1 := by omega
      rw [hlen, pow_succ']
      constructor
      · rw [evalPoly_add, evalPoly_scale, evalPoly_mulLin, evalPoly_mulLin, ih1, ih2]
        simp only [evalPoly]
        rw [← hys]; ring
      · rw [evalPoly_mulLin, ih2]

private lemma bernstein_cert (cs : List ℤ) (a b d : ℤ)
    (hd : (0 : ℝ) < d)
    (hcheck : (polyHomTrans a b d cs).all (fun c => decide (0 ≤ c)) = true)
    (x : ℝ) (hlo : (a : ℝ) / d ≤ x) (hhi : x ≤ (b : ℝ) / d)
    (hright : 0 ≤ evalPoly cs ((b : ℝ) / d)) :
    0 ≤ evalPoly cs x := by
  rcases eq_or_lt_of_le hhi with rfl | hlt
  · exact hright
  · set u : ℝ := ((d : ℝ) * x - (a : ℝ)) / ((b : ℝ) - (d : ℝ) * x)
    have hden : (0 : ℝ) < (b : ℝ) - (d : ℝ) * x := by
      have : (d : ℝ) * x < (b : ℝ) := by
        have := mul_lt_mul_of_pos_left hlt hd
        rwa [mul_div_cancel₀ _ hd.ne'] at this
      linarith
    have hnum : (0 : ℝ) ≤ (d : ℝ) * x - (a : ℝ) := by
      have : (a : ℝ) ≤ (d : ℝ) * x := by
        have := mul_le_mul_of_nonneg_left hlo hd.le
        rwa [mul_div_cancel₀ _ hd.ne'] at this
      linarith
    have hu : 0 ≤ u := div_nonneg hnum hden.le
    have hy : 0 < (d : ℝ) + (d : ℝ) * u := by positivity
    have hys : ((d : ℝ) + (d : ℝ) * u) * x = (a : ℝ) + (b : ℝ) * u := by
      dsimp only [u]; field_simp [hden.ne']; ring
    have heq := (evalPoly_homAux a b d cs x u hys).1
    have hnn : 0 ≤ evalPoly (polyHomTrans a b d cs) u :=
      evalPoly_nonneg_of_all hu hcheck
    unfold polyHomTrans at hnn
    rw [heq] at hnn
    exact nonneg_of_mul_nonneg_right hnn (pow_pos hy _)

private lemma evalPoly_rayAux (a d : ℤ) (cs : List ℤ) (x u : ℝ)
    (hdx : (d : ℝ) * x = (a : ℝ) + u) :
    evalPoly (polyRayAux a d cs).1 u = (d : ℝ) ^ (cs.length - 1) * evalPoly cs x ∧
    ((polyRayAux a d cs).2 : ℝ) = (d : ℝ) ^ (cs.length - 1) := by
  induction cs with
  | nil => simp [polyRayAux, evalPoly]
  | cons c cs ih =>
    cases cs with
    | nil => simp [polyRayAux, evalPoly]
    | cons c2 cs2 =>
      simp only [polyRayAux, List.length_cons] at ih ⊢
      rcases ih with ⟨ih1, ih2⟩
      have hlen : (cs2.length + 1 + 1 - 1) = (cs2.length + 1 - 1) + 1 := by omega
      rw [hlen, pow_succ']
      constructor
      · rw [evalPoly_add, evalPoly_mulLin, ih1]
        simp only [evalPoly, Int.cast_mul, ih2, Int.cast_one, one_mul, mul_zero, add_zero]
        rw [← hdx]; ring
      · simp only [Int.cast_mul, ih2]

private lemma shifted_ray_cert (cs : List ℤ) (a d : ℤ)
    (hd : (0 : ℝ) < d)
    (hcheck : (polyRayTrans a d cs).all (fun c => decide (0 ≤ c)) = true)
    (x : ℝ) (hlo : (a : ℝ) / d ≤ x) :
    0 ≤ evalPoly cs x := by
  set u : ℝ := (d : ℝ) * x - (a : ℝ)
  have hu : 0 ≤ u := by
    have : (a : ℝ) ≤ (d : ℝ) * x := by
      have := mul_le_mul_of_nonneg_left hlo hd.le
      rwa [mul_div_cancel₀ _ hd.ne'] at this
    dsimp only [u]; linarith
  have hdx : (d : ℝ) * x = (a : ℝ) + u := by dsimp only [u]; ring
  have heq := (evalPoly_rayAux a d cs x u hdx).1
  have hnn : 0 ≤ evalPoly (polyRayTrans a d cs) u :=
    evalPoly_nonneg_of_all hu hcheck
  unfold polyRayTrans at hnn
  rw [heq] at hnn
  exact nonneg_of_mul_nonneg_right hnn (pow_pos hd _)

private lemma poly_q4_b_nonneg (t : ℝ) (hlo : (9 : ℝ) / 4 ≤ t) :
    0 ≤ 27*t^7 - 52*t^6 - 27*t^4 + 27*t^3 - 9 := by
  have h := shifted_ray_cert [-9, 0, 0, 27, -27, 0, -52, 27] 9 4 (by norm_num) (by decide) t (by simpa using hlo)
  have hid : evalPoly [-9, 0, 0, 27, -27, 0, -52, 27] t = 27*t^7 - 52*t^6 - 27*t^4 + 27*t^3 - 9 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q4_disc_lo (t : ℝ) (hlo : (26 : ℝ) / 25 ≤ t) (hhi : t ≤ (30 : ℝ) / 25) :
    0 ≤ -729*t^14 + 2808*t^13 - 2704*t^12 + 1458*t^11 - 4266*t^10 + 3960*t^9 - 729*t^8 + 1944*t^7 - 1665*t^6 - 486*t^4 + 486*t^3 - 81 := by
  have h := bernstein_cert [-81, 0, 0, 486, -486, 0, -1665, 1944, -729, 3960, -4266, 1458, -2704, 2808, -729] 26 30 25 (by norm_num) (by decide) t
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [-81, 0, 0, 486, -486, 0, -1665, 1944, -729, 3960, -4266, 1458, -2704, 2808, -729] t = -729*t^14 + 2808*t^13 - 2704*t^12 + 1458*t^11 - 4266*t^10 + 3960*t^9 - 729*t^8 + 1944*t^7 - 1665*t^6 - 486*t^4 + 486*t^3 - 81 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q4_disc_hi (t : ℝ) (hlo : (24 : ℝ) / 20 ≤ t) (hhi : t ≤ (45 : ℝ) / 20) :
    0 ≤ -729*t^14 + 2808*t^13 - 2704*t^12 + 1458*t^11 - 4266*t^10 + 3960*t^9 - 729*t^8 + 1944*t^7 - 1665*t^6 - 486*t^4 + 486*t^3 - 81 := by
  have h := bernstein_cert [-81, 0, 0, 486, -486, 0, -1665, 1944, -729, 3960, -4266, 1458, -2704, 2808, -729] 24 45 20 (by norm_num) (by decide) t
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [-81, 0, 0, 486, -486, 0, -1665, 1944, -729, 3960, -4266, 1458, -2704, 2808, -729] t = -729*t^14 + 2808*t^13 - 2704*t^12 + 1458*t^11 - 4266*t^10 + 3960*t^9 - 729*t^8 + 1944*t^7 - 1665*t^6 - 486*t^4 + 486*t^3 - 81 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q2_f1_c2_hi (t : ℝ) (hlo : (3 : ℝ) / 2 ≤ t) :
    0 ≤ 6*t^7 - 11*t^6 + 8*t^3 - 3 := by
  have h := shifted_ray_cert [-3, 0, 0, 8, 0, 0, -11, 6] 3 2 (by norm_num) (by decide) t (by simpa using hlo)
  have hid : evalPoly [-3, 0, 0, 8, 0, 0, -11, 6] t = 6*t^7 - 11*t^6 + 8*t^3 - 3 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q2_f1_c1_hi (t : ℝ) (hlo : (3 : ℝ) / 2 ≤ t) :
    0 ≤ 12*t^7 - 19*t^6 + 10*t^3 - 3 := by
  have h := shifted_ray_cert [-3, 0, 0, 10, 0, 0, -19, 12] 3 2 (by norm_num) (by decide) t (by simpa using hlo)
  have hid : evalPoly [-3, 0, 0, 10, 0, 0, -19, 12] t = 12*t^7 - 19*t^6 + 10*t^3 - 3 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q2_f1_c0_hi (t : ℝ) (hlo : (3 : ℝ) / 2 ≤ t) :
    0 ≤ 6*t^7 - 9*t^6 + 4*t^3 - 1 := by
  have h := shifted_ray_cert [-1, 0, 0, 4, 0, 0, -9, 6] 3 2 (by norm_num) (by decide) t (by simpa using hlo)
  have hid : evalPoly [-1, 0, 0, 4, 0, 0, -9, 6] t = 6*t^7 - 9*t^6 + 4*t^3 - 1 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q2_f1_qA_lo (t : ℝ) (hlo : (2 : ℝ) / 2 ≤ t) (hhi : t ≤ (3 : ℝ) / 2) :
    0 ≤ 30*t^6 - 25*t^5 - 25*t^4 - t^3 + 15*t^2 + 15*t + 3 := by
  have h := bernstein_cert [3, 15, 15, -1, -25, -25, 30] 2 3 2 (by norm_num) (by decide) t
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [3, 15, 15, -1, -25, -25, 30] t = 30*t^6 - 25*t^5 - 25*t^4 - t^3 + 15*t^2 + 15*t + 3 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q2_f1_qD_lo (t : ℝ) (hlo : (2 : ℝ) / 2 ≤ t) (hhi : t ≤ (3 : ℝ) / 2) :
    0 ≤ -15000*t^10 + 20075*t^9 + 22425*t^8 + 16866*t^7 - 10366*t^6 - 12975*t^5 - 4041*t^4 - 34*t^3 + 1350*t^2 - 321*t + 21 := by
  have h := bernstein_cert [21, -321, 1350, -34, -4041, -12975, -10366, 16866, 22425, 20075, -15000] 2 3 2 (by norm_num) (by decide) t
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [21, -321, 1350, -34, -4041, -12975, -10366, 16866, 22425, 20075, -15000] t = -15000*t^10 + 20075*t^9 + 22425*t^8 + 16866*t^7 - 10366*t^6 - 12975*t^5 - 4041*t^4 - 34*t^3 + 1350*t^2 - 321*t + 21 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_1_z (z : ℝ) (hlo : (0 : ℝ) / 1 ≤ z) (hhi : z ≤ (1 : ℝ) / 1) :
    0 ≤ -20736*z^18 + 290304*z^17 - 1886976*z^16 + 7547904*z^15 - 20784384*z^14 + 41707008*z^13 - 62684928*z^12 + 70751232*z^11 - 58136832*z^10 + 31062528*z^9 - 5495040*z^8 - 6773760*z^7 + 6404352*z^6 - 1860096*z^5 - 632064*z^4 + 635904*z^3 - 41728*z^2 - 86528*z + 28416 := by
  have h := bernstein_cert [28416, -86528, -41728, 635904, -632064, -1860096, 6404352, -6773760, -5495040, 31062528, -58136832, 70751232, -62684928, 41707008, -20784384, 7547904, -1886976, 290304, -20736] 0 1 1 (by norm_num) (by decide) z
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [28416, -86528, -41728, 635904, -632064, -1860096, 6404352, -6773760, -5495040, 31062528, -58136832, 70751232, -62684928, 41707008, -20784384, 7547904, -1886976, 290304, -20736] z = -20736*z^18 + 290304*z^17 - 1886976*z^16 + 7547904*z^15 - 20784384*z^14 + 41707008*z^13 - 62684928*z^12 + 70751232*z^11 - 58136832*z^10 + 31062528*z^9 - 5495040*z^8 - 6773760*z^7 + 6404352*z^6 - 1860096*z^5 - 632064*z^4 + 635904*z^3 - 41728*z^2 - 86528*z + 28416 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_3_lin (s : ℝ) (hlo : (0 : ℝ) / 8 ≤ s) (hhi : s ≤ (7 : ℝ) / 8) :
    0 ≤ -6*s^20 + 24*s^16 - 39*s^12 + 33*s^8 - 16*s^4 + 4*s := by
  have h := bernstein_cert [0, 4, 0, 0, -16, 0, 0, 0, 33, 0, 0, 0, -39, 0, 0, 0, 24, 0, 0, 0, -6] 0 7 8 (by norm_num) (by decide) s
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [0, 4, 0, 0, -16, 0, 0, 0, 33, 0, 0, 0, -39, 0, 0, 0, 24, 0, 0, 0, -6] s = -6*s^20 + 24*s^16 - 39*s^12 + 33*s^8 - 16*s^4 + 4*s := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_3_vtx (s : ℝ) (hlo : (7 : ℝ) / 8 ≤ s) (hhi : s ≤ (8 : ℝ) / 8) :
    0 ≤ 24*s^20 - 120*s^16 + 240*s^12 - 240*s^8 + 124*s^4 - 16*s - 12 := by
  have h := bernstein_cert [-12, -16, 0, 0, 124, 0, 0, 0, -240, 0, 0, 0, 240, 0, 0, 0, -120, 0, 0, 0, 24] 7 8 8 (by norm_num) (by decide) s
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [-12, -16, 0, 0, 124, 0, 0, 0, -240, 0, 0, 0, 240, 0, 0, 0, -120, 0, 0, 0, 24] s = 24*s^20 - 120*s^16 + 240*s^12 - 240*s^8 + 124*s^4 - 16*s - 12 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_3_at1 (s : ℝ) (hlo : (7 : ℝ) / 8 ≤ s) (hhi : s ≤ (8 : ℝ) / 8) :
    0 ≤ -24*s^18 - 48*s^17 - 72*s^16 - 96*s^15 - 12*s^14 + 72*s^13 + 156*s^12 + 240*s^11 + 132*s^10 + 24*s^9 - 84*s^8 - 192*s^7 - 129*s^6 - 66*s^5 - 3*s^4 + 60*s^3 + 41*s^2 + 22*s + 3 := by
  have h := bernstein_cert [3, 22, 41, 60, -3, -66, -129, -192, -84, 24, 132, 240, 156, 72, -12, -96, -72, -48, -24] 7 8 8 (by norm_num) (by decide) s
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [3, 22, 41, 60, -3, -66, -129, -192, -84, 24, 132, 240, 156, 72, -12, -96, -72, -48, -24] s = -24*s^18 - 48*s^17 - 72*s^16 - 96*s^15 - 12*s^14 + 72*s^13 + 156*s^12 + 240*s^11 + 132*s^10 + 24*s^9 - 84*s^8 - 192*s^7 - 129*s^6 - 66*s^5 - 3*s^4 + 60*s^3 + 41*s^2 + 22*s + 3 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_2_sub1 (t : ℝ) (hlo : (3 : ℝ) / 5 ≤ t) (hhi : t ≤ (5 : ℝ) / 5) :
    0 ≤ 9*t^15 + 54*t^14 + 189*t^13 + 441*t^12 + 756*t^11 + 945*t^10 + 7731*t^9 + 14148*t^8 + 15804*t^7 + 10445*t^6 + 4431*t^5 + 780*t^4 - 185*t^3 - 189*t^2 - 54*t - 9 := by
  have h := bernstein_cert [-9, -54, -189, -185, 780, 4431, 10445, 15804, 14148, 7731, 945, 756, 441, 189, 54, 9] 3 5 5 (by norm_num) (by decide) t
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [-9, -54, -189, -185, 780, 4431, 10445, 15804, 14148, 7731, 945, 756, 441, 189, 54, 9] t = 9*t^15 + 54*t^14 + 189*t^13 + 441*t^12 + 756*t^11 + 945*t^10 + 7731*t^9 + 14148*t^8 + 15804*t^7 + 10445*t^6 + 4431*t^5 + 780*t^4 - 185*t^3 - 189*t^2 - 54*t - 9 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_2_sub2a (t : ℝ) (hlo : (5 : ℝ) / 10 ≤ t) (hhi : t ≤ (9 : ℝ) / 10) :
    0 ≤ 1769472*t^14 - 1179648*t^12 - 1835008*t^11 - 262144*t^10 + 524288*t^9 + 655117*t^8 + 261172*t^7 + 63106*t^6 - 3888*t^5 - 4617*t^4 - 3888*t^3 - 2430*t^2 - 972*t - 243 := by
  have h := bernstein_cert [-243, -972, -2430, -3888, -4617, -3888, 63106, 261172, 655117, 524288, -262144, -1835008, -1179648, 0, 1769472] 5 9 10 (by norm_num) (by decide) t
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [-243, -972, -2430, -3888, -4617, -3888, 63106, 261172, 655117, 524288, -262144, -1835008, -1179648, 0, 1769472] t = 1769472*t^14 - 1179648*t^12 - 1835008*t^11 - 262144*t^10 + 524288*t^9 + 655117*t^8 + 261172*t^7 + 63106*t^6 - 3888*t^5 - 4617*t^4 - 3888*t^3 - 2430*t^2 - 972*t - 243 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_2_sub2b_deg8 (t : ℝ) (hlo : (0 : ℝ) / 2 ≤ t) (hhi : t ≤ (1 : ℝ) / 2) :
    0 ≤ 10898*t^8 + 7555*t^7 - 899*t^6 - 3974*t^5 - 1469*t^4 - 95*t^3 + 370*t^2 + 148*t + 37 := by
  have h := bernstein_cert [37, 148, 370, -95, -1469, -3974, -899, 7555, 10898] 0 1 2 (by norm_num) (by decide) t
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [37, 148, 370, -95, -1469, -3974, -899, 7555, 10898] t = 10898*t^8 + 7555*t^7 - 899*t^6 - 3974*t^5 - 1469*t^4 - 95*t^3 + 370*t^2 + 148*t + 37 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_4Ai (t : ℝ) (hlo : (9 : ℝ) / 10 ≤ t) (hhi : t ≤ (10 : ℝ) / 10) :
    0 ≤ 36*t^15 + 216*t^14 + 756*t^13 + 1764*t^12 + 3024*t^11 + 3780*t^10 + 6732*t^9 + 8208*t^8 + 6768*t^7 + 2356*t^6 - 1092*t^5 - 2256*t^4 - 1636*t^3 - 756*t^2 - 216*t - 36 := by
  have h := bernstein_cert [-36, -216, -756, -1636, -2256, -1092, 2356, 6768, 8208, 6732, 3780, 3024, 1764, 756, 216, 36] 9 10 10 (by norm_num) (by decide) t
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [-36, -216, -756, -1636, -2256, -1092, 2356, 6768, 8208, 6732, 3780, 3024, 1764, 756, 216, 36] t = 36*t^15 + 216*t^14 + 756*t^13 + 1764*t^12 + 3024*t^11 + 3780*t^10 + 6732*t^9 + 8208*t^8 + 6768*t^7 + 2356*t^6 - 1092*t^5 - 2256*t^4 - 1636*t^3 - 756*t^2 - 216*t - 36 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_4Aii_deg5 (t : ℝ) (hlo : (9 : ℝ) / 10 ≤ t) (hhi : t ≤ (10 : ℝ) / 10) :
    0 ≤ 6*t^5 + 3*t^4 - 3*t^2 - 2*t - 1 := by
  have h := bernstein_cert [-1, -2, -3, 0, 3, 6] 9 10 10 (by norm_num) (by decide) t
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [-1, -2, -3, 0, 3, 6] t = 6*t^5 + 3*t^4 - 3*t^2 - 2*t - 1 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_4B_c2_910 (s : ℝ) (hlo : (0 : ℝ) / 10 ≤ s) (hhi : s ≤ (9 : ℝ) / 10) :
    0 ≤ -24*s^20 + 132*s^16 - 288*s^12 + 312*s^8 - 172*s^4 + 16*s + 24 := by
  have h := bernstein_cert [24, 16, 0, 0, -172, 0, 0, 0, 312, 0, 0, 0, -288, 0, 0, 0, 132, 0, 0, 0, -24] 0 9 10 (by norm_num) (by decide) s
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [24, 16, 0, 0, -172, 0, 0, 0, 312, 0, 0, 0, -288, 0, 0, 0, 132, 0, 0, 0, -24] s = -24*s^20 + 132*s^16 - 288*s^12 + 312*s^8 - 172*s^4 + 16*s + 24 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_4B_c1_910 (s : ℝ) (hlo : (0 : ℝ) / 10 ≤ s) (hhi : s ≤ (9 : ℝ) / 10) :
    0 ≤ -384*s^20 + 1824*s^16 - 3456*s^12 + 3280*s^8 - 1632*s^4 + 256*s + 115 := by
  have h := bernstein_cert [115, 256, 0, 0, -1632, 0, 0, 0, 3280, 0, 0, 0, -3456, 0, 0, 0, 1824, 0, 0, 0, -384] 0 9 10 (by norm_num) (by decide) s
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [115, 256, 0, 0, -1632, 0, 0, 0, 3280, 0, 0, 0, -3456, 0, 0, 0, 1824, 0, 0, 0, -384] s = -384*s^20 + 1824*s^16 - 3456*s^12 + 3280*s^8 - 1632*s^4 + 256*s + 115 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_4B_c0_910 (s : ℝ) (hlo : (0 : ℝ) / 10 ≤ s) (hhi : s ≤ (9 : ℝ) / 10) :
    0 ≤ -384*s^20 + 1728*s^16 - 3072*s^12 + 2736*s^8 - 1312*s^4 + 256*s + 47 := by
  have h := bernstein_cert [47, 256, 0, 0, -1312, 0, 0, 0, 2736, 0, 0, 0, -3072, 0, 0, 0, 1728, 0, 0, 0, -384] 0 9 10 (by norm_num) (by decide) s
    (by simpa using hlo) (by simpa using hhi)
    (by simp [evalPoly]; norm_num)
  have hid : evalPoly [47, 256, 0, 0, -1312, 0, 0, 0, 2736, 0, 0, 0, -3072, 0, 0, 0, 1728, 0, 0, 0, -384] s = -384*s^20 + 1728*s^16 - 3072*s^12 + 2736*s^8 - 1312*s^4 + 256*s + 47 := by
    simp [evalPoly]; ring
  linarith

private lemma poly_q3_2_sub2b (t : ℝ) (hlo : (0 : ℝ) / 2 ≤ t) (hhi : t ≤ (1 : ℝ) / 2) :
    0 ≤ 46656*t^26 + 186624*t^25 + 466560*t^24 + 758160*t^23 + 933120*t^22 + 863136*t^21 + 644220*t^20 + 365472*t^19 + 125208*t^18 - 65053*t^17 - 164416*t^16 - 173458*t^15 - 118525*t^14 - 74347*t^13 - 41350*t^12 - 25057*t^11 + 7025*t^10 + 20573*t^9 + 22915*t^8 + 7555*t^7 - 899*t^6 - 3974*t^5 - 1469*t^4 - 95*t^3 + 370*t^2 + 148*t + 37 := by
  have ht0 : 0 ≤ t := by linarith
  have ht1 : t ≤ 1 / 2 := by linarith
  have hq := poly_q3_2_sub2b_deg8 t hlo hhi
  have ht8 : 0 ≤ t ^ 8 := by positivity
  have h11 : t ^ 11 ≤ (1 / 2 : ℝ) ^ 3 * t ^ 8 := by
    have : t ^ 3 ≤ (1 / 2 : ℝ) ^ 3 := pow_le_pow_left₀ ht0 ht1 3
    calc t ^ 11 = t ^ 3 * t ^ 8 := by ring
      _ ≤ (1 / 2 : ℝ) ^ 3 * t ^ 8 := mul_le_mul_of_nonneg_right this ht8
  have h12 : t ^ 12 ≤ (1 / 2 : ℝ) ^ 4 * t ^ 8 := by
    have : t ^ 4 ≤ (1 / 2 : ℝ) ^ 4 := pow_le_pow_left₀ ht0 ht1 4
    calc t ^ 12 = t ^ 4 * t ^ 8 := by ring
      _ ≤ (1 / 2 : ℝ) ^ 4 * t ^ 8 := mul_le_mul_of_nonneg_right this ht8
  have h13 : t ^ 13 ≤ (1 / 2 : ℝ) ^ 5 * t ^ 8 := by
    have : t ^ 5 ≤ (1 / 2 : ℝ) ^ 5 := pow_le_pow_left₀ ht0 ht1 5
    calc t ^ 13 = t ^ 5 * t ^ 8 := by ring
      _ ≤ (1 / 2 : ℝ) ^ 5 * t ^ 8 := mul_le_mul_of_nonneg_right this ht8
  have h14 : t ^ 14 ≤ (1 / 2 : ℝ) ^ 6 * t ^ 8 := by
    have : t ^ 6 ≤ (1 / 2 : ℝ) ^ 6 := pow_le_pow_left₀ ht0 ht1 6
    calc t ^ 14 = t ^ 6 * t ^ 8 := by ring
      _ ≤ (1 / 2 : ℝ) ^ 6 * t ^ 8 := mul_le_mul_of_nonneg_right this ht8
  have h15 : t ^ 15 ≤ (1 / 2 : ℝ) ^ 7 * t ^ 8 := by
    have : t ^ 7 ≤ (1 / 2 : ℝ) ^ 7 := pow_le_pow_left₀ ht0 ht1 7
    calc t ^ 15 = t ^ 7 * t ^ 8 := by ring
      _ ≤ (1 / 2 : ℝ) ^ 7 * t ^ 8 := mul_le_mul_of_nonneg_right this ht8
  have h16 : t ^ 16 ≤ (1 / 2 : ℝ) ^ 8 * t ^ 8 := by
    have : t ^ 8 ≤ (1 / 2 : ℝ) ^ 8 := pow_le_pow_left₀ ht0 ht1 8
    calc t ^ 16 = t ^ 8 * t ^ 8 := by ring
      _ ≤ (1 / 2 : ℝ) ^ 8 * t ^ 8 := mul_le_mul_of_nonneg_right this ht8
  have h17 : t ^ 17 ≤ (1 / 2 : ℝ) ^ 9 * t ^ 8 := by
    have : t ^ 9 ≤ (1 / 2 : ℝ) ^ 9 := pow_le_pow_left₀ ht0 ht1 9
    calc t ^ 17 = t ^ 9 * t ^ 8 := by ring
      _ ≤ (1 / 2 : ℝ) ^ 9 * t ^ 8 := mul_le_mul_of_nonneg_right this ht8
  have hpos_hi : 0 ≤ 46656*t^26 + 186624*t^25 + 466560*t^24 + 758160*t^23 + 933120*t^22 +
      863136*t^21 + 644220*t^20 + 365472*t^19 + 125208*t^18 + 7025*t^10 + 20573*t^9 := by positivity
  linarith

/-!
## Part 4: Parameter-free quadrant inequalities
-/

private lemma negF_ge_two_thirds {t : ℝ} (ht : 1 ≤ t) :
    2 / 3 * (1 - 1 / t ^ 3) ^ 2 ≤ 3 * t + 1 / t ^ 3 - 4 := by
  have ht0 : 0 < t := by linarith
  have hdiff : (3 * t + 1 / t ^ 3 - 4) - 2 / 3 * (1 - 1 / t ^ 3) ^ 2 =
      (t - 1) ^ 3 * (9 * t ^ 4 + 13 * t ^ 3 + 12 * t ^ 2 + 6 * t + 2) / (3 * t ^ 6) := by
    field_simp [ht0.ne']; ring
  have h1 : 0 ≤ t - 1 := by linarith
  have hnn : 0 ≤ (t - 1) ^ 3 * (9 * t ^ 4 + 13 * t ^ 3 + 12 * t ^ 2 + 6 * t + 2) / (3 * t ^ 6) := by
    positivity
  linarith

private lemma negF_ge_eight_thirds {t z : ℝ} (ht : 1 ≤ t) (hz : 1 ≤ z) :
    (z - 1) * (t ^ 3 - z) / (t ^ 3 * z) ≤ 3 / 8 * (3 * t + 1 / t ^ 3 - 4) := by
  have ht0 : 0 < t := by linarith
  have hz0 : 0 < z := by linarith
  set s : ℝ := Real.sqrt t
  have hs1 : 1 ≤ s := Real.one_le_sqrt.mpr ht
  have hs0 : 0 < s := by linarith
  have hs2 : s ^ 2 = t := Real.sq_sqrt ht0.le
  have hs6 : s ^ 6 = t ^ 3 := by calc s ^ 6 = (s ^ 2) ^ 3 := by ring
    _ = t ^ 3 := by rw [hs2]
  have hstep1 : (z - 1) * (t ^ 3 - z) / (t ^ 3 * z) ≤ (1 - 1 / s ^ 3) ^ 2 := by
    have hid : (1 - 1 / s ^ 3) ^ 2 - (z - 1) * (t ^ 3 - z) / (t ^ 3 * z) =
        (z - s ^ 3) ^ 2 / (s ^ 6 * z) := by
      rw [← hs6]; field_simp [hs0.ne', hz0.ne']; ring
    have hnn : 0 ≤ (z - s ^ 3) ^ 2 / (s ^ 6 * z) := by positivity
    linarith
  have hstep2 : (1 - 1 / s ^ 3) ^ 2 ≤ 3 / 8 * (3 * t + 1 / t ^ 3 - 4) := by
    have hid : 3 / 8 * (3 * t + 1 / t ^ 3 - 4) - (1 - 1 / s ^ 3) ^ 2 =
        (s - 1) ^ 3 * (9 * s ^ 5 + 27 * s ^ 4 + 34 * s ^ 3 + 30 * s ^ 2 + 15 * s + 5) / (8 * s ^ 6) := by
      rw [← hs2]; field_simp [hs0.ne']; ring
    have h1 : 0 ≤ s - 1 := by linarith
    have hnn : 0 ≤ (s - 1) ^ 3 * (9 * s ^ 5 + 27 * s ^ 4 + 34 * s ^ 3 + 30 * s ^ 2 + 15 * s + 5) / (8 * s ^ 6) := by
      positivity
    linarith
  linarith

private lemma negF_ge_q2_piece1_plus {t z : ℝ} (ht : 1 ≤ t) (hz : 1 ≤ z) :
    (z - 1) * (t ^ 3 - z) / (t ^ 3 * z) + (1 - 1 / z) ^ 2 / 2 ≤ 3 * t + 1 / t ^ 3 - 4 := by
  have ht0 : 0 < t := by linarith
  have hz0 : 0 < z := by linarith
  obtain ⟨w, hw0, hw4⟩ := exists_pos_fourth_root (inv_pos.mpr hz0)
  have hw1 : w ≤ 1 := by
    by_contra hgt
    push_neg at hgt
    have h1 : 1 < w ^ 4 := one_lt_pow₀ hgt (by norm_num)
    rw [hw4] at h1
    have h2 : z⁻¹ ≤ 1 := inv_le_one_of_one_le₀ hz
    linarith
  have hz_eq : z = 1 / w ^ 4 := by
    rw [hw4, one_div, inv_inv]
  have hamgm : 4 / w ≤ 3 * t + 1 / (t ^ 3 * w ^ 4) := by
    have hid : 3 * t + 1 / (t ^ 3 * w ^ 4) - 4 / w =
        (t * w - 1) ^ 2 * (3 * t ^ 2 * w ^ 2 + 2 * t * w + 1) / (t ^ 3 * w ^ 4) := by
      field_simp [ht0.ne', hw0.ne']; ring
    have hnn : 0 ≤ (t * w - 1) ^ 2 * (3 * t ^ 2 * w ^ 2 + 2 * t * w + 1) / (t ^ 3 * w ^ 4) := by
      positivity
    linarith
  have hpoly : 0 ≤ 8 + 4 * w ^ 5 - 11 * w - w ^ 9 := by
    have hfac : 8 + 4 * w ^ 5 - 11 * w - w ^ 9 =
        (1 - w) ^ 2 * (4 + (1 - w ^ 3) + (1 - w ^ 7) + 2 * (1 - w ^ 6) +
          3 * (w - w ^ 5) + 2 * (w - w ^ 4) + 2 * (w ^ 2 - w ^ 4)) := by ring
    rw [hfac]
    have hw3 : w ^ 3 ≤ 1 := pow_le_one₀ hw0.le hw1
    have hw4' : w ^ 4 ≤ w := by nlinarith
    have hw4'' : w ^ 4 ≤ w ^ 2 := by
      have : w ^ 2 ≤ 1 := pow_le_one₀ hw0.le hw1
      nlinarith
    have hw5 : w ^ 5 ≤ w := by
      have : w ^ 4 ≤ 1 := pow_le_one₀ hw0.le hw1
      nlinarith
    have hw6 : w ^ 6 ≤ 1 := pow_le_one₀ hw0.le hw1
    have hw7 : w ^ 7 ≤ 1 := pow_le_one₀ hw0.le hw1
    nlinarith [sq_nonneg (1 - w)]
  have hstep : 11 / 2 + w ^ 8 / 2 ≤ 4 / w + 2 * w ^ 4 := by
    have hid : (4 / w + 2 * w ^ 4) - (11 / 2 + w ^ 8 / 2) = (8 + 4 * w ^ 5 - 11 * w - w ^ 9) / (2 * w) := by
      field_simp [hw0.ne']; ring
    have hnn : 0 ≤ (8 + 4 * w ^ 5 - 11 * w - w ^ 9) / (2 * w) := div_nonneg hpoly (by linarith)
    linarith
  have hfinal : (3 * t + 1 / t ^ 3 - 4) - ((z - 1) * (t ^ 3 - z) / (t ^ 3 * z) + (1 - 1 / z) ^ 2 / 2) =
      (3 * t + 1 / (t ^ 3 * w ^ 4) - 4 / w) + ((4 / w + 2 * w ^ 4) - (11 / 2 + w ^ 8 / 2)) := by
    rw [hz_eq]; field_simp [ht0.ne', hw0.ne']; ring
  linarith

private lemma q2_f1_nonneg {t y : ℝ} (ht : 1 ≤ t) (hy : 1 ≤ y) :
    1 / 2 * (1 - 1 / t ^ 3) ^ 2 * y ≤
      (3 * t + 1 / t ^ 3 - 4) + 1 / 2 * (y - 1) * (min (1 - 1 / t ^ 3) (1 - 1 / y)) ^ 2 := by
  have ht0 : 0 < t := by linarith
  have hy0 : 0 < y := by linarith
  rcases le_or_gt (t ^ 3) y with hle | hlt
  · have hmin : min (1 - 1 / t ^ 3) (1 - 1 / y) = 1 - 1 / t ^ 3 := by
      apply min_eq_left
      have : 1 / y ≤ 1 / t ^ 3 := one_div_le_one_div_of_le (by positivity) hle
      linarith
    rw [hmin]
    have h1 := negF_ge_two_thirds ht
    have h2 : 0 ≤ (1 - 1 / t ^ 3) ^ 2 := sq_nonneg _
    linarith
  · have hmin : min (1 - 1 / t ^ 3) (1 - 1 / y) = 1 - 1 / y := by
      apply min_eq_right
      have : 1 / t ^ 3 ≤ 1 / y := one_div_le_one_div_of_le hy0 hlt.le
      linarith
    rw [hmin]
    set r : ℝ := y - 1
    have hr : 0 ≤ r := by dsimp only [r]; linarith
    have hy_eq : y = 1 + r := by dsimp only [r]; ring
    suffices hnum : 0 ≤ (2 * t ^ 3 - 1) * r ^ 3 +
        (6 * t ^ 7 - 11 * t ^ 6 + 8 * t ^ 3 - 3) * r ^ 2 +
        (12 * t ^ 7 - 19 * t ^ 6 + 10 * t ^ 3 - 3) * r +
        (6 * t ^ 7 - 9 * t ^ 6 + 4 * t ^ 3 - 1) by
      have hid : ((3 * t + 1 / t ^ 3 - 4) + 1 / 2 * (y - 1) * (1 - 1 / y) ^ 2 -
          1 / 2 * (1 - 1 / t ^ 3) ^ 2 * y) * (2 * t ^ 6 * y ^ 2) =
          (2 * t ^ 3 - 1) * r ^ 3 +
          (6 * t ^ 7 - 11 * t ^ 6 + 8 * t ^ 3 - 3) * r ^ 2 +
          (12 * t ^ 7 - 19 * t ^ 6 + 10 * t ^ 3 - 3) * r +
          (6 * t ^ 7 - 9 * t ^ 6 + 4 * t ^ 3 - 1) := by
        rw [hy_eq]; field_simp [ht0.ne', (show (1 : ℝ) + r ≠ 0 by linarith)]; ring
      have hpos : 0 < 2 * t ^ 6 * y ^ 2 := by positivity
      have hmul : 0 ≤ ((3 * t + 1 / t ^ 3 - 4) + 1 / 2 * (y - 1) * (1 - 1 / y) ^ 2 -
          1 / 2 * (1 - 1 / t ^ 3) ^ 2 * y) * (2 * t ^ 6 * y ^ 2) := by
        rw [hid]; exact hnum
      linarith [nonneg_of_mul_nonneg_left hmul hpos]
    rcases le_or_gt (3 / 2 : ℝ) t with ht_hi | ht_lo
    · have hc3 : 0 ≤ 2 * t ^ 3 - 1 := by nlinarith
      have hc2 := poly_q2_f1_c2_hi t ht_hi
      have hc1 := poly_q2_f1_c1_hi t ht_hi
      have hc0 := poly_q2_f1_c0_hi t ht_hi
      positivity
    · rcases eq_or_lt_of_le ht with rfl | ht_gt1
      · nlinarith [pow_nonneg hr 3]
      · set c3 : ℝ := 2 * t ^ 3 - 1
        set c2 : ℝ := 6 * t ^ 7 - 11 * t ^ 6 + 8 * t ^ 3 - 3
        set c1 : ℝ := 12 * t ^ 7 - 19 * t ^ 6 + 10 * t ^ 3 - 3
        set c0 : ℝ := 6 * t ^ 7 - 9 * t ^ 6 + 4 * t ^ 3 - 1
        set m : ℝ := 6 / 5 * (t - 1)
        set A : ℝ := c2 + 2 * c3 * m
        set B : ℝ := c1 - c3 * m ^ 2
        have hc3 : 0 < c3 := by dsimp only [c3]; nlinarith
        have ht1 : 0 < t - 1 := by linarith
        have hqA := poly_q2_f1_qA_lo t (by linarith) (by linarith)
        have hqD := poly_q2_f1_qD_lo t (by linarith) (by linarith)
        have hA_eq : 5 * A = (t - 1) * (30*t^6 - 25*t^5 - 25*t^4 - t^3 + 15*t^2 + 15*t + 3) := by
          dsimp only [A, c2, c3, m]; ring
        have hA_nn : 0 ≤ A := by
          have : 0 ≤ 5 * A := by rw [hA_eq]; exact mul_nonneg ht1.le hqA
          linarith
        have hD_eq : 625 * (4 * A * c0 - B ^ 2) = (t - 1) ^ 3 *
            (-15000*t^10 + 20075*t^9 + 22425*t^8 + 16866*t^7 - 10366*t^6 - 12975*t^5 -
              4041*t^4 - 34*t^3 + 1350*t^2 - 321*t + 21) := by
          dsimp only [A, B, c3, c2, c1, c0, m]; ring
        have hD_nn : 0 ≤ 4 * A * c0 - B ^ 2 := by
          have : 0 ≤ 625 * (4 * A * c0 - B ^ 2) := by
            rw [hD_eq]; exact mul_nonneg (pow_nonneg ht1.le 3) hqD
          linarith
        have hc0_nn : 0 ≤ c0 := by
          have : c0 = (t - 1) ^ 2 * (6 * t ^ 5 + 3 * t ^ 4 - 3 * t ^ 2 - 2 * t - 1) := by
            dsimp only [c0]; ring
          rw [this]
          have h5 : 0 ≤ 6 * t ^ 5 + 3 * t ^ 4 - 3 * t ^ 2 - 2 * t - 1 := by
            have : 6 * t ^ 5 + 3 * t ^ 4 - 3 * t ^ 2 - 2 * t - 1 =
                (t - 1) * (6 * t ^ 4 + 9 * t ^ 3 + 9 * t ^ 2 + 6 * t + 4) + 3 := by ring
            rw [this]; nlinarith [pow_nonneg ht0.le 4, pow_nonneg ht0.le 3, sq_nonneg t]
          exact mul_nonneg (sq_nonneg _) h5
        have hquad : 0 ≤ A * r ^ 2 + B * r + c0 := by
          rcases eq_or_lt_of_le hA_nn with hA0 | hApos
          · rw [← hA0] at hD_nn ⊢
            have hB0 : B = 0 := by nlinarith [sq_nonneg B]
            rw [hB0]; linarith
          · have hsq : 4 * A * (A * r ^ 2 + B * r + c0) = (2 * A * r + B) ^ 2 + (4 * A * c0 - B ^ 2) := by ring
            have hnn : 0 ≤ 4 * A * (A * r ^ 2 + B * r + c0) := by
              rw [hsq]; exact add_nonneg (sq_nonneg _) hD_nn
            exact nonneg_of_mul_nonneg_right hnn (by linarith)
        have hdecomp : c3 * r ^ 3 + c2 * r ^ 2 + c1 * r + c0 =
            c3 * r * (r - m) ^ 2 + (A * r ^ 2 + B * r + c0) := by
          dsimp only [A, B]; ring
        rw [hdecomp]
        have hterm1 : 0 ≤ c3 * r * (r - m) ^ 2 := by positivity
        linarith

private lemma q2_side12_quad {u y : ℝ} (hu0 : 0 ≤ u) (hu1 : u ≤ 1) (hy : 1 ≤ y) :
    1 / 2 * u ^ 2 * y - u * (y - 1) ^ 2 / (2 + u * y) ≤ 13 / 12 * u ^ 2 := by
  have hden : 0 < 2 + u * y := by nlinarith
  suffices h : 0 ≤ u * ((12 - 6 * u ^ 2) * y ^ 2 + (13 * u ^ 2 - 12 * u - 24) * y + (12 + 26 * u)) by
    have hid : (13 / 12 * u ^ 2 - (1 / 2 * u ^ 2 * y - u * (y - 1) ^ 2 / (2 + u * y))) * (12 * (2 + u * y)) =
        u * ((12 - 6 * u ^ 2) * y ^ 2 + (13 * u ^ 2 - 12 * u - 24) * y + (12 + 26 * u)) := by
      field_simp [hden.ne']; ring
    have hmul : 0 ≤ (13 / 12 * u ^ 2 - (1 / 2 * u ^ 2 * y - u * (y - 1) ^ 2 / (2 + u * y))) * (12 * (2 + u * y)) := by
      rw [hid]; exact h
    linarith [nonneg_of_mul_nonneg_left hmul (by linarith : (0 : ℝ) < 12 * (2 + u * y))]
  apply mul_nonneg hu0
  set A : ℝ := 12 - 6 * u ^ 2
  set B : ℝ := 13 * u ^ 2 - 12 * u - 24
  set C : ℝ := 12 + 26 * u
  have hA : 0 < A := by dsimp only [A]; nlinarith
  have hD : 0 ≤ 4 * A * C - B ^ 2 := by
    have hid : 4 * A * C - B ^ 2 = u * (672 + 192 * u - 312 * u ^ 2 - 169 * u ^ 3) := by
      dsimp only [A, B, C]; ring
    rw [hid]
    apply mul_nonneg hu0
    have hu2 : u ^ 2 ≤ 1 := by nlinarith
    have hu3 : u ^ 3 ≤ 1 := by nlinarith
    nlinarith
  have hsq : 4 * A * (A * y ^ 2 + B * y + C) = (2 * A * y + B) ^ 2 + (4 * A * C - B ^ 2) := by ring
  nlinarith [sq_nonneg (2 * A * y + B)]

set_option maxHeartbeats 800000 in
private lemma q2_core_ineq {t y z pI pR : ℝ} (ht : 1 ≤ t) (hy : 1 < y) (hz : 1 ≤ z)
    (hpI : 0 ≤ pI) (hpR : 0 ≤ pR) (hp : pI + pR ≤ 1) :
    min (1 / 2 * (1 - 1 / t ^ 3) ^ 2 * y * pI) ((1 - 1 / t ^ 3) * (z - 1) * pI) ≤
      (1 - 3 / 8 * pR) * (3 * t + 1 / t ^ 3 - 4) +
        1 / 2 * (y - 1) * ((1 - 1 / t ^ 3) - pI * max 0 (1 / y - 1 / t ^ 3) -
          pR * max 0 (1 / z - 1 / t ^ 3)) ^ 2 := by
  have ht0 : 0 < t := by linarith
  have hy0 : 0 < y := by linarith
  have hz0 : 0 < z := by linarith
  set u : ℝ := 1 - 1 / t ^ 3
  set nF : ℝ := 3 * t + 1 / t ^ 3 - 4
  set a : ℝ := max 0 (1 / y - 1 / t ^ 3)
  set b : ℝ := max 0 (1 / z - 1 / t ^ 3)
  set L : ℝ := min (1 / 2 * u ^ 2 * y) (u * (z - 1))
  have hu0 : 0 ≤ u := by
    dsimp only [u]
    have ht3_ge : (1 : ℝ) ≤ t ^ 3 := one_le_pow₀ ht
    have : 1 / t ^ 3 ≤ 1 := div_le_one_of_le₀ ht3_ge (by positivity)
    linarith
  have hu1 : u ≤ 1 := by
    dsimp only [u]
    have : 0 < 1 / t ^ 3 := by positivity
    linarith
  have hnF : 0 ≤ nF := by
    have := negF_ge_two_thirds ht
    have : 0 ≤ (1 - 1 / t ^ 3) ^ 2 := sq_nonneg _
    dsimp only [nF]; linarith
  have ha0 : 0 ≤ a := le_max_left _ _
  have hb0 : 0 ≤ b := le_max_left _ _
  have ha_le : a ≤ u := max_le hu0 (by
    dsimp only [u]
    have : 1 / y ≤ 1 := div_le_one_of_le₀ hy.le hy0.le
    linarith)
  have hb_le : b ≤ u := max_le hu0 (by
    dsimp only [u]
    have : 1 / z ≤ 1 := div_le_one_of_le₀ hz hz0.le
    linarith)
  have hLHS : min (1 / 2 * u ^ 2 * y * pI) (u * (z - 1) * pI) = L * pI := by
    dsimp only [L]
    exact (min_mul_of_nonneg _ _ hpI).symm
  rw [hLHS]
  have hpR_le : pR ≤ 1 - pI := by linarith
  have hq_lo : 0 ≤ u - pI * a - (1 - pI) * b := by
    have hp1 : 0 ≤ 1 - pI := by linarith
    have h1 : pI * a ≤ pI * u := mul_le_mul_of_nonneg_left ha_le hpI
    have h2 : (1 - pI) * b ≤ (1 - pI) * u := mul_le_mul_of_nonneg_left hb_le hp1
    linarith
  have hq_ge : u - pI * a - (1 - pI) * b ≤ u - pI * a - pR * b := by
    have : pR * b ≤ (1 - pI) * b := mul_le_mul_of_nonneg_right hpR_le hb0
    linarith
  have hRHS_ge : (1 - 3 / 8 * (1 - pI)) * nF + 1 / 2 * (y - 1) * (u - pI * a - (1 - pI) * b) ^ 2 ≤
      (1 - 3 / 8 * pR) * nF + 1 / 2 * (y - 1) * (u - pI * a - pR * b) ^ 2 := by
    have h1 : (1 - 3 / 8 * (1 - pI)) * nF ≤ (1 - 3 / 8 * pR) * nF :=
      mul_le_mul_of_nonneg_right (by linarith) hnF
    have h2 : (u - pI * a - (1 - pI) * b) ^ 2 ≤ (u - pI * a - pR * b) ^ 2 := by
      nlinarith only [hq_lo, hq_ge]
    have h3 : 1 / 2 * (y - 1) * (u - pI * a - (1 - pI) * b) ^ 2 ≤
        1 / 2 * (y - 1) * (u - pI * a - pR * b) ^ 2 :=
      mul_le_mul_of_nonneg_left h2 (by linarith)
    linarith
  suffices hmain : L * pI ≤
      (1 - 3 / 8 * (1 - pI)) * nF + 1 / 2 * (y - 1) * (u - pI * a - (1 - pI) * b) ^ 2 by
    linarith
  set f0 : ℝ := 5 / 8 * nF + 1 / 2 * (y - 1) * (u - b) ^ 2
  set f1 : ℝ := nF + 1 / 2 * (y - 1) * (u - a) ^ 2 - L
  set c2 : ℝ := 1 / 2 * (y - 1) * (b - a) ^ 2
  have hf0 : 0 ≤ f0 := by
    dsimp only [f0]
    exact add_nonneg (by linarith) (mul_nonneg (by linarith) (sq_nonneg _))
  have hua_eq : u - a = min u (1 - 1 / y) := by
    dsimp only [u, a]
    rcases le_total (1 / y) (1 / t ^ 3) with hle | hge
    · rw [max_eq_left (by linarith), min_eq_left (by linarith)]; ring
    · rw [max_eq_right (by linarith), min_eq_right (by linarith)]; ring
  have hub_eq : u - b = min u (1 - 1 / z) := by
    dsimp only [u, b]
    rcases le_total (1 / z) (1 / t ^ 3) with hle | hge
    · rw [max_eq_left (by linarith), min_eq_left (by linarith)]; ring
    · rw [max_eq_right (by linarith), min_eq_right (by linarith)]; ring
  have hf1 : 0 ≤ f1 := by
    dsimp only [f1]
    rw [hua_eq]
    have hL1 : L ≤ 1 / 2 * u ^ 2 * y := min_le_left _ _
    have hq2 := q2_f1_nonneg ht hy.le
    dsimp only [nF, u] at hq2 ⊢
    linarith
  have hsum : c2 ≤ f0 + f1 := by
    have hdiff : f0 + f1 - c2 = 13 / 8 * nF - L + (y - 1) * (u - a) * (u - b) := by
      dsimp only [f0, f1, c2]; ring
    suffices hs : 0 ≤ 13 / 8 * nF - L + (y - 1) * (u - a) * (u - b) by linarith
    have hnF_u2 : 2 / 3 * u ^ 2 ≤ nF := negF_ge_two_thirds ht
    have h13 : 13 / 12 * u ^ 2 ≤ 13 / 8 * nF := by linarith
    rw [hua_eq, hub_eq]
    rcases le_or_gt (1 / 2 * u * y) (z - 1) with hside1 | hside2
    · have hL1 : L ≤ 1 / 2 * u ^ 2 * y := min_le_left _ _
      rcases le_or_gt (t ^ 3) y with hy_ge | hy_lt
      · have hma : min u (1 - 1 / y) = u := by
          apply min_eq_left
          have : 1 / y ≤ 1 / t ^ 3 := one_div_le_one_div_of_le (by positivity) hy_ge
          dsimp only [u]; linarith
        rw [hma]
        rcases le_or_gt (t ^ 3) z with hz_ge | hz_lt
        · have hmb : min u (1 - 1 / z) = u := by
            apply min_eq_left
            have : 1 / z ≤ 1 / t ^ 3 := one_div_le_one_div_of_le (by positivity) hz_ge
            dsimp only [u]; linarith
          rw [hmb]
          have h2y : 1 / 2 * u ^ 2 * y ≤ 13 / 12 * u ^ 2 + (y - 1) * u * u := by
            have : (13 / 12 * u ^ 2 + (y - 1) * u * u) - 1 / 2 * u ^ 2 * y =
                u ^ 2 * (1 / 12 + 1 / 2 * y) := by ring
            have hnn : 0 ≤ u ^ 2 * (1 / 12 + 1 / 2 * y) := mul_nonneg (sq_nonneg u) (by linarith)
            linarith
          linarith
        · have hmb : min u (1 - 1 / z) = 1 - 1 / z := by
            apply min_eq_right
            have : 1 / t ^ 3 ≤ 1 / z := one_div_le_one_div_of_le hz0 hz_lt.le
            dsimp only [u]; linarith
          rw [hmb]
          have hden : 0 < 2 + u * y := by have := mul_nonneg hu0 hy0.le; linarith
          have h1z : u * y / (2 + u * y) ≤ 1 - 1 / z := by
            have hz_lo : 1 + 1 / 2 * u * y ≤ z := by linarith
            have : 1 / z ≤ 2 / (2 + u * y) := by
              rw [div_le_div_iff₀ hz0 hden]; linarith
            have hid : 1 - 2 / (2 + u * y) = u * y / (2 + u * y) := by
              field_simp [hden.ne'] <;> ring
            linarith
          have hprod : (y - 1) * u * (u * y / (2 + u * y)) ≤ (y - 1) * u * (1 - 1 / z) :=
            mul_le_mul_of_nonneg_left h1z (mul_nonneg (by linarith) hu0)
          have hbound : 1 / 2 * u ^ 2 * y - (y - 1) * u * (u * y / (2 + u * y)) ≤ u ^ 2 := by
            have hid : (u ^ 2 - (1 / 2 * u ^ 2 * y - (y - 1) * u * (u * y / (2 + u * y)))) * (2 * (2 + u * y)) =
                u ^ 2 * ((y - 2) ^ 2 + (1 - u) * y ^ 2 + 2 * u * y) := by
              field_simp [hden.ne']; ring
            have hpoly : 0 ≤ (y - 2) ^ 2 + (1 - u) * y ^ 2 + 2 * u * y := by
              have h1 : 0 ≤ (1 - u) * y ^ 2 := mul_nonneg (by linarith) (sq_nonneg y)
              have h2 : 0 ≤ 2 * u * y := by positivity
              linarith [sq_nonneg (y - 2)]
            have hmul : 0 ≤ (u ^ 2 - (1 / 2 * u ^ 2 * y - (y - 1) * u * (u * y / (2 + u * y)))) * (2 * (2 + u * y)) := by
              rw [hid]; exact mul_nonneg (sq_nonneg u) hpoly
            linarith [nonneg_of_mul_nonneg_left hmul (by linarith : (0 : ℝ) < 2 * (2 + u * y))]
          linarith [sq_nonneg u]
      · have hma : min u (1 - 1 / y) = 1 - 1 / y := by
          apply min_eq_right
          have : 1 / t ^ 3 ≤ 1 / y := one_div_le_one_div_of_le hy0 hy_lt.le
          dsimp only [u]; linarith
        rw [hma]
        have hden : 0 < 2 + u * y := by have := mul_nonneg hu0 hy0.le; linarith
        have hmb_lo : u * y / (2 + u * y) ≤ min u (1 - 1 / z) := by
          apply le_min
          · rw [div_le_iff₀ hden]
            have hy_u : y * (1 - u) ≤ 1 := by
              have : 1 - u = 1 / t ^ 3 := by dsimp only [u]; ring
              rw [this, mul_one_div, div_le_one (by positivity)]
              exact hy_lt.le
            have : u * (y * (1 - u)) ≤ u * 1 := mul_le_mul_of_nonneg_left hy_u hu0
            nlinarith only [this, hu0]
          · have hz_lo : 1 + 1 / 2 * u * y ≤ z := by linarith
            have : 1 / z ≤ 2 / (2 + u * y) := by
              rw [div_le_div_iff₀ hz0 hden]; linarith
            have hid : 1 - 2 / (2 + u * y) = u * y / (2 + u * y) := by
              field_simp [hden.ne'] <;> ring
            linarith
        have h1y_nn : 0 ≤ 1 - 1 / y := by
          have : 1 / y ≤ 1 := div_le_one_of_le₀ hy.le hy0.le
          linarith
        have hprod : (y - 1) * (1 - 1 / y) * (u * y / (2 + u * y)) ≤
            (y - 1) * (1 - 1 / y) * min u (1 - 1 / z) :=
          mul_le_mul_of_nonneg_left hmb_lo (mul_nonneg (by linarith) h1y_nn)
        have hsimp : (y - 1) * (1 - 1 / y) * (u * y / (2 + u * y)) = u * (y - 1) ^ 2 / (2 + u * y) := by
          field_simp [hy0.ne', hden.ne'] <;> ring
        have hq := q2_side12_quad hu0 hu1 hy.le
        linarith
    · have hL2 : L ≤ u * (z - 1) := min_le_right _ _
      rcases le_or_gt (t ^ 3) z with hz_ge | hz_lt
      · have hy_gt2t3 : 2 * t ^ 3 < y := by
          have h1 : t ^ 3 - 1 < 1 / 2 * u * y := by linarith
          have hu_eq : u = (t ^ 3 - 1) / t ^ 3 := by dsimp only [u]; field_simp [ht0.ne']
          have hpos_t : 0 < t ^ 3 - 1 := by
            by_contra hle
            push_neg at hle
            have ht3_ge : (1 : ℝ) ≤ t ^ 3 := one_le_pow₀ ht
            have ht3_eq : t ^ 3 = 1 := by linarith
            have hu0_eq : u = 0 := by dsimp only [u]; rw [ht3_eq]; norm_num
            rw [hu0_eq, ht3_eq] at h1; linarith
          rw [hu_eq] at h1
          have : (t ^ 3 - 1) * (2 * t ^ 3) < (t ^ 3 - 1) * y := by
            have := mul_lt_mul_of_pos_right h1 (by positivity : (0 : ℝ) < 2 * t ^ 3)
            have hrhs : 1 / 2 * ((t ^ 3 - 1) / t ^ 3) * y * (2 * t ^ 3) = (t ^ 3 - 1) * y := by
              field_simp [ht0.ne']
            linarith
          exact lt_of_mul_lt_mul_left this hpos_t.le
        have hma : min u (1 - 1 / y) = u := by
          apply min_eq_left
          have : 1 / y ≤ 1 / t ^ 3 := one_div_le_one_div_of_le (by positivity) (by linarith)
          dsimp only [u]; linarith
        have hmb : min u (1 - 1 / z) = u := by
          apply min_eq_left
          have : 1 / z ≤ 1 / t ^ 3 := one_div_le_one_div_of_le (by positivity) hz_ge
          dsimp only [u]; linarith
        rw [hma, hmb]
        have ht3_ge : (1 : ℝ) ≤ t ^ 3 := one_le_pow₀ ht
        have hy2 : 2 ≤ y := by linarith
        have hL1 : L ≤ 1 / 2 * u ^ 2 * y := min_le_left _ _
        have hstep : 1 / 2 * u ^ 2 * y ≤ 13 / 12 * u ^ 2 + (y - 1) * u * u := by
          have : (13 / 12 * u ^ 2 + (y - 1) * u * u) - 1 / 2 * u ^ 2 * y =
              u ^ 2 * (1 / 12 + 1 / 2 * y) := by ring
          have hnn : 0 ≤ u ^ 2 * (1 / 12 + 1 / 2 * y) := mul_nonneg (sq_nonneg u) (by linarith)
          linarith
        linarith
      · have hmb : min u (1 - 1 / z) = 1 - 1 / z := by
          apply min_eq_right
          have : 1 / t ^ 3 ≤ 1 / z := one_div_le_one_div_of_le hz0 hz_lt.le
          dsimp only [u]; linarith
        rw [hmb]
        rcases le_or_gt (t ^ 3) y with hy_ge | hy_lt
        · have hma : min u (1 - 1 / y) = u := by
            apply min_eq_left
            have : 1 / y ≤ 1 / t ^ 3 := one_div_le_one_div_of_le (by positivity) hy_ge
            dsimp only [u]; linarith
          rw [hma]
          have h1 : (y - 1) * u * (1 - 1 / z) - u * (z - 1) = u * (z - 1) * (y - 1 - z) / z := by
            field_simp [hz0.ne']
          rcases le_or_gt z (y - 1) with hzy | hzy
          · have hnn : 0 ≤ u * (z - 1) * (y - 1 - z) / z := by
              apply div_nonneg _ hz0.le
              have : 0 ≤ z - 1 := by linarith
              have : 0 ≤ y - 1 - z := by linarith
              positivity
            linarith
          · have hdef : u * (z - 1) * (z + 1 - y) / z ≤ u ^ 2 := by
              have hnum1 : z + 1 - y ≤ 2 - (1 - 1 / 2 * u) * y := by linarith
              have hnum2 : 2 - (1 - 1 / 2 * u) * y ≤ 2 - 1 / 2 * y := by
                have : 1 / 2 * u * y ≤ 1 / 2 * y := by nlinarith only [hu1, hy0]
                linarith
              have hdiv : u * (z - 1) * (z + 1 - y) / z ≤ u * (z - 1) * (z + 1 - y) :=
                div_le_self (mul_nonneg (mul_nonneg hu0 (by linarith)) (by linarith)) hz
              have hmul : u * (z - 1) * (z + 1 - y) ≤ u * (1 / 2 * u * y) * (2 - 1 / 2 * y) := by
                have hA : 0 ≤ u * (z - 1) := mul_nonneg hu0 (by linarith)
                have hB : u * (z - 1) ≤ u * (1 / 2 * u * y) := mul_le_mul_of_nonneg_left hside2.le hu0
                have hC : 0 ≤ 2 - 1 / 2 * y := by linarith
                exact mul_le_mul hB (by linarith) (by linarith) (mul_nonneg hu0 (by positivity))
              have hquad : u * (1 / 2 * u * y) * (2 - 1 / 2 * y) ≤ u ^ 2 := by
                have : u ^ 2 - u * (1 / 2 * u * y) * (2 - 1 / 2 * y) = 1 / 4 * u ^ 2 * (y - 2) ^ 2 := by ring
                have hnn : 0 ≤ 1 / 4 * u ^ 2 * (y - 2) ^ 2 := by positivity
                linarith
              linarith
            have hrew : u * (z - 1) - (y - 1) * u * (1 - 1 / z) = u * (z - 1) * (z + 1 - y) / z := by
              field_simp [hz0.ne']; ring
            linarith [sq_nonneg u]
        · have hma : min u (1 - 1 / y) = 1 - 1 / y := by
            apply min_eq_right
            have : 1 / t ^ 3 ≤ 1 / y := one_div_le_one_div_of_le hy0 hy_lt.le
            dsimp only [u]; linarith
          rw [hma]
          have hrew : u * (z - 1) - (y - 1) * (1 - 1 / y) * (1 - 1 / z) =
              (z - 1) * (u * y * z - (y - 1) ^ 2) / (y * z) := by
            field_simp [hy0.ne', hz0.ne']
          rcases le_or_gt (u * y * z) ((y - 1) ^ 2) with hneg | hpos
          · have hle0 : (z - 1) * (u * y * z - (y - 1) ^ 2) / (y * z) ≤ 0 := by
              apply div_nonpos_of_nonpos_of_nonneg _ (by positivity)
              exact mul_nonpos_of_nonneg_of_nonpos (by linarith) (by linarith)
            linarith
          · have hden : 0 < 2 + u * y := by have := mul_nonneg hu0 hy0.le; linarith
            have hstep : (z - 1) * (u * y * z - (y - 1) ^ 2) / (y * z) ≤
                1 / 2 * u ^ 2 * y - u * (y - 1) ^ 2 / (2 + u * y) := by
              have h1 : (z - 1) / z ≤ (1 / 2 * u * y) / (1 + 1 / 2 * u * y) := by
                rw [div_le_div_iff₀ hz0 (by linarith)]
                nlinarith only [hside2]
              have h2 : u * y * z - (y - 1) ^ 2 ≤ u * y * (1 + 1 / 2 * u * y) - (y - 1) ^ 2 := by
                have := mul_le_mul_of_nonneg_left (show z ≤ 1 + 1 / 2 * u * y by linarith) (mul_nonneg hu0 hy0.le)
                linarith
              have hprod : (z - 1) / z * ((u * y * z - (y - 1) ^ 2) / y) ≤
                  ((1 / 2 * u * y) / (1 + 1 / 2 * u * y)) * ((u * y * (1 + 1 / 2 * u * y) - (y - 1) ^ 2) / y) := by
                have hnum_nn : 0 ≤ 1 / 2 * u * y := mul_nonneg (mul_nonneg (by norm_num) hu0) hy0.le
                apply mul_le_mul h1 (div_le_div_of_nonneg_right h2 hy0.le)
                  (div_nonneg (sub_nonneg.mpr hpos.le) hy0.le) (div_nonneg hnum_nn (by linarith))
              have hlhs_eq : (z - 1) / z * ((u * y * z - (y - 1) ^ 2) / y) =
                  (z - 1) * (u * y * z - (y - 1) ^ 2) / (y * z) := by ring
              have hrhs_eq : ((1 / 2 * u * y) / (1 + 1 / 2 * u * y)) *
                  ((u * y * (1 + 1 / 2 * u * y) - (y - 1) ^ 2) / y) =
                  1 / 2 * u ^ 2 * y - u * (y - 1) ^ 2 / (2 + u * y) := by
                field_simp [hy0.ne', hden.ne', (show (1 : ℝ) + 1 / 2 * u * y ≠ 0 by linarith)]
              linarith only [hprod, hlhs_eq, hrhs_eq]
            have hq := q2_side12_quad hu0 hu1 hy.le
            linarith only [h13, hstep, hq, hrew, hL2]
  have hident : (1 - 3 / 8 * (1 - pI)) * nF + 1 / 2 * (y - 1) * (u - pI * a - (1 - pI) * b) ^ 2 - L * pI =
      (1 - pI) * f0 + pI * f1 - pI * (1 - pI) * c2 := by
    dsimp only [f0, f1, c2]; ring
  have hp1 : 0 ≤ 1 - pI := by linarith
  have hfin : 0 ≤ (1 - pI) * f0 + pI * f1 - pI * (1 - pI) * c2 := by
    have h1 : pI * (1 - pI) * c2 ≤ pI * (1 - pI) * (f0 + f1) :=
      mul_le_mul_of_nonneg_left hsum (mul_nonneg hpI hp1)
    have hsq : (1 - pI) * f0 + pI * f1 - pI * (1 - pI) * (f0 + f1) =
        (1 - pI) ^ 2 * f0 + pI ^ 2 * f1 := by ring
    have hnn : 0 ≤ (1 - pI) ^ 2 * f0 + pI ^ 2 * f1 :=
      add_nonneg (mul_nonneg (sq_nonneg _) hf0) (mul_nonneg (sq_nonneg _) hf1)
    linarith
  linarith

private lemma q4_main_ineq {t μ : ℝ} (ht : 1 ≤ t) (hμ_lo : 9 / 8 ≤ μ) (hμ_hi : μ ≤ t ^ 3) :
    (4 / 9 - 1 / (2 * μ)) * (t ^ 3 - μ) ≤ 1 / 4 * (3 * t + 1 / t ^ 3 - 4) * (t ^ 3 - 1) := by
  have ht0 : 0 < t := by linarith
  have hμ0 : 0 < μ := by linarith
  have ht_lo : (26 : ℝ) / 25 ≤ t := by
    by_contra hlt
    push_neg at hlt
    have : t ^ 3 < ((26 : ℝ) / 25) ^ 3 := pow_lt_pow_left₀ hlt ht0.le (by norm_num)
    have hnum : ((26 : ℝ) / 25) ^ 3 < 9 / 8 := by norm_num
    linarith
  set a : ℝ := 16 * t ^ 3
  set b : ℝ := 27 * t ^ 7 - 52 * t ^ 6 - 27 * t ^ 4 + 27 * t ^ 3 - 9
  set c : ℝ := 18 * t ^ 6
  have hQ_eq : (1 / 4 * (3 * t + 1 / t ^ 3 - 4) * (t ^ 3 - 1) - (4 / 9 - 1 / (2 * μ)) * (t ^ 3 - μ)) *
      (36 * t ^ 3 * μ) = a * μ ^ 2 + b * μ + c := by
    dsimp only [a, b, c]; field_simp [ht0.ne', hμ0.ne']; ring
  suffices hQ : 0 ≤ a * μ ^ 2 + b * μ + c by
    have hmul : 0 ≤ (1 / 4 * (3 * t + 1 / t ^ 3 - 4) * (t ^ 3 - 1) - (4 / 9 - 1 / (2 * μ)) * (t ^ 3 - μ)) *
        (36 * t ^ 3 * μ) := by rw [hQ_eq]; exact hQ
    linarith [nonneg_of_mul_nonneg_left hmul (by positivity : (0 : ℝ) < 36 * t ^ 3 * μ)]
  have ha : 0 < a := by dsimp only [a]; positivity
  have hc : 0 < c := by dsimp only [c]; positivity
  rcases le_or_gt (9 / 4 : ℝ) t with hbig | hsmall
  · have hb : 0 ≤ b := poly_q4_b_nonneg t hbig
    positivity
  · have hdisc : 0 ≤ 4 * a * c - b ^ 2 := by
      have hid : 4 * a * c - b ^ 2 =
          -729 * t ^ 14 + 2808 * t ^ 13 - 2704 * t ^ 12 + 1458 * t ^ 11 - 4266 * t ^ 10 +
            3960 * t ^ 9 - 729 * t ^ 8 + 1944 * t ^ 7 - 1665 * t ^ 6 - 486 * t ^ 4 + 486 * t ^ 3 - 81 := by
        dsimp only [a, b, c]; ring
      rw [hid]
      rcases le_or_gt (6 / 5 : ℝ) t with hmid | hlo
      · exact poly_q4_disc_hi t (by linarith) (by linarith)
      · exact poly_q4_disc_lo t ht_lo (by linarith)
    have hsq : 4 * a * (a * μ ^ 2 + b * μ + c) = (2 * a * μ + b) ^ 2 + (4 * a * c - b ^ 2) := by ring
    nlinarith [sq_nonneg (2 * a * μ + b)]

private lemma q3_1_ineq {t s : ℝ} (ht0 : 0 < t) (hs0 : 0 < s) (hs1 : s ≤ 1) :
    3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
      3 / 4 * (1 - s ^ 4) ^ 2 / t ^ 3 - 3 * s ^ 4 * (1 - s ^ 4) ^ 4 := by
  set z : ℝ := s ^ 4
  have hz0 : 0 < z := pow_pos hs0 4
  have hz1 : z ≤ 1 := pow_le_one₀ hs0.le hs1
  set B : ℝ := 12 + 4 * z + 12 * z * (1 - z) ^ 4
  set C : ℝ := 3 * (1 - z) ^ 2 + 4 * z
  have hB0 : 0 < B := by dsimp only [B]; positivity
  have hC0 : 0 < C := by dsimp only [C]; positivity
  obtain ⟨q, hq0, hq4⟩ := exists_pos_fourth_root (show 0 < 64 * C by positivity)
  have hB4 : B ^ 4 ≤ 16384 * C := by
    have hpoly := poly_q3_1_z z (by linarith) (by linarith)
    have hfac : 16384 * C - B ^ 4 = (1 - z) ^ 2 *
        (-20736*z^18 + 290304*z^17 - 1886976*z^16 + 7547904*z^15 - 20784384*z^14 +
          41707008*z^13 - 62684928*z^12 + 70751232*z^11 - 58136832*z^10 + 31062528*z^9 -
          5495040*z^8 - 6773760*z^7 + 6404352*z^6 - 1860096*z^5 - 632064*z^4 + 635904*z^3 -
          41728*z^2 - 86528*z + 28416) := by
      dsimp only [B, C]; ring
    have : 0 ≤ 16384 * C - B ^ 4 := by rw [hfac]; exact mul_nonneg (sq_nonneg _) hpoly
    linarith
  have hBq : B ≤ 4 * q := by
    have h1 : B ^ 4 ≤ (4 * q) ^ 4 := by
      calc B ^ 4 ≤ 16384 * C := hB4
        _ = 256 * (64 * C) := by ring
        _ = 256 * q ^ 4 := by rw [hq4]
        _ = (4 * q) ^ 4 := by ring
    by_contra hlt
    push_neg at hlt
    have : (4 * q) ^ 4 < B ^ 4 := pow_lt_pow_left₀ hlt (by positivity) (by norm_num)
    linarith
  obtain ⟨r, hr0, hr4⟩ := exists_pos_fourth_root (show 0 < 4 * t ^ 4 by positivity)
  obtain ⟨c, hc0, hc4⟩ := exists_pos_fourth_root hC0
  have hamgm : 4 * r ^ 3 * c ≤ 12 * t ^ 4 + C := by
    have := amgm4_fourth r r r c
    linarith [hr4, hc4]
  have hrc : r ^ 3 * c = q * t ^ 3 := by
    have h4 : (r ^ 3 * c) ^ 4 = (q * t ^ 3) ^ 4 := by
      calc (r ^ 3 * c) ^ 4 = (r ^ 4) ^ 3 * c ^ 4 := by ring
        _ = (4 * t ^ 4) ^ 3 * C := by rw [hr4, hc4]
        _ = (64 * C) * t ^ 12 := by ring
        _ = q ^ 4 * t ^ 12 := by rw [hq4]
        _ = (q * t ^ 3) ^ 4 := by ring
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · exact (pow_lt_pow_left₀ hlt (by positivity) (by norm_num)).ne h4
    · exact (pow_lt_pow_left₀ hgt (by positivity) (by norm_num)).ne' h4
  have hmain : 0 ≤ 12 * t ^ 4 - B * t ^ 3 + C := by
    have : B * t ^ 3 ≤ 4 * q * t ^ 3 := mul_le_mul_of_nonneg_right hBq (by positivity)
    linarith
  have hid : ((3 / 4 * (1 - s ^ 4) ^ 2 / t ^ 3 - 3 * s ^ 4 * (1 - s ^ 4) ^ 4) -
      (3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3)) * (4 * t ^ 3) = 12 * t ^ 4 - B * t ^ 3 + C := by
    dsimp only [B, C, z]; field_simp [ht0.ne']; ring
  have hmul : 0 ≤ ((3 / 4 * (1 - s ^ 4) ^ 2 / t ^ 3 - 3 * s ^ 4 * (1 - s ^ 4) ^ 4) -
      (3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3)) * (4 * t ^ 3) := by rw [hid]; exact hmain
  linarith [nonneg_of_mul_nonneg_left hmul (by positivity : (0 : ℝ) < 4 * t ^ 3)]

private lemma q3_3_ineq {s r : ℝ} (hs0 : 0 < s) (hs1 : s ≤ 1) (hr0 : 0 < r) (hr1 : r ≤ 1) :
    3 + s ^ 4 - 4 * s ≤ 3 / 4 * (1 - s ^ 4) ^ 2 / r + 3 * (1 - s ^ 4) ^ 4 * (r - 2 * s ^ 4) := by
  set th : ℝ := 1 - s ^ 4
  rcases le_or_gt s (7 / 8 : ℝ) with hlo | hhi
  · have hlin := poly_q3_3_lin s (by linarith) hlo
    have hlin' : 3 + s ^ 4 - 4 * s ≤ 3 * th ^ 3 - 6 * s ^ 4 * th ^ 4 := by
      have hid : 3 * th ^ 3 - 6 * s ^ 4 * th ^ 4 - (3 + s ^ 4 - 4 * s) =
          -6*s^20 + 24*s^16 - 39*s^12 + 33*s^8 - 16*s^4 + 4*s := by
        dsimp only [th]; ring
      linarith
    have hamgm : 3 * th ^ 3 ≤ 3 / 4 * th ^ 2 / r + 3 * th ^ 4 * r := by
      have hid : (3 / 4 * th ^ 2 / r + 3 * th ^ 4 * r - 3 * th ^ 3) * (4 * r) =
          3 * th ^ 2 * (2 * th * r - 1) ^ 2 := by
        field_simp [hr0.ne']; ring
      have hmul : 0 ≤ (3 / 4 * th ^ 2 / r + 3 * th ^ 4 * r - 3 * th ^ 3) * (4 * r) := by
        rw [hid]; positivity
      linarith [nonneg_of_mul_nonneg_left hmul (by linarith : (0 : ℝ) < 4 * r)]
    linarith
  · set a : ℝ := 12 * th ^ 4
    set b : ℝ := -(24 * s ^ 4 * th ^ 4 + 4 * (3 + s ^ 4 - 4 * s))
    set c : ℝ := 3 * th ^ 2
    have ha : 0 ≤ a := by dsimp only [a]; positivity
    have hvtx := poly_q3_3_vtx s hhi.le (by linarith)
    have h2ab : 0 ≤ -(2 * a + b) := by
      have hid : -(2 * a + b) =
          24*s^20 - 120*s^16 + 240*s^12 - 240*s^8 + 124*s^4 - 16*s - 12 := by
        dsimp only [a, b, th]; ring
      linarith
    have hat1 := poly_q3_3_at1 s hhi.le (by linarith)
    have habc : 0 ≤ a + b + c := by
      have hid : a + b + c = (1 - s) ^ 2 *
          (-24*s^18 - 48*s^17 - 72*s^16 - 96*s^15 - 12*s^14 + 72*s^13 + 156*s^12 +
            240*s^11 + 132*s^10 + 24*s^9 - 84*s^8 - 192*s^7 - 129*s^6 - 66*s^5 -
            3*s^4 + 60*s^3 + 41*s^2 + 22*s + 3) := by
        dsimp only [a, b, c, th]; ring
      rw [hid]; exact mul_nonneg (sq_nonneg _) hat1
    have hquad : 0 ≤ a * r ^ 2 + b * r + c := by
      have hid : a * r ^ 2 + b * r + c = (a + b + c) + (1 - r) * (-(2 * a + b) + a * (1 - r)) := by ring
      rw [hid]
      have h1r : 0 ≤ 1 - r := by linarith
      exact add_nonneg habc (mul_nonneg h1r (add_nonneg h2ab (mul_nonneg ha h1r)))
    have hid : ((3 / 4 * th ^ 2 / r + 3 * th ^ 4 * (r - 2 * s ^ 4)) - (3 + s ^ 4 - 4 * s)) * (4 * r) =
        a * r ^ 2 + b * r + c := by
      dsimp only [a, b, c]; field_simp [hr0.ne']; ring
    have hmul : 0 ≤ ((3 / 4 * th ^ 2 / r + 3 * th ^ 4 * (r - 2 * s ^ 4)) - (3 + s ^ 4 - 4 * s)) * (4 * r) := by
      rw [hid]; exact hquad
    linarith [nonneg_of_mul_nonneg_left hmul (by linarith : (0 : ℝ) < 4 * r)]

private lemma ratio_cube_fourth_decr {a r0 r : ℝ} (ha : 0 < a) (hr0 : 4 * a ≤ r0) (hr : r0 ≤ r) :
    (r - a) ^ 3 / r ^ 4 ≤ (r0 - a) ^ 3 / r0 ^ 4 := by
  have hr0_pos : 0 < r0 := by linarith
  have hr_pos : 0 < r := by linarith
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  set c : ℝ := r0 - 4 * a
  set d : ℝ := r - r0
  have hc : 0 ≤ c := by dsimp only [c]; linarith
  have hd : 0 ≤ d := by dsimp only [d]; linarith
  have hr0_eq : r0 = 4 * a + c := by dsimp only [c]; ring
  have hr_eq : r = 4 * a + c + d := by dsimp only [c, d]; ring
  have hdiff : (r0 - a) ^ 3 * r ^ 4 - (r - a) ^ 3 * r0 ^ 4 =
      576*a^5*c*d + 288*a^5*d^2 + 816*a^4*c^2*d + 816*a^4*c*d^2 + 176*a^4*d^3 +
      460*a^3*c^3*d + 690*a^3*c^2*d^2 + 284*a^3*c*d^3 + 27*a^3*d^4 +
      129*a^2*c^4*d + 258*a^2*c^3*d^2 + 156*a^2*c^2*d^3 + 27*a^2*c*d^4 +
      18*a*c^5*d + 45*a*c^4*d^2 + 36*a*c^3*d^3 + 9*a*c^2*d^4 +
      c^6*d + 3*c^5*d^2 + 3*c^4*d^3 + c^3*d^4 := by
    rw [hr0_eq, hr_eq]; ring
  have hnn : 0 ≤ (r0 - a) ^ 3 * r ^ 4 - (r - a) ^ 3 * r0 ^ 4 := by rw [hdiff]; positivity
  linarith

private lemma ratio_cube_fourth_amgm {a r : ℝ} (ha : 0 < a) (hr : a ≤ r) :
    256 * a * (r - a) ^ 3 ≤ 27 * r ^ 4 := by
  have : 27 * r ^ 4 - 256 * a * (r - a) ^ 3 = (r - 4 * a) ^ 2 * (27 * r ^ 2 - 40 * a * r + 16 * a ^ 2) := by ring
  have hq : 0 ≤ 27 * r ^ 2 - 40 * a * r + 16 * a ^ 2 := by
    have : 27 * r ^ 2 - 40 * a * r + 16 * a ^ 2 = 27 * (r - 20 / 27 * a) ^ 2 + 32 / 27 * a ^ 2 := by ring
    rw [this]; positivity
  nlinarith [sq_nonneg (r - 4 * a)]

private lemma ratio_cube_fourth_le_one {a r : ℝ} (ha : 1 / 4 ≤ a) (har : a ≤ r) (hr1 : r ≤ 1) :
    (r - a) ^ 3 ≤ (1 - a) ^ 3 * r ^ 4 := by
  set b : ℝ := r - a
  set e : ℝ := 1 - r
  set c : ℝ := 3 * a - b - e
  have hb : 0 ≤ b := by dsimp only [b]; linarith
  have he : 0 ≤ e := by dsimp only [e]; linarith
  have hc : 0 ≤ c := by dsimp only [c, b, e]; linarith
  have ha_eq : a = (b + e + c) / 3 := by dsimp only [c]; ring
  have hr_eq : r = (4 * b + e + c) / 3 := by dsimp only [c, b]; ring
  have h1_eq : (1 : ℝ) = (4 * b + 4 * e + c) / 3 := by dsimp only [c, b, e]; ring
  suffices h : 0 ≤ 81 * ((1 - a) ^ 3 * r ^ 4 - (r - a) ^ 3) by linarith
  have hdiff : 81 * ((1 - a) ^ 3 * r ^ 4 - (r - a) ^ 3) =
      81 * (((4 * b + 4 * e + c) / 3 - (b + e + c) / 3) ^ 3 * ((4 * b + e + c) / 3) ^ 4 -
        ((4 * b + 4 * e + c) / 3) ^ 4 * ((4 * b + e + c) / 3 - (b + e + c) / 3) ^ 3) := by
    rw [← ha_eq, ← hr_eq, ← h1_eq]; ring
  rw [hdiff]
  have hid : 81 * (((4 * b + 4 * e + c) / 3 - (b + e + c) / 3) ^ 3 * ((4 * b + e + c) / 3) ^ 4 -
        ((4 * b + 4 * e + c) / 3) ^ 4 * ((4 * b + e + c) / 3 - (b + e + c) / 3) ^ 3) =
      192*b^5*c*e + 96*b^5*e^2 + 144*b^4*c^2*e + 624*b^4*c*e^2 + 304*b^4*e^3 +
      36*b^3*c^3*e + 342*b^3*c^2*e^2 + 724*b^3*c*e^3 + 337*b^3*e^4 +
      3*b^2*c^4*e + 60*b^2*c^3*e^2 + 258*b^2*c^2*e^3 + 348*b^2*c*e^4 + 147*b^2*e^5 +
      3*b*c^4*e^2 + 28*b*c^3*e^3 + 66*b*c^2*e^4 + 60*b*c*e^5 + 19*b*e^6 +
      c^4*e^3 + 4*c^3*e^4 + 6*c^2*e^5 + 4*c*e^6 + e^7 := by ring
  rw [hid]; positivity

private lemma q3_caseA_ineq {t s r : ℝ} (ht0 : 0 < t) (ht1 : t ≤ 1) (hs0 : 0 < s) (hs1 : s ≤ 1)
    (hr_lo : t ^ 3 ≤ r) (hA : 12 * r * t ^ 3 ≤ 1 - t ^ 3) :
    3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
      (1 - s ^ 4) * (1 - t ^ 3) / r + 3 * (1 - s ^ 4) ^ 4 * (r - t ^ 3) := by
  have hr0 : 0 < r := lt_of_lt_of_le (pow_pos ht0 3) hr_lo
  set th : ℝ := 1 - s ^ 4
  have hth0 : 0 ≤ th := by dsimp only [th]; have : s ^ 4 ≤ 1 := pow_le_one₀ hs0.le hs1; linarith
  have hth1 : th ≤ 1 := by dsimp only [th]; have := pow_pos hs0 4; linarith
  have h12 : 12 * t ^ 6 ≤ 1 - t ^ 3 := by
    have : 12 * t ^ 3 * t ^ 3 ≤ 12 * r * t ^ 3 := by nlinarith [pow_pos ht0 3]
    linarith
  have ht3_le : t ^ 3 ≤ 1 / 4 := by
    have : (4 * t ^ 3 - 1) * (3 * t ^ 3 + 1) ≤ 0 := by nlinarith
    have hpos : 0 < 3 * t ^ 3 + 1 := by positivity
    nlinarith
  have hamgm : 3 ≤ (1 - t ^ 3) / r + 3 * r := by
    have h1 : 3 / 4 ≤ 1 - t ^ 3 := by linarith
    have h2 : (3 / 4) / r ≤ (1 - t ^ 3) / r := div_le_div_of_nonneg_right h1 hr0.le
    have h3 : (3 / 4) / r + 3 * r - 3 = 3 * (2 * r - 1) ^ 2 / (4 * r) := by
      field_simp [hr0.ne']; ring
    have h4 : 0 ≤ 3 * (2 * r - 1) ^ 2 / (4 * r) := by positivity
    linarith
  have hf1 : 0 ≤ (1 - t ^ 3) / r + 3 * (r - t ^ 3) - 3 * (1 - t) := by
    have : 0 ≤ 3 * t * (1 - t ^ 2) := by
      have : t ^ 2 ≤ 1 := pow_le_one₀ ht0.le ht1
      nlinarith
    linarith
  set c4 : ℝ := 3 * (r - t ^ 3)
  set c1 : ℝ := (1 - t ^ 3) * (r - t ^ 3) / (r * t ^ 3)
  set c0 : ℝ := (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) / t ^ 3
  have hc4_le : 4 * c4 ≤ c1 := by
    dsimp only [c4, c1]
    rw [le_div_iff₀ (by positivity : 0 < r * t ^ 3)]
    have : 0 ≤ r - t ^ 3 := by linarith
    nlinarith
  have hpoly_th : c4 * 1 ^ 4 - c1 * 1 ≤ c4 * th ^ 4 - c1 * th := by
    have hid : (c4 * th ^ 4 - c1 * th) - (c4 * 1 ^ 4 - c1 * 1) =
        (1 - th) * (c1 - c4 * (1 + th + th ^ 2 + th ^ 3)) := by ring
    have h1th : 0 ≤ 1 - th := by linarith
    have hsum_th : 1 + th + th ^ 2 + th ^ 3 ≤ 4 := by
      have h2 : th ^ 2 ≤ 1 := pow_le_one₀ hth0 hth1
      have h3 : th ^ 3 ≤ 1 := pow_le_one₀ hth0 hth1
      linarith
    have hc4_nn : 0 ≤ c4 := by dsimp only [c4]; linarith
    have hfac : 0 ≤ c1 - c4 * (1 + th + th ^ 2 + th ^ 3) := by nlinarith
    linarith [mul_nonneg h1th hfac]
  have hid_main : (th * (1 - t ^ 3) / r + 3 * th ^ 4 * (r - t ^ 3)) - (3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3) =
      c4 * th ^ 4 - c1 * th + c0 := by
    dsimp only [c4, c1, c0, th]; field_simp [ht0.ne', hr0.ne']; ring
  have hid_f1 : c4 * 1 ^ 4 - c1 * 1 + c0 = (1 - t ^ 3) / r + 3 * (r - t ^ 3) - 3 * (1 - t) := by
    dsimp only [c4, c1, c0]; field_simp [ht0.ne', hr0.ne']; ring
  linarith

private lemma q3_amgm4_criterion {c0 c1 c4 th : ℝ} (hc0 : 0 ≤ c0) (hc4 : 0 ≤ c4) (hc1 : 0 ≤ c1)
    (hth : 0 ≤ th) (hcrit : 27 * c1 ^ 4 ≤ 256 * c0 ^ 3 * c4) :
    0 ≤ c4 * th ^ 4 - c1 * th + c0 := by
  rcases eq_or_lt_of_le hc0 with rfl | hc0_pos
  · have hc10 : c1 = 0 := eq_zero_of_pow_eq_zero (le_antisymm (by linarith) (pow_nonneg hc1 4))
    rw [hc10]; linarith [mul_nonneg hc4 (pow_nonneg hth 4)]
  · rcases eq_or_lt_of_le hc4 with rfl | hc4_pos
    · have hc10 : c1 = 0 := eq_zero_of_pow_eq_zero (le_antisymm (by linarith) (pow_nonneg hc1 4))
      rw [hc10]; linarith
    · obtain ⟨a, ha0, ha4⟩ := exists_pos_fourth_root (show 0 < c0 / 3 by linarith)
      obtain ⟨b, hb0, hb4⟩ := exists_pos_fourth_root hc4_pos
      have hamgm : 4 * a ^ 3 * (b * th) ≤ c0 + c4 * th ^ 4 := by
        have := amgm4_fourth a a a (b * th)
        have hbth : (b * th) ^ 4 = c4 * th ^ 4 := by rw [mul_pow, hb4]
        linarith [ha4, hbth]
      have hcmp : c1 ≤ 4 * a ^ 3 * b := by
        have h4 : c1 ^ 4 ≤ (4 * a ^ 3 * b) ^ 4 := by
          calc c1 ^ 4 ≤ 256 / 27 * c0 ^ 3 * c4 := by linarith
            _ = 256 * (c0 / 3) ^ 3 * c4 := by ring
            _ = 256 * (a ^ 4) ^ 3 * b ^ 4 := by rw [ha4, hb4]
            _ = (4 * a ^ 3 * b) ^ 4 := by ring
        by_contra hlt
        push_neg at hlt
        have := pow_lt_pow_left₀ hlt (by positivity) (by norm_num : 4 ≠ 0)
        linarith
      have : c1 * th ≤ 4 * a ^ 3 * b * th := mul_le_mul_of_nonneg_right hcmp hth
      linarith

private lemma q3_caseB_le_910 {t r : ℝ} (ht0 : 0 < t) (ht9 : t ≤ 9 / 10)
    (hr_lo : t ^ 3 ≤ r) (hB : 1 - t ^ 3 < 12 * r * t ^ 3) :
    9 * (1 + t + t ^ 2) ^ 4 * (r - t ^ 3) ^ 3 ≤
      256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 * r ^ 4 := by
  have hr0 : 0 < r := lt_of_lt_of_le (pow_pos ht0 3) hr_lo
  rcases le_or_gt (1 / 2 : ℝ) t with hmid | hlo
  · have h2a := poly_q3_2_sub2a t (by linarith) ht9
    have hamgm := ratio_cube_fourth_amgm (pow_pos ht0 3) hr_lo
    have hpoly : 9 * 27 * (1 + t + t ^ 2) ^ 4 ≤
        256 * 256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 6 := by
      have hid : 256 * 256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 6 - 9 * 27 * (1 + t + t ^ 2) ^ 4 =
          1769472*t^14 - 1179648*t^12 - 1835008*t^11 - 262144*t^10 + 524288*t^9 + 655117*t^8 +
            261172*t^7 + 63106*t^6 - 3888*t^5 - 4617*t^4 - 3888*t^3 - 2430*t^2 - 972*t - 243 := by ring
      linarith
    have h1 : 9 * 27 * (1 + t + t ^ 2) ^ 4 * (256 * t ^ 3 * (r - t ^ 3) ^ 3) ≤
        256 * 256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 6 * (27 * r ^ 4) :=
      mul_le_mul hpoly hamgm (by positivity) (by positivity)
    have hpos : (0 : ℝ) < 27 * 256 * t ^ 3 := by positivity
    nlinarith
  · set r0 : ℝ := (1 - t ^ 3) / (12 * t ^ 3)
    have hr0_ge : 4 * t ^ 3 ≤ r0 := by
      dsimp only [r0]
      rw [le_div_iff₀ (by positivity)]
      have : t ^ 3 ≤ 1 / 8 := by nlinarith [sq_nonneg t]
      nlinarith
    have hr_ge : r0 ≤ r := by
      dsimp only [r0]
      rw [div_le_iff₀ (by positivity)]
      linarith
    have hdecr := ratio_cube_fourth_decr (pow_pos ht0 3) hr0_ge hr_ge
    have h2b := poly_q3_2_sub2b t (by linarith) hlo.le
    have hr0_pos : 0 < r0 := by linarith [pow_pos ht0 3]
    have hat_r0 : 9 * (1 + t + t ^ 2) ^ 4 * (r0 - t ^ 3) ^ 3 ≤
        256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 * r0 ^ 4 := by
      have hid : (256 / 9 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 * r0 ^ 4 -
          (1 + t + t ^ 2) ^ 4 * (r0 - t ^ 3) ^ 3) * (46656 * t ^ 9) =
          46656*t^26 + 186624*t^25 + 466560*t^24 + 758160*t^23 + 933120*t^22 + 863136*t^21 +
            644220*t^20 + 365472*t^19 + 125208*t^18 - 65053*t^17 - 164416*t^16 - 173458*t^15 -
            118525*t^14 - 74347*t^13 - 41350*t^12 - 25057*t^11 + 7025*t^10 + 20573*t^9 +
            22915*t^8 + 7555*t^7 - 899*t^6 - 3974*t^5 - 1469*t^4 - 95*t^3 + 370*t^2 + 148*t + 37 := by
        dsimp only [r0]; field_simp [ht0.ne']; ring
      have hmul : 0 ≤ (256 / 9 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 * r0 ^ 4 -
          (1 + t + t ^ 2) ^ 4 * (r0 - t ^ 3) ^ 3) * (46656 * t ^ 9) := by rw [hid]; exact h2b
      linarith [nonneg_of_mul_nonneg_left hmul (by positivity : (0 : ℝ) < 46656 * t ^ 9)]
    have hstep : 9 * (1 + t + t ^ 2) ^ 4 * ((r - t ^ 3) ^ 3 / r ^ 4) ≤
        256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 := by
      have h1 : 9 * (1 + t + t ^ 2) ^ 4 * ((r0 - t ^ 3) ^ 3 / r0 ^ 4) ≤
          256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 := by
        rw [mul_div_assoc', div_le_iff₀ (pow_pos hr0_pos 4)]
        exact hat_r0
      have h2 := mul_le_mul_of_nonneg_left hdecr (by positivity : 0 ≤ 9 * (1 + t + t ^ 2) ^ 4)
      linarith
    rw [mul_div_assoc', div_le_iff₀ (pow_pos hr0 4)] at hstep
    exact hstep

private lemma q3_2_ineq {t s r : ℝ} (ht0 : 0 < t) (ht1 : t ≤ 1) (hs0 : 0 < s) (hs1 : s ≤ 1)
    (hr_lo : t ^ 3 ≤ r) (hr1 : r ≤ 1) :
    3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
      (1 - s ^ 4) * (1 - t ^ 3) / r + 3 * (1 - s ^ 4) ^ 4 * (r - t ^ 3) := by
  rcases le_or_gt (12 * r * t ^ 3) (1 - t ^ 3) with hA | hB
  · exact q3_caseA_ineq ht0 ht1 hs0 hs1 hr_lo hA
  · have hr0 : 0 < r := lt_of_lt_of_le (pow_pos ht0 3) hr_lo
    set th : ℝ := 1 - s ^ 4
    set c4 : ℝ := 3 * (r - t ^ 3)
    set c1 : ℝ := (1 - t ^ 3) * (r - t ^ 3) / (r * t ^ 3)
    set c0 : ℝ := (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) / t ^ 3
    have hid_main : (th * (1 - t ^ 3) / r + 3 * th ^ 4 * (r - t ^ 3)) - (3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3) =
        c4 * th ^ 4 - c1 * th + c0 := by
      dsimp only [c4, c1, c0, th]; field_simp [ht0.ne', hr0.ne']; ring
    suffices hcrit : 27 * c1 ^ 4 ≤ 256 * c0 ^ 3 * c4 by
      have hth0 : 0 ≤ th := by dsimp only [th]; have : s ^ 4 ≤ 1 := pow_le_one₀ hs0.le hs1; linarith
      have hc0 : 0 ≤ c0 := by dsimp only [c0]; positivity
      have hc4 : 0 ≤ c4 := by dsimp only [c4]; linarith
      have hc1 : 0 ≤ c1 := by
        dsimp only [c1]
        have : 0 ≤ 1 - t ^ 3 := by have : t ^ 3 ≤ 1 := pow_le_one₀ ht0.le ht1; linarith
        have : 0 ≤ r - t ^ 3 := by linarith
        positivity
      linarith [q3_amgm4_criterion hc0 hc4 hc1 hth0 hcrit]
    have hkey : 9 * (1 + t + t ^ 2) ^ 4 * (r - t ^ 3) ^ 3 ≤
        256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 * r ^ 4 := by
      rcases le_or_gt t (9 / 10 : ℝ) with ht9 | ht9
      · exact q3_caseB_le_910 ht0 ht9 hr_lo hB
      · have ht3_ge : 1 / 4 ≤ t ^ 3 := by nlinarith [sq_nonneg t]
        have hrat := ratio_cube_fourth_le_one ht3_ge hr_lo hr1
        have hsub1 := poly_q3_2_sub1 t (by linarith) (by linarith)
        have hpoly : 9 * (1 - t) * (1 + t + t ^ 2) ^ 7 ≤ 256 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 := by
          have hid : 256 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 - 9 * (1 - t) * (1 + t + t ^ 2) ^ 7 =
              9*t^15 + 54*t^14 + 189*t^13 + 441*t^12 + 756*t^11 + 945*t^10 + 7731*t^9 + 14148*t^8 +
                15804*t^7 + 10445*t^6 + 4431*t^5 + 780*t^4 - 185*t^3 - 189*t^2 - 54*t - 9 := by ring
          linarith
        have h1t3 : (1 - t ^ 3) ^ 3 = (1 - t) ^ 3 * (1 + t + t ^ 2) ^ 3 := by ring
        calc 9 * (1 + t + t ^ 2) ^ 4 * (r - t ^ 3) ^ 3
            ≤ 9 * (1 + t + t ^ 2) ^ 4 * ((1 - t ^ 3) ^ 3 * r ^ 4) :=
              mul_le_mul_of_nonneg_left hrat (by positivity)
          _ = (9 * (1 - t) * (1 + t + t ^ 2) ^ 7) * ((1 - t) ^ 2 * r ^ 4) := by rw [h1t3]; ring
          _ ≤ (256 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3) * ((1 - t) ^ 2 * r ^ 4) :=
              mul_le_mul_of_nonneg_right hpoly (by positivity)
          _ = 256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 * r ^ 4 := by ring
    have hmul := mul_le_mul_of_nonneg_left hkey (show 0 ≤ 3 * (1 - t) ^ 4 * (r - t ^ 3) by
      have : 0 ≤ r - t ^ 3 := by linarith
      positivity)
    have hid_l : 27 * c1 ^ 4 * (r ^ 4 * t ^ 12) =
        3 * (1 - t) ^ 4 * (r - t ^ 3) * (9 * (1 + t + t ^ 2) ^ 4 * (r - t ^ 3) ^ 3) := by
      dsimp only [c1]; field_simp [hr0.ne', ht0.ne']; ring
    have hid_r : 256 * c0 ^ 3 * c4 * (r ^ 4 * t ^ 12) =
        3 * (1 - t) ^ 4 * (r - t ^ 3) * (256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 * r ^ 4) := by
      dsimp only [c0, c4]; field_simp [ht0.ne'] <;> ring
    have hpos : 0 < r ^ 4 * t ^ 12 := by positivity
    exact le_of_mul_le_mul_right (by linarith) hpos

set_option maxHeartbeats 400000 in
private lemma q3_4A_ineq {t s r : ℝ} (ht0 : 0 < t) (ht1 : t ≤ 1) (hs0 : 0 < s) (hs1 : s ≤ 1)
    (hr1 : 1 ≤ r) :
    3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
      (1 - s ^ 4) * (1 - t ^ 3) / r + 3 * (1 - s ^ 4) ^ 4 * (r - t ^ 3) + (r - 1) ^ 3 / (2 * r ^ 2) := by
  have hr_lo : t ^ 3 ≤ r := le_trans (pow_le_one₀ ht0.le ht1) hr1
  have hr0 : 0 < r := by linarith
  have hex_nn : 0 ≤ (r - 1) ^ 3 / (2 * r ^ 2) := by
    have : 0 ≤ r - 1 := by linarith
    positivity
  rcases le_or_gt (12 * r * t ^ 3) (1 - t ^ 3) with hA | hB
  · linarith [q3_caseA_ineq ht0 ht1 hs0 hs1 hr_lo hA]
  · set th : ℝ := 1 - s ^ 4
    set c4 : ℝ := 3 * (r - t ^ 3)
    set c1 : ℝ := (1 - t ^ 3) * (r - t ^ 3) / (r * t ^ 3)
    set A0 : ℝ := (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) / t ^ 3
    set B0 : ℝ := (r - 1) ^ 3 / (2 * r ^ 2)
    set c0 : ℝ := A0 + B0
    have hid_main : (th * (1 - t ^ 3) / r + 3 * th ^ 4 * (r - t ^ 3) + (r - 1) ^ 3 / (2 * r ^ 2)) -
        (3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3) = c4 * th ^ 4 - c1 * th + c0 := by
      dsimp only [c4, c1, c0, A0, B0, th]; field_simp [ht0.ne', hr0.ne']; ring
    suffices hcrit : 27 * c1 ^ 4 ≤ 256 * c0 ^ 3 * c4 by
      have hth0 : 0 ≤ th := by dsimp only [th]; have : s ^ 4 ≤ 1 := pow_le_one₀ hs0.le hs1; linarith
      have hc0 : 0 ≤ c0 := by dsimp only [c0, A0, B0]; positivity
      have hc4 : 0 ≤ c4 := by dsimp only [c4]; linarith
      have hc1 : 0 ≤ c1 := by
        dsimp only [c1]
        have : 0 ≤ 1 - t ^ 3 := by have : t ^ 3 ≤ 1 := pow_le_one₀ ht0.le ht1; linarith
        have : 0 ≤ r - t ^ 3 := by linarith
        positivity
      linarith [q3_amgm4_criterion hc0 hc4 hc1 hth0 hcrit]
    have hA0_nn : 0 ≤ A0 := by dsimp only [A0]; positivity
    have hB0_nn : 0 ≤ B0 := hex_nn
    have hc0_cube : A0 ^ 3 + B0 ^ 3 ≤ c0 ^ 3 := by
      have : c0 ^ 3 - (A0 ^ 3 + B0 ^ 3) = 3 * A0 * B0 * (A0 + B0) := by dsimp only [c0]; ring
      have : 0 ≤ 3 * A0 * B0 * (A0 + B0) := by positivity
      linarith
    rcases le_or_gt t (9 / 10 : ℝ) with ht9 | ht9
    · have hkey := q3_caseB_le_910 ht0 ht9 hr_lo hB
      have hmul := mul_le_mul_of_nonneg_left hkey (show 0 ≤ 3 * (1 - t) ^ 4 * (r - t ^ 3) by
        have : 0 ≤ r - t ^ 3 := by linarith
        positivity)
      have hid_l : 27 * c1 ^ 4 * (r ^ 4 * t ^ 12) =
          3 * (1 - t) ^ 4 * (r - t ^ 3) * (9 * (1 + t + t ^ 2) ^ 4 * (r - t ^ 3) ^ 3) := by
        dsimp only [c1]; field_simp [hr0.ne', ht0.ne'] <;> ring
      have hid_r : 256 * A0 ^ 3 * c4 * (r ^ 4 * t ^ 12) =
          3 * (1 - t) ^ 4 * (r - t ^ 3) * (256 * (1 - t) ^ 2 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 * r ^ 4) := by
        dsimp only [A0, c4]; field_simp [ht0.ne'] <;> ring
      have h1 : 27 * c1 ^ 4 ≤ 256 * A0 ^ 3 * c4 := by
        have hpos : 0 < r ^ 4 * t ^ 12 := by positivity
        exact le_of_mul_le_mul_right (by linarith) hpos
      have h2 : 256 * A0 ^ 3 * c4 ≤ 256 * c0 ^ 3 * c4 := by
        have hc4_nn : 0 ≤ c4 := by dsimp only [c4]; linarith
        have hB3 : 0 ≤ B0 ^ 3 := pow_nonneg hB0_nn 3
        exact mul_le_mul_of_nonneg_right (by linarith) hc4_nn
      linarith
    · -- 9/10 < t ≤ 1 and 1 ≤ r!
      set X : ℝ := 256 / 9 * (1 - t) ^ 6 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 * r ^ 4
      set Y : ℝ := 32 / 9 * (r - 1) ^ 9 * t ^ 12 / r ^ 2
      have hX_nn : 0 ≤ X := by dsimp only [X]; positivity
      have hY_nn : 0 ≤ Y := by
        dsimp only [Y]
        have : 0 ≤ r - 1 := by linarith
        positivity
      have hholder : (r - t ^ 3) ^ 3 ≤ 4 * (1 - t ^ 3) ^ 3 + 4 * (r - 1) ^ 3 := by
        have hid : 4 * (1 - t ^ 3) ^ 3 + 4 * (r - 1) ^ 3 - (r - t ^ 3) ^ 3 =
            3 * ((1 - t ^ 3) + (r - 1)) * ((1 - t ^ 3) - (r - 1)) ^ 2 := by ring
        have h1 : 0 ≤ (1 - t ^ 3) + (r - 1) := by have : t ^ 3 ≤ 1 := pow_le_one₀ ht0.le ht1; linarith
        have hnn : 0 ≤ 3 * ((1 - t ^ 3) + (r - 1)) * ((1 - t ^ 3) - (r - 1)) ^ 2 := by positivity
        linarith
      -- Piece (i): 1/2 * X ≥ 4 * (1 - t^3)^7
      have hpart1 : 4 * (1 - t ^ 3) ^ 7 ≤ 1 / 2 * X := by
        have h4Ai := poly_q3_4Ai t ht9.le (by linarith)
        have hpoly : 36 * (1 - t) * (1 + t + t ^ 2) ^ 7 ≤ 128 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 := by
          have hid : 128 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3 - 36 * (1 - t) * (1 + t + t ^ 2) ^ 7 =
              36*t^15 + 216*t^14 + 756*t^13 + 1764*t^12 + 3024*t^11 + 3780*t^10 + 6732*t^9 +
                8208*t^8 + 6768*t^7 + 2356*t^6 - 1092*t^5 - 2256*t^4 - 1636*t^3 - 756*t^2 - 216*t - 36 := by ring
          linarith
        have hr4 : 1 ≤ r ^ 4 := one_le_pow₀ hr1
        calc 4 * (1 - t ^ 3) ^ 7
            = 1 / 9 * (36 * (1 - t) * (1 + t + t ^ 2) ^ 7) * (1 - t) ^ 6 := by ring
          _ ≤ 1 / 9 * (128 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3) * (1 - t) ^ 6 :=
              mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hpoly (by norm_num)) (by positivity)
          _ ≤ 1 / 9 * (128 * (3 * t ^ 2 + 2 * t + 1) ^ 3 * t ^ 3) * (1 - t) ^ 6 * r ^ 4 :=
              le_mul_of_one_le_right (by positivity) hr4
          _ = 1 / 2 * X := by dsimp only [X]; ring
      -- Piece (ii): 1/2 * X + Y ≥ 4 * (1 - t^3)^4 * (r - 1)^3 by 3-term AM-GM!
      have hpart2 : 4 * (1 - t ^ 3) ^ 4 * (r - 1) ^ 3 ≤ 1 / 2 * X + Y := by
        have hdeg5 := poly_q3_4Aii_deg5 t ht9.le (by linarith)
        have h2t : (1 + t + t ^ 2) ^ 2 ≤ 2 * (3 * t ^ 2 + 2 * t + 1) * t ^ 3 := by
          have hid : 2 * (3 * t ^ 2 + 2 * t + 1) * t ^ 3 - (1 + t + t ^ 2) ^ 2 =
              6 * t ^ 5 + 3 * t ^ 4 - 3 * t ^ 2 - 2 * t - 1 := by ring
          linarith
        have hr2 : 1 ≤ r ^ 2 := one_le_pow₀ hr1
        rcases eq_or_lt_of_le (show 0 ≤ (1 - t) ^ 4 * (r - 1) ^ 3 by
          have : 0 ≤ r - 1 := by linarith
          positivity) with hzero | hpos_prod
        · have : 4 * (1 - t ^ 3) ^ 4 * (r - 1) ^ 3 = 4 * (1 + t + t ^ 2) ^ 4 * ((1 - t) ^ 4 * (r - 1) ^ 3) := by ring
          rw [this, ← hzero, mul_zero]; linarith
        · have h1t_pos : 0 < 1 - t := by
            by_contra hle; push_neg at hle
            have h1t0 : 1 - t = 0 := by linarith
            have : (1 - t) ^ 4 * (r - 1) ^ 3 = 0 := by rw [h1t0]; ring
            linarith
          have hr1_pos : 0 < r - 1 := by
            by_contra hle; push_neg at hle
            have hr10 : r - 1 = 0 := by linarith
            have : (1 - t) ^ 4 * (r - 1) ^ 3 = 0 := by rw [hr10]; ring
            linarith
          obtain ⟨p, hp0, hp3⟩ := exists_pos_cube_root (show 0 < 1 / 4 * X by dsimp only [X]; positivity)
          obtain ⟨q, hq0, hq3⟩ := exists_pos_cube_root (show 0 < Y by dsimp only [Y]; positivity)
          have hamgm3 : 3 * p ^ 2 * q ≤ 1 / 2 * X + Y := by
            have := amgm3_cube hp0.le hp0.le hq0.le
            linarith [hp3, hq3]
          have hcmp3 : (4 * (1 - t ^ 3) ^ 4 * (r - 1) ^ 3) ^ 3 ≤ (3 * p ^ 2 * q) ^ 3 := by
            have hpq3 : (3 * p ^ 2 * q) ^ 3 = 27 * (1 / 4 * X) ^ 2 * Y := by
              calc (3 * p ^ 2 * q) ^ 3 = 27 * (p ^ 3) ^ 2 * q ^ 3 := by ring
                _ = 27 * (1 / 4 * X) ^ 2 * Y := by rw [hp3, hq3]
            rw [hpq3]
            have hr6 : 1 ≤ r ^ 6 := one_le_pow₀ hr1
            have hpow6 : ((1 + t + t ^ 2) ^ 2) ^ 6 ≤ (2 * (3 * t ^ 2 + 2 * t + 1) * t ^ 3) ^ 6 :=
              pow_le_pow_left₀ (by positivity) h2t 6
            have hnum6 : 27 * (1 + t + t ^ 2) ^ 12 ≤ 2048 * (3 * t ^ 2 + 2 * t + 1) ^ 6 * t ^ 18 := by
              have h1 : (1 + t + t ^ 2) ^ 12 = ((1 + t + t ^ 2) ^ 2) ^ 6 := by ring
              have h2 : (2 * (3 * t ^ 2 + 2 * t + 1) * t ^ 3) ^ 6 = 64 * (3 * t ^ 2 + 2 * t + 1) ^ 6 * t ^ 18 := by ring
              have hnn6 : 0 ≤ (3 * t ^ 2 + 2 * t + 1) ^ 6 * t ^ 18 := by positivity
              linarith
            have hfactor : 27 * (1 / 4 * X) ^ 2 * Y =
                64 / 27 * (2048 * (3 * t ^ 2 + 2 * t + 1) ^ 6 * t ^ 18) * ((1 - t) ^ 12 * (r - 1) ^ 9 * r ^ 6) := by
              dsimp only [X, Y]; field_simp [hr0.ne'] <;> ring
            rw [hfactor]
            calc (4 * (1 - t ^ 3) ^ 4 * (r - 1) ^ 3) ^ 3
                = 64 / 27 * (27 * (1 + t + t ^ 2) ^ 12) * ((1 - t) ^ 12 * (r - 1) ^ 9) := by ring
              _ ≤ 64 / 27 * (2048 * (3 * t ^ 2 + 2 * t + 1) ^ 6 * t ^ 18) * ((1 - t) ^ 12 * (r - 1) ^ 9) :=
                  mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hnum6 (by norm_num)) (by positivity)
              _ ≤ 64 / 27 * (2048 * (3 * t ^ 2 + 2 * t + 1) ^ 6 * t ^ 18) * ((1 - t) ^ 12 * (r - 1) ^ 9) * r ^ 6 :=
                  le_mul_of_one_le_right (by positivity) hr6
              _ = 64 / 27 * (2048 * (3 * t ^ 2 + 2 * t + 1) ^ 6 * t ^ 18) * ((1 - t) ^ 12 * (r - 1) ^ 9 * r ^ 6) := by ring
          have hcmp : 4 * (1 - t ^ 3) ^ 4 * (r - 1) ^ 3 ≤ 3 * p ^ 2 * q := by
            by_contra hlt; push_neg at hlt
            have := pow_lt_pow_left₀ hlt (by positivity) (by norm_num : 3 ≠ 0)
            linarith
          linarith
      have hXY : (1 - t ^ 3) ^ 4 * (r - t ^ 3) ^ 3 ≤ X + Y := by
        have h1 : (1 - t ^ 3) ^ 4 * (r - t ^ 3) ^ 3 ≤ (1 - t ^ 3) ^ 4 * (4 * (1 - t ^ 3) ^ 3 + 4 * (r - 1) ^ 3) :=
          mul_le_mul_of_nonneg_left hholder (by positivity)
        linarith
      have hid_lhs : 27 * c1 ^ 4 * (r ^ 4 * t ^ 12) = 27 * (r - t ^ 3) * ((1 - t ^ 3) ^ 4 * (r - t ^ 3) ^ 3) := by
        dsimp only [c1]; field_simp [hr0.ne', ht0.ne'] <;> ring
      have hid_rA : 256 * A0 ^ 3 * c4 * (r ^ 4 * t ^ 12) = 27 * (r - t ^ 3) * X := by
        dsimp only [A0, c4, X]; field_simp [ht0.ne']; ring
      have hid_rB : 256 * B0 ^ 3 * c4 * (r ^ 4 * t ^ 12) = 27 * (r - t ^ 3) * Y := by
        dsimp only [B0, c4, Y]; field_simp [hr0.ne']; ring
      have hid_rhs : 256 * (A0 ^ 3 + B0 ^ 3) * c4 * (r ^ 4 * t ^ 12) = 27 * (r - t ^ 3) * (X + Y) := by
        calc 256 * (A0 ^ 3 + B0 ^ 3) * c4 * (r ^ 4 * t ^ 12)
            = 256 * A0 ^ 3 * c4 * (r ^ 4 * t ^ 12) + 256 * B0 ^ 3 * c4 * (r ^ 4 * t ^ 12) := by ring
          _ = 27 * (r - t ^ 3) * X + 27 * (r - t ^ 3) * Y := by rw [hid_rA, hid_rB]
          _ = 27 * (r - t ^ 3) * (X + Y) := by ring
      have h1 : 27 * c1 ^ 4 ≤ 256 * (A0 ^ 3 + B0 ^ 3) * c4 := by
        have hpos : 0 < r ^ 4 * t ^ 12 := by positivity
        have hr_nn : 0 ≤ 27 * (r - t ^ 3) := by linarith
        have hmul := mul_le_mul_of_nonneg_left hXY hr_nn
        exact le_of_mul_le_mul_right (by linarith) hpos
      have hc4_nn : 0 ≤ c4 := by dsimp only [c4]; linarith
      have h2 := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hc0_cube (by norm_num : (0 : ℝ) ≤ 256)) hc4_nn
      linarith

private lemma q3_4B_ineq {s r : ℝ} (hs0 : 0 < s) (hs1 : s ≤ 1) (hr1 : 1 ≤ r) :
    3 + s ^ 4 - 4 * s ≤
      (1 / 2 + 1 / (4 * r)) * (1 - s ^ 4) ^ 2 / r + 3 * (1 - s ^ 4) ^ 4 * (r - 2 * s ^ 4) +
        (r - 1) ^ 3 / (2 * r ^ 2) := by
  have hr0 : 0 < r := by linarith
  set h : ℝ := r - 1
  have hh0 : 0 ≤ h := by dsimp only [h]; linarith
  have hr_eq : r = 1 + h := by dsimp only [h]; ring
  set c3 : ℝ := 12*s^16 - 48*s^12 + 72*s^8 - 48*s^4 + 14
  set c2 : ℝ := -24*s^20 + 132*s^16 - 288*s^12 + 312*s^8 - 172*s^4 + 16*s + 24
  set c1 : ℝ := -48*s^20 + 228*s^16 - 432*s^12 + 410*s^8 - 204*s^4 + 32*s + 14
  set c0 : ℝ := -24*s^20 + 108*s^16 - 192*s^12 + 171*s^8 - 82*s^4 + 16*s + 3
  suffices hcub : 0 ≤ c3 * h ^ 3 + c2 * h ^ 2 + c1 * h + c0 by
    have hid : (((1 / 2 + 1 / (4 * r)) * (1 - s ^ 4) ^ 2 / r + 3 * (1 - s ^ 4) ^ 4 * (r - 2 * s ^ 4) +
        (r - 1) ^ 3 / (2 * r ^ 2)) - (3 + s ^ 4 - 4 * s)) * (4 * r ^ 2) =
        c3 * h ^ 3 + c2 * h ^ 2 + c1 * h + c0 := by
      dsimp only [c3, c2, c1, c0]; rw [hr_eq]; field_simp [(show (1 : ℝ) + h ≠ 0 by linarith)]; ring
    have hmul : 0 ≤ (((1 / 2 + 1 / (4 * r)) * (1 - s ^ 4) ^ 2 / r + 3 * (1 - s ^ 4) ^ 4 * (r - 2 * s ^ 4) +
        (r - 1) ^ 3 / (2 * r ^ 2)) - (3 + s ^ 4 - 4 * s)) * (4 * r ^ 2) := by rw [hid]; exact hcub
    linarith [nonneg_of_mul_nonneg_left hmul (by positivity : (0 : ℝ) < 4 * r ^ 2)]
  rcases le_or_gt s (9 / 10 : ℝ) with hlo | hhi
  · have hc3 : 2 ≤ c3 := by
      have : c3 = 12 * (1 - s ^ 4) ^ 4 + 2 := by dsimp only [c3]; ring
      rw [this]; nlinarith [pow_nonneg (sq_nonneg (1 - s ^ 4)) 2]
    have hc2 : 0 ≤ c2 := poly_q3_4B_c2_910 s (by linarith) (by linarith)
    have hc1 : -(3 : ℝ) / 8 ≤ c1 := by
      have h8 := poly_q3_4B_c1_910 s (by linarith) (by linarith)
      have hid : 8 * (c1 + 3 / 8) =
          -384*s^20 + 1824*s^16 - 3456*s^12 + 3280*s^8 - 1632*s^4 + 256*s + 115 := by
        dsimp only [c1]; ring
      linarith
    have hc0 : (1 : ℝ) / 16 ≤ c0 := by
      have h16 := poly_q3_4B_c0_910 s (by linarith) (by linarith)
      have hid : 16 * (c0 - 1 / 16) =
          -384*s^20 + 1728*s^16 - 3072*s^12 + 2736*s^8 - 1312*s^4 + 256*s + 47 := by
        dsimp only [c0]; ring
      linarith
    have hmiracle : 0 ≤ 2 * h ^ 3 - 3 / 8 * h + 1 / 16 := by
      have : 2 * h ^ 3 - 3 / 8 * h + 1 / 16 = 1 / 16 * (4 * h - 1) ^ 2 * (2 * h + 1) := by ring
      rw [this]; positivity
    have h1 : 2 * h ^ 3 ≤ c3 * h ^ 3 := mul_le_mul_of_nonneg_right hc3 (pow_nonneg hh0 3)
    have h2 : 0 ≤ c2 * h ^ 2 := mul_nonneg hc2 (sq_nonneg h)
    have h3 : -(3 : ℝ) / 8 * h ≤ c1 * h := mul_le_mul_of_nonneg_right hc1 hh0
    linarith
  · set v : ℝ := 1 - s
    set th : ℝ := 1 - s ^ 4
    have hv0 : 0 ≤ v := by dsimp only [v]; linarith
    have hv1 : v ≤ 1 / 10 := by dsimp only [v]; linarith
    have hth0 : 0 ≤ th := by
      dsimp only [th]; have : s ^ 4 ≤ 1 := pow_le_one₀ hs0.le hs1; linarith
    have hth_lo : 17 / 5 * v ≤ th := by
      have hid : th - 17 / 5 * v = v * (3 / 5 - 6 * v + v ^ 2 * (4 - v)) := by
        dsimp only [th, v]; ring
      have hfac : 0 ≤ 3 / 5 - 6 * v + v ^ 2 * (4 - v) := by
        have : 0 ≤ v ^ 2 * (4 - v) := by nlinarith [sq_nonneg v]
        linarith
      linarith [mul_nonneg hv0 hfac]
    have hth2_lo : (17 / 5 * v) ^ 2 ≤ th ^ 2 := by nlinarith
    have h3s4 : 3 + s ^ 4 - 4 * s ≤ 6 * v ^ 2 := by
      have hid : 6 * v ^ 2 - (3 + s ^ 4 - 4 * s) = v ^ 3 * (4 - v) := by
        dsimp only [v]; ring
      have : 0 ≤ v ^ 3 * (4 - v) := by nlinarith [pow_nonneg hv0 3]
      linarith
    have hid2 : 0 ≤ 12 * th ^ 4 * (2 * th - 1) + 4 / 9 * th ^ 2 := by
      have : 12 * th ^ 4 * (2 * th - 1) + 4 / 9 * th ^ 2 =
          4 / 9 * th ^ 2 * (3 * th - 1) ^ 2 * (6 * th + 1) := by ring
      rw [this]; positivity
    have hid4 : 0 ≤ 12 * th ^ 4 * (4 * th - 1) + 1 / 9 * th ^ 2 := by
      have : 12 * th ^ 4 * (4 * th - 1) + 1 / 9 * th ^ 2 =
          1 / 9 * th ^ 2 * (6 * th - 1) ^ 2 * (12 * th + 1) := by ring
      rw [this]; positivity
    have hc3_lo : 2 ≤ c3 := by
      have : c3 = 12 * th ^ 4 + 2 := by dsimp only [c3, th]; ring
      have : 0 ≤ 12 * th ^ 4 := by positivity
      linarith
    have hc2_lo : -(24 : ℝ) * v ^ 2 ≤ c2 := by
      have : c2 = 12 * th ^ 4 * (2 * th + 1) - 4 * (3 + s ^ 4 - 4 * s) := by
        dsimp only [c2, th]; ring
      have : 0 ≤ 12 * th ^ 4 * (2 * th + 1) := by positivity
      linarith
    have hc1_lo : -(27 : ℝ) * v ^ 2 ≤ c1 := by
      have : c1 = 2 * th ^ 2 + 12 * th ^ 4 * (4 * th - 1) - 8 * (3 + s ^ 4 - 4 * s) := by
        dsimp only [c1, th]; ring
      nlinarith only [this, hid4, hth2_lo, h3s4]
    have hc0_lo : 11 / 2 * v ^ 2 ≤ c0 := by
      have : c0 = 3 * th ^ 2 + 12 * th ^ 4 * (2 * th - 1) - 4 * (3 + s ^ 4 - 4 * s) := by
        dsimp only [c0, th]; ring
      nlinarith only [this, hid2, hth2_lo, h3s4]
    have hlow : 2 * h ^ 3 - 24 * v ^ 2 * h ^ 2 - 27 * v ^ 2 * h + 11 / 2 * v ^ 2 ≤
        c3 * h ^ 3 + c2 * h ^ 2 + c1 * h + c0 := by
      have h1 : 2 * h ^ 3 ≤ c3 * h ^ 3 := mul_le_mul_of_nonneg_right hc3_lo (pow_nonneg hh0 3)
      have h2 : -(24 : ℝ) * v ^ 2 * h ^ 2 ≤ c2 * h ^ 2 := mul_le_mul_of_nonneg_right hc2_lo (sq_nonneg h)
      have h3 : -(27 : ℝ) * v ^ 2 * h ≤ c1 * h := mul_le_mul_of_nonneg_right hc1_lo hh0
      linarith
    suffices hcore : 0 ≤ 2 * h ^ 3 - 24 * v ^ 2 * h ^ 2 - 27 * v ^ 2 * h + 11 / 2 * v ^ 2 by
      linarith
    rcases eq_or_lt_of_le hv0 with hvz | hvpos
    · rw [← hvz]
      simp only [zero_pow (by norm_num : 2 ≠ 0), mul_zero, zero_mul, sub_zero, add_zero]
      positivity
    · set A : ℝ := 10 * v - 24 * v ^ 2
      set B : ℝ := -(79 : ℝ) / 2 * v ^ 2
      set C : ℝ := 11 / 2 * v ^ 2
      have hA : 0 < A := by dsimp only [A]; nlinarith only [hvpos, hv1]
      have hdisc : 0 ≤ 4 * A * C - B ^ 2 := by
        have : 4 * A * C - B ^ 2 = v ^ 3 * (220 - 8353 / 4 * v) := by
          dsimp only [A, B, C]; ring
        rw [this]
        exact mul_nonneg (pow_nonneg hv0 3) (by linarith)
      have hquad : 0 ≤ A * h ^ 2 + B * h + C := by
        have hsq : 4 * A * (A * h ^ 2 + B * h + C) = (2 * A * h + B) ^ 2 + (4 * A * C - B ^ 2) := by ring
        have hnn : 0 ≤ 4 * A * (A * h ^ 2 + B * h + C) := by
          rw [hsq]; exact add_nonneg (sq_nonneg _) hdisc
        exact nonneg_of_mul_nonneg_right hnn (by linarith)
      have hdecomp : 2 * h ^ 3 - 24 * v ^ 2 * h ^ 2 - 27 * v ^ 2 * h + 11 / 2 * v ^ 2 =
          2 * h * (h - 5 / 2 * v) ^ 2 + (A * h ^ 2 + B * h + C) := by
        dsimp only [A, B, C]; ring
      rw [hdecomp]
      have : 0 ≤ 2 * h * (h - 5 / 2 * v) ^ 2 := by positivity
      linarith

/-!
## Part 5: The Lyapunov function `V`, its orbital derivative `Vdot`, and regularity
-/

private noncomputable def eqA (P : Params) (e : State) : ℝ :=
  (P.muh + P.delt + P.r1) * e 1

private noncomputable def eqB (P : Params) (e : State) : ℝ :=
  P.r1 * e 1

private noncomputable def eqD (P : Params) (e : State) : ℝ :=
  P.muv * e 4

private noncomputable def eqRho (P : Params) : ℝ :=
  P.muh + P.delt + P.r1 + P.r2

private noncomputable def hostPop (x : State) : ℝ :=
  x 0 + x 1 + x 2

private noncomputable def wzVal (P : Params) (x : State) : ℝ :=
  P.r1 * hostPop x + P.delt * x 2

private noncomputable def wzCoeff (P : Params) : ℝ :=
  if 0 < P.delt then 1 / P.delt else 4 / P.muh

private noncomputable def gammaVal (P : Params) (e : State) : ℝ :=
  3 * P.r2 * eqRho P * (e 2) ^ 2 / (eqB P e * wzVal P e)

private noncomputable def nhDeriv (P : Params) (x : State) : ℝ :=
  field P x 0 + field P x 1 + field P x 2

private noncomputable def wzDeriv (P : Params) (x : State) : ℝ :=
  P.r1 * nhDeriv P x + P.delt * field P x 2

private noncomputable def V_vol (P : Params) (e x : State) : ℝ :=
  e 0 * vol (x 0 / e 0) + e 1 * vol (x 1 / e 1) +
    (eqA P e / eqD P e) * (e 3 * vol (x 3 / e 3) + e 4 * vol (x 4 / e 4))

private noncomputable def V_quad (P : Params) (e x : State) : ℝ :=
  P.r2 / 2 * (x 2 - e 2) ^ 2 / wzVal P x

private noncomputable def V_wz (P : Params) (e x : State) : ℝ :=
  wzCoeff P * wzVal P e * vol (wzVal P x / wzVal P e)

private noncomputable def V_phi (P : Params) (e x : State) : ℝ :=
  if 0 < P.delt then P.r1 / (2 * P.delt) * Phi2 (hostPop e) (hostPop x) else 0

private noncomputable def V_psi (P : Params) (e x : State) : ℝ :=
  gammaVal P e * Psi4 (e 2) (x 2)

private noncomputable def V (P : Params) (e x : State) : ℝ :=
  V_vol P e x + V_quad P e x + V_wz P e x + V_phi P e x + V_psi P e x

private noncomputable def Vdot (P : Params) (e x : State) : ℝ :=
  (1 - e 0 / x 0) * field P x 0 +
  (1 - e 1 / x 1) * field P x 1 +
  (eqA P e / eqD P e) * ((1 - e 3 / x 3) * field P x 3 + (1 - e 4 / x 4) * field P x 4) +
  (P.r2 * (x 2 - e 2) / wzVal P x * field P x 2 -
    P.r2 / 2 * (x 2 - e 2) ^ 2 / (wzVal P x) ^ 2 * wzDeriv P x) +
  wzCoeff P * (1 - wzVal P e / wzVal P x) * wzDeriv P x +
  (if 0 < P.delt then
    P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop x)) ^ 2 * nhDeriv P x
  else 0) +
  gammaVal P e * (-((max 0 (e 2 - x 2)) ^ 4 / (e 2) ^ 4)) * field P x 2

private lemma eqA_pos {P : Params} {e : State} (hP : P.Legal) (he : InInterior e) :
    0 < eqA P e := by
  obtain ⟨_, _, _, _, hmh, _, hd, hr1, _⟩ := hP
  have h1 := he 1
  unfold eqA; positivity

private lemma eqB_pos {P : Params} {e : State} (hP : P.Legal) (he : InInterior e) :
    0 < eqB P e := by
  obtain ⟨_, _, _, _, _, _, _, hr1, _⟩ := hP
  have h1 := he 1
  unfold eqB; positivity

private lemma eqD_pos {P : Params} {e : State} (hP : P.Legal) (he : InInterior e) :
    0 < eqD P e := by
  obtain ⟨_, _, _, _, _, hmv, _, _, _⟩ := hP
  have h4 := he 4
  unfold eqD; positivity

private lemma eqRho_pos {P : Params} (hP : P.Legal) :
    0 < eqRho P := by
  obtain ⟨_, _, _, _, hmh, _, hd, hr1, hr2⟩ := hP
  unfold eqRho; positivity

private lemma hostPop_pos {x : State} (hx : InInterior x) :
    0 < hostPop x := by
  have h0 := hx 0; have h1 := hx 1; have h2 := hx 2
  unfold hostPop; linarith

private lemma wzVal_pos {P : Params} {x : State} (hP : P.Legal) (hx : InInterior x) :
    0 < wzVal P x := by
  obtain ⟨_, _, _, _, _, _, hd, hr1, _⟩ := hP
  have hN := hostPop_pos hx
  have h2 := hx 2
  unfold wzVal; positivity

private lemma wzCoeff_pos {P : Params} (hP : P.Legal) :
    0 < wzCoeff P := by
  obtain ⟨_, _, _, _, hmh, _, _, _, _⟩ := hP
  unfold wzCoeff
  split_ifs with hdp <;> positivity

private lemma gammaVal_pos {P : Params} {e : State} (hP : P.Legal) (he : InInterior e) :
    0 < gammaVal P e := by
  have ⟨_, _, _, _, _, _, _, _, hr2⟩ := hP
  have hrho := eqRho_pos hP
  have hB := eqB_pos hP he
  have hwz := wzVal_pos hP he
  have h2 := he 2
  unfold gammaVal; positivity

private lemma V_vol_nonneg {P : Params} {e x : State} (hP : P.Legal)
    (he : InInterior e) (hx : InInterior x) : 0 ≤ V_vol P e x := by
  have hA := eqA_pos hP he
  have hD := eqD_pos hP he
  have hv0 := vol_nonneg (div_pos (hx 0) (he 0))
  have hv1 := vol_nonneg (div_pos (hx 1) (he 1))
  have hv3 := vol_nonneg (div_pos (hx 3) (he 3))
  have hv4 := vol_nonneg (div_pos (hx 4) (he 4))
  have he0 := he 0; have he1 := he 1; have he3 := he 3; have he4 := he 4
  unfold V_vol; positivity

private lemma V_quad_nonneg {P : Params} {e x : State} (hP : P.Legal) (hx : InInterior x) :
    0 ≤ V_quad P e x := by
  have ⟨_, _, _, _, _, _, _, _, hr2⟩ := hP
  have hwz := wzVal_pos hP hx
  unfold V_quad; positivity

private lemma V_wz_nonneg {P : Params} {e x : State} (hP : P.Legal)
    (he : InInterior e) (hx : InInterior x) : 0 ≤ V_wz P e x := by
  have hc := wzCoeff_pos hP
  have hwze := wzVal_pos hP he
  have hwzx := wzVal_pos hP hx
  have hv := vol_nonneg (div_pos hwzx hwze)
  unfold V_wz; positivity

private lemma V_phi_nonneg {P : Params} {e x : State} (hP : P.Legal) (he : InInterior e) :
    0 ≤ V_phi P e x := by
  obtain ⟨_, _, _, _, _, _, _, hr1, _⟩ := hP
  have hN := hostPop_pos he
  have hP2 := Phi2_nonneg (Nh := hostPop x) hN
  unfold V_phi
  split_ifs with hdp
  · positivity
  · exact le_rfl

private lemma V_psi_nonneg {P : Params} {e x : State} (hP : P.Legal) (he : InInterior e) :
    0 ≤ V_psi P e x := by
  have hg := gammaVal_pos hP he
  have hp := Psi4_nonneg (R := x 2) (he 2)
  unfold V_psi; positivity

private lemma V_nonneg {P : Params} {e x : State} (hP : P.Legal)
    (he : InInterior e) (hx : InInterior x) : 0 ≤ V P e x := by
  unfold V
  have h1 := V_vol_nonneg hP he hx
  have h2 := V_quad_nonneg hP (e := e) hx
  have h3 := V_wz_nonneg hP he hx
  have h4 := V_phi_nonneg hP (x := x) he
  have h5 := V_psi_nonneg hP (x := x) he
  linarith

private lemma V_eq_zero_at_eq {P : Params} {e : State} (hP : P.Legal) (he : InInterior e) :
    V P e e = 0 := by
  have hwz := wzVal_pos hP he
  have hv0 : vol (e 0 / e 0) = 0 := by rw [div_self (he 0).ne']; simp [vol]
  have hv1 : vol (e 1 / e 1) = 0 := by rw [div_self (he 1).ne']; simp [vol]
  have hv3 : vol (e 3 / e 3) = 0 := by rw [div_self (he 3).ne']; simp [vol]
  have hv4 : vol (e 4 / e 4) = 0 := by rw [div_self (he 4).ne']; simp [vol]
  have hvwz : vol (wzVal P e / wzVal P e) = 0 := by rw [div_self hwz.ne']; simp [vol]
  have hphi : Phi2 (hostPop e) (hostPop e) = 0 := Phi2_eq_zero_of_le le_rfl
  have hpsi : Psi4 (e 2) (e 2) = 0 := by unfold Psi4; simp
  unfold V V_vol V_quad V_wz V_phi V_psi
  rw [hv0, hv1, hv3, hv4, hvwz, hphi, hpsi]
  split_ifs <;> ring

private lemma hasDerivWithinAt_V_comp {P : Params} {e : State} {x : ℝ → State}
    (hP : P.Legal) (he : InInterior e) (hx : ForwardSolution P x)
    {t : ℝ} (ht : t ∈ Set.Ici (0 : ℝ)) :
    HasDerivWithinAt (fun s => V P e (x s)) (Vdot P e (x t)) (Set.Ici 0) t := by
  have hxt : InInterior (x t) := hx.2 t ht
  have hder : ∀ i : Fin 5, HasDerivWithinAt (fun s => x s i) (field P (x t) i) (Set.Ici 0) t :=
    fun i => hasDerivWithinAt_pi.mp (hx.1 t ht) i
  have h0 := hder 0; have h1 := hder 1; have h2 := hder 2; have h3 := hder 3; have h4 := hder 4
  have hvol_coord : ∀ i : Fin 5,
      HasDerivWithinAt (fun s => e i * vol (x s i / e i))
        ((1 - e i / x t i) * field P (x t) i) (Set.Ici 0) t := by
    intro i
    have hei : 0 < e i := he i
    have hxi : 0 < x t i := hxt i
    have hd1 : HasDerivWithinAt (fun s => x s i / e i) (field P (x t) i / e i) (Set.Ici 0) t :=
      (hder i).div_const (e i)
    have hd2 : HasDerivWithinAt (fun s => vol (x s i / e i))
        ((1 - (x t i / e i)⁻¹) * (field P (x t) i / e i)) (Set.Ici 0) t := by
      simpa [Function.comp_def] using (hasDerivAt_vol (div_pos hxi hei)).comp_hasDerivWithinAt t hd1
    exact (hd2.const_mul (e i)).congr_deriv (by field_simp [hei.ne', hxi.ne'] <;> ring)
  have hd_vol : HasDerivWithinAt (fun s => V_vol P e (x s))
      ((1 - e 0 / x t 0) * field P (x t) 0 + (1 - e 1 / x t 1) * field P (x t) 1 +
        (eqA P e / eqD P e) *
          ((1 - e 3 / x t 3) * field P (x t) 3 + (1 - e 4 / x t 4) * field P (x t) 4))
      (Set.Ici 0) t :=
    ((hvol_coord 0).add (hvol_coord 1)).add
      (((hvol_coord 3).add (hvol_coord 4)).const_mul (eqA P e / eqD P e))
  have hd_nh : HasDerivWithinAt (fun s => hostPop (x s)) (nhDeriv P (x t)) (Set.Ici 0) t :=
    (h0.add h1).add h2
  have hd_wz : HasDerivWithinAt (fun s => wzVal P (x s)) (wzDeriv P (x t)) (Set.Ici 0) t :=
    (hd_nh.const_mul P.r1).add (h2.const_mul P.delt)
  have hwzt : 0 < wzVal P (x t) := wzVal_pos hP hxt
  have hwze : 0 < wzVal P e := wzVal_pos hP he
  have hd_quad : HasDerivWithinAt (fun s => V_quad P e (x s))
      (P.r2 * (x t 2 - e 2) / wzVal P (x t) * field P (x t) 2 -
        P.r2 / 2 * (x t 2 - e 2) ^ 2 / (wzVal P (x t)) ^ 2 * wzDeriv P (x t))
      (Set.Ici 0) t := by
    have hnum : HasDerivWithinAt (fun s => P.r2 / 2 * (x s 2 - e 2) ^ 2)
        (P.r2 * (x t 2 - e 2) * field P (x t) 2) (Set.Ici 0) t :=
      ((((h2.sub_const (e 2)).pow 2).const_mul (P.r2 / 2))).congr_deriv (by ring)
    exact (hnum.div hd_wz hwzt.ne').congr_deriv (by field_simp [hwzt.ne'] <;> ring)
  have hd_vwz : HasDerivWithinAt (fun s => V_wz P e (x s))
      (wzCoeff P * (1 - wzVal P e / wzVal P (x t)) * wzDeriv P (x t)) (Set.Ici 0) t := by
    have hdiv := hd_wz.div_const (wzVal P e)
    have hcomp : HasDerivWithinAt (fun s => vol (wzVal P (x s) / wzVal P e))
        ((1 - (wzVal P (x t) / wzVal P e)⁻¹) * (wzDeriv P (x t) / wzVal P e)) (Set.Ici 0) t := by
      simpa [Function.comp_def] using (hasDerivAt_vol (div_pos hwzt hwze)).comp_hasDerivWithinAt t hdiv
    exact (hcomp.const_mul (wzCoeff P * wzVal P e)).congr_deriv
      (by field_simp [hwzt.ne', hwze.ne'] <;> ring)
  have hd_phi : HasDerivWithinAt (fun s => V_phi P e (x s))
      (if 0 < P.delt then
        P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop (x t))) ^ 2 * nhDeriv P (x t)
      else 0) (Set.Ici 0) t := by
    unfold V_phi
    by_cases hdp : 0 < P.delt
    · simp only [if_pos hdp]
      have hcomp : HasDerivWithinAt (fun s => Phi2 (hostPop e) (hostPop (x s)))
          ((max 0 (1 - hostPop e / hostPop (x t))) ^ 2 * nhDeriv P (x t)) (Set.Ici 0) t := by
        simpa [Function.comp_def] using
          (hasDerivAt_Phi2 (hostPop_pos he) (hostPop_pos hxt)).comp_hasDerivWithinAt t hd_nh
      exact (hcomp.const_mul (P.r1 / (2 * P.delt))).congr_deriv (by ring)
    · simp only [if_neg hdp]
      exact hasDerivWithinAt_const t (Set.Ici 0) (0 : ℝ)
  have hd_psi : HasDerivWithinAt (fun s => V_psi P e (x s))
      (gammaVal P e * (-((max 0 (e 2 - x t 2)) ^ 4 / (e 2) ^ 4)) * field P (x t) 2)
      (Set.Ici 0) t := by
    have hcomp : HasDerivWithinAt (fun s => Psi4 (e 2) (x s 2))
        (-((max 0 (e 2 - x t 2)) ^ 4 / (e 2) ^ 4) * field P (x t) 2) (Set.Ici 0) t := by
      simpa [Function.comp_def] using (hasDerivAt_Psi4 (R0 := e 2) (R := x t 2)).comp_hasDerivWithinAt t h2
    exact (hcomp.const_mul (gammaVal P e)).congr_deriv (by ring)
  exact (((hd_vol.add hd_quad).add hd_vwz).add hd_phi).add hd_psi

private lemma continuous_field_coord (P : Params) (i : Fin 5) :
    Continuous (fun y : State => field P y i) := by
  have hc : ∀ j : Fin 5, Continuous (fun y : State => y j) := fun j => continuous_apply j
  fin_cases i
  · show Continuous (fun y : State => P.Lamh - P.betav * y 4 * y 0 - P.muh * y 0 + P.r2 * y 2)
    exact ((continuous_const.sub ((continuous_const.mul (hc 4)).mul (hc 0))).sub
      (continuous_const.mul (hc 0))).add (continuous_const.mul (hc 2))
  · show Continuous (fun y : State => P.betav * y 4 * y 0 - (P.muh + P.delt + P.r1) * y 1)
    exact ((continuous_const.mul (hc 4)).mul (hc 0)).sub (continuous_const.mul (hc 1))
  · show Continuous (fun y : State => P.r1 * y 1 - (P.r2 + P.muh) * y 2)
    exact (continuous_const.mul (hc 1)).sub (continuous_const.mul (hc 2))
  · show Continuous (fun y : State => P.Lamv - P.betah * y 3 * y 1 - P.muv * y 3)
    exact (continuous_const.sub ((continuous_const.mul (hc 3)).mul (hc 1))).sub
      (continuous_const.mul (hc 3))
  · show Continuous (fun y : State => P.betah * y 3 * y 1 - P.muv * y 4)
    exact ((continuous_const.mul (hc 3)).mul (hc 1)).sub (continuous_const.mul (hc 4))

private lemma continuousAt_V {P : Params} {e y : State}
    (hP : P.Legal) (he : InInterior e) (hy : InInterior y) :
    ContinuousAt (V P e) y := by
  have hc : ∀ i : Fin 5, ContinuousAt (fun z : State => z i) y :=
    fun i => (continuous_apply i).continuousAt
  have hc_vol : ∀ i : Fin 5, ContinuousAt (fun z : State => e i * vol (z i / e i)) y := by
    intro i
    have hv : ContinuousAt vol (y i / e i) := (hasDerivAt_vol (div_pos (hy i) (he i))).continuousAt
    have harg : ContinuousAt (fun z : State => z i / e i) y := (hc i).div_const (e i)
    have hcomp : ContinuousAt (fun z : State => vol (z i / e i)) y := hv.comp_of_eq harg rfl
    exact continuousAt_const.mul hcomp
  have hc_nh : ContinuousAt hostPop y := ((hc 0).add (hc 1)).add (hc 2)
  have hc_wz : ContinuousAt (wzVal P) y :=
    (continuousAt_const.mul hc_nh).add (continuousAt_const.mul (hc 2))
  have hwz_pos : 0 < wzVal P y := wzVal_pos hP hy
  have hc_Vvol : ContinuousAt (V_vol P e) y :=
    ((hc_vol 0).add (hc_vol 1)).add (continuousAt_const.mul ((hc_vol 3).add (hc_vol 4)))
  have hc_Vquad : ContinuousAt (V_quad P e) y :=
    (continuousAt_const.mul (((hc 2).sub continuousAt_const).pow 2)).div hc_wz hwz_pos.ne'
  have hc_Vwz : ContinuousAt (V_wz P e) y := by
    have hv : ContinuousAt vol (wzVal P y / wzVal P e) :=
      (hasDerivAt_vol (div_pos hwz_pos (wzVal_pos hP he))).continuousAt
    have harg : ContinuousAt (fun z : State => wzVal P z / wzVal P e) y := hc_wz.div_const (wzVal P e)
    have hcomp : ContinuousAt (fun z : State => vol (wzVal P z / wzVal P e)) y := hv.comp_of_eq harg rfl
    exact continuousAt_const.mul hcomp
  have hc_Vphi : ContinuousAt (V_phi P e) y := by
    unfold V_phi
    by_cases hdp : 0 < P.delt
    · simp only [if_pos hdp]
      have hp : ContinuousAt (Phi2 (hostPop e)) (hostPop y) :=
        (hasDerivAt_Phi2 (hostPop_pos he) (hostPop_pos hy)).continuousAt
      have hcomp : ContinuousAt (fun z : State => Phi2 (hostPop e) (hostPop z)) y := by
        simpa [Function.comp_def] using hp.comp hc_nh
      exact continuousAt_const.mul hcomp
    · simp only [if_neg hdp]
      exact continuousAt_const
  have hc_Vpsi : ContinuousAt (V_psi P e) y := by
    have hp : ContinuousAt (Psi4 (e 2)) (y 2) :=
      (hasDerivAt_Psi4 (R0 := e 2) (R := y 2)).continuousAt
    have hcomp : ContinuousAt (fun z : State => Psi4 (e 2) (z 2)) y := hp.comp_of_eq (hc 2) rfl
    exact continuousAt_const.mul hcomp
  exact (((hc_Vvol.add hc_Vquad).add hc_Vwz).add hc_Vphi).add hc_Vpsi

private lemma continuousAt_Vdot {P : Params} {e y : State}
    (hP : P.Legal) (hy : InInterior y) :
    ContinuousAt (Vdot P e) y := by
  have hc : ∀ i : Fin 5, ContinuousAt (fun z : State => z i) y :=
    fun i => (continuous_apply i).continuousAt
  have hf : ∀ i : Fin 5, ContinuousAt (fun z : State => field P z i) y :=
    fun i => (continuous_field_coord P i).continuousAt
  have hc_nh : ContinuousAt hostPop y := ((hc 0).add (hc 1)).add (hc 2)
  have hc_wz : ContinuousAt (wzVal P) y :=
    (continuousAt_const.mul hc_nh).add (continuousAt_const.mul (hc 2))
  have hc_nhd : ContinuousAt (nhDeriv P) y := ((hf 0).add (hf 1)).add (hf 2)
  have hc_wzd : ContinuousAt (wzDeriv P) y :=
    (continuousAt_const.mul hc_nhd).add (continuousAt_const.mul (hf 2))
  have hwz_pos : 0 < wzVal P y := wzVal_pos hP hy
  have hnh_pos : 0 < hostPop y := hostPop_pos hy
  have ht : ∀ i : Fin 5, ContinuousAt (fun z : State => (1 - e i / z i) * field P z i) y :=
    fun i => (continuousAt_const.sub (continuousAt_const.div (hc i) (hy i).ne')).mul (hf i)
  have h1 : ContinuousAt (fun z : State =>
      (1 - e 0 / z 0) * field P z 0 + (1 - e 1 / z 1) * field P z 1 +
      (eqA P e / eqD P e) * ((1 - e 3 / z 3) * field P z 3 + (1 - e 4 / z 4) * field P z 4)) y :=
    ((ht 0).add (ht 1)).add (continuousAt_const.mul ((ht 3).add (ht 4)))
  have h2 : ContinuousAt (fun z : State =>
      P.r2 * (z 2 - e 2) / wzVal P z * field P z 2 -
      P.r2 / 2 * (z 2 - e 2) ^ 2 / (wzVal P z) ^ 2 * wzDeriv P z) y := by
    have h2a : ContinuousAt (fun z : State => P.r2 * (z 2 - e 2) / wzVal P z * field P z 2) y :=
      ((continuousAt_const.mul ((hc 2).sub continuousAt_const)).div hc_wz hwz_pos.ne').mul (hf 2)
    have h2b : ContinuousAt (fun z : State =>
        P.r2 / 2 * (z 2 - e 2) ^ 2 / (wzVal P z) ^ 2 * wzDeriv P z) y :=
      ((continuousAt_const.mul (((hc 2).sub continuousAt_const).pow 2)).div
        (hc_wz.pow 2) (pow_ne_zero 2 hwz_pos.ne')).mul hc_wzd
    exact h2a.sub h2b
  have h3 : ContinuousAt (fun z : State =>
      wzCoeff P * (1 - wzVal P e / wzVal P z) * wzDeriv P z) y :=
    (continuousAt_const.mul (continuousAt_const.sub (continuousAt_const.div hc_wz hwz_pos.ne'))).mul hc_wzd
  have h4 : ContinuousAt (fun z : State =>
      if 0 < P.delt then
        P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop z)) ^ 2 * nhDeriv P z
      else 0) y := by
    by_cases hdp : 0 < P.delt
    · simp only [if_pos hdp]
      have hm : ContinuousAt (fun z : State => (max 0 (1 - hostPop e / hostPop z)) ^ 2) y :=
        (continuousAt_const.max
          (continuousAt_const.sub (continuousAt_const.div hc_nh hnh_pos.ne'))).pow 2
      exact (continuousAt_const.mul hm).mul hc_nhd
    · simp only [if_neg hdp]
      exact continuousAt_const
  have h5 : ContinuousAt (fun z : State =>
      gammaVal P e * (-((max 0 (e 2 - z 2)) ^ 4 / (e 2) ^ 4)) * field P z 2) y := by
    have hm : ContinuousAt (fun z : State => (max 0 (e 2 - z 2)) ^ 4 / (e 2) ^ 4) y :=
      ((continuousAt_const.max (continuousAt_const.sub (hc 2))).pow 4).div_const ((e 2) ^ 4)
    exact (continuousAt_const.mul hm.neg).mul (hf 2)
  exact (((h1.add h2).add h3).add h4).add h5

/-!
## Part 6: Nonpositivity and strict negativity of `Vdot`
-/

private lemma endemic_eqs {P : Params} {e : State} (hP : P.Legal) (he : EndemicEq P e) :
    (P.Lamh = P.betav * e 4 * e 0 + P.muh * e 0 - P.r2 * e 2) ∧
    (P.betav * e 4 * e 0 = eqA P e) ∧
    (eqB P e = (P.r2 + P.muh) * e 2) ∧
    (P.Lamv = P.betah * e 3 * e 1 + P.muv * e 3) ∧
    (P.betah * e 3 * e 1 = eqD P e) ∧
    (wzVal P e = P.r1 * e 0 + eqRho P * e 2) := by
  have h0 : P.Lamh - P.betav * e 4 * e 0 - P.muh * e 0 + P.r2 * e 2 = 0 := by
    have := congr_fun he.1 0; simpa [field] using this
  have h1 : P.betav * e 4 * e 0 - (P.muh + P.delt + P.r1) * e 1 = 0 := by
    have := congr_fun he.1 1; simpa [field] using this
  have h2 : P.r1 * e 1 - (P.r2 + P.muh) * e 2 = 0 := by
    have := congr_fun he.1 2; simpa [field] using this
  have h3 : P.Lamv - P.betah * e 3 * e 1 - P.muv * e 3 = 0 := by
    have := congr_fun he.1 3; simpa [field] using this
  have h4 : P.betah * e 3 * e 1 - P.muv * e 4 = 0 := by
    have := congr_fun he.1 4; simpa [field] using this
  refine ⟨by linarith, by unfold eqA; linarith, by unfold eqB; linarith,
    by linarith, by unfold eqD; linarith, ?_⟩
  unfold wzVal hostPop eqRho
  linarith

private noncomputable def vdotSlack (P : Params) (e y : State) (t : ℝ) : ℝ :=
  -(P.muh * e 0 * (y 0 / e 0 - 1) ^ 2 / (y 0 / e 0)) -
  ((eqA P e / eqD P e) * P.muv * e 3 * (y 3 / e 3 - 1) ^ 2 / (y 3 / e 3)) -
  eqA P e * ((y 4 / e 4) * (y 0 / e 0) / (y 1 / e 1) + 1 / (y 3 / e 3) +
    (y 3 / e 3) * (y 1 / e 1) / (y 4 / e 4) - 3 * t)

private lemma vdotSlack_nonpos {P : Params} {e y : State} {t : ℝ}
    (hP : P.Legal) (he : InInterior e) (hy : InInterior y)
    (ht0 : 0 < t) (ht3 : t ^ 3 = y 0 / e 0) :
    vdotSlack P e y t ≤ 0 := by
  have ⟨_, _, _, _, hmh, hmv, _, _, _⟩ := hP
  have hA := eqA_pos hP he
  have hD := eqD_pos hP he
  set x : ℝ := y 0 / e 0
  set yi : ℝ := y 1 / e 1
  set uv : ℝ := y 3 / e 3
  set vv : ℝ := y 4 / e 4
  have hx : 0 < x := div_pos (hy 0) (he 0)
  have hyi : 0 < yi := div_pos (hy 1) (he 1)
  have huv : 0 < uv := div_pos (hy 3) (he 3)
  have hvv : 0 < vv := div_pos (hy 4) (he 4)
  have hterm1 : 0 ≤ P.muh * e 0 * (x - 1) ^ 2 / x := by
    have := he 0; positivity
  have hterm2 : 0 ≤ (eqA P e / eqD P e) * P.muv * e 3 * (uv - 1) ^ 2 / uv := by
    have := he 3; positivity
  obtain ⟨a, ha0, ha3⟩ := exists_pos_cube_root (show 0 < vv * x / yi by positivity)
  obtain ⟨b, hb0, hb3⟩ := exists_pos_cube_root (show 0 < 1 / uv by positivity)
  obtain ⟨c, hc0, hc3⟩ := exists_pos_cube_root (show 0 < uv * yi / vv by positivity)
  have habc : a * b * c = t := by
    have hcube : (a * b * c) ^ 3 = t ^ 3 := by
      calc (a * b * c) ^ 3 = a ^ 3 * b ^ 3 * c ^ 3 := by ring
        _ = (vv * x / yi) * (1 / uv) * (uv * yi / vv) := by rw [ha3, hb3, hc3]
        _ = x := by field_simp [hyi.ne', huv.ne', hvv.ne']
        _ = t ^ 3 := ht3.symm
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · exact (pow_lt_pow_left₀ hlt (by positivity) (by norm_num : 3 ≠ 0)).ne hcube
    · exact (pow_lt_pow_left₀ hgt ht0.le (by norm_num : 3 ≠ 0)).ne' hcube
  have hamgm : 3 * t ≤ vv * x / yi + 1 / uv + uv * yi / vv := by
    have := amgm3_cube ha0.le hb0.le hc0.le
    rw [ha3, hb3, hc3, show 3 * a * b * c = 3 * (a * b * c) by ring, habc] at this
    exact this
  have hterm3 : 0 ≤ eqA P e * (vv * x / yi + 1 / uv + uv * yi / vv - 3 * t) :=
    mul_nonneg hA.le (by linarith)
  unfold vdotSlack
  dsimp only [x, yi, uv, vv] at hterm1 hterm2 hterm3
  linarith

private lemma vdotSlack_eq_zero_imp {P : Params} {e y : State} {t : ℝ}
    (hP : P.Legal) (he : InInterior e) (hy : InInterior y)
    (ht0 : 0 < t) (ht3 : t ^ 3 = y 0 / e 0) (hz : vdotSlack P e y t = 0) :
    y 0 = e 0 ∧ y 3 = e 3 ∧ y 1 / e 1 = y 4 / e 4 := by
  have ⟨_, _, _, _, hmh, hmv, _, _, _⟩ := hP
  have hA := eqA_pos hP he
  have hD := eqD_pos hP he
  set x : ℝ := y 0 / e 0
  set yi : ℝ := y 1 / e 1
  set uv : ℝ := y 3 / e 3
  set vv : ℝ := y 4 / e 4
  have hx : 0 < x := div_pos (hy 0) (he 0)
  have hyi : 0 < yi := div_pos (hy 1) (he 1)
  have huv : 0 < uv := div_pos (hy 3) (he 3)
  have hvv : 0 < vv := div_pos (hy 4) (he 4)
  have hterm1 : 0 ≤ P.muh * e 0 * (x - 1) ^ 2 / x := by have := he 0; positivity
  have hterm2 : 0 ≤ (eqA P e / eqD P e) * P.muv * e 3 * (uv - 1) ^ 2 / uv := by have := he 3; positivity
  obtain ⟨a, ha0, ha3⟩ := exists_pos_cube_root (show 0 < vv * x / yi by positivity)
  obtain ⟨b, hb0, hb3⟩ := exists_pos_cube_root (show 0 < 1 / uv by positivity)
  obtain ⟨c, hc0, hc3⟩ := exists_pos_cube_root (show 0 < uv * yi / vv by positivity)
  have habc : a * b * c = t := by
    have hcube : (a * b * c) ^ 3 = t ^ 3 := by
      calc (a * b * c) ^ 3 = a ^ 3 * b ^ 3 * c ^ 3 := by ring
        _ = (vv * x / yi) * (1 / uv) * (uv * yi / vv) := by rw [ha3, hb3, hc3]
        _ = x := by field_simp [hyi.ne', huv.ne', hvv.ne']
        _ = t ^ 3 := ht3.symm
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · exact (pow_lt_pow_left₀ hlt (by positivity) (by norm_num : 3 ≠ 0)).ne hcube
    · exact (pow_lt_pow_left₀ hgt ht0.le (by norm_num : 3 ≠ 0)).ne' hcube
  have hamgm : 3 * t ≤ vv * x / yi + 1 / uv + uv * yi / vv := by
    have := amgm3_cube ha0.le hb0.le hc0.le
    rw [ha3, hb3, hc3, show 3 * a * b * c = 3 * (a * b * c) by ring, habc] at this
    exact this
  have hterm3 : 0 ≤ eqA P e * (vv * x / yi + 1 / uv + uv * yi / vv - 3 * t) :=
    mul_nonneg hA.le (by linarith)
  unfold vdotSlack at hz
  dsimp only [x, yi, uv, vv] at hterm1 hterm2 hterm3
  have ht1z : P.muh * e 0 * (x - 1) ^ 2 / x = 0 := by dsimp only [x]; linarith
  have ht2z : (eqA P e / eqD P e) * P.muv * e 3 * (uv - 1) ^ 2 / uv = 0 := by dsimp only [uv]; linarith
  have ht3z : eqA P e * (vv * x / yi + 1 / uv + uv * yi / vv - 3 * t) = 0 := by
    dsimp only [x, yi, uv, vv]; linarith
  have hx1 : x = 1 := by
    have hsq : (x - 1) ^ 2 = 0 := by
      have : P.muh * e 0 * (x - 1) ^ 2 = 0 := (div_eq_zero_iff.mp ht1z).resolve_right hx.ne'
      exact (mul_eq_zero.mp this).resolve_left (mul_pos hmh (he 0)).ne'
    linarith [sq_eq_zero_iff.mp hsq]
  have huv1 : uv = 1 := by
    have hsq : (uv - 1) ^ 2 = 0 := by
      have : (eqA P e / eqD P e) * P.muv * e 3 * (uv - 1) ^ 2 = 0 :=
        (div_eq_zero_iff.mp ht2z).resolve_right huv.ne'
      exact (mul_eq_zero.mp this).resolve_left (by have := he 3; positivity)
    linarith [sq_eq_zero_iff.mp hsq]
  have hamgm_eq : a ^ 3 + b ^ 3 + c ^ 3 = 3 * a * b * c := by
    have h0 : vv * x / yi + 1 / uv + uv * yi / vv - 3 * t = 0 :=
      (mul_eq_zero.mp ht3z).resolve_left hA.ne'
    rw [ha3, hb3, hc3, show 3 * a * b * c = 3 * (a * b * c) by ring, habc]
    linarith
  obtain ⟨hab, hbc⟩ := (amgm3_eq_iff ha0 hb0 hc0).mp hamgm_eq
  have hbc3 : b ^ 3 = c ^ 3 := by rw [hbc]
  rw [hb3, hc3, huv1] at hbc3
  have hy0 : y 0 = e 0 := by dsimp only [x] at hx1; exact (div_eq_one_iff_eq (he 0).ne').mp hx1
  have hy3 : y 3 = e 3 := by dsimp only [uv] at huv1; exact (div_eq_one_iff_eq (he 3).ne').mp huv1
  have hy14 : yi = vv := by
    have : 1 = yi / vv := by simpa using hbc3
    exact (div_eq_one_iff_eq hvv.ne').mp this.symm
  exact ⟨hy0, hy3, hy14⟩

private noncomputable def corePos (P : Params) (e y : State) (t : ℝ) : ℝ :=
  eqA P e * (4 - 1 / (y 0 / e 0) - 3 * t) +
  P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) -
  P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y -
  P.r2 * (P.delt + P.r1) / wzVal P y * (y 2 - e 2) ^ 2 -
  (P.r2 * P.muh * (wzVal P y + wzVal P e) +
    P.r2 ^ 2 * (2 * wzVal P y - P.delt * (y 2 - e 2))) / (2 * (wzVal P y) ^ 2) * (y 2 - e 2) ^ 2 +
  P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
    (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) -
  gammaVal P e * ((max 0 (e 2 - y 2)) ^ 4 / (e 2) ^ 4) * eqB P e * (y 1 / e 1 - y 2 / e 2)

private noncomputable def coreZero (P : Params) (e y : State) (t : ℝ) : ℝ :=
  eqA P e * (4 - 1 / (y 0 / e 0) - 3 * t) +
  P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) -
  (wzVal P y - wzVal P e - P.r2 / 2 * (y 2 - e 2)) ^ 2 / wzVal P y -
  3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y -
  P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 -
  P.r2 * P.muh * (wzVal P y + wzVal P e) / (2 * (wzVal P y) ^ 2) * (y 2 - e 2) ^ 2 -
  gammaVal P e * ((max 0 (e 2 - y 2)) ^ 4 / (e 2) ^ 4) * eqB P e * (y 1 / e 1 - y 2 / e 2)

private lemma dVvol_identity {P : Params} {e y : State} (hP : P.Legal)
    (he : EndemicEq P e) (hy : InInterior y) (t : ℝ) :
    (1 - e 0 / y 0) * field P y 0 + (1 - e 1 / y 1) * field P y 1 +
      (eqA P e / eqD P e) * ((1 - e 3 / y 3) * field P y 3 + (1 - e 4 / y 4) * field P y 4) =
    vdotSlack P e y t + eqA P e * (4 - 1 / (y 0 / e 0) - 3 * t) +
      P.r2 * (1 / y 0) * (y 0 - e 0) * (y 2 - e 2) := by
  obtain ⟨hLh, hA_eq, _, hLv, hD_eq, _⟩ := endemic_eqs hP he
  have hD := eqD_pos hP he.2
  have he0 := he.2 0; have he1 := he.2 1; have he3 := he.2 3; have he4 := he.2 4
  have hy0 := hy 0; have hy1 := hy 1; have hy3 := hy 3; have hy4 := hy 4
  have hbv : P.betav = eqA P e / (e 4 * e 0) := by
    rw [eq_div_iff (mul_pos he4 he0).ne']; linarith
  have hbh : P.betah = eqD P e / (e 3 * e 1) := by
    rw [eq_div_iff (mul_pos he3 he1).ne']; linarith
  have ha1 : P.muh + P.delt + P.r1 = eqA P e / e 1 := by
    unfold eqA; field_simp [he1.ne']
  have hmv : P.muv = eqD P e / e 4 := by
    unfold eqD; field_simp [he4.ne']
  have hf0 : field P y 0 = eqA P e + P.muh * e 0 - P.r2 * e 2 -
      eqA P e / (e 4 * e 0) * y 4 * y 0 - P.muh * y 0 + P.r2 * y 2 := by
    show P.Lamh - P.betav * y 4 * y 0 - P.muh * y 0 + P.r2 * y 2 = _
    rw [hLh, hA_eq, hbv]
  have hf1 : field P y 1 = eqA P e / (e 4 * e 0) * y 4 * y 0 - eqA P e / e 1 * y 1 := by
    show P.betav * y 4 * y 0 - (P.muh + P.delt + P.r1) * y 1 = _
    rw [hbv, ha1]
  have hf3 : field P y 3 = eqD P e + P.muv * e 3 - eqD P e / (e 3 * e 1) * y 3 * y 1 - P.muv * y 3 := by
    show P.Lamv - P.betah * y 3 * y 1 - P.muv * y 3 = _
    rw [hLv, hD_eq, hbh]
  have hf4 : field P y 4 = eqD P e / (e 3 * e 1) * y 3 * y 1 - eqD P e / e 4 * y 4 := by
    show P.betah * y 3 * y 1 - P.muv * y 4 = _
    rw [hbh, hmv]
  rw [hf0, hf1, hf3, hf4]
  unfold vdotSlack
  field_simp [hD.ne', he0.ne', he1.ne', he3.ne', he4.ne', hy0.ne', hy1.ne', hy3.ne', hy4.ne']
  ring

private lemma nhDeriv_eq {P : Params} {e y : State} (hP : P.Legal) (he : EndemicEq P e) :
    nhDeriv P y = -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) := by
  obtain ⟨hLh, hA_eq, hB_eq, _, _, _⟩ := endemic_eqs hP he
  unfold nhDeriv hostPop
  show (P.Lamh - P.betav * y 4 * y 0 - P.muh * y 0 + P.r2 * y 2) +
    (P.betav * y 4 * y 0 - (P.muh + P.delt + P.r1) * y 1) +
    (P.r1 * y 1 - (P.r2 + P.muh) * y 2) = _
  rw [hLh, hA_eq]
  unfold eqA eqB at *
  linarith

private lemma field2_eq {P : Params} {e y : State} (hP : P.Legal) (he : EndemicEq P e) :
    field P y 2 = P.r1 * (y 1 - e 1) - (P.r2 + P.muh) * (y 2 - e 2) := by
  obtain ⟨_, _, hB_eq, _, _, _⟩ := endemic_eqs hP he
  unfold eqB at hB_eq
  show P.r1 * y 1 - (P.r2 + P.muh) * y 2 = _
  linarith

private lemma field2_ratio_eq {P : Params} {e y : State} (hP : P.Legal) (he : EndemicEq P e) :
    field P y 2 = eqB P e * (y 1 / e 1 - y 2 / e 2) := by
  obtain ⟨_, _, hB_eq, _, _, _⟩ := endemic_eqs hP he
  have he1 := he.2 1; have he2 := he.2 2
  show P.r1 * y 1 - (P.r2 + P.muh) * y 2 = _
  have h1 : eqB P e * (y 1 / e 1) = P.r1 * y 1 := by
    unfold eqB; field_simp [he1.ne']
  have h2 : eqB P e * (y 2 / e 2) = (P.r2 + P.muh) * y 2 := by
    rw [hB_eq]; field_simp [he2.ne']
  linarith

private lemma wzDeriv_eq {P : Params} {e y : State} (hP : P.Legal) (he : EndemicEq P e) :
    wzDeriv P y = -P.muh * (wzVal P y - wzVal P e) - P.delt * P.r2 * (y 2 - e 2) := by
  unfold wzDeriv
  rw [nhDeriv_eq hP he, field2_eq hP he]
  unfold wzVal hostPop
  ring

private lemma Vdot_eq_slack_add_corePos {P : Params} {e y : State}
    (hP : P.Legal) (he : EndemicEq P e) (hy : InInterior y) (hdp : 0 < P.delt) (t : ℝ) :
    Vdot P e y = vdotSlack P e y t + corePos P e y t := by
  have hwz := wzVal_pos hP hy
  have hdvol := dVvol_identity hP he hy t
  have hnh := nhDeriv_eq (y := y) hP he
  have hwzd := wzDeriv_eq (y := y) hP he
  have hf2 := field2_eq (y := y) hP he
  have hf2r := field2_ratio_eq (y := y) hP he
  have hU1 :
      P.r2 * (y 2 - e 2) / wzVal P y * field P y 2 -
        P.r2 / 2 * (y 2 - e 2) ^ 2 / (wzVal P y) ^ 2 * wzDeriv P y +
        (1 / P.delt) * (1 - wzVal P e / wzVal P y) * wzDeriv P y =
      -P.r2 * P.r1 / wzVal P y * (y 0 - e 0) * (y 2 - e 2) -
        P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y -
        P.r2 * (P.delt + P.r1) / wzVal P y * (y 2 - e 2) ^ 2 -
        (P.r2 * P.muh * (wzVal P y + wzVal P e) +
          P.r2 ^ 2 * (2 * wzVal P y - P.delt * (y 2 - e 2))) /
          (2 * (wzVal P y) ^ 2) * (y 2 - e 2) ^ 2 := by
    rw [hf2, hwzd]
    have hI : P.r1 * (y 1 - e 1) =
        (wzVal P y - wzVal P e) - P.r1 * (y 0 - e 0) - (P.r1 + P.delt) * (y 2 - e 2) := by
      unfold wzVal hostPop; ring
    rw [hI]
    field_simp [hwz.ne', hdp.ne']
    ring
  unfold Vdot wzCoeff corePos
  simp only [if_pos hdp]
  rw [hdvol, hnh, hf2r]
  rw [hf2r] at hU1
  have hcr : P.r2 * (1 / y 0) * (y 0 - e 0) * (y 2 - e 2) +
      -P.r2 * P.r1 / wzVal P y * (y 0 - e 0) * (y 2 - e 2) =
      P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) := by ring
  have hps : gammaVal P e * -((max 0 (e 2 - y 2)) ^ 4 / e 2 ^ 4) * (eqB P e * (y 1 / e 1 - y 2 / e 2)) =
      -(gammaVal P e * ((max 0 (e 2 - y 2)) ^ 4 / e 2 ^ 4) * eqB P e * (y 1 / e 1 - y 2 / e 2)) := by ring
  linarith [hU1, hcr, hps]

private lemma Vdot_eq_slack_add_coreZero {P : Params} {e y : State}
    (hP : P.Legal) (he : EndemicEq P e) (hy : InInterior y) (hd0 : P.delt = 0) (t : ℝ) :
    Vdot P e y = vdotSlack P e y t + coreZero P e y t := by
  have ⟨_, _, _, _, hmh, _, _, _, _⟩ := hP
  have hwz := wzVal_pos hP hy
  have hdvol := dVvol_identity hP he hy t
  have hwzd := wzDeriv_eq (y := y) hP he
  have hf2 := field2_eq (y := y) hP he
  have hf2r := field2_ratio_eq (y := y) hP he
  have hU1 :
      P.r2 * (y 2 - e 2) / wzVal P y * field P y 2 -
        P.r2 / 2 * (y 2 - e 2) ^ 2 / (wzVal P y) ^ 2 * wzDeriv P y +
        (4 / P.muh) * (1 - wzVal P e / wzVal P y) * wzDeriv P y =
      -P.r2 * P.r1 / wzVal P y * (y 0 - e 0) * (y 2 - e 2) -
        (wzVal P y - wzVal P e - P.r2 / 2 * (y 2 - e 2)) ^ 2 / wzVal P y -
        3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y -
        P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 -
        P.r2 * P.muh * (wzVal P y + wzVal P e) / (2 * (wzVal P y) ^ 2) * (y 2 - e 2) ^ 2 := by
    rw [hf2, hwzd, hd0]
    have hI : P.r1 * (y 1 - e 1) =
        (wzVal P y - wzVal P e) - P.r1 * (y 0 - e 0) - P.r1 * (y 2 - e 2) := by
      unfold wzVal hostPop; rw [hd0]; ring
    rw [hI]
    field_simp [hwz.ne', hmh.ne']
    ring
  have hndp : ¬ 0 < P.delt := by linarith
  unfold Vdot wzCoeff coreZero
  simp only [if_neg hndp]
  rw [hdvol, hf2r]
  rw [hf2r] at hU1
  have hcr : P.r2 * (1 / y 0) * (y 0 - e 0) * (y 2 - e 2) +
      -P.r2 * P.r1 / wzVal P y * (y 0 - e 0) * (y 2 - e 2) =
      P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) := by ring
  have hps : gammaVal P e * -((max 0 (e 2 - y 2)) ^ 4 / e 2 ^ 4) * (eqB P e * (y 1 / e 1 - y 2 / e 2)) =
      -(gammaVal P e * ((max 0 (e 2 - y 2)) ^ 4 / e 2 ^ 4) * eqB P e * (y 1 / e 1 - y 2 / e 2)) := by ring
  linarith [hU1, hcr, hps]

private lemma F_nonpos {t : ℝ} (ht0 : 0 < t) : 4 - 1 / t ^ 3 - 3 * t ≤ 0 := by
  have hid : 3 * t + 1 / t ^ 3 - 4 = (t - 1) ^ 2 * (3 * t ^ 2 + 2 * t + 1) / t ^ 3 := by
    field_simp [ht0.ne']; ring
  have hnn : 0 ≤ (t - 1) ^ 2 * (3 * t ^ 2 + 2 * t + 1) / t ^ 3 := by positivity
  linarith

private lemma q_diss_bound_le {P : Params} {e y : State}
    (hP : P.Legal) (he : InInterior e) (hy : InInterior y) (hR : y 2 ≤ e 2) :
    let WZ := wzVal P y
    let WZs := wzVal P e
    let r := WZ / WZs
    (0 < P.delt →
      (if r ≤ 1 then 3 / 4 else 1 / 2 + 1 / (4 * r)) * P.r2 * eqRho P / WZ ≤
        P.r2 * (P.delt + P.r1) / WZ +
          (P.r2 * P.muh * (WZ + WZs) + P.r2 ^ 2 * (2 * WZ - P.delt * (y 2 - e 2))) / (2 * WZ ^ 2)) ∧
    (P.delt = 0 →
      (if r ≤ 1 then 3 / 4 else 1 / 2 + 1 / (4 * r)) * P.r2 * eqRho P / WZ ≤
        P.r2 * (P.r1 + 3 / 4 * P.r2) / WZ +
          P.r2 * P.muh * (WZ + WZs) / (2 * WZ ^ 2)) := by
  have ⟨_, _, _, _, hmh, _, hd, hr1, hr2⟩ := hP
  have hwz := wzVal_pos hP hy
  have hwze := wzVal_pos hP he
  set WZ : ℝ := wzVal P y
  set WZs : ℝ := wzVal P e
  set r : ℝ := WZ / WZs
  have hr_pos : 0 < r := div_pos hwz hwze
  have hc_le34 : (if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)) ≤ 3 / 4 := by
    split_ifs with hr1'
    · exact le_rfl
    · push_neg at hr1'
      have : 1 / (4 * r) ≤ 1 / 4 := by
        rw [div_le_div_iff₀ (by positivity) (by norm_num)]; linarith
      linarith
  have hc_le_half : (if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)) ≤ (WZ + WZs) / (2 * WZ) := by
    have hrew : (WZ + WZs) / (2 * WZ) = 1 / 2 + 1 / (2 * r) := by
      dsimp only [r]; field_simp [hwz.ne', hwze.ne']
    rw [hrew]
    split_ifs with hr1'
    · have : 1 / 2 ≤ 1 / (2 * r) := by
        rw [div_le_div_iff₀ (by norm_num) (by positivity)]; linarith
      linarith
    · have : 1 / (4 * r) ≤ 1 / (2 * r) := by
        rw [div_le_div_iff₀ (by positivity) (by positivity)]; linarith
      linarith
  constructor
  · intro hdp
    have h2wz : 2 * WZ ≤ 2 * WZ - P.delt * (y 2 - e 2) := by
      have : P.delt * (y 2 - e 2) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hdp.le (by linarith)
      linarith
    have h1 : P.r2 / WZ * (P.delt + P.r1 + P.r2 + P.muh * ((WZ + WZs) / (2 * WZ))) ≤
        P.r2 * (P.delt + P.r1) / WZ +
          (P.r2 * P.muh * (WZ + WZs) + P.r2 ^ 2 * (2 * WZ - P.delt * (y 2 - e 2))) / (2 * WZ ^ 2) := by
      have hid : P.r2 * (P.delt + P.r1) / WZ +
          (P.r2 * P.muh * (WZ + WZs) + P.r2 ^ 2 * (2 * WZ - P.delt * (y 2 - e 2))) / (2 * WZ ^ 2) -
          P.r2 / WZ * (P.delt + P.r1 + P.r2 + P.muh * ((WZ + WZs) / (2 * WZ))) =
          P.r2 ^ 2 * (-(P.delt * (y 2 - e 2))) / (2 * WZ ^ 2) := by
        field_simp [hwz.ne']; ring
      have hnn : 0 ≤ P.r2 ^ 2 * (-(P.delt * (y 2 - e 2))) / (2 * WZ ^ 2) := by
        have : 0 ≤ -(P.delt * (y 2 - e 2)) := by linarith
        positivity
      linarith
    have h2 : (if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)) * eqRho P ≤
        P.delt + P.r1 + P.r2 + P.muh * ((WZ + WZs) / (2 * WZ)) := by
      set c := if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)
      have hc1 : c ≤ 1 := by linarith
      have hm1 : c * P.delt ≤ P.delt := mul_le_of_le_one_left hdp.le hc1
      have hm2 : c * P.r1 ≤ P.r1 := mul_le_of_le_one_left hr1.le hc1
      have hm3 : c * P.r2 ≤ P.r2 := mul_le_of_le_one_left hr2.le hc1
      have hm4 : c * P.muh ≤ P.muh * ((WZ + WZs) / (2 * WZ)) := by
        rw [mul_comm]; exact mul_le_mul_of_nonneg_left hc_le_half hmh.le
      unfold eqRho; linarith
    have h3 := mul_le_mul_of_nonneg_left h2 (div_nonneg hr2.le hwz.le)
    have hrew : (if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)) * P.r2 * eqRho P / WZ =
        P.r2 / WZ * ((if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)) * eqRho P) := by ring
    linarith
  · intro hd0
    have h2 : (if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)) * eqRho P ≤
        P.r1 + 3 / 4 * P.r2 + P.muh * ((WZ + WZs) / (2 * WZ)) := by
      set c := if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)
      have hc1 : c ≤ 1 := by linarith
      have hm1 : c * P.r1 ≤ P.r1 := mul_le_of_le_one_left hr1.le hc1
      have hm2 : c * P.r2 ≤ 3 / 4 * P.r2 := mul_le_mul_of_nonneg_right hc_le34 hr2.le
      have hm3 : c * P.muh ≤ P.muh * ((WZ + WZs) / (2 * WZ)) := by
        rw [mul_comm]; exact mul_le_mul_of_nonneg_left hc_le_half hmh.le
      unfold eqRho; rw [hd0]; linarith
    have h3 := mul_le_mul_of_nonneg_left h2 (div_nonneg hr2.le hwz.le)
    have hrew1 : (if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)) * P.r2 * eqRho P / WZ =
        P.r2 / WZ * ((if r ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * r)) * eqRho P) := by ring
    have hrew2 : P.r2 / WZ * (P.r1 + 3 / 4 * P.r2 + P.muh * ((WZ + WZs) / (2 * WZ))) =
        P.r2 * (P.r1 + 3 / 4 * P.r2) / WZ + P.r2 * P.muh * (WZ + WZs) / (2 * WZ ^ 2) := by
      field_simp [hwz.ne'] <;> ring
    linarith

private lemma core_Q1 {P : Params} {e y : State} {t : ℝ}
    (hP : P.Legal) (he : EndemicEq P e) (hy : InInterior y)
    (ht0 : 0 < t) (ht3 : t ^ 3 = y 0 / e 0) (hS : y 0 ≤ e 0) (hR : e 2 ≤ y 2) :
    (0 < P.delt → corePos P e y t ≤
      -(P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y) -
      P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2) ∧
    (P.delt = 0 → coreZero P e y t ≤
      -(3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y) -
      P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2) := by
  have ⟨_, _, _, _, hmh, _, hd, hr1, hr2⟩ := hP
  obtain ⟨_, _, hB_eq, _, _, _⟩ := endemic_eqs hP he
  have hA := eqA_pos hP he.2
  have hwz := wzVal_pos hP hy
  have hwze := wzVal_pos hP he.2
  have hNh := hostPop_pos hy
  have hNhe := hostPop_pos he.2
  have hF : eqA P e * (4 - 1 / (y 0 / e 0) - 3 * t) ≤ 0 := by
    rw [← ht3]; exact mul_nonpos_of_nonneg_of_nonpos hA.le (F_nonpos ht0)
  have hcross : P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) ≤ 0 := by
    have hdiff : 1 / y 0 - P.r1 / wzVal P y = (P.r1 * (y 1 + y 2) + P.delt * y 2) / (y 0 * wzVal P y) := by
      field_simp [(hy 0).ne', hwz.ne']; unfold wzVal hostPop; ring
    have hpos : 0 ≤ 1 / y 0 - P.r1 / wzVal P y := by
      rw [hdiff]; have := hy 0; have := hy 1; have := hy 2; positivity
    have h1 : P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos (mul_nonneg hr2.le hpos) (by linarith)
    exact mul_nonpos_of_nonpos_of_nonneg h1 (by linarith)
  have hpsi : max 0 (e 2 - y 2) = 0 := max_eq_left (by linarith)
  constructor
  · intro hdp
    have hquad_extra : 0 ≤ (P.r2 * P.muh * (wzVal P y + wzVal P e) +
        P.r2 ^ 2 * (2 * wzVal P y - P.delt * (y 2 - e 2))) / (2 * (wzVal P y) ^ 2) * (y 2 - e 2) ^ 2 := by
      have h2w : 0 < 2 * wzVal P y - P.delt * (y 2 - e 2) := by
        unfold wzVal hostPop; have := hy 0; have := hy 1; have := hy 2; have := he.2 2
        nlinarith only [hr1, hdp, ‹0 < y 0›, ‹0 < y 1›, ‹0 < y 2›, ‹0 < e 2›]
      positivity
    have hphi : P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
        (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤
        P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y +
        P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 := by
      rcases le_or_gt (hostPop y) (hostPop e) with hNle | hNgt
      · have hm : max 0 (1 - hostPop e / hostPop y) = 0 := by
          apply max_eq_left
          have : 1 ≤ hostPop e / hostPop y := (one_le_div hNh).mpr hNle
          linarith
        rw [hm, zero_pow (by norm_num), mul_zero, zero_mul]
        positivity
      · rcases le_or_gt (e 1) (y 1) with hIge | hIlt
        · have hneg : -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) ≤ 0 := by
            have : 0 ≤ P.muh * (hostPop y - hostPop e) := mul_nonneg hmh.le (by linarith)
            have : 0 ≤ P.delt * (y 1 - e 1) := mul_nonneg hdp.le (by linarith)
            linarith
          have hlhs : P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
              (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤ 0 :=
            mul_nonpos_of_nonneg_of_nonpos (by positivity) hneg
          have hrhs : 0 ≤ P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y +
              P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 := by positivity
          linarith
        · have hm : max 0 (1 - hostPop e / hostPop y) = (hostPop y - hostPop e) / hostPop y := by
            have h1 : 1 - hostPop e / hostPop y = (hostPop y - hostPop e) / hostPop y := by
              field_simp [hNh.ne']
            rw [h1, max_eq_right (div_nonneg (by linarith) hNh.le)]
          rw [hm]
          have h1 : P.r1 / (2 * P.delt) * ((hostPop y - hostPop e) / hostPop y) ^ 2 *
              (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤
              P.r1 / 2 * (e 1 - y 1) * ((hostPop y - hostPop e) / hostPop y) ^ 2 := by
            have hneg : -P.muh * (hostPop y - hostPop e) ≤ 0 := by
              have : 0 ≤ P.muh * (hostPop y - hostPop e) := mul_nonneg hmh.le (by linarith)
              linarith
            have hmul := mul_le_mul_of_nonneg_left (show -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) ≤
                P.delt * (e 1 - y 1) by linarith)
              (show 0 ≤ P.r1 / (2 * P.delt) * ((hostPop y - hostPop e) / hostPop y) ^ 2 by positivity)
            have hr : P.r1 / (2 * P.delt) * ((hostPop y - hostPop e) / hostPop y) ^ 2 * (P.delt * (e 1 - y 1)) =
                P.r1 / 2 * (e 1 - y 1) * ((hostPop y - hostPop e) / hostPop y) ^ 2 := by
              field_simp [hdp.ne'] <;> ring
            linarith
          have h2 : P.r1 * (e 1 - y 1) ≤ (P.r2 + P.muh) * e 2 := by
            unfold eqB at hB_eq
            have : 0 < P.r1 * y 1 := mul_pos hr1 (hy 1)
            linarith
          have h3 : P.r1 / 2 * (e 1 - y 1) * ((hostPop y - hostPop e) / hostPop y) ^ 2 ≤
              (P.r2 + P.muh) * e 2 / 2 * ((hostPop y - hostPop e) / hostPop y) ^ 2 := by
            have := mul_le_mul_of_nonneg_right h2
              (show 0 ≤ ((hostPop y - hostPop e) / hostPop y) ^ 2 / 2 by positivity)
            linarith
          have hNR : hostPop y - hostPop e ≤ y 2 - e 2 := by unfold hostPop; linarith
          have hZ_lo : (P.delt + P.r1) * (hostPop y - hostPop e) ≤ wzVal P y - wzVal P e := by
            have hid : wzVal P y - wzVal P e = P.r1 * (hostPop y - hostPop e) + P.delt * (y 2 - e 2) := by
              unfold wzVal; ring
            have : P.delt * (hostPop y - hostPop e) ≤ P.delt * (y 2 - e 2) :=
              mul_le_mul_of_nonneg_left hNR hdp.le
            linarith
          have hWZ_hi : wzVal P y ≤ (P.delt + P.r1) * hostPop y := by
            unfold wzVal hostPop
            have := hy 0; have := hy 1
            nlinarith only [hdp, ‹0 < y 0›, ‹0 < y 1›]
          have he2_lt : e 2 ≤ hostPop y := by
            unfold hostPop; have := hy 0; have := hy 1; linarith
          have hpart_r2 : P.r2 * e 2 / 2 * ((hostPop y - hostPop e) / hostPop y) ^ 2 ≤
              P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 := by
            have hsq1 : (hostPop y - hostPop e) ^ 2 ≤ (y 2 - e 2) ^ 2 := by
              have : 0 ≤ hostPop y - hostPop e := by linarith
              nlinarith only [this, hNR]
            have hfrac : e 2 / (hostPop y) ^ 2 ≤ (P.delt + P.r1) / wzVal P y := by
              rw [div_le_div_iff₀ (sq_pos_of_pos hNh) hwz]
              calc e 2 * wzVal P y ≤ hostPop y * ((P.delt + P.r1) * hostPop y) :=
                    mul_le_mul he2_lt hWZ_hi hwz.le hNh.le
                _ = (P.delt + P.r1) * (hostPop y) ^ 2 := by ring
            have := mul_le_mul hfrac hsq1 (sq_nonneg _) (by positivity)
            have hl : P.r2 * e 2 / 2 * ((hostPop y - hostPop e) / hostPop y) ^ 2 =
                P.r2 / 2 * (e 2 / (hostPop y) ^ 2 * (hostPop y - hostPop e) ^ 2) := by ring
            have hr : P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 =
                P.r2 / 2 * ((P.delt + P.r1) / wzVal P y * (y 2 - e 2) ^ 2) := by ring
            rw [hl, hr]; exact mul_le_mul_of_nonneg_left this (by positivity)
          have hpart_mh : P.muh * e 2 / 2 * ((hostPop y - hostPop e) / hostPop y) ^ 2 ≤
              P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by
            have hZ2 : (P.delt + P.r1) ^ 2 * (hostPop y - hostPop e) ^ 2 ≤ (wzVal P y - wzVal P e) ^ 2 := by
              have : 0 ≤ (P.delt + P.r1) * (hostPop y - hostPop e) := by
                have : 0 ≤ hostPop y - hostPop e := by linarith
                positivity
              nlinarith only [this, hZ_lo]
            have hfrac : e 2 / (hostPop y) ^ 2 ≤ (P.delt + P.r1) ^ 2 / (P.delt * wzVal P y) := by
              rw [div_le_div_iff₀ (sq_pos_of_pos hNh) (mul_pos hdp hwz)]
              calc e 2 * (P.delt * wzVal P y)
                  = P.delt * (e 2 * wzVal P y) := by ring
                _ ≤ P.delt * (hostPop y * ((P.delt + P.r1) * hostPop y)) :=
                    mul_le_mul_of_nonneg_left (mul_le_mul he2_lt hWZ_hi hwz.le hNh.le) hdp.le
                _ = P.delt * (P.delt + P.r1) * (hostPop y) ^ 2 := by ring
                _ ≤ (P.delt + P.r1) ^ 2 * (hostPop y) ^ 2 := by
                    have : P.delt * (P.delt + P.r1) ≤ (P.delt + P.r1) ^ 2 := by
                      nlinarith only [hr1, hdp]
                    exact mul_le_mul_of_nonneg_right this (sq_nonneg _)
            have h1' : e 2 / (hostPop y) ^ 2 * (hostPop y - hostPop e) ^ 2 ≤
                (wzVal P y - wzVal P e) ^ 2 / (P.delt * wzVal P y) := by
              calc e 2 / (hostPop y) ^ 2 * (hostPop y - hostPop e) ^ 2
                  ≤ (P.delt + P.r1) ^ 2 / (P.delt * wzVal P y) * (hostPop y - hostPop e) ^ 2 :=
                    mul_le_mul_of_nonneg_right hfrac (sq_nonneg _)
                _ = (P.delt + P.r1) ^ 2 * (hostPop y - hostPop e) ^ 2 / (P.delt * wzVal P y) := by ring
                _ ≤ (wzVal P y - wzVal P e) ^ 2 / (P.delt * wzVal P y) :=
                    div_le_div_of_nonneg_right hZ2 (mul_pos hdp hwz).le
            have hl : P.muh * e 2 / 2 * ((hostPop y - hostPop e) / hostPop y) ^ 2 =
                P.muh / 2 * (e 2 / (hostPop y) ^ 2 * (hostPop y - hostPop e) ^ 2) := by ring
            have hr : P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y =
                P.muh / 2 * ((wzVal P y - wzVal P e) ^ 2 / (P.delt * wzVal P y)) := by
              field_simp [hdp.ne', hwz.ne'] <;> ring
            rw [hl, hr]; exact mul_le_mul_of_nonneg_left h1' (by positivity)
          linarith
    unfold corePos
    rw [hpsi, zero_pow (by norm_num : 4 ≠ 0), zero_div, mul_zero, zero_mul, zero_mul, sub_zero]
    have hsplit_Z : P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y =
        P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y +
        P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by ring
    have hsplit_R : P.r2 * (P.delt + P.r1) / wzVal P y * (y 2 - e 2) ^ 2 =
        P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 +
        P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 := by ring
    linarith
  · intro hd0
    have hsq1 : 0 ≤ (wzVal P y - wzVal P e - P.r2 / 2 * (y 2 - e 2)) ^ 2 / wzVal P y := by positivity
    have hsq2 : 0 ≤ P.r2 * P.muh * (wzVal P y + wzVal P e) / (2 * (wzVal P y) ^ 2) * (y 2 - e 2) ^ 2 := by
      positivity
    unfold coreZero
    rw [hpsi, zero_pow (by norm_num : 4 ≠ 0), zero_div, mul_zero, zero_mul, zero_mul, sub_zero]
    linarith

set_option maxHeartbeats 400000 in
private lemma core_Q4 {P : Params} {e y : State} {t : ℝ}
    (hP : P.Legal) (he : EndemicEq P e) (hy : InInterior y)
    (ht0 : 0 < t) (ht3 : t ^ 3 = y 0 / e 0) (hS : e 0 ≤ y 0) (hR : y 2 ≤ e 2) :
    (0 < P.delt → corePos P e y t ≤ 0) ∧ (P.delt = 0 → coreZero P e y t ≤ 0) := by
  have ⟨_, _, _, _, hmh, _, hd, hr1, hr2⟩ := hP
  obtain ⟨_, _, hB_eq, _, _, hWZs_eq⟩ := endemic_eqs hP he
  have hA := eqA_pos hP he.2
  have hB := eqB_pos hP he.2
  have hrho := eqRho_pos hP
  have hwz := wzVal_pos hP hy
  have hwze := wzVal_pos hP he.2
  have hNh := hostPop_pos hy
  have hNhe := hostPop_pos he.2
  set x : ℝ := y 0 / e 0
  set yi : ℝ := y 1 / e 1
  set z : ℝ := y 2 / e 2
  have hx1 : 1 ≤ x := (one_le_div (he.2 0)).mpr hS
  have ht1 : 1 ≤ t := by
    by_contra hlt; push_neg at hlt
    have : t ^ 3 < 1 := by nlinarith only [ht0, hlt, sq_nonneg t]
    linarith
  have hz0 : 0 < z := div_pos (hy 2) (he.2 2)
  have hz1 : z ≤ 1 := (div_le_one (he.2 2)).mpr hR
  have hBA : eqB P e ≤ eqA P e := by
    unfold eqA eqB; have := he.2 1; nlinarith only [hmh, hd, ‹0 < e 1›]
  have hCA : P.r2 * e 2 ≤ eqA P e := by
    have : P.r2 * e 2 ≤ eqB P e := by rw [hB_eq]; have := he.2 2; nlinarith only [hmh, ‹0 < e 2›]
    linarith
  have hcross : P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) ≤ 0 := by
    have hdiff : 1 / y 0 - P.r1 / wzVal P y = (P.r1 * (y 1 + y 2) + P.delt * y 2) / (y 0 * wzVal P y) := by
      field_simp [(hy 0).ne', hwz.ne']; unfold wzVal hostPop; ring
    have hpos : 0 ≤ 1 / y 0 - P.r1 / wzVal P y := by
      rw [hdiff]; have := hy 0; have := hy 1; have := hy 2; positivity
    have h1 : 0 ≤ P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) :=
      mul_nonneg (mul_nonneg hr2.le hpos) (by linarith)
    exact mul_nonpos_of_nonneg_of_nonpos h1 (by linarith)
  have hnF : 0 ≤ 3 * t + 1 / x - 4 := by rw [← ht3]; linarith [F_nonpos ht0]
  have hpsi_core :
      -(1 / 2 * P.r2 * eqRho P / wzVal P y * (y 2 - e 2) ^ 2) -
      gammaVal P e * ((max 0 (e 2 - y 2)) ^ 4 / (e 2) ^ 4) * eqB P e * (yi - z) ≤
      1 / 4 * eqA P e * (3 * t + 1 / x - 4) := by
    have hm : max 0 (e 2 - y 2) = e 2 - y 2 := max_eq_right (by linarith)
    rw [hm]
    have hratio : (e 2 - y 2) ^ 4 / (e 2) ^ 4 = (1 - z) ^ 4 := by
      dsimp only [z]; field_simp [(he.2 2).ne'] <;> ring
    have hgB : gammaVal P e * eqB P e = 3 * P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e := by
      unfold gammaVal; field_simp [hB.ne', hwze.ne']
    have hR2 : (y 2 - e 2) ^ 2 = (e 2) ^ 2 * (1 - z) ^ 2 := by
      dsimp only [z]; field_simp [(he.2 2).ne'] <;> ring
    rw [hratio, show gammaVal P e * (1 - z) ^ 4 * eqB P e = gammaVal P e * eqB P e * (1 - z) ^ 4 by ring,
      hgB, hR2]
    rcases le_or_gt z yi with hge | hlt
    · have h1 : 0 ≤ 1 / 2 * P.r2 * eqRho P / wzVal P y * ((e 2) ^ 2 * (1 - z) ^ 2) := by positivity
      have h2 : 0 ≤ 3 * P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (1 - z) ^ 4 * (yi - z) := by
        have : 0 ≤ yi - z := by linarith
        positivity
      have h3 : 0 ≤ 1 / 4 * eqA P e * (3 * t + 1 / x - 4) := by positivity
      linarith
    · have hpsi_ub : -(3 * P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (1 - z) ^ 4 * (yi - z)) ≤
          4 / 9 * (P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e) * (1 - z) ^ 2 := by
        have h1 : -(yi - z) ≤ z := by have : 0 < yi := div_pos (hy 1) (he.2 1); linarith
        have h2 : 3 * z * (1 - z) ^ 2 ≤ 4 / 9 := by
          have : 4 - 27 * z * (1 - z) ^ 2 = (3 * z - 1) ^ 2 * (4 - 3 * z) := by ring
          have : 0 ≤ (3 * z - 1) ^ 2 * (4 - 3 * z) :=
            mul_nonneg (sq_nonneg _) (by linarith)
          linarith
        have h3 : 3 * (1 - z) ^ 4 * (-(yi - z)) ≤ 4 / 9 * (1 - z) ^ 2 := by
          calc 3 * (1 - z) ^ 4 * (-(yi - z))
              ≤ 3 * (1 - z) ^ 4 * z := mul_le_mul_of_nonneg_left h1 (by positivity)
            _ = (3 * z * (1 - z) ^ 2) * (1 - z) ^ 2 := by ring
            _ ≤ 4 / 9 * (1 - z) ^ 2 := mul_le_mul_of_nonneg_right h2 (sq_nonneg _)
        have hmul := mul_le_mul_of_nonneg_left h3
          (show 0 ≤ P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e by have := he.2 2; positivity)
        have hl : -(3 * P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (1 - z) ^ 4 * (yi - z)) =
            P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (3 * (1 - z) ^ 4 * (-(yi - z))) := by ring
        have hr : 4 / 9 * (P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e) * (1 - z) ^ 2 =
            P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (4 / 9 * (1 - z) ^ 2) := by ring
        linarith
      rcases le_or_gt (wzVal P y) (9 / 8 * wzVal P e) with hmu_le | hmu_gt
      · have hcmp : 4 / 9 / wzVal P e ≤ 1 / (2 * wzVal P y) := by
          rw [div_le_div_iff₀ hwze (by positivity)]; linarith
        have hmul := mul_le_mul_of_nonneg_right hcmp
          (show 0 ≤ P.r2 * eqRho P * (e 2) ^ 2 * (1 - z) ^ 2 by have := he.2 2; positivity)
        have h3 : 0 ≤ 1 / 4 * eqA P e * (3 * t + 1 / x - 4) := by positivity
        have hrew1 : 4 / 9 * (P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e) * (1 - z) ^ 2 =
            4 / 9 / wzVal P e * (P.r2 * eqRho P * (e 2) ^ 2 * (1 - z) ^ 2) := by ring
        have hrew2 : 1 / 2 * P.r2 * eqRho P / wzVal P y * ((e 2) ^ 2 * (1 - z) ^ 2) =
            1 / (2 * wzVal P y) * (P.r2 * eqRho P * (e 2) ^ 2 * (1 - z) ^ 2) := by ring
        linarith
      · set mu : ℝ := wzVal P y / wzVal P e
        have hmu_lo : 9 / 8 < mu := by dsimp only [mu]; rw [lt_div_iff₀ hwze]; linarith
        have hI_lt : y 1 < e 1 := by
          have : y 1 / e 1 < 1 := lt_of_lt_of_le hlt hz1
          exact (div_lt_one (he.2 1)).mp this
        have hWZ_lt : wzVal P y - wzVal P e < P.r1 * (y 0 - e 0) := by
          unfold wzVal hostPop
          nlinarith only [hr1, hd, hI_lt, hR]
        have hmu_eq : wzVal P y - wzVal P e = (mu - 1) * wzVal P e := by
          dsimp only [mu]; field_simp [hwze.ne'] <;> ring
        have hS_eq : P.r1 * (y 0 - e 0) = (wzVal P e - eqRho P * e 2) * (x - 1) := by
          have h1 : P.r1 * e 0 = wzVal P e - eqRho P * e 2 := by linarith [hWZs_eq]
          have h2 : P.r1 * (y 0 - e 0) = (P.r1 * e 0) * (x - 1) := by
            dsimp only [x]; field_simp [(he.2 0).ne'] <;> ring
          rw [h2, h1]
        have hineq : (mu - 1) * wzVal P e ≤ (wzVal P e - eqRho P * e 2) * (x - 1) := by linarith
        have hdist : (wzVal P e - eqRho P * e 2) * (x - 1) =
            wzVal P e * (x - 1) - eqRho P * e 2 * (x - 1) := by ring
        have hmu_hi : mu ≤ t ^ 3 := by
          rw [ht3]
          have hpos : 0 ≤ eqRho P * e 2 * (x - 1) := by
            have := he.2 2
            have : 0 ≤ x - 1 := by linarith
            positivity
          have : (mu - 1) * wzVal P e ≤ wzVal P e * (x - 1) := by linarith
          have : mu - 1 ≤ x - 1 := by nlinarith only [this, hwze]
          linarith
        have hx_gt1 : 1 < x := by rw [← ht3]; linarith
        have halpha : eqRho P * e 2 / wzVal P e * (x - 1) ≤ x - mu := by
          have : eqRho P * e 2 * (x - 1) ≤ (x - mu) * wzVal P e := by linarith
          rw [div_mul_eq_mul_div, div_le_iff₀ hwze]
          linarith
        have hq4 := q4_main_ineq ht1 hmu_lo.le hmu_hi
        rw [ht3] at hq4
        have hcoeff_nn : 0 ≤ 4 / 9 - 1 / (2 * mu) := by
          have : 1 / (2 * mu) ≤ 4 / 9 := by
            rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith
          linarith
        have h1z2 : (1 - z) ^ 2 ≤ 1 := by
          have h0 : 0 ≤ 1 - z := by linarith
          have h1 : 1 - z ≤ 1 := by linarith
          nlinarith only [h0, h1]
        have hdiff_eq : 4 / 9 * (P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e) * (1 - z) ^ 2 -
            1 / 2 * P.r2 * eqRho P / wzVal P y * ((e 2) ^ 2 * (1 - z) ^ 2) =
            (4 / 9 - 1 / (2 * mu)) * (eqRho P * e 2 / wzVal P e) * (P.r2 * e 2) * (1 - z) ^ 2 := by
          dsimp only [mu]; field_simp [hwze.ne', hwz.ne'] <;> ring
        have hstep1 : (4 / 9 - 1 / (2 * mu)) * (eqRho P * e 2 / wzVal P e) * (P.r2 * e 2) * (1 - z) ^ 2 ≤
            (4 / 9 - 1 / (2 * mu)) * ((x - mu) / (x - 1)) * eqA P e := by
          have halpha' : eqRho P * e 2 / wzVal P e ≤ (x - mu) / (x - 1) :=
            (le_div_iff₀ (by linarith)).mpr halpha
          have hp1 : (4 / 9 - 1 / (2 * mu)) * (eqRho P * e 2 / wzVal P e) * (P.r2 * e 2) * (1 - z) ^ 2 ≤
              (4 / 9 - 1 / (2 * mu)) * (eqRho P * e 2 / wzVal P e) * (P.r2 * e 2) :=
            mul_le_of_le_one_right (by have := he.2 2; positivity) h1z2
          have hp2 : (4 / 9 - 1 / (2 * mu)) * (eqRho P * e 2 / wzVal P e) * (P.r2 * e 2) ≤
              (4 / 9 - 1 / (2 * mu)) * ((x - mu) / (x - 1)) * eqA P e := by
            have hA1 : (4 / 9 - 1 / (2 * mu)) * (eqRho P * e 2 / wzVal P e) ≤
                (4 / 9 - 1 / (2 * mu)) * ((x - mu) / (x - 1)) :=
              mul_le_mul_of_nonneg_left halpha' hcoeff_nn
            exact mul_le_mul hA1 hCA (by have := he.2 2; positivity)
              (mul_nonneg hcoeff_nn (div_nonneg (by linarith [hmu_hi, ht3]) (by linarith)))
          linarith
        have hq4' : (4 / 9 - 1 / (2 * mu)) * ((x - mu) / (x - 1)) ≤ 1 / 4 * (3 * t + 1 / x - 4) := by
          rw [mul_div_assoc', div_le_iff₀ (by linarith)]
          linarith
        have hstep2 := mul_le_mul_of_nonneg_right hq4' hA.le
        have hrewA : 1 / 4 * (3 * t + 1 / x - 4) * eqA P e = 1 / 4 * eqA P e * (3 * t + 1 / x - 4) := by ring
        linarith
  have hdiss := q_diss_bound_le hP he.2 hy hR
  have hc_ge_half : (1 : ℝ) / 2 ≤ if wzVal P y / wzVal P e ≤ 1 then 3 / 4 else 1 / 2 + 1 / (4 * (wzVal P y / wzVal P e)) := by
    split_ifs
    · norm_num
    · have : 0 < 1 / (4 * (wzVal P y / wzVal P e)) := by positivity
      linarith
  constructor
  · intro hdp
    have hU1_lb : 1 / 2 * P.r2 * eqRho P / wzVal P y ≤
        P.r2 * (P.delt + P.r1) / wzVal P y +
          (P.r2 * P.muh * (wzVal P y + wzVal P e) +
            P.r2 ^ 2 * (2 * wzVal P y - P.delt * (y 2 - e 2))) / (2 * (wzVal P y) ^ 2) := by
      have h1 := hdiss.1 hdp
      have h2 := mul_le_mul_of_nonneg_right hc_ge_half (show 0 ≤ P.r2 * eqRho P / wzVal P y by positivity)
      have hrew : (1 : ℝ) / 2 * (P.r2 * eqRho P / wzVal P y) = 1 / 2 * P.r2 * eqRho P / wzVal P y := by ring
      have hrew2 : (if wzVal P y / wzVal P e ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * (wzVal P y / wzVal P e))) *
          (P.r2 * eqRho P / wzVal P y) =
          (if wzVal P y / wzVal P e ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * (wzVal P y / wzVal P e))) *
          P.r2 * eqRho P / wzVal P y := by ring
      linarith
    have hU1_sq := mul_le_mul_of_nonneg_right hU1_lb (sq_nonneg (y 2 - e 2))
    have hphi_ub : P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
        (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤
        3 / 4 * eqA P e * (3 * t + 1 / x - 4) := by
      rcases le_or_gt (hostPop y) (hostPop e) with hNle | hNgt
      · have hm : max 0 (1 - hostPop e / hostPop y) = 0 := by
          apply max_eq_left
          have : 1 ≤ hostPop e / hostPop y := (one_le_div hNh).mpr hNle
          linarith
        rw [hm, zero_pow (by norm_num), mul_zero, zero_mul]
        positivity
      · rcases le_or_gt (e 1) (y 1) with hIge | hIlt
        · have hneg : -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) ≤ 0 := by
            have : 0 ≤ P.muh * (hostPop y - hostPop e) := mul_nonneg hmh.le (by linarith)
            have : 0 ≤ P.delt * (y 1 - e 1) := mul_nonneg hdp.le (by linarith)
            linarith
          have hlhs : P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
              (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤ 0 :=
            mul_nonpos_of_nonneg_of_nonpos (by positivity) hneg
          have hrhs : 0 ≤ 3 / 4 * eqA P e * (3 * t + 1 / x - 4) := by positivity
          linarith
        · have hq_le : 1 - hostPop e / hostPop y ≤ 1 - 1 / x := by
            have hnum : hostPop y - hostPop e ≤ y 0 - e 0 := by unfold hostPop; linarith
            have hden : y 0 ≤ hostPop y := by unfold hostPop; have := hy 1; have := hy 2; linarith
            have h1 : 1 - hostPop e / hostPop y = (hostPop y - hostPop e) / hostPop y := by
              field_simp [hNh.ne']
            have h2 : 1 - 1 / x = (y 0 - e 0) / y 0 := by
              dsimp only [x]; field_simp [(he.2 0).ne', (hy 0).ne']
            rw [h1, h2]
            calc (hostPop y - hostPop e) / hostPop y
                ≤ (y 0 - e 0) / hostPop y := div_le_div_of_nonneg_right hnum hNh.le
              _ ≤ (y 0 - e 0) / y 0 := div_le_div_of_nonneg_left (by linarith) (hy 0) hden
          have hq_nn : 0 ≤ 1 - hostPop e / hostPop y := by
            have : hostPop e / hostPop y ≤ 1 := (div_le_one hNh).mpr hNgt.le
            linarith
          rw [max_eq_right hq_nn]
          have hsq : (1 - hostPop e / hostPop y) ^ 2 ≤ (1 - 1 / x) ^ 2 := by
            nlinarith only [hq_nn, hq_le]
          have h1 : P.r1 / (2 * P.delt) * (1 - hostPop e / hostPop y) ^ 2 *
              (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤
              1 / 2 * eqA P e * (1 - 1 / x) ^ 2 := by
            have hneg : -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) ≤ P.delt * (e 1 - y 1) := by
              have : 0 ≤ P.muh * (hostPop y - hostPop e) := mul_nonneg hmh.le (by linarith)
              linarith
            have ha := mul_le_mul_of_nonneg_left hneg
              (show 0 ≤ P.r1 / (2 * P.delt) * (1 - hostPop e / hostPop y) ^ 2 by positivity)
            have hrew : P.r1 / (2 * P.delt) * (1 - hostPop e / hostPop y) ^ 2 * (P.delt * (e 1 - y 1)) =
                1 / 2 * (P.r1 * (e 1 - y 1)) * (1 - hostPop e / hostPop y) ^ 2 := by
              field_simp [hdp.ne'] <;> ring
            have hI_ub : P.r1 * (e 1 - y 1) ≤ eqA P e := by
              have : P.r1 * (e 1 - y 1) ≤ eqB P e := by
                unfold eqB; have : 0 < P.r1 * y 1 := mul_pos hr1 (hy 1); linarith
              linarith
            have hb : 1 / 2 * (P.r1 * (e 1 - y 1)) * (1 - hostPop e / hostPop y) ^ 2 ≤
                1 / 2 * eqA P e * (1 - 1 / x) ^ 2 := by
              have : 1 / 2 * (P.r1 * (e 1 - y 1)) ≤ 1 / 2 * eqA P e := by linarith
              exact mul_le_mul this hsq (sq_nonneg _) (by positivity)
            linarith
          have h23 := negF_ge_two_thirds ht1
          rw [ht3] at h23
          have h3 : 1 / 2 * (1 - 1 / x) ^ 2 ≤ 3 / 4 * (3 * t + 1 / x - 4) := by linarith
          have h4 := mul_le_mul_of_nonneg_left h3 hA.le
          linarith
    have hZ_nn : 0 ≤ P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
    unfold corePos
    dsimp only [x, yi, z] at hpsi_core hphi_ub
    linarith
  · intro hd0
    have hU1_lb : 1 / 2 * P.r2 * eqRho P / wzVal P y ≤
        P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y +
          P.r2 * P.muh * (wzVal P y + wzVal P e) / (2 * (wzVal P y) ^ 2) := by
      have h1 := hdiss.2 hd0
      have h2 := mul_le_mul_of_nonneg_right hc_ge_half (show 0 ≤ P.r2 * eqRho P / wzVal P y by positivity)
      have hrew : (1 : ℝ) / 2 * (P.r2 * eqRho P / wzVal P y) = 1 / 2 * P.r2 * eqRho P / wzVal P y := by ring
      have hrew2 : (if wzVal P y / wzVal P e ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * (wzVal P y / wzVal P e))) *
          (P.r2 * eqRho P / wzVal P y) =
          (if wzVal P y / wzVal P e ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * (wzVal P y / wzVal P e))) *
          P.r2 * eqRho P / wzVal P y := by ring
      linarith
    have hU1_sq := mul_le_mul_of_nonneg_right hU1_lb (sq_nonneg (y 2 - e 2))
    have hsq1 : 0 ≤ (wzVal P y - wzVal P e - P.r2 / 2 * (y 2 - e 2)) ^ 2 / wzVal P y := by positivity
    have hsq2 : 0 ≤ 3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
    have h34 : 0 ≤ 3 / 4 * eqA P e * (3 * t + 1 / x - 4) := by positivity
    unfold coreZero
    dsimp only [x, yi, z] at hpsi_core h34
    linarith

set_option maxHeartbeats 1200000 in
private lemma core_Q2 {P : Params} {e y : State} {t : ℝ}
    (hP : P.Legal) (he : EndemicEq P e) (hy : InInterior y)
    (ht0 : 0 < t) (ht3 : t ^ 3 = y 0 / e 0) (hS : e 0 ≤ y 0) (hR : e 2 ≤ y 2) :
    (0 < P.delt → corePos P e y t ≤ 0) ∧ (P.delt = 0 → coreZero P e y t ≤ 0) := by
  have ⟨_, _, _, _, hmh, _, hd, hr1, hr2⟩ := hP
  obtain ⟨_, _, hB_eq, _, _, _⟩ := endemic_eqs hP he
  have hA := eqA_pos hP he.2
  have hB := eqB_pos hP he.2
  have hwz := wzVal_pos hP hy
  have hwze := wzVal_pos hP he.2
  have hNh := hostPop_pos hy
  have hNhe := hostPop_pos he.2
  set x : ℝ := y 0 / e 0
  set yi : ℝ := y 1 / e 1
  set z : ℝ := y 2 / e 2
  set pS : ℝ := y 0 / hostPop y
  set pI : ℝ := y 1 / hostPop y
  set pR : ℝ := y 2 / hostPop y
  set wR : ℝ := (P.r1 + P.delt) * y 2 / wzVal P y
  set nF : ℝ := 3 * t + 1 / x - 4
  have hx1 : 1 ≤ x := (one_le_div (he.2 0)).mpr hS
  have hz1 : 1 ≤ z := (one_le_div (he.2 2)).mpr hR
  have ht1 : 1 ≤ t := by
    by_contra hlt; push_neg at hlt
    have : t ^ 3 < 1 := by nlinarith only [ht0, hlt, sq_nonneg t]
    linarith
  have hx0 : 0 < x := div_pos (hy 0) (he.2 0)
  have hyi0 : 0 < yi := div_pos (hy 1) (he.2 1)
  have hz0 : 0 < z := div_pos (hy 2) (he.2 2)
  have hpS : 0 < pS := div_pos (hy 0) hNh
  have hpI : 0 < pI := div_pos (hy 1) hNh
  have hpR : 0 < pR := div_pos (hy 2) hNh
  have hpSum : pS + pI + pR = 1 := by
    dsimp only [pS, pI, pR]; field_simp [hNh.ne']; unfold hostPop; ring
  have hnF : 0 ≤ nF := by dsimp only [nF]; rw [← ht3]; linarith [F_nonpos ht0]
  have hBA : eqB P e ≤ eqA P e := by
    unfold eqA eqB; have := he.2 1; nlinarith only [hmh, hd, ‹0 < e 1›]
  have hCB : P.r2 * e 2 ≤ eqB P e := by
    rw [hB_eq]; have := he.2 2; nlinarith only [hmh, ‹0 < e 2›]
  have hCA : P.r2 * e 2 ≤ eqA P e := le_trans hCB hBA
  have hpR_le_wR : pR ≤ wR := by
    dsimp only [pR, wR]
    rw [div_le_div_iff₀ hNh hwz]
    have hdiff : (P.r1 + P.delt) * y 2 * hostPop y - y 2 * wzVal P y =
        P.delt * y 2 * (y 0 + y 1) := by unfold wzVal hostPop; ring
    have hnn : 0 ≤ P.delt * y 2 * (y 0 + y 1) :=
      mul_nonneg (mul_nonneg hd (hy 2).le) (add_pos (hy 0) (hy 1)).le
    linarith
  have hCwR_le_ApR : P.r2 * e 2 * wR ≤ eqA P e * pR := by
    have h1 : P.r1 * hostPop y ≤ wzVal P y := by
      unfold wzVal; linarith [mul_nonneg hd (hy 2).le]
    have h2 : wR ≤ (P.r1 + P.delt) / P.r1 * pR := by
      dsimp only [wR, pR]
      rw [show (P.r1 + P.delt) / P.r1 * (y 2 / hostPop y) = (P.r1 + P.delt) * y 2 / (P.r1 * hostPop y) by ring]
      exact div_le_div_of_nonneg_left (by have := hy 2; positivity) (mul_pos hr1 hNh) h1
    have h3 : P.r2 * e 2 * ((P.r1 + P.delt) / P.r1) ≤ eqA P e := by
      have : eqB P e * ((P.r1 + P.delt) / P.r1) ≤ eqA P e := by
        unfold eqA eqB
        have hsimp : P.r1 * e 1 * ((P.r1 + P.delt) / P.r1) = (P.r1 + P.delt) * e 1 := by field_simp [hr1.ne']
        have hexp : (P.muh + P.delt + P.r1) * e 1 = P.muh * e 1 + (P.r1 + P.delt) * e 1 := by ring
        rw [hsimp, hexp]; linarith [mul_pos hmh (he.2 1)]
      have : P.r2 * e 2 * ((P.r1 + P.delt) / P.r1) ≤ eqB P e * ((P.r1 + P.delt) / P.r1) :=
        mul_le_mul_of_nonneg_right hCB (by positivity)
      linarith
    calc P.r2 * e 2 * wR
        ≤ P.r2 * e 2 * ((P.r1 + P.delt) / P.r1 * pR) :=
          mul_le_mul_of_nonneg_left h2 (by have := he.2 2; positivity)
      _ = (P.r2 * e 2 * ((P.r1 + P.delt) / P.r1)) * pR := by ring
      _ ≤ eqA P e * pR := mul_le_mul_of_nonneg_right h3 hpR.le
  have hr1I_le_pI : P.r1 * y 1 / wzVal P y ≤ pI := by
    dsimp only [pI]
    have h1 : P.r1 * hostPop y ≤ wzVal P y := by
      unfold wzVal; linarith [mul_nonneg hd (hy 2).le]
    rw [div_le_div_iff₀ hwz hNh]
    nlinarith only [h1, hy 1]
  have hsplit_cross :
      P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) -
        P.r2 * (P.delt + P.r1) / wzVal P y * (y 2 - e 2) ^ 2 =
      P.r2 * e 2 * wR * ((z - 1) * (x - z) / (x * z)) +
        P.r2 * (1 - 1 / x) * (P.r1 * y 1 / wzVal P y) * (y 2 - e 2) := by
    dsimp only [x, z, wR]
    field_simp [(hy 0).ne', (he.2 0).ne', (hy 2).ne', (he.2 2).ne', hwz.ne']
    unfold wzVal hostPop; ring
  have hpsi : max 0 (e 2 - y 2) = 0 := max_eq_left (by linarith)
  have hquad_pos_lb : 0 < P.delt →
      P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 ≤
        (P.r2 * P.muh * (wzVal P y + wzVal P e) +
          P.r2 ^ 2 * (2 * wzVal P y - P.delt * (y 2 - e 2))) / (2 * (wzVal P y) ^ 2) * (y 2 - e 2) ^ 2 := by
    intro hdp
    have hnum : P.r2 * (P.r2 + P.muh) * wzVal P y ≤
        P.r2 * P.muh * (wzVal P y + wzVal P e) + P.r2 ^ 2 * (2 * wzVal P y - P.delt * (y 2 - e 2)) := by
      have h1 : P.delt * (y 2 - e 2) ≤ wzVal P y := by
        unfold wzVal hostPop; have := hy 0; have := hy 1; have := hy 2; have := he.2 2
        nlinarith only [hr1, hdp, ‹0 < y 0›, ‹0 < y 1›, ‹0 < y 2›, ‹0 < e 2›]
      have hdiff : (P.r2 * P.muh * (wzVal P y + wzVal P e) +
          P.r2 ^ 2 * (2 * wzVal P y - P.delt * (y 2 - e 2))) -
          P.r2 * (P.r2 + P.muh) * wzVal P y =
          P.r2 * P.muh * wzVal P e + P.r2 ^ 2 * (wzVal P y - P.delt * (y 2 - e 2)) := by ring
      have hnn : 0 ≤ P.r2 * P.muh * wzVal P e + P.r2 ^ 2 * (wzVal P y - P.delt * (y 2 - e 2)) :=
        add_nonneg (by positivity) (mul_nonneg (sq_nonneg _) (by linarith))
      linarith
    have hfrac : P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) ≤
        (P.r2 * P.muh * (wzVal P y + wzVal P e) +
          P.r2 ^ 2 * (2 * wzVal P y - P.delt * (y 2 - e 2))) / (2 * (wzVal P y) ^ 2) := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith only [hnum, hwz]
    exact mul_le_mul_of_nonneg_right hfrac (sq_nonneg _)
  have hquad_zero_lb : P.delt = 0 →
      P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 ≤
        P.r2 * (3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 +
          P.r2 * P.muh * (wzVal P y + wzVal P e) / (2 * (wzVal P y) ^ 2) * (y 2 - e 2) ^ 2 := by
    intro _
    have hfrac : P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) ≤
        P.r2 * (3 / 4 * P.r2) / wzVal P y + P.r2 * P.muh * (wzVal P y + wzVal P e) / (2 * (wzVal P y) ^ 2) := by
      have hid : P.r2 * (3 / 4 * P.r2) / wzVal P y +
          P.r2 * P.muh * (wzVal P y + wzVal P e) / (2 * (wzVal P y) ^ 2) -
          P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) =
          P.r2 ^ 2 / (4 * wzVal P y) + P.r2 * P.muh * wzVal P e / (2 * (wzVal P y) ^ 2) := by
        field_simp [hwz.ne']; ring
      have hnn : 0 ≤ P.r2 ^ 2 / (4 * wzVal P y) + P.r2 * P.muh * wzVal P e / (2 * (wzVal P y) ^ 2) := by
        positivity
      linarith
    have hmul := mul_le_mul_of_nonneg_right hfrac (sq_nonneg (y 2 - e 2))
    have hdist : (P.r2 * (3 / 4 * P.r2) / wzVal P y +
        P.r2 * P.muh * (wzVal P y + wzVal P e) / (2 * (wzVal P y) ^ 2)) * (y 2 - e 2) ^ 2 =
        P.r2 * (3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 +
        P.r2 * P.muh * (wzVal P y + wzVal P e) / (2 * (wzVal P y) ^ 2) * (y 2 - e 2) ^ 2 := by ring
    linarith
  have hpiece2_amgm :
      P.r2 * (1 - 1 / x) * (P.r1 * y 1 / wzVal P y) * (y 2 - e 2) -
        P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 ≤
      1 / 2 * (P.r2 * e 2) * (1 - 1 / x) ^ 2 * yi * pI := by
    have hsq : 0 ≤ P.r2 / (2 * wzVal P y * (P.r2 + P.muh)) *
        ((P.r2 + P.muh) * (y 2 - e 2) - (1 - 1 / x) * (P.r1 * y 1)) ^ 2 := by positivity
    have hid : P.r2 * (1 - 1 / x) ^ 2 * (P.r1 * y 1) ^ 2 / (2 * wzVal P y * (P.r2 + P.muh)) -
        (P.r2 * (1 - 1 / x) * (P.r1 * y 1 / wzVal P y) * (y 2 - e 2) -
          P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) * (y 2 - e 2) ^ 2) =
        P.r2 / (2 * wzVal P y * (P.r2 + P.muh)) *
          ((P.r2 + P.muh) * (y 2 - e 2) - (1 - 1 / x) * (P.r1 * y 1)) ^ 2 := by
      field_simp [hwz.ne', (show P.r2 + P.muh ≠ 0 by linarith)]; ring
    have hrew : P.r2 * (1 - 1 / x) ^ 2 * (P.r1 * y 1) ^ 2 / (2 * wzVal P y * (P.r2 + P.muh)) =
        1 / 2 * (P.r2 * e 2) * (1 - 1 / x) ^ 2 * yi * (P.r1 * y 1 / wzVal P y) := by
      have h1 : P.r1 * y 1 / (P.r2 + P.muh) = e 2 * yi := by
        dsimp only [yi]; unfold eqB at hB_eq
        field_simp [(show P.r2 + P.muh ≠ 0 by linarith), (he.2 1).ne']
        rw [show P.r1 * y 1 * e 1 = (P.r1 * e 1) * y 1 by ring, hB_eq]; ring
      calc P.r2 * (1 - 1 / x) ^ 2 * (P.r1 * y 1) ^ 2 / (2 * wzVal P y * (P.r2 + P.muh))
          = 1 / 2 * P.r2 * (1 - 1 / x) ^ 2 * (P.r1 * y 1 / (P.r2 + P.muh)) * (P.r1 * y 1 / wzVal P y) := by
            field_simp [hwz.ne', (show P.r2 + P.muh ≠ 0 by linarith)]
        _ = 1 / 2 * (P.r2 * e 2) * (1 - 1 / x) ^ 2 * yi * (P.r1 * y 1 / wzVal P y) := by rw [h1]; ring
    have hstep := mul_le_mul_of_nonneg_left hr1I_le_pI
      (show 0 ≤ 1 / 2 * (P.r2 * e 2) * (1 - 1 / x) ^ 2 * yi by have := he.2 2; positivity)
    linarith
  rcases le_or_gt (y 1) (e 1) with hI_le | hI_gt
  · -- Subcase 2a: I ≤ I*
    have hyi1 : yi ≤ 1 := (div_le_one (he.2 1)).mpr hI_le
    have hpiece2_ub :
        P.r2 * (1 - 1 / x) * (P.r1 * y 1 / wzVal P y) * (y 2 - e 2) -
          P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 ≤
        pI * eqA P e * nF := by
      have h23 := negF_ge_two_thirds ht1
      rw [ht3] at h23
      have h1 : 1 / 2 * (P.r2 * e 2) * (1 - 1 / x) ^ 2 * yi * pI ≤
          1 / 2 * eqA P e * (1 - 1 / x) ^ 2 * pI := by
        have ha : (P.r2 * e 2) * yi ≤ eqA P e := by
          calc P.r2 * e 2 * yi ≤ P.r2 * e 2 * 1 := mul_le_mul_of_nonneg_left hyi1 (by have := he.2 2; positivity)
            _ ≤ eqA P e := by linarith
        have := mul_le_mul_of_nonneg_right ha (show 0 ≤ 1 / 2 * (1 - 1 / x) ^ 2 * pI by positivity)
        linarith
      have h2 : 1 / 2 * (1 - 1 / x) ^ 2 ≤ nF := by
        dsimp only [nF]; linarith [sq_nonneg (1 - 1 / x)]
      have h3 := mul_le_mul_of_nonneg_right h2 (show 0 ≤ eqA P e * pI by positivity)
      linarith
    have hpiece1_plus_ub :
        P.r2 * e 2 * wR * ((z - 1) * (x - z) / (x * z)) +
          1 / 2 * (P.r2 * e 2) * pR * (1 - 1 / z) ^ 2 ≤ pR * eqA P e * nF := by
      have hq2p := negF_ge_q2_piece1_plus ht1 hz1
      rw [ht3] at hq2p
      rcases le_or_gt z x with hzx | hxz
      · have hterm_nn : 0 ≤ (z - 1) * (x - z) / (x * z) := by
          have : 0 ≤ z - 1 := by linarith
          have : 0 ≤ x - z := by linarith
          positivity
        have h1 : P.r2 * e 2 * wR * ((z - 1) * (x - z) / (x * z)) ≤
            eqA P e * pR * ((z - 1) * (x - z) / (x * z)) :=
          mul_le_mul_of_nonneg_right hCwR_le_ApR hterm_nn
        have h2 : 1 / 2 * (P.r2 * e 2) * pR * (1 - 1 / z) ^ 2 ≤
            eqA P e * pR * ((1 - 1 / z) ^ 2 / 2) := by
          have := mul_le_mul_of_nonneg_right hCA (show 0 ≤ pR * ((1 - 1 / z) ^ 2 / 2) by positivity)
          linarith
        have h3 := mul_le_mul_of_nonneg_left hq2p (show 0 ≤ eqA P e * pR by positivity)
        dsimp only [nF]; linarith
      · have hterm_np : (z - 1) * (x - z) / (x * z) ≤ 0 := by
          have : 0 ≤ z - 1 := by linarith
          have : x - z ≤ 0 := by linarith
          exact div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos ‹_› ‹_›) (by positivity)
        have h1 : P.r2 * e 2 * wR * ((z - 1) * (x - z) / (x * z)) ≤
            P.r2 * e 2 * pR * ((z - 1) * (x - z) / (x * z)) := by
          have hmul_le : P.r2 * e 2 * pR ≤ P.r2 * e 2 * wR :=
            mul_le_mul_of_nonneg_left hpR_le_wR (mul_nonneg hr2.le (he.2 2).le)
          exact mul_le_mul_of_nonpos_right hmul_le hterm_np
        have h2 : P.r2 * e 2 * pR * ((z - 1) * (x - z) / (x * z) + (1 - 1 / z) ^ 2 / 2) ≤
            P.r2 * e 2 * pR * nF := by
          dsimp only [nF]
          exact mul_le_mul_of_nonneg_left hq2p (by have := he.2 2; positivity)
        have h3 : P.r2 * e 2 * pR * nF ≤ pR * eqA P e * nF := by
          have := mul_le_mul_of_nonneg_right hCA (mul_nonneg hpR.le hnF)
          linarith
        linarith
    constructor
    · intro hdp
      have hquad := hquad_pos_lb hdp
      have hphi_diss :
          P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
            (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) -
          P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y ≤
          pS * eqA P e * nF + 1 / 2 * (P.r2 * e 2) * pR * (1 - 1 / z) ^ 2 := by
        rcases le_or_gt (hostPop y) (hostPop e) with hNle | hNgt
        · have hm : max 0 (1 - hostPop e / hostPop y) = 0 := by
            apply max_eq_left
            have : 1 ≤ hostPop e / hostPop y := (one_le_div hNh).mpr hNle
            linarith
          rw [hm, zero_pow (by norm_num), mul_zero, zero_mul]
          have h1 : 0 ≤ P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
          have h2 : 0 ≤ pS * eqA P e * nF + 1 / 2 * (P.r2 * e 2) * pR * (1 - 1 / z) ^ 2 := by
            have := he.2 2; positivity
          linarith
        · have hq_nn : 0 ≤ 1 - hostPop e / hostPop y := by
            have : hostPop e / hostPop y ≤ 1 := (div_le_one hNh).mpr hNgt.le
            linarith
          rw [max_eq_right hq_nn]
          have h1 : P.r1 / (2 * P.delt) * (1 - hostPop e / hostPop y) ^ 2 *
              (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤
              1 / 2 * eqB P e * (1 - hostPop e / hostPop y) ^ 2 := by
            have hneg : -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) ≤ P.delt * (e 1 - y 1) := by
              have : 0 ≤ P.muh * (hostPop y - hostPop e) := mul_nonneg hmh.le (by linarith)
              linarith
            have ha := mul_le_mul_of_nonneg_left hneg
              (show 0 ≤ P.r1 / (2 * P.delt) * (1 - hostPop e / hostPop y) ^ 2 by positivity)
            have hrew : P.r1 / (2 * P.delt) * (1 - hostPop e / hostPop y) ^ 2 * (P.delt * (e 1 - y 1)) =
                1 / 2 * (P.r1 * (e 1 - y 1)) * (1 - hostPop e / hostPop y) ^ 2 := by
              field_simp [hdp.ne'] <;> ring
            have hI_ub : P.r1 * (e 1 - y 1) ≤ eqB P e := by
              unfold eqB; have : 0 < P.r1 * y 1 := mul_pos hr1 (hy 1); linarith
            have hb := mul_le_mul_of_nonneg_right hI_ub
              (show 0 ≤ 1 / 2 * (1 - hostPop e / hostPop y) ^ 2 by positivity)
            linarith
          -- Cauchy-Schwarz: (1 - Nhs/Nh)^2 ≤ pS*(1 - 1/x)^2 + pR*(1 - 1/z)^2
          have hcs : (1 - hostPop e / hostPop y) ^ 2 ≤
              pS * (1 - 1 / x) ^ 2 + pR * (1 - 1 / z) ^ 2 := by
            have hle : 1 - hostPop e / hostPop y ≤ pS * (1 - 1 / x) + pR * (1 - 1 / z) := by
              have hid : pS * (1 - 1 / x) + pR * (1 - 1 / z) - (1 - hostPop e / hostPop y) =
                  (e 1 - y 1) / hostPop y := by
                dsimp only [pS, pR, x, z]
                field_simp [hNh.ne', (he.2 0).ne', (he.2 2).ne', (hy 0).ne', (hy 2).ne']
                unfold hostPop; ring
              have : 0 ≤ (e 1 - y 1) / hostPop y := div_nonneg (by linarith) hNh.le
              linarith
            have hsq1 : (1 - hostPop e / hostPop y) ^ 2 ≤ (pS * (1 - 1 / x) + pR * (1 - 1 / z)) ^ 2 := by
              nlinarith only [hq_nn, hle]
            have hsq2 : (pS * (1 - 1 / x) + pR * (1 - 1 / z)) ^ 2 ≤
                (pS + pR) * (pS * (1 - 1 / x) ^ 2 + pR * (1 - 1 / z) ^ 2) := by
              have : (pS + pR) * (pS * (1 - 1 / x) ^ 2 + pR * (1 - 1 / z) ^ 2) -
                  (pS * (1 - 1 / x) + pR * (1 - 1 / z)) ^ 2 =
                  pS * pR * ((1 - 1 / x) - (1 - 1 / z)) ^ 2 := by ring
              have : 0 ≤ pS * pR * ((1 - 1 / x) - (1 - 1 / z)) ^ 2 := by positivity
              linarith
            have hsum_le1 : pS + pR ≤ 1 := by linarith
            have hsq3 := mul_le_of_le_one_left
              (show 0 ≤ pS * (1 - 1 / x) ^ 2 + pR * (1 - 1 / z) ^ 2 by positivity) hsum_le1
            linarith
          have hpS_bound : 1 / 2 * eqB P e * pS * (1 - 1 / x) ^ 2 ≤ pS * eqA P e * nF := by
            have h23 := negF_ge_two_thirds ht1
            rw [ht3] at h23
            have h2 : 1 / 2 * (1 - 1 / x) ^ 2 ≤ nF := by dsimp only [nF]; linarith [sq_nonneg (1 - 1 / x)]
            calc 1 / 2 * eqB P e * pS * (1 - 1 / x) ^ 2
                ≤ 1 / 2 * eqA P e * pS * (1 - 1 / x) ^ 2 := by
                  have := mul_le_mul_of_nonneg_right hBA (show 0 ≤ 1 / 2 * pS * (1 - 1 / x) ^ 2 by positivity)
                  linarith
              _ = eqA P e * pS * (1 / 2 * (1 - 1 / x) ^ 2) := by ring
              _ ≤ eqA P e * pS * nF := mul_le_mul_of_nonneg_left h2 (by positivity)
              _ = pS * eqA P e * nF := by ring
          have hmh_bound : 1 / 2 * (P.muh * e 2) * pR * (1 - 1 / z) ^ 2 ≤
              P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y ∨
              1 / 2 * (P.muh * e 2) * (1 - hostPop e / hostPop y) ^ 2 ≤
              P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by
            rcases le_or_gt P.delt P.r1 with hdr | hrd
            · right
              have hZ_lo : P.r1 * (hostPop y - hostPop e) ≤ wzVal P y - wzVal P e := by
                have hid : wzVal P y - wzVal P e = P.r1 * (hostPop y - hostPop e) + P.delt * (y 2 - e 2) := by
                  unfold wzVal; ring
                have : 0 ≤ P.delt * (y 2 - e 2) := mul_nonneg hdp.le (by linarith)
                linarith
              have hWZ_hi : wzVal P y ≤ 2 * P.r1 * hostPop y := by
                have h1 : P.delt * y 2 ≤ P.r1 * y 2 := mul_le_mul_of_nonneg_right hdr (hy 2).le
                have h2 : P.r1 * y 2 ≤ P.r1 * hostPop y :=
                  mul_le_mul_of_nonneg_left (by unfold hostPop; have := hy 0; have := hy 1; linarith) hr1.le
                unfold wzVal; linarith
              have he2_lt : e 2 ≤ hostPop y := by
                unfold hostPop; have := hy 0; have := hy 1; linarith
              have hZ2 : (P.r1 * (hostPop y - hostPop e)) ^ 2 ≤ (wzVal P y - wzVal P e) ^ 2 := by
                have : 0 ≤ P.r1 * (hostPop y - hostPop e) := mul_nonneg hr1.le (by linarith)
                nlinarith only [this, hZ_lo]
              have hfrac2 : e 2 / (2 * (hostPop y) ^ 2) ≤ P.r1 ^ 2 / (P.delt * wzVal P y) := by
                rw [div_le_div_iff₀ (by positivity) (mul_pos hdp hwz)]
                calc e 2 * (P.delt * wzVal P y)
                    ≤ hostPop y * (P.r1 * (2 * P.r1 * hostPop y)) :=
                      mul_le_mul he2_lt (mul_le_mul hdr hWZ_hi hwz.le hr1.le) (mul_pos hdp hwz).le hNh.le
                  _ = P.r1 ^ 2 * (2 * (hostPop y) ^ 2) := by ring
              have hstep : e 2 / (2 * (hostPop y) ^ 2) * (hostPop y - hostPop e) ^ 2 ≤
                  (wzVal P y - wzVal P e) ^ 2 / (P.delt * wzVal P y) := by
                calc e 2 / (2 * (hostPop y) ^ 2) * (hostPop y - hostPop e) ^ 2
                    ≤ P.r1 ^ 2 / (P.delt * wzVal P y) * (hostPop y - hostPop e) ^ 2 :=
                      mul_le_mul_of_nonneg_right hfrac2 (sq_nonneg _)
                  _ = (P.r1 * (hostPop y - hostPop e)) ^ 2 / (P.delt * wzVal P y) := by ring
                  _ ≤ (wzVal P y - wzVal P e) ^ 2 / (P.delt * wzVal P y) :=
                      div_le_div_of_nonneg_right hZ2 (mul_pos hdp hwz).le
              have hl : 1 / 2 * (P.muh * e 2) * (1 - hostPop e / hostPop y) ^ 2 =
                  P.muh * (e 2 / (2 * (hostPop y) ^ 2) * (hostPop y - hostPop e) ^ 2) := by
                field_simp [hNh.ne'] <;> ring
              have hr : P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y =
                  P.muh * ((wzVal P y - wzVal P e) ^ 2 / (P.delt * wzVal P y)) := by
                field_simp [hdp.ne', hwz.ne']
              rw [hl, hr]; exact mul_le_mul_of_nonneg_left hstep hmh.le
            · left
              have hZ_lo : P.delt * (y 2 - e 2) ≤ wzVal P y - wzVal P e := by
                have hid : wzVal P y - wzVal P e = P.r1 * (hostPop y - hostPop e) + P.delt * (y 2 - e 2) := by
                  unfold wzVal; ring
                have : 0 ≤ P.r1 * (hostPop y - hostPop e) := mul_nonneg hr1.le (by linarith)
                linarith
              have hWZ_hi : wzVal P y ≤ 2 * P.delt * hostPop y := by
                have h1 : P.r1 * hostPop y ≤ P.delt * hostPop y := mul_le_mul_of_nonneg_right hrd.le hNh.le
                have h2 : P.delt * y 2 ≤ P.delt * hostPop y :=
                  mul_le_mul_of_nonneg_left (by unfold hostPop; have := hy 0; have := hy 1; linarith) hdp.le
                unfold wzVal; linarith
              have hZ2 : (P.delt * (y 2 - e 2)) ^ 2 ≤ (wzVal P y - wzVal P e) ^ 2 := by
                have : 0 ≤ P.delt * (y 2 - e 2) := mul_nonneg hdp.le (by linarith)
                nlinarith only [this, hZ_lo]
              have hl : 1 / 2 * (P.muh * e 2) * pR * (1 - 1 / z) ^ 2 =
                  P.muh * (e 2 / y 2) * ((y 2 - e 2) ^ 2 / (2 * hostPop y)) := by
                dsimp only [pR, z]; field_simp [hNh.ne', (hy 2).ne', (he.2 2).ne'] <;> ring
              have he2y2 : e 2 / y 2 ≤ 1 := (div_le_one (hy 2)).mpr hR
              have hstep1 : 1 / 2 * (P.muh * e 2) * pR * (1 - 1 / z) ^ 2 ≤
                  P.muh * ((y 2 - e 2) ^ 2 / (2 * hostPop y)) := by
                rw [hl]
                have : P.muh * (e 2 / y 2) ≤ P.muh := mul_le_of_le_one_right hmh.le he2y2
                exact mul_le_mul_of_nonneg_right this (by positivity)
              have hstep2 : (y 2 - e 2) ^ 2 / (2 * hostPop y) ≤
                  (wzVal P y - wzVal P e) ^ 2 / (P.delt * wzVal P y) := by
                calc (y 2 - e 2) ^ 2 / (2 * hostPop y)
                    = (P.delt * (y 2 - e 2)) ^ 2 / (P.delt * (2 * P.delt * hostPop y)) := by
                      field_simp [hdp.ne', hNh.ne'] <;> ring
                  _ ≤ (P.delt * (y 2 - e 2)) ^ 2 / (P.delt * wzVal P y) :=
                      div_le_div_of_nonneg_left (sq_nonneg _) (mul_pos hdp hwz)
                        (mul_le_mul_of_nonneg_left hWZ_hi hdp.le)
                  _ ≤ (wzVal P y - wzVal P e) ^ 2 / (P.delt * wzVal P y) :=
                      div_le_div_of_nonneg_right hZ2 (mul_pos hdp hwz).le
              have hr : P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y =
                  P.muh * ((wzVal P y - wzVal P e) ^ 2 / (P.delt * wzVal P y)) := by
                field_simp [hdp.ne', hwz.ne']
              rw [hr]; exact le_trans hstep1 (mul_le_mul_of_nonneg_left hstep2 hmh.le)
          rcases hmh_bound with hm_left | hm_right
          · have hsplitB : 1 / 2 * eqB P e * (1 - hostPop e / hostPop y) ^ 2 ≤
                1 / 2 * eqB P e * pS * (1 - 1 / x) ^ 2 +
                1 / 2 * (P.r2 * e 2) * pR * (1 - 1 / z) ^ 2 +
                1 / 2 * (P.muh * e 2) * pR * (1 - 1 / z) ^ 2 := by
              have hmul := mul_le_mul_of_nonneg_left hcs (show 0 ≤ 1 / 2 * eqB P e by positivity)
              have hr : 1 / 2 * eqB P e * (pS * (1 - 1 / x) ^ 2 + pR * (1 - 1 / z) ^ 2) =
                  1 / 2 * eqB P e * pS * (1 - 1 / x) ^ 2 +
                  1 / 2 * (P.r2 * e 2) * pR * (1 - 1 / z) ^ 2 +
                  1 / 2 * (P.muh * e 2) * pR * (1 - 1 / z) ^ 2 := by
                rw [hB_eq]; ring
              linarith
            linarith
          · have hCcs := mul_le_mul_of_nonneg_left hcs (show 0 ≤ 1 / 2 * (P.r2 * e 2) by have := he.2 2; positivity)
            have hpS_C : 1 / 2 * (P.r2 * e 2) * pS * (1 - 1 / x) ^ 2 ≤ pS * eqA P e * nF := by
              have := mul_le_mul_of_nonneg_right hCB (show 0 ≤ 1 / 2 * pS * (1 - 1 / x) ^ 2 by positivity)
              linarith
            have hBsplit : 1 / 2 * eqB P e * (1 - hostPop e / hostPop y) ^ 2 =
                1 / 2 * (P.r2 * e 2) * (1 - hostPop e / hostPop y) ^ 2 +
                1 / 2 * (P.muh * e 2) * (1 - hostPop e / hostPop y) ^ 2 := by
              rw [hB_eq]; ring
            linarith
      unfold corePos
      rw [hpsi, zero_pow (by norm_num : 4 ≠ 0), zero_div, mul_zero, zero_mul, zero_mul, sub_zero]
      have hsum_A : pS * eqA P e * nF + pI * eqA P e * nF + pR * eqA P e * nF = eqA P e * nF := by
        calc pS * eqA P e * nF + pI * eqA P e * nF + pR * eqA P e * nF
            = (pS + pI + pR) * eqA P e * nF := by ring
          _ = eqA P e * nF := by rw [hpSum]; ring
      have hF_eq : eqA P e * (4 - 1 / (y 0 / e 0) - 3 * t) = -(eqA P e * nF) := by
        dsimp only [nF, x]; ring
      rw [hF_eq]
      linarith only [hsum_A, hsplit_cross, hpiece1_plus_ub, hpiece2_ub, hquad, hphi_diss]
    · intro hd0
      have hquad := hquad_zero_lb hd0
      have hsq1 : 0 ≤ (wzVal P y - wzVal P e - P.r2 / 2 * (y 2 - e 2)) ^ 2 / wzVal P y := by positivity
      have hsq2 : 0 ≤ 3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
      have hpS_nn : 0 ≤ pS * eqA P e * nF := by positivity
      have hC_nn : 0 ≤ 1 / 2 * (P.r2 * e 2) * pR * (1 - 1 / z) ^ 2 := by have := he.2 2; positivity
      have hsum_A : pS * eqA P e * nF + pI * eqA P e * nF + pR * eqA P e * nF = eqA P e * nF := by
        calc pS * eqA P e * nF + pI * eqA P e * nF + pR * eqA P e * nF
            = (pS + pI + pR) * eqA P e * nF := by ring
          _ = eqA P e * nF := by rw [hpSum]; ring
      have hF_eq : eqA P e * (4 - 1 / (y 0 / e 0) - 3 * t) = -(eqA P e * nF) := by
        dsimp only [nF, x]; ring
      have hR_split : P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 =
          P.r2 * (0 + P.r1) / wzVal P y * (y 2 - e 2) ^ 2 +
          P.r2 * (3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 := by ring
      unfold coreZero
      rw [hpsi, zero_pow (by norm_num : 4 ≠ 0), zero_div, mul_zero, zero_mul, zero_mul, sub_zero, hF_eq]
      rw [hd0] at hsplit_cross
      linarith only [hsum_A, hpS_nn, hC_nn, hsq1, hsq2, hsplit_cross, hpiece1_plus_ub, hpiece2_ub, hquad, hR_split]
  · -- Subcase 2b: I > I*
    have hyi_gt1 : 1 < yi := (one_lt_div (he.2 1)).mpr hI_gt
    have hNgt : hostPop e < hostPop y := by unfold hostPop; linarith
    have hpiece1_ub : P.r2 * e 2 * wR * ((z - 1) * (x - z) / (x * z)) ≤ 3 / 8 * pR * eqA P e * nF := by
      rcases le_or_gt z x with hzx | hxz
      · have h83 := negF_ge_eight_thirds ht1 hz1
        rw [ht3] at h83
        have hterm_nn : 0 ≤ (z - 1) * (x - z) / (x * z) := by
          have : 0 ≤ z - 1 := by linarith
          have : 0 ≤ x - z := by linarith
          positivity
        calc P.r2 * e 2 * wR * ((z - 1) * (x - z) / (x * z))
            ≤ eqA P e * pR * ((z - 1) * (x - z) / (x * z)) :=
              mul_le_mul_of_nonneg_right hCwR_le_ApR hterm_nn
          _ ≤ eqA P e * pR * (3 / 8 * nF) := by
              dsimp only [nF]; exact mul_le_mul_of_nonneg_left h83 (by positivity)
          _ = 3 / 8 * pR * eqA P e * nF := by ring
      · have hterm_np : (z - 1) * (x - z) / (x * z) ≤ 0 := by
          have : 0 ≤ z - 1 := by linarith
          have : x - z ≤ 0 := by linarith
          exact div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos ‹_› ‹_›) (by positivity)
        have hlhs : P.r2 * e 2 * wR * ((z - 1) * (x - z) / (x * z)) ≤ 0 :=
          mul_nonpos_of_nonneg_of_nonpos (by dsimp only [wR]; have := he.2 2; have := hy 2; positivity) hterm_np
        have hrhs : 0 ≤ 3 / 8 * pR * eqA P e * nF := by positivity
        linarith
    have hpiece2_b1 :
        P.r2 * (1 - 1 / x) * (P.r1 * y 1 / wzVal P y) * (y 2 - e 2) -
          P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 ≤
        eqB P e * (1 / 2 * (1 - 1 / x) ^ 2 * yi * pI) := by
      have := mul_le_mul_of_nonneg_right hCB (show 0 ≤ 1 / 2 * (1 - 1 / x) ^ 2 * yi * pI by positivity)
      linarith
    have hpiece2_b2 :
        P.r2 * (1 - 1 / x) * (P.r1 * y 1 / wzVal P y) * (y 2 - e 2) -
          P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 ≤
        eqB P e * ((1 - 1 / x) * (z - 1) * pI) := by
      have hsq : 0 ≤ P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 := by positivity
      have hu0 : 0 ≤ 1 - 1 / x := by
        have : 1 / x ≤ 1 := div_le_one_of_le₀ hx1 hx0.le; linarith
      have h1 : P.r2 * (1 - 1 / x) * (P.r1 * y 1 / wzVal P y) * (y 2 - e 2) ≤
          P.r2 * (1 - 1 / x) * pI * (y 2 - e 2) := by
        have hstep := mul_le_mul_of_nonneg_left hr1I_le_pI (mul_nonneg hr2.le hu0)
        exact mul_le_mul_of_nonneg_right hstep (by linarith)
      have hrew : P.r2 * (1 - 1 / x) * pI * (y 2 - e 2) =
          (P.r2 * e 2) * ((1 - 1 / x) * (z - 1) * pI) := by
        dsimp only [z]; field_simp [(he.2 2).ne'] <;> ring
      have h2 := mul_le_mul_of_nonneg_right hCB
        (show 0 ≤ (1 - 1 / x) * (z - 1) * pI by
          have : 0 ≤ z - 1 := by linarith
          positivity)
      linarith
    have hpiece2_min :
        P.r2 * (1 - 1 / x) * (P.r1 * y 1 / wzVal P y) * (y 2 - e 2) -
          P.r2 * (P.r2 + P.muh) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 ≤
        eqB P e * min (1 / 2 * (1 - 1 / x) ^ 2 * yi * pI) ((1 - 1 / x) * (z - 1) * pI) := by
      rw [mul_min_of_nonneg _ _ hB.le]
      exact le_min hpiece2_b1 hpiece2_b2
    set q : ℝ := 1 - hostPop e / hostPop y
    set qlo : ℝ := (1 - 1 / x) - pI * max 0 (1 / yi - 1 / x) - pR * max 0 (1 / z - 1 / x)
    have hq_ge : qlo ≤ q := by
      have hid : q = (1 - 1 / x) - pI * (1 / yi - 1 / x) - pR * (1 / z - 1 / x) := by
        dsimp only [q, pI, pR, x, yi, z]
        field_simp [hNh.ne', (hy 0).ne', (hy 1).ne', (hy 2).ne', (he.2 0).ne', (he.2 1).ne', (he.2 2).ne']
        unfold hostPop; ring
      have h1 : pI * (1 / yi - 1 / x) ≤ pI * max 0 (1 / yi - 1 / x) :=
        mul_le_mul_of_nonneg_left (le_max_right _ _) hpI.le
      have h2 : pR * (1 / z - 1 / x) ≤ pR * max 0 (1 / z - 1 / x) :=
        mul_le_mul_of_nonneg_left (le_max_right _ _) hpR.le
      dsimp only [qlo]; linarith
    have hqlo_nn : 0 ≤ qlo := by
      have hu0 : 0 ≤ 1 - 1 / x := by
        have : 1 / x ≤ 1 := div_le_one_of_le₀ hx1 hx0.le; linarith
      have ha : max 0 (1 / yi - 1 / x) ≤ 1 - 1 / x := max_le hu0 (by
        have : 1 / yi ≤ 1 := div_le_one_of_le₀ hyi_gt1.le hyi0.le; linarith)
      have hb : max 0 (1 / z - 1 / x) ≤ 1 - 1 / x := max_le hu0 (by
        have : 1 / z ≤ 1 := div_le_one_of_le₀ hz1 hz0.le; linarith)
      have hp1 : pI + pR ≤ 1 := by linarith
      have h1 : pI * max 0 (1 / yi - 1 / x) + pR * max 0 (1 / z - 1 / x) ≤ (pI + pR) * (1 - 1 / x) := by
        have := mul_le_mul_of_nonneg_left ha hpI.le
        have := mul_le_mul_of_nonneg_left hb hpR.le
        linarith
      have h2 : (pI + pR) * (1 - 1 / x) ≤ 1 - 1 / x := mul_le_of_le_one_left hu0 hp1
      dsimp only [qlo]; linarith
    have hq_sq : qlo ^ 2 ≤ q ^ 2 := by nlinarith only [hqlo_nn, hq_ge]
    have htx : t ^ 3 = x := ht3
    have hcore : min (1 / 2 * (1 - 1 / x) ^ 2 * yi * pI) ((1 - 1 / x) * (z - 1) * pI) ≤
        (1 - 3 / 8 * pR) * nF + 1 / 2 * (yi - 1) * qlo ^ 2 := by
      have h := q2_core_ineq ht1 hyi_gt1 hz1 hpI.le hpR.le (by linarith)
      rw [htx] at h
      exact h
    have hcore_B : eqB P e * min (1 / 2 * (1 - 1 / x) ^ 2 * yi * pI) ((1 - 1 / x) * (z - 1) * pI) ≤
        (1 - 3 / 8 * pR) * eqA P e * nF + 1 / 2 * eqB P e * (yi - 1) * q ^ 2 := by
      have hmul := mul_le_mul_of_nonneg_left hcore hB.le
      have h1 : eqB P e * ((1 - 3 / 8 * pR) * nF) ≤ eqA P e * ((1 - 3 / 8 * pR) * nF) := by
        have hpR1 : pR ≤ 1 := by linarith
        have h138 : 0 ≤ 1 - 3 / 8 * pR := by linarith
        exact mul_le_mul_of_nonneg_right hBA (mul_nonneg h138 hnF)
      have h2 : eqB P e * (1 / 2 * (yi - 1) * qlo ^ 2) ≤ 1 / 2 * eqB P e * (yi - 1) * q ^ 2 := by
        have hposB : 0 ≤ 1 / 2 * eqB P e * (yi - 1) :=
          mul_nonneg (mul_nonneg (by norm_num) hB.le) (by linarith)
        have hsq := mul_le_mul_of_nonneg_left hq_sq hposB
        have hl : eqB P e * (1 / 2 * (yi - 1) * qlo ^ 2) = 1 / 2 * eqB P e * (yi - 1) * qlo ^ 2 := by ring
        linarith only [hsq, hl]
      have hdist_B : eqB P e * ((1 - 3 / 8 * pR) * nF + 1 / 2 * (yi - 1) * qlo ^ 2) =
          eqB P e * ((1 - 3 / 8 * pR) * nF) + eqB P e * (1 / 2 * (yi - 1) * qlo ^ 2) := by ring
      have hrewA : eqA P e * ((1 - 3 / 8 * pR) * nF) = (1 - 3 / 8 * pR) * eqA P e * nF := by ring
      linarith only [hmul, h1, h2, hdist_B, hrewA]
    have hF_eq : eqA P e * (4 - 1 / (y 0 / e 0) - 3 * t) = -(eqA P e * nF) := by
      dsimp only [nF, x]; ring
    have hcomb_nF : 3 / 8 * pR * eqA P e * nF + (1 - 3 / 8 * pR) * eqA P e * nF = eqA P e * nF := by ring
    constructor
    · intro hdp
      have hquad := hquad_pos_lb hdp
      have hZ_nn : 0 ≤ P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
      have hphi_lb : P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
          (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤
          -(1 / 2 * eqB P e * (yi - 1) * q ^ 2) := by
        have hq_pos : 0 ≤ q := le_trans hqlo_nn hq_ge
        rw [show max 0 (1 - hostPop e / hostPop y) = q from max_eq_right hq_pos]
        have hneg : -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) ≤ -P.delt * (y 1 - e 1) := by
          have : 0 ≤ P.muh * (hostPop y - hostPop e) := mul_nonneg hmh.le (by linarith)
          linarith
        have ha := mul_le_mul_of_nonneg_left hneg (show 0 ≤ P.r1 / (2 * P.delt) * q ^ 2 by positivity)
        have hrew : P.r1 / (2 * P.delt) * q ^ 2 * (-P.delt * (y 1 - e 1)) =
            -(1 / 2 * eqB P e * (yi - 1) * q ^ 2) := by
          dsimp only [yi]; unfold eqB; field_simp [hdp.ne', (he.2 1).ne'] <;> ring
        linarith
      unfold corePos
      rw [hpsi, zero_pow (by norm_num : 4 ≠ 0), zero_div, mul_zero, zero_mul, zero_mul, sub_zero, hF_eq]
      linarith only [hsplit_cross, hpiece1_ub, hpiece2_min, hcore_B, hcomb_nF, hquad, hZ_nn, hphi_lb]
    · intro hd0
      have hquad := hquad_zero_lb hd0
      have hsq1 : 0 ≤ (wzVal P y - wzVal P e - P.r2 / 2 * (y 2 - e 2)) ^ 2 / wzVal P y := by positivity
      have hZ_lb : 1 / 2 * eqB P e * (yi - 1) * q ^ 2 ≤
          3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by
        have hrew : 3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y = 3 * P.r1 * hostPop y * q ^ 2 := by
          dsimp only [q]; unfold wzVal; rw [hd0]; field_simp [hr1.ne', hNh.ne'] <;> ring
        have hrew2 : 1 / 2 * eqB P e * (yi - 1) * q ^ 2 = 1 / 2 * P.r1 * (y 1 - e 1) * q ^ 2 := by
          dsimp only [yi]; unfold eqB; field_simp [(he.2 1).ne'] <;> ring
        rw [hrew, hrew2]
        have hIN : y 1 - e 1 ≤ hostPop y := by
          unfold hostPop; have := hy 0; have := hy 2; have := he.2 1; linarith
        have h1 : 1 / 2 * P.r1 * (y 1 - e 1) ≤ 3 * P.r1 * hostPop y := by
          nlinarith only [hr1, hIN, hNh]
        exact mul_le_mul_of_nonneg_right h1 (sq_nonneg q)
      have hR_split : P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 =
          P.r2 * (0 + P.r1) / wzVal P y * (y 2 - e 2) ^ 2 +
          P.r2 * (3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 := by ring
      unfold coreZero
      rw [hpsi, zero_pow (by norm_num : 4 ≠ 0), zero_div, mul_zero, zero_mul, zero_mul, sub_zero, hF_eq]
      rw [hd0] at hsplit_cross
      linarith only [hsplit_cross, hpiece1_ub, hpiece2_min, hcore_B, hcomb_nF, hquad, hsq1, hZ_lb, hR_split]

set_option maxHeartbeats 600000 in
private lemma core_Q3 {P : Params} {e y : State} {t : ℝ}
    (hP : P.Legal) (he : EndemicEq P e) (hy : InInterior y)
    (ht0 : 0 < t) (ht3 : t ^ 3 = y 0 / e 0) (hS : y 0 ≤ e 0) (hR : y 2 ≤ e 2) :
    (0 < P.delt → corePos P e y t ≤ 0) ∧ (P.delt = 0 → coreZero P e y t ≤ 0) := by
  have ⟨_, _, _, _, hmh, _, hd, hr1, hr2⟩ := hP
  obtain ⟨_, _, hB_eq, _, _, hWZs_eq⟩ := endemic_eqs hP he
  have hA := eqA_pos hP he.2
  have hB := eqB_pos hP he.2
  have hrho := eqRho_pos hP
  have hwz := wzVal_pos hP hy
  have hwze := wzVal_pos hP he.2
  have hNh := hostPop_pos hy
  have hNhe := hostPop_pos he.2
  set x : ℝ := y 0 / e 0
  set yi : ℝ := y 1 / e 1
  set z : ℝ := y 2 / e 2
  have hx0 : 0 < x := div_pos (hy 0) (he.2 0)
  have hx1 : x ≤ 1 := (div_le_one (he.2 0)).mpr hS
  have hz0 : 0 < z := div_pos (hy 2) (he.2 2)
  have hz1 : z ≤ 1 := (div_le_one (he.2 2)).mpr hR
  have ht1 : t ≤ 1 := by
    by_contra hgt; push_neg at hgt
    have : 1 < t ^ 3 := one_lt_pow₀ hgt (by norm_num)
    linarith
  obtain ⟨s, hs0, hs4⟩ := exists_pos_fourth_root hz0
  have hs1 : s ≤ 1 := by
    by_contra hgt; push_neg at hgt
    have : 1 < s ^ 4 := one_lt_pow₀ hgt (by norm_num)
    linarith
  set C : ℝ := P.r2 * e 2
  have hC0 : 0 < C := mul_pos hr2 (he.2 2)
  have hCA : C ≤ eqA P e := by
    have hCB : C ≤ eqB P e := by dsimp only [C]; rw [hB_eq]; have := he.2 2; nlinarith only [hmh, ‹0 < e 2›]
    have hBA : eqB P e ≤ eqA P e := by unfold eqA eqB; have := he.2 1; nlinarith only [hmh, hd, ‹0 < e 1›]
    linarith
  set k : ℝ := eqRho P * e 2 / (P.r1 * e 0)
  set X : ℝ := wzVal P y / (P.r1 * e 0)
  set r : ℝ := wzVal P y / wzVal P e
  set u0 : ℝ := y 1 / e 0
  set v0 : ℝ := (P.r1 + P.delt) * y 2 / (P.r1 * e 0)
  set alpha : ℝ := k / (1 + k)
  set th : ℝ := 1 - s ^ 4
  have hk0 : 0 < k := by dsimp only [k]; have := he.2 0; have := he.2 2; positivity
  have hX0 : 0 < X := by dsimp only [X]; have := he.2 0; positivity
  have hr0 : 0 < r := div_pos hwz hwze
  have hu0 : 0 < u0 := div_pos (hy 1) (he.2 0)
  have hth0 : 0 ≤ th := by dsimp only [th]; linarith
  have halpha0 : 0 < alpha := by dsimp only [alpha]; positivity
  have h1alpha0 : 0 < 1 - alpha := by
    have : 1 - alpha = 1 / (1 + k) := by dsimp only [alpha]; field_simp [(show 1 + k ≠ 0 by linarith)]; ring
    rw [this]; positivity
  have h1k_eq : wzVal P e = P.r1 * e 0 * (1 + k) := by
    dsimp only [k]; rw [hWZs_eq]; field_simp [hr1.ne', (he.2 0).ne'] <;> ring
  have hX_eq : X = r * (1 + k) := by
    dsimp only [X, r]; rw [h1k_eq]; field_simp [hr1.ne', (he.2 0).ne', (show 1 + k ≠ 0 by linarith)]
  have hX_decomp : X = x + u0 + v0 := by
    dsimp only [X, x, u0, v0]; field_simp [hr1.ne', (he.2 0).ne']; unfold wzVal hostPop; ring
  have hv0_le : v0 ≤ k * s ^ 4 := by
    dsimp only [v0, k]; rw [hs4]; dsimp only [z]
    have h1 : (P.r1 + P.delt) * y 2 ≤ eqRho P * y 2 := by
      unfold eqRho; have := hy 2; nlinarith only [hmh, hr2, ‹0 < y 2›]
    have h2 : eqRho P * e 2 / (P.r1 * e 0) * (y 2 / e 2) = eqRho P * y 2 / (P.r1 * e 0) := by
      field_simp [hr1.ne', (he.2 0).ne', (he.2 2).ne']
    rw [h2]; exact div_le_div_of_nonneg_right h1 (mul_pos hr1 (he.2 0)).le
  have hAF_cross :
      eqA P e * (4 - 1 / x - 3 * t) +
        P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) ≤
      C * (3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 - th * (1 - t ^ 3) / X) := by
    have hF : eqA P e * (4 - 1 / x - 3 * t) ≤ C * (4 - 1 / x - 3 * t) := by
      rw [← ht3]; exact mul_le_mul_of_nonpos_right hCA (F_nonpos ht0)
    have hcr : P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) =
        C * (th * (1 - t ^ 3) / t ^ 3 - th * (1 - t ^ 3) / X) := by
      dsimp only [C, th, X]; rw [hs4, ht3]; dsimp only [x, z]
      field_simp [(hy 0).ne', (he.2 0).ne', (he.2 2).ne', hwz.ne', hr1.ne']; ring
    have hsum : (4 - 1 / x - 3 * t) + (th * (1 - t ^ 3) / t ^ 3 - th * (1 - t ^ 3) / X) =
        3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 - th * (1 - t ^ 3) / X := by
      dsimp only [th]; rw [← ht3]; field_simp [ht0.ne']; ring
    have hdist : C * (4 - 1 / x - 3 * t) + C * (th * (1 - t ^ 3) / t ^ 3 - th * (1 - t ^ 3) / X) =
        C * ((4 - 1 / x - 3 * t) + (th * (1 - t ^ 3) / t ^ 3 - th * (1 - t ^ 3) / X)) := by ring
    rw [hsum] at hdist
    linarith
  have hpsi_ub :
      -(gammaVal P e * ((max 0 (e 2 - y 2)) ^ 4 / (e 2) ^ 4) * eqB P e * (yi - z)) ≤
      -(C * (3 * th ^ 4 * ((u0 - k * s ^ 4) / (1 + k)))) := by
    have hm : max 0 (e 2 - y 2) = e 2 - y 2 := max_eq_right (by linarith)
    rw [hm]
    have hratio : (e 2 - y 2) ^ 4 / (e 2) ^ 4 = th ^ 4 := by
      dsimp only [th]; rw [hs4]; dsimp only [z]; field_simp [(he.2 2).ne'] <;> ring
    have hgB : gammaVal P e * eqB P e = 3 * C * eqRho P * e 2 / wzVal P e := by
      dsimp only [C]; unfold gammaVal; field_simp [hB.ne', hwze.ne'] <;> ring
    have hI_ineq : P.r1 * e 0 * (u0 - k * s ^ 4) ≤ eqRho P * e 2 * (yi - z) := by
      have hl : P.r1 * e 0 * (u0 - k * s ^ 4) = P.r1 * y 1 - eqRho P * e 2 * z := by
        dsimp only [u0, k]; rw [hs4]; field_simp [hr1.ne', (he.2 0).ne'] <;> ring
      have hrho_ge : P.r2 + P.muh ≤ eqRho P := by unfold eqRho; linarith
      have hr1_le : P.r1 * y 1 ≤ eqRho P * e 2 * yi := by
        have h1 : P.r1 * y 1 = (P.r2 + P.muh) * e 2 * yi := by
          dsimp only [yi]; unfold eqB at hB_eq; field_simp [(he.2 1).ne']; nlinarith only [hB_eq, hy 1]
        rw [h1]
        have := mul_le_mul_of_nonneg_right hrho_ge (mul_nonneg (he.2 2).le (div_pos (hy 1) (he.2 1)).le)
        linarith
      linarith
    have hdiv : (u0 - k * s ^ 4) / (1 + k) ≤ eqRho P * e 2 * (yi - z) / wzVal P e := by
      rw [h1k_eq, div_le_div_iff₀ (by linarith) (by have := he.2 0; positivity)]
      have := mul_le_mul_of_nonneg_left hI_ineq (show 0 ≤ 1 + k by linarith)
      linarith
    have hmul := mul_le_mul_of_nonneg_left hdiv (show 0 ≤ 3 * C * th ^ 4 by positivity)
    rw [hratio, show gammaVal P e * th ^ 4 * eqB P e * (yi - z) =
        gammaVal P e * eqB P e * th ^ 4 * (yi - z) by ring, hgB]
    have hrew1 : 3 * C * th ^ 4 * ((u0 - k * s ^ 4) / (1 + k)) =
        C * (3 * th ^ 4 * ((u0 - k * s ^ 4) / (1 + k))) := by ring
    have hrew2 : 3 * C * th ^ 4 * (eqRho P * e 2 * (yi - z) / wzVal P e) =
        3 * C * eqRho P * e 2 / wzVal P e * th ^ 4 * (yi - z) := by ring
    linarith
  have hdiss := q_diss_bound_le hP he.2 hy hR
  set cU : ℝ := if r ≤ 1 then 3 / 4 else 1 / 2 + 1 / (4 * r)
  have hU_term : C * (cU * k * th ^ 2 / X) = cU * P.r2 * eqRho P / wzVal P y * (y 2 - e 2) ^ 2 := by
    dsimp only [C, k, X, th]; rw [hs4]; dsimp only [z]
    field_simp [hr1.ne', (he.2 0).ne', (he.2 2).ne', hwz.ne']; ring
  have h4s_le : 3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤ 3 + s ^ 4 - 4 * s := by
    have hid : (3 + s ^ 4 - 4 * s) - (3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3) =
        (t - s) ^ 2 * (3 * t ^ 2 + 2 * t * s + s ^ 2) / t ^ 3 := by
      field_simp [ht0.ne']; ring
    have hnn : 0 ≤ (t - s) ^ 2 * (3 * t ^ 2 + 2 * t * s + s ^ 2) / t ^ 3 := by positivity
    linarith
  have h1alpha : 1 - alpha = 1 / (1 + k) := by
    dsimp only [alpha]; field_simp [(show 1 + k ≠ 0 by linarith)]; ring
  have hX_inv : 1 / X = (1 - alpha) / r := by
    rw [hX_eq, h1alpha]; field_simp [hr0.ne', (show 1 + k ≠ 0 by linarith)]
  have hkX : k / X = alpha / r := by
    rw [hX_eq]; dsimp only [alpha]; field_simp [hr0.ne', (show 1 + k ≠ 0 by linarith)]
  -- Case split on r ≤ 1 vs 1 < r!
  rcases le_or_gt r 1 with hr1_le | hr1_gt
  · have hcU : cU = 3 / 4 := if_pos hr1_le
    have hcomb : 3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
        th * (1 - t ^ 3) / X + cU * k * th ^ 2 / X + 3 * th ^ 4 * ((u0 - k * s ^ 4) / (1 + k)) := by
      rw [hcU]
      rcases lt_or_ge r (t ^ 3) with hrt | htr
      · have h0_side : 3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤ th * (1 - t ^ 3) / r := by
          have h1 : th * (1 - t ^ 3) / t ^ 3 ≤ th * (1 - t ^ 3) / r := by
            have : 0 ≤ th * (1 - t ^ 3) := mul_nonneg hth0 (by linarith)
            exact div_le_div_of_nonneg_left this hr0 hrt.le
          have h2 : th * (1 - t ^ 3) / t ^ 3 - (3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3) =
              3 * t + 1 / t ^ 3 - 4 := by
            dsimp only [th]; field_simp [ht0.ne']; ring
          have h3 := F_nonpos ht0
          linarith
        have h1_side : 3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
            3 / 4 * th ^ 2 / r - 3 * s ^ 4 * th ^ 4 := by
          have hq1 := q3_1_ineq ht0 hs0 hs1
          have hdiv : 3 / 4 * th ^ 2 / t ^ 3 ≤ 3 / 4 * th ^ 2 / r :=
            div_le_div_of_nonneg_left (by positivity) hr0 hrt.le
          dsimp only [th] at hdiv ⊢; linarith
        have hu0_drop : -alpha * s ^ 4 ≤ (u0 - k * s ^ 4) / (1 + k) := by
          have : -alpha * s ^ 4 = (0 - k * s ^ 4) / (1 + k) := by dsimp only [alpha]; ring
          rw [this]; exact div_le_div_of_nonneg_right (by linarith) (by linarith)
        have hrew : (1 - alpha) * (th * (1 - t ^ 3) / r) +
            alpha * (3 / 4 * th ^ 2 / r - 3 * s ^ 4 * th ^ 4) =
            th * (1 - t ^ 3) / X + 3 / 4 * k * th ^ 2 / X + 3 * th ^ 4 * (-alpha * s ^ 4) := by
          rw [show th * (1 - t ^ 3) / X = th * (1 - t ^ 3) * (1 / X) by ring, hX_inv,
            show 3 / 4 * k * th ^ 2 / X = 3 / 4 * th ^ 2 * (k / X) by ring, hkX]
          ring
        have hlin : 3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
            (1 - alpha) * (th * (1 - t ^ 3) / r) + alpha * (3 / 4 * th ^ 2 / r - 3 * s ^ 4 * th ^ 4) := by
          have hA1 := mul_le_mul_of_nonneg_left h0_side h1alpha0.le
          have hA2 := mul_le_mul_of_nonneg_left h1_side halpha0.le
          linarith
        have h3u := mul_le_mul_of_nonneg_left hu0_drop (show 0 ≤ 3 * th ^ 4 by positivity)
        linarith
      · have h0_side := q3_2_ineq ht0 ht1 hs0 hs1 htr hr1_le
        have h1_side := le_trans h4s_le (q3_3_ineq hs0 hs1 hr0 hr1_le)
        have hu0_lb : (1 - alpha) * (r - t ^ 3) + alpha * (r - 2 * s ^ 4) ≤
            (u0 - k * s ^ 4) / (1 + k) := by
          have h1 : X - t ^ 3 - 2 * k * s ^ 4 ≤ u0 - k * s ^ 4 := by
            rw [hX_decomp, ht3]; linarith
          have h2 : (1 - alpha) * (r - t ^ 3) + alpha * (r - 2 * s ^ 4) =
              (X - t ^ 3 - 2 * k * s ^ 4) / (1 + k) := by
            rw [h1alpha, hX_eq]; dsimp only [alpha]; field_simp [(show 1 + k ≠ 0 by linarith)]; ring
          rw [h2]; exact div_le_div_of_nonneg_right h1 (by linarith)
        have hrew : (1 - alpha) * (th * (1 - t ^ 3) / r + 3 * th ^ 4 * (r - t ^ 3)) +
            alpha * (3 / 4 * th ^ 2 / r + 3 * th ^ 4 * (r - 2 * s ^ 4)) =
            th * (1 - t ^ 3) / X + 3 / 4 * k * th ^ 2 / X +
              3 * th ^ 4 * ((1 - alpha) * (r - t ^ 3) + alpha * (r - 2 * s ^ 4)) := by
          rw [show th * (1 - t ^ 3) / X = th * (1 - t ^ 3) * (1 / X) by ring, hX_inv,
            show 3 / 4 * k * th ^ 2 / X = 3 / 4 * th ^ 2 * (k / X) by ring, hkX]
          ring
        have hlin : 3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
            (1 - alpha) * (th * (1 - t ^ 3) / r + 3 * th ^ 4 * (r - t ^ 3)) +
              alpha * (3 / 4 * th ^ 2 / r + 3 * th ^ 4 * (r - 2 * s ^ 4)) := by
          have hA1 := mul_le_mul_of_nonneg_left h0_side h1alpha0.le
          have hA2 := mul_le_mul_of_nonneg_left h1_side halpha0.le
          dsimp only [th]; linarith
        have h3u := mul_le_mul_of_nonneg_left hu0_lb (show 0 ≤ 3 * th ^ 4 by positivity)
        linarith
    have hmain := mul_le_mul_of_nonneg_left hcomb hC0.le
    constructor
    · intro hdp
      have hU1 := mul_le_mul_of_nonneg_right (hdiss.1 hdp) (sq_nonneg (y 2 - e 2))
      have hZ_nn : 0 ≤ P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
      have hphi_np : P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
          (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤ 0 := by
        rcases le_or_gt (hostPop y) (hostPop e) with hNle | hNgt
        · have hm : max 0 (1 - hostPop e / hostPop y) = 0 := by
            apply max_eq_left; have := (one_le_div hNh).mpr hNle; linarith
          rw [hm, zero_pow (by norm_num), mul_zero, zero_mul]
        · have hIgt : e 1 < y 1 := by unfold hostPop at hNgt; linarith
          have hneg : -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) ≤ 0 := by
            have : 0 ≤ P.muh * (hostPop y - hostPop e) := mul_nonneg hmh.le (by linarith)
            have : 0 ≤ P.delt * (y 1 - e 1) := mul_nonneg hdp.le (by linarith)
            linarith
          exact mul_nonpos_of_nonneg_of_nonpos (by positivity) hneg
      unfold corePos
      dsimp only [x, yi, z, cU, r] at hAF_cross hpsi_ub hU_term hmain hU1 ⊢
      linarith
    · intro hd0
      have hU1 := mul_le_mul_of_nonneg_right (hdiss.2 hd0) (sq_nonneg (y 2 - e 2))
      have hsq1 : 0 ≤ (wzVal P y - wzVal P e - P.r2 / 2 * (y 2 - e 2)) ^ 2 / wzVal P y := by positivity
      have hsq2 : 0 ≤ 3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
      unfold coreZero
      dsimp only [x, yi, z, cU, r] at hAF_cross hpsi_ub hU_term hmain hU1 ⊢
      linarith
  · -- Case 3B: r > 1
    have hcU : cU = 1 / 2 + 1 / (4 * r) := if_neg (not_le.mpr hr1_gt)
    have h0_side := q3_4A_ineq ht0 ht1 hs0 hs1 hr1_gt.le
    have h1_side := le_trans h4s_le (q3_4B_ineq hs0 hs1 hr1_gt.le)
    have hu0_lb : (1 - alpha) * (r - t ^ 3) + alpha * (r - 2 * s ^ 4) ≤
        (u0 - k * s ^ 4) / (1 + k) := by
      have h1 : X - t ^ 3 - 2 * k * s ^ 4 ≤ u0 - k * s ^ 4 := by
        rw [hX_decomp, ht3]; linarith
      have h2 : (1 - alpha) * (r - t ^ 3) + alpha * (r - 2 * s ^ 4) =
          (X - t ^ 3 - 2 * k * s ^ 4) / (1 + k) := by
        rw [h1alpha, hX_eq]; dsimp only [alpha]; field_simp [(show 1 + k ≠ 0 by linarith)]; ring
      rw [h2]; exact div_le_div_of_nonneg_right h1 (by linarith)
    have hcomb : 3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
        th * (1 - t ^ 3) / X + cU * k * th ^ 2 / X +
          3 * th ^ 4 * ((u0 - k * s ^ 4) / (1 + k)) + (r - 1) ^ 3 / (2 * r ^ 2) := by
      rw [hcU]
      have hrew :
          (1 - alpha) * (th * (1 - t ^ 3) / r + 3 * th ^ 4 * (r - t ^ 3) + (r - 1) ^ 3 / (2 * r ^ 2)) +
          alpha * ((1 / 2 + 1 / (4 * r)) * th ^ 2 / r + 3 * th ^ 4 * (r - 2 * s ^ 4) +
            (r - 1) ^ 3 / (2 * r ^ 2)) =
          th * (1 - t ^ 3) / X + (1 / 2 + 1 / (4 * r)) * k * th ^ 2 / X +
            3 * th ^ 4 * ((1 - alpha) * (r - t ^ 3) + alpha * (r - 2 * s ^ 4)) +
            (r - 1) ^ 3 / (2 * r ^ 2) := by
        rw [show th * (1 - t ^ 3) / X = th * (1 - t ^ 3) * (1 / X) by ring, hX_inv,
          show (1 / 2 + 1 / (4 * r)) * k * th ^ 2 / X = (1 / 2 + 1 / (4 * r)) * th ^ 2 * (k / X) by ring, hkX]
        ring
      have hlin : 3 + s ^ 4 - 3 * t - s ^ 4 / t ^ 3 ≤
          (1 - alpha) * (th * (1 - t ^ 3) / r + 3 * th ^ 4 * (r - t ^ 3) + (r - 1) ^ 3 / (2 * r ^ 2)) +
          alpha * ((1 / 2 + 1 / (4 * r)) * th ^ 2 / r + 3 * th ^ 4 * (r - 2 * s ^ 4) +
            (r - 1) ^ 3 / (2 * r ^ 2)) := by
        have hA1 := mul_le_mul_of_nonneg_left h0_side h1alpha0.le
        have hA2 := mul_le_mul_of_nonneg_left h1_side halpha0.le
        dsimp only [th]; linarith
      have h3u := mul_le_mul_of_nonneg_left hu0_lb (show 0 ≤ 3 * th ^ 4 by positivity)
      linarith
    have hmain := mul_le_mul_of_nonneg_left hcomb hC0.le
    have hZ_pos : 0 < wzVal P y - wzVal P e := by
      have : wzVal P e < wzVal P y := (one_lt_div hwze).mp hr1_gt
      linarith
    have hC_le_WZs : C ≤ wzVal P e := by
      dsimp only [C]; rw [hWZs_eq]; unfold eqRho
      have := he.2 0; have := he.2 2
      nlinarith only [hr1, hmh, hd, ‹0 < e 0›, ‹0 < e 2›]
    have hZ3_lb : C * ((r - 1) ^ 3 / (2 * r ^ 2)) ≤ (wzVal P y - wzVal P e) ^ 3 / (2 * (wzVal P y) ^ 2) := by
      have hrew : (wzVal P y - wzVal P e) ^ 3 / (2 * (wzVal P y) ^ 2) =
          wzVal P e * ((r - 1) ^ 3 / (2 * r ^ 2)) := by
        dsimp only [r]; field_simp [hwz.ne', hwze.ne'] <;> ring
      rw [hrew]
      have hnn : 0 ≤ (r - 1) ^ 3 / (2 * r ^ 2) := by
        have : 0 ≤ r - 1 := by linarith
        positivity
      exact mul_le_mul_of_nonneg_right hC_le_WZs hnn
    constructor
    · intro hdp
      have hU1 := mul_le_mul_of_nonneg_right (hdiss.1 hdp) (sq_nonneg (y 2 - e 2))
      have hZ_nn : 0 ≤ P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
      have hphi_extra : P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
          (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤
          -((wzVal P y - wzVal P e) ^ 3 / (2 * (wzVal P y) ^ 2)) := by
        have hNh_ge : wzVal P y - wzVal P e ≤ P.r1 * (hostPop y - hostPop e) := by
          unfold wzVal; have : P.delt * (y 2 - e 2) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hdp.le (by linarith)
          linarith
        have hNh_gt : hostPop e < hostPop y := by nlinarith only [hr1, hZ_pos, hNh_ge]
        have hI_ge : wzVal P y - wzVal P e ≤ P.r1 * (y 1 - e 1) := by
          unfold wzVal hostPop
          have h1 : P.r1 * (y 0 - e 0) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hr1.le (by linarith)
          have h2 : (P.r1 + P.delt) * (y 2 - e 2) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (by linarith) (by linarith)
          linarith
        have hI_gt : e 1 < y 1 := by nlinarith only [hr1, hZ_pos, hI_ge]
        have hq_lo : (wzVal P y - wzVal P e) / wzVal P y ≤ 1 - hostPop e / hostPop y := by
          have h1 : 1 - hostPop e / hostPop y = P.r1 * (hostPop y - hostPop e) / (P.r1 * hostPop y) := by
            field_simp [hr1.ne', hNh.ne']
          have h2 : P.r1 * hostPop y ≤ wzVal P y := by
            unfold wzVal; have := hy 2; nlinarith only [hdp, ‹0 < y 2›]
          rw [h1]
          calc (wzVal P y - wzVal P e) / wzVal P y
              ≤ P.r1 * (hostPop y - hostPop e) / wzVal P y :=
                div_le_div_of_nonneg_right hNh_ge hwz.le
            _ ≤ P.r1 * (hostPop y - hostPop e) / (P.r1 * hostPop y) :=
                div_le_div_of_nonneg_left (mul_nonneg hr1.le (by linarith)) (mul_pos hr1 hNh) h2
        have hq_nn : 0 ≤ 1 - hostPop e / hostPop y :=
          le_trans (div_nonneg hZ_pos.le hwz.le) hq_lo
        rw [max_eq_right hq_nn]
        have hq2 : ((wzVal P y - wzVal P e) / wzVal P y) ^ 2 ≤ (1 - hostPop e / hostPop y) ^ 2 := by
          have : 0 ≤ (wzVal P y - wzVal P e) / wzVal P y := div_nonneg hZ_pos.le hwz.le
          nlinarith only [this, hq_lo]
        have hneg : -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) ≤ -P.delt * (y 1 - e 1) := by
          have : 0 ≤ P.muh * (hostPop y - hostPop e) := mul_nonneg hmh.le (by linarith)
          linarith
        have ha := mul_le_mul_of_nonneg_left hneg
          (show 0 ≤ P.r1 / (2 * P.delt) * (1 - hostPop e / hostPop y) ^ 2 by positivity)
        have hrew : P.r1 / (2 * P.delt) * (1 - hostPop e / hostPop y) ^ 2 * (-P.delt * (y 1 - e 1)) =
            -(1 / 2 * (P.r1 * (y 1 - e 1)) * (1 - hostPop e / hostPop y) ^ 2) := by
          field_simp [hdp.ne'] <;> ring
        have hprod : 1 / 2 * (wzVal P y - wzVal P e) * ((wzVal P y - wzVal P e) / wzVal P y) ^ 2 ≤
            1 / 2 * (P.r1 * (y 1 - e 1)) * (1 - hostPop e / hostPop y) ^ 2 := by
          exact mul_le_mul (by linarith) hq2 (sq_nonneg _) (by linarith)
        have hrew2 : 1 / 2 * (wzVal P y - wzVal P e) * ((wzVal P y - wzVal P e) / wzVal P y) ^ 2 =
            (wzVal P y - wzVal P e) ^ 3 / (2 * (wzVal P y) ^ 2) := by ring
        linarith
      unfold corePos
      dsimp only [x, yi, z, cU, r] at hAF_cross hpsi_ub hU_term hmain hU1 hZ3_lb ⊢
      linarith
    · intro hd0
      have hU1 := mul_le_mul_of_nonneg_right (hdiss.2 hd0) (sq_nonneg (y 2 - e 2))
      have hsq1 : 0 ≤ (wzVal P y - wzVal P e - P.r2 / 2 * (y 2 - e 2)) ^ 2 / wzVal P y := by positivity
      have hZ_extra : (wzVal P y - wzVal P e) ^ 3 / (2 * (wzVal P y) ^ 2) ≤
          3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by
        have h1 : (wzVal P y - wzVal P e) / (2 * wzVal P y) ≤ 3 := by
          rw [div_le_iff₀ (by positivity)]; linarith
        have hmul := mul_le_mul_of_nonneg_right h1
          (show 0 ≤ (wzVal P y - wzVal P e) ^ 2 / wzVal P y by positivity)
        have hl : (wzVal P y - wzVal P e) / (2 * wzVal P y) * ((wzVal P y - wzVal P e) ^ 2 / wzVal P y) =
            (wzVal P y - wzVal P e) ^ 3 / (2 * (wzVal P y) ^ 2) := by ring
        have hr : 3 * ((wzVal P y - wzVal P e) ^ 2 / wzVal P y) =
            3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by ring
        linarith
      unfold coreZero
      dsimp only [x, yi, z, cU, r] at hAF_cross hpsi_ub hU_term hmain hU1 hZ3_lb ⊢
      linarith

private lemma Vdot_nonpos {P : Params} {e y : State}
    (hP : P.Legal) (he : EndemicEq P e) (hy : InInterior y) :
    Vdot P e y ≤ 0 := by
  obtain ⟨t, ht0, ht3⟩ := exists_pos_cube_root (div_pos (hy 0) (he.2 0))
  have hslack := vdotSlack_nonpos hP he.2 hy ht0 ht3
  have hd : 0 ≤ P.delt := hP.2.2.2.2.2.2.1
  rcases eq_or_lt_of_le hd with hd0 | hdp
  · rw [Vdot_eq_slack_add_coreZero hP he hy hd0.symm t]
    rcases le_or_gt (y 0) (e 0) with hS | hS
    · rcases le_or_gt (e 2) (y 2) with hR | hR
      · have hq := (core_Q1 hP he hy ht0 ht3 hS hR).2 hd0.symm
        have h1 : 0 ≤ 3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by
          have := wzVal_pos hP hy; positivity
        have h2 : 0 ≤ P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 := by
          have := wzVal_pos hP hy; have := hP.2.2.2.2.2.2.2.1; have := hP.2.2.2.2.2.2.2.2; positivity
        linarith
      · linarith [(core_Q3 hP he hy ht0 ht3 hS hR.le).2 hd0.symm]
    · rcases le_or_gt (e 2) (y 2) with hR | hR
      · linarith [(core_Q2 hP he hy ht0 ht3 hS.le hR).2 hd0.symm]
      · linarith [(core_Q4 hP he hy ht0 ht3 hS.le hR.le).2 hd0.symm]
  · rw [Vdot_eq_slack_add_corePos hP he hy hdp t]
    rcases le_or_gt (y 0) (e 0) with hS | hS
    · rcases le_or_gt (e 2) (y 2) with hR | hR
      · have hq := (core_Q1 hP he hy ht0 ht3 hS hR).1 hdp
        have h1 : 0 ≤ P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by
          have := wzVal_pos hP hy; have := hP.2.2.2.2.1; positivity
        have h2 : 0 ≤ P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 := by
          have := wzVal_pos hP hy; have := hP.2.2.2.2.2.2.2.1; have := hP.2.2.2.2.2.2.2.2; positivity
        linarith
      · linarith [(core_Q3 hP he hy ht0 ht3 hS hR.le).1 hdp]
    · rcases le_or_gt (e 2) (y 2) with hR | hR
      · linarith [(core_Q2 hP he hy ht0 ht3 hS.le hR).1 hdp]
      · linarith [(core_Q4 hP he hy ht0 ht3 hS.le hR.le).1 hdp]

private lemma Vdot_eq_zero_iff {P : Params} {e y : State}
    (hP : P.Legal) (he : EndemicEq P e) (hy : InInterior y) (hz : Vdot P e y = 0) :
    y = e := by
  have ⟨_, _, _, _, hmh, _, hd, hr1, hr2⟩ := hP
  obtain ⟨t, ht0, ht3⟩ := exists_pos_cube_root (div_pos (hy 0) (he.2 0))
  have hslack := vdotSlack_nonpos hP he.2 hy ht0 ht3
  have hwz := wzVal_pos hP hy
  have hwze := wzVal_pos hP he.2
  have hB := eqB_pos hP he.2
  have hrho := eqRho_pos hP
  have hslack_zero : vdotSlack P e y t = 0 := by
    rcases eq_or_lt_of_le hd with hd0 | hdp
    · have hcore : coreZero P e y t ≤ 0 := by
        rcases le_or_gt (y 0) (e 0) with hS | hS
        · rcases le_or_gt (e 2) (y 2) with hR | hR
          · have hq := (core_Q1 hP he hy ht0 ht3 hS hR).2 hd0.symm
            have h1 : 0 ≤ 3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
            have h2 : 0 ≤ P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 := by positivity
            linarith
          · exact (core_Q3 hP he hy ht0 ht3 hS hR.le).2 hd0.symm
        · rcases le_or_gt (e 2) (y 2) with hR | hR
          · exact (core_Q2 hP he hy ht0 ht3 hS.le hR).2 hd0.symm
          · exact (core_Q4 hP he hy ht0 ht3 hS.le hR.le).2 hd0.symm
      rw [Vdot_eq_slack_add_coreZero hP he hy hd0.symm t] at hz
      linarith
    · have hcore : corePos P e y t ≤ 0 := by
        rcases le_or_gt (y 0) (e 0) with hS | hS
        · rcases le_or_gt (e 2) (y 2) with hR | hR
          · have hq := (core_Q1 hP he hy ht0 ht3 hS hR).1 hdp
            have h1 : 0 ≤ P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
            have h2 : 0 ≤ P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 := by positivity
            linarith
          · exact (core_Q3 hP he hy ht0 ht3 hS hR.le).1 hdp
        · rcases le_or_gt (e 2) (y 2) with hR | hR
          · exact (core_Q2 hP he hy ht0 ht3 hS.le hR).1 hdp
          · exact (core_Q4 hP he hy ht0 ht3 hS.le hR.le).1 hdp
      rw [Vdot_eq_slack_add_corePos hP he hy hdp t] at hz
      linarith
  obtain ⟨hy0, hy3, hy14⟩ := vdotSlack_eq_zero_imp hP he.2 hy ht0 ht3 hslack_zero
  have ht1 : t = 1 := by
    have h1 : t ^ 3 = 1 := by rw [ht3, hy0, div_self (he.2 0).ne']
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · have : t ^ 3 < 1 := by nlinarith only [ht0, hlt, sq_nonneg t]
      linarith
    · have : 1 < t ^ 3 := one_lt_pow₀ hgt (by norm_num)
      linarith
  -- Show R = R* and I = I*!
  have hR_ge : e 2 ≤ y 2 := by
    by_contra hlt
    push_neg at hlt
    -- At y 0 = e 0 and y 2 < e 2, show core < 0!
    set z : ℝ := y 2 / e 2
    set yi : ℝ := y 1 / e 1
    have hz0 : 0 < z := div_pos (hy 2) (he.2 2)
    have hz_lt1 : z < 1 := (div_lt_one (he.2 2)).mpr hlt
    have hF0 : 4 - 1 / (y 0 / e 0) - 3 * t = 0 := by rw [hy0, div_self (he.2 0).ne', ht1]; ring
    have hcr0 : P.r2 * (1 / y 0 - P.r1 / wzVal P y) * (y 0 - e 0) * (y 2 - e 2) = 0 := by
      rw [hy0]; ring
    have hpsi_eq : gammaVal P e * ((max 0 (e 2 - y 2)) ^ 4 / (e 2) ^ 4) * eqB P e * (yi - z) =
        3 * P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (1 - z) ^ 4 * (yi - z) := by
      rw [max_eq_right (by linarith)]
      have h1 : (e 2 - y 2) ^ 4 / (e 2) ^ 4 = (1 - z) ^ 4 := by
        dsimp only [z]; field_simp [(he.2 2).ne'] <;> ring
      have hgB : gammaVal P e * eqB P e = 3 * P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e := by
        unfold gammaVal; field_simp [hB.ne', hwze.ne']
      rw [h1, show gammaVal P e * (1 - z) ^ 4 * eqB P e = gammaVal P e * eqB P e * (1 - z) ^ 4 by ring, hgB]
    have hdiss := q_diss_bound_le hP he.2 hy hlt.le
    have hR2 : (y 2 - e 2) ^ 2 = (e 2) ^ 2 * (1 - z) ^ 2 := by
      dsimp only [z]; field_simp [(he.2 2).ne'] <;> ring
    have h1z2_pos : 0 < (1 - z) ^ 2 := sq_pos_of_pos (by linarith)
    have hstrict :
        -((if wzVal P y / wzVal P e ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * (wzVal P y / wzVal P e))) *
          P.r2 * eqRho P / wzVal P y * (y 2 - e 2) ^ 2) -
        gammaVal P e * ((max 0 (e 2 - y 2)) ^ 4 / (e 2) ^ 4) * eqB P e * (yi - z) < 0 := by
      rw [hpsi_eq, hR2]
      rcases le_or_gt z yi with hge | hylt
      · have hcpos : 0 < if wzVal P y / wzVal P e ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * (wzVal P y / wzVal P e)) := by
          split_ifs <;> positivity
        have h1 : 0 < (if wzVal P y / wzVal P e ≤ 1 then (3 : ℝ) / 4 else 1 / 2 + 1 / (4 * (wzVal P y / wzVal P e))) *
            P.r2 * eqRho P / wzVal P y * ((e 2) ^ 2 * (1 - z) ^ 2) := by
          have := he.2 2; positivity
        have h2 : 0 ≤ 3 * P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (1 - z) ^ 4 * (yi - z) := by
          have : 0 ≤ yi - z := by linarith
          have := he.2 2
          positivity
        linarith
      · have hIlt : y 1 < e 1 := (div_lt_one (he.2 1)).mp (lt_trans hylt hz_lt1)
        have hWZ_lt : wzVal P y < wzVal P e := by
          unfold wzVal hostPop; rw [hy0]
          have : P.r1 * (y 1 - e 1) < 0 := mul_neg_of_pos_of_neg hr1 (by linarith)
          have : (P.r1 + P.delt) * (y 2 - e 2) < 0 := mul_neg_of_pos_of_neg (by linarith) (by linarith)
          linarith
        have hrle : wzVal P y / wzVal P e ≤ 1 := (div_le_one hwze).mpr hWZ_lt.le
        rw [if_pos hrle]
        have hpsi_ub : -(3 * P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (1 - z) ^ 4 * (yi - z)) ≤
            4 / 9 * (P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e) * (1 - z) ^ 2 := by
          have h1 : -(yi - z) ≤ z := by have : 0 < yi := div_pos (hy 1) (he.2 1); linarith
          have h2 : 3 * z * (1 - z) ^ 2 ≤ 4 / 9 := by
            have : 4 - 27 * z * (1 - z) ^ 2 = (3 * z - 1) ^ 2 * (4 - 3 * z) := by ring
            have : 0 ≤ (3 * z - 1) ^ 2 * (4 - 3 * z) := mul_nonneg (sq_nonneg _) (by linarith)
            linarith
          have h3 : 3 * (1 - z) ^ 4 * (-(yi - z)) ≤ 4 / 9 * (1 - z) ^ 2 := by
            calc 3 * (1 - z) ^ 4 * (-(yi - z))
                ≤ 3 * (1 - z) ^ 4 * z := mul_le_mul_of_nonneg_left h1 (by positivity)
              _ = (3 * z * (1 - z) ^ 2) * (1 - z) ^ 2 := by ring
              _ ≤ 4 / 9 * (1 - z) ^ 2 := mul_le_mul_of_nonneg_right h2 (sq_nonneg _)
          have hmul := mul_le_mul_of_nonneg_left h3
            (show 0 ≤ P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e by have := he.2 2; positivity)
          have hl : -(3 * P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (1 - z) ^ 4 * (yi - z)) =
              P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (3 * (1 - z) ^ 4 * (-(yi - z))) := by ring
          have hr : 4 / 9 * (P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e) * (1 - z) ^ 2 =
              P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e * (4 / 9 * (1 - z) ^ 2) := by ring
          linarith
        have hinv : 1 / wzVal P e < 1 / wzVal P y := one_div_lt_one_div_of_lt hwz hWZ_lt
        have hgap : 4 / 9 / wzVal P e < 3 / 4 / wzVal P y := by
          have : 4 / 9 / wzVal P e < 3 / 4 / wzVal P e := by
            rw [div_lt_div_iff_of_pos_right hwze]; norm_num
          have : 3 / 4 / wzVal P e < 3 / 4 / wzVal P y :=
            div_lt_div_of_pos_left (by norm_num) hwz hWZ_lt
          linarith
        have hmul := mul_lt_mul_of_pos_right hgap
          (show 0 < P.r2 * eqRho P * (e 2) ^ 2 * (1 - z) ^ 2 by have := he.2 2; positivity)
        have hrew1 : 4 / 9 * (P.r2 * eqRho P * (e 2) ^ 2 / wzVal P e) * (1 - z) ^ 2 =
            4 / 9 / wzVal P e * (P.r2 * eqRho P * (e 2) ^ 2 * (1 - z) ^ 2) := by ring
        have hrew2 : 3 / 4 * P.r2 * eqRho P / wzVal P y * ((e 2) ^ 2 * (1 - z) ^ 2) =
            3 / 4 / wzVal P y * (P.r2 * eqRho P * (e 2) ^ 2 * (1 - z) ^ 2) := by ring
        linarith
    rcases eq_or_lt_of_le hd with hd0 | hdp
    · rw [Vdot_eq_slack_add_coreZero hP he hy hd0.symm t, hslack_zero, zero_add] at hz
      have hU1 := mul_le_mul_of_nonneg_right (hdiss.2 hd0.symm) (sq_nonneg (y 2 - e 2))
      have hsq1 : 0 ≤ (wzVal P y - wzVal P e - P.r2 / 2 * (y 2 - e 2)) ^ 2 / wzVal P y := by positivity
      have hsq2 : 0 ≤ 3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
      unfold coreZero at hz
      rw [hF0, mul_zero, hcr0] at hz
      dsimp only [yi, z] at hstrict
      linarith
    · rw [Vdot_eq_slack_add_corePos hP he hy hdp t, hslack_zero, zero_add] at hz
      have hU1 := mul_le_mul_of_nonneg_right (hdiss.1 hdp) (sq_nonneg (y 2 - e 2))
      have hZ_nn : 0 ≤ P.muh / P.delt * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
      have hphi_np : P.r1 / (2 * P.delt) * (max 0 (1 - hostPop e / hostPop y)) ^ 2 *
          (-P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1)) ≤ 0 := by
        rcases le_or_gt (hostPop y) (hostPop e) with hNle | hNgt
        · have hm : max 0 (1 - hostPop e / hostPop y) = 0 := by
            apply max_eq_left; have := (one_le_div (hostPop_pos hy)).mpr hNle; linarith
          rw [hm, zero_pow (by norm_num), mul_zero, zero_mul]
        · have hIgt : e 1 < y 1 := by unfold hostPop at hNgt; rw [hy0] at hNgt; linarith
          have hneg : -P.muh * (hostPop y - hostPop e) - P.delt * (y 1 - e 1) ≤ 0 := by
            have : 0 ≤ P.muh * (hostPop y - hostPop e) := mul_nonneg hmh.le (by linarith)
            have : 0 ≤ P.delt * (y 1 - e 1) := mul_nonneg hdp.le (by linarith)
            linarith
          exact mul_nonpos_of_nonneg_of_nonpos (by positivity) hneg
      unfold corePos at hz
      rw [hF0, mul_zero, hcr0] at hz
      dsimp only [yi, z] at hstrict
      linarith
  -- Now y 0 = e 0 and e 2 ≤ y 2, so Q1 residual forces R = R* and Z = 0!
  have hRZ : y 2 = e 2 ∧ wzVal P y = wzVal P e := by
    have hq1 := core_Q1 hP he hy ht0 ht3 hy0.le hR_ge
    rcases eq_or_lt_of_le hd with hd0 | hdp
    · rw [Vdot_eq_slack_add_coreZero hP he hy hd0.symm t, hslack_zero, zero_add] at hz
      have hle := hq1.2 hd0.symm
      rw [hz] at hle
      have h1 : 0 ≤ 3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
      have h2 : 0 ≤ P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 := by positivity
      have hz1 : 3 * (wzVal P y - wzVal P e) ^ 2 / wzVal P y = 0 := by linarith
      have hz2 : P.r2 * (P.r1 + 3 / 4 * P.r2) / wzVal P y * (y 2 - e 2) ^ 2 = 0 := by linarith
      have hZ0 : (wzVal P y - wzVal P e) ^ 2 = 0 := by
        have := (div_eq_zero_iff.mp hz1).resolve_right hwz.ne'
        linarith
      have hR0 : (y 2 - e 2) ^ 2 = 0 :=
        (mul_eq_zero.mp hz2).resolve_left (by positivity)
      exact ⟨by linarith [sq_eq_zero_iff.mp hR0], by linarith [sq_eq_zero_iff.mp hZ0]⟩
    · rw [Vdot_eq_slack_add_corePos hP he hy hdp t, hslack_zero, zero_add] at hz
      have hle := hq1.1 hdp
      rw [hz] at hle
      have h1 : 0 ≤ P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y := by positivity
      have h2 : 0 ≤ P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 := by positivity
      have hz1 : P.muh / (2 * P.delt) * (wzVal P y - wzVal P e) ^ 2 / wzVal P y = 0 := by linarith
      have hz2 : P.r2 * (P.delt + P.r1) / (2 * wzVal P y) * (y 2 - e 2) ^ 2 = 0 := by linarith
      have hZ0 : (wzVal P y - wzVal P e) ^ 2 = 0 := by
        have := (div_eq_zero_iff.mp hz1).resolve_right hwz.ne'
        exact (mul_eq_zero.mp this).resolve_left (by positivity)
      have hR0 : (y 2 - e 2) ^ 2 = 0 :=
        (mul_eq_zero.mp hz2).resolve_left (by positivity)
      exact ⟨by linarith [sq_eq_zero_iff.mp hR0], by linarith [sq_eq_zero_iff.mp hZ0]⟩
  have hy2 : y 2 = e 2 := hRZ.1
  have hy1 : y 1 = e 1 := by
    have hZ := hRZ.2
    unfold wzVal hostPop at hZ
    rw [hy0, hy2] at hZ
    have : P.r1 * (y 1 - e 1) = 0 := by linarith
    have : y 1 - e 1 = 0 := (mul_eq_zero.mp this).resolve_left hr1.ne'
    linarith
  have hy4 : y 4 = e 4 := by
    rw [hy1, div_self (he.2 1).ne'] at hy14
    exact (div_eq_one_iff_eq (he.2 4).ne').mp hy14.symm
  ext i
  fin_cases i
  · exact hy0
  · exact hy1
  · exact hy2
  · exact hy3
  · exact hy4

/-!
## Part 7: Lyapunov stability, global attraction, and the main theorem
-/

private lemma V_antitone_along_solution {P : Params} {e : State} {x : ℝ → State}
    (hP : P.Legal) (he : EndemicEq P e) (hx : ForwardSolution P x) :
    AntitoneOn (fun t => V P e (x t)) (Set.Ici 0) := by
  apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici 0)
  · intro t ht
    exact (hasDerivWithinAt_V_comp hP he.2 hx ht).continuousWithinAt
  · intro t ht
    rw [interior_Ici] at ht
    exact (hasDerivWithinAt_V_comp hP he.2 hx (Set.mem_Ici.mpr ht.le)).mono interior_subset
  · intro t ht
    rw [interior_Ici] at ht
    exact Vdot_nonpos hP he (hx.2 t (Set.mem_Ici.mpr ht.le))

private lemma V_lower_of_dist_ge {P : Params} {e : State}
    (hP : P.Legal) (he : InInterior e) {eps : ℝ} (heps : 0 < eps) :
    ∃ eta : ℝ, 0 < eta ∧ ∀ y : State, InInterior y → eps ≤ dist y e → eta ≤ V P e y := by
  have hA := eqA_pos hP he
  have hD := eqD_pos hP he
  have hc := wzCoeff_pos hP
  have hwze := wzVal_pos hP he
  have ⟨_, _, _, _, _, _, _, _, hr2⟩ := hP
  set M_wz : ℝ := 2 * (1 / (wzCoeff P * wzVal P e) + 1) * wzVal P e
  have hMwz : 0 < M_wz := by dsimp only [M_wz]; positivity
  set c0 : ℝ := min (e 0 / 4) (e 0 * (eps / e 0) ^ 2 / 4)
  set c1 : ℝ := min (e 1 / 4) (e 1 * (eps / e 1) ^ 2 / 4)
  set c2 : ℝ := min 1 (P.r2 / (2 * M_wz) * eps ^ 2)
  set c3 : ℝ := (eqA P e / eqD P e) * min (e 3 / 4) (e 3 * (eps / e 3) ^ 2 / 4)
  set c4 : ℝ := (eqA P e / eqD P e) * min (e 4 / 4) (e 4 * (eps / e 4) ^ 2 / 4)
  set eta : ℝ := min (min (min c0 c1) c2) (min c3 c4)
  have he0 := he 0; have he1 := he 1; have he2 := he 2; have he3 := he 3; have he4 := he 4
  have hc0 : 0 < c0 := lt_min (by positivity) (by positivity)
  have hc1 : 0 < c1 := lt_min (by positivity) (by positivity)
  have hc2 : 0 < c2 := lt_min zero_lt_one (by positivity)
  have hc3 : 0 < c3 := mul_pos (div_pos hA hD) (lt_min (by positivity) (by positivity))
  have hc4 : 0 < c4 := mul_pos (div_pos hA hD) (lt_min (by positivity) (by positivity))
  have heta : 0 < eta := lt_min (lt_min (lt_min hc0 hc1) hc2) (lt_min hc3 hc4)
  refine ⟨eta, heta, ?_⟩
  intro y hy hdist
  have hex : ∃ i : Fin 5, eps ≤ |y i - e i| := by
    by_contra hall
    push_neg at hall
    have hlt : dist y e < eps := (dist_pi_lt_iff heps).mpr (fun i => by
      rw [Real.dist_eq]; exact hall i)
    linarith
  have hvol_lb : ∀ i : Fin 5, eps ≤ |y i - e i| →
      min (e i / 4) (e i * (eps / e i) ^ 2 / 4) ≤ e i * vol (y i / e i) := by
    intro i hi
    have hei : 0 < e i := he i
    have hyi : 0 < y i := hy i
    rcases le_or_gt (y i / e i) 2 with hle2 | hgt2
    · have hq := vol_quad_lower (div_pos hyi hei) hle2
      have hrat : eps / e i ≤ |y i / e i - 1| := by
        have : |y i / e i - 1| = |y i - e i| / e i := by
          rw [show y i / e i - 1 = (y i - e i) / e i by field_simp [hei.ne'],
            abs_div, abs_of_pos hei]
        rw [this]
        exact div_le_div_of_nonneg_right hi hei.le
      have hsq : (eps / e i) ^ 2 ≤ (y i / e i - 1) ^ 2 := by
        rw [← sq_abs (eps / e i), ← sq_abs (y i / e i - 1)]
        rw [abs_of_nonneg (div_nonneg heps.le hei.le)]
        exact pow_le_pow_left₀ (div_nonneg heps.le hei.le) hrat 2
      have h1 : e i * (eps / e i) ^ 2 / 4 ≤ e i * vol (y i / e i) := by
        have : (eps / e i) ^ 2 / 4 ≤ vol (y i / e i) := by linarith
        nlinarith
      exact le_trans (min_le_right _ _) h1
    · have h1 : e i / 4 ≤ e i * vol (y i / e i) := by
        have := vol_ge_quarter_of_ge_two hgt2.le
        nlinarith
      exact le_trans (min_le_left _ _) h1
  have hv_vol_nn := V_vol_nonneg hP he hy
  have hv_quad_nn := V_quad_nonneg hP (e := e) hy
  have hv_wz_nn := V_wz_nonneg hP he hy
  have hv_phi_nn := V_phi_nonneg hP (x := y) he
  have hv_psi_nn := V_psi_nonneg hP (x := y) he
  have hv0_nn := mul_nonneg he0.le (vol_nonneg (div_pos (hy 0) he0))
  have hv1_nn := mul_nonneg he1.le (vol_nonneg (div_pos (hy 1) he1))
  have hv3_nn := mul_nonneg he3.le (vol_nonneg (div_pos (hy 3) he3))
  have hv4_nn := mul_nonneg he4.le (vol_nonneg (div_pos (hy 4) he4))
  obtain ⟨i, hi⟩ := hex
  fin_cases i
  · have hstep := hvol_lb 0 hi
    have hV : e 0 * vol (y 0 / e 0) ≤ V P e y := by
      unfold V V_vol
      have : 0 ≤ (eqA P e / eqD P e) * (e 3 * vol (y 3 / e 3) + e 4 * vol (y 4 / e 4)) := by positivity
      linarith
    have heta_le : eta ≤ c0 := le_trans (min_le_left _ _) (le_trans (min_le_left _ _) (min_le_left _ _))
    dsimp only [c0] at heta_le
    linarith
  · have hstep := hvol_lb 1 hi
    have hV : e 1 * vol (y 1 / e 1) ≤ V P e y := by
      unfold V V_vol
      have : 0 ≤ (eqA P e / eqD P e) * (e 3 * vol (y 3 / e 3) + e 4 * vol (y 4 / e 4)) := by positivity
      linarith
    have heta_le : eta ≤ c1 := le_trans (min_le_left _ _) (le_trans (min_le_left _ _) (min_le_right _ _))
    dsimp only [c1] at heta_le
    linarith
  · have heta_le : eta ≤ c2 := le_trans (min_le_left _ _) (min_le_right _ _)
    rcases le_or_gt 1 (V P e y) with hbig | hsmall
    · exact le_trans heta_le (le_trans (min_le_left _ _) hbig)
    · have hwz_v : V_wz P e y ≤ 1 := by unfold V at hsmall; linarith
      have hvol_le : vol (wzVal P y / wzVal P e) ≤ 1 / (wzCoeff P * wzVal P e) := by
        unfold V_wz at hwz_v
        rw [le_div_iff₀ (mul_pos hc hwze)]
        linarith
      have hwz_ub : wzVal P y ≤ M_wz := by
        have := vol_upper_bound (div_pos (wzVal_pos hP hy) hwze) hvol_le
        rw [div_le_iff₀ hwze] at this
        exact this
      have hsq : eps ^ 2 ≤ (y 2 - e 2) ^ 2 := by
        rw [← sq_abs eps, ← sq_abs (y 2 - e 2), abs_of_nonneg heps.le]
        exact pow_le_pow_left₀ heps.le hi 2
      have hq_lb : P.r2 / (2 * M_wz) * eps ^ 2 ≤ V_quad P e y := by
        unfold V_quad
        have h1 : P.r2 / 2 * eps ^ 2 / M_wz ≤ P.r2 / 2 * (y 2 - e 2) ^ 2 / M_wz :=
          div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hsq (by positivity)) hMwz.le
        have h2 : P.r2 / 2 * (y 2 - e 2) ^ 2 / M_wz ≤ P.r2 / 2 * (y 2 - e 2) ^ 2 / wzVal P y :=
          div_le_div_of_nonneg_left (by positivity) (wzVal_pos hP hy) hwz_ub
        have h3 : P.r2 / (2 * M_wz) * eps ^ 2 = P.r2 / 2 * eps ^ 2 / M_wz := by ring
        linarith
      have hV : V_quad P e y ≤ V P e y := by unfold V; linarith
      exact le_trans heta_le (le_trans (min_le_right _ _) (le_trans hq_lb hV))
  · have hstep := hvol_lb 3 hi
    have hV : (eqA P e / eqD P e) * (e 3 * vol (y 3 / e 3)) ≤ V P e y := by
      unfold V V_vol
      have : 0 ≤ (eqA P e / eqD P e) * (e 4 * vol (y 4 / e 4)) := by positivity
      linarith
    have heta_le : eta ≤ c3 := le_trans (min_le_right _ _) (min_le_left _ _)
    have hmul : c3 ≤ (eqA P e / eqD P e) * (e 3 * vol (y 3 / e 3)) :=
      mul_le_mul_of_nonneg_left hstep (div_nonneg hA.le hD.le)
    linarith
  · have hstep := hvol_lb 4 hi
    have hV : (eqA P e / eqD P e) * (e 4 * vol (y 4 / e 4)) ≤ V P e y := by
      unfold V V_vol
      have : 0 ≤ (eqA P e / eqD P e) * (e 3 * vol (y 3 / e 3)) := by positivity
      linarith
    have heta_le : eta ≤ c4 := le_trans (min_le_right _ _) (min_le_right _ _)
    have hmul : c4 ≤ (eqA P e / eqD P e) * (e 4 * vol (y 4 / e 4)) :=
      mul_le_mul_of_nonneg_left hstep (div_nonneg hA.le hD.le)
    linarith

private lemma lyapunovStable_endemic {P : Params} {e : State}
    (hP : P.Legal) (he : EndemicEq P e) : LyapunovStable P e := by
  intro eps heps
  obtain ⟨eta, heta, hlb⟩ := V_lower_of_dist_ge hP he.2 heps
  have hcont : ContinuousAt (V P e) e := continuousAt_V hP he.2 he.2
  rw [Metric.continuousAt_iff] at hcont
  obtain ⟨d, hd, hball⟩ := hcont eta heta
  refine ⟨d, hd, ?_⟩
  intro x hx hx0 t ht
  have hV0 : V P e (x 0) < eta := by
    have h1 := hball hx0
    rw [V_eq_zero_at_eq hP he.2, Real.dist_eq, sub_zero,
      abs_of_nonneg (V_nonneg hP he.2 (hx.2 0 (Set.mem_Ici.mpr le_rfl)))] at h1
    exact h1
  have hVt : V P e (x t) ≤ V P e (x 0) :=
    V_antitone_along_solution hP he hx (Set.mem_Ici.mpr le_rfl) ht ht
  by_contra hge
  push_neg at hge
  have := hlb (x t) (hx.2 t ht) hge
  linarith

private lemma solution_in_compact_box {P : Params} {e : State} {x : ℝ → State}
    (hP : P.Legal) (he : EndemicEq P e) (hx : ForwardSolution P x) :
    ∃ m M : Fin 5 → ℝ, (∀ i, 0 < m i) ∧
      ∀ t ∈ Set.Ici (0 : ℝ), ∀ i : Fin 5, m i ≤ x t i ∧ x t i ≤ M i := by
  have ⟨_, _, _, _, hmh, _, _, hr1, hr2⟩ := hP
  have hA := eqA_pos hP he.2
  have hD := eqD_pos hP he.2
  have hc := wzCoeff_pos hP
  have hwze := wzVal_pos hP he.2
  set C : ℝ := V P e (x 0)
  have hC : 0 ≤ C := V_nonneg hP he.2 (hx.2 0 (Set.mem_Ici.mpr le_rfl))
  have hVt : ∀ t ∈ Set.Ici (0 : ℝ), V P e (x t) ≤ C :=
    fun t ht => V_antitone_along_solution hP he hx (Set.mem_Ici.mpr le_rfl) ht ht
  -- Coordinate-wise bounds from V_vol and V_wz for i = 0, 1, 3, 4 and upper bound for i = 2
  set C0 : ℝ := C / e 0
  set C1 : ℝ := C / e 1
  set C3 : ℝ := C / ((eqA P e / eqD P e) * e 3)
  set C4 : ℝ := C / ((eqA P e / eqD P e) * e 4)
  set Cwz : ℝ := C / (wzCoeff P * wzVal P e)
  set m0 : ℝ := e 0 * Real.exp (-(C0 + 1))
  set M0 : ℝ := e 0 * (2 * (C0 + 1))
  set m1 : ℝ := e 1 * Real.exp (-(C1 + 1))
  set M1 : ℝ := e 1 * (2 * (C1 + 1))
  set M2 : ℝ := 2 * (Cwz + 1) * wzVal P e / P.r1
  set m3 : ℝ := e 3 * Real.exp (-(C3 + 1))
  set M3 : ℝ := e 3 * (2 * (C3 + 1))
  set m4 : ℝ := e 4 * Real.exp (-(C4 + 1))
  set M4 : ℝ := e 4 * (2 * (C4 + 1))
  have hm1_pos : 0 < m1 := mul_pos (he.2 1) (Real.exp_pos _)
  set aR : ℝ := P.r1 * m1 / (P.r2 + P.muh)
  set m2 : ℝ := min (x 0 2) aR
  have hI_lb : ∀ t ∈ Set.Ici (0 : ℝ), m1 ≤ x t 1 := by
    intro t ht
    have hxt := hx.2 t ht
    have hv1 : e 1 * vol (x t 1 / e 1) ≤ C := by
      have h1 := hVt t ht
      have hnn0 := mul_nonneg (he.2 0).le (vol_nonneg (div_pos (hxt 0) (he.2 0)))
      have hnn34 : 0 ≤ (eqA P e / eqD P e) * (e 3 * vol (x t 3 / e 3) + e 4 * vol (x t 4 / e 4)) := by
        have := vol_nonneg (div_pos (hxt 3) (he.2 3))
        have := vol_nonneg (div_pos (hxt 4) (he.2 4))
        have := he.2 3; have := he.2 4; positivity
      have hq := V_quad_nonneg hP (e := e) hxt
      have hw := V_wz_nonneg hP he.2 hxt
      have hp := V_phi_nonneg hP (x := x t) he.2
      have hs := V_psi_nonneg hP (x := x t) he.2
      unfold V V_vol at h1; linarith
    have hle : vol (x t 1 / e 1) ≤ C1 := by
      dsimp only [C1]; rw [le_div_iff₀ (he.2 1)]; linarith
    have hlb := vol_lower_bound (div_pos (hxt 1) (he.2 1)) hle
    rw [le_div_iff₀ (he.2 1)] at hlb
    dsimp only [m1]; linarith
  -- Integrating-factor lower bound for R(t) = x t 2!
  have hR_lb : ∀ t ∈ Set.Ici (0 : ℝ), m2 ≤ x t 2 := by
    set bR : ℝ := P.r2 + P.muh
    have hbR : 0 < bR := by dsimp only [bR]; linarith
    let g : ℝ → ℝ := fun t => Real.exp (bR * t) * (x t 2 - aR)
    have hg_deriv : ∀ t ∈ Set.Ici (0 : ℝ),
        HasDerivWithinAt g (Real.exp (bR * t) * (P.r1 * (x t 1 - m1))) (Set.Ici 0) t := by
      intro t ht
      have h2 := hasDerivWithinAt_pi.mp (hx.1 t ht) 2
      have hexp : HasDerivWithinAt (fun s => Real.exp (bR * s)) (bR * Real.exp (bR * t)) (Set.Ici 0) t := by
        have hlin : HasDerivAt (fun s => bR * s) bR t := ((hasDerivAt_id t).const_mul bR).congr_deriv (by ring)
        exact ((Real.hasDerivAt_exp (bR * t)).comp t hlin).hasDerivWithinAt.congr_deriv (by ring)
      have hprod := hexp.mul (h2.sub_const aR)
      refine hprod.congr_deriv ?_
      have hf2 : (fun _ : ℝ => field P) t (x t) 2 = P.r1 * x t 1 - bR * x t 2 := by
        simp [field, bR]
      rw [hf2]
      dsimp only [aR]
      field_simp [hbR.ne']
      ring
    have hg_mono : MonotoneOn g (Set.Ici 0) := by
      apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      · intro t ht; exact (hg_deriv t ht).continuousWithinAt
      · intro t ht; rw [interior_Ici] at ht; exact (hg_deriv t (Set.mem_Ici.mpr ht.le)).mono interior_subset
      · intro t ht
        rw [interior_Ici] at ht
        have hI := hI_lb t (Set.mem_Ici.mpr ht.le)
        have : 0 ≤ x t 1 - m1 := by linarith
        positivity
    intro t ht
    have hge := hg_mono (Set.mem_Ici.mpr le_rfl) ht ht
    simp only [g, mul_zero, Real.exp_zero, one_mul] at hge
    have hexp_ge1 : 1 ≤ Real.exp (bR * t) := Real.one_le_exp (mul_nonneg hbR.le ht)
    have hexp_pos : 0 < Real.exp (bR * t) := Real.exp_pos _
    rcases le_or_gt aR (x 0 2) with h0ge | h0lt
    · have : 0 ≤ Real.exp (bR * t) * (x t 2 - aR) := by linarith
      have : 0 ≤ x t 2 - aR := nonneg_of_mul_nonneg_right this hexp_pos
      exact le_trans (min_le_right _ _) (by linarith)
    · have h1 : Real.exp (bR * t) * (x 0 2 - aR) ≤ x 0 2 - aR := by nlinarith
      have h2 : Real.exp (bR * t) * (x 0 2 - aR) ≤ Real.exp (bR * t) * (x t 2 - aR) := by linarith
      have h3 : x 0 2 - aR ≤ x t 2 - aR := le_of_mul_le_mul_left h2 hexp_pos
      exact le_trans (min_le_left _ _) (by linarith)
  refine ⟨![m0, m1, m2, m3, m4], ![M0, M1, M2, M3, M4], ?_, ?_⟩
  · intro i
    fin_cases i
    · show 0 < m0; have := he.2 0; positivity
    · show 0 < m1; exact hm1_pos
    · show 0 < m2
      have h02 := hx.2 0 (Set.mem_Ici.mpr le_rfl) 2
      have haR : 0 < aR := by dsimp only [aR]; positivity
      exact lt_min h02 haR
    · show 0 < m3; have := he.2 3; positivity
    · show 0 < m4; have := he.2 4; positivity
  · intro t ht i
    have hxt := hx.2 t ht
    have h1 := hVt t ht
    have hv0_nn := mul_nonneg (he.2 0).le (vol_nonneg (div_pos (hxt 0) (he.2 0)))
    have hv1_nn := mul_nonneg (he.2 1).le (vol_nonneg (div_pos (hxt 1) (he.2 1)))
    have hv3_nn := mul_nonneg (he.2 3).le (vol_nonneg (div_pos (hxt 3) (he.2 3)))
    have hv4_nn := mul_nonneg (he.2 4).le (vol_nonneg (div_pos (hxt 4) (he.2 4)))
    have hq := V_quad_nonneg hP (e := e) hxt
    have hw := V_wz_nonneg hP he.2 hxt
    have hp := V_phi_nonneg hP (x := x t) he.2
    have hs := V_psi_nonneg hP (x := x t) he.2
    have hAD : 0 < eqA P e / eqD P e := div_pos hA hD
    fin_cases i
    · show m0 ≤ x t 0 ∧ x t 0 ≤ M0
      have hv : vol (x t 0 / e 0) ≤ C0 := by
        dsimp only [C0]; rw [le_div_iff₀ (he.2 0)]
        have : 0 ≤ (eqA P e / eqD P e) * (e 3 * vol (x t 3 / e 3) + e 4 * vol (x t 4 / e 4)) := by positivity
        unfold V V_vol at h1; linarith
      constructor
      · have := vol_lower_bound (div_pos (hxt 0) (he.2 0)) hv
        rw [le_div_iff₀ (he.2 0)] at this; dsimp only [m0]; linarith
      · have := vol_upper_bound (div_pos (hxt 0) (he.2 0)) hv
        rw [div_le_iff₀ (he.2 0)] at this; dsimp only [M0]; linarith
    · show m1 ≤ x t 1 ∧ x t 1 ≤ M1
      have hv : vol (x t 1 / e 1) ≤ C1 := by
        dsimp only [C1]; rw [le_div_iff₀ (he.2 1)]
        have : 0 ≤ (eqA P e / eqD P e) * (e 3 * vol (x t 3 / e 3) + e 4 * vol (x t 4 / e 4)) := by positivity
        unfold V V_vol at h1; linarith
      refine ⟨hI_lb t ht, ?_⟩
      have := vol_upper_bound (div_pos (hxt 1) (he.2 1)) hv
      rw [div_le_iff₀ (he.2 1)] at this; dsimp only [M1]; linarith
    · show m2 ≤ x t 2 ∧ x t 2 ≤ M2
      refine ⟨hR_lb t ht, ?_⟩
      have hvwz : vol (wzVal P (x t) / wzVal P e) ≤ Cwz := by
        dsimp only [Cwz]; rw [le_div_iff₀ (mul_pos hc hwze)]
        have hvv := V_vol_nonneg hP he.2 hxt
        unfold V V_wz at h1; linarith
      have hub := vol_upper_bound (div_pos (wzVal_pos hP hxt) hwze) hvwz
      rw [div_le_iff₀ hwze] at hub
      have hr1x2 : P.r1 * x t 2 ≤ wzVal P (x t) := by
        unfold wzVal hostPop
        have := hxt 0; have := hxt 1; have := hxt 2; have := hP.2.2.2.2.2.2.1
        nlinarith
      dsimp only [M2]; rw [le_div_iff₀ hr1]; linarith
    · show m3 ≤ x t 3 ∧ x t 3 ≤ M3
      have hv : vol (x t 3 / e 3) ≤ C3 := by
        dsimp only [C3]; rw [le_div_iff₀ (mul_pos hAD (he.2 3))]
        have : 0 ≤ (eqA P e / eqD P e) * (e 4 * vol (x t 4 / e 4)) := by positivity
        unfold V V_vol at h1; linarith
      constructor
      · have := vol_lower_bound (div_pos (hxt 3) (he.2 3)) hv
        rw [le_div_iff₀ (he.2 3)] at this; dsimp only [m3]; linarith
      · have := vol_upper_bound (div_pos (hxt 3) (he.2 3)) hv
        rw [div_le_iff₀ (he.2 3)] at this; dsimp only [M3]; linarith
    · show m4 ≤ x t 4 ∧ x t 4 ≤ M4
      have hv : vol (x t 4 / e 4) ≤ C4 := by
        dsimp only [C4]; rw [le_div_iff₀ (mul_pos hAD (he.2 4))]
        have : 0 ≤ (eqA P e / eqD P e) * (e 3 * vol (x t 3 / e 3)) := by positivity
        unfold V V_vol at h1; linarith
      constructor
      · have := vol_lower_bound (div_pos (hxt 4) (he.2 4)) hv
        rw [le_div_iff₀ (he.2 4)] at this; dsimp only [m4]; linarith
      · have := vol_upper_bound (div_pos (hxt 4) (he.2 4)) hv
        rw [div_le_iff₀ (he.2 4)] at this; dsimp only [M4]; linarith

private lemma forwardSolution_shift {P : Params} {x : ℝ → State} {t0 : ℝ}
    (hx : ForwardSolution P x) (ht0 : 0 ≤ t0) :
    ForwardSolution P (fun s => x (t0 + s)) := by
  constructor
  · intro s hs
    have hts : t0 + s ∈ Set.Ici (0 : ℝ) := Set.mem_Ici.mpr (by linarith [Set.mem_Ici.mp hs])
    have hdx : HasDerivWithinAt x (field P (x (t0 + s))) (Set.Ici 0) (t0 + s) := hx.1 (t0 + s) hts
    have hadd : HasDerivWithinAt (fun u : ℝ => t0 + u) 1 (Set.Ici 0) s :=
      ((hasDerivAt_id s).const_add t0).hasDerivWithinAt
    have hmaps : Set.MapsTo (fun u : ℝ => t0 + u) (Set.Ici 0) (Set.Ici 0) :=
      fun u hu => Set.mem_Ici.mpr (by linarith [Set.mem_Ici.mp hu])
    have hcomp := hdx.scomp s hadd hmaps
    simpa [Function.comp_def] using hcomp
  · intro s hs
    exact hx.2 (t0 + s) (Set.mem_Ici.mpr (by linarith [Set.mem_Ici.mp hs]))

private lemma globallyAttracting_endemic {P : Params} {e : State}
    (hP : P.Legal) (he : EndemicEq P e) : GloballyAttracting P e := by
  intro x hx
  rw [Metric.tendsto_atTop]
  intro eps heps
  obtain ⟨d, hd, hstab⟩ := lyapunovStable_endemic hP he eps heps
  obtain ⟨m, M, hm_pos, hbox⟩ := solution_in_compact_box hP he hx
  have hex_t0 : ∃ t0 : ℝ, 0 ≤ t0 ∧ dist (x t0) e < d := by
    by_contra hfar
    push_neg at hfar
    let Box : Set State := Set.pi Set.univ (fun i => Set.Icc (m i) (M i))
    let K : Set State := Box ∩ {y : State | d ≤ dist y e}
    have hK_compact : IsCompact K := by
      have hB : IsCompact Box := isCompact_univ_pi (fun _ => isCompact_Icc)
      have hcl : IsClosed {y : State | d ≤ dist y e} :=
        isClosed_le continuous_const (continuous_id.dist continuous_const)
      exact hB.inter_right hcl
    have hK_nonempty : K.Nonempty := by
      refine ⟨x 0, ?_, hfar 0 le_rfl⟩
      intro i _
      exact hbox 0 (Set.mem_Ici.mpr le_rfl) i
    have hK_int : ∀ y ∈ K, InInterior y := by
      intro y hy i
      exact lt_of_lt_of_le (hm_pos i) (hy.1 i (Set.mem_univ i)).1
    have hK_cont : ContinuousOn (Vdot P e) K :=
      fun y hy => (continuousAt_Vdot hP (hK_int y hy)).continuousWithinAt
    obtain ⟨y0, hy0K, hy0max⟩ := hK_compact.exists_isMaxOn hK_nonempty hK_cont
    have hy0_ne : y0 ≠ e := by
      intro heq
      have hd0 : d ≤ dist y0 e := hy0K.2
      rw [heq, dist_self] at hd0
      linarith
    have hy0_neg : Vdot P e y0 < 0 := by
      have hle := Vdot_nonpos hP he (hK_int y0 hy0K)
      rcases lt_or_eq_of_le hle with hlt | heq
      · exact hlt
      · exact absurd (Vdot_eq_zero_iff hP he (hK_int y0 hy0K) heq) hy0_ne
    set eta : ℝ := -Vdot P e y0
    have heta : 0 < eta := by dsimp only [eta]; linarith
    have hanti : AntitoneOn (fun t => V P e (x t) + eta * t) (Set.Ici 0) := by
      apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici 0)
      · intro t ht
        have h1 := (hasDerivWithinAt_V_comp hP he.2 hx ht).continuousWithinAt
        have h2 : ContinuousWithinAt (fun s : ℝ => eta * s) (Set.Ici 0) t :=
          (continuous_const.mul continuous_id).continuousWithinAt
        exact h1.add h2
      · intro t ht
        rw [interior_Ici] at ht
        have h1 := hasDerivWithinAt_V_comp hP he.2 hx (Set.mem_Ici.mpr ht.le)
        have h2 : HasDerivWithinAt (fun s : ℝ => eta * s) eta (Set.Ici 0) t :=
          (((hasDerivAt_id t).const_mul eta).congr_deriv (by ring)).hasDerivWithinAt
        exact (h1.add h2).mono interior_subset
      · intro t ht
        rw [interior_Ici] at ht
        have hxtK : x t ∈ K := ⟨fun i _ => hbox t (Set.mem_Ici.mpr ht.le) i, hfar t ht.le⟩
        have hmax : Vdot P e (x t) ≤ Vdot P e y0 := hy0max hxtK
        dsimp only [eta]; linarith
    set T : ℝ := (V P e (x 0) + 1) / eta
    have hV0_nn : 0 ≤ V P e (x 0) := V_nonneg hP he.2 (hx.2 0 (Set.mem_Ici.mpr le_rfl))
    have hT_nn : 0 ≤ T := by dsimp only [T]; positivity
    have hle := hanti (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hT_nn) hT_nn
    have hetaT : eta * T = V P e (x 0) + 1 := by
      dsimp only [T]; field_simp [heta.ne']
    have hVT_nn : 0 ≤ V P e (x T) := V_nonneg hP he.2 (hx.2 T (Set.mem_Ici.mpr hT_nn))
    linarith
  obtain ⟨t0, ht0, hdist0⟩ := hex_t0
  refine ⟨t0, ?_⟩
  intro t ht
  have hshift := forwardSolution_shift hx ht0
  have h0 : dist ((fun s => x (t0 + s)) 0) e < d := by simpa using hdist0
  have hstay := hstab (fun s => x (t0 + s)) hshift h0 (t - t0) (Set.mem_Ici.mpr (by linarith))
  simpa [add_sub_cancel] using hstay

theorem proof : ∀ P : Params, P.Legal → 1 < R0 P →
    (∃! e : State, EndemicEq P e) ∧ ∀ e : State, EndemicEq P e → GloballyAsymptoticallyStable P e := by
  intro P hP hR
  refine ⟨endemicEq_existsUnique P hP hR, ?_⟩
  intro e he
  exact ⟨lyapunovStable_endemic hP he, globallyAttracting_endemic hP he⟩

end Bio.ross_macdonald_waning_immunity_global_stability

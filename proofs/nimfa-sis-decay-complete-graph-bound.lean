import Mathlib
import Statements.«nimfa-sis-decay-complete-graph-bound»

namespace Bio.nimfa_sis_decay_complete_graph_bound

open Topology Filter

lemma right_eventually_gt_of_deriv_pos {f : ℝ → ℝ} {L t0 : ℝ} (ht0 : 0 ≤ t0)
    (hd : HasDerivWithinAt f L (Set.Ici 0) t0) (hL : 0 < L) :
    ∀ᶠ s in 𝓝[>] t0, f t0 < f s := by
  have htend : Tendsto (slope f t0) (𝓝[>] t0) (𝓝 L) :=
    (hasDerivWithinAt_iff_tendsto_slope' (by simp)).mp
      (hd.mono (fun s hs => le_trans ht0 hs.le))
  have hev : ∀ᶠ s in 𝓝[>] t0, 0 < slope f t0 s := htend (Ioi_mem_nhds hL)
  filter_upwards [hev, self_mem_nhdsWithin] with s hslope hs
  rw [slope_def_field] at hslope
  have hst : t0 < s := hs
  rcases div_pos_iff.mp hslope with ⟨h, h2⟩ | ⟨h, h2⟩ <;> linarith [sub_pos.mpr hst]

lemma right_eventually_lt_of_deriv_neg {f : ℝ → ℝ} {L t0 : ℝ} (ht0 : 0 ≤ t0)
    (hd : HasDerivWithinAt f L (Set.Ici 0) t0) (hL : L < 0) :
    ∀ᶠ s in 𝓝[>] t0, f s < f t0 := by
  have h := right_eventually_gt_of_deriv_pos (f := fun t => -f t) (L := -L) ht0 hd.neg
    (by linarith)
  filter_upwards [h] with s hs
  linarith

lemma exists_Ioc_forall_of_eventually_gt {P : ℝ → Prop} {t0 T : ℝ}
    (h : ∀ᶠ u in 𝓝[>] t0, P u) (hT : t0 < T) :
    ∃ s, t0 < s ∧ s ≤ T ∧ ∀ u, t0 < u → u ≤ s → P u := by
  have hmem : {u | P u} ∈ 𝓝[Set.Ioi t0] t0 := h
  rw [Metric.mem_nhdsWithin_iff] at hmem
  obtain ⟨ε, hε, hsub⟩ := hmem
  have hδ : 0 < min ε (T - t0) := lt_min hε (sub_pos.mpr hT)
  refine ⟨t0 + min ε (T - t0) / 2, by linarith [min_le_right ε (T - t0)],
    by linarith [min_le_right ε (T - t0)], ?_⟩
  intro u hu1 hu2
  apply hsub
  refine ⟨?_, hu1⟩
  rw [Metric.mem_ball, Real.dist_eq, abs_of_pos (sub_pos.mpr hu1)]
  linarith [min_le_left ε (T - t0)]

lemma upper_barrier {f F : ℝ → ℝ}
    (hf : ∀ t, 0 ≤ t → HasDerivWithinAt f (F t) (Set.Ici 0) t)
    (hf0 : f 0 ≤ 1)
    (hF : ∀ t, 0 ≤ t → f t = 1 → F t < 0)
    {T : ℝ} (hT : 0 ≤ T) : f T ≤ 1 := by
  by_contra hgt
  push Not at hgt
  set S : Set ℝ := {s | s ∈ Set.Icc 0 T ∧ f s ≤ 1} with hSdef
  have h0S : (0 : ℝ) ∈ S := ⟨⟨le_rfl, hT⟩, hf0⟩
  have hSne : S.Nonempty := ⟨0, h0S⟩
  have hSbdd : BddAbove S := ⟨T, fun s hs => hs.1.2⟩
  set t0 := sSup S with ht0def
  have ht0le : t0 ≤ T := csSup_le hSne (fun s hs => hs.1.2)
  have ht0ge : 0 ≤ t0 := le_csSup hSbdd h0S
  have hf0le : f t0 ≤ 1 := by
    obtain ⟨u, huS, hu⟩ := mem_closure_iff_seq_limit.mp (csSup_mem_closure hSne hSbdd)
    have hlim : Tendsto (f ∘ u) atTop (𝓝 (f t0)) :=
      Tendsto.comp (hf t0 ht0ge).continuousWithinAt
        (tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within u hu
          (Filter.Eventually.of_forall (fun n => (huS n).1.1)))
    exact le_of_tendsto' hlim (fun n => (huS n).2)
  have ht0lt : t0 < T := by
    rcases ht0le.lt_or_eq with h | h
    · exact h
    · rw [h] at hf0le; linarith
  have hev : ∀ᶠ s in 𝓝[>] t0, f s < 1 := by
    rcases hf0le.lt_or_eq with h | h
    · exact (hf t0 ht0ge).continuousWithinAt.mono
        (fun s hs => le_trans ht0ge hs.le) (Iio_mem_nhds h)
    · filter_upwards [right_eventually_lt_of_deriv_neg ht0ge (hf t0 ht0ge)
        (hF t0 ht0ge h)] with s hs
      rwa [h] at hs
  obtain ⟨s, hs1, hs2, hs3⟩ := exists_Ioc_forall_of_eventually_gt hev ht0lt
  have hsle : s ≤ t0 := le_csSup hSbdd
    (show s ∈ S from ⟨⟨le_trans ht0ge hs1.le, hs2⟩, (hs3 s hs1 le_rfl).le⟩)
  linarith

lemma monotoneOn_exp_mul {u v : ℝ → ℝ} {c : ℝ}
    (hu : ∀ t, 0 ≤ t → HasDerivWithinAt u (-u t + c * (1 - u t) * v t) (Set.Ici 0) t)
    (hc : 0 ≤ c)
    {D : Set ℝ} (hD : Convex ℝ D) (hDsub : D ⊆ Set.Ici (0 : ℝ))
    (hgood : ∀ t ∈ D, 0 ≤ v t ∧ u t ≤ 1) :
    MonotoneOn (fun t => Real.exp t * u t) D := by
  have hg : ∀ t, 0 ≤ t → HasDerivWithinAt (fun t => Real.exp t * u t)
      (Real.exp t * (c * (1 - u t) * v t)) (Set.Ici 0) t := by
    intro t ht
    have hmul := (Real.hasDerivAt_exp t).hasDerivWithinAt.fun_mul (hu t ht)
    have heq : Real.exp t * (c * (1 - u t) * v t)
        = Real.exp t * u t + Real.exp t * (-u t + c * (1 - u t) * v t) := by ring
    rw [heq]; exact hmul
  refine monotoneOn_of_hasDerivWithinAt_nonneg hD
    (fun t ht => (hg t (hDsub ht)).continuousWithinAt.mono hDsub)
    (fun t ht => (hg t (hDsub (interior_subset ht))).mono (interior_subset.trans hDsub)) ?_
  intro t ht
  have h1 := hgood t (interior_subset ht)
  exact mul_nonneg (Real.exp_pos t).le
    (mul_nonneg (mul_nonneg hc (sub_nonneg.mpr h1.2)) h1.1)

lemma lt_one_of_antitone_exp {u v : ℝ → ℝ} {c : ℝ}
    (hu : ∀ t, 0 ≤ t → HasDerivWithinAt u (-u t + c * (1 - u t) * v t) (Set.Ici 0) t)
    (hc : 0 ≤ c) (hu0 : u 0 = 1)
    (huv : ∀ t, 0 ≤ t → 0 ≤ u t ∧ u t ≤ 1 ∧ 0 ≤ v t ∧ v t ≤ 1) :
    ∀ t, 0 < t → u t < 1 := by
  set lam : ℝ := c / (1 + c) with hlamdef
  have h1c : 0 < 1 + c := by linarith
  have hlam_eq : (1 + c) * lam = c := by
    rw [hlamdef, mul_comm (1 + c) (c / (1 + c)), div_mul_cancel₀ c (ne_of_gt h1c)]
  have hlam_lt : lam < 1 := by
    rw [hlamdef]; exact (div_lt_one h1c).mpr (by linarith)
  have hphi : ∀ t, 0 ≤ t →
      HasDerivWithinAt (fun t => Real.exp ((1 + c) * t) * (u t - lam))
        (Real.exp ((1 + c) * t) * (c * (1 - u t) * (v t - 1))) (Set.Ici 0) t := by
    intro t ht
    have hexp : HasDerivAt (fun t => Real.exp ((1 + c) * t))
        (Real.exp ((1 + c) * t) * (1 + c)) t := by
      simpa using ((hasDerivAt_id t).const_mul (1 + c)).exp
    have hmul := hexp.hasDerivWithinAt.fun_mul ((hu t ht).sub_const lam)
    have heq : Real.exp ((1 + c) * t) * (c * (1 - u t) * (v t - 1))
        = Real.exp ((1 + c) * t) * (1 + c) * (u t - lam)
          + Real.exp ((1 + c) * t) * (-u t + c * (1 - u t) * v t) := by
      linear_combination Real.exp ((1 + c) * t) * hlam_eq
    rw [heq]; exact hmul
  have hanti : AntitoneOn (fun t => Real.exp ((1 + c) * t) * (u t - lam))
      (Set.Ici 0) := by
    refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici 0)
      (fun t ht => (hphi t ht).continuousWithinAt)
      (fun t ht => (hphi t (interior_subset ht)).mono interior_subset) ?_
    intro t ht
    have hb := huv t (interior_subset ht)
    exact mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le
      (mul_nonpos_of_nonneg_of_nonpos
        (mul_nonneg hc (sub_nonneg.mpr hb.2.1)) (sub_nonpos.mpr hb.2.2.2))
  intro t ht
  have hle := hanti (show (0 : ℝ) ∈ Set.Ici 0 from by simp)
    (show t ∈ Set.Ici (0 : ℝ) from ht.le) ht.le
  simp [hu0] at hle
  have hle2 : u t - lam ≤ (1 - lam) / Real.exp ((1 + c) * t) := by
    rw [le_div_iff₀ (Real.exp_pos _), mul_comm]; exact hle
  have hdiv : (1 - lam) / Real.exp ((1 + c) * t) < 1 - lam :=
    div_lt_self (sub_pos.mpr hlam_lt) (Real.one_lt_exp_iff.mpr (mul_pos h1c ht))
  linarith

theorem box_bounds (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    (∀ t, 0 ≤ t → 0 ≤ x t ∧ x t ≤ 1 ∧ 0 ≤ y t ∧ y t ≤ 1) ∧
    (∀ t, 0 < t → 0 < x t ∧ x t < 1 ∧ 0 < y t ∧ y t < 1) := by
  set tau : ℝ := 1 / Real.sqrt ((a : ℝ) * (b : ℝ)) with htaudef
  have hApos : (0 : ℝ) < (a : ℝ) := by exact_mod_cast lt_of_lt_of_le one_pos ha
  have hBpos : (0 : ℝ) < (b : ℝ) := by exact_mod_cast lt_of_lt_of_le one_pos hb
  have htaupos : 0 < tau :=
    div_pos one_pos (Real.sqrt_pos.mpr (mul_pos hApos hBpos))
  have hcBnn : 0 ≤ tau * (b : ℝ) := mul_nonneg htaupos.le hBpos.le
  have hcAnn : 0 ≤ tau * (a : ℝ) := mul_nonneg htaupos.le hApos.le
  have hx_form : ∀ t, 0 ≤ t → HasDerivWithinAt x
      (-x t + (tau * (b : ℝ)) * (1 - x t) * y t) (Set.Ici 0) t :=
    fun t ht => by convert hx t ht using 1; ring
  have hy_form : ∀ t, 0 ≤ t → HasDerivWithinAt y
      (-y t + (tau * (a : ℝ)) * (1 - y t) * x t) (Set.Ici 0) t :=
    fun t ht => by convert hy t ht using 1; ring
  have hx_up : ∀ t, 0 ≤ t → x t ≤ 1 := fun t ht =>
    upper_barrier hx (by rw [hx0]) (fun s hs hxs => by rw [hxs]; simp) ht
  have hy_up : ∀ t, 0 ≤ t → y t ≤ 1 := fun t ht =>
    upper_barrier hy (by rw [hy0]) (fun s hs hys => by rw [hys]; simp) ht
  have hlower : ∀ t, 0 ≤ t → 0 ≤ x t ∧ 0 ≤ y t := by
    intro T hT
    by_contra hbad
    set S : Set ℝ := {s | s ∈ Set.Icc 0 T ∧
      ∀ u, 0 ≤ u → u ≤ s → 0 ≤ x u ∧ 0 ≤ y u} with hSdef
    have h0S : (0 : ℝ) ∈ S := ⟨⟨le_rfl, hT⟩, fun u hu0 hus => by
      rw [le_antisymm hus hu0, hx0, hy0]
      exact ⟨one_pos.le, one_pos.le⟩⟩
    have hSne : S.Nonempty := ⟨0, h0S⟩
    have hSbdd : BddAbove S := ⟨T, fun s hs => hs.1.2⟩
    set t0 := sSup S with ht0def
    have ht0_leT : t0 ≤ T := csSup_le hSne (fun s hs => hs.1.2)
    have ht0_ge0 : 0 ≤ t0 := le_csSup hSbdd h0S
    have hgood_lt : ∀ u, 0 ≤ u → u < t0 → 0 ≤ x u ∧ 0 ≤ y u := by
      intro u hu0 hu_lt
      obtain ⟨s, hsS, hus⟩ := exists_lt_of_lt_csSup hSne hu_lt
      exact hsS.2 u hu0 hus.le
    have hclosure : t0 ∈ closure S := csSup_mem_closure hSne hSbdd
    obtain ⟨w, hwS, hw_lim⟩ := mem_closure_iff_seq_limit.mp hclosure
    have hw_limIci : Tendsto w atTop (𝓝[Set.Ici 0] t0) :=
      tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within w hw_lim
        (Filter.Eventually.of_forall (fun n => (hwS n).1.1))
    have aux_ge : ∀ (f : ℝ → ℝ), Tendsto f (𝓝[Set.Ici 0] t0) (𝓝 (f t0)) →
        (∀ n, 0 ≤ f (w n)) → 0 ≤ f t0 :=
      fun f hf hnn => ge_of_tendsto' (hf.comp hw_limIci) hnn
    have hx_t0_ge : 0 ≤ x t0 := aux_ge x (hx t0 ht0_ge0).continuousWithinAt
      (fun n => ((hwS n).2 (w n) (hwS n).1.1 le_rfl).1)
    have hy_t0_ge : 0 ≤ y t0 := aux_ge y (hy t0 ht0_ge0).continuousWithinAt
      (fun n => ((hwS n).2 (w n) (hwS n).1.1 le_rfl).2)
    have hgood_le : ∀ u, 0 ≤ u → u ≤ t0 → 0 ≤ x u ∧ 0 ≤ y u := by
      intro u hu0 hu_le
      rcases lt_or_eq_of_le hu_le with h | h
      · exact hgood_lt u hu0 h
      · rw [h]
        exact ⟨hx_t0_ge, hy_t0_ge⟩
    have ht0_ltT : t0 < T :=
      lt_of_le_of_ne ht0_leT (fun h => hbad (hgood_le T hT h.ge))
    have hext_contra : (∀ᶠ u in 𝓝[>] t0, 0 < x u ∧ 0 < y u) → False := by
      intro hev
      obtain ⟨s, hs1, hs2, hs3⟩ := exists_Ioc_forall_of_eventually_gt hev ht0_ltT
      have hsS : s ∈ S := by
        refine ⟨⟨le_trans ht0_ge0 hs1.le, hs2⟩, ?_⟩
        intro u hu0 hus
        by_cases h : u ≤ t0
        · exact hgood_le u hu0 h
        · have hpos := hs3 u (not_le.mp h) hus
          exact ⟨hpos.1.le, hpos.2.le⟩
      have hs_le : s ≤ t0 := le_csSup hSbdd hsS
      linarith
    have hcorner_contra : x t0 = 0 ∧ y t0 = 0 → False := by
      rintro ⟨hxz, hyz⟩
      have hmono := monotoneOn_exp_mul hx_form hcBnn (convex_Icc 0 t0)
        (fun s hs => hs.1)
        (fun s hs => ⟨(hgood_le s hs.1 hs.2).2, hx_up s hs.1⟩)
      have hle := hmono (show (0 : ℝ) ∈ Set.Icc 0 t0 from ⟨le_rfl, ht0_ge0⟩)
        (show t0 ∈ Set.Icc (0 : ℝ) t0 from ⟨ht0_ge0, le_rfl⟩) ht0_ge0
      simp only [hx0, hxz, Real.exp_zero, one_mul, mul_zero] at hle
      norm_num at hle
    have hIoi_sub : Set.Ioi t0 ⊆ Set.Ici (0 : ℝ) :=
      fun s hs => le_trans ht0_ge0 hs.le
    have hxcont : Tendsto x (𝓝[>] t0) (𝓝 (x t0)) :=
      (hx t0 ht0_ge0).continuousWithinAt.mono hIoi_sub
    have hycont : Tendsto y (𝓝[>] t0) (𝓝 (y t0)) :=
      (hy t0 ht0_ge0).continuousWithinAt.mono hIoi_sub
    have aux_ev : ∀ (f g : ℝ → ℝ), (∀ᶠ u in 𝓝[>] t0, 0 < f u) →
        Tendsto g (𝓝[>] t0) (𝓝 (g t0)) → 0 < g t0 →
        ∀ᶠ u in 𝓝[>] t0, 0 < f u ∧ 0 < g u :=
      fun f g hf hg hg0 => hf.and (hg (Ioi_mem_nhds hg0))
    by_cases hxpos : 0 < x t0
    · by_cases hypos : 0 < y t0
      · exact hext_contra (aux_ev x y (hxcont (Ioi_mem_nhds hxpos)) hycont hypos)
      · have hyz : y t0 = 0 := le_antisymm (le_of_not_gt hypos) hy_t0_ge
        exact hext_contra ((aux_ev y x (by
          simpa [hyz] using right_eventually_gt_of_deriv_pos ht0_ge0 (hy t0 ht0_ge0)
            (by simpa [hyz] using mul_pos (mul_pos htaupos hApos) hxpos))
          hxcont hxpos).mono fun s hs => ⟨hs.2, hs.1⟩)
    · have hxz : x t0 = 0 := le_antisymm (le_of_not_gt hxpos) hx_t0_ge
      by_cases hypos : 0 < y t0
      · exact hext_contra (aux_ev x y (by
          simpa [hxz] using right_eventually_gt_of_deriv_pos ht0_ge0 (hx t0 ht0_ge0)
            (by simpa [hxz] using mul_pos (mul_pos htaupos hBpos) hypos))
          hycont hypos)
      · have hyz : y t0 = 0 := le_antisymm (le_of_not_gt hypos) hy_t0_ge
        exact hcorner_contra ⟨hxz, hyz⟩
  have hx_nonneg : ∀ t, 0 ≤ t → 0 ≤ x t ∧ x t ≤ 1 ∧ 0 ≤ y t ∧ y t ≤ 1 :=
    fun t ht => ⟨(hlower t ht).1, hx_up t ht, (hlower t ht).2, hy_up t ht⟩
  have aux_pos : ∀ (f : ℝ → ℝ), f 0 = 1 →
      MonotoneOn (fun t => Real.exp t * f t) (Set.Ici 0) →
      ∀ t, 0 < t → 0 < f t := by
    intro f hf0 hmono t ht
    have hle := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr ht.le) ht.le
    simp only [hf0, Real.exp_zero, one_mul] at hle
    by_contra hnot
    push_neg at hnot
    have hnp := mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos t).le hnot
    linarith
  exact ⟨hx_nonneg, fun t ht => ⟨aux_pos x hx0
      (monotoneOn_exp_mul hx_form hcBnn (convex_Ici 0) (Set.Subset.refl _)
        (fun s hs => ⟨(hlower s hs).2, hx_up s hs⟩)) t ht,
    lt_one_of_antitone_exp hx_form hcBnn hx0 hx_nonneg t ht,
    aux_pos y hy0
      (monotoneOn_exp_mul hy_form hcAnn (convex_Ici 0) (Set.Subset.refl _)
        (fun s hs => ⟨(hlower s hs).1, hy_up s hs⟩)) t ht,
    lt_one_of_antitone_exp hy_form hcAnn hy0
      (fun t ht => ⟨(hlower t ht).2, hy_up t ht, (hlower t ht).1, hx_up t ht⟩) t ht⟩⟩
theorem aux_p3 {a b : ℕ} (ha : 1 ≤ a) (hb : 1 ≤ b) :
    0 < (a : ℝ) ∧ 0 < (b : ℝ) :=
  ⟨by exact_mod_cast ha,by exact_mod_cast hb⟩

theorem aux_s3 {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :
    Real.sqrt p ≠ 0 ∧ Real.sqrt q ≠ 0 ∧ Real.sqrt p + Real.sqrt q ≠ 0 :=
  ⟨ne_of_gt (Real.sqrt_pos.mpr hp),ne_of_gt (Real.sqrt_pos.mpr hq),
    ne_of_gt (add_pos (Real.sqrt_pos.mpr hp) (Real.sqrt_pos.mpr hq))⟩

theorem tau_pos (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    0 < 1 / Real.sqrt ((a : ℝ) * (b : ℝ)) := by
  obtain ⟨hA0,hB0⟩:=aux_p3 ha hb
  exact one_div_pos.mpr (Real.sqrt_pos.mpr (mul_pos hA0 hB0))

theorem tau_sq (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    (1 / Real.sqrt ((a : ℝ) * (b : ℝ)))^2 * ((a : ℝ) * (b : ℝ)) = 1 := by
  obtain ⟨hA0,hB0⟩:=aux_p3 ha hb
  have hAB:=mul_pos hA0 hB0
  rw [one_div,inv_pow,Real.sq_sqrt (le_of_lt hAB)]
  exact inv_mul_cancel₀ (ne_of_gt hAB)

theorem alpha_mul (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    (Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * (b : ℝ)
      * (1 / Real.sqrt ((a : ℝ) * (b : ℝ)))
      = Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ)) := by
  obtain ⟨hA0,hB0⟩:=aux_p3 ha hb
  obtain ⟨hp0,hq0,hS0⟩:=aux_s3 hA0 hB0
  rw [Real.sqrt_mul (le_of_lt hA0)]
  field_simp [hp0,hq0,hS0]
  linear_combination -(Real.sq_sqrt (le_of_lt hB0))

theorem beta_mul (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    (Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * (a : ℝ)
      * (1 / Real.sqrt ((a : ℝ) * (b : ℝ)))
      = Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ)) := by
  obtain ⟨hA0,hB0⟩:=aux_p3 ha hb
  obtain ⟨hp0,hq0,hS0⟩:=aux_s3 hA0 hB0
  rw [Real.sqrt_mul (le_of_lt hA0)]
  field_simp [hp0,hq0,hS0]
  linear_combination -(Real.sq_sqrt (le_of_lt hA0))

theorem z_hasDeriv (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt
      (fun t => (Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * x t
        + (Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * y t)
      (-(x t * y t)) (Set.Ici 0) t := by
  obtain ⟨hA0,hB0⟩:=aux_p3 ha hb
  obtain ⟨_,_,hS0⟩:=aux_s3 hA0 hB0
  have hab : Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))
      + Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ)) = 1 := by
    rw [← add_div]; exact div_self hS0
  have e1 := alpha_mul a b ha hb x y hx0 hy0 hx hy
  have e2 := beta_mul a b ha hb x y hx0 hy0 hx hy
  intro t ht
  refine (((hx t ht).const_mul _).add ((hy t ht).const_mul _)).congr_deriv ?_
  linear_combination (y t - x t * y t) * e1 + (x t - x t * y t) * e2
    - (x t * y t) * hab

theorem w1_hasDeriv (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt (fun t => y t - x t)
      (-(y t - x t)
        + (1 / Real.sqrt ((a : ℝ) * (b : ℝ)))
          * ((a : ℝ) * x t - (b : ℝ) * y t)
        - (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * ((a : ℝ) - (b : ℝ)) * (x t * y t))
      (Set.Ici 0) t := by
  intro t ht
  refine ((hy t ht).sub (hx t ht)).congr_deriv ?_
  ring

theorem w2_hasDeriv (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt
      (fun t => (a : ℝ) * x t - (b : ℝ) * y t)
      (-((a : ℝ) * x t - (b : ℝ) * y t)
        + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * ((a : ℝ) * (b : ℝ)) * (y t - x t))
      (Set.Ici 0) t := by
  intro t ht
  refine (((hx t ht).const_mul _).sub ((hy t ht).const_mul _)).congr_deriv ?_
  ring

theorem xy_sub_z_sq (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    ∀ t : ℝ, x t * y t
      - ((Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * x t
        + (Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * y t)^2
      = (y t - x t) * ((a : ℝ) * x t - (b : ℝ) * y t)
        / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))^2 := by
  obtain ⟨hA0,hB0⟩:=aux_p3 ha hb
  obtain ⟨_,_,hS0⟩:=aux_s3 hA0 hB0
  intro t
  field_simp [hS0]
  ring_nf
  rw [Real.sq_sqrt (le_of_lt hA0),Real.sq_sqrt (le_of_lt hB0)]

theorem z_sub_mean (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    ∀ t : ℝ, ((Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * x t
        + (Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * y t)
      - ((a : ℝ) * x t + (b : ℝ) * y t) / ((a : ℝ) + (b : ℝ))
      = ((a : ℝ) / ((a : ℝ) + (b : ℝ))
        - Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ)))
        * (y t - x t) := by
  obtain ⟨hA0,hB0⟩:=aux_p3 ha hb
  obtain ⟨_,_,hS0⟩:=aux_s3 hA0 hB0
  have hAB0 := ne_of_gt (add_pos hA0 hB0)
  intro t
  field_simp [hS0,hAB0]
  ring

theorem alpha_m_sub_nonneg (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t)
    (hba : (b : ℝ) ≤ (a : ℝ)) :
    0 ≤ (a : ℝ) / ((a : ℝ) + (b : ℝ))
      - Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ)) := by
  obtain ⟨hA0,hB0⟩:=aux_p3 ha hb
  obtain ⟨_,_,hS0⟩:=aux_s3 hA0 hB0
  have hAB0 := ne_of_gt (add_pos hA0 hB0)
  have hpq := Real.sqrt_le_sqrt hba
  have hp2 := Real.sq_sqrt (le_of_lt hA0)
  have hq2 := Real.sq_sqrt (le_of_lt hB0)
  have hnum : (0 : ℝ) ≤ (a : ℝ) * Real.sqrt (b : ℝ) - (b : ℝ) * Real.sqrt (a : ℝ) := by
    have he : (a : ℝ) * Real.sqrt (b : ℝ) - (b : ℝ) * Real.sqrt (a : ℝ)
        = Real.sqrt (a : ℝ) * Real.sqrt (b : ℝ) * (Real.sqrt (a : ℝ) - Real.sqrt (b : ℝ)) := by
      linear_combination (-(Real.sqrt (b : ℝ))) * hp2 + Real.sqrt (a : ℝ) * hq2
    rw [he]
    exact mul_nonneg (mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)) (sub_nonneg.mpr hpq)
  have hden : (0 : ℝ) < ((a : ℝ) + (b : ℝ)) * (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ)) :=
    mul_pos (add_pos hA0 hB0) (add_pos (Real.sqrt_pos.mpr hA0) (Real.sqrt_pos.mpr hB0))
  have he2 : (a : ℝ) / ((a : ℝ) + (b : ℝ))
        - Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))
      = ((a : ℝ) * Real.sqrt (b : ℝ) - (b : ℝ) * Real.sqrt (a : ℝ))
        / (((a : ℝ) + (b : ℝ)) * (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) := by
    field_simp [hS0,hAB0]
    ring
  rw [he2]
  exact div_nonneg hnum (le_of_lt hden)
theorem w1_derivWithin_zero (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    derivWithin (fun t => y t - x t) (Set.Ici 0) 0 = 0 := by
  rw [(w1_hasDeriv a b ha hb x y hx0 hy0 hx hy 0 le_rfl).derivWithin
    (uniqueDiffWithinAt_Ici 0), hx0, hy0]
  ring

theorem w1_second_derivWithin_zero (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t) :
    HasDerivWithinAt (derivWithin (fun t => y t - x t) (Set.Ici 0))
      ((1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * ((a : ℝ) - (b : ℝ)))
      (Set.Ici 0) 0 := by
  refine (((((hy 0 le_rfl).sub (hx 0 le_rfl)).neg.add
    ((((hx 0 le_rfl).const_mul (a : ℝ)).sub ((hy 0 le_rfl).const_mul (b : ℝ))).const_mul
      (1 / Real.sqrt ((a : ℝ) * (b : ℝ))))).sub
    (((hx 0 le_rfl).mul (hy 0 le_rfl)).const_mul
      ((1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * ((a : ℝ) - (b : ℝ))))).congr_deriv ?_).congr_of_eventuallyEq ?_ ?_
  · simp only [hx0, hy0]
    ring
  · filter_upwards [self_mem_nhdsWithin] with t ht
    have ht0 : 0 ≤ t := ht
    refine (w1_hasDeriv a b ha hb x y hx0 hy0 hx hy t ht0).derivWithin ?_
    rcases ht0.eq_or_lt with rfl | h
    · exact uniqueDiffWithinAt_Ici 0
    · exact (isOpen_Ioi.uniqueDiffWithinAt h).mono Set.Ioi_subset_Ici_self
  · exact (w1_hasDeriv a b ha hb x y hx0 hy0 hx hy 0 le_rfl).derivWithin
      (uniqueDiffWithinAt_Ici 0)

theorem aux_pos (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) :
    0 < (a : ℝ) ∧ 0 < (b : ℝ) ∧ 0 < (a : ℝ) * (b : ℝ) ∧
      0 < Real.sqrt ((a : ℝ) * (b : ℝ)) ∧
      0 < 1 / Real.sqrt ((a : ℝ) * (b : ℝ)) ∧
      0 < Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ) := by
  have hA : 0 < (a : ℝ) := Nat.cast_pos.mpr ha
  have hB : 0 < (b : ℝ) := Nat.cast_pos.mpr hb
  have hs := Real.sqrt_pos.mpr (mul_pos hA hB)
  exact ⟨hA, hB, mul_pos hA hB, hs, one_div_pos.mpr hs,
    add_pos (Real.sqrt_pos.mpr hA) (Real.sqrt_pos.mpr hB)⟩

theorem aux_tau_mul (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) :
    (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * ((a : ℝ) * (b : ℝ)) =
      Real.sqrt ((a : ℝ) * (b : ℝ)) := by
  obtain ⟨-, -, hAB, hs, -, -⟩ := aux_pos a b ha hb
  nth_rewrite 2 [← Real.mul_self_sqrt hAB.le]
  rw [one_div, ← mul_assoc, inv_mul_cancel₀ hs.ne', one_mul]
theorem w1_nonneg (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t)
    (hab : (b : ℝ) ≤ (a : ℝ)) :
    ∀ t : ℝ, 0 ≤ t → 0 ≤ y t - x t := by
  obtain ⟨hA, hB, hAB, hspos, hτpos, hSpos⟩ := aux_pos a b ha hb
  have hw1 := w1_hasDeriv a b ha hb x y hx0 hy0 hx hy
  have hbox := (box_bounds a b ha hb x y hx0 hy0 hx hy).1
  have hfderiv : ∀ u : ℝ, 0 ≤ u → HasDerivWithinAt
      (fun t => Real.exp ((1 + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (b : ℝ)) * t) * (y t - x t))
      (Real.exp ((1 + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (b : ℝ)) * u) *
        ((1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * ((a : ℝ) - (b : ℝ)) * x u * (1 - y u)))
      (Set.Ici 0) u := by
    intro u hu
    have hexp : HasDerivWithinAt
        (fun t => Real.exp ((1 + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (b : ℝ)) * t))
        (Real.exp ((1 + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (b : ℝ)) * u) *
          (1 + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (b : ℝ))) (Set.Ici 0) u := by
      have h1 : HasDerivAt (fun t => (1 + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (b : ℝ)) * t)
          (1 + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (b : ℝ)) u := by
        simpa using (hasDerivAt_id u).const_mul _
      exact h1.exp.hasDerivWithinAt
    refine (hexp.mul (hw1 u hu)).congr_deriv ?_
    ring
  have hfcont : ContinuousOn
      (fun t => Real.exp ((1 + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (b : ℝ)) * t) * (y t - x t))
      (Set.Ici 0) := fun u hu => (hfderiv u hu).continuousWithinAt
  have hmono : MonotoneOn
      (fun t => Real.exp ((1 + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (b : ℝ)) * t) * (y t - x t))
      (Set.Ici 0) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0) hfcont
    · intro u hu
      rw [interior_Ici] at hu ⊢
      exact (hfderiv u (le_of_lt hu)).mono Set.Ioi_subset_Ici_self
    · intro u hu
      rw [interior_Ici] at hu
      have hb1 := hbox u (le_of_lt hu)
      exact mul_nonneg (Real.exp_pos _).le
        (mul_nonneg (mul_nonneg (mul_nonneg hτpos.le (sub_nonneg.mpr hab)) hb1.1)
          (sub_nonneg.mpr hb1.2.2.2))
  intro t ht
  have h1 := hmono (Set.mem_Ici.mpr (le_refl 0)) (Set.mem_Ici.mpr ht) ht
  simp only [hx0, hy0] at h1
  simp at h1
  exact nonneg_of_mul_nonneg_right h1 (Real.exp_pos _)

theorem aux_mono {f g : ℝ → ℝ}
    (hf : ∀ u : ℝ, 0 ≤ u → HasDerivWithinAt f (g u) (Set.Ici 0) u)
    (hg : ∀ u : ℝ, 0 < u → 0 ≤ g u) : MonotoneOn f (Set.Ici 0) := by
  apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
    (fun u hu => (hf u hu).continuousWithinAt)
  · intro u hu
    rw [interior_Ici] at hu ⊢
    exact (hf u hu.le).mono Set.Ioi_subset_Ici_self
  · intro u hu
    rw [interior_Ici] at hu
    exact hg u hu

theorem aux_z_le {α β : ℝ} {x y : ℝ → ℝ}
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hzder : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt (fun t => α * x t + β * y t)
      (-(x t * y t)) (Set.Ici 0) t)
    (hzpos : ∀ t : ℝ, 0 ≤ t → 0 < α * x t + β * y t)
    (hsum : α + β = 1)
    (hdiff : ∀ t : ℝ, 0 < t → (α * x t + β * y t) ^ 2 ≤ x t * y t) :
    ∀ t : ℝ, 0 ≤ t → α * x t + β * y t ≤ 1 / (1 + t) := by
  have hhderiv : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt
      (fun t => (α * x t + β * y t)⁻¹ - t)
      ((x t * y t) / (α * x t + β * y t) ^ 2 - 1) (Set.Ici 0) t := by
    intro t ht
    have hsub := ((hzder t ht).inv (ne_of_gt (hzpos t ht))).sub
      (hasDerivAt_id' t).hasDerivWithinAt
    refine hsub.congr_deriv ?_
    ring
  have hmono : MonotoneOn (fun t => (α * x t + β * y t)⁻¹ - t) (Set.Ici 0) :=
    aux_mono hhderiv (by
      intro u hu
      have hz2 : (0 : ℝ) < (α * x u + β * y u) ^ 2 :=
        pow_pos (hzpos u hu.le) 2
      have hge : (1 : ℝ) ≤ (x u * y u) / (α * x u + β * y u) ^ 2 := by
        rw [le_div_iff₀ hz2]
        linarith [hdiff u hu]
      linarith)
  intro t ht
  have hge := hmono (Set.mem_Ici.mpr (le_refl 0)) (Set.mem_Ici.mpr ht) ht
  have hz0 : α * x 0 + β * y 0 = 1 := by
    rw [hx0, hy0, mul_one, mul_one]
    exact hsum
  dsimp only at hge
  rw [hz0] at hge
  simp only [inv_one, sub_zero] at hge
  have hinv := (inv_le_inv₀ (inv_pos.mpr (hzpos t ht))
    (by linarith : (0 : ℝ) < 1 + t)).mpr
    (by linarith : 1 + t ≤ (α * x t + β * y t)⁻¹)
  rw [inv_inv] at hinv
  rw [one_div]
  exact hinv

theorem w2_nonneg (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t)
    (hab : (b : ℝ) ≤ (a : ℝ)) :
    ∀ t : ℝ, 0 ≤ t → 0 ≤ (a : ℝ) * x t - (b : ℝ) * y t := by
  obtain ⟨hA, hB, hAB, hspos, hτpos, hSpos⟩ := aux_pos a b ha hb
  have hw2 := w2_hasDeriv a b ha hb x y hx0 hy0 hx hy
  have hfderiv : ∀ u : ℝ, 0 ≤ u → HasDerivWithinAt
      (fun t => Real.exp t * ((a : ℝ) * x t - (b : ℝ) * y t))
      (Real.exp u * ((1 / Real.sqrt ((a : ℝ) * (b : ℝ)))
        * ((a : ℝ) * (b : ℝ)) * (y u - x u))) (Set.Ici 0) u := by
    intro u hu
    exact ((Real.hasDerivAt_exp u).hasDerivWithinAt.mul
      (hw2 u hu)).congr_deriv (by ring)
  have hmono := aux_mono hfderiv (by
    intro u hu
    exact mul_nonneg (Real.exp_pos u).le
      (mul_nonneg (mul_nonneg hτpos.le hAB.le)
        (w1_nonneg a b ha hb x y hx0 hy0 hx hy hab u hu.le)))
  intro t ht
  have hge := hmono (Set.mem_Ici.mpr (le_refl 0)) (Set.mem_Ici.mpr ht) ht
  simp only [hx0, hy0, mul_one, Real.exp_zero, one_mul] at hge
  exact nonneg_of_mul_nonneg_right (le_trans (sub_nonneg.mpr hab) hge)
    (Real.exp_pos t)

theorem z_le (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t)
    (hab : (b : ℝ) ≤ (a : ℝ)) :
    ∀ t : ℝ, 0 ≤ t →
      (Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * x t +
        (Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * y t ≤
      1 / (1 + t) := by
  obtain ⟨hA, hB, hAB, hspos, hτpos, hSpos⟩ := aux_pos a b ha hb
  have hα : 0 < Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ)) :=
    div_pos (Real.sqrt_pos.mpr hA) hSpos
  have hβ : 0 < Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ)) :=
    div_pos (Real.sqrt_pos.mpr hB) hSpos
  have hsum : Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))
      + Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ)) = 1 := by
    rw [← add_div]
    exact div_self (ne_of_gt hSpos)
  have hzpos : ∀ t : ℝ, 0 ≤ t → 0 <
      (Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * x t +
        (Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * y t := by
    intro t ht
    rcases ht.eq_or_lt with h0 | h0
    · rw [← h0, hx0, hy0, mul_one, mul_one]
      linarith [hsum]
    · have hb1 := (box_bounds a b ha hb x y hx0 hy0 hx hy).2 t h0
      exact add_pos (mul_pos hα hb1.1) (mul_pos hβ hb1.2.2.1)
  have hdiff : ∀ t : ℝ, 0 < t →
      ((Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * x t +
        (Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * y t) ^ 2
      ≤ x t * y t := by
    intro t ht
    have hnn : (0 : ℝ) ≤ x t * y t -
        ((Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * x t +
          (Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * y t) ^ 2 := by
      rw [xy_sub_z_sq a b ha hb x y hx0 hy0 hx hy t]
      exact div_nonneg
        (mul_nonneg (w1_nonneg a b ha hb x y hx0 hy0 hx hy hab t ht.le)
          (w2_nonneg a b ha hb x y hx0 hy0 hx hy hab t ht.le))
        (le_of_lt (pow_pos hSpos 2))
    linarith
  exact aux_z_le hx0 hy0 (z_hasDeriv a b ha hb x y hx0 hy0 hx hy) hzpos hsum hdiff

theorem mean_le_z (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
      (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
      (Set.Ici 0) t)
    (hab : (b : ℝ) ≤ (a : ℝ)) :
    ∀ t : ℝ, 0 ≤ t →
      ((a : ℝ) * x t + (b : ℝ) * y t) / ((a : ℝ) + (b : ℝ)) ≤
      (Real.sqrt (a : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * x t +
        (Real.sqrt (b : ℝ) / (Real.sqrt (a : ℝ) + Real.sqrt (b : ℝ))) * y t := by
  intro t ht
  have hnn := mul_nonneg (alpha_m_sub_nonneg a b ha hb x y hx0 hy0 hx hy hab)
    (w1_nonneg a b ha hb x y hx0 hy0 hx hy hab t ht)
  have h := z_sub_mean a b ha hb x y hx0 hy0 hx hy t
  linarith

theorem nimfa_mean_le_of_le (a b : ℕ) (ha : 1 ≤ a) (hb : 1 ≤ b) (x y : ℝ → ℝ)
    (hx0 : x 0 = 1) (hy0 : y 0 = 1)
    (hx : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt x
      (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t) (Set.Ici 0) t)
    (hy : ∀ t : ℝ, 0 ≤ t → HasDerivWithinAt y
      (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t) (Set.Ici 0) t)
    (hab : (b : ℝ) ≤ (a : ℝ)) :
    ∀ t : ℝ, 0 ≤ t → ((a : ℝ) * x t + (b : ℝ) * y t) / ((a : ℝ) + (b : ℝ)) ≤ 1 / (1 + t) :=
  fun t ht => (mean_le_z a b ha hb x y hx0 hy0 hx hy hab t ht).trans
    (z_le a b ha hb x y hx0 hy0 hx hy hab t ht)

theorem statement_proof_body :
    ∀ (a b : ℕ), 1 ≤ a → 1 ≤ b →
      ∀ x y : ℝ → ℝ,
        x 0 = 1 →
        y 0 = 1 →
        (∀ t : ℝ, 0 ≤ t →
          HasDerivWithinAt x
            (-x t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - x t) * (b : ℝ) * y t)
            (Set.Ici 0) t) →
        (∀ t : ℝ, 0 ≤ t →
          HasDerivWithinAt y
            (-y t + (1 / Real.sqrt ((a : ℝ) * (b : ℝ))) * (1 - y t) * (a : ℝ) * x t)
            (Set.Ici 0) t) →
        ∀ t : ℝ, 0 ≤ t →
          ((a : ℝ) * x t + (b : ℝ) * y t) / ((a : ℝ) + (b : ℝ)) ≤ 1 / (1 + t) := by
  intro a b ha hb x y hx0 hy0 hx hy
  rcases le_total (b : ℝ) (a : ℝ) with hab | hab
  · exact nimfa_mean_le_of_le a b ha hb x y hx0 hy0 hx hy hab
  · intro t ht
    rw [add_comm ((a : ℝ) * x t) ((b : ℝ) * y t), add_comm (a : ℝ) (b : ℝ)]
    exact nimfa_mean_le_of_le b a hb ha y x hy0 hx0
      (fun t ht => by rw [mul_comm (b : ℝ) (a : ℝ)]; exact hy t ht)
      (fun t ht => by rw [mul_comm (b : ℝ) (a : ℝ)]; exact hx t ht) hab t ht

theorem proof : type_of% @Bio.nimfa_sis_decay_complete_graph_bound.statement :=
  statement_proof_body

end Bio.nimfa_sis_decay_complete_graph_bound

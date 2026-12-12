import Mathlib
import Statements.«oncolytic-virotherapy-abernathy-conjecture»

/-!
# Proof of conjecture (a) of AAS 2020 at N = 7

Assembled from the modules of the attempt (see the attempt log). Outline:
positivity and nonnegativity of solutions; an absorbing region reached in finite time (cuts C0, C1, C2, C5, C6
and a ten-step iteration of the bound on Z = I + γE²/(2c)); a Lyapunov function W = Vol(U) + sᵀQs, whose
derivative satisfies -W' ≥ (τ/2)·Y on the region by an exact sum-of-squares certificate checked by `ring`;
Y is Lipschitz along the solution, hence Y → 0 and every coordinate converges to the equilibrium.
-/

-- ===== module Eventually =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- If `f` has right derivative `f'` on `[0,∞)` and `f' ≤ -δ` wherever `f ≥ b` (`δ > 0`), then
eventually `f ≤ b` for good. -/
theorem eventually_le_of_deriv_neg {f f' : ℝ → ℝ} {b δ : ℝ} (hδ : 0 < δ)
    (hf : ∀ t, 0 ≤ t → HasDerivWithinAt f (f' t) (Ici 0) t)
    (hneg : ∀ t, 0 ≤ t → b ≤ f t → f' t ≤ -δ) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → f t ≤ b := by
  have hc : ContinuousOn f (Ici 0) := fun t ht => (hf t ht).continuousWithinAt
  have hd : ∀ x, 0 ≤ x → HasDerivWithinAt f (f' x) (Ici x) x :=
    fun x hx => (hf x hx).mono (Ici_subset_Ici.mpr hx)
  -- Part 1: once at or below `b`, stays there.
  have stay : ∀ t0, 0 ≤ t0 → f t0 ≤ b → ∀ t1, t0 ≤ t1 → f t1 ≤ b := by
    intro t0 ht0 hb t1 ht01
    by_contra hgt
    rw [not_le] at hgt
    set S := {t ∈ Icc t0 t1 | f t ≤ b} with hS
    have hSc : IsClosed S := by
      have := (hc.mono (Icc_subset_Ici_self.trans (Ici_subset_Ici.mpr ht0) :
        Icc t0 t1 ⊆ Ici 0)).preimage_isClosed_of_isClosed isClosed_Icc (isClosed_Iic (a := b))
      convert this using 1
      ext t; simp [hS]
    have hSne : S.Nonempty := ⟨t0, ⟨le_refl _, ht01⟩, hb⟩
    have hSbdd : BddAbove S := ⟨t1, fun t ht => ht.1.2⟩
    set s := sSup S
    have hsS : s ∈ S := hSc.csSup_mem hSne hSbdd
    have hs1 : s < t1 := lt_of_le_of_ne hsS.1.2 (fun h => by rw [← h] at hgt; exact absurd hsS.2 (not_le.mpr hgt))
    have above : ∀ t ∈ Ioc s t1, b < f t := by
      intro t ht
      by_contra h; rw [not_lt] at h
      have : t ∈ S := ⟨⟨le_trans hsS.1.1 ht.1.le, ht.2⟩, h⟩
      exact absurd (le_csSup hSbdd this) (not_le.mpr ht.1)
    -- on [s, t1], f - f s has derivative ≤ 0
    have hs0 : 0 ≤ s := le_trans ht0 hsS.1.1
    have g := le_gronwallBound_of_liminf_deriv_right_le (f := fun t => f t - f s) (f' := f')
      (δ := 0) (K := 0) (ε := 0) (a := s) (b := t1)
      ((hc.mono (Icc_subset_Ici_self.trans (Ici_subset_Ici.mpr hs0))).sub continuousOn_const)
      (fun x hx r hr => ((hd x (le_trans hs0 hx.1)).sub_const (f s)).liminf_right_slope_le hr)
      (by simp)
      (by
        intro x hx
        have hbx : b ≤ f x := by
          rcases eq_or_lt_of_le hx.1 with h | h
          · rw [← h]
            by_contra hlt; rw [not_le] at hlt
            have hcw : ContinuousWithinAt f (Ioc s t1) s :=
              ((hd s hs0).continuousWithinAt).mono (Ioc_subset_Ioi_self.trans Ioi_subset_Ici_self)
            have hne : (𝓝[Ioc s t1] s).NeBot := by
              rw [← mem_closure_iff_nhdsWithin_neBot, closure_Ioc hs1.ne]; exact ⟨le_refl _, hs1.le⟩
            have : b ≤ f s := ge_of_tendsto hcw (eventually_nhdsWithin_of_forall
              (fun t ht => (above t ht).le))
            exact absurd this (not_le.mpr hlt)
          · exact (above x ⟨h, hx.2.le⟩).le
        have := hneg x (le_trans hs0 hx.1) hbx
        simp only [zero_mul, add_zero]; linarith)
      t1 ⟨hs1.le, le_refl _⟩
    simp [gronwallBound_ε0_δ0] at g
    linarith [hsS.2]
  -- Part 2: f reaches `b` before time `T`.
  refine ⟨max 0 ((f 0 - b) / δ + 1), le_max_left _ _, ?_⟩
  set T := max 0 ((f 0 - b) / δ + 1)
  have reach : ∃ t0, 0 ≤ t0 ∧ t0 ≤ T ∧ f t0 ≤ b := by
    by_contra hno
    push Not at hno
    have hT0 : 0 ≤ T := le_max_left _ _
    have g := le_gronwallBound_of_liminf_deriv_right_le (f := f) (f' := f')
      (δ := f 0) (K := 0) (ε := -δ) (a := 0) (b := T)
      (hc.mono Icc_subset_Ici_self)
      (fun x hx r hr => (hd x hx.1).liminf_right_slope_le hr) (le_refl _)
      (by
        intro x hx
        have := hneg x hx.1 (hno x hx.1 hx.2.le).le
        simp only [zero_mul, zero_add]; linarith)
      T ⟨hT0, le_refl _⟩
    rw [gronwallBound_K0] at g
    have h1 := hno T hT0 (le_refl _)
    have h2 : (f 0 - b) / δ + 1 ≤ T := le_max_right _ _
    have h3 : f 0 - b < δ * T := by
      have : (f 0 - b) / δ < T := by linarith
      rwa [div_lt_iff₀ hδ, mul_comm] at this
    simp at g
    nlinarith
  obtain ⟨t0, ht0, ht0T, hb⟩ := reach
  intro t ht
  exact stay t0 ht0 hb t (le_trans ht0T ht)

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

-- ===== module Positivity =====
open Set Filter Topology NNReal

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

/-- A function solving a scalar linear ODE `u' = g(t) u` on `[0,∞)` with continuous coefficient
and positive initial value stays positive. -/
theorem pos_of_linear_ode (u g : ℝ → ℝ) (hg : ContinuousOn g (Ici 0))
    (hu : ∀ t, 0 ≤ t → HasDerivWithinAt u (g t * u t) (Ici 0) t) (h0 : 0 < u 0) :
    ∀ t, 0 ≤ t → 0 < u t := by
  have hcont : ContinuousOn u (Ici 0) := fun t ht => (hu t ht).continuousWithinAt
  -- u never vanishes
  have hne : ∀ t, 0 ≤ t → u t ≠ 0 := by
    intro t1 ht1 hz
    have ht1pos : 0 < t1 := by
      rcases ht1.lt_or_eq with h | h
      · exact h
      · subst h; exact absurd hz h0.ne'
    obtain ⟨K, hK⟩ := (isCompact_Icc (a := (0:ℝ)) (b := t1)).exists_bound_of_continuousOn
      (hg.mono Icc_subset_Ici_self)
    have hlip : ∀ t ∈ Ioc (0:ℝ) t1,
        LipschitzOnWith (Real.toNNReal K) (fun x => g t * x) (univ : Set ℝ) := by
      intro t ht
      apply LipschitzWith.lipschitzOnWith
      apply LipschitzWith.of_dist_le_mul
      intro x y
      have hb : |g t| ≤ K := by simpa [Real.norm_eq_abs] using hK t (Ioc_subset_Icc_self ht)
      rw [Real.dist_eq, Real.dist_eq, ← mul_sub, abs_mul]
      calc |g t| * |x - y| ≤ K * |x - y| := by gcongr
        _ ≤ (Real.toNNReal K : ℝ) * |x - y| := by gcongr; exact Real.le_coe_toNNReal K
    have key := ODE_solution_unique_of_mem_Icc_left (v := fun t x => g t * x)
      (s := fun _ => (univ : Set ℝ)) (f := u) (g := fun _ => (0:ℝ)) (a := 0) (b := t1)
      hlip (hcont.mono Icc_subset_Ici_self)
      (by
        intro t ht
        have hd := hu t (le_of_lt ht.1)
        have : HasDerivAt u (g t * u t) t :=
          hd.hasDerivAt (Ici_mem_nhds ht.1)
        exact this.hasDerivWithinAt)
      (fun _ _ => mem_univ _) continuousOn_const
      (by intro t _; simpa using (hasDerivWithinAt_const t (Iic t) (0:ℝ)))
      (fun _ _ => mem_univ _) hz
    have := key ⟨le_refl 0, ht1⟩
    simp at this
    exact absurd this h0.ne'
  intro t ht
  by_contra hneg
  rw [not_lt] at hneg
  -- intermediate value theorem on [0, t]
  have hIcc : ContinuousOn u (Icc 0 t) := hcont.mono Icc_subset_Ici_self
  obtain ⟨s, hs, hus⟩ := intermediate_value_Icc' ht hIcc ⟨hneg, h0.le⟩
  exact hne s hs.1 hus

end Bio.oncolytic_virotherapy_abernathy_conjecture

-- ===== module Nonneg =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- `x ↦ (min x 0)^2` is differentiable with derivative `2 * min x 0`. -/
theorem hasDerivAt_negPartSq (x : ℝ) :
    HasDerivAt (fun y : ℝ => (min y 0) ^ 2) (2 * min x 0) x := by
  rcases lt_trichotomy x 0 with h | h | h
  · have hev : (fun y : ℝ => (min y 0) ^ 2) =ᶠ[𝓝 x] fun y => y ^ 2 := by
      filter_upwards [Iio_mem_nhds h] with y hy
      rw [min_eq_left (le_of_lt hy)]
    rw [min_eq_left h.le]
    have := (hasDerivAt_pow 2 x)
    simp at this
    exact (this.congr_of_eventuallyEq hev).congr_deriv (by ring)
  · subst h
    simp only [min_self, mul_zero]
    rw [hasDerivAt_iff_isLittleO_nhds_zero]
    simp only [zero_add, min_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow,
      sub_zero, smul_zero]
    apply Asymptotics.IsBigO.trans_isLittleO (g := fun h : ℝ => h ^ 2)
    · apply Asymptotics.IsBigO.of_bound 1
      filter_upwards with y
      rw [Real.norm_of_nonneg (sq_nonneg _), Real.norm_of_nonneg (sq_nonneg _), one_mul]
      rcases le_total y 0 with hy | hy
      · rw [min_eq_left hy]
      · rw [min_eq_right hy]; nlinarith [sq_nonneg y]
    · have := (Asymptotics.isLittleO_pow_id (n := 2) (by norm_num) : (fun x : ℝ => x ^ 2) =o[𝓝 0] fun x => x)
      exact this
  · have hev : (fun y : ℝ => (min y 0) ^ 2) =ᶠ[𝓝 x] fun _ => (0:ℝ) := by
      filter_upwards [Ioi_mem_nhds h] with y hy
      rw [min_eq_right (le_of_lt hy)]; ring
    rw [min_eq_right h.le, mul_zero]
    exact (hasDerivAt_const x (0:ℝ)).congr_of_eventuallyEq hev

/-- Grönwall with zero data: a continuous `f ≥ 0`... we only need `f ≤ 0` from `f a ≤ 0` and `f' ≤ K f`. -/
theorem le_zero_of_deriv_le {f f' : ℝ → ℝ} {K a b : ℝ} (hf : ContinuousOn f (Icc a b))
    (hf' : ∀ x ∈ Ico a b, HasDerivWithinAt f (f' x) (Ici x) x) (ha : f a ≤ 0)
    (bound : ∀ x ∈ Ico a b, f' x ≤ K * f x) : ∀ x ∈ Icc a b, f x ≤ 0 := by
  intro x hx
  have := le_gronwallBound_of_liminf_deriv_right_le (δ := 0) (ε := 0) hf
    (fun x hx r hr => (hf' x hx).liminf_right_slope_le hr) ha (by simpa using bound) x hx
  simpa [gronwallBound_ε0_δ0] using this

/-- Nonnegativity of `I, E, V` for any solution with `U ≥ 0`, `n ≥ 0` and nonnegative data:
the (I,E,V) system is linear with nonnegative off-diagonal coefficients and nonnegative forcing.
Proof: `f = Σ (min x 0)^2` satisfies `f' ≤ K f` on every `[0,T]`, `f 0 = 0`. -/
theorem IEV_nonneg (γ δI c δE α δV n : ℝ) (hγ : 0 ≤ γ) (hδI : 0 ≤ δI) (hc : 0 ≤ c) (hδE : 0 ≤ δE)
    (hα : 0 ≤ α) (hδV : 0 ≤ δV) (hn : 0 ≤ n) (U I E V : ℝ → ℝ)
    (hI : ∀ t, 0 ≤ t → HasDerivWithinAt I (U t * V t - γ * I t * E t - δI * I t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (c * I t - δE * E t) (Ici 0) t)
    (hV : ∀ t, 0 ≤ t → HasDerivWithinAt V (n + α * δI * I t - δV * V t) (Ici 0) t)
    (hUc : ContinuousOn U (Ici 0)) (hU : ∀ t, 0 ≤ t → 0 ≤ U t)
    (hI0 : 0 ≤ I 0) (hE0 : 0 ≤ E 0) (hV0 : 0 ≤ V 0) :
    ∀ t, 0 ≤ t → 0 ≤ I t ∧ 0 ≤ E t ∧ 0 ≤ V t := by
  intro T hT
  have hEc : ContinuousOn E (Ici 0) := fun t ht => (hE t ht).continuousWithinAt
  have hIc : ContinuousOn I (Ici 0) := fun t ht => (hI t ht).continuousWithinAt
  have hVc : ContinuousOn V (Ici 0) := fun t ht => (hV t ht).continuousWithinAt
  obtain ⟨BU, hBU⟩ := (isCompact_Icc (a := (0:ℝ)) (b := T)).exists_bound_of_continuousOn
    (hUc.mono Icc_subset_Ici_self)
  obtain ⟨BE, hBE⟩ := (isCompact_Icc (a := (0:ℝ)) (b := T)).exists_bound_of_continuousOn
    (hEc.mono Icc_subset_Ici_self)
  set m : ℝ → ℝ := fun x => min x 0 with hm
  let f : ℝ → ℝ := fun t => m (I t) ^ 2 + m (E t) ^ 2 + m (V t) ^ 2
  let f' : ℝ → ℝ := fun t =>
    2 * m (I t) * (U t * V t - γ * I t * E t - δI * I t) + 2 * m (E t) * (c * I t - δE * E t)
      + 2 * m (V t) * (n + α * δI * I t - δV * V t)
  have hmc : Continuous m := continuous_id.min continuous_const
  have hfc : ContinuousOn f (Icc 0 T) := by
    have h1 := (hIc.mono (Icc_subset_Ici_self : Icc (0:ℝ) T ⊆ Ici 0))
    have h2 := (hEc.mono (Icc_subset_Ici_self : Icc (0:ℝ) T ⊆ Ici 0))
    have h3 := (hVc.mono (Icc_subset_Ici_self : Icc (0:ℝ) T ⊆ Ici 0))
    exact (((hmc.comp_continuousOn h1).pow 2).add ((hmc.comp_continuousOn h2).pow 2)).add
      ((hmc.comp_continuousOn h3).pow 2)
  have hderiv : ∀ x ∈ Ico 0 T, HasDerivWithinAt f (f' x) (Ici x) x := by
    intro x hx
    have sub : Ici x ⊆ Ici (0:ℝ) := Ici_subset_Ici.mpr hx.1
    have d1 := (hasDerivAt_negPartSq (I x)).comp_hasDerivWithinAt x ((hI x hx.1).mono sub)
    have d2 := (hasDerivAt_negPartSq (E x)).comp_hasDerivWithinAt x ((hE x hx.1).mono sub)
    have d3 := (hasDerivAt_negPartSq (V x)).comp_hasDerivWithinAt x ((hV x hx.1).mono sub)
    have := (d1.add d2).add d3
    exact this
  -- key facts about m
  have mle : ∀ x, m x ≤ 0 := fun x => min_le_right x 0
  have mlex : ∀ x, m x ≤ x := fun x => min_le_left x 0
  have mmul : ∀ x, m x * x = m x ^ 2 := by
    intro x; simp only [hm]
    rcases le_total x 0 with h | h
    · rw [min_eq_left h]; ring
    · rw [min_eq_right h]; ring
  set K : ℝ := 2 * (|BU| + 1) + 2 * (γ * |BE| + δI) + c + α * δI + 2 with hK
  have bound : ∀ x ∈ Ico 0 T, f' x ≤ K * f x := by
    intro x hx
    have hx' : x ∈ Icc 0 T := Ico_subset_Icc_self hx
    have bU : U x ≤ |BU| := by
      have := hBU x hx'; rw [Real.norm_eq_abs] at this
      exact le_trans (le_abs_self _) (this.trans (le_abs_self _))
    have bE : |E x| ≤ |BE| := by
      have := hBE x hx'; rw [Real.norm_eq_abs] at this; exact this.trans (le_abs_self _)
    have U0 := hU x hx.1
    set a := m (I x); set e := m (E x); set v := m (V x)
    have ha := mle (I x); have he := mle (E x); have hv := mle (V x)
    have haI := mlex (I x); have heE := mlex (E x); have hvV := mlex (V x)
    have h1 : a * (U x * V x) ≤ U x * (a * v) := by
      have : a * V x ≤ a * v := mul_le_mul_of_nonpos_left hvV ha
      nlinarith
    have h2 : a * (- γ * I x * E x - δI * I x) ≤ (γ * |BE| + δI) * a ^ 2 := by
      have hm' : a * I x = a ^ 2 := mmul (I x)
      have : a * (- γ * I x * E x - δI * I x) = (-(γ * E x) - δI) * a ^ 2 := by
        rw [← hm']; ring
      rw [this]
      have : -(γ * E x) ≤ γ * |BE| := by
        have := neg_abs_le (E x); nlinarith [abs_nonneg (E x)]
      have : 0 ≤ a ^ 2 := sq_nonneg a
      nlinarith
    have h3 : e * (c * I x) ≤ c * (e * a) := by
      have : e * I x ≤ e * a := mul_le_mul_of_nonpos_left haI he
      nlinarith
    have h4 : e * (- δE * E x) ≤ 0 := by
      have : e * E x = e ^ 2 := mmul (E x); nlinarith [sq_nonneg e]
    have h5 : v * (n + α * δI * I x - δV * V x) ≤ α * δI * (v * a) := by
      have : v * V x = v ^ 2 := mmul (V x)
      have : v * I x ≤ v * a := mul_le_mul_of_nonpos_left haI hv
      have : v * n ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hv hn
      have : 0 ≤ α * δI := mul_nonneg hα hδI
      nlinarith [sq_nonneg v]
    have hBU0 : 0 ≤ |BU| := abs_nonneg _
    have hfx : f x = a ^ 2 + e ^ 2 + v ^ 2 := rfl
    have hf'x : f' x = 2 * a * (U x * V x) + 2 * a * (- γ * I x * E x - δI * I x)
        + 2 * e * (c * I x) + 2 * e * (- δE * E x) + 2 * v * (n + α * δI * I x - δV * V x) := by
      simp only [f']; ring
    rw [hfx, hf'x, hK]
    have hav : 0 ≤ a * v := mul_nonneg_of_nonpos_of_nonpos ha hv
    have q1 : U x * (a * v) ≤ |BU| * (a ^ 2 + v ^ 2) / 2 := by
      have : U x * (a * v) ≤ |BU| * (a * v) := mul_le_mul_of_nonneg_right bU hav
      have h2 : a * v ≤ (a ^ 2 + v ^ 2) / 2 := by
        have : (a ^ 2 + v ^ 2) / 2 - a * v = (a - v) ^ 2 / 2 := by ring
        linarith [sq_nonneg (a - v)]
      have h3 := mul_le_mul_of_nonneg_left h2 (abs_nonneg BU)
      linarith
    have q2 : c * (e * a) ≤ c * (e ^ 2 + a ^ 2) / 2 := by
      have : c * (e ^ 2 + a ^ 2) / 2 - c * (e * a) = c * (e - a) ^ 2 / 2 := by ring
      have := mul_nonneg hc (sq_nonneg (e - a)); linarith
    have q3 : α * δI * (v * a) ≤ α * δI * (v ^ 2 + a ^ 2) / 2 := by
      have : α * δI * (v ^ 2 + a ^ 2) / 2 - α * δI * (v * a) = α * δI * (v - a) ^ 2 / 2 := by ring
      have := mul_nonneg (mul_nonneg hα hδI) (sq_nonneg (v - a)); linarith
    have s1 : 0 ≤ a ^ 2 := sq_nonneg a
    have s2 : 0 ≤ e ^ 2 := sq_nonneg e
    have s3 : 0 ≤ v ^ 2 := sq_nonneg v
    have hg : 0 ≤ γ * |BE| + δI := by positivity
    have step1 : 2 * a * (U x * V x) + 2 * a * (- γ * I x * E x - δI * I x)
        + 2 * e * (c * I x) + 2 * e * (- δE * E x) + 2 * v * (n + α * δI * I x - δV * V x)
        ≤ |BU| * (a ^ 2 + v ^ 2) + 2 * (γ * |BE| + δI) * a ^ 2 + c * (e ^ 2 + a ^ 2)
          + α * δI * (v ^ 2 + a ^ 2) := by linarith
    have step2 : (2 * (|BU| + 1) + 2 * (γ * |BE| + δI) + c + α * δI + 2) * (a ^ 2 + e ^ 2 + v ^ 2)
        - (|BU| * (a ^ 2 + v ^ 2) + 2 * (γ * |BE| + δI) * a ^ 2 + c * (e ^ 2 + a ^ 2)
          + α * δI * (v ^ 2 + a ^ 2))
        = a ^ 2 * (|BU| + 4) + e ^ 2 * (2 * |BU| + 4 + 2 * (γ * |BE| + δI) + α * δI)
          + v ^ 2 * (|BU| + 4 + 2 * (γ * |BE| + δI) + c) := by ring
    have step3 : 0 ≤ a ^ 2 * (|BU| + 4) + e ^ 2 * (2 * |BU| + 4 + 2 * (γ * |BE| + δI) + α * δI)
          + v ^ 2 * (|BU| + 4 + 2 * (γ * |BE| + δI) + c) := by positivity
    linarith
  have hf0 : f 0 ≤ 0 := by
    simp only [f, hm, min_eq_right hI0, min_eq_right hE0, min_eq_right hV0]; norm_num
  have key := le_zero_of_deriv_le hfc hderiv hf0 bound T ⟨hT, le_refl T⟩
  have s1 := sq_nonneg (m (I T)); have s2 := sq_nonneg (m (E T)); have s3 := sq_nonneg (m (V T))
  have e1 : m (I T) = 0 := by
    have : m (I T) ^ 2 = 0 := by simp only [f] at key; linarith
    exact pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this
  have e2 : m (E T) = 0 := by
    have : m (E T) ^ 2 = 0 := by simp only [f] at key; linarith
    exact pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this
  have e3 : m (V T) = 0 := by
    have : m (V T) ^ 2 = 0 := by simp only [f] at key; linarith
    exact pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this
  refine ⟨?_, ?_, ?_⟩
  · simpa [hm] using e1
  · simpa [hm] using e2
  · simpa [hm] using e3

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

-- ===== module Elementary =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- Eventually `U ≤ 1 + ε`, for any solution with `U, I, E, V ≥ 0`. -/
theorem U_eventually_le (U I E V : ℝ → ℝ) (ε : ℝ) (hε : 0 < ε)
    (hU : ∀ t, 0 ≤ t → HasDerivWithinAt U (U t * (1 - I t - U t) - U t * V t - U t * E t) (Ici 0) t)
    (hI : ∀ t, 0 ≤ t → 0 ≤ I t) (hE : ∀ t, 0 ≤ t → 0 ≤ E t) (hV : ∀ t, 0 ≤ t → 0 ≤ V t) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → U t ≤ 1 + ε := by
  apply eventually_le_of_deriv_neg (δ := (1 + ε) * ε) (by positivity) hU
  intro t ht hb
  have h1 := hI t ht; have h2 := hE t ht; have h3 := hV t ht
  have hU0 : 0 ≤ U t := by linarith
  have : U t * (1 - U t) ≤ -((1 + ε) * ε) := by nlinarith
  nlinarith [mul_nonneg hU0 h1, mul_nonneg hU0 h2, mul_nonneg hU0 h3]

/-- Eventually `V ≥ n / δV - ε`, for any solution with `I ≥ 0` (all rates positive). -/
theorem V_eventually_ge (I V : ℝ → ℝ) (n α δI δV ε : ℝ) (hε : 0 < ε) (hδV : 0 < δV)
    (hαδ : 0 ≤ α * δI)
    (hV : ∀ t, 0 ≤ t → HasDerivWithinAt V (n + α * δI * I t - δV * V t) (Ici 0) t)
    (hI : ∀ t, 0 ≤ t → 0 ≤ I t) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → n / δV - ε ≤ V t := by
  obtain ⟨T, hT, h⟩ := eventually_le_of_deriv_neg (f := fun t => -V t)
    (f' := fun t => -(n + α * δI * I t - δV * V t)) (b := -(n / δV - ε)) (δ := δV * ε)
    (by positivity) (fun t ht => (hV t ht).neg)
    (by
      intro t ht hb

      have := hI t ht
      have hdiv : δV * (n / δV) = n := by field_simp
      nlinarith [mul_nonneg hαδ this])
  exact ⟨T, hT, fun t ht => by have := h t ht; linarith⟩

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

-- ===== module Cuts =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- Cut C2: eventually `U + I + μ E ≤ 1 + η`, when `0 < μ ≤ 1`, `μ c < δI`, rates positive. -/
theorem cut_C2 (U I E V : ℝ → ℝ) (γ δI c δE μ η : ℝ) (hγ : 0 ≤ γ) (hδE : 0 < δE)
    (hμ : 0 < μ) (hμ1 : μ ≤ 1) (hμc : μ * c < δI) (hη : 0 < η)
    (hU : ∀ t, 0 ≤ t → HasDerivWithinAt U (U t * (1 - I t - U t) - U t * V t - U t * E t) (Ici 0) t)
    (hI : ∀ t, 0 ≤ t → HasDerivWithinAt I (U t * V t - γ * I t * E t - δI * I t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (c * I t - δE * E t) (Ici 0) t)
    (hU0 : ∀ t, 0 ≤ t → 0 ≤ U t) (hI0 : ∀ t, 0 ≤ t → 0 ≤ I t) (hE0 : ∀ t, 0 ≤ t → 0 ≤ E t) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → U t + I t + μ * E t ≤ 1 + η := by
  set m := min η (min (δI - μ * c) (μ * δE)) with hm
  have hmpos : 0 < m := lt_min hη (lt_min (by linarith) (mul_pos hμ hδE))
  apply eventually_le_of_deriv_neg (δ := m) hmpos
    (f := fun t => U t + I t + μ * E t)
    (fun t ht => ((hU t ht).add (hI t ht)).add ((hE t ht).const_mul μ))
  intro t ht hb
  have u := hU0 t ht; have i := hI0 t ht; have e := hE0 t ht
  have m1 : m ≤ η := min_le_left _ _
  have m2 : m ≤ δI - μ * c := (min_le_right _ _).trans (min_le_left _ _)
  have m3 : m ≤ μ * δE := (min_le_right _ _).trans (min_le_right _ _)
  -- 1 - U - I - E ≤ -η since E ≥ μ E
  have hEμ : μ * E t ≤ E t := by nlinarith
  have key : U t * (1 - U t - I t - E t) ≤ -η * U t := by nlinarith
  have hsum : 1 ≤ U t + I t + E t := by linarith
  have h1 : -η * U t ≤ -m * U t := by nlinarith
  have h2 : -(δI - μ * c) * I t ≤ -m * I t := by nlinarith
  have h3 : -(μ * δE) * E t ≤ -m * E t := by nlinarith
  have hγIE : 0 ≤ γ * I t * E t := by positivity
  have : U t * (1 - I t - U t) - U t * V t - U t * E t + (U t * V t - γ * I t * E t - δI * I t)
      + μ * (c * I t - δE * E t)
      = U t * (1 - U t - I t - E t) - γ * I t * E t - (δI - μ * c) * I t - (μ * δE) * E t := by ring
  rw [this]
  nlinarith

/-- Cut C1: eventually `E ≥ κ (V - n/δE) - ε`, for `0 ≤ κ`, `κ α δI ≤ c`, `δE ≤ δV`. -/
theorem cut_C1 (I E V : ℝ → ℝ) (c δE α δI δV n κ ε : ℝ) (hδE : 0 < δE) (hκ : 0 ≤ κ)
    (hκc : κ * (α * δI) ≤ c) (hδ : δE ≤ δV) (hε : 0 < ε)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (c * I t - δE * E t) (Ici 0) t)
    (hV : ∀ t, 0 ≤ t → HasDerivWithinAt V (n + α * δI * I t - δV * V t) (Ici 0) t)
    (hI0 : ∀ t, 0 ≤ t → 0 ≤ I t) (hV0 : ∀ t, 0 ≤ t → 0 ≤ V t) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → κ * (V t - n / δE) - ε ≤ E t := by
  -- f = κ (V - n/δE) - E ;  f ≥ ε ⇒ f' ≤ -δE ε
  obtain ⟨T, hT, h⟩ := eventually_le_of_deriv_neg (δ := δE * ε) (by positivity) (b := ε)
    (f := fun t => κ * (V t - n / δE) - E t)
    (f' := fun t => κ * (n + α * δI * I t - δV * V t) - (c * I t - δE * E t))
    (fun t ht => (((hV t ht).sub_const (n / δE)).const_mul κ).sub (hE t ht))
    (by
      intro t ht hb
      have i := hI0 t ht; have v := hV0 t ht
      have hdiv : δE * (n / δE) = n := by field_simp
      -- f' = (κ α δI - c) I - δE f - κ (δV - δE) V
      have : κ * (n + α * δI * I t - δV * V t) - (c * I t - δE * E t)
          = (κ * (α * δI) - c) * I t - δE * (κ * (V t - n / δE) - E t) - κ * (δV - δE) * V t := by
        have : κ * n = κ * (δE * (n / δE)) := by rw [hdiv]
        linear_combination this
      rw [this]
      have a1 : (κ * (α * δI) - c) * I t ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (by linarith) i
      have a2 : 0 ≤ κ * (δV - δE) * V t := by
        have := sub_nonneg.mpr hδ; positivity
      nlinarith)
  exact ⟨T, hT, fun t ht => by have := h t ht; linarith⟩

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

-- ===== module Cuts2 =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- Shifted version: hypotheses only from time `T0` on. -/
theorem eventually_le_of_deriv_neg_from {f f' : ℝ → ℝ} {b δ T0 : ℝ} (hT0 : 0 ≤ T0) (hδ : 0 < δ)
    (hf : ∀ t, 0 ≤ t → HasDerivWithinAt f (f' t) (Ici 0) t)
    (hneg : ∀ t, T0 ≤ t → b ≤ f t → f' t ≤ -δ) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → f t ≤ b := by
  obtain ⟨S, hS, h⟩ := eventually_le_of_deriv_neg (f := fun s => f (s + T0))
    (f' := fun s => f' (s + T0)) (b := b) hδ
    (by
      intro s hs
      have hd := hf (s + T0) (by linarith)
      have hshift : HasDerivAt (fun s : ℝ => s + T0) 1 s := (hasDerivAt_id s).add_const T0
      have hmaps : MapsTo (fun s : ℝ => s + T0) (Ici 0) (Ici 0) := fun x hx => by
        simp only [mem_Ici] at hx ⊢; linarith
      have := hd.comp s hshift.hasDerivWithinAt hmaps
      rw [mul_one] at this; exact this)
    (fun s hs hb => hneg (s + T0) (by linarith) hb)
  exact ⟨S + T0, by linarith, fun t ht => by have := h (t - T0) (by linarith); simpa using this⟩

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- Cut C3: from C2 (after time `T2`), eventually `E ≤ c (1+η)/(c μ + δE) + ε`. -/
theorem cut_C3 (U I E : ℝ → ℝ) (c δE μ η ε T2 : ℝ) (hc : 0 ≤ c) (hδE : 0 < δE) (hμ : 0 < μ)
    (hε : 0 < ε) (hT2 : 0 ≤ T2)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (c * I t - δE * E t) (Ici 0) t)
    (hU0 : ∀ t, 0 ≤ t → 0 ≤ U t)
    (hC2 : ∀ t, T2 ≤ t → U t + I t + μ * E t ≤ 1 + η) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → E t ≤ c * (1 + η) / (c * μ + δE) + ε := by
  have hden : 0 < c * μ + δE := by positivity
  apply eventually_le_of_deriv_neg_from (T0 := T2) hT2 (δ := (c * μ + δE) * ε) (by positivity) hE
  intro t ht hb
  have h2 := hC2 t ht
  have u := hU0 t (le_trans hT2 ht)
  have hI : I t ≤ 1 + η - μ * E t := by linarith
  have hcI : c * I t ≤ c * (1 + η - μ * E t) := mul_le_mul_of_nonneg_left hI hc
  have hb' : (c * μ + δE) * (c * (1 + η) / (c * μ + δE) + ε) ≤ (c * μ + δE) * E t :=
    mul_le_mul_of_nonneg_left hb hden.le
  have : (c * μ + δE) * (c * (1 + η) / (c * μ + δE) + ε) = c * (1 + η) + (c * μ + δE) * ε := by
    field_simp
  nlinarith

/-- Cut C4: from C1 and C2 (after time `T`), eventually `V ≤ A / B + ε` with
`A = n + αδI (1 + η + μ κ n/δE + μ ε1)`, `B = δV + αδI μ κ`. -/
theorem cut_C4 (U I E V : ℝ → ℝ) (α δI δV δE n μ κ η ε1 ε T : ℝ) (hαδ : 0 ≤ α * δI)
    (hδV : 0 < δV) (hμ : 0 ≤ μ) (hκ : 0 ≤ κ) (hε : 0 < ε) (hT : 0 ≤ T)
    (hV : ∀ t, 0 ≤ t → HasDerivWithinAt V (n + α * δI * I t - δV * V t) (Ici 0) t)
    (hU0 : ∀ t, 0 ≤ t → 0 ≤ U t)
    (hC1 : ∀ t, T ≤ t → κ * (V t - n / δE) - ε1 ≤ E t)
    (hC2 : ∀ t, T ≤ t → U t + I t + μ * E t ≤ 1 + η) :
    ∃ T', 0 ≤ T' ∧ ∀ t, T' ≤ t →
      V t ≤ (n + α * δI * (1 + η + μ * κ * (n / δE) + μ * ε1)) / (δV + α * δI * μ * κ) + ε := by
  set B := δV + α * δI * μ * κ with hB
  have hBpos : 0 < B := by have : 0 ≤ α * δI * μ * κ := by positivity
                           linarith
  apply eventually_le_of_deriv_neg_from (T0 := T) hT (δ := B * ε) (by positivity) hV
  intro t ht hb
  have h1 := hC1 t ht; have h2 := hC2 t ht; have u := hU0 t (le_trans hT ht)
  have hI : I t ≤ 1 + η - μ * (κ * (V t - n / δE) - ε1) := by
    have : μ * (κ * (V t - n / δE) - ε1) ≤ μ * E t := mul_le_mul_of_nonneg_left h1 hμ
    linarith
  have hI' : α * δI * I t ≤ α * δI * (1 + η - μ * (κ * (V t - n / δE) - ε1)) :=
    mul_le_mul_of_nonneg_left hI hαδ
  have hb' : B * ((n + α * δI * (1 + η + μ * κ * (n / δE) + μ * ε1)) / B + ε) ≤ B * V t :=
    mul_le_mul_of_nonneg_left hb hBpos.le
  have : B * ((n + α * δI * (1 + η + μ * κ * (n / δE) + μ * ε1)) / B + ε)
      = (n + α * δI * (1 + η + μ * κ * (n / δE) + μ * ε1)) + B * ε := by field_simp
  rw [hB] at hb' this
  nlinarith

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- Cut C5: if eventually `U ≤ Uc` and `V ≤ Vc` (from time `T`), then for `0 < λ` with `δE λ < c`,
eventually `λ (I - i0) - E ≤ ε`, where `i0 = λ Uc Vc / (c - δE λ)`. -/
theorem cut_C5 (U I E V : ℝ → ℝ) (γ δI c δE lam Uc Vc ε T : ℝ) (hγ : 0 ≤ γ) (hδI : 0 ≤ δI)
    (hδE : 0 ≤ δE) (hlam : 0 < lam) (hcl : δE * lam < c) (hε : 0 < ε) (hT : 0 ≤ T)
    (hI : ∀ t, 0 ≤ t → HasDerivWithinAt I (U t * V t - γ * I t * E t - δI * I t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (c * I t - δE * E t) (Ici 0) t)
    (hU0 : ∀ t, 0 ≤ t → 0 ≤ U t) (hI0 : ∀ t, 0 ≤ t → 0 ≤ I t) (hE0 : ∀ t, 0 ≤ t → 0 ≤ E t)
    (hV0 : ∀ t, 0 ≤ t → 0 ≤ V t)
    (hUc : ∀ t, T ≤ t → U t ≤ Uc) (hVc : ∀ t, T ≤ t → V t ≤ Vc) :
    ∃ T', 0 ≤ T' ∧ ∀ t, T' ≤ t → lam * (I t - lam * Uc * Vc / (c - δE * lam)) - E t ≤ ε := by
  have hd : 0 < c - δE * lam := by linarith
  set i0 := lam * Uc * Vc / (c - δE * lam) with hi0
  have hi0e : (c - δE * lam) * i0 = lam * Uc * Vc := by rw [hi0]; field_simp
  apply eventually_le_of_deriv_neg_from (T0 := T) hT (δ := (c - δE * lam) * ε / lam)
    (by positivity) (f := fun t => lam * (I t - i0) - E t)
    (fun t ht => ((hI t ht).sub_const i0 |>.const_mul lam).sub (hE t ht))
  intro t ht hb
  have t0 : 0 ≤ t := le_trans hT ht
  have u := hU0 t t0; have i := hI0 t t0; have e := hE0 t t0; have v := hV0 t t0
  have huc := hUc t ht; have hvc := hVc t ht
  have hUV : U t * V t ≤ Uc * Vc := mul_le_mul huc hvc v (le_trans u huc)
  have hIE : 0 ≤ γ * I t * E t := by positivity
  -- from hb: E ≤ λ(I - i0) - ε, hence λ I ≥ λ i0 + ε
  have hEle : E t ≤ lam * (I t - i0) - ε := by linarith
  have hlamI : lam * i0 + ε ≤ lam * I t := by linarith
  have key : lam * (U t * V t - γ * I t * E t - δI * I t) - (c * I t - δE * E t)
      ≤ lam * (Uc * Vc) - (c - δE * lam) * I t - δE * lam * i0 - δE * ε := by
    have h1 : lam * (U t * V t) ≤ lam * (Uc * Vc) := mul_le_mul_of_nonneg_left hUV hlam.le
    have h2 : δE * E t ≤ δE * (lam * (I t - i0) - ε) := mul_le_mul_of_nonneg_left hEle hδE
    have h3 : 0 ≤ lam * (γ * I t * E t) := mul_nonneg hlam.le hIE
    have h4 : 0 ≤ lam * (δI * I t) := mul_nonneg hlam.le (mul_nonneg hδI i)
    nlinarith
  -- (c - δE λ) I ≥ (c - δE λ)(i0 + ε/λ) = λ Uc Vc + (c - δE λ) ε / λ
  have hI2 : (c - δE * lam) * (i0 + ε / lam) ≤ (c - δE * lam) * I t := by
    apply mul_le_mul_of_nonneg_left _ hd.le
    have : i0 + ε / lam = (lam * i0 + ε) / lam := by field_simp
    rw [this, div_le_iff₀ hlam]; linarith
  have hexp : (c - δE * lam) * (i0 + ε / lam) = lam * Uc * Vc + (c - δE * lam) * ε / lam := by
    rw [mul_add, hi0e]; ring
  have hpos : 0 ≤ δE * lam * i0 + δE * ε := by
    have : 0 ≤ i0 := by rw [hi0]; have := le_trans u huc; have := le_trans v hvc; positivity
    positivity
  nlinarith

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- Cut C0: if eventually `V ≥ vlo` (from time `T`), then eventually `U ≤ 1 - vlo + ε`. -/
theorem cut_C0 (U I E V : ℝ → ℝ) (vlo ε T : ℝ) (hε : 0 < ε) (hT : 0 ≤ T) (hvlo : vlo ≤ 1)
    (hU : ∀ t, 0 ≤ t → HasDerivWithinAt U (U t * (1 - I t - U t) - U t * V t - U t * E t) (Ici 0) t)
    (hI0 : ∀ t, 0 ≤ t → 0 ≤ I t) (hE0 : ∀ t, 0 ≤ t → 0 ≤ E t)
    (hV : ∀ t, T ≤ t → vlo ≤ V t) :
    ∃ T', 0 ≤ T' ∧ ∀ t, T' ≤ t → U t ≤ 1 - vlo + ε := by
  apply eventually_le_of_deriv_neg_from (T0 := T) hT (δ := (1 - vlo + ε) * ε) (by nlinarith) hU
  intro t ht hb
  have t0 : 0 ≤ t := le_trans hT ht
  have i := hI0 t t0; have e := hE0 t t0; have v := hV t ht
  have hUpos : 0 ≤ U t := by linarith
  have h1 : U t * (1 - U t - V t) ≤ U t * (-ε) := by
    apply mul_le_mul_of_nonneg_left _ hUpos; linarith
  have h2 : U t * (-ε) ≤ (1 - vlo + ε) * (-ε) := by nlinarith
  nlinarith [mul_nonneg hUpos i, mul_nonneg hUpos e]

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

-- ===== module Cuts3 =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- Cut C6: `Z = I + γ E²/(2c)` satisfies `Z' = UV - δI I - (γ δE / c) E² ≤ Uc Vc - m Z`,
hence eventually `Z ≤ Uc Vc / m + ε`. -/
theorem cut_C6 (U I E V : ℝ → ℝ) (γ δI c δE m Uc Vc ε T : ℝ) (hγ : 0 ≤ γ) (hc : 0 < c)
    (hm : 0 < m) (hmI : m ≤ δI) (hmE : m ≤ 2 * δE) (hε : 0 < ε) (hT : 0 ≤ T)
    (hI : ∀ t, 0 ≤ t → HasDerivWithinAt I (U t * V t - γ * I t * E t - δI * I t) (Ici 0) t)
    (hE : ∀ t, 0 ≤ t → HasDerivWithinAt E (c * I t - δE * E t) (Ici 0) t)
    (hU0 : ∀ t, 0 ≤ t → 0 ≤ U t) (hI0 : ∀ t, 0 ≤ t → 0 ≤ I t)
    (hV0 : ∀ t, 0 ≤ t → 0 ≤ V t)
    (hUc : ∀ t, T ≤ t → U t ≤ Uc) (hVc : ∀ t, T ≤ t → V t ≤ Vc) :
    ∃ T', 0 ≤ T' ∧ ∀ t, T' ≤ t → I t + γ * E t ^ 2 / (2 * c) ≤ Uc * Vc / m + ε := by
  apply eventually_le_of_deriv_neg_from (T0 := T) hT (δ := m * ε) (by positivity)
    (f := fun t => I t + γ * E t ^ 2 / (2 * c))
    (fun t ht => (hI t ht).add (((hE t ht).pow 2).const_mul γ |>.div_const (2 * c)))
  intro t ht hb
  have t0 : 0 ≤ t := le_trans hT ht
  have u := hU0 t t0; have i := hI0 t t0; have v := hV0 t t0
  have huc := hUc t ht; have hvc := hVc t ht
  have hUV : U t * V t ≤ Uc * Vc := mul_le_mul huc hvc v (le_trans u huc)
  have hid : U t * V t - γ * I t * E t - δI * I t
      + γ * (((2:ℕ):ℝ) * E t ^ (2 - 1) * (c * I t - δE * E t)) / (2 * c)
      = U t * V t - δI * I t - 2 * δE * (γ * E t ^ 2 / (2 * c)) := by
    field_simp; ring
  rw [hid]
  have hz : 0 ≤ γ * E t ^ 2 / (2 * c) := by positivity
  have h1 : m * I t ≤ δI * I t := mul_le_mul_of_nonneg_right hmI i
  have h2 : m * (γ * E t ^ 2 / (2 * c)) ≤ 2 * δE * (γ * E t ^ 2 / (2 * c)) :=
    mul_le_mul_of_nonneg_right hmE hz
  have hb' : m * (Uc * Vc / m + ε) ≤ m * (I t + γ * E t ^ 2 / (2 * c)) :=
    mul_le_mul_of_nonneg_left hb hm.le
  have : m * (Uc * Vc / m + ε) = Uc * Vc + m * ε := by field_simp
  nlinarith

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

-- ===== module Chain =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- V cap from an I cap: if eventually `I ≤ Ic`, then eventually `V ≤ (n + α δI Ic)/δV + ε`. -/
theorem cut_Vcap (I V : ℝ → ℝ) (n α δI δV Ic ε T : ℝ) (hαδ : 0 ≤ α * δI) (hδV : 0 < δV)
    (hε : 0 < ε) (hT : 0 ≤ T)
    (hV : ∀ t, 0 ≤ t → HasDerivWithinAt V (n + α * δI * I t - δV * V t) (Ici 0) t)
    (hIc : ∀ t, T ≤ t → I t ≤ Ic) :
    ∃ T', 0 ≤ T' ∧ ∀ t, T' ≤ t → V t ≤ (n + α * δI * Ic) / δV + ε := by
  apply eventually_le_of_deriv_neg_from (T0 := T) hT (δ := δV * ε) (by positivity) hV
  intro t ht hb
  have h1 : α * δI * I t ≤ α * δI * Ic := mul_le_mul_of_nonneg_left (hIc t ht) hαδ
  have h2 : δV * ((n + α * δI * Ic) / δV + ε) ≤ δV * V t := mul_le_mul_of_nonneg_left hb hδV.le
  have h3 : δV * ((n + α * δI * Ic) / δV + ε) = n + α * δI * Ic + δV * ε := by field_simp
  linarith

/-- Eventual bounds combine: two eventual properties hold together from some time on. -/
theorem ev_and {P Q : ℝ → Prop} (h1 : ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → P t)
    (h2 : ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → Q t) : ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → P t ∧ Q t := by
  obtain ⟨T1, h1T, h1⟩ := h1; obtain ⟨T2, h2T, h2⟩ := h2
  exact ⟨max T1 T2, le_max_of_le_left h1T, fun t ht =>
    ⟨h1 t (le_trans (le_max_left _ _) ht), h2 t (le_trans (le_max_right _ _) ht)⟩⟩

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

-- ===== module Lyap =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- Volterra term is nonnegative. -/
theorem vol_nonneg {u us : ℝ} (hu : 0 < u) (hus : 0 < us) : 0 ≤ u - us - us * Real.log (u / us) := by
  have h := Real.log_le_sub_one_of_pos (div_pos hu hus)
  have : us * Real.log (u / us) ≤ us * (u / us - 1) := mul_le_mul_of_nonneg_left h hus.le
  have e : us * (u / us - 1) = u - us := by field_simp
  linarith

/-- Derivative of the Volterra term along a positive trajectory. -/
theorem vol_hasDeriv {U : ℝ → ℝ} {u' us t : ℝ} {s : Set ℝ} (hU : HasDerivWithinAt U u' s t)
    (hpos : 0 < U t) (hus : 0 < us) :
    HasDerivWithinAt (fun t => U t - us - us * Real.log (U t / us)) ((U t - us) / U t * u') s t := by
  have h1 : HasDerivWithinAt (fun t => U t / us) (u' / us) s t := hU.div_const us
  have h2 := (Real.hasDerivAt_log (ne_of_gt (div_pos hpos hus))).comp_hasDerivWithinAt t h1
  have hne : U t ≠ 0 := ne_of_gt hpos
  have hne2 : us ≠ 0 := ne_of_gt hus
  have e : (U t - us) / U t * u' = u' - us * ((U t / us)⁻¹ * (u' / us)) := by
    field_simp
  rw [e]
  exact (hU.sub_const us).sub (h2.const_mul us)

/-- Lipschitz bound on `[T, ∞)` from a bounded right-derivative. -/
theorem lip_of_deriv_bound {g g' : ℝ → ℝ} {T L : ℝ}
    (hd : ∀ t, T ≤ t → HasDerivWithinAt g (g' t) (Ici T) t)
    (hb : ∀ t, T ≤ t → |g' t| ≤ L) :
    ∀ s t, T ≤ s → T ≤ t → |g s - g t| ≤ L * |s - t| := by
  intro s t hs ht
  have := (convex_Ici T).norm_image_sub_le_of_norm_hasDerivWithin_le
    (f := g) (f' := g') (C := L) (fun x hx => hd x hx) (fun x hx => by
      simpa [Real.norm_eq_abs] using hb x hx) (show t ∈ Ici T from ht) (show s ∈ Ici T from hs)
  simpa [Real.norm_eq_abs] using this

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

-- ===== module Converge =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

/-- Decrease bound: if `w' ≤ -m` on `[a,b)`, then `w b ≤ w a - m (b - a)`. -/
theorem drop_of_deriv_le {w w' : ℝ → ℝ} {a b m : ℝ} (hab : a ≤ b) (hc : ContinuousOn w (Icc a b))
    (hd : ∀ x ∈ Ico a b, HasDerivWithinAt w (w' x) (Ici x) x) (hm : ∀ x ∈ Ico a b, w' x ≤ -m) :
    w b ≤ w a - m * (b - a) := by
  have g := le_gronwallBound_of_liminf_deriv_right_le (f := w) (f' := w')
    (δ := w a) (K := 0) (ε := -m) (a := a) (b := b) hc
    (fun x hx r hr => (hd x hx).liminf_right_slope_le hr) (le_refl _)
    (by intro x hx; simp only [zero_mul, zero_add]; exact hm x hx) b ⟨hab, le_refl _⟩
  rw [gronwallBound_K0] at g
  linarith

/-- Lyapunov convergence without LaSalle or integrals: `w ≥ 0`, `w' ≤ -κ g`, `g ≥ 0` Lipschitz
on `[T,∞)` imply `g → 0`. -/
theorem tendsto_zero_of_lyap {w w' g : ℝ → ℝ} {T κ L : ℝ} (hκ : 0 < κ) (hL : 0 < L)
    (hwc : ContinuousOn w (Ici T))
    (hw : ∀ t, T ≤ t → HasDerivWithinAt w (w' t) (Ici t) t)
    (hdec : ∀ t, T ≤ t → w' t ≤ -κ * g t) (hg0 : ∀ t, T ≤ t → 0 ≤ g t)
    (hlb : ∀ t, T ≤ t → 0 ≤ w t)
    (hLip : ∀ s t, T ≤ s → T ≤ t → |g s - g t| ≤ L * |s - t|) :
    Tendsto g atTop (𝓝 0) := by
  -- w is antitone on [T, ∞)
  have anti : ∀ s t, T ≤ s → s ≤ t → w t ≤ w s := by
    intro s t hs hst
    have := drop_of_deriv_le (m := 0) hst (hwc.mono (Icc_subset_Ici_self.trans (Ici_subset_Ici.mpr hs)))
      (fun x hx => hw x (le_trans hs hx.1))
      (fun x hx => by
        have := hdec x (le_trans hs hx.1); have := hg0 x (le_trans hs hx.1); nlinarith)
    linarith
  rw [Metric.tendsto_atTop]
  intro ε hε
  by_contra hcon
  push Not at hcon
  -- infinitely often g ≥ ε; each time w drops by at least κ (ε/2) δ with δ = ε/(2L)
  set δ := ε / (2 * L) with hδ
  have hδpos : 0 < δ := by positivity
  set q := κ * (ε / 2) * δ with hq
  have hqpos : 0 < q := by positivity
  -- one bump: for any s ≥ T there is t ≥ s with w (t + δ) ≤ w s - q
  have bump : ∀ s, T ≤ s → w (s + 0) - q ≥ 0 → ∃ t, s ≤ t ∧ w (t + δ) ≤ w s - q := by
    intro s hs _
    obtain ⟨t, hts, hgt⟩ := hcon (max s T)
    have hTt : T ≤ t := le_trans (le_max_right _ _) hts
    have hst : s ≤ t := le_trans (le_max_left _ _) hts
    refine ⟨t, hst, ?_⟩
    have hgt' : ε ≤ g t := by
      rw [Real.dist_eq, sub_zero, abs_of_nonneg (hg0 t hTt)] at hgt; exact hgt
    have hdrop := drop_of_deriv_le (a := t) (b := t + δ) (m := κ * (ε / 2)) (by linarith)
      (hwc.mono (Icc_subset_Ici_self.trans (Ici_subset_Ici.mpr hTt)))
      (fun x hx => hw x (le_trans hTt hx.1))
      (by
        intro x hx
        have hTx : T ≤ x := le_trans hTt hx.1
        have hl := hLip x t hTx hTt
        have hxt : |x - t| ≤ δ := by
          rw [abs_of_nonneg (by linarith [hx.1])]; linarith [hx.2]
        have : L * |x - t| ≤ ε / 2 := by
          calc L * |x - t| ≤ L * δ := by gcongr
            _ = ε / 2 := by rw [hδ]; field_simp
        have hgx : ε / 2 ≤ g x := by
          have := abs_sub_le_iff.mp hl; linarith [this.2]
        have := hdec x hTx
        nlinarith)
    have := anti s t hs hst
    have e : κ * (ε / 2) * (t + δ - t) = q := by rw [hq]; ring
    linarith
  -- iterate n times to push w below 0
  have iter : ∀ n : ℕ, ∃ s, T ≤ s ∧ w s ≤ w T - n * q := by
    intro n
    induction n with
    | zero => exact ⟨T, le_refl _, by simp⟩
    | succ n ih =>
      obtain ⟨s, hs, hws⟩ := ih
      by_cases hpos : w (s + 0) - q ≥ 0
      · obtain ⟨t, hst, hwt⟩ := bump s hs hpos
        refine ⟨t + δ, by linarith, ?_⟩
        push_cast; linarith
      · exfalso
        obtain ⟨t, hst, hwt⟩ := hcon (max s T)
        -- w s < q, but a bump from s still drops w by q, below zero
        have hTt : T ≤ t := le_trans (le_max_right _ _) hst
        have hgt' : ε ≤ g t := by
          rw [Real.dist_eq, sub_zero, abs_of_nonneg (hg0 t hTt)] at hwt; exact hwt
        have hdrop := drop_of_deriv_le (a := t) (b := t + δ) (m := κ * (ε / 2)) (by linarith)
          (hwc.mono (Icc_subset_Ici_self.trans (Ici_subset_Ici.mpr hTt)))
          (fun x hx => hw x (le_trans hTt hx.1))
          (by
            intro x hx
            have hTx : T ≤ x := le_trans hTt hx.1
            have hl := hLip x t hTx hTt
            have hxt : |x - t| ≤ δ := by
              rw [abs_of_nonneg (by linarith [hx.1])]; linarith [hx.2]
            have : L * |x - t| ≤ ε / 2 := by
              calc L * |x - t| ≤ L * δ := by gcongr
                _ = ε / 2 := by rw [hδ]; field_simp
            have hgx : ε / 2 ≤ g x := by
              have := abs_sub_le_iff.mp hl; linarith [this.2]
            have := hdec x hTx
            nlinarith)
        have h1 := anti s t hs (le_trans (le_max_left _ _) hst)
        have h2 := hlb (t + δ) (by linarith)
        have e : κ * (ε / 2) * (t + δ - t) = q := by rw [hq]; ring
        simp only [add_zero] at hpos
        linarith
  obtain ⟨n, hn⟩ := exists_nat_gt (w T / q)
  obtain ⟨s, hs, hws⟩ := iter n
  have := hlb s hs
  have : w T < n * q := by rwa [div_lt_iff₀ hqpos] at hn
  linarith

end Bio.oncolytic_virotherapy_abernathy_conjecture.Aux

-- ===== module KeyCert =====
namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Key

noncomputable section

def Wd (su si se sv p : ℝ) : ℝ := ((((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)-(1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)))*(1-(p + ((353:ℝ)/10000)*si)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)-((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)) + 2*(((1404637:ℝ)/40000)*su*(((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*(1-(p + ((353:ℝ)/10000)*si)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su))-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))/((567:ℝ)/10000) + ((-134579:ℝ)/25000)*su*(((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-(p + ((353:ℝ)/10000)*si)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-((322581:ℝ)/100000)*(p + ((353:ℝ)/10000)*si))/((353:ℝ)/10000) + ((-584573:ℝ)/1000000)*su*(((135796:ℝ)/10)*(p + ((353:ℝ)/10000)*si)-((112903:ℝ)/100000)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))/(31:ℝ) + ((-7137217:ℝ)/1000000)*su*((7:ℝ)+((301451:ℝ)/10000)*((322581:ℝ)/100000)*(p + ((353:ℝ)/10000)*si)-((741935:ℝ)/100000)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv))/((703:ℝ)/500) + ((-134579:ℝ)/25000)*si*(((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*(1-(p + ((353:ℝ)/10000)*si)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su))-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))/((567:ℝ)/10000) + ((12922497:ℝ)/1000000)*si*(((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-(p + ((353:ℝ)/10000)*si)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-((322581:ℝ)/100000)*(p + ((353:ℝ)/10000)*si))/((353:ℝ)/10000) + ((8397:ℝ)/125000)*si*(((135796:ℝ)/10)*(p + ((353:ℝ)/10000)*si)-((112903:ℝ)/100000)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))/(31:ℝ) + ((570539:ℝ)/500000)*si*((7:ℝ)+((301451:ℝ)/10000)*((322581:ℝ)/100000)*(p + ((353:ℝ)/10000)*si)-((741935:ℝ)/100000)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv))/((703:ℝ)/500) + ((-584573:ℝ)/1000000)*se*(((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*(1-(p + ((353:ℝ)/10000)*si)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su))-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))/((567:ℝ)/10000) + ((8397:ℝ)/125000)*se*(((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-(p + ((353:ℝ)/10000)*si)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-((322581:ℝ)/100000)*(p + ((353:ℝ)/10000)*si))/((353:ℝ)/10000) + ((25241:ℝ)/125000)*se*(((135796:ℝ)/10)*(p + ((353:ℝ)/10000)*si)-((112903:ℝ)/100000)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))/(31:ℝ) + ((-144141:ℝ)/500000)*se*((7:ℝ)+((301451:ℝ)/10000)*((322581:ℝ)/100000)*(p + ((353:ℝ)/10000)*si)-((741935:ℝ)/100000)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv))/((703:ℝ)/500) + ((-7137217:ℝ)/1000000)*sv*(((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*(1-(p + ((353:ℝ)/10000)*si)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su))-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))/((567:ℝ)/10000) + ((570539:ℝ)/500000)*sv*(((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-(p + ((353:ℝ)/10000)*si)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-((322581:ℝ)/100000)*(p + ((353:ℝ)/10000)*si))/((353:ℝ)/10000) + ((-144141:ℝ)/500000)*sv*(((135796:ℝ)/10)*(p + ((353:ℝ)/10000)*si)-((112903:ℝ)/100000)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))/(31:ℝ) + ((12922271:ℝ)/250000)*sv*((7:ℝ)+((301451:ℝ)/10000)*((322581:ℝ)/100000)*(p + ((353:ℝ)/10000)*si)-((741935:ℝ)/100000)*((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv))/((703:ℝ)/500)))

def Yq (su si se sv : ℝ) : ℝ := ((((567:ℝ)/10000)*su/((16323:ℝ)/1000000000))^2 + (((353:ℝ)/10000)*si/((11731:ℝ)/2500000000))^2 + ((31:ℝ)*se/((56439:ℝ)/1000000))^2 + (((703:ℝ)/500)*sv/((47177:ℝ)/50000))^2)

def hp (p : ℝ) : ℝ := ((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000))*(((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) - p*((((135796:ℝ)/10)*p/((112903:ℝ)/100000))+((322581:ℝ)/100000)))

def G0 (su si se sv p : ℝ) : ℝ := ((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)

def S0 (su si se sv : ℝ) : ℝ := (((1896652593:ℝ)/25000000)*(((1:ℝ)*su + ((616065066212:ℝ)/1075402020231)*si + ((-27387817:ℝ)/7586610372)*se + ((368423459270695:ℝ)/1518467652566172)*sv))^2 + ((28538935947671887485163:ℝ)/7621911818387212500000)*(((1:ℝ)*si + ((574772192263868045013:ℝ)/228311487581375099881304)*se + ((-39897176018829207568420829:ℝ)/80593955116225410258100312)*sv))^2 + ((20053345000127801031998408429:ℝ)/4566229751627501997626080000000)*(((1:ℝ)*se + ((-357755177659782623007656469841641:ℝ)/35394153925225568821477190877185)*sv))^2 + ((4480656813961920241557263845780765489372787567:ℝ)/708417530228782282518748123125945493500000000)*(((1:ℝ)*sv))^2)

def G1 (su si se sv p : ℝ) : ℝ := (((567:ℝ)/10000)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su))

def S1 (su si se sv : ℝ) : ℝ := (((238354423:ℝ)/50000000)*(((1:ℝ)*su + ((-967017985:ℝ)/476708846)*si + ((237374:ℝ)/238354423)*se + ((-107923816:ℝ)/238354423)*sv))^2 + ((39219432952836957:ℝ)/47670884600000000)*(((1:ℝ)*si + ((225252453937234:ℝ)/13073144317612319)*se + ((-44608197221433058:ℝ)/13073144317612319)*sv))^2 + ((8180071592358480017:ℝ)/32682860794030797500000)*(((1:ℝ)*se + ((-234316698907467830327:ℝ)/46743266242048457240)*sv))^2 + ((243329702724510917390804303:ℝ)/4674326624204845724000000000)*(((1:ℝ)*sv))^2)

def G2 (su si se sv p : ℝ) : ℝ := (p + ((353:ℝ)/10000)*si)

def S2 (su si se sv : ℝ) : ℝ := (((2190023553:ℝ)/100000000)*(((1:ℝ)*su + ((-733621433:ℝ)/730007851)*si + ((-4564592:ℝ)/2190023553)*se + ((377405390:ℝ)/2190023553)*sv))^2 + ((1074515326308598661:ℝ)/14600157020000000)*(((1:ℝ)*si + ((-872453698978389:ℝ)/1074515326308598661)*se + ((14169943997422107:ℝ)/2545663826757955217)*sv))^2 + ((2309211732035712168651377:ℝ)/161177298946289799150000000)*(((1:ℝ)*se + ((-222129722074309755953068775:ℝ)/47950102435800376207878593)*sv))^2 + ((16572579911942659960249928688707335143:ℝ)/1692638615983753280138114332900000000)*(((1:ℝ)*sv))^2)

def G3 (su si se sv p : ℝ) : ℝ := (((353:ℝ)/10000)-(p + ((353:ℝ)/10000)*si))

def S3 (su si se sv : ℝ) : ℝ := (((100639407:ℝ)/100000000)*(((1:ℝ)*su + ((-62872222:ℝ)/33546469)*si + ((249410:ℝ)/33546469)*se + ((-112876747:ℝ)/100639407)*sv))^2 + ((1114842165060317:ℝ)/1677323450000000)*(((1:ℝ)*si + ((44020983193071:ℝ)/2229684330120634)*se + ((-7817598407260793:ℝ)/2229684330120634)*sv))^2 + ((63183374728328494683:ℝ)/222968433012063400000000)*(((1:ℝ)*se + ((-497674870959558404171:ℝ)/63183374728328494683)*sv))^2 + ((246356964562503894536822161:ℝ)/3159168736416424734150000000)*(((1:ℝ)*sv))^2)

def G4 (su si se sv p : ℝ) : ℝ := ((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)

def S4 (su si se sv : ℝ) : ℝ := (((654356663:ℝ)/12500000)*(((1:ℝ)*su + ((-1162938533:ℝ)/5234853304)*si + ((-22624263:ℝ)/2617426652)*se + ((-14504813:ℝ)/2617426652)*sv))^2 + ((2697887343979387:ℝ)/167515305728000)*(((1:ℝ)*si + ((-40854806622358606:ℝ)/8430897949935584375)*se + ((337291537426304742:ℝ)/8430897949935584375)*sv))^2 + ((201930834904083986300991:ℝ)/843089794993558437500000000)*(((1:ℝ)*se + ((-1137942982428162075252979:ℝ)/67310278301361328766997)*sv))^2 + ((1010970470703124384060176780523:ℝ)/2243675943378710958899900000000)*(((1:ℝ)*sv))^2)

def G5 (su si se sv p : ℝ) : ℝ := ((31:ℝ)-((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))

def S5 (su si se sv : ℝ) : ℝ := (((2774729:ℝ)/12500000)*(((1:ℝ)*su + ((-3129487:ℝ)/22197832)*si + ((1873113:ℝ)/22197832)*se + ((-92033139:ℝ)/11098916)*sv))^2 + ((20055588802843:ℝ)/17758265600000)*(((1:ℝ)*si + ((-122598413860049:ℝ)/2506948600355375)*se + ((-4978699923610122:ℝ)/2506948600355375)*sv))^2 + ((99469273999328978207:ℝ)/250694860035537500000000)*(((1:ℝ)*se + ((-1111471148423265839329:ℝ)/99469273999328978207)*sv))^2 + ((32848351168399908435561893:ℝ)/497346369996644891035000000)*(((1:ℝ)*sv))^2)

def G6 (su si se sv p : ℝ) : ℝ := (((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-((138600:ℝ)/148387))

def S6 (su si se sv : ℝ) : ℝ := (((176984483:ℝ)/2000000)*(((1:ℝ)*su + ((-2428969493:ℝ)/4424612075)*si + ((-698793307:ℝ)/8849224150)*se + ((-107965946:ℝ)/4424612075)*sv))^2 + ((1018921655513843177:ℝ)/442461207500000000)*(((1:ℝ)*si + ((-123399153654091726:ℝ)/1018921655513843177)*se + ((3749077247100316494:ℝ)/1018921655513843177)*sv))^2 + ((312106626770902798186751:ℝ)/203784331102768635400000000)*(((1:ℝ)*se + ((-1652883895671379682178024:ℝ)/44586660967271828312393)*sv))^2 + ((976370482455682739424934921073:ℝ)/2229333048363591415619650000000)*(((1:ℝ)*sv))^2)

def G7 (su si se sv p : ℝ) : ℝ := (((703:ℝ)/500)-((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv))

def S7 (su si se sv : ℝ) : ℝ := (((162245009:ℝ)/50000000)*(((1:ℝ)*su + ((-872095567:ℝ)/324490018)*si + ((-3292269:ℝ)/324490018)*se + ((581319989:ℝ)/324490018)*sv))^2 + ((3209387478717297:ℝ)/32449001800000000)*(((1:ℝ)*si + ((70005296350531:ℝ)/3209387478717297)*se + ((-3799100343142193:ℝ)/1069795826239099)*sv))^2 + ((34048158330929746999:ℝ)/160469373935864850000000)*(((1:ℝ)*se + ((-65744843517106284579:ℝ)/68096316661859493998)*sv))^2 + ((132277959198432681471136901:ℝ)/6809631666185949399800000000)*(((1:ℝ)*sv))^2)

def G8 (su si se sv p : ℝ) : ℝ := (((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-139*(((((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000)) + ((703:ℝ)/500)*sv)-((100000:ℝ)/16129))+((1:ℝ)/10000))

def S8 (su si se sv : ℝ) : ℝ := (((23823:ℝ)/50000000)*(((1:ℝ)*su + ((-37328:ℝ)/7941)*si + ((-3833:ℝ)/47646)*se + ((300878:ℝ)/23823)*sv))^2 + ((2685047763:ℝ)/264700000000)*(((1:ℝ)*si + ((143671286:ℝ)/8055143289)*se + ((-22578884917:ℝ)/8055143289)*sv))^2 + ((40128050356723:ℝ)/193323438936000000)*(((1:ℝ)*se + ((-92297701580438:ℝ)/1003201258918075)*sv))^2 + ((323752236054379642759:ℝ)/100320125891807500000000)*(((1:ℝ)*sv))^2)

def G9 (su si se sv p : ℝ) : ℝ := (1+((1:ℝ)/10000)-((1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + ((567:ℝ)/10000)*su)-(p + ((353:ℝ)/10000)*si)-((31935519:ℝ)/135796000000)*((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se))

def S9 (su si se sv : ℝ) : ℝ := (((43358263:ℝ)/50000000)*(((1:ℝ)*su + ((-76034808:ℝ)/43358263)*si + ((450708:ℝ)/43358263)*se + ((-10451331:ℝ)/6670502)*sv))^2 + ((2439788994986657:ℝ)/4335826300000000)*(((1:ℝ)*si + ((55732479137133:ℝ)/2439788994986657)*se + ((-8838866707552115:ℝ)/2439788994986657)*sv))^2 + ((25623072462111460957:ℝ)/121989449749332850000000)*(((1:ℝ)*se + ((-37249965848816888023:ℝ)/51246144924222921914)*sv))^2 + ((45666230075163731283135367:ℝ)/2562307246211146095700000000)*(((1:ℝ)*sv))^2)

def G10 (su si se sv p : ℝ) : ℝ := (((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-1*((p + ((353:ℝ)/10000)*si)-((132867:ℝ)/22630784950))+((1:ℝ)/10000))

def S10 (su si se sv : ℝ) : ℝ := (((82228107:ℝ)/6250000)*(((1:ℝ)*su + ((-10764323:ℝ)/657824856)*si + ((-11239867:ℝ)/1315649712)*se + ((-92991775:ℝ)/657824856)*sv))^2 + ((27563016305598547:ℝ)/6578248560000000)*(((1:ℝ)*si + ((-1603549829402777:ℝ)/275630163055985470)*se + ((22885428249591283:ℝ)/137815081527992735)*sv))^2 + ((6473948780578760561431:ℝ)/27563016305598547000000000)*(((1:ℝ)*se + ((-7296258323941406993216:ℝ)/497996060044520043187)*sv))^2 + ((3833536206345174608678404781:ℝ)/9959921200890400863740000000)*(((1:ℝ)*sv))^2)

def G11 (su si se sv p : ℝ) : ℝ := (((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-3*((p + ((353:ℝ)/10000)*si)-((1195803:ℝ)/67881064550))+((1:ℝ)/10000))

def S11 (su si se sv : ℝ) : ℝ := (((158024183:ℝ)/50000000)*(((1:ℝ)*su + ((20381638:ℝ)/158024183)*si + ((-943781:ℝ)/158024183)*se + ((-178295899:ℝ)/316048366)*sv))^2 + ((34884913040262707:ℝ)/15802418300000000)*(((1:ℝ)*si + ((-175090176728794:ℝ)/34884913040262707)*se + ((2154272692138926:ℝ)/34884913040262707)*sv))^2 + ((751652484363876052737:ℝ)/3488491304026270700000000)*(((1:ℝ)*se + ((-1174872631707793181044:ℝ)/250550828121292017579)*sv))^2 + ((2074223811044248693291269941:ℝ)/16703388541419467838600000000)*(((1:ℝ)*sv))^2)

def G12 (su si se sv p : ℝ) : ℝ := (((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-10*((p + ((353:ℝ)/10000)*si)-((132867:ℝ)/2261384950))+((1:ℝ)/10000))

def S12 (su si se sv : ℝ) : ℝ := (((94794239:ℝ)/100000000)*(((1:ℝ)*su + ((41609888:ℝ)/94794239)*si + ((42732:ℝ)/94794239)*se + ((-149648856:ℝ)/94794239)*sv))^2 + ((9071932627995267:ℝ)/9479423900000000)*(((1:ℝ)*si + ((-21134678160860:ℝ)/9071932627995267)*se + ((-2615789378140543:ℝ)/9071932627995267)*sv))^2 + ((193997182179615369769:ℝ)/907193262799526700000000)*(((1:ℝ)*se + ((-735854341322055409273:ℝ)/193997182179615369769)*sv))^2 + ((489801461685377765645084409:ℝ)/4849929554490384244225000000)*(((1:ℝ)*sv))^2)

def G13 (su si se sv p : ℝ) : ℝ := (((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-30*((p + ((353:ℝ)/10000)*si)-((1195803:ℝ)/6772864550))+((1:ℝ)/10000))

def S13 (su si se sv : ℝ) : ℝ := (((37953:ℝ)/78125)*(((1:ℝ)*su + ((1783607:ℝ)/3036240)*si + ((561109:ℝ)/48579840)*se + ((-151407913:ℝ)/48579840)*sv))^2 + ((8112307559141:ℝ)/18976500000000)*(((1:ℝ)*si + ((256320796957:ℝ)/129796920946256)*se + ((-110777983428049:ℝ)/129796920946256)*sv))^2 + ((174491438360787693:ℝ)/830700294056038400000)*(((1:ℝ)*se + ((-33887597550885678589:ℝ)/21811429795098461625)*sv))^2 + ((11349335360793787514113231:ℝ)/272642872438730770312500000)*(((1:ℝ)*sv))^2)

def G14 (su si se sv p : ℝ) : ℝ := (((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-100*((p + ((353:ℝ)/10000)*si)-((132867:ℝ)/224444950))+((1:ℝ)/10000))

def S14 (su si se sv : ℝ) : ℝ := (((1977227:ℝ)/10000000)*(((1:ℝ)*su + ((1971261:ℝ)/9886135)*si + ((552953:ℝ)/19772270)*se + ((-99922223:ℝ)/19772270)*sv))^2 + ((10588872122051:ℝ)/123576687500000)*(((1:ℝ)*si + ((110292306464:ℝ)/10588872122051)*se + ((-83040798538791:ℝ)/42355488488204)*sv))^2 + ((440781956210637637:ℝ)/2117774424410200000000)*(((1:ℝ)*se + ((-188666106250999727:ℝ)/440781956210637637)*sv))^2 + ((227019347504876952313331:ℝ)/17631278248425505480000000)*(((1:ℝ)*sv))^2)

def G15 (su si se sv p : ℝ) : ℝ := (((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-300*((p + ((353:ℝ)/10000)*si)-((62937:ℝ)/34844450))+((1:ℝ)/10000))

def S15 (su si se sv : ℝ) : ℝ := (((11504153:ℝ)/100000000)*(((1:ℝ)*su + ((-4222926:ℝ)/11504153)*si + ((370006:ℝ)/11504153)*se + ((-61500333:ℝ)/11504153)*sv))^2 + ((4622435136957:ℝ)/287603825000000)*(((1:ℝ)*si + ((308589793015:ℝ)/18489740547828)*se + ((-8616793566019:ℝ)/3081623424638)*sv))^2 + ((384454834986969787:ℝ)/1848974054782800000000)*(((1:ℝ)*se + ((-130063960740542874:ℝ)/384454834986969787)*sv))^2 + ((109955397310541256484327:ℝ)/9611370874674244675000000)*(((1:ℝ)*sv))^2)

def G16 (su si se sv p : ℝ) : ℝ := (((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-1000*((p + ((353:ℝ)/10000)*si)-((132867:ℝ)/20750950))+((1:ℝ)/10000))

def S16 (su si se sv : ℝ) : ℝ := (((2572017:ℝ)/100000000)*(((1:ℝ)*su + ((-1505638:ℝ)/2572017)*si + ((82084:ℝ)/2572017)*se + ((-4594264:ℝ)/857339)*sv))^2 + ((229647465017:ℝ)/64300425000000)*(((1:ℝ)*si + ((7830906119:ℝ)/459294930034)*se + ((-666995531472:ℝ)/229647465017)*sv))^2 + ((4775410802005917:ℝ)/22964746501700000000)*(((1:ℝ)*se + ((-1785394879115440:ℝ)/4775410802005917)*sv))^2 + ((125406522128732494469:ℝ)/9550821604011834000000)*(((1:ℝ)*sv))^2)

def G17 (su si se sv p : ℝ) : ℝ := (((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)-3000*((p + ((353:ℝ)/10000)*si)-((1195803:ℝ)/50962550))+((1:ℝ)/10000))

def S17 (su si se sv : ℝ) : ℝ := (((138149:ℝ)/100000000)*(((1:ℝ)*su + ((-91624:ℝ)/138149)*si + ((3488:ℝ)/138149)*se + ((-583505:ℝ)/138149)*sv))^2 + ((215306483:ℝ)/215857812500)*(((1:ℝ)*si + ((68752065:ℝ)/6889807456)*se + ((-1695459757:ℝ)/984258208)*sv))^2 + ((71588552618019:ℝ)/344490372800000000)*(((1:ℝ)*se + ((-20232164522465:ℝ)/71588552618019)*sv))^2 + ((8998732041944138789:ℝ)/894856907725237500000)*(((1:ℝ)*sv))^2)

def G18 (su si se sv p : ℝ) : ℝ := (((22:ℝ)/625)-(p + ((353:ℝ)/10000)*si)-((((135796:ℝ)/10)*p/((112903:ℝ)/100000)) + (31:ℝ)*se)^2/(2*((135796:ℝ)/10)))

def S18 (su si se sv : ℝ) : ℝ := (((118157823:ℝ)/10000000)*(((1:ℝ)*su + ((39746773:ℝ)/131286470)*si + ((-192987587:ℝ)/590789115)*se + ((-378302:ℝ)/1875521)*sv))^2 + ((143750770832672839:ℝ)/13128647000000000)*(((1:ℝ)*si + ((-19657229739708178:ℝ)/143750770832672839)*se + ((5673420818122190:ℝ)/143750770832672839)*sv))^2 + ((5209261388583106455366511:ℝ)/129375693749405555100000000)*(((1:ℝ)*se + ((-99886964816604353658334371:ℝ)/5209261388583106455366511)*sv))^2 + ((1527932301219844528453746214090997:ℝ)/520926138858310645536651100000000)*(((1:ℝ)*sv))^2)

def S0' (su si se sv : ℝ) : ℝ := (((1943363427622286331740803183241104663052485082265931506403114600122551143492745410242245378507541468153667742584657907:ℝ)/5190094303027311411766213240642397037298475575894201813315987289681679450568677812500000000000000000000000000000000000)*((((36591517145180856311470807532201014822419553151726716256791496913422169484477558501025720514632330649469056250000000000000:ℝ)/65975245004348998676268527267852262205968816057846108710879337559560488770435213932313988354952525302348866193006551284743)*su*se + (1:ℝ)*su + ((165239932495331040827032721583222459156285626380325526269477797551289207251139282728644166687912141065725796250000000000000:ℝ)/461826715030442990733879690874965835441781712404922760976155362916923421393046497526197918484667677116442063351045858993201)*si*se + ((-110518005694410930746620395030808713490633022419094113626444376170096363753128428744588339990393129570827937468204020291425731:ℝ)/46341696932326630763914319011981203138755756094774097272784503159420370499376661109539914787790039829983220966480288455849910)*si + ((-99547515740740063054343976203819328059817422451068952630765224031176836504788439976220072375526733028846167500000000000000:ℝ)/461826715030442990733879690874965835441781712404922760976155362916923421393046497526197918484667677116442063351045858993201)*se^2 + ((5593528924332852707830857778612164400719832744932813907840268726510107452183571782559430002265143819287025000000000000000:ℝ)/65975245004348998676268527267852262205968816057846108710879337559560488770435213932313988354952525302348866193006551284743)*se*sv + ((98020403692090547104598207654912946011419055728176284883273685757951934840019854141230492908902914822576347396182548090003:ℝ)/424226519432806994787358630885616942421042231033241518190267901633752301868748859328830954901303764790604899867517897808565)*se + ((-71373803334528879533717587513731713845278727702393368569539205209330501558184581784039784221405117624647280308512889421402:ℝ)/28281767962187132985823908725707796161402815402216101212684526775583486791249923955255396993420250986040326657834526520571)*sv))^2 + ((2397941710572749155675998729623583002559675329659701720848306622179226386167619754664458382933352438373743626932185035142214555546477579872738738790933786535804464070008247718647861575627338036319701326580421220217458616652471062002768500805915228335221:ℝ)/506560483362206150249250857735785142604900085272922366063763600149377886901795111356021395047383837069455355871560453764568049173963900925349754716507900103769816429519581723755866750087785900656063658858529386031250000000000000000000000000000000000000)*((((-16787444695849194635273009478756663103882543915508962510355482231830523624440390645582133979457637392266404336861480081707529771265370048246144307783181495151101818678211806766900518962659189271935681168859088510792422894207806674747483779187500000000000000:ℝ)/81407723132234261086044480871991019353898417766617213721079161516362556584004523051103697642204381930350222390720749758043041946247367359099607443213411119104025750712710001800376252630972498995017540336078720005162502576734740083931987833860016086752417729)*su*se + ((-11777985656311706590291504884851366891017866887535073088912860236901679560103794313715211004817837702552896285672884547685716393837642451982160937758946597712748058020568369510632927163077142016060422610986464036836128692735087762514057590662500000000000000:ℝ)/81407723132234261086044480871991019353898417766617213721079161516362556584004523051103697642204381930350222390720749758043041946247367359099607443213411119104025750712710001800376252630972498995017540336078720005162502576734740083931987833860016086752417729)*si*se + (1:ℝ)*si + ((380113541413204375108810553022018838055096620089553611124222279768075301563847630753427703283493885325213869897335048457433699864922311333555551108076161275753226914782858012176041956531441965566327068925629176953675103614514212343511533975000000000000000:ℝ)/4788689596013780063884969463058295256111671633330424336534068324491915093176736650064923390717904819432366022983573515179002467426315727005859261365494771712001514747806470694139779566527794058530443549181101176774264857454984710819528696109412710985436337)*se^2 + ((1739290259162060558311060924235931593331919569881985615079770822975701376300228572342243722610309148260588493894118354629465932126647030746374214801750881646955170188035155907916679378729264410178199177902998671624346458132042289502666048375000000000000000:ℝ)/81407723132234261086044480871991019353898417766617213721079161516362556584004523051103697642204381930350222390720749758043041946247367359099607443213411119104025750712710001800376252630972498995017540336078720005162502576734740083931987833860016086752417729)*se*sv + ((-3812169224467701309448961526964798045929184988040099898884669273247611635807498218361203950193444260727980976806147113027740351503724376545916344596970285215887313223824826141603015672283758015859264448009488283985435287568198621700935918004571241716782:ℝ)/50356775922027732269195973322095243053753181922853736137814439065763754109520014847953626041600401205848616165575885737986505666476029177327513514609609517251893745470173202091605093088174098762713727858188845624566630949701892302058138516924219795039641)*se + ((-9602297190950919578366774043117706151465459285261738629289429513420994124836989611297848141790942995134202190950877134124176895483642498911284001491462747429485299478127854660181521170296000602731091539163106118045885984212131597693395162812023820227130:ℝ)/16785591974009244089731991107365081017917727307617912045938146355254584703173338282651208680533467068616205388525295245995501888825343059109171171536536505750631248490057734030535031029391366254237909286062948541522210316567297434019379505641406598346547)*sv))^2 + ((5967609783468461933476733879854659568680838712220906026861751993731555902301641152655422525242529437033519690003210693056032730580943137879910667458780581321453233722687637917562494784777915791931166280944021223563692045660803351063134233620654305834125613426195795825653941297495669867295190111765054476340242701540001830967691122555532345629048145597715161679170491937561:ℝ)/627564896357027459412647411064946383237308769553849639708793194663972904262377895283570640071243080100258732765461111380189875826407275643637669009164531307103832245147259918316589432669986097844874190360641022997208192860040885346205143523909979715949133294583154599859813185372955838938864565926629579406863482180591895591462690114815625000000000000000000000000000000000000)*((((321163881954661408344717159603008017652651543768808379935149087190693220338672510433216034446978734911752777176663712593323579336013168114588213681610534902542945058256363297713411652273483600966378913748538702065021797595905918566141496984771199288285807953945643306627592050177627954262374324922277487530853575052228819303710833461822980193729664220378439177000000000000000000:ℝ)/202594384538970814179601638487185837697145793441187538705929618435192591327238415491498939309458631857850959955918999818559255170492438587885087249558141955282015831651522619663329135448425463220271164071768576518763781258138612965242344097187593028762730450205921072485125653108680496324804409104311834417274899474581522159522145919637767601760555494896832023846159030788258389)*su*se + ((238208866781897015351952687029564248110420691371671468801174011344416493994387473870544845937438550443926462526623902082811290896845509972186962689086381139117131339625625615572583032056148972139436694894436900487875775959104463583513158718278214571600668174635358234784072297147696293572545475372370373401741852989966830909843756606491054614052080607855849949350000000000000000:ℝ)/202594384538970814179601638487185837697145793441187538705929618435192591327238415491498939309458631857850959955918999818559255170492438587885087249558141955282015831651522619663329135448425463220271164071768576518763781258138612965242344097187593028762730450205921072485125653108680496324804409104311834417274899474581522159522145919637767601760555494896832023846159030788258389)*si*se + ((-126691383380615675288089862639909547578764016396989235979152884447445869342326161088677093397296666944612449763987011169988001736668525639797476983237209110006145548615371608644296176760555108336166152589565305075641676201333425166650976190817238990551016838486624630197780852089984381199231594329458080304132292793878142050183578087957886697799905613251010222531250000000000000:ℝ)/202594384538970814179601638487185837697145793441187538705929618435192591327238415491498939309458631857850959955918999818559255170492438587885087249558141955282015831651522619663329135448425463220271164071768576518763781258138612965242344097187593028762730450205921072485125653108680496324804409104311834417274899474581522159522145919637767601760555494896832023846159030788258389)*se^2 + ((-71927790205112112417529595415433743241811468004478344140009993799861130132293813736182022667394395542884268648543294147037316072714816559301661615843119974479595253996329160324776084047247115758104223041110427778969692741425735479761309227186815902513760908439966391855631603093950725264669922648445057949393012480640458071384119830497793846139887352132990007787500000000000000:ℝ)/4206812808368041023847022257998623571005439122631717715481950312213116749324421215794066210366993943871846403790553349173612769128460636560202105829060241777326564033705146161244422636076128736279748289254959265360212634360172375101796909782777667009014344054275890505132315032197895011920938612577769267605767030266310430724195147625419527260086828805798923789276125756956188901)*se*sv + (1:ℝ)*se + ((-154163488001143705920633843623783827964765732619913779679954837822566868593237176023575966216368650994980169202781831419167273668990393814999734135693986390285248263438524412996052365750674485687293675361974408542677741229587596712730450555862820843006978929179236561750588770705185562885328447681487252482360583295378710826455900621058227377816357133254101624881952918752323969:ℝ)/27385361296336771812724731774653032760676368850381737757268579899234110035662231249535733968337967586546821857424733870434134200635948059730910052968344087684148889553413570403694288567345855569172122063252113394933782797537426578028722998085182609472802440012812507043925936614207629021017627422889834991925373757367068402310734561407337934091701940147914876945713387501467429)*sv))^2 + ((1176135896497317508061981327785426981091391109441704522473151202070823852320919559297271370034956538086787476108237746997190370813981943111623096745819064447297508753281775172602257181605590557754942681602829506083971733783432706613917600691026519045656918226521550852720453846119666400568959920935993734485153693919959032251408158035082356915180652473521248600004050265058182514206142289367145696217226760131671465564012250574075176913152496089766477387623353225729272635678264023360329699459352219:ℝ)/229402446612075227702425194445317911425540547716784930618794508246400294947433358663238743117714685659343813273985420097988371415299949966354567552412882204242641506225915370554732744616174107769891253715519180464379133232910090515958681750271330990859302436583249740599843330148742967709338184736165470717423975636674100021986098951687373831890926490940905089581921941970383396423301917574771043097204952428685174009957873879961437825005978501316246606516490625000000000000000000000000000000000000)*((((368461559242289906910810392562987188188744123957606514451262353132624154812838152487293003236324516642425358172174597632401890309565415248354998150269572295456470346348653105301473228683549693222914224548296820077401729373551699613768275745068986049487565242497015998383067154064612544686597817736315216429149303977548705273400455847882242358234206948030584038802383736648853802768340162454725053768120642561660125095211136860471502789393726319299809550276496081448704266932077116435062500000000000000:ℝ)/39928637550187432081196204096987460581071636774436426833441010159102398962442898118583065741316739511508348026398563272807615898763872986696492511423811418921303124665162985334674029058328193845222549097734458902044756390213756956835888625859659295081006716872180129899006687621916554632915620355856051292036482754888689185903055557133010934913467970823572868721537502448460238174784324581725229240878631279710114584432651894739278181024614089751482140832425218660283076708641385329059832966945548482831)*su*se + ((372591120691775581497087519580844197077457831016318379858118055567607453456372474717305925211625577166502479171889588359824953044084261680226420939885002203237330946936296283641887336741926311791749451145025871715297485909787551286323295243734404869922210344229666699434921545072807004219974936385246770125075921561867620025428916449970415870916893325913249559982740704479214613358521141463747452639965632438895345208864297581050212107589224431626979580276522178666012416802832733122737500000000000000:ℝ)/39928637550187432081196204096987460581071636774436426833441010159102398962442898118583065741316739511508348026398563272807615898763872986696492511423811418921303124665162985334674029058328193845222549097734458902044756390213756956835888625859659295081006716872180129899006687621916554632915620355856051292036482754888689185903055557133010934913467970823572868721537502448460238174784324581725229240878631279710114584432651894739278181024614089751482140832425218660283076708641385329059832966945548482831)*si*se + ((-109298635847888795637238640365195524288642301810637915184511327115407941580018719560052895958011962268999217431870399077417304265519369002555982464615080797199296031645240828157281877159529916462142764757979838308155299281203665119114155831184548841015811723950173218306980359740210100815279723569277167055781615946218446500965373590858239713060166782964234123166545180328329686274266545382726597075028206031004630083903696056777613788179466882794032600898770847591823167210984564085981250000000000000:ℝ)/39928637550187432081196204096987460581071636774436426833441010159102398962442898118583065741316739511508348026398563272807615898763872986696492511423811418921303124665162985334674029058328193845222549097734458902044756390213756956835888625859659295081006716872180129899006687621916554632915620355856051292036482754888689185903055557133010934913467970823572868721537502448460238174784324581725229240878631279710114584432651894739278181024614089751482140832425218660283076708641385329059832966945548482831)*se^2 + ((-1130038807307111858019536623877080377927138916609805372055906657457181428300419255958440160348373615120360914284412693928997407936562372673110462247091840484173844403028567566527204918789683875090486333107112903022658636423772434615722672680388309382770039965537486058364059691369765859712152485442993717404180823260592811829215830819960878605362363591630240466761262949389050081022026434283444656439776714052483122442529333233295502568233343009577609986413443350270043946934636949051100000000000000000:ℝ)/39928637550187432081196204096987460581071636774436426833441010159102398962442898118583065741316739511508348026398563272807615898763872986696492511423811418921303124665162985334674029058328193845222549097734458902044756390213756956835888625859659295081006716872180129899006687621916554632915620355856051292036482754888689185903055557133010934913467970823572868721537502448460238174784324581725229240878631279710114584432651894739278181024614089751482140832425218660283076708641385329059832966945548482831)*se*sv + (1:ℝ)*sv))^2 + ((49293643179594923738827525378010004093262448501713690000759481624030077770999139839233930467187814950471302493856558681717144116906965058235828475208646690625470206057868772457450365645369136106215561399730469966111873323164631746709431697437480591869895962589103542269050782726622158383175826685942142129241362532777070725939077925566709725293525994334809248132495056748784851866091186887115997624547428102250222748214621501787613781882250412334087031429654493261271770257736300694172807023955871118858394696759:ℝ)/637899913501794414929190556653471670243200469108396355091053578301819925823987740342483058283276230435857368069743446846374471598651634835463164362506811228686738719650643853706752288235851224871275444385405715419067028090054981142410156686733916898214163308749949755266530841447738876815459950805156275441574848492101698433987215580756982696177564301877400150695283139116600765080354369517642262352277013324648790600896046670354708220049234697869678681938825293316682433497254772017059891479922082561708056000000)*(((1:ℝ)*su*se + ((-1290783971512453590291932440785087041949462700389398246490821222801063300986478068198663913384606303414125919158015782623031434914217757368883675835593612450416131641283140608696976463104358015971518482106941560754545649909716351425180962642158626583366279438341667581929204098140191083693558617807703534042400020820743304306199579168255543666493191667420660035828631228173827606118508878096750652944925595330761336969424865744914868911112716120177100884148843361420346168587882539870630504812539076439760855306137:ℝ)/931102148947904115066742146029077855094957360587925255569901319565012580118872641407752019935769837953346824883957219543546055541576006655565648976163326378481103892204187924196284684412528126450738381994908877137668718326443044104511487618263522290875812626683066909526514784836196325015543392956684906885670181174678002601071471927371183699988824337435285798058239960810380535248389085645524399574784753042504207466276183922654926991109174455199421704782362650490688993757241235334375243785833121133991899827670)*si*se + ((-258476324743593534993444801535089283726031238427326424343437758402558173833444508516568162815691562312076941137576145714944251676167079763276579518306204864099169327720373088867080409856100756085411928688821421691415111468304408538375676962873416678543966277773775943944525005337647767652029062477544002324335664150045842615044141836508526319510595940773868843666001445451670514591089723385045185034759894496348353090430647239200260964101054426891728530450918454906305982277834276174369246338553778700334242932552:ℝ)/4189959670265568517800339657130850347927308122645663650064555938042556610534926886334884089710964270790060711977807487945957249937092029950045420392734968703164967514918845658883281079856376569028322718977089947119509232468993698470301694282185850308941156820073801092869316531762883462569945268305082080985515815286051011704821623673170326649949709518458786091262079823646712408617750885404859798086531388691268933598242827651947171459991285048397397671520631927208100471907585559004688597036249045102963549224515)*se^2 + ((-13681851274485948313142963335758754152045928630972123432004818509637786880436783798063546320473192366889978581355573373814980489257565260005304612258747362485836672183296585040862816131387648198484475482336807805952367099641361391699572032296341371963450780924518514127037968385152157148812709214874603513087757404387406700108176925860914205055111244875384980698927236741340006432785806786372662901478807188721652129199763043793254521863242612236431013088472417686876401292043570684115958102052611564374360045020:ℝ)/13301459270684344500953459228986826501356533722684646508141447422357322573126752020110743141939569113619240355485103136336372222022514380793794985373761805406872912745774113202804066920178973235010548314212983959109553118949186344350164108832336032726797323238329527278950211211945661785936334185095498669795288302495400037158163884676731195714126061963361225686546285154434007646405558366364634279639782186321488678089659770323641814158702492217134595782605180721295557053674874790491074911226187444771312854681)*se*sv))^2 + ((10012750494899620527952829801166162128239561632222122031661949874004180408173818357560463131445024756066429812157893567020117189556764006523838423550870011914000548878050779148296007552704729729307035017548074981609264049009691045804776735716933252651071335962786542579593342887873565379803257214710811338999734556882350590485250579887394273061085909904876835399325586426471239434467221460496820969207836563683130105942536554579179574011615012198903967574621084981668048740152140436290115792974442249816617840118604200164933694661:ℝ)/85850195498233219123576459811480558409584199895777404787686339596338821406982832986775964208289322865071619154579880426215220419898731339355655973763876630276439524835288059179406657154544321889614344579831030939457683067723873726897483974562543118109532851699594437922195585316942910544756449855961523955215842790220417842504229685623635854765145868976405318446881613439587805348053484057377543303975129200698089823437267407447976891230571434253012629596166410337647095490807481442148101854478632457500001744409248976773600000000)*(((1:ℝ)*si*se + ((-907523556344983228994161310160469028849872614755938076166031437217403497467604547388858567879055262909720538880768893193222514589216944009943241172691492706900225110551122414066639135881073902929192124005135041162625162813376041342973156257490589319593509143333012498276686635311020474020608218376021000349795680506944929416028732259947188152555712118592817435371305080815012950617895217511917722198786122371819300628088791293052447175502340324792924684969043314957950775788208928647097741204215431656425483226715941529344913892:ℝ)/10012750494899620527952829801166162128239561632222122031661949874004180408173818357560463131445024756066429812157893567020117189556764006523838423550870011914000548878050779148296007552704729729307035017548074981609264049009691045804776735716933252651071335962786542579593342887873565379803257214710811338999734556882350590485250579887394273061085909904876835399325586426471239434467221460496820969207836563683130105942536554579179574011615012198903967574621084981668048740152140436290115792974442249816617840118604200164933694661)*se^2 + ((-9925176461823984781951902245385331072187947929052050963238548166204501202044890551175028852825213740434626686169463092011195335845886125291538332018347325526733155477310736620064235352287935189439524604490797649535787279863273661843942367184465988599891433377706703279670595064751965267702481824954753319988861085374685680094901178497444326043620619279792603394690861886136427427733205867612053009939391688450651568617121830691464783518988833914926741853379793855094691597161331418999373118623762890389261897271917212195149933070:ℝ)/10012750494899620527952829801166162128239561632222122031661949874004180408173818357560463131445024756066429812157893567020117189556764006523838423550870011914000548878050779148296007552704729729307035017548074981609264049009691045804776735716933252651071335962786542579593342887873565379803257214710811338999734556882350590485250579887394273061085909904876835399325586426471239434467221460496820969207836563683130105942536554579179574011615012198903967574621084981668048740152140436290115792974442249816617840118604200164933694661)*se*sv))^2 + ((61049845948183960290173990078722018462328434499010851698853968296878270546362473502359136312215628740756324802254364367156868890015745194287730514688833122091148883597401882442206219868982501593502050212272648482997697040158633292121375604700970356769926418952601152619978353153308020630182671780901309933873896142738288986535094992954863769873043276647639735091938914430162326982963549416271369042935303187195820948419339315835229096486560645794174507183308190707960318604036921468324630447283599874485989342942336202727188376068857020542325419:ℝ)/58161808638620500868387041170208078095986345750968482082039466415183738028895809552062215491219018889767450865771510168780627521156793710394972112957381700816206059331324072113239112829033642032873796916631704930125462012290304721633800638127734501050686859858691979048711265905158998963833160982783765235980887425376451178405044674316704380498004236906653424063166127722465190729078889457103797720272511487988647133301188248173540444333766454349380541205901563523890739420666191279459396409525970904013287346274109513950640589436560184915440000000)*(((1:ℝ)*se^2 + ((-35513072233484445823208353234056698516152778809122409513881537385180547170360387332661099608572983259268565882597443244033960306868082525846477227609061618916636638066807828482937167385565815112250504530864848643833418682950537588503834516657156463614099953583773952188726268453364415464991339672489062186599591650444963296997047401494379048371558815658428798264078679556612023662213780730136948107133674371050830562255263575510555148519308462890612406651754289540732999699918777619408597556342130262023781533427314113835866955880330272689770689:ℝ)/1969349869296256783553999679958774789107368854806801667704966719254137759560079790398681816523084798088913703298527882811511899677927264331862274667381713615843512374109738143296974834483306503016195168137827370419280549682536557810366954990353882476449239321051650084515430746880903891296215218738751933350770843314138354404357902998543992576549783117665797906191577884843946031708501594073269969126945264103090998336107719865652551499566472444973371199461554538966461890452803918333052595073664512080193204611043103313780270195769581307816949)*se*sv))^2 + ((6318939553778137863115908252686260451341621210790286053069595849556390768086594455174314050972345661747475221370407691392797559608468113230635340543047428001873665316763087610916785541617626251098678562589776632716261643881889983286557659131106273948967822857341788917600312985523916367021686374409265311663496727765620705674492747401815595470463183209108163550672754618909790797208750332977269557327372103073554986150827461016772978776875551856867034438563175518966765879958358051957547715408095267655298980778123861339181997563153235919241778504531466446165607:ℝ)/64097566771286680190233135298614496951879227180784654763007270114666230252056360428369908604106658160341105303741938376651987264177946449649742373377222914318172947505935585021067094361999625733592796440855531985975347439640344060666504270647003375075579722079003709918692697098594291199093925225482871960645637698427789598490783969835930578800140038678470937098334273073229725942640320420854748762196094475527931931344091512588640950212498638823819378187335912313506391030003120791325531143572791551638913579439429833188558487491918452562502281628286335760000000)*(((1:ℝ)*se*sv))^2)

def Cert (su si se sv p : ℝ) : ℝ := S0' su si se sv + G0 su si se sv p * S0 su si se sv + G1 su si se sv p * S1 su si se sv + G2 su si se sv p * S2 su si se sv + G3 su si se sv p * S3 su si se sv + G4 su si se sv p * S4 su si se sv + G5 su si se sv p * S5 su si se sv + G6 su si se sv p * S6 su si se sv + G7 su si se sv p * S7 su si se sv + G8 su si se sv p * S8 su si se sv + G9 su si se sv p * S9 su si se sv + G10 su si se sv p * S10 su si se sv + G11 su si se sv p * S11 su si se sv + G12 su si se sv p * S12 su si se sv + G13 su si se sv p * S13 su si se sv + G14 su si se sv p * S14 su si se sv + G15 su si se sv p * S15 su si se sv + G16 su si se sv p * S16 su si se sv + G17 su si se sv p * S17 su si se sv + G18 su si se sv p * S18 su si se sv

def lp (su si se sv p : ℝ) : ℝ := (((538316:ℝ)/1765)*su + ((-12922497:ℝ)/17650)*si + ((-33588:ℝ)/8825)*se + ((-570539:ℝ)/8825)*sv)

def Rm (su si se sv p : ℝ) : ℝ := (((523270359:ℝ)/1612900)*su^2*se + ((114609712372200:ℝ)/1821012487)*su^2*p + ((-14398456830324618126440268849848287007253:ℝ)/17033169054944563750000000000000000)*su^2 + ((11089349667:ℝ)/56451500)*su*si*se + ((485770750767720:ℝ)/12747087409)*su*si*p + ((16874665477968809610987618248136898268439197:ℝ)/16096344756922612743750000000000000000)*su*si + ((-5982615197:ℝ)/28225750)*su*se^2 + ((-52773129:ℝ)/403225)*su*se*sv + ((-524138847285040:ℝ)/12747087409)*su*se*p + ((-78146334721708517063571445096953735400642755967:ℝ)/169011619947687433809375000000000000000)*su*se + ((-46234708552800:ℝ)/1821012487)*su*sv*p + ((-142371009359373527478121699318788724833835711:ℝ)/5633720664922914460312500000000000000)*su*sv + ((1865020729:ℝ)/5645150)*si^2*se + ((816975338436400:ℝ)/12747087409)*si^2*p + ((637833372912819794995686015424154505263:ℝ)/4559871035955414375000000000000000)*si^2 + ((-2066003866:ℝ)/14112875)*si*se^2 + ((-897141767:ℝ)/56451500)*si*se*sv + ((-362006530306240:ℝ)/12747087409)*si*se*p + ((142674658433027675402655482389615958515531097:ℝ)/2012043094615326592968750000000000000)*si*se + ((-39299439803720:ℝ)/12747087409)*si*sv*p + ((767040025695895520885540898729915894176389109:ℝ)/48289034270767838231250000000000000000)*si*sv + ((666871721:ℝ)/16129000)*se^3 + ((-163155697:ℝ)/56451500)*se^2*sv + ((14606211649180:ℝ)/1821012487)*se^2*p + ((5203810638310107487040093078172285629283351317:ℝ)/676046479790749735237500000000000000000)*se^2 + ((4037798267:ℝ)/8064500)*se*sv^2 + ((-7147061622520:ℝ)/12747087409)*se*sv*p + ((31907429789826579680419361869390768872937598533:ℝ)/338023239895374867618750000000000000000)*se*sv + ((176876404343720:ℝ)/1821012487)*sv^2*p + ((1778823126798533555911649245353852353433184159:ℝ)/338023239895374867618750000000000000000)*sv^2)

def p0 : ℝ := ((1173099360955299:ℝ)/250000000000000000000)
def tau : ℝ := ((1:ℝ)/25000000)

set_option maxHeartbeats 0 in
theorem key_identity (su si se sv p : ℝ) :
    -Wd su si se sv p - tau * Yq su si se sv = Cert su si se sv p + hp p * lp su si se sv p + (p - p0) * Rm su si se sv p := by
  simp only [Wd, Yq, Cert, hp, lp, Rm, p0, tau, S0', G0, S0, G1, S1, G2, S2, G3, S3, G4, S4, G5, S5, G6, S6, G7, S7, G8, S8, G9, S9, G10, S10, G11, S11, G12, S12, G13, S13, G14, S14, G15, S15, G16, S16, G17, S17, G18, S18]
  ring

theorem Cert_nonneg (su si se sv p : ℝ) (h0 : 0 ≤ G0 su si se sv p) (h1 : 0 ≤ G1 su si se sv p) (h2 : 0 ≤ G2 su si se sv p) (h3 : 0 ≤ G3 su si se sv p) (h4 : 0 ≤ G4 su si se sv p) (h5 : 0 ≤ G5 su si se sv p) (h6 : 0 ≤ G6 su si se sv p) (h7 : 0 ≤ G7 su si se sv p) (h8 : 0 ≤ G8 su si se sv p) (h9 : 0 ≤ G9 su si se sv p) (h10 : 0 ≤ G10 su si se sv p) (h11 : 0 ≤ G11 su si se sv p) (h12 : 0 ≤ G12 su si se sv p) (h13 : 0 ≤ G13 su si se sv p) (h14 : 0 ≤ G14 su si se sv p) (h15 : 0 ≤ G15 su si se sv p) (h16 : 0 ≤ G16 su si se sv p) (h17 : 0 ≤ G17 su si se sv p) (h18 : 0 ≤ G18 su si se sv p) : 0 ≤ Cert su si se sv p := by
  have c0 : 0 ≤ S0' su si se sv := by simp only [S0']; positivity
  have c1 : 0 ≤ G0 su si se sv p * S0 su si se sv := mul_nonneg h0 (by simp only [S0]; positivity)
  have c2 : 0 ≤ G1 su si se sv p * S1 su si se sv := mul_nonneg h1 (by simp only [S1]; positivity)
  have c3 : 0 ≤ G2 su si se sv p * S2 su si se sv := mul_nonneg h2 (by simp only [S2]; positivity)
  have c4 : 0 ≤ G3 su si se sv p * S3 su si se sv := mul_nonneg h3 (by simp only [S3]; positivity)
  have c5 : 0 ≤ G4 su si se sv p * S4 su si se sv := mul_nonneg h4 (by simp only [S4]; positivity)
  have c6 : 0 ≤ G5 su si se sv p * S5 su si se sv := mul_nonneg h5 (by simp only [S5]; positivity)
  have c7 : 0 ≤ G6 su si se sv p * S6 su si se sv := mul_nonneg h6 (by simp only [S6]; positivity)
  have c8 : 0 ≤ G7 su si se sv p * S7 su si se sv := mul_nonneg h7 (by simp only [S7]; positivity)
  have c9 : 0 ≤ G8 su si se sv p * S8 su si se sv := mul_nonneg h8 (by simp only [S8]; positivity)
  have c10 : 0 ≤ G9 su si se sv p * S9 su si se sv := mul_nonneg h9 (by simp only [S9]; positivity)
  have c11 : 0 ≤ G10 su si se sv p * S10 su si se sv := mul_nonneg h10 (by simp only [S10]; positivity)
  have c12 : 0 ≤ G11 su si se sv p * S11 su si se sv := mul_nonneg h11 (by simp only [S11]; positivity)
  have c13 : 0 ≤ G12 su si se sv p * S12 su si se sv := mul_nonneg h12 (by simp only [S12]; positivity)
  have c14 : 0 ≤ G13 su si se sv p * S13 su si se sv := mul_nonneg h13 (by simp only [S13]; positivity)
  have c15 : 0 ≤ G14 su si se sv p * S14 su si se sv := mul_nonneg h14 (by simp only [S14]; positivity)
  have c16 : 0 ≤ G15 su si se sv p * S15 su si se sv := mul_nonneg h15 (by simp only [S15]; positivity)
  have c17 : 0 ≤ G16 su si se sv p * S16 su si se sv := mul_nonneg h16 (by simp only [S16]; positivity)
  have c18 : 0 ≤ G17 su si se sv p * S17 su si se sv := mul_nonneg h17 (by simp only [S17]; positivity)
  have c19 : 0 ≤ G18 su si se sv p * S18 su si se sv := mul_nonneg h18 (by simp only [S18]; positivity)
  simp only [Cert]; exact (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg (add_nonneg c0 c1) c2) c3) c4) c5) c6) c7) c8) c9) c10) c11) c12) c13) c14) c15) c16) c17) c18) c19)

theorem mono2 (a b : ℝ) : |a * b| ≤ a ^ 2 + b ^ 2 := by
  rw [abs_mul]; nlinarith [sq_nonneg (|a| - |b|), sq_abs a, sq_abs b, abs_nonneg a, abs_nonneg b]

theorem mono3 (a b c : ℝ) (hc : |c| ≤ 1) : |a * b * c| ≤ a ^ 2 + b ^ 2 := by
  rw [abs_mul]
  have := mono2 a b
  have h0 : 0 ≤ |a * b| := abs_nonneg _
  nlinarith [abs_nonneg c]

theorem term_bound (q r m e B S : ℝ) (hq : |q| ≤ e) (hr : |r| ≤ B) (hm : |m| ≤ S) :
    -(e * B * S) ≤ q * r * m := by
  have h1 : |q * r * m| ≤ e * B * S := by
    rw [abs_mul, abs_mul]
    have := abs_nonneg q; have := abs_nonneg r; have := abs_nonneg m
    have hB : 0 ≤ B := le_trans (abs_nonneg r) hr
    have hS : 0 ≤ S := le_trans (abs_nonneg m) hm
    exact mul_le_mul (mul_le_mul hq hr (abs_nonneg _) (le_trans (abs_nonneg _) hq)) hm (abs_nonneg _)
      (mul_nonneg (le_trans (abs_nonneg _) hq) hB)
  linarith [neg_abs_le (q * r * m)]

set_option maxHeartbeats 0 in
theorem rem_bound (su si se sv p : ℝ) (hplo : ((938479488764239:ℝ)/200000000000000000000) ≤ p) (hphi : p ≤ ((4692397443821197:ℝ)/1000000000000000000000))
    (hu : |su| ≤ 1) (hi : |si| ≤ 1) (he : |se| ≤ 1) (hv : |sv| ≤ 1) :
    -(tau / 2 * Yq su si se sv) ≤ (p - p0) * Rm su si se sv p := by
  have hq : |p - ((1173099360955299:ℝ)/250000000000000000000)| ≤ ((1:ℝ)/1000000000000000000000) := by rw [abs_le]; constructor <;> linarith
  have t0 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((523270359:ℝ)/1612900) (su*su*se) ((1:ℝ)/1000000000000000000000) (326:ℝ) (su^2 + su^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 su su se he)
  have t1 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((114609712372200:ℝ)/1821012487)*p + ((-14398456830324618126440268849848287007253:ℝ)/17033169054944563750000000000000000)) (su*su) ((1:ℝ)/1000000000000000000000) (908258:ℝ) (su^2 + su^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 su su)
  have t2 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((11089349667:ℝ)/56451500) (su*si*se) ((1:ℝ)/1000000000000000000000) (198:ℝ) (su^2 + si^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 su si se he)
  have t3 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((485770750767720:ℝ)/12747087409)*p + ((16874665477968809610987618248136898268439197:ℝ)/16096344756922612743750000000000000000)) (su*si) ((1:ℝ)/1000000000000000000000) (1086464:ℝ) (su^2 + si^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 su si)
  have t4 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((-5982615197:ℝ)/28225750) (su*se*se) ((1:ℝ)/1000000000000000000000) (213:ℝ) (su^2 + se^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 su se se he)
  have t5 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((-52773129:ℝ)/403225) (su*se*sv) ((1:ℝ)/1000000000000000000000) (132:ℝ) (su^2 + se^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 su se sv hv)
  have t6 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((-524138847285040:ℝ)/12747087409)*p + ((-78146334721708517063571445096953735400642755967:ℝ)/169011619947687433809375000000000000000)) (su*se) ((1:ℝ)/1000000000000000000000) (462413676:ℝ) (su^2 + se^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 su se)
  have t7 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((-46234708552800:ℝ)/1821012487)*p + ((-142371009359373527478121699318788724833835711:ℝ)/5633720664922914460312500000000000000)) (su*sv) ((1:ℝ)/1000000000000000000000) (25296614:ℝ) (su^2 + sv^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 su sv)
  have t8 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((1865020729:ℝ)/5645150) (si*si*se) ((1:ℝ)/1000000000000000000000) (332:ℝ) (si^2 + si^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 si si se he)
  have t9 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((816975338436400:ℝ)/12747087409)*p + ((637833372912819794995686015424154505263:ℝ)/4559871035955414375000000000000000)) (si*si) ((1:ℝ)/1000000000000000000000) (203972:ℝ) (si^2 + si^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 si si)
  have t10 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((-2066003866:ℝ)/14112875) (si*se*se) ((1:ℝ)/1000000000000000000000) (148:ℝ) (si^2 + se^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 si se se he)
  have t11 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((-897141767:ℝ)/56451500) (si*se*sv) ((1:ℝ)/1000000000000000000000) (17:ℝ) (si^2 + se^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 si se sv hv)
  have t12 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((-362006530306240:ℝ)/12747087409)*p + ((142674658433027675402655482389615958515531097:ℝ)/2012043094615326592968750000000000000)) (si*se) ((1:ℝ)/1000000000000000000000) (70938740:ℝ) (si^2 + se^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 si se)
  have t13 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((-39299439803720:ℝ)/12747087409)*p + ((767040025695895520885540898729915894176389109:ℝ)/48289034270767838231250000000000000000)) (si*sv) ((1:ℝ)/1000000000000000000000) (15887437:ℝ) (si^2 + sv^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 si sv)
  have t14 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((666871721:ℝ)/16129000) (se*se*se) ((1:ℝ)/1000000000000000000000) (43:ℝ) (se^2 + se^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 se se se he)
  have t15 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((-163155697:ℝ)/56451500) (se*se*sv) ((1:ℝ)/1000000000000000000000) (4:ℝ) (se^2 + se^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 se se sv hv)
  have t16 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((14606211649180:ℝ)/1821012487)*p + ((5203810638310107487040093078172285629283351317:ℝ)/676046479790749735237500000000000000000)) (se*se) ((1:ℝ)/1000000000000000000000) (7705438:ℝ) (se^2 + se^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 se se)
  have t17 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) ((4037798267:ℝ)/8064500) (se*sv*sv) ((1:ℝ)/1000000000000000000000) (502:ℝ) (se^2 + sv^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono3 se sv sv hv)
  have t18 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((-7147061622520:ℝ)/12747087409)*p + ((31907429789826579680419361869390768872937598533:ℝ)/338023239895374867618750000000000000000)) (se*sv) ((1:ℝ)/1000000000000000000000) (94394752:ℝ) (se^2 + sv^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 se sv)
  have t19 := term_bound (p - ((1173099360955299:ℝ)/250000000000000000000)) (((176876404343720:ℝ)/1821012487)*p + ((1778823126798533555911649245353852353433184159:ℝ)/338023239895374867618750000000000000000)) (sv*sv) ((1:ℝ)/1000000000000000000000) (5359561:ℝ) (sv^2 + sv^2) hq (by rw [abs_le]; constructor <;> nlinarith) (mono2 sv sv)
  have hR : (p - p0) * Rm su si se sv p = (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((523270359:ℝ)/1612900) * (su*su*se) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((114609712372200:ℝ)/1821012487)*p + ((-14398456830324618126440268849848287007253:ℝ)/17033169054944563750000000000000000)) * (su*su) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((11089349667:ℝ)/56451500) * (su*si*se) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((485770750767720:ℝ)/12747087409)*p + ((16874665477968809610987618248136898268439197:ℝ)/16096344756922612743750000000000000000)) * (su*si) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((-5982615197:ℝ)/28225750) * (su*se*se) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((-52773129:ℝ)/403225) * (su*se*sv) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((-524138847285040:ℝ)/12747087409)*p + ((-78146334721708517063571445096953735400642755967:ℝ)/169011619947687433809375000000000000000)) * (su*se) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((-46234708552800:ℝ)/1821012487)*p + ((-142371009359373527478121699318788724833835711:ℝ)/5633720664922914460312500000000000000)) * (su*sv) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((1865020729:ℝ)/5645150) * (si*si*se) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((816975338436400:ℝ)/12747087409)*p + ((637833372912819794995686015424154505263:ℝ)/4559871035955414375000000000000000)) * (si*si) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((-2066003866:ℝ)/14112875) * (si*se*se) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((-897141767:ℝ)/56451500) * (si*se*sv) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((-362006530306240:ℝ)/12747087409)*p + ((142674658433027675402655482389615958515531097:ℝ)/2012043094615326592968750000000000000)) * (si*se) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((-39299439803720:ℝ)/12747087409)*p + ((767040025695895520885540898729915894176389109:ℝ)/48289034270767838231250000000000000000)) * (si*sv) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((666871721:ℝ)/16129000) * (se*se*se) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((-163155697:ℝ)/56451500) * (se*se*sv) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((14606211649180:ℝ)/1821012487)*p + ((5203810638310107487040093078172285629283351317:ℝ)/676046479790749735237500000000000000000)) * (se*se) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * ((4037798267:ℝ)/8064500) * (se*sv*sv) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((-7147061622520:ℝ)/12747087409)*p + ((31907429789826579680419361869390768872937598533:ℝ)/338023239895374867618750000000000000000)) * (se*sv) + (p - ((1173099360955299:ℝ)/250000000000000000000)) * (((176876404343720:ℝ)/1821012487)*p + ((1778823126798533555911649245353852353433184159:ℝ)/338023239895374867618750000000000000000)) * (sv*sv) := by simp only [Rm, p0]; ring
  rw [hR]; simp only [Yq, tau]
  linarith [sq_nonneg su, sq_nonneg si, sq_nonneg se, sq_nonneg sv, t0, t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, t17, t18, t19]

theorem key_ineq (su si se sv p : ℝ) (hplo : ((938479488764239:ℝ)/200000000000000000000) ≤ p) (hphi : p ≤ ((4692397443821197:ℝ)/1000000000000000000000)) (hh : hp p = 0)
    (h0 : 0 ≤ G0 su si se sv p) (h1 : 0 ≤ G1 su si se sv p) (h2 : 0 ≤ G2 su si se sv p) (h3 : 0 ≤ G3 su si se sv p) (h4 : 0 ≤ G4 su si se sv p) (h5 : 0 ≤ G5 su si se sv p) (h6 : 0 ≤ G6 su si se sv p) (h7 : 0 ≤ G7 su si se sv p) (h8 : 0 ≤ G8 su si se sv p) (h9 : 0 ≤ G9 su si se sv p) (h10 : 0 ≤ G10 su si se sv p) (h11 : 0 ≤ G11 su si se sv p) (h12 : 0 ≤ G12 su si se sv p) (h13 : 0 ≤ G13 su si se sv p) (h14 : 0 ≤ G14 su si se sv p) (h15 : 0 ≤ G15 su si se sv p) (h16 : 0 ≤ G16 su si se sv p) (h17 : 0 ≤ G17 su si se sv p) (h18 : 0 ≤ G18 su si se sv p)
    (hu : |su| ≤ 1) (hi : |si| ≤ 1) (he : |se| ≤ 1) (hv : |sv| ≤ 1) :
    tau / 2 * Yq su si se sv ≤ -Wd su si se sv p := by
  have id := key_identity su si se sv p
  have hc := Cert_nonneg su si se sv p h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 h15 h16 h17 h18
  have hr := rem_bound su si se sv p hplo hphi hu hi he hv
  rw [hh, zero_mul, add_zero] at id
  linarith

end

end Bio.oncolytic_virotherapy_abernathy_conjecture.Key

-- ===== module KeyCertX =====
namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Key

noncomputable section

def Us (p : ℝ) : ℝ := (1 - p - ((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000) - ((135796:ℝ)/10)*p/((112903:ℝ)/100000))
def Es (p : ℝ) : ℝ := (((135796:ℝ)/10)*p/((112903:ℝ)/100000))
def Vs (p : ℝ) : ℝ := (((7:ℝ) + ((301451:ℝ)/10000)*((322581:ℝ)/100000)*p)/((741935:ℝ)/100000))

def Qf (su si se sv : ℝ) : ℝ := ((1404637:ℝ)/40000)*su*su + ((-134579:ℝ)/25000)*su*si + ((-584573:ℝ)/1000000)*su*se + ((-7137217:ℝ)/1000000)*su*sv + ((-134579:ℝ)/25000)*si*su + ((12922497:ℝ)/1000000)*si*si + ((8397:ℝ)/125000)*si*se + ((570539:ℝ)/500000)*si*sv + ((-584573:ℝ)/1000000)*se*su + ((8397:ℝ)/125000)*se*si + ((25241:ℝ)/125000)*se*se + ((-144141:ℝ)/500000)*se*sv + ((-7137217:ℝ)/1000000)*sv*su + ((570539:ℝ)/500000)*sv*si + ((-144141:ℝ)/500000)*sv*se + ((12922271:ℝ)/250000)*sv*sv

theorem Qf_nonneg (su si se sv : ℝ) : 0 ≤ Qf su si se sv := by
  have : Qf su si se sv = ((1404637:ℝ)/40000)*(((1:ℝ)*su + ((-1076632:ℝ)/7023185)*si + ((-584573:ℝ)/35115925)*se + ((-7137217:ℝ)/35115925)*sv))^2 + ((3398456191033:ℝ)/280927400000)*(((1:ℝ)*si + ((-157580522576:ℝ)/84961404775825)*se + ((329845680286:ℝ)/84961404775825)*sv))^2 + ((81628805717065974047:ℝ)/424807023879125000000)*(((1:ℝ)*se + ((-172899762420727234367:ℝ)/81628805717065974047)*sv))^2 + ((20152596889691441139559693:ℝ)/408144028585329870235000)*(((1:ℝ)*sv))^2 := by simp only [Qf]; ring
  rw [this]; positivity

set_option maxHeartbeats 0 in
theorem key_ineq_x (U I E V p : ℝ) (hplo : ((938479488764239:ℝ)/200000000000000000000) ≤ p) (hphi : p ≤ ((4692397443821197:ℝ)/1000000000000000000000)) (hh : hp p = 0)
    (r0 : 0 ≤ U) (r1 : 0 ≤ (((567:ℝ)/10000)-U)) (r2 : 0 ≤ I) (r3 : 0 ≤ (((353:ℝ)/10000)-I)) (r4 : 0 ≤ E) (r5 : 0 ≤ ((31:ℝ)-E)) (r6 : 0 ≤ (V-((138600:ℝ)/148387))) (r7 : 0 ≤ (((703:ℝ)/500)-V)) (r8 : 0 ≤ (E-139*(V-((100000:ℝ)/16129))+((1:ℝ)/10000))) (r9 : 0 ≤ (1+((1:ℝ)/10000)-U-I-((31935519:ℝ)/135796000000)*E)) (r10 : 0 ≤ (E-1*(I-((132867:ℝ)/22630784950))+((1:ℝ)/10000))) (r11 : 0 ≤ (E-3*(I-((1195803:ℝ)/67881064550))+((1:ℝ)/10000))) (r12 : 0 ≤ (E-10*(I-((132867:ℝ)/2261384950))+((1:ℝ)/10000))) (r13 : 0 ≤ (E-30*(I-((1195803:ℝ)/6772864550))+((1:ℝ)/10000))) (r14 : 0 ≤ (E-100*(I-((132867:ℝ)/224444950))+((1:ℝ)/10000))) (r15 : 0 ≤ (E-300*(I-((62937:ℝ)/34844450))+((1:ℝ)/10000))) (r16 : 0 ≤ (E-1000*(I-((132867:ℝ)/20750950))+((1:ℝ)/10000))) (r17 : 0 ≤ (E-3000*(I-((1195803:ℝ)/50962550))+((1:ℝ)/10000))) (r18 : 0 ≤ (((22:ℝ)/625)-I-E^2/(2*((135796:ℝ)/10)))) :
    tau / 2 * Yq ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) ≤ -Wd ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p := by
  have hUs : Us p ≤ ((1:ℝ)/10000) ∧ 0 ≤ Us p := by simp only [Us]; constructor <;> linarith
  have hEs : Es p ≤ ((1:ℝ)/10) ∧ 0 ≤ Es p := by simp only [Es]; constructor <;> linarith
  have hVs : Vs p ≤ ((19:ℝ)/20) ∧ ((47:ℝ)/50) ≤ Vs p := by simp only [Vs]; constructor <;> linarith
  have hp0 : p ≤ ((1:ℝ)/100000) ∧ 0 ≤ p := by constructor <;> linarith
  apply key_ineq ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p hplo hphi hh
  · have e : G0 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = U := by simp only [G0, Us, Es, Vs]; ring
    rw [e]; exact r0
  · have e : G1 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (((567:ℝ)/10000)-U) := by simp only [G1, Us, Es, Vs]; ring
    rw [e]; exact r1
  · have e : G2 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = I := by simp only [G2, Us, Es, Vs]; ring
    rw [e]; exact r2
  · have e : G3 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (((353:ℝ)/10000)-I) := by simp only [G3, Us, Es, Vs]; ring
    rw [e]; exact r3
  · have e : G4 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = E := by simp only [G4, Us, Es, Vs]; ring
    rw [e]; exact r4
  · have e : G5 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = ((31:ℝ)-E) := by simp only [G5, Us, Es, Vs]; ring
    rw [e]; exact r5
  · have e : G6 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (V-((138600:ℝ)/148387)) := by simp only [G6, Us, Es, Vs]; ring
    rw [e]; exact r6
  · have e : G7 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (((703:ℝ)/500)-V) := by simp only [G7, Us, Es, Vs]; ring
    rw [e]; exact r7
  · have e : G8 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (E-139*(V-((100000:ℝ)/16129))+((1:ℝ)/10000)) := by simp only [G8, Us, Es, Vs]; ring
    rw [e]; exact r8
  · have e : G9 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (1+((1:ℝ)/10000)-U-I-((31935519:ℝ)/135796000000)*E) := by simp only [G9, Us, Es, Vs]; ring
    rw [e]; exact r9
  · have e : G10 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (E-1*(I-((132867:ℝ)/22630784950))+((1:ℝ)/10000)) := by simp only [G10, Us, Es, Vs]; ring
    rw [e]; exact r10
  · have e : G11 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (E-3*(I-((1195803:ℝ)/67881064550))+((1:ℝ)/10000)) := by simp only [G11, Us, Es, Vs]; ring
    rw [e]; exact r11
  · have e : G12 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (E-10*(I-((132867:ℝ)/2261384950))+((1:ℝ)/10000)) := by simp only [G12, Us, Es, Vs]; ring
    rw [e]; exact r12
  · have e : G13 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (E-30*(I-((1195803:ℝ)/6772864550))+((1:ℝ)/10000)) := by simp only [G13, Us, Es, Vs]; ring
    rw [e]; exact r13
  · have e : G14 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (E-100*(I-((132867:ℝ)/224444950))+((1:ℝ)/10000)) := by simp only [G14, Us, Es, Vs]; ring
    rw [e]; exact r14
  · have e : G15 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (E-300*(I-((62937:ℝ)/34844450))+((1:ℝ)/10000)) := by simp only [G15, Us, Es, Vs]; ring
    rw [e]; exact r15
  · have e : G16 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (E-1000*(I-((132867:ℝ)/20750950))+((1:ℝ)/10000)) := by simp only [G16, Us, Es, Vs]; ring
    rw [e]; exact r16
  · have e : G17 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (E-3000*(I-((1195803:ℝ)/50962550))+((1:ℝ)/10000)) := by simp only [G17, Us, Es, Vs]; ring
    rw [e]; exact r17
  · have e : G18 ((U - Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000)) ((E - Es p)/(31:ℝ)) ((V - Vs p)/((703:ℝ)/500)) p = (((22:ℝ)/625)-I-E^2/(2*((135796:ℝ)/10))) := by simp only [G18, Us, Es, Vs]; ring
    rw [e]; exact r18
  · rw [abs_le]; constructor <;> linarith [hUs.1, hUs.2, hEs.1, hEs.2, hVs.1, hVs.2, hp0.1, hp0.2]
  · rw [abs_le]; constructor <;> linarith [hUs.1, hUs.2, hEs.1, hEs.2, hVs.1, hVs.2, hp0.1, hp0.2]
  · rw [abs_le]; constructor <;> linarith [hUs.1, hUs.2, hEs.1, hEs.2, hVs.1, hVs.2, hp0.1, hp0.2]
  · rw [abs_le]; constructor <;> linarith [hUs.1, hUs.2, hEs.1, hEs.2, hVs.1, hVs.2, hp0.1, hp0.2]

end

end Bio.oncolytic_virotherapy_abernathy_conjecture.Key

-- ===== module Derivs =====
open Set

namespace Bio.oncolytic_virotherapy_abernathy_conjecture.Key

theorem Qf_hasDeriv {a b c d : ℝ → ℝ} {a' b' c' d' t : ℝ} {s : Set ℝ} (ha : HasDerivWithinAt a a' s t) (hb : HasDerivWithinAt b b' s t) (hc : HasDerivWithinAt c c' s t) (hd : HasDerivWithinAt d d' s t) :
    HasDerivWithinAt (fun x => Qf (a x) (b x) (c x) (d x)) (((1404637:ℝ)/40000)*(a' * a t + a t * a') + ((-134579:ℝ)/25000)*(a' * b t + a t * b') + ((-584573:ℝ)/1000000)*(a' * c t + a t * c') + ((-7137217:ℝ)/1000000)*(a' * d t + a t * d') + ((-134579:ℝ)/25000)*(b' * a t + b t * a') + ((12922497:ℝ)/1000000)*(b' * b t + b t * b') + ((8397:ℝ)/125000)*(b' * c t + b t * c') + ((570539:ℝ)/500000)*(b' * d t + b t * d') + ((-584573:ℝ)/1000000)*(c' * a t + c t * a') + ((8397:ℝ)/125000)*(c' * b t + c t * b') + ((25241:ℝ)/125000)*(c' * c t + c t * c') + ((-144141:ℝ)/500000)*(c' * d t + c t * d') + ((-7137217:ℝ)/1000000)*(d' * a t + d t * a') + ((570539:ℝ)/500000)*(d' * b t + d t * b') + ((-144141:ℝ)/500000)*(d' * c t + d t * c') + ((12922271:ℝ)/250000)*(d' * d t + d t * d')) s t := by
  have e : (fun x => Qf (a x) (b x) (c x) (d x)) = fun x => ((1404637:ℝ)/40000)*(a x * a x) + ((-134579:ℝ)/25000)*(a x * b x) + ((-584573:ℝ)/1000000)*(a x * c x) + ((-7137217:ℝ)/1000000)*(a x * d x) + ((-134579:ℝ)/25000)*(b x * a x) + ((12922497:ℝ)/1000000)*(b x * b x) + ((8397:ℝ)/125000)*(b x * c x) + ((570539:ℝ)/500000)*(b x * d x) + ((-584573:ℝ)/1000000)*(c x * a x) + ((8397:ℝ)/125000)*(c x * b x) + ((25241:ℝ)/125000)*(c x * c x) + ((-144141:ℝ)/500000)*(c x * d x) + ((-7137217:ℝ)/1000000)*(d x * a x) + ((570539:ℝ)/500000)*(d x * b x) + ((-144141:ℝ)/500000)*(d x * c x) + ((12922271:ℝ)/250000)*(d x * d x) := by
    funext x; simp only [Qf]; ring
  rw [e]
  exact (((((((((((((((((ha.mul ha).const_mul ((1404637:ℝ)/40000)).add ((ha.mul hb).const_mul ((-134579:ℝ)/25000))).add ((ha.mul hc).const_mul ((-584573:ℝ)/1000000))).add ((ha.mul hd).const_mul ((-7137217:ℝ)/1000000))).add ((hb.mul ha).const_mul ((-134579:ℝ)/25000))).add ((hb.mul hb).const_mul ((12922497:ℝ)/1000000))).add ((hb.mul hc).const_mul ((8397:ℝ)/125000))).add ((hb.mul hd).const_mul ((570539:ℝ)/500000))).add ((hc.mul ha).const_mul ((-584573:ℝ)/1000000))).add ((hc.mul hb).const_mul ((8397:ℝ)/125000))).add ((hc.mul hc).const_mul ((25241:ℝ)/125000))).add ((hc.mul hd).const_mul ((-144141:ℝ)/500000))).add ((hd.mul ha).const_mul ((-7137217:ℝ)/1000000))).add ((hd.mul hb).const_mul ((570539:ℝ)/500000))).add ((hd.mul hc).const_mul ((-144141:ℝ)/500000))).add ((hd.mul hd).const_mul ((12922271:ℝ)/250000))).congr_deriv (by ring)

theorem Yq_eq (su si se sv : ℝ) : Yq su si se sv = ((357210000000000:ℝ)/29604481)*(su * su) + ((7788062500000000:ℝ)/137616361)*(si * si) + ((961000000000000:ℝ)/3185360721)*(se * se) + ((13690000:ℝ)/6165289)*(sv * sv) := by simp only [Yq]; ring

noncomputable def Yd (a b c d : ℝ) : ℝ := ((357210000000000:ℝ)/29604481)*a*a + ((7788062500000000:ℝ)/137616361)*b*b + ((961000000000000:ℝ)/3185360721)*c*c + ((13690000:ℝ)/6165289)*d*d

theorem Yq_Yd (a b c d : ℝ) : Yq a b c d = Yd a b c d := by simp only [Yq, Yd]; ring

theorem Yd_hasDeriv {a b c d : ℝ → ℝ} {a' b' c' d' t : ℝ} {s : Set ℝ} (ha : HasDerivWithinAt a a' s t) (hb : HasDerivWithinAt b b' s t) (hc : HasDerivWithinAt c c' s t) (hd : HasDerivWithinAt d d' s t) :
    HasDerivWithinAt (fun x => Yd (a x) (b x) (c x) (d x)) (((357210000000000:ℝ)/29604481)*(a' * a t + a t * a') + ((7788062500000000:ℝ)/137616361)*(b' * b t + b t * b') + ((961000000000000:ℝ)/3185360721)*(c' * c t + c t * c') + ((13690000:ℝ)/6165289)*(d' * d t + d t * d')) s t := by
  have e : (fun x => Yd (a x) (b x) (c x) (d x)) = fun x => ((357210000000000:ℝ)/29604481)*(a x * a x) + ((7788062500000000:ℝ)/137616361)*(b x * b x) + ((961000000000000:ℝ)/3185360721)*(c x * c x) + ((13690000:ℝ)/6165289)*(d x * d x) := by
    funext x; simp only [Yd]; ring
  rw [e]
  exact (((((ha.mul ha).const_mul ((357210000000000:ℝ)/29604481)).add ((hb.mul hb).const_mul ((7788062500000000:ℝ)/137616361))).add ((hc.mul hc).const_mul ((961000000000000:ℝ)/3185360721))).add ((hd.mul hd).const_mul ((13690000:ℝ)/6165289))).congr_deriv (by ring)

end Bio.oncolytic_virotherapy_abernathy_conjecture.Key

-- ===== module MainA =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

noncomputable section

namespace Fin

def plo : ℝ := (938479488764239:ℝ)/200000000000000000000
def phi : ℝ := (4692397443821197:ℝ)/1000000000000000000000

theorem hp_cont : Continuous Key.hp := by unfold Key.hp; fun_prop

theorem exists_root : ∃ p, plo ≤ p ∧ p ≤ phi ∧ Key.hp p = 0 := by
  have hle : plo ≤ phi := by simp only [plo, phi]; norm_num
  have h1 : 0 < Key.hp plo := by simp only [Key.hp, plo]; norm_num
  have h2 : Key.hp phi < 0 := by simp only [Key.hp, phi]; norm_num
  obtain ⟨p, hp, hz⟩ := intermediate_value_Icc' hle hp_cont.continuousOn ⟨h2.le, h1.le⟩
  exact ⟨p, hp.1, hp.2, hz⟩

theorem equil (p : ℝ) (h1 : plo ≤ p) (h2 : p ≤ phi) (hh : Key.hp p = 0) :
    IsPosEquilibrium N (Key.Us p) p (Key.Es p) (Key.Vs p) := by
  simp only [plo, phi] at h1 h2
  have hh' := hh
  simp only [Key.hp] at hh'
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp only [Key.Us]; linarith
  · linarith
  · simp only [Key.Es]; linarith
  · simp only [Key.Vs]; linarith
  · simp only [Key.Us, Key.Es, Key.Vs, γ, δI, c, δE, α, δV, N]; norm_num; ring
  · simp only [Key.Us, Key.Es, Key.Vs, γ, δI, c, δE, α, δV, N]; norm_num; linear_combination hh'
  · simp only [Key.Es, c, δE]; norm_num; ring
  · simp only [Key.Vs, α, δI, δV, N]; norm_num; ring

end Fin

end

end Bio.oncolytic_virotherapy_abernathy_conjecture

-- ===== module MainB =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

noncomputable section

namespace Fin

open Aux

theorem zstep (U I E V : ℝ → ℝ) (hsol : IsSolution N U I E V)
    (hU0 : ∀ t, 0 ≤ t → 0 ≤ U t) (hI0 : ∀ t, 0 ≤ t → 0 ≤ I t) (hV0 : ∀ t, 0 ≤ t → 0 ≤ V t)
    (Uc z z' : ℝ) (hUc : ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → U t ≤ Uc)
    (hI : ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → I t ≤ z)
    (hchk : Uc * ((N + α * δI * z) / δV + 1 / 1000000) / (2 * δE) + 1 / 1000000 ≤ z') :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → I t + γ * E t ^ 2 / (2 * c) ≤ z' := by
  obtain ⟨T1, hT1, hI⟩ := hI
  obtain ⟨T2, hT2, hV⟩ := cut_Vcap I V N α δI δV z (1 / 1000000) T1 (by norm_num [α, δI])
    (by norm_num [δV]) (by norm_num) hT1 (fun t ht => (hsol t ht).2.2.2) hI
  obtain ⟨T3, hT3, hb⟩ := ev_and hUc ⟨T2, hT2, hV⟩
  obtain ⟨T4, hT4, hZ⟩ := cut_C6 U I E V γ δI c δE (2 * δE) Uc ((N + α * δI * z) / δV + 1 / 1000000)
    (1 / 1000000) T3 (by norm_num [γ]) (by norm_num [c]) (by norm_num [δE]) (by norm_num [δE, δI])
    le_rfl (by norm_num) hT3 (fun t ht => (hsol t ht).2.1) (fun t ht => (hsol t ht).2.2.1)
    hU0 hI0 hV0 (fun t ht => (hb t ht).1) (fun t ht => (hb t ht).2)
  exact ⟨T4, hT4, fun t ht => le_trans (hZ t ht) hchk⟩

theorem I_of_Z {I E : ℝ → ℝ} {z : ℝ} (h : ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → I t + γ * E t ^ 2 / (2 * c) ≤ z) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → I t ≤ z := by
  obtain ⟨T, hT, h⟩ := h
  refine ⟨T, hT, fun t ht => ?_⟩
  have : 0 ≤ γ * E t ^ 2 / (2 * c) := by
    have := sq_nonneg (E t); simp only [γ, c]; positivity
  linarith [h t ht]

/-- The absorbing region, reached in finite time by every admissible solution. -/
theorem region (U I E V : ℝ → ℝ) (hsol : IsSolution N U I E V)
    (hU0 : ∀ t, 0 ≤ t → 0 ≤ U t) (hI0 : ∀ t, 0 ≤ t → 0 ≤ I t) (hE0 : ∀ t, 0 ≤ t → 0 ≤ E t)
    (hV0 : ∀ t, 0 ≤ t → 0 ≤ V t) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t →
      U t ≤ 56542 / 1000000 ∧ N / δV - 1 / 100000 ≤ V t ∧
      V t ≤ (N + α * δI * (70363 / 2000000)) / δV + 1 / 1000000 ∧
      I t + γ * E t ^ 2 / (2 * c) ≤ 70363 / 2000000 ∧
      139 * (V t - N / δE) - 1 / 10000 ≤ E t ∧
      U t + I t + (99 / 100 * δI / c) * E t ≤ 1 + 1 / 10000 ∧
      (∀ lam ∈ ({1, 3, 10, 30, 100, 300, 1000, 3000} : Finset ℝ),
        lam * (I t - lam * (567 / 10000) * (703 / 500) / (c - δE * lam)) - E t ≤ 1 / 10000) := by
  have hU := fun t ht => (hsol t ht).1
  have hI := fun t ht => (hsol t ht).2.1
  have hE := fun t ht => (hsol t ht).2.2.1
  have hV := fun t ht => (hsol t ht).2.2.2
  -- V lower bound and U cap (cut C0)
  obtain ⟨T1, hT1, hVlo⟩ := V_eventually_ge I V N α δI δV (1 / 100000) (by norm_num)
    (by norm_num [δV]) (by norm_num [α, δI]) hV hI0
  obtain ⟨T2, hT2, hUc⟩ := cut_C0 U I E V (N / δV - 1 / 100000) (1 / 100000) T1 (by norm_num)
    hT1 (by norm_num [N, δV]) hU hI0 hE0 hVlo
  have hUc' : ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → U t ≤ 56542 / 1000000 :=
    ⟨T2, hT2, fun t ht => le_trans (hUc t ht) (by norm_num [N, δV])⟩
  -- C2 and the initial I cap
  obtain ⟨T3, hT3, hC2⟩ := cut_C2 U I E V γ δI c δE (99 / 100 * δI / c) (1 / 10000)
    (by norm_num [γ]) (by norm_num [δE]) (by norm_num [δI, c]) (by norm_num [δI, c])
    (by norm_num [δI, c]) (by norm_num) hU hI hE hU0 hI0 hE0
  have hI1 : ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → I t ≤ 10001 / 10000 := by
    refine ⟨T3, hT3, fun t ht => ?_⟩
    have := hC2 t ht; have u := hU0 t (le_trans hT3 ht); have e := hE0 t (le_trans hT3 ht)
    have : 0 ≤ (99 / 100 * δI / c) * E t := by
      apply mul_nonneg _ e; norm_num [δI, c]
    linarith
  -- the Z iteration
  have z1 := I_of_Z (zstep U I E V hsol hU0 hI0 hV0 _ _ (351849 / 1000000) hUc' hI1
    (by norm_num [N, α, δI, δV, δE]))
  have z2 := I_of_Z (zstep U I E V hsol hU0 hI0 hV0 _ _ (1391 / 10000) hUc' z1
    (by norm_num [N, α, δI, δV, δE]))
  have z3 := I_of_Z (zstep U I E V hsol hU0 hI0 hV0 _ _ (692771 / 10000000) hUc' z2
    (by norm_num [N, α, δI, δV, δE]))
  have z4 := I_of_Z (zstep U I E V hsol hU0 hI0 hV0 _ _ (463619 / 10000000) hUc' z3
    (by norm_num [N, α, δI, δV, δE]))
  have z5 := I_of_Z (zstep U I E V hsol hU0 hI0 hV0 _ _ (194207 / 5000000) hUc' z4
    (by norm_num [N, α, δI, δV, δE]))
  have z6 := I_of_Z (zstep U I E V hsol hU0 hI0 hV0 _ _ (90933 / 2500000) hUc' z5
    (by norm_num [N, α, δI, δV, δE]))
  have z7 := I_of_Z (zstep U I E V hsol hU0 hI0 hV0 _ _ (22227 / 625000) hUc' z6
    (by norm_num [N, α, δI, δV, δE]))
  have z8 := I_of_Z (zstep U I E V hsol hU0 hI0 hV0 _ _ (352973 / 10000000) hUc' z7
    (by norm_num [N, α, δI, δV, δE]))
  have z9 := I_of_Z (zstep U I E V hsol hU0 hI0 hV0 _ _ (352101 / 10000000) hUc' z8
    (by norm_num [N, α, δI, δV, δE]))
  have hZ := zstep U I E V hsol hU0 hI0 hV0 _ _ (70363 / 2000000) hUc' z9
    (by norm_num [N, α, δI, δV, δE])
  have z10 := I_of_Z hZ
  obtain ⟨T4, hT4, hVc⟩ := cut_Vcap I V N α δI δV (70363 / 2000000) (1 / 1000000) _
    (by norm_num [α, δI]) (by norm_num [δV]) (by norm_num) z10.choose_spec.1 hV z10.choose_spec.2
  -- C1
  obtain ⟨T5, hT5, hC1⟩ := cut_C1 I E V c δE α δI δV N 139 (1 / 10000) (by norm_num [δE])
    (by norm_num) (by norm_num [α, δI, c]) (by norm_num [δE, δV]) (by norm_num) hE hV hI0 hV0
  -- C5 ladder, with U ≤ 0.0567 and V ≤ 1.406
  have hU5 : ∀ t, T2 ≤ t → U t ≤ 567 / 10000 := fun t ht => le_trans (hUc t ht) (by norm_num [N, δV])
  have hV5 : ∀ t, T4 ≤ t → V t ≤ 703 / 500 := fun t ht => le_trans (hVc t ht) (by norm_num [N, α, δI, δV])
  obtain ⟨T6, hT6, hb6⟩ := ev_and ⟨T2, hT2, hU5⟩ ⟨T4, hT4, hV5⟩
  have C5 : ∀ lam : ℝ, 0 < lam → δE * lam < c →
      ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t →
        lam * (I t - lam * (567 / 10000) * (703 / 500) / (c - δE * lam)) - E t ≤ 1 / 10000 :=
    fun lam hl hcl => cut_C5 U I E V γ δI c δE lam (567 / 10000) (703 / 500) (1 / 10000) T6
      (by norm_num [γ]) (by norm_num [δI]) (by norm_num [δE]) hl hcl (by norm_num) hT6 hI hE
      hU0 hI0 hE0 hV0 (fun t ht => (hb6 t ht).1) (fun t ht => (hb6 t ht).2)
  obtain ⟨S1, hS1, l1⟩ := C5 1 (by norm_num) (by norm_num [δE, c])
  obtain ⟨S2, hS2, l2⟩ := C5 3 (by norm_num) (by norm_num [δE, c])
  obtain ⟨S3, hS3, l3⟩ := C5 10 (by norm_num) (by norm_num [δE, c])
  obtain ⟨S4, hS4, l4⟩ := C5 30 (by norm_num) (by norm_num [δE, c])
  obtain ⟨S5, hS5, l5⟩ := C5 100 (by norm_num) (by norm_num [δE, c])
  obtain ⟨S6, hS6, l6⟩ := C5 300 (by norm_num) (by norm_num [δE, c])
  obtain ⟨S7, hS7, l7⟩ := C5 1000 (by norm_num) (by norm_num [δE, c])
  obtain ⟨S8, hS8, l8⟩ := C5 3000 (by norm_num) (by norm_num [δE, c])
  obtain ⟨TZ, hTZ, hZ'⟩ := hZ
  have hT4' := z10.choose_spec.1
  refine ⟨T1 + T2 + T3 + T4 + T5 + TZ + S1 + S2 + S3 + S4 + S5 + S6 + S7 + S8, by positivity,
    fun t ht => ?_⟩
  have hU' : U t ≤ 56542 / 1000000 := le_trans (hUc t (by linarith)) (by norm_num [N, δV])
  refine ⟨hU', hVlo t (by linarith), hVc t (by linarith), hZ' t (by linarith),
    hC1 t (by linarith), hC2 t (by linarith), ?_⟩
  intro lam hlam
  simp only [Finset.mem_insert, Finset.mem_singleton] at hlam
  rcases hlam with h | h | h | h | h | h | h | h <;> subst h
  · exact l1 t (by linarith)
  · exact l2 t (by linarith)
  · exact l3 t (by linarith)
  · exact l4 t (by linarith)
  · exact l5 t (by linarith)
  · exact l6 t (by linarith)
  · exact l7 t (by linarith)
  · exact l8 t (by linarith)

end Fin

end

end Bio.oncolytic_virotherapy_abernathy_conjecture

-- ===== module MainC =====
open Set Filter Topology

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

noncomputable section

namespace Fin

/-- From the absorbing-region facts at time `t`, the hypotheses of `key_ineq_x`. -/
theorem key_at (U I E V p : ℝ) (hp1 : plo ≤ p) (hp2 : p ≤ phi) (hh : Key.hp p = 0)
    (hU0 : 0 ≤ U) (hI0 : 0 ≤ I) (hE0 : 0 ≤ E)
    (h1 : U ≤ 56542 / 1000000) (h2 : N / δV - 1 / 100000 ≤ V)
    (h3 : V ≤ (N + α * δI * (70363 / 2000000)) / δV + 1 / 1000000)
    (h4 : I + γ * E ^ 2 / (2 * c) ≤ 70363 / 2000000)
    (h5 : 139 * (V - N / δE) - 1 / 10000 ≤ E)
    (h6 : U + I + (99 / 100 * δI / c) * E ≤ 1 + 1 / 10000)
    (h7 : ∀ lam ∈ ({1, 3, 10, 30, 100, 300, 1000, 3000} : Finset ℝ),
        lam * (I - lam * (567 / 10000) * (703 / 500) / (c - δE * lam)) - E ≤ 1 / 10000) :
    Key.tau / 2 * Key.Yq ((U - Key.Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000))
      ((E - Key.Es p)/(31:ℝ)) ((V - Key.Vs p)/((703:ℝ)/500)) ≤
    -Key.Wd ((U - Key.Us p)/((567:ℝ)/10000)) ((I - p)/((353:ℝ)/10000))
      ((E - Key.Es p)/(31:ℝ)) ((V - Key.Vs p)/((703:ℝ)/500)) p := by
  simp only [plo, phi] at hp1 hp2
  norm_num [N, δV, α, δI, γ, c, δE] at h2 h3 h4 h5 h6 h7
  obtain ⟨l1, l2, l3, l4, l5, l6, l7, l8⟩ := h7
  have hE2 : 0 ≤ E ^ 2 := sq_nonneg E
  have hq : E ^ 2 / (2 * ((135796:ℝ) / 10)) = E ^ 2 / (135796 / 5) := by norm_num
  apply Key.key_ineq_x U I E V p hp1 hp2 hh hU0 (by linarith) hI0 (by nlinarith) hE0
    (by nlinarith) (by linarith) (by linarith) (by linarith) (by linarith)
    (by linarith) (by linarith) (by linarith) (by linarith) (by linarith) (by linarith)
    (by linarith) (by linarith) (by rw [hq]; linarith)


theorem abs_term (w a a' B : ℝ) (hw : 0 ≤ w) (ha : |a| ≤ 1) (ha' : |a'| ≤ B) :
    |w * (a' * a + a * a')| ≤ 2 * w * B := by
  have e : w * (a' * a + a * a') = 2 * w * (a' * a) := by ring
  rw [e, abs_mul, abs_mul, abs_mul, abs_of_nonneg hw, abs_two]
  have hB : 0 ≤ B := le_trans (abs_nonneg _) ha'
  have : |a'| * |a| ≤ B * 1 := mul_le_mul ha' ha (abs_nonneg _) hB
  have h2 : 0 ≤ 2 * w := by positivity
  nlinarith

theorem tendsto_of_sq {f g : ℝ → ℝ} {k T : ℝ} (hk : 0 < k) (h : ∀ t, T ≤ t → k * f t ^ 2 ≤ g t)
    (hg : Tendsto g atTop (𝓝 0)) : Tendsto f atTop (𝓝 0) := by
  have h2 : Tendsto (fun t => f t ^ 2) atTop (𝓝 0) := by
    have hg' : Tendsto (fun t => g t / k) atTop (𝓝 0) := by simpa using hg.div_const k
    apply squeeze_zero' (Eventually.of_forall fun t => sq_nonneg (f t)) _ hg'
    filter_upwards [eventually_ge_atTop T] with t ht
    rw [le_div_iff₀ hk]; linarith [h t ht]
  have h3 : Tendsto (fun t => |f t|) atTop (𝓝 0) := by
    have := (Real.continuous_sqrt.tendsto 0).comp h2
    simp only [Real.sqrt_zero] at this
    refine this.congr (fun t => ?_)
    simp [Function.comp, Real.sqrt_sq_eq_abs]
  exact (tendsto_zero_iff_abs_tendsto_zero f).mpr h3

theorem bounds_at (U I E V p : ℝ) (hp1 : plo ≤ p) (hp2 : p ≤ phi)
    (hU0 : 0 ≤ U) (hI0 : 0 ≤ I) (hE0 : 0 ≤ E)
    (h1 : U ≤ 56542 / 1000000) (h2 : N / δV - 1 / 100000 ≤ V)
    (h3 : V ≤ (N + α * δI * (70363 / 2000000)) / δV + 1 / 1000000)
    (h4 : I + γ * E ^ 2 / (2 * c) ≤ 70363 / 2000000) :
    |(U - Key.Us p) / ((567:ℝ)/10000)| ≤ 1 ∧ |(I - p) / ((353:ℝ)/10000)| ≤ 1 ∧
    |(E - Key.Es p) / (31:ℝ)| ≤ 1 ∧ |(V - Key.Vs p) / ((703:ℝ)/500)| ≤ 1 ∧
    |(U * (1 - I - U) - U * V - U * E) / ((567:ℝ)/10000)| ≤ 34 ∧
    |(U * V - γ * I * E - δI * I) / ((353:ℝ)/10000)| ≤ 40 ∧
    |(c * I - δE * E) / (31:ℝ)| ≤ 20 ∧
    |(N + α * δI * I - δV * V) / ((703:ℝ)/500)| ≤ 3 := by
  simp only [plo, phi] at hp1 hp2
  have eγ : γ = 1 := rfl
  have eδI : δI = (322581:ℝ)/100000 := by norm_num [δI]
  have ec : c = (135796:ℝ)/10 := by norm_num [c]
  have eδE : δE = (112903:ℝ)/100000 := by norm_num [δE]
  have eα : α = (301451:ℝ)/10000 := by norm_num [α]
  have eδV : δV = (741935:ℝ)/100000 := by norm_num [δV]
  have eN : N = 7 := rfl
  simp only [eγ, eδI, ec, eδE, eα, eδV, eN] at h2 h3 h4 ⊢
  norm_num at h2 h3 h4
  have hE2 : 0 ≤ E ^ 2 := sq_nonneg E
  have hI1 : I ≤ 353 / 10000 := by nlinarith
  have hE1 : E ≤ 31 := by nlinarith
  have hV1 : V ≤ 703 / 500 := by linarith
  have hV2 : 93 / 100 ≤ V := by linarith
  have hUs : Key.Us p ≤ 1 / 10000 ∧ 0 ≤ Key.Us p := by simp only [Key.Us]; constructor <;> linarith
  have hEs : Key.Es p ≤ 1 / 10 ∧ 0 ≤ Key.Es p := by simp only [Key.Es]; constructor <;> linarith
  have hVs : Key.Vs p ≤ 95 / 100 ∧ 94 / 100 ≤ Key.Vs p := by simp only [Key.Vs]; constructor <;> linarith
  have uI : U * I ≤ 567 / 10000 * (353 / 10000) := mul_le_mul (by linarith) hI1 hI0 (by norm_num)
  have uU : U * U ≤ 567 / 10000 * (567 / 10000) := mul_le_mul (by linarith) (by linarith) hU0 (by norm_num)
  have uV : U * V ≤ 567 / 10000 * (703 / 500) := mul_le_mul (by linarith) hV1 (by linarith) (by norm_num)
  have uE : U * E ≤ 567 / 10000 * 31 := mul_le_mul (by linarith) hE1 hE0 (by norm_num)
  have iE : I * E ≤ 353 / 10000 * 31 := mul_le_mul hI1 hE1 hE0 (by norm_num)
  have p1 := mul_nonneg hU0 hI0; have p2 := mul_nonneg hU0 hU0
  have p3 := mul_nonneg hU0 (by linarith : (0:ℝ) ≤ V)
  have p4 := mul_nonneg hU0 hE0; have p5 := mul_nonneg hI0 hE0
  have eFU : U * (1 - I - U) - U * V - U * E = U - U * I - U * U - U * V - U * E := by ring
  have eFI : U * V - 1 * I * E - 322581 / 100000 * I = U * V - I * E - 322581 / 100000 * I := by ring
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [abs_le]; constructor
    · rw [le_div_iff₀ (by norm_num)]; linarith
    · rw [div_le_iff₀ (by norm_num)]; linarith
  · rw [abs_le]; constructor
    · rw [le_div_iff₀ (by norm_num)]; linarith
    · rw [div_le_iff₀ (by norm_num)]; linarith
  · rw [abs_le]; constructor
    · rw [le_div_iff₀ (by norm_num)]; linarith
    · rw [div_le_iff₀ (by norm_num)]; linarith
  · rw [abs_le]; constructor
    · rw [le_div_iff₀ (by norm_num)]; linarith
    · rw [div_le_iff₀ (by norm_num)]; linarith
  · rw [eFU, abs_le]; constructor
    · rw [le_div_iff₀ (by norm_num)]; linarith
    · rw [div_le_iff₀ (by norm_num)]; linarith
  · rw [eFI, abs_le]; constructor
    · rw [le_div_iff₀ (by norm_num)]; linarith
    · rw [div_le_iff₀ (by norm_num)]; linarith
  · rw [abs_le]; constructor
    · rw [le_div_iff₀ (by norm_num)]; linarith
    · rw [div_le_iff₀ (by norm_num)]; linarith
  · rw [abs_le]; constructor
    · rw [le_div_iff₀ (by norm_num)]; linarith
    · rw [div_le_iff₀ (by norm_num)]; linarith

set_option maxHeartbeats 4000000 in
theorem main :
    ∃ Us Is Es Vs : ℝ, IsPosEquilibrium N Us Is Es Vs ∧
      ∀ U I E V : ℝ → ℝ, IsSolution N U I E V →
        0 < U 0 → 0 ≤ I 0 → 0 ≤ E 0 → 0 ≤ V 0 →
        Tendsto U atTop (𝓝 Us) ∧ Tendsto I atTop (𝓝 Is) ∧
        Tendsto E atTop (𝓝 Es) ∧ Tendsto V atTop (𝓝 Vs) := by
  obtain ⟨p, hp1, hp2, hh⟩ := exists_root
  refine ⟨Key.Us p, p, Key.Es p, Key.Vs p, equil p hp1 hp2 hh, ?_⟩
  intro U I E V hsol hU0 hI0 hE0 hV0
  have eq := equil p hp1 hp2 hh
  have Uspos : 0 < Key.Us p := eq.1
  have hU := fun t ht => (hsol t ht).1
  have hI := fun t ht => (hsol t ht).2.1
  have hE := fun t ht => (hsol t ht).2.2.1
  have hV := fun t ht => (hsol t ht).2.2.2
  have cU : ContinuousOn U (Ici 0) := fun t ht => (hU t ht).continuousWithinAt
  have cI : ContinuousOn I (Ici 0) := fun t ht => (hI t ht).continuousWithinAt
  have cE : ContinuousOn E (Ici 0) := fun t ht => (hE t ht).continuousWithinAt
  have cV : ContinuousOn V (Ici 0) := fun t ht => (hV t ht).continuousWithinAt
  have Upos : ∀ t, 0 ≤ t → 0 < U t :=
    pos_of_linear_ode U (fun t => 1 - I t - U t - V t - E t)
      (((continuousOn_const.sub cI).sub cU).sub cV |>.sub cE)
      (fun t ht => (hU t ht).congr_deriv (by ring)) hU0
  have nn := Aux.IEV_nonneg γ δI c δE α δV N (by norm_num [γ]) (by norm_num [δI]) (by norm_num [c])
    (by norm_num [δE]) (by norm_num [α]) (by norm_num [δV]) (by norm_num [N]) U I E V hI hE hV cU
    (fun t ht => (Upos t ht).le) hI0 hE0 hV0
  obtain ⟨T, hT, hR⟩ := region U I E V hsol (fun t ht => (Upos t ht).le) (fun t ht => (nn t ht).1)
    (fun t ht => (nn t ht).2.1) (fun t ht => (nn t ht).2.2)
  -- coordinates
  set su : ℝ → ℝ := fun t => (U t - Key.Us p) / ((567:ℝ)/10000) with hsu
  set si : ℝ → ℝ := fun t => (I t - p) / ((353:ℝ)/10000) with hsi
  set se : ℝ → ℝ := fun t => (E t - Key.Es p) / (31:ℝ) with hse
  set sv : ℝ → ℝ := fun t => (V t - Key.Vs p) / ((703:ℝ)/500) with hsv
  have dsu := fun t ht => ((hU t ht).sub_const (Key.Us p)).div_const ((567:ℝ)/10000)
  have dsi := fun t ht => ((hI t ht).sub_const p).div_const ((353:ℝ)/10000)
  have dse := fun t ht => ((hE t ht).sub_const (Key.Es p)).div_const (31:ℝ)
  have dsv := fun t ht => ((hV t ht).sub_const (Key.Vs p)).div_const ((703:ℝ)/500)
  -- region facts at each t ≥ T, in usable form
  have reg := fun t (ht : T ≤ t) => hR t ht
  have keyT : ∀ t, T ≤ t → Key.tau / 2 * Key.Yq (su t) (si t) (se t) (sv t) ≤
      -Key.Wd (su t) (si t) (se t) (sv t) p := by
    intro t ht
    have t0 : 0 ≤ t := le_trans hT ht
    obtain ⟨h1, h2, h3, h4, h5, h6, h7⟩ := hR t ht
    exact key_at (U t) (I t) (E t) (V t) p hp1 hp2 hh (Upos t t0).le (nn t t0).1 (nn t t0).2.1
      h1 h2 h3 h4 h5 h6 h7
  -- the Lyapunov function
  set w : ℝ → ℝ := fun t => (U t - Key.Us p - Key.Us p * Real.log (U t / Key.Us p)) +
    Key.Qf (su t) (si t) (se t) (sv t) with hw
  have dw : ∀ t, 0 ≤ t → HasDerivWithinAt w (Key.Wd (su t) (si t) (se t) (sv t) p) (Ici 0) t := by
    intro t ht
    have h1 := Aux.vol_hasDeriv (hU t ht) (Upos t ht) Uspos
    have h2 := Key.Qf_hasDeriv (dsu t ht) (dsi t ht) (dse t ht) (dsv t ht)
    refine (h1.add h2).congr_deriv ?_
    have hne : U t ≠ 0 := (Upos t ht).ne'
    simp only [hsu, hsi, hse, hsv, Key.Wd, Key.Us, Key.Es, Key.Vs, γ, δI, c, δE, α, δV, N]
    field_simp
    ring
  have hwc : ContinuousOn w (Ici T) := fun t ht =>
    ((dw t (le_trans hT ht)).continuousWithinAt).mono (Ici_subset_Ici.mpr hT)
  have hwd : ∀ t, T ≤ t → HasDerivWithinAt w (Key.Wd (su t) (si t) (se t) (sv t) p) (Ici t) t :=
    fun t ht => (dw t (le_trans hT ht)).mono (Ici_subset_Ici.mpr (le_trans hT ht))
  set g : ℝ → ℝ := fun t => Key.Yd (su t) (si t) (se t) (sv t) with hg
  have hdec : ∀ t, T ≤ t → Key.Wd (su t) (si t) (se t) (sv t) p ≤ -(Key.tau / 2) * g t :=
    fun t ht => by
      have := keyT t ht; rw [Key.Yq_Yd] at this; simp only [hg]; linarith
  have hg0 : ∀ t, T ≤ t → 0 ≤ g t := fun t _ => by
    simp only [hg, Key.Yd]
    nlinarith [mul_self_nonneg (su t), mul_self_nonneg (si t), mul_self_nonneg (se t), mul_self_nonneg (sv t)]
  have hlb : ∀ t, T ≤ t → 0 ≤ w t := fun t ht => by
    have t0 : 0 ≤ t := le_trans hT ht
    have := Aux.vol_nonneg (Upos t t0) Uspos
    have := Key.Qf_nonneg (su t) (si t) (se t) (sv t)
    simp only [hw]; linarith
  set FU : ℝ → ℝ := fun t => (U t * (1 - I t - U t) - U t * V t - U t * E t) / ((567:ℝ)/10000) with hFU
  set FI : ℝ → ℝ := fun t => (U t * V t - γ * I t * E t - δI * I t) / ((353:ℝ)/10000) with hFI
  set FE : ℝ → ℝ := fun t => (c * I t - δE * E t) / (31:ℝ) with hFE
  set FV : ℝ → ℝ := fun t => (N + α * δI * I t - δV * V t) / ((703:ℝ)/500) with hFV
  have hLip := Aux.lip_of_deriv_bound (g := g) (T := T)
      (g' := fun t => ((357210000000000:ℝ)/29604481)*(FU t * su t + su t * FU t) +
        ((7788062500000000:ℝ)/137616361)*(FI t * si t + si t * FI t) +
        ((961000000000000:ℝ)/3185360721)*(FE t * se t + se t * FE t) +
        ((13690000:ℝ)/6165289)*(FV t * sv t + sv t * FV t))
      (L := 2 * ((357210000000000:ℝ)/29604481) * 34 + 2 * ((7788062500000000:ℝ)/137616361) * 40 +
          2 * ((961000000000000:ℝ)/3185360721) * 20 + 2 * ((13690000:ℝ)/6165289) * 3)
      (fun t ht => Key.Yd_hasDeriv ((dsu t (le_trans hT ht)).mono (Ici_subset_Ici.mpr hT))
          ((dsi t (le_trans hT ht)).mono (Ici_subset_Ici.mpr hT))
          ((dse t (le_trans hT ht)).mono (Ici_subset_Ici.mpr hT))
          ((dsv t (le_trans hT ht)).mono (Ici_subset_Ici.mpr hT)))
      (fun t ht => by
        have t0 : 0 ≤ t := le_trans hT ht
        obtain ⟨h1, h2, h3, h4, -, -, -⟩ := hR t ht
        obtain ⟨b1, b2, b3, b4, b5, b6, b7, b8⟩ := bounds_at (U t) (I t) (E t) (V t) p hp1 hp2
          (Upos t t0).le (nn t t0).1 (nn t t0).2.1 h1 h2 h3 h4
        have a1 := abs_term ((357210000000000:ℝ)/29604481) (su t) (FU t) 34 (by norm_num) b1 b5
        have a2 := abs_term ((7788062500000000:ℝ)/137616361) (si t) (FI t) 40 (by norm_num) b2 b6
        have a3 := abs_term ((961000000000000:ℝ)/3185360721) (se t) (FE t) 20 (by norm_num) b3 b7
        have a4 := abs_term ((13690000:ℝ)/6165289) (sv t) (FV t) 3 (by norm_num) b4 b8
        have s1 := abs_add_le (((357210000000000:ℝ)/29604481)*(FU t * su t + su t * FU t) +
          ((7788062500000000:ℝ)/137616361)*(FI t * si t + si t * FI t) +
          ((961000000000000:ℝ)/3185360721)*(FE t * se t + se t * FE t))
          (((13690000:ℝ)/6165289)*(FV t * sv t + sv t * FV t))
        have s2 := abs_add_le (((357210000000000:ℝ)/29604481)*(FU t * su t + su t * FU t) +
          ((7788062500000000:ℝ)/137616361)*(FI t * si t + si t * FI t))
          (((961000000000000:ℝ)/3185360721)*(FE t * se t + se t * FE t))
        have s3 := abs_add_le (((357210000000000:ℝ)/29604481)*(FU t * su t + su t * FU t))
          (((7788062500000000:ℝ)/137616361)*(FI t * si t + si t * FI t))
        show |_| ≤ _
        linarith)
  have hgT := Aux.tendsto_zero_of_lyap (w := w) (g := g) (κ := Key.tau / 2)
    (by simp only [Key.tau]; norm_num) (by norm_num) hwc hwd hdec hg0 hlb hLip
  -- each coordinate
  have tsu : Tendsto su atTop (𝓝 0) := tendsto_of_sq (k := ((357210000000000:ℝ)/29604481)) (T := 0)
    (by norm_num) (fun t _ => by simp only [hg, Key.Yd]; nlinarith [sq_nonneg (si t), sq_nonneg (se t), sq_nonneg (sv t)]) hgT
  have tsi : Tendsto si atTop (𝓝 0) := tendsto_of_sq (k := ((7788062500000000:ℝ)/137616361)) (T := 0)
    (by norm_num) (fun t _ => by simp only [hg, Key.Yd]; nlinarith [sq_nonneg (su t), sq_nonneg (se t), sq_nonneg (sv t)]) hgT
  have tse : Tendsto se atTop (𝓝 0) := tendsto_of_sq (k := ((961000000000000:ℝ)/3185360721)) (T := 0)
    (by norm_num) (fun t _ => by simp only [hg, Key.Yd]; nlinarith [sq_nonneg (si t), sq_nonneg (su t), sq_nonneg (sv t)]) hgT
  have tsv : Tendsto sv atTop (𝓝 0) := tendsto_of_sq (k := ((13690000:ℝ)/6165289)) (T := 0)
    (by norm_num) (fun t _ => by simp only [hg, Key.Yd]; nlinarith [sq_nonneg (si t), sq_nonneg (se t), sq_nonneg (su t)]) hgT
  refine ⟨?_, ?_, ?_, ?_⟩
  · have := (tendsto_const_nhds (x := Key.Us p)).add (tsu.const_mul ((567:ℝ)/10000))
    simp only [mul_zero, add_zero] at this
    refine this.congr (fun t => ?_); simp only [hsu]; field_simp; ring
  · have := (tendsto_const_nhds (x := p)).add (tsi.const_mul ((353:ℝ)/10000))
    simp only [mul_zero, add_zero] at this
    refine this.congr (fun t => ?_); simp only [hsi]; field_simp; ring
  · have := (tendsto_const_nhds (x := Key.Es p)).add (tse.const_mul (31:ℝ))
    simp only [mul_zero, add_zero] at this
    refine this.congr (fun t => ?_); simp only [hse]; field_simp; ring
  · have := (tendsto_const_nhds (x := Key.Vs p)).add (tsv.const_mul ((703:ℝ)/500))
    simp only [mul_zero, add_zero] at this
    refine this.congr (fun t => ?_); simp only [hsv]; field_simp; ring

end Fin


end

end Bio.oncolytic_virotherapy_abernathy_conjecture

theorem Bio.oncolytic_virotherapy_abernathy_conjecture.proof :
    type_of% @Bio.oncolytic_virotherapy_abernathy_conjecture.statement :=
  Bio.oncolytic_virotherapy_abernathy_conjecture.Fin.main

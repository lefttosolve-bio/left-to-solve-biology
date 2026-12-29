import Statements.«glucose-insulin-sdm-global-stability»
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

open Filter Topology

namespace Bio.glucose_insulin_sdm_global_stability

private structure Params where
  a : ℝ
  b : ℝ
  c : ℝ
  d : ℝ
  e : ℝ
  α : ℝ
  γ : ℝ
  τ : ℝ

private noncomputable def subject7 : Params where
  a := 369212 / 1000000000
  b := 124217 / 100000
  c := 18146 / 100000
  d := 189992 / 10000
  e := 10081 / 10000000000
  α := 102628 / 1000
  γ := 331137 / 100000
  τ := 101688 / 10000

private noncomputable def subject27 : Params where
  a := 637576 / 10000000000
  b := 246901 / 1000000
  c := 9 / 100
  d := 323333 / 10000
  e := 1 / 20000
  α := 160
  γ := 16 / 5
  τ := 85 / 4

private def IsEquilibrium (p : Params) (eq : ℝ × ℝ) : Prop :=
  0 < eq.1 ∧ 0 < eq.2 ∧
  p.b - p.e * eq.1 - p.a * eq.1 * eq.2 = 0 ∧
  p.d * hill p.α p.γ eq.1 - p.c * eq.2 = 0

private def IsForwardSolution (p : Params) (G I : ℝ → ℝ) : Prop :=
  ContinuousOn G (Set.Icc (-p.τ) 0) ∧
  (∀ s ∈ Set.Icc (-p.τ) 0, 0 < G s) ∧
  0 < I 0 ∧
  ∀ t : ℝ, 0 ≤ t →
    HasDerivWithinAt G (p.b - p.e * G t - p.a * G t * I t) (Set.Ici 0) t ∧
    HasDerivWithinAt I (p.d * hill p.α p.γ (G (t - p.τ)) - p.c * I t) (Set.Ici 0) t

private def GloballyAsymptoticallyStable (p : Params) : Prop :=
  ∃ eq : ℝ × ℝ, IsEquilibrium p eq ∧
    (∀ eq' : ℝ × ℝ, IsEquilibrium p eq' → eq' = eq) ∧
    (∀ ε > 0, ∃ η > 0, ∀ G I : ℝ → ℝ, IsForwardSolution p G I →
      (∀ s ∈ Set.Icc (-p.τ) 0, |G s - eq.1| < η) →
      |I 0 - eq.2| < η →
      ∀ t : ℝ, 0 ≤ t → |G t - eq.1| < ε ∧ |I t - eq.2| < ε) ∧
    (∀ G I : ℝ → ℝ, IsForwardSolution p G I →
      Tendsto G atTop (𝓝 eq.1) ∧ Tendsto I atTop (𝓝 eq.2))

private lemma hill_eq_of_nonneg {α γ x : ℝ} (hx : 0 ≤ x) :
    hill α γ x = x ^ γ / (α ^ γ + x ^ γ) := by
  unfold hill
  rw [max_eq_left hx]

private lemma hill_continuous {α γ : ℝ} (hα : 0 < α) (hγ : 0 < γ) :
    Continuous (hill α γ) := by
  unfold hill
  refine Continuous.div ?_ ?_ ?_
  · exact (continuous_id.max continuous_const).rpow_const (fun _ => Or.inr (le_of_lt hγ))
  · exact continuous_const.add
      ((continuous_id.max continuous_const).rpow_const (fun _ => Or.inr (le_of_lt hγ)))
  · intro x
    have h1 : 0 < α ^ γ := Real.rpow_pos_of_pos hα γ
    have h2 : 0 ≤ (max x 0) ^ γ := Real.rpow_nonneg (le_max_right x 0) γ
    linarith

private structure GoodParams (p : Params) : Prop where
  ha : 0 < p.a
  hb : 0 < p.b
  hc : 0 < p.c
  hd : 0 < p.d
  he : 0 < p.e
  hα : 0 < p.α
  hγ : 3 < p.γ
  hτ : 0 < p.τ
  h_lo : 0 < p.b - p.e * (p.α / 2) - p.a * (p.α / 2) * (p.d / p.c) * (1 / 9)
  h_hi : p.b - p.e * p.α - p.a * p.α * (p.d / p.c) * (1 / 2) < 0
  h_m1 : p.a * (p.d * p.γ / 4) * p.τ < p.c
  h_m2 : p.a * p.τ ^ 2 * (p.d * p.γ / 4) * ((2 * p.b / p.α) * p.γ * 2) <
    2 * (p.c - p.a * (p.d * p.γ / 4) * p.τ)

private lemma subject7_good : GoodParams subject7 where
  ha := by unfold subject7; norm_num
  hb := by unfold subject7; norm_num
  hc := by unfold subject7; norm_num
  hd := by unfold subject7; norm_num
  he := by unfold subject7; norm_num
  hα := by unfold subject7; norm_num
  hγ := by unfold subject7; norm_num
  hτ := by unfold subject7; norm_num
  h_lo := by unfold subject7; norm_num
  h_hi := by unfold subject7; norm_num
  h_m1 := by unfold subject7; norm_num
  h_m2 := by unfold subject7; norm_num

private lemma subject27_good : GoodParams subject27 where
  ha := by unfold subject27; norm_num
  hb := by unfold subject27; norm_num
  hc := by unfold subject27; norm_num
  hd := by unfold subject27; norm_num
  he := by unfold subject27; norm_num
  hα := by unfold subject27; norm_num
  hγ := by unfold subject27; norm_num
  hτ := by unfold subject27; norm_num
  h_lo := by unfold subject27; norm_num
  h_hi := by unfold subject27; norm_num
  h_m1 := by unfold subject27; norm_num
  h_m2 := by unfold subject27; norm_num

private lemma integral_id_eq (a b : ℝ) : ∫ s in a..b, s = (b ^ 2 - a ^ 2) / 2 := by
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun s : ℝ => s ^ 2 / 2)
    (f' := fun s : ℝ => s) (a := a) (b := b)
    (fun s _ => by
      have hd : HasDerivAt (fun x : ℝ => x ^ 2 / 2) ((↑(2 : ℕ) * s ^ (2 - 1) * 1) / 2) s :=
        ((hasDerivAt_id' s).pow 2).div_const 2
      have heq : (↑(2 : ℕ) * s ^ (2 - 1) * 1) / 2 = s := by norm_num
      rwa [heq] at hd)
    (continuous_id.intervalIntegrable a b)
  linarith

private lemma exp_sub_one_le_four_mul {v : ℝ} (hv0 : 0 ≤ v) (hv1 : v ≤ 1) :
    Real.exp v - 1 ≤ 4 * v := by
  have hhalf : 1 - v / 2 ≤ Real.exp (-(v / 2)) := by
    have := Real.add_one_le_exp (-(v / 2)); linarith
  have hpos : 0 < 1 - v / 2 := by linarith
  have hmul : (1 - v / 2) * Real.exp (v / 2) ≤ 1 := by
    have h1 := mul_le_mul_of_nonneg_right hhalf (le_of_lt (Real.exp_pos (v / 2)))
    rw [← Real.exp_add, neg_add_cancel, Real.exp_zero] at h1
    exact h1
  have hsq : (1 - v / 2) ^ 2 * Real.exp v ≤ 1 := by
    have h1 : ((1 - v / 2) * Real.exp (v / 2)) ^ 2 ≤ 1 ^ 2 :=
      sq_le_sq' (by nlinarith [Real.exp_pos (v / 2)]) hmul
    have h2 : ((1 - v / 2) * Real.exp (v / 2)) ^ 2 = (1 - v / 2) ^ 2 * Real.exp v := by
      rw [mul_pow, ← Real.exp_nat_mul]
      congr 2; push_cast; ring
    linarith
  have hq : 1 / 4 ≤ (1 - v / 2) ^ 2 := by nlinarith
  have hdiff : (1 - v / 2) ^ 2 * (Real.exp v - 1) ≤ v - v ^ 2 / 4 := by nlinarith
  nlinarith [sq_nonneg v, Real.one_le_exp hv0]

private lemma hill_pos {α γ x : ℝ} (hα : 0 < α) (hx : 0 < x) :
    0 < hill α γ x := by
  rw [hill_eq_of_nonneg (le_of_lt hx)]
  have h1 : 0 < x ^ γ := Real.rpow_pos_of_pos hx γ
  have h2 : 0 < α ^ γ := Real.rpow_pos_of_pos hα γ
  positivity

private lemma hill_lt_one {α γ x : ℝ} (hα : 0 < α) (hx : 0 < x) :
    hill α γ x < 1 := by
  rw [hill_eq_of_nonneg (le_of_lt hx)]
  have h1 : 0 < x ^ γ := Real.rpow_pos_of_pos hx γ
  have h2 : 0 < α ^ γ := Real.rpow_pos_of_pos hα γ
  rw [div_lt_one (by linarith)]
  linarith

private lemma hill_strictMono {α γ x y : ℝ} (hα : 0 < α) (hγ : 0 < γ)
    (hx : 0 < x) (hxy : x < y) : hill α γ x < hill α γ y := by
  have hy : 0 < y := lt_trans hx hxy
  rw [hill_eq_of_nonneg (le_of_lt hx), hill_eq_of_nonneg (le_of_lt hy)]
  have ha : 0 < α ^ γ := Real.rpow_pos_of_pos hα γ
  have hxp : 0 < x ^ γ := Real.rpow_pos_of_pos hx γ
  have hyp : 0 < y ^ γ := Real.rpow_pos_of_pos hy γ
  have hpow : x ^ γ < y ^ γ := Real.rpow_lt_rpow (le_of_lt hx) hxy hγ
  rw [div_lt_div_iff₀ (by linarith) (by linarith)]
  nlinarith

private lemma hill_continuousOn {α γ : ℝ} (hα : 0 < α) :
    ContinuousOn (hill α γ) (Set.Ioi 0) := by
  refine ContinuousOn.congr (f := fun x : ℝ => x ^ γ / (α ^ γ + x ^ γ)) ?_
    (fun x hx => hill_eq_of_nonneg (le_of_lt hx))
  refine ContinuousOn.div ?_ ?_ ?_
  · exact fun x hx => (Real.continuousAt_rpow_const x γ (Or.inl (ne_of_gt hx))).continuousWithinAt
  · refine continuousOn_const.add ?_
    exact fun x hx => (Real.continuousAt_rpow_const x γ (Or.inl (ne_of_gt hx))).continuousWithinAt
  · intro x hx
    have h1 : 0 < α ^ γ := Real.rpow_pos_of_pos hα γ
    have h2 : 0 < x ^ γ := Real.rpow_pos_of_pos hx γ
    linarith

private lemma hill_self {α γ : ℝ} (hα : 0 < α) : hill α γ α = 1 / 2 := by
  rw [hill_eq_of_nonneg (le_of_lt hα)]
  have ha : 0 < α ^ γ := Real.rpow_pos_of_pos hα γ
  field_simp
  ring

private lemma hill_half_lt {α γ : ℝ} (hα : 0 < α) (hγ : 3 < γ) :
    hill α γ (α / 2) < 1 / 9 := by
  rw [hill_eq_of_nonneg (by linarith)]
  have h2pow : (8 : ℝ) < (2 : ℝ) ^ γ := by
    have h8 : (8 : ℝ) = (2 : ℝ) ^ (3 : ℝ) := by norm_num
    rw [h8]
    exact Real.rpow_lt_rpow_of_exponent_lt (by norm_num) hγ
  have hdiv : (α / 2) ^ γ = α ^ γ / (2 : ℝ) ^ γ :=
    Real.div_rpow (le_of_lt hα) (by norm_num) γ
  rw [hdiv]
  have ha : 0 < α ^ γ := Real.rpow_pos_of_pos hα γ
  have h2p : 0 < (2 : ℝ) ^ γ := by linarith
  have hden : 0 < α ^ γ + α ^ γ / (2 : ℝ) ^ γ := by positivity
  rw [div_lt_div_iff₀ hden (by norm_num)]
  have hmul : α ^ γ / (2 : ℝ) ^ γ * 9 = α ^ γ * (9 / (2 : ℝ) ^ γ) := by ring
  have hfac : 1 * (α ^ γ + α ^ γ / (2 : ℝ) ^ γ) = α ^ γ * (1 + 1 / (2 : ℝ) ^ γ) := by ring
  have h9 : 9 / (2 : ℝ) ^ γ < 1 + 1 / (2 : ℝ) ^ γ := by
    rw [div_lt_iff₀ h2p]
    have h1 : (1 + 1 / (2 : ℝ) ^ γ) * (2 : ℝ) ^ γ = (2 : ℝ) ^ γ + 1 := by field_simp
    linarith
  rw [hmul, hfac]
  exact mul_lt_mul_of_pos_left h9 ha

private lemma rpow_ratio_le {G Gb γ : ℝ} (hG : 0 < G) (hGb : 0 < Gb) (hγ : 1 ≤ γ) :
    G ^ (γ - 1) * |G - Gb| ≤ |G ^ γ - Gb ^ γ| := by
  have hγ0 : 0 ≤ γ - 1 := by linarith
  have hGmul : G ^ (γ - 1) * G = G ^ γ := by
    conv_rhs => rw [show γ = (γ - 1) + 1 by ring]
    rw [Real.rpow_add hG, Real.rpow_one]
  have hGbmul : Gb ^ (γ - 1) * Gb = Gb ^ γ := by
    conv_rhs => rw [show γ = (γ - 1) + 1 by ring]
    rw [Real.rpow_add hGb, Real.rpow_one]
  rcases le_total Gb G with hle | hle
  · have hpow : Gb ^ γ ≤ G ^ γ := Real.rpow_le_rpow (le_of_lt hGb) hle (by linarith)
    have hpow1 : Gb ^ (γ - 1) ≤ G ^ (γ - 1) := Real.rpow_le_rpow (le_of_lt hGb) hle hγ0
    rw [abs_of_nonneg (sub_nonneg.mpr hle), abs_of_nonneg (sub_nonneg.mpr hpow)]
    nlinarith
  · have hpow : G ^ γ ≤ Gb ^ γ := Real.rpow_le_rpow (le_of_lt hG) hle (by linarith)
    have hpow1 : G ^ (γ - 1) ≤ Gb ^ (γ - 1) := Real.rpow_le_rpow (le_of_lt hG) hle hγ0
    rw [abs_of_nonpos (sub_nonpos.mpr hle), abs_of_nonpos (sub_nonpos.mpr hpow)]
    nlinarith

private noncomputable def eqFn (p : Params) (G : ℝ) : ℝ :=
  p.b - p.e * G - p.a * G * (p.d / p.c) * hill p.α p.γ G

private lemma eqFn_strictAnti {p : Params} (hp : GoodParams p) :
    StrictAntiOn (eqFn p) (Set.Ioi 0) := by
  intro x hx y hy hxy
  have hx0 : 0 < x := hx
  unfold eqFn
  have h1 : hill p.α p.γ x < hill p.α p.γ y :=
    hill_strictMono hp.hα (by linarith [hp.hγ]) hx0 hxy
  have h2 : 0 < hill p.α p.γ x := hill_pos hp.hα hx0
  have h3 : 0 < p.a * (p.d / p.c) := by have := hp.ha; have := hp.hd; have := hp.hc; positivity
  have h4 : x * hill p.α p.γ x < y * hill p.α p.γ y := by nlinarith
  have h5 : p.e * x < p.e * y := mul_lt_mul_of_pos_left hxy hp.he
  have h6 : p.a * x * (p.d / p.c) * hill p.α p.γ x <
      p.a * y * (p.d / p.c) * hill p.α p.γ y := by
    have ha1 : p.a * x * (p.d / p.c) * hill p.α p.γ x =
        (p.a * (p.d / p.c)) * (x * hill p.α p.γ x) := by ring
    have ha2 : p.a * y * (p.d / p.c) * hill p.α p.γ y =
        (p.a * (p.d / p.c)) * (y * hill p.α p.γ y) := by ring
    rw [ha1, ha2]
    exact mul_lt_mul_of_pos_left h4 h3
  linarith

private lemma exists_unique_equilibrium {p : Params} (hp : GoodParams p) :
    ∃ eq : ℝ × ℝ, IsEquilibrium p eq ∧ p.α / 2 < eq.1 ∧ eq.1 < p.α ∧
      ∀ eq' : ℝ × ℝ, IsEquilibrium p eq' → eq' = eq := by
  have hcont : ContinuousOn (eqFn p) (Set.Icc (p.α / 2) p.α) := by
    unfold eqFn
    refine ((continuousOn_const.sub (continuousOn_const.mul continuousOn_id)).sub ?_)
    refine ((continuousOn_const.mul continuousOn_id).mul continuousOn_const).mul ?_
    refine (hill_continuousOn hp.hα).mono ?_
    intro x hx
    exact Set.mem_Ioi.mpr (by linarith [hx.1, hp.hα])
  have hval_lo : 0 < eqFn p (p.α / 2) := by
    unfold eqFn
    have hlt : hill p.α p.γ (p.α / 2) < 1 / 9 := hill_half_lt hp.hα hp.hγ
    have hcpos : 0 < p.a * (p.α / 2) * (p.d / p.c) := by
      have := hp.ha; have := hp.hα; have := hp.hd; have := hp.hc; positivity
    have hmul : p.a * (p.α / 2) * (p.d / p.c) * hill p.α p.γ (p.α / 2) <
        p.a * (p.α / 2) * (p.d / p.c) * (1 / 9) := mul_lt_mul_of_pos_left hlt hcpos
    linarith [hp.h_lo]
  have hval_hi : eqFn p p.α < 0 := by
    unfold eqFn
    rw [hill_self hp.hα]
    exact hp.h_hi
  have h0mem : (0 : ℝ) ∈ Set.Icc (eqFn p p.α) (eqFn p (p.α / 2)) :=
    ⟨le_of_lt hval_hi, le_of_lt hval_lo⟩
  obtain ⟨Gb, hGb_mem, hGb_eq⟩ := intermediate_value_Icc' (by linarith [hp.hα]) hcont h0mem
  have hGb_gt : p.α / 2 < Gb := by
    rcases eq_or_lt_of_le hGb_mem.1 with h | h
    · exfalso; rw [← h] at hGb_eq; linarith
    · exact h
  have hGb_lt : Gb < p.α := by
    rcases eq_or_lt_of_le hGb_mem.2 with h | h
    · exfalso; rw [h] at hGb_eq; linarith
    · exact h
  have hGb_pos : 0 < Gb := by linarith [hp.hα]
  let Ib : ℝ := (p.d / p.c) * hill p.α p.γ Gb
  have hIb_pos : 0 < Ib := by
    have := hp.hd; have := hp.hc
    have hh : 0 < hill p.α p.γ Gb := hill_pos hp.hα hGb_pos
    positivity
  have hEq : IsEquilibrium p (Gb, Ib) := by
    refine ⟨hGb_pos, hIb_pos, ?_, ?_⟩
    · dsimp only
      have h1 : p.a * Gb * Ib = p.a * Gb * (p.d / p.c) * hill p.α p.γ Gb := by dsimp [Ib]; ring
      rw [h1]
      exact hGb_eq
    · dsimp only [Ib]
      have hc0 : p.c ≠ 0 := ne_of_gt hp.hc
      field_simp
      ring
  refine ⟨(Gb, Ib), hEq, hGb_gt, hGb_lt, ?_⟩
  intro eq' heq'
  have hI' : eq'.2 = (p.d / p.c) * hill p.α p.γ eq'.1 := by
    have hc0 : p.c ≠ 0 := ne_of_gt hp.hc
    have h2 := heq'.2.2.2
    field_simp
    linarith
  have hG' : eqFn p eq'.1 = 0 := by
    unfold eqFn
    have h1 := heq'.2.2.1
    rw [hI'] at h1
    linarith
  have hGeq : eq'.1 = Gb := by
    rcases lt_trichotomy eq'.1 Gb with hlt | heq | hgt
    · exfalso; have := eqFn_strictAnti hp heq'.1 hGb_pos hlt; linarith
    · exact heq
    · exfalso; have := eqFn_strictAnti hp hGb_pos heq'.1 hgt; linarith
  ext
  · exact hGeq
  · dsimp only [Ib]; rw [hI', hGeq]

private lemma hasDerivAt_exp_const_mul (c t : ℝ) :
    HasDerivAt (fun s => Real.exp (c * s)) (c * Real.exp (c * t)) t := by
  have h1 : HasDerivAt (fun s => c * s) c t := by
    simpa using (hasDerivAt_id' t).const_mul c
  convert h1.exp using 1; ring

private lemma forward_pos {p : Params} (hp : GoodParams p) {G I : ℝ → ℝ}
    (hsol : IsForwardSolution p G I) :
    (∀ t : ℝ, -p.τ ≤ t → 0 < G t) ∧ (∀ t : ℝ, 0 ≤ t → 0 < I t) := by
  obtain ⟨hGcont_init, hGpos_init, hI0, hode⟩ := hsol
  have hGcont0 : ContinuousOn G (Set.Ici 0) :=
    fun t ht => (hode t ht).1.continuousWithinAt
  have hIcont0 : ContinuousOn I (Set.Ici 0) :=
    fun t ht => (hode t ht).2.continuousWithinAt
  have hGcont : ContinuousOn G (Set.Ici (-p.τ)) := by
    have hunion : Set.Ici (-p.τ) = Set.Icc (-p.τ) 0 ∪ Set.Ici 0 := by
      ext t; simp only [Set.mem_Ici, Set.mem_union, Set.mem_Icc]
      constructor
      · intro ht; rcases le_or_gt t 0 with h | h; exact Or.inl ⟨ht, h⟩; exact Or.inr (le_of_lt h)
      · rintro (⟨ht, _⟩ | ht); exact ht; linarith [hp.hτ]
    rw [hunion]
    exact ContinuousOn.union_of_isClosed hGcont_init hGcont0 isClosed_Icc isClosed_Ici
  have hstep : ∀ n : ℕ, (∀ t ∈ Set.Icc (-p.τ) ((n : ℝ) * p.τ), 0 < G t) ∧
      (∀ t ∈ Set.Icc 0 ((n : ℝ) * p.τ), 0 < I t) := by
    intro n
    induction n with
    | zero =>
      simp only [Nat.cast_zero, zero_mul]
      refine ⟨hGpos_init, ?_⟩
      intro t ht
      have ht0 : t = 0 := le_antisymm ht.2 ht.1
      rw [ht0]; exact hI0
    | succ k ih =>
      obtain ⟨ihG, ihI⟩ := ih
      have hk0 : (0 : ℝ) ≤ (k : ℝ) * p.τ := mul_nonneg (Nat.cast_nonneg k) (le_of_lt hp.hτ)
      have hk1 : ((k + 1 : ℕ) : ℝ) * p.τ = (k : ℝ) * p.τ + p.τ := by push_cast; ring
      have hI_next : ∀ t ∈ Set.Icc ((k : ℝ) * p.τ) (((k + 1 : ℕ) : ℝ) * p.τ), 0 < I t := by
        let F : ℝ → ℝ := fun t => Real.exp (p.c * t) * I t
        have hFmono : MonotoneOn F (Set.Icc ((k : ℝ) * p.τ) (((k + 1 : ℕ) : ℝ) * p.τ)) := by
          apply monotoneOn_of_deriv_nonneg (convex_Icc _ _)
          · exact ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn).mul
              (hIcont0.mono (fun t ht => le_trans hk0 ht.1))
          · intro t ht
            rw [interior_Icc] at ht
            have ht0 : 0 < t := lt_of_le_of_lt hk0 ht.1
            have hId := (hode t (le_of_lt ht0)).2.hasDerivAt (Ici_mem_nhds ht0)
            exact ((hasDerivAt_exp_const_mul p.c t).mul hId).differentiableAt.differentiableWithinAt
          · intro t ht
            rw [interior_Icc] at ht
            have ht0 : 0 < t := lt_of_le_of_lt hk0 ht.1
            have hId := (hode t (le_of_lt ht0)).2.hasDerivAt (Ici_mem_nhds ht0)
            have hFd : HasDerivAt F
                (Real.exp (p.c * t) * (p.d * hill p.α p.γ (G (t - p.τ)))) t := by
              have h1 := (hasDerivAt_exp_const_mul p.c t).mul hId
              have heq : p.c * Real.exp (p.c * t) * I t +
                  Real.exp (p.c * t) * (p.d * hill p.α p.γ (G (t - p.τ)) - p.c * I t) =
                  Real.exp (p.c * t) * (p.d * hill p.α p.γ (G (t - p.τ))) := by ring
              rwa [heq] at h1
            rw [hFd.deriv]
            have hshift : t - p.τ ∈ Set.Icc (-p.τ) ((k : ℝ) * p.τ) := ⟨by linarith [ht.1], by linarith [ht.2]⟩
            have hGsh : 0 < G (t - p.τ) := ihG (t - p.τ) hshift
            have hh : 0 < hill p.α p.γ (G (t - p.τ)) := hill_pos hp.hα hGsh
            have := hp.hd
            positivity
        intro t ht
        have hkI : 0 < I ((k : ℝ) * p.τ) := ihI ((k : ℝ) * p.τ) ⟨hk0, le_rfl⟩
        have hF0 : 0 < F ((k : ℝ) * p.τ) := mul_pos (Real.exp_pos _) hkI
        have hFle : F ((k : ℝ) * p.τ) ≤ F t :=
          hFmono ⟨le_rfl, by linarith [hp.hτ]⟩ ht ht.1
        have hFt : 0 < Real.exp (p.c * t) * I t := lt_of_lt_of_le hF0 hFle
        exact pos_of_mul_pos_right hFt (le_of_lt (Real.exp_pos _))
      have hG_next : ∀ t ∈ Set.Icc ((k : ℝ) * p.τ) (((k + 1 : ℕ) : ℝ) * p.τ), 0 < G t := by
        by_contra hnot
        push Not at hnot
        obtain ⟨t1, ht1_mem, ht1_le⟩ := hnot
        let S := {t ∈ Set.Icc ((k : ℝ) * p.τ) (((k + 1 : ℕ) : ℝ) * p.τ) | G t ≤ 0}
        have hSne : S.Nonempty := ⟨t1, ht1_mem, ht1_le⟩
        have hSbd : BddBelow S := ⟨(k : ℝ) * p.τ, fun t ht => ht.1.1⟩
        let t0 := sInf S
        have hSclosed : IsClosed S := by
          have h2 : ContinuousOn G (Set.Icc ((k : ℝ) * p.τ) (((k + 1 : ℕ) : ℝ) * p.τ)) :=
            hGcont.mono (fun t ht => Set.mem_Ici.mpr (by linarith [ht.1, hk0, hp.hτ]))
          exact h2.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic
        have ht0_mem : t0 ∈ S := hSclosed.csInf_mem hSne hSbd
        have hkG : 0 < G ((k : ℝ) * p.τ) := ihG ((k : ℝ) * p.τ) ⟨by linarith [hp.hτ], le_rfl⟩
        have ht0_gt : (k : ℝ) * p.τ < t0 := by
          rcases eq_or_lt_of_le ht0_mem.1.1 with h | h
          · exfalso; rw [← h] at ht0_mem; linarith [ht0_mem.2]
          · exact h
        have ht0_pos : 0 < t0 := lt_of_le_of_lt hk0 ht0_gt
        have hG_lt_pos : ∀ s ∈ Set.Ico ((k : ℝ) * p.τ) t0, 0 < G s := by
          intro s hs
          by_contra hle; push Not at hle
          have hs_mem : s ∈ S := ⟨⟨hs.1, le_trans (le_of_lt hs.2) ht0_mem.1.2⟩, hle⟩
          have := csInf_le hSbd hs_mem
          linarith [hs.2]
        have hGt0 : G t0 = 0 := by
          apply le_antisymm ht0_mem.2
          have hcont_t0 : ContinuousAt G t0 :=
            (hGcont0 t0 (le_of_lt ht0_pos)).continuousAt (Ici_mem_nhds ht0_pos)
          by_contra hneg; push Not at hneg
          have hev : ∀ᶠ s in 𝓝 t0, G s < 0 := hcont_t0.eventually (gt_mem_nhds hneg)
          obtain ⟨δ, hδ, hball⟩ := Metric.eventually_nhds_iff.mp hev
          let s := max ((k : ℝ) * p.τ) (t0 - δ / 2)
          have hs1 : s ∈ Set.Ico ((k : ℝ) * p.τ) t0 := ⟨le_max_left _ _, max_lt ht0_gt (by linarith)⟩
          have hs2 : dist s t0 < δ := by
            rw [Real.dist_eq, abs_lt]
            constructor
            · have : t0 - δ / 2 ≤ s := le_max_right _ _; linarith
            · linarith [hs1.2]
          linarith [hG_lt_pos s hs1, hball hs2]
        have hGd : HasDerivAt G p.b t0 := by
          have hd0 := (hode t0 (le_of_lt ht0_pos)).1.hasDerivAt (Ici_mem_nhds ht0_pos)
          simpa [hGt0] using hd0
        have hslope' : Tendsto (fun s => (s - t0)⁻¹ * (G s - G t0)) (𝓝[<] t0) (𝓝 p.b) :=
          (hasDerivAt_iff_tendsto_slope.mp hGd).mono_left (nhdsLT_le_nhdsNE t0)
        have hev_neg : ∀ᶠ s in 𝓝[<] t0, G s < G t0 := by
          have hpos_slope : ∀ᶠ s in 𝓝[<] t0, 0 < (s - t0)⁻¹ * (G s - G t0) :=
            hslope'.eventually (lt_mem_nhds hp.hb)
          filter_upwards [hpos_slope, self_mem_nhdsWithin] with s hs_sl hs_lt
          have hst : s - t0 < 0 := sub_neg.mpr hs_lt
          have hinv : (s - t0)⁻¹ < 0 := inv_lt_zero.mpr hst
          have hsub : G s - G t0 < 0 := by nlinarith
          linarith
        obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff.mp (eventually_nhdsWithin_iff.mp hev_neg)
        let s := max ((k : ℝ) * p.τ) (t0 - ε / 2)
        have hs_mem : s ∈ Set.Ico ((k : ℝ) * p.τ) t0 :=
          ⟨le_max_left _ _, max_lt ht0_gt (by linarith)⟩
        have hs_dist : dist s t0 < ε := by
          rw [Real.dist_eq, abs_lt]; constructor
          · have : t0 - ε / 2 ≤ s := le_max_right _ _; linarith
          · linarith [hs_mem.2]
        have hs_lt : G s < G t0 := hball hs_dist hs_mem.2
        linarith [hG_lt_pos s hs_mem, hGt0]
      refine ⟨?_, ?_⟩
      · intro t ht
        rcases le_or_gt t ((k : ℝ) * p.τ) with h | h
        · exact ihG t ⟨ht.1, h⟩
        · exact hG_next t ⟨le_of_lt h, ht.2⟩
      · intro t ht
        rcases le_or_gt t ((k : ℝ) * p.τ) with h | h
        · exact ihI t ⟨ht.1, h⟩
        · exact hI_next t ⟨le_of_lt h, ht.2⟩
  refine ⟨?_, ?_⟩
  · intro t ht
    obtain ⟨n, hn⟩ := exists_nat_gt (t / p.τ)
    have htle : t ≤ (n : ℝ) * p.τ := by
      have := (div_lt_iff₀ hp.hτ).mp hn
      linarith
    exact (hstep n).1 t ⟨ht, htle⟩
  · intro t ht
    obtain ⟨n, hn⟩ := exists_nat_gt (t / p.τ)
    have htle : t ≤ (n : ℝ) * p.τ := by
      have := (div_lt_iff₀ hp.hτ).mp hn
      linarith
    exact (hstep n).2 t ⟨ht, htle⟩

private lemma barbalat_lipschitz {W : ℝ → ℝ} {t0 L B : ℝ}
    (hW_nonneg : ∀ t ≥ t0, 0 ≤ W t)
    (hW_lip : ∀ t1 ≥ t0, ∀ t2 ≥ t0, |W t1 - W t2| ≤ L * |t1 - t2|)
    (hL : 0 ≤ L)
    (hW_int : ∀ T ≥ t0, ∫ t in t0..T, W t ≤ B)
    (hW_cont : ContinuousOn W (Set.Ici t0)) :
    Tendsto W atTop (𝓝 0) := by
  rw [Metric.tendsto_atTop]
  intro ε hε
  by_contra hnot
  push Not at hnot
  let δ : ℝ := ε / (2 * (L + 1))
  have hδ : 0 < δ := by positivity
  have hpick : ∀ s ≥ t0, ∃ t ≥ s, ε ≤ W t := by
    intro s hs
    obtain ⟨t, hts, hWt⟩ := hnot s
    refine ⟨t, hts, ?_⟩
    rw [Real.dist_eq, sub_zero, abs_of_nonneg (hW_nonneg t (le_trans hs hts))] at hWt
    exact hWt
  have hgrow : ∀ N : ℕ, ∃ T ≥ t0, (N : ℝ) * ((ε / 2) * δ) ≤ ∫ t in t0..T, W t := by
    intro N
    induction N with
    | zero =>
      refine ⟨t0, le_rfl, ?_⟩
      simp
    | succ k ih =>
      obtain ⟨T, hTge, hTint⟩ := ih
      obtain ⟨t1, ht1_ge, hWt1⟩ := hpick T hTge
      have ht1_t0 : t0 ≤ t1 := le_trans hTge ht1_ge
      refine ⟨t1 + δ, by linarith, ?_⟩
      have hint1 : IntervalIntegrable W MeasureTheory.volume t0 T :=
        (hW_cont.mono (fun s hs => by
          rw [Set.uIcc_of_le hTge] at hs; exact hs.1)).intervalIntegrable
      have hint2 : IntervalIntegrable W MeasureTheory.volume T t1 :=
        (hW_cont.mono (fun s hs => by
          rw [Set.uIcc_of_le ht1_ge] at hs; exact le_trans hTge hs.1)).intervalIntegrable
      have hint3 : IntervalIntegrable W MeasureTheory.volume t1 (t1 + δ) :=
        (hW_cont.mono (fun s hs => by
          rw [Set.uIcc_of_le (by linarith : t1 ≤ t1 + δ)] at hs; exact le_trans ht1_t0 hs.1)).intervalIntegrable
      have hsplit1 : ∫ t in t0..(t1 + δ), W t = (∫ t in t0..t1, W t) + ∫ t in t1..(t1 + δ), W t :=
        (intervalIntegral.integral_add_adjacent_intervals (hint1.trans hint2) hint3).symm
      have hsplit2 : ∫ t in t0..t1, W t = (∫ t in t0..T, W t) + ∫ t in T..t1, W t :=
        (intervalIntegral.integral_add_adjacent_intervals hint1 hint2).symm
      have hmid_nonneg : 0 ≤ ∫ t in T..t1, W t :=
        intervalIntegral.integral_nonneg ht1_ge (fun s hs => hW_nonneg s (le_trans hTge hs.1))
      have hpiece : (ε / 2) * δ ≤ ∫ t in t1..(t1 + δ), W t := by
        have hconst : ∫ _ in t1..(t1 + δ), (ε / 2 : ℝ) = (ε / 2) * δ := by
          rw [intervalIntegral.integral_const, smul_eq_mul]; ring
        rw [← hconst]
        apply intervalIntegral.integral_mono_on (by linarith) intervalIntegrable_const hint3
        intro s hs
        have hlip := hW_lip s (le_trans ht1_t0 hs.1) t1 ht1_t0
        have habs : |s - t1| ≤ δ := by
          rw [abs_of_nonneg (sub_nonneg.mpr hs.1)]; linarith [hs.2]
        have hdiff : W t1 - W s ≤ L * δ := by
          have h1 : -(W s - W t1) ≤ |W s - W t1| := neg_le_abs _
          have hmul : L * |s - t1| ≤ L * δ := mul_le_mul_of_nonneg_left habs hL
          linarith
        have hLδ : L * δ ≤ ε / 2 := by
          dsimp [δ]
          have hden : (0 : ℝ) < 2 * (L + 1) := by positivity
          rw [mul_div_assoc', div_le_iff₀ hden]
          nlinarith
        linarith
      rw [hsplit1, hsplit2]
      push_cast
      linarith
  have hstep_pos : 0 < (ε / 2) * δ := by positivity
  obtain ⟨N, hN⟩ := exists_nat_gt (B / ((ε / 2) * δ))
  obtain ⟨T, hTge, hTint⟩ := hgrow N
  have hB : B < (N : ℝ) * ((ε / 2) * δ) := (div_lt_iff₀ hstep_pos).mp hN
  linarith [hW_int T hTge]

private noncomputable def sdmPhi (p : Params) (Gb u : ℝ) : ℝ :=
  (p.b / Gb) * (1 - Real.exp (-u))

private noncomputable def sdmPsi (p : Params) (Gb u : ℝ) : ℝ :=
  p.d * (hill p.α p.γ (Gb * Real.exp u) - hill p.α p.γ Gb)

private noncomputable def sdmPsi' (p : Params) (Gb u : ℝ) : ℝ :=
  p.d * p.γ * p.α ^ p.γ * (Gb * Real.exp u) ^ p.γ /
    (p.α ^ p.γ + (Gb * Real.exp u) ^ p.γ) ^ 2

private noncomputable def sdmPot (p : Params) (Gb u : ℝ) : ℝ :=
  ∫ s in (0 : ℝ)..u, sdmPsi p Gb s

private noncomputable def sdmLψ (p : Params) : ℝ := p.d * p.γ / 4
private noncomputable def sdmCφ (p : Params) : ℝ := (2 * p.b / p.α) * p.γ * 2
private noncomputable def sdmEtaK (p : Params) : ℝ := (p.c - p.a * sdmLψ p * p.τ) / p.τ
private noncomputable def sdmC1 (p : Params) : ℝ :=
  1 / p.a - p.τ / (2 * sdmEtaK p) * (sdmLψ p * sdmCφ p)
private noncomputable def sdmC2 (p : Params) : ℝ := (p.c - p.a * sdmLψ p * p.τ) / 2

private lemma sdm_consts_pos {p : Params} (hp : GoodParams p) :
    0 < sdmLψ p ∧ 0 < sdmCφ p ∧ 0 < sdmEtaK p ∧ 0 < sdmC1 p ∧ 0 < sdmC2 p := by
  have hL : 0 < sdmLψ p := by unfold sdmLψ; have := hp.hd; have := hp.hγ; positivity
  have hC : 0 < sdmCφ p := by unfold sdmCφ; have := hp.hb; have := hp.hα; have := hp.hγ; positivity
  have hm : 0 < p.c - p.a * sdmLψ p * p.τ := sub_pos.mpr hp.h_m1
  have hE : 0 < sdmEtaK p := div_pos hm hp.hτ
  have h2 : 0 < sdmC2 p := by unfold sdmC2; positivity
  have h1 : 0 < sdmC1 p := by
    unfold sdmC1 sdmEtaK
    let m := p.c - p.a * sdmLψ p * p.τ
    have hm_pos : 0 < m := hm
    have hrew : 1 / p.a - p.τ / (2 * (m / p.τ)) * (sdmLψ p * sdmCφ p) =
        (2 * m - p.a * p.τ ^ 2 * sdmLψ p * sdmCφ p) / (p.a * (2 * m)) := by
      have ha0 : p.a ≠ 0 := ne_of_gt hp.ha
      have hτ0 : p.τ ≠ 0 := ne_of_gt hp.hτ
      have hm0 : m ≠ 0 := ne_of_gt hm_pos
      field_simp [ha0, hτ0, hm0]
    change 0 < 1 / p.a - p.τ / (2 * (m / p.τ)) * (sdmLψ p * sdmCφ p)
    rw [hrew]
    apply div_pos _ (by have := hp.ha; positivity)
    dsimp [m]; unfold sdmLψ sdmCφ
    linarith [hp.h_m2]
  exact ⟨hL, hC, hE, h1, h2⟩

private lemma sdmPsi_hasDerivAt {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) (u : ℝ) :
    HasDerivAt (sdmPsi p Gb) (sdmPsi' p Gb u) u := by
  have hGe : 0 < Gb * Real.exp u := mul_pos hGb (Real.exp_pos u)
  have h1 : HasDerivAt (fun s => Gb * Real.exp s) (Gb * Real.exp u) u :=
    (Real.hasDerivAt_exp u).const_mul Gb
  have h2' : HasDerivAt (fun s => (Gb * Real.exp s) ^ p.γ)
      (p.γ * (Gb * Real.exp u) ^ p.γ) u := by
    have h2 := h1.rpow_const (p := p.γ) (Or.inl (ne_of_gt hGe))
    have hmul : (Gb * Real.exp u) ^ (p.γ - 1) * (Gb * Real.exp u) =
        (Gb * Real.exp u) ^ p.γ := by
      conv_rhs => rw [show p.γ = (p.γ - 1) + 1 by ring]
      rw [Real.rpow_add hGe, Real.rpow_one]
    have heq : Gb * Real.exp u * p.γ * (Gb * Real.exp u) ^ (p.γ - 1) =
        p.γ * (Gb * Real.exp u) ^ p.γ := by
      calc Gb * Real.exp u * p.γ * (Gb * Real.exp u) ^ (p.γ - 1)
          = p.γ * ((Gb * Real.exp u) ^ (p.γ - 1) * (Gb * Real.exp u)) := by ring
        _ = p.γ * (Gb * Real.exp u) ^ p.γ := by rw [hmul]
    rwa [heq] at h2
  have hden_pos : 0 < p.α ^ p.γ + (Gb * Real.exp u) ^ p.γ := by
    have := Real.rpow_pos_of_pos hp.hα p.γ
    have := Real.rpow_pos_of_pos hGe p.γ
    linarith
  have h3 : HasDerivAt (fun s => p.α ^ p.γ + (Gb * Real.exp s) ^ p.γ)
      (p.γ * (Gb * Real.exp u) ^ p.γ) u := by
    have h3' := (hasDerivAt_const u (p.α ^ p.γ)).add h2'
    rwa [zero_add] at h3'
  have h4 := h2'.div h3 (ne_of_gt hden_pos)
  have h5 := (h4.sub_const (hill p.α p.γ Gb)).const_mul p.d
  have heq5 : p.d * ((p.γ * (Gb * Real.exp u) ^ p.γ * (p.α ^ p.γ + (Gb * Real.exp u) ^ p.γ) -
      (Gb * Real.exp u) ^ p.γ * (p.γ * (Gb * Real.exp u) ^ p.γ)) /
      (p.α ^ p.γ + (Gb * Real.exp u) ^ p.γ) ^ 2) = sdmPsi' p Gb u := by
    unfold sdmPsi'; field_simp; ring
  rw [heq5] at h5
  exact h5.congr_of_eventuallyEq (Filter.Eventually.of_forall fun s => by
    unfold sdmPsi
    rw [hill_eq_of_nonneg (le_of_lt (mul_pos hGb (Real.exp_pos s)))]
    rfl)

private lemma sdmPsi'_pos {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) (u : ℝ) :
    0 < sdmPsi' p Gb u := by
  unfold sdmPsi'
  have hGe : 0 < Gb * Real.exp u := mul_pos hGb (Real.exp_pos u)
  have ha : 0 < p.α ^ p.γ := Real.rpow_pos_of_pos hp.hα p.γ
  have hg : 0 < (Gb * Real.exp u) ^ p.γ := Real.rpow_pos_of_pos hGe p.γ
  have := hp.hd; have := hp.hγ
  positivity

private lemma sdmPsi'_le {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) (u : ℝ) :
    sdmPsi' p Gb u ≤ sdmLψ p := by
  unfold sdmPsi' sdmLψ
  have hGe : 0 < Gb * Real.exp u := mul_pos hGb (Real.exp_pos u)
  have ha : 0 < p.α ^ p.γ := Real.rpow_pos_of_pos hp.hα p.γ
  have hg : 0 < (Gb * Real.exp u) ^ p.γ := Real.rpow_pos_of_pos hGe p.γ
  have hden : 0 < (p.α ^ p.γ + (Gb * Real.exp u) ^ p.γ) ^ 2 := by positivity
  rw [div_le_div_iff₀ hden (by norm_num)]
  have hsq : 4 * (p.α ^ p.γ * (Gb * Real.exp u) ^ p.γ) ≤
      (p.α ^ p.γ + (Gb * Real.exp u) ^ p.γ) ^ 2 := by
    nlinarith [sq_nonneg (p.α ^ p.γ - (Gb * Real.exp u) ^ p.γ)]
  have hdg : 0 < p.d * p.γ := mul_pos hp.hd (by linarith [hp.hγ])
  nlinarith

private lemma sdmPsi_cont {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) :
    Continuous (sdmPsi p Gb) :=
  continuous_iff_continuousAt.mpr (fun u => (sdmPsi_hasDerivAt hp hGb u).continuousAt)

private lemma sdmPhi_cont (p : Params) (Gb : ℝ) : Continuous (sdmPhi p Gb) := by
  unfold sdmPhi; fun_prop

private lemma sdmPsi'_cont {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) :
    Continuous (sdmPsi' p Gb) := by
  unfold sdmPsi'
  refine Continuous.div ?_ ?_ ?_
  · refine continuous_const.mul ?_
    exact Continuous.rpow_const (continuous_const.mul Real.continuous_exp)
      (fun u => Or.inl (ne_of_gt (mul_pos hGb (Real.exp_pos u))))
  · refine (continuous_const.add ?_).pow 2
    exact Continuous.rpow_const (continuous_const.mul Real.continuous_exp)
      (fun u => Or.inl (ne_of_gt (mul_pos hGb (Real.exp_pos u))))
  · intro u
    have hGe : 0 < Gb * Real.exp u := mul_pos hGb (Real.exp_pos u)
    have := Real.rpow_pos_of_pos hp.hα p.γ
    have := Real.rpow_pos_of_pos hGe p.γ
    positivity

private lemma sdmPsi_strictMono {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) :
    StrictMono (sdmPsi p Gb) :=
  strictMono_of_deriv_pos (fun u => by rw [(sdmPsi_hasDerivAt hp hGb u).deriv]; exact sdmPsi'_pos hp hGb u)

private lemma sdmPhi_strictMono {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) :
    StrictMono (sdmPhi p Gb) := by
  intro u v huv
  unfold sdmPhi
  have h1 : Real.exp (-v) < Real.exp (-u) := Real.exp_lt_exp.mpr (neg_lt_neg huv)
  have h2 : 0 < p.b / Gb := div_pos hp.hb hGb
  nlinarith

private lemma sdmPsi_zero (p : Params) (Gb : ℝ) : sdmPsi p Gb 0 = 0 := by
  unfold sdmPsi; simp

private lemma sdmPhi_zero (p : Params) (Gb : ℝ) : sdmPhi p Gb 0 = 0 := by
  unfold sdmPhi; simp

private lemma sdmPsiPhi_nonneg {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) (u : ℝ) :
    0 ≤ sdmPsi p Gb u * sdmPhi p Gb u := by
  rcases le_total 0 u with h | h
  · have h1 : 0 ≤ sdmPsi p Gb u := by rw [← sdmPsi_zero p Gb]; exact (sdmPsi_strictMono hp hGb).monotone h
    have h2 : 0 ≤ sdmPhi p Gb u := by rw [← sdmPhi_zero p Gb]; exact (sdmPhi_strictMono hp hGb).monotone h
    exact mul_nonneg h1 h2
  · have h1 : sdmPsi p Gb u ≤ 0 := by rw [← sdmPsi_zero p Gb]; exact (sdmPsi_strictMono hp hGb).monotone h
    have h2 : sdmPhi p Gb u ≤ 0 := by rw [← sdmPhi_zero p Gb]; exact (sdmPhi_strictMono hp hGb).monotone h
    exact mul_nonneg_of_nonpos_of_nonpos h1 h2

private lemma sdmPsi'Phi_sq_le {p : Params} (hp : GoodParams p) {Gb : ℝ}
    (hGb_lo : p.α / 2 < Gb) (hGb_hi : Gb < p.α) (u : ℝ) :
    (sdmPsi' p Gb u * sdmPhi p Gb u) ^ 2 ≤ sdmLψ p * sdmCφ p * (sdmPsi p Gb u * sdmPhi p Gb u) := by
  have hGb_pos : 0 < Gb := by linarith [hp.hα]
  let G := Gb * Real.exp u
  have hG : 0 < G := mul_pos hGb_pos (Real.exp_pos u)
  have ha : 0 < p.α ^ p.γ := Real.rpow_pos_of_pos hp.hα p.γ
  have hGγ : 0 < G ^ p.γ := Real.rpow_pos_of_pos hG p.γ
  have hGbγ : 0 < Gb ^ p.γ := Real.rpow_pos_of_pos hGb_pos p.γ
  have hφ_eq : |sdmPhi p Gb u| = (p.b / Gb) * |G - Gb| / G := by
    unfold sdmPhi
    have h1 : 1 - Real.exp (-u) = (G - Gb) / G := by
      dsimp [G]; rw [Real.exp_neg]
      have hGb0 : Gb ≠ 0 := ne_of_gt hGb_pos
      have hexp0 : Real.exp u ≠ 0 := ne_of_gt (Real.exp_pos u)
      field_simp
    rw [h1, abs_mul, abs_div, abs_div, abs_of_pos hp.hb, abs_of_pos hGb_pos, abs_of_pos hG]
    ring
  have hψ_eq : |sdmPsi p Gb u| = p.d * p.α ^ p.γ * |G ^ p.γ - Gb ^ p.γ| /
      ((p.α ^ p.γ + G ^ p.γ) * (p.α ^ p.γ + Gb ^ p.γ)) := by
    unfold sdmPsi
    rw [hill_eq_of_nonneg (le_of_lt hG), hill_eq_of_nonneg (le_of_lt hGb_pos)]
    have h1 : G ^ p.γ / (p.α ^ p.γ + G ^ p.γ) - Gb ^ p.γ / (p.α ^ p.γ + Gb ^ p.γ) =
        p.α ^ p.γ * (G ^ p.γ - Gb ^ p.γ) /
          ((p.α ^ p.γ + G ^ p.γ) * (p.α ^ p.γ + Gb ^ p.γ)) := by
      have hd1 : p.α ^ p.γ + G ^ p.γ ≠ 0 := by linarith
      have hd2 : p.α ^ p.γ + Gb ^ p.γ ≠ 0 := by linarith
      field_simp; ring
    change |p.d * (G ^ p.γ / (p.α ^ p.γ + G ^ p.γ) - Gb ^ p.γ / (p.α ^ p.γ + Gb ^ p.γ))| = _
    rw [h1, abs_mul, abs_div, abs_mul, abs_of_pos hp.hd, abs_of_pos ha,
      abs_of_pos (mul_pos (by linarith : 0 < p.α ^ p.γ + G ^ p.γ) (by linarith : 0 < p.α ^ p.γ + Gb ^ p.γ))]
    ring
  have hG_div : G ^ p.γ / G = G ^ (p.γ - 1) := by
    rw [Real.rpow_sub hG, Real.rpow_one]
  have hrat : G ^ (p.γ - 1) * |G - Gb| ≤ |G ^ p.γ - Gb ^ p.γ| :=
    rpow_ratio_le hG hGb_pos (by linarith [hp.hγ])
  have hGb_le : p.b / Gb ≤ 2 * p.b / p.α := by
    rw [div_le_div_iff₀ hGb_pos hp.hα]
    nlinarith [hp.hb]
  have hpow_le : Gb ^ p.γ ≤ p.α ^ p.γ :=
    Real.rpow_le_rpow (le_of_lt hGb_pos) (le_of_lt hGb_hi) (by linarith [hp.hγ])
  have hden_ratio : (p.α ^ p.γ + Gb ^ p.γ) / (p.α ^ p.γ + G ^ p.γ) ≤ 2 := by
    rw [div_le_iff₀ (by linarith)]
    linarith
  have hbound : sdmPsi' p Gb u * |sdmPhi p Gb u| ≤ sdmCφ p * |sdmPsi p Gb u| := by
    have hrew : sdmPsi' p Gb u * |sdmPhi p Gb u| =
        (p.b / Gb) * p.γ * ((p.α ^ p.γ + Gb ^ p.γ) / (p.α ^ p.γ + G ^ p.γ)) *
          (p.d * p.α ^ p.γ * (G ^ (p.γ - 1) * |G - Gb|) /
            ((p.α ^ p.γ + G ^ p.γ) * (p.α ^ p.γ + Gb ^ p.γ))) := by
      rw [hφ_eq]
      unfold sdmPsi'
      change p.d * p.γ * p.α ^ p.γ * G ^ p.γ / (p.α ^ p.γ + G ^ p.γ) ^ 2 *
          (p.b / Gb * |G - Gb| / G) = _
      rw [← hG_div]
      have hd1 : p.α ^ p.γ + G ^ p.γ ≠ 0 := by linarith
      have hd2 : p.α ^ p.γ + Gb ^ p.γ ≠ 0 := by linarith
      have hG0 : G ≠ 0 := ne_of_gt hG
      have hGb0 : Gb ≠ 0 := ne_of_gt hGb_pos
      field_simp
    rw [hrew, hψ_eq]
    have hden_nn : 0 ≤ (p.α ^ p.γ + G ^ p.γ) * (p.α ^ p.γ + Gb ^ p.γ) := by positivity
    have hstep1 : p.d * p.α ^ p.γ * (G ^ (p.γ - 1) * |G - Gb|) /
        ((p.α ^ p.γ + G ^ p.γ) * (p.α ^ p.γ + Gb ^ p.γ)) ≤
        p.d * p.α ^ p.γ * |G ^ p.γ - Gb ^ p.γ| /
          ((p.α ^ p.γ + G ^ p.γ) * (p.α ^ p.γ + Gb ^ p.γ)) := by
      apply div_le_div_of_nonneg_right _ hden_nn
      exact mul_le_mul_of_nonneg_left hrat (mul_nonneg (le_of_lt hp.hd) (le_of_lt ha))
    have hstep2 : (p.b / Gb) * p.γ * ((p.α ^ p.γ + Gb ^ p.γ) / (p.α ^ p.γ + G ^ p.γ)) ≤ sdmCφ p := by
      unfold sdmCφ
      have hγp : 0 < p.γ := by linarith [hp.hγ]
      have h1 : (p.b / Gb) * p.γ ≤ (2 * p.b / p.α) * p.γ :=
        mul_le_mul_of_nonneg_right hGb_le (le_of_lt hγp)
      have h2 : 0 ≤ (p.α ^ p.γ + Gb ^ p.γ) / (p.α ^ p.γ + G ^ p.γ) := by positivity
      have h3 : 0 ≤ (2 * p.b / p.α) * p.γ := by have := hp.hb; have := hp.hα; positivity
      nlinarith
    have hnonneg2 : 0 ≤ (p.b / Gb) * p.γ * ((p.α ^ p.γ + Gb ^ p.γ) / (p.α ^ p.γ + G ^ p.γ)) := by
      have := hp.hb; have := hp.hγ; positivity
    have hrhs_nn : 0 ≤ p.d * p.α ^ p.γ * |G ^ p.γ - Gb ^ p.γ| /
        ((p.α ^ p.γ + G ^ p.γ) * (p.α ^ p.γ + Gb ^ p.γ)) :=
      div_nonneg (mul_nonneg (mul_nonneg (le_of_lt hp.hd) (le_of_lt ha)) (abs_nonneg _)) hden_nn
    exact le_trans (mul_le_mul_of_nonneg_left hstep1 hnonneg2)
      (mul_le_mul_of_nonneg_right hstep2 hrhs_nn)
  have h1 : (sdmPsi' p Gb u * sdmPhi p Gb u) ^ 2 =
      sdmPsi' p Gb u * (sdmPsi' p Gb u * |sdmPhi p Gb u|) * |sdmPhi p Gb u| := by
    have hsq : |sdmPhi p Gb u| * |sdmPhi p Gb u| = (sdmPhi p Gb u) ^ 2 := by
      rw [← abs_mul, ← sq, abs_sq]
    calc (sdmPsi' p Gb u * sdmPhi p Gb u) ^ 2 =
          sdmPsi' p Gb u * sdmPsi' p Gb u * (sdmPhi p Gb u) ^ 2 := by ring
      _ = sdmPsi' p Gb u * sdmPsi' p Gb u * (|sdmPhi p Gb u| * |sdmPhi p Gb u|) := by rw [hsq]
      _ = sdmPsi' p Gb u * (sdmPsi' p Gb u * |sdmPhi p Gb u|) * |sdmPhi p Gb u| := by ring
  have habs : |sdmPsi p Gb u| * |sdmPhi p Gb u| = sdmPsi p Gb u * sdmPhi p Gb u := by
    rw [← abs_mul, abs_of_nonneg (sdmPsiPhi_nonneg hp hGb_pos u)]
  rw [h1, ← habs]
  have hL : 0 < sdmLψ p := (sdm_consts_pos hp).1
  have h2 : sdmPsi' p Gb u * (sdmPsi' p Gb u * |sdmPhi p Gb u|) ≤ sdmLψ p * (sdmCφ p * |sdmPsi p Gb u|) :=
    mul_le_mul (sdmPsi'_le hp hGb_pos u) hbound (by have := sdmPsi'_pos hp hGb_pos u; positivity) (le_of_lt hL)
  have h3 := mul_le_mul_of_nonneg_right h2 (abs_nonneg (sdmPhi p Gb u))
  linarith

private lemma sdmPot_hasDerivAt {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) (u : ℝ) :
    HasDerivAt (sdmPot p Gb) (sdmPsi p Gb u) u :=
  intervalIntegral.integral_hasDerivAt_right ((sdmPsi_cont hp hGb).intervalIntegrable 0 u)
    ((sdmPsi_cont hp hGb).stronglyMeasurableAtFilter _ _) (sdmPsi_cont hp hGb).continuousAt

private lemma sdmPot_nonneg {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) (u : ℝ) :
    0 ≤ sdmPot p Gb u := by
  unfold sdmPot
  rcases le_total 0 u with h | h
  · exact intervalIntegral.integral_nonneg h (fun s hs => by
      rw [← sdmPsi_zero p Gb]; exact (sdmPsi_strictMono hp hGb).monotone hs.1)
  · rw [intervalIntegral.integral_symm]
    have hneg : 0 ≤ ∫ s in u..0, (-sdmPsi p Gb s) :=
      intervalIntegral.integral_nonneg h (fun s hs => by
        have : sdmPsi p Gb s ≤ 0 := by
          rw [← sdmPsi_zero p Gb]; exact (sdmPsi_strictMono hp hGb).monotone hs.2
        linarith)
    rw [intervalIntegral.integral_neg] at hneg
    linarith

private lemma sdmPot_lower {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb)
    {r : ℝ} (hr : 0 < r) : ∃ m > 0, ∀ u : ℝ, r ≤ |u| → m ≤ sdmPot p Gb u := by
  have hpos1 : 0 < sdmPsi p Gb (r / 2) := by
    rw [← sdmPsi_zero p Gb]; exact sdmPsi_strictMono hp hGb (by linarith)
  have hneg2 : sdmPsi p Gb (-r / 2) < 0 := by
    rw [← sdmPsi_zero p Gb]; exact sdmPsi_strictMono hp hGb (by linarith)
  let m1 := sdmPsi p Gb (r / 2) * (r / 2)
  let m2 := (-sdmPsi p Gb (-r / 2)) * (r / 2)
  have hm1 : 0 < m1 := mul_pos hpos1 (by linarith)
  have hm2 : 0 < m2 := mul_pos (by linarith) (by linarith)
  refine ⟨min m1 m2, lt_min hm1 hm2, ?_⟩
  intro u hu
  rcases le_total 0 u with h0u | hu0
  · rw [abs_of_nonneg h0u] at hu
    have hsplit : sdmPot p Gb u =
        (∫ s in (0 : ℝ)..(r / 2), sdmPsi p Gb s) + ∫ s in (r / 2)..u, sdmPsi p Gb s :=
      (intervalIntegral.integral_add_adjacent_intervals
        ((sdmPsi_cont hp hGb).intervalIntegrable _ _) ((sdmPsi_cont hp hGb).intervalIntegrable _ _)).symm
    have h1 : 0 ≤ ∫ s in (0 : ℝ)..(r / 2), sdmPsi p Gb s :=
      intervalIntegral.integral_nonneg (by linarith) (fun s hs => by
        rw [← sdmPsi_zero p Gb]; exact (sdmPsi_strictMono hp hGb).monotone hs.1)
    have h2 : sdmPsi p Gb (r / 2) * (u - r / 2) ≤ ∫ s in (r / 2)..u, sdmPsi p Gb s := by
      have hc : ∫ _ in (r / 2)..u, sdmPsi p Gb (r / 2) = sdmPsi p Gb (r / 2) * (u - r / 2) := by
        rw [intervalIntegral.integral_const, smul_eq_mul]; ring
      rw [← hc]
      exact intervalIntegral.integral_mono_on (by linarith) intervalIntegrable_const
        ((sdmPsi_cont hp hGb).intervalIntegrable _ _) (fun s hs => (sdmPsi_strictMono hp hGb).monotone hs.1)
    have h3 : m1 ≤ sdmPsi p Gb (r / 2) * (u - r / 2) := by dsimp [m1]; nlinarith
    linarith [min_le_left m1 m2]
  · rw [abs_of_nonpos hu0] at hu
    have hsym : sdmPot p Gb u = ∫ s in u..0, (-sdmPsi p Gb s) := by
      unfold sdmPot; rw [intervalIntegral.integral_neg, intervalIntegral.integral_symm]
    have hsplit : ∫ s in u..0, (-sdmPsi p Gb s) =
        (∫ s in u..(-r / 2), (-sdmPsi p Gb s)) + ∫ s in (-r / 2)..0, (-sdmPsi p Gb s) :=
      (intervalIntegral.integral_add_adjacent_intervals
        ((sdmPsi_cont hp hGb).neg.intervalIntegrable _ _) ((sdmPsi_cont hp hGb).neg.intervalIntegrable _ _)).symm
    have h1 : 0 ≤ ∫ s in (-r / 2)..0, (-sdmPsi p Gb s) :=
      intervalIntegral.integral_nonneg (by linarith) (fun s hs => by
        have : sdmPsi p Gb s ≤ 0 := by
          rw [← sdmPsi_zero p Gb]; exact (sdmPsi_strictMono hp hGb).monotone hs.2
        linarith)
    have h2 : (-sdmPsi p Gb (-r / 2)) * (-r / 2 - u) ≤ ∫ s in u..(-r / 2), (-sdmPsi p Gb s) := by
      have hc : ∫ _ in u..(-r / 2), (-sdmPsi p Gb (-r / 2)) = (-sdmPsi p Gb (-r / 2)) * (-r / 2 - u) := by
        rw [intervalIntegral.integral_const, smul_eq_mul]; ring
      rw [← hc]
      exact intervalIntegral.integral_mono_on (by linarith) intervalIntegrable_const
        ((sdmPsi_cont hp hGb).neg.intervalIntegrable _ _) (fun s hs => by
          have := (sdmPsi_strictMono hp hGb).monotone hs.2; linarith)
    have h3 : m2 ≤ (-sdmPsi p Gb (-r / 2)) * (-r / 2 - u) := by dsimp [m2]; nlinarith
    linarith [min_le_right m1 m2]

private lemma sdmPot_coercive {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb)
    {B : ℝ} (hB : 0 ≤ B) : ∃ M > 0, ∀ u : ℝ, sdmPot p Gb u ≤ B → |u| ≤ M := by
  have hpos1 : 0 < sdmPsi p Gb 1 := by
    rw [← sdmPsi_zero p Gb]; exact sdmPsi_strictMono hp hGb (by norm_num)
  have hneg2 : sdmPsi p Gb (-1) < 0 := by
    rw [← sdmPsi_zero p Gb]; exact sdmPsi_strictMono hp hGb (by norm_num)
  have hpos2 : 0 < -sdmPsi p Gb (-1) := by linarith
  let M := max (1 + B / sdmPsi p Gb 1) (1 + B / (-sdmPsi p Gb (-1))) + 1
  have hM_ge1 : 1 + B / sdmPsi p Gb 1 ≤ M := by
    dsimp [M]; linarith [le_max_left (1 + B / sdmPsi p Gb 1) (1 + B / (-sdmPsi p Gb (-1)))]
  have hM_ge2 : 1 + B / (-sdmPsi p Gb (-1)) ≤ M := by
    dsimp [M]; linarith [le_max_right (1 + B / sdmPsi p Gb 1) (1 + B / (-sdmPsi p Gb (-1)))]
  refine ⟨M, by linarith [div_nonneg hB (le_of_lt hpos1)], ?_⟩
  intro u hu
  rcases le_total 0 u with h0u | hu0
  · rw [abs_of_nonneg h0u]
    rcases le_or_gt u 1 with hle | hgt
    · linarith [div_nonneg hB (le_of_lt hpos1)]
    · have hsplit : sdmPot p Gb u =
          (∫ s in (0 : ℝ)..1, sdmPsi p Gb s) + ∫ s in (1 : ℝ)..u, sdmPsi p Gb s :=
        (intervalIntegral.integral_add_adjacent_intervals
          ((sdmPsi_cont hp hGb).intervalIntegrable _ _) ((sdmPsi_cont hp hGb).intervalIntegrable _ _)).symm
      have h1 : 0 ≤ ∫ s in (0 : ℝ)..1, sdmPsi p Gb s :=
        intervalIntegral.integral_nonneg (by norm_num) (fun s hs => by
          rw [← sdmPsi_zero p Gb]; exact (sdmPsi_strictMono hp hGb).monotone hs.1)
      have h2 : sdmPsi p Gb 1 * (u - 1) ≤ ∫ s in (1 : ℝ)..u, sdmPsi p Gb s := by
        have hc : ∫ _ in (1 : ℝ)..u, sdmPsi p Gb 1 = sdmPsi p Gb 1 * (u - 1) := by
          rw [intervalIntegral.integral_const, smul_eq_mul]; ring
        rw [← hc]
        exact intervalIntegral.integral_mono_on (le_of_lt hgt) intervalIntegrable_const
          ((sdmPsi_cont hp hGb).intervalIntegrable _ _) (fun s hs => (sdmPsi_strictMono hp hGb).monotone hs.1)
      have h3 : u - 1 ≤ B / sdmPsi p Gb 1 := (le_div_iff₀ hpos1).mpr (by linarith)
      linarith
  · rw [abs_of_nonpos hu0]
    rcases le_or_gt (-u) 1 with hle | hgt
    · linarith [div_nonneg hB (le_of_lt hpos2)]
    · have hsym : sdmPot p Gb u = ∫ s in u..0, (-sdmPsi p Gb s) := by
        unfold sdmPot; rw [intervalIntegral.integral_neg, intervalIntegral.integral_symm]
      have hsplit : ∫ s in u..0, (-sdmPsi p Gb s) =
          (∫ s in u..(-1), (-sdmPsi p Gb s)) + ∫ s in (-1 : ℝ)..0, (-sdmPsi p Gb s) :=
        (intervalIntegral.integral_add_adjacent_intervals
          ((sdmPsi_cont hp hGb).neg.intervalIntegrable _ _) ((sdmPsi_cont hp hGb).neg.intervalIntegrable _ _)).symm
      have h1 : 0 ≤ ∫ s in (-1 : ℝ)..0, (-sdmPsi p Gb s) :=
        intervalIntegral.integral_nonneg (by norm_num) (fun s hs => by
          have : sdmPsi p Gb s ≤ 0 := by
            rw [← sdmPsi_zero p Gb]; exact (sdmPsi_strictMono hp hGb).monotone hs.2
          linarith)
      have h2 : (-sdmPsi p Gb (-1)) * (-1 - u) ≤ ∫ s in u..(-1), (-sdmPsi p Gb s) := by
        have hc : ∫ _ in u..(-1), (-sdmPsi p Gb (-1)) = (-sdmPsi p Gb (-1)) * (-1 - u) := by
          rw [intervalIntegral.integral_const, smul_eq_mul]; ring
        rw [← hc]
        exact intervalIntegral.integral_mono_on (by linarith) intervalIntegrable_const
          ((sdmPsi_cont hp hGb).neg.intervalIntegrable _ _) (fun s hs => by
            have := (sdmPsi_strictMono hp hGb).monotone hs.2; linarith)
      have h3 : -1 - u ≤ B / (-sdmPsi p Gb (-1)) := (le_div_iff₀ hpos2).mpr (by linarith)
      linarith

private lemma sdmPsi_lip {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) (u : ℝ) :
    |sdmPsi p Gb u| ≤ sdmLψ p * |u| := by
  have hmvt : ∃ ξ : ℝ, sdmPsi p Gb u = sdmPsi' p Gb ξ * u := by
    rcases lt_trichotomy 0 u with hlt | rfl | hgt
    · obtain ⟨ξ, _, heq⟩ := exists_hasDerivAt_eq_slope (sdmPsi p Gb) (sdmPsi' p Gb) hlt
        (sdmPsi_cont hp hGb).continuousOn (fun s _ => sdmPsi_hasDerivAt hp hGb s)
      rw [sdmPsi_zero, sub_zero, sub_zero, eq_div_iff (ne_of_gt hlt)] at heq
      exact ⟨ξ, by linarith⟩
    · exact ⟨0, by simp [sdmPsi_zero]⟩
    · obtain ⟨ξ, _, heq⟩ := exists_hasDerivAt_eq_slope (sdmPsi p Gb) (sdmPsi' p Gb) hgt
        (sdmPsi_cont hp hGb).continuousOn (fun s _ => sdmPsi_hasDerivAt hp hGb s)
      rw [sdmPsi_zero, zero_sub, zero_sub, eq_div_iff (ne_of_gt (neg_pos.mpr hgt))] at heq
      exact ⟨ξ, by linarith⟩
  obtain ⟨ξ, heq⟩ := hmvt
  rw [heq, abs_mul, abs_of_pos (sdmPsi'_pos hp hGb ξ)]
  exact mul_le_mul_of_nonneg_right (sdmPsi'_le hp hGb ξ) (abs_nonneg u)

private lemma sdmPot_le_sq {p : Params} (hp : GoodParams p) {Gb : ℝ} (hGb : 0 < Gb) (u : ℝ) :
    sdmPot p Gb u ≤ (sdmLψ p / 2) * u ^ 2 := by
  unfold sdmPot
  rcases le_total 0 u with h | h
  · have hc : ∫ s in (0 : ℝ)..u, sdmLψ p * s = (sdmLψ p / 2) * u ^ 2 := by
      rw [intervalIntegral.integral_const_mul, integral_id_eq]; ring
    rw [← hc]
    exact intervalIntegral.integral_mono_on h ((sdmPsi_cont hp hGb).intervalIntegrable _ _)
      ((continuous_const.mul continuous_id).intervalIntegrable _ _) (fun s hs => by
        have := sdmPsi_lip hp hGb s; rw [abs_of_nonneg hs.1] at this; linarith [le_abs_self (sdmPsi p Gb s)])
  · have hsym : ∫ s in (0 : ℝ)..u, sdmPsi p Gb s = ∫ s in u..0, (-sdmPsi p Gb s) := by
      rw [intervalIntegral.integral_neg, intervalIntegral.integral_symm]
    have hc : ∫ s in u..0, sdmLψ p * (-s) = (sdmLψ p / 2) * u ^ 2 := by
      rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_neg, integral_id_eq]; ring
    rw [hsym, ← hc]
    exact intervalIntegral.integral_mono_on h ((sdmPsi_cont hp hGb).neg.intervalIntegrable _ _)
      ((continuous_const.mul continuous_neg).intervalIntegrable _ _) (fun s hs => by
        have := sdmPsi_lip hp hGb s; rw [abs_of_nonpos hs.2] at this; linarith [neg_le_abs (sdmPsi p Gb s)])

private noncomputable def sdmH (p : Params) (Gb Ib : ℝ) (G I : ℝ → ℝ) (s : ℝ) : ℝ :=
  (p.a * sdmLψ p / 2) * (I s - Ib) ^ 2 +
    (1 / (2 * sdmEtaK p)) * (sdmPsi' p Gb (Real.log (G s / Gb)) * sdmPhi p Gb (Real.log (G s / Gb))) ^ 2

private noncomputable def sdmV (p : Params) (Gb Ib : ℝ) (G I : ℝ → ℝ) (t : ℝ) : ℝ :=
  (1 / p.a) * sdmPot p Gb (Real.log (G t / Gb)) + (1 / 2) * (I t - Ib) ^ 2 +
    ∫ s in (t - p.τ)..t, (s - (t - p.τ)) * sdmH p Gb Ib G I s

private noncomputable def sdmD (p : Params) (Gb Ib : ℝ) (G I : ℝ → ℝ) (t : ℝ) : ℝ :=
  sdmC1 p * (sdmPsi p Gb (Real.log (G t / Gb)) * sdmPhi p Gb (Real.log (G t / Gb))) +
    sdmC2 p * (I t - Ib) ^ 2

private lemma xy_ode {p : Params} (hp : GoodParams p) {Gb Ib : ℝ} (hEq : IsEquilibrium p (Gb, Ib))
    {G I : ℝ → ℝ} (hsol : IsForwardSolution p G I) :
    ∀ t ≥ 0,
      HasDerivWithinAt (fun s => Real.log (G s / Gb))
        (-sdmPhi p Gb (Real.log (G t / Gb)) - p.a * (I t - Ib)) (Set.Ici 0) t ∧
      HasDerivWithinAt (fun s => I s - Ib)
        (sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) - p.c * (I t - Ib)) (Set.Ici 0) t := by
  obtain ⟨hGpos, _⟩ := forward_pos hp hsol
  obtain ⟨_, _, _, hode⟩ := hsol
  have hGb_pos : 0 < Gb := hEq.1
  have hbGb : p.b / Gb = p.e + p.a * Ib := by
    have hGb0 : Gb ≠ 0 := ne_of_gt hGb_pos
    field_simp; linarith [hEq.2.2.1]
  intro t ht
  have hGt : 0 < G t := hGpos t (by linarith [hp.hτ])
  have hGtm : 0 < G (t - p.τ) := hGpos (t - p.τ) (by linarith)
  constructor
  · have h1 : HasDerivWithinAt (fun s => Real.log (G s / Gb))
        (((p.b - p.e * G t - p.a * G t * I t) / Gb) / (G t / Gb)) (Set.Ici 0) t :=
      ((hode t ht).1.div_const Gb).log (ne_of_gt (div_pos hGt hGb_pos))
    have heq : ((p.b - p.e * G t - p.a * G t * I t) / Gb) / (G t / Gb) =
        -sdmPhi p Gb (Real.log (G t / Gb)) - p.a * (I t - Ib) := by
      unfold sdmPhi
      rw [Real.exp_neg, Real.exp_log (div_pos hGt hGb_pos)]
      have hGt0 : G t ≠ 0 := ne_of_gt hGt
      have hGb0 : Gb ≠ 0 := ne_of_gt hGb_pos
      have hEqG : p.b - p.e * Gb - p.a * Gb * Ib = 0 := hEq.2.2.1
      field_simp
      nlinarith
    rwa [heq] at h1
  · have h1 : HasDerivWithinAt (fun s => I s - Ib)
        (p.d * hill p.α p.γ (G (t - p.τ)) - p.c * I t) (Set.Ici 0) t :=
      (hode t ht).2.sub_const Ib
    have heq : p.d * hill p.α p.γ (G (t - p.τ)) - p.c * I t =
        sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) - p.c * (I t - Ib) := by
      unfold sdmPsi
      have hexp : Gb * Real.exp (Real.log (G (t - p.τ) / Gb)) = G (t - p.τ) := by
        rw [Real.exp_log (div_pos hGtm hGb_pos)]
        field_simp [ne_of_gt hGb_pos]
      rw [hexp]
      linarith [hEq.2.2.2]
    rwa [heq] at h1

private lemma continuousOn_primitive_Ici {f : ℝ → ℝ} {a : ℝ}
    (hf : ContinuousOn f (Set.Ici a)) :
    ContinuousOn (fun u => ∫ s in a..u, f s) (Set.Ici a) := by
  intro u hu
  have hint : IntervalIntegrable f MeasureTheory.volume a (u + 1) :=
    (hf.mono (fun s hs => by
      rw [Set.uIcc_of_le (by linarith [Set.mem_Ici.mp hu])] at hs
      exact Set.mem_Ici.mpr hs.1)).intervalIntegrable
  have hsub : ContinuousOn (fun v => ∫ s in a..v, f s) (Set.Icc a (u + 1)) := by
    have h1 := intervalIntegral.continuousOn_primitive_interval' hint
      (by rw [Set.uIcc_of_le (by linarith [Set.mem_Ici.mp hu])]; exact ⟨le_rfl, by linarith [Set.mem_Ici.mp hu]⟩)
    rwa [Set.uIcc_of_le (by linarith [Set.mem_Ici.mp hu])] at h1
  have hmem : Set.Icc a (u + 1) ∈ 𝓝[Set.Ici a] u := by
    rw [mem_nhdsWithin_iff_exists_mem_nhds_inter]
    refine ⟨Set.Iio (u + 1), Iio_mem_nhds (by linarith), ?_⟩
    intro s hs
    exact ⟨hs.2, le_of_lt hs.1⟩
  exact (hsub u ⟨hu, by linarith⟩).mono_of_mem_nhdsWithin hmem

private lemma lyap_decrease {p : Params} (hp : GoodParams p) {Gb Ib : ℝ}
    (hEq : IsEquilibrium p (Gb, Ib)) (hGb_lo : p.α / 2 < Gb) (hGb_hi : Gb < p.α)
    {G I : ℝ → ℝ} (hsol : IsForwardSolution p G I) :
    (∀ t ≥ p.τ, 0 ≤ sdmV p Gb Ib G I t ∧ sdmV p Gb Ib G I t ≤ sdmV p Gb Ib G I p.τ) ∧
    (∀ T ≥ p.τ, ∫ t in p.τ..T, sdmD p Gb Ib G I t ≤ sdmV p Gb Ib G I p.τ) := by
  have hGb_pos : 0 < Gb := hEq.1
  obtain ⟨hLψ_pos, _, hηK_pos, hc1_pos, hc2_pos⟩ := sdm_consts_pos hp
  have hxy := xy_ode hp hEq hsol
  let x : ℝ → ℝ := fun t => Real.log (G t / Gb)
  let y : ℝ → ℝ := fun t => I t - Ib
  let h : ℝ → ℝ := sdmH p Gb Ib G I
  let V : ℝ → ℝ := sdmV p Gb Ib G I
  let D : ℝ → ℝ := sdmD p Gb Ib G I
  have hx_cont : ContinuousOn x (Set.Ici 0) := fun t ht => (hxy t ht).1.continuousWithinAt
  have hy_cont : ContinuousOn y (Set.Ici 0) := fun t ht => (hxy t ht).2.continuousWithinAt
  have hh_cont : ContinuousOn h (Set.Ici 0) := by
    dsimp [h]; unfold sdmH
    refine (continuousOn_const.mul (hy_cont.pow 2)).add ?_
    refine continuousOn_const.mul ((((sdmPsi'_cont hp hGb_pos).comp_continuousOn hx_cont).mul
      ((sdmPhi_cont p Gb).comp_continuousOn hx_cont)).pow 2)
  have hh_nonneg : ∀ s, 0 ≤ h s := fun s => by
    dsimp [h]; unfold sdmH; have := hp.ha; positivity
  have hD_cont : ContinuousOn D (Set.Ici 0) := by
    dsimp [D]; unfold sdmD
    exact (continuousOn_const.mul (((sdmPsi_cont hp hGb_pos).comp_continuousOn hx_cont).mul
      ((sdmPhi_cont p Gb).comp_continuousOn hx_cont))).add (continuousOn_const.mul (hy_cont.pow 2))
  have hsh_int : ∀ a b, 0 ≤ a → 0 ≤ b →
      IntervalIntegrable (fun s => s * h s) MeasureTheory.volume a b := by
    intro a b ha hb
    exact ((continuousOn_id.mul hh_cont).mono (fun s hs => by
      rcases le_total a b with hab | hab
      · rw [Set.uIcc_of_le hab] at hs; exact Set.mem_Ici.mpr (le_trans ha hs.1)
      · rw [Set.uIcc_of_ge hab] at hs; exact Set.mem_Ici.mpr (le_trans hb hs.1))).intervalIntegrable
  have hh_int : ∀ a b, 0 ≤ a → 0 ≤ b →
      IntervalIntegrable h MeasureTheory.volume a b := by
    intro a b ha hb
    exact (hh_cont.mono (fun s hs => by
      rcases le_total a b with hab | hab
      · rw [Set.uIcc_of_le hab] at hs; exact Set.mem_Ici.mpr (le_trans ha hs.1)
      · rw [Set.uIcc_of_ge hab] at hs; exact Set.mem_Ici.mpr (le_trans hb hs.1))).intervalIntegrable
  have hV_eq0 : ∀ t ≥ p.τ,
      V t = (1 / p.a) * sdmPot p Gb (x t) + (1 / 2) * (y t) ^ 2 +
        (((∫ s in (0 : ℝ)..t, s * h s) - ∫ s in (0 : ℝ)..(t - p.τ), s * h s) -
          (t - p.τ) * ((∫ s in (0 : ℝ)..t, h s) - ∫ s in (0 : ℝ)..(t - p.τ), h s)) := by
    intro t ht
    have ht0 : 0 ≤ t := le_trans (le_of_lt hp.hτ) ht
    have htm0 : 0 ≤ t - p.τ := sub_nonneg.mpr ht
    have heq : (fun s => (s - (t - p.τ)) * h s) = fun s => s * h s - (t - p.τ) * h s := by
      ext s; ring
    have hsplit : ∫ s in (t - p.τ)..t, (s - (t - p.τ)) * h s =
        (∫ s in (t - p.τ)..t, s * h s) - (t - p.τ) * ∫ s in (t - p.τ)..t, h s := by
      rw [heq, intervalIntegral.integral_sub (hsh_int _ _ htm0 ht0)
        ((hh_int _ _ htm0 ht0).const_mul _), intervalIntegral.integral_const_mul]
    have h1 := intervalIntegral.integral_add_adjacent_intervals
      (hsh_int 0 (t - p.τ) le_rfl htm0) (hsh_int (t - p.τ) t htm0 ht0)
    have h2 := intervalIntegral.integral_add_adjacent_intervals
      (hh_int 0 (t - p.τ) le_rfl htm0) (hh_int (t - p.τ) t htm0 ht0)
    dsimp [V]; unfold sdmV
    change (1 / p.a) * sdmPot p Gb (x t) + (1 / 2) * (y t) ^ 2 +
      ∫ s in (t - p.τ)..t, (s - (t - p.τ)) * h s = _
    have h2' := congrArg (fun u => (t - p.τ) * u) h2
    rw [hsplit]; linarith
  have hV_cont : ContinuousOn V (Set.Ici p.τ) := by
    refine ContinuousOn.congr ?_ (fun t ht => hV_eq0 t ht)
    have hPot_cont : Continuous (sdmPot p Gb) :=
      continuous_iff_continuousAt.mpr (fun u => (sdmPot_hasDerivAt hp hGb_pos u).continuousAt)
    have hint_sh_cont : ContinuousOn (fun u => ∫ s in (0 : ℝ)..u, s * h s) (Set.Ici 0) :=
      continuousOn_primitive_Ici (continuousOn_id.mul hh_cont)
    have hint_h_cont : ContinuousOn (fun u => ∫ s in (0 : ℝ)..u, h s) (Set.Ici 0) :=
      continuousOn_primitive_Ici hh_cont
    have hsub_maps : Set.MapsTo (fun t : ℝ => t - p.τ) (Set.Ici p.τ) (Set.Ici 0) :=
      fun t ht => Set.mem_Ici.mpr (sub_nonneg.mpr ht)
    have hid_maps : Set.MapsTo (fun t : ℝ => t) (Set.Ici p.τ) (Set.Ici 0) :=
      fun t ht => Set.mem_Ici.mpr (le_trans (le_of_lt hp.hτ) ht)
    refine ((continuousOn_const.mul (hPot_cont.comp_continuousOn (hx_cont.mono hid_maps))).add
      (continuousOn_const.mul ((hy_cont.mono hid_maps).pow 2))).add ?_
    refine ((hint_sh_cont.mono hid_maps).sub
      (hint_sh_cont.comp (continuousOn_id.sub continuousOn_const) hsub_maps)).sub ?_
    exact (continuousOn_id.sub continuousOn_const).mul
      ((hint_h_cont.mono hid_maps).sub
        (hint_h_cont.comp (continuousOn_id.sub continuousOn_const) hsub_maps))
  have hV_deriv_le : ∀ t > p.τ, ∃ v', HasDerivAt V v' t ∧ v' ≤ -D t := by
    intro t ht
    have ht0 : 0 < t := lt_trans hp.hτ ht
    have htm0 : 0 < t - p.τ := sub_pos.mpr ht
    have hxd : HasDerivAt x (-sdmPhi p Gb (x t) - p.a * y t) t :=
      (hxy t (le_of_lt ht0)).1.hasDerivAt (Ici_mem_nhds ht0)
    have hyd : HasDerivAt y (sdmPsi p Gb (x (t - p.τ)) - p.c * y t) t :=
      (hxy t (le_of_lt ht0)).2.hasDerivAt (Ici_mem_nhds ht0)
    have hΦd : HasDerivAt (fun s => (1 / p.a) * sdmPot p Gb (x s))
        ((1 / p.a) * sdmPsi p Gb (x t) * (-sdmPhi p Gb (x t) - p.a * y t)) t := by
      have h1 := ((sdmPot_hasDerivAt hp hGb_pos (x t)).comp t hxd).const_mul (1 / p.a)
      have heq : (1 / p.a) * (sdmPsi p Gb (x t) * (-sdmPhi p Gb (x t) - p.a * y t)) =
          (1 / p.a) * sdmPsi p Gb (x t) * (-sdmPhi p Gb (x t) - p.a * y t) := by ring
      rwa [heq] at h1
    have hy2d : HasDerivAt (fun s => (1 / 2) * (y s) ^ 2)
        (y t * (sdmPsi p Gb (x (t - p.τ)) - p.c * y t)) t := by
      have h1 : HasDerivAt (fun s => (1 / 2) * (y s) ^ 2)
          ((1 / 2) * (↑(2 : ℕ) * (y t) ^ (2 - 1) * (sdmPsi p Gb (x (t - p.τ)) - p.c * y t))) t :=
        (hyd.pow 2).const_mul (1 / 2)
      have heq : (1 / 2) * (↑(2 : ℕ) * (y t) ^ (2 - 1) * (sdmPsi p Gb (x (t - p.τ)) - p.c * y t)) =
          y t * (sdmPsi p Gb (x (t - p.τ)) - p.c * y t) := by norm_num; ring
      rwa [heq] at h1
    have hsh_at_t : ContinuousAt (fun s => s * h s) t :=
      ((continuousOn_id.mul hh_cont) t (le_of_lt ht0)).continuousAt (Ici_mem_nhds ht0)
    have hsh_at_tm : ContinuousAt (fun s => s * h s) (t - p.τ) :=
      ((continuousOn_id.mul hh_cont) (t - p.τ) (le_of_lt htm0)).continuousAt (Ici_mem_nhds htm0)
    have hh_at_t : ContinuousAt h t :=
      (hh_cont t (le_of_lt ht0)).continuousAt (Ici_mem_nhds ht0)
    have hh_at_tm : ContinuousAt h (t - p.τ) :=
      (hh_cont (t - p.τ) (le_of_lt htm0)).continuousAt (Ici_mem_nhds htm0)
    have hsh_sm := ((continuousOn_id.mul hh_cont).mono Set.Ioi_subset_Ici_self).stronglyMeasurableAtFilter
      (μ := MeasureTheory.volume) isOpen_Ioi
    have hh_sm := (hh_cont.mono Set.Ioi_subset_Ici_self).stronglyMeasurableAtFilter
      (μ := MeasureTheory.volume) isOpen_Ioi
    have hI1 : HasDerivAt (fun u => ∫ s in (0 : ℝ)..u, s * h s) (t * h t) t :=
      intervalIntegral.integral_hasDerivAt_right (hsh_int 0 t le_rfl (le_of_lt ht0))
        (hsh_sm t ht0) hsh_at_t
    have hI2 : HasDerivAt (fun u => ∫ s in (0 : ℝ)..(u - p.τ), s * h s)
        ((t - p.τ) * h (t - p.τ)) t := by
      have hbase : HasDerivAt (fun u => ∫ s in (0 : ℝ)..u, s * h s)
          ((t - p.τ) * h (t - p.τ)) (t - p.τ) :=
        intervalIntegral.integral_hasDerivAt_right (hsh_int 0 (t - p.τ) le_rfl (le_of_lt htm0))
          (hsh_sm (t - p.τ) htm0) hsh_at_tm
      have hc := hbase.comp t ((hasDerivAt_id' t).sub_const p.τ)
      simpa only [Function.comp_def, mul_one] using hc
    have hI3 : HasDerivAt (fun u => ∫ s in (0 : ℝ)..u, h s) (h t) t :=
      intervalIntegral.integral_hasDerivAt_right (hh_int 0 t le_rfl (le_of_lt ht0))
        (hh_sm t ht0) hh_at_t
    have hI4 : HasDerivAt (fun u => ∫ s in (0 : ℝ)..(u - p.τ), h s) (h (t - p.τ)) t := by
      have hbase : HasDerivAt (fun u => ∫ s in (0 : ℝ)..u, h s) (h (t - p.τ)) (t - p.τ) :=
        intervalIntegral.integral_hasDerivAt_right (hh_int 0 (t - p.τ) le_rfl (le_of_lt htm0))
          (hh_sm (t - p.τ) htm0) hh_at_tm
      have hc := hbase.comp t ((hasDerivAt_id' t).sub_const p.τ)
      simpa only [Function.comp_def, mul_one] using hc
    have hK_deriv : HasDerivAt
        (fun u => ((∫ s in (0 : ℝ)..u, s * h s) - ∫ s in (0 : ℝ)..(u - p.τ), s * h s) -
          (u - p.τ) * ((∫ s in (0 : ℝ)..u, h s) - ∫ s in (0 : ℝ)..(u - p.τ), h s))
        (p.τ * h t - ∫ s in (t - p.τ)..t, h s) t := by
      have hdiff : HasDerivAt
          (fun u => ((∫ s in (0 : ℝ)..u, s * h s) - ∫ s in (0 : ℝ)..(u - p.τ), s * h s) -
            (u - p.τ) * ((∫ s in (0 : ℝ)..u, h s) - ∫ s in (0 : ℝ)..(u - p.τ), h s))
          ((t * h t - (t - p.τ) * h (t - p.τ)) -
            (1 * ((∫ s in (0 : ℝ)..t, h s) - ∫ s in (0 : ℝ)..(t - p.τ), h s) +
              (t - p.τ) * (h t - h (t - p.τ)))) t :=
        (hI1.sub hI2).sub (((hasDerivAt_id' t).sub_const p.τ).mul (hI3.sub hI4))
      have hsub : (∫ s in (0 : ℝ)..t, h s) - ∫ s in (0 : ℝ)..(t - p.τ), h s =
          ∫ s in (t - p.τ)..t, h s := by
        have := intervalIntegral.integral_add_adjacent_intervals
          (hh_int 0 (t - p.τ) le_rfl (le_of_lt htm0))
          (hh_int (t - p.τ) t (le_of_lt htm0) (le_of_lt ht0))
        linarith
      have heq : (t * h t - (t - p.τ) * h (t - p.τ)) -
          (1 * ((∫ s in (0 : ℝ)..t, h s) - ∫ s in (0 : ℝ)..(t - p.τ), h s) +
            (t - p.τ) * (h t - h (t - p.τ))) =
          p.τ * h t - ∫ s in (t - p.τ)..t, h s := by rw [hsub]; ring
      rwa [heq] at hdiff
    have hV_eq_nhds : V =ᶠ[𝓝 t] fun u => (1 / p.a) * sdmPot p Gb (x u) + (1 / 2) * (y u) ^ 2 +
        (((∫ s in (0 : ℝ)..u, s * h s) - ∫ s in (0 : ℝ)..(u - p.τ), s * h s) -
          (u - p.τ) * ((∫ s in (0 : ℝ)..u, h s) - ∫ s in (0 : ℝ)..(u - p.τ), h s)) := by
      filter_upwards [Ioi_mem_nhds ht] with u hu
      exact hV_eq0 u (le_of_lt hu)
    let v' := (1 / p.a) * sdmPsi p Gb (x t) * (-sdmPhi p Gb (x t) - p.a * y t) +
      y t * (sdmPsi p Gb (x (t - p.τ)) - p.c * y t) + (p.τ * h t - ∫ s in (t - p.τ)..t, h s)
    have hVd : HasDerivAt V v' t := ((hΦd.add hy2d).add hK_deriv).congr_of_eventuallyEq hV_eq_nhds
    refine ⟨v', hVd, ?_⟩
    have hftc : ∫ s in (t - p.τ)..t, sdmPsi' p Gb (x s) * (-sdmPhi p Gb (x s) - p.a * y s) =
        sdmPsi p Gb (x t) - sdmPsi p Gb (x (t - p.τ)) := by
      apply intervalIntegral.integral_eq_sub_of_hasDerivAt
      · intro s hs
        rw [Set.uIcc_of_le (by linarith [hp.hτ])] at hs
        have hs0 : 0 < s := lt_of_lt_of_le htm0 hs.1
        have hxs := (hxy s (le_of_lt hs0)).1.hasDerivAt (Ici_mem_nhds hs0)
        exact (sdmPsi_hasDerivAt hp hGb_pos (x s)).comp s hxs
      · exact ((((sdmPsi'_cont hp hGb_pos).comp_continuousOn hx_cont).mul
          (((sdmPhi_cont p Gb).comp_continuousOn hx_cont).neg.sub (continuousOn_const.mul hy_cont))).mono
          (fun s hs => by
            rw [Set.uIcc_of_le (by linarith [hp.hτ])] at hs
            exact Set.mem_Ici.mpr (le_trans (le_of_lt htm0) hs.1))).intervalIntegrable
    have hcross_eq : -y t * (sdmPsi p Gb (x t) - sdmPsi p Gb (x (t - p.τ))) =
        ∫ s in (t - p.τ)..t, y t * (sdmPsi' p Gb (x s) * (sdmPhi p Gb (x s) + p.a * y s)) := by
      rw [← hftc, ← intervalIntegral.integral_const_mul]
      congr 1; ext s; ring
    have hcross_le : -y t * (sdmPsi p Gb (x t) - sdmPsi p Gb (x (t - p.τ))) ≤
        ((sdmEtaK p + p.a * sdmLψ p) / 2 * p.τ) * (y t) ^ 2 + ∫ s in (t - p.τ)..t, h s := by
      rw [hcross_eq]
      have hconst : ∫ _ in (t - p.τ)..t, ((sdmEtaK p + p.a * sdmLψ p) / 2 * (y t) ^ 2) =
          ((sdmEtaK p + p.a * sdmLψ p) / 2 * p.τ) * (y t) ^ 2 := by
        rw [intervalIntegral.integral_const, smul_eq_mul]; ring
      rw [← hconst, ← intervalIntegral.integral_add intervalIntegrable_const
        (hh_int (t - p.τ) t (le_of_lt htm0) (le_of_lt ht0))]
      apply intervalIntegral.integral_mono_on (by linarith [hp.hτ])
      · exact ((continuousOn_const.mul (((sdmPsi'_cont hp hGb_pos).comp_continuousOn hx_cont).mul
          (((sdmPhi_cont p Gb).comp_continuousOn hx_cont).add (continuousOn_const.mul hy_cont)))).mono
          (fun s hs => by
            rw [Set.uIcc_of_le (by linarith [hp.hτ])] at hs
            exact Set.mem_Ici.mpr (le_trans (le_of_lt htm0) hs.1))).intervalIntegrable
      · exact intervalIntegrable_const.add (hh_int (t - p.τ) t (le_of_lt htm0) (le_of_lt ht0))
      · intro s _
        dsimp [h]; unfold sdmH
        have h1 : y t * (sdmPsi' p Gb (x s) * sdmPhi p Gb (x s)) ≤
            sdmEtaK p / 2 * (y t) ^ 2 + 1 / (2 * sdmEtaK p) * (sdmPsi' p Gb (x s) * sdmPhi p Gb (x s)) ^ 2 := by
          have hsq : 0 ≤ (sdmEtaK p * y t - sdmPsi' p Gb (x s) * sdmPhi p Gb (x s)) ^ 2 / (2 * sdmEtaK p) := by
            positivity
          have hident : sdmEtaK p / 2 * (y t) ^ 2 +
              1 / (2 * sdmEtaK p) * (sdmPsi' p Gb (x s) * sdmPhi p Gb (x s)) ^ 2 -
              y t * (sdmPsi' p Gb (x s) * sdmPhi p Gb (x s)) =
              (sdmEtaK p * y t - sdmPsi' p Gb (x s) * sdmPhi p Gb (x s)) ^ 2 / (2 * sdmEtaK p) := by
            field_simp [ne_of_gt hηK_pos]; ring
          linarith
        have h2 : y t * (sdmPsi' p Gb (x s) * (p.a * y s)) ≤
            p.a * sdmLψ p / 2 * (y t) ^ 2 + p.a * sdmLψ p / 2 * (y s) ^ 2 := by
          have hpsi0 : 0 ≤ sdmPsi' p Gb (x s) := le_of_lt (sdmPsi'_pos hp hGb_pos (x s))
          have hpsile : sdmPsi' p Gb (x s) ≤ sdmLψ p := sdmPsi'_le hp hGb_pos (x s)
          have hmul : y t * y s ≤ (y t) ^ 2 / 2 + (y s) ^ 2 / 2 := by nlinarith [sq_nonneg (y t - y s)]
          have hnonneg : 0 ≤ (y t) ^ 2 / 2 + (y s) ^ 2 / 2 := by positivity
          have ha0 : 0 < p.a := hp.ha
          have h3 : sdmPsi' p Gb (x s) * (y t * y s) ≤ sdmPsi' p Gb (x s) * ((y t) ^ 2 / 2 + (y s) ^ 2 / 2) :=
            mul_le_mul_of_nonneg_left hmul hpsi0
          have h4 : sdmPsi' p Gb (x s) * ((y t) ^ 2 / 2 + (y s) ^ 2 / 2) ≤
              sdmLψ p * ((y t) ^ 2 / 2 + (y s) ^ 2 / 2) :=
            mul_le_mul_of_nonneg_right hpsile hnonneg
          nlinarith
        change y t * (sdmPsi' p Gb (x s) * (sdmPhi p Gb (x s) + p.a * y s)) ≤
          (sdmEtaK p + p.a * sdmLψ p) / 2 * (y t) ^ 2 +
            (p.a * sdmLψ p / 2 * (y s) ^ 2 +
              1 / (2 * sdmEtaK p) * (sdmPsi' p Gb (x s) * sdmPhi p Gb (x s)) ^ 2)
        linarith
    have hv'_rew : v' = -(1 / p.a) * (sdmPsi p Gb (x t) * sdmPhi p Gb (x t)) - p.c * (y t) ^ 2 +
        (-y t * (sdmPsi p Gb (x t) - sdmPsi p Gb (x (t - p.τ)))) + p.τ * h t - ∫ s in (t - p.τ)..t, h s := by
      dsimp [v']
      have ha0 : p.a ≠ 0 := ne_of_gt hp.ha
      field_simp; ring
    rw [hv'_rew]
    have hht_le : p.τ * h t ≤ (p.a * sdmLψ p * p.τ / 2) * (y t) ^ 2 +
        (p.τ / (2 * sdmEtaK p) * (sdmLψ p * sdmCφ p)) * (sdmPsi p Gb (x t) * sdmPhi p Gb (x t)) := by
      dsimp [h]; unfold sdmH
      have hsq := sdmPsi'Phi_sq_le hp hGb_lo hGb_hi (x t)
      have hcoef : 0 ≤ p.τ / (2 * sdmEtaK p) := by have := hp.hτ; positivity
      have hmul := mul_le_mul_of_nonneg_left hsq hcoef
      have hrew : p.τ * (p.a * sdmLψ p / 2 * (y t) ^ 2 +
          1 / (2 * sdmEtaK p) * (sdmPsi' p Gb (x t) * sdmPhi p Gb (x t)) ^ 2) =
          (p.a * sdmLψ p * p.τ / 2) * (y t) ^ 2 +
            (p.τ / (2 * sdmEtaK p)) * (sdmPsi' p Gb (x t) * sdmPhi p Gb (x t)) ^ 2 := by ring
      change p.τ * (p.a * sdmLψ p / 2 * (y t) ^ 2 +
          1 / (2 * sdmEtaK p) * (sdmPsi' p Gb (x t) * sdmPhi p Gb (x t)) ^ 2) ≤ _
      rw [hrew]; linarith
    have hy_coeff : p.c - ((sdmEtaK p + p.a * sdmLψ p) / 2 * p.τ + p.a * sdmLψ p * p.τ / 2) = sdmC2 p := by
      unfold sdmEtaK sdmC2
      field_simp [ne_of_gt hp.hτ]; ring
    have hy_mul : (p.c - ((sdmEtaK p + p.a * sdmLψ p) / 2 * p.τ + p.a * sdmLψ p * p.τ / 2)) * (y t) ^ 2 =
        sdmC2 p * (y t) ^ 2 := by rw [hy_coeff]
    dsimp [D]; unfold sdmD sdmC1
    change -(1 / p.a) * (sdmPsi p Gb (x t) * sdmPhi p Gb (x t)) - p.c * (y t) ^ 2 +
        (-y t * (sdmPsi p Gb (x t) - sdmPsi p Gb (x (t - p.τ)))) + p.τ * h t -
        ∫ s in (t - p.τ)..t, h s ≤
      -((1 / p.a - p.τ / (2 * sdmEtaK p) * (sdmLψ p * sdmCφ p)) *
        (sdmPsi p Gb (x t) * sdmPhi p Gb (x t)) + sdmC2 p * (y t) ^ 2)
    linarith
  have hV_nonneg : ∀ t ≥ p.τ, 0 ≤ V t := by
    intro t ht
    dsimp [V]; unfold sdmV
    have h1 : 0 ≤ (1 / p.a) * sdmPot p Gb (Real.log (G t / Gb)) :=
      mul_nonneg (by have := hp.ha; positivity) (sdmPot_nonneg hp hGb_pos _)
    have h2 : 0 ≤ (1 / 2) * (I t - Ib) ^ 2 := by positivity
    have h3 : 0 ≤ ∫ s in (t - p.τ)..t, (s - (t - p.τ)) * h s :=
      intervalIntegral.integral_nonneg (by linarith [hp.hτ])
        (fun s hs => mul_nonneg (by linarith [hs.1]) (hh_nonneg s))
    linarith
  let W : ℝ → ℝ := fun t => V t + ∫ s in p.τ..t, D s
  have hW_anti : AntitoneOn W (Set.Ici p.τ) := by
    apply antitoneOn_of_deriv_nonpos (convex_Ici p.τ)
    · refine hV_cont.add ?_
      exact continuousOn_primitive_Ici (hD_cont.mono (fun s hs => Set.mem_Ici.mpr (le_trans (le_of_lt hp.hτ) hs)))
    · intro t ht
      rw [interior_Ici] at ht
      obtain ⟨v', hv', _⟩ := hV_deriv_le t ht
      have hD_at : ContinuousAt D t :=
        (hD_cont t (le_of_lt (lt_trans hp.hτ ht))).continuousAt (Ici_mem_nhds (lt_trans hp.hτ ht))
      have hD_sm := (hD_cont.mono Set.Ioi_subset_Ici_self).stronglyMeasurableAtFilter
        (μ := MeasureTheory.volume) isOpen_Ioi
      have hDd : HasDerivAt (fun u => ∫ s in p.τ..u, D s) (D t) t :=
        intervalIntegral.integral_hasDerivAt_right
          ((hD_cont.mono (fun s hs => by
            rw [Set.uIcc_of_le (le_of_lt ht)] at hs
            exact Set.mem_Ici.mpr (le_trans (le_of_lt hp.hτ) hs.1))).intervalIntegrable)
          (hD_sm t (lt_trans hp.hτ ht)) hD_at
      exact (hv'.add hDd).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      obtain ⟨v', hv', hle⟩ := hV_deriv_le t ht
      have hD_at : ContinuousAt D t :=
        (hD_cont t (le_of_lt (lt_trans hp.hτ ht))).continuousAt (Ici_mem_nhds (lt_trans hp.hτ ht))
      have hD_sm := (hD_cont.mono Set.Ioi_subset_Ici_self).stronglyMeasurableAtFilter
        (μ := MeasureTheory.volume) isOpen_Ioi
      have hDd : HasDerivAt (fun u => ∫ s in p.τ..u, D s) (D t) t :=
        intervalIntegral.integral_hasDerivAt_right
          ((hD_cont.mono (fun s hs => by
            rw [Set.uIcc_of_le (le_of_lt ht)] at hs
            exact Set.mem_Ici.mpr (le_trans (le_of_lt hp.hτ) hs.1))).intervalIntegrable)
          (hD_sm t (lt_trans hp.hτ ht)) hD_at
      have hWd : HasDerivAt W (v' + D t) t := hv'.add hDd
      rw [hWd.deriv]
      linarith
  refine ⟨?_, ?_⟩
  · intro t ht
    refine ⟨hV_nonneg t ht, ?_⟩
    have hWle : W t ≤ W p.τ := hW_anti (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr ht) ht
    have hW0 : W p.τ = V p.τ := by dsimp [W]; simp
    have hDnn : 0 ≤ ∫ s in p.τ..t, D s :=
      intervalIntegral.integral_nonneg ht (fun s _ => by
        dsimp [D]; unfold sdmD
        have := sdmPsiPhi_nonneg hp hGb_pos (Real.log (G s / Gb))
        positivity)
    dsimp [W] at hWle; linarith
  · intro T hT
    have hWle : W T ≤ W p.τ := hW_anti (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hT) hT
    have hW0 : W p.τ = V p.τ := by dsimp [W]; simp
    have hVT : 0 ≤ V T := hV_nonneg T hT
    dsimp [W] at hWle; linarith

private lemma sdmPhi_le_four {p : Params} (hp : GoodParams p) {Gb u : ℝ} (hGb : 0 < Gb)
    (hu : |u| ≤ 1) : |sdmPhi p Gb u| ≤ 4 * (p.b / Gb) * |u| := by
  unfold sdmPhi
  rw [abs_mul, abs_of_pos (div_pos hp.hb hGb)]
  have hexp_bound : |1 - Real.exp (-u)| ≤ 4 * |u| := by
    rcases le_total 0 u with h0 | h0
    · rw [abs_of_nonneg h0]
      have h1 : Real.exp (-u) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
      have h2 : 1 - u ≤ Real.exp (-u) := by linarith [Real.add_one_le_exp (-u)]
      rw [abs_of_nonneg (by linarith)]; linarith
    · rw [abs_of_nonpos h0]
      have h1 : 1 ≤ Real.exp (-u) := Real.one_le_exp (by linarith)
      rw [abs_of_nonpos (by linarith)]
      have h2 := exp_sub_one_le_four_mul (by linarith : 0 ≤ -u) (by rw [abs_of_nonpos h0] at hu; exact hu)
      linarith
  nlinarith [div_pos hp.hb hGb]

private lemma init_interval_bounds {p : Params} (hp : GoodParams p) {Gb Ib : ℝ}
    (hEq : IsEquilibrium p (Gb, Ib)) {G I : ℝ → ℝ} (hsol : IsForwardSolution p G I)
    {η : ℝ} (hη_pos : 0 < η) (hη_le : η ≤ Gb / 2)
    (hGinit : ∀ s ∈ Set.Icc (-p.τ) 0, |G s - Gb| < η) (hIinit : |I 0 - Ib| < η) :
    let CI := 1 + (sdmLψ p / p.c) * (2 / Gb)
    let CX := 2 / Gb + p.a * CI * p.τ
    (∀ t ∈ Set.Icc 0 p.τ, |I t - Ib| ≤ CI * η) ∧
    (∀ t ∈ Set.Icc 0 p.τ, |Real.log (G t / Gb)| ≤ CX * η) := by
  have hGb_pos : 0 < Gb := hEq.1
  obtain ⟨hLψ_pos, _, _, _, _⟩ := sdm_consts_pos hp
  have hxy := xy_ode hp hEq hsol
  have hx_cont : ContinuousOn (fun t => Real.log (G t / Gb)) (Set.Ici 0) :=
    fun t ht => (hxy t ht).1.continuousWithinAt
  have hy_cont : ContinuousOn (fun t => I t - Ib) (Set.Ici 0) :=
    fun t ht => (hxy t ht).2.continuousWithinAt
  let CI : ℝ := 1 + (sdmLψ p / p.c) * (2 / Gb)
  let CX : ℝ := 2 / Gb + p.a * CI * p.τ
  have hCI_pos : 0 < CI := by have := hp.hc; positivity
  have hx_init : ∀ s ∈ Set.Icc (-p.τ) 0, |Real.log (G s / Gb)| ≤ (2 / Gb) * η := by
    intro s hs
    have hGs : |G s - Gb| < η := hGinit s hs
    have hGlo : Gb / 2 < G s := by linarith [(abs_lt.mp hGs).1]
    have hu : 1 / 2 < G s / Gb := by rw [div_lt_div_iff₀ (by norm_num) hGb_pos]; linarith
    have hlog_le : |Real.log (G s / Gb)| ≤ 2 * |G s / Gb - 1| := by
      rcases le_total 1 (G s / Gb) with h1 | h1
      · rw [abs_of_nonneg (Real.log_nonneg h1), abs_of_nonneg (sub_nonneg.mpr h1)]
        have := Real.log_le_sub_one_of_pos (by linarith : 0 < G s / Gb)
        linarith
      · rw [abs_of_nonpos (Real.log_nonpos (by linarith) h1), abs_of_nonpos (sub_nonpos.mpr h1)]
        have hinv : Real.log ((G s / Gb)⁻¹) ≤ (G s / Gb)⁻¹ - 1 :=
          Real.log_le_sub_one_of_pos (inv_pos.mpr (by linarith))
        rw [Real.log_inv] at hinv
        have h2 : (G s / Gb)⁻¹ - 1 ≤ 2 * (1 - G s / Gb) := by
          have hpos : 0 < G s / Gb := by linarith
          rw [inv_eq_one_div, div_sub_one (ne_of_gt hpos), div_le_iff₀ hpos]
          nlinarith
        linarith
    have hrew : |G s / Gb - 1| = |G s - Gb| / Gb := by
      rw [show G s / Gb - 1 = (G s - Gb) / Gb by field_simp [ne_of_gt hGb_pos],
        abs_div, abs_of_pos hGb_pos]
    rw [hrew] at hlog_le
    have hdiv : |G s - Gb| / Gb ≤ η / Gb := div_le_div_of_nonneg_right (le_of_lt hGs) (le_of_lt hGb_pos)
    linarith [show 2 * (η / Gb) = (2 / Gb) * η by ring]
  have hy_init_bnd : ∀ t ∈ Set.Icc 0 p.τ, |I t - Ib| ≤ CI * η := by
    let M := sdmLψ p * ((2 / Gb) * η)
    let B := η + M / p.c
    have hBeq : B = CI * η := by dsimp [B, M, CI]; ring
    rw [← hBeq]
    have hup : ∀ t ∈ Set.Icc 0 p.τ, I t - Ib ≤ B := by
      let f : ℝ → ℝ := fun t => Real.exp (p.c * t) * (I t - Ib - B)
      have hanti : AntitoneOn f (Set.Icc 0 p.τ) := by
        apply antitoneOn_of_deriv_nonpos (convex_Icc 0 p.τ)
        · exact ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn).mul
            ((hy_cont.mono (fun t ht => ht.1)).sub continuousOn_const)
        · intro t ht
          rw [interior_Icc] at ht
          have hyd := (hxy t (le_of_lt ht.1)).2.hasDerivAt (Ici_mem_nhds ht.1)
          exact ((hasDerivAt_exp_const_mul p.c t).mul (hyd.sub_const B)).differentiableAt.differentiableWithinAt
        · intro t ht
          rw [interior_Icc] at ht
          have hyd := (hxy t (le_of_lt ht.1)).2.hasDerivAt (Ici_mem_nhds ht.1)
          have hfd : HasDerivAt f
              (Real.exp (p.c * t) * (sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) - p.c * B)) t := by
            have h1 := (hasDerivAt_exp_const_mul p.c t).mul (hyd.sub_const B)
            have heq : p.c * Real.exp (p.c * t) * (I t - Ib - B) +
                Real.exp (p.c * t) * (sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) - p.c * (I t - Ib)) =
                Real.exp (p.c * t) * (sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) - p.c * B) := by ring
            rwa [heq] at h1
          rw [hfd.deriv]
          have htm : t - p.τ ∈ Set.Icc (-p.τ) 0 := ⟨by linarith [ht.1], by linarith [ht.2]⟩
          have hψle : sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) ≤ M :=
            le_trans (le_abs_self _) (le_trans (sdmPsi_lip hp hGb_pos _)
              (mul_le_mul_of_nonneg_left (hx_init _ htm) (le_of_lt hLψ_pos)))
          have hcB : p.c * B = p.c * η + M := by dsimp [B]; field_simp [ne_of_gt hp.hc]
          have hneg : sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) - p.c * B ≤ 0 := by
            have : 0 < p.c * η := mul_pos hp.hc hη_pos
            linarith
          exact mul_nonpos_of_nonneg_of_nonpos (le_of_lt (Real.exp_pos _)) hneg
      intro t ht
      have hf0 : f 0 ≤ 0 := by
        dsimp [f]; rw [mul_zero, Real.exp_zero, one_mul]
        have : I 0 - Ib < η := (abs_lt.mp hIinit).2
        have : 0 ≤ M / p.c := by have := hp.hc; positivity
        dsimp [B]; linarith
      have hft : f t ≤ 0 := le_trans (hanti ⟨le_rfl, le_of_lt hp.hτ⟩ ht ht.1) hf0
      have : I t - Ib - B ≤ 0 := nonpos_of_mul_nonpos_right hft (Real.exp_pos _)
      linarith
    have hlo : ∀ t ∈ Set.Icc 0 p.τ, -B ≤ I t - Ib := by
      let f : ℝ → ℝ := fun t => Real.exp (p.c * t) * (I t - Ib + B)
      have hmono : MonotoneOn f (Set.Icc 0 p.τ) := by
        apply monotoneOn_of_deriv_nonneg (convex_Icc 0 p.τ)
        · exact ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn).mul
            ((hy_cont.mono (fun t ht => ht.1)).add continuousOn_const)
        · intro t ht
          rw [interior_Icc] at ht
          have hyd := (hxy t (le_of_lt ht.1)).2.hasDerivAt (Ici_mem_nhds ht.1)
          exact ((hasDerivAt_exp_const_mul p.c t).mul (hyd.add_const B)).differentiableAt.differentiableWithinAt
        · intro t ht
          rw [interior_Icc] at ht
          have hyd := (hxy t (le_of_lt ht.1)).2.hasDerivAt (Ici_mem_nhds ht.1)
          have hfd : HasDerivAt f
              (Real.exp (p.c * t) * (sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) + p.c * B)) t := by
            have h1 := (hasDerivAt_exp_const_mul p.c t).mul (hyd.add_const B)
            have heq : p.c * Real.exp (p.c * t) * (I t - Ib + B) +
                Real.exp (p.c * t) * (sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) - p.c * (I t - Ib)) =
                Real.exp (p.c * t) * (sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) + p.c * B) := by ring
            rwa [heq] at h1
          rw [hfd.deriv]
          have htm : t - p.τ ∈ Set.Icc (-p.τ) 0 := ⟨by linarith [ht.1], by linarith [ht.2]⟩
          have hψge : -M ≤ sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) := by
            have := le_trans (sdmPsi_lip hp hGb_pos _)
              (mul_le_mul_of_nonneg_left (hx_init _ htm) (le_of_lt hLψ_pos))
            linarith [neg_abs_le (sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)))]
          have hcB : p.c * B = p.c * η + M := by dsimp [B]; field_simp [ne_of_gt hp.hc]
          have hpos : 0 ≤ sdmPsi p Gb (Real.log (G (t - p.τ) / Gb)) + p.c * B := by
            have : 0 < p.c * η := mul_pos hp.hc hη_pos
            linarith
          exact mul_nonneg (le_of_lt (Real.exp_pos _)) hpos
      intro t ht
      have hf0 : 0 ≤ f 0 := by
        dsimp [f]; rw [mul_zero, Real.exp_zero, one_mul]
        have : -η < I 0 - Ib := (abs_lt.mp hIinit).1
        have : 0 ≤ M / p.c := by have := hp.hc; positivity
        dsimp [B]; linarith
      have hft : 0 ≤ f t := le_trans hf0 (hmono ⟨le_rfl, le_of_lt hp.hτ⟩ ht ht.1)
      have : 0 ≤ I t - Ib + B := nonneg_of_mul_nonneg_right hft (Real.exp_pos _)
      linarith
    intro t ht
    exact abs_le.mpr ⟨hlo t ht, hup t ht⟩
  have hx_init_bnd : ∀ t ∈ Set.Icc 0 p.τ, |Real.log (G t / Gb)| ≤ CX * η := by
    intro t ht
    have hδ_all : ∀ δ > 0, Real.sqrt ((Real.log (G t / Gb)) ^ 2 + δ ^ 2) ≤
        Real.sqrt ((Real.log (G 0 / Gb)) ^ 2 + δ ^ 2) + p.a * CI * η * t := by
      intro δ hδ
      let g : ℝ → ℝ := fun s => ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) ^ ((1 : ℝ) / 2) - p.a * CI * η * s
      have hanti : AntitoneOn g (Set.Icc 0 p.τ) := by
        apply antitoneOn_of_deriv_nonpos (convex_Icc 0 p.τ)
        · exact ((((hx_cont.mono (fun s hs => hs.1)).pow 2).add continuousOn_const).rpow_const
            (fun s _ => Or.inl (by positivity : (Real.log (G s / Gb)) ^ 2 + δ ^ 2 ≠ 0))).sub
            (continuousOn_const.mul continuousOn_id)
        · intro s hs
          rw [interior_Icc] at hs
          have hxd := (hxy s (le_of_lt hs.1)).1.hasDerivAt (Ici_mem_nhds hs.1)
          have hinner := (hxd.pow 2).add_const (δ ^ 2)
          have hne : ((fun s => Real.log (G s / Gb)) ^ 2) s + δ ^ 2 ≠ 0 := by
            change (Real.log (G s / Gb)) ^ 2 + δ ^ 2 ≠ 0; positivity
          have hsq := hinner.rpow_const (p := (1 : ℝ) / 2) (Or.inl hne)
          exact (hsq.sub ((hasDerivAt_id' s).const_mul (p.a * CI * η))).differentiableAt.differentiableWithinAt
        · intro s hs
          rw [interior_Icc] at hs
          have hxd := (hxy s (le_of_lt hs.1)).1.hasDerivAt (Ici_mem_nhds hs.1)
          have hinner := (hxd.pow 2).add_const (δ ^ 2)
          have hne : ((fun s => Real.log (G s / Gb)) ^ 2) s + δ ^ 2 ≠ 0 := by
            change (Real.log (G s / Gb)) ^ 2 + δ ^ 2 ≠ 0; positivity
          have hsq := hinner.rpow_const (p := (1 : ℝ) / 2) (Or.inl hne)
          have hgd : HasDerivAt g
              ((↑(2 : ℕ) * Real.log (G s / Gb) ^ (2 - 1) * (-sdmPhi p Gb (Real.log (G s / Gb)) - p.a * (I s - Ib))) *
                ((1 : ℝ) / 2) * ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) ^ ((1 : ℝ) / 2 - 1) -
                p.a * CI * η * 1) s :=
            hsq.sub ((hasDerivAt_id' s).const_mul (p.a * CI * η))
          rw [hgd.deriv]
          have hden : 0 < Real.sqrt ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) := Real.sqrt_pos.mpr (by positivity)
          have hnum : Real.log (G s / Gb) * (-sdmPhi p Gb (Real.log (G s / Gb)) - p.a * (I s - Ib)) ≤
              p.a * CI * η * Real.sqrt ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) := by
            have hφsign : 0 ≤ Real.log (G s / Gb) * sdmPhi p Gb (Real.log (G s / Gb)) := by
              rcases le_total 0 (Real.log (G s / Gb)) with h | h
              · exact mul_nonneg h (by rw [← sdmPhi_zero p Gb]; exact (sdmPhi_strictMono hp hGb_pos).monotone h)
              · exact mul_nonneg_of_nonpos_of_nonpos h (by rw [← sdmPhi_zero p Gb]; exact (sdmPhi_strictMono hp hGb_pos).monotone h)
            have hyb := hy_init_bnd s ⟨le_of_lt hs.1, le_of_lt hs.2⟩
            have habs_le : |Real.log (G s / Gb)| ≤ Real.sqrt ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) := by
              rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_le_sqrt (by linarith [sq_nonneg δ])
            have hxy1 : -Real.log (G s / Gb) * (I s - Ib) ≤ |Real.log (G s / Gb)| * (CI * η) := by
              calc -Real.log (G s / Gb) * (I s - Ib)
                  = -(Real.log (G s / Gb) * (I s - Ib)) := by ring
                _ ≤ |Real.log (G s / Gb) * (I s - Ib)| := neg_le_abs _
                _ = |Real.log (G s / Gb)| * |I s - Ib| := abs_mul _ _
                _ ≤ |Real.log (G s / Gb)| * (CI * η) := mul_le_mul_of_nonneg_left hyb (abs_nonneg _)
            have h2 : p.a * (|Real.log (G s / Gb)| * (CI * η)) ≤
                p.a * CI * η * Real.sqrt ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) := by
              have hle' := mul_le_mul_of_nonneg_left habs_le (mul_nonneg (le_of_lt hp.ha) (mul_nonneg (le_of_lt hCI_pos) (le_of_lt hη_pos)))
              linarith
            have h3 : p.a * (-Real.log (G s / Gb) * (I s - Ib)) ≤ p.a * (|Real.log (G s / Gb)| * (CI * η)) :=
              mul_le_mul_of_nonneg_left hxy1 (le_of_lt hp.ha)
            linarith
          have hdiv : Real.log (G s / Gb) * (-sdmPhi p Gb (Real.log (G s / Gb)) - p.a * (I s - Ib)) /
              Real.sqrt ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) ≤ p.a * CI * η :=
            (div_le_iff₀ hden).mpr (by linarith)
          have hrpow_inv : ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) ^ ((1 : ℝ) / 2 - 1) =
              (Real.sqrt ((Real.log (G s / Gb)) ^ 2 + δ ^ 2))⁻¹ := by
            rw [show (1 : ℝ) / 2 - 1 = -((1 : ℝ) / 2) by ring, Real.rpow_neg (by positivity),
              ← Real.sqrt_eq_rpow]
          have hrew : (↑(2 : ℕ) * Real.log (G s / Gb) ^ (2 - 1) * (-sdmPhi p Gb (Real.log (G s / Gb)) - p.a * (I s - Ib))) *
              ((1 : ℝ) / 2) * ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) ^ ((1 : ℝ) / 2 - 1) -
              p.a * CI * η * 1 =
              Real.log (G s / Gb) * (-sdmPhi p Gb (Real.log (G s / Gb)) - p.a * (I s - Ib)) /
                Real.sqrt ((Real.log (G s / Gb)) ^ 2 + δ ^ 2) - p.a * CI * η := by
            rw [hrpow_inv]; norm_num; field_simp [ne_of_gt hden]
          rw [hrew]; linarith
      have hgle := hanti ⟨le_rfl, le_of_lt hp.hτ⟩ ht ht.1
      dsimp [g] at hgle
      rw [← Real.sqrt_eq_rpow, ← Real.sqrt_eq_rpow, mul_zero, sub_zero] at hgle
      linarith
    have hx0 : |Real.log (G 0 / Gb)| ≤ (2 / Gb) * η := hx_init 0 ⟨by linarith [hp.hτ], le_rfl⟩
    have hle_t : |Real.log (G t / Gb)| ≤ |Real.log (G 0 / Gb)| + p.a * CI * η * t := by
      by_contra hgt; push Not at hgt
      let δ := (|Real.log (G t / Gb)| - (|Real.log (G 0 / Gb)| + p.a * CI * η * t)) / 2
      have hδ : 0 < δ := by dsimp [δ]; linarith
      have h1 := hδ_all δ hδ
      have h2 : |Real.log (G t / Gb)| ≤ Real.sqrt ((Real.log (G t / Gb)) ^ 2 + δ ^ 2) := by
        rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_le_sqrt (by linarith [sq_nonneg δ])
      have h3 : Real.sqrt ((Real.log (G 0 / Gb)) ^ 2 + δ ^ 2) ≤ |Real.log (G 0 / Gb)| + δ := by
        rw [Real.sqrt_le_left (by positivity)]
        nlinarith [sq_abs (Real.log (G 0 / Gb)), abs_nonneg (Real.log (G 0 / Gb))]
      dsimp [δ] at h1 h2 h3; linarith
    have htle : p.a * CI * η * t ≤ p.a * CI * η * p.τ :=
      mul_le_mul_of_nonneg_left ht.2 (by have := hp.ha; positivity)
    have hCXeq : CX * η = (2 / Gb) * η + p.a * CI * η * p.τ := by dsimp [CX]; ring
    linarith
  exact ⟨hy_init_bnd, hx_init_bnd⟩

private lemma lyap_Vτ_bound {p : Params} (hp : GoodParams p) {Gb Ib : ℝ}
    (hEq : IsEquilibrium p (Gb, Ib)) {G I : ℝ → ℝ} (hsol : IsForwardSolution p G I)
    {CI CX η : ℝ} (_hCI_pos : 0 < CI) (_hCX_pos : 0 < CX) (_hη_pos : 0 < η) (hCXη_le1 : CX * η ≤ 1)
    (hy_bnd : ∀ t ∈ Set.Icc 0 p.τ, |I t - Ib| ≤ CI * η)
    (hx_bnd : ∀ t ∈ Set.Icc 0 p.τ, |Real.log (G t / Gb)| ≤ CX * η) :
    sdmV p Gb Ib G I p.τ ≤
      ((1 / p.a) * (sdmLψ p / 2) * CX ^ 2 + (1 / 2) * CI ^ 2 +
        (p.τ ^ 2 / 2) * ((p.a * sdmLψ p / 2) * CI ^ 2 +
          (1 / (2 * sdmEtaK p)) * (sdmLψ p * (4 * (p.b / Gb)) * CX) ^ 2)) * η ^ 2 := by
  have hGb_pos : 0 < Gb := hEq.1
  obtain ⟨hLψ_pos, _, hηK_pos, _, _⟩ := sdm_consts_pos hp
  have hxy := xy_ode hp hEq hsol
  have hx_cont : ContinuousOn (fun t => Real.log (G t / Gb)) (Set.Ici 0) :=
    fun t ht => (hxy t ht).1.continuousWithinAt
  have hy_cont : ContinuousOn (fun t => I t - Ib) (Set.Ici 0) :=
    fun t ht => (hxy t ht).2.continuousWithinAt
  have hxτ := hx_bnd p.τ ⟨le_of_lt hp.hτ, le_rfl⟩
  have hyτ := hy_bnd p.τ ⟨le_of_lt hp.hτ, le_rfl⟩
  have hterm1 : (1 / p.a) * sdmPot p Gb (Real.log (G p.τ / Gb)) ≤
      (1 / p.a) * (sdmLψ p / 2) * CX ^ 2 * η ^ 2 := by
    have h1 := sdmPot_le_sq hp hGb_pos (Real.log (G p.τ / Gb))
    have h2 : (Real.log (G p.τ / Gb)) ^ 2 ≤ (CX * η) ^ 2 := by
      rw [← sq_abs]; exact sq_le_sq' (by linarith [abs_nonneg (Real.log (G p.τ / Gb))]) hxτ
    have h3 : sdmPot p Gb (Real.log (G p.τ / Gb)) ≤ (sdmLψ p / 2) * (CX * η) ^ 2 :=
      le_trans h1 (mul_le_mul_of_nonneg_left h2 (by positivity))
    have ha0 : 0 < 1 / p.a := div_pos one_pos hp.ha
    have h4 := mul_le_mul_of_nonneg_left h3 (le_of_lt ha0)
    linarith [show (1 / p.a) * ((sdmLψ p / 2) * (CX * η) ^ 2) = (1 / p.a) * (sdmLψ p / 2) * CX ^ 2 * η ^ 2 by ring]
  have hterm2 : (1 / 2) * (I p.τ - Ib) ^ 2 ≤ (1 / 2) * CI ^ 2 * η ^ 2 := by
    have h2 : (I p.τ - Ib) ^ 2 ≤ (CI * η) ^ 2 := by
      rw [← sq_abs]; exact sq_le_sq' (by linarith [abs_nonneg (I p.τ - Ib)]) hyτ
    nlinarith
  let Mh := ((p.a * sdmLψ p / 2) * CI ^ 2 +
    (1 / (2 * sdmEtaK p)) * (sdmLψ p * (4 * (p.b / Gb)) * CX) ^ 2) * η ^ 2
  have hterm3 : ∫ s in (p.τ - p.τ)..p.τ, (s - (p.τ - p.τ)) * sdmH p Gb Ib G I s ≤
      (p.τ ^ 2 / 2) * Mh := by
    rw [sub_self]
    have hc : ∫ s in (0 : ℝ)..p.τ, (s - 0) * Mh = (p.τ ^ 2 / 2) * Mh := by
      simp only [sub_zero]
      rw [intervalIntegral.integral_mul_const, integral_id_eq]; ring
    rw [← hc]
    have hh_cont : ContinuousOn (sdmH p Gb Ib G I) (Set.Ici 0) := by
      unfold sdmH
      exact (continuousOn_const.mul (hy_cont.pow 2)).add
        (continuousOn_const.mul ((((sdmPsi'_cont hp hGb_pos).comp_continuousOn hx_cont).mul
          ((sdmPhi_cont p Gb).comp_continuousOn hx_cont)).pow 2))
    apply intervalIntegral.integral_mono_on (le_of_lt hp.hτ)
    · exact (((continuousOn_id.sub continuousOn_const).mul hh_cont).mono
        (fun s hs => by rw [Set.uIcc_of_le (le_of_lt hp.hτ)] at hs; exact Set.mem_Ici.mpr hs.1)).intervalIntegrable
    · exact ((continuous_id.sub continuous_const).mul continuous_const).intervalIntegrable _ _
    · intro s hs
      apply mul_le_mul_of_nonneg_left _ (by linarith [hs.1])
      have hys := hy_bnd s hs
      have hxs := hx_bnd s hs
      have hy2 : (I s - Ib) ^ 2 ≤ (CI * η) ^ 2 := by
        rw [← sq_abs]; exact sq_le_sq' (by linarith [abs_nonneg (I s - Ib)]) hys
      have hφs : |sdmPhi p Gb (Real.log (G s / Gb))| ≤ 4 * (p.b / Gb) * (CX * η) :=
        le_trans (sdmPhi_le_four hp hGb_pos (le_trans hxs hCXη_le1))
          (mul_le_mul_of_nonneg_left hxs (by have := hp.hb; positivity))
      have hψ'φs : (sdmPsi' p Gb (Real.log (G s / Gb)) * sdmPhi p Gb (Real.log (G s / Gb))) ^ 2 ≤
          (sdmLψ p * (4 * (p.b / Gb)) * CX * η) ^ 2 := by
        rw [← sq_abs, abs_mul, abs_of_pos (sdmPsi'_pos hp hGb_pos _)]
        have hmul : sdmPsi' p Gb (Real.log (G s / Gb)) * |sdmPhi p Gb (Real.log (G s / Gb))| ≤
            sdmLψ p * (4 * (p.b / Gb) * (CX * η)) :=
          mul_le_mul (sdmPsi'_le hp hGb_pos _) hφs (abs_nonneg _) (le_of_lt hLψ_pos)
        have hnn : 0 ≤ sdmPsi' p Gb (Real.log (G s / Gb)) * |sdmPhi p Gb (Real.log (G s / Gb))| :=
          mul_nonneg (le_of_lt (sdmPsi'_pos hp hGb_pos _)) (abs_nonneg _)
        have hsq : (sdmPsi' p Gb (Real.log (G s / Gb)) * |sdmPhi p Gb (Real.log (G s / Gb))|) ^ 2 ≤
            (sdmLψ p * (4 * (p.b / Gb) * (CX * η))) ^ 2 :=
          sq_le_sq' (by linarith) hmul
        nlinarith
      unfold sdmH; dsimp [Mh]
      have h1 : (p.a * sdmLψ p / 2) * (I s - Ib) ^ 2 ≤ (p.a * sdmLψ p / 2) * (CI * η) ^ 2 :=
        mul_le_mul_of_nonneg_left hy2 (by have := hp.ha; positivity)
      have h2 : (1 / (2 * sdmEtaK p)) * (sdmPsi' p Gb (Real.log (G s / Gb)) * sdmPhi p Gb (Real.log (G s / Gb))) ^ 2 ≤
          (1 / (2 * sdmEtaK p)) * (sdmLψ p * (4 * (p.b / Gb)) * CX * η) ^ 2 :=
        mul_le_mul_of_nonneg_left hψ'φs (by positivity)
      linarith
  unfold sdmV
  have hsum : (1 / p.a) * (sdmLψ p / 2) * CX ^ 2 * η ^ 2 + (1 / 2) * CI ^ 2 * η ^ 2 +
      (p.τ ^ 2 / 2) * Mh =
      ((1 / p.a) * (sdmLψ p / 2) * CX ^ 2 + (1 / 2) * CI ^ 2 +
        (p.τ ^ 2 / 2) * ((p.a * sdmLψ p / 2) * CI ^ 2 +
          (1 / (2 * sdmEtaK p)) * (sdmLψ p * (4 * (p.b / Gb)) * CX) ^ 2)) * η ^ 2 := by
    dsimp [Mh]; ring
  linarith

private lemma lyap_stability {p : Params} (hp : GoodParams p) {Gb Ib : ℝ}
    (hEq : IsEquilibrium p (Gb, Ib)) (hGb_lo : p.α / 2 < Gb) (hGb_hi : Gb < p.α) :
    ∀ ε > 0, ∃ η > 0, ∀ G I : ℝ → ℝ, IsForwardSolution p G I →
      (∀ s ∈ Set.Icc (-p.τ) 0, |G s - Gb| < η) →
      |I 0 - Ib| < η →
      ∀ t : ℝ, 0 ≤ t → |G t - Gb| < ε ∧ |I t - Ib| < ε := by
  have hGb_pos : 0 < Gb := hEq.1
  obtain ⟨hLψ_pos, _, hηK_pos, _, _⟩ := sdm_consts_pos hp
  intro ε hε
  have hexp_cont : ContinuousAt (fun u => Gb * Real.exp u) 0 :=
    (continuous_const.mul Real.continuous_exp).continuousAt
  obtain ⟨r0, hr0_pos, hr0⟩ := Metric.continuousAt_iff.mp hexp_cont ε hε
  let r := min r0 1
  have hr_pos : 0 < r := lt_min hr0_pos (by norm_num)
  obtain ⟨mΦ, hmΦ_pos, hmΦ⟩ := sdmPot_lower hp hGb_pos hr_pos
  let Vmax : ℝ := min ((1 / p.a) * mΦ) ((1 / 2) * (min ε 1) ^ 2)
  have hVmax_pos : 0 < Vmax := by have := hp.ha; positivity
  let CI : ℝ := 1 + (sdmLψ p / p.c) * (2 / Gb)
  have hCI_pos : 0 < CI := by have := hp.hc; positivity
  let CX : ℝ := 2 / Gb + p.a * CI * p.τ
  have hCX_pos : 0 < CX := by have := hp.ha; have := hp.hτ; positivity
  let CΦV : ℝ := (1 / p.a) * (sdmLψ p / 2) * CX ^ 2 + (1 / 2) * CI ^ 2 +
    (p.τ ^ 2 / 2) * ((p.a * sdmLψ p / 2) * CI ^ 2 +
      (1 / (2 * sdmEtaK p)) * (sdmLψ p * (4 * (p.b / Gb)) * CX) ^ 2)
  have hCΦV_pos : 0 < CΦV := by have := hp.ha; have := hp.hb; have := hp.hτ; positivity
  let η : ℝ := min (Gb / 2) (min (r / (2 * CX)) (min (ε / (2 * CI))
    (min (1 / (2 * CX)) (Real.sqrt (Vmax / (2 * CΦV))))))
  have hη_pos : 0 < η := by
    refine lt_min (by linarith) (lt_min (by positivity) (lt_min (by positivity)
      (lt_min (by positivity) (Real.sqrt_pos.mpr (by positivity)))))
  refine ⟨η, hη_pos, ?_⟩
  intro G I hsol hGinit hIinit
  obtain ⟨hGpos, _⟩ := forward_pos hp hsol
  obtain ⟨hV_bnd, _⟩ := lyap_decrease hp hEq hGb_lo hGb_hi hsol
  have hη_le_half : η ≤ Gb / 2 := min_le_left _ _
  obtain ⟨hy_init_bnd, hx_init_bnd⟩ := init_interval_bounds hp hEq hsol hη_pos hη_le_half hGinit hIinit
  have hCXη_le1 : CX * η ≤ 1 := by
    have h1 : η ≤ 1 / (2 * CX) := le_trans (min_le_right _ _) (le_trans (min_le_right _ _)
      (le_trans (min_le_right _ _) (min_le_left _ _)))
    calc CX * η ≤ CX * (1 / (2 * CX)) := mul_le_mul_of_nonneg_left h1 (le_of_lt hCX_pos)
      _ = 1 / 2 := by field_simp [ne_of_gt hCX_pos]
      _ ≤ 1 := by norm_num
  have hVτ_lt : sdmV p Gb Ib G I p.τ < Vmax := by
    have h1 := lyap_Vτ_bound hp hEq hsol hCI_pos hCX_pos hη_pos hCXη_le1 hy_init_bnd hx_init_bnd
    have hηle : η ≤ Real.sqrt (Vmax / (2 * CΦV)) :=
      le_trans (min_le_right _ _) (le_trans (min_le_right _ _) (le_trans (min_le_right _ _) (min_le_right _ _)))
    have hsq : η ^ 2 ≤ Vmax / (2 * CΦV) := by
      have := sq_le_sq' (by linarith [Real.sqrt_nonneg (Vmax / (2 * CΦV))]) hηle
      rwa [Real.sq_sqrt (by positivity)] at this
    have hmul := mul_le_mul_of_nonneg_left hsq (le_of_lt hCΦV_pos)
    have hrew : CΦV * (Vmax / (2 * CΦV)) = Vmax / 2 := by field_simp [ne_of_gt hCΦV_pos]
    dsimp [CΦV] at hmul hrew
    linarith
  intro t ht
  rcases le_or_gt t p.τ with hle | hgt
  · have hxt := hx_init_bnd t ⟨ht, hle⟩
    have hyt := hy_init_bnd t ⟨ht, hle⟩
    have hxlt : |Real.log (G t / Gb)| < r := by
      have hηle : η ≤ r / (2 * CX) := le_trans (min_le_right _ _) (min_le_left _ _)
      have : CX * η ≤ r / 2 := by
        calc CX * η ≤ CX * (r / (2 * CX)) := mul_le_mul_of_nonneg_left hηle (le_of_lt hCX_pos)
          _ = r / 2 := by field_simp [ne_of_gt hCX_pos]
      linarith
    have hylt : |I t - Ib| < ε := by
      have hηle : η ≤ ε / (2 * CI) := le_trans (min_le_right _ _) (le_trans (min_le_right _ _) (min_le_left _ _))
      have : CI * η ≤ ε / 2 := by
        calc CI * η ≤ CI * (ε / (2 * CI)) := mul_le_mul_of_nonneg_left hηle (le_of_lt hCI_pos)
          _ = ε / 2 := by field_simp [ne_of_gt hCI_pos]
      linarith
    have hGlt : |G t - Gb| < ε := by
      have h1 : dist (Real.log (G t / Gb)) 0 < r0 := by
        rw [Real.dist_eq, sub_zero]; exact lt_of_lt_of_le hxlt (min_le_left _ _)
      have h2 := hr0 h1
      rw [Real.dist_eq, Real.exp_zero, mul_one,
        Real.exp_log (div_pos (hGpos t (by linarith [hp.hτ])) hGb_pos)] at h2
      have hGb0 : Gb ≠ 0 := ne_of_gt hGb_pos
      simpa [mul_div_cancel₀ _ hGb0] using h2
    exact ⟨hGlt, hylt⟩
  · have hVle : sdmV p Gb Ib G I t < Vmax := lt_of_le_of_lt (hV_bnd t (le_of_lt hgt)).2 hVτ_lt
    have hKnn : 0 ≤ ∫ s in (t - p.τ)..t, (s - (t - p.τ)) * sdmH p Gb Ib G I s :=
      intervalIntegral.integral_nonneg (by linarith [hp.hτ]) (fun s hs => by
        apply mul_nonneg (by linarith [hs.1]); unfold sdmH; have := hp.ha; positivity)
    have hΦlt : sdmPot p Gb (Real.log (G t / Gb)) < mΦ := by
      have h1 : (1 / p.a) * sdmPot p Gb (Real.log (G t / Gb)) < (1 / p.a) * mΦ := by
        have : 0 ≤ (1 / 2) * (I t - Ib) ^ 2 := by positivity
        have hVm : Vmax ≤ (1 / p.a) * mΦ := min_le_left _ _
        unfold sdmV at hVle
        linarith
      exact lt_of_mul_lt_mul_left h1 (by have := hp.ha; positivity)
    have hxlt : |Real.log (G t / Gb)| < r := by
      by_contra hge; push Not at hge
      linarith [hmΦ _ hge]
    have hGlt : |G t - Gb| < ε := by
      have h1 : dist (Real.log (G t / Gb)) 0 < r0 := by
        rw [Real.dist_eq, sub_zero]; exact lt_of_lt_of_le hxlt (min_le_left _ _)
      have h2 := hr0 h1
      rw [Real.dist_eq, Real.exp_zero, mul_one,
        Real.exp_log (div_pos (hGpos t (by linarith [hp.hτ])) hGb_pos)] at h2
      have hGb0 : Gb ≠ 0 := ne_of_gt hGb_pos
      simpa [mul_div_cancel₀ _ hGb0] using h2
    have hylt : |I t - Ib| < ε := by
      have h1 : (1 / 2) * (I t - Ib) ^ 2 < (1 / 2) * (min ε 1) ^ 2 := by
        have : 0 ≤ (1 / p.a) * sdmPot p Gb (Real.log (G t / Gb)) :=
          mul_nonneg (by have := hp.ha; positivity) (sdmPot_nonneg hp hGb_pos _)
        have hVm : Vmax ≤ (1 / 2) * (min ε 1) ^ 2 := min_le_right _ _
        unfold sdmV at hVle
        linarith
      have hsq : (I t - Ib) ^ 2 < (min ε 1) ^ 2 := by linarith
      have habs : |I t - Ib| < min ε 1 := by
        rw [← sq_abs] at hsq
        nlinarith [abs_nonneg (I t - Ib), lt_min hε (show (0 : ℝ) < 1 by norm_num)]
      exact lt_of_lt_of_le habs (min_le_left _ _)
    exact ⟨hGlt, hylt⟩

private lemma global_attractivity {p : Params} (hp : GoodParams p) {Gb Ib : ℝ}
    (hEq : IsEquilibrium p (Gb, Ib)) (hGb_lo : p.α / 2 < Gb) (hGb_hi : Gb < p.α)
    {G I : ℝ → ℝ} (hsol : IsForwardSolution p G I) :
    Tendsto G atTop (𝓝 Gb) ∧ Tendsto I atTop (𝓝 Ib) := by
  have hGb_pos : 0 < Gb := hEq.1
  obtain ⟨hLψ_pos, _, hηK_pos, hc1_pos, hc2_pos⟩ := sdm_consts_pos hp
  obtain ⟨hGpos, _⟩ := forward_pos hp hsol
  have hxy := xy_ode hp hEq hsol
  have hx_cont : ContinuousOn (fun t => Real.log (G t / Gb)) (Set.Ici 0) :=
    fun t ht => (hxy t ht).1.continuousWithinAt
  have hy_cont : ContinuousOn (fun t => I t - Ib) (Set.Ici 0) :=
    fun t ht => (hxy t ht).2.continuousWithinAt
  obtain ⟨hV_bnd, hD_int⟩ := lyap_decrease hp hEq hGb_lo hGb_hi hsol
  let x : ℝ → ℝ := fun t => Real.log (G t / Gb)
  let y : ℝ → ℝ := fun t => I t - Ib
  let D : ℝ → ℝ := sdmD p Gb Ib G I
  let Vτ := sdmV p Gb Ib G I p.τ
  have hVτ_nn : 0 ≤ Vτ := (hV_bnd p.τ le_rfl).1
  obtain ⟨Mx, hMx_pos, hMx⟩ := sdmPot_coercive hp hGb_pos (mul_nonneg (le_of_lt hp.ha) hVτ_nn)
  have hx_bnd : ∀ t ≥ p.τ, |x t| ≤ Mx := by
    intro t ht
    apply hMx
    have hle : (1 / p.a) * sdmPot p Gb (x t) + (1 / 2) * (y t) ^ 2 +
        ∫ s in (t - p.τ)..t, (s - (t - p.τ)) * sdmH p Gb Ib G I s ≤ Vτ := (hV_bnd t ht).2
    have hy2 : 0 ≤ (1 / 2) * (y t) ^ 2 := by positivity
    have hKnn : 0 ≤ ∫ s in (t - p.τ)..t, (s - (t - p.τ)) * sdmH p Gb Ib G I s :=
      intervalIntegral.integral_nonneg (by linarith [hp.hτ]) (fun s hs => by
        apply mul_nonneg (by linarith [hs.1]); unfold sdmH; have := hp.ha; positivity)
    have h1 : (1 / p.a) * sdmPot p Gb (x t) ≤ Vτ := by linarith
    have h2 := mul_le_mul_of_nonneg_left h1 (le_of_lt hp.ha)
    have h3 : p.a * ((1 / p.a) * sdmPot p Gb (x t)) = sdmPot p Gb (x t) := by field_simp [ne_of_gt hp.ha]
    linarith
  let My : ℝ := Real.sqrt (2 * Vτ) + 1
  have hMy_pos : 0 < My := by positivity
  have hy_bnd : ∀ t ≥ p.τ, |y t| ≤ My := by
    intro t ht
    have hle : (1 / p.a) * sdmPot p Gb (x t) + (1 / 2) * (y t) ^ 2 +
        ∫ s in (t - p.τ)..t, (s - (t - p.τ)) * sdmH p Gb Ib G I s ≤ Vτ := (hV_bnd t ht).2
    have hΦnn : 0 ≤ (1 / p.a) * sdmPot p Gb (x t) :=
      mul_nonneg (by have := hp.ha; positivity) (sdmPot_nonneg hp hGb_pos _)
    have hKnn : 0 ≤ ∫ s in (t - p.τ)..t, (s - (t - p.τ)) * sdmH p Gb Ib G I s :=
      intervalIntegral.integral_nonneg (by linarith [hp.hτ]) (fun s hs => by
        apply mul_nonneg (by linarith [hs.1]); unfold sdmH; have := hp.ha; positivity)
    have h1 : (y t) ^ 2 ≤ 2 * Vτ := by linarith
    have h2 : |y t| ≤ Real.sqrt (2 * Vτ) := by
      rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_le_sqrt h1
    dsimp [My]; linarith
  have hψ_abs_le : ∀ u : ℝ, |sdmPsi p Gb u| ≤ p.d := by
    intro u; unfold sdmPsi
    have h1 : 0 < hill p.α p.γ (Gb * Real.exp u) := hill_pos hp.hα (mul_pos hGb_pos (Real.exp_pos u))
    have h2 : hill p.α p.γ (Gb * Real.exp u) < 1 := hill_lt_one hp.hα (mul_pos hGb_pos (Real.exp_pos u))
    have h3 : 0 < hill p.α p.γ Gb := hill_pos hp.hα hGb_pos
    have h4 : hill p.α p.γ Gb < 1 := hill_lt_one hp.hα hGb_pos
    rw [abs_mul, abs_of_pos hp.hd]
    have h5 : |hill p.α p.γ (Gb * Real.exp u) - hill p.α p.γ Gb| ≤ 1 := by
      rw [abs_le]; constructor <;> linarith
    nlinarith [hp.hd]
  have hφ_abs_le : ∀ u : ℝ, |u| ≤ Mx → |sdmPhi p Gb u| ≤ (p.b / Gb) * (Real.exp Mx + 1) := by
    intro u hu; unfold sdmPhi
    rw [abs_mul, abs_of_pos (div_pos hp.hb hGb_pos)]
    have h1 : Real.exp (-u) ≤ Real.exp Mx := Real.exp_le_exp.mpr (by linarith [(abs_le.mp hu).1])
    have h2 : |1 - Real.exp (-u)| ≤ Real.exp Mx + 1 := by
      rw [abs_le]; constructor <;> linarith [Real.exp_pos (-u)]
    exact mul_le_mul_of_nonneg_left h2 (le_of_lt (div_pos hp.hb hGb_pos))
  let Bx' : ℝ := (p.b / Gb) * (Real.exp Mx + 1) + p.a * My
  let By' : ℝ := p.d + p.c * My
  let LD : ℝ := sdmC1 p * (sdmLψ p * ((p.b / Gb) * (Real.exp Mx + 1)) +
    p.d * ((p.b / Gb) * Real.exp Mx)) * Bx' + sdmC2 p * (2 * My) * By'
  have hLD_nn : 0 ≤ LD := by
    have := hp.ha; have := hp.hb; have := hp.hc; have := hp.hd; positivity
  have hD_deriv_bnd : ∀ t > p.τ, ∃ d', HasDerivAt D d' t ∧ |d'| ≤ LD := by
    intro t ht
    have ht0 : 0 < t := lt_trans hp.hτ ht
    have hxd := (hxy t (le_of_lt ht0)).1.hasDerivAt (Ici_mem_nhds ht0)
    have hyd := (hxy t (le_of_lt ht0)).2.hasDerivAt (Ici_mem_nhds ht0)
    have hφd : ∀ u, HasDerivAt (sdmPhi p Gb) ((p.b / Gb) * Real.exp (-u)) u := by
      intro u
      have h1 : HasDerivAt (fun s => Real.exp (-s)) (-Real.exp (-u)) u := by
        have hneg : HasDerivAt (fun s : ℝ => -s) (-1) u := hasDerivAt_neg u
        have hex := hneg.exp
        have heq : Real.exp (-u) * -1 = -Real.exp (-u) := by ring
        rwa [heq] at hex
      have h2 := (h1.const_sub 1).const_mul (p.b / Gb)
      have heq2 : (p.b / Gb) * -(-Real.exp (-u)) = (p.b / Gb) * Real.exp (-u) := by ring
      rwa [heq2] at h2
    have hDd := (((((sdmPsi_hasDerivAt hp hGb_pos (x t)).comp t hxd).mul
      ((hφd (x t)).comp t hxd)).const_mul (sdmC1 p)).add ((hyd.pow 2).const_mul (sdmC2 p)))
    refine ⟨_, hDd, ?_⟩
    have hxt := hx_bnd t (le_of_lt ht)
    have hyt := hy_bnd t (le_of_lt ht)
    have hx' : |-sdmPhi p Gb (x t) - p.a * y t| ≤ Bx' := by
      have h1 := hφ_abs_le (x t) hxt
      have h2 : |p.a * y t| ≤ p.a * My := by
        rw [abs_mul, abs_of_pos hp.ha]; exact mul_le_mul_of_nonneg_left hyt (le_of_lt hp.ha)
      have h3 : |-sdmPhi p Gb (x t) - p.a * y t| ≤ |-sdmPhi p Gb (x t)| + |p.a * y t| := abs_sub _ _
      rw [abs_neg] at h3
      dsimp [Bx']; linarith
    have hy' : |sdmPsi p Gb (x (t - p.τ)) - p.c * y t| ≤ By' := by
      have h1 := hψ_abs_le (x (t - p.τ))
      have h2 : |p.c * y t| ≤ p.c * My := by
        rw [abs_mul, abs_of_pos hp.hc]; exact mul_le_mul_of_nonneg_left hyt (le_of_lt hp.hc)
      have h3 : |sdmPsi p Gb (x (t - p.τ)) - p.c * y t| ≤ |sdmPsi p Gb (x (t - p.τ))| + |p.c * y t| := abs_sub _ _
      dsimp [By']; linarith
    have hφ' : |(p.b / Gb) * Real.exp (-(x t))| ≤ (p.b / Gb) * Real.exp Mx := by
      rw [abs_of_pos (mul_pos (div_pos hp.hb hGb_pos) (Real.exp_pos _))]
      exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (by linarith [(abs_le.mp hxt).1]))
        (le_of_lt (div_pos hp.hb hGb_pos))
    have hBx'_nn : 0 ≤ Bx' := by have := hp.ha; have := hp.hb; positivity
    have hBy'_nn : 0 ≤ By' := by have := hp.hc; have := hp.hd; positivity
    have hterm1 : |sdmC1 p * (sdmPsi' p Gb (x t) * (-sdmPhi p Gb (x t) - p.a * y t) * sdmPhi p Gb (x t) +
        sdmPsi p Gb (x t) * ((p.b / Gb) * Real.exp (-x t) * (-sdmPhi p Gb (x t) - p.a * y t)))| ≤
        sdmC1 p * (sdmLψ p * ((p.b / Gb) * (Real.exp Mx + 1)) + p.d * ((p.b / Gb) * Real.exp Mx)) * Bx' := by
      rw [abs_mul, abs_of_pos hc1_pos]
      have hsum := abs_add_le (sdmPsi' p Gb (x t) * (-sdmPhi p Gb (x t) - p.a * y t) * sdmPhi p Gb (x t))
        (sdmPsi p Gb (x t) * ((p.b / Gb) * Real.exp (-x t) * (-sdmPhi p Gb (x t) - p.a * y t)))
      have ha1 : |sdmPsi' p Gb (x t) * (-sdmPhi p Gb (x t) - p.a * y t) * sdmPhi p Gb (x t)| ≤
          sdmLψ p * ((p.b / Gb) * (Real.exp Mx + 1)) * Bx' := by
        rw [abs_mul, abs_mul, abs_of_pos (sdmPsi'_pos hp hGb_pos _)]
        have h1 := mul_le_mul (sdmPsi'_le hp hGb_pos (x t)) hx' (abs_nonneg _) (le_of_lt hLψ_pos)
        have h2 := mul_le_mul h1 (hφ_abs_le (x t) hxt) (abs_nonneg _) (mul_nonneg (le_of_lt hLψ_pos) hBx'_nn)
        linarith
      have ha2 : |sdmPsi p Gb (x t) * ((p.b / Gb) * Real.exp (-x t) * (-sdmPhi p Gb (x t) - p.a * y t))| ≤
          p.d * ((p.b / Gb) * Real.exp Mx) * Bx' := by
        rw [abs_mul, abs_mul]
        have h1 := mul_le_mul (hψ_abs_le (x t)) hφ' (abs_nonneg _) (le_of_lt hp.hd)
        have h2 := mul_le_mul h1 hx' (abs_nonneg _) (by have := hp.hb; have := hp.hd; positivity)
        linarith
      nlinarith
    have hterm2 : |sdmC2 p * (2 * (y t) ^ (2 - 1) * (sdmPsi p Gb (x (t - p.τ)) - p.c * y t))| ≤
        sdmC2 p * (2 * My) * By' := by
      have h21 : (2 - 1 : ℕ) = 1 := rfl
      rw [h21, pow_one, abs_mul, abs_mul, abs_mul, abs_of_pos hc2_pos,
        abs_of_pos (by norm_num : (0 : ℝ) < 2)]
      have h1 : 2 * |y t| ≤ 2 * My := by linarith
      have h2 := mul_le_mul h1 hy' (abs_nonneg _) (by positivity)
      nlinarith
    have htot := abs_add_le
      (sdmC1 p * (sdmPsi' p Gb (x t) * (-sdmPhi p Gb (x t) - p.a * y t) * sdmPhi p Gb (x t) +
        sdmPsi p Gb (x t) * ((p.b / Gb) * Real.exp (-x t) * (-sdmPhi p Gb (x t) - p.a * y t))))
      (sdmC2 p * (2 * (y t) ^ (2 - 1) * (sdmPsi p Gb (x (t - p.τ)) - p.c * y t)))
    dsimp [LD]; linarith
  have hDcont_τ : ContinuousOn D (Set.Ici p.τ) := by
    dsimp [D]; unfold sdmD
    exact ((continuousOn_const.mul (((sdmPsi_cont hp hGb_pos).comp_continuousOn hx_cont).mul
      ((sdmPhi_cont p Gb).comp_continuousOn hx_cont))).add (continuousOn_const.mul (hy_cont.pow 2))).mono
      (fun s hs => le_trans (le_of_lt hp.hτ) hs)
  have hD_lip : ∀ t1 ≥ p.τ, ∀ t2 ≥ p.τ, |D t1 - D t2| ≤ LD * |t1 - t2| := by
    intro t1 ht1 t2 ht2
    rcases lt_trichotomy t1 t2 with hlt | rfl | hgt
    · obtain ⟨ξ, hξ, heq⟩ := exists_hasDerivAt_eq_slope D (deriv D) hlt
        (hDcont_τ.mono (fun s hs => le_trans ht1 hs.1))
        (fun s hs => by
          obtain ⟨d', hd', _⟩ := hD_deriv_bnd s (lt_of_le_of_lt ht1 hs.1)
          rwa [hd'.deriv])
      obtain ⟨d', hd', hdb⟩ := hD_deriv_bnd ξ (lt_of_le_of_lt ht1 hξ.1)
      rw [hd'.deriv] at heq
      have hsub : D t2 - D t1 = d' * (t2 - t1) := by
        rw [eq_div_iff (ne_of_gt (sub_pos.mpr hlt))] at heq; linarith
      rw [abs_sub_comm, hsub, abs_mul, abs_sub_comm]
      exact mul_le_mul_of_nonneg_right hdb (abs_nonneg _)
    · simp
    · obtain ⟨ξ, hξ, heq⟩ := exists_hasDerivAt_eq_slope D (deriv D) hgt
        (hDcont_τ.mono (fun s hs => le_trans ht2 hs.1))
        (fun s hs => by
          obtain ⟨d', hd', _⟩ := hD_deriv_bnd s (lt_of_le_of_lt ht2 hs.1)
          rwa [hd'.deriv])
      obtain ⟨d', hd', hdb⟩ := hD_deriv_bnd ξ (lt_of_le_of_lt ht2 hξ.1)
      rw [hd'.deriv] at heq
      have hsub : D t1 - D t2 = d' * (t1 - t2) := by
        rw [eq_div_iff (ne_of_gt (sub_pos.mpr hgt))] at heq; linarith
      rw [hsub, abs_mul]
      exact mul_le_mul_of_nonneg_right hdb (abs_nonneg _)
  have hD_tendsto : Tendsto D atTop (𝓝 0) :=
    barbalat_lipschitz
      (fun t _ => by dsimp [D]; unfold sdmD; have := sdmPsiPhi_nonneg hp hGb_pos (x t); positivity)
      hD_lip hLD_nn hD_int hDcont_τ
  have hx_tendsto : Tendsto x atTop (𝓝 0) := by
    rw [Metric.tendsto_atTop]
    intro ε hε
    let δ := min (sdmC1 p * (sdmPsi p Gb ε * sdmPhi p Gb ε))
      (sdmC1 p * (sdmPsi p Gb (-ε) * sdmPhi p Gb (-ε)))
    have hδ_pos : 0 < δ := by
      have h1 : 0 < sdmPsi p Gb ε := by rw [← sdmPsi_zero p Gb]; exact sdmPsi_strictMono hp hGb_pos hε
      have h2 : 0 < sdmPhi p Gb ε := by rw [← sdmPhi_zero p Gb]; exact sdmPhi_strictMono hp hGb_pos hε
      have h3 : sdmPsi p Gb (-ε) < 0 := by rw [← sdmPsi_zero p Gb]; exact sdmPsi_strictMono hp hGb_pos (by linarith)
      have h4 : sdmPhi p Gb (-ε) < 0 := by rw [← sdmPhi_zero p Gb]; exact sdmPhi_strictMono hp hGb_pos (by linarith)
      exact lt_min (by positivity) (mul_pos hc1_pos (mul_pos_of_neg_of_neg h3 h4))
    obtain ⟨T, hT⟩ := Metric.tendsto_atTop.mp hD_tendsto δ hδ_pos
    refine ⟨T, fun t ht => ?_⟩
    have hDt : D t < δ := by
      have h1 := hT t ht
      rw [Real.dist_eq, sub_zero, abs_of_nonneg (by dsimp [D]; unfold sdmD; have := sdmPsiPhi_nonneg hp hGb_pos (x t); positivity)] at h1
      exact h1
    have hψφt : sdmC1 p * (sdmPsi p Gb (x t) * sdmPhi p Gb (x t)) < δ := by
      dsimp [D] at hDt; unfold sdmD at hDt; nlinarith [sq_nonneg (y t)]
    rw [Real.dist_eq, sub_zero]
    by_contra hge; push Not at hge
    rcases le_total 0 (x t) with h0 | h0
    · rw [abs_of_nonneg h0] at hge
      have h1 : sdmPsi p Gb ε ≤ sdmPsi p Gb (x t) := (sdmPsi_strictMono hp hGb_pos).monotone hge
      have h2 : sdmPhi p Gb ε ≤ sdmPhi p Gb (x t) := (sdmPhi_strictMono hp hGb_pos).monotone hge
      have h3 : 0 < sdmPsi p Gb ε := by rw [← sdmPsi_zero p Gb]; exact sdmPsi_strictMono hp hGb_pos hε
      have h4 : 0 < sdmPhi p Gb ε := by rw [← sdmPhi_zero p Gb]; exact sdmPhi_strictMono hp hGb_pos hε
      have h5 : sdmC1 p * (sdmPsi p Gb ε * sdmPhi p Gb ε) ≤ sdmC1 p * (sdmPsi p Gb (x t) * sdmPhi p Gb (x t)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul h1 h2 (le_of_lt h4) (by linarith)) (le_of_lt hc1_pos)
      linarith [min_le_left (sdmC1 p * (sdmPsi p Gb ε * sdmPhi p Gb ε))
        (sdmC1 p * (sdmPsi p Gb (-ε) * sdmPhi p Gb (-ε)))]
    · rw [abs_of_nonpos h0] at hge
      have h1 : sdmPsi p Gb (x t) ≤ sdmPsi p Gb (-ε) := (sdmPsi_strictMono hp hGb_pos).monotone (by linarith)
      have h2 : sdmPhi p Gb (x t) ≤ sdmPhi p Gb (-ε) := (sdmPhi_strictMono hp hGb_pos).monotone (by linarith)
      have h3 : sdmPsi p Gb (-ε) < 0 := by rw [← sdmPsi_zero p Gb]; exact sdmPsi_strictMono hp hGb_pos (by linarith)
      have h4 : sdmPhi p Gb (-ε) < 0 := by rw [← sdmPhi_zero p Gb]; exact sdmPhi_strictMono hp hGb_pos (by linarith)
      have h5 : sdmC1 p * (sdmPsi p Gb (-ε) * sdmPhi p Gb (-ε)) ≤ sdmC1 p * (sdmPsi p Gb (x t) * sdmPhi p Gb (x t)) :=
        mul_le_mul_of_nonneg_left (by nlinarith) (le_of_lt hc1_pos)
      linarith [min_le_right (sdmC1 p * (sdmPsi p Gb ε * sdmPhi p Gb ε))
        (sdmC1 p * (sdmPsi p Gb (-ε) * sdmPhi p Gb (-ε)))]
  have hy_tendsto : Tendsto y atTop (𝓝 0) := by
    rw [Metric.tendsto_atTop]
    intro ε hε
    obtain ⟨T, hT⟩ := Metric.tendsto_atTop.mp hD_tendsto (sdmC2 p * ε ^ 2) (by positivity)
    refine ⟨T, fun t ht => ?_⟩
    have hDt : D t < sdmC2 p * ε ^ 2 := by
      have h1 := hT t ht
      rw [Real.dist_eq, sub_zero, abs_of_nonneg (by dsimp [D]; unfold sdmD; have := sdmPsiPhi_nonneg hp hGb_pos (x t); positivity)] at h1
      exact h1
    have hy2 : (y t) ^ 2 < ε ^ 2 := by
      have : sdmC2 p * (y t) ^ 2 < sdmC2 p * ε ^ 2 := by
        dsimp [D] at hDt; unfold sdmD at hDt; nlinarith [sdmPsiPhi_nonneg hp hGb_pos (x t)]
      exact lt_of_mul_lt_mul_left this (le_of_lt hc2_pos)
    rw [Real.dist_eq, sub_zero]
    rw [← sq_abs] at hy2
    nlinarith [abs_nonneg (y t)]
  constructor
  · have hG_eq : ∀ᶠ t in atTop, Gb * Real.exp (x t) = G t := by
      filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
      dsimp [x]
      rw [Real.exp_log (div_pos (hGpos t (by linarith [hp.hτ])) hGb_pos)]
      field_simp [ne_of_gt hGb_pos]
    have h1 : Tendsto (fun t => Gb * Real.exp (x t)) atTop (𝓝 (Gb * Real.exp 0)) :=
      (continuous_const.mul Real.continuous_exp).continuousAt.tendsto.comp hx_tendsto
    rw [Real.exp_zero, mul_one] at h1
    exact h1.congr' hG_eq
  · have h1 : Tendsto (fun t => y t + Ib) atTop (𝓝 (0 + Ib)) :=
      hy_tendsto.add tendsto_const_nhds
    simpa [y] using h1

private theorem gas_of_good {p : Params} (hp : GoodParams p) :
    GloballyAsymptoticallyStable p := by
  obtain ⟨⟨Gb, Ib⟩, hEq, hGb_lo, hGb_hi, hUniq⟩ := exists_unique_equilibrium hp
  exact ⟨(Gb, Ib), hEq, hUniq, lyap_stability hp hEq hGb_lo hGb_hi,
    fun G I hsol => global_attractivity hp hEq hGb_lo hGb_hi hsol⟩

private lemma hasDerivWithinAt_Ici_zero_of_continuousOn_hasDerivAt {f g : ℝ → ℝ}
    (hf : ContinuousOn f (Set.Ici 0))
    (hderiv : ∀ t : ℝ, 0 < t → HasDerivAt f (g t) t)
    (hg : ContinuousWithinAt g (Set.Ici 0) 0) :
    HasDerivWithinAt f (g 0) (Set.Ici 0) 0 := by
  rw [hasDerivWithinAt_iff_tendsto_slope]
  rw [Metric.tendsto_nhdsWithin_nhds]
  intro ε hε
  obtain ⟨δ, hδ, hδ_spec⟩ := Metric.continuousWithinAt_iff.mp hg ε hε
  refine ⟨δ, hδ, fun t ht htd => ?_⟩
  have ht_pos : 0 < t := lt_of_le_of_ne ht.1 (Ne.symm (Set.mem_singleton_iff.not.mp ht.2))
  have hcont : ContinuousOn f (Set.Icc 0 t) := hf.mono (fun x hx => hx.1)
  have hdiff : DifferentiableOn ℝ f (Set.Ioo 0 t) :=
    fun x hx => (hderiv x hx.1).differentiableAt.differentiableWithinAt
  obtain ⟨c, hc, hslope⟩ := exists_deriv_eq_slope f ht_pos hcont hdiff
  have hc_deriv : deriv f c = g c := (hderiv c hc.1).deriv
  rw [slope_def_field, ← hslope, hc_deriv]
  apply hδ_spec (le_of_lt hc.1)
  rw [Real.dist_eq, sub_zero, abs_of_pos hc.1]
  rw [Real.dist_eq, sub_zero, abs_of_pos ht_pos] at htd
  exact lt_trans hc.2 htd

private lemma isForwardSolution_of_isSolution {p : Params} (hp : GoodParams p) {G I : ℝ → ℝ}
    (hsol : IsSolution p.a p.b p.c p.d p.e p.α p.γ p.τ G I) :
    IsForwardSolution p G I := by
  obtain ⟨hGcont, hIcont, hpos, hGderiv, hIderiv⟩ := hsol
  have h0_mem : (0 : ℝ) ∈ Set.Icc (-p.τ) 0 := ⟨by linarith [hp.hτ], le_rfl⟩
  have hIci_sub : Set.Ici (0 : ℝ) ⊆ Set.Ici (-p.τ) := fun s hs => by
    have : (0 : ℝ) ≤ s := hs
    show -p.τ ≤ s
    linarith [hp.hτ]
  have hGcont0 : ContinuousOn G (Set.Ici 0) := hGcont.mono hIci_sub
  have hIcont0 : ContinuousOn I (Set.Ici 0) := hIcont.mono hIci_sub
  refine ⟨hGcont.mono (fun s hs => hs.1), fun s hs => (hpos s hs).1, (hpos 0 h0_mem).2, ?_⟩
  intro t ht
  rcases eq_or_lt_of_le ht with rfl | ht_pos
  · constructor
    · refine hasDerivWithinAt_Ici_zero_of_continuousOn_hasDerivAt hGcont0 hGderiv ?_
      have hG0 : ContinuousWithinAt G (Set.Ici 0) 0 := hGcont0 0 (Set.mem_Ici.mpr le_rfl)
      have hI0 : ContinuousWithinAt I (Set.Ici 0) 0 := hIcont0 0 (Set.mem_Ici.mpr le_rfl)
      exact ((continuousWithinAt_const.sub (continuousWithinAt_const.mul hG0)).sub
        ((continuousWithinAt_const.mul hG0).mul hI0))
    · refine hasDerivWithinAt_Ici_zero_of_continuousOn_hasDerivAt hIcont0 hIderiv ?_
      have hI0 : ContinuousWithinAt I (Set.Ici 0) 0 := hIcont0 0 (Set.mem_Ici.mpr le_rfl)
      have hshift_cont : ContinuousWithinAt (fun s : ℝ => G (s - p.τ)) (Set.Ici 0) 0 := by
        have h1 : ContinuousWithinAt (fun s : ℝ => s - p.τ) (Set.Ici 0) 0 :=
          (continuous_id.sub continuous_const).continuousWithinAt
        have h2 : ContinuousWithinAt G (Set.Ici (-p.τ)) ((fun s : ℝ => s - p.τ) 0) :=
          hGcont (0 - p.τ) (Set.mem_Ici.mpr (by linarith))
        exact h2.comp (f := fun s : ℝ => s - p.τ) h1 (fun s hs =>
          Set.mem_Ici.mpr (by have : (0 : ℝ) ≤ s := hs; linarith))
      have hhill_cont : ContinuousWithinAt (fun s : ℝ => hill p.α p.γ (G (s - p.τ))) (Set.Ici 0) 0 :=
        (hill_continuous hp.hα (by linarith [hp.hγ])).continuousAt.comp_continuousWithinAt hshift_cont
      exact (continuousWithinAt_const.mul hhill_cont).sub (continuousWithinAt_const.mul hI0)
  · exact ⟨(hGderiv t ht_pos).hasDerivWithinAt, (hIderiv t ht_pos).hasDerivWithinAt⟩

private theorem gasAtFittedParameters_of_good {p : Params} (hp : GoodParams p) :
    GASAtFittedParameters p.a p.b p.c p.d p.e p.α p.γ p.τ := by
  obtain ⟨eq, hEq, hUniq, hStab, hAttr⟩ := gas_of_good hp
  have h0_mem : (0 : ℝ) ∈ Set.Icc (-p.τ) 0 := ⟨by linarith [hp.hτ], le_rfl⟩
  refine ⟨⟨eq, hEq, hUniq⟩, ?_⟩
  intro GbIb hGbIb
  have hEqSame : GbIb = eq := hUniq GbIb hGbIb
  subst hEqSame
  refine ⟨?_, ?_⟩
  · intro ε hε
    obtain ⟨δ, hδ, hδ_spec⟩ := hStab ε hε
    refine ⟨δ, hδ, fun G I hsol hinit t ht => ?_⟩
    exact hδ_spec G I (isForwardSolution_of_isSolution hp hsol)
      (fun s hs => (hinit s hs).1) (hinit 0 h0_mem).2 t ht
  · intro G I hsol
    exact hAttr G I (isForwardSolution_of_isSolution hp hsol)

theorem proof :
    GASAtFittedParameters
      (369212 / 1000000000 : ℝ) (124217 / 100000 : ℝ) (18146 / 100000 : ℝ)
      (189992 / 10000 : ℝ) (10081 / 10000000000 : ℝ) (102628 / 1000 : ℝ)
      (331137 / 100000 : ℝ) (101688 / 10000 : ℝ) ∧
    GASAtFittedParameters
      (637576 / 10000000000 : ℝ) (246901 / 1000000 : ℝ) (9 / 100 : ℝ)
      (323333 / 10000 : ℝ) (1 / 20000 : ℝ) (160 : ℝ)
      (16 / 5 : ℝ) (85 / 4 : ℝ) :=
  ⟨gasAtFittedParameters_of_good subject7_good, gasAtFittedParameters_of_good subject27_good⟩

end Bio.glucose_insulin_sdm_global_stability

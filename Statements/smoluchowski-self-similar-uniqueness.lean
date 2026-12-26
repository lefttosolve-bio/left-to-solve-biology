import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Smoluchowski profiles for the mixed square-root kernel

This is a statement proposal for the first concrete kernel of the problem.
The last declaration asks for uniqueness. Two unconditional implications of
the profile equation, `number_window` and `absolutelyContinuous`, are proved
before that declaration. Neither depends on an answer to the question.

## Convention

The cluster number measure is ν. We prescribe mass ∫ x dν = M > 0, fix
similarity speed one and use the conservative flux equation. In density form
this reads, for almost every t > 0,

    t² f(t) = ∫_{0 < x < t < x+y} x K(x,y) f(x) f(y) dx dy.

Integrating against h and interchanging nonnegative integrals gives the
first leg of `cost`. Averaging the two orders of the pair gives exactly the
displayed weak formulation. Conversely indicators recover the flux measure.
Testing on Lebesgue null sets shows that ν has no singular part, as proved
below. Equality of measures ignores changes on null sets. Both the support
condition and the fixed speed are important. We do not assume a density,
a finite number of clusters, any inverse moments, or a decay rate.

## Bound

* Test with t^(-3/2) above a positive cutoff. Pairs above the cutoff
  alone control the tail count. First-moment finiteness makes cancellation
  legitimate there. Send the cutoff to zero, then test with t^(-2).
* Write a = √x and b = √y. The balances for t^(-5/2) and t^(-3)
  successively supply integrable inverse powers and the pair means of J
  and W. Use a quadratic majorant for `half` with an affine parameter in
  Q = 1/a + 1/b. Elimination gives the cubic in `cubic_bound`.
* For the other side, factor two pointwise remainders by K - 2, use
  `coeff_product` to certify a quadratic form, and integrate. This gives
  the quadratic in `quadratic_bound`. All endpoints are exact rationals.

Related work on this problem includes PRs 90 and 1169 and mettavector's
desk notes 14778, 14787 and 14797. The latter reports 1/2 < N < 1.
The count estimate below narrows that interval. It does not identify the
profile or give a convergence theorem.
-/

open MeasureTheory Set Filter
open scoped ENNReal

namespace Bio.smoluchowski_self_similar_uniqueness
noncomputable section

/-- The degree-zero kernel on strictly positive sizes. -/
def kernel (x y : ℝ) : ℝ := (x + y) / (Real.sqrt x * Real.sqrt y)

/-- Symmetrized contribution of a collision to flux tested against h. -/
def cost (h : ℝ → ℝ) (x y : ℝ) : ℝ :=
  kernel x y / 2 *
    (x * (∫ t in x..(x+y), h t) + y * (∫ t in y..(x+y), h t))

/-- Weak conservative flux at unit speed. The number measure is supported
on positive sizes. Only its first moment is prescribed a priori. -/
structure IsProfile (M : ℝ) (ν : Measure ℝ) : Prop where
  pos : ∀ᵐ x ∂ν, 0 < x
  mass : (∫⁻ x, ENNReal.ofReal x ∂ν) = ENNReal.ofReal M
  flux : ∀ h : ℝ → ℝ, Measurable h → (∀ t, 0 < t → 0 ≤ h t) →
    (∀ a b : ℝ, 0 < a → a ≤ b → IntervalIntegrable h volume a b) →
    (∫⁻ x, ENNReal.ofReal (x^2 * h x) ∂ν) =
      ∫⁻ x, ∫⁻ y, ENNReal.ofReal (cost h x y) ∂ν ∂ν

/-- The symmetric cost after testing at exponent −3/2. -/
def half (a b : ℝ) : ℝ :=
  2 * (a^2 + b^2) / (a + b + Real.sqrt (a^2 + b^2))

theorem half_ge {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    (2 - Real.sqrt 2) * (a + b) ≤ half a b := by
  let c := Real.sqrt (a^2+b^2)
  have hc : 0 ≤ c := Real.sqrt_nonneg _
  have hc2 : c^2 = a^2+b^2 := Real.sq_sqrt (by positivity)
  have hr := Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)
  have hd : 0 < 2 - Real.sqrt 2 := by nlinarith
  have h : 0 ≤ Real.sqrt 2 * c - (a+b) := by
    have hs : (Real.sqrt 2 * c)^2 = 2*(a^2+b^2) := by rw [mul_pow,hr,hc2]
    nlinarith [sq_nonneg (a-b), Real.sqrt_nonneg 2, mul_nonneg (Real.sqrt_nonneg 2) hc]
  unfold half
  apply (le_div_iff₀ (by positivity)).2
  change _ * (a + b + c) ≤ _
  have he : 2*(a^2+b^2) - (2-Real.sqrt 2)*(a+b)*(a+b+c) =
      (Real.sqrt 2 * c - (a+b)) * (Real.sqrt 2 * c + (2-Real.sqrt 2)*(a+b)) := by
    rw [← hc2]
    ring_nf
    rw [hr]
    ring
  exact sub_nonneg.mp (he.symm ▸ (show 0 ≤ (Real.sqrt 2 * c - (a+b)) *
    (Real.sqrt 2 * c + (2-Real.sqrt 2)*(a+b)) from mul_nonneg h (by positivity)))

theorem half_tangent {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (t : ℝ) :
    half a b + 3/2*t ≤ (a+b) + 3/8*t^2*(a⁻¹ + b⁻¹) := by
  let c := Real.sqrt (a^2+b^2)
  have hc : 0 ≤ c := Real.sqrt_nonneg _
  have hc2 : c^2 = a^2+b^2 := Real.sq_sqrt (by positivity)
  have h : half a b + 3/2*(a*b)/(a+b) ≤ a+b := by
    unfold half
    change 2 * (a^2+b^2) / (a+b+c) + _ ≤ _
    rw [div_add_div _ _ (by positivity : a+b+c ≠ 0) (by positivity : a+b ≠ 0)]
    apply (div_le_iff₀ (by positivity)).2
    have ht : 0 ≤ ((a+b)-c)^2 * (a+b+3*c) := by positivity
    have eq : ((a+b)-c)^2 * (a+b+3*c) =
        4*((a+b)*((a+b+c)*(a+b)) - (2*(a^2+b^2)*(a+b)+(a+b+c)*(3/2*(a*b)))) := by
      have h3 : c^3 = (a^2+b^2)*c := by rw [pow_succ,hc2]
      ring_nf
      rw [h3,hc2]
      ring
    nlinarith only [ht,eq]
  have ht : 0 ≤ 3*(t*(a+b)-2*a*b)^2/(8*a*b*(a+b)) := by positivity
  have eq : 3*(t*(a+b)-2*a*b)^2/(8*a*b*(a+b)) =
      3/2*(a*b)/(a+b) + 3/8*t^2*(a⁻¹ + b⁻¹) - 3/2*t := by
    field_simp
    ring
  linarith only [eq,ht,h]

/-- Test above a lower cutoff so the calculation requires no integrability at zero. -/
def test (r L : ℝ) : ℝ → ℝ := (Ioi L).indicator (fun t : ℝ => t ^ r)

theorem test_flux {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) (r L : ℝ) :
    (∫⁻ x, ENNReal.ofReal (x^2 * test r L x) ∂ν) =
      ∫⁻ x, ∫⁻ y, ENNReal.ofReal (cost (test r L) x y) ∂ν ∂ν := by
  apply p.flux
  · exact (measurable_id.pow_const r).indicator measurableSet_Ioi
  · intro t ht
    unfold test
    by_cases h : t ∈ Ioi L
    · rw [indicator_of_mem h]
      exact Real.rpow_nonneg ht.le _
    · rw [indicator_of_notMem h]
  · intro a b ha hab
    rw [intervalIntegrable_iff_integrableOn_Ioc_of_le hab]
    have hc : ContinuousOn (fun t : ℝ => t ^ r) (uIcc a b) := by
      rw [uIcc_of_le hab]
      exact continuousOn_id.rpow_const (fun t ht => Or.inl (ha.trans_le ht.1).ne')
    exact ((intervalIntegrable_iff_integrableOn_Ioc_of_le hab).mp
      hc.intervalIntegrable).indicator measurableSet_Ioi

theorem test_integral {x z L r : ℝ} (hx : 0 < x) (hl : L < x) (hz : x ≤ z) (hr : r ≠ -1) :
    (∫ t in x..z, test r L t) = (z ^ (r+1) - x ^ (r+1))/(r+1) := by
  have h0 : (0 : ℝ) ∉ uIcc x z := by
    rw [uIcc_of_le hz]
    exact fun h => (not_le.mpr hx) h.1
  rw [← integral_rpow (Or.inr ⟨hr,h0⟩)]
  apply intervalIntegral.integral_congr
  rw [uIcc_of_le hz]
  intro t ht
  exact indicator_of_mem (show t ∈ Ioi L from hl.trans_le ht.1) _

theorem half_integral {x z L : ℝ} (hx : 0 < x) (hl : L < x) (hz : x ≤ z) :
    (∫ t in x..z, test (-3/2) L t) = 2*((Real.sqrt x)⁻¹ - (Real.sqrt z)⁻¹) := by
  rw [test_integral hx hl hz (by norm_num), show (-3/2:ℝ)+1 = -(1/2) by norm_num,
    Real.rpow_neg hx.le, Real.rpow_neg (hx.le.trans hz), ← Real.sqrt_eq_rpow,
    ← Real.sqrt_eq_rpow]
  ring

theorem half_cost {x y L : ℝ} (hx : 0 < x) (hy : 0 < y) (hxL : L < x) (hyL : L < y) :
    cost (test (-3/2) L) x y = half (Real.sqrt x) (Real.sqrt y) := by
  unfold cost kernel half
  rw [half_integral hx hxL (le_add_of_nonneg_right hy.le),
    half_integral hy hyL (le_add_of_nonneg_left hx.le),Real.sq_sqrt hx.le,Real.sq_sqrt hy.le]
  have a := Real.sqrt_pos_of_pos hx
  have b := Real.sqrt_pos_of_pos hy
  have c := Real.sqrt_pos_of_pos (add_pos hx hy)
  have simplify : x * (2*((Real.sqrt x)⁻¹ - (Real.sqrt (x+y))⁻¹)) +
      y * (2*((Real.sqrt y)⁻¹ - (Real.sqrt (x+y))⁻¹)) =
      2*(Real.sqrt x + Real.sqrt y - Real.sqrt (x+y)) := by
    have h1 : x * (Real.sqrt x)⁻¹ = Real.sqrt x := by
      field_simp
      exact (Real.sq_sqrt hx.le).symm
    have h2 : y * (Real.sqrt y)⁻¹ = Real.sqrt y := by
      field_simp
      exact (Real.sq_sqrt hy.le).symm
    have h3 : (x+y) * (Real.sqrt (x+y))⁻¹ = Real.sqrt (x+y) := by
      field_simp
      exact (Real.sq_sqrt (add_pos hx hy).le).symm
    linarith only [h1,h2,h3]
  rw [simplify]
  have h4 : (Real.sqrt x + Real.sqrt y - Real.sqrt (x+y)) *
      (Real.sqrt x + Real.sqrt y + Real.sqrt (x+y)) = 2 * (Real.sqrt x * Real.sqrt y) := by
    nlinarith only [Real.sq_sqrt hx.le,Real.sq_sqrt hy.le,Real.sq_sqrt (add_pos hx hy).le]
  apply (eq_div_iff (by positivity)).2
  rw [mul_assoc, mul_assoc, h4]
  field_simp

theorem number_cost {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    cost (test (-2) 0) x y =
      (Real.sqrt x * (Real.sqrt y)⁻¹ + (Real.sqrt x)⁻¹ * Real.sqrt y)/2 := by
  unfold cost kernel
  rw [test_integral hx hx (le_add_of_nonneg_right hy.le) (by norm_num),
    test_integral hy hy (le_add_of_nonneg_left hx.le) (by norm_num),
    show (-2:ℝ)+1 = -1 by norm_num, Real.rpow_neg_one,Real.rpow_neg_one,Real.rpow_neg_one]
  have a := Real.sqrt_pos_of_pos hx
  have b := Real.sqrt_pos_of_pos hy
  have c := add_pos hx hy
  have h : x * (((x+y)⁻¹-x⁻¹)/(-1)) + y * (((x+y)⁻¹-y⁻¹)/(-1)) = 1 := by
    field_simp
    ring
  rw [h,mul_one]
  field_simp
  nlinarith only [Real.sq_sqrt hx.le,Real.sq_sqrt hy.le]

theorem power_test {x L r : ℝ} (hx : 0 < x) (hL : L < x) :
    x^2 * test r L x = x ^ (2+r) := by
  unfold test
  rw [indicator_of_mem (show x ∈ Ioi L from hL),Real.rpow_add hx]
  norm_num

def up (x : ℝ) : ℝ≥0∞ := ENNReal.ofReal (Real.sqrt x)
def down (x : ℝ) : ℝ≥0∞ := ENNReal.ofReal (Real.sqrt x)⁻¹
def A (ν : Measure ℝ) : ℝ≥0∞ := ∫⁻ x, up x ∂ν
def B (ν : Measure ℝ) : ℝ≥0∞ := ∫⁻ x, down x ∂ν

theorem up_meas : Measurable up := measurable_id.sqrt.ennreal_ofReal
theorem down_meas : Measurable down := measurable_id.sqrt.inv.ennreal_ofReal

theorem pair_sum (ν : Measure ℝ) (f : ℝ → ℝ≥0∞) (hf : Measurable f) (k : ℝ≥0∞) :
    (∫⁻ x, ∫⁻ y, k * (f x + f y) ∂ν ∂ν) =
      k * (2 * (∫⁻ x, f x ∂ν) * ν univ) := by
  have h (x : ℝ) : (∫⁻ y, k * (f x + f y) ∂ν) =
      k * (f x * ν univ + ∫⁻ y, f y ∂ν) := by
    rw [lintegral_const_mul (f := fun y => f x + f y) k (measurable_const.add hf),
      lintegral_add_left measurable_const, lintegral_const]
  simp_rw [h]
  rw [lintegral_const_mul (f := fun x => f x * ν univ + ∫⁻ y, f y ∂ν) k ((hf.mul_const _).add measurable_const),
    lintegral_add_left (hf.mul_const _),lintegral_mul_const _ hf,lintegral_const]
  ring

theorem half_test {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) (L : ℝ) :
    A (ν.restrict (Ioi L)) =
      ∫⁻ x, ∫⁻ y, ENNReal.ofReal (cost (test (-3/2) L) x y) ∂ν ∂ν := by
  rw [← test_flux p, A, ← lintegral_indicator measurableSet_Ioi]
  apply lintegral_congr_ae
  filter_upwards [p.pos] with x hx
  by_cases h : x ∈ Ioi L
  · rw [indicator_of_mem h, power_test hx h, show (2:ℝ) + -3/2 = 1/2 by norm_num,
      ← Real.sqrt_eq_rpow]
    rfl
  · simp [test, indicator_of_notMem h]

theorem full_half {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) :
    A ν = ∫⁻ x, ∫⁻ y, ENNReal.ofReal (half (Real.sqrt x) (Real.sqrt y)) ∂ν ∂ν := by
  have e : Ioi (0:ℝ) =ᵐ[ν] univ := by
    filter_upwards [p.pos] with x hx
    exact propext ⟨fun _ => True.intro,fun _ => hx⟩
  have h := half_test p 0
  rw [Measure.restrict_congr_set e,Measure.restrict_univ] at h
  rw [h]
  apply lintegral_congr_ae
  filter_upwards [p.pos] with x hx
  apply lintegral_congr_ae
  filter_upwards [p.pos] with y hy
  rw [half_cost hx hy hx hy]

theorem full_number {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) :
    ν univ = A ν * B ν := by
  have e : (∫⁻ x, ENNReal.ofReal (x^2 * test (-2) 0 x) ∂ν) = ν univ := by
    rw [← lintegral_one]
    apply lintegral_congr_ae
    filter_upwards [p.pos] with x hx
    rw [power_test hx hx]
    norm_num
  rw [← e, test_flux p]
  let k := ENNReal.ofReal (1/2)
  have h (x : ℝ) (hx : 0 < x) :
      (∫⁻ y, ENNReal.ofReal (cost (test (-2) 0) x y) ∂ν) =
        k * (up x * B ν + down x * A ν) := by
    calc
      _ = ∫⁻ y, k * (up x * down y + down x * up y) ∂ν := by
        apply lintegral_congr_ae
        filter_upwards [p.pos] with y hy
        rw [number_cost hx hy, show ∀ t : ℝ, t/2 = 1/2*t from fun t => by ring,
          ENNReal.ofReal_mul (by norm_num), ENNReal.ofReal_add (by positivity) (by positivity),
          ENNReal.ofReal_mul (by positivity),ENNReal.ofReal_mul (by positivity)]
        rfl
      _ = _ := by
        rw [lintegral_const_mul (f := fun y => up x * down y + down x * up y) k ((measurable_const.mul down_meas).add (measurable_const.mul up_meas)),
          lintegral_add_left (f := fun y => up x * down y) (measurable_const.mul down_meas),
          lintegral_const_mul _ down_meas,lintegral_const_mul _ up_meas]
        rfl
  rw [lintegral_congr_ae (p.pos.mono h)]
  rw [lintegral_const_mul (f := fun x => up x * B ν + down x * A ν) k ((up_meas.mul_const _).add (down_meas.mul_const _)),
    lintegral_add_left (up_meas.mul_const _),lintegral_mul_const _ up_meas,
    lintegral_mul_const _ down_meas]
  change k * (A ν * B ν + B ν * A ν) = _
  have hk : k + k = 1 := by
    unfold k
    rw [← ENNReal.ofReal_add (by norm_num) (by norm_num)]
    norm_num
  rw [mul_comm (B ν),mul_add,← add_mul,hk,one_mul]

theorem tail_half_finite {M L : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) (hL : 0 < L) :
    A (ν.restrict (Ioi L)) ≠ ⊤ := by
  have h : up L * A (ν.restrict (Ioi L)) ≤ ENNReal.ofReal M := by
    rw [A,← lintegral_const_mul _ up_meas, ← p.mass]
    refine le_trans ?_ (setLIntegral_le_lintegral (Ioi L) (fun x => ENNReal.ofReal x))
    apply lintegral_mono_ae
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    have ht : L ≤ x := le_of_lt hx
    unfold up
    rw [← ENNReal.ofReal_mul (Real.sqrt_nonneg _)]
    apply ENNReal.ofReal_le_ofReal
    simpa only [Real.mul_self_sqrt (hL.le.trans ht)] using
      mul_le_mul_of_nonneg_right (Real.sqrt_le_sqrt ht) (Real.sqrt_nonneg x)
  exact fun ht => (lt_of_le_of_lt h ENNReal.ofReal_lt_top).ne
    (ENNReal.mul_eq_top.mpr (Or.inl ⟨(ENNReal.ofReal_pos.mpr (Real.sqrt_pos_of_pos hL)).ne',ht⟩))

theorem half_pos {ν : Measure ℝ} (hp : ∀ᵐ x ∂ν, 0 < x) (hn : 0 < ν univ) : 0 < A ν := by
  rw [A, lintegral_pos_iff_support up_meas]
  have e : Function.support up =ᵐ[ν] univ := by
    filter_upwards [hp] with x hx
    exact propext ⟨fun _ => True.intro, fun _ =>
      (ENNReal.ofReal_pos.mpr (Real.sqrt_pos_of_pos hx)).ne'⟩
  rwa [measure_congr e]

/-- Both participants above a cutoff already give a lower bound
for the whole tested flux. No global moment has been canceled. -/
theorem tail_bound {M L : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) (hL : 0 < L) :
    ν (Ioi L) ≤ ENNReal.ofReal ((2+Real.sqrt 2)/4) := by
  let η := ν.restrict (Ioi L)
  have hn : η univ = ν (Ioi L) := by simp [η]
  rw [← hn]
  by_cases hz : η univ = 0
  · rw [hz]
    exact zero_le
  have hm : ∀ᵐ x ∂η, L < x := ae_restrict_mem measurableSet_Ioi
  have ha := half_pos (hm.mono (fun x hx => hL.trans hx)) (pos_of_ne_zero hz)
  have ha' : A η ≠ ⊤ := tail_half_finite p hL
  have rd : 0 < 2 - Real.sqrt 2 := by
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)]
  let k := ENNReal.ofReal (2-Real.sqrt 2)
  have key : k * (2 * A η * η univ) ≤ A η := by
    calc
      _ = ∫⁻ x, ∫⁻ y, k * (up x + up y) ∂η ∂η := (pair_sum η up up_meas k).symm
      _ ≤ ∫⁻ x, ∫⁻ y, ENNReal.ofReal (cost (test (-3/2) L) x y) ∂η ∂η := by
        apply lintegral_mono_ae
        filter_upwards [hm] with x hx
        apply lintegral_mono_ae
        filter_upwards [hm] with y hy
        rw [half_cost (hL.trans hx) (hL.trans hy) hx hy]
        unfold k up
        rw [← ENNReal.ofReal_add (Real.sqrt_nonneg _) (Real.sqrt_nonneg _),
          ← ENNReal.ofReal_mul rd.le]
        exact ENNReal.ofReal_le_ofReal (half_ge (Real.sqrt_pos_of_pos (hL.trans hx))
          (Real.sqrt_pos_of_pos (hL.trans hy)))
      _ ≤ ∫⁻ x, ∫⁻ y, ENNReal.ofReal (cost (test (-3/2) L) x y) ∂ν ∂ν := by
        refine le_trans ?_ (setLIntegral_le_lintegral (Ioi L) _)
        exact lintegral_mono (fun x => setLIntegral_le_lintegral (Ioi L) _)
      _ = A η := (half_test p L).symm
  have hk : k * 2 * ENNReal.ofReal ((2+Real.sqrt 2)/4) = 1 := by
    unfold k
    rw [← ENNReal.ofReal_ofNat (n := 2), ← ENNReal.ofReal_mul rd.le,
      ← ENNReal.ofReal_mul (by positivity)]
    have he : (2-Real.sqrt 2)*2*((2+Real.sqrt 2)/4) = 1 := by
      nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)]
    rw [he, ENNReal.ofReal_one]
  have kn : k ≠ 0 := (ENNReal.ofReal_pos.mpr rd).ne'
  apply (ENNReal.mul_le_mul_iff_right (mul_ne_zero kn (by norm_num : (2:ℝ≥0∞) ≠ 0))
    (ENNReal.mul_ne_top ENNReal.ofReal_ne_top (by norm_num))).mp
  rw [hk]
  apply (ENNReal.mul_le_mul_iff_right ha.ne' ha').mp
  rw [mul_one]
  convert key using 1
  ring

theorem count_upper {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) :
    ν univ ≤ ENNReal.ofReal ((2 + Real.sqrt 2) / 4) := by
  let S (n : ℕ) := Ioi (1 / ((n:ℝ)+1))
  have hm : Monotone S := by
    intro i j hij x hx
    have h : (i:ℝ) ≤ (j:ℝ) := by exact_mod_cast hij
    exact lt_of_le_of_lt (one_div_le_one_div_of_le (by positivity) (add_le_add_left h 1)) hx
  have e : (⋃ n, S n) =ᵐ[ν] univ := by
    filter_upwards [p.pos] with x hx
    obtain ⟨i,hi⟩ := exists_nat_one_div_lt hx
    exact propext ⟨fun _ => True.intro, fun _ => mem_iUnion.mpr ⟨i,hi⟩⟩
  rw [← measure_congr e,hm.measure_iUnion]
  exact iSup_le fun n => tail_bound p (by positivity)

/-- Integrate the supporting inequality, using only nonnegative terms.
The free parameter t is chosen after integration. -/
theorem integrated_tangent {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) {t : ℝ} (ht : 0 ≤ t) :
    A ν + ENNReal.ofReal (3/2*t) * ν univ * ν univ ≤
    2 * A ν * ν univ + ENNReal.ofReal (3/8*t^2) * (2 * B ν * ν univ) := by
  let D := ENNReal.ofReal (3/2*t)
  let E := ENNReal.ofReal (3/8*t^2)
  let H (x y : ℝ) := ENNReal.ofReal (half (Real.sqrt x) (Real.sqrt y))
  have he (x : ℝ) : (∫⁻ y, (up x + up y) + E * (down x + down y) ∂ν) =
      (up x * ν univ + A ν) + E * (down x * ν univ + B ν) := by
    rw [lintegral_add_left (f := fun y => up x + up y) (measurable_const.add up_meas),
      lintegral_add_left measurable_const, lintegral_const,
      lintegral_const_mul (f := fun y => down x + down y) E (measurable_const.add down_meas),
      lintegral_add_left measurable_const,lintegral_const]
    rfl
  calc
    _ = ∫⁻ x, ∫⁻ y, H x y + D ∂ν ∂ν := by
      simp_rw [lintegral_add_right _ measurable_const,lintegral_const]
      rw [full_half p]
    _ ≤ ∫⁻ x, ∫⁻ y, (up x + up y) + E * (down x + down y) ∂ν ∂ν := by
      apply lintegral_mono_ae
      filter_upwards [p.pos] with x hx
      apply lintegral_mono_ae
      filter_upwards [p.pos] with y hy
      have a := Real.sqrt_pos_of_pos hx
      have b := Real.sqrt_pos_of_pos hy
      have hh : 0 ≤ half (Real.sqrt x) (Real.sqrt y) := by unfold half; positivity
      unfold H up down D E
      rw [← ENNReal.ofReal_add hh (by positivity),← ENNReal.ofReal_add a.le b.le,
        ← ENNReal.ofReal_add (inv_nonneg.mpr a.le) (inv_nonneg.mpr b.le),
        ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_add (by positivity) (by positivity)]
      exact ENNReal.ofReal_le_ofReal (half_tangent a b t)
    _ = _ := by
      simp_rw [he]
      rw [lintegral_add_left (f := fun x => up x * ν univ + A ν)
        ((up_meas.mul_const _).add measurable_const),
        lintegral_add_left (up_meas.mul_const _),lintegral_mul_const _ up_meas,lintegral_const,
        lintegral_const_mul (f := fun x => down x * ν univ + B ν) E
          ((down_meas.mul_const _).add measurable_const),
        lintegral_add_left (down_meas.mul_const _),lintegral_mul_const _ down_meas,lintegral_const]
      unfold A B E
      ring

theorem count_finite {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) : ν univ ≠ ⊤ :=
  (lt_of_le_of_lt (count_upper p) ENNReal.ofReal_lt_top).ne

theorem count_pos {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) (hm : 0 < M) :
    0 < ν univ := by
  have e := ENNReal.ofReal_pos.mpr hm
  rw [← p.mass,lintegral_pos_iff_support (f := fun x : ℝ => ENNReal.ofReal x) measurable_id.ennreal_ofReal] at e
  exact e.trans_le (measure_mono (subset_univ _))

theorem A_finite {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) : A ν ≠ ⊤ := by
  have h : A ν ≤ ENNReal.ofReal M + ν univ := by
    rw [← p.mass,← lintegral_one,← lintegral_add_right _ measurable_const]
    apply lintegral_mono_ae
    filter_upwards [p.pos] with x hx
    change ENNReal.ofReal (Real.sqrt x) ≤ ENNReal.ofReal x + 1
    rw [← ENNReal.ofReal_one, ← ENNReal.ofReal_add hx.le zero_le_one]
    exact ENNReal.ofReal_le_ofReal (by nlinarith [Real.sq_sqrt hx.le])
  exact ne_top_of_le_ne_top (ENNReal.add_ne_top.mpr ⟨ENNReal.ofReal_ne_top,count_finite p⟩) h

theorem B_finite {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) (hm : 0 < M) :
    B ν ≠ ⊤ := by
  have ha := half_pos p.pos (count_pos p hm)
  have e := full_number p
  intro hb
  rw [hb, ENNReal.mul_top ha.ne'] at e
  exact count_finite p e

theorem count_lower {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) (hm : 0 < M) :
    ENNReal.ofReal (2/3) ≤ ν univ := by
  have hn := count_finite p
  have ha := A_finite p
  have hb := B_finite p hm
  have htwo : (2:ℝ≥0∞) ≠ ⊤ := by norm_num
  have ht := ENNReal.toReal_pos (half_pos p.pos (count_pos p hm)).ne' ha
  have e := congrArg ENNReal.toReal (full_number p)
  rw [ENNReal.toReal_mul] at e
  have l1 := ENNReal.mul_ne_top (ENNReal.mul_ne_top ENNReal.ofReal_ne_top hn) hn
    (a := ENNReal.ofReal (3/2 * (A ν).toReal) * ν univ)
  have r1 := ENNReal.mul_ne_top (ENNReal.mul_ne_top htwo ha) hn
  have r2 : ENNReal.ofReal (3/8 * (A ν).toReal^2) * (2 * B ν * ν univ) ≠ ⊤ :=
    ENNReal.mul_ne_top ENNReal.ofReal_ne_top
      (ENNReal.mul_ne_top (ENNReal.mul_ne_top htwo hb) hn)
  have h := ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨r1,r2⟩) (integrated_tangent p ht.le)
  rw [ENNReal.toReal_add ha l1,ENNReal.toReal_add r1 r2] at h
  simp only [ENNReal.toReal_mul, ENNReal.toReal_ofNat,
    ENNReal.toReal_ofReal (show 0 ≤ 3/2*(A ν).toReal by positivity),
    ENNReal.toReal_ofReal (show 0 ≤ 3/8*(A ν).toReal^2 by positivity)] at h
  rw [ENNReal.ofReal_le_iff_le_toReal hn]
  by_contra! hn'
  have hpos := mul_pos ht (mul_pos (show 0 < 2-3*(ν univ).toReal by linarith)
    (show 0 < 2-(ν univ).toReal by linarith))
  have he := congrArg (fun z : ℝ => (A ν).toReal * (ν univ).toReal * z) e
  linarith only [h,he,hpos]

/-- Uniform particle count enclosure for the square-root kernel. -/
theorem count_bounds {M : ℝ} {ν : Measure ℝ} (hm : 0 < M) (p : IsProfile M ν) :
    ENNReal.ofReal (2/3) ≤ ν univ ∧ ν univ ≤ ENNReal.ofReal ((2+Real.sqrt 2)/4) :=
  ⟨count_lower p hm,count_upper p⟩

/- Real integrals for the second stage. The arguments a,b represent
square roots of the two cluster sizes. -/
def pair (F : ℝ → ℝ → ℝ) (z : ℝ × ℝ) := F (Real.sqrt z.1) (Real.sqrt z.2)

structure Avg (ν : Measure ℝ) (F : ℝ → ℝ → ℝ) (m : ℝ) : Prop where
  fin : Integrable (pair F) (ν.prod ν)
  val : (∫ z, pair F z ∂ν.prod ν) = m

structure Mean (ν : Measure ℝ) (f : ℝ → ℝ) (m : ℝ) : Prop where
  fin : Integrable (fun x => f (Real.sqrt x)) ν
  val : (∫ x, f (Real.sqrt x) ∂ν) = m

section Operations
variable {ν : Measure ℝ} {F G : ℝ → ℝ → ℝ} {m n M : ℝ}

theorem positive_pair (p : IsProfile M ν) :
    ∀ᵐ z ∂ν.prod ν, 0 < Real.sqrt z.1 ∧ 0 < Real.sqrt z.2 := by
  filter_upwards [Measure.quasiMeasurePreserving_fst.ae p.pos,
    Measure.quasiMeasurePreserving_snd.ae p.pos] with z h₁ h₂
  exact ⟨Real.sqrt_pos_of_pos h₁, Real.sqrt_pos_of_pos h₂⟩

theorem Avg.add (a : Avg ν F m) (b : Avg ν G n) :
    Avg ν (fun x y => F x y + G x y) (m + n) := by
  refine ⟨a.fin.add b.fin, ?_⟩
  exact (integral_add a.fin b.fin).trans (congrArg₂ (· + ·) a.val b.val)

theorem Avg.scale (a : Avg ν F m) (t : ℝ) :
    Avg ν (fun x y => t * F x y) (t * m) := by
  refine ⟨a.fin.const_mul t, ?_⟩
  exact (integral_const_mul t (pair F)).trans (congrArg (t * ·) a.val)

theorem Avg.convert (a : Avg ν F m) (p : IsProfile M ν)
    (h : ∀ x y : ℝ, 0 < x → 0 < y → F x y = G x y) : Avg ν G m := by
  have e : pair F =ᵐ[ν.prod ν] pair G := by
    filter_upwards [positive_pair p] with z hz
    exact h _ _ hz.1 hz.2
  exact ⟨a.fin.congr e,(integral_congr_ae e).symm.trans a.val⟩

theorem Avg.le (a : Avg ν F m) (b : Avg ν G n) (p : IsProfile M ν)
    (h : ∀ x y : ℝ, 0 < x → 0 < y → F x y ≤ G x y) : m ≤ n := by
  rw [← a.val, ← b.val]
  apply integral_mono_ae a.fin b.fin
  filter_upwards [positive_pair p] with z hz
  exact h _ _ hz.1 hz.2

theorem Mean.tensor [IsFiniteMeasure ν] {f g : ℝ → ℝ} (a : Mean ν f m) (b : Mean ν g n) :
    Avg ν (fun x y => f x * g y) (m * n) := by
  refine ⟨a.fin.mul_prod b.fin, ?_⟩
  exact (integral_prod_mul (fun x => f (Real.sqrt x)) (fun y => g (Real.sqrt y))).trans
    (congrArg₂ (· * ·) a.val b.val)

theorem number_mean (p : IsProfile M ν) : Mean ν (fun _ => 1) (ν univ).toReal := by
  let _ : IsFiniteMeasure ν := ⟨lt_top_iff_ne_top.mpr (count_finite p)⟩
  exact ⟨integrable_const _,by simp [Measure.real]⟩

theorem mean_of_nonneg {f : ℝ → ℝ} (hf : Measurable f)
    (hn : ∀ᵐ x ∂ν, 0 ≤ f (Real.sqrt x))
    (ht : (∫⁻ x, ENNReal.ofReal (f (Real.sqrt x)) ∂ν) ≠ ⊤) :
    Mean ν f (∫⁻ x, ENNReal.ofReal (f (Real.sqrt x)) ∂ν).toReal := by
  have h : Integrable (fun x => f (Real.sqrt x)) ν :=
    (lintegral_ofReal_ne_top_iff_integrable (hf.comp measurable_id.sqrt).aestronglyMeasurable hn).mp ht
  refine ⟨h,?_⟩
  rw [← ofReal_integral_eq_lintegral_ofReal h hn, ENNReal.toReal_ofReal (integral_nonneg_of_ae hn)]

theorem root_mean (p : IsProfile M ν) : Mean ν (fun a => a) (A ν).toReal :=
  mean_of_nonneg measurable_id (Eventually.of_forall fun x => Real.sqrt_nonneg x) (A_finite p)

theorem inv_mean (p : IsProfile M ν) (hm : 0 < M) : Mean ν (fun a => a⁻¹) (B ν).toReal :=
  mean_of_nonneg measurable_id.inv
    (Eventually.of_forall fun x => inv_nonneg.mpr (Real.sqrt_nonneg x)) (B_finite p hm)

theorem avg_of_nonneg (p : IsProfile M ν) (hf : Measurable (pair F))
    (hn : ∀ a b, 0 < a → 0 < b → 0 ≤ F a b) {u : ℝ≥0∞} (hu : u ≠ ⊤)
    (h : u = ∫⁻ x, ∫⁻ y, ENNReal.ofReal (F (Real.sqrt x) (Real.sqrt y)) ∂ν ∂ν) :
    Avg ν F u.toReal := by
  let _ : IsFiniteMeasure ν := ⟨lt_top_iff_ne_top.mpr (count_finite p)⟩
  have hpos : 0 ≤ᵐ[ν.prod ν] pair F := by
    filter_upwards [positive_pair p] with z hz
    exact hn _ _ hz.1 hz.2
  have he : (∫⁻ z, ENNReal.ofReal (pair F z) ∂ν.prod ν) = u :=
    (lintegral_prod _ hf.ennreal_ofReal.aemeasurable).trans h.symm
  have hi := (lintegral_ofReal_ne_top_iff_integrable hf.aestronglyMeasurable hpos).mp
    (he ▸ hu : (∫⁻ z, ENNReal.ofReal (pair F z) ∂ν.prod ν) ≠ ⊤)
  refine ⟨hi,?_⟩
  rw [← he,← ofReal_integral_eq_lintegral_ofReal hi hpos,
    ENNReal.toReal_ofReal (integral_nonneg_of_ae hpos)]

theorem half_avg (p : IsProfile M ν) : Avg ν half (A ν).toReal := by
  apply avg_of_nonneg p _ _ (A_finite p) (full_half p)
  · unfold pair half
    fun_prop
  · intro a b ha hb
    unfold half
    positivity

end Operations

def S (a b : ℝ) := a+b
def K (a b : ℝ) := (a^2+b^2)/(a*b)
def Q (a b : ℝ) := a⁻¹+b⁻¹
def J (a b : ℝ) := a*(b⁻¹)^2 + (a⁻¹)^2*b + 2/(a+b+Real.sqrt (a^2+b^2))
def W (a b : ℝ) := a*(b⁻¹)^3 + (a⁻¹)^3*b + a⁻¹*b⁻¹

theorem J_eq {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    J a b = K a b * (Q a b - (Real.sqrt (a^2+b^2))⁻¹) := by
  let c := Real.sqrt (a^2+b^2)
  have hc : 0 < c := Real.sqrt_pos_of_pos (by positivity)
  have hc2 : c^2 = a^2+b^2 := Real.sq_sqrt (by positivity)
  have h1 : 2/(a+b+c) = (a+b-c)/(a*b) := by
    field_simp
    nlinarith
  have h2 : (a^2+b^2) * c⁻¹ = c := by
    field_simp
    exact hc2.symm
  unfold J K Q
  change _ + 2/(a+b+c) = _ * (_ - c⁻¹)
  rw [h1, mul_sub,div_mul_eq_mul_div,div_mul_eq_mul_div,h2]
  field_simp
  ring

theorem J_cost {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    cost (test (-5/2) 0) x y = (1/3) * J (Real.sqrt x) (Real.sqrt y) := by
  have a := Real.sqrt_pos_of_pos hx
  have b := Real.sqrt_pos_of_pos hy
  have hc := add_pos hx hy
  have c := Real.sqrt_pos_of_pos hc
  have aux {z : ℝ} (hz : 0 < z) : z * z ^ ((-5/2:ℝ)+1) = (Real.sqrt z)⁻¹ := by
    calc
      _ = z ^ ((1:ℝ)+((-5/2:ℝ)+1)) := by rw [Real.rpow_add hz (1:ℝ) ((-5/2:ℝ)+1), Real.rpow_one]
      _ = _ := by rw [show (1:ℝ)+((-5/2:ℝ)+1) = -(1/2) by norm_num, Real.rpow_neg hz.le,
        ← Real.sqrt_eq_rpow]
  unfold cost kernel
  rw [test_integral hx hx (le_add_of_nonneg_right hy.le) (by norm_num),
    test_integral hy hy (le_add_of_nonneg_left hx.le) (by norm_num),J_eq a b,K,
    Real.sq_sqrt hx.le, Real.sq_sqrt hy.le,Q]
  have he := aux hx
  have hf := aux hy
  have hg := aux hc
  have ht : x * (((x+y)^((-5/2:ℝ)+1) - x^((-5/2:ℝ)+1)) / ((-5/2:ℝ)+1)) +
      y * (((x+y)^((-5/2:ℝ)+1) - y^((-5/2:ℝ)+1)) / ((-5/2:ℝ)+1)) =
      (2/3) * ((Real.sqrt x)⁻¹ + (Real.sqrt y)⁻¹ - (Real.sqrt (x+y))⁻¹) := by
    rw [← he,← hf,← hg]
    ring
  rw [ht]
  ring

theorem W_cost {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    cost (test (-3) 0) x y = (1/4) * W (Real.sqrt x) (Real.sqrt y) := by
  have a := Real.sqrt_pos_of_pos hx
  have b := Real.sqrt_pos_of_pos hy
  have hc := add_pos hx hy
  unfold cost kernel W
  rw [test_integral hx hx (le_add_of_nonneg_right hy.le) (by norm_num),
    test_integral hy hy (le_add_of_nonneg_left hx.le) (by norm_num),
    show (-3:ℝ)+1 = -(↑(2:ℕ):ℝ) by norm_num,
    Real.rpow_neg hx.le,Real.rpow_neg hy.le, Real.rpow_neg hc.le,
    Real.rpow_natCast,Real.rpow_natCast,Real.rpow_natCast]
  norm_num
  field_simp
  ring_nf
  simp only [show Real.sqrt x ^ 4 = x^2 by rw [show 4=2*2 by rfl,pow_mul,Real.sq_sqrt hx.le],
    show Real.sqrt y ^ 4 = y^2 by rw [show 4=2*2 by rfl,pow_mul,Real.sq_sqrt hy.le],
    Real.sq_sqrt hx.le,Real.sq_sqrt hy.le]
  ring

section Negative
variable {M : ℝ} {ν : Measure ℝ}

theorem J_avg (p : IsProfile M ν) (hm : 0 < M) : Avg ν J (3 * (B ν).toReal) := by
  have h : Avg ν (fun a b => 1/3 * J a b) (B ν).toReal := by
    apply avg_of_nonneg p _ _ (B_finite p hm)
    · refine Eq.trans ?_ ((test_flux p (-5/2) 0).trans ?_)
      · apply lintegral_congr_ae
        filter_upwards [p.pos] with x hx
        rw [power_test hx hx,show (2:ℝ) + -5/2 = -(1/2) by norm_num,
          Real.rpow_neg hx.le, ← Real.sqrt_eq_rpow]
        rfl
      · apply lintegral_congr_ae
        filter_upwards [p.pos] with x hx
        apply lintegral_congr_ae
        filter_upwards [p.pos] with y hy
        rw [J_cost hx hy]
    · unfold pair J
      fun_prop
    · intro a b ha hb
      unfold J
      positivity
  exact (h.scale 3).convert p (by intros; ring)

theorem gain_moment (p : IsProfile M ν) (hm : 0 < M) {F : ℝ → ℝ → ℝ} {m : ℝ}
    (h : Avg ν F m) (j : ℕ) (hj : ∀ a b, 0 < a → 0 < b → a * (b⁻¹)^j ≤ F a b) :
    ∃ d, Mean ν (fun a => (a⁻¹)^j) d := by
  let _ : IsFiniteMeasure ν := ⟨lt_top_iff_ne_top.mpr (count_finite p)⟩
  have nz : ν ≠ 0 := by
    intro e
    have hp := count_pos p hm
    rw [e] at hp
    simp at hp
  let _ : (ae ν).NeBot := ae_neBot.mpr nz
  obtain ⟨x,hx,hi⟩ := (p.pos.and h.fin.prod_right_ae).exists
  have a := Real.sqrt_pos_of_pos hx
  refine ⟨_,⟨(hi.const_mul (Real.sqrt x)⁻¹).mono' ?_ ?_,rfl⟩⟩
  · exact (measurable_id.sqrt.inv.pow_const j).aestronglyMeasurable
  · filter_upwards [p.pos] with y hy
    rw [Real.norm_of_nonneg (by positivity : 0 ≤ ((Real.sqrt y)⁻¹)^j)]
    exact (le_inv_mul_iff₀ a).mpr (hj _ _ a (Real.sqrt_pos_of_pos hy))

theorem W_avg (p : IsProfile M ν) {d : ℝ} (hd : Mean ν (fun a => (a⁻¹)^2) d) :
    Avg ν W (4*d) := by
  let D := ∫⁻ x, ENNReal.ofReal (((Real.sqrt x)⁻¹)^2) ∂ν
  have hd' : D = ENNReal.ofReal d := by
    rw [← hd.val, ofReal_integral_eq_lintegral_ofReal hd.fin]
    · exact Eventually.of_forall fun x => sq_nonneg _
  have h : Avg ν (fun a b => 1/4 * W a b) D.toReal := by
    apply avg_of_nonneg p _ _ (show D ≠ ⊤ by rw [hd']; exact ENNReal.ofReal_ne_top)
    · refine Eq.trans ?_ ((test_flux p (-3) 0).trans ?_)
      · apply lintegral_congr_ae
        filter_upwards [p.pos] with x hx
        rw [power_test hx hx,show (2:ℝ) + -3 = -1 by norm_num,Real.rpow_neg_one,inv_pow,
          Real.sq_sqrt hx.le]
      · apply lintegral_congr_ae
        filter_upwards [p.pos] with x hx
        apply lintegral_congr_ae
        filter_upwards [p.pos] with y hy
        rw [W_cost hx hy]
    · unfold pair W
      fun_prop
    · intro a b ha hb
      unfold W
      positivity
  rw [hd',ENNReal.toReal_ofReal (show 0 ≤ d by rw [← hd.val]; exact integral_nonneg fun _ => sq_nonneg _)] at h
  exact (h.scale 4).convert p (by intros; ring)

end Negative

/-- The remainder in the inverse-root balance is small relative to Q. -/
theorem J_bound {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    J a b ≤ a*(b⁻¹)^2 + (a⁻¹)^2*b + 293/1000*Q a b := by
  let c := Real.sqrt (a^2+b^2)
  have hc : 0 < c := Real.sqrt_pos_of_pos (by positivity)
  have hc2 : c^2 = a^2+b^2 := Real.sq_sqrt (by positivity)
  have h : 707/1000*(a+b) ≤ c := by
    nlinarith [sq_nonneg (a-b),sq_nonneg (a+b)]
  unfold J Q
  apply add_le_add_right
  change 2/(a+b+c) ≤ _
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h (add_pos ha hb).le, sq_nonneg (a-b),mul_pos ha hb]

section Identities

variable {ν : Measure ℝ} {M n a b d e : ℝ}

theorem Q_avg [IsFiniteMeasure ν] (p : IsProfile M ν)
    (hn : Mean ν (fun _ => 1) n) (hb : Mean ν (fun a => a⁻¹) b) :
    Avg ν Q (2*b*n) := by
  have h := (hb.tensor hn).add (hn.tensor hb)
  rw [show 2*b*n = b*n+n*b by ring]
  exact h.convert p (by intros; unfold Q; ring)

theorem S_avg [IsFiniteMeasure ν] (p : IsProfile M ν)
    (hn : Mean ν (fun _ => 1) n) (ha : Mean ν (fun a => a) a) :
    Avg ν S (2*a*n) := by
  have h := (ha.tensor hn).add (hn.tensor ha)
  rw [show 2*a*n = a*n+n*a by ring]
  exact h.convert p (by intros; unfold S; ring)

theorem K_avg [IsFiniteMeasure ν] (p : IsProfile M ν)
    (ha : Mean ν (fun a => a) a) (hb : Mean ν (fun a => a⁻¹) b) :
    Avg ν K (2*a*b) := by
  have h := (ha.tensor hb).add (hb.tensor ha)
  rw [show 2*a*b = a*b+b*a by ring]
  exact h.convert p (by intros; unfold K; field_simp)

theorem Q2_avg [IsFiniteMeasure ν] (p : IsProfile M ν)
    (hn : Mean ν (fun _ => 1) n) (hb : Mean ν (fun a => a⁻¹) b)
    (hd : Mean ν (fun a => (a⁻¹)^2) d) :
    Avg ν (fun x y => (Q x y)^2) (2*d*n+2*b^2) := by
  have h := ((hd.tensor hn).add (hn.tensor hd)).add ((hb.tensor hb).scale 2)
  rw [show 2*d*n+2*b^2 = d*n+n*d+2*(b*b) by ring]
  exact h.convert p (by intros; unfold Q; ring)

theorem Q3_avg [IsFiniteMeasure ν] (p : IsProfile M ν)
    (hn : Mean ν (fun _ => 1) n) (hb : Mean ν (fun a => a⁻¹) b)
    (hd : Mean ν (fun a => (a⁻¹)^2) d) (he : Mean ν (fun a => (a⁻¹)^3) e) :
    Avg ν (fun x y => (Q x y)^3) (2*e*n+6*d*b) := by
  have h := ((he.tensor hn).add (hn.tensor he)).add
    (((hd.tensor hb).add (hb.tensor hd)).scale 3)
  rw [show 2*e*n+6*d*b = e*n+n*e+3*(d*b+b*d) by ring]
  exact h.convert p (by intros; unfold Q; ring)

theorem inverse_constraints [IsFiniteMeasure ν] (p : IsProfile M ν)
    (hn : Mean ν (fun _ => 1) n) (ha : Mean ν (fun a => a) a)
    (hb : Mean ν (fun a => a⁻¹) b) (hd : Mean ν (fun a => (a⁻¹)^2) d)
    (he : Mean ν (fun a => (a⁻¹)^3) e) (hj : Avg ν J (3*b)) :
    3*b ≤ 2*a*d + 293/500*b*n ∧ 4*d = 2*a*e + b^2 := by
  constructor
  · have h := ((ha.tensor hd).add (hd.tensor ha)).add ((Q_avg p hn hb).scale (293/1000))
    have h' := hj.le h p (fun _ _ hx hy => J_bound hx hy)
    linarith
  · have h := ((ha.tensor he).add (he.tensor ha)).add (hb.tensor hb)
    have h' : Avg ν W (a*e+e*a+b*b) := h.convert p (by intros; rfl)
    rw [← (W_avg p hd).val, h'.val]
    ring

theorem cubic_test [IsFiniteMeasure ν] (p : IsProfile M ν)
    (hn : Mean ν (fun _ => 1) n) (ha : Mean ν (fun a => a) a)
    (hb : Mean ν (fun a => a⁻¹) b) (hd : Mean ν (fun a => (a⁻¹)^2) d)
    (he : Mean ν (fun a => (a⁻¹)^3) e) (hh : Avg ν half a) (t u : ℝ) :
    a + 3/2*t*(n*n) + (3/2*t*u)*(2*d*n+2*b^2) ≤
      2*a*n + (3*u+3/8*t^2)*(2*b*n) + (3/2*u^2)*(2*e*n+6*d*b) := by
  have left := (hh.add ((hn.tensor hn).scale (3/2*t))).add
    ((Q2_avg p hn hb hd).scale (3/2*t*u))
  have right := ((S_avg p hn ha).add ((Q_avg p hn hb).scale (3*u+3/8*t^2))).add
    ((Q3_avg p hn hb hd he).scale (3/2*u^2))
  apply left.le right p
  intro x y hx hy
  have h := half_tangent hx hy (t - 2*u*Q x y)
  unfold S Q at *
  linarith only [h]

end Identities

theorem cubic_bound {n a b d e : ℝ} (ha : 0 < a) (hb : 0 ≤ b) (he : n = a*b)
    (h3 : 3*b ≤ 2*a*d + 293/500*b*n) (h4 : 4*d = 2*a*e + b^2)
    (h : ∀ t u : ℝ, a + 3/2*t*(n*n) + (3/2*t*u)*(2*d*n+2*b^2) ≤
       2*a*n + (3*u+3/8*t^2)*(2*b*n) + (3/2*u^2)*(2*e*n+6*d*b)) :
    141/200 < n := by
  have hpoly : 1-2*n+193/216*n^2-3481/36000*n^3 ≤ 0 := by
    apply le_of_mul_le_mul_left _ ha
    have key := h (16*a/9) (a^2/6)
    have hX := mul_le_mul_of_nonneg_left h3 (show 0 ≤ 17*a^3*b/72 by positivity)
    have hY := congrArg (fun v : ℝ => a^4*b/24*v) h4
    rw [he] at hX key ⊢
    linarith only [key,hX,hY]
  by_contra! hsmall
  have hn : 0 ≤ n := he.symm ▸ mul_nonneg ha.le hb
  have h2 : 0 ≤ (141/200-n) * (2 - 193/216*(141/200+n)) :=
    mul_nonneg (by linarith) (by linarith)
  have h3' : 0 ≤ (141/200-n)*((141/200)^2+(141/200)*n+n^2) :=
    mul_nonneg (by linarith) (by positivity)
  linarith only [h2,h3',hpoly]

theorem sharper_lower {M : ℝ} {ν : Measure ℝ} (hm : 0 < M) (p : IsProfile M ν) :
    141/200 < (ν univ).toReal := by
  let _ : IsFiniteMeasure ν := ⟨lt_top_iff_ne_top.mpr (count_finite p)⟩
  have j := J_avg p hm
  obtain ⟨d,hd⟩ := gain_moment p hm j 2
    (by intro a b ha hb; unfold J; rw [add_assoc]; exact le_add_of_nonneg_right (by positivity))
  obtain ⟨e,he⟩ := gain_moment p hm (W_avg p hd) 3
    (by intro a b ha hb; unfold W; rw [add_assoc]; exact le_add_of_nonneg_right (by positivity))
  have hn := number_mean p
  have ha := root_mean p
  have hb := inv_mean p hm
  have heq := congrArg ENNReal.toReal (full_number p)
  rw [ENNReal.toReal_mul] at heq
  have hpos := ENNReal.toReal_pos (half_pos p.pos (count_pos p hm)).ne' (A_finite p)
  obtain ⟨h3,h4⟩ := inverse_constraints p hn ha hb hd he j
  exact cubic_bound hpos ENNReal.toReal_nonneg heq h3 h4
    (cubic_test p hn ha hb hd he (half_avg p))

/- A second supporting inequality using the inverse-root test.
Writing r = √2, c = √(a²+b²), s = a+b and z = ab, factor
half − (2−r)s and J − (2−r/2)Q by the same nonnegative K−2. -/

def leftCoeff (r c s z : ℝ) := z * (r*c+(2-r)*s) / ((r*c+s)*(c+s))
def rightCoeff (r c s z : ℝ) := s / z - 1/(r*(r*c+s))

theorem coeff_product {r c s z : ℝ} (hr : r^2 = 2) (hrp : 0 < r) (hc : 0 < c)
    (hs : c ≤ s) (hs' : s ≤ 2*c) (hz : 0 < z) (hrel : 2*z = s^2-c^2) :
    r-1 ≤ leftCoeff r c s z * rightCoeff r c s z := by
  have hs0 := hc.trans_le hs
  have h1 : 0 ≤ 10-7*r := by nlinarith
  have h2 : 0 ≤ (2+r)*s*c + (5+3*r)*c^2 - s^2 := by
    have hsq : s^2 ≤ (2*c)^2 := by nlinarith
    nlinarith only [hsq,sq_nonneg c,mul_pos hrp (sq_pos_of_pos hc),
      mul_pos (mul_pos (add_pos (by norm_num : (0:ℝ)<2) hrp) hs0) hc]
  have cert := mul_nonneg (mul_nonneg (sub_nonneg.mpr hs) h1) h2
  have he : (s-c)*(10-7*r)*((2+r)*s*c+(5+3*r)*c^2-s^2) =
      2*((r*c+(2-r)*s)*(r*(r*c+s)*s-z) - (r-1)*(r*(r*c+s)^2*(c+s))) := by
    have hr3 : r^3 = 2*r := by rw [pow_succ,hr]
    have hr4 : r^4 = 4 := by rw [show 4=2*2 by rfl,pow_mul,hr]; norm_num
    rw [show z = (s^2-c^2)/2 by linarith only [hrel]]
    ring_nf
    rw [hr4,hr3,hr]
    ring
  have hq : leftCoeff r c s z * rightCoeff r c s z =
      ((r*c+(2-r)*s)*(r*(r*c+s)*s-z))/(r*(r*c+s)^2*(c+s)) := by
    unfold leftCoeff rightCoeff
    field_simp
  rw [hq]
  apply (le_div_iff₀ (by positivity)).mpr
  linarith only [he,cert]

theorem square_minorant {l w : ℝ} (hl : 0 < l) (hw : Real.sqrt 2 - 1 ≤ l*w)
    (t : ℝ) : 7/20*t ≤ l + 37/500*t^2*w := by
  have hr : 0 ≤ 4*(37/500)*(l*w) - (7/20)^2 := by
    have hr2 := Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)
    have hp := Real.sqrt_nonneg 2
    have h : (14142/10000:ℝ) < Real.sqrt 2 := by nlinarith
    linarith only [hw,h]
  apply le_of_mul_le_mul_left _ (show 0 < 4*l by positivity)
  linarith only [mul_nonneg hr (sq_nonneg t),sq_nonneg (2*l-7/20*t)]

theorem half_minorant {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (t : ℝ) :
    5857/10000 * S a b + (7/20*t) * K a b + (37/500*t^2*(1292/1000))*Q a b ≤
      half a b + 7/10*t + 37/500*t^2*J a b := by
  let c := Real.sqrt (a^2+b^2)
  let s := a+b
  let r := Real.sqrt 2
  have hr : r^2 = 2 := Real.sq_sqrt (by norm_num)
  have hrp : 0 < r := Real.sqrt_pos_of_pos (by norm_num)
  have hc : 0 < c := Real.sqrt_pos_of_pos (by positivity)
  have hc2 : c^2 = a^2+b^2 := Real.sq_sqrt (by positivity)
  have hs : 0 < s := add_pos ha hb
  have hcs : c ≤ s := by unfold s; nlinarith
  have hsc : s ≤ 2*c := by unfold s; nlinarith [sq_nonneg (a-b)]
  have hrel : 2*(a*b) = s^2-c^2 := by unfold s; nlinarith
  have hd : 5857/10000 ≤ 2-r := by nlinarith
  have he : 1292/1000 ≤ 2-r/2 := by linarith
  have hk : 0 ≤ K a b-2 := by
    unfold K
    apply sub_nonneg.mpr
    rw [le_div_iff₀ (mul_pos ha hb)]
    nlinarith [sq_nonneg (a-b)]
  let l := leftCoeff r c s (a*b)
  let w := rightCoeff r c s (a*b)
  have hl : 0 < l := by
    have : 0 < 2-r := by linarith
    unfold l leftCoeff
    positivity
  have hk' : K a b - 2 = (r*c-s)*(r*c+s)/(a*b) := by
    unfold K
    rw [show (r*c-s)*(r*c+s) = a^2+b^2-2*(a*b) by
      nlinarith only [hrel,hc2,show (r*c)^2=2*c^2 by rw [mul_pow,hr]]]
    field_simp
  have hL : half a b - (2-r)*s = (K a b-2)*l := by
    rw [hk']
    unfold l leftCoeff
    change 2*(a^2+b^2)/(s+c) - (2-r)*s = _
    rw [← hc2, add_comm c s]
    field_simp
    nlinarith only [show (r*c)^2=2*c^2 by rw [mul_pow,hr],
      show r^2*c*s=2*c*s by rw [hr]]
  have hR : J a b - (2-r/2)*Q a b = (K a b-2)*w := by
    have e₁ : J a b = K a b * Q a b - c/(a*b) := by
      rw [J_eq ha hb,mul_sub]
      congr 1
      change (a^2+b^2)/(a*b)*c⁻¹ = _
      rw [← hc2]
      field_simp
    have e₂ : Q a b = s/(a*b) := by unfold Q s; field_simp; ring
    rw [e₁,e₂]
    unfold w rightCoeff
    rw [mul_sub (K a b-2), hk']
    have e₃ : (r*c-s)*(r*c+s)/(a*b)*(1/(r*(r*c+s))) = (c-r/2*s)/(a*b) := by
      field_simp
      nlinarith only [show r^2*s=2*s by rw [hr]]
    rw [e₃,← hk']
    ring
  have hw := coeff_product hr hrp hc hcs hsc (mul_pos ha hb) hrel
  have bound := mul_le_mul_of_nonneg_left (square_minorant hl hw t) hk
  have qpos : 0 ≤ Q a b := by unfold Q; positivity
  change _ * s + _ + _ ≤ _
  linarith only [bound,hL,congrArg (fun v : ℝ => 37/500*t^2*v) hR,
    mul_le_mul_of_nonneg_right hd hs.le,
    mul_le_mul_of_nonneg_right he (show 0 ≤ 37/500*t^2*Q a b by positivity)]

theorem quadratic_bound {n a b : ℝ} (ha : 0 < a) (hm : n < 1) (he : n = a*b)
    (h : 5857/10000*(2*a*n) + (7/20*a)*(2*a*b) + (37/500*a^2*(1292/1000))*(2*b*n) ≤
      a + 7/10*a*(n*n) + 37/500*a^2*(3*b)) :
    n < 323/400 := by
  have hpoly : 8247/5000*n - 31799/62500*n^2 ≤ 1 := by
    apply le_of_mul_le_mul_left _ ha
    rw [he] at h ⊢
    linarith only [h]
  by_contra! hbig
  have hp : 0 ≤ (n-323/400)*(8247/5000-31799/62500*(n+323/400)) :=
    mul_nonneg (by linarith) (by linarith)
  linarith only [hp,hpoly]

theorem sharper_upper {M : ℝ} {ν : Measure ℝ} (hm : 0 < M) (p : IsProfile M ν) :
    (ν univ).toReal < 323/400 := by
  let _ : IsFiniteMeasure ν := ⟨lt_top_iff_ne_top.mpr (count_finite p)⟩
  have hn := number_mean p
  have ha := root_mean p
  have hb := inv_mean p hm
  have heq := congrArg ENNReal.toReal (full_number p)
  rw [ENNReal.toReal_mul] at heq
  have ht := ENNReal.toReal_pos (half_pos p.pos (count_pos p hm)).ne' (A_finite p)
  have hs : (ν univ).toReal < 1 := by
    have h := (ENNReal.le_ofReal_iff_toReal_le (count_finite p) (by positivity)).mp (count_upper p)
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)]
  apply quadratic_bound ht hs heq
  let t := (A ν).toReal
  have left := (((S_avg p hn ha).scale (5857/10000)).add
    ((K_avg p ha hb).scale (7/20*t))).add ((Q_avg p hn hb).scale (37/500*t^2*(1292/1000)))
  have right := ((half_avg p).add ((hn.tensor hn).scale (7/10*t))).add
    ((J_avg p hm).scale (37/500*t^2))
  apply left.le right p
  intro a b h₁ h₂
  simpa only [one_mul,mul_one] using half_minorant h₁ h₂ t

/-- A necessary condition on every positive-mass weak flux profile.
Neither existence nor uniqueness is used. -/
theorem number_window {M : ℝ} {ν : Measure ℝ} (hm : 0 < M) (p : IsProfile M ν) :
    ENNReal.ofReal (141/200) < ν univ ∧ ν univ < ENNReal.ofReal (323/400) := by
  constructor
  · exact lt_of_not_ge (fun h => (not_le.mpr (sharper_lower hm p))
      ((ENNReal.le_ofReal_iff_toReal_le (count_finite p) (by norm_num)).mp h))
  · exact lt_of_not_ge (fun h => (not_le.mpr (sharper_upper hm p))
      ((ENNReal.ofReal_le_iff_le_toReal (count_finite p)).mp h))

/-- The weak equation itself rules out singular profiles. Hence equality of
the measures identifies their densities up to null sets. -/
theorem absolutelyContinuous {M : ℝ} {ν : Measure ℝ} (p : IsProfile M ν) :
    ν ≪ volume := by
  apply Measure.AbsolutelyContinuous.mk
  intro s hs hzero
  let f := s.indicator (fun _ : ℝ => (1:ℝ))
  have hf : Measurable f := measurable_const.indicator hs
  have hpos : ∀ t, 0 < t → 0 ≤ f t := by
    intro t _
    by_cases ht : t ∈ s <;> simp [f,ht]
  have hi : ∀ a b : ℝ, 0 < a → a ≤ b → IntervalIntegrable f volume a b := by
    intro a b _ hab
    rw [intervalIntegrable_iff_integrableOn_Ioc_of_le hab]
    exact ((intervalIntegrable_iff_integrableOn_Ioc_of_le hab).mp
      (intervalIntegrable_const (c := (1:ℝ)) (μ := volume))).indicator hs
  have hz : ∀ᵐ t ∂(volume : Measure ℝ), t ∉ s := by
    rw [ae_iff]
    simpa only [not_not,ofPred_mem_eq] using hzero
  have hi0 (a b : ℝ) : (∫ t in a..b, f t) = 0 := by
    have e : (∫ t in a..b, f t) = ∫ _t in a..b, (0:ℝ) := by
      apply intervalIntegral.integral_congr_ae
      filter_upwards [hz] with t ht
      exact fun _ => indicator_of_notMem ht _
    simpa using e
  have eq := p.flux f hf hpos hi
  have he : (∫⁻ x, ENNReal.ofReal (x^2 * f x) ∂ν) = 0 := by
    rw [eq]
    simp [cost,hi0]
  have hm : Measurable (fun x => ENNReal.ofReal (x^2 * f x)) :=
    ((measurable_id.pow_const (2:ℕ)).mul hf).ennreal_ofReal
  have hn : ∀ᵐ x ∂ν, x ∉ s := by
    filter_upwards [p.pos, (lintegral_eq_zero_iff hm).mp he] with x hx h
    intro hxs
    change ENNReal.ofReal (x^2 * f x) = 0 at h
    have hfx : f x = 1 := indicator_of_mem hxs _
    rw [hfx,mul_one,ENNReal.ofReal_eq_zero] at h
    exact (not_lt.mpr h) (by positivity)
  simpa only [not_not,ofPred_mem_eq] using ae_iff.mp hn

/-- Open question for the specified kernel at unit similarity speed.
For each positive mass, at most one weak profile has that mass. -/
theorem statement :
    ∀ M : ℝ, 0 < M → ∀ μ ν : Measure ℝ, IsProfile M μ → IsProfile M ν → μ = ν := by
  sorry

end
end Bio.smoluchowski_self_similar_uniqueness

import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.SpecialFunctions.Gamma.BohrMollerup
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Statements.«smoluchowski-self-similar-uniqueness»
import Mathlib.Analysis.Distribution.AEEqOfIntegralContDiff
import Mathlib.Topology.ContinuousMap.Weierstrass
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

/-!
# Uniqueness of the self-similar profile for K(y,z) = (yz)^(1/4)

The conservative flux convention follows McLeod, Niethammer and Velázquez,
arXiv:1103.2894, equation (2.3). The statement concerns positive sizes only.

For U(q) = ∫ (1-exp(-q*x)) x^(1/4) f(x) dx the flux implies B = U²/4,
where B is the integral transform with cutoff 1-(1+q*x)exp(-q*x).
On the logarithmic line compare j(t) = exp(-71t/44) B(exp t).
Rescale one profile until the finite positive moments of order 5/4 match.
The growing part of the kernel then becomes a signed pair of past
exponentials with a nonpositive quadratic form. The remainder has mass at
most 3/5, below the strict threshold in the energy inequality.
The prescribed mass determines the scale. Polynomial approximation
recovers the densities from the transforms.

The comparison is proved first. The single-profile identities are proved
below it. The last theorem applies both parts to the imported statement.
-/

/-! # Scalar cutoff estimate -/

namespace QuarterBounds

/-- Polynomial used to majorize the scalar transform kernel. -/
theorem polynomial (x : ℝ) (hx : 0 ≤ x) (ht : x ≤ 4/3) :
    (2-x)*x^3*(60-10*x^4+x^8) ≤ 60+x^8 := by
  rcases le_total x 1 with h | h
  · have a : (2-x)*x^3 ≤ 1 := by
      have h1 : 0 ≤ (1-x)^2 := sq_nonneg _
      have h2 : x^2 ≤ 1 := by nlinarith
      calc
        _ = ((2-x)*x)*x^2 := by ring
        _ ≤ 1*1 := mul_le_mul (by nlinarith) h2 (sq_nonneg _) zero_le_one
        _ = 1 := by norm_num
    have b : 0 ≤ (2-x)*x^3 := mul_nonneg (by linarith) (by positivity)
    exact (mul_le_mul_of_nonneg_left
      (show 60-10*x^4+x^8 ≤ 60+x^8 by linarith [show 0 ≤ x^4 by positivity]) b).trans
      (by simpa using mul_le_mul_of_nonneg_right a (show 0 ≤ 60+x^8 by positivity))
  · let t := x-1
    have t0 : 0 ≤ t := sub_nonneg.mpr h
    have t1 : t ≤ 1/2 := by unfold t; linarith
    have t2 := pow_le_pow_left₀ t0 t1 2
    have t3 := pow_le_pow_left₀ t0 t1 3
    have low : 0 ≤ 10 - 62*t + 124*t^2 := by nlinarith [sq_nonneg (4*t-1)]
    have mid : 0 ≤ 206-35*t-216*t^2-112*t^3 := by linarith
    apply sub_nonneg.mp
    calc
      0 ≤ (10-62*t+124*t^2) + t^3*(206-35*t-216*t^2-112*t^3) +
        t^7*(80+156*t+110*t^2+44*t^3+10*t^4+t^5) :=
        add_nonneg (add_nonneg low (mul_nonneg (by positivity) mid)) (by positivity)
      _ = _ := by unfold t; ring

/-- The scalar tangent inequality given the elementary coth lower bound. -/
theorem tangent {x θ : ℝ} (hx : 0 < x) (hθ : 0 ≤ θ) (ho : θ ≤ 1)
    (hl : 1 - x^4 / 2 + 5*x^8/(60+x^8) ≤ θ) :
    (1-θ)/x + θ/2 ≤ 3/4 := by
  rw [← le_sub_iff_add_le, div_le_iff₀ hx]
  rcases le_total (4/3) x with h | h
  · nlinarith [mul_le_mul_of_nonneg_left h (show 0 ≤ 3/4-θ/2 by linarith)]
  · have b : (2-x)*(1-θ) ≤ x/2 := by
      have h₁ := mul_le_mul_of_nonneg_left (sub_le_sub_left hl 1) (show 0 ≤ 2-x by linarith)
      refine h₁.trans ?_
      have m := mul_le_mul_of_nonneg_left (polynomial x hx.le h) hx.le
      field_simp
      linarith
    linarith

open Real Set

private theorem from_deriv {f d : ℝ → ℝ} (z : f 0 = 0)
    (fd : ∀ x, HasDerivAt f (d x) x) (hd : ∀ x, 0 ≤ x → 0 ≤ d x)
    (y : ℝ) (hy : 0 ≤ y) : 0 ≤ f y := by
  have m : MonotoneOn f (Ici 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici _)
      (fun x _ => (fd x).continuousAt.continuousWithinAt)
      (fun x _ => (fd x).hasDerivWithinAt)
      (fun x hx => hd x (interior_subset hx))
  simpa [z] using m (show (0 : ℝ) ∈ Ici 0 by simp) (show y ∈ Ici 0 from hy) hy

/-- Three derivatives establish a lower rational bound on y coth(y). -/
theorem hyperbolic {y : ℝ} (hy : 0 ≤ y) :
    0 ≤ (15*y+y^3)*cosh y-(15+6*y^2)*sinh y := by
  have h₁ (x : ℝ) (hx : 0 ≤ x) : 0 ≤ x * cosh x - sinh x := by
    apply from_deriv (f := fun t => t*cosh t-sinh t) (d := fun t => t*sinh t)
      (by simp) _ (fun t ht => mul_nonneg ht (sinh_nonneg_iff.mpr ht)) _ hx
    intro t
    convert! ((hasDerivAt_id' t).mul (hasDerivAt_cosh t)).sub (hasDerivAt_sinh t) using 1
    ring
  have h₂ (x : ℝ) (hx : 0 ≤ x) : 0 ≤ (3+x^2)*sinh x - 3*x*cosh x := by
    apply from_deriv (f := fun t => (3+t^2)*sinh t - 3*t*cosh t)
      (d := fun t => t*(t*cosh t-sinh t)) (by simp) _
      (fun t ht => mul_nonneg ht (h₁ t ht)) _ hx
    intro t
    have h := hasDerivAt_id' t
    convert! ((((h.pow 2).const_add 3).mul (hasDerivAt_sinh t))).sub
      ((h.const_mul 3).mul (hasDerivAt_cosh t)) using 1
    simp only [Pi.pow_apply]
    ring
  apply from_deriv (f := fun t => (15*t+t^3)*cosh t-(15+6*t^2)*sinh t)
    (d := fun t => t*((3+t^2)*sinh t-3*t*cosh t)) (by simp) _
    (fun t ht => mul_nonneg ht (h₂ t ht)) _ hy
  intro t
  have h := hasDerivAt_id' t
  convert! (((h.const_mul 15).add (h.pow 3)).mul (hasDerivAt_cosh t)).sub
    ((((h.pow 2).const_mul 6).const_add 15).mul (hasDerivAt_sinh t)) using 1
  simp only [Pi.pow_apply, Pi.add_apply]
  ring

theorem theta_lower {y : ℝ} (hy : 0 < y) :
    1 - (2*y)/2 + 5*(2*y)^2/(60+(2*y)^2) ≤ (2*y)/(exp (2*y)-1) := by
  have hs := sinh_pos_iff.mpr hy
  have eq : exp (2*y)-1 = 2*sinh y * exp y := by
    rw [sinh_eq, two_mul y, exp_add, exp_neg]
    field_simp
  have iden : (2*y)/(exp (2*y)-1) = y*cosh y/sinh y-y := by
    rw [eq]
    have hcs : cosh y - sinh y = (exp y)⁻¹ := by
      rw [cosh_eq, sinh_eq, exp_neg]
      ring
    rw [sub_eq_iff_eq_add.mp hcs]
    field_simp
    ring
  rw [iden]
  have h := hyperbolic hy.le
  field_simp
  linarith

/-- The complete pointwise estimate, with t = x^4. -/
theorem scalar_bound {x : ℝ} (hx : 0 < x) :
    (1 - x^4 / (exp (x^4) - 1))/x + (x^4 / (exp (x^4) - 1))/2 ≤ 3/4 := by
  have h : 0 < exp (x^4) - 1 := sub_pos.mpr (one_lt_exp_iff.mpr (by positivity))
  apply tangent hx (by positivity)
  · rw [div_le_iff₀ h]
    linarith [add_one_le_exp (x^4)]
  · have h' := theta_lower (y := x^4/2) (by positivity)
    rw [show 2*(x^4/2) = x^4 by ring, show (x^4)^2 = x^8 by ring] at h'
    exact h'

end QuarterBounds

/-!
# Uniqueness after matching one Mellin integral

An energy identity for the signed pair of exponentials and the L² bound
for the remaining positive kernel. The hypotheses are on the transformed
functions. The derivation from a flux profile is given below.
-/

open MeasureTheory Real Filter Function Set

namespace QuarterComparison
noncomputable section

/-- The space used for the comparison. -/
structure Test (j : ℝ → ℝ) : Prop where
  cont : Continuous j
  int : Integrable j
  bdd : ∃ C : ℝ, ∀ t : ℝ, ‖j t‖ ≤ C

theorem Test.prod {j g : ℝ → ℝ} (hj : Test j) (hg : Test g) :
    Integrable (fun t => j t * g t) := by
  obtain ⟨C,hC⟩ := hg.bdd
  exact hj.int.mul_bdd hg.cont.aestronglyMeasurable (Eventually.of_forall hC)

theorem Test.sq {j : ℝ → ℝ} (hj : Test j) : Integrable (fun t => j t ^ 2) := by
  simpa only [pow_two] using hj.prod hj

theorem Test.sub {j g : ℝ → ℝ} (hj : Test j) (hg : Test g) : Test (fun t => j t - g t) := by
  obtain ⟨A,hA⟩ := hj.bdd
  obtain ⟨B,hB⟩ := hg.bdd
  exact ⟨hj.cont.sub hg.cont, hj.int.sub hg.int,
    A+B, fun t => (norm_sub_le _ _).trans (add_le_add (hA t) (hB t))⟩

theorem Test.shift {j : ℝ → ℝ} (hj : Test j) (v : ℝ) : Test (fun t => j (t + v)) := by
  obtain ⟨A,hA⟩ := hj.bdd
  exact ⟨hj.cont.comp (continuous_id.add continuous_const), hj.int.comp_add_right v,
    A, fun t => hA (t+v)⟩

def future (k j : ℝ → ℝ) (t : ℝ) : ℝ := ∫ v, k v * j (t+v)

/-- Cauchy-Schwarz for one shift, followed by an absolutely justified swap. -/
theorem future_bound {j k : ℝ → ℝ} (hj : Test j) (ki : Integrable k) (kn : ∀ v, 0 ≤ k v) :
    Integrable (fun t => j t * future k j t) ∧
    (∫ t, j t * future k j t) ≤ (∫ v, k v) * ∫ t, j t ^ 2 := by
  let F (t v : ℝ) := (j t * k v) * j (t+v)
  have fi : Integrable (uncurry F) (volume.prod volume) := by
    obtain ⟨A,hA⟩ := hj.bdd
    exact (hj.int.mul_prod ki).mul_bdd
      (hj.cont.comp (continuous_fst.add continuous_snd)).aestronglyMeasurable
      (Eventually.of_forall fun p : ℝ × ℝ => hA (p.1+p.2))
  have left (t : ℝ) : j t * future k j t = ∫ v, F t v := by
    unfold future F
    rw [← integral_const_mul]
    simp only [mul_assoc]
  simp_rw [left]
  refine ⟨fi.integral_prod_left, ?_⟩
  rw [integral_integral_swap fi, ← integral_mul_const]
  refine integral_mono fi.integral_prod_right (ki.mul_const _) ?_
  intro v
  have one : (∫ t, j t * j (t+v)) ≤ ∫ t, j t ^ 2 := by
    have si := (hj.shift v).sq
    have h : (∫ t, j t * j (t+v)) ≤ ∫ t, (j t ^ 2 + j (t+v) ^ 2) * (1/2) := by
      refine integral_mono (hj.prod (hj.shift v)) ((hj.sq.add si).mul_const _) ?_
      intro t
      change j t * j (t+v) ≤ (j t ^ 2 + j (t+v) ^ 2) * (1/2)
      linarith [sq_nonneg (j t - j (t+v))]
    rw [integral_mul_const, integral_add hj.sq si,
      integral_add_right_eq_self (fun t => j t ^ 2) v] at h
    linarith
  have eq : (fun t => F t v) = fun t => k v * (j t * j (t+v)) := by
    funext t
    unfold F
    ring
  change (∫ t, F t v) ≤ k v * ∫ t, j t ^ 2
  rw [eq, integral_const_mul]
  exact mul_le_mul_of_nonneg_left one (kn v)

/-- Signed past contribution. The two rates differ by one and
(1/4)(15/11) = (15/16)(4/11). -/
theorem past_bound {j P Q : ℝ → ℝ} (hj : Test j) (hp : Test P) (hq : Test Q)
    (p' : ∀ t, HasDerivAt P (j t - 15/11 * P t) t)
    (q' : ∀ t, HasDerivAt Q (j t - 4/11 * Q t) t) :
    (∫ t, (1/4 : ℝ)*(j t * P t) - 15/16*(j t * Q t)) ≤ 0 := by
  let E (t : ℝ) := 1/8 * P t ^ 2 - 15/32 * Q t ^ 2 - 15/44 * (Q t - P t)^2
  let D (t : ℝ) := 1/4*(j t * P t) - 15/16*(j t * Q t) + 285/484 * (Q t - P t)^2
  have der (t : ℝ) : HasDerivAt E (D t) t := by
    unfold E D
    convert! ((((p' t).pow 2).const_mul (1/8 : ℝ)).sub
      (((q' t).pow 2).const_mul (15/32 : ℝ))).sub
      ((((q' t).sub (p' t)).pow 2).const_mul (15/44 : ℝ)) using 1
    simp only [Pi.sub_apply]
    ring
  have ei : Integrable E := ((hp.sq.const_mul _).sub (hq.sq.const_mul _)).sub
    ((hq.sub hp).sq.const_mul _)
  have pi : Integrable (fun t => (1/4 : ℝ)*(j t * P t) - 15/16*(j t * Q t)) :=
    ((hj.prod hp).const_mul _).sub ((hj.prod hq).const_mul _)
  have di : Integrable D := pi.add ((hq.sub hp).sq.const_mul _)
  rw [← integral_eq_zero_of_hasDerivAt_of_integrable der di ei]
  refine integral_mono pi di ?_
  intro t
  exact le_add_of_nonneg_right (mul_nonneg (by norm_num) (sq_nonneg _))

/-- Every bounded integrable continuous solution of the normalized comparison
system vanishes. The unknown h need not be assumed bounded. -/
theorem comparison {j P Q k h w : ℝ → ℝ} (hj : Test j) (hp : Test P) (hq : Test Q)
    (p' : ∀ t, HasDerivAt P (j t - 15/11 * P t) t)
    (q' : ∀ t, HasDerivAt Q (j t - 4/11 * Q t) t)
    (ki : Integrable k) (kn : ∀ v, 0 ≤ k v) (km : (∫ v, k v) ≤ 3/5)
    (gg : 29/32 < Gamma (7/4))
    (sys : ∀ t, Gamma (7/4) * h t = 1/4 * P t - 15/16 * Q t + future k j t)
    (link : ∀ t, j t = w t * h t) (hw : ∀ t, 0 ≤ w t ∧ w t ≤ 3/2) :
    ∀ t, j t = 0 := by
  obtain ⟨fi,fb⟩ := future_bound hj ki kn
  have pb := past_bound hj hp hq p' q'
  have pi : Integrable (fun t => (1/4 : ℝ)*(j t * P t) - 15/16*(j t * Q t)) :=
    ((hj.prod hp).const_mul _).sub ((hj.prod hq).const_mul _)
  let c := Gamma (7/4) * (2/3)
  have est : (∫ t, c * j t ^ 2) ≤
      ∫ t, (1/4*(j t * P t) - 15/16*(j t * Q t)) + j t * future k j t := by
    refine integral_mono (hj.sq.const_mul _) (pi.add fi) ?_
    intro t
    have pos : 0 ≤ Gamma (7/4) := by linarith
    have b : 0 ≤ w t * (1 - 2/3*w t) :=
      mul_nonneg (hw t).1 (by linarith [(hw t).2])
    change c * j t ^ 2 ≤ (1/4*(j t * P t) - 15/16*(j t * Q t)) + j t * future k j t
    rw [link t]
    unfold c
    linarith only [mul_nonneg pos (mul_nonneg b (sq_nonneg (h t))),
      congrArg (fun u => w t * h t * u) (sys t)]
  rw [integral_const_mul, integral_add pi fi] at est
  intro t
  by_contra bad
  have epos : 0 < ∫ x, j x ^ 2 :=
    integral_pos_of_integrable_nonneg_nonzero (hj.cont.pow 2) hj.sq
      (fun x => sq_nonneg _) (x := t) (pow_ne_zero 2 bad)
  have lt : (∫ v, k v) < c := by unfold c; linarith
  linarith [mul_lt_mul_of_pos_right lt epos]

end
end QuarterComparison

/-!
# Explicit remainder kernel for the quarter-power problem

The integrable singularity at v = 0 is handled by a continuous primitive
majorant with a one-sided derivative bound. No expansion in an infinite
series is needed.
-/

open MeasureTheory Real Filter Set Topology

namespace QuarterComparison
noncomputable section

def radius (v : ℝ) := exp (-v)
def root (r : ℝ) := (1-r) ^ ((1:ℝ)/4)
def W (r : ℝ) := 1 - (1-r) ^ ((3:ℝ)/4) - 3/4*r - 3/32*r^2 - 5/128*r^3
def Wd (r : ℝ) := 3/4 / root r - 3/4 - 3/16*r - 15/128*r^2
def remainder (r : ℝ) := (r-1/4) / root r + 1/4 - 15/16*r

private theorem fourth {r : ℝ} (h : r ≤ 1) :
    root r ^ 4 = 1-r ∧ root r ^ 3 = (1-r)^((3:ℝ)/4) := by
  have h0 := sub_nonneg.mpr h
  unfold root
  rw [← rpow_mul_natCast h0, ← rpow_mul_natCast h0]
  norm_num

theorem W_nonneg {r : ℝ} (hr : 0 ≤ r) (hu : r ≤ 1) : 0 ≤ W r := by
  let y := root r
  have lo : 0 ≤ y := rpow_nonneg (by linarith) _
  have hi : y ≤ 1 := rpow_le_one (by linarith) (by linarith) (by norm_num)
  have a : r = 1-y^4 := by unfold y; linarith [(fourth hu).1]
  have b : (1-r)^((3:ℝ)/4) = y^3 := (fourth hu).2.symm
  have d := sub_nonneg.mpr hi
  have e : W r = (1-y)^4 * (15+60*y+150*y^2+172*y^3+148*y^4+
      100*y^5+50*y^6+20*y^7+5*y^8)/128 := by
    unfold W
    rw [b, a]
    ring
  rw [e]
  positivity

theorem W_growth {r : ℝ} (hr : 0 ≤ r) (hu : r < 1) :
    4 * W r ≤ r * Wd r ∧
    remainder r = 27/128*r^2 + 65/512*r^3 + r*Wd r + 1/4*W r := by
  let y := root r
  have lo : 0 < y := rpow_pos_of_pos (by linarith) _
  have hi : y ≤ 1 := rpow_le_one (by linarith) (by linarith) (by norm_num)
  have a : r = 1-y^4 := by unfold y; linarith [(fourth hu.le).1]
  have b : (1-r)^((3:ℝ)/4) = y^3 := (fourth hu.le).2.symm
  have d := sub_nonneg.mpr hi
  constructor
  · have e : y*(r*Wd r - 4*W r) = (1-y)^5 * (96+285*y+465*y^2+435*y^3+
        311*y^4+175*y^5+75*y^6+25*y^7+5*y^8)/128 := by
      unfold Wd W
      rw [b]
      change y * (r * (3/4/y - 3/4 - 3/16*r - 15/128*r^2) -
        4*(1-y^3-3/4*r-3/32*r^2-5/128*r^3)) = _
      rw [a]
      field_simp
      ring
    apply sub_nonneg.mp
    apply nonneg_of_mul_nonneg_right _ lo
    rw [e]
    positivity
  · unfold remainder W Wd
    rw [b]
    change (r-1/4)/y+1/4-15/16*r = 27/128*r^2+65/512*r^3+
      r*(3/4/y-3/4-3/16*r-15/128*r^2)+1/4*(1-y^3-3/4*r-3/32*r^2-5/128*r^3)
    rw [a]
    field_simp
    ring

def shape (r : ℝ) := 297/896*r^2 + 715/9216*r^3 + 187/116*W r
def slope (r : ℝ) := 2*(297/896)*r + 3*(715/9216)*r^2 + 187/116*Wd r
def budget (v : ℝ) := exp (15/11*v) * shape (radius v)
def rate (v : ℝ) := exp (15/11*v) * (15/11 * shape (radius v) - radius v * slope (radius v))
def raw (v : ℝ) := exp (15/11*v) * remainder (radius v)
def kernel : ℝ → ℝ := (Ioi 0).indicator raw

theorem rate_estimate {v : ℝ} (hv : 0 < v) : 0 ≤ raw v ∧ raw v ≤ -rate v := by
  have hr : 0 ≤ radius v := (exp_pos _).le
  have hu : radius v < 1 := exp_lt_one_iff.mpr (by linarith)
  have hm := W_nonneg hr hu.le
  obtain ⟨hb,he⟩ := W_growth hr hu
  unfold raw rate shape slope
  constructor
  · apply mul_nonneg (exp_pos _).le
    linarith [sq_nonneg (radius v), show 0 ≤ radius v ^ 3 by positivity]
  · rw [← mul_neg]
    apply mul_le_mul_of_nonneg_left _ (exp_pos _).le
    linarith

theorem budget_deriv {v : ℝ} (hv : 0 < v) : HasDerivAt budget (rate v) v := by
  have hu : radius v < 1 := exp_lt_one_iff.mpr (by linarith)
  have hh : 0 < 1 - radius v := sub_pos.mpr hu
  have hd : HasDerivAt radius (-radius v) v := by
    unfold radius
    simpa using (hasDerivAt_id' v).neg.exp
  have hw : HasDerivAt (fun x => W (radius x)) (-radius v * Wd (radius v)) v := by
    have hpow := (hd.const_sub 1).rpow_const (p := (3:ℝ)/4) (Or.inl hh.ne')
    unfold W Wd
    convert! ((((hpow.const_sub 1).sub (hd.const_mul (3/4:ℝ))).sub
      ((hd.pow 2).const_mul (3/32:ℝ))).sub ((hd.pow 3).const_mul (5/128:ℝ))) using 1
    rw [show (3:ℝ)/4-1 = -(1/4) by norm_num, rpow_neg hh.le]
    unfold root
    ring
  have hs : HasDerivAt (fun x => shape (radius x)) (-radius v * slope (radius v)) v := by
    unfold shape slope
    convert! ((((hd.pow 2).const_mul (297/896:ℝ)).add
      ((hd.pow 3).const_mul (715/9216:ℝ))).add (hw.const_mul (187/116:ℝ))) using 1
    ring
  unfold budget rate
  convert! (((hasDerivAt_id' v).const_mul (15/11:ℝ)).exp.mul hs) using 1
  ring

theorem kernel_bound : Integrable kernel ∧ (∀ v, 0 ≤ kernel v) ∧
    (∫ v, kernel v) ≤ 3/5 := by
  have hc : Continuous budget := by
    unfold budget shape W radius
    fun_prop (disch := intros; norm_num)
  have h0 : budget 0 ≤ 3/5 := by
    norm_num [budget, shape, W, radius, zero_rpow]
  have hr : ∀ v ∈ Ioi (0:ℝ), HasDerivAt budget (rate v) v :=
    fun _ hv => budget_deriv hv
  have hn : ∀ v ∈ Ioi (0:ℝ), rate v ≤ 0 := by
    intro v hv
    linarith [(rate_estimate hv).1, (rate_estimate hv).2]
  have ha : AntitoneOn budget (Ici 0) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici _) hc.continuousOn
      (f' := rate)
    · rw [interior_Ici]
      exact fun v hv => (hr v hv).hasDerivWithinAt
    · rw [interior_Ici]
      exact hn
  let A := fun t : ℝ => budget (max 0 t)
  have am : Antitone A := fun _ _ h => ha (mem_Ici.mpr (le_max_left _ _)) (mem_Ici.mpr (le_max_left _ _)) (max_le_max_left _ h)
  have ap (t : ℝ) : 0 ≤ A t := by
    have hu : radius (max 0 t) ≤ 1 := exp_le_one_iff.mpr (neg_nonpos.mpr (le_max_left _ _))
    have rp : 0 ≤ radius (max 0 t) := (exp_pos _).le
    have wp := W_nonneg rp hu
    unfold A budget shape
    positivity
  have lim : Tendsto budget atTop (𝓝 (⨅ t, A t)) := by
    have b : BddBelow (range A) := ⟨0, by rintro _ ⟨x,rfl⟩; exact ap x⟩
    apply (tendsto_atTop_ciInf am b).congr'
    filter_upwards [eventually_ge_atTop (0:ℝ)] with t ht
    simp [A, ht]
  have gp : 0 ≤ (⨅ t, A t) := le_ciInf ap
  have ri := integrableOn_Ioi_deriv_of_nonpos hc.continuousWithinAt hr hn lim
  have re := integral_Ioi_of_hasDerivAt_of_nonpos hc.continuousWithinAt hr hn lim
  have rm : Measurable raw := by
    unfold raw remainder root radius
    fun_prop (disch := intros; norm_num)
  have rb : ∀ᵐ v ∂volume.restrict (Ioi 0), raw v ≤ -rate v := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with v hv
    exact (rate_estimate hv).2
  have rn : 0 ≤ᵐ[volume.restrict (Ioi 0)] raw := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with v hv
    exact (rate_estimate hv).1
  have integ : IntegrableOn raw (Ioi 0) :=
    Integrable.mono_nonneg (Integrable.neg ri) rm.aestronglyMeasurable rn rb
  refine ⟨integ.integrable_indicator measurableSet_Ioi, ?_, ?_⟩
  · intro v
    by_cases h : v ∈ Ioi (0:ℝ)
    · rw [kernel, indicator_of_mem h]
      exact (rate_estimate h).1
    · rw [kernel, indicator_of_notMem h]
  · rw [kernel, integral_indicator measurableSet_Ioi]
    calc
      _ ≤ ∫ v in Ioi 0, -rate v := integral_mono_ae integ (Integrable.neg ri) rb
      _ ≤ 3/5 := by rw [integral_neg, re]; linarith

end
end QuarterComparison

namespace QuarterComparison
/-- A strict lower bound from log convexity and Γ(8) = 5040. -/
theorem gamma_lower : 29/32 < Real.Gamma (7/4) := by
  have h := Real.Gamma_mul_add_mul_le_rpow_Gamma_mul_rpow_Gamma
    (s := 31/4) (t := 35/4) (a := 3/4) (b := 1/4)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  rw [show (3/4:ℝ)*(31/4)+1/4*(35/4) = (7:ℕ)+1 by norm_num,
    Real.Gamma_nat_eq_factorial] at h
  have gp (s : ℝ) (hs : 0 < s) := (Real.Gamma_pos_of_pos hs).le
  have h4 := pow_le_pow_left₀ (Nat.cast_nonneg _) h 4
  rw [mul_pow, ← Real.rpow_mul_natCast (gp _ (by norm_num)),
    ← Real.rpow_mul_natCast (gp (35/4) (by norm_num))] at h4
  norm_num [Nat.factorial] at h4
  have step : Real.Gamma (31/4) =
      (27/4)*(23/4)*(19/4)*(15/4)*(11/4)*(7/4)*Real.Gamma (7/4) := by
    rw [show (31:ℝ)/4 = 27/4+1 by norm_num, Real.Gamma_add_one (by norm_num),
      show (27:ℝ)/4 = 23/4+1 by norm_num, Real.Gamma_add_one (by norm_num),
      show (23:ℝ)/4 = 19/4+1 by norm_num, Real.Gamma_add_one (by norm_num),
      show (19:ℝ)/4 = 15/4+1 by norm_num, Real.Gamma_add_one (by norm_num),
      show (15:ℝ)/4 = 11/4+1 by norm_num, Real.Gamma_add_one (by norm_num),
      show (11:ℝ)/4 = 7/4+1 by norm_num, Real.Gamma_add_one (by norm_num)]
    ring
  rw [show (35:ℝ)/4 = 31/4+1 by norm_num, Real.Gamma_add_one (by norm_num), step] at h4
  by_contra! hbad
  have up := pow_le_pow_left₀ (gp (7/4) (by norm_num)) hbad 4
  linarith

end QuarterComparison

/-!
# Removing the freedom to rescale

Set u(t) = exp(-t/4) U(exp t), j(t) = exp(-71t/44) B(exp t).
The equation below is the transformed profile equation, including its
individual, nonzero Mellin term. The theorem derives the moment matching
by rescaling and uses equality of mass only at the last step.
-/

open MeasureTheory Real Filter Function Set

namespace QuarterComparison
noncomputable section

def moment (a : ℝ) (j : ℝ → ℝ) := ∫ t, exp (a*t) * j t
def rescale (c : ℝ) (j : ℝ → ℝ) := fun t => exp (49/44*c) * j (t+c)

structure Model (u j P Q : ℝ → ℝ) : Prop where
  tj : Test j
  tp : Test P
  tq : Test Q
  dp : ∀ t, HasDerivAt P (j t - 15/11 * P t) t
  dq : ∀ t, HasDerivAt Q (j t - 4/11 * Q t) t
  u_range : ∀ t, 0 ≤ u t ∧ u t ≤ 3
  quad : ∀ t, j t = exp (-(49/44)*t) * u t ^ 2 / 4
  positive : 0 < moment (4/11) j
  system : ∀ t, Gamma (7/4) * (exp (-(49/44)*t) * u t) =
    1/4*P t - 15/16*Q t + future kernel j t + 15/16 * exp (-(4/11)*t) * moment (4/11) j

theorem moment_rescale (a c : ℝ) (j : ℝ → ℝ) :
    moment a (rescale c j) = exp ((49/44-a)*c) * moment a j := by
  unfold moment rescale
  rw [← integral_add_right_eq_self (fun t => exp (a*t) * j t) c, ← integral_const_mul]
  refine integral_congr_ae (Eventually.of_forall fun t => ?_)
  simp only
  rw [← mul_assoc, ← mul_assoc, ← exp_add, ← exp_add]
  congr 2
  ring

theorem Test.rescale_test {j : ℝ → ℝ} (hj : Test j) (c : ℝ) : Test (rescale c j) := by
  obtain ⟨A,hA⟩ := hj.bdd
  refine ⟨continuous_const.mul (hj.shift c).cont, (hj.shift c).int.const_mul _,
    ‖exp (49/44*c)‖*A, ?_⟩
  intro t
  unfold rescale
  rw [norm_mul]
  exact mul_le_mul_of_nonneg_left (hA _) (norm_nonneg _)

private theorem der_rescale {j P : ℝ → ℝ} {a : ℝ}
    (d : ∀ t, HasDerivAt P (j t - a * P t) t) (c t : ℝ) :
    HasDerivAt (rescale c P) (rescale c j t - a * rescale c P t) t := by
  unfold rescale
  convert! ((d (t+c)).comp t ((hasDerivAt_id' t).add_const c)).const_mul (exp (49/44*c)) using 1
  ring

theorem Model.rescaled {u j P Q : ℝ → ℝ} (m : Model u j P Q) (c : ℝ) :
    Model (fun t => u (t+c)) (rescale c j) (rescale c P) (rescale c Q) := by
  refine ⟨m.tj.rescale_test _, m.tp.rescale_test _, m.tq.rescale_test _,
    der_rescale m.dp c, der_rescale m.dq c, fun t => m.u_range _, ?_, ?_, ?_⟩
  · intro t
    have e : exp (-(49/44)*t) = exp (49/44*c) * exp (-(49/44)*(t+c)) := by
      rw [← exp_add]; congr 1; ring
    rw [rescale, m.quad, e]
    ring
  · rw [moment_rescale]
    exact mul_pos (exp_pos _) m.positive
  · intro t
    have e : exp (-(49/44)*t) = exp (49/44*c) * exp (-(49/44)*(t+c)) := by
      rw [← exp_add]; congr 1; ring
    have g : exp (-(4/11)*t) * exp ((49/44-4/11)*c) =
        exp (49/44*c) * exp (-(4/11)*(t+c)) := by
      rw [← exp_add, ← exp_add]; congr 1; ring
    have f : future kernel (rescale c j) t = exp (49/44*c) * future kernel j (t+c) := by
      unfold future rescale
      rw [← integral_const_mul]
      refine integral_congr_ae (Eventually.of_forall fun v => ?_)
      simp only
      rw [add_right_comm t v c]
      ring
    rw [moment_rescale, f, rescale, rescale, e]
    linear_combination exp (49/44*c) * m.system (t+c) - 15/16 * moment (4/11) j * g

theorem future_sub {j g : ℝ → ℝ} (hj : Test j) (hg : Test g) (t : ℝ) :
    future kernel (fun x => j x - g x) t = future kernel j t - future kernel g t := by
  have integ {b : ℝ → ℝ} (hb : Test b) : Integrable (fun v => kernel v * b (t+v)) := by
    obtain ⟨C,hC⟩ := hb.bdd
    exact kernel_bound.1.mul_bdd (hb.cont.comp (continuous_const.add continuous_id)).aestronglyMeasurable
      (Eventually.of_forall fun v => hC (t+v))
  unfold future
  simp_rw [mul_sub]
  exact integral_sub (integ hj) (integ hg)

/-- Comparison after the two additional Mellin integrals have been matched. -/
theorem matched {u j P Q v g R S : ℝ → ℝ} (m : Model u j P Q) (n : Model v g R S)
    (eq : moment (4/11) j = moment (4/11) g) : j = g ∧ u = v := by
  let h (t : ℝ) := exp (-(49/44)*t) * (u t - v t)
  let w (t : ℝ) := (u t + v t)/4
  have p' (t : ℝ) : HasDerivAt (fun x => P x - R x)
      ((j t - g t) - 15/11*(P t - R t)) t := by
    convert! (m.dp t).sub (n.dp t) using 1
    ring
  have q' (t : ℝ) : HasDerivAt (fun x => Q x - S x)
      ((j t - g t) - 4/11*(Q t - S t)) t := by
    convert! (m.dq t).sub (n.dq t) using 1
    ring
  have z : ∀ t, j t - g t = 0 := by
    refine comparison (h := h) (w := w) (m.tj.sub n.tj) (m.tp.sub n.tp) (m.tq.sub n.tq)
      p' q' kernel_bound.1 kernel_bound.2.1 kernel_bound.2.2 gamma_lower ?_ ?_ ?_
    · intro t
      rw [future_sub m.tj n.tj]
      unfold h
      have m' := m.system t
      rw [eq] at m'
      linarith only [m', n.system t]
    · intro t
      unfold h w
      rw [m.quad, n.quad]
      ring
    · intro t
      unfold w
      constructor <;> linarith [(m.u_range t).1, (n.u_range t).1, (m.u_range t).2,
        (n.u_range t).2]
  refine ⟨funext fun t => sub_eq_zero.mp (z t), ?_⟩
  funext t
  have d := z t
  rw [m.quad, n.quad] at d
  have r : (u t - v t) * (u t + v t) = 0 := by
    apply mul_left_cancel₀ (exp_pos (-(49/44)*t)).ne'
    linarith
  rcases mul_eq_zero.mp r with h1|h1
  · exact sub_eq_zero.mp h1
  · linarith [(m.u_range t).1, (n.u_range t).1]

/-- At positive equal mass, no equality of the extra moment is assumed. -/
theorem uniqueness {u j P Q v g R S : ℝ → ℝ} (m : Model u j P Q) (n : Model v g R S)
    (mass : moment (27/44) j = moment (27/44) g) (pos : 0 < moment (27/44) g) :
    j = g ∧ u = v := by
  let c := (4/3) * log (moment (4/11) j / moment (4/11) g)
  have matchL : moment (4/11) j = moment (4/11) (rescale c g) := by
    rw [moment_rescale, show (49/44-4/11)*c =
      log (moment (4/11) j / moment (4/11) g) by unfold c; ring,
      exp_log (div_pos m.positive n.positive), div_mul_cancel₀ _ n.positive.ne']
  obtain ⟨a,b⟩ := matched m (n.rescaled c) matchL
  have cm := mass
  rw [a, moment_rescale] at cm
  have e : exp ((49/44-27/44)*c) = 1 := by
    apply mul_right_cancel₀ pos.ne'
    simpa only [one_mul] using cm
  have cz : c = 0 := by
    have h := congrArg log e
    rw [log_exp, log_one] at h
    linarith
  constructor
  · funext t
    simpa [rescale, cz] using congrFun a t
  · funext t
    simpa [cz] using congrFun b t

end
end QuarterComparison

/-! # A single integral equation in logarithmic coordinates

This section constructs both auxiliary functions and checks their
regularity and differential equations, starting with the full kernel.
-/

open MeasureTheory Real Filter Function Set Topology

namespace QuarterComparison
noncomputable section

def leftKernel (a : ℝ) := (Iic (0 : ℝ)).indicator (fun v => exp (a*v))
def past (a : ℝ) (j : ℝ → ℝ) := future (leftKernel a) j

def logKernel (v : ℝ) :=
  if v ≤ 0 then 1/4 * exp (15/11*v)
  else exp (15/11*v) * ((radius v - 1/4) / root (radius v) + 1/4)

theorem left_int {a : ℝ} (ha : 0 < a) : Integrable (leftKernel a) :=
  (integrableOn_exp_mul_Iic ha 0).integrable_indicator measurableSet_Iic

theorem Test.action {j k : ℝ → ℝ} (hj : Test j) (ki : Integrable k) (t : ℝ) :
    Integrable (fun v => k v * j (t+v)) := by
  obtain ⟨A,hA⟩ := hj.bdd
  exact ki.mul_bdd (hj.cont.comp (continuous_const.add continuous_id)).aestronglyMeasurable
    (Eventually.of_forall fun v => hA (t+v))

theorem past_formula (a t : ℝ) (j : ℝ → ℝ) :
    past a j t = exp (-a*t) * ∫ s in Iic t, exp (a*s) * j s := by
  rw [← integral_indicator measurableSet_Iic, ← integral_add_left_eq_self _ t,
    ← integral_const_mul]
  unfold past future leftKernel
  refine integral_congr_ae (Eventually.of_forall fun v => ?_)
  simp only [indicator, mem_Iic, add_le_iff_nonpos_right]
  by_cases h : v ≤ 0
  · simp only [h, if_true]
    rw [← mul_assoc, ← exp_add]
    congr 2
    ring
  · simp [h]

theorem past_deriv {a : ℝ} {j : ℝ → ℝ} (ha : 0 < a) (hj : Test j) (t : ℝ) :
    HasDerivAt (past a j) (j t - a * past a j t) t := by
  let f := fun s => exp (a*s) * j s
  have fc : Continuous f := by unfold f; exact (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hj.cont
  have fi (x : ℝ) : IntegrableOn f (Iic x) := by
    obtain ⟨A,hA⟩ := hj.bdd
    exact Integrable.mul_bdd (integrableOn_exp_mul_Iic ha x) hj.cont.aestronglyMeasurable
      (Eventually.of_forall hA)
  have fi' : HasDerivAt (fun x => ∫ s in Iic x, f s) (f t) t := by
    have eq : (fun x => ∫ s in Iic x, f s) =
        fun x => (∫ s in (0:ℝ)..x, f s) + ∫ s in Iic 0, f s := by
      funext x
      exact sub_eq_iff_eq_add.mp (intervalIntegral.integral_Iic_sub_Iic (fi 0) (fi x))
    rw [eq]
    exact (intervalIntegral.integral_hasDerivAt_right (fc.intervalIntegrable 0 t)
      fc.stronglyMeasurable.stronglyMeasurableAtFilter fc.continuousAt).add_const _
  have ep : exp (-a*t) * exp (a*t) = 1 := by
    rw [← exp_add, show -a*t+a*t = 0 by ring, exp_zero]
  have form : past a j = fun x => exp (-a*x) * ∫ s in Iic x, f s :=
    funext fun x => past_formula a x j
  rw [form]
  convert! (((hasDerivAt_id' t).const_mul (-a)).exp.mul fi') using 1
  change j t - a * (exp (-a*t) * ∫ s in Iic t, f s) =
     exp (-a*t) * (-a*1) * (∫ s in Iic t, f s) + exp (-a*t) * (exp (a*t) * j t)
  rw [← mul_assoc (exp (-a*t)) (exp (a*t)), ep]
  ring

theorem past_test {a : ℝ} {j : ℝ → ℝ} (ha : 0 < a) (hj : Test j) : Test (past a j) := by
  have ki := left_int ha
  refine ⟨continuous_iff_continuousAt.mpr fun t => (past_deriv ha hj t).continuousAt, ?_, ?_⟩
  · let F (p : ℝ × ℝ) := leftKernel a p.1 * j (p.2+p.1)
    have fm : Measurable F := by
      have k : Measurable (leftKernel a) :=
        (measurable_const.mul measurable_id).exp.indicator measurableSet_Iic
      exact (k.comp measurable_fst).mul (hj.cont.measurable.comp (measurable_snd.add measurable_fst))
    have fi : Integrable F (volume.prod volume) := by
      apply (integrable_prod_iff fm.aestronglyMeasurable).mpr
      refine ⟨Eventually.of_forall fun v => (hj.int.comp_add_right v).const_mul (leftKernel a v), ?_⟩
      have eq : (fun v => ∫ t, ‖F (v,t)‖) = fun v => ‖leftKernel a v‖ * ∫ t, ‖j t‖ := by
        funext v
        unfold F
        simp only [norm_mul]
        rw [integral_const_mul, integral_add_right_eq_self (fun t => ‖j t‖) v]
      rw [eq]
      exact ki.norm.mul_const _
    exact fi.integral_prod_right
  · obtain ⟨A,hA⟩ := hj.bdd
    refine ⟨∫ v, ‖leftKernel a v‖ * A, fun t => ?_⟩
    unfold past future
    refine norm_integral_le_of_norm_le (ki.norm.mul_const A) ?_
    filter_upwards with v
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_left (hA _) (norm_nonneg _)

theorem logKernel_split (v : ℝ) :
    logKernel v = 1/4 * leftKernel (15/11) v - 15/16 * leftKernel (4/11) v +
      kernel v + 15/16 * exp (4/11*v) := by
  by_cases h : v ≤ 0
  · simp [logKernel, leftKernel, kernel, indicator, h, not_lt.mpr h]
  · have e : exp (15/11*v) * radius v = exp (4/11*v) := by
      rw [radius, ← exp_add]; congr 1; ring
    simp only [logKernel, leftKernel, kernel, indicator, mem_Iic, mem_Ioi, h,
      lt_of_not_ge h, if_true, if_false, raw, remainder]
    linarith only [e]

theorem log_balance {j : ℝ → ℝ} (hj : Test j) (hm : 0 < moment (4/11) j) (t : ℝ) :
    future logKernel j t = 1/4 * past (15/11) j t - 15/16 * past (4/11) j t +
      future kernel j t + 15/16 * exp (-(4/11)*t) * moment (4/11) j := by
  let F := fun s => exp (4/11*s) * j s
  have fi : Integrable F := Integrable.of_integral_ne_zero hm.ne'
  have pi := (hj.action (left_int (by norm_num : (0:ℝ) < 15/11)) t).const_mul (1/4 : ℝ)
  have qi := (hj.action (left_int (by norm_num : (0:ℝ) < 4/11)) t).const_mul (15/16 : ℝ)
  have ki := hj.action kernel_bound.1 t
  let c := 15/16 * exp (-(4/11)*t)
  have mi := (fi.comp_add_left t).const_mul c
  have eq : (fun v => logKernel v * j (t+v)) = fun v =>
      1/4 * (leftKernel (15/11) v * j (t+v)) - 15/16 * (leftKernel (4/11) v * j (t+v)) +
      kernel v * j (t+v) + c * F (t+v) := by
    funext v
    have e : exp (4/11*v) = exp (-(4/11)*t) * exp (4/11*(t+v)) := by
      rw [← exp_add]; congr 1; ring
    rw [logKernel_split, e]
    unfold c F
    ring
  unfold past future
  have ip : Integrable (fun v => 1/4 * (leftKernel (15/11) v * j (t+v)) -
      15/16 * (leftKernel (4/11) v * j (t+v))) := pi.sub qi
  have it : Integrable (fun v => 1/4 * (leftKernel (15/11) v * j (t+v)) -
      15/16 * (leftKernel (4/11) v * j (t+v)) + kernel v * j (t+v)) := ip.add ki
  rw [eq, integral_add it mi, integral_add ip ki, integral_sub pi qi,
      integral_const_mul, integral_const_mul, integral_const_mul, integral_add_left_eq_self F t]
  rfl

/-- A single integral equation with the full kernel. -/
structure LogProfile (u j : ℝ → ℝ) : Prop where
  regular : Test j
  range_u : ∀ t, 0 ≤ u t ∧ u t ≤ 3
  quad : ∀ t, j t = exp (-(49/44)*t) * u t ^ 2 / 4
  mellin : 0 < moment (4/11) j
  balance : ∀ t, Gamma (7/4) * (exp (-(49/44)*t) * u t) = future logKernel j t

theorem LogProfile.toModel {u j : ℝ → ℝ} (m : LogProfile u j) :
    Model u j (past (15/11) j) (past (4/11) j) :=
  ⟨m.regular, past_test (by norm_num) m.regular, past_test (by norm_num) m.regular,
    past_deriv (by norm_num) m.regular, past_deriv (by norm_num) m.regular,
    m.range_u, m.quad, m.mellin, fun t => (m.balance t).trans (log_balance m.regular m.mellin t)⟩

/-- At most one log profile for any given positive mass. -/
theorem log_profile_unique {u j v g : ℝ → ℝ}
    (m : LogProfile u j) (n : LogProfile v g)
    (mass : moment (27/44) j = moment (27/44) g) (pos : 0 < moment (27/44) g) :
    j = g ∧ u = v :=
  uniqueness m.toModel n.toModel mass pos

end
end QuarterComparison

/-!
# Injectivity of the weighted Bernstein transform on the positive half-line

The finite measure used in the proof is obtained by multiplying the
density by (1 - exp(-x)) x^(1/4).  Thus no differentiability in the
Laplace variable and no moment above one is needed for injectivity.
-/

open MeasureTheory Set Filter Real Topology Function
open Bio.smoluchowski_self_similar_uniqueness

namespace QuarterComparison
noncomputable section

theorem laplace_integer_injective {f : ℝ → ℝ} (fi : IntegrableOn f (Ioi 0))
    (h : ∀ n : ℕ, (∫ x in Ioi (0:ℝ), exp (-x)^n * f x) = 0) :
    ∀ᵐ x ∂volume.restrict (Ioi 0), f x = 0 := by
  have poly (p : Polynomial ℝ) :
      IntegrableOn (fun x : ℝ => p.eval (exp (-x)) * f x) (Ioi 0) ∧
      (∫ x in Ioi (0:ℝ), p.eval (exp (-x)) * f x) = 0 := by
    induction p using Polynomial.induction_on' with
    | add p q hp hq =>
      simp_rw [Polynomial.eval_add, add_mul]
      refine ⟨Integrable.add hp.1 hq.1, ?_⟩
      rw [integral_add hp.1 hq.1, hp.2, hq.2, add_zero]
    | monomial n a =>
      have ni : IntegrableOn (fun x : ℝ => exp (-x)^n * f x) (Ioi 0) := by
        apply Integrable.bdd_mul (c := 1) fi
          ((Real.continuous_exp.comp continuous_id.neg).pow n).aestronglyMeasurable
        filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
        change ‖exp (-x)^n‖ ≤ 1
        rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        exact pow_le_one₀ (exp_pos _).le (exp_le_one_iff.mpr (neg_nonpos.mpr (le_of_lt hx)))
      simp_rw [Polynomial.eval_monomial, mul_assoc]
      exact ⟨Integrable.const_mul ni _, by rw [integral_const_mul, h, mul_zero]⟩
  apply ae_eq_zero_of_integral_contDiff_smul_eq_zero (Integrable.locallyIntegrable fi)
  intro g hg hs
  obtain ⟨B,hB⟩ := hs.isCompact.bddAbove
  let L := B+1
  have gz (x : ℝ) (hx : L ≤ x) : g x = 0 := by
    by_contra hn
    have h' : x ≤ B := hB (subset_tsupport g hn)
    unfold L at hx
    linarith
  let G (s : ℝ) := g (-log (max (exp (-L)) s))
  have gc : Continuous G := by
    have nn (s : ℝ) : max (exp (-L)) s ≠ 0 := ((exp_pos _).trans_le (le_max_left _ s)).ne'
    exact hg.continuous.comp ((continuous_const.max continuous_id).log nn).neg
  have eq (x : ℝ) : G (exp (-x)) = g x := by
    unfold G
    rcases le_total x L with hh|hh
    · rw [max_eq_right (exp_le_exp.mpr (neg_le_neg hh)), log_exp, neg_neg]
    · rw [max_eq_left (exp_le_exp.mpr (neg_le_neg hh)), log_exp, neg_neg,
        gz L le_rfl, gz x hh]
  obtain ⟨A,hA⟩ := hs.exists_bound_of_continuous hg.continuous
  have gi : IntegrableOn (fun x => g x * f x) (Ioi 0) :=
    Integrable.bdd_mul fi hg.continuous.aestronglyMeasurable (Eventually.of_forall hA)
  simp only [smul_eq_mul]
  apply norm_le_zero_iff.mp
  apply le_of_forall_pos_le_add
  intro ε hε
  let N := ∫ x in Ioi (0:ℝ), ‖f x‖
  have n0 : 0 ≤ N := integral_nonneg (fun _ => norm_nonneg _)
  let d := ε / (N+1)
  have dp : 0 < d := by unfold d; positivity
  obtain ⟨p,hp⟩ := exists_polynomial_near_of_continuousOn 0 1 G gc.continuousOn d dp
  have cmp : ‖∫ x in Ioi (0:ℝ), g x*f x - p.eval (exp (-x))*f x‖ ≤
      ∫ x in Ioi (0:ℝ), d*‖f x‖ := by
    refine norm_integral_le_of_norm_le ((Integrable.norm fi).const_mul d) ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    have lb : exp (-x) ∈ Icc (0:ℝ) 1 :=
      ⟨(exp_pos _).le, exp_le_one_iff.mpr (neg_nonpos.mpr (le_of_lt hx))⟩
    have small := hp _ lb
    rw [eq, abs_sub_comm] at small
    rw [← sub_mul, norm_mul, Real.norm_eq_abs (g x - _)]
    exact mul_le_mul_of_nonneg_right small.le (norm_nonneg _)
  rw [integral_sub gi (poly p).1, (poly p).2, sub_zero, integral_const_mul] at cmp
  have a : d*(N+1) = ε := div_mul_cancel₀ _ (by positivity)
  change _ ≤ d*N at cmp
  linarith

def cut (f : ℝ → ℝ) (q x : ℝ) := (1-exp (q*(-x))) * weighted f x
def U (f : ℝ → ℝ) (q : ℝ) := ∫ x in Ioi 0, cut f q x
def logU (f : ℝ → ℝ) (t : ℝ) := exp (-(1/4)*t) * U f (exp t)

theorem cut_integrable {f : ℝ → ℝ} (fi : IntegrableOn (fun x => x * f x) (Ioi 0))
    {q : ℝ} (hq : 0 ≤ q) : IntegrableOn (cut f q) (Ioi 0) := by
  let b (x : ℝ) := ((1 - exp (q*(-x))) * x^((1:ℝ)/4)) / x
  have bm : Measurable b := by unfold b; fun_prop (disch := intros; norm_num)
  have bd : ∀ᵐ x ∂volume.restrict (Ioi 0), ‖b x‖ ≤ q+1 := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    have xp : 0 < x := hx
    have pos : 0 ≤ 1 - exp (q*(-x)) := sub_nonneg.mpr
      (exp_le_one_iff.mpr (mul_nonpos_of_nonneg_of_nonpos hq (by linarith)))
    unfold b
    rw [Real.norm_eq_abs, abs_of_nonneg (by positivity), div_le_iff₀ xp]
    rcases le_total x 1 with xu|xl
    · have s := Real.rpow_le_one xp.le xu (show (0:ℝ) ≤ 1/4 by norm_num)
      have a : 1 - exp (q*(-x)) ≤ q*x := by linarith [add_one_le_exp (q*(-x))]
      linarith [mul_le_mul_of_nonneg_left s pos]
    · have s : x ^ ((1:ℝ)/4) ≤ x := by
        simpa using Real.rpow_le_rpow_of_exponent_le xl (show (1:ℝ)/4 ≤ 1 by norm_num)
      have a := mul_le_mul_of_nonneg_right
        (show 1 - exp (q*(-x)) ≤ 1 by linarith [exp_pos (q*(-x))])
        (Real.rpow_nonneg xp.le ((1:ℝ)/4))
      linarith [mul_nonneg hq xp.le]
  have bi : IntegrableOn (fun x => b x * (x*f x)) (Ioi 0) :=
    Integrable.bdd_mul fi bm.aestronglyMeasurable bd
  apply bi.congr_fun _ measurableSet_Ioi
  intro x hx
  have xp : 0 < x := hx
  simp only [cut, weighted, b]
  field_simp

theorem U_increment {f : ℝ → ℝ} (fi : IntegrableOn (fun x => x * f x) (Ioi 0)) (n : ℕ) :
    (∫ x in Ioi (0:ℝ), exp (-x)^n * cut f 1 x) = U f (n+1) - U f n ∧
    IntegrableOn (fun x => exp (-x)^n * cut f 1 x) (Ioi 0) := by
  have eq : (fun x => exp (-x)^n * cut f 1 x) = fun x => cut f (n+1) x - cut f n x := by
    funext x
    unfold cut
    rw [add_mul, one_mul, exp_add, exp_nat_mul]
    ring
  rw [eq]
  have a := cut_integrable fi (q := n+1) (by positivity)
  have b := cut_integrable fi (q := n) (by positivity)
  exact ⟨integral_sub a b, Integrable.sub a b⟩

theorem logU_injective {f g : ℝ → ℝ}
    (fi : IntegrableOn (fun x => x*f x) (Ioi 0)) (gi : IntegrableOn (fun x => x*g x) (Ioi 0))
    (eq : logU f = logU g) : f =ᵐ[volume.restrict (Ioi 0)] g := by
  have same (q : ℝ) (hq : 0 ≤ q) : U f q = U g q := by
    rcases hq.eq_or_lt with h|h
    · rw [← h]
      simp [U, cut]
    have e := congrFun eq (log q)
    unfold logU at e
    rw [exp_log h] at e
    exact mul_left_cancel₀ (exp_pos _).ne' e
  have di := Integrable.sub (cut_integrable fi (q := 1) (by norm_num))
    (cut_integrable gi (q := 1) (by norm_num))
  have vanish : ∀ᵐ x ∂volume.restrict (Ioi 0), cut f 1 x - cut g 1 x = 0 := by
    apply laplace_integer_injective (f := fun x => cut f 1 x - cut g 1 x) di
    intro n
    simp_rw [mul_sub]
    rw [integral_sub (U_increment fi n).2 (U_increment gi n).2,
        (U_increment fi n).1, (U_increment gi n).1, same _ (by positivity), same _ (by positivity)]
    ring
  filter_upwards [vanish, ae_restrict_mem measurableSet_Ioi] with x hz hx
  have xp : 0 < x := hx
  have cn : 0 < 1 - exp (1*(-x)) := sub_pos.mpr (exp_lt_one_iff.mpr (by linarith))
  exact mul_left_cancel₀ (Real.rpow_pos_of_pos xp ((1:ℝ)/4)).ne'
    (mul_left_cancel₀ cn.ne' (sub_eq_zero.mp hz))

end
end QuarterComparison

/-!
# Reduction of the exact quarter-power claim

The premise concerns a single profile. The theorem profile_laws below
constructs it from the flux equation.
-/

namespace QuarterComparison
noncomputable section

open MeasureTheory Set Real
open Bio.smoluchowski_self_similar_uniqueness

def logJ (f : ℝ → ℝ) (t : ℝ) := exp (-(49/44)*t) * logU f t ^ 2 / 4

/-- The four single-profile estimates and the mass formula. -/
structure ImageLaws (M : ℝ) (f : ℝ → ℝ) : Prop where
  regular : Test (logJ f)
  bound : ∀ t, 0 ≤ logU f t ∧ logU f t ≤ 3
  mellin : 0 < moment (4/11) (logJ f)
  balance : ∀ t, Gamma (7/4) * (exp (-(49/44)*t) * logU f t) = future logKernel (logJ f) t
  mass : moment (27/44) (logJ f) = M

theorem ImageLaws.asLog {M : ℝ} {f : ℝ → ℝ} (i : ImageLaws M f) :
    LogProfile (logU f) (logJ f) :=
  ⟨i.regular, i.bound, fun _ => rfl, i.mellin, i.balance⟩

theorem reduction
    (laws : ∀ M : ℝ, 0 < M → ∀ f : ℝ → ℝ, IsProfile M f → ImageLaws M f) :
    ∀ M : ℝ, 0 < M → ∀ f g : ℝ → ℝ, IsProfile M f → IsProfile M g →
      f =ᵐ[volume.restrict (Ioi 0)] g := by
  intro M pos f g pf pg
  have a := laws M pos f pf
  have b := laws M pos g pg
  have z := log_profile_unique a.asLog b.asLog (a.mass.trans b.mass.symm) (b.mass.symm ▸ pos)
  exact logU_injective pf.2.1 pg.2.1 z.2

end
end QuarterComparison

/-! # Transforming the flux of a single profile without separating gain and loss -/

namespace QuarterComparison
noncomputable section
open MeasureTheory Real Set Filter Function Topology
open Bio.smoluchowski_self_similar_uniqueness

theorem profile_measurable {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) : AEStronglyMeasurable f (volume.restrict (Ioi (0 : ℝ))) := by
  have hf : AEStronglyMeasurable (fun x => x*f x) (volume.restrict (Ioi (0 : ℝ))) := Integrable.aestronglyMeasurable p.2.1
  have iv : Measurable (fun x : ℝ => x⁻¹) := measurable_id.inv
  refine (iv.aestronglyMeasurable.mul hf).congr ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
  exact inv_mul_cancel_left₀ (show 0 < x from hx).ne' _

theorem weight_measurable {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) : AEStronglyMeasurable (weighted f) (volume.restrict (Ioi (0 : ℝ))) :=
  (Real.continuous_rpow_const (by norm_num : (0:ℝ) ≤ 1/4)).aestronglyMeasurable.mul
    (profile_measurable p)

theorem weight_nonneg {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) : ∀ᵐ x ∂(volume.restrict (Ioi (0 : ℝ))), 0 ≤ weighted f x := by
  filter_upwards [p.1, ae_restrict_mem measurableSet_Ioi] with x hf hx
  exact mul_nonneg (rpow_nonneg (le_of_lt hx) _) hf

theorem nonneg_product {μ ν : Measure ℝ} [SFinite ν] {F : ℝ → ℝ → ℝ} {g : ℝ → ℝ}
    (fm : AEStronglyMeasurable (uncurry F) (μ.prod ν))
    (gi : Integrable g μ)
    (sec : ∀ᵐ x ∂μ, Integrable (F x) ν ∧ (∀ᵐ y ∂ν, 0 ≤ F x y) ∧
      (∫ y, F x y ∂ν) = g x) : Integrable (uncurry F) (μ.prod ν) := by
  apply (integrable_prod_iff fm).mpr
  refine ⟨sec.mono fun _ h => h.1, gi.congr ?_⟩
  filter_upwards [sec] with x h
  rw [← h.2.2]
  exact integral_congr_ae (h.2.1.mono fun y hy => (Real.norm_of_nonneg hy).symm)

def H (f : ℝ → ℝ) (s : ℝ) := ∫ z in Ioi 0, (Ioi s).indicator (weighted f) z

theorem H_eq (f : ℝ → ℝ) {s : ℝ} (hs : 0 ≤ s) :
    H f s = ∫ z in Ioi s, weighted f z := by
  rw [H, setIntegral_indicator measurableSet_Ioi, inter_eq_self_of_subset_right (Ioi_subset_Ioi hs)]

theorem H_measurable {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) : Measurable (H f) := by
  let wm := weight_measurable p
  let W := wm.mk (weighted f)
  let F (x : ℝ × ℝ) := (Ioi x.1).indicator W x.2
  have fm : Measurable F := by
    have h : Measurable W := wm.stronglyMeasurable_mk.measurable
    exact (h.comp measurable_snd).indicator (measurableSet_lt measurable_fst measurable_snd)
  have eq : H f = fun s => ∫ z in Ioi 0, F (s,z) := by
    funext s
    exact integral_congr_ae (wm.ae_eq_mk.mono fun z hz => by
      simp only [F, indicator, W, mem_Ioi, hz])
  rw [eq]
  exact fm.stronglyMeasurable.integral_prod_right'.measurable

theorem H_nonneg {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (s : ℝ) : 0 ≤ H f s := by
  apply integral_nonneg_of_ae
  filter_upwards [weight_nonneg p] with z hz
  simp only [indicator]
  split <;> first | exact hz | exact le_rfl

theorem H_laplace {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 < q) :
    (∫ s in Ioi (0:ℝ), exp (-q*s) * H f s) = q⁻¹ * U f q := by
  let F (z s : ℝ) := (Iio z).indicator (fun x => exp (-q*x) * weighted f z) s
  have fm : AEStronglyMeasurable (uncurry F) ((volume.restrict (Ioi (0 : ℝ))).prod (volume.restrict (Ioi (0 : ℝ)))) := by
    have a : Measurable (fun v : ℝ × ℝ => exp (-q * v.2)) := by fun_prop
    exact (a.aestronglyMeasurable.mul (weight_measurable p).comp_fst).indicator
      (measurableSet_lt measurable_snd measurable_fst)
  have ei := integrableOn_exp_mul_Ioi (neg_lt_zero.mpr hq) 0
  have left (z : ℝ) (hz : 0 < z) : (∫ s in Ioi 0, F z s) = q⁻¹ * cut f q z := by
    unfold F cut
    rw [setIntegral_indicator measurableSet_Iio, Ioi_inter_Iio, integral_mul_const,
      ← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le hz.le,
      ← intervalIntegral.integral_Ioi_sub_Ioi ei hz.le,
      integral_exp_mul_Ioi (neg_lt_zero.mpr hq), integral_exp_mul_Ioi (neg_lt_zero.mpr hq)]
    rw [mul_zero, exp_zero, neg_mul, mul_neg]
    ring
  have fi : Integrable (uncurry F) ((volume.restrict (Ioi (0 : ℝ))).prod (volume.restrict (Ioi (0 : ℝ)))) := by
    apply nonneg_product fm (Integrable.const_mul (cut_integrable p.2.1 hq.le) q⁻¹)
    filter_upwards [ae_restrict_mem measurableSet_Ioi, weight_nonneg p] with z hz hw
    refine ⟨(Integrable.mul_const ei (weighted f z)).indicator measurableSet_Iio, ?_, left z hz⟩
    filter_upwards with s
    unfold F
    exact indicator_nonneg (fun x _ => mul_nonneg (exp_pos _).le hw) _
  calc
    _ = ∫ s in Ioi 0, ∫ z in Ioi 0, F z s := by
      apply integral_congr_ae
      filter_upwards with s
      rw [H, ← integral_const_mul]
      apply integral_congr_ae
      filter_upwards with z
      by_cases h : s < z <;> simp [F, indicator, h]
    _ = ∫ z in Ioi 0, ∫ s in Ioi 0, F z s := (integral_integral_swap fi).symm
    _ = _ := by
      rw [U, ← integral_const_mul]
      apply integral_congr_ae
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with z hz using left z hz
end
end QuarterComparison

/-! ## Laplace transform of the mass crossing a positive size -/

namespace QuarterComparison
noncomputable section
open MeasureTheory Real Set Filter Function Topology
open Bio.smoluchowski_self_similar_uniqueness

def dB (f : ℝ → ℝ) (q x : ℝ) := q * exp (-q*x) * (x^2*f x)
def dU (f : ℝ → ℝ) (q x : ℝ) := exp (-q*x) * (x * weighted f x)
def b (s : ℝ) := 1 - (1+s) * exp (-s)
def B (f : ℝ → ℝ) (q : ℝ) := ∫ x in Ioi 0, b (q*x) * f x

theorem texp {s : ℝ} (_hs : 0 ≤ s) : s * exp (-s) ≤ 1 := by
  rw [exp_neg, ← div_eq_mul_inv, div_le_iff₀ (exp_pos _)]
  linarith [add_one_le_exp s]

theorem dB_bound {f : ℝ → ℝ} {x q : ℝ} (hq : 0 < q) (hx : 0 < x) :
    ‖dB f q x‖ ≤ ‖x * f x‖ := by
  have t : q*x*exp (-(q*x)) ≤ 1 := texp (mul_pos hq hx).le
  have e : dB f q x = (q*x*exp (-(q*x))) * (x*f x) := by
    unfold dB
    rw [neg_mul]
    ring
  rw [e, norm_mul, Real.norm_eq_abs _, abs_of_nonneg (by positivity)]
  exact mul_le_of_le_one_left (norm_nonneg _) t

theorem dB_int {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 < q) : Integrable (dB f q) (volume.restrict (Ioi (0 : ℝ))) := by
  have m : Measurable (fun x : ℝ => q*exp (-q*x)) := by fun_prop
  have m2 : Measurable (fun x : ℝ => x^2) := by fun_prop
  apply Integrable.mono p.2.1 (m.aestronglyMeasurable.mul
    (m2.aestronglyMeasurable.mul (profile_measurable p)))
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx using dB_bound hq hx

theorem integral_shift {y : ℝ} (F : ℝ → ℝ) :
    (∫ x in Ioi y, F x) = ∫ s in Ioi 0, F (y+s) := by
  rw [← integral_indicator measurableSet_Ioi, ← integral_add_left_eq_self _ y,
    ← integral_indicator measurableSet_Ioi]
  refine integral_congr_ae (Eventually.of_forall fun s => ?_)
  simp [indicator]

/-- The flux equation gives twice the derivative of B as U times its derivative. -/
theorem flux_laplace {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 < q) :
    2 * (∫ x in Ioi 0, dB f q x) = (∫ y in Ioi 0, dU f q y) * U f q := by
  let F (x y : ℝ) := (Iio x).indicator
    (fun z => q*exp (-q*x) * (z * weighted f z * H f (x-z))) y
  have fm : AEStronglyMeasurable (uncurry F) ((volume.restrict (Ioi (0 : ℝ))).prod (volume.restrict (Ioi (0 : ℝ)))) := by
    have a : Measurable (fun v : ℝ × ℝ => q*exp (-q*v.1)) := by fun_prop
    have b : Measurable (fun v : ℝ × ℝ => H f (v.1-v.2)) :=
      (H_measurable p).comp (measurable_fst.sub measurable_snd)
    exact (a.aestronglyMeasurable.mul
      ((measurable_snd.aestronglyMeasurable.mul (weight_measurable p).comp_snd).mul
        b.aestronglyMeasurable)).indicator (measurableSet_lt measurable_snd measurable_fst)
  have sec : ∀ᵐ x ∂(volume.restrict (Ioi (0 : ℝ))), Integrable (F x) (volume.restrict (Ioi (0 : ℝ))) ∧ (∀ᵐ y ∂(volume.restrict (Ioi (0 : ℝ))), 0 ≤ F x y) ∧
      (∫ y in Ioi 0, F x y) = 2 * dB f q x := by
    filter_upwards [p.2.2.2.2] with x hx
    have eq : F x = (Iio x).indicator (fun z => q*exp (-q*x) * crossing f x z) := by
      funext y
      by_cases h : y < x
      · simp only [F, indicator, mem_Iio, h, if_true, crossing, H_eq f (sub_nonneg.mpr h.le)]
      · simp [F, indicator, h]
    refine ⟨?_, ?_, ?_⟩
    · rw [eq, integrable_indicator_iff measurableSet_Iio]
      unfold IntegrableOn
      rw [Measure.restrict_restrict measurableSet_Iio, inter_comm, Ioi_inter_Iio]
      exact Integrable.const_mul hx.1 _
    · filter_upwards [ae_restrict_mem measurableSet_Ioi, weight_nonneg p] with y hy hw
      unfold F
      rw [indicator]
      split
      · exact mul_nonneg (mul_pos hq (exp_pos _)).le
          (mul_nonneg (mul_nonneg (le_of_lt hy) hw) (H_nonneg p _))
      · exact le_rfl
    · rw [eq, setIntegral_indicator measurableSet_Iio, Ioi_inter_Iio, integral_const_mul, ← hx.2]
      unfold dB
      ring
  have fi : Integrable (uncurry F) ((volume.restrict (Ioi (0 : ℝ))).prod (volume.restrict (Ioi (0 : ℝ)))) :=
    nonneg_product fm ((dB_int p hq).const_mul 2) sec
  rw [← integral_const_mul, ← integral_mul_const]
  calc
    _ = ∫ x in Ioi 0, ∫ y in Ioi 0, F x y :=
      integral_congr_ae (sec.mono fun _ hx => hx.2.2.symm)
    _ = ∫ y in Ioi 0, ∫ x in Ioi 0, F x y := integral_integral_swap fi
    _ = _ := by
      apply integral_congr_ae
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with y hy
      have e : (fun x => F x y) = (Ioi y).indicator
          (fun x => q*exp (-q*x) * (y*weighted f y*H f (x-y))) := by
        funext x
        by_cases h : y < x <;> simp [F, indicator, h]
      rw [e, setIntegral_indicator measurableSet_Ioi,
        inter_eq_self_of_subset_right (Ioi_subset_Ioi (le_of_lt hy)), integral_shift]
      have m : (fun s => q*exp (-q*(y+s)) * (y*weighted f y*H f (y+s-y))) =
          (fun s => (q*dU f q y) * (exp (-q*s)*H f s)) := by
        funext s
        rw [add_sub_cancel_left, mul_add, exp_add]
        unfold dU
        ring
      rw [m, integral_const_mul, H_laplace p hq]
      field_simp
end
end QuarterComparison

/-! ## Differentiation and the quadratic identity -/

namespace QuarterComparison
noncomputable section
open MeasureTheory Real Set Filter Function Topology
open Bio.smoluchowski_self_similar_uniqueness

theorem b_bounds {s : ℝ} (h : 0 ≤ s) : 0 ≤ b s ∧ b s ≤ s ∧ b s ≤ 1 := by
  unfold b
  have h1 : (1+s)*exp (-s) ≤ 1 := by
    rw [exp_neg, ← div_eq_mul_inv, div_le_iff₀ (exp_pos _)]
    linarith [add_one_le_exp s]
  refine ⟨by linarith, ?_, ?_⟩
  · linarith [one_sub_le_exp_neg s, mul_nonneg h (exp_pos (-s)).le]
  · linarith [mul_nonneg h (exp_pos (-s)).le, exp_pos (-s)]

theorem B_meas {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (q : ℝ) :
    AEStronglyMeasurable (fun x => b (q*x) * f x) (volume.restrict (Ioi (0 : ℝ))) := by
  have c : Continuous (fun x => b (q*x)) := by unfold b; fun_prop
  exact c.aestronglyMeasurable.mul (profile_measurable p)

theorem b_major {f : ℝ → ℝ} {x q d : ℝ} (h : 0 ≤ q) (hd : q ≤ d) (xp : 0 < x) :
    ‖b (q*x)*f x‖ ≤ d*‖x*f x‖ := by
  obtain ⟨h0,h1,_⟩ := b_bounds (mul_nonneg h xp.le)
  rw [norm_mul, norm_mul x, Real.norm_of_nonneg h0, Real.norm_of_nonneg xp.le, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h1.trans (mul_le_mul_of_nonneg_right hd xp.le)) (norm_nonneg _)

theorem B_int {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 ≤ q) : Integrable (fun x => b (q*x) * f x) (volume.restrict (Ioi (0 : ℝ))) := by
  apply Integrable.mono' ((Integrable.norm p.2.1).const_mul q) (B_meas p q)
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx using b_major hq le_rfl hx

theorem B_diff {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 < q) :
    HasDerivAt (B f) (∫ x in Ioi 0, dB f q x) q := by
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (F := fun r x => b (r*x)*f x) (F' := dB f) (Ioi_mem_nhds hq)
    (Eventually.of_forall (B_meas p)) (B_int p hq.le)
    (dB_int p hq).aestronglyMeasurable ?_ (Integrable.norm p.2.1) ?_).2
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx r hr using dB_bound hr hx
  · filter_upwards with x r _
    have d := (hasDerivAt_id' r).mul_const x
    unfold b dB
    convert! ((((d.const_add 1).mul d.neg.exp).const_sub 1).mul_const (f x)) using 1
    simp only [Pi.neg_apply, neg_mul]
    ring

theorem dU_bound {f : ℝ → ℝ} {q : ℝ} {x r : ℝ} (hq : 0 < q) (hr : q ≤ r) (hx : 0 < x) :
    ‖dU f r x‖ ≤ (1+q⁻¹)*‖x * f x‖ := by
  have hp := Real.rpow_pos_of_pos hx ((1:ℝ)/4)
  have e : dU f r x = (exp (-r*x) * x^((1:ℝ)/4)) * (x*f x) := by
    unfold dU weighted
    ring
  have a : exp (-r*x) ≤ 1 := exp_le_one_iff.mpr
    (mul_nonpos_of_nonpos_of_nonneg (by linarith) hx.le)
  have bnd : exp (-r*x) * x ≤ q⁻¹ := by
    rw [← one_div, le_div_iff₀ hq]
    have b' := texp (mul_nonneg (hq.le.trans hr) hx.le)
    rw [← neg_mul] at b'
    linarith [mul_le_mul_of_nonneg_left hr (mul_pos (exp_pos (-r*x)) hx).le]
  rw [e, norm_mul, Real.norm_of_nonneg (mul_pos (exp_pos _) hp).le]
  apply mul_le_mul_of_nonneg_right _ (norm_nonneg _)
  rcases le_total x 1 with h|h
  · have s := Real.rpow_le_one hx.le h (show (0:ℝ) ≤ 1/4 by norm_num)
    linarith [mul_le_mul_of_nonneg_left s (exp_pos (-r*x)).le, inv_pos.mpr hq]
  · have s : x ^ ((1:ℝ)/4) ≤ x := by
      simpa using Real.rpow_le_rpow_of_exponent_le h (show (1:ℝ)/4 ≤ 1 by norm_num)
    linarith [mul_le_mul_of_nonneg_left s (exp_pos (-r*x)).le]

theorem U_diff {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 < q) :
    HasDerivAt (U f) (∫ x in Ioi 0, dU f q x) q := by
  have m : Measurable (fun x : ℝ => exp (-q*x)) := by fun_prop
  have hm : AEStronglyMeasurable (dU f q) (volume.restrict (Ioi (0 : ℝ))) :=
    m.aestronglyMeasurable.mul (measurable_id.aestronglyMeasurable.mul (weight_measurable p))
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (F := cut f) (F' := dU f)
    (Ioi_mem_nhds (show q/2 < q by linarith)) ?_ (cut_integrable p.2.1 hq.le) hm ?_
    ((Integrable.norm p.2.1).const_mul (1+(q/2)⁻¹)) ?_).2
  · filter_upwards [Ioi_mem_nhds hq] with r hr
    exact Integrable.aestronglyMeasurable (cut_integrable p.2.1 (le_of_lt hr))
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx r hr
    exact dU_bound (by positivity : 0 < q/2) (le_of_lt hr) hx
  · filter_upwards with x r _
    unfold cut dU
    convert! ((((hasDerivAt_id' r).mul_const (-x)).exp.const_sub 1).mul_const (weighted f x)) using 1
    simp only [neg_mul, mul_neg]
    ring

theorem B_cont {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) : ContinuousOn (B f) (Ici 0) := by
  intro r hr
  refine continuousWithinAt_of_dominated (F := fun v x => b (v*x)*f x)
    (Eventually.of_forall (B_meas p)) ?_ ((Integrable.norm p.2.1).const_mul (r+1)) ?_
  · filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds
      (Iio_mem_nhds (lt_add_one r))] with v hv hv'
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx using b_major hv (le_of_lt hv') hx
  · filter_upwards with x
    apply Continuous.continuousWithinAt
    unfold b
    fun_prop

theorem U_cont {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) : ContinuousOn (U f) (Ici 0) := by
  intro r hr
  have rp : 0 ≤ r := hr
  refine continuousWithinAt_of_dominated (F := cut f) ?_ ?_
    (Integrable.norm (cut_integrable p.2.1 (q := r+1) (by linarith))) ?_
  · filter_upwards [self_mem_nhdsWithin] with v hv
    exact Integrable.aestronglyMeasurable (cut_integrable p.2.1 hv)
  · filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds
      (Iio_mem_nhds (lt_add_one r))] with v hv hv'
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    have xp : 0 < x := hx
    have a : 0 ≤ 1 - exp (v*(-x)) :=
      sub_nonneg.mpr (exp_le_one_iff.mpr (mul_nonpos_of_nonneg_of_nonpos hv (by linarith)))
    have b' : 1 - exp (v*(-x)) ≤ 1 - exp ((r+1)*(-x)) :=
      sub_le_sub_left (exp_le_exp.mpr (mul_le_mul_of_nonpos_right (le_of_lt hv') (by linarith))) _
    unfold cut
    rw [norm_mul, norm_mul, Real.norm_of_nonneg a, Real.norm_of_nonneg (a.trans b')]
    exact mul_le_mul_of_nonneg_right b' (norm_nonneg _)
  · filter_upwards with x
    apply Continuous.continuousWithinAt
    unfold cut
    fun_prop

/-- The integral profile equation implies the quadratic relation for all nonnegative q. -/
theorem quadratic {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 ≤ q) : B f q = U f q ^ 2 / 4 := by
  let F := fun r => B f r - U f r ^ 2 / 4
  have fc : ContinuousOn F (Ici 0) :=
    (B_cont p).sub (((U_cont p).pow 2).div_const 4)
  have d : ∀ r ∈ interior (Ici (0:ℝ)), HasDerivWithinAt F 0 (interior (Ici 0)) r := by
    rw [interior_Ici]
    intro r hr
    apply HasDerivAt.hasDerivWithinAt
    unfold F
    convert! (B_diff p hr).sub (((U_diff p hr).pow 2).div_const (4:ℝ)) using 1
    norm_num
    linarith [flux_laplace p hr]
  have m : MonotoneOn F (Ici 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici _) fc d (fun _ _ => le_rfl)
  have n : AntitoneOn F (Ici 0) :=
    antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici _) fc d (fun _ _ => le_rfl)
  have a : F 0 = F q := le_antisymm (m (by simp) hq hq) (n (by simp) hq hq)
  have z : F 0 = 0 := by simp [F, B, U, b, cut]
  exact sub_eq_zero.mp (a.symm.trans z)
end
end QuarterComparison

/-! ## Bounds on a single profile -/

namespace QuarterComparison
noncomputable section
open MeasureTheory Real Set Filter Function Topology
open Bio.smoluchowski_self_similar_uniqueness

theorem b_scalar {s : ℝ} (hs : 0 < s) :
    b s ≤ 3/4 * s^((1:ℝ)/4) * (1-exp (-s)) := by
  let x := s^((1:ℝ)/4)
  have xp : 0 < x := rpow_pos_of_pos hs _
  have e : x^4 = s := by
    unfold x
    rw [← rpow_mul_natCast hs.le]; norm_num
  have m := QuarterBounds.scalar_bound xp
  rw [e] at m
  have ed := sub_pos.mpr (one_lt_exp_iff.mpr hs)
  have hn : 0 ≤ s/(exp s - 1) := by positivity
  have m1 : 1 - s/(exp s-1) ≤ 3/4 * x :=
    (div_le_iff₀ xp).mp (by linarith)
  have eq : b s = (1-s/(exp s-1))*(1-exp (-s)) := by
    unfold b
    rw [exp_neg]
    field_simp
    ring
  rw [eq]
  exact mul_le_mul_of_nonneg_right m1 (sub_nonneg.mpr (exp_le_one_iff.mpr (by linarith)))

theorem U_nonneg {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 ≤ q) : 0 ≤ U f q := by
  apply integral_nonneg_of_ae
  filter_upwards [weight_nonneg p, ae_restrict_mem measurableSet_Ioi] with x hw hx
  exact mul_nonneg (sub_nonneg.mpr (exp_le_one_iff.mpr
    (mul_nonpos_of_nonneg_of_nonpos hq (neg_nonpos.mpr (le_of_lt hx))))) hw

theorem U_bound {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 < q) : U f q ≤ 3 * q^((1:ℝ)/4) := by
  have a : B f q ≤ (3/4 * q^((1:ℝ)/4)) * U f q := by
    rw [B, U, ← integral_const_mul]
    refine integral_mono_ae (B_int p hq.le) (Integrable.const_mul (cut_integrable p.2.1 hq.le) _) ?_
    filter_upwards [p.1, ae_restrict_mem measurableSet_Ioi] with x hf hx
    have xp : 0 < x := hx
    have m := mul_le_mul_of_nonneg_right (b_scalar (mul_pos hq xp)) hf
    rw [Real.mul_rpow hq.le xp.le, ← mul_neg] at m
    unfold cut weighted
    linarith only [m]
  rw [quadratic p hq.le] at a
  by_contra! h
  have h' : 0 < U f q := (show 0 < 3 * q^((1:ℝ)/4) by positivity).trans h
  linarith [mul_lt_mul_of_pos_right h h']

theorem logU_bound {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (t : ℝ) : 0 ≤ logU f t ∧ logU f t ≤ 3 := by
  have h := U_bound p (exp_pos t)
  unfold logU
  refine ⟨mul_nonneg (exp_pos _).le (U_nonneg p (exp_pos _).le), ?_⟩
  apply (mul_le_mul_of_nonneg_left h (exp_pos (-(1/4)*t)).le).trans
  rw [Real.rpow_def_of_pos (exp_pos _), log_exp, mul_left_comm, ← exp_add]
  norm_num [show -(1/4:ℝ)*t + t*(1/4) = 0 by ring]
  linarith

theorem U_small {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hq : 0 < q) : U f q ≤ q^((3:ℝ)/4) * M := by
  have e := p.2.2.1
  rw [← e, U, ← integral_const_mul]
  refine integral_mono_ae (cut_integrable p.2.1 hq.le) (Integrable.const_mul p.2.1 _) ?_
  filter_upwards [p.1, ae_restrict_mem measurableSet_Ioi] with x hf hx
  have xp : 0 < x := hx
  have qp := mul_pos hq xp
  have a : 1-exp (-(q*x)) ≤ (q*x)^((3:ℝ)/4) := by
    rcases le_total (q*x) 1 with h|h
    · have b' : q*x ≤ (q*x)^((3:ℝ)/4) := by
        simpa using rpow_le_rpow_of_exponent_ge qp h (show (3:ℝ)/4 ≤ 1 by norm_num)
      linarith [one_sub_le_exp_neg (q*x)]
    · linarith [one_le_rpow h (by norm_num : (0:ℝ) ≤ 3/4), exp_pos (-(q*x))]
  rw [Real.mul_rpow hq.le xp.le, ← mul_neg] at a
  have r : x^((3:ℝ)/4) * x^((1:ℝ)/4) = x := by
    rw [← rpow_add xp]; norm_num
  unfold cut weighted
  calc
    _ ≤ (q^((3:ℝ)/4)*x^((3:ℝ)/4)) * (x^((1:ℝ)/4)*f x) :=
      mul_le_mul_of_nonneg_right a (mul_nonneg (rpow_nonneg xp.le _) hf)
    _ = _ := by rw [mul_assoc, ← mul_assoc (x^((3:ℝ)/4)), r]

theorem logJ_B {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (t : ℝ) :
    logJ f t = exp (-(71/44)*t) * B f (exp t) := by
  rw [quadratic p (exp_pos t).le, logJ, logU, mul_pow, ← exp_nat_mul, ← mul_assoc, ← exp_add]
  rw [show -(49/44:ℝ)*t + ↑(2:ℕ)* (-(1/4)*t) = -(71/44)*t by push_cast; ring]
  ring

theorem logJ_cont {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) : Continuous (logJ f) := by
  have c : Continuous (fun t => U f (exp t)) :=
    (U_cont p).comp_continuous continuous_exp (fun t => (exp_pos t).le)
  unfold logJ logU
  exact (Real.continuous_exp.comp (continuous_const.mul continuous_id) |>.mul
    ((Real.continuous_exp.comp (continuous_const.mul continuous_id) |>.mul c).pow 2)).div_const _

theorem logJ_nonneg (f : ℝ → ℝ) (t : ℝ) : 0 ≤ logJ f t := by
  unfold logJ; positivity

end
end QuarterComparison

/-! ## Positive integration on rays -/

namespace QuarterComparison
noncomputable section
open MeasureTheory Real Set Filter Function Topology
open Bio.smoluchowski_self_similar_uniqueness

theorem b_int {x : ℝ} (hx : 0 ≤ x) :
    (∫ y in Ioo 0 x, y*exp (-y)) = b x := by
  have d (y : ℝ) : HasDerivAt b (y*exp (-y)) y := by
    unfold b
    have a := hasDerivAt_id' y
    convert! (((a.const_add 1).mul a.neg.exp).const_sub 1) using 1
    simp only [Pi.neg_apply]
    ring
  rw [← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le hx,
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun y _ => d y)
      (Continuous.intervalIntegrable (by fun_prop) _ _)]
  simp [b]

/-- Evaluate a weighted integral of b by integrating the weight on rays first. -/
theorem cutoff_swap {z : ℝ} {k g : ℝ → ℝ} (hz : 0 < z)
    (km : Measurable k) (kn : ∀ v, 0 ≤ k v) (gi : Integrable g (volume.restrict (Ioi (0 : ℝ))))
    (tail : ∀ r : ℝ, 0 < r → IntegrableOn k (Ioi (log (r/z))) ∧
        (∫ v in Ioi (log (r/z)), k v) * (r*exp (-r)) = g r) :
    (∫ v, k v * b (exp v*z)) = ∫ r in Ioi 0, g r := by
  let F (r v : ℝ) := (Ioi (log (r/z))).indicator (fun s => k s * (r*exp (-r))) v
  have fm : AEStronglyMeasurable (uncurry F) ((volume.restrict (Ioi (0 : ℝ))).prod volume) := by
    have a : Measurable (fun p : ℝ × ℝ => k p.2 * (p.1 * exp (-p.1))) := by fun_prop
    have m : Measurable (fun p : ℝ × ℝ => log (p.1/z)) := by fun_prop
    exact (a.indicator (measurableSet_lt m measurable_snd)).aestronglyMeasurable
  have sec : ∀ᵐ r ∂(volume.restrict (Ioi (0 : ℝ))), Integrable (F r) ∧ (∀ᵐ v, 0 ≤ F r v) ∧ (∫ v, F r v) = g r := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
    obtain ⟨ki,e⟩ := tail r hr
    have rp : 0 < r := hr
    unfold F
    refine ⟨IntegrableOn.integrable_indicator (Integrable.mul_const ki _) measurableSet_Ioi, ?_, ?_⟩
    · filter_upwards with v
      exact indicator_nonneg (fun s _ => mul_nonneg (kn s) (by positivity)) _
    · rw [integral_indicator measurableSet_Ioi, integral_mul_const, e]
  have fi := nonneg_product fm gi sec
  calc
    _ = ∫ v, ∫ r in Ioi 0, F r v := by
      apply integral_congr_ae
      filter_upwards with v
      rw [← b_int (mul_pos (exp_pos v) hz).le, ← integral_const_mul,
        ← Ioi_inter_Iio, ← setIntegral_indicator measurableSet_Iio]
      apply integral_congr_ae
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
      have iff : log (r/z) < v ↔ r < exp v*z :=
        (log_lt_iff_lt_exp (div_pos hr hz)).trans (div_lt_iff₀ hz)
      simp only [F, indicator, mem_Ioi, mem_Iio, iff]
    _ = ∫ r in Ioi 0, ∫ v, F r v := (integral_integral_swap fi).symm
    _ = _ := integral_congr_ae (sec.mono fun _ h => h.2.2)

/-- The exact Mellin integral of the scalar cutoff. -/
theorem cutoff_mellin {z : ℝ} {p : ℝ} (hp : 0 < p) (hu : p < 2) (hz : 0 < z) :
    (∫ v, exp (-p*v) * b (exp v*z)) = z^p/p * Gamma (2-p) := by
  let G (r : ℝ) := r ^ (2-p-1) * exp (-(1*r))
  have ge : (∫ r in Ioi 0, G r) = Gamma (2-p) := by
    unfold G
    rw [integral_rpow_mul_exp_neg_mul_Ioi (by linarith : 0 < 2-p) one_pos]
    simp
  have gi : Integrable G (volume.restrict (Ioi (0 : ℝ))) :=
    Integrable.of_integral_ne_zero (ge.trans_gt (Gamma_pos_of_pos (by linarith))).ne'
  rw [← ge, ← integral_const_mul]
  refine cutoff_swap (k := fun v => exp (-p*v)) hz (by fun_prop) (fun _ => (exp_pos _).le)
    (gi.const_mul _) ?_
  intro r hr
  refine ⟨integrableOn_exp_mul_Ioi (neg_lt_zero.mpr hp) _, ?_⟩
  rw [integral_exp_mul_Ioi (neg_lt_zero.mpr hp), mul_comm (-p), Real.exp_mul, exp_log (div_pos hr hz),
    Real.rpow_neg (div_pos hr hz).le, Real.div_rpow hr.le hz.le]
  unfold G
  rw [show 2-p-1 = 1-p by ring, Real.rpow_sub hr, Real.rpow_one, one_mul]
  have h1 := rpow_pos_of_pos hr p
  have h2 := rpow_pos_of_pos hz p
  field_simp

/-- Transfer an integral of the scalar cutoff through the density, using
whichever iterated integral is already known to be finite. -/
theorem profile_swap {M z : ℝ} {f : ℝ → ℝ} {k g : ℝ → ℝ} (p : IsProfile M f) (hz : 0 < z)
    (km : Measurable k) (kn : ∀ v, 0 ≤ k v) (gp : ∀ x, 0 < x → 0 < g x)
    (row : ∀ x, 0 < x → (∫ v, k v * b (exp v*(z*x))) = g x)
    (finite : Integrable (fun v => k v * B f (exp v*z)) ∨ Integrable (fun x => g x * f x) (volume.restrict (Ioi (0 : ℝ)))) :
    Integrable (fun x => g x * f x) (volume.restrict (Ioi (0 : ℝ))) ∧
    (∫ v, k v * B f (exp v*z)) = ∫ x in Ioi 0, g x * f x := by
  let F (v x : ℝ) := k v * (b ((exp v*z)*x) * f x)
  have fm : AEStronglyMeasurable (uncurry F) (volume.prod (volume.restrict (Ioi (0 : ℝ)))) := by
    have m : Measurable (fun p : ℝ × ℝ => b ((exp p.1*z)*p.2)) := by unfold b; fun_prop
    exact (km.comp measurable_fst).aestronglyMeasurable.mul
      (m.aestronglyMeasurable.mul (profile_measurable p).comp_snd)
  have left (v : ℝ) : (∫ x in Ioi 0, F v x) = k v * B f (exp v*z) := by
    unfold F B; rw [integral_const_mul]
  have form (x : ℝ) : (fun v => F v x) = fun v => k v * b (exp v*(z*x)) * f x := by
    funext v
    unfold F
    simp only [mul_assoc]
  have right (x : ℝ) (hx : 0 < x) : (∫ v, F v x) = g x * f x := by
    rw [form, integral_mul_const, row x hx]
  have pos (v x : ℝ) (hx : 0 < x) (hf : 0 ≤ f x) : 0 ≤ F v x :=
    mul_nonneg (kn v) (mul_nonneg (b_bounds (by positivity : 0 ≤ exp v*z*x)).1 hf)
  have fi : Integrable (uncurry F) (volume.prod (volume.restrict (Ioi (0 : ℝ)))) := by
    rcases finite with l|r
    · apply nonneg_product fm l
      filter_upwards with v
      refine ⟨(B_int p (by positivity : 0 ≤ exp v*z)).const_mul _, ?_, left v⟩
      filter_upwards [ae_restrict_mem measurableSet_Ioi, p.1] with x hx hf using pos v x hx hf
    · apply integrable_swap_iff.mp
      apply nonneg_product (F := fun x v => F v x) fm.prod_swap r
      filter_upwards [ae_restrict_mem measurableSet_Ioi, p.1] with x hx hf
      refine ⟨?_, Eventually.of_forall fun v => pos v x hx hf, right x hx⟩
      change Integrable (fun v => F v x)
      rw [form]
      exact (Integrable.of_integral_ne_zero ((row x hx).trans_gt (gp x hx)).ne').mul_const _
  have e : (fun x => ∫ v, F v x) =ᵐ[(volume.restrict (Ioi (0 : ℝ)))] fun x => g x * f x := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx using right x hx
  refine ⟨fi.integral_prod_right.congr e, ?_⟩
  calc
    _ = ∫ v, ∫ x in Ioi 0, F v x := integral_congr_ae (Eventually.of_forall fun v => (left v).symm)
    _ = ∫ x in Ioi 0, ∫ v, F v x := integral_integral_swap fi
    _ = _ := integral_congr_ae e
end
end QuarterComparison

/-! ## The mass, the auxiliary moment and integrability in log coordinates -/

namespace QuarterComparison
noncomputable section
open MeasureTheory Real Set Filter Function Topology
open Bio.smoluchowski_self_similar_uniqueness

theorem moment_B {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (a : ℝ) :
    moment a (logJ f) = ∫ v, exp (-(71/44-a)*v) * B f (exp v*1) := by
  unfold moment
  apply integral_congr_ae
  filter_upwards with v
  rw [logJ_B p v, mul_one, ← mul_assoc, ← exp_add]
  congr 2
  ring

theorem mass_formula {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) : moment (27/44) (logJ f) = M := by
  have a : ∀ x : ℝ, 0 < x → (∫ v, exp (-1*v) * b (exp v*(1*x))) = x := by
    intro x hx
    rw [one_mul, cutoff_mellin (by norm_num : (0:ℝ) < 1) (by norm_num) hx]
    norm_num [Real.Gamma_one]
  have e := profile_swap (g := id) (k := fun v => exp (-1*v)) p one_pos
    (by fun_prop) (fun v => (exp_pos _).le) (fun _ hx => hx) a (Or.inr p.2.1)
  rw [moment_B p, show (71/44:ℝ)-27/44 = 1 by norm_num, e.2]
  exact p.2.2.1

theorem exp_regular {j : ℝ → ℝ} {a b c d : ℝ} (jc : Continuous j)
    (ha : 0 < a) (hb : b < 0) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (l : ∀ t : ℝ, t ≤ 0 → ‖j t‖ ≤ exp (a*t)*c)
    (r : ∀ t : ℝ, 0 ≤ t → ‖j t‖ ≤ exp (b*t)*d) : Test j := by
  refine ⟨jc, ?_, c+d, ?_⟩
  · have i : IntegrableOn j (Iic 0) := by
      apply Integrable.mono' (Integrable.mul_const (integrableOn_exp_mul_Iic ha 0) c)
        jc.aestronglyMeasurable
      filter_upwards [ae_restrict_mem measurableSet_Iic] with x hx using l x hx
    have k : IntegrableOn j (Ioi 0) := by
      apply Integrable.mono' (Integrable.mul_const (integrableOn_exp_mul_Ioi hb 0) d)
        jc.aestronglyMeasurable
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx using r x (le_of_lt hx)
    simpa only [Iic_union_Ioi, integrableOn_univ] using i.union k
  · intro t
    rcases le_total t 0 with h|h
    · have u := exp_le_one_iff.mpr (mul_nonpos_of_nonneg_of_nonpos ha.le h)
      exact (l t h).trans ((mul_le_of_le_one_left hc u).trans (le_add_of_nonneg_right hd))
    · have u := exp_le_one_iff.mpr (mul_nonpos_of_nonpos_of_nonneg hb.le h)
      exact (r t h).trans ((mul_le_of_le_one_left hd u).trans (le_add_of_nonneg_left hc))

theorem B_exp_large {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (t : ℝ) :
    B f (exp t) ≤ exp (1/2*t) * (9/4) := by
  have h := pow_le_pow_left₀ (U_nonneg p (exp_pos t).le) (U_bound p (exp_pos t)) 2
  rw [rpow_def_of_pos (exp_pos _), log_exp, mul_pow, ← exp_nat_mul,
    show ↑(2:ℕ)*(t*((1:ℝ)/4)) = 1/2*t by push_cast; ring] at h
  rw [quadratic p (exp_pos _).le]
  linarith

theorem mellin_int {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) :
    Integrable (fun t => exp (-(5/4)*t) * B f (exp t*1)) := by
  simp only [mul_one]
  have c : Continuous (fun t => B f (exp t)) :=
    (B_cont p).comp_continuous continuous_exp (fun t => (exp_pos t).le)
  have bn (t : ℝ) : 0 ≤ B f (exp t) := by rw [quadratic p (exp_pos t).le]; positivity
  refine (exp_regular (j := fun t => exp (-(5/4)*t)*B f (exp t))
    (by fun_prop) (a := 1/4) (b := -(3/4)) (c := M^2/4) (d := 9/4)
    (by norm_num) (by norm_num) (by positivity) (by norm_num) ?_ ?_).int
  · intro t _
    have h := pow_le_pow_left₀ (U_nonneg p (exp_pos t).le) (U_small p (exp_pos t)) 2
    rw [rpow_def_of_pos (exp_pos _), log_exp, mul_pow, ← exp_nat_mul] at h
    have g := mul_le_mul_of_nonneg_left h (exp_pos (-(5/4)*t)).le
    rw [← mul_assoc (exp (-(5/4)*t)), ← exp_add,
      show -(5/4:ℝ)*t + ↑(2:ℕ)*(t*((3:ℝ)/4)) = 1/4*t by push_cast; ring] at g
    rw [Real.norm_of_nonneg (mul_nonneg (exp_pos _).le (bn t)), quadratic p (exp_pos t).le]
    linarith
  · intro t _
    rw [Real.norm_of_nonneg (mul_nonneg (exp_pos _).le (bn t))]
    apply (mul_le_mul_of_nonneg_left (B_exp_large p t) (exp_pos (-(5/4)*t)).le).trans
    rw [← mul_assoc, ← exp_add, show -(5/4:ℝ)*t + 1/2*t = -(3/4)*t by ring]

theorem mellin_data {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hm : 0 < M) :
    0 < moment (4/11) (logJ f) ∧ Integrable (fun x => x^((5:ℝ)/4) * f x) (volume.restrict (Ioi (0 : ℝ))) := by
  let C := Gamma (2-5/4) / (5/4)
  have cp : 0 < C := div_pos (Gamma_pos_of_pos (by norm_num)) (by norm_num)
  let g := fun x : ℝ => C*x^((5:ℝ)/4)
  have gp (x : ℝ) (hx : 0 < x) : 0 < g x := mul_pos cp (rpow_pos_of_pos hx _)
  have a : ∀ x : ℝ, 0 < x → (∫ v, exp (-(5/4)*v) * b (exp v*(1*x))) = g x := by
    intro x hx
    rw [one_mul, cutoff_mellin (by norm_num : (0:ℝ) < 5/4) (by norm_num) hx]
    unfold g C
    ring
  obtain ⟨gi,ge⟩ := profile_swap (g := g) (k := fun v => exp (-(5/4)*v)) p one_pos
    (by fun_prop) (fun v => (exp_pos _).le) gp a (Or.inl (mellin_int p))
  refine ⟨?_, ?_⟩
  · rw [moment_B p, show (71/44:ℝ)-4/11 = 5/4 by norm_num, ge]
    have nn : 0 ≤ᵐ[(volume.restrict (Ioi (0 : ℝ)))] (fun x => g x * f x) := by
      filter_upwards [ae_restrict_mem measurableSet_Ioi, p.1] with x hx hf using
        mul_nonneg (gp x hx).le hf
    refine lt_of_le_of_ne (integral_nonneg_of_ae nn) ?_
    intro eq
    have zero := (integral_eq_zero_iff_of_nonneg_ae nn gi).mp eq.symm
    have mz : (fun x => x*f x) =ᵐ[(volume.restrict (Ioi (0 : ℝ)))] 0 := by
      filter_upwards [ae_restrict_mem measurableSet_Ioi, zero] with x hx hz
      exact mul_eq_zero_of_right x ((mul_eq_zero.mp hz).resolve_left (gp x hx).ne')
    apply hm.ne'
    rw [← p.2.2.1, integral_congr_ae mz]
    exact integral_zero ℝ ℝ
  · have eq : (fun x => x^((5:ℝ)/4)*f x) = fun x => C⁻¹*(g x*f x) := by
      funext x
      simp only [g, mul_assoc, inv_mul_cancel_left₀ cp.ne']
    rw [eq]
    exact gi.const_mul _

theorem U_linear {M q : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hm : 0 < M) (hq : 0 < q) :
    U f q ≤ q * ∫ x in Ioi 0, x^((5:ℝ)/4)*f x := by
  rw [U, ← integral_const_mul]
  apply integral_mono_ae (cut_integrable p.2.1 hq.le) ((mellin_data p hm).2.const_mul _)
  filter_upwards [ae_restrict_mem measurableSet_Ioi, p.1] with x hx hf
  have xp : 0 < x := hx
  have e : x^((5:ℝ)/4) = x * x^((1:ℝ)/4) := by
    rw [show (5:ℝ)/4 = 1+1/4 by norm_num, rpow_add xp, rpow_one]
  unfold cut weighted
  rw [e]
  have a : 1-exp (q*(-x)) ≤ q*x := by rw [mul_neg]; linarith [one_sub_le_exp_neg (q*x)]
  linarith only [mul_le_mul_of_nonneg_right a (mul_nonneg (rpow_nonneg xp.le ((1:ℝ)/4)) hf)]

theorem regularity {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hm : 0 < M) : Test (logJ f) := by
  let A := ∫ x in Ioi 0, x^((5:ℝ)/4)*f x
  refine exp_regular (logJ_cont p) (a := 17/44) (b := -(49/44)) (c := A^2/4) (d := 9/4)
    (by norm_num) (by norm_num) (by positivity) (by norm_num) ?_ ?_
  · intro t _
    have a : U f (exp t) ≤ exp t*A := U_linear p hm (exp_pos t)
    have h := pow_le_pow_left₀ (U_nonneg p (exp_pos t).le) a 2
    rw [mul_pow, ← exp_nat_mul] at h
    have g := mul_le_mul_of_nonneg_left h (exp_pos (-(71/44)*t)).le
    rw [← mul_assoc (exp (-(71/44)*t)), ← exp_add,
      show -(71/44:ℝ)*t + ↑(2:ℕ)*t = 17/44*t by push_cast; ring] at g
    rw [Real.norm_of_nonneg (logJ_nonneg f t), logJ_B p, quadratic p (exp_pos t).le]
    linarith
  · intro t _
    rw [Real.norm_of_nonneg (logJ_nonneg f t), logJ_B p]
    apply (mul_le_mul_of_nonneg_left (B_exp_large p t) (exp_pos (-(71/44)*t)).le).trans
    rw [← mul_assoc, ← exp_add, show -(71/44:ℝ)*t + 1/2*t = -(49/44)*t by ring]
end
end QuarterComparison

/-! ## An explicit primitive for the kernel of the single-profile equation -/

namespace QuarterComparison
noncomputable section
open MeasureTheory Real Set Filter Function Topology
open Bio.smoluchowski_self_similar_uniqueness

def densityK (v : ℝ) := logKernel v * exp (-(71/44)*v)
def primitiveK (v : ℝ) := exp (-(1/4)*v) * (1 - (1-exp (-v))^((3:ℝ)/4))

theorem density_meas : Measurable densityK := by
  unfold densityK logKernel root radius
  apply Measurable.mul
  · apply Measurable.ite measurableSet_Iic <;> fun_prop (disch := intros; norm_num)
  · fun_prop

theorem density_nonneg (v : ℝ) : 0 ≤ densityK v := by
  unfold densityK
  apply mul_nonneg _ (exp_pos _).le
  rcases le_total v 0 with h|h
  · rw [logKernel, if_pos h]
    positivity
  · rcases h.eq_or_lt with z|z
    · rw [← z, logKernel, if_pos le_rfl]; positivity
    have e := logKernel_split v
    simp only [leftKernel, indicator, mem_Iic, not_le.mpr z, if_false] at e
    rw [e]
    linarith [kernel_bound.2.1 v, exp_pos ((4:ℝ)/11*v)]

theorem density_pos_eq {v : ℝ} (h : 0 < v) :
    densityK v = exp (-(1/4)*v) * ((exp (-v) - 1/4)/(1-exp (-v))^((1:ℝ)/4) + 1/4) := by
  unfold densityK logKernel radius root
  rw [if_neg h.not_ge, mul_right_comm, ← exp_add,
    show (15:ℝ)/11*v + -(71/44)*v = -(1/4)*v by ring]

theorem primitive_diff {v : ℝ} (h : 0 < v) :
    HasDerivAt primitiveK (-densityK v) v := by
  have f : 0 < 1-exp (-v) := sub_pos.mpr (exp_lt_one_iff.mpr (by linarith))
  have a := (hasDerivAt_id' v).neg.exp
  have b' := ((a.const_sub 1).rpow_const (p := (3:ℝ)/4) (Or.inl f.ne')).const_sub 1
  have e : (1-exp (-v))^((3:ℝ)/4) = (1-exp (-v))/(1-exp (-v))^((1:ℝ)/4) := by
    rw [show (3:ℝ)/4 = 1-1/4 by norm_num, Real.rpow_sub f, Real.rpow_one]
  unfold primitiveK
  convert! (((hasDerivAt_id' v).const_mul (-(1/4):ℝ)).exp.mul b') using 1
  simp only [Pi.neg_apply]
  rw [show (3:ℝ)/4-1 = -(1/4) by norm_num, rpow_neg f.le, density_pos_eq h, e]
  have fp := rpow_pos_of_pos f ((1:ℝ)/4)
  field_simp
  ring

theorem primitive_lim : Tendsto primitiveK atTop (𝓝 0) := by
  have h : Tendsto (fun v : ℝ => exp (-(1/4)*v)) atTop (𝓝 0) :=
    tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg (by norm_num : (-(1/4):ℝ) < 0))
  have i : Tendsto (fun v : ℝ => exp (-v)) atTop (𝓝 0) :=
    tendsto_exp_atBot.comp tendsto_neg_atTop_atBot
  have c : Continuous (fun x : ℝ => 1 - (1-x)^((3:ℝ)/4)) := by fun_prop (disch := intros; norm_num)
  unfold primitiveK
  simpa only [zero_mul, Function.comp_apply] using h.mul (c.continuousAt.tendsto.comp i)

theorem density_tail_pos {s : ℝ} (hs : 0 ≤ s) : IntegrableOn densityK (Ioi s) ∧
    (∫ v in Ioi s, densityK v) = primitiveK s := by
  have c : Continuous primitiveK := by unfold primitiveK; fun_prop (disch := intros; norm_num)
  have d : ∀ v ∈ Ioi s, HasDerivAt primitiveK (-densityK v) v :=
    fun _ hv => primitive_diff (hs.trans_lt hv)
  have n : ∀ v ∈ Ioi s, -densityK v ≤ 0 := fun v _ => neg_nonpos.mpr (density_nonneg v)
  have i := integrableOn_Ioi_deriv_of_nonpos c.continuousWithinAt d n primitive_lim
  have e := integral_Ioi_of_hasDerivAt_of_nonpos c.continuousWithinAt d n primitive_lim
  rw [integral_neg, zero_sub, neg_inj] at e
  exact ⟨integrable_neg_iff.mp i,e⟩

theorem density_tail_neg {s : ℝ} (hs : s ≤ 0) : IntegrableOn densityK (Ioi s) ∧
    (∫ v in Ioi s, densityK v) = exp (-(1/4)*s) := by
  let h := fun v : ℝ => 1/4 * exp (-(1/4)*v)
  have hi (w : ℝ) : IntegrableOn h (Ioi w) :=
    Integrable.const_mul (integrableOn_exp_mul_Ioi (by norm_num : (-(1/4):ℝ)<0) w) _
  have he (w : ℝ) : (∫ v in Ioi w, h v) = exp (-(1/4)*w) := by
    unfold h
    rw [integral_const_mul, integral_exp_mul_Ioi (by norm_num : (-(1/4):ℝ)<0)]
    ring
  have eq : EqOn h densityK (Ioc s 0) := by
    intro v hv
    unfold h densityK logKernel
    rw [if_pos hv.2, mul_assoc, ← exp_add, show (15:ℝ)/11*v + -(71/44)*v = -(1/4)*v by ring]
  obtain ⟨i,e⟩ := density_tail_pos (s := 0) le_rfl
  have z : primitiveK 0 = 1 := by norm_num [primitiveK, Real.zero_rpow]
  have it : IntegrableOn densityK (Ioc s 0) :=
    ((hi s).mono_set Ioc_subset_Ioi_self).congr_fun eq measurableSet_Ioc
  have all : IntegrableOn densityK (Ioi s) := by
    rw [← Ioc_union_Ioi_eq_Ioi hs]
    exact it.union i
  refine ⟨all, ?_⟩
  have d := intervalIntegral.integral_Ioi_sub_Ioi all hs
  rw [intervalIntegral.integral_of_le hs, ← setIntegral_congr_fun measurableSet_Ioc eq,
    ← intervalIntegral.integral_of_le hs, ← intervalIntegral.integral_Ioi_sub_Ioi (hi s) hs,
    he, he, e, z, mul_zero, exp_zero] at d
  linarith

end
end QuarterComparison

/-! ## Transform identity and completion of the proof -/

namespace QuarterComparison
noncomputable section
open MeasureTheory Real Set Filter Function Topology
open Bio.smoluchowski_self_similar_uniqueness

def gammaPart (r : ℝ) := r ^ ((3:ℝ)/4) * exp (-r)
def shiftedPart (z : ℝ) := (Ioi z).indicator (fun r => (r-z) ^ ((3:ℝ)/4) * exp (-r))

theorem gammaPart_int : (∫ r in Ioi 0, gammaPart r) = Gamma (7/4) := by
  have e := integral_rpow_mul_exp_neg_mul_Ioi (by norm_num : (0:ℝ)<7/4) one_pos
  norm_num at e
  exact e

theorem shiftedPart_int {z : ℝ} (hz : 0 < z) :
    (∫ r in Ioi 0, shiftedPart z r) = exp (-z)*Gamma (7/4) := by
  rw [shiftedPart, setIntegral_indicator measurableSet_Ioi,
    inter_eq_self_of_subset_right (Ioi_subset_Ioi hz.le), integral_shift, ← gammaPart_int,
    ← integral_const_mul]
  apply integral_congr_ae
  filter_upwards with r
  rw [add_sub_cancel_left, neg_add, exp_add, gammaPart]
  ring

theorem scaled_tail {z : ℝ} {r : ℝ} (hz : 0 < z) (hr : 0 < r) :
    IntegrableOn densityK (Ioi (log (r/z))) ∧
    (∫ v in Ioi (log (r/z)), densityK v) * (r * exp (-r)) =
      z^((1:ℝ)/4) * (gammaPart r - shiftedPart z r) := by
  have b0 := div_pos hr hz
  have e : exp (-(1/4)*log (r/z)) * r = z^((1:ℝ)/4)*r^((3:ℝ)/4) := by
    rw [mul_comm (-(1/4):ℝ), ← rpow_def_of_pos b0, rpow_neg b0.le,
      div_rpow hr.le hz.le, show (3:ℝ)/4 = 1-1/4 by norm_num, rpow_sub hr, rpow_one]
    have rp := rpow_pos_of_pos hr ((1:ℝ)/4)
    have zp := rpow_pos_of_pos hz ((1:ℝ)/4)
    field_simp
  rcases le_or_gt r z with lo|hi
  · have l : log (r/z) ≤ 0 := log_nonpos b0.le ((div_le_one hz).mpr lo)
    obtain ⟨i,h⟩ := density_tail_neg l
    refine ⟨i, ?_⟩
    rw [h, shiftedPart, indicator_of_notMem (show r ∉ Ioi z from not_lt.mpr lo),
      sub_zero, ← mul_assoc, e, gammaPart, mul_assoc]
  · have l : 0 ≤ log (r/z) := log_nonneg ((one_le_div hz).mpr hi.le)
    obtain ⟨i,h⟩ := density_tail_pos l
    have b1 : exp (-log (r/z)) = z/r := by rw [exp_neg, exp_log b0, inv_div]
    have b2 : r^((3:ℝ)/4)*(1-z/r)^((3:ℝ)/4) = (r-z)^((3:ℝ)/4) := by
      rw [← Real.mul_rpow hr.le (sub_nonneg.mpr ((div_le_one hr).mpr hi.le))]
      rw [mul_sub, mul_one, mul_div_cancel₀ _ hr.ne']
    refine ⟨i, ?_⟩
    rw [h, primitiveK, b1, shiftedPart, indicator_of_mem (show r ∈ Ioi z from hi), gammaPart, ← b2]
    linear_combination (1 - (1-z/r)^((3:ℝ)/4)) * exp (-r) * e

theorem scalar_balance {z : ℝ} (hz : 0 < z) :
    (∫ v, densityK v * b (exp v*z)) =
      Gamma (7/4) * z^((1:ℝ)/4) * (1-exp (-z)) := by
  have gp := Gamma_pos_of_pos (by norm_num : (0:ℝ)<7/4)
  have gi : Integrable gammaPart (volume.restrict (Ioi (0 : ℝ))) :=
    Integrable.of_integral_ne_zero (gammaPart_int.trans_gt gp).ne'
  have si : Integrable (shiftedPart z) (volume.restrict (Ioi (0 : ℝ))) :=
    Integrable.of_integral_ne_zero ((shiftedPart_int hz).trans_gt (mul_pos (exp_pos _) gp)).ne'
  have h : Integrable (fun r => z^((1:ℝ)/4)*(gammaPart r-shiftedPart z r)) (volume.restrict (Ioi (0 : ℝ))) :=
    (gi.sub si).const_mul _
  rw [cutoff_swap hz density_meas density_nonneg h (fun _ hr => scaled_tail hz hr),
    integral_const_mul, integral_sub gi si, gammaPart_int, shiftedPart_int hz]
  ring

theorem B_balance {M z : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (hz : 0 < z) :
    (∫ v, densityK v * B f (exp v*z)) = Gamma (7/4) * z^((1:ℝ)/4) * U f z := by
  let g := fun x : ℝ => Gamma (7/4) * (z*x)^((1:ℝ)/4) * (1-exp (-(z*x)))
  have gp (x : ℝ) (hx : 0 < x) : 0 < g x :=
    mul_pos (mul_pos (Gamma_pos_of_pos (by norm_num)) (rpow_pos_of_pos (mul_pos hz hx) _))
      (sub_pos.mpr (exp_lt_one_iff.mpr (neg_lt_zero.mpr (mul_pos hz hx))))
  let c := Gamma (7/4) * z^((1:ℝ)/4)
  have eq : (fun x => g x * f x) =ᵐ[(volume.restrict (Ioi (0 : ℝ)))] fun x => c * cut f z x := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    unfold g c cut weighted
    rw [Real.mul_rpow hz.le (le_of_lt hx), mul_neg]
    ring
  have gi := (Integrable.const_mul (cut_integrable p.2.1 hz.le) c).congr eq.symm
  have a := profile_swap p hz density_meas density_nonneg gp
    (fun x hx => scalar_balance (mul_pos hz hx)) (Or.inr gi)
  rw [a.2, integral_congr_ae eq, integral_const_mul]
  rfl

theorem log_equation {M : ℝ} {f : ℝ → ℝ} (p : IsProfile M f) (t : ℝ) :
    Gamma (7/4) * (exp (-(49/44)*t) * logU f t) = future logKernel (logJ f) t := by
  have a : future logKernel (logJ f) t =
      exp (-(71/44)*t) * ∫ v, densityK v * B f (exp v * exp t) := by
    unfold future
    rw [← integral_const_mul]
    apply integral_congr_ae
    filter_upwards with v
    rw [logJ_B p, mul_add, exp_add, exp_add, mul_comm (exp v) (exp t), densityK]
    ring
  rw [a, B_balance p (exp_pos _), rpow_def_of_pos (exp_pos _), log_exp, logU]
  have e : exp (-(49/44)*t) * exp (-(1/4)*t) = exp (-(71/44)*t) * exp (t*(1/4)) := by
    rw [← exp_add, ← exp_add]; congr 1; ring
  linear_combination Gamma (7/4) * U f (exp t) * e

theorem profile_laws (M : ℝ) (h : 0 < M) (f : ℝ → ℝ) (p : IsProfile M f) :
    ImageLaws M f :=
  ⟨regularity p h, logU_bound p, (mellin_data p h).1, log_equation p, mass_formula p⟩

end
end QuarterComparison

namespace Bio.smoluchowski_self_similar_uniqueness
open MeasureTheory Set

theorem proof : type_of% @Bio.smoluchowski_self_similar_uniqueness.statement :=
  QuarterComparison.reduction QuarterComparison.profile_laws

end Bio.smoluchowski_self_similar_uniqueness

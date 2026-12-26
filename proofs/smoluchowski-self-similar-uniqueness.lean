import Mathlib
import Statements.«smoluchowski-self-similar-uniqueness»

/-!
# Uniqueness of the self-similar profile for K(x,y) = (x+y)/sqrt(xy)

Write B(s) for the integral of (1-exp(-sx))/sqrt x against the profile measure, G = B', and m = B'(0).
The flux law gives E = (m-G) B, and (m-G) B = m B - (B^2)'/2 is a total derivative up to a linear term.
Two profiles are dilated so that m = 1 for both. Their difference e of B is tested against s^(-13/4) e.
The operator taking B to E has a positive off-diagonal kernel, which gives a strictly negative upper bound
with constant 386/1000 (energy_bound, power_const). The remaining quadratic form has a positive weight
(margin), so e = 0. The margin uses the bound 323/400 on the cluster number.

That bound, and the integrability of the square root and its inverse, are lemmas of Moishepinto in the
statement file of lefttosolve-bio/left-to-solve-biology PR 1340. The transformed equation was also derived
by mettavector (desk note 14778).
-/

section ModuleDefs
/-! Shared definitions for the mixed-kernel uniqueness proof. Coordinator-owned: agents do not edit. -/
open MeasureTheory Set Filter
namespace Smol
noncomputable section
open Bio.smoluchowski_self_similar_uniqueness (IsProfile)

/-- ∫ √x dν -/
def mHalf (ν : Measure ℝ) : ℝ := ∫ x, Real.sqrt x ∂ν
/-- ∫ 1/√x dν -/
def mInv (ν : Measure ℝ) : ℝ := ∫ x, (Real.sqrt x)⁻¹ ∂ν
def Bf (ν : Measure ℝ) (s : ℝ) : ℝ := ∫ x, (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ ∂ν
def Gf (ν : Measure ℝ) (s : ℝ) : ℝ := ∫ x, Real.exp (-(s*x)) * Real.sqrt x ∂ν
def Ef (ν : Measure ℝ) (s : ℝ) : ℝ := ∫ x, (1 - (1 + s*x) * Real.exp (-(s*x))) ∂ν

/-- Positive off-diagonal kernel for r > 1. -/
def ker (r : ℝ) : ℝ := (r-1)^(-(5/2):ℝ) * (5/2 - r) + r^(-(3/2):ℝ)
def Cst : ℝ := 1 / (2 * Real.sqrt Real.pi)
/-- finite part of ∫_1^{1+h} ker -/
def regA (h : ℝ) : ℝ := -h^(-(3/2):ℝ) + 2*h^(-(1/2):ℝ) + 2 - 2*(1+h)^(-(1/2):ℝ)
/-- finite part of ∫_1^{1+h} (r-1) ker -/
def regB (h : ℝ) : ℝ := -3*h^(-(1/2):ℝ) - 2*h^((1/2):ℝ) + 2*(1+h)^((1/2):ℝ) + 2*(1+h)^(-(1/2):ℝ) - 4
/-- Regularised kernel integral of F, where F1 stands for F'(1). -/
def Reg (h : ℝ) (F : ℝ → ℝ) (F1 : ℝ) : ℝ :=
  (∫ r in Ioo (0:ℝ) 1, r^(-(3/2):ℝ) * F r) + (∫ r in Ioi (1+h), ker r * F r)
  + (∫ r in Ioo (1:ℝ) (1+h), ker r * (F r - F 1 - (r-1)*F1)) + regA h * F 1 + regB h * F1
end
end Smol
end ModuleDefs

section ModuleRegEq
/-! Integration by parts twice for the regularised kernel integral. -/
open MeasureTheory Set Filter Topology
namespace Smol
noncomputable section

/-- First antiderivative of ker vanishing at infinity. -/
def regk1 (r : ℝ) : ℝ := -(r-1)^(-(3/2):ℝ) + 2*(r-1)^(-(1/2):ℝ) - 2*r^(-(1/2):ℝ)

/-- Second antiderivative of ker vanishing at infinity. -/
def regk2 (r : ℝ) : ℝ := 2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ) - 4*r^((1/2):ℝ)

lemma reg_rpow_half {x : ℝ} (hx : 0 ≤ x) (n : ℕ) : x^((n:ℝ)/2) = (Real.sqrt x)^n := by
  rw [Real.sqrt_eq_rpow, ← Real.rpow_natCast (x^(1/(2:ℝ))) n, ← Real.rpow_mul hx]
  congr 1
  ring

lemma reg_rpow_neg_half {x : ℝ} (hx : 0 ≤ x) (n : ℕ) : x^(-((n:ℝ)/2)) = ((Real.sqrt x)^n)⁻¹ := by
  rw [Real.rpow_neg hx, reg_rpow_half hx]

lemma reg_ab {r : ℝ} (hr : 1 < r) : ∃ s : ℝ, 1 < s ∧ Real.sqrt (r-1) = (s - s⁻¹)/2 ∧
    Real.sqrt r = (s + s⁻¹)/2 := by
  have ha : 0 < Real.sqrt (r-1) := Real.sqrt_pos.2 (by linarith)
  have hb : 1 ≤ Real.sqrt r := by
    rw [Real.one_le_sqrt]; linarith
  have h1 : Real.sqrt (r-1) ^ 2 = r - 1 := Real.sq_sqrt (by linarith)
  have h2 : Real.sqrt r ^ 2 = r := Real.sq_sqrt (by linarith)
  refine ⟨Real.sqrt (r-1) + Real.sqrt r, by linarith, ?_⟩
  have h3 : (Real.sqrt (r-1) + Real.sqrt r)⁻¹ = Real.sqrt r - Real.sqrt (r-1) := by
    apply inv_eq_of_mul_eq_one_right
    nlinarith
  rw [h3]
  constructor <;> ring

lemma reg_alg {r : ℝ} (hr : 1 < r) :
    let a := Real.sqrt (r-1)
    let b := Real.sqrt r
    ker r = (a^3/(a+b) + 4*a^2 + 3*a*b + 3) / (2*a^5*b^3*(a+b)) ∧
    regk1 r = -((2*a+b)/(a^3*b*(a+b)^2)) ∧
    regk2 r = 2/(a*(a+b)^2) := by
  intro a b
  have h0 : (0:ℝ) ≤ r - 1 := by linarith
  have h0' : (0:ℝ) ≤ r := by linarith
  have e5 : (r-1)^(-(5/2):ℝ) = (a^5)⁻¹ := by
    have := reg_rpow_neg_half h0 5
    simpa using this
  have e3 : (r-1)^(-(3/2):ℝ) = (a^3)⁻¹ := by
    have := reg_rpow_neg_half h0 3
    simpa using this
  have e1 : (r-1)^(-(1/2):ℝ) = a⁻¹ := by
    have := reg_rpow_neg_half h0 1
    simpa using this
  have p1 : (r-1)^((1/2):ℝ) = a := by
    have := reg_rpow_half h0 1
    simpa using this
  have f3 : r^(-(3/2):ℝ) = (b^3)⁻¹ := by
    have := reg_rpow_neg_half h0' 3
    simpa using this
  have f1 : r^(-(1/2):ℝ) = b⁻¹ := by
    have := reg_rpow_neg_half h0' 1
    simpa using this
  have q1 : r^((1/2):ℝ) = b := by
    have := reg_rpow_half h0' 1
    simpa using this
  have hr' : r = a^2 + 1 := by
    have : a^2 = r - 1 := Real.sq_sqrt h0
    linarith
  obtain ⟨s, hs, ha, hb⟩ := reg_ab hr
  have ha' : a = (s - s⁻¹)/2 := ha
  have hb' : b = (s + s⁻¹)/2 := hb
  have hs0 : s ≠ 0 := by positivity
  have hs2 : s^2 - 1 ≠ 0 := by
    have : 0 < s^2 - 1 := by nlinarith
    exact this.ne'
  have hs3 : s^2 + 1 ≠ 0 := by positivity
  have hab : a + b = s := by rw [ha', hb']; ring
  have hker : ker r = (a^5)⁻¹ * (3/2 - a^2) + (b^3)⁻¹ := by
    unfold ker
    rw [e5, f3]
    congr 2
    linarith
  have hk1 : regk1 r = -(a^3)⁻¹ + 2*a⁻¹ - 2*b⁻¹ := by
    unfold regk1; rw [e3, e1, f1]
  have hk2 : regk2 r = 2*a⁻¹ + 4*a - 4*b := by
    unfold regk2; rw [e1, p1, q1]
  refine ⟨?_, ?_, ?_⟩
  · rw [hker, hab, ha', hb']
    field_simp
    ring
  · rw [hk1, hab, ha', hb']
    field_simp
    ring
  · rw [hk2, hab, ha', hb']
    field_simp
    ring

/-- Bounds valid on all of r > 1. -/
lemma reg_bounds {r : ℝ} (hr : 1 < r) :
    let a := Real.sqrt (r-1)
    let b := Real.sqrt r
    |ker r| ≤ 6/(a^5*b^2) ∧ |regk1 r| ≤ 2/(a^3*b^2) ∧ |regk2 r| ≤ 2/(a*b^2) := by
  intro a b
  obtain ⟨e0, e1, e2⟩ := reg_alg hr
  have ha : 0 < a := Real.sqrt_pos.2 (by linarith)
  have hb : 1 ≤ b := by
    change 1 ≤ Real.sqrt r
    rw [Real.one_le_sqrt]; linarith
  have hab : a ≤ b := Real.sqrt_le_sqrt (by linarith)
  have hb0 : 0 < b := by linarith
  have hs : 0 < a + b := by linarith
  have hsb : b ≤ a + b := by linarith
  refine ⟨?_, ?_, ?_⟩
  · have hq : a^3/(a+b) ≤ a^2 := by
      rw [div_le_iff₀ hs]
      have : 0 ≤ a^2 * b := by positivity
      nlinarith
    have hq0 : 0 ≤ a^3/(a+b) := by positivity
    have hnum : a^3/(a+b) + 4*a^2 + 3*a*b + 3 ≤ 11 * b^2 := by
      have h1 : a^2 ≤ b^2 := by gcongr
      have h2 : a*b ≤ b^2 := by nlinarith
      have h3 : (1:ℝ) ≤ b^2 := by nlinarith
      linarith
    rw [e0, abs_of_nonneg (by positivity), div_le_div_iff₀ (by positivity) (by positivity)]
    have h4 : (a^3/(a+b) + 4*a^2 + 3*a*b + 3) * (a^5*b^2) ≤ 11*b^2 * (a^5*b^2) :=
      mul_le_mul_of_nonneg_right hnum (by positivity)
    have h5 : 11*b^2 * (a^5*b^2) ≤ 6 * (2*a^5*b^3*(a+b)) := by
      have h6 : b^4 * a^5 ≤ (b^3*(a+b)) * a^5 := by
        apply mul_le_mul_of_nonneg_right _ (by positivity)
        have : b^4 = b^3 * b := by ring
        rw [this]
        exact mul_le_mul_of_nonneg_left hsb (by positivity)
      have h7 : 0 ≤ b^4 * a^5 := by positivity
      nlinarith
    exact h4.trans h5
  · rw [e1, abs_neg, abs_of_nonneg (by positivity),
      div_le_div_iff₀ (by positivity) (by positivity)]
    have h1 : (2*a+b) ≤ 2*(a+b) := by linarith
    have h2 : b ≤ (a+b)*1 := by linarith
    have h3 : (2*a+b) * b ≤ 2*(a+b) * (a+b) :=
      mul_le_mul h1 hsb hb0.le (by positivity)
    have h4 := mul_le_mul_of_nonneg_left h3 (show 0 ≤ a^3*b by positivity)
    nlinarith
  · rw [e2, abs_of_nonneg (by positivity), div_le_div_iff₀ (by positivity) (by positivity)]
    have h1 : b^2 ≤ (a+b)^2 := by gcongr
    have h2 := mul_le_mul_of_nonneg_left h1 (show 0 ≤ 2*a by positivity)
    nlinarith

lemma reg_ker_deriv {r : ℝ} (hr : 1 < r) : HasDerivAt regk1 (ker r) r := by
  have h0 : r - 1 ≠ 0 := by
    have : 0 < r - 1 := by linarith
    exact this.ne'
  have h0' : r ≠ 0 := by
    have : 0 < r := by linarith
    exact this.ne'
  have hs : HasDerivAt (fun x : ℝ => x - 1) 1 r := (hasDerivAt_id r).sub_const 1
  have A := hs.rpow_const (p := (-(3/2):ℝ)) (Or.inl h0)
  have B := hs.rpow_const (p := (-(1/2):ℝ)) (Or.inl h0)
  have C := (hasDerivAt_id r).rpow_const (p := (-(1/2):ℝ)) (Or.inl h0')
  have D := (A.neg.add (B.const_mul 2)).sub (C.const_mul 2)
  refine D.congr_deriv ?_
  have e1 : (-(3/2):ℝ) - 1 = -(5/2) := by norm_num
  have e2 : (-(1/2):ℝ) - 1 = -(3/2) := by norm_num
  rw [e1, e2]
  have e3 : (r-1)^(-(3/2):ℝ) = (r-1)^(-(5/2):ℝ) * (r-1) := by
    rw [← Real.rpow_add_one h0]
    norm_num
  unfold ker
  simp only [id_eq]
  rw [e3]
  ring

lemma reg_k1_deriv {r : ℝ} (hr : 1 < r) : HasDerivAt regk2 (regk1 r) r := by
  have h0 : r - 1 ≠ 0 := by
    have : 0 < r - 1 := by linarith
    exact this.ne'
  have h0' : r ≠ 0 := by
    have : 0 < r := by linarith
    exact this.ne'
  have hs : HasDerivAt (fun x : ℝ => x - 1) 1 r := (hasDerivAt_id r).sub_const 1
  have A := hs.rpow_const (p := (-(1/2):ℝ)) (Or.inl h0)
  have B := hs.rpow_const (p := ((1/2):ℝ)) (Or.inl h0)
  have C := (hasDerivAt_id r).rpow_const (p := ((1/2):ℝ)) (Or.inl h0')
  have D := ((A.const_mul 2).add (B.const_mul 4)).sub (C.const_mul 4)
  refine D.congr_deriv ?_
  have e1 : (-(1/2):ℝ) - 1 = -(3/2) := by norm_num
  have e2 : ((1/2):ℝ) - 1 = -(1/2) := by norm_num
  rw [e1, e2]
  unfold regk1
  simp only [id_eq]
  ring

lemma reg_ker_cont : ContinuousOn ker (Ioi 1) := by
  intro r hr
  have h1 : (1:ℝ) < r := hr
  have h0 : r - 1 ≠ 0 := by
    have : 0 < r - 1 := by linarith
    exact this.ne'
  have h0' : r ≠ 0 := by
    have : 0 < r := by linarith
    exact this.ne'
  have c1 : ContinuousAt (fun x : ℝ => (x-1)^(-(5/2):ℝ)) r :=
    (continuousAt_id.sub continuousAt_const).rpow_const (Or.inl h0)
  have c2 : ContinuousAt (fun x : ℝ => x^(-(3/2):ℝ)) r :=
    continuousAt_id.rpow_const (Or.inl h0')
  exact ((c1.mul (continuousAt_const.sub continuousAt_id)).add c2).continuousWithinAt

lemma reg_k2_cont : ContinuousOn regk2 (Ioi 1) := fun _ hr =>
  (reg_k1_deriv hr).continuousAt.continuousWithinAt

/-- (r-1)^(-1/2) is integrable near 1. -/
lemma reg_int_sing (h : ℝ) (hh : 0 ≤ h) :
    IntegrableOn (fun r : ℝ => (r-1)^(-(1/2):ℝ)) (Ioc 1 (1+h)) := by
  have I : IntervalIntegrable (fun x : ℝ => x^(-(1/2):ℝ)) volume 0 h :=
    intervalIntegral.intervalIntegrable_rpow' (by norm_num)
  have J := I.comp_sub_right 1
  have e : (0:ℝ) + 1 = 1 := by norm_num
  have e' : h + 1 = 1 + h := by ring
  rw [e, e'] at J
  exact (intervalIntegrable_iff_integrableOn_Ioc_of_le (by linarith)).1 J

lemma reg_int_dom {s : Set ℝ} (hs : MeasurableSet s) {f g : ℝ → ℝ} (cf : ContinuousOn f s)
    (ig : IntegrableOn g s) (hfg : ∀ r ∈ s, |f r| ≤ g r) : IntegrableOn f s := by
  refine Integrable.mono' ig (cf.aestronglyMeasurable hs) ?_
  exact (ae_restrict_iff' hs).2 (Eventually.of_forall fun r hr => by
    rw [Real.norm_eq_abs]; exact hfg r hr)

lemma reg_decay {h r : ℝ} (hh : 0 < h) (h1 : h < 1) (hr : 1 + h ≤ r) :
    |ker r| ≤ 6/(Real.sqrt (h/2))^5 * r^(-(7/2):ℝ) ∧
    |regk1 r| ≤ 2/(Real.sqrt (h/2))^3 * r^(-(5/2):ℝ) ∧
    |regk2 r| ≤ 2/(Real.sqrt (h/2)) * r^(-(3/2):ℝ) := by
  have hr1 : 1 < r := by linarith
  have hr0 : 0 ≤ r := by linarith
  obtain ⟨B0, B1, B2⟩ := reg_bounds hr1
  have hc : 0 < Real.sqrt (h/2) := Real.sqrt_pos.2 (by linarith)
  have hb : 0 < Real.sqrt r := Real.sqrt_pos.2 (by linarith)
  have hca : Real.sqrt (h/2) * Real.sqrt r ≤ Real.sqrt (r-1) := by
    rw [← Real.sqrt_mul (by linarith)]
    apply Real.sqrt_le_sqrt
    nlinarith
  have e7 : r^(-(7/2):ℝ) = ((Real.sqrt r)^7)⁻¹ := by
    have := reg_rpow_neg_half hr0 7
    simpa using this
  have e5 : r^(-(5/2):ℝ) = ((Real.sqrt r)^5)⁻¹ := by
    have := reg_rpow_neg_half hr0 5
    simpa using this
  have e3 : r^(-(3/2):ℝ) = ((Real.sqrt r)^3)⁻¹ := by
    have := reg_rpow_neg_half hr0 3
    simpa using this
  have key : ∀ (n : ℕ) (C : ℝ), 0 ≤ C → C/((Real.sqrt (r-1))^n * (Real.sqrt r)^2)
      ≤ C/(Real.sqrt (h/2))^n * ((Real.sqrt r)^(n+2))⁻¹ := by
    intro n C hC
    have e : C/(Real.sqrt (h/2))^n * ((Real.sqrt r)^(n+2))⁻¹
        = C / ((Real.sqrt (h/2) * Real.sqrt r)^n * (Real.sqrt r)^2) := by
      rw [mul_pow, pow_add]
      field_simp
    rw [e]
    apply div_le_div_of_nonneg_left hC (by positivity)
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by positivity) hca n) (by positivity)
  refine ⟨?_, ?_, ?_⟩
  · rw [e7]; exact B0.trans (key 5 6 (by norm_num))
  · rw [e5]; exact B1.trans (key 3 2 (by norm_num))
  · rw [e3]
    have := key 1 2 (by norm_num)
    simp only [pow_one] at this
    exact B2.trans this

lemma reg_zero_of_bound {l : Filter ℝ} {f g : ℝ → ℝ} (hg : Tendsto g l (𝓝 0))
    (hfg : ∀ᶠ r in l, |f r| ≤ g r) : Tendsto f l (𝓝 0) :=
  squeeze_zero_norm' (by simpa only [Real.norm_eq_abs] using hfg) hg

lemma reg_tail {h K : ℝ} {F F' F'' : ℝ → ℝ} (hh : 0 < h) (h1 : h < 1)
    (d1 : ∀ r, 0 < r → HasDerivAt F (F' r) r) (d2 : ∀ r, 0 < r → HasDerivAt F' (F'' r) r)
    (c2 : ContinuousOn F'' (Ioi 0))
    (b0 : ∀ r, 0 < r → |F r| ≤ K * (r + r^((3/2):ℝ))) (b1 : ∀ r, 0 < r → |F' r| ≤ K * (1 + r^((1/2):ℝ)))
    (b2 : ∀ r, 0 < r → |F'' r| ≤ K * r^(-(5/8):ℝ)) :
    IntegrableOn (fun r => regk2 r * F'' r) (Ioi (1+h)) ∧
    (∫ r in Ioi (1+h), ker r * F r) =
      -(regk1 (1+h) * F (1+h)) + regk2 (1+h) * F' (1+h) + ∫ r in Ioi (1+h), regk2 r * F'' r := by
  have hK : 0 ≤ K := by
    have := (abs_nonneg _).trans (b2 1 one_pos)
    simpa using this
  have hc : 0 < Real.sqrt (h/2) := Real.sqrt_pos.2 (by linarith)
  have sub1 : Ioi (1+h) ⊆ Ioi (1:ℝ) := Ioi_subset_Ioi (by linarith)
  have sub0 : Ioi (1+h) ⊆ Ioi (0:ℝ) := Ioi_subset_Ioi (by linarith)
  have cF : ContinuousOn F (Ioi 0) := fun r hr => (d1 r hr).continuousAt.continuousWithinAt
  have F32 : ∀ r : ℝ, 1 ≤ r → |F r| ≤ 2*K*r^((3/2):ℝ) := by
    intro r hr
    have hr0 : 0 < r := by linarith
    have : r ≤ r^((3/2):ℝ) := by
      have := Real.rpow_le_rpow_of_exponent_le hr (show (1:ℝ) ≤ 3/2 by norm_num)
      simpa using this
    have := mul_le_mul_of_nonneg_left (add_le_add this (le_refl (r^((3/2):ℝ)))) hK
    exact (b0 r hr0).trans (this.trans_eq (by ring))
  have F12 : ∀ r : ℝ, 1 ≤ r → |F' r| ≤ 2*K*r^((1/2):ℝ) := by
    intro r hr
    have hr0 : 0 < r := by linarith
    have : (1:ℝ) ≤ r^((1/2):ℝ) := Real.one_le_rpow hr (by norm_num)
    have := mul_le_mul_of_nonneg_left (add_le_add this (le_refl (r^((1/2):ℝ)))) hK
    exact (b1 r hr0).trans (this.trans_eq (by ring))
  have I1 : IntegrableOn (fun r => ker r * F r) (Ioi (1+h)) := by
    refine reg_int_dom measurableSet_Ioi ((reg_ker_cont.mono sub1).mul (cF.mono sub0))
      (g := fun r => (6/(Real.sqrt (h/2))^5 * (2*K)) * r^(-(2):ℝ)) ?_ ?_
    · exact (integrableOn_Ioi_rpow_of_lt (by norm_num) (by linarith)).const_mul _
    · intro r hr
      have hr' : 1 + h < r := hr
      have hr0 : 0 < r := by linarith
      have e : r^(-(2):ℝ) = r^(-(7/2):ℝ) * r^((3/2):ℝ) := by
        rw [← Real.rpow_add hr0]; norm_num
      rw [abs_mul, e]
      have := mul_le_mul (reg_decay hh h1 hr'.le).1 (F32 r (by linarith)) (abs_nonneg _)
        (by positivity)
      exact this.trans_eq (by ring)
  have I2 : IntegrableOn (fun r => regk2 r * F'' r) (Ioi (1+h)) := by
    refine reg_int_dom measurableSet_Ioi ((reg_k2_cont.mono sub1).mul (c2.mono sub0))
      (g := fun r => (2/(Real.sqrt (h/2)) * K) * r^(-(17/8):ℝ)) ?_ ?_
    · exact (integrableOn_Ioi_rpow_of_lt (by norm_num) (by linarith)).const_mul _
    · intro r hr
      have hr' : 1 + h < r := hr
      have hr0 : 0 < r := by linarith
      have e : r^(-(17/8):ℝ) = r^(-(3/2):ℝ) * r^(-(5/8):ℝ) := by
        rw [← Real.rpow_add hr0]; norm_num
      rw [abs_mul, e]
      have := mul_le_mul (reg_decay hh h1 hr'.le).2.2 (b2 r hr0) (abs_nonneg _)
        (by positivity)
      exact this.trans_eq (by ring)
  refine ⟨I2, ?_⟩
  have hinv : Tendsto (fun r : ℝ => r^(-(1:ℝ))) atTop (𝓝 0) := tendsto_rpow_neg_atTop one_pos
  have T1 : Tendsto (fun r => regk1 r * F r) atTop (𝓝 0) := by
    refine reg_zero_of_bound (g := fun r => (2/(Real.sqrt (h/2))^3 * (2*K)) * r^(-(1:ℝ))) ?_ ?_
    · simpa using hinv.const_mul (2/(Real.sqrt (h/2))^3 * (2*K))
    · filter_upwards [eventually_ge_atTop (2:ℝ)] with r hr
      have hr0 : 0 < r := by linarith
      have e : r^(-(1:ℝ)) = r^(-(5/2):ℝ) * r^((3/2):ℝ) := by
        rw [← Real.rpow_add hr0]; norm_num
      rw [abs_mul, e]
      have := mul_le_mul (reg_decay hh h1 (show 1 + h ≤ r by linarith)).2.1
        (F32 r (by linarith)) (abs_nonneg _) (by positivity)
      exact this.trans_eq (by ring)
  have T2 : Tendsto (fun r => regk2 r * F' r) atTop (𝓝 0) := by
    refine reg_zero_of_bound (g := fun r => (2/(Real.sqrt (h/2)) * (2*K)) * r^(-(1:ℝ))) ?_ ?_
    · simpa using hinv.const_mul (2/(Real.sqrt (h/2)) * (2*K))
    · filter_upwards [eventually_ge_atTop (2:ℝ)] with r hr
      have hr0 : 0 < r := by linarith
      have e : r^(-(1:ℝ)) = r^(-(3/2):ℝ) * r^((1/2):ℝ) := by
        rw [← Real.rpow_add hr0]; norm_num
      rw [abs_mul, e]
      have := mul_le_mul (reg_decay hh h1 (show 1 + h ≤ r by linarith)).2.2
        (F12 r (by linarith)) (abs_nonneg _) (by positivity)
      exact this.trans_eq (by ring)
  have D : ∀ r : ℝ, 1 + h ≤ r → HasDerivAt (fun x => regk1 x * F x - regk2 x * F' x)
      (ker r * F r - regk2 r * F'' r) r := by
    intro r hr
    have hr1 : 1 < r := by linarith
    have hr0 : 0 < r := by linarith
    have A := (reg_ker_deriv hr1).mul (d1 r hr0)
    have B := (reg_k1_deriv hr1).mul (d2 r hr0)
    exact (A.sub B).congr_deriv (by ring)
  have E := integral_Ioi_of_hasDerivAt_of_tendsto
    (f := fun x => regk1 x * F x - regk2 x * F' x)
    (f' := fun r => ker r * F r - regk2 r * F'' r) (a := 1+h) (m := 0)
    (D _ le_rfl).continuousAt.continuousWithinAt
    (fun r hr => D r (le_of_lt hr)) (I1.sub I2) (by simpa using T1.sub T2)
  rw [integral_sub I1 I2] at E
  linarith

lemma reg_taylor {K : ℝ} {F F' F'' : ℝ → ℝ} (hK : 0 ≤ K)
    (d1 : ∀ r, 0 < r → HasDerivAt F (F' r) r) (d2 : ∀ r, 0 < r → HasDerivAt F' (F'' r) r)
    (b2 : ∀ r, 0 < r → |F'' r| ≤ K * r^(-(5/8):ℝ)) {r : ℝ} (hr : 1 ≤ r) :
    |F' r - F' 1| ≤ K * (r-1) ∧ |F r - F 1 - (r-1) * F' 1| ≤ K * (r-1)^2 := by
  have B : ∀ x : ℝ, 1 ≤ x → |F'' x| ≤ K := by
    intro x hx
    have h1 : x^(-(5/8):ℝ) ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos hx (by norm_num)
    exact (b2 x (by linarith)).trans (mul_le_of_le_one_right hK h1)
  have L1 : ∀ x : ℝ, 1 ≤ x → |F' x - F' 1| ≤ K * (x-1) := by
    intro x hx
    have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (f := F') (f' := F'')
      (s := Icc (1:ℝ) x) (x := 1) (y := x) (C := K)
      (fun t ht => (d2 t (by linarith [ht.1])).hasDerivWithinAt)
      (fun t ht => by rw [Real.norm_eq_abs]; exact B t ht.1) (convex_Icc _ _)
      (left_mem_Icc.2 hx) (right_mem_Icc.2 hx)
    rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (show 0 ≤ x - 1 by linarith)] at this
    exact this
  refine ⟨L1 r hr, ?_⟩
  have D : ∀ t : ℝ, 0 < t → HasDerivAt (fun x => F x - F 1 - (x-1) * F' 1) (F' t - F' 1) t := by
    intro t ht
    have A := ((d1 t ht).sub_const (F 1)).sub (((hasDerivAt_id t).sub_const 1).mul_const (F' 1))
    exact A.congr_deriv (by ring)
  have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
    (f := fun x => F x - F 1 - (x-1) * F' 1) (f' := fun t => F' t - F' 1)
    (s := Icc (1:ℝ) r) (x := 1) (y := r) (C := K * (r-1))
    (fun t ht => (D t (by linarith [ht.1])).hasDerivWithinAt)
    (fun t ht => by
      rw [Real.norm_eq_abs]
      exact (L1 t ht.1).trans (mul_le_mul_of_nonneg_left (by linarith [ht.2]) hK))
    (convex_Icc _ _) (left_mem_Icc.2 hr) (right_mem_Icc.2 hr)
  have e : F 1 - F 1 - (1-1) * F' 1 = 0 := by ring
  rw [e, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs,
    abs_of_nonneg (show 0 ≤ r - 1 by linarith)] at this
  exact this.trans_eq (by ring)

lemma reg_mid {h K : ℝ} {F F' F'' : ℝ → ℝ} (hh : 0 < h)
    (d1 : ∀ r, 0 < r → HasDerivAt F (F' r) r) (d2 : ∀ r, 0 < r → HasDerivAt F' (F'' r) r)
    (c2 : ContinuousOn F'' (Ioi 0))
    (b2 : ∀ r, 0 < r → |F'' r| ≤ K * r^(-(5/8):ℝ)) :
    IntegrableOn (fun r => regk2 r * F'' r) (Ioc 1 (1+h)) ∧
    (∫ r in Ioo (1:ℝ) (1+h), ker r * (F r - F 1 - (r-1) * F' 1)) =
      regk1 (1+h) * (F (1+h) - F 1 - h * F' 1) - regk2 (1+h) * (F' (1+h) - F' 1)
        + ∫ r in Ioc (1:ℝ) (1+h), regk2 r * F'' r := by
  have hK : 0 ≤ K := by
    have := (abs_nonneg _).trans (b2 1 one_pos)
    simpa using this
  have sub1 : Ioc 1 (1+h) ⊆ Ioi (1:ℝ) := Ioc_subset_Ioi_self
  have sub0 : Ioc 1 (1+h) ⊆ Ioi (0:ℝ) := sub1.trans (Ioi_subset_Ioi zero_le_one)
  have cF : ContinuousOn F (Ioi 0) := fun r hr => (d1 r hr).continuousAt.continuousWithinAt
  have B2 : ∀ x : ℝ, 1 ≤ x → |F'' x| ≤ K := by
    intro x hx
    have h1 : x^(-(5/8):ℝ) ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos hx (by norm_num)
    exact (b2 x (by linarith)).trans (mul_le_of_le_one_right hK h1)
  have facts : ∀ r : ℝ, 1 < r → |ker r| * (r-1)^2 ≤ 6 * (r-1)^(-(1/2):ℝ) ∧
      |regk1 r| * (r-1)^2 ≤ 2 * Real.sqrt (r-1) ∧ |regk2 r| * (r-1) ≤ 2 * Real.sqrt (r-1) ∧
      |regk2 r| ≤ 2 * (r-1)^(-(1/2):ℝ) := by
    intro r hr
    obtain ⟨B0, B1, B3⟩ := reg_bounds hr
    have ha : 0 < Real.sqrt (r-1) := Real.sqrt_pos.2 (by linarith)
    have hb : 1 ≤ Real.sqrt r := by
      rw [Real.one_le_sqrt]; linarith
    have hb2 : (1:ℝ) ≤ Real.sqrt r ^ 2 := one_le_pow₀ hb
    have e : r - 1 = Real.sqrt (r-1) ^ 2 := (Real.sq_sqrt (by linarith)).symm
    have e1 : (r-1)^(-(1/2):ℝ) = (Real.sqrt (r-1))⁻¹ := by
      have := reg_rpow_neg_half (show 0 ≤ r - 1 by linarith) 1
      simpa using this
    have drop : ∀ (n : ℕ) (C : ℝ), 0 ≤ C → C/(Real.sqrt (r-1)^n * Real.sqrt r^2)
        ≤ C / Real.sqrt (r-1)^n := by
      intro n C hC
      apply div_le_div_of_nonneg_left hC (by positivity)
      exact le_mul_of_one_le_right (by positivity) hb2
    have C0 := B0.trans (drop 5 6 (by norm_num))
    have C1 := B1.trans (drop 3 2 (by norm_num))
    have C2 : |regk2 r| ≤ 2 / Real.sqrt (r-1) := by
      have := drop 1 2 (by norm_num)
      simp only [pow_one] at this
      exact B3.trans this
    rw [e1]
    generalize Real.sqrt (r-1) = a at *
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [e]
      exact (mul_le_mul_of_nonneg_right C0 (by positivity)).trans_eq (by field_simp)
    · rw [e]
      exact (mul_le_mul_of_nonneg_right C1 (by positivity)).trans_eq (by field_simp)
    · rw [e]
      exact (mul_le_mul_of_nonneg_right C2 (by positivity)).trans_eq (by field_simp)
    · exact C2.trans_eq (by ring)
  have cR : ContinuousOn (fun r => F r - F 1 - (r-1) * F' 1) (Ioi 0) :=
    (cF.sub continuousOn_const).sub
      ((continuousOn_id.sub continuousOn_const).mul continuousOn_const)
  have sing := reg_int_sing h hh.le
  have I1 : IntegrableOn (fun r => ker r * (F r - F 1 - (r-1) * F' 1)) (Ioc 1 (1+h)) := by
    refine reg_int_dom measurableSet_Ioc ((reg_ker_cont.mono sub1).mul (cR.mono sub0))
      (g := fun r => (6*K) * (r-1)^(-(1/2):ℝ)) (sing.const_mul _) ?_
    intro r hr
    rw [abs_mul]
    have T := (reg_taylor hK d1 d2 b2 hr.1.le).2
    have := mul_le_mul_of_nonneg_left T (abs_nonneg (ker r))
    have := mul_le_mul_of_nonneg_right (facts r hr.1).1 hK
    nlinarith
  have I2 : IntegrableOn (fun r => regk2 r * F'' r) (Ioc 1 (1+h)) := by
    refine reg_int_dom measurableSet_Ioc ((reg_k2_cont.mono sub1).mul (c2.mono sub0))
      (g := fun r => (2*K) * (r-1)^(-(1/2):ℝ)) (sing.const_mul _) ?_
    intro r hr
    rw [abs_mul]
    have := mul_le_mul (facts r hr.1).2.2.2 (B2 r hr.1.le) (abs_nonneg _)
      (mul_nonneg zero_le_two (Real.rpow_nonneg (by linarith [hr.1]) _))
    exact this.trans_eq (by ring)
  refine ⟨I2, ?_⟩
  have D : ∀ r : ℝ, 1 < r → HasDerivAt
      (fun x => regk1 x * (F x - F 1 - (x-1) * F' 1) - regk2 x * (F' x - F' 1))
      (ker r * (F r - F 1 - (r-1) * F' 1) - regk2 r * F'' r) r := by
    intro r hr1
    have hr0 : 0 < r := by linarith
    have R := ((d1 r hr0).sub_const (F 1)).sub (((hasDerivAt_id r).sub_const 1).mul_const (F' 1))
    have A := (reg_ker_deriv hr1).mul R
    have B := (reg_k1_deriv hr1).mul ((d2 r hr0).sub_const (F' 1))
    refine (A.sub B).congr_deriv ?_
    simp only [Pi.sub_apply, id_eq]
    ring
  have T0 : Tendsto (fun x => regk1 x * (F x - F 1 - (x-1) * F' 1) - regk2 x * (F' x - F' 1))
      (𝓝[>] 1) (𝓝 0) := by
    refine reg_zero_of_bound (g := fun x => (4*K) * Real.sqrt (x-1)) ?_ ?_
    · have c : Continuous (fun x : ℝ => (4*K) * Real.sqrt (x-1)) := by fun_prop
      have := c.tendsto 1
      simp only [sub_self, Real.sqrt_zero, mul_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with r hr
      have hr1 : 1 < r := hr
      obtain ⟨T1, T2⟩ := reg_taylor hK d1 d2 b2 hr1.le
      have P := mul_le_mul_of_nonneg_left T2 (abs_nonneg (regk1 r))
      have Q := mul_le_mul_of_nonneg_left T1 (abs_nonneg (regk2 r))
      have P' := mul_le_mul_of_nonneg_right (facts r hr1).2.1 hK
      have Q' := mul_le_mul_of_nonneg_right (facts r hr1).2.2.1 hK
      refine (abs_sub _ _).trans ?_
      rw [abs_mul, abs_mul]
      nlinarith
  have Th := (D (1+h) (by linarith)).continuousAt.tendsto.mono_left
    (nhdsWithin_le_nhds (s := Iio (1+h)))
  have J1 : IntervalIntegrable (fun r => ker r * (F r - F 1 - (r-1) * F' 1)) volume 1 (1+h) :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le (by linarith)).2 I1
  have J2 : IntervalIntegrable (fun r => regk2 r * F'' r) volume 1 (1+h) :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le (by linarith)).2 I2
  have E := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_tendsto
    (show (1:ℝ) < 1+h by linarith) (fun r hr => D r hr.1) (J1.sub J2) T0 Th
  rw [intervalIntegral.integral_sub J1 J2,
    intervalIntegral.integral_of_le (show (1:ℝ) ≤ 1+h by linarith),
    intervalIntegral.integral_of_le (show (1:ℝ) ≤ 1+h by linarith),
    integral_Ioc_eq_integral_Ioo] at E
  have e : (1:ℝ) + h - 1 = h := by ring
  rw [e, sub_zero] at E
  linarith

lemma reg_low {K : ℝ} {F F' F'' : ℝ → ℝ}
    (d1 : ∀ r, 0 < r → HasDerivAt F (F' r) r) (d2 : ∀ r, 0 < r → HasDerivAt F' (F'' r) r)
    (c2 : ContinuousOn F'' (Ioi 0))
    (b0 : ∀ r, 0 < r → |F r| ≤ K * (r + r^((3/2):ℝ))) (b1 : ∀ r, 0 < r → |F' r| ≤ K * (1 + r^((1/2):ℝ)))
    (b2 : ∀ r, 0 < r → |F'' r| ≤ K * r^(-(5/8):ℝ)) :
    (∫ r in Ioo (0:ℝ) 1, r^(-(3/2):ℝ) * F r) =
      -2 * F 1 + 4 * F' 1 - 4 * ∫ r in Ioo (0:ℝ) 1, r^((1/2):ℝ) * F'' r := by
  have hK : 0 ≤ K := by
    have := (abs_nonneg _).trans (b2 1 one_pos)
    simpa using this
  have sub0 : Ioc (0:ℝ) 1 ⊆ Ioi (0:ℝ) := Ioc_subset_Ioi_self
  have cF : ContinuousOn F (Ioi 0) := fun r hr => (d1 r hr).continuousAt.continuousWithinAt
  have F1 : ∀ r : ℝ, 0 < r → r ≤ 1 → |F r| ≤ 2*K*r := by
    intro r hr hr1
    have : r^((3/2):ℝ) ≤ r := by
      have := Real.rpow_le_rpow_of_exponent_ge hr hr1 (show (1:ℝ) ≤ 3/2 by norm_num)
      simpa using this
    have := mul_le_mul_of_nonneg_left (add_le_add (le_refl r) this) hK
    exact (b0 r hr).trans (this.trans_eq (by ring))
  have F2 : ∀ r : ℝ, 0 < r → r ≤ 1 → |F' r| ≤ 2*K := by
    intro r hr hr1
    have : r^((1/2):ℝ) ≤ 1 := Real.rpow_le_one hr.le hr1 (by norm_num)
    have := mul_le_mul_of_nonneg_left (add_le_add (le_refl (1:ℝ)) this) hK
    exact (b1 r hr).trans (this.trans_eq (by ring))
  have sing : ∀ p : ℝ, -1 < p → IntegrableOn (fun r : ℝ => r^p) (Ioc 0 1) := by
    intro p hp
    exact (intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).1
      (intervalIntegral.intervalIntegrable_rpow' hp)
  have cp : ∀ p : ℝ, ContinuousOn (fun r : ℝ => r^p) (Ioc 0 1) := fun p r hr =>
    (continuousAt_id.rpow_const (Or.inl hr.1.ne')).continuousWithinAt
  have I1 : IntegrableOn (fun r => r^(-(3/2):ℝ) * F r) (Ioc 0 1) := by
    refine reg_int_dom measurableSet_Ioc ((cp _).mul (cF.mono sub0))
      (g := fun r => (2*K) * r^(-(1/2):ℝ)) ((sing _ (by norm_num)).const_mul _) ?_
    intro r hr
    have e : r^(-(1/2):ℝ) = r^(-(3/2):ℝ) * r := by
      rw [← Real.rpow_add_one hr.1.ne']; norm_num
    rw [abs_mul, abs_of_nonneg (Real.rpow_nonneg hr.1.le _), e]
    have := mul_le_mul_of_nonneg_left (F1 r hr.1 hr.2) (Real.rpow_nonneg hr.1.le (-(3/2)))
    exact this.trans_eq (by ring)
  have I2 : IntegrableOn (fun r => r^((1/2):ℝ) * F'' r) (Ioc 0 1) := by
    refine reg_int_dom measurableSet_Ioc ((cp _).mul (c2.mono sub0))
      (g := fun r => K * r^(-(1/8):ℝ)) ((sing _ (by norm_num)).const_mul _) ?_
    intro r hr
    have e : r^(-(1/8):ℝ) = r^((1/2):ℝ) * r^(-(5/8):ℝ) := by
      rw [← Real.rpow_add hr.1]; norm_num
    rw [abs_mul, abs_of_nonneg (Real.rpow_nonneg hr.1.le _), e]
    have := mul_le_mul_of_nonneg_left (b2 r hr.1) (Real.rpow_nonneg hr.1.le (1/2))
    exact this.trans_eq (by ring)
  have D : ∀ r : ℝ, 0 < r → HasDerivAt
      (fun x => -2 * (x^(-(1/2):ℝ) * F x) + 4 * (x^((1/2):ℝ) * F' x))
      (r^(-(3/2):ℝ) * F r + 4 * (r^((1/2):ℝ) * F'' r)) r := by
    intro r hr
    have A := ((hasDerivAt_id r).rpow_const (p := (-(1/2):ℝ)) (Or.inl hr.ne')).mul (d1 r hr)
    have B := ((hasDerivAt_id r).rpow_const (p := ((1/2):ℝ)) (Or.inl hr.ne')).mul (d2 r hr)
    refine ((A.const_mul (-2)).add (B.const_mul 4)).congr_deriv ?_
    have e1 : (-(1/2):ℝ) - 1 = -(3/2) := by norm_num
    have e2 : ((1/2):ℝ) - 1 = -(1/2) := by norm_num
    simp only [id_eq, e1, e2]
    ring
  have T0 : Tendsto (fun x => -2 * (x^(-(1/2):ℝ) * F x) + 4 * (x^((1/2):ℝ) * F' x))
      (𝓝[>] 0) (𝓝 0) := by
    refine reg_zero_of_bound (g := fun x => (12*K) * x^((1/2):ℝ)) ?_ ?_
    · have c : Continuous (fun x : ℝ => (12*K) * x^((1/2):ℝ)) :=
        continuous_const.mul (Real.continuous_rpow_const (by norm_num))
      have := c.tendsto 0
      rw [Real.zero_rpow (by norm_num), mul_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [Ioo_mem_nhdsGT (show (0:ℝ) < 1 by norm_num)] with r hr
      have e : r^((1/2):ℝ) = r^(-(1/2):ℝ) * r := by
        rw [← Real.rpow_add_one hr.1.ne']; norm_num
      have P := mul_le_mul_of_nonneg_left (F1 r hr.1 hr.2.le)
        (Real.rpow_nonneg hr.1.le (-(1/2)))
      have Q := mul_le_mul_of_nonneg_left (F2 r hr.1 hr.2.le)
        (Real.rpow_nonneg hr.1.le (1/2))
      refine (abs_add_le _ _).trans ?_
      rw [abs_mul, abs_mul, abs_mul, abs_mul, abs_of_nonneg (Real.rpow_nonneg hr.1.le _),
        abs_of_nonneg (Real.rpow_nonneg hr.1.le _), abs_neg, abs_two,
        abs_of_nonneg (show (0:ℝ) ≤ 4 by norm_num)]
      have P' : r^(-(1/2):ℝ) * |F r| ≤ 2*K * r^((1/2):ℝ) := by
        refine P.trans_eq ?_
        rw [e]; ring
      nlinarith
  have T1 := (D 1 one_pos).continuousAt.tendsto.mono_left (nhdsWithin_le_nhds (s := Iio 1))
  have J1 : IntervalIntegrable (fun r => r^(-(3/2):ℝ) * F r) volume 0 1 :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).2 I1
  have J2 : IntervalIntegrable (fun r => r^((1/2):ℝ) * F'' r) volume 0 1 :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).2 I2
  have E := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_tendsto
    (show (0:ℝ) < 1 by norm_num) (fun r hr => D r hr.1) (J1.add (J2.const_mul 4)) T0 T1
  rw [intervalIntegral.integral_add J1 (J2.const_mul 4), intervalIntegral.integral_const_mul,
    intervalIntegral.integral_of_le zero_le_one, intervalIntegral.integral_of_le zero_le_one,
    integral_Ioc_eq_integral_Ioo, integral_Ioc_eq_integral_Ioo] at E
  simp only [Real.one_rpow, one_mul, sub_zero] at E
  linarith

lemma reg_constA (h : ℝ) : regA h = regk1 (1+h) + 2 := by
  have e : (1:ℝ) + h - 1 = h := by ring
  unfold regA regk1
  rw [e]
  ring

lemma reg_constB {h : ℝ} (hh : 0 < h) : regB h = h * regk1 (1+h) - regk2 (1+h) - 4 := by
  have e : (1:ℝ) + h - 1 = h := by ring
  have h1 : (0:ℝ) < 1 + h := by linarith
  have a : h^(-(1/2):ℝ) = h^(-(3/2):ℝ) * h := by
    rw [← Real.rpow_add_one hh.ne']; norm_num
  have b : h^((1/2):ℝ) = h^(-(1/2):ℝ) * h := by
    rw [← Real.rpow_add_one hh.ne']; norm_num
  have c : (1+h)^((1/2):ℝ) = (1+h)^(-(1/2):ℝ) * (1+h) := by
    rw [← Real.rpow_add_one h1.ne']; norm_num
  unfold regB regk1 regk2
  rw [e, c, b, a]
  ring

theorem reg_eq {h K : ℝ} {F F' F'' : ℝ → ℝ} (hh : 0 < h) (h1 : h < 1)
    (d1 : ∀ r, 0 < r → HasDerivAt F (F' r) r) (d2 : ∀ r, 0 < r → HasDerivAt F' (F'' r) r)
    (c2 : ContinuousOn F'' (Ioi 0))
    (b0 : ∀ r, 0 < r → |F r| ≤ K * (r + r^((3/2):ℝ))) (b1 : ∀ r, 0 < r → |F' r| ≤ K * (1 + r^((1/2):ℝ)))
    (b2 : ∀ r, 0 < r → |F'' r| ≤ K * r^(-(5/8):ℝ)) :
    Reg h F (F' 1) =
      (∫ r in Ioi (1:ℝ), (2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ) - 4*r^((1/2):ℝ)) * F'' r)
      - 4 * ∫ r in Ioo (0:ℝ) 1, r^((1/2):ℝ) * F'' r := by
  have T := reg_tail hh h1 d1 d2 c2 b0 b1 b2
  have M := reg_mid hh d1 d2 c2 b2
  have L := reg_low d1 d2 c2 b0 b1 b2
  have U : (∫ r in Ioi (1:ℝ), regk2 r * F'' r) =
      (∫ r in Ioc (1:ℝ) (1+h), regk2 r * F'' r) + ∫ r in Ioi (1+h), regk2 r * F'' r := by
    rw [← setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi M.1 T.1,
      Ioc_union_Ioi_eq_Ioi (show (1:ℝ) ≤ 1+h by linarith)]
  change _ = (∫ r in Ioi (1:ℝ), regk2 r * F'' r) - _
  unfold Reg
  rw [U, L, T.2, M.2, reg_constA h, reg_constB hh]
  ring

end
end Smol
end ModuleRegEq

section ModulePhiId
/-! The regularised kernel integral of an exponential. -/
open MeasureTheory Set Filter Topology
namespace Smol
noncomputable section

lemma phi_gamma {p y : ℝ} (hp : -1 < p) (hy : 0 < y) :
    IntegrableOn (fun t : ℝ => t^p * Real.exp (-(y*t))) (Ioi 0) ∧
    (∫ t in Ioi (0:ℝ), t^p * Real.exp (-(y*t))) = (1/y)^(p+1) * Real.Gamma (p+1) := by
  have ha : 0 < p + 1 := by linarith
  have E := Real.integral_rpow_mul_exp_neg_mul_Ioi ha hy
  have e : p + 1 - 1 = p := by ring
  rw [e] at E
  refine ⟨?_, E⟩
  refine Integrable.of_integral_ne_zero ?_
  rw [E]
  have h1 : 0 < (1/y)^(p+1) := Real.rpow_pos_of_pos (by positivity) _
  exact (mul_pos h1 (Real.Gamma_pos_of_pos ha)).ne'

lemma phi_shift (g : ℝ → ℝ) :
    (∫ r in Ioi (1:ℝ), g r) = ∫ u in Ioi (0:ℝ), g (u+1) := by
  have E := (measurePreserving_add_right (volume : Measure ℝ) 1).setIntegral_preimage_emb
    (measurableEmbedding_addRight (1:ℝ)) g (Ioi 1)
  rw [preimage_add_const_Ioi, sub_self] at E
  exact E.symm

lemma phi_shift_int (g : ℝ → ℝ) (hg : IntegrableOn (fun u => g (u+1)) (Ioi 0)) :
    IntegrableOn g (Ioi 1) := by
  have E := (measurePreserving_add_right (volume : Measure ℝ) 1).integrableOn_comp_preimage
    (measurableEmbedding_addRight (1:ℝ)) (f := g) (s := Ioi 1)
  rw [preimage_add_const_Ioi, sub_self] at E
  exact E.1 hg

lemma phi_bound {y r : ℝ} (hy : 0 < y) (hr : 0 < r) :
    Real.exp (-(r*y)) ≤ (1 + 1/y) * r^(-(5/8):ℝ) := by
  have h1 : r^((5/8):ℝ) * Real.exp (-(r*y)) ≤ 1 + 1/y := by
    have hy' : 0 ≤ 1/y := by positivity
    have he : Real.exp (-(r*y)) ≤ 1 := by
      rw [Real.exp_le_one_iff]
      have := mul_pos hr hy
      linarith
    rcases le_or_gt r 1 with h | h
    · have : r^((5/8):ℝ) ≤ 1 := Real.rpow_le_one hr.le h (by norm_num)
      have := mul_le_mul this he (Real.exp_pos _).le zero_le_one
      linarith
    · have a : r^((5/8):ℝ) ≤ r := by
        have := Real.rpow_le_rpow_of_exponent_le h.le (show (5/8:ℝ) ≤ 1 by norm_num)
        simpa using this
      have b : r * Real.exp (-(r*y)) ≤ 1/y := by
        rw [le_div_iff₀ hy, Real.exp_neg, mul_comm r (Real.exp _)⁻¹, mul_assoc,
          inv_mul_le_iff₀ (Real.exp_pos _), mul_one]
        have := Real.add_one_le_exp (r*y)
        linarith
      have := mul_le_mul_of_nonneg_right a (Real.exp_pos (-(r*y))).le
      linarith
  have e : r^(-(5/8):ℝ) * r^((5/8):ℝ) = 1 := by
    rw [← Real.rpow_add hr]; norm_num
  have h2 := mul_le_mul_of_nonneg_left h1 (Real.rpow_nonneg hr.le (-(5/8)))
  rw [← mul_assoc, e, one_mul] at h2
  linarith

theorem phi_identity {h y : ℝ} (hh : 0 < h) (h1 : h < 1) (hy : 0 < y) :
    Real.sqrt y * (1 - (1+y) * Real.exp (-y)) =
      Cst * Reg h (fun r => 1 - Real.exp (-(r*y))) (y * Real.exp (-y)) := by
  have dexp : ∀ r : ℝ, HasDerivAt (fun x => Real.exp (-(x*y))) (Real.exp (-(r*y)) * (-y)) r := by
    intro r
    have := (((hasDerivAt_id r).mul_const y).neg).exp
    simpa only [id_eq, one_mul, Pi.neg_apply] using this
  have d1 : ∀ r : ℝ, 0 < r → HasDerivAt (fun r => 1 - Real.exp (-(r*y)))
      ((fun r => y * Real.exp (-(r*y))) r) r := by
    intro r _
    exact ((dexp r).const_sub 1).congr_deriv (by ring)
  have d2 : ∀ r : ℝ, 0 < r → HasDerivAt (fun r => y * Real.exp (-(r*y)))
      ((fun r => -(y^2 * Real.exp (-(r*y)))) r) r := by
    intro r _
    exact ((dexp r).const_mul y).congr_deriv (by ring)
  have c2 : ContinuousOn (fun r => -(y^2 * Real.exp (-(r*y)))) (Ioi 0) := by
    have : Continuous (fun r => -(y^2 * Real.exp (-(r*y)))) := by fun_prop
    exact this.continuousOn
  have hK : y ≤ y^2 + 2*y := by nlinarith
  have b0 : ∀ r : ℝ, 0 < r → |1 - Real.exp (-(r*y))| ≤ (y^2+2*y) * (r + r^((3/2):ℝ)) := by
    intro r hr
    have hry := mul_pos hr hy
    have he : Real.exp (-(r*y)) ≤ 1 := by
      rw [Real.exp_le_one_iff]; linarith
    have := Real.add_one_le_exp (-(r*y))
    rw [abs_of_nonneg (by linarith)]
    have h3 : 0 ≤ r^((3/2):ℝ) := Real.rpow_nonneg hr.le _
    have : y * r ≤ (y^2+2*y) * (r + r^((3/2):ℝ)) :=
      mul_le_mul hK (le_add_of_nonneg_right h3) hr.le (by positivity)
    nlinarith
  have b1 : ∀ r : ℝ, 0 < r → |y * Real.exp (-(r*y))| ≤ (y^2+2*y) * (1 + r^((1/2):ℝ)) := by
    intro r hr
    have he : Real.exp (-(r*y)) ≤ 1 := by
      rw [Real.exp_le_one_iff]
      have := mul_pos hr hy
      linarith
    have h3 : 0 ≤ r^((1/2):ℝ) := Real.rpow_nonneg hr.le _
    rw [abs_of_nonneg (by positivity)]
    exact mul_le_mul hK (he.trans (le_add_of_nonneg_right h3)) (Real.exp_pos _).le (by positivity)
  have b2 : ∀ r : ℝ, 0 < r → |-(y^2 * Real.exp (-(r*y)))| ≤ (y^2+2*y) * r^(-(5/8):ℝ) := by
    intro r hr
    rw [abs_neg, abs_of_nonneg (by positivity)]
    have := mul_le_mul_of_nonneg_left (phi_bound hy hr) (sq_nonneg y)
    refine this.trans (le_of_lt ?_)
    have e : y^2 * ((1 + 1/y) * r^(-(5/8):ℝ)) = (y^2 + y) * r^(-(5/8):ℝ) := by
      field_simp
    rw [e]
    exact mul_lt_mul_of_pos_right (by linarith) (Real.rpow_pos_of_pos hr _)
  have R := reg_eq (K := y^2+2*y) (F := fun r => 1 - Real.exp (-(r*y)))
    (F' := fun r => y * Real.exp (-(r*y))) (F'' := fun r => -(y^2 * Real.exp (-(r*y))))
    hh h1 d1 d2 c2 b0 b1 b2
  simp only [one_mul] at R
  rw [R]
  -- the two Gamma integrals
  have G1 := phi_gamma (p := -(1/2)) (by norm_num) hy
  have G2 := phi_gamma (p := (1/2)) (by norm_num) hy
  have eshift : ∀ u : ℝ, 0 < u →
      (2*(u+1-1)^(-(1/2):ℝ) + 4*(u+1-1)^((1/2):ℝ)) * -(y^2 * Real.exp (-((u+1)*y)))
      = -(y^2 * Real.exp (-y)) * (2 * (u^(-(1/2):ℝ) * Real.exp (-(y*u)))
          + 4 * (u^((1/2):ℝ) * Real.exp (-(y*u)))) := by
    intro u _
    have e : Real.exp (-((u+1)*y)) = Real.exp (-y) * Real.exp (-(y*u)) := by
      rw [← Real.exp_add]; congr 1; ring
    rw [add_sub_cancel_right, e]
    ring
  have I1 : IntegrableOn (fun r => (2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ))
      * -(y^2 * Real.exp (-(r*y)))) (Ioi 1) := by
    apply phi_shift_int
    have J : IntegrableOn (fun u : ℝ => -(y^2 * Real.exp (-y)) * (2 * (u^(-(1/2):ℝ) * Real.exp (-(y*u)))
          + 4 * (u^((1/2):ℝ) * Real.exp (-(y*u))))) (Ioi 0) :=
      ((G1.1.const_mul 2).add (G2.1.const_mul 4)).const_mul _
    exact J.congr_fun (fun u hu => (eshift u hu).symm) measurableSet_Ioi
  have V1 : (∫ r in Ioi (1:ℝ), (2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ))
      * -(y^2 * Real.exp (-(r*y))))
      = -(y^2 * Real.exp (-y)) * (2 * ((1/y)^(-(1/2)+1 : ℝ) * Real.Gamma (-(1/2)+1))
          + 4 * ((1/y)^((1/2)+1 : ℝ) * Real.Gamma ((1/2)+1))) := by
    rw [phi_shift, setIntegral_congr_fun measurableSet_Ioi (fun u hu => eshift u hu),
      integral_const_mul, integral_add (G1.1.const_mul 2) (G2.1.const_mul 4),
      integral_const_mul, integral_const_mul, G1.2, G2.2]
  have eI2 : ∀ r : ℝ, r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y)))
      = -(y^2) * (r^((1/2):ℝ) * Real.exp (-(y*r))) := by
    intro r
    rw [mul_comm r y]
    ring
  have I2 : IntegrableOn (fun r => r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y)))) (Ioi 0) := by
    simp only [eI2]
    exact G2.1.const_mul _
  have V2 : (∫ r in Ioi (0:ℝ), r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y))))
      = -(y^2) * ((1/y)^((1/2)+1 : ℝ) * Real.Gamma ((1/2)+1)) := by
    simp only [eI2]
    rw [integral_const_mul, G2.2]
  have I2a : IntegrableOn (fun r => r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y)))) (Ioc 0 1) :=
    I2.mono_set Ioc_subset_Ioi_self
  have I2b : IntegrableOn (fun r => r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y)))) (Ioi 1) :=
    I2.mono_set (Ioi_subset_Ioi zero_le_one)
  have U : (∫ r in Ioi (0:ℝ), r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y))))
      = (∫ r in Ioo (0:ℝ) 1, r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y))))
        + ∫ r in Ioi (1:ℝ), r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y))) := by
    rw [← integral_Ioc_eq_integral_Ioo,
      ← setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi I2a I2b,
      Ioc_union_Ioi_eq_Ioi (zero_le_one' ℝ)]
  have W : (∫ r in Ioi (1:ℝ), (2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ) - 4*r^((1/2):ℝ))
        * -(y^2 * Real.exp (-(r*y))))
      = (∫ r in Ioi (1:ℝ), (2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ))
          * -(y^2 * Real.exp (-(r*y))))
        - 4 * ∫ r in Ioi (1:ℝ), r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y))) := by
    rw [← integral_const_mul, ← integral_sub I1 (I2b.const_mul 4)]
    refine setIntegral_congr_fun measurableSet_Ioi (fun r _ => ?_)
    ring
  have total : (∫ r in Ioi (1:ℝ), (2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ) - 4*r^((1/2):ℝ))
        * -(y^2 * Real.exp (-(r*y))))
      - 4 * (∫ r in Ioo (0:ℝ) 1, r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y))))
      = (∫ r in Ioi (1:ℝ), (2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ))
          * -(y^2 * Real.exp (-(r*y))))
        - 4 * ∫ r in Ioi (0:ℝ), r^((1/2):ℝ) * -(y^2 * Real.exp (-(r*y))) := by
    rw [W, U]
    ring
  rw [total, V1, V2]
  -- evaluate
  have g1 : Real.Gamma (-(1/2)+1) = Real.sqrt Real.pi := by
    have e : (-(1/2)+1 : ℝ) = 1/2 := by norm_num
    rw [e, Real.Gamma_one_half_eq]
  have g2 : Real.Gamma ((1/2)+1) = 1/2 * Real.sqrt Real.pi := by
    rw [Real.Gamma_add_one (by norm_num), Real.Gamma_one_half_eq]
  have p1 : (1/y)^(-(1/2)+1 : ℝ) = (Real.sqrt y)⁻¹ := by
    have e : (-(1/2)+1 : ℝ) = 1/2 := by norm_num
    rw [e, ← Real.sqrt_eq_rpow, one_div, Real.sqrt_inv]
  have p2 : (1/y)^((1/2)+1 : ℝ) = (Real.sqrt y)⁻¹ * (1/y) := by
    rw [Real.rpow_add_one (by positivity), ← Real.sqrt_eq_rpow, one_div, Real.sqrt_inv]
  rw [g1, g2, p1, p2]
  unfold Cst
  have hs : 0 < Real.sqrt y := Real.sqrt_pos.2 hy
  have hpi : 0 < Real.sqrt Real.pi := Real.sqrt_pos.2 Real.pi_pos
  have ey : y = (Real.sqrt y)^2 := (Real.sq_sqrt hy.le).symm
  generalize Real.sqrt y = s at *
  subst ey
  field_simp
  ring

end
end Smol
end ModulePhiId

section ModulePowerConst
/-! The constant for the power 11/8: a Beta integral and a Gamma ratio bound. -/
open MeasureTheory Set Filter Topology
namespace Smol
noncomputable section

/-- Gamma ratio. -/
def pw_R (y : ℝ) : ℝ := Real.Gamma (y + 1/2) / Real.Gamma y

lemma pw_R_pos {y : ℝ} (hy : 0 < y) : 0 < pw_R y :=
  div_pos (Real.Gamma_pos_of_pos (by linarith)) (Real.Gamma_pos_of_pos hy)

lemma pw_R_succ {y : ℝ} (hy : 0 < y) : pw_R (y+1) = pw_R y * ((y+1/2)/y) := by
  have h1 : Real.Gamma (y + 1 + 1/2) = (y+1/2) * Real.Gamma (y+1/2) := by
    rw [show y + 1 + 1/2 = (y+1/2)+1 by ring]
    exact Real.Gamma_add_one (by positivity)
  have h2 : Real.Gamma (y+1) = y * Real.Gamma y := Real.Gamma_add_one hy.ne'
  have h3 := (Real.Gamma_pos_of_pos hy).ne'
  unfold pw_R
  rw [h1, h2]
  field_simp

lemma pw_R_lower {y : ℝ} (hy : 0 < y) : y^2 ≤ pw_R y ^ 2 * (y+1/2) := by
  have hg := Real.Gamma_pos_of_pos hy
  have hm : 0 < Real.Gamma (y+1/2) := Real.Gamma_pos_of_pos (by linarith)
  have key := Real.Gamma_mul_add_mul_le_rpow_Gamma_mul_rpow_Gamma (s := y+1/2) (t := y+3/2)
    (a := 1/2) (b := 1/2) (by linarith) (by linarith) (by norm_num) (by norm_num) (by norm_num)
  rw [show (1/2 : ℝ) * (y+1/2) + 1/2 * (y+3/2) = y+1 by ring, ← Real.sqrt_eq_rpow,
    ← Real.sqrt_eq_rpow, ← Real.sqrt_mul hm.le, Real.Gamma_add_one hy.ne',
    show y + 3/2 = (y+1/2)+1 by ring, Real.Gamma_add_one (by positivity : y+1/2 ≠ 0)] at key
  have h2 := pow_le_pow_left₀ (mul_nonneg hy.le hg.le) key 2
  rw [Real.sq_sqrt (by positivity)] at h2
  unfold pw_R
  rw [div_pow, div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
  nlinarith

lemma pw_R_sq {y : ℝ} (hy : 5/8 ≤ y) : y - 1/4 ≤ pw_R y ^ 2 := by
  have hy0 : 0 < y := by linarith
  set f : ℝ → ℝ := fun z => pw_R z ^ 2 / (z - 1/4) with hf
  have step : ∀ z : ℝ, 5/8 ≤ z → f (z+1) ≤ f z := by
    intro z hz
    have hz0 : 0 < z := by linarith
    have h1 : (0:ℝ) < z - 1/4 := by linarith
    have h2 : (0:ℝ) < z + 1 - 1/4 := by linarith
    simp only [hf]
    rw [pw_R_succ hz0, div_le_div_iff₀ h2 h1, mul_pow, div_pow, mul_assoc]
    apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
    rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
    nlinarith
  have iter : ∀ m : ℕ, f (y+m) ≤ f y := by
    intro m
    induction m with
    | zero => simp
    | succ n ih =>
      have hn : (0:ℝ) ≤ n := Nat.cast_nonneg n
      have := step (y+n) (by linarith)
      rw [Nat.cast_succ, ← add_assoc]
      exact this.trans ih
  have low : ∀ z : ℝ, 5/8 ≤ z → 1 - 1/(4*z) ≤ f z := by
    intro z hz
    have hz0 : 0 < z := by linarith
    have h1 : (0:ℝ) < z - 1/4 := by linarith
    have h := pw_R_lower hz0
    simp only [hf]
    rw [le_div_iff₀ h1]
    have e : (1 - 1/(4*z)) * (z - 1/4) * (z+1/2) ≤ z^2 := by
      have : z^2 - (1 - 1/(4*z)) * (z - 1/4) * (z+1/2) = (6*z - 1) / (32 * z) := by
        field_simp
        ring
      have : 0 ≤ (6*z - 1) / (32 * z) := div_nonneg (by linarith) (by linarith)
      linarith
    exact le_of_mul_le_mul_right (e.trans h) (by linarith)
  have one : 1 ≤ f y := by
    by_contra hc
    rw [not_le] at hc
    obtain ⟨m, hm⟩ := exists_nat_gt (1/(1 - f y))
    have hd : 0 < 1 - f y := by linarith
    have hm0 : (0:ℝ) < m := lt_trans (by positivity) hm
    rw [div_lt_iff₀ hd] at hm
    have h1 := (low (y+m) (by linarith)).trans (iter m)
    have h2 : 1/(4*(y+m)) ≤ 1/(4*(m:ℝ)) :=
      one_div_le_one_div_of_le (by linarith) (by linarith)
    have h3 : 1/(4*(m:ℝ)) < 1 - f y := by
      rw [div_lt_iff₀ (by linarith)]
      nlinarith
    linarith
  simp only [hf] at one
  rwa [le_div_iff₀ (by linarith), one_mul] at one

lemma pw_ratio : (65504/100000 : ℝ) ≤ pw_R (5/8) := by
  have h29 := pw_R_sq (y := 29/8) (by norm_num)
  have e1 := pw_R_succ (y := 5/8) (by norm_num)
  have e2 := pw_R_succ (y := 13/8) (by norm_num)
  have e3 := pw_R_succ (y := 21/8) (by norm_num)
  rw [show (5/8 : ℝ) + 1 = 13/8 by norm_num] at e1
  rw [show (13/8 : ℝ) + 1 = 21/8 by norm_num] at e2
  rw [show (21/8 : ℝ) + 1 = 29/8 by norm_num, e2, e1] at e3
  have h0 := pw_R_pos (y := 5/8) (by norm_num)
  have e4 : pw_R (29/8) = pw_R (5/8) * (3825/1365) := by
    rw [e3]; ring
  rw [e4, mul_pow] at h29
  by_contra hc
  rw [not_le] at hc
  have := pow_lt_pow_left₀ hc h0.le two_ne_zero
  nlinarith

/-- Real Beta integrand. -/
def pw_b (u : ℝ) : ℝ := u^(-(7/8):ℝ) * (1-u)^(-(1/2):ℝ)

lemma pw_cast {u : ℝ} (h0 : 0 ≤ u) (h1 : u ≤ 1) :
    (u:ℂ)^(((1/8 : ℝ) : ℂ) - 1) * (1 - (u:ℂ))^(((1/2 : ℝ) : ℂ) - 1) = ((pw_b u : ℝ) : ℂ) := by
  have h1' : (0:ℝ) ≤ 1 - u := by linarith
  unfold pw_b
  rw [Complex.ofReal_mul, Complex.ofReal_cpow h0, Complex.ofReal_cpow h1']
  congr 2
  · push_cast; ring
  · push_cast; ring
  · push_cast; ring

lemma pw_b_int : IntervalIntegrable pw_b volume 0 1 := by
  have h := Complex.betaIntegral_convergent (u := ((1/8 : ℝ) : ℂ)) (v := ((1/2 : ℝ) : ℂ))
    (by rw [Complex.ofReal_re]; norm_num) (by rw [Complex.ofReal_re]; norm_num)
  have h2 := h.norm
  refine h2.congr ?_
  intro u hu
  rw [uIoc_of_le zero_le_one] at hu
  have hnn : 0 ≤ pw_b u := by
    unfold pw_b
    exact mul_nonneg (Real.rpow_nonneg hu.1.le _) (Real.rpow_nonneg (by linarith [hu.2]) _)
  simp only
  rw [pw_cast hu.1.le hu.2, Complex.norm_real, Real.norm_of_nonneg hnn]

lemma pw_beta : (∫ u in (0:ℝ)..1, pw_b u) =
    8 * Real.sqrt Real.pi * pw_R (5/8) := by
  have h := Complex.Gamma_mul_Gamma_eq_betaIntegral (s := ((1/8 : ℝ) : ℂ)) (t := ((1/2 : ℝ) : ℂ))
    (by rw [Complex.ofReal_re]; norm_num) (by rw [Complex.ofReal_re]; norm_num)
  have e : Complex.betaIntegral ((1/8 : ℝ) : ℂ) ((1/2 : ℝ) : ℂ) =
      ((∫ u in (0:ℝ)..1, pw_b u : ℝ) : ℂ) := by
    rw [Complex.betaIntegral, ← intervalIntegral.integral_ofReal]
    apply intervalIntegral.integral_congr
    intro u hu
    rw [uIcc_of_le zero_le_one] at hu
    exact pw_cast hu.1 hu.2
  rw [e, ← Complex.ofReal_add, Complex.Gamma_ofReal, Complex.Gamma_ofReal, Complex.Gamma_ofReal,
    ← Complex.ofReal_mul, ← Complex.ofReal_mul, Complex.ofReal_inj,
    Real.Gamma_one_half_eq, show (1/8 : ℝ) + 1/2 = 5/8 by norm_num] at h
  have h9 : Real.Gamma (9/8) = 1/8 * Real.Gamma (1/8) := by
    rw [show (9/8 : ℝ) = 1/8 + 1 by norm_num]
    exact Real.Gamma_add_one (by norm_num)
  have h5 := (Real.Gamma_pos_of_pos (show (0:ℝ) < 5/8 by norm_num)).ne'
  unfold pw_R
  rw [show (5/8 : ℝ) + 1/2 = 9/8 by norm_num, h9]
  field_simp
  linear_combination -h

/-- Primitive used for the integration by parts. -/
def pw_G (u : ℝ) : ℝ := -(8/7) * u^(-(7/8):ℝ) * ((1-u)^((1/2):ℝ) - 1)

/-- The divergent part of the transformed integrand. -/
def pw_c (u : ℝ) : ℝ := u^(-(15/8):ℝ) * ((1-u)^((1/2):ℝ) - 1)

lemma pw_sqrt_bound {u : ℝ} (h0 : 0 ≤ u) (h1 : u ≤ 1) : |(1-u)^((1/2):ℝ) - 1| ≤ u := by
  rw [← Real.sqrt_eq_rpow]
  have a : Real.sqrt (1-u) ≤ 1 := by
    rw [Real.sqrt_le_one]; linarith
  have b : 1 - u ≤ Real.sqrt (1-u) := by
    have s := Real.sq_sqrt (show 0 ≤ 1-u by linarith)
    nlinarith [Real.sqrt_nonneg (1-u)]
  rw [abs_le]
  constructor <;> linarith

lemma pw_pow_bound {u : ℝ} (h0 : 0 < u) (h1 : u ≤ 1) (p : ℝ) :
    |u^p * ((1-u)^((1/2):ℝ) - 1)| ≤ u^(p+1) := by
  rw [abs_mul, abs_of_nonneg (Real.rpow_nonneg h0.le _), Real.rpow_add h0, Real.rpow_one]
  exact mul_le_mul_of_nonneg_left (pw_sqrt_bound h0.le h1) (Real.rpow_nonneg h0.le _)

lemma pw_c_int : IntervalIntegrable pw_c volume 0 1 := by
  have g : IntervalIntegrable (fun u : ℝ => u^(-(7/8):ℝ)) volume 0 1 :=
    intervalIntegral.intervalIntegrable_rpow' (by norm_num)
  refine g.mono_fun' ?_ ?_
  · apply Measurable.aestronglyMeasurable
    unfold pw_c
    fun_prop
  · rw [uIoc_of_le zero_le_one]
    refine (ae_restrict_iff' measurableSet_Ioc).2 (Eventually.of_forall ?_)
    intro u hu
    have := pw_pow_bound hu.1 hu.2 (-(15/8))
    rw [show (-(15/8) : ℝ) + 1 = -(7/8) by norm_num] at this
    exact this

lemma pw_G_cont : ContinuousOn pw_G (Icc 0 1) := by
  intro u hu
  rcases eq_or_lt_of_le hu.1 with h | h
  · subst h
    have z : pw_G 0 = 0 := by
      unfold pw_G
      rw [Real.zero_rpow (by norm_num : (-(7/8):ℝ) ≠ 0)]
      ring
    unfold ContinuousWithinAt
    rw [z]
    have t : Tendsto (fun x : ℝ => 8/7 * x^((1/8):ℝ)) (𝓝[Icc 0 1] 0) (𝓝 0) := by
      have c : Continuous (fun x : ℝ => 8/7 * x^((1/8):ℝ)) :=
        continuous_const.mul (Real.continuous_rpow_const (by norm_num))
      have := (c.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Icc (0:ℝ) 1))
      rwa [Real.zero_rpow (by norm_num : ((1/8):ℝ) ≠ 0), mul_zero] at this
    refine squeeze_zero_norm' ?_ t
    refine eventually_nhdsWithin_of_forall ?_
    intro x hx
    rcases eq_or_lt_of_le hx.1 with h0 | h0
    · subst h0
      rw [z, norm_zero]
      exact mul_nonneg (by norm_num) (Real.rpow_nonneg le_rfl _)
    · have := pw_pow_bound h0 hx.2 (-(7/8))
      rw [show (-(7/8) : ℝ) + 1 = 1/8 by norm_num] at this
      unfold pw_G
      rw [Real.norm_eq_abs, mul_assoc, abs_mul, abs_neg, abs_of_pos (by norm_num : (0:ℝ) < 8/7)]
      exact mul_le_mul_of_nonneg_left this (by norm_num)
  · apply ContinuousAt.continuousWithinAt
    unfold pw_G
    exact (continuousAt_const.mul (Real.continuousAt_rpow_const _ _ (Or.inl h.ne'))).mul
      (((continuousAt_const.sub continuousAt_id).rpow_const (Or.inr (by norm_num))).sub
        continuousAt_const)

lemma pw_G_deriv {u : ℝ} (h0 : 0 < u) (h1 : u < 1) :
    HasDerivAt pw_G (pw_c u + 4/7 * pw_b u) u := by
  have a : HasDerivAt (fun x : ℝ => x^(-(7/8):ℝ)) (-(7/8) * u^(-(7/8) - 1 : ℝ)) u :=
    Real.hasDerivAt_rpow_const (Or.inl h0.ne')
  have b : HasDerivAt (fun x : ℝ => (1-x)^((1/2):ℝ)) ((-1) * (1/2) * (1-u)^((1/2) - 1 : ℝ)) u :=
    ((hasDerivAt_id u).const_sub 1).rpow_const (Or.inl (by simp only [id]; linarith))
  have c := (a.const_mul (-(8/7))).mul (b.sub_const 1)
  refine c.congr_deriv ?_
  unfold pw_c pw_b
  rw [show (-(7/8) - 1 : ℝ) = -(15/8) by norm_num, show ((1/2) - 1 : ℝ) = -(1/2) by norm_num]
  ring

lemma pw_c_val : (∫ u in (0:ℝ)..1, pw_c u) = 8/7 - 4/7 * ∫ u in (0:ℝ)..1, pw_b u := by
  have hi : IntervalIntegrable (fun u => pw_c u + 4/7 * pw_b u) volume 0 1 :=
    pw_c_int.add (pw_b_int.const_mul _)
  have F := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le zero_le_one pw_G_cont
    (fun u hu => pw_G_deriv hu.1 hu.2) hi
  have G1 : pw_G 1 = 8/7 := by
    unfold pw_G
    rw [sub_self, Real.zero_rpow (by norm_num : ((1/2):ℝ) ≠ 0), Real.one_rpow]
    norm_num
  have G0 : pw_G 0 = 0 := by
    unfold pw_G
    rw [Real.zero_rpow (by norm_num : (-(7/8):ℝ) ≠ 0)]
    ring
  rw [intervalIntegral.integral_add pw_c_int (pw_b_int.const_mul _),
    intervalIntegral.integral_const_mul, G1, G0] at F
  linarith

lemma pw_subst_point {u : ℝ} (h0 : 0 < u) (h1 : u < 1) :
    |(-(u^2)⁻¹)| * ((2*(u⁻¹-1)^(-(1/2):ℝ) + 4*(u⁻¹-1)^((1/2):ℝ) - 4*(u⁻¹)^((1/2):ℝ))
      * (u⁻¹)^(-(5/8):ℝ)) = 2 * pw_b u + 4 * pw_c u := by
  have h1' : 0 < 1 - u := by linarith
  have e : u⁻¹ - 1 = (1-u) * u⁻¹ := by field_simp
  have iv : ∀ p : ℝ, (u⁻¹)^p = u^(-p) := fun p => by
    rw [Real.inv_rpow h0.le, Real.rpow_neg h0.le]
  have sq : |(-(u^2)⁻¹)| = u^(-2:ℝ) := by
    rw [abs_neg, abs_of_pos (by positivity), Real.rpow_neg h0.le, Real.rpow_two]
  unfold pw_b pw_c
  rw [e, Real.mul_rpow h1'.le (inv_nonneg.2 h0.le), Real.mul_rpow h1'.le (inv_nonneg.2 h0.le),
    iv, iv, iv, sq, neg_neg]
  have k1 : u^(-2:ℝ) * u^((1/2):ℝ) * u^((5/8):ℝ) = u^(-(7/8):ℝ) := by
    rw [← Real.rpow_add h0, ← Real.rpow_add h0]
    norm_num
  have k2 : u^(-2:ℝ) * u^(-(1/2):ℝ) * u^((5/8):ℝ) = u^(-(15/8):ℝ) := by
    rw [← Real.rpow_add h0, ← Real.rpow_add h0]
    norm_num
  rw [show (-(-(5/8)) : ℝ) = 5/8 by norm_num]
  linear_combination (2 * (1-u)^(-(1/2):ℝ)) * k1 + (4 * (1-u)^((1/2):ℝ) - 4) * k2

lemma pw_I : (∫ r in Ioi (1:ℝ), (2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ) - 4*r^((1/2):ℝ))
      * r^(-(5/8):ℝ)) = 32/7 - 2/7 * ∫ u in (0:ℝ)..1, pw_b u := by
  have im : (fun x : ℝ => x⁻¹) '' Ioo 0 1 = Ioi 1 := by
    ext r
    constructor
    · rintro ⟨u, hu, rfl⟩
      exact (one_lt_inv₀ hu.1).2 hu.2
    · intro hr
      have hr1 : (1:ℝ) < r := hr
      exact ⟨r⁻¹, ⟨inv_pos.2 (by linarith), inv_lt_one_of_one_lt₀ hr1⟩, inv_inv r⟩
  rw [← im, integral_image_eq_integral_abs_deriv_smul measurableSet_Ioo
    (f' := fun x => -(x^2)⁻¹)
    (fun x hx => (hasDerivAt_inv hx.1.ne').hasDerivWithinAt) inv_injective.injOn]
  rw [setIntegral_congr_fun (g := fun u => 2 * pw_b u + 4 * pw_c u) measurableSet_Ioo
    (fun u hu => by simp only [smul_eq_mul]; exact pw_subst_point hu.1 hu.2),
    ← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le zero_le_one,
    intervalIntegral.integral_add (pw_b_int.const_mul _) (pw_c_int.const_mul _),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, pw_c_val]
  ring

lemma pw_low : (∫ r in Ioo (0:ℝ) 1, r^((1/2):ℝ) * (33/64 * r^(-(5/8):ℝ))) = 33/56 := by
  rw [setIntegral_congr_fun (g := fun r : ℝ => 33/64 * r^(-(1/8):ℝ)) measurableSet_Ioo
    (fun r hr => by
      simp only
      rw [mul_left_comm, ← Real.rpow_add hr.1]
      norm_num),
    ← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le zero_le_one,
    intervalIntegral.integral_const_mul, integral_rpow (Or.inl (by norm_num))]
  rw [Real.one_rpow, Real.zero_rpow (by norm_num)]
  norm_num

theorem power_const {h : ℝ} (hh : 0 < h) (h1 : h < 1) :
    Cst * Reg h (fun r => r^((11/8):ℝ)) (11/8) ≤ -(386/1000) := by
  have d1 : ∀ r : ℝ, 0 < r → HasDerivAt (fun r => r^((11/8):ℝ)) (11/8 * r^((3/8):ℝ)) r := by
    intro r hr
    have := Real.hasDerivAt_rpow_const (x := r) (p := 11/8) (Or.inl hr.ne')
    rwa [show (11/8 : ℝ) - 1 = 3/8 by norm_num] at this
  have d2 : ∀ r : ℝ, 0 < r → HasDerivAt (fun r : ℝ => 11/8 * r^((3/8):ℝ))
      (33/64 * r^(-(5/8):ℝ)) r := by
    intro r hr
    have := (Real.hasDerivAt_rpow_const (x := r) (p := 3/8) (Or.inl hr.ne')).const_mul (11/8 : ℝ)
    refine this.congr_deriv ?_
    rw [show (3/8 : ℝ) - 1 = -(5/8) by norm_num]
    ring
  have c2 : ContinuousOn (fun r : ℝ => 33/64 * r^(-(5/8):ℝ)) (Ioi 0) := by
    intro r hr
    exact (continuousAt_const.mul
      (Real.continuousAt_rpow_const _ _ (Or.inl (ne_of_gt hr)))).continuousWithinAt
  have mono : ∀ r : ℝ, 0 < r → ∀ p q s : ℝ, q ≤ p → p ≤ s → r^p ≤ r^q + r^s := by
    intro r hr p q s hq hs
    rcases le_total r 1 with c | c
    · have := Real.rpow_le_rpow_of_exponent_ge hr c hq
      linarith [Real.rpow_nonneg hr.le s]
    · have := Real.rpow_le_rpow_of_exponent_le c hs
      linarith [Real.rpow_nonneg hr.le q]
  have b0 : ∀ r : ℝ, 0 < r → |r^((11/8):ℝ)| ≤ 2 * (r + r^((3/2):ℝ)) := by
    intro r hr
    have := mono r hr (11/8) 1 (3/2) (by norm_num) (by norm_num)
    rw [Real.rpow_one] at this
    rw [abs_of_nonneg (Real.rpow_nonneg hr.le _)]
    linarith [Real.rpow_nonneg hr.le (3/2)]
  have b1 : ∀ r : ℝ, 0 < r → |11/8 * r^((3/8):ℝ)| ≤ 2 * (1 + r^((1/2):ℝ)) := by
    intro r hr
    have := mono r hr (3/8) 0 (1/2) (by norm_num) (by norm_num)
    rw [Real.rpow_zero] at this
    have n := Real.rpow_nonneg hr.le (3/8)
    rw [abs_of_nonneg (by positivity)]
    linarith
  have b2 : ∀ r : ℝ, 0 < r → |33/64 * r^(-(5/8):ℝ)| ≤ 2 * r^(-(5/8):ℝ) := by
    intro r hr
    have n := Real.rpow_nonneg hr.le (-(5/8))
    rw [abs_of_nonneg (by positivity)]
    linarith
  have E := reg_eq (K := 2) hh h1 d1 d2 c2 b0 b1 b2
  simp only [Real.one_rpow, mul_one] at E
  rw [E, pw_low]
  have e : (∫ r in Ioi (1:ℝ), (2*(r-1)^(-(1/2):ℝ) + 4*(r-1)^((1/2):ℝ) - 4*r^((1/2):ℝ))
      * (33/64 * r^(-(5/8):ℝ))) = 33/64 * (32/7 - 2/7 * ∫ u in (0:ℝ)..1, pw_b u) := by
    rw [← pw_I, ← integral_const_mul]
    congr 1
    funext r
    ring
  rw [e, pw_beta]
  have hs : 0 < Real.sqrt Real.pi := Real.sqrt_pos.2 Real.pi_pos
  have key : Cst * (33/64 * (32/7 - 2/7 * (8 * Real.sqrt Real.pi * pw_R (5/8))) - 4 * (33/56))
      = -(33/56) * pw_R (5/8) := by
    unfold Cst
    field_simp
    ring
  rw [key]
  linarith [pw_ratio]

end
end Smol
end ModulePowerConst

section ModuleEnergy
open MeasureTheory Set Filter
open scoped Topology
namespace Smol
noncomputable section

lemma en_ker_nonneg {r : ℝ} (hr : 1 < r) : 0 ≤ ker r := by
  have h0 : 0 < r := by linarith
  have h1 : 0 < r - 1 := by linarith
  have h2 : 0 < r^(-(3/2):ℝ) := Real.rpow_pos_of_pos h0 _
  unfold ker
  by_cases h : r ≤ 5/2
  · have : 0 ≤ (r-1)^(-(5/2):ℝ) * (5/2 - r) :=
      mul_nonneg (Real.rpow_nonneg h1.le _) (by linarith)
    linarith
  · have hb : 1 + (5/2 : ℝ) * (-(1/r)) ≤ (1 + -(1/r))^(5/2 : ℝ) := by
      apply one_add_mul_self_le_rpow_one_add
      · have : 1/r ≤ 1 := by rw [div_le_one h0]; linarith
        linarith
      · norm_num
    have e1 : 1 + -(1/r) = (r-1)/r := by field_simp; ring
    rw [e1, Real.div_rpow h1.le h0.le] at hb
    have hrp : 0 < r^(5/2 : ℝ) := Real.rpow_pos_of_pos h0 _
    have h1p : 0 < (r-1)^(5/2 : ℝ) := Real.rpow_pos_of_pos h1 _
    have e2 : r^(5/2 : ℝ) = r^(3/2 : ℝ) * r := by
      rw [show (5/2:ℝ) = 3/2 + 1 by norm_num, Real.rpow_add h0, Real.rpow_one]
    have h32 : 0 < r^(3/2 : ℝ) := Real.rpow_pos_of_pos h0 _
    rw [le_div_iff₀ hrp] at hb
    have e3 : (1 + (5/2 : ℝ) * (-(1/r))) * r^(5/2 : ℝ) = r^(3/2 : ℝ) * (r - 5/2) := by
      rw [e2]; field_simp; ring
    rw [e3] at hb
    rw [Real.rpow_neg h1.le, Real.rpow_neg h0.le]
    have : (r - 5/2) / (r-1)^(5/2 : ℝ) ≤ (r^(3/2 : ℝ))⁻¹ := by
      rw [div_le_iff₀ h1p, inv_mul_eq_div, le_div_iff₀ h32]
      linarith
    have e4 : ((r-1)^(5/2 : ℝ))⁻¹ * (5/2 - r) = -((r - 5/2) / (r-1)^(5/2 : ℝ)) := by
      field_simp; ring
    rw [e4]; linarith

lemma en_ker_le_far {r : ℝ} (hr : 5/2 ≤ r) : ker r ≤ 5/2 * r^(-(5/2):ℝ) := by
  have h0 : 0 < r := by linarith
  have h1 : 0 < r - 1 := by linarith
  have hm : r^(-(5/2):ℝ) ≤ (r-1)^(-(5/2):ℝ) :=
    Real.rpow_le_rpow_of_nonpos h1 (by linarith) (by norm_num)
  have e1 : r^(-(3/2):ℝ) = r^(-(5/2):ℝ) * r := by
    rw [show (-(3/2):ℝ) = -(5/2) + 1 by norm_num, Real.rpow_add h0, Real.rpow_one]
  have h2 := mul_le_mul_of_nonneg_right hm (show 0 ≤ r - 5/2 by linarith)
  unfold ker
  rw [e1]
  linear_combination h2

lemma en_ker_continuousOn : ContinuousOn ker (Ioi 1) := by
  unfold ker
  apply ContinuousOn.add
  · apply ContinuousOn.mul
    · apply ContinuousOn.rpow_const (by fun_prop)
      intro x hx; left; have : 1 < x := hx; exact ne_of_gt (by linarith)
    · fun_prop
  · apply ContinuousOn.rpow_const (by fun_prop)
    intro x hx; left; have : 1 < x := hx; exact ne_of_gt (by linarith)

lemma en_ker_pow_integrable {h : ℝ} (hh : 0 < h) (h1 : h < 1) :
    IntegrableOn (fun r => ker r * r^((11/8):ℝ)) (Ioi (1+h)) := by
  have hc : ContinuousOn (fun r => ker r * r^((11/8):ℝ)) (Ioi 1) :=
    en_ker_continuousOn.mul (ContinuousOn.rpow_const (by fun_prop) (fun x _ => Or.inr (by norm_num)))
  have hA : IntegrableOn (fun r => ker r * r^((11/8):ℝ)) (Ioc (1+h) 3) := by
    have : IntegrableOn (fun r => ker r * r^((11/8):ℝ)) (Icc (1+h) 3) := by
      apply ContinuousOn.integrableOn_Icc
      apply hc.mono
      intro x hx
      show 1 < x
      linarith [hx.1]
    exact this.mono_set Ioc_subset_Icc_self
  have hB : IntegrableOn (fun r => ker r * r^((11/8):ℝ)) (Ioi 3) := by
    have hg : IntegrableOn (fun r : ℝ => 5/2 * r^(-(9/8):ℝ)) (Ioi 3) :=
      (integrableOn_Ioi_rpow_of_lt (by norm_num) (by norm_num)).const_mul _
    refine Integrable.mono' hg ?_ ?_
    · exact (hc.mono (Ioi_subset_Ioi (by norm_num))).aestronglyMeasurable measurableSet_Ioi
    · refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall ?_)
      intro r hr
      have hr3 : 3 < r := hr
      have h0 : 0 < r := by linarith
      have hk0 : 0 ≤ ker r := en_ker_nonneg (by linarith)
      have hk := en_ker_le_far (r := r) (by linarith)
      have hp : 0 ≤ r^((11/8):ℝ) := Real.rpow_nonneg h0.le _
      rw [Real.norm_of_nonneg (mul_nonneg hk0 hp)]
      refine le_trans (mul_le_mul_of_nonneg_right hk hp) (le_of_eq ?_)
      rw [mul_assoc, ← Real.rpow_add h0]
      norm_num
  have := hA.union hB
  rwa [Ioc_union_Ioi_eq_Ioi (by linarith : 1+h ≤ 3)] at this

lemma en_M_integrable :
    IntegrableOn (fun s : ℝ => s^(-(15/4):ℝ) * min (s^2) 1 ^ 2) (Ioi 0) := by
  have hA : IntegrableOn (fun s : ℝ => s^(-(15/4):ℝ) * min (s^2) 1 ^ 2) (Ioc 0 1) := by
    have hg : IntegrableOn (fun s : ℝ => s^((1/4):ℝ)) (Ioc 0 1) :=
      (intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).1
        (intervalIntegral.intervalIntegrable_rpow' (by norm_num))
    refine IntegrableOn.congr_fun hg ?_ measurableSet_Ioc
    intro s hs
    have h0 : 0 < s := hs.1
    have : s^2 ≤ 1 := by nlinarith [hs.2]
    dsimp only
    rw [min_eq_left this, ← pow_mul]
    have e4 : s^(2*2) = s^((4:ℕ):ℝ) := (Real.rpow_natCast s 4).symm
    rw [e4, ← Real.rpow_add h0]
    norm_num
  have hB : IntegrableOn (fun s : ℝ => s^(-(15/4):ℝ) * min (s^2) 1 ^ 2) (Ioi 1) := by
    have hg : IntegrableOn (fun s : ℝ => s^(-(15/4):ℝ)) (Ioi 1) :=
      integrableOn_Ioi_rpow_of_lt (by norm_num) (by norm_num)
    refine IntegrableOn.congr_fun hg ?_ measurableSet_Ioi
    intro s hs
    have h1 : 1 < s := hs
    have : 1 ≤ s^2 := by nlinarith
    dsimp only
    rw [min_eq_right this, one_pow, mul_one]
  have := hA.union hB
  rwa [Ioc_union_Ioi_eq_Ioi zero_le_one] at this

/-- Taylor bound on the interval [1,2]. -/
lemma en_taylor {g g' g'' : ℝ → ℝ} {B : ℝ}
    (d1 : ∀ x ∈ Icc (1:ℝ) 2, HasDerivAt g (g' x) x) (d2 : ∀ x ∈ Icc (1:ℝ) 2, HasDerivAt g' (g'' x) x)
    (hb : ∀ x ∈ Icc (1:ℝ) 2, |g'' x| ≤ B) {r : ℝ} (hr1 : 1 ≤ r) (hr2 : r ≤ 2) :
    |g r - g 1 - (r-1) * g' 1| ≤ B * (r-1)^2 := by
  have hB : 0 ≤ B := le_trans (abs_nonneg _) (hb 1 ⟨le_rfl, by norm_num⟩)
  have hsub : Icc 1 r ⊆ Icc (1:ℝ) 2 := Icc_subset_Icc le_rfl hr2
  have h1 : ∀ x ∈ Icc 1 r, |g' x - g' 1| ≤ B * (r-1) := by
    intro x hx
    have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (f := g') (f' := g'') (s := Icc 1 r) (C := B)
      (fun y hy => (d2 y (hsub hy)).hasDerivWithinAt) (fun y hy => by
        rw [Real.norm_eq_abs]; exact hb y (hsub hy)) (convex_Icc _ _) (left_mem_Icc.2 hr1) hx
    rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (by linarith [hx.1] : 0 ≤ x - 1)] at this
    exact le_trans this (mul_le_mul_of_nonneg_left (by linarith [hx.2]) hB)
  have := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (f := fun x => g x - x * g' 1)
    (f' := fun x => g' x - g' 1) (s := Icc 1 r) (C := B * (r-1))
    (fun y hy => by
      have := (d1 y (hsub hy)).sub ((hasDerivAt_id y).mul_const (g' 1))
      rw [one_mul] at this
      exact this.hasDerivWithinAt)
    (fun y hy => by rw [Real.norm_eq_abs]; exact h1 y hy) (convex_Icc _ _)
    (left_mem_Icc.2 hr1) (right_mem_Icc.2 hr1)
  rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (by linarith : 0 ≤ r - 1)] at this
  have e1 : g r - g 1 - (r-1) * g' 1 = g r - r * g' 1 - (g 1 - 1 * g' 1) := by ring
  rw [e1]
  refine le_trans this (le_of_eq ?_)
  ring

/-- Bound for the singular piece, given the Taylor bound. -/
lemma en_near {h B : ℝ} {D : ℝ → ℝ} (hh : 0 < h) (h1 : h < 1)
    (hD : ∀ r ∈ Ioo 1 (1+h), |D r| ≤ B * (r-1)^2) :
    |∫ r in Ioo (1:ℝ) (1+h), ker r * D r| ≤ 5 * B * h^((1/2):ℝ) := by
  have hi : IntervalIntegrable (fun r : ℝ => (r-1)^(-(1/2):ℝ)) volume 1 (1+h) := by
    have := (intervalIntegral.intervalIntegrable_rpow' (a := 0) (b := h) (r := -(1/2)) (by norm_num)).comp_sub_right 1
    rwa [zero_add, add_comm h 1] at this
  have hv : ∫ r in Ioo (1:ℝ) (1+h), (r-1)^(-(1/2):ℝ) = 2 * h^((1/2):ℝ) := by
    rw [← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le (by linarith),
      intervalIntegral.integral_comp_sub_right (fun x : ℝ => x^(-(1/2):ℝ)) 1, sub_self,
      add_sub_cancel_left, integral_rpow (Or.inl (by norm_num))]
    rw [show (-(1/2):ℝ) + 1 = 1/2 by norm_num, Real.zero_rpow (by norm_num)]
    ring
  have hg : IntegrableOn (fun r : ℝ => 5/2 * B * (r-1)^(-(1/2):ℝ)) (Ioo 1 (1+h)) :=
    (((intervalIntegrable_iff_integrableOn_Ioc_of_le (by linarith)).1 hi).mono_set
      Ioo_subset_Ioc_self).const_mul _
  have hle : ‖∫ r in Ioo (1:ℝ) (1+h), ker r * D r‖ ≤
      ∫ r in Ioo (1:ℝ) (1+h), 5/2 * B * (r-1)^(-(1/2):ℝ) := by
    refine norm_integral_le_of_norm_le hg ?_
    refine (ae_restrict_iff' measurableSet_Ioo).2 (Eventually.of_forall ?_)
    intro r hr
    have ht : 0 < r - 1 := by linarith [hr.1]
    have hk0 : 0 ≤ ker r := en_ker_nonneg hr.1
    have hk : ker r ≤ 5/2 * (r-1)^(-(5/2):ℝ) := by
      have hp1 : 1 ≤ (r-1)^(-(5/2):ℝ) :=
        Real.one_le_rpow_of_pos_of_le_one_of_nonpos ht (by linarith [hr.2]) (by norm_num)
      have hp2 : r^(-(3/2):ℝ) ≤ 1 :=
        Real.rpow_le_one_of_one_le_of_nonpos hr.1.le (by norm_num)
      have hp3 := mul_le_mul_of_nonneg_left (show 5/2 - r ≤ 3/2 by linarith [hr.1])
        (show 0 ≤ (r-1)^(-(5/2):ℝ) by linarith)
      unfold ker
      linarith
    rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg hk0]
    refine le_trans (mul_le_mul hk (hD r hr) (abs_nonneg _)
      (mul_nonneg (by norm_num) (Real.rpow_nonneg ht.le _))) (le_of_eq ?_)
    have e2 : (r-1)^2 = (r-1)^((2:ℕ):ℝ) := (Real.rpow_natCast _ 2).symm
    have e3 : (r-1)^(-(1/2):ℝ) = (r-1)^(-(5/2):ℝ) * (r-1)^((2:ℕ):ℝ) := by
      rw [← Real.rpow_add ht]; norm_num
    rw [e2, e3]; ring
  rw [integral_const_mul, hv, Real.norm_eq_abs] at hle
  refine le_trans hle (le_of_eq ?_)
  ring

lemma en_near_pow {h : ℝ} (hh : 0 < h) (h1 : h < 1) :
    |∫ r in Ioo (1:ℝ) (1+h), ker r * (r^((11/8):ℝ) - (1:ℝ)^((11/8):ℝ) - (r-1) * (11/8))|
      ≤ 5 * h^((1/2):ℝ) := by
  have H := en_near (h := h) (B := 1)
    (D := fun r => r^((11/8):ℝ) - (1:ℝ)^((11/8):ℝ) - (r-1) * (11/8)) hh h1 ?_
  · rwa [mul_one] at H
  intro r hr
  have d1 : ∀ x ∈ Icc (1:ℝ) 2, HasDerivAt (fun x => x^((11/8):ℝ)) (11/8 * x^((3/8):ℝ)) x := by
    intro x hx
    have := Real.hasDerivAt_rpow_const (x := x) (p := 11/8) (Or.inr (by norm_num))
    rwa [show (11/8:ℝ) - 1 = 3/8 by norm_num] at this
  have d2 : ∀ x ∈ Icc (1:ℝ) 2,
      HasDerivAt (fun x : ℝ => 11/8 * x^((3/8):ℝ)) (11/8 * (3/8 * x^(-(5/8):ℝ))) x := by
    intro x hx
    have := Real.hasDerivAt_rpow_const (x := x) (p := 3/8) (Or.inl (by linarith [hx.1]))
    rw [show (3/8:ℝ) - 1 = -(5/8) by norm_num] at this
    exact this.const_mul _
  have H2 := en_taylor (B := 1) d1 d2 (fun x hx => by
    have a : x^(-(5/8):ℝ) ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos hx.1 (by norm_num)
    have b : 0 ≤ x^(-(5/8):ℝ) := Real.rpow_nonneg (by linarith [hx.1]) _
    rw [abs_of_nonneg (by positivity)]
    linarith) hr.1.le (by linarith [hr.2])
  simp only [Real.one_rpow, mul_one] at H2
  simpa only [Real.one_rpow] using H2

section

lemma en_K_nonneg {e : ℝ → ℝ} {K : ℝ} (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1) : 0 ≤ K := by
  have := le_trans (abs_nonneg _) (b0 1 one_pos)
  simpa using this

lemma en_cont {e e' : ℝ → ℝ} (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) : ContinuousOn e (Ioi 0) :=
  fun s hs => (d1 s hs).continuousAt.continuousWithinAt

/-- Pointwise domination by the integrable majorant. -/
lemma en_dom {f : ℝ → ℝ} {C : ℝ} (hf : ContinuousOn f (Ioi 0))
    (hb : ∀ s, 0 < s → |f s| ≤ C * (s^(-(15/4):ℝ) * min (s^2) 1 ^ 2)) : IntegrableOn f (Ioi 0) := by
  refine Integrable.mono' (en_M_integrable.const_mul C) (hf.aestronglyMeasurable measurableSet_Ioi) ?_
  refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall (fun s hs => ?_))
  rw [Real.norm_eq_abs]
  exact hb s hs

lemma en_W_cont : ContinuousOn (fun s : ℝ => s^(-(15/4):ℝ)) (Ioi 0) :=
  ContinuousOn.rpow_const continuousOn_id (fun _ hx => Or.inl (ne_of_gt hx))

lemma en_pair_bound {e : ℝ → ℝ} {K : ℝ} (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1) {f : ℝ → ℝ} {C s : ℝ} (hs : 0 < s) (hf : |f s| ≤ C * min (s^2) 1) (hC : 0 ≤ C) :
    |s^(-(15/4):ℝ) * e s * f s| ≤ (K * C) * (s^(-(15/4):ℝ) * min (s^2) 1 ^ 2) := by
  have hW : 0 ≤ s^(-(15/4):ℝ) := Real.rpow_nonneg hs.le _
  have hm : 0 ≤ min (s^2) 1 := le_min (sq_nonneg _) zero_le_one
  have hK := en_K_nonneg b0
  rw [abs_mul, abs_mul, abs_of_nonneg hW]
  refine le_trans (mul_le_mul (mul_le_mul_of_nonneg_left (b0 s hs) hW) hf (abs_nonneg _)
    (mul_nonneg hW (mul_nonneg hK hm))) (le_of_eq ?_)
  ring

lemma en_J_integrable {e e' : ℝ → ℝ} {K : ℝ} (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1) : IntegrableOn (fun s => s^(-(15/4):ℝ) * e s^2) (Ioi 0) := by
  refine en_dom (C := K * K) (en_W_cont.mul ((en_cont d1).pow 2)) (fun s hs => ?_)
  have := en_pair_bound b0 (f := e) hs (b0 s hs) (en_K_nonneg b0)
  rwa [sq, ← mul_assoc]

lemma en_scale {e e' : ℝ → ℝ} {K : ℝ} (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1) {r : ℝ} (hr : 0 < r) :
    IntegrableOn (fun s => s^(-(15/4):ℝ) * e (r*s)^2) (Ioi 0) ∧
    (∫ s in Ioi 0, s^(-(15/4):ℝ) * e (r*s)^2)
      = r^((11/4):ℝ) * ∫ s in Ioi 0, s^(-(15/4):ℝ) * e s^2 := by
  have key : ∀ s ∈ Ioi (0:ℝ), s^(-(15/4):ℝ) * e (r*s)^2
      = r^((15/4):ℝ) * ((r*s)^(-(15/4):ℝ) * e (r*s)^2) := by
    intro s hs
    have hs' : 0 < s := hs
    have : r^((15/4):ℝ) * r^(-(15/4):ℝ) = 1 := by
      rw [← Real.rpow_add hr]; norm_num
    rw [Real.mul_rpow hr.le hs'.le]
    linear_combination (-(s^(-(15/4):ℝ) * e (r*s)^2)) * this
  have hI : IntegrableOn (fun s => (r*s)^(-(15/4):ℝ) * e (r*s)^2) (Ioi 0) := by
    have := (integrableOn_Ioi_comp_mul_left_iff (fun s => s^(-(15/4):ℝ) * e s^2) 0 hr).2
      (by rw [mul_zero]; exact en_J_integrable d1 b0)
    exact this
  refine ⟨IntegrableOn.congr_fun (hI.const_mul (r^((15/4):ℝ))) (fun s hs => (key s hs).symm)
    measurableSet_Ioi, ?_⟩
  rw [setIntegral_congr_fun measurableSet_Ioi key, integral_const_mul,
    integral_comp_mul_left_Ioi (fun s => s^(-(15/4):ℝ) * e s^2) 0 hr, mul_zero, smul_eq_mul,
    ← mul_assoc]
  congr 1
  rw [← Real.rpow_neg_one r, ← Real.rpow_add hr]
  norm_num

/-- Fixed r: Cauchy-Schwarz in the form 2ab <= l a^2 + b^2 / l. -/
lemma en_shift {e e' : ℝ → ℝ} {K : ℝ} (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1) {r : ℝ} (hr : 0 < r) :
    IntegrableOn (fun s => s^(-(15/4):ℝ) * e s * e (r*s)) (Ioi 0) ∧
    (∫ s in Ioi 0, |s^(-(15/4):ℝ) * e s * e (r*s)|)
      ≤ r^((11/8):ℝ) * ∫ s in Ioi 0, s^(-(15/4):ℝ) * e s^2 := by
  obtain ⟨hi, hv⟩ := en_scale d1 b0 hr
  have hJ := en_J_integrable d1 b0
  set l := r^((11/8):ℝ) with hl
  have hl0 : 0 < l := Real.rpow_pos_of_pos hr _
  have hg : IntegrableOn (fun s => l/2 * (s^(-(15/4):ℝ) * e s^2)
      + l⁻¹/2 * (s^(-(15/4):ℝ) * e (r*s)^2)) (Ioi 0) :=
    (hJ.const_mul _).add (hi.const_mul _)
  have hpt : ∀ s ∈ Ioi (0:ℝ), |s^(-(15/4):ℝ) * e s * e (r*s)| ≤
      l/2 * (s^(-(15/4):ℝ) * e s^2) + l⁻¹/2 * (s^(-(15/4):ℝ) * e (r*s)^2) := by
    intro s hs
    have hW : 0 ≤ s^(-(15/4):ℝ) := Real.rpow_nonneg (le_of_lt hs) _
    have key : |e s * e (r*s)| ≤ l/2 * e s^2 + l⁻¹/2 * e (r*s)^2 := by
      have e1 : l/2 * e s^2 + l⁻¹/2 * e (r*s)^2 = ((l * |e s|)^2 + |e (r*s)|^2) / (2*l) := by
        rw [mul_pow, sq_abs, sq_abs]; field_simp
      rw [e1, le_div_iff₀ (by positivity), abs_mul]
      nlinarith [sq_nonneg (l * |e s| - |e (r*s)|)]
    rw [mul_assoc, abs_mul, abs_of_nonneg hW]
    refine le_trans (mul_le_mul_of_nonneg_left key hW) (le_of_eq ?_)
    ring
  have hf : IntegrableOn (fun s => s^(-(15/4):ℝ) * e s * e (r*s)) (Ioi 0) := by
    refine Integrable.mono' hg ?_ ?_
    · refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
      refine (en_W_cont.mul (en_cont d1)).mul ((en_cont d1).comp (by fun_prop) ?_)
      intro s hs; exact mul_pos hr hs
    · refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall (fun s hs => ?_))
      rw [Real.norm_eq_abs]; exact hpt s hs
  refine ⟨hf, ?_⟩
  refine le_trans (setIntegral_mono_on hf.abs hg measurableSet_Ioi hpt) (le_of_eq ?_)
  rw [integral_add (hJ.const_mul _) (hi.const_mul _), integral_const_mul, integral_const_mul, hv]
  have e2 : r^((11/4):ℝ) = l * l := by rw [hl, ← Real.rpow_add hr]; norm_num
  rw [e2]; field_simp; ring

/-- Parts 1 and 2: a positive kernel on a subset of (0, infinity). -/
lemma en_part {e e' : ℝ → ℝ} {K : ℝ} (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1) {A : Set ℝ} {k : ℝ → ℝ} (hA : MeasurableSet A) (hsub : A ⊆ Ioi 0)
    (hk : ContinuousOn k A) (hk0 : ∀ r ∈ A, 0 ≤ k r)
    (hki : IntegrableOn (fun r => k r * r^((11/8):ℝ)) A) :
    IntegrableOn (fun s => s^(-(15/4):ℝ) * e s * ∫ r in A, k r * e (r*s)) (Ioi 0) ∧
    (∫ s in Ioi 0, s^(-(15/4):ℝ) * e s * ∫ r in A, k r * e (r*s))
      ≤ (∫ s in Ioi 0, s^(-(15/4):ℝ) * e s^2) * ∫ r in A, k r * r^((11/8):ℝ) := by
  set J := ∫ s in Ioi 0, s^(-(15/4):ℝ) * e s^2 with hJdef
  set F : ℝ → ℝ → ℝ := fun s r => s^(-(15/4):ℝ) * e s * (k r * e (r*s)) with hF
  have hmeas : AEStronglyMeasurable (Function.uncurry F)
      ((volume.restrict (Ioi 0)).prod (volume.restrict A)) := by
    rw [Measure.prod_restrict]
    refine ContinuousOn.aestronglyMeasurable ?_ (measurableSet_Ioi.prod hA)
    have c1 : ContinuousOn (fun p : ℝ × ℝ => p.1^(-(15/4):ℝ) * e p.1) (Ioi 0 ×ˢ A) :=
      (en_W_cont.mul (en_cont d1)).comp continuousOn_fst (fun p hp => hp.1)
    have c2 : ContinuousOn (fun p : ℝ × ℝ => k p.2) (Ioi 0 ×ˢ A) :=
      hk.comp continuousOn_snd (fun p hp => hp.2)
    have c3 : ContinuousOn (fun p : ℝ × ℝ => e (p.2 * p.1)) (Ioi 0 ×ˢ A) :=
      (en_cont d1).comp (by fun_prop) (fun p hp => mem_Ioi.2 (mul_pos (hsub hp.2) hp.1))
    exact c1.mul (c2.mul c3)
  have eF : ∀ r, (fun s => F s r) = fun s => k r * (s^(-(15/4):ℝ) * e s * e (r*s)) := by
    intro r; funext s; simp only [hF]; ring
  have hsec : ∀ r ∈ A, (∫ s in Ioi 0, ‖F s r‖) ≤ J * (k r * r^((11/8):ℝ)) := by
    intro r hr
    have H := (en_shift d1 b0 (hsub hr)).2
    have : (fun s => ‖F s r‖) = fun s => k r * |s^(-(15/4):ℝ) * e s * e (r*s)| := by
      funext s
      rw [Real.norm_eq_abs, congrFun (eF r) s, abs_mul, abs_of_nonneg (hk0 r hr)]
    rw [this, integral_const_mul]
    refine le_trans (mul_le_mul_of_nonneg_left H (hk0 r hr)) (le_of_eq ?_)
    rw [← hJdef]; ring
  have hint : Integrable (Function.uncurry F)
      ((volume.restrict (Ioi 0)).prod (volume.restrict A)) := by
    rw [integrable_prod_iff' hmeas]
    constructor
    · refine (ae_restrict_iff' hA).2 (Eventually.of_forall (fun r hr => ?_))
      show Integrable (fun s => F s r) (volume.restrict (Ioi 0))
      rw [eF r]
      exact (en_shift d1 b0 (hsub hr)).1.const_mul _
    · refine Integrable.mono' (hki.const_mul J) hmeas.norm.prod_swap.integral_prod_right' ?_
      refine (ae_restrict_iff' hA).2 (Eventually.of_forall (fun r hr => ?_))
      rw [Real.norm_of_nonneg (integral_nonneg (fun _ => norm_nonneg _))]
      exact hsec r hr
  have e1 : (fun s => s^(-(15/4):ℝ) * e s * ∫ r in A, k r * e (r*s))
      = fun s => ∫ r in A, F s r := by
    funext s; rw [← integral_const_mul]
  rw [e1]
  refine ⟨hint.integral_prod_left, ?_⟩
  rw [integral_integral_swap hint, ← integral_const_mul]
  refine integral_mono_ae hint.integral_prod_right (hki.const_mul J) ?_
  refine (ae_restrict_iff' hA).2 (Eventually.of_forall (fun r hr => ?_))
  refine le_trans (le_trans (le_abs_self _) ?_) (hsec r hr)
  exact norm_integral_le_integral_norm (fun s => F s r)

lemma en_taylor_e {e e' e'' : ℝ → ℝ} {K : ℝ} (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) (d2 : ∀ s, 0 < s → HasDerivAt e' (e'' s) s) (b2 : ∀ s, 0 < s → |s^2 * e'' s| ≤ K * min (s^2) 1) {s r : ℝ} (hs : 0 < s) (hr1 : 1 ≤ r) (hr2 : r ≤ 2) (hK : 0 ≤ K) :
    |e (r*s) - e (1*s) - (r-1) * (s * e' s)| ≤ (K * min (s^2) 1) * (r-1)^2 := by
  have H := en_taylor (g := fun x => e (x*s)) (g' := fun x => e' (x*s) * s)
    (g'' := fun x => e'' (x*s) * s * s) (B := K * min (s^2) 1) ?_ ?_ ?_ hr1 hr2
  · simp only [one_mul] at H ⊢
    rwa [mul_comm (e' s) s] at H
  · intro x hx
    have h0 : 0 < x * s := mul_pos (by linarith [hx.1]) hs
    exact (d1 _ h0).comp x (by simpa using (hasDerivAt_id x).mul_const s)
  · intro x hx
    have h0 : 0 < x * s := mul_pos (by linarith [hx.1]) hs
    exact ((d2 _ h0).comp x (by simpa using (hasDerivAt_id x).mul_const s)).mul_const s
  · intro x hx
    have hx0 : 0 < x := by linarith [hx.1]
    have h0 : 0 < x * s := mul_pos hx0 hs
    have H := b2 _ h0
    have hx2 : 1 ≤ x^2 := by nlinarith [hx.1]
    have e1 : (x*s)^2 * e'' (x*s) = x^2 * (e'' (x*s) * s * s) := by ring
    rw [e1, abs_mul, abs_of_nonneg (sq_nonneg x)] at H
    have hm : min ((x*s)^2) 1 ≤ x^2 * min (s^2) 1 := by
      rw [mul_min_of_nonneg _ _ (sq_nonneg x), mul_one, mul_pow]
      exact min_le_min le_rfl hx2
    have H2 : x^2 * |e'' (x*s) * s * s| ≤ x^2 * (K * min (s^2) 1) := by
      refine le_trans H (le_trans (mul_le_mul_of_nonneg_left hm hK) (le_of_eq ?_))
      ring
    exact le_of_mul_le_mul_left H2 (by positivity)

/-- Part 3: the singular piece. -/
lemma en_part3 {e e' e'' : ℝ → ℝ} {K : ℝ} (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) (d2 : ∀ s, 0 < s → HasDerivAt e' (e'' s) s) (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1) (b2 : ∀ s, 0 < s → |s^2 * e'' s| ≤ K * min (s^2) 1) {h : ℝ} (hh : 0 < h) (h1 : h < 1) :
    IntegrableOn (fun s => s^(-(15/4):ℝ) * e s *
      ∫ r in Ioo (1:ℝ) (1+h), ker r * (e (r*s) - e (1*s) - (r-1) * (s * e' s))) (Ioi 0) ∧
    (∫ s in Ioi 0, s^(-(15/4):ℝ) * e s *
      ∫ r in Ioo (1:ℝ) (1+h), ker r * (e (r*s) - e (1*s) - (r-1) * (s * e' s)))
      ≤ (5 * K * K * ∫ s in Ioi 0, s^(-(15/4):ℝ) * min (s^2) 1 ^ 2) * h^((1/2):ℝ) := by
  have hK := en_K_nonneg b0
  set G : ℝ → ℝ := fun s =>
    ∫ r in Ioo (1:ℝ) (1+h), ker r * (e (r*s) - e (1*s) - (r-1) * (s * e' s)) with hG
  have hGb : ∀ s, 0 < s → |G s| ≤ (5 * K * h^((1/2):ℝ)) * min (s^2) 1 := by
    intro s hs
    have H := en_near (h := h) (B := K * min (s^2) 1)
      (D := fun r => e (r*s) - e (1*s) - (r-1) * (s * e' s)) hh h1
      (fun r hr => en_taylor_e d1 d2 b2 hs hr.1.le (by linarith [hr.2]) hK)
    refine le_trans H (le_of_eq ?_)
    ring
  have hpt : ∀ s, 0 < s → |s^(-(15/4):ℝ) * e s * G s| ≤
      (5 * K * K * h^((1/2):ℝ)) * (s^(-(15/4):ℝ) * min (s^2) 1 ^ 2) := by
    intro s hs
    have := en_pair_bound b0 (f := G) hs (hGb s hs)
      (mul_nonneg (mul_nonneg (by norm_num) hK) (Real.rpow_nonneg hh.le _))
    refine le_trans this (le_of_eq ?_)
    ring
  have ce' : ContinuousOn e' (Ioi 0) := fun s hs => (d2 s hs).continuousAt.continuousWithinAt
  have hmeas : AEStronglyMeasurable G (volume.restrict (Ioi 0)) := by
    have : AEStronglyMeasurable (fun p : ℝ × ℝ =>
        ker p.2 * (e (p.2 * p.1) - e (1 * p.1) - (p.2 - 1) * (p.1 * e' p.1)))
        ((volume.restrict (Ioi 0)).prod (volume.restrict (Ioo (1:ℝ) (1+h)))) := by
      rw [Measure.prod_restrict]
      refine ContinuousOn.aestronglyMeasurable ?_ (measurableSet_Ioi.prod measurableSet_Ioo)
      have c2 : ContinuousOn (fun p : ℝ × ℝ => ker p.2) (Ioi 0 ×ˢ Ioo 1 (1+h)) :=
        en_ker_continuousOn.comp continuousOn_snd (fun p hp => hp.2.1)
      have c3 : ContinuousOn (fun p : ℝ × ℝ => e (p.2 * p.1)) (Ioi 0 ×ˢ Ioo 1 (1+h)) :=
        (en_cont d1).comp (by fun_prop)
          (fun p hp => mem_Ioi.2 (mul_pos (lt_trans one_pos hp.2.1) hp.1))
      have c4 : ContinuousOn (fun p : ℝ × ℝ => e (1 * p.1)) (Ioi 0 ×ˢ Ioo 1 (1+h)) :=
        (en_cont d1).comp (by fun_prop) (fun p hp => mem_Ioi.2 (mul_pos one_pos hp.1))
      have c5 : ContinuousOn (fun p : ℝ × ℝ => e' p.1) (Ioi 0 ×ˢ Ioo 1 (1+h)) :=
        ce'.comp continuousOn_fst (fun p hp => hp.1)
      exact c2.mul ((c3.sub c4).sub ((continuousOn_snd.sub continuousOn_const).mul
        (continuousOn_fst.mul c5)))
    exact this.integral_prod_right'
  have hfm : AEStronglyMeasurable (fun s => s^(-(15/4):ℝ) * e s * G s) (volume.restrict (Ioi 0)) :=
    ((en_W_cont.mul (en_cont d1)).aestronglyMeasurable measurableSet_Ioi).mul hmeas
  have hi : IntegrableOn (fun s => s^(-(15/4):ℝ) * e s * G s) (Ioi 0) := by
    refine Integrable.mono' (en_M_integrable.const_mul (5 * K * K * h^((1/2):ℝ))) hfm ?_
    refine (ae_restrict_iff' measurableSet_Ioi).2 (Eventually.of_forall (fun s hs => ?_))
    rw [Real.norm_eq_abs]; exact hpt s hs
  refine ⟨hi, ?_⟩
  refine le_trans (setIntegral_mono_on hi (en_M_integrable.const_mul _) measurableSet_Ioi
    (fun s hs => le_trans (le_abs_self _) (hpt s hs))) (le_of_eq ?_)
  rw [integral_const_mul]; ring

/-- Integration by parts. -/
lemma en_ibp {e e' e'' : ℝ → ℝ} {K : ℝ} (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) (d2 : ∀ s, 0 < s → HasDerivAt e' (e'' s) s) (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1) (b1 : ∀ s, 0 < s → |s * e' s| ≤ K * min (s^2) 1) :
    IntegrableOn (fun s => s^(-(15/4):ℝ) * e s * (s * e' s)) (Ioi 0) ∧
    (∫ s in Ioi 0, s^(-(15/4):ℝ) * e s * (s * e' s))
      = 11/8 * ∫ s in Ioi 0, s^(-(15/4):ℝ) * e s^2 := by
  have hK := en_K_nonneg b0
  have ce' : ContinuousOn e' (Ioi 0) := fun s hs => (d2 s hs).continuousAt.continuousWithinAt
  have hX : IntegrableOn (fun s => s^(-(15/4):ℝ) * e s * (s * e' s)) (Ioi 0) :=
    en_dom (C := K * K) ((en_W_cont.mul (en_cont d1)).mul (continuousOn_id.mul ce'))
      (fun s hs => en_pair_bound b0 (f := fun s => s * e' s) hs (b1 s hs) hK)
  have hJ := en_J_integrable d1 b0
  refine ⟨hX, ?_⟩
  set f : ℝ → ℝ := fun s => s^(-(11/4):ℝ) * e s^2 with hf
  have hfb : ∀ s, 0 < s → ‖f s‖ ≤ K^2 * (s^(-(11/4):ℝ) * min (s^2) 1 ^ 2) := by
    intro s hs
    have hW : 0 ≤ s^(-(11/4):ℝ) := Real.rpow_nonneg hs.le _
    have hsq : e s^2 ≤ (K * min (s^2) 1)^2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (b0 s hs) 2
    rw [Real.norm_of_nonneg (mul_nonneg hW (sq_nonneg _))]
    refine le_trans (mul_le_mul_of_nonneg_left hsq hW) (le_of_eq ?_)
    ring
  have f0 : f 0 = 0 := by
    simp only [hf]; rw [Real.zero_rpow (by norm_num), zero_mul]
  have hc0 : ContinuousWithinAt f (Ici 0) 0 := by
    have : Tendsto f (𝓝[≥] (0:ℝ)) (𝓝 0) := by
      have hg : Tendsto (fun s : ℝ => K^2 * s^((5/4):ℝ)) (𝓝[≥] (0:ℝ)) (𝓝 0) := by
        have : ContinuousAt (fun s : ℝ => K^2 * s^((5/4):ℝ)) 0 :=
          continuousAt_const.mul (Real.continuousAt_rpow_const 0 (5/4) (Or.inr (by norm_num)))
        have h2 := this.tendsto
        rw [Real.zero_rpow (by norm_num), mul_zero] at h2
        exact h2.mono_left nhdsWithin_le_nhds
      refine squeeze_zero_norm' ?_ hg
      refine eventually_nhdsWithin_of_forall (fun s hs => ?_)
      rcases eq_or_lt_of_le (show (0:ℝ) ≤ s from hs) with h | h
      · rw [← h, f0, norm_zero]
        exact mul_nonneg (sq_nonneg _) (Real.rpow_nonneg le_rfl _)
      · refine le_trans (hfb s h) (mul_le_mul_of_nonneg_left ?_ (sq_nonneg _))
        have hm : min (s^2) 1 ^ 2 ≤ (s^2)^2 :=
          pow_le_pow_left₀ (le_min (sq_nonneg _) zero_le_one) (min_le_left _ _) 2
        refine le_trans (mul_le_mul_of_nonneg_left hm (Real.rpow_nonneg h.le _)) (le_of_eq ?_)
        rw [← pow_mul]
        have e4 : s^(2*2) = s^((4:ℕ):ℝ) := (Real.rpow_natCast s 4).symm
        rw [e4, ← Real.rpow_add h]
        norm_num
    unfold ContinuousWithinAt
    rwa [f0]
  have htop : Tendsto f atTop (𝓝 0) := by
    have hg : Tendsto (fun s : ℝ => K^2 * s^(-(11/4):ℝ)) atTop (𝓝 0) := by
      have := (tendsto_rpow_neg_atTop (y := 11/4) (by norm_num)).const_mul (K^2)
      rwa [mul_zero] at this
    refine squeeze_zero_norm' ?_ hg
    filter_upwards [eventually_gt_atTop (0:ℝ)] with s hs
    refine le_trans (hfb s hs) (mul_le_mul_of_nonneg_left ?_ (sq_nonneg _))
    have hm : min (s^2) 1 ^ 2 ≤ 1 :=
      pow_le_one₀ (le_min (sq_nonneg _) zero_le_one) (min_le_right _ _)
    refine le_trans (mul_le_mul_of_nonneg_left hm (Real.rpow_nonneg hs.le _)) (le_of_eq ?_)
    rw [mul_one]
  have hder : ∀ s ∈ Ioi (0:ℝ), HasDerivAt f
      (2 * (s^(-(15/4):ℝ) * e s * (s * e' s)) - 11/4 * (s^(-(15/4):ℝ) * e s^2)) s := by
    intro s hs
    have hs' : 0 < s := hs
    have h1 := Real.hasDerivAt_rpow_const (x := s) (p := -(11/4)) (Or.inl hs'.ne')
    have h2 := h1.mul ((d1 s hs').pow 2)
    refine h2.congr_deriv ?_
    have e1 : s^(-(11/4):ℝ) = s^(-(15/4):ℝ) * s := by
      rw [show (-(11/4):ℝ) = -(15/4) + 1 by norm_num, Real.rpow_add hs', Real.rpow_one]
    rw [show (-(11/4):ℝ) - 1 = -(15/4) by norm_num, e1]
    simp only [Nat.cast_ofNat, Pi.pow_apply]
    ring
  have hint : IntegrableOn (fun s => 2 * (s^(-(15/4):ℝ) * e s * (s * e' s))
      - 11/4 * (s^(-(15/4):ℝ) * e s^2)) (Ioi 0) :=
    (hX.const_mul 2).sub (hJ.const_mul _)
  have H := integral_Ioi_of_hasDerivAt_of_tendsto hc0 hder hint htop
  rw [f0, sub_zero, integral_sub (hX.const_mul 2) (hJ.const_mul _), integral_const_mul,
    integral_const_mul] at H
  linarith

end

theorem energy_bound {e e' e'' T : ℝ → ℝ} {K : ℝ}
    (hpow : ∀ h, 0 < h → h < 1 → Cst * Reg h (fun r => r^((11/8):ℝ)) (11/8) ≤ -(386/1000))
    (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) (d2 : ∀ s, 0 < s → HasDerivAt e' (e'' s) s)
    (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1) (b1 : ∀ s, 0 < s → |s * e' s| ≤ K * min (s^2) 1)
    (b2 : ∀ s, 0 < s → |s^2 * e'' s| ≤ K * min (s^2) 1) (cT : ContinuousOn T (Ioi 0))
    (hT : ∀ s, 0 < s → ∀ h, 0 < h → h < 1 →
      Real.sqrt s * T s = Cst * Reg h (fun r => e (r*s)) (s * e' s)) :
    IntegrableOn (fun s => s^(-(13/4):ℝ) * (e s * T s)) (Ioi 0) ∧
    IntegrableOn (fun s => s^(-(15/4):ℝ) * e s^2) (Ioi 0) ∧
    (∫ s in Ioi 0, s^(-(13/4):ℝ) * (e s * T s)) ≤
      -(386/1000) * ∫ s in Ioi 0, s^(-(15/4):ℝ) * e s^2 := by
  have hJi := en_J_integrable d1 b0
  set J := ∫ s in Ioi 0, s^(-(15/4):ℝ) * e s^2 with hJ
  have hJ0 : 0 ≤ J :=
    setIntegral_nonneg measurableSet_Ioi (fun s hs =>
      mul_nonneg (Real.rpow_nonneg (le_of_lt hs) _) (sq_nonneg _))
  have hC : 0 ≤ Cst := by
    unfold Cst; positivity
  set C3 := 5 * K * K * ∫ s in Ioi 0, s^(-(15/4):ℝ) * min (s^2) 1 ^ 2 with hC3
  have main : ∀ h, 0 < h → h < 1 →
      IntegrableOn (fun s => s^(-(13/4):ℝ) * (e s * T s)) (Ioi 0) ∧
      (∫ s in Ioi 0, s^(-(13/4):ℝ) * (e s * T s)) ≤
        -(386/1000) * J + Cst * (C3 + 5 * J) * h^((1/2):ℝ) := by
    intro h hh h1
    have I1k : IntegrableOn (fun r : ℝ => r^(-(3/2):ℝ) * r^((11/8):ℝ)) (Ioo 0 1) := by
      have hg : IntegrableOn (fun r : ℝ => r^(-(1/8):ℝ)) (Ioo 0 1) :=
        ((intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).1
          (intervalIntegral.intervalIntegrable_rpow' (by norm_num))).mono_set Ioo_subset_Ioc_self
      refine IntegrableOn.congr_fun hg (fun r hr => ?_) measurableSet_Ioo
      rw [← Real.rpow_add hr.1]; norm_num
    obtain ⟨i1, v1⟩ := en_part d1 b0 (A := Ioo 0 1) (k := fun r => r^(-(3/2):ℝ)) measurableSet_Ioo
      (fun r hr => hr.1)
      (ContinuousOn.rpow_const continuousOn_id (fun r hr => Or.inl (ne_of_gt hr.1)))
      (fun r hr => Real.rpow_nonneg hr.1.le _) I1k
    obtain ⟨i2, v2⟩ := en_part d1 b0 (A := Ioi (1+h)) (k := ker) measurableSet_Ioi
      (Ioi_subset_Ioi (by linarith))
      (en_ker_continuousOn.mono (Ioi_subset_Ioi (by linarith)))
      (fun r hr => en_ker_nonneg (by have : 1+h < r := hr; linarith))
      (en_ker_pow_integrable hh h1)
    obtain ⟨i3, v3⟩ := en_part3 d1 d2 b0 b2 hh h1
    obtain ⟨i5, v5⟩ := en_ibp d1 d2 b0 b1
    rw [← hJ] at v1 v2 v5
    rw [← hC3] at v3
    have i4 := hJi.const_mul (regA h)
    have i5' := i5.const_mul (regB h)
    have i12 := Integrable.add i1 i2
    have i123 := Integrable.add i12 i3
    have i1234 := Integrable.add i123 i4
    have iall := (Integrable.add i1234 i5').const_mul Cst
    simp only [Pi.add_def] at i12 i123 i1234 iall
    have key : ∀ s ∈ Ioi (0:ℝ), s^(-(13/4):ℝ) * (e s * T s) =
        Cst * ((s^(-(15/4):ℝ) * e s * ∫ r in Ioo (0:ℝ) 1, r^(-(3/2):ℝ) * e (r*s))
          + (s^(-(15/4):ℝ) * e s * ∫ r in Ioi (1+h), ker r * e (r*s))
          + (s^(-(15/4):ℝ) * e s *
              ∫ r in Ioo (1:ℝ) (1+h), ker r * (e (r*s) - e (1*s) - (r-1) * (s * e' s)))
          + regA h * (s^(-(15/4):ℝ) * e s^2)
          + regB h * (s^(-(15/4):ℝ) * e s * (s * e' s))) := by
      intro s hs
      have hs' : 0 < s := hs
      have H := hT s hs' h hh h1
      have e1 : s^(-(13/4):ℝ) = s^(-(15/4):ℝ) * Real.sqrt s := by
        rw [Real.sqrt_eq_rpow, ← Real.rpow_add hs']; norm_num
      have e2 : s^(-(13/4):ℝ) * (e s * T s) = s^(-(15/4):ℝ) * e s * (Real.sqrt s * T s) := by
        rw [e1]; ring
      rw [e2, H]
      unfold Reg
      simp only [one_mul]
      ring
    have hI : IntegrableOn (fun s => s^(-(13/4):ℝ) * (e s * T s)) (Ioi 0) :=
      IntegrableOn.congr_fun iall (fun s hs => (key s hs).symm) measurableSet_Ioi
    refine ⟨hI, ?_⟩
    have hval : (∫ s in Ioi 0, s^(-(13/4):ℝ) * (e s * T s)) =
        Cst * ((∫ s in Ioi 0, s^(-(15/4):ℝ) * e s * ∫ r in Ioo (0:ℝ) 1, r^(-(3/2):ℝ) * e (r*s))
          + (∫ s in Ioi 0, s^(-(15/4):ℝ) * e s * ∫ r in Ioi (1+h), ker r * e (r*s))
          + (∫ s in Ioi 0, s^(-(15/4):ℝ) * e s *
              ∫ r in Ioo (1:ℝ) (1+h), ker r * (e (r*s) - e (1*s) - (r-1) * (s * e' s)))
          + regA h * J + regB h * (11/8 * J)) := by
      rw [setIntegral_congr_fun measurableSet_Ioi key, integral_const_mul,
        integral_add i1234 i5', integral_add i123 i4, integral_add i12 i3, integral_add i1 i2,
        integral_const_mul, integral_const_mul, ← hJ, v5]
    have P := hpow h hh h1
    have N := (abs_le.1 (en_near_pow hh h1)).1
    unfold Reg at P
    set I1 := ∫ r in Ioo (0:ℝ) 1, r^(-(3/2):ℝ) * r^((11/8):ℝ) with hI1
    set I2 := ∫ r in Ioi (1+h), ker r * r^((11/8):ℝ) with hI2
    set I3 := ∫ r in Ioo (1:ℝ) (1+h), ker r * (r^((11/8):ℝ) - (1:ℝ)^((11/8):ℝ) - (r-1) * (11/8))
      with hI3
    beta_reduce at P
    rw [Real.one_rpow, mul_one] at P
    rw [hval]
    have S := mul_le_mul_of_nonneg_left (add_le_add (add_le_add v1 v2) v3) hC
    have P' := mul_le_mul_of_nonneg_right P hJ0
    have N' := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left N hJ0) hC
    linear_combination S + P' + N'
  refine ⟨(main (1/2) (by norm_num) (by norm_num)).1, hJi, ?_⟩
  have lim : Tendsto (fun h : ℝ => -(386/1000) * J + Cst * (C3 + 5 * J) * h^((1/2):ℝ))
      (𝓝[>] (0:ℝ)) (𝓝 (-(386/1000) * J)) := by
    have : ContinuousAt (fun h : ℝ => -(386/1000) * J + Cst * (C3 + 5 * J) * h^((1/2):ℝ)) 0 :=
      continuousAt_const.add (continuousAt_const.mul
        (Real.continuousAt_rpow_const 0 (1/2) (Or.inr (by norm_num))))
    have h2 := this.tendsto
    rw [Real.zero_rpow (by norm_num), mul_zero, add_zero] at h2
    exact h2.mono_left nhdsWithin_le_nhds
  refine ge_of_tendsto lim ?_
  filter_upwards [Ioo_mem_nhdsGT (show (0:ℝ) < 1 by norm_num)] with h hh
  exact (main h hh.1 hh.2).2

end
end Smol
end ModuleEnergy

section ModuleMargin
/-! Step D: the elementary margin inequality. -/
open MeasureTheory Set Filter
namespace Smol
noncomputable section

/-- Scalar auxiliary function, with q = 13/4. -/
def dpsi (u : ℝ) : ℝ := u^2 * Real.exp (-u) + 13/4 * (1 - Real.exp (-u) - u * Real.exp (-u))

lemma hasDerivAt_expneg (u : ℝ) : HasDerivAt (fun u : ℝ => Real.exp (-u)) (-Real.exp (-u)) u := by
  have h := (hasDerivAt_neg u).exp
  simpa using h

lemma hasDerivAt_dpsi (u : ℝ) :
    HasDerivAt dpsi (u * Real.exp (-u) * (2 + 13/4 - u)) u := by
  have e := hasDerivAt_expneg u
  have h1 := (hasDerivAt_pow 2 u).mul e
  have h2 : HasDerivAt (fun u : ℝ => 1 - Real.exp (-u) - u * Real.exp (-u))
      (-(-Real.exp (-u)) - (1 * Real.exp (-u) + u * (-Real.exp (-u)))) u :=
    (e.const_sub 1).sub ((hasDerivAt_id u).mul e)
  have h := h1.add (h2.const_mul (13/4))
  refine h.congr_deriv ?_
  simp
  ring

lemma dpsi_mono : MonotoneOn dpsi (Icc 0 (2 + 13/4)) := by
  refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
    (fun u _ => (hasDerivAt_dpsi u).continuousAt.continuousWithinAt)
    (fun u _ => (hasDerivAt_dpsi u).hasDerivWithinAt) (fun u hu => ?_)
  rw [interior_Icc] at hu
  exact mul_nonneg (mul_nonneg hu.1.le (Real.exp_pos _).le) (by linarith [hu.2])

lemma dpsi_nonneg {y : ℝ} (h0 : 0 ≤ y) (h1 : y ≤ 2 + 13/4) : 0 ≤ dpsi y := by
  have h := dpsi_mono (a := 0) ⟨le_rfl, by norm_num⟩ ⟨h0, h1⟩ h0
  have z : dpsi 0 = 0 := by simp [dpsi]
  rwa [z] at h

/-- The difference between tangent line and function. -/
def dD (y u : ℝ) : ℝ :=
  Real.exp (-y) * (1 + 13/4 - y) + dpsi y * u⁻¹ - Real.exp (-u) - 13/4 * (1 - Real.exp (-u)) * u⁻¹

lemma hasDerivAt_dD (y : ℝ) {u : ℝ} (hu : u ≠ 0) :
    HasDerivAt (dD y) ((dpsi u - dpsi y) / u^2) u := by
  have e := hasDerivAt_expneg u
  have i := hasDerivAt_inv hu
  have h := (((i.const_mul (dpsi y)).const_add (Real.exp (-y) * (1 + 13/4 - y))).sub e).sub
    (((e.const_sub 1).const_mul (13/4)).mul i)
  refine h.congr_deriv ?_
  unfold dpsi
  field_simp
  ring

lemma dD_self {y : ℝ} (hy : y ≠ 0) : dD y y = 0 := by
  unfold dD dpsi
  field_simp
  ring

lemma dD_nonneg_small {y u : ℝ} (hy : 0 < y) (hy' : y ≤ 1 + 13/4) (hu : 0 < u)
    (hu' : u ≤ 2 + 13/4) : 0 ≤ dD y u := by
  have hyI : y ∈ Icc (0:ℝ) (2 + 13/4) := ⟨hy.le, by linarith⟩
  have huI : u ∈ Icc (0:ℝ) (2 + 13/4) := ⟨hu.le, hu'⟩
  have cont : ∀ a b : ℝ, 0 < a → ContinuousOn (dD y) (Icc a b) := fun a b ha x hx =>
    (hasDerivAt_dD y (ha.trans_le hx.1).ne').continuousAt.continuousWithinAt
  rcases le_total u y with h | h
  · have anti : AntitoneOn (dD y) (Icc u y) := by
      refine antitoneOn_of_hasDerivWithinAt_nonpos (f' := fun x => (dpsi x - dpsi y) / x^2)
        (convex_Icc _ _) (cont u y hu)
        (fun x hx => ?_) (fun x hx => ?_)
      · rw [interior_Icc] at hx
        exact (hasDerivAt_dD y (hu.trans hx.1).ne').hasDerivWithinAt
      · rw [interior_Icc] at hx
        have hx0 : 0 ≤ x := (hu.trans hx.1).le
        have := dpsi_mono ⟨hx0, hx.2.le.trans hyI.2⟩ hyI hx.2.le
        exact div_nonpos_of_nonpos_of_nonneg (by linarith) (sq_nonneg _)
    have := anti (left_mem_Icc.2 h) (right_mem_Icc.2 h) h
    rwa [dD_self hy.ne'] at this
  · have mono : MonotoneOn (dD y) (Icc y u) := by
      refine monotoneOn_of_hasDerivWithinAt_nonneg (f' := fun x => (dpsi x - dpsi y) / x^2)
        (convex_Icc _ _) (cont y u hy)
        (fun x hx => ?_) (fun x hx => ?_)
      · rw [interior_Icc] at hx
        exact (hasDerivAt_dD y (hy.trans hx.1).ne').hasDerivWithinAt
      · rw [interior_Icc] at hx
        have hx0 : 0 ≤ x := (hy.trans hx.1).le
        have := dpsi_mono hyI ⟨hx0, hx.2.le.trans hu'⟩ hx.1.le
        exact div_nonneg (by linarith) (sq_nonneg _)
    have := mono (left_mem_Icc.2 h) (right_mem_Icc.2 h) h
    rwa [dD_self hy.ne'] at this

lemma dphi_anti : AntitoneOn (fun u : ℝ => u * Real.exp (-u) + 13/4 * (1 - Real.exp (-u)))
    (Ici (1 + 13/4)) := by
  have d : ∀ u : ℝ, HasDerivAt (fun u : ℝ => u * Real.exp (-u) + 13/4 * (1 - Real.exp (-u)))
      (Real.exp (-u) * (1 + 13/4 - u)) u := by
    intro u
    have e := hasDerivAt_expneg u
    have h := ((hasDerivAt_id u).mul e).add ((e.const_sub 1).const_mul (13/4))
    refine h.congr_deriv ?_
    simp only [id]
    ring
  refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici _)
    (fun u _ => (d u).continuousAt.continuousWithinAt)
    (fun u _ => (d u).hasDerivWithinAt) (fun u hu => ?_)
  rw [interior_Ici] at hu
  have hu' : (1 + 13/4 : ℝ) < u := hu
  exact mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le (by linarith)

/-- The scalar tangent inequality. -/
lemma dscalar {y u : ℝ} (hy : 0 < y) (hy' : y ≤ 1 + 13/4) (hu : 0 < u) :
    Real.exp (-u) + 13/4 * (1 - Real.exp (-u)) * u⁻¹
      ≤ Real.exp (-y) * (1 + 13/4 - y) + dpsi y * u⁻¹ := by
  rcases le_total u (2 + 13/4) with h | h
  · have := dD_nonneg_small hy hy' hu h
    unfold dD at this
    linarith
  · set v : ℝ := 2 + 13/4 with hv
    have hv0 : 0 < v := by norm_num [hv]
    have h0 := dD_nonneg_small hy hy' hv0 le_rfl
    unfold dD at h0
    set A := Real.exp (-y) * (1 + 13/4 - y) with hA
    have hA0 : 0 ≤ A := mul_nonneg (Real.exp_pos _).le (by linarith)
    have mem : (1 + 13/4 : ℝ) ≤ v := by rw [hv]; norm_num
    have hphi := dphi_anti (a := v) mem (show (1 + 13/4 : ℝ) ≤ u from mem.trans h) h
    simp only at hphi
    have e1 : Real.exp (-u) + 13/4 * (1 - Real.exp (-u)) * u⁻¹
        = (u * Real.exp (-u) + 13/4 * (1 - Real.exp (-u))) * u⁻¹ := by field_simp
    have e2 : Real.exp (-v) + 13/4 * (1 - Real.exp (-v)) * v⁻¹
        = (v * Real.exp (-v) + 13/4 * (1 - Real.exp (-v))) * v⁻¹ := by field_simp
    have h2 : v * Real.exp (-v) + 13/4 * (1 - Real.exp (-v)) ≤ A * v + dpsi y := by
      have h3 : (v * Real.exp (-v) + 13/4 * (1 - Real.exp (-v))) * v⁻¹ ≤ A + dpsi y * v⁻¹ := by
        rw [← e2]; linarith
      have h4 := mul_le_mul_of_nonneg_right h3 hv0.le
      clear_value v
      have l1 : ∀ X : ℝ, X * v⁻¹ * v = X := fun X => by
        rw [mul_assoc, inv_mul_cancel₀ hv0.ne', mul_one]
      rw [l1, add_mul A, l1] at h4
      exact h4
    have h5 : A * v ≤ A * u := mul_le_mul_of_nonneg_left h hA0
    have h6 := mul_le_mul_of_nonneg_right
      (show u * Real.exp (-u) + 13/4 * (1 - Real.exp (-u)) ≤ A * u + dpsi y from
        le_trans hphi (le_trans h2 (add_le_add h5 le_rfl)))
      (inv_nonneg.2 hu.le)
    rw [e1]
    refine h6.trans (le_of_eq ?_)
    field_simp

/-- The one-variable function L. -/
def dL (y : ℝ) : ℝ := (Real.exp (-y) + 13/4 * (1 - Real.exp (-y)) / y) / 2

lemma dK_eq {y : ℝ} (hy : y ≠ 0) :
    ∫ t in (0:ℝ)..1, Real.exp (-(t*y)) = (1 - Real.exp (-y)) / y := by
  have d : ∀ t : ℝ, HasDerivAt (fun t : ℝ => -Real.exp (-(t*y)) / y) (Real.exp (-(t*y))) t := by
    intro t
    have h := ((((hasDerivAt_id t).mul_const y).neg).exp.neg).div_const y
    refine h.congr_deriv ?_
    simp only [id, Pi.neg_apply]
    field_simp
  have hc : Continuous (fun t : ℝ => Real.exp (-(t*y))) := by fun_prop
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => d t) (hc.intervalIntegrable _ _)]
  simp
  ring

lemma dexp_secant (a b l m : ℝ) (hl : 0 ≤ l) (hm : 0 ≤ m) (h : l + m = 1) :
    Real.exp (-(l*a + m*b)) ≤ l * Real.exp (-a) + m * Real.exp (-b) := by
  have := convexOn_exp.2 (mem_univ (-a)) (mem_univ (-b)) hl hm h
  simp only [smul_eq_mul] at this
  rwa [show -(l*a + m*b) = l * -a + m * -b by ring]

lemma dL_secant {a b l m : ℝ} (ha : 0 < a) (hb : 0 < b) (hl : 0 ≤ l) (hm : 0 ≤ m) (h : l + m = 1)
    (hy : 0 < l*a + m*b) : dL (l*a + m*b) ≤ l * dL a + m * dL b := by
  have c : ∀ y : ℝ, IntervalIntegrable (fun t : ℝ => Real.exp (-(t*y))) volume 0 1 := by
    intro y
    have hc : Continuous (fun t : ℝ => Real.exp (-(t*y))) := by fun_prop
    exact hc.intervalIntegrable _ _
  have key : ∫ t in (0:ℝ)..1, Real.exp (-(t*(l*a + m*b)))
      ≤ ∫ t in (0:ℝ)..1, (l * Real.exp (-(t*a)) + m * Real.exp (-(t*b))) := by
    refine intervalIntegral.integral_mono_on (by norm_num) (c _)
      (((c a).const_mul l).add ((c b).const_mul m)) (fun t _ => ?_)
    have := dexp_secant (t*a) (t*b) l m hl hm h
    rwa [show t*(l*a + m*b) = l*(t*a) + m*(t*b) by ring]
  rw [intervalIntegral.integral_add ((c a).const_mul l) ((c b).const_mul m),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
    dK_eq hy.ne', dK_eq ha.ne', dK_eq hb.ne'] at key
  have e := dexp_secant a b l m hl hm h
  unfold dL
  rw [mul_div_assoc, mul_div_assoc, mul_div_assoc]
  linarith

lemma dtangent {r y : ℝ} (hr : 0 < r) (hy : 0 < y) :
    1/r - (y - r^2) / (2*r^3) ≤ (Real.sqrt y)⁻¹ := by
  have ht : 0 < Real.sqrt y := Real.sqrt_pos.2 hy
  have e : Real.sqrt y ^ 2 = y := Real.sq_sqrt hy.le
  rw [← e, Real.sqrt_sq ht.le]
  set t := Real.sqrt y
  have key : t⁻¹ - (1/r - (t^2 - r^2) / (2*r^3)) = (t - r)^2 * (t + 2*r) / (2*r^3*t) := by
    field_simp
    ring
  have : 0 ≤ (t - r)^2 * (t + 2*r) / (2*r^3*t) := by positivity
  linarith

/-- One interval of the numeric inequality. -/
lemma dinterval {a b r y : ℝ} (ha : 0 < a) (hab : a < b) (hr : 0 < r) (h1 : a ≤ y) (h2 : y ≤ b)
    (Ha : dL a < 1 + 8591/20000 * (1/r - (a - r^2) / (2*r^3)))
    (Hb : dL b < 1 + 8591/20000 * (1/r - (b - r^2) / (2*r^3))) :
    dL y < 1 + 8591/20000 * (Real.sqrt y)⁻¹ := by
  have hy : 0 < y := ha.trans_le h1
  have hb : 0 < b := ha.trans hab
  have hd : 0 < b - a := by linarith
  set l := (b - y) / (b - a) with hl
  set m := (y - a) / (b - a) with hm
  have hl0 : 0 ≤ l := div_nonneg (by linarith) hd.le
  have hm0 : 0 ≤ m := div_nonneg (by linarith) hd.le
  have hlm : l + m = 1 := by rw [hl, hm]; field_simp; ring
  have hyc : l*a + m*b = y := by rw [hl, hm]; field_simp; ring
  have sec := dL_secant ha hb hl0 hm0 hlm (by rw [hyc]; exact hy)
  rw [hyc] at sec
  have tan := dtangent hr hy
  have lin : l * (1 + 8591/20000 * (1/r - (a - r^2) / (2*r^3)))
      + m * (1 + 8591/20000 * (1/r - (b - r^2) / (2*r^3)))
      = 1 + 8591/20000 * (1/r - (y - r^2) / (2*r^3)) := by
    have hm' : m = 1 - l := by linarith
    rw [← hyc, hm']
    ring
  have strict : l * dL a + m * dL b
      < l * (1 + 8591/20000 * (1/r - (a - r^2) / (2*r^3)))
        + m * (1 + 8591/20000 * (1/r - (b - r^2) / (2*r^3))) := by
    rcases hl0.lt_or_eq with hl1 | hl1
    · exact add_lt_add_of_lt_of_le (mul_lt_mul_of_pos_left Ha hl1)
        (mul_le_mul_of_nonneg_left Hb.le hm0)
    · have : m = 1 := by linarith
      rw [← hl1, this]; linarith
  linarith

lemma dexp_lower {y c : ℝ} (h0 : 0 ≤ y) (h1 : y ≤ 1) (hc : 0 ≤ c)
    (h : c * ((∑ k ∈ Finset.range 9, y^k / (k.factorial : ℝ))
      + y^9 * (9+1) / ((Nat.factorial 9 : ℝ) * 9)) ≤ 1) : c ≤ Real.exp (-y) := by
  have hb := Real.exp_bound' h0 h1 (n := 9) (by norm_num)
  have hb' : Real.exp y ≤ (∑ k ∈ Finset.range 9, y^k / (k.factorial : ℝ))
      + y^9 * (9+1) / ((Nat.factorial 9 : ℝ) * 9) := by exact_mod_cast hb
  have h2 := (mul_le_mul_of_nonneg_left hb' hc).trans h
  rw [Real.exp_neg, inv_eq_one_div, le_div_iff₀ (Real.exp_pos _)]
  exact h2

lemma dexp_upper {y c : ℝ} (h0 : 0 ≤ y) (hc : 0 ≤ c)
    (h : 1 ≤ c * ∑ k ∈ Finset.range 16, y^k / (k.factorial : ℝ)) : Real.exp (-y) ≤ c := by
  have h2 := h.trans (mul_le_mul_of_nonneg_left (Real.sum_le_exp_of_nonneg h0 16) hc)
  rw [Real.exp_neg, inv_eq_one_div, div_le_iff₀ (Real.exp_pos _)]
  exact h2

lemma dL_low {y c : ℝ} (hy : 0 < y) (hq : y ≤ 13/4) (hc : c ≤ Real.exp (-y)) :
    dL y ≤ (c + 13/4 * (1 - c) / y) / 2 := by
  have key : ∀ x : ℝ, (x + 13/4 * (1 - x) / y) = 13/4 / y - x * (13/4 / y - 1) := by
    intro x; ring
  unfold dL
  rw [key, key]
  have : 0 ≤ 13/4 / y - 1 := by
    rw [sub_nonneg, le_div_iff₀ hy]; linarith
  have := mul_le_mul_of_nonneg_right hc this
  linarith

lemma dL_high {y c : ℝ} (hq : 13/4 ≤ y) (hc : Real.exp (-y) ≤ c) :
    dL y ≤ (c + 13/4 * (1 - c) / y) / 2 := by
  have hy : 0 < y := by linarith
  have key : ∀ x : ℝ, (x + 13/4 * (1 - x) / y) = 13/4 / y + x * (1 - 13/4 / y) := by
    intro x; ring
  unfold dL
  rw [key, key]
  have : 0 ≤ 1 - 13/4 / y := by
    rw [sub_nonneg, div_le_one hy]; linarith
  have := mul_le_mul_of_nonneg_right hc this
  linarith

/-- The numeric inequality. -/
lemma dnumeric {y : ℝ} (hy : 0 < y) (hy' : y ≤ 17/4) :
    dL y < 1 + 8591/20000 * (Real.sqrt y)⁻¹ := by
  have e1 : (86502/100000 : ℝ) ≤ Real.exp (-(29/200)) := by
    refine dexp_lower (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  have e2 : (68728/100000 : ℝ) ≤ Real.exp (-(3/8)) := by
    refine dexp_lower (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  have e3 : (41271/100000 : ℝ) ≤ Real.exp (-(177/200)) := by
    refine dexp_lower (by norm_num) (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  have e4 : Real.exp (-(17/4)) ≤ (1427/100000 : ℝ) := by
    refine dexp_upper (by norm_num) (by norm_num) ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  have l1 := dL_low (y := 29/200) (by norm_num) (by norm_num) e1
  have l2 := dL_low (y := 3/8) (by norm_num) (by norm_num) e2
  have l3 := dL_low (y := 177/200) (by norm_num) (by norm_num) e3
  have l4 := dL_high (y := 17/4) (by norm_num) e4
  rcases le_total y (29/200) with c1 | c1
  · have hL : dL y ≤ 17/8 := by
      have h1 : Real.exp (-y) ≤ 1 := by
        rw [Real.exp_le_one_iff]; linarith
      have h2 : (1 - Real.exp (-y)) / y ≤ 1 := by
        rw [div_le_one hy]
        have := Real.add_one_le_exp (-y)
        linarith
      unfold dL
      rw [mul_div_assoc]
      linarith
    have hs : Real.sqrt y ≤ 381/1000 := by
      rw [Real.sqrt_le_left (by norm_num)]
      exact c1.trans (by norm_num)
    have hi : (1000/381 : ℝ) ≤ (Real.sqrt y)⁻¹ := by
      have := inv_anti₀ (Real.sqrt_pos.2 hy) hs
      rwa [inv_div] at this
    linarith
  rcases le_total y (3/8) with c2 | c2
  · exact dinterval (r := 585/1000) (by norm_num) (by norm_num) (by norm_num) c1 c2
      (l1.trans_lt (by norm_num)) (l2.trans_lt (by norm_num))
  rcases le_total y (177/200) with c3 | c3
  · exact dinterval (r := 642/1000) (by norm_num) (by norm_num) (by norm_num) c2 c3
      (l2.trans_lt (by norm_num)) (l3.trans_lt (by norm_num))
  · exact dinterval (r := 941/1000) (by norm_num) (by norm_num) (by norm_num) c3 hy'
      (l3.trans_lt (by norm_num)) (l4.trans_lt (by norm_num))

theorem margin {ν : Measure ℝ} [IsFiniteMeasure ν] (hp : ∀ᵐ x ∂ν, 0 < x)
    (i1 : Integrable (fun x => Real.sqrt x) ν) (i2 : Integrable (fun x => (Real.sqrt x)⁻¹) ν)
    (h1 : mHalf ν = 1) (hN : mInv ν ≤ 323/400) {s : ℝ} (hs : 0 < s) :
    Gf ν s / 2 + 13/8 * (Bf ν s / s) < 1 + 386/1000 * s^(-(1/2):ℝ) := by
  have hexp : ∀ᵐ x ∂ν, Real.exp (-(s*x)) ≤ 1 := by
    filter_upwards [hp] with x hx
    rw [Real.exp_le_one_iff]
    have := mul_pos hs hx
    linarith
  have iG : Integrable (fun x => Real.exp (-(s*x)) * Real.sqrt x) ν := by
    refine Integrable.mono' i1 (by fun_prop) ?_
    filter_upwards [hexp] with x hx
    rw [Real.norm_of_nonneg (mul_nonneg (Real.exp_pos _).le (Real.sqrt_nonneg _))]
    exact mul_le_of_le_one_left (Real.sqrt_nonneg _) hx
  have iB : Integrable (fun x => (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹) ν := by
    refine Integrable.mono' i2 (by fun_prop) ?_
    filter_upwards [hexp] with x hx
    rw [Real.norm_of_nonneg (mul_nonneg (by linarith) (inv_nonneg.2 (Real.sqrt_nonneg _)))]
    exact mul_le_of_le_one_left (inv_nonneg.2 (Real.sqrt_nonneg _))
      (by linarith [Real.exp_pos (-(s*x))])
  have hpow : s^(-(1/2):ℝ) = (Real.sqrt s)⁻¹ := by
    rw [Real.rpow_neg hs.le, Real.sqrt_eq_rpow]
  have hss : 0 < Real.sqrt s := Real.sqrt_pos.2 hs
  rcases le_total s (17/4 * (323/400)) with hcase | hcase
  · set y : ℝ := s / (323/400) with hydef
    have hy : 0 < y := div_pos hs (by norm_num)
    have hy' : y ≤ 17/4 := by
      rw [hydef, div_le_iff₀ (by norm_num)]; exact hcase
    have hsy : s = y * (323/400) := by rw [hydef]; ring
    set A := Real.exp (-y) * (1 + 13/4 - y) with hA
    set P := dpsi y with hP
    have hP0 : 0 ≤ P := dpsi_nonneg hy.le (by linarith)
    have pt : ∀ᵐ x ∂ν, Real.exp (-(s*x)) * Real.sqrt x
        + 13/4 / s * ((1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹)
        ≤ A * Real.sqrt x + P / s * (Real.sqrt x)⁻¹ := by
      filter_upwards [hp] with x hx
      have h := dscalar hy (show y ≤ 1 + 13/4 by linarith) (mul_pos hs hx)
      have h' := mul_le_mul_of_nonneg_right h (Real.sqrt_nonneg x)
      have hr : 0 < Real.sqrt x := Real.sqrt_pos.2 hx
      have hinv : (s*x)⁻¹ * Real.sqrt x = s⁻¹ * (Real.sqrt x)⁻¹ := by
        rw [mul_inv, mul_assoc]
        congr 1
        rw [inv_mul_eq_iff_eq_mul₀ hx.ne', ← div_eq_mul_inv, eq_div_iff hr.ne',
          Real.mul_self_sqrt hx.le]
      have l : (Real.exp (-(s*x)) + 13/4 * (1 - Real.exp (-(s*x))) * (s*x)⁻¹) * Real.sqrt x
          = Real.exp (-(s*x)) * Real.sqrt x
            + 13/4 / s * ((1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹) := by
        rw [add_mul, mul_assoc (13/4 * (1 - Real.exp (-(s*x)))), hinv]
        ring
      have r : (A + P * (s*x)⁻¹) * Real.sqrt x
          = A * Real.sqrt x + P / s * (Real.sqrt x)⁻¹ := by
        rw [add_mul, mul_assoc P, hinv]
        ring
      rw [← l, ← r]
      exact h'
    have int := integral_mono_ae (iG.add (iB.const_mul (13/4 / s)))
      ((i1.const_mul A).add (i2.const_mul (P / s))) pt
    simp only [Pi.add_apply] at int
    rw [integral_add iG (iB.const_mul (13/4 / s)),
      integral_add (i1.const_mul A) (i2.const_mul (P / s)),
      integral_const_mul, integral_const_mul, integral_const_mul] at int
    change Gf ν s + 13/4 / s * Bf ν s ≤ A * mHalf ν + P / s * mInv ν at int
    rw [h1, mul_one] at int
    have h2 : P / s * mInv ν ≤ P / y := by
      refine (mul_le_mul_of_nonneg_left hN (div_nonneg hP0 hs.le)).trans (le_of_eq ?_)
      rw [hsy]; field_simp
    have h3 : A + P / y = 2 * dL y := by
      rw [hA, hP]
      unfold dpsi dL
      field_simp
      ring
    have h4 := dnumeric hy hy'
    have h5 : 8591/20000 * (Real.sqrt y)⁻¹ ≤ 386/1000 * s^(-(1/2):ℝ) := by
      rw [hpow]
      have hN0 : Real.sqrt (323/400) ≤ (386/1000) / (8591/20000) := by
        rw [Real.sqrt_le_left (by norm_num)]; norm_num
      have hsq : Real.sqrt s = Real.sqrt y * Real.sqrt (323/400) := by
        rw [hsy, Real.sqrt_mul hy.le]
      have hyy : 0 < Real.sqrt y := Real.sqrt_pos.2 hy
      rw [← div_eq_mul_inv, ← div_eq_mul_inv, div_le_div_iff₀ hyy hss, hsq]
      have := mul_le_mul_of_nonneg_left hN0 (show 0 ≤ 8591/20000 * Real.sqrt y by positivity)
      linarith
    have h6 : Gf ν s / 2 + 13/8 * (Bf ν s / s) = (Gf ν s + 13/4 / s * Bf ν s) / 2 := by ring
    linarith
  · have hG : Gf ν s ≤ 1 := by
      rw [← h1]
      refine integral_mono_ae iG i1 ?_
      filter_upwards [hexp] with x hx
      exact mul_le_of_le_one_left (Real.sqrt_nonneg _) hx
    have hB : Bf ν s ≤ 323/400 := by
      refine le_trans ?_ hN
      refine integral_mono_ae iB i2 (Eventually.of_forall (fun x => ?_))
      exact mul_le_of_le_one_left (inv_nonneg.2 (Real.sqrt_nonneg _))
        (by linarith [Real.exp_pos (-(s*x))])
    have h2 : Bf ν s / s ≤ 4/17 := by
      rw [div_le_iff₀ hs]; linarith
    have h3 : 0 ≤ 386/1000 * s^(-(1/2):ℝ) := by
      have := Real.rpow_nonneg hs.le (-(1/2):ℝ)
      positivity
    linarith

end
end Smol
end ModuleMargin

section ModuleMoments
/-! Moment bounds and the transform identity for a weak profile. -/
open MeasureTheory Set Filter
open scoped ENNReal
namespace Smol
noncomputable section
open Bio.smoluchowski_self_similar_uniqueness

section Transform

/-- test function for the transform identity -/
def hT (s t : ℝ) : ℝ := (1 - (1 + s*t) * Real.exp (-(s*t))) / t^2

theorem one_add_mul_exp_le (u : ℝ) : (1 + u) * Real.exp (-u) ≤ 1 := by
  have h := Real.add_one_le_exp u
  rw [Real.exp_neg, mul_inv_le_iff₀ (Real.exp_pos u)]
  linarith

theorem hT_num_nonneg (s t : ℝ) : 0 ≤ 1 - (1 + s*t) * Real.exp (-(s*t)) :=
  sub_nonneg.mpr (one_add_mul_exp_le (s*t))

theorem hT_cont (s : ℝ) {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) : ContinuousOn (hT s) (uIcc a b) := by
  rw [uIcc_of_le hab]
  unfold hT
  refine ContinuousOn.div ?_ (by fun_prop) ?_
  · fun_prop
  · intro t ht
    exact pow_ne_zero 2 (ha.trans_le ht.1).ne'

theorem hT_integral (s : ℝ) {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    (∫ t in a..b, hT s t) =
      (-(1 - Real.exp (-(s*b))) / b) - (-(1 - Real.exp (-(s*a))) / a) := by
  refine intervalIntegral.integral_eq_sub_of_hasDerivAt
    (f := fun t => -(1 - Real.exp (-(s*t))) / t) ?_ (hT_cont s ha hab).intervalIntegrable
  intro t ht
  rw [uIcc_of_le hab] at ht
  have h0 : t ≠ 0 := (ha.trans_le ht.1).ne'
  have h1 : HasDerivAt (fun t : ℝ => -(s*t)) (-s) t := by
    simpa [neg_mul] using (hasDerivAt_id t).const_mul (-s)
  have h2 : HasDerivAt (fun t : ℝ => -(1 - Real.exp (-(s*t)))) (-(s * Real.exp (-(s*t)))) t := by
    refine ((h1.exp.const_sub 1).neg).congr_deriv ?_
    ring
  refine (h2.div (hasDerivAt_id t) h0).congr_deriv ?_
  unfold hT
  simp only [id_eq]
  field_simp
  ring

theorem cost_hT (s : ℝ) {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    cost (hT s) x y =
      (1/2) * (((1 - Real.exp (-(s*x))) * Real.sqrt x) * ((1 - Real.exp (-(s*y))) * (Real.sqrt y)⁻¹)
        + ((1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹) * ((1 - Real.exp (-(s*y))) * Real.sqrt y)) := by
  unfold cost kernel
  rw [hT_integral s hx (le_add_of_nonneg_right hy.le),
    hT_integral s hy (le_add_of_nonneg_left hx.le)]
  have e : Real.exp (-(s*(x+y))) = Real.exp (-(s*x)) * Real.exp (-(s*y)) := by
    rw [← Real.exp_add]; congr 1; ring
  rw [e]
  generalize Real.exp (-(s*x)) = a
  generalize Real.exp (-(s*y)) = b
  have hxy : x + y ≠ 0 := (add_pos hx hy).ne'
  have h : x * (-(1 - a*b) / (x+y) - -(1 - a) / x) + y * (-(1 - a*b) / (x+y) - -(1 - b) / y)
      = (1-a)*(1-b) := by
    field_simp
    ring
  rw [h]
  have p := Real.sqrt_pos_of_pos hx
  have q := Real.sqrt_pos_of_pos hy
  field_simp
  rw [Real.sq_sqrt hx.le, Real.sq_sqrt hy.le]
  ring

theorem exp_int {ν : Measure ℝ} {s : ℝ} [IsFiniteMeasure ν] (hp : ∀ᵐ x ∂ν, 0 < x) (hs : 0 < s) {g : ℝ → ℝ}
    (hg : Integrable g ν) :
    Integrable (fun x => (1 - Real.exp (-(s*x))) * g x) ν := by
  refine hg.bdd_mul (c := 1) (by fun_prop) ?_
  filter_upwards [hp] with x hx
  have h1 : Real.exp (-(s*x)) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith [mul_pos hs hx])
  have h2 := Real.exp_pos (-(s*x))
  rw [Real.norm_eq_abs, abs_le]
  exact ⟨by linarith, by linarith⟩

theorem transform_eq {M : ℝ} {ν : Measure ℝ} (hm : 0 < M) (p : IsProfile M ν) {s : ℝ} (hs : 0 < s) :
    Ef ν s = (mHalf ν - Gf ν s) * Bf ν s := by
  have _ : IsFiniteMeasure ν := ⟨lt_top_iff_ne_top.mpr (count_finite p)⟩
  have iu : Integrable (fun x => Real.sqrt x) ν := (root_mean p).fin
  have iv : Integrable (fun x => (Real.sqrt x)⁻¹) ν := (inv_mean p hm).fin
  have hU := exp_int p.pos hs iu
  have hV : Integrable (fun x => (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹) ν := exp_int p.pos hs iv
  have iG : Integrable (fun x => Real.exp (-(s*x)) * Real.sqrt x) ν := by
    refine (iu.sub hU).congr (Eventually.of_forall fun x => ?_)
    simp only [Pi.sub_apply]
    ring
  have eU : (∫ x, (1 - Real.exp (-(s*x))) * Real.sqrt x ∂ν) = mHalf ν - Gf ν s := by
    unfold mHalf Gf
    rw [← integral_sub iu iG]
    congr 1
    funext x
    ring
  have nonneg1 : ∀ x : ℝ, 0 < x → 0 ≤ 1 - Real.exp (-(s*x)) := fun x hx =>
    sub_nonneg.mpr (Real.exp_le_one_iff.mpr (by nlinarith [mul_pos hs hx]))
  have U0 : 0 ≤ ∫ x, (1 - Real.exp (-(s*x))) * Real.sqrt x ∂ν := by
    refine integral_nonneg_of_ae ?_
    filter_upwards [p.pos] with x hx
    exact mul_nonneg (nonneg1 x hx) (Real.sqrt_nonneg _)
  have V0 : 0 ≤ ∫ x, (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ ∂ν := by
    refine integral_nonneg_of_ae ?_
    filter_upwards [p.pos] with x hx
    exact mul_nonneg (nonneg1 x hx) (inv_nonneg.mpr (Real.sqrt_nonneg _))
  have iE : Integrable (fun x => 1 - (1 + s*x) * Real.exp (-(s*x))) ν := by
    refine Integrable.mono' (integrable_const (1:ℝ)) (by fun_prop) ?_
    filter_upwards [p.pos] with x hx
    rw [Real.norm_eq_abs, abs_of_nonneg (hT_num_nonneg s x)]
    have h0 : 0 ≤ (1 + s*x) * Real.exp (-(s*x)) :=
      mul_nonneg (by nlinarith [mul_pos hs hx]) (Real.exp_pos _).le
    linarith
  have E0 : 0 ≤ Ef ν s := integral_nonneg fun x => hT_num_nonneg s x
  have fl := p.flux (hT s) (by unfold hT; fun_prop)
    (fun t _ => div_nonneg (hT_num_nonneg s t) (sq_nonneg t))
    (fun a b ha hab => (hT_cont s ha hab).intervalIntegrable)
  have lhs : (∫⁻ x, ENNReal.ofReal (x^2 * hT s x) ∂ν) = ENNReal.ofReal (Ef ν s) := by
    unfold Ef
    rw [ofReal_integral_eq_lintegral_ofReal iE (Eventually.of_forall fun x => hT_num_nonneg s x)]
    apply lintegral_congr_ae
    filter_upwards [p.pos] with x hx
    congr 1
    unfold hT
    field_simp
  set u : ℝ → ℝ := fun x => (1 - Real.exp (-(s*x))) * Real.sqrt x with hu
  set v : ℝ → ℝ := fun x => (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ with hv
  set U := ∫ x, u x ∂ν with hUd
  set V := ∫ x, v x ∂ν with hVd
  have un : ∀ x : ℝ, 0 < x → 0 ≤ u x := fun x hx =>
    mul_nonneg (nonneg1 x hx) (Real.sqrt_nonneg _)
  have vn : ∀ x : ℝ, 0 < x → 0 ≤ v x := fun x hx =>
    mul_nonneg (nonneg1 x hx) (inv_nonneg.mpr (Real.sqrt_nonneg _))
  have inner : ∀ᵐ x ∂ν, (∫⁻ y, ENNReal.ofReal (cost (hT s) x y) ∂ν) =
      ENNReal.ofReal ((1/2) * (u x * V + v x * U)) := by
    filter_upwards [p.pos] with x hx
    have i : Integrable (fun y => (1/2) * (u x * v y + v x * u y)) ν :=
      ((hV.const_mul (u x)).add (hU.const_mul (v x))).const_mul _
    have e : (∫ y, (1/2) * (u x * v y + v x * u y) ∂ν) = (1/2) * (u x * V + v x * U) := by
      rw [integral_const_mul, integral_add (hV.const_mul (u x)) (hU.const_mul (v x)),
        integral_const_mul, integral_const_mul]
    rw [← e, ofReal_integral_eq_lintegral_ofReal i]
    · apply lintegral_congr_ae
      filter_upwards [p.pos] with y hy
      rw [cost_hT s hx hy]
    · filter_upwards [p.pos] with y hy
      exact mul_nonneg (by norm_num) (add_nonneg (mul_nonneg (un x hx) (vn y hy))
        (mul_nonneg (vn x hx) (un y hy)))
  have i2 : Integrable (fun x => (1/2) * (u x * V + v x * U)) ν :=
    ((hU.mul_const V).add (hV.mul_const U)).const_mul _
  have e2 : (∫ x, (1/2) * (u x * V + v x * U) ∂ν) = U * V := by
    rw [integral_const_mul, integral_add (hU.mul_const V) (hV.mul_const U),
      integral_mul_const, integral_mul_const]
    change (1/2) * (U * V + V * U) = U * V
    ring
  rw [lhs, lintegral_congr_ae inner, ← ofReal_integral_eq_lintegral_ofReal i2, e2] at fl
  · have h := (ENNReal.ofReal_eq_ofReal_iff E0 (mul_nonneg U0 V0)).mp fl
    rw [h, eU]
    rfl
  · filter_upwards [p.pos] with x hx
    exact mul_nonneg (by norm_num) (add_nonneg (mul_nonneg (un x hx) V0)
      (mul_nonneg (vn x hx) U0))

end Transform

section Higher

/-- truncated test function t^(-1/2) below R -/
def hR (R : ℝ) : ℝ → ℝ := (Iio R).indicator (fun t : ℝ => t ^ (-(1/2):ℝ))

theorem hR_nonneg (R : ℝ) {t : ℝ} (ht : 0 < t) : 0 ≤ hR R t :=
  indicator_nonneg (fun _ _ => Real.rpow_nonneg ht.le _) _

theorem base_int {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    IntervalIntegrable (fun t : ℝ => t ^ (-(1/2):ℝ)) volume a b := by
  apply ContinuousOn.intervalIntegrable
  rw [uIcc_of_le hab]
  exact continuousOn_id.rpow_const (fun t ht => Or.inl (ha.trans_le ht.1).ne')

theorem hR_int (R : ℝ) {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    IntervalIntegrable (hR R) volume a b := by
  rw [intervalIntegrable_iff_integrableOn_Ioc_of_le hab]
  exact ((intervalIntegrable_iff_integrableOn_Ioc_of_le hab).mp
    (base_int ha hab)).indicator measurableSet_Iio

theorem base_val {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    (∫ t in a..b, t ^ (-(1/2):ℝ)) = 2 * (Real.sqrt b - Real.sqrt a) := by
  rw [integral_rpow (Or.inl (by norm_num)), show (-(1/2):ℝ) + 1 = 1/2 by norm_num,
    ← Real.sqrt_eq_rpow, ← Real.sqrt_eq_rpow]
  ring

theorem hR_le (R : ℝ) {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) :
    (∫ t in a..b, hR R t) ≤ 2 * (Real.sqrt b - Real.sqrt a) := by
  rw [← base_val ha hab]
  apply intervalIntegral.integral_mono_on hab (hR_int R ha hab) (base_int ha hab)
  intro t ht
  exact indicator_le_self' (fun _ _ => Real.rpow_nonneg (ha.trans_le ht.1).le _) t

theorem hR_zero (R : ℝ) {a b : ℝ} (ha : R ≤ a) (hab : a ≤ b) :
    (∫ t in a..b, hR R t) = 0 := by
  have h : (∫ t in a..b, hR R t) = ∫ _ in a..b, (0:ℝ) := by
    apply intervalIntegral.integral_congr
    intro t ht
    rw [uIcc_of_le hab] at ht
    show (Iio R).indicator (fun t : ℝ => t ^ (-(1/2):ℝ)) t = (0:ℝ)
    exact indicator_of_notMem (show t ∉ Iio R from not_lt.mpr (ha.trans ht.1)) _
  rw [h, intervalIntegral.integral_zero]

theorem term_le (R : ℝ) {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    x * (∫ t in x..(x+y), hR R t) ≤ y * Real.sqrt x := by
  have hxy : x ≤ x + y := le_add_of_nonneg_right hy.le
  have p := Real.sqrt_pos_of_pos hx
  have a2 := Real.sq_sqrt hx.le
  have b2 := Real.sq_sqrt (add_pos hx hy).le
  have h2 : 2 * (Real.sqrt (x+y) - Real.sqrt x) * Real.sqrt x ≤ y := by
    nlinarith [sq_nonneg (Real.sqrt (x+y) - Real.sqrt x)]
  calc x * (∫ t in x..(x+y), hR R t)
      ≤ x * (2 * (Real.sqrt (x+y) - Real.sqrt x)) :=
        mul_le_mul_of_nonneg_left (hR_le R hx hxy) hx.le
    _ = (2 * (Real.sqrt (x+y) - Real.sqrt x) * Real.sqrt x) * Real.sqrt x := by
        linear_combination (-(2 * (Real.sqrt (x+y) - Real.sqrt x))) * a2
    _ ≤ y * Real.sqrt x := mul_le_mul_of_nonneg_right h2 p.le

theorem cost_comm (h : ℝ → ℝ) (x y : ℝ) : cost h x y = cost h y x := by
  unfold cost kernel
  rw [add_comm y x, mul_comm (Real.sqrt y)]
  ring

/-- one participant below the cutoff, the other above -/
theorem cost_mixed {R x y : ℝ} (hx : 0 < x) (hxR : x < R) (hRy : R ≤ y) :
    cost (hR R) x y ≤ 2 * (y * Real.sqrt x) := by
  have hy : 0 < y := hx.trans (hxR.trans_le hRy)
  have hxy : x ≤ x + y := le_add_of_nonneg_right hy.le
  have z : (∫ t in y..(x+y), hR R t) = 0 := hR_zero R hRy (le_add_of_nonneg_left hx.le)
  have hRxy : R ≤ x + y := hRy.trans (le_add_of_nonneg_left hx.le)
  have i1 : (∫ t in x..(x+y), hR R t) ≤ 2 * Real.sqrt R := by
    rw [← intervalIntegral.integral_add_adjacent_intervals (hR_int R hx hxR.le)
      (hR_int R (hx.trans hxR) hRxy), hR_zero R le_rfl hRxy, add_zero]
    refine (hR_le R hx hxR.le).trans ?_
    have := Real.sqrt_nonneg x
    linarith
  have p := Real.sqrt_pos_of_pos hx
  have q := Real.sqrt_pos_of_pos hy
  have a2 := Real.sq_sqrt hx.le
  have b2 := Real.sq_sqrt hy.le
  have k : kernel x y / 2 ≤ Real.sqrt y / Real.sqrt x := by
    unfold kernel
    rw [div_div, div_le_div_iff₀ (by positivity) p]
    have e : Real.sqrt y * (Real.sqrt x * Real.sqrt y * 2) = Real.sqrt x * (2 * y) := by
      linear_combination (2 * Real.sqrt x) * b2
    rw [e, mul_comm (x+y)]
    exact mul_le_mul_of_nonneg_left (by linarith) p.le
  have k0 : 0 ≤ kernel x y / 2 := by unfold kernel; positivity
  unfold cost
  rw [z, mul_zero, add_zero]
  calc kernel x y / 2 * (x * ∫ t in x..(x+y), hR R t)
      ≤ kernel x y / 2 * (x * (2 * Real.sqrt R)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left i1 hx.le) k0
    _ ≤ Real.sqrt y / Real.sqrt x * (x * (2 * Real.sqrt R)) :=
        mul_le_mul_of_nonneg_right k (by positivity)
    _ = 2 * (Real.sqrt y * Real.sqrt R * Real.sqrt x) := by
        field_simp
        linear_combination (-(Real.sqrt R)) * a2
    _ ≤ 2 * (y * Real.sqrt x) := by
        have : Real.sqrt y * Real.sqrt R ≤ y := by
          calc _ ≤ Real.sqrt y * Real.sqrt y :=
                mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt hRy) q.le
            _ = y := Real.mul_self_sqrt hy.le
        exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right this p.le) (by norm_num)

theorem cost_bound {R x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    cost (hR R) x y ≤
      (1/2) * ((Iio R).indicator (fun t => t * Real.sqrt t) x
        + (Iio R).indicator (fun t => t * Real.sqrt t) y)
      + 2 * (x * Real.sqrt y + Real.sqrt x * y) := by
  have p := Real.sqrt_pos_of_pos hx
  have q := Real.sqrt_pos_of_pos hy
  have e1 : 0 ≤ x * Real.sqrt y := mul_nonneg hx.le q.le
  have e2 : 0 ≤ Real.sqrt x * y := mul_nonneg p.le hy.le
  have f1 : 0 ≤ x * Real.sqrt x := mul_nonneg hx.le p.le
  have f2 : 0 ≤ y * Real.sqrt y := mul_nonneg hy.le q.le
  by_cases hxR : x < R
  · rw [indicator_of_mem (show x ∈ Iio R from hxR)]
    by_cases hyR : y < R
    · rw [indicator_of_mem (show y ∈ Iio R from hyR)]
      have t1 := term_le R hx hy
      have t2 := term_le R hy hx
      rw [add_comm y x] at t2
      have k0 : 0 ≤ kernel x y / 2 := by unfold kernel; positivity
      have h : cost (hR R) x y ≤ kernel x y / 2 * (y * Real.sqrt x + x * Real.sqrt y) := by
        unfold cost
        exact mul_le_mul_of_nonneg_left (add_le_add t1 t2) k0
      have e : kernel x y / 2 * (y * Real.sqrt x + x * Real.sqrt y)
          = (x+y) * (Real.sqrt x + Real.sqrt y) / 2 := by
        unfold kernel
        have a2 := Real.sq_sqrt hx.le
        have b2 := Real.sq_sqrt hy.le
        have i : y * Real.sqrt x + x * Real.sqrt y
            = (Real.sqrt x * Real.sqrt y) * (Real.sqrt x + Real.sqrt y) := by
          linear_combination (-(Real.sqrt y)) * a2 - (Real.sqrt x) * b2
        rw [i]
        field_simp
      rw [e] at h
      nlinarith only [h, e1, e2]
    · rw [indicator_of_notMem (show y ∉ Iio R from hyR)]
      have h := cost_mixed hx hxR (not_lt.mp hyR)
      nlinarith only [h, e1, e2, f1]
  · rw [indicator_of_notMem (show x ∉ Iio R from hxR)]
    by_cases hyR : y < R
    · rw [indicator_of_mem (show y ∈ Iio R from hyR), cost_comm]
      have h := cost_mixed hy hyR (not_lt.mp hxR)
      nlinarith only [h, e1, e2, f2]
    · have z1 : (∫ t in x..(x+y), hR R t) = 0 :=
        hR_zero R (not_lt.mp hxR) (le_add_of_nonneg_right hy.le)
      have z2 : (∫ t in y..(x+y), hR R t) = 0 :=
        hR_zero R (not_lt.mp hyR) (le_add_of_nonneg_left hx.le)
      rw [indicator_of_notMem (show y ∉ Iio R from hyR)]
      unfold cost
      rw [z1, z2]
      simp only [mul_zero, add_zero]
      positivity

/-- The three-halves moment is finite. -/
theorem three_halves {M : ℝ} {ν : Measure ℝ} (hm : 0 < M) (p : IsProfile M ν) :
    (∫⁻ x, ENNReal.ofReal (x * Real.sqrt x) ∂ν) ≠ ⊤ := by
  have _ : IsFiniteMeasure ν := ⟨lt_top_iff_ne_top.mpr (count_finite p)⟩
  have hn := count_finite p
  set F : ℕ → ℝ → ℝ≥0∞ := fun n x =>
    ENNReal.ofReal ((Iio (n:ℝ)).indicator (fun t => t * Real.sqrt t) x) with hF
  set C : ℝ≥0∞ := 2 * (ENNReal.ofReal M * A ν + A ν * ENNReal.ofReal M) with hC
  have hCt : C ≠ ⊤ := by
    have h1 := ENNReal.mul_ne_top (ENNReal.ofReal_ne_top (r := M)) (A_finite p)
    have h2 := ENNReal.mul_ne_top (A_finite p) (ENNReal.ofReal_ne_top (r := M))
    exact ENNReal.mul_ne_top (by norm_num) (ENNReal.add_ne_top.mpr ⟨h1, h2⟩)
  have Fm : ∀ n, Measurable (F n) := fun n =>
    ((measurable_id.mul measurable_id.sqrt).indicator measurableSet_Iio).ennreal_ofReal
  have N1 : (ν univ).toReal < 1 := (sharper_upper hm p).trans (by norm_num)
  have key : ∀ n, (∫⁻ x, F n x ∂ν) ≤
      ENNReal.ofReal (C.toReal / (1 - (ν univ).toReal)) := by
    intro n
    set X := ∫⁻ x, F n x ∂ν with hX
    have Xt : X ≠ ⊤ := by
      have h : X ≤ ∫⁻ _, ENNReal.ofReal ((n:ℝ) * Real.sqrt n) ∂ν := by
        apply lintegral_mono_ae
        filter_upwards [p.pos] with x hx
        apply ENNReal.ofReal_le_ofReal
        by_cases h : x ∈ Iio (n:ℝ)
        · rw [indicator_of_mem h]
          exact mul_le_mul (le_of_lt h) (Real.sqrt_le_sqrt (le_of_lt h)) (Real.sqrt_nonneg _)
            (Nat.cast_nonneg n)
        · rw [indicator_of_notMem h]
          positivity
      rw [lintegral_const] at h
      exact ne_top_of_le_ne_top (ENNReal.mul_ne_top ENNReal.ofReal_ne_top hn) h
    have fl := p.flux (hR n)
      ((measurable_id.pow_const _).indicator measurableSet_Iio)
      (fun t ht => hR_nonneg _ ht) (fun a b ha hab => hR_int _ ha hab)
    have lhs : (∫⁻ x, ENNReal.ofReal (x^2 * hR n x) ∂ν) = X := by
      apply lintegral_congr_ae
      filter_upwards [p.pos] with x hx
      change ENNReal.ofReal (x^2 * hR n x) =
        ENNReal.ofReal ((Iio (n:ℝ)).indicator (fun t => t * Real.sqrt t) x)
      congr 1
      unfold hR
      by_cases h : x ∈ Iio (n:ℝ)
      · rw [indicator_of_mem h, indicator_of_mem h, Real.sqrt_eq_rpow]
        have e1 : x^2 = x ^ (2:ℝ) := (Real.rpow_natCast x 2).symm
        have e2 : x * x ^ ((1:ℝ)/2) = x ^ ((1:ℝ) + 1/2) := by
          rw [Real.rpow_add hx, Real.rpow_one]
        rw [e1, e2, ← Real.rpow_add hx]
        norm_num
      · rw [indicator_of_notMem h, indicator_of_notMem h, mul_zero]
    set k : ℝ≥0∞ := ENNReal.ofReal (1/2) with hk
    have bound : (∫⁻ x, ∫⁻ y, ENNReal.ofReal (cost (hR n) x y) ∂ν ∂ν) ≤
        ∫⁻ x, ∫⁻ y, k * (F n x + F n y)
          + 2 * (ENNReal.ofReal x * up y + up x * ENNReal.ofReal y) ∂ν ∂ν := by
      apply lintegral_mono_ae
      filter_upwards [p.pos] with x hx
      apply lintegral_mono_ae
      filter_upwards [p.pos] with y hy
      have ind : ∀ z : ℝ, 0 < z → 0 ≤ (Iio (n:ℝ)).indicator (fun t => t * Real.sqrt t) z :=
        fun z hz => indicator_nonneg (fun _ _ => mul_nonneg hz.le (Real.sqrt_nonneg _)) _
      have a := ind x hx
      have b := ind y hy
      have c := Real.sqrt_nonneg x
      have d := Real.sqrt_nonneg y
      refine (ENNReal.ofReal_le_ofReal (cost_bound hx hy)).trans (le_of_eq ?_)
      simp only [hF, hk, up]
      rw [ENNReal.ofReal_add (mul_nonneg (by norm_num) (add_nonneg a b))
          (mul_nonneg (by norm_num) (add_nonneg (mul_nonneg hx.le d) (mul_nonneg c hy.le))),
        ENNReal.ofReal_mul (by norm_num), ENNReal.ofReal_add a b,
        ENNReal.ofReal_mul (by norm_num : (0:ℝ) ≤ 2),
        ENNReal.ofReal_add (mul_nonneg hx.le d) (mul_nonneg c hy.le),
        ENNReal.ofReal_mul hx.le, ENNReal.ofReal_mul c, ENNReal.ofReal_ofNat]
    have xm : Measurable (fun x : ℝ => ENNReal.ofReal x) := measurable_id.ennreal_ofReal
    have split : (∫⁻ x, ∫⁻ y, k * (F n x + F n y)
          + 2 * (ENNReal.ofReal x * up y + up x * ENNReal.ofReal y) ∂ν ∂ν)
        = k * (2 * X * ν univ) + C := by
      have inner : ∀ x, (∫⁻ y, k * (F n x + F n y)
            + 2 * (ENNReal.ofReal x * up y + up x * ENNReal.ofReal y) ∂ν)
          = (∫⁻ y, k * (F n x + F n y) ∂ν)
            + 2 * (ENNReal.ofReal x * A ν + up x * ENNReal.ofReal M) := by
        intro x
        rw [lintegral_add_left (f := fun y => k * (F n x + F n y))
            ((measurable_const.add (Fm n)).const_mul k),
          lintegral_const_mul (f := fun y => ENNReal.ofReal x * up y + up x * ENNReal.ofReal y) 2
            ((up_meas.const_mul _).add (xm.const_mul _)),
          lintegral_add_left (f := fun y => ENNReal.ofReal x * up y) (up_meas.const_mul _),
          lintegral_const_mul _ up_meas, lintegral_const_mul _ xm, p.mass]
        rfl
      simp_rw [inner]
      have m1 : Measurable (fun x => ∫⁻ y, k * (F n x + F n y) ∂ν) := by
        apply Measurable.lintegral_prod_right'
          (f := fun z : ℝ × ℝ => k * (F n z.1 + F n z.2))
        exact (((Fm n).comp measurable_fst).add ((Fm n).comp measurable_snd)).const_mul k
      rw [lintegral_add_left m1, pair_sum ν (F n) (Fm n) k,
        lintegral_const_mul (f := fun x => ENNReal.ofReal x * A ν + up x * ENNReal.ofReal M) 2
          ((xm.mul_const _).add (up_meas.mul_const _)),
        lintegral_add_left (f := fun x => ENNReal.ofReal x * A ν) (xm.mul_const _),
        lintegral_mul_const _ xm, lintegral_mul_const _ up_meas, p.mass]
      rfl
    have half2 : k * (2 * X * ν univ) = X * ν univ := by
      have e : k * 2 = 1 := by
        rw [hk, ← ENNReal.ofReal_ofNat 2, ← ENNReal.ofReal_mul (by norm_num)]
        norm_num
      calc k * (2 * X * ν univ) = (k * 2) * (X * ν univ) := by ring
        _ = X * ν univ := by rw [e, one_mul]
    have main : X ≤ X * ν univ + C := by
      rw [← half2, ← split, ← lhs, fl]
      exact bound
    have h := ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨ENNReal.mul_ne_top Xt hn, hCt⟩) main
    rw [ENNReal.toReal_add (ENNReal.mul_ne_top Xt hn) hCt, ENNReal.toReal_mul] at h
    rw [← ENNReal.ofReal_toReal Xt]
    apply ENNReal.ofReal_le_ofReal
    rw [le_div_iff₀ (by linarith)]
    linarith
  have mono : Monotone F := by
    intro a b hab x
    apply ENNReal.ofReal_le_ofReal
    by_cases h : x ∈ Iio (a:ℝ)
    · have h' : x ∈ Iio (b:ℝ) := lt_of_lt_of_le (show x < (a:ℝ) from h) (Nat.cast_le.mpr hab)
      rw [indicator_of_mem h, indicator_of_mem h']
    · rw [indicator_of_notMem h]
      by_cases h' : x ∈ Iio (b:ℝ)
      · rw [indicator_of_mem h']
        rcases le_or_gt 0 x with hx | hx
        · exact mul_nonneg hx (Real.sqrt_nonneg _)
        · rw [Real.sqrt_eq_zero_of_nonpos hx.le, mul_zero]
      · rw [indicator_of_notMem h']
  have lim : (∫⁻ x, ENNReal.ofReal (x * Real.sqrt x) ∂ν) = ⨆ n, ∫⁻ x, F n x ∂ν := by
    rw [← lintegral_iSup Fm mono]
    apply lintegral_congr
    intro x
    apply le_antisymm
    · obtain ⟨n, hn⟩ := exists_nat_gt x
      refine le_iSup_of_le n (le_of_eq ?_)
      simp only [hF]
      rw [indicator_of_mem (show x ∈ Iio (n:ℝ) from hn)]
    · refine iSup_le fun n => ?_
      simp only [hF]
      by_cases h : x ∈ Iio (n:ℝ)
      · rw [indicator_of_mem h]
      · rw [indicator_of_notMem h, ENNReal.ofReal_zero]
        exact bot_le
  rw [lim]
  exact ne_top_of_le_ne_top ENNReal.ofReal_ne_top (iSup_le key)

theorem moments {M : ℝ} {ν : Measure ℝ} (hm : 0 < M) (p : IsProfile M ν) :
    IsFiniteMeasure ν ∧ Integrable (fun x => Real.sqrt x) ν ∧ Integrable (fun x => (Real.sqrt x)⁻¹) ν ∧
    Integrable (fun x => x * Real.sqrt x) ν ∧ 0 < mHalf ν ∧ mHalf ν * mInv ν < 323/400 := by
  have fin : IsFiniteMeasure ν := ⟨lt_top_iff_ne_top.mpr (count_finite p)⟩
  have h3 : Integrable (fun x => x * Real.sqrt x) ν := by
    refine (lintegral_ofReal_ne_top_iff_integrable (by fun_prop) ?_).mp (three_halves hm p)
    filter_upwards [p.pos] with x hx
    exact mul_nonneg hx.le (Real.sqrt_nonneg _)
  have eA : mHalf ν = (A ν).toReal := (root_mean p).val
  have eB : mInv ν = (B ν).toReal := (inv_mean p hm).val
  refine ⟨fin, (root_mean p).fin, (inv_mean p hm).fin, h3, ?_, ?_⟩
  · rw [eA]
    exact ENNReal.toReal_pos (half_pos p.pos (count_pos p hm)).ne' (A_finite p)
  · rw [eA, eB, ← ENNReal.toReal_mul, ← full_number p]
    exact sharper_upper hm p

end Higher
end
end Smol
end ModuleMoments

section ModuleDilate
open MeasureTheory Set Filter
open scoped ENNReal Topology
namespace Smol
open Bio.smoluchowski_self_similar_uniqueness (IsProfile kernel cost)

lemma e2_emb {c : ℝ} (hc : 0 < c) : MeasurableEmbedding (fun x : ℝ => x / c) := by
  have h : (fun x : ℝ => x / c) = fun x => x * c⁻¹ := funext fun x => div_eq_mul_inv x c
  rw [h]
  exact (Homeomorph.mulRight₀ c⁻¹ (inv_ne_zero hc.ne')).measurableEmbedding

lemma e2_int {c : ℝ} (hc : 0 < c) (h : ℝ → ℝ) (x y : ℝ) :
    x / c * (∫ t in (x/c)..(x/c + y/c), h t) = x * ∫ t in x..(x+y), h (t/c) / c^2 := by
  rw [intervalIntegral.integral_div, intervalIntegral.integral_comp_div h hc.ne', add_div,
    smul_eq_mul]
  have hc' : c ≠ 0 := hc.ne'
  field_simp

lemma e2_cost {c : ℝ} (hc : 0 < c) (h : ℝ → ℝ) (x y : ℝ) :
    cost h (x/c) (y/c) = cost (fun t => h (t/c) / c^2) x y := by
  have hk : kernel (x/c) (y/c) = kernel x y := by
    unfold kernel
    have hs : Real.sqrt c * Real.sqrt c = c := Real.mul_self_sqrt hc.le
    rw [Real.sqrt_div' x hc.le, Real.sqrt_div' y hc.le, div_mul_div_comm, hs, ← add_div,
      div_div_div_cancel_right₀ hc.ne']
  unfold cost
  rw [hk, e2_int hc h x y]
  have h2 := e2_int hc h y x
  rw [add_comm (y/c) (x/c), add_comm y x] at h2
  rw [h2]

theorem dilate {M c : ℝ} {ν : Measure ℝ} (hc : 0 < c) (p : IsProfile M ν) :
    IsProfile (M/c) (ν.map (fun x => x/c)) ∧ mHalf (ν.map (fun x => x/c)) = mHalf ν / Real.sqrt c := by
  have e := e2_emb hc
  refine ⟨⟨?_, ?_, ?_⟩, ?_⟩
  · rw [e.ae_map_iff]
    filter_upwards [p.pos] with x hx
    exact div_pos hx hc
  · rw [e.lintegral_map]
    have h1 : ∀ x : ℝ, ENNReal.ofReal (x/c) = ENNReal.ofReal c⁻¹ * ENNReal.ofReal x := by
      intro x
      rw [← ENNReal.ofReal_mul (inv_nonneg.2 hc.le), inv_mul_eq_div]
    simp only [h1]
    rw [lintegral_const_mul' _ _ ENNReal.ofReal_ne_top, p.mass,
      ← ENNReal.ofReal_mul (inv_nonneg.2 hc.le), inv_mul_eq_div]
  · intro h hm h0 hi
    have key := p.flux (fun t => h (t/c) / c^2)
      ((hm.comp (measurable_id.div_const c)).div_const _)
      (fun t ht => div_nonneg (h0 _ (div_pos ht hc)) (sq_nonneg c))
      (fun a b ha hab => by
        have h3 := (hi (a/c) (b/c) (div_pos ha hc)
          ((div_le_div_iff_of_pos_right hc).2 hab)).comp_mul_right (c := c⁻¹)
        simp only [div_inv_eq_mul, div_mul_cancel₀ _ hc.ne', ← div_eq_mul_inv] at h3
        exact h3.div_const _)
    rw [e.lintegral_map]
    have h4 : ∀ x : ℝ, (x/c)^2 * h (x/c) = x^2 * (h (x/c) / c^2) := by
      intro x
      rw [div_pow]
      ring
    simp only [h4]
    rw [key, e.lintegral_map]
    refine lintegral_congr fun x => ?_
    rw [e.lintegral_map]
    refine lintegral_congr fun y => ?_
    rw [e2_cost hc]
  · unfold mHalf
    rw [e.integral_map]
    simp only [Real.sqrt_div' _ hc.le]
    rw [integral_div]

/-- finite measures on the line carried by [0,1] with equal moments coincide -/
lemma e2_moments {α β : Measure ℝ} [IsFiniteMeasure α] [IsFiniteMeasure β]
    (hα : ∀ᵐ x ∂α, x ∈ Icc (0:ℝ) 1) (hβ : ∀ᵐ x ∂β, x ∈ Icc (0:ℝ) 1)
    (h : ∀ n : ℕ, ∫ x, x^n ∂α = ∫ x, x^n ∂β) : α = β := by
  have hint : ∀ (ρ : Measure ℝ) [IsFiniteMeasure ρ], (∀ᵐ x ∂ρ, x ∈ Icc (0:ℝ) 1) →
      ∀ g : ℝ → ℝ, Continuous g → Integrable g ρ := by
    intro ρ _ hρ g hg
    obtain ⟨C, hC⟩ := isCompact_Icc.exists_bound_of_continuousOn (s := Icc (0:ℝ) 1) hg.continuousOn
    refine Integrable.of_bound hg.aestronglyMeasurable C ?_
    filter_upwards [hρ] with x hx using hC x hx
  have hpoly : ∀ P : Polynomial ℝ, ∫ x, P.eval x ∂α = ∫ x, P.eval x ∂β := by
    intro P
    induction P using Polynomial.induction_on' with
    | add p q hp hq =>
      simp only [Polynomial.eval_add]
      rw [integral_add (hint α hα (fun x => p.eval x) p.continuous)
          (hint α hα (fun x => q.eval x) q.continuous),
        integral_add (hint β hβ (fun x => p.eval x) p.continuous)
          (hint β hβ (fun x => q.eval x) q.continuous), hp, hq]
    | monomial n a =>
      simp only [Polynomial.eval_monomial]
      rw [integral_const_mul, integral_const_mul, h n]
  refine ext_of_forall_integral_eq_of_IsFiniteMeasure fun g => ?_
  have hg : Continuous g := g.continuous
  set K : ℝ := α.real univ + β.real univ with hK
  have hK0 : 0 ≤ K := add_nonneg measureReal_nonneg measureReal_nonneg
  have key : ∀ ε : ℝ, 0 < ε → |(∫ x, g x ∂α) - ∫ x, g x ∂β| ≤ ε * K := by
    intro ε hε
    obtain ⟨P, hP⟩ := exists_polynomial_near_of_continuousOn 0 1 g hg.continuousOn ε hε
    have b : ∀ (ρ : Measure ℝ) [IsFiniteMeasure ρ], (∀ᵐ x ∂ρ, x ∈ Icc (0:ℝ) 1) →
        |(∫ x, g x ∂ρ) - ∫ x, P.eval x ∂ρ| ≤ ε * ρ.real univ := by
      intro ρ _ hρ
      rw [← integral_sub (hint ρ hρ _ hg) (hint ρ hρ (fun x => P.eval x) P.continuous),
        ← Real.norm_eq_abs]
      refine norm_integral_le_of_norm_le_const ?_
      filter_upwards [hρ] with x hx
      rw [Real.norm_eq_abs, abs_sub_comm]
      exact (hP x hx).le
    have b1 := abs_le.1 (b α hα)
    have b2 := abs_le.1 (b β hβ)
    rw [hpoly P] at b1
    rw [abs_le, hK, mul_add]
    constructor <;> linarith [b1.1, b1.2, b2.1, b2.2]
  have h0 : |(∫ x, g x ∂α) - ∫ x, g x ∂β| ≤ 0 := by
    refine le_of_forall_pos_le_add fun δ hδ => ?_
    have hK1 : 0 < K + 1 := by linarith
    refine (key (δ / (K+1)) (div_pos hδ hK1)).trans ?_
    rw [zero_add, div_mul_eq_mul_div, div_le_iff₀ hK1]
    nlinarith
  exact sub_eq_zero.1 (abs_nonpos_iff.1 h0)

lemma e2_exp_int {α : Measure ℝ} [IsFiniteMeasure α] (hα : ∀ᵐ x ∂α, 0 < x) {s : ℝ} (hs : 0 ≤ s) :
    Integrable (fun x => Real.exp (-(s*x))) α := by
  refine Integrable.of_bound (by fun_prop) 1 ?_
  filter_upwards [hα] with x hx
  rw [Real.norm_eq_abs, Real.abs_exp, Real.exp_le_one_iff, neg_nonpos]
  exact mul_nonneg hs hx.le

lemma e2_tendsto {α : Measure ℝ} [IsFiniteMeasure α] (hα : ∀ᵐ x ∂α, 0 < x) :
    Tendsto (fun n : ℕ => ∫ x, (1 - Real.exp (-(((n:ℝ)+1)*x))) ∂α) atTop (𝓝 (∫ _, (1:ℝ) ∂α)) := by
  refine tendsto_integral_of_dominated_convergence (fun _ => 1)
    (fun n => by fun_prop) (integrable_const _) (fun n => ?_) ?_
  · filter_upwards [hα] with x hx
    have h1 : Real.exp (-(((n:ℝ)+1)*x)) ≤ 1 := by
      rw [Real.exp_le_one_iff, neg_nonpos]
      positivity
    have h2 := Real.exp_pos (-(((n:ℝ)+1)*x))
    rw [Real.norm_eq_abs, abs_le]
    constructor <;> linarith
  · filter_upwards [hα] with x hx
    have h1 : Tendsto (fun n : ℕ => ((n:ℝ)+1)*x) atTop atTop :=
      (tendsto_atTop_add_const_right _ 1 tendsto_natCast_atTop_atTop).atTop_mul_const hx
    have h2 := Real.tendsto_exp_neg_atTop_nhds_zero.comp h1
    simpa using tendsto_const_nhds.sub h2

/-- finite measures on the positive half line are determined by 1 - Laplace -/
lemma e2_laplace {α β : Measure ℝ} [IsFiniteMeasure α] [IsFiniteMeasure β]
    (hα : ∀ᵐ x ∂α, 0 < x) (hβ : ∀ᵐ x ∂β, 0 < x)
    (h : ∀ s : ℝ, 0 < s → ∫ x, (1 - Real.exp (-(s*x))) ∂α = ∫ x, (1 - Real.exp (-(s*x))) ∂β) :
    α = β := by
  have hmass : ∫ _, (1:ℝ) ∂α = ∫ _, (1:ℝ) ∂β := by
    refine tendsto_nhds_unique (e2_tendsto hα) ((e2_tendsto hβ).congr fun n => ?_)
    exact (h _ (by positivity)).symm
  have hL : ∀ n : ℕ, ∫ x, Real.exp (-((n:ℝ)*x)) ∂α = ∫ x, Real.exp (-((n:ℝ)*x)) ∂β := by
    intro n
    rcases Nat.eq_zero_or_pos n with h0 | h0
    · subst h0
      simpa using hmass
    · have h1 := h n (Nat.cast_pos.2 h0)
      rw [integral_sub (integrable_const _) (e2_exp_int hα (Nat.cast_nonneg n)),
        integral_sub (integrable_const _) (e2_exp_int hβ (Nat.cast_nonneg n))] at h1
      linarith
  have hf : Continuous (fun x : ℝ => Real.exp (-x)) := by fun_prop
  have e : MeasurableEmbedding (fun x : ℝ => Real.exp (-x)) :=
    hf.measurableEmbedding (fun x y hxy => neg_injective (Real.exp_injective hxy))
  refine e.map_injective ?_
  have hsupp : ∀ (ρ : Measure ℝ), (∀ᵐ x ∂ρ, 0 < x) →
      ∀ᵐ y ∂(ρ.map (fun x : ℝ => Real.exp (-x))), y ∈ Icc (0:ℝ) 1 := by
    intro ρ hρ
    rw [e.ae_map_iff]
    filter_upwards [hρ] with x hx
    refine ⟨(Real.exp_pos _).le, ?_⟩
    rw [Real.exp_le_one_iff]
    linarith
  refine e2_moments (hsupp α hα) (hsupp β hβ) fun n => ?_
  have hpow : ∀ (x : ℝ), Real.exp (-x) ^ n = Real.exp (-((n:ℝ)*x)) := by
    intro x
    rw [← Real.exp_nat_mul, mul_neg]
  rw [e.integral_map, e.integral_map]
  simp only [hpow]
  exact hL n

theorem Bf_injective {μ ν : Measure ℝ} [IsFiniteMeasure μ] [IsFiniteMeasure ν]
    (hμ : ∀ᵐ x ∂μ, 0 < x) (hν : ∀ᵐ x ∂ν, 0 < x)
    (iμ : Integrable (fun x => (Real.sqrt x)⁻¹) μ) (iν : Integrable (fun x => (Real.sqrt x)⁻¹) ν)
    (jμ : Integrable (fun x => Real.sqrt x) μ) (jν : Integrable (fun x => Real.sqrt x) ν)
    (h : ∀ s, 0 < s → Bf μ s = Bf ν s) : μ = ν := by
  set f : ℝ → ℝ≥0∞ := fun x => ENNReal.ofReal (Real.sqrt x)⁻¹ with hf
  set g : ℝ → ℝ≥0∞ := fun x => ENNReal.ofReal (Real.sqrt x) with hg
  have mf : Measurable f := (Real.continuous_sqrt.measurable.inv).ennreal_ofReal
  have mg : Measurable g := Real.continuous_sqrt.measurable.ennreal_ofReal
  have : IsFiniteMeasure (μ.withDensity f) := isFiniteMeasure_withDensity_ofReal iμ.2
  have : IsFiniteMeasure (ν.withDensity f) := isFiniteMeasure_withDensity_ofReal iν.2
  have tr : ∀ (ρ : Measure ℝ) (s : ℝ),
      ∫ x, (1 - Real.exp (-(s*x))) ∂(ρ.withDensity f) = Bf ρ s := by
    intro ρ s
    rw [integral_withDensity_eq_integral_toReal_smul mf
      (Eventually.of_forall fun x => ENNReal.ofReal_lt_top)]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    simp only [hf, ENNReal.toReal_ofReal (inv_nonneg.2 (Real.sqrt_nonneg x)), smul_eq_mul]
    ring
  have back : ∀ (ρ : Measure ℝ), (∀ᵐ x ∂ρ, 0 < x) → (ρ.withDensity f).withDensity g = ρ := by
    intro ρ hρ
    rw [← withDensity_mul ρ mf mg]
    conv_rhs => rw [← withDensity_one (μ := ρ)]
    refine withDensity_congr_ae ?_
    filter_upwards [hρ] with x hx
    have hs : 0 < Real.sqrt x := Real.sqrt_pos.2 hx
    simp only [Pi.mul_apply, Pi.one_apply, hf, hg]
    rw [← ENNReal.ofReal_mul (inv_nonneg.2 hs.le), inv_mul_cancel₀ hs.ne', ENNReal.ofReal_one]
  have hab : μ.withDensity f = ν.withDensity f := by
    refine e2_laplace ((withDensity_absolutelyContinuous μ f).ae_le hμ)
      ((withDensity_absolutelyContinuous ν f).ae_le hν) fun s hs => ?_
    rw [tr, tr]
    exact h s hs
  rw [← back μ hμ, ← back ν hν, hab]

end Smol
end ModuleDilate

section ModuleRegular
open MeasureTheory Set Filter Real
open scoped Topology
namespace Smol
noncomputable section

lemma f1_exp_le_one {s x : ℝ} (hs : 0 ≤ s) (hx : 0 ≤ x) : Real.exp (-(s*x)) ≤ 1 :=
  Real.exp_le_one_iff.2 (by have := mul_nonneg hs hx; linarith)

lemma f1_one_sub_exp (z : ℝ) (hz : 0 ≤ z) : 0 ≤ 1 - Real.exp (-z) ∧ 1 - Real.exp (-z) ≤ z := by
  have h1 : Real.exp (-z) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
  have h2 := Real.add_one_le_exp (-z)
  constructor <;> linarith

lemma f1_taylor (z : ℝ) (hz : 0 ≤ z) : |1 - Real.exp (-z) - z| ≤ z^2/2 := by
  have h1 := (f1_one_sub_exp z hz).2
  have hq : 1 + z + z^2/2 ≤ Real.exp z := Real.quadratic_le_exp_of_nonneg hz
  have h2 : Real.exp (-z) ≤ 1 - z + z^2/2 := by
    rw [Real.exp_neg]
    have hpos : (0:ℝ) < 1 + z + z^2/2 := by positivity
    refine le_trans (inv_anti₀ hpos hq) ?_
    rw [inv_eq_one_div, div_le_iff₀ hpos]
    nlinarith [sq_nonneg (z^2)]
  rw [abs_le]
  constructor <;> nlinarith [sq_nonneg z]

lemma f1_z_exp (z : ℝ) : z * Real.exp (-z) ≤ 1 := by
  have h2 := Real.add_one_le_exp z
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_one (Real.exp_pos z)]
  linarith

lemma f1_z2_exp (z : ℝ) (hz : 0 ≤ z) : z^2 * Real.exp (-z) ≤ 1 := by
  have hq : 1 + z + z^2/2 ≤ Real.exp z := Real.quadratic_le_exp_of_nonneg hz
  have h3 : z^2 ≤ Real.exp z := by
    have hh : 0 ≤ z/2 := by linarith
    have hq2 : 1 + z/2 + (z/2)^2/2 ≤ Real.exp (z/2) := Real.quadratic_le_exp_of_nonneg hh
    have h4 : z ≤ Real.exp (z/2) := by nlinarith [sq_nonneg (z/2 - 2)]
    have h5 : Real.exp z = Real.exp (z/2) * Real.exp (z/2) := by
      rw [← Real.exp_add]; ring_nf
    rw [h5, sq]
    exact mul_le_mul h4 h4 hz (Real.exp_pos _).le
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_one (Real.exp_pos z)]
  exact h3

lemma f1_sqrt_inv {x : ℝ} (hx : 0 < x) : Real.sqrt x = x * (Real.sqrt x)⁻¹ := by
  have h := Real.mul_self_sqrt hx.le
  have h0 : Real.sqrt x ≠ 0 := (Real.sqrt_pos.2 hx).ne'
  calc Real.sqrt x = Real.sqrt x * Real.sqrt x * (Real.sqrt x)⁻¹ := by field_simp
    _ = x * (Real.sqrt x)⁻¹ := by rw [h]

section Single


lemma f1_Bint {ν : Measure ℝ} [IsFiniteMeasure ν] (iν : Integrable (fun x => (Real.sqrt x)⁻¹) ν) (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ} (hs : 0 ≤ s) :
    Integrable (fun x => (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹) ν := by
  refine iν.mono' (by fun_prop) ?_
  filter_upwards [hν] with x hx
  have h := f1_one_sub_exp (s*x) (mul_nonneg hs hx.le)
  have h0 : 0 ≤ (Real.sqrt x)⁻¹ := by positivity
  rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg h.1 h0)]
  have he := Real.exp_pos (-(s*x))
  nlinarith

lemma f1_Gint {ν : Measure ℝ} [IsFiniteMeasure ν] (jν : Integrable (fun x => Real.sqrt x) ν) (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ} (hs : 0 ≤ s) :
    Integrable (fun x => Real.exp (-(s*x)) * Real.sqrt x) ν := by
  refine jν.mono' (by fun_prop) ?_
  filter_upwards [hν] with x hx
  have h := f1_exp_le_one hs hx.le
  rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  exact mul_le_of_le_one_left (Real.sqrt_nonneg _) h

lemma f1_Hint {ν : Measure ℝ} [IsFiniteMeasure ν] (kν : Integrable (fun x => x * Real.sqrt x) ν) (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ} (hs : 0 ≤ s) :
    Integrable (fun x => Real.exp (-(s*x)) * (x * Real.sqrt x)) ν := by
  refine kν.mono' (by fun_prop) ?_
  filter_upwards [hν] with x hx
  have h := f1_exp_le_one hs hx.le
  have h0 : 0 ≤ x * Real.sqrt x := mul_nonneg hx.le (Real.sqrt_nonneg _)
  rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (Real.exp_pos _).le h0)]
  exact mul_le_of_le_one_left h0 h

lemma f1_dB {ν : Measure ℝ} [IsFiniteMeasure ν] (iν : Integrable (fun x => (Real.sqrt x)⁻¹) ν) (jν : Integrable (fun x => Real.sqrt x) ν)
    (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ} (hs : 0 < s) : HasDerivAt (Bf ν) (Gf ν s) s := by
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := ν) (x₀ := s) (s := Ioi 0)
    (F := fun t x => (1 - Real.exp (-(t*x))) * (Real.sqrt x)⁻¹)
    (F' := fun t x => Real.exp (-(t*x)) * Real.sqrt x) (bound := fun x => Real.sqrt x)
    (Ioi_mem_nhds hs) ?_ (f1_Bint iν hν hs.le) (by fun_prop) ?_ jν ?_).2
  · exact Eventually.of_forall (fun t => by fun_prop)
  · filter_upwards [hν] with x hx
    intro t ht
    have h := f1_exp_le_one (le_of_lt ht) hx.le
    rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    exact mul_le_of_le_one_left (Real.sqrt_nonneg _) h
  · filter_upwards [hν] with x hx
    intro t _
    have h1 : HasDerivAt (fun t : ℝ => -(t*x)) (-(1*x)) t := ((hasDerivAt_id t).mul_const x).neg
    have h2 := (h1.exp.const_sub 1).mul_const (Real.sqrt x)⁻¹
    refine h2.congr_deriv ?_
    have e := f1_sqrt_inv hx; generalize (Real.sqrt x)⁻¹ = c at e ⊢; rw [e]; ring

lemma f1_dG {ν : Measure ℝ} [IsFiniteMeasure ν] (jν : Integrable (fun x => Real.sqrt x) ν) (kν : Integrable (fun x => x * Real.sqrt x) ν)
    (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ} (hs : 0 < s) :
    HasDerivAt (Gf ν) (-∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂ν) s := by
  have h := (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := ν) (x₀ := s) (s := Ioi 0)
    (F := fun t x => Real.exp (-(t*x)) * Real.sqrt x)
    (F' := fun t x => -(Real.exp (-(t*x)) * (x * Real.sqrt x))) (bound := fun x => x * Real.sqrt x)
    (Ioi_mem_nhds hs) ?_ (f1_Gint jν hν hs.le) (by fun_prop) ?_ kν ?_).2
  · rw [integral_neg] at h; exact h
  · exact Eventually.of_forall (fun t => by fun_prop)
  · filter_upwards [hν] with x hx
    intro t ht
    have h := f1_exp_le_one (le_of_lt ht) hx.le
    have h0 : 0 ≤ x * Real.sqrt x := mul_nonneg hx.le (Real.sqrt_nonneg _)
    rw [norm_neg, Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (Real.exp_pos _).le h0)]
    exact mul_le_of_le_one_left h0 h
  · filter_upwards [hν] with x _
    intro t _
    have h1 : HasDerivAt (fun t : ℝ => -(t*x)) (-(1*x)) t := ((hasDerivAt_id t).mul_const x).neg
    have h2 := h1.exp.mul_const (Real.sqrt x)
    refine h2.congr_deriv ?_
    ring

lemma f1_Ebound {z : ℝ} (hz : 0 ≤ z) : |1 - (1 + z) * Real.exp (-z)| ≤ 1 := by
  have h1 : (1+z) * Real.exp (-z) ≤ 1 := by
    have h2 := Real.add_one_le_exp z
    rw [Real.exp_neg, ← div_eq_mul_inv, div_le_one (Real.exp_pos z)]
    linarith
  have h3 : 0 ≤ (1+z) * Real.exp (-z) := by positivity
  rw [abs_le]; constructor <;> linarith

lemma f1_Eint {ν : Measure ℝ} [IsFiniteMeasure ν] (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ} (hs : 0 ≤ s) :
    Integrable (fun x => 1 - (1 + s*x) * Real.exp (-(s*x))) ν := by
  refine (integrable_const (1:ℝ)).mono' (by fun_prop) ?_
  filter_upwards [hν] with x hx
  exact f1_Ebound (mul_nonneg hs hx.le)

lemma f1_Econt {ν : Measure ℝ} [IsFiniteMeasure ν] (hν : ∀ᵐ x ∂ν, 0 < x) : ContinuousOn (Ef ν) (Ioi 0) := by
  refine continuousOn_of_dominated (bound := fun _ => (1:ℝ)) (fun t _ => by fun_prop) ?_
    (integrable_const _) ?_
  · intro t ht
    filter_upwards [hν] with x hx
    exact f1_Ebound (mul_nonneg (le_of_lt ht) hx.le)
  · exact Eventually.of_forall (fun x => by fun_prop)

end Single

/-- Fubini between an integral over a set of r and the measure. -/
lemma f1_swap {ν : Measure ℝ} [IsFiniteMeasure ν] (hν : ∀ᵐ x ∂ν, 0 < x) {S : Set ℝ}
    (hS : MeasurableSet S) (F : ℝ → ℝ → ℝ) (hF : Measurable (Function.uncurry F)) (a b : ℝ → ℝ)
    (ha : IntegrableOn a S) (hb : Integrable b ν) (bd : ∀ r ∈ S, ∀ x, 0 < x → |F r x| ≤ a r * b x) :
    Integrable (fun x => ∫ r in S, F r x) ν ∧ IntegrableOn (fun r => ∫ x, F r x ∂ν) S ∧
      ∫ x, (∫ r in S, F r x) ∂ν = ∫ r in S, ∫ x, F r x ∂ν := by
  have hp : Integrable (Function.uncurry F) ((volume.restrict S).prod ν) := by
    refine (ha.mul_prod hb).mono' hF.aestronglyMeasurable ?_
    have h1 : ∀ᵐ z ∂((volume.restrict S).prod ν), z.1 ∈ S :=
      Measure.quasiMeasurePreserving_fst.ae (ae_restrict_mem hS)
    have h2 : ∀ᵐ z ∂((volume.restrict S).prod ν), 0 < z.2 :=
      Measure.quasiMeasurePreserving_snd.ae hν
    filter_upwards [h1, h2] with z hz1 hz2
    exact bd z.1 hz1 z.2 hz2
  exact ⟨hp.integral_prod_right, hp.integral_prod_left, (integral_integral_swap hp).symm⟩

lemma f1_ker_le {r : ℝ} (hr : 1 < r) :
    |ker r| ≤ 3/2 * (r-1)^(-(5/2):ℝ) + (r-1)^(-(3/2):ℝ) + r^(-(3/2):ℝ) := by
  have h0 : 0 < r - 1 := by linarith
  have e : (r-1)^(-(3/2):ℝ) = (r-1)^(-(5/2):ℝ) * (r-1) := by
    conv_rhs => arg 2; rw [← Real.rpow_one (r-1)]
    rw [← Real.rpow_add h0]; norm_num
  have h1 : 0 ≤ (r-1)^(-(5/2):ℝ) := Real.rpow_nonneg h0.le _
  have h2 : 0 ≤ r^(-(3/2):ℝ) := Real.rpow_nonneg (by linarith) _
  have h3 : 0 ≤ (r-1)^(-(3/2):ℝ) := Real.rpow_nonneg h0.le _
  have hk : ker r = 3/2 * (r-1)^(-(5/2):ℝ) - (r-1)^(-(3/2):ℝ) + r^(-(3/2):ℝ) := by
    unfold ker; rw [e]; ring
  rw [hk, abs_le]
  constructor <;> linarith

lemma f1_ker_int {h : ℝ} (hh : 0 < h) : IntegrableOn ker (Ioi (1+h)) := by
  have shift : ∀ p : ℝ, p < -1 → IntegrableOn (fun r : ℝ => (r-1)^p) (Ioi (1+h)) := by
    intro p hp
    have h1 : IntegrableOn (fun t : ℝ => t^p) (Ioi h) := integrableOn_Ioi_rpow_of_lt hp hh
    have h2 := (MeasurePreserving.integrableOn_comp_preimage
      (measurePreserving_sub_right (volume : Measure ℝ) 1)
      (MeasurableEquiv.subRight (1:ℝ)).measurableEmbedding (f := fun t : ℝ => t^p) (s := Ioi h)).2 h1
    have e : (fun x : ℝ => x - 1) ⁻¹' Ioi h = Ioi (1+h) := by
      ext x; simp only [mem_preimage, mem_Ioi]; constructor <;> intro <;> linarith
    rw [e] at h2
    exact h2
  have h3 : IntegrableOn (fun r : ℝ => r^(-(3/2):ℝ)) (Ioi (1+h)) :=
    integrableOn_Ioi_rpow_of_lt (by norm_num) (by linarith)
  have hsum : IntegrableOn (fun r : ℝ => 3/2 * (r-1)^(-(5/2):ℝ) + (r-1)^(-(3/2):ℝ) + r^(-(3/2):ℝ))
      (Ioi (1+h)) :=
    (((shift _ (by norm_num)).const_mul (3/2)).add (shift _ (by norm_num))).add h3
  refine hsum.mono' (by unfold ker; fun_prop) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
  have : 1 < r := by have := mem_Ioi.1 hr; linarith
  exact f1_ker_le this

lemma f1_ker_near {r : ℝ} (hr : 1 < r) (hr2 : r < 2) :
    |ker r| * (r-1)^2 ≤ 4 * (r-1)^(-(1/2):ℝ) := by
  have h0 : 0 < r - 1 := by linarith
  have h1 : r - 1 ≤ 1 := by linarith
  have e : ∀ p : ℝ, (r-1)^p * (r-1)^2 = (r-1)^(p+2) := by
    intro p
    rw [Real.rpow_add h0, Real.rpow_two]
  have hle : ∀ p : ℝ, -(1/2) ≤ p → (r-1)^p ≤ (r-1)^(-(1/2):ℝ) := fun p hp =>
    Real.rpow_le_rpow_of_exponent_ge h0 h1 hp
  have hk : r^(-(3/2):ℝ) ≤ 1 := Real.rpow_le_one_of_one_le_of_nonpos (by linarith) (by norm_num)
  have h2 := mul_le_mul_of_nonneg_right (f1_ker_le hr) (sq_nonneg (r-1))
  have h3 : r^(-(3/2):ℝ) * (r-1)^2 ≤ (r-1)^2 := by
    have := mul_le_mul_of_nonneg_right hk (sq_nonneg (r-1)); linarith
  have h4 : (r-1)^2 ≤ (r-1)^(-(1/2):ℝ) := by
    rw [← Real.rpow_two]; exact hle 2 (by norm_num)
  have h5 := e (-(5/2))
  have h6 := e (-(3/2))
  have h7 := hle (-(5/2)+2) (by norm_num)
  have h8 := hle (-(3/2)+2) (by norm_num)
  have h9 : 0 ≤ (r-1)^(-(1/2):ℝ) := Real.rpow_nonneg h0.le _
  nlinarith

section Single


/-- The kernel identity for a single measure, with all the integrability needed to subtract. -/
lemma f1_reg {ν : Measure ℝ} [IsFiniteMeasure ν] (iν : Integrable (fun x => (Real.sqrt x)⁻¹) ν) (jν : Integrable (fun x => Real.sqrt x) ν)
    (hν : ∀ᵐ x ∂ν, 0 < x) {s h : ℝ} (hs : 0 < s) (hh : 0 < h) (h1 : h < 1)
    (hphi : ∀ y, 0 < y → Real.sqrt y * (1 - (1+y) * Real.exp (-y)) =
      Cst * Reg h (fun r => 1 - Real.exp (-(r*y))) (y * Real.exp (-y))) :
    Real.sqrt s * Ef ν s = Cst * Reg h (fun r => Bf ν (r*s)) (s * Gf ν s) ∧
    IntegrableOn (fun r => r^(-(3/2):ℝ) * Bf ν (r*s)) (Ioo 0 1) ∧
    IntegrableOn (fun r => ker r * Bf ν (r*s)) (Ioi (1+h)) ∧
    IntegrableOn (fun r => ker r * (Bf ν (r*s) - Bf ν (1*s) - (r-1) * (s * Gf ν s))) (Ioo 1 (1+h)) := by
  obtain ⟨f, hf⟩ : ∃ f : ℝ → ℝ → ℝ, f = fun r x => (1 - Real.exp (-(r*(s*x)))) * (Real.sqrt x)⁻¹ :=
    ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g : ℝ → ℝ, g = fun x => s * (Real.exp (-(s*x)) * Real.sqrt x) := ⟨_, rfl⟩
  have hBf : ∀ r, ∫ x, f r x ∂ν = Bf ν (r*s) := by
    intro r; subst hf; unfold Bf; simp only [mul_assoc]
  have hGf : ∫ x, g x ∂ν = s * Gf ν s := by
    subst hg; unfold Gf; rw [integral_const_mul]
  have hfint : ∀ r, 0 ≤ r → Integrable (f r) ν := by
    intro r hr
    have := f1_Bint iν hν (s := r*s) (mul_nonneg hr hs.le)
    subst hf; simp only [mul_assoc] at this; exact this
  have hgint : Integrable g ν := by subst hg; exact (f1_Gint jν hν hs.le).const_mul s
  have hfabs : ∀ r, 0 ≤ r → ∀ x, 0 < x → 0 ≤ f r x ∧ f r x ≤ (Real.sqrt x)⁻¹ ∧
      f r x ≤ r * s * Real.sqrt x := by
    intro r hr x hx
    subst hf
    have h := f1_one_sub_exp (r*(s*x)) (mul_nonneg hr (mul_nonneg hs.le hx.le))
    have h0 : 0 ≤ (Real.sqrt x)⁻¹ := by positivity
    have he := Real.exp_pos (-(r*(s*x)))
    refine ⟨mul_nonneg h.1 h0, ?_, ?_⟩
    · exact mul_le_of_le_one_left h0 (by linarith)
    · have := mul_le_mul_of_nonneg_right h.2 h0
      refine this.trans (le_of_eq ?_)
      have e := f1_sqrt_inv hx; generalize (Real.sqrt x)⁻¹ = c at e ⊢; rw [e]; ring
  -- first piece
  have A := f1_swap hν (S := Ioo (0:ℝ) 1) measurableSet_Ioo (fun r x => r^(-(3/2):ℝ) * f r x)
    (by subst hf; unfold Function.uncurry; fun_prop) (fun r => r^(-(1/2):ℝ) * s) (fun x => Real.sqrt x)
    (by
      have : IntegrableOn (fun r : ℝ => r^(-(1/2):ℝ)) (Ioo 0 1) :=
        (intervalIntegral.integrableOn_Ioo_rpow_iff one_pos).2 (by norm_num)
      exact this.mul_const s) jν
    (by
      intro r hr x hx
      have h := hfabs r hr.1.le x hx
      have hp : 0 ≤ r^(-(3/2):ℝ) := Real.rpow_nonneg hr.1.le _
      rw [abs_of_nonneg (mul_nonneg hp h.1)]
      refine (mul_le_mul_of_nonneg_left h.2.2 hp).trans (le_of_eq ?_)
      have e : r^(-(1/2):ℝ) = r^(-(3/2):ℝ) * r := by
        conv_rhs => arg 2; rw [← Real.rpow_one r]
        rw [← Real.rpow_add hr.1]; norm_num
      rw [e]; ring)
  -- tail piece
  have B := f1_swap hν (S := Ioi (1+h)) measurableSet_Ioi (fun r x => ker r * f r x)
    (by subst hf; unfold Function.uncurry ker; fun_prop) (fun r => |ker r|) (fun x => (Real.sqrt x)⁻¹)
    (f1_ker_int hh).abs iν
    (by
      intro r hr x hx
      have hr0 : 0 ≤ r := by have := mem_Ioi.1 hr; linarith
      have h := hfabs r hr0 x hx
      rw [abs_mul, abs_of_nonneg h.1]
      exact mul_le_mul_of_nonneg_left h.2.1 (abs_nonneg _))
  -- middle piece
  have C := f1_swap hν (S := Ioo (1:ℝ) (1+h)) measurableSet_Ioo
    (fun r x => ker r * (f r x - f 1 x - (r-1) * g x))
    (by subst hf; subst hg; unfold Function.uncurry ker; fun_prop)
    (fun r => 4 * (r-1)^(-(1/2):ℝ)) (fun x => (Real.sqrt x)⁻¹)
    (by
      have h2 : IntervalIntegrable (fun r : ℝ => (r-1)^(-(1/2):ℝ)) volume (0+1) (h+1) :=
        (intervalIntegral.intervalIntegrable_rpow' (a := 0) (b := h) (by norm_num)).comp_sub_right 1
      rw [zero_add, add_comm h 1] at h2
      have h3 := (intervalIntegrable_iff_integrableOn_Ioo_of_le (by linarith)).1 h2
      exact h3.const_mul 4) iν
    (by
      intro r hr x hx
      have hr1 : 1 < r := hr.1
      have hr2 : r < 2 := by have := hr.2; linarith
      have h0 : 0 ≤ (Real.sqrt x)⁻¹ := by positivity
      have hz : 0 ≤ (r-1)*(s*x) := mul_nonneg (by linarith) (mul_nonneg hs.le hx.le)
      have e : f r x - f 1 x - (r-1) * g x =
          -(Real.exp (-(s*x)) * (1 - Real.exp (-((r-1)*(s*x))) - (r-1)*(s*x)) * -1 *
            (Real.sqrt x)⁻¹) := by
        subst hf; subst hg
        have e1 : Real.exp (-(r*(s*x))) = Real.exp (-(s*x)) * Real.exp (-((r-1)*(s*x))) := by
          rw [← Real.exp_add]; ring_nf
        simp only [one_mul]
        rw [e1]; have e := f1_sqrt_inv hx; generalize (Real.sqrt x)⁻¹ = c at e ⊢; rw [e]; ring
      have hb : |f r x - f 1 x - (r-1) * g x| ≤ (r-1)^2 * (Real.sqrt x)⁻¹ := by
        rw [e, abs_neg, abs_mul, abs_mul, abs_mul, abs_neg, abs_one, mul_one,
          abs_of_pos (Real.exp_pos _), abs_of_nonneg h0]
        refine mul_le_mul_of_nonneg_right ?_ h0
        have t := mul_le_mul_of_nonneg_left (f1_taylor _ hz) (Real.exp_pos (-(s*x))).le
        refine t.trans ?_
        have z2 := f1_z2_exp (s*x) (mul_nonneg hs.le hx.le)
        have z3 := mul_le_mul_of_nonneg_left z2 (sq_nonneg (r-1))
        nlinarith [sq_nonneg (r-1)]
      rw [abs_mul]
      refine (mul_le_mul_of_nonneg_left hb (abs_nonneg _)).trans ?_
      rw [← mul_assoc]
      exact mul_le_mul_of_nonneg_right (f1_ker_near hr1 hr2) h0)
  have eA : ∀ r, ∫ x, r^(-(3/2):ℝ) * f r x ∂ν = r^(-(3/2):ℝ) * Bf ν (r*s) := by
    intro r; rw [integral_const_mul, hBf]
  have eB : ∀ r, ∫ x, ker r * f r x ∂ν = ker r * Bf ν (r*s) := by
    intro r; rw [integral_const_mul, hBf]
  have eC : ∀ r ∈ Ioo (1:ℝ) (1+h), ∫ x, ker r * (f r x - f 1 x - (r-1) * g x) ∂ν
      = ker r * (Bf ν (r*s) - Bf ν (1*s) - (r-1) * (s * Gf ν s)) := by
    intro r hr
    have hr0 : 0 ≤ r := by have := hr.1; linarith
    have i1 := hfint r hr0
    have i2 := hfint 1 zero_le_one
    have i3 : Integrable (fun x => (r-1) * g x) ν := hgint.const_mul _
    have i4 : Integrable (fun x => f r x - f 1 x) ν := i1.sub i2
    rw [integral_const_mul, integral_sub i4 i3, integral_sub i1 i2, integral_const_mul,
      hBf, hBf, hGf]
  have A2 : IntegrableOn (fun r => r^(-(3/2):ℝ) * Bf ν (r*s)) (Ioo 0 1) := by
    have := A.2.1; simp only [eA] at this; exact this
  have B2 : IntegrableOn (fun r => ker r * Bf ν (r*s)) (Ioi (1+h)) := by
    have := B.2.1; simp only [eB] at this; exact this
  have C2 : IntegrableOn (fun r => ker r * (Bf ν (r*s) - Bf ν (1*s) - (r-1) * (s * Gf ν s)))
      (Ioo 1 (1+h)) :=
    C.2.1.congr_fun eC measurableSet_Ioo
  refine ⟨?_, A2, B2, C2⟩
  have hpt : ∀ᵐ x ∂ν, Real.sqrt s * (1 - (1 + s*x) * Real.exp (-(s*x))) =
      Cst * ((∫ r in Ioo (0:ℝ) 1, r^(-(3/2):ℝ) * f r x) + (∫ r in Ioi (1+h), ker r * f r x)
        + (∫ r in Ioo (1:ℝ) (1+h), ker r * (f r x - f 1 x - (r-1) * g x))
        + regA h * f 1 x + regB h * g x) := by
    filter_upwards [hν] with x hx
    have hsx : 0 < s * x := mul_pos hs hx
    have h0 : Real.sqrt x ≠ 0 := (Real.sqrt_pos.2 hx).ne'
    have p := hphi (s*x) hsx
    rw [Real.sqrt_mul hs.le] at p
    have p2 := congrArg (fun t => t * (Real.sqrt x)⁻¹) p
    have l : Real.sqrt s * Real.sqrt x * (1 - (1 + s*x) * Real.exp (-(s*x))) * (Real.sqrt x)⁻¹
        = Real.sqrt s * (1 - (1 + s*x) * Real.exp (-(s*x))) := by
      field_simp
    have eg : s * x * Real.exp (-(s*x)) * (Real.sqrt x)⁻¹ = g x := by
      subst hg; dsimp only; have e := f1_sqrt_inv hx; generalize (Real.sqrt x)⁻¹ = c at e ⊢; rw [e]; ring
    have ef : ∀ r, (1 - Real.exp (-(r*(s*x)))) * (Real.sqrt x)⁻¹ = f r x := by
      intro r; subst hf; rfl
    have i1 : (∫ r in Ioo (0:ℝ) 1, r^(-(3/2):ℝ) * f r x)
        = (∫ r in Ioo (0:ℝ) 1, r^(-(3/2):ℝ) * (1 - Real.exp (-(r*(s*x))))) * (Real.sqrt x)⁻¹ := by
      rw [← integral_mul_const]
      exact integral_congr_ae (Eventually.of_forall (fun r => by dsimp only; rw [← ef]; ring))
    have i2 : (∫ r in Ioi (1+h), ker r * f r x)
        = (∫ r in Ioi (1+h), ker r * (1 - Real.exp (-(r*(s*x))))) * (Real.sqrt x)⁻¹ := by
      rw [← integral_mul_const]
      exact integral_congr_ae (Eventually.of_forall (fun r => by dsimp only; rw [← ef]; ring))
    have i3 : (∫ r in Ioo (1:ℝ) (1+h), ker r * (f r x - f 1 x - (r-1) * g x))
        = (∫ r in Ioo (1:ℝ) (1+h), ker r * ((1 - Real.exp (-(r*(s*x))))
            - (1 - Real.exp (-(1*(s*x)))) - (r-1) * (s * x * Real.exp (-(s*x))))) *
              (Real.sqrt x)⁻¹ := by
      rw [← integral_mul_const]
      exact integral_congr_ae (Eventually.of_forall
        (fun r => by dsimp only; rw [← ef, ← ef, ← eg]; ring))
    rw [l] at p2
    rw [p2, i1, i2, i3, ← ef 1, ← eg]
    unfold Reg
    ring
  have I1 := A.1
  have I2 := B.1
  have I3 := C.1
  have I4 : Integrable (fun x => regA h * f 1 x) ν := (hfint 1 zero_le_one).const_mul _
  have I5 : Integrable (fun x => regB h * g x) ν := hgint.const_mul _
  have J2 := I1.add I2
  have J3 := J2.add I3
  have J4 := J3.add I4
  simp only [Pi.add_def] at J2 J3 J4
  have hE : Real.sqrt s * Ef ν s = ∫ x, Real.sqrt s * (1 - (1 + s*x) * Real.exp (-(s*x))) ∂ν := by
    unfold Ef; rw [integral_const_mul]
  rw [hE, integral_congr_ae hpt, integral_const_mul, integral_add J4 I5, integral_add J3 I4,
    integral_add J2 I3, integral_add I1 I2, A.2.2, B.2.2, C.2.2, integral_const_mul,
    integral_const_mul, hBf, hGf]
  unfold Reg
  simp only [eA, eB]
  rw [setIntegral_congr_fun measurableSet_Ioo eC]

lemma f1_Bf_abs {ν : Measure ℝ} [IsFiniteMeasure ν] (iν : Integrable (fun x => (Real.sqrt x)⁻¹) ν) (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ}
    (hs : 0 ≤ s) : |Bf ν s| ≤ mInv ν := by
  have h : ‖Bf ν s‖ ≤ ∫ x, (Real.sqrt x)⁻¹ ∂ν := by
    refine norm_integral_le_of_norm_le iν ?_
    filter_upwards [hν] with x hx
    have h := f1_one_sub_exp (s*x) (mul_nonneg hs hx.le)
    have h0 : 0 ≤ (Real.sqrt x)⁻¹ := by positivity
    rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg h.1 h0)]
    exact mul_le_of_le_one_left h0 (by have := Real.exp_pos (-(s*x)); linarith)
  exact h

lemma f1_Bf_taylor {ν : Measure ℝ} [IsFiniteMeasure ν] (iν : Integrable (fun x => (Real.sqrt x)⁻¹) ν)
    (jν : Integrable (fun x => Real.sqrt x) ν) (kν : Integrable (fun x => x * Real.sqrt x) ν)
    (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ} (hs : 0 ≤ s) :
    |Bf ν s - s * mHalf ν| ≤ s^2 * ∫ x, x * Real.sqrt x ∂ν := by
  have i1 := f1_Bint iν hν hs
  have i2 : Integrable (fun x => s * Real.sqrt x) ν := jν.const_mul s
  have e : Bf ν s - s * mHalf ν
      = ∫ x, ((1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ - s * Real.sqrt x) ∂ν := by
    unfold Bf mHalf
    rw [integral_sub i1 i2, integral_const_mul]
  have h : ‖Bf ν s - s * mHalf ν‖ ≤ ∫ x, s^2 * (x * Real.sqrt x) ∂ν := by
    rw [e]
    refine norm_integral_le_of_norm_le (kν.const_mul _) ?_
    filter_upwards [hν] with x hx
    have t := f1_taylor (s*x) (mul_nonneg hs hx.le)
    have h0 : 0 ≤ (Real.sqrt x)⁻¹ := by positivity
    have e2 : (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ - s * Real.sqrt x
        = (1 - Real.exp (-(s*x)) - s*x) * (Real.sqrt x)⁻¹ := by
      have e := f1_sqrt_inv hx; generalize (Real.sqrt x)⁻¹ = c at e ⊢; rw [e]; ring
    rw [e2, Real.norm_eq_abs, abs_mul, abs_of_nonneg h0]
    refine (mul_le_mul_of_nonneg_right t h0).trans ?_
    have e3 : (s*x)^2/2 * (Real.sqrt x)⁻¹ = s^2 * (x * Real.sqrt x) / 2 := by
      have e := f1_sqrt_inv hx; generalize (Real.sqrt x)⁻¹ = c at e ⊢; rw [e]; ring
    rw [e3]
    have : 0 ≤ s^2 * (x * Real.sqrt x) :=
      mul_nonneg (sq_nonneg _) (mul_nonneg hx.le (Real.sqrt_nonneg _))
    linarith
  rw [integral_const_mul] at h
  exact h

lemma f1_Gf_taylor {ν : Measure ℝ} [IsFiniteMeasure ν] (jν : Integrable (fun x => Real.sqrt x) ν)
    (kν : Integrable (fun x => x * Real.sqrt x) ν) (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ} (hs : 0 ≤ s) :
    |Gf ν s - mHalf ν| ≤ s * ∫ x, x * Real.sqrt x ∂ν := by
  have i1 := f1_Gint jν hν hs
  have e : Gf ν s - mHalf ν = ∫ x, (Real.exp (-(s*x)) * Real.sqrt x - Real.sqrt x) ∂ν := by
    unfold Gf mHalf; rw [integral_sub i1 jν]
  have h : ‖Gf ν s - mHalf ν‖ ≤ ∫ x, s * (x * Real.sqrt x) ∂ν := by
    rw [e]
    refine norm_integral_le_of_norm_le (kν.const_mul _) ?_
    filter_upwards [hν] with x hx
    have t := f1_one_sub_exp (s*x) (mul_nonneg hs hx.le)
    have e2 : Real.exp (-(s*x)) * Real.sqrt x - Real.sqrt x
        = -((1 - Real.exp (-(s*x))) * Real.sqrt x) := by ring
    rw [e2, norm_neg, Real.norm_eq_abs, abs_of_nonneg (mul_nonneg t.1 (Real.sqrt_nonneg _))]
    refine (mul_le_mul_of_nonneg_right t.2 (Real.sqrt_nonneg _)).trans (le_of_eq ?_)
    ring
  rw [integral_const_mul] at h
  exact h

lemma f1_sGf {ν : Measure ℝ} [IsFiniteMeasure ν] (iν : Integrable (fun x => (Real.sqrt x)⁻¹) ν) (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ}
    (hs : 0 ≤ s) : |s * Gf ν s| ≤ mInv ν := by
  have h : ‖∫ x, s * (Real.exp (-(s*x)) * Real.sqrt x) ∂ν‖ ≤ ∫ x, (Real.sqrt x)⁻¹ ∂ν := by
    refine norm_integral_le_of_norm_le iν ?_
    filter_upwards [hν] with x hx
    have h0 : 0 ≤ (Real.sqrt x)⁻¹ := by positivity
    have e : s * (Real.exp (-(s*x)) * Real.sqrt x)
        = (s*x * Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ := by
      have e := f1_sqrt_inv hx; generalize (Real.sqrt x)⁻¹ = c at e ⊢; rw [e]; ring
    have hp : 0 ≤ s*x * Real.exp (-(s*x)) :=
      mul_nonneg (mul_nonneg hs hx.le) (Real.exp_pos _).le
    rw [e, Real.norm_eq_abs, abs_of_nonneg (mul_nonneg hp h0)]
    exact mul_le_of_le_one_left h0 (f1_z_exp _)
  rw [integral_const_mul] at h
  exact h

lemma f1_Hf_bounds {ν : Measure ℝ} [IsFiniteMeasure ν] (iν : Integrable (fun x => (Real.sqrt x)⁻¹) ν)
    (kν : Integrable (fun x => x * Real.sqrt x) ν) (hν : ∀ᵐ x ∂ν, 0 < x) {s : ℝ} (hs : 0 ≤ s) :
    |s^2 * ∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂ν| ≤ mInv ν ∧
    |s^2 * ∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂ν| ≤ s^2 * ∫ x, x * Real.sqrt x ∂ν := by
  constructor
  · have h : ‖∫ x, s^2 * (Real.exp (-(s*x)) * (x * Real.sqrt x)) ∂ν‖ ≤ ∫ x, (Real.sqrt x)⁻¹ ∂ν := by
      refine norm_integral_le_of_norm_le iν ?_
      filter_upwards [hν] with x hx
      have h0 : 0 ≤ (Real.sqrt x)⁻¹ := by positivity
      have e : s^2 * (Real.exp (-(s*x)) * (x * Real.sqrt x))
          = ((s*x)^2 * Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ := by
        have e := f1_sqrt_inv hx; generalize (Real.sqrt x)⁻¹ = c at e ⊢; rw [e]; ring
      have hp : 0 ≤ (s*x)^2 * Real.exp (-(s*x)) := mul_nonneg (sq_nonneg _) (Real.exp_pos _).le
      rw [e, Real.norm_eq_abs, abs_of_nonneg (mul_nonneg hp h0)]
      exact mul_le_of_le_one_left h0 (f1_z2_exp _ (mul_nonneg hs hx.le))
    rw [integral_const_mul] at h
    exact h
  · have h : ‖∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂ν‖ ≤ ∫ x, x * Real.sqrt x ∂ν := by
      refine norm_integral_le_of_norm_le kν ?_
      filter_upwards [hν] with x hx
      have h0 : 0 ≤ x * Real.sqrt x := mul_nonneg hx.le (Real.sqrt_nonneg _)
      rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (Real.exp_pos _).le h0)]
      exact mul_le_of_le_one_left h0 (f1_exp_le_one hs hx.le)
    rw [abs_mul, abs_of_nonneg (sq_nonneg s)]
    exact mul_le_mul_of_nonneg_left h (sq_nonneg s)

end Single

lemma f1_min {a s K : ℝ} (h1 : a ≤ K * s^2) (h2 : a ≤ K) (hK : 0 ≤ K) : a ≤ K * min (s^2) 1 := by
  rw [mul_min_of_nonneg _ _ hK, mul_one]
  exact le_min h1 h2

lemma f1_Reg_sub {h F1 G1 : ℝ} {F G : ℝ → ℝ}
    (a1 : IntegrableOn (fun r => r^(-(3/2):ℝ) * F r) (Ioo 0 1))
    (a2 : IntegrableOn (fun r => ker r * F r) (Ioi (1+h)))
    (a3 : IntegrableOn (fun r => ker r * (F r - F 1 - (r-1)*F1)) (Ioo 1 (1+h)))
    (b1 : IntegrableOn (fun r => r^(-(3/2):ℝ) * G r) (Ioo 0 1))
    (b2 : IntegrableOn (fun r => ker r * G r) (Ioi (1+h)))
    (b3 : IntegrableOn (fun r => ker r * (G r - G 1 - (r-1)*G1)) (Ioo 1 (1+h))) :
    Reg h (fun r => F r - G r) (F1 - G1) = Reg h F F1 - Reg h G G1 := by
  have e1 : (fun r : ℝ => r^(-(3/2):ℝ) * (F r - G r))
      = fun r => r^(-(3/2):ℝ) * F r - r^(-(3/2):ℝ) * G r := by funext r; ring
  have e2 : (fun r : ℝ => ker r * (F r - G r)) = fun r => ker r * F r - ker r * G r := by
    funext r; ring
  have e3 : (fun r : ℝ => ker r * ((F r - G r) - (F 1 - G 1) - (r-1)*(F1 - G1)))
      = fun r => ker r * (F r - F 1 - (r-1)*F1) - ker r * (G r - G 1 - (r-1)*G1) := by
    funext r; ring
  unfold Reg
  rw [e1, e2, e3, integral_sub a1 b1, integral_sub a2 b2, integral_sub a3 b3]
  ring

theorem difference_regular {μ ν : Measure ℝ} [IsFiniteMeasure μ] [IsFiniteMeasure ν]
    (hμ : ∀ᵐ x ∂μ, 0 < x) (hν : ∀ᵐ x ∂ν, 0 < x)
    (iμ : Integrable (fun x => (Real.sqrt x)⁻¹) μ) (iν : Integrable (fun x => (Real.sqrt x)⁻¹) ν)
    (jμ : Integrable (fun x => Real.sqrt x) μ) (jν : Integrable (fun x => Real.sqrt x) ν)
    (kμ : Integrable (fun x => x * Real.sqrt x) μ) (kν : Integrable (fun x => x * Real.sqrt x) ν)
    (hh : mHalf μ = mHalf ν)
    (hphi : ∀ h y, 0 < h → h < 1 → 0 < y → Real.sqrt y * (1 - (1+y) * Real.exp (-y)) =
      Cst * Reg h (fun r => 1 - Real.exp (-(r*y))) (y * Real.exp (-y))) :
    (∀ s, 0 < s → HasDerivAt (Bf μ) (Gf μ s) s) ∧ (∀ s, 0 < s → HasDerivAt (Bf ν) (Gf ν s) s) ∧
    ContinuousOn (fun s => Ef μ s - Ef ν s) (Ioi 0) ∧
    (∃ (e'' : ℝ → ℝ) (K : ℝ),
      (∀ s, 0 < s → HasDerivAt (fun s => Gf μ s - Gf ν s) (e'' s) s) ∧
      (∀ s, 0 < s → |Bf μ s - Bf ν s| ≤ K * min (s^2) 1) ∧
      (∀ s, 0 < s → |s * (Gf μ s - Gf ν s)| ≤ K * min (s^2) 1) ∧
      (∀ s, 0 < s → |s^2 * e'' s| ≤ K * min (s^2) 1)) ∧
    (∀ s, 0 < s → ∀ h, 0 < h → h < 1 → Real.sqrt s * (Ef μ s - Ef ν s) =
      Cst * Reg h (fun r => Bf μ (r*s) - Bf ν (r*s)) (s * (Gf μ s - Gf ν s))) := by
  have hk : ∀ (ρ : Measure ℝ), (∀ᵐ x ∂ρ, 0 < x) → 0 ≤ ∫ x, x * Real.sqrt x ∂ρ := by
    intro ρ hρ
    refine integral_nonneg_of_ae ?_
    filter_upwards [hρ] with x hx
    exact mul_nonneg hx.le (Real.sqrt_nonneg _)
  have hi : ∀ (ρ : Measure ℝ), 0 ≤ mInv ρ := fun ρ => integral_nonneg (fun x => by positivity)
  refine ⟨fun s hs => f1_dB iμ jμ hμ hs, fun s hs => f1_dB iν jν hν hs,
    (f1_Econt hμ).sub (f1_Econt hν), ?_, ?_⟩
  · have Tμ := hk μ hμ
    have Tν := hk ν hν
    have Iμ := hi μ
    have Iν := hi ν
    refine ⟨fun s => (-∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂μ)
        - (-∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂ν),
      (∫ x, x * Real.sqrt x ∂μ) + (∫ x, x * Real.sqrt x ∂ν) + mInv μ + mInv ν,
      fun s hs => (f1_dG jμ kμ hμ hs).sub (f1_dG jν kν hν hs), ?_, ?_, ?_⟩
    · intro s hs
      refine f1_min ?_ ?_ (by linarith)
      · have a := f1_Bf_taylor iμ jμ kμ hμ hs.le
        have b := f1_Bf_taylor iν jν kν hν hs.le
        rw [hh] at a
        have t := abs_sub (Bf μ s - s * mHalf ν) (Bf ν s - s * mHalf ν)
        have e : Bf μ s - s * mHalf ν - (Bf ν s - s * mHalf ν) = Bf μ s - Bf ν s := by ring
        rw [e] at t
        nlinarith [mul_nonneg (sq_nonneg s) Iμ, mul_nonneg (sq_nonneg s) Iν]
      · have a := f1_Bf_abs iμ hμ hs.le
        have b := f1_Bf_abs iν hν hs.le
        have t := abs_sub (Bf μ s) (Bf ν s)
        linarith
    · intro s hs
      refine f1_min ?_ ?_ (by linarith)
      · have a := mul_le_mul_of_nonneg_left (f1_Gf_taylor jμ kμ hμ hs.le) hs.le
        have b := mul_le_mul_of_nonneg_left (f1_Gf_taylor jν kν hν hs.le) hs.le
        rw [hh] at a
        have t := abs_sub (Gf μ s - mHalf ν) (Gf ν s - mHalf ν)
        have e : Gf μ s - mHalf ν - (Gf ν s - mHalf ν) = Gf μ s - Gf ν s := by ring
        rw [e] at t
        have t2 := mul_le_mul_of_nonneg_left t hs.le
        rw [abs_mul, abs_of_pos hs]
        nlinarith [mul_nonneg (sq_nonneg s) Iμ, mul_nonneg (sq_nonneg s) Iν]
      · have a := f1_sGf iμ hμ hs.le
        have b := f1_sGf iν hν hs.le
        have t := abs_sub (s * Gf μ s) (s * Gf ν s)
        rw [mul_sub]
        linarith
    · intro s hs
      have a := f1_Hf_bounds iμ kμ hμ hs.le
      have b := f1_Hf_bounds iν kν hν hs.le
      have t := abs_sub (s^2 * ∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂ν)
        (s^2 * ∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂μ)
      have e : s^2 * ((-∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂μ)
          - (-∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂ν))
          = s^2 * (∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂ν)
            - s^2 * (∫ x, Real.exp (-(s*x)) * (x * Real.sqrt x) ∂μ) := by ring
      rw [e]
      refine f1_min ?_ ?_ (by linarith)
      · nlinarith [a.2, b.2, mul_nonneg (sq_nonneg s) Iμ, mul_nonneg (sq_nonneg s) Iν]
      · linarith [a.1, b.1]
  · intro s hs h h0 h1
    have a := f1_reg iμ jμ hμ hs h0 h1 (fun y hy => hphi h y h0 h1 hy)
    have b := f1_reg iν jν hν hs h0 h1 (fun y hy => hphi h y h0 h1 hy)
    have hsub : Reg h (fun r => Bf μ (r*s) - Bf ν (r*s)) (s * Gf μ s - s * Gf ν s)
        = Reg h (fun r => Bf μ (r*s)) (s * Gf μ s) - Reg h (fun r => Bf ν (r*s)) (s * Gf ν s) :=
      f1_Reg_sub a.2.1 a.2.2.1 a.2.2.2 b.2.1 b.2.2.1 b.2.2.2
    rw [mul_sub, mul_sub s, hsub, mul_sub, a.1, b.1]

end
end Smol
end ModuleRegular

section ModuleFinalCore
/-! Terminal assembly, with the results of the other modules as hypotheses. -/
open MeasureTheory Set Filter
open scoped Topology
namespace Smol
open Bio.smoluchowski_self_similar_uniqueness (IsProfile)

lemma f2_Bf_bounds {ν : Measure ℝ} (hp : ∀ᵐ x ∂ν, 0 < x)
    (i1 : Integrable (fun x => Real.sqrt x) ν) (i2 : Integrable (fun x => (Real.sqrt x)⁻¹) ν)
    {s : ℝ} (hs : 0 ≤ s) : 0 ≤ Bf ν s ∧ Bf ν s ≤ s * mHalf ν ∧ Bf ν s ≤ mInv ν := by
  have hpt : ∀ᵐ x ∂ν, 0 ≤ (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ ∧
      (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ ≤ s * Real.sqrt x ∧
      (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹ ≤ (Real.sqrt x)⁻¹ := by
    filter_upwards [hp] with x hx
    have hq : 0 < Real.sqrt x := Real.sqrt_pos.mpr hx
    have hsx : 0 ≤ s * x := mul_nonneg hs hx.le
    have h1 : Real.exp (-(s*x)) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
    have h2 : 1 - s*x ≤ Real.exp (-(s*x)) := by
      have := Real.add_one_le_exp (-(s*x)); linarith
    have h3 := Real.exp_pos (-(s*x))
    have hi : 0 ≤ (Real.sqrt x)⁻¹ := (inv_pos.mpr hq).le
    refine ⟨mul_nonneg (by linarith) hi, ?_, ?_⟩
    · have e : s * Real.sqrt x = (s*x) * (Real.sqrt x)⁻¹ := by
        have : x * (Real.sqrt x)⁻¹ = Real.sqrt x := by
          rw [← div_eq_mul_inv, Real.div_sqrt]
        rw [mul_assoc, this]
      rw [e]
      exact mul_le_mul_of_nonneg_right (by linarith) hi
    · have := mul_le_mul_of_nonneg_right (show 1 - Real.exp (-(s*x)) ≤ 1 by linarith) hi
      linarith
  have hint : Integrable (fun x => (1 - Real.exp (-(s*x))) * (Real.sqrt x)⁻¹) ν := by
    refine i2.mono' (((by fun_prop : Measurable (fun x : ℝ => 1 - Real.exp (-(s*x)))).aestronglyMeasurable).mul
      i2.aestronglyMeasurable) ?_
    filter_upwards [hpt] with x hx
    rw [Real.norm_of_nonneg hx.1]
    exact hx.2.2
  refine ⟨integral_nonneg_of_ae (hpt.mono fun x hx => hx.1), ?_, ?_⟩
  · unfold Bf mHalf
    rw [← integral_const_mul]
    exact integral_mono_ae hint (i1.const_mul s) (hpt.mono fun x hx => hx.2.1)
  · unfold Bf mInv
    exact integral_mono_ae hint i2 (hpt.mono fun x hx => hx.2.2)

lemma f2_Gf_bounds {ν : Measure ℝ} (hp : ∀ᵐ x ∂ν, 0 < x)
    (i1 : Integrable (fun x => Real.sqrt x) ν)
    {s : ℝ} (hs : 0 ≤ s) : 0 ≤ Gf ν s ∧ Gf ν s ≤ mHalf ν := by
  have hpt : ∀ᵐ x ∂ν, 0 ≤ Real.exp (-(s*x)) * Real.sqrt x ∧
      Real.exp (-(s*x)) * Real.sqrt x ≤ Real.sqrt x := by
    filter_upwards [hp] with x hx
    have h1 : Real.exp (-(s*x)) ≤ 1 :=
      Real.exp_le_one_iff.mpr (by have := mul_nonneg hs hx.le; linarith)
    refine ⟨mul_nonneg (Real.exp_pos _).le (Real.sqrt_nonneg _), ?_⟩
    have := mul_le_mul_of_nonneg_right h1 (Real.sqrt_nonneg x)
    linarith
  have hint : Integrable (fun x => Real.exp (-(s*x)) * Real.sqrt x) ν := by
    refine i1.mono' (((by fun_prop : Measurable (fun x : ℝ => Real.exp (-(s*x)))).aestronglyMeasurable).mul
      i1.aestronglyMeasurable) ?_
    filter_upwards [hpt] with x hx
    rw [Real.norm_of_nonneg hx.1]
    exact hx.2
  exact ⟨integral_nonneg_of_ae (hpt.mono fun x hx => hx.1),
    integral_mono_ae hint i1 (hpt.mono fun x hx => hx.2)⟩

/-- The energy argument: the two transforms coincide. -/
lemma f2_core {e e' G S T : ℝ → ℝ} {K : ℝ}
    (d1 : ∀ s, 0 < s → HasDerivAt e (e' s) s) (dS : ∀ s, 0 < s → HasDerivAt S (G s) s)
    (b0 : ∀ s, 0 < s → |e s| ≤ K * min (s^2) 1)
    (hS : ∀ s, 0 < s → 0 ≤ S s ∧ S s ≤ s ∧ S s ≤ 1)
    (hG : ∀ s, 0 < s → 0 ≤ G s ∧ G s ≤ 1)
    (hm : ∀ s, 0 < s → G s / 2 + 13/8 * (S s / s) < 1 + 386/1000 * s^(-(1/2):ℝ))
    (hT : ∀ s, 0 < s → T s = e s - (S s * e' s + G s * e s))
    (iT : IntegrableOn (fun s => s^(-(13/4):ℝ) * (e s * T s)) (Ioi 0))
    (iJ : IntegrableOn (fun s => s^(-(15/4):ℝ) * e s^2) (Ioi 0))
    (hineq : (∫ s in Ioi 0, s^(-(13/4):ℝ) * (e s * T s)) ≤
      -(386/1000) * ∫ s in Ioi 0, s^(-(15/4):ℝ) * e s^2) :
    ∀ s, 0 < s → e s = 0 := by
  have hK : 0 ≤ K := by
    have h := b0 1 one_pos
    norm_num at h
    exact le_trans (abs_nonneg _) h
  have ce : ContinuousOn e (Ioi 0) := fun s hs => (d1 s hs).continuousAt.continuousWithinAt
  have cS : ContinuousOn S (Ioi 0) := fun s hs => (dS s hs).continuousAt.continuousWithinAt
  have eG : ∀ s ∈ Ioi (0:ℝ), deriv S s = G s := fun s hs => (dS s hs).deriv
  have mG : AEStronglyMeasurable G (volume.restrict (Ioi 0)) := by
    refine (measurable_deriv S).aestronglyMeasurable.congr ?_
    exact (ae_restrict_iff' measurableSet_Ioi).mpr (Eventually.of_forall eG)
  have cw : ∀ p : ℝ, ContinuousOn (fun s : ℝ => s^p) (Ioi 0) := fun p s hs =>
    (Real.continuousAt_rpow_const s p (Or.inl (ne_of_gt hs))).continuousWithinAt
  have mm : ∀ {f : ℝ → ℝ}, ContinuousOn f (Ioi 0) →
      AEStronglyMeasurable f (volume.restrict (Ioi 0)) :=
    fun hf => hf.aestronglyMeasurable measurableSet_Ioi
  have iW : IntegrableOn (fun s => s^(-(13/4):ℝ) * e s^2) (Ioi 0) := by
    have i2 : IntegrableOn (fun s : ℝ => K^2 * s^(-(13/4):ℝ)) (Ioi 1) :=
      (integrableOn_Ioi_rpow_of_lt (by norm_num) one_pos).const_mul (K^2)
    have hm1 := mm ((cw (-(13/4))).mul (ce.pow 2))
    rw [← Ioc_union_Ioi_eq_Ioi (zero_le_one (α := ℝ))]
    refine IntegrableOn.union ?_ ?_
    · refine (iJ.mono_set Ioc_subset_Ioi_self).mono'
        (hm1.mono_measure (Measure.restrict_mono Ioc_subset_Ioi_self le_rfl)) ?_
      refine (ae_restrict_iff' measurableSet_Ioc).mpr (Eventually.of_forall fun s hs => ?_)
      rw [Real.norm_of_nonneg (mul_nonneg (Real.rpow_nonneg hs.1.le _) (sq_nonneg _))]
      exact mul_le_mul_of_nonneg_right
        (Real.rpow_le_rpow_of_exponent_ge hs.1 hs.2 (by norm_num)) (sq_nonneg _)
    · have sub : Ioi (1:ℝ) ⊆ Ioi 0 := Ioi_subset_Ioi zero_le_one
      refine i2.mono' (hm1.mono_measure (Measure.restrict_mono sub le_rfl)) ?_
      refine (ae_restrict_iff' measurableSet_Ioi).mpr (Eventually.of_forall fun s hs => ?_)
      have s0 : (0:ℝ) < s := sub hs
      rw [Real.norm_of_nonneg (mul_nonneg (Real.rpow_nonneg s0.le _) (sq_nonneg _)), mul_comm (K^2)]
      refine mul_le_mul_of_nonneg_left ?_ (Real.rpow_nonneg s0.le _)
      have h1 : |e s| ≤ K :=
        le_trans (b0 s s0) (by
          have := mul_le_mul_of_nonneg_left (min_le_right (s^2) 1) hK
          linarith)
      rw [← sq_abs]
      exact pow_le_pow_left₀ (abs_nonneg _) h1 2
  set P : ℝ → ℝ := fun s => s^(-(13/4):ℝ) * e s^2 * (1 - G s / 2 - 13/8 * (S s / s)) with hP
  have iP : IntegrableOn P (Ioi 0) := by
    have mf : AEStronglyMeasurable (fun s => 1 - G s / 2 - 13/8 * (S s / s))
        (volume.restrict (Ioi 0)) := by
      have m2 := mm (f := fun s => 13/8 * (S s / s))
        (continuousOn_const.mul (cS.div continuousOn_id (fun s hs => ne_of_gt hs)))
      have m1 : AEStronglyMeasurable (fun s => G s / 2) (volume.restrict (Ioi 0)) := by
        simp only [div_eq_mul_inv]
        exact mG.mul_const _
      exact (aestronglyMeasurable_const.sub m1).sub m2
    refine (iW.const_mul 4).mono' (iW.aestronglyMeasurable.mul mf) ?_
    refine (ae_restrict_iff' measurableSet_Ioi).mpr (Eventually.of_forall fun s hs => ?_)
    have s0 : (0:ℝ) < s := hs
    have n0 : 0 ≤ s^(-(13/4):ℝ) * e s^2 := mul_nonneg (Real.rpow_nonneg s0.le _) (sq_nonneg _)
    have hq0 : 0 ≤ S s / s := div_nonneg (hS s s0).1 s0.le
    have hq1 : S s / s ≤ 1 := (div_le_one s0).mpr (hS s s0).2.1
    have hf : |1 - G s / 2 - 13/8 * (S s / s)| ≤ 4 := by
      have := hG s s0
      rw [abs_le]; constructor <;> linarith [this.1, this.2]
    show ‖s^(-(13/4):ℝ) * e s^2 * (1 - G s / 2 - 13/8 * (S s / s))‖ ≤ 4 * (s^(-(13/4):ℝ) * e s^2)
    rw [norm_mul, Real.norm_of_nonneg n0, Real.norm_eq_abs, mul_comm 4]
    exact mul_le_mul_of_nonneg_left hf n0
  set F : ℝ → ℝ := fun s => s^(-(13/4):ℝ) * S s * e s^2 with hF
  set F' : ℝ → ℝ := fun s => 2 * (P s - s^(-(13/4):ℝ) * (e s * T s)) with hF'
  have dF : ∀ s ∈ Ioi (0:ℝ), HasDerivAt F (F' s) s := by
    intro s hs
    have s0 : (0:ℝ) < s := hs
    have h := ((Real.hasDerivAt_rpow_const (p := -(13/4)) (Or.inl s0.ne')).mul (dS s s0)).mul
      ((d1 s s0).pow 2)
    have hr : s^(-(13/4) - 1 : ℝ) = s^(-(13/4):ℝ) / s := by
      rw [Real.rpow_sub s0, Real.rpow_one]
    refine h.congr_deriv ?_
    simp only [hF', hP, hT s s0, hr, Pi.mul_apply, Pi.pow_apply]
    push_cast
    ring
  have iF' : IntegrableOn F' (Ioi 0) := (iP.sub iT).const_mul 2
  have Fb : ∀ s, 0 < s → 0 ≤ F s ∧ F s ≤ K^2 * s^(7/4:ℝ) ∧ F s ≤ K^2 * s^(-(13/4):ℝ) := by
    intro s s0
    have w0 : 0 ≤ s^(-(13/4):ℝ) := Real.rpow_nonneg s0.le _
    have e2 : e s^2 ≤ (K * s^2)^2 := by
      rw [← sq_abs]
      exact pow_le_pow_left₀ (abs_nonneg _)
        (le_trans (b0 s s0) (mul_le_mul_of_nonneg_left (min_le_left _ _) hK)) 2
    have e1 : e s^2 ≤ K^2 := by
      rw [← sq_abs]
      refine pow_le_pow_left₀ (abs_nonneg _) (le_trans (b0 s s0) ?_) 2
      have := mul_le_mul_of_nonneg_left (min_le_right (s^2) 1) hK
      linarith
    refine ⟨mul_nonneg (mul_nonneg w0 (hS s s0).1) (sq_nonneg _), ?_, ?_⟩
    · have h7 : s^(7/4:ℝ) = s^(-(13/4):ℝ) * s^(5:ℕ) := by
        rw [← Real.rpow_natCast s 5, ← Real.rpow_add s0]
        norm_num
      have : S s * e s^2 ≤ s * (K * s^2)^2 :=
        mul_le_mul (hS s s0).2.1 e2 (sq_nonneg _) s0.le
      calc F s = s^(-(13/4):ℝ) * (S s * e s^2) := by simp only [hF]; ring
        _ ≤ s^(-(13/4):ℝ) * (s * (K * s^2)^2) := mul_le_mul_of_nonneg_left this w0
        _ = K^2 * s^(7/4:ℝ) := by rw [h7]; ring
    · have : S s * e s^2 ≤ 1 * K^2 := mul_le_mul (hS s s0).2.2 e1 (sq_nonneg _) zero_le_one
      calc F s = s^(-(13/4):ℝ) * (S s * e s^2) := by simp only [hF]; ring
        _ ≤ s^(-(13/4):ℝ) * (1 * K^2) := mul_le_mul_of_nonneg_left this w0
        _ = K^2 * s^(-(13/4):ℝ) := by ring
  have F0 : F 0 = 0 := by
    simp only [hF]
    rw [Real.zero_rpow (by norm_num)]
    ring
  have c0 : ContinuousWithinAt F (Ici 0) 0 := by
    have hg : Tendsto (fun s : ℝ => K^2 * s^(7/4:ℝ)) (𝓝[Ici 0] 0) (𝓝 0) := by
      have h := (Real.continuousAt_rpow_const 0 (7/4) (Or.inr (by norm_num))).tendsto.const_mul (K^2)
      rw [Real.zero_rpow (by norm_num), mul_zero] at h
      exact h.mono_left nhdsWithin_le_nhds
    have hb : ∀ s ∈ Ici (0:ℝ), 0 ≤ F s ∧ F s ≤ K^2 * s^(7/4:ℝ) := by
      intro s hs
      rcases eq_or_lt_of_le (show (0:ℝ) ≤ s from hs) with h | h
      · subst h
        rw [F0, Real.zero_rpow (by norm_num), mul_zero]
        exact ⟨le_rfl, le_rfl⟩
      · exact ⟨(Fb s h).1, (Fb s h).2.1⟩
    show Tendsto F (𝓝[Ici 0] 0) (𝓝 (F 0))
    rw [F0]
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hg
      (eventually_nhdsWithin_of_forall fun s hs => (hb s hs).1)
      (eventually_nhdsWithin_of_forall fun s hs => (hb s hs).2)
  have cinf : Tendsto F atTop (𝓝 0) := by
    have hg : Tendsto (fun s : ℝ => K^2 * s^(-(13/4):ℝ)) atTop (𝓝 0) := by
      have h := (tendsto_rpow_neg_atTop (y := 13/4) (by norm_num)).const_mul (K^2)
      rwa [mul_zero] at h
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hg
      ((eventually_gt_atTop 0).mono fun s hs => (Fb s hs).1)
      ((eventually_gt_atTop 0).mono fun s hs => (Fb s hs).2.2)
  have FTC : ∫ s in Ioi 0, F' s = 0 - F 0 :=
    integral_Ioi_of_hasDerivAt_of_tendsto c0 dF iF' cinf
  rw [F0, sub_zero] at FTC
  have eqI : (∫ s in Ioi 0, P s) = ∫ s in Ioi 0, s^(-(13/4):ℝ) * (e s * T s) := by
    simp only [hF'] at FTC
    rw [integral_const_mul, integral_sub iP iT] at FTC
    linarith
  set Q : ℝ → ℝ := fun s => P s + 386/1000 * (s^(-(15/4):ℝ) * e s^2) with hQ
  have iQ : IntegrableOn Q (Ioi 0) := iP.add (iJ.const_mul _)
  have Qeq : ∀ s, 0 < s → Q s = s^(-(13/4):ℝ) * e s^2 *
      (1 - G s / 2 - 13/8 * (S s / s) + 386/1000 * s^(-(1/2):ℝ)) := by
    intro s s0
    have h : s^(-(15/4):ℝ) = s^(-(13/4):ℝ) * s^(-(1/2):ℝ) := by
      rw [← Real.rpow_add s0]; norm_num
    simp only [hQ, hP, h]
    ring
  have fpos : ∀ s, 0 < s → 0 < 1 - G s / 2 - 13/8 * (S s / s) + 386/1000 * s^(-(1/2):ℝ) :=
    fun s s0 => by have := hm s s0; linarith
  have Qnn : 0 ≤ᵐ[volume.restrict (Ioi 0)] Q := by
    refine (ae_restrict_iff' measurableSet_Ioi).mpr (Eventually.of_forall fun s hs => ?_)
    have s0 : (0:ℝ) < s := hs
    show 0 ≤ Q s
    rw [Qeq s s0]
    exact mul_nonneg (mul_nonneg (Real.rpow_nonneg s0.le _) (sq_nonneg _)) (fpos s s0).le
  have Qint : (∫ s in Ioi 0, Q s) = 0 := by
    refine le_antisymm ?_ (integral_nonneg_of_ae Qnn)
    have : (∫ s in Ioi 0, Q s) = (∫ s in Ioi 0, P s) +
        386/1000 * ∫ s in Ioi 0, s^(-(15/4):ℝ) * e s^2 := by
      rw [← integral_const_mul]
      exact integral_add iP (iJ.const_mul _)
    rw [this, eqI]
    linarith
  have Qz : Q =ᵐ[volume.restrict (Ioi 0)] 0 := (integral_eq_zero_iff_of_nonneg_ae Qnn iQ).mp Qint
  have ez : e =ᵐ[volume.restrict (Ioi 0)] 0 := by
    have hmem : ∀ᵐ s ∂(volume.restrict (Ioi (0:ℝ))), s ∈ Ioi (0:ℝ) :=
      ae_restrict_mem measurableSet_Ioi
    filter_upwards [Qz, hmem] with s hz hs
    have s0 : (0:ℝ) < s := hs
    have hz' : Q s = 0 := hz
    rw [Qeq s s0] at hz'
    rcases mul_eq_zero.mp hz' with h | h
    · rcases mul_eq_zero.mp h with h | h
      · exact absurd h (Real.rpow_pos_of_pos s0 _).ne'
      · exact pow_eq_zero_iff two_ne_zero |>.mp h
    · exact absurd h (fpos s s0).ne'
  have := Measure.eqOn_open_of_ae_eq ez isOpen_Ioi ce continuousOn_const
  exact fun s hs => this hs

theorem uniqueness_of
    (phi_identity : ∀ (h y : ℝ), 0 < h → h < 1 → 0 < y →
      Real.sqrt y * (1 - (1+y) * Real.exp (-y)) =
        Cst * Reg h (fun r => 1 - Real.exp (-(r*y))) (y * Real.exp (-y)))
    (power_const : ∀ (h : ℝ), 0 < h → h < 1 →
      Cst * Reg h (fun r => r^((11/8):ℝ)) (11/8) ≤ -(386/1000))
    (margin : ∀ {ν : Measure ℝ} [IsFiniteMeasure ν] (_ : ∀ᵐ x ∂ν, 0 < x)
      (_ : Integrable (fun x => Real.sqrt x) ν) (_ : Integrable (fun x => (Real.sqrt x)⁻¹) ν)
      (_ : mHalf ν = 1) (_ : mInv ν ≤ 323/400) {s : ℝ} (_ : 0 < s),
      Gf ν s / 2 + 13/8 * (Bf ν s / s) < 1 + 386/1000 * s^(-(1/2):ℝ))
    (dilate : ∀ {M c : ℝ} {ν : Measure ℝ} (_ : 0 < c) (_ : IsProfile M ν),
      IsProfile (M/c) (ν.map (fun x => x/c)) ∧
        mHalf (ν.map (fun x => x/c)) = mHalf ν / Real.sqrt c)
    (Bf_injective : ∀ {μ ν : Measure ℝ} [IsFiniteMeasure μ] [IsFiniteMeasure ν]
      (_ : ∀ᵐ x ∂μ, 0 < x) (_ : ∀ᵐ x ∂ν, 0 < x)
      (_ : Integrable (fun x => (Real.sqrt x)⁻¹) μ) (_ : Integrable (fun x => (Real.sqrt x)⁻¹) ν)
      (_ : Integrable (fun x => Real.sqrt x) μ) (_ : Integrable (fun x => Real.sqrt x) ν)
      (_ : ∀ s, 0 < s → Bf μ s = Bf ν s), μ = ν) :
    ∀ M : ℝ, 0 < M → ∀ μ ν : Measure ℝ, IsProfile M μ → IsProfile M ν → μ = ν := by
  intro M hM μ ν pμ pν
  have normalise : ∀ ρ : Measure ℝ, IsProfile M ρ → ∃ c : ℝ, 0 < c ∧ c = mHalf ρ ^ 2 ∧
      IsProfile (M/c) (ρ.map (fun x => x/c)) ∧ mHalf (ρ.map (fun x => x/c)) = 1 := by
    intro ρ p
    have ha : 0 < mHalf ρ := (moments hM p).2.2.2.2.1
    have hc : 0 < mHalf ρ ^ 2 := pow_pos ha 2
    refine ⟨_, hc, rfl, (dilate hc p).1, ?_⟩
    rw [(dilate hc p).2, Real.sqrt_sq ha.le, div_self ha.ne']
  obtain ⟨a, ha, _, pa, ma⟩ := normalise μ pμ
  obtain ⟨b, hb, _, pb, mb⟩ := normalise ν pν
  set μ1 := μ.map (fun x => x/a) with hμ1
  set ν1 := ν.map (fun x => x/b) with hν1
  have Ma : 0 < M / a := div_pos hM ha
  have Mb : 0 < M / b := div_pos hM hb
  obtain ⟨fμ, jμ, iμ, kμ, _, nμ⟩ := moments Ma pa
  obtain ⟨fν, jν, iν, kν, _, nν⟩ := moments Mb pb
  rw [ma, one_mul] at nμ
  rw [mb, one_mul] at nν
  obtain ⟨dμ, dν, cT, ⟨e'', K, d2, b0, b1, b2⟩, hT⟩ :=
    difference_regular pa.pos pb.pos iμ iν jμ jν kμ kν (ma.trans mb.symm) phi_identity
  have d1 : ∀ s, 0 < s → HasDerivAt (fun s => Bf μ1 s - Bf ν1 s) (Gf μ1 s - Gf ν1 s) s :=
    fun s hs => (dμ s hs).sub (dν s hs)
  obtain ⟨iT, iJ, hineq⟩ :=
    energy_bound (e := fun s => Bf μ1 s - Bf ν1 s) (e' := fun s => Gf μ1 s - Gf ν1 s)
      (e'' := e'') (T := fun s => Ef μ1 s - Ef ν1 s) (K := K) power_const d1 d2 b0 b1 b2 cT hT
  have ez := f2_core (e := fun s => Bf μ1 s - Bf ν1 s) (e' := fun s => Gf μ1 s - Gf ν1 s)
    (G := fun s => (Gf μ1 s + Gf ν1 s) / 2) (S := fun s => (Bf μ1 s + Bf ν1 s) / 2)
    (T := fun s => Ef μ1 s - Ef ν1 s) (K := K) d1
    (fun s hs => ((dμ s hs).add (dν s hs)).div_const 2) b0
    (fun s hs => by
      have h1 := f2_Bf_bounds pa.pos jμ iμ hs.le
      have h2 := f2_Bf_bounds pb.pos jν iν hs.le
      rw [ma, mul_one] at h1
      rw [mb, mul_one] at h2
      refine ⟨?_, ?_, ?_⟩ <;> linarith [h1.1, h1.2.1, h1.2.2, h2.1, h2.2.1, h2.2.2])
    (fun s hs => by
      have h1 := f2_Gf_bounds pa.pos jμ hs.le
      have h2 := f2_Gf_bounds pb.pos jν hs.le
      rw [ma] at h1
      rw [mb] at h2
      constructor <;> linarith [h1.1, h1.2, h2.1, h2.2])
    (fun s hs => by
      have h1 := margin pa.pos jμ iμ ma nμ.le hs
      have h2 := margin pb.pos jν iν mb nν.le hs
      have e : (Bf μ1 s + Bf ν1 s) / 2 / s = (Bf μ1 s / s + Bf ν1 s / s) / 2 := by ring
      rw [e]
      linarith)
    (fun s hs => by
      have h1 := transform_eq Ma pa hs
      have h2 := transform_eq Mb pb hs
      rw [ma] at h1
      rw [mb] at h2
      simp only [h1, h2]
      ring)
    iT iJ hineq
  have h11 : μ1 = ν1 :=
    Bf_injective pa.pos pb.pos iμ iν jμ jν (fun s hs => sub_eq_zero.mp (ez s hs))
  have hab : a = b := by
    have m1 := pa.mass
    have m2 := pb.mass
    rw [h11, m2, ENNReal.ofReal_eq_ofReal_iff Mb.le Ma.le] at m1
    rw [div_eq_div_iff hb.ne' ha.ne'] at m1
    exact mul_left_cancel₀ hM.ne' m1
  have back : ∀ (ρ : Measure ℝ) (c : ℝ), 0 < c →
      (ρ.map (fun x => x/c)).map (fun x => x*c) = ρ := by
    intro ρ c hc
    rw [Measure.map_map (by fun_prop) (by fun_prop)]
    have : ((fun x : ℝ => x*c) ∘ (fun x : ℝ => x/c)) = id := by
      funext x
      simp [div_mul_cancel₀ x hc.ne']
    rw [this, Measure.map_id]
  calc μ = μ1.map (fun x => x*a) := (back μ a ha).symm
    _ = ν1.map (fun x => x*b) := by rw [h11, hab]
    _ = ν := back ν b hb

end Smol
end ModuleFinalCore

section ModuleFinal
/-! Uniqueness of the self-similar profile for the mixed square-root kernel. -/
open MeasureTheory
namespace Smol
open Bio.smoluchowski_self_similar_uniqueness (IsProfile)

theorem uniqueness : ∀ M : ℝ, 0 < M → ∀ μ ν : Measure ℝ, IsProfile M μ → IsProfile M ν → μ = ν :=
  uniqueness_of
    (fun _ _ hh h1 hy => phi_identity hh h1 hy)
    (fun _ hh h1 => power_const hh h1)
    (fun hp i1 i2 h1 hN _ hs => margin hp i1 i2 h1 hN hs)
    (fun hc p => dilate hc p)
    (fun hμ hν iμ iν jμ jν h => Bf_injective hμ hν iμ iν jμ jν h)

end Smol
end ModuleFinal

theorem Bio.smoluchowski_self_similar_uniqueness.proof :
    type_of% @Bio.smoluchowski_self_similar_uniqueness.statement :=
  Smol.uniqueness

import Mathlib
import Statements.«luria-delbruck-dsd-threshold»

/-!
Complete Lean 4 proof of `luria-delbruck-dsd-threshold`.

Proof outline:
1. For fixed x > 0, (x + 1)^γ * (ψ_γ(x) - ψ_γ(x + 1)) = F_x(γ), where
   F_x(γ) = x * ((x + 1) / x)^γ + (x + 1) * ((x + 1) / (x + 2))^γ - (2 x + 1).
2. F_x(0) = 0, F_x'(0) < 0, F_x''(γ) > 0 for all γ, and F_x(1) = 1 / (x + 2) > 0.
   Hence γ ↦ F_x(γ) / γ is strictly increasing on (0, ∞), giving a unique root
   root(x) ∈ (0, 1) with sign(ψ_γ(x) - ψ_γ(x + 1)) = sign(γ - root(x)).
3. For 0 < γ < 1, (x + 1)^(γ + 1) * ψ_γ'(x) = (1 - γ) * (h_γ(1 / x) - 1 / (1 - γ)),
   where h_γ(u) = ((1 + u)^(γ + 1) - 1) / u is strictly increasing on (0, ∞).
   Thus x ↦ h_γ(1 / x) is strictly decreasing on (0, ∞).
4. At γ = root(x), Rolle's theorem on [x, x + 1] yields c ∈ (x, x + 1) with
   h_γ(1 / c) = 1 / (1 - γ).
   - For t > c (in particular on [x + 1, x + 2]), ψ_γ'(t) < 0, so ψ_γ(x + 1) > ψ_γ(x + 2),
     which forces root(x + 1) < root(x).
   - Using (1 + u)^γ ≤ 1 + γ u for u = 1 / c > 0 gives 1 / (1 - γ) ≤ 1 + γ + γ u,
     hence γ / (1 - γ) ≤ u < 1 / x, so root(x) < 1 / (x + 1) → 0.
5. Setting γ_i = root(i + 1) yields all parts of `Bio.luria_delbruck_dsd_threshold.statement`.
-/

open Filter Topology

namespace Bio.luria_delbruck_dsd_threshold

private noncomputable def F (x γ : ℝ) : ℝ :=
  x * ((x + 1) / x) ^ γ + (x + 1) * ((x + 1) / (x + 2)) ^ γ - (2 * x + 1)

private noncomputable def hFun (γ u : ℝ) : ℝ :=
  ((1 + u) ^ (γ + 1) - 1) / u

private lemma psi_sub_eq_F {x : ℝ} (hx : 0 < x) (γ : ℝ) :
    (x + 1) ^ γ * (psi γ x - psi γ (x + 1)) = F x γ := by
  have hx1 : 0 < x + 1 := by linarith
  have hx2 : 0 < x + 2 := by linarith
  have h1 : (x + 1) ^ γ * (x ^ (-γ)) = ((x + 1) / x) ^ γ := by
    rw [Real.rpow_neg hx.le, Real.div_rpow hx1.le hx.le, div_eq_mul_inv]
  have h2 : (x + 1) ^ γ * (x + 1) ^ (-γ) = 1 := by
    rw [← Real.rpow_add hx1, add_neg_cancel, Real.rpow_zero]
  have h3 : (x + 1) ^ γ * (x + 2) ^ (-γ) = ((x + 1) / (x + 2)) ^ γ := by
    rw [Real.rpow_neg hx2.le, Real.div_rpow hx1.le hx2.le, div_eq_mul_inv]
  unfold psi F
  have hx11 : x + 1 + 1 = x + 2 := by ring
  rw [hx11]
  calc
    (x + 1) ^ γ * (x * (x ^ (-γ) - (x + 1) ^ (-γ)) - (x + 1) * ((x + 1) ^ (-γ) - (x + 2) ^ (-γ)))
        = x * ((x + 1) ^ γ * x ^ (-γ)) - (2 * x + 1) * ((x + 1) ^ γ * (x + 1) ^ (-γ)) +
            (x + 1) * ((x + 1) ^ γ * (x + 2) ^ (-γ)) := by ring
    _ = x * ((x + 1) / x) ^ γ - (2 * x + 1) * 1 + (x + 1) * ((x + 1) / (x + 2)) ^ γ := by
          rw [h1, h2, h3]
    _ = x * ((x + 1) / x) ^ γ + (x + 1) * ((x + 1) / (x + 2)) ^ γ - (2 * x + 1) := by ring

private lemma F_zero (x : ℝ) : F x 0 = 0 := by
  unfold F
  simp
  ring

private lemma F_one {x : ℝ} (hx : 0 < x) : F x 1 = 1 / (x + 2) := by
  have hx2 : x + 2 ≠ 0 := by linarith
  have hx0 : x ≠ 0 := hx.ne'
  unfold F
  simp only [Real.rpow_one]
  field_simp
  ring

private lemma F_eq_exp {x : ℝ} (hx : 0 < x) (γ : ℝ) :
    F x γ = x * Real.exp (Real.log ((x + 1) / x) * γ) +
      (x + 1) * Real.exp (-Real.log ((x + 2) / (x + 1)) * γ) - (2 * x + 1) := by
  have hx1 : 0 < x + 1 := by linarith
  have hx2 : 0 < x + 2 := by linarith
  have h1 : 0 < (x + 1) / x := div_pos hx1 hx
  have h2 : 0 < (x + 1) / (x + 2) := div_pos hx1 hx2
  unfold F
  rw [Real.rpow_def_of_pos h1, Real.rpow_def_of_pos h2]
  have hlog : Real.log ((x + 1) / (x + 2)) = -Real.log ((x + 2) / (x + 1)) := by
    rw [Real.log_div hx1.ne' hx2.ne', Real.log_div hx2.ne' hx1.ne']
    ring
  rw [hlog]

private lemma hasDerivAt_F {x : ℝ} (hx : 0 < x) (γ : ℝ) :
    HasDerivAt (F x)
      (x * Real.log ((x + 1) / x) * Real.exp (Real.log ((x + 1) / x) * γ) -
        (x + 1) * Real.log ((x + 2) / (x + 1)) *
          Real.exp (-Real.log ((x + 2) / (x + 1)) * γ)) γ := by
  have heq : F x = fun t => x * Real.exp (Real.log ((x + 1) / x) * t) +
      (x + 1) * Real.exp (-Real.log ((x + 2) / (x + 1)) * t) - (2 * x + 1) :=
    funext (F_eq_exp hx)
  rw [heq]
  set a := Real.log ((x + 1) / x)
  set b := Real.log ((x + 2) / (x + 1))
  have hd1 : HasDerivAt (fun t => Real.exp (a * t)) (Real.exp (a * γ) * a) γ := by
    simpa using (hasDerivAt_id γ |>.const_mul a).exp
  have hd2 : HasDerivAt (fun t => Real.exp (-b * t)) (Real.exp (-b * γ) * (-b)) γ := by
    simpa using (hasDerivAt_id γ |>.const_mul (-b)).exp
  have hcomb := ((hd1.const_mul x).add (hd2.const_mul (x + 1))).sub_const (2 * x + 1)
  exact hcomb.congr_deriv (by ring)

private lemma hasDerivAt_F_deriv {x : ℝ} (_hx : 0 < x) (γ : ℝ) :
    HasDerivAt
      (fun t => x * Real.log ((x + 1) / x) * Real.exp (Real.log ((x + 1) / x) * t) -
        (x + 1) * Real.log ((x + 2) / (x + 1)) *
          Real.exp (-Real.log ((x + 2) / (x + 1)) * t))
      (x * (Real.log ((x + 1) / x)) ^ 2 * Real.exp (Real.log ((x + 1) / x) * γ) +
        (x + 1) * (Real.log ((x + 2) / (x + 1))) ^ 2 *
          Real.exp (-Real.log ((x + 2) / (x + 1)) * γ)) γ := by
  set a := Real.log ((x + 1) / x)
  set b := Real.log ((x + 2) / (x + 1))
  have hd1 : HasDerivAt (fun t => Real.exp (a * t)) (Real.exp (a * γ) * a) γ := by
    simpa using (hasDerivAt_id γ |>.const_mul a).exp
  have hd2 : HasDerivAt (fun t => Real.exp (-b * t)) (Real.exp (-b * γ) * (-b)) γ := by
    simpa using (hasDerivAt_id γ |>.const_mul (-b)).exp
  have hcomb := (hd1.const_mul (x * a)).sub (hd2.const_mul ((x + 1) * b))
  exact hcomb.congr_deriv (by ring)

private lemma log_one_add_gt {s : ℝ} (hs : 0 < s) : s / (1 + s) < Real.log (1 + s) := by
  have h1s : 0 < 1 + s := by linarith
  have hne : (1 + s)⁻¹ ≠ 1 := by
    intro h
    have : 1 + s = 1 := inv_eq_one.mp h
    linarith
  have hlt := Real.log_lt_sub_one_of_pos (inv_pos.mpr h1s) hne
  rw [Real.log_inv] at hlt
  have hcalc : (1 + s)⁻¹ - 1 = -(s / (1 + s)) := by
    field_simp
    ring
  rw [hcalc] at hlt
  linarith

private lemma log_div_strictAnti : StrictAntiOn (fun s => Real.log (1 + s) / s) (Set.Ioi 0) := by
  apply strictAntiOn_of_deriv_neg (convex_Ioi 0)
  · intro s hs
    have hs0 : (0 : ℝ) < s := hs
    have h1s : 0 < 1 + s := by linarith
    have hd : HasDerivAt (fun t => Real.log (1 + t) / t)
        ((1 / (1 + s) * s - Real.log (1 + s) * 1) / s ^ 2) s := by
      have hlog : HasDerivAt (fun t => Real.log (1 + t)) (1 / (1 + s)) s := by
        simpa [one_div] using ((hasDerivAt_id s).const_add 1).log h1s.ne'
      exact hlog.div (hasDerivAt_id s) hs0.ne'
    exact hd.continuousAt.continuousWithinAt
  · intro s hs
    rw [interior_Ioi] at hs
    have hs0 : (0 : ℝ) < s := hs
    have h1s : 0 < 1 + s := by linarith
    have hd : HasDerivAt (fun t => Real.log (1 + t) / t)
        ((s / (1 + s) - Real.log (1 + s)) / s ^ 2) s := by
      have hlog : HasDerivAt (fun t => Real.log (1 + t)) (1 / (1 + s)) s := by
        simpa [one_div] using ((hasDerivAt_id s).const_add 1).log h1s.ne'
      exact (hlog.div (hasDerivAt_id s) hs0.ne').congr_deriv (by simp only [id_eq]; ring)
    rw [hd.deriv]
    exact div_neg_of_neg_of_pos (sub_neg.mpr (log_one_add_gt hs0)) (sq_pos_of_pos hs0)

private lemma F_deriv_zero_neg {x : ℝ} (hx : 0 < x) :
    x * Real.log ((x + 1) / x) - (x + 1) * Real.log ((x + 2) / (x + 1)) < 0 := by
  have hx1 : 0 < x + 1 := by linarith
  have hs1 : 0 < 1 / (x + 1) := div_pos one_pos hx1
  have hs2 : 0 < 1 / x := div_pos one_pos hx
  have hlt : 1 / (x + 1) < 1 / x := one_div_lt_one_div_of_lt hx (by linarith)
  have hanti := log_div_strictAnti hs1 hs2 hlt
  have heq1 : (x + 1) / x = 1 + 1 / x := by field_simp
  have heq2 : (x + 2) / (x + 1) = 1 + 1 / (x + 1) := by field_simp; ring
  rw [heq1, heq2]
  have hmul1 : Real.log (1 + 1 / x) / (1 / x) = x * Real.log (1 + 1 / x) := by field_simp
  have hmul2 : Real.log (1 + 1 / (x + 1)) / (1 / (x + 1)) =
      (x + 1) * Real.log (1 + 1 / (x + 1)) := by field_simp
  dsimp only at hanti
  rw [hmul1, hmul2] at hanti
  linarith

private lemma F_div_strictMono {x : ℝ} (hx : 0 < x) :
    StrictMonoOn (fun γ => F x γ / γ) (Set.Ioi 0) := by
  have hx1 : 0 < x + 1 := by linarith
  set a := Real.log ((x + 1) / x)
  set b := Real.log ((x + 2) / (x + 1))
  have ha : 0 < a := Real.log_pos ((one_lt_div hx).mpr (by linarith))
  have hb : 0 < b := Real.log_pos ((one_lt_div hx1).mpr (by linarith))
  set F' : ℝ → ℝ := fun t =>
    x * a * Real.exp (a * t) - (x + 1) * b * Real.exp (-b * t)
  set F'' : ℝ → ℝ := fun t =>
    x * a ^ 2 * Real.exp (a * t) + (x + 1) * b ^ 2 * Real.exp (-b * t)
  set M : ℝ → ℝ := fun t => t * F' t - F x t
  have hM_deriv : ∀ t : ℝ, HasDerivAt M (t * F'' t) t := by
    intro t
    have h1 : HasDerivAt (fun s => s * F' s) (1 * F' t + t * F'' t) t :=
      (hasDerivAt_id t).mul (hasDerivAt_F_deriv hx t)
    have h2 : HasDerivAt (F x) (F' t) t := hasDerivAt_F hx t
    exact (h1.sub h2).congr_deriv (by ring)
  have hM_mono : StrictMonoOn M (Set.Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0)
    · exact fun t _ => (hM_deriv t).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      have ht0 : (0 : ℝ) < t := ht
      rw [(hM_deriv t).deriv]
      have hF'' : 0 < F'' t := by
        dsimp [F'']
        positivity
      exact mul_pos ht0 hF''
  apply strictMonoOn_of_deriv_pos (convex_Ioi 0)
  · intro t ht
    have ht0 : (0 : ℝ) < t := ht
    exact ((hasDerivAt_F hx t).div (hasDerivAt_id t) ht0.ne').continuousAt.continuousWithinAt
  · intro t ht
    rw [interior_Ioi] at ht
    have ht0 : (0 : ℝ) < t := ht
    have hd : HasDerivAt (fun s => F x s / s) (M t / t ^ 2) t :=
      ((hasDerivAt_F hx t).div (hasDerivAt_id t) ht0.ne').congr_deriv (by dsimp [M, F']; ring)
    rw [hd.deriv]
    have hM0 : M 0 = 0 := by simp [M, F_zero]
    have hMpos : 0 < M t := by
      rw [← hM0]
      exact hM_mono (Set.mem_Ici.mpr le_rfl) ht0.le ht0
    exact div_pos hMpos (sq_pos_of_pos ht0)

private lemma exists_unique_F_root {x : ℝ} (hx : 0 < x) :
    ∃ g : ℝ, 0 < g ∧ g < 1 ∧ F x g = 0 ∧
      (∀ γ : ℝ, 0 < γ → (γ < g → F x γ < 0) ∧ (g < γ → 0 < F x γ)) := by
  have hd0 := hasDerivAt_F hx 0
  have hderiv_neg :
      x * Real.log ((x + 1) / x) * Real.exp (Real.log ((x + 1) / x) * 0) -
        (x + 1) * Real.log ((x + 2) / (x + 1)) *
          Real.exp (-Real.log ((x + 2) / (x + 1)) * 0) < 0 := by
    simpa using F_deriv_zero_neg hx
  have htend : Tendsto (fun t => (F x t - F x 0) / (t - 0)) (𝓝[>] 0)
      (𝓝 (x * Real.log ((x + 1) / x) * Real.exp (Real.log ((x + 1) / x) * 0) -
        (x + 1) * Real.log ((x + 2) / (x + 1)) *
          Real.exp (-Real.log ((x + 2) / (x + 1)) * 0))) := by
    have h1 := hd0.tendsto_slope_zero_right
    simpa [slope_def_field, sub_zero, div_eq_inv_mul] using h1
  have hev : ∀ᶠ t in 𝓝[>] (0 : ℝ), (F x t - F x 0) / (t - 0) < 0 :=
    htend.eventually (gt_mem_nhds hderiv_neg)
  have hev2 : ∀ᶠ t in 𝓝[>] (0 : ℝ), t < 1 :=
    eventually_nhdsWithin_of_eventually_nhds (gt_mem_nhds one_pos)
  have hev3 : ∀ᶠ t in 𝓝[>] (0 : ℝ), 0 < t := self_mem_nhdsWithin
  obtain ⟨t0, ht0_neg, ht0_lt1, ht0_pos⟩ := (hev.and (hev2.and hev3)).exists
  rw [F_zero, sub_zero, sub_zero] at ht0_neg
  have hFt0 : F x t0 < 0 := by
    have := mul_neg_of_neg_of_pos ht0_neg ht0_pos
    rwa [div_mul_cancel₀ _ ht0_pos.ne'] at this
  have hF1 : 0 < F x 1 := by
    rw [F_one hx]
    positivity
  have hcont : ContinuousOn (F x) (Set.Icc t0 1) :=
    fun t _ => (hasDerivAt_F hx t).continuousAt.continuousWithinAt
  have hmem : (0 : ℝ) ∈ Set.Icc (F x t0) (F x 1) := ⟨hFt0.le, hF1.le⟩
  obtain ⟨g, ⟨hg_ge, hg_le⟩, hFg⟩ := intermediate_value_Icc ht0_lt1.le hcont hmem
  have hg_pos : 0 < g := lt_of_lt_of_le ht0_pos hg_ge
  have hg_lt1 : g < 1 := lt_of_le_of_ne hg_le (by
    intro heq
    rw [heq] at hFg
    linarith)
  refine ⟨g, hg_pos, hg_lt1, hFg, ?_⟩
  intro γ hγ
  have hmono := F_div_strictMono hx
  constructor
  · intro hlt
    have h1 : F x γ / γ < F x g / g := hmono hγ hg_pos hlt
    rw [hFg, zero_div] at h1
    have h2 := mul_neg_of_neg_of_pos h1 hγ
    rwa [div_mul_cancel₀ _ hγ.ne'] at h2
  · intro hgt
    have h1 : F x g / g < F x γ / γ := hmono hg_pos hγ hgt
    rw [hFg, zero_div] at h1
    have h2 := mul_pos h1 hγ
    rwa [div_mul_cancel₀ _ hγ.ne'] at h2

private lemma hasDerivAt_psi {γ x : ℝ} (hx : 0 < x) :
    HasDerivAt (psi γ)
      ((1 - γ) * x ^ (-γ) - (x + 1) ^ (-γ) + γ * x * (x + 1) ^ (-γ - 1)) x := by
  have hx1 : 0 < x + 1 := by linarith
  have hd1 : HasDerivAt (fun t : ℝ => t ^ (-γ)) ((-γ) * x ^ (-γ - 1)) x :=
    Real.hasDerivAt_rpow_const (Or.inl hx.ne')
  have hd2 : HasDerivAt (fun t : ℝ => (t + 1) ^ (-γ)) ((-γ) * (x + 1) ^ (-γ - 1)) x := by
    have hinner : HasDerivAt (fun t : ℝ => t + 1) 1 x := (hasDerivAt_id x).add_const 1
    simpa using hinner.rpow_const (p := -γ) (Or.inl hx1.ne')
  have hprod : HasDerivAt (psi γ)
      (1 * (x ^ (-γ) - (x + 1) ^ (-γ)) +
        x * ((-γ) * x ^ (-γ - 1) - (-γ) * (x + 1) ^ (-γ - 1))) x :=
    (hasDerivAt_id x).mul (hd1.sub hd2)
  convert hprod using 1
  have hpow : x * x ^ (-γ - 1) = x ^ (-γ) := by
    calc
      x * x ^ (-γ - 1) = x ^ (1 : ℝ) * x ^ (-γ - 1) := by rw [Real.rpow_one]
      _ = x ^ (1 + (-γ - 1)) := by rw [← Real.rpow_add hx]
      _ = x ^ (-γ) := by ring_nf
  calc
    (1 - γ) * x ^ (-γ) - (x + 1) ^ (-γ) + γ * x * (x + 1) ^ (-γ - 1)
        = (x ^ (-γ) - (x + 1) ^ (-γ)) - γ * x ^ (-γ) + γ * x * (x + 1) ^ (-γ - 1) := by ring
    _ = (x ^ (-γ) - (x + 1) ^ (-γ)) - γ * (x * x ^ (-γ - 1)) +
          γ * x * (x + 1) ^ (-γ - 1) := by rw [hpow]
    _ = 1 * (x ^ (-γ) - (x + 1) ^ (-γ)) +
          x * (-γ * x ^ (-γ - 1) - -γ * (x + 1) ^ (-γ - 1)) := by ring

private lemma psi_deriv_factor {γ x : ℝ} (hγ0 : 0 < γ) (hγ1 : γ < 1) (hx : 0 < x) :
    (x + 1) ^ (γ + 1) *
        ((1 - γ) * x ^ (-γ) - (x + 1) ^ (-γ) + γ * x * (x + 1) ^ (-γ - 1)) =
      (1 - γ) * (hFun γ (1 / x) - 1 / (1 - γ)) := by
  have hx1 : 0 < x + 1 := by linarith
  have h1γ : 0 < 1 - γ := by linarith
  have h1 : (x + 1) ^ (γ + 1) * x ^ (-γ) = x * (1 + 1 / x) ^ (γ + 1) := by
    have hdiv : 1 + 1 / x = (x + 1) / x := by field_simp
    rw [hdiv, Real.div_rpow hx1.le hx.le]
    have hxp : x * ((x + 1) ^ (γ + 1) / x ^ (γ + 1)) = (x + 1) ^ (γ + 1) * x ^ (-γ) := by
      have hmul : x * (x ^ (γ + 1))⁻¹ = x ^ (-γ) := by
        rw [← Real.rpow_neg hx.le]
        calc
          x * x ^ (-(γ + 1)) = x ^ (1 : ℝ) * x ^ (-(γ + 1)) := by rw [Real.rpow_one]
          _ = x ^ (1 + -(γ + 1)) := by rw [← Real.rpow_add hx]
          _ = x ^ (-γ) := by ring_nf
      calc
        x * ((x + 1) ^ (γ + 1) / x ^ (γ + 1))
            = (x + 1) ^ (γ + 1) * (x * (x ^ (γ + 1))⁻¹) := by ring
        _ = (x + 1) ^ (γ + 1) * x ^ (-γ) := by rw [hmul]
    exact hxp.symm
  have h2 : (x + 1) ^ (γ + 1) * (x + 1) ^ (-γ) = x + 1 := by
    rw [← Real.rpow_add hx1]
    have : γ + 1 + -γ = 1 := by ring
    rw [this, Real.rpow_one]
  have h3 : (x + 1) ^ (γ + 1) * (x + 1) ^ (-γ - 1) = 1 := by
    rw [← Real.rpow_add hx1]
    have : γ + 1 + (-γ - 1) = 0 := by ring
    rw [this, Real.rpow_zero]
  have hh : hFun γ (1 / x) = x * ((1 + 1 / x) ^ (γ + 1) - 1) := by
    unfold hFun
    field_simp
  rw [hh]
  calc
    (x + 1) ^ (γ + 1) * ((1 - γ) * x ^ (-γ) - (x + 1) ^ (-γ) + γ * x * (x + 1) ^ (-γ - 1))
        = (1 - γ) * ((x + 1) ^ (γ + 1) * x ^ (-γ)) -
            (x + 1) ^ (γ + 1) * (x + 1) ^ (-γ) +
            γ * x * ((x + 1) ^ (γ + 1) * (x + 1) ^ (-γ - 1)) := by ring
    _ = (1 - γ) * (x * (1 + 1 / x) ^ (γ + 1)) - (x + 1) + γ * x * 1 := by rw [h1, h2, h3]
    _ = (1 - γ) * (x * ((1 + 1 / x) ^ (γ + 1) - 1) - 1 / (1 - γ)) := by
          field_simp [h1γ.ne']
          ring

private lemma hFun_strictMono {γ : ℝ} (hγ0 : 0 < γ) :
    StrictMonoOn (hFun γ) (Set.Ioi 0) := by
  set N : ℝ → ℝ := fun u => (γ + 1) * u * (1 + u) ^ γ - ((1 + u) ^ (γ + 1) - 1)
  have hN_deriv : ∀ u : ℝ, 0 ≤ u →
      HasDerivAt N (γ * (γ + 1) * u * (1 + u) ^ (γ - 1)) u := by
    intro u hu
    have h1u : 0 < 1 + u := by linarith
    have hd1 : HasDerivAt (fun t : ℝ => (1 + t) ^ γ) (γ * (1 + u) ^ (γ - 1)) u := by
      have hi : HasDerivAt (fun t : ℝ => 1 + t) 1 u := (hasDerivAt_id u).const_add 1
      simpa using hi.rpow_const (p := γ) (Or.inl h1u.ne')
    have hd2 : HasDerivAt (fun t : ℝ => (1 + t) ^ (γ + 1)) ((γ + 1) * (1 + u) ^ γ) u := by
      have hi : HasDerivAt (fun t : ℝ => 1 + t) 1 u := (hasDerivAt_id u).const_add 1
      have h := hi.rpow_const (p := γ + 1) (Or.inl h1u.ne')
      simpa [add_sub_cancel_right] using h
    have hprod : HasDerivAt (fun t : ℝ => (γ + 1) * t * (1 + t) ^ γ)
        (((γ + 1) * 1) * (1 + u) ^ γ + ((γ + 1) * u) * (γ * (1 + u) ^ (γ - 1))) u :=
      ((hasDerivAt_id u).const_mul (γ + 1)).mul hd1
    exact (hprod.sub (hd2.sub_const 1)).congr_deriv (by ring)
  have hN_mono : StrictMonoOn N (Set.Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0)
    · exact fun u hu => (hN_deriv u hu).continuousAt.continuousWithinAt
    · intro u hu
      rw [interior_Ici] at hu
      have hu0 : (0 : ℝ) < u := hu
      have h1u : 0 < 1 + u := by linarith
      rw [(hN_deriv u hu0.le).deriv]
      positivity
  apply strictMonoOn_of_deriv_pos (convex_Ioi 0)
  · intro u hu
    have hu0 : (0 : ℝ) < u := hu
    have h1u : 0 < 1 + u := by linarith
    have hd : HasDerivAt (fun t : ℝ => (1 + t) ^ (γ + 1) - 1) ((γ + 1) * (1 + u) ^ γ) u := by
      have hi : HasDerivAt (fun t : ℝ => 1 + t) 1 u := (hasDerivAt_id u).const_add 1
      have h := hi.rpow_const (p := γ + 1) (Or.inl h1u.ne')
      simpa [add_sub_cancel_right] using h.sub_const 1
    exact (hd.div (hasDerivAt_id u) hu0.ne').continuousAt.continuousWithinAt
  · intro u hu
    rw [interior_Ioi] at hu
    have hu0 : (0 : ℝ) < u := hu
    have h1u : 0 < 1 + u := by linarith
    have hd : HasDerivAt (hFun γ) (N u / u ^ 2) u := by
      have hd1 : HasDerivAt (fun t : ℝ => (1 + t) ^ (γ + 1) - 1) ((γ + 1) * (1 + u) ^ γ) u := by
        have hi : HasDerivAt (fun t : ℝ => 1 + t) 1 u := (hasDerivAt_id u).const_add 1
        have h := hi.rpow_const (p := γ + 1) (Or.inl h1u.ne')
        simpa [add_sub_cancel_right] using h.sub_const 1
      exact (hd1.div (hasDerivAt_id u) hu0.ne').congr_deriv (by dsimp [N]; ring)
    rw [hd.deriv]
    have hN0 : N 0 = 0 := by simp [N]
    have hNpos : 0 < N u := by
      rw [← hN0]
      exact hN_mono (Set.mem_Ici.mpr le_rfl) hu0.le hu0
    exact div_pos hNpos (sq_pos_of_pos hu0)

private lemma rpow_le_one_add_mul {γ u : ℝ} (hγ0 : 0 < γ) (hγ1 : γ < 1) (hu : 0 ≤ u) :
    (1 + u) ^ γ ≤ 1 + γ * u := by
  set p : ℝ → ℝ := fun t => 1 + γ * t - (1 + t) ^ γ
  have hp_deriv : ∀ t : ℝ, 0 ≤ t → HasDerivAt p (γ * (1 - (1 + t) ^ (γ - 1))) t := by
    intro t ht
    have h1t : 0 < 1 + t := by linarith
    have hd1 : HasDerivAt (fun s : ℝ => 1 + γ * s) γ t := by
      simpa using ((hasDerivAt_id t).const_mul γ).const_add 1
    have hd2 : HasDerivAt (fun s : ℝ => (1 + s) ^ γ) (γ * (1 + t) ^ (γ - 1)) t := by
      have hi : HasDerivAt (fun s : ℝ => 1 + s) 1 t := (hasDerivAt_id t).const_add 1
      simpa using hi.rpow_const (p := γ) (Or.inl h1t.ne')
    exact (hd1.sub hd2).congr_deriv (by ring)
  have hp_mono : MonotoneOn p (Set.Ici 0) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
    · exact fun t ht => (hp_deriv t ht).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      exact (hp_deriv t (le_of_lt ht)).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      have ht0 : (0 : ℝ) < t := ht
      rw [(hp_deriv t ht0.le).deriv]
      have hle : (1 + t) ^ (γ - 1) ≤ 1 :=
        Real.rpow_le_one_of_one_le_of_nonpos (by linarith) (by linarith)
      nlinarith
  have hp0 : p 0 = 0 := by simp [p]
  have hpu : 0 ≤ p u := by
    rw [← hp0]
    exact hp_mono (Set.mem_Ici.mpr le_rfl) hu hu
  dsimp [p] at hpu
  linarith

private lemma root_properties {x g : ℝ} (hx : 0 < x) (hg0 : 0 < g) (hg1 : g < 1)
    (hFg : F x g = 0) :
    0 < F (x + 1) g ∧ g < 1 / (x + 1) := by
  have hx1 : 0 < x + 1 := by linarith
  have hpsi_eq : psi g x = psi g (x + 1) := by
    have h := psi_sub_eq_F hx g
    rw [hFg] at h
    have hpos : 0 < (x + 1) ^ g := Real.rpow_pos_of_pos hx1 g
    have hsub : psi g x - psi g (x + 1) = 0 := (mul_eq_zero.mp h).resolve_left hpos.ne'
    linarith
  have hcont : ContinuousOn (psi g) (Set.Icc x (x + 1)) := by
    intro t ht
    have ht0 : 0 < t := lt_of_lt_of_le hx ht.1
    exact (hasDerivAt_psi ht0).continuousAt.continuousWithinAt
  have hdiff : ∀ t ∈ Set.Ioo x (x + 1),
      HasDerivAt (psi g)
        ((1 - g) * t ^ (-g) - (t + 1) ^ (-g) + g * t * (t + 1) ^ (-g - 1)) t :=
    fun t ht => hasDerivAt_psi (lt_trans hx ht.1)
  obtain ⟨c, hc, hderiv_c⟩ := exists_hasDerivAt_eq_zero (by linarith : x < x + 1) hcont hpsi_eq hdiff
  have hc0 : 0 < c := lt_trans hx hc.1
  have h1g : 0 < 1 - g := by linarith
  have hhc : hFun g (1 / c) = 1 / (1 - g) := by
    have hfac := psi_deriv_factor hg0 hg1 hc0
    rw [hderiv_c, mul_zero] at hfac
    have hzero : hFun g (1 / c) - 1 / (1 - g) = 0 :=
      (mul_eq_zero.mp hfac.symm).resolve_left h1g.ne'
    linarith
  constructor
  · have hanti : StrictAntiOn (psi g) (Set.Icc (x + 1) (x + 2)) := by
      apply strictAntiOn_of_deriv_neg (convex_Icc (x + 1) (x + 2))
      · intro t ht
        have ht0 : 0 < t := lt_of_lt_of_le hx1 ht.1
        exact (hasDerivAt_psi ht0).continuousAt.continuousWithinAt
      · intro t ht
        rw [interior_Icc] at ht
        have hct : c < t := lt_trans hc.2 ht.1
        have ht0 : 0 < t := lt_trans hc0 hct
        rw [(hasDerivAt_psi ht0).deriv]
        have hinv_lt : 1 / t < 1 / c := one_div_lt_one_div_of_lt hc0 hct
        have hh_lt : hFun g (1 / t) < hFun g (1 / c) :=
          hFun_strictMono hg0 (div_pos one_pos ht0) (div_pos one_pos hc0) hinv_lt
        rw [hhc] at hh_lt
        have hfac := psi_deriv_factor hg0 hg1 ht0
        have hrhs : (1 - g) * (hFun g (1 / t) - 1 / (1 - g)) < 0 :=
          mul_neg_of_pos_of_neg h1g (sub_neg.mpr hh_lt)
        have hpos : 0 < (t + 1) ^ (g + 1) := Real.rpow_pos_of_pos (by linarith) _
        nlinarith
    have hgt : psi g (x + 2) < psi g (x + 1) :=
      hanti ⟨le_refl _, by linarith⟩ ⟨by linarith, le_refl _⟩ (by linarith)
    have hF := psi_sub_eq_F hx1 g
    have hpos : 0 < (x + 2) ^ g := Real.rpow_pos_of_pos (by linarith) _
    have hx12 : x + 1 + 1 = x + 2 := by ring
    rw [← hF, hx12]
    exact mul_pos hpos (sub_pos.mpr hgt)
  · set u := 1 / c
    have hu0 : 0 < u := div_pos one_pos hc0
    have hux : u < 1 / x := one_div_lt_one_div_of_lt hx hc.1
    have h1u : 0 < 1 + u := by linarith
    have hbern : (1 + u) ^ g ≤ 1 + g * u := rpow_le_one_add_mul hg0 hg1 hu0.le
    have hpow : (1 + u) ^ (g + 1) ≤ 1 + (1 + g) * u + g * u ^ 2 := by
      calc
        (1 + u) ^ (g + 1) = (1 + u) ^ g * (1 + u) ^ (1 : ℝ) := Real.rpow_add h1u g 1
        _ = (1 + u) ^ g * (1 + u) := by rw [Real.rpow_one]
        _ ≤ (1 + g * u) * (1 + u) := by nlinarith
        _ = 1 + (1 + g) * u + g * u ^ 2 := by ring
    have hh_le : hFun g u ≤ 1 + g + g * u := by
      unfold hFun
      rw [div_le_iff₀ hu0]
      nlinarith
    rw [hhc] at hh_le
    have hfrac : g ^ 2 / (1 - g) ≤ g * u := by
      have heq : 1 / (1 - g) - (1 + g) = g ^ 2 / (1 - g) := by
        field_simp [h1g.ne']
        ring
      linarith
    have hgu : g / (1 - g) ≤ u := by
      have h1 : g * (g / (1 - g)) ≤ g * u := by
        calc
          g * (g / (1 - g)) = g ^ 2 / (1 - g) := by ring
          _ ≤ g * u := hfrac
      exact le_of_mul_le_mul_left h1 hg0
    have hlt : g / (1 - g) < 1 / x := lt_of_le_of_lt hgu hux
    rw [div_lt_div_iff₀ h1g hx] at hlt
    rw [lt_div_iff₀ hx1]
    linarith

private lemma psi_lt_iff_F_neg {x γ : ℝ} (hx : 0 < x) :
    (psi γ x < psi γ (x + 1) ↔ F x γ < 0) ∧ (psi γ (x + 1) < psi γ x ↔ 0 < F x γ) := by
  have hpos : 0 < (x + 1) ^ γ := Real.rpow_pos_of_pos (by linarith) _
  have h := psi_sub_eq_F hx γ
  constructor
  · rw [← h]
    constructor
    · intro hlt
      exact mul_neg_of_pos_of_neg hpos (sub_neg.mpr hlt)
    · intro hneg
      have hsub : psi γ x - psi γ (x + 1) < 0 := by nlinarith
      linarith
  · rw [← h]
    constructor
    · intro hlt
      exact mul_pos hpos (sub_pos.mpr hlt)
    · intro hposF
      have hsub : 0 < psi γ x - psi γ (x + 1) := by nlinarith
      linarith

theorem proof : type_of% @_root_.Bio.luria_delbruck_dsd_threshold.statement := by
  have hex : ∀ i : ℕ, ∃ g : ℝ, 0 < g ∧ g < 1 ∧ F (↑(i + 1)) g = 0 ∧
      (∀ γ : ℝ, 0 < γ → (γ < g → F (↑(i + 1)) γ < 0) ∧ (g < γ → 0 < F (↑(i + 1)) γ)) :=
    fun i => exists_unique_F_root (by positivity : (0 : ℝ) < ↑(i + 1))
  choose γ hγ_pos hγ_lt1 hγ_root hγ_sign using hex
  have hγ_anti : StrictAnti γ := by
    apply strictAnti_nat_of_succ_lt
    intro i
    have hx : (0 : ℝ) < ↑(i + 1) := by positivity
    have hprop := (root_properties hx (hγ_pos i) (hγ_lt1 i) (hγ_root i)).1
    have hcast : (↑(i + 1) : ℝ) + 1 = ↑(i + 1 + 1) := by push_cast; ring
    rw [hcast] at hprop
    by_contra hle
    push Not at hle
    rcases eq_or_lt_of_le hle with heq | hlt
    · rw [heq] at hprop
      linarith [hγ_root (i + 1)]
    · have hneg := (hγ_sign (i + 1) (γ i) (hγ_pos i)).1 hlt
      linarith
  have hγ_bound : ∀ i : ℕ, γ i < 1 / ((i : ℝ) + 2) := by
    intro i
    have hx : (0 : ℝ) < ↑(i + 1) := by positivity
    have hlt := (root_properties hx (hγ_pos i) (hγ_lt1 i) (hγ_root i)).2
    have hcast : (↑(i + 1) : ℝ) + 1 = (i : ℝ) + 2 := by push_cast; ring
    rwa [hcast] at hlt
  have hγ_tendsto : Tendsto γ atTop (𝓝 0) := by
    have htop : Tendsto (fun i : ℕ => (1 : ℝ) / ((i : ℝ) + 2)) atTop (𝓝 0) := by
      have h1 : Tendsto (fun i : ℕ => (i : ℝ) + 2) atTop atTop :=
        tendsto_natCast_atTop_atTop.atTop_add tendsto_const_nhds
      exact (tendsto_const_nhds (x := (1 : ℝ))).div_atTop h1
    exact squeeze_zero (fun i => (hγ_pos i).le) (fun i => (hγ_bound i).le) htop
  have hγ_eq : ∀ i : ℕ, psi (γ i) ((i + 1 : ℕ) : ℝ) = psi (γ i) ((i + 2 : ℕ) : ℝ) := by
    intro i
    have hx : (0 : ℝ) < ↑(i + 1) := by positivity
    have hcast : (↑(i + 1) : ℝ) + 1 = ↑(i + 2) := by push_cast; ring
    have h := psi_sub_eq_F hx (γ i)
    rw [hγ_root i, hcast] at h
    have hpos : 0 < ((↑(i + 2) : ℝ)) ^ γ i := Real.rpow_pos_of_pos (by positivity) _
    have hsub : psi (γ i) (↑(i + 1)) - psi (γ i) (↑(i + 2)) = 0 :=
      (mul_eq_zero.mp h).resolve_left hpos.ne'
    linarith
  have hγ_uniq : ∀ i : ℕ, ∀ g : ℝ, 0 < g →
      psi g ((i + 1 : ℕ) : ℝ) = psi g ((i + 2 : ℕ) : ℝ) → g = γ i := by
    intro i g hg0 hpsi
    have hx : (0 : ℝ) < ↑(i + 1) := by positivity
    have hcast : (↑(i + 1) : ℝ) + 1 = ↑(i + 2) := by push_cast; ring
    have h := psi_sub_eq_F hx g
    rw [hcast, hpsi, sub_self, mul_zero] at h
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · linarith [(hγ_sign i g hg0).1 hlt]
    · linarith [(hγ_sign i g hg0).2 hgt]
  refine ⟨γ, ?_, ?_, ?_, hγ_tendsto, ?_, ?_⟩
  · intro i
    exact ⟨γ i, ⟨hγ_pos i, hγ_eq i⟩, fun g ⟨hg0, hpsi⟩ => hγ_uniq i g hg0 hpsi⟩
  · intro i
    exact ⟨hγ_pos i, hγ_eq i⟩
  · intro i
    exact hγ_anti (Nat.lt_succ_self i)
  · intro i g hglt hggt
    have hg0 : 0 < g := lt_trans (hγ_pos (i + 1)) hglt
    have hinc : ∀ n : ℕ, 1 ≤ n → n < i + 2 → psi g (n : ℝ) < psi g ((n + 1 : ℕ) : ℝ) := by
      intro n hn1 hnlt
      obtain ⟨k, rfl⟩ : ∃ k : ℕ, n = k + 1 := ⟨n - 1, by omega⟩
      have hki : k ≤ i := by omega
      have hgle : γ i ≤ γ k := hγ_anti.antitone hki
      have hlt_k : g < γ k := lt_of_lt_of_le hggt hgle
      have hFneg : F (↑(k + 1)) g < 0 := (hγ_sign k g hg0).1 hlt_k
      have hx : (0 : ℝ) < ↑(k + 1) := by positivity
      have hcast : (↑(k + 1) : ℝ) + 1 = ↑(k + 1 + 1) := by push_cast; ring
      have hpsi := (psi_lt_iff_F_neg hx).1.mpr hFneg
      rwa [hcast] at hpsi
    have hdec : ∀ n : ℕ, i + 2 ≤ n → psi g ((n + 1 : ℕ) : ℝ) ≤ psi g (n : ℝ) := by
      intro n hn
      obtain ⟨k, rfl⟩ : ∃ k : ℕ, n = k + 1 := ⟨n - 1, by omega⟩
      have hik : i + 1 ≤ k := by omega
      have hkle : γ k ≤ γ (i + 1) := hγ_anti.antitone hik
      have hgt_k : γ k < g := lt_of_le_of_lt hkle hglt
      have hFpos : 0 < F (↑(k + 1)) g := (hγ_sign k g hg0).2 hgt_k
      have hx : (0 : ℝ) < ↑(k + 1) := by positivity
      have hcast : (↑(k + 1) : ℝ) + 1 = ↑(k + 1 + 1) := by push_cast; ring
      have hpsi := (psi_lt_iff_F_neg hx).2.mpr hFpos
      rw [hcast] at hpsi
      exact hpsi.le
    refine ⟨hinc, hdec, ?_⟩
    intro n hn1
    rcases le_or_gt n (i + 2) with hle | hgt
    · obtain ⟨d, hd⟩ : ∃ d : ℕ, n + d = i + 2 := ⟨i + 2 - n, by omega⟩
      induction d generalizing n with
      | zero =>
        have hne : n = i + 2 := by omega
        rw [hne]
      | succ d ih =>
        have hlt : n < i + 2 := by omega
        have h1 : psi g (n : ℝ) < psi g ((n + 1 : ℕ) : ℝ) := hinc n hn1 hlt
        have h2 : psi g ((n + 1 : ℕ) : ℝ) ≤ psi g ((i + 2 : ℕ) : ℝ) :=
          ih (n + 1) (by omega) (by omega) (by omega)
        exact le_trans h1.le h2
    · obtain ⟨d, hd⟩ : ∃ d : ℕ, i + 2 + d = n := ⟨n - (i + 2), by omega⟩
      have hdown : ∀ k : ℕ, psi g ((i + 2 + k : ℕ) : ℝ) ≤ psi g ((i + 2 : ℕ) : ℝ) := by
        intro k
        induction k with
        | zero => simp
        | succ k ih =>
          have h1 : psi g (((i + 2 + k) + 1 : ℕ) : ℝ) ≤ psi g ((i + 2 + k : ℕ) : ℝ) :=
            hdec (i + 2 + k) (by omega)
          have hadd : i + 2 + (k + 1) = (i + 2 + k) + 1 := by omega
          rw [hadd]
          exact le_trans h1 ih
      rw [← hd]
      exact hdown d
  · intro g hg n hn1
    have hg0 : 0 < g := lt_trans (hγ_pos 0) hg
    obtain ⟨k, rfl⟩ : ∃ k : ℕ, n = k + 1 := ⟨n - 1, by omega⟩
    have hkle : γ k ≤ γ 0 := hγ_anti.antitone (Nat.zero_le k)
    have hgt_k : γ k < g := lt_of_le_of_lt hkle hg
    have hFpos : 0 < F (↑(k + 1)) g := (hγ_sign k g hg0).2 hgt_k
    have hx : (0 : ℝ) < ↑(k + 1) := by positivity
    have hcast : (↑(k + 1) : ℝ) + 1 = ↑(k + 1 + 1) := by push_cast; ring
    have hpsi := (psi_lt_iff_F_neg hx).2.mpr hFpos
    rw [hcast] at hpsi
    exact hpsi.le

end Bio.luria_delbruck_dsd_threshold

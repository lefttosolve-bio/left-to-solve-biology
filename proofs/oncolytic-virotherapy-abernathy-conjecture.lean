import Mathlib
import Statements.«oncolytic-virotherapy-abernathy-conjecture»

/-!
# Existence of the positive equilibrium of the Abernathy–Abernathy–Stevens
# oncolytic virotherapy model at infusion rate N = 1

At N = 1 the four equilibrium equations reduce to a single quadratic in the
infected-cell coordinate I:  qa·I² + qb·I + qc = 0, with qa, qb, qc exact
rationals below.  Its positive root I\* gives E\* = (c/δ_E) I\*,
V\* = (N + α δ_I I\*)/δ_V and U\* = 1 − I\* − V\* − E\*, the unique positive
equilibrium P\*.  We exhibit it.
-/

namespace Bio.oncolytic_virotherapy_abernathy_conjecture

noncomputable def qa : ℝ := -527817369576390697801601729411 / 3107444333904547500000000
noncomputable def qb : ℝ := -40146271856369206948709 / 24859554671236380000
noncomputable def qc : ℝ := 2567740000 / 22018701769

theorem proof : type_of% @Bio.oncolytic_virotherapy_abernathy_conjecture.statement := by
  have hD : 0 < qb ^ 2 - 4 * qa * qc := by unfold qa qb qc; norm_num
  set s := Real.sqrt (qb ^ 2 - 4 * qa * qc) with hs
  have hs2 : s ^ 2 = qb ^ 2 - 4 * qa * qc := Real.sq_sqrt (le_of_lt hD)
  have hqa : qa < 0 := by unfold qa; norm_num
  have hqb : qb < 0 := by unfold qb; norm_num
  have hqc : 0 < qc := by unfold qc; norm_num
  have hqa0 : qa ≠ 0 := by linarith
  set Is := (-qb - s) / (2 * qa) with hIs
  have h2qa : 2 * qa < 0 := by linarith
  have hsgt : s > -qb := by nlinarith [Real.sqrt_nonneg (qb ^ 2 - 4 * qa * qc)]
  have hnum : -qb - s < 0 := by linarith
  have hIs_pos : 0 < Is := by
    have : Is * (2 * qa) = -qb - s := by rw [hIs]; field_simp
    nlinarith
  have hdV : abernathy_dV ≠ 0 := by unfold abernathy_dV; norm_num
  have hdE : abernathy_dE ≠ 0 := by unfold abernathy_dE; norm_num
  set Vs := (1 + abernathy_alpha * abernathy_dI * Is) / abernathy_dV with hVs
  set Es := abernathy_c / abernathy_dE * Is with hEs
  set Us := 1 - Is - Vs - Es with hUs
  have hE : abernathy_c * Is - abernathy_dE * Es = 0 := by simp [Es]; field_simp; ring
  have hV : 1 + abernathy_alpha * abernathy_dI * Is - abernathy_dV * Vs = 0 := by
    simp [Vs]; field_simp; ring
  have hU : Us * (1 - Is - Us) - Us * Vs - Us * Es = 0 := by
    have : 1 - Is - Us - Vs - Es = 0 := by simp [Us]; ring
    linarith
  have hquad : qa * Is ^ 2 + qb * Is + qc = 0 := by
    rw [hIs]; field_simp [hqa0]; nlinarith [hs2]
  have hI : Us * Vs - abernathy_gamma * Is * Es - abernathy_dI * Is = 0 := by
    have e2 : Us * Vs - abernathy_gamma * Is * Es - abernathy_dI * Is = qa * Is ^ 2 + qb * Is + qc := by
      simp only [hUs, hVs, hEs, qa, qb, qc, abernathy_gamma, abernathy_alpha, abernathy_dI, abernathy_dV, abernathy_dE, abernathy_c]
      field_simp [hdV, hdE]
      ring
    rw [e2, hquad]
  have hFeq : abernathyF 1 (Us, Is, Es, Vs) = (0, 0, 0, 0) := by
    simp [abernathyF, hU, hI, hE, hV]
  -- upper bound on Is to get Us > 0
  have hK : 0 < -qb - 2 * qa * (718 / 10000000) := by nlinarith
  have hsl : s < -qb - 2 * qa * (718 / 10000000) := by
    have hKD : qb ^ 2 - 4 * qa * qc < (-qb - 2 * qa * (718 / 10000000)) ^ 2 := by
      unfold qa qb qc; norm_num
    have : s ^ 2 < (-qb - 2 * qa * (718 / 10000000)) ^ 2 := by rw [hs2]; exact hKD
    nlinarith [hK]
  have hUbnd : Is < 718 / 10000000 := by
    rw [hIs, div_lt_iff_of_neg h2qa]; nlinarith [hsl]
  have hUform : Us = 1 - 1 / abernathy_dV -
      Is * (1 + abernathy_alpha * abernathy_dI / abernathy_dV + abernathy_c / abernathy_dE) := by
    simp [Us, Vs, Es]; ring
  have hcoef : 0 < 1 + abernathy_alpha * abernathy_dI / abernathy_dV + abernathy_c / abernathy_dE := by
    have ha : 0 < abernathy_alpha := by simp only [abernathy_alpha]; positivity
    have hd : 0 < abernathy_dI := by simp only [abernathy_dI]; positivity
    have hv : 0 < abernathy_dV := by simp only [abernathy_dV]; positivity
    have hc : 0 < abernathy_c := by simp only [abernathy_c]; positivity
    have he : 0 < abernathy_dE := by simp only [abernathy_dE]; positivity
    positivity
  have hUgt : 1 - 1 / abernathy_dV - Is * (1 + abernathy_alpha * abernathy_dI / abernathy_dV + abernathy_c / abernathy_dE) >
      1 - 1 / abernathy_dV - (718 / 10000000) * (1 + abernathy_alpha * abernathy_dI / abernathy_dV + abernathy_c / abernathy_dE) := by
    nlinarith [hUbnd, hcoef]
  have hUpos : 0 < Us := by
    rw [hUform]
    have : 1 - 1 / abernathy_dV - (718 / 10000000) * (1 + abernathy_alpha * abernathy_dI / abernathy_dV + abernathy_c / abernathy_dE) > 0 := by
      unfold abernathy_dV abernathy_alpha abernathy_dI abernathy_c abernathy_dE; norm_num
    nlinarith [hUgt]
  refine ⟨(Us, Is, Es, Vs), hFeq, hUpos, hIs_pos, ?_, ?_⟩
  · -- E > 0
    exact mul_pos (by simp only [abernathy_c, abernathy_dE]; positivity) hIs_pos
  · -- V > 0
    have ha : 0 < abernathy_alpha := by simp only [abernathy_alpha]; positivity
    have hd : 0 < abernathy_dI := by simp only [abernathy_dI]; positivity
    have hprod : 0 < abernathy_alpha * abernathy_dI * Is := mul_pos (mul_pos ha hd) hIs_pos
    have hnum2 : 0 < 1 + abernathy_alpha * abernathy_dI * Is := by linarith
    exact div_pos hnum2 (by simp only [abernathy_dV]; positivity)

end Bio.oncolytic_virotherapy_abernathy_conjecture
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.FDeriv
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Topology.Algebra.Module.FiniteDimension
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Statements.«multitype-final-size-detailed-balance-k3»

/-!
Complete Lean 4 proof of `multitype-final-size-detailed-balance-k3`
(Bizzotto-Ball-Britton Conjecture 3.1 for k = 3, |A| = 3).

Proof outline:
1. Existence and uniqueness of the maximal final-size solution τ(M) for any admissible M:
   direct Knaster-Tarski greatest fixed point on [0, 1]^3 via componentwise `sSup` of
   post-fixed points of the monotone map T(σ)_j = 1 - exp(- ∑_i π_i σ_i M_{ij} / π_j).
2. Supercriticality (∃ j, 1 < r_j) implies that the diagonal admissible matrix diag(r)
   has strictly positive overall final size, so any interior maximiser M* has τ*_j ∈ (0, 1)
   for all j.
3. Let S_{ij} = π_i M*_{ij} (symmetric, positive, row sums π_i r_i). The Jacobian of
   H_i(S, σ) = -π_i log(1 - σ_i) - ∑_j S_{ij} σ_j with respect to σ at τ* is
   A v = (π_i / (1 - τ*_i)) v_i - ∑_j S_{ij} v_j.
   With w_i = v_i / τ*_i,
     ∑_i v_i (A v)_i = ∑_i π_i τ*_i (τ*_i / (1 - τ*_i) + log(1 - τ*_i)) w_i^2
                       + (1/2) ∑_{i,j} S_{ij} τ*_i τ*_j (w_i - w_j)^2 > 0
   for v ≠ 0, so A is symmetric positive definite and invertible.
4. For any distinct a ≠ b, perturbing S(ε) = S + ε δ^{(ab)} stays admissible for small |ε|.
   Applying the inverse function theorem (`HasStrictFDerivAt.localInverse`) to
   Φ(ε, σ) = (ε, H(S(ε), σ)) produces a smooth branch γ(ε) of solutions to IsFinalSizeSol
   for M(ε) with γ(0) = τ*. Since γ(ε) ≤ τ(M(ε)) componentwise and M* maximises τ̄,
   ε ↦ τ̄(γ(ε)) has a local maximum at 0, yielding
     0 = (d/dε)|_0 τ̄(γ(ε)) = -(u_a - u_b) (τ*_a - τ*_b),
   where A u = π.
5. Hence either u is constant or τ* is constant; in both cases 1 / (1 - τ*_j) - r_j = c > 0
   is independent of j.
6. Finally, using log((1 - σ_j)/(1 - τ*_j)) ≤ (1 - σ_j)/(1 - τ*_j) - 1 shows that
   overallFinalSize π σ ≤ overallFinalSize π τ* for every RelaxedFeasible σ, hence
   overallFinalSize π τ* = tauStar π r.
-/

open Filter Topology
open scoped BigOperators

namespace Bio.multitype_final_size_detailed_balance_k3

private def IsSimplex (π : Fin 3 → ℝ) : Prop :=
  (∀ j : Fin 3, 0 < π j) ∧ ∑ j : Fin 3, π j = 1

private abbrev Admissible := AdmissibleDB

private def InInterior (π r : Fin 3 → ℝ) (M : Fin 3 → Fin 3 → ℝ) : Prop :=
  Admissible π r M ∧ ∀ i j : Fin 3, 0 < M i j

private def IsFinalSizeSol (π : Fin 3 → ℝ) (M : Fin 3 → Fin 3 → ℝ) (τ : Fin 3 → ℝ) : Prop :=
  (∀ j : Fin 3, 0 ≤ τ j ∧ τ j ≤ 1) ∧ FinalSizeEq π M τ

private def IsMaxFinalSize (π : Fin 3 → ℝ) (M : Fin 3 → Fin 3 → ℝ) (τ : Fin 3 → ℝ) : Prop :=
  IsFinalSizeSol π M τ ∧ ∀ σ : Fin 3 → ℝ, IsFinalSizeSol π M σ → ∀ j : Fin 3, σ j ≤ τ j

private def overallFinalSize (π τ : Fin 3 → ℝ) : ℝ :=
  ∑ j : Fin 3, π j * τ j

private noncomputable def finalSizeMap (π : Fin 3 → ℝ) (M : Fin 3 → Fin 3 → ℝ)
    (σ : Fin 3 → ℝ) (j : Fin 3) : ℝ :=
  1 - Real.exp (-(∑ i : Fin 3, π i * σ i * M i j / π j))

private lemma finalSizeMap_mono {π : Fin 3 → ℝ} {M : Fin 3 → Fin 3 → ℝ}
    (hπ : IsSimplex π) (hM : ∀ i j, 0 ≤ M i j)
    {σ τ : Fin 3 → ℝ} (hle : ∀ i, σ i ≤ τ i) (j : Fin 3) :
    finalSizeMap π M σ j ≤ finalSizeMap π M τ j := by
  unfold finalSizeMap
  have hsum : ∑ i : Fin 3, π i * σ i * M i j / π j ≤ ∑ i : Fin 3, π i * τ i * M i j / π j := by
    apply Finset.sum_le_sum
    intro i _
    have hπi : 0 < π i := hπ.1 i
    have hπj : 0 < π j := hπ.1 j
    have hMij : 0 ≤ M i j := hM i j
    exact div_le_div_of_nonneg_right
      (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hle i) hπi.le) hMij) hπj.le
  have hexp : Real.exp (-(∑ i : Fin 3, π i * τ i * M i j / π j)) ≤
      Real.exp (-(∑ i : Fin 3, π i * σ i * M i j / π j)) :=
    Real.exp_le_exp.mpr (neg_le_neg hsum)
  linarith

private lemma finalSizeMap_bounds {π : Fin 3 → ℝ} {M : Fin 3 → Fin 3 → ℝ}
    (hπ : IsSimplex π) (hM : ∀ i j, 0 ≤ M i j)
    {σ : Fin 3 → ℝ} (hσ : ∀ i, 0 ≤ σ i) (j : Fin 3) :
    0 ≤ finalSizeMap π M σ j ∧ finalSizeMap π M σ j < 1 := by
  unfold finalSizeMap
  have hsum : 0 ≤ ∑ i : Fin 3, π i * σ i * M i j / π j := by
    apply Finset.sum_nonneg
    intro i _
    exact div_nonneg (mul_nonneg (mul_nonneg (hπ.1 i).le (hσ i)) (hM i j)) (hπ.1 j).le
  have hexp_pos : 0 < Real.exp (-(∑ i : Fin 3, π i * σ i * M i j / π j)) := Real.exp_pos _
  have hexp_le : Real.exp (-(∑ i : Fin 3, π i * σ i * M i j / π j)) ≤ 1 := by
    rw [← Real.exp_zero]
    exact Real.exp_le_exp.mpr (neg_nonpos.mpr hsum)
  constructor <;> linarith

private lemma exists_unique_maxFinalSize {π r : Fin 3 → ℝ} {M : Fin 3 → Fin 3 → ℝ}
    (hπ : IsSimplex π) (hM : Admissible π r M) :
    ∃! τ : Fin 3 → ℝ, IsMaxFinalSize π M τ := by
  set P : (Fin 3 → ℝ) → Prop :=
    fun σ => (∀ j, 0 ≤ σ j ∧ σ j ≤ 1) ∧ ∀ j, σ j ≤ finalSizeMap π M σ j
  have hP0 : P (fun _ => 0) := by
    refine ⟨fun _ => ⟨le_rfl, zero_le_one⟩, fun j => ?_⟩
    exact (finalSizeMap_bounds hπ hM.1 (fun _ => le_rfl) j).1
  set Sset : Fin 3 → Set ℝ := fun j => { x : ℝ | ∃ σ, P σ ∧ x = σ j }
  have hne : ∀ j, (Sset j).Nonempty := fun j => ⟨0, fun _ => 0, hP0, rfl⟩
  have hbdd : ∀ j, BddAbove (Sset j) := fun j => ⟨1, by rintro x ⟨σ, hσ, rfl⟩; exact (hσ.1 j).2⟩
  set τ : Fin 3 → ℝ := fun j => sSup (Sset j)
  have hle_τ : ∀ σ, P σ → ∀ j, σ j ≤ τ j := fun σ hσ j =>
    le_csSup (hbdd j) ⟨σ, hσ, rfl⟩
  have hτ_bounds : ∀ j, 0 ≤ τ j ∧ τ j ≤ 1 := by
    intro j
    constructor
    · exact hle_τ (fun _ => 0) hP0 j
    · exact csSup_le (hne j) (by rintro x ⟨σ, hσ, rfl⟩; exact (hσ.1 j).2)
  have hτ_post : ∀ j, τ j ≤ finalSizeMap π M τ j := by
    intro j
    apply csSup_le (hne j)
    rintro x ⟨σ, hσ, rfl⟩
    exact le_trans (hσ.2 j) (finalSizeMap_mono hπ hM.1 (hle_τ σ hσ) j)
  have hPτ : P τ := ⟨hτ_bounds, hτ_post⟩
  have hPTτ : P (finalSizeMap π M τ) := by
    refine ⟨fun j => ?_, fun j => finalSizeMap_mono hπ hM.1 hτ_post j⟩
    have hb := finalSizeMap_bounds hπ hM.1 (fun i => (hτ_bounds i).1) j
    exact ⟨hb.1, hb.2.le⟩
  have hTτ_le : ∀ j, finalSizeMap π M τ j ≤ τ j := hle_τ (finalSizeMap π M τ) hPTτ
  have hsol : IsFinalSizeSol π M τ := by
    refine ⟨hτ_bounds, fun j => ?_⟩
    have heq : τ j = finalSizeMap π M τ j := le_antisymm (hτ_post j) (hTτ_le j)
    unfold finalSizeMap at heq
    linarith
  have hmax : IsMaxFinalSize π M τ := by
    refine ⟨hsol, fun σ hσ j => ?_⟩
    have hPσ : P σ := by
      refine ⟨hσ.1, fun k => ?_⟩
      have hk := hσ.2 k
      unfold finalSizeMap
      linarith
    exact hle_τ σ hPσ j
  refine ⟨τ, hmax, fun τ' hτ' => ?_⟩
  funext j
  exact le_antisymm (hmax.2 τ' hτ'.1 j) (hτ'.2 τ hmax.1 j)

private lemma exists_postfixed_scalar {r : ℝ} (hr : 1 < r) :
    ∃ t : ℝ, 0 < t ∧ t < 1 ∧ t ≤ 1 - Real.exp (-r * t) := by
  set q : ℝ → ℝ := fun t => 1 - Real.exp (-r * t) - t
  have hq0 : q 0 = 0 := by simp [q]
  have hd : HasDerivAt q (r - 1) 0 := by
    have h1 : HasDerivAt (fun t : ℝ => Real.exp (-r * t)) (Real.exp (-r * 0) * (-r)) 0 := by
      simpa using ((hasDerivAt_id (0 : ℝ)).const_mul (-r)).exp
    have h2 : HasDerivAt (fun t : ℝ => 1 - Real.exp (-r * t) - t)
        (0 - Real.exp (-r * 0) * (-r) - 1) 0 :=
      ((hasDerivAt_const (0 : ℝ) (1 : ℝ)).sub h1).sub (hasDerivAt_id (0 : ℝ))
    exact h2.congr_deriv (by simp)
  have htend : Tendsto (fun t => t⁻¹ * q t) (𝓝[>] 0) (𝓝 (r - 1)) := by
    have h := hd.tendsto_slope_zero_right
    simpa [slope_def_field, hq0, sub_zero] using h
  have hev1 : ∀ᶠ t in 𝓝[>] (0 : ℝ), 0 < t⁻¹ * q t :=
    htend.eventually (lt_mem_nhds (by linarith))
  have hev2 : ∀ᶠ t in 𝓝[>] (0 : ℝ), t < 1 :=
    eventually_nhdsWithin_of_eventually_nhds (gt_mem_nhds one_pos)
  have hev3 : ∀ᶠ t in 𝓝[>] (0 : ℝ), 0 < t := self_mem_nhdsWithin
  obtain ⟨t, ht_pos_mul, ht_lt1, ht_pos⟩ := (hev1.and (hev2.and hev3)).exists
  have hqt : 0 < q t := by
    have h := mul_pos ht_pos ht_pos_mul
    rwa [← mul_assoc, mul_inv_cancel₀ ht_pos.ne', one_mul] at h
  exact ⟨t, ht_pos, ht_lt1, by dsimp [q] at hqt; linarith⟩

private lemma tau_pos_of_interior_max {π r : Fin 3 → ℝ} {M : Fin 3 → Fin 3 → ℝ} {τ : Fin 3 → ℝ}
    (hπ : IsSimplex π) (hr_pos : ∀ j, 0 < r j) (hsuper : ∃ j : Fin 3, 1 < r j)
    (hM_int : InInterior π r M) (hτ_max : IsMaxFinalSize π M τ)
    (hopt : ∀ (M' : Fin 3 → Fin 3 → ℝ) (τ' : Fin 3 → ℝ),
      Admissible π r M' → IsMaxFinalSize π M' τ' →
        overallFinalSize π τ' ≤ overallFinalSize π τ) :
    ∀ j : Fin 3, 0 < τ j ∧ τ j < 1 := by
  obtain ⟨j₀, hj₀⟩ := hsuper
  set Mdiag : Fin 3 → Fin 3 → ℝ := fun i j => if i = j then r i else 0
  have hMdiag_adm : Admissible π r Mdiag := by
    refine ⟨?_, ?_, ?_⟩
    · intro i j
      dsimp [Mdiag]
      split_ifs
      · exact (hr_pos i).le
      · exact le_rfl
    · intro i j
      dsimp [Mdiag]
      by_cases h : i = j
      · subst h; simp
      · have h' : j ≠ i := Ne.symm h
        simp [h, h']
    · intro i
      dsimp [Mdiag]
      simp
  obtain ⟨τd, hτd_max, _⟩ := exists_unique_maxFinalSize hπ hMdiag_adm
  obtain ⟨t, ht0, ht1, htle⟩ := exists_postfixed_scalar hj₀
  set σ0 : Fin 3 → ℝ := fun j => if j = j₀ then t else 0
  have hσ0_le_τd : ∀ j, σ0 j ≤ τd j := by
    -- Show σ0 ≤ τd by constructing the fixed-point comparison via post-fixed point
    -- Wait: we know τd is maximal among fixed points; build a fixed point ≥ σ0 via Knaster-Tarski
    -- on [σ0, 1]^3!
    set P : (Fin 3 → ℝ) → Prop :=
      fun σ => (∀ j, σ0 j ≤ σ j ∧ σ j ≤ 1) ∧ ∀ j, σ j ≤ finalSizeMap π Mdiag σ j
    have hP0 : P σ0 := by
      refine ⟨fun j => ?_, fun j => ?_⟩
      · dsimp [σ0]
        split_ifs
        · exact ⟨le_rfl, ht1.le⟩
        · exact ⟨le_rfl, zero_le_one⟩
      · unfold finalSizeMap
        dsimp [σ0, Mdiag]
        by_cases hj : j = j₀
        · subst hj
          have hsum : (∑ i : Fin 3, π i * (if i = j then t else 0) * (if i = j then r i else 0) / π j) =
              r j * t := by
            have h1 : ∀ i : Fin 3,
                π i * (if i = j then t else 0) * (if i = j then r i else 0) / π j =
                if i = j then r j * t else 0 := by
              intro i
              by_cases hi : i = j
              · subst hi
                simp only [ite_true]
                have hπi : π i ≠ 0 := (hπ.1 i).ne'
                field_simp
              · simp [hi]
            calc
              ∑ i : Fin 3, π i * (if i = j then t else 0) * (if i = j then r i else 0) / π j
                  = ∑ i : Fin 3, (if i = j then r j * t else 0) :=
                    Finset.sum_congr rfl (fun i _ => h1 i)
              _ = r j * t := by simp
          rw [if_pos rfl, hsum]
          simpa [neg_mul] using htle
        · rw [if_neg hj]
          have hsum : (∑ i : Fin 3, π i * (if i = j₀ then t else 0) * (if i = j then r i else 0) / π j) = 0 := by
            apply Finset.sum_eq_zero
            intro i _
            by_cases hi : i = j
            · subst hi
              simp [hj]
            · simp [hi]
          rw [hsum, neg_zero, Real.exp_zero, sub_self]
    set Sset : Fin 3 → Set ℝ := fun j => { x : ℝ | ∃ σ, P σ ∧ x = σ j }
    have hne : ∀ j, (Sset j).Nonempty := fun j => ⟨σ0 j, σ0, hP0, rfl⟩
    have hbdd : ∀ j, BddAbove (Sset j) := fun j => ⟨1, by rintro x ⟨σ, hσ, rfl⟩; exact (hσ.1 j).2⟩
    set σ_fp : Fin 3 → ℝ := fun j => sSup (Sset j)
    have hle_fp : ∀ σ, P σ → ∀ j, σ j ≤ σ_fp j := fun σ hσ j => le_csSup (hbdd j) ⟨σ, hσ, rfl⟩
    have hfp_bounds : ∀ j, σ0 j ≤ σ_fp j ∧ σ_fp j ≤ 1 := fun j =>
      ⟨hle_fp σ0 hP0 j, csSup_le (hne j) (by rintro x ⟨σ, hσ, rfl⟩; exact (hσ.1 j).2)⟩
    have hfp_post : ∀ j, σ_fp j ≤ finalSizeMap π Mdiag σ_fp j := by
      intro j
      apply csSup_le (hne j)
      rintro x ⟨σ, hσ, rfl⟩
      exact le_trans (hσ.2 j) (finalSizeMap_mono hπ hMdiag_adm.1 (hle_fp σ hσ) j)
    have hPT : P (finalSizeMap π Mdiag σ_fp) := by
      refine ⟨fun j => ⟨le_trans (hfp_bounds j).1 (hfp_post j), ?_⟩,
        fun j => finalSizeMap_mono hπ hMdiag_adm.1 hfp_post j⟩
      have hnonneg : ∀ i, 0 ≤ σ_fp i := fun i => le_trans (by dsimp [σ0]; split_ifs <;> linarith) (hfp_bounds i).1
      exact (finalSizeMap_bounds hπ hMdiag_adm.1 hnonneg j).2.le
    have hT_le : ∀ j, finalSizeMap π Mdiag σ_fp j ≤ σ_fp j := hle_fp _ hPT
    have hfp_sol : IsFinalSizeSol π Mdiag σ_fp := by
      refine ⟨fun j => ⟨le_trans (by dsimp [σ0]; split_ifs <;> linarith) (hfp_bounds j).1,
        (hfp_bounds j).2⟩, fun j => ?_⟩
      have heq : σ_fp j = finalSizeMap π Mdiag σ_fp j := le_antisymm (hfp_post j) (hT_le j)
      unfold finalSizeMap at heq
      linarith
    intro j
    exact le_trans (hfp_bounds j).1 (hτd_max.2 σ_fp hfp_sol j)
  have hτd_pos : 0 < overallFinalSize π τd := by
    unfold overallFinalSize
    have hterm : 0 < π j₀ * τd j₀ := mul_pos (hπ.1 j₀) (lt_of_lt_of_le ht0 (by simpa [σ0] using hσ0_le_τd j₀))
    have hle_sum : π j₀ * τd j₀ ≤ ∑ j : Fin 3, π j * τd j :=
      Finset.single_le_sum (fun j _ => mul_nonneg (hπ.1 j).le (hτd_max.1.1 j).1) (Finset.mem_univ j₀)
    linarith
  have hτ_sum_pos : 0 < overallFinalSize π τ := lt_of_lt_of_le hτd_pos (hopt Mdiag τd hMdiag_adm hτd_max)
  have hex_pos : ∃ i₀ : Fin 3, 0 < τ i₀ := by
    by_contra hall
    push Not at hall
    have hzero : overallFinalSize π τ ≤ 0 := by
      unfold overallFinalSize
      apply Finset.sum_nonpos
      intro j _
      exact mul_nonpos_of_nonneg_of_nonpos (hπ.1 j).le (hall j)
    linarith
  obtain ⟨i₀, hi₀⟩ := hex_pos
  intro j
  have hsol := hτ_max.1.2 j
  have hlt1 : τ j < 1 := by
    have hexp : 0 < Real.exp (-(∑ i : Fin 3, π i * τ i * M i j / π j)) := Real.exp_pos _
    linarith
  have hsum_pos : 0 < ∑ i : Fin 3, π i * τ i * M i j / π j := by
    have hterm : 0 < π i₀ * τ i₀ * M i₀ j / π j :=
      div_pos (mul_pos (mul_pos (hπ.1 i₀) hi₀) (hM_int.2 i₀ j)) (hπ.1 j)
    have hle_sum : π i₀ * τ i₀ * M i₀ j / π j ≤ ∑ i : Fin 3, π i * τ i * M i j / π j :=
      Finset.single_le_sum
        (fun i _ => div_nonneg (mul_nonneg (mul_nonneg (hπ.1 i).le (hτ_max.1.1 i).1) (hM_int.1.1 i j)) (hπ.1 j).le)
        (Finset.mem_univ i₀)
    linarith
  have hexp_lt1 : Real.exp (-(∑ i : Fin 3, π i * τ i * M i j / π j)) < 1 := by
    rw [← Real.exp_zero]
    exact Real.exp_lt_exp.mpr (neg_lt_zero.mpr hsum_pos)
  exact ⟨by linarith, hlt1⟩

private lemma log_eq_of_sol {π r : Fin 3 → ℝ} {M : Fin 3 → Fin 3 → ℝ} {τ : Fin 3 → ℝ}
    (hπ : IsSimplex π) (hM : Admissible π r M) (hτ_sol : IsFinalSizeSol π M τ)
    (_hτ_lt1 : ∀ j, τ j < 1) (i : Fin 3) :
    -π i * Real.log (1 - τ i) = ∑ j : Fin 3, (π i * M i j) * τ j := by
  have h1 := hτ_sol.2 i
  have hlog : Real.log (1 - τ i) = -(∑ j : Fin 3, π j * τ j * M j i / π i) := by
    rw [h1, Real.log_exp]
  have hdb : ∑ j : Fin 3, π j * τ j * M j i / π i = (∑ j : Fin 3, (π i * M i j) * τ j) / π i := by
    rw [Finset.sum_div]
    apply Finset.sum_congr rfl
    intro j _
    have hbal := hM.2.1 i j
    have hnum : π j * τ j * M j i = π i * M i j * τ j := by
      calc
        π j * τ j * M j i = (π j * M j i) * τ j := by ring
        _ = (π i * M i j) * τ j := by rw [← hbal]
    rw [hnum]
  rw [hlog, hdb]
  have hπi : π i ≠ 0 := (hπ.1 i).ne'
  field_simp

private lemma div_sub_add_log_pos {t : ℝ} (ht0 : 0 < t) (ht1 : t < 1) :
    0 < t / (1 - t) + Real.log (1 - t) := by
  have h1t : 0 < 1 - t := by linarith
  have hne : (1 - t)⁻¹ ≠ 1 := by
    intro h
    have : 1 - t = 1 := inv_eq_one.mp h
    linarith
  have hlt := Real.log_lt_sub_one_of_pos (inv_pos.mpr h1t) hne
  rw [Real.log_inv] at hlt
  have hcalc : (1 - t)⁻¹ - 1 = t / (1 - t) := by
    field_simp
    ring
  rw [hcalc] at hlt
  linarith

private noncomputable def jacobianMap (π τ : Fin 3 → ℝ) (S : Fin 3 → Fin 3 → ℝ) :
    (Fin 3 → ℝ) →ₗ[ℝ] (Fin 3 → ℝ) where
  toFun v i := (π i / (1 - τ i)) * v i - ∑ j : Fin 3, S i j * v j
  map_add' u v := by
    funext i
    simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib]
    ring
  map_smul' c v := by
    funext i
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply]
    have h : ∑ j : Fin 3, S i j * (c * v j) = ∑ j : Fin 3, c * (S i j * v j) :=
      Finset.sum_congr rfl (fun j _ => by ring)
    rw [h, ← Finset.mul_sum]
    ring

private lemma jacobianMap_symm {π τ : Fin 3 → ℝ} {S : Fin 3 → Fin 3 → ℝ}
    (hS_symm : ∀ i j, S i j = S j i) (u v : Fin 3 → ℝ) :
    ∑ i : Fin 3, u i * jacobianMap π τ S v i = ∑ i : Fin 3, jacobianMap π τ S u i * v i := by
  simp only [jacobianMap, LinearMap.coe_mk, AddHom.coe_mk, mul_sub, sub_mul,
    Finset.sum_sub_distrib, Finset.mul_sum, Finset.sum_mul]
  have h1 : ∑ i : Fin 3, u i * (π i / (1 - τ i) * v i) =
      ∑ i : Fin 3, π i / (1 - τ i) * u i * v i :=
    Finset.sum_congr rfl (fun i _ => by ring)
  have h2 : ∑ i : Fin 3, ∑ j : Fin 3, u i * (S i j * v j) =
      ∑ i : Fin 3, ∑ j : Fin 3, S i j * u j * v i := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro j _
    apply Finset.sum_congr rfl
    intro i _
    rw [hS_symm i j]
    ring
  rw [h1, h2]

private lemma jacobianMap_pos_def {π τ : Fin 3 → ℝ} {S : Fin 3 → Fin 3 → ℝ}
    (hπ : ∀ i, 0 < π i) (hτ : ∀ i, 0 < τ i ∧ τ i < 1)
    (hS_nonneg : ∀ i j, 0 ≤ S i j) (hS_symm : ∀ i j, S i j = S j i)
    (hlog : ∀ i, -π i * Real.log (1 - τ i) = ∑ j : Fin 3, S i j * τ j)
    {v : Fin 3 → ℝ} (hv : v ≠ 0) :
    0 < ∑ i : Fin 3, v i * jacobianMap π τ S v i := by
  set w : Fin 3 → ℝ := fun i => v i / τ i
  have hv_eq : ∀ i, v i = τ i * w i := fun i => by
    dsimp [w]
    field_simp [(hτ i).1.ne']
  have hquad :
      ∑ i : Fin 3, v i * jacobianMap π τ S v i =
      ∑ i : Fin 3, π i * τ i * (τ i / (1 - τ i) + Real.log (1 - τ i)) * (w i) ^ 2 +
        (1 / 2 : ℝ) * ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * (w i - w j) ^ 2 := by
    have hdiag :
        ∑ i : Fin 3, v i * ((π i / (1 - τ i)) * v i) =
        ∑ i : Fin 3, (π i * τ i * (τ i / (1 - τ i) + Real.log (1 - τ i)) * (w i) ^ 2 +
          (-π i * Real.log (1 - τ i)) * τ i * (w i) ^ 2) := by
      apply Finset.sum_congr rfl
      intro i _
      rw [hv_eq i]
      have h1τ : 1 - τ i ≠ 0 := by linarith [(hτ i).2]
      field_simp
      ring
    have hoff :
        (1 / 2 : ℝ) * ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * (w i - w j) ^ 2 =
        ∑ i : Fin 3, (-π i * Real.log (1 - τ i)) * τ i * (w i) ^ 2 -
        ∑ i : Fin 3, v i * (∑ j : Fin 3, S i j * v j) := by
      have hexp :
          ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * (w i - w j) ^ 2 =
          ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * (w i) ^ 2 +
          ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * (w j) ^ 2 -
          2 * ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * w i * w j := by
        simp only [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl
        intro i _
        apply Finset.sum_congr rfl
        intro j _
        ring
      have hsym :
          ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * (w j) ^ 2 =
          ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * (w i) ^ 2 := by
        rw [Finset.sum_comm]
        apply Finset.sum_congr rfl
        intro j _
        apply Finset.sum_congr rfl
        intro i _
        rw [hS_symm i j]
        ring
      have hfirst :
          ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * (w i) ^ 2 =
          ∑ i : Fin 3, (-π i * Real.log (1 - τ i)) * τ i * (w i) ^ 2 := by
        apply Finset.sum_congr rfl
        intro i _
        rw [hlog i, Finset.sum_mul, Finset.sum_mul]
        apply Finset.sum_congr rfl
        intro j _
        ring
      have hcross :
          ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * w i * w j =
          ∑ i : Fin 3, v i * (∑ j : Fin 3, S i j * v j) := by
        apply Finset.sum_congr rfl
        intro i _
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro j _
        rw [hv_eq i, hv_eq j]
        ring
      rw [hexp, hsym, hfirst, hcross]
      ring
    simp only [jacobianMap, LinearMap.coe_mk, AddHom.coe_mk, mul_sub, Finset.sum_sub_distrib]
    rw [hdiag, hoff, Finset.sum_add_distrib]
    ring
  rw [hquad]
  have hex : ∃ i₀ : Fin 3, w i₀ ≠ 0 := by
    by_contra hall
    push Not at hall
    apply hv
    funext i
    rw [hv_eq i, hall i, mul_zero]
    rfl
  obtain ⟨i₀, hi₀⟩ := hex
  have hfirst_pos : 0 < ∑ i : Fin 3, π i * τ i * (τ i / (1 - τ i) + Real.log (1 - τ i)) * (w i) ^ 2 := by
    have hterm : 0 < π i₀ * τ i₀ * (τ i₀ / (1 - τ i₀) + Real.log (1 - τ i₀)) * (w i₀) ^ 2 := by
      have h1 := div_sub_add_log_pos (hτ i₀).1 (hτ i₀).2
      have h2 : 0 < (w i₀) ^ 2 := sq_pos_of_ne_zero hi₀
      have h3 : 0 < π i₀ := hπ i₀
      have h4 : 0 < τ i₀ := (hτ i₀).1
      positivity
    have hle : π i₀ * τ i₀ * (τ i₀ / (1 - τ i₀) + Real.log (1 - τ i₀)) * (w i₀) ^ 2 ≤
        ∑ i : Fin 3, π i * τ i * (τ i / (1 - τ i) + Real.log (1 - τ i)) * (w i) ^ 2 :=
      Finset.single_le_sum (f := fun i : Fin 3 => π i * τ i * (τ i / (1 - τ i) + Real.log (1 - τ i)) * (w i) ^ 2)
        (fun i _ => by
          have h1 := (div_sub_add_log_pos (hτ i).1 (hτ i).2).le
          have h2 : 0 ≤ (w i) ^ 2 := sq_nonneg _
          have h3 : 0 ≤ π i := (hπ i).le
          have h4 : 0 ≤ τ i := (hτ i).1.le
          positivity) (Finset.mem_univ i₀)
    linarith
  have hsec_nonneg : 0 ≤ (1 / 2 : ℝ) * ∑ i : Fin 3, ∑ j : Fin 3, S i j * τ i * τ j * (w i - w j) ^ 2 := by
    apply mul_nonneg (by norm_num)
    apply Finset.sum_nonneg
    intro i _
    apply Finset.sum_nonneg
    intro j _
    have h1 := hS_nonneg i j
    have h2 := (hτ i).1.le
    have h3 := (hτ j).1.le
    have h4 := sq_nonneg (w i - w j)
    positivity
  linarith

private def deltaS (a b i j : Fin 3) : ℝ :=
  if (i = a ∧ j = b) ∨ (i = b ∧ j = a) then 1
  else if (i = a ∧ j = a) ∨ (i = b ∧ j = b) then -1
  else 0

private lemma deltaS_symm (a b i j : Fin 3) : deltaS a b i j = deltaS a b j i := by
  unfold deltaS
  fin_cases a <;> fin_cases b <;> fin_cases i <;> fin_cases j <;> norm_num

private lemma deltaS_row_sum {a b : Fin 3} (hab : a ≠ b) (i : Fin 3) :
    ∑ j : Fin 3, deltaS a b i j = 0 := by
  unfold deltaS
  fin_cases a <;> fin_cases b <;> fin_cases i <;> simp_all [Fin.sum_univ_three]

private lemma deltaS_bilinear {a b : Fin 3} (hab : a ≠ b) (x y : Fin 3 → ℝ) :
    ∑ i : Fin 3, x i * (∑ j : Fin 3, deltaS a b i j * y j) = -(x a - x b) * (y a - y b) := by
  unfold deltaS
  fin_cases a <;> fin_cases b <;> simp_all [Fin.sum_univ_three] <;> ring

private lemma kkt_pair_zero {π r : Fin 3 → ℝ} {M : Fin 3 → Fin 3 → ℝ} {τ : Fin 3 → ℝ}
    (hπ : IsSimplex π) (hM_int : InInterior π r M) (hτ_max : IsMaxFinalSize π M τ)
    (hτ_open : ∀ j, 0 < τ j ∧ τ j < 1)
    (hopt : ∀ (M' : Fin 3 → Fin 3 → ℝ) (τ' : Fin 3 → ℝ),
      Admissible π r M' → IsMaxFinalSize π M' τ' →
        overallFinalSize π τ' ≤ overallFinalSize π τ)
    {u : Fin 3 → ℝ}
    (hu : jacobianMap π τ (fun i j => π i * M i j) u = π)
    {a b : Fin 3} (hab : a ≠ b) :
    (u a - u b) * (τ a - τ b) = 0 := by
  set S : Fin 3 → Fin 3 → ℝ := fun i j => π i * M i j
  have hS_pos : ∀ i j, 0 < S i j := fun i j => mul_pos (hπ.1 i) (hM_int.2 i j)
  have hS_symm : ∀ i j, S i j = S j i := fun i j => hM_int.1.2.1 i j
  have hlog : ∀ i, -π i * Real.log (1 - τ i) = ∑ j : Fin 3, S i j * τ j :=
    log_eq_of_sol hπ hM_int.1 hτ_max.1 (fun j => (hτ_open j).2)
  set A := jacobianMap π τ S
  have hA_inj : Function.Injective A := by
    intro v1 v2 h
    by_contra hne
    have hsub : v1 - v2 ≠ 0 := sub_ne_zero.mpr hne
    have hpos := jacobianMap_pos_def hπ.1 hτ_open (fun i j => (hS_pos i j).le) hS_symm hlog hsub
    have hzero : A (v1 - v2) = 0 := by rw [map_sub, h, sub_self]
    rw [hzero] at hpos
    simp at hpos
  set A_equiv : (Fin 3 → ℝ) ≃ₗ[ℝ] (Fin 3 → ℝ) := LinearEquiv.ofInjectiveEndo A hA_inj
  set w : Fin 3 → ℝ := fun i => ∑ j : Fin 3, deltaS a b i j * τ j
  set L_lin : (ℝ × (Fin 3 → ℝ)) →ₗ[ℝ] (ℝ × (Fin 3 → ℝ)) :=
    { toFun := fun p => (p.1, A p.2 - p.1 • w)
      map_add' := fun p q => by
        ext
        · rfl
        · simp [map_add, add_smul]
          ring
      map_smul' := fun c p => by
        ext
        · simp
        · simp [map_smul, smul_sub, mul_smul] }
  have hL_inj : Function.Injective L_lin := by
    intro p q h
    have h1 : p.1 = q.1 := by simpa [L_lin] using congr_arg Prod.fst h
    have h2 : A p.2 - p.1 • w = A q.2 - q.1 • w := by simpa [L_lin] using congr_arg Prod.snd h
    rw [h1] at h2
    have h3 : A p.2 = A q.2 := sub_left_inj.mp h2
    exact Prod.ext h1 (hA_inj h3)
  set L : (ℝ × (Fin 3 → ℝ)) ≃L[ℝ] (ℝ × (Fin 3 → ℝ)) :=
    (LinearEquiv.ofInjectiveEndo L_lin hL_inj).toContinuousLinearEquiv
  set Φ : ℝ × (Fin 3 → ℝ) → ℝ × (Fin 3 → ℝ) := fun p =>
    (p.1, fun i => -π i * Real.log (1 - p.2 i) - ∑ j : Fin 3, (S i j + p.1 * deltaS a b i j) * p.2 j)
  have hΦ_zero : Φ (0, τ) = (0, 0) := by
    ext
    · rfl
    · simp only [Φ, zero_mul, add_zero, Pi.zero_apply]
      rw [hlog]
      ring
  have hΦ_deriv : HasStrictFDerivAt Φ (L : (ℝ × (Fin 3 → ℝ)) →L[ℝ] (ℝ × (Fin 3 → ℝ))) (0, τ) := by
    have hfst : HasStrictFDerivAt (fun p : ℝ × (Fin 3 → ℝ) => p.1)
        (ContinuousLinearMap.fst ℝ ℝ (Fin 3 → ℝ)) (0, τ) := hasStrictFDerivAt_fst
    have hsnd_coord : ∀ i : Fin 3,
        HasStrictFDerivAt
          (fun p : ℝ × (Fin 3 → ℝ) =>
            -π i * Real.log (1 - p.2 i) - ∑ j : Fin 3, (S i j + p.1 * deltaS a b i j) * p.2 j)
          ((ContinuousLinearMap.proj i).comp ((ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ)).comp (L : (ℝ × (Fin 3 → ℝ)) →L[ℝ] (ℝ × (Fin 3 → ℝ)))))
          (0, τ) := by
      intro i
      have hproj : ∀ k : Fin 3,
          HasStrictFDerivAt (fun p : ℝ × (Fin 3 → ℝ) => p.2 k)
            ((ContinuousLinearMap.proj k).comp (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ))) (0, τ) :=
        fun k => ((ContinuousLinearMap.proj k).comp (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ))).hasStrictFDerivAt
      have h1sub : HasStrictFDerivAt (fun p : ℝ × (Fin 3 → ℝ) => 1 - p.2 i)
          (-((ContinuousLinearMap.proj i).comp (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ)))) ((0 : ℝ), τ) := by
        have h := (hasStrictFDerivAt_const (1 : ℝ) ((0 : ℝ), τ)).sub (hproj i)
        rwa [zero_sub] at h
      have h1τi : 1 - τ i ≠ 0 := by linarith [(hτ_open i).2]
      have hlog_d := (Real.hasStrictDerivAt_log h1τi).comp_hasStrictFDerivAt ((0 : ℝ), τ) h1sub
      have hterm1 : HasStrictFDerivAt (fun p : ℝ × (Fin 3 → ℝ) => -π i * Real.log (1 - p.2 i))
          ((-π i) • ((1 - τ i)⁻¹ • (-((ContinuousLinearMap.proj i).comp (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ)))))) ((0 : ℝ), τ) :=
        hlog_d.const_mul (-π i)
      have hterm2_j : ∀ j : Fin 3,
          HasStrictFDerivAt (fun p : ℝ × (Fin 3 → ℝ) => (S i j + p.1 * deltaS a b i j) * p.2 j)
            (S i j • ((ContinuousLinearMap.proj j).comp (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ))) +
              (deltaS a b i j * τ j) • ContinuousLinearMap.fst ℝ ℝ (Fin 3 → ℝ)) (0, τ) := by
        intro j
        have hlin : HasStrictFDerivAt (fun p : ℝ × (Fin 3 → ℝ) => S i j + p.1 * deltaS a b i j)
            (deltaS a b i j • ContinuousLinearMap.fst ℝ ℝ (Fin 3 → ℝ)) (0, τ) := by
          have hmul := (hfst.mul_const (deltaS a b i j))
          have hadd := (hasStrictFDerivAt_const (S i j) (0, τ)).add hmul
          exact hadd.congr_fderiv (by apply ContinuousLinearMap.ext; rintro ⟨dε, dσ⟩; simp [mul_comm])
        exact (hlin.mul (hproj j)).congr_fderiv (by apply ContinuousLinearMap.ext; rintro ⟨dε, dσ⟩; simp; ring)
      have hsum_d := HasStrictFDerivAt.sum (u := Finset.univ) (fun j _ => hterm2_j j)
      have hdiff := hterm1.sub hsum_d
      exact hdiff.congr_fderiv (by
        apply ContinuousLinearMap.ext
        rintro ⟨dε, dσ⟩
        change -π i * ((1 - τ i)⁻¹ * -(dσ i)) -
            (∑ x : Fin 3, (S i x * dσ x + deltaS a b i x * τ x * dε)) =
            π i / (1 - τ i) * dσ i - (∑ j : Fin 3, S i j * dσ j) -
            dε * (∑ j : Fin 3, deltaS a b i j * τ j)
        rw [Finset.sum_add_distrib]
        have hsum_eq : ∑ x : Fin 3, deltaS a b i x * τ x * dε = dε * ∑ x : Fin 3, deltaS a b i x * τ x := by
          rw [Finset.mul_sum]
          apply Finset.sum_congr rfl
          intro x _
          ring
        rw [hsum_eq]
        field_simp [h1τi]
        ring)
    have hsnd : HasStrictFDerivAt (fun p : ℝ × (Fin 3 → ℝ) => (Φ p).2)
        ((ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ)).comp (L : (ℝ × (Fin 3 → ℝ)) →L[ℝ] (ℝ × (Fin 3 → ℝ)))) (0, τ) :=
      hasStrictFDerivAt_pi.mpr hsnd_coord
    exact (hfst.prodMk hsnd).congr_fderiv (by apply ContinuousLinearMap.ext; rintro ⟨dε, dσ⟩; rfl)
  set Ψ : ℝ × (Fin 3 → ℝ) → ℝ × (Fin 3 → ℝ) := hΦ_deriv.localInverse Φ L (0, τ)
  set γ : ℝ → Fin 3 → ℝ := fun ε => (Ψ (ε, 0)).2
  have hΨ_zero : Ψ (0, 0) = (0, τ) := by
    have h := hΦ_deriv.localInverse_apply_image
    rwa [hΦ_zero] at h
  have hγ_zero : γ 0 = τ := by
    dsimp [γ]
    rw [hΨ_zero]
  have hΨ_rinv : ∀ᶠ y in 𝓝 ((0 : ℝ), (0 : Fin 3 → ℝ)), Φ (Ψ y) = y := by
    have h := hΦ_deriv.eventually_right_inverse
    rwa [hΦ_zero] at h
  have hΨ_tend : Tendsto Ψ (𝓝 ((0 : ℝ), (0 : Fin 3 → ℝ))) (𝓝 (0, τ)) := by
    have h := hΦ_deriv.localInverse_tendsto
    rwa [hΦ_zero] at h
  have hline_tend : Tendsto (fun ε : ℝ => (ε, (0 : Fin 3 → ℝ))) (𝓝 (0 : ℝ)) (𝓝 ((0 : ℝ), (0 : Fin 3 → ℝ))) :=
    (continuous_id.prodMk continuous_const).tendsto 0
  have hev_rinv : ∀ᶠ ε in 𝓝 (0 : ℝ), Φ (Ψ (ε, 0)) = (ε, 0) :=
    hline_tend.eventually hΨ_rinv
  have hev_open : ∀ᶠ ε in 𝓝 (0 : ℝ), ∀ i : Fin 3, 0 < γ ε i ∧ γ ε i < 1 := by
    have hopen : IsOpen { p : ℝ × (Fin 3 → ℝ) | ∀ i : Fin 3, 0 < p.2 i ∧ p.2 i < 1 } := by
      have heq : { p : ℝ × (Fin 3 → ℝ) | ∀ i : Fin 3, 0 < p.2 i ∧ p.2 i < 1 } =
          ⋂ i : Fin 3, { p : ℝ × (Fin 3 → ℝ) | 0 < p.2 i } ∩ { p : ℝ × (Fin 3 → ℝ) | p.2 i < 1 } := by
        ext p; simp
      rw [heq]
      apply isOpen_iInter_of_finite
      intro i
      exact (isOpen_lt continuous_const ((continuous_apply i).comp continuous_snd)).inter
        (isOpen_lt ((continuous_apply i).comp continuous_snd) continuous_const)
    have hmem : (0, τ) ∈ { p : ℝ × (Fin 3 → ℝ) | ∀ i : Fin 3, 0 < p.2 i ∧ p.2 i < 1 } := hτ_open
    exact (hΨ_tend.comp hline_tend).eventually (hopen.mem_nhds hmem)
  have hev_adm : ∀ᶠ ε in 𝓝 (0 : ℝ), ∀ i j : Fin 3, 0 ≤ S i j + ε * deltaS a b i j := by
    have hopen : IsOpen { ε : ℝ | ∀ i j : Fin 3, 0 < S i j + ε * deltaS a b i j } := by
      have heq : { ε : ℝ | ∀ i j : Fin 3, 0 < S i j + ε * deltaS a b i j } =
          ⋂ i : Fin 3, ⋂ j : Fin 3, { ε : ℝ | 0 < S i j + ε * deltaS a b i j } := by
        ext ε; simp
      rw [heq]
      apply isOpen_iInter_of_finite; intro i
      apply isOpen_iInter_of_finite; intro j
      exact isOpen_lt continuous_const (continuous_const.add (continuous_id.mul continuous_const))
    have hmem : (0 : ℝ) ∈ { ε : ℝ | ∀ i j : Fin 3, 0 < S i j + ε * deltaS a b i j } := by
      intro i j; simpa using hS_pos i j
    exact Filter.Eventually.mono (hopen.mem_nhds hmem) (fun ε h i j => (h i j).le)
  have hlocal_max : IsLocalMax (fun ε => overallFinalSize π (γ ε)) 0 := by
    filter_upwards [hev_rinv, hev_open, hev_adm] with ε hrinv hopen hadm
    have hfst_eq : (Ψ (ε, 0)).1 = ε := congr_arg Prod.fst hrinv
    have hsnd_eq : ∀ i : Fin 3,
        -π i * Real.log (1 - γ ε i) - ∑ j : Fin 3, (S i j + ε * deltaS a b i j) * γ ε j = 0 := by
      intro i
      have h := congr_fun (congr_arg Prod.snd hrinv) i
      dsimp [Φ] at h
      rw [hfst_eq] at h
      exact h
    set Mε : Fin 3 → Fin 3 → ℝ := fun i j => (S i j + ε * deltaS a b i j) / π i
    have hMε_adm : Admissible π r Mε := by
      refine ⟨?_, ?_, ?_⟩
      · intro i j
        exact div_nonneg (hadm i j) (hπ.1 i).le
      · intro i j
        dsimp [Mε]
        rw [mul_div_cancel₀ _ (hπ.1 i).ne', mul_div_cancel₀ _ (hπ.1 j).ne', hS_symm i j, deltaS_symm a b i j]
      · intro i
        dsimp [Mε]
        rw [← Finset.sum_div, Finset.sum_add_distrib]
        have hδ0 : ∑ j : Fin 3, ε * deltaS a b i j = 0 := by
          rw [← Finset.mul_sum, deltaS_row_sum hab i, mul_zero]
        have hSrow : ∑ j : Fin 3, S i j = π i * r i := by
          dsimp [S]
          rw [← Finset.mul_sum, hM_int.1.2.2 i]
        rw [hδ0, add_zero, hSrow, mul_div_cancel_left₀ _ (hπ.1 i).ne']
    have hγε_sol : IsFinalSizeSol π Mε (γ ε) := by
      refine ⟨fun j => ⟨(hopen j).1.le, (hopen j).2.le⟩, fun j => ?_⟩
      have hlogj : -π j * Real.log (1 - γ ε j) = ∑ i : Fin 3, (S j i + ε * deltaS a b j i) * γ ε i := by
        linarith [hsnd_eq j]
      have hsum_eq : ∑ i : Fin 3, π i * γ ε i * Mε i j / π j =
          (∑ i : Fin 3, (S j i + ε * deltaS a b j i) * γ ε i) / π j := by
        rw [Finset.sum_div]
        apply Finset.sum_congr rfl
        intro i _
        dsimp [Mε]
        have hπi : π i ≠ 0 := (hπ.1 i).ne'
        rw [hS_symm i j, deltaS_symm a b i j]
        field_simp
      rw [hsum_eq, ← hlogj]
      have hπj : π j ≠ 0 := (hπ.1 j).ne'
      have harg : -(-π j * Real.log (1 - γ ε j) / π j) = Real.log (1 - γ ε j) := by
        field_simp
      rw [harg, Real.exp_log (by linarith [(hopen j).2])]
    obtain ⟨τε, hτε_max, _⟩ := exists_unique_maxFinalSize hπ hMε_adm
    have hle1 : overallFinalSize π (γ ε) ≤ overallFinalSize π τε := by
      unfold overallFinalSize
      apply Finset.sum_le_sum
      intro j _
      exact mul_le_mul_of_nonneg_left (hτε_max.2 (γ ε) hγε_sol j) (hπ.1 j).le
    have hle2 : overallFinalSize π τε ≤ overallFinalSize π τ := hopt Mε τε hMε_adm hτε_max
    rw [hγ_zero]
    exact le_trans hle1 hle2
  have hΨ_deriv : HasStrictFDerivAt Ψ (L.symm : (ℝ × (Fin 3 → ℝ)) →L[ℝ] (ℝ × (Fin 3 → ℝ))) (0, 0) := by
    have h := hΦ_deriv.to_localInverse
    rwa [hΦ_zero] at h
  have hline_deriv : HasDerivAt (fun ε : ℝ => (ε, (0 : Fin 3 → ℝ))) (1, (0 : Fin 3 → ℝ)) 0 :=
    (hasDerivAt_id (0 : ℝ)).prodMk (hasDerivAt_const (0 : ℝ) (0 : Fin 3 → ℝ))
  have hcomp_deriv : HasDerivAt (Ψ ∘ fun ε : ℝ => (ε, (0 : Fin 3 → ℝ))) (L.symm (1, 0)) 0 :=
    hΨ_deriv.hasFDerivAt.comp_hasDerivAt 0 hline_deriv
  have hLsymm_val : L.symm (1, 0) = (1, A_equiv.symm w) := by
    apply L.symm_apply_eq.mpr
    have hAw : A (A_equiv.symm w) = w := A_equiv.apply_symm_apply w
    change (1, 0) = (1, A (A_equiv.symm w) - (1 : ℝ) • w)
    simp [hAw]
  have hγ_deriv : ∀ i : Fin 3, HasDerivAt (fun ε => γ ε i) (A_equiv.symm w i) 0 := by
    intro i
    have h1 := ((ContinuousLinearMap.proj i).comp (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ))).hasFDerivAt.comp_hasDerivAt 0 hcomp_deriv
    rw [hLsymm_val] at h1
    exact h1
  have hobj_deriv : HasDerivAt (fun ε => overallFinalSize π (γ ε))
      (∑ i : Fin 3, π i * A_equiv.symm w i) 0 := by
    unfold overallFinalSize
    exact HasDerivAt.sum (u := Finset.univ) (fun i _ => (hγ_deriv i).const_mul (π i))
  have hderiv_zero : ∑ i : Fin 3, π i * A_equiv.symm w i = 0 :=
    hlocal_max.hasDerivAt_eq_zero hobj_deriv
  have hcalc : ∑ i : Fin 3, π i * A_equiv.symm w i = -(u a - u b) * (τ a - τ b) := by
    calc
      ∑ i : Fin 3, π i * A_equiv.symm w i
          = ∑ i : Fin 3, A u i * A_equiv.symm w i := by rw [hu]
      _ = ∑ i : Fin 3, u i * A (A_equiv.symm w) i := (jacobianMap_symm hS_symm u (A_equiv.symm w)).symm
      _ = ∑ i : Fin 3, u i * w i := by
            have hAw : A (A_equiv.symm w) = w := A_equiv.apply_symm_apply w
            rw [hAw]
      _ = -(u a - u b) * (τ a - τ b) := deltaS_bilinear hab u τ
  rw [hcalc] at hderiv_zero
  linarith

theorem proof : type_of% @_root_.Bio.multitype_final_size_detailed_balance_k3.statement := by
  intro π r hπ_pos hπ_sum hr_pos hsuper M hM_adm τ hτ_fs hopt_fs hM_pos
  have hπ : IsSimplex π := ⟨hπ_pos, hπ_sum⟩
  have hM_int : InInterior π r M := ⟨hM_adm, hM_pos⟩
  have hτ_max : IsMaxFinalSize π M τ :=
    ⟨⟨hτ_fs.1, hτ_fs.2.1⟩, fun σ hσ => hτ_fs.2.2 σ hσ.1 hσ.2⟩
  have hopt : ∀ (M' : Fin 3 → Fin 3 → ℝ) (τ' : Fin 3 → ℝ),
      Admissible π r M' → IsMaxFinalSize π M' τ' →
      overallFinalSize π τ' ≤ overallFinalSize π τ := by
    intro M' τ' hM' hτ'
    exact hopt_fs M' τ' hM' ⟨hτ'.1.1, hτ'.1.2, fun x hx1 hx2 => hτ'.2 x ⟨hx1, hx2⟩⟩
  have hτ_open : ∀ j : Fin 3, 0 < τ j ∧ τ j < 1 :=
    tau_pos_of_interior_max hπ hr_pos hsuper hM_int hτ_max hopt
  set S : Fin 3 → Fin 3 → ℝ := fun i j => π i * M i j
  have hS_pos : ∀ i j, 0 < S i j := fun i j => mul_pos (hπ.1 i) (hM_int.2 i j)
  have hS_symm : ∀ i j, S i j = S j i := fun i j => hM_int.1.2.1 i j
  have hS_row : ∀ i, ∑ j : Fin 3, S i j = π i * r i := fun i => by
    dsimp [S]
    rw [← Finset.mul_sum, hM_int.1.2.2 i]
  have hlog : ∀ i, -π i * Real.log (1 - τ i) = ∑ j : Fin 3, S i j * τ j :=
    log_eq_of_sol hπ hM_int.1 hτ_max.1 (fun j => (hτ_open j).2)
  set A := jacobianMap π τ S
  have hA_inj : Function.Injective A := by
    intro v1 v2 h
    by_contra hne
    have hsub : v1 - v2 ≠ 0 := sub_ne_zero.mpr hne
    have hpos := jacobianMap_pos_def hπ.1 hτ_open (fun i j => (hS_pos i j).le) hS_symm hlog hsub
    have hzero : A (v1 - v2) = 0 := by rw [map_sub, h, sub_self]
    rw [hzero] at hpos
    simp at hpos
  set A_equiv : (Fin 3 → ℝ) ≃ₗ[ℝ] (Fin 3 → ℝ) := LinearEquiv.ofInjectiveEndo A hA_inj
  set u : Fin 3 → ℝ := A_equiv.symm π
  have hu : A u = π := A_equiv.apply_symm_apply π
  have hpair : ∀ a b : Fin 3, (u a - u b) * (τ a - τ b) = 0 := by
    intro a b
    by_cases hab : a = b
    · subst hab; simp
    · exact kkt_pair_zero hπ hM_int hτ_max hτ_open hopt hu hab
  have hcases : (∀ a b : Fin 3, u a = u b) ∨ (∀ a b : Fin 3, τ a = τ b) := by
    by_cases hu_const : ∀ a b : Fin 3, u a = u b
    · exact Or.inl hu_const
    · right
      push Not at hu_const
      obtain ⟨a₀, b₀, hab₀⟩ := hu_const
      have hτ_ab : τ a₀ = τ b₀ := by
        have h := hpair a₀ b₀
        rcases mul_eq_zero.mp h with h1 | h2
        · exfalso; exact hab₀ (sub_eq_zero.mp h1)
        · exact sub_eq_zero.mp h2
      have hτ_all : ∀ a : Fin 3, τ a = τ a₀ := by
        intro a
        by_cases ha : u a = u a₀
        · have hab : u a ≠ u b₀ := by rw [ha]; exact hab₀
          have h := hpair a b₀
          rcases mul_eq_zero.mp h with h1 | h2
          · exfalso; exact hab (sub_eq_zero.mp h1)
          · rw [sub_eq_zero.mp h2, hτ_ab]
        · have h := hpair a a₀
          rcases mul_eq_zero.mp h with h1 | h2
          · exfalso; exact ha (sub_eq_zero.mp h1)
          · exact sub_eq_zero.mp h2
      intro a b
      rw [hτ_all a, hτ_all b]
  have hc_exists : ∃ c : ℝ, 0 < c ∧ ∀ j : Fin 3, 1 / (1 - τ j) - r j = c := by
    rcases hcases with hu_const | hτ_const
    · set lam := u 0
      have hu_eq : ∀ j : Fin 3, u j = lam := fun j => hu_const j 0
      have hu_ne : u ≠ 0 := by
        intro hz
        have h0 : A u = 0 := by rw [hz, map_zero]
        rw [hu] at h0
        have := congr_fun h0 0
        simp only [Pi.zero_apply] at this
        linarith [hπ.1 0]
      have hlam_pos : 0 < lam := by
        have hpos := jacobianMap_pos_def hπ.1 hτ_open (fun i j => (hS_pos i j).le) hS_symm hlog hu_ne
        have hsum : ∑ i : Fin 3, u i * A u i = lam := by
          rw [hu]
          have h1 : ∑ i : Fin 3, u i * π i = ∑ i : Fin 3, lam * π i :=
            Finset.sum_congr rfl (fun i _ => by rw [hu_eq i])
          rw [h1, ← Finset.mul_sum, hπ.2, mul_one]
        linarith
      refine ⟨1 / lam, div_pos one_pos hlam_pos, fun j => ?_⟩
      have hj := congr_fun hu j
      simp only [A, jacobianMap, LinearMap.coe_mk, AddHom.coe_mk] at hj
      have hsumj : ∑ k : Fin 3, S j k * u k = lam * (π j * r j) := by
        have h1 : ∑ k : Fin 3, S j k * u k = ∑ k : Fin 3, S j k * lam :=
          Finset.sum_congr rfl (fun k _ => by rw [hu_eq k])
        rw [h1, ← Finset.sum_mul, hS_row j]
        ring
      rw [hu_eq j, hsumj] at hj
      have hπj : π j ≠ 0 := (hπ.1 j).ne'
      have h1τj : 1 - τ j ≠ 0 := by linarith [(hτ_open j).2]
      have hlam_ne : lam ≠ 0 := hlam_pos.ne'
      have hstep : lam * (1 / (1 - τ j) - r j) = 1 := by
        have hmul : π j * (lam * (1 / (1 - τ j) - r j)) = π j * 1 := by
          calc
            π j * (lam * (1 / (1 - τ j) - r j))
                = π j / (1 - τ j) * lam - lam * (π j * r j) := by field_simp
            _ = π j := hj
            _ = π j * 1 := (mul_one _).symm
        exact mul_left_cancel₀ hπj hmul
      rw [eq_div_iff hlam_ne]
      linarith
    · set t := τ 0
      have hτ_eq : ∀ j : Fin 3, τ j = t := fun j => hτ_const j 0
      have ht0 : 0 < t := (hτ_open 0).1
      have ht1 : t < 1 := (hτ_open 0).2
      have hr_eq : ∀ j : Fin 3, r j = -Real.log (1 - t) / t := by
        intro j
        have hj := hlog j
        rw [hτ_eq j] at hj
        have hsumj : ∑ k : Fin 3, S j k * τ k = π j * r j * t := by
          have h1 : ∑ k : Fin 3, S j k * τ k = ∑ k : Fin 3, S j k * t :=
            Finset.sum_congr rfl (fun k _ => by rw [hτ_eq k])
          rw [h1, ← Finset.sum_mul, hS_row j]
        rw [hsumj] at hj
        have hπj : π j ≠ 0 := (hπ.1 j).ne'
        have ht_ne : t ≠ 0 := ht0.ne'
        have hmul : π j * (r j * t) = π j * (-Real.log (1 - t)) := by linarith
        have hrt : r j * t = -Real.log (1 - t) := mul_left_cancel₀ hπj hmul
        field_simp
        linarith
      set c := 1 / (1 - t) - (-Real.log (1 - t) / t)
      have hc_pos : 0 < c := by
        dsimp [c]
        have hpos := div_sub_add_log_pos ht0 ht1
        have h1t : 0 < 1 - t := by linarith
        have heq : 1 / (1 - t) - -Real.log (1 - t) / t = (t / (1 - t) + Real.log (1 - t)) / t := by
          field_simp [ht0.ne', h1t.ne']
          ring
        rw [heq]
        exact div_pos hpos ht0
      refine ⟨c, hc_pos, fun j => ?_⟩
      rw [hτ_eq j, hr_eq j]
  obtain ⟨c, hc_pos, hc_eq⟩ := hc_exists
  have hτ_sum_zero : ∑ j : Fin 3, π j * (-Real.log (1 - τ j) - r j * τ j) = 0 := by
    have h1 : ∑ j : Fin 3, π j * (-Real.log (1 - τ j)) = ∑ j : Fin 3, π j * (r j * τ j) := by
      calc
        ∑ j : Fin 3, π j * (-Real.log (1 - τ j))
            = ∑ j : Fin 3, (-π j * Real.log (1 - τ j)) := Finset.sum_congr rfl (fun j _ => by ring)
        _ = ∑ j : Fin 3, ∑ k : Fin 3, S j k * τ k := Finset.sum_congr rfl (fun j _ => hlog j)
        _ = ∑ k : Fin 3, ∑ j : Fin 3, S k j * τ k := by
              rw [Finset.sum_comm]
              apply Finset.sum_congr rfl; intro k _
              apply Finset.sum_congr rfl; intro j _
              rw [hS_symm j k]
        _ = ∑ k : Fin 3, (∑ j : Fin 3, S k j) * τ k :=
              Finset.sum_congr rfl (fun k _ => (Finset.sum_mul _ _ _).symm)
        _ = ∑ k : Fin 3, π k * (r k * τ k) :=
              Finset.sum_congr rfl (fun k _ => by rw [hS_row k]; ring)
    have h2 : ∑ j : Fin 3, π j * (-Real.log (1 - τ j) - r j * τ j) =
        ∑ j : Fin 3, π j * (-Real.log (1 - τ j)) - ∑ j : Fin 3, π j * (r j * τ j) := by
      simp only [mul_sub, Finset.sum_sub_distrib]
    linarith
  have hIsTauStar : IsTauStar π r (∑ j : Fin 3, π j * τ j) := by
    constructor
    · intro hle
      obtain ⟨j, hj⟩ := hsuper
      exact absurd (hle j) (not_le.mpr hj)
    · intro _
      refine ⟨1 / c, div_pos one_pos hc_pos, ?_, ?_⟩
      · unfold TauStarEq
        have hterm_lhs : ∀ i : Fin 3,
            π i * max (Real.log ((1 + (1 / c) * r i) / (1 / c))) 0 =
              π i * (-Real.log (1 - τ i)) := by
          intro i
          have h1τ : 0 < 1 - τ i := by linarith [(hτ_open i).2]
          have harg : (1 + (1 / c) * r i) / (1 / c) = 1 / (1 - τ i) := by
            have hcr : c + r i = 1 / (1 - τ i) := by linarith [hc_eq i]
            rw [← hcr]
            field_simp [hc_pos.ne']
          rw [harg, one_div, Real.log_inv]
          have hlog_pos : 0 ≤ -Real.log (1 - τ i) := by
            have hle1 : 1 - τ i ≤ 1 := by linarith [(hτ_open i).1]
            have hlog_le : Real.log (1 - τ i) ≤ 0 := Real.log_nonpos h1τ.le hle1
            linarith
          rw [max_eq_left hlog_pos]
        have hterm_rhs : ∀ i : Fin 3,
            r i * π i * max (1 - (1 / c) / (1 + (1 / c) * r i)) 0 =
              π i * (r i * τ i) := by
          intro i
          have h1τ : 0 < 1 - τ i := by linarith [(hτ_open i).2]
          have hcr : c + r i = 1 / (1 - τ i) := by linarith [hc_eq i]
          have hri : 0 < r i := hr_pos i
          have hcr_pos : 0 < c + r i := by linarith
          have hden_pos : 0 < 1 + (1 / c) * r i := by positivity
          have hval : 1 - (1 / c) / (1 + (1 / c) * r i) = τ i := by
            have h1 : (1 / c) / (1 + (1 / c) * r i) = 1 / (c + r i) := by
              field_simp [hc_pos.ne', hcr_pos.ne', hden_pos.ne']
            rw [h1, hcr, one_div_one_div]
            ring
          rw [hval, max_eq_left (hτ_open i).1.le]
          ring
        rw [Finset.sum_congr rfl (fun i _ => hterm_lhs i),
            Finset.sum_congr rfl (fun i _ => hterm_rhs i)]
        have hsub : ∑ j : Fin 3, π j * (-Real.log (1 - τ j)) - ∑ j : Fin 3, π j * (r j * τ j) = 0 := by
          have h2 : ∑ j : Fin 3, π j * (-Real.log (1 - τ j) - r j * τ j) =
              ∑ j : Fin 3, π j * (-Real.log (1 - τ j)) - ∑ j : Fin 3, π j * (r j * τ j) := by
            simp only [mul_sub, Finset.sum_sub_distrib]
          linarith [hτ_sum_zero, h2]
        linarith
      · apply Finset.sum_congr rfl
        intro i _
        have h1τ : 0 < 1 - τ i := by linarith [(hτ_open i).2]
        have hcr : c + r i = 1 / (1 - τ i) := by linarith [hc_eq i]
        have hri : 0 < r i := hr_pos i
        have hcr_pos : 0 < c + r i := by linarith
        have hden_pos : 0 < 1 + (1 / c) * r i := by positivity
        have hval : 1 - (1 / c) / (1 + (1 / c) * r i) = τ i := by
          have h1 : (1 / c) / (1 + (1 / c) * r i) = 1 / (c + r i) := by
            field_simp [hc_pos.ne', hcr_pos.ne', hden_pos.ne']
          rw [h1, hcr, one_div_one_div]
          ring
        rw [hval, max_eq_left (hτ_open i).1.le]
  exact ⟨fun i => (hτ_open i).1, ⟨c, hc_pos, hc_eq⟩, hIsTauStar⟩

end Bio.multitype_final_size_detailed_balance_k3

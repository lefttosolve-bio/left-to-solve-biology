import Mathlib
import Statements.«nimfa-sis-decay-complete-graph-bound»

/-!
Complete Lean 4 proof of `nimfa-sis-decay-complete-graph-bound`
(Persoons-Sensi-Prasse-Van Mieghem, Conjecture 1) for ALL symmetric 0-1 adjacency matrices `A`.

Proof outline:
1. Trajectory invariance: for every `t > 0` and every node `i`, `0 < v t i < 1`:
   - Upper barrier: since `v 0 i = 1` and `(v · i)'(0) = -1 < 0`, `v t i < 1` on `(0, δ]`.
     At any first return `t₁ > 0` where `v t₁ i = 1`, left-approaching from `< 1` requires
     `(v · i)'(t₁) ≥ 0`, contradicting `(v · i)'(t₁) = -1 < 0`.
   - Lower barrier: at any first hit `t₀ > 0` where `v t₀ i = 0`, we have `0 ≤ v t j ≤ 1`
     on `[0, t₀]` for all `j`, so `(e^t * v t i)' = e^t * τ * (1 - v t i) * ∑_j A i j v t j ≥ 0`
     on `[0, t₀]`, forcing `e^{t₀} * v t₀ i ≥ 1 > 0`, contradiction.
2. Potential function `φ(u) = -log(1 - u) - u` and `ψ(u) = u^3 / (1 - u)` on `(0, 1)`:
   - For `t > 0`, `φ'(v_i) * v_i' = -v_i^2 / (1 - v_i) + τ * v_i * ∑_j A_{ij} v_j`.
   - Summing over `i` and applying the Rayleigh hypothesis `τ * (v ⬝ᵥ A *ᵥ v) ≤ v ⬝ᵥ v` gives
     `Z'(t) ≤ -(∑_i ψ(v_i(t))) / n`, where `Z(t) = (∑_i φ(v_i(t))) / n`.
3. Convexity of `ψ ∘ φ⁻¹` (expressed without `φ⁻¹` via the exact tangent inequality):
   for all `u, u₀ ∈ (0, 1)`,
     `ψ(u) - ψ(u₀) ≥ (u₀ * (3 - 2 u₀) / (1 - u₀)) * (φ(u) - φ(u₀))`.
   Setting `u₀(t) = 1 / (1 + t)` gives `D'(t) + ((3 t + 1) / (t (1 + t))) * D(t) ≤ 0`
   for `D(t) = Z(t) - φ(u₀(t))`.
4. Integrating factor `G(t) = t * (1 + t)^2 * D(t)` (with `G(0) = 0`):
   - `G'(t) ≤ 0` for all `t > 0`.
   - Since `(1 - v t i) / t → 1` as `t → 0⁺`, `D(t) → 0` and `G(t) → 0` as `t → 0⁺`.
   - By `antitoneOn_of_deriv_nonpos` on `[0, ∞)`, `G(t) ≤ 0`, hence `Z(t) ≤ φ(u₀(t))`.
5. Tangent inequality for convex `φ` (`φ(u) - φ(u₀) ≥ (u₀ / (1 - u₀)) * (u - u₀)`):
   averaging over `i` yields `(∑_i v_i(t)) / n ≤ u₀(t) = 1 / (1 + t)`.
-/

open Filter Topology
open scoped BigOperators

namespace Bio.nimfa_sis_decay_complete_graph_bound

private noncomputable def phi (u : ℝ) : ℝ :=
  -Real.log (1 - u) - u

private noncomputable def psi (u : ℝ) : ℝ :=
  u ^ 3 / (1 - u)

private lemma hasDerivAt_phi {u : ℝ} (hu1 : u < 1) :
    HasDerivAt phi (u / (1 - u)) u := by
  have h1u : 1 - u ≠ 0 := by linarith
  have hsub : HasDerivAt (fun x : ℝ => 1 - x) (-1) u := by
    have h : HasDerivAt (fun x : ℝ => 1 - x) (0 - 1) u :=
      (hasDerivAt_const u (1 : ℝ)).sub (hasDerivAt_id u)
    rw [show (0 : ℝ) - 1 = -1 by ring] at h
    exact h
  have hlog : HasDerivAt (fun x : ℝ => Real.log (1 - x)) (-1 / (1 - u)) u :=
    hsub.log h1u
  have hneg : HasDerivAt phi (-(-1 / (1 - u)) - 1) u :=
    hlog.neg.sub (hasDerivAt_id u)
  have hval : -(-1 / (1 - u)) - 1 = u / (1 - u) := by
    field_simp [h1u]
    ring
  rw [hval] at hneg
  exact hneg

private lemma hasDerivAt_psi {u : ℝ} (hu1 : u < 1) :
    HasDerivAt psi (u ^ 2 * (3 - 2 * u) / (1 - u) ^ 2) u := by
  have h1u : 1 - u ≠ 0 := by linarith
  have hnum : HasDerivAt (fun x : ℝ => x ^ 3) (3 * u ^ 2) u := by
    have h := hasDerivAt_pow 3 u
    rw [show ((3 : ℕ) : ℝ) * u ^ (3 - 1) = 3 * u ^ 2 by norm_num] at h
    exact h
  have hden : HasDerivAt (fun x : ℝ => 1 - x) (-1) u := by
    have h : HasDerivAt (fun x : ℝ => 1 - x) (0 - 1) u :=
      (hasDerivAt_const u (1 : ℝ)).sub (hasDerivAt_id u)
    rw [show (0 : ℝ) - 1 = -1 by ring] at h
    exact h
  have hdiv : HasDerivAt psi ((3 * u ^ 2 * (1 - u) - u ^ 3 * -1) / (1 - u) ^ 2) u :=
    hnum.div hden h1u
  have hval : (3 * u ^ 2 * (1 - u) - u ^ 3 * -1) / (1 - u) ^ 2 =
      u ^ 2 * (3 - 2 * u) / (1 - u) ^ 2 := by
    ring
  rw [hval] at hdiv
  exact hdiv

private lemma q_strictMono :
    StrictMonoOn (fun u : ℝ => u * (3 - 2 * u) / (1 - u)) (Set.Ioo 0 1) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioo 0 1)
  · intro u hu
    have h1u : 1 - u ≠ 0 := by linarith [hu.2]
    exact (((continuousAt_id.mul (continuousAt_const.sub (continuousAt_const.mul continuousAt_id))).div
      (continuousAt_const.sub continuousAt_id) h1u)).continuousWithinAt
  · intro u hu
    rw [interior_Ioo] at hu
    have h1u : 0 < 1 - u := by linarith [hu.2]
    have hnum : HasDerivAt (fun x : ℝ => x * (3 - 2 * x)) (3 - 4 * u) u := by
      have h1 : HasDerivAt (fun x : ℝ => x * (3 - 2 * x))
          (1 * (3 - 2 * u) + u * (0 - (0 * u + 2 * 1))) u :=
        (hasDerivAt_id u).mul
          ((hasDerivAt_const u (3 : ℝ)).sub ((hasDerivAt_const u (2 : ℝ)).mul (hasDerivAt_id u)))
      rw [show 1 * (3 - 2 * u) + u * (0 - (0 * u + 2 * 1)) = 3 - 4 * u by ring] at h1
      exact h1
    have hden : HasDerivAt (fun x : ℝ => 1 - x) (-1) u := by
      have h : HasDerivAt (fun x : ℝ => 1 - x) (0 - 1) u :=
        (hasDerivAt_const u (1 : ℝ)).sub (hasDerivAt_id u)
      rw [show (0 : ℝ) - 1 = -1 by ring] at h
      exact h
    have hdiv : HasDerivAt (fun u : ℝ => u * (3 - 2 * u) / (1 - u))
        (((3 - 4 * u) * (1 - u) - u * (3 - 2 * u) * -1) / (1 - u) ^ 2) u :=
      hnum.div hden h1u.ne'
    rw [hdiv.deriv]
    have hpos_num : 0 < (3 - 4 * u) * (1 - u) - u * (3 - 2 * u) * -1 := by
      nlinarith [sq_nonneg (1 - u)]
    exact div_pos hpos_num (sq_pos_of_pos h1u)

private lemma phi_tangent_ineq {u u0 : ℝ} (hu : u ∈ Set.Ioo 0 1) (hu0 : u0 ∈ Set.Ioo 0 1) :
    u0 / (1 - u0) * (u - u0) ≤ phi u - phi u0 := by
  let f : ℝ → ℝ := fun x => phi x - phi u0 - u0 / (1 - u0) * (x - u0)
  have hf_deriv : ∀ x ∈ Set.Ioo (0 : ℝ) 1,
      HasDerivAt f (x / (1 - x) - u0 / (1 - u0)) x := by
    intro x hx
    have h1 : HasDerivAt (fun y : ℝ => phi y - phi u0) (x / (1 - x)) x := by
      have h : HasDerivAt (fun y : ℝ => phi y - phi u0) (x / (1 - x) - 0) x :=
        (hasDerivAt_phi hx.2).sub (hasDerivAt_const x (phi u0))
      rw [sub_zero] at h
      exact h
    have h2 : HasDerivAt (fun y : ℝ => u0 / (1 - u0) * (y - u0)) (u0 / (1 - u0)) x := by
      have h : HasDerivAt (fun y : ℝ => u0 / (1 - u0) * (y - u0)) (u0 / (1 - u0) * (1 - 0)) x :=
        ((hasDerivAt_id x).sub (hasDerivAt_const x u0)).const_mul (u0 / (1 - u0))
      rw [show u0 / (1 - u0) * (1 - 0) = u0 / (1 - u0) by ring] at h
      exact h
    exact h1.sub h2
  have hsign : ∀ x ∈ Set.Ioo (0 : ℝ) 1,
      (x ≤ u0 → x / (1 - x) - u0 / (1 - u0) ≤ 0) ∧
      (u0 ≤ x → 0 ≤ x / (1 - x) - u0 / (1 - u0)) := by
    intro x hx
    have h1x : 0 < 1 - x := by linarith [hx.2]
    have h1u0 : 0 < 1 - u0 := by linarith [hu0.2]
    constructor
    · intro hle
      have hdiv : x / (1 - x) ≤ u0 / (1 - u0) := by
        rw [div_le_div_iff₀ h1x h1u0]
        nlinarith
      linarith
    · intro hge
      have hdiv : u0 / (1 - u0) ≤ x / (1 - x) := by
        rw [div_le_div_iff₀ h1u0 h1x]
        nlinarith
      linarith
  have hge0 : 0 ≤ f u := by
    rcases le_or_gt u u0 with hle | hgt
    · have hant : AntitoneOn f (Set.Icc u u0) := by
        apply antitoneOn_of_deriv_nonpos (convex_Icc u u0)
        · intro x hx
          exact (hf_deriv x ⟨lt_of_lt_of_le hu.1 hx.1, lt_of_le_of_lt hx.2 hu0.2⟩).continuousAt.continuousWithinAt
        · intro x hx
          rw [interior_Icc] at hx
          exact (hf_deriv x ⟨lt_trans hu.1 hx.1, lt_trans hx.2 hu0.2⟩).differentiableAt.differentiableWithinAt
        · intro x hx
          rw [interior_Icc] at hx
          have hxm : x ∈ Set.Ioo (0 : ℝ) 1 := ⟨lt_trans hu.1 hx.1, lt_trans hx.2 hu0.2⟩
          rw [(hf_deriv x hxm).deriv]
          exact (hsign x hxm).1 hx.2.le
      have h := hant (Set.left_mem_Icc.mpr hle) (Set.right_mem_Icc.mpr hle) hle
      simpa [f] using h
    · have hmon : MonotoneOn f (Set.Icc u0 u) := by
        apply monotoneOn_of_deriv_nonneg (convex_Icc u0 u)
        · intro x hx
          exact (hf_deriv x ⟨lt_of_lt_of_le hu0.1 hx.1, lt_of_le_of_lt hx.2 hu.2⟩).continuousAt.continuousWithinAt
        · intro x hx
          rw [interior_Icc] at hx
          exact (hf_deriv x ⟨lt_trans hu0.1 hx.1, lt_trans hx.2 hu.2⟩).differentiableAt.differentiableWithinAt
        · intro x hx
          rw [interior_Icc] at hx
          have hxm : x ∈ Set.Ioo (0 : ℝ) 1 := ⟨lt_trans hu0.1 hx.1, lt_trans hx.2 hu.2⟩
          rw [(hf_deriv x hxm).deriv]
          exact (hsign x hxm).2 hx.1.le
      have h := hmon (Set.left_mem_Icc.mpr hgt.le) (Set.right_mem_Icc.mpr hgt.le) hgt.le
      simpa [f] using h
  dsimp [f] at hge0
  linarith

private lemma psi_phi_tangent_ineq {u u0 : ℝ} (hu : u ∈ Set.Ioo 0 1) (hu0 : u0 ∈ Set.Ioo 0 1) :
    u0 * (3 - 2 * u0) / (1 - u0) * (phi u - phi u0) ≤ psi u - psi u0 := by
  let k : ℝ := u0 * (3 - 2 * u0) / (1 - u0)
  let h : ℝ → ℝ := fun x => psi x - psi u0 - k * (phi x - phi u0)
  have hh_deriv : ∀ x ∈ Set.Ioo (0 : ℝ) 1,
      HasDerivAt h (x / (1 - x) * (x * (3 - 2 * x) / (1 - x) - k)) x := by
    intro x hx
    have h1x : 1 - x ≠ 0 := by linarith [hx.2]
    have h1 := (hasDerivAt_psi hx.2).sub (hasDerivAt_const x (psi u0))
    have h2 := ((hasDerivAt_phi hx.2).sub (hasDerivAt_const x (phi u0))).const_mul k
    have hsub : HasDerivAt h (x ^ 2 * (3 - 2 * x) / (1 - x) ^ 2 - 0 - k * (x / (1 - x) - 0)) x :=
      h1.sub h2
    have hval : x ^ 2 * (3 - 2 * x) / (1 - x) ^ 2 - 0 - k * (x / (1 - x) - 0) =
        x / (1 - x) * (x * (3 - 2 * x) / (1 - x) - k) := by
      field_simp [h1x]
      ring
    rw [hval] at hsub
    exact hsub
  have hge0 : 0 ≤ h u := by
    rcases le_or_gt u u0 with hle | hgt
    · have hant : AntitoneOn h (Set.Icc u u0) := by
        apply antitoneOn_of_deriv_nonpos (convex_Icc u u0)
        · intro x hx
          exact (hh_deriv x ⟨lt_of_lt_of_le hu.1 hx.1, lt_of_le_of_lt hx.2 hu0.2⟩).continuousAt.continuousWithinAt
        · intro x hx
          rw [interior_Icc] at hx
          exact (hh_deriv x ⟨lt_trans hu.1 hx.1, lt_trans hx.2 hu0.2⟩).differentiableAt.differentiableWithinAt
        · intro x hx
          rw [interior_Icc] at hx
          have hxm : x ∈ Set.Ioo (0 : ℝ) 1 := ⟨lt_trans hu.1 hx.1, lt_trans hx.2 hu0.2⟩
          rw [(hh_deriv x hxm).deriv]
          have hfac : 0 ≤ x / (1 - x) := div_nonneg hxm.1.le (by linarith [hxm.2])
          have hq : x * (3 - 2 * x) / (1 - x) ≤ k :=
            q_strictMono.monotoneOn hxm hu0 hx.2.le
          exact mul_nonpos_of_nonneg_of_nonpos hfac (by linarith)
      have hres := hant (Set.left_mem_Icc.mpr hle) (Set.right_mem_Icc.mpr hle) hle
      simpa [h] using hres
    · have hmon : MonotoneOn h (Set.Icc u0 u) := by
        apply monotoneOn_of_deriv_nonneg (convex_Icc u0 u)
        · intro x hx
          exact (hh_deriv x ⟨lt_of_lt_of_le hu0.1 hx.1, lt_of_le_of_lt hx.2 hu.2⟩).continuousAt.continuousWithinAt
        · intro x hx
          rw [interior_Icc] at hx
          exact (hh_deriv x ⟨lt_trans hu0.1 hx.1, lt_trans hx.2 hu.2⟩).differentiableAt.differentiableWithinAt
        · intro x hx
          rw [interior_Icc] at hx
          have hxm : x ∈ Set.Ioo (0 : ℝ) 1 := ⟨lt_trans hu0.1 hx.1, lt_trans hx.2 hu.2⟩
          rw [(hh_deriv x hxm).deriv]
          have hfac : 0 ≤ x / (1 - x) := div_nonneg hxm.1.le (by linarith [hxm.2])
          have hq : k ≤ x * (3 - 2 * x) / (1 - x) :=
            q_strictMono.monotoneOn hu0 hxm hx.1.le
          exact mul_nonneg hfac (by linarith)
      have hres := hmon (Set.left_mem_Icc.mpr hgt.le) (Set.right_mem_Icc.mpr hgt.le) hgt.le
      simpa [h] using hres
  dsimp [h, k] at hge0
  linarith

private lemma nimfa_lt_one {n : ℕ} {A : Matrix (Fin n) (Fin n) ℝ} {τ : ℝ}
    {v : ℝ → Fin n → ℝ}
    (hv_ode : ∀ t i, 0 ≤ t → HasDerivWithinAt (fun s => v s i)
      (-(v t i) + τ * (1 - v t i) * ∑ j, A i j * v t j) (Set.Ici 0) t)
    (hv0 : ∀ i, v 0 i = 1) :
    ∀ t : ℝ, 0 < t → ∀ i : Fin n, v t i < 1 := by
  intro T hT
  have hcont : ∀ i : Fin n, ContinuousOn (fun s => v s i) (Set.Ici 0) :=
    fun i t ht => (hv_ode t i ht).continuousWithinAt
  have hlocal : ∀ i : Fin n, ∃ δ > 0, ∀ t ∈ Set.Ioo (0 : ℝ) δ, v t i < 1 := by
    intro i
    have hd0 : HasDerivWithinAt (fun s => v s i) (-1) (Set.Ici 0) 0 := by
      have h := hv_ode 0 i le_rfl
      simpa [hv0 i] using h
    have htend : Tendsto (fun s => (v s i - v 0 i) / (s - 0)) (𝓝[>] 0) (𝓝 (-1)) := by
      have h := hasDerivWithinAt_iff_tendsto_slope.mp hd0
      rw [show Set.Ici (0 : ℝ) \ {0} = Set.Ioi 0 by ext x; simp [lt_iff_le_and_ne, ne_comm]] at h
      exact h.congr (fun s => by simp [slope_def_field])
    have hlt0 : ∀ᶠ s in 𝓝[>] (0 : ℝ), (v s i - v 0 i) / (s - 0) < 0 :=
      htend.eventually (gt_mem_nhds (by norm_num : (-1 : ℝ) < 0))
    rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff] at hlt0
    obtain ⟨δ, hδ, hball⟩ := hlt0
    refine ⟨δ, hδ, fun t ht => ?_⟩
    have hdist : dist t (0 : ℝ) < δ := by
      rw [Real.dist_eq, sub_zero, abs_of_pos ht.1]
      exact ht.2
    have hneg := hball hdist ht.1
    rw [sub_zero, hv0 i, div_lt_iff₀ ht.1, zero_mul] at hneg
    linarith
  by_contra hnot
  push Not at hnot
  obtain ⟨i0, hi0⟩ := hnot
  let S : Set ℝ := {t ∈ Set.Ioc (0 : ℝ) T | ∃ i : Fin n, 1 ≤ v t i}
  have hS_ne : S.Nonempty := ⟨T, ⟨hT, le_rfl⟩, i0, hi0⟩
  have hS_bdd : BddBelow S := ⟨0, fun t ht => ht.1.1.le⟩
  have hδ_all : ∃ δ > 0, ∀ t ∈ Set.Ioo (0 : ℝ) δ, ∀ i : Fin n, v t i < 1 := by
    choose δ hδ_pos hδ_lt using hlocal
    have hne : (Finset.univ.image δ).Nonempty :=
      ⟨δ i0, Finset.mem_image_of_mem δ (Finset.mem_univ i0)⟩
    let δmin := (Finset.univ.image δ).min' hne
    have hδmin_pos : 0 < δmin := by
      obtain ⟨j, _, hj⟩ := Finset.mem_image.mp (Finset.min'_mem (Finset.univ.image δ) hne)
      dsimp [δmin]
      rw [← hj]
      exact hδ_pos j
    refine ⟨δmin, hδmin_pos, fun t ht i => hδ_lt i t ⟨ht.1, lt_of_lt_of_le ht.2 ?_⟩⟩
    exact Finset.min'_le _ _ (Finset.mem_image_of_mem δ (Finset.mem_univ i))
  obtain ⟨δ, hδ_pos, hδ_lt⟩ := hδ_all
  let t1 := sInf S
  have ht1_ge : min δ T ≤ t1 := by
    apply le_csInf hS_ne
    intro t ht
    by_contra hlt
    push Not at hlt
    obtain ⟨j, hj⟩ := ht.2
    exact not_lt_of_ge hj (hδ_lt t ⟨ht.1.1, lt_of_lt_of_le hlt (min_le_left δ T)⟩ j)
  have ht1_pos : 0 < t1 := lt_of_lt_of_le (lt_min hδ_pos hT) ht1_ge
  have ht1_le : t1 ≤ T := csInf_le hS_bdd ⟨⟨hT, le_rfl⟩, i0, hi0⟩
  have hlt_before : ∀ t ∈ Set.Ioo (0 : ℝ) t1, ∀ i : Fin n, v t i < 1 := by
    intro t ht i
    by_contra hge
    push Not at hge
    have hmem : t ∈ S := ⟨⟨ht.1, le_trans ht.2.le ht1_le⟩, i, hge⟩
    exact not_le_of_gt ht.2 (csInf_le hS_bdd hmem)
  have hex_at_t1 : ∃ i : Fin n, 1 ≤ v t1 i := by
    by_contra hall
    push Not at hall
    have hopen : ∀ i : Fin n, ∃ ε > 0, ∀ t ∈ Set.Ioo (t1 - ε) (t1 + ε), 0 ≤ t → v t i < 1 := by
      intro i
      have hci : ContinuousAt (fun s => v s i) t1 :=
        (hcont i t1 ht1_pos.le).continuousAt (Ici_mem_nhds ht1_pos)
      have hev := hci.eventually (gt_mem_nhds (hall i))
      rw [Metric.eventually_nhds_iff] at hev
      obtain ⟨ε, hε, hball⟩ := hev
      refine ⟨ε, hε, fun t ht _ => hball ?_⟩
      rw [Real.dist_eq, abs_lt]
      constructor <;> linarith [ht.1, ht.2]
    choose ε hε_pos hε_lt using hopen
    have hne : (Finset.univ.image ε).Nonempty :=
      ⟨ε i0, Finset.mem_image_of_mem ε (Finset.mem_univ i0)⟩
    let εmin := (Finset.univ.image ε).min' hne
    have hεmin_pos : 0 < εmin := by
      obtain ⟨j, _, hj⟩ := Finset.mem_image.mp (Finset.min'_mem (Finset.univ.image ε) hne)
      dsimp [εmin]
      rw [← hj]
      exact hε_pos j
    have hlt_eps : ∃ s ∈ S, s < t1 + εmin :=
      exists_lt_of_csInf_lt hS_ne (by linarith)
    obtain ⟨s, hs, hslt⟩ := hlt_eps
    have hsge : t1 ≤ s := csInf_le hS_bdd hs
    obtain ⟨j, hj⟩ := hs.2
    have hεj : εmin ≤ ε j := Finset.min'_le _ _ (Finset.mem_image_of_mem ε (Finset.mem_univ j))
    have hlt1 := hε_lt j s ⟨by linarith, by linarith⟩ hs.1.1.le
    linarith
  obtain ⟨j, hj_ge⟩ := hex_at_t1
  have hj_le : v t1 j ≤ 1 := by
    have hci : ContinuousAt (fun s => v s j) t1 :=
      (hcont j t1 ht1_pos.le).continuousAt (Ici_mem_nhds ht1_pos)
    have htend : Tendsto (fun s => v s j) (𝓝[<] t1) (𝓝 (v t1 j)) :=
      hci.tendsto.mono_left nhdsWithin_le_nhds
    have hev : ∀ᶠ s in 𝓝[<] t1, v s j ≤ 1 := by
      filter_upwards [Ioo_mem_nhdsLT ht1_pos] with s hs
      exact (hlt_before s hs j).le
    exact le_of_tendsto htend hev
  have hj_eq : v t1 j = 1 := le_antisymm hj_le hj_ge
  have hderiv_t1 : HasDerivAt (fun s => v s j) (-1) t1 := by
    have h := (hv_ode t1 j ht1_pos.le).hasDerivAt (Ici_mem_nhds ht1_pos)
    simpa [hj_eq] using h
  have htend_slope : Tendsto (fun s => (v s j - v t1 j) / (s - t1)) (𝓝[<] t1) (𝓝 (-1)) := by
    have hsub : Set.Iio t1 ⊆ {t1}ᶜ := fun s hs => ne_of_lt hs
    have h := (hasDerivAt_iff_tendsto_slope.mp hderiv_t1).mono_left (nhdsWithin_mono t1 hsub)
    exact h.congr (fun s => by simp [slope_def_field])
  have hev_nonneg : ∀ᶠ s in 𝓝[<] t1, 0 ≤ (v s j - v t1 j) / (s - t1) := by
    filter_upwards [Ioo_mem_nhdsLT ht1_pos] with s hs
    have hnum : v s j - v t1 j < 0 := by linarith [hlt_before s hs j, hj_eq]
    have hden : s - t1 < 0 := by linarith [hs.2]
    exact (div_pos_of_neg_of_neg hnum hden).le
  have hnonneg : (0 : ℝ) ≤ -1 := ge_of_tendsto htend_slope hev_nonneg
  linarith

private lemma nimfa_pos {n : ℕ} {A : Matrix (Fin n) (Fin n) ℝ}
    (hA01 : ∀ i j, A i j = 0 ∨ A i j = 1) {τ : ℝ} (hτ : 0 ≤ τ)
    {v : ℝ → Fin n → ℝ}
    (hv_ode : ∀ t i, 0 ≤ t → HasDerivWithinAt (fun s => v s i)
      (-(v t i) + τ * (1 - v t i) * ∑ j, A i j * v t j) (Set.Ici 0) t)
    (hv0 : ∀ i, v 0 i = 1)
    (hv_le1 : ∀ t, 0 ≤ t → ∀ i, v t i ≤ 1) :
    ∀ t : ℝ, 0 ≤ t → ∀ i : Fin n, 0 < v t i := by
  intro T hT
  have hcont : ∀ i : Fin n, ContinuousOn (fun s => v s i) (Set.Ici 0) :=
    fun i t ht => (hv_ode t i ht).continuousWithinAt
  by_contra hnot
  push Not at hnot
  obtain ⟨i0, hi0⟩ := hnot
  let S : Set ℝ := {t ∈ Set.Icc (0 : ℝ) T | ∃ i : Fin n, v t i ≤ 0}
  have hS_ne : S.Nonempty := ⟨T, ⟨hT, le_rfl⟩, i0, hi0⟩
  have hS_bdd : BddBelow S := ⟨0, fun t ht => ht.1.1⟩
  let t0 := sInf S
  have ht0_nonneg : 0 ≤ t0 := le_csInf hS_ne (fun t ht => ht.1.1)
  have ht0_le : t0 ≤ T := csInf_le hS_bdd ⟨⟨hT, le_rfl⟩, i0, hi0⟩
  have hpos_before : ∀ t ∈ Set.Ico (0 : ℝ) t0, ∀ i : Fin n, 0 < v t i := by
    intro t ht i
    by_contra hle
    push Not at hle
    have hmem : t ∈ S := ⟨⟨ht.1, le_trans ht.2.le ht0_le⟩, i, hle⟩
    exact not_le_of_gt ht.2 (csInf_le hS_bdd hmem)
  have ht0_pos : 0 < t0 := by
    have hopen : ∀ i : Fin n, ∃ δ > 0, ∀ t ∈ Set.Ico (0 : ℝ) δ, 0 < v t i := by
      intro i
      have hev := (hcont i 0 (Set.mem_Ici.mpr le_rfl)).eventually
        (lt_mem_nhds (by rw [hv0 i]; norm_num : (0 : ℝ) < v 0 i))
      rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff] at hev
      obtain ⟨δ, hδ, hball⟩ := hev
      refine ⟨δ, hδ, fun t ht => hball ?_ (Set.mem_Ici.mpr ht.1)⟩
      rw [Real.dist_eq, sub_zero, abs_of_nonneg ht.1]
      exact ht.2
    choose δ hδ_pos hδ_posv using hopen
    have hne : (Finset.univ.image δ).Nonempty :=
      ⟨δ i0, Finset.mem_image_of_mem δ (Finset.mem_univ i0)⟩
    let δmin := (Finset.univ.image δ).min' hne
    have hδmin_pos : 0 < δmin := by
      obtain ⟨j, _, hj⟩ := Finset.mem_image.mp (Finset.min'_mem (Finset.univ.image δ) hne)
      dsimp [δmin]
      rw [← hj]
      exact hδ_pos j
    have hle_t0 : δmin ≤ t0 := by
      apply le_csInf hS_ne
      intro t ht
      by_contra hlt
      push Not at hlt
      obtain ⟨j, hj⟩ := ht.2
      have hδj : δmin ≤ δ j := Finset.min'_le _ _ (Finset.mem_image_of_mem δ (Finset.mem_univ j))
      exact not_lt_of_ge hj (hδ_posv j t ⟨ht.1.1, lt_of_lt_of_le hlt hδj⟩)
    exact lt_of_lt_of_le hδmin_pos hle_t0
  have hnonneg_on : ∀ t ∈ Set.Icc (0 : ℝ) t0, ∀ j : Fin n, 0 ≤ v t j := by
    intro t ht j
    rcases eq_or_lt_of_le ht.2 with rfl | hlt
    · have hcj : ContinuousAt (fun s => v s j) t0 :=
        (hcont j t0 ht0_pos.le).continuousAt (Ici_mem_nhds ht0_pos)
      have htend : Tendsto (fun s => v s j) (𝓝[<] t0) (𝓝 (v t0 j)) :=
        hcj.tendsto.mono_left nhdsWithin_le_nhds
      have hev : ∀ᶠ s in 𝓝[<] t0, 0 ≤ v s j := by
        filter_upwards [Ioo_mem_nhdsLT ht0_pos] with s hs
        exact (hpos_before s ⟨hs.1.le, hs.2⟩ j).le
      exact ge_of_tendsto htend hev
    · exact (hpos_before t ⟨ht.1, hlt⟩ j).le
  have hex_at_t0 : ∃ i : Fin n, v t0 i ≤ 0 := by
    by_contra hall
    push Not at hall
    have hopen : ∀ i : Fin n, ∃ ε > 0, ∀ t ∈ Set.Ioo (t0 - ε) (t0 + ε), 0 ≤ t → 0 < v t i := by
      intro i
      have hci : ContinuousAt (fun s => v s i) t0 :=
        (hcont i t0 ht0_pos.le).continuousAt (Ici_mem_nhds ht0_pos)
      have hev := hci.eventually (lt_mem_nhds (hall i))
      rw [Metric.eventually_nhds_iff] at hev
      obtain ⟨ε, hε, hball⟩ := hev
      refine ⟨ε, hε, fun t ht _ => hball ?_⟩
      rw [Real.dist_eq, abs_lt]
      constructor <;> linarith [ht.1, ht.2]
    choose ε hε_pos hε_posv using hopen
    have hne : (Finset.univ.image ε).Nonempty :=
      ⟨ε i0, Finset.mem_image_of_mem ε (Finset.mem_univ i0)⟩
    let εmin := (Finset.univ.image ε).min' hne
    have hεmin_pos : 0 < εmin := by
      obtain ⟨j, _, hj⟩ := Finset.mem_image.mp (Finset.min'_mem (Finset.univ.image ε) hne)
      dsimp [εmin]
      rw [← hj]
      exact hε_pos j
    obtain ⟨s, hs, hslt⟩ := exists_lt_of_csInf_lt hS_ne (by linarith : t0 < t0 + εmin)
    have hsge : t0 ≤ s := csInf_le hS_bdd hs
    obtain ⟨j, hj⟩ := hs.2
    have hεj : εmin ≤ ε j := Finset.min'_le _ _ (Finset.mem_image_of_mem ε (Finset.mem_univ j))
    have hpos := hε_posv j s ⟨by linarith, by linarith⟩ hs.1.1
    linarith
  obtain ⟨j, hj_le0⟩ := hex_at_t0
  have hA_nonneg : ∀ a b : Fin n, 0 ≤ A a b := by
    intro a b
    rcases hA01 a b with h0 | h1 <;> linarith
  let w : ℝ → ℝ := fun s => Real.exp s * v s j
  have hw_mono : MonotoneOn w (Set.Icc 0 t0) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc 0 t0)
    · exact Real.continuous_exp.continuousOn.mul
        ((hcont j).mono (fun s hs => hs.1))
    · intro s hs
      rw [interior_Icc] at hs
      have hd := (Real.hasDerivAt_exp s).mul ((hv_ode s j hs.1.le).hasDerivAt (Ici_mem_nhds hs.1))
      exact hd.differentiableAt.differentiableWithinAt
    · intro s hs
      rw [interior_Icc] at hs
      have hd : HasDerivAt w
          (Real.exp s * v s j +
            Real.exp s * (-(v s j) + τ * (1 - v s j) * ∑ k, A j k * v s k)) s :=
        (Real.hasDerivAt_exp s).mul ((hv_ode s j hs.1.le).hasDerivAt (Ici_mem_nhds hs.1))
      rw [hd.deriv]
      have hval : Real.exp s * v s j +
          Real.exp s * (-(v s j) + τ * (1 - v s j) * ∑ k, A j k * v s k) =
          Real.exp s * τ * (1 - v s j) * ∑ k, A j k * v s k := by ring
      rw [hval]
      have hsum : 0 ≤ ∑ k, A j k * v s k :=
        Finset.sum_nonneg (fun k _ => mul_nonneg (hA_nonneg j k) (hnonneg_on s ⟨hs.1.le, hs.2.le⟩ k))
      have h1v : 0 ≤ 1 - v s j := by linarith [hv_le1 s hs.1.le j]
      exact mul_nonneg (mul_nonneg (mul_nonneg (Real.exp_pos s).le hτ) h1v) hsum
  have hw_ge := hw_mono (Set.left_mem_Icc.mpr ht0_pos.le) (Set.right_mem_Icc.mpr ht0_pos.le) ht0_pos.le
  have hw0 : w 0 = 1 := by simp [w, hv0 j]
  have hwt0 : w t0 ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos t0).le hj_le0
  linarith

theorem proof : type_of% @_root_.Bio.nimfa_sis_decay_complete_graph_bound.statement := by
  intro n hn A _hAsym _hAdiag hA01 τ hτ hRay v hv_ode hv0 t ht
  rcases eq_or_lt_of_le ht with rfl | ht_pos
  · have hn_ne : (n : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hn.ne'
    simp [hv0, hn_ne]
  have hv_lt1 : ∀ s : ℝ, 0 < s → ∀ i : Fin n, v s i < 1 := nimfa_lt_one hv_ode hv0
  have hv_le1 : ∀ s : ℝ, 0 ≤ s → ∀ i : Fin n, v s i ≤ 1 := by
    intro s hs i
    rcases eq_or_lt_of_le hs with rfl | hs_pos
    · rw [hv0 i]
    · exact (hv_lt1 s hs_pos i).le
  have hv_pos : ∀ s : ℝ, 0 ≤ s → ∀ i : Fin n, 0 < v s i := nimfa_pos hA01 hτ hv_ode hv0 hv_le1
  have hn_pos : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr hn
  let u0 : ℝ → ℝ := fun s => 1 / (1 + s)
  let Z : ℝ → ℝ := fun s => (∑ i : Fin n, phi (v s i)) / (n : ℝ)
  let D : ℝ → ℝ := fun s => Z s - phi (u0 s)
  let G : ℝ → ℝ := fun s => if s = 0 then 0 else s * (1 + s) ^ 2 * D s
  have hD_deriv : ∀ s : ℝ, 0 < s →
      ∃ dD : ℝ, HasDerivAt D dD s ∧ dD + (3 * s + 1) / (s * (1 + s)) * D s ≤ 0 := by
    intro s hs
    have hv_in : ∀ i : Fin n, v s i ∈ Set.Ioo (0 : ℝ) 1 :=
      fun i => ⟨hv_pos s hs.le i, hv_lt1 s hs i⟩
    have hu0_in : u0 s ∈ Set.Ioo (0 : ℝ) 1 := by
      dsimp [u0]
      constructor
      · exact div_pos one_pos (by linarith)
      · rw [div_lt_one (by linarith)]
        linarith
    have hphi_v : ∀ i : Fin n, HasDerivAt (fun x => phi (v x i))
        (v s i / (1 - v s i) * (-(v s i) + τ * (1 - v s i) * ∑ j, A i j * v s j)) s := by
      intro i
      exact (hasDerivAt_phi (hv_in i).2).comp s ((hv_ode s i hs.le).hasDerivAt (Ici_mem_nhds hs))
    have hZ_deriv : HasDerivAt Z
        ((∑ i : Fin n, v s i / (1 - v s i) *
          (-(v s i) + τ * (1 - v s i) * ∑ j, A i j * v s j)) / (n : ℝ)) s :=
      ((HasDerivAt.sum (u := Finset.univ) (fun i _ => hphi_v i)).div_const (n : ℝ)).congr_of_eventuallyEq
        (Eventually.of_forall fun x => by simp [Z, Finset.sum_apply])
    have hu0_deriv : HasDerivAt u0 (-1 / (1 + s) ^ 2) s := by
      have hden : HasDerivAt (fun x : ℝ => 1 + x) 1 s := by
        have h : HasDerivAt (fun x : ℝ => 1 + x) (0 + 1) s :=
          (hasDerivAt_const s (1 : ℝ)).add (hasDerivAt_id s)
        rw [zero_add] at h
        exact h
      have h : HasDerivAt u0 ((0 * (1 + s) - 1 * 1) / (1 + s) ^ 2) s :=
        (hasDerivAt_const s (1 : ℝ)).div hden (by linarith : 1 + s ≠ 0)
      rw [show (0 * (1 + s) - 1 * 1) / (1 + s) ^ 2 = -1 / (1 + s) ^ 2 by ring] at h
      exact h
    have hphi_u0 : HasDerivAt (fun x => phi (u0 x)) (-psi (u0 s)) s := by
      have hcomp : HasDerivAt (fun x => phi (u0 x)) (u0 s / (1 - u0 s) * (-1 / (1 + s) ^ 2)) s :=
        (hasDerivAt_phi hu0_in.2).comp s hu0_deriv
      have hval : u0 s / (1 - u0 s) * (-1 / (1 + s) ^ 2) = -psi (u0 s) := by
        dsimp [u0, psi]
        have hs1 : 1 + s ≠ 0 := by linarith
        field_simp [hs.ne', hs1]
      rw [hval] at hcomp
      exact hcomp
    let dZ := (∑ i : Fin n, v s i / (1 - v s i) *
      (-(v s i) + τ * (1 - v s i) * ∑ j, A i j * v s j)) / (n : ℝ)
    refine ⟨dZ - (-psi (u0 s)), hZ_deriv.sub hphi_u0, ?_⟩
    have hterm_eq : ∀ i : Fin n,
        v s i / (1 - v s i) * (-(v s i) + τ * (1 - v s i) * ∑ j, A i j * v s j) =
          -(v s i) ^ 2 / (1 - v s i) + τ * (v s i * ∑ j, A i j * v s j) := by
      intro i
      have h1v : 1 - v s i ≠ 0 := by linarith [(hv_in i).2]
      field_simp [h1v]
    have hsum_Z : ∑ i : Fin n, v s i / (1 - v s i) *
        (-(v s i) + τ * (1 - v s i) * ∑ j, A i j * v s j) ≤ -(∑ i : Fin n, psi (v s i)) := by
      rw [Finset.sum_congr rfl (fun i _ => hterm_eq i), Finset.sum_add_distrib, ← Finset.mul_sum]
      have hray := hRay (v s)
      have hpsi_eq : ∑ i : Fin n, (-(v s i) ^ 2 / (1 - v s i) + v s i * v s i) =
          -(∑ i : Fin n, psi (v s i)) := by
        rw [← Finset.sum_neg_distrib]
        apply Finset.sum_congr rfl
        intro i _
        have h1v : 1 - v s i ≠ 0 := by linarith [(hv_in i).2]
        dsimp [psi]
        field_simp [h1v]
        ring
      rw [← hpsi_eq, Finset.sum_add_distrib]
      linarith
    have hdZ_le : dZ ≤ -(∑ i : Fin n, psi (v s i)) / (n : ℝ) :=
      div_le_div_of_nonneg_right hsum_Z hn_pos.le
    have hk_eq : u0 s * (3 - 2 * u0 s) / (1 - u0 s) = (3 * s + 1) / (s * (1 + s)) := by
      dsimp [u0]
      have hs1 : 1 + s ≠ 0 := by linarith
      field_simp [hs.ne', hs1]
      ring
    have htan_sum : (3 * s + 1) / (s * (1 + s)) * ∑ i : Fin n, (phi (v s i) - phi (u0 s)) ≤
        ∑ i : Fin n, (psi (v s i) - psi (u0 s)) := by
      rw [Finset.mul_sum]
      apply Finset.sum_le_sum
      intro i _
      rw [← hk_eq]
      exact psi_phi_tangent_ineq (hv_in i) hu0_in
    have havg_phi : (∑ i : Fin n, (phi (v s i) - phi (u0 s))) / (n : ℝ) = D s := by
      dsimp [D, Z]
      rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      field_simp [hn_pos.ne']
    have havg_psi : (∑ i : Fin n, (psi (v s i) - psi (u0 s))) / (n : ℝ) =
        (∑ i : Fin n, psi (v s i)) / (n : ℝ) - psi (u0 s) := by
      rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      field_simp [hn_pos.ne']
    have htan_avg : (3 * s + 1) / (s * (1 + s)) * D s ≤
        (∑ i : Fin n, psi (v s i)) / (n : ℝ) - psi (u0 s) := by
      have hdiv := div_le_div_of_nonneg_right htan_sum hn_pos.le
      rw [mul_div_assoc, havg_phi, havg_psi] at hdiv
      exact hdiv
    rw [neg_div] at hdZ_le
    linarith
  have hG_deriv : ∀ s : ℝ, 0 < s → ∃ dG : ℝ, HasDerivAt G dG s ∧ dG ≤ 0 := by
    intro s hs
    obtain ⟨dD, hdD, hdD_ineq⟩ := hD_deriv s hs
    have hmul_deriv : HasDerivAt (fun x : ℝ => x * (1 + x) ^ 2) ((1 + s) * (3 * s + 1)) s := by
      have hadd : HasDerivAt (fun x : ℝ => 1 + x) 1 s := by
        have h : HasDerivAt (fun x : ℝ => 1 + x) (0 + 1) s :=
          (hasDerivAt_const s (1 : ℝ)).add (hasDerivAt_id s)
        rw [zero_add] at h
        exact h
      have h1 : HasDerivAt (fun x : ℝ => (1 + x) ^ 2) (2 * (1 + s)) s := by
        have h : HasDerivAt (fun x : ℝ => (1 + x) ^ 2) (((2 : ℕ) : ℝ) * (1 + s) ^ (2 - 1) * 1) s :=
          (hasDerivAt_pow 2 (1 + s)).comp s hadd
        rw [show ((2 : ℕ) : ℝ) * (1 + s) ^ (2 - 1) * 1 = 2 * (1 + s) by simp] at h
        exact h
      have h2 : HasDerivAt (fun x : ℝ => x * (1 + x) ^ 2)
          (1 * (1 + s) ^ 2 + s * (2 * (1 + s))) s :=
        (hasDerivAt_id s).mul h1
      rw [show 1 * (1 + s) ^ 2 + s * (2 * (1 + s)) = (1 + s) * (3 * s + 1) by ring] at h2
      exact h2
    have hprod := hmul_deriv.mul hdD
    have hG_eq : G =ᶠ[𝓝 s] fun x => x * (1 + x) ^ 2 * D x := by
      filter_upwards [Ioi_mem_nhds hs] with x hx
      have hx' : 0 < x := hx
      simp [G, hx'.ne']
    have hGd : HasDerivAt G ((1 + s) * (3 * s + 1) * D s + s * (1 + s) ^ 2 * dD) s :=
      hprod.congr_of_eventuallyEq hG_eq
    refine ⟨(1 + s) * (3 * s + 1) * D s + s * (1 + s) ^ 2 * dD, hGd, ?_⟩
    have hfac : (1 + s) * (3 * s + 1) * D s + s * (1 + s) ^ 2 * dD =
        s * (1 + s) ^ 2 * (dD + (3 * s + 1) / (s * (1 + s)) * D s) := by
      have hs1 : 1 + s ≠ 0 := by linarith
      field_simp [hs.ne', hs1]
      ring
    rw [hfac]
    exact mul_nonpos_of_nonneg_of_nonpos (by positivity) hdD_ineq
  have hG_tendsto_zero : Tendsto G (𝓝[>] 0) (𝓝 0) := by
    have hD_tendsto : Tendsto D (𝓝[>] 0) (𝓝 0) := by
      have hterm : ∀ i : Fin n, Tendsto (fun s => phi (v s i) - phi (u0 s)) (𝓝[>] 0) (𝓝 0) := by
        intro i
        have hd0 : HasDerivWithinAt (fun s => v s i) (-1) (Set.Ici 0) 0 := by
          simpa [hv0 i] using hv_ode 0 i le_rfl
        have hslope : Tendsto (fun s => (1 - v s i) / s) (𝓝[>] 0) (𝓝 1) := by
          have h := hasDerivWithinAt_iff_tendsto_slope.mp hd0
          rw [show Set.Ici (0 : ℝ) \ {0} = Set.Ioi 0 by ext x; simp [lt_iff_le_and_ne, ne_comm]] at h
          have h' : Tendsto (fun s => (v s i - 1) / s) (𝓝[>] 0) (𝓝 (-1)) :=
            h.congr (fun s => by simp [slope_def_field, hv0 i])
          have hneg : Tendsto (fun s => -((v s i - 1) / s)) (𝓝[>] 0) (𝓝 1) := by
            simpa using h'.neg
          exact hneg.congr (fun s => by ring)
        have hlog1 : Tendsto (fun s => Real.log ((1 - v s i) / s)) (𝓝[>] 0) (𝓝 0) := by
          have h := (Real.continuousAt_log one_ne_zero).tendsto.comp hslope
          simpa only [Function.comp_def, Real.log_one] using h
        have hlog2 : Tendsto (fun s => Real.log (1 / (1 + s))) (𝓝[>] 0) (𝓝 0) := by
          have h1 : Tendsto (fun s : ℝ => 1 / (1 + s)) (𝓝[>] 0) (𝓝 1) := by
            have hc : ContinuousAt (fun s : ℝ => 1 / (1 + s)) 0 :=
              continuousAt_const.div (continuousAt_const.add continuousAt_id) (by norm_num)
            simpa using hc.tendsto.mono_left nhdsWithin_le_nhds
          have h := (Real.continuousAt_log one_ne_zero).tendsto.comp h1
          simpa only [Function.comp_def, Real.log_one] using h
        have hv_lim : Tendsto (fun s => v s i) (𝓝[>] 0) (𝓝 1) := by
          have h := hd0.continuousWithinAt.tendsto.mono_left
            (nhdsWithin_mono (0 : ℝ) (Set.Ioi_subset_Ici_self : Set.Ioi (0 : ℝ) ⊆ Set.Ici 0))
          simpa [hv0 i] using h
        have hu0_lim : Tendsto u0 (𝓝[>] 0) (𝓝 1) := by
          have hc : ContinuousAt u0 0 :=
            continuousAt_const.div (continuousAt_const.add continuousAt_id) (by norm_num)
          simpa [u0] using hc.tendsto.mono_left nhdsWithin_le_nhds
        have hcomb : Tendsto (fun s => -Real.log ((1 - v s i) / s) + Real.log (1 / (1 + s)) - v s i + u0 s)
            (𝓝[>] 0) (𝓝 (-0 + 0 - 1 + 1)) :=
          ((hlog1.neg.add hlog2).sub hv_lim).add hu0_lim
        have hcomb' : Tendsto (fun s => -Real.log ((1 - v s i) / s) + Real.log (1 / (1 + s)) - v s i + u0 s)
            (𝓝[>] 0) (𝓝 0) := by simpa using hcomb
        refine hcomb'.congr' ?_
        filter_upwards [self_mem_nhdsWithin] with s hs
        have hs' : 0 < s := hs
        have h1v : 0 < 1 - v s i := by linarith [hv_lt1 s hs' i]
        have hs1 : 0 < 1 + s := by linarith [hs']
        have h1u : 1 - u0 s = s / (1 + s) := by
          dsimp [u0]
          field_simp [hs1.ne']
          ring
        dsimp [phi]
        rw [Real.log_div h1v.ne' hs'.ne', h1u, Real.log_div hs'.ne' hs1.ne',
            Real.log_div one_ne_zero hs1.ne', Real.log_one]
        ring
      have hsum : Tendsto (fun s => (∑ i : Fin n, (phi (v s i) - phi (u0 s))) / (n : ℝ))
          (𝓝[>] 0) (𝓝 0) := by
        have h1 := tendsto_finsetSum Finset.univ (fun i _ => hterm i)
        have h2 := h1.div_const (n : ℝ)
        simpa using h2
      refine hsum.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with s _
      dsimp [D, Z]
      rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      field_simp [hn_pos.ne']
    have hmul : Tendsto (fun s : ℝ => s * (1 + s) ^ 2 * D s) (𝓝[>] 0) (𝓝 (0 * (1 + 0) ^ 2 * 0)) := by
      have hc : ContinuousAt (fun s : ℝ => s * (1 + s) ^ 2) 0 :=
        continuousAt_id.mul ((continuousAt_const.add continuousAt_id).pow 2)
      exact (hc.tendsto.mono_left nhdsWithin_le_nhds).mul hD_tendsto
    have hmul' : Tendsto (fun s : ℝ => s * (1 + s) ^ 2 * D s) (𝓝[>] 0) (𝓝 0) := by
      simpa using hmul
    refine hmul'.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : 0 < s := hs
    simp [G, hs'.ne']
  have hG_cont : ContinuousOn G (Set.Ici 0) := by
    intro s hs
    rcases eq_or_lt_of_le (Set.mem_Ici.mp hs) with rfl | hs_pos
    · have h0 : G 0 = 0 := by simp [G]
      have hIci : Set.Ici (0 : ℝ) = Set.Ioi 0 ∪ {0} := by
        ext x
        simp [le_iff_lt_or_eq, eq_comm]
      rw [ContinuousWithinAt, h0, hIci, nhdsWithin_union, nhdsWithin_singleton]
      exact Tendsto.sup hG_tendsto_zero (by simpa [h0] using tendsto_pure_nhds G 0)
    · obtain ⟨_, hGd, _⟩ := hG_deriv s hs_pos
      exact hGd.continuousAt.continuousWithinAt
  have hG_anti : AntitoneOn G (Set.Ici 0) := by
    apply antitoneOn_of_deriv_nonpos (convex_Ici 0) hG_cont
    · intro s hs
      rw [interior_Ici] at hs
      obtain ⟨_, hGd, _⟩ := hG_deriv s hs
      exact hGd.differentiableAt.differentiableWithinAt
    · intro s hs
      rw [interior_Ici] at hs
      obtain ⟨dG, hGd, hdG_le⟩ := hG_deriv s hs
      rw [hGd.deriv]
      exact hdG_le
  have hGt_le : G t ≤ 0 := by
    have h := hG_anti (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr ht_pos.le) ht_pos.le
    simpa [G] using h
  have hDt_le : D t ≤ 0 := by
    simp only [G, ht_pos.ne', ↓reduceIte] at hGt_le
    have hfac : 0 < t * (1 + t) ^ 2 := by positivity
    nlinarith
  have hu0t_in : u0 t ∈ Set.Ioo (0 : ℝ) 1 := by
    dsimp [u0]
    exact ⟨div_pos one_pos (by linarith), (div_lt_one (by linarith)).mpr (by linarith)⟩
  have hphi_sum : u0 t / (1 - u0 t) * ∑ i : Fin n, (v t i - u0 t) ≤
      ∑ i : Fin n, (phi (v t i) - phi (u0 t)) := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    exact phi_tangent_ineq ⟨hv_pos t ht_pos.le i, hv_lt1 t ht_pos i⟩ hu0t_in
  have hphi_avg : u0 t / (1 - u0 t) * ((∑ i : Fin n, v t i) / (n : ℝ) - u0 t) ≤ D t := by
    have hdiv := div_le_div_of_nonneg_right hphi_sum hn_pos.le
    have hlhs : (u0 t / (1 - u0 t) * ∑ i : Fin n, (v t i - u0 t)) / (n : ℝ) =
        u0 t / (1 - u0 t) * ((∑ i : Fin n, v t i) / (n : ℝ) - u0 t) := by
      rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      field_simp [hn_pos.ne']
    have hrhs : (∑ i : Fin n, (phi (v t i) - phi (u0 t))) / (n : ℝ) = D t := by
      dsimp [D, Z]
      rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      field_simp [hn_pos.ne']
    rw [hlhs, hrhs] at hdiv
    exact hdiv
  have hfac_pos : 0 < u0 t / (1 - u0 t) := div_pos hu0t_in.1 (by linarith [hu0t_in.2])
  have hprod_le : u0 t / (1 - u0 t) * ((∑ i : Fin n, v t i) / (n : ℝ) - u0 t) ≤ 0 :=
    le_trans hphi_avg hDt_le
  have hsub_le : (∑ i : Fin n, v t i) / (n : ℝ) - u0 t ≤ 0 :=
    nonpos_of_mul_nonpos_right hprod_le hfac_pos
  dsimp [u0] at hsub_le
  linarith

end Bio.nimfa_sis_decay_complete_graph_bound

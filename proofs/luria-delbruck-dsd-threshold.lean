import Mathlib
import Statements.«luria-delbruck-dsd-threshold»

namespace Bio.luria_delbruck_dsd_threshold

noncomputable def aSeq (n : ℕ) : ℝ := Real.log (((n : ℝ) + 1) / (n : ℝ))

noncomputable def Efun (n : ℕ) (g : ℝ) : ℝ :=
  Real.exp (g * aSeq n) + (1 + 1 / (n : ℝ)) * Real.exp (-g * aSeq (n + 1))
    - (2 + 1 / (n : ℝ))

lemma aux_pos {n : ℕ} (hn : 1 ≤ n) : (0 : ℝ) < n := Nat.cast_pos.mpr hn

lemma psi_eq_exp (g x : ℝ) (hx : 0 < x) :
    psi g x = x * (Real.exp (-g * Real.log x) - Real.exp (-g * Real.log (x + 1))) := by
  unfold psi
  rw [Real.rpow_def_of_pos hx, Real.rpow_def_of_pos (by positivity)]
  congr 2 <;> ring_nf

lemma log_ineq {t : ℝ} (ht : 0 < t) : t / (1 + t) < Real.log (1 + t) := by
  have h := Real.log_lt_sub_one_of_pos (show (0:ℝ) < (1 + t)⁻¹ by positivity)
    (by rw [ne_eq, inv_eq_one]; linarith)
  rw [Real.log_inv] at h
  have h2 : (1 + t)⁻¹ - 1 = -(t / (1 + t)) := by field_simp; ring
  linarith

lemma aux_aSeq {n : ℕ} (hn : 1 ≤ n) : aSeq n = Real.log (1 + 1 / (n : ℝ)) := by
  unfold aSeq
  congr 1
  field_simp

lemma aSeq_pos {n : ℕ} (hn : 1 ≤ n) : 0 < aSeq n := by
  rw [aux_aSeq hn]
  exact Real.log_pos (lt_add_of_pos_right 1 (one_div_pos.mpr (aux_pos hn)))

lemma aSeq_eq {n : ℕ} (hn : 1 ≤ n) :
    aSeq n = Real.log ((n : ℝ) + 1) - Real.log (n : ℝ) := by
  unfold aSeq
  exact Real.log_div (by positivity) (ne_of_gt (aux_pos hn))

lemma h_hasDerivAt {x : ℝ} (hx : 0 < x) :
    HasDerivAt (fun y : ℝ => y * Real.log (1 + 1 / y))
      (Real.log (1 + 1 / x) - 1 / (x + 1)) x := by
  have h1 : HasDerivAt (fun y : ℝ => 1 + 1 / y) (-(x ^ 2)⁻¹) x := by
    simpa using (hasDerivAt_inv (ne_of_gt hx)).const_add (1 : ℝ)
  have hmul := (hasDerivAt_id x).mul (h1.log (by positivity))
  refine hmul.congr_deriv ?_
  simp only [id_eq, one_mul]
  rw [show x * ((-(x ^ 2)⁻¹) / (1 + 1 / x)) = -(1 / (x + 1)) by
    field_simp]
  ring

lemma h_strictMonoOn :
    StrictMonoOn (fun x : ℝ => x * Real.log (1 + 1 / x)) (Set.Ioi 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioi 0)
  · intro x hx
    exact (h_hasDerivAt hx).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    have hx' : 0 < x := hx
    rw [(h_hasDerivAt hx').deriv]
    have hlog := log_ineq (t := 1 / x) (by positivity)
    rw [show (1 / x) / (1 + 1 / x) = 1 / (x + 1) by
      field_simp] at hlog
    linarith

lemma nat_aSeq_mul_lt {n : ℕ} (hn : 1 ≤ n) :
    (n : ℝ) * aSeq n < ((n : ℝ) + 1) * aSeq (n + 1) := by
  have key := h_strictMonoOn (Set.mem_Ioi.mpr (aux_pos hn))
    (Set.mem_Ioi.mpr (by positivity)) (lt_add_one _)
  rw [aux_aSeq hn, aux_aSeq (n := n + 1) (by omega)]
  push_cast
  exact key

lemma aux_exp {p q r : ℝ} (h : p + q = r) : Real.exp p * Real.exp q = Real.exp r := by
  rw [← Real.exp_add, h]

lemma psi_sub_psi_succ (n : ℕ) (hn : 1 ≤ n) (g : ℝ) :
    psi g (n : ℝ) - psi g ((n : ℝ) + 1)
      = (n : ℝ) * ((n : ℝ) + 1) ^ (-g) * Efun n g := by
  have hN := aux_pos hn
  have hb := aSeq_eq (n := n + 1) (by omega)
  push_cast at hb
  rw [psi_eq_exp g (n : ℝ) hN, psi_eq_exp g ((n : ℝ) + 1) (by positivity)]
  unfold Efun
  rw [aSeq_eq hn, hb,
    Real.rpow_def_of_pos (by positivity)]
  have e1 := aux_exp (show Real.log ((n : ℝ) + 1) * -g
      + g * (Real.log ((n : ℝ) + 1) - Real.log (n : ℝ)) = -g * Real.log (n : ℝ) by ring)
  have e2 := aux_exp (show Real.log ((n : ℝ) + 1) * -g
      + -g * (Real.log ((n : ℝ) + 1 + 1) - Real.log ((n : ℝ) + 1))
        = -g * Real.log ((n : ℝ) + 1 + 1) by ring)
  rw [show (n : ℝ) * Real.exp (Real.log ((n : ℝ) + 1) * -g)
        * (Real.exp (g * (Real.log ((n : ℝ) + 1) - Real.log (n : ℝ)))
          + (1 + 1 / (n : ℝ))
            * Real.exp (-g * (Real.log ((n : ℝ) + 1 + 1) - Real.log ((n : ℝ) + 1)))
          - (2 + 1 / (n : ℝ)))
      = (n : ℝ) * (Real.exp (Real.log ((n : ℝ) + 1) * -g)
          * Real.exp (g * (Real.log ((n : ℝ) + 1) - Real.log (n : ℝ))))
        + ((n : ℝ) + 1) * (Real.exp (Real.log ((n : ℝ) + 1) * -g)
          * Real.exp (-g * (Real.log ((n : ℝ) + 1 + 1) - Real.log ((n : ℝ) + 1))))
        - (2 * (n : ℝ) + 1) * Real.exp (Real.log ((n : ℝ) + 1) * -g) by
    field_simp, e1, e2]
  ring_nf
lemma Efun_zero (n : ℕ) : Efun n 0 = 0 := by
  simp only [Efun, zero_mul, Real.exp_zero, neg_zero, mul_one]; ring

lemma Efun_one {n : ℕ} (hn : 1 ≤ n) :
    Efun n 1 = 1 / ((n : ℝ) * ((n : ℝ) + 2)) := by
  have hN : (0 : ℝ) < (n : ℝ) := by exact_mod_cast (by omega : 0 < n)
  have h1 : Real.exp (aSeq n) = ((n : ℝ) + 1) / (n : ℝ) := by
    unfold aSeq; rw [Real.exp_log (by positivity)]
  have h2 : Real.exp (-1 * aSeq (n + 1)) = ((n : ℝ) + 1) / ((n : ℝ) + 1 + 1) := by
    have e : Real.exp (aSeq (n + 1)) = ((n : ℝ) + 1 + 1) / ((n : ℝ) + 1) := by
      unfold aSeq; push_cast; rw [Real.exp_log (by positivity)]
    rw [neg_one_mul, Real.exp_neg, e, inv_div]
  unfold Efun
  rw [one_mul, h1, h2]
  field_simp [ne_of_gt hN]
  ring

lemma aux_expDeriv (q g : ℝ) :
    HasDerivAt (fun y : ℝ => Real.exp (y * q)) (Real.exp (g * q) * q) g := by
  simpa using ((hasDerivAt_id g).mul_const q).exp

lemma aux_expNegDeriv (q g : ℝ) :
    HasDerivAt (fun y : ℝ => Real.exp (-y * q)) (Real.exp (-g * q) * (-q)) g := by
  simpa using (((hasDerivAt_id g).neg).mul_const q).exp

lemma Efun_hasDerivAt (n : ℕ) (g : ℝ) :
    HasDerivAt (Efun n)
      (aSeq n * Real.exp (g * aSeq n)
        - (1 + 1 / (n : ℝ)) * aSeq (n + 1) * Real.exp (-g * aSeq (n + 1))) g := by
  have h := ((aux_expDeriv (aSeq n) g).add
    ((aux_expNegDeriv (aSeq (n + 1)) g).const_mul (1 + 1 / (n : ℝ)))).sub_const
    (2 + 1 / (n : ℝ))
  exact h.congr_deriv (by ring)

lemma Efun_deriv (n : ℕ) (g : ℝ) :
    deriv (Efun n) g
      = aSeq n * Real.exp (g * aSeq n)
        - (1 + 1 / (n : ℝ)) * aSeq (n + 1) * Real.exp (-g * aSeq (n + 1)) :=
  (Efun_hasDerivAt n g).deriv

lemma Efun_continuous (n : ℕ) : Continuous (Efun n) := by unfold Efun; fun_prop

lemma E1_hasDerivAt (n : ℕ) (g : ℝ) :
    HasDerivAt
      (fun y : ℝ => aSeq n * Real.exp (y * aSeq n)
        - (1 + 1 / (n : ℝ)) * aSeq (n + 1) * Real.exp (-y * aSeq (n + 1)))
      ((aSeq n) ^ 2 * Real.exp (g * aSeq n)
        + (1 + 1 / (n : ℝ)) * (aSeq (n + 1)) ^ 2 * Real.exp (-g * aSeq (n + 1))) g := by
  have h := (aux_expDeriv (aSeq n) g).const_mul (aSeq n) |>.sub
    ((aux_expNegDeriv (aSeq (n + 1)) g).const_mul ((1 + 1 / (n : ℝ)) * aSeq (n + 1)))
  exact h.congr_deriv (by ring)

lemma Efun_deriv_strictMono {n : ℕ} (hn : 1 ≤ n) :
    StrictMono (deriv (Efun n)) := by
  have ha : 0 < aSeq n := aSeq_pos hn
  have hb : 0 < aSeq (n + 1) := aSeq_pos (by omega)
  have hc : (0 : ℝ) < 1 + 1 / (n : ℝ) := by positivity
  have hder : deriv (Efun n) = _ := funext (Efun_deriv n); rw [hder]
  refine strictMono_of_hasDerivAt_pos (fun g => E1_hasDerivAt n g) fun g => ?_
  positivity

lemma Efun_deriv_zero_neg {n : ℕ} (hn : 1 ≤ n) : deriv (Efun n) 0 < 0 := by
  have hN : (0 : ℝ) < (n : ℝ) := by exact_mod_cast (by omega : 0 < n)
  rw [Efun_deriv]
  simp only [zero_mul, neg_zero, Real.exp_zero, mul_one]
  have hlt : aSeq n < (1 + 1 / (n : ℝ)) * aSeq (n + 1) := by
    have e : (1 : ℝ) + 1 / (n : ℝ) = ((n : ℝ) + 1) / (n : ℝ) := by
      field_simp [ne_of_gt hN]
    rw [e, div_mul_eq_mul_div, lt_div_iff₀ hN]; linarith [nat_aSeq_mul_lt hn]
  linarith

lemma Efun_existsUnique_root (n : ℕ) (hn : 1 ≤ n) :
    ∃! γ : ℝ, 0 < γ ∧ Efun n γ = 0
      ∧ (∀ g : ℝ, 0 < g → g < γ → Efun n g < 0)
      ∧ (∀ g : ℝ, γ < g → 0 < Efun n g) := by
  have ha : 0 < aSeq n := aSeq_pos hn
  have hb : 0 < aSeq (n + 1) := aSeq_pos (by omega)
  have hc : (0 : ℝ) < 1 + 1 / (n : ℝ) := by positivity
  have hm : StrictMono (deriv (Efun n)) := Efun_deriv_strictMono hn
  have h0 : deriv (Efun n) 0 < 0 := Efun_deriv_zero_neg hn
  have hcont : Continuous (Efun n) := Efun_continuous n
  set G : ℝ := (1 + 1 / (n : ℝ)) * aSeq (n + 1) / (aSeq n) ^ 2 + 1 with hG
  have hGpos : 0 < G := by rw [hG]; positivity
  have hkey : (1 + 1 / (n : ℝ)) * aSeq (n + 1)
      < aSeq n * Real.exp (G * aSeq n) := by
    have e : G * aSeq n * aSeq n
        = (1 + 1 / (n : ℝ)) * aSeq (n + 1) + (aSeq n) ^ 2 := by
      rw [hG]; field_simp [ne_of_gt ha]
    have hsq : (0 : ℝ) < (aSeq n) ^ 2 := by positivity
    have h2 : G * aSeq n * aSeq n < aSeq n * Real.exp (G * aSeq n) := by
      have h1 := mul_lt_mul_of_pos_left (lt_add_one (G * aSeq n)) ha
      have h3 := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (G * aSeq n)) ha.le
      linarith
    linarith
  have hGd : 0 < deriv (Efun n) G := by
    rw [Efun_deriv]
    have h1 : Real.exp (-G * aSeq (n + 1)) ≤ 1 := by
      rw [Real.exp_le_one_iff]; simp only [neg_mul]
      exact neg_nonpos.mpr (mul_nonneg hGpos.le hb.le)
    have h2 : (1 + 1 / (n : ℝ)) * aSeq (n + 1) * Real.exp (-G * aSeq (n + 1))
        ≤ (1 + 1 / (n : ℝ)) * aSeq (n + 1) := by
      have hnn : (0 : ℝ) ≤ (1 + 1 / (n : ℝ)) * aSeq (n + 1) := by positivity
      simpa using mul_le_mul_of_nonneg_left h1 hnn
    linarith
  have hcd : Continuous (deriv (Efun n)) := by
    have hder : deriv (Efun n) = _ := funext (Efun_deriv n); rw [hder]; fun_prop
  obtain ⟨g0, hg0mem, hg0eq⟩ :=
    intermediate_value_Icc hGpos.le hcd.continuousOn ⟨h0.le, hGd.le⟩
  have hg0pos : 0 < g0 :=
    hg0mem.1.lt_of_ne (fun h => by rw [← h] at hg0eq; linarith)
  have hanti : StrictAntiOn (Efun n) (Set.Iic g0) := by
    refine strictAntiOn_of_deriv_neg (convex_Iic g0) hcont.continuousOn fun x hx => ?_
    rw [interior_Iic] at hx; exact hg0eq ▸ hm hx
  have hmonoIci : StrictMonoOn (Efun n) (Set.Ici g0) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici g0) hcont.continuousOn fun x hx => ?_
    rw [interior_Ici] at hx; exact hg0eq ▸ hm hx
  have hg0Eneg : Efun n g0 < 0 := by
    have h := hanti hg0pos.le (le_refl g0) hg0pos; rwa [Efun_zero] at h
  have hE1pos : 0 < Efun n 1 := by rw [Efun_one hn]; positivity
  have hg0lt1 : g0 < 1 := by
    by_contra h
    have h' := hanti hg0pos.le (le_of_not_gt h) zero_lt_one
    rw [Efun_zero] at h'; linarith
  obtain ⟨γ, hγmem, hγeq⟩ :=
    intermediate_value_Icc hg0lt1.le hcont.continuousOn ⟨hg0Eneg.le, hE1pos.le⟩
  have hγg0 : g0 < γ :=
    hγmem.1.lt_of_ne (fun h => by rw [h] at hg0Eneg; linarith)
  have hγpos : 0 < γ := hg0pos.trans hγg0
  have hlow : ∀ g : ℝ, 0 < g → g < γ → Efun n g < 0 := by
    intro g hp hlt
    by_cases hle : g ≤ g0
    · rcases hle.eq_or_lt with rfl | h
      · exact hg0Eneg
      · have h' := hanti hg0pos.le hle hp; rwa [Efun_zero] at h'
    · have h' := hmonoIci (lt_of_not_ge hle).le hγg0.le hlt; rwa [hγeq] at h'
  have hhigh : ∀ g : ℝ, γ < g → 0 < Efun n g := by
    intro g hgt
    have h' := hmonoIci hγg0.le (hγg0.trans hgt).le hgt; rwa [hγeq] at h'
  refine ⟨γ, ⟨hγpos, hγeq, hlow, hhigh⟩, ?_⟩
  intro y hy
  rcases lt_trichotomy y γ with h | h | h
  · linarith [hy.2.1, hlow y hy.1 h]
  · exact h
  · linarith [hy.2.1, hhigh y h]
noncomputable def gammaSeq (k : ℕ) : ℝ :=
  Classical.choose (Efun_existsUnique_root (k + 1) (by omega))

lemma gammaSeq_spec (k : ℕ) :
    Efun (k + 1) (gammaSeq k) = 0
      ∧ (∀ g : ℝ, 0 < g → g < gammaSeq k → Efun (k + 1) g < 0)
      ∧ (∀ g : ℝ, gammaSeq k < g → 0 < Efun (k + 1) g) := by
  have h := (Classical.choose_spec
    (Efun_existsUnique_root (k + 1) (by omega))).1
  exact ⟨h.2.1, h.2.2.1, h.2.2.2⟩

lemma gammaSeq_pos (k : ℕ) : 0 < gammaSeq k :=
  (Classical.choose_spec (Efun_existsUnique_root (k + 1) (by omega))).1.1

lemma gammaSeq_lt_one (k : ℕ) : gammaSeq k < 1 := by
  have hE1 : 0 < Efun (k + 1) 1 := by
    rw [Efun_one (by omega)]
    positivity
  have hspec := gammaSeq_spec k
  by_contra hcon
  rcases eq_or_lt_of_le (le_of_not_gt hcon) with h | h
  · have heq := hspec.1
    rw [← h] at heq
    linarith
  · have hlt := hspec.2.1 1 zero_lt_one h
    linarith

lemma aux_psi_diff (k : ℕ) (g : ℝ) :
    psi g ((k : ℝ) + 1) - psi g ((k : ℝ) + 2)
      = ((k : ℝ) + 1) * (((k : ℝ) + 2) ^ (-g)) * Efun (k + 1) g := by
  have h := psi_sub_psi_succ (k + 1) (by omega) g
  push_cast at h
  have e2 : (k : ℝ) + 1 + 1 = (k : ℝ) + 2 := by ring
  rw [e2] at h
  exact h

lemma aux_Efun_pos_iff (k : ℕ) (g : ℝ) (hg : 0 < g) :
    0 < Efun (k + 1) g ↔ gammaSeq k < g := by
  have hspec := gammaSeq_spec k
  constructor
  · intro hpos
    rcases lt_trichotomy g (gammaSeq k) with h | h | h
    · have hneg := hspec.2.1 g hg h
      linarith
    · rw [h] at hpos
      linarith [hspec.1]
    · exact h
  · intro h
    exact hspec.2.2 g h

lemma aux_Efun_eq_iff (k : ℕ) (g : ℝ) (hg : 0 < g) :
    Efun (k + 1) g = 0 ↔ gammaSeq k = g := by
  have hspec := gammaSeq_spec k
  constructor
  · intro hz
    rcases lt_trichotomy g (gammaSeq k) with h | h | h
    · have hneg := hspec.2.1 g hg h
      linarith
    · exact h.symm
    · have hpos := hspec.2.2 g h
      linarith
  · intro h
    rw [← h]
    exact hspec.1

lemma psi_step_lt_iff (k : ℕ) (g : ℝ) (hg : 0 < g) :
    psi g ((k : ℝ) + 2) < psi g ((k : ℝ) + 1) ↔ gammaSeq k < g := by
  have hC : (0 : ℝ) < ((k : ℝ) + 1) * (((k : ℝ) + 2) ^ (-g)) :=
    mul_pos (by positivity) (Real.rpow_pos_of_pos (by positivity) _)
  rw [← sub_pos, aux_psi_diff, mul_pos_iff_of_pos_left hC]
  exact aux_Efun_pos_iff k g hg

lemma psi_step_eq_iff (k : ℕ) (g : ℝ) (hg : 0 < g) :
    psi g ((k : ℝ) + 2) = psi g ((k : ℝ) + 1) ↔ gammaSeq k = g := by
  have hCne : (((k : ℝ) + 1) * (((k : ℝ) + 2) ^ (-g))) ≠ 0 :=
    (mul_pos (by positivity) (Real.rpow_pos_of_pos (by positivity) _)).ne'
  constructor
  · intro heq
    apply (aux_Efun_eq_iff k g hg).mp
    have hdiff : psi g ((k : ℝ) + 1) - psi g ((k : ℝ) + 2) = 0 :=
      sub_eq_zero.mpr heq.symm
    rw [aux_psi_diff] at hdiff
    exact (mul_eq_zero.mp hdiff).resolve_left hCne
  · intro hγeq
    have hz := (aux_Efun_eq_iff k g hg).mpr hγeq
    have hdiff : psi g ((k : ℝ) + 1) - psi g ((k : ℝ) + 2) = 0 := by
      rw [aux_psi_diff, hz, mul_zero]
    exact (sub_eq_zero.mp hdiff).symm

noncomputable def Bfun (g s : ℝ) : ℝ :=
  (1 - s ^ (g + 1)) / (1 - s ^ g)

lemma psi_pos (g x : ℝ) (hg : 0 < g) (hx : 0 < x) : 0 < psi g x := by
  unfold psi
  exact mul_pos hx (sub_pos.mpr
    (Real.rpow_lt_rpow_of_neg hx (by linarith) (by linarith)))

lemma theta_pos_aux (g s : ℝ) (hg : 0 < g) (hs0 : 0 < s) (hs1 : s < 1) :
    0 < s ^ (g + 1) - (g + 1) * s + g := by
  have h := one_add_mul_self_lt_rpow_one_add (s := s - 1) (p := g + 1)
    (by linarith) (sub_ne_zero.mpr hs1.ne) (by linarith)
  have he : (1 : ℝ) + (s - 1) = s := by ring
  rw [he] at h
  linarith

lemma Bfun_hasDerivAt_aux (g s : ℝ) (hg : 0 < g) (hs0 : 0 < s) (hs1 : s < 1) :
    HasDerivAt (Bfun g)
      (s ^ (g - 1) * (s ^ (g + 1) - (g + 1) * s + g) / (1 - s ^ g) ^ 2) s := by
  have hsne : s ≠ 0 := hs0.ne'
  have h1 : HasDerivAt (fun y : ℝ => y ^ (g + 1)) ((g + 1) * s ^ g) s := by
    simpa using Real.hasDerivAt_rpow_const (x := s) (p := g + 1) (Or.inl hsne)
  have h2 : HasDerivAt (fun y : ℝ => y ^ g) (g * s ^ (g - 1)) s :=
    Real.hasDerivAt_rpow_const (Or.inl hsne)
  have hne : (1 : ℝ) - s ^ g ≠ 0 :=
    (sub_pos.mpr (Real.rpow_lt_one hs0.le hs1 hg)).ne'
  have hsg : s ^ g = s ^ (g - 1) * s := by
    rw [Real.rpow_sub_one hsne g]
    exact (div_mul_cancel₀ (s ^ g) hsne).symm
  have hsg1 : s ^ (g + 1) = s ^ (g - 1) * s * s := by
    rw [Real.rpow_add_one hsne g, hsg]
  have hne2 : (1 : ℝ) - s ^ (g - 1) * s ≠ 0 := by
    rw [← hsg]
    exact hne
  have hnum : HasDerivAt (fun y : ℝ => 1 - y ^ (g + 1)) (-((g + 1) * s ^ g)) s :=
    ((hasDerivAt_const s (1 : ℝ)).sub h1).congr_deriv (by ring)
  have hdenf : HasDerivAt (fun y : ℝ => 1 - y ^ g) (-(g * s ^ (g - 1))) s :=
    ((hasDerivAt_const s (1 : ℝ)).sub h2).congr_deriv (by ring)
  have hdiv := hnum.div hdenf hne
  refine (hdiv.congr_of_eventuallyEq
    (Filter.EventuallyEq.of_eq (funext fun y => by simp [Bfun]))).congr_deriv ?_
  rw [hsg, hsg1]
  field_simp
  ring

lemma Bfun_strictMono_s (g : ℝ) (hg : 0 < g) :
    StrictMonoOn (Bfun g) (Set.Ioo 0 1) := by
  refine strictMonoOn_of_deriv_pos (convex_Ioo 0 1) (fun s hs => ?_) (fun s hs => ?_)
  · exact (Bfun_hasDerivAt_aux g s hg hs.1 hs.2).continuousAt.continuousWithinAt
  · rw [interior_Ioo] at hs
    rw [(Bfun_hasDerivAt_aux g s hg hs.1 hs.2).deriv]
    exact div_pos (mul_pos (Real.rpow_pos_of_pos hs.1 _)
      (theta_pos_aux g s hg hs.1 hs.2))
      (pow_pos (sub_pos.mpr (Real.rpow_lt_one hs.1.le hs.2 hg)) 2)

lemma psi_deriv_eq (g x : ℝ) (hg : 0 < g) (hx : 0 < x) :
    deriv (psi g) x = psi g x * (1 / x) * (1 - g * Bfun g (x / (x + 1))) := by
  have hv : 0 < x + 1 := by linarith
  have hvne : x + 1 ≠ 0 := hv.ne'
  have h1 : HasDerivAt (fun y : ℝ => y ^ (-g)) ((-g) * x ^ (-g - 1)) x :=
    Real.hasDerivAt_rpow_const (Or.inl hx.ne')
  have h2 : HasDerivAt (fun y : ℝ => (y + 1) ^ (-g))
      ((-g) * (x + 1) ^ (-g - 1)) x := by
    have hraw : HasDerivAt (fun y : ℝ => (y + 1) ^ (-g))
        (1 * (-g) * (x + 1) ^ (-g - 1)) x :=
      ((hasDerivAt_id x).add_const 1).rpow_const (Or.inl hvne)
    simpa using hraw
  have hpsi : HasDerivAt (psi g)
      (1 * (x ^ (-g) - (x + 1) ^ (-g)) +
        x * ((-g) * x ^ (-g - 1) - (-g) * (x + 1) ^ (-g - 1))) x :=
    ((hasDerivAt_id x).mul (h1.sub h2)).congr_of_eventuallyEq
      (Filter.EventuallyEq.of_eq (funext fun y => by simp [psi]))
  rw [hpsi.deriv]
  have hb : 0 < (x + 1) ^ g := Real.rpow_pos_of_pos hv g
  have hab : x ^ g < (x + 1) ^ g :=
    Real.rpow_lt_rpow hx.le (by linarith) hg
  have hX1 : x ^ (-g - 1) = (x ^ g)⁻¹ / x := by
    have h := Real.rpow_sub_one hx.ne' (-g)
    rw [Real.rpow_neg hx.le g] at h
    exact h
  have hY1 : (x + 1) ^ (-g - 1) = ((x + 1) ^ g)⁻¹ / (x + 1) := by
    have h := Real.rpow_sub_one hvne (-g)
    rw [Real.rpow_neg hv.le g] at h
    exact h
  have hsne : x / (x + 1) ≠ 0 := (div_pos hx hv).ne'
  have hs_g : (x / (x + 1)) ^ g = x ^ g / (x + 1) ^ g :=
    Real.div_rpow hx.le hv.le g
  have hs_g1 : (x / (x + 1)) ^ (g + 1) =
      (x ^ g / (x + 1) ^ g) * (x / (x + 1)) := by
    rw [Real.rpow_add_one hsne g, hs_g]
  have hden : (1 : ℝ) - x ^ g / (x + 1) ^ g ≠ 0 :=
    (sub_pos.mpr ((div_lt_one hb).mpr hab)).ne'
  have hdiff : (x + 1) ^ g - x ^ g ≠ 0 := sub_ne_zero.mpr (ne_of_gt hab)
  rw [hX1, hY1]
  unfold psi Bfun
  rw [Real.rpow_neg hx.le g, Real.rpow_neg hv.le g, hs_g, hs_g1]
  field_simp
  ring

lemma psi_deriv_sign (g x : ℝ) (hg : 0 < g) (hx : 0 < x) :
    (0 < deriv (psi g) x ↔ g * Bfun g (x / (x + 1)) < 1) ∧
    (deriv (psi g) x = 0 ↔ g * Bfun g (x / (x + 1)) = 1) ∧
    (deriv (psi g) x < 0 ↔ 1 < g * Bfun g (x / (x + 1))) := by
  have hC : 0 < psi g x * (1 / x) := mul_pos (psi_pos g x hg hx) (by positivity)
  rw [psi_deriv_eq g x hg hx]
  refine ⟨?_, ?_, ?_⟩
  · exact (mul_pos_iff_of_pos_left hC).trans ⟨fun h => by linarith, fun h => by linarith⟩
  · constructor
    · intro h
      rcases mul_eq_zero.mp h with h1 | h1
      · exact absurd h1 hC.ne'
      · linarith
    · intro h
      rw [h]
      simp
  · simpa using (mul_lt_mul_iff_right₀ hC (b := 1 - g * Bfun g (x / (x + 1))) (c := 0)).trans
      ⟨fun h => by linarith, fun h => by linarith⟩

lemma psi_differentiableAt_of_pos (g x : ℝ) (hx : 0 < x) :
    DifferentiableAt ℝ (psi g) x :=
  differentiableAt_id.mul
    ((Real.differentiableAt_rpow_const_of_ne (-g) hx.ne').sub
      ((differentiableAt_id.add_const 1).rpow_const
        (Or.inl (show (0 : ℝ) < x + 1 by linarith).ne')))

lemma psi_continuousOn_Icc_of_pos (g a b : ℝ) (ha : 0 < a) :
    ContinuousOn (psi g) (Set.Icc a b) :=
  fun x hx => (psi_differentiableAt_of_pos g x (lt_of_lt_of_le ha hx.1)).continuousAt.continuousWithinAt

lemma psi_differentiableOn_Ioo_of_pos (g a b : ℝ) (ha : 0 < a) :
    DifferentiableOn ℝ (psi g) (Set.Ioo a b) :=
  fun x hx => (psi_differentiableAt_of_pos g x (lt_trans ha hx.1)).differentiableWithinAt

lemma ratio_succ_mem_Ioo (x : ℝ) (hx : 0 < x) :
    x / (x + 1) ∈ Set.Ioo (0 : ℝ) 1 :=
  ⟨div_pos hx (by linarith), (div_lt_one (by linarith)).mpr (by linarith)⟩

lemma ratio_succ_lt_ratio_succ {x y : ℝ} (hx : 0 < x) (hxy : x < y) :
    x / (x + 1) < y / (y + 1) := by
  rw [div_lt_div_iff₀ (by linarith) (by linarith)]
  linarith

lemma aux_slope (g a b : ℝ) (ha : 0 < a) (hab : a < b) :
    ∃ x ∈ Set.Ioo a b, deriv (psi g) x = (psi g b - psi g a) / (b - a) :=
  exists_deriv_eq_slope _ hab (psi_continuousOn_Icc_of_pos _ _ _ ha)
    (psi_differentiableOn_Ioo_of_pos _ _ _ ha)

lemma aux_Beq (g a b : ℝ) (hg : 0 < g) (ha : 0 < a) (hab : a < b)
    (heq : psi g a = psi g b) : ∃ x ∈ Set.Ioo a b, g * Bfun g (x / (x + 1)) = 1 := by
  obtain ⟨x, hx, hx2⟩ := aux_slope g a b ha hab
  refine ⟨x, hx, (psi_deriv_sign g x hg (lt_trans ha hx.1)).2.1.mp ?_⟩
  rw [hx2]
  simp [heq]

lemma aux_Ble (g a b : ℝ) (hg : 0 < g) (ha : 0 < a) (hab : a < b)
    (hle : psi g a ≤ psi g b) : ∃ x ∈ Set.Ioo a b, g * Bfun g (x / (x + 1)) ≤ 1 := by
  obtain ⟨x, hx, hx2⟩ := aux_slope g a b ha hab
  refine ⟨x, hx, ?_⟩
  have hx0 : 0 < x := lt_trans ha hx.1
  by_contra hgt
  have hneg := (psi_deriv_sign g x hg hx0).2.2.mpr (not_le.mp hgt)
  rw [hx2] at hneg
  exact absurd hneg (not_lt.mpr (div_nonneg (sub_nonneg.mpr hle) (sub_nonneg.mpr hab.le)))

lemma gammaSeq_succ_lt (k : ℕ) : gammaSeq (k + 1) < gammaSeq k := by
  have hg : 0 < gammaSeq k := gammaSeq_pos k
  obtain ⟨x, hx, hBx⟩ := aux_Beq (gammaSeq k) ((k : ℝ) + 1) ((k : ℝ) + 2) hg
    (by positivity) (by linarith) ((psi_step_eq_iff k (gammaSeq k) hg).mpr rfl).symm
  by_contra hcon
  obtain ⟨y, hy, hBy⟩ := aux_Ble (gammaSeq k) ((k : ℝ) + 2) ((k : ℝ) + 3) hg
    (by positivity) (by linarith) (by
      have h := le_of_not_gt (fun hlt => hcon ((psi_step_lt_iff (k + 1) (gammaSeq k) hg).mp hlt))
      push_cast at h
      rw [show (k : ℝ) + 1 + 1 = (k : ℝ) + 2 by ring,
        show (k : ℝ) + 1 + 2 = (k : ℝ) + 3 by ring] at h
      exact h)
  have hlt := mul_lt_mul_of_pos_left (Bfun_strictMono_s (gammaSeq k) hg
      (ratio_succ_mem_Ioo x (by linarith [hx.1])) (ratio_succ_mem_Ioo y (by linarith [hy.1]))
      (ratio_succ_lt_ratio_succ (by linarith [hx.1]) (by linarith [hx.2, hy.1]))) hg
  rw [hBx] at hlt
  linarith

theorem gammaSeq_antitone : Antitone gammaSeq :=
  antitone_nat_of_succ_le fun k => le_of_lt (gammaSeq_succ_lt k)

lemma gammaSeq_le_of_le {i j : ℕ} (h : i ≤ j) : gammaSeq j ≤ gammaSeq i :=
  gammaSeq_antitone h

lemma step_increase_strict {k : ℕ} {g : ℝ} (hg : 0 < g) (h : g < gammaSeq k) :
    psi g ((k : ℝ) + 1) < psi g ((k : ℝ) + 2) := by
  rcases lt_trichotomy (psi g ((k : ℝ) + 1)) (psi g ((k : ℝ) + 2)) with h1 | h1 | h1
  · exact h1
  · have h2 := (psi_step_eq_iff k g hg).mp h1.symm
    linarith
  · have h2 := (psi_step_lt_iff k g hg).mp h1
    linarith

lemma step_decrease_strict {k : ℕ} {g : ℝ} (hg : 0 < g) (h : gammaSeq k < g) :
    psi g ((k : ℝ) + 2) < psi g ((k : ℝ) + 1) :=
  (psi_step_lt_iff k g hg).mpr h

lemma step_increase_nat {k : ℕ} {g : ℝ} (hg : 0 < g) (h : g < gammaSeq k) :
    psi g (((k + 1 : ℕ) : ℝ)) < psi g (((k + 2 : ℕ) : ℝ)) := by
  exact_mod_cast step_increase_strict hg h

lemma step_decrease_nat {k : ℕ} {g : ℝ} (hg : 0 < g) (h : gammaSeq k < g) :
    psi g (((k + 2 : ℕ) : ℝ)) < psi g (((k + 1 : ℕ) : ℝ)) := by
  exact_mod_cast step_decrease_strict hg h

lemma gammaSeq_root (i : ℕ) :
    psi (gammaSeq i) (((i + 1 : ℕ) : ℝ))
      = psi (gammaSeq i) (((i + 2 : ℕ) : ℝ)) := by
  exact_mod_cast ((psi_step_eq_iff i (gammaSeq i) (gammaSeq_pos i)).mpr rfl).symm

lemma psi_hasDerivAt (g x : ℝ) (hx : 0 < x) :
    HasDerivAt (psi g) ((1 - g) * x ^ (-g) - (1 + x * (1 - g)) * (x + 1) ^ (-g - 1)) x := by
  have hx1 : (0 : ℝ) < x + 1 := by linarith
  have h1 : HasDerivAt (fun y : ℝ => y ^ (-g)) ((-g) * x ^ (-g - 1)) x :=
    Real.hasDerivAt_rpow_const (Or.inl hx.ne')
  have h2 : HasDerivAt (fun y : ℝ => (y + 1) ^ (-g)) ((-g) * (x + 1) ^ (-g - 1)) x := by
    simpa using ((hasDerivAt_id x).add_const 1).rpow_const (p := -g) (Or.inl hx1.ne')
  have hmul := (hasDerivAt_id x).mul (h1.sub h2)
  refine hmul.congr_deriv ?_
  simp only [Pi.sub_apply, id_eq]
  rw [show (-g : ℝ) = (-g - 1) + 1 by ring, Real.rpow_add_one hx.ne',
    Real.rpow_add_one hx1.ne']
  ring

lemma psi_deriv_formula (g x : ℝ) (hx : 0 < x) :
    deriv (psi g) x
      = (1 - g) * x ^ (-g) - (1 + x * (1 - g)) * (x + 1) ^ (-g - 1) :=
  (psi_hasDerivAt g x hx).deriv

lemma psi_deriv_neg_of_gt (g x : ℝ) (hg0 : 0 < g) (hg1 : g < 1) (hx : 0 < x)
    (hxg : (1 - g) / g < x) : deriv (psi g) x < 0 := by
  rw [psi_deriv_formula g x hx]
  suffices h : (1 - g) * x ^ (-g) < (1 + x * (1 - g)) * (x + 1) ^ (-g - 1) by linarith
  have h1 : (0 : ℝ) < 1 - g := by linarith
  have hx1 : (0 : ℝ) < x + 1 := by linarith
  have hxg' : 1 - g < x * g := (div_lt_iff₀ hg0).mp hxg
  have h2 : (1 + 1 / x) ^ g ≤ 1 + g / x := by
    have h3 := rpow_one_add_le_one_add_mul_self (s := 1 / x) (p := g)
      (by linarith [show (0 : ℝ) < 1 / x by positivity]) hg0.le hg1.le
    simpa only [mul_one_div, div_eq_mul_inv, one_mul] using h3
  have h3 : (x + 1) * (1 + g / x) < x + 1 / (1 - g) := by
    field_simp
    nlinarith [hxg', hg0, h1, hx]
  have hC : (x + 1) * ((x + 1) / x) ^ g < x + 1 / (1 - g) := by
    have e : (x + 1) / x = 1 + 1 / x := by field_simp
    rw [e]
    exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left h2 hx1.le) h3
  have hC2 : (1 - g) * (x + 1) ^ (g + 1) < (1 + x * (1 - g)) * x ^ g := by
    have h4 := mul_lt_mul_of_pos_right hC (mul_pos h1 (Real.rpow_pos_of_pos hx g))
    rw [Real.div_rpow hx1.le hx.le] at h4
    rw [Real.rpow_add_one hx1.ne']
    exact lt_of_eq_of_lt (by field_simp) (lt_of_lt_of_eq h4 (by field_simp; ring))
  rw [show (-g - 1 : ℝ) = -(g + 1) by ring, Real.rpow_neg hx.le, Real.rpow_neg hx1.le]
  simp only [← div_eq_mul_inv]
  rw [div_lt_div_iff₀ (Real.rpow_pos_of_pos hx g) (Real.rpow_pos_of_pos hx1 _)]
  exact hC2
lemma gammaSeq_lt_one_div (k : ℕ) : gammaSeq k < 1 / ((k : ℝ) + 2) := by
  have p := gammaSeq_pos k
  have h : psi (gammaSeq k) ((k : ℝ) + 1) = psi (gammaSeq k) ((k : ℝ) + 2) :=
    ((psi_step_eq_iff k _ p).mpr rfl).symm
  have c : ContinuousOn (psi (gammaSeq k))
      (Set.Icc ((k : ℝ) + 1) ((k : ℝ) + 2)) :=
    fun y hy => (psi_hasDerivAt _ y (lt_of_lt_of_le (by positivity) hy.1)).continuousAt.continuousWithinAt
  obtain ⟨x, hx, hx0⟩ := exists_deriv_eq_zero (by linarith) c h
  have q : x ≤ (1 - gammaSeq k) / gammaSeq k := by
    by_contra q
    rw [not_le] at q
    have n := psi_deriv_neg_of_gt _ x p (gammaSeq_lt_one k)
      (lt_trans (by positivity) hx.1) q
    rw [hx0] at n
    exact (lt_irrefl (0 : ℝ)) n
  have t := lt_of_lt_of_le hx.1 q
  rw [lt_div_iff₀ p] at t
  rw [lt_div_iff₀ (by positivity : (0 : ℝ) < (k : ℝ) + 2), mul_comm]
  linarith

lemma gammaSeq_tendsto_zero :
    Filter.Tendsto gammaSeq Filter.atTop (nhds 0) := by
  have h := tendsto_inv_atTop_zero.comp (Filter.tendsto_atTop_add_const_right _ (2 : ℝ) tendsto_natCast_atTop_atTop)
  apply squeeze_zero (fun k => (gammaSeq_pos k).le) (fun k => (gammaSeq_lt_one_div k).le)
  simpa only [Function.comp_def, one_div] using h

lemma aux_chain_le {f : ℕ → ℝ} : ∀ (d n : ℕ),
    (∀ m : ℕ, n ≤ m → m < n + d → f m ≤ f (m + 1)) → f n ≤ f (n + d) := by
  intro d
  induction d with
  | zero => intro n _; simp
  | succ d ih =>
    intro n h
    exact le_trans (ih n fun m a b => h m a (by omega)) (h (n + d) (by omega) (by omega))

lemma psi_le_add_of_lt_steps_up (g : ℝ) : ∀ (d n : ℕ),
    (∀ m : ℕ, 1 ≤ m → m < n + d → psi g (m : ℝ) < psi g ((m + 1 : ℕ) : ℝ))
      → 1 ≤ n → psi g (n : ℝ) ≤ psi g ((n + d : ℕ) : ℝ) := by
  intro d n h hn
  exact aux_chain_le d n fun m a b => (h m (le_trans hn a) b).le

lemma psi_le_add_of_le_steps_down (g : ℝ) : ∀ (d n : ℕ),
    (∀ m : ℕ, n ≤ m → m < n + d → psi g ((m + 1 : ℕ) : ℝ) ≤ psi g (m : ℝ))
      → psi g ((n + d : ℕ) : ℝ) ≤ psi g (n : ℝ) := by
  intro d n h
  have t := aux_chain_le (f := fun m => -psi g (m : ℝ)) d n
    fun m a b => neg_le_neg (h m a b)
  linarith

lemma aux_up {i : ℕ} {g : ℝ} (hp : 0 < g) (h : g < gammaSeq i) :
    ∀ n : ℕ, 1 ≤ n → n < i + 2 → psi g (n : ℝ) < psi g ((n + 1 : ℕ) : ℝ) := by
  intro n _ hn
  obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
  exact step_increase_nat hp (lt_of_lt_of_le h (gammaSeq_antitone (by omega)))

lemma aux_down {j : ℕ} {g : ℝ} (hp : 0 < g) (h : gammaSeq j < g) :
    ∀ n : ℕ, j + 1 ≤ n → psi g ((n + 1 : ℕ) : ℝ) ≤ psi g (n : ℝ) := by
  intro n hn
  obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
  exact (step_decrease_nat hp (lt_of_le_of_lt (gammaSeq_antitone (by omega)) h)).le

theorem statement_proof_body :
    ∃ γ : ℕ → ℝ,
      (∀ i : ℕ, ∃! g : ℝ, 0 < g ∧
        psi g ((i + 1 : ℕ) : ℝ) = psi g ((i + 2 : ℕ) : ℝ)) ∧
      (∀ i : ℕ, 0 < γ i ∧
        psi (γ i) ((i + 1 : ℕ) : ℝ) = psi (γ i) ((i + 2 : ℕ) : ℝ)) ∧
      (∀ i : ℕ, γ (i + 1) < γ i) ∧
      Filter.Tendsto γ Filter.atTop (nhds 0) ∧
      (∀ i : ℕ, ∀ g : ℝ, γ (i + 1) < g → g < γ i →
        (∀ n : ℕ, 1 ≤ n → n < i + 2 →
          psi g (n : ℝ) < psi g ((n + 1 : ℕ) : ℝ)) ∧
        (∀ n : ℕ, i + 2 ≤ n →
          psi g ((n + 1 : ℕ) : ℝ) ≤ psi g (n : ℝ)) ∧
        (∀ n : ℕ, 1 ≤ n →
          psi g (n : ℝ) ≤ psi g ((i + 2 : ℕ) : ℝ))) ∧
      (∀ g : ℝ, γ 0 < g → ∀ n : ℕ, 1 ≤ n →
        psi g ((n + 1 : ℕ) : ℝ) ≤ psi g (n : ℝ)) := by
  refine ⟨gammaSeq, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro i
    refine ⟨gammaSeq i, ⟨gammaSeq_pos i, gammaSeq_root i⟩, ?_⟩
    intro g hg
    obtain ⟨hp, he⟩ := hg
    push_cast at he
    exact ((psi_step_eq_iff i g hp).mp he.symm).symm
  · exact fun i => ⟨gammaSeq_pos i, gammaSeq_root i⟩
  · exact fun i => gammaSeq_succ_lt i
  · exact gammaSeq_tendsto_zero
  · intro i g hgt hlt
    have hp : 0 < g := lt_trans (gammaSeq_pos (i + 1)) hgt
    have hu := aux_up hp hlt
    refine ⟨hu, aux_down hp hgt, ?_⟩
    intro n hn1
    by_cases hle : n ≤ i + 2
    · obtain ⟨d, e⟩ := Nat.exists_eq_add_of_le hle
      rw [e]
      exact psi_le_add_of_lt_steps_up g d n (fun m a b => hu m a (by omega)) hn1
    · obtain ⟨d, e⟩ := Nat.exists_eq_add_of_le (by omega : i + 2 ≤ n)
      rw [e]
      exact psi_le_add_of_le_steps_down g d (i + 2) (fun m a _ => aux_down hp hgt m a)
  · intro g hg n hn1
    exact aux_down (lt_trans (gammaSeq_pos 0) hg) hg n hn1

theorem proof : type_of% @Bio.luria_delbruck_dsd_threshold.statement :=
  statement_proof_body

end Bio.luria_delbruck_dsd_threshold

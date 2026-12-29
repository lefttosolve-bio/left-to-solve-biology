import Mathlib
import Statements.«household-herd-immunity-hd-exceeds-hc»

/-!
Self-contained proof of Bio.household_herd_immunity_hd_exceeds_hc.statement:
Conjecture 4.12 of Ball, Critcher, Neal and Sirl (2023) for every household
size n ≥ 2 and every infectious period with 0 < E[T_I] < ∞.

Outline. Write q_k = φ(k λ_L), and let b_k = β_k / k.

1. Gontcharoff-type polynomials G_i(x) are defined by
   x^i = ∑_j C(i,j) u_j^(i-j) G_j(x) with u_j = q_(j+1). We have G_0(x) = 1,
   and for i ≥ 1 they satisfy G_i' = i G_(i-1) (for the shifted sequence) and
   G_i(u_0) = 0. Hence G_i(1) = b_(i+1) > 0 when 1 > q_1 ≥ q_2 ≥ ..., and the
   mean final size μ_n is nonincreasing when the admissible sequence q increases
   coordinatewise.
2. The triangular system of the final size gives Wald's identity. It turns
   1 - infectedFrac, RDI and RU into weighted sums over 1 ≤ k ≤ n (Lean index
   j = k - 1): 1 - infectedFrac(π) = ∑ w_k π^k, RDI(π) = a ∑ k w_k π^k and
   RU(c) = a ∑ k U_k(c), where ∑ U_k(c) = 1 - c and a = λ_G E[T_I].
3. Single crossing. For 0 < π < 1, let p = ∑ w_k π^k, so 0 < p < π < 1 and
   L = log(π/p) > 0 satisfies p L ≤ 1 - p. The differences w_k π^k - U_k(1-p)
   (1 ≤ k ≤ n) have total zero and cross from negative to positive once
   (permitting at most one zero at the crossing), because
   t ↦ (1 + 1/t) log((exp(L t) - p)/(1 - p)) increases for t > 0 when L > 0 and
   p L ≤ 1 - p, and because -log(q_k)/k does not increase (Lyapunov's
   inequality). Therefore RDI(π) > RU(1 - p) (whereas at π = 0, 1 the two
   thresholds at equal coverage agree).
4. RU decreases strictly on [0,1], RDI increases strictly on [0,1], and
   (1 - ∑ w_k π^k)/(-log π) increases strictly on (0,1). These give existence and
   uniqueness of the critical values, and then h_C < h̃_D.
5. The hypotheses on q_k (evaluating φ on θ ≥ 0) are checked for a general
   infectious period, and directly for φ(θ) = 1/(1+θ) and φ(θ) = exp(-θ).
6. On the model domain θ ≥ 0, these two explicit formulas are shown to be the
   Laplace transforms (with unit mean) of the laws Exp(1) and T_I ≡ 1.
-/

namespace HouseholdHerdProof

open Finset Bio.household_herd_immunity_hd_exceeds_hc

/-! ### Section 1: Gontcharoff-type polynomials -/

/-- `G u i x` is defined by `x ^ i = ∑ j ≤ i, C(i,j) * u j ^ (i-j) * G u j x`. -/
noncomputable def G (u : ℕ → ℝ) : ℕ → ℝ → ℝ
  | i => fun x => x ^ i - ∑ j ∈ (range i).attach, (i.choose j.1 : ℝ) * u j.1 ^ (i - j.1) * G u j.1 x
  termination_by i => i
  decreasing_by exact mem_range.mp j.2

lemma G_eq (u : ℕ → ℝ) (i : ℕ) (x : ℝ) :
    G u i x = x ^ i - ∑ j ∈ range i, (i.choose j : ℝ) * u j ^ (i - j) * G u j x := by
  rw [G]
  beta_reduce
  congr 1
  exact sum_attach (range i) (fun j => (i.choose j : ℝ) * u j ^ (i - j) * G u j x)

lemma G_zero (u : ℕ → ℝ) (x : ℝ) : G u 0 x = 1 := by
  rw [G_eq]; simp

lemma G_sum (u : ℕ → ℝ) (i : ℕ) (x : ℝ) :
    ∑ j ∈ range (i + 1), (i.choose j : ℝ) * u j ^ (i - j) * G u j x = x ^ i := by
  rw [sum_range_succ, G_eq u i x]; simp

/-- The shifted sequence. -/
def sh (u : ℕ → ℝ) : ℕ → ℝ := fun j => u (j + 1)

lemma choose_shift (i j : ℕ) :
    ((i + 1).choose (j + 1) : ℝ) * ((j : ℝ) + 1) = ((i : ℝ) + 1) * (i.choose j : ℝ) := by
  have h := Nat.add_one_mul_choose_eq i j
  have h' : ((i : ℝ) + 1) * (i.choose j : ℝ) = ((i + 1).choose (j + 1) : ℝ) * ((j : ℝ) + 1) := by
    exact_mod_cast h
  exact h'.symm

lemma G_hasDeriv (i : ℕ) : ∀ (u : ℕ → ℝ) (x : ℝ),
    HasDerivAt (G u (i + 1)) (((i : ℝ) + 1) * G (sh u) i x) x := by
  induction i using Nat.strong_induction_on with
  | _ i ih =>
    intro u x
    have hfun : G u (i + 1) = fun y => y ^ (i + 1) -
        (∑ j ∈ range i, ((i + 1).choose (j + 1) : ℝ) * u (j + 1) ^ (i + 1 - (j + 1)) * G u (j + 1) y
          + u 0 ^ (i + 1)) := by
      funext y
      rw [G_eq, sum_range_succ']
      simp [G_zero]
    rw [hfun]
    have h1 : HasDerivAt (fun y : ℝ => y ^ (i + 1)) (((i : ℝ) + 1) * x ^ i) x := by
      simpa using hasDerivAt_pow (i + 1) x
    have h2 : HasDerivAt (fun y : ℝ => ∑ j ∈ range i, ((i + 1).choose (j + 1) : ℝ) *
        u (j + 1) ^ (i + 1 - (j + 1)) * G u (j + 1) y + u 0 ^ (i + 1))
        (∑ j ∈ range i, ((i + 1).choose (j + 1) : ℝ) * u (j + 1) ^ (i + 1 - (j + 1)) *
          (((j : ℝ) + 1) * G (sh u) j x)) x := by
      refine HasDerivAt.add_const _ (HasDerivAt.fun_sum fun j hj => ?_)
      exact (ih j (mem_range.mp hj) u x).const_mul _
    refine (h1.sub h2).congr_deriv ?_
    rw [G_eq (sh u) i x, mul_sub, mul_sum]
    congr 1
    refine sum_congr rfl fun j _ => ?_
    have := choose_shift i j
    simp only [sh, Nat.add_sub_add_right]
    linear_combination (u (j + 1) ^ (i - j) * G (sh u) j x) * this

lemma G_at_start (u : ℕ → ℝ) (i : ℕ) : G u (i + 1) (u 0) = 0 := by
  induction i using Nat.strong_induction_on with
  | _ i ih =>
    rw [G_eq, sum_range_succ', sum_eq_zero]
    · simp [G_zero]
    · intro j hj
      rw [ih j (mem_range.mp hj), mul_zero]

lemma G_continuous (u : ℕ → ℝ) (i : ℕ) : Continuous (G u i) := by
  cases i with
  | zero => exact continuous_const.congr fun x => (G_zero u x).symm
  | succ i => exact continuous_iff_continuousAt.mpr fun x => (G_hasDeriv i u x).continuousAt

lemma sh_antitone {u : ℕ → ℝ} (hu : Antitone u) : Antitone (sh u) :=
  fun _ _ h => hu (Nat.succ_le_succ h)

lemma G_pos (i : ℕ) : ∀ (u : ℕ → ℝ), Antitone u → ∀ x, u 0 < x → 0 < G u i x := by
  induction i with
  | zero => intro u _ x _; rw [G_zero]; exact one_pos
  | succ i ih =>
    intro u hu x hx
    have hmono : StrictMonoOn (G u (i + 1)) (Set.Ici (u 0)) := by
      refine strictMonoOn_of_deriv_pos (convex_Ici _) (G_continuous u _).continuousOn ?_
      intro y hy
      rw [interior_Ici, Set.mem_Ioi] at hy
      rw [(G_hasDeriv i u y).deriv]
      have := ih (sh u) (sh_antitone hu) y (lt_of_le_of_lt (hu (Nat.zero_le 1)) hy)
      positivity
    have := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hx.le) hx
    rwa [G_at_start] at this

lemma G_nonneg (i : ℕ) (u : ℕ → ℝ) (hu : Antitone u) (x : ℝ) (hx : u 0 ≤ x) : 0 ≤ G u i x := by
  rcases hx.lt_or_eq with h | h
  · exact (G_pos i u hu x h).le
  · cases i with
    | zero => rw [G_zero]; exact zero_le_one
    | succ i => rw [← h, G_at_start]

/-- Affine change of variables. -/
lemma G_affine (p : ℝ) (i : ℕ) : ∀ (u : ℕ → ℝ) (x : ℝ),
    G (fun j => 1 - p + p * u j) i (1 - p + p * x) = p ^ i * G u i x := by
  induction i with
  | zero => intro u x; simp [G_zero]
  | succ i ih =>
    intro u x
    let h : ℝ → ℝ := fun y => G (fun j => 1 - p + p * u j) (i + 1) (1 - p + p * y) -
      p ^ (i + 1) * G u (i + 1) y
    have hd : ∀ y, HasDerivAt h 0 y := by
      intro y
      have hin : HasDerivAt (fun y : ℝ => 1 - p + p * y) p y := by
        simpa using ((hasDerivAt_id y).const_mul p).const_add (1 - p)
      have h1 := (G_hasDeriv i (fun j => 1 - p + p * u j) (1 - p + p * y)).comp y hin
      have h2 := (G_hasDeriv i u y).const_mul (p ^ (i + 1))
      have h3 := h1.sub h2
      have hih := ih (sh u) y
      have e : sh (fun j => 1 - p + p * u j) = fun j => 1 - p + p * sh u j := rfl
      rw [e, hih] at h3
      exact h3.congr_deriv (by ring)
    have hc := is_const_of_deriv_eq_zero (fun y => (hd y).differentiableAt)
      (fun y => (hd y).deriv) x (u 0)
    have h0 : h (u 0) = 0 := by
      have h1 := G_at_start (fun j => 1 - p + p * u j) i
      simp only [h, h1, G_at_start, mul_zero, sub_zero]
    have : h x = 0 := hc.trans h0
    simp only [h] at this
    linarith

/-- Weighted sum whose weights sum to `x^M`. For model transform values `u` and
`x = 1`, `S u M 1` is the expected number of household members outside the
ancestor set of a tagged member in a household of size `M + 1`. -/
noncomputable def S (u : ℕ → ℝ) (M : ℕ) (x : ℝ) : ℝ :=
  ∑ i ∈ range (M + 1), ((M : ℝ) - i) * ((M.choose i : ℝ) * u i ^ (M - i) * G u i x)

lemma S_hasDeriv (u : ℕ → ℝ) (M : ℕ) (x : ℝ) :
    HasDerivAt (S u (M + 1)) (((M : ℝ) + 1) * S (sh u) M x) x := by
  have hfun : S u (M + 1) = fun y =>
      ∑ i ∈ range (M + 1), (((M + 1 : ℕ) : ℝ) - ((i + 1 : ℕ) : ℝ)) *
        (((M + 1).choose (i + 1) : ℝ) * u (i + 1) ^ (M + 1 - (i + 1)) * G u (i + 1) y)
        + ((M : ℝ) + 1) * u 0 ^ (M + 1) := by
    funext y
    rw [S, sum_range_succ']
    simp [G_zero]
  rw [hfun]
  have h2 := HasDerivAt.fun_sum (u := range (M + 1)) (x := x) fun i _ =>
    ((G_hasDeriv i u x).const_mul (((M + 1).choose (i + 1) : ℝ) * u (i + 1) ^ (M + 1 - (i + 1)))).const_mul
      (((M + 1 : ℕ) : ℝ) - ((i + 1 : ℕ) : ℝ))
  refine (h2.add_const _).congr_deriv ?_
  rw [S, mul_sum]
  refine sum_congr rfl fun i _ => ?_
  have := choose_shift M i
  simp only [sh, Nat.add_sub_add_right]
  push_cast
  linear_combination (((M : ℝ) - i) * u (i + 1) ^ (M - i) * G (sh u) i x) * this

lemma S_at_start (u : ℕ → ℝ) (M : ℕ) : S u M (u 0) = M * u 0 ^ M := by
  rw [S, sum_range_succ', sum_eq_zero]
  · simp [G_zero]
  · intro i _
    rw [G_at_start]; ring

lemma S_le (u : ℕ → ℝ) (hu : Antitone u) (h0 : ∀ i, 0 ≤ u i) (M : ℕ) (x : ℝ) (hx : u 0 ≤ x) :
    S u M x ≤ M * x ^ M := by
  rw [← G_sum u M x, mul_sum, S]
  refine sum_le_sum fun i _ => ?_
  have h1 : 0 ≤ (M.choose i : ℝ) * u i ^ (M - i) * G u i x :=
    mul_nonneg (mul_nonneg (Nat.cast_nonneg _) (pow_nonneg (h0 i) _)) (G_nonneg i u hu x hx)
  have h2 : (0 : ℝ) ≤ i := Nat.cast_nonneg _
  nlinarith

lemma S_mono (M : ℕ) : ∀ (u v : ℕ → ℝ), Antitone u → Antitone v → (∀ i, 0 ≤ u i) →
    (∀ i, u i ≤ v i) → ∀ x, v 0 ≤ x → S u M x ≤ S v M x := by
  induction M with
  | zero => intro u v _ _ _ _ x _; simp [S]
  | succ M ih =>
    intro u v hu hv h0 huv x hx
    have hd : ∀ y, HasDerivAt (fun y => S v (M + 1) y - S u (M + 1) y)
        (((M : ℝ) + 1) * S (sh v) M y - ((M : ℝ) + 1) * S (sh u) M y) y :=
      fun y => (S_hasDeriv v M y).sub (S_hasDeriv u M y)
    have hmono : MonotoneOn (fun y => S v (M + 1) y - S u (M + 1) y) (Set.Ici (v 0)) := by
      refine monotoneOn_of_deriv_nonneg (convex_Ici _)
        (fun y _ => (hd y).continuousAt.continuousWithinAt)
        (fun y _ => (hd y).differentiableAt.differentiableWithinAt) ?_
      intro y hy
      rw [interior_Ici, Set.mem_Ioi] at hy
      rw [(hd y).deriv, ← mul_sub]
      have := ih (sh u) (sh v) (sh_antitone hu) (sh_antitone hv) (fun i => h0 _) (fun i => huv _) y
        (le_trans (hv (Nat.zero_le 1)) hy.le)
      exact mul_nonneg (by positivity) (sub_nonneg.mpr this)
    have h1 := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hx) hx
    have h2 := S_le u hu h0 (M + 1) (v 0) (huv 0)
    have h3 := S_at_start v (M + 1)
    simp only at h1
    linarith

/-! ### Section 2: the quantities of the statement as weighted sums -/

/-- The transform values `φ ((j+1) λ_L)`. -/
def U (φ : ℝ → ℝ) (lamL : ℝ) : ℕ → ℝ := fun j => φ (((j + 1 : ℕ) : ℝ) * lamL)

/-- For model transform values `u`, the probability that the ancestor set of a
tagged member in a household of size `M + 1` has size `k = j + 1`. -/
noncomputable def w (u : ℕ → ℝ) (M j : ℕ) : ℝ := (M.choose j : ℝ) * u j ^ (M - j) * G u j 1

lemma w_sum (u : ℕ → ℝ) (M : ℕ) : ∑ j ∈ range (M + 1), w u M j = 1 := by
  have := G_sum u M 1
  simpa [w] using this

lemma beta_succ (φ : ℝ → ℝ) (lamL : ℝ) (k : ℕ) :
    beta φ lamL (k + 1) = ((k : ℝ) + 1) * G (U φ lamL) k 1 := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    rw [beta, sum_attach (Ico 1 (k + 1)) (fun i => (Nat.choose (k + 1) i : ℝ) * beta φ lamL i *
      φ ((i : ℝ) * lamL) ^ (k + 1 - i)), sum_Ico_eq_sum_range, G_eq, one_pow, mul_sub, mul_one, mul_sum,
      Nat.cast_add_one]
    congr 1
    refine sum_congr (by simp) fun j hj => ?_
    have hj' : j < k := by simpa using hj
    rw [add_comm 1 j, ih j hj']
    have := choose_shift k j
    have e : φ (((j + 1 : ℕ) : ℝ) * lamL) = U φ lamL j := rfl
    rw [e, Nat.add_sub_add_right]
    linear_combination (G (U φ lamL) j 1 * U φ lamL j ^ (k - j)) * this

lemma sum_succ_w (u : ℕ → ℝ) (M : ℕ) :
    ∑ j ∈ range (M + 1), ((j : ℝ) + 1) * w u M j = (M : ℝ) + 1 - S u M 1 := by
  have h := w_sum u M
  have h2 : (M : ℝ) + 1 = ∑ j ∈ range (M + 1), ((M : ℝ) + 1) * w u M j := by
    rw [← mul_sum, h, mul_one]
  rw [h2, S, ← sum_sub_distrib]
  refine sum_congr rfl fun j _ => ?_
  rw [w]; ring

lemma mu_succ (φ : ℝ → ℝ) (lamL : ℝ) (M : ℕ) :
    mu φ lamL (M + 1) = (M : ℝ) + 1 - S (U φ lamL) M 1 := by
  rw [mu, if_neg (Nat.succ_ne_zero M), sum_Ico_eq_sum_range, S, sum_range_succ, Nat.cast_add_one]
  congr 1
  rw [sub_self, zero_mul, add_zero]
  refine sum_congr (by simp) fun j hj => ?_
  have hj' : j < M := by simpa using hj
  rw [add_comm 1 j, beta_succ]
  have h1 : ((M.choose (j + 1) : ℕ) : ℝ) * ((j : ℝ) + 1) = (M.choose j : ℝ) * ((M : ℝ) - j) := by
    have := Nat.choose_succ_right_eq M j
    have h' : ((M.choose (j + 1) : ℕ) : ℝ) * ((j : ℝ) + 1) = (M.choose j : ℝ) * ((M - j : ℕ) : ℝ) := by
      exact_mod_cast this
    rw [h', Nat.cast_sub hj'.le]
  have e : φ (((j + 1 : ℕ) : ℝ) * lamL) = U φ lamL j := rfl
  rw [e, Nat.add_sub_cancel, Nat.add_sub_add_right]
  linear_combination (G (U φ lamL) j 1 * U φ lamL j ^ (M - j)) * h1

lemma expand_aux (u : ℕ → ℝ) (f : ℕ → ℝ) (n M : ℕ) (hM : M + 1 ≤ n) :
    ∑ j ∈ range n, f j * (((j : ℝ) + 1) * G u j 1 * (((M + 1).choose (j + 1) : ℝ) *
      u j ^ (M + 1 - (j + 1)))) = ((M : ℝ) + 1) * ∑ j ∈ range (M + 1), f j * w u M j := by
  have hsub : range (M + 1) ⊆ range n := range_subset_range.mpr hM
  rw [← sum_subset hsub, mul_sum]
  · refine sum_congr rfl fun j _ => ?_
    have := choose_shift M j
    rw [w, Nat.add_sub_add_right]
    linear_combination (f j * G u j 1 * u j ^ (M - j)) * this
  · intro j _ hj
    rw [mem_range, not_lt] at hj
    rw [Nat.choose_eq_zero_of_lt (by omega)]
    simp

/-- The number of susceptibles `m` in the basis `C(m,j+1) φ_{j+1}^(m-j-1)`. -/
lemma expand_id (u : ℕ → ℝ) (n m : ℕ) (hm : m ≤ n) :
    (m : ℝ) = ∑ j ∈ range n, ((j : ℝ) + 1) * G u j 1 * ((m.choose (j + 1) : ℝ) *
      u j ^ (m - (j + 1))) := by
  cases m with
  | zero => simp
  | succ M =>
    have h := expand_aux u (fun _ => 1) n M hm
    simp only [one_mul] at h
    rw [h, w_sum, mul_one]; push_cast; ring

/-- `m μ_m` in the same basis. -/
lemma expand_mu (φ : ℝ → ℝ) (lamL : ℝ) (n m : ℕ) (hm : m ≤ n) :
    (m : ℝ) * mu φ lamL m = ∑ j ∈ range n, ((j : ℝ) + 1) * (((j : ℝ) + 1) * G (U φ lamL) j 1 *
      ((m.choose (j + 1) : ℝ) * U φ lamL j ^ (m - (j + 1)))) := by
  cases m with
  | zero => simp
  | succ M =>
    rw [expand_aux (U φ lamL) (fun j => (j : ℝ) + 1) n M hm, sum_succ_w, mu_succ]
    push_cast; ring

/-- Transfer of a family of identities (Wald or binomial) to the two expansions. -/
lemma transfer (φ : ℝ → ℝ) (lamL : ℝ) (N : ℕ) (A T : ℕ → ℝ)
    (hA : ∀ j < N + 1, ∑ v ∈ range (N + 1 + 1), A v * (((N + 1 - v).choose (j + 1) : ℝ) *
      U φ lamL j ^ (N + 1 - v - (j + 1))) = ((N + 1).choose (j + 1) : ℝ) * T j) :
    (∑ v ∈ range (N + 1 + 1), A v * ((N + 1 - v : ℕ) : ℝ) =
      ((N : ℝ) + 1) * ∑ j ∈ range (N + 1), (N.choose j : ℝ) * G (U φ lamL) j 1 * T j) ∧
    (∑ v ∈ range (N + 1 + 1), A v * (((N + 1 - v : ℕ) : ℝ) * mu φ lamL (N + 1 - v)) =
      ((N : ℝ) + 1) * ∑ j ∈ range (N + 1), ((j : ℝ) + 1) *
        ((N.choose j : ℝ) * G (U φ lamL) j 1 * T j)) := by
  constructor
  · calc _ = ∑ v ∈ range (N + 1 + 1), ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * G (U φ lamL) j 1 *
          (A v * (((N + 1 - v).choose (j + 1) : ℝ) * U φ lamL j ^ (N + 1 - v - (j + 1)))) := by
          refine sum_congr rfl fun v _ => ?_
          rw [expand_id (U φ lamL) (N + 1) (N + 1 - v) (Nat.sub_le _ _), mul_sum]
          exact sum_congr rfl fun j _ => by ring
      _ = _ := by
          rw [sum_comm, mul_sum]
          refine sum_congr rfl fun j hj => ?_
          rw [← mul_sum, hA j (mem_range.mp hj)]
          have := choose_shift N j
          linear_combination (G (U φ lamL) j 1 * T j) * this
  · calc _ = ∑ v ∈ range (N + 1 + 1), ∑ j ∈ range (N + 1), ((j : ℝ) + 1) *
          (((j : ℝ) + 1) * G (U φ lamL) j 1) *
          (A v * (((N + 1 - v).choose (j + 1) : ℝ) * U φ lamL j ^ (N + 1 - v - (j + 1)))) := by
          refine sum_congr rfl fun v _ => ?_
          rw [expand_mu φ lamL (N + 1) (N + 1 - v) (Nat.sub_le _ _), mul_sum]
          exact sum_congr rfl fun j _ => by ring
      _ = _ := by
          rw [sum_comm, mul_sum]
          refine sum_congr rfl fun j hj => ?_
          rw [← mul_sum, hA j (mem_range.mp hj)]
          have := choose_shift N j
          linear_combination (((j : ℝ) + 1) * G (U φ lamL) j 1 * T j) * this

/-- Ball's triangular system in Wald form. -/
lemma wald (φ : ℝ → ℝ) (lamL π : ℝ) (n k : ℕ) (hk : k ≤ n) :
    ∑ v ∈ range (n + 1), finalSizeProb φ lamL π n v *
      (((n - v).choose k : ℝ) * φ ((k : ℝ) * lamL) ^ (n - v - k)) =
      (n.choose k : ℝ) * π ^ k * φ ((k : ℝ) * lamL) ^ (n - k) := by
  have hsub : range (n - k + 1) ⊆ range (n + 1) := range_subset_range.mpr (by omega)
  rw [← sum_subset hsub, sum_range_succ]
  · have h := finalSizeProb.eq_1 φ lamL π n (n - k)
    rw [sum_attach (range (n - k)) (fun j => (Nat.choose (n - j) (n - k - j) : ℝ) *
      finalSizeProb φ lamL π n j * φ (((n - (n - k) : ℕ) : ℝ) * lamL) ^ (n - k - j)),
      Nat.sub_sub_self hk, Nat.choose_symm hk] at h
    rw [h, Nat.sub_sub_self hk, Nat.choose_self, Nat.sub_self, pow_zero, Nat.cast_one, mul_one, mul_one]
    have : ∑ v ∈ range (n - k), finalSizeProb φ lamL π n v *
        (((n - v).choose k : ℝ) * φ ((k : ℝ) * lamL) ^ (n - v - k)) =
        ∑ j ∈ range (n - k), (Nat.choose (n - j) (n - k - j) : ℝ) *
          finalSizeProb φ lamL π n j * φ ((k : ℝ) * lamL) ^ (n - k - j) := by
      refine sum_congr rfl fun j hj => ?_
      have hj' := mem_range.mp hj
      have e1 : (n - j).choose k = (n - j).choose (n - k - j) := by
        rw [← Nat.choose_symm (show k ≤ n - j by omega)]
        congr 1; omega
      have e2 : n - j - k = n - k - j := by omega
      rw [e1, e2]; ring
    rw [this]; ring
  · intro v hv0 hv
    rw [mem_range, not_lt] at hv
    rw [mem_range] at hv0
    rw [Nat.choose_eq_zero_of_lt (show n - v < k by omega)]
    simp

lemma binomial_transform (n k : ℕ) (hk : k ≤ n) (c q : ℝ) :
    ∑ v ∈ range (n + 1), (n.choose v : ℝ) * c ^ v * (1 - c) ^ (n - v) *
      (((n - v).choose k : ℝ) * q ^ (n - v - k)) =
      (n.choose k : ℝ) * ((1 - c) ^ k * (c + (1 - c) * q) ^ (n - k)) := by
  have hsub : range (n - k + 1) ⊆ range (n + 1) := range_subset_range.mpr (by omega)
  rw [← sum_subset hsub, add_pow, mul_sum, mul_sum]
  · refine sum_congr rfl fun v hv => ?_
    have hv' := mem_range.mp hv
    have e : (n.choose v : ℝ) * ((n - v).choose k : ℝ) = (n.choose k : ℝ) * ((n - k).choose v : ℝ) := by
      have h1 := Nat.choose_mul (n := n) (k := k + v) (s := k) (by omega)
      have h2 := Nat.choose_mul (n := n) (k := k + v) (s := v) (by omega)
      have h3 : (k + v).choose k = (k + v).choose v := by
        rw [← Nat.choose_symm (show k ≤ k + v by omega)]; congr 1; omega
      rw [h3] at h1
      have e1 : k + v - k = v := by omega
      have e2 : k + v - v = k := by omega
      rw [e1] at h1
      rw [e2] at h2
      exact_mod_cast h2.symm.trans h1
    have e1 : n - v = k + (n - k - v) := by omega
    have e2 : n - v - k = n - k - v := by omega
    rw [e2, mul_pow]
    calc _ = ((n.choose v : ℝ) * ((n - v).choose k : ℝ)) * (c ^ v * (1 - c) ^ (n - v) * q ^ (n - k - v)) := by ring
      _ = _ := by rw [e, e1, pow_add]; ring
  · intro v hv0 hv
    rw [mem_range, not_lt] at hv
    rw [mem_range] at hv0
    rw [Nat.choose_eq_zero_of_lt (show n - v < k by omega)]
    simp

lemma finalSize_sum (φ : ℝ → ℝ) (lamL π : ℝ) (n : ℕ) (h0 : φ 0 = 1) :
    ∑ v ∈ range (n + 1), finalSizeProb φ lamL π n v = 1 := by
  have h := wald φ lamL π n 0 (Nat.zero_le n)
  simpa [h0] using h

lemma infectedFrac_eq (φ : ℝ → ℝ) (lamL π : ℝ) (N : ℕ) (h0 : φ 0 = 1) :
    infectedFrac (N + 1) φ lamL π =
      1 - ∑ j ∈ range (N + 1), w (U φ lamL) N j * π ^ (j + 1) := by
  have h := (transfer φ lamL N (finalSizeProb φ lamL π (N + 1))
    (fun j => π ^ (j + 1) * U φ lamL j ^ (N - j)) (fun j hj => by
      have := wald φ lamL π (N + 1) (j + 1) (by omega)
      rw [Nat.add_sub_add_right] at this
      rw [← mul_assoc]; exact this)).1
  have hs := finalSize_sum φ lamL π (N + 1) h0
  have h1 : ∑ v ∈ range (N + 1 + 1), (v : ℝ) * finalSizeProb φ lamL π (N + 1) v =
      ((N : ℝ) + 1) * ∑ v ∈ range (N + 1 + 1), finalSizeProb φ lamL π (N + 1) v -
        ∑ v ∈ range (N + 1 + 1), finalSizeProb φ lamL π (N + 1) v * ((N + 1 - v : ℕ) : ℝ) := by
    rw [mul_sum, ← sum_sub_distrib]
    refine sum_congr rfl fun v hv => ?_
    have hv' : v ≤ N + 1 := by have := mem_range.mp hv; omega
    rw [Nat.cast_sub hv']; push_cast; ring
  have hN : ((N : ℝ) + 1) ≠ 0 := by positivity
  rw [infectedFrac, h1, hs, h]
  push_cast
  rw [div_eq_iff hN]
  have : ∑ j ∈ range (N + 1), (N.choose j : ℝ) * G (U φ lamL) j 1 *
      (π ^ (j + 1) * U φ lamL j ^ (N - j)) =
      ∑ j ∈ range (N + 1), w (U φ lamL) N j * π ^ (j + 1) :=
    sum_congr rfl fun j _ => by rw [w]; ring
  rw [this]; ring

lemma RDI_eq (φ : ℝ → ℝ) (mT lamL lamG π : ℝ) (N : ℕ) :
    RDI (N + 1) φ mT lamL lamG π =
      lamG * mT * ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * (w (U φ lamL) N j * π ^ (j + 1)) := by
  have h := (transfer φ lamL N (finalSizeProb φ lamL π (N + 1))
    (fun j => π ^ (j + 1) * U φ lamL j ^ (N - j)) (fun j hj => by
      have := wald φ lamL π (N + 1) (j + 1) (by omega)
      rw [Nat.add_sub_add_right] at this
      rw [← mul_assoc]; exact this)).2
  have hN : ((N : ℝ) + 1) ≠ 0 := by positivity
  have h1 : RDI (N + 1) φ mT lamL lamG π = lamG * mT / ((N : ℝ) + 1) *
      ∑ v ∈ range (N + 1 + 1), finalSizeProb φ lamL π (N + 1) v *
        (((N + 1 - v : ℕ) : ℝ) * mu φ lamL (N + 1 - v)) := by
    rw [RDI, mul_sum]
    refine sum_congr rfl fun v _ => ?_
    push_cast
    field_simp
  have h2 : ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * ((N.choose j : ℝ) * G (U φ lamL) j 1 *
      (π ^ (j + 1) * U φ lamL j ^ (N - j))) =
      ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * (w (U φ lamL) N j * π ^ (j + 1)) :=
    sum_congr rfl fun j _ => by rw [w]; ring
  rw [h1, h, h2]
  field_simp

/-- The vaccination weights `U_k` (index `k = j + 1`, escape fraction `p = 1 - c`). -/
noncomputable def vw (u : ℕ → ℝ) (N : ℕ) (c : ℝ) (j : ℕ) : ℝ :=
  (N.choose j : ℝ) * G u j 1 * ((1 - c) ^ (j + 1) * (c + (1 - c) * u j) ^ (N - j))

lemma RU_eq (φ : ℝ → ℝ) (mT lamL lamG c : ℝ) (N : ℕ) :
    RU (N + 1) φ mT lamL lamG c =
      lamG * mT * ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * vw (U φ lamL) N c j := by
  have h := (transfer φ lamL N (fun v => ((N + 1).choose v : ℝ) * c ^ v * (1 - c) ^ (N + 1 - v))
    (fun j => (1 - c) ^ (j + 1) * (c + (1 - c) * U φ lamL j) ^ (N - j)) (fun j hj => by
      have := binomial_transform (N + 1) (j + 1) (by omega) c (U φ lamL j)
      rw [Nat.add_sub_add_right] at this
      exact this)).2
  have hN : ((N : ℝ) + 1) ≠ 0 := by positivity
  have h1 : RU (N + 1) φ mT lamL lamG c = lamG * mT / ((N : ℝ) + 1) *
      ∑ v ∈ range (N + 1 + 1), ((N + 1).choose v : ℝ) * c ^ v * (1 - c) ^ (N + 1 - v) *
        (((N + 1 - v : ℕ) : ℝ) * mu φ lamL (N + 1 - v)) := by
    rw [RU, mul_sum]
    refine sum_congr rfl fun v _ => ?_
    push_cast
    field_simp
  rw [h1, h]
  simp only [vw]
  field_simp

/-- The thinned sequence `1 - p + p φ_k` with `p = 1 - c`. -/
lemma vw_eq (u : ℕ → ℝ) (N : ℕ) (c : ℝ) (j : ℕ) :
    vw u N c j = (1 - c) * w (fun j => 1 - (1 - c) + (1 - c) * u j) N j := by
  have h := G_affine (1 - c) j u 1
  have e : 1 - (1 - c) + (1 - c) * 1 = 1 := by ring
  rw [e] at h
  have e2 : 1 - (1 - c) + (1 - c) * u j = c + (1 - c) * u j := by ring
  rw [vw, w, h, e2]
  ring

lemma vw_sum (u : ℕ → ℝ) (N : ℕ) (c : ℝ) : ∑ j ∈ range (N + 1), vw u N c j = 1 - c := by
  simp only [vw_eq]
  rw [← mul_sum, w_sum, mul_one]

lemma vw_moment (u : ℕ → ℝ) (N : ℕ) (c : ℝ) :
    ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * vw u N c j =
      (1 - c) * ((N : ℝ) + 1 - S (fun j => 1 - (1 - c) + (1 - c) * u j) N 1) := by
  rw [← sum_succ_w, mul_sum]
  exact sum_congr rfl fun j _ => by rw [vw_eq]; ring

/-! ### Section 3: the single crossing -/

/-- `V L p t = log ((exp (L t) - p) / (1 - p))`, used for `0 < p < 1`, `L > 0`, `t ≥ 0`. -/
noncomputable def V (L p t : ℝ) : ℝ := Real.log (Real.exp (L * t) - p) - Real.log (1 - p)

lemma exp_sub_pos {L p t : ℝ} (hp : p < 1) (hL : 0 < L) (ht : 0 ≤ t) :
    0 < Real.exp (L * t) - p := by
  have := Real.add_one_le_exp (L * t)
  have h : 0 ≤ L * t := mul_nonneg hL.le ht
  linarith

lemma exp_hasDeriv (L t : ℝ) : HasDerivAt (fun t => Real.exp (L * t)) (L * Real.exp (L * t)) t := by
  have h := ((hasDerivAt_id t).const_mul L).exp
  exact h.congr_deriv (by simp [mul_comm])

lemma V_hasDeriv {L p t : ℝ} (hp : p < 1) (hL : 0 < L) (ht : 0 ≤ t) :
    HasDerivAt (V L p) (L * Real.exp (L * t) / (Real.exp (L * t) - p)) t :=
  (((exp_hasDeriv L t).sub_const p).log (exp_sub_pos hp hL ht).ne').sub_const _

/-- `t (1 + t) V' t - V t > 0` for `t > 0` when `0 < p < 1`, `L > 0`, and `p L ≤ 1 - p`. -/
lemma V_aux {L p : ℝ} (hp0 : 0 < p) (hp : p < 1) (hL : 0 < L) (hpL : p * L ≤ 1 - p) {t : ℝ}
    (ht : 0 < t) : V L p t < t * (1 + t) * (L * Real.exp (L * t) / (Real.exp (L * t) - p)) := by
  let f : ℝ → ℝ := fun t =>
    t * (1 + t) * (L * Real.exp (L * t) / (Real.exp (L * t) - p)) - V L p t
  have hd : ∀ s, 0 ≤ s → HasDerivAt f (s * L * Real.exp (L * s) *
      (2 * (Real.exp (L * s) - p) - p * L * (1 + s)) / (Real.exp (L * s) - p) ^ 2) s := by
    intro s hs
    have hE := exp_sub_pos hp hL hs
    have h1 : HasDerivAt (fun t : ℝ => t * (1 + t)) (1 * (1 + s) + s * 1) s :=
      (hasDerivAt_id s).mul ((hasDerivAt_id s).const_add 1)
    have h2 : HasDerivAt (fun t => L * Real.exp (L * t) / (Real.exp (L * t) - p))
        ((L * (L * Real.exp (L * s)) * (Real.exp (L * s) - p) -
          L * Real.exp (L * s) * (L * Real.exp (L * s))) / (Real.exp (L * s) - p) ^ 2) s :=
      ((exp_hasDeriv L s).const_mul L).div ((exp_hasDeriv L s).sub_const p) hE.ne'
    refine ((h1.mul h2).sub (V_hasDeriv hp hL hs)).congr_deriv ?_
    have hE' := hE.ne'
    field_simp
    ring
  have hmono : StrictMonoOn f (Set.Ici 0) := by
    refine strictMonoOn_of_deriv_pos (convex_Ici _)
      (fun s hs => (hd s hs).continuousAt.continuousWithinAt) ?_
    intro s hs
    rw [interior_Ici, Set.mem_Ioi] at hs
    rw [(hd s hs.le).deriv]
    have hE := exp_sub_pos hp hL hs.le
    have h1 := Real.add_one_le_exp (L * s)
    have h2 : 0 < (2 - p) * (L * s) := mul_pos (by linarith) (mul_pos hL hs)
    have h3 : 0 < 2 * (Real.exp (L * s) - p) - p * L * (1 + s) := by nlinarith
    positivity
  have h := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr ht.le) ht
  have h0 : f 0 = 0 := by simp [f, V]
  rw [h0] at h
  simp only [f] at h
  linarith

lemma V_ratio_mono {L p : ℝ} (hp0 : 0 < p) (hp : p < 1) (hL : 0 < L) (hpL : p * L ≤ 1 - p) :
    StrictMonoOn (fun t => (1 + t⁻¹) * V L p t) (Set.Ioi 0) := by
  have hd : ∀ t, 0 < t → HasDerivAt (fun t => (1 + t⁻¹) * V L p t)
      ((t * (1 + t) * (L * Real.exp (L * t) / (Real.exp (L * t) - p)) - V L p t) / t ^ 2) t := by
    intro t ht
    have hE := (exp_sub_pos hp hL ht.le).ne'
    refine (((hasDerivAt_inv ht.ne').const_add 1).mul (V_hasDeriv hp hL ht.le)).congr_deriv ?_
    have ht' := ht.ne'
    field_simp
    ring
  refine strictMonoOn_of_deriv_pos (convex_Ioi _)
    (fun t ht => (hd t ht).continuousAt.continuousWithinAt) ?_
  intro t ht
  rw [interior_Ioi, Set.mem_Ioi] at ht
  rw [(hd t ht).deriv]
  exact div_pos (sub_pos.mpr (V_aux hp0 hp hL hpL ht)) (by positivity)

lemma brace_rewrite {p π q : ℝ} (hp0 : 0 < p) (hπ : 0 < π) {k m : ℕ} (hm : 0 < m) :
    π ^ k * q ^ m = p ^ k * (Real.exp (Real.log (π / p) * ((k : ℝ) / m)) * q) ^ m := by
  have hm' : (m : ℝ) ≠ 0 := by positivity
  have h : Real.exp (Real.log (π / p) * ((k : ℝ) / m)) ^ m = (π / p) ^ k := by
    rw [← Real.exp_nat_mul]
    have : (m : ℝ) * (Real.log (π / p) * ((k : ℝ) / m)) = (k : ℝ) * Real.log (π / p) := by
      field_simp
    rw [this, Real.exp_nat_mul, Real.exp_log (div_pos hπ hp0)]
  rw [mul_pow, h, div_pow]
  field_simp

lemma neg_log_le_V {p π q : ℝ} (hp0 : 0 < p) (hp : p < 1) (hpπ : p < π) (hq : 0 < q) {k m : ℕ}
    (hm : 0 < m) (h : p ^ k * (1 - p + p * q) ^ m ≤ π ^ k * q ^ m) :
    -Real.log q ≤ V (Real.log (π / p)) p ((k : ℝ) / m) := by
  have hπ := hp0.trans hpπ
  have hL : 0 < Real.log (π / p) := Real.log_pos ((one_lt_div hp0).mpr hpπ)
  have hE := exp_sub_pos hp hL (show (0 : ℝ) ≤ (k : ℝ) / m by positivity)
  rw [brace_rewrite hp0 hπ hm] at h
  have h1 := le_of_mul_le_mul_left h (pow_pos hp0 k)
  have h2 := le_of_pow_le_pow_left₀ hm.ne' (by positivity) h1
  have h3 : 1 - p ≤ (Real.exp (Real.log (π / p) * ((k : ℝ) / m)) - p) * q := by linarith
  have h4 := Real.log_le_log (by linarith) h3
  rw [Real.log_mul hE.ne' hq.ne'] at h4
  rw [V]; linarith

lemma brace_lt_of_lt_V {p π q : ℝ} (hp0 : 0 < p) (hp : p < 1) (hpπ : p < π) (hq : 0 < q) {k m : ℕ}
    (hm : 0 < m) (h : -Real.log q < V (Real.log (π / p)) p ((k : ℝ) / m)) :
    p ^ k * (1 - p + p * q) ^ m < π ^ k * q ^ m := by
  have hπ := hp0.trans hpπ
  have hL : 0 < Real.log (π / p) := Real.log_pos ((one_lt_div hp0).mpr hpπ)
  have hE := exp_sub_pos hp hL (show (0 : ℝ) ≤ (k : ℝ) / m by positivity)
  rw [brace_rewrite hp0 hπ hm]
  have h1 : Real.log (1 - p) < Real.log ((Real.exp (Real.log (π / p) * ((k : ℝ) / m)) - p) * q) := by
    rw [Real.log_mul hE.ne' hq.ne']
    rw [V] at h; linarith
  have h2 := (Real.log_lt_log_iff (by linarith) (mul_pos hE hq)).mp h1
  have h3 : 1 - p + p * q < Real.exp (Real.log (π / p) * ((k : ℝ) / m)) * q := by linarith
  have h4 : 0 ≤ 1 - p + p * q := by have := mul_pos hp0 hq; linarith
  exact mul_lt_mul_of_pos_left (pow_lt_pow_left₀ h3 h4 hm.ne') (pow_pos hp0 k)

lemma cross_step {u : ℕ → ℝ} {p π : ℝ} {N : ℕ} (hu : ∀ j, 0 < u j)
    (hq : ∀ i j, i ≤ j → u i ^ (j + 1) ≤ u j ^ (i + 1))
    (hp0 : 0 < p) (hpπ : p < π) (hπ1 : π < 1) {i j : ℕ} (hij : i < j) (hj : j ≤ N)
    (h : p ^ (i + 1) * (1 - p + p * u i) ^ (N - i) ≤ π ^ (i + 1) * u i ^ (N - i)) :
    p ^ (j + 1) * (1 - p + p * u j) ^ (N - j) < π ^ (j + 1) * u j ^ (N - j) := by
  have hp1 : p < 1 := hpπ.trans hπ1
  have hπ := hp0.trans hpπ
  rcases hj.eq_or_lt with rfl | hjN
  · simpa using pow_lt_pow_left₀ hpπ hp0.le (Nat.succ_ne_zero j)
  have hL : 0 < Real.log (π / p) := Real.log_pos ((one_lt_div hp0).mpr hpπ)
  have hpL : p * Real.log (π / p) ≤ 1 - p := by
    have h1 := Real.log_le_sub_one_of_pos (div_pos hπ hp0)
    have h2 : p * (π / p - 1) = π - p := by field_simp
    have h3 := mul_le_mul_of_nonneg_left h1 hp0.le
    linarith
  have hiN : i < N := hij.trans hjN
  have hi' : (0 : ℝ) < ((N - i : ℕ) : ℝ) := by exact_mod_cast Nat.sub_pos_of_lt hiN
  have hj' : (0 : ℝ) < ((N - j : ℕ) : ℝ) := by exact_mod_cast Nat.sub_pos_of_lt hjN
  have hci : ((N - i : ℕ) : ℝ) = N - i := Nat.cast_sub hiN.le
  have hcj : ((N - j : ℕ) : ℝ) = N - j := Nat.cast_sub hjN.le
  have hijR : (i : ℝ) < j := by exact_mod_cast hij
  have h1 := neg_log_le_V hp0 hp1 hpπ (hu i) (Nat.sub_pos_of_lt hiN) h
  refine brace_lt_of_lt_V hp0 hp1 hpπ (hu j) (Nat.sub_pos_of_lt hjN) ?_
  set ti : ℝ := ((i + 1 : ℕ) : ℝ) / ((N - i : ℕ) : ℝ) with hti
  set tj : ℝ := ((j + 1 : ℕ) : ℝ) / ((N - j : ℕ) : ℝ) with htj
  have hti0 : 0 < ti := div_pos (by positivity) hi'
  have htj0 : 0 < tj := div_pos (by positivity) hj'
  have htt : ti < tj := by
    rw [hti, htj, div_lt_div_iff₀ hi' hj', hci, hcj]
    push_cast
    nlinarith [(Nat.cast_nonneg N : (0 : ℝ) ≤ N)]
  have h2 := V_ratio_mono hp0 hp1 hL hpL hti0 htj0 htt
  have ei : 1 + ti⁻¹ = ((N : ℝ) + 1) / ((i : ℝ) + 1) := by
    rw [hti, hci]; push_cast
    have : (N : ℝ) - i ≠ 0 := by rw [← hci]; exact hi'.ne'
    field_simp; ring
  have ej : 1 + tj⁻¹ = ((N : ℝ) + 1) / ((j : ℝ) + 1) := by
    rw [htj, hcj]; push_cast
    have : (N : ℝ) - j ≠ 0 := by rw [← hcj]; exact hj'.ne'
    field_simp; ring
  simp only [ei, ej] at h2
  have h3 := Real.log_le_log (pow_pos (hu i) _) (hq i j hij.le)
  rw [Real.log_pow, Real.log_pow] at h3
  push_cast at h3
  have hi1 : (0 : ℝ) < (i : ℝ) + 1 := by positivity
  have hj1 : (0 : ℝ) < (j : ℝ) + 1 := by positivity
  have hN1 : (0 : ℝ) < (N : ℝ) + 1 := by positivity
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div, div_lt_div_iff₀ hi1 hj1, mul_assoc, mul_assoc,
    mul_lt_mul_iff_right₀ hN1] at h2
  -- h2 : V ti * (j+1) < V tj * (i+1)
  have h4 := mul_le_mul_of_nonneg_right h1 hj1.le
  have h5 : -Real.log (u j) * ((i : ℝ) + 1) < V (Real.log (π / p)) p tj * ((i : ℝ) + 1) := by
    linarith
  exact lt_of_mul_lt_mul_right h5 hi1.le

/-- A sequence with total zero that changes sign once, from negative to positive, has a
positive first moment. -/
lemma sum_cross {d : ℕ → ℝ} {N : ℕ} (hN : 1 ≤ N) (h0 : ∑ j ∈ range (N + 1), d j = 0)
    (hstep : ∀ i j, i < j → j ≤ N → 0 ≤ d i → 0 < d j) (hlast : 0 < d N) :
    0 < ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * d j := by
  classical
  have hex : ∃ i, i ≤ N ∧ 0 ≤ d i := ⟨N, le_rfl, hlast.le⟩
  obtain ⟨m, ⟨hmN, hm0⟩, hmin⟩ : ∃ m, (m ≤ N ∧ 0 ≤ d m) ∧ ∀ i < m, d i < 0 := by
    refine ⟨Nat.find hex, Nat.find_spec hex, fun i hi => ?_⟩
    by_contra hcon
    exact Nat.find_min hex hi ⟨(hi.le.trans (Nat.find_spec hex).1), not_lt.mp hcon⟩
  have hsum : ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * d j =
      ∑ j ∈ range (N + 1), ((j : ℝ) - m) * d j := by
    have : ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * d j - ∑ j ∈ range (N + 1), ((j : ℝ) - m) * d j =
        ((m : ℝ) + 1) * ∑ j ∈ range (N + 1), d j := by
      rw [← sum_sub_distrib, mul_sum]
      exact sum_congr rfl fun j _ => by ring
    rw [h0, mul_zero] at this
    linarith
  rw [hsum]
  refine sum_pos' (fun j hj => ?_) ?_
  · rcases lt_trichotomy j m with h | h | h
    · have h1 := hmin j h
      have h2 : (j : ℝ) < m := by exact_mod_cast h
      exact (mul_pos_of_neg_of_neg (by linarith) h1).le
    · rw [h]; simp
    · have h1 := hstep m j h (by have := mem_range.mp hj; omega) hm0
      have h2 : (m : ℝ) < j := by exact_mod_cast h
      exact (mul_pos (by linarith) h1).le
  · rcases hmN.eq_or_lt with h | h
    · refine ⟨0, mem_range.mpr (by omega), ?_⟩
      have h1 := hmin 0 (by omega)
      have h2 : (0 : ℝ) < m := by exact_mod_cast (show 0 < m by omega)
      push_cast
      exact mul_pos_of_neg_of_neg (by linarith) h1
    · refine ⟨N, mem_range.mpr (by omega), ?_⟩
      have h2 : (m : ℝ) < N := by exact_mod_cast h
      exact mul_pos (by linarith) hlast

/-- The comparison `R_U(1 - p) < R_DI(π)` at equal susceptible fraction `p`. -/
lemma moment_lt {u : ℕ → ℝ} {p π : ℝ} {N : ℕ} (hN : 1 ≤ N) (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1)
    (hanti : Antitone u) (hq : ∀ i j, i ≤ j → u i ^ (j + 1) ≤ u j ^ (i + 1))
    (hp0 : 0 < p) (hpπ : p < π) (hπ1 : π < 1)
    (hp : ∑ j ∈ range (N + 1), w u N j * π ^ (j + 1) = p) :
    ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * vw u N (1 - p) j <
      ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * (w u N j * π ^ (j + 1)) := by
  have hd : ∀ j, w u N j * π ^ (j + 1) - vw u N (1 - p) j = (N.choose j : ℝ) * G u j 1 *
      (π ^ (j + 1) * u j ^ (N - j) - p ^ (j + 1) * (1 - p + p * u j) ^ (N - j)) := by
    intro j
    rw [w, vw, sub_sub_cancel]; ring
  have hc : ∀ j ≤ N, 0 < (N.choose j : ℝ) * G u j 1 := fun j hj =>
    mul_pos (by exact_mod_cast Nat.choose_pos hj) (G_pos j u hanti 1 hu1)
  have h := sum_cross (d := fun j => w u N j * π ^ (j + 1) - vw u N (1 - p) j) hN ?_ ?_ ?_
  · have e : ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * (w u N j * π ^ (j + 1) - vw u N (1 - p) j) =
        ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * (w u N j * π ^ (j + 1)) -
        ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * vw u N (1 - p) j := by
      rw [← sum_sub_distrib]
      exact sum_congr rfl fun j _ => by ring
    rw [e] at h
    linarith
  · rw [sum_sub_distrib, hp, vw_sum]; ring
  · intro i j hij hj hi
    simp only [hd] at hi ⊢
    have hi' := nonneg_of_mul_nonneg_right hi (hc i (by omega))
    exact mul_pos (hc j hj) (sub_pos.mpr
      (cross_step hu hq hp0 hpπ hπ1 hij hj (sub_nonneg.mp hi')))
  · simp only [hd]
    refine mul_pos (hc N le_rfl) (sub_pos.mpr ?_)
    simpa using pow_lt_pow_left₀ hpπ hp0.le (Nat.succ_ne_zero N)

/-! ### Section 4: critical values -/

/-- `P(π) = ∑ w_j π^(j+1)`, the fraction left susceptible by the first epidemic. -/
noncomputable def Pf (u : ℕ → ℝ) (N : ℕ) (x : ℝ) : ℝ := ∑ j ∈ range (N + 1), w u N j * x ^ (j + 1)

/-- `E(π) = ∑ (j+1) w_j π^(j+1)`. -/
noncomputable def Ef (u : ℕ → ℝ) (N : ℕ) (x : ℝ) : ℝ :=
  ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * (w u N j * x ^ (j + 1))

lemma w_pos {u : ℕ → ℝ} (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1) (hanti : Antitone u) {N j : ℕ}
    (hj : j ≤ N) : 0 < w u N j :=
  mul_pos (mul_pos (by exact_mod_cast Nat.choose_pos hj) (pow_pos (hu j) _))
    (G_pos j u hanti 1 hu1)

lemma Pf_one (u : ℕ → ℝ) (N : ℕ) : Pf u N 1 = 1 := by
  simpa [Pf] using w_sum u N

lemma Ef_strictMono {u : ℕ → ℝ} (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1) (hanti : Antitone u) (N : ℕ)
    {x y : ℝ} (hx : 0 ≤ x) (hxy : x < y) : Ef u N x < Ef u N y := by
  refine sum_lt_sum_of_nonempty ⟨0, by simp⟩ fun j hj => ?_
  have hw := w_pos hu hu1 hanti (show j ≤ N by have := mem_range.mp hj; omega)
  have := pow_lt_pow_left₀ hxy hx (Nat.succ_ne_zero j)
  gcongr

lemma Pf_lt {u : ℕ → ℝ} (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1) (hanti : Antitone u) {N : ℕ}
    (hN : 1 ≤ N) {x : ℝ} (hx : 0 < x) (hx1 : x < 1) : Pf u N x < x := by
  have h : x = ∑ j ∈ range (N + 1), w u N j * x := by rw [← sum_mul, w_sum, one_mul]
  conv_rhs => rw [h]
  refine sum_lt_sum (fun j hj => ?_) ⟨1, mem_range.mpr (by omega), ?_⟩
  · have hw := w_pos hu hu1 hanti (show j ≤ N by have := mem_range.mp hj; omega)
    exact mul_le_mul_of_nonneg_left (pow_le_of_le_one hx.le hx1.le (Nat.succ_ne_zero j)) hw.le
  · have hw := w_pos hu hu1 hanti hN
    refine mul_lt_mul_of_pos_left ?_ hw
    have := mul_lt_mul_of_pos_left hx1 hx
    simpa [pow_succ] using this

lemma Pf_pos {u : ℕ → ℝ} (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1) (hanti : Antitone u) (N : ℕ)
    {x : ℝ} (hx : 0 < x) : 0 < Pf u N x := by
  refine sum_pos (fun j hj => ?_) ⟨0, by simp⟩
  exact mul_pos (w_pos hu hu1 hanti (by have := mem_range.mp hj; omega)) (pow_pos hx _)

lemma one_sub_Pf (u : ℕ → ℝ) (N : ℕ) (x : ℝ) :
    1 - Pf u N x = ∑ j ∈ range (N + 1), w u N j * (1 - x ^ (j + 1)) := by
  have h := w_sum u N
  simp only [mul_sub, mul_one, sum_sub_distrib, h, Pf]

/-- `-log x * E(x) < 1 - P(x)`. -/
lemma log_mul_Ef_lt {u : ℕ → ℝ} (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1) (hanti : Antitone u) (N : ℕ)
    {x : ℝ} (hx : 0 < x) (hx1 : x < 1) : -Real.log x * Ef u N x < 1 - Pf u N x := by
  rw [one_sub_Pf, Ef, mul_sum]
  refine sum_lt_sum_of_nonempty ⟨0, by simp⟩ fun j hj => ?_
  have hw := w_pos hu hu1 hanti (show j ≤ N by have := mem_range.mp hj; omega)
  set y := x ^ (j + 1) with hy
  have hy0 : 0 < y := pow_pos hx _
  have hy1 : y < 1 := pow_lt_one₀ hx.le hx1 (Nat.succ_ne_zero j)
  have hlog : Real.log y = ((j : ℝ) + 1) * Real.log x := by
    rw [hy, Real.log_pow]; push_cast; ring
  have h1 := Real.log_lt_sub_one_of_pos (inv_pos.mpr hy0) (by
    intro h; rw [inv_eq_one] at h; linarith)
  rw [Real.log_inv] at h1
  have h2 := mul_lt_mul_of_pos_left h1 hy0
  rw [mul_sub, mul_inv_cancel₀ hy0.ne', mul_one, hlog] at h2
  calc -Real.log x * (((j : ℝ) + 1) * (w u N j * y)) =
        w u N j * (y * -(((j : ℝ) + 1) * Real.log x)) := by ring
    _ < w u N j * (1 - y) := mul_lt_mul_of_pos_left h2 hw

/-- `1 - P(x) < -log x * E(1)`. -/
lemma one_sub_Pf_lt {u : ℕ → ℝ} (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1) (hanti : Antitone u) (N : ℕ)
    {x : ℝ} (hx : 0 < x) (hx1 : x < 1) : 1 - Pf u N x < -Real.log x * Ef u N 1 := by
  rw [one_sub_Pf, Ef, mul_sum]
  refine sum_lt_sum_of_nonempty ⟨0, by simp⟩ fun j hj => ?_
  have hw := w_pos hu hu1 hanti (show j ≤ N by have := mem_range.mp hj; omega)
  set y := x ^ (j + 1) with hy
  have hy0 : 0 < y := pow_pos hx _
  have hy1 : y < 1 := pow_lt_one₀ hx.le hx1 (Nat.succ_ne_zero j)
  have hlog : Real.log y = ((j : ℝ) + 1) * Real.log x := by
    rw [hy, Real.log_pow]; push_cast; ring
  have h1 := Real.log_lt_sub_one_of_pos hy0 hy1.ne
  rw [hlog] at h1
  calc w u N j * (1 - y) < w u N j * -(((j : ℝ) + 1) * Real.log x) :=
        mul_lt_mul_of_pos_left (by linarith) hw
    _ = -Real.log x * (((j : ℝ) + 1) * (w u N j * 1 ^ (j + 1))) := by rw [one_pow]; ring

/-- The attack rate per unit of infection pressure decreases with the pressure. -/
lemma ratio_lt {u : ℕ → ℝ} (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1) (hanti : Antitone u) (N : ℕ)
    {x y : ℝ} (hx : 0 < x) (hxy : x < y) (hy1 : y < 1) :
    (1 - Pf u N x) * -Real.log y < (1 - Pf u N y) * -Real.log x := by
  have hy := hx.trans hxy
  have hs : 0 < -Real.log y := neg_pos.mpr (Real.log_neg hy hy1)
  have hst : -Real.log y < -Real.log x := neg_lt_neg (Real.log_lt_log hx hxy)
  rw [one_sub_Pf, one_sub_Pf, sum_mul, sum_mul]
  refine sum_lt_sum_of_nonempty ⟨0, by simp⟩ fun j hj => ?_
  have hw := w_pos hu hu1 hanti (show j ≤ N by have := mem_range.mp hj; omega)
  rw [mul_assoc, mul_assoc]
  refine mul_lt_mul_of_pos_left ?_ hw
  set s := -Real.log y
  set t := -Real.log x
  have ht : 0 < t := hs.trans hst
  have ex : x ^ (j + 1) = Real.exp (((j + 1 : ℕ) : ℝ) * -t) := by
    rw [Real.exp_nat_mul, neg_neg, Real.exp_log hx]
  have ey : y ^ (j + 1) = Real.exp (((j + 1 : ℕ) : ℝ) * -s) := by
    rw [Real.exp_nat_mul, neg_neg, Real.exp_log hy]
  have hne : ((j + 1 : ℕ) : ℝ) * -t ≠ 0 := by
    have : (0 : ℝ) < ((j + 1 : ℕ) : ℝ) := by positivity
    exact (mul_neg_of_pos_of_neg this (by linarith)).ne
  have hconv := strictConvexOn_exp.2 (Set.mem_univ (((j + 1 : ℕ) : ℝ) * -t)) (Set.mem_univ 0) hne
    (div_pos hs ht) (sub_pos.mpr ((div_lt_one ht).mpr hst)) (by ring)
  have e1 : (s / t) • (((j + 1 : ℕ) : ℝ) * -t) + (1 - s / t) • (0 : ℝ) =
      ((j + 1 : ℕ) : ℝ) * -s := by
    simp only [smul_eq_mul, mul_zero, add_zero]
    field_simp
  rw [e1, ← ex, ← ey, Real.exp_zero, smul_eq_mul, smul_eq_mul, mul_one] at hconv
  have h1 := mul_lt_mul_of_pos_right hconv ht
  have e2 : (s / t * x ^ (j + 1) + (1 - s / t)) * t = s * x ^ (j + 1) + t - s := by
    field_simp
    ring
  rw [e2] at h1
  linarith

lemma log_unique {u : ℕ → ℝ} (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1) (hanti : Antitone u) (N : ℕ)
    {K x y : ℝ} (hx : 0 < x) (hx1 : x < 1) (hy : 0 < y) (hy1 : y < 1)
    (ex : -Real.log x = K * (1 - Pf u N x)) (ey : -Real.log y = K * (1 - Pf u N y)) : x = y := by
  rcases lt_trichotomy x y with h | h | h
  · have := ratio_lt hu hu1 hanti N hx h hy1
    rw [ex, ey] at this
    exact absurd this (by rw [not_lt]; exact le_of_eq (by ring))
  · exact h
  · have := ratio_lt hu hu1 hanti N hy h hx1
    rw [ex, ey] at this
    exact absurd this (by rw [not_lt]; exact le_of_eq (by ring))

lemma vac_strictAnti {u : ℕ → ℝ} (hu : ∀ j, 0 < u j) (hu1 : u 0 < 1) (hanti : Antitone u) (N : ℕ)
    {c d : ℝ} (hc : 0 ≤ c) (hcd : c < d) (hd : d ≤ 1) :
    ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * vw u N d j <
      ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * vw u N c j := by
  have hle1 : ∀ j, u j ≤ 1 := fun j => (hanti (Nat.zero_le j)).trans hu1.le
  have hA : ∀ e : ℝ, 0 ≤ e → e ≤ 1 → Antitone (fun j => 1 - (1 - e) + (1 - e) * u j) := by
    intro e _ he1 i j hij
    have := mul_le_mul_of_nonneg_left (hanti hij) (sub_nonneg.mpr he1)
    simp only; linarith
  have hP : ∀ e : ℝ, 0 ≤ e → e ≤ 1 → ∀ j, 0 ≤ 1 - (1 - e) + (1 - e) * u j := by
    intro e he he1 j
    have := mul_nonneg (sub_nonneg.mpr he1) (hu j).le
    linarith
  have hT : ∀ e : ℝ, 0 ≤ e → e ≤ 1 → 1 - (1 - e) + (1 - e) * u 0 ≤ 1 := by
    intro e _ he1
    have := mul_le_mul_of_nonneg_left hu1.le (sub_nonneg.mpr he1)
    linarith
  have hc1 : c ≤ 1 := hcd.le.trans hd
  have hd0 : 0 ≤ d := hc.trans hcd.le
  have hS := S_mono N _ _ (hA c hc hc1) (hA d hd0 hd) (hP c hc hc1) (fun j => by
    have := mul_le_mul_of_nonneg_left (hle1 j) (sub_nonneg.mpr hcd.le)
    linarith) 1 (hT d hd0 hd)
  have hSc := S_le _ (hA c hc hc1) (hP c hc hc1) N 1 (hT c hc hc1)
  rw [one_pow, mul_one] at hSc
  rw [vw_moment, vw_moment]
  set Sc := S (fun j => 1 - (1 - c) + (1 - c) * u j) N 1
  set Sd := S (fun j => 1 - (1 - d) + (1 - d) * u j) N 1
  have h1 : (1 - d) * ((N : ℝ) + 1 - Sd) ≤ (1 - d) * ((N : ℝ) + 1 - Sc) :=
    mul_le_mul_of_nonneg_left (by linarith) (by linarith)
  have h2 : (1 - d) * ((N : ℝ) + 1 - Sc) < (1 - c) * ((N : ℝ) + 1 - Sc) :=
    mul_lt_mul_of_pos_right (by linarith) (by linarith)
  linarith

/-- The main theorem for a general transform satisfying the listed inequalities. -/
theorem core (φ : ℝ → ℝ) (mT lamL lamG : ℝ) (n : ℕ) (hn : 2 ≤ n) (h0 : φ 0 = 1)
    (hu : ∀ j, 0 < U φ lamL j) (hu1 : U φ lamL 0 < 1) (hanti : Antitone (U φ lamL))
    (hq : ∀ i j, i ≤ j → U φ lamL i ^ (j + 1) ≤ U φ lamL j ^ (i + 1))
    (ha : 0 < lamG * mT) (hR : 1 < Rstar n φ mT lamL lamG) :
    HerdImmunityHolds n φ mT lamL lamG := by
  obtain ⟨N, rfl⟩ : ∃ N, n = N + 1 := ⟨n - 1, by omega⟩
  have hN : 1 ≤ N := by omega
  set u := U φ lamL with hudef
  set a := lamG * mT with hadef
  have hI : ∀ x, infectedFrac (N + 1) φ lamL x = 1 - Pf u N x := fun x =>
    infectedFrac_eq φ lamL x N h0
  have hD : ∀ x, RDI (N + 1) φ mT lamL lamG x = a * Ef u N x := fun x =>
    RDI_eq φ mT lamL lamG x N
  have hV : ∀ c, RU (N + 1) φ mT lamL lamG c =
      a * ∑ j ∈ range (N + 1), ((j : ℝ) + 1) * vw u N c j := fun c => RU_eq φ mT lamL lamG c N
  have hE1 : Ef u N 1 = mu φ lamL (N + 1) := by
    rw [mu_succ, ← sum_succ_w, Ef]
    exact sum_congr rfl fun j _ => by rw [one_pow, mul_one]
  have hRs : Rstar (N + 1) φ mT lamL lamG = a * Ef u N 1 := by rw [Rstar, hE1, hadef]; ring
  rw [hRs] at hR
  -- the critical vaccination coverage
  have hVanti : ∀ c d : ℝ, 0 ≤ c → c < d → d ≤ 1 →
      RU (N + 1) φ mT lamL lamG d < RU (N + 1) φ mT lamL lamG c := by
    intro c d hc hcd hd
    rw [hV, hV]
    exact mul_lt_mul_of_pos_left (vac_strictAnti hu hu1 hanti N hc hcd hd) ha
  have hVcont : Continuous (fun c => RU (N + 1) φ mT lamL lamG c) := by
    simp only [RU]
    fun_prop
  have hV0 : RU (N + 1) φ mT lamL lamG 0 = a * Ef u N 1 := by
    rw [hV, Ef]
    congr 1
    exact sum_congr rfl fun j _ => by
      rw [vw, w, sub_zero, one_pow, one_mul, zero_add, one_mul]; ring
  have hV1 : RU (N + 1) φ mT lamL lamG 1 = 0 := by
    rw [hV, sum_eq_zero, mul_zero]
    intro j _
    simp [vw]
  obtain ⟨hC, hCmem, hCeq⟩ := intermediate_value_Ioo' (zero_le_one' ℝ) hVcont.continuousOn
    (show (1 : ℝ) ∈ Set.Ioo (RU (N + 1) φ mT lamL lamG 1) (RU (N + 1) φ mT lamL lamG 0) by
      rw [hV0, hV1]; exact ⟨one_pos, hR⟩)
  simp only at hCeq
  -- the critical escape probability
  have hEcont : Continuous (fun x => a * Ef u N x) := by
    simp only [Ef]
    fun_prop
  have hE0 : Ef u N 0 = 0 := by
    rw [Ef]; exact sum_eq_zero fun j _ => by simp
  obtain ⟨x, hxmem, hxeq⟩ := intermediate_value_Ioo (zero_le_one' ℝ) hEcont.continuousOn
    (show (1 : ℝ) ∈ Set.Ioo (a * Ef u N 0) (a * Ef u N 1) by
      rw [hE0, mul_zero]; exact ⟨one_pos, hR⟩)
  simp only at hxeq
  obtain ⟨hx0, hx1⟩ := hxmem
  have hPx : Pf u N x < x := Pf_lt hu hu1 hanti hN hx0 hx1
  have hPx0 : 0 < Pf u N x := Pf_pos hu hu1 hanti N hx0
  have hz : 0 < 1 - Pf u N x := by linarith
  have haz : 0 < a * (1 - Pf u N x) := mul_pos ha hz
  have hl : 0 < -Real.log x := neg_pos.mpr (Real.log_neg hx0 hx1)
  -- reformulation of the final-size equation
  have hfix : ∀ K y : ℝ, 0 < y → (y = Real.exp (-(K * lamG * mT * infectedFrac (N + 1) φ lamL y)) ↔
      -Real.log y = K * a * (1 - Pf u N y)) := by
    intro K y hy
    have e : K * lamG * mT * infectedFrac (N + 1) φ lamL y = K * a * (1 - Pf u N y) := by
      rw [hI, hadef]; ring
    rw [e]
    constructor
    · intro h
      have h' := congrArg Real.log h
      rw [Real.log_exp] at h'
      linarith
    · intro h
      rw [← h, neg_neg, Real.exp_log hy]
  have hxK : -Real.log x = -Real.log x / (a * (1 - Pf u N x)) * a * (1 - Pf u N x) := by
    rw [mul_assoc, div_mul_cancel₀ _ haz.ne']
  refine ⟨hC, -Real.log x / (a * (1 - Pf u N x)), x, ⟨hCmem, hCeq, ?_⟩,
    ⟨⟨?_, ?_⟩, ⟨hx0, hx1⟩, (hfix _ x hx0).mpr hxK, ?_, by rw [hD]; exact hxeq, ?_⟩, ?_, ?_⟩
  · intro c hc hceq
    rcases lt_trichotomy c hC with h | h | h
    · have := hVanti c hC hc.1.le h hCmem.2.le
      rw [hceq, hCeq] at this
      exact absurd this (lt_irrefl 1)
    · exact h
    · have := hVanti hC c hCmem.1.le h hc.2.le
      rw [hceq, hCeq] at this
      exact absurd this (lt_irrefl 1)
  · rw [hRs, div_lt_div_iff₀ (by linarith) haz, one_mul]
    have := mul_lt_mul_of_pos_left (one_sub_Pf_lt hu hu1 hanti N hx0 hx1) ha
    linarith
  · rw [div_lt_one haz]
    have := mul_lt_mul_of_pos_left (log_mul_Ef_lt hu hu1 hanti N hx0 hx1) ha
    have e : a * (-Real.log x * Ef u N x) = -Real.log x * (a * Ef u N x) := by ring
    rw [e, hxeq, mul_one] at this
    exact this
  · intro y hy heq
    exact log_unique hu hu1 hanti N hy.1 hy.2 hx0 hx1 ((hfix _ y hy.1).mp heq) hxK
  · intro K hK y hy heq hy1
    rw [hD] at hy1
    have hyx : y = x := by
      have hinj := hy1.trans hxeq.symm
      rcases lt_trichotomy y x with h | h | h
      · have := mul_lt_mul_of_pos_left (Ef_strictMono hu hu1 hanti N hy.1.le h) ha
        exact absurd hinj this.ne
      · exact h
      · have := mul_lt_mul_of_pos_left (Ef_strictMono hu hu1 hanti N hx0.le h) ha
        exact absurd hinj this.ne'
    refine ⟨?_, hyx⟩
    rw [hyx] at heq
    have h1 := (hfix K x hx0).mp heq
    rw [eq_div_iff haz.ne', h1]; ring
  · rw [hI]; exact ⟨hz, by linarith⟩
  · rw [hI]
    have h1 := moment_lt hN hu hu1 hanti hq hPx0 hPx hx1 (show _ = Pf u N x from rfl)
    have h2 : RU (N + 1) φ mT lamL lamG (1 - Pf u N x) < RU (N + 1) φ mT lamL lamG hC := by
      rw [hCeq, hV]
      exact lt_of_lt_of_eq (mul_lt_mul_of_pos_left h1 ha) hxeq
    by_contra hcon
    rcases (not_lt.mp hcon).lt_or_eq with h | h
    · exact absurd (hVanti _ _ hz.le h hCmem.2.le) (not_lt.mpr h2.le)
    · rw [h] at h2; exact absurd h2 (lt_irrefl _)

/-! ### Section 5: infectious periods -/

lemma rpow_pow_aux {x : ℝ} (hx : 0 ≤ x) {a : ℕ} (ha : a ≠ 0) (b : ℕ) :
    (x ^ ((b : ℝ) / a)) ^ a = x ^ b := by
  have ha' : (a : ℝ) ≠ 0 := by exact_mod_cast ha
  rw [← Real.rpow_natCast, ← Real.rpow_mul hx, div_mul_cancel₀ _ ha', Real.rpow_natCast]

lemma laplace_integrable (T : InfectiousPeriod) {θ : ℝ} (hθ : 0 ≤ θ) :
    MeasureTheory.Integrable (fun t : ℝ => Real.exp (-(θ * t))) T.law := by
  have := T.isProb
  refine MeasureTheory.Integrable.of_bound (by fun_prop) 1 ?_
  filter_upwards [T.nonneg] with t ht
  rw [Real.norm_eq_abs, abs_of_pos (Real.exp_pos _), Real.exp_le_one_iff]
  have := mul_nonneg hθ ht
  linarith

lemma laplace_zero (T : InfectiousPeriod) : laplace T 0 = 1 := by
  have := T.isProb
  simp [laplace]

lemma laplace_pos (T : InfectiousPeriod) {θ : ℝ} (hθ : 0 ≤ θ) : 0 < laplace T θ := by
  have := T.isProb
  exact MeasureTheory.integral_exp_pos (laplace_integrable T hθ)

lemma laplace_anti (T : InfectiousPeriod) {θ η : ℝ} (hθ : 0 ≤ θ) (h : θ ≤ η) :
    laplace T η ≤ laplace T θ := by
  refine MeasureTheory.integral_mono_ae (laplace_integrable T (hθ.trans h))
    (laplace_integrable T hθ) ?_
  filter_upwards [T.nonneg] with t ht
  have := mul_le_mul_of_nonneg_right h ht
  exact Real.exp_le_exp.mpr (by linarith)

lemma laplace_lt_one (T : InfectiousPeriod) {θ : ℝ} (hθ : 0 < θ) : laplace T θ < 1 := by
  have := T.isProb
  have hle : laplace T θ ≤ 1 := by
    rw [← laplace_zero T]; exact laplace_anti T le_rfl hθ.le
  refine lt_of_le_of_ne hle fun heq => ?_
  have hint := laplace_integrable T hθ.le
  have h1 : ∫ t, (1 - Real.exp (-(θ * t))) ∂T.law = 0 := by
    rw [MeasureTheory.integral_sub (MeasureTheory.integrable_const 1) hint]
    simp only [laplace] at heq
    rw [heq]; simp
  have hnn : 0 ≤ᵐ[T.law] fun t => 1 - Real.exp (-(θ * t)) := by
    filter_upwards [T.nonneg] with t ht
    have := mul_nonneg hθ.le ht
    have h2 : Real.exp (-(θ * t)) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
    simpa using h2
  have h2 := (MeasureTheory.integral_eq_zero_iff_of_nonneg_ae hnn
    ((MeasureTheory.integrable_const 1).sub hint)).mp h1
  have h3 : (fun t : ℝ => t) =ᵐ[T.law] 0 := by
    filter_upwards [h2] with t ht
    have h4 : Real.exp (-(θ * t)) = 1 := by
      have : 1 - Real.exp (-(θ * t)) = 0 := ht
      linarith
    have h5 : θ * t = 0 := by
      have := (Real.exp_eq_one_iff _).mp h4
      linarith
    exact (mul_eq_zero.mp h5).resolve_left hθ.ne'
  have h4 := MeasureTheory.integral_congr_ae h3
  have h5 := T.mean_pos
  rw [h4] at h5
  simp at h5

/-- Lyapunov's inequality for the transform values. -/
lemma laplace_lyapunov (T : InfectiousPeriod) {lamL : ℝ} (hl : 0 < lamL) {a b : ℕ} (ha : a ≠ 0)
    (hab : a ≤ b) :
    laplace T ((a : ℝ) * lamL) ^ b ≤ laplace T ((b : ℝ) * lamL) ^ a := by
  have := T.isProb
  have ha0 : (0 : ℝ) < a := by exact_mod_cast Nat.pos_of_ne_zero ha
  have hp : (1 : ℝ) ≤ (b : ℝ) / a := by
    rw [one_le_div ha0]; exact_mod_cast hab
  have ha1 : 0 ≤ (a : ℝ) * lamL := by positivity
  have hb1 : 0 ≤ (b : ℝ) * lamL := by positivity
  have e : ∀ t : ℝ, Real.exp (-((a : ℝ) * lamL * t)) ^ ((b : ℝ) / a) =
      Real.exp (-((b : ℝ) * lamL * t)) := by
    intro t
    rw [← Real.exp_mul]
    congr 1
    field_simp
  have hJ := (convexOn_rpow hp).map_integral_le (μ := T.law)
    (f := fun t => Real.exp (-((a : ℝ) * lamL * t)))
    (Real.continuous_rpow_const (by positivity)).continuousOn isClosed_Ici
    (Filter.Eventually.of_forall fun t => (Real.exp_pos _).le)
    (laplace_integrable T ha1)
    (by simpa only [Function.comp_def, e] using laplace_integrable T hb1)
  simp only [e] at hJ
  have hJ' : laplace T ((a : ℝ) * lamL) ^ ((b : ℝ) / a) ≤ laplace T ((b : ℝ) * lamL) := hJ
  have h0 := (laplace_pos T ha1).le
  calc laplace T ((a : ℝ) * lamL) ^ b = (laplace T ((a : ℝ) * lamL) ^ ((b : ℝ) / a)) ^ a :=
        (rpow_pow_aux h0 ha b).symm
    _ ≤ _ := pow_le_pow_left₀ (Real.rpow_nonneg h0 _) hJ' a

lemma holds_general (n : ℕ) (hn : 2 ≤ n) (T : InfectiousPeriod) (lamL lamG : ℝ) (hl : 0 < lamL)
    (hg : 0 < lamG) (hR : 1 < Rstar n (laplace T) (mean T) lamL lamG) :
    HerdImmunityHolds n (laplace T) (mean T) lamL lamG := by
  refine core _ _ _ _ n hn (laplace_zero T) (fun j => laplace_pos T (by positivity))
    (laplace_lt_one T (by simpa using hl)) ?_ ?_ (mul_pos hg T.mean_pos) hR
  · intro i j hij
    refine laplace_anti T (by positivity) (mul_le_mul_of_nonneg_right ?_ hl.le)
    exact_mod_cast Nat.succ_le_succ hij
  · intro i j hij
    exact laplace_lyapunov T hl (Nat.succ_ne_zero i) (Nat.succ_le_succ hij)

lemma holds_exp_one (n : ℕ) (hn : 2 ≤ n) (lamL lamG : ℝ) (hl : 0 < lamL) (hg : 0 < lamG)
    (hR : 1 < Rstar n (fun θ => (1 + θ)⁻¹) 1 lamL lamG) :
    HerdImmunityHolds n (fun θ => (1 + θ)⁻¹) 1 lamL lamG := by
  have hpos : ∀ j : ℕ, 0 < 1 + (((j + 1 : ℕ) : ℝ)) * lamL := fun j => by positivity
  refine core _ _ _ _ n hn (by simp) (fun j => inv_pos.mpr (hpos j)) ?_ ?_ ?_
    (by simpa using hg) hR
  · exact inv_lt_one_of_one_lt₀ (by simpa using hl)
  · intro i j hij
    refine inv_anti₀ (hpos i) ?_
    have : ((i + 1 : ℕ) : ℝ) ≤ ((j + 1 : ℕ) : ℝ) := by exact_mod_cast Nat.succ_le_succ hij
    have := mul_le_mul_of_nonneg_right this hl.le
    linarith
  · intro i j hij
    simp only [U, inv_pow]
    refine inv_anti₀ (pow_pos (hpos j) _) ?_
    have hi0 : (0 : ℝ) < ((i + 1 : ℕ) : ℝ) := by positivity
    have hp : (1 : ℝ) ≤ ((j + 1 : ℕ) : ℝ) / ((i + 1 : ℕ) : ℝ) := by
      rw [one_le_div hi0]; exact_mod_cast Nat.succ_le_succ hij
    have hB := one_add_mul_self_le_rpow_one_add
      (show (-1 : ℝ) ≤ ((i + 1 : ℕ) : ℝ) * lamL by have := hpos i; linarith) hp
    have e : ((j + 1 : ℕ) : ℝ) / ((i + 1 : ℕ) : ℝ) * (((i + 1 : ℕ) : ℝ) * lamL) =
        ((j + 1 : ℕ) : ℝ) * lamL := by
      rw [← mul_assoc, div_mul_cancel₀ _ hi0.ne']
    rw [e] at hB
    rw [← rpow_pow_aux (hpos i).le (Nat.succ_ne_zero i) (j + 1)]
    exact pow_le_pow_left₀ (hpos j).le hB _

lemma holds_const_one (n : ℕ) (hn : 2 ≤ n) (lamL lamG : ℝ) (hl : 0 < lamL) (hg : 0 < lamG)
    (hR : 1 < Rstar n (fun θ => Real.exp (-θ)) 1 lamL lamG) :
    HerdImmunityHolds n (fun θ => Real.exp (-θ)) 1 lamL lamG := by
  refine core _ _ _ _ n hn (by simp) (fun j => Real.exp_pos _) ?_ ?_ ?_ (by simpa using hg) hR
  · exact Real.exp_lt_one_iff.mpr (by simpa using hl)
  · intro i j hij
    have : ((i + 1 : ℕ) : ℝ) ≤ ((j + 1 : ℕ) : ℝ) := by exact_mod_cast Nat.succ_le_succ hij
    have := mul_le_mul_of_nonneg_right this hl.le
    exact Real.exp_le_exp.mpr (by linarith)
  · intro i j _
    simp only [U]
    rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
    exact le_of_eq (by congr 1; ring)

/-! ### Section 6: the explicit transforms match Exp(1) and constant 1 on θ ≥ 0

These two facts are not used in the proof. They confirm that on the model domain
θ ≥ 0, the second and third conjuncts of the statement describe the infectious
periods Exp(1) and T_I ≡ 1 with unit mean. -/

/-- The constant infectious period `T_I = 1`. -/
noncomputable def constOne : InfectiousPeriod where
  law := MeasureTheory.Measure.dirac 1
  isProb := inferInstance
  nonneg := by simp [MeasureTheory.ae_dirac_eq]
  integrable_id := MeasureTheory.integrable_dirac (by simp)
  mean_pos := by simp

lemma constOne_mean : mean constOne = 1 := by simp [mean, constOne]

lemma constOne_laplace (θ : ℝ) : laplace constOne θ = Real.exp (-θ) := by
  simp [laplace, constOne]

open MeasureTheory ProbabilityTheory in
lemma expOne_density (g : ℝ → ℝ) :
    (fun t => (exponentialPDF 1 t).toReal • g t) =
      (Set.Ici (0 : ℝ)).indicator (fun t => Real.exp (-t) * g t) := by
  funext t
  by_cases ht : 0 ≤ t
  · rw [Set.indicator_of_mem (Set.mem_Ici.mpr ht), exponentialPDF_of_nonneg ht,
      ENNReal.toReal_ofReal (by positivity)]
    simp
  · rw [Set.indicator_of_notMem (by simpa using ht), exponentialPDF_of_neg (not_le.mp ht)]
    simp

open MeasureTheory ProbabilityTheory in
lemma expOne_integral (g : ℝ → ℝ) :
    ∫ t, g t ∂(expMeasure 1) = ∫ t in Set.Ioi (0 : ℝ), Real.exp (-t) * g t := by
  have hm : Measurable (exponentialPDF 1) := (measurable_exponentialPDFReal 1).ennreal_ofReal
  have h : expMeasure 1 = volume.withDensity (exponentialPDF 1) := rfl
  rw [h, integral_withDensity_eq_integral_toReal_smul hm
    (Filter.Eventually.of_forall fun t => ENNReal.ofReal_lt_top), expOne_density,
    integral_indicator measurableSet_Ici, integral_Ici_eq_integral_Ioi]

lemma expOne_mean_aux :
    ∫ t, t ∂(ProbabilityTheory.expMeasure 1) = 1 := by
  rw [expOne_integral]
  have h := Real.Gamma_eq_integral (show (0 : ℝ) < 2 by norm_num)
  rw [Real.Gamma_two] at h
  rw [h]
  refine MeasureTheory.setIntegral_congr_fun measurableSet_Ioi fun t _ => ?_
  norm_num

/-- The exponential infectious period with rate 1. -/
noncomputable def expOne : InfectiousPeriod where
  law := ProbabilityTheory.expMeasure 1
  isProb := ProbabilityTheory.isProbabilityMeasure_expMeasure one_pos
  nonneg := by
    have hm : Measurable (ProbabilityTheory.exponentialPDF 1) :=
      (ProbabilityTheory.measurable_exponentialPDFReal 1).ennreal_ofReal
    refine (MeasureTheory.ae_withDensity_iff hm).mpr (Filter.Eventually.of_forall fun t ht => ?_)
    by_contra hcon
    exact ht (ProbabilityTheory.exponentialPDF_of_neg (not_le.mp hcon))
  integrable_id := by
    by_contra hcon
    have h := expOne_mean_aux
    rw [MeasureTheory.integral_undef hcon] at h
    exact zero_ne_one h
  mean_pos := by rw [expOne_mean_aux]; exact one_pos

lemma expOne_mean : mean expOne = 1 := expOne_mean_aux

lemma expOne_laplace {θ : ℝ} (hθ : 0 ≤ θ) : laplace expOne θ = (1 + θ)⁻¹ := by
  have h1 : laplace expOne θ = ∫ t in Set.Ioi (0 : ℝ), Real.exp (-t) * Real.exp (-(θ * t)) :=
    expOne_integral _
  have h2 := integral_exp_mul_Ioi (show -(1 + θ) < 0 by linarith) 0
  rw [h1]
  have h3 : ∀ t : ℝ, Real.exp (-t) * Real.exp (-(θ * t)) = Real.exp (-(1 + θ) * t) := by
    intro t
    rw [← Real.exp_add]; congr 1; ring
  simp only [h3]
  rw [h2, mul_zero, Real.exp_zero, neg_div_neg_eq, one_div]

end HouseholdHerdProof

/-- Conjecture 4.12 of Ball, Critcher, Neal and Sirl (2023), for all household sizes `n ≥ 2`
and all infectious periods. -/
theorem Bio.household_herd_immunity_hd_exceeds_hc.proof :
    (∀ n : ℕ, 2 ≤ n → ∀ (T : Bio.household_herd_immunity_hd_exceeds_hc.InfectiousPeriod)
      (lamL lamG : ℝ), 0 < lamL → 0 < lamG →
      1 < Bio.household_herd_immunity_hd_exceeds_hc.Rstar n
        (Bio.household_herd_immunity_hd_exceeds_hc.laplace T)
        (Bio.household_herd_immunity_hd_exceeds_hc.mean T) lamL lamG →
      Bio.household_herd_immunity_hd_exceeds_hc.HerdImmunityHolds n
        (Bio.household_herd_immunity_hd_exceeds_hc.laplace T)
        (Bio.household_herd_immunity_hd_exceeds_hc.mean T) lamL lamG) ∧
    (∀ n : ℕ, 2 ≤ n → ∀ lamL lamG : ℝ, 0 < lamL → 0 < lamG →
      1 < Bio.household_herd_immunity_hd_exceeds_hc.Rstar n (fun θ => (1 + θ)⁻¹) 1 lamL lamG →
      Bio.household_herd_immunity_hd_exceeds_hc.HerdImmunityHolds n (fun θ => (1 + θ)⁻¹) 1
        lamL lamG) ∧
    (∀ n : ℕ, 2 ≤ n → ∀ lamL lamG : ℝ, 0 < lamL → 0 < lamG →
      1 < Bio.household_herd_immunity_hd_exceeds_hc.Rstar n (fun θ => Real.exp (-θ)) 1 lamL lamG →
      Bio.household_herd_immunity_hd_exceeds_hc.HerdImmunityHolds n (fun θ => Real.exp (-θ)) 1
        lamL lamG) :=
  ⟨HouseholdHerdProof.holds_general, HouseholdHerdProof.holds_exp_one,
    HouseholdHerdProof.holds_const_one⟩

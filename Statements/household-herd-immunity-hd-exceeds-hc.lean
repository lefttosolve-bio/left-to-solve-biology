import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Nat.Choose.Basic

/-!
Formal statement of the biology problem household-herd-immunity-hd-exceeds-hc
(first target: household size n = 4 with infectious period T_I ~ Exp(1)):
Disease-induced herd immunity exceeds vaccine-induced herd immunity in the
household SIR model (Ball, Critcher, Neal & Sirl 2023, Conjecture 4.12).
https://lefttosolve.com/biology/p/household-herd-immunity-hd-exceeds-hc

For T_I ~ Exp(1), the Laplace transform is φ(θ) = 1 / (1 + θ) and E[T_I] = 1.
For household size m ∈ {1, 2, 3, 4} and local per-pair infection rate λ_L > 0:
- The Ball (1986) Gontcharoff-type coefficients β_1, β_2, β_3 satisfy
    ∑_{i=1}^k C(k, i) β_i φ(i λ_L)^{k - i} = k.
- The expected within-household final size starting from one infective is
    μ_m(λ_L) = m - ∑_{k=1}^{m-1} C(m - 1, k) β_k φ(k λ_L)^{m - k}.
- The household reproduction number is R_* = μ_4(λ_L) λ_G.
- The post-vaccination threshold at uniform random coverage c ∈ (0, 1) is
    R_vac(c) = ∑_{v=0}^4 C(4, v) c^v (1 - c)^{4 - v} ((4 - v) / 4) μ_{4 - v}(λ_L) λ_G.
- In a first epidemic with global escape probability q ∈ (0, 1) (corresponding to global
  rate scaled by κ̂ > 0 via q = exp(-κ̂ λ_G h̃_D)), the post-epidemic household
  susceptibility probabilities P_s(λ_L, q) (s = 1, 2, 3, 4) satisfy Ball's triangular
  system ∑_{s=k}^4 C(s, k) P_s / φ(k λ_L)^{4 - s} = C(4, k) q^k (k = 1..4).
- The fraction immune is z_DI(λ_L, q) = 1 - (1/4) ∑_{s=1}^4 s P_s(λ_L, q), and the
  post-epidemic threshold is R_DI(λ_L, λ_G, q) = λ_G (1/4) ∑_{s=1}^4 s P_s(λ_L, q) μ_s(λ_L).

The theorem proves that for all λ_L, λ_G > 0 with R_* > 1, there are unique roots
h_C ∈ (0, 1) of R_vac = 1 and q ∈ (0, 1) of R_DI = 1 (realised by some κ̂ > 0 with
q = exp(-κ̂ λ_G z_DI)), and h̃_D = z_DI(λ_L, q) > h_C.
-/

namespace Bio.household_herd_immunity_hd_exceeds_hc

/-- Laplace transform φ(θ) = E[exp(-θ T_I)] = 1 / (1 + θ) for T_I ~ Exp(1). -/
noncomputable def phi (θ : ℝ) : ℝ := 1 / (1 + θ)

/-- Ball's β_1(λ_L) = 1. -/
noncomputable def beta1 (_lamL : ℝ) : ℝ := 1

/-- Ball's β_2(λ_L) solving 2 β_1 φ(λ_L) + β_2 = 2. -/
noncomputable def beta2 (lamL : ℝ) : ℝ :=
  2 - 2 * beta1 lamL * phi lamL

/-- Ball's β_3(λ_L) solving 3 β_1 φ(λ_L)^2 + 3 β_2 φ(2 λ_L) + β_3 = 3. -/
noncomputable def beta3 (lamL : ℝ) : ℝ :=
  3 - 3 * beta1 lamL * (phi lamL) ^ 2 - 3 * beta2 lamL * phi (2 * lamL)

/-- Expected within-household final size μ_m(λ_L) for m = 1, 2, 3, 4 (and 0 for m = 0). -/
noncomputable def mu : ℕ → ℝ → ℝ
  | 0, _ => 0
  | 1, _ => 1
  | 2, lamL => 2 - beta1 lamL * phi lamL
  | 3, lamL => 3 - 2 * beta1 lamL * (phi lamL) ^ 2 - beta2 lamL * phi (2 * lamL)
  | 4, lamL =>
      4 - 3 * beta1 lamL * (phi lamL) ^ 3 - 3 * beta2 lamL * (phi (2 * lamL)) ^ 2 -
        beta3 lamL * phi (3 * lamL)
  | _ + 5, _ => 0

/-- Household reproduction number R_* = μ_4(λ_L) λ_G (with E[T_I] = 1). -/
noncomputable def Rstar (lamL lamG : ℝ) : ℝ :=
  mu 4 lamL * lamG

/-- Post-vaccination threshold R_vac(λ_L, λ_G, c) under uniform random vaccination coverage c. -/
noncomputable def Rvac (lamL lamG c : ℝ) : ℝ :=
  lamG * (
    (1 - c) ^ 4 * mu 4 lamL +
    3 * c * (1 - c) ^ 3 * mu 3 lamL +
    3 * c ^ 2 * (1 - c) ^ 2 * mu 2 lamL +
    c ^ 3 * (1 - c) * mu 1 lamL)

/-- Post-epidemic household susceptibility probabilities P_4, P_3, P_2, P_1 from Ball's
triangular linear system ∑_{s=k}^4 C(s, k) P_s / φ(k λ_L)^{4 - s} = C(4, k) q^k. -/
noncomputable def P4 (_lamL q : ℝ) : ℝ := q ^ 4

noncomputable def P3 (lamL q : ℝ) : ℝ :=
  (4 * q ^ 3 - 4 * P4 lamL q) * phi (3 * lamL)

noncomputable def P2 (lamL q : ℝ) : ℝ :=
  (6 * q ^ 2 - 3 * P3 lamL q / phi (2 * lamL) - 6 * P4 lamL q) * (phi (2 * lamL)) ^ 2

noncomputable def P1 (lamL q : ℝ) : ℝ :=
  (4 * q - 2 * P2 lamL q / (phi lamL) ^ 2 - 3 * P3 lamL q / phi lamL - 4 * P4 lamL q) *
    (phi lamL) ^ 3

/-- Post-epidemic household reproduction number R_DI(λ_L, λ_G, q). -/
noncomputable def RDI (lamL lamG q : ℝ) : ℝ :=
  lamG * ((1 / 4 : ℝ) * (P1 lamL q * mu 1 lamL + 2 * P2 lamL q * mu 2 lamL +
    3 * P3 lamL q * mu 3 lamL + 4 * P4 lamL q * mu 4 lamL))

/-- Post-epidemic fraction immune h̃_D(λ_L, q) = 1 - (1/4) ∑_{s=1}^4 s P_s(λ_L, q). -/
noncomputable def zDI (lamL q : ℝ) : ℝ :=
  1 - (1 / 4 : ℝ) * (P1 lamL q + 2 * P2 lamL q + 3 * P3 lamL q + 4 * P4 lamL q)

/-- Conjecture 4.12 of Ball, Critcher, Neal & Sirl (2023) for n = 4 and T_I ~ Exp(1):
whenever λ_L, λ_G > 0 and R_* > 1, h_C and q (hence h̃_D) are uniquely defined in (0, 1),
q solves the scaled-epidemic final-size equation q = exp(-κ̂ λ_G h̃_D) for some κ̂ > 0,
and h̃_D > h_C. -/
theorem statement :
    ∀ lamL lamG : ℝ, 0 < lamL → 0 < lamG → 1 < Rstar lamL lamG →
      (∃! hC : ℝ, 0 < hC ∧ hC < 1 ∧ Rvac lamL lamG hC = 1) ∧
      (∃! q : ℝ, 0 < q ∧ q < 1 ∧ RDI lamL lamG q = 1) ∧
      ∀ hC q : ℝ,
        (0 < hC ∧ hC < 1 ∧ Rvac lamL lamG hC = 1) →
        (0 < q ∧ q < 1 ∧ RDI lamL lamG q = 1) →
        (∃ kappa : ℝ, 0 < kappa ∧ q = Real.exp (-kappa * lamG * zDI lamL q)) ∧
        hC < zDI lamL q := by
  sorry

end Bio.household_herd_immunity_hd_exceeds_hc

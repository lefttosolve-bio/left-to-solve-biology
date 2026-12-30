import Mathlib

/-!
Formal statement of the biology problem
household-herd-immunity-hd-exceeds-hc: disease-induced herd immunity
exceeds vaccine-induced herd immunity in the household SIR model.
https://lefttosolve.com/biology/p/household-herd-immunity-hd-exceeds-hc

Source: F. Ball, L. Critcher, P. Neal and D. Sirl, "The impact of
household structure on disease-induced herd immunity", J. Math. Biol.
87 (2023) 83, doi:10.1007/s00285-023-02010-7.  This statement
formalises the first target named in the problem text: common
household size `n = 4` and infectious period `T_I ~ Exp(1)`, so that
`E[T_I] = 1` and the Laplace transform is `phi(theta) = 1 / (1+theta)`.
Conjecture 4.12 of the paper (for general `n`, proved there for
`n <= 3`) is not stated here in that generality.

Definitions from the paper, specialised to `n = 4` and `Exp(1)`:
the coefficients `beta k` are defined by the triangular system
`sum_{i=1}^k C(k,i) beta_i phi(i lamL)^(k-i) = k` (equation (2.2));
`mu m` is the mean size of a single-household epidemic in a household
of size `m` started by one infective (equation (2.2) again, with the
convention `mu 0 = 0` used in equation (3.1));
`muTilde m pi` is the corresponding mean when each member avoids
global infection independently with probability `pi` (equation (2.4)
of the paper, obtained there from Addy et al. (1991)).

Packaging decisions, for reviewer scrutiny:

* The vaccine-induced level `h_C` is packaged relationally as
  `IsHC`: a number `c in [0,1]` satisfying `R^U(c) = 1`, where
  `R^U(c)` is the post-vaccination threshold (3.1) of the paper for
  common household size 4.  The paper shows `R^U` is strictly
  decreasing, so this root is unique; uniqueness is not asserted in
  the statement.
* The disease-induced level is the approximation `h~_D` of
  Sec. 3.2.2 of the paper (the problem text quotes Conjecture 4.12
  for this quantity): run a first epidemic with the global rate
  scaled by `kappa`, let `z` be the fraction it infects and
  `pi = exp(-kappa * lamG * z)` the probability of avoiding global
  infection during it (`E[T_I] = 1`), let `P v` be the proportion of
  households of size 4 with `v` members infected in that first
  epidemic (the system (2.5) of the paper), and let `R_DI` be the
  threshold parameter of a second epidemic among the remaining
  susceptibles.  For general `lamL` the paper gives (proof of
  Theorem 4.11, and (B.13))
  `R_DI = lamG * sum_v ((4-v)/4) * P v * mu (4-v)`;
  the simpler factor `(4-v)^2 / 4` in its equation (4.4) is the
  special case `lamL = infinity`, where `mu (4-v) = 4-v`, and is
  not used here.  `kappaHat` is the smallest `kappa` in
  `[(R*)^{-1}, 1]` with `R_DI(kappa) <= 1`, characterised in
  `IsApproxHD` by `R_DI = 1` together with minimality over all
  smaller tuples satisfying the same defining relations; then
  `h~_D = z`.  The trivial branch `pi = 1, z = 0` of the final-size
  equations is excluded by `0 < pi < 1` and `0 < z`.
* Existence and uniqueness of the defining tuples are not asserted:
  the statement quantifies over tuples satisfying the defining
  equations of the paper, as in the final-size packaging used for
  the multitype problem.  The hypotheses `1 < mu 4 * lamG` is
  `R* > 1` for common household size 4.
-/

namespace Bio.household_herd_immunity_hd_exceeds_hc

/-- The Laplace transform `phi(theta) = E[exp(-theta * T_I)]` for
`T_I ~ Exp(1)`.  Only values at `theta = k * lamL` with `lamL > 0`
are used. -/
noncomputable def phiExp (theta : ℝ) : ℝ := 1 / (1 + theta)

/-- The coefficients `beta k`, `k = 1, ..., 4`, of equation (2.2) of
Ball-Critcher-Neal-Sirl (2023): for each `k`,
`sum_{i=1}^k C(k,i) * beta i * phiExp (i * lamL)^(k-i) = k`. -/
def IsBeta (beta : ℕ → ℝ) (lamL : ℝ) : Prop :=
  ∀ k : ℕ, 1 ≤ k → k ≤ 4 →
    (∑ i ∈ Finset.Icc 1 k,
      (Nat.choose k i : ℝ) * beta i * phiExp (i * lamL) ^ (k - i)) = k

/-- `mu m`: the mean size, including the initial infective, of a
single-household epidemic in a household of size `m` with local rate
`lamL` (equation (2.2) of the paper), with `mu 0 = 0`. -/
noncomputable def mu (beta : ℕ → ℝ) (lamL : ℝ) (m : ℕ) : ℝ :=
  if m = 0 then 0
  else (m : ℝ) - ∑ k ∈ Finset.Icc 1 (m - 1),
      (Nat.choose (m - 1) k : ℝ) * beta k * phiExp (k * lamL) ^ (m - k)

/-- `muTilde m pi`: the mean size of a single-household epidemic of
the model `E~_m(lamL, pi)` of the paper, in which each of the `m`
members independently avoids global infection with probability
`pi` (equation (2.4) of the paper). -/
noncomputable def muTilde (beta : ℕ → ℝ) (lamL pi : ℝ) (m : ℕ) : ℝ :=
  (m : ℝ) - ∑ k ∈ Finset.Icc 1 m,
      (Nat.choose m k : ℝ) * phiExp (k * lamL) ^ (m - k) * pi ^ k * beta k

/-- `c` is the vaccine-induced herd immunity level `h_C` for common
household size 4: `c in [0,1]` and `R^U(c) = 1` for the
post-vaccination threshold `R^U` of equation (3.1) of the paper
(with `E[T_I] = 1`). -/
def IsHC (beta : ℕ → ℝ) (lamL lamG c : ℝ) : Prop :=
  0 ≤ c ∧ c ≤ 1 ∧
    (∑ v ∈ Finset.range 5,
      (Nat.choose 4 v : ℝ) * c ^ v * (1 - c) ^ (4 - v) *
        (((4 - v : ℕ) : ℝ) / 4) * mu beta lamL (4 - v) * lamG) = 1

/-- `P v` is the final-size distribution of a first epidemic in
households of size 4: `P v` is the proportion of households with
`v` members infected, characterised by the system (2.5) of the
paper with `n = 4`. -/
def IsFinalDist (lamL pi : ℝ) (P : ℕ → ℝ) : Prop :=
  (∀ v : ℕ, v ≤ 4 → 0 ≤ P v) ∧
    ∀ v : ℕ, v ≤ 4 →
      (∑ i ∈ Finset.range (v + 1),
        (Nat.choose (4 - i) (v - i) : ℝ) * P i /
          (phiExp ((4 - v : ℕ) * lamL) ^ i * pi ^ (4 - v))) =
        (Nat.choose 4 v : ℝ)

/-- The threshold parameter `R_DI` of a second epidemic after a
first epidemic with final-size distribution `P`, for common
household size 4 and general `lamL`: the formula used in the proof
of Theorem 4.11 of the paper (see also its equation (B.13)). -/
noncomputable def rDI (beta : ℕ → ℝ) (lamL lamG : ℝ) (P : ℕ → ℝ) : ℝ :=
  lamG * ∑ v ∈ Finset.range 5,
      (((4 - v : ℕ) : ℝ) / 4) * P v * mu beta lamL (4 - v)

/-- `(kappa, pi, z, P)` is the defining tuple for the approximate
disease-induced herd immunity level `h~_D = z` of Sec. 3.2.2 of the
paper: a first epidemic with global rate scaled by `kappa` infects
a fraction `z` of the population, a given individual avoids global
infection during it with probability `pi`, its household final-size
distribution is `P`, the second-epidemic threshold is critical
(`rDI = 1`), `kappa` lies in `[(R*)^{-1}, 1]` and is the smallest
such scaling with threshold at most 1 (minimality over all smaller
tuples satisfying the same defining relations). -/
def IsApproxHD (beta : ℕ → ℝ) (lamL lamG kappa pi z : ℝ) (P : ℕ → ℝ) :
    Prop :=
  0 < kappa ∧ kappa ≤ 1 ∧ 0 < pi ∧ pi < 1 ∧ 0 < z ∧ z < 1 ∧
    1 ≤ kappa * (mu beta lamL 4 * lamG) ∧
    pi = Real.exp (-(kappa * lamG * z)) ∧
    z = muTilde beta lamL pi 4 / 4 ∧
    IsFinalDist lamL pi P ∧
    rDI beta lamL lamG P = 1 ∧
    ∀ kappa' pi' z' (P' : ℕ → ℝ),
      0 < kappa' → kappa' < kappa → 0 < pi' → pi' < 1 → 0 < z' → z' < 1 →
        1 ≤ kappa' * (mu beta lamL 4 * lamG) →
        pi' = Real.exp (-(kappa' * lamG * z')) →
        z' = muTilde beta lamL pi' 4 / 4 →
        IsFinalDist lamL pi' P' → 1 < rDI beta lamL lamG P'

theorem statement :
    ∀ (lamL lamG : ℝ), 0 < lamL → 0 < lamG →
      ∀ (beta : ℕ → ℝ), IsBeta beta lamL →
        1 < mu beta lamL 4 * lamG →
        ∀ (c kappa pi z : ℝ) (P : ℕ → ℝ),
          IsHC beta lamL lamG c →
          IsApproxHD beta lamL lamG kappa pi z P → c < z := by
  sorry

end Bio.household_herd_immunity_hd_exceeds_hc

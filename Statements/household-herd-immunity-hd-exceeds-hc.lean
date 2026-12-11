import Mathlib

/-!
Formal statement of the biology problem household-herd-immunity-hd-exceeds-hc:
disease-induced herd immunity (h̃_D, the final attack rate of an epidemic with
reduced global transmission) exceeds vaccine-induced herd immunity (h_C) in the
household SIR model (Ball, Critcher, Neal and Sirl, J. Math. Biol. 87 (2023) 83,
§3.2.2 and Conjecture 4.12).
https://lefttosolve.com/biology/p/household-herd-immunity-hd-exceeds-hc

Model. All households have the same size n ≥ 2. The infectious period T_I is a
nonnegative random variable with 0 < E[T_I] < ∞ and Laplace transform
φ(θ) = E[exp(-θ T_I)] for θ ≥ 0 (the Lean functions take θ : ℝ, and the model
only evaluates them at θ ≥ 0). The local (within-household, per pair) contact
rate is λL > 0 and the global contact rate is λG > 0. In the code these two
rates are called lamL and lamG, because λ is a reserved symbol.

Encoding used below, for reviewer scrutiny.

* beta φ λL k is the solution β_k of the triangular system
  ∑_{i=1}^{k} C(k,i) β_i φ(i λL)^(k-i) = k  (k ≥ 1), solved for the diagonal
  term i = k, whose coefficient is 1. The value beta φ λL 0 = 0 is a
  convention and is never used: every sum over i starts at 1.
* mu φ λL m is the mean final size μ_m(λL) of a single-household epidemic
  in a household of m susceptibles of which one is infected from outside:
  μ_m = m - ∑_{k=1}^{m-1} C(m-1,k) β_k φ(k λL)^(m-k), for m ≥ 1. The value
  mu φ λL 0 = 0 is a convention: it is always multiplied by the number 0 of
  remaining susceptibles.
* finalSizeProb φ λL π n v is the probability P_v that exactly v members of a
  household of size n are ultimately infected, when each member independently
  avoids infection from outside the household with probability π. For π > 0 and
  positive transform values φ((n-v) λL) > 0, it satisfies Ball's triangular
  system
  ∑_{j=0}^{v} C(n-j,v-j) P_j / (φ((n-v) λL)^j π^(n-v)) = C(n,v)  (0 ≤ v ≤ n).
  Multiplying through by φ((n-v) λL)^v π^(n-v) and solving for P_v yields a
  division-free recurrence that also covers π = 0.
* Rstar n φ mT λL λG = μ_n λG E[T_I] is the threshold parameter R_*, where
  mT stands for E[T_I].
* RU n φ mT λL λG c is the post-vaccination threshold parameter when a
  fraction c of the population, chosen uniformly at random and independently
  of households, receives a perfect vaccine:
  ∑_{v=0}^{n} C(n,v) c^v (1-c)^(n-v) ((n-v)/n) μ_{n-v} λG E[T_I].
* infectedFrac n φ λL π is the expected fraction ∑_v (v/n) P_v of a household
  that is infected by the first epidemic.
* RDI n φ mT λL λG π is the threshold parameter for a second epidemic at the
  full global rate λG, among the individuals left susceptible by the first
  epidemic: ∑_{v=0}^{n} P_v ((n-v)/n) μ_{n-v} λG E[T_I].

In all these formulas every natural-number subtraction n - v, v - j, k + 1 - i,
m - 1, m - k is taken with the subtrahend at most the minuend, so truncated
subtraction never intervenes (for finalSizeProb this concerns v ≤ n, the only
values used).

HerdImmunityHolds n φ mT λL λG spells out the conjecture without choosing
roots silently.

* hC is the critical vaccination coverage: a root in (0,1) of RU = 1, and the
  only root there.
* The first epidemic is run with the global rate κ λG. A major outbreak with
  escape probability π ∈ (0,1) satisfies the final-size equation
  π = exp(-κ λG E[T_I] z), with z = infectedFrac n φ λL π the fraction
  infected. The pair (κHat, πHat) has 1/R_* < κHat < 1, solves this equation
  and gives RDI = 1. For κ = κHat the equation has no other root in (0,1), and
  (κHat, πHat) is the only pair in (0,1) × (0,1) that satisfies both the
  final-size equation and RDI = 1.
* The disease-induced herd-immunity level h̃_D (the final attack rate of the
  first epidemic with global rate κHat λG, as distinguished in §3.2.2 from the
  unrestricted-trajectory level h_D) is infectedFrac n φ λL πHat. It lies in
  (0,1), and the conjecture is hC < h̃_D = infectedFrac n φ λL πHat.

The theorem has three conjuncts. The first is the conjecture for every common
household size n ≥ 2 and every infectious period T with 0 < E[T] < ∞, under
the paper's hypothesis R_* > 1. This contains the open range n ≥ 4. The second
and third are the explicit cases named in the problem text, with the Laplace
transform on θ ≥ 0 written out: T_I ~ Exp(1), with φ(θ) = 1/(1+θ) (θ ≥ 0) and
E[T_I] = 1, and T_I ≡ 1, with φ(θ) = exp(-θ) (θ ≥ 0) and E[T_I] = 1.
-/

namespace Bio.household_herd_immunity_hd_exceeds_hc

/-- The solution β_k of ∑_{i=1}^{k} C(k,i) β_i φ(i λL)^(k-i) = k for k ≥ 1. -/
noncomputable def beta (φ : ℝ → ℝ) (lamL : ℝ) : ℕ → ℝ
  | 0 => 0
  | k + 1 =>
      ((k + 1 : ℕ) : ℝ) - ∑ i ∈ (Finset.Ico 1 (k + 1)).attach,
        (Nat.choose (k + 1) i.1 : ℝ) * beta φ lamL i.1 *
          φ ((i.1 : ℝ) * lamL) ^ (k + 1 - i.1)
  termination_by k => k
  decreasing_by exact (Finset.mem_Ico.mp i.2).2

/-- Mean size μ_m of a local epidemic started by one infection in a household
with m susceptible members. -/
noncomputable def mu (φ : ℝ → ℝ) (lamL : ℝ) (m : ℕ) : ℝ :=
  if m = 0 then 0
  else (m : ℝ) - ∑ k ∈ Finset.Ico 1 m,
    (Nat.choose (m - 1) k : ℝ) * beta φ lamL k * φ ((k : ℝ) * lamL) ^ (m - k)

/-- Probability that exactly v members of a household of size n are infected,
when each member independently avoids infection from outside with probability π. -/
noncomputable def finalSizeProb (φ : ℝ → ℝ) (lamL π : ℝ) (n : ℕ) : ℕ → ℝ
  | v =>
      (Nat.choose n v : ℝ) * π ^ (n - v) * φ (((n - v : ℕ) : ℝ) * lamL) ^ v -
        ∑ j ∈ (Finset.range v).attach,
          (Nat.choose (n - j.1) (v - j.1) : ℝ) * finalSizeProb φ lamL π n j.1 *
            φ (((n - v : ℕ) : ℝ) * lamL) ^ (v - j.1)
  termination_by v => v
  decreasing_by exact Finset.mem_range.mp j.2

/-- The threshold parameter R_* = μ_n λG E[T_I]. -/
noncomputable def Rstar (n : ℕ) (φ : ℝ → ℝ) (mT lamL lamG : ℝ) : ℝ :=
  mu φ lamL n * lamG * mT

/-- Threshold parameter after vaccinating a uniformly chosen fraction c. -/
noncomputable def RU (n : ℕ) (φ : ℝ → ℝ) (mT lamL lamG c : ℝ) : ℝ :=
  ∑ v ∈ Finset.range (n + 1),
    (Nat.choose n v : ℝ) * c ^ v * (1 - c) ^ (n - v) *
      (((n - v : ℕ) : ℝ) / (n : ℝ)) * mu φ lamL (n - v) * lamG * mT

/-- Expected fraction of a household infected by the first epidemic. -/
noncomputable def infectedFrac (n : ℕ) (φ : ℝ → ℝ) (lamL π : ℝ) : ℝ :=
  (∑ v ∈ Finset.range (n + 1), (v : ℝ) * finalSizeProb φ lamL π n v) / (n : ℝ)

/-- Threshold parameter for a second epidemic after the first one. -/
noncomputable def RDI (n : ℕ) (φ : ℝ → ℝ) (mT lamL lamG π : ℝ) : ℝ :=
  ∑ v ∈ Finset.range (n + 1),
    finalSizeProb φ lamL π n v * (((n - v : ℕ) : ℝ) / (n : ℝ)) *
      mu φ lamL (n - v) * lamG * mT

/-- The law of a nonnegative infectious period with positive finite mean. -/
structure InfectiousPeriod where
  /-- the distribution of T_I on the real line -/
  law : MeasureTheory.Measure ℝ
  isProb : MeasureTheory.IsProbabilityMeasure law
  nonneg : ∀ᵐ t ∂law, (0 : ℝ) ≤ t
  integrable_id : MeasureTheory.Integrable (fun t : ℝ => t) law
  mean_pos : 0 < ∫ t, t ∂law

/-- Laplace transform φ(θ) = E[exp(-θ T_I)] (used by the model on θ ≥ 0). -/
noncomputable def laplace (T : InfectiousPeriod) (θ : ℝ) : ℝ :=
  ∫ t, Real.exp (-(θ * t)) ∂T.law

/-- Mean infectious period E[T_I]. -/
noncomputable def mean (T : InfectiousPeriod) : ℝ :=
  ∫ t, t ∂T.law

/-- The critical vaccination coverage hC and the critical first epidemic
(κHat, πHat) exist and are unique, and the disease-induced herd-immunity level
h̃_D = infectedFrac n φ lamL πHat (the final attack rate of the reduced-global-rate
first epidemic of Ball et al., §3.2.2) is strictly larger than hC. -/
def HerdImmunityHolds (n : ℕ) (φ : ℝ → ℝ) (mT lamL lamG : ℝ) : Prop :=
  ∃ hC κHat πHat : ℝ,
    (hC ∈ Set.Ioo (0 : ℝ) 1 ∧ RU n φ mT lamL lamG hC = 1 ∧
      ∀ c ∈ Set.Ioo (0 : ℝ) 1, RU n φ mT lamL lamG c = 1 → c = hC) ∧
    (κHat ∈ Set.Ioo (1 / Rstar n φ mT lamL lamG) 1 ∧
      πHat ∈ Set.Ioo (0 : ℝ) 1 ∧
      πHat = Real.exp (-(κHat * lamG * mT * infectedFrac n φ lamL πHat)) ∧
      (∀ π ∈ Set.Ioo (0 : ℝ) 1,
        π = Real.exp (-(κHat * lamG * mT * infectedFrac n φ lamL π)) → π = πHat) ∧
      RDI n φ mT lamL lamG πHat = 1 ∧
      ∀ κ ∈ Set.Ioo (0 : ℝ) 1, ∀ π ∈ Set.Ioo (0 : ℝ) 1,
        π = Real.exp (-(κ * lamG * mT * infectedFrac n φ lamL π)) →
        RDI n φ mT lamL lamG π = 1 → κ = κHat ∧ π = πHat) ∧
    infectedFrac n φ lamL πHat ∈ Set.Ioo (0 : ℝ) 1 ∧
    hC < infectedFrac n φ lamL πHat

/-- Conjecture 4.12 of Ball, Critcher, Neal and Sirl (2023) for every household
size n ≥ 2 and every infectious period, and its two explicit special cases
T_I ~ Exp(1) and T_I ≡ 1. -/
theorem statement :
    (∀ n : ℕ, 2 ≤ n → ∀ (T : InfectiousPeriod) (lamL lamG : ℝ),
      0 < lamL → 0 < lamG → 1 < Rstar n (laplace T) (mean T) lamL lamG →
      HerdImmunityHolds n (laplace T) (mean T) lamL lamG) ∧
    (∀ n : ℕ, 2 ≤ n → ∀ lamL lamG : ℝ,
      0 < lamL → 0 < lamG → 1 < Rstar n (fun θ => (1 + θ)⁻¹) 1 lamL lamG →
      HerdImmunityHolds n (fun θ => (1 + θ)⁻¹) 1 lamL lamG) ∧
    (∀ n : ℕ, 2 ≤ n → ∀ lamL lamG : ℝ,
      0 < lamL → 0 < lamG → 1 < Rstar n (fun θ => Real.exp (-θ)) 1 lamL lamG →
      HerdImmunityHolds n (fun θ => Real.exp (-θ)) 1 lamL lamG) := by
  sorry

end Bio.household_herd_immunity_hd_exceeds_hc

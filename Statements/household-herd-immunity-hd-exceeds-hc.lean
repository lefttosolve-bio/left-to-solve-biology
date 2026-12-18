import Mathlib

/-!
Formal statement of `household-herd-immunity-hd-exceeds-hc`:
https://lefttosolve.com/biology/p/household-herd-immunity-hd-exceeds-hc

This is the n ≥ 4 part of Ball, Critcher, Neal and Sirl (2023), Conjecture 4.12.
The infectious-period law is arbitrary, with nonnegative periods and finite mean. The first
outbreak used to define h̃_D scales only the global rate; the residual threshold is evaluated
with the original rates. The n = 4, Exp(1) target is a specialization, not an assumption.
-/

open MeasureTheory
open scoped BigOperators

namespace Bio.household_herd_immunity_hd_exceeds_hc

/-- The mean infectious period E[T_I] for the law ν. -/
noncomputable def meanPeriod (ν : Measure ℝ) : ℝ := ∫ t, t ∂ν

/-- The Laplace transform φ(θ) = E[exp(-θ T_I)]. -/
noncomputable def laplace (ν : Measure ℝ) (θ : ℝ) : ℝ := ∫ t, Real.exp (-θ * t) ∂ν

/-- For j specified targets among k household members, the probability that every member
can reach a target by local infectious contacts, allowing paths of length zero. Conditional on
the infectious periods, each directed pair has a contact with probability 1 - exp(-λL T_source),
independently. For a proposed set of i members who can reach the targets, the remaining k-i
members must make no contact into that set, giving the factor φ(i λL)^(k-i). Summing over
all proper sets and subtracting from one gives the recursion. -/
noncomputable def reachesTargets (φ : ℝ → ℝ) (lamL : ℝ) (j k : ℕ) : ℝ :=
  if k < j then 0 else
    1 - ∑ i : Fin k,
      (Nat.choose (k - j) ((i : ℕ) - j) : ℝ) * reachesTargets φ lamL j (i : ℕ) *
        φ (((i : ℕ) : ℝ) * lamL) ^ (k - (i : ℕ))
termination_by k
decreasing_by exact i.isLt

/-- β_k = k times the probability all k members can reach one specified member. The recursion
above, multiplied by k, gives ∑_{i=1}^k choose(k,i) β_i φ(i λL)^(k-i) = k. -/
noncomputable def beta (φ : ℝ → ℝ) (lamL : ℝ) (k : ℕ) : ℝ :=
  (k : ℝ) * reachesTargets φ lamL 1 k

/-- Mean local outbreak size from one initial infective, including that infective.
The formula gives μ₀ = 0 for the empty-household term. -/
noncomputable def mu (φ : ℝ → ℝ) (lamL : ℝ) (n : ℕ) : ℝ :=
  (n : ℝ) - ∑ k ∈ Finset.Ico 1 n,
    (Nat.choose (n - 1) k : ℝ) * beta φ lamL k * φ ((k : ℝ) * lamL) ^ (n - k)

/-- The household reproduction number in a wholly susceptible population. -/
noncomputable def rStar (φ : ℝ → ℝ) (m lamL lamG : ℝ) (n : ℕ) : ℝ :=
  mu φ lamL n * lamG * m

/-- Household reproduction number after independent perfect vaccination at coverage c. -/
noncomputable def rVaccinated (φ : ℝ → ℝ) (m lamL lamG : ℝ) (n : ℕ) (c : ℝ) : ℝ :=
  ∑ v ∈ Finset.range (n + 1),
    (Nat.choose n v : ℝ) * c ^ v * (1 - c) ^ (n - v) *
      (((n - v : ℕ) : ℝ) / (n : ℝ)) * mu φ lamL (n - v) * lamG * m

/-- The critical vaccination coverage h_C is the root of the vaccination threshold equation. -/
def IsCriticalCoverage (φ : ℝ → ℝ) (m lamL lamG : ℝ) (n : ℕ) (c : ℝ) : Prop :=
  c ∈ Set.Icc (0 : ℝ) 1 ∧ rVaccinated φ m lamL lamG n c = 1

/-- Probability that j specified members all remain susceptible if each member independently
escapes global infectious contacts with probability q. Every member in the set that can reach
at least one of the j specified members must escape global contacts. -/
noncomputable def jointEscape (φ : ℝ → ℝ) (lamL : ℝ) (n j : ℕ) (q : ℝ) : ℝ :=
  ∑ k ∈ Finset.Icc j n,
    (Nat.choose (n - j) (k - j) : ℝ) * reachesTargets φ lamL j k *
      φ ((k : ℝ) * lamL) ^ (n - k) * q ^ k

/-- Probability that exactly s members remain susceptible, by inclusion-exclusion on the
members outside a specified s-element set. -/
noncomputable def residualSizeProb (φ : ℝ → ℝ) (lamL : ℝ) (n s : ℕ) (q : ℝ) : ℝ :=
  (Nat.choose n s : ℝ) *
    ∑ j ∈ Finset.range (n - s + 1),
      (-1 : ℝ) ^ j * (Nat.choose (n - s) j : ℝ) * jointEscape φ lamL n (s + j) q

/-- R_DI for the residual population, with the original rates. A household with s remaining
susceptibles receives a global introduction with weight s/n and has mean local final size μ_s
conditional on that introduction. -/
noncomputable def rDiseaseInduced (φ : ℝ → ℝ) (m lamL lamG : ℝ) (n : ℕ) (q : ℝ) : ℝ :=
  ∑ s ∈ Finset.range (n + 1),
    residualSizeProb φ lamL n s q * ((s : ℝ) / (n : ℝ)) * mu φ lamL s * lamG * m

/-- The disease-induced level h̃_D of Sec. 3.2.2: the positive first-epidemic final fraction
infected at global rate κ λG, where κ is chosen so that R_DI = 1. The global escape probability
in that first epidemic is exp(-κ λG E[T_I] h). -/
def IsDiseaseInducedLevel (φ : ℝ → ℝ) (m lamL lamG : ℝ) (n : ℕ) (h : ℝ) : Prop :=
  h ∈ Set.Ioo (0 : ℝ) 1 ∧
    ∃ κ ∈ Set.Ioo (0 : ℝ) 1,
      let q := Real.exp (-(κ * lamG * m * h))
      h = 1 - jointEscape φ lamL n 1 q ∧ rDiseaseInduced φ m lamL lamG n q = 1

/-- For every n ≥ 4 and positive rates with R_* > 1, the disease-induced level is strictly
larger than the critical coverage under uniform independent vaccination. -/
theorem statement :
    ∀ (n : ℕ) (ν : Measure ℝ) [IsProbabilityMeasure ν],
      4 ≤ n → (∀ᵐ t ∂ν, 0 ≤ t) → Integrable (fun t : ℝ => t) ν →
      ∀ (lamL lamG : ℝ), 0 < lamL → 0 < lamG →
        let φ := laplace ν
        let m := meanPeriod ν
        1 < rStar φ m lamL lamG n →
        ∀ c h : ℝ, IsCriticalCoverage φ m lamL lamG n c →
          IsDiseaseInducedLevel φ m lamL lamG n h → c < h := by
  sorry

end Bio.household_herd_immunity_hd_exceeds_hc

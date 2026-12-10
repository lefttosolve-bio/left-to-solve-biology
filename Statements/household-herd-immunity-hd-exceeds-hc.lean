import Mathlib

/-!
# Disease-induced vs vaccine-induced herd immunity in the household SIR model

Common household size `n`, local per-pair infection rate `lamL`, global rate
`lamG`, infectious period with Laplace transform `φ`. Following Ball-Critcher-Neal-Sirl
(2023), "The impact of household structure on disease-induced herd immunity",
J. Math. Biol. 87:83:

- `β k` (here `xi`) are defined recursively by
  `∑ i in range k, C(k, i) * β i * φ (i * lamL) ^ (k - i) = k` (with `β 0 = 0`), and
  the mean single-household epidemic size starting from one global infective is
  `μ m = m - ∑ k < m, C(m - 1, k) * β k * φ (k * lamL) ^ (m - k)` (eq. (2.2), `μ 0 = 0`);
  `R* = μ n * lamG * E[T_I]`.
- `P n v` at global-escape probability `π` are the household final-size proportions
  of eq. (2.5): `∑ i ≤ v, C(n - i, v - i) * P n i / (φ ((n - v) * lamL) ^ i * π ^ (n - v)) = C(n, v)`,
  built by recursion on `v`; the mean final size is `μ̃ n π = ∑ v, v * P n v`
  (equal to `n - ∑ k, C(n, k) * φ (k * lamL) ^ (n - k) * π ^ k * β k` by (2.4)'s derivation).
- For a first epidemic at scaled global rate `κ * lamG`, the escape probability is
  `π = exp (-κ * lamG * z)` and the infected fraction `z = μ̃ n π / n` (eq. (2.4));
  `zOf κ` is the largest solution, taken as the supremum of subsolutions.
- The second-epidemic threshold is
  `R_DI κ = ∑ v, P n v (π of κ) * ((n - v) / n) * μ (n - v) * lamG * E[T_I]`
  (cf. (4.4) and the proof of Theorem 4.11; here `E[T_I]` is specialised below).
  `κ̂` is the smallest `κ ∈ [0, 1]` with `R_DI κ ≤ 1` (paper §3.2.2: `κ̂ ∈ [R*⁻¹, 1]`
  solving `R_DI κ̂ = 1`), and `h̃_D = zOf κ̂`.
- `h_C` is the unique root in `[0, 1]` of `R̂_U (c) = 1` (eq. (3.1)), taken as the
  supremum of `{c ∈ [0, 1] | R̂_U c ≥ 1}`.

Conjecture 4.12 of the paper asserts `h̃_D > h_C` for every common household size
`n > 1` whenever `R* > 1`. The statement below is that conjecture for `n ≥ 4` in the
exponential case `T_I ~ Exp(1)` (so `φ θ = 1 / (1 + θ)` and `E[T_I] = 1`), the first
target identified in the problem; the definitions are kept general in `φ`.
-/

namespace Bio
namespace household_herd_immunity_hd_exceeds_hc

/-- The list `[β 1, ..., β k]` clearing the triangular system of Ball (1986),
built iteratively: `xiSeq φ lamL k` has length `k` and its `(i - 1)`-th entry is
`β i`, characterised by `∑ i in range k, C(k, i) * β i * φ (i * lamL) ^ (k - i) = k`. -/
def xiSeq (φ : ℝ → ℝ) (lamL : ℝ) : ℕ → List ℝ
  | 0 => []
  | k + 1 =>
      let prev := xiSeq φ lamL k
      let next := (k + 1 : ℝ) - ∑ i ∈ Finset.range (k + 1),
        (Nat.choose (k + 1) i : ℝ) * (prev.getD (i - 1) 0) * (φ (i * lamL)) ^ (k + 1 - i)
      prev ++ [next]

/-- `β k`, with `β 0 = 0`. -/
noncomputable def xi (φ : ℝ → ℝ) (lamL : ℝ) (k : ℕ) : ℝ :=
  if k = 0 then 0 else (xiSeq φ lamL k).getD (k - 1) 0

/-- `μ m (lamL)`: mean final size of a single-household epidemic in a household of
size `m` starting from one global infective (eq. (2.2)); `μ 0 = 0`. -/
noncomputable def mu (φ : ℝ → ℝ) (lamL : ℝ) (m : ℕ) : ℝ :=
  if m = 0 then 0
  else (m : ℝ) - ∑ k ∈ Finset.range m,
    (Nat.choose (m - 1) k : ℝ) * xi φ lamL k * (φ (k * lamL)) ^ (m - k)

/-- The list `[P n 0, ..., P n (v - 1)]` built by recursion on `v` from the system
(2.5) at global-escape probability `π`. -/
noncomputable def pSeq (φ : ℝ → ℝ) (lamL π : ℝ) (n : ℕ) : ℕ → List ℝ
  | 0 => []
  | v + 1 =>
      let prev := pSeq φ lamL π n v
      let s := ∑ i ∈ Finset.range v,
        (Nat.choose (n - i) (v - i) : ℝ) * (prev.getD i 0) /
          ((φ ((n - v : ℕ) * lamL)) ^ i * π ^ (n - v))
      let pnext := (φ ((n - v : ℕ) * lamL)) ^ v * π ^ (n - v) *
        ((Nat.choose n v : ℝ) - s)
      prev ++ [pnext]

/-- `P n v`: the proportion of households of size `n` with `v` members ultimately
infected in a major outbreak, at global-escape probability `π` (eq. (2.5)). -/
noncomputable def Pf (φ : ℝ → ℝ) (lamL π : ℝ) (n v : ℕ) : ℝ :=
  (pSeq φ lamL π n (v + 1)).getD v 0

/-- `μ̃ n (lamL, π)`: mean final size of a single-household epidemic of size `n`
with `Bin(n, 1 - π)` initial infectives. -/
noncomputable def muTilde (φ : ℝ → ℝ) (lamL π : ℝ) (n : ℕ) : ℝ :=
  ∑ v ∈ Finset.range (n + 1), (v : ℝ) * Pf φ lamL π n v

/-- The infected fraction `z` in a first epidemic at scaled global rate `κ * lamG`:
the largest solution in `[0, 1]` of `z = μ̃ n (exp (-κ * lamG * z)) / n` (eq. (2.4)),
taken as the supremum of subsolutions. -/
noncomputable def zOf (φ : ℝ → ℝ) (lamL lamG : ℝ) (n : ℕ) (κ : ℝ) : ℝ :=
  sSup {z | 0 ≤ z ∧ z ≤ 1 ∧
    z ≤ muTilde φ lamL (Real.exp (-(κ * lamG * z))) n / n}

/-- The global-escape probability `π = exp (-κ * lamG * z)` of the first epidemic. -/
noncomputable def piOf (φ : ℝ → ℝ) (lamL lamG : ℝ) (n : ℕ) (κ : ℝ) : ℝ :=
  Real.exp (-(κ * lamG * zOf φ lamL lamG n κ))

/-- The second-epidemic threshold `R_DI (κ)` after a first epidemic at scaled rate
`κ * lamG` (with `E[T_I]` specialised to the cases in the statement; here the factor
`lamG` already includes it when `E[T_I] = 1`). -/
noncomputable def RDI (φ : ℝ → ℝ) (lamL lamG : ℝ) (n : ℕ) (κ : ℝ) : ℝ :=
  ∑ v ∈ Finset.range (n + 1),
    Pf φ lamL (piOf φ lamL lamG n κ) n v * (((n : ℝ) - v) / n) *
      mu φ lamL (n - v) * lamG

/-- `κ̂`: the smallest `κ ∈ [0, 1]` with `R_DI κ ≤ 1` (paper §3.2.2). -/
noncomputable def kapHat (φ : ℝ → ℝ) (lamL lamG : ℝ) (n : ℕ) : ℝ :=
  sInf {κ | κ ∈ Set.Icc (0 : ℝ) 1 ∧ RDI φ lamL lamG n κ ≤ 1}

/-- The approximate disease-induced herd immunity level `h̃_D = z (κ̂)`. -/
noncomputable def hD (φ : ℝ → ℝ) (lamL lamG : ℝ) (n : ℕ) : ℝ :=
  zOf φ lamL lamG n (kapHat φ lamL lamG n)

/-- The post-vaccination threshold `R̂_U (c)` at vaccination coverage `c` (eq. (3.1),
common household size `n`, `E[T_I]` included in `lamG` as above). -/
noncomputable def RU (φ : ℝ → ℝ) (lamL lamG : ℝ) (n : ℕ) (c : ℝ) : ℝ :=
  ∑ v ∈ Finset.range (n + 1),
    (Nat.choose n v : ℝ) * c ^ v * (1 - c) ^ (n - v) * (((n : ℝ) - v) / n) *
      mu φ lamL (n - v) * lamG

/-- The vaccine-induced herd immunity level `h_C`: the unique root of `R̂_U c = 1`
in `[0, 1]`, taken as the supremum of `{c ∈ [0, 1] | R̂_U c ≥ 1}`. -/
noncomputable def hC (φ : ℝ → ℝ) (lamL lamG : ℝ) (n : ℕ) : ℝ :=
  sSup {c | c ∈ Set.Icc (0 : ℝ) 1 ∧ 1 ≤ RU φ lamL lamG n c}

/-- The threshold parameter `R* = μ n * lamG * E[T_I]` (with `E[T_I] = 1` in the
specialisation below). -/
noncomputable def Rstar (φ : ℝ → ℝ) (lamL lamG : ℝ) (n : ℕ) : ℝ :=
  mu φ lamL n * lamG

theorem statement :
    ∀ (n : ℕ), 4 ≤ n → ∀ lamL lamG : ℝ, 0 < lamL → 0 < lamG →
      1 < Rstar (fun θ => (1 + θ)⁻¹) lamL lamG n →
      (∃ κ ∈ Set.Icc (0 : ℝ) 1,
        RDI (fun θ => (1 + θ)⁻¹) lamL lamG n κ ≤ 1) →
      hC (fun θ => (1 + θ)⁻¹) lamL lamG n <
        hD (fun θ => (1 + θ)⁻¹) lamL lamG n := by
  sorry

end household_herd_immunity_hd_exceeds_hc
end Bio

import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# Luria–Delbrück / Pakes: the discretised Lea–Coulson mutant-number law is DSD for γ > γ₀

Source problem: `luria-delbruck-dsd-threshold` (Left to Solve, biology track), after
C. D. Pakes, "Mutant Number Laws and Infinite Divisibility", Axioms 11(11) (2022) 584.

For `γ > 0` let

    ψ_γ(x) = x · (x^{-γ} - (x + 1)^{-γ})     (x ≥ 1)

and consider the canonical (r-)sequence `r_j = θ · ψ_γ(j + 1)` of the discretised Lea–Coulson
mutant-number law. The law is discrete self-decomposable (hence unimodal) once this sequence
is nonincreasing. Pakes proved this for `γ ≥ γ*`, where `γ* ≈ 0.3663732586` is the value with
`ψ'_γ(1) = 0`. The stated open problem asks to push the range down to `γ > γ₀`, where
`γ₀ ≈ 0.2837755261699678` is the unique positive root of `ψ_γ(1) = ψ_γ(2)`, i.e. of
`1 - 3·2^{-γ} + 2·3^{-γ} = 0`, and to determine the full sequence of critical values
`γ_i ↓ 0` with `ψ_{γ_i}(i+1) = ψ_{γ_i}(i+2)`.

This file states the warm-up of that problem ("Pakes' conjecture"): for every `γ > γ₀` the
sequence `n ↦ ψ_γ(n)` is nonincreasing on the integers `n ≥ 1`.

Because `γ₀` has no closed form, the conjecture is stated with its defining inequality made
explicit instead of with a named constant: the function
`γ ↦ ψ_γ(1) - ψ_γ(2) = 1 - 3·2^{-γ} + 2·3^{-γ}` is `0` at `γ = 0`, dips below 0, and crosses
zero exactly at `γ₀`, so `ψ_γ(1) ≥ ψ_γ(2)` is the condition `γ ≥ γ₀`. Stating the hypothesis
this way keeps the statement self-contained (no unproved existence/uniqueness of `γ₀` is
smuggled into the statement) while preserving the exact content of the conjecture: for every
`γ` above `γ₀`, `ψ_γ(n+1) ≤ ψ_γ(n)` for every integer `n ≥ 1`.

The conclusion is the direction of the warm-up conjecture that, together with the unimodality
consequence noted in the problem, says the law is DSD for all `K ≥ 2` whenever `γ > γ₀`.
-/

namespace Bio.luria_delbruck_dsd_threshold

/-- Pakes' elementary function `ψ_γ(x) = x * (x^{-γ} - (x + 1)^{-γ})`. -/
noncomputable def psi (γ : ℝ) (x : ℝ) : ℝ := x * (x ^ (-γ) - (x + 1) ^ (-γ))

/--
Pakes' conjecture (the warm-up to the main question of `luria-delbruck-dsd-threshold`).

For every `γ > 0` with `ψ_γ(1) ≥ ψ_γ(2)` — equivalently `γ ≥ γ₀ ≈ 0.2837755261699678`,
where `γ₀` is the unique positive root of `ψ_γ(1) = ψ_γ(2)` — the sequence `n ↦ ψ_γ(n)`
is nonincreasing on the integers `n ≥ 1`:

    ψ_γ(n + 1) ≤ ψ_γ(n)   for all n ≥ 1.

In particular ψ_γ(2) ≤ ψ_γ(1) is the one-variable inequality isolated in the problem as the
first step of the argument; the remaining work is the two-variable inequality `ψ'_γ(x) < 0`
for `x ≥ 2` and `γ ∈ [γ₀, γ*]` together with a tail bound.
-/
theorem statement :
    ∀ γ : ℝ, 0 < γ → psi γ 1 ≥ psi γ 2 →
      ∀ n : ℕ, 1 ≤ n → psi γ ((n : ℝ) + 1) ≤ psi γ (n : ℝ) := by
  sorry

end Bio.luria_delbruck_dsd_threshold

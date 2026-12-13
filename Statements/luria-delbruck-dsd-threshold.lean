import Mathlib

/-!
Formal statement of the biology problem luria-delbruck-dsd-threshold:
Critical values for the mode of the canonical sequence of discretised Lea-Coulson
(Luria-Delbruck) mutant-number laws.
https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold

For γ > 0, let ψ_γ(x) = x * (x^(-γ) - (x + 1)^(-γ)).
Define γ_i (i ≥ 0) by ψ_{γ_i}(i + 1) = ψ_{γ_i}(i + 2).
The theorem states that:
1. For each i ≥ 0, there is a unique positive root γ_i of ψ_γ(i + 1) = ψ_γ(i + 2);
2. The sequence (γ_i)_{i ≥ 0} is strictly decreasing and tends to 0 as i → ∞;
3. For every i ≥ 0 and every γ ∈ (γ_{i+1}, γ_i), the sequence n ↦ ψ_γ(n) (n ≥ 1)
   is strictly increasing up to n = i + 2 and strictly decreasing afterwards
   (hence unimodal with unique maximum at n = i + 2);
4. For every γ > γ_0, the sequence n ↦ ψ_γ(n) (n ≥ 1) is strictly decreasing
   (Pakes' conjecture, implying discrete self-decomposability for all K ≥ 2).
-/

open Filter Topology

namespace Bio.luria_delbruck_dsd_threshold

/-- The canonical function ψ_γ(x) = x (x^(-γ) - (x + 1)^(-γ)). -/
noncomputable def psi (γ x : ℝ) : ℝ :=
  x * (x ^ (-γ) - (x + 1) ^ (-γ))

/-- Main theorem: existence, uniqueness, strict monotonicity, convergence to 0 of the
critical thresholds γ_i, unimodality with mode i + 2 on (γ_{i+1}, γ_i), and strict
decrease of n ↦ ψ_γ(n) for γ > γ_0. -/
theorem statement :
    ∃ γ : ℕ → ℝ,
      (∀ i : ℕ, 0 < γ i ∧ psi (γ i) (↑(i + 1)) = psi (γ i) (↑(i + 2)) ∧
        ∀ g : ℝ, 0 < g → psi g (↑(i + 1)) = psi g (↑(i + 2)) → g = γ i) ∧
      StrictAnti γ ∧
      Tendsto γ atTop (𝓝 0) ∧
      (∀ i : ℕ, ∀ g : ℝ, γ (i + 1) < g → g < γ i →
        (∀ n : ℕ, 1 ≤ n → n < i + 2 → psi g (↑n) < psi g (↑(n + 1))) ∧
        (∀ n : ℕ, i + 2 ≤ n → psi g (↑(n + 1)) < psi g (↑n))) ∧
      (∀ g : ℝ, γ 0 < g → ∀ n : ℕ, 1 ≤ n → psi g (↑(n + 1)) < psi g (↑n)) := by
  sorry

end Bio.luria_delbruck_dsd_threshold

import Mathlib

/-!
# Prion general-incidence model: global stability of the endemic equilibrium

With `k = 1/γ`, parameters `p ≥ 0`, `τ, δ, μ, lam > 0`, `ω ≥ 0`, `M_p > 0` and
incidence `f z = τ / (1 + ω * M_p * z)`, the limiting prion growth-fragmentation
system (Gabriel 2015, eq. (13)) is

`V' = lam - V * (δ + f (W^(k*p) * Q) * W^k * Q)`
`W' = γ * W * (f (W^(k*p) * Q) * V - μ * W)`
`Q' = μ * Q * (W - 1)`

on the positive orthant `V, W, Q > 0`, where powers are real powers. With
`R₀ = lam * τ / (δ * μ) > 1` the endemic equilibrium is `(V∞, 1, Q∞)` with
`V∞ = (μ + lam * ω * M_p) / (τ + δ * ω * M_p)` and
`Q∞ = (R₀ - 1) / (τ / δ + ω * M_p)`. Gabriel proved global asymptotic stability
for `p ≥ 1` and `δ ≥ μ`; the statement asserts it for all parameter values
(including the remaining region `p < 1` or `δ < μ`).

Solutions are quantified over all differentiable trajectories staying in the
positive orthant, and convergence is as `t → +∞`.
-/

namespace Bio
namespace prion_general_incidence_global_stability

theorem statement :
    ∀ (γ p τ ω Mp δ μ lam : ℝ), 0 < γ → 0 ≤ p → 0 < τ → 0 ≤ ω → 0 < Mp →
      0 < δ → 0 < μ → 0 < lam → 1 < lam * τ / (δ * μ) →
      ∀ V W Q : ℝ → ℝ,
        (∀ t, HasDerivAt V
          (lam - V t * (δ + (τ / (1 + ω * Mp * ((W t) ^ ((1 / γ) * p) * Q t))) *
            (W t) ^ (1 / γ) * Q t)) t) →
        (∀ t, HasDerivAt W
          (γ * W t * ((τ / (1 + ω * Mp * ((W t) ^ ((1 / γ) * p) * Q t))) * V t -
            μ * W t)) t) →
        (∀ t, HasDerivAt Q (μ * Q t * (W t - 1)) t) →
        (∀ t, 0 ≤ t → 0 < V t ∧ 0 < W t ∧ 0 < Q t) →
        Filter.Tendsto (fun t => (V t, W t, Q t)) Filter.atTop
          (nhds ((μ + lam * ω * Mp) / (τ + δ * ω * Mp), 1,
            ((lam * τ / (δ * μ) - 1) / (τ / δ + ω * Mp)))) := by
  sorry

end prion_general_incidence_global_stability
end Bio

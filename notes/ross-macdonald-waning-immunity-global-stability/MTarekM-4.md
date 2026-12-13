# Global stability for δ = 0 by the Li–Muldowney geometric method (rigorous, explicit condition)

**Problem:** `ross-macdonald-waning-immunity-global-stability`. **Status:** a complete proof of global stability of E* for δ = 0, under one explicit inequality on the parameters. It is stated for the limiting system, where the host and vector totals are constant. It is not the full problem.

## Setting
With δ = 0, take N = Λ_h/μ_h and N_v = Λ_v/μ_v, m₁ = μ_h + r₁ and m₂ = μ_h + r₂. The limiting system is three-dimensional in x = (I, R, I_v), with S = N − I − R and S_v = N_v − I_v:

    I' = β_v I_v S − m₁ I,   R' = r₁ I − m₂ R,   I_v' = β_h S_v I − μ_v I_v.

## Theorem
If R₀ > 1 and

    r₁/(μ_h + r₂) < 1 + μ_v(μ_h + r₁)/(β_v Λ_v),

then E* is globally asymptotically stable in the interior of the feasible region. In particular this holds whenever r₁ < μ_h + r₂, whatever the vector parameters.

The condition only constrains the waning-immunity part: once recovery r₁ is slower than the combined loss rate μ_h + r₂ of the recovered class, no other parameter matters.

In the dimensionless variables of notes 2–3, the condition reads ρ < 1 + σ/(1+τ), where τ = S_v*/I_v*.

## Proof
Li–Muldowney (SIAM J. Math. Anal. 27 (1996) 1070–1083) give the method. It needs:

- a compact absorbing set and a unique equilibrium in the interior D;
- a C¹ matrix function P whose Lozinskii measure satisfies μ(P_f P⁻¹ + P J^[2] P⁻¹) ≤ −ν < 0 on that set.

Then the equilibrium is globally asymptotically stable in D. Uniform persistence when R₀ > 1 gives the absorbing set, and E* is the only interior equilibrium.

For a 3×3 Jacobian J = (a_ij), the second compound is

    J^[2] = [[a11+a22, a23, −a13], [a32, a11+a33, a12], [−a31, a21, a22+a33]].

Here a11 = −β_v I_v − m₁, a12 = −β_v I_v, a13 = β_v S, a21 = r₁, a22 = −m₂, a23 = 0, a31 = β_h S_v, a32 = 0, a33 = −β_h I − μ_v.

Take P = diag(1/I, k/I_v, 1/I_v), with r₁/m₂ < k < 1 + m₁/(β_v N_v), and the sup-norm measure μ∞. Then P_f P⁻¹ = diag(−I'/I, −I_v'/I_v, −I_v'/I_v).

Substitute I'/I = β_v S I_v/I − m₁ and I_v'/I_v = β_h S_v I/I_v − μ_v. The three row sums of B are exactly:

    row 1: −β_v I_v − m₂
    row 2: β_v I_v (k−1) − m₁ − β_h I − β_h S_v I/I_v
    row 3: −m₂ − β_h I + r₁/k

So μ∞(B) ≤ max(−m₂ + r₁/k, max(0, β_v N_v (k−1)) − m₁) < 0 on the whole interior. ∎

## Checks
The script `verify4.py` compares the compound matrix, the row formulas and the bound with direct matrix computation at 20,000 random states and parameter sets. Relative error is 1e-14, and the bound always holds.

## Combined with the Lyapunov results (notes 2–3)
Theorem 4 fails only when r₁ ≫ μ_h + r₂. There the Lyapunov approach is strongest, since r₂ → 0 is the SIR case.

For random parameters (ε log-uniform in [1e-8, 1], other ratios in e^±R), the share of points covered is:

| | R = 2.3 | R = 4.6 | R = 9.2 |
|---|---|---|---|
| This note alone | 68% | 61% | 61% |
| Either method | 94% | 93% | 95% |

The points covered by neither all have ε < 0.004, ωρ > 0.98 and ρ > 1. Host mortality is negligible there compared with both recovery and waning.

# Global stability for δ = 0 on an explicit parameter region (rigorous partial result)

**Problem:** `ross-macdonald-waning-immunity-global-stability`. **Status:** a proof of global stability of E* for δ = 0
on an explicit region of parameters, stated for the limiting system (host total N and vector total M at their limits).
It is not the full problem.

## Notation
δ = 0, N = Λ_h/μ_h, M = Λ_v/μ_v. Set ε = μ_h/(μ_h+r₁), ω = r₂/(μ_h+r₁), σ = S*/I*, ρ = R*/I* = (1−ε)/(ω+ε),
n = N/I*, and u = S/S*, y = R/R*. Note that

    ωρ = r₁/(μ_h+r₁) · r₂/(μ_h+r₂) < 1,
    λ := ω(1−ε)σ/(1+ω) = r₁r₂/((μ_h+r₁)(μ_h+r₁+r₂)) · S*/I*,   c := (λ + ωρ)/4,
    g(u) = 1/u + 3u^{1/3} − 4 = (t−1)²(3t²+2t+1)/t³  with t = u^{1/3}.

## Theorem
Let Φ(ε,ω,σ) = inf over 0 < u < 1 of [ u·g(u) + εσ(1−u)² − min( c(1−u)²/u , ωρ(1−u) ) ].
**If Φ ≥ 0, then V₀ = W_S + W_I + k(W_Sv + W_Iv) + (r₂/(2r₁N))(R−R*)², with k = β_v I_v* S*/(β_h S_v* I*),
satisfies V̇₀ ≤ 0 on the limiting system, with equality only at E*.** By LaSalle's invariance principle, E* is globally
asymptotically stable in the interior.

## Proof sketch (full proof in the accompanying paper)
1. Exactly, −V̇₀/a = G + τ(v−1)²/v + εσp²/u + Qq² − ωρ w pq/u, with p = u−1, q = y−1, w = 1−σu/n ∈ (0,1) and
   Q = ω(1+ω)ρ²/((1−ε)n). This was checked symbolically.
2. G ≥ g(u), by AM–GM on 1/v, uz/x, vx/z, whose product is u.
3. **Case u ≥ 1:** completing the square in q and using nw² ≤ 1+ρ gives a lower bound of −ωρp²/(4u²) > −p²/(4u²).
   **Lemma A:** g(u) ≥ (u−1)²/(4u²) for u ≥ 1, equivalent to 4t³(3t²+2t+1) ≥ (t²+t+1)², and (t²+t+1)² ≤ 9t⁴ ≤ 12t⁵.
4. **Case u < 1:** the cross term is harmful only when q ∈ [−1, 0) (y > 0). Then
   max_q (B|q| − Qq²) ≤ min(B²/(4Q), B) ≤ min(c p²/u², ωρ|p|/u). Multiplying by u gives the condition Φ ≥ 0.
5. **Equality:** G = 0 forces u = v = 1 and x = z = 1, hence y = 1.

## An explicit sufficient condition
ψ(u) = u²g(u)/(1−u)² = t³(3t²+2t+1)/(t²+t+1)² is increasing on (0,1), and u·g(u) ≥ ωρ(1−u) exactly for u ≤ u_b(ωρ).
So Φ ≥ 0 whenever λ + ωρ ≤ 4ψ(u_b(ωρ)). For example:
- ωρ ≤ 1/4 and λ ≤ 1.65, or
- ωρ ≤ 1/2 and λ ≤ 0.68.

## Coverage and checks
- Φ ≥ 0 holds for 87% / 74% / 68% of log-uniform random (ε, ω, σ) with ratios in e^{±2.3} / e^{±4.6} / e^{±9.2}.
- At 40 random points with Φ ≥ 0, a differential-evolution adversary found no state with V̇₀ > 0.
- Lean 4 / Mathlib: positivity of the characteristic-polynomial coefficients (δ ≥ 0) and the complete Routh–Hurwitz
  inequalities for δ = 0 (local stability) compile with the standard axioms only.

Open: the remaining parameter region (see note 2 for the two-weight candidate), and δ > 0.

Developed with an AI assistant (Claude).

## Update: Theorem 2′ (exact one-dimensional conditions, certified box)

Replacing the two estimates in the proof of Theorem 2 by exact maxima gives a one-variable condition h(u) ≥ 0 on 0 < u < n/σ:

- u < 1: M(u) = max over q ∈ [−1, 0] of (B|q| − Q q²), which equals B²/(4Q) if B ≤ 2Q and B − Q otherwise, with B = ωρ w (1−u)/u.
- u ≥ 1: the completed square −ω(1−ε) n w² p² / (4(1+ω) u²).

A branch-and-bound over (ε, log ω, log σ, t = u^{1/3}) in outward-rounded interval arithmetic certifies h ≥ 0, and therefore global stability of E* for the δ = 0 limiting system, on the box

    0.3 ≤ ε ≤ 0.999,   e^-2.3 ≤ ω, σ ≤ e^2.3

(6 s). Partial coverage (by volume):

- 97% for ε ∈ [0.3, 0.999] with ratios e^±4.6;
- 90%, 67% and 29% for ε in [0.2, 0.3], [0.1, 0.2] and [0.05, 0.1].

The certificate genuinely fails at some points with small ε, where ωρ → 1; for example ε = 2e-5, ω = 0.31, σ = 0.18.

## Update 2: Theorem 3, adding the α W_R term (fixes the small-ε corner)

Keep α > 0 and minimise the new term α(c1 q² + c2 p q)/y over y in each sign quadrant of (p, q), where c1 = (1−ε)(1+ρ) and c2 = (1−ε)σ. The two key one-dimensional minima are

- min over 0<a<1 of a(a−k)/(1−a) = −(1−√(1−k))²
- min over q>0 of q(q−k)/(1+q) = −(√(1+k)−1)²

Both stay bounded even as y → 0. Feasibility (w > 0) is exactly k < 1 when u > 1. The result is four one-variable bounds and a one-dimensional sufficient condition.

Floating-point coverage, α = 0 → best α:

| Region | α = 0 | best α |
|---|---|---|
| ε ≤ 0.05, ratios e^±2.3 | 48% | 96% |
| ε log-uniform in [1e-8, 1], ratios e^±4.6 | 25% | 67% |

Theorem 2′'s counterexample point is covered with α ≈ 0.97. At 60 random points where the condition held, a two-dimensional brute-force check in (u, y) never went negative.

Per-point rigorous certification (interval branch-and-bound in t) takes under a second. All 19 random small-ε points that passed the float test (ε down to 1e-6) were certified. Certifying whole parameter boxes at small ε is still open, because the margins are tiny.

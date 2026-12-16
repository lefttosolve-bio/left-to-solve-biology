# Seven limit cycles in a cubic Kolmogorov system (two weak foci: orders 6 + 1)

**Claim.** There are p, q ∈ ℚ[x,y] of degree ≤ 2 such that ẋ = x p(x,y), ẏ = y q(x,y) has at least
7 limit cycles in the open quadrant {x > 0, y > 0}, so H_K(3) ≥ 7 (record before: 6). `run.py` prints
`{"interval": ["7", "7"]}`: N = 7 limit cycles are certified (Route B of the contract, applied at two equilibria).

**What is and is not explicit (please read).** `run.py` certifies an *unperturbed* system S* whose
coefficients are algebraic numbers. Each coefficient is enclosed in an interval of width below 1e-19 (printed
by `run.py`), and S* is the unique zero of the focal-value equations in that box. S* is not a rational system.
The 7-cycle systems are small perturbations of S*, as in every Route B (Bautin) argument. They form a
non-empty open set of coefficient space, so rational ones exist, but `run.py` does not write one down. The
contract asks for exact rational coefficients of the unperturbed system. Here they are algebraic and
certified by an interval Newton (Krawczyk) test. Finding exact rational ones would mean finding a rational
point on the order-6 variety, and we do not know how to do that. The maintainers should judge whether this
meets the contract.

## The system S*

Two equilibria, A = (1, 1) and B = (103/40, 107/125). Six linear conditions are imposed: p(A) = q(A) = 0,
tr(A) = 0, p(B) = q(B) = 0, tr(B) = 0. The trace at an equilibrium (x, y) is x p_x + y q_y. These conditions
are independent (checked exactly), so they cut out a 6-dimensional space of (p, q). We take the chart
q₀₂ = 1, which only rescales time. The free coefficients are z = (p₁₁, p₀₂, q₀₁, q₂₀, q₁₁); the other six
(p₀₀, p₁₀, p₀₁, p₂₀, q₀₀, q₁₀) are exact affine functions of z. S* is the point z* where the first five
Lyapunov quantities at A vanish. Approximately:

p = 2.8826361205 − 2.5223264483 x − 1.9818361068 y + 0.1431343093 x² + 2.2266702614 xy − 0.7482781361 y²
q = −1.6470124007 + 3.6488030595 x − 1.9367008434 y − 1.0111782272 x² − 0.0539115882 xy + y²

## What run.py certifies (exact rationals and outward-rounded rational intervals, Python stdlib only)

1. **Linear conditions.** The null space of the six conditions is computed exactly and is 6-dimensional,
   with free columns p₁₁, p₀₂, q₀₁, q₂₀, q₁₁, q₀₂. Every system in the chart therefore has equilibria at A
   and B with trace exactly 0 at both. The six conditions are independent, so tr(A) and tr(B) are
   independent perturbation parameters.
2. **Focal values.** V₁, V₂, … at an equilibrium come from the formal first integral, solved degree by
   degree (section 3 of `run.py`). With linear part [[a, b], [c, −a]], H₂ = c u² − 2a uv − b v² and
   H = H₂ + H₃ + … satisfies X(H) = Σ V_k H₂^{k+1}. For odd n, D = X₁·∇ is invertible on degree-n forms.
   For even n its kernel ⟨H₂^{n/2}⟩ is complementary to its range; the u^n coefficient of H_n is set to 0
   (allowed because c ≠ 0, which follows from det > 0). The code is generic in the number type. It runs
   in exact Fractions, in rational intervals, and in forward-mode dual numbers over either, which give
   exact or enclosed Jacobians. Elimination never skips an entry. With intervals, a pivot must have an
   interval that excludes 0, or the program stops.
3. **Krawczyk test.** The box is X = ẑ + [−10⁻²⁰, 10⁻²⁰]⁵ around an explicit rational ẑ, the map is
   F = (V₁..V₅)(A), and we compute K(X) = ẑ − Y F(ẑ) + (I − Y F′(X))(X − ẑ). Here F(ẑ) is exact (its
   size is about 5e-43), F′(X) is an interval Jacobian from duals over intervals, and Y is a float inverse
   of the midpoint Jacobian made exact. Y is only a preconditioner, so any choice of Y is rigorous. The
   program checks K(X) ⊂ int X, with ‖I − Y F′(X)‖∞ ≤ 1.5e-3. By Krawczyk's theorem (Krawczyk 1969;
   Neumaier, *Interval Methods for Systems of Equations*, 1990, Ch. 5), F has exactly one zero z* in X,
   and every matrix in F′(X) is nonsingular. In particular ∂(V₁..V₅)/∂z(z*) has rank 5.
4. **Non-degeneracy over X** (interval enclosures):
   - V₆(A) ∈ [−7.79e-6, −6.84e-6], so A is a weak focus of order exactly 6.
   - det(A) ≈ 1.968 > 0 and det(B) ≈ 8.644 > 0, so both are antisaddles; with zero trace they are
     centres or foci.
   - V₁(B) ≈ −0.13598 ≠ 0, so B is a weak focus of order 1.
5. **Independent cross-check.** This is not part of the proof, but it guards against an error in the
   focal-value code. The program recomputes the return map at ẑ with Lyapunov's original polar method, in
   60-digit decimals. That code shares nothing with section 3: it uses its own change to rotation
   coordinates and trigonometric series.
   - At A, η₂..η₁₂ are all below 5e-43 in absolute value.
   - At A, η₁₃ = −2.477025125641e-4, which equals π V₆ ω¹¹ / b⁶ to 13 digits.
   - At B, η₃ = 0.197400535 = −π V₁ ω / b to 13 digits.
   - If any of these disagrees, the program stops.

## From the certificate to 7 cycles (standard Bautin argument)

**Parameters.** Let L be the 8-dimensional space of (p, q) with p(A) = q(A) = p(B) = q(B) = 0, taken in the
chart q₀₂ = 1. We use the 7 parameters λ = (t_A, z, t_B), where t_A = tr(A) and t_B = tr(B). Step 1
shows tr(A) and tr(B) are independent on L, and that their common kernel is the 6-dimensional space above.

**Displacement maps.** Near a focus, the displacement map of a transversal through the focus is analytic:
d(r, λ) = Σ η_j(λ) r^j, and sign η₁ = sign(trace). On the zero-trace slice, integrating X(H) along one turn
gives η_{2k+1} = κ_k V_k + Σ_{j<k} h_{jk} V_j with κ_k = π ω^{2k−1} (−1/b)^k ≠ 0 and analytic h_{jk}.
(Here ω² = det and b is the (1,2) entry of the linear part. The cross-check in step 5 confirms the value
of κ_k for k = 6 at A and k = 1 at B.) So at z*:
- η₃ = … = η₁₁ = 0 at A, and η₁₃ ≠ 0;
- ∂(η₃..η₁₁)/∂z has rank 5, because it is a triangular transform of ∂(V₁..V₅)/∂z;
- η₁ at A depends only on t_A;
- η₃ ≠ 0 at B.

**Rank.** So the Jacobian of (η₁(A), η₃(A), …, η₁₁(A), tr(B)) with respect to (t_A, z, t_B) is block
triangular with nonsingular diagonal blocks, and has rank 7.

**Construction.** First keep t_A = t_B = 0. Choose z near z* so that η₃(A), …, η₁₁(A) alternate in sign
with 0 < |η₃| ≪ |η₅| ≪ … ≪ |η₁₁| ≪ |η₁₃|. This is possible because z ↦ (η₃..η₁₁) is a local
diffeomorphism. The result is 5 hyperbolic small cycles around A. Then switch on a small t_A of the right
sign, which adds a 6th cycle at A. Then switch on a small t_B with sign opposite to V₁(B), which gives a
Hopf cycle at B. Each step is small enough to keep the earlier hyperbolic cycles. (See e.g. Christopher,
"Estimating limit cycle bifurcations from centers", 2005; Han & Yu, *Normal Forms, Melnikov Functions and
Bifurcations of Limit Cycles*, 2012; Romanovski & Shafer, *The Center and Cyclicity Problems*, 2009.)

**Conclusion.** The 7 cycles are hyperbolic, lie in small disjoint neighbourhoods of A and B inside the
open quadrant, and persist under any small change of the 12 coefficients. So systems with rational
coefficients that have ≥ 7 limit cycles in the quadrant exist arbitrarily close to S*.

## Error analysis

Every inequality the proof uses is decided in exact rational arithmetic or in interval arithmetic with
outward rounding: the Krawczyk inclusion, the sign of V₆(A), the signs of det(A) and det(B), the sign of
V₁(B), and the exact linear algebra. Interval endpoints are Fractions rounded outward to 400 significant
bits after each operation. Floats appear in only two places: choosing Y, and the cross-check of step 5.
Neither affects the conclusion. Run time is about 2 s on one core, and peak memory is about 20 MB.

## How S* was found

1. A curve-following search grew the order of the weak focus at A one Lyapunov quantity at a time
   (V₁ = … = V₄ = 0), keeping B fixed as a second zero-trace antisaddle.
2. The search then walked the curve {V₁ = … = V₄ = 0} and located a sign change of V₅(A) that is not on
   the integrable (Darboux) component, where all focal values vanish identically.
3. Exact Newton refinement in rationals followed, with continuation to the rational point B = (103/40, 107/125).

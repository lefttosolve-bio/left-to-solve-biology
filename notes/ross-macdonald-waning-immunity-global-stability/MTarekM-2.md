# A natural Lyapunov candidate for δ = 0, and why it is NOT universal (counterexamples included)

**Problem:** `ross-macdonald-waning-immunity-global-stability`. **Status:** negative/partial. The candidate below
satisfies V̇ ≤ 0 on large random samples, but an adversarial search found genuine counterexamples, verified at 60 digits.
So it is **not** a Lyapunov function for all parameters. The model still converges in those cases, so global stability
itself remains plausible. This note is meant to save others from following the same path.

## Setting
Take δ = 0. Then N = S_h + I_h + R_h satisfies N' = Λ_h − μ_h N and M = S_v + I_v satisfies M' = Λ_v − μ_v M,
so both converge to N* = Λ_h/μ_h and M* = Λ_v/μ_v. On the limiting system (N ≡ N*, M ≡ M*), the state is
(I, R, I_v), with S = N − I − R and S_v = M − I_v. Write W_X = X − X* − X* ln(X/X*) ≥ 0.

## Candidate

    V = W_S + W_I + k (W_Sv + W_Iv) + (r₂ / (2 r₁ N)) (R − R*)²,     k = β_v I_v* S* / (β_h S_v* I*)

The first four terms are the classical vector–host function. The last term is new, and so is its weight
r₂/(2r₁N), with N the total host population.

## Exact derivative (checked symbolically with sympy)
With s = S − S*, s_v = S_v − S_v*, r = R − R*, a = β_v I_v* S*:

    V̇ = − a·G − k μ_v s_v²/S_v − μ_h s²/S + r₂ (I + R) r s /(S N) − r₂ (r₁ + r₂ + μ_h)/(r₁ N) · r²,

    G = S*/S + S_v*/S_v + (I_v S I*)/(I_v* S* I) + (S_v I I_v*)/(S_v* I* I_v) − 4 ≥ 0 (AM–GM, the four ratios multiply to 1).

Every term is ≤ 0 except the cross term r₂ (I+R) r s/(S N). Proving V̇ ≤ 0 therefore means showing that this
cross term is dominated by the others.

## Counterexample (adversarial search)
After nondimensionalising (time in units of 1/(μ_h+r₁), I* = I_v* = 1), V̇/a depends only on ε = μ_h/(μ_h+r₁),
ω = r₂/(μ_h+r₁), σ = S*/I*, τ = S_v*/I_v* and the state ratios u = S/S*, y = R/R*, v = S_v/S_v*. Differential evolution,
minimising −V̇ divided by the sum of its nonpositive parts, found points with **V̇ > 0**. With all parameters restricted
to [10⁻², 10²], one example is

    ε ≈ 0.00985, ω ≈ 100.5, σ ≈ 0.0229, τ ≈ 100.5, at u ≈ 0.125, y ≈ 5e-14 (R ≈ 0), v ≈ 0.985,

where −V̇/a = −0.194 (60-digit arithmetic). The regime is fast waning (r₂ ≫ r₁), small natural mortality and R near 0.
Unbounded searches find more extreme ones. At these parameters (R₀ ≈ 6.75, μ_v ∈ {0.01, 1, 100}), simulations of the
full 5-dimensional model from 25 random initial states still converge to E* (relative error < 1e-11 at the end time). So
the failure belongs to this function, not to the conjecture.

## Random-sampling evidence (insufficient, as the counterexample shows)
- **6000 random parameter sets**, log-uniform over factors up to 10¹⁰ (all with R₀ > 1). V̇ is evaluated at about 25,000
  points per set: uniform in the feasible region, plus points concentrated near every face and corner and near E*.
  Every point where V̇ looked ≥ 0 in floating point was re-evaluated at 50 significant digits. Result: no point with
  V̇ > 0 among the samples. The failing region above was simply never sampled.
- **Long simulations** (LSODA, rtol 1e-10) in the hardest parameter regimes (r₁/μ_h up to about 180) converge to E*
  from all 40 random initial states per set.

## What does not work (to save others time)
- Replacing the R term by a Volterra W_R term, or using I, R, I_v Volterra terms only: these work only with
  per-parameter weights. No fixed formula worked.
- Weight r₂/(r₁S*) (the analogue of O'Regan et al.'s SIRS choice): fails, confirmed at 50 digits, in about 1% of
  high-transmission sets (S*/N ≈ 1e-5).
- Weights θ·r₂/(r₁S*): θ = 1/2 fails in 38/3000 wide-range sets, and θ = 1/4 fails as well.
- Among the formulas tested, c = r₂/(r₁N), r₂/(r₁(S*+R*)), r₂/(r₁(S*+I*)) and r₂/(r₁(S*+2R*)) were inside the
  admissible window for all 2000 sets checked. r₂/(r₁N) is the simplest.
- Bounding G below only by its S-part, G ≥ S*/S + 3(S/S*)^{1/3} − 4, and dropping the vector terms is **too lossy**:
  the resulting one-variable inequality fails in 4–14% of sets. A proof must use the I- and I_v-dependence of G.

## Parameter-dependent weights (update, corrected)
With V_θ = W_S + W_I + k(W_Sv + W_Iv) + θ·(r₂/(2r₁N))(R − R*)², −V̇/a = F₀ + θF₁ is affine in θ. For each parameter
point the valid θ form an interval [sup_{F₁>0} (−F₀/F₁), inf_{F₁<0} F₀/(−F₁)], which can be computed with two targeted
optimisations over the state.

**Correction:** an earlier version of this section reported a valid θ "certified" at 13 points with a generic random
adversary. That adversary was too weak. At the counterexample point above, θ = 0.077 is in fact violated (−V̇/a = −1.19
at R/R* ≈ 3e-27, S/S* ≈ 0.059, 50-digit check). The targeted method gives the valid window θ ∈ [1.28, 45.8] there; the
critical states sit on the face R → 0. Those earlier windows are withdrawn. Window mapping with the targeted method is
ongoing.

### Definitive: no single-weight member of this family works for all parameters
With the targeted method (states near E* handled by the exact Hessian condition, cancellation-free evaluation), 400
random parameter points all have nonempty θ-windows. Several closed forms fit those 400 windows but fail under a
**joint** adversarial search over parameters and states:
- θ = 2 fails the local (Hessian) condition for some parameters.
- θ = √(1 + I*/S*) fails globally at ε ≈ 1e-4, ω ≈ 798, σ ≈ 11, τ ≈ 9897 (−V̇/a = −0.156, 50 digits), where the window is
  only [1.459, 1.678].

Following that corner outward, the window closes. At ε = 1e-6, ω = 8e5, σ = 11, τ = 1e6 **no θ works** (60-digit
witnesses):
- state A, with (u, x, y, v, z) ≈ (9.9e-4, 12.0, 1.4e-22, 0.9998, 169), forces θ ≥ 1.876;
- state B, with (1.091, 4.4e-12, 0.799, 1.0, 4.3e-12), forces θ ≤ 1.670.

At σ = 100 the window is likewise empty ([1.564, 1.190]). So **classical + θ(R − R*)² is not a Lyapunov family for this
problem, whatever θ is.**

### What rescues those corners
Adding a Volterra term α·W_R (whose derivative goes to −∞ as R → 0, which is where state A lives) makes the corners
feasible against the same adversary: (θ, α) ≈ (4e-6, 0.118) and (5e-5, 0.130) at the two empty-window points, and
(1.18, 6e-4) at the √(1 + I*/S*) counterexample. Margins are thin. The two-weight family
classical + α·W_R + θ·(r₂/(2r₁N))(R − R*)² is the current lead.

### Current lead: an explicit two-weight candidate (survives every attack so far)

    V = W_S + W_I + k(W_Sv + W_Iv) + (0.03/(1 + S*/I*))·W_R + (r₂/(2r₁N))·(R − R*)²

How it was found: fix the squared-term weight at θ = 1, map the valid W_R weight α (its window is computed exactly by
targeted optimisation) at 64 points, including all the earlier failure points, and fit log α by LP. The fit
α ≈ 0.03·I*/S* failed in a joint search once S*/I* ≈ 1e-6, because α became too large. Capping it as
α = 0.03/(1 + S*/I*) fixed that.

Checks:
- Joint differential-evolution search over the 4 dimensionless parameters and the state together, minimising the
  normalised −V̇ outside a 1e-4 neighbourhood of E*. Two independent runs each with parameter ratios in [1e-6, 1e6] and in
  [1e-9, 1e9] found **no point with V̇ > 0**.
- Local condition (Hessian of −V̇ at E* positive semidefinite), searched over the same ranges. The only flagged points
  (ε ≈ 1 − 1e-9, σ ≈ 1e9) were floating-point artefacts: with exact rational arithmetic (sympy) all three leading
  principal minors are positive there.

This is still **not a proof**. The constant 0.03 is empirical, and the neighbourhood of E* is covered only by the local
test. The next step is to look for an analytic proof of V̇ ≤ 0 for this V, or for a cleaner choice of α in the admissible
range.

## Directions
- Use a weight c (and possibly k) that depends on the parameters, or add further terms (for example W_R or (S − S*)(R − R*)),
  and check each candidate with the adversarial search before attempting a proof.
- Try the geometric (Li–Muldowney second-compound) approach on the 3-dimensional limiting system.

## If some V with V̇ ≤ 0 is found
LaSalle's principle on the limiting system gives global attraction to E* (the largest invariant set in {V̇ = 0} is
{E*}). The theory of asymptotically autonomous systems (Thieme 1992; Castillo-Chavez & Thieme 1995) then lifts this to
the full five-dimensional system with δ = 0. The disease-free boundary is repelling when R₀ > 1.

Developed with an AI assistant (Claude); numerics in Python (NumPy, SciPy, mpmath, sympy).

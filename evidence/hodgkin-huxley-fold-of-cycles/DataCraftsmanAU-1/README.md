# Provenance

This contribution re-hosts and submits, for integration, the verified candidate
[#4668 by @rahmanyoonus](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles)
(folder `rahmanyoonus-1`, commit 30b56d284236e945c4c4600878baa9f1a98bbce5), which
@paramshah10 verified (note #5324, VERIFIED: pass). The run.py, claim.json and the
method below are that candidate's; the only change here is this provenance header.
Builds-on: #4668, rahmanyoonus-1 (and, inside it, gmarisi-1 / PR #379 and
dhirabhishek-1 / PR #388). Original candidate text follows.

---

# Charge splitting at the Hodgkin–Huxley fold of cycles

This is a candidate computer-assisted proof for independent review. It treats the [Left to Solve problem](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles) at the exact constants specified there. The primary enclosure for the fold current J* in µA/cm² is

    [6.2603212745137225721744762655284935682795759580362400276356243961735956881235,
     6.2603212745137225721744762655284935682795759580362400276356243961735956881237].

The period T* is within 10⁻³⁹ ms of the value T0 in the program, about 19.8952407125 ms. At the same current just above the minimum, the shorter cycle is stable and the longer one is unstable. Both coexist with a stable equilibrium. This is a local result. The calculation does not establish global continuation, uniqueness away from the fold, or experimental precision.

## What distinguishes the two cycles

The shorter cycle moves more sodium inward and more potassium outward per period. Let Q integrate the indicated current over the least period. Its unit is nC/cm². The signed leak integral is negative at the fold. For Δ = J − J* decreasing to zero from above,

    Q_short = Q* + C √Δ + O(Δ)
    Q_long  = Q* − C √Δ + O(Δ).

The first two numeric columns have absolute error below 10⁻¹². The last column bounds the limit of (Q_short − Q_long)/(2√Δ) in the units used here.

| Current convention | Q* | dQ/dT at T* | C |
| --- | ---: | ---: | ---: |
| Sodium inward | 1197.495594724956 | −19.748714073602 | [90.4570246, 90.4570249] |
| Potassium outward | 1340.646688745283 | −12.453953788537 | [57.0440991, 57.0440994] |
| Leak outward | −18.600495326154 | −1.034439010552 | [4.7381452, 4.7381453] |

The sign of each derivative implies local ordering by continuity. The square-root coefficients describe a limit. No finite-distance bound on the O(Δ) remainder is claimed. These are currents in the space-clamped model. No inference about a patient's brain, treatment or metabolic cost follows.

## Reproduction and provenance

Run `python3 -I run.py` with Python 3.12 and the standard library. The offline Docker replay took 46 seconds on one CPU. The last line is the interval for the primary quantity. The auxiliary results are checked by inequalities in the same run. The repository compares the printed interval with the claim. The justification of the inequalities below requires human review.

- [Hodgkin and Huxley (1952)](https://doi.org/10.1113/jphysiol.1952.sp004764) and [Hendrick's model and computations](https://github.com/ChaseHendrick/hh-dynamics) give the model convention and context.
- [gmarisi-1, PR 379](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/379) supplied the initial numerical guess for the 40 mV upward section. We refined the shooting equations and their period tangent by high-precision Newton iteration, then solved again at two neighboring periods. The three resulting inputs are untrusted numbers, fully embedded here.
- [dhirabhishek-1, PR 388](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/388) introduced the three-sample residual and periodic inverse strategy used here. This implementation uses a different section, mesh, arithmetic parameters and shooting data. It adds the integrated currents, their branch splitting and a tighter enclosure for the primary current. Neither prior claim is a premise of this proof. Codex (gpt-6) wrote this implementation.

## Equations and phase

Use historical depolarization u in mV, time in ms, C_m = 1 and E_L = 10.613 mV. Define g(z) = ∫₀¹ exp(vz) dv. The equations in `model` are

    I_Na = 120 m³ h (115 − u)
    I_K  = 36 n⁴ (u + 12)
    I_L  = 0.3 (u − 10.613)
    u'   = J + I_Na − I_K − I_L
    x'   = α_x (1 − x) − β_x x
    α_m  = 1/g((25 − u)/10)        β_m = 4 exp(−u/18)
    α_h  = 0.07 exp(−u/20)          β_h = 1/(1 + exp((30 − u)/10))
    α_n  = 0.1/g((10 − u)/10)       β_n = exp(−u/80)/8.

At z = 0, g = 1. In a real periodic solution each gate lies strictly between 0 and 1 by its equation at extrema. At u ≤ −12 the voltage increases and at u ≥ 115 it decreases for 6 < J < 6.5. Thus both ionic currents retain the stated directions.

Fix u(0) = 40 on the upstroke. Use X = (u/100, m, h, n), the max norm and the induced row-sum matrix norm. Denote the corresponding scaled field by f and append J as a fifth variable with zero velocity. The mesh weights wᵢ are positive and sum to 1. Step i runs over s ∈ [0,1] and has duration wᵢ T. Write dᵢ = wᵢ T0, ρ = 10⁻²⁹ and τ = T − T0. Seek a family of periodic solutions with J free, then impose J′(T) = 0.

## From integer calculations to defect bounds

`propose` merely generates degree-92 polynomials, using decimal exponentials and rounded arithmetic. The checks use the resulting integer coefficients afresh. Sample paths join exactly because each next initial point is the sum of the preceding coefficients. `Ball` represents a polynomial plus a bound on the sum of absolute coefficient errors, including every omitted term, in units of 1/S = 10⁻¹¹⁰. This power-series norm is submultiplicative and controls the uniform error for |s| ≤ 1.

1. Addition combines radii. Product convolution charges one unit per retained coefficient, every pair of degrees summing above 92, and both uncertainty contributions including their product. Division checks a quotient by its residual. The constant coefficient modulus minus the norm of everything else is positive, so a geometric series bounds the reciprocal norm by its inverse.
2. For the exponential of p, the constant is evaluated by Horner to degree 210 on |p₀| ≤ 10. Rounding costs at most exp(10) units and the Taylor tail is below one unit. For the polynomial center y, bound y′ − p′y directly. In variation of constants along vs, 0 ≤ v ≤ 1, the norm of p(s) − p(vs) is at most the nonconstant coefficient sum A. Thus the initial error and residual together cost at most their sum times 3^ceil(A). An exponent error e ≤ 1/2 contributes at most 2e times the enclosed norm.
3. The regular quotient w = z/(exp(z) − 1) is checked directly, as is w′ = (1 − w exp(z))/(exp(z) − 1). Near the removable singularity use the integrated series for g and g′ through degree 100. For norm at most 2 the tail after factoring out z¹⁰¹ is below 1/S by the factorial denominators. Use w′ = −g′w².
4. Each of the three sample polynomials at τ = 0, +ρ, −ρ has differential residual at most 10⁻⁸⁷ on each step in local time. The voltage check in mV also bounds the scaled residual. Endpoint mismatch is at most 10⁻⁹³. Each integrated current is checked by coefficient integration with its radius and one rounding unit per coefficient, within 10⁻⁸⁴ per step.

## Linear inverse with a free current

Freeze the linearization at the central polynomial and T0. On one step write Y′ = A(s)Y with A = dᵢ Df including the constant-current column and zero last row. `transition` uses 1/W = 10⁻⁴² and degree L = 40. The coefficient norm summed across each row is at most 3, including truncation and rounding. Thus any forward substep has propagator norm at most exp(3) < 27. In the differential residual of each fundamental solution column, orders below L cost at most L(L+1)/(2W) for division before differentiation. Higher orders sum all discarded products. Coefficient uncertainty multiplies the column norm componentwise. The factor 27 and five columns then give a matrix step error ≤ 10⁻²⁶.

`linear_bounds` accumulates all forward products, each starting at the identity. The computed norm is at most 12000. With H the largest true product norm, each step introduces a defect at most 12000 × 10⁻²⁶ + 5/W. Transporting these defects through the true products gives

    H ≤ 12000 + 450 H (12000 × 10⁻²⁶ + 5/W).

Hence H < 12001 and product errors are below 10⁻¹⁵. The shooting matrix B has columns for the three initial gates and J in the final minus initial four-state residual. The computed B has positive determinant and inverse norm below 6 by rational cofactors. The product error preserves both nonsingularity and determinant sign along the straight homotopy.

For a sharper periodic inverse, apply one arbitrary four-vector impulse just after step j, for every j. Include the final step to model boundary error. The program constructs the response using the approximate inverse, propagates it and tests the end discrepancy. The initial voltage variation is zero. Use the sum of impulse norms as the data norm and the largest node norm, including the current, for the response. The computed response operator has norm below 1000. Identify the final node with the initial one, charging the measured discrepancy to the last impulse. The right inverse defect is at most

    450 (1000 × 10⁻²⁶ + 4/W) + 10⁻²³ < 10⁻¹⁹.

The Neumann series therefore bounds the true inverse by 1001. A forcing dᵢ bᵢ(s) gives total impulse norm at most 27 T0 ‖b‖ ≤ 540 ‖b‖. Extending between nodes costs at most 27 times the node bound plus 27 ‖b‖. We can use K = 15000000 for forcing and B₀ = 28000 for endpoint mismatch.

## Validated continuation and fold test

Interpolate the sample paths and currents quadratically in τ, calling the result P. The coefficient checks give ‖P₁‖ ≤ 2 and ‖P₂‖ ≤ 10. The constant path has −14 < u < 99, gate moduli below 1 and 6 < J < 6.5. In its complex max ball of radius 0.02 the scaled field is holomorphic and bounded by 400. In fact the gate moduli are at most 1.02 and |Im u| ≤ 2. The real part of g exceeds 0.03 by integrating over v ∈ [0,0.1] alone, using cos(0.2) > 0.9, exp(−1) > 1/3 and positivity over the remaining interval. The β_h denominator has real part above 1. Substitution in the equations gives the field bound. On the inner radius 0.01 Cauchy estimates give ‖Df‖ ≤ 40000 and, by polarization, ‖D²f‖ ≤ 4 × 400 / 0.01².

On |τ| ≤ 1/200 the interpolant moves by at most 0.01025, so (1+τ/T0) f(P) is bounded by 500. Normalize each differential defect by dᵢ > 0.001. Only the field term contributes powers above degree two. On |τ| ≤ ρ its Taylor tail costs at most 500 z³/(1−z) with z = 200ρ. The three Lagrange basis functions have absolute sum at most 4 there. Subtracting the interpolation of the tail therefore gives the total bounds

    differential defect ≤ 4 × 10⁻⁸⁴ + 5 × 500 z³/(1−z)
    endpoint mismatch ≤ 4 × 10⁻⁹³.

Use the frozen periodic inverse to correct P, with fixed initial voltage, on a closed sup-norm ball of radius ε = 5 × 10⁻⁷⁰. The derivative perturbation is at most

    (4 × 400 / 0.01²)(2ρ + 10ρ² + ε) + 40000 ρ/19 < η = 10⁻²¹.

This includes the time rescaling. The correction map solves the frozen linear periodic problem with the negative defect plus nonlinear remainder, carrying the opposite boundary mismatch. Its radius bound is K times the differential bound plus Kηε plus B₀ times the mismatch bound. The program verifies strict inclusion and Kη < 1/2. The unique correction is holomorphic on the open disk by uniform convergence of the iterates, real on the real axis. In particular the periodic family exists and its linearization with current free remains invertible.

Write the interpolated current J₀ + sτ + cτ². Cauchy's estimates give |J′(T0)| ≤ a = |s| + ε/ρ and

    m = 2c − 8ε/ρ² ≤ J″(T) ≤ 2c + 8ε/ρ² = M

on |τ| ≤ ρ/2. The enclosures lie strictly between 0.0953285619 and 0.0953285621. The scalar Krawczyk check after eliminating the periodic equations is

    10a + max(|1 − 10m|, |1 − 10M|) ρ/2 < ρ/2.

It gives a unique stationary point with |T* − T0| ≤ a/m. At τ = 0 use the original sample defect directly. The pointwise correction is at most E = (K × 10⁻⁸⁴ + B₀ × 10⁻⁹³)/(1−Kη). Strong convexity bounds the decrease to the minimum by a²/(2m), so

    J₀ − E − a²/(2m) ≤ J* ≤ J₀ + E.

The last line of the program rounds these bounds outwards. Both ends of the half-radius interval lie more than 10⁻⁶⁰ in current above the minimum, by the lower curvature bound. Thus two local cycles exist for every 0 < Δ ≤ 10⁻⁶⁰. This small guaranteed interval only describes the proof neighborhood.

## Least period, nondegeneracy and stability

On every central step, bound the voltage by the line segment from its constant term to the sum of its constant and linear terms, inflated by the remaining coefficient sum. If this can approach 40 mV within 0.01 mV, require a strictly negative local derivative below −0.01 except on the first and last steps, where it must exceed 0.01. The derivative test uses the first coefficient and the full differentiated tail. These margins persist for the true trajectories. The voltage changes by less than 10⁻²⁵ mV from the central path by the interpolation and correction bounds. Its local derivative changes by less than 10⁻¹⁹ mV by dᵢ < 1, the field derivative bound, the time rescaling and the central residual. Periodicity and the fixed initial voltage give exactly one upward crossing per period. Thus this is the first upward return.

For the shooting residual F(y,J,T) in the four states, y denotes the three initial gates. Invertibility of [F_y F_J] gives rank three of F_y and transversality in J. At the minimum F_T = −F_y y′. Hence [F_y F_T] has a one-dimensional kernel spanned by (y′,1). Twice differentiating and projecting along a nonzero left null vector ℓ gives the quadratic term ℓ D²F[(y′,1),(y′,1)] = −ℓ F_J J″ ≠ 0 at fixed J. Eliminating time through the transverse section carries this simple kernel and nonzero projected coefficients to the section fixed-point equations. This proves the fold conditions once the unit multiplier is simple on the section.

For clarity, control the monodromy on the whole real half interval. The initial value inverse with fixed initial data has norm at most 27(12001 × 540 + 1) for normalized forcing. The unperturbed extended fundamental solution from time zero has sup norm at most 27 × 12001. Applying the same η bound by a geometric series gives true norm below 400000, including current variations. The terminal matrix differs from the computed one by at most

    10⁻¹⁵ + 12001 × 540 × η × 400000 < 10⁻⁸.

This keeps det[F_y F_J] positive by the inverse bound 6. Let A be the true four-state monodromy, σ = tr(A) − 2 and p = ((tr A)² − tr(A²))/2 − 1 − 2σ. The computed matrix has norm below 130 and both scalar tests below 10⁻⁹ in absolute value. Trace error is below 4 × 10⁻⁸, squared-matrix trace error below 4 × 261 × 10⁻⁸. Consequently |σ|, |p| < 0.001.

Autonomy gives a time multiplier 1. The remaining three multipliers of the return map Π have polynomial

    λ³ − (1+σ)λ² + (σ+p)λ − det A.

The divergence is below −0.3 from the positive conductances and rates, hence 0 < det A < exp(−5.7) < 0.01 by Liouville's formula. On |λ| = 1/2 the difference from λ²(λ−1) is below 0.001/4 + 0.002/2 + 0.01 < 1/8. Rouché's theorem puts exactly two roots inside that circle. The third is real and above 1/2 since the polynomial is negative at 1/2. At the fold the section kernel gives a multiplier 1, now necessarily simple. Along the family,

    −J′(T) det[F_y F_J] = det[F_y F_T] = (du/dt)/100 det(I − DΠ).

The first identity follows by differentiation, the second by moving the time column first and eliminating the voltage row. Thus the third root is below 1 on the shorter branch and above 1 on the longer branch. The first cycle is orbitally asymptotically stable and the other is unstable.

For a coexisting resting state, `rest` sets each gate to α/(α+β). The voltage velocity has opposite signs at 3.8828 and 3.8832 mV for every J in [6.2603, 6.2604], using monotonicity in J. On the entire voltage bracket the polynomial balls enclose the Jacobian evaluated at the equilibrium gates. The characteristic polynomial is obtained by expanding along the three diagonal gate entries and the three reciprocal voltage-gate pairs. For monic quartic coefficients a₁ through a₄ in descending order the test proves positivity of a₁, H₂ = a₁a₂−a₃, H₃ = H₂a₃−a₁²a₄ and a₄. This gives stability by Routh–Hurwitz.

## Passing from samples to charge derivatives

For each channel integrate its signed current along P over the normalized mesh, including the factor wᵢ(T0+τ) in each step. On |τ| ≤ 1/200 each integral is bounded by 10⁶ using |u| < 102, gate moduli ≤ 1.02 and |T| < 21. The same interpolation tail estimate applies. On the smaller disk the true trajectory correction contributes at most 10⁹ε by differentiating those products in scaled coordinates. For the quadratic charge interpolant q + bτ + dτ² formed from the computed integrals, the uniform error is at most

    E_Q = 10⁹ε + 5 × 10⁶ z³/(1−z) + 4 × 450 × 10⁻⁸⁴ < 10⁻⁶⁰.

Writing D = a/m, the error in q as an estimate of Q* is at most E_Q + D(|b| + D|d|). The error in b as an estimate of Q′(T*) is at most 2E_Q/ρ + 2D|d| by Cauchy's estimate. The program verifies the tabulated values and strict negativity, then checks the bounds for C = −Q′(T*) √(2/J″(T*)) by rational squaring. The expansion follows by inverting the analytic current function on the two sides of its quadratic minimum. As a separate consistency test, each sample satisfies the integrated voltage balance Q_K + Q_L − Q_Na = JT within 10⁻⁸⁰.

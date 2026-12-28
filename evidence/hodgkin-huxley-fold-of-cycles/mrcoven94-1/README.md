# A certified local fold of firing cycles at the 1952 Hodgkin–Huxley constants

This is a computer-assisted proof for independent review. At leak reversal 10.613 mV the fold current, in µA/cm², belongs to

    [6.260321274513722572174476265528493568279575958036240027635624396173595688123611525971281287857383136096908289423732248509721979005701146212119345073331897,
     6.260321274513722572174476265528493568279575958036240027635624396173595688123611525971281287857383136096908289423732248509721979005701146212119345073331898].

The enclosure has width 10⁻¹⁵³. The period is approximately 19.89524071252 ms. In a phase-fixed neighborhood there is a unique fold. The two nearby cycles occur on the higher-current side. The one with shorter period is orbitally asymptotically stable, the other unstable. In particular we prove coexistence with stable rest for 0 < J − J_LPC ≤ 10⁻¹⁰⁷.

The independent equilibrium calculation gives a subcritical Hopf point with current

    [9.775437995393126332513613338565747000997036289907048966007666179275675303218413539569531214388331828533547853306576257203665813262392668498141580121999399250599201610033,
     9.775437995393126332513613338565747000997036289907048966007666179275675303218413539569531214388331828533547853306576257203665813262392668498141580121999399250599201610034].

The separation J_H1 − J_LPC in the same units is

    [3.515116720879403760339137073037253432717460331870808938372041783102079615094802013598249926530948692436639563882844008693943834256691522286022235048667501,
     3.515116720879403760339137073037253432717460331870808938372041783102079615094802013598249926530948692436639563882844008693943834256691522286022235048667502].

We prove stability of the resting branch from J = 6 up to J_H1, excluding J_H1. The separation is the distance between bifurcation currents. Existence and stability of a firing cycle at every intervening current would require an additional continuation argument. We make no global claim about firing or other attractors. All precision refers to the exact mathematical constants.

## Reproduction and provenance

Run `python3 -I run.py` with Python 3.12 and mpmath 1.3.0. The first JSON line gives the period, curvature, return-map coefficients, Hopf data and separation. The second gives the sole claim. A failed test raises an exception. Both the finite checks and the estimates below are part of the proof.

Credit to [dhirabhishek-1, PR #388](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/388) for the earlier enclosure and the period-parametrized proof strategy, and [gmarisi-1, PR #379](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/379) for the earlier fold work. We used the supplied description of #388, including its approximate period, and its interval for comparison. This implementation independently generates and validates its own shooting data. It uses adaptive Taylor degrees, a unit-circle residual test across the removable singularities and bounds on every consecutive product of transition matrices. Neither previous enclosure enters any proof test.

The thirteen integers at scale 10¹⁹⁰ are guesses for the period and three four-vectors giving the initial gates and current as a quadratic in period offset. They were obtained by numerical shooting, correcting the endpoint mismatch at neighboring periods and moving the center toward the stationary current. Their provenance and the convergence of this search are immaterial to verification. Only the Hopf voltage guess uses noninterval `mp` arithmetic in the checker. It is rebracketed by sign tests.

## Equations and coordinates

Use milliseconds, millivolts and depolarization from rest, at 6.3 °C. In the order u,m,h,n the equations are

    u' = J + 120 m³ h (115 − u) − 36 n⁴ (u + 12) − 0.3 (u − 10.613)
    y' = α_y − (α_y + β_y)y,    y = m,h,n
    α_m = r((25 − u)/10)        β_m = 4 exp(−u/18)
    α_h = 0.07 exp(−u/20)       β_h = 1/(1 + exp((30 − u)/10))
    α_n = r((10 − u)/10)/10     β_n = exp(−u/80)/8
    r(z) = z/(exp(z) − 1),      r(0) = 1.

The orbit polynomials use u in mV. For all operator estimates take x = (u/100,m,h,n), with field f in these coordinates, adjoining J as a fifth coordinate of zero velocity. Use the maximum norm and its row-sum operator norm. Fix u(0)=0 at an upward crossing. The unknowns for prescribed T are the three initial gates and J.

## Arithmetic and local residuals

Every exponential used in verification is enclosed by `exponential`. Divide its argument by 16, check modulus at most one, use degree 240 with tail bounded by 2/241! by a geometric majorant, then square four times. Interval arithmetic uses outward-rounded mpmath.iv, with 212 decimal digits except for step initialization at b+50 bits. The large convolutions use exact integers and explicit uniform error radii. All decimal output bounds are checked after scaling by the appropriate power of ten.

Use the 246 positive integer weights from `mesh`, summing to 19895. Local time v runs from 0 to 1 with duration dᵢ(T) = T weightᵢ/19895. Set ρ = 10⁻⁵². The three samples have periods T₀, T₀ ± ρ. At each sample write τ for the local error unit, 10⁻¹⁸¹ centrally and 10⁻¹⁵⁵ on either side. In `step` each polynomial has integer coefficients divided by S = 2ᵇ. Extra bits at some steps protect candidate generation. In all cases 1/S ≤ 10⁻¹⁰ τ, verified by the test on `tol`. Durations are floored at this scale for generating the polynomials only.

Here and in the variational calculation the sum of absolute coefficients bounds the supremum on the closed complex unit disk. For a product `tail` adds all |aᵢ bⱼ| with i+j ≥ N by suffix sums. The degree N ≤ 300 of the state is selected adaptively. All used products have their tails checked against τ. The last state coefficients and the last coefficient of v u′ are below τ/10000. These are finite polynomial checks. No convergence of a numerically guessed Taylor series is needed.

1. The six exponential polynomials (including constant shifts and prefactors) have degree N−1. Each initial error is ≤ 2/S. For a polynomial e with shift removed, the differential equation is e′ = −u′e/c, c ≥ 10. Through power N−2 the recurrence costs at most Σ k/S in residual. Higher powers cost at most (τ + |N u_N|)/10, using the product with v u′ and accounting for the shift. Thus the residual is below τ. Along each radius the propagator has modulus at most exp(3/10) < 2 because the coefficient sum of v u′ is below 3. The exponential error is below 3τ.
2. The denominator polynomials E,G,R represent exp((25−u)/10)−1, exp((10−u)/10)−1, and 1+exp((30−u)/10). On the unit circle each has modulus at least its largest coefficient modulus less the sum of the others, tested above 1/150. Thus the exact denominators there exceed 1/200 in modulus. For A,K,H the quotient recurrences enforce the product identities with right sides (25−u)/10, (10−u)/100 and 1. The low-order residual costs at most 200N/S, the tail at most τ plus |u_N|. Replacing the denominator costs at most 200 × 3τ. Each quotient error is below 2 × 10⁵ τ on the circle. The same holds inside by the maximum modulus principle. Indeed |Im u| ≤ 3, so the only possible zeros for the first two denominators occur at the removable points. The third has no zeros. This is why the gap test may use a dominant nonconstant coefficient.
3. Each truncated product has error at most τ + N/S < 2τ relative to its polynomial inputs. The gate polynomials have norm below one. Hence m²,m³,m³h,n²,n⁴ have errors at most 2,4,6,2,6 times τ respectively, using the two-factor difference for n⁴ and allowing the 2τ product bound to absorb the negligible second-order excess (each actual product cost is ≤ 1.001τ). Voltage factors have norm below 200 and omit only u_N at the last power. The voltage product errors after multiplication by 120 and 36 total below 3 × 10⁵ τ. The gate field errors are below 10⁶ τ by the rate bounds and product test. Flooring the field sums and integrating coefficients costs at most (3N + N(N+1)/2)/S per component. Replacing the floored duration by the true one costs less than 10⁷/S, using the same field bounds and the tested polynomial norms. Thus in local time the scaled defect ‖X′−dᵢ f(X,J)‖ is below 10⁷ τ.
4. Each internal jump caused by dropping guard bits is below one base unit (2⁻⁶⁴⁰ or 2⁻⁵⁵²). The rounded final state misses the initial state by less than τ. Thus the sum of jumps plus boundary defect is below 2τ. The initial section is exact. Every central duration exceeds 1/100, so the sup norm of the defect divided by central duration, plus the summed discrete errors, is at most (100 × 10⁷ + 2)τ.

## Inverse of the periodic linear problem

Freeze the coefficient on each central step at dᵢ Df(X₀,J₀), including the J column and a zero fifth row. Write dᵢ for the central duration. The first four rows may have added forcing dᵢ bᵢ(v). Also allow arbitrary four-component jumps at the mesh nodes and a prescribed final-minus-initial difference. Current is a single unknown constant. Initial voltage variation is zero.

`P` stores 40 coefficients and a uniform remainder in units of 1/W, W = 2¹⁵⁰. For conversion `pol` includes all discarded coefficients, one unit per retained coefficient and slack for the central rate errors, each below 1/W. Products charge the convolution tail, both input errors including their product, and one unit per retained term plus one for rounding the radius. Division by a positive integer uses the same rounding allowance. In `rate_deriv`, for a rate a = r(z)/s with s = 1 or 10,

    10 (exp(z)−1) da/du = a + (z−1)/s.

A polynomial guess for 10 da/du is checked by this identity. The residual times 200 bounds its error by the same circle argument. All other Jacobian entries follow by differentiation, multiplying the voltage column of the gate rows by 100 and dividing the gate and current columns of the voltage row by 100.

On each step `variation` encloses the duration-scaled matrix. Let Lᵢ bound its maximum row sum. Forward propagation on any part of the real step costs at most gᵢ = 3^ceil(Lᵢ) by Gronwall. Compute a degree-40 polynomial matrix Φ with Φ(0)=I. For Φ′ minus the matrix times Φ, low-degree recurrence rounding costs at most 5 × 40²/W per row. Higher product coefficients are charged by `tail`, and each input radius by the corresponding full polynomial norm. The resulting residual bound times gᵢ bounds the endpoint matrix error by variation of constants. The tests establish error below 10⁻³², gᵢ ≤ 243 and Σ gᵢ dᵢ < 1000, since T₀/19895 < 1/990.

`linear_bounds` forms every consecutive product of these 5 by 5 matrices, rounding each entry by less than 1/W after each matrix multiplication. The computed norms are below 40000 for all products, 15000 for prefixes and 400 for suffixes. To include cumulative errors let Pmax be the largest true product norm including identity. By propagating the step residuals, each product error is at most

    Pmax × 246 (40000 × 10⁻³² + 5/W) = Pmax × ratio.

Hence Pmax ≤ 40000/(1−ratio) < 40001 and every error is below 10⁻²⁰. True prefix and suffix norms are below 15001 and 401.

Let M denote the first four rows of the full transition, with column five representing current sensitivity. The shooting matrix B consists of columns 2 through 5 of M minus the corresponding columns of the first four rows of I₅. Entrywise intervals of radius 10⁻¹⁶ about the computed M give det B > 0 and ‖B⁻¹‖ < 220 by interval cofactor expansion. These tests include the true frozen matrix.

For data norm one (maximum forcing plus summed jump and boundary norms), the sum of the induced node impulses and boundary discrepancy is at most 1000. Transport them to the end with norm at most 401, then solve for the three initial gates and current using B. This determines a unique solution. Propagate from the start using the prefix bound and add the responses to intermediate impulses. On each step also include local forcing. The resulting sup norm bound, including current, is

    243 ((15001 × 220 × 401 + 40001) × 1000 + 1) < K = 10¹⁵.

This estimate applies to complex data and piecewise continuous forcing.

## Analytic continuation and fold enclosure

Interpolate the three samples quadratically in t = T−T₀, including the current. Work in the sup norm on the product of continuous paths on closed individual steps, retaining both values at joints. `orbit` compares coefficients after exact alignment to a common power of two. It checks bounds 1.2 and 2 on the scaled linear and quadratic coefficients of the interpolant X(t), including current. For the current specifically the linear coefficient has modulus below 10⁻⁸⁰ and the quadratic coefficient lies in (0.04,0.05).

At real local times the central voltage is in (−15,100), the gate moduli are below one, and 6 < J₀ < 7. On complex balls of radius 0.02 about points within 2ρ of this path, f is holomorphic with norm below 400. Indeed |Im u| < 2.01 and the voltage factors are bounded by 132.01 and 114.01, with gate moduli below 1.021. For the two removable rates,

    Re ∫₀¹ exp(sz) ds ≥ cos(0.201) (1−exp(−9.21))/9.21 > 0.1.

The logistic denominator has real part at least one. Direct substitution now gives the field bound. Cauchy's estimates on lines and polarization of the second derivative yield ‖Df‖ ≤ 20000 and ‖D²f‖ ≤ 4 × 400 / 0.02².

For |t| ≤ 0.01 the interpolant varies by at most 0.0122. In its normalized differential residual only (1+t/T₀) f(X(t)) contributes powers above two. This term is bounded by 500 on that disk. On |t| ≤ ρ its tail above degree two costs at most

    A = 500 (100ρ)³ / (1−100ρ).

The three Lagrange basis functions at nodes 0, ±1 in t/ρ have modulus sum at most four on the unit disk. Thus the residual data norm on |t| ≤ ρ is bounded by four times the largest sample bound plus 5A, accounting for both the tail and its interpolation. Jumps and boundary data are quadratic exactly.

Apply the frozen inverse to cancel this residual and the nonlinear remainder. On the correction ball of radius

    ε = K [4 (100 × 10⁷ + 2) 10⁻¹⁵⁵ + 5A] / (1−Kη),    η = 10⁻⁴³,

the corrected path is within 2ρ of the central one, since ε < 10⁻¹³⁰. The derivative difference in normalized forcing is bounded by

    (4 × 400 / 0.02²) 2ρ + 20000ρ/19 < η.

The map sends this closed ball into itself with Lipschitz constant Kη < 1/2. The fixed point cancels the jumps as well as the continuous and boundary residuals. It is unique locally, holomorphic in the open period disk by uniform convergence of iterates, and real on the real diameter. At t=0 the sharper correction bound is E = K (100 × 10⁷ + 2) 10⁻¹⁸¹ / (1−Kη), using just the central defect.

For the actual current function J(T), Cauchy on the correction gives

    |J′(T₀)| ≤ a = 10⁻⁸⁰ + ε/ρ,
    m = 0.08 − 8ε/ρ² ≤ J″(T) ≤ 0.10 + 8ε/ρ² = M₂

on the real half-radius interval for the second bound. `enclose_fold` checks m > 0 and

    10a + max(|1−10m|, |1−10M₂|) ρ/2 < ρ/2.

Thus T ↦ T − 10J′(T) contracts that interval into itself. Its unique fixed point T∗ is a strict minimum. This is the scalar interval Newton test after elimination of the orbit and its first period derivative. Integrating the lower curvature bound and completing the square gives the enclosure used for output,

    J₀ − E − a²/(2m) ≤ J(T∗) ≤ J₀ + E.

The test a < mρ/8 places T∗ within ρ/8 of T₀. Both half-radius endpoints are at least 3ρ/8 from T∗. Each exceeds the minimum in current by at least m(3ρ/8)²/2 > 10⁻¹⁰⁷.

## Return map, transversality and stability

The same box around M covers the true variational transition at every real period in the half-radius interval. The change of normalized coefficient is at most η. For identity initial data the sup norm Z of the true augmented fundamental matrix satisfies

    Z ≤ 243 (15001 + 40001 × 1000 η Z + η Z).

Thus Z < 10⁷. The endpoint perturbation from the frozen transition is at most 40001 × 1000 η × 10⁷. Adding the frozen product error still gives less than 10⁻¹⁶. In particular the sign and inverse tests for B hold throughout this family.

`geometry` checks that the central voltage increases with local derivative above 0.1 on the first and last steps. On each other step either its modulus exceeds 0.01, its derivative is below −0.1, or its derivative exceeds 0.1 with the left endpoint positive above 0.01 or right endpoint negative below −0.01. These strict tests imply the same signs on the true paths. The displacement is at most 200ρ mV and the change of local derivative is below 10⁻³⁰ mV by the field, derivative, duration and central residual bounds. Hence this is a first upward return and its period is primitive.

Write F(y,J,T) for final minus initial scaled state from initial voltage zero and initial gates y. Then B = [F_y F_J] is invertible. Differentiating F = 0 along the family at T∗ gives F_y y′ + F_T = 0. Consequently [F_y F_T] has rank three with kernel generated by k = (y′,1). For any nonzero left null row l,

    l F_J ≠ 0,     l D²_(y,T)F[k,k] = −(l F_J) J″(T∗) ≠ 0.

These are the parameter and quadratic tests. The enlarged system F = 0, B w = −F_T, w_J = 0 reduces locally to J′(T) = 0 by the two invertible B blocks. This proves local uniqueness of the phase-fixed fold. The nonzero voltage component of F_T permits elimination of time by the section condition. Equivalently the reduced derivative is the Schur complement of the voltage-time entry. Its cokernel lifts to l by annihilating F_T, so terms from differentiating the eliminated time drop out of the projected derivatives. The two nonvanishing tests therefore hold for the return map as well.

Write A for the four-state monodromy and P for the section derivative. Autonomy gives A f = f at the initial point. In a basis starting with f and completed by section vectors, the diagonal blocks of A are 1 and P, since projecting along f removes the return-time variation. At the fold P has a unit multiplier by the rank defect. Moreover

    (A−I)(0,y′) = −f.

The second unit multiplier belongs to a Jordan chain. The full unit multiplier has geometric multiplicity one, as follows also from the rank of F_y and the tangent direction transverse to the section.

For all these orbits the trace checks give

    σ = tr A − 2,     |σ| < 0.02,
    p = ((tr A)² − tr(A²))/2 − 1 − 2σ,     |p| < 0.01.

The characteristic polynomial of P is z³ − (1+σ)z² + (σ+p)z − det A. Each gate is strictly between zero and one on a periodic solution by the sign of its equation at extrema. The divergence is at most −0.3. Hence 0 < det A ≤ exp(−0.3T) < 1/200 by Liouville's formula (the degree-seven exponential sum at 5.7 exceeds 200). On |z| = 1/2 the difference from z²(z−1) has modulus below 0.02/4 + 0.03/2 + 1/200 < 1/8. Rouché's theorem puts two roots strictly inside that circle. The third is real and above 1/2 by the sign at 1/2. In particular at T∗ the unit multiplier of P is simple, and the full algebraic multiplicity is exactly two.

For positive scaled voltage velocity v at return,

    v det(I−P) = det[F_y F_T] = −J′(T) det B.

The first equality follows by moving the time column to the front and eliminating the voltage row, with the sign from three swaps canceled by changing P−I to I−P. The second follows by differentiating along the family. The two small roots contribute a positive factor to det(I−P). Since det B > 0, the remaining root is below one on the shorter-period side and above one on the longer-period side. This proves the stability assertions.

### Normalization of the return-map coefficients

Use the gates on the section as coordinates and write Π for first return. At the fold let q = y′(T∗) and choose the left eigenvector w of P with w q = 1. Here q is nonzero by the Jordan-chain identity. This fixes the scale and sign of the center coordinate. For Π minus identity the current and quadratic coefficients are

    c = w Π_J,      b = w D²_yΠ[q,q]/2.

Twice differentiating the fixed point identity gives 2b + c J″ = 0. Let λ(T) be the simple multiplier through one. Eigenvalue differentiation gives λ′ = w P′ q = 2b because J′ = 0 at the fold. The other two multipliers have sum σ and product p there. Differentiate the determinant identity above at T∗ to obtain

    R = det B / (v (1−σ+p)),     c = −R,     b = R J″ / 2.

The velocity enclosure uses the exact section u = 0 and a 2ρ neighborhood of the central initial gates and current. The verified output gives −18.6921138 ≤ c ≤ −18.6921137 and 0.8909461 ≤ b ≤ 0.8909462. The output for J″ uses twice the sampled quadratic coefficient with error 8ε/ρ² and gives [0.095328561980551318, 0.095328561980551319]. The period diagnostic uses |T∗−T₀| ≤ a/m.

## Resting branch and subcritical Hopf

Here use unscaled voltage. At fixed u set the equilibrium gates to α/(α+β) and obtain J(u) from zero voltage velocity. `Jet` uses ordinary power-series coefficients in voltage through degree three. The differentiated jets used for Jacobian entries are needed only through degree one. If the Jacobian has diagonal −a,−b,−c,−d and products x,y,z of opposite off-diagonal entries linking voltage to the gates, its characteristic polynomial is

    (s+a)(s+b)(s+c)(s+d) − x(s+c)(s+d) − y(s+b)(s+d) − z(s+b)(s+c).

Denote its coefficients by 1,a₁,a₂,a₃,a₄. Set H₂ = a₁a₂−a₃ and H₃ = H₂a₃−a₁²a₄. The checker brackets a zero of H₃ by opposite signs at adjacent multiples of 10⁻¹⁷⁵. On that box it proves H₃′ < 0 and J′ > 0. A finite subdivision from u = 3 to the right endpoint checks J′ > 0, all aᵢ > 0, H₂ > 0, and on every box either H₃ > 0 or H₃′ < 0. Every zero there must therefore cross strictly downward. There is only one and H₃ is positive before it. Since J(3) < 6, the Routh–Hurwitz criterion proves the stated resting stability range.

At H₃ = 0 the polynomial factors as (s²+ω²)(s²+a₁s+H₂/a₁), with ω² = a₃/a₁. The second factor is strictly stable, so the imaginary pair is simple. The checker verifies the square root enclosure by squaring both endpoints. For a nearby factorization ((s−α)²+ν²)(s²+bs+c), differentiation at α = 0 gives

    ∂H₃/∂α = −2b ((ν²−c)²+b²ν²) < 0.

The other partial derivatives vanish there. Thus dα/dJ > 0.

Finally let A be the equilibrium Jacobian, B and C the second and third derivatives of the field. Use a right eigenvector q for iω with voltage component one, and a left row l for iω, using bilinear row-column multiplication. The gate rows or columns give the other components by division by iω plus the corresponding gate rate sum. The first Lyapunov coefficient convention here is

    h20 = (2iω I−A)⁻¹ B(q,q),    h11 = (−A)⁻¹ B(q,conj q)
    G = C(q,q,conj q) + B(conj q,h20) + 2 B(q,h11)
    l₁ = Re(l G / (l q)) / (2ω).

The arrowhead linear systems are solved by exact elimination in complex interval arithmetic. `directional` computes the degree-k coefficient of f(X+sv) for k = 2,3. Polarization takes mixed finite differences of those homogeneous polynomials, so the factorials cancel. In particular the cubic difference uses the three directions q,q,conj q. The interval test gives 0.01479 < l₁ < 0.01480. With the positive crossing this proves a subcritical Hopf. The diagnostic separation uses outward interval subtraction before decimal rounding.

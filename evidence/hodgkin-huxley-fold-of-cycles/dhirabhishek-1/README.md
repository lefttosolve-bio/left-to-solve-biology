# A local fold of firing cycles in the 1952 Hodgkin–Huxley equations

**Candidate computer-assisted proof for independent review.** The enclosed current is
**[6.26032127451372257217447626552849356827957595803624002737, 6.26032127451372257217447626552849356827957595803624002775] µA/cm²** at leak reversal 10.613 mV.
The period is about 19.89524071 ms. Locally the two cycles occur on the higher-current side.
The shorter-period cycle is orbitally asymptotically stable. The longer-period one is unstable. A stable resting equilibrium coexists with the stable cycle. This is a local statement.
It does not prove global continuation to a Hopf point, exclude remote cycles, or establish any clinical conclusion.

Run `python3 -I run.py` with Python 3.12. Only the standard library is needed.
A failed inequality raises an exception. The final line is the enclosure. The proof consists of the finite checks **and** the estimates below.
The shooting seeds can be regarded as arbitrary integers. They came from shooting with prescribed period, solving for three gates and current, and locating a stationary value of the current. No convergence assumption about that search enters the certificate.

## Model and choice of parameter

Use the depolarization convention, 6.3 °C, milliseconds and millivolts.
Write x = (u/100,m,h,n) and use the max norm throughout, with its induced row-sum matrix norm.
The field f for x is given by the following equations, dividing the voltage equation by 100 after evaluation.

    u' = J - 120 m³ h (u-115) - 36 n⁴ (u+12) - 0.3 (u-10.613)
    y' = α_y(1-y) - β_y y
    α_m = 1/g((25-u)/10)        β_m = 4 exp(-u/18)
    α_h = 0.07 exp(-u/20)       β_h = 1/(1+exp((30-u)/10))
    α_n = 0.1/g((10-u)/10)      β_n = exp(-u/80)/8
    g(z) = ∫₀¹ exp(vz) dv

The removable singularities of the two rates are filled in by g(0)=1.
The program uses the equivalent unscaled equations for checking orbit defects and scaled derivatives for the variational problem.

Fix the phase by u(0)=0 on an upward crossing. Prescribe the period T and solve simultaneously for the initial gates and constant J. The phase-fixed periodic linear problem below is invertible **with J free**. Thus the extra fold equation reduces to J′(T)=0. This eliminates the orbit and tangent equations from the extended system before the scalar Krawczyk test. It avoids computing eigenvalues near a double root by floating point arithmetic.

## What the integer computations enclose

There are 338 steps of lengths dᵢ(T)=T times the positive integer weights in `parts` divided by 19895. Local time v runs from 0 to 1. Write T₀=t/Q and ρ=H/Q, where 0.99 × 10⁻²² < ρ ≤ 10⁻²². For T₀ and T₀ ± ρ, `path` generates degree-80 polynomials on each step. The next polynomial starts at the exact sum of the preceding coefficients. All generated coefficients and input data are integers divided by Q. Decimal exponentials only generate candidates.

The polynomial ball class P uses S = 2²⁸⁸. Its radius bounds the sum of absolute coefficient errors, including all omitted powers, in units of 1/S. This norm is submultiplicative and bounds the uniform norm on the unit disk.

* Multiplication charges both input errors, all dropped coefficients and one unit per retained coefficient. Quotients are certified by their residual divided by the constant-term modulus less the norm of all other terms and uncertainty. This is the geometric-series inverse bound. Conversion from Q charges one unit per coefficient. Since S divides Q, flooring a step length first at Q and then at S is equivalent to flooring at S.
* For exp(x), the constant term uses the degree-180 Taylor sum on |x₀| ≤ 10. Horner rounding contributes at most exp(10) units and the Taylor error is below one unit. For the central polynomial exponent, the computed polynomial a satisfies a′−x′a with low-degree error at most k units in degree k−1 by the recurrence. The remaining product tail is summed explicitly. Variation of constants along a radial segment costs at most exp(2) < 9 because the nonconstant part of x has norm below 1. Equivalently use the coefficient norm of exp(x−x₀) and its inverse and integrate termwise. The extra exponent ball of radius b < 0.01 costs a relative error of at most 2b.
* Away from zero the two formulas g=(exp(z)−1)/z and g′=(exp(z)−g)/z use validated divisions. Near zero the code evaluates the degree-75 series for g and its derivative by Horner recurrence. For norm at most 1 each tail is below 1/S, by summing from 1/77! and 76/77! respectively.

`check_sample` checks every component of X′−dᵢ f(X,J) below 10⁻⁷⁵ in local time at each sample. The boundary defect is below 10⁻⁶⁵. The section is exact. The checks on u use millivolts, hence also imply the scaled bounds.

## Linear inverse and propagation bounds

Freeze the differential operator at the central polynomial X₀ and J₀=q[3]/Q, using dᵢ=dᵢ(T₀). On a step its homogeneous equation is

    Z′ = dᵢ Df(X₀,J₀) Z

with Z including a fifth coordinate for current, whose derivative is zero. For the forced problem the first four coordinates have an added dᵢ bᵢ(v). The boundary data are the four differences between final and initial states. The initial voltage variation is fixed to zero.

`variation` computes a degree-32 local fundamental matrix in units of 1/W, W=2¹²⁰. It bounds the integral of the coefficient matrix norm by L (after scaling out W) and any forward substep propagator by gᵢ=3^ceil(L). In each entry the differential residual in degrees 0 through 31 from recurrence rounding costs at most (1+⋯+32)/W. Higher product terms are bounded by absolute convolution tails, together with the entire discarded coefficient-matrix ball times the polynomial norm. Multiplying this residual bound by gᵢ gives the endpoint error by variation of constants. Each computed matrix Aᵢ has error below 10⁻²⁶, gᵢ ≤ 27 and Σ gᵢ dᵢ < 163. Using local matrices and a separate global linear solve avoids repeated interval wrapping.

Here are details of the discrete inverse test in `bounds`. Use the sum of block max norms for forcing impulses and the maximum block norm for the solution at mesh nodes. One block is a four-vector. Treat a constant current variation as one unknown shared across all steps. The square periodic system has four unknowns at the start (three gates and current) and four more at every subsequent node. There is a four-vector equation for each step and one for the boundary. Apply a unit matrix impulse separately in every block, including the boundary. For each impulse, construct a trial initial value by a bordered shooting solve and propagate it. The quality of the initial guess is irrelevant because all residuals are bounded.

* The computed periodic response has norm below 500. Its terminal boundary error is below 10⁻²⁹. Each local equation has error at most 4/W + 500 × 10⁻²⁶ from the four output columns and matrix enclosure. The sum over all steps plus boundary error is below 10⁻¹⁸. The Neumann series therefore gives an inverse of norm below 501.
* For the initial value problem, omit current variation, prescribe the four initial values and use the same impulse calculation. The computed responses have norm below 20000 at all nodes, below 160 at the endpoint and below 9000 throughout the mesh for the initial impulse alone. The same residual estimate with 20000 gives a sum below 10⁻¹⁸. Thus the true bounds are 20001, 161 and 9001. The initial impulse endpoint differs from the computed monodromy M by less than 10⁻¹⁶, since 161 × 338 × (4/W + 20000 × 10⁻²⁶) < 10⁻¹⁶.

Local forcing contributes endpoint impulses of total norm at most 163 ‖b‖. Between nodes local propagation costs at most 27, and max dᵢ < 1. The continuous periodic inverse therefore has bound K=27(501 × 163 + 1) for forcing and 27 × 501 for the boundary error. This reasoning also works over the complex numbers.

## Validated continuation in the period

Put τ=T−T₀. Interpolate the three piecewise polynomials and their currents quadratically at 0, ±ρ to form P(τ) in scaled coordinates, including current. The bounds in `interpolation` give ‖P₁‖ ≤ 1.2 and ‖P₂‖ ≤ 2 for its linear and quadratic coefficients. Hence for |τ| ≤ 0.01 it differs from P₀ by at most 0.0122.

The central path has −15 < u < 100, gate moduli below 1 and 6 < J₀ < 7. In a complex max ball of radius 0.02 around it the scaled field is holomorphic and bounded by 400. Indeed |Im u| ≤ 2, |u−115| ≤ 132, |u+12| ≤ 114, gate moduli ≤ 1.02. The scaled voltage bound follows by substitution. For the two g arguments, Re z ≥ −9.2 and |Im z| ≤ 0.2, so Re g(z) ≥ cos(0.2)(1−exp(−9.2))/9.2 > 0.1. The logistic denominator has real part at least one. Substitution bounds every gate equation by 100. These estimates also hold on a radius-0.02 ball about any point within 1.3 × 10⁻²² of the center with the field bound 400, by the slack in the inequalities (one can use 2.01, 132.01, 114.01, 1.021, −9.21 and 0.201 instead). Directional Cauchy estimates and polarization give ‖Df‖ ≤ 20000 and ‖D²f‖ ≤ 4 × 400 / 0.02² there. For the latter use the second directional derivative bound 2 × 400 / 0.02² and the polarization identity with directions v±w.

Divide each ODE defect by its central dᵢ > 1/110. The derivative of the interpolant in local time is quadratic in τ. Only (1+τ/T₀) f(P(τ)) contributes terms of degree ≥3. Its modulus is at most 500 on |τ|=0.01, so the series tail on |τ| ≤ ρ is bounded by 500(100ρ)³/(1−100ρ). On |z|=|τ/ρ| ≤ 1, the three Lagrange basis polynomials 1−z² and z(z±1)/2 have moduli bounded by 2, 1, and 1. Thus interpolation of the three sampled residuals costs at most 4 times their maximum. The remainder costs at most 5 times the series tail, including its interpolated values. This gives a normalized residual below 2.6 × 10⁻⁵⁷ and boundary error below 4 × 10⁻⁶⁵.

Apply the frozen periodic inverse to the negative residual and nonlinear remainder to iterate a correction in the sup norm on continuous paths with constant current. The section is imposed exactly. For a correction of norm at most ε=10⁻⁵⁰, the distance from P₀ is below 1.3 × 10⁻²². The derivative difference in the normalized forcing is at most

    4 × 400 × 2500 × 1.3 × 10⁻²² + 20000 ρ/19 < 10⁻¹⁵ = η.

The image radius is at most K (2.6 × 10⁻⁵⁷ + η ε) + 27 × 501 × 4 × 10⁻⁶⁵ < ε, with contraction factor Kη < 1/2. The fixed point is holomorphic inside the disk by uniform convergence of the analytic iterates and is real for real τ. The true bordered linear problem is invertible by the same perturbation bound. This proves a local analytic family and encloses its current J(T) to ε about the quadratic interpolant.

## Fold test by block elimination

Let the shooting equations be F(y,J,T)=0, where y is the three initial gates, with initial voltage fixed at zero. Write B = [F_y F_J]. Its invertibility follows from the periodic inverse just proved, by solving the variational equation from its initial value. The extended fold equations are F=0, B w = −F_T, w_J=0. The first two blocks have invertible diagonal B in the unknowns (y,J) and w. Eliminating them leaves the scalar equation J′(T)=0.

For the interpolating current let P₁,J = (r[-1]−s[-1])/(2H) be its exact linear coefficient. The code checks |P₁,J| < 10⁻²⁶ and 0.04 < quadratic coefficient < 0.05. Cauchy on the correction gives

    |J′(T₀)| ≤ a = |P₁,J| + ε/ρ,
    0.08 − b ≤ J″(T) ≤ 0.10 + b,   b = 8ε/ρ²,   |τ| ≤ ρ/2, τ real.

With preconditioner 10 the reduced Krawczyk radius about T₀ is bounded by
10a + max(|1−10(0.08−b)|, |1−10(0.10+b)|) ρ/2 < ρ/2.
Thus there is a unique critical point in this interval, with positive curvature. The current enclosure uses two refinements.

1. At τ=0 the interpolation passes through the central numerical sample exactly. The initial correction step uses just its differential defect and its boundary mismatch. The same contraction gives the sharper pointwise bound

       |J(T₀) − J₀| ≤ E = (110 K × 10⁻⁷⁵ + 27 × 501 × 10⁻⁶⁵)/(1−Kη).

2. Write m = 0.08−b > 0. The proved minimum T* is inside the interval where this lower curvature bound holds. Integrating the bound twice gives J(T₀+τ) ≥ J(T₀) + J′(T₀)τ + mτ²/2. Completing the square bounds the decrease at T* by a²/(2m). Hence

       J₀ − E − a²/(2m) ≤ J(T*) ≤ J₀ + E.

The program evaluates these expressions in rational arithmetic and rounds outward on a grid with spacing 10⁻⁵⁶. The resulting width is 3.8 × 10⁻⁵⁵ µA/cm². It describes mathematical precision at the stated exact constants. The physical parameters do not have that experimental precision.

For clarity about nondegeneracy, F_y has rank three and F_J is outside its range. At the stationary point F_T lies in that range. Thus [F_y F_T] has a one-dimensional kernel generated by (y′,1). Projection of the second derivative of F along that kernel onto a nonzero left null vector gives minus the projection of F_J times J″, which is nonzero. The section is transverse by `geometry`. The central first and last steps have local voltage derivatives above 0.1 mV per step. All intervening steps either stay away from zero by 0.01 mV, stay positive by the stated derivative check, or have voltage derivatives below −0.1. These strict margins persist because the path shifts by less than 1.3 × 10⁻²² in scaled coordinates, and local derivative errors are below 10⁻¹² mV by the field bounds and the central defect. Thus this is a first return. Eliminating the return time using the voltage row gives the Poincaré fixed point equations, preserving the rank defect, transversality in current and nonvanishing projected quadratic term. Equivalently, the eliminated row has nonzero time derivative, and second derivatives from the change of coordinates lie in the range killed by the left null vector.

## Stability at the fold

The actual variational equation differs from the central one by at most η in normalized forcing. Starting with the identity and zero current variation, its path norm is below 250000 because 27(9001 + 20001 × 163 η × 250000) < 250000. This follows by the linear fixed point estimate, or by moving the norm term to the left. Its endpoint differs from M by less than 10⁻¹⁶ + 161 × 163 η × 250000 < 10⁻⁵.

Autonomy supplies a unit Floquet multiplier. The singular Poincaré fixed point derivative supplies another, counting algebraic multiplicities. Write σ and p for the sum and product of the remaining pair. For monodromy A,

    σ = tr A − 2
    p = ((tr A)² − tr(A²))/2 − 1 − 2σ.

At the approximate M, the code checks |σ| < 0.02, |p| < 0.01 and ‖M‖ < 80. The trace perturbation is below 4 × 10⁻⁵ and that of the squared matrix trace below 4 × 161 × 10⁻⁵. Substitution gives |σ| < 0.021 and |p| < 0.014. Both remaining multipliers lie inside the unit circle since |σ|+|p| < 1. In particular the section multiplier 1 is simple. The nonzero projected derivatives above are therefore the two saddle-node conditions for a map. On the one-dimensional center manifold the fixed point equation has leading terms c ΔJ + d ξ² with cd nonzero, and the center multiplier moves to opposite sides of 1 on the two branches. The other multipliers remain strictly inside the disk. Positive J″ places both branches on the higher-current side.

## Which cycle is stable?

Use the real half-disk diameter |τ| ≤ ρ/2. All estimates of the inverse and the monodromy perturbation above apply uniformly here because they used the larger disk. In particular the perturbation estimate compares the actual monodromy to the **same** numerical M for each T. Two further tests determine stability throughout the interval.

**1. Orientation of the bordered problem.** For the boundary impulse in `bounds`, C in `orientation` (after division by W) approximates the inverse of the frozen bordered shooting matrix with columns ordered m, h, n, J. Indeed, the initial voltage increment is fixed at zero and the boundary row is final minus initial state. The residual estimate above bounds the error in this initial block by 501 × 10⁻¹⁸. The code tests det C > 0 using exact integer arithmetic. It constructs R with ‖R‖ < 50 and ‖RC−I‖ < 1/2, including a 4/W rounding allowance. Thus ‖C⁻¹‖ < 100. The straight path from C to the frozen inverse stays nonsingular by the Neumann bound. The sign remains positive on passing from the frozen problem to any true orbit here, since the straight interpolation of the variational coefficients changes the continuous operator by a perturbation with inverse product norm at most Kη < 1. Therefore det B > 0 for the entire real family.

**2. Separation of the section multipliers.** Away from the fold use σ and p as the two trace expressions above, even though only one unit multiplier is then guaranteed. Removing that multiplier gives the characteristic polynomial of the section derivative DΠ,

    z³ − (1 + σ)z² + (σ + p)z − D,

where D is the determinant of the full monodromy. Every real periodic gate is strictly between 0 and 1, by evaluating its differential equation at its extrema. The divergence is at most −0.3 because all conductances and gate rates are positive. Liouville's formula gives 0 < D ≤ exp(−0.3 T) < 1/200. The code checks T > 19 and a lower bound for exp(5.7) by a partial sum. On |z|=1/2 the difference from z²(z−1) has modulus at most

    0.021/4 + (0.021 + 0.014)/2 + 1/200 < 1/8.

Rouché's theorem places exactly two roots inside this circle. At z=1/2 the polynomial is negative, so the remaining root is real and greater than 1/2. Its location relative to 1 is determined by the sign of det(I−DΠ).

Differentiate the shooting equation along the family and take determinants. Writing v for the positive scaled voltage velocity at the return, one obtains

    −J′(T) det B = det[F_y, F_T] = v det(I−DΠ).

For the last equality move the time column to the front by three swaps and eliminate the voltage row. The remaining block is DΠ−I in dimension three. The two minus signs cancel. The smaller-period branch has J′ < 0, so its remaining multiplier is below 1, giving orbital asymptotic stability. On the larger-period branch it is above 1.

**Size of the certified neighborhood.** The bound a < mρ/8 gives |T*−T₀| < ρ/8 by the mean value theorem. Each endpoint of the half-radius interval lies at least 3ρ/8 from the minimum. Thus its current exceeds the minimum by at least m(3ρ/8)²/2 > 10⁻⁴⁷. For every 0 < J−J(T*) ≤ 10⁻⁴⁷ there are two distinct cycles in this family, one on each side of the minimum. The period bounds give 50.263 < 1000/T < 50.264 Hz. The width above is intentionally local. It gives no estimate for the full range of bistability.

## Stable equilibrium

For each fixed voltage u set each gate to α/(α+β), and denote the resulting voltage velocity by V(u,J). The checks at (3,6) and (5,6.5) give V(3,6)>0 and V(5,6.5)<0. Because V is increasing in current, the intermediate value theorem gives an equilibrium with voltage between 3 and 5 mV for every J in [6,6.5].

For stability, `test_rest` splits the voltage interval into four closed subintervals. On each, u is an affine polynomial of an auxiliary variable in [−1,1]. Arithmetic in P bounds the whole interval and `low` subtracts all nonconstant terms and the remainder in absolute value. Evaluate the fixed-current Jacobian at the equilibrium gates. Its entries are independent of J at fixed voltage and gates. If its diagonal is (−a,−b,−c,−d) and x,y,z are the products of opposite off-diagonal entries linking the voltage to the three gates, its characteristic polynomial is

    (s+a)(s+b)(s+c)(s+d) − x(s+c)(s+d) − y(s+b)(s+d) − z(s+b)(s+c).

For coefficients 1,a₁,a₂,a₃,a₄ in descending order, the checker proves positivity of a₁, H₂ = a₁a₂−a₃, H₃ = H₂a₃−a₁²a₄ and a₄. The fourth Hurwitz determinant is a₄H₃. The Routh–Hurwitz criterion gives strict stability. This equilibrium coexists with the stable firing cycle on the small current interval established above.

## Relationship to other work

[PR #379](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/379) reports an overlapping fold enclosure. Our earlier independent computation was rounded to 12 decimal places. Seeing that submission motivated the pointwise and curvature refinements above. The arithmetic here uses no bound or seed from that PR. The program uses only the Python standard library. The primary claim is the local fold. The additional stability checks use the same interval arithmetic.

## Context

* [Problem and verification contract](https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles)
* [Hendrick's model conventions and previous numerical location](https://github.com/ChaseHendrick/hh-dynamics)
* [Hodgkin and Huxley, 1952](https://doi.org/10.1113/jphysiol.1952.sp004764)

The interval pertains only to the specified mathematical model. Independent review of the bounds and implementation is still required.

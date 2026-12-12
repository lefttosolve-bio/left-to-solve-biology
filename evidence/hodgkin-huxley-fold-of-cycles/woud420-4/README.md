# Validated Hodgkin–Huxley folds and global equilibrium diagram

The fold proof from [PR #122](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/122) is replayed after a new check of the equilibrium diagram across all real applied currents. The last line gives the original certified fold interval, as required by the problem contract.

## Global equilibrium certificate

At the 1952 parameters and \(E_l=10.613\) mV, the space-clamped Hodgkin–Huxley equations have exactly one equilibrium for every real applied current. The equilibrium is locally asymptotically stable below the lower Hopf or above the upper Hopf. It has two eigenvalues with positive real part in between. The two Hopf bifurcations are the only imaginary-axis crossings on this equilibrium branch.

The lower Hopf is subcritical and lies in [9.775437994, 9.775437997] µA/cm².
The upper Hopf is supercritical and lies in [154.522433664, 154.522433668] µA/cm².
Stable small-amplitude periodic orbits therefore exist for currents just below the upper Hopf. The sandbox checker verifies both Hopf brackets and the signs of their Lyapunov coefficients.

Hendrick proved both Hopf bifurcations and verified equilibrium uniqueness and the stability classification for a bounded current range. This independent replay extends equilibrium uniqueness and stability to the entire real line via analytic bounds on both voltage tails. [Hendrick's preprint and verifier](https://doi.org/10.5281/zenodo.23096223) · [Earlier bifurcation analysis](https://pi.math.cornell.edu/~gucken/PDF/hh_twist.pdf)

## Compact voltage interval

At an equilibrium each gate equals \(\alpha/(\alpha+\beta)\). Substituting the three gate values into the voltage equation gives the steady current \(J(u)\). Validated interval Taylor arithmetic verifies \(J'(u)>0\) on the full compact interval \([-40,115]\) mV.

Let \(p(z)=z^4+c_1z^3+c_2z^2+c_3z+c_4\) be the equilibrium characteristic polynomial and set
\[
D_2=c_1c_2-c_3,\qquad D_3=D_2c_3-c_1^2c_4.
\]
The fourth Routh–Hurwitz minor is \(c_4 D_3\). The checker verifies that the coefficients \(c_1,c_3,c_4\) stay positive everywhere on the compact interval. If \(p\) has a nonzero imaginary-axis root, the imaginary part forces \(\omega^2=c_3/c_1\), and the real part then gives \(D_3=0\). A root at zero would require \(c_4=0\).

The only zeros of \(D_3\) are isolated in \([5.25,5.5]\) and \([21.75,22.25]\) mV. The sign of \(D_3'\) is strictly negative on the first band and strictly positive on the second. At each zero, \(c_2,D_2>0\) and \(p\) factors into \(z^2+\omega^2\) and a strictly stable quadratic, giving a simple imaginary pair. Since \(D_3\) vanishes whenever the pair lies on the imaginary axis, its nonzero voltage derivative implies that the pair's real part crosses transversally. The signs of the Routh–Hurwitz minors give stability on the two outer bands. The number of unstable roots is constant between the two crossings and is two immediately after the lower one. Exact interval evaluations of the multilinear Hopf coefficient give the two criticality signs.

## Analytic voltage tails

Write the equilibrium Jacobian in arrowhead form, with voltage diagonal entry \(a\le-0.3\), voltage-to-gate coefficients \(d_i x_i'(u)\), voltage row coefficients \(b_i=\partial f_u/\partial x_i\), and gate diagonals \(-d_i=-(\alpha_i+\beta_i)\). If it had an eigenvalue \(\lambda\) with \(\operatorname{Re}\lambda\ge0\), elimination of the gate coordinates would give
\[
\lambda=a+\sum_i\frac{b_i d_i x_i'}{\lambda+d_i},\qquad
\operatorname{Re}\lambda \le -0.3+\sum_i\max(0,b_i x_i').
\]
The same positive feedback bound gives \(J'(u)=-a-\sum_i b_i x_i' >0\) if it is less than \(0.3\).

The activation rates are reciprocal integrals. Consequently \(0<(\log\alpha_m)',(\log\alpha_n)'<1/10\), \(m',n'>0\), \(m'\le 7m/45\), and \(n'\le9n/80\). Also \(h'<0\), with \(-h'\le3h/20\) from the logarithmic derivatives of its two rates.

For \(y=-u\ge40\), the positive feedback is at most \(56(y+115)m^3+(81/5)(y-12)n^4\). From \(e^z-1\ge e^z/2\) at the relevant arguments, the activation gates satisfy
\[
m\le\tfrac12 z_m e^{-z_m-y/18},\qquad
n\le\tfrac85 z_n e^{-z_n-y/80},\qquad
(z_m,z_n)=((25+y)/10,(10+y)/10).
\]
Substitute these bounds into the feedback terms. Each resulting expression is decreasing for \(y\ge40\), as verified by the logarithmic derivative bounds at 40. The degree-eleven Taylor lower bounds for the exponentials give total feedback below \(0.001\) at that endpoint.

For \(u\ge115\), the only positive feedback can come from the \(h\) gate. Here \(h\le (7/50)e^{-u/20}\), since \(\beta_h\ge1/2\). The feedback is bounded above by \((63/25)(u-115)e^{-u/20}\), whose maximum occurs at \(u=135\). The rational exponential lower bound gives feedback below \(0.062\). The two tail bounds also give a positive uniform lower bound on \(J'\) outside the compact interval, so \(J(u)\) tends to the corresponding infinities.


## Fold certificate

The fold current at `E_l = 10.613 mV` lies in
`[6.26032127450, 6.26032127453] μA/cm²`. The checker encloses a nondegenerate
fold of periodic orbits near `T = 19.89524071 ms`, proves that the
current opens upward along the local branch, and puts the two other
section multipliers strictly inside the unit disk.

The vector field uses the depolarizing-voltage convention
`g_Na = 120`, `g_K = 36`, `g_l = 0.3`, `E_Na = 115`,
`E_K = -12`, and `C = 1`, with the six 1952 rate functions. The
state is `x = (u/100, m, n, h)`. Only the voltage coordinate is
rescaled. The embedded dyadic shooting seed came from floating-point
DOP853, using the equations and Jacobian in
[Hendrick's numerical research code](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e).
Every validation below treats those centers as arbitrary numerical
guesses. The checker uses only the standard library and NumPy.

## Shooting and the fold equations

Use a fixed auxiliary time interval of length 20, divided into 1460
exact dyadic steps. On this interval the vector field is
`x' = (T/20) f(x,J)`. The total physical time is therefore `T`.
Fix the initial voltage at the section and its derivative with
respect to `T` at zero.

The extended variables `v_i` are the period tangents at the
shooting nodes at a fold, where `dJ/dT = 0`. The checker integrates
both `x` and `v` on each step, with
`v' = f/20 + (T/20) f_x v`. It enforces cyclic matching of both
vectors. In terms of the state-only matching residual `F(z,J,T)`,
where `z` omits the fixed phase coordinate, the extended system is
`H = (F, F_z v + F_T)`. The first tangent coordinate at the section
is omitted from the unknowns.

For a radius `2^-34` around the shooting centers, the checker
constructs a numerical block preconditioner `R` and verifies the
interval bounds `q = ||I - R H'(box)||_∞ < 1` and
`||R H(center)||_∞ + q radius < radius`. All row sums and products
used in this test are outward-rounded. Thus
`y -> y - R H(y)` maps the closed box strictly into itself and
contracts there. The bound below one also proves invertibility of
`R` and of the enclosed Jacobians. The root's current coordinate
is enclosed more tightly by the current row of the same identity.
If `r = R H(center)` and the uniform contraction is bounded by `q`,
the displacement has norm at most `||r||_∞/(1-q)`. The current
coordinate's error is at most `|r_J| + q ||r||_∞/(1-q)`. The code
compares its resulting outward bounds against the decimal claim
using exact rational arithmetic.

## Remainder bounds and arithmetic

The stepper generates Taylor coefficients through degree 16 by formal
power-series arithmetic. It computes the period tangent, the Jacobian
with respect to the shooting variables, and the mixed derivatives by
the product and chain rules on interval-valued coefficients. The
removable rate singularities use
`psi(w) = 1/E(w)` with
`E(w) = integral from 0 to 1 of exp(t w) dt`.
The Taylor coefficients of `E` are increasing as functions of the
real center, so endpoint evaluation encloses each one. For
`|w| >= 1` the checker uses the recurrence from integration by parts.
For `|w| < 1` it uses the integrated exponential series, with a
deterministic enclosure of its tail. The exponential itself is
evaluated on a scaled argument of magnitude at most `1 + 2^-20`.
The Taylor error after degree 19 there is below `4/20!`.
Additional terms are included before adding that error bound and
squaring to restore the original argument.

On every step the full trajectory, including `v`, is first trapped
in a rough box `Y`. The enclosure of the degree-16 Taylor polynomial
for all times in `[0,h]`, plus the degree-17 coefficient evaluated over
`Y` times `[0,h^17]`, must lie strictly inside `Y`. Taylor's
remainder and a first-exit argument justify the enclosure. The
endpoint uses the same remainder with the fixed step length. For
the derivative enclosure, the derivative of the degree-17 coefficient
is multiplied by a bound for the flow derivative at intermediate
times. With `G` the extended vector field and the parameters
carried as constant coordinates, the bound is
`exp(h sup_Y ||D G||_∞)` by Grönwall's inequality.

Each elementary interval operation takes its outward endpoint
using binary64 round-to-nearest followed by `nextafter`.
All model constants are exact integers or outward-rounded rational
constants. The interval dot products use an explicitly rounded
pairwise sum. Floating-point matrix multiplication and linear
solves propose the preconditioners and the variational centers.
The residual and contraction checks validate these separately.

## Least period, curvature and stability

The full-step enclosures identify a single connected arc, across the
periodic endpoint, on which upward section crossings are possible.
The voltage derivative is strictly positive on that arc. All other
segments either miss the section or have strictly negative voltage
derivative where a crossing is possible. Thus the orbit crosses the
section upward once and the return after `T` has least period `T`.

A separate contraction bound certifies the invertibility of
`F_(z,J)`, so the periodic solutions locally form a branch
`(z(T),J(T))`. The tangent matching gives `J'(T)=0`.
Differentiating the matching equations twice yields
`F_(z,J) (z'',J'') = -F''[(v,0,1),(v,0,1)]`.
The mixed derivative of the second block of `H` supplies the right
side. The checker encloses this solve and verifies `J'' > 0`.

At the periodic root, the period tangent is nonzero and is tangent
to the fixed voltage section. If `M` is the state monodromy, the
tangent matching gives `v_0 = M v_0 + f(x_0,J)`, so the section
return derivative has multiplier 1. The checker obtains an
interval enclosure of `M` by validating the entire forward
variational solve. A block lower-triangular preconditioner bounds
both its residual and the error in its derivative, which controls
interval wrapping. Projecting along the vector field onto the
section gives the return-map derivative. After removal of the exact
unit root, its monic quadratic factor obeys
`|linear coefficient| + |constant coefficient| < 1`.
Thus both remaining multipliers have modulus less than one, and
the multiplier 1 is simple.

Invertibility of `F_(z,J)` gives transversality in `J) for the
section return fixed point. Projecting the twice-differentiated
fixed-point equation onto the left unit eigenspace then gives a
nonzero quadratic fold coefficient, since the current derivative
along the branch vanishes and `J'' > 0`. These are the
nondegeneracy conditions of a saddle-node of cycles. Locally there
are two branches above the fold current, with one attracting
cycle and one saddle cycle.

The result addresses the local fold and its current enclosure. It
does not determine global periodic-orbit structure.

## Provenance

The floating-point location and the use of validated Taylor flow
bounds for this vector field originate with
[Chase Hendrick's Hodgkin–Huxley study](https://doi.org/10.5281/zenodo.23096223).
The validated fixed-time multiple-shooting fold system and the
interval checks here are implemented in this submission.

This is the refined version of desk candidate #544. It uses a finer
mesh and a coordinate-specific residual bound. An independent
return-map method in
[PR #116](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/116)
reports a compatible current interval. This certificate uses
fixed-time shooting and verifies a narrower current enclosure.


## Both unstable-cycle switchbacks

The same checker also validates the two unstable-cycle folds described numerically by Rinzel and Miller and by Guckenheimer and Oliva. The lower switchback lies in [7.84234711629, 7.84234712125] µA/cm², with least period [16.71355, 16.71405] ms. The upper switchback lies in [7.91778549324, 7.91778550006] µA/cm², with least period [20.7070, 20.7076] ms. These are additional results in the same exact 1952 field at E_l = 10.613 mV. [Rinzel and Miller](https://doi.org/10.1016/0025-5564(80)90109-1) · [Guckenheimer and Oliva](https://doi.org/10.1137/S1111111101394040)

For an additional fold, solve the fixed-period shooting equations with current unknown. The checker validates a sequence of overlapping tubes, shares the root in each overlap, and establishes opposite current slopes at the endpoints. The additional lower branch is strictly convex in period and the additional upper branch is strictly concave. A curvature bound and the endpoint current intervals enclose each stationary current. The first and last time segments comprise the only possible arc of return to the initial state, with positive section voltage velocity, proving the least period at each fold.

If p(λ)=λ³+aλ²+bλ+c is the transverse return polynomial, Cramer's rule in the oriented shooting system gives sign p(1)=sign J'(T). The implementation determines the orientation from exact integer products representing the binary64 reference matrices. The strict interval contraction preserves that sign in each actual tube. At the stationary current, p(1)=0. The exterior-cube trace and Liouville's formula give b>1+2|c| and 0<−c<1. Then p'(1)=1−b−2c<0, so the neutral multiplier is simple and the other two multipliers lie in (0,1) and (1,∞). The invertible fixed-period shooting derivative gives parameter transversality in the section return equation, and the nonzero curvature gives the nonzero quadratic coefficient. The different signs of p(1) on the two local branches give one and two unstable transverse multipliers.

The embedded inputs are finite shooting and predictor guesses. The decoder restores fixed-point dyadic state coordinates from three integer differences along each trajectory and preserves the binary64 current and period parameters. The checker verifies the shooting and variational inequalities independently of how those proposals were generated. No external data is used. The last line still reports the requested current interval for the primary fold near 6.26032127.

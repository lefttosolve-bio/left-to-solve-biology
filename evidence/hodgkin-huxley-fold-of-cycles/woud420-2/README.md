# A validated fold of periodic orbits in the 1952 Hodgkin–Huxley model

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

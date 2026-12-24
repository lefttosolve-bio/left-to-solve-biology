# 17 certified limit cycles for planar quartic Kolmogorov systems (H_K(4) >= 17)

## Claim

For degree 4, that is

    dx/dt = x p(x, y),   dy/dt = y q(x, y),   p and q cubic,

`run.py` certifies a configuration of weak foci in the open quadrant {x > 0, y > 0} with orders 10 at E1 and 7 at E2 and a full-rank 17-parameter unfolding. By the Bautin argument below, quartic Kolmogorov systems with rational coefficients and at least 17 hyperbolic limit cycles in the open quadrant exist, so H_K(4) >= 17.

The published bound is H_K(4) >= 13 (Carvalho, da Cruz and Gouveia, arXiv 2304.05111, 2023, quoted by Gasull and Santana, arXiv 2510.11705, 2025). The best open claim is 16, from PR #349 by brightburrow, with an (8, 8) bi-focus. This result goes one step beyond PR #349 and uses its method and code.

What this does not do: like PR #349, it does not write down one explicit rational system with 17 cycles. It certifies the unperturbed configuration, a unique point in an explicit box of radius 10^-40 around a rational centre, together with the rank condition. The rational systems then come from the unfolding, from persistence of hyperbolic cycles and from density of the rationals. Nothing is claimed for degree 3 or degree 5.

## What is new compared with PR #349

PR #349 fixes E1 = (1, 1), p6 = 1 and y2 = 2. The only continuous symmetries of the Kolmogorov class are the scalings x -> a x and y -> b y and a constant change of time scale. E1 = (1, 1) and p6 = 1 already use all three, so fixing y2 = 2 removes a genuine parameter. With y2 free the family has 20 - 3 = 17 parameters: the trace unfoldings dp1 and dq2, the coordinates x2 and y2 of the second focus, and the 13 coefficients p3, p4, p5, p7, p8, p9, q3, ..., q9. Then the 14 conditions of PR #349 (L_1 = ... = L_7 = 0 at both foci) define a curve, and so does every other split of 14 focal conditions between the two foci. A point on one of these curves where one more focal value vanishes satisfies 15 conditions in the 15 coordinates of z, and with the two traces that makes 17 conditions in 17 parameters. The point certified here has orders (10, 7): L_1 = ... = L_9 = 0 at E1 and L_1 = ... = L_6 = 0 at E2.

## How the point was found (not part of the certificate)

The curve of (8, 8) systems through the PR #349 centre was followed first, both ways, by pseudo-arclength continuation in double precision. On it L_8(E1) stays positive and L_8(E2) stays negative, and each end runs into a near-centre where L_8 and L_9 at one focus shrink together, so it holds no 17-cycle point. From the PR #349 centre itself, the search then walked on the surface L_1 = ... = L_7 = 0 at E1 and L_1 = ... = L_6 = 0 at E2, along the gradient of L_8(E1), until L_8(E1) changed sign. That put it on the curve with orders (9, 7), that is L_1 = ... = L_8 = 0 at E1 and L_1 = ... = L_6 = 0 at E2, which was followed with L_9 at E1, L_7 at E2 and the field trace at the other interior antisaddles watched. At arc length 3.373 along it, L_9(E1) changed sign while L_10(E1) stayed near 6.9e-7 and L_7(E2) near -21.8, so this zero is not a centre. The point was located by bisection along the curve, solved as the square system of 15 equations for orders (10, 7) in double precision, and polished by Newton's method in 480-bit fixed-point arithmetic to a residual below 1e-123. Before any search, the same pipeline reproduced PR #349: the double-precision evaluator gives its L_8 values to 7 significant digits (the system is ill-conditioned, so double precision can do no better), and `run.py` in the PR #349 configuration (y2 = 2 fixed, orders (8, 8)) reproduces its enclosures, its contraction bound 2.340e-17 and its result 16.

## The certified configuration

- E1 = (1, 1) and E2 = (x2, y2) with x2 in [0.333005430032610, 0.333005430032611] and y2 in [2.916756907919864, 2.916756907919865].
- det J(E1) in [3.653917400475, 3.653917400476] and det J(E2) in [0.226419611692, 0.226419611693], so both are foci or centres.
- L_10(E1) in [+6.906290250472e-07, +6.906290253917e-07] and L_7(E2) in [-2.183778720297e+01, -2.183778720296e+01], so neither is a centre.
- The unknowns are x2, y2, p3, p4, p5, p7, p8, p9, q3, q4, q5, q6, q7, q8, q9. The centre z0 in `run.py` is the polished point rounded to 70 decimals.

## What run.py checks

All arithmetic is outward-rounded dyadic fixed point with PREC = 400 fractional bits on Python integers. No floating-point value takes part in any decision. Only the standard library is used.

1. Self-tests of the interval and forward-AD primitives, and of the focal value recursion on two exact systems: the Lotka-Volterra centre (L_1 = ... = L_9 = 0) and a quartic perturbation with L_1 = 3/4 exactly.
2. On the box B = z0 + [-10^-40, 10^-40]^15: the foci lie in the open quadrant, pairwise more than 2 rho apart in the sup norm and more than 2 rho from both axes, with rho = 1/8. The chart factors x2 - 1, y2 - 1 and y2 - x2 have a strict sign, so the closed-form chart is defined on the whole box.
3. Identities on the box: p and q vanish at each of E1 and E2, the field trace x p_x + y q_y vanishes there, the shifted Taylor expansion agrees with direct evaluation at two test points, the linear canonicalisation T J T^-1 = [[0, -w], [w, 0]] holds, and every resonant term of the recursion is real (imaginary parts at most 1.722e-16).
4. Krawczyk: F(z) = (L_1, ..., L_9 at E1 and L_1, ..., L_6 at E2) has an interval Jacobian over the box from forward AD, checked bit for bit against the plain interval values, and a dyadic preconditioner R. In exact integer comparisons, q = ||I - R DF(B)|| <= 1.397e-10 < 1 and ||R F(z0)|| + q 10^-40 < 10^-40 with ||R F(z0)|| <= 4.905e-71. So F has exactly one zero z* in B, and DF(z*) is invertible.
5. The next focal values L_10(E1) and L_7(E2) have a strict sign on the whole box.
6. The trace block det d(alpha1, alpha2)/d(dp1, dq2) = (y2 - x2)/4 lies in [0.645937869471, 0.645937869472], away from 0.

## Why this gives 17 cycles

Take the 17 parameters mu = (dp1, dq2, z), where dp1 and dq2 shift p1 and q2 while E1 and E2 stay equilibria. Then tr J(E1) = dp1 + dq2 and tr J(E2) = x2 dp1 + y2 dq2, which do not depend on z when dp1 = dq2 = 0. Let alpha_k be half the trace at E_k, and let v_j^(k) be the coefficients of the displacement map on a transversal ray at E_k. Then v_1^(k) is a positive multiple of alpha_k to first order, and on the zero-trace slice v_(2m+1)^(k) is a positive multiple of L_m^(k) modulo the ideal generated by the earlier ones. At mu* = (0, 0, z*) all of alpha_k and L_1, ..., L_(k-1) vanish, so the Jacobian of the 17 leading displacement coefficients with respect to mu is block lower triangular. Its determinant is a nonzero multiple of (y2 - x2) det DF(z*), which is nonzero by checks 4 and 6. The map is therefore a local diffeomorphism. Holding the coefficients at E2 at zero, perturb those at E1 one at a time from the highest down, with alternating signs and decreasing sizes, which creates 10 hyperbolic cycles in the disc around E1. A smaller perturbation of the E2 coefficients then keeps those cycles and creates 7 more around E2. The discs are disjoint and lie in the open quadrant, so the cycles are distinct. Hyperbolic cycles persist under small perturbations of the 20 coefficients, so rational systems with the same 17 cycles exist. This is the argument of PR #349 with one more parameter.

## Error analysis

The only approximations are the fixed-point roundings, and every one of them is outward, so each printed interval contains the exact value of its quantity for every point of the box. The box contains the unique zero z*, so the strict signs of the next focal values and of the trace block hold at z* itself. The Krawczyk inclusion uses the interval Jacobian over the whole box, not at a point. Margins: the contraction bound 1.397e-10 is far below 1, the ratio (||R F(z0)|| + q Delta)/Delta is at most 1.397e-10, and the enclosures of the next focal values above are many orders of magnitude narrower than their distance from 0.

## Independent cross-checks (not part of the evidence)

Two separate scripts, sharing no code with `run.py` or with each other, checked the centre in `run.py`. Both rebuild p and q from it by exact rational elimination and find, exactly, that E1 and E2 are equilibria with zero field trace.

The first integrates the flow itself, so it uses no Lyapunov function at all. At each focus it follows the orbit through (x0 + s, y0) once around the focus, with a Taylor series method of order 70 in 140-digit decimal arithmetic, for s = 0.02/2^j with j = 0, ..., 16, and measures the displacement d(s) = P(s) - s of the return map on the ray {y = y0, x > x0}. The local exponent log2(d(s)/d(s/2)) tends to 21.00 at E1 and to 15.00 at E2. That is 2m + 1 for the orders m = 10 and m = 7, and a lower nonzero focal value would show up as a smaller exponent. At the smallest amplitudes a floor d(s) = c3 s^3 takes over, with |c3| about 1.2e-69 at E1 and 9.0e-68 at E2, which is the size expected from the lower focal values at a centre rounded to 70 digits. Richardson extrapolation of d(s)/s^(2m+1) above that floor gives 7.036781204e-05 at E1 and -232.79188741152 at E2. The values predicted from the enclosures that `run.py` prints, pi L_m c^m with c = -a01 b10/w^2, where a01 = x0 p_y and b10 = y0 q_x at the focus and w^2 = det J (on the ray, c s^2 is the quadratic part of the Lyapunov function in `run.py`), are 7.036781207e-05 to 7.036781210e-05 at E1 and -232.7918874115164 to -232.7918874114098 at E2. They agree to 6e-10 and 3e-13 relative. On the PR #349 centre the same script finds the exponent 17 at both foci and matches its two L_8 values to 7e-13 relative.

The second computes focal values with a real Cartesian Lyapunov function in another linear frame (X = v instead of X = u), in 160-digit decimal arithmetic. Its lower values are at most 3.1e-71 at E1 and 1.8e-66 at E2. Its next values, +1.5065744487668e-13 at E1 and -2.7290986461204e-06 at E2, equal L_m/(2 k^m) with k = -b10/a01 (4.3254 at E1 and 8.7734 at E2), which is the change of frame, to all printed digits. A central-difference Jacobian of the 15 conditions has determinant 6.851443e-71 and condition number 1.118e+17, well within what 160 digits resolve.

## Run time

`run.py` takes 9.8 s on one core with at most 16 MB of memory. It has 31127 bytes.

## Credits

- PR #349 by brightburrow (evidence folder brightburrow-1): the interval and forward-AD arithmetic, the focal value recursion and its benchmarks, the dyadic preconditioner, the integer Krawczyk test and the Bautin argument are taken from its `run.py` and README. Its (8, 8) witness is the starting point of the continuation. The changes here are the free y2, configurable focal orders, an optional third focus, and merging the plain-interval and forward-AD copies of the recursion into one generic function.
- PR #134 by AkiRA-COM-FP (evidence folder AkiRA-COM-FP-1): its notes report that the single-focus routes it tried stall at rank 12, and point to two-focus configurations. That observation guided PR #349 and this work.
- The desk notes of jerry102039 on this problem flagged two pitfalls that the checks above address: the field trace at a second equilibrium (x0 p_x + y0 q_y, not p_x + q_y), and centres among the solutions of L_1 = ... = L_(k-1) = 0, which is why the next focal values must have a strict sign.
- Literature: Carvalho, da Cruz and Gouveia (arXiv 2304.05111) for M_K(4) >= 13, Gasull and Santana (arXiv 2510.11705) for the table of H_K(n), and Lloyd, Pearson, Sáez and Szántó (2002) for the degree 3 background.

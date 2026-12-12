# Feliu-Helmer network (30): bound three for every n when one side of the reaction is "one-sided"

Problem: https://lefttosolve.com/biology/p/feliu-helmer-one-reversible-reaction-three-steady-states

**Theorem (claim `["3","3"]`, the sharp maximum over the family below).** Let `n >= 1`, `a, b` nonnegative
integer vectors with `a_i != b_i`, `d = b - a`, `P = {i : d_i > 0}`, `N = {i : d_i < 0}`. If

    (F)   b_i = 0 for every i in N      or (symmetrically)      a_i = 0 for every i in P,

then for **all** positive rates `l1, l2, c_i, kappa_i` network (30) has at most three positive steady
states. Three is attained in the mixed-sign part with `n = 3` (certified witness below).

Scope. (F) contains every same-sign network (N empty), so this reproves the same-sign part of PR #259 by a
shorter argument, and adds **every mixed-sign network in every dimension n >= 3 satisfying (F)**, e.g.
`a=(0,0,3), b=(1,2,2)` or `a=(1,0,2,3), b=(2,1,0,0)`, none of which is covered by PRs #62, #182, #259
(those cover n = 2 or same-sign). It does not prove Conjecture 4.1 in general (mixed-sign n >= 3 outside (F)
remains). The global maximum is only known to be >= 3; `["3","3"]` is the certified maximum over (F).

## Proof

Reduction (exact, bijective). With `R = l1 x^a - l2 x^b` the equations give `x_i = (kappa_i/c_i) y_i`,
`y_i = 1 + alpha_i R`, `alpha_i = d_i/kappa_i`. Positive steady states correspond bijectively to roots of
`L1 prod y^a - L2 prod y^b = R` in the open interval `I = {R : all y_i > 0}` (contains 0), where
`L1 = l1 prod (kappa/c)^a`, `L2 = l2 prod (kappa/c)^b > 0`. Dividing by `u = prod y^a > 0`:

    H(R) := L2 prod y^d + R prod y^(-a) = L1 .

Differentiating, and using `alpha_i R / y_i = 1 - 1/y_i`,

    g(R) := u(R) H'(R) = L2 S_b(R) + 1 - sum a_i + sum a_i / y_i,
    S_b(R) := sum_j (d_j alpha_j) prod_i y_i^(b_i - [i=j]),     d_j alpha_j = d_j^2/kappa_j > 0.

(i) `sum a_i/y_i` is strictly convex on I whenever a != 0 (`(1/y_i)'' = 2 alpha_i^2 / y_i^3 > 0`); in the
mixed case some `a_i > b_i >= 0`, so a != 0. If a = 0 then g >= 1 > 0 and there is at most one root.
(ii) Under the first alternative of (F), `S_b` is convex on I: for `j in P` the term is
`prod_{i in P} y_i^(b_i - [i=j])` with exponents >= 0 (b_j >= 1) and all slopes `alpha_i > 0`; expanded
around any `R0 in I` it is a polynomial in `R - R0` with nonnegative coefficients, so it is convex and
nondecreasing. For `j in N` the term is `F * (1/y_j)` with `F = prod_{i in P} y_i^(b_i)` nonnegative,
nondecreasing, convex, and `1/y_j` positive, increasing (alpha_j < 0) and convex; then
`(F G)'' = F''G + 2F'G' + FG'' >= 0`. Factors `y_i^0` (i in N) are 1 by (F).
Hence g is strictly convex on the interval I, so it has at most two zeros; `H'` has the same zeros
(u > 0); by Rolle, `H = L1` has at most three roots in I. The second alternative of (F) is the first one
for the reversed reaction `(a, l1) <-> (b, l2)`, which is the same network. QED.

## What run.py checks (stdlib, exact `Fraction` arithmetic, < 1 s)

1. The identity `u H' = L2 S_b + 1 - sum a + sum a_i/y_i` exactly at random rational points of I for random
   (n <= 5, entries <= 4) instances, and `d_i alpha_i > 0`.
2. For 400 random mixed instances satisfying (F) (n <= 6, entries <= 5): every term of `S_b` has exact
   second derivative `T((sum e_i w_i)^2 - sum e_i w_i^2) >= 0` (`w_i = alpha_i/y_i`) and `(sum a_i/y_i)'' > 0`.
3. An exact Sturm sweep of random family instances (sanity; counts never exceed 3).
4. Witness, n = 3, mixed sign: `a=(0,0,3)`, `b=(1,2,2)` (d = (1,2,-1), a_P = 0), `c=(1,1,1)`,
   `kappa=(87/2, 67/2, 82/2521)`, `l1=1105522606509/235904728588`, `l2=83535916504/656109537832983`.
   The reduced polynomial has exactly 3 roots in I (exact Sturm), isolated into disjoint rational R-boxes
   with opposite endpoint signs, mapped to disjoint positive x-boxes; residuals in the original equations
   are checked at the box midpoints. Steady states x ~ (42.590, 31.680, 0.9427), (43.392, 33.283, 0.1409),
   (43.488, 33.476, 0.0443).

## Numerical context (not part of the certificate)

A float search over mixed-sign n = 3..5, entries <= 4 (several 10^5 random parameter points plus
hill-climbing that rewards near-misses) never found 4 steady states; in every sample the function
`h = (L1 A - R)/B` had at most two critical points in the region h > 0, which is what a full proof
would need to show.

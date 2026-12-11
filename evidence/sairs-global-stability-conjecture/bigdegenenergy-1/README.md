# SAIRS: exact uniform Lyapunov certificate

This is certified progress on Ottaviano–Sensi–Sottile Conjecture 15, not a proof of the entire conjecture or a periodic-orbit counterexample. Credit: @bigdegenenergy.

## Record and new region

The published sufficient condition being exceeded is beta_A < delta_I (for R0 > 1) in Ottaviano–Sensi–Sottile, *Nonlinear Analysis: Real World Applications* 65 (2022), 103501. The part of that strict-condition region with beta_A >= delta_I is empty. We certify the following full-dimensional closed box, throughout which beta_A > delta_I, gamma > 0, beta_I > 0, and R0 > 9/5. It does not rely on an equality specialization or on permanent immunity. The claim measures the eight-dimensional volume of this new certified box, not the volume of the entire stability region.

| Parameter | Interval |
|---|---|
| beta_A | [199/100, 201/100] |
| beta_I | [1/100000000, 2/100000000] |
| gamma | [1/100000000, 2/100000000] |
| alpha | [9/1000, 11/1000] |
| delta_A, delta_I, mu (independently) | [49/100, 51/100] |
| nu | [1/1000, 11/10000] |

## Domain and equilibrium

Write p = beta_A, q = beta_I, g = gamma, m = mu+nu+g, k = alpha+delta_A+mu, l = delta_I+mu, r = alpha/l, h = p+qr, and F = pA+qI. The compact simplex is forward invariant: the sum of the four derivatives is mu times one minus the sum of the four coordinates, and at a zero coordinate the corresponding derivative is nonnegative. Global asymptotic stability is relative to the part of the simplex with A+I > 0, as usual for an endemic equilibrium. The disease-free face is invariant and is excluded. For an infected initial state, S, A and I are positive at every positive time: S has the strictly positive source mu, and the variation-of-constants formulas for A and I preserve a positive initial infection coordinate and transmit its positivity to the other coordinate via qS and alpha, respectively.

Eliminate R by R = 1−S−A−I. Then S' = mu+g−mS−SF−g(A+I). At a positive equilibrium, I' = 0 forces i = ra, and A' = 0 gives s = k/h after dividing by a. The S equation then forces a = (mu+g−ms)/(k+g(1+r)); set rho = 1−s−a−i. These formulas give zero for S', A', I', and conservation then gives R' = 0. The checked positivity of the denominators and coordinates proves existence and uniqueness of the endemic equilibrium, and the script encloses all four coordinates. In particular, R0 = (mu+g)/(ms).

Let sigma = 1/10. On the simplex, F <= max(p,q), so S' >= mu−(max(p,q)+mu+nu)S. The script checks a uniform positive lower bound b for S' when S <= sigma. Consequently S >= sigma is forward invariant and reached by time sigma/b. We do not require any lower bound on A or I beyond strict positivity to apply the following estimates.

## Exact derivative identity

Let (x,y,z) = (S−s,A−a,I−i), Fe = ha = pa+qi, eta = 1/1000, and H(X|e) = X−e−e log(X/e). Use

```
V = H(S|s) + H(A|a) + (q s/l) H(I|i) + eta*x*y + eta*z^2/2.
```

For positive X,e <= 1, H(X|e) >= (X−e)^2/2: integrate H_X = (X−e)/X from e to X, using 1/X >= 1 (reversing integration limits when X < e). Thus V >= (1−eta)(x^2+y^2)/2 + eta*z^2/2 and it vanishes at the equilibrium.

The centered equations are

```
S' = −(m+Fe)x − S(py+qz) − g(y+z)
A' = F x + q s(z−r y)
I' = alpha*y − l*z.
```

For the three entropy terms, multiply these equations by x/S, y/A and (q s/l)z/I, respectively. The p xy terms cancel. The q terms are exactly

```
−q i x^2/S − q a x(z−r y)/A − q s a(z−r y)^2/(AI).
```

Indeed I y/A−z = −a(z−r y)/A and y/A−z/I = −a(z−r y)/(AI). With u = S/s and t = (I/i)/(A/a), the above q terms equal

```
−q s i [ (u−1)^2/u + (u−1)(t−1) + (t−1)^2/t ]
 = −q s i [ 1/u + ut + 1/t − 3 ] <= 0,
```

by AM–GM since the three positive summands have product one. The remaining entropy derivative is −(m+pa)x^2/S − g x(y+z)/S. Add eta times yS'+xA'+zI'. Discarding the nonpositive AM–GM term and −pa*x^2/S, the squared terms have negative coefficients with magnitudes m/S−eta*F, eta*(pS+g), eta*l. The mixed coefficients of xy, xz, yz, respectively, are

```
−g/S − eta*(m+Fe+q s r),
−g/S + eta*q s,
 eta*(alpha−q S−g).
```

## Uniform verification and convergence

`run.py` encloses all coefficients with exact `Fraction` interval arithmetic on the full parameter box and sigma <= S <= 1. Only F's simplex bound is needed; the mixed coefficient bounds do not divide by A or I. For each mixed coefficient magnitude B the code checks, exactly, that 4UW >= B^2 with U,W positive. Completing the square proves B|uv| <= Uu^2+Wv^2 for that pair of deviations u,v. Subtracting the three allocations from the diagonal lower bounds gives, uniformly,

```
V' <= −(47/100)x^2 − (49/1000000)y^2 − (979/1000000)z^2.
```

Local Lyapunov stability follows from positivity of V, continuity near the interior equilibrium, and V' <= 0 there. After entry into S >= sigma and at positive time the logarithms are defined. The inequality and V >= 0 give a finite integral of x^2+y^2+z^2 to infinite time. Its derivative is bounded by the polynomial vector field on the compact simplex; if the squared distance did not tend to zero, uniform continuity would give infinitely many disjoint intervals with integral bounded below, a contradiction. Thus S,A,I converge to s,a,i, and R converges by conservation.

The verifier computes and prints the rational box, equilibrium enclosures, uniqueness and absorbing-floor checks, and coefficients and Young allocations as diagnostics on stderr. Stdout contains only the exact volume interval: the script multiplies the eight interval widths from scratch. There is no subdivision, floating-point calculation, ODE integration, or network access. The algorithm does only a few hundred small rational operations and typically runs in well under one second on one CPU, with only the Python interpreter and small rational data in memory.

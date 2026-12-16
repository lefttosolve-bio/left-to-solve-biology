# Uniform K=1 (warm-up): Collatz-Wielandt certificate

Claim: lambda_1 in [l,u] with l = 1143335505809978707150848927493084709953/2000000000000000000000000000000000000000 and
u = 1143335505809978707150848927497084709953/2000000000000000000000000000000000000000 (width 2e-30). Numerically lambda_1 = 0.57166775290498935357542446...

Method. T g(x) = int_0^1 F2(x+y) g(y) dy, with F2(s)=s^2/2 on [0,1] and 1-(2-s)^2/2 on [1,2]. The kernel is >= 0, so T is a positive
operator on C[0,1]. If h>0 on [0,1] and l*h <= Th <= u*h, then T^n h is squeezed between l^n h and u^n h. With min h > 0 this gives
l <= spectral radius <= u, and the spectral radius is the top eigenvalue lambda_1 (Krein-Rutman).
h is a degree-40 polynomial with exact rational coefficients (a truncated Taylor expansion of the true eigenfunction, which
satisfies lambda g'''(x) = -2 g(1-x)). run.py computes Th exactly as a polynomial (splitting the y-integral at y=1-x, where
F2 changes formula). It then proves h>0, u*h-Th>0 and Th-l*h>0 on [0,1] by converting to Bernstein form and subdividing with
de Casteljau in exact Fractions until all coefficients are positive.

Error analysis. There is none to do: every step is exact rational arithmetic, and the only source of slack is the chosen h.
A wrong l or u makes an assertion fail (tested by perturbing u and l).

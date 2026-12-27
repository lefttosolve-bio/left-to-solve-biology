# Uniform K=2: Collatz-Wielandt certificate on [0,1]^2

Claim: lambda in [0.62243605566, 0.62243605570] (width 4e-11). The expected number of local peaks grows like (2 lambda)^N = 1.24487^N.

Model. With K=2, site j's contribution depends on bits (j, j+1, j+2). 0^N is a local peak iff, for every j, the sum of the three
contributions touching bit j at the all-zero state beats the sum of three fresh independent uniforms. Conditioning on the
all-zero values a_i gives P = E prod_j F3(a_{j-2}+a_{j-1}+a_j), where F3 is the CDF of a sum of 3 uniforms. This is a transfer
operator (Th)(x1,x2) = int_0^1 F3(x1+x2+y) h(x2,y) dy, whose spectral radius is the growth constant.

Certificate. h is piecewise polynomial: hA on x1+x2<=1 and hB on x1+x2>=1, total degree 14, exact rationals. T is not symmetric,
so a Rayleigh quotient is not valid here, but Collatz-Wielandt is valid for any positive operator. If h>0 and l h <= Th <= u h,
then l <= spectral radius <= u. run.py computes Th exactly on each triangle by splitting the y-integral where F3 changes
formula (s+y = 1, 2) and where h switches piece (x2+y = 1). It maps each triangle onto the unit square and proves positivity
of h, u h - Th and Th - l h by tensor Bernstein coefficients with exact subdivision.

Error analysis. Everything is exact rational arithmetic, so there is no rounding anywhere in the proof. The certificate fails
(assertion) if u is lowered below the true value (tested).

# Wilhelm–Heinrich oscillator: a certified unique periodic orbit (local)

Problem `wilhelm-heinrich-oscillator-unique-limit-cycle` (biology, certified contract;
grand challenge gene-regulation-signalling).

**Claim.** At the rational parameter point

    (kappa_1, kappa_2, kappa_3, kappa_4, kappa_5) = (4, 1, 1, 1, 1)

the Wilhelm–Heinrich system

    x' = (kappa1-kappa4) x - kappa2 x y,   y' = kappa5 z - kappa3 y,   z' = kappa4 x - kappa5 z

has **exactly one** periodic orbit in the certified neighbourhood of the numerically
known limit cycle.  `claim.json` states the interval `["1","1"]` — the count of periodic
orbits in the certified box.

This is *partial* progress: it does not prove uniqueness among all periodic orbits of
the system, nor for all kappa with kappa1-kappa4 > kappa3+kappa5 (the open conjecture).

## Normal form and the parameter point

Rescaling (time by kappa3, variables to the equilibrium) gives the 2-parameter family

    X' = s X (1 - Y),   Y' = Z - Y,   Z' = r (X - Z),     s = (kappa1-kappa4)/kappa3,  r = kappa5/kappa3,

with Hopf bifurcation at s = 1 + r.  At (kappa1..kappa5) = (4,1,1,1,1): s = 3, r = 1
(3 > 1 + 1, the oscillatory regime).

## The certificate

Following Wang–Shao–Dai, arXiv:2611.29524v2 (a rigorous computer-assisted proof of
limit cycles in a 3-D competitive Lotka–Volterra system), the program works in
**log coordinates** u = log X, in which the variational matrix M = du(t)/du(0) obeys a
Metzler (nonnegative off-diagonal) linear equation — much better conditioned for
interval arithmetic than the linear coordinates (there ∫mu(DF) dt ≈ 15.3 and the
naive interval ODE enclosure explodes).

Steps (all arithmetic is outward-rounded interval arithmetic, interval class IV with
`math.nextafter` rounding):

1. **Periodic point.** In log coordinates the section is u1 = 0. The periodic point
   is (v*,w*) = (-1.8383935376957513, -1.2226854139753435) with period
   T* = 7.4906658304995615 (float centres).
2. **Landmarks.** N = 64 equal-time landmarks along the orbit (float RK4,
   step 0.0005).
3. **Block Jacobians.** For each segment k (length T*/64), the interval Taylor step
   (state + log-variational, Taylor degree K=10, remainder ~ h^{K+1}·|coeff|)
   encloses M_k = D phi_{T*/64} on the box lm[k] ± d_k, d_k = 1e-8·1.076^k.
   (The per-segment box-growth factor 1.076 was measured numerically.)
4. **Multiple-shooting closure system.** Unknowns = (eta_1, eta_2) = the section
   point, x_1..x_63 the landmarks, and tau (a time shift for the last segment);
   192 unknowns, 192 equations  F_k(x_k) = phi_{T*/64}(x_k) − x_{k+1} = 0 (k<63),
   F_63 = phi_{T*/64 + tau}(x_63) − (0, eta).  The Jacobian is the block-bidiagonal
   matrix built from the M_k and f(u0) (the T-derivative column).
5. **Krawczyk.** With R = J(z0)^{-1}, the program computes
   q = max_i sum_j ( |I − R J| + |R| Jr )_ij   from the interval Jacobian and
   checks q < 1 and |R| |F(z0)| + q·Delta < Delta.
   Measured: q = 4.36e-5, ratio 8.4e-4 < 1.
   Hence K(Z) lies in the interior of Z and the closure system has a **unique** zero
   in Z ⇒ a unique periodic orbit crossing the section in that box.

## What is claimed / not claimed

* Claimed: at (kappa1..kappa5)=(4,1,1,1,1), the periodic orbit near the section point
  is locally unique (Krawczyk: unique zero in the certified box Z).
* Not claimed: global uniqueness (all periodic orbits), nor any statement for all
  kappa in the oscillatory regime (the open problem itself).

## Run

`python3 run.py` (standard library + numpy; ~12 s) prints statistics and last line

    {"interval": ["1", "1"]}

## References

* B. Boros, J. Hofbauer, arXiv:2202.11034 (states the problem).
* H. Smith, arXiv:1109.5204.
* H. A. Wang, Y. Shao, W. P. Dai, arXiv:2611.29524v2 (the interval/Krawczyk scheme).

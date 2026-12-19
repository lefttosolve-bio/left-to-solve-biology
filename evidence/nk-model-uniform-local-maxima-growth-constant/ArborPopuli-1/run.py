#!/usr/bin/env python3
"""Certified enclosure of lambda_1, the largest eigenvalue of the integral operator

        (T g)(x) = int_0^1 F2(x+y) g(y) dy ,   x in [0,1],
        F2(s) = s^2/2  (0 <= s <= 1),   F2(s) = 1 - (2-s)^2/2  (1 <= s <= 2),

i.e. the uniform K=1 growth constant of Durrett-Limic (expected number of local
fitness peaks in Kauffman's NK model with adjacent neighbourhoods grows like
(2*lambda_1)^N).

How the certified interval is produced
--------------------------------------
*  For a polynomial p, (T p) is again a polynomial on [0,1] with
       (Tp)'''(x) = -2 p(1-x),
       (Tp)(0)   = int_0^1 y^2/2 p(y) dy,
       (Tp)'(0)  = int_0^1 y p(y) dy,
       (Tp)''(0) = int_0^1 p(y) dy.
   So T p is computed in exact rational arithmetic (fractions.Fraction).

*  Galerkin/Ritz matrix in the shifted Legendre basis P_i(2x-1):
       A_ij = <P_i, T P_j>  (exact rational),   B_ij = A_ij sqrt((2i+1)(2j+1)).
   Its top eigenpair is computed with mpmath at 50+ digits; the eigenvector gives
   a polynomial p (rational coefficients, rounded to multiples of 2^-110) that
   approximates the Perron eigenfunction of T.

*  LOWER bound:  lambda_1 >= R(p) = <p, Tp>/<p, p>   (Rayleigh quotient of a
   symmetric compact operator), evaluated exactly in rational arithmetic.
   It is also checked (exactly, via Bernstein coefficients) that p >= 0 on [0,1].

*  UPPER bound: Collatz-Wielandt.  If h > 0 on [0,1] and (T h)(x) <= u h(x) for
   all x in [0,1], then lambda_1 <= u, because T is a positive operator
   (kernel F2(x+y) >= 0).  The pointwise inequality  u h - T h >= 0  is
   certified exactly by expanding the polynomial u h - T h in the Bernstein
   basis on [0,1] and checking that every Bernstein coefficient is >= 0.

*  u is found by exact bisection with that certificate.

Only the standard library and mpmath are used.  The last stdout line is
        {"interval": ["lo", "hi"]}      (exact rational strings)
"""
import sys
import math
from fractions import Fraction as Q

import mpmath as mp


# ---------------------------------------------------------------- polynomials
def pinteg(a):
    """Antiderivative with zero constant term."""
    return [Q(0)] + [a[i] / Q(i + 1) for i in range(len(a))]


def peval(a, x):
    s = Q(0)
    for c in reversed(a):
        s = s * x + c
    return s


def T_apply(a):
    """Exact coefficients of (T p)(x) for p with Fraction coefficients a.

    (Tp)'''(x) = -2 p(1-x);  values at 0: int y^2/2 p, int y p, int p.
    """
    N = len(a) - 1
    S0 = sum(a[k] * Q(1, 2 * (k + 3)) for k in range(len(a)))
    S1 = sum(a[k] * Q(1, k + 2) for k in range(len(a)))
    S2 = sum(a[k] * Q(1, k + 1) for k in range(len(a)))

    # coefficients of p(1-x) = sum_k a_k (1-x)^k
    b = [Q(0)] * (N + 1)
    for k in range(N + 1):
        ak = a[k]
        if ak == 0:
            continue
        for j in range(k + 1):
            b[j] += ak * math.comb(k, j) * ((-1) ** j)

    # q = (Tp)'' :  q(x) = S2 - 2 int_0^x p(1-s) ds
    q = [Q(0)] * (N + 2)
    q[0] = S2
    for j in range(N + 1):
        q[j + 1] = Q(-2) * b[j] / Q(j + 1)

    dT = pinteg(q)
    dT[0] = S1
    Tp = pinteg(dT)
    Tp[0] = S0
    return Tp


def inner(p, q):
    """Exact <p, q> = int_0^1 p(x) q(x) dx."""
    s = Q(0)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    s += a * b / Q(i + j + 1)
    return s


def shifted_legendre(maxk):
    """Coefficient lists (Fraction) of P_k(2x-1), k = 0..maxk."""
    out = [[Q(1)]]
    if maxk == 0:
        return out
    out.append([Q(-1), Q(2)])
    for k in range(1, maxk):
        pk, pkm = out[k], out[k - 1]
        m = [Q(0)] * (len(pk) + 1)
        for i, c in enumerate(pk):
            m[i] += -c
            m[i + 1] += 2 * c
        n = max(len(m), len(pkm))
        res = [Q(0)] * n
        for i in range(n):
            v = Q(0)
            if i < len(m):
                v += (2 * k + 1) * m[i]
            if i < len(pkm):
                v -= k * pkm[i]
            res[i] = v / Q(k + 1)
        out.append(res)
    return out


def bernstein_coeffs(P, m=None):
    """Bernstein coefficients of degree m (default deg P) on [0,1]:
         b_k = sum_{i<=k} P_i C(k,i)/C(m,i),   P(x) = sum_k b_k B_{k,m}(x).
       Every b_k >= 0  =>  P >= 0 on [0,1] (Bernstein basis functions are >= 0
       and sum to 1)."""
    d = len(P) - 1
    if m is None:
        m = d
    assert m >= d
    out = []
    for k in range(m + 1):
        s = Q(0)
        for i in range(min(k, d) + 1):
            if P[i]:
                s += P[i] * math.comb(k, i) / Q(math.comb(m, i))
        out.append(s)
    return out


def nonneg_on_unit(P):
    """Exact certificate that P >= 0 on [0,1] via Bernstein coefficients."""
    b = bernstein_coeffs(P)
    return min(b) >= 0, min(b)


def combine(u, p, q):
    """u*p - q as coefficients, trimmed."""
    n = max(len(p), len(q))
    r = [u * (p[k] if k < len(p) else Q(0)) - (q[k] if k < len(q) else Q(0)) for k in range(n)]
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


# ------------------------------------------------------------- Ritz vector
def legendre_galerkin(N):
    """Exact matrix A_ij = <P_i, T P_j>, i,j = 0..N, plus the polynomials P_i."""
    P = shifted_legendre(N)
    TP = [T_apply(Pj) for Pj in P]
    A = [[Q(0)] * (N + 1) for _ in range(N + 1)]
    for j in range(N + 1):
        Tj = TP[j]
        for i in range(N + 1):
            Pi = P[i]
            s = Q(0)
            for a, ca in enumerate(Pi):
                if ca:
                    for b, cb in enumerate(Tj):
                        if cb:
                            s += ca * cb / Q(a + b + 1)
            A[i][j] = s
    return P, A


def ritz_vector(N, dps=60):
    """Top eigenpair of B_ij = A_ij sqrt((2i+1)(2j+1)) by mpmath at dps digits."""
    P, A = legendre_galerkin(N)
    mp.mp.dps = dps
    n = N + 1
    B = mp.matrix(n, n)
    for i in range(n):
        si = mp.sqrt(2 * i + 1)
        for j in range(n):
            a = A[i][j]
            B[i, j] = (mp.mpf(a.numerator) / a.denominator) * si * mp.sqrt(2 * j + 1)
    w, V = mp.eigsy(B)
    lam = w[n - 1]
    v = [V[i, n - 1] * mp.sqrt(2 * i + 1) for i in range(n)]   # coefficients of P_i(2x-1)
    return P, A, lam, v


def main(N=25, bits=150, target_width=Q(1, 10 ** 27), max_steps=400):
    # ---- sanity check of T_apply: T(1) = 1/6 + x/2 + x^2/2 - x^3/3 (direct integration)
    T1 = T_apply([Q(1)])
    assert T1 == [Q(1, 6), Q(1, 2), Q(1, 2), Q(-1, 3)], T1

    # ---- Ritz eigenpair, high precision
    P, A, lam_mp, c = ritz_vector(N)
    print("Ritz eigenvalue (mpmath): %s" % mp.nstr(lam_mp, 30), file=sys.stderr)

    # ---- rational polynomial p = sum_i c_i P_i(2x-1); coefficients rounded to multiples of 2^-bits
    D = 1 << bits
    cr = [Q(int(mp.nint(ci * D)), D) for ci in c]
    p = [Q(0)] * (N + 1)
    for i in range(N + 1):
        if cr[i]:
            for k, pk in enumerate(P[i]):
                p[k] += cr[i] * pk
    if peval(p, Q(1, 2)) < 0:          # pick the sign that makes p positive
        p = [-x for x in p]

    # ---- exact lower bound: Rayleigh quotient
    Tp = T_apply(p)
    lo = inner(p, Tp) / inner(p, p)

    # ---- certificate that p > 0 on [0,1]
    ok, bmin = nonneg_on_unit(p)
    assert ok and bmin > 0, "p is not certified strictly positive"
    print("p > 0 on [0,1]: min Bernstein coefficient = %.6e (degree %d)"
          % (float(bmin), len(p) - 1), file=sys.stderr)

    # ---- exact upper bound: bisection with the Bernstein certificate u*p - Tp >= 0
    #
    # The lower endpoint is fixed at lo = R(p) and is never moved.  A failed
    # certificate at a trial point mid only proves mid < sup (Tp/p); it does NOT
    # prove lo <= lambda_1, so raising lo to mid would be unsound.  The search for
    # the smallest certified supersolution therefore runs on a separate interval
    # [a, b] with a < u* <= b, and only b is reported as the upper endpoint.
    hi = Q(1)
    ok, _ = nonneg_on_unit(combine(hi, p, Tp))
    assert ok
    a, b = Q(0), hi
    steps = 0
    while b - lo > target_width and steps < max_steps:
        mid = (a + b) / 2
        if mid <= lo:            # cannot certify below the Rayleigh bound
            a = mid
            steps += 1
            continue
        ok, _ = nonneg_on_unit(combine(mid, p, Tp))
        if ok:
            b = mid
        else:
            a = mid
        steps += 1
    hi = b
    assert lo <= hi

    print("Rayleigh lower bound  : %.25f  (exact R(p), never moved)" % float(lo), file=sys.stderr)
    print("Collatz-Wielandt upper: %.25f  (smallest certified supersolution found)" % float(hi), file=sys.stderr)
    print("certified width       : %.3e   (bisection steps %d)" % (float(hi - lo), steps), file=sys.stderr)

    # ---- final exact checks on the reported pair
    okhi, bm = nonneg_on_unit(combine(hi, p, Tp))
    assert okhi and bm >= 0
    assert lo <= hi and hi - lo <= Q(1, 10 ** 12)

    print('{"interval": ["%d/%d", "%d/%d"]}' % (lo.numerator, lo.denominator,
                                               hi.numerator, hi.denominator))


if __name__ == "__main__":
    main()

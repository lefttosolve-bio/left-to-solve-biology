"""Certified enclosure of lambda_1 for the uniform K=1 NK model.

lambda_1 is the top eigenvalue of (Tg)(x) = int_0^1 F2(x+y) g(y) dy on L^2[0,1],
F2(s) = s^2/2 on [0,1], 1 - (2-s)^2/2 on [1,2].

Method (all certification steps in exact rational arithmetic):
 1. Polynomial Galerkin (degree D, monomial basis) solved in mpmath at high
    precision gives a candidate eigenfunction f. Its coefficients are rounded
    to rationals, so f is an exact rational polynomial. (This step is only a
    heuristic: nothing below trusts it.)
 2. T maps polynomials to polynomials, so Tf is computed exactly.
 3. With rationals a < b we verify exactly, on [0,1]:
        f > 0,   Tf - a f >= 0,   b f - Tf >= 0
    via Bernstein coefficients with de Casteljau subdivision.
 4. As an independent check of the lower bound, the exact Rayleigh quotient
    <f,Tf>/<f,f> (a lower bound for the top eigenvalue of a self-adjoint T)
    is verified to be >= a.
 5. T is self-adjoint with kernel > 0 a.e., so (Jentzsch) lambda_1 has an
    eigenfunction phi >= 0, phi != 0. Pairing with phi:
        lambda_1 <f,phi> = <f,T phi> = <Tf,phi>,  and  <f,phi> > 0,
    so a <= lambda_1 <= b.
"""
from fractions import Fraction as Q
from math import comb
import json
import sys

import mpmath as mp

D = 26          # degree of the trial polynomial
DPS = 120       # working precision for the heuristic Galerkin step
HALF_WIDTH = Q(1, 10**25)   # a = lam - hw, b = lam + hw (width 2e-25)


# ---------- exact polynomial helpers (lists of Fractions, index = power) ----------
def padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def pscale(p, c):
    return [c * x for x in p]


def pmul(p, q):
    r = [Q(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                r[i + j] += x * y
    return r


def ppow(p, n):
    r = [Q(1)]
    for _ in range(n):
        r = pmul(r, p)
    return r


W = [Q(1), Q(-1)]          # w = 1 - u
U = [Q(0), Q(1)]           # u
A2 = [Q(2), Q(-1)]         # a = 2 - u


def T_monomial(k):
    """Exact polynomial in u equal to int_0^1 F2(u+v) v^k dv."""
    # part 1: int_0^{w} (u+v)^2/2 v^k dv
    p1 = padd(padd(pscale(pmul(pmul(U, U), ppow(W, k + 1)), Q(1, k + 1)),
                   pscale(pmul(U, ppow(W, k + 2)), Q(2, k + 2))),
              pscale(ppow(W, k + 3), Q(1, k + 3)))
    p1 = pscale(p1, Q(1, 2))

    # part 2: int_w^1 [v^k - (a^2 v^k - 2 a v^{k+1} + v^{k+2})/2] dv
    def I(m):  # int_w^1 v^m dv = (1 - w^{m+1})/(m+1)
        return pscale(padd([Q(1)], pscale(ppow(W, m + 1), Q(-1))), Q(1, m + 1))

    a2 = pmul(A2, A2)
    p2 = padd(I(k), pscale(pmul(a2, I(k)), Q(-1, 2)))
    p2 = padd(p2, pmul(A2, I(k + 1)))
    p2 = padd(p2, pscale(I(k + 2), Q(-1, 2)))
    return padd(p1, p2)


def apply_T(f, Tm):
    r = [Q(0)]
    for k, c in enumerate(f):
        if c:
            r = padd(r, pscale(Tm[k], c))
    return r


def pint01(p):
    """Exact integral of a polynomial over [0,1]."""
    return sum(c / (i + 1) for i, c in enumerate(p))


def peval(p, x):
    r = 0
    for c in reversed(p):
        r = r * x + c
    return r


# ---------- exact positivity on [0,1] via Bernstein + subdivision ----------
def to_bernstein(p):
    n = len(p) - 1
    return [sum(Q(comb(j, k), comb(n, k)) * p[k] for k in range(j + 1)) for j in range(n + 1)]


def split(b):
    """de Casteljau at t = 1/2: Bernstein coeffs on the two halves."""
    left, right = [b[0]], [b[-1]]
    cur = list(b)
    while len(cur) > 1:
        cur = [(cur[i] + cur[i + 1]) / 2 for i in range(len(cur) - 1)]
        left.append(cur[0])
        right.append(cur[-1])
    return left, right[::-1]


def certify_positive(p, max_depth=40, strict=True):
    """True if p > 0 (strict) or p >= 0 on [0,1] is proven exactly."""
    stack = [(to_bernstein(p), 0)]
    pieces = 0
    while stack:
        b, d = stack.pop()
        pieces += 1
        ok = all(x > 0 for x in b) if strict else all(x >= 0 for x in b)
        if ok:
            continue
        # endpoint values are exact polynomial values: a negative one disproves
        if b[0] < 0 or b[-1] < 0 or d >= max_depth:
            return False, pieces
        l, r = split(b)
        stack += [(l, d + 1), (r, d + 1)]
    return True, pieces


def main():
    Tm = [T_monomial(k) for k in range(D + 1)]

    # sanity check of the exact operator on f = 1 against numerical quadrature
    for x in (Q(1, 7), Q(1, 2), Q(5, 6)):
        exact = float(peval(Tm[0], x))
        xf = float(x)
        F2 = lambda s: s * s / 2 if s <= 1 else 1 - (2 - s) ** 2 / 2
        num = mp.quad(lambda y: F2(xf + y), [0, 1 - xf, 1])
        assert abs(exact - float(num)) < 1e-12, (x, exact, num)

    # ---- heuristic step: Galerkin eigenproblem A c = lam M c in mpmath ----
    mp.mp.dps = DPS
    n = D + 1
    A = mp.matrix(n, n)
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            # <u^i, T u^j> = sum_m Tm[j][m] / (i+m+1)
            s = sum(c / (i + m + 1) for m, c in enumerate(Tm[j]))
            A[i, j] = mp.mpf(s.numerator) / s.denominator
            M[i, j] = mp.mpf(1) / (i + j + 1)
    B = mp.inverse(M) * A
    ev, er = mp.eig(B)
    idx = max(range(n), key=lambda k: mp.re(ev[k]))
    lam_num = mp.re(ev[idx])
    vec = [mp.re(er[k, idx]) for k in range(n)]
    if vec[0] < 0:
        vec = [-v for v in vec]
    scale = 10 ** 60
    f = [Q(int(mp.nint(v / vec[0] * scale)), scale) for v in vec]

    # ---- exact certification ----
    Tf = apply_T(f, Tm)
    lam_q = Q(int(mp.nint(lam_num * 10 ** 30)), 10 ** 30)
    a = lam_q - HALF_WIDTH
    b = lam_q + HALF_WIDTH

    ok_f, pf = certify_positive(f)
    ok_lo, plo = certify_positive(padd(Tf, pscale(f, -a)), strict=False)
    ok_hi, phi = certify_positive(padd(pscale(f, b), pscale(Tf, Q(-1))), strict=False)

    print(f"degree D={D}, Galerkin estimate lambda ~ {mp.nstr(lam_num, 25)}", file=sys.stderr)
    print(f"f>0: {ok_f} ({pf} pieces); Tf>=a f: {ok_lo} ({plo}); Tf<=b f: {ok_hi} ({phi})",
          file=sys.stderr)
    # Independent second lower bound named in the contract: the Rayleigh quotient
    # <f,Tf>/<f,f> <= lambda_1 (T is self-adjoint and lambda_1 is its largest eigenvalue).
    rayleigh = pint01(pmul(f, Tf)) / pint01(pmul(f, f))
    ok_ray = rayleigh >= a
    print(f"Rayleigh quotient (exact) - a = {float(rayleigh - a):.3e} (>= 0: {ok_ray})", file=sys.stderr)
    if not (ok_f and ok_lo and ok_hi and ok_ray):
        print("CERTIFICATION FAILED", file=sys.stderr)
        sys.exit(1)
    assert b - a <= Q(1, 10 ** 12)
    print(f"width = {float(b - a):.3e}; lambda_1 in [{mp.nstr(mp.mpf(a.numerator)/a.denominator, 30)}, {mp.nstr(mp.mpf(b.numerator)/b.denominator, 30)}]", file=sys.stderr)
    print(json.dumps({"interval": [f"{a.numerator}/{a.denominator}",
                                   f"{b.numerator}/{b.denominator}"]}))


if __name__ == "__main__":
    main()

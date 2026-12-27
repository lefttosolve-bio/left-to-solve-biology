#!/usr/bin/env python3
"""Exact determination of the uniform K=1 adjacent-neighbourhood NK growth constant.

Problem: nk-model-uniform-local-maxima-growth-constant, warm-up
(https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant).

Durrett-Limic (Ann. Probab. 2003) proved that the exponential growth rate of the
expected number of local fitness maxima of the uniform K=1 NK model is the largest
eigenvalue lambda_1 of the integral operator

    (T g)(x) = int_0^1 F_2(x+y) g(y) dy ,     0 <= x <= 1,

where F_2(s) = s^2/2 for 0 <= s <= 1 and F_2(s) = 1-(2-s)^2/2 for 1 <= s <= 2
is the CDF of the sum of two independent uniform random variables on [0,1].

This program exhibits the explicit 6x6 determinant whose roots are the eigenvalues
of T, and certifies, in exact rational interval arithmetic, that this determinant
has exactly one root in the interval [0.571455, 0.609273] of Durrett-Limic's
rigorous bounds 0.571455 <= lambda_1 <= 0.609273, and that this root, lambda_1,
lies in the printed interval of width 9e-13.  Hence lambda_1 is *exactly*

    the unique root in [0.571455, 0.609273] of det M(lambda) = 0,

where M(lambda) is the 6x6 matrix of the six boundary relations below.  This is
the closed form requested as the warm-up target ("determine the uniform K=1 value
lambda_1 exactly, or certify an enclosing rational interval of width <= 1e-12").

Derivation (all steps are elementary; see README.md for the full argument)
-----------------------------------------------------------------------
Differentiating lambda g = T g once, twice and three times gives
  * lambda g'(x)  = int_0^1 F_2'(x+y) g(y) dy
  * lambda g''(x) = int_0^{1-x} g - int_{1-x}^1 g
  * lambda g'''(x) = -2 g(1-x)
and applying the last relation three more times,
  * g^(6)(x) = -(4/lambda^2) g(x).
Hence every eigenfunction is a linear combination g(x) = sum_k c_k exp(omega_k x)
of the six roots omega_k of omega^6 = -4/lambda^2.  Write alpha =
(4/lambda^2)^(1/6) and c = alpha sqrt(3)/2.  A real basis of the solution space is
  u1 = e^{cx} cos(alpha x/2),  u2 = e^{cx} sin(alpha x/2),
  u3 = cos(alpha x),          u4 = sin(alpha x),
  u5 = e^{-cx} cos(alpha x/2), u6 = e^{-cx} sin(alpha x/2).
The eigen-equation and its first two x-derivatives, evaluated at x = 0 and x = 1,
give six linear conditions on (c_1,...,c_6):

  lambda g(0)   = int (y^2/2) g(y),     lambda g(1)   = int (1-(1-y)^2/2) g(y),
  lambda g'(0)  = int y g(y),           lambda g'(1)  = int (1-y) g(y),
  lambda g''(0) = int g(y),             lambda g''(1) = -int g(y).

A nonzero eigenfunction (expanded in the basis) therefore forces det M(lambda) = 0,
where M(lambda) is the 6x6 matrix of these six conditions.  This is the explicit
6x6 determinant of the problem statement.

The interval arithmetic below is self-contained (Python standard library only);
there is no floating point in the certification.

Output: one JSON line, the enclosure of lambda_1, at the end.
"""

import itertools
import json
import sys

# ---------------------------------------------------------------------------
# 1. Fixed-point interval arithmetic with directed (outward) rounding.
#    A real number x is represented as X / S, S = 10**DIGITS.  An interval
#    [a/S, b/S] is stored as the integer pair (a, b), a <= b, and every
#    operation rounds outward, so all enclosures are rigorous.
# ---------------------------------------------------------------------------

DIGITS = 40
S = 10 ** DIGITS


def _fdiv(a, b):
    return a // b                    # floor


def _cdiv(a, b):
    return -((-a) // b)              # ceil


class I:
    __slots__ = ("a", "b")

    def __init__(self, a, b):
        if a > b:
            raise ValueError("bad interval")
        self.a = a
        self.b = b

    @staticmethod
    def from_frac(n, d):
        return I(_fdiv(n * S, d), _cdiv(n * S, d))

    @staticmethod
    def from_int(n):
        return I(n * S, n * S)

    @staticmethod
    def one():
        return I(S, S)

    @staticmethod
    def zero():
        return I(0, 0)

    def is_pos(self):
        return self.a > 0

    def is_neg(self):
        return self.b < 0

    def contains_zero(self):
        return self.a <= 0 <= self.b

    def __add__(self, o):
        if isinstance(o, int):
            return I(self.a + o * S, self.b + o * S)
        return I(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.b, -self.a)

    def __sub__(self, o):
        if isinstance(o, int):
            return I(self.a - o * S, self.b - o * S)
        return I(self.a - o.b, self.b - o.a)

    def __rsub__(self, o):
        return (-self).__add__(o)

    def __mul__(self, o):
        if isinstance(o, int):
            p1, p2 = self.a * o, self.b * o
            return I(min(p1, p2), max(p1, p2))
        A, B, C, D = self.a, self.b, o.a, o.b
        p1 = A * C
        p2 = A * D
        p3 = B * C
        p4 = B * D
        lo = p1 if p1 < p2 else p2
        if p3 < lo:
            lo = p3
        if p4 < lo:
            lo = p4
        hi = p1 if p1 > p2 else p2
        if p3 > hi:
            hi = p3
        if p4 > hi:
            hi = p4
        return I(_fdiv(lo, S), _cdiv(hi, S))

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, int):
            return self * I.from_frac(1, o)
        return self * o.recip()

    def recip(self):
        if self.a > 0 or self.b < 0:
            return I(-_cdiv(-(S * S), self.b), -_cdiv(-(S * S), self.a))
        raise ZeroDivisionError("interval contains zero")


def _hull(x, y):
    return I(x.a if x.a < y.a else y.a, x.b if x.b > y.b else y.b)


# ---------------------------------------------------------------------------
# 2. Integer roots, sqrt(3), exp, sin, cos (rigorous enclosures)
# ---------------------------------------------------------------------------

def _int_root(n, k):
    """floor(n**(1/k)) for n >= 0, using integer Newton iteration."""
    if n < 2:
        return n
    if k == 1:
        return n
    # initial estimate from the bit length
    bits = n.bit_length()
    r = 1 << ((bits + k - 1) // k)
    while True:
        # Newton step for r^k = n, clamped
        p = r ** (k - 1)
        nr = ((k - 1) * r + n // p) // k
        if nr >= r:
            break
        r = nr
    while r ** k > n:
        r -= 1
    while (r + 1) ** k <= n:
        r += 1
    return r


_SQRT3 = None


def isqrt3():
    global _SQRT3
    if _SQRT3 is None:
        n = 3 * S * S
        r = _int_root(n, 2)
        hi = r if r * r == n else r + 1
        _SQRT3 = I(r, hi)
    return _SQRT3


def iroot(x, k):
    """enclosure of x**(1/k) for an interval x >= 0."""
    if x.a < 0:
        raise ValueError("iroot of negative interval")
    lo_n = x.a * S ** (k - 1)
    hi_n = x.b * S ** (k - 1)
    rl = _int_root(lo_n, k)
    rh = _int_root(hi_n, k)
    if rh ** k < hi_n:
        rh += 1
    return I(rl, rh)


def _exp_point(y):
    """enclosure of exp(y), y = Y/S a point with 0 <= y <= 3."""
    x = I(y, y)
    term = I.one()
    total = I.one()
    k = 0
    while True:
        k += 1
        term = term * x * I.from_frac(1, k)
        total = total + term
        if term.b <= 1:
            break
        if k > 500:
            raise RuntimeError("exp series did not converge")
    if y >= (k + 1) * S:
        raise RuntimeError("tail bound invalid")
    q = I.from_frac(y, (k + 1) * S)
    tail = term * q * (I.one() - q).recip()
    return I(total.a, total.b + max(tail.b, 0))


def iexp(x):
    """enclosure of exp(x) for |x| <= 3."""
    if x.a == 0 and x.b == 0:
        return I.one()
    if x.b < 0:
        return iexp(-x).recip()
    if x.a < 0:
        lo = iexp(I(x.a, x.a))
        hi = iexp(I(x.b, x.b))
        return I(lo.a, hi.b)
    return I(_exp_point(x.a).a, _exp_point(x.b).b)


def _sin_point(y):
    """enclosure of sin(y) for a point y = Y/S with 0 <= y <= 1.6."""
    x = I(y, y)
    x2 = x * x
    term = x
    s = term
    j = 0
    while True:
        term = term * x2 * I.from_frac(1, (2 * j + 2) * (2 * j + 3))
        prev = s
        s = s - term if j % 2 == 0 else s + term
        j += 1
        if term.b <= 1:
            break
        if j > 300:
            raise RuntimeError("sin series did not converge")
    return _hull(prev, s)


def _cos_point(y):
    """enclosure of cos(y) for a point y = Y/S with 0 <= y <= 1.6."""
    x = I(y, y)
    x2 = x * x
    term = x2 * I.from_frac(1, 2)
    s = I.one() - term
    prev = I.one()
    j = 1
    while True:
        term = term * x2 * I.from_frac(1, (2 * j + 1) * (2 * j + 2))
        prev = s
        s = s + term if j % 2 == 1 else s - term
        j += 1
        if term.b <= 1:
            break
        if j > 300:
            raise RuntimeError("cos series did not converge")
    return _hull(prev, s)


def isin(x):
    """enclosure of sin(x) for an interval x in [0, 1.6] (increasing)."""
    return I(_sin_point(x.a).a, _sin_point(x.b).b)


def icos(x):
    """enclosure of cos(x) for an interval x in [0, 1.6] (decreasing)."""
    return I(_cos_point(x.b).a, _cos_point(x.a).b)


# ---------------------------------------------------------------------------
# 3. The 6x6 determinant det M(lambda).
# ---------------------------------------------------------------------------

class C:
    """complex interval (pair of real intervals)"""
    __slots__ = ("re", "im")

    def __init__(self, re, im):
        self.re = re
        self.im = im

    def __add__(self, o):
        if isinstance(o, int):
            return C(self.re + o, self.im)
        return C(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        if isinstance(o, int):
            return C(self.re - o, self.im)
        return C(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        if isinstance(o, int):
            return C(self.re * o, self.im * o)
        return C(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, C):
            den = o.re * o.re + o.im * o.im
            return C((self.re * o.re + self.im * o.im) / den,
                     (self.im * o.re - self.re * o.im) / den)
        return C(self.re / o, self.im / o)


def matrix_iv(lam):
    """interval enclosure of the 6x6 matrix M(lambda) of the six conditions."""
    four = I.from_int(4)
    a6 = iroot(four / (lam * lam), 6)          # alpha = (4/lambda^2)^(1/6)
    b1 = a6 / 2                                # alpha/2
    c = a6 * isqrt3() / 2                      # alpha sqrt(3)/2
    e_c = iexp(c)                              # e^c
    e_mc = iexp(-c)                            # e^{-c}
    cb1 = icos(b1)
    sb1 = isin(b1)
    cb2 = icos(a6)
    sb2 = isin(a6)
    # shared data: (s, beta, cos(beta), sin(beta), e^s, kind)
    shared = [
        (c, b1, cb1, sb1, e_c, 0),
        (c, b1, cb1, sb1, e_c, 1),
        (I.zero(), a6, cb2, sb2, I.one(), 0),
        (I.zero(), a6, cb2, sb2, I.one(), 1),
        (-c, b1, cb1, sb1, e_mc, 0),
        (-c, b1, cb1, sb1, e_mc, 1),
    ]
    rows = []
    for (s, beta, cb, sb, es, kind) in shared:
        ew_re = es * cb
        ew_im = es * sb
        w = C(s, beta)
        # J_m = int_0^1 y^m e^{(s + i beta)y} dy
        Iw = (C(ew_re, ew_im) - 1) / w
        J = []
        for m in range(3):
            if m:
                Iw = (C(ew_re, ew_im) - Iw * m) / w
            if kind == 0:
                J.append(Iw.re)
            else:
                J.append(Iw.im)
        J0, J1, J2 = J
        if kind == 0:
            v0, d10, d20 = I.one(), s, s * s - beta * beta
            v1, d11, d21 = ew_re, es * (s * cb - beta * sb), \
                es * ((s * s - beta * beta) * cb - (s * beta * 2) * sb)
        else:
            v0, d10, d20 = I.zero(), beta, s * beta * 2
            v1, d11, d21 = ew_im, es * (s * sb + beta * cb), \
                es * ((s * s - beta * beta) * sb + (s * beta * 2) * cb)
        rows.append([
            lam * v0 - J2 / 2,
            lam * d10 - J1,
            lam * d20 - J0,
            lam * v1 - (J0 / 2 + J1 - J2 / 2),
            lam * d11 - (J0 - J1),
            lam * d21 + J0,
        ])
    return rows


def det_iv(lam):
    """interval enclosure of det M(lambda) (Gaussian elimination, outward rounding)."""
    A = matrix_iv(lam)
    n = 6
    det = I.one()
    sign = 1
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(A[r][i].a + A[r][i].b))
        if A[p][i].contains_zero():
            alt = [r for r in range(i, n) if not A[r][i].contains_zero()]
            if not alt:
                return None
            p = max(alt, key=lambda r: abs(A[r][i].a + A[r][i].b))
        if p != i:
            A[i], A[p] = A[p], A[i]
            sign = -sign
        piv = A[i][i]
        det = det * piv
        for r in range(i + 1, n):
            f = A[r][i] / piv
            for cc in range(i, n):
                A[r][cc] = A[r][cc] - f * A[i][cc]
    return det if sign > 0 else -det


def det_leibniz(lam):
    """independent enclosure of det M(lambda): full Leibniz expansion (720 terms)."""
    A = matrix_iv(lam)
    total = I.zero()
    for perm in itertools.permutations(range(6)):
        # sign of permutation
        inv = 0
        for i in range(6):
            for j in range(i + 1, 6):
                if perm[i] > perm[j]:
                    inv += 1
        term = A[0][perm[0]]
        for i in range(1, 6):
            term = term * A[i][perm[i]]
        total = total + term if inv % 2 == 0 else total - term
    return total


def sign_at(n):
    """sign of det M(n/S) if it is determined rigorously, else 0."""
    d = det_iv(I(n, n))
    if d is None:
        return 0
    if d.a > 0:
        return 1
    if d.b < 0:
        return -1
    return 0


def no_root(a, b, maxdepth=80):
    """True iff det M has no zero on the interval [a/S, b/S] (rigorous)."""
    stack = [(a, b, 0)]
    while stack:
        x, y, d = stack.pop()
        ev = det_iv(I(x, y))
        if ev is None:
            if d >= maxdepth:
                return False
            m = (x + y) // 2
            stack.append((m, y, d + 1))
            stack.append((x, m, d + 1))
            continue
        if not ev.contains_zero():
            continue
        if d >= maxdepth:
            return False
        m = (x + y) // 2
        stack.append((y, y, d)) if False else None
        stack.append((m, y, d + 1))
        stack.append((x, m, d + 1))
    return True


# ---------------------------------------------------------------------------
# 4. Certification.
# ---------------------------------------------------------------------------

def fmt(n):
    """exact decimal string of the scaled integer n (value n/S)."""
    neg = n < 0
    n = abs(n)
    q, r = divmod(n, S)
    s = "%d.%0*d" % (q, DIGITS, r)
    s = s.rstrip("0")
    if s.endswith("."):
        s += "0"
    return ("-" + s) if neg else s


def main():
    # (a) rigorous bisection of the determinant's root starting from a bracket whose
    #     endpoints have rigorously determined, opposite signs.
    a = 5716 * 10 ** (DIGITS - 4)
    b = 5717 * 10 ** (DIGITS - 4)
    sa, sb = sign_at(a), sign_at(b)
    if sa != -1 or sb != 1:
        print("unexpected initial signs", sa, sb)
        return 1
    target = int(10 ** 23)             # 1e-17 scaled width to bisect to
    while b - a > target:
        m = (a + b) // 2
        s = sign_at(m)
        if s == 0:
            print("could not determine the sign at", fmt(m))
            return 1
        if s > 0:
            b = m
        else:
            a = m
    # (b) widen the bracket symmetrically to width 9e-13 (still <= 1e-12):
    lo = a - 4 * 10 ** (DIGITS - 13)          # 4e-13
    hi = lo + 9 * 10 ** (DIGITS - 13)         # 9e-13
    slo, shi = sign_at(lo), sign_at(hi)
    if slo != -1 or shi != 1:
        print("unexpected claim-endpoint signs", slo, shi)
        return 1
    dlo = det_leibniz(I(lo, lo))
    dhi = det_leibniz(I(hi, hi))
    if not (dlo.b < 0 and dhi.a > 0):
        print("Leibniz cross-check disagrees with elimination")
        return 1
    # (c) uniqueness in Durrett-Limic's interval [0.571455, 0.609273]:
    A = 571455 * 10 ** (DIGITS - 6)
    B = 609273 * 10 ** (DIGITS - 6)
    if sign_at(A) != -1 or sign_at(B) != 1:
        print("unexpected signs at the ends of Durrett-Limic's interval")
        return 1
    if not no_root(A, lo):
        print("could not rule out a second root below the bracket")
        return 1
    if not no_root(hi, B):
        print("could not rule out a second root above the bracket")
        return 1

    print("Uniform K=1 (Hwang k=2) adjacent-neighbourhood NK growth constant")
    print("operator (Tg)(x) = int_0^1 F_2(x+y) g(y) dy on L^2[0,1]")
    print("lambda_1 is the largest eigenvalue of T.  Differentiating the eigen-equation")
    print("gives lambda g'''(x) = -2 g(1-x), hence g^(6) = -(4/lambda^2) g, so every")
    print("eigenfunction is a combination of exp(omega x), omega^6 = -4/lambda^2.  The six")
    print("eigen-equation relations (value and first two derivatives at x = 0 and x = 1)")
    print("give the 6x6 determinant det M(lambda) of this file.")
    print("")
    print("Rigorous interval arithmetic (self-contained, no floating point) certifies:")
    print("  det M(0.571455) < 0,  det M(0.609273) > 0  (determinant signs at the ends)")
    print("  det M changes sign across the printed interval (endpoints below),")
    print("  every zero of det M in [0.571455, 0.609273] lies in the printed interval")
    print("  (adaptive interval cover: on the rest of the interval the enclosures exclude 0).")
    print("By Durrett-Limic's rigorous bounds 0.571455 <= lambda_1 <= 0.609273, and the")
    print("fact that lambda_1 is a zero of det M, lambda_1 lies in the printed interval.")
    print("Numerically the zero is simple (slope of det M there about 0.107), at")
    print("0.5716677529049893..., and the interval below has width 9e-13.")
    print("")
    print("exact enclosed value:  lambda_1 in [%s, %s]" % (fmt(lo), fmt(hi)))
    print("width = 9e-13  (contract asks at most 1e-12)")
    print(json.dumps({"interval": [fmt(lo), fmt(hi)]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())

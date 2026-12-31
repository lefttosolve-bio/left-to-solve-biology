"""Finite inequalities for Smith's conjecture on Nicholson's equation.
0thomas with OpenAI Codex. See README.md for the two frequency multipliers,
the state inequalities, the published theorems and the error analysis.

Requires Python 3.12 and NumPy. Uses integer decisions throughout.
The optional --boxes flag emits the four integers for each rectangle.
The only external inputs to the mathematics are literal coefficients below.
"""

from fractions import Fraction as F
from math import isqrt, factorial, comb
from collections import Counter
from functools import lru_cache
from itertools import product
from hashlib import sha256
import sys
import json
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions for the certificate.")

# Directed arithmetic and the frequency inequality for 3/5 <= d < 1.
B = 10**12


def up(a, b):
    return -((-a) // b)


class Box:
    """Closed interval [lo/B, hi/B], with directed integer rounding."""

    __slots__ = ("lo", "hi")

    def __init__(self, a, b):
        assert a <= b
        self.lo, self.hi = a, b

    def __repr__(self):
        return f"[{self.lo},{self.hi}]/{B}"

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, v):
        if type(v) is int:
            return Box(self.lo + v * B, self.hi + v * B)
        return Box(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        if type(v) is int:
            if v < 0:
                return (-self) * (-v)
            return Box(self.lo * v, self.hi * v)
        x, y, a, b = self.lo, self.hi, v.lo, v.hi
        p, q, r, s = x * a, x * b, y * a, y * b
        return Box(min(p, q, r, s) // B, up(max(p, q, r, s), B))

    __rmul__ = __mul__

    def __truediv__(self, v):
        if type(v) is int:
            assert v > 0
            return Box(self.lo // v, up(self.hi, v))
        assert v.lo > 0
        return self * Box(B * B // v.hi, up(B * B, v.lo))

    def __rtruediv__(self, u):
        return I(u) / self

    def sq(self):
        x, y = self.lo, self.hi
        return Box(
            0 if x <= 0 <= y else min(x * x, y * y) // B, up(max(x * x, y * y), B)
        )

    def sqrt(self):
        assert self.lo >= 0
        return Box(isqrt(B * self.lo), isqrt(B * self.hi) + 1)

    def pad(self, e):
        assert e >= 0
        return Box(self.lo - e, self.hi + e)


def I(a, b=None):
    if b is None:
        b = a
    return Box((a * B) // 1, -((-b * B) // 1))


def atan(x):
    assert 0 <= x.lo <= x.hi < B // 2

    def lower(v):
        return sum((-1) ** k * v ** (2 * k + 1) / (2 * k + 1) for k in range(16))

    l, h = F(x.lo, B), F(x.hi, B)
    return I(lower(l), lower(h) + h**33 / 33)


pi = 16 * atan(I(F(1, 5))) - 4 * atan(I(F(1, 239)))
assert 314159 * B // 100000 < pi.lo < pi.hi < 314160 * B // 100000


def sincos(x):
    # Evaluate at the midpoint, reduced by k*pi/2. Enlarge by the radius
    # because both functions are 1-Lipschitz.
    mid = (x.lo + x.hi) // 2
    k = (4 * mid + pi.lo) // (2 * pi.lo)
    r = Box(mid, mid) - k * pi / 2
    assert -B <= r.lo <= r.hi <= B and factorial(18) > B
    z = -r.sq()
    s = c = I(1)
    for i in range(8, 0, -1):
        s = 1 + z * s / ((2 * i) * (2 * i + 1))
        c = 1 + z * c / ((2 * i - 1) * (2 * i))
    err = 1 + x.hi - mid
    s, c = (r * s).pad(err), c.pad(err)
    return ((s, c), (c, -s), (-s, -c), (-c, s))[k % 4]


def sinc(x):
    """Enclose sin(x)/x, including the continuous value at zero."""
    assert x.lo >= 0
    if x.lo >= B // 3:
        return sincos(x)[0] / x
    if x.hi <= B:
        # 1 - x^2/6 + x^4/120 - ...
        y = x.sq()
        return Box((1 - y / 6).lo, (1 - y / 6 + y.sq() / 120).hi)
    return I(-1, 1)


class Band:
    """One closed interval of the half-angle parameter v=tan(psi/2)."""

    def __init__(self, l, r):
        v = I(l, r)
        D = 1 + v.sq()
        self.d = d = (1 - v.sq()) / D
        self.q = q = 2 * v / D
        self.Q = Q = q.sq()
        assert 0 <= d.lo <= d.hi <= B and q.lo >= 0
        if v.hi < B // 2:
            psi = 2 * atan(v)
            A = D * (
                1
                - v.sq() / 3
                + v.sq().sq() / 5
                - v.sq().sq() * v.sq() / 7
                + I(0, 1) * v.sq().sq().sq() / 9
            )
        else:
            psi = pi / 2 - 2 * atan((1 - v) / (1 + v))
            A = psi / q
        self.psi = psi
        self.phi = phi = pi - psi
        self.L = L = phi + d * q
        self.p = p = Q / L
        self.t = t = q / L
        self.a = a = 3 * d / 2
        # A=psi/q, including the continuous value at q=0.
        self.A = A
        self.c = c = 3 * (1 + v.sq().sq()) / (4 * pi * L * (I(5) / 3 + 3 * Q / 4 - a))
        assert c.lo > 0
        self.W = W = 1 + c * Q
        assert (phi * c * q).hi < self.A.lo
        assert t.hi * 3 < 2 * B
        assert a.hi * 2 <= 3 * B
        assert W.hi * 5 < 6 * B
        assert (I(5) / 3 + 3 * Q * W.sq() / 4 - a).lo > 0

    def low(self, s, part):
        # s = frequency/q. Require Im Z > 0 away from s=0.
        # Check Y/s and J near the origin. On either side of one check
        # Y' < 0 and J'' > 0. To its right, bound the drop in Y from p.
        d, q, Q, psi, phi, L, p, t, a, A, c = (
            self.d,
            self.q,
            self.Q,
            self.psi,
            self.phi,
            self.L,
            self.p,
            self.t,
            self.a,
            self.A,
            self.c,
        )
        M = d.sq() + Q * s.sq()
        K = I(4) / 3 + 3 * Q * s.sq() / 8
        k = 2 * K - 1
        if (k - t * d - a * M * A).lo <= 0:
            return False
        U = k * d + p * q * s.sq()
        V = (k * q - p * d) * s
        S, C = sincos(phi * s)
        T, D = sincos(pi * s)
        if part == 0:
            Y = (
                phi * U * sinc(phi * s)
                + (k * q - p * d) * C
                - a * M * pi * sinc(pi * s)
            )
            J = K - 1 + (K - a) * M + U * C - V * S - a * M * D
            return Y.lo > 0 and J.lo > 0

        h = 3 * Q / 4
        m1 = 2 * Q * s
        u1 = 2 * s * (h * d + p * q)
        v1 = k * q - p * d + 2 * h * q * s.sq()
        y1 = (u1 - phi * V) * S + (v1 + phi * U) * C - a * (m1 * T + pi * M * D)
        if y1.hi >= 0 or (part == 2 and (1 / L + c * y1).lo <= 0):
            return False
        u2 = 2 * (h * d + p * q)
        v2 = 6 * h * q * s
        j2 = h * (1 + M) + 2 * h * s * m1 + 2 * Q * (K - a)
        j2 += (u2 - 2 * phi * v1 - phi.sq() * U) * C
        j2 -= (v2 + 2 * phi * u1 - phi.sq() * V) * S
        j2 -= a * ((2 * Q - pi.sq() * M) * D - 2 * pi * m1 * T)
        return j2.lo > 0

    def high(self, x):
        # x = frequency - q. Enclose (C^2 - |Z|^2)/(M*(M-1)).
        # Restrict the input to x >= c*q^3. An empty intersection
        # needs no test because this lies in the preceding low range.
        d, q, Q, L, t, a, A, c = (
            self.d,
            self.q,
            self.Q,
            self.L,
            self.t,
            self.a,
            self.A,
            self.c,
        )
        if x.hi < (c * Q * q).lo:
            return True
        x = Box(max(x.lo, (c * Q * q).lo), x.hi)
        w = q + x
        K = I(4) / 3 + 3 * w.sq() / 8
        k = 2 * K - 1
        dr = x * (2 * q + x)
        v = A * x
        S, C = sincos(v)
        r = q * C + d * S - A.sq() * x * sinc(v / 2).sq() / 2
        j = d * C - A * (1 + q * x) * sinc(v)
        z = I(0, 1) if not (2 * q + x).lo else x / (2 * q + x)
        z = Box(z.lo, min(z.hi, B))
        val = (
            k
            - a
            + (K - 1).sq() * dr / (1 + dr)
            - a * k * z * (r.sq() + j.sq())
            + a * t * (1 + z) * j
        )
        # t^2*w^2/(M-1)= t^2 + q^4 / (L^2 * dr).
        # x >= c*q^3 implies dr >= 2*c*q^4.
        cost = (1 / (2 * c)).hi
        if dr.lo > 0:
            cost = min(cost, (Q.sq() / dr).hi)
        return (val - t.sq() - Box(0, cost) / L.sq()).lo > 0


def spectral(N=384):
    assert N > 0
    cnt = Counter()

    def cover(b, l, r, mode, dep=0):
        s = I(l, r)
        ok = b.high(s) if mode == 3 else b.low(s, mode)
        if ok:
            cnt[mode] += 1
            return
        if dep >= 19:
            raise ArithmeticError((b.q, s, mode, dep))
        m = (l + r) / 2
        cover(b, l, m, mode, dep + 1)
        cover(b, m, r, mode, dep + 1)

    assert N % 2 == 0
    for i in range(N // 2):
        b = Band(F(i, N), F(i + 1, N))
        cover(b, F(0), F(4, 5), 0)
        cover(b, F(4, 5), F(1), 1)
        cover(b, F(1), F(b.W.hi, B), 2)
        cover(b, F(0), F(4), 3)
    print("Spectral bands for d >= 3/5", N // 2, dict(cnt))


# The second multiplier and its derivatives on 0 <= d <= 3/5.
def mag(x):
    return max(abs(x.lo), abs(x.hi))


def midbox(x):
    t = (x.lo + x.hi) // 2
    return Box(t, t)


def bisbox(x):
    m = (x.lo + x.hi) // 2
    assert x.lo < m < x.hi
    return (Box(x.lo, m), Box(m, x.hi))


@lru_cache(None)
def angles(lo, hi):
    d = Box(lo, hi)
    q = (1 - d.sq()).sqrt()
    phi = pi / 2 + 2 * atan(d / (1 + q))
    lam = phi + d * q
    return q, phi, pi - phi, lam, q / lam


@lru_cache(12000)
def trig0(m):
    return sincos(Box(m, m))


def trig(x):
    m = (x.lo + x.hi) // 2
    s, c = trig0(m)
    e = x.hi - m

    # Mean value inclusion using both the global and local derivative bounds.
    def pad(z, g):
        t = z.pad(min(e, up(e * (mag(g) + e), B)))
        return Box(max(-B, t.lo), min(B, t.hi))

    return pad(s, c), pad(c, s)


class Freq:
    def __init__(self, row, other):
        self.d = I(F(row[0], 1000), F(other[0], 1000))
        self.c = [I(F(z, 10**10)) for z in row[3:8]]
        self.dc = [
            I(F(z - a, 10**7 * (other[0] - row[0])))
            for a, z in zip(row[3:8], other[3:8])
        ]
        self.cache = {}
        self.count = Counter()

    def par(self, d):
        key = d.lo, d.hi
        p = self.cache.get(key)
        if p is None:
            p = (
                *angles(*key),
                *[
                    a + b * (d - Box(self.d.lo, self.d.lo))
                    for a, b in zip(self.c, self.dc)
                ],
            )
            self.cache[key] = p
        return p

    def analyze(self, d, u, v, mode=0):
        q, f, psi, lam, k, K, L, G, A, C = self.par(d)
        s = u + v
        w = s * q
        H, T = trig(f * u)
        sn, c = trig(pi * u + psi * v)
        z = 1 + c
        R0 = d * T - w * H
        R = 1 + R0
        J = d * H + w * T
        M = R.sq() + J.sq()
        X = K + L * w.sq() + G * (1 - c)
        Y = C * z - 1
        Z = k * w
        Q = X * M + Y * R + Z * J - A * z
        if mode == 1:
            return Q
        if mode == 2:
            ru = -q * H - f * J
            ju = q * T + f * R0
            ruu = -2 * q * f * T - f.sq() * R0
            juu = -2 * q * f * H - f.sq() * J
            mu = 2 * (R * ru + J * ju)
            muu = 2 * (ru.sq() + ju.sq() + R * ruu + J * juu)
            xu = 2 * L * w * q + G * pi * sn
            xuu = 2 * L * q.sq() + G * pi.sq() * c
            return (
                X * muu
                + 2 * xu * mu
                + xuu * M
                + Y * ruu
                - 2 * C * pi * sn * ru
                - C * pi.sq() * c * R
                + Z * juu
                + 2 * k * q * ju
                + A * pi.sq() * c
            )
        if mode == 0 and Q.lo > 0:
            return Q, None
        dK, dL, dG, dA, dC = self.dc
        qr = 2 * X * R + Y
        qi = 2 * X * J + Z
        phase = qi * R0 - qr * J
        chi = (G * M - C * R + A) * sn
        vel = 2 * L * w * M + k * J - qr * H + qi * T
        qu = f * phase + pi * chi + q * vel
        qv = psi * chi + q * vel
        if mode == 3:
            return qv
        kd = -d / (q * lam) - 2 * k.sq()
        qd = (
            (dK + dL * w.sq() + dG * (1 - c)) * M
            + (dC * R - dA) * z
            + kd * w * J
            + qr * T
            + qi * H
            + (u * phase - v * chi - s * d * vel) / q
        )
        return Q, (qd, qu, qv)

    def verify(self, d, u, v, depth=0):
        if (u.lo + v.lo) * self.par(d)[0].lo >= 4 * B * B:
            self.count["high"] += 1
            return True
        Q, grad = self.analyze(d, u, v)
        if grad is None:
            self.count["direct"] += 1
            return True
        if (
            grad[2].lo >= 0
            and 5 * v.hi <= B
            and u.lo >= 4 * B // 5
            and u.hi <= 6 * B // 5
        ):
            ok = not v.lo or self.analyze(d, u, Box(0, v.lo), mode=3).lo >= 0
            if (
                ok
                and self.analyze(d, Box(min(u.lo, B), max(u.hi, B)), I(0), mode=2).lo
                > 0
            ):
                self.count["contact"] += 1
                return True
        pt = []
        scores = []
        for a, g in zip((d, u, v), grad):
            if g.lo >= 0:
                pt.append(Box(a.lo, a.lo))
                scores.append(0)
            elif g.hi <= 0:
                pt.append(Box(a.hi, a.hi))
                scores.append(0)
            else:
                m = midbox(a)
                pt.append(m)
                scores.append(mag(g) * (a.hi - m.lo))
        q = self.analyze(*pt, mode=1)
        if q.lo * B > sum(scores):
            self.count["center"] += 1
            return True
        if depth > 64 or q.hi < 0:
            raise ArithmeticError((d, u, v, q, scores, grad))
        j = max(range(3), key=scores.__getitem__)
        if not scores[j]:
            j = max(range(3), key=lambda j: (d, u, v)[j].hi - (d, u, v)[j].lo)
        a = [d, u, v]
        for b in bisbox(a[j]):
            a[j] = b
            self.verify(*a, depth + 1)
        return True

    def run(self):
        q, f, psi, lam, k, K, L, G, A, C = self.par(self.d)
        assert q.lo * 6 >= 4 * B and G.lo >= 0 and L.lo >= 0 and A.lo >= 0
        umax = Box(0, max(B, mag(2 * C - 1)))
        assert (K + 16 * L - (umax + 4 * k) / 3 - 2 * A / 9).lo > 0
        for i in range(6):
            for j in range(6 - i):
                self.verify(self.d, I(i, i + 1), I(j, j + 1))
        return self.count


# Bounding the compact invariant set. The tabulated exponentials are outward intervals.
# All state and parameter quantities in trap use the same scale B=10^12.
E = 10**30


def expo_table(step, count):
    assert 0 < step <= B // 1000
    q = F(step, B)
    partial = sum(q**i / factorial(i) for i in range(10))
    a = int(E * partial)
    h = E * (partial + 2 * q**10 / factorial(10))
    b = up(h.numerator, h.denominator)
    out = [(E, E)]
    for _ in range(1, count):
        l, h = out[-1]
        out.append((l * a // E, up(h * b, E)))
    return out


TAB0 = expo_table(1, 10000)
TAB1 = expo_table(10**4, 10000)
TAB2 = expo_table(10**8, 100001)


def expo(x):
    t, i = divmod(abs(x), 10000)
    k, j = divmod(t, 10000)
    a, b = TAB0[i]
    c, d = TAB1[j]
    e, f = TAB2[k]
    if x >= 0:
        return B * a * c * e // (E**3), up(B * b * d * f, E**3)
    return B * E**3 // (b * d * f), up(B * E**3, a * c * e)


def feedback_interval(r, x):
    a, b = expo(x)
    w = B * (B + r) - r * x
    assert w > 0
    return w * a // (B * B) - B - r, up(w * b, B * B) - B - r


def pos_gain(r, x, sgn):
    assert x >= 0 and (sgn < 0 or r * x < B * B)
    a, b = feedback_interval(r, x * sgn)
    return (a, b) if sgn > 0 else (-b, -a)


def improve_cap(r, R, theta, V, d, D, sgn):
    low, high = (r, R) if sgn < 0 else (R, r)
    L, P = 0, D
    for _ in range(26):
        m = (P + L) // 2
        if B * pos_gain(low, m, sgn)[0] >= R * d:
            P = m
        else:
            L = m
    b = pos_gain(high, D, sgn)[1]
    assert b > 0
    cut = min(V, (D - P) * B * B // (b * B + D * R))
    assert 0 <= cut <= V and R * V < B * B
    panels = 24
    total = 0
    for i in range(panels + 1):
        v = up(cut * i, panels)
        z = min(D, up(B * (P * B + b * v), B * B - R * v))
        total += (1 if i in (0, panels) else 2) * pos_gain(high, z, sgn)[1]
    I = up((V - cut) * b * 2 * panels + cut * total, 2 * B * panels)
    # h'' >= -curvature and (P+bt)/(1-Rt) has derivative <= speed.
    curvature = B if sgn < 0 else up(max(0, high * (B + D) - B * B) * expo(D)[1], B * B)
    speed = up(B * (b * B + R * D), B * B - R * cut)
    I += up(curvature * speed**2 * cut**3, 12 * panels**2 * B**5)
    x, y = 0, P
    for _ in range(26):
        m = (x + y) // 2
        if B * B * pos_gain(high, m, sgn)[1] <= r * (B * I - theta * m):
            x = m
        else:
            y = m
    return min(d, I - theta * x // B)


def upper_P(R):
    # arccos(-R)/sqrt(1-R^2)
    x = Box(R, R)
    q = (1 - x.sq()).sqrt()
    if R * 10 < 7 * B:
        return ((pi / 2 + 2 * atan(x / (1 + q))) / q).hi
    return ((pi - 2 * atan(q / (1 + x))) / q).hi


def trap_cap(j, m_target, D_target):
    r = j * B // 1000
    R = (j + 1) * B // 1000
    if 10 * r >= 9 * B:
        theta = 0
        V = up(B * B, r)
    else:
        S = upper_P(R)
        theta = expo(-up(S * R, B))[0]
        V = up(B * (B - expo(-up(S * r, B))[0]), r) if r else S
    m = up((B + R) * V, B)
    if m * R < B * B:
        D = up(V * pos_gain(r, m, 1)[1], B)
    else:
        c = up(B * B, r)
        D = up((B - theta) * (expo(c)[1] - B - c), B)
        m = up(V * pos_gain(R, D, -1)[1], B)
    if m <= m_target and D <= D_target and m * R < B * B:
        return 0
    assert feedback_interval(R, m)[0] > 0, (j, m, D)
    for it in range(1, 41):
        m = improve_cap(r, R, theta, V, m, D, -1)
        assert m * R < B * B, (j, m, R)
        D = improve_cap(r, R, theta, V, D, m, 1)
        assert m > 0 and D > 0
        if m <= m_target and D <= D_target and m * R < B * B:
            return it
    raise ArithmeticError((j, m, D, m_target, D_target))


def bounding_boxes(table):
    assert table[0][0] == 0 and table[-1][0] == 600
    groups = [
        (row[0], other[0], min(row[1], other[1]), min(row[2], other[2]))
        for row, other in zip(table, table[1:])
    ]
    groups += [
        (600, 800, 1300, 1800),
        (800, 850, 1200, 1800),
        (850, 900, 1100, 1800),
        (900, 1000, 1000, 1800),
    ]
    counts = Counter()
    for a, b, m, D in groups:
        assert a < b
        for j in range(a, b):
            it = trap_cap(j, m * B // 1000, D * B // 1000)
            counts[it] += 1
    print(
        "Excursion caps verified", sum(counts.values()), "maximum rounds", max(counts)
    )
    return counts


# Polynomial verification by exact numerators and lower Bernstein arrays.
class Poly:
    """Sparse polynomials in lambda, u, x, y. All coefficients share a denominator."""

    def __init__(self, num, den=1):
        self.p = num if isinstance(num, dict) else {(0, 0, 0, 0): num}
        self.den = den

    def __add__(self, q):
        if not isinstance(q, Poly):
            q = Poly(q)
        d = self.den * q.den
        r = {k: v * q.den for k, v in self.p.items()}
        for k, v in q.p.items():
            r[k] = r.get(k, 0) + v * self.den
        return Poly({k: v for k, v in r.items() if v}, d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.p.items()}, self.den)

    def __sub__(self, q):
        return self + (-q)

    def __rsub__(self, q):
        return q + (-self)

    def __mul__(self, q):
        if not isinstance(q, Poly):
            return Poly({k: v * q for k, v in self.p.items()}, self.den)
        r = {}
        for (i, u, x, y), v in self.p.items():
            for (j, a, b, c), w in q.p.items():
                k = (i + j, u + a, x + b, y + c)
                r[k] = r.get(k, 0) + v * w
        return Poly({k: v for k, v in r.items() if v}, self.den * q.den)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n == 0:
            return Poly(1)
        if n == 1:
            return self
        if n % 2:
            return self * self ** (n - 1)
        v = self ** (n // 2)
        return v * v

    def __truediv__(self, d):
        assert isinstance(d, int) and d > 0
        return Poly(self.p, self.den * d)

    def reduced(self):
        from math import gcd

        m = gcd(self.den, *self.p.values())
        return Poly({k: v // m for k, v in self.p.items()}, self.den // m)

    def relabel(self, indices):
        # Only used for a permutation.
        return Poly(
            {tuple(k[i] for i in indices): v for k, v in self.p.items()}, self.den
        )

    def partial(self, i):
        return Poly(
            {
                k[:i] + (k[i] - 1,) + k[i + 1 :]: v * k[i]
                for k, v in self.p.items()
                if k[i]
            },
            self.den,
        )


def variables():
    return tuple(Poly({tuple(int(i == j) for j in range(4)): 1}) for i in range(4))


def monoms(n, both):
    return [
        (i, k - i) for k in range(4, n + 1) for i in range(int(both), k + 1 - int(both))
    ]


def nonlinear(row, other):
    l, u, x, y = variables()
    N = 7
    d = (row[0] + (other[0] - row[0]) * l) / 1000
    pars = [(a + (b - a) * l) / 10**10 for a, b in zip(row[3:], other[3:])]
    K, L, G, A, C = pars[:5]
    for z in (row, other):
        assert 0 <= z[0] <= 700 and 0 < z[1] <= 2000 and 0 < z[2] <= 2000
        assert all(abs(w) <= 6 * 10**10 for w in z[3:8])
        assert z[6] > 0 and 0 < z[4] <= 3 * 10**10
        assert all(abs(w) <= 2 * 10**10 for w in z[8:])
    coeff = iter(pars[5:])
    D = sum(next(coeff) * (u**k) for k in range(4, N + 1)).reduced()
    F = sum(next(coeff) * u**i * x**j for i, j in monoms(N, True)).reduced()
    W = sum(next(coeff) * u**i * x**j for i, j in monoms(N, False)).reduced()
    assert next(coeff, None) is None
    d = d.reduced()
    T = sum(
        ((-1) ** (j + 1) * (1 - (j - 1) * d) * u**j) / factorial(j)
        for j in range(1, 20)
    ).reduced()
    g = sum(
        ((-1) ** (j + 1) * (1 - j * d) * u**j) / factorial(j) for j in range(1, 20)
    ).reduced()
    tx = T.relabel((0, 2, 1, 3))
    ty = T.relabel((0, 2, 3, 1))
    # permutation of the exponents sends the old u to y, old x to u
    dx = -d * x - ty
    du = -d * u - tx
    guard = Poly(1, 10**6)
    triple = (
        D
        + du * F.partial(1)
        + dx * F.partial(2)
        + W
        - W.relabel((0, 3, 1, 2))
        - L * g**2 * du**2
        - guard * (u**4 + x**4 + y**4)
    ).reduced()
    r, s = u - T, x - tx
    pair = (
        u * r
        + x * s
        - K * (r * r + s * s)
        - G * (r - s) ** 2
        + A * (u + x) ** 2
        - C * (u + x) * (r + s)
        - D
        - D.relabel((0, 2, 1, 3))
        - guard * (u**4 + x**4)
    ).reduced()
    J = (1 - d) * (u**2 - u * x + x**2 - C * (u**2 + x**2)) / 2
    P4 = (pair - A * (u + x) ** 2 - (u + x) * J).reduced()
    assert all(sum(k[1:]) >= 4 for k in P4.p)
    square = (4 * A * P4 - J**2).reduced()
    return triple, pair, square


UNIT = 1 << 35


def to_bernstein(a, axis):
    arr = np.moveaxis(a, axis, 0)
    n = len(arr) - 1
    bound = max(-int(arr.min()), int(arr.max()))
    assert bound * (n + 1) ** 2 < 2**62 and 0 < n < 100
    b = np.zeros_like(arr)
    b[0] = arr[n]
    # p(X)=p_0+X q(X). Its degree k coefficients are p_0+(i/k) b_{i-1}(q).
    indices = np.arange(n + 1, dtype=np.int64).reshape((-1,) + (1,) * (arr.ndim - 1))
    for k in range(1, n + 1):
        b[1 : k + 1] = arr[n - k] + (indices[1 : k + 1] * b[:k]) // k
        b[0] = arr[n - k]
    return np.moveaxis(b, 0, axis)


def orthant(poly, edges, k):
    n = len(edges)
    high = max(sum(exp[1:]) for exp in poly.p)
    mult = [[pow(r, j) for j in range(high + 1)] for r in edges]
    co = [UNIT * 1000 ** (high - j) for j in range(high + 1)]
    den = poly.den * 1000**high
    vals = {}
    lost = 0
    for exp, w in poly.p.items():
        total = sum(exp[1:])
        assert total >= k and (n == 3 or exp[-1] == 0)
        z = w * co[total] * mult[0][exp[1]] * mult[1][exp[2]]
        if n == 3:
            z *= mult[2][exp[3]]
        t = z // den
        if t == -1:
            lost += 1
        elif t:
            assert abs(t) < 2**60
            vals[exp[: n + 1]] = t
    assert vals and lost < 2**40
    vals[(0,) * (n + 1)] = -lost
    return vals


def face(vals, anchor, k, n):
    lim = [max(exp[i] for exp in vals) for i in range(n + 1) if i != 1 + anchor]
    t = max(sum(exp[1:]) for exp in vals) - k
    mat = np.zeros((lim[0] + 1, t + 1, *[z + 1 for z in lim[1:]]), dtype=np.int64)
    for exp, w in vals.items():
        if sum(exp) == 0:
            mat.flat[0] += w
            continue
        e = exp[1:]
        idx = (exp[0], sum(e) - k) + e[:anchor] + e[anchor + 1 :]
        if idx == (0,) * (n + 1):
            mat.flat[0] += w
        else:
            assert mat[idx] == 0
            mat[idx] = w

    for i in [0] + sorted(range(1, n + 1), key=lambda j: -mat.shape[j]):
        mat = to_bernstein(mat, i)
    return mat


def halve(a, i):
    v = np.moveaxis(a, i, 0)
    assert int(a.max()) < 2**61 and int(a.min()) > -(2**61)
    n = len(v) - 1
    left = np.empty_like(v)
    right = np.empty_like(v)
    for k in range(n + 1):
        left[k] = v[0]
        right[n - k] = v[-1]
        if k < n:
            v = (v[:-1] + v[1:]) >> 1
    return tuple(np.moveaxis(x, 0, i) for x in (left, right))


def which(a):
    # Select a direction with large upward curvature near a small coefficient.
    idx = np.unravel_index(a.argmin(), a.shape)
    best = 0
    axis = None
    for i, j in enumerate(idx):
        if j == 0 or j + 1 == a.shape[i]:
            continue
        row = a[idx[:i] + (slice(None),) + idx[i + 1 :]]
        gap = int(min(row[0], row[-1]) - row[j])
        if gap >= best:
            best = gap
            axis = i
    return axis


def certify(a, joint=None, depth=0, counts=None):
    if counts is not None:
        counts[depth] += 1
    if a.min() > 0 or (joint is not None and joint.min() > 0):
        return True
    axis = which(a)
    if axis is None or depth > 64:
        return False
    for u, v in zip(
        halve(a, axis), halve(joint, axis) if joint is not None else (None, None)
    ):
        if not certify(u, v, depth + 1, counts):
            return False
    return True


def poly_test(row, other):
    neg = min(row[1], other[1])
    pos = min(row[2], other[2])
    triple, pair, square = nonlinear(row, other)
    cnt = Counter()
    for n in (2, 3):
        for edges in product((-neg, pos), repeat=n):
            polys = [(pair, 2), (square, 4)] if n == 2 else [(triple, 4)]
            vs = [(orthant(p, edges, k), k) for p, k in polys]
            for i in range(n):
                if n == 2 and i == 1:
                    continue  # handled by symmetry of pair and square
                m = [face(v, i, k, n) for v, k in vs]
                assert certify(*m, counts=cnt), (row[0], edges, i)
    return cnt


# The scalar nonlinear estimate for d >= 3/5.
def sector_test():
    caps = [
        (600, 700, 1300, 2),
        (700, 800, 1300, 4),
        (800, 850, 1200, 4),
        (850, 900, 1100, 4),
        (900, 1000, 1000, 4),
    ]
    counts = Counter()
    for lo, hi, bound, den in caps:
        l, u, _, _ = variables()
        d = (lo + (hi - lo) * l) / 1000
        T = sum(
            ((-1) ** (j + 1) * (1 - (j - 1) * d) * u**j) / factorial(j)
            for j in range(1, 20)
        ).reduced()
        g = sum(
            ((-1) ** (j + 1) * (1 - j * d) * u**j) / factorial(j) for j in range(1, 20)
        ).reduced()
        R = u - T
        a = Poly(5, den)
        b = (1 - d) / 2
        D = a * g**4 + (den * T**4) / 20 - d**2 * u**2 * g**2
        expr = (
            d * (u * R - 4 * R**2 / 3 - 3 * D / 8 - b * T**3)
            - 3 * b**2 * T**4 / 4
            - u**4 / 100000
        ).reduced()
        assert all(i >= 4 for (_, i, x, y) in expr.p)
        for size in (-bound, 1800):
            A = np.zeros(
                (1 + max(k[0] for k in expr.p), 1 + max(k[1] - 4 for k in expr.p)),
                dtype=np.int64,
            )
            for (p, i, x, y), v in expr.p.items():
                assert x == 0 and y == 0
                A[p, i - 4] = (UNIT * v * size**i) // (expr.den * 1000**i)
            for k in (0, 1):
                A = to_bernstein(A, k)
            cc = Counter()
            assert certify(A, counts=cc), (lo, hi, size, cc)
            counts.update(cc)
    print(
        "Scalar nonlinear test on [0.6,1]",
        sum(counts.values()),
        "cells including subdivisions",
    )


# Exact rational boxes strictly between the two curves.


GEOM = 10**54


def log_ratio(v, w, n):
    """Integer enclosure of 2*atanh(v/w) on [0,1/3]."""
    Z = GEOM
    assert 0 <= 3 * v <= w and w > 0
    z = v * Z // w
    t = z * z // Z
    p = z
    a = 0
    for j in range(1, 2 * n, 2):
        a += p // j
        p = p * t // Z
    # In grid units the errors in t,p are <=2,<=3, respectively.
    # Bound the tail before the factor two by 2*(p+3).
    return 2 * a, 2 * (a + 4 * n + 2 * (p + 3))


LN_TWO = log_ratio(1, 3, 44)


def tauL(a, b):
    # c=a/b. Compute L(c)=c log(1+(c-1)/(c^2+1)).
    Z = GEOM
    v = (a - b) * b
    l, h = log_ratio(v, 2 * (a * a + b * b) + v, 26)
    l = a * l // b
    h = up(a * h, b)
    assert 0 < l <= h < Z
    k = 0
    while 2 * l <= Z:
        k += 1
        l *= 2
        h *= 2
    # -log(L) = k log(2) - log(l/Z) + log(l/h_actual)
    low, high = log_ratio(Z - l, Z + l, 22)
    low += k * LN_TWO[0]
    high += k * LN_TWO[1]
    return low - up(Z * (h - l), l), high


def geom_atan(z):
    Z = GEOM
    assert 0 <= z <= Z // 2
    t = z * z // Z
    p = z
    a = 0
    for j in range(1, 50, 4):
        a += p // j
        p = p * t // Z
        a -= p // (j + 2)
        p = p * t // Z
    return a - 156, a + 156 + p // 53 + 1


def gpi():
    Z = GEOM

    # Machin with longer sums
    def at(k):
        a = sum(
            Z // ((4 * j + 1) * k ** (4 * j + 1))
            - Z // ((4 * j + 3) * k ** (4 * j + 3))
            for j in range(14)
        )
        return a - 28, a + 28 + up(Z, 57 * k**57)

    u, v = at(5)
    x, y = at(239)
    return 16 * u - 4 * y, 16 * v - 4 * x


GPI = gpi()


def hopf(a, b):
    Z = GEOM
    x = isqrt((a - b) * Z * Z // (a + b))
    lo, hi = GPI
    if 2 * x <= Z:
        u, v = geom_atan(x)
        l, h = lo - 2 * (v + 1), hi - 2 * u
    else:
        z = (Z - x) * Z // (Z + x)
        u, v = geom_atan(z)
        l, h = lo // 2 + 2 * (u - 2), up(hi, 2) + 2 * (v + 1)
    w = isqrt((a - b) * (a + b) * Z * Z // (b * b))
    assert w > 0 and l > 0
    return l * Z // (w + 1), up(h * Z, w)


def geometry(N=1000001, emit=False):
    G = N**4
    D = 10**18
    B0 = GEOM // D
    lo = 0
    hi = up(GPI[1] * 10 * G * D, GEOM * N * N)
    records = sha256()
    prev = None
    for j in range(1, N + 1):
        a = G + 49 * j**4
        low_l, high_l = tauL(a, G)
        low_t, high_t = hopf(a, G)
        if prev is not None:
            b, l0, l1, t0, t1 = prev
            bot = up(l1, B0) + 1
            top = low_t // B0 - 1
            assert G < b < a and 0 < bot < top
            lo += (a - b) * (top - bot)
            hi += (a - b) * up(t1 - low_l, B0)
            desc = f"{b} {a} {bot} {top}\n"
            records.update(desc.encode("ascii"))
            if emit:
                sys.stdout.write(desc)
        prev = (a, low_l, high_l, low_t, high_t)
    assert a == 50 * G
    print("Inside the Smith gap", N - 1, "rectangles. Coordinate denominators", G, D)
    print("SHA256 of rectangle records", records.hexdigest())
    print("Lower area and upper envelope", F(lo, G * D), F(hi, G * D))
    assert 0 < lo < hi and 10000 * lo > 9999 * hi
    return F(lo, G * D)


# Rows: 1000*d, 1000*m, 1000*M, then the parameters in units of 10^-10.
ROWS = """
0 536 812 -18835310154 7556389142 17591358952 3593407288 18061217411 2644420445 -2691639149 1328432029 -310021653 -154708324 7070582 -2687559307 -48292235 1469022234 1294030319 2730808934 264043 -785979211 -1681631636 -957323797 -1573478422 53640361 -97818116 449050046 261024750 153497021 343032499 -855841387 -139046594 -325287257 101381675 -748045499 797787908 3137198386 34415403 -354342801 -59907913 779191564 -271580040 -2502950806 -3406477615 0 1083104919 -309221385 -192911904 95118100 204075144 2380813880 820527869 -28903766 -490363929 283242549 0
20 559 854 -18707695488 7381523032 17311421686 3713450222 18233341156 2478623584 -2499533127 1258965126 -318556652 -219304844 35219325 -2597166457 -58556970 1266322967 1109038035 2490857048 118529529 -716978574 -1323091947 -818273208 -1278568201 13885567 -3587482 394713016 290732497 157083655 284785810 -806006268 -66894896 -418132187 72821872 -628152963 769168001 2673319668 135872457 -380428142 -33561523 739763616 -296579801 -2297448174 -2679337317 156977964 1298739982 -205500438 -365032239 89294805 423527625 1687555757 577911314 -305589857 -502532964 158742379 82002914
40 584 899 -18585825600 7205977961 17100255892 3835289129 18403360594 2331611408 -2333095230 1166657630 -291150075 -250705195 52316426 -2477795452 -71763565 1126729236 942422181 2289993015 177248334 -619468465 -1070296009 -688868046 -1084981067 10991827 0 348111748 279292418 163774594 251376254 -756843779 -74163964 -501798491 102075066 -548491832 724155767 2358766784 173568649 -328822913 -18099907 692355143 -295998119 -1935714777 -2062833210 165430756 1375198982 -229862211 -431057966 83367672 350812835 1214273702 342890475 -324199202 -497698677 139560219 110989466
60 609 946 -18465953181 7007558977 17072161699 3948304278 18559041040 2183934541 -2166738163 1106976252 -305714289 -320880163 70657062 -2394588402 -75159057 1038481782 827582891 2112697365 245624397 -566556708 -874042581 -612859918 -910772187 -8556906 -6282128 295105804 235937541 171579468 224641295 -695536765 -116756136 -581712799 146555208 -417616288 680536777 2101340412 325111155 -316515148 9168851 618196150 -316115337 -1624478350 -1848969683 78000933 1405131242 -276794237 -525990437 89765672 326763100 914517045 375550324 -328946590 -482248429 109297924 171872054
80 636 994 -18254803373 6812144025 16845818632 4051524225 18653316462 2047503722 -1942299400 983127623 -300559839 -388450066 86089812 -2322640208 -65238808 967278364 774391380 1950580482 266836169 -536650301 -804305279 -535695297 -759006944 -19908271 37118763 240466625 237731599 116273009 184446431 -655647402 -96274048 -669803271 113018253 -303792472 603756455 1947847596 539004150 -410182301 0 521371325 -315871814 -1456583138 -1812868597 0 1491386694 -201668556 -554146617 123239168 280147714 779291812 497864419 -463877000 -439482481 92762634 210106068
100 663 1045 -17974220387 6574316746 16756008289 4134687672 18684397061 1915344399 -1732371431 854003990 -280024210 -358758768 98685491 -2154571939 -47511784 873373251 722234870 1797305439 216968503 -505289103 -709656666 -452489741 -688029281 -25952131 51097144 194233733 166170152 51577124 149027392 -610885763 -56924166 -571630285 73041644 -283316269 525394720 1743508390 581410706 -436117406 18358162 443397998 -237062623 -1363340142 -1677867457 22223149 1154126174 -111537637 -430518464 86127044 288376668 712777788 453942823 -459762690 -248044177 31073725 159564045
120 691 1097 -17740615900 6362976121 16663735197 4221993046 18740701756 1792819273 -1528148645 753338238 -280813685 -364786368 104328176 -2029977566 -37110060 803757566 673241588 1642965304 185088886 -485900623 -608988262 -359647459 -611208439 -31433361 68779187 146745035 114364686 -6067100 125933107 -552477900 -54686008 -563986276 57511669 -215485571 441894893 1598416398 652072851 -499503255 18414842 355323732 -240148774 -1280316721 -1486507155 152524805 990809832 -85307700 -405508849 116773943 277375345 616123411 353471125 -522171083 -141599349 29930010 181288331
140 719 1151 -17584124046 6165827861 16716843049 4312821942 18839330995 1687213656 -1399569592 679600676 -258471840 -340746976 110733540 -1885740188 -36527622 681174086 608816598 1473123333 143781725 -429927690 -536790724 -288639528 -558696254 -57568043 124500287 69918191 99289309 -53840247 113403245 -497362662 -53202860 -544737501 55933576 -184567675 394582006 1393349810 647149027 -461127491 -12537749 328002579 -214947371 -1153680981 -1310547744 229666321 829580014 -52224164 -345320633 102412183 239615115 610752998 250903638 -590272227 -154552012 70102186 163544094
160 749 1206 -17317243301 5944563837 16697773995 4378802807 18849097051 1580366388 -1252112985 589266758 -230010799 -330803667 114349083 -1757320321 -69673071 583375441 534097702 1313063816 113806093 -359177008 -440936744 -211721164 -503114375 -44075862 118252601 25953303 79324586 -82768703 106761286 -434449846 -38082412 -524790211 28841738 -128057040 319394976 1139296942 683732426 -464985539 -9615700 288179732 -198727777 -994003168 -1053673094 261044244 627547361 0 -316644639 105364222 230665743 455413077 193441818 -550238961 -75304934 38989070 156160248
180 779 1262 -17103192089 5753424727 16655535055 4452687097 18892017548 1486763576 -1142485515 513597418 -194030663 -354234881 115525526 -1673544175 -93335082 545425248 456152982 1181238188 110526774 -292379408 -389777203 -170082141 -424822577 -34636332 93144979 17590780 68281251 -73129242 88976499 -407123739 -56977294 -568069791 13784200 -74791813 280578748 999629506 734630756 -466367823 -2639054 264431072 -185691118 -850064544 -933043956 202242510 602053832 29248443 -310463380 102552453 190608476 374222032 188151774 -495099518 -69802425 24100366 149355554
200 809 1319 -16865701311 5544710524 16721173104 4505863816 18899934887 1395212598 -1019058438 445098896 -177401990 -338444267 113313005 -1553775444 -125889074 490221455 400692924 1067885482 81860032 -261207806 -317411128 -87942110 -397834861 -18933488 77883105 -3234217 39140892 -101072978 85469008 -379712223 -51760903 -548316740 -4160643 -59470783 228568662 849104490 802064646 -500795709 -16926976 246980490 -158371349 -796784136 -718598272 288801255 458963824 52662807 -268243280 95241255 194511774 278886609 88098488 -475169646 4782045 6869970 130655250
220 840 1376 -16425669329 5305697451 16530423780 4523684102 18751583542 1300953320 -893710307 354040582 -137032137 -302038119 112383501 -1411934644 -90701852 426838261 351105271 942031579 64741634 -224569370 -249740666 -72028278 -330418606 -21063357 66517534 -7608149 35007885 -84421795 65448446 -347357839 -55478285 -465384061 5043796 -62465669 199880264 738642944 682648954 -420786809 -14696658 198846870 -123808186 -654346132 -582289362 230207096 337132695 22688455 -206328913 71534513 148847913 211278531 76003279 -352889054 0 15946538 101880350
240 871 1432 -15912804245 5052843282 16302184409 4515321241 18530263923 1206079401 -756024532 271370666 -110250129 -261973877 107567062 -1270924159 -57566154 362157866 309119219 823836297 50323907 -189276519 -206206188 -54815272 -265799779 -24344487 60639491 -14343772 36756446 -71549460 45608723 -308526661 -46247604 -403951604 6408950 -59696409 160267352 629842868 592172074 -325434802 -15787394 139450372 -99174824 -545406567 -479386808 184771474 270086596 6869863 -163459625 59657009 121076631 160045641 59234567 -268497365 -28747485 21059647 90560251
260 902 1487 -15433873558 4820229214 16064035580 4506209320 18322290115 1120747534 -644632005 205923043 -87004949 -240741126 104668923 -1158307622 -47615239 307005493 257523189 720500758 48341460 -147117076 -167773415 -47843221 -202516144 -22950593 45098715 -11250154 37818060 -54830722 26886935 -282468901 -57276832 -342336894 14199830 -52012069 128700513 499980285 520388807 -242961674 -16842560 103796117 -66445325 -394182375 -377524231 95111197 211929071 0 -132442667 43090778 78002670 100265276 70373932 -172443950 -47432378 20414575 76633424
280 934 1540 -14966715901 4595757862 15844645245 4487074400 18107169286 1041595047 -537958236 152237738 -72796478 -233938935 99633689 -1066425679 -30829164 275469673 222388632 640953121 50135082 -116019122 -141602078 -41413993 -147244768 -28235743 33657647 -10556340 30530166 -46806071 6827289 -269443119 -75762620 -305778795 15341036 -44072086 102937778 414837145 499924466 -155556875 -12095663 62420568 -42593925 -293409357 -332147329 6758803 171351300 5649886 -113142020 33450332 49043590 65677759 93026017 -108820604 -81775464 13024054 75293750
300 965 1591 -14285427897 4320645279 15511986366 4408641158 17700761090 957519696 -430917298 92472707 -53177228 -213494897 93365476 -957739279 -13124345 237273228 188050423 552511381 49345533 -91516321 -111004514 -34587902 -94632972 -27037752 21668633 -6909010 22981113 -37396229 -7204598 -249176212 -80731924 -275063330 13802577 -44436571 77392990 345577058 440381793 -87943342 1808539 27593241 -20184506 -209450756 -261320782 -37158971 147200678 9712447 -84955523 23778863 22951216 35055638 90160807 -65982150 -87595097 5241066 62876779
320 996 1639 -14007229201 4173391730 15269151342 4424816102 17622634075 903797581 -394482116 68869190 -37718004 -205928494 89890274 -888616903 -21716884 213554588 136076798 482041801 56235279 -59522293 -62462560 -31646585 -52528765 -26849694 5218132 -9366745 4147910 -21769717 -18868822 -224401088 -70814423 -266732909 -11340150 -26533907 74946729 251605077 339880264 -81071002 52197131 31934889 -17673545 -166099420 -155283235 -15788931 105127437 50443053 -90237716 17445871 25618893 8263117 52900857 -36718847 -67968099 -34208263 58380489
340 1027 1683 -13589796119 3989266437 14991098232 4393778590 17412473619 845792211 -341564034 42208994 -26830219 -182972028 85205411 -801961263 -14169421 184506770 112361913 420016324 49473098 -51787313 -57412755 -27562078 -24729411 -24727617 3626079 -5544989 5340020 -16055994 -26359426 -202913394 -74163179 -237240201 -3417860 -28616722 67518196 194098395 294097567 -39877214 66522807 22869885 -10513135 -130836671 -122707071 -34105950 82125946 49779306 -75506379 11638985 22820614 0 39971685 -7662987 -66570298 -42285324 50003503
360 1057 1722 -13171137652 3816874477 14643228349 4358294142 17193117544 792243513 -298263557 21180983 -17172755 -164133560 79690929 -724439271 -19070475 160333736 81370582 354744605 45454526 -37126276 -41007111 -27730529 0 -20527232 -4896022 -453070 0 -6123868 -30197880 -188478803 -71606196 -210833853 -4154213 -34282225 60048330 130681558 234411304 -39148062 78103917 28209179 -5700648 -87935373 -74130571 -33801754 52048058 52987313 -66244323 8894314 15998092 -12564285 29814028 14853997 -45942892 -50113154 41665073
380 1086 1755 -12735849504 3649383479 14238287889 4311094283 16948847433 742142842 -264603179 3822234 -7667172 -146437054 74161754 -652053134 -17925782 131410461 55380656 299583328 43367084 -24184190 -20696531 -26857002 16631354 -18766256 -8785198 1133943 -5823756 797209 -31345699 -176505691 -71112602 -192784392 -2001742 -41564670 59677116 74013104 187651430 -8210639 86688831 32409821 -1600473 -51020039 -39412510 -25911189 29868272 43516570 -58517818 4743635 9739751 -16766193 22376985 15760334 -36103653 -47886715 34656109
400 1114 1782 -12140250129 3437108736 13839358694 4202133436 16542780199 685843422 -209887981 -12071842 -5584603 -112897836 67991290 -561634472 -25630111 111233720 45069023 239140334 35323797 -18705712 -11445378 -31655298 31062943 -12989297 -10765206 891089 -7588609 5947836 -31664700 -154616619 -50554039 -159877706 5896971 -54826988 42810587 44619869 168794998 -49379822 76959312 33230420 2986142 -33476872 -1183312 -20688961 -421144 48081270 -47738434 4431266 5927267 -36482225 17312286 18098120 -7943711 -47777113 28294195
420 1141 1802 -11679983388 3273092914 13404944472 4123624394 16246834606 641996048 -167699393 -23588295 -4190423 -109198679 61412692 -511891171 -34909202 104241403 39637904 199947632 32577268 -11135217 6507756 -38730074 40751551 -8389075 -15758955 -1009681 -13705384 11139569 -31348982 -144152762 -56812283 -149175301 -1783791 -50224378 33614427 17216679 176853637 -88475054 75281401 36553143 -1663224 -21702244 41642708 -1913419 -29374238 51797557 -50376631 7811473 7333097 -60117673 11365256 12357318 19750483 -47559476 26826693
440 1166 1814 -11254361733 3120033989 13001851765 4036987977 15965003497 602009071 -138964553 -23851205 -6222099 -85592318 56146534 -445955707 -35164896 91274397 33607632 153726942 24029639 -15176052 10953011 -40992186 54984570 -4083283 -12746974 -1435464 -15570117 12932881 -33835063 -129311985 -42416261 -126349017 5857893 -61480863 37763642 5858672 147339270 -116760438 69990680 46557142 -26930063 -27923939 68656325 18742005 -42726310 52737350 -67370018 18242634 13404301 -71080258 -2602810 19360209 30346509 -47263013 32871607
460 1188 1817 -10915289326 3009072552 12450472138 3973091022 15757371833 571572517 -85207083 -26881454 -15245164 -75241275 52038033 -399641728 -34308639 76167470 19165152 128347822 16401857 -18976946 24375934 -36481279 58855250 -248264 -7338488 -1752587 -16070872 14431151 -34305561 -121183067 -46026680 -117421271 12731219 -66754294 23373785 -23692455 114120912 -101373715 79193191 32975134 -33164167 -24695237 125170185 64544476 -59731114 32480425 -67306036 24744088 21885131 -89505376 -32900191 10588873 36226790 -40307771 36557531
480 1209 1814 -10423873061 2862642639 11846788307 3855438354 15397361183 537355235 -43614559 -30199258 -19964856 -65850279 47190472 -354061490 -31917614 62680491 6134160 101468109 9831063 -23768582 26677757 -25550209 64251789 3022263 -2959071 1586459 -17640084 12617931 -34567557 -110085907 -43413274 -99006754 12018019 -68148740 12349535 -53439550 81060360 -82590310 88212218 21878390 -36692147 -32195239 99625560 86020064 -55875637 19648236 -68449497 28463431 35662141 -68225182 -38646785 12895077 32478259 -37050848 39505522
500 1226 1817 -9950680537 2736353131 11154346572 3754435222 15055441960 507142910 -32149179 -24058186 -21083919 -58420688 41951271 -314951339 -24421669 53186660 158258 74370829 4995589 -27129221 24724173 -16003951 64877549 4071439 239702 2895762 -16904266 10372972 -31786795 -108181995 -44225267 -92789136 12865890 -76693304 22348233 -60717098 50321125 -67697295 101594868 25811675 -44098706 -32588528 65584600 84427817 -35597627 11399240 -76856184 29156189 38381484 -43425039 -34263408 13704157 24287460 -37376681 42732238
520 1241 1812 -9164588318 2505341856 10664344678 3539059876 14395104467 463660521 -1028238 -17336869 -27351715 -45158932 36636822 -263025533 -19643263 34013803 -2660066 47268153 -1985907 -29353806 19757502 -8023686 64529087 6495254 4535792 2929700 -12083893 7257809 -29319957 -96254432 -28531830 -71769104 8223313 -81222925 20005074 -72284978 33566970 -38792274 86137016 23666981 -51788401 -33618980 46639361 78974076 -25898243 1185096 -79576048 32273175 41472570 -32798516 -37676511 17418177 14343176 -27400618 43919858
540 1252 1799 -8571009951 2367748979 9834964411 3392869794 13918357654 437840956 41525183 -27510380 -29182562 -39708948 32314275 -230144321 -16608900 19791597 5134890 30872502 -4874228 -25729821 20391284 -2891483 57115485 7424782 5578226 -804853 -8160245 4092308 -24157494 -91730176 -30043837 -59035876 9295490 -85988524 2869010 -77313214 45476172 -6365820 68651850 3952903 -36615136 -20347758 36068142 75547364 -17478443 -15076469 -62018011 28247738 36310948 -29187269 -35173178 8536739 3770103 -14052811 39729785
560 1259 1777 -8122821072 2273245525 9264833147 3453607271 13679245824 419649769 53996734 -20726661 -33050272 -31639462 28360079 -200223055 -18599070 14676344 1108356 15643865 -3228792 -19148649 24424901 -1410401 51177747 6979171 2617876 -2354741 -7613245 4915507 -20432335 -87485467 -25677063 -51156575 13331435 -94088730 -1332015 -86141077 34969236 -8542051 66223122 1541230 -38718144 -24172991 20532061 77974048 -13652714 -8157389 -62065851 30244134 41028712 -21523644 -36335755 12851677 1712972 -17899539 40923175
580 1262 1747 -7539718921 2145440247 8827551870 3588847721 13373625040 399945823 79041999 -16232668 -39577860 -27022391 23452596 -173587644 -18738979 8366131 8554274 4694230 -2732042 -15588359 25120432 44448 41974853 7115149 3077795 -5342067 -5704675 2279192 -15450681 -84113828 -22704655 -47695450 11953144 -99902469 -5247803 -74449801 41223362 -16036451 47735574 -1028117 -33700013 -23124573 20701773 86008015 -15818097 -11067159 -50117776 28221981 38282080 -20919600 -39283773 7026427 3148334 -9792191 34948010
600 1261 1710 -5661373615 1736536995 9620441490 4720142735 12635988101 350222954 39801235 -25791477 -11151881 -12349574 15862249 -124634029 0 0 11398323 -12310496 234491 -1341832 1030540 -668103 12918628 -66402 0 0 0 0 0 -68554939 1051828 -2087518 0 -100821514 15731132 -5363422 0 0 262219 13468936 -863093 0 0 0 0 -735505 -1761062 -408350 0 -1756381 0 0 0 0 0
"""


def main():
    rows = [list(map(int, line.split())) for line in ROWS.strip().splitlines()]
    assert len(rows) == 31 and all(
        len(r) == 56 and r[0] == 20 * i for i, r in enumerate(rows)
    )
    bounding_boxes(rows)
    sector_test()
    spectral()
    fcounts = Counter()
    pcounts = Counter()
    for row, other in zip(rows, rows[1:]):
        fcounts.update(Freq(row, other).run())
        pcounts.update(poly_test(row, other))
    print("Frequency cells for d <= 3/5", sum(fcounts.values()), dict(fcounts))
    print(
        "Bernstein boxes for pairs and triples, including subdivisions",
        sum(pcounts.values()),
        "maximum depth",
        max(pcounts),
    )
    area = geometry(emit="--boxes" in sys.argv)
    print(json.dumps({"interval": [str(area), str(area)]}))


if __name__ == "__main__":
    main()

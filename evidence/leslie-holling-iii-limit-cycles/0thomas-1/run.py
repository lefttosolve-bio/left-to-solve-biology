"""Five hyperbolic limit cycles. Python 3.12, assertions required."""

import json
from fractions import Fraction as Q
from math import ceil, isqrt, lcm

if not __debug__:
    raise RuntimeError("Enable assertions")
S = 10**80
A = Q(".483192065")
B = Q("1.049153416")
s = Q(".99022810793")
a = 100 / (A * B)
b = Q("-0.99") - 1 / A - 1 / B
m = a * (1 - A / 100) * Q(".99") * (1 - B / 100)
# r=h_model=1 and K=100. Here h is only the integration step.
h = A * B / 25
assert 0 < A < 1 < B < 100 and min(s, a, m) > 0 and b * b < 4 * a
p0, p1, p2, p3, n, w0, w1, w2 = C = (
    h,
    h * (b - Q(".01")),
    h * (a - b / 100 - m),
    -h * a / 100,
    h * m,
    h * s,
    h * s * b,
    h * s * a,
)
for x in (A, Q(1), B):
    assert p0 + x * (p1 + x * (p2 + x * p3)) == 0
L = lcm(*(q.denominator for q in C))
coeff = [int(q * L) for q in C]


class Box:
    def __init__(self, l, r):
        assert l <= r
        self.l = l
        self.r = r

    def __add__(x, y):
        if isinstance(y, Box):
            return Box(x.l + y.l, x.r + y.r)
        return Box(x.l + y, x.r + y)

    __radd__ = __add__

    def __neg__(x):
        return Box(-x.r, -x.l)

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return -x + y

    def __mul__(x, y):
        if isinstance(y, Box):
            p = x.l * y.l, x.l * y.r, x.r * y.l, x.r * y.r
        else:
            p = x.l * y, x.r * y
        return Box(min(p), max(p))

    __rmul__ = __mul__

    def __abs__(x):
        return max(-x.l, x.r)

    def scaled(x, k):
        return (int((x.l * 10**k).__floor__()), ceil(x.r * 10**k))

    def sign(x):
        return int(x.l > 0) - int(x.r < 0)

    def pad(x, e):
        return Box(x.l - e, x.r + e)


def conv(x, y, k):
    return sum(
        x[i] * y[k - i] for i in range(max(0, k + 1 - len(y)), min(k + 1, len(x)))
    )


def jet(x, z, N=40):
    a0, a1, a2, a3, c, d0, d1, d2 = coeff
    X, Z = [x], [z]
    Y, U, V, T = [], [], [], [0]
    # U,V coefficients have denominator L*S**3. The defect uses L*S**4.
    D = L * S**3
    err = loss = 0
    for k in range(4 * N + 1):
        if k <= 2 * N:
            Y.append(conv(X, X, k))
        if k <= 3 * N:
            x1 = S * S * X[k] if k <= N else 0
            x2 = S * Y[k] if k <= 2 * N else 0
            x3 = conv(Y, X, k)
            nx = c * conv(Y, Z, k)
            wz = (
                (d0 * S * S * Z[k] if k <= N else 0)
                + d1 * S * conv(X, Z, k)
                + d2 * conv(Y, Z, k)
            )
            U.append((a0 * S**3 if k == 0 else 0) + a1 * x1 + a2 * x2 + a3 * x3 + nx)
            V.append(U[k] - wz)
            # T is the primitive of the trace along the approximate solution.
            tr = (a1 - d1) * x1 + (2 * a2 + c - d2) * x2 + 3 * a3 * x3 + nx + 2 * wz
            if k == 0:
                tr -= d0 * S**3
            T.append(tr // (L * S * S * (k + 1)))
        f = conv(X, U, k)
        g = (S * V[k] if k <= 3 * N else 0) - conv(Z, V, k)
        if k < N:
            d = (k + 1) * D
            X.append(f // d)
            Z.append(g // d)
            f -= d * X[-1]
            g -= d * Z[-1]
        err += abs(f)
        loss += abs(g)
    return X, Z, T, Q(err, S * D), Q(loss, S * D)


def cover(X):
    return Box(
        Q(X[0] + sum(min(t, 0) for t in X[1:]), S),
        Q(X[0] + sum(max(t, 0) for t in X[1:]), S),
    )


def value(X, t):
    v = 0
    for c in reversed(X):
        v = c + v * t // S
    return Q(v, S)


def up(x):
    return Q(ceil(S * x), S)


def hits(start, e):
    """Start on z=0 with x in start +/- e. Bound the first full return."""
    x, z = int(S * start), 0
    assert Q(x, S) == start
    total = Box(0, 0)
    prev = 0
    other = None
    w = Q(1, 50)
    for k in range(1500):
        X, Z, T, rx, rz = jet(x, z)
        u, v = Q(x, S), Q(z, S)
        j = (1 - v) * (p1 + u * (2 * p2 + 3 * p3 * u) + (2 * (n - w2) * u - w1) * v)
        W = Q(max(1, isqrt(int(abs(j / (n * u**3)) * 10**24))), 10**12)
        e = up(e * max(1, w / W))
        w = W
        r = max(10 * e, Q("1e-7"))
        x = cover(X).pad(r)
        z = cover(Z).pad(w * r)
        assert x.l > 0 and z.r < 1
        P = p0 + x * (p1 + x * (p2 + x * p3))
        Px = p1 + x * (2 * p2 + 3 * p3 * x)
        M = n * x * x
        R = (n - w2) * x * x - w1 * x - w0
        Rx = 2 * (n - w2) * x - w1
        U = P + M * z
        V = P + R * z
        F = x * U
        G = (1 - z) * V
        j11 = U + x * (Px + 2 * n * x * z)
        j22 = (1 - z) * R - V
        H = w * x * M + (1 - z) * (Px + Rx * z) * (1 / w)
        # Logarithmic norm in the coordinates (x,z/w).
        lam = max(0, max(j11.r, j22.r) + abs(H) / 2)
        assert lam < 4
        c = Q(ceil(lam * 10**10), 32 * 10**10)
        e = up((e + rx + rz / w) / (1 - c) ** 32)
        assert e < r
        tx = Px + x * (2 * p2 + 6 * p3 * x) + Rx + (6 * n * x - 2 * Rx) * z
        tz = 3 * M - 2 * R
        de = up(e * (abs(tx) + w * abs(tz))) + Q(2 * len(T), S)
        x, z = sum(X), sum(Z)
        end = Box(Q(z, S), Q(z, S)).pad(e * w).sign()
        assert end
        if not cover(Z).pad(e * w).sign():
            sign = G.sign()
            assert sign
            if k == 0:
                assert sign == end == -1
            elif end != prev:
                assert sign == end
                l, r = 0, S
                for _ in range(S.bit_length()):
                    t = (l + r) // 2
                    if sign * value(Z, t) > 0:
                        r = t
                    else:
                        l = t
                dt = (abs(value(Z, t)) + e * w + Q(len(Z), S)) / (sign * G).l
                y = value(X, t)
                cross = Box(y, y).pad(e + Q(len(X), S) + dt * abs(F))
                I = (total + value(T, t)).pad(de + dt * abs(j11 + j22))
                if sign == 1:
                    assert other is None and cross.r < A
                    other = cross
                else:
                    assert other is not None and cross.l > A
                    return other, cross - start, I
        else:
            assert end == prev
        prev = end
        total = (total + Q(sum(T), S)).pad(de)
    raise ArithmeticError


centers = [
    ".974789403621158396888915995855683977",
    "1.076496284961313116445011757381503822",
    "1.077077961869790708446586438509994114",
    "1.079431118863530537435330127112723208",
    "1.087493478854498701959209815868094566",
]
rad = Q("1e-24")
left = right = A
count = 0
for text, expected in zip(centers, [1, 1, -1, 1, -1], strict=True):
    mid = Q(text)
    assert right < mid - rad and mid + rad < 100
    assert mid + rad < 1 if count == 0 else mid - rad > B
    print("Center", text)
    for offset in (-1, 1, 0):
        other, gap, I = hits(mid + offset * rad, 0 if offset else rad)
        assert (
            other.r < left and gap.sign() == expected * offset and I.sign() == expected
        )
        if offset:
            print("  endpoint", offset, "gap * 10^34", gap.scaled(34))
        else:
            print(
                "  other x * 10^12",
                other.scaled(12),
                "log multiplier * 10^9",
                I.scaled(9),
                flush=True,
            )
    left, right = other.l, mid + rad
    count += 1
assert count == 5
print(json.dumps({"interval": [str(count)] * 2}))

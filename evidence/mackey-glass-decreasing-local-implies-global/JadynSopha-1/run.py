"""Mackey–Glass decreasing feedback. Run with Python 3.12, assertions enabled.
All endpoints are integers in units of 10^-24. See README.md for the reduction.
"""
from functools import lru_cache
from math import isqrt
import json
# Integer enclosure using a common denominator
S = 10 ** 24


def ceil(a, b):
    return -(-a // b)


class I:
    __slots__ = ('l', 'h')

    def __init__(self, l, h=None):
        self.l = l
        self.h = l if h is None else h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, b):
        if isinstance(b, int):
            return I(self.l + b * S, self.h + b * S)
        return I(self.l + b.l, self.h + b.h)
    __radd__ = __add__

    def __sub__(self, b):
        return self + -b

    def __rsub__(self, b):
        return b + -self

    def __mul__(self, b):
        if isinstance(b, int):
            return I(self.l * b, self.h * b) if b >= 0 else I(self.h * b, self.l * b)
        a, c = (self.l, self.h)
        d, e = (b.l, b.h)
        z = (a * d, a * e, c * d, c * e)
        return I(min(z) // S, ceil(max(z), S))
    __rmul__ = __mul__

    def __truediv__(self, d):
        if isinstance(d, int):
            assert d > 0
            return I(self.l // d, ceil(self.h, d))
        return self * recip(d)

    def __repr__(self):
        return str((self.l, self.h))

    def maxabs(self):
        return max(abs(self.l), abs(self.h))

    def square(self):
        return I(0 if self.l <= 0 <= self.h else min(self.l ** 2, self.h ** 2) // S, ceil(self.maxabs() ** 2, S))

    def halves(self):
        mid = (self.l + self.h) // 2
        assert self.l < mid < self.h
        return (I(self.l, mid), I(mid, self.h))


def recip(a):
    assert a.l > 0
    return I(S * S // a.h, ceil(S * S, a.l))
ONE = I(S)


@lru_cache(maxsize=80000)
def coeffs(bl, bh, cl, ch):
    b, c = (I(bl, bh), I(cl, ch))
    # L=1+z+ sum d_k z^k
    d = [ONE, ONE]
    for i in range(1, 20):
        d.append(d[-1] * (2 + c - i * b) / (i + 1))
    return d


def series(b, c, z):
    """Enclose the removable quotient (R - a*z^2)/z^3."""
    d = coeffs(b.l, b.h, c.l, c.h)
    r = I(d[20].maxabs()) * 4
    for i in range(17):
        r = r * I(z.maxabs())
    tail = I(-r.h, r.h)
    den = d[19]
    for j in range(18, -1, -1):
        den = den * z + d[j]
    den = den + tail * z.square() * z
    if den.l <= 0:
        return None
    e = d[:20] + [I(0)] * 2
    a = (b - c) / 2
    v = I(0)
    for j in range(18, -1, -1):
        v = z * v + e[j + 2] - e[j + 3] - a * e[j + 1]
    return (v + tail * (z - 1 - a * z.square())) / den


@lru_cache(maxsize=100000)
def value(B, C, Z):
    """Bound L at one corner, including the order-20 tail."""
    b, c, z = (I(B), I(C), I(Z))
    d = coeffs(B, B, C, C)
    r = I(d[20].maxabs()) * 4
    for i in range(20):
        r = r * I(z.maxabs())
    den = d[19]
    for j in range(18, -1, -1):
        den = den * z + d[j]
    return den + I(-r.h, r.h)


def check_box(b, c, z, k, d):
    # Exclude only boxes strictly outside the parameter or trajectory band.
    if (7 * b - 2 - c).l > 0:
        return True
    a = (b - c) / 2
    if ((1 + c) * z).l > 8 * S // 5:
        return True
    W = 1 + d * z.square()
    T = 9 * a.square() / (4 * k * (1 + b)) + ONE / 1000
    g = (1 + k) / (1 + b)
    # Away from zero, use monotone corners and a concave quadratic.
    if z.l >= S // 2 or z.h <= -S // 2:
        low = value(b.h, c.l, z.l)
        high = value(b.l, c.h, z.h)
        if low.l <= 0:
            return False
        R = z - 1 + recip(I(low.l, high.h))
        # val=(zR-gR^2)/z^2
        X = R * z / z.square()
        Y = min(((u - g * u.square()).l for u in [I(X.l), I(X.h)]))
        if (I(Y) - a * z / W - T * z.square() / W.square()).l > 0:
            return True
    # Near zero, cancel the first four powers analytically.
    if z.maxabs() <= S:
        V = series(b, c, z)
        if V is not None and (V - g * (a + z * V).square() + d * a * z / W - T / W.square()).l > 0:
            return True
    return False


def run(bl, bh, l, h, k, d):
    stack = [(I(bl, bh), I(l, h), I(-8 * S // 5, 2 * S))]
    count = 0
    while stack:
        b, c, z = box = stack.pop()
        count += 1
        if check_box(b, c, z, k, d):
            continue
        i = max(range(3), key=lambda i: (2, 2, 1)[i] * (box[i].h - box[i].l))
        if box[i].h - box[i].l < 10 ** 5:
            raise ValueError(box)
        for q in box[i].halves():
            stack.append(box[:i] + (q,) + box[i + 1:])
    print('Nonlinear boxes visited (including splits and exclusions):', count)


def root(a):
    return I(isqrt(a.l * S), isqrt(a.h * S) + 1)


def atan(u):
    assert 0 <= u.l <= u.h <= S // 2
    a = I(0)
    for k in range(44, -1, -1):
        a = ONE / (2 * k + 1) - u.square() * a
    return u * a + I(-1, 1)
pi = 16 * atan(ONE / 5) - 4 * atan(ONE / 239)


def check_frequency(b):
    O = root(1 - b.square())
    H = (pi / 2 + 2 * atan(b / (1 + O))) / O
    assert H.h < 3 * S and (b * H).h < S
    j = (1 + b) / (H + b)
    assert j.l > 0 and j.h < S
    W = root(recip(1 - j.square()) - b.square())
    assert (W - O).l > 0 and (W.square() - b * (1 - b)).l > 0
    d = 1 - b - b * j
    assert d.l > 0 and (H - j / (1 - b)).l > 0
    R = W * d / (b * (1 - b) + j * W.square())
    assert (pi - H * W - pi / 4 - (R - 1) / 2).l > 0, (b, H, W, R)
    u = (W * H).square()

    def A(m):
        return j - d * H / (2 * m + 1) - b * (1 - b) * H.square() / ((2 * m + 1) * (2 * m + 2))
    assert A(2).l > 0
    assert (10 * A(2) - u * A(3)).l > 0
    assert (28 * A(3) - u * j).l > 0
    # band via polynomial upper bound
    v = ONE
    for k in range(11, 1, -1):
        v = 1 - v * b * H / k
    assert (H * v).h < 8 * S // 5, (b, H * v)
    return H


def endpoint(i):
    a, b = divmod(i, 10 ** 18)
    return f'{a}.{b:018d}'

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    print('Fourier multiplier Q >= 0 and trajectory band A < 8/5')
    for i in range(360):
        check_frequency(I(i * S // 1000, (i + 1) * S // 1000))
    print('Passed 360 parameter cells. Checking zR-gR^2 >= a*z*P+J*P^2.')
    # k and d must be fixed for a trajectory. Each slab covers the full z range.
    run(0, S // 8, -S // 5, S // 4, 3 * ONE / 5, 3 * ONE / 2)
    run(S // 8, 36 * S // 100, -S // 5, S // 4, 4 * ONE / 5, 3 * ONE / 2)
    run(0, 36 * S // 100, S // 4, S // 2, 11 * ONE / 20, 4 * ONE)
    b = ONE / 10
    T = b * check_frequency(b)
    unit = S // 10 ** 18
    print(json.dumps({'interval': [endpoint(T.l // unit), endpoint(ceil(T.h, unit))]}))

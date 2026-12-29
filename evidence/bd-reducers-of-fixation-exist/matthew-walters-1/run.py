"""Birth-death reducers on a pair and a clique. Python 3.12, no dependencies.

The five-vertex graph alone answers the existence question. Additional checks
cover the tangent cubic, elliptic curve and open arcs at orders 5 through 32.
"""

import itertools
import json
from fractions import Fraction as Q
from math import gcd, lcm


def rates(b, x, s):
    # Tuple order AA, BA, AB, BB. Multiply by the weighted degree of A.
    w = (x, s, Q(1), (x + b - 2 * s) / (b - 1))
    scale = lcm(*(v.denominator for v in w))
    return tuple(int(scale * v) for v in w)


def transitions(b, weights, i, j):
    x, s, u, v = weights
    return (
        ((i + 1, j), (2 - i) * (i * x + j * s)),
        ((i, j + 1), (b - j) * (i * u + j * v)),
        ((i - 1, j), i * ((2 - i) * x + (b - j) * s)),
        ((i, j - 1), j * ((2 - i) * u + (b - j) * v)),
    )


def evaluate(b, weights, r):
    # Border L with -z on the right and singleton counts at the bottom.
    # With j slowest, jumps have index offsets 1 or 3.
    m = 3 * b + 1
    mat = [[0] * (m + 1) for _ in range(m + 1)]
    for k in range(m):
        j, i = divmod(k + 1, 3)
        for (ni, nj), rate in transitions(b, weights, i, j):
            if not rate:
                continue
            if ni + nj > i + j:
                rate *= r
            h = 3 * nj + ni - 1
            mat[k][k] += rate
            if h >= 0:
                mat[k][h] -= rate
    mat[m][0], mat[m][2] = 2, b
    prev = 1
    for k in range(m):
        row = mat[k]
        pivot = row[k]
        assert pivot > 0
        # Bareiss updates in a band plus the final row and column.
        for i in range(k + 1, m + 1):
            z = mat[i]
            u = z[k]
            # The dense border row starts in columns 0 and 2 and can
            # only spread as far as column k+3 after pivot k.
            left = max(k + 1, i - 3) if i < m else k + 1
            right = min(i + 4, m) if i < m else min(k + 4, m)
            for j in range(left, right):
                z[j], rem = divmod(z[j] * pivot - u * row[j], prev)
                assert rem == 0
            z[m], rem = divmod(z[m] * pivot - u * row[m], prev)
            assert rem == 0
        prev = pivot
    return mat[m][m], (b + 2) * prev


def interpolate(vals):
    # Newton basis r(r-1)...(r-k+1)
    poly, basis, fact = [0] * len(vals), [1], 1
    for k in range(len(vals)):
        a, rem = divmod(vals[0], fact)
        assert not rem
        for j, c in enumerate(basis):
            poly[j] += a * c
        vals = [b - a for a, b in itertools.pairwise(vals)]
        basis = [b - k * a for b, a in zip([0] + basis, basis + [0])]
        fact *= k + 1
    return poly


def check(b, x, s):
    assert x > 0 and s > 0 and x + b > 2 * s and s != 1
    a, d, e = curve(b, s)
    assert a * x * x + d * x + e == 0
    weights = rates(b, x, s)
    m = 3 * b + 1
    num, den = map(interpolate, zip(*(evaluate(b, weights, r) for r in range(m + 1))))
    h = gcd(*num, *den)
    num = [v // h for v in num]
    den = [v // h for v in den]
    assert min(den) > 0
    gap = [0] * (b + 1) + den
    for i, w in enumerate(num):
        for j in range(b + 2):
            gap[i + j] -= w
    assert not any(gap[: b + 1]) and gap[-2:] == [0, 0]
    p = gap[b + 1 : -2]
    for _ in range(2):
        for i in range(1, len(p)):
            p[i] += p[i - 1]
        assert p.pop() == 0
    assert len(p) == m - 3 and min(p) > 0
    return num, den, p


def check_labelled_chain():
    """Lump all 30 transient sets by counting actual directed crossings."""
    weights = rates(3, Q(1, 11), Q(6, 11))
    assert weights == (1, 6, 11, 11)
    edge = [
        [
            0 if i == j else 6 if max(i, j) < 2 else 121 if min(i, j) >= 2 else 66
            for j in range(5)
        ]
        for i in range(5)
    ]
    degrees = list(map(sum, edge))
    assert degrees == [204, 204, 374, 374, 374]

    def counts(mask):
        return (mask & 3).bit_count(), (mask >> 2).bit_count()

    for mask in range(1, 31):
        actual = {}
        for u in range(5):
            for v in range(5):
                if ((mask >> u) ^ (mask >> v)) & 1:
                    nxt = counts(mask ^ (1 << v))
                    actual[nxt] = actual.get(nxt, 0) + Q(34 * edge[u][v], degrees[u])
        expected = {t: w for t, w in transitions(3, weights, *counts(mask)) if w}
        assert actual == expected


def curve(b, s):
    """Coefficients of H in descending powers of x."""
    return (
        b * s - 2,
        b * (b - 2) * s * s + b * (6 - b) * s - 6 * b + 4,
        -2 * b * b * s**3 + b * (4 * b - 3) * s * s - 2 * (b - 1) ** 2 * s,
    )


def det3(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) + b * (f * g - d * i) + c * (d * h - e * g)


def tangent(b, x, s):
    # Clear b-1 in every generator row and in the right hand side.
    w = (x * (b - 1), s * (b - 1), b - 1, x + b - 2 * s)

    def basis(i, j):
        return (i * (2 - i), i * (b - j) + j * (2 - i), j * (b - j))

    P, rhs = [], []
    for i, j in [(1, 0), (0, 1), (1, 1)]:
        tr = transitions(b, w, i, j)
        P.append(
            [
                sum(rate * (z - basis(*dest)[k]) for dest, rate in tr)
                for k, z in enumerate(basis(i, j))
            ]
        )
        rhs.append(tr[0][1] + s * tr[1][1])
    row = [2 * u + b * v for u, v in zip(basis(1, 0), basis(0, 1))]
    z = sum(
        row[k] * det3([line[:k] + [v] + line[k + 1 :] for line, v in zip(P, rhs)])
        for k in range(3)
    )
    a, d, e = curve(b, s)
    assert (
        2 * z - (b + 1) * (2 + b * s) * det3(P)
        == -16 * b * (s - 1) * (a * x * x + d * x + e) * (b - 1) ** 3
    )


def elliptic(b):
    A = -4 * (b - 2) * (b - 1) * (b + 2)
    B = b * (b**3 + 8 * b * b + 24 * b - 32)
    C = 2 * b * b * (b * b + 8 * b - 6)
    E = b * b * (b + 2) ** 2
    for s in range(5):
        a, d, e = curve(b, s)
        h = s - 1
        assert d * d - 4 * a * e == h * (A + B * h + C * h * h + E * h**3)
    disc = (
        B * B * C * C
        - 4 * A * C**3
        - 4 * B**3 * E
        - 27 * A * A * E * E
        + 18 * A * B * C * E
    )
    f = 3 * b**5 + 110 * b**4 + 420 * b**3 - 592 * b * b - 160 * b + 216
    assert (
        disc * A * A
        == -8192 * b**4 * (b - 2) ** 2 * (b - 1) ** 4 * (b + 1) ** 2 * (b + 2) ** 2 * f
    )
    X, Y = -A, A * (4 - 6 * b)
    assert Y * Y == X**3 + B * X * X + A * C * X + A * A * E
    D = (3 * b - 2) ** 2
    J = -4 * (b - 1) * (5 * b * b - 2) * (3 * b * b + 2 * b - 2)
    assert D * (3 * X * X + 2 * B * X + A * C) ** 2 == 4 * Y * Y * (J + D * (B + 2 * X))
    assert (81 * J - 16) % (3 * b - 2) == 0 and J % D


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_labelled_chain()
    num, den, p = check(3, Q(1, 11), Q(6, 11))
    assert num == [0] * 4 + [
        189382299,
        812408651,
        1684734470,
        2131969410,
        1679318045,
        811621151,
        191712774,
    ]
    half = [191712774, 1003333925, 2684487370, 4828529680, 6493282125]
    assert den == half + [7103042252] + half[::-1]
    assert p == [525 * z for z in (4439, 11817, 15313, 37923, 51903, 33484, 3496)]
    print(
        "K5 weights (6,66,121), fixation coefficients low to high", num, den, flush=True
    )
    for b in range(3, 36):
        elliptic(b)
        for x in range(7):
            for s in range(7):
                tangent(b, x, s)
    for b in range(3, 31):
        q = 2 - Q(2, b * (b + 1))
        check(b, q, q)
        print("order", b + 2, "strict residual coefficients", 3 * b - 2, flush=True)
    print(json.dumps({"interval": ["1", "1"]}))

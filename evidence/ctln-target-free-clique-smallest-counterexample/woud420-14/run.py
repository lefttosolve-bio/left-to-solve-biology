"""Sharp weight ceiling and size asymptotics for a seven-class CTLN family."""

import json
from collections import defaultdict
from fractions import Fraction

ZERO = (0, 0, 0, 0)


class P(dict):
    """Sparse integer polynomials in four indeterminates."""

    def __add__(self, b):
        if not isinstance(b, P):
            b = num(b)
        c = P(self)
        for k, v in b.items():
            c[k] = c.get(k, 0) + v
        return P((k, v) for k, v in c.items() if v)

    __radd__ = __add__

    def __neg__(self):
        return P((k, -v) for k, v in self.items())

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if not isinstance(b, P):
            return P((k, v * b) for k, v in self.items() if b and v)
        c = defaultdict(int)
        for (i, j, k, l), v in self.items():
            for (a, z, d, e), w in b.items():
                c[i + a, j + z, k + d, l + e] += v * w
        return P((k, v) for k, v in c.items() if v)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        p = num(1)
        for _ in range(n):
            p = p * self
        return p

    def positive(self):
        return self.get(ZERO, 0) > 0 and min(self.values()) > 0


def num(x):
    return P({ZERO: x}) if x else P()


v, y, w, x = [P({tuple(int(i == j) for i in range(4)): 1}) for j in range(4)]


def det(rows):
    dp = {0: num(1)}
    for row in rows:
        nxt = {}
        for j, item in enumerate(row):
            if not item:
                continue
            for mask, acc in dp.items():
                bit = 1 << j
                if mask & bit:
                    continue
                value = acc * item
                # Earlier columns greater than j contribute inversions.
                if (mask >> j).bit_count() % 2:
                    value = -value
                nxt[mask | bit] = nxt.get(mask | bit, 0) + value
        dp = nxt
    return dp.get((1 << len(rows)) - 1, P())


def hu(coef):
    n = len(coef) - 1
    for d in range(1, n + 1):
        yield det(
            [
                [coef[a] if 0 <= (a := 2 * j + 1 - i) <= n else 0 for j in range(d)]
                for i in range(d)
            ]
        )


rows = (24, 4, 1, 32, 34, 3, 1)


def matrix(sizes, a, b, c):
    return [
        [
            (a if i == j else 0) + (b * ((mask >> j) & 1) + c) * z
            for j, z in enumerate(sizes)
        ]
        for i, mask in enumerate(rows)
    ]


def coefficients(poly, degree):
    assert all(0 <= a <= degree for _, _, _, a in poly)
    return [
        P(((i, j, h, 0), c) for (i, j, h, t), c in poly.items() if t == a)
        for a in range(degree, -1, -1)
    ]


def quotient(k, m):
    return [1, 1, 1, k, k, 1, m]


def check_formula():
    # Coefficients of det(x I + (t N + s J)U)/x², before the unit shift.
    k, m, t = v, y, w
    n = m + 2 * k + 4
    for s in (0, 1):
        f = det(matrix(quotient(k, m), x, t, s))
        a = coefficients(f, 7)
        assert a == [
            num(1),
            s * n,
            -s * t * (n + 3 * k),
            2 * k * t**3 + s * t**2 * (2 * k * m + 12 * k + 2),
            -k * t**4 - s * t**3 * (k * m + 8 * k + 1),
            2 * k * t**5 + s * t**4 * (2 * k * m + 8 * k),
            P(),
            P(),
        ]
    print("Unshifted characteristic identity verified")


def check_equilibrium():
    # The final column of N vanishes, so m drops out.
    a = matrix(quotient(1 + v, 1), num(1), 2 + y, 0)
    for j in range(-1, 7):
        d = det([[num(1) if i == j else t for i, t in enumerate(row)] for row in a])
        assert d.positive()
    print("Cramer signs verified for k>=1 and t>=2")


def check_strip():
    k = 3 + v
    b = 2 * k - 3
    g = 2 * b
    # w=2s-1, y=m-(24+64/s)k². Only the product s*m occurs.
    twice_sm = (24 * (1 + w) + 128) * k * k + (1 + w) * y
    z = matrix(quotient(k, 1), x + g, 4 * g - 2, b * (1 + w))
    for i in range(7):
        z[i][6] = ((x + g) if i == 6 else 0) + b * twice_sm
    co = coefficients(det(z), 7)
    assert co[0] == num(1)
    for _ in range(2):
        reduced = [co[0]]
        for c in co[1:]:
            reduced.append(c - g * reduced[-1])
        remainder = reduced.pop()
        assert not remainder
        co = reduced
    for i, d in enumerate(hu(co), 1):
        assert d.positive()
        print("Hurwitz", i, "terms", len(d), "least coefficient", min(d.values()))


def standard():
    # theta=1, epsilon=1/4, delta=1/2, constant activity inside each class.
    sizes = quotient(3, 408)
    assert sum(sizes) == 418 and rows[0] & (1 << 3)
    a = matrix(sizes, num(1), num(3), num(3))
    den = det(a)[ZERO]
    z = []
    for j in range(7):
        replaced = [[num(4) if i == j else v0 for i, v0 in enumerate(row)] for row in a]
        z.append(Fraction(det(replaced)[ZERO], den))
    assert min(z) > 0 and all(
        sum(b.get(ZERO, 0) * c for b, c in zip(row, z)) == 4 for row in a
    )
    co = coefficients(det(matrix(sizes, x + 1, 3, 3)), 7)
    assert all(d.positive() for d in hu(co))
    print("Standard activities", list(map(str, z)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    assert all(
        0 <= a < 128 and not (a >> i) & 1 and not (a >> 6) & 1
        for i, a in enumerate(rows)
    )
    check_formula()
    check_equilibrium()
    check_strip()
    standard()
    print(json.dumps({"interval": ["1", "1"]}))

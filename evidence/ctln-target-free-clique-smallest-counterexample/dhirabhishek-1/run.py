"""Standard CTLN certificates and sharp independent connection margins.

Python 3.12, standard library only. See README.md for the inequalities.
"""
import json
from fractions import Fraction as Q
from math import isqrt

N = 9
I = range(N)
EYES = [[Q(i == j) for j in I] for i in I]
SCALE = 10**12
SIGN = (".+--+--+-", "+.++-+---", "-+.-+--+-", "-+-.-++++", "---+.++-+",
        "+-+--.---", "-+--+-.++", "+++-+--.-", "+-+-----.")
FREE = {(0, 2), (0, 6), (0, 8), (2, 6), (2, 8)}
LOWER = {290: 963231841561146520, 98: 1032959403229079577}


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def mat(f):
    return [[f(i, j) for j in I] for i in I]


def tr(a):
    return list(zip(*a))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mv(a, x):
    return [dot(row, x) for row in a]


def mm(a, b):
    return tr([mv(a, col) for col in tr(b)])


def inverse(a):
    m = [list(row) + e for row, e in zip(a, EYES)]
    for i in I:
        k = next(k for k in range(i, N) if m[k][i] != 0)
        m[k], m[i] = m[i], m[k]
        m[i] = [x/m[i][i] for x in m[i]]
        for j in I:
            if j != i:
                m[j] = [x-m[j][i]*y for x, y in zip(m[j], m[i])]
    return [row[N:] for row in m]


def poly(a):
    """det(sI + a) by Faddeev-LeVerrier applied to -a."""
    p, b = [Q(1)], EYES
    for k in range(1, N+1):
        t = mm(a, b)
        p.append(sum(t[i][i] for i in I)/k)
        b = mat(lambda i, j: p[-1]*EYES[i][j] - t[i][j])
    check(b == mat(lambda i, j: 0), "Cayley-Hamilton")
    return p


def hurwitz(a, last_sign=1):
    """Test the first eight leading minors by their successive ratios."""
    p = poly(a)
    check(p[-1] > 0, "constant term")
    h = mat(lambda i, j: p[2*j+1-i] if 0 <= 2*j+1-i <= N else Q(0))
    for i in range(N-1):
        sign = last_sign if i == N-2 else 1
        check(sign*h[i][i] > 0, "Hurwitz pivot")
        for j in range(i+1, N):
            t = h[j][i]/h[i][i]
            h[j] = [x-t*y for x, y in zip(h[j], h[i])]
    # The ninth leading minor equals p[-1] times the eighth.
    return p


class Z:
    """Gaussian rationals. All stored coordinates are exact."""
    def __init__(self, r, s=0):
        self.r, self.s = Q(r), Q(s)

    def __add__(self, b):
        if isinstance(b, Z):
            return Z(self.r+b.r, self.s+b.s)
        return Z(self.r+b, self.s)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-1)*b

    def __mul__(self, b):
        if isinstance(b, Z):
            return Z(self.r*b.r-self.s*b.s, self.r*b.s+self.s*b.r)
        return Z(self.r*b, self.s*b)

    __rmul__ = __mul__

    def conj(self):
        return Z(self.r, -self.s)

    def down(self):
        q = (self.r**2+self.s**2)*SCALE**2
        return Q(isqrt(q.numerator//q.denominator), SCALE)

    def up(self):
        return self.down() + Q(1, SCALE)


# Approximate spectral centers in units of 10^-11. Used only for
# preconditioning. The residual is enclosed again for every box.
SEEDS = {
    0: [(3390370880691, 0), (3666523618, 361135011622),
        (418440032, 189898008982), (729596005, 104123746961)],
    290: [(3390364810571, 0), (3735510755, 361135698368),
          (28237, 189869686732), (1132778086, 104086220832)],
    98: [(3390364869414, 0), (3738995030, 361134339247),
         (30831, 189864846703), (1138091211, 104126217827)]
}


def basis(a, mask, face):
    """Produce a rational change of basis. No eigenvector accuracy assumed."""
    z, cols = [], []
    p = poly(mat(lambda i, j: -a[i][j]))
    e = EYES[3]
    for x, y in SEEDS[mask if face else 0]:
        w = Z(Q(x, 10**11), Q(y, 10**11))
        # adj(wI-a)e via synthetic division of det(sI-a).
        c, v = Z(1), [Z(t) for t in e]
        for k in range(1, N):
            c = w*c + p[k]
            v = [b+c*t for b, t in zip(mv(a, v), e)]
        norm = max(b.up() for b in v)
        for part in ([0, 1] if y else [0]):
            vals = [b.s if part else b.r for b in v]
            cols.append([Q(round(t*SCALE/norm), SCALE) for t in vals])
            z.append(w.conj() if part else w)
    cols.append([1, 0, -1, 0, 0, 0, 0, 0, 0])
    if mask == 290:
        cols.append([Q(t, 3) for t in (-2, 0, -2, 1, 0, 0, 0, 1, 1)])
    else:
        cols.append([Q(t, 28) for t in (-9, 0, -9, 4, 0, 2, 0, 4, 4)])
    z += [Z(1), Z(1)]
    base = mat(lambda i, j: Q(cols[j][i]))
    inv = inverse(base)
    v = mat(lambda i, j: Z(base[i][j]))
    u = mat(lambda i, j: Z(inv[i][j]))
    for k in (1, 3, 5):
        for j in I:
            v[j][k] = Z(base[j][k], base[j][k+1])
            v[j][k+1] = v[j][k].conj()
            u[k][j] = Z(inv[k][j]/2, -inv[k+1][j]/2)
            u[k+1][j] = u[k][j].conj()
    unit = mm(u, v)
    check(all(unit[i][j].r == EYES[i][j] and unit[i][j].s == 0
              for i in I for j in I), "inverse basis")
    return z, v, u


def ceilq(t):
    return Q(-((-t*SCALE)//1), SCALE)


def vector_bound(b, z, k):
    """Strict supersolution for the off-k part of a normalized eigenvector."""
    gap = [(w-z[k]).down()-Q(1, 4) for w in z]
    x = list(EYES[k])
    for _ in range(15):
        x = [ceilq(dot(row, x)/gap[i]) if i != k else Q(1)
             for i, row in enumerate(b)]
    x = [ceilq(t*Q(101, 100))+Q(1, SCALE) if i != k else Q(1)
         for i, t in enumerate(x)]
    for i in I:
        if i != k:
            check(gap[i]*x[i] > dot(b[i], x), "eigenvector comparison")
    x[k] = Q(0)
    return x


def inspect(a, h, mask, face):
    """All matrices a+F with entrywise |F| <= h, F real."""
    z, v, u = basis(a, mask, face)
    av = mat(lambda i, j: v[i][j].up())
    au = mat(lambda i, j: u[i][j].up())
    transformed = mm(mm(u, a), v)
    delta = mm(mm(au, h), av)
    b = mat(lambda i, j: ceilq(delta[i][j] +
            (transformed[i][j]-z[i]*EYES[i][j]).up()))
    for i in I:
        check(sum(b[i]) < Q(1, 4), "disc radius")
        for j in range(i):
            if i != 8 or j != 7:
                check((z[i]-z[j]).down() > Q(1, 2), "disc separation")
    # The same positive-frequency critical disc is tracked on the face.
    check(Q(18, 10) < z[3].s < 2 and z[3].s-Q(1, 4) > Q(3, 2)
          and z[3].s+Q(1, 4) < Q(5, 2), "critical strip")
    check(z[5].s+Q(1, 4) < Q(3, 2) and z[1].s-Q(1, 4) > Q(5, 2),
          "other frequencies")
    check(min(z[i].r for i in (0, 7, 8)) > Q(1, 4), "real clusters")
    for k in (1, 5):
        x = vector_bound(b, z, k)
        # Exact real part of first-order effects of real perturbations.
        linear = sum(abs((u[k][i]*v[j][k]).r)*h[i][j] for i in I for j in I)
        check(transformed[k][k].r > linear+dot(b[k], x), "other pair")
    k = 3
    x = vector_bound(b, z, k)
    y = vector_bound(tr(b), z, k)
    dx, dy = mv(av, x), mv(tr(au), y)
    t = dot(x, y)
    check(t < 1, "left-right pairing")
    for i in I:
        for j in I:
            if i == j or ((i, j) in FREE) != face:
                continue
            center = u[k][i]*v[j][k]
            error = (au[k][i]*dx[j]+dy[i]*av[j][k]+dy[i]*dx[j]
                     + center.up()*t)/(1-t)
            check(-direction(i, j)*center.r > error, "derivative sign")


def direction(i, j):
    return {".": 0, "-": -1, "+": 1}[SIGN[i][j]]


def certify(mask):
    rows = [160, 24, mask, 128, 320, 130, 10, 272, 10]
    n = mat(lambda i, j: (rows[i] >> j) & 1)
    eps, delta = Q(1, 4), Q(1, 2)
    check(0 < eps < delta/(1+delta), "legality")
    check(all(n[i][i] == 0 for i in I) and any(map(any, n)), "nonclique")
    w = mat(lambda i, j: Q(0) if i == j else (-1-delta if n[i][j] else -1+eps))
    a = mat(lambda i, j: 4*(EYES[i][j]-w[i][j]))
    d = mat(lambda i, j: Q(0) if i == j else 1+n[i][j])
    inv = inverse(a)
    x = mv(inv, [Q(4)]*N)
    check(min(x) > 0 and mv(a, x) == [4]*N, "positive full support")
    check([t*1729 for t in x] == [232, 88, 400, 280, 124, 16, 196, 340, 196],
          "common equilibrium")
    check(hurwitz(a) == [1, 36, 90, 678, 1314, 2988, 4593, 4113, 3546, 1729],
          "common spectrum")
    lo, hi = [Q(LOWER[mask]+j, 10**22) for j in (0, 1)]
    h = mat(lambda i, j: hi*d[i][j])
    check(all(abs(direction(i, j)) == (i != j) for i in I for j in I),
          "sign pattern")
    dev = mv(mat(lambda i, j: abs(inv[i][j])), mv(h, x))
    check(all(2*dev[i] < x[i] for i in I), "positivity throughout")
    inspect(a, h, mask, False)
    c = mat(lambda i, j: direction(i, j)*d[i][j])

    def at(r):
        return mat(lambda i, j: a[i][j]+r*c[i][j])

    mid, rad = (lo+hi)/2, (hi-lo)/2
    center = mat(lambda i, j: a[i][j] if (i, j) in FREE
                 else a[i][j]+mid*c[i][j])
    width = mat(lambda i, j: h[i][j] if (i, j) in FREE else rad*d[i][j])
    inspect(center, width, mask, True)
    hurwitz(at(lo))
    hurwitz(at(hi), last_sign=-1)
    return lo, hi


if __name__ == "__main__":
    a0, a1 = certify(290)
    b0, b1 = certify(98)
    check(Q(1072389, 10**6)*a1 < b0 < b1 < Q(1072390, 10**6)*a0, "margin comparison")
    print(json.dumps({"interval": ["1", "1"]}))

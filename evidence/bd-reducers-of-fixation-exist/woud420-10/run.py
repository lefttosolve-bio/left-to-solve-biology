"""All-order integer checks for weighted two-class Moran reducers."""

import json
import sys
from fractions import Fraction as F
from itertools import pairwise, permutations
from math import comb, prod


class Poly:
    """Sparse bivariate integer polynomial in nonnegative variables x,y."""

    def __init__(self, terms):
        if isinstance(terms, int):
            self.terms = {(0, 0): terms} if terms else {}
        else:
            self.terms = {key: val for key, val in terms.items() if val}

    def __add__(self, other):
        out = self.terms.copy()
        for key, val in poly(other).terms.items():
            out[key] = out.get(key, 0) + val
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -v for key, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = poly(other).terms
        out = {}
        for (i, j), v in self.terms.items():
            for (a, c), w in b.items():
                key = (i + a, j + c)
                out[key] = out.get(key, 0) + v * w
        return Poly(out)

    __rmul__ = __mul__


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


X, Y = Poly({(1, 0): 1}), Poly({(0, 1): 1})


def require(ok):
    if not ok:
        raise ArithmeticError("certificate check failed")


def zero(x):
    require(not poly(x).terms)


def positive(x, strict=False):
    terms = poly(x).terms
    require(all(v >= 0 for v in terms.values()))
    if strict:
        require(terms.get((0, 0), 0) > 0)


def mat(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def nonnegative(m):
    for row in m:
        for x in row:
            positive(x)


def weights(b):
    p = b * (b + 1)
    return p, 2 * (p - 1), b * b - 2


def rates(b, k, i):
    j = k - i
    p, q, v = weights(b)
    a = i * ((2 - i) * q + (b - j) * p)
    d = j * ((2 - i) * q + (b - j) * v)
    u = (2 - i) * (i * q + j * p + b * (q - p))
    return a + d, a, u


def gamma(b, k, third):
    return (2 * b - 3, 3 * b) if third else (2, k)


def cone(b, k, third=False):
    n, d = gamma(b, k, third)
    # Columns are the two rays (1,0) and (-n,d).
    return [[1, -n], [0, d]]


def tests(b, k, third=False):
    n, d = gamma(b, k, third)
    return [[d, n], [0, 1]]


def up(b, k):
    r0, _, u0 = rates(b, k, 0)
    r1, _, u1 = rates(b, k, 1)
    positive(r0, True)
    positive(r1, True)
    return [[(r0 - u0) * r1, 0], [r0 * u1, r0 * (r1 - u1)]], r0 * r1


def down(b, k):
    r1, a1, _ = rates(b, k, 1)
    r2, a2, _ = rates(b, k, 2)
    positive(r1, True)
    positive(r2, True)
    return [[(r1 - a1) * r2, a1 * r2], [0, r1 * (r2 - a2)]], r1 * r2


def check_adjoint():
    # f is multiplied by b(b+1)Q throughout.
    b, k = X, Y
    p, q, v = weights(b)
    for i in range(3):
        r, a, u = rates(b, k, i)
        j = k - i
        zero(r - u - (b - j) * (v * j + i * q - 2 * (q - p)))
        f = lambda t, l: p * t * t - (b + 1) * l * (t - 1) + l * (l - 1)
        z = u * f(k + 1, i + 1) + (r - u) * f(k + 1, i)
        z += a * f(k - 1, i - 1) + (r - a) * f(k - 1, i) - 2 * r * f(k, i)
        zero(z - p * q * k * (b + 2 - k))


def check_source():
    b = 8 + X
    u1, _ = up(b, 1)
    u2, d2 = up(b, 2)
    v3, e3 = down(b, 3)
    v4, _ = down(b, 4)
    # Strict infinity-norm contraction for 0<c<1 needs ||U2|| <= 1.
    positive(d2 + u2[0][0])
    positive(d2 - u2[0][0])
    positive(u2[1][0])
    positive(u2[1][1])
    source = mat(u2, mat(u1, [[-1], [0]]))
    incoming = mat(v4, cone(b, 4))
    for c in (0, 1):
        m = mat(u2, v3)
        a = 4 * d2 * e3
        adj = [[a - c * m[1][1], c * m[0][1]], [c * m[1][0], a - c * m[0][0]]]
        block = mat(tests(b, 3, True), adj)
        z = mat(block, source)
        nonnegative(z)
        positive(z[1][0], True)
        nonnegative(mat(block, incoming))


def check_up(b, k, third=False):
    m, d = up(b, k)
    positive(m[0][0])
    positive(d - m[0][0])
    positive(m[1][0])
    positive(m[1][1])
    nonnegative(mat(tests(b, k + 1), mat(m, cone(b, k, third))))


def check_transport():
    check_up(8 + X, 3, True)
    for k in (4, 5, 6):
        check_up(8 + X, k)
    check_up(7 + X + Y, 7 + X)
    k = 5 + X
    b = k + Y
    m, _ = down(b, k)
    nonnegative(mat(tests(b, k - 1), mat(m, cone(b, k))))
    # At k=b+1 only the second coordinate exists.
    b = 8 + X
    m, _ = down(b, b + 1)
    nonnegative(mat(tests(b, b), mat(m, [[0], [1]])))
    m, _ = up(b, b)
    zero(m[0][0])


def forms(b, k, last=False):
    p, q, _ = weights(b)
    den = p * q
    r, ell = [], []
    for i in range(3):
        t, a, _ = rates(b, k, i)
        f = lambda j: p * (k - 1) * (k - 1) - (b + 1) * j * (k - 2) + j * (j - 1)
        r.append(t)
        ell.append(a * f(i - 1) + (t - a) * f(i))

    if last:
        r[0] = 1
    for x in r:
        positive(x, True)
    # All three rows below have the same positive denominator.
    mult = [r[1] * r[2], r[0] * r[2], r[0] * r[1]]

    def difference(values):
        v = [t * m for t, m in zip(values, mult)]
        return [0 if last else v[0] - v[1], v[1] - v[2]]

    d = difference([den * k * (b + 2 - k)] * 3)
    l = difference(ell)
    g = [-(k - 1) * (k - 2) * x - 6 * y for x, y in zip(d, l)]
    return d, l, g, den * r[0] * r[1] * r[2]


def check_moments():
    k = 3 + X
    b = k + Y
    d, l, _, _ = forms(b, k)
    for x in mat([[-z for z in d], l], cone(b, k)):
        for y in x:
            positive(y, True)
    k = 4 + X
    b = k + Y
    _, _, g, _ = forms(b, k)
    nonnegative(mat([g], cone(b, k)))
    b = 8 + X
    d, l, g, _ = forms(b, b + 1, True)
    positive(-d[1], True)
    positive(l[1], True)
    positive(g[1])
    # Combine levels 3..7 before testing the two rays at level 3.
    _, _, row, scale = forms(b, 7)
    for j in (6, 5, 4, 3):
        _, _, g, d = forms(b, j)
        u, v = up(b, j)
        moved = mat([row], u)[0]
        row = [2 * v * scale * x + d * y for x, y in zip(g, moved)]
        scale = 2 * v * scale * d
    for x in mat([row], cone(b, 3, True))[0]:
        positive(x, True)


def all_orders():
    check_adjoint()
    check_source()
    check_transport()
    check_moments()


def rational(b):
    """Sparse polynomial determinant of the bordered fixation system."""
    require(b >= 2)
    n = b + 2
    p, q, v = weights(b)
    states = [(i, j) for j in range(b + 1) for i in range(3) if 0 < i + j < n]
    index = {s: i for i, s in enumerate(states)}
    m = len(states)
    rows = []
    for a, (i, j) in enumerate(states):
        k = i + j
        up = ((1, 0, (2 - i) * k * q), (0, 1, (b - j) * (i * p + j * v)))
        down = ((-1, 0, i * (n - k) * q), (0, -1, j * ((2 - i) * p + (b - j) * v)))
        row = [(a, sum(w for _, _, w in down), sum(w for _, _, w in up))]
        for di, dj, w in up:
            if w:
                u = (i + di, j + dj)
                row.append((m, 0, w) if u == (2, b) else (index[u], 0, -w))
        for di, dj, w in down:
            if w and k != 1:
                row.append((index[i + di, j + dj], -w, 0))
        rows.append(row)
    rows.append([(index[1, 0], -2, 0), (index[0, 1], -b, 0)])
    return {"N": n, "weights": [q * q, p * q, p * v], "bordered": rows}


def coefficients(rows):
    size = len(rows)
    last = [-1] * size
    for i, row in enumerate(rows):
        for j, _, _ in row:
            last[j] = i
    must = [0] * size
    for j, i in enumerate(last):
        require(i >= 0)
        must[i] |= 1 << j
    front = {0: [1]}
    for i, row in enumerate(rows):
        nxt = {}
        for mask, f in front.items():
            for j, c, d in row:
                bit = 1 << j
                used = mask | bit
                if mask & bit or used & must[i] != must[i]:
                    continue
                if (mask >> j).bit_count() % 2:
                    c, d = -c, -d
                if used not in nxt:
                    nxt[used] = [0] * (i + 2)
                g = nxt[used]
                if c:
                    for k, x in enumerate(f):
                        g[k] += c * x
                if d:
                    for k, x in enumerate(f):
                        g[k + 1] += d * x
        front = nxt
    return front[(1 << size) - 1]


def certificate(b):
    data = rational(b)
    n, rows = data["N"], data["bordered"]
    check_chain(data)
    m = len(rows) - 1
    denominator = coefficients([[e for e in row if e[0] < m] for row in rows[:-1]])
    numerator = coefficients([rows[-1]] + rows[:-1])
    if m % 2:
        numerator = [-v for v in numerator]
    require(sum(numerator) == sum(denominator))
    require(min(denominator) >= 0 and max(denominator) > 0)
    coeff = [0] * (m + n + 1)
    for k, x in enumerate(denominator):
        coeff[k + n - 1] += n * x
    for k, x in enumerate(numerator):
        for j in range(n):
            coeff[k + j] -= x
    for _ in range(2):
        for i in range(len(coeff) - 1, 0, -1):
            coeff[i - 1] += coeff[i]
        require(coeff[0] == 0)
        coeff = coeff[1:]
    require(min(coeff) >= 0 and max(coeff) > 0)
    require(coeff[n - 1] > 0 and coeff[m + n - 5] > 0 and sum(coeff) > 0)
    return numerator, [n * v for v in denominator], coeff


def check_chain(data):
    n = data["N"]
    b = n - 2
    edge = data["weights"]
    p, q, _ = weights(b)
    ordered = []
    for u in range(2):
        base = [edge[u + v] for v in range(2)]
        total = 2 * base[0] + b * base[1] - base[u]
        values = [divmod(z * (q + b * p), total) for z in base]
        require(all(rem == 0 for _, rem in values))
        ordered.append([z for z, _ in values])
    states = [(i, j) for j in range(b + 1) for i in range(3) if 0 < i + j < n]
    index = {s: i for i, s in enumerate(states)}
    for row, (i, j) in enumerate(states):
        # Count all parent/target class pairs in a representative state.
        mut, res = (i, j), (2 - i, b - j)
        entries = {(row, 0): 0, (row, 1): 0}
        for power, parents, targets, sign in [(1, mut, res, 1), (0, res, mut, -1)]:
            for u in range(2):
                for v in range(2):
                    rate = parents[u] * targets[v] * ordered[u][v]
                    if not rate:
                        continue
                    target = (i + sign * (1 - v), j + sign * v)
                    entries[row, power] += rate
                    if target != (0, 0):
                        col = index.get(target, len(states))
                        key = (col, power)
                        entries[key] = entries.get(key, 0) + (
                            rate if target == (2, b) else -rate
                        )
        observed = {
            (j, e): x
            for j, c, d in data["bordered"][row]
            for e, x in enumerate((c, d))
            if x
        }
        require(entries == observed)
    require(data["bordered"][-1] == [(index[1, 0], -2, 0), (index[0, 1], -b, 0)])


def corner_rates(b, i, j):
    p, q, v = weights(b)
    return (
        (2 - i) * (i + j) * q,
        (b - j) * (i * p + j * v),
        i * (b + 2 - i - j) * q,
        j * ((2 - i) * p + (b - j) * v),
    )


def solve(rows, n):
    for k in range(n):
        pivot = next(i for i in range(k, len(rows)) if rows[i][k])
        rows[pivot], rows[k] = rows[k], rows[pivot]
        skew = rows[k][k]
        rows[k] = [F(v, skew) for v in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[k]:
                rows[i] = [v - row[k] * w for v, w in zip(row, rows[k])]
    assert all(not any(r) for r in rows[n:])
    return [r[-1] for r in rows[:n]]


def weak(b):
    n = b + 2
    p, q, _ = weights(b)
    h = (
        (b * b + 3 * b - 2)
        * (2 * b**3 + 5 * b * b - 2)
        * (2 * b**5 + 11 * b**4 + 10 * b**3 - 10 * b * b - 8 * b + 4)
    )
    scale = 24 * b * b * n * h
    terms = [(d - k, k) for d in range(1, 4) for k in range(d + 1) if d - k <= 2]

    def basis(i, j):
        return [i**a * j**c for a, c in terms]

    def value(u, i, j):
        return sum(x * y for x, y in zip(u, basis(i, j)))

    def average(u):
        return F(2 * value(u, 1, 0) + b * value(u, 0, 1), scale * n)

    solution = [[F(scale * t, 2 * p + b * q) for t in [p, q, 0, 0, 0, 0, 0, 0]]]
    for order in range(3):
        rows = []
        for i in range(3):
            for j in range(6):
                rate = corner_rates(b, i, j)
                neighbors = [
                    basis(i + 1, j),
                    basis(i, j + 1),
                    basis(i - 1, j),
                    basis(i, j - 1),
                ]
                delta = [[a - c for a, c in zip(v, basis(i, j))] for v in neighbors]
                left = [sum(a * c for a, c in zip(rate, d)) for d in zip(*delta)]
                right = 0
                if order:
                    right = -sum(
                        rate[k] * sum(a * c for a, c in zip(delta[k], solution[-1]))
                        for k in (0, 1)
                    )
                rows.append(left + [right])
        rows.append(basis(2, b) + [scale if not order else 0])
        u = solve(rows, len(terms))
        if order:
            solution.append(u)
        else:
            assert u == solution[0]
    c = b * (b - 1) ** 2 * n * (2 * b - 1) * (b * b + 2 * b - 2)
    assert average(solution[0]) == F(1, n)
    assert average(solution[1]) == F(n - 1, 2 * n)
    assert average(solution[2]) == F((n - 1) * (n - 5), 12 * n) - F(c, 12 * h)
    return [v for block in solution for v in block]


def strong(b):
    def down(i, j):
        a, c, d, e = corner_rates(b, i, j)
        return F(d + e, a + c)

    def pair(i, j):
        a, c, d, e = corner_rates(b, i, j)
        return (d * (ta if i == 2 else tb) + e * (tb if j == 2 else ta)) / (a + c)

    def correction(i, j):
        a, c, _, _ = corner_rates(b, i, j)
        return (a * pair(i + 1, j) + c * pair(i, j + 1)) / (a + c) - down(i, j) ** 2

    ta = down(1, 0)
    tb = down(0, 1)
    assert 2 * ta + b * tb == b + 2
    expected = F(
        2 * (b - 1) ** 2 * (b + 2) ** 2 * (b * b + 2 * b - 2),
        b
        * (b * b + 2 * b + 2)
        * (b**3 + 3 * b * b + 2 * b - 2)
        * (2 * b**3 + 3 * b * b + b - 2),
    )
    assert 2 * correction(1, 0) + b * correction(0, 1) == (b + 2) * expected


def family_check():
    samples = [weak(b) for b in range(6, 31)]
    for coeff in zip(*samples):
        for _ in range(16):
            coeff = [v - u for u, v in pairwise(coeff)]
        assert not any(coeff)
    for b in range(3, 64):
        strong(b)
    print("Neutral and large-fitness identities verified", flush=True)


def det(A):
    n = len(A)
    return sum(
        (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])
        * prod(A[i][j] for i, j in enumerate(p))
        for p in permutations(range(n))
    )


def bareiss(matrix):
    M = [list(row) for row in matrix]
    last = sgn = 1
    for i in range(len(M) - 1):
        if not M[i][i]:
            j = next((j for j in range(i + 1, len(M)) if M[j][i]), None)
            if j is None:
                return 0
            M[i], M[j] = M[j], M[i]
            sgn = -sgn
        d = M[i][i]
        for row in M[i + 1 :]:
            p = row[i]
            for k in range(i + 1, len(row)):
                row[k], z = divmod(d * row[k] - p * M[i][k], last)
                assert not z
        last = d
    return sgn * M[-1][-1]


def interpolate(values):
    # Newton differences on the nonnegative integer nodes.
    res = [0] * len(values)
    terms = [1]
    for i in range(len(values)):
        for j, v in enumerate(terms):
            res[j] += v * values[0]
        values = [b - a for a, b in pairwise(values)]
        terms = [a - i * b for a, b in zip([0] + terms, terms + [0])]
        if values:
            assert all(v % (i + 1) == 0 for v in values)
            values = [v // (i + 1) for v in values]
    return res


def data(t):
    edges = {
        (0, 1): 1000,
        (0, 2): 601,
        (0, 3): 602,
        (1, 2): 603,
        (1, 3): 605,
        (2, 3): t,
    }
    d = [sum(w for e, w in edges.items() if u in e) for u in range(4)]
    assert d == [2203, 2208, 1204 + t, 1207 + t]
    c = prod(d)
    A = [[0] * 15 for i in range(15)]
    B = [[0] * 15 for i in range(15)]
    for S in range(1, 15):
        if S.bit_count() == 1:
            A[14][S - 1] = -1
        for (u, v), w in edges.items():
            for a, b in [(u, v), (v, u)]:
                h = (S >> a) & 1
                if h == ((S >> b) & 1):
                    continue
                rate = w * (c // d[a])
                row = (B if h else A)[S - 1]
                row[S - 1] += rate
                dest = S ^ (1 << b)
                if dest:
                    row[dest - 1] += rate if dest == 15 else -rate

    def value(r):
        J = [[u + r * v for u, v in zip(a, b)] for a, b in zip(A, B)]
        return bareiss([row[:-1] for row in J[:-1]]), bareiss(J)

    L, P = (interpolate(list(x)) for x in zip(*(value(i) for i in range(15))))
    G = [0] * 18
    for i, v in enumerate(L):
        G[i + 3] += 4 * v
        for j in range(4):
            G[i + j] -= P[i]
    assert not sum(G) and G[:3] == [0] * 3 and G[-2:] == [0, 0]
    return L, P, G


def calc():
    polys = list(zip(*(data(t) for t in range(29))))
    L, P, G = [[interpolate(list(v)) for v in zip(*a)] for a in polys]

    def divide(g):
        prior = g[-1]
        out = [prior]
        for v in reversed(g[:-1]):
            prior = [a + b for a, b in zip(prior, v)]
            out.append(prior)
        return out[-1], out[-2::-1]

    g = G[3:-2]
    z, H = divide(g)
    assert not any(z)
    poly, Q = divide(H)
    return L, P, poly, Q


def ev(poly, t):
    v = 0
    for c in reversed(poly):
        v = t * v + c
    return v


def invariant(C):
    def pt(x):
        a, p, q, _ = six_rates(x)
        h = 9 * x * x - 740 * x + 341600
        assert 2 * a + 3 * p == 12 * h
        return F(p + q, 12 * h), F(5184 * h**7, 15625)

    ans = []
    for c in C:
        rows = []
        for x in range(8):
            s, t = pt(x)
            rows.append([s**i for i in range(8)] + [ev(c, x) / t])
        v = solve(rows, 8)
        assert all(z.denominator == 1 for z in v)
        ans.append(list(map(int, v)))
    for x in range(15):
        s, t = pt(x)
        assert all(ev(c, x) == t * ev(v, s) for c, v in zip(C, ans))
        first = (
            1764
            * (3 * s - 1)
            * (s - 2)
            * (141 * s + 11)
            * (96 * s * s + 9 * s - 22)
            * (16 * s * s - 11 * s + 13)
        )
        second = (
            -162000
            * s
            * (23 * s - 10)
            * (423 * s * s + 42 * s + 164)
            * (414 * s**3 + 159 * s * s - 36 * s + 4)
        )
        assert ev(ans[-1], s) == first and sum(ev(v, s) for v in ans) == second
    return ans


def resultant(p, q):
    m, n = len(p) - 1, len(q) - 1
    rows = [[0] * i + p + [0] * (n - 1 - i) for i in range(n)]
    rows += [[0] * i + q + [0] * (m - 1 - i) for i in range(m)]
    return bareiss(rows)


def projection(C):
    sample = []
    for x in range(134):
        row = [ev(p, x) for p in C]
        sample.append(resultant(row, der(row)))
    return interpolate(sample)


def fitness_projection(c):
    a = list(zip(*c))
    values = []
    for r in range(134):
        first = [ev(v, r) for v in a]
        second = [ev(der(v), r) for v in a]
        values.append(resultant(first, second))
    return interpolate(values)


def irreducible(f, p, check):
    def trim(g):
        g = [x % p for x in g]
        while g and not g[-1]:
            g.pop()
        return g

    def rem(g, h):
        g = trim(g)
        factor = pow(h[-1], -1, p)
        while len(g) >= len(h):
            k = len(g) - len(h)
            a = g[-1] * factor % p
            for j, u in enumerate(h):
                g[k + j] -= a * u
            g.pop()
            while g and g[-1] % p == 0:
                g.pop()
        return trim(g)

    m = trim(f)
    n = len(f) - 1
    assert len(m) == n + 1
    # Columns for the Frobenius map over the prime field.
    column = [1]
    mat = []
    for _ in range(n):
        mat.append(column)
        column = rem([0] * p + column, m)
    current = [0, 1]
    for i in range(1, n + 1):
        h = [0] * n
        for a, col in zip(current, mat):
            for j, b in enumerate(col):
                h[j] += a * b
        current = trim(h)
        if i in check:
            h[1] -= 1
            a, b = m, trim(h)
            while b:
                a, b = b, rem(a, b)
            assert len(a) == 1
    assert current == [0, 1]


def primitive(f):
    from math import gcd

    while f and f[-1] == 0:
        f.pop()
    assert f
    d = gcd(*f)
    if f[-1] < 0:
        d = -d
    return [v // d for v in f]


def degrees(c):
    factors = [
        [-2, 1],
        [11, 141],
        [-1, 3],
        [-22, 9, 96],
        [13, -11, 16],
        [164, 42, 423],
        [-4, -12, 47],
        [448, 2560, -10866, 5787],
    ]
    f = projection(c)
    for v in factors:
        test = interval(v, 34, 35, 100)
        assert min(test) > 0 or max(test) < 0
        f = exact_quotient(f, v)
    g = fitness_projection(c)
    for v in [[-1, 1]] * 2 + [[1, 1]] * 5:
        g = exact_quotient(g, v)
    f, g = primitive(f), primitive(g)
    for poly in [f, g]:
        assert len(poly) == 120
        irreducible(poly, 157, [7, 17])
    assert resultant([v % 11 for v in f], [4, 1, 8]) % 11 == 7
    return f, g


def crossings(c):
    def single(f, a, b, d):
        seq = interval(f, a, b, d)
        return (
            seq[0] * seq[-1] < 0
            and sum(x * y < 0 for x, y in pairwise(seq)) == 1
            and all(seq)
        )

    assert single(c[0], -140, -27, 27)
    assert ev(c[0], -4) < 0 < ev(c[0], -3)
    assert all(max(interval(f, -140, -27, 27)) < 0 for f in c[1:3])
    assert all(min(interval(f, -140, -27, 27)) > 0 for f in c[3:-1])
    z = interval(c[-1], -140, -27, 27)
    assert z[0] == 0 and min(z[1:]) > 0
    assert all(single(f, 52, 80, 1) for f in c)
    for j, x in enumerate([5225, 5269, 5280, 5283, 5285, 5292, 5308, 5344, 5385, 5416]):
        assert ev(c[10 - j], F(x, 100)) < 0 < ev(c[9 - j], F(x, 100))
    assert ev(c[0], 54) > 0 > ev(c[0], 55)
    near = [sum(v) for v in zip(*c)]
    assert single(near, -140, 2160, 27)
    assert ev(near, F(5295, 100)) > 0 > ev(near, F(5296, 100))
    # A negative test point on the left and a Bernstein cover on the right.
    left = F(-1925444, 10**6)
    right = F(-1925443, 10**6)
    assert ev([ev(f, left) for f in c], F(143256, 10**6)) < 0
    g = [ev(f, right) for f in c]
    todo = [(0, 1, 2)]
    while todo:
        a, b, d = todo.pop()
        if min(interval(g, a, b, d)) > 0:
            continue
        assert d < 2**30
        todo.extend([(2 * a, a + b, 2 * d), (a + b, 2 * b, 2 * d)])
    assert ev(c[-1], F(52225628, 10**6)) > 0 > ev(c[-1], F(52225629, 10**6))


def angle(a, b, R, h):
    z = R - b * h
    y = 1 - a * h
    return det(
        [
            [2 * (z + b * (a - 1) * h * R), -2 * b * (a - 1) * h * R, 0, R * (a - 1)],
            [-(a - 1) * h, h * (b * R + a), -h * R * (b - 1), R],
            [0, -2 * a * h * (b - 1), 2 * (y * R + a * h * (b - 1)), R * (b - 1)],
            [
                2 * a * z,
                4 * a * b * h * R,
                2 * b * y * R**2,
                (a + b - 1) * R * (a + b * R),
            ],
        ]
    )


def slopes():
    for R in range(1, 9):
        for h in range(8):
            conic = 18 * (R**2 + 1) * h**2 + 11 * R * h * h - 3 * h * R * (1 + R) - R**2
            assert angle(3, 3, R, h) == -108 * h * R * (R - 1) ** 2 * conic
    for b in range(2, 66):
        p, q, _ = weights(b)
        w = q + b * p

        def scaled(r, s, b=b, p=p, q=q, w=w):
            return p**6 * w**4 * angle(2, b, F(q, p) + r, F(q, w) + s)

        assert not scaled(0, 0)

        def derivative(f):
            return sum(F((-1) ** (j - 1) * comb(6, j), j) * f(j) for j in range(1, 7))

        common = (
            128
            * (b - 1) ** 2
            * (b + 2) ** 2
            * (b + 1)
            * (b * b + b - 1) ** 3
            * b**3
            * w
        )
        A = (b**5 + 2 * b**4 - 4 * b**3 + 4 * b - 2) * (b + 1) ** 2 * b
        B = -(b**3 + 4 * b * b - 2) * w * w
        assert derivative(lambda s: scaled(0, s)) == common * B
        assert derivative(lambda r: scaled(r, 0)) == common * A
        assert (
            -q * (w * A + p * B) == 4 * p * w * (2 * b**3 + 6 * b**2 - 3) * (p - 1) ** 2
        )
        assert (b * p - 2 * q) * w * A + (w - 2 * q) * p * B == -2 * p * w * (p - 1) * (
            3 * b**6 + 7 * b**5 - 12 * b**4 - 15 * b**3 + 19 * b**2 + 8 * b - 8
        )


def interval(f, a, b, D=1):
    d = len(f) - 1
    s = [0] * len(f)
    for i, v in enumerate(f):
        for j in range(i + 1):
            w = v * D ** (d - i) * comb(i, j) * a ** (i - j) * b**j
            for l in range(d - i + 1):
                s[j + l] += w * comb(d - i, l)
    return s


def der(f):
    return [j * x for j, x in enumerate(f)][1:]


def exact_quotient(f, g):
    h = list(f)
    out = [0] * (len(f) - len(g) + 1)
    for i in reversed(range(len(out))):
        out[i], rem = divmod(h[i + len(g) - 1], g[-1])
        assert not rem
        for j, c in enumerate(g):
            h[i + j] -= c * out[i]
    assert not any(h)
    return out


def six_rates(x):
    y = x + 20
    d = 200
    H = 18 * (d**2 + y**2) - 11 * y * d
    U = (27 * y - 2 * d) * d
    V = H - 27 * y * y + 2 * y * d
    return 3 * (H - U), 2 * U, 2 * V, 3 * (H - V)


def six(a, p, q, c):
    b = 3
    states = [(i, j) for j in range(b + 1) for i in range(b + 1) if 0 < i + j < 2 * b]
    lookup = {x: i for i, x in enumerate(states)}
    m = len(states)
    rows = []
    for z, (i, j) in enumerate(states):
        add = [(b - i) * (a * i + q * j), (b - j) * (c * j + p * i)]
        loss = [i * (a * (b - i) + q * (b - j)), j * (c * (b - j) + p * (b - i))]
        row = [(z, sum(loss), sum(add))]
        for k in range(2):
            if add[k]:
                dest = lookup.get((i + 1 - k, j + k), m)
                row.append((dest, 0, add[k] if dest == m else -add[k]))
            if loss[k] and i + j > 1:
                row.append((lookup[i - 1 + k, j - k], -loss[k], 0))
        rows.append(row)
    den = coefficients([[e for e in row if e[0] < m] for row in rows])
    num = coefficients([[(lookup[0, 1], -b, 0), (lookup[1, 0], -b, 0)]] + rows)
    assert len(rows) == 14 and sum(num) == sum(den)
    G = [0] * (len(den) + 2 * b)
    for i, v in enumerate(den):
        G[i + 2 * b - 1] += 2 * b * v
    for i, v in enumerate(num):
        for j in range(2 * b):
            G[i + j] -= v
    for _ in range(2):
        for i in reversed(range(1, len(G))):
            G[i - 1] += G[i]
        assert not G[0]
        G = G[1:]
    assert not any(G[:5] + G[-3:])
    return num, [6 * x for x in den], G[5:-3]


def witness():
    # All six sites, including same-class destinations other than the parent.
    w = [
        [0 if i == j else (8, 4, 1)[i // 3 + j // 3] for j in range(6)]
        for i in range(6)
    ]
    a, p, q, c = [
        28 * w[i][j] // sum(w[i]) for i, j in [(0, 1), (0, 3), (3, 0), (3, 4)]
    ]
    direct = six(a, p, q, c)
    assert all(x == y * 140000 for x, y in zip(six_rates(F(140, 3)), (a, p, q, c)))
    assert min(direct[2]) > 0
    # Verify the lumping on all 62 transient labelled sets.
    for mask in range(1, 63):
        s = [mask >> i & 1 for i in range(6)]
        i, j = sum(s[:3]), sum(s[3:])
        gains = [0, 0]
        losses = [0, 0]
        for u in range(6):
            for v in range(6):
                if s[u] == s[v]:
                    continue
                rate = F(28 * w[u][v], sum(w[u]))
                (gains if s[u] else losses)[v // 3] += rate
        assert gains == [(3 - i) * (a * i + q * j), (3 - j) * (c * j + p * i)]
        assert losses == [
            i * (a * (3 - i) + q * (3 - j)),
            j * (c * (3 - j) + p * (3 - i)),
        ]
    return direct


def six_classification():
    values = list(zip(*(six(*six_rates(i))[2] for i in range(29))))
    assert len(values) == 11

    def factor(x):
        return (
            167176883404800000
            * (9 * x * x - 740 * x + 341600)
            * ((x - 180) * (27 * x + 140) * (x + 420) * (9 * x * x + 7560 * x - 652400))
            ** 2
        )

    g = interpolate([factor(i) for i in range(13)])
    coeff = [exact_quotient(interpolate(list(row)), g) for row in values]
    assert not any(any(c[-2:]) for c in coeff)
    coeff = [c[:-2] for c in coeff]

    def pos(rows, a, b, d=1):
        return all(min(interval(row, a, b, d)) > 0 for row in rows)

    fixed = [
        sum(v * 7**j * 50 ** (10 - j) for j, v in enumerate(row)) for row in zip(*coeff)
    ]
    assert max(interval(fixed, -140, -54, 27)) < 0
    assert pos(coeff[:1], -2, 6)
    assert pos(coeff[3:], -2, 6)
    assert all(max(interval(v, -2, -1)) < 0 for v in coeff[1:3])
    mixed = list(zip(*(interval(v, -2, 6) for v in coeff)))
    assert pos([r[::-1] for r in mixed], 0, 2)
    assert pos(zip(*(interval(der(v), -2, 6) for v in coeff)), 0, 1, 2)
    mixed = list(zip(*(interval(v, -1, 6) for v in coeff)))
    for lo, hi in pairwise([0, 1, 2, 5, 10, 25, 50]):
        assert pos(mixed, lo, hi, 100)
    assert pos(coeff, 6, 52)
    assert pos(coeff[:-1], 520, 523, 10)
    assert max(interval(der(coeff[-1]), 520, 523, 10)) < 0
    assert max(interval(coeff[-1], 523, 800, 10)) < 0
    return coeff


IRR = [
    -2101577057019644814672590568516728972867553345472741923894430210531657929580636340224,
    2194760046751259504872208240178460187787576690845368506182491805153373136866181120,
    81101921803314398141431434163614684759570039843017581826811765846083047191727104,
    301644669301007369814288922217002915734417466301714254624879285148455870055168,
    455682731936522036105485358994730173081041025021500130264884496696810192256,
    130938625069350732528299221097981942582090760793953109832677788575894880,
    -568647443539591982893496765745089667499724368111663108146169903355460,
    -883219857157091192684418001794717162685521730289291260759818775977,
    -450710270382770809281030622984498090500215455742817387061025721,
    172941768508985509731420809595134452570609677470388225478739,
    393094210855942117991397403147384454543860449842414568619,
    258674594461478458394637809369251963562740586745334533,
    90270521079598128528195737610997718592120369463253,
    16840762307559806530388973857922852986731250353,
    1325221369898742307807484154916573957432125,
]


def asymmetric():
    _, _, tangent, rows = calc()
    quotient = exact_quotient(tangent, IRR)
    lo, hi, d = 121397, 121398, 1000
    assert ev(IRR, F(lo, d)) < 0 < ev(IRR, F(hi, d))
    assert all(min(interval(c, lo, hi, d)) > 0 for c in [der(IRR), *rows])
    h = interval(quotient, lo, hi, d)
    assert max(h) < 0 or min(h) > 0
    irreducible(IRR, 19, [2, 7])


def main():
    require(__debug__)
    if sys.argv[1:] == ["--six"]:
        num, den, rem = witness()
        print(json.dumps({"numerator": num, "denominator": den, "quotient": rem}))
        return
    if sys.argv[1:] == ["--curve"]:
        print(json.dumps(six_classification()))
        return
    if sys.argv[1:] == ["--degrees"]:
        inv = invariant(six_classification())
        print(json.dumps([inv, *degrees(inv)]))
        return
    if sys.argv[1:] == ["--four"]:
        a, b, g, q = calc()
        print(
            json.dumps(
                {"L": a, "J": b, "tangent": g, "irreducible": IRR, "quotient": q}
            )
        )
        return
    if len(sys.argv) == 3 and sys.argv[1] == "--graph":
        print(json.dumps(rational(int(sys.argv[2]))))
        return
    if len(sys.argv) == 3 and sys.argv[1] == "--coefficients":
        a, d, g = certificate(int(sys.argv[2]))
        print(json.dumps({"numerator": a, "denominator": d, "gap_quotient": g}))
        return
    witness()
    curve = six_classification()
    crossings(curve)
    degrees(invariant(curve))
    print("Six vertices: integer certificate and complete two-triple classification")
    asymmetric()
    print("Four vertices: degree-14 algebraic example, distinct edges and degrees")
    slopes()
    print("Tangency equation and both transverse derivatives verified")
    for b in (2, 3, 4, 5, 6, 7, 149):
        certificate(b)
    all_orders()
    family_check()
    print("Signs for all orders verified")
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()

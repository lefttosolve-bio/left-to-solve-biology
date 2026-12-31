"""Forests and multi-point adjustments on projective lines. See README for the common face and count proof."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, isqrt, prod

if not __debug__:
    raise SystemExit(1)

K = 64

MUS = (-12, -4, 4, 12)
Z = (0, 1, 4, 5, 8, 9)


def charge(x, cells):
    return sum(x[i] for i in cells)


def reward(x):
    out = []
    for j in range(7):
        a, b, c, d = x[4 * j : 4 * j + 4]
        w = 21 if j < 3 else 22
        s = 6 * (a + b - c - d)
        out.extend((w * (a - b) + s, w * (b - a) + s, w * (c - d) - s, w * (d - c) - s))
    return out


def ordinary():
    for edges in combinations(combinations(range(4), 2), 3):
        adj = [set() for _ in range(4)]
        for i, j in edges:
            adj[i].add(j)
            adj[j].add(i)
        if not all(adj):
            continue

        def size(i, parent, adj=adj):
            return 1 + sum(size(j, i) for j in adj[i] if j != parent)

        cols = [tuple(16 * int(i == j) for i in range(4)) for j in range(4)]
        for i, j in edges:
            c = [0] * 4
            c[i] = 4 * size(j, i)
            c[j] = 16 - c[i]
            cols.append(tuple(c))
        for sel in combinations(range(7), 3):
            order = sel + tuple(j for j in range(7) if j not in sel)
            yield sum((cols[j] for j in order), ())


def directions(x):
    adj = [[] for _ in range(11)]
    for i, v in enumerate(x):
        if v:
            r, c = i % 4, 4 + i // 4
            adj[r].append((c, i))
            adj[c].append((r, i))

    def path(r, c, p=-1):
        if r == c:
            return []
        for j, i in adj[r]:
            if j != p:
                a = path(j, c, r)
                if a is not None:
                    return [i] + a

    for i, v in enumerate(x):
        if not v:
            d = [0] * 28
            d[i] = 1
            for t, j in enumerate(path(i % 4, 4 + i // 4)):
                d[j] = -1 if t % 2 == 0 else 1
            assert all(sum(d[r::4]) == 0 for r in range(4))
            assert all(sum(d[j : j + 4]) == 0 for j in range(0, 28, 4))
            yield tuple(d)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def labels():
    for a in permutations(range(3)):
        for b in permutations(range(3, 7)):
            yield tuple(4 * j + i for j in a + b for i in range(4))


Q = Fraction
EDGES = tuple(combinations(range(4), 2))


WIDE = tuple(combinations(range(4), 3)) + (tuple(range(4)),)
TYPES = EDGES + WIDE


def blocks():
    # Points and lines of PG(4,3)
    pts = [x for x in product(range(3), repeat=5) if next((i for i in x if i), 0) == 1]

    def index(a):
        if next(i for i in a if i) == 2:
            a = tuple(2 * i % 3 for i in a)
        return pts.index(a)

    lines = set()
    for i, j in combinations(range(len(pts)), 2):
        r = [
            index(tuple((x + k * y) % 3 for x, y in zip(pts[i], pts[j])))
            for k in [1, 2]
        ]
        lines.add(tuple(sorted([i, j] + r)))
    assert len(pts) == 121 and len(lines) == 1210
    out = {}
    for b, line in enumerate(sorted(lines)):
        for i, j in EDGES:
            pair = line[i], line[j]
            assert line[i] < line[j] and pair not in out
            out[pair] = (b, (i, j))
    assert len(out) == 7260
    return tuple(sorted(lines)), out


LINES, OWNER = blocks()
N = 121
B = len(LINES)
R = N - 1


def turn(a, k):
    return tuple(a[(i - k) % 4] for i in range(4))


def mark_at(e, p):
    return tuple(sorted((i - p) % 4 for i in e))


def raw(x):
    return tuple(x[i] + x[i + 1] for i in range(0, 28, 4))


def colors(v):
    return (v[0] + v[3], v[1] + v[4], v[2] + v[5], v[6])


def cat():
    V = []
    E = {m: [] for m in MUS}
    F = {(m, e): [] for m in MUS for e in TYPES}
    P = {e: [] for e in EDGES}
    H = {m: [] for m in MUS}
    slopes = {}
    pairs = set()
    perms = list(labels())

    def add(x, d=None, m=None, double=False, pivot=None):
        z = charge(x, Z) // 2 - 12
        assert all(t % 2 == 0 for t in x)
        u = tuple(t // 2 - 4 for t in raw(x))
        sl = raw(d or pivot) if (d or pivot) else ()
        for p in perms:
            order = p[::4]
            a = colors(tuple(u[i // 4] for i in order))
            if d:
                slope = colors(tuple(sl[i // 4] for i in order))
                e = tuple(i for i, t in enumerate(slope) if t)
                if (
                    not e
                    or (double and len(e) != 2)
                    or (not double and slope[e[0]] < 0)
                ):
                    continue
                assert sum(slope) == 0
                dest = P[e] if double else F[m, e]
            else:
                dest = V if m is None else E[m]
            mask = sum(1 << i for i, j in enumerate(p) if x[j])
            if pivot:
                slopes[mask, z, a] = colors(tuple(sl[i // 4] for i in order))
                if charge(pivot, Z) == 2:
                    dest = H[m]
            if double:
                assert max(slope) == 1
                if mask in pairs:
                    continue
                pairs.add(mask)
            dest.append((mask, z, a))

    for v in ordinary():
        assert all(sum(v[i::4]) == 28 for i in range(4))
        assert all(sum(v[i : i + 4]) == 16 for i in range(0, 28, 4))
        assert sum(t > 0 for t in v) == 10
        D = list(directions(v))
        S = [charge(d, Z) for d in D]
        a = [-dot(d, reward(v)) for d in D]
        assert all(g > 12 * abs(s) for g, s in zip(a, S))
        add(v)
        G = [[dot(f, q) for f in D] for q in map(reward, D)]
        for i, d in enumerate(D):
            assert sum(abs(v) for v in raw(d)) <= 4
            s = S[i]
            if s not in (0, 1, 2):
                continue
            assert G[i][i] > 0
            for m in MUS:
                t, rem = divmod(a[i] + m * s, G[i][i])
                if rem or t <= 0 or t % 2 or (s == 1 and t % 4 != 2):
                    continue
                x = tuple(l + t * r for l, r in zip(v, d))
                if min(x) < 0 or sum(k > 0 for k in x) != 11:
                    continue
                gaps = [g + m * y - t * u for g, y, u in zip(a, S, G[i])]
                assert gaps[i] == 0
                if min(gaps[:i] + gaps[i + 1 :]) > 0:
                    add(x, None if s else d, m, pivot=d if s else None)
        for i, j in combinations(range(18), 2):
            if max(abs(S[i]), abs(S[j])) != 1:
                continue
            h = G[i][i] * G[j][j] - G[i][j] ** 2
            assert h > 0
            for m in MUS:
                ai, aj = a[i] + m * S[i], a[j] + m * S[j]
                t, r = divmod(ai * G[j][j] - aj * G[i][j], h)
                l, w = divmod(aj * G[i][i] - ai * G[i][j], h)
                if (
                    r
                    or w
                    or t <= 0
                    or l <= 0
                    or t % 2
                    or l % 2
                    or (t * S[i] + l * S[j]) % 4 != 2
                ):
                    continue
                x = tuple(k + t * u + l * y for k, u, y in zip(v, D[i], D[j]))
                if min(x) < 0 or sum(k > 0 for k in x) != 12:
                    continue
                gaps = [
                    g + m * y - t * u - l * b for g, y, u, b in zip(a, S, G[i], G[j])
                ]
                if any(g <= 0 for k, g in enumerate(gaps) if k not in (i, j)):
                    continue
                assert gaps[i] == gaps[j] == 0
                add(x, tuple(S[i] * y - S[j] * u for u, y in zip(D[i], D[j])), m, True)
    assert len(V) == len(set(V)) == 80640
    es = [x for ls in E.values() for x in ls]
    assert len(es) == len(set(es)) == 103680
    for m in MUS:
        fs = [x for e in TYPES for x in F[m, e]]
        assert len(set(fs)) == len(fs)
        assert all(
            len(F[m, e]) == (1152 if len(e) == 4 else (192 if 3 in e else 576))
            for e in WIDE
        )
        assert len(E[m]) == (28800 if abs(m) == 12 else 23040)
        for e in EDGES:
            assert len(F[m, e]) == (
                5952 if 3 in e else (13728 if abs(m) == 12 else 13344)
            )
    assert sum(len(ls) for ls in P.values()) == len(pairs) == 31104
    for ls, n in (
        [(V, 10)]
        + [(ls, 11) for ls in list(E.values()) + list(F.values()) + list(H.values())]
        + [(ls, 12) for ls in P.values()]
    ):
        assert all(
            mask.bit_count() == n
            and z % 2 == (ls is not V and (n == 12 or any(ls is v for v in E.values())))
            and sum(u) == 0
            for mask, z, u in ls
        )
    return V, E, F, P, H, slopes


def oriented(u, p):
    return tuple((-1 if p >= 32 else 1) * x for x in turn(u, p % 4))


def paired_mark(d, p, f, q):
    r = tuple(b - 2 * a for a, b in zip(oriented(d, p), oriented(f, q)))
    return tuple(i for i, x in enumerate(r) if x)


PAIR = {}


def pair_check(cats):
    _V, E, _F, _P, H, slopes = cats

    def bins(cat, p, shift):
        b = defaultdict(Counter)
        for item in cat:
            _mask, z, u = item
            b[slopes[item]][(z + shift,) + oriented(u, p)] += 1
        for d, ls in b.items():
            n = sum(ls.values())
            mean = [sum(x[i] * c for x, c in ls.items()) for i in range(5)]
            second = [
                [sum(x[i] * x[j] * c for x, c in ls.items()) for i in range(5)]
                for j in range(5)
            ]
            yield d, n, mean, second

    kinds = tuple(range(4)) + tuple(range(32, 36))
    totals = Counter()
    by_slot = defaultdict(lambda: [0, [[0] * 5 for i in range(5)]])
    for m in MUS:
        assert len(H[m]) == (1728 if abs(m) == 4 else 0)
        assert len(set(H[m])) == len(H[m])
        if not H[m]:
            continue
        left = {p: list(bins(E[m], p, 1)) for p in kinds}
        right = {q: list(bins(H[m], q, 0)) for q in kinds}
        for p, q in product(kinds, repeat=2):
            for (d, n, a, A), (f, k, b, D) in product(left[p], right[q]):
                e = paired_mark(d, p, f, q)
                if not e:
                    continue
                rec = by_slot[e, p, q]
                rec[0] += n * k
                for i in range(5):
                    for j in range(5):
                        rec[1][i][j] += (
                            k * A[i][j] + n * D[i][j] + a[i] * b[j] + a[j] * b[i]
                        )
    for (e, p, q), (n, M) in by_slot.items():
        totals[e] += n * 8 * (8 - int(p == q))
        assert M[0][0] <= 36 * n
        positive(M, n, 58)
    PAIR.update({e: Q(totals[e], K * 103680 * 80640) for e in TYPES})
    assert all(Q(totals[e], K * 103680 * 80640) == Q(253, 7200) for e in EDGES)


def positive(mat, n, bound):
    M = [[Q(n * bound * int(i == j) - mat[i][j]) for i in range(5)] for j in range(5)]
    for k in range(5):
        assert M[k][k] > 0
        for i in range(k + 1, 5):
            for j in range(k + 1, 5):
                M[i][j] -= M[i][k] * M[k][j] / M[k][k]


def moments(ls, kind):
    data = Counter((z + int(kind in ("E", "P")),) + u for mask, z, u in ls)
    n = len(ls)
    mat = [
        [sum(c * x[i] * x[j] for x, c in data.items()) for i in range(5)]
        for j in range(5)
    ]
    # Positive definiteness by symmetric elimination.
    bound = {"E": 27, "F": 30, "P": 32, "W": 37}[kind]
    positive(mat, n, bound)
    assert mat[0][0] <= n * {"E": 22, "F": 25, "P": 26, "W": 31}[kind]
    if kind != "P":
        assert 100 * sum(
            sum(c * x[i] for x, c in data.items()) ** 2 for i in range(5)
        ) <= n * n * (225 if kind == "E" else 2)
    if kind == "E":
        for bits in product((0, 1), repeat=4):
            if sum(bits) in (0, 4):
                continue
            a = [(x, -c if dot(x[1:], bits) % 2 else c) for x, c in data.items()]
            b = abs(sum(c for x, c in a))
            if sum(bits) == 2:
                assert b == 0
            elif bits[3] == int(sum(bits) == 1):
                assert 100 * b <= 44 * n
            else:
                assert 15 * b <= 2 * n
            assert (
                100 * sum(sum(c * x[i] for x, c in a) ** 2 for i in range(5))
                <= 289 * n * n
            )
    return mat[0][0]


V0 = Q(172, 7)
C = K * V0 / 2
T2 = 1 / (2 * C)
X2 = 4 * T2 / N


def check_moments(cats):
    V, E, F, P, _H, _slopes = cats
    assert sum(moments(ls, "E") for ls in E.values()) * 15 == 302 * 103680
    for (m, e), ls in F.items():
        moments(ls, "W" if e in WIDE else "F")
    assert sum(dot(u, u) for ls in E.values() for _, _, u in ls) <= 64 * 103680
    for ls in P.values():
        moments(ls, "P")
    data = Counter()
    for v in ordinary():
        u = tuple(t // 2 - 4 for t in raw(v))
        for p in labels():
            data[tuple(u[i // 4] for i in p[::4])] += 1
    assert sum(data.values()) == 80640
    for u, c in data.items():
        assert sum(u) == 0 and dot(u, u) <= 96 and data[tuple(-a for a in u)] == c
        for i in range(6):
            assert data[u[:i] + (u[i + 1], u[i]) + u[i + 2 :]] == c
    projected = Counter()
    for u, c in data.items():
        projected[sum(u[:3]), colors(u)] += c
    assert projected == Counter((z, a) for mask, z, a in V)
    assert [
        sum(c for u, c in data.items() if abs(u[0] - u[1]) == 2 * i) // 960
        for i in range(5)
    ] == [18, 14, 11, 16, 25]
    for y in [(1, -1, 0, 0, 0, 0, 0), (1, 1, 1, 0, 0, 0, 0)]:
        centered = [a - Q(sum(y), 7) for a in y]
        v = dot(centered, centered)
        assert sum(c * dot(u, y) ** 2 for u, c in data.items()) == 80640 * Q(43, 3) * v
        assert sum(c * dot(u, y) ** 4 for u, c in data.items()) == 80640 * (
            Q(22108, 35) * v**2 - Q(7684, 15) * sum(t**4 for t in centered)
        )
    assert Q(22108, 35) - Q(7684, 105) <= Q(11, 4) * Q(43, 3) ** 2
    return (
        3
        * sum(c * (T2 * z * z + X2 * dot(u, u)) ** 2 for (z, u), c in projected.items())
        / 80640
    )


def weight(mark, cats):
    _V, E, F, P, _H, _slopes = cats
    a = len(mark)
    tot = 0
    for ps in product(range(4), repeat=a):
        places = prod(16 - ps[:i].count(j) for i, j in enumerate(ps))
        for m in MUS:
            tot += (
                places
                * (64 - a)
                * len(E[m])
                * prod(len(F[m, mark_at(e, p)]) for p, e in zip(ps, mark))
            )
    value = Q(tot, K * 103680 * 80640**a)
    if a == 1 and mark[0] in WIDE:
        value += PAIR[mark[0]]
    elif a == 1:
        extra = Q(sum(len(P[mark_at(mark[0], p)]) for p in range(K)), K * 103680)
        assert 150 * extra < value
        extra += Q(253, 7200)
        assert 88 * extra < value
        value += extra
    return value


def forest_bonus(cats):
    # Normal edge weight, then weights for a 3-point or 4-point mark.
    w = Q(1841, 240) + Q(253, 7200)
    weights = {2: w, 3: Q(1321, 4800), 4: Q(1279, 1200)}
    for e in TYPES:
        assert weight((e,), cats) == weights[len(e)]
        if e in WIDE:
            assert PAIR[e] <= Q(19, 100) * weights[len(e)]
    for a in range(4):
        for mark in combinations(EDGES, a):
            base = w**a * Q(96, 100) ** comb(a, 2)
            assert weight(mark, cats) >= base
            if a < 3:
                for e in WIDE:
                    assert (
                        weight(mark + (e,), cats)
                        >= base * weights[len(e)] * Q(79, 100) ** a
                    )

    assert all(sum(v in line for line in LINES) == 40 for v in range(N))
    attach = 40 * (3 * weights[3] + weights[4])
    trees = [1, 1] + [j ** (j - 2) for j in range(2, N + 1)]
    skip = weights[3] / (3 * weights[3] + weights[4])
    forests = [1] + [0] * 46
    result = Q(0)
    for k in range(19):
        for j in range(k, 47):
            if not forests[j]:
                continue
            i = N - j
            survive = 1 - j * (1 - skip) / 40 - comb(k, 2) * 2 * skip / 1600
            if survive <= 0:
                continue
            # Average pair counts before conditioning on attachment success.
            normal = Q(3 * N, 119) + Q(2 * comb(R, 2), 119 * 118)
            mixed = k * (Q(6, i) + (Q(6 * j, 120 * 119) + 6 * skip / 120) / survive)
            loss = Q(4, 96) * normal / survive + Q(21, 79) * mixed
            ways = comb(N, j) * trees[i] * forests[j]
            result += (
                ways * w ** (R - k) * attach**k * survive * max(Q(0), exp_lo(loss))
                if loss <= 10
                else 0
            )
        # Rooted forests on j labels with k+1 unordered components.
        forests = [
            sum(
                comb(j - 1, l - 1) * l * trees[l] * forests[j - l]
                for l in range(1, j + 1)
            )
            for j in range(47)
        ]
    return result


def check_pi():
    def partial(d, n):
        return sum(
            Fraction((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(n)
        )

    assert Fraction(3141592653589, 10**12) < 16 * partial(5, 12) - 4 * partial(239, 5)

    assert 16 * partial(5, 13) - 4 * partial(239, 6) < Fraction(3141592653590, 10**12)


PI = Q(3141592653589, 10**12)
UP = PI + Q(1, 10**12)
SCALE = 10**48


def sqrt_lo(x):
    return Q(isqrt(x.numerator * SCALE**2 // x.denominator), SCALE)


def sqrt_hi(x):
    return sqrt_lo(x) + Q(1, SCALE)


def exp_hi(x):
    # Upper bound on exp(-x) by a partial sum for exp(x).
    assert 0 <= x <= 100
    a = SCALE
    for i in range(160, 0, -1):
        a = SCALE + a * x.numerator // (i * x.denominator)
    return Q(SCALE * SCALE // a + 1, SCALE)


def exp_lo(x):
    assert 0 <= x <= 10
    x = Q(x)
    return Q(sum((-x) ** i / factorial(i) for i in range(40)) * SCALE // 1, SCALE)


def global_decay():
    # On each interval start with Taylor enclosures and add the
    # Lipschitz error for cos(h*x) across that interval.
    for j in range(255, 1571):
        s = squares = 18 * 10**12
        for h, n in enumerate((14, 11, 16, 25), 1):
            x = Q((2 * j + 1) * h, 2000)
            a = sum((-1) ** l * x ** (2 * l) / factorial(2 * l) for l in range(16))
            v = abs(a) + x**32 / factorial(32) + Q(h, 2000)
            s += n * (1 + 10**12 * v // 1)
            squares += n * (1 + 10**12 * v**2 // 1)
        assert 100 * s <= 79 * 84 * 10**12, j
        assert 100 * squares <= 71 * 84 * 10**12
    assert Q(79, 100) < exp_lo(Q(23, 100))
    # Taylor comparison up to .46, then convexity of the quartic bound.
    assert Q(11, 96) <= Q(1, 8) - Q(46, 4800)
    assert Q(12, 7) * Q(43, 3) * Q(255, 1000) ** 2 < Q(161, 100)
    for q in [Q(46, 100), Q(161, 100)]:
        assert 1 - q / 2 + 11 * q * q / 96 < exp_lo(Q(23, 100))


D2 = Q(51, 10000)
G = sqrt_lo(1 / (UP * C))


def mass(n, coef, pi):
    # n is odd
    assert n % 2
    return 1 / ((4 * pi * coef) ** ((n - 1) // 2) * n ** ((n - 3) // 2))


def lower_mass():
    return mass(N, C / 4, UP) / sqrt_hi(Q(N))


def upper_mass(n):
    return mass(n, 177, PI) / sqrt_lo(Q(n))


def c(a):
    return C - Q(43, 3) * (1 + a)


def eps(a):
    return (
        Q(2, 5) * exp_hi(Q(23, 100) * (Q(64 * 6, 7) - 1 - a)) / PI
        + exp_hi(Q(23, 100) * (63 - a))
    ) / G


def tails():
    # Uniform upper envelope in the reduced angles.
    assert Q(43, 3) * Q(6, 7) * Q(1, 25) > Q(46, 100)
    assert c(3) > 728 and eps(3) < Q(11, 100000)
    floor = Q(11, 100000)
    cap = 3 * D2 / 2
    assert Q(216, 1000) > (16 * Q(44, 100) + 45 * Q(2, 15)) / 61
    # Average over the E slot, bounding the linear and quadratic errors.
    for j in range(77):
        lo = Q(j, 10000)
        hi = Q(j + 1, 10000)
        y = hi + Q(1, 1456)
        parity = Q(216, 1000) + Q(17, 10) * sqrt_hi(y) + Q(27, 2) * y
        assert parity * exp_hi(20 * lo) + floor / exp_lo(708 * hi) < Q(45, 100)
    assert Q(17, 20) / sqrt_lo(cap) + Q(27, 2) < 728 * Q(216, 1000)
    assert (88 * Q(45, 100) + Q(100012, 100000)) / 89 < Q(46, 100)
    assert exp_lo(708 * Q(77, 10000)) > 0
    assert exp_hi(20 * cap) + floor / exp_lo(708 * cap) < 1
    # Convexity gives the product bound using a total of 120 marks.
    pref = (
        Q(100012, 100000) ** B * sqrt_hi(C / c(0)) ** (B - 40) * sqrt_hi(C / c(3)) ** 40
    )
    par = sum(
        comb(N, i) * Q(46, 100) ** ((i * (N - i) + h - 1) // h)
        for i in range(1, 61)
        for h in [3 if i == 1 else 4]
    )

    assert (Q(81, 100) * Q(45, 100) + Q(19, 100) * Q(100012, 100000)) < Q(56, 100)
    par *= Q(56, 46) ** 18

    def bad(n):
        return comb(n, 2) * exp_hi(Q(177, 2) * D2 * (n - 2))

    t = Q(N - 4, 2)
    star = (sqrt_hi(1 / (4 * PI * 177 * t)) + exp_hi(177 * t * D2)) ** (N - 5)
    far = bad(N) * (upper_mass(N - 2) + bad(N - 2) * star)
    result = pref * (par * upper_mass(N) + (1 + par) * far) / lower_mass()
    assert 0 < result < Q(24, 1000)
    return Q(1 + result * SCALE // 1, SCALE)


# Normalized integral over |t|>d relative to G for the unsaturated bound.
def mills(b, d):
    return exp_hi(b * d * d) / (PI * b * d * G)


def positivity():
    d = Q(3, 100)
    y = D2 + d * d
    assert 1 - 127 * y / 2 > Q(1, 2)
    assert 127 * (D2 + Q(9, 100) ** 2) / 2 < 1
    assert Q(86, 3) * y / 2 < Q(11, 100)
    # Lower bound in units G * exp(-728 R).
    mid = d * exp_lo(C * y * Q(100, 89) - 728 * D2) / (UP * sqrt_hi(1 / (PI * C)))
    assert mid > mills(Q(728), Q(9, 100)) + eps(3) / exp_lo(728 * D2)


def moment(k):
    return sum(
        comb(k, i)
        * prod(range(1, 2 * i, 2))
        * T2**i
        * prod(range(3, 2 * (k - i) + 3, 2))
        * X2 ** (k - i)
        for i in range(k + 1)
    )


def center(m4):
    positivity()
    # E[q^2] by the trace identity for a Gaussian quadratic form.
    tr = V0 * T2 + Q(516, 7) * X2
    tr2 = (
        (V0 * T2) ** 2
        + 2 * T2 * X2 * Q(3, 4) * Q(172, 21) ** 2
        + X2**2 * (2 * Q(86, 3) ** 2 + Q(344, 21) ** 2)
    )
    vcost = (tr * tr + 2 * tr2) / 8 - m4 / 24 + Q(49, 1000) * 15 * tr**3
    assert vcost > 0
    radius = Q(12, 10000)
    # Gaussian probability excluded in the x variables.
    miss = B * 32 * exp_hi(Q(45, 100) * radius / X2)
    assert miss < Q(1, 10000)
    costs = []
    # Conditional bounds are sharper for lines with no wide marks.
    for a, wide in [(0, 0), (1, 0), (2, 0), (3, 0), (1, 1), (2, 1), (3, 1)]:
        d = Q(13 - a, 100)
        h = 27 + 31 * a + 7 * wide
        y = radius + d * d
        assert Q(86, 3) * y < Q(53, 100)
        assert h * y < 2
        assert (
            Q(27)
            + 30 * a
            + 7 * wide
            + 2 * a * Q(3, 2) * Q(15, 100)
            + a * (a - 1) * Q(2, 100)
            <= h
        )
        assert (
            a == 0
            or 22
            + 25 * a
            + 6 * wide
            + 2 * a * Q(3, 2) * Q(15, 100)
            + a * (a - 1) * Q(2, 100)
            <= 22 + 26 * a + 6 * wide
        )
        assert (1 / (24 * (1 - Q(53, 200))) - Q(19, 2400)) < Q(49, 1000)
        assert Q(96 * 3, 43 * 30) + Q(19, 100) < Q(1, 2) - Q(11, 96) * Q(53, 100)
        # For the integral on the core, certify >= G/5 for each line
        # by using |t|<=.03 and the elementary cosine lower bounds.
        # Sum of ordinary q is at most 2*C*(t^2+R).
        # Integrate with a Gaussian on this smaller interval.
        y0 = radius + Q(3, 100) ** 2
        assert Q(43, 3) * y0 < Q(31, 1000)
        # Integrate exp(-u) >= 1-u.
        f = Q(1000, 969)
        d0 = Q(3, 100)
        small = (
            2
            * d0
            * (1 - f * C * d0 * d0 / 3)
            * exp_lo(f * C * radius)
            * (1 - h * y0 / 2)
        )
        assert small > UP * sqrt_hi(1 / (PI * C)) / 5
        if a <= 1:
            # The intervening interval has nonnegative real integrand.
            start = Q(165, 1000)
            end = Q(255, 1000)
            assert h * (radius + start**2) < 2
            assert Q(86, 3) * (radius + end**2) < 2
            # q >= v0*t^2 - (344/21)*|t|*|x3|.
            assert V0 * start**2 - Q(344, 21) * start * sqrt_hi(3 * radius / 4) > Q(
                58, 100
            )
            for q in (Q(58, 100), Q(2)):
                assert 1 - q / 2 + Q(11, 96) * q * q < Q(76, 100)
            rel = (
                5
                * (
                    Q(76, 100) ** (63 - a) * 2 * (end - start) / PI
                    + Q(71, 100) ** (63 - a)
                )
                / G
            )
        else:
            rel = 5 * (eps(a) + mills(c(a), d))
        assert rel < Q(1, 100)
        lost = mills(C, d)
        keep = (1 - miss) * (1 - lost)
        # E[t^2 | |t|<=d] from integration by parts.
        tmin = T2 * (1 - 2 * d * exp_hi(C * d * d) / (PI * G * (1 - lost)))
        # Average z second moment of the exceptional sum including +1.
        z = Q(302, 15) if a == 0 else 22 + 26 * a + 6 * wide
        # Missing ordinary terms: E,F remove a+1, P removes one.
        removed = 1 + a - (Q(1, 150) if a == 1 else 0)
        cost = (
            K * vcost
            + (z * T2 + (64 if not a else 3 * h) * X2) / 2
            + h * h * moment(2) / 8
            + h**3 * moment(3) / (24 * (1 - h * y / 2))
        ) / keep
        assert 5 * miss < Q(2, 1000) ** 2
        cost -= removed * (V0 * tmin + Q(998, 1000) * Q(516, 7) * X2) / 2
        cost += rel / (1 - rel) + lost / (1 - lost)
        costs.append(cost)
    total = B * costs[0] + R * max((costs[i] - costs[0]) / i for i in range(1, 4))
    total += 18 * max([0] + [costs[i + 3] - costs[i] for i in range(1, 4)])
    assert -1 < total < 0
    return (1 - miss) * sum((-total) ** i / factorial(i) for i in range(6))


def count(cats):
    check_pi()
    global_decay()
    pair_check(cats)
    m4 = check_moments(cats)
    keep = center(m4) - tails()
    assert keep > 0
    return forest_bonus(cats) * lower_mass() * keep, (K * 103680 * 80640 ** (K - 1)) * G


# A lazy list. Each group stores its 64 masks and contributes four charges.
def forest_marks(component_excess=range(19)):
    # Ordinary forest followed by one wide mark per non-giant component.
    used = set()
    visited = {0}
    first = []
    for e, (line, pair) in OWNER.items():
        if (e[0] in visited) ^ (e[1] in visited) and line not in used:
            first.append(e)
            visited.update(e)
            used.add(line)
    assert len(first) == R
    order = first + [e for e in OWNER if e not in first]
    assert len(set(order)) == len(order) == comb(N, 2)
    for k in component_excess:
        for choice in combinations(order, R - k):
            parent = list(range(N))

            def root(i, parent=parent):
                while parent[i] != i:
                    i = parent[i]
                return i

            for i, j in choice:
                a, b = root(i), root(j)
                if a == b:
                    break
                parent[a] = b
            else:
                parts = defaultdict(list)
                for i in range(N):
                    parts[root(i)].append(i)
                giant = max(parts, key=lambda i: len(parts[i]))
                if len(parts[giant]) <= N - 47:
                    continue
                marks = [[] for line in LINES]
                for e in choice:
                    b, pair = OWNER[e]
                    marks[b].append(pair)
                picks = []
                for r in parts:
                    if r == giant:
                        continue
                    pool = []
                    for b, line in enumerate(LINES):
                        for e in WIDE:
                            nodes = [root(line[t]) for t in e]
                            if nodes.count(r) == 1:
                                pool.append((r, b, e, set(nodes) - {r}))
                    picks.append(pool)
                for selected in product(*picks):
                    ready = {giant}
                    for _ in range(k):
                        for r, b, e, need in selected:
                            if need <= ready:
                                ready.add(r)
                    if len(ready) != k + 1:
                        continue
                    if len({b for r, b, e, need in selected}) != k:
                        continue
                    for r, b, e, need in selected:
                        marks[b].append(e)
                    yield tuple(tuple(sorted(ls)) for ls in marks)
                    for r, b, e, need in selected:
                        marks[b].remove(e)


ZERO = (0, 0, 0, 0)


def group_item(row):
    if sum(z for mask, z, u in row) != -1:
        return None
    flows = [0] * 4
    for p, (_, z, u) in enumerate(row):
        for i, t in enumerate(turn(u, p % 4)):
            flows[i] += t if p < 32 else -t
    return tuple(mask for mask, z, u in row), tuple(flows)


def front(cats):
    V, E, F, _P, _H, _slopes = cats
    out = {}
    # The first tree uses distinct lines. Pair slots 0 and 32.
    ordinary_item = next(x for x in V if x[1] == 0)
    for mark in [()] + [(e,) for e in TYPES]:
        m = -4 if mark and len(mark[0]) == 3 else -12
        slots = [ordinary_item] * 64
        targets = {
            (z, u): (mask, z, u) for mask, z, u in (F[m, mark[0]] if mark else V)
        }
        slots[0] = next(x for x in E[m] if (-1 - x[1], x[2]) in targets)
        slots[32] = targets[-1 - slots[0][1], slots[0][2]]
        a = group_item(slots)
        assert a and a[1] == ZERO
        assert sum(mask.bit_count() for mask in a[0]) == 641 + len(mark)
        out[mark] = a
    return out


def options(cats, mark):
    V, E, F, P, H, slopes = cats
    if len(mark) == 1:
        for p in range(K if mark[0] in EDGES else 0):
            slots = [V] * K
            slots[p] = P[mark_at(mark[0], p)]
            for row in product(*slots):
                item = group_item(row)
                if item:
                    yield item
        for m in MUS:
            if not H[m]:
                continue
            for p, q in permutations(range(K), 2):
                slots = [V] * K
                for e, f in product(E[m], H[m]):
                    if paired_mark(slopes[e], p, slopes[f], q) != mark[0]:
                        continue
                    slots[p] = [e]
                    slots[q] = [f]
                    for row in product(*slots):
                        item = group_item(row)
                        if item:
                            yield item
    for m in MUS:
        for s in permutations(range(K), 1 + len(mark)):
            slots = [V] * K
            slots[s[0]] = E[m]
            for e, p in zip(mark, s[1:]):
                slots[p] = F[m, mark_at(e, p)]
            for row in product(*slots):
                item = group_item(row)
                if item:
                    yield item


def supports(cats):
    known = front(cats)

    def ordered(mark):
        if mark in known:
            yield known[mark]
        for item in options(cats, mark):
            if item != known.get(mark):
                yield item

    for marks in forest_marks():
        stack = []
        rows = [None] * B
        i = 0
        while i >= 0:
            if i == B:
                net = [0] * N
                for line, (_, charges) in zip(LINES, rows):
                    for point, u in zip(line, charges):
                        net[point] += u
                if not any(net):
                    yield tuple(x[0] for x in rows)
                i -= 1
                continue
            if len(stack) == i:
                stack.append(ordered(marks[i]))
            rows[i] = next(stack[i], None)
            if rows[i] is None:
                stack.pop()
                i -= 1
            else:
                i += 1


LOCAL = 10 * K * B
RANK = LOCAL + B + R
N_DIM = 28 * K * B
L = 112 * K * B
QBOUND = 64
HBOUND = 1000 * RANK * 20**18
T = 1 + HBOUND**2 * QBOUND + (2 * HBOUND + 1) * HBOUND**2 * QBOUND**2 * L


def rhs(i):
    if i < LOCAL:
        return 16 if i % 10 < 7 else 28
    return 24 * K - 2 if i < LOCAL + B else 0


def column(i):
    block, j = divmod(i, 28)
    g, p = divmod(block, K)
    m = {10 * block + j // 4: 1}
    if j % 4 < 3:
        m[10 * block + 7 + j % 4] = 1
    if j in Z:
        m[LOCAL + g] = 1
    if j % 4 < 2:
        k = (0, 1, 2, 0, 1, 2, 3)[j // 4]
        v = LINES[g][(k + p) % 4]
        if v:
            m[LOCAL + B + v - 1] = 1 if p < 32 else -1
    return m


RHS_NORM = B * K * (7 * 16**2 + 3 * 28**2) + B * (24 * K - 2) ** 2


def game(i, j):
    """Entry of the single integer partnership game, zero based."""
    assert 0 <= i < N_DIM and 0 <= j < N_DIM
    q = 0
    if i // 28 == j // 28:
        q = reward([int(a == j % 28) for a in range(28)])[i % 28]
    u, v = column(i), column(j)
    cross = sum(x * v.get(i, 0) for i, x in u.items())
    lin = sum(x * rhs(i) for col in (u, v) for i, x in col.items())
    return L * L * q - T * (L * L * cross - L * lin + RHS_NORM)


def uniform_certificate():
    assert L == 7 * B * K * rhs(0)
    matrix = [reward([int(i == j) for i in range(28)]) for j in range(28)]
    assert all(matrix[i][j] == matrix[j][i] for i in range(28) for j in range(28))
    assert max(sum(map(abs, row)) for row in matrix) <= QBOUND
    assert RANK == 775730 and N_DIM == 2168320
    assert 2 + 1 + 1 <= 2**2
    for g in (0, B - 1):
        for i in range(28 * K):
            assert sum(a * a for a in column(28 * K * g + i).values()) <= 4
    # A unit RHS needs one local solve and one group correction,
    # giving this initial upper bound for every subset sum.
    before = 1 + len(Z)
    flow = 1 + 14 * before
    # A wide direction has l1 norm at most 12 on points.
    # Eliminate in reverse attachment order, then solve on the forest.
    assert 1 + 12 <= 20
    assert RANK * (before + 3 * flow * 20**18) <= HBOUND
    beta = T - HBOUND**2 * QBOUND
    assert beta > 0
    shift = Q(HBOUND**2 * QBOUND * L, beta)
    assert shift < 1 and (2 * HBOUND + 1) * QBOUND * shift < 1


def main():
    uniform_certificate()
    cats = cat()
    first = next(supports(cats))
    assert len(first) == B
    assert all(len(g) == K and all(0 < m < 1 << 28 for m in g) for g in first)
    assert sum(m.bit_count() for g in first for m in g) == RANK
    # Also exercise the new construction on a two-component forest.
    marks = next(
        row for row in forest_marks((1,)) if all(len(mark) <= 1 for mark in row)
    )
    assert sum(len(e) > 2 for mark in marks for e in mark) == 1
    starters = front(cats)
    assert all(starters[mark][1] == ZERO for mark in marks)
    assert sum(mask.bit_count() for mark in marks for mask in starters[mark][0]) == RANK
    a, b = count(cats)
    lo = 1497510734000
    assert lo > 1497504412200
    chunk = 28 * K
    den = 10 ** (12 * chunk)
    m = lo**chunk // den + 1
    assert N_DIM == chunk * B and lo**chunk < m * den
    unit = b * SCALE // m
    assert unit > 0 and unit**B * a.numerator >= SCALE**B * a.denominator
    print(f'{{"interval": ["1.{lo - 10**12:012d}", "2"]}}')


if __name__ == "__main__":
    main()

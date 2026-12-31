"""Forests on a cyclic design and independent row swaps. See README for the common face and count proof."""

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


N = 109
PARTS = 3
SWAP = (0, 2, 12, 14, 16, 18)
OFFSET = {}
AUX = {m: [] for m in MUS}


def blocks():
    units = {pow(i, 6, N) for i in range(1, N)}
    lines = {
        tuple(sorted((t + u * j) % N for j in (0, 1, 3, 60)))
        for u in units
        if u < N - u
        for t in range(N)
    }
    assert len(lines) == 981
    out = {}
    for b, line in enumerate(sorted(lines)):
        for i, j in EDGES:
            pair = line[i], line[j]
            assert line[i] < line[j] and pair not in out
            out[pair] = (b, (i, j))
    assert len(out) == 5886
    return tuple(sorted(lines)), out


LINES, OWNER = blocks()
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
            item = mask, z, a
            off = sum(x[p[i]] for i in SWAP) - 24
            assert OFFSET.setdefault(item, off) == off
            dest.append(item)

    def invisible(x, d, m):
        for p in perms:
            if sum(d[p[i]] for i in SWAP) != 1:
                continue
            mask = sum(1 << i for i, j in enumerate(p) if x[j])
            u = tuple(t // 2 - 4 for t in raw(tuple(x[i] for i in p)))
            key = mask, sum(u[:3]), colors(u)
            off = sum(x[p[i]] for i in SWAP) - 24
            assert off % 2 and mask.bit_count() == 11 and key[1] % 2 == 0
            assert OFFSET.setdefault(key, off) == off
            AUX[m].append(key)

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
                if rem or t <= 0 or (s == 1 and t % 4 != 2) or (t % 2 and any(raw(d))):
                    continue
                x = tuple(l + t * r for l, r in zip(v, d))
                if min(x) < 0 or sum(k > 0 for k in x) != 11:
                    continue
                gaps = [g + m * y - t * u for g, y, u in zip(a, S, G[i])]
                assert gaps[i] == 0
                if min(gaps[:i] + gaps[i + 1 :]) > 0:
                    if t % 2:
                        assert not s
                        invisible(x, d, m)
                    else:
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
    for m, ls in AUX.items():
        assert len(ls) == len({mask for mask, z, u in ls}) == 11520
        moments(ls, "W")
    assert all(
        OFFSET[x] % 2 == 0
        for ls in [V, *E.values(), *F.values(), *P.values(), *H.values()]
        for x in ls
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
        assert sum(M[i][i] for i in range(1, 5)) <= 133 * n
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
    assert (
        sum(mat[i][i] for i in range(1, 5))
        <= n * {"E": 70, "F": 62, "P": 80, "W": 79}[kind]
    )
    if kind == "E":
        assert mat[0][0] * 10 <= 213 * n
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
                <= (
                    28
                    if sum(bits) == 2
                    else 289
                    if bits[3] == int(sum(bits) == 1)
                    else 121
                )
                * n
                * n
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
    return moments_of_forms(V, E)


def moments_of_forms(V, E):
    # J is the scaled covariance for an ordinary grid. Use sums of
    # powers of its eigenvalues for quadratic and cubic expectations.
    def entries(ls, shift):
        for (z, w), n in Counter((z + shift, u) for _, z, u in ls).items():
            yield (z,) + w, Q(n, len(ls))

    def ip(a, b):
        return T2 * a[0] * b[0] + X2 * dot(a[1:], b[1:])

    v = list(entries(V, 0))
    wt = (T2,) + (X2,) * 4
    mat = [
        [sum(n * x[i] * x[j] for x, n in v) * wt[j] for j in range(5)] for i in range(5)
    ]

    def trace(d):
        return sum(
            prod(mat[i][j] for i, j in zip(ids, ids[1:] + ids[:1]))
            for ids in product(range(5), repeat=d)
        )

    tr, t2, t3 = map(trace, (1, 2, 3))
    q2 = tr**2 + 2 * t2
    q3 = tr**3 + 6 * tr * t2 + 8 * t3
    q4 = 105 * tr**4
    m4 = m6 = qm4 = Q(0)
    for x, n in v:
        a = ip(x, x)
        b = sum(x[i] * wt[i] * mat[i][j] * x[j] for i, j in product(range(5), repeat=2))
        m4 += 3 * n * a**2
        m6 += 15 * n * a**3
        qm4 += n * (3 * a * a * tr + 12 * a * b)
    cap = Q(53, 100)
    assert (1 + cap / 2) * Q(11, 96) <= Q(1, 4)
    # q^2 (1/96 - q/64 + q^2/64) is nonnegative on the full Gaussian domain.
    assert Q(1, 64) ** 2 < 4 * Q(1, 96) * Q(1, 64)
    vcost = (
        q2 / 8
        - m4 / 24
        + q3 / 24
        - qm4 / 48
        + (1 + cap / 2) * m6 / 720
        + q4 / (64 * (1 - cap / 2))
    )
    e = list(entries([x for ls in E.values() for x in ls], 1))
    e4 = sum(3 * n * ip(x, x) ** 2 for x, n in e)
    e6 = sum(15 * n * ip(x, x) ** 3 for x, n in e)
    assert e4 > 0 and e6 > 0
    return vcost, e4, e6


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
            base = w**a * Q(962, 1000) ** comb(a, 2)
            assert weight(mark, cats) >= base
            if a < 3:
                for e in WIDE:
                    assert (
                        weight(mark + (e,), cats)
                        >= base * weights[len(e)] * Q(79, 100) ** a
                    )

    assert all(sum(v in line for line in LINES) == 36 for v in range(N))
    attach = 36 * (3 * weights[3] + weights[4])
    trees = [1, 1] + [j ** (j - 2) for j in range(2, N + 1)]
    skip = weights[3] / (3 * weights[3] + weights[4])
    forests = [1] + [0] * 46
    result = Q(0)
    for k in range(19):
        for j in range(k, 47):
            if not forests[j]:
                continue
            i = N - j
            u = (1 - skip) / 36
            survive = (
                (1 + u) ** max(0, k - 1) * (1 - (j - 1) * u)
                - comb(k, 2) * 2 * skip / 1296
                if k
                else Q(1)
            )
            survive = Q(survive * 10**12 // 1, 10**12)
            if survive <= 0:
                continue
            # Conditional pair bounds for the fixed component sizes.
            # Pairs internal to the giant cost at most four,
            # and a small edge can meet at most one disjoint giant edge.
            left = j - k
            normal = (
                4
                + Q(2 * left, i)
                + (Q(3 * j, 107) + Q(2 * comb(left, 2), 107 * 106)) / survive
            )
            mixed = k * (Q(6, i) + (Q(6 * j, 108 * 107) + 6 * skip / 108) / survive)
            loss = (Q(38, 962) + Q(1, 264)) * normal + Q(21, 79) * mixed
            # Auxiliary choice loss vs all lines available.
            loss += (k + Q(3, 100) * (R - k)) / 264
            loss += Q(8, 10000) * (normal + mixed) + k * Q(23, 10000)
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
    # Bound the joint constant and linear term by the complex modulus.
    for a, b in [(Q(2, 15), Q(11, 10)), (Q(44, 100), Q(17, 10))]:
        assert b * b / (2 * a) + Q(27, 2) < 19
    assert Q(28, 100) <= Q(53, 100) ** 2
    assert Q(53, 100) <= 2 * sqrt_lo(Q(216, 1000) * Q(11, 2))
    for j in range(77):
        lo = Q(j, 10000)
        hi = Q(j + 1, 10000)
        y = hi + Q(1, 1456)
        parity = Q(216, 1000) + 19 * y
        assert parity * exp_hi(20 * lo) + floor / exp_lo(708 * hi) < Q(35, 100)
    assert 19 < 728 * Q(216, 1000)
    assert (88 * Q(35, 100) + Q(100012, 100000)) / 89 < Q(36, 100)
    assert exp_lo(708 * Q(77, 10000)) > 0
    assert exp_hi(20 * cap) + floor / exp_lo(708 * cap) < 1
    # Convexity gives the product bound using at most 120 effective marks.
    pref = (
        Q(100012, 100000) ** B * sqrt_hi(C / c(0)) ** (B - 40) * sqrt_hi(C / c(3)) ** 40
    )
    par = sum(
        comb(N, i) * Q(36, 100) ** ((i * (N - i) + h - 1) // h)
        for i in range(1, 55)
        for h in [3 if i == 1 else 4]
    )

    assert (Q(81, 100) * Q(35, 100) + Q(19, 100) * Q(100012, 100000)) < Q(48, 100)
    par *= Q(48, 36) ** 18

    def bad(n):
        return comb(n, 2) * exp_hi(Q(177, 2) * D2 * (n - 2))

    t = Q(N - 6, 2)
    star = (sqrt_hi(1 / (4 * PI * 177 * t)) + exp_hi(177 * t * D2)) ** (N - 7)
    far = bad(N) * (
        upper_mass(N - 2) + bad(N - 2) * (upper_mass(N - 4) + bad(N - 4) * star)
    )
    result = pref * (par * upper_mass(N) + (1 + par) * far) / lower_mass()
    assert 0 < result < Q(1, 10000)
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


def center(data):
    positivity()
    vcost, e4, e6 = data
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
            or Q(213, 10)
            + 25 * a
            + 6 * wide
            + 2 * a * Q(3, 2) * Q(15, 100)
            + a * (a - 1) * Q(2, 100)
            <= Q(213, 10) + Q(51, 2) * a + 6 * wide
        )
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
        z = Q(302, 15) if a == 0 else Q(213, 10) + Q(51, 2) * a + 6 * wide
        # Missing ordinary terms: E,F remove a+1, P removes one.
        removed = 1 + a - (Q(1, 150) if a == 1 else 0)
        cost = (
            K * vcost
            + (z * T2 + (64 if not a else 70 + 63 * a + 17 * wide) * X2) / 2
            + h * h * moment(2) / 8
            + h**3 * moment(3) / (24 * (1 - h * y / 2))
        ) / keep
        if a == 0:
            assert 105 * (miss + lost) < 9 * Q(1, 100) ** 2
            cost += e6 / (720 * keep) - Q(99, 100) * e4 / 24
        assert 3 * miss < Q(4, 1000) ** 2
        cost -= removed * (V0 * tmin + Q(996, 1000) * Q(516, 7) * X2) / 2
        cost += rel / (1 - rel) + lost / (1 - lost)
        costs.append(cost)
    delta = costs[1] - costs[0]
    add = costs[4] - costs[1]
    step = Q(8, 10000)
    assert 0 < add < Q(23, 10000)
    for i in range(1, 4):
        for f in (0, 1):
            assert costs[i + 3 * f] <= costs[0] + delta * i + add * f + step * comb(
                i, 2
            )
    # Charge pair overlaps on the forest separately in forest_bonus.
    total = B * costs[0] + (R + PARTS) * delta + PARTS * add + step * PARTS
    assert -2 < total < 0
    assert Q(8, 10000) * R + Q(23, 10000) * 18 < Q(1, 2)
    # tail and exceptional-event errors must account for exp(step * overlaps).
    return (1 - miss) * sum((-total) ** i / factorial(i) for i in range(12))


def sign_checks(cats):
    V, E, F, P, H, slopes = cats
    for ls in [V, *E.values(), *F.values(), *P.values(), *H.values(), *AUX.values()]:
        pool = set(ls)
        for item in ls:
            mask, z, w = item
            sw = ((mask & 0x5555555) << 1) | ((mask & 0xAAAAAAA) >> 1), z, w
            assert sw in pool and OFFSET[sw] == -OFFSET[item]
            assert slopes.get(item) == slopes.get(sw) and abs(OFFSET[item]) <= 24
            flip = (
                ((mask & 0x1111111) << 1)
                | ((mask & 0x2222222) >> 1)
                | (mask & 0xCCCCCCC),
                z,
                w,
            )
            assert flip in pool and slopes.get(item) == slopes.get(flip)
            x, y = OFFSET[item], OFFSET[flip]
            assert (x + y) % 2 == 0 and abs(x + y) <= 28 and abs(x - y) <= 28
            assert x * x + y * y <= 784
    counts = Counter()
    for v in ordinary():
        for perm in labels():
            a, b, c, d = [sum(v[perm[4 * j + i]] for j in (0, 3, 4)) for i in range(4)]
            assert a + b + c + d == 48 and not (a % 4 or b % 4 or c % 4 or d % 4)
            z = charge(v, Z) // 2 - 12
            counts[z, abs(a - b) // 2, abs(c - d) // 2] += 1
    assert sum(counts.values()) == 80640
    return counts


def tilted(counts, mode):
    # Upper weights, rounded up at fixed scale.
    hist = Counter()
    scale = 10**10
    for (z, a, b), n in counts.items():
        v = a * a + b * b
        assert v <= 392
        if mode == 0:
            # exp(v/600) <= (1-v/(600*1024))^(-1024)
            f = Q(600 * 1024, 600 * 1024 - v) ** 1024
        elif mode == 1:
            f = exp_hi(Q(int(2 in (a, b))))
        elif mode == 2:
            f = exp_hi(Q(v, 150))
        else:
            f = Q(1)
        hist[z] += n * (f * scale // 1 + 1)
    den = 80640 * scale
    row = {0: 1}
    for _ in range(60):
        tmp = Counter()
        for x, n in row.items():
            for z, k in hist.items():
                tmp[z + x] += k * n
        row = tmp
    return Q(max(row.values()) * SCALE // den**60 + 1, SCALE), Q(
        sum(hist.values()), den
    )


def extra_balance(cats):
    hist = sign_checks(cats)
    u, pos = tilted(hist, 0)
    v, _ = tilted(hist, 1)
    w, _ = tilted(hist, 2)
    n = B // PARTS
    assert n * PARTS == B and n == 327
    assert 1 <= pos <= 1 + Q(392, 600)
    # Each bad event costs less than G^B times 10^-300.
    cap = 116 * K * B
    exc = B + R + PARTS
    assert cap > 392 * exc
    assert (
        u**B * pos ** (4 * B - exc) * exp_hi(Q(cap - 392 * exc, 600 * 200)) ** 200
        < G**B / 10**300
    )
    normal = tilted(hist, 3)[0]
    assert v**n * normal ** (B - n) * 3**2400 < G**B / 10**300
    assert w**n * normal ** (B - n) * 3**6667 < G**B / 10**300
    # The surviving ordinary slots alone have variance >= 10^6 per part.
    # After reflection keep those slots and one odd frequency.
    small = Q(9, 1000)
    assert 14 * Q(1, 10) < PI / 2
    assert exp_hi(Q(10**6) * small**2 / 2) < Q(1, 10**16)
    err = 2 * exp_hi(2400 * 2 * Q(1, 10) ** 2) + 2 * exp_hi(Q(999000) * small**2 / 2)
    err += 14 * sqrt_hi(2 / PI) / sqrt_lo(Q(999000)) ** 3
    # Bound the log remainder by 26*V*t^4, including cos(t).
    assert Q(196, 8) / (1 - (14 * small) ** 2 / 2) < 26
    assert 1 - Q(78, 10**6) - Q(1, 10**16) - err * sqrt_hi(
        UP * (K * n * 392 + 1) / 2
    ) > Q(9997, 10000)
    return (Q(9997, 10000) * sqrt_lo(2 * PARTS / (UP * (cap + PARTS)))) ** PARTS


def count(cats):
    check_pi()
    global_decay()
    pair_check(cats)
    data = check_moments(cats)
    keep = center(data) - 2 * tails()
    assert keep > 0
    signs = extra_balance(cats)
    # For the auxiliary placement loss see forest_bonus.
    n = B // PARTS
    assert Q(62, 63) * Q(88, 89) > Q(97, 100)
    picks = Q(63 * 11520, 80640) ** PARTS * n**PARTS
    assert lower_mass() * keep > Q(1, 10**294)
    assert 14 * 10**294 < 10**300
    return forest_bonus(cats) * picks * signs * (
        lower_mass() * keep - Q(14, 10**300)
    ), (K * 103680 * 80640 ** (K - 1)) * G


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
    return tuple(mask for mask, z, u in row), tuple(flows), sum(OFFSET[x] for x in row)


def front(cats):
    V, E, F, _P, _H, _slopes = cats
    out = {}
    # The first tree uses distinct lines. Pair slots 0 and 32.
    ordinary_item = next(x for x in V if x[1] == 0 and OFFSET[x] == 0)
    for mark in [(), None] + [(e,) for e in TYPES]:
        m = -4 if mark and len(mark[0]) == 3 else -12
        slots = [ordinary_item] * K
        ls = AUX[m] if mark is None else F[m, mark[0]] if mark else V
        target = int(mark is None)
        targets = {(z, u, OFFSET[mask, z, u]): (mask, z, u) for mask, z, u in ls}
        slots[0] = next(
            x for x in E[m] if (-1 - x[1], x[2], target - OFFSET[x]) in targets
        )
        slots[32] = targets[-1 - slots[0][1], slots[0][2], target - OFFSET[slots[0]]]
        a = group_item(slots)
        assert a and a[1] == ZERO and a[2] == target
        assert sum(mask.bit_count() for mask in a[0]) == 641 + (
            1 if mark is None else len(mark)
        )
        out[mark] = a
    return out


def options(cats, mark, aux):
    V, E, F, P, H, slopes = cats
    if not aux and len(mark) == 1:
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
        for s in permutations(range(K), 1 + len(mark) + int(aux)):
            slots = [V] * K
            slots[s[0]] = E[m]
            if aux:
                slots[s[-1]] = AUX[m]
            for e, p in zip(mark, s[1:]):
                slots[p] = F[m, mark_at(e, p)]
            for row in product(*slots):
                item = group_item(row)
                if item:
                    yield item


def assignments(marks):
    pools = [
        [
            i
            for i in range(j, B, PARTS)
            if not marks[i] or (len(marks[i]) == 1 and marks[i][0] in EDGES)
        ]
        for j in range(PARTS)
    ]
    for pool in pools:
        pool.sort(key=lambda i: len(marks[i]))
    yield from product(*pools)


def supports(cats):
    known = front(cats)

    def ordered(mark, aux):
        start = known.get(mark) if not aux else (known[None] if not mark else None)
        if start:
            yield start
        for item in options(cats, mark, aux):
            if item != start:
                yield item

    for marks in forest_marks():
        for chosen in assignments(marks):
            stack = []
            rows = [None] * B
            i = 0
            while i >= 0:
                if i == B:
                    net = [0] * N
                    extra = [-1] * PARTS
                    for g, (masks, charges, y) in enumerate(rows):
                        extra[g % PARTS] += y
                        for point, u in zip(LINES[g], charges):
                            net[point] += u
                    if not any(net) and not any(extra):
                        yield tuple(x[0] for x in rows)
                    i -= 1
                    continue
                if len(stack) == i:
                    stack.append(ordered(marks[i], i in chosen))
                rows[i] = next(stack[i], None)
                if rows[i] is None:
                    stack.pop()
                    i -= 1
                else:
                    i += 1


LOCAL = 10 * K * B
RANK = LOCAL + B + R + PARTS
N_DIM = 28 * K * B
L = 112 * K * B
QBOUND = 64
HBOUND = 10000 * RANK**2 * 20**18
T = 1 + HBOUND**2 * QBOUND + (3 * HBOUND + 1) * HBOUND**2 * QBOUND**2 * L


def rhs(i):
    if i < LOCAL:
        return 16 if i % 10 < 7 else 28
    if i >= RANK - PARTS:
        return 24 * K * (B // PARTS) + 1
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
    if j in SWAP:
        m[RANK - PARTS + g % PARTS] = 1
    return m


RHS_NORM = (
    B * K * (7 * 16**2 + 3 * 28**2) + B * (24 * K - 2) ** 2 + PARTS * rhs(RANK - 1) ** 2
)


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
    assert RANK == 628932 and N_DIM == 1757952
    assert 2 + 1 + 1 + 1 <= 3**2
    for g in (0, B - 1):
        for i in range(28 * K):
            assert sum(a * a for a in column(28 * K * g + i).values()) <= 5
    # A unit RHS needs one local solve and one group correction,
    # giving this initial upper bound for every subset sum.
    before = 1 + len(Z)
    flow = 1 + 14 * before
    # A wide direction has l1 norm at most 12 on points.
    # Eliminate in reverse attachment order, then solve on the forest.
    assert 1 + 12 <= 20
    assert RANK * (1 + (1 + RANK) * (before + 3 * flow * 20**18)) <= HBOUND
    beta = T - HBOUND**2 * QBOUND
    assert beta > 0
    shift = Q(HBOUND**2 * QBOUND * L, beta)
    assert shift < 1 and (3 * HBOUND + 1) * QBOUND * shift < 1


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
    chosen = next(assignments(marks))
    assert all(not marks[g] for g in chosen)
    assert (
        sum(
            mask.bit_count()
            for g, mark in enumerate(marks)
            for mask in starters[None if g in chosen else mark][0]
        )
        == RANK
    )
    a, b = count(cats)
    lo = 1497512521500
    assert lo > 1497510734000
    chunk = 28 * K
    den = 10 ** (12 * chunk)
    m = lo**chunk // den + 1
    assert N_DIM == chunk * B and lo**chunk < m * den
    unit = b * SCALE // m
    assert unit > 0 and unit**B * a.numerator >= SCALE**B * a.denominator
    print(f'{{"interval": ["1.{lo - 10**12:012d}", "2"]}}')


if __name__ == "__main__":
    main()

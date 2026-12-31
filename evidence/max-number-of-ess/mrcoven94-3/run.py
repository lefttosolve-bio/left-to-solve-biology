"""Three balances on transportation grids. See README for the simultaneous face proof."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import isqrt

if not __debug__:
    raise SystemExit(1)

K = 64
J = (4, 5, 12, 13, 20, 21)
MUS = (-12, -4, 4, 12)
Z = (0, 1, 4, 5, 8, 9)
Y = (0, 1, 12, 13, 16, 17)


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


def catalog():
    # Store labeled masks for the certificate, aggregated by charges and slopes.
    V = defaultdict(list)
    E = {m: defaultdict(list) for m in MUS}
    F = {m: defaultdict(list) for m in MUS}
    H = {m: defaultdict(list) for m in MUS}
    A = {m: defaultdict(list) for m in MUS}
    perms = list(labels())

    def insert(cat, x, d=None, m=None):
        s = charge(d, Z) if d else 0
        z = charge(x, Z)
        for perm in perms:
            y = sum(x[perm[i]] for i in Y)
            r = sum(d[perm[i]] for i in Y) if d else 0
            third = sum(x[perm[i]] for i in J)
            assert third % 2 == 0
            u = third // 2 - 12
            dst = cat
            if cat is not V and s == 0 and r <= 0:
                if r or sum(d[perm[i]] for i in J) <= 0:
                    continue
                dst = A[m]
            assert -12 <= u <= 12
            assert y % 2 == 0 and abs(r) <= 2 and 0 <= y <= 48 and 0 <= z <= 48
            mask = sum(1 << i for i, j in enumerate(perm) if x[j])
            dst[z // 4, y // 2, r].append((mask, u))

    for v in ordinary():
        assert all(sum(v[i::4]) == 28 for i in range(4))
        assert all(sum(v[i : i + 4]) == 16 for i in range(0, 28, 4))
        assert sum(t > 0 for t in v) == 10
        D = list(directions(v))
        S = [charge(d, Z) for d in D]
        a = [-dot(d, reward(v)) for d in D]
        assert all(g > 12 * abs(s) for g, s in zip(a, S))
        insert(V, v)
        for i, d in enumerate(D):
            s = S[i]
            if s < 0:
                continue
            assert s <= 2
            curv = dot(d, reward(d))
            assert curv > 0
            for m in MUS:
                t, rem = divmod(a[i] + m * s, curv)
                if rem or t <= 0 or t % 2 or (s == 1 and t % 4 != 2):
                    continue
                x = tuple(l + t * h for l, h in zip(v, d))
                if min(x) < 0 or sum(l > 0 for l in x) != 11:
                    continue
                q = reward(x)
                gaps = [m * u - dot(f, q) for u, f in zip(S, D)]
                assert gaps[i] == 0
                if min(gaps[:i] + gaps[i + 1 :]) <= 0:
                    continue
                assert charge(x, Z) % 4 == (2 if s == 1 else 0)
                insert((F, E, H)[s][m], x, d, m)

    def check(cats):
        seen = set()
        for cat in cats:
            for (i, j, r), masks in cat.items():
                for mask, u in masks:
                    key = (mask, i, j)
                    assert key not in seen
                    seen.add(key)
        return len(seen)

    assert check([V]) == 80640
    assert check(E.values()) == 103680
    for m in MUS:
        assert check([E[m]]) == (28800 if abs(m) == 12 else 23040)
        assert check([F[m]]) == (40896 if abs(m) == 12 else 40128)
        assert check([H[m]]) == (0 if abs(m) == 12 else 1728)
        assert check([A[m]]) == (20064 if abs(m) == 12 else 19680)
        for ls in E[m].values():
            assert sum(1 if u % 2 else -1 for mask, u in ls) == 0
    return V, E, F, H, A


def power(v, k, goal):
    # One row per z degree. Each 112-bit limb is one y coefficient.
    assert sum(v.values()) == 80640
    assert min(min(a, b) for a, b in v) >= 0
    assert max(max(a, b) for a, b in v) <= 12
    # The total mass bound before each division prevents carries.
    assert k == 60
    rows = {0: 1 << 76}
    scale = -76
    mask = ((1 << 96) - 1) * (((1 << (112 * (12 * k + 1))) - 1) // ((1 << 112) - 1))
    for step in range(1, k + 1):
        low = max(0, goal - 12 * (k - step + 4))
        high = min(12 * step, goal)
        assert 80640**step < 1 << (112 + scale)
        new = {}
        for i in range(low, high + 1):
            cache = [0] * 13
            for (h, j), c in v.items():
                if i - h in rows:
                    cache[j] += rows[i - h] * c
            a = sum(c << (112 * j) for j, c in enumerate(cache))
            new[i] = (a >> 16) & mask
        rows = new
        scale += 16
    assert scale == 884
    return {
        i: [((a >> (112 * j)) & ((1 << 96) - 1)) for j in range(12 * k + 1)]
        for i, a in rows.items()
    }


def convolve(a, b):
    out = Counter()
    for (i, j), n in a.items():
        for (l, h), m in b.items():
            out[i + l, j + h] += n * m
    return out


def polynomials(cats):
    V, E, F, H, A = cats

    def base(cat):
        p, q = Counter(), Counter()
        for (i, j, r), ls in cat.items():
            p[i, j] += len(ls)
            q[i, j] += sum(u * u for mask, u in ls)
        return p, q

    def mul(x, y):
        a, b = x
        c, d = y
        return convolve(a, c), convolve(a, d) + convolve(b, c)

    out = [(Counter(), Counter()) for _ in range(4)]
    for m in MUS:
        e = base(E[m])
        a = base(A[m])
        w, b = mul(e, base(F[m]))
        if H[m]:
            for r in (-2, -1, 0, 1, 2):
                g, h = mul(
                    base({k: v for k, v in E[m].items() if k[2] == r}),
                    base({k: v for k, v in H[m].items() if k[2] != 2 * r}),
                )
                w.update(g)
                b.update(h)
        for (p, q), (x, y) in zip(out, (e, (w, b), mul(e, a), mul((w, b), a))):
            p.update(x)
            q.update(y)
    return base(V), out


def finish(P, f, goal):
    # Pack second degrees; at most 96 bits per coefficient in P.
    bits = 96 + sum(f.values()).bit_length()
    size = (bits + 7) // 8
    w = 8 * size
    a = defaultdict(int)
    for (i, j), c in f.items():
        a[i] += c << (w * j)
    x = 0
    for i, b in a.items():
        row = P[goal - i]
        x += b * int.from_bytes(
            b"".join(u.to_bytes(size * 2, "little") for u in row), "little"
        )
    s = x.to_bytes(size * (24 * K + 1), "little")
    return [int.from_bytes(s[i : i + size], "little") for i in range(0, len(s), size)]


def decay(V):
    out = Counter()
    for (i, j, r), ls in V.items():
        n = len(ls)
        c = Counter(u for mask, u in ls)
        d = Counter()
        for u, a in c.items():
            for w, b in c.items():
                if u > w:
                    d[u - w] += a * b
        vs = sum(h * h * a for h, a in d.items())
        assert all(2 <= h <= 24 and h % 2 == 0 for h in d)
        b = Fraction(46 * 35**2 * vs, 100 * 10**6)
        assert 0 <= b < n * n
        if 2 * d[2] * Fraction(42, 100) ** 2 < b:
            b = Fraction(0)
        # Taylor bound for 1 - cos on each subinterval
        for k in range(35, 450):
            a = 0
            for h, w in d.items():
                lo = k * h
                hi = (k + 1) * h
                dist = min(max(lo - 6284 * q, 6283 * q - hi, 0) for q in range(3))
                a += w * dist**2 * (12 * 10**6 - dist**2)
            if a < b * 24 * 10**12:
                b = Fraction(0)
                break
        out[i, j] = int(10**6 * n * (1 - (1 - b / (n * n)) ** 61))
    return out


D = 12
GEN = (
    1,
    2,
    4,
    8,
    16,
    32,
    64,
    128,
    256,
    512,
    1024,
    2048,
    2573,
    2810,
    297,
    1015,
    666,
    2616,
    3990,
    3498,
    2992,
    1299,
    106,
    2140,
    2924,
    1672,
)
R = (1 << D) - 1
GRAPH = tuple((v, v ^ g) for g in GEN for v in range(R + 1) if v < (v ^ g))
B = len(GRAPH)
N_DIM = 28 * K * B
VARS = 1529
PREC = 10**25
ROOT = isqrt(2 * VARS * 3141592653589 * PREC**2 // 10**12)
WINDOW = 240


def check_pi():
    def partial(d, n):
        return sum(
            Fraction((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(n)
        )

    assert Fraction(3141592653589, 10**12) < 16 * partial(5, 12) - 4 * partial(239, 5)

    assert 16 * partial(5, 13) - 4 * partial(239, 6) < Fraction(3141592653590, 10**12)


def tree_count():
    assert len(set(GEN)) == len(GEN) == 26
    assert all(0 < g <= R for g in GEN)
    assert all(1 << j in GEN for j in range(D))
    # Every edge has 25 edge-disjoint length-three detours.
    assert all(g ^ h not in GEN for g in GEN for h in GEN)
    count = 1
    for v in range(1, R + 1):
        count *= 2 * sum((v & g).bit_count() % 2 for g in GEN)
    assert count % (R + 1) == 0
    return count // (R + 1)


def exp_bounds(num, den):
    """Outward rounding of PREC * exp(-num/den)."""
    assert 0 <= num <= 32 * den
    d = 32 * den

    def approx(deg):
        lo = hi = PREC
        for i in range(deg, 0, -1):
            lo, hi = (
                PREC - (num * hi + i * d - 1) // (i * d),
                PREC - num * lo // (i * d),
            )
        return lo, hi

    lo, hi = approx(23)[0], approx(24)[1]
    assert lo > 0
    for _ in range(5):
        lo, hi = lo * lo // PREC, (hi * hi + PREC - 1) // PREC
    return lo, hi


def marginal(k):
    # Lower and upper bounds on the mass at k relative to zero.
    q, r = divmod(abs(k), 25)
    norm = k * k + 3 * ((25 - r) * q * q + r * (q + 1) ** 2)
    return exp_bounds(norm, 2 * VARS)[0], exp_bounds(27 * k * k, 50 * VARS)[1]


def costs(U, W):
    # All marginal weights are relative to the zero bin, scaled by PREC.
    weights = {k: marginal(k) for k in range(-WINDOW, WINDOW + 1)}
    mass = sum(l for l, h in weights.values())
    first = WINDOW + 1
    tail = 2 * exp_bounds(27 * first**2, 50 * VARS)[1]
    tail = tail * (50 * VARS + 27 * (2 * first + 1)) // (27 * (2 * first + 1)) + 1
    prob = 1 - Fraction(B * tail, mass)
    assert 0 < prob <= 1

    def log_loss(row):
        amp = sum(row) * PREC // ROOT
        score = 0
        for k, (lo, hi) in weights.items():
            w = row[12 * K + k] * row[12 * K - k]
            assert w > 0
            # Upper bound twice the log loss after pairing k with -k.
            err = (amp * exp_bounds(k * k, 2 * VARS)[1]) ** 2 - w * PREC**2
            assert 100 * err >= -w * PREC**2
            score += (err * (hi if err >= 0 else lo) + w * PREC**2 - 1) // (w * PREC**2)
        return amp, Fraction(max(0, score), 2 * mass)

    a, x = log_loss(U)
    b, y = log_loss(W)
    # Restricting to the common box can remove negative costs.
    err = ((B - R) * x + R * y + B * (1 - prob) / 200) / prob

    assert 0 <= err <= 32
    survive = prob * Fraction(exp_bounds(err.numerator, err.denominator)[0], PREC)
    return a, b, survive


# Third balance graph: a separate complete multigraph in each full block.
ORDER = 20
COPIES = 8
SMALL = tuple((i, j) for _ in range(COPIES) for i, j in combinations(range(ORDER), 2))
SIZE = len(SMALL)
BLOCKS = B // SIZE
SIGMA = 1602
RATIOS = (Fraction(15536, 1000), Fraction(15288, 1000))
GAIN = Fraction(1551, 100)


def extra_factor():
    n, m = ORDER, COPIES
    assert n == 20 and m == 8 and SIZE == 1520 and BLOCKS == 35
    cutoff = Fraction(SIGMA * 35**2, 2 * 1000**2)
    assert 0 < cutoff < 1 and m * cutoff**2 > 1
    assert Fraction(1, 2) - Fraction((24 * 35) ** 2, 24 * 10**6) >= Fraction(46, 100)
    assert Fraction(45, 100) - Fraction(45**3, 6 * 100**3) > Fraction(42, 100)
    # Across the blocks, at most 1/12 of the edges have a first-tree mark.
    assert 12 * R <= SIZE * BLOCKS and RATIOS[0] >= RATIOS[1]
    assert RATIOS[0] ** 11 * RATIOS[1] >= GAIN**12
    # Floor a reciprocal square root at 100 decimal places.
    scale = 10**100
    pi_lo = Fraction(3141592653589, 10**12)
    pi_hi = Fraction(3141592653590, 10**12)
    z = (2 * pi_hi * SIGMA * m) ** (n - 1) * n ** (n - 2)
    mass = Fraction(isqrt(scale**2 * z.denominator // z.numerator), scale)
    center = mass * (1 - Fraction(3 * (n - 1), 2 * n * m))

    # A bad pair and all its two-edge detours, then the remaining stars.
    t = m * (n - 2) // 2
    assert 2 * t == m * (n - 2)
    assert Fraction(47, 100) >= 383 * Fraction(35, 1000) ** 2
    a = Fraction(53, 100)
    z = 4 * pi_lo * t * 383
    one = Fraction(1 + isqrt(scale**2 * z.denominator // z.numerator), scale) + a**t
    detour = Fraction(exp_bounds(47, 200)[1], PREC)
    tail = (n * (n - 1) // 2) * a**m * detour ** (m * (n - 2)) * one ** (n - 3)
    assert 0 < tail < mass / 1000
    trees = n ** (n - 2) * m ** (n - 1)
    factor = trees * GAIN ** (n - 1) * (center - tail)
    return Fraction(factor.numerator * PREC // factor.denominator, PREC)


def groups(cats):
    (v, h), out = polynomials(cats)
    goal = 6 * K - 1
    assert K == 64 and all(j % 2 == 0 for i, j in v)
    P = power({(i, j // 2): c for (i, j), c in v.items()}, K - 4, goal)
    # Worst individual digit error, in the current scale.
    err = 0
    for _ in range(K - 4):
        err = 1 + (80640 * err + 65535) // 65536
    loss = decay(cats[0])
    bounds = []
    ids = range(12 * K - WINDOW, 12 * K + WINDOW + 1)
    for (p, q), t in zip(out, [1, 2, 2, 3]):
        for _ in range(3 - t):
            p, q = convolve(p, v), convolve(q, v)
        f = convolve(p, v)
        count = finish(P, f, goal)
        pad = err * sum(f.values())
        upper = [c + pad for c in count]
        weight = convolve(q, v) + Counter(
            {k: c * (K - t) for k, c in convolve(p, h).items()}
        )
        moment = finish(P, weight, goal)
        adjust = err * sum(weight.values())
        drop = finish(P, convolve(p, loss), goal)
        for i in ids:
            assert count[i] > 0
            assert K * (moment[i] + adjust) <= SIGMA * (K - 1) * count[i]
            assert drop[i] >= 470000 * upper[i]
        pos = 1
        for i in range(t):
            pos *= K - i
        bounds.append(([x * pos for x in count], [x * pos for x in upper]))
    for (_, hi), (lo, _), ratio in zip(bounds[:2], bounds[2:], RATIOS):
        assert all(lo[i] >= ratio * hi[i] for i in ids)
    return tuple([x << 884 for x in lo] for lo, _ in bounds[:2])


def verify(U, W, m):
    a, b, keep = costs(U, W)
    bonus = extra_factor()
    trees = tree_count()
    # Independent size checks for the count breakdown in the README.
    raw = K * 103680 * 80640 ** (K - 1)
    unmarked = sum(U)
    for count, degree, lo in (
        (80640, 28, 1497041870),
        (raw, 1792, 1500730698),
        (unmarked, 1792, 1497463786),
    ):
        assert lo**degree < count * 10 ** (9 * degree) < (lo + 1) ** degree
    assert 2013 * raw < 100000 * unmarked < 2014 * raw
    assert (unmarked - sum(U[12 * K - WINDOW : 12 * K + WINDOW + 1])) * 10**9 < unmarked
    assert 3213 * unmarked < 100 * sum(W) < 3214 * unmarked
    assert 25**R < trees < 26**R
    assert 3278 * unmarked < 10000 * b < 3279 * unmarked
    assert 7 < 100 * keep < 8 and 62782 < bonus < 62783
    keep *= bonus**BLOCKS
    # Compare after dividing by m**B, rounding each base down.
    p = a * ROOT // m
    q = b * PREC // m
    assert p > 0 and q > 0 and keep > 0
    scaled = p ** (B - R) * q**R
    return (
        scaled * scaled * trees * keep.numerator**2
        >= PREC ** (2 * B) * keep.denominator**2
    )


def trees(graph, n, first):
    # The prefix gives one known tree.
    used = set(first)
    order = first + [i for i in range(len(graph)) if i not in used]
    for choice in combinations(order, n - 1):
        parent = list(range(n))

        def root(i, parent=parent):
            while i != parent[i]:
                i = parent[i]
            return i

        for i in choice:
            s, t = graph[i]
            a, b = root(s), root(t)
            if a == b:
                break
            parent[a] = b
        else:
            yield frozenset(choice)


def marks():
    index = {edge: i for i, edge in enumerate(GRAPH)}
    first = [index[v & (v - 1), v] for v in range(1, R + 1)]

    def layers(i, extra):
        if i == BLOCKS:
            yield extra
            return
        for tree in trees(SMALL, ORDER, list(range(ORDER - 1))):
            yield from layers(i + 1, extra.union(i * SIZE + j for j in tree))

    for tree in trees(GRAPH, R + 1, first):
        for extra in layers(0, frozenset()):
            yield tree, extra


def initial(cats, mark, extra):
    V, E, F, _H, A = cats
    # All degrees in the second coordinate are 12. The two displaced
    # third charges on an extra edge cancel in the positive half.
    slots = [(V, (6, 12, 0), -2)] * K
    if extra:
        slots[0] = (E[-12], (6, 12, 0), -5)
        slots[1] = (A[-12], (5, 12, 0), 1)
    else:
        slots[0] = (E[-12], (5, 12, 0), -2)
    if mark:
        slots[2] = (F[-12], (6, 12, 1), -2)
    assert sum(key[0] for cat, key, u in slots) == 6 * K - 1
    assert all(key[1] == 12 for cat, key, u in slots)
    assert sum(u if i < K // 2 else -u for i, (cat, key, u) in enumerate(slots)) == 0
    return tuple(next(mask for mask, w in cat[key] if w == u) for cat, key, u in slots)


def choices(cats, mark, extra):
    from itertools import product

    V, E, F, H, A = cats

    def items(cat):
        return [(i, j, r, mask, u) for (i, j, r), ls in cat.items() for mask, u in ls]

    ordinary_items = items(V)
    for m in MUS:
        for places in permutations(range(K), 1 + mark + extra):
            slots = [ordinary_items] * K
            slots[places[0]] = items(E[m])
            if extra:
                slots[places[-1]] = items(A[m])
            for cat, s in ((F[m], 0), (H[m], 2)) if mark else [(None, 0)]:
                if mark:
                    slots[places[1]] = items(cat)
                for row in product(*slots):
                    if mark and row[places[1]][2] == s * row[places[0]][2]:
                        continue
                    if sum(x[0] for x in row) != 6 * K - 1:
                        continue
                    k = sum(x[1] for x in row) - 12 * K
                    if abs(k) <= WINDOW:
                        u = sum(
                            x[4] if i < K // 2 else -x[4] for i, x in enumerate(row)
                        )
                        yield tuple(x[3] for x in row), k, u


def supports(cats):
    # Iterate the cartesian product lazily, without pooling the large lists.
    first = {(a, b): initial(cats, a, b) for a in (False, True) for b in (False, True)}

    def ordered(a, b):
        yield first[a, b], 0, 0
        for item in choices(cats, a, b):
            if item != (first[a, b], 0, 0):
                yield item

    for tree, extra in marks():
        stack = []
        rows = [None] * B
        i = 0
        while i >= 0:
            if i == B:
                net = [0] * (R + 1)
                nets = [[0] * ORDER for _ in range(BLOCKS)]
                for g, (_, k, u) in enumerate(rows):
                    s, t = GRAPH[g]
                    net[s] -= k
                    net[t] += k
                    if g < BLOCKS * SIZE:
                        b, j = divmod(g, SIZE)
                        s, t = SMALL[j]
                        nets[b][s] -= u
                        nets[b][t] += u
                if not any(net) and not any(map(any, nets)):
                    yield tuple(x[0] for x in rows)
                i -= 1
                continue
            if i == len(stack):
                stack.append(ordered(i in tree, i in extra))
            rows[i] = next(stack[i], None)
            if rows[i] is None:
                stack.pop()
                i -= 1
            else:
                i += 1


LOCAL = 10 * K * B
SECOND = LOCAL + B + R
RANK = SECOND + BLOCKS * (ORDER - 1)
L = 112 * K * B
QBOUND = 64
HBOUND = 1000 * B * RANK
T = 1 + HBOUND**2 * QBOUND + (3 * HBOUND + 1) * HBOUND**2 * QBOUND**2 * L


def rhs(i):
    if i < LOCAL:
        return 16 if i % 10 < 7 else 28
    if i < LOCAL + B:
        return 24 * K - 2
    if i >= SECOND:
        return 0
    v = i - LOCAL - B + 1
    return 24 * K * sum(1 if (v ^ g) < v else -1 for g in GEN)


def column(i):
    block, j = divmod(i, 28)
    g = block // K
    m = {10 * block + j // 4: 1}
    if j % 4 < 3:
        m[10 * block + 7 + j % 4] = 1
    if j in Z:
        m[LOCAL + g] = 1
    if j in Y:
        s, t = GRAPH[g]
        if s:
            m[LOCAL + B + s - 1] = -1
        m[LOCAL + B + t - 1] = 1
    if j in J and g < SIZE * BLOCKS:
        bundle, edge = divmod(g, SIZE)
        s, t = SMALL[edge]
        first = SECOND + bundle * (ORDER - 1)
        sign = 1 if block % K < K // 2 else -1
        if s:
            m[first + s - 1] = -sign
        m[first + t - 1] = sign
    return m


RHS_NORM = (
    B * K * (7 * 16**2 + 3 * 28**2)
    + B * (24 * K - 2) ** 2
    + sum(rhs(i) ** 2 for i in range(LOCAL + B, RANK))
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
    assert B == 13 * (R + 1) and all(0 <= s < t <= R for s, t in GRAPH)
    assert len(set(GRAPH)) == B
    assert L == 7 * B * K * rhs(0)
    Q = [reward([int(i == j) for i in range(28)]) for j in range(28)]
    assert all(Q[i][j] == Q[j][i] for i in range(28) for j in range(28))
    assert max(sum(map(abs, row)) for row in Q) <= QBOUND
    assert all(0 <= s < t < ORDER for s, t in SMALL)
    for g in (0, 1, ORDER, SIZE * BLOCKS, B - 1):
        assert all(
            sum(a * a for a in column(28 * K * g + i).values()) <= 9 for i in range(28)
        )
    # A unit right side needs at most one local solve and one
    # group correction before the signed tree flow (cut sums).
    group = max(1, len(Z))
    flow = 1 + len(Y) * (1 + group)
    assert RANK * (1 + group + 3 * flow) <= HBOUND
    # Two local entries, one group entry, at most two per graph.
    assert 2 + 1 + 2 + 2 <= 9
    before = 1 + group + 3 * flow
    assert (before + B * len(J) * before + 1) * RANK <= HBOUND
    # On every tangent prefix, det(-A projected) >= beta^k det(G'G).
    beta = T - HBOUND**2 * QBOUND
    assert beta > 0
    shift = Fraction(HBOUND**2 * QBOUND * L, beta)
    assert shift < 1 and (3 * HBOUND + 1) * QBOUND * shift < 1


def main():
    check_pi()
    uniform_certificate()
    cats = catalog()
    U, W = groups(cats)
    assert U[12 * K] > 0 and W[12 * K] > 0
    first = next(supports(cats))
    assert len(first) == B
    sizes = {g: sum(m.bit_count() for m in g) for g in set(first)}
    assert all(len(g) == K and all(0 < m < 1 << 28 for m in g) for g in sizes)
    assert sum(sizes[g] for g in first) == RANK
    assert N_DIM == 95420416 and RANK == 34136728
    L_num = 1497502131000
    assert L_num > 1497500000000
    chunk = 28 * K
    den = 10 ** (12 * chunk)
    m = L_num**chunk // den + 1
    # Raise this integer inequality to B for L^n < M = m^B.
    assert L_num**chunk < m * den and N_DIM == B * chunk
    assert verify(U, W, m)
    print(f'{{"interval": ["1.{L_num - 10**12:012d}", "2"]}}')


if __name__ == "__main__":
    main()

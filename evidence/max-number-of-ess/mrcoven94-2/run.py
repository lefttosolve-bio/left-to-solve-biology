"""A binary Cayley graph of transportation grids. See README for the simultaneous face proof."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import isqrt

K = 63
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
    perms = list(labels())

    def insert(cat, x, d=None):
        s = charge(d, Z) if d else 0
        z = charge(x, Z)
        for perm in perms:
            y = sum(x[perm[i]] for i in Y)
            r = sum(d[perm[i]] for i in Y) if d else 0
            if cat is not V and s == 0 and r <= 0:
                continue
            assert y % 2 == 0 and abs(r) <= 2 and 0 <= y <= 48 and 0 <= z <= 48
            mask = sum(1 << i for i, j in enumerate(perm) if x[j])
            cat[z // 4, y // 2, r].append(mask)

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
                insert((F, E, H)[s][m], x, d)

    def check(cats):
        seen = set()
        for cat in cats:
            for (i, j, r), masks in cat.items():
                for mask in masks:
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
    return V, E, F, H


def polys(cats):
    V, E, F, H = cats
    v, e, w = Counter(), Counter(), Counter()
    for (i, j, r), ls in V.items():
        assert j % 2 == 0 and r == 0
        v[i, j // 2] += len(ls)
    for m in MUS:
        for (i, j, r), ls in E[m].items():
            e[i, j] += len(ls)
            for cat, s in ((F[m], 0), (H[m], 2)):
                for (a, b, t), hs in cat.items():
                    if t != s * r:
                        w[i + a, j + b] += len(ls) * len(hs)
    return v, e, w


def power(v, k, goal):
    # One row per z degree. Each 96-bit limb is one y coefficient.
    assert sum(v.values()) == 80640
    assert min(min(a, b) for a, b in v) >= 0
    assert max(max(a, b) for a, b in v) <= 12
    # The total mass bound before each division prevents carries.
    assert k == 61
    rows = {0: 1 << 60}
    scale = -60
    mask = ((1 << 80) - 1) * (((1 << (96 * (12 * k + 1))) - 1) // ((1 << 96) - 1))
    for step in range(1, k + 1):
        low = max(0, goal - 12 * (k - step + 2))
        high = min(12 * step, goal)
        assert 80640**step < 1 << (96 + scale)
        new = {}
        for i in range(low, high + 1):
            cache = [0] * 13
            for (h, j), c in v.items():
                if i - h in rows:
                    cache[j] += rows[i - h] * c
            a = sum(c << (96 * j) for j, c in enumerate(cache))
            new[i] = (a >> 16) & mask
        rows = new
        scale += 16
    assert scale >= 0
    return {
        i: [((a >> (96 * j)) & ((1 << 80) - 1)) << scale for j in range(12 * k + 1)]
        for i, a in rows.items()
    }


def finish(P, f, goal, positions):
    result = [0] * (24 * K + 1)
    for (i, j), c in f.items():
        if goal - i in P:
            for a, x in enumerate(P[goal - i]):
                result[2 * a + j] += c * x
    return [positions * x for x in result]


def groups(cats):
    v, e, w = cats
    ve = Counter()
    for (i, j), c in v.items():
        for (a, b), f in e.items():
            ve[i + a, 2 * j + b] += c * f
    goal = 6 * K - 1
    P = power(v, K - 2, goal)
    U = finish(P, ve, goal, K)
    W = finish(P, w, goal, K * (K - 1))

    return U, W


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
VARS = 1505
PREC = 10**25
ROOT = isqrt(2 * VARS * 3141592653589 * PREC**2 // 10**12)
WINDOW = 240


def check_pi():
    def partial(d, n):
        return sum(
            Fraction((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(n)
        )

    assert Fraction(3141592653589, 10**12) < 16 * partial(5, 12) - 4 * partial(239, 5)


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


def verify(U, W, m):
    a, b, keep = costs(U, W)
    trees = tree_count()
    # Compare after dividing by m**B, rounding each base down.
    p = a * ROOT // m
    q = b * PREC // m
    assert p > 0 and q > 0 and keep > 0
    scaled = p ** (B - R) * q**R
    return (
        scaled * scaled * trees * keep.numerator**2
        >= PREC ** (2 * B) * keep.denominator**2
    )


def reachable(V):
    """Bit j in row i records that k ordinary grids can realize (i,j)."""
    levels = [[1]]
    for k in range(1, K):
        nxt = [0] * (12 * k + 1)
        for a, b, _ in V:
            for i, bits in enumerate(levels[-1]):
                nxt[i + a] |= bits << b
        levels.append(nxt)
    return levels


def group_list(cats, state, flow, levels):
    """Lazy group order. Each yielded item is a tuple of K local masks."""
    V, E, F, H = cats
    regular = sorted(V, key=lambda a: abs(a[0] - 6) + abs(a[1] - 12))

    def fill(k, i, j):
        if not (0 <= i <= 12 * k and 0 <= j <= 24 * k and (levels[k][i] >> j) & 1):
            return
        if k == 0:
            yield ()
            return
        for key in regular:
            a, b, _ = key
            for tail in fill(k - 1, i - a, j - b):
                for mask in V[key]:
                    yield (mask,) + tail

    def exceptions():
        for m in MUS:
            for (i, j, r), els in E[m].items():
                if not state:
                    yield i, j, els, [None]
                else:
                    for cat, s in ((F[m], 0), (H[m], 2)):
                        for (a, b, t), hs in cat.items():
                            if t != s * r:
                                yield i + a, j + b, els, hs

    for i, j, els, hs in exceptions():
        for rest in fill(K - 1 - state, 6 * K - 1 - i, 12 * K + flow - j):
            for e in els:
                for h in hs:
                    for x in range(K):
                        for y in range(K) if state else [-1]:
                            if x == y:
                                continue
                            it = iter(rest)
                            yield tuple(
                                e if p == x else h if p == y else next(it)
                                for p in range(K)
                            )


def tree_masks():
    # Enumerate spanning trees with the binary parent tree first.
    index = {edge: i for i, edge in enumerate(GRAPH)}
    first = [index[v & (v - 1), v] for v in range(1, R + 1)]
    marked = set(first)
    order = first + [i for i in range(B) if i not in marked]
    for choice in combinations(order, R):
        parent = list(range(R + 1))

        def root(i, parent=parent):
            while i != parent[i]:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        for i in choice:
            s, t = GRAPH[i]
            a, b = root(s), root(t)
            if a == b:
                break
            parent[a] = b
        else:
            yield set(choice)


def supports(cats):
    """Lazy list. Each entry gives one K-tuple of 28-bit masks per edge."""
    from itertools import product

    levels = reachable(cats[0])
    options = sorted(range(-WINDOW, WINDOW + 1), key=abs)
    cache = {}

    def groups_for(state, k):
        key = state, k
        if key not in cache:
            cache[key] = next(group_list(cats, state, k, levels), None)
        if cache[key] is not None:
            yield cache[key]
            it = group_list(cats, state, k, levels)
            next(it)
            yield from it

    for tree in tree_masks():
        for flow in product(options, repeat=B):
            net = [0] * (R + 1)
            for (s, t), k in zip(GRAPH, flow):
                net[s] -= k
                net[t] += k
            if any(net):
                continue
            items = [None] * B
            stack = []
            i = 0
            while i >= 0:
                if i == B:
                    yield tuple(items)
                    i -= 1
                    continue
                if i == len(stack):
                    stack.append(groups_for(int(i in tree), flow[i]))
                group = next(stack[i], None)
                if group is None:
                    stack.pop()
                    i -= 1
                else:
                    items[i] = group
                    i += 1


LOCAL = 10 * K * B
RANK = LOCAL + B + R
L = 112 * K * B
QBOUND = 64
HBOUND = 200 * RANK
T = 1 + HBOUND**2 * QBOUND + (3 * HBOUND + 1) * HBOUND**2 * QBOUND**2 * L


def rhs(i):
    if i < LOCAL:
        return 16 if i % 10 < 7 else 28
    if i < LOCAL + B:
        return 24 * K - 2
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
    if not __debug__:
        raise RuntimeError("Run without -O to enable exact checks")
    assert B == 13 * (R + 1) and all(0 <= s < t <= R for s, t in GRAPH)
    assert len(set(GRAPH)) == B
    assert L == 7 * B * K * rhs(0)
    Q = [reward([int(i == j) for i in range(28)]) for j in range(28)]
    assert all(Q[i][j] == Q[j][i] for i in range(28) for j in range(28))
    assert max(sum(map(abs, row)) for row in Q) <= QBOUND
    for g in (0, 1):
        assert (GRAPH[g][0] == 0) == (g == 0)
        assert all(
            sum(a * a for a in column(28 * K * g + i).values()) <= 9 for i in range(28)
        )
    # A unit right side needs at most one local solve and one
    # group correction before the signed tree flow (cut sums).
    group = max(1, len(Z))
    flow = 1 + len(Y) * (1 + group)
    assert RANK * (1 + group + 3 * flow) <= HBOUND
    # On every tangent prefix, det(-A projected) >= beta^k det(G'G).
    beta = T - HBOUND**2 * QBOUND
    assert beta > 0
    shift = Fraction(HBOUND**2 * QBOUND * L, beta)
    assert shift < 1 and (3 * HBOUND + 1) * QBOUND * shift < 1


def main():
    check_pi()
    uniform_certificate()
    cats = catalog()
    U, W = groups(polys(cats))
    assert U[12 * K] > 0 and W[12 * K] > 0
    first = next(supports(cats))
    assert len(first) == B
    sizes = {g: sum(m.bit_count() for m in g) for g in set(first)}
    assert all(len(g) == K and all(0 < m < 1 << 28 for m in g) for g in sizes)
    assert sum(sizes[g] for g in first) == RANK
    L_num = 1497496068241
    assert L_num > 1497483751979
    chunk = 28 * K
    den = 10 ** (12 * chunk)
    m = L_num**chunk // den + 1
    # Raise this integer inequality to B for L^n < M = m^B.
    assert L_num**chunk < m * den and N_DIM == B * chunk
    assert verify(U, W, m)
    print(f'{{"interval": ["1.{L_num - 10**12:012d}", "2"]}}')


if __name__ == "__main__":
    main()

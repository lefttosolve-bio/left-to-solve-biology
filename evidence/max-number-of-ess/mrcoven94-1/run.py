"""A fan of transportation grids. See README for the simultaneous face proof."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations

K = 63
MUS = (-24, -8, 8, 24)
Z = (0, 1, 4, 5, 8, 9)
Y = (0, 1, 12, 13, 16, 17)


def charge(x, cells):
    return sum(x[i] for i in cells)


def reward(x):
    out = []
    for j in range(7):
        a, b, c, d = x[4 * j : 4 * j + 4]
        w = 22 if j < 3 else 24
        s = 7 * (a + b - c - d)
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
        assert all(g > 24 * abs(s) for g, s in zip(a, S))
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
        print(m, check([E[m]]), check([F[m]]), check([H[m]]))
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
    # Pack Y^2 in radix 2^bits. Factor out the common divisor first.
    from math import gcd

    fac = gcd(*v.values())
    bits = ((sum(v.values()) // fac) ** k).bit_length()
    print("packing", fac, bits, len(v))
    rows = {0: 1}
    for step in range(1, k + 1):
        low = max(0, goal - 12 * (k - step + 2))
        high = min(12 * step, goal)
        new = {}
        for i in range(low, high + 1):
            cache = {}
            a = 0
            for (h, j), c in v.items():
                if i - h in rows:
                    cache[j] = cache.get(j, 0) + rows[i - h] * (c // fac)
            for j, c in cache.items():
                a += c << (bits * j)
            new[i] = a
        rows = new
        if step % 10 == 0:
            print("step", step)
    mask = (1 << bits) - 1
    scale = fac**k
    return {
        i: [((a >> (bits * j)) & mask) * scale for j in range(12 * k + 1)]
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
    v, e, w = polys(cats)
    ve = Counter()
    for (i, j), c in v.items():
        for (a, b), f in e.items():
            ve[i + a, 2 * j + b] += c * f
    goal = 6 * K - 1
    P = power(v, K - 2, goal)
    U = finish(P, ve, goal, K)
    W = finish(P, w, goal, K * (K - 1))
    print("group bits", sum(U).bit_length(), sum(W).bit_length())
    return U, W


R = 12
A = 7
C = 14
B = (R - 2) * A + 2 * C + (R - 1) * C
N_DIM = 28 * K * B
WINDOW = 480
UNIT = 1 << 998


def conv(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def point(a, b):
    return [x * y for x, y in zip(a, b)]


def trim(a):
    mid = len(a) // 2
    return a[mid - WINDOW : mid + WINDOW + 1]


# A node stores prefix lengths for forests (0) and trees (1).
# A single scale multiplies every stored integer in both arrays.
class Node:
    def __init__(self, f, t, scale, op, left=None, right=None):
        bits = max(0, max(max(f), max(t)).bit_length() - 38)
        self.tab = ([x >> bits for x in f], [x >> bits for x in t])
        self.scale = scale << bits
        self.op, self.left, self.right = op, left, right

    def count(self, state, flow):
        row = self.tab[state]
        mid = len(row) // 2
        if abs(flow) > mid:
            return 0
        return row[mid + flow] * self.scale

    def split(self, state, flow, rank):
        """Decode the index to (state, flow, index) at each labeled group."""
        assert 0 <= rank < self.count(state, flow)
        if self.op == "edge":
            yield state, flow, rank
            return
        if self.op == "series":
            pairs = [(1, 1)] if state else [(0, 1), (1, 0)]
            values = [flow]
        else:
            pairs = [(1, 0), (0, 1)] if state else [(0, 0)]
            values = range(-WINDOW, WINDOW + 1)
        for a, b in pairs:
            for i in values:
                j = flow if self.op == "series" else flow - i
                n = self.left.count(a, i)
                m = self.right.count(b, j)
                if rank < n * m:
                    yield from self.left.split(a, i, rank // m)
                    yield from self.right.split(b, j, rank % m)
                    return
                rank -= n * m
        raise AssertionError("index exceeds sum of products")


def series(x, y):
    f, t = x.tab
    g, s = y.tab
    return Node(
        add(point(f, s), point(t, g)), point(t, s), x.scale * y.scale, "series", x, y
    )


def parallel(x, y):
    f, t = x.tab
    g, s = y.tab
    return Node(
        trim(conv(f, g)),
        trim(add(conv(f, s), conv(t, g))),
        x.scale * y.scale,
        "parallel",
        x,
        y,
    )


def fan(U, W):
    u, w = [[x // UNIT for x in f[12 * K - 155 : 12 * K + 156]] for f in (U, W)]
    # Pad the first edge to the same window as every internal node.
    pad = [0] * (WINDOW - 155)
    first = Node(pad + u + pad, pad + w + pad, UNIT, "edge")
    edge = Node(u, w, UNIT, "edge")
    bundle = first
    for i in range(2, C + 1):
        bundle = parallel(bundle, edge)
        if i == A:
            spoke = bundle
    net = bundle
    for i in range(2, R + 1):
        net = parallel(series(net, bundle), spoke if i < R else bundle)
    return net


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


def supports(net, cats):
    """Explicit expansion if desired. Only the compressed list is needed."""
    levels = reachable(cats[0])
    for rank in range(net.count(1, 0)):
        masks = []
        for state, flow, index in net.split(1, 0, rank):
            for i, group in enumerate(group_list(cats, state, flow, levels)):
                if i == index:
                    masks.extend(group)
                    break
            else:
                raise AssertionError("missing group choice")
        yield tuple(
            28 * k + i
            for k, mask in enumerate(masks)
            for i in range(28)
            if (mask >> i) & 1
        )


# All groups are ordered edges of the following directed multigraph.
def edges():
    for i in range(1, R + 1):
        if i > 1:
            yield from [(i - 1, i)] * C
        yield from [(0, i)] * (C if i in (1, R) else A)


GRAPH = tuple(edges())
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
    return 24 * K * sum((t == v) - (s == v) for s, t in GRAPH)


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


def game(i, j):
    """Entry of the single integer partnership game, zero based."""
    assert 0 <= i < N_DIM and 0 <= j < N_DIM
    q = 0
    if i // 28 == j // 28:
        q = reward([int(a == j % 28) for a in range(28)])[i % 28]
    u, v = column(i), column(j)
    return L * L * q - T * sum(
        (L * u.get(a, 0) - rhs(a)) * (L * v.get(a, 0) - rhs(a)) for a in range(RANK)
    )


def uniform_certificate():
    if not __debug__:
        raise RuntimeError("Run without -O to enable exact checks")
    assert len(GRAPH) == B and all(0 <= s < t <= R for s, t in GRAPH)
    assert {t for s, t in GRAPH if s == 0} == set(range(1, R + 1))
    assert L == sum(rhs(i) for i in range(LOCAL) if i % 10 < 7)
    Q = [reward([int(i == j) for i in range(28)]) for j in range(28)]
    assert all(Q[i][j] == Q[j][i] for i in range(28) for j in range(28))
    assert max(sum(map(abs, row)) for row in Q) <= QBOUND
    for s, t in set(GRAPH):
        g = GRAPH.index((s, t))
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
    uniform_certificate()
    cats = catalog()
    net = fan(*groups(cats))
    N = net.count(1, 0)
    plan = list(net.split(1, 0, 0))
    assert len(plan) == B and sum(x for x, y, j in plan) == R
    assert all(j == 0 for x, y, j in plan)
    for v in range(1, R + 1):
        assert (
            sum(y * ((t == v) - (s == v)) for (s, t), (x, y, j) in zip(GRAPH, plan))
            == 0
        )
    first = next(supports(net, cats))
    assert (
        len(first) == len(set(first)) == RANK and min(first) >= 0 and max(first) < N_DIM
    )
    assert N > 0
    print("n", N_DIM, "rank", RANK)
    k = (N & -N).bit_length() - 1
    print("N =", N >> k, "* 2^", k)
    assert 1497483751979**N_DIM < N * 10 ** (12 * N_DIM)
    print('{"interval": ["1.497483751979", "2"]}')


if __name__ == "__main__":
    main()

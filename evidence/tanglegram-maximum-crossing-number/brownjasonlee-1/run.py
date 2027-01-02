# Tanglegrams at 224 leaves. Python 3.12, NumPy, exact integers and fractions.
# Provenance, supporting arguments and limits of the assertions are in README.md.
import json
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd
from struct import Struct
import numpy as np

if not __debug__:
    raise RuntimeError("Verification requires enabled assertions")


ROWS = (
    "012..34.56...789..ab.cd....",
    [
        "3a.0c.67...1b.48..2d.59....",
        "5b.0d.37...1a.49..2c.68....",
        "4c.0a.58...1d.67..2b.39....",
        "6d.0b.49...1c.58..2a.37....",
        "4a.1d.57...0c.38..2b.69....",
        "6b.2c.47...0d.39..1a.58....",
        "3d.1a.68...0b.57..2c.49....",
        "5c.1b.38...0a.69..2d.47....",
        "4a.1c.69...0b.38..2d.57....",
        "5b.1c.49...0a.68..2d.37....",
        "3d.1b.69...0c.48..2a.57....",
        "6d.2a.48...0c.59..1b.37....",
        "4b.2d.58...09.3a..17.6c....",
        "6b.28.3c...09.5a..17.4d....",
        "3d.29.5a...08.4c..17.6b....",
        "5c.29.3a...08.6d..17.4b....",
    ],
)
COLS = (
    "01.23..45.67...89.ab..cd.ef....",
    [
        "08.4c..2e.6a...19.7d..3f.5b....",
        "0b.4c..3f.78...1a.6d..2e.59....",
        "08.5e..3d.6b...19.7f..2c.4a....",
        "0b.4f..2d.69...1a.7e..3c.58....",
        "09.4d..3e.7a...18.6c..2f.5b....",
        "0b.5c..2e.79...1a.6d..3f.48....",
        "09.5f..3c.6a...18.7e..2d.4b....",
        "1a.4e..2c.68...0b.7f..3d.59....",
        "18.4c..3f.7b...09.6d..2e.5a....",
        "1b.5d..3e.68...0a.7c..2f.49....",
        "19.4f..2d.6b...08.7e..3c.5a....",
        "1a.4e..3d.79...0b.6f..2c.58....",
        "19.5c..2e.7b...0a.6d..3f.48....",
        "19.6f..3c.5a...0b.4e..2d.78....",
    ],
)


PAIRED = (
    "01.23.45...67.89..ab.cd....",
    [
        "c64..a2.80...d5.71..b93....",
        "c0.8.a5.63...d1.74..b2.9...",
        "c73..a1.84...d62..b5.90....",
        "c1.8.a2.75...d4.63..b90....",
        "c3.61..a94...d70..b2.85....",
        "c2.95..a61...d0.84..b3.7...",
        "c4.7.a0.92...d3.65..b81....",
        "c3.90..a5.7..d4.8.b2.61....",
        "c60..b4.82...d1.73..a95....",
        "c3.85..b0.6..d71..a4.92....",
        "c3.8.b1.74...d5.90..a2.6...",
        "c5.8.b1.72...d4.90..a63....",
        "c3.9.b1.64...d5.7.a2.80....",
        "c1.62..b5.9..d4.83..a70....",
        "c2.9.b0.74...d1.65..a3.8...",
        "c75..b3.90...d2.81..a64....",
    ],
)


# 1. Exact minimization for the explicit witness.


def parse(code, n):
    stack = []
    for c in code:
        if c == ".":
            t = stack.pop()
            stack.append((stack.pop(), t))
        else:
            stack.append(int(c, 16))
    (t,) = stack
    assert sorted(flat(t)) == list(range(n))
    return t


def flat(t):
    return [t] if isinstance(t, int) else flat(t[0]) + flat(t[1])


def substitute(t, labels):
    return labels[t] if isinstance(t, int) else tuple(substitute(c, labels) for c in t)


def newick(t):
    return (
        str(t) if isinstance(t, int) else "(" + newick(t[0]) + "," + newick(t[1]) + ")"
    )


def layouts(t):
    if isinstance(t, int):
        yield [t]
    else:
        for a, b in product(layouts(t[0]), layouts(t[1])):
            yield a + b
            yield b + a


def cuts(t):
    if not isinstance(t, int):
        a, b = t
        yield flat(a), flat(b)
        yield from cuts(a)
        yield from cuts(b)


def axis(top, grafts):
    """Minimize split costs over all top orders and recover attaining graft orders."""
    n = len(flat(top))
    # Repeated splits have the same cost, regardless of the rest of the graft.
    groups = [cuts(g) for g in grafts]
    indices = {}
    for pairs in groups:
        for a, b in pairs:
            q = tuple(i * n + j for i in a for j in b)
            indices[q] = indices.get(q, 0) + 1
    splits = list(indices.items())
    optimum = 10**10
    count = 0
    for order in layouts(top):
        count += 1
        k = [0] * n
        for j, i in enumerate(order):
            k[i] = j
        bits = [x > y for x in k for y in k]
        total = 0
        for q, mul in splits:
            cost = sum(map(bits.__getitem__, q))
            total += mul * min(cost, len(q) - cost)
        if total < optimum:
            optimum, best = total, order
    assert count == 2 ** (n - 1)

    def orient(t):
        if isinstance(t, int):
            return [t]
        a, b = map(orient, t)
        return (
            a + b
            if sum(pos[i] > pos[j] for i in a for j in b) * 2 <= len(a) * len(b)
            else b + a
        )

    pos = [best.index(i) for i in range(n)]
    sign = len(grafts) * comb(n, 2) - 2 * optimum
    print("top size, layouts, minimum, max signed score:", n, count, optimum, sign)
    return optimum, best, [orient(t) for t in grafts], sign


def grid():
    p, q = 14, 16
    R, C = parse(ROWS[0], p), parse(COLS[0], q)
    rows = [parse(g, q) for g in COLS[1]]
    cols = [parse(g, p) for g in ROWS[1]]
    assert len(rows) == p and len(cols) == q
    L = substitute(
        R, [substitute(t, [i * q + j for j in range(q)]) for i, t in enumerate(rows)]
    )
    H = substitute(
        C, [substitute(t, [i * q + j for i in range(p)]) for j, t in enumerate(cols)]
    )
    d, r, v, m = axis(R, cols)
    e, c, u, s = axis(C, rows)
    score = d + e + comb(p, 2) * comb(q, 2)
    assert 2 * score == comb(p * q, 2) - m - s
    left = [i * q + j for i in r for j in u[i]]
    right = [i * q + j for j in c for i in v[j]]
    for tree, layout in ((L, left), (H, right)):
        assert sorted(flat(tree)) == sorted(layout) == list(range(p * q))
        print(newick(tree) + ";")
        print("attaining order", *layout)
        rank = {x: i for i, x in enumerate(layout)}
        for a, b in cuts(tree):
            assert max(map(rank.get, a)) < min(map(rank.get, b)) or max(
                map(rank.get, b)
            ) < min(map(rank.get, a))
    print("matching by identical labels")
    assert score == sum(
        rank[x] > rank[y] for i, x in enumerate(left) for y in left[i + 1 :]
    )
    return score


# 2. Bounds for the 16-label axis.
def pc(x):
    return bin(x).count("1")


def walsh():
    for n, d, wanted in [(8, 2, 80), (4, 2, 8), (4, 4, -8)]:
        nu = sum(
            abs(n - 2 * pc(a)) * (-1) ** pc(a & ((1 << d) - 1)) for a in range(1 << n)
        )
        assert nu == wanted
    assert sum(abs(8 - 2 * pc(a)) for a in range(256)) == 560


def board14(g):
    """First g rows in the larger parity class. Row masks mark negatives."""
    count = [0] * 9
    masks = {
        w: [sum(1 << j for j in z) for z in combinations(range(14), w)] for w in (7, 8)
    }

    def extend(rows, cells):
        depth = len(rows)
        missing = 8 - depth
        means = [
            sum(comb(missing, j) * abs(8 - 2 * (i + j)) for j in range(missing + 1))
            for i in range(depth + 1)
        ]
        for x in range(1, 1 << depth, 2):
            if sum(pc(m) * means[pc(x ^ v)] for v, m in cells) > 32 << missing:
                return
        count[depth] += 1
        if depth == 8:
            raise ValueError(("surviving board", rows))
        distances = [8 if depth < g or j >= g else 7 for j in range(depth)]
        minimum = rows[-1] if depth != g else 0
        for new in masks[distances[0]]:
            if new <= minimum:
                continue
            if any(pc(new ^ rows[j]) != distances[j] for j in range(1, depth)):
                continue
            refined = []
            for prefix, cell in cells:
                ones, zeros = cell & new, cell & ~new
                if ones and zeros and ones.bit_length() > (zeros & -zeros).bit_length():
                    break
                if ones:
                    refined.append((prefix + (1 << depth), ones))
                if zeros:
                    refined.append((prefix, zeros))
            else:
                extend(rows + (new,), refined)

    extend((0,), [(0, (1 << 14) - 1)])
    print("board14", g, count[1:])


memo = lru_cache(None)


@memo
def mean(weights):
    masses = Counter({0: 1})
    for w in weights:
        out = Counter()
        for s, n in masses.items():
            out[s + w] += n
            out[s - w] += n
        masses = out
    return Fraction(sum(abs(s) * n for s, n in masses.items()), 1 << len(weights))


def universal():
    F = [0, 0]
    for n in range(2, 17):
        options = [
            F[a] + F[n - a] + mean((1,) * (n - gcd(a, n - a)))
            for a in range(1, n // 2 + 1)
        ]
        F.append(min(options))
        if n in (4, 8, 16):
            assert min(options[:-1]) >= F[n] + Fraction(1, 2)
            z = (1,) * (n // 2)
            assert mean(z + (2,)) >= mean(z) + Fraction(1, 2)
    assert F[8] == Fraction(15, 2) and F[16] == Fraction(275, 16)
    print("universal", F[4], F[8], F[16])


# A shape is a tuple. () is empty, (1,) is a leaf, (2,) is an original
# cherry, and unmarked binary nodes are pairs of nonempty shapes.
E, L, C = (), (1,), (2,)


def join(a, b, mark):
    if not a or not b:
        return a or b
    return C if mark else tuple(sorted((a, b), key=repr))


@memo
def splits(T):
    if T == L:
        return {(L, E, 1, 0, (), 0), (E, L, 0, 1, (), 0)}
    X, Y = (L, L) if T == C else T
    records = set()
    for (a, b, i, j, w, h), (c, d, k, l, v, g) in product(splits(X), splits(Y)):
        z = abs(i * l - j * k)
        mark = T == C
        upper = tuple(sorted(w + v + ((z,) if z and not mark else ())))
        records.add(
            (
                join(a, c, mark),
                join(b, d, mark),
                i + k,
                j + l,
                upper,
                h + g + int(mark and z),
            )
        )
    return records


def options(T):
    for a, b, i, j, w, h in splits(T):
        if i * j == 0:
            continue
        U, V = bound(a)
        P, Q = bound(b)
        yield h, U + P + mean(w + (1,) * h), V + Q + mean(w + (1,) * (h % 2))


@memo
def bound(T):
    if T == L:
        return 0, 0
    records = list(options(T))
    return min(u for h, u, v in records), min(v for h, u, v in records)


def exceptional():
    T = C
    for _ in range(3):
        T = T, T
    records = [(u, v) for h, u, v in options(T) if h != 8]
    U, V = map(min, zip(*records))
    print("ordered nontransversal records", len(records), "U", U, "V", V)
    assert U == Fraction(305, 16) and V == 18


def axis16proof():
    universal()
    walsh()
    exceptional()
    for g in range(4, 9):
        board14(g)
    assert 12 * Fraction(275, 16) + 2 * Fraction(305, 16) > 244
    assert 32 + 13 * 15 + 18 > 244
    assert 34 + 212 == 246
    print("B(16,14) lower bound 246")


# 3. Seven-cherry case. PAIRED is an auxiliary example.
@memo
def paired(n):
    if n == 1:
        return {C}
    return {
        join(a, b, False) for k in range(1, n) for a in paired(k) for b in paired(n - k)
    }


def seven_weighted():
    """Test the distribution from #1275 directly by subset minimization."""
    top = ((0, (1, 2)), ((3, 4), (5, 6)))
    field7 = []
    for order in layouts(top):
        if 0 not in order[:3]:
            continue
        rank = list(map(order.index, range(7)))
        field7.append((rank, 5 if order[0] == 0 else 4))
    assert sum(w for r, w in field7) == 144
    val = {}
    for s in range(1, 128):
        if s.bit_count() == 1:
            val[s] = 0
            continue
        best = 10**6
        a = (s - 1) & s
        while a:
            b = s ^ a
            pairs = [
                (i, j) for i in range(7) for j in range(7) if a >> i & 1 and b >> j & 1
            ]
            penalty = sum(
                w * abs(sum(1 if r[i] < r[j] else -1 for i, j in pairs))
                for r, w in field7
            )
            best = min(best, val[a] + val[b] + penalty)
            a = (a - 1) & s
        val[s] = best
    assert val[127] == 1056


def paired_bound():
    """Under a cap of 270 the seven-cherry top has just one possible shape."""
    pair = join(C, C, False)
    t = join(join(C, pair, False), join(pair, pair, False), False)
    opts = paired(7)
    assert len(opts) == 11 and {x for x in opts if bound(x)[0] * 16 <= 270} == {t}
    base = bound(t)[0]
    ordinary = bound(
        join(
            join(L, join(L, L, False), False),
            join(join(L, L, False), join(L, L, False), False),
            False,
        )
    )[0]
    uv = [(u, v) for h, u, v in options(t) if h != 7]
    U, V = map(min, zip(*uv))
    assert (base, ordinary, U, V) == (
        Fraction(267, 16),
        Fraction(29, 4),
        Fraction(297, 16),
        Fraction(37, 2),
    )
    assert base * 14 + 2 * U > 270
    fields = [abs(7 - 2 * x.bit_count()) for x in range(128)]
    assert sum(fields) == 280
    assert sum(w * (-1) ** ((i & 3).bit_count()) for i, w in enumerate(fields)) == 40
    assert 15 * 280 + 40 > 33 * 128
    assert 35 + 30 * ordinary + V > 270
    seven_weighted()
    assert 32 * 1056 > 234 * 144 and 36 + 236 == 272
    print("B(14,16) for seven-cherry tops: 272")


# 4. Candidate shapes and the weighted recurrence.

P = 8192  # 2^13, sufficient for every mean


@cache
def field(c):
    # Distribution of a sum of independent weighted signs.
    h = {0: 1}
    for a in c:
        g = {}
        for x, n in h.items():
            for y in (x + a, x - a):
                g[y] = g.get(y, 0) + n
        h = g
    return h


@cache
def avg(c, d=0):
    assert len(c) <= 13
    return (P >> len(c)) * sum(abs(x + d) * n for x, n in field(c).items())


# Tree is None (empty), () (leaf), or (mark, left, right).
# At an unmarked fork the orientation sign is independent and uniform.
leaf = ()


def cost_join(a, b, mark=-1):
    if a is None or b is None:
        return b if a is None else a
    if mark < 0 and b < a:
        a, b = b, a
    return mark, a, b


@cache
def size(t):
    return int(t is not None) if not t else size(t[1]) + size(t[2])


@cache
def shapes(n):
    if n == 1:
        return {leaf}
    return {
        cost_join(a, b)
        for i in range(1, n // 2 + 1)
        for a in shapes(i)
        for b in shapes(n - i)
    }


zero = (0,) * 6


@cache
def color(t):
    # Each record gives both induced tops, the unmarked coefficients
    # in absolute value and the six marked coefficients with signs.
    if not t:
        return {(leaf, None, (), zero), (None, leaf, (), zero)}
    m, l, r = t
    out = set()
    for a, b, u, v in color(l):
        for c, d, w, x in color(r):
            det = size(a) * size(d) - size(b) * size(c)
            h = u + w + ((abs(det),) if det and m < 0 else ())
            g = tuple(v[j] + x[j] + (det if j == m else 0) for j in range(6))
            out.add((cost_join(a, c, m), cost_join(b, d, m), tuple(sorted(h)), g))
    return out


@cache
def uniform(t):
    if not t:
        return 0
    return min(
        uniform(a) + uniform(b) + avg(h)
        for a, b, h, g in color(t)
        if a is not None and b is not None
    )


@cache
def pieces(t):
    # How the restriction of one color can split at an arbitrary top node.
    if t is None:
        return {(None, None)}
    out = {(t, None), (None, t)}
    if t:
        out |= {(t[1], t[2]), (t[2], t[1])}
    return out


@cache
def interleave(red, blue):
    # Construct the top by superimposing the two specified restricted shapes.
    if red is None or blue is None:
        return {(cost_join(red, blue), ())}
    out = set()
    for a, c in pieces(red):
        for b, d in pieces(blue):
            if a is b is None or c is d is None:
                continue
            k = abs(size(a) * size(d) - size(b) * size(c))
            if k * P > LIMIT:
                continue
            for l, u in interleave(a, b):
                for r, v in interleave(c, d):
                    h = tuple(sorted(u + v + ((k,) if k else ())))
                    if avg(h) <= LIMIT:
                        out.add((cost_join(l, r), h))
    return out


BOUND = 264 * P // 16
LIMIT = BOUND - 13 * P


def force():
    F = [0, 0]
    for n in range(2, 15):
        val = min(
            F[a] + F[n - a] + avg((1,) * (n - gcd(n, a))) for a in range(1, n // 2 + 1)
        )
        if n <= 8:
            val = min(map(uniform, shapes(n)))
        F.append(val)
    print("8192 * F(1..14)", F[1:])
    parts = [
        a
        for a in range(1, 8)
        if F[a] + F[14 - a] + avg((1,) * (14 - gcd(a, 14))) <= BOUND
    ]
    print(
        "8192 * split bounds",
        [F[a] + F[14 - a] + avg((1,) * (14 - gcd(a, 14))) for a in range(1, 8)],
    )
    assert parts == [2, 4, 6]
    assert min(F[a] + F[14 - a] for a in parts) == 13 * P
    print("split, shape pairs, interleavings, survivors with cost times 8192")
    results = set()
    for a in parts:
        root_lb = avg((1,) * (14 - gcd(a, 14)))
        pairs = [
            (r, b)
            for r in shapes(a)
            for b in shapes(14 - a)
            if uniform(r) + uniform(b) + root_lb <= BOUND
        ]
        all_costs = {
            (t, uniform(r) + uniform(b) + avg(h))
            for r, b in pairs
            for t, h in interleave(r, b)
        }
        keep = {(t, cost) for t, cost in all_costs if cost <= BOUND}
        print(
            (a, 14 - a),
            len(pairs),
            len(all_costs),
            sorted((name(t), c) for t, c in keep),
        )
        results.update(keep)
    t4010 = cost_join(half(-1), half(-1))
    c = cost_join(leaf, leaf)
    h = cost_join(cost_join(leaf, c), cost_join(c, c))
    t4012 = cost_join(h, h)
    assert results == {(t4010, 134304), (t4012, 132480), (t4012, 134144)}
    assert uniform(t4010) == 134304 and uniform(t4012) == 132480
    print("T4010", name(t4010))
    print("T4012", name(t4012))


def name(t):
    return "(" + name(t[1]) + name(t[2]) + ")" if t else "x"


def half(i):
    # 3 + 4 leaves. Mark the three nested splits above the right cherry.
    c = cost_join(leaf, leaf)
    a, b, d = (-1,) * 3 if i < 0 else (i, i + 1, i + 2)
    return cost_join(cost_join(leaf, c), cost_join(leaf, cost_join(leaf, c, a), b), d)


# Nonzero weights at the masks below. Mark 5 always has positive sign.
SKEW = {
    0: 5,
    3: 3,
    4: 2,
    5: 2,
    6: 2,
    9: 1,
    12: 2,
    13: 5,
    14: 5,
    15: 2,
    18: 1,
    19: 1,
    24: 3,
    26: 1,
    27: 5,
}


@cache
def cost(h, g):
    return sum(
        w * avg(h, abs(sum(-x if k >> i & 1 else x for i, x in enumerate(g))))
        for k, w in SKEW.items()
    )


@cache
def weighted(t):
    if not t:
        return 0
    return min(
        weighted(a) + weighted(b) + cost(h, g)
        for a, b, h, g in color(t)
        if a is not None and b is not None and a <= b
    )


def exclude4010():
    T = cost_join(half(0), half(3))
    assert sum(SKEW.values()) == 40
    m = weighted(T)
    mean = Fraction(m, P * sum(SKEW.values()))
    print(
        "T4010 weighted numerator, denominator, mean, total", m, 40 * P, mean, 16 * mean
    )
    assert mean == Fraction(1331, 80)
    assert 16 * mean > 266


W = (122, 91, 91, 187, 91, 65, 0, 91) * 4
Z = (0,) * 32


def price(v):
    return sum(a * b for a, b in zip(W, v))


@cache
def cost_options(t):
    out = set()
    for a, b, h, g in color(t):
        if a is None or b is None or b < a:
            continue
        value = tuple(
            avg(h, abs(sum(-s if m >> j & 1 else s for j, s in enumerate(g))))
            for m in range(32)
        )
        out.add((a, b, value, price(value)))
    return out


@cache
def minimum(t):
    if not t:
        return 0
    return min(minimum(a) + minimum(b) + c for a, b, v, c in cost_options(t))


@cache
def profiles(t, slack):
    if not t:
        return {Z}
    out = set()
    for a, b, v, c in cost_options(t):
        spare = minimum(t) + slack - c - minimum(a) - minimum(b)
        if spare < 0:
            continue
        for x in profiles(a, spare):
            for y in profiles(b, spare - price(x) + minimum(a)):
                out.add(tuple(i + j + k for i, j, k in zip(x, y, v)))
    return out


# 5. Filter the four- and six-sign profiles.

"""Exact screening and Walsh refinement for the projected 14 x 16 axis cap."""


_WEIGHTS264 = (122, 91, 91, 187, 91, 65, 0, 91)
_P264 = 8192
_CAP264 = 264 * _P264
_MIN264 = 98578432
_BUDGET264 = _CAP264 * sum(_WEIGHTS264) - 16 * _MIN264
_PLUS264 = (0, 1, 4, 5)
_MINUS264 = (2, 3, 6, 7)


def _prices264(four):
    assert all(len(p) == 8 for p in four)
    prices = [sum(w * x for w, x in zip(_WEIGHTS264, p)) - _MIN264 for p in four]
    assert list(zip(prices, four)) == sorted(set(zip(prices, four)))
    assert prices[:5] == [0] * 5 and prices[5] * 8 > _BUDGET264
    return prices


def _index264(four, k):
    """Index bases by opposite-sign sums. A prefix bit marks one base choice."""
    counts = [
        tuple(c.count(j) for j in range(5))
        for c in combinations_with_replacement(range(5), 16 - k)
    ]
    base = [
        tuple(sum(n * x for n, x in zip(c, row)) for row in zip(*four[:5]))
        for c in counts
    ]
    options = []
    for i in _PLUS264:
        for j in _MINUS264:
            # E_i+E_j <= 2 cap-B_i-B_j. Sort on the negative limit.
            keys = sorted((v[i] + v[j] - 2 * _CAP264, a) for a, v in enumerate(base))
            cut = []
            masks = [0]
            for val, a in keys:
                if not cut or val != cut[-1]:
                    cut.append(val)
                    masks.append(masks[-1])
                masks[-1] |= 1 << a
            options.append((i, j, cut, masks))
    return counts, base, options


def screen264(four, verbose=False):
    """Return (five base counts, minimum phase, maximum phase, exceptional IDs)."""
    four = [tuple(map(int, p)) for p in four]
    prices = _prices264(four)
    index = [_index264(four, k) for k in range(8)]
    tries, ok, phases = ([0] * 8 for _ in range(3))
    rows = []

    def visit(ids, e, lo, left):
        k = len(ids)
        tries[k] += 1
        counts, base, options = index[k]
        mask = -1
        for i, j, values, prefixes in options:
            mask &= prefixes[bisect_right(values, -e[i] - e[j])]
            if not mask:
                break
        prev = len(rows)
        while mask:
            bit = mask & -mask
            a = bit.bit_length() - 1
            mask ^= bit
            v = base[a]
            hi = (_CAP264 - max(e[j] + v[j] for j in _PLUS264)) // (2 * _P264)
            low = -((_CAP264 - max(e[j] + v[j] for j in _MINUS264)) // (2 * _P264))
            if low <= hi:
                rows.append((counts[a], low, hi, ids))
                phases[k] += hi + 1 - low
        if len(rows) > prev:
            ok[k] += 1
        for a in range(lo, bisect_right(prices, left)):
            visit(
                ids + (a,),
                tuple(x + y for x, y in zip(e, four[a])),
                a,
                left - prices[a],
            )

    visit((), (0,) * 8, 5, _BUDGET264)
    if verbose:
        print(
            "screen264 attempts, feasible multisets, phases",
            list(zip(tries, ok, phases)),
        )
        print("screen264 rows", len(rows))
    return rows


def _cards264(four, six, needed):
    """Organize direct 32-vectors and their 4 by 8 unnormalized Walsh transforms."""
    had = np.array(
        [[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]], dtype=np.int64
    )
    labels, cards = {}, {}
    for i in needed:
        group = six[four[i]] if isinstance(six, dict) and i not in six else six[i]
        labels[i] = tuple(sorted({tuple(map(int, x)) for x in group}))
        assert labels[i] and all(
            len(v) == 32 and max(map(abs, v)) < 1 << 21 for v in labels[i]
        )
        r = had @ np.array(labels[i], dtype=np.int64).reshape(-1, 4, 8)
        assert np.all(r[:, 0] == 4 * np.array(four[i], dtype=np.int64))
        cards[i] = r[:, 1:]
    # Certify exactly the orbit of every base refinement, including the two
    # independent switches on the first and third types and their product.
    for i in range(5):
        r = cards[i]
        assert len(r) == (2 if i == 1 else 4)
        if i < 3:
            orbit = {(a, b, a * b) for a in (-1, 1) for b in (-1, 1)}
        else:
            orbit = {(a, b, 1) for a in (-1, 1) for b in (-1, 1)}
            assert not r[:, 2].any()
        if i == 1:
            assert not r[:, :2].any()
        assert {x.tobytes() for x in r} == {
            (r[0] * np.array(t, dtype=np.int64)[:, None]).tobytes() for t in orbit
        }
    assert np.array_equal(cards[0], cards[2])
    return labels, cards


def _atoms264(n, cards):
    m = n[0] + n[2]

    def sums(t):
        return range(-t, t + 1, 2)

    first = np.array(list(product(sums(m), sums(n[3]), sums(n[4]))), dtype=np.int64)
    last = np.array(list(product(sums(m), sums(n[1]))), dtype=np.int64)
    weights = [first, first, last]
    values = []
    for r, indices in enumerate(((0, 3, 4), (0, 3, 4), (0, 1))):
        values.append(weights[r] @ np.array([cards[i][0, r] for i in indices]))
    return weights, values


def _accepted264(vals, extras, delta):
    """Each Walsh coefficient must be inside the positive and negative slack."""
    dims = delta.sum(axis=0).argsort()
    j = dims[0]
    test, which = np.nonzero(
        np.abs(extras[:, j, None] + vals[None, :, j]) <= delta[:, j, None]
    )
    for j in dims[1:]:
        if not len(test):
            break
        take = np.abs(extras[test, j] + vals[which, j]) <= delta[test, j]
        test, which = test[take], which[take]
    return which, np.bincount(test, minlength=len(delta))


def _combine264(weights, values, extra, delta, m):
    """Cartesian join within each test, then inverse Walsh feasibility."""
    valid = [_accepted264(v, extra[:, j], delta) for j, v in enumerate(values)]
    counts = [elem[1] for elem in valid]
    multiplicity = counts[0] * counts[1] * counts[2]
    active = int(np.count_nonzero(multiplicity))
    if not active:
        return active, [], np.empty((0, 8), dtype=np.int64)
    case = np.repeat(np.arange(len(extra)), multiplicity)
    serial = np.arange(len(case)) - (np.cumsum(multiplicity) - multiplicity)[case]
    picks = [None] * 3
    for j in (2, 1, 0):
        which, cnt = valid[j]
        serial, offset = np.divmod(serial, cnt[case])
        picks[j] = which[(np.cumsum(cnt) - cnt)[case] + offset]
    a, b, d = (w[pick, 0] for w, pick in zip(weights, picks))
    ok = (
        (((m + a + b + d) % 4) == 0)
        & (m + a >= np.abs(b + d))
        & (m - a >= np.abs(b - d))
    )
    case = case[ok]
    picks = [ix[ok] for ix in picks]
    A, B, D = (extra[case, r] + v[picks[r]] for r, v in enumerate(values))
    ok = np.all(
        np.maximum(D + np.abs(A + B), -D + np.abs(A - B)) <= delta[case], axis=1
    )
    params = np.column_stack([w[ix[ok]] for w, ix in zip(weights, picks)])
    return active, case[ok], params


def walsh264(four, six, screens=None, verbose=False):
    """Return each surviving (base counts, phase, signed parameters, exceptions).

    Four contains normalized 8-vectors in price and lexicographic order.
    Six groups normalized 32-vectors by the same ID or by the 8-vector.
    In each 32-vector the four blocks of eight run in mask order.
    """
    four = [tuple(map(int, p)) for p in four]
    if screens is None:
        screens = screen264(four, verbose)
    groups = defaultdict(list)
    needed = set(range(5))
    for line, (n, lo, hi, ids) in enumerate(screens):
        groups[tuple(n)].append((line, lo, hi, ids))
        needed.update(ids)
    labels, cards = _cards264(four, six, needed)
    counts = [[0, 0, 0] for _ in range(6)]
    hits = []
    # Store combinations for a repeated profile once. Sum Walsh vectors
    # componentwise, retaining the corresponding sorted refinement labels.
    repeated = {}

    def block(i, t):
        if (i, t) not in repeated:
            ix = tuple(combinations_with_replacement(range(len(labels[i])), t))
            refs = tuple(tuple(labels[i][j] for j in indices) for indices in ix)
            repeated[i, t] = (refs, cards[i][np.array(ix)].sum(axis=1))
        return repeated[i, t]

    shift = np.array([1 if j in _PLUS264 else -1 for j in range(8)], dtype=np.int64)
    mat = np.array(four, dtype=np.int64)
    for n, group in groups.items():
        k = 16 - sum(n)
        weights, values = _atoms264(n, cards)
        base = np.array(n, dtype=np.int64) @ mat[:5]
        data = []
        slack = []
        meta = []
        total = 0
        for line, lo, hi, ids in group:
            x = base + mat[list(ids)].sum(axis=0)
            r = np.zeros((1, 3, 8), dtype=np.int64)
            blocks = []
            for i, t in Counter(ids).items():
                refs, v = block(i, t)
                blocks.append(refs)
                r = (r[:, None] + v[None, :]).reshape(-1, 3, 8)
            for q in range(lo, hi + 1):
                d = 4 * (_CAP264 - x - 2 * _P264 * q * shift)
                assert np.all(d >= 0)
                data.append(r)
                slack.append(np.broadcast_to(d, (len(r), 8)))
                meta.append((total, line, q, blocks))
                total += len(r)
        active, cases, params = _combine264(
            weights, values, np.concatenate(data), np.concatenate(slack), n[0] + n[2]
        )
        counts[k][0] += total
        counts[k][1] += active
        counts[k][2] += len(cases)
        pos = 0
        for case, p in zip(cases.tolist() if len(cases) else (), params.tolist()):
            while pos + 1 < len(meta) and meta[pos + 1][0] <= case:
                pos += 1
            start, line, q, blocks = meta[pos]
            serial = case - start
            exc = ()
            for refs in reversed(blocks):
                serial, a = divmod(serial, len(refs))
                exc = refs[a] + exc
            hits.append((line, (n, q, tuple(p), exc)))
    if verbose:
        print("walsh264 tests, passed Walsh, templates", counts)
    # Cases within each screen were produced in increasing lexicographic
    # order. Stable sorting restores the depth-first order of the screen.
    hits.sort(key=lambda z: z[0])
    return [z[1] for z in hits]


# 6. Generate all extensions on the additional four signs.

"""Full labeled split replay for the 14-axis. No data files or project imports required."""


def generate_cd(refined):
    """Yield (zero-based refined profile index, tuple of 512 normalized scores).

    Input is the sequence of distinct 32-component profiles, already normalized,
    in units of 8192. Bits in the output masks are x,z,y,s,t,c,d,c',d'. The
    second seven-root is positive, both four-roots and the top root are fair.
    """
    P = 8192
    N = (1 << 14) - 1
    weights = (122, 91, 91, 187, 91, 65, 0, 91)
    rows = {tuple(v): i for i, v in enumerate(refined)}
    assert len(rows) == 980
    target = 98578432
    slack = 264 * P * sum(weights) - 16 * target
    # Ordered children in the reference top. First four are the marked signs
    # x,z,y,z' in that order. The remaining fork order is s,t,c,d,c',d',w,w',root.
    forks = (
        (1, 6),
        (7, 120),
        (128, 768),
        (896, 15360),
        (2, 4),
        (256, 512),
        (8, 16),
        (32, 64),
        (1024, 2048),
        (4096, 8192),
        (24, 96),
        (3072, 12288),
        (127, 16256),
    )
    sizes = [
        (
            bytes((t & l).bit_count() for t in range(N + 1)),
            bytes((t & r).bit_count() for t in range(N + 1)),
        )
        for l, r in forks
    ]

    def coeff(a, b):
        return tuple(l[a] * r[b] - l[b] * r[a] for l, r in sizes)

    @lru_cache(maxsize=None)
    def kernel(terms):
        # Sum over signs on an independent symmetric field. Keep a
        # distribution since many different shifts use the same field.
        hist = {0: 1}
        scale = P
        for d in terms:
            if d:
                nxt = {}
                for u, n in hist.items():
                    nxt[u + d] = nxt.get(u + d, 0) + n
                    nxt[u - d] = nxt.get(u - d, 0) + n
                hist = nxt
                scale //= 2
        return tuple((u, n * scale) for u, n in hist.items())

    @lru_cache(maxsize=None)
    def price(x, z, y, fixed, terms):
        dist = kernel(terms)
        offsets = [fixed]
        for c in (x, z, y):
            offsets = [b + c for b in offsets] + [b - c for b in offsets]
        return sum(
            w * sum(abs(u + off) * n for u, n in dist)
            for w, off in zip(weights, offsets)
        )

    best = [0] * (N + 1)
    edges = [None] * (N + 1)
    for t in range(1, N + 1):
        if not t & (t - 1):
            continue
        items = []
        opt = 1 << 50
        a = (t - 1) & t
        while a > (t ^ a):
            b = t ^ a
            c = coeff(a, b)
            cost = (
                best[a]
                + best[b]
                + price(c[0], c[1], c[2], c[3], tuple(sorted(map(abs, c[4:]))))
            )
            if cost < opt:
                opt = cost
            if cost <= opt + slack:
                items.append((cost, a))
            a = (a - 1) & t
        best[t] = opt
        edges[t] = [(cost - opt, a) for cost, a in items if cost <= opt + slack]
    assert best[N] == target
    price.cache_clear()
    kernel.cache_clear()
    # The maximum excess budget reaching each subset. Subsets are always
    # smaller as integers than their parents. This only removes unused work.
    cap = [-1] * (N + 1)
    cap[N] = slack
    for t in range(N, 0, -1):
        if cap[t] >= 0 and edges[t]:
            for d, a in edges[t]:
                left = cap[t] - d
                if left > cap[a]:
                    cap[a] = left
                if left > cap[t ^ a]:
                    cap[t ^ a] = left

    # Release profiles at their last use. Only splits which can
    # occur within the total budget need to be kept.
    release = [[] for _ in range(N + 1)]
    last = [0] * (N + 1)
    for t in range(1, N + 1):
        if cap[t] < 0:
            edges[t] = None
        elif edges[t]:
            edges[t] = [(d, a) for d, a in edges[t] if d <= cap[t]]
            for d, a in edges[t]:
                last[a] = last[t ^ a] = t
    for i, j in enumerate(last):
        if j:
            release[j].append(i)

    fmt = Struct("<512H")
    small = Struct("<32H")

    @lru_cache(maxsize=8192)
    def field(c):
        # Pack each entry multiplied by eight in a separate 16-bit slot.
        # Even sixteen such entries sum to <= 16*8*91, so no carry.
        offs = [c[3]]
        for d in c[:3] + c[4:10]:
            if d:
                offs = [x + d for x in offs] + [x - d for x in offs]
            else:
                offs *= 2
        tail = [0]
        for d in c[10:]:
            tail = [x + d for x in tail] + [x - d for x in tail]
        values = {a: sum(abs(a + b) for b in tail) for a in set(offs)}
        return int.from_bytes(fmt.pack(*(values[a] for a in offs)), "little")

    low_mask = (1 << 512) - 1
    qcache = {}

    def key(p):
        # Sum away c,d,c',d'. The unscaled sum now has denominator 128.
        for shift in (4096, 2048, 1024, 512):
            p += p >> shift
        u = p & low_mask
        if u not in qcache:
            h = small.unpack(u.to_bytes(64, "little"))
            # Normalize by subtracting an even multiple of z so that
            # the mean at mask 0 after averaging s,t lies in [0,2).
            phase = 2 * (sum(h[0::8]) // (4 * 128 * 2))
            k = tuple(
                x * 64 + (phase * P if j & 2 else -phase * P) for j, x in enumerate(h)
            )
            qcache[u] = rows.get(k), phase
        return qcache[u]

    @lru_cache(maxsize=None)
    def packed_bias(phase):
        return int.from_bytes(
            fmt.pack(
                *(1024 + (8 * phase if j & 2 else -8 * phase) for j in range(512))
            ),
            "little",
        )

    table = [None] * (N + 1)
    seen = set()
    found = set()
    for t in range(1, N + 1):
        if cap[t] < 0:
            continue
        if not edges[t]:
            table[t] = {(0, 0)}
            continue
        out = set()
        for d, a in edges[t]:
            if d > cap[t]:
                continue
            b = t ^ a
            v = field(coeff(a, b))
            for e, x in table[a]:
                if d + e > cap[t]:
                    continue
                for f, y in table[b]:
                    if d + e + f > cap[t]:
                        continue
                    p = x + y + v
                    if t < N:
                        out.add((d + e + f, p))
                        continue
                    idx, phase = key(p)
                    if idx is None:
                        continue
                    # Signed normalization with a common positive bias in
                    # the deduplication key. No negative 16-bit digit occurs.
                    bias = packed_bias(phase)
                    tag = p + bias
                    if tag in seen:
                        continue
                    seen.add(tag)
                    found.add(idx)
                    yield (
                        idx,
                        tuple(
                            (x - 1024) * 1024
                            for x in fmt.unpack(tag.to_bytes(1024, "little"))
                        ),
                    )
        table[t] = out
        for i in release[t]:
            table[i] = None
    assert len(found) == 980 and len(seen) == 55264


# 7. Exact parity and prefix tests.


def sign(n, j):
    return 1 - 2 * ((n >> j) & 1)


def component(v, j):
    return tuple(
        sum(v[k + 8 * d] * (-1) ** bin(d & j).count("1") for d in range(4))
        for k in range(8)
    )


def term(kind, abc, r):
    x, z, y, s, t = (sign(r, j) for j in range(5))
    a, b, c = abc
    L, R = 2 * x - 2 * z, 2 * y - 2
    if kind in [0, 2]:
        assert c == a * b
        L = -x - 2 * z + a * s
        R = -y - 2 + b * t
        V = (kind - 1) * x * y
    elif kind == 1:
        V = -c * s * t
    elif kind == 3:
        L = -x - 2 * z + a * s
        V = -b * x * t
    elif kind == 4:
        R = -y - 2 + b * t
        V = -a * s * y
    else:
        raise ValueError(kind)
    # Offset and constant in the exact normalized score
    return L + R, 13 + (-19 if kind in (0, 2) else -15) * z + (V + z) // 2


def formula(kind, abc, mask):
    C = [term(kind, abc, r) for r in range(32)]
    return tuple(
        P * (b + abs(a + 4 - 2 * bin(mask ^ j).count("1")))
        for j in range(16)
        for a, b in C
    )


def signs(r):
    return tuple(1 - 2 * ((r >> j) & 1) for j in range(5))


def offsets(r):
    x, z, y, s, t = signs(r)
    values = tuple(
        a + b
        for a in (2 * x - 2 * z, -x - 2 * z + s, -x - 2 * z - s)
        for b in (2 * y - 2, -y - 2 + t, -y - 2 - t)
    )
    return tuple(values[j] for j in (0, 1, 2, 3, 6, 4, 5, 7, 8))


def basis_check(groups, choices):
    first = {}
    for kind in range(5):
        for v in sorted(groups[kind]):
            data = set(map(tuple, choices[v]))
            W = [component(v, j) for j in [1, 2, 3]]
            b = first.setdefault(kind, W)
            if kind == 2:
                assert b == first[0]
            abc = []
            for j, (h, e) in enumerate(zip(W, b)):
                assert h in (e, tuple(-z for z in e))
                assert any(h) == (kind in [0, 2] or (kind == 1) == (j == 2))
                abc.append(1 if h == e else -1)
            got = {formula(kind, abc, j) for j in range(16)}
            assert len(got) == 16
            assert got == data
            assert all(sum(vec[r::32]) == 16 * v[r] for vec in got for r in range(32))


def properties(trial):
    n, phase, ag, extra = trial
    b0, b1, b2, b3, b4 = map(int, n)
    a, b, c, d, e, f, g, h = map(int, ag)
    cc = b0 + b2
    u = (
        b1,
        (b4 + f) // 2,
        (b4 - f) // 2,
        (b3 + b) // 2,
        (b3 - b) // 2,
        (cc + a + d + g) // 4,
        (cc + a - d - g) // 4,
        (cc - a + d - g) // 4,
        (cc - a - d + g) // 4,
    )
    nb = sum(u)
    assert nb == 16 - len(extra) and min(u) >= 0
    q = 2 * int(phase) - 19 * cc - 15 * (nb - cc)
    cap = []
    for r in range(32):
        x, z, y, s, t = signs(r)
        v = (b2 - b0) * x * y - h * s * t - c * s * y - e * x * t
        cap.append(P * (264 - 13 * nb - q * z) - (P // 2) * (v + nb * z))
    return u, tuple(cap)


@cache
def base_fields(u):
    rem = []
    means = []
    for m in range(32):
        rem.append(sum(n * b for n, b in zip(u, offsets(m))) % 4)
        means.append(sum(n * w for n, w in zip(u, AVERAGE[m])))
    return rem, means


AVERAGE = [
    [
        sum(comb(4, k) * abs(b + 4 - 2 * k) for k in range(5)) * (P // 16)
        for b in offsets(m)
    ]
    for m in range(32)
]


def representations(items):
    # Each entry is a multiple of P/4. One byte per residue modulo four.
    actual = np.stack(items).reshape(-1, 16, 32)
    assert (actual % (P // 4) == 0).all()
    assert (actual > -100 * P).all() and (actual < 100 * P).all()
    sig = ((actual // (P // 4)) & 15).astype(np.uint8)
    sig ^= (sig[:, 0, 0] & 8)[:, None, None]
    codes = [v.tobytes() for v in sig]
    by_sig = defaultdict(list)
    for i, v in enumerate(codes):
        by_sig[v].append(i)
    return by_sig


def prune(trials, choices):
    # Symmetries of the two balanced four-leaf branches. They act on the
    # four sign bits via independent flips and two disjoint exchanges.
    swap = []
    for b in range(4):
        t = list(range(16))
        for i in (0, 1):
            if b >> i & 1:
                t = [
                    x ^ ((3 << (2 * i)) if ((x ^ (x >> 1)) >> (2 * i)) & 1 else 0)
                    for x in t
                ]
        swap.extend([[x ^ m for x in t] for m in range(16)])
    toggle = bytes(x ^ 8 for x in range(256))

    @cache
    def groups(v):
        return representations(choices[v])

    @cache
    def anchors(v):
        data = groups(v)
        pending = set(data)
        begin = []
        while pending:
            s = min(pending)
            begin.append(s)
            cols = [s[i : i + 32] for i in range(0, 512, 32)]
            for perm in swap:
                key = b"".join(cols[i] for i in perm)
                if key[0] & 8:
                    key = key.translate(toggle)
                assert key in data
                pending.discard(key)
        return begin

    @cache
    def rowset(v, m, anchor):
        return tuple(
            {
                int.from_bytes(h[m::32], "little")
                for h in (anchors(v) if anchor else groups(v))
            }
        )

    # Pack sixteen 4-bit residues into separate bytes with 128 as guard.
    unit = int.from_bytes(bytes([1] * 16), "little")
    odd = int.from_bytes(bytes(8 * (t.bit_count() % 2) for t in range(16)), "little")
    mask = 15 * unit
    flip = 8 * unit

    def residue_ok(target, rows, limit, phases):
        # Modulo 255 sums the bytes exactly since 16 * 15 < 255.
        live = 0
        for vec in product(*rows):
            loss = (target - sum(vec)) & mask
            if loss % 255 <= limit:
                live |= 1
            if (loss ^ flip) % 255 <= limit:
                live |= 2
            if live & phases == phases:
                break
        return phases & live

    counts = Counter()
    for trial in trials:
        u, cap = properties(trial)
        rem, means = base_fields(u)
        extra = sorted(
            trial[3], key=lambda v: -Fraction(len(groups(v)), len(anchors(v)))
        )
        k = len(extra)
        assert k <= 5
        delta = [cap[r] - means[r] - sum(int(v[r]) for v in extra) for r in range(32)]
        assert min(delta) >= 0
        phases = 3
        order = sorted(range(32), key=delta.__getitem__)
        for r in order:
            if delta[r] >= 4 * P:
                break
            target = (
                unit * (128 + ((4 * cap[r] // P - 4 * rem[r]) & 15)) + (k % 2) * odd
            )
            rows = [rowset(v, r, i == 0) for i, v in enumerate(extra)]
            phases = residue_ok(target, rows, 64 * delta[r] // P, phases)
            if not phases:
                break
        if not phases:
            continue
        counts["row filter"] += 1
        # Now choose the same signatures for all 32 rows.
        passed = False
        for vec in product(
            *(groups(v) if i else anchors(v) for i, v in enumerate(extra))
        ):
            bits = phases
            for r in order:
                target = (
                    unit * (128 + ((4 * cap[r] // P - 4 * rem[r]) & 15)) + (k % 2) * odd
                )
                loss = (
                    target - sum(int.from_bytes(s[r::32], "little") for s in vec)
                ) & mask
                if loss % 255 * P > 64 * delta[r]:
                    bits &= 2
                if (loss ^ flip) % 255 * P > 64 * delta[r]:
                    bits &= 1
                if not bits:
                    break
            if not bits:
                continue
            passed = True
            counts["signatures"] += 1
            for ids in product(*(groups(v)[m] for v, m in zip(extra, vec))):
                exact = np.broadcast_to(np.array(cap, dtype=np.int64), (16, 32)).copy()
                for v, i in zip(extra, ids):
                    exact -= choices[v][i].reshape(16, 32)
                finish(u, exact, rem, counts)
        counts["joint filter"] += int(passed)
    print("Parity and prefix test", dict(counts))
    return counts


def finish(u, exact, rem, counts):
    # The unknown signs on the four additional cherries give one
    # common parity bit. Try both choices using the actual profiles.
    n = sum(u)
    offsets32 = np.array([offsets(r) for r in range(32)], dtype=np.int32)
    fields = np.repeat(offsets32, u, axis=1)
    ties = sum(
        (1 << i) for i in range(n - 1) if np.array_equal(fields[:, i], fields[:, i + 1])
    )
    residues = (
        np.array(rem, dtype=np.int64)
        + np.array([2 * n * t.bit_count() for t in range(16)])[:, None]
    )
    for p in (0, 1):
        ub = exact - ((exact - (residues + 2 * p) * P) % (4 * P))
        assert np.all(ub % P == 0)
        prefix = [None] * 5
        prefix[4] = ub // P
        for i in range(3, -1, -1):
            h = 1 << i
            prefix[i] = prefix[i + 1][:h] + prefix[i + 1][h:]
        gap = prefix[0][0] * P - 16 * np.array(base_fields(u)[1], dtype=np.int64)
        if gap.min() < 0:
            continue
        counts["full profiles"] += 1
        rows = np.argsort(gap)
        masks = np.arange(1 << n, dtype=np.int32)
        signs = 1 - 2 * ((masks[:, None] >> np.arange(n, dtype=np.int32)) & 1)

        def search(depth, old, same):
            counts[depth] += 1
            if depth == 4:
                raise AssertionError("Surviving 264 orientation")
            cand = masks[(masks & ~(masks >> 1) & same) == 0]
            left = 3 - depth
            for r in rows:
                for h in range(2 << depth):
                    delta = 1 if h < (1 << depth) else -1
                    z = fields[r] + old[h % (1 << depth)] + delta * signs[cand]
                    costs = sum(
                        comb(left, j) * np.abs(z + left - 2 * j).sum(axis=1)
                        for j in range(left + 1)
                    )
                    cand = cand[costs <= prefix[depth + 1][h, r]]
                    if not len(cand):
                        return

            for h in cand:
                added = np.concatenate((old + signs[h], old - signs[h]))
                search(depth + 1, added, same & ~(int(h) ^ (int(h) >> 1)))

        search(0, np.zeros((1, n), dtype=np.int32), ties)


def verify_orbits(choices):
    """Verify closure of the actual extensions under all symmetry generators."""
    perms = [[j ^ (1 << i) for j in range(16)] for i in range(4)]
    for i in (0, 2):
        perms.append(
            [j ^ (3 << i) if ((j ^ (j >> 1)) >> i) & 1 else j for j in range(16)]
        )
    for items in choices.values():
        keys = set()
        for row in items:
            raw = row.tobytes()
            keys.add(tuple(raw[i : i + 128] for i in range(0, 2048, 128)))
        assert len(keys) == len(items)
        for key in keys:
            assert all(tuple(key[h] for h in perm) in keys for perm in perms)


def clear_shapes():
    for routine in (
        field,
        avg,
        size,
        shapes,
        color,
        uniform,
        pieces,
        interleave,
        cost,
        weighted,
        cost_options,
        minimum,
        profiles,
    ):
        routine.cache_clear()


def project():
    cherry = cost_join(leaf, leaf)

    def block(a, b, c):
        return cost_join(
            cost_join(leaf, cost_join(leaf, leaf, c), a), cost_join(cherry, cherry), b
        )

    top = cost_join(block(0, 1, 3), block(2, 5, 4))
    m = minimum(top)
    assert m == 4 * _MIN264
    unscaled = profiles(top, 264 * P * sum(W) - 16 * m)
    by_cost = defaultdict(set)
    for row in unscaled:
        avg4 = tuple(sum(row[i::8]) // 4 for i in range(8))
        assert all(v * 4 == sum(row[i::8]) for i, v in enumerate(avg4))
        change = avg4[0] // (2 * P) * 2 * P
        adj = tuple(v + (change if i & 2 else -change) for i, v in enumerate(row))
        avg4 = tuple(sum(adj[i::8]) // 4 for i in range(8))
        by_cost[avg4].add(adj)
    four = sorted(by_cost, key=lambda q: (price(q), q))
    assert len(four) == 1153
    clear_shapes()
    del unscaled
    screens = screen264(four, verbose=True)
    assert len(screens) == 19016
    ids = sorted(set(range(5)) | {i for n, l, h, exc in screens for i in exc})
    six = {i: sorted(by_cost[four[i]]) for i in ids}
    assert len(six) == 241
    refined = [v for i in ids for v in six[i]]
    assert len(refined) == 980
    trials = walsh264(four, six, screens, verbose=True)
    assert len(trials) == 62696
    del by_cost, screens
    choices = defaultdict(list)
    for i, v in generate_cd(refined):
        assert max(map(abs, v)) <= 100 * P
        arr = np.array(v, dtype=np.int32)
        assert np.all(
            arr.reshape(16, 32).sum(axis=0) == 16 * np.array(refined[i], dtype=np.int64)
        )
        choices[refined[i]].append(arr)
    assert len(choices) == 980 and sum(map(len, choices.values())) == 55264
    verify_orbits(choices)
    basis_check(six, choices)
    counts = prune(trials, choices)
    assert counts == Counter(
        {
            "row filter": 79,
            "joint filter": 28,
            "signatures": 129,
            "full profiles": 129,
            0: 129,
            1: 76,
            2: 16,
        }
    )
    print("B(14,16) lower bound 266")


if __name__ == "__main__":
    result = grid()
    assert result == 12232
    axis16proof()
    top, gs = PAIRED
    assert axis(parse(top, 14), [parse(t, 14) for t in gs])[3] == 272
    paired_bound()
    for routine in (mean, splits, bound, paired):
        routine.cache_clear()
    force()
    clear_shapes()
    exclude4010()
    clear_shapes()
    project()
    assert (comb(224, 2) - 266 - 246) // 2 == result
    print("Exact 14 by 16 grid optimum", result)
    print(json.dumps({"interval": [str(result), str(result)]}))

"""Extremal tanglegrams on six by seven tables with at most five holes.

Exact integer checks of the witnesses, optimal values and equality templates.
Written by sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.
"""

import json
from functools import cache
from itertools import combinations, product
from math import comb

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


@cache
def shapes(n):
    if n == 1:
        return (".",)
    out = []
    for i in range(1, n // 2 + 1):
        for a, b in product(shapes(i), shapes(n - i)):
            if 2 * i < n or a <= b:
                out.append("(" + a + b + ")")
    return tuple(out)


def inside(mask):
    return [j for j in range(mask.bit_length()) if (mask >> j) & 1]


def rect(a, b):
    return sum(1 << (7 * i + j) for i in inside(a) for j in inside(b))


class Top:
    """Unordered binary shape, signs and bottom-up cost data on its leaves."""

    def __init__(self, code):
        self.code = code
        k = code.count(".")
        self.n = k
        self.swaps = []
        self.splits = []
        pos = leaf = 0

        def read():
            nonlocal pos, leaf
            p = pos
            pos += 1
            if code[p] == ".":
                leaf += 1
                return 1 << (leaf - 1)
            assert code[p] == "("
            a = read()
            q = pos
            b = read()
            assert code[pos] == ")"
            if code[p + 1 : q] == code[q:pos]:
                self.swaps.append((a, b))
            pos += 1
            self.splits.append((a, b))
            return a + b

        assert read() == (1 << k) - 1 and pos == len(code)
        self.z = 1 << (k - 2)
        self.sign = np.array(
            [[1 if v >> j & 1 else -1 for j in range(k - 1)] for v in range(self.z)],
            dtype=np.int16,
        )
        self.lower = np.zeros(1 << k, dtype=np.int32)
        self.alt = {}
        for m in range(1, 1 << k):
            if m.bit_count() == 1:
                continue
            splits = []
            a = (m - 1) & m
            while a > m - a:
                b = m - a
                coeff = [
                    (l & a).bit_count() * (r & b).bit_count()
                    - (r & a).bit_count() * (l & b).bit_count()
                    for l, r in self.splits
                ]
                fee = np.abs(self.sign @ np.array(coeff, dtype=np.int16))
                splits.append((a, b, fee))
                a = (a - 1) & m
            assert len(splits) == (1 << (m.bit_count() - 1)) - 1
            self.alt[m] = splits
            self.lower[m] = min(
                self.lower[a] + self.lower[b] + fee.sum() for a, b, fee in splits
            )

    def normal(self, holes):
        """Necessary inequalities for a minimum word in the orbit."""
        valid = np.ones(len(holes), dtype=bool)
        for a, b in self.swaps:
            d = a.bit_count() * (7 if self.n == 6 else 1)
            mask = rect(a, 127) if self.n == 6 else rect(63, a)
            valid &= (holes & mask) >= ((holes >> d) & mask)
        return valid


L = [Top(t) for t in shapes(6)]
R = [Top(t) for t in shapes(7)]
assert (len(L), len(R)) == (6, 11)


def tables(k):
    n = comb(42, k)
    h = np.fromiter(
        (sum(1 << j for j in v) for v in combinations(range(42), k)),
        count=n,
        dtype=np.uint64,
    )
    m = h ^ ((1 << 42) - 1)
    rows = np.array([(m >> (7 * i)) & 127 for i in range(6)], dtype=np.uint8)
    cols = np.array(
        [sum(((row >> j) & 1) << i for i, row in enumerate(rows)) for j in range(7)],
        dtype=np.uint8,
    )
    return h, m, rows, cols


def upper(m, t, u):
    h = np.empty((len(m), 5, 6), dtype=np.int16)

    def amt(a, b):
        return np.bitwise_count(m & rect(a, b)).astype(np.int16)

    for i, (a, b) in enumerate(t.splits):
        for j, (c, d) in enumerate(u.splits):
            h[:, i, j] = amt(a, c) * amt(b, d) - amt(a, d) * amt(b, c)
    return h


def bound(h):
    # Match distinct sign variables to one another.
    z = np.abs(h)
    i = np.arange(len(h))
    total = np.zeros(len(h), dtype=np.int32)
    for _ in range(5):
        j = z.reshape((-1, 30)).argmax(axis=1)
        total += z[i, j // 6, j % 6]
        z[i, j // 6, :] = 0
        z[i, :, j % 6] = 0
    return total


def sift(n, s):
    """Apply necessary conditions, from cheapest to most selective."""
    h, m, rows, cols = tables(42 - n)
    rt = [t.normal(h) for t in L]
    ct = [t.normal(h) for t in R]
    px = (np.bitwise_count(rows) // 2).sum(axis=0, dtype=np.int32)
    py = (np.bitwise_count(cols) // 2).sum(axis=0, dtype=np.int32)
    ux = [u.lower[rows].sum(axis=0, dtype=np.int32) for u in R]
    uy = [2 * t.lower[cols].sum(axis=0, dtype=np.int32) for t in L]
    cnt = [0] * 6
    out = []
    for i, t in enumerate(L):
        for j, u in enumerate(R):
            ids = np.flatnonzero(rt[i] & ct[j])
            cnt[0] += len(ids)
            room = 32 * s - ux[j][ids] - uy[i][ids]
            ids = ids[room >= 0]
            cnt[1] += len(ids)
            if not len(ids):
                continue
            H = upper(m[ids], t, u)
            use = 32 * bound(H) <= 32 * s - ux[j][ids] - uy[i][ids]
            ids = ids[use]
            H = H[use]
            cnt[2] += len(ids)
            if not len(ids):
                continue
            # Maximize over the other sign vector by an l1 norm.
            P1 = np.abs(t.sign @ H).sum(axis=2)
            use = P1.max(axis=1) <= s - px[ids] - py[ids]
            ids = ids[use]
            P1 = P1[use]
            H = H[use]
            cnt[3] += len(ids)
            if not len(ids):
                continue
            P2 = np.abs(H @ u.sign.T).sum(axis=1)
            cx = s - np.maximum(P2 + py[ids, None], (uy[i][ids, None] + 31) // 32)
            cy = s - np.maximum(P1 + px[ids, None], (ux[j][ids, None] + 31) // 32)
            use = (cx.sum(axis=1) >= ux[j][ids]) & (2 * cy.sum(axis=1) >= uy[i][ids])
            ids = ids[use]
            H = H[use]
            cnt[4] += len(ids)
            if not len(ids):
                continue
            # Pair each column sign vector with one of two copies of the rows.
            for off in range(0, len(ids), 10000):
                select = slice(off, off + 10000)
                indices = ids[select]
                P = np.abs(t.sign @ H[select] @ u.sign.T)
                perm = np.arange(len(indices))
                total = np.zeros(len(indices), dtype=np.int32)
                left = np.full((len(indices), 16), 2, dtype=np.int16)
                for a in range(32):
                    b = (P[:, :, a] - 2000 * (left == 0)).argmax(axis=1)
                    total += P[perm, b, a]
                    left[perm, b] -= 1
                assert not left.any()
                use = total <= 32 * s - ux[j][indices] - uy[i][indices]
                cnt[5] += int(use.sum())
                for idx in indices[use]:
                    out.append((i, j, int(m[idx])))
    print("sift", n, s, cnt, flush=True)
    return out


FULL = (1 << 42) - 1


@cache
def automorphisms(t):
    """Each independent swap is applied after the swaps below it."""
    group = [tuple(range(t.n))]
    for a, b in t.swaps:
        p, q = inside(a)[0], inside(b)[0]
        assert q - p == a.bit_count() == b.bit_count()
        group += [v[:p] + v[q : q + q - p] + v[p:q] + v[q + q - p :] for v in group]
    assert len(set(group)) == 1 << len(t.swaps)
    return group


@cache
def canonical(i, j, m):
    """Representative of a template. Minimize the word of vacant cells."""
    holes = [divmod(v, 7) for v in inside(FULL ^ m)]
    word = min(
        sum(1 << (7 * a[x] + b[y]) for x, y in holes)
        for a in automorphisms(L[i])
        for b in automorphisms(R[j])
    )
    return i, j, FULL ^ word


def orient(tree):
    if isinstance(tree, int):
        return ".", (tree,)
    (l, a), (r, b) = sorted(map(orient, tree), key=lambda z: (len(z[1]), z[0]))
    return "(" + l + r + ")", a + b


def template(rows, cols, x):
    t, r = orient(rows)
    u, c = orient(cols)
    i = shapes(6).index(t)
    j = shapes(7).index(u)
    m = sum(1 << (7 * a + c.index(k)) for a, q in enumerate(r) for k in labels(x[q]))
    return canonical(i, j, m)


def display(key):
    i, j, m = key
    return str((i, j, inside(FULL ^ m)))


def packing(A):
    """Unique rows, preserving integer dtype and every coordinate."""
    assert A.dtype == np.int16
    return (
        np.unique(np.ascontiguousarray(A).view(np.dtype((np.void, 2 * A.shape[1]))))
        .view(np.int16)
        .reshape(-1, A.shape[1])
    )


@cache
def grafts(t, m):
    """All profiles on a subset, up to safe replacements by smaller ones."""
    if m.bit_count() == 1:
        return np.zeros((1, t.z), dtype=np.int16)
    parts = []
    for a, b, h in t.alt[m]:
        parts.append(
            (grafts(t, a)[:, None, :] + grafts(t, b)[None, :, :] + h).reshape(-1, t.z)
        )
    pool = packing(np.vstack(parts))
    ranks = pool.sum(axis=1).argsort()
    mask = np.ones(len(pool), dtype=bool)
    for k in ranks[:32]:
        if mask[k]:
            mask &= ~np.all(pool >= pool[k], axis=1)
            mask[k] = True
    return pool[mask]


def pairing(P):
    # Uniformly pair 32 words with two copies of the 16 opposite words.
    # Only the checked bijection matters, even if it is suboptimal.
    c = (-P.T).repeat(2, axis=1).tolist()
    n = len(c)
    u = [0] * (n + 1)
    v = [0] * (n + 1)
    p = [0] * (n + 1)
    pred = [0] * (n + 1)
    for i in range(1, n + 1):
        p[0] = i
        j = 0
        slack = [100000] * (n + 1)
        seen = [False] * (n + 1)
        while p[j]:
            seen[j] = True
            a = p[j]
            best = 100000
            for b in range(1, n + 1):
                if seen[b]:
                    continue
                h = c[a - 1][b - 1] - u[a] - v[b]
                if h < slack[b]:
                    slack[b] = h
                    pred[b] = j
                if slack[b] < best or (slack[b] == best and not p[b]):
                    best = slack[b]
                    col = b
            for b in range(n + 1):
                if seen[b]:
                    u[p[b]] += best
                    v[b] -= best
                else:
                    slack[b] -= best
            j = col
        while j:
            p[j] = p[pred[j]]
            j = pred[j]
    assert sorted(p[1:]) == list(range(1, n + 1))
    return -sum(c[a - 1][j] for j, a in enumerate(p[1:]))


def combinations_of(t, blocks, cap, lim):
    """Enumerate feasible profile sums, using floors on remaining blocks."""
    z = t.z
    pools = [grafts(t, m) for m in blocks]
    for _ in range(3):
        lows = [a.min(axis=0) for a in pools]
        fees = [int(t.sum(axis=1).min()) for t in pools]
        slack = lim - sum(fees)
        free = cap - sum(lows)
        if slack < 0 or free.min() < 0:
            return np.empty((0, z), dtype=np.int16)
        new = []
        for a, low, fee in zip(pools, lows, fees):
            b = a[(a.sum(axis=1) <= slack + fee) & np.all(a <= free + low, axis=1)]
            if not len(b):
                return b
            new.append(b)
        if list(map(len, new)) == list(map(len, pools)):
            break
        pools = new
    pools.sort(key=len)
    base = np.zeros((1, z), dtype=np.int16)
    for i, part in enumerate(pools):
        todo = pools[i + 1 :]
        hi = cap - sum(a.min(axis=0) for a in todo)
        s = lim - sum(a.sum(axis=1).min() for a in todo)
        if len(base) * len(part) > 8000000:
            raise RuntimeError("profile pool too large to check")
        pending = []
        block = max(1, 100000 // len(part))
        for k in range(0, len(base), block):
            w = (base[k : k + block, None, :] + part[None, :, :]).reshape(-1, z)
            w = w[w.sum(axis=1) <= s]
            pending.append(w[np.all(w <= hi, axis=1)])
        base = packing(np.vstack(pending))
        if not len(base):
            return base
    return base


# For some 41-leaf instances a tiny weighted lower bound avoids a large
# Cartesian product. The digits only propose weights, checked below.
PRICES = (
    "00000000100101101100001100000000",
    "00002121101000110010100202011020",
    "11100010110200000000021100002011",
)


def prune(t, blocks, caps):
    for word in PRICES:
        price = np.array(list(map(int, word)), dtype=np.int64)
        assert price.shape == (32,) and price.min() >= 0
        value = sum(int((grafts(t, m) @ price).min()) for m in blocks)
        caps = caps[caps @ price >= value]
    return caps


def exclude(s, i, j, m):
    """Every return gives a reason that all completions must have G > s."""

    t, u = L[i], R[j]
    rows = [(m >> (7 * h)) & 127 for h in range(6)]
    cols = [sum(((r >> k) & 1) << q for q, r in enumerate(rows)) for k in range(7)]
    a = int(u.lower[rows].sum())
    b = int(t.lower[cols].sum())
    P = np.abs(t.sign @ upper(np.array([m], dtype=np.uint64), t, u)[0] @ u.sign.T)
    g = pairing(P)
    if a + 2 * b + g > 32 * s:
        return 0
    x0 = sum(h.bit_count() // 2 for h in rows)
    v = np.minimum(s - x0 - P.max(axis=1), s - (P.sum(axis=1) + a + 31) // 32)
    # First enumerate the seven column grafts.
    Y = combinations_of(t, cols, v, (32 * s - g - a) // 2)
    if not len(Y):
        return 1
    # Each such sum gives a coordinate ceiling on the six row grafts.
    limits = []
    for k in range(0, len(Y), 8192):
        caps = s - (Y[k : k + 8192, :, None] + P).max(axis=1)
        limits.append(caps[caps.sum(axis=1) >= a])
    CX = packing(np.vstack(limits))
    if not len(CX):
        return 2
    if m.bit_count() == 41:
        CX = prune(u, rows, CX)
        if not len(CX):
            return 3
    # A single pool of X profiles suffices for all surviving ceilings.
    X = combinations_of(
        u, rows, CX.max(axis=0), min(int(CX.sum(axis=1).max()), 32 * s - g - 2 * b)
    )
    if not len(X):
        return 4
    for v in CX:
        if np.any(np.all(X <= v, axis=1)):
            raise AssertionError(("unexcluded", s, display((i, j, m))))
    return 5


def labels(t):
    if isinstance(t, int):
        return (t,)
    assert len(t) == 2
    return labels(t[0]) + labels(t[1])


def substitute(t, replacements):
    if isinstance(t, int):
        return replacements[t]
    return tuple(substitute(v, replacements) for v in t)


def newick(t):
    if isinstance(t, int):
        return str(t)
    return "(" + ",".join(map(newick, t)) + ")"


def layouts(t):
    if isinstance(t, int):
        return [(t,)]
    p, q = map(layouts, t)
    out = [v for a, b in product(p, q) for v in (a + b, b + a)]
    assert len(set(out)) == len(out) == 2 ** (len(labels(t)) - 1)
    return out


def positions(order):
    return {value: k for k, value in enumerate(order)}


def inversions(seq, rank):
    return sum(rank[i] > rank[j] for i, j in combinations(seq, 2))


def side(grafts, orders, bits):
    """Group all within-block choices for each opposite top order."""
    groups = [layouts(graft) for graft in grafts]
    result = []
    for order in orders:
        rank = positions(order)
        total = 0
        multiplicity = 1
        terms = 1
        choice = []
        for options in groups:
            scores = [inversions(x, rank) for x in options]
            best = min(scores)
            total += best
            multiplicity *= scores.count(best)
            choice.append(options[scores.index(best)])
            terms *= sum(1 << (bits * s) for s in scores)
        result.append((total, multiplicity, terms, choice))
    return result


def calculate(name, rows, cols, x, y, minimum, number):
    assert __debug__
    I, J = range(len(x)), range(len(y))
    assert len(x) == 6 and len(y) == 7
    assert sorted(labels(rows)) == list(I)
    assert sorted(labels(cols)) == list(J)
    edges = [(i, j) for i in I for j in sorted(labels(x[i]))]
    assert len(edges) == len(set(edges))
    assert edges == sorted((i, j) for j in J for i in labels(y[j]))
    n = len(edges)
    N = comb(n, 2)
    id_of = positions(edges)
    lookupX = [{j: id_of[i, j] for j in labels(x[i])} for i in I]
    lookupY = [{i: id_of[i, j] for i in labels(y[j])} for j in J]
    left = substitute(rows, [substitute(t, m) for t, m in zip(x, lookupX)])
    right = substitute(cols, [substitute(t, m) for t, m in zip(y, lookupY)])
    assert sorted(labels(left)) == sorted(labels(right)) == list(range(n))
    bits = 2 * n - 1
    ro, co = layouts(rows), layouts(cols)
    X = side(x, co, bits)
    Y = side(y, ro, bits)
    ans = N + 1
    ways = 0
    poly = 0
    top = 0
    outside = []
    for ri, r in enumerate(ro):
        uy, wy, py, chosenY = Y[ri]
        for ci, c in enumerate(co):
            ux, wx, px, chosenX = X[ci]
            order = positions(c)
            # Only count pairs from strictly different rows and columns.
            before = [0] * len(y)
            cross = 0
            for i in r:
                for k in labels(x[i]):
                    j = order[k]
                    cross += sum(before[j + 1 :])
                for j in labels(x[i]):
                    before[order[j]] += 1
            assert sum(before) == n
            score = cross + ux + uy
            poly += (px * py) << (bits * cross)
            if score < ans:
                ans = score
                ways = top = 0
                outside = []
                witness = (
                    tuple(id_of[i, j] for i in r for j in chosenX[i]),
                    tuple(id_of[i, j] for j in c for i in chosenY[j]),
                )
            if score == ans:
                ways += wx * wy
                top += 1
                outside.append((cross, ux, uy))
    mask = (1 << bits) - 1
    hist = [(poly >> (bits * k)) & mask for k in range(N + 1)]
    assert poly >> (bits * (N + 1)) == 0
    assert hist == hist[::-1] and sum(hist) == 1 << (2 * n - 2)
    assert ans == minimum and ways == number
    assert hist[ans] == ways and not any(hist[:ans])
    for t, p in zip((left, right), witness):
        # A leaf order is legal iff each subtree gives a single interval.
        rank = positions(p)
        assert sorted(p) == list(range(n))

        def check(u, rank=rank):
            z = [rank[v] for v in labels(u)]
            assert max(z) - min(z) + 1 == len(z)
            if not isinstance(u, int):
                check(u[0])
                check(u[1])

        check(t)
    assert inversions(witness[0], positions(witness[1])) == ans
    d = {
        "name": name,
        "n": n,
        "left": newick(left) + ";",
        "right": newick(right) + ";",
        "matching": [[u, u] for u in range(n)],
        "orders": witness,
        "minimum": ans,
        "minimizing_pairs": ways,
        "optimal_top_pairs": top,
        "breakdown": sorted(set(outside)),
        "histogram": hist[ans : N - ans + 1],
    }
    print(json.dumps(d, separators=(",", ":")))
    return n, ans


EXAMPLES = (
    (
        "37A",
        ((0, 1), ((2, 3), (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            (((6, 0), 3), ((4, 1), 2)),
            (((5, 1), 2), ((4, 0), 3)),
            (((6, 1), 2), (4, (3, 0))),
            (((5, 0), 3), ((4, 1), 2)),
            (((6, 0), 2), (4, (3, 1))),
            ((6, (3, 1)), ((5, (2, 0)), 4)),
        ),
        (
            (((5, 0), 3), ((4, 1), 2)),
            (((5, 1), 2), ((4, 0), 3)),
            (((5, 0), 2), ((4, 1), 3)),
            (((5, 0), 3), ((4, 1), 2)),
            ((5, (2, 1)), (4, (3, 0))),
            ((5, 1), 3),
            (((5, 0), 2), 4),
        ),
        292,
        11036672,
    ),
    (
        "38A",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            (((6, 1), 2), ((4, 0), 3)),
            (((6, 1), 2), ((4, 0), 3)),
            (((6, (2, 0)), 4), (5, (3, 1))),
            (((6, 0), 2), (4, (3, 1))),
            (((6, 0), 2), ((4, 1), 3)),
            ((((6, 1), 2), 4), (5, (3, 0))),
        ),
        (
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 1)), (4, 2)),
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 1)), (4, 2)),
            (5, 2),
            (((5, 0), (3, 1)), (4, 2)),
        ),
        311,
        3469312,
    ),
    (
        "38B",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            (((6, 1), 2), ((4, 0), 3)),
            (((5, 0), 2), (4, (3, 1))),
            ((6, (3, 0)), ((5, (2, 1)), 4)),
            (((6, 1), 2), ((4, 0), 3)),
            (((5, 0), 2), ((4, 1), 3)),
            (((6, 1), 3), ((5, (2, 0)), 4)),
        ),
        (
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 1)), (4, 2)),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 1), (4, 2)),
            ((5, 0), (3, 2)),
        ),
        311,
        4632576,
    ),
    (
        "38C",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            (((6, 1), 3), ((4, 0), 2)),
            (((5, 0), 3), ((4, 1), 2)),
            (((6, (3, 1)), 4), (5, (2, 0))),
            (((5, 0), 2), ((4, 1), 3)),
            (((6, 1), 2), ((4, 0), 3)),
            (((6, (2, 0)), 4), (5, (3, 1))),
        ),
        (
            ((5, 1), ((4, 2), (3, 0))),
            (((5, 1), (3, 0)), (4, 2)),
            ((5, 1), ((4, 0), (3, 2))),
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 2)), (4, 1)),
            ((5, 1), (3, 2)),
            ((5, 0), (4, 2)),
        ),
        311,
        2596864,
    ),
    (
        "38D",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            ((6, (3, 0)), ((5, (2, 1)), 4)),
            (((5, 1), 3), ((4, 0), 2)),
            ((6, (2, 1)), ((4, 0), 3)),
            (((5, 0), 3), ((4, 1), 2)),
            (((6, 0), 2), ((4, 1), 3)),
            (((6, 1), 2), (((5, 0), 3), 4)),
        ),
        (
            ((5, 2), ((4, 1), (3, 0))),
            (((5, 1), (3, 0)), (4, 2)),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 1), ((4, 0), (3, 2))),
            (((5, 0), (3, 2)), (4, 1)),
            ((5, 1), (3, 0)),
            ((5, 2), (4, 0)),
        ),
        311,
        2932736,
    ),
    (
        "38E",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            ((((6, 0), 3), 4), ((5, 1), 2)),
            (((5, 1), 3), ((4, 0), 2)),
            ((6, (3, 1)), (4, (2, 0))),
            (((6, 1), 2), (((5, 0), 3), 4)),
            (((5, 0), 2), ((4, 1), 3)),
            ((6, (2, 0)), ((4, 1), 3)),
        ),
        (
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 1), ((4, 0), (3, 2))),
            (((5, 0), (3, 1)), (4, 2)),
            (((5, 0), (3, 1)), (4, 2)),
            (((5, 0), (3, 2)), (4, 1)),
            ((4, 0), (3, 1)),
            ((5, 0), (3, 2)),
        ),
        311,
        16797696,
    ),
    (
        "38F",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, (1, 2)), (3, (4, (5, 6)))),
        (
            ((6, (3, 1)), ((5, 2), (4, 0))),
            ((6, 2), (5, (3, 0))),
            ((6, 2), ((5, 0), (4, (3, 1)))),
            (((6, (3, 1)), (4, 0)), (5, 2)),
            ((6, 0), (5, (3, 2))),
            (((6, 0), (4, (3, 2))), (5, 1)),
        ),
        (
            ((5, 1), ((4, 2), (3, 0))),
            ((5, 0), (3, 2)),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 0), (3, 2)),
            (((5, 0), (3, 1)), (4, 2)),
            (((5, 0), (3, 1)), (4, 2)),
        ),
        311,
        3973120,
    ),
    (
        "38G",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, (1, 2)), (3, (4, (5, 6)))),
        (
            ((6, 1), ((4, 0), (3, 2))),
            (((5, 0), (3, 2)), (4, 1)),
            ((6, 2), ((5, 0), ((4, 1), 3))),
            (((6, 0), (3, 2)), (4, 1)),
            (((5, 1), (3, 0)), (4, 2)),
            (((6, 1), (4, (3, 0))), (5, 2)),
        ),
        (
            (((5, 0), (3, 1)), (4, 2)),
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 1)), (4, 2)),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 1), (4, 2)),
            ((5, 0), (3, 2)),
        ),
        311,
        1376256,
    ),
    (
        "38H",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, (1, 2)), (3, (4, (5, 6)))),
        (
            (((6, 2), (3, 0)), (4, 1)),
            ((5, 1), ((4, 0), (3, 2))),
            (((6, 1), (4, (3, 0))), (5, 2)),
            (((5, 0), (3, 2)), (4, 1)),
            (((6, 0), (3, 1)), (4, 2)),
            ((6, 2), ((5, 0), ((4, 1), 3))),
        ),
        (
            (((5, 1), (3, 0)), (4, 2)),
            ((5, 1), ((4, 0), (3, 2))),
            (((5, 0), (3, 1)), (4, 2)),
            (((5, 0), (3, 2)), (4, 1)),
            (((5, 0), (3, 2)), (4, 1)),
            ((5, 1), (3, 2)),
            ((5, 0), (4, 2)),
        ),
        311,
        1219584,
    ),
    (
        "38I",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, (1, 2)), (3, (4, (5, 6)))),
        (
            ((6, 1), ((5, (3, 2)), (4, 0))),
            ((6, (3, 2)), (4, 1)),
            ((6, 2), ((5, (3, 0)), (4, 1))),
            (((6, 2), (4, 0)), (5, (3, 1))),
            ((6, 2), (4, (3, 1))),
            (((6, (3, 0)), (4, 2)), (5, 1)),
        ),
        (
            ((5, 0), (3, 2)),
            ((5, 2), ((4, 1), (3, 0))),
            ((5, 1), ((4, 2), (3, 0))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 0), (3, 2)),
            (((5, 0), (3, 1)), (4, 2)),
        ),
        311,
        4278272,
    ),
    (
        "38J",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, (1, 2)), (3, (4, (5, 6)))),
        (
            (((6, 2), 5), ((4, 0), (3, 1))),
            ((6, (3, 0)), (4, 2)),
            ((6, 2), ((5, (3, 1)), (4, 0))),
            (((6, 1), 4), ((5, 0), (3, 2))),
            ((6, (3, 0)), (4, 2)),
            (((6, 1), 3), ((5, 0), (4, 2))),
        ),
        (
            ((5, 2), ((4, 1), (3, 0))),
            ((5, 0), (3, 2)),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
            (((5, 1), (3, 0)), (4, 2)),
            ((5, 0), (3, 2)),
            ((5, 1), ((4, 0), (3, 2))),
        ),
        311,
        1970176,
    ),
    (
        "39A",
        ((0, 1), ((2, 3), (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            (((6, 0), 2), (4, (3, 1))),
            ((((6, 0), 3), 4), (5, (2, 1))),
            (((6, 0), 2), ((4, 1), 3)),
            ((((6, 0), 2), 4), (5, (3, 1))),
            (((6, 1), 2), ((4, 0), 3)),
            ((((6, 1), 2), 4), ((5, 0), 3)),
        ),
        (
            (((5, 0), 2), ((4, 1), 3)),
            (((5, 0), 2), ((4, 1), 3)),
            (((5, 0), 3), (4, (2, 1))),
            ((5, (3, 0)), (4, (2, 1))),
            (((5, 1), 2), (4, (3, 0))),
            (5, (3, 1)),
            (((5, 1), 2), (4, (3, 0))),
        ),
        329,
        2310144,
    ),
    (
        "40A",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            ((((6, 0), 2), 4), ((5, 1), 3)),
            (((6, 0), 2), ((4, 1), 3)),
            ((((6, 0), 3), 4), ((5, 1), 2)),
            (((6, 0), 3), (5, ((4, 1), 2))),
            (((6, 0), 2), ((4, 1), 3)),
            (((6, (2, 1)), 4), (5, (3, 0))),
        ),
        (
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
            (((5, 0), (3, 1)), (4, 2)),
            ((5, 0), (3, 2)),
            (((5, 1), (3, 0)), (4, 2)),
        ),
        347,
        11571200,
    ),
    (
        "41A",
        ((0, 1), ((2, 3), (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            (6, (((5, 1), 2), ((4, 0), 3))),
            ((((6, 1), 3), 4), ((5, 0), 2)),
            ((6, (2, 1)), ((4, 0), 3)),
            ((((6, 1), 2), 4), ((5, 0), 3)),
            (((6, 1), 3), (((5, 0), 2), 4)),
            ((((6, 0), 2), 4), ((5, 1), 3)),
        ),
        (
            ((5, (3, 1)), (4, (2, 0))),
            ((5, (3, 0)), (4, (2, 1))),
            ((5, (3, 0)), (4, (2, 1))),
            ((5, (2, 0)), (4, (3, 1))),
            ((5, (2, 0)), ((4, 1), 3)),
            ((5, 1), (4, (3, 0))),
            (((5, 1), 2), ((4, 0), 3)),
        ),
        363,
        139616256,
    ),
    (
        "42A",
        ((0, 1), ((2, 3), (4, 5))),
        ((0, 1), ((2, 3), (4, (5, 6)))),
        (
            ((6, (4, (3, 1))), (5, (2, 0))),
            ((6, (2, 0)), (5, (4, (3, 1)))),
            ((6, ((4, 1), 2)), ((5, 0), 3)),
            (((6, 1), 3), (5, ((4, 0), 2))),
            (((6, 1), 2), (5, ((4, 0), 3))),
            ((((6, 0), 2), 4), ((5, 1), 3)),
        ),
        (
            ((5, (3, 0)), (4, (2, 1))),
            ((5, (2, 1)), (4, (3, 0))),
            ((5, (2, 1)), (4, (3, 0))),
            ((5, (2, 0)), ((4, 1), 3)),
            (((5, 1), 3), ((4, 0), 2)),
            (((5, 1), 3), ((4, 0), 2)),
            (((5, 0), 2), ((4, 1), 3)),
        ),
        388,
        59768832,
    ),
    (
        "42B",
        ((0, 1), ((2, 3), (4, 5))),
        ((0, (1, 2)), (3, (4, (5, 6)))),
        (
            (((6, 2), (5, (3, 0))), (4, 1)),
            ((6, 2), ((5, 0), (4, (3, 1)))),
            (((6, (3, 1)), (4, 0)), (5, 2)),
            ((6, 1), ((5, 0), (4, (3, 2)))),
            (((6, (3, 2)), (4, 0)), (5, 1)),
            (((6, 0), (5, (3, 1))), (4, 2)),
        ),
        (
            ((5, (2, 1)), (4, (3, 0))),
            ((5, (2, 1)), (4, (3, 0))),
            ((5, (3, 1)), ((4, 0), 2)),
            ((5, (3, 1)), ((4, 0), 2)),
            ((5, (2, 0)), ((4, 1), 3)),
            (((5, 0), 3), ((4, 1), 2)),
            (((5, 0), 3), ((4, 1), 2)),
        ),
        388,
        22020096,
    ),
    (
        "42C",
        ((0, 1), ((2, 3), (4, 5))),
        ((0, (1, 2)), ((3, 4), (5, 6))),
        (
            (((6, 2), 3), ((5, 1), (4, 0))),
            (((6, 2), (3, 0)), (5, (4, 1))),
            ((((6, 0), 4), (5, 2)), (3, 1)),
            (((6, 1), (5, (3, 0))), (4, 2)),
            (((6, 1), 4), ((5, 0), (3, 2))),
            (((6, 1), (4, 0)), ((5, 2), 3)),
        ),
        (
            ((5, (2, 1)), (4, (3, 0))),
            ((5, (2, 0)), (4, (3, 1))),
            (((5, 1), 3), ((4, 0), 2)),
            (((5, 0), 3), ((4, 1), 2)),
            ((5, (2, 1)), (4, (3, 0))),
            (((5, 0), 2), (4, (3, 1))),
            (((5, 1), 3), ((4, 0), 2)),
        ),
        388,
        14942208,
    ),
)


def main():
    for size in (6, 7):
        print("upper shapes", size, shapes(size))
    verified = {}
    target = {}
    for example in EXAMPLES:
        name, t, u, x = example[:4]
        key = template(t, u, x)
        n, value = calculate(*example)
        assert key[2].bit_count() == n
        assert value == target.setdefault(n, value)
        assert key not in verified
        verified[key] = name
        print("attains", name, display(key), value)
    for n, count in zip(range(37, 43), (1, 10, 1, 1, 1, 3)):
        s = comb(n, 2) - 2 * target[n]
        known = {k for k in verified if k[2].bit_count() == n}
        assert len(known) == count
        found = {canonical(*key) for key in sift(n, s)}
        assert known <= found
        tally = [0] * 6
        for key in sorted(found):
            # An attaining example already proves feasibility at s.
            # In precisely these cases, exclude all strict improvements.
            reason = exclude(s - 2 if key in known else s, *key)
            tally[reason] += 1
        print(
            "proved",
            n,
            target[n],
            "templates",
            count,
            "tested",
            len(found),
            "reasons",
            tally,
            flush=True,
        )
    print(json.dumps({"interval": [str(target[39])] * 2}))


if __name__ == "__main__":
    main()

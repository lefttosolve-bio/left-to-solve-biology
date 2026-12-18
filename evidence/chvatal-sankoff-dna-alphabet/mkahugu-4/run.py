"""Integer certificates for the four-symbol Chvatal-Sankoff constant.
A controlled corner process below and a symmetric profile cover above.
Adapted from Smart-turtle (#1083, 4b1c3087), based on mrcoven94-4 (#634 at 2e7cd151b147556b85d1e4abd542f1b96f1b981a).
Rebalanced tie probabilities under the same verification rules.
See README for proofs and credit.
"""

import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"
import itertools
import json

import sys
import time
from fractions import Fraction

if not __debug__:
    raise SystemExit(1)

import numpy as np

H, K = 9, 2
F = 1 << H
U = np.uint32
L = np.uint64
T = time.monotonic_ns()


def log(*parts):
    print(
        "ms wall and CPU",
        (time.monotonic_ns() - T) // 10**6,
        time.process_time_ns() // 10**6,

        *parts,
        file=sys.stderr,
        flush=True,
    )


def check(condition):
    if not condition:
        raise ValueError("certificate error")


def encode(chars):
    x = 1
    for c in reversed(chars):
        x = x * 4 + c
    return x


def shape(chars):
    tags = {}
    return tuple(tags.setdefault(c, len(tags)) for c in chars)


def study():
    global shapeid, freq, features
    forms = {}
    freq = []
    shapeid = np.empty(4 ** (K + 1), np.uint8)
    for word in itertools.product(range(4), repeat=K + 1):
        kind = shape(word)
        if kind not in forms:
            forms[kind] = len(forms)
            freq.append(0)
        code = encode(word) % len(shapeid)
        shapeid[code] = forms[kind]
        freq[forms[kind]] += 1
    freq = np.array(freq, dtype=np.int64)
    features = list(forms)

    check(freq.tolist() == [4, 12, 12, 12, 24])


def build():
    global \
        cross, \
        prefix, \
        length, \
        pm, \
        transform, \
        order, \
        fuse, \
        common, \
        tail, \
        canon, \
        popcnt
    d, e = np.indices((F, F), dtype=U)
    cross = np.zeros_like(d)
    gain = 0
    for j in range(H - 1, -1, -1):
        drop = (d >> j) & 1
        value = drop | gain | ((e >> j) & 1)
        cross |= (value - gain) << j
        gain = value - drop
    cross |= gain << H

    perms = list(itertools.permutations(range(4)))
    seq = [p for j in range(5) for p in itertools.permutations(range(4), j)]

    def compact(p):
        return seq.index(tuple(dict.fromkeys(p)))

    fuse = np.array(
        [
            [perms.index(tuple(dict.fromkeys(a + b + perms[0]))) for b in seq]
            for a in seq
        ],
        np.uint8,
    )
    push = np.array([[compact((c,) + a) for a in seq] for c in range(4)], np.uint8)
    names = np.array([[p.index(c) for c in range(4)] for p in perms], U)
    bound = 2 << (2 * H)
    transform = np.zeros((24, bound), U)
    transform[:, 1] = 1
    order = np.zeros(bound, np.uint8)
    length = np.zeros(bound, U)
    pm = np.zeros((4, bound), U)
    for j in range(1, H + 1):
        v = np.arange(4**j, 2 * 4**j, dtype=U)
        length[v] = j
        order[v] = push[v & 3, order[v >> 2]]
        for c in range(4):
            pm[c, v] = 2 * pm[c, v >> 2] + ((v & 3) == c)
        for p in range(24):
            transform[p, v] = (transform[p, v >> 2] << 2) | names[p, v & 3]
    prefix = np.zeros(bound * 4, np.uint8)
    prefix[:bound] = np.array([sum(2**j for j in s) for s in seq], np.uint8)[order]
    v = np.arange(4 ** (H + 1), 2 * 4 ** (H + 1), dtype=U)
    prefix[v] = prefix[v >> 2] | (1 << (v & 3))

    common = np.zeros((H + 2, 2 * F), U)
    tail = np.zeros((H + 2, 2 * F), U)
    for n in range(K, H + 2):
        for i in range(2 * F):
            m = (i & -i).bit_length() - 1 if i else n
            common[n, i] = 4**m
            j = min(n, H)
            while j > K and i & (1 << (j - 1)):
                j -= 1
            tail[n, i] = j

    canon = transform[fuse[order, 0], np.arange(bound, dtype=U)]
    popcnt = np.array([i.bit_count() for i in range(F)], dtype=np.uint8)


def direct(x, d, y, e):
    t = fuse[order[x], order[y]]
    a = (transform[t, x] << H) | d
    b = (transform[t, y] << H) | e
    return (a.astype(L) << 32) | b


def key(x, d, y, e):
    return np.minimum(direct(x, d, y, e), direct(y, e, x, d))


def fast_key(x, d, y, e, cx=None, ox=None, cy=None, oy=None):
    """Bit-exact key() using 1D canon[] LUT and A1/A2 branch pruning."""
    if not len(x):
        return np.empty(0, dtype=L)
    if cx is None:
        cx = canon[x]
    if cy is None:
        cy = canon[y]
    a1 = (cx << U(H)) | d
    a2 = (cy << U(H)) | e
    if ox is None:
        ox = order[x]
    if oy is None:
        oy = order[y]
    swap = a2 < a1
    win_a = np.where(swap, a2, a1)
    src_o = np.where(swap, oy, ox)
    dst_o = np.where(swap, ox, oy)
    dst_w = np.where(swap, x, y)
    dst_e = np.where(swap, d, e)
    t = fuse[src_o, dst_o]
    win_b = (transform[t, dst_w] << U(H)) | dst_e
    ties = np.flatnonzero(a1 == a2)
    if len(ties):
        t2 = fuse[oy[ties], ox[ties]]
        b2 = (transform[t2, x[ties]] << U(H)) | d[ties]
        win_b[ties] = np.minimum(win_b[ties], b2)
    out = win_a.astype(L)
    out <<= L(32)
    out |= win_b
    return out


def split(k):
    x, y = (k >> 32).astype(U), k.astype(U)
    return x >> H, x & (F - 1), y >> H, y & (F - 1)


def occupied(x, d, a):
    m = common[a, d]
    return prefix[(x & (m - 1)) | m]


def restrict(x, d, a):
    m = 1 << (2 * a)
    return (x & (m - 1)) | m, d & ((1 << a) - 1)


def seed():
    chars = np.arange(4**K, 2 * 4**K, dtype=U)
    bits = np.arange(2**K, dtype=U)
    k = np.unique(key(*np.ix_(chars, bits, chars, bits)))
    x, d, y, e = split(k)
    ok = ((d & e & 1) == 0) | ((x & 3) == (y & 3))
    ok &= (occupied(x, d, K) | occupied(y, e, K)) != 15
    return k[ok].copy()


def outgoing(states):
    """Full single costs 0..4, halves 15..19, match pairs 30..54, absent 255."""
    x, d, y, e = split(states)
    a, b = length[x], length[y]
    for c in range(4):
        i, j = (x << 2) | c, (y << 2) | c
        p, q = cross[d, pm[c, x]], cross[e, pm[c, y]]
        u, v = shapeid[i % (4 ** (K + 1))], shapeid[j % (4 ** (K + 1))]
        for op in range(3):
            if op == 0:
                live = q < F
                X, D, Y, E = i, d << 1, y, q
                cat = u + np.uint8(15) * ((q & 1) == 0)
            elif op == 1:
                live = p < F
                X, D, Y, E = x, p, j, e << 1
                cat = v + np.uint8(15) * ((p & 1) == 0)
            else:
                live = (p | q) < F
                X, D, Y, E = i, 2 * p + 1, j, 2 * q + 1
                cat = (np.uint16(30) + np.uint16(5) * u + v).astype(np.uint8)
            A, B = a + (op != 1), b + (op != 0)
            if op != 2:
                live &= (occupied(X, D, A) | occupied(Y, E, B)) != 15
            r = np.flatnonzero(live)
            yield c * 3 + op, r, cat[r], (X[r], D[r], A[r], Y[r], E[r], B[r])


def primary(raw):
    x, d, a, y, e, b = raw
    return fast_key(*restrict(x, d, tail[a, d]), *restrict(y, e, tail[b, e]))


class Table:
    def __init__(self, keys):
        n = self.n = len(keys)
        self.array = np.r_[keys, L(0)] if keys.base is None else keys.base
        check(
            self.array.shape == (n + 1,)
            and self.array[-1] == 0
            and np.array_equal(self.array[:n], keys)
        )
        size = 2 ** max(1, 5 * n // 2).bit_length()
        self.power = 65 - size.bit_length()
        self.mask = size - 1
        self.slots = s = np.full(size, n, np.int32)
        ids = np.arange(n, dtype=np.int32)
        idx = self.hash(keys)
        while len(ids):
            elig = s[idx] == n
            s[idx[elig]] = ids[elig]
            pending = s[idx] != ids
            idx, ids = (idx[pending] + 1) & self.mask, ids[pending]

    def hash(self, k):
        # The unsigned product wraps by design, only for hash placement.
        return ((k * L(0x9E3779B97F4A7C15)) >> L(self.power)).astype(np.int32)

    def find(self, k):
        idx = self.hash(k)
        r = self.slots[idx]
        m = np.flatnonzero((r != self.n) & (self.array[r] != k))
        idx = idx[m]
        while len(m):
            idx = (idx + 1) & self.mask
            v = self.slots[idx]
            r[m] = v
            keep = (v != self.n) & (self.array[v] != k[m])
            idx, m = idx[keep], m[keep]
        return r


def reduce_keys(keys, table, t):
    z = np.flatnonzero(t == table.n)
    while len(z):
        x, d, y, e = split(keys[z])
        a, b = length[x], length[y]
        check(np.all((a > K) | (b > K)))
        take = (b <= K) | ((a > K) & (a + 2 * popcnt[d] >= b + 2 * popcnt[e]))
        k = fast_key(
            *restrict(x, d, tail[a - take, d]),
            *restrict(y, e, tail[b - (~take), e]),
        )
        t[z] = res = table.find(k)
        keep = res == table.n
        z = z[keep]
        if len(z):
            keys[z] = k[keep]
    return t


def make_graph(keys, table=None):
    collecting = table is None
    escapes = []
    n = len(keys)
    if table is None:
        table = Table(keys)
        raw_keys = np.empty(12 * n, L)
        slots = np.empty(12 * n, np.int32)
        count = 0
    dest = np.full((n, 12), n, np.int32)
    mark = np.full((n, 12), 255, np.uint8)

    if not collecting:
        escapes = np.zeros(n, np.uint16)
    for i in range(0, n, 32768):
        for col, r, cat, raw in outgoing(keys[i : i + 32768]):
            k = primary(raw)
            t = table.find(k)
            miss = np.flatnonzero(t == n)
            if collecting:
                end = count + len(miss)
                raw_keys[count:end] = k[miss]
                slots[count:end] = (i + r[miss]) * 12 + col
                count = end
            else:
                escapes[i + r[miss]] |= 1 << col
            dest[i + r, col] = reduce_keys(k, table, t)
            mark[i + r, col] = cat
    if collecting:
        escapes = [
            (raw_keys[j : min(count, j + 131072)], slots[j : min(count, j + 131072)])
            for j in range(0, count, 131072)
        ]
    return dest, mark, escapes


base = [18937073, 16731275, 16809111, 16731275, 15922344]
D = 10**9


def rates():
    p = np.zeros(256, np.int64)
    p[:5] = [x * 10 for x in base]
    p[15:20] = p[:5] // 2
    p[30:55] = [-(-x * y * 339841 // 10**12) for x in base for y in base]
    return p


def growpower(d, c, root, steps, old):
    n = len(d)
    wt = ((rates() + 500) // 1000).astype(np.int64)
    v = np.full(n + 1, 10**8, np.int64)
    v[-1] = 0
    u = np.zeros_like(v)
    if old is None:
        u[root] = 10**11
    else:
        u[: len(old) - 1] = old[:-1]
        steps = 7
    for _ in range(steps):
        check(0 <= int(u.min()) and int(u.sum()) < 3 * 10**12)
        check(0 <= int(v.min()) and int(v.max()) < 10**11)
        w = np.zeros_like(v)
        z = np.zeros_like(v)
        for i in range(0, n, 32768):
            sl = slice(i, min(i + 32768, n))
            a = wt[c[sl]]
            w[sl] = np.einsum("ij,ij->i", v[d[sl]], a) // 10**6
            np.add.at(z, d[sl].ravel(), (u[sl, None] * a).ravel())
        z //= 10**6
        z[-1] = 0
        v, u = w, z
    return u, v


def price(x, d, y, e):
    a, b = length[x], length[y]
    occ = occupied(y, e, b)
    r = np.zeros(len(x), U)
    for j in range(2, 9):
        q = np.flatnonzero((a > j) & ((d & (1 << j)) == 0))
        if not len(q):
            break
        c = (x[q] >> (2 * j)) & 3
        cm = pm[c, x[q]] & ((1 << j) - 1)
        cost = (
            P[0] * popcnt[d[q] & ((1 << j) - 1)].astype(U)
            + P[1] * (j + 1)
            + P[2] * popcnt[cm]
            + P[3] * ((occ[q] >> c) & 1)
            + P[4] * popcnt[cm & ~d[q]]
        )
        cost = cost.astype(np.int32) - P[6] * (a[q].astype(np.int32) - 1 - j)
        r[q] = np.maximum(r[q], cost)
    return r


P = [24, 4, 5, 10, 20, 4, 5]
tab = np.array([round(Fraction(10**6 * 20**i, 21**i)) for i in range(512)], np.int64)


def penalty(k):
    x, d, y, e = split(k)
    p = price(x, d, y, e)
    q = price(y, e, x, d)
    r = np.maximum(p, q) + np.minimum(p, q) // 5

    return tab[r]


def enlarge(keys, graph_arrays, u, v, esc, want):
    d, c = graph_arrays
    graph_arrays.clear()
    wt = rates() // 10000
    check(int(u.max()) < 10**12 and int(v.max()) < 10**9 and int(wt.max()) < 20000)
    B = max(1, len(keys) // 400000)
    capacity = sum(len(k) for k, _ in esc) * 11 // (10 * B) + 16384
    lists = [(np.empty(capacity, L), np.empty(capacity, np.int64)) for _ in range(B)]
    used = [0] * B
    for rowid, (k, j) in enumerate(esc):
        esc[rowid] = None
        g = ((u[j // 12] * wt[c.ravel()[j]]) // 1000) * (v[d.ravel()[j]] // 10000)
        part = (k * L(0x9E3779B97F4A7C15) >> L(40)) % B
        for i in range(B):
            r = np.flatnonzero(part == i)
            a = used[i]
            used[i] += len(r)
            lists[i][0][a : used[i]] = k[r]
            lists[i][1][a : used[i]] = g[r]
    esc.clear()
    del k, j, g, r, part, d, c
    out = []
    for i, row in enumerate(lists):
        k, g = (ar[: used[i]] for ar in row)
        lists[i] = None
        o = k.argsort(kind="stable")
        k = k[o]
        cuts = np.r_[0, np.flatnonzero(k[1:] != k[:-1]) + 1]
        check(len(g) < 2**28 and int((g >> 28).sum()) < 2**34)
        g = np.add.reduceat(g[o], cuts)
        check(0 <= int(g.min()) and int(g.max()) < 2 * 10**17)
        k = k[cuts]
        del o, cuts
        for j in range(0, len(k), 262144):
            sl = slice(j, j + 262144)
            factor = penalty(k[sl])
            if int(g[sl].max()) > 9 * 10**16:
                check(int(np.max((g[sl] // 10000).astype(object) * factor)) < 2**63)
            g[sl] = (g[sl] // 10000) * factor
        t = min(len(k), want * 11 // (10 * B))
        q = np.argpartition(-g, t - 1)[:t]
        out.append((k[q], g[q]))
    k, g = map(np.concatenate, zip(*out))
    del out
    n = min(want, np.count_nonzero(g))
    sel = np.argpartition(-g, n - 1)[:n]
    result = np.empty(len(keys) + n + 1, L)
    result[: len(keys)] = keys
    result[len(keys) : -1] = k[sel]
    result[-1] = 0
    return result[:-1]


def growth(n, ratio):
    keys = seed()
    root = int(
        np.flatnonzero(keys == direct(np.array([16], U), 3, np.array([16], U), 3)[0])[0]
    )
    prior = None
    while len(keys) < n:
        d, c, es = make_graph(keys)
        u, v = growpower(d, c, root, 15, prior)
        if len(keys) > 50000:
            prior = u
        want = min(n - len(keys), len(keys) * ratio // 100)
        if len(keys) > n // 4:
            want = n - len(keys)

        old_size = len(keys)
        graph_arrays = [d, c]
        del d, c
        keys = enlarge(keys, graph_arrays, u, v, es, want)
        check(len(keys) > old_size)
        del es
        log("grown", len(keys), u.max(), v.max())
    return keys


def alternatives(x, d, a, y, e, b, db):
    r = np.flatnonzero(a > 2)
    xx, dd = restrict(x[r], d[r], tail[a[r] - 1, d[r]])
    t = db.find(fast_key(xx, dd, y[r], e[r]))
    s = np.flatnonzero(t != db.n)
    yield r[s], t[s]
    u = r[t == db.n]
    l = tail[a[u] - 1, d[u]]
    if len(u):
        g = np.flatnonzero(l > 2)

        u = u[g]
        l = tail[l[g] - 1, d[u]]
        xx, dd = restrict(x[u], d[u], l)
        t = db.find(fast_key(xx, dd, y[u], e[u]))
        s = np.flatnonzero(t != db.n)
        yield u[s], t[s]
    for j in range(2, H - 1):
        r = r[a[r] > j + 1]
        if not len(r):
            break
        f = 1 << j
        # omit j, coalescing its drop with j+1
        q = r[((d[r] & (3 * f)) != 3 * f) & ((a[r] != j + 2) | ((d[r] & f) == 0))]
        xx = x[q]
        dd = d[q]
        xx = (xx & (f * f - 1)) | ((xx >> 2) & U(2**32 - f * f))
        dd = (dd & (2 * f - 1)) | ((dd >> 1) & U(2**32 - f))
        t = db.find(fast_key(xx, dd, y[q], e[q]))
        s = np.flatnonzero(t != db.n)
        yield q[s], t[s]


def pack(r, t):
    # Lists are in strictly increasing row order in a 32768-row batch.
    # 8 high bits for row differences, 24 low bits for a target index.

    gap = np.empty(len(r), np.int32)
    gap[0] = r[0]
    gap[1:] = r[1:] - r[:-1]
    check(len(r) == len(t) and t.dtype == np.int32 and gap.min() >= 0)
    check(int(r[-1])<32768 and np.all(gap[1:]>0) and int(t.min())>=0 and int(t.max())<2**24)
    if gap.max() < 256:
        return (gap.view(U) << 24) | t.view(U)
    return r.astype(np.uint16), t


def unpack(data):
    if isinstance(data, tuple):
        return data
    return np.cumsum(data.view(U) >> 24, dtype=np.int32), (data & 16777215).view(
        np.int32
    )


def replay(states, mask):
    for col in range(12):
        r = np.flatnonzero(mask & (1 << col))
        if not len(r):
            continue
        c, op = divmod(col, 3)
        x, d, y, e = split(states[r])
        a, b = length[x], length[y]
        if op != 0:
            d = cross[d, pm[c, x]]
        if op != 1:
            e = cross[e, pm[c, y]]
        if op != 1:
            x, d, a = 4 * x + c, d * 2 + (op == 2), a + 1
        if op != 0:
            y, e, b = 4 * y + c, e * 2 + (op == 2), b + 1
        a, b = tail[a, d], tail[b, e]
        x, d = restrict(x, d, a)
        y, e = restrict(y, e, b)
        yield col, r, x, d, a, y, e, b


def graph(keys):
    n = len(keys)
    check(n < 2**24)
    check(np.any(keys == L((8195 << 32) | 8195)))
    db = Table(keys)
    dest, mark, misses = make_graph(keys, db)
    log("initial graph")
    hint = np.full(n + 1, 10**8, np.int32)
    hint[-1] = 0
    p = rates()
    for _ in range(7):
        w = np.zeros_like(hint)
        for i in range(0, n, 32768):
            sl = slice(i, min(i + 32768, n))
            w[sl] = np.einsum("ij,ij->i", p[mark[sl]], hint[dest[sl]]) // 10**9
        check(0 <= int(w.min()) and int(w.max()) < 10**9)
        hint = w

    hint[-1] = 2**30
    del w
    # Keep price classes in the high byte only during the projection search.
    for i in range(0, n, 32768):
        sl = slice(i, i + 32768)
        dest[sl].view(U)[:] |= mark[sl].astype(U) << 24
    del mark
    log("hints")
    opts = []
    extra = []
    for i in range(0, n, 32768):
        if i % 1048576 == 0:
            log("graph", i)
        x, d, y, e = split(keys[i : i + 32768])
        for X, D, Y, E in ((x, d, y, e), (y, e, x, d)):
            for rows, z in alternatives(X, D, length[X], Y, E, length[Y], db):
                if len(z):
                    keep = hint[z] <= hint[i:][rows] + hint[i:][rows] // tol
                    if np.any(keep):
                        extra.append((i, pack(rows[keep], z[keep])))
        for col, rows, x, d, a, y, e, b in replay(
            keys[i : i + 32768], misses[i : i + 32768]
        ):
            best = dest[i + rows, col] & 16777215
            active = rows
            temp = []
            for X, D, A, Y, E, B in ((x, d, a, y, e, b), (y, e, b, x, d, a)):
                for rows, z in alternatives(X, D, A, Y, E, B, db):
                    if not len(rows):
                        continue
                    old = best[rows]
                    yes = hint[z] < hint[old]
                    best[rows[yes]] = z[yes]
                    other = np.where(yes, old, z)
                    temp.append((rows, other))
            bestcost = hint[best]
            limit = bestcost + bestcost // tol
            for rows, z in temp:
                ok = (hint[z] <= limit[rows]) & (z != best[rows])
                if np.any(ok):
                    opts.append((i, col, pack(active[rows[ok]], z[ok])))
            dest[i + active, col] = (dest[i + active, col] & np.int32(-16777216)) | best
    log("options ready")
    hint[-1] = 0
    return dest, opts, extra, hint


"""Strict decimal-grid LCS upper bounds. Uses integer and rational arithmetic only."""
from fractions import Fraction
from operator import index


def _log_piece(x):
    # 1 <= x <= 2, so 0 <= z <= 1/3. Sum 24 positive terms of
    # 2 atanh(z), bounding all omitted denominators below by 49.
    z = (x - 1) / (x + 1)
    z2 = z*z
    term = 2*z
    lower = Fraction(0)
    for j in range(24):
        lower += term / (2*j + 1)
        term *= z2
    return lower, lower + term / (49*(1-z2))


def _log_bounds(x):
    if x < 1:
        raise ValueError("log argument below one")
    k = 0
    while x > 2:
        x /= 2
        k += 1
    lo, hi = _log_piece(x)
    l2, u2 = _log_piece(Fraction(2))
    return lo + k*l2, hi + k*u2


def upper_scalar(R, base):
    """Given strict integer row bound R at scale 1e9 and five prices at
    scale 1e8, return a strict rational upper bound at resolution 1e-10.
    """
    R = index(R)
    if R <= 0:
        raise ValueError("positive row bound required")
    h = Fraction(10**9, R)
    A = Fraction(339841, 100000) / h
    c = [h * Fraction(index(x), 10**8) for x in base]
    if len(c) != 5 or min(c) <= 0 or 4*max(c) > 1 or A <= 1:
        raise ValueError("invalid price vector or tilt")
    # -log(P) = sum f_i log(1/(4 c_i)), with all terms nonnegative.
    la, _ = _log_bounds(A)
    up = sum(f*_log_bounds(1/(4*x))[1]
             for f,x in zip((1,3,3,3,6),c))
    grid = 10**10
    answer = Fraction((grid*up)//(8*la) + 1, grid)
    if 8*answer*la <= up:
        raise ArithmeticError("strict comparison failed")
    return answer




# Four labels in deletion order: latest two of the deleted arm, then
# latest two of the other arm. Classes are sorted restricted growth strings.
FORMS = sorted({shape(t) for t in itertools.product(range(4), repeat=4)})
FLIP = [FORMS.index(shape(t[2:]+t[:2])) for t in FORMS]
QUAD = np.array([FORMS.index(shape([(k >> j)&3 for j in (0,2,4,6)]))
                 for k in range(256)],dtype=np.uint8)
BIASES = [490,-10,0,185]


def split_prob():
    prob = [Fraction(1,2)]*len(FORMS)
    for z, delta in zip([1,2,4,10],BIASES):
        prob[z] += Fraction(delta,1000)
        prob[FLIP[z]] -= Fraction(delta,1000)
    return prob


def biased_rates():
    price = rates()
    for z,prob in enumerate(split_prob()):
        for j,b in enumerate(base):
            p = prob*Fraction(b,10**8)*D
            price[60+5*z+j] = -(-p.numerator//p.denominator)
    return price


def adjust(keys,mark):
    check(H==9 and K==2 and len(FORMS)==15)
    for i in range(0,len(mark),32768):
        sl=slice(i,i+32768)
        x,d,y,e=split(keys[sl])
        for col in range(12):
            letter, op=divmod(col,3)
            if op==2:
                continue
            a,b,drop=(x,y,e) if op==0 else (y,x,d)
            z=QUAD[letter+4*(a&3)+16*(b&15)]
            v=mark[sl,col]
            idx=(v>=15)&(v<20)
            # Validate every live single against the original profiles.
            hit=cross[drop,pm[letter,b]]
            kind=shapeid[letter+4*(a&15)]
            check(np.all((v==255)|((hit<F)&(v==kind+15*((hit&1)==0)))))
            v[idx]+=45+5*z[idx]
    return mark


def check_bias():
    prob=split_prob()
    for z,q in enumerate(prob):
        check(0<q<1 and q+prob[FLIP[z]]==1)
    for a,b,c,d in itertools.product(range(4),repeat=4):
        code=a+4*b+16*c+64*d
        z=int(QUAD[code])
        check(FORMS[z]==shape((a,b,c,d)))
        check(prob[z]+prob[QUAD[c+4*d+16*a+64*b]]==1)
        for perm in itertools.permutations(range(4)):
            check(QUAD[perm[a]+4*perm[b]+16*perm[c]+64*perm[d]]==z)
    for n in range(K,H+2):
        for mask in range(1<<n):
            check(K<=int(tail[n,mask])<=min(n,H))
            for j in range(K,n-1):
                if (mask>>j)&3==3:
                    continue
                bit=1<<j
                merged=(mask&(2*bit-1))|((mask>>1)&-bit)
                cum=0
                for i in range(n):
                    cum+=(mask>>i)&1
                    if i!=j:
                        length_now=i+1-int(i>j)
                        check((merged&((1<<length_now)-1)).bit_count()==cum)


def polish(d,mark,v,price,steps):
    n = len(d)
    cap = 2**31
    check(12*int(price.max())*cap < 2**63)
    check(v[-1] == 0 and v[:-1].min() > 0)
    v = v.astype(np.int64) * (1900000000//int(v.max()))
    for step in range(1,steps+1):
        check(v.min() == 0 and v.max() <= cap)
        w = np.zeros_like(v)
        worst = 0
        for i in range(0,n,32768):
            sl = slice(i,min(i+32768,n))
            total = np.einsum('ij,ij->i',price[mark[sl]],v[d[sl]])
            w[sl] = total // D
            if step%4 == 0:
                worst = max(worst,1+int((total//v[sl]).max()))
        check(w[:-1].min() > 0 and w.max() <= cap)
        if step%4 == 0:
            log('step',step,'strict row cap',worst)
            if step <= steps-12:
                w += 2*(w-v)
        v=w
    return v



def solve(pair):
    # The iteration only proposes a vector. Changes of edges must remain legal.
    d, opts, extra, v = graph(pair)
    n = len(d)
    c = np.empty(d.shape, np.uint8)
    for i in range(0, n, 32768):
        sl = slice(i, i + 32768)
        c[sl] = d[sl].view(U) >> 24
        d[sl] &= 16777215
    p = rates()
    check(v.dtype == np.int32)
    proj = np.arange(n + 1, dtype=np.int32)
    for it in range(30):
        check(0 <= int(v.min()) and int(v.max()) < 10**9)
        w = np.zeros_like(v)
        if it < 8:
            lookup = v[proj]
        else:
            lookup = v
        for i in range(0, n, 32768):
            sl = slice(i, min(i + 32768, n))
            w[sl] = np.einsum("ij,ij->i", p[c[sl]], lookup[d[sl]]) // D
        del lookup
        if it == 29:
            log(
                "it",
                it,
                int((w[:-1].astype(np.int64) * D // v[:-1]).min()),
                int((w[:-1].astype(np.int64) * D // v[:-1]).max()),
                w.max(),
            )
        if it in (13, 17, 21):
            check(
                0 <= int(w.min())
                and int(w.max()) < 500000000
                and int(v.max()) < 500000000
            )
            w += 3 * (w - v)
        v = w
        if it in (0, 4, 7):
            proj = np.arange(n + 1, dtype=np.int32)
            for i, data in extra:
                r, t = unpack(data)
                old = proj[i:][r]
                z = v[t] < v[old]
                proj[i:][r[z]] = t[z]
            proj = proj[proj[proj]]
            cost = v[proj]
            for i, col, data in opts:
                r, t = unpack(data)
                view = d[i:, col]
                old = view[r]
                z = cost[t] < cost[old]
                view[r[z]] = t[z]
                if isinstance(data, tuple):
                    t[z] = old[z]
                else:
                    data[z] = (data[z] & U(0xFF000000)) | old[z].view(U)
            del cost
            if it == 7:
                del opts, extra
                for j in range(0, n, 65536):
                    d[j : j + 65536] = proj[d[j : j + 65536]]

    check_bias()
    adjust(pair,c)
    del pair,proj
    v = polish(d,c,v,biased_rates(),44)
    return certify(d,c,v,HI)


def certify(dest, mark, vec, hi):
    """Exact acceptance. No assumptions about the vector iteration."""
    n = len(dest)
    check(dest.shape == mark.shape == (n, 12))
    check(0 <= dest.min() and dest.max() <= n)
    check(vec.dtype == np.int64 and vec.shape == (n + 1,) and vec[n] == 0)
    cap = 2**31
    check(0 < int(vec[:-1].min()) and int(vec.max()) <= cap)
    price = biased_rates()
    b = [Fraction(i, 10**8) for i in base]
    tilt = Fraction(339841, 100000)
    exact = [Fraction(0)] * 256
    exact[:5] = b
    exact[15:20] = [x / 2 for x in b]
    for z,q in enumerate(split_prob()):
        exact[60+5*z:65+5*z] = [q*x for x in b]
    exact[30:55] = [tilt * x * y for x in b for y in b]
    check(
        list(map(int, price)) == [-(-x.numerator * D // x.denominator) for x in exact]
    )
    check(12 * int(price.max()) * cap < 2**63)
    ratio = 0
    slack = 2**63
    for i in range(0, n, 32768):
        sl = slice(i, min(i + 32768, n))
        a = vec[sl]
        check(np.array_equal(dest[sl] == n, mark[sl] == 255))
        total = (price[mark[sl]] * vec[dest[sl]]).sum(axis=1, dtype=np.int64)
        batch = 1 + int((total // a).max())
        check(batch * cap < 2**63)
        slack = min(slack, int((batch * a - total).min()))
        ratio = max(ratio, batch)
    log("row multiplier", ratio, "minimum batch slack", slack)
    check(slack > 0)
    h = Fraction(D, ratio)
    A = tilt / h
    c = [h * x for x in b]
    check(A > 1 and min(c) > 0 and 4 * max(c) <= 1)
    value = upper_scalar(ratio,base)
    log('certified upper',str(value))
    check(LO < value <= hi < Fraction(6728105837,10**10))
    return value

LO = Fraction(309, 500)


def lower_primary(x, d, a, y, e, b):
    return key(*restrict(x, d, tail[a, d]), *restrict(y, e, tail[b, e]))


def dist(keys):
    x, d, y, e = split(keys)
    return length[x].astype(np.int32) - popcnt[d], length[y].astype(np.int32) - popcnt[
        e
    ]


def move(keys):
    x, d, y, e = split(keys)
    a, b = dist(keys)
    go = a > b
    xx, yy = np.where(go, y, x), np.where(go, x, y)
    dd, ee = np.where(go, e, d), np.where(go, d, e)
    c = np.arange(4, dtype=U)[None, :]
    f = cross[ee[:, None], pm[c, yy[:, None]]]
    r = f >> H
    return lower_primary(
        4 * xx[:, None] + c,
        2 * dd[:, None] + r,
        length[xx[:, None]] + 1,
        np.broadcast_to(yy[:, None], f.shape),
        f & (F - 1),
        np.broadcast_to(length[yy[:, None]], f.shape),
    ), r


def lower_keys(n):
    root = key(np.ones(1, U), np.zeros(1, U), np.ones(1, U), np.zeros(1, U))
    keys = root
    mass = np.array([10**14], np.int64)
    for it in range(16):
        if len(keys) > 300000:
            p = np.argpartition(-mass, 299999)[:300000]
            mass = mass[p]
            keys = keys[p]
        k = np.empty(len(keys) * 5, L)
        k[4 * len(keys) :] = keys
        for i in range(0, len(keys), 65536):
            z = keys[i : i + 65536]
            k[i * 4 : (i + len(z)) * 4] = move(z)[0].ravel()
        # merge like terms
        order = k.argsort(kind="stable")
        k = k[order]
        cuts = np.r_[0, np.flatnonzero(k[1:] != k[:-1]) + 1]
        keys = k[cuts]
        mass = np.add.reduceat(np.r_[np.repeat(mass, 4), mass][order], cuts) >> 2
        del order, cuts, k

        if it >= 15:
            _, a, _, b = split(keys)
            # penalize drops
            penalty = 2 * (popcnt[a] + popcnt[b])
            mass = mass >> (penalty.astype(np.int32))

            p = np.argpartition(-mass, min(n, len(mass)) - 1)[:n]
            return np.unique(np.r_[root, keys[p]])


def opts(x, d, y, e, db):
    a = length[x]
    for j in range(H):
        r = np.flatnonzero((a > j) & ((d & (3 << j)) != (3 << j)))
        if not len(r):
            continue
        f = 1 << j
        xx = x[r]
        dd = d[r]
        xx = (xx & (f * f - 1)) | ((xx >> 2) & U(2**32 - f * f))
        dd = (dd & (2 * f - 1)) | ((dd >> 1) & U(2**32 - f))
        xx, dd = restrict(xx, dd, tail[a[r] - 1, dd])
        t = db.find(key(xx, dd, y[r], e[r]))
        g = t != db.n
        yield r[g], t[g]


def compute(keys):
    n = len(keys)
    check(int(keys[0]) == ((F << 32) | F))
    db = Table(keys)
    d = np.empty((n, 8), np.int32)
    gain = np.empty((n, 2), np.int32)
    optslist = []
    for i in range(0, n, 16384):
        sl = slice(i, i + 16384)
        x, a, y, b = split(keys[sl])
        for j, (xx, dd, yy, ee) in enumerate(((x, a, y, b), (y, b, x, a))):
            c = np.arange(4, dtype=U)[None, :]
            f = cross[ee[:, None], pm[c, yy[:, None]]]
            r = f >> H
            k = lower_primary(
                4 * xx[:, None] + c,
                2 * dd[:, None] + r,
                length[xx[:, None]] + 1,
                np.broadcast_to(yy[:, None], f.shape),
                f & (F - 1),
                np.broadcast_to(length[yy[:, None]], f.shape),
            ).ravel()
            gain[sl, j] = r.sum(1)
            t = db.find(k)
            miss = np.flatnonzero(t == n)
            X, A, Y, B = split(k[miss])
            for inp in ((X, A, Y, B), (Y, B, X, A)):
                for rows, z in opts(*inp, db):
                    if len(z):
                        optslist.append((i, j, miss[rows].astype(np.uint16), z))
            while len(miss):
                X, A, Y, B = split(k[miss])
                la, lb = length[X], length[Y]
                take = la + 2 * popcnt[A] >= lb + 2 * popcnt[B]
                check(np.all((la + lb) > 0))
                z = fast_key(
                    *restrict(X, A, tail[la - take, A]),
                    *restrict(Y, B, tail[lb - (~take), B]),
                )
                k[miss] = z
                t[miss] = q = db.find(z)
                miss = miss[q == n]
            d[sl, 4 * j : 4 * j + 4] = t.reshape(-1, 4)
    log("built", n, sum(len(z) for _, _, r, z in optslist))
    del db, keys
    unit = 10**7
    val = np.zeros(n, np.int32)
    gain *= 2 * unit
    d = d.reshape(n, 2, 4)
    for it in range(46):
        if it in [4, 9, 15]:
            for i, j, r, z in optslist:
                view = d[i : i + 16384, j, :]
                old = view.flat[r]
                ok = val[z] > val[old]
                view.flat[r[ok]] = z[ok]
                z[ok] = old[ok]
            if it == 15:
                optslist.clear()
        check(int(val.min()) >= -300000000 and int(val.max()) <= 300000000)
        w = (
            gain + val[d[:, :, 0]] + val[d[:, :, 1]] + val[d[:, :, 2]] + val[d[:, :, 3]]
        ) >> 2
        w = np.maximum(w[:, 0], w[:, 1])
        delta = w - val
        if it % 10 == 9 or it == 45:
            log("lower", it, delta.min(), delta.max())
        if it == 45:
            check(d.min() >= 0 and d.max() < n)
            check(int(gain.min()) >= 0 and int(gain.max()) <= 8 * unit)
            check(int(delta.min()) * LO.denominator >= unit * LO.numerator)
        val = w - w[0]


def lower():
    global H, F, K
    H, K = 7, 0
    F = 1 << H
    build()
    compute(lower_keys(990000))
    H, K = 9, 2
    F = 1 << H


def local_checks():
    # Possible unit cells relative to the diagonal predecessor.
    for north, west, same in itertools.product((0, 1), repeat=3):
        top = max(north, west, same)
        options = (top == north) + (top == west)
        if not options:
            check(north == west == 0 and same == 1)
        else:
            for first, other in ((north, west), (west, north)):
                if first == top:
                    for lower in range(-1, other + 1):
                        # A lower bound reaching top forces a true tie.
                        charge = 1 if lower == top else 2
                        check(charge * options >= 2)
    for mx, my, c in itertools.product(range(16), range(16), range(4)):
        if (mx | my) == 15:
            check((mx | my) & (1 << c))

    # Rebuild every crossing using literal signed scores.
    d, matches = np.indices((F, F), dtype=np.int32)
    scores = [np.zeros_like(d)]
    for j in range(H):
        scores.append(scores[-1] - ((d >> j) & 1))
    child = scores[-1]
    rebuilt = np.zeros_like(d)
    for j in reversed(range(H)):
        cur = np.maximum(
            np.maximum(scores[j], child), scores[j + 1] + ((matches >> j) & 1)
        )
        bit = cur - child
        check(np.all((bit == 0) | (bit == 1)))
        rebuilt += bit * (1 << j)
        child = cur
    check(np.all((child == 0) | (child == 1)))
    check(np.array_equal(cross, rebuilt + F * child))
    for n in range(K, H + 2):
        for mask in range(1 << n):
            free = 0
            while free < n and ((mask >> free) & 1) == 0:
                free += 1
            check(common[n, mask] == 4**free)

    perms = list(itertools.permutations(range(4)))
    check(np.all(fuse < 24))
    for n in range(H + 2):
        ii = np.arange(4**n, 2 * 4**n, dtype=U)
        present = np.zeros(len(ii), U)
        for c in range(4):
            equal = np.zeros(len(ii), U)
            for j in range(n):
                equal += (((ii >> (2 * j)) & 3) == c).astype(U) << j
            present += (equal > 0).astype(U) << c
            if n <= H:
                check(np.array_equal(pm[c, ii], equal))
        check(np.array_equal(prefix[ii], present))
        if n > H:
            continue
        check(np.all(length[ii] == n))
        for i, p in enumerate(perms):
            action = np.array([p.index(t) for t in range(4)], U)
            check(sorted(action) == [0, 1, 2, 3])
            expected = np.full(len(ii), 4**n, U)
            for j in range(n):
                expected |= action[(ii >> (2 * j)) & 3] << (2 * j)
            check(np.array_equal(transform[i, ii], expected))
    recovered = [0] * 5
    for a, b, c in itertools.product(range(4), repeat=3):
        index = shapeid[a + 4 * b + 16 * c]
        check(features[index] == shape((a, b, c)))
        recovered[index] += 1
    check(recovered == [4, 12, 12, 12, 24] and np.array_equal(freq, recovered))
    log("checked local rules")


tol = 200
HI = Fraction(6727934000, 10**10)
if __name__ == "__main__":
    lower()
    study()
    build()
    local_checks()
    answer = solve(growth(11800000, 190))
    print(json.dumps({"interval": [str(LO), str(answer)]}))

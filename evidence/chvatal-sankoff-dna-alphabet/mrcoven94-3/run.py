"""Two certified bounds for the four-letter LCS constant.

The lower certificate uses adaptive reveals and two-action comparisons.
The upper cover adapts the local mrcoven94-2 implementation, #412 and #516.
See README for provenance and both arguments.
"""

import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"
import itertools
import json
import resource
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
        "peak RSS (KiB on Linux)",
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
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


def enlarge(keys, d, c, u, v, esc, want):
    wt = rates() // 10000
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
    del k, j, g, r, part
    out = []
    for i, row in enumerate(lists):
        k, g = (ar[: used[i]] for ar in row)
        lists[i] = None
        o = k.argsort(kind="stable")
        k = k[o]
        cuts = np.r_[0, np.flatnonzero(k[1:] != k[:-1]) + 1]
        g = np.add.reduceat(g[o], cuts)
        k = k[cuts]
        del o, cuts
        for j in range(0, len(k), 262144):
            sl = slice(j, j + 262144)
            g[sl] = (g[sl] // 10000) * penalty(k[sl])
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

        keys = enlarge(keys, d, c, u, v, es, want)
        check(len(keys) > len(d))
        del d, c, es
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
    for _ in range(8):
        w = np.zeros_like(hint)
        for i in range(0, n, 32768):
            sl = slice(i, min(i + 32768, n))
            w[sl] = np.einsum("ij,ij->i", p[mark[sl]], hint[dest[sl]]) // 10**9
        hint = w

    hint[-1] = 2**30
    del w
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
            best = dest[i + rows, col]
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
            dest[i + active, col] = best
    log("options ready")
    hint[-1] = 0
    return dest, mark, opts, extra, hint


def solve(pair):
    # The iteration only proposes a vector. Changes of edges must remain legal.
    d, c, opts, extra, v = graph(pair)
    del pair
    n = len(d)
    p = rates()
    check(v.dtype == np.int32)
    proj = np.arange(n + 1, dtype=np.int32)
    for it in range(30):
        w = np.zeros_like(v)
        if it < 12:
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
        if it in (16, 20, 24):
            w += 3 * (w - v)
        v = w
        if it in (0, 5, 8, 11):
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
            if it == 11:
                del opts, extra
                for j in range(0, n, 65536):
                    d[j : j + 65536] = proj[d[j : j + 65536]]

    certify(d, c, v.astype(np.int64), HI)


def certify(dest, mark, vec, hi):
    """Exact acceptance. No assumptions about the vector iteration."""
    n = len(dest)
    check(dest.shape == mark.shape == (n, 12))
    check(0 <= dest.min() and dest.max() <= n)
    check(vec.dtype == np.int64 and vec.shape == (n + 1,) and vec[n] == 0)
    cap = 2**31
    check(0 < int(vec[:-1].min()) and int(vec.max()) <= cap)
    price = rates()
    b = [Fraction(i, 10**8) for i in base]
    tilt = Fraction(339841, 100000)
    exact = [Fraction(0)] * 256
    exact[:5] = b
    exact[15:20] = [x / 2 for x in b]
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
    product = Fraction(1)
    for f, x in zip([1, 3, 3, 3, 6], c):
        product *= (4 * x) ** f
    p, q = hi.numerator, hi.denominator
    check(Fraction(30529, 50000) < LO < hi < Fraction(1925, 2861))
    check(
        A.numerator ** (8 * p) * product.numerator**q
        > A.denominator ** (8 * p) * product.denominator**q
    )
    log("verified", n, "rows, strict rational comparison passed")


LO = Fraction(769, 1250)


def lower():
    """Eight and seven buffered letters with selective ninth reveals."""
    k, steps = 8, 42

    m = 4 ** (k - 1)
    d = m // 4
    unit = 10**6
    rate = unit * LO.numerator // LO.denominator
    check(0 < rate < unit and rate * LO.denominator == unit * LO.numerator)
    syms = np.arange(m, dtype=np.int32)
    lut = np.zeros((24, m), np.int32)
    for j, letters in enumerate(itertools.permutations(range(4))):
        for t in range(k - 1):
            lut[j] += np.array(letters, np.int32)[(syms >> (2 * t)) & 3] << (2 * t)
    perm = lut.argmin(axis=0).astype(np.int32)
    names, idx = np.unique(lut.min(axis=0), return_inverse=True)
    idx = idx.reshape(-1).astype(np.int32)
    check(np.array_equal(names[idx], lut[perm, syms]))
    first = (4 * names[:, None] + syms[None, :4]).ravel()
    check(len(first) == 2860 and int(first.max()) < m)
    x = first[:, None] % m
    y = syms[None, :]

    # organize by canonical 7-prefix, then last letter, then Y
    def loc(u, v):
        return m * idx[u] + lut[perm[u], v]

    blocks = []
    z = int(np.searchsorted(first, d))
    check(z == 748 and np.all(first[z:] // d == 1))
    # Apply the prefix permutation also to the freshly observed eighth digit.
    renamed = lut[perm[y[:, d:]].ravel()[:, None], syms[None, :4]] % 4
    for lo, hi in ((0, z), (z, len(x))):
        for i in range(lo, hi, 64):
            sl = slice(i, min(i + 64, hi))
            pair = loc(y[:, d:], x[sl])
            swap = (pair // m * 4 * m + pair % m)[:, :, None] + m * renamed
            check(
                swap.dtype == np.int32 and 0 <= swap.min() and swap.max() < len(x) * m
            )
            blocks.append((sl, swap))
    mat = loc(x, y[:, :d] * 4) // 4
    # Rows for a one-sided opportunity to match the first X letter.
    peek = []
    for j in range(1, 4):
        ix = np.flatnonzero(x[:, 0] // d != j)
        t = j * d + syms[None, : d // 4]
        i1 = loc(x[ix], t)
        i2 = loc(x[ix], 16 * (t % (d // 4))) // 16
        check(np.all(i1 % m >= d))
        peek.append(
            (
                ix,
                slice(j * d, j * d + d // 4),
                i1 // m * 4 * m + i1 % m,
                i2 // (m // 16) * 4 * (m // 16) + i2 % (m // 16),
            )
        )

    def sum4(a):
        a = a.reshape(len(a), -1, 4)
        return a[:, :, 0] + a[:, :, 1] + a[:, :, 2] + a[:, :, 3]

    def rowsum(a):
        return a[::4] + a[1::4] + a[2::4] + a[3::4]

    log("lower states", len(first), z, len(first) * m)
    h = np.zeros((len(first), m), np.int32)
    for it in range(steps):
        check(int(h.min()) >= -100000000 and int(h.max()) <= 100000000)
        w = np.empty_like(h)
        a = sum4(h)
        w[:, :d] = (rowsum(a).ravel()[mat] >> 4) + 2 * (unit - rate)
        a >>= 2
        upgrades = []
        # group columns for the four possible final letters of the full second word
        for sl, swap in blocks:
            q = h.ravel()[swap]
            view = q.reshape(len(q), 3, m)
            np.maximum(view, h[sl, None, :], out=view)
            w[sl, d:] = (sum4(q) >> 2) - rate
            if sl.start >= z:
                # Optionally peek two letters of Y and match the second X
                # letter to the first Y, or delete Y and either next head.
                ix = (swap >> 2) & ~(d - 1) | (swap & (d - 1))
                yes = a.ravel()[ix]
                yes += 2 * (unit - rate)
                np.maximum(yes, q - rate, out=yes)
                upgrades.append(
                    (sl, slice(d + d // 4, 2 * d), (sum4(sum4(yes)) >> 4) - rate)
                )
                del yes, ix
            del view, q
        # One-sided X peek. Both averaged suffix digits are fresh.
        avg = sum4(a) >> 2
        del a
        A = w.ravel()
        B = avg.ravel()
        for ix, sl, i1, i2 in peek:
            val = 0
            for j in range(4):
                val = val + np.maximum(
                    A[i1 + j * m], B[i2 + j * (m // 16)] + 2 * (unit - rate)
                )
            upgrades.append((ix, sl, (val >> 2) - rate))
        del A, B, avg, val
        # For a reversed pair use the ordinary mismatch calculation after
        # shifting both windows. Do this before writing any other upgrades.
        f = sum4(rowsum(w)).ravel()[mat[z:, : d // 4]]
        w[z:, d : d + d // 4] = np.maximum(
            w[z:, d : d + d // 4], (f >> 4) + 2 * (unit - rate)
        )
        del f
        for ix, sl, val in upgrades:
            w[ix, sl] = np.maximum(w[ix, sl], val)
        del upgrades, val

        if it == steps - 1:
            slack = min(int((w[sl] - h[sl]).min()) for sl, _ in blocks)
            log("minimum drift units", slack)
            check(slack >= 0)
        elif it % 10 == 9:
            log("drift iteration", it + 1)
        h = w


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
HI = Fraction(255, 379)
if __name__ == "__main__":
    lower()
    study()
    build()
    local_checks()
    solve(growth(11450000, 190))
    print(json.dumps({"interval": [str(LO), str(HI)]}))

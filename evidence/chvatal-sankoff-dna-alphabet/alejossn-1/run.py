"""3-context (S0, S1, M) four-letter LCS upper certificate (alejossn-1).

Builds directly on:
- #1264 (dndieje-1): separate strict rational row caps (RS, RM) for singles and matches;
- #1286 (tanaeem-moosa-2): 1/10^9 zero-bucket tie resolution and cache-friendly uint64 gather;
- #1238 (tanaeem-moosa-1), #1171 (mkahugu-4), darbybailey-3 (#13171), #1083 (Smart-turtle),
  and mrcoven94 #634/#602/#516/#412.

New contributions:
1. 3-context (S0, S1, M) backward tie-breaking: splits the single continuation context into
   same-arm (S_same) vs opposite-arm (S_other), unlocking 187 independent 6-letter tie
   parameters Q_SAME[0..186] (with exact conservation Q_SAME[s] + Q_OTHER[flip(s)] = 1,
   breaking even the 23 flip-symmetric 6-letter shapes that 2-context (S, M) forced to 1/2).
2. Disjoint uint8 code spaces for single vs match columns (zero extra bytes in the lifted
   transition matrix), packing up to 16 tie-weight triples alongside all 120 symmetric match
   pairs.
3. Expanded 12,000,000-state base graph (15,080,212 reachable lifted states, < 2^24) with
   full-scale Perron spectral-gradient tuned (NEW, T, Q_SAME, Q_M), over-relaxed 3-context
   polish, and exact int64 / Fraction certification.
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


def fast_key(x,d,y,e,route=False):
    a,b=co[x],co[y]
    xx=((a>>8)<<9)|d
    yy=((b>>8)<<9)|e
    a=a&255;b=b&255
    ab=(fuse[a,b].astype(U)<<19)|y
    ba=(fuse[b,a].astype(U)<<19)|x
    xy=(np.take(fl,ab,mode='clip')<<9)|e
    yx=(np.take(fl,ba,mode='clip')<<9)|d
    p,q=(xx.astype(L)<<32)|xy,(yy.astype(L)<<32)|yx
    if route:
        act=np.where(q<p,fuse[b,a]+np.uint8(24),fuse[a,b])
        return np.minimum(p,q),act
    return np.minimum(p,q)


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


def primary(raw,route):
    x, d, a, y, e, b = raw
    return fast_key(*restrict(x, d, tail[a, d]), *restrict(y, e, tail[b, e]),route=route)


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


    def initfilter(self):
        n=self.n;self.bp=64-(self.mask+1).bit_length()-1
        self.bloom=np.zeros((self.mask+1)//2,dtype='uint8')
        for i in range(0,n,65536):
            h=((self.array[i:min(i+65536,n)]*L(0x8e39912263e2e6c1))>>L(self.bp)).astype(U)
            np.bitwise_or.at(self.bloom,h>>3,(U(1)<<(h&7)).astype('uint8'))
    def filtered(self,k):
        h=((k*L(0x8e39912263e2e6c1))>>L(self.bp)).astype(U)
        m=np.flatnonzero((self.bloom[h>>3]>>(h&7))&1)
        r=np.full(len(k),self.n,'int32')
        if len(m):r[m]=self.find(k[m])
        return r


def reduce_keys(keys, table, t, action=None):
    z = np.flatnonzero(t == table.n)
    while len(z):
        x, d, y, e = split(keys[z])
        a, b = length[x], length[y]
        check(np.all((a > K) | (b > K)))
        take = (b <= K) | ((a > K) & (a + 2 * popcnt[d] >= b + 2 * popcnt[e]))
        k = fast_key(
            *restrict(x, d, tail[a - take, d]),
            *restrict(y, e, tail[b - (~take), e]),route=action is not None
        )
        if action is not None:
            k,act=k
            action[z]=COMPOSE[action[z],act]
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
        action = np.zeros_like(mark)
    for i in range(0, n, 32768):
        for col, r, cat, raw in outgoing(keys[i : i + 32768]):
            if collecting:
                k=primary(raw,False)
                act=None
            else:
                k,act=primary(raw,True)
            t = table.find(k)
            miss = np.flatnonzero(t == n)
            if collecting:
                end = count + len(miss)
                raw_keys[count:end] = k[miss]
                slots[count:end] = (i + r[miss]) * 12 + col
                count = end
            else:
                escapes[i + r[miss]] |= 1 << col
            dest[i + r, col] = reduce_keys(k, table, t,act)
            if act is not None:action[i+r,col]=act
            mark[i + r, col] = cat
    if collecting:
        escapes = [
            (raw_keys[j : min(count, j + 131072)], slots[j : min(count, j + 131072)])
            for j in range(0, count, 131072)
        ]
    return dest, adjust(keys, mark), escapes if collecting else (escapes,action)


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
    wt = ((biased_rates() + 500) // 1000).astype(np.int64)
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
    r = np.maximum(p, q) + np.minimum(p, q) // 3

    return tab[r]


def enlarge(keys, graph_arrays, u, v, esc, want):
    d, c = graph_arrays
    graph_arrays.clear()
    wt = biased_rates() // 10000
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
    k,act = fast_key(xx, dd, y[r], e[r],True)
    t=db.filtered(k)
    s = np.flatnonzero(t != db.n)
    yield r[s], t[s], act[s]
    u = r[t == db.n]
    l = tail[a[u] - 1, d[u]]
    if len(u):
        g = np.flatnonzero(l > 2)

        u = u[g]
        l = tail[l[g] - 1, d[u]]
        xx, dd = restrict(x[u], d[u], l)
        k,act = fast_key(xx, dd, y[u], e[u],True)
        t=db.filtered(k)
        s = np.flatnonzero(t != db.n)
        yield u[s], t[s], act[s]
    for j in range(2, 8):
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
        k,act = fast_key(xx, dd, y[q], e[q],True)
        t=db.filtered(k)
        s = np.flatnonzero(t != db.n)
        yield q[s], t[s], act[s]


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
    db.initfilter()
    dest, mark, (misses,action) = make_graph(keys, db)
    log("initial graph")
    hint = np.full(n + 1, 10**8, np.int32)
    hint[-1] = 0
    p = biased_rates()
    for _ in range(6):
        w = np.zeros_like(hint)
        for i in range(0, n, 32768):
            sl = slice(i, min(i + 32768, n))
            w[sl] = np.einsum("ij,ij->i", np.take(p, mark[sl],mode="clip"), np.take(hint,dest[sl],mode="clip"),dtype=np.int64) // 10**9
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
        for rev,(X, D, Y, E) in enumerate(((x, d, y, e), (y, e, x, d))):
            for rows, z, act in alternatives(X, D, length[X], Y, E, length[Y], db):
                if len(z):
                    keep = hint[z] <= hint[i:][rows] + hint[i:][rows] // tol
                    if np.any(keep):
                        extra.append((i, pack(rows[keep], z[keep]), COMPOSE[24*rev,act[keep]]))
        for col, rows, x, d, a, y, e, b in replay(
            keys[i : i + 32768], misses[i : i + 32768]
        ):
            best = dest[i + rows, col] & 16777215
            active = rows
            witness=action[i+rows,col].copy()
            temp = []
            for rev,(X, D, A, Y, E, B) in enumerate(((x, d, a, y, e, b), (y, e, b, x, d, a))):
                for rows, z, act in alternatives(X, D, A, Y, E, B, db):
                    if not len(rows):
                        continue
                    old = best[rows]
                    yes = hint[z] < hint[old]
                    best[rows[yes]] = z[yes]
                    other = np.where(yes, old, z)
                    if rev:act=COMPOSE[24,act]
                    alt = np.where(yes,witness[rows],act)
                    witness[rows[yes]]=act[yes]
                    temp.append((rows, other,alt))
            bestcost = hint[best]
            limit = bestcost + bestcost // tol
            for rows, z,alt in temp:
                ok = (hint[z] <= limit[rows]) & (z != best[rows])
                if np.any(ok):
                    opts.append((i, col, pack(active[rows[ok]], z[ok]),alt[ok]))
            action[i+active,col]=witness
            dest[i + active, col] = (dest[i + active, col] & np.int32(-16777216)) | best
    log("options ready")
    hint[-1] = 0
    return dest, opts, extra, hint, action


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


def upper_scalar(R, base, tilt=Fraction(339841, 100000)):
    """Given strict integer row bound R at scale 1e9, fifteen prices at
    scale 1e8, and rational match tilt, return a strict upper bound at 1e-10.
    """
    R = Fraction(R)
    if R <= 0:
        raise ValueError("positive row bound required")
    h = Fraction(10**9, R)
    A = tilt / h
    c = [h * Fraction(index(x), 10**8) for x in base]
    if len(c) != 15 or min(c) <= 0 or 4*max(c) > 1 or A <= 1:
        raise ValueError("invalid price vector or tilt")
    # -log(P) = sum f_i log(1/(4 c_i)), with all terms nonnegative.
    la, _ = _log_bounds(A)
    up = sum(f*_log_bounds(1/(4*x))[1]
             for f,x in zip(map(int,np.bincount(QUAD)),c))
    grid = 10**14
    answer = Fraction((grid*up)//(128*la) + 1, grid)
    if 128*answer*la <= up:
        raise ArithmeticError("strict comparison failed")
    return answer




# Four labels in deletion order: latest two of the deleted arm, then
# latest two of the other arm. Classes are sorted restricted growth strings.
FORMS = sorted({shape(t) for t in itertools.product(range(4), repeat=4)})
FLIP = [FORMS.index(shape(t[2:]+t[:2])) for t in FORMS]
QUAD = np.array([FORMS.index(shape([(k >> j)&3 for j in (0,2,4,6)]))
                 for k in range(256)],dtype=np.uint8)
BIASES = [499,-499,80,499]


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



def transport():
    global COMPOSE,ACT,SETS,FIRST,SECOND,NUM,RANK,LEVEL
    perms=list(itertools.permutations(range(4)))
    maps=[tuple(p.index(i) for i in range(4)) for p in perms]
    COMPOSE=np.empty((48,48),np.uint8)
    for i,j in itertools.product(range(48),repeat=2):
        p=tuple(maps[j%24][x] for x in maps[i%24])
        COMPOSE[i,j]=maps.index(p)+24*((i//24)^(j//24))
    ACT=np.empty((3,16,48,16),np.uint8)
    SETS=np.zeros_like(ACT,dtype=np.uint16)
    for op,o,g in itertools.product(range(3),range(16),range(48)):
        a,b=o%4,o//4
        for h in range(16):
            x=h%4 if op==1 else a
            y=h//4 if op==0 else b
            p,q=maps[g%24][x],maps[g%24][y]
            ACT[op,o,g,h]=p+4*q if g<24 else q+4*p
        for mask in range(1,16):
            # Only the unchanged arm can retain its old third symbol.
            SETS[op,o,g,mask]=sum(1<<int(ACT[op,o,g,(4 if op==0 else 1)*k])
                for k in range(4) if mask & (1<<k)) if op!=2 else 1<<int(ACT[op,o,g,0])
    FIRST=np.zeros(65536,np.uint8);SECOND=FIRST.copy();NUM=FIRST.copy()
    RANK=np.full((65536,16),255,np.uint8)
    LEVEL=np.zeros((65536,16),np.uint8)
    masks=np.arange(65536,dtype=U)
    for h in range(16):
        ok=np.flatnonzero(masks&(1<<h))
        FIRST[ok]|=1<<(h%4)
        SECOND[ok]|=1<<(h//4)
        LEVEL[ok,NUM[ok]]=h
        RANK[ok,h]=NUM[ok]
        NUM[ok]+=1

    for x,y in itertools.product(range(16),repeat=2):
        for op in range(3):
            k=15 if op==2 else (1<<(y%4))
            check(np.all(SETS[op,x,:,k]==np.left_shift(np.uint16(1),ACT[op,x,:,0 if op==2 else (y%4)*(4 if op==0 else 1)].astype(np.uint16))))


tol = 310
N_BASE = 12000000
POLISH_STEPS = 34
NEW = [19657192, 18770692, 17183889, 16685569, 16622441, 17261334, 16840154, 16649103, 17195068, 16584008, 16668207, 16432744, 15769806, 15819320, 15846791]
T_NUM = 3365685
T_DEN = 1000000
DEN_P = 1000000000
LO = Fraction(1, 4)
HI = Fraction(67255, 100000)

MCODE0 = np.array(
    [[max(i, j) * (max(i, j) + 1) // 2 + min(i, j) for j in range(15)] for i in range(15)],
    np.uint8,
)

# Encoded 3-context 6-letter tie rules (187 shapes):
#   Q_SAME_BITS[i] in {0, 1} -> Q_SAME[i] = 1/DEN_P or (DEN_P-1)/DEN_P
#   Q_M_BITS[i]    in {0, 1, 2} -> 1/DEN_P, (DEN_P-1)/DEN_P, or 1/2 (flip-symmetric shapes)
Q_SAME_BITS = [0, 0, 1, 1, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0]
Q_M_BITS = [2, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 0, 2, 2, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 2, 0, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1, 0, 2, 0, 2, 0, 0, 0, 0, 0, 0, 0, 2, 1, 1, 2, 1, 1, 0, 1, 2, 1, 1, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1, 2, 1, 0, 0, 0, 1, 1, 0, 2, 1, 0, 0, 0, 0, 2, 1, 0, 1, 2, 0, 2, 0, 0, 1, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 2, 0, 1, 0, 0, 0, 1, 1, 0, 0, 2, 0, 0, 0, 0, 0, 0, 2, 2, 0, 2, 0, 0, 1, 1, 2, 1, 1, 0, 2, 2, 1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 1, 1, 0, 1, 2, 0, 0, 0, 1, 1, 1, 1, 1, 0, 2, 0, 1, 2, 1, 1, 1, 0, 1, 0]
Q_SAME = [DEN_P - 1 if b else 1 for b in Q_SAME_BITS]
Q_M = [DEN_P // 2 if b == 2 else (DEN_P - 1 if b == 1 else 1) for b in Q_M_BITS]


def sixth_3ctx():
    """Verify exact 3-context backward probability conservation on all 4096 6-letter words
    and build (triples, tag0, tag1) for same_arm in {0, 1}."""
    shapes = sorted({shape(w) for w in itertools.product(range(4), repeat=6)})
    check(len(shapes) == len(Q_SAME) == len(Q_M) == 187)
    s_idx = {s: i for i, s in enumerate(shapes)}
    flip6 = [s_idx[shape(s[3:] + s[:3])] for s in shapes]
    q_other = [DEN_P - Q_SAME[flip6[i]] for i in range(187)]

    triples = []
    t_idx = {}
    for i in range(187):
        j = flip6[i]
        check(0 < Q_SAME[i] < DEN_P and 0 < q_other[i] < DEN_P and 0 < Q_M[i] < DEN_P)
        check(Q_SAME[i] + q_other[j] == DEN_P)
        check(Q_M[i] + Q_M[j] == DEN_P)
        for tr in ((Q_SAME[i], q_other[i], Q_M[i]), (q_other[i], Q_SAME[i], Q_M[i])):
            if tr not in t_idx:
                t_idx[tr] = len(triples)
                triples.append(tr)
    check(len(triples) <= 16)

    tag0 = np.empty(4096, np.uint8)
    tag1 = np.empty(4096, np.uint8)
    # Check all 4096 6-letter words for swap conservation and S4 generator invariance.
    gens = ((1, 0, 2, 3), (0, 2, 1, 3), (0, 1, 3, 2))
    for code in range(4096):
        a = tuple((code >> (2 * j)) & 3 for j in range(6))
        si = s_idx[shape(a)]
        sj = s_idx[shape(a[3:] + a[:3])]
        check(sj == flip6[si])
        check(Q_SAME[si] + q_other[sj] == DEN_P and q_other[si] + Q_SAME[sj] == DEN_P)
        check(Q_M[si] + Q_M[sj] == DEN_P)
        for g in gens:
            check(s_idx[shape(tuple(g[c] for c in a))] == si)
        tag0[code] = 15 * (1 + t_idx[(Q_SAME[si], q_other[si], Q_M[si])])
        tag1[code] = 15 * (1 + t_idx[(q_other[si], Q_SAME[si], Q_M[si])])
    return triples, tag0, tag1, s_idx, q_other


def check_3ctx_backward_walk(s_idx, q_other):
    """Verify (1) arm-swap bit consistency with COMPOSE/ACT and (2) exact Fraction
    conservation (total backward walk probability == 1) on 40 deterministic DNA pairs."""
    for g in range(48):
        sw = g // 24
        for op in (0, 1):
            same_arm = 1 if ((g >= 24) if op == 0 else (g < 24)) else 0
            check(same_arm == (op ^ sw))
        for g2 in range(48):
            check((COMPOSE[g, g2] // 24) == (sw ^ (g2 // 24)))
    # Verify ACT places the extended arm's old symbol on canonical arm same_arm = op ^ sw.
    for g in range(48):
        sw = g // 24
        for op in (0, 1):
            same_arm = op ^ sw
            for a0 in range(4):
                for b0 in range(4):
                    o = a0 + 4 * b0
                    act_val = int(ACT[op, o, g, 0])
                    # Under ACT, extended arm's new 3rd symbol is mapped from a0 (op=0) or b0 (op=1).
                    got_same = (act_val & 3) if same_arm == 0 else (act_val >> 2)
                    src_sym = a0 if op == 0 else b0
                    # Check permutation consistency against op=2 (which maps (a0, b0) -> (perm[a0], perm[b0]) or swapped).
                    m_val = int(ACT[2, o, g, 0])
                    exp_same = (m_val & 3) if same_arm == 0 else (m_val >> 2)
                    check(got_same == exp_same)

    def lcs_dp(x, y):
        nx, ny = len(x), len(y)
        dp = [[0] * (ny + 1) for _ in range(nx + 1)]
        for i in range(nx):
            for j in range(ny):
                dp[i + 1][j + 1] = dp[i][j] + 1 if x[i] == y[j] else max(dp[i][j + 1], dp[i + 1][j])
        return dp

    def last3(s, k):
        return tuple(s[k - 1 - r] if k - 1 - r >= 0 else 0 for r in range(3))

    state = 0x5EED1234
    for _ in range(40):
        xs = [0, 0]
        ys = [0, 0]
        for _ in range(6):
            state = (1103515245 * state + 12345) & 0x7FFFFFFF
            xs.append((state >> 16) & 3)
            state = (1103515245 * state + 12345) & 0x7FFFFFFF
            ys.append((state >> 16) & 3)
        dp = lcs_dp(xs, ys)
        memo = {}

        def reach(i, j, tau):
            if i == 2 and j == 2:
                return Fraction(1, 1)
            k = (i, j, tau)
            if k in memo:
                return memo[k]
            can0 = i > 2 and dp[i - 1][j] == dp[i][j]
            can1 = j > 2 and dp[i][j - 1] == dp[i][j]
            if can0 and can1:
                si0 = s_idx[shape(last3(xs, i) + last3(ys, j))]
                si1 = s_idx[shape(last3(ys, j) + last3(xs, i))]
                if tau == 2:
                    p0, p1 = Fraction(Q_M[si0], DEN_P), Fraction(Q_M[si1], DEN_P)
                elif tau == 0:
                    p0, p1 = Fraction(Q_SAME[si0], DEN_P), Fraction(q_other[si1], DEN_P)
                else:
                    p0, p1 = Fraction(q_other[si0], DEN_P), Fraction(Q_SAME[si1], DEN_P)
                check(p0 + p1 == 1)
                res = p0 * reach(i - 1, j, 0) + p1 * reach(i, j - 1, 1)
            elif can0:
                res = reach(i - 1, j, 0)
            elif can1:
                res = reach(i, j - 1, 1)
            else:
                check(xs[i - 1] == ys[j - 1] and dp[i - 1][j - 1] == dp[i][j] - 1)
                res = reach(i - 1, j - 1, 2)
            memo[k] = res
            return res

        for tau in (0, 1, 2):
            check(reach(len(xs), len(ys), tau) == 1)
    log("checked 3-context backward walk")


def final_rates_3ctx(triples):
    p0 = np.zeros(256, np.int64)
    p1 = np.zeros(256, np.int64)
    pM = np.zeros(256, np.int64)
    pMatch = np.zeros(256, np.int64)
    p0[:15] = p1[:15] = pM[:15] = [10 * x for x in NEW]
    for bi, (w0, w1, wM) in enumerate(triples):
        base_i = 15 * (1 + bi)
        for r, x in enumerate(NEW):
            p0[base_i + r] = -(-w0 * x * 10 // DEN_P)
            p1[base_i + r] = -(-w1 * x * 10 // DEN_P)
            pM[base_i + r] = -(-wM * x * 10 // DEN_P)
    for i in range(15):
        for j in range(i + 1):
            c = MCODE0[i, j]
            pMatch[c] = -(-NEW[i] * NEW[j] * T_NUM // (10**7 * T_DEN))
    return p0, p1, pM, pMatch


def release_tables():
    global transform, fl, co, canon, prefix, pm, cross, length, popcnt, tail, common, order
    del transform, fl, co, canon, prefix, pm, cross, length, popcnt, tail, common, order


def blocks(parts):
    total = 0
    for part in parts:
        for i in range(0, len(part), 32768):
            rows = part[i : i + 32768]
            yield slice(total + i, total + i + len(rows)), rows & U(16777215), rows >> 24
        total += len(part)


def expand_3ctx(pair, d, tag0, tag1, base_v=None):
    n = len(d)
    root = int(np.flatnonzero(pair == L((8195 << 32) | 8195))[0])
    mask = np.zeros(n + 1, np.uint16)
    mask[root] = 1
    idx = np.array([root], np.int32)
    rec = np.zeros(n + 1, np.uint8)
    x = ((pair >> 41) & 15).astype(np.uint8)
    y = ((pair >> 9) & 15).astype(np.uint8)
    old = (x >> 2) + (y & 12)
    log("starting transport", n)
    while len(idx):
        for i in range(0, len(idx), 32768):
            src = idx[i : i + 32768]
            row = mask[src]
            first, second = FIRST[row], SECOND[row]
            rec[src] = first + 16 * second
            o = old[src]
            for op, k in enumerate((second, first, first)):
                sl = slice(op, 12, 3)
                z = d[src, sl]
                t = z & U(16777215)
                a = SETS[op, o[:, None], (z >> 24) & 63, k[:, None]]
                np.bitwise_or.at(mask, t, a)
        mask[n] = 0
        idx = np.flatnonzero((FIRST[mask] + 16 * SECOND[mask]) != rec).astype(np.int32)
    del rec
    cnt = NUM[mask]
    begin = np.empty(n + 1, np.int32)
    begin[0] = 0
    np.cumsum(cnt[:-1], dtype=np.int32, out=begin[1:])
    m = int(begin[-1])
    check(0 < m < 2**24 and n == d.shape[0] and 16 * n < 2**31)
    log("reachable", m)
    live = np.flatnonzero(cnt).astype(np.int32)
    block = 16384
    for i in range(0, len(live), block):
        rows = live[i : i + block]
        sl = slice(i, i + len(rows))
        d[sl] = d[rows]
    check(len(live) <= min(n, m))
    extent = 262144
    parts = [d[: min(n, m)]]
    for i in range(n, m, extent):
        parts.append(np.empty((min(m - i, extent), 12), U))

    def put(sl, col, val):
        i = sl.start
        while i < sl.stop:
            ix = 0 if i < n else 1 + (i - n) // extent
            lo = i if i < n else (i - n) % extent
            size = min(len(parts[ix]) - lo, sl.stop - i)
            check(size > 0)
            parts[ix][lo : lo + size, col] = val[i - sl.start : i - sl.start + size]
            i += size

    for j in range(len(live), 0, -block):
        i = max(j - block, 0)
        pos = np.arange(i, j, dtype=np.int32).repeat(cnt[live[i:j]])
        idx = live[pos]
        sl = slice(begin[live[i]], begin[live[j - 1] + 1])
        check(sl.start >= i and sl.stop - sl.start == len(pos))
        h = LEVEL[mask[idx], np.arange(sl.start, sl.stop, dtype=np.int32) - begin[idx]]
        a = 4 * x[idx] + 64 * (h & 3)
        b = 4 * y[idx] + 16 * (h & 12)
        o = old[idx]
        for col in range(12):
            letter, op = divmod(col, 3)
            raw = d[pos, col]
            k = raw & U(16777215)
            g = (raw >> 24) & 63
            z = ACT[op, o, g, h]
            r = RANK[mask[k], z]
            absent = k == n
            check(np.array_equal(r == 255, absent))
            dest = begin[k] + np.where(absent, 0, r)
            if op == 2:
                fee = MCODE0[QUAD[a + letter], QUAD[b + letter]]
            else:
                first, other = (b, a) if op else (a, b)
                t = letter + (first & 60) + 16 * other.astype(np.uint16)
                same_arm = (g >= 24) if op == 0 else (g < 24)
                tie_off = np.where(same_arm, tag1[t], tag0[t])
                fee = QUAD[first + letter] + tie_off * (raw >> 30)
            code = np.where(absent, 255, fee).astype(U)
            put(sl, col, dest.astype(U) | (code << 24))
    init_v = None
    if base_v is not None:
        init_v = np.zeros(m + 1, np.int32)
        init_v[:m] = base_v[live.repeat(cnt[live])]
    log("expanded", m)
    return parts, m, init_v


def polish_3ctx(parts, m, p0, p1, pM, pMatch, steps, init_box):
    """Propose nonnegative int32 potentials (u0, u1, uM). Acceptance is checked independently by certify_3ctx."""
    cap = 2**31 - 1
    u0 = np.empty(m + 1, np.int32)
    u1M = np.empty((m + 1, 2), np.int32)
    init_v = init_box.pop() if init_box else None
    if init_v is not None and len(init_v) == m + 1:
        mx = max(int(init_v[:-1].max()), 1)
        for i0 in range(0, m, 262144):
            i1 = min(i0 + 262144, m)
            tot = np.clip((init_v[i0:i1].astype(np.int64) * 1_200_000_000) // mx, 3, 1_200_000_000)
            u0[i0:i1] = (tot * 35 // 100).astype(np.int32)
            u1M[i0:i1, 0] = (tot * 35 // 100).astype(np.int32)
            u1M[i0:i1, 1] = (tot - u0[i0:i1] - u1M[i0:i1, 0]).astype(np.int32)
    else:
        u0[:m] = 350_000_000
        u1M[:m, 0] = 350_000_000
        u1M[:m, 1] = 300_000_000
    del init_v
    u0[m] = 0
    u1M[m, :] = 0

    nu0 = np.empty(m + 1, np.int32)
    nu1M = np.empty((m + 1, 2), np.int32)
    total = np.empty(m + 1, np.int32)
    p0_32 = p0.astype(np.int32)
    pM_32 = pMatch.astype(np.int32)
    d1 = p1 - p0
    dM = pM - p0
    unequal = (d1 != 0) | (dM != 0)
    den = D
    or_steps = set(range(6, max(6, steps - 5), 3))

    for step in range(1, steps + 1):
        for i0 in range(0, m + 1, 262144):
            i1 = min(i0 + 262144, m + 1)
            total[i0:i1] = u0[i0:i1] + u1M[i0:i1, 0] + u1M[i0:i1, 1]
        u1M64 = u1M.view(np.uint64).ravel()
        mx_new = 0
        sum_tot = 0.0
        sum_uv = 0.0
        do_ray = (step % 4 == 0 and step <= steps - 4)
        for sl, d, mark in blocks(parts):
            B = len(d)
            vals = np.take(total, d, mode="clip").reshape(B, 4, 3)
            cb = mark.reshape(B, 4, 3)
            cs = cb[:, :, :2]
            cm = cb[:, :, 2]
            ps = np.take(p0_32, cs, mode="clip")
            t0 = np.einsum("ij,ij->i", ps[:, :, 0], vals[:, :, 0], dtype=np.int64)
            t1 = np.einsum("ij,ij->i", ps[:, :, 1], vals[:, :, 1], dtype=np.int64)
            tM = np.einsum("ij,ij->i", np.take(pM_32, cm, mode="clip"), vals[:, :, 2], dtype=np.int64)
            ix = np.flatnonzero(unequal[cs])
            if ix.size:
                row = ix >> 3
                op = ix & 1
                col = ((ix >> 1) & 3) * 3 + op
                flat = row * 12 + col
                code = mark.ravel()[flat]
                raw = np.take(u1M64, d.ravel()[flat], mode="clip")
                v1 = (raw & np.uint64(0xFFFFFFFF)).astype(np.int64)
                vM = (raw >> np.uint64(32)).astype(np.int64)
                delta = d1[code] * v1 + dM[code] * vM
                m0 = op == 0
                if m0.any():
                    np.add.at(t0, row[m0], delta[m0])
                m1 = ~m0
                if m1.any():
                    np.add.at(t1, row[m1], delta[m1])
            n0 = (t0 + den - 1) // den
            n1 = (t1 + den - 1) // den
            nM = (tM + den - 1) // den
            mx_b = int((n0 + n1 + nM).max())
            if mx_b > mx_new:
                mx_new = mx_b
            nu0[sl] = np.minimum(n0, cap).astype(np.int32)
            nu1M[sl, 0] = np.minimum(n1, cap).astype(np.int32)
            nu1M[sl, 1] = np.minimum(nM, cap).astype(np.int32)
            if do_ray:
                sum_tot += float(t0.sum(dtype=np.float64)) + float(t1.sum(dtype=np.float64)) + float(tM.sum(dtype=np.float64))
                sum_uv += float(total[sl].sum(dtype=np.float64))
        nu0[m] = 0
        nu1M[m, :] = 0
        if do_ray and sum_uv > 0:
            den = max(D // 2, int(sum_tot / sum_uv))
        if mx_new > cap or (0 < mx_new < cap // 4):
            target = (cap * 7) // 10
            for i0 in range(0, m, 262144):
                i1 = min(i0 + 262144, m)
                nu0[i0:i1] = ((nu0[i0:i1].astype(np.int64) * target + mx_new - 1) // mx_new).astype(np.int32)
                nu1M[i0:i1, 0] = ((nu1M[i0:i1, 0].astype(np.int64) * target + mx_new - 1) // mx_new).astype(np.int32)
                nu1M[i0:i1, 1] = ((nu1M[i0:i1, 1].astype(np.int64) * target + mx_new - 1) // mx_new).astype(np.int32)
        if step in or_steps:
            for i0 in range(0, m, 262144):
                i1 = min(i0 + 262144, m)
                u0i = u0[i0:i1].astype(np.int64)
                u1i = u1M[i0:i1, 0].astype(np.int64)
                uMi = u1M[i0:i1, 1].astype(np.int64)
                n0i = nu0[i0:i1].astype(np.int64)
                n1i = nu1M[i0:i1, 0].astype(np.int64)
                nMi = nu1M[i0:i1, 1].astype(np.int64)
                p0i = u0i + 2 * (n0i - u0i)
                p1i = u1i + 2 * (n1i - u1i)
                pMi = uMi + 2 * (nMi - uMi)
                ok = (p0i >= 0) & (p1i >= 0) & (pMi >= 0) & ((p0i + p1i + pMi) > 0) & ((p0i + p1i + pMi) <= cap)
                nu0[i0:i1] = np.where(ok, p0i, n0i).astype(np.int32)
                nu1M[i0:i1, 0] = np.where(ok, p1i, n1i).astype(np.int32)
                nu1M[i0:i1, 1] = np.where(ok, pMi, nMi).astype(np.int32)
        u0, nu0 = nu0, u0
        u1M, nu1M = nu1M, u1M
        if step % 6 == 0 or step == steps:
            log("polish", step, "den", den, "mx", mx_new)
    del nu0, nu1M, total
    return u0, u1M


def certify_3ctx(parts, m, u0, u1M, triples, hi):
    """Exact 3-context (S0, S1, M) integer/rational acceptance. Zero floats; independent of polish_3ctx."""
    check(sum(len(p) for p in parts) == m)
    check(all(p.shape == (len(p), 12) for p in parts))
    check(u0.dtype == np.int32 and u1M.dtype == np.int32)
    check(u0.shape == (m + 1,) and u1M.shape == (m + 1, 2))
    check(u0[m] == 0 and u1M[m, 0] == 0 and u1M[m, 1] == 0)
    check(int(u0.min()) >= 0 and int(u1M.min()) >= 0)
    cap = 2**31 - 1
    for i0 in range(0, m, 262144):
        i1 = min(i0 + 262144, m)
        uv_c = u0[i0:i1].astype(np.int64) + u1M[i0:i1, 0].astype(np.int64) + u1M[i0:i1, 1].astype(np.int64)
        check(0 < int(uv_c.min()) and int(uv_c.max()) <= cap)

    p0, p1, pM, pMatch = final_rates_3ctx(triples)
    b = [Fraction(i, 10**8) for i in NEW]
    tilt = Fraction(T_NUM, T_DEN)
    exact0 = [Fraction(0)] * 256
    exact1 = [Fraction(0)] * 256
    exactM = [Fraction(0)] * 256
    exactMatch = [Fraction(0)] * 256
    exact0[:15] = exact1[:15] = exactM[:15] = b
    for bi, (w0, w1, wM) in enumerate(triples):
        check(0 < w0 < DEN_P and 0 < w1 < DEN_P and 0 < wM < DEN_P)
        f0, f1, fM = Fraction(w0, DEN_P), Fraction(w1, DEN_P), Fraction(wM, DEN_P)
        j = 15 * (1 + bi)
        exact0[j : j + 15] = [f0 * x for x in b]
        exact1[j : j + 15] = [f1 * x for x in b]
        exactM[j : j + 15] = [fM * x for x in b]
    for i in range(15):
        for j in range(15):
            exactMatch[MCODE0[i, j]] = tilt * b[i] * b[j]
    check(list(map(int, p0)) == [-(-x.numerator * D // x.denominator) for x in exact0])
    check(list(map(int, p1)) == [-(-x.numerator * D // x.denominator) for x in exact1])
    check(list(map(int, pM)) == [-(-x.numerator * D // x.denominator) for x in exactM])
    check(list(map(int, pMatch)) == [-(-x.numerator * D // x.denominator) for x in exactMatch])

    s_limit = 15 * (1 + len(triples))
    check(s_limit <= 255)
    pmax = int(max(p0.max(), p1.max(), pM.max(), pMatch.max()))
    check(4 * pmax * cap < 2**63 and cap * 10**9 < 2**63)

    u1 = u1M[:, 0]
    uM = u1M[:, 1]
    r0 = r1 = rm = Fraction(0)

    def row_cap(tot, potential, positive):
        if not positive.any():
            return Fraction(0)
        t, v = tot[positive], potential[positive]
        q = int((t // v).max())
        keep = (t // v) == q
        v = v[keep]
        rem = t[keep] - q * v
        scale = 10**9
        return q + Fraction(1 + int((rem * scale // v).max()), scale)

    for sl, d, mark in blocks(parts):
        a0 = u0[sl].astype(np.int64)
        a1 = u1[sl].astype(np.int64)
        aM = uM[sl].astype(np.int64)
        check(0 <= int(d.min()) and int(d.max()) <= m)
        check(np.array_equal(d == m, mark == 255))
        db = d.reshape(-1, 4, 3)
        cb = mark.reshape(-1, 4, 3)
        d0, c0 = db[:, :, 0], cb[:, :, 0]
        d1, c1 = db[:, :, 1], cb[:, :, 1]
        dm, cm = db[:, :, 2], cb[:, :, 2]
        check(np.all((c0 < s_limit) | (c0 == 255)))
        check(np.all((c1 < s_limit) | (c1 == 255)))
        check(np.all((cm < 120) | (cm == 255)))
        tot0 = (
            p0[c0] * u0[d0].astype(np.int64)
            + p1[c0] * u1[d0].astype(np.int64)
            + pM[c0] * uM[d0].astype(np.int64)
        ).sum(axis=1, dtype=np.int64)
        tot1 = (
            p0[c1] * u0[d1].astype(np.int64)
            + p1[c1] * u1[d1].astype(np.int64)
            + pM[c1] * uM[d1].astype(np.int64)
        ).sum(axis=1, dtype=np.int64)
        totM = (
            pMatch[cm] * (u0[dm].astype(np.int64) + u1[dm].astype(np.int64) + uM[dm].astype(np.int64))
        ).sum(axis=1, dtype=np.int64)
        pos0, pos1, posM = a0 > 0, a1 > 0, aM > 0
        check(np.all(pos0 | (tot0 == 0)))
        check(np.all(pos1 | (tot1 == 0)))
        check(np.all(posM | (totM == 0)))
        r0 = max(r0, row_cap(tot0, a0, pos0))
        r1 = max(r1, row_cap(tot1, a1, pos1))
        rm = max(rm, row_cap(totM, aM, posM))

    rs = max(r0, r1)
    check(rs > 0 and rm > 0)
    log("strict row caps", r0, r1, rm)
    hs, hm = D / rs, D / rm
    value = upper_scalar(rs, NEW, tilt * hm / hs)
    log("certified upper", str(value))
    check(LO < value <= hi < Fraction(6726183195948, 10**13))
    return value


def solve(pair):
    d, opts, extra, v, action = graph(pair)
    n = len(d)
    c = np.empty(d.shape, np.uint8)
    for i in range(0, n, 32768):
        sl = slice(i, i + 32768)
        c[sl] = d[sl].view(U) >> 24
        d[sl] &= 16777215
    p = biased_rates()
    check(v.dtype == np.int32)
    proj = np.arange(n + 1, dtype=np.int32)
    for it in range(7):
        check(0 <= int(v.min()) and int(v.max()) < 10**9)
        w = np.zeros_like(v)
        lookup = v[proj]
        for i in range(0, n, 32768):
            sl = slice(i, min(i + 32768, n))
            w[sl] = np.einsum(
                "ij,ij->i", np.take(p, c[sl], mode="clip"), np.take(lookup, d[sl], mode="clip"), dtype=np.int64
            ) // D
        del lookup
        v = w
        if it in (0, 3, 6):
            proj = np.arange(n + 1, dtype=np.int32)
            pnext = np.zeros(n + 1, np.uint8)
            for i, data, act in extra:
                r, t = unpack(data)
                old = proj[i:][r]
                z = v[t] < v[old]
                proj[i:][r[z]] = t[z]
                pnext[i:][r[z]] = act[z]
            pnext = COMPOSE[COMPOSE[pnext, pnext[proj]], pnext[proj[proj]]]
            proj = proj[proj[proj]]
            cost = v[proj]
            for i, col, data, act in opts:
                r, t = unpack(data)
                view = d[i:, col]
                old = view[r]
                z = cost[t] < cost[old]
                view[r[z]] = t[z]
                a = action[i:, col]
                a[r[z]], act[z] = act[z], a[r[z]]
                if isinstance(data, tuple):
                    t[z] = old[z]
                else:
                    data[z] = (data[z] & U(0xFF000000)) | old[z].view(U)
            del cost
            if it == 6:
                del opts, extra
                for j in range(0, n, 65536):
                    sl = slice(j, j + 65536)
                    action[sl] = COMPOSE[action[sl], pnext[d[sl]]]
                    d[sl] = proj[d[sl]]

    check_bias()
    del proj, pnext, view, a
    for i in range(0, n, 32768):
        sl = slice(i, i + 32768)
        check(action[sl].max() < 48)
        d[sl].view(U)[:] |= action[sl].astype(U) << 24
        d[sl].view(U)[:] |= ((c[sl] >= 60) & (c[sl] < 255)).astype(U) << 30
    del c, action
    release_tables()
    triples, tag0, tag1, s_idx, q_other = sixth_3ctx()
    check_3ctx_backward_walk(s_idx, q_other)
    parts, m, init_v = expand_3ctx(pair, d.view(U), tag0, tag1, v)
    del d, pair, v
    p0, p1, pM, pMatch = final_rates_3ctx(triples)
    init_box = [init_v]
    del init_v
    u0, u1M = polish_3ctx(parts, m, p0, p1, pM, pMatch, POLISH_STEPS, init_box)
    return certify_3ctx(parts, m, u0, u1M, triples, HI)


if __name__ == "__main__":
    study()
    build()
    check(
        transform.shape == (24, 1 << 19)
        and int(canon.max()) < 1 << 19
        and int(order.max()) < len(fuse) <= 256
        and int(fuse.max()) < 24
    )
    co = (canon << 8) | order
    fl = transform.ravel()
    local_checks()
    transport()
    answer = solve(growth(N_BASE, 190))
    print(json.dumps({"interval": [str(LO), str(answer)]}))

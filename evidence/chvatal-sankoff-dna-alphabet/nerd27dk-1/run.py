"""A fractional backtracking cover for the four-symbol LCS constant.

This is the program of PR #412 (folder mrcoven94-1, itself adapted from
mv2sa-1 (PR 401), woud420-2 and predecessors including mkahugu-1 (PR 234))
with one change: the five four-letter pattern costs are no longer shared
between the two words. An X-step and a Y-step of the same pattern used to
carry the same price, which forces the cost vector to be symmetric even
though the canonical rule is not; Y-steps now use their own classes 5..9
(full) and 20..24 (half). The ten prices and alpha are retuned on the
Perron boundary of the same cover, which gives gamma_4 < 267/400.
The floating point search is outside the trusted verification logic.
"""

import resource
import itertools
import json
import sys
import time
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Do not run this verifier with optimizations enabled")

import numpy as np

H, K = 9, 2
F = 1 << H
U = np.uint32
L = np.uint64
T = time.monotonic()


def log(*parts):
    print(
        f"{time.monotonic() - T:6.2f}",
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

    check(len(freq) == 5)


def build():
    global cross, prefix, length, pm, transform, order, fuse, common, tail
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


def direct(x, d, y, e):
    t = fuse[order[x], order[y]]
    a = (transform[t, x] << H) | d
    b = (transform[t, y] << H) | e
    return (a.astype(L) << 32) | b


def key(x, d, y, e):
    return np.minimum(direct(x, d, y, e), direct(y, e, x, d))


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
    return k[ok]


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
                cat = v + np.uint8(5) + np.uint8(15) * ((p & 1) == 0)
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
    return key(*restrict(x, d, tail[a, d]), *restrict(y, e, tail[b, e]))


class Table:
    def __init__(self, keys):
        n = self.n = len(keys)
        self.array = np.r_[keys, L(0)]
        size = 2 ** max(1, int(3.6 * n)).bit_length()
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


def reduce_keys(keys, table):
    t = table.find(keys)
    z = np.flatnonzero(t == table.n)
    while len(z):
        x, d, y, e = split(keys[z])
        a, b = length[x], length[y]
        check(np.all((a > K) | (b > K)))
        take = (b <= K) | (
            (a > K) & (a + 2 * np.bitwise_count(d) >= b + 2 * np.bitwise_count(e))
        )
        k = key(
            *restrict(x, d, tail[a - take, d]),
            *restrict(y, e, tail[b - (~take), e]),
        )
        t[z] = res = table.find(k)
        keep = res == table.n
        z = z[keep]
        if len(z):
            keys[z] = k[keep]
    return t


def make_graph(keys):
    n = len(keys)
    table = Table(keys)
    dest = np.full((n, 12), n, np.int32)
    mark = np.full((n, 12), 255, np.uint8)
    for i in range(0, n, 32768):
        for col, r, cat, raw in outgoing(keys[i : i + 32768]):
            dest[i + r, col] = reduce_keys(primary(raw), table)
            mark[i + r, col] = cat
    return dest, mark, table


def weights(c, alpha, cy=None):
    y = c if cy is None else cy
    p = np.zeros(256, dtype=np.float64)
    p[:5] = c
    p[5:10] = y
    p[15:20] = np.asarray(c) * 0.5
    p[20:25] = np.asarray(y) * 0.5
    p[30:55] = (np.outer(c, y) * alpha).ravel()
    return p


def power(dest, mark, weights, steps, dual=False, index=0, f32=False, v_init=None):
    n = len(dest)
    dt = np.float32 if f32 else np.float64
    wt = weights.astype(dt)
    v = np.ones(n + 1, dtype=dt) if v_init is None else v_init.astype(dt, copy=True)
    v[n] = 0
    u = None
    if dual:
        u = np.zeros(n + 1, dtype=dt)
        u[index] = 1
    w = np.empty(n, dtype=dt)
    for step in range(steps):
        for i in range(0, n, 131072):
            sl = slice(i, min(i + 131072, n))
            w[sl] = np.einsum("ij,ij->i", v[dest[sl]], wt[mark[sl]])
        if step == steps - 1:
            ratios = w.astype(np.float64) / v[:-1].astype(np.float64)
            log(
                "power",
                n,
                np.round([ratios.min(), ratios.mean(), ratios.max()], 8),
            )
        v[:-1] = w / dt(float(w.max()))
        if dual:
            left = np.zeros(n + 1, dtype=np.float64)
            for j in range(0, n, 524288):
                sl = slice(j, min(j + 524288, n))
                mw = wt[mark[sl]].astype(np.float64) * u[:-1][sl, None]
                left += np.bincount(dest[sl].ravel(), mw.ravel(), minlength=n + 1)
            left[-1] = 0.0
            s_u = float(left[:-1].sum())
            if s_u > 0:
                left[:-1] /= s_u
            u = left.astype(dt)
    return u, v


def price(x, d, y, e, ad):
    a, b = length[x], length[y]
    c = (x >> (2 * (a - 1))) & 3
    r = (
        ad * np.bitwise_count(d)
        + 0.25 * a
        + 0.25 * (np.bitwise_count(pm[c, x]).astype(float) - 1)
        + 0.45 * ((occupied(y, e, b) >> c) & 1)
    )
    r[a == K] = 0
    return r


def penalty(k):
    x, d, y, e = split(k)
    p = price(x, d, y, e, 0.94)
    q = price(y, e, x, d, 0.94)
    return np.exp(-np.maximum(p, q) - 0.25 * np.minimum(p, q))


def enlarge_streamed(keys, dest, mark, table, weights, u, v, want):
    n = len(keys)
    B = 4 if n > 400000 else 1
    ranked_k = []
    ranked_g = []
    wt = weights.astype(np.float64)
    u64 = u.astype(np.float64)
    v64 = v.astype(np.float64)
    bk_list = [[] for _ in range(B)]
    bf_list = [[] for _ in range(B)]
    for i in range(0, n, 65536):
        sl_end = min(i + 65536, n)
        for col, r, cat, raw in outgoing(keys[i:sl_end]):
            k = primary(raw)
            rows_idx = i + r
            t = dest[rows_idx, col]
            is_miss = table.array[t] != k
            if not np.any(is_miss):
                continue
            km = k[is_miss]
            rm = rows_idx[is_miss]
            cm = cat[is_miss]
            tm = t[is_miss]
            bid = ((km * L(0x9E3779B97F4A7C15)) >> L(57)) % B
            fm = u64[rm] * wt[cm] * v64[tm]
            for bl in range(B):
                sel = bid == bl
                if np.any(sel):
                    bk_list[bl].append(km[sel])
                    bf_list[bl].append(fm[sel])
    for bl in range(B):
        if not bk_list[bl]:
            continue
        k = np.concatenate(bk_list[bl])
        f = np.concatenate(bf_list[bl])
        bk_list[bl] = bf_list[bl] = None
        ord_ix = k.argsort(kind="stable")
        k = k[ord_ix]
        cuts = np.r_[0, 1 + np.flatnonzero(k[:-1] != k[1:])]
        gain = np.add.reduceat(f[ord_ix], cuts)
        k = k[cuts]
        del f, ord_ix, cuts
        for j in range(0, len(k), 250000):
            sl = slice(j, j + 250000)
            gain[sl] *= penalty(k[sl])
        t_keep = min(len(gain), max(1, (2 * want) // B))
        ix = np.argpartition(-gain, t_keep - 1)[:t_keep]
        ranked_k.append(k[ix])
        ranked_g.append(gain[ix])
        del k, gain, ix
    ks = np.concatenate(ranked_k)
    scores = np.concatenate(ranked_g)
    add = min(want, int(np.count_nonzero(scores)))
    return np.r_[keys, ks[np.argpartition(-scores, add - 1)[:add]]]


def omissions(allow):
    global subsetstarts, count, trimmed, compact, packed, holemask
    subsetstarts = np.zeros((H + 1, F), np.int32)
    count = np.zeros_like(subsetstarts)
    rows = []
    for n in range(K, H + 1):
        for d in range(1 << n):
            subsetstarts[n, d] = len(rows)
            needed = d & ((1 << K) - 1)
            for mask in reversed(range(1 << (n - K))):
                total = K
                last = K - 1
                drops = needed
                for j in range(K, n):
                    if (mask >> (j - K)) & 1:
                        bit = ((d % (1 << (j + 1))) >> (last + 1)).bit_count()
                        if bit > 1:
                            break
                        drops |= bit << total
                        last = j
                        total += 1
                else:
                    if mask and (drops >> (total - 1)):
                        continue
                    if (last + 1 - total) > allow:
                        continue
                    rows.append((mask, drops, ((1 << (last + 1 - K)) - 1) ^ mask))
                    count[n, d] += 1
    trimmed, compact, holemask = np.array(rows, U).T
    packed = np.zeros((1 << (H - K), 4 ** (H - K)), U)
    allwords = np.arange(4 ** (H - K), dtype=U)
    for mask in range(len(packed)):
        w = np.ones(len(allwords), U)
        for j in range(H - K - 1, -1, -1):
            if (mask >> j) & 1:
                w = 4 * w + ((allwords >> (2 * j)) & 3)
        packed[mask] = w


def squash(x, t):
    return (
        (packed[trimmed[t], (x >> (2 * K)) % (4 ** (H - K))] << (2 * K)) | (x % (4**K)),
        compact[t],
    )


def choices(raw, db, old):
    """Enumerate one-arm alternatives for each raw successor, grouped by row."""
    x, d, a, y, e, b = raw
    a = tail[a, d]
    b = tail[b, e]
    x, d = restrict(x, d, a)
    y, e = restrict(y, e, b)
    na = count[a, d] - 1
    nb = count[b, e] - 1
    reps = na + nb
    r = np.repeat(np.arange(len(x), dtype=np.int32), reps)
    if not len(r):
        return r, r, r
    start = np.cumsum(reps, dtype=np.int32) - reps
    j = np.arange(len(r), dtype=np.int32) - start[r]
    # Decreasing masks put the intact (trimmed) arm first in each list.
    # Modify either arm and leave the other intact.
    s = subsetstarts[a, d][r] + np.maximum(j - nb[r] + 1, 0)
    t = subsetstarts[b, e][r] + np.where(j < nb[r], j + 1, 0)
    k = key(*squash(x[r], s), *squash(y[r], t))
    p = db.find(k)
    ix = np.flatnonzero((p != db.n) & (p != old[r]))
    mask = holemask[s[ix]] + (holemask[t[ix]] << (H - K))
    return r[ix], p[ix], mask


def improve(keys, dest, db, v):
    # Targets and hole codes share a 32-bit word. Within each sorted batch
    # the row gaps usually fit a byte. Use two bytes for a wide gap.
    check(len(keys) < 1 << 24)
    holes = np.zeros_like(dest, dtype=np.uint16)
    codes = np.zeros(1 << 14, np.int32)
    codes[1 << np.arange(14)] = np.arange(1, 15)
    opts = []

    def save(row, target):
        gaps = np.diff(row, prepend=0)
        check(gaps.min() >= 0 and gaps.max() < 16384)
        opts.append(
            (i, col, gaps.astype(np.uint8 if gaps.max() < 256 else np.uint16), target)
        )

    for i in range(0, len(keys), 16384):
        for col, r, cat, raw in outgoing(keys[i : i + 16384]):
            old = dest[i + r, col]
            ix, p, h = choices(raw, db, old)
            if not len(ix):
                continue
            # Select the first policy now. Retain nearby alternatives,
            # always retaining the prefix-only choice for these rows.
            rows = r[ix]
            best = v[old]
            np.minimum.at(best, ix, v[p])
            z = np.flatnonzero(v[p] == best[ix])
            # Resolve equal minima explicitly before writing destinations and witnesses.
            if len(z):
                z = z[np.r_[ix[z[1:]] != ix[z[:-1]], True]]
            dest[i + rows[z], col] = p[z]
            holes[i + rows[z], col] = h[z]
            near = best * 1.002
            z = np.flatnonzero(v[p] <= near[ix])
            if len(z):
                options = p[z] | (codes[h[z]] << 24)
                save(rows[z], options)
            z = np.unique(ix[z])
            if len(z):
                save(r[z], old[z])
        if i % 1048576 == 0:
            log("projected through block", i)
    log("alternatives", sum(len(m[2]) for m in opts))
    return holes, opts


def update(dest, holes, v, opts):
    # Each batch is sorted by source. Among its strict improvements use a
    # minimizing target. Ties may be resolved by any one consistent witness.
    masks = np.array([0] + [1 << j for j in range(14)], np.uint16)
    num = 0
    for i, col, gaps, opt in opts:
        row = np.cumsum(gaps, dtype=np.int32)
        edge = dest[i:, col]
        p = opt & 0xFFFFFF
        cost = v[p]
        z = np.flatnonzero(cost < v[edge[row]])
        if len(z):
            r = row[z]
            off = np.r_[0, 1 + np.flatnonzero(r[1:] != r[:-1])]
            best = np.minimum.reduceat(cost[z], off)
            j = z[cost[z] == np.repeat(best, np.diff(np.r_[off, len(r)]))]
            j = j[np.r_[row[j[1:]] != row[j[:-1]], True]]
            edge[row[j]] = p[j]
            holes[i:, col][row[j]] = masks[opt[j] >> 24]
            num += len(off)
    log("rerouted", num)


def strip_unreachable(keys, root_idx, dest, mark, holes, v):
    n = len(keys)
    reach = np.zeros(n + 1, dtype=bool)
    reach[root_idx] = True
    frontier = np.array([root_idx], dtype=np.int32)
    while len(frontier):
        nxt = dest[frontier].ravel()
        nxt = nxt[nxt < n]
        nm = ~reach[nxt]
        if not np.any(nm):
            break
        frontier = np.unique(nxt[nm])
        reach[frontier] = True
    alive = np.flatnonzero(reach[:n])
    remap = np.full(n + 1, len(alive), dtype=np.int32)
    remap[alive] = np.arange(len(alive), dtype=np.int32)
    log("reachable", len(alive))
    nkeys = keys[alive]
    nroot = int(remap[root_idx])
    # Compact in ascending order. The j-th survivor has index at least j,
    # so after taking the current block no write can touch a future source.
    size = len(alive)
    for i in range(0, size, 65536):
        sl = slice(i, min(i + 65536, size))
        rows = alive[sl]
        dest[sl] = remap[dest[rows]]
        mark[sl] = mark[rows]
        holes[sl] = holes[rows]
    nv = np.r_[v[alive].astype(np.float64), 0.0]
    return nkeys, nroot, dest[:size], mark[:size], holes[:size], nv



def build_cover(n, wt):
    """Flow-guided growth, four policy updates, then reachability from 00/00."""
    keys = seed()
    index = int(
        np.flatnonzero(
            keys == key(np.array([4**K], U), 2**K - 1, np.array([4**K], U), 2**K - 1)[0]
        )[0]
    )
    while len(keys) < n:
        dest, mark, db = make_graph(keys)
        u, v = power(dest, mark, wt, 17, True, index, True)
        want = min(n - len(keys), int(2.065 * len(keys)))
        keys = enlarge_streamed(keys, dest, mark, db, wt, u, v, want)
        log("grow", len(keys))
        del dest, mark, db, u, v
    dest, mark, db = make_graph(keys)
    _, v = power(dest, mark, wt, 17, f32=True)
    omissions(1)
    holes, opts = improve(keys, dest, db, v)
    del db
    for steps in (15, 11, 8, 7):
        _, v = power(dest, mark, wt, steps, f32=True, v_init=v)
        update(dest, holes, v, opts)
    del opts
    log("projection search complete")
    _, v = power(dest, mark, wt, 7, f32=True, v_init=v)

    return strip_unreachable(keys, index, dest, mark, holes, v)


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


def backtrack_tests():
    """True LCS table. Test all tie branches for short words, sampled paths for longer ones."""
    import random

    rng = random.Random(943103)
    # Scalar table lookups keep the test independent of outgoing().
    scan = cross.tolist()

    def trial(x, y, exhaustive):
        x = (0, 0) + x
        y = (0, 0) + y
        dp = [[0] * (len(y) + 1)]
        for a in x:
            prev = dp[-1]
            row = [0]
            for j, b in enumerate(y):
                row.append(prev[j] + 1 if a == b else max(prev[j + 1], row[-1]))
            dp.append(row)

        def arm(i, j, vertical, c):
            word, n = (x, i) if vertical else (y, j)
            mask = bits = 0
            for h in range(min(n, H)):
                mask |= (word[n - h - 1] == c) << h
                diff = (
                    dp[i - h][j] - dp[i - h - 1][j]
                    if vertical
                    else dp[i][j - h] - dp[i][j - h - 1]
                )
                bits |= diff << h
            return scan[bits][mask]

        todo = [(len(x), len(y), False)]
        seen = set()
        while todo:
            i, j, future = todo.pop()
            if (i, j, future) in seen or i == j == K:
                continue
            seen.add((i, j, future))
            level = dp[i][j]
            left = dp[i - 1][j] == level
            down = dp[i][j - 1] == level
            if not (left or down):
                check(
                    i > K
                    and j > K
                    and x[i - 1] == y[j - 1]
                    and dp[i - 1][j - 1] + 1 == level
                )
                c = x[i - 1]
                check(
                    arm(i - 1, j - 1, True, c) < F and arm(i - 1, j - 1, False, c) < F
                )
                todo.append((i - 1, j - 1, True))
                continue
            if future:
                occupied_true = set()
                a, b = i, j
                while a and dp[a - 1][j] == level:
                    a -= 1
                    occupied_true.add(x[a])
                while b and dp[i][b - 1] == level:
                    b -= 1
                    occupied_true.add(y[b])
                check(len(occupied_true) < 4)
                if left:
                    q = arm(i - 1, j, False, x[i - 1])
                    check(q < F and (down or q & 1))
                if down:
                    p = arm(i, j - 1, True, y[j - 1])
                    check(p < F and (left or p & 1))
            if left and down and not exhaustive:
                left = rng.getrandbits(1)
                down = not left
            if left:
                check(i > K)
                todo.append((i - 1, j, future))
            if down:
                check(j > K)
                todo.append((i, j - 1, future))

    words = [w for n in range(5) for w in itertools.product(range(4), repeat=n)]
    for x in words:
        for y in words:
            trial(x, y, True)
    for _ in range(25000):
        trial(
            tuple(rng.choices(range(4), k=rng.randint(10, 42))),
            tuple(rng.choices(range(4), k=rng.randint(10, 42))),
            False,
        )
    log("DP tests passed", len(words) ** 2, "exhaustive pairs and 25000 random pairs")


def retained(word, drops, n, hole):
    """Delete the indicated internal letter. Return the admissible width range too."""
    w = word.copy()
    d = drops.copy()
    hi = n.copy()
    lo = np.full_like(n, K)
    j = np.flatnonzero(hole)
    if len(j):
        bit = hole[j].astype(U) << K
        check(np.all((bit & (bit - 1)) == 0))
        pos = np.bitwise_count(bit - 1).astype(U)
        check(np.all(pos + 1 < n[j]))
        lo[j] = pos + 1
        hi[j] -= 1
        # Combine two consecutive drops into the older retained letter.
        z = drops[j]
        check(np.all((z & (z >> 1) & bit) == 0))
        d[j] = (z & (bit - 1)) | (z & bit) | ((z >> 1) & ~(bit - 1))
        mask = bit * bit - 1
        w[j] = (word[j] & mask) | ((word[j] >> 2) & ~mask)
    return w, d, lo, hi


def verify_cover(keys, root, dest, marks, holes):
    """Reconstruct labeled transitions independently of the search and its hash tables."""
    n = len(keys)
    check(0 <= root < n and dest.shape == marks.shape == holes.shape == (n, 12))
    check(dest.min() >= 0 and dest.max() <= n and holes.max() < (1 << 14))
    check(tuple(map(int, split(keys[root]))) == (16, 3, 16, 3))
    for i in range(0, n, 65536):
        x, d, y, e = split(keys[i : i + 65536])
        for w, z in ((x, d), (y, e)):
            check(np.all(w < len(length)))
            a = length[w]
            check(
                np.all(
                    (a >= K) & (a <= H) & (w >= 4**a) & (w < 2 * 4**a) & (z < 1 << a)
                )
            )
    edges = ties = 0
    for i in range(0, n, 32768):
        sl = slice(i, i + 32768)
        x, d, y, e = split(keys[sl])
        a, b = length[x], length[y]
        for c in range(4):
            p = cross[d, pm[c, x]]
            q = cross[e, pm[c, y]]
            for op in range(3):
                col = 3 * c + op
                X, D, A = x, p, a
                Y, E, B = y, q, b
                if op != 1:
                    X, A = 4 * x + c, a + 1
                    D = d * 2 if op == 0 else 2 * p + 1
                if op != 0:
                    Y, B = 4 * y + c, b + 1
                    E = e * 2 if op == 1 else 2 * q + 1
                if op == 2:
                    live = (p < F) & (q < F)
                    cost = 30 + 5 * shapeid[X & 63] + shapeid[Y & 63]
                else:
                    crossed = E if op == 0 else D
                    live = (crossed < F) & (
                        (occupied(X, D, A) | occupied(Y, E, B)) < 15
                    )
                    cost = (
                        shapeid[(X if op == 0 else Y) & 63]
                        + 5 * (op == 1)
                        + 15 * ((crossed & 1) == 0)
                    )
                    ties += int(np.count_nonzero(live & (cost >= 15)))
                check(np.array_equal(dest[sl, col] != n, live))
                check(np.array_equal(marks[sl, col], np.where(live, cost, 255)))
                r = np.flatnonzero(live)
                edges += len(r)
                target = keys[dest[i + r, col]]
                tx, _, ty, _ = split(target)
                width_x, width_y = length[tx], length[ty]
                gap = holes[i + r, col]
                u, f, lo, hi = retained(X[r], D[r], A[r], gap & 127)
                w, g, low, high = retained(Y[r], E[r], B[r], gap >> 7)

                # The witness may exchange the two arms. Try both width assignments.
                def realizes(a1, b1):
                    ok = (lo <= a1) & (a1 <= hi) & (low <= b1) & (b1 <= high)
                    return ok & (
                        key(*restrict(u, f, a1), *restrict(w, g, b1)) == target
                    )

                check(np.all(realizes(width_x, width_y) | realizes(width_y, width_x)))
    log(
        "cover",
        n,
        "rows",
        edges,
        "edges",
        ties,
        "half charges",
        np.count_nonzero(holes),
        "holes",
    )


def certify(dest, marks, v, costs, alpha, bound, costsy=None):
    costsy = list(costs) if costsy is None else list(costsy)
    check(
        len(costs) == 5
        and len(costsy) == 5
        and min(costs) > 0
        and min(costsy) > 0
        and 4 * max(costs) <= 1
        and 4 * max(costsy) <= 1
        and alpha > 1
    )
    scale, cap = 10**9, 2**31
    rates = [Fraction(0)] * 256
    rates[0:5] = costs
    rates[5:10] = costsy
    rates[15:20] = [c / 2 for c in costs]
    rates[20:25] = [c / 2 for c in costsy]
    rates[30:55] = [alpha * x * y for x in costs for y in costsy]
    ceiling = [-(-z.numerator * scale // z.denominator) for z in rates]
    check(12 * max(ceiling) * cap < 2**63 and cap * scale < 2**63)
    price = np.array(ceiling, np.int64)
    vec = np.rint(cap * v / v.max()).astype(np.int64)
    check(
        len(vec) == len(dest) + 1
        and vec[-1] == 0
        and vec[:-1].min() > 0
        and vec.max() <= cap
    )
    slack = 2**63
    for i in range(0, len(dest), 65536):
        sl = slice(i, min(len(dest), i + 65536))
        total = (price[marks[sl]] * vec[dest[sl]]).sum(axis=1, dtype=np.int64)
        slack = min(slack, int((vec[sl] * scale - total).min()))
    log(
        "minimum slack",
        slack,
        "minimum coordinate",
        int(vec[:-1].min()),
        "max price",
        max(ceiling),
    )
    check(slack > 0)
    product = Fraction(1)
    for multiplicity, c, d in zip(freq, costs, costsy):
        check(multiplicity % 4 == 0)
        product *= (4 * c) ** (int(multiplicity) // 4)
        product *= (4 * d) ** (int(multiplicity) // 4)
    p, q = bound.numerator, bound.denominator
    check(
        alpha.numerator ** (16 * p) * product.numerator**q
        > alpha.denominator ** (16 * p) * product.denominator**q
    )
    check(0 < bound < Fraction(456, 677))
    log("strict rational comparison passed")
    print(json.dumps({"interval": ["0", str(bound)]}))


def main():
    study()
    build()
    local_checks()
    backtrack_tests()
    guide = np.array([187435, 175675, 166419, 156466, 157655]) * 1e-6
    keys, root, dest, marks, holes, v = build_cover(6100000, weights(guide, 3.49))
    verify_cover(keys, root, dest, marks, holes)
    del keys, holes
    alpha = Fraction(31297, 10000)
    costs = [Fraction(x, 10**8) for x in [19524041, 19485808, 19118920, 18427601, 18965083]]
    costsy = [Fraction(x, 10**8) for x in [19328633, 17102590, 15630021, 14404901, 14298801]]
    _, v = power(
        dest,
        marks,
        weights(np.array(costs, float), float(alpha), np.array(costsy, float)),
        46,
        v_init=v,
    )
    certify(dest, marks, v, costs, alpha, Fraction(267, 400), costsy=costsy)


if __name__ == "__main__":
    main()

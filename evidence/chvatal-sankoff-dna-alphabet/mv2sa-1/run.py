"""Certified upper bound on the four-letter Chvatal-Sankoff constant gamma_4.

Builds on woud420-2 (#3266) and prior work (#3025, #1883, #1762, PR #234) with:
  1. Zero-materialization chunked power iteration and streamed enlargement
     (cutting peak memory well below 2 GiB).
  2. Post-omission stationary-mass pruning and regrowth (replacing low-mass states
     with higher-flow missed states before the final two-pass drop-transfer cover).
  3. Exact BFS reachability stripping from the anchor root prior to verification
     and certification (removing unreachable states while preserving exact closure).
  4. Asymmetric 30-parameter four-letter pattern costs (cX[0..14] for X-steps and
     cY[0..14] for Y-steps), packed cleanly into uint8 edge codes 0..254.

Floating-point search and power iteration propose only a finite closed cover and
positive integer test vector. All local DP rules, transition/projection witnesses,
row inequalities Bv < v, and the final Jensen comparison are verified in exact
integer and rational arithmetic.
"""

import gc
import itertools
import json
import sys
import time
from fractions import Fraction

import numpy as np

H, K = 9, 3
F = 1 << H
U = np.uint32
L = np.uint64
T = time.monotonic()


def log(*parts):
    print(f"{time.monotonic() - T:6.2f}", *parts, file=sys.stderr, flush=True)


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
    # 15 X-single + 15 Y-single + 225 M-pairs = 255 codes (0..254); 255 = absent.
    check(len(freq) == 15 and 2 * len(freq) + len(freq) ** 2 == 255)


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


def key(x, d, y, e):
    t = fuse[order[x], order[y]]
    a = (transform[t, x] << H) | d
    b = (transform[t, y] << H) | e
    return (a.astype(L) << 32) | b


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
    """Enumerate all 12 labeled operations (c in 0..3, op in {X=0, Y=1, M=2}).

    Edge category encoding in uint8:
      0..14:   X single-step with X four-letter pattern u
      15..29:  Y single-step with Y four-letter pattern v
      30..254: M match-step with pair (u, v) encoded as 30 + 15*u + v
      255:     absent transition
    """
    x, d, y, e = split(states)
    a, b = length[x], length[y]
    for c in range(4):
        i, j = (x << 2) | c, (y << 2) | c
        p, q = cross[d, pm[c, x]], cross[e, pm[c, y]]
        u, v = shapeid[i % (4 ** (K + 1))], shapeid[j % (4 ** (K + 1))]
        for op in range(3):
            if op == 0:
                live = (q < F) & ((q & 1) != 0)
                X, D, Y, E = i, d << 1, y, q
                cat = u
            elif op == 1:
                live = p < F
                X, D, Y, E = x, p, j, e << 1
                cat = np.uint8(15) + v
            else:
                live = (p | q) < F
                X, D, Y, E = i, 2 * p + 1, j, 2 * q + 1
                cat = (np.uint16(30) + np.uint16(15) * u + v).astype(np.uint8)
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
        size = 2 ** max(1, int(2.2 * n)).bit_length()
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


def coeff_asym(cX, cY, alpha):
    p = np.zeros(256, dtype=np.float64)
    p[:15] = cX
    p[15:30] = cY
    p[30:255] = (np.outer(cX, cY) * alpha).ravel()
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
    p = price(x, d, y, e, 1.4)
    q = price(y, e, x, d, 1.26)
    return np.exp(-np.maximum(p, q) - 0.25 * np.minimum(p, q))


def enlarge_streamed(keys, dest, mark, table, weights, u, v, want):
    n = len(keys)
    B = 32 if n > 2000000 else 8 if n > 400000 else 1
    passes = 4 if n > 3000000 else 2 if n > 1000000 else 1
    b_per_pass = B // passes
    ranked_k = []
    ranked_g = []
    wt = weights.astype(np.float64)
    u64 = u.astype(np.float64)
    v64 = v.astype(np.float64)
    for p_idx in range(passes):
        b_lo = p_idx * b_per_pass
        b_hi = b_lo + b_per_pass
        bk_list = [[] for _ in range(b_per_pass)]
        bf_list = [[] for _ in range(b_per_pass)]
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
                in_p = (bid >= b_lo) & (bid < b_hi)
                if not np.any(in_p):
                    continue
                km = km[in_p]
                bid_loc = (bid[in_p] - b_lo).astype(np.int32)
                fm = u64[rm[in_p]] * wt[cm[in_p]] * v64[tm[in_p]]
                for bl in range(b_per_pass):
                    sel = bid_loc == bl
                    if np.any(sel):
                        bk_list[bl].append(km[sel])
                        bf_list[bl].append(fm[sel])
        for bl in range(b_per_pass):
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


def omissions(allow=2):
    global subsetstarts, count, trimmed, compact, packed, holemask
    subsetstarts = np.zeros((H + 1, F), np.int32)
    count = np.zeros_like(subsetstarts)
    rows = []
    for n in range(K, H + 1):
        for d in range(1 << n):
            subsetstarts[n, d] = len(rows)
            needed = d & ((1 << K) - 1)
            for mask in range(1 << (n - K)):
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
        (packed[trimmed[t], (x >> (2 * K)) % (4 ** (H - K))] << (2 * K))
        | (x % (4**K)),
        compact[t],
    )


def options(k, db, v):
    x, d, y, e = split(k)
    a, b = length[x], length[y]
    na, nb = count[a, d], count[b, e]
    reps = na * nb
    if reps.sum() > 450000:
        cut = len(k) // 2
        i, j = options(k[:cut], db, v)
        u, w = options(k[cut:], db, v)
        return np.r_[i, u], np.r_[j, w]
    r = np.repeat(np.arange(len(k), dtype=np.int32), reps)
    offsets = np.cumsum(reps, dtype=np.int32) - reps
    j = np.arange(len(r), dtype=np.int32) - offsets[r]
    s = subsetstarts[a, d][r] + j // nb[r]
    t = subsetstarts[b, e][r] + j % nb[r]
    u, w = squash(x[r], s), squash(y[r], t)
    p = db.find(key(*u, *w))
    best = np.minimum.reduceat(v[p], offsets)
    pick = np.flatnonzero(v[p] == best[r])
    pick = pick[np.r_[True, np.diff(r[pick]) != 0]]
    gaps = (holemask[s[pick]] + (holemask[t[pick]] << (H - K))).astype(np.uint16)
    return p[pick], gaps


def extend(keys, dest, holes, db, est, missed_only=False):
    n = len(keys)
    est[-1] = np.inf
    chunk = 32768 if missed_only else 16384
    for i in range(0, n, chunk):
        sl = slice(i, min(i + chunk, n))
        rows = np.zeros_like(dest[sl], dtype=L)
        for col, r, _, raw in outgoing(keys[sl]):
            k = primary(raw)
            if missed_only:
                miss = db.find(k) == db.n
                if np.any(miss):
                    rows[r[miss], col] = k[miss]
            else:
                rows[r, col] = k
        nz = np.flatnonzero(rows)
        for a in range(0, len(nz), 8192):
            ix = nz[a : a + 8192]
            p, gaps = options(rows.ravel()[ix], db, est)
            check(p.max() < n)
            dest[sl].ravel()[ix] = p
            if holes is not None:
                holes[sl].ravel()[ix] = gaps
    est[-1] = 0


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
    nkeys = keys[alive]
    nroot = int(remap[root_idx])
    ndest = remap[dest[alive]]
    nmark = mark[alive]
    nholes = holes[alive]
    nv = np.r_[v[alive].astype(np.float64), 0.0]
    return nkeys, nroot, ndest, nmark, nholes, nv


def build_cover(n_init, keep_frac, n_final, wt_guide):
    keys = seed()
    n_seed = len(keys)
    root = key(np.array([4**K], U), 2**K - 1, np.array([4**K], U), 2**K - 1)[0]
    index = int(np.flatnonzero(keys == root)[0])

    # Phase 1: grow to n_init
    while len(keys) < n_init:
        dest, mark, db = make_graph(keys)
        u, v = power(dest, mark, wt_guide, 18, dual=True, index=index, f32=True)
        want = min(n_init - len(keys), int(1.25 * len(keys)))
        keys = enlarge_streamed(keys, dest, mark, db, wt_guide, u, v, want)
        log("grow", len(keys))
        del dest, mark, db, u, v
        gc.collect()

    # Phase 2: post-omission stationary-mass prune (missed_only allow=1)
    dest, mark, db = make_graph(keys)
    _, v = power(dest, mark, wt_guide, 18, dual=False, f32=True)
    omissions(1)
    extend(keys, dest, None, db, v.astype(np.float64), missed_only=True)
    u, v = power(dest, mark, wt_guide, 18, dual=True, index=index, f32=True, v_init=v)
    del dest, mark, db
    gc.collect()
    mass = u[:-1] * v[:-1]
    del u, v
    keep_ns = int(keep_frac * (len(keys) - n_seed))
    top_ns = np.argpartition(-mass[n_seed:], keep_ns - 1)[:keep_ns]
    kept = np.r_[keys[:n_seed], keys[n_seed + top_ns]]
    del mass, top_ns, keys
    gc.collect()
    log("pruned to", len(kept))

    # Phase 3: regrow to n_final with allow=1 missed_only flow
    dest, mark, db = make_graph(kept)
    _, v = power(dest, mark, wt_guide, 18, dual=False, f32=True)
    extend(kept, dest, None, db, v.astype(np.float64), missed_only=True)
    u, v = power(dest, mark, wt_guide, 18, dual=True, index=index, f32=True, v_init=v)
    keys = enlarge_streamed(kept, dest, mark, db, wt_guide, u, v, n_final - len(kept))
    log("regrew to", len(keys))
    del dest, mark, db, u, v, kept
    gc.collect()

    # Phase 4: full two-pass drop-transfer projection cover + reachability strip
    dest, mark, db = make_graph(keys)
    _, v = power(dest, mark, wt_guide, 24, dual=False, f32=True)
    omissions(1)
    extend(keys, dest, None, db, v.astype(np.float64), missed_only=True)
    log("extend pass 1 done")
    _, v = power(dest, mark, wt_guide, 24, dual=False, f32=True, v_init=v)
    omissions(2)
    holes = np.zeros_like(mark, dtype=np.uint16)
    extend(keys, dest, holes, db, v.astype(np.float64), missed_only=False)
    log("extend pass 2 done")
    del db
    gc.collect()

    keys, index, dest, mark, holes, v = strip_unreachable(
        keys, index, dest, mark, holes, v
    )
    gc.collect()
    log("stripped to", len(keys), "reachable states")
    return keys, index, dest, mark, holes, v


def local_checks():
    """Verify the covering rules on the finite domain of the induction."""
    for north, west, same in itertools.product((0, 1), repeat=3):
        now = max(north, west, same)
        if now == west:
            step = 1
        elif now == north:
            check(now - west == 1)
            step = 0
        else:
            check(north == west == 0 and now == same == 1)
            step = 2
        for gain, drop in itertools.product((0, 1), repeat=2):
            if step != 2 and gain <= 0:
                check(gain == 0)
                if step == 0 and now - drop <= west:
                    check(drop == 1)
        if step == 2:
            check(now - north == now - west == 1)
    for p, q, c in itertools.product(range(16), range(16), range(4)):
        permitted = not ((p | q) & (1 << c))
        if permitted:
            check(p | q != 15)
        if (p | q) == 15:
            check((p >> c) & 1 or (q >> c) & 1)
    d, e = np.indices((F, F), dtype=np.int32)
    scores = [np.zeros_like(d)]
    for j in range(H):
        scores.append(scores[-1] - ((d >> j) & 1))
    child = scores[-1]
    rebuilt = np.zeros_like(d)
    for j in range(H - 1, -1, -1):
        cur = np.maximum(np.maximum(scores[j], child), scores[j + 1] + ((e >> j) & 1))
        bit = cur - child
        check(np.all((bit == 0) | (bit == 1)))
        rebuilt += bit * (1 << j)
        child = cur
    check(np.all((child == 0) | (child == 1)))
    check(np.array_equal(cross, rebuilt + F * child))
    for delta, gain, same in itertools.product((0, 1), repeat=3):
        v = max(delta, gain, same)
        for inc in range(3):
            args = [delta, gain, same]
            args[inc] += 1
            check(max(args) >= v)
        check(v - delta in (0, 1) and v - gain in (0, 1))
    for n in range(K, H + 2):
        for mask in range(1 << n):
            free = 0
            while free < n and ((mask >> free) & 1) == 0:
                free += 1
            check(common[n, mask] == 4**free)
    for n in range(K, H + 1):
        for d in range(1 << n):
            i = subsetstarts[n, d]
            for t in range(i, i + count[n, d]):
                keep = list(range(K)) + [
                    j for j in range(K, n) if (int(trimmed[t]) >> (j - K)) & 1
                ]
                q = int(compact[t])
                check(0 <= q < 1 << len(keep))
                for j, u in enumerate(keep):
                    check((q % (2 << j)).bit_count() == (d % (2 << u)).bit_count())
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
    recovered = np.zeros(len(freq), np.int64)
    for chars in itertools.product(range(4), repeat=4):
        a, b, c, d = chars
        f = shapeid[a + 4 * b + 16 * c + 64 * d]
        pattern = features[f]
        for i, j in itertools.product(range(4), repeat=2):
            check((chars[i] == chars[j]) == (pattern[i] == pattern[j]))
        recovered[f] += 1
    check(np.array_equal(freq, recovered))
    check(len(freq) == 15 and sum(freq) == 256)
    log("checked local rules")


def retained(word, drops, n, width, mask):
    x = 1 << (2 * width)
    d = np.zeros_like(drops)
    used = np.zeros_like(drops)
    prev = np.zeros_like(drops)
    for j in range(H):
        ok = used < width
        if j >= K:
            ok &= ((mask >> (j - K)) & 1) == 0
        if not np.any(ok):
            continue
        check(n[ok].min() > j)
        score = np.bitwise_count(drops[ok] % (2 << j)).astype(U)
        diff = score - prev[ok]
        check(diff.max() <= 1)
        x[ok] |= ((word[ok] >> (2 * j)) & 3) << (2 * used[ok])
        d[ok] |= diff << used[ok]
        prev[ok] = score
        used[ok] += 1
    check(np.array_equal(used, width))
    return x, d


def verify_cover(keys, index, dest, marks, holes):
    n = len(keys)
    check(0 <= index < n and dest.shape == marks.shape == holes.shape == (n, 12))
    check(holes.max() < 1 << (2 * (H - K)) and dest.min() >= 0 and dest.max() <= n)
    anchor = 4**K
    check(
        tuple(int(t) for t in split(keys[index]))
        == (anchor, 2**K - 1, anchor, 2**K - 1)
    )
    for i in range(0, n, 65536):
        k = keys[i : i + 65536]
        x, d, y, e = split(k)
        for word, bits in [(x, d), (y, e)]:
            a = length[word]
            check(
                np.all(
                    (a >= K)
                    & (a <= H)
                    & (word >= 4**a)
                    & (word < 2 * (4**a))
                    & (bits < 1 << a)
                )
            )
        check(np.array_equal(k, key(x, d, y, e)))
    for i in range(0, n, 32768):
        sl = slice(i, i + 32768)
        expected = np.full_like(marks[sl], 255)
        seen = set()
        for col, ix, cat, raw in outgoing(keys[sl]):
            check(col not in seen)
            seen.add(col)
            expected[ix, col] = cat
            t = dest[i + ix, col]
            check(np.all(t < n))
            gap = holes[i + ix, col]
            x, d, a, y, e, b = raw
            target = keys[t]
            tx, _, ty, _ = split(target)
            r, s = length[tx], length[ty]
            check(np.all((r <= a) & (s <= b)))
            actual = key(
                *retained(x, d, a, r, gap % 64), *retained(y, e, b, s, gap >> 6)
            )
            check(np.array_equal(actual, target))
        check(seen == set(range(12)))
        check(np.array_equal(marks[sl], expected))
        check(np.array_equal(dest[sl] == n, expected == 255))
    log(
        "checked cover",
        n,
        "rows",
        np.count_nonzero(dest != n),
        "edges",
        np.count_nonzero(holes),
        "marked skips",
    )


def certify(d, m, v, cX, cY, alpha, bound):
    check(alpha > 1 and len(cX) == 15 and len(cY) == 15)
    check(min(cX) > 0 and min(cY) > 0 and max(cX) * 4 <= 1 and max(cY) * 4 <= 1)
    scale = 10**9
    values = cX + cY + [x * y * alpha for x in cX for y in cY]
    check(len(values) == 255)
    ceil = [-(-x.numerator * scale // x.denominator) for x in values]
    cap = 2**31
    check(12 * max(ceil) * cap < 2**63 and cap * scale < 2**63)
    price_arr = np.zeros(256, np.int64)
    price_arr[: len(ceil)] = ceil
    vec = np.rint(cap * v / v.max()).astype(np.int64)
    check(vec[-1] == 0 and 0 < vec[:-1].min() and vec.max() <= cap)
    slack = 2**63
    n = len(d)
    for i in range(0, n, 65536):
        sl = slice(i, min(i + 65536, n))
        rhs = (price_arr[m[sl]] * vec[d[sl]]).sum(axis=1)
        slack = min(slack, int((vec[sl] * scale - rhs).min()))
    log("minimum integer slack", slack, "min vector", vec[:-1].min())
    check(slack > 0)
    # Exact Jensen comparison for asymmetric X/Y four-letter pattern costs:
    #   gamma_4 * log(A) + sum_s (f_s/256) * (log(4*cX_s) + log(4*cY_s)) <= 0.
    # Multiplying by 64*q gives:
    #   A^(64*p) * (prod_s (4*cX_s)^(f_s/4) * (4*cY_s)^(f_s/4))^q > 1  =>  gamma_4 < p/q.
    product = Fraction(1)
    for cnt, tx, ty in zip(freq, cX, cY):
        check(cnt % 4 == 0)
        exp = int(cnt) // 4
        product *= (4 * tx) ** exp * (4 * ty) ** exp
    p, q = bound.numerator, bound.denominator
    check(
        alpha.numerator ** (64 * p) * product.numerator**q
        > alpha.denominator ** (64 * p) * product.denominator**q
    )
    print(json.dumps({"interval": ["0", str(bound)]}))


def main():
    study()
    build()
    omissions(2)
    local_checks()
    guide = np.array(
        [
            0.185,
            0.177,
            0.171,
            0.166,
            0.166,
            0.161,
            0.158,
            0.156,
            0.152,
            0.148,
            0.148,
            0.153,
            0.147,
            0.148,
            0.148,
        ]
    )
    wt_guide = coeff_asym(guide, guide, 4.05)
    keys, root, d, m, holes, v_init = build_cover(5500000, 0.55, 6800000, wt_guide)
    verify_cover(keys, root, d, m, holes)
    del keys, holes
    gc.collect()

    alpha = Fraction(349, 100)
    cX = [
        Fraction(x, 10**6)
        for x in [
            193907,
            185321,
            180102,
            174348,
            174625,
            169971,
            166382,
            164806,
            160609,
            154970,
            155704,
            162260,
            155483,
            155521,
            156398,
        ]
    ]
    cY = [
        Fraction(x, 10**6)
        for x in [
            194448,
            185614,
            180337,
            174468,
            174720,
            170121,
            166435,
            164856,
            160714,
            155140,
            155744,
            162331,
            155520,
            155545,
            156439,
        ]
    ]
    wt_fin = coeff_asym(np.array(cX, float), np.array(cY, float), float(alpha))
    _, v = power(d, m, wt_fin, 65, dual=False, f32=False, v_init=v_init)
    certify(d, m, v, cX, cY, alpha, Fraction(456, 677))


if __name__ == "__main__":
    main()

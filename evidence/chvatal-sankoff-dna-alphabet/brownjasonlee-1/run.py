# SPDX-License-Identifier: Apache-2.0
# Four-symbol longest common subsequence. Adapted by brownjasonlee
# with OpenAI Codex (GPT-6) from justinehler-3, biology PR #1338,
# commit 4d589bf320ffd3e55d78c264557726ab4a5d92af.
# Changes: deterministic traceback and support pruning, different state
# budget and projection choices, fixed read-only graph for final certificate.
# Earlier work and the precise changes are credited in README.md.
import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
import gc
import itertools
import json
import resource
import sys
import time
from fractions import Fraction
from operator import index

if not __debug__:
    raise SystemExit(1)

import numpy as np

H, K = 10, 2
F = 1 << H
U = np.uint32
L = np.uint64
T0 = time.monotonic_ns()


def log(*parts):
    print(
        "ms wall and CPU",
        (time.monotonic_ns() - T0) // 10**6,
        time.process_time_ns() // 10**6,
        "rss_kib",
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
        t_hi, \
        t_lo, \
        t_sm, \
        HI_BITS, \
        order, \
        fuse, \
        fuse_flat, \
        common, \
        tail, \
        co, \
        popcnt, \
        ROOT_KEY
    d, e = np.indices((F, F), dtype=np.uint16)
    cross = np.zeros_like(d)
    gain = np.zeros_like(d)
    for j in range(H - 1, -1, -1):
        drop = (d >> np.uint16(j)) & np.uint16(1)
        value = drop | gain | ((e >> np.uint16(j)) & np.uint16(1))
        cross |= (value - gain) << np.uint16(j)
        gain = value - drop
    cross |= gain << np.uint16(H)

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
    fuse256 = np.zeros((256, 256), np.uint8)
    fuse256[: len(fuse), : len(fuse)] = fuse
    fuse_flat = fuse256.ravel()

    push = np.array([[compact((c,) + a) for a in seq] for c in range(4)], np.uint8)
    names = np.array([[p.index(c) for c in range(4)] for p in perms], U)

    # Factored L2-cache permutation tables (split at 5 letters = 10 bits):
    # For x >= 1024 (len >= 5): apply_perm(p, x) = t_hi[(p << HI_BITS) | (x >> 10)] | t_lo[(p << 10) | (x & 1023)]
    # For x < 1024 (len <= 4):  apply_perm(p, x) = t_sm[(p << 10) | x]
    HI_BITS = 2 * H + 1 - 10
    hi_bound = 1 << HI_BITS
    t_hi_2d = np.zeros((24, hi_bound), U)
    t_hi_2d[:, 1] = 1
    for j in range(1, H - 5 + 1):
        v = np.arange(4**j, 2 * 4**j, dtype=U)
        for p in range(24):
            t_hi_2d[p, v] = (t_hi_2d[p, v >> 2] << 2) | names[p, v & 3]
    t_sm_2d = t_hi_2d[:, :1024].copy()
    t_hi_2d <<= U(10)
    t_hi = t_hi_2d.ravel()
    t_sm = t_sm_2d.ravel()

    lo_v = np.arange(1024, dtype=U)
    t_lo_2d = np.zeros((24, 1024), U)
    for p in range(24):
        acc = np.zeros(1024, U)
        for j in range(5):
            acc |= names[p, (lo_v >> (2 * j)) & 3] << U(2 * j)
        t_lo_2d[p] = acc
    t_lo = t_lo_2d.ravel()
    del t_hi_2d, t_sm_2d, t_lo_2d

    bound = 2 << (2 * H)
    order = np.zeros(bound, np.uint8)
    length = np.zeros(bound, np.uint8)
    pm = np.zeros((4, bound), np.uint16)
    for j in range(1, H + 1):
        v = np.arange(4**j, 2 * 4**j, dtype=U)
        length[v] = j
        order[v] = push[v & 3, order[v >> 2]]
        for c in range(4):
            pm[c, v] = ((pm[c, v >> 2] << np.uint16(1)) | ((v & 3) == c).astype(np.uint16))
    prefix = np.array([sum(2**j for j in s) for s in seq], np.uint8)[order]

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

    popcnt = np.array([i.bit_count() for i in range(F)], dtype=np.uint8)

    co = np.zeros(bound, U)
    for i0 in range(1, bound, 65536):
        i1 = min(i0 + 65536, bound)
        v = np.arange(i0, i1, dtype=U)
        p = fuse[order[v], 0]
        cw = apply_perm(p, v)
        co[i0:i1] = (cw << U(8)) | order[v].astype(U)

    ROOT_KEY = direct(np.array([16], U), np.array([3], U), np.array([16], U), np.array([3], U))[0]


def apply_perm(p, x):
    p32 = p.astype(U)
    hi = x >> U(10)
    res = t_hi[(p32 << U(HI_BITS)) | hi] | t_lo[(p32 << U(10)) | (x & U(1023))]
    sm = np.flatnonzero(hi == 0)
    if sm.size:
        res[sm] = t_sm[(p32[sm] << U(10)) | x[sm]]
    return res


def direct(x, d, y, e):
    t = fuse[order[x], order[y]]
    a = (apply_perm(t, x) << U(H)) | d.astype(U)
    b = (apply_perm(t, y) << U(H)) | e.astype(U)
    return (a.astype(L) << L(32)) | b.astype(L)


def key(x, d, y, e):
    return np.minimum(direct(x, d, y, e), direct(y, e, x, d))


def fast_key(x, d, y, e, route=False):
    a, b = co[x], co[y]
    xx = ((a >> U(8)) << U(H)) | d
    yy = ((b >> U(8)) << U(H)) | e
    a0 = a & U(255)
    b0 = b & U(255)
    swap = yy < xx
    f1 = fuse_flat[np.where(swap, (b0 << U(8)) | a0, (a0 << U(8)) | b0)]
    y_pick = np.where(swap, x, y)
    e_pick = np.where(swap, d, e)
    tp1 = apply_perm(f1, y_pick)
    lo1 = (tp1 << U(H)) | e_pick
    res = (np.minimum(xx, yy).astype(L) << L(32)) | lo1.astype(L)
    if route:
        act = np.where(swap, f1 + np.uint8(24), f1)
    eq = np.flatnonzero(xx == yy)
    if len(eq):
        ae, be = a0[eq], b0[eq]
        fba = fuse_flat[(be << U(8)) | ae]
        tp2 = apply_perm(fba, x[eq])
        lo2 = (tp2 << U(H)) | d[eq]
        win2 = lo2 < lo1[eq]
        if np.any(win2):
            ew = eq[win2]
            res[ew] = (xx[ew].astype(L) << L(32)) | lo2[win2].astype(L)
            if route:
                act[ew] = fba[win2] + np.uint8(24)
    return (res, act) if route else res


def split(k):
    x, y = (k >> L(32)).astype(U), k.astype(U)
    return x >> U(H), x & U(F - 1), y >> U(H), y & U(F - 1)


def occupied(x, d, a):
    m = common[a, d]
    w = (x & (m - U(1))) | m
    return np.where(m == U(1), np.uint8(0), prefix[w >> U(2)] | (np.uint8(1) << (w & U(3)).astype(np.uint8)))


def restrict(x, d, a):
    m = U(1) << (U(2) * a)
    return (x & (m - U(1))) | m, d & ((U(1) << a) - U(1))


def seed():
    chars = np.arange(4**K, 2 * 4**K, dtype=U)
    bits = np.arange(2**K, dtype=U)
    X, D_, Y, E_ = np.broadcast_arrays(*np.ix_(chars, bits, chars, bits))
    k = np.unique(key(X.ravel(), D_.ravel(), Y.ravel(), E_.ravel()))
    x, d, y, e = split(k)
    ok = ((d & e & U(1)) == 0) | ((x & U(3)) == (y & U(3)))
    ok &= (occupied(x, d, K) | occupied(y, e, K)) != 15
    return k[ok].copy()


def outgoing(states):
    """Full single costs 0..4, halves 15..19, match pairs 30..54, absent 255."""
    x, d, y, e = split(states)
    a, b = length[x].astype(U), length[y].astype(U)
    for c in range(4):
        i, j = (x << U(2)) | U(c), (y << U(2)) | U(c)
        p = cross[d, pm[c, x]].astype(U)
        q = cross[e, pm[c, y]].astype(U)
        u, v = shapeid[i % (4 ** (K + 1))], shapeid[j % (4 ** (K + 1))]
        for op in range(3):
            if op == 0:
                live = q < F
                X, D_, Y, E_ = i, d << U(1), y, q
                cat = u + np.uint8(15) * ((q & U(1)) == 0)
            elif op == 1:
                live = p < F
                X, D_, Y, E_ = x, p, j, e << U(1)
                cat = v + np.uint8(15) * ((p & U(1)) == 0)
            else:
                live = (p | q) < F
                X, D_, Y, E_ = i, U(2) * p + U(1), j, U(2) * q + U(1)
                cat = (np.uint16(30) + np.uint16(5) * u + v).astype(np.uint8)
            A, B = a + U(op != 1), b + U(op != 0)
            if op != 2:
                live &= (occupied(X, D_, A) | occupied(Y, E_, B)) != 15
            r = np.flatnonzero(live)
            yield c * 3 + op, r, cat[r], (X[r], D_[r], A[r], Y[r], E_[r], B[r])


def primary(raw, route):
    x, d, a, y, e, b = raw
    return fast_key(*restrict(x, d, tail[a, d]), *restrict(y, e, tail[b, e]), route=route)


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
        n = self.n
        bsize = max(1024, (self.mask + 1) // 4)  # uint16 buckets -> (mask+1)//2 bytes total
        self.bp = 64 - (bsize - 1).bit_length()
        v = np.arange(4096, dtype=U)
        self.bmask = ((U(1) << (v & U(15))) | (U(1) << ((v >> U(4)) & U(15))) | (U(1) << ((v >> U(8)) & U(15)))).astype(np.uint16)
        self.bloom = np.zeros(bsize, dtype=np.uint16)
        for i in range(0, n, 65536):
            chunk = self.array[i : min(i + 65536, n)]
            h = chunk * L(0x8E39912263E2E6C1)
            np.bitwise_or.at(self.bloom, (h >> L(self.bp)).astype(U), self.bmask[(h >> L(20)).astype(U) & U(4095)])

    def filtered_hits(self, k):
        h = k * L(0x8E39912263E2E6C1)
        bm = self.bmask[(h >> L(20)).astype(U) & U(4095)]
        m1 = np.flatnonzero((self.bloom[(h >> L(self.bp)).astype(U)] & bm) == bm)
        if not len(m1):
            return m1, m1
        fm = self.find(k[m1])
        ok = fm != self.n
        return m1[ok], fm[ok]


def reduce_keys(keys, table, t, action=None):
    z = np.flatnonzero(t == table.n)
    while len(z):
        x, d, y, e = split(keys[z])
        a, b = length[x].astype(U), length[y].astype(U)
        check(np.all((a > K) | (b > K)))
        take = (b <= K) | ((a > K) & (a + U(2) * popcnt[d] >= b + U(2) * popcnt[e]))
        k = fast_key(
            *restrict(x, d, tail[a - take, d]),
            *restrict(y, e, tail[b - (~take), e]),
            route=action is not None,
        )
        if action is not None:
            k, act = k
            action[z] = COMPOSE[action[z], act]
        t[z] = res = table.find(k)
        keep = res == table.n
        z = z[keep]
        if len(z):
            keys[z] = k[keep]
    return t


def make_graph(keys, table=None):
    collecting = table is None
    n = len(keys)
    if table is None:
        table = Table(keys)
        esc_k = []
        esc_s = []
        buf_k = np.empty(131072, L)
        buf_s = np.empty(131072, np.int32)
        bpos = 0
    dest = np.full((n, 12), n, np.int32)
    mark = np.full((n, 12), 255, np.uint8)

    if not collecting:
        escapes = np.zeros(n, np.uint16)
        action = np.zeros_like(mark)
    for i in range(0, n, 65536):
        for col, r, cat, raw in outgoing(keys[i : i + 65536]):
            if collecting:
                k = primary(raw, False)
                act = None
            else:
                k, act = primary(raw, True)
            t = table.find(k)
            miss = np.flatnonzero(t == n)
            if collecting:
                mk = k[miss]
                ms = ((i + r[miss]) * 12 + col).astype(np.int32)
                off = 0
                nm = len(mk)
                while off < nm:
                    take = min(131072 - bpos, nm - off)
                    buf_k[bpos : bpos + take] = mk[off : off + take]
                    buf_s[bpos : bpos + take] = ms[off : off + take]
                    bpos += take
                    off += take
                    if bpos == 131072:
                        esc_k.append(buf_k)
                        esc_s.append(buf_s)
                        buf_k = np.empty(131072, L)
                        buf_s = np.empty(131072, np.int32)
                        bpos = 0
            else:
                escapes[i + r[miss]] |= 1 << col
            dest[i + r, col] = reduce_keys(k, table, t, act)
            if act is not None:
                action[i + r, col] = act
            mark[i + r, col] = cat
    if collecting:
        if bpos:
            esc_k.append(buf_k[:bpos].copy())
            esc_s.append(buf_s[:bpos].copy())
        del buf_k, buf_s
        escapes = list(zip(esc_k, esc_s))
    return dest, adjust(keys, mark), escapes if collecting else (escapes, action)


base = [18937073, 16731275, 16809111, 16731275, 15922344]
D = 10**9


def rates():
    p = np.zeros(256, np.int64)
    p[:5] = [x * 10 for x in base]
    p[15:20] = p[:5] // 2
    p[30:55] = [-(-x * y * 339841 // 10**12) for x in base for y in base]
    return p


def growpower(d, c, root, steps, old, old_v=None):
    n = len(d)
    wt = (biased_rates() / float(D)).astype(np.float32)
    v = np.ones(n + 1, np.float64)
    if old_v is not None:
        v[: len(old_v) - 1] = old_v[:-1]
        v[len(old_v) - 1 : n] = float(np.median(old_v[:-1]))
    v[-1] = 0.0
    u = np.zeros(n + 1, np.float64)
    if old is None:
        u[root] = 1.0
    else:
        u[: len(old) - 1] = old[:-1]
        steps = 8
    bchunk = 1048576
    for _ in range(steps):
        w = np.zeros(n + 1, np.float64)
        z = np.zeros(n + 1, np.float64)
        for i in range(0, n, bchunk):
            i1 = min(i + bchunk, n)
            sl = slice(i, i1)
            ds_g = d[sl]
            for j0 in range(0, i1 - i, 65536):
                j1 = min(j0 + 65536, i1 - i)
                w[i + j0 : i + j1] = np.einsum("ij,ij->i", wt[c[i + j0 : i + j1]], v[ds_g[j0:j1]])
            wts = (u[sl, None].astype(np.float32) * wt[c[sl]]).ravel()
            z += np.bincount(ds_g.ravel(), weights=wts, minlength=n + 1)
            del wts
        z[-1] = 0.0
        v, u = w, z
    umx = max(float(u.sum()), 1e-30)
    vmx = max(float(v.max()), 1e-30)
    u_f = (u * (1e6 / umx)).astype(np.float32)
    v_f = (v * (1e3 / vmx)).astype(np.float32)
    return u_f, v_f, u, v


def price(x, d, y, e):
    a, b = length[x].astype(U), length[y].astype(U)
    occ = occupied(y, e, b)
    r = np.zeros(len(x), U)
    for j in range(2, H):
        q = np.flatnonzero((a > j) & ((d & U(1 << j)) == 0))
        if not len(q):
            break
        c = (x[q] >> U(2 * j)) & U(3)
        cm = pm[c, x[q]].astype(U) & U((1 << j) - 1)
        cost = (
            P[0] * popcnt[d[q] & U((1 << j) - 1)].astype(U)
            + P[1] * (j + 1)
            + P[2] * popcnt[cm]
            + P[3] * ((occ[q] >> c) & U(1))
            + P[4] * popcnt[cm & ~d[q]]
        )
        cost = cost.astype(np.int32) - P[6] * (a[q].astype(np.int32) - 1 - j)
        r[q] = np.maximum(r[q], cost)
    return r


P = [24, 4, 5, 10, 20, 4, 5]
tab_f = np.array([float(Fraction(20**i, 21**i)) for i in range(1024)], np.float32)


def penalty_f(k):
    x, d, y, e = split(k)
    p = price(x, d, y, e)
    q = price(y, e, x, d)
    r = np.maximum(p, q) + np.minimum(p, q) // 3
    return tab_f[r]


def enlarge(keys, graph_arrays, uv_box, esc, want):
    """Two-phase, 2-pass float32 enlarge: computes escape scores (4B float32), frees (d, c, u, v),
    then buckets in 2 passes (only half the buckets in RAM at once!) -> cuts growth peak RAM by ~900 MiB."""
    d, c = graph_arrays
    graph_arrays.clear()
    u, v = uv_box
    uv_box.clear()
    wt = (biased_rates() / float(D)).astype(np.float32)
    d_flat = d.ravel()
    c_flat = c.ravel()
    total_esc = 0
    for rowid, (k, j) in enumerate(esc):
        g = (u[j // 12] * wt[c_flat[j]]) * v[d_flat[j]]
        esc[rowid] = (k, g)
        total_esc += len(k)
    del d, c, d_flat, c_flat, u, v

    B = max(1, len(keys) // 400000)
    n_passes = 2 if B >= 4 else 1
    out = []
    for p_idx in range(n_passes):
        b_lo = (B * p_idx) // n_passes
        b_hi = (B * (p_idx + 1)) // n_passes
        nb = b_hi - b_lo
        capacity = total_esc * 11 // (10 * B) + 16384
        lists = [(np.empty(capacity, L), np.empty(capacity, np.float32)) for _ in range(nb)]
        used = [0] * nb
        last_pass = (p_idx == n_passes - 1)
        for rowid in range(len(esc)):
            k, g = esc[rowid]
            if last_pass:
                esc[rowid] = None
            if B == 1:
                a = used[0]
                used[0] = a + len(k)
                lists[0][0][a : used[0]] = k
                lists[0][1][a : used[0]] = g
                continue
            part = ((k * L(0x9E3779B97F4A7C15) >> L(40)) % B).astype(np.int32)
            if n_passes > 1:
                sel_p = np.flatnonzero((part >= b_lo) & (part < b_hi))
                if not len(sel_p):
                    continue
                k = k[sel_p]
                g = g[sel_p]
                part = part[sel_p] - b_lo
            o = np.argsort(part, kind="stable")
            ks = k[o]
            gs = g[o]
            counts = np.bincount(part, minlength=nb)
            off = 0
            for i in range(nb):
                cnt = int(counts[i])
                if cnt:
                    a = used[i]
                    used[i] = a + cnt
                    lists[i][0][a : used[i]] = ks[off : off + cnt]
                    lists[i][1][a : used[i]] = gs[off : off + cnt]
                    off += cnt
            del o, ks, gs
        if last_pass:
            esc.clear()
        for i, row in enumerate(lists):
            k, g = (ar[: used[i]] for ar in row)
            lists[i] = None
            if not len(k):
                continue
            o = k.argsort(kind="stable")
            k = k[o]
            cuts = np.r_[0, np.flatnonzero(k[1:] != k[:-1]) + 1]
            g = np.add.reduceat(g[o].astype(np.float64), cuts).astype(np.float32)
            k = k[cuts]
            del o, cuts
            for j in range(0, len(k), 262144):
                sl = slice(j, j + 262144)
                g[sl] *= penalty_f(k[sl])
            t = min(len(k), want * 11 // (10 * B) + 64)
            q = np.argpartition(-g, t - 1)[:t]
            out.append((k[q], g[q]))
        del lists
    k, g = map(np.concatenate, zip(*out))
    del out
    n = min(want, np.count_nonzero(g > 0))
    sel = np.argpartition(-g, n - 1)[:n]
    result = np.empty(len(keys) + n + 1, L)
    result[: len(keys)] = keys
    result[len(keys) : -1] = k[sel]
    result[-1] = 0
    return result[:-1]


def growth(n):
    keys = seed()
    root = int(np.flatnonzero(keys == ROOT_KEY)[0])
    targets = [263, 696, 1844, 4886, 12947, 34309, 90918, 240932, 638469, 1691942, 3900000, 6800000, n]
    prior = None
    prior_v = None
    for tgt in targets:
        if len(keys) >= n:
            break
        d, c, es = make_graph(keys)
        u, v, u_f, v_f = growpower(d, c, root, 15, prior, prior_v)
        umx, vmx = float(u.max()), float(v.max())
        prior = u_f if len(keys) > 50000 else None
        prior_v = v_f if len(keys) > 50000 else None
        del u_f, v_f
        want = max(1, tgt - len(keys))
        old_size = len(keys)
        graph_arrays = [d, c]
        uv_box = [u, v]
        del d, c, u, v
        keys = enlarge(keys, graph_arrays, uv_box, es, want)
        check(len(keys) > old_size)
        del es
        log("grown", len(keys), umx, vmx)
    return keys


def alternatives(x, d, a, y, e, b, db):
    cb_all = co[y]
    yy_all = ((cb_all >> U(8)) << U(H)) | e
    b0_all = cb_all & U(255)

    def _probe(sub, xx_x, dd_d, need_miss=False):
        if not len(sub):
            return (None, sub) if need_miss else None
        ca = co[xx_x]
        xx_k = ((ca >> U(8)) << U(H)) | dd_d
        a0 = ca & U(255)
        yy_k = yy_all[sub]
        b0 = b0_all[sub]
        yr = y[sub]
        er = e[sub]
        swap = yy_k < xx_k
        f1 = fuse_flat[np.where(swap, (b0 << U(8)) | a0, (a0 << U(8)) | b0)]
        tp1 = apply_perm(f1, np.where(swap, xx_x, yr))
        lo1 = (tp1 << U(H)) | np.where(swap, dd_d, er)
        k = (np.minimum(xx_k, yy_k).astype(L) << L(32)) | lo1.astype(L)
        eq = np.flatnonzero(xx_k == yy_k)
        if len(eq):
            fba = fuse_flat[(b0[eq] << U(8)) | a0[eq]]
            tp2 = apply_perm(fba, xx_x[eq])
            lo2 = (tp2 << U(H)) | dd_d[eq]
            win2 = lo2 < lo1[eq]
            if np.any(win2):
                ew = eq[win2]
                k[ew] = (xx_k[ew].astype(L) << L(32)) | lo2[win2].astype(L)
        s, z = db.filtered_hits(k)
        hit = None
        if len(s):
            sw_s = swap[s]
            f1_s = f1[s]
            act_s = np.where(sw_s, f1_s + np.uint8(24), f1_s)
            eq_s = np.flatnonzero(xx_k[s] == yy_k[s])
            if len(eq_s):
                se = s[eq_s]
                fba_s = fuse_flat[(b0[se] << U(8)) | a0[se]]
                tp2_s = apply_perm(fba_s, xx_x[se])
                lo2_s = (tp2_s << U(H)) | dd_d[se]
                win2_s = lo2_s < lo1[se]
                if np.any(win2_s):
                    ew_s = eq_s[win2_s]
                    act_s[ew_s] = fba_s[win2_s] + np.uint8(24)
            hit = (sub[s], z, act_s)
        if not need_miss:
            return hit
        miss = np.ones(len(sub), dtype=bool)
        if len(s):
            miss[s] = False
        return hit, sub[miss]

    r = np.flatnonzero(a > 2)
    if not len(r):
        return
    xx, dd = restrict(x[r], d[r], tail[a[r] - U(1), d[r]])
    hit, u = _probe(r, xx, dd, need_miss=True)
    if hit is not None:
        yield hit
    if len(u):
        l = tail[a[u] - U(1), d[u]]
        g = np.flatnonzero(l > 2)
        if len(g):
            u = u[g]
            l = tail[l[g] - U(1), d[u]]
            xx, dd = restrict(x[u], d[u], l)
            hit = _probe(u, xx, dd)
            if hit is not None:
                yield hit
    for j in range(2, H - 1):
        r = r[a[r] > j + 1]
        if not len(r):
            break
        f = U(1 << j)
        q = r[((d[r] & (U(3) * f)) != U(3) * f) & ((a[r] != j + 2) | ((d[r] & f) == 0))]
        if not len(q):
            continue
        xx = x[q]
        dd = d[q]
        ff = U(1 << (2 * j))
        xx = (xx & (ff - U(1))) | ((xx >> U(2)) & U(0xFFFFFFFF - int(ff) + 1))
        dd = (dd & (U(2) * f - U(1))) | ((dd >> U(1)) & U(0xFFFFFFFF - int(f) + 1))
        hit = _probe(q, xx, dd)
        if hit is not None:
            yield hit


class SlabBuf:
    """Append-only mmap-backed slab buffer (>= 1 MiB slabs) so del frees 100% of memory via munmap."""
    def __init__(self, cap=1048576):
        self.cap = cap
        self.slabs = []
        self.b0 = np.empty(cap, np.int32)
        self.b1 = np.empty(cap, U)
        self.pos = 0
        self.total = 0

    def add(self, a0, a1):
        n = len(a0)
        if not n:
            return
        self.total += n
        off = 0
        while off < n:
            take = min(self.cap - self.pos, n - off)
            self.b0[self.pos : self.pos + take] = a0[off : off + take]
            self.b1[self.pos : self.pos + take] = a1[off : off + take]
            self.pos += take
            off += take
            if self.pos == self.cap:
                self.slabs.append((self.b0, self.b1))
                self.b0 = np.empty(self.cap, np.int32)
                self.b1 = np.empty(self.cap, U)
                self.pos = 0

    def finish(self):
        if self.pos:
            self.slabs.append((self.b0[: self.pos].copy(), self.b1[: self.pos].copy()))
        self.b0 = self.b1 = None
        return self.slabs


def replay(states, mask):
    for col in range(12):
        r = np.flatnonzero(mask & (1 << col))
        if not len(r):
            continue
        c, op = divmod(col, 3)
        x, d, y, e = split(states[r])
        a, b = length[x].astype(U), length[y].astype(U)
        if op != 0:
            d = cross[d, pm[c, x]].astype(U)
        if op != 1:
            e = cross[e, pm[c, y]].astype(U)
        if op != 1:
            x, d, a = U(4) * x + U(c), d * U(2) + U(op == 2), a + U(1)
        if op != 0:
            y, e, b = U(4) * y + U(c), e * U(2) + U(op == 2), b + U(1)
        a, b = tail[a, d], tail[b, e]
        x, d = restrict(x, d, a)
        y, e = restrict(y, e, b)
        yield col, r, x, d, a, y, e, b


def graph(keys):
    n = len(keys)
    check(n < 2**24)
    check(np.any(keys == ROOT_KEY))
    db = Table(keys)
    db.initfilter()
    dest, mark, (misses, action) = make_graph(keys, db)
    log("initial graph")
    hint = np.ones(n + 1, np.float32)
    hint[-1] = np.float32(0.0)
    p = biased_rates()
    check(0 <= int(p.min()) and int(p.max()) < 2**31)
    check(0 <= int(dest.min()) and int(dest.max()) <= n)
    pf = (p / float(D)).astype(np.float32)
    for _ in range(HINT_ITERS):
        w = np.zeros_like(hint)
        for i in range(0, n, 65536):
            sl = slice(i, min(i + 65536, n))
            w[sl] = np.einsum("ij,ij->i", pf[mark[sl]], hint[dest[sl]])
        hint = w

    hint[-1] = np.float32(1e30)
    del w
    for i in range(0, n, 32768):
        sl = slice(i, i + 32768)
        dest[sl].view(U)[:] |= mark[sl].astype(U) << U(24)
    del mark
    log("hints")
    opts2_buf = SlabBuf(1048576)
    opts3_buf = SlabBuf(1048576)
    extra_lanes = []
    for i in range(0, n, 32768):
        if i % 1048576 == 0:
            log("graph", i)
        x, d, y, e = split(keys[i : i + 32768])
        lane = 0
        for rev, (X, D_, Y, E_) in enumerate(((x, d, y, e), (y, e, x, d))):
            for rows, z, act in alternatives(X, D_, length[X].astype(U), Y, E_, length[Y].astype(U), db):
                if len(z):
                    keep = hint[z] <= hint[i:][rows] * np.float32(1.0 + 1.0 / TOL_EX)
                    if np.any(keep):
                        while lane >= len(extra_lanes):
                            extra_lanes.append(SlabBuf(262144))
                        rk = rows[keep].astype(np.int32) + np.int32(i)
                        zk = z[keep].view(U) | (COMPOSE[24 * rev, act[keep]].astype(U) << U(24))
                        extra_lanes[lane].add(rk, zk)
                lane += 1
        for col, rows, x, d, a, y, e, b in replay(
            keys[i : i + 32768], misses[i : i + 32768]
        ):
            best = dest[i + rows, col] & 16777215
            active = rows
            nr = len(active)
            witness = action[i + rows, col].copy()
            c1 = hint[best].copy()
            best2 = np.full(nr, n, np.int32)
            wit2 = np.zeros(nr, np.uint8)
            c2 = np.full(nr, np.float32(1e30), np.float32)
            best3 = np.full(nr, n, np.int32)
            wit3 = np.zeros(nr, np.uint8)
            c3 = np.full(nr, np.float32(1e30), np.float32)

            def _offer(rr, zz, aa):
                cz = hint[zz]
                m1 = cz < c1[rr]
                if np.any(m1):
                    r1 = rr[m1]
                    best3[r1] = best2[r1]; wit3[r1] = wit2[r1]; c3[r1] = c2[r1]
                    best2[r1] = best[r1];  wit2[r1] = witness[r1]; c2[r1] = c1[r1]
                    best[r1] = zz[m1];     witness[r1] = aa[m1];   c1[r1] = cz[m1]
                rem = ~m1
                if not np.any(rem):
                    return
                rr = rr[rem]; zz = zz[rem]; aa = aa[rem]; cz = cz[rem]
                nd1 = zz != best[rr]
                if not np.any(nd1):
                    return
                rr = rr[nd1]; zz = zz[nd1]; aa = aa[nd1]; cz = cz[nd1]
                m2 = cz < c2[rr]
                if np.any(m2):
                    r2 = rr[m2]
                    best3[r2] = best2[r2]; wit3[r2] = wit2[r2]; c3[r2] = c2[r2]
                    best2[r2] = zz[m2];    wit2[r2] = aa[m2];   c2[r2] = cz[m2]
                rem2 = ~m2
                if not np.any(rem2):
                    return
                rr = rr[rem2]; zz = zz[rem2]; aa = aa[rem2]; cz = cz[rem2]
                m3 = (zz != best2[rr]) & (cz < c3[rr])
                if np.any(m3):
                    r3 = rr[m3]
                    best3[r3] = zz[m3]; wit3[r3] = aa[m3]; c3[r3] = cz[m3]

            for rev, (X, D_, A, Y, E_, B) in enumerate(
                ((x, d, a, y, e, b), (y, e, b, x, d, a))
            ):
                for rows, z, act in alternatives(X, D_, A, Y, E_, B, db):
                    if not len(rows):
                        continue
                    if rev:
                        act = COMPOSE[24, act]
                    _offer(rows, z, act)
            both = np.flatnonzero((a > 2) & (b > 2))
            if len(both):
                xx2, dd2 = restrict(x[both], d[both], tail[a[both] - U(1), d[both]])
                yy2, ee2 = restrict(y[both], e[both], tail[b[both] - U(1), e[both]])
                k2, act2 = fast_key(xx2, dd2, yy2, ee2, route=True)
                s2, z2 = db.filtered_hits(k2)
                if len(s2):
                    _offer(both[s2], z2, act2[s2])
            limit = c1 * np.float32(1.0 + 1.0 / TOL_OP)
            ok2 = (best2 != n) & (c2 <= limit)
            if np.any(ok2):
                opts2_buf.add(
                    (active[ok2].astype(np.int32) + np.int32(i)) * np.int32(12) + np.int32(col),
                    best2[ok2].view(U) | (wit2[ok2].astype(U) << U(24)),
                )
            ok3 = (best3 != n) & (c3 <= limit)
            if np.any(ok3):
                opts3_buf.add(
                    (active[ok3].astype(np.int32) + np.int32(i)) * np.int32(12) + np.int32(col),
                    best3[ok3].view(U) | (wit3[ok3].astype(U) << U(24)),
                )
            action[i + active, col] = witness
            dest[i + active, col] = (dest[i + active, col] & np.int32(-16777216)) | best
    opts = opts2_buf.finish() + opts3_buf.finish()
    extra = []
    ex_tot = 0
    for eb in extra_lanes:
        ex_tot += eb.total
        extra.extend(eb.finish())
    log("options ready", "opts", opts2_buf.total + opts3_buf.total, "slabs", len(opts), "extra", ex_tot)
    del db, opts2_buf, opts3_buf, extra_lanes
    hint[-1] = 0
    return dest, opts, extra, hint, action


def _log_piece(x):
    z = (x - 1) / (x + 1)
    z2 = z * z
    term = 2 * z
    lower = Fraction(0)
    for j in range(24):
        lower += term / (2 * j + 1)
        term *= z2
    return lower, lower + term / (49 * (1 - z2))


def _log_bounds(x):
    if x < 1:
        raise ValueError("log argument below one")
    k = 0
    while x > 2:
        x /= 2
        k += 1
    lo, hi = _log_piece(x)
    l2, u2 = _log_piece(Fraction(2))
    return lo + k * l2, hi + k * u2


def upper_scalar(R, base, tilt=Fraction(339841, 100000)):
    R = Fraction(R)
    if R <= 0:
        raise ValueError("positive row bound required")
    h = Fraction(10**9, R)
    A = tilt / h
    c = [h * Fraction(index(x), 10**8) for x in base]
    if len(c) != 15 or min(c) <= 0 or 4 * max(c) > 1 or A <= 1:
        raise ValueError("invalid price vector or tilt")
    la, _ = _log_bounds(A)
    up = sum(
        f * _log_bounds(1 / (4 * x))[1]
        for f, x in zip(map(int, np.bincount(QUAD)), c)
    )
    grid = 10**14
    answer = Fraction((grid * up) // (128 * la) + 1, grid)
    if 128 * answer * la <= up:
        raise ArithmeticError("strict comparison failed")
    return answer


FORMS = sorted({shape(t) for t in itertools.product(range(4), repeat=4)})
FLIP = [FORMS.index(shape(t[2:] + t[:2])) for t in FORMS]
QUAD = np.array(
    [FORMS.index(shape([(k >> j) & 3 for j in (0, 2, 4, 6)])) for k in range(256)],
    dtype=np.uint8,
)
BIASES = [304, 51, 52, 145]


def split_prob():
    prob = [Fraction(1, 2)] * len(FORMS)
    for z, delta in zip([1, 2, 4, 10], BIASES):
        prob[z] += Fraction(delta, 1000)
        prob[FLIP[z]] -= Fraction(delta, 1000)
    return prob


def biased_rates():
    price = rates()
    for z, prob in enumerate(split_prob()):
        for j, b in enumerate(base):
            p = prob * Fraction(b, 10**8) * D
            price[60 + 5 * z + j] = -(-p.numerator // p.denominator)
    return price


def adjust(keys, mark):
    check(H == 10 and K == 2 and len(FORMS) == 15)
    for i in range(0, len(mark), 32768):
        sl = slice(i, i + 32768)
        x, d, y, e = split(keys[sl])
        for col in range(12):
            letter, op = divmod(col, 3)
            if op == 2:
                continue
            a, b, drop = (x, y, e) if op == 0 else (y, x, d)
            z = QUAD[letter + 4 * (a & 3) + 16 * (b & 15)]
            v = mark[sl, col]
            idx = (v >= 15) & (v < 20)
            hit = cross[drop, pm[letter, b]]
            kind = shapeid[letter + 4 * (a & 15)]
            check(np.all((v == 255) | ((hit < F) & (v == kind + 15 * ((hit & 1) == 0)))))
            v[idx] += 45 + 5 * z[idx]
    return mark


def check_bias():
    prob = split_prob()
    for z, q in enumerate(prob):
        check(0 < q < 1 and q + prob[FLIP[z]] == 1)
    for a, b, c, d in itertools.product(range(4), repeat=4):
        code = a + 4 * b + 16 * c + 64 * d
        z = int(QUAD[code])
        check(FORMS[z] == shape((a, b, c, d)))
        check(prob[z] + prob[QUAD[c + 4 * d + 16 * a + 64 * b]] == 1)
        for perm in itertools.permutations(range(4)):
            check(QUAD[perm[a] + 4 * perm[b] + 16 * perm[c] + 64 * perm[d]] == z)
    for n in range(K, H + 2):
        for mask in range(1 << n):
            check(K <= int(tail[n, mask]) <= min(n, H))
            for j in range(K, n - 1):
                if (mask >> j) & 3 == 3:
                    continue
                bit = 1 << j
                merged = (mask & (2 * bit - 1)) | ((mask >> 1) & -bit)
                cum = 0
                for i in range(n):
                    cum += (mask >> i) & 1
                    if i != j:
                        length_now = i + 1 - int(i > j)
                        check((merged & ((1 << length_now) - 1)).bit_count() == cum)


def local_checks():
    for north, west, same in itertools.product((0, 1), repeat=3):
        top = max(north, west, same)
        options = (top == north) + (top == west)
        if not options:
            check(north == west == 0 and same == 1)
        else:
            for first, other in ((north, west), (west, north)):
                if first == top:
                    for lower in range(-1, other + 1):
                        charge = 1 if lower == top else 2
                        check(charge * options >= 2)
    for mx, my, c in itertools.product(range(16), range(16), range(4)):
        if (mx | my) == 15:
            check((mx | my) & (1 << c))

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
    # Verify factored permutation tables t_hi, t_lo, t_sm exhaustively for all 24 permutations!
    lo_all = np.arange(1024, dtype=U)
    for i, p in enumerate(perms):
        action = np.array([p.index(t) for t in range(4)], U)
        check(sorted(action) == [0, 1, 2, 3])
        exp_lo = np.zeros(1024, U)
        for j in range(5):
            exp_lo |= action[(lo_all >> (2 * j)) & 3] << U(2 * j)
        check(np.array_equal(t_lo[i * 1024 : (i + 1) * 1024], exp_lo))
        for n in range(H - 5 + 1):
            ii = np.arange(4**n, 2 * 4**n, dtype=U)
            exp = np.full(len(ii), 4**n, U)
            for j in range(n):
                exp |= action[(ii >> (2 * j)) & 3] << U(2 * j)
            check(np.array_equal(t_hi[(i << HI_BITS) + ii], exp << U(10)))
            if n <= 4:
                check(np.array_equal(t_sm[(i << 10) + ii], exp))
    for n in range(H + 1):
        ii = np.arange(4**n, 2 * 4**n, dtype=U)
        present = np.zeros(len(ii), U)
        for c in range(4):
            equal = np.zeros(len(ii), U)
            for j in range(n):
                equal += (((ii >> (2 * j)) & 3) == c).astype(U) << U(j)
            present += (equal > 0).astype(U) << U(c)
            check(np.array_equal(pm[c, ii], equal))
        check(np.array_equal(prefix[ii], present))
        check(np.all(length[ii] == n))
    recovered = [0] * 5
    for a, b, c in itertools.product(range(4), repeat=3):
        idx = shapeid[a + 4 * b + 16 * c]
        check(features[idx] == shape((a, b, c)))
        recovered[idx] += 1
    check(recovered == [4, 12, 12, 12, 24] and np.array_equal(freq, recovered))
    log("checked local rules")


def transport():
    global COMPOSE, ACT, SETS, FIRST, SECOND, NUM, RANK, LEVEL
    perms = list(itertools.permutations(range(4)))
    maps = [tuple(p.index(i) for i in range(4)) for p in perms]
    COMPOSE = np.empty((48, 48), np.uint8)
    for i, j in itertools.product(range(48), repeat=2):
        p = tuple(maps[j % 24][x] for x in maps[i % 24])
        COMPOSE[i, j] = maps.index(p) + 24 * ((i // 24) ^ (j // 24))
    ACT = np.empty((3, 16, 48, 16), np.uint8)
    SETS = np.zeros_like(ACT, dtype=np.uint16)
    for op, o, g in itertools.product(range(3), range(16), range(48)):
        a, b = o % 4, o // 4
        for h in range(16):
            x = h % 4 if op == 1 else a
            y = h // 4 if op == 0 else b
            p, q = maps[g % 24][x], maps[g % 24][y]
            ACT[op, o, g, h] = p + 4 * q if g < 24 else q + 4 * p
        for mask in range(1, 16):
            SETS[op, o, g, mask] = (
                sum(
                    1 << int(ACT[op, o, g, (4 if op == 0 else 1) * k])
                    for k in range(4)
                    if mask & (1 << k)
                )
                if op != 2
                else 1 << int(ACT[op, o, g, 0])
            )
    FIRST = np.zeros(65536, np.uint8)
    SECOND = FIRST.copy()
    NUM = FIRST.copy()
    RANK = np.full((65536, 16), 255, np.uint8)
    LEVEL = np.zeros((65536, 16), np.uint8)
    masks = np.arange(65536, dtype=U)
    for h in range(16):
        ok = np.flatnonzero(masks & (1 << h))
        FIRST[ok] |= 1 << (h % 4)
        SECOND[ok] |= 1 << (h // 4)
        LEVEL[ok, NUM[ok]] = h
        RANK[ok, h] = NUM[ok]
        NUM[ok] += 1

    for x, y in itertools.product(range(16), repeat=2):
        for op in range(3):
            k = 15 if op == 2 else (1 << (y % 4))
            check(
                np.all(
                    SETS[op, x, :, k]
                    == np.left_shift(
                        np.uint16(1),
                        ACT[op, x, :, 0 if op == 2 else (y % 4) * (4 if op == 0 else 1)].astype(
                            np.uint16
                        ),
                    )
                )
            )


HINT_ITERS = 15
TOL_EX = 224
TOL_OP = 28
N_BASE = 10720000
SOLVE_ITERS = 11
POLISH_F32_STEPS = 28
POLISH_I64_STEPS = 4
NEW = [19613166, 18769616, 17184431, 16684016, 16643202, 17259112, 16846818, 16673211, 17198275, 16581463, 16686603, 16444254, 15791777, 15837333, 15866926]
T_NUM = 3368399
T_DEN = 1000000
DEN_P = 1000000000
LO = Fraction(121,200)
HI = Fraction(3361,5000)

MCODE0 = np.array(
    [[max(i, j) * (max(i, j) + 1) // 2 + min(i, j) for j in range(15)] for i in range(15)],
    np.uint8,
)

Q_S_BITS = [0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0]
Q_M_BITS = [0, 0, 1, 1, 1, 0, 0, 0, 1, 0, 0, 1, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0]


def build_q_tables():
    qS = [DEN_P if b else 0 for b in Q_S_BITS]
    qM = [DEN_P if b else 0 for b in Q_M_BITS]
    return qS, qM


def sixth_4ctx():
    qS, qM = build_q_tables()
    shapes = sorted({shape(w) for w in itertools.product(range(4), repeat=6)})
    check(len(shapes) == len(qS) == len(qM) == 187)
    s_idx = {s: i for i, s in enumerate(shapes)}
    flip6 = [s_idx[shape(s[3:] + s[:3])] for s in shapes]
    qSo = [DEN_P - qS[flip6[i]] for i in range(187)]
    qMo = [DEN_P - qM[flip6[i]] for i in range(187)]

    quads = []
    q_idx = {}
    for i in range(187):
        j = flip6[i]
        check(qS[i] in (0, DEN_P) and qSo[i] in (0, DEN_P))
        check(qM[i] in (0, DEN_P) and qMo[i] in (0, DEN_P))
        check(qS[i] + qSo[j] == DEN_P and qSo[i] + qS[j] == DEN_P)
        check(qM[i] + qMo[j] == DEN_P and qMo[i] + qM[j] == DEN_P)
        for q4 in (
            (qS[i], qSo[i], qM[i], qMo[i]),
            (qSo[i], qS[i], qMo[i], qM[i]),
        ):
            if q4 not in q_idx:
                q_idx[q4] = len(quads)
                quads.append(q4)
    check(len(quads) <= 16)

    tag0 = np.empty(4096, np.uint8)
    tag1 = np.empty(4096, np.uint8)
    gens = ((1, 0, 2, 3), (0, 2, 1, 3), (0, 1, 3, 2))
    for code in range(4096):
        a = tuple((code >> (2 * j)) & 3 for j in range(6))
        si = s_idx[shape(a)]
        sj = s_idx[shape(a[3:] + a[:3])]
        check(sj == flip6[si])
        check(qS[si] + qSo[sj] == DEN_P and qSo[si] + qS[sj] == DEN_P)
        check(qM[si] + qMo[sj] == DEN_P and qMo[si] + qM[sj] == DEN_P)
        for g in gens:
            check(s_idx[shape(tuple(g[c] for c in a))] == si)
        tag0[code] = 15 * (1 + q_idx[(qS[si], qSo[si], qM[si], qMo[si])])
        tag1[code] = 15 * (1 + q_idx[(qSo[si], qS[si], qMo[si], qM[si])])
    return quads, tag0, tag1, s_idx, qS, qSo, qM, qMo


def check_4ctx_backward_walk(s_idx, qS, qSo, qM, qMo):
    for g in range(48):
        sw = g // 24
        for op in (0, 1):
            same_arm = 1 if ((g >= 24) if op == 0 else (g < 24)) else 0
            check(same_arm == (op ^ sw))
        for g2 in range(48):
            check((COMPOSE[g, g2] // 24) == (sw ^ (g2 // 24)))
    for g in range(48):
        sw = g // 24
        for op in (0, 1):
            same_arm = op ^ sw
            for a0 in range(4):
                for b0 in range(4):
                    o = a0 + 4 * b0
                    act_val = int(ACT[op, o, g, 0])
                    got_same = (act_val & 3) if same_arm == 0 else (act_val >> 2)
                    m_val = int(ACT[2, o, g, 0])
                    exp_same = (m_val & 3) if same_arm == 0 else (m_val >> 2)
                    check(got_same == exp_same)
        for a0 in range(4):
            for b0 in range(4):
                o0 = a0 + 4 * b0
                o1 = b0 + 4 * a0
                v_unswapped = int(ACT[2, o0, g % 24, 0])
                v_swapped = int(ACT[2, o1, g % 24, 0])
                v_g = int(ACT[2, o0, g, 0])
                if sw == 0:
                    check(v_g == v_unswapped)
                else:
                    check(v_g == v_swapped)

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
    for trial in range(60):
        xs = [0, 0]
        ys = [0, 0]
        wlen = 6 if trial < 45 else 7
        for _ in range(wlen):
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
                if tau == 0:
                    p0, p1 = Fraction(qS[si0], DEN_P), Fraction(qSo[si1], DEN_P)
                elif tau == 1:
                    p0, p1 = Fraction(qSo[si0], DEN_P), Fraction(qS[si1], DEN_P)
                elif tau == 2:
                    p0, p1 = Fraction(qM[si0], DEN_P), Fraction(qMo[si1], DEN_P)
                else:
                    p0, p1 = Fraction(qMo[si0], DEN_P), Fraction(qM[si1], DEN_P)
                check(p0 + p1 == 1)
                res = p0 * reach(i - 1, j, 0) + p1 * reach(i, j - 1, 1)
            elif can0:
                res = reach(i - 1, j, 0)
            elif can1:
                res = reach(i, j - 1, 1)
            else:
                check(xs[i - 1] == ys[j - 1] and dp[i - 1][j - 1] == dp[i][j] - 1)
                next_tau = 2 if (tau & 1) == 0 else 3
                res = reach(i - 1, j - 1, next_tau)
            memo[k] = res
            return res

        for tau in (0, 1, 2, 3):
            check(reach(len(xs), len(ys), tau) == 1)
        check(Fraction(1, 2) * reach(len(xs), len(ys), 2) + Fraction(1, 2) * reach(len(xs), len(ys), 3) == 1)
    log("checked persistent 4-context backward walk")


def final_rates_4ctx(quads):
    pS0 = np.zeros(256, np.int64)
    pS1 = np.zeros(256, np.int64)
    pM0 = np.zeros(256, np.int64)
    pM1 = np.zeros(256, np.int64)
    pMatch = np.zeros(256, np.int64)
    pS0[:15] = pS1[:15] = pM0[:15] = pM1[:15] = [10 * x for x in NEW]
    for bi, (wS0, wS1, wM0, wM1) in enumerate(quads):
        base_i = 15 * (1 + bi)
        for r, x in enumerate(NEW):
            pS0[base_i + r] = -(-wS0 * x * 10 // DEN_P)
            pS1[base_i + r] = -(-wS1 * x * 10 // DEN_P)
            pM0[base_i + r] = -(-wM0 * x * 10 // DEN_P)
            pM1[base_i + r] = -(-wM1 * x * 10 // DEN_P)
    for i in range(15):
        for j in range(i + 1):
            c = MCODE0[i, j]
            val = -(-NEW[i] * NEW[j] * T_NUM // (10**7 * T_DEN))
            pMatch[c] = val
            pMatch[120 + c] = val
    return pS0, pS1, pM0, pM1, pMatch


def release_tables():
    global t_hi, t_lo, t_sm, co, prefix, pm, cross, length, popcnt, tail, common, order
    del t_hi, t_lo, t_sm, co, prefix, pm, cross, length, popcnt, tail, common, order


def expand_4ctx(pair, d, tag0, tag1, quads, base_v=None):
    # A tied single can vanish simultaneously for all four futures.
    dead = np.zeros(256, bool)
    for ix, quad in enumerate(quads,1):
        dead[15*ix:15*(ix+1)] = not any(quad)
    check(not dead[:15].any() and not dead[255])
    check(np.array_equal(dead[tag0],dead[tag1]))
    # Bits indexed by the third letter of the unchanged arm.
    allow = np.zeros(1024,np.uint8)
    for bit in range(4):
        allow |= (~dead[tag0[1024*bit:1024*(bit+1)]]).astype(np.uint8) << bit
    for word in range(4096):
        for tag in (tag0,tag1):
            q = quads[int(tag[word])//15 - 1]
            check(bool(int(allow[word%1024]) >> (word//1024) & 1) == any(q))
    log("excluded tie patterns", int(dead[tag0].sum()))

    n = len(d)
    root = int(np.flatnonzero(pair == ROOT_KEY)[0])
    mask = np.zeros(n + 1, np.uint16)
    mask[root] = 1
    idx = np.array([root], np.int32)
    rec = np.zeros(n + 1, np.uint8)
    x = ((pair >> L(32 + H)) & L(15)).astype(np.uint8)
    y = ((pair >> L(H)) & L(15)).astype(np.uint8)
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
                keep = k[:,None]
                if op != 2:
                    l,r = (x,y) if op==0 else (y,x)
                    basecode = 4*l[src].astype(np.uint16) + 64*r[src].astype(np.uint16)
                    legal = allow[basecode[:,None]+np.arange(4,dtype=np.uint16)]
                    keep = keep & np.where(z >> U(30),legal,np.uint8(15))
                a = SETS[op, o[:, None], (z >> U(24)) & U(63), keep]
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
        parts.append(np.empty((min(m - i, extent), 12), U, order="F"))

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
            g = (raw >> U(24)) & U(63)
            z = ACT[op, o, g, h]
            r = RANK[mask[k], z]
            absent = k == n
            if op == 2:
                sw = (g >= 24).astype(np.uint8)
                fee = MCODE0[QUAD[a + letter], QUAD[b + letter]] + np.uint8(120) * sw
            else:
                first, other = (b, a) if op else (a, b)
                t = letter + (first & 60) + 16 * other.astype(np.uint16)
                same_arm = (g >= 24) if op == 0 else (g < 24)
                tie_off = np.where(same_arm, tag1[t], tag0[t])
                fee = QUAD[first + letter] + tie_off * (raw >> U(30))
                absent = absent | dead[fee]
            check(np.all(absent | (r != 255)))
            dest = np.where(absent,m,begin[k]+r.astype(np.int32))
            code = np.where(absent, 255, fee).astype(U)
            put(sl, col, dest.astype(U) | (code << U(24)))
    del mask, begin, x, y, old
    init_v = None
    if base_v is not None:
        init_v = np.zeros(m + 1, np.float32)
        off = 0
        for i0 in range(0, len(live), 65536):
            lv = live[i0 : i0 + 65536]
            rp = lv.repeat(cnt[lv])
            nr = len(rp)
            init_v[off : off + nr] = base_v[rp]
            off += nr
            del rp
        check(off == m)
    del live, cnt
    log("expanded", m)
    return parts, m, init_v


def to_f_parts(parts):
    p0 = parts[0]
    n0 = len(p0)
    ext = 262144
    tmp = np.empty((ext, 12), U)
    flat0 = p0.ravel()
    out = []
    for i in range(0, n0, ext):
        sz = min(ext, n0 - i)
        np.copyto(tmp[:sz], p0[i : i + sz])
        vf = flat0[i * 12 : (i + sz) * 12].reshape((12, sz)).T
        np.copyto(vf, tmp[:sz])
        out.append(vf)
    del tmp
    out.extend(parts[1:])
    return out


def polish_4ctx(parts, m, pS0, pS1, pM0, pM1, pMatch, quads, f32_steps, i64_steps, init_box):
    """Untrusted fast two-stage proposal:
    Stage 1: float32 Gauss-Seidel + even-step SOR (omega=1.65) with dense ftot + compact non-trivial ties
             (folding uniform [1,1,1,1] and [0,0,0,0] quads into dense ftot/utot).
    Stage 2: in-place exact int64 Gauss-Seidel using the compact tie lists.
    No writes to the graph. The final check uses the original integer edges."""
    cap = 2**31 - 1
    uSM = np.empty((m + 1, 4), np.int32)
    fSM = uSM.view(np.float32)
    fArm = np.empty((m + 1, 2), np.float32)
    ftot = np.empty(m + 1, np.float32)

    init_v = init_box.pop() if init_box else None
    if init_v is not None and len(init_v) == m + 1:
        mx = max(float(init_v[:-1].max()), 1e-30)
        sc = np.float32(1.0 / mx)
        for i0 in range(0, m, 262144):
            i1 = min(i0 + 262144, m)
            tot = np.clip(init_v[i0:i1] * sc, np.float32(1e-6), np.float32(1.0))
            s = tot * np.float32(0.33)
            mm = tot * np.float32(0.17)
            fSM[i0:i1, 0] = s
            fSM[i0:i1, 1] = s
            fSM[i0:i1, 2] = mm
            fSM[i0:i1, 3] = mm
            a = s + mm
            fArm[i0:i1, 0] = a
            fArm[i0:i1, 1] = a
            ftot[i0:i1] = a + a
    else:
        fSM[:m, 0:2] = np.float32(0.33)
        fSM[:m, 2:4] = np.float32(0.17)
        fArm[:m, :] = np.float32(0.50)
        ftot[:m] = np.float32(1.0)
    del init_v
    fSM[m, :] = np.float32(0.0)
    fArm[m, :] = np.float32(0.0)
    ftot[m] = np.float32(0.0)

    f_dense = np.zeros(256, np.float32)
    f_dense[:15] = (pS0[:15] / float(D)).astype(np.float32)
    f_pS0 = (pS0 / float(D)).astype(np.float32)
    f_pS1 = (pS1 / float(D)).astype(np.float32)
    f_pM0 = (pM0 / float(D)).astype(np.float32)
    f_pM1 = (pM1 / float(D)).astype(np.float32)
    f_pMatch = (pMatch / float(D)).astype(np.float32)

    # Classify single codes: uniform quads (w0==w1==w2==w3: non-tie, [1,1,1,1], and [0,0,0,0])
    # are exact dense weights (pS0==pS1==pM0==pM1), so ONLY non-uniform ties need compact lists!
    is_nontriv = np.zeros(256, dtype=bool)
    for bi, (w0, w1, w2, w3) in enumerate(quads):
        base_i = 15 * (1 + bi)
        if w0 == w1 == w2 == w3:
            f_dense[base_i : base_i + 15] = f_pS0[base_i : base_i + 15]
        else:
            is_nontriv[base_i : base_i + 15] = True

    bsz = 32768
    check(not np.any(f_dense[is_nontriv]))
    ties = []
    for part in parts:
        plen = len(part)
        p_ties = []
        for sl0 in range(0, plen, bsz):
            sl1 = min(sl0 + bsz, plen)
            bt = []
            for k in range(4):
                for op in (0, 1):
                    col = k * 3 + op
                    rk = part[sl0:sl1, col]
                    rt = np.flatnonzero(is_nontriv[rk >> U(24)]).astype(np.uint16)
                    if rt.size:
                        rt32 = rt.astype(np.int32)
                        et = rk[rt32].copy()
                    else:
                        et = np.empty(0, U)
                    bt.append((rt, et))
            p_ties.append(bt)
        ties.append(p_ties)

    tS0_f = np.empty(bsz, np.float32)
    tS1_f = np.empty(bsz, np.float32)
    tM0_f = np.empty(bsz, np.float32)
    tM1_f = np.empty(bsz, np.float32)
    fArm64 = fArm.view(np.uint64).ravel()
    fSM64 = fSM.view(np.uint64).ravel()

    lam = 1.0
    sor_steps = set(range(2, max(2, f32_steps - 2), 2))
    t_f32_0 = time.monotonic_ns()
    for step in range(1, f32_steps + 1):
        sum_tot = 0.0
        sum_uv = 0.0
        mx_new = 0.0
        inv_lam = np.float32(1.0 / lam)
        do_sor = step in sor_steps
        total = 0
        for pi, part in enumerate(parts):
            plen = len(part)
            p_ties = ties[pi]
            bi = 0
            for sl0 in range(0, plen, bsz):
                sl1 = min(sl0 + bsz, plen)
                B = sl1 - sl0
                i0 = total + sl0
                i1 = total + sl1
                sl = slice(i0, i1)
                bt = p_ties[bi]
                bi += 1
                ti = 0
                tS0 = tS0_f[:B]
                tS1 = tS1_f[:B]
                tM0 = tM0_f[:B]
                tM1 = tM1_f[:B]
                tS0.fill(0.0)
                tS1.fill(0.0)
                tM0.fill(0.0)
                tM1.fill(0.0)
                for k in range(4):
                    for op, tS in ((0, tS0), (1, tS1)):
                        rk = part[sl0:sl1, k * 3 + op]
                        tS += np.take(f_dense, rk >> U(24)) * np.take(ftot, rk & U(16777215))
                        rt, et = bt[ti]
                        ti += 1
                        if rt.size:
                            cd = et >> U(24)
                            dk2 = (et & U(16777215)).astype(np.int32) << 1
                            vS = np.take(fSM64, dk2).view(np.float32).reshape(-1, 2)
                            vM = np.take(fSM64, dk2 + 1).view(np.float32).reshape(-1, 2)
                            tS[rt] += (
                                np.take(f_pS0, cd) * vS[:, 0]
                                + np.take(f_pS1, cd) * vS[:, 1]
                                + np.take(f_pM0, cd) * vM[:, 0]
                                + np.take(f_pM1, cd) * vM[:, 1]
                            )
                    rk = part[sl0:sl1, k * 3 + 2]
                    ck = rk >> U(24)
                    pw = np.take(f_pMatch, ck)
                    pair = np.take(fArm64, rk & U(16777215)).view(np.float32).reshape(-1, 2)
                    a0 = pair[:, 0]
                    a1 = pair[:, 1]
                    df = np.where(ck >= 120, a1 - a0, np.float32(0.0))
                    tM0 += pw * (a0 + df)
                    tM1 += pw * (a1 - df)

                sum_tot += (
                    float(tS0.sum(dtype=np.float64))
                    + float(tS1.sum(dtype=np.float64))
                    + float(tM0.sum(dtype=np.float64))
                    + float(tM1.sum(dtype=np.float64))
                )
                sum_uv += float(ftot[sl].sum(dtype=np.float64))

                nS0 = tS0 * inv_lam
                nS1 = tS1 * inv_lam
                nM0 = np.maximum(tM0 * inv_lam, np.float32(1e-9))
                nM1 = np.maximum(tM1 * inv_lam, np.float32(1e-9))

                if do_sor:
                    old_b = fSM[sl]
                    p0 = nS0 + np.float32(0.65) * (nS0 - old_b[:, 0])
                    p1 = nS1 + np.float32(0.65) * (nS1 - old_b[:, 1])
                    q0 = nM0 + np.float32(0.65) * (nM0 - old_b[:, 2])
                    q1 = nM1 + np.float32(0.65) * (nM1 - old_b[:, 3])
                    ok = (p0 >= 0.0) & (p1 >= 0.0) & (q0 >= np.float32(1e-9)) & (q1 >= np.float32(1e-9))
                    nS0 = np.where(ok, p0, nS0)
                    nS1 = np.where(ok, p1, nS1)
                    nM0 = np.where(ok, q0, nM0)
                    nM1 = np.where(ok, q1, nM1)

                a0n = nS0 + nM0
                a1n = nS1 + nM1
                nsum = a0n + a1n
                mx_b = float(nsum.max())
                if mx_b > mx_new:
                    mx_new = mx_b
                fSM[sl, 0] = nS0
                fSM[sl, 1] = nS1
                fSM[sl, 2] = nM0
                fSM[sl, 3] = nM1
                fArm[sl, 0] = a0n
                fArm[sl, 1] = a1n
                ftot[sl] = nsum
            total += plen

        if sum_uv > 0.0:
            ray = sum_tot / sum_uv
            lam = ray if step == 1 else 0.5 * (lam + ray)
        if mx_new > 10.0 or (0.0 < mx_new < 0.1):
            sc = np.float32(1.0 / mx_new)
            fSM[:m, :] *= sc
            fArm[:m, :] *= sc
            ftot[:m] *= sc
        if step % 5 == 0 or step == f32_steps:
            log("f32_polish", step, "lam", f"{lam:.9f}", "mx", f"{mx_new:.4f}")
    log("f32_total_ms", (time.monotonic_ns() - t_f32_0) // 10**6)

    # Convert fSM -> uSM (int32), uArm, utot IN-PLACE (zero extra RAM!) for fast ties-based Stage 2!
    mx_f = 0.0
    for i0 in range(0, m, 262144):
        i1 = min(i0 + 262144, m)
        s = float(fSM[i0:i1].sum(axis=1).max())
        if s > mx_f:
            mx_f = s
    scale_i = 1_850_000_000.0 / max(mx_f, 1e-30)
    uArm = fArm.view(np.int32)
    utot = ftot.view(np.int32)
    uSM64 = uSM.view(np.uint64).ravel()
    uArm64 = uArm.view(np.uint64).ravel()
    for i0 in range(0, m, 262144):
        i1 = min(i0 + 262144, m)
        s0 = np.clip(np.rint(fSM[i0:i1, 0].astype(np.float64) * scale_i), 0, cap).astype(np.int64)
        s1 = np.clip(np.rint(fSM[i0:i1, 1].astype(np.float64) * scale_i), 0, cap).astype(np.int64)
        m0 = np.clip(np.rint(fSM[i0:i1, 2].astype(np.float64) * scale_i), 1, cap).astype(np.int64)
        m1 = np.clip(np.rint(fSM[i0:i1, 3].astype(np.float64) * scale_i), 1, cap).astype(np.int64)
        ns = s0 + s1 + m0 + m1
        over = ns > cap
        if over.any():
            sc2 = cap - 2
            s0 = np.where(over, (s0 * sc2) // ns, s0)
            s1 = np.where(over, (s1 * sc2) // ns, s1)
            m0 = np.where(over, np.maximum(1, (m0 * sc2) // ns), m0)
            m1 = np.where(over, np.maximum(1, (m1 * sc2) // ns), m1)
            ns = s0 + s1 + m0 + m1
        uSM[i0:i1, 0] = s0.astype(np.int32)
        uSM[i0:i1, 1] = s1.astype(np.int32)
        uSM[i0:i1, 2] = m0.astype(np.int32)
        uSM[i0:i1, 3] = m1.astype(np.int32)
        uArm[i0:i1, 0] = (s0 + m0).astype(np.int32)
        uArm[i0:i1, 1] = (s1 + m1).astype(np.int32)
        utot[i0:i1] = ns.astype(np.int32)
    uSM[m, :] = 0
    uArm[m, :] = 0
    utot[m] = 0
    del fSM, fArm, fArm64, fSM64, ftot, tS0_f, tS1_f, tM0_f, tM1_f

    # Exact int64 dense weights for all uniform codes (non-tie 0..14 + [1,1,1,1] + [0,0,0,0])
    p_dense64 = np.zeros(256, np.int64)
    p_dense64[:15] = pS0[:15]
    for bi, (w0, w1, w2, w3) in enumerate(quads):
        base_i = 15 * (1 + bi)
        if w0 == w1 == w2 == w3:
            p_dense64[base_i : base_i + 15] = pS0[base_i : base_i + 15]

    check(not np.any(p_dense64[is_nontriv]))
    tS0_i = np.empty(bsz, np.int64)
    tS1_i = np.empty(bsz, np.int64)
    tM0_i = np.empty(bsz, np.int64)
    tM1_i = np.empty(bsz, np.int64)
    den = max(D // 2, int(lam * D))
    for step in range(1, i64_steps + 1):
        mx_new = 0
        sum_tot = 0.0
        sum_uv = 0.0
        total = 0
        for pi, part in enumerate(parts):
            plen = len(part)
            p_ties = ties[pi]
            bi = 0
            for sl0 in range(0, plen, bsz):
                sl1 = min(sl0 + bsz, plen)
                B = sl1 - sl0
                i0 = total + sl0
                i1 = total + sl1
                sl = slice(i0, i1)
                bt = p_ties[bi]
                bi += 1
                ti = 0
                tS0 = tS0_i[:B]
                tS1 = tS1_i[:B]
                tM0 = tM0_i[:B]
                tM1 = tM1_i[:B]
                tS0.fill(0)
                tS1.fill(0)
                tM0.fill(0)
                tM1.fill(0)
                for k in range(4):
                    for op, tS in ((0, tS0), (1, tS1)):
                        rk = part[sl0:sl1, k * 3 + op]
                        tS += np.take(p_dense64, rk >> U(24)) * np.take(utot, rk & U(16777215))
                        rt, et = bt[ti]
                        ti += 1
                        if rt.size:
                            cd = et >> U(24)
                            dk2 = (et & U(16777215)).astype(np.int32) << 1
                            rS = np.take(uSM64, dk2)
                            rM = np.take(uSM64, dk2 + 1)
                            tS[rt] += (
                                np.take(pS0, cd) * (rS & np.uint64(0xFFFFFFFF)).astype(np.int64)
                                + np.take(pS1, cd) * (rS >> np.uint64(32)).astype(np.int64)
                                + np.take(pM0, cd) * (rM & np.uint64(0xFFFFFFFF)).astype(np.int64)
                                + np.take(pM1, cd) * (rM >> np.uint64(32)).astype(np.int64)
                            )
                    rk = part[sl0:sl1, k * 3 + 2]
                    ck = rk >> U(24)
                    rawM = np.take(uArm64, rk & U(16777215))
                    v0 = (rawM & np.uint64(0xFFFFFFFF)).astype(np.int64)
                    v1 = (rawM >> np.uint64(32)).astype(np.int64)
                    pmv = np.take(pMatch, ck)
                    df = np.where(ck >= 120, v1 - v0, 0)
                    tM0 += pmv * (v0 + df)
                    tM1 += pmv * (v1 - df)
                sum_tot += (
                    float(tS0.sum(dtype=np.float64))
                    + float(tS1.sum(dtype=np.float64))
                    + float(tM0.sum(dtype=np.float64))
                    + float(tM1.sum(dtype=np.float64))
                )
                sum_uv += float(utot[sl].sum(dtype=np.float64))
                nS0 = np.clip((tS0 + den - 1) // den, 1, cap)
                nS1 = np.clip((tS1 + den - 1) // den, 1, cap)
                nM0 = np.clip((tM0 + den - 1) // den, 1, cap)
                nM1 = np.clip((tM1 + den - 1) // den, 1, cap)
                nsum = nS0 + nS1 + nM0 + nM1
                over = nsum > cap
                if over.any():
                    sc = cap - 4
                    nS0 = np.where(over, np.maximum(1,(nS0 * sc) // nsum), nS0)
                    nS1 = np.where(over, np.maximum(1,(nS1 * sc) // nsum), nS1)
                    nM0 = np.where(over, np.maximum(1, (nM0 * sc) // nsum), nM0)
                    nM1 = np.where(over, np.maximum(1, (nM1 * sc) // nsum), nM1)
                    nsum = nS0 + nS1 + nM0 + nM1
                mx_b = int(nsum.max())
                if mx_b > mx_new:
                    mx_new = mx_b
                uSM64[2 * i0 : 2 * i1 : 2] = nS0.astype(np.uint64) | (nS1.astype(np.uint64) << np.uint64(32))
                uSM64[2 * i0 + 1 : 2 * i1 : 2] = nM0.astype(np.uint64) | (nM1.astype(np.uint64) << np.uint64(32))
                uArm64[sl] = (nS0 + nM0).astype(np.uint64) | ((nS1 + nM1).astype(np.uint64) << np.uint64(32))
                utot[sl] = nsum.astype(np.int32)
            total += plen
        if sum_uv > 0:
            den = max(D // 2, int(sum_tot / sum_uv))
        log("i64_polish", step, "den", den, "mx", mx_new)

    del ties, uArm, uArm64, utot, uSM64, tS0_i, tS1_i, tM0_i, tM1_i

    # Split uSM into 4 contiguous int32 arrays (and free uSM!) for zero-copy certify_4ctx
    uS0 = np.ascontiguousarray(uSM[:, 0])
    uS1 = np.ascontiguousarray(uSM[:, 1])
    uM0 = np.ascontiguousarray(uSM[:, 2])
    uM1 = np.ascontiguousarray(uSM[:, 3])
    del uSM
    return uS0, uS1, uM0, uM1


def certify_4ctx(parts, m, uS0, uS1, uM0, uM1, quads, hi):
    """Exact persistent 4-context (S0, S1, M0, M1) integer/rational acceptance. Zero floats."""
    check(sum(len(p) for p in parts) == m)
    check(all(p.shape == (len(p), 12) for p in parts))
    check(uS0.dtype == np.int32 and uS1.dtype == np.int32 and uM0.dtype == np.int32 and uM1.dtype == np.int32)
    check(uS0.shape == (m + 1,) and uS1.shape == (m + 1,) and uM0.shape == (m + 1,) and uM1.shape == (m + 1,))
    check(uS0[m] == 0 and uS1[m] == 0 and uM0[m] == 0 and uM1[m] == 0)
    check(int(uS0[:m].min()) >= 1 and int(uS1[:m].min()) >= 1 and int(uM0[:m].min()) >= 1 and int(uM1[:m].min()) >= 1)
    cap = 2**31 - 1
    for i0 in range(0, m, 262144):
        i1 = min(i0 + 262144, m)
        uv_c = (
            uS0[i0:i1].astype(np.int64)
            + uS1[i0:i1].astype(np.int64)
            + uM0[i0:i1].astype(np.int64)
            + uM1[i0:i1].astype(np.int64)
        )
        check(int(uv_c.max()) <= cap)

    pS0, pS1, pM0, pM1, pMatch = final_rates_4ctx(quads)
    b = [Fraction(i, 10**8) for i in NEW]
    tilt = Fraction(T_NUM, T_DEN)
    exactS0 = [Fraction(0)] * 256
    exactS1 = [Fraction(0)] * 256
    exactM0 = [Fraction(0)] * 256
    exactM1 = [Fraction(0)] * 256
    exactMatch = [Fraction(0)] * 256
    exactS0[:15] = exactS1[:15] = exactM0[:15] = exactM1[:15] = b
    for bi, (wS0, wS1, wM0, wM1) in enumerate(quads):
        check(wS0 in (0, DEN_P) and wS1 in (0, DEN_P) and wM0 in (0, DEN_P) and wM1 in (0, DEN_P))
        fS0, fS1 = Fraction(wS0, DEN_P), Fraction(wS1, DEN_P)
        fM0, fM1 = Fraction(wM0, DEN_P), Fraction(wM1, DEN_P)
        j = 15 * (1 + bi)
        exactS0[j : j + 15] = [fS0 * x for x in b]
        exactS1[j : j + 15] = [fS1 * x for x in b]
        exactM0[j : j + 15] = [fM0 * x for x in b]
        exactM1[j : j + 15] = [fM1 * x for x in b]
    for i in range(15):
        for j in range(15):
            mc = int(MCODE0[i, j])
            exactMatch[mc] = tilt * b[i] * b[j]
            exactMatch[120 + mc] = tilt * b[i] * b[j]
    check(list(map(int, pS0)) == [-(-x.numerator * D // x.denominator) for x in exactS0])
    check(list(map(int, pS1)) == [-(-x.numerator * D // x.denominator) for x in exactS1])
    check(list(map(int, pM0)) == [-(-x.numerator * D // x.denominator) for x in exactM0])
    check(list(map(int, pM1)) == [-(-x.numerator * D // x.denominator) for x in exactM1])
    check(list(map(int, pMatch)) == [-(-x.numerator * D // x.denominator) for x in exactMatch])

    s_limit = 15 * (1 + len(quads))
    check(s_limit <= 255)
    pmax = int(max(pS0.max(), pS1.max(), pM0.max(), pM1.max(), pMatch.max()))
    check(4 * pmax * cap < 2**63 and cap * 10**9 < 2**63)

    rS0 = rS1 = rM0 = rM1 = Fraction(0)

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

    bsz = 65536
    totS0_b = np.empty(bsz, np.int64)
    totS1_b = np.empty(bsz, np.int64)
    totM0_b = np.empty(bsz, np.int64)
    totM1_b = np.empty(bsz, np.int64)
    total = 0
    for part in parts:
        plen = len(part)
        for sl0 in range(0, plen, bsz):
            sl1 = min(sl0 + bsz, plen)
            B = sl1 - sl0
            sl = slice(total + sl0, total + sl1)
            aS0 = uS0[sl].astype(np.int64)
            aS1 = uS1[sl].astype(np.int64)
            aM0 = uM0[sl].astype(np.int64)
            aM1 = uM1[sl].astype(np.int64)
            totS0 = totS0_b[:B]
            totS1 = totS1_b[:B]
            totM0 = totM0_b[:B]
            totM1 = totM1_b[:B]
            totS0.fill(0)
            totS1.fill(0)
            totM0.fill(0)
            totM1.fill(0)
            for k in range(4):
                for op, totS in ((0, totS0), (1, totS1)):
                    rk = part[sl0:sl1, k * 3 + op]
                    ck = rk >> U(24)
                    dk = rk & U(16777215)
                    check(0 <= int(dk.min()) and int(dk.max()) <= m)
                    check(np.array_equal(dk == m, ck == 255))
                    check(np.all((ck < s_limit) | (ck == 255)))
                    totS += np.take(pS0, ck) * np.take(uS0, dk).astype(np.int64)
                    totS += np.take(pS1, ck) * np.take(uS1, dk).astype(np.int64)
                    totS += np.take(pM0, ck) * np.take(uM0, dk).astype(np.int64)
                    totS += np.take(pM1, ck) * np.take(uM1, dk).astype(np.int64)
                rk = part[sl0:sl1, k * 3 + 2]
                ck = rk >> U(24)
                dk = rk & U(16777215)
                check(0 <= int(dk.min()) and int(dk.max()) <= m)
                check(np.array_equal(dk == m, ck == 255))
                check(np.all((ck < 240) | (ck == 255)))
                arm0 = np.take(uS0, dk).astype(np.int64) + np.take(uM0, dk).astype(np.int64)
                arm1 = np.take(uS1, dk).astype(np.int64) + np.take(uM1, dk).astype(np.int64)
                sw = ck >= 120
                pmv = np.take(pMatch, ck)
                totM0 += pmv * np.where(sw, arm1, arm0)
                totM1 += pmv * np.where(sw, arm0, arm1)

            posS0, posS1 = aS0 > 0, aS1 > 0
            check(np.all(posS0 | (totS0 == 0)))
            check(np.all(posS1 | (totS1 == 0)))
            rS0 = max(rS0, row_cap(totS0, aS0, posS0))
            rS1 = max(rS1, row_cap(totS1, aS1, posS1))
            rM0 = max(rM0, row_cap(totM0, aM0, aM0 > 0))
            rM1 = max(rM1, row_cap(totM1, aM1, aM1 > 0))
        total += plen

    rs = max(rS0, rS1)
    rm = max(rM0, rM1)
    check(rs > 0 and rm > 0)
    log("strict row caps", rS0, rS1, rM0, rM1)
    hs, hm = D / rs, D / rm
    value = upper_scalar(rs, NEW, tilt * hm / hs)
    log("certified upper", str(value))
    check(LO < value <= hi < Fraction(33611663887763,50000000000000))
    return value


def validate_cover(pair, d):
    """Independently check every selected projection against its raw edge.
    Neither priorities, hashes, search directions nor their floats are trusted.
    """
    n = len(pair)
    perms = list(itertools.permutations(range(4)))
    inv = np.array([perms.index(tuple(p.index(i) for i in range(4))) for p in perms],np.uint8)
    check(np.count_nonzero(pair == ROOT_KEY) == 1)
    check(all(COMPOSE[g, inv[g]] == 0 for g in range(24)))

    def arm(x, drops, size, y, debt):
        # First two letters must survive verbatim. For each retained
        # prefix the new cumulative deficit must dominate the old one.
        b = length[y].astype(U)
        check(np.all((b >= 2) & (b <= size)))
        check(np.all((y >> (2*b)) == 1) and not np.any(debt >> b))
        xx, dd = restrict(x, drops, b)
        q = np.flatnonzero((xx != y) | (dd != debt))
        if not len(q):
            return 0
        x, drops, y, debt = x[q], drops[q], y[q], debt[q]
        check(not np.any((x ^ y) & 15))
        need = np.zeros_like(x)
        have = np.zeros_like(x)
        # Greedily taking the earliest available equal symbol minimizes
        # the required deficit and leaves the longest available remainder.
        for j in range(H+1):
            need += drops & 1
            take = (x > 1) & (y > 1) & (((x ^ y) & 3) == 0)
            have += take & (debt & 1)
            check(not np.any(take & (need > have)))
            x >>= 2
            drops >>= 1
            y >>= 2*take.astype(U)
            debt >>= take.astype(U)
        check(np.all(y == 1))
        return len(q)

    # Advanced indexing on source and destination below always copies.
    seen = changed = 0
    for start in range(0,n,65536):
        src = pair[start:start+65536]
        edges = d[start:start+65536]
        check(not np.any((edges & U(16777215)) > n))
        for col,r,mark,raw in outgoing(src):
            z = edges[r,col]
            ix = z & U(16777215)
            # Every row selected by the exact local rule is present.
            # Equality of counts excludes additional edges as well.
            check(np.all(ix < n))
            check((ix.size == np.count_nonzero((edges[:,col] & U(16777215)) < n)))
            check(np.array_equal(z >> U(30), ((mark >= 15) & (mark < 20)).astype(U)))
            g = (z >> U(24)) & U(63)
            check(np.all(g < 48))
            u,f,v,h = split(pair[ix])
            swap = g >= 24
            p = inv[g % 24]
            a = apply_perm(p,np.where(swap,v,u))
            b = apply_perm(p,np.where(swap,u,v))
            changed += arm(*raw[:3],a,np.where(swap,h,f))
            changed += arm(*raw[3:],b,np.where(swap,f,h))
            seen += len(r)
    log("projection check edges, non-prefix arms",seen,changed)



def solve(pair):
    d, opts, extra, v, action = graph(pair)
    n = len(d)
    # Zero-copy packed d: bits 24..31 hold mark, bits 0..23 hold dest!
    p = biased_rates()
    check(0 <= int(p.min()) and int(p.max()) < 2**31)
    pf = (p / float(D)).astype(np.float32)
    proj = np.arange(n + 1, dtype=np.int32)
    update_its = {0, 2, 5, 8, SOLVE_ITERS - 1}
    for it in range(SOLVE_ITERS):
        w = np.zeros_like(v)
        lookup = v[proj]
        for i in range(0, n, 65536):
            sl = slice(i, min(i + 65536, n))
            blk = d[sl].view(U)
            w[sl] = np.einsum("ij,ij->i", pf[blk >> U(24)], lookup[blk & U(16777215)])
        del lookup
        v = w
        if it in update_its:
            proj = np.arange(n + 1, dtype=np.int32)
            pnext = np.zeros(n + 1, np.uint8)
            for src, ta in extra:
                for k0 in range(0, len(src), 262144):
                    k1 = min(k0 + 262144, len(src))
                    sr = src[k0:k1]
                    tk = ta[k0:k1]
                    t = (tk & U(16777215)).view(np.int32)
                    old = proj[sr]
                    z = v[t] < v[old]
                    if np.any(z):
                        sz = sr[z]
                        proj[sz] = t[z]
                        pnext[sz] = (tk[z] >> U(24)).astype(np.uint8)
            pnext = COMPOSE[pnext, pnext[proj]]; proj = proj[proj]
            pnext = COMPOSE[pnext, pnext[proj]]; proj = proj[proj]
            cost = v[proj]
            d_flat = d.ravel().view(U)
            a_flat = action.ravel()
            for idx, ta in opts:
                for k0 in range(0, len(idx), 262144):
                    k1 = min(k0 + 262144, len(idx))
                    ix = idx[k0:k1]
                    tk = ta[k0:k1]
                    t = tk & U(16777215)
                    old_raw = d_flat[ix]
                    old = old_raw & U(16777215)
                    z = cost[t] < cost[old]
                    if np.any(z):
                        iz = ix[z]
                        old_a = a_flat[iz]
                        d_flat[iz] = (old_raw[z] & U(0xFF000000)) | t[z]
                        a_flat[iz] = (tk[z] >> U(24)).astype(np.uint8)
                        tk[z] = old[z] | (old_a.astype(U) << U(24))
            del d_flat, a_flat
            del cost
            check(0 <= int(proj.min()) and int(proj.max()) <= n)
            if it == SOLVE_ITERS - 1:
                del opts, extra
                for j in range(0, n, 65536):
                    sl = slice(j, min(j + 65536, n))
                    blk = d[sl].view(U)
                    dst = blk & U(16777215)
                    mk = blk >> U(24)
                    action[sl] = COMPOSE[action[sl], pnext[dst]]
                    check(action[sl].max() < 48)
                    blk[:] = (
                        proj[dst].view(U)
                        | (action[sl].astype(U) << U(24))
                        | (((mk >= 60) & (mk < 255)).astype(U) << U(30))
                    )

    check_bias()
    del proj, pnext, action
    validate_cover(pair, d.view(U))
    release_tables()
    quads, tag0, tag1, s_idx, qS, qSo, qM, qMo = sixth_4ctx()
    check_4ctx_backward_walk(s_idx, qS, qSo, qM, qMo)
    parts, m, init_v = expand_4ctx(pair, d.view(U), tag0, tag1, quads, v)
    del d, pair, v
    gc.collect()
    parts = to_f_parts(parts)
    for part in parts:
        part.flags.writeable = False
    pS0, pS1, pM0, pM1, pMatch = final_rates_4ctx(quads)
    init_box = [init_v]
    del init_v
    uS0, uS1, uM0, uM1 = polish_4ctx(parts, m, pS0, pS1, pM0, pM1, pMatch, quads, POLISH_F32_STEPS, POLISH_I64_STEPS, init_box)
    return certify_4ctx(parts, m, uS0, uS1, uM0, uM1, quads, HI)


def buffer_bound():
    # A separate lower certificate. No shared search data with the upper.
    width = 6
    n = 4**width
    b = n//4
    unit, charge = 200000, 60500
    h = np.zeros((n,n),dtype=np.int32)
    z = np.empty_like(h)
    for i in range(1,41):
        # High digit comes off first. The refill is the low digit.
        a = h.reshape(b,4,n).sum(axis=1,dtype=np.int32)//4
        c = a.reshape(b,b,4).sum(axis=2,dtype=np.int32)//4
        np.maximum(c,c.T,out=c)
        a -= charge
        c += unit-2*charge
        for x in range(4):
            xs = slice(b*x,b*(x+1))
            for y in range(x,4):
                ys = slice(b*y,b*(y+1))
                out = z[xs,ys]
                np.maximum(a[:,ys], a[:,xs].T, out=out)
                if x == y:
                    np.maximum(out,c,out=out)
                else:
                    z[ys,xs] = out.T
        if np.all(z >= h):
            log("buffer drift", i, int(np.min(z-h)))
            return Fraction(2*charge,unit)
        h,z = z,h
    raise ValueError("no drift")



if __name__ == "__main__":
    check(sys.byteorder == "little")
    check(buffer_bound() == LO)
    study()
    build()
    local_checks()
    transport()
    answer = solve(growth(N_BASE))
    print(json.dumps({"interval": [str(LO), str(answer)]}))

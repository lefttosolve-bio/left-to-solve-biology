"""Exact bounds for the four-letter Chvatal-Sankoff constant.
See README.md for the invariant, conditioning argument and counting proof.
"""

if not __debug__:
    raise SystemExit(1)

import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"
import itertools
import json
import resource
import sys
import time
from fractions import Fraction

import numpy as np

H, K = 8, 2  # arm cap and number of protected upper positions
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


def build():
    """Shared crossing, letter, permutation and truncation tables."""
    global cross, prefix, length, pm, transform, order, fuse, common, tail, upper_tail, popcnt
    d, e = np.indices((F, F), dtype=U)
    cross = np.zeros_like(d)
    gain = 0
    # High bits are older. The running gain crosses toward the corner.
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
    for n in range(H + 2):
        for i in range(2 * F):
            m = (i & -i).bit_length() - 1 if i else n
            common[n, i] = 4**m
            j = min(n, H)
            while j > 0 and i & (1 << (j - 1)):
                j -= 1
            tail[n, i] = j

    upper_tail = np.maximum(tail, K)
    popcnt = np.array([i.bit_count() for i in range(F)], dtype=np.uint8)


def direct(x, d, y, e):
    t = fuse[order[x], order[y]]
    a = (transform[t, x] << H) | d
    b = (transform[t, y] << H) | e
    return (a.astype(L) << 32) | b


def key(x, d, y, e):
    # Each orientation uses one joint alphabet permutation.
    return np.minimum(direct(x, d, y, e), direct(y, e, x, d))


def split(k):
    x, y = (k >> 32).astype(U), (k & L(0xFFFFFFFF)).astype(U)
    return x >> H, x & (F - 1), y >> H, y & (F - 1)


def occupied(x, d, a):
    m = common[a, d]
    return prefix[(x & (m - 1)) | m]


def restrict(x, d, a):
    m = 1 << (2 * a)
    return (x & (m - 1)) | m, d & ((1 << a) - 1)


class Table:
    def __init__(self, keys):
        n = self.n = len(keys)
        self.array = np.r_[keys, L(0)] if keys.base is None else keys.base
        check(
            self.array.shape == (n + 1,)
            and self.array[-1] == 0
            and np.array_equal(self.array[:n], keys)
        )
        size = 2 ** max(1, 3 * n).bit_length()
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


def pack(r, t):
    # Store a strictly increasing sequence of flat slot numbers by gaps.
    check(0 <= r[0] <= r[-1] < 65536 and np.all(r[1:] > r[:-1]))
    check(t.min() >= 0)
    check(len(r) == len(t) and t.dtype == np.int32 and t.max() < 2**22)
    gap = np.empty(len(r), U)
    gap[0] = r[0]
    gap[1:] = r[1:] - r[:-1]
    big = np.flatnonzero(gap >= 1024)
    high = gap[big]
    return ((gap & 1023) << 22) | t.view(U), big, high


def unpack(data):
    bits, big, high = data
    delta = bits >> 22
    delta[big] = high
    return np.cumsum(delta, dtype=np.int32), (bits & 4194303).view(np.int32)


LO = Fraction(6210265, 10**7)
HI = Fraction(61, 90)


def lower_primary(x, d, a, y, e, b):
    return key(*restrict(x, d, tail[a, d]), *restrict(y, e, tail[b, e]))


def dist(x, d, y, e):
    return (
        length[x].astype(np.int32) - popcnt[d],
        length[y].astype(np.int32) - popcnt[e],
    )


def move(keys):
    x, d, y, e = split(keys)
    a, b = dist(x, d, y, e)
    go = a > b
    xx, yy = np.where(go, y, x), np.where(go, x, y)
    dd, ee = np.where(go, e, d), np.where(go, d, e)
    c = np.arange(4, dtype=U)[None, :]
    f = cross[ee[:, None], pm[c, yy[:, None]]]
    r = f >> H
    return (
        lower_primary(
            4 * xx[:, None] + c,
            2 * dd[:, None] + r,
            length[xx[:, None]] + 1,
            np.broadcast_to(yy[:, None], f.shape),
            f & (F - 1),
            np.broadcast_to(length[yy[:, None]], f.shape),
        ),
        r,
    )


def best(mass, n):
    check(n > 0)
    # Resolve threshold ties by ascending canonical key.
    if n >= len(mass):
        return np.arange(len(mass))
    k = len(mass) - n
    cut = np.partition(mass, k)[k]
    win = np.flatnonzero(mass > cut)
    ties = np.flatnonzero(mass == cut)
    return np.concatenate((win, ties[: n - len(win)]))


def lower_keys(n, front, depth):
    root = key(np.ones(1, U), np.zeros(1, U), np.ones(1, U), np.zeros(1, U))
    keys = root
    mass = np.array([10**14], np.int64)
    for it in range(depth):
        if len(keys) > front:
            p = best(mass, front)
            mass = mass[p]
            keys = keys[p]
            del p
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
        ix = order.astype(np.int32)
        del order
        pos = np.where(ix < 4 * len(mass), ix >> 2, ix - 4 * len(mass))
        del ix
        mass = np.add.reduceat(mass[pos], cuts) >> 2
        del pos
        del cuts, k

        log("candidate", len(keys))
        if it == depth - 1:
            for j in range(0, len(keys), 65536):
                sl = slice(j, j + 65536)
                x, d, y, e = split(keys[sl])
                ax = popcnt[d].astype(np.int32)
                by = popcnt[e].astype(np.int32)
                repeated = (
                    length[x].astype(np.int32)
                    - popcnt[prefix[x]]
                    + length[y].astype(np.int32)
                    - popcnt[prefix[y]]
                )
                free = (
                    popcnt[occupied(x, d, length[x])].astype(np.int32)
                    + popcnt[occupied(y, e, length[y])]
                )
                penalty = (4 * (ax + by) + 2 * abs(ax - by) + repeated + 3 * free) // 4
                mass[sl] >>= penalty
            p = best(mass, n)
            result = np.r_[np.unique(np.r_[root, keys[p]]), L(0)]
            return result[:-1]


def opts(x, d, y, e, db):
    # A deletion after primary trimming loses one zero drop. Skip proposals that would
    # leave this arm with at least two fewer zeros than its partner.
    left, right = dist(x, d, y, e)
    keep = np.flatnonzero(left >= right)
    x, d, y, e = x[keep], d[keep], y[keep], e[keep]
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
        yield keep[r[g]], t[g]


def check_sample(keys, dest, gains):
    """Independent tuple arithmetic at batch boundaries and regular intervals."""

    def arm(code):
        word, bits = code >> H, code & (F - 1)
        out = []
        while word > 1:
            out.append((word & 3, bits & 1))
            word >>= 2
            bits >>= 1
        check(word == 1 and bits == 0 and len(out) <= H)
        return tuple(out)

    def pair(i):
        code = int(keys[i])
        return arm(code >> 32), arm(code & 0xFFFFFFFF)

    def advance(x, y, c):
        old = [0]
        for _, drop in y:
            old.append(old[-1] - drop)
        new = old.copy()
        for j in reversed(range(len(y))):
            new[j] = max(old[j], new[j + 1], old[j + 1] + (c == y[j][0]))
        other = tuple((a, new[j] - new[j + 1]) for j, (a, _) in enumerate(y))
        return ((c, new[0]),) + x, other, new[0]

    def projections(x, n):
        for keep in itertools.combinations(range(len(x)), n):
            start = 0
            out = []
            for j in keep:
                out.append((x[j][0], sum(b for _, b in x[start : j + 1])))
                start = j + 1
            yield tuple(out)

    def legal(x, y, a, b):
        target = shape(tuple(c for c, _ in a + b))
        for u in projections(x, len(a)):
            if any(d != e for (_, d), (_, e) in zip(u, a)):
                continue
            for v in projections(y, len(b)):
                if any(d != e for (_, d), (_, e) in zip(v, b)):
                    continue
                if shape(tuple(c for c, _ in u + v)) == target:
                    return True
        return False

    rows = set(range(0, len(keys), 16384)) | set(range(16383, len(keys), 16384))
    rows.add(len(keys) - 1)
    for i in sorted(rows):
        x, y = pair(i)
        for j, (u, v) in enumerate(((x, y), (y, x))):
            total = 0
            for c in range(4):
                X, Y, r = advance(u, v, c)
                total += r
                a, b = pair(dest[i, j, c])
                check(legal(X, Y, a, b) or legal(Y, X, a, b))
            check(total * 2 * 10**7 == int(gains[i, j]))
    log("sampled lower slots", 8 * len(rows))


def compute(keys):
    """Build the two actions, improve legal projections and verify drift."""
    n = len(keys)
    check(int(keys[0]) == ((F << 32) | F))
    check(n < 2**22)
    db = Table(keys)
    d = np.empty((2, n, 4), np.int32)
    gain = np.empty((n, 2), np.int32)
    optslist = []
    for i in range(0, n, 16384):
        if i % 1048576 == 0:
            log("building lower row", i)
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
            left, right = dist(xx, dd, yy, ee)
            mask = left <= right
            slots = miss[mask[miss // 4]]
            primary_keys = k[slots]
            while len(miss):
                X, A, Y, B = split(k[miss])
                la, lb = length[X], length[Y]
                take = la + 2 * popcnt[A] >= lb + 2 * popcnt[B]
                check(np.all((la + lb) > 0))
                z = key(
                    *restrict(X, A, tail[la - take, A]),
                    *restrict(Y, B, tail[lb - (~take), B]),
                )
                k[miss] = z
                t[miss] = q = db.find(z)
                miss = miss[q == n]
            X, A, Y, B = split(primary_keys)
            for inp in ((X, A, Y, B), (Y, B, X, A)):
                for rows, z in opts(*inp, db):
                    if len(z):
                        src = slots[rows]
                        ok = z != t[src]
                        if np.any(ok):
                            optslist.append((i, j, pack(src[ok], z[ok])))
            d[j, sl] = t.reshape(-1, 4)
    log("built", n, sum(len(z[0]) for _, _, z in optslist))
    del db
    unit = 10**7
    val = np.zeros(n, np.int32)
    gain *= 2 * unit
    d = d.transpose(1, 0, 2)
    for it in range(40):
        if it in (6, 15):
            for i, j, data in optslist:
                r, z = unpack(data)
                view = d[i : i + 16384, j, :].reshape(-1)
                old = view[r]
                check(np.shares_memory(view, d))
                ok = val[z] > val[old]
                view[r[ok]] = z[ok]
                bits = data[0]
                bits[ok] = (bits[ok] & U(0xFFC00000)) | old[ok].view(U)
            if it == 15:
                optslist.clear()
        check(int(val.min()) >= -300000000 and int(val.max()) <= 300000000)
        w = np.empty(n, np.int32)
        for i in range(0, n, 65536):
            sl = slice(i, i + 65536)
            m = d[sl]
            # Sum each four-letter row as one contiguous group.
            u = np.einsum("ijk->ij", val[m], dtype=np.int32)
            u += gain[sl]
            w[sl] = np.maximum(u[:, 0], u[:, 1]) >> 2
        if it % 10 == 9:
            delta = w - val
            log("lower", it, delta.min(), delta.max())
        if it == 39:
            check(d.min() >= 0 and d.max() < n)
            check(int(gain.min()) >= 0 and int(gain.max()) <= 8 * unit)
            check_sample(keys, d, gain)
            # Recheck both action sums in int64, with no rounding.
            minimum = 2**63 - 1
            for i in range(0, n, 65536):
                sl = slice(i, i + 65536)
                raw = gain[sl] + val[d[sl]].sum(axis=2, dtype=np.int64)
                diff = raw.max(axis=1) - 4 * val[sl].astype(np.int64)
                minimum = min(minimum, int(diff.min()))
            log("minimum unrounded drift numerator", minimum)
            check(minimum // 4 == int(delta.min()))
            check(minimum * LO.denominator >= 4 * unit * LO.numerator)
            return
        val = w - w[0]


# Upper bound: each label has its own price and destination.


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
    return key(*restrict(x, d, upper_tail[a, d]), *restrict(y, e, upper_tail[b, e]))


def make_graph(keys, table=None):
    if table is None:
        table = Table(keys)
    n = len(keys)
    dest = np.full((n, 12), n, np.int32)
    mark = np.full((n, 12), 255, np.uint8)
    escapes = []
    for col, r, cat, raw in outgoing(keys):
        k = primary(raw)
        t = table.find(k)
        miss = np.flatnonzero(t == n)
        if len(miss):
            escapes.append((k[miss], r[miss] * 12 + col))
        while len(miss):
            x, d, y, e = split(k[miss])
            a, b = length[x], length[y]
            check(np.all((a > K) | (b > K)))
            take = (b <= K) | ((a > K) & (a + 2 * popcnt[d] >= b + 2 * popcnt[e]))
            z = key(
                *restrict(x, d, upper_tail[a - take, d]),
                *restrict(y, e, upper_tail[b - (~take), e]),
            )
            k[miss] = z
            t[miss] = q = table.find(z)
            miss = miss[q == n]
        dest[r, col], mark[r, col] = t, cat
    return dest, mark, escapes


base = [18937073, 16731275, 16809111, 16731275, 15922344]
D = 10**9


def rates():
    p = np.zeros(256, np.int64)
    p[:5] = [x * 10 for x in base]
    p[15:20] = p[:5] // 2
    p[30:55] = [-(-x * y * 339841 // 10**12) for x in base for y in base]
    return p


def growpower(d, c, root):
    n = len(d)
    wt = ((rates() + 500) // 1000).astype(np.int64)
    v = np.full(n + 1, 10**8, np.int64)
    v[-1] = 0
    u = np.zeros_like(v)
    u[root] = 10**11
    check(int(wt.max()) <= 200000)
    for _ in range(15):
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
    for j in range(2, H):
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
    check(int(u.max()) < 10**12 and int(v.max()) < 10**9 and int(wt.max()) < 20000)
    k, j = map(np.concatenate, zip(*esc))
    g = ((u[j // 12] * wt[c.ravel()[j]]) // 1000) * (v[d.ravel()[j]] // 10000)
    o = k.argsort(kind="stable")
    k = k[o]
    cuts = np.r_[0, np.flatnonzero(k[1:] != k[:-1]) + 1]
    check(len(g) < 2**28 and int((g >> 28).sum()) < 2**34)
    g = np.add.reduceat(g[o], cuts)
    check(0 <= int(g.min()) and int(g.max()) < 9 * 10**17)
    k = k[cuts]
    factor = penalty(k)
    check(int(factor.max()) <= 10**6)
    g = (g // 100000) * factor
    sel = best(g, min(want, np.count_nonzero(g)))
    check(len(sel) > 0)
    return np.concatenate((keys, k[sel]))


def growth(n):
    keys = seed()
    root = int(np.flatnonzero(keys == ANCHOR)[0])
    while len(keys) < n:
        d, c, es = make_graph(keys)
        u, v = growpower(d, c, root)
        want = min(n - len(keys), len(keys) * 190 // 100)
        keys = enlarge(keys, d, c, u, v, es, want)
        log("grown", len(keys))
    return keys


def alternatives(x, d, a, y, e, db):
    r = np.flatnonzero(a > 2)
    xx, dd = restrict(x[r], d[r], upper_tail[a[r] - 1, d[r]])
    t = db.find(key(xx, dd, y[r], e[r]))
    s = np.flatnonzero(t != db.n)
    yield r[s], t[s]
    u = r[t == db.n]
    l = upper_tail[a[u] - 1, d[u]]
    if len(u):
        g = np.flatnonzero(l > 2)

        u = u[g]
        l = upper_tail[l[g] - 1, d[u]]
        xx, dd = restrict(x[u], d[u], l)
        t = db.find(key(xx, dd, y[u], e[u]))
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
        t = db.find(key(xx, dd, y[q], e[q]))
        s = np.flatnonzero(t != db.n)
        yield q[s], t[s]


ANCHOR = L((4099 << 32) | 4099)


def solve(keys):
    n = len(keys)
    check(n == 100000 and np.any(keys == ANCHOR))
    db = Table(keys)
    d, c, escapes = make_graph(keys, db)
    p = rates()
    v = np.full(n + 1, 10**8, np.int64)
    v[-1] = 0
    extra, opts = [], []
    missed, slots = map(np.concatenate, zip(*escapes))
    for arr, rows, out in [(keys, np.arange(n), extra), (missed, slots, opts)]:
        x, a, y, b = split(arr)
        for X, D, Y, E in ((x, a, y, b), (y, b, x, a)):
            for r, z in alternatives(X, D, length[X], Y, E, db):
                if len(z):
                    out.append((rows[r], z))
    log("upper graph", n)
    dflat = d.ravel()
    weights = p[c]
    check(12 * int(p.max()) * 10**9 < 2**63)
    # All operations here only select valid projections and propose a vector.
    for it in range(37):
        check(0 <= int(v.min()) and int(v.max()) < 10**9)
        w = np.zeros_like(v)
        w[:-1] = np.einsum("ij,ij->i", weights, v[d]) // 10**9
        if it in (20, 24, 28):
            w += 3 * (w - v)
        v = w
        if it in (6, 8, 11, 14):
            proj = np.arange(n + 1, dtype=np.int32)
            for r, z in extra:
                ok = v[z] < v[proj[r]]
                proj[r[ok]] = z[ok]
            proj = proj[proj[proj]]
            cost = v[proj]
            for r, z in opts:
                old = dflat[r]
                ok = cost[z] < cost[old]
                dflat[r[ok]] = z[ok]
                z[ok] = old[ok]
            if it == 14:
                d = proj[d]

    certify(d, c, v, HI)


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
        check(np.array_equal(price[mark[sl]] > 0, dest[sl] < n))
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
    check(Fraction(6205623, 10**7) <= LO < hi < Fraction(678861544257, 10**12))
    check(
        A.numerator ** (8 * p) * product.numerator**q
        > A.denominator ** (8 * p) * product.denominator**q
    )
    log("verified", n, "rows, strict rational comparison passed")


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
    for n in range(H + 2):
        for mask in range(1 << n):
            free = 0
            while free < n and ((mask >> free) & 1) == 0:
                free += 1
            check(common[n, mask] == 4**free)
            for floor, table in ((0, tail), (K, upper_tail)):
                if n >= floor:
                    last = max(
                        [floor]
                        + [j + 1 for j in range(min(n, H)) if not (mask >> j) & 1]
                    )
                    check(table[n, mask] == last)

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


if __name__ == "__main__":
    build()
    study()
    local_checks()
    solve(growth(100000))
    log("upper complete")
    compute(lower_keys(3900000, 1650000, 18))
    log("both endpoints verified")
    print(json.dumps({"interval": [str(LO), str(HI)]}))

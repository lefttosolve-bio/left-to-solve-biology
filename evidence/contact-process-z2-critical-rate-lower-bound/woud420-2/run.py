"""Square lattice invariant-measure bound by a finite signed dual."""

import hashlib
import json
import os
import sys
import time
from itertools import combinations

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

M = 13
P = 159
Q = 400
U = np.uint64
BLOCK = 40000
t0 = time.monotonic()


def report(*args):
    print(round(time.monotonic() - t0, 2), *args, file=sys.stderr, flush=True)


def encode(x, y):
    if len(x) == 0:
        return np.zeros(x.shape[1], U)
    x = x - x.min(axis=0)
    y = y - y.min(axis=0)
    w, h = x.max(axis=0) + 1, y.max(axis=0) + 1
    assert np.all(w + h <= 13)

    def oriented(x, y, w, h):
        # A tight rectangle. Store its width above the mask.
        upper = w * h - 1
        a = y * w + x
        b = y * w + w - 1 - x

        def pack(z):
            return np.left_shift(U(1), z.astype(U)).sum(axis=0)

        return (w.astype(U) << 56) | np.minimum(
            np.minimum(pack(a), pack(b)), np.minimum(pack(upper - a), pack(upper - b))
        )

    ans = oriented(x, y, w, h)
    sel = h <= w
    if sel.any():
        ans[sel] = np.minimum(ans[sel], oriented(y[:, sel], x[:, sel], h[sel], w[sel]))
    return ans


def decode(c, k):
    width = (c >> 56).astype(np.int16)
    mask = c & ((1 << 56) - 1)
    x = np.empty((k, len(c)), np.int16)
    y = np.empty_like(x)
    for i in range(k):
        before = mask - U(1)
        v = np.bitwise_count(before & ~mask).astype(np.int16)
        x[i] = v % width
        y[i] = v // width
        mask &= before
    assert not mask.any() and np.array_equal(encode(x, y), c)
    return x, y


def add_cells(x, y):
    for u, v in ((1, 0), (0, 1), (-1, 0), (0, -1)):
        a, b = x + u, y + v
        ok = np.ones(x.shape, bool)
        for i, j in zip(x, y):
            ok &= (a != i) | (b != j)
        point, part = np.nonzero(ok)
        yield (
            part,
            encode(
                np.vstack((x[:, part], a[point, part])),
                np.vstack((y[:, part], b[point, part])),
            ),
        )


def remove_row(x, i):
    return np.concatenate((x[:i], x[i + 1 :]))


def cuts(x, y):
    for i in range(len(x)):
        yield encode(remove_row(x, i), remove_row(y, i))


def indices(family, c):
    j = np.searchsorted(family, c)
    return np.where(family[np.minimum(j, len(family) - 1)] == c, j, -1).astype(np.int32)


def choices(c, k, family, x, y, d):
    # Find a widely separated pair of legal deletions.

    best = np.zeros(len(c), np.int16)
    i = np.zeros(len(c), np.int16)
    j = i.copy()
    for u, v in combinations(range(k), 2):
        score = (x[u] - x[v]) ** 2 + (y[u] - y[v]) ** 2
        take = (d[u] >= 0) & (d[v] >= 0) & (score > best)
        np.copyto(best, score, where=take)
        i[take] = u
        j[take] = v
    assert best.min() > 0
    cols = np.arange(len(c))
    a = d[i, cols]
    b = d[j, cols]
    rows = np.arange(k - 2)[:, None]
    rows = rows + (rows >= i)
    rows = rows + (rows >= j)
    common = indices(family, encode(x[rows, cols], y[rows, cols]))
    assert common.min() >= 0
    return np.array([a, b, common])


def admissible(z, k):
    x, y = decode(z, k)
    w = x.max(axis=0)
    h = y.max(axis=0)
    l, r = np.ptp(x + y, axis=0), np.ptp(x - y, axis=0)
    return rule(k, w + h, np.maximum(l, r))


CAP = [(10, 9), (9, 7), (8, 6)]


def rule(k, w, d):
    if k <= 10:
        return w >= 0
    a, b = CAP[k - 11]
    return (w <= a) & (d <= b)


def restrict():
    one = U((1 << 56) | 1)
    levels = [np.array([0], U), np.array([one], U)]
    for k in range(1, M):
        rv = []
        for i in range(0, len(levels[k]), 4000):
            c = levels[k][i : i + 4000]
            kids = [s for _, s in add_cells(*decode(c, k))]
            v = np.unique(np.concatenate(kids))
            rv.append(v[admissible(v, k + 1)])
        if not rv or not sum(map(len, rv)):
            break
        levels.append(np.unique(np.concatenate(rv)))
    before = list(map(len, levels))
    for k in range(len(levels) - 1, 1, -1):
        out = [levels[k - 1]]
        for i in range(0, len(levels[k]), 20000):
            x, y = decode(levels[k][i : i + 20000], k)
            out.append(np.unique(np.concatenate(list(cuts(x, y)))))
        levels[k - 1] = np.unique(np.concatenate(out))
    report("shape", sum(map(len, levels)), before[-4:], list(map(len, levels))[-4:])
    return levels


def choose(c, k, family):
    x, y = decode(c, k)
    d = np.array([indices(family, a) for a in cuts(x, y)])
    v = (d >= 0).sum(axis=0)
    assert v.min() >= 1
    good = np.flatnonzero(v >= 2)
    bad = np.flatnonzero(v == 1)
    ans = np.empty((3, len(c)), np.int32)
    if len(good):
        ans[:, good] = choices(c[good], k, family, x[:, good], y[:, good], d[:, good])
    if not len(bad):
        return ans, 0
    # One legal deletion at site i. Remove other sites farthest from i until the second set lies in F.
    src = d[:, bad].argmax(axis=0)
    ans[0, bad] = d[src, bad]
    dist = (x[:, bad] - x[src, bad]) ** 2 + (y[:, bad] - y[src, bad]) ** 2
    by = np.argsort(dist, axis=0, kind="stable")
    assert (by[0] == src).all()
    for t in range(k - 1, 0, -1):
        z = by[:t]
        xb = x[z, bad]
        yb = y[z, bad]
        b = indices(family, encode(xb, yb))
        common = indices(family, encode(xb[1:], yb[1:]))
        assert common.min() >= 0
        ans[1, bad] = b
        ans[2, bad] = common
        keep = b < 0
        if not keep.any():
            return ans, int((v == 1).sum())
        bad = bad[keep]
        by = by[:, keep]
    raise ArithmeticError()


def make(data, k, segments):
    c = data[k]
    start = segments[k]
    count = len(c)
    deaths = []
    births = []
    for i in range(0, count, 2400):
        g = c[i : i + 2400]
        x, y = decode(g, k)
        a = indices(data[k - 1], np.asarray(list(cuts(x, y))))
        assert a.min() >= 0
        deaths.append(a.T.copy())
        for src, t in add_cells(x, y):
            births.append(((start + i + src).astype(np.int32), t))
    loss = np.concatenate(deaths).ravel()
    del deaths
    row = np.repeat(np.arange(start, start + count, dtype=np.int32), k)
    ds = compress(row, loss, len(data[k - 1]))
    del row, loss
    br, children = [np.concatenate(z) for z in zip(*births)]
    del births
    degree = np.bincount(br - start, minlength=count).astype(np.int16)
    if k < M:
        bc = indices(data[k + 1], children)
        nxt = len(data[k + 1])
    else:
        bc = np.full(len(br), -1, np.int32)
        nxt = 0
    q = bc < 0
    far, rev = np.unique(children[q], return_inverse=True)
    del children
    bc[q] = rev + nxt
    del q, rev
    bs = compress(br, bc, nxt + len(far))
    del br, bc
    parts = np.empty((3, len(far)), np.int32)
    single = 0
    for j in range(0, len(far), BLOCK):
        sl = slice(j, j + BLOCK)
        p, mult = choose(far[sl], k + 1, FAMILY)
        assert 0 <= p.min() and p.max() < len(MAPPING)
        parts[:, sl] = MAPPING[p]
        single += mult
    report(k, count, len(far), single, len(bs[0]))
    return degree, ds, bs, nxt, parts


def compress(row, col, n):
    perm = np.argsort(col, kind="stable")
    ix = row[perm]
    steps = np.bincount(col, minlength=n)
    assert len(row) < 1 << 31 and len(steps) == n
    offsets = np.cumsum(steps, dtype=np.int32)
    step = np.flatnonzero(steps).astype(np.int32)
    if len(step) == n:
        step = None
        begin = offsets[:-1]
    else:
        begin = offsets[step[:-1]]
    return ix, np.r_[np.int32(0), begin], step, n


def collect(c, h):
    ix, a, b, n = c
    out = np.add.reduceat(h[ix], a)
    if b is None:
        return out
    s = np.zeros(n, np.int64)
    s[b] = out
    return s


def build():
    global FAMILY, MAPPING
    data = restrict()
    assert len(data) == M + 1
    segments = np.cumsum([0] + list(map(len, data)), dtype=int)
    family = np.concatenate(data)
    MAPPING = np.argsort(family).astype(np.int32)
    FAMILY = family[MAPPING]
    assert np.all(FAMILY[:-1] < FAMILY[1:]) and len(family) == 1918158
    tab = [make(data, j, segments) for j in range(1, M + 1)]
    pct = np.concatenate([np.array([0], np.int64)] + [item[0] for item in tab])
    return segments, tab, np.bitwise_count(family & ((1 << 56) - 1)), pct


def compute(tables, p, q, steps, seed):
    seg, rows, size, degree = tables
    n = len(size)
    h = np.zeros(n, np.int64)
    h[1] = 1 << seed
    diag = np.maximum(size.astype(np.int64) * q + p * degree, 1)
    for step in range(steps):
        assert h.min() >= -(1 << 46) and h.max() <= 1 << 46
        mass = sum(int(np.abs(a).sum()) for a in np.array_split(h, 32))
        assert (
            0 < mass <= 1 << 46
            and 4 * M * mass < 1 << 53
            and (2 * q + 16 * p) * M * mass < 1 << 63
        )
        net = -diag * h
        for k, (_, ds, bs, nxt, parts) in enumerate(rows, 1):
            net[seg[k - 1] : seg[k]] += q * collect(ds, h)
            v = collect(bs, h)
            if nxt:
                net[seg[k + 1] : seg[k + 2]] += p * v[:nxt]
            far = v[nxt:]
            # The first deletion and ordinary second deletions land at size k.
            a, b, c = parts
            off = seg[k]
            count = seg[k + 1] - off
            net[off : seg[k + 1]] += p * np.bincount(
                a - off, weights=far, minlength=count
            ).astype(np.int64)
            far = np.maximum(far, 0)
            hi = b >= off
            net[off : seg[k + 1]] += p * np.bincount(
                b[hi] - off, weights=far[hi], minlength=count
            ).astype(np.int64)
            net[:off] += p * np.bincount(
                b[~hi], weights=far[~hi], minlength=off
            ).astype(np.int64)
            net[:off] -= p * np.bincount(c, weights=far, minlength=off).astype(np.int64)
        net[0] = 0
        total = net.sum()
        if step >= 225:
            net[1] = int(net[1]) - int(total)
        assert np.abs(net).max() < 1 << 58
        if step % 40 == 39 or step == steps - 1:
            report("residual evaluation", step + 1)
        if step != steps - 1:
            h += (17 * net + 10 * diag) // (20 * diag)
    return h


def verify(tables, h):
    seg, rows, size, degree = tables
    assert h.dtype == np.int64 and h[0] == 0
    mass = sum(abs(int(v)) for v in h)
    assert (2 * Q + 16 * P) * M * mass < 1 << 63
    net = -(size.astype(np.int64) * Q + P * degree) * h
    exterior = positive = negative = 0
    for k, (_, ds, bs, nxt, parts) in enumerate(rows, 1):
        net[seg[k - 1] : seg[k]] += Q * collect(ds, h)
        v = collect(bs, h)
        if nxt:
            net[seg[k + 1] : seg[k + 2]] += P * v[:nxt]
        z = P * v[nxt:]
        a, b, c = parts
        assert (0 <= parts).all() and (parts < len(h)).all()
        np.add.at(net, a, z)
        pos = z > 0
        np.add.at(net, b[pos], z[pos])
        np.add.at(net, c[pos], -z[pos])
        exterior += len(z)
        positive += int(pos.sum())
        negative += int((z < 0).sum())
    result = sum(int(u) * int(s if u > 0 else 1) for u, s in zip(net[1:], size[1:]))
    report(
        "mass",
        mass,
        "exterior",
        exterior,
        positive,
        negative,
        "negative margin",
        result,
    )
    if result >= 0:
        raise ArithmeticError("no certificate")
    return result


def main():
    if not __debug__:
        raise ArithmeticError("run with assertions enabled")
    tables = build()
    h = compute(tables, P, Q, 520, 45)
    result = verify(tables, h)
    digest = hashlib.sha256(h.astype("<i8", copy=False).tobytes()).hexdigest()
    assert (
        digest == "c9da77173c51b240168f68239b68a870d421b907fc7677b98f757e9fab15de1c"
        and result == -457660097449
    )
    cert = {
        "window": {
            "family": "subsets of free square polyominoes",
            "largest": M,
            "cap_from_11": CAP,
            "pad": 1,
            "rows": len(h) - 1,
        },
        "lambda": "159/400",
        "dual": {
            "coordinates": "cardinality then tight rectangle code including empty placeholder",
            "encoding": "integer recurrence (README section 4)",
            "seed": {"1": 2**45},
            "iterations": [[225, "direct"], [294, "singleton correction"]],
            "step": "17/20",
            "exterior": "two-set union on positive, first deletion on negative",
            "box": "size on positive, one on negative",
            "sha256_le_i64": digest,
        },
        "upper_sum": result,
    }
    if "--expand" in sys.argv:
        cert["dual"]["stationarity"] = h.tolist()
    print(json.dumps(cert, separators=(",", ":")))
    print(json.dumps({"interval": ["159/400", "1"]}))


if __name__ == "__main__":
    main()

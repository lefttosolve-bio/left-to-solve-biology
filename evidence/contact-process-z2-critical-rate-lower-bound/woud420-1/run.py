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

M = 11
P = 793
Q = 2000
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
    assert np.all(w + h <= M + 2)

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
    assert not mask.any() and np.all(encode(x, y) == c)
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


def shapes():
    one = U((1 << 56) | 1)
    levels = [np.array([0], U), np.array([one], U)]
    for k in range(1, M):
        kids = [s for _, s in add_cells(*decode(levels[k], k))]
        levels.append(np.unique(np.concatenate(kids)))
    for k in range(M, 1, -1):
        x, y = decode(levels[k], k)
        levels[k - 1] = np.unique(np.concatenate([levels[k - 1], *cuts(x, y)]))
    return levels


def indices(family, c):
    j = np.searchsorted(family, c)
    return np.where(family[np.minimum(j, len(family) - 1)] == c, j, -1).astype(np.int32)


def choices(c, k, family):
    # Find a widely separated pair of legal deletions.
    x, y = decode(c, k)
    d = np.array([indices(family, a) for a in cuts(x, y)])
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


def matrix():
    levels = shapes()
    family = np.sort(np.concatenate(levels))
    assert np.all(family[1:] > family[:-1])
    assert family[0] == 0 and family[1] == (1 << 56) | 1
    sizes = np.bitwise_count(family & ((1 << 56) - 1))
    assert np.array_equal(np.bincount(sizes), np.array([len(w) for w in levels]))
    n = len(family)
    report("family", n, len(levels[M]))
    losses = []
    gains = []
    for k in range(1, M + 1):
        c = levels[k]
        idx = indices(family, c)
        assert idx.min() >= 0
        for start in range(0, len(c), max(1, BLOCK // k)):
            sl = slice(start, start + max(1, BLOCK // k))
            x, y = decode(c[sl], k)
            for child in cuts(x, y):
                losses.append((idx[sl], indices(family, child)))
            for src, dst in add_cells(x, y):
                gains.append((idx[sl][src], dst))
    dr, dc = [np.concatenate(z) for z in zip(*losses)]
    assert dc.min() >= 0
    br, children = [np.concatenate(z) for z in zip(*gains)]
    bc = indices(family, children)
    far = bc < 0
    extras, inv = np.unique(children[far], return_inverse=True)
    bc[far] = n + inv
    report("arcs", len(dr), len(br), len(extras))
    pairs = np.empty((3, len(extras)), np.int32)
    size = np.bitwise_count(extras & ((1 << 56) - 1))
    for k in range(2, M + 2):
        ix = np.flatnonzero(size == k)
        for j in range(0, len(ix), BLOCK):
            ids = ix[j : j + BLOCK]
            pairs[:, ids] = choices(extras[ids], k, family)
    assert size.min() >= 2 and size.max() <= M + 1
    report("pairs")
    return sizes, dr, dc, br, bc, pairs


def expand(data, p, q, steps=400, mass=45):
    size, dr, dc, br, bc, pairs = data
    n = len(size)
    A, B, C = pairs
    den = np.maximum(q * size.astype(np.int64) + p * np.bincount(br, minlength=n), 1)
    h = np.zeros(n, np.int64)
    h[1] = 1 << mass
    for step in range(steps):
        assert h.min() >= -(1 << 46) and h.max() <= 1 << 46
        s = sum(int(np.abs(block).sum()) for block in np.array_split(h, 16))
        assert 0 < s <= 1 << 46 and 12 * M * s < 1 << 53
        assert (2 * q + 16 * p) * M * s < 1 << 63
        v = np.bincount(bc, weights=h[br], minlength=n + len(A))
        far = v[n:]
        val = v[:n] + np.bincount(A, weights=far, minlength=n)
        far = np.maximum(far, 0)
        val += np.bincount(B, weights=far, minlength=n)
        val -= np.bincount(C, weights=far, minlength=n)
        net = p * val.astype(np.int64) + q * np.bincount(
            dc, weights=h[dr], minlength=n
        ).astype(np.int64)
        net -= den * h
        net[0] = 0
        total = net.sum()
        if step >= 225:
            net[1] = int(net[1]) - int(total)
        assert np.max(np.abs(net)) < 1 << 58
        h += (17 * net + 10 * den) // (20 * den)
        if step % 50 == 49 or step == steps - 1:
            report("iteration", step + 1)
    return h


def integer(data, weights, p, q):
    size, dr, dc, br, bc, parts = data
    n = len(size)
    assert weights.dtype == np.int64 and weights[0] == 0
    a, b, c = parts
    assert weights.min() >= -(1 << 46) and weights.max() <= (1 << 46)
    # Every sum of increments below, including duplicate indices, fits signed 64-bit.
    force = sum(abs(int(x)) for x in weights)
    limit = 2**63
    assert (2 * q + 4 * 4 * p) * M * force < limit
    score = np.zeros(n + len(a), np.int64)
    np.add.at(score, dc, weights[dr] * q)
    np.add.at(score, dr, -weights[dr] * q)
    np.add.at(score, bc, weights[br] * p)
    np.add.at(score, br, -weights[br] * p)
    extra = score[n:]
    np.add.at(score, a, extra)
    positive = extra > 0
    np.add.at(score, b[positive], extra[positive])
    np.add.at(score, c[positive], -extra[positive])
    val = sum(int(z) * int(s if z > 0 else 1) for z, s in zip(score[1:n], size[1:]))
    report(
        "integer",
        p,
        q,
        len(weights),
        force,
        val,
        score[1],
        len(extra),
        positive.sum(),
        np.count_nonzero(extra),
    )
    return val


def main():
    if not __debug__:
        raise ArithmeticError("assertions must be enabled")
    data = matrix()
    assert (len(data[0]), len(data[1]), len(data[3]), data[-1].shape) == (
        789184,
        6302723,
        17994626,
        (3, 3279786),
    )
    weights = expand(data, P, Q)
    margin = integer(data, weights, P, Q)
    assert margin < 0
    digest = hashlib.sha256(weights.astype("<i8", copy=False).tobytes()).hexdigest()
    assert digest == "dfad160084f8ae8c15a9e4d1f17aaa7cdbaa270d4519e697d20b4053b9a4c360"
    # The recurrence is a lossless encoding. An explicit expansion is available for standalone inspection.
    cert = {
        "window": {
            "family": "all nonempty subsets of free square polyominoes on at most 11 cells",
            "pad": 1,
            "rows": len(weights) - 1,
        },
        "lambda": "793/2000",
        "dual": {
            "coordinates": "sorted tight rectangle codes including the empty placeholder",
            "dimension": len(weights),
            "encoding": "integer recurrence (README section 4)",
            "seed": {"1": 2**45},
            "iterations": [[225, "direct"], [175, "singleton correction"]],
            "step": "17/20",
            "exterior": "pair on positive, first deletion on negative",
            "box": "size on positive, one on negative",
            "sha256_le_i64": digest,
        },
        "upper_sum": int(margin),
    }
    if "--expand" in sys.argv:
        cert["dual"]["stationarity"] = weights.tolist()
    print(json.dumps(cert, separators=(",", ":")))
    print(json.dumps({"interval": ["793/2000", "1"]}))


if __name__ == "__main__":
    main()

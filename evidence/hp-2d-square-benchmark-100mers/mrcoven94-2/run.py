"""Square lattice HP bounds. Primary search: S100b, half-perimeter at most 21."""

import sys

if not __debug__ or sys.flags.optimize:
    raise RuntimeError("requires optimization disabled")
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import collections

from functools import cache
import gc
import json

seqs = [
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH",
    "PPPHHPPHHHHPPHHHPHHPHHPHHHHPPPPPPPPHHHHHHPPHHHHHHPPPPPPPPPHPHHPHHHHHHHHHHHPPHHHPHHPHPPHPHHHPPPPPPHHH",
]
moves = [
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLDDLDRRDDRRURRUURDDDRURULURRURULLDLU",
    "URRRDRUULLLURRRULLLURURDRUUURRRRDLDDDLUUULDDDDDDDDLDDRRUURRULLURRULLURRUUURDDDRUURDRDLDLDDDDDLUUUUU",
]

# The order is only a branching heuristic. Indices below are one-based.
ORDER_A = [
    55,
    56,
    57,
    58,
    54,
    59,
    87,
    86,
    88,
    89,
    90,
    8,
    7,
    9,
    10,
    98,
    97,
    99,
    100,
    38,
    37,
    36,
    39,
    40,
    41,
    42,
    43,
    44,
    45,
    19,
    18,
    17,
    16,
    20,
    21,
    22,
    23,
    24,
    25,
    26,
    27,
    33,
    32,
    53,
    52,
    51,
    50,
    49,
    48,
    47,
    46,
    60,
    61,
    62,
    63,
    64,
    65,
    83,
    82,
    81,
    80,
    79,
    78,
    77,
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def witness(s, steps):
    require(len(s) == 100 and set(s) == set("HP") and len(steps) == 99, "input")
    delta = dict(U=(0, 1), D=(0, -1), L=(-1, 0), R=(1, 0))
    xy = [(0, 0)]
    for step in steps:
        x, y = xy[-1]
        dx, dy = delta[step]
        require(abs(dx) + abs(dy) == 1, "non-unit step")
        xy.append((x + dx, y + dy))
    require(len(set(xy)) == 100, "intersection")
    contacts = sum(
        s[i] == s[j] == "H" and abs(x - u) + abs(y - v) == 1
        for i, (x, y) in enumerate(xy)
        for j, (u, v) in enumerate(xy[: max(0, i - 1)])
    )
    return contacts, xy


def analyze(s, order):
    # Replace precisely the singleton P's. Spaces are chain ends.
    k = (
        " "
        + "".join(
            "Q" if s[i - 1 : i + 2] == "HPH" else letter for i, letter in enumerate(s)
        )
        + " "
    )
    blocks = k.strip().replace("P", " ").split()
    require(min(map(len, blocks)) >= 2 and sum(map(len, blocks)) == 64, "blocks")
    require("QHQ" not in k and "PHP" not in k, "H types")
    require(sorted(order) == [i for i, x in enumerate(k) if x in "HQ"], "indices")
    # Domains 0..4 are H without P, Q itself, H needing Q, H needing
    # ordinary P, and H needing both. Add 5 for even chain indices.
    plan = []
    seen = set()
    for i in order:
        sides = k[i - 1 : i + 2 : 2]
        if k[i] == "Q":
            kind = 1
        elif "Q" in sides:
            kind = 4 if "P" in sides else 2
        else:
            kind = 3 if "P" in sides else 0
        prev = i - 1 if i - 1 in seen else i + 1 if i + 1 in seen else 0
        plan.append((i, kind + (0 if i % 2 else 5), prev))
        seen.add(i)
    freq = [sum(kind == j for i, kind, prev in plan) for j in range(10)]
    return plan, freq


# A row has at most ten columns. The low bit denotes the leftmost column.
def row_dp(w, t):
    mask = (1 << w) - 1
    pop = [x.bit_count() for x in range(mask + 1)]
    reverse = [int(f"{x:0{w}b}"[::-1], 2) for x in range(mask + 1)]
    runs = [pop[x & ~(x << 1)] for x in range(mask + 1)]
    # Bound the area strictly after a row with k H's, given d units left.
    area = [
        [max(j * min(w, k + d - j) for j in range(d + 1)) for d in range(t + 1)]
        for k in range(w + 1)
    ]

    @cache
    def transitions(x):
        groups = [[] for _ in range(t + 1)]
        for y, k in enumerate(pop):
            if x == y == 0:
                continue
            cost = runs[y] + pop[y & ~x]
            if cost > t:
                continue
            l, r = (y << 1) & mask, y >> 1
            ready = ~y & ((l & r) | ((l | r) & x))
            wait = ~y & (l | r | x) & ~ready
            interior = y & x & l & r
            groups[cost].append((y, k, interior, wait, ready))
        return [sorted(g, key=lambda e: -e[1]) for g in groups]

    @cache
    def options(x, n, d):
        out = []
        for cost, group in enumerate(transitions(x)):
            rem = d - cost
            if rem < 0 or w + area[w][rem] < n:
                break
            for y, k, i, f, ready in group:
                if k + area[k][rem] < n:
                    break
                if k <= n:
                    out.append((y, n - k, rem, i, f, ready))
        return out

    # Bit 64*q+i means exactly i more interior H's and at least q
    # further candidate sites. The two cases need at most nine sites.
    cap = (1 << 640) - 1

    @cache
    def solve(x, n, d, u, v):
        if n == 0:
            return 1
        z = 0
        for y, a, r, i, f, ready in options(x, n, d):
            shift = 64 * (pop[ready] + pop[y & v]) + pop[y & u]
            # The uncoloured suffix problem is invariant under reflection.
            if reverse[y] < y:
                y, i, f = reverse[y], reverse[i], reverse[f]
            z |= solve(y, a, r, i, f) << shift
        # Close downwards by 0..15 candidate sites before truncation.
        z |= z >> 64
        z |= z >> 128
        z |= z >> 256
        z |= z >> 512
        return z & cap

    def clear():
        solve.cache_clear()
        options.cache_clear()
        transitions.cache_clear()

    return solve, options, clear, reverse


def possible(bits, q, budget):
    return budget >= 0 and (bits >> (64 * q)) & ((1 << (budget + 1)) - 1)


def exclude_disconnected():
    for d in range(3, 11):
        t = 21 - d
        area = d * d // 4
        if t * t // 4 + area < 64:
            continue
        solve, _, clear, _ = row_dp(t // 2, t)
        for n in range(55 - area, 57):
            bits = solve(0, n, t, 0, 0)
            for q in range(10):
                require(not possible(bits, q, n - (37 - area - q)), ("split", d, n, q))
        print("split excluded", d, flush=True)
        clear()


def bits(x):
    while x:
        y = x & -x
        yield y
        x -= y


ORDER = [
    84,
    83,
    87,
    88,
    82,
    81,
    80,
    79,
    78,
    77,
    89,
    90,
    91,
    60,
    59,
    61,
    62,
    63,
    64,
    17,
    18,
    19,
    20,
    21,
    22,
    23,
    24,
    16,
    15,
    14,
    25,
    26,
    27,
    11,
    10,
    9,
    8,
    5,
    4,
    74,
    73,
    72,
    71,
    70,
    69,
    68,
    67,
    66,
    65,
    98,
    99,
    100,
    36,
    37,
    38,
    39,
    40,
    41,
    44,
    45,
    46,
    47,
    48,
    49,
]
# use stride 39, full margin around H
stride = 39
origin = 14 * stride + 14
black = sum(1 << j for j in range(0, 39 * 48, 2))


def near(H):
    return H << 1 | H >> 1 | H << stride | H >> stride


def prop(H):
    a, b, c, d = H << 1, H >> 1, H << stride, H >> stride
    return (
        ((a & b) | (c & d) | ((a | b) & (c | d))),
        ((a & b & (c | d)) | (c & d & (a | b))),
        a & b & c & d,
    )


def places(rows, pins=None, case=1):
    H = sum(r << (origin + stride * j) for j, r in enumerate(rows))
    two, three, I = prop(H)
    I &= H
    X = two & ~H
    B = H & ~I
    N = H & near(X)
    P = N & near(N)
    A = X & near(P)
    if (H & black).bit_count() not in (27 + case, 28) or H.bit_count() != 55 + case:
        raise ValueError("counts")
    F = X & ~three
    if (prop(F)[0] & H).bit_count() > 2 * (X.bit_count() - (9 - case)):
        return False
    if case and (A.bit_count() < 7 or not X & prop(P)[0] or P.bit_count() < 8):
        return False

    @cache
    def reach(x, n):
        y = x
        for i in range(n - 1):
            y = near(y) & ~H
        return near(y) & H

    def path(K):
        # Test each P run exactly, even though overlap between runs is allowed.
        def walk(x, left, end, used):
            if not left:
                return not end or bool(near(x) & end)
            for z in bits(near(x) & ~used):
                if walk(z, left - 1, end, used | z):
                    return True
            return False

        return all(walk(at[i], n, at[j], K) for i, j, n in gaps)

    at = [0] * 101
    domains = [H, X, N, B, N & ~three]
    gaps = [(4, 0, 3)] if case else [(7, 0, 6)]
    todo = []
    for i, k, prev, cross in refined[case]:
        domain = domains[k % 5]
        if case and i in (17, 23, 60, 63, 80, 83):
            domain = A
        if case and i == 20:
            domain = X & prop(P)[0]
        if case and i in (18, 19, 21, 22, 61, 62, 81, 82):
            domain = P
        if case and i in (59, 84, 87):
            domain &= ~three
        if pins is not None:
            domain &= pins[i]
        if cross:
            gaps.append((i, cross, abs(i - cross) - 1))
        todo.append((i, domain, prev, k % 5 == 0, cross, abs(cross - i)))
    if len(gaps) != 7 + 2 * case:
        raise ValueError("gaps")

    def dfs(k, used, r, t):
        if k == 64:
            return path(used)
        i, m, prev, plain, cross, gap = todo[k]
        m &= ~used
        if prev:
            m &= near(at[prev])
        if not m:
            return False
        if cross:
            m &= reach(at[cross], gap)
        if plain and not (r if i % 2 else t):
            m &= I
        while m:
            z = m & -m
            m -= z
            at[i] = z
            cost = plain and not z & I
            if dfs(k + 1, used | z, r - (cost and i % 2), t - (cost and not i % 2)):
                return True
        return False

    old = todo
    for odd in (black, ~black):
        todo = [
            (i, d & (odd if i % 2 else ~odd), prev, pl, cr, g)
            for i, d, prev, pl, cr, g in todo
        ]
        r = 13 - (I & odd).bit_count()
        t = 14 - case - (I & ~odd).bit_count()
        if min(r, t) >= 0 and dfs(0, 0, r, t):
            return True
        if odd == black:
            todo = old
    return False


def build_plan(case):
    todo = ORDER if case else ORDER_A
    plan, freq = analyze(seqs[case], todo)
    require(
        (freq[0], freq[1], freq[5], freq[6]) == (13, 4, 14 - case, 5 - case),
        "index counts",
    )
    require(sum(freq[:5]) == 32 and sum(freq[5:]) == 32, "color counts")
    result = []
    seen = set()
    for i, k, prev in plan:
        cross = next(
            (
                j
                for j in seen
                if abs(i - j) > 2
                and not set(todo).intersection(range(min(i, j) + 1, max(i, j)))
            ),
            0,
        )
        result.append((i, k, prev, cross))
        seen.add(i)
    return result


refined = [build_plan(0), build_plan(1)]


def control(case=1):
    S = seqs[case]
    score, xy = witness(S, moves[case])
    xy = [(y, x) for x, y in xy]
    x0 = min(x for i, (x, y) in enumerate(xy) if S[i] == "H")
    y0 = min(y for i, (x, y) in enumerate(xy) if S[i] == "H")
    pins = {
        i: 1 << (origin + (x - x0) + stride * (y - y0))
        for i, (x, y) in enumerate(xy, 1)
    }
    rows = [
        sum(1 << (x - x0) for i, (x, y) in enumerate(xy) if y == u and S[i] == "H")
        for u in range(y0, max(y for x, y in xy) + 1)
    ]
    if not places(rows, pins, case):
        raise ValueError("positive control")

    return rows


def log(*a):
    print(*a, flush=True)


pc = np.bitwise_count
vec = np.arange(1024, dtype=np.int32)
rev = np.array([int(f"{a:010b}"[::-1], 2) for a in vec], np.int32)


def prep():
    x = vec[:, None]
    y = vec
    l = y << 1 & 1023
    r = y >> 1
    ready = ~y & ((x & (l | r)) | (l & r))
    v = ~y & (x | l | r) & ~ready
    t = y & x & l & r | v
    flip = rev[y] * 1024 + rev[t] < y * 1024 + t
    state = np.where(flip, rev[y] * 1024 + rev[t], y * 1024 + t)
    st, ids = np.unique(state, return_inverse=True)
    X = st >> 10
    T = st & 1023
    cost = pc(y & ~l) + pc(y & ~x)
    # min cost incl. future
    area = np.array(
        [
            [max(j * min(10, k + d - j) for j in range(d + 1)) for k in range(11)]
            for d in range(22)
        ],
        np.int32,
    )
    mind = np.array([np.searchsorted(col, np.arange(57)) for col in area.T], np.int32)
    return X, T, ids.astype(np.int32), cost, ready, mind, flip


X, T, ids, cost, ready, mind, flip = prep()
STATES = len(X)


def expand(counts):
    if len(counts) and (counts.min() < 0 or counts.sum() >= 2**31):
        raise ValueError("range")
    ends = counts.cumsum(dtype=np.int32)
    i = np.repeat(np.arange(len(ends), dtype=np.int32), counts)
    return i, np.arange(len(i), dtype=np.int32) + (counts - ends)[i]


def graph(N):
    # max d for each state
    D = np.full((N + 1, STATES), -1, np.int8)
    D[0, 0] = 21
    layers = []
    total = 0
    E = 0
    for n in range(N + 1):
        need = cost + mind[pc(vec), np.maximum(N - n - pc(vec).astype(np.int32), 0)]
        need[:, vec.astype(bool) & (pc(vec) > N - n)] = 25
        need[0, 0] = 25
        zmax = np.full(1024, -1, np.int32)
        np.maximum.at(zmax, X, D[n])
        zmax[0] = max(zmax[0], D[n].max())
        a, b = np.nonzero(need <= zmax[:, None])
        a = a.astype(np.int32)
        b = b.astype(np.int32)
        order = np.argsort(a * 32 + need[a, b], kind="stable")
        a = a[order]
        b = b[order]
        tab = (
            np.bincount(a * 32 + need[a, b], minlength=32768)
            .reshape(1024, 32)
            .astype(np.int32)
        )
        off = tab.sum(axis=1, dtype=np.int32).cumsum(dtype=np.int32)
        length = tab.cumsum(axis=1, dtype=np.int32)
        off -= length[:, -1]
        for gap in [False, True] if 0 < n < N else [n == 0]:
            s = np.flatnonzero((D[n] >= 0) & ((X == 0) == gap)).astype(np.int32)
            if n < N:
                i, j = expand(length[X[s], D[n, s]])
                x = X[s[i]]
                y = b[j + off[x]]
                np.maximum.at(
                    D, (n + pc(y), ids[x, y]), D[n, s[i]].astype(np.int32) - cost[x, y]
                )
            low = mind[pc(X[s]), N - n]
            if n == N:
                low[:] = 0
            u, v = expand(D[n, s] - low + 1)
            sid = s[u]
            d = low[u] + v
            size = len(u)
            total += size
            if n == N:
                layers.append((n, sid, d, None))
                break
            lengths = length[X[sid], d]
            E += lengths.sum()
            layers.append((n, sid, d, (lengths, off, b)))

    return layers


def edges(layer):
    n, sid, d, args = layer
    lengths, off, b = args
    i, j = expand(lengths)
    x = X[sid[i]]
    t = T[sid[i]]
    y = b[j + off[x]]
    r = d[i] - cost[x, y]
    return i, y, r, ids[x, y], t, x


def solve(N):
    layers = graph(N)
    # index[n,d,sid]
    index = np.full((N + 1, 22, STATES), -1, np.int32)
    count = 0
    for n, s, d, args in layers:
        index[n, d, s] = np.arange(count, count + len(s), dtype=np.int32)
        count += len(s)
    # min interior for q
    Q = 64 - N
    I = 27 - (N - 55)
    val = np.full((count, Q + 1), 63, np.uint8)
    keep = []
    for layer in reversed(layers):
        n, s, d, args = layer
        src = index[n, d, s]
        if n == N:
            val[src, 0] = 0
            continue
        i, y, r, z, t, x = edges(layer)
        dst = index[n + pc(y), r, z]
        if len(dst) and dst.min() < 0:
            raise ValueError(n)
        ii = pc(t & x & y)
        q = pc(ready[x, y]) + pc(t & ~x & y)
        lengths = args[0]
        non = lengths.nonzero()[0]
        offsets = lengths.cumsum(dtype=np.int32)[non] - lengths[non]
        for k in range(Q + 1):
            v = val[dst, np.maximum(0, k - q.astype(np.int32))] + ii
            val[src[non], k] = np.minimum.reduceat(v, offsets)
        keep.append((src, i, dst, y, ii, q, x, t))
    root = index[0, 21, 0]
    log("DP", root, val[root], count)
    reach = np.full_like(val, 63)
    reach[root, 0] = 0
    nn = 0
    ee = 0
    out = []
    for src, i, dst, y, ii, q, x, t in reversed(keep):
        ok = np.zeros(len(i), bool)
        for k in range(Q + 1):
            v = reach[src[i], k] + ii
            rem = np.maximum(0, Q - k - q.astype(np.int32))
            good = v.astype(np.int32) + val[dst, rem] <= I
            ok |= good
            np.minimum.at(reach, (dst[good], Q - rem[good]), v[good])
        nn += len(np.unique(i[ok]))
        ee += ok.sum()
        out.append((src[i[ok]], dst[ok], y[ok], x[ok], t[ok]))
    log("pruned", nn, ee)
    return out, root, val


def color(out, root, val):

    pending = collections.defaultdict(list)
    K = len(val)
    which = np.full(K, -1, np.int32)
    for j, (src, *_) in enumerate(out):
        which[src] = j
    pending[0].append(np.array([root << np.int64(20)], np.int64))
    low = np.zeros(K, np.int32)
    size = np.zeros(K, np.int32)
    arcs = []
    link = []
    nodes = []
    slots = collections.defaultdict(list)
    total = 0
    ne = 0
    for j, (src, dst, y, x, t) in enumerate(out):
        if not len(src):
            continue
        if not pending[j]:
            continue
        keys, inv = np.unique(np.concatenate(pending.pop(j)), return_inverse=True)
        if j:
            idx = np.concatenate(slots.pop(j))
            link.append((idx, inv.astype(np.int32) + total))
        a = (keys >> 20).astype(np.int32)
        m, c = np.unique(src, return_counts=True)
        low[m] = np.cumsum(c) - c
        size[m] = c
        l, e = expand(size[a])
        e += low[a[l]]
        k = keys[l].astype(np.int32) & 1048575
        w = dst[e]
        z = y[e]
        f = flip[x[e], z]
        h = (k & 31) + pc(z & 341)
        n = j // 2 + (j % 2 == 1)
        # j=0 n0 j1 n1 j2 n1
        h1 = n + pc(z).astype(np.int32) - h
        A = ready[x[e], z]
        B = t[e] & ~x[e] & z
        C = t[e] & x[e] & z
        q = np.minimum(4, (k >> 5 & 7) + pc(A & 341) + pc(B & 682))
        q1 = np.minimum(4, (k >> 8 & 7) + pc(A & 682) + pc(B & 341))
        i = (k >> 11 & 15) + pc(C & 682)
        i1 = (k >> 15 & 15) + pc(C & 341)
        ok = (
            (h <= 28)
            & (h1 <= 28)
            & (i <= 13)
            & (i1 <= 13)
            & (val[w, 8 - q - q1] + i + i1 <= 26)
        )
        new = (
            (w[ok].astype(np.int64) << 20)
            | np.where(f, h, h1)[ok]
            | np.where(f, q, q1)[ok] << 5
            | np.where(f, q1, q)[ok] << 8
            | np.where(f, i, i1)[ok] << 11
            | np.where(f, i1, i)[ok] << 15
        )
        wn = which[w[ok]]
        for u in np.unique(wn):
            idx = np.flatnonzero(wn == u).astype(np.int32)
            pending[u].append(new[idx])
            slots[u].append(idx + ne)
        arcs.append((l[ok] + total, (z[ok] + 1024 * f[ok]).astype(np.uint16)))
        nodes.append((total, total + len(keys), ne, ne + len(new), n))

        total += len(keys)
        ne += len(new)
        require(total < 2**31 and ne < 2**31, "DAG size")

    log("colored graph", total, ne, len(np.concatenate(pending[-1])))
    src = np.concatenate([a for a, b in arcs])
    code = np.concatenate([b for a, b in arcs])
    del arcs, pending, slots, which, low, size
    gc.collect()
    dst = np.full(ne, total, np.int32)
    for idx, vv in link:
        dst[idx] = vv
    del link
    gc.collect()
    paths = np.zeros(total + 1, np.int64)
    paths[-1] = 1
    for a, b, c, d, n in reversed(nodes):
        require(0 <= c <= d < 2**31, "edge offsets")
        np.add.at(paths, src[c:d], paths[dst[c:d]])
        require(not np.any(paths[a:b] >= 2**31), "path count")
    log("paths", paths[0], np.count_nonzero(paths), np.count_nonzero(paths[dst]))
    ok = paths[dst] != 0
    ns = np.empty(total + 1, np.int32)
    ns[-1] = 56
    for a, b, c, d, n in nodes:
        ns[a:b] = n
    return src[ok], dst[ok], code[ok], ns, paths


def compact(src, dst, code, ns, paths):
    idx = (paths != 0).cumsum(dtype=np.int32) - 1
    src = idx[src]
    dst = idx[dst]
    ns = ns[paths != 0]
    paths = paths[paths != 0]
    f = np.zeros(len(paths), np.int64)
    f[0] = 1
    for n in range(56):
        a, b = np.searchsorted(ns[src], [n, n + 1])
        u = src[a:b]
        v = dst[a:b]
        for m in [ns[v] == n, ns[v] != n]:
            require(not np.any(f[u[m]] > paths[0]), "prefix count")
            np.add.at(f, v[m], f[u[m]])
    log("total", f[-1])
    if f[-1] != paths[0] or not 0 < paths[0] < 2**31:
        raise ValueError("counts")
    return src, dst, code, ns, paths, f


def parts(src, dst, code, ns, paths, f):
    side = f <= paths
    require(int(f[-1]) == int(paths[0]), "path identity")
    if np.any(side[dst] & ~side[src]) or not side[0] or side[-1]:
        raise ValueError("cut")
    cut = side[src] & ~side[dst]
    L = src[cut]
    R = dst[cut]
    Y = code[cut]
    require(f[L].sum() < 2**31 and paths[R].sum() < 2**31, "half indices")
    require(int(f[L] @ paths[R]) == int(f[-1]), "crossing paths")
    log("cut", len(L), f[L].sum(), paths[R].sum())

    def half(forward):
        if forward:
            ok = side[dst]
            a = src[ok]
            b = dst[ok]
            z = code[ok]
            counts = f * side
            z = (z & 1023) + 1024 * (z >> 10)
        else:
            ok = ~side[src]
            a = dst[ok]
            b = src[ok]
            z = code[ok]
            counts = paths * ~side
        off = counts.cumsum(dtype=np.int32) - counts.astype(np.int32)
        if counts.sum() >= 2**31:
            raise ValueError("many halves")
        rows = np.zeros((11, int(counts.sum())), np.uint16)
        orientation = np.zeros(rows.shape[1], np.uint16)
        # group by target vertex and sort within layers
        perm = np.argsort(b, kind="stable")
        a = a[perm]
        b = b[perm]
        z = z[perm]
        starts = (
            counts[a].cumsum(dtype=np.int32)
            - counts[a].astype(np.int32)
            + (1 if forward else 0)
        )
        if not np.all(starts[b != np.roll(b, 1)] == off[b[b != np.roll(b, 1)]]):
            raise ValueError()
        # layer by area + gap
        empty = np.zeros(len(ns), bool)
        empty[dst[code % 1024 == 0]] = True
        layers = 2 * ns + empty
        if not np.all(layers[src] < layers[dst]):
            raise ValueError()
        cuts = np.searchsorted(layers[b], np.arange(115))
        reflect = np.concatenate((vec, rev)).astype(np.uint16)
        for j in range(114) if forward else reversed(range(114)):
            l, r = cuts[j : j + 2]
            if r == l:
                continue
            e, k = expand(counts[a[l:r]].astype(np.int32))
            e += l
            pos = k + off[a[e]]
            lo = starts[l]
            hi = lo + len(e)
            flipbit = z[e] & 1024
            orientation[lo:hi] = orientation[pos] ^ flipbit
            rows[0, lo:hi] = reflect[z[e]] if forward else z[e] & 1023
            if rows[10:, pos].any():
                raise ValueError("long half")
            for d in range(10):
                v = rows[d, pos]

                rows[d + 1, lo:hi] = reflect[v + flipbit]
        if rows[10 if forward else 9 :].any():
            raise ValueError("half extent")
        del perm, a, b, z, starts, empty, layers, cuts
        rows = rows[:10 if forward else 9].copy()
        gc.collect()
        return rows, off, orientation

    A, la, orientation = half(True)
    gc.collect()
    B, lb, _ = half(False)
    gc.collect()
    return (
        A,
        B,
        orientation,
        la[L],
        lb[R],
        Y,
        f[L].astype(np.int32),
        paths[R].astype(np.int32),
    )


def nb(x):
    a = x << 1 & 1023
    b = x >> 1
    c = np.zeros_like(x)
    c[1:] = x[:-1]
    d = np.zeros_like(x)
    d[:-1] = x[1:]
    return a, b, c, d


def touch(x):
    a, b, c, d = nb(x)
    return a | b | c | d


def two(x):
    a, b, c, d = nb(x)
    return (a & b) | (c & d) | ((a | b) & (c | d))


def cnt(x):
    return pc(x).sum(axis=0, dtype=np.int32)


def more(x):
    a, b, c, d = nb(x)
    return ((a & b) & (c | d)) | ((a | b) & (c & d))


def batch(h):

    a, b, c, d = nb(h)
    X = ~h & ((a & b) | (c & d) | ((a | b) & (c | d)))
    I = h & a & b & c & d
    T = ((a & b) & (c | d)) | ((a | b) & (c & d))
    N = h & touch(X)
    B = h & ~I
    pairs = N & touch(N)
    single = X & touch(pairs)
    center = X & two(pairs)
    dbl = N & ~T
    # full P bridge must allow outside. padding 1 for p sites at -1/10
    even = np.array([341, 682] * 12, np.uint16)[: len(h), None]
    # Needed Q positions cannot be used as ordinary P. Include one exterior
    # layer on each side, since both positions of HPPH touch H.
    forced = (X & even & ((cnt(X & even) == 4).astype(np.uint16) * 1023)) | (
        X & ~even & ((cnt(X & ~even) == 4).astype(np.uint16) * 1023)
    )

    def surround(q):
        return np.pad(q, ((1, 1), (0, 0))) << 1

    def expand1(q):
        m = (q << 1) | (q >> 1)
        m[1:] |= q[:-1]
        m[:-1] |= q[1:]
        return m

    free = ~surround(h | forced)
    end = surround(dbl)
    eligible86 = free & expand1(end)
    eligible85 = free & expand1(eligible86)
    begin = (end & expand1(eligible85))[1:-1] >> 1
    fields = [h, X, I, B, N, pairs, dbl, single, center]

    # map to 1D padded wider rows for gathering
    def tile(mask):
        return np.pad(mask.T, ((0, 0), (2, 2))).reshape(-1)

    masks = list(map(tile, fields))

    def where(mask):
        l, r = np.nonzero(mask.T)
        u = mask[r, l]
        ans = []
        while len(u):
            bit = u & -u
            ans.append(
                (
                    l.astype(np.int32),
                    ((r + 2) * 16 + np.bitwise_count(bit - 1) + 2).astype(np.int32),
                )
            )
            u = u - bit
            j = u != 0
            l = l[j]
            r = r[j]
            u = u[j]
        if not ans:
            return np.zeros(0, np.int32), np.zeros(0, np.int32)
        return map(np.concatenate, zip(*ans))

    stride = len(h) + 4
    board, pos = where(begin & touch(single))
    used = {84: pos}
    par = (pos ^ (pos >> 4)) & 1  # even-index color

    slacks = [cnt(B & even) - 15, cnt(B & ~even) - 15]
    r = np.where(par, slacks[1][board], slacks[0][board])
    t = np.where(par, slacks[0][board], slacks[1][board])

    def get(mask, i, z):
        return (masks[mask][board[i] * stride + (z >> 4)] >> (z % 16 - 2 & 15)) & 1

    for k in [
        83,
        85,
        86,
        87,
        88,
        82,
        81,
        80,
        79,
        78,
        77,
        89,
        90,
        91,
        59,
        60,
        61,
        62,
        63,
        64,
        20,
        19,
        18,
        17,
        21,
        22,
        23,
        16,
        15,
        14,
        24,
        25,
        26,
        27,
        13,
        12,
        11,
        10,
        9,
        8,
        7,
        6,
        5,
        4,
        76,
        75,
        74,
    ]:
        field = {
            83: 7,
            85: -1,
            86: -1,
            87: 6,
            88: 1,
            82: 5,
            81: 5,
            80: 7,
            79: 4,
            78: 0,
            77: 3,
            89: 4,
            90: 0,
            91: 3,
            59: 6,
            60: 7,
            61: 5,
            62: 5,
            63: 7,
            64: 4,
            20: 8,
            19: 5,
            18: 5,
            17: 7,
            21: 5,
            22: 5,
            23: 7,
            16: 4,
            15: 0,
            14: 3,
            24: 4,
            25: 0,
            26: 0,
            27: 3,
            13: -1,
            12: -1,
            11: 3,
            10: 0,
            9: 0,
            8: 3,
            7: -1,
            6: -1,
            5: 3,
            4: 3,
            76: -1,
            75: -1,
            74: 3,
        }[k]
        if k == 59 or k == 20:
            l, pp = where(fields[field])
            order = l.argsort()
            counts = np.bincount(l, minlength=h.shape[1]).astype(np.int32)
            counts0 = counts[board]
            i = np.repeat(np.arange(len(board), dtype=np.int32), counts0)
            j = (
                np.arange(len(i), dtype=np.int32)
                + (
                    counts.cumsum(dtype=np.int32)[board]
                    - counts0.cumsum(dtype=np.int32)
                )[i]
            )
            z = pp[order[j]]
            ok = ((z ^ (z >> 4) ^ par[i] ^ k) & 1) == 0
        else:
            last = used[k - 1] if k - 1 in used else used[k + 1]
            i = np.arange(4 * len(last), dtype=np.int32) >> 2
            z = (last[:, None] + np.array([1, -1, 16, -16], np.int32)).ravel()
            ok = (
                (get(max(0, field), i, z) == (field >= 0))
                & (z % 16 >= 1)
                & (z % 16 <= 12)
                & (z >= 16)
                & (z < 16 * (stride - 1))
            )
        if field < 0:
            allowedP = eligible85 if k == 85 else eligible86 if k == 86 else free
            valid = np.flatnonzero(ok)
            ok[valid] &= (
                (
                    allowedP[(z[valid] >> 4) - 1, board[i[valid]]]
                    >> ((z[valid] & 15) - 1)
                )
                & 1
            ) != 0
        i = i[ok]
        z = z[ok]
        good = z != 0
        for j, v in used.items():
            if (j - k) % 2 == 0:
                good &= z != v[i]
        if field == 0:
            cost = get(3, i, z)
            good &= cost <= (t if k % 2 else r)[i]
        i = i[good]
        z = z[good]
        r = r[i]
        t = t[i]
        if field == 0:
            if k % 2:
                t -= cost[good]
            else:
                r -= cost[good]
        board = board[i]
        par = par[i]
        used = {j: v[i] for j, v in used.items()}
        used[k] = z
        if not len(board):
            return []
        if len(board) > 400000:
            return np.unique(board)
    return np.unique(board)


def signature(h, adj):
    # h starts with the row facing the other half. adj is the first other row.
    a, b, c, d = nb(h)
    c[0] = adj
    X = ((a & b) | (c & d) | ((a | b) & (c | d))) & ~h
    F = X & ~((a & b & (c | d)) | (a | b) & c & d)
    conflict = h & two(F)
    N = h & touch(X)
    N[0] |= h[0] & ~adj
    P = touch(N)
    P[0] |= adj
    P &= N
    a, b, c, d = nb(P)
    c[0] = adj
    s = cnt(X & (a | b | c | d))
    mid = cnt(X & ((a & b) | (c & d) | ((a | b) & (c | d))))
    # Add the fields of the two signatures and require totals of 16,7,8,1.
    # Number of conflicts <= 2 times #F. Cap all nonnegative contributions at target.
    return (
        np.minimum(16, 2 * cnt(X) - cnt(conflict))
        + (np.minimum(s, 7) << 6)
        + (np.minimum(cnt(P), 8) << 11)
        + (np.minimum(mid, 1) << 16)
    )


def signatures(A, B, L, R, Y, F, G):
    reflect = np.concatenate([vec, rev]).astype(np.uint16)

    def calc(top):
        count = F if top else G
        offsets = count.cumsum(dtype=np.int32) - count
        score = np.empty(int(count.sum()), np.int32)
        stop = offsets + count
        cuts = np.unique(
            np.r_[0, np.searchsorted(stop, np.arange(0, stop[-1], 32000)), len(F)]
        )
        for l, r in zip(cuts, cuts[1:]):
            i, k = expand(count[l:r])
            i += l
            y = Y[i]
            if top:
                rows = A[:10, L[i] + k].copy(order="C")
                other = y & 1023
            else:
                rows = np.empty((10, len(i)), np.uint16)
                rows[0] = reflect[y]
                rows[1:] = B[:9, R[i] + k]
                other = reflect[A[0, L[i]] + (y & 1024)]
            score[offsets[l] : stop[r - 1]] = signature(rows, other)
        return score, offsets

    return calc(True), calc(False)


def join(A, B, orientation, L, R, Y, F, G):
    (left, lo), (right, ro) = signatures(A, B, L, R, Y, F, G)

    def key(rows):
        tail = np.zeros(len(rows[0]), np.int32)
        u = np.bitwise_or.reduce(rows, axis=0)
        for row in rows:
            tail = np.where(row, row, tail)
        return tail, u

    at, au = key(A)
    bt, bu = key(B)
    zz = np.arange(1024)
    wid = np.array([int(i).bit_length() for i in zz], np.int32)

    # all reachable codes
    def sign(t, u):
        return ((2 * wid[u] + (u & 1)) << 10) + t

    bcode = np.concatenate((sign(bt, bu), sign(rev[bt], rev[bu])))
    bs = np.flatnonzero(np.bincount(bcode)).astype(np.int32)
    inv = np.zeros(22 * 1024, np.int32)
    inv[bs] = np.arange(len(bs))
    bi = inv[bcode]
    del bcode
    N = len(bs)
    bit = bs & 1023
    w = bs >> 11
    sat = ((bs >> 10) & 1) != 0
    table = np.full((22 * 1024, N), 0, dtype=np.uint8)
    for i in range(1, 11):
        for j in range(2):
            top = zz[: 1 << i, None]
            width = np.maximum(i, w)
            match = (
                (sat | bool(j))
                & ((bit == 0) | ((top <= bit) & (top <= (rev[bit] >> (10 - width)))))
                & (top <= (rev[top] >> (10 - width)))
            )
            table[((i * 2 + j) << 10) : ((i * 2 + j) << 10) + (1 << i)] = match * width
    table = table.ravel()
    reflect = np.concatenate([vec, rev])
    require(table.size < 2**31, "symmetry indices")
    log("lut", N, table.size)
    stop = (F.astype(np.int64) * G).cumsum()
    cuts = np.unique(
        np.r_[0, np.searchsorted(stop, np.arange(0, stop[-1], 300000)), len(F)]
    )
    for p, r in zip(cuts, cuts[1:]):
        e, k = expand(F[p:r])
        e += p
        a = L[e] + k
        z = Y[e]
        b = R[e]
        t = at[a]
        ori = orientation[a]
        t = reflect[np.where(t, t, z & 1023) + ori]
        delta = ((ori ^ (z & 1024)) >> 10).astype(np.int32) * len(bt)
        u = reflect[(au[a] | (z & 1023)) + ori]
        tags = sign(t, u) * N
        # discard tops already losing to reflection even at width 10
        keep = t <= rev[t]
        length = G[e] * keep
        i, j = expand(length)
        pos = b[i] + j
        widths = table[tags[i] + bi[pos + delta[i]]]
        aa = left[lo[p] : lo[p] + len(e)]
        bb = ro[e]
        high = 32 + (16 << 6) + (16 << 11) + (2 << 16)
        bias = 16 + (9 << 6) + (8 << 11) + (1 << 16)
        good = ((aa[i] + right[bb[i] + j] + bias) & high) == high
        pick = np.flatnonzero(good & (widths != 0)).astype(np.int32)
        ii = i[pick]
        yield a[ii], pos[pick], z[ii], widths[pick]


def filter1(h):
    # h contiguous array of padded rows, with columns indexing boards
    def near(x):
        u = (x << 1) | (x >> 1)
        u[1:] |= x[:-1]
        u[:-1] |= x[1:]
        return u

    def n4(x):
        a = x << 1
        b = x >> 1
        c = np.empty_like(x)
        c[0] = 0
        c[1:] = x[:-1]
        d = np.empty_like(x)
        d[-1] = 0
        d[:-1] = x[1:]
        return a, b, c, d

    def two(a, b, c, d):
        return (a & b) | (c & d) | ((a | b) & (c | d))

    def cnt(x):
        return pc(x).sum(axis=0, dtype=np.uint8)

    a, b, c, d = n4(h)
    X = two(a, b, c, d) & ~h & 1023
    F = X & ~((a & b & (c | d)) | ((a | b) & c & d))
    conflicts = h & two(*n4(F))
    ok = cnt(conflicts) + 16 <= cnt(X) * 2

    def keep(h, ok):
        return h[:, np.flatnonzero(ok)].copy(order="C")

    h = keep(h, ok)
    X = keep(X, ok)
    N = near(X) & h
    P = near(N) & N
    s = near(P) & X
    C = two(*n4(P)) & X
    ok = (cnt(s) >= 7) & (cnt(C) > 0) & (cnt(P) >= 8)
    return keep(h, ok)


def group(A, B, orientation, L, R, Y, F, G):
    # positions in A range 0..9, B range 0..8.
    def height(a):
        h = np.zeros(a.shape[1], np.int32)
        for j, row in enumerate(a):
            h[row != 0] = j + 1
        return h

    na = height(A)
    nb = height(B)

    # If each half supplies three outer rows, refine the top-row tie
    # break using three rows in the original (root) coordinates.
    def outer(rows, heights):
        ix = np.arange(len(heights), dtype=np.int32)
        first = np.zeros(len(ix), np.int32)
        reflected = first.copy()
        for j in range(3):
            z = rows[heights - 1 - j, ix]
            first = (first << 10) | z
            reflected = (reflected << 10) | rev[z]
        return first, reflected

    a0, a1 = outer(A, na)
    b0, b1 = outer(B, nb)
    top = np.where(orientation, a1, a0)
    opp = np.where(orientation, a0, a1)
    del a0, a1
    # store first 10/9 rows, start from innermost
    reflect = np.concatenate([vec, rev]).astype(np.uint16)
    # Reorient the top half in the crossing row frame for the local tests.

    log("start", na.max(), nb.max())
    c = k = t = 0
    for j, (a, b, z, w) in enumerate(join(A, B, orientation, L, R, Y, F, G)):
        c += len(a)
        ha = na[a]
        hb = nb[b]
        ok = w <= ha + hb + 1
        # Reversal in the used width is the ten-column reversal shifted
        # right by 10-w. Unused high columns are zero in each field.
        right = orientation[a] ^ (z & 1024)
        bottom = np.where(right, b1[b], b0[b])
        other = np.where(right, b0[b], b1[b])
        smallest = np.minimum(bottom, np.minimum(opp[a], other) >> (10 - w))
        ok &= (ha < 3) | (hb < 3) | (top[a] <= smallest)
        a = a[ok]
        b = b[ok]
        z = z[ok]
        k += len(a)

        # rows aligned at seam
        for i in range(0, len(a), 30000):
            l = a[i : i + 30000]
            r = b[i : i + 30000]
            h = np.empty((20, len(l)), np.uint16)
            for m in range(10):
                h[9 - m] = reflect[A[m, l] + (z[i : i + 30000] & 1024)]
            h[10] = reflect[z[i : i + 30000]]
            for m in range(9):
                h[11 + m] = B[m, r]
            h = filter1(h)
            t += h.shape[1]
            if not h.shape[1]:
                continue
            active = np.flatnonzero(h.any(axis=1))
            h = h[active[0] : active[-1] + 1]
            for start in range(0, h.shape[1], 4096):
                v = h[:, start : start + 4096]
                for col in batch(v):
                    rows = list(map(int, v[:, col]))
                    require(not places(rows), ("unresolved", rows))
        if j % 200 == 0:
            log(j, c, k, t)

    require(c >= k >= t > 0, "empty search")
    log("layouts after cut, symmetry and local tests", c, k, t)


def main():
    for j, text in enumerate(seqs):
        score, xy = witness(text, moves[j])
        require(score == 48 + 2 * j and text.count("H") == 55 + j, "witness")
        require(sum(a == b == "H" for a, b in zip(text, text[1:])) == 39, "bonds")
        log(("S100a", "S100b")[j], moves[j], score)
    control(0)
    rows = control()
    sample = np.array(rows, np.uint16)[:, None]
    for split in range(1, len(rows)):
        a, b = sample[:split][::-1], sample[split:]
        raw = signature(a, b[0]) + signature(b, a[0])
        high = 32 + (16 << 6) + (16 << 11) + (2 << 16)
        bias = 16 + (9 << 6) + (8 << 11) + (1 << 16)
        require(((int(raw[0]) + bias) & high) == high, "cut control")
    require(filter1(sample).shape[1] == 1 and len(batch(sample)) == 1, "batch control")
    exclude_disconnected()
    st = solve(56)
    st = color(*st)
    gc.collect()
    st = compact(*st)
    gc.collect()
    st = parts(*st)
    gc.collect()
    group(*st)
    print("S100a 48..50 (upper from PR 472), S100b 50..51")
    print(json.dumps({"interval": ["50", "51"]}))


if __name__ == "__main__":
    main()

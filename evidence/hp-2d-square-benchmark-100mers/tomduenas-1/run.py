"""Certified optimality bound C in [48, 50] for S100a (2D square-lattice HP 100-mer)."""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import json
import time
import numpy as np


# --- spec_constants ---
"""Shared constants, role partitions, and walk verification for S100a."""

S100A = (
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
)
WALK48 = (
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLL"
    "DDLDRRDDRRURRUURDDDRURULURRURULLDLU"
)

assert len(S100A) == 100 and S100A.count("H") == 55 and S100A.count("P") == 45
assert len(WALK48) == 99

# 1-based sequence indices
Q_INDICES = (8, 19, 25, 38, 44, 55, 58, 87, 98)
Q_ODD = (19, 25, 55, 87)
Q_EVEN = (8, 38, 44, 58, 98)

# 14 disjoint H roles (total = 55)
PLAIN_ALONG = (22, 41, 47, 48, 49, 50, 51, 52, 61, 62, 63, 79, 80, 81)
PLAIN_DOUBLE_END = (21, 23, 40, 42, 46, 53, 60, 64, 78, 82)
MID_ROLE = (17, 89)
PLAIN_END = (100,)

U_ROLE = (7, 86, 97)
D_ROLE = (56, 57)
J_ROLE = (18, 88)
L_ROLE = (20, 24, 39, 43, 45, 54, 59)
NP_ROLE = (9, 26, 37)
N_END_ROLE = (99,)

PP_ROLE = (32, 33)
PN_ROLE = (10, 27, 36)
PM_ROLE = (16, 90)
RU_ROLE = (65, 77, 83)

P_SHORT = (34, 35, 84, 85)

ORDER_68 = (
    56, 57, 55, 54, 58, 59, 60,
    44, 43, 42, 41, 40, 39, 38, 37, 36, 35, 34, 33, 32, 45,
    86, 87, 88, 89, 90, 85, 84, 83, 82, 81, 80, 79, 78, 77,
    8, 7, 9, 10, 98, 97, 99, 100,
    19, 18, 17, 16, 20, 21, 22, 23, 24, 25, 26, 27,
    46, 47, 48, 49, 50, 51, 52, 53,
    61, 62, 63, 64, 65,
)

GAPS_5 = ((97, 90), (77, 65), (32, 27), (16, 10), (7, 0))


def verify_walk(seq, steps):
    """Expand moves, verify self-avoidance, and return exact non-bonded H-H contact count."""
    assert len(seq) == 100 and set(seq) == {"H", "P"} and len(steps) == 99
    step_map = {"U": (0, 1), "D": (0, -1), "L": (-1, 0), "R": (1, 0)}
    pts = [(0, 0)]
    for ch in steps:
        dx, dy = step_map[ch]
        x, y = pts[-1]
        pts.append((x + dx, y + dy))
    assert len(set(pts)) == 100, "walk is not self-avoiding"
    occ = {p: i for i, p in enumerate(pts)}
    contacts = 0
    for i, (x, y) in enumerate(pts):
        if seq[i] != "H":
            continue
        for dx, dy in ((1, 0), (0, 1)):
            j = occ.get((x + dx, y + dy))
            if j is not None and abs(j - i) >= 2 and seq[j] == "H":
                contacts += 1
    return contacts, pts


# --- mod_disconnected ---
"""Certified disconnected-core refutation for S100a at p(H) <= 20 (C >= 51)."""

import os


import itertools
from functools import cache
import numpy as np



def _splits(s):
    """Enumerate all 2^15 - 1 bipartitions of the 16 maximal contiguous H-runs in s."""
    runs = [list(g) for k, g in itertools.groupby(range(len(s)), lambda i: s[i] == "H") if k]
    assert len(runs) == 16 and sum(map(len, runs)) == 55
    run_of = {idx: ri for ri, r in enumerate(runs) for idx in r}
    q_edges = [
        (run_of[i - 1], run_of[i + 1])
        for i in range(1, len(s) - 1)
        if s[i - 1 : i + 2] == "HPH"
    ]
    run_n = [len(r) for r in runs]
    run_b = [sum(1 for idx in r if "P" in s[max(0, idx - 1) : idx + 2]) for r in runs]
    pairs = set()
    for k in range(1, len(runs)):
        for subset in itertools.combinations(range(len(runs)), k):
            sset = set(subset)
            n_a = sum(run_n[i] for i in subset)
            b_a = sum(run_b[i] for i in subset)
            q_a = sum(1 for u, v in q_edges if u in sset and v in sset)
            n_b = 55 - n_a
            b_b = sum(run_b[i] for i in range(len(runs)) if i not in sset)
            q_b = sum(1 for u, v in q_edges if u not in sset and v not in sset)
            pairs.add(((n_a, q_a, b_a), (n_b, q_b, b_b)))
    return pairs


def _strip(width, budget):
    cap = 1 << width
    by_size = [
        [max(j * min(width, k + d - j) for j in range(d + 1)) for d in range(budget + 1)]
        for k in range(width + 1)
    ]
    rev = [int(bin(x + cap)[3:][::-1], 2) for x in range(cap)]

    @cache
    def outgoing(x):
        choices = []
        for y in range(0 if x else 1, cap):
            cost = (y & ~(y >> 1)).bit_count() + (y & ~x).bit_count()
            l, r = (y * 2) % cap, y // 2
            now = ~y & ((l & r) | (x & (l | r)))
            later = (x & y & l & r) | (~(y | now) & (l | r | x))
            choices.append((cost, y, y.bit_count(), now.bit_count(), later))
        return sorted(choices)

    @cache
    def feasible(x, n, d):
        out = []
        for delta, y, m, ready, later in outgoing(x):
            if delta > d or width + by_size[width][d - delta] < n:
                break
            if m <= n and n - m <= by_size[m][d - delta]:
                out.append((y, later, n - m, d - delta, ready))
        return out

    def row(x, t, n, d):
        return costs(rev[x], rev[t], n, d) if rev[x] < x else costs(x, t, n, d)

    @cache
    def costs(x, t, n, d):
        if n == 0:
            return (0,) + (64,) * 10
        best = [64] * 11
        for y, u, m, b, z in feasible(x, n, d):
            rest = row(y, u, m, b)
            add = (x & t & y).bit_count()
            got = z + (t & y & ~x).bit_count()
            for i in range(11):
                v = add + rest[max(0, i - got)]
                if v < best[i]:
                    best[i] = v
        return tuple(best)

    @cache
    def branches(x, t, n, d, need, allow):
        out = []
        for y, u, m, b, z in feasible(x, n, d):
            a = allow - (x & t & y).bit_count()
            q = max(0, need - z - (t & y & ~x).bit_count())
            if row(y, u, m, b)[q] <= a:
                out.append((y, u, m, b, q, a))
        return out

    def row_batches(n, q, allow, batch_size=16384):
        """Yield (H_rows, seen_count) as uint16 arrays of shape (R, B)."""
        buf = []
        max_rows = 0

        def visit(state, rows):
            nonlocal max_rows
            if state[2] == 0:
                if len(rows) > max_rows:
                    max_rows = len(rows)
                buf.append(rows)
                if len(buf) >= batch_size:
                    arr = np.zeros((max_rows, len(buf)), dtype=np.uint16)
                    for col_i, rtuple in enumerate(buf):
                        arr[: len(rtuple), col_i] = rtuple
                    buf.clear()
                    yield arr
            else:
                for child in branches(*state):
                    yield from visit(child, rows + (child[0],))

        yield from visit((0, 0, n, budget, q, allow), ())
        if buf:
            arr = np.zeros((max_rows, len(buf)), dtype=np.uint16)
            for col_i, rtuple in enumerate(buf):
                arr[: len(rtuple), col_i] = rtuple
            buf.clear()
            yield arr

    def clear():
        for f in (outgoing, feasible, costs, branches):
            f.cache_clear()

    return row, row_batches, clear


def _neighborhood_np(h):
    r = np.zeros((h.shape[0] + 2, h.shape[1]), dtype=np.uint16)
    r[1:-1] = h << 1
    left, right, above, below = r[1:-1] << 1, r[1:-1] >> 1, r[:-2], r[2:]
    opp, vert = left & right, above & below
    x, y = left | right, above | below
    return opp | vert | (x & y), (opp & y) | (vert & x), opp & vert


def _recheck_batches(row_batches, n, q, b):
    seen = conflicts = triple = 0
    surv = []
    for h_raw in row_batches(n, q, n - b):
        cnt = h_raw.shape[1]
        seen += cnt
        h = h_raw << 1
        two, three, four = _neighborhood_np(h_raw)
        x = two & ~h
        force = x & ~three
        xcnt = np.bitwise_count(x).sum(axis=0, dtype=np.int16)
        icnt = np.bitwise_count(h & four).sum(axis=0, dtype=np.int16)
        assert np.all(np.bitwise_count(h).sum(axis=0) == n)
        assert np.all(xcnt >= q) and np.all(icnt <= n - b)

        # Degree-2 Q conflict test (no QHQ in S100a)
        r_f = np.zeros((h.shape[0] + 2, cnt), dtype=np.uint16)
        r_f[1:-1] = force
        lf, rf, af, bf = r_f[1:-1] << 1, r_f[1:-1] >> 1, r_f[:-2], r_f[2:]
        cf_two = (lf & rf) | (af & bf) | ((lf | rf) & (af | bf))
        cf_cnt = np.bitwise_count(cf_two & h).sum(axis=0, dtype=np.int16)
        kill_cf = cf_cnt > 2 * (xcnt - q)
        c_cf = int(kill_cf.sum())
        conflicts += c_cf
        if c_cf == cnt:
            continue

        # Degree-3 rigid group test on remaining boards
        rem = np.flatnonzero(~kill_cf)
        hr = h[:, rem]
        rig = hr & three[:, rem] & ~four[:, rem]
        r_rig = np.zeros((hr.shape[0] + 2, len(rem)), dtype=np.uint16)
        r_rig[1:-1] = rig
        lr, rr, ar, br = r_rig[1:-1] << 1, r_rig[1:-1] >> 1, r_rig[:-2], r_rig[2:]
        opp_r, vert_r = lr & rr, ar & br
        xr, yr = lr | rr, ar | br
        three_r = (opp_r & yr) | (vert_r & xr)
        four_r = opp_r & vert_r
        needed = np.bitwise_count(three_r & ~hr).sum(axis=0, dtype=np.int16) + np.bitwise_count(
            four_r & ~hr
        ).sum(axis=0, dtype=np.int16)
        kill_tr = (needed + icnt[rem]) > (n - b)
        c_tr = int(kill_tr.sum())
        triple += c_tr
        if c_tr != len(rem):
            surv.append(hr[:, ~kill_tr])
    return seen, conflicts, triple, surv


def _near_u32(m):
    u = np.zeros_like(m)
    u[1:] = m[:-1]
    d = np.zeros_like(m)
    d[:-1] = m[1:]
    return u | d | (m << 1) | (m >> 1)


def _refute_rect_bridge(surv_batches, n_a, d, q_bridge):
    """Refute surviving B-boards when A is a solid rectangle of half-perimeter d and area n_a."""
    if not surv_batches:
        return True
    ah, aw = d // 2, d - (d // 2)
    if ah * aw != n_a:
        return False
    shapes = [(ah, aw)] if ah == aw else [(ah, aw), (aw, ah)]
    arr = np.hstack(surv_batches)
    r0, b_cnt = arr.shape
    pad = max(ah, aw) + 2
    grid_b = np.zeros((r0 + 2 * pad, b_cnt), dtype=np.uint32)
    grid_b[pad : pad + r0] = arr.astype(np.uint32) << pad
    n_b = _near_u32(grid_b)
    forb = grid_b | n_b
    for sh, sw in shapes:
        row_bits = (1 << sw) - 1
        for r_pos in range(r0 + 2 * pad - sh + 1):
            for c_pos in range(32 - sw + 1):
                a_mask = np.zeros(r0 + 2 * pad, dtype=np.uint32)
                a_mask[r_pos : r_pos + sh] = row_bits << c_pos
                disj = ~np.any((a_mask[:, None] & forb) != 0, axis=0)
                if not disj.any():
                    continue
                n_a_mask = _near_u32(a_mask[:, None])[:, 0]
                bridges = np.bitwise_count(n_a_mask[:, None] & n_b[:, disj]).sum(axis=0)
                if (bridges >= q_bridge).any():
                    return False
    return True


def check_disconnected(p_max=20):
    """Verify WALK48 attains C=48 and refute all disconnected K cores for S100a at p(H)<=p_max."""
    assert S100A.count("H") == 55 and sum(S100A[i : i + 2] == "HH" for i in range(99)) == 39
    c_w, _ = verify_walk(S100A, WALK48)
    assert c_w == 48
    pairs = _splits(S100A)
    residual = {}
    total = 0
    for d in range(2, (p_max // 2) + 1):
        t = p_max - d
        cases = [(a, b) for a, b in sorted(pairs) if sum(a[:2]) <= d * d // 4 and sum(b[:2]) <= t * t // 4]
        if not cases:
            continue
        total += len(cases)
        row, row_batches, clear = _strip(t // 2, t)
        for (n_a, q_a, _), (n, q, b) in cases:
            if row(0, 0, n, t)[q] <= n - b:
                seen, cf, tr, surv = _recheck_batches(row_batches, n, q, b)
                if surv:
                    q_bridge = 9 - q_a - q
                    if not _refute_rect_bridge(surv, n_a, d, q_bridge):
                        residual[(t, n, q, b)] = (seen, cf, tr)
        clear()
    return total, residual

# --- mod_narrow ---
"""Width <= 10 perimeter-cut half-board generator and 10-lane packed screen for S100a."""

import time
import numpy as np

pc = np.bitwise_count

W = 10
N_H = 55
MAXA = 54
P_MAX = 20
Q_MAX = 9


def _build_seams(store):
    M = 1 << W
    options = lens = even = odd = ix = None
    a = np.arange(M, dtype=np.int32)
    rev = np.asarray([int(format(int(i), f"0{W}b")[::-1], 2) for i in a], dtype=np.int32)
    pc_lut = np.asarray([int(i).bit_count() for i in a], np.uint8)

    def setup():
        x = a[:, None]
        y = a[None, :]
        l = (y << 1) & (M - 1)
        r = y >> 1
        ready = ~y & ((l & r) | (x & (l | r)))
        t = (x & y & l & r) | (~y & (l | r | x) & ~ready)
        k = y * M + t
        rv = rev[y] * M + rev[t]
        both = np.minimum(k, rv)
        cost = pc_lut[y & ~x] + pc_lut[y & ~(y << 1)]
        states, where = np.unique(both, return_inverse=True)
        z = where.reshape((M, M)).astype(np.int32) * 2 + (rv < k)
        cost[0, 0] = 77
        area = np.zeros((W + 1, P_MAX + 1), np.uint8)
        for kk in range(W + 1):
            for d in range(P_MAX + 1):
                area[kk, d] = max(j * min(W, kk + d - j) for j in range(d + 1))
        md = np.asarray(
            [[np.searchsorted(area[kk], n) for n in range(N_H + 1)] for kk in range(W + 1)],
            np.uint8,
        )
        return states // M, states % M, z.ravel(), ready.astype(np.int32).ravel(), cost, md

    X, T, Z, R, C, D = setup()
    S = len(X)
    F = int(np.argmax(X > 0))

    def order(n):
        art = np.where(pc_lut <= n, D[pc_lut, n - pc_lut.astype(np.int32)], 77).astype(np.uint8)
        cost = C + art
        idx = np.argsort(cost, kind="stable").astype(np.int32)
        count = np.bincount((a[:, None] * 256 + cost).ravel(), minlength=M * 256).reshape(M, 256)[:, : P_MAX + 1]
        return (idx + a[:, None] * M).ravel(), np.cumsum(count.T, axis=0, dtype=np.int32)

    def arcs(v, idx, L):
        L = L[X[v]]
        v = v[L > 0]
        L = L[L > 0]
        if len(v) == 0:
            return
        for k in range(0, len(v), 4096):
            b = v[k : k + 4096]
            l = L[k : k + 4096]
            offset = l.cumsum(dtype=np.int32) - l
            row = np.repeat(np.arange(len(b), dtype=np.int32), l)
            j = idx[np.arange(len(row), dtype=np.int32) + (X[b] * M - offset)[row]]
            d = C.ravel()[j]
            y = j & (M - 1)
            yield b, row, j, d, y, offset

    def reach():
        V = np.zeros((N_H + 1, P_MAX + 1, S), np.bool_)
        V[N_H, P_MAX, 0] = True
        for n in range(N_H, 0, -1):
            ds = np.nonzero(V[n].any(axis=1))[0]
            if len(ds) == 0:
                continue
            oi, ns = order(n)
            for d in ds:
                u = V[n, d]
                for f, t in ((F, S), (0, F)):
                    v = np.flatnonzero(u[f:t]).astype(np.int32) + f
                    for b, row, j, c, y, o in arcs(v, oi, ns[d]):
                        V[n - pc_lut[y].astype(np.int32), d - c.astype(np.int32), Z[j] // 2] = True
        return V

    def costs(V):
        idx = np.zeros(V.shape, np.int32)
        idx[V] = np.arange(V.sum(), dtype=np.int32) + 1
        U = np.full((int(V.sum()) + 1, Q_MAX + 1), 63, np.uint8)
        U[idx[0][V[0]], 0] = 0
        qrange = np.arange(Q_MAX + 1, dtype=np.int32)[None, :]
        for n in range(1, N_H + 1):
            ds = np.nonzero(V[n].any(axis=1))[0]
            if len(ds) == 0:
                continue
            oi, ns = order(n)
            for d in ds:
                u = V[n, d]
                for f, t in ((0, F), (F, S)):
                    v = np.flatnonzero(u[f:t]).astype(np.int32) + f
                    for b, row, j, c, y, o in arcs(v, oi, ns[d]):
                        assert o[-1] < len(row)
                        ch = idx[n - pc_lut[y].astype(np.int32), d - c.astype(np.int32), Z[j] // 2]
                        x = j >> W
                        t0 = T[b][row] & y
                        dc = pc_lut[R[j]] + pc_lut[t0 & ~x]
                        di = pc_lut[t0 & x]
                        ru = U[ch[:, None], np.maximum(0, qrange - dc[:, None])] + di[:, None]
                        U[idx[n, d, b]] = np.minimum.reduceat(ru, o, axis=0)
        return idx, U

    def buildtables():
        nonlocal options, lens, even, odd, ix
        area = np.zeros((W + 1, P_MAX + 1), np.int16)
        for b in range(P_MAX + 1):
            for j in range(b + 1):
                area[:, b] = np.maximum(area[:, b], j * np.minimum(W, np.arange(W + 1) + b - j))
        area = area[pc_lut]
        c = pc_lut[a] + pc_lut[a & ~(a << 1)]
        y = a[None, :]
        C16 = C.astype(np.int16)
        options = np.empty((18, M, M), np.int32)
        lens = np.empty((18, M, N_H + 1), np.uint16)
        for p in range(18):
            need = N_H - pc_lut.astype(np.int16) - area[y, np.maximum(P_MAX - p - C16, 0)]
            need[2 * (p + C16) > P_MAX + c] = N_H + 1
            need = np.maximum(need, 0)
            options[p] = np.argsort(need, kind="stable").astype(np.int32) + a[:, None] * M
            lens[p] = np.bincount((need + a[:, None] * 64).ravel(), minlength=M * 64).reshape(M, 64)[:, : N_H + 1].cumsum(1)
        options = options.ravel()
        lens = lens.reshape(-1, N_H + 1)
        even = pc_lut[a & 0x555]
        odd = pc_lut[a & 0xAAA]
        ix = np.arange(180_000, dtype=np.int32)

    def children(b, idx, U, start=False):
        A, E, p, q, r, i, j, x = b[:8]
        k = p.astype(np.int32) * M + x
        L = lens[k, A]
        n = L.cumsum(dtype=np.int32)
        if not n[-1]:
            return
        h = 0
        while h < len(n):
            base = 0 if h == 0 else n[h - 1]
            z = np.searchsorted(n, base + len(ix), "right")
            assert z > h
            row = np.repeat(np.arange(h, z, dtype=np.int32), L[h:z])
            args = ix[: len(row)] + (k[row] * M - (n[row] - L[row] - base))
            h = z
            t = options[args]
            y = t & (M - 1)
            x0 = x[row]
            a0 = A[row]
            aa = a0 + pc_lut[y]
            ee = a0 - E[row] + even[y]
            pp = p[row] + C.ravel()[t]
            prev = b[8, row]
            l = (x0 << 1) & (M - 1)
            rr = x0 >> 1
            f = x0 & l & rr & prev & y
            g = ~x0 & (l ^ rr ^ prev) & ~(l & rr & prev) & y
            yq = R[t]
            qi = r[row] + even[yq] + odd[g]
            ri = q[row] + odd[yq] + even[g]
            ii = j[row] + odd[f]
            ji = i[row] + even[f]
            id0 = idx[N_H - np.minimum(aa, N_H), P_MAX - pp, Z[t] >> 1]
            # Two-phase keep condition:
            # Phase 0: seam-even=OddSeq (28H, 4Q, <=13I), seam-odd=EvenSeq (27H, 5Q, <=14I)
            # Phase 1: seam-even=EvenSeq (27H, 5Q, <=14I), seam-odd=OddSeq (28H, 4Q, <=13I)
            qn0 = (4 - np.minimum(qi, 4)) + (5 - np.minimum(ri, 5))
            ok0 = (ee <= 28) & (aa - ee <= 27) & (ii <= 13) & (ji <= 14) & (U[id0, qn0] + ii + ji <= 27)
            qn1 = (5 - np.minimum(qi, 5)) + (4 - np.minimum(ri, 4))
            ok1 = (ee <= 27) & (aa - ee <= 28) & (ii <= 14) & (ji <= 13) & (U[id0, qn1] + ii + ji <= 27)
            keep = (aa <= MAXA) & (ok0 | ok1)
            if start:
                keep &= y <= rev[y]
            ids = np.flatnonzero(keep)
            if not len(ids):
                continue
            out = np.empty((len(b) + 1, len(ids)), np.uint16)
            for u, v in enumerate((aa, ee, pp, qi, ri, ii, ji, y)):
                out[u] = v[ids]
            out[8:] = b[7:, row[ids]]
            yield out

    def add(n, b):
        assert 1 <= n <= 10 and len(b) == 8 + n
        store.max_depth = max(store.max_depth, n)
        x = b[7]
        d = 2 * b[2] - pc_lut[x] - pc_lut[x & ~(x << 1)]
        keep = (d < P_MAX) | (2 * b[0] >= N_H + pc_lut[x])
        if not keep.any():
            return
        b = b[:, keep]
        key = (b[0] << 5) | b[1]
        order_idx = np.argsort(key, kind="stable")
        key = key[order_idx]
        rows = b[7 : 7 + n]
        code = rows[min(n, 6) - 1].astype(np.uint64)
        for j in range(min(n, 6) - 2, -1, -1):
            code = (code << 10) | rows[j]
        code = code[order_idx]
        tail = rows[6:, order_idx] if n > 6 else None
        extra = (rows[-1] != rev[rows[-1]])[order_idx]
        starts = np.r_[0, np.flatnonzero(key[1:] != key[:-1]) + 1, len(key)]
        amounts = np.add.reduceat(extra, starts[:-1], dtype=np.int32)
        for lo, hi, ex in zip(starts, starts[1:], amounts):
            k = int(key[lo])
            a_val, e_val = k >> 5, k & 31
            dst = store.part.setdefault((a_val, e_val, n), [])
            dst.append((code[lo:hi], tail[:, lo:hi] if tail is not None else None))
            store.num[a_val, e_val, 0] += hi - lo
            store.num[a_val, a_val - e_val, 1] += ex

    def visit(n, b):
        add(n, b)
        for child in children(b, idx, U):
            visit(n + 1, child)

    assert __debug__ and S < 65536 and X[0] == T[0] == 0
    V = reach()
    idx, U = costs(V)
    del V
    buildtables()
    store.rev = rev.astype(np.uint16)
    for child in children(np.zeros((9, 1), np.uint16), idx, U, True):
        visit(1, child[:-1])
    del visit


class SeamStore:
    """Store S100a halves by (population, seam-local even count)."""

    def __init__(self):
        self.part = {}
        self.num = np.zeros((N_H + 1, 29, 2), np.int64)
        self.max_depth = 0
        _build_seams(self)

    def keys(self):
        a, e = np.nonzero(self.num.sum(2))
        return [(int(x), int(y)) for x, y in zip(a, e)]

    @staticmethod
    def _unpack(rows, out, A, E):
        n = len(rows)
        p = np.zeros(rows.shape[1], np.uint16)
        counts = np.zeros((4, rows.shape[1]), np.uint16)
        for k, x in enumerate(rows):
            above = np.uint16(0) if not k else rows[k - 1]
            below = np.uint16(0) if k + 1 == n else rows[k + 1]
            l = x << 1
            r = x >> 1
            p += np.bitwise_count(x & ~l) + np.bitwise_count(x & ~above)
            q = ~x & ((l & r) | (above & below) | ((l | r) & (above | below)))
            i = x & l & r & above & below
            counts[k & 1] += np.bitwise_count(q & 0x155)
            counts[1 - (k & 1)] += np.bitwise_count(q & 0x2AA)
            counts[2 + (k & 1)] += np.bitwise_count(i & 0x155)
            counts[3 - (k & 1)] += np.bitwise_count(i & 0x2AA)
        out[:, 0] = A
        out[:, 1] = E
        out[:, 2] = p
        out[:, 3:7] = counts.T
        out[:, 7 : 7 + n] = rows.T
        out[:, 7 + n :] = 0

    def load(self, A, E, top=False):
        if not (0 <= A <= N_H and 0 <= E <= 28 and 0 <= A - E <= 28):
            return np.empty((0, 17), np.uint16)
        size = int(self.num[A, E, 0]) + (0 if top else int(self.num[A, E, 1]))
        out = np.empty((size, 17), np.uint16)
        pos = 0
        for mirror in range(1 if top else 2):
            e = A - E if mirror else E
            for n in range(1, 11):
                parts = self.part.get((A, e, n))
                if not parts:
                    continue
                code = np.concatenate([p[0] for p in parts])
                tail = np.concatenate([p[1] for p in parts], axis=1) if n > 6 else None
                for lo in range(0, len(code), 131072):
                    hi = min(len(code), lo + 131072)
                    rows = np.empty((n, hi - lo), np.uint16)
                    chunk = code[lo:hi]
                    for k in range(min(n, 6)):
                        rows[k] = (chunk >> (10 * k)) & 1023
                    if n > 6:
                        rows[6:] = tail[:, lo:hi]
                    if mirror:
                        select_mask = rows[-1] != self.rev[rows[-1]]
                        rows = self.rev[rows[:, select_mask]].T.copy().T
                    end = pos + rows.shape[1]
                    self._unpack(rows, out[pos:end], A, E)
                    pos = end
        assert pos == size
        return out


def expand(l):
    assert l.min(initial=0) >= 0 and l.sum(dtype=np.int64) < 2**31
    ends = l.cumsum(dtype=np.int32)
    rows = np.repeat(np.arange(len(l), dtype=np.int32), l)
    sub = np.arange(len(rows), dtype=np.int32) - (ends - l)[rows]
    return rows, sub


def prepare(b, top, phase):
    p, q, r, i, j, x, a = b[:, 2:9].T
    l = (x << 1) & 1023
    u = x >> 1
    t = (a & l & u & x) | (~x & (a ^ l ^ u) & ~(a & l & u))
    reached = np.bitwise_or.reduce(b[:, 7:], axis=1) & 1
    sig = (p.astype(np.uint64) << 1) | reached
    for bits, v in ((10, x), (10, t), (5, q), (5, r), (5, i), (5, j)):
        sig <<= bits
        sig |= v
    order = np.argsort(sig, kind="stable").astype(np.int32)
    s = sig[order]
    del sig
    o = np.r_[0, np.flatnonzero(s[1:] != s[:-1]) + 1].astype(np.int32)
    k = np.diff(o, append=len(order)).astype(np.int32)
    s = s[o]
    group, pos, ln = np.unique(s >> 30, return_index=True, return_counts=True)
    px = group.astype(np.int32)
    x = px & 1023
    p = px >> 11
    left = (px >> 10) & 1
    v = s.astype(np.int32)
    t = (v >> 20) & 1023
    q = (v >> 15) & 31
    r = (v >> 10) & 31
    i = (v >> 5) & 31
    j = v & 31
    if not top:
        q, r, i, j = r, q, j, i
    imax0 = 13 if phase == 0 else 14
    imax1 = 14 if phase == 0 else 13
    val = q + (r << 8) + ((imax0 - i) << 16) + ((imax1 - j) << 24)
    return x, p, pos.astype(np.int32), ln.astype(np.int32), t, val, k, o, order, left


def project(a, b, A, B, parity):
    x, p, o, k, t, v = A[:6]
    row, off = expand(k[a])
    index = o[a[row]] + off
    after = B[0][b[row]] & t[index]
    xx = x[a[row]]
    g = after & ~xx
    h = after & xx
    val = (
        v[index]
        + pc(g & parity).astype(np.int32)
        + (pc(g & (1023 - parity)).astype(np.int32) << 8)
        - (pc(h & parity).astype(np.int32) << 16)
        - (pc(h & (1023 - parity)).astype(np.int32) << 24)
    )
    pos = (val.view(np.uint32) & np.uint32(0x80808080)) == 0
    lengths = np.bincount(row[pos], minlength=len(a)).astype(np.int32)
    return lengths, index[pos], val[pos]


SLOTS = 4


class Hist:
    def __init__(self, g):
        n = len(g[5]) * SLOTS
        assert n < 2**31
        self.masks = np.zeros(n, np.uint64)
        self.slack = np.zeros((4, n), np.uint8)

    def record(self, side, opp, bins, partners, slack, slot, left):
        assert SLOTS * len(side[1]) < 2**31
        key = bins * SLOTS + slot
        width = SLOTS * len(side[1])
        seen = np.zeros(width, np.uint64)
        np.bitwise_or.at(seen, key, opp[6][partners])
        live = np.flatnonzero(seen).astype(np.int32)
        lengths = np.bincount(side[4], minlength=len(side[1])).astype(np.int32)
        base = lengths.cumsum(dtype=np.int32) - lengths
        parent = live // SLOTS
        row, within = expand(lengths[parent])
        sig = side[3][base[parent][row] + within] * SLOTS + (live % SLOTS)[row]
        np.bitwise_or.at(self.masks, sig, seen[live][row])
        for j in range(4):
            cap = np.zeros(width, np.uint8)
            np.maximum.at(cap, key, ((slack >> (8 * j)) & 255).astype(np.uint8))
            np.maximum.at(self.slack[j if left else (j ^ 1)], sig, cap[live][row])
        rename = np.empty(width, np.int32)
        rename[live] = np.arange(len(live), dtype=np.int32)
        return sig, row, len(live), rename[key]


def proj(a, b, A, B, parity):
    lens, index, v = project(a, b, A, B, parity)
    row = np.repeat(np.arange(len(a), dtype=np.int32), lens)
    if len(row) == 0:
        return None
    k = (row.astype(np.uint64) << 32) | v.astype(np.uint32)
    order = np.argsort(k, kind="stable").astype(np.int32)
    k = k[order]
    start = np.r_[0, np.flatnonzero(k[1:] != k[:-1]) + 1].astype(np.int32)
    u = k[start]
    groups = np.bincount((u >> 32).astype(np.int32), minlength=len(a)).astype(np.int32)
    length = np.diff(start, append=len(k)).astype(np.int32)
    inv = np.repeat(np.arange(len(start), dtype=np.int32), length)
    idx = index[order]
    wt = np.add.reduceat(A[6][idx], start, dtype=np.int64)
    actual = a[row[order]]
    facing = B[0][b[row[order]]]
    x = A[0][actual].astype(np.uint64)
    t = A[4][idx].astype(np.uint64)
    add = facing.astype(np.uint64) & t
    interior = x & add
    possible = ~x & (add | ((~t) & ((x << 1) | (x >> 1)))) & 1023
    fields = x | ((1023 - x) << 10) | (possible << 20) | (interior << 30)
    flags = np.bitwise_or.reduceat(fields, start)
    return groups, u.astype(np.int32), wt, idx, inv, None, flags


def census(L, R, A, phase, saved=None, p_limit=P_MAX):
    x, p, o, k, t, v, m = L[:7]
    y, h, u, z, w, j, n = R[:7]
    e = 2 * p - pc(x) - pc(x & ~(x << 1))
    f = 2 * h - pc(y) - pc(y & ~(y << 1))
    G = Hist(L)
    H = Hist(R)
    work = np.zeros(7, np.int64)
    if phase == 0:
        addend = np.uint32(0x72737B7C)
        target = np.int32(0x0E0D0504)
    else:
        addend = np.uint32(0x73727C7B)
        target = np.int32(0x0D0E0405)

    for offset in range(0, len(x), 500):
        cost = p[offset : offset + 500, None] + h[None, :] - pc(x[offset : offset + 500, None] & y[None, :])
        tt = slice(offset, offset + 500)
        ok = (cost <= p_limit) & (e[tt, None] <= cost) & (f[None, :] < cost)
        ok &= (e[tt, None] < cost) | (2 * A >= N_H + pc(x[tt, None]))
        ok &= (L[9][tt, None] | R[9][None, :]) != 0
        a, b = np.where(ok)
        a = a.astype(np.int32) + offset
        b = b.astype(np.int32)
        bound = (k[a].astype(np.int64) * z[b]).cumsum()
        stop = 0
        while stop < len(a):
            lo = stop
            stop = max(lo + 1, int(np.searchsorted(bound, (bound[lo - 1] if lo else 0) + 1350000, side="right")))
            ar = a[lo:stop]
            br = b[lo:stop]
            g = proj(ar, br, L, R, 0x155)
            h0 = proj(br, ar, R, L, 0x2AA)
            if g is None or h0 is None:
                continue
            l1, b1, w1 = g[:3]
            l2, b2, w2 = h0[:3]
            products = l1.astype(np.int64) * l2
            assert products.sum() < 2**31 and products.max(initial=0) < 2**31
            row, off = expand(products.astype(np.int32))
            if not len(row):
                continue
            ia = (l1.cumsum(dtype=np.int32) - l1)[row] + off // l2[row]
            ib = (l2.cumsum(dtype=np.int32) - l2)[row] + off % l2[row]
            total = b1[ia] + b2[ib]
            keep = ((total.view(np.uint32) + addend) & np.uint32(0x80808080)) == np.uint32(0x80808080)
            ga = ia[keep]
            gb = ib[keep]
            a0 = np.bincount(ga, minlength=len(b1)) > 0
            b0 = np.bincount(gb, minlength=len(b2)) > 0
            if not len(ga):
                work[1] += len(keep)
                continue
            slack = total[keep] - target
            slot = ((slack & 255) > 0).astype(np.int32) + 2 * ((slack & 0xFF00) > 0)
            sg = G.record(g, h0, ga, gb, slack, slot, True)
            sh = H.record(h0, g, gb, ga, slack, slot, False)
            if saved is not None:
                saved.append((sg, sh, slack))
            work += [len(ga), len(keep), w1[ga] @ w2[gb], w1[ga].sum(), w2[gb].sum(), w1[a0].sum(), w2[b0].sum()]
    return G, H, work


def buckets(a=None, e=None):
    """Yield (A, E, phase, upper, lower) in canonical groups."""
    d = SeamStore()
    assert d.max_depth <= 10
    if P_MAX == 22:
        assert int(d.num[:, :, 0].sum()) == 52406976 and d.max_depth == 10
    for n, k in d.keys():
        if n < 28 or (a is not None and n != a) or (e is not None and k != e):
            continue
        upper = None
        for phase in (0, 1):
            e_lower = (27 if phase == 0 else 28) + k - n
            lower = d.load(N_H - n, e_lower, True)
            if not len(lower):
                continue
            x = lower[:, 7]
            p = lower[:, 2]
            ok = 2 * p - pc(x) - pc(x & ~(x << 1)) < P_MAX
            if not ok.any():
                continue
            lower = lower[ok]
            del x, p, ok
            if upper is None:
                upper = d.load(n, k, False)
            if len(upper):
                yield n, k, phase, upper, lower
            del lower
        del upper


def _groups(S, F, b, score_fn, pre, phase):
    keys = np.flatnonzero(F.masks).astype(np.int32)
    if not len(keys):
        return None
    row, within = expand(S[6][keys // SLOTS])
    source = S[8][(S[7][keys // SLOTS])[row] + within]
    keys = keys[row]
    del row, within
    ids = np.empty(len(keys), np.int32)
    accepted = np.empty(len(keys), np.int32)
    charges = None
    pos = 0
    for start in range(0, len(keys), 16384):
        i = source[start : start + 16384]
        ss = keys[start : start + 16384]
        word = F.masks[ss]
        up, empty, x0, i0 = (((word >> j) & 1023).astype(np.uint16) for j in (0, 10, 20, 30))
        h = b[i, 7:].T.copy()
        ok, c = score_fn(h, 1023 - empty, up, x0, i0, F.slack[:, ss].astype(np.int8), pre, phase)
        assert ok.dtype == np.bool_ and ok.shape == (len(i),)
        assert c.dtype == np.int8 and c.ndim == 2 and c.shape[1] == len(i)
        if charges is None:
            charges = np.empty((len(keys), len(c)), np.int8)
        take = np.flatnonzero(ok)
        hi = pos + len(take)
        ids[pos:hi] = i[take]
        charges[pos:hi] = c.T[take]
        accepted[pos:hi] = ss[take]
        pos = hi
    if not pos:
        return None
    lengths = np.bincount(accepted[:pos], minlength=len(F.masks)).astype(np.int32)
    return lengths.cumsum(dtype=np.int32) - lengths, lengths, ids[:pos], charges[:pos]


def _members(s, meta):
    idx, inv, m, ar = s
    off, cnt, ids, charges = meta[:4]
    n = cnt[idx]
    total = np.bincount(inv, weights=n, minlength=m).astype(np.int32)
    return total[ar], total.cumsum(dtype=np.int32)[ar] - total[ar], off[idx], n


def n_cnt(mask):
    return np.bitwise_count(mask).sum(0, dtype=np.int8)


def paircount(mask, e):
    return n_cnt(mask & e), n_cnt(mask & ~e)


def neigh(h, opp=0):
    z = (h << 1) | (h >> 1)
    z[1:] |= h[:-1]
    z[:-1] |= h[1:]
    z[0] |= opp
    return z


def degree(h, opp=0):
    l, r = h << 1, h >> 1
    u = np.empty_like(h)
    d = np.empty_like(h)
    u[0] = opp
    u[1:] = h[:-1]
    d[-1] = 0
    d[:-1] = h[1:]
    a, b = l & r, u & d
    e, f = l | r, u | d
    return a | b | (e & f), (a & f) | (b & e), a & b


def two(h, opp=0):
    l, r = h << 1, h >> 1
    u = np.empty_like(h)
    d = np.empty_like(h)
    u[0] = opp
    u[1:] = h[:-1]
    d[-1] = 0
    d[:-1] = h[1:]
    return (l & r) | (u & d) | ((l | r) & (u | d))


def select(e, a, b):
    return a * e | b * ~e


def score(h, lo, up, x0, i0, slack, pre, phase):
    """S100a half-layout feasibility screen returning (ok, 10-lane charges)."""
    h = h << 2
    lo = lo << 2
    up = up << 2
    x0 = x0 << 2
    i0 = i0 << 2
    e = np.array([0x5555, 0xAAAA] * 10, np.uint16)[: len(h), None]
    qe, qo, se, so = slack.astype(np.int8, copy=False)

    xl, y, il = degree(h, lo)
    xl &= ~h
    il &= h
    x = xl.copy()
    hi = il.copy()
    yh = y.copy()
    r = h[0]
    l = r << 1
    v_r = r >> 1
    d = h[1]
    u = up
    x[0] = ~r & ((l & v_r) | (d & u) | ((l | v_r) & (d | u)))
    hi[0] = r & l & v_r & d & u
    yh[0] = (l & v_r & (d | u)) | (d & u & (l | v_r))

    rigid = h & y & ~hi
    tr2, tr, qq = degree(rigid)
    tr &= ~h
    qq &= ~h
    ne, no = paircount(tr, e)
    ce, co = paircount(qq, e)
    be, bo = no + co, ne + ce
    de = se - be
    do = so - bo

    # Early Tier-1 independent set V^* (excluding N_P superset) + degree-2 conflict screen
    def _nf_early(a):
        z = neigh(a, ~lo)
        z[-1] = 65535
        return z

    np_sup = (h & ~il) & _nf_early((~h) & _nf_early(~h)) & neigh(h & neigh(x, x0), up)
    v_star = h & ~(hi | neigh(hi | x, i0 | x0) | np_sup)
    z_star = v_star & ~neigh(v_star, up)
    ok = (de >= 0) & (do >= 0) & (n_cnt((v_star & e) | z_star) <= 1 + se + so) & (n_cnt((v_star & ~e) | z_star) <= 1 + se + so)
    conflict = h & two(xl & ~yh)
    cf, cg = paircount(conflict, e)
    ok &= (cg <= 2 * qe) & (cf <= 2 * qo)

    idx = np.flatnonzero(ok)
    if not len(idx):
        return ok, np.zeros((14, len(ok)), np.int8)

    qe, qo, se, so, be, bo, de, do, up, lo, x0, i0 = (
        a.take(idx) for a in (qe, qo, se, so, be, bo, de, do, up, lo, x0, i0)
    )
    h, x, y, xl, hi, yh, il, tr, rigid = (
        a.take(idx, axis=1) for a in (h, x, y, xl, hi, yh, il, tr, rigid)
    )

    nh = lambda a: neigh(a, up)
    nq = lambda a: neigh(a, x0)

    def nf(a):
        z = neigh(a, ~lo)
        z[-1] = 65535
        return z

    req = xl & select(e, qe <= 0, qo <= 0)
    free = ~(h | req)
    prep = free & nf(free)
    b = h & ~il

    pl = hi | (h & select(e, de > 0, do > 0)) | (rigid & neigh(tr, ~lo))
    N = b & nq(x)
    P = b & nf(prep)
    U = b & ~y & nq(x) & nf(prep)

    def pair(a, bb):
        return nh(a) & nh(bb) & two(a | bb, up)

    plain2 = pl & nh(pl)
    mid = pl & pair(P, N)
    plain_end = pl & nh(N)
    all_plain = plain2 | mid | plain_end

    D = N & nh(N)
    J = N & nh(mid)
    L = N & nh(plain2)
    NP = N & nh(P)
    N_END = N & nh(plain_end)

    PP = P & nh(P)
    PN = P & nh(NP)
    PM = P & nh(mid)
    RU = P & nh(plain2)

    odd_is_local_even = pre == (phase == 0)
    color_odd = e if odd_is_local_even else ~e
    color_even = ~e if odd_is_local_even else e

    q8 = x & pair(U, NP) & color_even
    q19 = x & pair(J, L) & color_odd
    q25 = x & pair(L, NP) & color_odd
    q38 = x & pair(NP, L) & color_even
    q44 = x & two(L, up) & color_even
    q55 = x & pair(L, D) & color_odd
    q58 = x & pair(D, L) & color_even
    q87 = x & pair(U, J) & color_odd
    q98 = x & pair(U, N_END) & color_even

    def triple_D(a):
        return nh(D & nh(D & nq(a)))

    q55 &= triple_D(q58)
    q58 &= triple_D(q55)

    # 2-P bridges for q38 (PP33-P34-P35-PN36-NP37-Q38) and q87 (RU83-P84-P85-U86-Q87)
    p34 = prep & nh(PP)
    p35 = prep & nf(p34)
    pn36 = PN & nf(p35)
    np37 = NP & nh(pn36)
    q38 &= nq(np37)

    p84 = prep & nh(RU)
    p85 = prep & nf(p84)
    u86 = U & nf(p85)
    q87 &= nq(u86)

    # 5-step plain chains: q19 <-> q25 (H20..H24) and q38 <-> q44 (H39..H43)
    plain_along = pl & two(pl, up)

    def chain5(qa):
        la = L & nq(qa)
        pa = plain2 & nh(la)
        pb = plain_along & nh(pa)
        pc_m = plain2 & nh(pb)
        lb = L & nh(pc_m)
        return nq(lb)

    q19 &= chain5(q25)
    q25 &= chain5(q19)
    q38 &= chain5(q44)
    q44 &= chain5(q38)

    q_odd_union = q19 | q25 | q55 | q87
    q_even_union = q8 | q38 | q44 | q58 | q98
    q_L_union = q19 | q25 | q38 | q44 | q55 | q58
    q = q_odd_union | q_even_union

    # Back-propagate supported Q domains into N, U, and P roles (using nq/nh so seam crossings are preserved)
    D &= nq(q55 | q58)
    D &= nh(D)
    J &= nq(q19 | q87)
    NP &= nq(q8 | q25 | q38)
    L &= nq(q_L_union)
    N_END &= nq(q98)
    U &= nq(q8 | q87 | q98)
    PN = P & nh(NP)

    possible_N = D | J | L | NP | N_END
    q &= ~(~yh & neigh(h & ~(possible_N | U)))
    q_odd_union &= q
    q_even_union &= q
    q_L_union &= q
    q44 &= q

    denied = xl & ~q
    conflict = h & two(q & xl & ~yh)
    cf, cg = paircount(conflict, e)
    ce, co = paircount(denied, e)
    xe = ce + ((cg + 1) >> 1)
    xo = co + ((cf + 1) >> 1)

    # Tier-2 refined independent set V_refined <= 1 + se + so
    v_ref = h & ~(hi | neigh(hi, i0) | U | J | D | NP | PN)
    z_ref = v_ref & ~nh(v_ref)
    ve = n_cnt((v_ref & e) | z_ref)
    vo = n_cnt((v_ref & ~e) | z_ref)

    possible_h = all_plain | U | possible_N | PP | PN | PM | RU
    bad = h & ~possible_h
    valid = np.bitwise_or.reduce(bad | (req & ~q), axis=0) == 0
    valid &= (qe >= xe) & (qo >= xo) & (de >= 0) & (do >= 0) & (ve <= 1 + se + so) & (vo <= 1 + se + so)

    qo_cnt = n_cnt(q_odd_union)
    qe_cnt = n_cnt(q_even_union)
    ql_cnt = n_cnt(q_L_union)
    q44_cnt = n_cnt(q44)

    # 27-bit presence mask of all 9 Qs and 18 parity-split H roles (in true global phase)
    pres_masks = (
        q8, q19, q25, q38, q44, q55, q58, q87, q98,
        U & color_odd, U & color_even,
        D & color_odd, D & color_even,
        J & color_even,
        L & color_odd, L & color_even,
        NP & color_odd, NP & color_even,
        PN & color_odd, PN & color_even,
        PM & color_even,
        RU & color_odd,
        mid & color_odd,
        PP & color_odd, PP & color_even,
        N_END & color_odd,
        plain_end & color_even,
    )
    pres = np.zeros(len(idx), dtype=np.uint32)
    for bit_i, pm in enumerate(pres_masks):
        pres |= np.any(pm, axis=0).astype(np.uint32) << np.uint32(bit_i)
    p_bytes = pres.view(np.uint8).reshape(-1, 4).T.view(np.int8)

    result = np.zeros((14, len(ok)), np.int8)
    result[:10, idx] = np.stack((xe, xo, be, bo, ve, vo, qo_cnt, qe_cnt, ql_cnt, q44_cnt))
    result[10:14, idx] = p_bytes
    ok[idx] = valid
    return ok, result


def pack10(ch):
    v = ch[-1].astype(np.uint64)
    for k in range(len(ch) - 2, -1, -1):
        v <<= 6
        v |= ch[k].astype(np.uint64)
    return v


def setup_side(group, lower):
    off, count, ids, c = group[:4]
    v = c[:10].copy(order="C")
    v[6] = 4 - np.minimum(v[6], 4)
    v[7] = 5 - np.minimum(v[7], 5)
    v[8] = 6 - np.minimum(v[8], 6)
    v[9] = 1 - np.minimum(v[9], 1)
    # Charges are already <= budget <= 28 in score(); cap at 28 so 32 + budget - left - right >= 4 (zero borrow).
    np.minimum(v, 28, out=v)
    if lower:
        v = v[[1, 0, 3, 2, 5, 4, 6, 7, 8, 9]]
    assert v.min() >= 0 and v.max() <= 28
    return pack10(v)


def _unpack_pres(c_rows):
    """Extract uint32 27-bit presence mask from charges rows 10..14 (shape (4, N) or (N, 4))."""
    arr = c_rows[10:14].T if c_rows.shape[0] == 14 else c_rows[:, 10:14]
    return np.ascontiguousarray(arr).view(np.uint8).view(np.uint32).ravel()


def raw_pairs(top, bot, slack, stats, mirror=None):
    a, b = top[:2]
    g, h = bot[:2]
    xe, xo, se, so = slack
    assert (slack >= 0).all()
    base = np.stack(
        (
            xe,
            xo,
            se,
            so,
            1 + se + so,
            1 + se + so,
            np.full_like(xe, 4),
            np.full_like(xe, 5),
            np.full_like(xe, 6),
            np.ones_like(xe),
        )
    )
    assert (32 + base < 64).all()
    budgets = pack10(32 + base)
    mask = np.uint64(sum(32 << (6 * i) for i in range(10)))
    packed = top[3].ndim == 1
    if not packed:
        A = setup_side(top, False)
        B = setup_side(bot, True)
    else:
        A = top[3]
        B = bot[3]
    if mirror is not None:
        budgets |= np.uint64(13 << 60)
        mask |= np.uint64(8 << 60)
        if not packed:
            A |= mirror[0][top[2]].astype(np.uint64) << 60
            B |= mirror[1][bot[2]].astype(np.uint64) << 60
    assert not packed or mirror is not None
    k = np.floor(np.log(b) * 4).astype(np.int64)
    order = np.argsort((k << 32) - h)
    bins = np.bincount(k)
    ends = bins.cumsum()
    high = np.repeat(ends, bins)
    a, b, g, h, budgets = (x[order] for x in (a, b, g, h, budgets))
    if stats is not None:
        stats[0] += len(b)
        stats[1] += int(b.astype(np.int64) @ h)
    mw = 210000
    room = np.arange(int(max(b.max(), h.max())), dtype=np.int32)[None, :]
    A = np.append(A, np.uint64(16))
    B = np.append(B, np.uint64(16))
    lo = 0
    while lo < len(b):
        hi = int(high[lo])
        hi = min(hi, lo + max(1, mw // (int(b[lo:hi].max()) * int(h[lo]))))

        def rect(start, length, v):
            n = length[lo:hi]
            off = room[:, : n.max()]
            ok = off < n[:, None]
            ids = start[lo:hi, None] + off
            return np.take(v, np.where(ok, ids, len(v) - 1))

        left = rect(a, b, A)
        right = rect(g, h, B)
        step = max(1, mw // ((hi - lo) * right.shape[1]))
        for j in range(0, left.shape[1], step):
            y = (budgets[lo:hi, None] - left[:, j : j + step])[:, :, None] - right[:, None, :]
            y &= mask
            v = np.flatnonzero(y == mask).astype(np.int32)
            if not len(v):
                continue
            q = v // y.shape[2]
            r = v - q * y.shape[2]
            z = q // y.shape[1]
            t = q - z * y.shape[1]
            z += lo
            assert np.all((t + j < np.take(b, z)) & (r < np.take(h, z)))
            i = np.take(a, z) + t + j
            l = np.take(g, z) + r
            if len(top) >= 5 and len(bot) >= 5:
                keep_p = (top[4][i] | bot[4][l]) == np.uint32(0x07FFFFFF)
                if not keep_p.any():
                    continue
                i = i[keep_p]
                l = l[keep_p]
            if stats is not None:
                stats[2] += len(i)
            yield np.take(top[2], i), np.take(bot[2], l)
        lo = hi


def _emit(v, meta, keep):
    count, offset, o, n = v
    row, off = expand(n)
    ix = o[row] + off
    ch = np.take(meta[3], ix) if meta[3].ndim == 1 else meta[3][ix].T
    if len(meta) >= 5:
        return offset[keep], count[keep], np.take(meta[2], ix), ch, np.take(meta[4], ix)
    return offset[keep], count[keep], np.take(meta[2], ix), ch


def families(upper, lower, score_fn, phase, log=None, mirror=None, p_limit=P_MAX):
    L = prepare(upper, True, phase)
    R = prepare(lower, False, phase)
    saved = []
    G, H, work = census(L, R, int(upper[0, 0]), phase, saved, p_limit=p_limit)
    if log is not None:
        log(*work)
    if not work[0]:
        return
    gt = _groups(L, G, upper, score_fn, True, phase)
    if gt is None:
        return
    gb = _groups(R, H, lower, score_fn, False, phase)
    if gb is None:
        return
    del L, R, G, H
    if mirror is not None:

        def pack(gr, side):
            pres = _unpack_pres(gr[3])
            v = setup_side((*gr[:3], gr[3][:, :10].T), side)
            v |= mirror[side][gr[2]].astype(np.uint64) << 60
            return (*gr[:3], v, pres)

        gt = pack(gt, 0)
        gb = pack(gb, 1)
    else:
        gt = (*gt[:3], gt[3][:, :10], _unpack_pres(gt[3]))
        gb = (*gb[:3], gb[3][:, :10], _unpack_pres(gb[3]))
    for top, bot, sl in saved:
        a = _members(top, gt)
        b = _members(bot, gb)
        keep = (a[0] > 0) & (b[0] > 0)
        if not keep.any():
            continue
        slack = (
            sl[keep].view(np.uint8).reshape(-1, 4).T.view(np.int8)
            if np.little_endian
            else np.stack([(sl[keep] >> k) & 255 for k in (0, 8, 16, 24)]).astype(np.int8)
        )
        yield _emit(a, gt, keep), _emit(b, gb, keep), slack


def testpairs(upper, lower, score_fn, families_fn, phase, stats, mirror, p_limit=P_MAX):
    def mark(*w):
        if stats is not None:
            stats[3] += w[2]
            stats[5:] += w

    for p, s, slack in families_fn(upper, lower, score_fn, phase, mark, mirror, p_limit=p_limit):
        yield from raw_pairs(p, s, slack, stats, mirror)


bw = np.array([k.bit_length() for k in range(1024)], np.uint16)
rev10 = np.array([int(f"{k:010b}"[::-1], 2) for k in range(1024)], np.uint16)


def moments(a, lower):
    j = np.arange(10, dtype=np.int32)
    y = j if lower else -1 - j
    bits = (np.arange(1024, dtype=np.int32)[:, None] >> j) & 1
    x1 = bits @ j
    x2 = bits @ (j * j)
    x = np.zeros(len(a), np.int32)
    z = np.zeros(len(a), np.int32)
    q = np.zeros(len(a), np.int32)
    for i, t in zip(y, a[:, 7:].T):
        n = np.bitwise_count(t).astype(np.int32)
        x += x1[t]
        z += i * n
        q += i * i * n - x2[t]
    return x, z, N_H * q


def diagonal(ok, state, ii, jj, mu, mv):
    t = np.flatnonzero(ok & (state == 2))
    if len(t):
        a = ii[t]
        b = jj[t]
        x, z, q = (u[a] + v[b] for u, v in zip(mu, mv))
        ok[t] = q + x * x <= z * z
    return ok


def _orientation_tables():
    r = np.arange(1024)
    minimum = np.sum(r > (rev10[None, :] >> np.arange(10)[::-1, None]), axis=0, dtype=np.int32) + 1
    tie = (minimum <= 10) & (r == (rev10 >> np.maximum(10 - minimum, 0)))
    la = np.arange(1100, dtype=np.uint16)[:, None]
    lb = np.arange(2200, dtype=np.uint16)[None, :]
    width = np.maximum((la // 11) % 10, (lb // 22) % 10)
    height = la // 110 + lb // 220 + 1
    ok = (height >= width) & (height + width <= P_MAX - 2) & (lb % 22 // 2 <= width)
    ok &= (lb % 2 == 0) | (lb % 22 // 2 != width) | (la % 11 <= width)
    return minimum - 1, 2 * (minimum - 1) + tie, np.where(ok, 1 + (height == width), 0).astype(np.uint8).ravel()


_threshold1, _threshold2, _accept = _orientation_tables()


def board_data(a, lower):
    x = a[:, 7:]
    col = np.bitwise_or.reduce(x, axis=1)
    l = np.zeros(len(x), np.uint16)
    for k, r in enumerate(x.T):
        l[r != 0] = k + 1
    assert np.all(l > 0)
    end = x[np.arange(len(x)), l - 1]
    width = bw[col]
    ix = (l.astype(np.int32) - 1) * 10 + width - 1
    ix = ix * 22 + _threshold2[end] if lower else (ix * 11 + _threshold1[end]) * 2200
    compact = x.copy()
    return compact, width, l, end, moments(a, lower), int(a[0, 0]), a[:, 2], ix


def assemble(u, v, ii, jj):
    x, w, h, top, mu, A, cu, aidx = u
    y, r, k, bot, mv, _, cv, bidx = v
    state = np.take(_accept, np.take(aidx, ii) + np.take(bidx, jj))
    ok = state > 0
    if 28 <= A <= 32:
        row = x[ii, 0]
        cand = np.flatnonzero(ok & (np.bitwise_count(row) == 2 * A - N_H))
        if len(cand):
            a = ii[cand]
            b = jj[cand]
            t = row[cand]
            d = 2 * cu[a] - np.bitwise_count(t) - np.bitwise_count(t & ~(t << 1))
            tie = cand[d == cu[a] + cv[b] - np.bitwise_count(t & y[b, 0])]
            if len(tie):
                a = ii[tie]
                b = jj[tie]
                ok[tie] = 2 * (mu[1][a] + mv[1][b]) <= N_H * (k[b].astype(np.int32) - h[a] - 1)
    ok = diagonal(ok, state, ii, jj, mu, mv)
    sel = np.flatnonzero(ok)
    a = ii[sel]
    b = jj[sel]
    if len(a) == 0:
        return None
    assert (h[a] + k[b] <= 17).all()
    z = np.empty((len(a), 26), np.uint16)
    z[:, 20:] = 0
    z[:, 9::-1] = x.take(a, axis=0)
    z[:, 10:20] = y.take(b, axis=0)
    win = np.lib.stride_tricks.sliding_window_view(z, 17, axis=1)
    off = 10 - h[a]
    return win[np.arange(len(a)), off].T.copy()


def boards(upper, lower, score_fn, families_fn, phase, stats):
    u = board_data(upper, False)
    v = board_data(lower, True)
    w = v[1]
    t = v[3]
    r = rev10[t]
    assert np.all(t <= r)
    need = np.zeros_like(t)
    for m in range(5, 10):
        need += t > (r >> (10 - m))
    mirror = np.minimum(5, 10 - u[1]), np.where(t <= (r >> (10 - w)), 0, need)
    A = []
    B = []
    size = 0

    def finish():
        return assemble(u, v, np.concatenate(A), np.concatenate(B))

    for i, j in testpairs(upper, lower, score_fn, families_fn, phase, stats, mirror):
        A.append(i)
        B.append(j)
        size += len(i)
        if stats is not None:
            stats[4] += len(i)
        if size >= 24576:
            t_out = finish()
            size = 0
            A = []
            B = []
            if t_out is not None:
                yield t_out
    if size > 0:
        t_out = finish()
        if t_out is not None:
            yield t_out


def narrow_boards(a=None, e=None):
    """Yield (17, B) uint16 board batches for width <= 10."""
    stats = np.zeros(12, np.int64)
    for n, k, phase, u, v in buckets(a=a, e=e):
        yield from boards(u, v, score, families, phase, stats)
        print("cut", n, k, phase, *stats[:5], "cpu", round(time.process_time(), 3), flush=True)
        del u, v
    print("perimeter totals", *stats, flush=True)

# --- mod_filters_place ---
"""Full-layout filters (preliminary, late) and exact self-avoiding threader (place) for S100a."""

import os


import numpy as np


# ---------------------------------------------------------------------------
# Bitboard helpers for NumPy (uint16 / uint32)
# ---------------------------------------------------------------------------


def _deg_masks_torus(g):
    """Return (deg1, deg2, deg3, deg4, two_or_more, near_any) on a cyclic torus array g."""
    u = np.roll(g, 1, axis=0)
    d = np.roll(g, -1, axis=0)
    l = g << 1
    r = g >> 1
    s1 = u ^ d
    c1 = u & d
    s2 = l ^ r
    c2 = l & r
    b0 = s1 ^ s2
    c3 = s1 & s2
    c12 = c1 ^ c2
    b2 = (c1 & c2) | (c12 & c3)
    b1 = c12 ^ c3
    deg1 = (~b2) & (~b1) & b0
    deg2 = (~b2) & b1 & (~b0)
    deg3 = (~b2) & b1 & b0
    deg4 = b2
    two = b2 | b1
    near = two | b0
    return deg1, deg2, deg3, deg4, two, near


def _near_torus(g):
    return np.roll(g, 1, axis=0) | np.roll(g, -1, axis=0) | (g << 1) | (g >> 1)


def _two_torus(g):
    u = np.roll(g, 1, axis=0)
    d = np.roll(g, -1, axis=0)
    l = g << 1
    r = g >> 1
    return (u & d) | ((u | d) & (l | r)) | (l & r)


def _pair_torus(a, b):
    return _near_torus(a) & _near_torus(b) & _two_torus(a | b)


def _popcount_sum(arr):
    """Sum of popcounts along axis 0, returning 1D int32 array of length B."""
    return np.bitwise_count(arr).sum(axis=0, dtype=np.int32)


def _checker_mask(n_rows, dtype):
    """Return (n_rows, 1) checkerboard mask where (r + c) % 2 == 0."""
    pat0 = 0x5555 if dtype == np.uint16 else 0x55555555
    pat1 = 0xAAAA if dtype == np.uint16 else 0xAAAAAAAA
    m = np.empty((n_rows, 1), dtype=dtype)
    m[0::2, 0] = pat0
    m[1::2, 0] = pat1
    return m


# ---------------------------------------------------------------------------
# 1. preliminary(rows)
# ---------------------------------------------------------------------------


def preliminary(rows):
    """Fast vectorized preliminary filter on (17, B) or (11, B) uint16 H-boards.

    Returns a Python list of surviving board indices in 0..B-1.
    """
    rows = np.asarray(rows, dtype=np.uint16)
    if rows.ndim != 2 or rows.shape[1] == 0:
        return []
    R, B = rows.shape

    # Embed into (R + 2, B) uint32 shifted left by 1 col for 1-cell zero border all around.
    H = np.zeros((R + 2, B), dtype=np.uint32)
    H[1:-1] = rows.astype(np.uint32) << 1

    # 1. Total H count == 55 and unique phase lock from count(H & E) in {27, 28}.
    n_H = _popcount_sum(H)
    E = _checker_mask(R + 2, np.uint32)
    n_HE = _popcount_sum(H & E)
    keep = (n_H == 55) & ((n_HE == 28) | (n_HE == 27))
    idx_all = np.flatnonzero(keep)
    if idx_all.size == 0:
        return []

    H = H[:, idx_all]
    n_HE = n_HE[idx_all]
    B = H.shape[1]

    odd_mask = np.where((n_HE == 28)[None, :], E, ~E).astype(np.uint32)
    even_mask = ~odd_mask

    # Neighbor degrees of H in H (zero-padded outside R+2 x 32).
    u = np.zeros_like(H)
    u[1:] = H[:-1]
    d = np.zeros_like(H)
    d[:-1] = H[1:]
    l = H << 1
    r = H >> 1
    s1 = u ^ d
    c1 = u & d
    s2 = l ^ r
    c2 = l & r
    b0 = s1 ^ s2
    c3 = s1 & s2
    c12 = c1 ^ c2
    b2 = (c1 & c2) | (c12 & c3)
    b1 = c12 ^ c3

    two_H = b2 | b1
    near_H = two_H | b0
    I = H & b2  # deg_H == 4
    B_set = H & (~b2)  # boundary H (deg_H <= 3)
    H3 = H & (~b2) & b1 & b0  # deg_H == 3

    # X = (~H) & two(H)
    free = ~H
    X = free & two_H

    # 2. Per-color X >= (4, 5)
    x_odd = _popcount_sum(X & odd_mask)
    x_even = _popcount_sum(X & even_mask)
    k1 = np.flatnonzero((x_odd >= 4) & (x_even >= 5))
    if k1.size == 0:
        return []
    idx_all = idx_all[k1]
    H = H[:, k1]
    odd_mask = odd_mask[:, k1]
    even_mask = even_mask[:, k1]
    b2 = b2[:, k1]
    b1 = b1[:, k1]
    b0 = b0[:, k1]
    two_H = two_H[:, k1]
    near_H = near_H[:, k1]
    I = I[:, k1]
    B_set = B_set[:, k1]
    H3 = H3[:, k1]
    free = free[:, k1]
    X = X[:, k1]
    x_odd = x_odd[k1]
    x_even = x_even[k1]
    ok = np.ones(k1.size, dtype=bool)

    # 3. Degree-2 X conflict bound against (X_odd - 4, X_even - 5)
    # X2 = free cells with deg_H == 2
    X2 = free & (~b2) & b1 & (~b0)
    for x2_color_mask, opp_H_mask, x_cnt, q_quota in (
        (X2 & odd_mask, H & even_mask, x_odd, 4),
        (X2 & even_mask, H & odd_mask, x_even, 5),
    ):
        # Count neighbors of each opp_H cell in x2_color_mask
        au = np.zeros_like(H)
        au[1:] = x2_color_mask[:-1]
        ad = np.zeros_like(H)
        ad[:-1] = x2_color_mask[1:]
        al = x2_color_mask << 1
        ar = x2_color_mask >> 1
        # Bit-parallel sum of (au, ad, al, ar) on opp_H_mask:
        _s1 = au ^ ad
        _c1 = au & ad
        _s2 = al ^ ar
        _c2 = al & ar
        _b0 = _s1 ^ _s2
        _c3 = _s1 & _s2
        _c12 = _c1 ^ _c2
        _b2 = (_c1 & _c2) | (_c12 & _c3)
        _b1 = _c12 ^ _c3
        # deg == 2 -> weight 1; deg == 3 -> weight 2; deg == 4 -> weight 3
        deg2_h = opp_H_mask & (~_b2) & _b1 & (~_b0)
        deg3_h = opp_H_mask & (~_b2) & _b1 & _b0
        deg4_h = opp_H_mask & _b2
        conflicts = (
            _popcount_sum(deg2_h)
            + 2 * _popcount_sum(deg3_h)
            + 3 * _popcount_sum(deg4_h)
        )
        ok &= ((conflicts + 1) // 2) <= (x_cnt - q_quota)

    if not ok.any():
        return []

    # 4. Degree-3 rigid-group charges and per-color rigid charges <= (13, 14)
    # For each ~H cell v, let N_{H3}(v) be its H3 neighbors.
    # At most 2 cells in N_{H3}(v) can be non-PLAIN, so max(0, |N_{H3}(v)| - 2) must be PLAIN
    # of color opposite to v.
    hu = np.zeros_like(H)
    hu[1:] = H3[:-1]
    hd = np.zeros_like(H)
    hd[:-1] = H3[1:]
    hl = H3 << 1
    hr = H3 >> 1
    hs1 = hu ^ hd
    hc1 = hu & hd
    hs2 = hl ^ hr
    hc2 = hl & hr
    hb0 = hs1 ^ hs2
    hc3 = hs1 & hs2
    hc12 = hc1 ^ hc2
    hb2 = (hc1 & hc2) | (hc12 & hc3)
    hb1 = hc12 ^ hc3
    v_deg3_H3 = free & (~hb2) & hb1 & hb0
    v_deg4_H3 = free & hb2

    rigid_odd = _popcount_sum(v_deg3_H3 & even_mask) + 2 * _popcount_sum(
        v_deg4_H3 & even_mask
    )
    rigid_even = _popcount_sum(v_deg3_H3 & odd_mask) + 2 * _popcount_sum(
        v_deg4_H3 & odd_mask
    )
    i_odd = _popcount_sum(I & odd_mask)
    i_even = _popcount_sum(I & even_mask)
    ok &= (i_odd + rigid_odd <= 13) & (i_even + rigid_even <= 14)
    if not ok.any():
        return []

    # 5. Tier-1 independent set V* = B & ~(near(I | X) | N_P)
    # prep_0 = (~H) & near(~H) (boundary of uint32/R+2 is all free)
    nf = (free << 1) | (free >> 1) | np.uint32(0x80000001)
    nf[1:] |= free[:-1]
    nf[0] = np.uint32(0xFFFFFFFF)
    nf[:-1] |= free[1:]
    nf[-1] = np.uint32(0xFFFFFFFF)
    prep_0 = free & nf

    def _near_sub(S):
        out = (S << 1) | (S >> 1)
        out[1:] |= S[:-1]
        out[:-1] |= S[1:]
        return out

    def _two_sub(S):
        su = np.zeros_like(S)
        su[1:] = S[:-1]
        sd = np.zeros_like(S)
        sd[:-1] = S[1:]
        sl = S << 1
        sr = S >> 1
        return (su & sd) | ((su | sd) & (sl | sr)) | (sl & sr)

    N_0 = H & _near_sub(X)
    N_P = B_set & _near_sub(prep_0) & _near_sub(N_0)
    V_star = B_set & (~(_near_sub(I | X) | N_P))
    iso_V = V_star & (~_near_sub(V_star))
    u0_cnt = _popcount_sum((V_star & E) | iso_V)
    u1_cnt = _popcount_sum((V_star & (~E)) | iso_V)
    i_all = i_odd + i_even
    rigid_all = rigid_odd + rigid_even
    ok &= (i_all + u0_cnt + rigid_all <= 28) & (i_all + u1_cnt + rigid_all <= 28)
    if not ok.any():
        return []

    # 6. Q44: count(X_even & two(N_0)) >= 1, and Q55/Q58: count(X & near(D_0)) >= 2
    ok &= _popcount_sum(X & even_mask & _two_sub(N_0)) >= 1
    D_0 = N_0 & _near_sub(N_0)
    ok &= _popcount_sum(X & _near_sub(D_0)) >= 2
    if not ok.any():
        return []

    # 7. Fast vectorized 14-role & 9-Q non-emptiness screen on surviving indices
    # (pure uint32 bitwise ops, no sweeps)
    s_idx = np.flatnonzero(ok)
    Hs = H[:, s_idx]
    Is = I[:, s_idx]
    Bs = B_set[:, s_idx]
    Xs = X[:, s_idx]
    deg3s = H3[:, s_idx]
    deg4s = Is
    Es = E
    odd_s = odd_mask[:, s_idx]
    even_s = even_mask[:, s_idx]
    de_s = (13 - i_odd[s_idx] - rigid_odd[s_idx])
    do_s = (14 - i_even[s_idx] - rigid_even[s_idx])
    sat_s = (even_s * (de_s <= 0)[None, :]) | (odd_s * (do_s <= 0)[None, :])
    r_s = Bs & deg3s
    r_two_s = _two_sub(r_s)
    qs_s = (~Hs) & r_two_s & sat_s

    # Tier-2 early combined bound in preliminary()
    iso_v = V_star[:, s_idx] & (~_near_sub(V_star[:, s_idx]))
    v_s = V_star[:, s_idx]
    dist_s = r_s & (~(v_s | _near_sub(v_s)))
    d_hu = np.zeros_like(dist_s); d_hu[1:] = dist_s[:-1]
    d_hd = np.zeros_like(dist_s); d_hd[:-1] = dist_s[1:]
    d_hl = dist_s << 1; d_hr = dist_s >> 1
    d_s1 = d_hu ^ d_hd; d_c1 = d_hu & d_hd
    d_s2 = d_hl ^ d_hr; d_c2 = d_hl & d_hr
    d_b0 = d_s1 ^ d_s2; d_c3 = d_s1 & d_s2
    d_c12 = d_c1 ^ d_c2
    d_b2 = (d_c1 & d_c2) | (d_c12 & d_c3)
    d_b1 = d_c12 ^ d_c3
    far2_s = (~Hs) & ((d_c1 | d_c2) | (d_s1 & d_s2))
    far3_s = (~Hs) & (~d_b2) & d_b1 & d_b0
    far4_s = (~Hs) & d_b2
    se_s = 13 - i_odd[s_idx]
    so_s = 14 - i_even[s_idx]
    u0_e_s = _popcount_sum((v_s & Es) | iso_v)
    u1_e_s = _popcount_sum((v_s & (~Es)) | iso_v)
    slack_s = (1 + se_s + so_s) - np.maximum(u0_e_s, u1_e_s) - _popcount_sum(far3_s) - _popcount_sum(far4_s)
    bt_s = slack_s == 0

    cf_s = Hs & _two_sub(Xs & (~deg3s))
    tight_cf_s = (
        (odd_s * (_popcount_sum(cf_s & even_s) > 2 * (x_odd[s_idx] - 5))[None, :])
        | (even_s * (_popcount_sum(cf_s & odd_s) > 2 * (x_even[s_idx] - 6))[None, :])
    )
    req_s = (
        (Xs & ((odd_s * (x_odd[s_idx] == 4)[None, :]) | (even_s * (x_even[s_idx] == 5)[None, :])))
        | qs_s
        | (far2_s * bt_s[None, :])
        | (Xs & tight_cf_s & (~(_near_sub(cf_s) & (~deg3s))))
    )
    must_s = Hs & _near_sub(req_s & (~deg3s))
    free_s = (~(Hs | req_s))
    nf_s = (free_s << 1) | (free_s >> 1) | np.uint32(0x80000001)
    nf_s[1:] |= free_s[:-1]
    nf_s[0] = np.uint32(0xFFFFFFFF)
    nf_s[:-1] |= free_s[1:]
    nf_s[-1] = np.uint32(0xFFFFFFFF)
    prep_s = free_s & nf_s
    lo_s = prep_s & (~((sat_s & _near_sub(qs_s)) | (_near_sub(dist_s) * bt_s[None, :])))
    Qs = Xs & (~qs_s)
    Us = Hs & (~deg3s) & (~deg4s) & _near_sub(Qs) & _near_sub(lo_s) & _two_sub(Qs | lo_s)
    Ns = Bs & ((deg3s & _near_sub(Xs)) | _near_sub(Qs))
    Ps = Bs & (~must_s) & _near_sub(prep_s) & (deg3s | _near_sub(lo_s))
    plain_s = (
        Is
        | (Hs & ((odd_s * (de_s > 0)[None, :]) | (even_s * (do_s > 0)[None, :])))
        | (r_s & _near_sub(v_deg3_H3[:, s_idx] | v_deg4_H3[:, s_idx]))
    ) & (~must_s)
    plain_s &= (
        Is
        | v_s
        | _near_sub(v_s)
        | (dist_s & _near_sub(far3_s))
        | (Hs * (slack_s > 0)[None, :])
    )
    pd_s = plain_s & _near_sub(plain_s)
    Ds = Ns & _near_sub(Ns)
    MIDs = plain_s & _near_sub(Ns) & _near_sub(Ps) & _two_sub(Ns | Ps)
    Js = Ns & _near_sub(MIDs)
    Ls = Ns & _near_sub(pd_s)
    NPs = Ns & _near_sub(Ps)
    PNs = Ps & _near_sub(NPs)
    PMs = Ps & _near_sub(MIDs)
    PPs = Ps & _near_sub(Ps)
    RUs = Ps & _near_sub(pd_s)
    PLAIN_ENDs = plain_s & _near_sub(Ns)
    N_ENDs = Ns & _near_sub(PLAIN_ENDs)
    PLAIN_DE_s = pd_s & _near_sub(Ls | RUs)
    PLAIN_AL_s = plain_s & _two_sub(plain_s)
    double_s = PLAIN_AL_s | PLAIN_DE_s

    for _ in range(2):
        Ds = Ds & _near_sub(Ds)
        MIDs = MIDs & _near_sub(Js) & _near_sub(PMs) & _two_sub(Js | PMs)
        Js = Js & _near_sub(MIDs)
        PMs = PMs & _near_sub(MIDs)
        NPs = NPs & _near_sub(PNs)
        PNs = PNs & _near_sub(NPs)
        PPs = PPs & _near_sub(PPs)
        PLAIN_ENDs = PLAIN_ENDs & _near_sub(N_ENDs)
        N_ENDs = N_ENDs & _near_sub(PLAIN_ENDs)
        PLAIN_DE_s = PLAIN_DE_s & _near_sub(double_s) & _near_sub(Ls | RUs)
        PLAIN_AL_s = PLAIN_AL_s & _two_sub(double_s)
        double_s = PLAIN_AL_s | PLAIN_DE_s
        Ls = Ls & _near_sub(PLAIN_DE_s)
        RUs = RUs & _near_sub(PLAIN_DE_s)

    def _pair_sub(A, B):
        return _near_sub(A) & _near_sub(B) & _two_sub(A | B)

    q8 = Qs & _pair_sub(Us, NPs) & even_s
    q19 = Xs & _pair_sub(Js, Ls) & odd_s
    q25 = Xs & _pair_sub(Ls, NPs) & odd_s
    q38 = Xs & _pair_sub(NPs, Ls) & even_s
    q44 = Xs & _two_sub(Ls) & even_s
    q55 = Xs & _pair_sub(Ls, Ds) & odd_s
    q58 = Xs & _pair_sub(Ds, Ls) & even_s
    q87 = Qs & _pair_sub(Us, Js) & odd_s
    q98 = Qs & _pair_sub(Us, N_ENDs) & even_s

    # triple_D and 2-P bridges
    q55 &= _near_sub(Ds & _near_sub(Ds & _near_sub(q58)))
    q58 &= _near_sub(Ds & _near_sub(Ds & _near_sub(q55)))
    Ds &= _near_sub(q55 | q58)
    Ds &= _near_sub(Ds)
    h86_s = Us & _near_sub(q87) & even_s
    p85_s = lo_s & _near_sub(h86_s)
    p84_s = lo_s & _near_sub(p85_s) & _near_sub(RUs & odd_s)
    h86_s &= _near_sub(lo_s & _near_sub(p84_s))
    q87 &= _near_sub(h86_s)
    h37_s = NPs & _near_sub(q38) & odd_s
    h36_s = PNs & _near_sub(h37_s) & even_s
    p35_s = lo_s & _near_sub(h36_s)
    p34_s = lo_s & _near_sub(p35_s) & _near_sub(PPs & odd_s)
    h36_s &= _near_sub(lo_s & _near_sub(p34_s))
    h37_s &= _near_sub(h36_s)
    q38 &= _near_sub(h37_s)

    qq_s = q8 | q19 | q25 | q38 | q44 | q55 | q58 | q87 | q98
    cf_qq_s = Hs & _two_sub(qq_s & (~deg3s))
    q_odd_s = q19 | q25 | q55 | q87
    q_even_s = q8 | q38 | q44 | q58 | q98

    # Refined V_ref in preliminary
    v_ref_s = Bs & (~(_near_sub(Is) | Us | Js | Ds | NPs | PNs))
    iso_ref_s = v_ref_s & (~_near_sub(v_ref_s))

    ok_sub = (
        (slack_s >= 0)
        & (~np.any(req_s & (~qq_s), axis=0))
        & (_popcount_sum(cf_qq_s & even_s) <= 2 * (_popcount_sum(qq_s & odd_s) - 4))
        & (_popcount_sum(cf_qq_s & odd_s) <= 2 * (_popcount_sum(qq_s & even_s) - 5))
        & (_popcount_sum(q_odd_s) >= 4)
        & (_popcount_sum(q_even_s) >= 5)
        & (i_all[s_idx] + _popcount_sum((v_ref_s & Es) | iso_ref_s) <= 28)
        & (i_all[s_idx] + _popcount_sum((v_ref_s & (~Es)) | iso_ref_s) <= 28)
        & (_popcount_sum(Us & odd_s) >= 2)
        & np.any(Us & even_s, axis=0)
        & (_popcount_sum(Ls & odd_s) >= 4)
        & (_popcount_sum(Ls & even_s) >= 3)
        & (_popcount_sum(NPs & odd_s) >= 2)
        & np.any(NPs & even_s, axis=0)
        & (_popcount_sum(PNs & even_s) >= 2)
        & np.any(PNs & odd_s, axis=0)
        & (_popcount_sum(PMs & even_s) >= 2)
        & (_popcount_sum(RUs & odd_s) >= 3)
        & (_popcount_sum(MIDs & odd_s) >= 2)
        & (_popcount_sum(Js & even_s) >= 2)
        & np.any(PPs & odd_s, axis=0)
        & np.any(PPs & even_s, axis=0)
        & np.any(Ds & odd_s, axis=0)
        & np.any(Ds & even_s, axis=0)
        & np.any(N_ENDs & odd_s, axis=0)
        & np.any(PLAIN_ENDs & even_s, axis=0)
        & np.any(q8, axis=0)
        & np.any(q19, axis=0)
        & np.any(q25, axis=0)
        & np.any(q38, axis=0)
        & np.any(q44, axis=0)
        & np.any(q55, axis=0)
        & np.any(q58, axis=0)
        & np.any(q87, axis=0)
        & np.any(q98, axis=0)
    )
    return idx_all[s_idx[ok_sub]].tolist()


# ---------------------------------------------------------------------------
# 2. late(rows)
# ---------------------------------------------------------------------------

# Contiguous stretches and gap transitions in 1-based sequence indices
_STRETCHES = (
    (7, 10),
    (16, 27),
    (32, 65),
    (77, 90),
    (97, 100),
)
_FWD_CHAIN = (7, 8, 9, 10, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27,
              32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47,
              48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63,
              64, 65, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90,
              97, 98, 99, 100)
_CONTIG_NEXT = set(i for a, b in _STRETCHES for i in range(a, b))

# Role lookup for 1-based indices in ORDER_68
_ROLE_OF = {}
for _rname in (
    "PLAIN_ALONG", "PLAIN_DOUBLE_END", "MID_ROLE", "PLAIN_END",
    "U_ROLE", "D_ROLE", "J_ROLE", "L_ROLE", "NP_ROLE", "N_END_ROLE",
    "PP_ROLE", "PN_ROLE", "PM_ROLE", "RU_ROLE", "P_SHORT",
):
    for _idx in globals()[_rname]:
        _ROLE_OF[_idx] = _rname
for _idx in Q_INDICES:
    _ROLE_OF[_idx] = f"Q{_idx}"

_EXCLUDED_FROM_V_REF = tuple(U_ROLE + J_ROLE + D_ROLE + NP_ROLE + PN_ROLE)


def _sweep_stretch(dom, indices, reverse=False):
    """4-direction no-reversal propagation along a contiguous stretch of indices."""
    seq = indices[::-1] if reverse else indices
    d0 = dom[seq[0]]
    u = d0.copy()
    d = d0.copy()
    l = d0.copy()
    r = d0.copy()
    for idx in seq[1:]:
        m = dom[idx]
        nu = np.roll(u | l | r, -1, axis=0) & m
        nd = np.roll(d | l | r, 1, axis=0) & m
        nl = ((u | d | l) >> 1) & m
        nr = ((u | d | r) << 1) & m
        dom[idx] = nu | nd | nl | nr
        u, d, l, r = nu, nd, nl, nr


def _sweep_full(dom, reverse=False):
    """Full bidirectional sweep 7 <-> 100, forgetting direction over the 4 P gaps."""
    stretches = _STRETCHES[::-1] if reverse else _STRETCHES
    for a, b in stretches:
        _sweep_stretch(dom, tuple(range(a, b + 1)), reverse=reverse)


def _build_roles_torus(H, odd_mask, even_mask, e_checker):
    """Build 14 H role masks and 9 Q masks on cyclic (h+3)-row torus H."""
    _, _, deg3, deg4, two_H, near_H = _deg_masks_torus(H)
    I = H & deg4
    B = H & (~deg4)
    X = (~H) & two_H
    R = B & deg3

    # Exact plain quotas and rigid-group charges on odd/even sequence colors
    se = 13 - _popcount_sum(I & odd_mask)
    so = 14 - _popcount_sum(I & even_mask)
    _, _, r_deg3, r_deg4, r_two, _ = _deg_masks_torus(R)
    triple = (~H) & r_deg3
    quad = (~H) & r_deg4
    # A group center of color odd_mask charges plain H of color even_mask (and vice versa)
    de = se - _popcount_sum(triple & even_mask) - _popcount_sum(quad & even_mask)
    do = so - _popcount_sum(triple & odd_mask) - _popcount_sum(quad & odd_mask)

    xe_c = _popcount_sum(X & odd_mask)
    xo_c = _popcount_sum(X & even_mask)
    sat = (even_mask * (de <= 0)[None, :]) | (odd_mask * (do <= 0)[None, :])
    qs = (~H) & r_two & sat

    # Tier-2 early combined bound: if slack == 0, every remote rigid group is saturated too
    N_0_early = H & _near_torus(X)
    prep_0_early = (~H) & _near_torus(~H)
    N_P_early = B & _near_torus(prep_0_early) & _near_torus(N_0_early)
    v_early = B & (~(_near_torus(I | X) | N_P_early))
    iso_early = v_early & (~_near_torus(v_early))
    distant = R & (~(v_early | _near_torus(v_early)))
    _, _, far3, far4, far2, _ = _deg_masks_torus(distant)
    far3 = far3 & (~H)
    far4 = far4 & (~H)
    far2 = far2 & (~H)
    u0_e = _popcount_sum((v_early & e_checker) | iso_early)
    u1_e = _popcount_sum((v_early & (~e_checker)) | iso_early)
    slack_val = (1 + se + so) - np.maximum(u0_e, u1_e) - _popcount_sum(far3) - _popcount_sum(far4)
    bound_tight = slack_val == 0

    # Required Q from exact X count, saturated rigid groups, or degree-2 conflict saturation
    req = X & ((odd_mask * (xe_c == 4)[None, :]) | (even_mask * (xo_c == 5)[None, :]))
    cf = H & _two_torus(X & (~deg3))
    tight_cf = (
        (odd_mask * (_popcount_sum(cf & even_mask) > 2 * (xe_c - 5))[None, :])
        | (even_mask * (_popcount_sum(cf & odd_mask) > 2 * (xo_c - 6))[None, :])
    )
    req = req | qs | (far2 * bound_tight[None, :]) | (X & tight_cf & (~(_near_torus(cf) & (~deg3))))
    must = H & _near_torus(req & (~deg3))

    free = ~(H | req)
    prep = free & _near_torus(free)
    lo = prep & (~((sat & _near_torus(qs)) | (_near_torus(distant) * bound_tight[None, :])))
    Q = X & (~qs)

    U = H & (~deg3) & (~deg4) & _near_torus(Q) & _near_torus(lo) & _two_torus(Q | lo)
    N = B & ((deg3 & _near_torus(X)) | _near_torus(Q))
    P = B & (~must) & _near_torus(prep) & (deg3 | _near_torus(lo))

    # Exact plain mask: I, plus B of colors with remaining plain quota > 0, plus R in triple/quad groups, minus must
    plain = (
        I
        | (H & ((odd_mask * (de > 0)[None, :]) | (even_mask * (do > 0)[None, :])))
        | (R & _near_torus(triple))
    ) & (~must)
    plain &= (
        I
        | v_early
        | _near_torus(v_early)
        | (distant & _near_torus(far3))
        | (H * (slack_val > 0)[None, :])
    )
    plain_double = plain & _near_torus(plain)

    D = N & _near_torus(N)
    MID = plain & _pair_torus(N, P)
    J = N & _near_torus(MID)
    L = N & _near_torus(plain_double)
    NP = N & _near_torus(P)
    PN = P & _near_torus(NP)
    PM = P & _near_torus(MID)
    RU = P & _near_torus(plain_double)
    PP = P & _near_torus(P)
    PLAIN_END = plain & _near_torus(N)
    N_END = N & _near_torus(PLAIN_END)

    PLAIN_DOUBLE_END = plain_double & _near_torus(L | RU)
    PLAIN_ALONG = plain & _two_torus(plain)
    double = PLAIN_ALONG | PLAIN_DOUBLE_END

    for _ in range(3):
        D = D & _near_torus(D)
        MID = MID & _pair_torus(J, PM)
        J = J & _near_torus(MID)
        PM = PM & _near_torus(MID)
        NP = NP & _near_torus(PN)
        PN = PN & _near_torus(NP)
        PP = PP & _near_torus(PP)
        PLAIN_END = PLAIN_END & _near_torus(N_END)
        N_END = N_END & _near_torus(PLAIN_END)
        PLAIN_DOUBLE_END = PLAIN_DOUBLE_END & _near_torus(double) & _near_torus(L | RU)
        PLAIN_ALONG = PLAIN_ALONG & _two_torus(double)
        double = PLAIN_ALONG | PLAIN_DOUBLE_END
        L = L & _near_torus(PLAIN_DOUBLE_END)
        RU = RU & _near_torus(PLAIN_DOUBLE_END)

    q_masks = {
        "Q8": Q & _pair_torus(U, NP) & even_mask,
        "Q19": X & _pair_torus(J, L) & odd_mask,
        "Q25": X & _pair_torus(L, NP) & odd_mask,
        "Q38": X & _pair_torus(NP, L) & even_mask,
        "Q44": X & _two_torus(L) & even_mask,
        "Q55": X & _pair_torus(L, D) & odd_mask,
        "Q58": X & _pair_torus(D, L) & even_mask,
        "Q87": Q & _pair_torus(U, J) & odd_mask,
        "Q98": Q & _pair_torus(U, N_END) & even_mask,
    }
    # Propagate Q55 <-> D <-> D <-> Q58 and 2-P bridges H33..H36 and H83..H86
    def _triple_d(m):
        return _near_torus(D & _near_torus(D & _near_torus(m)))

    q_masks["Q55"] &= _triple_d(q_masks["Q58"])
    q_masks["Q58"] &= _triple_d(q_masks["Q55"])
    D &= _near_torus(q_masks["Q55"] | q_masks["Q58"])
    D &= _near_torus(D)

    # 2-P bridge H83 (RU) <-> lo <-> lo <-> H86 (U) <-> Q87
    h86_cand = U & _near_torus(q_masks["Q87"]) & even_mask
    p85_cand = lo & _near_torus(h86_cand)
    p84_cand = lo & _near_torus(p85_cand) & _near_torus(RU & odd_mask)
    h86_cand &= _near_torus(lo & _near_torus(p84_cand))
    q_masks["Q87"] &= _near_torus(h86_cand)

    # 2-P bridge H33 (PP) <-> lo <-> lo <-> H36 (PN) <-> H37 (NP) <-> Q38
    h37_cand = NP & _near_torus(q_masks["Q38"]) & odd_mask
    h36_cand = PN & _near_torus(h37_cand) & even_mask
    p35_cand = lo & _near_torus(h36_cand)
    p34_cand = lo & _near_torus(p35_cand) & _near_torus(PP & odd_mask)
    h36_cand &= _near_torus(lo & _near_torus(p34_cand))
    h37_cand &= _near_torus(h36_cand)
    q_masks["Q38"] &= _near_torus(h37_cand)

    qq_all = q_masks["Q8"] | q_masks["Q19"] | q_masks["Q25"] | q_masks["Q38"] | q_masks["Q44"] | q_masks["Q55"] | q_masks["Q58"] | q_masks["Q87"] | q_masks["Q98"]
    cf_qq = H & _two_torus(qq_all & (~deg3))
    early_ok = (
        (de >= 0) & (do >= 0) & (slack_val >= 0)
        & (xe_c >= 4) & (xo_c >= 5)
        & (~np.any(req & (~qq_all), axis=0))
        & (_popcount_sum(cf_qq & even_mask) <= 2 * (_popcount_sum(qq_all & odd_mask) - 4))
        & (_popcount_sum(cf_qq & odd_mask) <= 2 * (_popcount_sum(qq_all & even_mask) - 5))
    )

    role_masks = {
        "PLAIN_ALONG": PLAIN_ALONG,
        "PLAIN_DOUBLE_END": PLAIN_DOUBLE_END,
        "MID_ROLE": MID,
        "PLAIN_END": PLAIN_END,
        "U_ROLE": U,
        "D_ROLE": D,
        "J_ROLE": J,
        "L_ROLE": L,
        "NP_ROLE": NP,
        "N_END_ROLE": N_END,
        "PP_ROLE": PP,
        "PN_ROLE": PN,
        "PM_ROLE": PM,
        "RU_ROLE": RU,
        "P_SHORT": prep,
        **q_masks,
    }
    return role_masks, I, B, req, must, early_ok


def _late_group(rows_grp, h_box):
    """Run late() on a batch of boards with occupied height <= h_box."""
    B_n = rows_grp.shape[1]
    if B_n == 0:
        return np.zeros(0, dtype=bool)
    H_torus = h_box + 3
    max_val = int(rows_grp.max())
    dtype = np.uint16 if max_val < (1 << 12) else np.uint32

    H = np.zeros((H_torus, B_n), dtype=dtype)
    H[: rows_grp.shape[0]] = rows_grp.astype(dtype) << 2

    E = _checker_mask(H_torus, dtype)
    n_H = _popcount_sum(H)
    n_HE = _popcount_sum(H & E)
    alive = (n_H == 55) & ((n_HE == 28) | (n_HE == 27))
    if not alive.any():
        return alive

    odd_mask = np.where((n_HE == 28)[None, :], E, ~E).astype(dtype)
    even_mask = ~odd_mask

    role_masks, I, B_set, req, must, early_ok = _build_roles_torus(H, odd_mask, even_mask, E)
    alive &= early_ok
    if not alive.any():
        return alive

    dom = {}
    for idx in ORDER_68:
        rm = role_masks[_ROLE_OF[idx]]
        pm = odd_mask if (idx & 1) else even_mask
        dom[idx] = rm & pm

    # 1. No-reversal short probes on the 5 contiguous stretches (fwd + bwd)
    for a, b in _STRETCHES:
        seq = tuple(range(a, b + 1))
        _sweep_stretch(dom, seq, reverse=False)
        _sweep_stretch(dom, seq, reverse=True)

    # Check non-empty
    for idx in ORDER_68:
        alive &= _popcount_sum(dom[idx]) >= 1
    if not alive.any():
        return alive

    # 2. Two rounds of full bidirectional sweeps 7 <-> 100
    for _ in range(2):
        _sweep_full(dom, reverse=False)
        _sweep_full(dom, reverse=True)

    for idx in ORDER_68:
        alive &= _popcount_sum(dom[idx]) >= 1
    if not alive.any():
        return alive

    # 3. 68-index coverage & forced-site / singleton uniqueness passes (_lf_unique)
    for _ in range(2):
        used = np.zeros_like(H)
        twice = np.zeros_like(H)
        for idx in ORDER_68:
            x_d = dom[idx]
            twice |= used & x_d
            used |= x_d
        # Every H cell and every required Q cell must be covered by at least one domain
        alive &= ~np.any((H | req) & (~used), axis=0)
        if not alive.any():
            return alive
        forced_cells = (H | req) & (~twice)
        single = np.zeros_like(H)
        for idx in ORDER_68:
            x_d = dom[idx]
            s_d = x_d & forced_cells
            want = np.any(s_d, axis=0)
            x_d = np.where(want[None, :], s_d, x_d)
            dom[idx] = x_d
            cnt = _popcount_sum(x_d)
            alive &= cnt >= 1
            if not alive.any():
                return alive
            once = (cnt == 1) & alive
            if once.any():
                z_d = np.where(once[None, :], x_d, np.zeros_like(H))
                # Two singleton indices cannot share the same cell
                alive &= ~np.any(single & z_d, axis=0)
                single |= z_d
        if not alive.any():
            return alive
        for idx in ORDER_68:
            cnt = _popcount_sum(dom[idx])
            not_done = (cnt > 1) & alive
            if not_done.any():
                dom[idx][:, not_done] &= ~single[:, not_done]
        for idx in ORDER_68:
            alive &= _popcount_sum(dom[idx]) >= 1
        if not alive.any():
            return alive

    # Re-sweep once after uniqueness pruning
    _sweep_full(dom, reverse=False)
    _sweep_full(dom, reverse=True)
    for idx in ORDER_68:
        alive &= _popcount_sum(dom[idx]) >= 1
    if not alive.any():
        return alive

    # 4. Parity-split Hall subset bundle counts (_lf_bundles)
    _base_groups = (
        Q_ODD, Q_EVEN, Q_INDICES,
        U_ROLE, D_ROLE, J_ROLE, L_ROLE, NP_ROLE,
        PP_ROLE, PN_ROLE, PM_ROLE, RU_ROLE, MID_ROLE,
        PLAIN_ALONG, PLAIN_DOUBLE_END,
        PLAIN_ALONG + PLAIN_DOUBLE_END + MID_ROLE + PLAIN_END,
        P_SHORT,
    )
    bundles = []
    for _g in _base_groups:
        bundles.append((_g, len(_g)))
        _g_odd = tuple(i for i in _g if i & 1)
        _g_even = tuple(i for i in _g if not (i & 1))
        if _g_odd and len(_g_odd) < len(_g):
            bundles.append((_g_odd, len(_g_odd)))
        if _g_even and len(_g_even) < len(_g):
            bundles.append((_g_even, len(_g_even)))
    for grp, req in bundles:
        u_mask = dom[grp[0]].copy()
        for idx in grp[1:]:
            u_mask |= dom[idx]
        alive &= _popcount_sum(u_mask) >= req
        if not alive.any():
            return alive

    # 5. Tier-2 refined independent-set check V_refined = B \ (near(I) | U | J | D | NP | PN)
    excl = np.zeros_like(H)
    for idx in _EXCLUDED_FROM_V_REF:
        excl |= dom[idx]
    V_ref = B_set & (~(_near_torus(I) | excl))
    iso_ref = V_ref & (~_near_torus(V_ref))
    i_cnt = _popcount_sum(I)
    u0 = _popcount_sum((V_ref & E) | iso_ref)
    u1 = _popcount_sum((V_ref & (~E)) | iso_ref)
    alive &= (i_cnt + u0 <= 28) & (i_cnt + u1 <= 28)

    return alive


def late(rows):
    """Late torus propagation and role/Hall/V_refined filter on (17, B) or (11, B) uint16 array.

    Returns a Python list of surviving board indices in 0..B-1.
    """
    rows = np.asarray(rows, dtype=np.uint16)
    if rows.ndim != 2 or rows.shape[1] == 0:
        return []
    R, B = rows.shape

    occ = rows != 0
    any_occ = occ.any(axis=0)
    # Height = 1 + highest occupied row index
    rev_first = np.argmax(occ[::-1], axis=0)
    heights = np.where(any_occ, R - rev_first, 0)

    keep = np.zeros(B, dtype=bool)
    for h_box, lo_h in ((11, 1), (13, 12), (17, 14)):
        sel = (heights >= lo_h) & (heights <= h_box)
        if sel.any():
            sub_rows = rows[: min(R, h_box), sel]
            keep[sel] = _late_group(sub_rows, h_box)

    return np.flatnonzero(keep).tolist()


# ---------------------------------------------------------------------------
# 3. place(rows) — Exact Self-Avoiding Walk Threader
# ---------------------------------------------------------------------------

_D = 25
_ROWS_P = 31
_TOTAL_BITS = _ROWS_P * _D  # 775
_OFFSET = 7 * _D + 7  # 182

_BIT = tuple(1 << p for p in range(_TOTAL_BITS))
_ALL_MASK = (1 << _TOTAL_BITS) - 1
# Column-safe masks so << 1 and >> 1 never cross row boundaries
_NOT_COL0 = 0
_NOT_COL24 = 0
for _r in range(_ROWS_P):
    for _c in range(_D):
        _p = _r * _D + _c
        if _c > 0:
            _NOT_COL0 |= 1 << _p
        if _c < _D - 1:
            _NOT_COL24 |= 1 << _p


def _p_near(m):
    return (
        ((m << 1) & _NOT_COL0)
        | ((m >> 1) & _NOT_COL24)
        | ((m << _D) & _ALL_MASK)
        | (m >> _D)
    )


def _p_two(m):
    u = (m << _D) & _ALL_MASK
    d = m >> _D
    l = (m << 1) & _NOT_COL0
    r = (m >> 1) & _NOT_COL24
    return (u & d) | ((u | d) & (l | r)) | (l & r)


def _p_deg_masks(m):
    u = (m << _D) & _ALL_MASK
    d = m >> _D
    l = (m << 1) & _NOT_COL0
    r = (m >> 1) & _NOT_COL24
    s1 = u ^ d
    c1 = u & d
    s2 = l ^ r
    c2 = l & r
    b0 = s1 ^ s2
    c3 = s1 & s2
    c12 = c1 ^ c2
    b2 = (c1 & c2) | (c12 & c3)
    b1 = c12 ^ c3
    deg3 = (~b2) & b1 & b0
    deg4 = b2
    two = b2 | b1
    near = two | b0
    return deg3, deg4, two, near


def _p_pair(a, b):
    return _p_near(a) & _p_near(b) & _p_two(a | b)


_NEIGH = tuple(_p_near(_BIT[p]) for p in range(_TOTAL_BITS))


def _build_ball():
    balls = [list(_BIT)]
    for _ in range(12):
        prev = balls[-1]
        balls.append([prev[p] | _p_near(prev[p]) for p in range(_TOTAL_BITS)])
    return tuple(tuple(b) for b in balls)


_BALL = _build_ball()

_P_EVEN_CELLS = 0
for _p in range(_TOTAL_BITS):
    if (_p & 1) == 0:
        _P_EVEN_CELLS |= _BIT[_p]
_P_ODD_CELLS = _ALL_MASK ^ _P_EVEN_CELLS

# Precompute for each step k in 0..67 which already-placed indices in _PLACE_ORDER_68
# are at sequence distance == 1 or 2..12.
# Placing 7..10 and 97..100 right after 32..45 pins Q8/Q98 first so 77..90 gets exact rem checks.
_PLACE_ORDER_68 = ORDER_68[:21] + ORDER_68[35:43] + ORDER_68[21:35] + ORDER_68[43:]
_PREV_ADJ = []
_PREV_NEAR = []
for _k, _idx in enumerate(_PLACE_ORDER_68):
    _pa = []
    _pn = []
    for _prev_idx in _PLACE_ORDER_68[:_k]:
        _dist = abs(_idx - _prev_idx)
        if _dist == 1:
            _pa.append(_prev_idx)
        elif 2 <= _dist <= 12:
            _pn.append((_prev_idx, _dist))
    _PREV_ADJ.append(tuple(_pa))
    _PREV_NEAR.append(tuple(_pn))
_PREV_ADJ = tuple(_PREV_ADJ)
_PREV_NEAR = tuple(_PREV_NEAR)

_CP43_END_INDICES = (16, 18, 20, 24, 26, 27, 65)
_ALL_END_INDICES = (7, 9, 10, 16, 18, 20, 24, 26, 27, 65, 77, 83, 86, 88, 90, 97, 99, 100)
_UNPLACED_ENDS_AT = {
    _k: tuple(_e for _e in _ALL_END_INDICES if _e not in set(_PLACE_ORDER_68[:_k]))
    for _k in (29, 34, 39, 43)
}


def _p_sweep_stretch(dom, indices, reverse=False):
    seq = indices[::-1] if reverse else indices
    d0 = dom[seq[0]]
    u = l = r = d = d0
    for idx in seq[1:]:
        m = dom[idx]
        nu = (((u | l | r) << _D) & _ALL_MASK) & m
        nd = ((d | l | r) >> _D) & m
        nl = (((u | d | l) >> 1) & _NOT_COL24) & m
        nr = (((u | d | r) << 1) & _NOT_COL0) & m
        dom[idx] = nu | nd | nl | nr
        u, d, l, r = nu, nd, nl, nr


def _p_sweep_full(dom, reverse=False):
    stretches = _STRETCHES[::-1] if reverse else _STRETCHES
    for a, b in stretches:
        _p_sweep_stretch(dom, tuple(range(a, b + 1)), reverse=reverse)


def _build_place_domains(H):
    """Compute initial bitboard domains for all 68 indices in ORDER_68 on the 31x25 grid."""
    n_H = H.bit_count()
    if n_H != 55:
        return None
    n_HE = (H & _P_EVEN_CELLS).bit_count()
    if n_HE == 28:
        odd_mask = _P_EVEN_CELLS
    elif n_HE == 27:
        odd_mask = _P_ODD_CELLS
    else:
        return None
    even_mask = _ALL_MASK ^ odd_mask

    deg3, deg4, two_H, _ = _p_deg_masks(H)
    B_set = H & (~deg4)
    free = _ALL_MASK ^ H
    X = free & two_H
    prep = free & _p_near(free)
    lo = prep
    Q = X

    U = H & (~deg3) & (~deg4) & _p_near(Q) & _p_near(lo) & _p_two(Q | lo)
    N = B_set & _p_near(Q)
    P = B_set & _p_near(lo)

    plain_double = H & two_H
    D = N & _p_near(N)
    MID = H & _p_pair(N, P)
    J = N & _p_near(MID)
    L = N & _p_near(plain_double)
    NP = N & _p_near(P)
    PN = P & _p_near(NP)
    PM = P & _p_near(MID)
    RU = P & _p_near(plain_double)
    PP = P & _p_near(P)
    PLAIN_END = H & _p_near(N)
    N_END = N & _p_near(PLAIN_END)
    PLAIN_DOUBLE_END = H & two_H & _p_near(plain_double) & _p_near(L | RU)
    PLAIN_ALONG = H & _p_two(plain_double)
    double = PLAIN_ALONG | PLAIN_DOUBLE_END

    for _ in range(3):
        D = D & _p_near(D)
        MID = MID & _p_pair(J, PM)
        J = J & _p_near(MID)
        PM = PM & _p_near(MID)
        NP = NP & _p_near(PN)
        PN = PN & _p_near(NP)
        PP = PP & _p_near(PP)
        PLAIN_END = PLAIN_END & _p_near(N_END)
        N_END = N_END & _p_near(PLAIN_END)
        PLAIN_DOUBLE_END = PLAIN_DOUBLE_END & _p_near(double) & _p_near(L | RU)
        PLAIN_ALONG = PLAIN_ALONG & _p_two(double)
        double = PLAIN_ALONG | PLAIN_DOUBLE_END
        L = L & _p_near(PLAIN_DOUBLE_END)
        RU = RU & _p_near(PLAIN_DOUBLE_END)

    role_masks = {
        "PLAIN_ALONG": PLAIN_ALONG,
        "PLAIN_DOUBLE_END": PLAIN_DOUBLE_END,
        "MID_ROLE": MID,
        "PLAIN_END": PLAIN_END,
        "U_ROLE": U,
        "D_ROLE": D,
        "J_ROLE": J,
        "L_ROLE": L,
        "NP_ROLE": NP,
        "N_END_ROLE": N_END,
        "PP_ROLE": PP,
        "PN_ROLE": PN,
        "PM_ROLE": PM,
        "RU_ROLE": RU,
        "P_SHORT": prep,
        "Q8": Q & _p_pair(U, NP) & even_mask,
        "Q19": Q & _p_pair(J, L) & odd_mask,
        "Q25": Q & _p_pair(L, NP) & odd_mask,
        "Q38": Q & _p_pair(NP, L) & even_mask,
        "Q44": Q & _p_two(L) & even_mask,
        "Q55": Q & _p_pair(L, D) & odd_mask,
        "Q58": Q & _p_pair(D, L) & even_mask,
        "Q87": Q & _p_pair(U, J) & odd_mask,
        "Q98": Q & _p_pair(U, N_END) & even_mask,
    }

    dom = [0] * 101
    for idx in ORDER_68:
        rm = role_masks[_ROLE_OF[idx]]
        pm = odd_mask if (idx & 1) else even_mask
        dom[idx] = rm & pm

    for a, b in _STRETCHES:
        seq = tuple(range(a, b + 1))
        _p_sweep_stretch(dom, seq, reverse=False)
        _p_sweep_stretch(dom, seq, reverse=True)
    for _ in range(2):
        _p_sweep_full(dom, reverse=False)
        _p_sweep_full(dom, reverse=True)

    for _ in range(2):
        for idx in ORDER_68:
            m = dom[idx]
            if m == 0:
                return None
            if (m & (m - 1)) == 0:
                for other in ORDER_68:
                    if other != idx:
                        dom[other] &= ~m
    _p_sweep_full(dom, reverse=False)
    _p_sweep_full(dom, reverse=True)
    for idx in ORDER_68:
        if dom[idx] == 0:
            return None

    return dom, double, RU & odd_mask


def _finish_gaps(at, used):
    """Fill all 32 ordinary P cells across GAPS_5 in increasing Manhattan slack order."""
    bounded = []
    for a, b in GAPS_5:
        if b == 0:
            continue
        pa = at[a]
        pb = at[b]
        ra, ca = divmod(pa, _D)
        rb, cb = divmod(pb, _D)
        dist = abs(ra - rb) + abs(ca - cb)
        slack = (a - b) - dist
        if slack < 0 or (slack & 1):
            return False
        bounded.append((slack, a, b))
    bounded.sort()

    def _fill_gap(g_idx, cur_used):
        if g_idx == len(bounded):
            # Free prefix (7, 0): 6 steps from at[7] down to at[1]
            def _fill_prefix(idx, pos, u_mask):
                if idx == 0:
                    return True
                cands = _NEIGH[pos] & (~u_mask)
                while cands:
                    lsb = cands & -cands
                    cands ^= lsb
                    nxt = lsb.bit_length() - 1
                    at[idx] = nxt
                    if _fill_prefix(idx - 1, nxt, u_mask | lsb):
                        return True
                return False

            return _fill_prefix(6, at[7], cur_used)

        _, a, b = bounded[g_idx]
        target = at[b]

        def _walk_gap(idx, pos, u_mask):
            rem_steps = idx - b
            if rem_steps == 0:
                return _fill_gap(g_idx + 1, u_mask)
            nbr_target = _NEIGH[target] if rem_steps == 1 else _BALL[rem_steps][target]
            cands = _NEIGH[pos] & (~u_mask) & nbr_target
            while cands:
                lsb = cands & -cands
                cands ^= lsb
                nxt = lsb.bit_length() - 1
                at[idx] = nxt
                if _walk_gap(idx - 1, nxt, u_mask | lsb):
                    return True
            return False

        return _walk_gap(a - 1, at[a], cur_used)

    return _fill_gap(0, used)


def _at_to_moves(at, H_mask):
    """Verify 100 distinct cells, 99 unit steps, exact H-placement, and return 99-char moves."""
    if len(set(at[1:101])) != 100:
        return None
    occ_H = 0
    moves = []
    for i in range(1, 101):
        if S100A[i - 1] == "H":
            occ_H |= _BIT[at[i]]
        if i < 100:
            diff = at[i + 1] - at[i]
            if diff == 1:
                moves.append("R")
            elif diff == -1:
                moves.append("L")
            elif diff == _D:
                moves.append("U")
            elif diff == -_D:
                moves.append("D")
            else:
                return None
    if occ_H != H_mask:
        return None
    return "".join(moves)


def place(rows):
    """Exact self-avoiding chain threader for S100a on a 17-row (or <=17) uint16 H-board.

    Returns a 99-char move string if a valid S100a fold exists on that H-board, else None.
    """
    H = 0
    for r, row_mask in enumerate(rows):
        m = int(row_mask)
        if m:
            H |= m << (_OFFSET + r * _D)

    res = _build_place_domains(H)
    if res is None:
        return None
    dom, double, side_odd = res
    end_unions = {}
    for ck, es in _UNPLACED_ENDS_AT.items():
        u = 0
        for idx in es:
            u |= dom[idx]
        end_unions[ck] = u
    cp55_allowed = double | side_odd
    d46, d53, d61 = dom[46], dom[53], dom[61]

    at = [0] * 101

    def _dfs(k, used):
        if k in end_unions:
            nu = ~used
            if not (d46 & nu & _NEIGH[at[45]]):
                return None
            if not (d53 & nu & _NEIGH[at[54]]):
                return None
            if not (d61 & nu & _NEIGH[at[60]]):
                return None
            rem = H & nu
            av = rem | _BIT[at[45]] | _BIT[at[54]] | _BIT[at[60]]
            if k == 34:
                av |= _BIT[at[86]]
            elif k == 39:
                av |= _BIT[at[81]]
            if (rem & (~_p_near(av))) & (~(dom[86] if k == 29 else 0)):
                return None
            if (rem & (~_p_two(av))) & (~end_unions[k]):
                return None
        elif k == 55:
            rem = H & (~used)
            if rem & (~cp55_allowed):
                return None
            av = rem | _BIT[at[45]] | _BIT[at[54]] | _BIT[at[60]]
            if (rem & (~_p_near(av))) & (~(dom[86] if k == 29 else 0)):
                return None
            end = rem & (~_p_two(av))
            ec = end.bit_count()
            if ec > 1 or (ec == 1 and (end & (~dom[65]))):
                return None
        elif k == 68:
            if _finish_gaps(at, used):
                return _at_to_moves(at, H)
            return None

        idx = _PLACE_ORDER_68[k]
        cands = dom[idx] & (~used)
        for other in _PREV_ADJ[k]:
            cands &= _NEIGH[at[other]]
            if not cands:
                return None
        for other, dist in _PREV_NEAR[k]:
            cands &= _BALL[dist][at[other]]
            if not cands:
                return None

        while cands:
            lsb = cands & -cands
            cands ^= lsb
            at[idx] = lsb.bit_length() - 1
            ans = _dfs(k + 1, used | lsb)
            if ans is not None:
                return ans
        return None

    return _dfs(0, 0)



def main():
    t0 = time.perf_counter()
    c_walk, _ = verify_walk(S100A, WALK48)
    assert c_walk == 48, f"Expected WALK48 C=48, got {c_walk}"

    disc_cases, disc_residual = check_disconnected(20)
    assert disc_residual == {}, f"Unrefuted disconnected residual: {disc_residual}"

    n_boards = n_prelim = n_late = 0
    for batch in narrow_boards():
        n_boards += batch.shape[1]
        idx1 = preliminary(batch)
        n_prelim += len(idx1)
        if idx1:
            sub = batch[:, idx1]
            idx2 = late(sub)
            n_late += len(idx2)
            for j in idx2:
                found = place(sub[:, j].tolist())
                assert found is None, f"Unexpected S100a fold with C>=51: {found}"

    dt = time.perf_counter() - t0
    print(
        f"CERTIFIED S100a C in [48, 50]: disc_cases={disc_cases}, "
        f"narrow_boards={n_boards}, prelim={n_prelim}, late={n_late}, "
        f"counterexamples=0, elapsed={dt:.2f}s"
    )
    print(json.dumps({"interval": ["48", "50"]}))


if __name__ == "__main__":
    main()

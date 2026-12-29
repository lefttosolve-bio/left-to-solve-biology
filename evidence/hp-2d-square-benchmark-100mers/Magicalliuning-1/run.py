"""Certified enclosure [48, 49] for hp-2d-square-benchmark-100mers (S100a).

Proves 48 <= C*(S100a) <= 49 on the 2D square lattice Z^2 (energy E = -C in [-49, -48]):
  - Lower bound C >= 48: verifies the 99-step self-avoiding walk WALK48 (48 non-bonded
    H-H contacts, p(H) = 23) and self-tests every upper-bound filter stage and the exact
    SAW solver on WALK48 across all horizontal seam cuts.
  - Upper bound C <= 49: S100a has 55 H residues and 39 consecutive H-H bonds, so
    p(H) = 71 - C and C >= 50 iff p(H) <= 21. Marking the 9 singleton P residues between
    two H residues as Q (K = H union Q, |K| = 64, p(K) <= p(H) <= 21):
      1) Disconnected K: checks the 3-component area bound and all 63 bipartitions of the
         7 contiguous H/Q blocks via exact strip DP, deg-2 X conflict, and rigid-triple bounds.
      2) Connected K: box satisfies w + h <= 21, so rotating to w <= h gives w <= 10.
         A meet-in-the-middle SeamStore generates all half-boards with D <= 21 and pairs them
         across all (A, E, phase) cuts in 16 zero-slack regime slots (se>0, so>0, qe>0, qo>0)
         with half-board role/deficit scoring using seam boundary-H masks (may_B = xa & ~add),
         packed into two uint64 additive words (20 x 6-bit lanes) plus a 30-bit required-site OR
         mask, followed by D4 reflection and square-variance symmetry reduction, flat 3x uint64
         (stride=12, h<=13; uint16 fallback for h in 14..17) exactA role propagation, 1-dir nb
         pre-pass + 4-dir non-reversing chain arc consistency with dynamic role saturation
         (mustQ/mustN/notU), single-site pinning, and Q deg-2 conflict checks, vectorized
         Q-assignment sweeping (_sweep_Q_flat3), and exact backtracking SAW verification
         including all ordinary P runs.

Progress logs go to stderr; stdout emits only the final JSON enclosure line.
Credits: WALK48 from Lesh-Mitzenmacher-Whitesides (2003) / mrcoven94 (PR #472); SeamStore
meet-in-the-middle and role-saturation techniques inspired by bigdog69-lab (PR #921, #775).
"""
import itertools
import json
import math
import sys
import time
from functools import cache
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

S100A = (
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
)
WALK48 = (
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU"
)

N_LEN = 100
N_H = 55
B_HH = 39
P_MAX = 21
W_MAX = 10
M_W = 1 << W_MAX
FULL_W = M_W - 1
Q_TOT = 9
SLOTS = 16
REQ_ALL17 = np.uint32((1 << 30) - 1)

pc = np.bitwise_count
REV10 = np.array([int(f"{k:010b}"[::-1], 2) for k in range(M_W)], dtype=np.uint16)
BW10 = np.array([k.bit_length() for k in range(M_W)], dtype=np.uint16)

# 0-based role table for residues 0..99: -1=ordinary P, 0=plain/end, 1=Q, 2=N, 3=pure R, 4=NR(U)
_QS = {i for i in range(1, N_LEN - 1) if S100A[i - 1 : i + 2] == "HPH"}
_KIND = []
for _i in range(N_LEN):
    if S100A[_i] == "P":
        _KIND.append(1 if _i in _QS else -1)
    else:
        _tq = (_i - 1 in _QS) or (_i + 1 in _QS)
        _tr = (_i > 0 and S100A[_i - 1] == "P" and (_i - 1) not in _QS) or (
            _i < N_LEN - 1 and S100A[_i + 1] == "P" and (_i + 1) not in _QS
        )
        _KIND.append(4 if (_tq and _tr) else 2 if _tq else 3 if _tr else 0)

MARKED_IDX = [i for i in range(6, N_LEN) if _KIND[i] >= 0]
N_E_IDX = [i for i in range(6, N_LEN) if _KIND[i] in (2, 4) and (i & 1) == 0]  # 10
N_O_IDX = [i for i in range(6, N_LEN) if _KIND[i] in (2, 4) and (i & 1) == 1]  # 8
Q_E_IDX = [i for i in range(6, N_LEN) if _KIND[i] == 1 and (i & 1) == 0]       # 4
Q_O_IDX = [i for i in range(6, N_LEN) if _KIND[i] == 1 and (i & 1) == 1]       # 5
R_E_IDX = [i for i in range(6, N_LEN) if _KIND[i] in (3, 4) and (i & 1) == 0]  # 7
R_O_IDX = [i for i in range(6, N_LEN) if _KIND[i] in (3, 4) and (i & 1) == 1]  # 6
U_IDX = [i for i in range(6, N_LEN) if _KIND[i] == 0]                          # 27
P_IDX = [i for i in range(6, N_LEN) if _KIND[i] == 3]                          # 10
assert (len(N_E_IDX), len(N_O_IDX), len(Q_E_IDX), len(Q_O_IDX)) == (10, 8, 4, 5)
assert (len(R_E_IDX), len(R_O_IDX), len(U_IDX), len(P_IDX)) == (7, 6, 27, 10)
assert len(MARKED_IDX) == 64


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def verify_walk(seq, moves):
    assert len(seq) == N_LEN and len(moves) == N_LEN - 1
    steps = {"U": (0, 1), "D": (0, -1), "L": (-1, 0), "R": (1, 0)}
    pos = [(0, 0)]
    x = y = 0
    for m in moves:
        dx, dy = steps[m]
        x += dx
        y += dy
        pos.append((x, y))
    assert len(set(pos)) == N_LEN
    at = {p: i for i, p in enumerate(pos)}
    contacts = 0
    for i, (px, py) in enumerate(pos):
        if seq[i] != "H":
            continue
        for q in ((px + 1, py), (px, py + 1)):
            j = at.get(q)
            if j is not None and abs(i - j) >= 2 and seq[j] == "H":
                contacts += 1
    return pos, contacts


# =============================================================================
# Stage 1: Exact exclusion of all H+Q-disconnected cores with p(H) <= 21
# =============================================================================
def _strip_dp(width, budget):
    cap = 1 << width
    nt = [x.bit_count() for x in range(cap)]
    at = [nt[x & 0x555] for x in range(cap)]
    bt = [nt[x] - at[x] for x in range(cap)]
    area = [
        [max(j * min(width, i + p - j) for j in range(p + 1)) for p in range(budget + 1)]
        for i in range(width + 1)
    ]

    @cache
    def choices(x, m, d):
        out = []
        for y in range(int(not x), cap):
            mm = m - nt[y]
            dd = d - nt[y & ~(y << 1)] - nt[y & ~x]
            if dd < 0 or mm < 0 or mm > area[nt[y]][dd]:
                continue
            lf, rt = (y << 1) & (cap - 1), y >> 1
            rd = ~y & ((lf & rt) | ((lf | rt) & x))
            pd = (y & lf & rt & x) | (~(y | rd) & (lf | rt | x))
            out.append((y, pd, mm, dd, at[rd], bt[rd]))
        return out

    @cache
    def bound(x, t, m, d):
        if not m:
            return (0,) + (70,) * Q_TOT
        vals = [70] * (Q_TOT + 1)
        for y, u, r, k, g0, g1 in choices(x, m, d):
            q = g0 + g1 + nt[t & y & ~x]
            z = nt[t & y & x]
            c = bound(y, u, r, k)
            for j in range(Q_TOT + 1):
                v = z + c[j - q if j > q else 0]
                if v < vals[j]:
                    vals[j] = v
        return tuple(vals)

    edges = [(), ()]

    @cache
    def extend(x, t, m, d, h, q0, q1, i0, i1):
        if not m:
            assert h == q0 == q1 == 0
            return 1
        out = []
        for y, u, r, k, g0, g1 in choices(x, m, d):
            hh = h - at[y]
            if not 0 <= hh <= r:
                continue
            z = t & y & x
            j0, j1 = i0 - bt[z], i1 - at[z]
            if j0 < 0 or j1 < 0:
                continue
            e = t & y & ~x
            l0, l1 = max(0, q0 - g0 - bt[e]), max(0, q1 - g1 - at[e])
            if bound(y, u, r, k)[l0 + l1] > j0 + j1:
                continue
            ch = extend(y, u, r, k, r - hh, l1, l0, j1, j0)
            if ch:
                out.append((y, ch))
        if not out:
            return 0
        edges.append(out)
        return len(edges) - 1

    def iter_masks(node, acc=0, stride=width + 2):
        if node == 1:
            yield acc
            return
        for r, ch in edges[node]:
            yield from iter_masks(ch, (acc << stride) | (r << 1), stride)

    def clear():
        choices.cache_clear()
        bound.cache_clear()
        extend.cache_clear()

    return bound, extend, iter_masks, clear


def _nbhd(h, s):
    l, r, u, d = h << 1, h >> 1, h << s, h >> s
    lr, ud = l & r, u & d
    LR, UD = l | r, u | d
    return lr | ud | (LR & UD), (lr & UD) | (ud & LR), lr & ud


def check_disconnected():
    t0 = time.process_time()
    assert S100A.count("H") == N_H and len(_QS) == Q_TOT and "HPHPH" not in S100A
    assert sum(1 for i in range(N_LEN - 1) if S100A[i : i + 2] == "HH") == B_HH
    marked = {i for i in range(N_LEN) if S100A[i] == "H"} | _QS
    blocks = [list(g) for k, g in itertools.groupby(range(N_LEN), lambda i: i in marked) if k]
    assert [len(b) for b in blocks] == [4, 12, 2, 30, 7, 5, 4] and sum(len(b) for b in blocks) == 64
    assert max(
        a * a // 4 + b * b // 4 + c * c // 4
        for a in range(3, P_MAX + 1)
        for b in range(4, P_MAX + 1)
        for c in range(4, P_MAX + 1 - a - b)
    ) < 64
    minp = lambda k: next(j for j in range(P_MAX + 2) if j * j >= 4 * k)
    checked = 0
    for mask in range(1, 1 << (len(blocks) - 1)):
        s0 = [i for j, b in enumerate(blocks) if (mask >> j) & 1 for i in b]
        s1 = [i for j, b in enumerate(blocks) if not ((mask >> j) & 1) for i in b]
        small, large = (s0, s1) if len(s0) <= len(s1) else (s1, s0)
        d = P_MAX - minp(len(small))
        if minp(len(large)) > d:
            continue
        checked += 1
        hl = [i for i in large if S100A[i] == "H"]
        ql = [i for i in large if i in _QS]
        pl = [i for i in hl if _KIND[i] == 0]
        w = d // 2
        bound, extend, iter_masks, clear = _strip_dp(w, d)
        if bound(0, 0, len(hl), d)[len(ql)] <= len(pl):
            stride = w + 2
            re_row = sum(1 << c for c in range(1, w + 1) if (c & 1) == 1)
            ro_row = sum(1 << c for c in range(1, w + 1) if (c & 1) == 0)
            for ph in (0, 1):
                h0 = sum(1 for i in hl if (i & 1) == ph)
                q0 = sum(1 for i in ql if (i & 1) == ph)
                q1 = len(ql) - q0
                p0 = sum(1 for i in pl if (i & 1) == ph)
                p1 = len(pl) - p0
                root = extend(0, 0, len(hl), d, h0, q0, q1, p0, p1)
                if not root:
                    continue
                for hm in iter_masks(root, 0, stride):
                    nr = (hm.bit_length() + stride - 1) // stride
                    em = sum((re_row if (r & 1) == 0 else ro_row) << (r * stride) for r in range(nr + 2))
                    two_h, thr_h, four_h = _nbhd(hm, stride)
                    xm, im = two_h & ~hm, four_h & hm
                    ok_any = False
                    for flip in (0, 1):
                        ec = em if flip == 0 else ~em
                        qe_c, qo_c = (xm & ec).bit_count() - q0, (xm & ~ec).bit_count() - q1
                        se_c, so_c = p0 - (im & ec).bit_count(), p1 - (im & ~ec).bit_count()
                        if qe_c < 0 or qo_c < 0 or se_c < 0 or so_c < 0:
                            continue
                        cf = _nbhd(xm & ~thr_h, stride)[0] & hm
                        if (cf & ec).bit_count() > 2 * qo_c or (cf & ~ec).bit_count() > 2 * qe_c:
                            continue
                        _, tr, qd = _nbhd(hm & thr_h & ~four_h, stride)
                        tr &= ~hm
                        qd &= ~hm
                        if (tr & ~ec).bit_count() + (qd & ~ec).bit_count() > se_c:
                            continue
                        if (tr & ec).bit_count() + (qd & ec).bit_count() > so_c:
                            continue
                        ok_any = True
                        break
                    if ok_any:
                        raise AssertionError(f"Unexcluded disconnected layout d={d} hm={hm}")
        clear()
    log(f"Stage 1 disconnected: checked={checked} residual={{}} cpu={time.process_time()-t0:.2f}s")


# =============================================================================
# Stage 2: SeamStore for S100a connected H-cores (p <= 21, W <= 10)
# =============================================================================
class SeamStore:
    def __init__(self):
        self.part = {}
        self.num = np.zeros((N_H + 1, 29, 2), dtype=np.int64)
        self._build()

    def _build(self):
        a = np.arange(M_W, dtype=np.int32)
        rev = REV10.astype(np.int32)
        pcc = np.array([int(i).bit_count() for i in a], dtype=np.uint8)
        x, y = a[:, None], a[None, :]
        l, r = (y << 1) & FULL_W, y >> 1
        ready = (~y & ((l & r) | (x & (l | r)))).astype(np.int32)
        t = ((x & y & l & r) | (~y & (l | r | x) & ~ready)).astype(np.int32)
        k, rk = y * M_W + t, rev[y] * M_W + rev[t]
        states, where = np.unique(np.minimum(k, rk), return_inverse=True)
        Z = where.ravel().astype(np.int32) * 2 + (rk < k).ravel()
        R = ready.ravel()
        C = (pcc[y & ~x] + pcc[y & ~(y << 1)]).astype(np.uint8)
        C[0, 0] = 77
        X, T = states // M_W, states % M_W
        S, F = len(X), int(np.argmax((states // M_W) > 0))
        area = np.zeros((W_MAX + 1, P_MAX + 1), dtype=np.uint8)
        for kk in range(W_MAX + 1):
            for dd in range(P_MAX + 1):
                area[kk, dd] = max(j * min(W_MAX, kk + dd - j) for j in range(dd + 1))
        D_tab = np.array([[np.searchsorted(area[kk], n) for n in range(N_H + 1)] for kk in range(W_MAX + 1)], dtype=np.uint8)

        def order(n):
            art = np.where(pcc <= n, D_tab[pcc, np.maximum(0, n - pcc.astype(np.int32))], 77).astype(np.uint8)
            cost = C + art
            idx = np.argsort(cost, kind="stable").astype(np.int32)
            cnt = np.bincount((a[:, None] * 256 + cost).ravel(), minlength=M_W * 256).reshape(M_W, 256)[:, : P_MAX + 1]
            return (idx + a[:, None] * M_W).ravel(), np.cumsum(cnt.T, axis=0, dtype=np.int32)

        def arcs(v, oi, L_row):
            L = L_row[X[v]]
            v, L = v[L > 0], L[L > 0]
            for kk in range(0, len(v), 4096):
                b, ll = v[kk : kk + 4096], L[kk : kk + 4096]
                off = ll.cumsum(dtype=np.int32) - ll
                row = np.repeat(np.arange(len(b), dtype=np.int32), ll)
                j = oi[np.arange(len(row), dtype=np.int32) + (X[b] * M_W - off)[row]]
                yield b, row, j, C.ravel()[j], j & FULL_W, off

        V = np.zeros((N_H + 1, P_MAX + 1, S), dtype=np.bool_)
        V[N_H, P_MAX, 0] = True
        for n in range(N_H, 0, -1):
            ds = np.nonzero(V[n].any(axis=1))[0]
            if not len(ds):
                continue
            oi, ns = order(n)
            for d in ds:
                u = V[n, d]
                for f0, t0 in ((F, S), (0, F)):
                    v = np.flatnonzero(u[f0:t0]).astype(np.int32) + f0
                    for _, _, j, c, yy, _ in arcs(v, oi, ns[d]):
                        V[n - pcc[yy].astype(np.int32), d - c.astype(np.int32), Z[j] // 2] = True

        idx_dp = np.zeros(V.shape, dtype=np.int32)
        idx_dp[V] = np.arange(int(V.sum()), dtype=np.int32) + 1
        U = np.full((int(V.sum()) + 1, Q_TOT + 1), 63, dtype=np.uint8)
        U[idx_dp[0][V[0]], 0] = 0
        qrange = np.arange(Q_TOT + 1, dtype=np.int32)[None, :]
        for n in range(1, N_H + 1):
            ds = np.nonzero(V[n].any(axis=1))[0]
            if not len(ds):
                continue
            oi, ns = order(n)
            for d in ds:
                u = V[n, d]
                for f0, t0 in ((0, F), (F, S)):
                    v = np.flatnonzero(u[f0:t0]).astype(np.int32) + f0
                    for b, row, j, c, yy, off in arcs(v, oi, ns[d]):
                        ch = idx_dp[n - pcc[yy].astype(np.int32), d - c.astype(np.int32), Z[j] // 2]
                        xx = j >> W_MAX
                        tt = T[b][row] & yy
                        dc = pcc[R[j]] + pcc[tt & ~xx]
                        di = pcc[tt & xx]
                        ru = U[ch[:, None], np.maximum(0, qrange - dc[:, None])] + di[:, None]
                        U[idx_dp[n, d, b]] = np.minimum.reduceat(ru, off, axis=0)
        del V

        area16 = np.zeros((W_MAX + 1, P_MAX + 1), dtype=np.int16)
        for bb in range(P_MAX + 1):
            for j in range(bb + 1):
                area16[:, bb] = np.maximum(area16[:, bb], j * np.minimum(W_MAX, np.arange(W_MAX + 1) + bb - j))
        area16 = area16[pcc]
        cy, C16 = pcc + pcc[a & ~(a << 1)], C.astype(np.int16)
        options = np.empty((17, M_W, M_W), dtype=np.int32)
        lens = np.empty((17, M_W, N_H + 1), dtype=np.uint16)
        for pp in range(17):
            need = N_H - pcc.astype(np.int16) - area16[y, np.maximum(P_MAX - pp - C16, 0)]
            need[2 * (pp + C16) > P_MAX + cy] = N_H + 1
            need = np.maximum(need, 0)
            options[pp] = np.argsort(need, kind="stable").astype(np.int32) + a[:, None] * M_W
            lens[pp] = np.bincount((need + a[:, None] * 64).ravel(), minlength=M_W * 64).reshape(M_W, 64)[:, : N_H + 1].cumsum(1)
        options = options.ravel()
        lens = lens.reshape(-1, N_H + 1)
        even, odd = pcc[a & 0x555], pcc[a & 0xAAA]
        ix = np.arange(180_000, dtype=np.int32)

        def children(b, start=False):
            A, E, p, q, rr, i, j, xx = b[:8]
            kk = p.astype(np.int32) * M_W + xx
            L = lens[kk, A]
            nn = L.cumsum(dtype=np.int32)
            if not nn[-1]:
                return
            h = 0
            while h < len(nn):
                base = 0 if h == 0 else nn[h - 1]
                z = int(np.searchsorted(nn, base + len(ix), side="right"))
                row = np.repeat(np.arange(h, z, dtype=np.int32), L[h:z])
                args = ix[: len(row)] + (kk[row] * M_W - (nn[row] - L[row] - base))
                h = z
                tt = options[args]
                yy = tt & FULL_W
                x0, a0 = xx[row], A[row]
                aa, ee = a0 + pcc[yy], a0 - E[row] + even[yy]
                pp = p[row] + C.ravel()[tt]
                prev = b[8, row]
                ll, rr2 = (x0 << 1) & FULL_W, x0 >> 1
                f = x0 & ll & rr2 & prev & yy
                g = (~x0) & (ll ^ rr2 ^ prev) & (~(ll & rr2 & prev)) & yy
                yq = R[tt]
                qi = rr[row] + even[yq] + odd[g]
                ri = q[row] + odd[yq] + even[g]
                ii, ji = j[row] + odd[f], i[row] + even[f]
                id0 = idx_dp[N_H - np.minimum(aa, N_H), P_MAX - np.minimum(pp, P_MAX), Z[tt] >> 1]
                q0 = (4 - np.minimum(qi, 4)) + (5 - np.minimum(ri, 5))
                q1 = (5 - np.minimum(qi, 5)) + (4 - np.minimum(ri, 4))
                ok = ((ii <= 13) & (ji <= 14) & (U[id0, q0] + ii + ji <= 27)) | (
                    (ii <= 14) & (ji <= 13) & (U[id0, q1] + ii + ji <= 27)
                )
                keep = (aa <= N_H - 1) & (ee <= 28) & (aa - ee <= 28) & ok
                if start:
                    keep &= yy <= rev[yy]
                ids = np.flatnonzero(keep)
                if not len(ids):
                    continue
                out = np.empty((len(b) + 1, len(ids)), dtype=np.uint16)
                for u, val in enumerate((aa, ee, pp, qi, ri, ii, ji, yy)):
                    out[u] = val[ids]
                out[8:] = b[7:, row[ids]]
                yield out

        def add(n, b):
            assert 1 <= n <= 10 and len(b) == 8 + n
            xx = b[7]
            d = 2 * b[2] - pcc[xx] - pcc[xx & ~(xx << 1)]
            keep = (d < P_MAX) | (2 * b[0] >= N_H + pcc[xx])
            if not keep.any():
                return
            b = b[:, keep]
            key = (b[0].astype(np.int32) << 5) | b[1]
            ok_ord = np.argsort(key, kind="stable")
            key = key[ok_ord]
            rows = b[7 : 7 + n]
            code = rows[min(n, 6) - 1].astype(np.uint64)
            for j in range(min(n, 6) - 2, -1, -1):
                code = (code << np.uint64(10)) | rows[j]
            code = code[ok_ord]
            tail = rows[6:, ok_ord] if n > 6 else None
            extra = (rows[-1] != rev[rows[-1]])[ok_ord]
            starts = np.r_[0, np.flatnonzero(key[1:] != key[:-1]) + 1, len(key)]
            amounts = np.add.reduceat(extra, starts[:-1], dtype=np.int32)
            for lo, hi, ex in zip(starts, starts[1:], amounts):
                kk = int(key[lo])
                aa, ee = kk >> 5, kk & 31
                self.part.setdefault((aa, ee, n), []).append((code[lo:hi], tail[:, lo:hi] if tail is not None else None))
                self.num[aa, ee, 0] += hi - lo
                self.num[aa, aa - ee, 1] += ex

        def visit(n, b):
            add(n, b)
            for ch in children(b):
                visit(n + 1, ch)

        for ch in children(np.zeros((9, 1), dtype=np.uint16), True):
            visit(1, ch[:-1])

    def keys(self):
        a, e = np.nonzero(self.num.sum(2))
        return [(int(x), int(y)) for x, y in zip(a, e)]

    @staticmethod
    def _unpack(rows, out, A, E):
        n = len(rows)
        p = np.zeros(rows.shape[1], dtype=np.uint16)
        cnts = np.zeros((4, rows.shape[1]), dtype=np.uint16)
        for k, x in enumerate(rows):
            ab = np.uint16(0) if not k else rows[k - 1]
            bl = np.uint16(0) if k + 1 == n else rows[k + 1]
            l, r = x << 1, x >> 1
            p += pc(x & ~l) + pc(x & ~ab)
            q = ~x & ((l & r) | (ab & bl) | ((l | r) & (ab | bl)))
            i = x & l & r & ab & bl
            cnts[k & 1] += pc(q & 0x155)
            cnts[1 - (k & 1)] += pc(q & 0x2AA)
            cnts[2 + (k & 1)] += pc(i & 0x155)
            cnts[3 - (k & 1)] += pc(i & 0x2AA)
        out[:, 0], out[:, 1], out[:, 2], out[:, 3:7] = A, E, p, cnts.T
        out[:, 7 : 7 + n] = rows.T
        out[:, 7 + n :] = 0

    def load(self, A, E, top=False):
        if not (0 <= A <= N_H and 0 <= E <= 28 and 0 <= A - E <= 28):
            return np.empty((0, 17), dtype=np.uint16)
        sz = int(self.num[A, E, 0]) + (0 if top else int(self.num[A, E, 1]))
        out = np.empty((sz, 17), dtype=np.uint16)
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
                    rows = np.empty((n, hi - lo), dtype=np.uint16)
                    chunk = code[lo:hi]
                    for k in range(min(n, 6)):
                        rows[k] = (chunk >> np.uint64(10 * k)) & np.uint64(1023)
                    if n > 6:
                        rows[6:] = tail[:, lo:hi]
                    if mirror:
                        rows = REV10[rows[:, rows[-1] != REV10[rows[-1]]]].T.copy().T
                    end = pos + rows.shape[1]
                    self._unpack(rows, out[pos:end], A, E)
                    pos = end
        assert pos == sz
        return out


# =============================================================================
# Vectorized Bit Helpers
# =============================================================================
def _nb(a, opp0, oppL):
    z = (a << 1) | (a >> 1)
    z[1:] |= a[:-1]
    z[:-1] |= a[1:]
    z[0] |= opp0
    z[-1] |= oppL
    return z


def _deg(a, opp0, oppL):
    u, d = np.empty_like(a), np.empty_like(a)
    u[0], u[1:] = opp0, a[:-1]
    d[-1], d[:-1] = oppL, a[1:]
    l, r = a << 1, a >> 1
    lr, ud, LR, UD = l & r, u & d, l | r, u | d
    return lr | ud | (LR & UD), (lr & UD) | (ud & LR), lr & ud


def _two(a, opp0, oppL):
    u, d = np.empty_like(a), np.empty_like(a)
    u[0], u[1:] = opp0, a[:-1]
    d[-1], d[:-1] = oppL, a[1:]
    l, r = a << 1, a >> 1
    return (l & r) | (u & d) | ((l | r) & (u | d))


def _c16(a):
    return pc(a).sum(axis=0, dtype=np.int16)


def _c8(a):
    return pc(a).sum(axis=0, dtype=np.int8)


def _any(a):
    return np.bitwise_or.reduce(a, axis=0) != 0


def _union(masks):
    acc = masks[0]
    for m in masks[1:]:
        acc = acc | m
    return acc


def _pack10(ch):
    v = ch[-1].astype(np.uint64)
    for k in range(len(ch) - 2, -1, -1):
        v = (v << np.uint64(6)) | ch[k].astype(np.uint64)
    return v


def expand(l):
    ends = l.cumsum(dtype=np.int32)
    rows = np.repeat(np.arange(len(l), dtype=np.int32), l)
    return rows, np.arange(len(rows), dtype=np.int32) - (ends - l)[rows]


# =============================================================================
# Half-Board S100a Scorer (20 packed additive lanes + 17-bit OR mask)
# =============================================================================
def _score_half(h_raw, up_raw, x0_raw, i0_raw, bm_raw, slack, is_phase0, is_top):
    N = h_raw.shape[1]
    if N == 0:
        return np.zeros(0, dtype=bool), np.zeros((20, 0), dtype=np.int8), np.zeros(0, dtype=np.uint32)
    h = h_raw << np.uint16(2)
    L = h.shape[0]
    up, x0, i0, bm0 = up_raw << np.uint16(2), x0_raw << np.uint16(2), i0_raw << np.uint16(2), bm_raw << np.uint16(2)
    ep = np.array([0x5555, 0xAAAA] * ((L + 1) // 2), dtype=np.uint16)[:L, None]
    E = ep if (is_top == is_phase0) else (~ep).astype(np.uint16)
    O = (~E).astype(np.uint16)
    qe, qo, se, so = (slack[k].astype(np.int8, copy=False) for k in range(4))
    xl, y, il = _deg(h, up, 0)
    X, I = xl & ~h, il & h
    Bm = h & ~I
    rig = Bm & y
    tr2, tr, qq = _deg(rig, 0, 0)
    tr &= ~h
    qq &= ~h
    be, bo = _c8(tr & O) + _c8(qq & O), _c8(tr & E) + _c8(qq & E)
    de, do = (se - be).astype(np.int8), (so - bo).astype(np.int8)
    ok = (de >= 0) & (do >= 0)
    idx = np.flatnonzero(ok).astype(np.int32)
    res_c = np.zeros((20, N), dtype=np.int8)
    res_or = np.zeros(N, dtype=np.uint32)
    if not idx.size:
        return ok, res_c, res_or
    tk = lambda a: np.take(a, idx, axis=1)
    h, X, Y, I, Bm, rig, tr2 = (tk(a) for a in (h, X, y, I, Bm, rig, tr2))
    up, x0, i0, bm0, qe, qo, se, so, be, bo, de, do = (a[idx] for a in (up, x0, i0, bm0, qe, qo, se, so, be, bo, de, do))

    sat = (E & np.where((do <= 0)[None, :], np.uint16(0xFFFF), np.uint16(0))) | (
        O & np.where((de <= 0)[None, :], np.uint16(0xFFFF), np.uint16(0))
    )
    qs = tr2 & ~h & sat
    req_x = qs | (
        X
        & (
            (E & np.where((qe <= 0)[None, :], np.uint16(0xFFFF), np.uint16(0)))
            | (O & np.where((qo <= 0)[None, :], np.uint16(0xFFFF), np.uint16(0)))
        )
    )
    nh = lambda a: _nb(a, up, 0)
    nq = lambda a: _nb(a, x0, 0)
    ni = lambda a: _nb(a, i0, 0)
    nf = lambda a: _nb(a, (~up).astype(np.uint16), np.uint16(0xFFFF))
    nbb = lambda a: _nb(a, bm0, 0)
    twoH = lambda a: _two(a, up, 0)
    twoHb = lambda a: _two(a, bm0, 0)
    pairH = lambda a, b: nh(a) & nh(b) & twoH(a | b)
    pairHb = lambda a, b: nbb(a) & nbb(b) & twoHb(a | b)

    Nm = (rig & nq(X)) | (Bm & nq(X & ~qs))
    free = (~(h | req_x)).astype(np.uint16)
    prep = free & nf(free)
    plow = (free & ~(sat & _nb(rig, 0, 0))).astype(np.uint16)
    U = Nm & ~Y & nf(plow & prep)
    must = h & _nb(req_x & ~Y, 0, 0)
    P = Bm & ~must & nf(free & nf(free)) & (Y | nf(plow & prep))
    pl = I | (
        Bm
        & ~must
        & (
            (E & np.where((de > 0)[None, :], np.uint16(0xFFFF), np.uint16(0)))
            | (O & np.where((do > 0)[None, :], np.uint16(0xFFFF), np.uint16(0)))
        )
    )
    valid = ~_any(h & ~(pl | Nm | P))

    def step_f(cur, k):
        c1, c2, ce = up.copy(), np.zeros_like(up), np.zeros_like(up)
        nxt = cur
        for _ in range(k):
            n1 = ((nxt[0] | (c1 << 1) | (c1 >> 1) | c2) & (~up)).astype(np.uint16)
            n2 = (c1 | (c2 << 1) | (c2 >> 1)).astype(np.uint16)
            ne = (nxt[-1] | ce | (ce << 1) | (ce >> 1)).astype(np.uint16)
            nxt = _nb(nxt, c1, ce) & free
            c1, c2, ce = n1, n2, ne
        return _nb(nxt, c1, ce)

    def step_p(cur, k):
        c1, nxt = up.copy(), cur
        for _ in range(k):
            n1 = ((nxt[0] | (c1 << 1) | (c1 >> 1)) & up).astype(np.uint16)
            nxt = _nb(nxt, c1, 0) & pl
            c1 = n1
        return _nb(nxt, c1, 0)

    mid = pl & E & pairHb(P, Nm)
    E0 = P & nh(mid)
    D, Lr = Nm & nbb(Nm), Nm & nh(pl)
    H86 = X & E & pairHb(Nm & nh(mid), U)
    H18 = X & E & pairHb(Nm & nh(mid), Lr)
    LP = P & nh(pl)
    H85 = U & nq(H86)
    H82 = LP & step_f(H85, 2)
    H97 = X & O & pairHb(U, Lr)
    H96 = U & nq(H97)
    H89 = E0 & step_f(H96, 6)
    H88 = mid & nbb(H89)
    H87 = Nm & nh(H88)
    H86 &= nbb(H87)
    H85 &= nq(H86)
    H82 &= step_f(H85, 2)
    NP = Nm & nbb(P)
    H7 = X & O & pairHb(U, NP)
    H8 = Nm & nq(H7)
    H15 = E0 & nh(mid & nbb(Nm & nq(H18)))
    H9 = P & nbb(H8) & step_f(H15, 5)
    AP = X & pairHb(NP, Lr)
    H37 = AP & O
    H36 = NP & nq(H37)
    H35 = P & nbb(H36)
    PP = P & nbb(P)
    H32 = PP & step_f(H35, 2)
    H31 = PP & nbb(H32)
    H24 = AP & E
    H25 = NP & nq(H24)
    H26 = P & nbb(H25) & step_f(H31, 4)
    DL = X & pairHb(D, Lr)
    DT = D & nq(DL)
    DZ = DT & nbb(DT)
    H54 = DL & E & nbb(DZ)
    H57 = DL & O & nbb(DZ)
    H43 = X & O & twoHb(Lr)
    H96 &= step_f(H89, 6)
    H97 &= nbb(H96)
    H89 &= step_f(H96, 6)
    H85 &= step_f(H82, 2)
    H86 &= nbb(H85)
    H87 &= nq(H86)
    H88 &= pairHb(H87, H89)
    H89 &= nh(H88)
    H87 &= nh(H88)
    H7 &= nbb(H8 & nbb(H9))
    H8 &= nbb(H9) & nq(H7)
    H15 &= step_f(H9, 5)
    H16 = mid & pairHb(H15, Nm & nq(H18))
    H15 &= nh(H16)
    H18 &= nbb(Nm & nh(H16))
    H31 &= step_f(H26, 4)
    H32 &= nbb(H31)
    H35 &= step_f(H32, 2)
    H36 &= nbb(H35)
    H37 &= nbb(H36)
    H25 &= nbb(H26)
    H24 &= nbb(H25)
    H19 = Lr & nq(H18)
    H23 = Lr & nq(H24)
    H19 &= step_p(H23, 3)
    H38 = Lr & nq(H37)
    H42 = Lr & nq(H43)
    H38 &= step_p(H42, 3)

    qE, qO = H18 | H24 | H54 | H86, H57 | H43 | H7 | H37 | H97
    qall = qE | qO
    denied = X & ~qall
    conf = h & _two(qall & X & ~Y, 0, 0)
    c_xe = (2 * _c8(denied & E) + _c8(conf & O)).astype(np.int8)
    c_xo = (2 * _c8(denied & O) + _c8(conf & E)).astype(np.int8)
    valid &= (c_xe <= 2 * qe) & (c_xo <= 2 * qo) & (~_any(req_x & ~qall))
    v = h & ~(I | ni(I) | nq(X))
    ve, vo = _c8(v & E), _c8(v & O)
    valid &= (ve <= 2 + se + np.minimum(3, so)) & (vo <= 3 + so + np.minimum(2, se))

    charges = np.stack((
        c_xe, c_xo, be, bo, ve, vo,
        (10 - np.minimum(10, _c8(Nm & E))).astype(np.int8),
        (8 - np.minimum(8, _c8(Nm & O))).astype(np.int8),
        (4 - np.minimum(4, _c8(qE))).astype(np.int8),
        (5 - np.minimum(5, _c8(qO))).astype(np.int8),
        (2 - np.minimum(2, _c8(U & E))).astype(np.int8),
        (1 - np.minimum(1, _c8(U & O))).astype(np.int8),
        (5 - np.minimum(5, _c8(P & E))).astype(np.int8),
        (2 - np.minimum(2, _c8((H16 | H88) & I))).astype(np.int8),
        (2 - np.minimum(2, _c8(H16 | H88))).astype(np.int8),
        (2 - np.minimum(2, _c8(H15 | H89))).astype(np.int8),
        (3 - np.minimum(3, _c8(LP & E))).astype(np.int8),
        (2 - np.minimum(2, _c8(LP & O))).astype(np.int8),
        (5 - np.minimum(5, _c8(H9 | H15 | H31 | H35 | H89))).astype(np.int8),
        (3 - np.minimum(3, _c8(H26 | H32 | H82))).astype(np.int8),
    ))
    or_m = np.zeros(len(idx), dtype=np.uint32)
    for bi, msk in enumerate((H16, H88, H86, H18, H82, H97, H9, H26, DZ, H37, H24, H7, H19, H38, H54, H57, H43, H87, H85, H89, H96, H8, H15, H36, H35, H32, H31, H25, H23, H42)):
        or_m |= _any(msk).astype(np.uint32) << np.uint32(bi)
    ok_out = np.zeros(N, dtype=bool)
    ok_out[idx] = valid
    res_c[:, idx] = charges
    res_or[idx] = or_m
    return ok_out, res_c, res_or


# =============================================================================
# Stage 3: Batched Full-Board Filter (exactA + 4-dir non-reversing + role saturation)
# =============================================================================
def _tier01_filter(rows17, max_r):
    """Fast vectorized exactA::initial returning (alive_indices, state_tuple_for_sweep)."""
    B = rows17.shape[1]
    if B == 0:
        return np.empty(0, dtype=np.int32), None
    L = max_r + 2
    H = np.zeros((L, B), dtype=np.uint16)
    H[1 : 1 + max_r] = rows17[:max_r] << np.uint16(2)
    ep = np.array([0x5555, 0xAAAA] * ((L + 1) // 2), dtype=np.uint16)[:L, None]
    E = np.where((_c16(H & ep) == 28)[None, :], ep, (~ep).astype(np.uint16))
    O = (~E).astype(np.uint16)
    nb = lambda a: _nb(a, 0, 0)
    nb_f = lambda a: _nb(a, 0xFFFF, 0xFFFF)
    two = lambda a: _two(a, 0, 0)
    pair = lambda a, b: nb(a) & nb(b) & two(a | b)

    X, Y, I4 = _deg(H, 0, 0)
    X &= ~H
    I = I4 & H
    Bm = H & ~I
    R = Bm & Y
    _, tr, qd = _deg(R, 0, 0)
    tr &= ~H
    qd &= ~H
    sa = (13 - _c16(I & E)).astype(np.int16)
    sb = (14 - _c16(I & O)).astype(np.int16)
    da = (sa - _c16(tr & O) - _c16(qd & O)).astype(np.int16)
    db = (sb - _c16(tr & E) - _c16(qd & E)).astype(np.int16)
    xa, xb = _c16(X & E), _c16(X & O)
    F = X & ~Y
    conf = two(F) & H
    ok = (da >= 0) & (db >= 0) & (xa >= 4) & (xb >= 5) & (_c16(conf & E) <= 2 * (xb - 5)) & (_c16(conf & O) <= 2 * (xa - 4))
    sat = np.where((da == 0)[None, :], O, np.uint16(0)) | np.where((db == 0)[None, :], E, np.uint16(0))
    Nm = (R & nb(X)) | (Bm & nb(X & ~(sat & _two(R, 0, 0))))
    na, nbc = _c16(Nm & E), _c16(Nm & O)
    ok &= (na >= 10) & (nbc >= 8)
    idx = np.flatnonzero(ok).astype(np.int32)
    if not idx.size:
        return idx, None
    tk = lambda a: np.take(a, idx, axis=1)
    H, E, O, X, Y, I, Bm, R, sat, Nm = (tk(a) for a in (H, E, O, X, Y, I, Bm, R, sat, Nm))
    sa, sb, xa, xb, na, nbc = (a[idx] for a in (sa, sb, xa, xb, na, nbc))
    forced = (X & np.where((xa == 4)[None, :], E, np.uint16(0))) | (X & np.where((xb == 5)[None, :], O, np.uint16(0)))
    free = (~(H | forced)).astype(np.uint16)
    plow = (free & ~(sat & nb(R))).astype(np.uint16)
    ordinary = nb_f(free)
    U = Nm & ~Y & nb_f(plow & ordinary)
    ok = (_c16(U & E) >= 2) & _any(U & O)
    if not ok.any():
        return np.empty(0, dtype=np.int32), None
    k = np.flatnonzero(ok).astype(np.int32)
    idx = idx[k]
    tk = lambda a: np.take(a, k, axis=1)
    H, E, O, X, Y, I, Bm, Nm, forced, free, plow, ordinary, U = (tk(a) for a in (H, E, O, X, Y, I, Bm, Nm, forced, free, plow, ordinary, U))
    sa, sb, na, nbc = (a[k] for a in (sa, sb, na, nbc))
    must = (H & nb(forced & (X & ~Y))) | (Nm & np.where((na == 10)[None, :], E, np.uint16(0))) | (Nm & np.where((nbc == 8)[None, :], O, np.uint16(0)))
    P = Bm & ~must & nb_f(free & ordinary) & (Y | nb_f(plow & ordinary))
    pl = I | (Bm & ~must & (np.where((sa > 0)[None, :], E, np.uint16(0)) | np.where((sb > 0)[None, :], O, np.uint16(0))))
    ok = ~_any(H & ~(pl | Nm | P))
    mid = pl & E & pair(P, Nm)
    ok &= (_c16(mid) >= 2) & (_c16(mid & I) >= 2 - sa)
    E0 = P & nb(mid)
    ok &= _c16(E0) >= 2
    D, Lr = Nm & nb(Nm), Nm & nb(pl)
    Q = X & nb(Lr)
    ok &= (_c16(Q & E) >= 4) & (_c16(Q & O) >= 4)
    if not ok.any():
        return np.empty(0, dtype=np.int32), None
    k = np.flatnonzero(ok).astype(np.int32)
    idx = idx[k]
    tk = lambda a: np.take(a, k, axis=1)
    H, E, O, X, Y, I, Bm, Nm, forced, free, plow, U, P, pl, mid, E0, D, Lr = (
        tk(a) for a in (H, E, O, X, Y, I, Bm, Nm, forced, free, plow, U, P, pl, mid, E0, D, Lr)
    )
    sa = sa[k]

    def step_f(cur, steps):
        for _ in range(steps):
            cur = nb_f(cur) & free
        return nb_f(cur)

    def step_p(cur, steps, msk):
        for _ in range(steps):
            cur = nb(cur) & msk
        return nb(cur)

    H87 = X & pair(Nm & nb(mid), U)
    H19 = X & pair(Nm & nb(mid), Lr)
    LP = P & nb(pl)
    H86 = U & nb(H87)
    H83 = LP & nb_f(free & nb_f(plow & nb(H86)))
    H98 = X & O & pair(U, Lr)
    H97 = U & nb(H98)
    H90 = E0 & step_f(H97, 6)
    H89 = nb(H90) & mid
    H88 = nb(H89) & Nm
    H87 &= nb(H88)
    H86 &= nb(H87)
    H83 &= nb_f(free & nb_f(plow & nb(H86)))
    NP = Nm & nb(P)
    H8 = X & O & pair(U, NP)
    H9 = Nm & nb(H8)
    H16 = nb(mid & nb(Nm & nb(H19))) & E0
    H10 = P & nb(H9) & step_f(H16, 5)
    AP = X & pair(NP, Lr)
    H38 = AP & O
    H37 = NP & nb(H38)
    H36 = P & nb(H37)
    PP = P & nb(P)
    H33 = PP & step_f(H36, 2)
    H32 = PP & nb(H33)
    H25 = AP & E
    H26 = NP & nb(H25)
    H27 = P & nb(H26) & step_f(H32, 4)
    DL = X & pair(D, Lr)
    DT = D & nb(DL)
    DZ = DT & nb(DT)
    H55 = DL & E & nb(DZ)
    H58 = DL & O & nb(DZ)
    H44 = X & O & two(Lr)
    H97 &= step_f(H90, 6)
    H98 &= nb(H97)
    H90 &= step_f(H97, 6)
    H86 &= nb_f(plow & nb_f(free & nb(H83)))
    H87 &= nb(H86)
    H88 &= nb(H87)
    H89 &= pair(H88, H90)
    H90 &= nb(H89)
    H88 &= nb(H89)
    H8 &= nb(H9 & nb(H10))
    H9 &= nb(H10) & nb(H8)
    H7 = U & nb(H8)
    H16 &= step_f(H10, 5)
    H17 = mid & pair(H16, Nm & nb(H19))
    H16 &= nb(H17)
    H18 = Nm & nb(H17) & nb(H19)
    H19 &= nb(H18)
    H32 &= step_f(H27, 4)
    H33 &= nb(H32)
    H36 &= step_f(H33, 2)
    H37 &= nb(H36)
    H38 &= nb(H37)
    H26 &= nb(H27)
    H25 &= nb(H26)
    H20 = Lr & nb(H19)
    H24 = Lr & nb(H25)
    H39 = Lr & nb(H38)
    H43 = Lr & nb(H44)
    H54 = Lr & nb(H55)
    H56 = DZ & nb(H55)
    H57 = DZ & nb(H58)
    H59 = Lr & nb(H58)
    H99 = Lr & nb(H98)
    lnE = H20 | H24 | H54 | H18 | H88
    lnO = H39 | H43 | H59 | H99
    pE = H10 | H16 | H32 | H36 | H90
    ok = (
        _any(H87) & _any(H19) & _any(H83) & _any(H10) & _any(H27) & _any(DZ)
        & _any(H17) & _any(H89) & _any(H38) & _any(H25) & _any(H7) & _any(H98)
        & (_c16(H17 | H89) >= 2) & (_c16((H17 | H89) & I) >= 2 - sa)
        & (_c16(H88 | H90 | H16 | H18) >= 4)
        & (_c16(H19 | H25 | H55 | H87) >= 4) & (_c16(H58 | H44 | H8 | H38 | H98) >= 5)
        & (_c16(pE) >= 5) & (_c16(H27 | H33 | H83) >= 3)
        & (_c16(H7 | H97 | H9 | H37 | H83 | H33 | H27) >= 7)
        & (_c16(lnE) >= 5) & (_c16(lnO) >= 5)
        & (_c16(H7 | H9 | H37 | lnO | H57 | H97) >= 10)
        & (_c16(lnE | H26 | H56 | H86) >= 8)
        & (_c16(lnE | H26 | H56 | H86 | pE) >= 13)
    )
    H20 &= step_p(H24, 3, pl)
    H39 &= step_p(H43, 3, pl)
    ok &= _any(H20) & _any(H39)
    if not ok.any():
        return np.empty(0, dtype=np.int32), None
    k = np.flatnonzero(ok).astype(np.int32)
    idx = idx[k]
    tk = lambda a: np.take(a, k, axis=1)
    H, E, O, X, Y, forced, free, Nm, P, U, pl = (tk(a) for a in (H, E, O, X, Y, forced, free, Nm, P, U, pl))
    uq = (pl, X, Nm, P, U)
    dom = [None] * N_LEN
    for i in range(6, N_LEN):
        kd = _KIND[i]
        dom[i] = (free if kd < 0 else uq[kd]) & (E if (i & 1) == 0 else O)
    spec = {
        6: H7, 7: H8, 8: H9, 9: H10, 15: H16, 16: H17, 17: H18, 18: H19, 19: H20,
        23: H24, 24: H25, 25: H26, 26: H27, 31: H32, 32: H33, 35: H36, 36: H37, 37: H38,
        38: H39, 42: H43, 43: H44, 44: H43, 53: H54, 54: H55, 55: H56, 56: H57, 57: H58,
        58: H59, 82: H83, 85: H86, 86: H87, 87: H88, 88: H89, 89: H90, 96: H97, 97: H98, 98: H99,
    }
    for i, msk in spec.items():
        dom[i] = dom[i] & tk(msk)
    return idx, (H, Y, forced, dom)


def _sweep_until_done(rows17, max_r):
    """Run Tier 0/1 and 4-pass dynamic-saturation sweep (handles index slicing cleanly)."""
    idx0, st = _tier01_filter(rows17, max_r)
    if not idx0.size:
        return idx0
    H, Y, forced, dom = st
    L = H.shape[0]
    ext_m = np.full_like(H, np.uint16(0xF003))
    ext_m[0] = np.uint16(0xFFFF)
    ext_m[-1] = np.uint16(0xFFFF)
    for i in range(6, N_LEN):
        if _KIND[i] < 0:
            dom[i] = dom[i] | ext_m
    req = forced
    nb = lambda a: _nb(a, 0, 0)
    cur_idx = idx0
    for _ in range(4):
        B = H.shape[1]
        z0 = np.zeros_like(H)
        al = np.ones(B, dtype=bool)
        a = b = c = e = dom[6]
        for i in range(7, N_LEN):
            y = dom[i]
            l = ((a | c | e) >> np.uint16(1)) & y
            r = ((b | c | e) << np.uint16(1)) & y
            u = z0.copy()
            u[:-1] = (a | b | c)[1:] & y[:-1]
            dn = z0.copy()
            dn[1:] = (a | b | e)[:-1] & y[1:]
            heat = l | r | u | dn | ((a | b | c | e) & ext_m & y)
            dom[i] = heat
            if _KIND[i] >= 0:
                al &= _any(heat)
            w = heat & ext_m
            a, b, c, e = l | w, r | w, u | w, dn | w
        if not al.any():
            return np.empty(0, dtype=np.int32)
        a = b = c = e = dom[N_LEN - 1]
        for i in range(N_LEN - 2, 5, -1):
            y = dom[i]
            l = ((a | c | e) >> np.uint16(1)) & y
            r = ((b | c | e) << np.uint16(1)) & y
            u = z0.copy()
            u[:-1] = (a | b | c)[1:] & y[:-1]
            dn = z0.copy()
            dn[1:] = (a | b | e)[:-1] & y[1:]
            heat = l | r | u | dn | ((a | b | c | e) & ext_m & y)
            dom[i] = heat
            if _KIND[i] >= 0:
                al &= _any(heat)
            w = heat & ext_m
            a, b, c, e = l | w, r | w, u | w, dn | w
        if not al.any():
            return np.empty(0, dtype=np.int32)
        nf = _union([dom[i] for i in N_E_IDX])
        ne = _union([dom[i] for i in N_O_IDX])
        qf = _union([dom[i] for i in Q_E_IDX])
        qe = _union([dom[i] for i in Q_O_IDX])
        ruo = _union([dom[i] for i in R_E_IDX]) | nf
        rue = _union([dom[i] for i in R_O_IDX]) | ne
        cnf, cne, cqf, cqe, cruo, crue = _c16(nf), _c16(ne), _c16(qf), _c16(qe), _c16(ruo), _c16(rue)
        al &= (cnf >= 10) & (cne >= 8) & (cqf >= 4) & (cqe >= 5) & (cruo >= 15) & (crue >= 13)
        if not al.any():
            return np.empty(0, dtype=np.int32)
        mustQ = (qf & np.where((cqf == 4)[None, :], np.uint16(0xFFFF), np.uint16(0))) | (
            qe & np.where((cqe == 5)[None, :], np.uint16(0xFFFF), np.uint16(0))
        )
        mustN = (
            (nf & np.where((cnf == 10)[None, :], np.uint16(0xFFFF), np.uint16(0)))
            | (ne & np.where((cne == 8)[None, :], np.uint16(0xFFFF), np.uint16(0)))
            | (H & nb(mustQ & ~Y))
        )
        notU = (
            mustN
            | (ruo & np.where((cruo == 15)[None, :], np.uint16(0xFFFF), np.uint16(0)))
            | (rue & np.where((crue == 13)[None, :], np.uint16(0xFFFF), np.uint16(0)))
        )
        req = req | mustQ
        not_q, not_n, not_u = (~mustQ).astype(np.uint16), (~mustN).astype(np.uint16), (~notU).astype(np.uint16)
        for i in range(6, N_LEN):
            kd = _KIND[i]
            if kd < 0:
                dom[i] = dom[i] & not_q
            elif kd == 0:
                dom[i] = dom[i] & not_u
            elif kd == 3:
                dom[i] = dom[i] & not_n
        req_all = H | req
        used = z0.copy()
        multi = z0.copy()
        fixed = z0.copy()
        for i in MARKED_IDX:
            dm = dom[i]
            ca = _c16(dm)
            al &= ca > 0
            one = (ca == 1)[None, :]
            al &= ~_any(dm & np.where(one, fixed, np.uint16(0)))
            fixed |= np.where(one, dm, np.uint16(0))
            multi |= dm & used
            used |= dm
        al &= ~_any(req_all & ~used)
        if not al.any():
            return np.empty(0, dtype=np.int32)
        only = req_all & ~multi
        for i in MARKED_IDX:
            dm = dom[i]
            sa = dm & only
            has_s = _any(sa)[None, :]
            al &= (~has_s[0]) | (_c16(sa) == 1)
            dom[i] = np.where(has_s, sa, np.where((_c16(dm) > 1)[None, :], dm & ~fixed, dm))
            al &= _any(dom[i])
        if not al.any():
            return np.empty(0, dtype=np.int32)
        if not al.all():
            kk = np.flatnonzero(al).astype(np.int32)
            cur_idx = cur_idx[kk]
            H, Y, req, ext_m = (np.take(x, kk, axis=1) for x in (H, Y, req, ext_m))
            for i in range(6, N_LEN):
                dom[i] = np.take(dom[i], kk, axis=1)
    return cur_idx


# =============================================================================
# Stage 4: Fast Exact Single-Board SAW Solver (PAD=2 marked + PAD=6 ordinary P)
# =============================================================================
def exact_solve_board(rows_list, fixed_q_rows=None):
    """Exact verification of a single board (width <= 10, height <= 16).
    Returns valid 99-step move string iff a 100-bead SAW exists on this H-core."""
    h = len(rows_list)
    PAD = 2
    S = 10 + 2 * PAD  # 14
    HT = h + 2 * PAD  # <= 20 (fits 280 bits!)
    ALL = (1 << (S * HT)) - 1
    H_bit = sum(int(rm) << ((r + PAD) * S + PAD) for r, rm in enumerate(rows_list))
    assert H_bit.bit_count() == N_H
    er = sum(1 << c for c in range(S) if (c & 1) == 0)
    or_ = sum(1 << c for c in range(S) if (c & 1) == 1)
    E0 = sum((er if (r & 1) == 0 else or_) << (r * S) for r in range(HT))
    if (H_bit & E0).bit_count() == 27:
        E0 ^= ALL
    O0 = ALL ^ E0
    no_l = sum(((1 << S) - 2) << (r * S) for r in range(HT))
    no_r = sum(((1 << (S - 1)) - 1) << (r * S) for r in range(HT))
    ext_b = ALL ^ sum((((1 << 10) - 1) << PAD) << ((r + PAD) * S) for r in range(h))

    def nb(m):
        return ((m & no_l) >> 1) | ((m & no_r) << 1) | (m >> S) | (m << S)

    def deg(m):
        a, b, c, d = (m & no_l) >> 1, (m & no_r) << 1, m >> S, m << S
        ab, cd = a & b, c & d
        AB, CD = a | b, c | d
        return ab | cd | (AB & CD), (ab & CD) | (cd & AB), ab & cd

    d2, d3, d4 = deg(H_bit)
    X, I = d2 & ~H_bit, d4 & H_bit
    B = H_bit & ~I
    R = B & d3
    _, tr, qd = deg(R)
    tr &= ~H_bit
    qd &= ~H_bit
    sa, sb = 13 - (I & E0).bit_count(), 14 - (I & O0).bit_count()
    da = sa - (tr & O0).bit_count() - (qd & O0).bit_count()
    db = sb - (tr & E0).bit_count() - (qd & E0).bit_count()
    if da < 0 or db < 0:
        return None
    xa, xb = (X & E0).bit_count(), (X & O0).bit_count()
    if xa < 4 or xb < 5:
        return None
    conf = deg(X & ~d3)[0] & H_bit
    if (conf & E0).bit_count() > 2 * (xb - 5) or (conf & O0).bit_count() > 2 * (xa - 4):
        return None
    sat = (O0 if da == 0 else 0) | (E0 if db == 0 else 0)
    comp = X & deg(R)[0] & sat
    forced_base = comp | ((X & E0) if xa == 4 else 0) | ((X & O0) if xb == 5 else 0)
    xe_bits = [b for b in range(S * HT) if (X & E0 & ~forced_base) & (1 << b)]
    xo_bits = [b for b in range(S * HT) if (X & O0 & ~forced_base) & (1 << b)]
    need_e, need_o = 4 - (forced_base & E0).bit_count(), 5 - (forced_base & O0).bit_count()
    if need_e < 0 or need_o < 0 or need_e > len(xe_bits) or need_o > len(xo_bits):
        return None
    GAPS = ((9, 15, 5), (26, 31, 4), (32, 35, 2), (64, 76, 11), (82, 85, 2), (89, 96, 6))

    def ac_pin(dom, req_all):
        for _ in range(5):
            # Forward/backward with exact pair + exterior wild stay
            changed = False
            for i in range(7, N_LEN):
                old = dom[i]
                if _KIND[i] < 0:
                    dom[i] &= nb(dom[i - 1]) | (dom[i - 1] & ext_b)
                elif i < N_LEN - 1:
                    dom[i] &= nb(dom[i - 1]) & nb(dom[i + 1]) & deg(dom[i - 1] | dom[i + 1])[0]
                else:
                    dom[i] &= nb(dom[i - 1])
                if not dom[i]:
                    return False
                if dom[i] != old:
                    changed = True
            for i in range(N_LEN - 2, 5, -1):
                old = dom[i]
                if _KIND[i] < 0:
                    dom[i] &= nb(dom[i + 1]) | (dom[i + 1] & ext_b)
                elif i > 6:
                    dom[i] &= nb(dom[i - 1]) & nb(dom[i + 1]) & deg(dom[i - 1] | dom[i + 1])[0]
                else:
                    dom[i] &= nb(dom[i + 1])
                if not dom[i]:
                    return False
                if dom[i] != old:
                    changed = True
            # Role saturation + pinning
            nf = ne = qf = qe = rf = re = 0
            for i in N_E_IDX: nf |= dom[i]
            for i in N_O_IDX: ne |= dom[i]
            for i in Q_E_IDX: qf |= dom[i]
            for i in Q_O_IDX: qe |= dom[i]
            for i in R_E_IDX: rf |= dom[i]
            for i in R_O_IDX: re |= dom[i]
            ruo, rue = rf | nf, re | ne
            if nf.bit_count() < 10 or ne.bit_count() < 8 or qf.bit_count() < 4 or qe.bit_count() < 5 or ruo.bit_count() < 15 or rue.bit_count() < 13:
                return False
            mq = (qf if qf.bit_count() == 4 else 0) | (qe if qe.bit_count() == 5 else 0)
            mn = (nf if nf.bit_count() == 10 else 0) | (ne if ne.bit_count() == 8 else 0) | (H_bit & nb(mq & ~d3))
            nu = mn | (ruo if ruo.bit_count() == 15 else 0) | (rue if rue.bit_count() == 13 else 0)
            for i in range(6, N_LEN):
                kd = _KIND[i]
                old = dom[i]
                if kd < 0: dom[i] &= ~mq
                elif kd == 0: dom[i] &= ~nu
                elif kd == 3: dom[i] &= ~mn
                if dom[i] != old: changed = True
            used = multi = fixed = 0
            for i in MARKED_IDX:
                a = dom[i]
                if not a: return False
                if (a & (a - 1)) == 0:
                    if a & fixed: return False
                    fixed |= a
                multi |= a & used
                used |= a
            if req_all & ~used:
                return False
            only = req_all & ~multi
            for i in MARKED_IDX:
                a = dom[i]
                s_a = a & only
                if s_a:
                    if s_a & (s_a - 1): return False
                    if dom[i] != s_a: dom[i] = s_a; changed = True
                elif (a & (a - 1)) and (a & fixed):
                    dom[i] = a & ~fixed
                    if not dom[i]: return False
                    changed = True
            if not changed:
                break
        return True

    def verify_full_walk(placed_small):
        # Expand coordinates to PAD=6 so ordinary P runs can take arbitrary exterior excursions
        P6 = 6
        S6 = 10 + 2 * P6
        H6 = h + 2 * P6
        n6l = sum(((1 << S6) - 2) << (r * S6) for r in range(H6))
        n6r = sum(((1 << (S6 - 1)) - 1) << (r * S6) for r in range(H6))
        nb6 = lambda m: ((m & n6l) >> 1) | ((m & n6r) << 1) | (m >> S6) | (m << S6)
        conv = lambda idx: ((idx // S - PAD + P6) * S6 + (idx % S - PAD + P6))
        placed = {i: conv(p) for i, p in placed_small.items()}
        obs = 0
        for p in placed.values():
            obs |= 1 << p
        assert obs.bit_count() == 64
        gaps = [(32, 35, 2), (82, 85, 2), (26, 31, 4), (9, 15, 5), (89, 96, 6), (64, 76, 11)]
        full = dict(placed)

        def dfs_gap(gi, pos_c, rem, tgt, used):
            if rem == 0:
                if nb6(1 << pos_c) & (1 << tgt):
                    return fill_g(gi + 1, used)
                return None
            rc, cc = divmod(pos_c, S6)
            rt, ct = divmod(tgt, S6)
            if abs(rc - rt) + abs(cc - ct) > rem + 1:
                return None
            nbrs = nb6(1 << pos_c) & ~(obs | used)
            while nbrs:
                lsb = nbrs & -nbrs
                nbrs ^= lsb
                nxt = lsb.bit_length() - 1
                full[gaps[gi][0] + (gaps[gi][2] - rem + 1)] = nxt
                res = dfs_gap(gi, nxt, rem - 1, tgt, used | lsb)
                if res is not None:
                    return res
            return None

        def fill_g(gi, used):
            if gi == len(gaps):
                def dfs_pre(idx_p, pos_c, u):
                    if idx_p < 0:
                        return full
                    nbrs = nb6(1 << pos_c) & ~(obs | u)
                    while nbrs:
                        lsb = nbrs & -nbrs
                        nbrs ^= lsb
                        nxt = lsb.bit_length() - 1
                        full[idx_p] = nxt
                        res = dfs_pre(idx_p - 1, nxt, u | lsb)
                        if res is not None:
                            return res
                    return None
                return dfs_pre(5, full[6], used)
            a_i, b_i, gl = gaps[gi]
            return dfs_gap(gi, full[a_i], gl, full[b_i], used)

        res = fill_g(0, 0)
        if res is None:
            return None
        mv = []
        for i in range(N_LEN - 1):
            r1, c1 = divmod(res[i], S6)
            r2, c2 = divmod(res[i + 1], S6)
            mv.append("R" if c2 == c1 + 1 else "L" if c2 == c1 - 1 else "U" if r2 == r1 + 1 else "D")
        return "".join(mv)

    def try_Q(Q_sel):
        if deg(Q_sel & ~d3)[0] & H_bit:
            return None
        mustN = H_bit & nb(Q_sel & ~d3)
        toN = H_bit & nb(Q_sel)
        free = ALL & ~(H_bit | Q_sel)
        plow = free & ~(sat & nb(R))
        u_m = toN & ~d3 & nb(plow & nb(free))
        n_m = toN & (R | nb(Q_sel & ~comp))
        p_m = B & ~mustN & nb(free & nb(free)) & (d3 | nb(plow & nb(free)))
        pl_m = I | (B & ~mustN & ((E0 if sa > 0 else 0) | (O0 if sb > 0 else 0)))
        u_arr = (pl_m, Q_sel, n_m, p_m, u_m)
        dom = [0] * N_LEN
        for i in range(6, N_LEN):
            kd = _KIND[i]
            dom[i] = ((free | ext_b) if kd < 0 else u_arr[kd]) & ((E0 if (i & 1) == 0 else O0) | (ext_b if kd < 0 else 0))
        dom[99] &= O0 if sb > 0 else I
        req_all = H_bit | Q_sel

        def dfs(d_cur):
            if not ac_pin(d_cur, req_all):
                return None
            placed = {}
            best_i, best_sz = -1, 999
            for i in MARKED_IDX:
                m = d_cur[i]
                if (m & (m - 1)) == 0:
                    placed[i] = m.bit_length() - 1
                else:
                    sz = m.bit_count()
                    if sz < best_sz:
                        best_sz, best_i = sz, i
            for a_i, b_i, gl in GAPS:
                if a_i in placed and b_i in placed:
                    pa, pb = placed[a_i], placed[b_i]
                    dist = abs(pa // S - pb // S) + abs(pa % S - pb % S)
                    if dist > gl + 1 or ((dist ^ (gl + 1)) & 1):
                        return None
            if best_i < 0:
                return verify_full_walk(placed)
            m = d_cur[best_i]
            while m:
                lsb = m & -m
                m ^= lsb
                nd = d_cur.copy()
                nd[best_i] = lsb
                res = dfs(nd)
                if res is not None:
                    return res
            return None

        return dfs(dom)

    if fixed_q_rows is not None:
        Q_sel = sum(int(qm) << ((r + PAD) * S + PAD) for r, qm in enumerate(fixed_q_rows))
        return try_Q(Q_sel)
    for ce in itertools.combinations(xe_bits, need_e):
        me = forced_base | sum(1 << b for b in ce)
        for co in itertools.combinations(xo_bits, need_o):
            sol = try_Q(me | sum(1 << b for b in co))
            if sol is not None:
                return sol
    return None


# =============================================================================
# Seam Matching, Hist, and Bucket Driver
# =============================================================================
# =============================================================================
# Stage 3 (Fast flat3x uint64): stride=12, 5 rows/word, 3 words (htot <= 13)
# =============================================================================
_M60 = np.uint64((1 << 60) - 1)
_C12 = np.uint64(0xFFF)
_NL3 = np.uint64(sum(0xFFE << (12 * r) for r in range(5)))
_NR3 = np.uint64(sum(0x7FF << (12 * r) for r in range(5)))
_P0_5 = np.uint64(sum((0x555 if (r & 1) == 0 else 0xAAA) << (12 * r) for r in range(5)))
_P1_5 = np.uint64(_M60 ^ _P0_5)
_EP3 = (_P0_5, _P1_5, _P0_5)
_OP3 = (_P1_5, _P0_5, _P1_5)
_U1 = np.uint64(1)
_U12 = np.uint64(12)
_U48 = np.uint64(48)
_ALL64 = np.uint64(0xFFFFFFFFFFFFFFFF)
_Z64 = np.uint64(0)

_BOX_TAB = np.zeros((14, 3), dtype=np.uint64)
_EXT_TAB = np.zeros((14, 3), dtype=np.uint64)
for _hh in range(1, 14):
    _bv = 0
    _ev = 0xFFF  # row 0 top collar
    for _rr in range(1, _hh + 1):
        _bv |= 0x7FE << (12 * _rr)
        _ev |= 0x801 << (12 * _rr)
    _ev |= 0xFFF << (12 * (_hh + 1))
    for _ww in range(3):
        _BOX_TAB[_hh, _ww] = np.uint64((_bv >> (60 * _ww)) & ((1 << 60) - 1))
        _EXT_TAB[_hh, _ww] = np.uint64((_ev >> (60 * _ww)) & ((1 << 60) - 1))


def _nb3(a0, a1, a2):
    return (
        ((a0 & _NL3) >> _U1) | ((a0 & _NR3) << _U1) | (a0 >> _U12) | ((a1 & _C12) << _U48) | ((a0 << _U12) & _M60),
        ((a1 & _NL3) >> _U1) | ((a1 & _NR3) << _U1) | (a1 >> _U12) | ((a2 & _C12) << _U48) | ((a1 << _U12) & _M60) | (a0 >> _U48),
        ((a2 & _NL3) >> _U1) | ((a2 & _NR3) << _U1) | (a2 >> _U12) | ((a2 << _U12) & _M60) | (a1 >> _U48),
    )


def _nb3_f(a, ex):
    n = _nb3(a[0], a[1], a[2])
    return (n[0] | (a[0] & ex[0]), n[1] | (a[1] & ex[1]), n[2] | (a[2] & ex[2]))


def _deg1_3(a, u, d):
    l = (a & _NL3) >> _U1
    r = (a & _NR3) << _U1
    lr, ud = l & r, u & d
    LR, UD = l | r, u | d
    return lr | ud | (LR & UD), (lr & UD) | (ud & LR), lr & ud


def _deg3(a):
    a0, a1, a2 = a
    x0 = _deg1_3(a0, (a0 >> _U12) | ((a1 & _C12) << _U48), (a0 << _U12) & _M60)
    x1 = _deg1_3(a1, (a1 >> _U12) | ((a2 & _C12) << _U48), ((a1 << _U12) & _M60) | (a0 >> _U48))
    x2 = _deg1_3(a2, a2 >> _U12, ((a2 << _U12) & _M60) | (a1 >> _U48))
    return (x0[0], x1[0], x2[0]), (x0[1], x1[1], x2[1]), (x0[2], x1[2], x2[2])


def _two1_3(a, u, d):
    l = (a & _NL3) >> _U1
    r = (a & _NR3) << _U1
    return (l & r) | (u & d) | ((l | r) & (u | d))


def _two3(a):
    a0, a1, a2 = a
    return (
        _two1_3(a0, (a0 >> _U12) | ((a1 & _C12) << _U48), (a0 << _U12) & _M60),
        _two1_3(a1, (a1 >> _U12) | ((a2 & _C12) << _U48), ((a1 << _U12) & _M60) | (a0 >> _U48)),
        _two1_3(a2, a2 >> _U12, ((a2 << _U12) & _M60) | (a1 >> _U48)),
    )


def _and3(a, b): return (a[0] & b[0], a[1] & b[1], a[2] & b[2])
def _or3(a, b): return (a[0] | b[0], a[1] | b[1], a[2] | b[2])
def _andn3(a, b): return (a[0] & ~b[0], a[1] & ~b[1], a[2] & ~b[2])
def _pc3(a): return (pc(a[0]) + pc(a[1]) + pc(a[2])).astype(np.int16)
def _any3(a): return (a[0] | a[1] | a[2]) != 0
def _tk3(a, k): return (a[0][k], a[1][k], a[2][k])
def _msk3(a, cond_u64): return (a[0] & cond_u64, a[1] & cond_u64, a[2] & cond_u64)
def _pair3(a, b): return _and3(_and3(_nb3(*a), _nb3(*b)), _two3(_or3(a, b)))
def _union3(lst):
    r0, r1, r2 = lst[0]
    for a0, a1, a2 in lst[1:]:
        r0 = r0 | a0
        r1 = r1 | a1
        r2 = r2 | a2
    return (r0, r1, r2)


def _rows17_to_flat3(rows17, hn):
    B = rows17.shape[1]
    h0 = np.zeros(B, dtype=np.uint64)
    h1 = np.zeros(B, dtype=np.uint64)
    h2 = np.zeros(B, dtype=np.uint64)
    mr = int(hn.max())
    for r in range(min(mr, 4)):
        h0 |= rows17[r].astype(np.uint64) << np.uint64(12 * (r + 1) + 1)
    for r in range(4, min(mr, 9)):
        h1 |= rows17[r].astype(np.uint64) << np.uint64(12 * (r - 4) + 1)
    for r in range(9, min(mr, 13)):
        h2 |= rows17[r].astype(np.uint64) << np.uint64(12 * (r - 9) + 1)
    bx = (_BOX_TAB[hn, 0], _BOX_TAB[hn, 1], _BOX_TAB[hn, 2])
    ex = (_EXT_TAB[hn, 0], _EXT_TAB[hn, 1], _EXT_TAB[hn, 2])
    return (h0, h1, h2), bx, ex


def _flat3_to_rows(h0, h1, h2, h):
    val = int(h0) | (int(h1) << 60) | (int(h2) << 120)
    return [(val >> (12 * (r + 1) + 1)) & 0x3FF for r in range(h)]


def _sweep_dom_flat3(H, Y, req, ex, dom, idx_arr, passes=4, check_deg2=True):
    """Fast 1-dir nb pre-pass + 4-dir non-reversing walk + role saturation + pinning + optional Q deg2."""
    al = np.ones(len(idx_arr), dtype=bool)
    for i in range(7, N_LEN):
        ht = _and3(dom[i], _nb3_f(dom[i - 1], ex))
        dom[i] = ht
        if _KIND[i] >= 0:
            al &= (ht[0] | ht[1] | ht[2]) != 0
    if not al.any():
        return np.empty(0, dtype=np.int32)
    for i in range(N_LEN - 2, 5, -1):
        ht = _and3(dom[i], _nb3_f(dom[i + 1], ex))
        dom[i] = ht
        if _KIND[i] >= 0:
            al &= (ht[0] | ht[1] | ht[2]) != 0
    if not al.any():
        return np.empty(0, dtype=np.int32)
    if not al.all():
        kk = np.flatnonzero(al).astype(np.int32)
        idx_arr = idx_arr[kk]
        H, Y, req, ex = _tk3(H, kk), _tk3(Y, kk), _tk3(req, kk), _tk3(ex, kk)
        for i in range(6, N_LEN):
            dom[i] = _tk3(dom[i], kk)
    al_g = np.ones(len(idx_arr), dtype=bool)
    for _p in range(passes):
        # Forward
        a = b = c = e = dom[6]
        al = al_g
        for i in range(7, N_LEN):
            y = dom[i]
            ace0, ace1, ace2 = a[0] | c[0] | e[0], a[1] | c[1] | e[1], a[2] | c[2] | e[2]
            bce0, bce1, bce2 = b[0] | c[0] | e[0], b[1] | c[1] | e[1], b[2] | c[2] | e[2]
            abc0, abc1, abc2 = a[0] | b[0] | c[0], a[1] | b[1] | c[1], a[2] | b[2] | c[2]
            abe0, abe1, abe2 = a[0] | b[0] | e[0], a[1] | b[1] | e[1], a[2] | b[2] | e[2]
            l0 = ((ace0 & _NL3) >> _U1) & y[0]
            l1 = ((ace1 & _NL3) >> _U1) & y[1]
            l2 = ((ace2 & _NL3) >> _U1) & y[2]
            r0 = ((bce0 & _NR3) << _U1) & y[0]
            r1 = ((bce1 & _NR3) << _U1) & y[1]
            r2 = ((bce2 & _NR3) << _U1) & y[2]
            u0 = ((abc0 >> _U12) | ((abc1 & _C12) << _U48)) & y[0]
            u1 = ((abc1 >> _U12) | ((abc2 & _C12) << _U48)) & y[1]
            u2 = (abc2 >> _U12) & y[2]
            d0 = ((abe0 << _U12) & _M60) & y[0]
            d1 = (((abe1 << _U12) & _M60) | (abe0 >> _U48)) & y[1]
            d2 = (((abe2 << _U12) & _M60) | (abe1 >> _U48)) & y[2]
            ht0 = l0 | r0 | u0 | d0 | ((ace0 | b[0]) & ex[0] & y[0])
            ht1 = l1 | r1 | u1 | d1 | ((ace1 | b[1]) & ex[1] & y[1])
            ht2 = l2 | r2 | u2 | d2 | ((ace2 | b[2]) & ex[2] & y[2])
            dom[i] = (ht0, ht1, ht2)
            if _KIND[i] >= 0:
                al &= (ht0 | ht1 | ht2) != 0
            w0, w1, w2 = ht0 & ex[0], ht1 & ex[1], ht2 & ex[2]
            a = (l0 | w0, l1 | w1, l2 | w2)
            b = (r0 | w0, r1 | w1, r2 | w2)
            c = (u0 | w0, u1 | w1, u2 | w2)
            e = (d0 | w0, d1 | w1, d2 | w2)
        if not al.any():
            return np.empty(0, dtype=np.int32)
        if int(al.sum()) * 4 < len(al) * 3:
            kk = np.flatnonzero(al).astype(np.int32)
            idx_arr = idx_arr[kk]
            H, Y, req, ex = _tk3(H, kk), _tk3(Y, kk), _tk3(req, kk), _tk3(ex, kk)
            for i in range(6, N_LEN):
                dom[i] = _tk3(dom[i], kk)
            al = np.ones(len(idx_arr), dtype=bool)
        al_g = al
        # Backward
        a = b = c = e = dom[N_LEN - 1]
        al = al_g
        for i in range(N_LEN - 2, 5, -1):
            y = dom[i]
            ace0, ace1, ace2 = a[0] | c[0] | e[0], a[1] | c[1] | e[1], a[2] | c[2] | e[2]
            bce0, bce1, bce2 = b[0] | c[0] | e[0], b[1] | c[1] | e[1], b[2] | c[2] | e[2]
            abc0, abc1, abc2 = a[0] | b[0] | c[0], a[1] | b[1] | c[1], a[2] | b[2] | c[2]
            abe0, abe1, abe2 = a[0] | b[0] | e[0], a[1] | b[1] | e[1], a[2] | b[2] | e[2]
            l0 = ((ace0 & _NL3) >> _U1) & y[0]
            l1 = ((ace1 & _NL3) >> _U1) & y[1]
            l2 = ((ace2 & _NL3) >> _U1) & y[2]
            r0 = ((bce0 & _NR3) << _U1) & y[0]
            r1 = ((bce1 & _NR3) << _U1) & y[1]
            r2 = ((bce2 & _NR3) << _U1) & y[2]
            u0 = ((abc0 >> _U12) | ((abc1 & _C12) << _U48)) & y[0]
            u1 = ((abc1 >> _U12) | ((abc2 & _C12) << _U48)) & y[1]
            u2 = (abc2 >> _U12) & y[2]
            d0 = ((abe0 << _U12) & _M60) & y[0]
            d1 = (((abe1 << _U12) & _M60) | (abe0 >> _U48)) & y[1]
            d2 = (((abe2 << _U12) & _M60) | (abe1 >> _U48)) & y[2]
            ht0 = l0 | r0 | u0 | d0 | ((ace0 | b[0]) & ex[0] & y[0])
            ht1 = l1 | r1 | u1 | d1 | ((ace1 | b[1]) & ex[1] & y[1])
            ht2 = l2 | r2 | u2 | d2 | ((ace2 | b[2]) & ex[2] & y[2])
            dom[i] = (ht0, ht1, ht2)
            if _KIND[i] >= 0:
                al &= (ht0 | ht1 | ht2) != 0
            w0, w1, w2 = ht0 & ex[0], ht1 & ex[1], ht2 & ex[2]
            a = (l0 | w0, l1 | w1, l2 | w2)
            b = (r0 | w0, r1 | w1, r2 | w2)
            c = (u0 | w0, u1 | w1, u2 | w2)
            e = (d0 | w0, d1 | w1, d2 | w2)
        if not al.any():
            return np.empty(0, dtype=np.int32)
        if int(al.sum()) * 4 < len(al) * 3:
            kk = np.flatnonzero(al).astype(np.int32)
            idx_arr = idx_arr[kk]
            H, Y, req, ex = _tk3(H, kk), _tk3(Y, kk), _tk3(req, kk), _tk3(ex, kk)
            for i in range(6, N_LEN):
                dom[i] = _tk3(dom[i], kk)
            al = np.ones(len(idx_arr), dtype=bool)
        al_g = al
        # Role saturation
        nf = _union3([dom[i] for i in N_E_IDX])
        ne = _union3([dom[i] for i in N_O_IDX])
        qf = _union3([dom[i] for i in Q_E_IDX])
        qe = _union3([dom[i] for i in Q_O_IDX])
        ruo = _or3(_union3([dom[i] for i in R_E_IDX]), nf)
        rue = _or3(_union3([dom[i] for i in R_O_IDX]), ne)
        cnf, cne, cqf, cqe, cruo, crue = _pc3(nf), _pc3(ne), _pc3(qf), _pc3(qe), _pc3(ruo), _pc3(rue)
        al = al_g & (cnf >= 10) & (cne >= 8) & (cqf >= 4) & (cqe >= 5) & (cruo >= 15) & (crue >= 13)
        if not al.any():
            return np.empty(0, dtype=np.int32)
        mq_e = np.where(cqf == 4, _ALL64, _Z64)
        mq_o = np.where(cqe == 5, _ALL64, _Z64)
        mn_e = np.where(cnf == 10, _ALL64, _Z64)
        mn_o = np.where(cne == 8, _ALL64, _Z64)
        nu_e = np.where(cruo == 15, _ALL64, _Z64)
        nu_o = np.where(crue == 13, _ALL64, _Z64)
        mustQ = _or3(_msk3(qf, mq_e), _msk3(qe, mq_o))
        mustQ2 = _andn3(mustQ, Y)
        mustN = _or3(_or3(_msk3(nf, mn_e), _msk3(ne, mn_o)), _and3(H, _nb3(*mustQ2)))
        notU = _or3(_or3(mustN, _msk3(ruo, nu_e)), _msk3(rue, nu_o))
        req = _or3(req, mustQ)
        if check_deg2:
            al &= ~_any3(_and3(H, _two3(_andn3(req, Y))))
            if not al.any():
                return np.empty(0, dtype=np.int32)
        for i in range(6, N_LEN):
            kd = _KIND[i]
            if kd < 0:
                dom[i] = _andn3(dom[i], mustQ)
            elif kd == 0:
                dom[i] = _andn3(dom[i], notU)
            elif kd == 3:
                dom[i] = _andn3(dom[i], mustN)
        # All-different single-site pinning & coverage on H | req
        req_all = _or3(H, req)
        z = np.zeros(len(idx_arr), dtype=np.uint64)
        u0 = u1 = u2 = m0 = m1 = m2 = f0 = f1 = f2 = z
        for i in MARKED_IDX:
            d0, d1, d2 = dom[i]
            ca = pc(d0) + pc(d1) + pc(d2)
            al &= ca > 0
            one = np.where(ca == 1, _ALL64, _Z64)
            od0, od1, od2 = d0 & one, d1 & one, d2 & one
            al &= ((od0 & f0) | (od1 & f1) | (od2 & f2)) == 0
            f0 = f0 | od0; f1 = f1 | od1; f2 = f2 | od2
            m0 = m0 | (d0 & u0); m1 = m1 | (d1 & u1); m2 = m2 | (d2 & u2)
            u0 = u0 | d0; u1 = u1 | d1; u2 = u2 | d2
        al &= (((req_all[0] & ~u0) | (req_all[1] & ~u1) | (req_all[2] & ~u2)) == 0)
        if not al.any():
            return np.empty(0, dtype=np.int32)
        on0, on1, on2 = req_all[0] & ~m0, req_all[1] & ~m1, req_all[2] & ~m2
        for i in MARKED_IDX:
            d0, d1, d2 = dom[i]
            sa0, sa1, sa2 = d0 & on0, d1 & on1, d2 & on2
            hs = (sa0 | sa1 | sa2) != 0
            csa = pc(sa0) + pc(sa1) + pc(sa2)
            al &= (~hs) | (csa == 1)
            ca = pc(d0) + pc(d1) + pc(d2)
            hsm = np.where(hs, _ALL64, _Z64)
            gt1 = np.where(ca > 1, _ALL64, _Z64)
            nd0 = (sa0 & hsm) | (((d0 & ~f0 & gt1) | (d0 & ~gt1)) & ~hsm)
            nd1 = (sa1 & hsm) | (((d1 & ~f1 & gt1) | (d1 & ~gt1)) & ~hsm)
            nd2 = (sa2 & hsm) | (((d2 & ~f2 & gt1) | (d2 & ~gt1)) & ~hsm)
            dom[i] = (nd0, nd1, nd2)
            al &= (nd0 | nd1 | nd2) != 0
        if not al.any():
            return np.empty(0, dtype=np.int32)
        if int(al.sum()) * 4 < len(al) * 3:
            kk = np.flatnonzero(al).astype(np.int32)
            idx_arr = idx_arr[kk]
            H, Y, req, ex = _tk3(H, kk), _tk3(Y, kk), _tk3(req, kk), _tk3(ex, kk)
            for i in range(6, N_LEN):
                dom[i] = _tk3(dom[i], kk)
            al = np.ones(len(idx_arr), dtype=bool)
        al_g = al
    return idx_arr[al_g]


def _filter_sweep_flat3(rows17, hn):
    """Fast flat3x Tier-0/1 + 4-pass dynamic-saturation sweep. Returns surviving indices."""
    B = rows17.shape[1]
    if B == 0:
        return np.empty(0, dtype=np.int32)
    H, bx, ex = _rows17_to_flat3(rows17, hn)
    is_e = np.where(_pc3(_and3(H, _EP3)) == 28, _ALL64, _Z64)
    E = ((_EP3[0] & is_e) | (_OP3[0] & ~is_e), (_EP3[1] & is_e) | (_OP3[1] & ~is_e), (_EP3[2] & is_e) | (_OP3[2] & ~is_e))
    O = (~E[0] & _M60, ~E[1] & _M60, ~E[2] & _M60)
    nb = lambda a: _nb3(*a)
    nb_f = lambda a: _nb3_f(a, ex)
    pair = _pair3

    d2, Y, d4 = _deg3(H)
    X = _andn3(d2, H)
    I = _and3(d4, H)
    Bm = _andn3(H, I)
    R = _and3(Bm, Y)
    _, tr, qd = _deg3(R)
    tr, qd = _andn3(tr, H), _andn3(qd, H)
    sa = (13 - _pc3(_and3(I, E))).astype(np.int16)
    sb = (14 - _pc3(_and3(I, O))).astype(np.int16)
    da = (sa - _pc3(_and3(tr, O)) - _pc3(_and3(qd, O))).astype(np.int16)
    db = (sb - _pc3(_and3(tr, E)) - _pc3(_and3(qd, E))).astype(np.int16)
    xa, xb = _pc3(_and3(X, E)), _pc3(_and3(X, O))
    F = _andn3(X, Y)
    conf = _and3(_two3(F), H)
    ok = (da >= 0) & (db >= 0) & (xa >= 4) & (xb >= 5) & (_pc3(_and3(conf, E)) <= 2 * (xb - 5)) & (_pc3(_and3(conf, O)) <= 2 * (xa - 4))
    sat = _or3(_msk3(O, np.where(da == 0, _ALL64, _Z64)), _msk3(E, np.where(db == 0, _ALL64, _Z64)))
    Nm = _or3(_and3(R, nb(X)), _and3(Bm, nb(_andn3(X, _and3(sat, _two3(R))))))
    na, nbc = _pc3(_and3(Nm, E)), _pc3(_and3(Nm, O))
    ok &= (na >= 10) & (nbc >= 8)
    idx = np.flatnonzero(ok).astype(np.int32)
    if not idx.size:
        return idx
    H, bx, ex, E, O, X, Y, I, Bm, R, sat, Nm = (_tk3(a, idx) for a in (H, bx, ex, E, O, X, Y, I, Bm, R, sat, Nm))
    sa, sb, xa, xb, na, nbc = (a[idx] for a in (sa, sb, xa, xb, na, nbc))
    forced = _or3(_and3(X, _msk3(E, np.where(xa == 4, _ALL64, _Z64))), _and3(X, _msk3(O, np.where(xb == 5, _ALL64, _Z64))))
    free = _or3(_andn3(bx, _or3(H, forced)), ex)
    plow = _andn3(free, _and3(sat, nb(R)))
    ordinary = nb_f(free)
    U = _and3(_andn3(Nm, Y), nb_f(_and3(plow, ordinary)))
    ok = (_pc3(_and3(U, E)) >= 2) & _any3(_and3(U, O))
    if not ok.any():
        return np.empty(0, dtype=np.int32)
    k = np.flatnonzero(ok).astype(np.int32)
    idx = idx[k]
    H, ex, E, O, X, Y, I, Bm, Nm, forced, free, plow, ordinary, U = (_tk3(a, k) for a in (H, ex, E, O, X, Y, I, Bm, Nm, forced, free, plow, ordinary, U))
    sa, sb, na, nbc = (a[k] for a in (sa, sb, na, nbc))
    must = _or3(
        _and3(H, nb(_and3(forced, _andn3(X, Y)))),
        _or3(_and3(Nm, _msk3(E, np.where(na == 10, _ALL64, _Z64))), _and3(Nm, _msk3(O, np.where(nbc == 8, _ALL64, _Z64)))),
    )
    P = _and3(_and3(_andn3(Bm, must), nb_f(_and3(free, ordinary))), _or3(Y, nb_f(_and3(plow, ordinary))))
    pl = _or3(I, _and3(_andn3(Bm, must), _or3(_msk3(E, np.where(sa > 0, _ALL64, _Z64)), _msk3(O, np.where(sb > 0, _ALL64, _Z64)))))
    ok = ~_any3(_andn3(H, _or3(pl, _or3(Nm, P))))
    mid = _and3(_and3(pl, E), pair(P, Nm))
    ok &= (_pc3(mid) >= 2) & (_pc3(_and3(mid, I)) >= 2 - sa)
    if not ok.any():
        return np.empty(0, dtype=np.int32)
    k = np.flatnonzero(ok).astype(np.int32)
    idx = idx[k]
    H, ex, E, O, X, Y, I, Bm, Nm, forced, free, plow, U, P, pl, mid = (
        _tk3(a, k) for a in (H, ex, E, O, X, Y, I, Bm, Nm, forced, free, plow, U, P, pl, mid)
    )
    sa = sa[k]
    E0 = _and3(P, nb(mid))
    D, Lr = _and3(Nm, nb(Nm)), _and3(Nm, nb(pl))
    Q = _and3(X, nb(Lr))
    ok = (_pc3(E0) >= 2) & (_pc3(_and3(Q, E)) >= 4) & (_pc3(_and3(Q, O)) >= 4)
    if not ok.any():
        return np.empty(0, dtype=np.int32)
    if not ok.all():
        k = np.flatnonzero(ok).astype(np.int32)
        idx = idx[k]
        H, ex, E, O, X, Y, I, Bm, Nm, forced, free, plow, U, P, pl, mid, E0, D, Lr = (
            _tk3(a, k) for a in (H, ex, E, O, X, Y, I, Bm, Nm, forced, free, plow, U, P, pl, mid, E0, D, Lr)
        )
        sa = sa[k]

    def step_f(cur, steps):
        for _ in range(steps):
            cur = _and3(nb_f(cur), free)
        return nb_f(cur)

    def step_p(cur, steps, msk):
        for _ in range(steps):
            cur = _and3(nb(cur), msk)
        return nb(cur)

    H87 = _and3(X, pair(_and3(Nm, nb(mid)), U))
    H19 = _and3(X, pair(_and3(Nm, nb(mid)), Lr))
    LP = _and3(P, nb(pl))
    H86 = _and3(U, nb(H87))
    H83 = _and3(LP, nb_f(_and3(free, nb_f(_and3(plow, nb(H86))))))
    H98 = _and3(_and3(X, O), pair(U, Lr))
    ok = _any3(H87) & _any3(H19) & _any3(H83) & _any3(H98)
    if not ok.any():
        return np.empty(0, dtype=np.int32)
    if not ok.all():
        k = np.flatnonzero(ok).astype(np.int32)
        idx = idx[k]
        H, ex, E, O, X, Y, I, Bm, Nm, forced, free, plow, U, P, pl, mid, E0, D, Lr, H87, H19, LP, H86, H83, H98 = (
            _tk3(a, k) for a in (H, ex, E, O, X, Y, I, Bm, Nm, forced, free, plow, U, P, pl, mid, E0, D, Lr, H87, H19, LP, H86, H83, H98)
        )
        sa = sa[k]
    H97 = _and3(U, nb(H98))
    H90 = _and3(E0, step_f(H97, 6))
    H89 = _and3(nb(H90), mid)
    H88 = _and3(nb(H89), Nm)
    H87 = _and3(H87, nb(H88))
    H86 = _and3(H86, nb(H87))
    H83 = _and3(H83, nb_f(_and3(free, nb_f(_and3(plow, nb(H86))))))
    NP = _and3(Nm, nb(P))
    H8 = _and3(_and3(X, O), pair(U, NP))
    H9 = _and3(Nm, nb(H8))
    H16 = _and3(nb(_and3(mid, nb(_and3(Nm, nb(H19))))), E0)
    H10 = _and3(_and3(P, nb(H9)), step_f(H16, 5))
    AP = _and3(X, pair(NP, Lr))
    H38 = _and3(AP, O)
    H37 = _and3(NP, nb(H38))
    H36 = _and3(P, nb(H37))
    PP = _and3(P, nb(P))
    H33 = _and3(PP, step_f(H36, 2))
    H32 = _and3(PP, nb(H33))
    H25 = _and3(AP, E)
    H26 = _and3(NP, nb(H25))
    H27 = _and3(_and3(P, nb(H26)), step_f(H32, 4))
    DL = _and3(X, pair(D, Lr))
    DT = _and3(D, nb(DL))
    DZ = _and3(DT, nb(DT))
    H55 = _and3(_and3(DL, E), nb(DZ))
    H58 = _and3(_and3(DL, O), nb(DZ))
    H44 = _and3(_and3(X, O), _two3(Lr))
    H97 = _and3(H97, step_f(H90, 6))
    H98 = _and3(H98, nb(H97))
    H90 = _and3(H90, step_f(H97, 6))
    H86 = _and3(H86, nb_f(_and3(plow, nb_f(_and3(free, nb(H83))))))
    H87 = _and3(H87, nb(H86))
    H88 = _and3(H88, nb(H87))
    H89 = _and3(H89, pair(H88, H90))
    H90 = _and3(H90, nb(H89))
    H88 = _and3(H88, nb(H89))
    H8 = _and3(H8, nb(_and3(H9, nb(H10))))
    H9 = _and3(H9, _and3(nb(H10), nb(H8)))
    H7 = _and3(U, nb(H8))
    H16 = _and3(H16, step_f(H10, 5))
    H17 = _and3(mid, pair(H16, _and3(Nm, nb(H19))))
    H16 = _and3(H16, nb(H17))
    H18 = _and3(_and3(Nm, nb(H17)), nb(H19))
    H19 = _and3(H19, nb(H18))
    H32 = _and3(H32, step_f(H27, 4))
    H33 = _and3(H33, nb(H32))
    H36 = _and3(H36, step_f(H33, 2))
    H37 = _and3(H37, nb(H36))
    H38 = _and3(H38, nb(H37))
    H26 = _and3(H26, nb(H27))
    H25 = _and3(H25, nb(H26))
    H20 = _and3(Lr, nb(H19))
    H24 = _and3(Lr, nb(H25))
    H39 = _and3(Lr, nb(H38))
    H43 = _and3(Lr, nb(H44))
    H54 = _and3(Lr, nb(H55))
    H56 = _and3(DZ, nb(H55))
    H57 = _and3(DZ, nb(H58))
    H59 = _and3(Lr, nb(H58))
    H99 = _and3(Lr, nb(H98))
    lnE = _union3((H20, H24, H54, H18, H88))
    lnO = _union3((H39, H43, H59, H99))
    pE = _union3((H10, H16, H32, H36, H90))
    ok = (
        _any3(H87) & _any3(H19) & _any3(H83) & _any3(H10) & _any3(H27) & _any3(DZ)
        & _any3(H17) & _any3(H89) & _any3(H38) & _any3(H25) & _any3(H7) & _any3(H98)
        & (_pc3(_or3(H17, H89)) >= 2) & (_pc3(_and3(_or3(H17, H89), I)) >= 2 - sa)
        & (_pc3(_union3((H88, H90, H16, H18))) >= 4)
        & (_pc3(_union3((H19, H25, H55, H87))) >= 4) & (_pc3(_union3((H58, H44, H8, H38, H98))) >= 5)
        & (_pc3(pE) >= 5) & (_pc3(_union3((H27, H33, H83))) >= 3)
        & (_pc3(_union3((H7, H97, H9, H37, H83, H33, H27))) >= 7)
        & (_pc3(lnE) >= 5) & (_pc3(lnO) >= 5)
        & (_pc3(_union3((H7, H9, H37, lnO, H57, H97))) >= 10)
        & (_pc3(_union3((lnE, H26, H56, H86))) >= 8)
        & (_pc3(_union3((lnE, H26, H56, H86, pE))) >= 13)
    )
    H20 = _and3(H20, step_p(H24, 3, pl))
    H39 = _and3(H39, step_p(H43, 3, pl))
    ok &= _any3(H20) & _any3(H39)
    if not ok.any():
        return np.empty(0, dtype=np.int32)
    k = np.flatnonzero(ok).astype(np.int32)
    idx = idx[k]
    H, ex, E, O, X, Y, forced, free, Nm, P, U, pl = (_tk3(a, k) for a in (H, ex, E, O, X, Y, forced, free, Nm, P, U, pl))
    uq = (pl, X, Nm, P, U)
    dom = [None] * N_LEN
    for i in range(6, N_LEN):
        kd = _KIND[i]
        if kd < 0:
            dom[i] = _or3(_and3(free, E if (i & 1) == 0 else O), ex)
        else:
            dom[i] = _and3(uq[kd], E if (i & 1) == 0 else O)
    spec = {
        6: H7, 7: H8, 8: H9, 9: H10, 15: H16, 16: H17, 17: H18, 18: H19, 19: H20,
        23: H24, 24: H25, 25: H26, 26: H27, 31: H32, 32: H33, 35: H36, 36: H37, 37: H38,
        38: H39, 42: H43, 43: H44, 44: H43, 53: H54, 54: H55, 55: H56, 56: H57, 57: H58,
        58: H59, 82: H83, 85: H86, 86: H87, 87: H88, 88: H89, 89: H90, 96: H97, 97: H98, 98: H99,
    }
    for i, msk in spec.items():
        dom[i] = _and3(dom[i], _tk3(msk, k))
    return _sweep_dom_flat3(H, Y, forced, ex, dom, idx, passes=4, check_deg2=True)


def _sweep_Q_flat3(H, Q_sel, hn):
    """Vectorized exact try_Q using flat3x: deg2 conflict + role masks + 6-pass 4-dir sweep."""
    B = len(hn)
    if B == 0:
        return np.empty(0, dtype=np.int32)
    bx = (_BOX_TAB[hn, 0], _BOX_TAB[hn, 1], _BOX_TAB[hn, 2])
    ex = (_EXT_TAB[hn, 0], _EXT_TAB[hn, 1], _EXT_TAB[hn, 2])
    is_e = np.where(_pc3(_and3(H, _EP3)) == 28, _ALL64, _Z64)
    E = ((_EP3[0] & is_e) | (_OP3[0] & ~is_e), (_EP3[1] & is_e) | (_OP3[1] & ~is_e), (_EP3[2] & is_e) | (_OP3[2] & ~is_e))
    O = (~E[0] & _M60, ~E[1] & _M60, ~E[2] & _M60)
    nb = lambda a: _nb3(*a)
    nb_f = lambda a: _nb3_f(a, ex)
    _, d3, d4 = _deg3(H)
    ok = ~_any3(_and3(_two3(_andn3(Q_sel, d3)), H))
    idx = np.flatnonzero(ok).astype(np.int32)
    if not idx.size:
        return idx
    H, Q_sel, bx, ex, E, O, d3, d4 = (_tk3(a, idx) for a in (H, Q_sel, bx, ex, E, O, d3, d4))
    I = _and3(d4, H)
    Bm = _andn3(H, I)
    R = _and3(Bm, d3)
    _, tr, qd = _deg3(R)
    tr, qd = _andn3(tr, H), _andn3(qd, H)
    sa = (13 - _pc3(_and3(I, E))).astype(np.int16)
    sb = (14 - _pc3(_and3(I, O))).astype(np.int16)
    da = (sa - _pc3(_and3(tr, O)) - _pc3(_and3(qd, O))).astype(np.int16)
    db = (sb - _pc3(_and3(tr, E)) - _pc3(_and3(qd, E))).astype(np.int16)
    sat = _or3(_msk3(O, np.where(da == 0, _ALL64, _Z64)), _msk3(E, np.where(db == 0, _ALL64, _Z64)))
    comp = _and3(_and3(Q_sel, _two3(R)), sat)
    mustN = _and3(H, nb(_andn3(Q_sel, d3)))
    toN = _and3(H, nb(Q_sel))
    free = _or3(_andn3(bx, _or3(H, Q_sel)), ex)
    plow = _andn3(free, _and3(sat, nb(R)))
    nbf = nb_f(free)
    u_m = _and3(_andn3(toN, d3), nb(_and3(plow, nbf)))
    n_m = _and3(toN, _or3(R, nb(_andn3(Q_sel, comp))))
    p_m = _and3(_and3(_andn3(Bm, mustN), nb(_and3(free, nbf))), _or3(d3, nb(_and3(plow, nbf))))
    pl_m = _or3(I, _and3(_andn3(Bm, mustN), _or3(_msk3(E, np.where(sa > 0, _ALL64, _Z64)), _msk3(O, np.where(sb > 0, _ALL64, _Z64)))))
    u_arr = (pl_m, Q_sel, n_m, p_m, u_m)
    dom = [None] * N_LEN
    for i in range(6, N_LEN):
        kd = _KIND[i]
        if kd < 0:
            dom[i] = _or3(_and3(free, E if (i & 1) == 0 else O), ex)
        else:
            dom[i] = _and3(u_arr[kd], E if (i & 1) == 0 else O)
    dom[99] = _and3(dom[99], _or3(_msk3(O, np.where(sb > 0, _ALL64, _Z64)), _msk3(I, np.where(sb == 0, _ALL64, _Z64))))
    return _sweep_dom_flat3(H, d3, Q_sel, ex, dom, idx, passes=6, check_deg2=False)


def _expand_Q_combos(rows17, hn, idx_list):
    """Expand surviving boards into (h0,h1,h2, q0,q1,q2, hn, orig_rows) for vectorized try_Q,
    plus a fallback list of (rows_list) for boards with >64 Q combos."""
    qh0, qh1, qh2, qq0, qq1, qq2, qhn = [], [], [], [], [], [], []
    fallback = []
    # Precompute 180-bit parity and neighbor masks per height 1..13
    _m_cache = {}
    def get_m(h):
        m = _m_cache.get(h)
        if m is None:
            S = 12; HT = h + 2
            ALL = (1 << (S * HT)) - 1
            nl = sum(0xFFE << (r * S) for r in range(HT))
            nr = sum(0x7FF << (r * S) for r in range(HT))
            ep = sum((0x555 if (r & 1) == 0 else 0xAAA) << (r * S) for r in range(HT))
            m = (S, ALL, nl, nr, ep)
            _m_cache[h] = m
        return m
    M60_i = (1 << 60) - 1
    for si in idx_list:
        h = int(hn[si])
        rl = [int(rows17[rr, si]) for rr in range(h)]
        S, ALL, nl, nr, E0 = get_m(h)
        Hb = sum(rm << ((r + 1) * S + 1) for r, rm in enumerate(rl))
        if (Hb & E0).bit_count() == 27:
            E0 ^= ALL
        O0 = ALL ^ E0
        def deg(mm):
            a, b, c, d = (mm & nl) >> 1, (mm & nr) << 1, mm >> S, mm << S
            ab, cd = a & b, c & d; AB, CD = a | b, c | d
            return ab | cd | (AB & CD), (ab & CD) | (cd & AB), ab & cd
        d2, d3, d4 = deg(Hb)
        X, I = d2 & ~Hb, d4 & Hb
        Bm = Hb & ~I
        R = Bm & d3
        _, tr, qd = deg(R)
        tr &= ~Hb; qd &= ~Hb
        sa, sb = 13 - (I & E0).bit_count(), 14 - (I & O0).bit_count()
        da = sa - (tr & O0).bit_count() - (qd & O0).bit_count()
        db = sb - (tr & E0).bit_count() - (qd & E0).bit_count()
        if da < 0 or db < 0:
            continue
        xa, xb = (X & E0).bit_count(), (X & O0).bit_count()
        if xa < 4 or xb < 5:
            continue
        sat = (O0 if da == 0 else 0) | (E0 if db == 0 else 0)
        fb = (X & deg(R)[0] & sat) | ((X & E0) if xa == 4 else 0) | ((X & O0) if xb == 5 else 0)
        ne, no = 4 - (fb & E0).bit_count(), 5 - (fb & O0).bit_count()
        if ne < 0 or no < 0:
            continue
        xe_m, xo_m = X & E0 & ~fb, X & O0 & ~fb
        xe_b = []
        mm = xe_m
        while mm:
            lsb = mm & -mm; mm ^= lsb; xe_b.append(lsb)
        xo_b = []
        mm = xo_m
        while mm:
            lsb = mm & -mm; mm ^= lsb; xo_b.append(lsb)
        if ne > len(xe_b) or no > len(xo_b):
            continue
        if math.comb(len(xe_b), ne) * math.comb(len(xo_b), no) > 64:
            fallback.append(rl)
            continue
        h0_i, h1_i, h2_i = Hb & M60_i, (Hb >> 60) & M60_i, Hb >> 120
        for ce in itertools.combinations(xe_b, ne):
            me = fb | sum(ce)
            for co in itertools.combinations(xo_b, no):
                qs = me | sum(co)
                if deg(qs & ~d3)[0] & Hb:
                    continue
                qh0.append(h0_i); qh1.append(h1_i); qh2.append(h2_i)
                qq0.append(qs & M60_i); qq1.append((qs >> 60) & M60_i); qq2.append(qs >> 120)
                qhn.append(h)
    return qh0, qh1, qh2, qq0, qq1, qq2, qhn, fallback


class Hist:
    def __init__(self, g):
        n = len(g[5]) * SLOTS
        self.masks = np.zeros(n, dtype=np.uint64)
        self.slack = np.zeros((4, n), dtype=np.uint8)

    def record(self, side, opp, bins, partners, slack, slot):
        key = bins * SLOTS + slot
        width = SLOTS * len(side[1])
        seen = np.zeros(width, dtype=np.uint64)
        np.bitwise_or.at(seen, key, opp[6][partners])
        live = np.flatnonzero(seen).astype(np.int32)
        lengths = np.bincount(side[4], minlength=len(side[1])).astype(np.int32)
        base = lengths.cumsum(dtype=np.int32) - lengths
        parent = live // SLOTS
        row, within = expand(lengths[parent])
        sig = side[3][base[parent][row] + within] * SLOTS + (live % SLOTS)[row]
        np.bitwise_or.at(self.masks, sig, seen[live][row])
        for j in range(4):
            cap = np.zeros(width, dtype=np.uint8)
            np.maximum.at(cap, key, ((slack >> (8 * j)) & 255).astype(np.uint8))
            np.maximum.at(self.slack[j], sig, cap[live][row])
        rename = np.empty(width, dtype=np.int32)
        rename[live] = np.arange(len(live), dtype=np.int32)
        return sig, row, len(live), rename[key]


def _prepare_side(b):
    x, p, y = b[:, 7], b[:, 2], b[:, 8]
    l, r = (x << 1) & 1023, x >> 1
    t = ((x & l & r & y) | (~x & (l ^ r ^ y) & ~(l & r & y))) & 1023
    left = (np.bitwise_or.reduce(b[:, 7:], axis=1) & 1) != 0
    key = (
        (x.astype(np.int64) << 40) | (p.astype(np.int64) << 32) | (t.astype(np.int64) << 20)
        | b[:, 3].astype(np.int64) | (b[:, 4].astype(np.int64) << 5)
        | (b[:, 5].astype(np.int64) << 10) | (b[:, 6].astype(np.int64) << 15)
    )
    order = np.argsort(key, kind="stable")
    ks = key[order]
    st = np.r_[0, np.flatnonzero(ks[1:] != ks[:-1]) + 1].astype(np.int32)
    ln = np.diff(st, append=len(ks)).astype(np.int32)
    u = ks[st]
    ux, up = (u >> 40).astype(np.int32), ((u >> 32) & 255).astype(np.int32)
    xp = (ux << 8) | up
    sp = np.r_[0, np.flatnonzero(xp[1:] != xp[:-1]) + 1].astype(np.int32)
    gp = np.diff(sp, append=len(xp)).astype(np.int32)
    val = ((u & 31) + (((u >> 5) & 31) << 8) + (((u >> 10) & 31) << 16) + (((u >> 15) & 31) << 24)).astype(np.int32)
    left_xp = np.bitwise_or.reduceat(np.bitwise_or.reduceat(left[order], st), sp)
    return ux[sp], up[sp], sp, gp, ((u >> 20) & 1023).astype(np.uint16), val, ln, st, order, left_xp


def _proj(a, b, A, B, local_is_E):
    x, _, o, k, t, v = A[:6]
    row, off = expand(k[a])
    index = o[a[row]] + off
    after = B[0][b[row]] & t[index]
    xx = x[a[row]]
    g, hh = after & ~xx, after & xx
    q0 = (v[index] & 255) + pc(g & 0x155).astype(np.int32)
    q1 = ((v[index] >> 8) & 255) + pc(g & 0x2AA).astype(np.int32)
    i0 = ((v[index] >> 16) & 255) + pc(hh & 0x155).astype(np.int32)
    i1 = ((v[index] >> 24) & 255) + pc(hh & 0x2AA).astype(np.int32)
    qE, qO, iE, iO = (q0, q1, i0, i1) if local_is_E else (q1, q0, i1, i0)
    pos = (iE <= 13) & (iO <= 14)
    if not pos.any():
        return None
    row, index = row[pos], index[pos]
    val = (qE[pos] | (qO[pos] << 8) | ((13 - iE[pos]) << 16) | ((14 - iO[pos]) << 24)).astype(np.int32)
    kk = (row.astype(np.uint64) << np.uint64(32)) | val.view(np.uint32).astype(np.uint64)
    ord_k = np.argsort(kk, kind="stable").astype(np.int32)
    kk = kk[ord_k]
    start = np.r_[0, np.flatnonzero(kk[1:] != kk[:-1]) + 1].astype(np.int32)
    u = kk[start]
    groups = np.bincount((u >> np.uint64(32)).astype(np.int32), minlength=len(a)).astype(np.int32)
    inv = np.repeat(np.arange(len(start), dtype=np.int32), np.diff(start, append=len(kk)).astype(np.int32))
    idx = index[ord_k]
    wt = np.add.reduceat(A[6][idx], start, dtype=np.int64)
    xa = A[0][a[row[ord_k]]].astype(np.uint64)
    ta = A[4][idx].astype(np.uint64)
    add = B[0][b[row[ord_k]]].astype(np.uint64) & ta
    possible = (~xa & (add | ((~ta) & ((xa << np.uint64(1)) | (xa >> np.uint64(1)))))) & np.uint64(1023)
    fields = xa | ((np.uint64(1023) - xa) << np.uint64(10)) | (possible << np.uint64(20)) | ((xa & add) << np.uint64(30)) | ((xa & ~add) << np.uint64(40))
    return groups, u.astype(np.int32), wt, idx, inv, None, np.bitwise_or.reduceat(fields, start)


class SweepBatcher:
    """Accumulates box survivors split by htot<=13 (fast flat3x uint64) vs htot>13 (uint16 fallback),
    then batches all Q-selections of sweep survivors into vectorized _sweep_Q_flat3."""
    def __init__(self, stats):
        self.stats = stats
        self.b13_r, self.b13_n, self.s13 = [], [], 0
        self.b17_r, self.b17_n, self.s17 = [], [], 0
        self.q_r, self.q_n, self.sq = [], [], 0

    def submit(self, rows17, htot):
        if not rows17.shape[1]:
            return
        m13 = htot <= 13
        if m13.all():
            self.b13_r.append(rows17); self.b13_n.append(htot); self.s13 += rows17.shape[1]
        else:
            if m13.any():
                i13 = np.flatnonzero(m13)
                self.b13_r.append(rows17[:, i13]); self.b13_n.append(htot[i13]); self.s13 += len(i13)
            i17 = np.flatnonzero(~m13)
            self.b17_r.append(rows17[:, i17]); self.b17_n.append(htot[i17]); self.s17 += len(i17)
        if self.s13 >= 65536:
            self._flush13()
        if self.s17 >= 16384:
            self._flush17()

    def _flush13(self):
        if not self.s13:
            return
        r17 = np.concatenate(self.b13_r, axis=1)
        hn = np.concatenate(self.b13_n)
        self.b13_r, self.b13_n, self.s13 = [], [], 0
        for s in range(0, r17.shape[1], 65536):
            sub_r = r17[:, s : s + 65536]
            sub_n = hn[s : s + 65536]
            surv = _filter_sweep_flat3(sub_r, sub_n)
            if surv.size:
                self.stats[3] += len(surv)
                self.q_r.append(sub_r[:, surv].copy())
                self.q_n.append(sub_n[surv].copy())
                self.sq += len(surv)
        if self.sq >= 4096:
            self._flush_q()

    def _flush_q(self):
        if not self.sq:
            return
        qr = np.concatenate(self.q_r, axis=1)
        qn = np.concatenate(self.q_n)
        self.q_r, self.q_n, self.sq = [], [], 0
        qh0, qh1, qh2, qq0, qq1, qq2, qhn, fallback = _expand_Q_combos(qr, qn, range(qr.shape[1]))
        for rl in fallback:
            sol = exact_solve_board(rl)
            if sol is not None:
                raise AssertionError(f"FOUND C>=50 S100a FOLD: {sol}")
        if qhn:
            H = (np.array(qh0, dtype=np.uint64), np.array(qh1, dtype=np.uint64), np.array(qh2, dtype=np.uint64))
            Q = (np.array(qq0, dtype=np.uint64), np.array(qq1, dtype=np.uint64), np.array(qq2, dtype=np.uint64))
            hn_a = np.array(qhn, dtype=np.int32)
            for s in range(0, len(hn_a), 65536):
                e = s + 65536
                surv = _sweep_Q_flat3((H[0][s:e], H[1][s:e], H[2][s:e]), (Q[0][s:e], Q[1][s:e], Q[2][s:e]), hn_a[s:e])
                if surv.size:
                    if len(self.stats) > 4:
                        self.stats[4] += len(surv)
                    for si in surv:
                        gi = s + int(si)
                        hh = int(hn_a[gi])
                        rl = _flat3_to_rows(H[0][gi], H[1][gi], H[2][gi], hh)
                        ql = _flat3_to_rows(Q[0][gi], Q[1][gi], Q[2][gi], hh)
                        sol = exact_solve_board(rl, ql)
                        if sol is not None:
                            raise AssertionError(f"FOUND C>=50 S100a FOLD: {sol}")

    def _flush17(self):
        if not self.s17:
            return
        r17 = np.concatenate(self.b17_r, axis=1)
        hn = np.concatenate(self.b17_n)
        self.b17_r, self.b17_n, self.s17 = [], [], 0
        for s in range(0, r17.shape[1], 16384):
            sub_r = r17[:, s : s + 16384]
            sub_n = hn[s : s + 16384]
            surv = _sweep_until_done(sub_r, int(sub_n.max()))
            if surv.size:
                self.stats[3] += len(surv)
                for si in surv:
                    rl = [int(sub_r[rr, si]) for rr in range(int(sub_n[si]))]
                    sol = exact_solve_board(rl)
                    if sol is not None:
                        raise AssertionError(f"FOUND C>=50 S100a FOLD: {sol}")

    def flush(self):
        self._flush13()
        self._flush17()
        self._flush_q()


def _process_bucket(A_top, ph, upper, lower, stats, batcher):
    L, R = _prepare_side(upper), _prepare_side(lower)
    x, p, _, k, _, _, _, _, _, left_u = L
    y, h, _, z, _, _, _, _, _, left_b = R
    e = 2 * p - pc(x) - pc(x & ~(x << 1))
    f = 2 * h - pc(y) - pc(y & ~(y << 1))
    G, H_hist = Hist(L), Hist(R)
    saved = []
    top_is_E = (ph == 0)
    for offset in range(0, len(x), 500):
        sl = slice(offset, offset + 500)
        cost = p[sl, None] + h[None, :] - pc(x[sl, None] & y[None, :])
        ok = (cost <= P_MAX) & (e[sl, None] <= cost) & (f[None, :] < cost)
        ok &= (e[sl, None] < cost) | (2 * A_top >= N_H + pc(x[sl, None]))
        ok &= (left_u[sl, None] | left_b[None, :]) != 0
        a, b = np.where(ok)
        if not len(a):
            continue
        a, b = a.astype(np.int32) + offset, b.astype(np.int32)
        bound = (k[a].astype(np.int64) * z[b]).cumsum()
        stop = 0
        while stop < len(a):
            lo = stop
            stop = max(lo + 1, int(np.searchsorted(bound, (bound[lo - 1] if lo else 0) + 1_350_000, side="right")))
            g = _proj(a[lo:stop], b[lo:stop], L, R, top_is_E)
            h0 = _proj(b[lo:stop], a[lo:stop], R, L, not top_is_E)
            if g is None or h0 is None:
                continue
            l1, b1, w1 = g[:3]
            l2, b2, w2 = h0[:3]
            prods = l1.astype(np.int64) * l2
            if not prods.sum():
                continue
            row, off = expand(prods.astype(np.int32))
            ia = (l1.cumsum(dtype=np.int32) - l1)[row] + off // l2[row]
            ib = (l2.cumsum(dtype=np.int32) - l2)[row] + off % l2[row]
            total = b1[ia] + b2[ib]
            keep = ((total.view(np.uint32) + np.uint32(0x72737B7C)) & np.uint32(0x80808080)) == np.uint32(0x80808080)
            ga, gb = ia[keep], ib[keep]
            if not len(ga):
                continue
            slack = (total[keep] - np.int32(0x0E0D0504)).astype(np.uint32)
            slot = ((slack & 0xFF0000) > 0).astype(np.int32) + 2 * ((slack & 0xFF000000) > 0).astype(np.int32) + 4 * ((slack & 0xFF) > 0).astype(np.int32) + 8 * ((slack & 0xFF00) > 0).astype(np.int32)
            saved.append((G.record(g, h0, ga, gb, slack, slot), H_hist.record(h0, g, gb, ga, slack, slot), slack))
            stats[0] += int(w1[ga] @ w2[gb])
    if not saved:
        return

    def build_groups(side, hist, b_arr, is_top):
        keys = np.flatnonzero(hist.masks).astype(np.int32)
        if not len(keys):
            return None
        row, within = expand(side[6][keys // SLOTS])
        source = side[8][(side[7][keys // SLOTS])[row] + within]
        keys = keys[row]
        ids = np.empty(len(keys), dtype=np.int32)
        acc = np.empty(len(keys), dtype=np.int32)
        charges = np.empty((20, len(keys)), dtype=np.int8)
        ors = np.empty(len(keys), dtype=np.uint32)
        pos = 0
        for s0 in range(0, len(keys), 16384):
            ii, ss = source[s0 : s0 + 16384], keys[s0 : s0 + 16384]
            word = hist.masks[ss]
            up_m, _, x0_m, i0_m, bm_m = (((word >> np.uint64(shf)) & np.uint64(1023)).astype(np.uint16) for shf in (0, 10, 20, 30, 40))
            ok, ch, orm = _score_half(b_arr[ii, 7:].T.copy(), up_m, x0_m, i0_m, bm_m, hist.slack[:, ss].astype(np.int8), ph == 0, is_top)
            tk = np.flatnonzero(ok).astype(np.int32)
            hi = pos + len(tk)
            ids[pos:hi] = ii[tk]
            charges[:, pos:hi] = ch[:, tk]
            ors[pos:hi] = orm[tk]
            acc[pos:hi] = ss[tk]
            pos = hi
        if not pos:
            return None
        lens_a = np.bincount(acc[:pos], minlength=len(hist.masks)).astype(np.int32)
        return lens_a.cumsum(dtype=np.int32) - lens_a, lens_a, ids[:pos], _pack10(np.minimum(charges[:10, :pos], 31)), _pack10(np.minimum(charges[10:, :pos], 31)), ors[:pos]

    gt = build_groups(L, G, upper, True)
    if gt is None:
        return
    gb = build_groups(R, H_hist, lower, False)
    if gb is None:
        return

    def members(s, meta):
        idx_s, inv_s, m, ar = s
        nn = meta[1][idx_s]
        tot = np.bincount(inv_s, weights=nn, minlength=m).astype(np.int32)
        return tot[ar], tot.cumsum(dtype=np.int32)[ar] - tot[ar], meta[0][idx_s], nn

    def emit(v, meta, keep):
        row, off = expand(v[3])
        ix = v[2][row] + off
        return v[1][keep], v[0][keep], meta[2][ix], meta[3][ix], meta[4][ix], meta[5][ix]

    mask_u64 = np.uint64(sum(32 << (6 * i) for i in range(10)))
    sent = np.uint64(sum(32 << (6 * i) for i in range(10)))
    buf_u, buf_l, buf_sz = [], [], 0

    def flush_box():
        nonlocal buf_u, buf_l, buf_sz
        if not buf_sz:
            return
        iu, il = np.concatenate(buf_u), np.concatenate(buf_l)
        buf_u, buf_l, buf_sz = [], [], 0
        ux, ly = upper[iu, 7:], lower[il, 7:]
        hu, hl = np.zeros(len(iu), dtype=np.int32), np.zeros(len(il), dtype=np.int32)
        for kr in range(10):
            hu[ux[:, kr] != 0] = kr + 1
            hl[ly[:, kr] != 0] = kr + 1
        htot = hu + hl
        col = np.bitwise_or.reduce(ux, axis=1) | np.bitwise_or.reduce(ly, axis=1)
        bw = BW10[col].astype(np.int32)
        end_b = ly[np.arange(len(il)), hl - 1]
        end_u = ux[np.arange(len(iu)), hu - 1]
        rb = (REV10[end_b] >> (10 - bw)).astype(np.uint16)
        ru = (REV10[end_u] >> (10 - bw)).astype(np.uint16)
        ok_sym = (end_b < rb) | ((end_b == rb) & (end_u <= ru))
        sel = np.flatnonzero((htot >= bw) & (htot + bw <= P_MAX) & ((col & 1) != 0) & ok_sym).astype(np.int32)
        if not sel.size:
            return
        sq = np.flatnonzero(htot[sel] == bw[sel])
        if sq.size:
            jj = np.arange(10, dtype=np.int32)
            uu, ll, hu_q = ux[sel[sq]], ly[sel[sq]], hu[sel[sq]]
            sx = np.zeros(sq.size, dtype=np.int32)
            sy = np.zeros(sq.size, dtype=np.int32)
            sqd = np.zeros(sq.size, dtype=np.int32)
            for kr in range(10):
                nu, nl = pc(uu[:, kr]).astype(np.int32), pc(ll[:, kr]).astype(np.int32)
                yu, yl = hu_q - 1 - kr, hu_q + kr
                sy += yu * nu + yl * nl
                sqd += yu * yu * nu + yl * yl * nl
                bu = ((uu[:, kr, None] >> jj) & 1).astype(np.int32)
                bl = ((ll[:, kr, None] >> jj) & 1).astype(np.int32)
                sx += (bu + bl) @ jj
                sqd -= (bu + bl) @ (jj * jj)
            bad_sq = (N_H * sqd + sx * sx) < (sy * sy)
            if bad_sq.any():
                ks = np.ones(sel.size, dtype=bool)
                ks[sq[bad_sq]] = False
                sel = sel[ks]
                if not sel.size:
                    return
        stats[2] += len(sel)
        z = np.zeros((len(sel), 27), dtype=np.uint16)
        z[:, 9::-1] = ux[sel]
        z[:, 10:20] = ly[sel]
        win = np.lib.stride_tricks.sliding_window_view(z, 17, axis=1)
        rows17 = win[np.arange(len(sel)), 10 - hu[sel]].T.copy()
        batcher.submit(rows17, htot[sel])

    for top_s, bot_s, sl in saved:
        a, b = members(top_s, gt), members(bot_s, gb)
        keep = (a[0] > 0) & (b[0] > 0)
        if not keep.any():
            continue
        tp, bt = emit(a, gt, keep), emit(b, gb, keep)
        slack = sl[keep].view(np.uint8).reshape(-1, 4).T.astype(np.int16)
        qe, qo, se, so = slack
        base = np.stack((2 * qe, 2 * qo, se, so, 2 + se + np.minimum(3, so), 3 + so + np.minimum(2, se), np.full_like(qe, 10), np.full_like(qe, 8), np.full_like(qe, 4), np.full_like(qe, 5)))
        base2 = np.stack((np.full_like(qe, 2), np.full_like(qe, 1), np.full_like(qe, 5), 2 + se, np.full_like(qe, 2), np.full_like(qe, 2), np.full_like(qe, 3), np.full_like(qe, 2), np.full_like(qe, 5), np.full_like(qe, 3)))
        assert int(base.max()) <= 31 and int(base2.max()) <= 31
        budgets, budgets2 = _pack10(32 + base), _pack10(32 + base2)
        oa, la, ida, chA, chA2, orA = tp
        ob, lb, idb, chB, chB2, orB = bt
        chA, chB, chA2, chB2 = (np.append(arr, sent) for arr in (chA, chB, chA2, chB2))
        orA, orB = np.append(orA, np.uint32(0)), np.append(orB, np.uint32(0))
        kk = np.floor(np.log(la) * 4).astype(np.int64)
        ord_g = np.argsort((kk << 32) - lb)
        bins = np.bincount(kk)
        high = np.repeat(bins.cumsum(), bins)
        oa, la, ob, lb, budgets, budgets2 = (x_a[ord_g] for x_a in (oa, la, ob, lb, budgets, budgets2))
        mw = 210_000
        room = np.arange(int(max(la.max(), lb.max())), dtype=np.int32)[None, :]
        lo = 0
        while lo < len(la):
            hi = min(int(high[lo]), lo + max(1, mw // (int(la[lo:int(high[lo])].max()) * int(lb[lo]))))

            def rect(st_a, ln_a, v_a):
                nn = ln_a[lo:hi]
                off = room[:, : nn.max()]
                return np.take(v_a, np.where(off < nn[:, None], st_a[lo:hi, None] + off, len(v_a) - 1))

            lc, rc = rect(oa, la, chA), rect(ob, lb, chB)
            lc2, rc2 = rect(oa, la, chA2), rect(ob, lb, chB2)
            lo_o, ro_o = rect(oa, la, orA), rect(ob, lb, orB)
            step = max(1, mw // ((hi - lo) * rc.shape[1]))
            for j0 in range(0, lc.shape[1], step):
                yy = (budgets[lo:hi, None] - lc[:, j0 : j0 + step])[:, :, None] - rc[:, None, :]
                ok_p = (yy & mask_u64) == mask_u64
                if ok_p.any():
                    ok_p &= (lo_o[:, j0 : j0 + step, None] | ro_o[:, None, :]) == REQ_ALL17
                if ok_p.any():
                    y2 = (budgets2[lo:hi, None] - lc2[:, j0 : j0 + step])[:, :, None] - rc2[:, None, :]
                    ok_p &= (y2 & mask_u64) == mask_u64
                vi = np.flatnonzero(ok_p).astype(np.int32)
                if len(vi):
                    qi = vi // ok_p.shape[2]
                    ri = vi - qi * ok_p.shape[2]
                    zi = qi // ok_p.shape[1]
                    ti = qi - zi * ok_p.shape[1]
                    zi += lo
                    stats[1] += len(zi)
                    buf_u.append(ida[oa[zi] + ti + j0])
                    buf_l.append(idb[ob[zi] + ri])
                    buf_sz += len(zi)
                    if buf_sz >= 65536:
                        flush_box()
            lo = hi
    flush_box()


def selftest_walk48():
    pos, c = verify_walk(S100A, WALK48)
    assert c == 48
    h_pts = [(pos[i][0], pos[i][1]) for i in range(N_LEN) if S100A[i] == "H"]
    minx, maxx = min(x for x, _ in h_pts), max(x for x, _ in h_pts)
    miny, maxy = min(y for _, y in h_pts), max(y for _, y in h_pts)
    w, h = maxx - minx + 1, maxy - miny + 1
    rows = [0] * max(w, h)
    par0 = -1
    for i in range(N_LEN):
        if S100A[i] == "H":
            rx, ry = pos[i][0] - minx, pos[i][1] - miny
            if w > h:
                rows[rx] |= 1 << ry
            else:
                rows[ry] |= 1 << rx
            if (i & 1) == 0:
                par0 = (rx + ry) & 1
    nr, nc = len(rows), max(r.bit_length() for r in rows)
    sol = exact_solve_board(rows)
    assert sol is not None and verify_walk(S100A, sol)[1] == 48
    r17 = np.zeros((17, 1), dtype=np.uint16)
    for k, rv in enumerate(rows):
        r17[k, 0] = rv
    assert list(_sweep_until_done(r17, nr)) == [0]
    if nr <= 13:
        hn1 = np.array([nr], dtype=np.int32)
        assert list(_filter_sweep_flat3(r17, hn1)) == [0]
        qrows = [0] * nr
        for i in _QS:
            rx, ry = pos[i][0] - minx, pos[i][1] - miny
            if w > h:
                qrows[rx] |= 1 << ry
            else:
                qrows[ry] |= 1 << rx
        q17 = np.zeros((17, 1), dtype=np.uint16)
        for k, qv in enumerate(qrows):
            q17[k, 0] = qv
        Hf, _, _ = _rows17_to_flat3(r17, hn1)
        Qf, _, _ = _rows17_to_flat3(q17, hn1)
        assert list(_sweep_Q_flat3(Hf, Qf, hn1)) == [0]
        s_q = exact_solve_board(rows, qrows)
        assert s_q is not None and verify_walk(S100A, s_q)[1] == 48
    Xe = Xo = Ie = Io = 0
    for r in range(nr):
        for cc in range(nc):
            d = (r > 0 and (rows[r - 1] >> cc) & 1) + (r + 1 < nr and (rows[r + 1] >> cc) & 1) + (cc > 0 and (rows[r] >> (cc - 1)) & 1) + (cc + 1 < nc and (rows[r] >> (cc + 1)) & 1)
            col = ((r + cc) & 1) ^ par0
            if (rows[r] >> cc) & 1:
                if d == 4:
                    Ie += col == 0
                    Io += col == 1
            elif d >= 2:
                Xe += col == 0
                Xo += col == 1
    qe, qo, se, so = Xe - 4, Xo - 5, 13 - Ie, 14 - Io
    slack = np.array([[qe], [qo], [se], [so]], dtype=np.int8)
    lim = np.array([2 * qe, 2 * qo, se, so, 2 + se + min(3, so), 3 + so + min(2, se), 10, 8, 4, 5, 2, 1, 5, 2 + se, 2, 2, 3, 2, 5, 3])
    for cut in range(1, nr):
        top_r = np.array(rows[cut - 1 :: -1], dtype=np.uint16)[:, None]
        bot_r = np.array(rows[cut:], dtype=np.uint16)[:, None]

        def rxi(ri):
            xm = im = 0
            for cc in range(nc):
                d = (ri > 0 and (rows[ri - 1] >> cc) & 1) + (ri + 1 < nr and (rows[ri + 1] >> cc) & 1) + (cc > 0 and (rows[ri] >> (cc - 1)) & 1) + (cc + 1 < nc and (rows[ri] >> (cc + 1)) & 1)
                if (rows[ri] >> cc) & 1:
                    if d == 4: im |= 1 << cc
                elif d >= 2: xm |= 1 << cc
            return np.array([xm], dtype=np.uint16), np.array([im], dtype=np.uint16)

        def rbm(ri):
            bm = 0
            for cc in range(nc):
                d = (ri > 0 and (rows[ri - 1] >> cc) & 1) + (ri + 1 < nr and (rows[ri + 1] >> cc) & 1) + (cc > 0 and (rows[ri] >> (cc - 1)) & 1) + (cc + 1 < nc and (rows[ri] >> (cc + 1)) & 1)
                if ((rows[ri] >> cc) & 1) and d < 4:
                    bm |= 1 << cc
            return np.array([bm], dtype=np.uint16)
        tx, ti = rxi(cut - 1)
        bx, bi = rxi(cut)
        tb, bb = rbm(cut - 1), rbm(cut)
        p0 = (((cut - 1) & 1) ^ par0) == 0
        ot, ct, ort = _score_half(top_r, bot_r[0], bx, bi, bb, slack, p0, True)
        ob, cb, orb = _score_half(bot_r, top_r[0], tx, ti, tb, slack, p0, False)
        assert ot[0] and ob[0]
        assert np.all(ct[:, 0].astype(np.int32) + cb[:, 0].astype(np.int32) <= lim)
        assert (ort[0] | orb[0]) == REQ_ALL17
    log(f"Self-test WALK48: C=48 ok, exact_solve_board ok, batched sweep ok, all {nr-1} seam cuts ok.")


def main():
    t0 = time.process_time()
    selftest_walk48()
    check_disconnected()
    store = SeamStore()
    log(f"Stage 2 SeamStore built: halves={int(store.num[:,:,0].sum())} cpu={time.process_time()-t0:.2f}s")
    stats = np.zeros(5, dtype=np.int64)
    batcher = SweepBatcher(stats)
    nbk = 0
    for A, E in store.keys():
        if A < 28:
            continue
        upper = store.load(A, E, False)
        if not len(upper):
            continue
        for ph in (0, 1):
            Eb = (27 if ph == 0 else 28) - (A - E)
            lower = store.load(N_H - A, Eb, True)
            if not len(lower):
                continue
            x, p = lower[:, 7], lower[:, 2]
            ok = (2 * p - pc(x) - pc(x & ~(x << 1))) < P_MAX
            if not ok.any():
                continue
            tb = time.process_time()
            _process_bucket(A, ph, upper, lower[ok], stats, batcher)
            dt_b = time.process_time() - tb
            nbk += 1
            if nbk % 10 == 0 or dt_b >= 4.0:
                log(f"  bucket {nbk} ({A},{E},ph={ph}) dt={dt_b:.2f}s pairs={stats[0]} packed={stats[1]} box={stats[2]} filt={stats[3]} cpu={time.process_time()-t0:.1f}s")
            del lower
        del upper
    batcher.flush()
    log(f"Stage 2+3 complete: buckets={nbk} pairs={stats[0]} packed={stats[1]} box={stats[2]} filt={stats[3]} qsurv={stats[4]} cpu={time.process_time()-t0:.2f}s")
    print(json.dumps({"interval": ["48", "49"]}))


if __name__ == "__main__":
    main()

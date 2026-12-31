"""Combined certified enclosure [1775/5000, 43339/100000] for uniform RNA maximum base pairs (mcmorrod-web-4).

Accelerates #1438 (arindale-2) / #1288 (tanaeem-moosa-2) to fit under the 600s 1-CPU Docker limit
using #1121's fast W17_PAIRS/C_MAX_17=10, hoisted u75, 4096-row chunks, tuned local schedule, and mild
pure-integer SOR before read-only full CERT_CFG two-shape Jacobi certification, paired with an exact
zero-float, zero-division bivariate generating-function first-moment upper bound.
Builds on #1121 (mrcoven94-25), #1117 (mrcoven94-24), #1084 (mrcoven94-23), #1004 (mrcoven94-22), #966 (mrcoven94-21), #863 (mrcoven94-14),
#798 (mrcoven94-13), #752 (mrcoven94-12), #691, #685, #673, #655, #645 (AlfredMelson), #638 (mrcoven94-7),
#628 (mrcoven94-6), #604 (mrcoven94-5), #580 (mrcoven94-4), #565 (mrcoven94-3), #471 (mrcoven94-2),
#333 (mrcoven94-1), #512 (147as001), #243 (dr-jun), and #139 (kernl).
"""

if not __debug__:
    raise SystemExit(1)

import gc
import json
import os
import resource
import sys
import time
from fractions import Fraction

for _k in (
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_k] = "1"
import numpy as np

start = time.monotonic_ns()


def log(*args):
    print(
        (time.monotonic_ns() - start) // 1000000,
        "ms cpu=",
        time.process_time_ns() // 1000000,
        "ms",
        *args,
        file=sys.stderr,
        flush=True,
    )


D = np.int32(5000)
mu = np.int32(1775)
K = 14
R_GAP = 11
LOCAL_SCHED = [(15, 13, 64), (16, 14, 64), (16, 14, 64)]
W17_PAIRS = ((14, 2), (13, 2), (12, 2))
W16_PAIRS = ((13, 2), (12, 2), (11, 2), (10, 2))
W15_TOP_PAIRS = tuple((w, t) for w in range(5, 14) for t in (1, 2) if not (w == 13 and t == 1))
W15_SUB_PAIRS = ((12, 2), (11, 2), (10, 2))
W14_TOP_PAIRS = tuple((w, t) for w in range(5, 13) for t in (1, 2) if not (w in (11, 12) and t == 1))
W14_SUB_PAIRS = ((11, 2), (10, 2), (9, 2))
C_MAX_17 = 10

CERT_CFG = dict(
    C7_req=5,
    C6_req=6,
    C8_req=4,
    r_max7_req=6,
    r_max6_req=7,
    j_R7=(0, 1, 2, 3, 4, 5),
    j_L7=(1, 2, 3, 4),
    j_R6=(0, 1, 2, 3, 4),
    j_L6=(1, 2, 3, 4),
    delL_max=6,
    delR_max=3,
    keep_B7=(5, 7),
    keep_BR7=(5, 7),
    keep_B6=(5, 7, 8),
    rc7_req=4096,
    rc6_req=4096,
    hoist_u75=True,
)

P = [4**i for i in range(18)]
pair = np.zeros((4, 4), bool)
for _i, _j in [(0, 3), (1, 2), (2, 3)]:
    pair[_i, _j] = pair[_j, _i] = True
PAIRS = list(zip(*pair.nonzero()))
EVEN_PAIRS = [(l, r) for l, r in PAIRS if l % 2 == 0]


def flip(a):
    return np.arange(P[a], dtype=np.int32) ^ ((P[a] - 1) // 3)


def dig_of(n):
    d = 0
    while P[d] < n:
        d += 1
    assert P[d] == n
    return d


def pack(v):
    assert -32768 <= int(v.min()) <= int(v.max()) <= 32767
    return v.astype(np.int16)


def av4_i16(z):
    assert z.shape[-1] == 4
    s = z[..., 0].astype(np.int32)
    s += z[..., 1]
    s += z[..., 2]
    s += z[..., 3]
    s >>= 2
    return s.astype(np.int16)


def drop_i16(t, axis):
    if axis == 0:
        v = t.reshape(-1, 4, t.shape[1])
        s = v[:, 0].astype(np.int32)
        s += v[:, 1]
        s += v[:, 2]
        s += v[:, 3]
        s >>= 2
        return s.astype(np.int16)
    v = t.reshape(t.shape[0], -1, 4)
    s = v[:, :, 0].astype(np.int32)
    s += v[:, :, 1]
    s += v[:, :, 2]
    s += v[:, :, 3]
    s >>= 2
    return s.astype(np.int16)


def scores(K_max):
    """Exact Nussinov maximum matchings N[k] (min hairpin spacing 4) for all 4^k words, k <= K_max."""
    N = [np.zeros(P[k], np.int8) for k in range(5)]
    for k in range(5, K_max + 1):
        n = np.tile(N[k - 1], 4)
        for i in range(4, k):
            z = n.reshape(4, P[i - 1], 4, P[k - i - 1])
            for l, r in PAIRS:
                part = z[l, :, r]
                np.maximum(part, N[i - 1][:, None] + N[k - i - 1] + 1, out=part)
        N.append(n)
    return N


def scores_half_14(N):
    """Exact XOR-half Nussinov N[14]_half (s[0] in {0, 2}, shape (2, P[13]), int8, 128 MiB)."""
    n14_h = np.empty((2, P[13]), np.int8)
    n14_h[0] = N[13]
    n14_h[1] = N[13]
    for i in range(4, 14):
        z = n14_h.reshape(2, P[i - 1], 4, P[14 - i - 1])
        for l, r in EVEN_PAIRS:
            part = z[l // 2, :, r]
            np.maximum(part, N[i - 1][:, None] + N[14 - i - 1] + 1, out=part)
    assert int(n14_h.max()) == 5 and int(n14_h.sum()) == 468301331
    return n14_h


def init_J14(N, n14_h, mu32, D32):
    """Exact base J^(0)[1..13] (full) + J^(0)[14]_h (XOR-half (2, P[13])) from N[0..14]."""
    d_i, m_i = int(D32), int(mu32)
    D16 = np.int16(d_i)
    assert 5 * d_i <= 32767 and 14 * m_i <= 32767
    j14_h = n14_h.astype(np.int16)
    j14_h *= D16
    j14_h -= np.int16(14 * m_i)
    j13_ev = drop_i16(j14_h.reshape(2, P[13]), 1)
    f12 = flip(12)
    j13_drop = np.empty((4, P[12]), np.int16)
    j13_drop[0] = j13_ev[0]
    j13_drop[2] = j13_ev[1]
    j13_drop[1] = j13_ev[0][f12]
    j13_drop[3] = j13_ev[1][f12]
    del j13_ev, f12
    J = {}
    z13 = N[13].astype(np.int16)
    z13 *= D16
    z13 -= np.int16(13 * m_i)
    np.maximum(z13, j13_drop.ravel(), out=z13)
    del j13_drop
    J[13] = z13
    for k in range(12, 0, -1):
        z = N[k].astype(np.int16)
        z *= D16
        z -= np.int16(k * m_i)
        v = drop_i16(J[k + 1].reshape(-1, 4), 1).ravel()
        J[k] = v if k < 5 else np.maximum(z, v)
    return J, j14_h


# ==================== MULTILOOP LOCAL STOPPED FOLDS (K=14 XOR-HALF, K_gap=13/14, K_ext=15/16/17) ====================


class CGScratch14:
    """Single cache-line-staggered zero-mmap scratch pool for closed_gap_half_k14 (K_gap in {6, 13, 14})."""

    def __init__(self, K_gap=14):
        pad = 192
        top_sz = P[12] if K_gap >= 14 else max(256, (P[K_gap] // 2) // 2)
        bct_sz = 1 << 21 if K_gap >= 13 else (1 << 12)
        cand_sz = max(P[min(12, K_gap)], top_sz // 2)
        c32_sz = 1 << 20 if K_gap >= 13 else (1 << 12)
        av_sz = max(1, top_sz // 4)
        tot = (
            (top_sz + pad)
            + (bct_sz + pad)
            + (cand_sz + pad)
            + (2 * c32_sz + pad)
            + (2 * av_sz + pad)
            + (av_sz + pad)
            + 256
        )
        self._pool = np.empty(tot, np.int16)
        p = 0
        self.zc = self._pool[p : p + top_sz]
        p += top_sz + pad
        self.bct = self._pool[p : p + bct_sz]
        p += bct_sz + pad
        self.cand = self._pool[p : p + cand_sz]
        p += cand_sz + pad
        if p & 1:
            p += 1
        self.c32 = self._pool[p : p + 2 * c32_sz].view(np.int32)
        p += 2 * c32_sz + pad
        if p & 1:
            p += 1
        self.av_s32 = self._pool[p : p + 2 * av_sz].view(np.int32)
        p += 2 * av_sz + pad
        self.av_i16 = self._pool[p : p + av_sz]


def closed_gap_half_k14(
    N, J, J_top_h, F_prev, K_gap, r_gap, c_max, mu32, D32, scratch,
    t_ret=3, save_t_max=2, save_t_deep=4, deep_c_max=9,
    in_pass_skip=True, j_dominates_n=True,
):
    d_i, m_i = int(D32), int(mu32)
    D16 = np.int16(d_i)
    neg_mu16 = np.int16(-m_i)
    B_w = {}
    for w in range(5, min(r_gap, 8) + 1):
        bw32 = N[w].astype(np.int32) * d_i - w * m_i
        bmn, bmx = int(bw32.min()), int(bw32.max())
        assert -32768 <= bmn <= bmx <= 32767
        B_w[w] = (bw32.astype(np.int16), bmn, bmx)
    N_bonus = {}
    for j in range(6, r_gap + 1):
        nb32 = N[j - 1].astype(np.int32) * d_i + (d_i - (j + 1) * m_i)
        nb_min, nb_max = int(nb32.min()), int(nb32.max())
        assert -32768 <= nb_min <= nb_max <= 32767
        N_bonus[j] = (nb32.astype(np.int16), nb_min, nb_max)

    F0 = []
    for t in range(r_gap + 1):
        z = N[t].astype(np.int32) * d_i - t * m_i
        if t >= 1 and t in J:
            np.maximum(z, J[t].astype(np.int32), out=z)
        F0.append(pack(z))
    for t in reversed(range(r_gap)):
        np.maximum(F0[t], drop_i16(F0[t + 1].reshape(-1, 4), 1).ravel(), out=F0[t])

    F_ret = [F0[:t_ret]]
    F_save = [None]
    prev_layer = F0
    jt_bounds = {t: (int(J[t].min()), int(J[t].max())) for t in range(1, min(r_gap + 1, 14)) if t in J}

    for c in range(1, c_max + 1):
        m = min(K_gap - c, r_gap)
        pc_h = P[c] // 2
        pc1_h = P[c - 1] // 2 if c >= 2 else 1
        pl_min = [int(prev_layer[t].min()) for t in range(m + 1)]
        pl_max = [int(prev_layer[t].max()) for t in range(m + 1)]
        for t in range(m + 1):
            assert -32768 <= pl_min[t] - m_i

        Z_prev_ref = [None] * (m + 1)
        z_prev_min = [0] * (m + 1)

        def eval_t_slice(t, x_sl, pc_sub, out_z=None):
            pt = P[t]
            ct = c + t
            if out_z is not None:
                z = out_z[: pc_sub * pt].reshape(pc_sub, pt)
            else:
                z = np.empty((pc_sub, pt), np.int16)
            if c == 1:
                cb = scratch.cand[:pt]
                np.add(prev_layer[t], neg_mu16, out=cb)
                z[:] = cb[None, :]
            else:
                xp_sl = slice(x_sl.start // 4, x_sl.stop // 4)
                src = prev_layer[t].reshape(pc1_h, pt)[xp_sl]
                cb = scratch.cand[: src.size].reshape(src.shape) if src.size <= scratch.cand.size else np.empty_like(src)
                np.add(src, neg_mu16, out=cb)
                z.reshape(pc_sub // 4, 4, pt)[:] = cb[:, None, :]

            if (not j_dominates_n or ct < 5) and ct < len(N):
                n_h = N[ct].reshape(4, -1)[::2].reshape(pc_h, pt)[x_sl]
                ct_off = np.int16(ct * m_i)
                y_step = max(1, min(pt, scratch.bct.size // pc_sub))
                for y0 in range(0, pt, y_step):
                    y1 = min(pt, y0 + y_step)
                    b_ct = scratch.bct[: pc_sub * (y1 - y0)].reshape(pc_sub, y1 - y0)
                    np.copyto(b_ct, n_h[:, y0:y1], casting="unsafe")
                    b_ct *= D16
                    b_ct -= ct_off
                    np.maximum(z[:, y0:y1], b_ct, out=z[:, y0:y1])
            if ct == K_gap and J_top_h is not None:
                j_h = J_top_h.reshape(pc_h, pt)[x_sl]
                np.maximum(z, j_h, out=z)
            elif ct in J:
                j_h = J[ct].reshape(4, -1)[::2].reshape(pc_h, pt)[x_sl]
                np.maximum(z, j_h, out=z)

            if c == 1:
                for j in range(1, t + 1):
                    u = z.reshape(pc_sub, P[j - 1], 4, P[t - j])
                    if j < 6:
                        bonus = d_i - (j + 1) * m_i
                        assert -32768 <= pl_min[t - j] + bonus <= pl_max[t - j] + bonus <= 32767
                        cb = scratch.cand[: P[t - j]]
                        np.add(prev_layer[t - j], np.int16(bonus), out=cb)
                        cand = cb[None, :]
                    else:
                        nb, nb_min, nb_max = N_bonus[j]
                        assert pl_max[t - j] + nb_max <= 32767
                        if -32768 <= pl_min[t - j] + nb_min:
                            n_c = P[j - 1] * P[t - j]
                            cand = (scratch.cand[:n_c] if n_c <= scratch.cand.size else np.empty(n_c, np.int16)).reshape(P[j - 1], P[t - j])
                            np.add(prev_layer[t - j][None, :], nb[:, None], out=cand)
                        else:
                            c32 = prev_layer[t - j].astype(np.int32)[None, :] + nb.astype(np.int32)[:, None]
                            np.maximum(c32, -32768, out=c32)
                            cand = c32.astype(np.int16)
                    for op_idx in range(x_sl.start, x_sl.stop):
                        op = 2 * op_idx
                        for cl in range(4):
                            if pair[op, cl]:
                                np.maximum(u[op_idx - x_sl.start, :, cl], cand, out=u[op_idx - x_sl.start, :, cl])
            else:
                xp_sl = slice(x_sl.start // 4, x_sl.stop // 4)
                for j in range(1, t + 1):
                    u = z.reshape(pc_sub // 4, 4, P[j - 1], 4, P[t - j])
                    src_v = prev_layer[t - j].reshape(pc1_h, P[t - j])[xp_sl]
                    if j < 6:
                        bonus = d_i - (j + 1) * m_i
                        assert -32768 <= pl_min[t - j] + bonus <= pl_max[t - j] + bonus <= 32767
                        cb = scratch.cand[: src_v.size].reshape(src_v.shape) if src_v.size <= scratch.cand.size else np.empty_like(src_v)
                        np.add(src_v, np.int16(bonus), out=cb)
                        cand = cb[:, None, :]
                    else:
                        nb, nb_min, nb_max = N_bonus[j]
                        assert pl_max[t - j] + nb_max <= 32767
                        n_c = src_v.shape[0] * P[j - 1] * P[t - j]
                        if -32768 <= pl_min[t - j] + nb_min:
                            cand = (scratch.cand[:n_c] if n_c <= scratch.cand.size else np.empty(n_c, np.int16)).reshape(src_v.shape[0], P[j - 1], P[t - j])
                            np.add(src_v[:, None, :], nb[None, :, None], out=cand)
                        else:
                            c32 = src_v.astype(np.int32)[:, None, :] + nb.astype(np.int32)[None, :, None]
                            np.maximum(c32, -32768, out=c32)
                            cand = c32.astype(np.int16)
                    for op, cl in PAIRS:
                        np.maximum(u[:, op, :, cl], cand, out=u[:, op, :, cl])

            # In-pass skip: discard Y[0] -> Z[t-1](X, Y[1:]) - mu (strictly decreasing t, zero extra reads, acyclic!)
            if in_pass_skip and t >= 1 and Z_prev_ref[t - 1] is not None:
                zp = Z_prev_ref[t - 1][x_sl]
                if z_prev_min[t - 1] - m_i >= -32768:
                    cb = scratch.cand[: zp.size].reshape(zp.shape) if zp.size <= scratch.cand.size else np.empty_like(zp)
                    np.add(zp, neg_mu16, out=cb)
                else:
                    c32 = zp.astype(np.int32) - m_i
                    np.maximum(c32, -32768, out=c32)
                    cb = c32.astype(np.int16)
                zv = z.reshape(pc_sub, 4, P[t - 1])
                np.maximum(zv, cb[:, None, :], out=zv)
            # In-pass ML2: fold Y[:w] (5<=w<=min(t,8)) into gap -> B[w](Y[:w]) + Z[t-w](X, Y[w:])
            for w in range(5, min(t, 8) + 1):
                zp = Z_prev_ref[t - w]
                if zp is None:
                    continue
                zps = zp[x_sl]
                bw, bmn, bmx = B_w[w]
                assert int(zps.max()) + bmx <= 32767
                pw, pr = P[w], P[t - w]
                zv = z.reshape(pc_sub, pw, pr)
                if z_prev_min[t - w] + bmn >= -32768:
                    r_step = min(pc_sub, max(1, scratch.bct.size // (pw * pr)))
                    if r_step >= 1 and pw * pr <= scratch.bct.size:
                        for r0 in range(0, pc_sub, r_step):
                            r1 = min(pc_sub, r0 + r_step)
                            cb = scratch.bct[: (r1 - r0) * pw * pr].reshape(r1 - r0, pw, pr)
                            np.add(bw[None, :, None], zps[r0:r1, None, :], out=cb)
                            np.maximum(zv[r0:r1], cb, out=zv[r0:r1])
                    else:
                        w_step = max(1, scratch.bct.size // pr)
                        for r0 in range(pc_sub):
                            for w0 in range(0, pw, w_step):
                                w1 = min(pw, w0 + w_step)
                                cb = scratch.bct[: (w1 - w0) * pr].reshape(w1 - w0, pr)
                                np.add(bw[w0:w1, None], zps[r0, None, :], out=cb)
                                np.maximum(zv[r0, w0:w1], cb, out=zv[r0, w0:w1])
                else:
                    w_step = max(1, min(pw, scratch.c32.size // pr, scratch.bct.size // pr))
                    for r0 in range(pc_sub):
                        zr = zps[r0].astype(np.int32)
                        for w0 in range(0, pw, w_step):
                            w1 = min(pw, w0 + w_step)
                            ne = (w1 - w0) * pr
                            c32 = scratch.c32[:ne].reshape(w1 - w0, pr)
                            np.add(bw[w0:w1].astype(np.int32)[:, None], zr[None, :], out=c32)
                            np.maximum(c32, -32768, out=c32)
                            cb = scratch.bct[:ne].reshape(w1 - w0, pr)
                            cb[:] = c32
                            np.maximum(zv[r0, w0:w1], cb, out=zv[r0, w0:w1])

            if F_prev is not None and c < len(F_prev) and F_prev[c] is not None:
                if t >= 1 and t - 1 < len(F_prev[c]):
                    fp = F_prev[c][t - 1].reshape(pc_h, P[t - 1])[x_sl]
                    assert -32768 <= int(fp.min()) - m_i
                    cb = scratch.cand[: fp.size].reshape(fp.shape) if fp.size <= scratch.cand.size else np.empty_like(fp)
                    np.add(fp, neg_mu16, out=cb)
                    zv = z.reshape(pc_sub, 4, P[t - 1])
                    np.maximum(zv, cb[:, None, :], out=zv)
                for w in range(5, min(t, 8) + 1):
                    if t - w >= len(F_prev[c]):
                        continue
                    fpw = F_prev[c][t - w].reshape(pc_h, P[t - w])[x_sl]
                    bw, bmn, bmx = B_w[w]
                    assert int(fpw.max()) + bmx <= 32767
                    pw, pr = P[w], P[t - w]
                    zv = z.reshape(pc_sub, pw, pr)
                    w_step = max(1, min(pw, scratch.c32.size // pr, scratch.bct.size // pr))
                    fpw_mn = int(fpw.min())
                    if fpw_mn + bmn >= -32768:
                        for r0 in range(pc_sub):
                            for w0 in range(0, pw, w_step):
                                w1 = min(pw, w0 + w_step)
                                cb = scratch.bct[: (w1 - w0) * pr].reshape(w1 - w0, pr)
                                np.add(bw[w0:w1, None], fpw[r0, None, :], out=cb)
                                np.maximum(zv[r0, w0:w1], cb, out=zv[r0, w0:w1])
                    else:
                        for r0 in range(pc_sub):
                            fr = fpw[r0].astype(np.int32)
                            for w0 in range(0, pw, w_step):
                                w1 = min(pw, w0 + w_step)
                                ne = (w1 - w0) * pr
                                c32 = scratch.c32[:ne].reshape(w1 - w0, pr)
                                np.add(bw[w0:w1].astype(np.int32)[:, None], fr[None, :], out=c32)
                                np.maximum(c32, -32768, out=c32)
                                cb = scratch.bct[:ne].reshape(w1 - w0, pr)
                                cb[:] = c32
                                np.maximum(zv[r0, w0:w1], cb, out=zv[r0, w0:w1])
                if t >= 1 and t in J and len(F_prev[c]) >= 1:
                    fp0 = F_prev[c][0][x_sl]
                    jt = J[t]
                    fp0_mn, fp0_mx = int(fp0.min()), int(fp0.max())
                    jt_mn, jt_mx = jt_bounds[t]
                    assert fp0_mx + jt_mx <= 32767
                    if fp0_mn + jt_mn >= -32768:
                        if pc_sub * pt <= scratch.bct.size:
                            cb = scratch.bct[: pc_sub * pt].reshape(pc_sub, pt)
                            np.add(fp0[:, None], jt[None, :], out=cb)
                            np.maximum(z, cb, out=z)
                        else:
                            r_step = min(pc_sub, max(1, scratch.bct.size // min(pt, scratch.bct.size)))
                            y_step = max(1, scratch.bct.size // r_step)
                            for r0 in range(0, pc_sub, r_step):
                                r1 = min(pc_sub, r0 + r_step)
                                dr = r1 - r0
                                fp_s = fp0[r0:r1, None]
                                for y0 in range(0, pt, y_step):
                                    y1 = min(pt, y0 + y_step)
                                    dy = y1 - y0
                                    cb = scratch.bct[: dr * dy].reshape(dr, dy)
                                    np.add(fp_s, jt[None, y0:y1], out=cb)
                                    np.maximum(z[r0:r1, y0:y1], cb, out=z[r0:r1, y0:y1])
                    else:
                        r_step = min(pc_sub, max(1, scratch.c32.size // min(pt, scratch.c32.size)))
                        y_step = max(1, scratch.c32.size // r_step)
                        for r0 in range(0, pc_sub, r_step):
                            r1 = min(pc_sub, r0 + r_step)
                            dr = r1 - r0
                            fp_s = fp0[r0:r1].astype(np.int32)[:, None]
                            for y0 in range(0, pt, y_step):
                                y1 = min(pt, y0 + y_step)
                                dy = y1 - y0
                                c32 = scratch.c32[: dr * dy].reshape(dr, dy)
                                np.add(fp_s, jt[y0:y1][None, :], out=c32)
                                np.maximum(c32, -32768, out=c32)
                                cb = scratch.bct[: dr * dy].reshape(dr, dy)
                                cb[:] = c32
                                np.maximum(z[r0:r1, y0:y1], cb, out=z[r0:r1, y0:y1])
            return z

        has_top = c + m == K_gap
        t_store_max = m - 1 if has_top else m
        Z = []
        for t in range(t_store_max + 1):
            zt = eval_t_slice(t, slice(0, pc_h), pc_h)
            Z.append(zt)
            Z_prev_ref[t] = zt
            z_prev_min[t] = int(zt.min())
        if has_top:
            max_rows = max(1, scratch.zc.size // P[m])
            step = min(pc_h, max_rows)
            if c >= 2:
                step = max(4, (step // 4) * 4)
            assert pc_h % step == 0
            for xs in range(0, pc_h, step):
                xe = xs + step
                use_buf = scratch.zc if step * P[m] <= scratch.zc.size else None
                zc = eval_t_slice(m, slice(xs, xe), step, out_z=use_buf)
                zv = zc.reshape(step, P[m - 1], 4)
                n_el = step * P[m - 1]
                s = scratch.av_s32[:n_el].reshape(step, P[m - 1]) if n_el <= scratch.av_s32.size else np.empty((step, P[m - 1]), np.int32)
                s[:] = zv[:, :, 0]
                s += zv[:, :, 1]
                s += zv[:, :, 2]
                s += zv[:, :, 3]
                s >>= 2
                av = scratch.av_i16[:n_el].reshape(step, P[m - 1]) if n_el <= scratch.av_i16.size else np.empty((step, P[m - 1]), np.int16)
                av[:] = s
                np.maximum(Z[m - 1][xs:xe], av, out=Z[m - 1][xs:xe])
                del zc
        if F_prev is not None and c < len(F_prev):
            F_prev[c] = None
        for t in reversed(range(t_store_max)):
            n_el = pc_h * P[t]
            zv = Z[t + 1].reshape(pc_h, P[t], 4)
            s = scratch.av_s32[:n_el].reshape(pc_h, P[t]) if n_el <= scratch.av_s32.size else np.empty((pc_h, P[t]), np.int32)
            s[:] = zv[:, :, 0]
            s += zv[:, :, 1]
            s += zv[:, :, 2]
            s += zv[:, :, 3]
            s >>= 2
            av = scratch.av_i16[:n_el].reshape(pc_h, P[t]) if n_el <= scratch.av_i16.size else np.empty((pc_h, P[t]), np.int16)
            av[:] = s
            np.maximum(Z[t], av, out=Z[t])
        packed = [zt.ravel() for zt in Z]
        del Z, Z_prev_ref
        F_ret.append(packed[:t_ret])
        st_lim = save_t_deep if c <= deep_c_max else save_t_max
        F_save.append(packed[: min(len(packed), st_lim)])
        prev_layer = packed
    return F_ret, F_save


def audit_closed_gap_engine(N, mu32, D32):
    """Bit-for-bit scalar recurrence audit of closed_gap_half_k14 (F_prev=None/!=None, ML1+ML3+skip, J_top_h XOR-half, j_dominates_n)."""
    d_i, m_i = int(D32), int(mu32)
    K_g, r_g, c_m = 6, 5, 5
    rng = np.random.default_rng(4471250)
    J_rand = {}
    for k in range(1, K_g + 1):
        jr = rng.integers(-6000, 1000, size=P[k], dtype=np.int16)
        fk = flip(k)
        J_rand[k] = np.maximum(jr, jr[fk])

    def run_scalar_cg(J_in, Fp_in):
        F0 = []
        for t in range(r_g + 1):
            arr = []
            for y in range(P[t]):
                v = int(N[t][y]) * d_i - t * m_i
                if t >= 1 and t in J_in and int(J_in[t][y]) > v:
                    v = int(J_in[t][y])
                arr.append(v)
            F0.append(arr)
        for t in reversed(range(r_g)):
            for y in range(P[t]):
                av = sum(F0[t + 1][4 * y + b] for b in range(4)) >> 2
                if av > F0[t][y]:
                    F0[t][y] = av
        layers = [F0]
        for c in range(1, c_m + 1):
            m = min(K_g - c, r_g)
            pc_h = P[c] // 2
            cur = []
            for t in range(m + 1):
                pt = P[t]
                row_vals = []
                for xh in range(pc_h):
                    x_lead = (xh // P[c - 1]) * 2
                    x_full = x_lead * P[c - 1] + (xh % P[c - 1])
                    x_last = x_full & 3
                    x_pre = x_full >> 2
                    if c == 1:
                        xh_pre = 0
                    else:
                        xh_pre = ((x_pre >> (2 * (c - 2))) // 2) * P[c - 2] + (x_pre & (P[c - 2] - 1))
                    for y in range(pt):
                        ct = c + t
                        xy = (x_full << (2 * t)) | y
                        best = (
                            (layers[c - 1][t][y] if c == 1 else layers[c - 1][t][xh_pre * pt + y])
                            - m_i
                        )
                        bv = int(N[ct][xy]) * d_i - ct * m_i
                        if bv > best:
                            best = bv
                        if ct in J_in and int(J_in[ct][xy]) > best:
                            best = int(J_in[ct][xy])
                        for j in range(1, t + 1):
                            rem = t - j
                            y_j = (y >> (2 * rem)) & 3
                            if pair[x_last, y_j]:
                                y_rem = y & (P[rem] - 1)
                                base = (
                                    layers[c - 1][rem][y_rem]
                                    if c == 1
                                    else layers[c - 1][rem][xh_pre * P[rem] + y_rem]
                                )
                                if j < 6:
                                    bon = d_i - (j + 1) * m_i
                                else:
                                    sk = y >> (2 * (rem + 1))
                                    bon = int(N[j - 1][sk]) * d_i + d_i - (j + 1) * m_i
                                val = max(-32768, base + bon)
                                if val > best:
                                    best = val
                        if t >= 1:
                            v_ip = max(-32768, cur[t - 1][xh * P[t - 1] + (y & (P[t - 1] - 1))] - m_i)
                            if v_ip > best:
                                best = v_ip
                        for w in range(5, min(t, 8) + 1):
                            pr = P[t - w]
                            bw_v = int(N[w][y >> (2 * (t - w))]) * d_i - w * m_i
                            v_m2 = max(-32768, bw_v + cur[t - w][xh * pr + (y & (pr - 1))])
                            if v_m2 > best:
                                best = v_m2
                        if Fp_in is not None and c < len(Fp_in) and Fp_in[c] is not None:
                            if t >= 1 and t - 1 < len(Fp_in[c]):
                                v_sk = int(Fp_in[c][t - 1][xh * P[t - 1] + (y & (P[t - 1] - 1))]) - m_i
                                if v_sk > best:
                                    best = v_sk
                            for w in range(5, min(t, 8) + 1):
                                if t - w < len(Fp_in[c]):
                                    pr = P[t - w]
                                    bw_v = int(N[w][y >> (2 * (t - w))]) * d_i - w * m_i
                                    v_m2c = max(-32768, bw_v + int(Fp_in[c][t - w][xh * pr + (y & (pr - 1))]))
                                    if v_m2c > best:
                                        best = v_m2c
                            if t >= 1 and t in J_in and len(Fp_in[c]) >= 1:
                                v_m3 = max(-32768, int(Fp_in[c][0][xh]) + int(J_in[t][y]))
                                if v_m3 > best:
                                    best = v_m3
                        row_vals.append(best)
                cur.append(row_vals)
            for t in reversed(range(m)):
                pt = P[t]
                for xh in range(pc_h):
                    for y in range(pt):
                        idx = xh * pt + y
                        av = sum(cur[t + 1][xh * P[t + 1] + 4 * y + b] for b in range(4)) >> 2
                        if av > cur[t][idx]:
                            cur[t][idx] = av
            layers.append(cur)
        return layers

    sc = CGScratch14(K_g)
    J_top_h = J_rand[K_g].reshape(4, -1)[::2].copy()
    J_sub = {k: J_rand[k] for k in range(1, K_g)}
    Fr0, Fs0 = closed_gap_half_k14(N, J_sub, J_top_h, None, K_g, r_g, c_m, mu32, D32, sc, t_ret=3, save_t_max=2, save_t_deep=4, deep_c_max=3, in_pass_skip=True, j_dominates_n=False)
    ref0 = run_scalar_cg(J_rand, None)
    for c in range(c_m + 1):
        for t in range(len(Fr0[c])):
            assert list(Fr0[c][t].tolist()) == ref0[c][t], f"CG0 mismatch c={c} t={t}"

    Fp_copy = [list(x) if x is not None else None for x in Fs0]
    Fr1, Fs1 = closed_gap_half_k14(N, J_sub, J_top_h, Fs0, K_g, r_g, c_m, mu32, D32, sc, t_ret=3, save_t_max=2, save_t_deep=4, deep_c_max=3, in_pass_skip=True, j_dominates_n=False)
    ref1 = run_scalar_cg(J_rand, Fp_copy)
    for c in range(c_m + 1):
        for t in range(len(Fr1[c])):
            assert list(Fr1[c][t].tolist()) == ref1[c][t], f"CG1 mismatch c={c} t={t}"

    J_dom = {}
    for k in range(K_g, 0, -1):
        z = N[k].astype(np.int32) * d_i - k * m_i
        if k >= 5:
            z = np.maximum(z, J_rand[k].astype(np.int32))
        else:
            z = drop_i16(J_dom[k + 1].reshape(-1, 4), 1).ravel().astype(np.int32)
        J_dom[k] = pack(z)
    J_dom_top_h = J_dom[K_g].reshape(4, -1)[::2].copy()
    J_dom_sub = {k: J_dom[k] for k in range(1, K_g)}
    Fp_a = [list(x) if x is not None else None for x in Fs1]
    Fp_b = [list(x) if x is not None else None for x in Fs1]
    Fr_f, _ = closed_gap_half_k14(N, J_dom_sub, J_dom_top_h, Fp_a, K_g, r_g, c_m, mu32, D32, sc, t_ret=3, save_t_max=2, save_t_deep=4, deep_c_max=3, in_pass_skip=True, j_dominates_n=False)
    Fr_t, _ = closed_gap_half_k14(N, J_dom_sub, J_dom_top_h, Fp_b, K_g, r_g, c_m, mu32, D32, sc, t_ret=3, save_t_max=2, save_t_deep=4, deep_c_max=3, in_pass_skip=True, j_dominates_n=True)
    for c in range(c_m + 1):
        for t in range(len(Fr_f[c])):
            assert np.array_equal(Fr_f[c][t], Fr_t[c][t]), f"CG dom mismatch c={c} t={t}"
    log("audit_closed_gap passed (F_prev=None/!=None, ML1+ML3+skip, J_top_h XOR-half, j_dominates_n)")


def _eval_scalar_k14(k, s_word, K_ext, splits_by_k, F_ret, J, J14_h, N, N14_h, d_i, m_i):
    """Top-level recursive scalar evaluator (zero closure cycles) for live K=14 Strided-GS audit (k=14..K_ext)."""
    fm14 = (P[14] - 1) // 3
    best = -1000000000
    for c, t in splits_by_k[k]:
        w = k - c - t
        x = s_word >> (2 * (k - c))
        mid = (s_word >> (2 * t)) & (P[w] - 1)
        y = s_word & (P[t] - 1)
        if (x >> (2 * (c - 1))) % 2 == 1:
            x = x ^ ((P[c] - 1) // 3)
            y = y ^ ((P[t] - 1) // 3)
        xh = ((x >> (2 * (c - 1))) // 2) * P[c - 1] + (x & (P[c - 1] - 1))
        fv = int(F_ret[c][t][xh * P[t] + y])
        if t == 0:
            if w == 14:
                lead = mid >> 26
                if lead % 2 == 1:
                    mid = mid ^ fm14
                    lead = mid >> 26
                wv = int(J14_h[lead // 2, mid & (P[13] - 1)])
            else:
                wv = int(J[w][mid])
        else:
            if w == 14:
                lead = mid >> 26
                if lead % 2 == 1:
                    mid = mid ^ fm14
                    lead = mid >> 26
                wv = int(N14_h[lead // 2, mid & (P[13] - 1)]) * d_i - w * m_i
            else:
                wv = int(N[w][mid]) * d_i - w * m_i
        val = fv + wv
        if val > best:
            best = val
    if k < K_ext:
        av = sum(
            _eval_scalar_k14(k + 1, (s_word << 2) | bn, K_ext, splits_by_k, F_ret, J, J14_h, N, N14_h, d_i, m_i)
            for bn in range(4)
        ) >> 2
        if av > best:
            best = av
    return best


def extend_j14_vec8_gs(
    N, N14_h, J, J14_h, F_ret, K_ext, mu32, D32,
    w17_pairs, w16_pairs, w15_pairs, w14_pairs,
    n_batches=64, n_rblk16=2, n_rblk17=8, audit_batch=None, c_max17=None,
    live_all_j=True, strided_qlow=True,
):
    assert K_ext in (15, 16, 17)
    d_i, m_i = int(D32), int(mu32)
    D16 = np.int16(d_i)
    c_max = len(F_ret) - 1
    b = 6
    pb_h = P[b - 1]
    total_q = 2 * pb_h
    fmask_b = (P[b] - 1) // 3
    flip_by_len = {L: flip(L) for L in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10)}
    fm_by_d = {d: (P[d] - 1) // 3 for d in range(1, 7)}

    ks = tuple(range(14, K_ext + 1))
    cache = {}
    d_store = {}
    f_cache = {}
    splits_by_k = {}
    p_sets = {14: set(w14_pairs), 15: set(w15_pairs), 16: set(w16_pairs), 17: set(w17_pairs)}

    f_bounds = {}
    max_f_for_w = {}
    j_bounds = {w: (int(J[w].min()), int(J[w].max())) for w in range(1, 14)}
    j_bounds[14] = (int(J14_h.min()), int(J14_h.max()))
    j_max_live = {w: j_bounds[w][1] for w in range(1, 15)}
    n_bounds = {w: (-w * m_i, int(N[w].max()) * d_i - w * m_i) for w in range(5, 14)}
    n_bounds[14] = (-14 * m_i, 5 * d_i - 14 * m_i)

    for k in ks:
        cm_k = min(c_max, c_max17) if (k == 17 and c_max17 is not None) else c_max
        splits = [(c, 0) for c in range(max(1, k - 14), min(cm_k, k - 3) + 1)]
        pset = p_sets[k]
        for c in range(1, cm_k + 1):
            for t in (1, 2):
                w = k - c - t
                if (w, t) in pset and t < len(F_ret[c]):
                    splits.append((c, t))
        splits_by_k[k] = splits
        for c, t in splits:
            w = k - c - t
            if (c, t) not in f_cache:
                ft_arr = F_ret[c][t].reshape(P[c] // 2, P[t]).T.copy()
                f_cache[c, t] = ft_arr
                f_bounds[c, t] = (int(ft_arr.min()), int(ft_arr.max()))
            fmn, fmx = f_bounds[c, t]
            if t == 0:
                if w not in max_f_for_w or fmx > max_f_for_w[w]:
                    max_f_for_w[w] = fmx
            wmn, wmx = j_bounds[w] if t == 0 else n_bounds[w]
            assert -32768 <= fmn + wmn and fmx + wmx <= 32767
            if w == 14:
                continue
            if not (w >= 12 and t > 0) and (w, t) not in cache:
                src = J[w] if t == 0 else (N[w].astype(np.int16) * D16 - np.int16(w * m_i))
                if t == 2:
                    cache[w, t] = src.reshape(1, 1, -1)
                elif t == 0:
                    dt = max(0, b - (K_ext - w)) if w >= 11 else 0
                    d_store[w] = dt
                    cache[w, t] = src.reshape(P[dt], -1, 16).transpose(0, 2, 1).copy()
                else:
                    dt = max(0, b - (K_ext - w - 1)) if w >= 11 else 0
                    d_store[(w, t)] = dt
                    cache[w, t] = src.reshape(P[dt], -1, 4).transpose(0, 2, 1).copy()
                del src

    data = {}
    for k in ks:
        terms = []
        for c, t in splits_by_k[k]:
            d = max(0, b - c)
            w = k - c - t
            f_T = f_cache[c, t]
            if w == 14:
                assert 1 <= d <= 5
                terms.append((c, t, d, 14, None, 0, None, f_T))
            elif w >= 12 and t > 0:
                terms.append((c, t, d, w, None, 0, N[w].reshape(P[d], -1, P[2 - t]), f_T))
            elif t == 2:
                terms.append((c, t, d, w, cache[w, t].reshape(1, P[d], -1).transpose(1, 0, 2), 0, None, f_T))
            else:
                dt = d_store[w] if t == 0 else d_store[(w, t)]
                cw = cache[w, t]
                if d == dt:
                    terms.append((c, t, d, w, cw, 0, None, f_T))
                elif d > dt:
                    terms.append((c, t, d, w, cw.reshape(P[dt], P[2 - t], P[d - dt], -1), d - dt, None, f_T))
                else:
                    terms.append((c, t, d, w, cw.transpose(1, 0, 2).reshape(P[2 - t], P[d], -1).transpose(1, 0, 2), 0, None, f_T))
        data[k] = terms

    f_3d = {}
    for k_f in ks:
        for c, t, d, w, a, de, nw, f_T in data[k_f]:
            m = P[max(0, c - b)]
            if m > 1 and (c, t) not in f_3d:
                assert d == 0
                f_3d[c, t] = f_T.reshape(P[t], total_q, m)

    j14_rows = J14_h.reshape(total_q, P[8])
    j14_views = {d: J14_h.reshape(2 * P[d - 1], P[12 - d], 16) for d in (3, 4, 5)}
    n14_views_t1 = {d: N14_h.reshape(2 * P[d - 1], P[13 - d], 4) for d in (4, 5)}
    n14_views_t2 = {d: N14_h.reshape(2 * P[d - 1], P[14 - d]) for d in (4, 5)}
    j_v = {w: J[w].reshape(P[b], P[w - b]) for w in range(7, 14)}
    c_live_big = []
    c_live_small = []
    for w in range(3, 14):
        if (w, 0) in cache:
            if w >= 8:
                dtw = d_store[w]
                shw = 2 * (b - dtw)
                mskw = P[b - dtw] - 1
                cv = cache[w, 0].reshape(P[dtw], 16, P[b - dtw], P[w - 8])
                c_live_big.append((w, shw, mskw, cv, j_v[w]))
            else:
                c_live_small.append(w)

    stride = 256
    n_qhi = 8
    pad = 192
    r14_len = P[8] // 16
    r15_len = P[9] // 16
    r16_len = (P[10] // 16) // n_rblk16
    r17_len = (P[11] // 16) // n_rblk17
    sz14 = 4 * n_qhi * r14_len
    sz15 = 4 * n_qhi * r15_len
    sz16 = 4 * n_qhi * r16_len if K_ext >= 16 else 0
    sz17 = 4 * n_qhi * r17_len if K_ext >= 17 else 0
    tot_p = 2 * (sz14 + pad) + (4 * sz14 + pad)
    tot_p += 2 * (sz15 + pad) + 2 * (n_qhi * r15_len + pad) + (sz15 + pad)
    if K_ext >= 16:
        tot_p += 2 * (sz16 + pad) + 2 * (n_qhi * r16_len + pad) + (4 * n_qhi * (P[10] // 16) + pad)
    if K_ext >= 17:
        tot_p += 2 * (sz17 + pad) + 2 * (n_qhi * r17_len + pad) + (4 * n_qhi * (P[11] // 16) + pad)
    pool = np.empty(tot_p + 1024, np.int16)
    pos_p = 0

    def alloc_i16(shape):
        nonlocal pos_p
        n = 1
        for ds in shape:
            n *= ds
        arr = pool[pos_p : pos_p + n].reshape(shape)
        pos_p += n + pad
        return arr

    def alloc_i32(shape):
        nonlocal pos_p
        if pos_p & 1:
            pos_p += 1
        n = 1
        for ds in shape:
            n *= ds
        arr = pool[pos_p : pos_p + 2 * n].view(np.int32).reshape(shape)
        pos_p += 2 * n + pad
        return arr

    z14_8 = alloc_i16((4, n_qhi, r14_len))
    tmp14_8 = alloc_i16((4, n_qhi, r14_len))
    out14_16 = alloc_i16((16, n_qhi, r14_len))
    z15_8 = alloc_i16((4, n_qhi, r15_len))
    tmp15_8 = alloc_i16((4, n_qhi, r15_len))
    s32_15_8 = alloc_i32((n_qhi, r15_len))
    prev15_8 = alloc_i16((4, n_qhi, r15_len))
    if K_ext >= 16:
        z16_8 = alloc_i16((4, n_qhi, r16_len))
        tmp16_8 = alloc_i16((4, n_qhi, r16_len))
        s32_16_8 = alloc_i32((n_qhi, r16_len))
        prev16_8 = alloc_i16((4, n_qhi, P[10] // 16))
    if K_ext >= 17:
        z17_8 = alloc_i16((4, n_qhi, r17_len))
        tmp17_8 = alloc_i16((4, n_qhi, r17_len))
        s32_17_8 = alloc_i32((n_qhi, r17_len))
        prev17_8 = alloc_i16((4, n_qhi, P[11] // 16))

    qh_offs = np.arange(n_qhi, dtype=np.int32) * stride
    nb = min(n_batches, total_q)
    assert stride % nb == 0
    n_qlow_per_b = stride // nb
    j14_upd = np.empty((n_qlow_per_b, n_qhi, P[8]), np.int16)
    buf_j14_d3 = np.empty((16, P[9]), np.int16) if K_ext >= 17 else None
    tmp_j14_d3 = np.empty((P[9], 16), np.int16) if K_ext >= 17 else None
    buf_j14_d4 = np.empty((16, P[8]), np.int16) if K_ext >= 16 else None
    tmp_j14_d4 = np.empty((P[8], 16), np.int16) if K_ext >= 16 else None
    buf_j14_d5 = [np.empty((16, P[7]), np.int16) for _ in range(4)]
    tmp_j14_d5 = np.empty((P[7], 16), np.int16)
    buf_n14_t2 = [np.empty((1, P[9]), np.int16) for _ in range(4)] if K_ext >= 17 else None
    tmp_n14_i8 = np.empty(P[9], np.int8) if K_ext >= 17 else None
    buf_n13_t2 = np.empty((1, P[9]), np.int16) if K_ext >= 17 else None
    buf_n12_t2 = np.empty((1, P[9]), np.int16) if K_ext >= 17 else None
    buf_n13_d5 = [np.empty((1, P[8]), np.int16) for _ in range(4)] if K_ext >= 16 else None
    buf_n12_d4 = np.empty((1, P[8]), np.int16) if K_ext >= 16 else None
    b_memo_d3 = {}
    b_memo = {}

    def get_aslice(a, d_extra, nw_v, w, t, d, qd, slot=0):
        if a is not None:
            return a[qd] if d_extra == 0 else a[qd >> (2 * d_extra), :, qd & (P[d_extra] - 1)]
        memo = b_memo_d3 if d <= 3 else b_memo
        key = (w, t, d, qd)
        sl = memo.get(key)
        if sl is not None:
            return sl
        if w == 14:
            lead = qd >> (2 * (d - 1))
            is_odd = (lead & 1) == 1
            qf = (qd ^ fm_by_d[d]) if is_odd else qd
            row_idx = ((qf >> (2 * (d - 1))) >> 1) * P[d - 1] + (qf & (P[d - 1] - 1))
            if t == 0:
                raw = j14_views[d][row_idx]
                if d == 3:
                    sl, tr = buf_j14_d3, tmp_j14_d3
                elif d == 4:
                    sl, tr = buf_j14_d4, tmp_j14_d4
                else:
                    sl, tr = buf_j14_d5[slot], tmp_j14_d5
                if not is_odd:
                    np.copyto(sl, raw.T)
                else:
                    np.take(raw, flip_by_len[12 - d], axis=0, out=tr)
                    np.copyto(sl, tr.T[flip_by_len[2]])
            elif t == 1:
                raw = n14_views_t1[d][row_idx]
                if not is_odd:
                    sl = np.ascontiguousarray(raw.T, dtype=np.int16)
                else:
                    sl = np.ascontiguousarray(raw.T[flip_by_len[1]][:, flip_by_len[13 - d]], dtype=np.int16)
                sl *= D16
                sl -= np.int16(14 * m_i)
            else:
                raw = n14_views_t2[d][row_idx]
                if d == 5 and buf_n14_t2 is not None:
                    sl = buf_n14_t2[slot]
                    if is_odd:
                        np.take(raw, flip_by_len[9], out=tmp_n14_i8)
                        np.copyto(sl[0], tmp_n14_i8, casting="unsafe")
                    else:
                        np.copyto(sl[0], raw, casting="unsafe")
                else:
                    sl = (raw[flip_by_len[14 - d]] if is_odd else raw).reshape(1, -1).astype(np.int16)
                sl *= D16
                sl -= np.int16(14 * m_i)
        else:
            raw = nw_v[qd]
            bw_off = np.int16(w * m_i)
            if w == 13 and t == 2 and d == 4 and buf_n13_t2 is not None:
                sl = buf_n13_t2
                np.copyto(sl[0], raw.ravel(), casting="unsafe")
            elif w == 12 and t == 2 and d == 3 and buf_n12_t2 is not None:
                sl = buf_n12_t2
                np.copyto(sl[0], raw.ravel(), casting="unsafe")
            elif w == 13 and t == 2 and d == 5 and buf_n13_d5 is not None:
                sl = buf_n13_d5[slot]
                np.copyto(sl[0], raw.ravel(), casting="unsafe")
            elif w == 12 and t == 2 and d == 4 and buf_n12_d4 is not None:
                sl = buf_n12_d4
                np.copyto(sl[0], raw.ravel(), casting="unsafe")
            else:
                sl = raw.reshape(1, -1).astype(np.int16) if t == 2 else np.ascontiguousarray(raw.T, dtype=np.int16)
            sl *= D16
            sl -= bw_off
        memo[key] = sl
        return sl

    def prep_terms(k_lvl, q_low, q_idx_8, n_rblk=1):
        res = []
        for c, t, d, w, a, d_extra, nw_v, f_T in data[k_lvl]:
            m = P[max(0, c - b)]
            if d <= 4:
                aslice = get_aslice(a, d_extra, nw_v, w, t, d, q_low & (P[d] - 1), 0)
                if m == 1:
                    fl = f_T[0, q_idx_8 // P[d]] if t == 0 else f_T[:, q_idx_8 // P[d]]
                    res.append((t, 1, True, aslice, fl))
                elif n_rblk > 1:
                    fl_raw = f_3d[c, t][0, q_idx_8] if t == 0 else f_3d[c, t][:, q_idx_8]
                    if m <= n_rblk:
                        res.append((t, m, True, aslice, fl_raw))
                    else:
                        mpb = m // n_rblk
                        if t == 0:
                            fl_rbs = [np.ascontiguousarray(fl_raw[:, rb * mpb : (rb + 1) * mpb]).ravel() for rb in range(n_rblk)]
                        elif t == 1:
                            fl_rbs = [np.ascontiguousarray(fl_raw[:, :, rb * mpb : (rb + 1) * mpb]).reshape(4, n_qhi * mpb) for rb in range(n_rblk)]
                        else:
                            fl_rbs = [[np.ascontiguousarray(fl_raw[4 * s : 4 * s + 4, :, rb * mpb : (rb + 1) * mpb]).reshape(4, n_qhi * mpb) for s in range(4)] for rb in range(n_rblk)]
                        res.append((t, m, True, aslice, fl_rbs))
                else:
                    fl_raw = f_3d[c, t][0, q_idx_8] if t == 0 else f_3d[c, t][:, q_idx_8]
                    if t == 0:
                        fl_p = np.ascontiguousarray(fl_raw).ravel()
                    elif t == 1:
                        fl_p = np.ascontiguousarray(fl_raw).reshape(4, n_qhi * m)
                    else:
                        fl_p = [np.ascontiguousarray(fl_raw[4 * s : 4 * s + 4]).reshape(4, n_qhi * m) for s in range(4)]
                    res.append((t, m, True, aslice, fl_p))
            else:
                a4 = [get_aslice(a, d_extra, nw_v, w, t, d, qh4 * 256 + q_low, qh4) for qh4 in range(4)]
                res.append((t, 1, False, a4, f_T[:, q_idx_8 // P[d]]))
        return res

    def eval_lvl_tiled(res, z_buf, tmp_buf, s32_buf, out_prev, r_len, n_rblk, p_above_4=None, store_16=False):
        for s_idx in range(4):
            s4 = 4 * s_idx
            for rb in range(n_rblk):
                r0 = rb * r_len
                r1 = r0 + r_len
                for i_t, (t, m, shared, aslice, fl) in enumerate(res):
                    dst = tmp_buf if i_t else z_buf
                    if not shared:
                        if t == 0:
                            for qh4 in range(4):
                                a_s = aslice[qh4][s4 : s4 + 4, r0:r1]
                                np.add(a_s, fl[0, qh4], out=dst[:, qh4, :])
                                np.add(a_s, fl[0, qh4 + 4], out=dst[:, qh4 + 4, :])
                        elif t == 1:
                            for qh4 in range(4):
                                a_s = aslice[qh4][s_idx : s_idx + 1, r0:r1]
                                np.add(a_s, fl[:, qh4 : qh4 + 1], out=dst[:, qh4, :])
                                np.add(a_s, fl[:, qh4 + 4 : qh4 + 5], out=dst[:, qh4 + 4, :])
                        else:
                            for qh4 in range(4):
                                a_s = aslice[qh4][:, r0:r1]
                                np.add(a_s, fl[s4 : s4 + 4, qh4 : qh4 + 1], out=dst[:, qh4, :])
                                np.add(a_s, fl[s4 : s4 + 4, qh4 + 4 : qh4 + 5], out=dst[:, qh4 + 4, :])
                    elif t == 0:
                        if m == 1:
                            np.add(aslice[s4 : s4 + 4, r0:r1][:, None, :], fl[None, :, None], out=dst)
                        elif n_rblk == 1:
                            np.add(aslice[s4 : s4 + 4, None, :], fl[None, :, None], out=dst.reshape(4, n_qhi * m, -1))
                        elif m <= n_rblk:
                            sub_n = n_rblk // m
                            m_idx = rb // sub_n
                            sub_rb = rb % sub_n
                            np.add(aslice[s4 : s4 + 4, sub_rb * r_len : (sub_rb + 1) * r_len][:, None, :], fl[:, m_idx][None, :, None], out=dst)
                        else:
                            mpb = m // n_rblk
                            np.add(aslice[s4 : s4 + 4, None, :], fl[rb][None, :, None], out=dst.reshape(4, n_qhi * mpb, -1))
                    elif t == 1:
                        if m == 1:
                            np.add(aslice[s_idx : s_idx + 1, r0:r1][None, :, :], fl[:, :, None], out=dst)
                        elif n_rblk == 1:
                            np.add(aslice[s_idx : s_idx + 1][None, :, :], fl[:, :, None], out=dst.reshape(4, n_qhi * m, -1))
                        elif m <= n_rblk:
                            sub_n = n_rblk // m
                            m_idx = rb // sub_n
                            sub_rb = rb % sub_n
                            np.add(aslice[s_idx : s_idx + 1, sub_rb * r_len : (sub_rb + 1) * r_len][None, :, :], fl[:, :, m_idx][:, :, None], out=dst)
                        else:
                            mpb = m // n_rblk
                            np.add(aslice[s_idx : s_idx + 1][None, :, :], fl[rb][:, :, None], out=dst.reshape(4, n_qhi * mpb, -1))
                    else:
                        if m == 1:
                            np.add(aslice[:, r0:r1][None, :, :], fl[s4 : s4 + 4, :, None], out=dst)
                        elif n_rblk == 1:
                            np.add(aslice[None, :, :], fl[s_idx][:, :, None], out=dst.reshape(4, n_qhi * m, -1))
                        elif m <= n_rblk:
                            sub_n = n_rblk // m
                            m_idx = rb // sub_n
                            sub_rb = rb % sub_n
                            np.add(aslice[:, sub_rb * r_len : (sub_rb + 1) * r_len][None, :, :], fl[s4 : s4 + 4, :, m_idx][:, :, None], out=dst)
                        else:
                            mpb = m // n_rblk
                            np.add(aslice[None, :, :], fl[rb][s_idx][:, :, None], out=dst.reshape(4, n_qhi * mpb, -1))
                    if i_t:
                        np.maximum(z_buf, tmp_buf, out=z_buf)
                if p_above_4 is not None:
                    np.maximum(z_buf, p_above_4[:, :, r0:r1, s_idx], out=z_buf)
                if store_16:
                    out_prev[s4 : s4 + 4, :, r0:r1] = z_buf
                else:
                    s32_buf[:] = z_buf[0]
                    s32_buf += z_buf[1]
                    s32_buf += z_buf[2]
                    s32_buf += z_buf[3]
                    s32_buf >>= 2
                    out_prev[s_idx, :, r0:r1] = s32_buf

    for bi in range(nb):
        if strided_qlow:
            q_low_list = [bi + il * nb for il in range(n_qlow_per_b)]
        else:
            q_low_list = list(range(bi * n_qlow_per_b, (bi + 1) * n_qlow_per_b))
        b_memo_d3.clear()
        audit_info = None
        if audit_batch is not None and bi == audit_batch:
            q_idx_a = 2 * stride + q_low_list[0]
            q_even = q_idx_a if q_idx_a < pb_h else q_idx_a + pb_h
            s_even = (q_even << (2 * (14 - b))) | 54321
            cur_v = int(j14_rows[q_idx_a, 54321])
            exp_e = max(
                cur_v,
                _eval_scalar_k14(14, s_even, K_ext, splits_by_k, F_ret, J, J14_h, N, N14_h, d_i, m_i),
            )
            audit_info = (q_idx_a, 54321, exp_e)

        for il, q_low in enumerate(q_low_list):
            b_memo.clear()
            q_idx_8 = qh_offs + q_low
            if K_ext >= 17:
                eval_lvl_tiled(prep_terms(17, q_low, q_idx_8, n_rblk17), z17_8, tmp17_8, s32_17_8, prev17_8, r17_len, n_rblk17, None)
            if K_ext >= 16:
                p17_4 = prev17_8.reshape(4, n_qhi, P[10] // 16, 4) if K_ext >= 17 else None
                eval_lvl_tiled(prep_terms(16, q_low, q_idx_8, n_rblk16), z16_8, tmp16_8, s32_16_8, prev16_8, r16_len, n_rblk16, p17_4)
            p16_4 = prev16_8.reshape(4, n_qhi, r15_len, 4) if K_ext >= 16 else None
            eval_lvl_tiled(prep_terms(15, q_low, q_idx_8, 1), z15_8, tmp15_8, s32_15_8, prev15_8, r15_len, 1, p16_4)
            p15_4 = prev15_8.reshape(4, n_qhi, r14_len, 4)
            eval_lvl_tiled(prep_terms(14, q_low, q_idx_8, 1), z14_8, tmp14_8, None, out14_16, r14_len, 1, p15_4, store_16=True)
            for qh in range(n_qhi):
                j14_upd[il, qh] = out14_16[:, qh, :].T.ravel()

        upd_qs = []
        for il, q_low in enumerate(q_low_list):
            for qh in range(n_qhi):
                q_idx = int(qh * stride + q_low)
                u14 = j14_rows[q_idx]
                np.maximum(u14, j14_upd[il, qh], out=u14)
                q = q_idx if q_idx < pb_h else q_idx + pb_h
                qf = q ^ fmask_b
                upd_qs.append(q)
                upd_qs.append(qf)
                cur = av4_i16(u14.reshape(P[7], 4))
                np.maximum(j_v[13][q], cur, out=j_v[13][q])
                j_v[13][qf] = j_v[13][q][flip_by_len[7]]
                if live_all_j:
                    prev_row = j_v[13][q]
                    for w in range(12, 6, -1):
                        cur = av4_i16(prev_row.reshape(P[w - 6], 4))
                        np.maximum(j_v[w][q], cur, out=j_v[w][q])
                        j_v[w][qf] = j_v[w][q][flip_by_len[w - 6]]
                        prev_row = j_v[w][q]
                    # w = 6 (scalar per q)
                    v6 = (int(prev_row[0]) + int(prev_row[1]) + int(prev_row[2]) + int(prev_row[3])) >> 2
                    if v6 > int(J[6][q]):
                        J[6][q] = np.int16(v6)
                        J[6][qf] = np.int16(v6)

        if audit_info is not None:
            qa, suf_a, exp_e = audit_info
            got_e = int(j14_rows[qa, suf_a])
            assert got_e == exp_e, f"K14 EXT audit mismatch K_ext={K_ext}: {got_e} != {exp_e}"

        if bi < nb - 1:
            if live_all_j:
                u14_mx = int(j14_upd.max())
                if u14_mx > j_max_live[14]:
                    j_max_live[14] = u14_mx
                for k in range(5, 0, -1):
                    np.maximum(J[k], drop_i16(J[k + 1].reshape(-1, 4), 1).ravel(), out=J[k])
                for w, shw, mskw, cv, jwv in c_live_big:
                    for r in upd_qs:
                        cv[r >> shw, :, r & mskw, :] = jwv[r].reshape(-1, 16).T
                for w in c_live_small:
                    cache[w, 0][:] = J[w].reshape(1, -1, 16).transpose(0, 2, 1)
                for w, fmx in max_f_for_w.items():
                    if w == 14:
                        assert j_max_live[14] + fmx <= 32767
                    elif w == 13:
                        # av4_i16(u14) <= max(u14)
                        assert max(j_max_live[13], j_max_live[14]) + fmx <= 32767
                    else:
                        assert int(J[w].max()) + fmx <= 32767
            else:
                for w, shw, mskw, cv, jwv in c_live_big:
                    if w == 13:
                        for r in upd_qs:
                            cv[r >> shw, :, r & mskw, :] = jwv[r].reshape(-1, 16).T

    del cache, f_cache, f_3d, pool, j14_upd, b_memo, b_memo_d3
    for k in range(12, 0, -1):
        np.maximum(J[k], drop_i16(J[k + 1].reshape(-1, 4), 1).ravel(), out=J[k])
    return J, J14_h


# ==================== KLEIN-4 SYMMETRY & ZERO-MMAP SINGLE-SHAPE (7, 7) ENGINE ====================



def lift_symH(H, A):
    NH_old = P[A] // 2
    NH_new = P[A + 1] // 2
    out = np.empty((NH_new + 1, NH_new), np.int16)
    step = min(NH_old, 128)
    for r0 in range(0, NH_old, step):
        r1 = min(NH_old, r0 + step)
        a_strip = np.repeat(np.repeat(H[r0:r1, r0:], 4, axis=0), 4, axis=1)
        out[4 * r0 : 4 * r1, 4 * r0 :] = a_strip
        del a_strip
    for r0 in range(0, NH_old, step):
        r1 = min(NH_old, r0 + step)
        b_strip = np.repeat(np.repeat(H[r0 + 1 : r1 + 1, :r1], 4, axis=0), 4, axis=1)
        if r0 > 0:
            out[4 * r0 + 1 : 4 * r1 + 1, : 4 * r0] = b_strip[:, : 4 * r0]
        sq = b_strip[:, 4 * r0 :]
        n_sq = sq.shape[0]
        rr, cc = np.ogrid[:n_sq, :n_sq]
        dst = out[4 * r0 + 1 : 4 * r1 + 1, 4 * r0 : 4 * r1]
        out[4 * r0 + 1 : 4 * r1 + 1, 4 * r0 : 4 * r1] = np.where(rr >= cc, sq, dst)
        del b_strip
    return out


def lift_add_symH(H6, H13):
    """First-order Klein-4 additive warm-start H7(L,R) = clip(H13(L,R[:6]) + H13(R,L[:6]) - H6(L[:6],R[:6]))."""
    NH6, NH7 = P[6] // 2, P[7] // 2
    FM6 = (P[6] - 1) // 3
    cols_E = np.concatenate(
        [np.arange(1024, dtype=np.int32), np.arange(2048, 3072, dtype=np.int32)]
    )
    cols_O = cols_E ^ FM6
    H13_E = H13[:, cols_E]
    H13_O = H13[:, cols_O]
    out = np.empty((NH7 + 1, NH7), np.int16)
    step = 64
    for r0 in range(0, NH6, step):
        r1 = min(NH6, r0 + step)
        i0, i1 = 4 * r0, 4 * r1
        h0A = np.repeat(np.repeat(H6[r0:r1, r0:], 4, axis=0), 4, axis=1).astype(np.int32)
        hLA = np.repeat(H13_E[i0:i1, r0:], 4, axis=1).astype(np.int32)
        hRA = np.repeat(H13_E[i0:, r0:r1].T, 4, axis=0).astype(np.int32)
        out[i0:i1, i0:] = np.clip(hLA + hRA - h0A, -21500, 17500).astype(np.int16)
        del h0A, hLA, hRA
        h0B = np.repeat(np.repeat(H6[r0 + 1 : r1 + 1, :r1], 4, axis=0), 4, axis=1).astype(np.int32)
        hLB = np.repeat(H13_O[:i1, r0:r1].T, 4, axis=0).astype(np.int32)
        hRB = np.repeat(H13_O[i0:i1, :r1], 4, axis=1).astype(np.int32)
        vB = np.clip(hLB + hRB - h0B, -21500, 17500).astype(np.int16)
        if i0 > 0:
            out[i0 + 1 : i1 + 1, :i0] = vB[:, :i0]
        sq = vB[:, i0:]
        n_sq = sq.shape[0]
        rr, cc = np.ogrid[:n_sq, :n_sq]
        dst = out[i0 + 1 : i1 + 1, i0:i1]
        out[i0 + 1 : i1 + 1, i0:i1] = np.where(rr >= cc, sq, dst)
        del h0B, hLB, hRB, vB
    del H13_E, H13_O
    return out



def make_sym_helpers(A, col_chunk, cA=None, cB=None):
    NH = P[A] // 2
    N1 = P[A - 1]
    FM = (P[A] - 1) // 3
    fA1 = flip(A - 1)
    fc = flip(dig_of(col_chunk))
    rr, cc = np.ogrid[:col_chunk, :col_chunk]
    tri_le = rr <= cc
    tri_ge = rr >= cc
    if cA is None:
        cA = np.empty((NH, col_chunk), np.int16)
    if cB is None:
        cB = np.empty((NH, col_chunk), np.int16)
    return (NH, N1, FM, fA1, fc, tri_le, tri_ge, cA, cB)


def extract_block_zm(M, A, r0, col_chunk, helpers, out):
    NH, N1, FM, fA1, fc, tri_le, tri_ge, cA, cB = helpers
    y0 = r0 >> (2 * (A - 1))
    r_odd = y0 & 1
    if not r_odd:
        j0 = (y0 // 2) * N1 + (r0 & (N1 - 1))
    else:
        rf = (r0 ^ FM) & ~(col_chunk - 1)
        j0 = ((rf >> (2 * (A - 1))) // 2) * N1 + (rf & (N1 - 1))
    j1 = j0 + col_chunk
    if j0 > 0:
        cA[:j0] = M[:j0, j0:j1]
        cB[:j0] = M[j0 + 1 : j1 + 1, :j0].T
    if j1 < NH:
        cA[j1:] = M[j0:j1, j1:].T
        cB[j1:] = M[j1 + 1 :, j0:j1]
    blkA = M[j0:j1, j0:j1]
    cA[j0:j1] = np.where(tri_le, blkA, blkA.T)
    blkB = M[j0 + 1 : j1 + 1, j0:j1]
    cB[j0:j1] = np.where(tri_ge, blkB, blkB.T)
    if not r_odd:
        out[0:N1] = cA[:N1]
        out[2 * N1 : 3 * N1] = cA[N1:]
        np.take(cB[:N1], fA1, axis=0, out=out[N1 : 2 * N1])
        np.take(cB[N1:], fA1, axis=0, out=out[3 * N1 : 4 * N1])
    else:
        np.take(cB[:N1], fc, axis=1, out=out[0:N1])
        np.take(cB[N1:], fc, axis=1, out=out[2 * N1 : 3 * N1])
        np.take(cA[:N1], fA1, axis=0, out=cB[:N1])
        np.take(cB[:N1], fc, axis=1, out=out[N1 : 2 * N1])
        np.take(cA[N1:], fA1, axis=0, out=cB[N1:])
        np.take(cB[N1:], fc, axis=1, out=out[3 * N1 : 4 * N1])
    return out


def extract_block_even(M, A, r0, col_chunk, helpers, out_even):
    NH, N1, FM, fA1, fc, tri_le, tri_ge, cA, cB = helpers
    y0 = r0 >> (2 * (A - 1))
    if not (y0 & 1):
        j0 = (y0 // 2) * N1 + (r0 & (N1 - 1))
        j1 = j0 + col_chunk
        if j0 > 0:
            out_even[:j0] = M[:j0, j0:j1]
        if j1 < NH:
            out_even[j1:] = M[j0:j1, j1:].T
        blkA = M[j0:j1, j0:j1]
        out_even[j0:j1] = np.where(tri_le, blkA, blkA.T)
        return out_even
    rf = (r0 ^ FM) & ~(col_chunk - 1)
    j0 = ((rf >> (2 * (A - 1))) // 2) * N1 + (rf & (N1 - 1))
    j1 = j0 + col_chunk
    if j0 > 0:
        cB[:j0] = M[j0 + 1 : j1 + 1, :j0].T
    if j1 < NH:
        cB[j1:] = M[j1 + 1 :, j0:j1]
    blkB = M[j0 + 1 : j1 + 1, j0:j1]
    cB[j0:j1] = np.where(tri_ge, blkB, blkB.T)
    np.take(cB, fc, axis=1, out=out_even)
    return out_even


def offer_block_zm(T, A, r0, col_chunk, av, helpers, tmp_av):
    NH, N1, FM, fA1, fc, tri_le, tri_ge, cA, cB = helpers
    y0 = r0 >> (2 * (A - 1))
    if not (y0 & 1):
        j0 = (y0 // 2) * N1 + (r0 & (N1 - 1))
        j1 = j0 + col_chunk
        if j0 > 0:
            np.maximum(T[:j0, j0:j1], av[:j0], out=T[:j0, j0:j1])
        if j1 < NH:
            np.maximum(T[j0:j1, j1:], av[j1:].T, out=T[j0:j1, j1:])
        d = np.maximum(av[j0:j1], av[j0:j1].T)
        blk = T[j0:j1, j0:j1]
        T[j0:j1, j0:j1] = np.where(tri_le, np.maximum(blk, d), blk)
    else:
        rf = (r0 ^ FM) & ~(col_chunk - 1)
        j0 = ((rf >> (2 * (A - 1))) // 2) * N1 + (rf & (N1 - 1))
        j1 = j0 + col_chunk
        np.take(av, fc, axis=1, out=tmp_av)
        if j0 > 0:
            np.maximum(T[j0 + 1 : j1 + 1, :j0], tmp_av[:j0].T, out=T[j0 + 1 : j1 + 1, :j0])
        if j1 < NH:
            np.maximum(T[j1 + 1 :, j0:j1], tmp_av[j1:], out=T[j1 + 1 :, j0:j1])
        d = np.maximum(tmp_av[j0:j1], tmp_av[j0:j1].T)
        blk = T[j0 + 1 : j1 + 1, j0:j1]
        T[j0 + 1 : j1 + 1, j0:j1] = np.where(tri_ge, np.maximum(blk, d), blk)


def expand_xor_half(uh, a, b):
    n1 = P[a - 1]
    fa = flip(a - 1)
    fb = flip(b)
    out = np.empty((P[a], P[b]), np.int16)
    out[0:n1] = uh[:n1]
    out[2 * n1 : 3 * n1] = uh[n1:]
    out[n1 : 2 * n1] = uh[:n1][fa][:, fb]
    out[3 * n1 : 4 * n1] = uh[n1:][fa][:, fb]
    return out


def pack_k4_from_half(uh, a):
    NH = P[a] // 2
    N1 = P[a - 1]
    FM = (P[a] - 1) // 3
    cols_E = np.concatenate(
        [np.arange(N1, dtype=np.int32), np.arange(2 * N1, 3 * N1, dtype=np.int32)]
    )
    cols_O = cols_E ^ FM
    M = np.empty((NH + 1, NH), np.int16)
    rr, cc = np.ogrid[:NH, :NH]
    A_blk = uh[:, cols_E]
    np.maximum(A_blk, A_blk.T, out=A_blk)
    M[:NH] = np.where(rr <= cc, A_blk, np.int16(0))
    del A_blk
    B_blk = uh[:, cols_O]
    np.maximum(B_blk, B_blk.T, out=B_blk)
    M[1:] = np.where(rr >= cc, B_blk, M[1:])
    del B_blk
    return M


def extract_half_cols(uh, a, b, c0, col_chunk):
    n1 = P[a - 1]
    fc = flip(dig_of(col_chunk))
    fa = flip(a - 1)
    c_fl = (c0 ^ ((P[b] - 1) // 3)) & ~(col_chunk - 1)
    out = np.empty((P[a], col_chunk), np.int16)
    out[0:n1] = uh[:n1, c0 : c0 + col_chunk]
    out[2 * n1 : 3 * n1] = uh[n1:, c0 : c0 + col_chunk]
    out[n1 : 2 * n1] = uh[:n1, c_fl : c_fl + col_chunk][fa][:, fc]
    out[3 * n1 : 4 * n1] = uh[n1:, c_fl : c_fl + col_chunk][fa][:, fc]
    return out


def extract_half_T_cols(uh, a, b, r0, col_chunk):
    n1 = P[a - 1]
    if col_chunk > n1:
        return expand_xor_half(uh, a, b)[r0 : r0 + col_chunk].T
    y0 = r0 >> (2 * (a - 1))
    if y0 % 2 == 0:
        j0 = (y0 // 2) * n1 + (r0 & (n1 - 1))
        return uh[j0 : j0 + col_chunk].T
    fm = (P[a] - 1) // 3
    rf = (r0 ^ fm) & ~(col_chunk - 1)
    j0 = ((rf >> (2 * (a - 1))) // 2) * n1 + (rf & (n1 - 1))
    return uh[j0 : j0 + col_chunk][flip(dig_of(col_chunk))][:, flip(b)].T


def extract_half_T_even_cols(uh, a, b, r0, col_chunk, f_cc, f_b1):
    n1 = P[a - 1]
    nb1 = P[b - 1]
    if col_chunk > n1:
        full = expand_xor_half(uh, a, b)[r0 : r0 + col_chunk].T
        return full.reshape(4, nb1, col_chunk)[::2].reshape(2 * nb1, col_chunk)
    y0 = r0 >> (2 * (a - 1))
    if y0 % 2 == 0:
        j0 = (y0 // 2) * n1 + (r0 & (n1 - 1))
        return uh[j0 : j0 + col_chunk].reshape(col_chunk, 4, nb1)[:, ::2, :].reshape(col_chunk, 2 * nb1).T
    fm = (P[a] - 1) // 3
    rf = (r0 ^ fm) & ~(col_chunk - 1)
    j0 = ((rf >> (2 * (a - 1))) // 2) * n1 + (rf & (n1 - 1))
    sub = uh[j0 : j0 + col_chunk][f_cc].reshape(col_chunk, 4, nb1)[:, 1::2, :]
    return sub[:, :, f_b1].reshape(col_chunk, 2 * nb1).T


def slice_half_rows_cols(uh, a, b, i0, row_chunk, c0, col_chunk, f_rc, f_cc):
    n1 = P[a - 1]
    x0 = i0 >> (2 * (a - 1))
    if x0 % 2 == 0:
        j0 = (x0 // 2) * n1 + (i0 & (n1 - 1))
        return uh[j0 : j0 + row_chunk, c0 : c0 + col_chunk]
    fm_a = (P[a] - 1) // 3
    fm_b = (P[b] - 1) // 3
    i_fl = (i0 ^ fm_a) & ~(row_chunk - 1)
    j0 = ((i_fl >> (2 * (a - 1))) // 2) * n1 + (i_fl & (n1 - 1))
    c_fl = (c0 ^ fm_b) & ~(col_chunk - 1)
    return uh[j0 : j0 + row_chunk, c_fl : c_fl + col_chunk][f_rc][:, f_cc]


def _drop1_zm(arr, out, s32_buf):
    v = arr.reshape(arr.shape[0], -1, 4)
    s = s32_buf[: arr.shape[0] * v.shape[1]].reshape(arr.shape[0], v.shape[1])
    s[:] = v[:, :, 0]
    s += v[:, :, 1]
    s += v[:, :, 2]
    s += v[:, :, 3]
    s >>= 2
    out[:] = s
    return out


def _drop0_zm(arr, out, s32_buf):
    v = arr.reshape(-1, 4, arr.shape[1])
    s = s32_buf[: v.shape[0] * arr.shape[1]].reshape(v.shape[0], arr.shape[1])
    s[:] = v[:, 0]
    s += v[:, 1]
    s += v[:, 2]
    s += v[:, 3]
    s >>= 2
    out[:] = s
    return out


def refill_2shape_zm(H0, H1, A):
    """Zero-mmap low-RAM refill of U[a, b] from Klein-4 H0=(A, A) and XOR-half H1=(A+1, A-1)."""
    U = {}
    NA = P[A]
    NH = NA // 2
    N1 = P[A - 1]
    N2 = P[A - 2]
    NH1 = P[A + 1] // 2
    col_chunk = min(N1, 256)
    helpers = make_sym_helpers(A, col_chunk)
    ev_buf = np.empty((NH, col_chunk), np.int16)
    r_step = min(NH1, 1024)
    s32_sz = max(NH * (col_chunk // 4), (r_step // 4) * N1, r_step * N2)
    s32_buf = np.empty(s32_sz, np.int32)
    tmp_r = np.empty((r_step // 4, N1), np.int16)

    # 1. U[A, A-1] XOR-half = max(drop_R(H0), drop_L(H1))
    u76_h = np.empty((NH, N1), np.int16)
    for r0 in range(0, NA, col_chunk):
        extract_block_even(H0, A, r0, col_chunk, helpers, ev_buf)
        _drop1_zm(ev_buf, u76_h[:, r0 // 4 : (r0 + col_chunk) // 4], s32_buf)
    del ev_buf, helpers
    for r0 in range(0, NH1, r_step):
        r1 = r0 + r_step
        _drop0_zm(H1[r0:r1], tmp_r, s32_buf)
        np.maximum(u76_h[r0 // 4 : r1 // 4], tmp_r, out=u76_h[r0 // 4 : r1 // 4])
    U["76_half"] = u76_h

    # 2. (A-1, A-1) Klein-4 = sym(drop_L(U[A, A-1]))
    u66_h = drop_i16(u76_h, 0)
    U["66_k4"] = pack_k4_from_half(u66_h, A - 1)
    del u66_h

    # 3. Stream drop_R(H1) in strips -> U["75_half"], U["84_half"]
    u75_h = drop_i16(u76_h, 1)
    u84_h = np.empty((NH1, P[A - 3]), np.int16)
    s85_buf = np.empty((r_step, N2), np.int16)
    tmp75 = tmp_r.ravel()[: (r_step // 4) * N2].reshape(r_step // 4, N2)
    for r0 in range(0, NH1, r_step):
        r1 = r0 + r_step
        _drop1_zm(H1[r0:r1], s85_buf, s32_buf)
        _drop0_zm(s85_buf, tmp75, s32_buf)
        np.maximum(u75_h[r0 // 4 : r1 // 4], tmp75, out=u75_h[r0 // 4 : r1 // 4])
        _drop1_zm(s85_buf, u84_h[r0:r1], s32_buf)
    del s85_buf, tmp_r
    U["75_half"] = u75_h
    U["84_half"] = u84_h

    cur_8 = u84_h
    for b in reversed(range(A - 3)):
        cur_8 = drop_i16(cur_8, 1)
        U["8_half", b] = cur_8

    # 4. (A, A-3) XOR-half and (A-1, A-2) XOR-half
    u74_h = np.maximum(drop_i16(u75_h, 1), drop_i16(u84_h, 0))
    U["74_half"] = u74_h

    u65_h = drop_i16(u75_h, 0)
    cc6 = min(N2, 256)
    h6 = make_sym_helpers(A - 1, cc6)
    ev6 = np.empty((N1 // 2, cc6), np.int16)
    tmp6 = np.empty((N1 // 2, cc6 // 4), np.int16)
    for r0 in range(0, N1, cc6):
        extract_block_even(U["66_k4"], A - 1, r0, cc6, h6, ev6)
        _drop1_zm(ev6, tmp6, s32_buf)
        c0, c1 = r0 // 4, (r0 + cc6) // 4
        np.maximum(u65_h[:, c0:c1], tmp6, out=u65_h[:, c0:c1])
    del ev6, h6, tmp6, s32_buf
    U["65_half"] = u65_h

    # 5. Sum = 2A - 4
    if A >= 4:
        u73_h = np.maximum(drop_i16(u74_h, 1), drop_i16(U["8_half", A - 4], 0))
        u73 = expand_xor_half(u73_h, A, A - 4)
        del u73_h
        U[A, A - 4] = u73
        U[A - 4, A] = np.ascontiguousarray(u73.T)
        u64_h = np.maximum(drop_i16(u74_h, 0), drop_i16(u65_h, 1))
        u64 = expand_xor_half(u64_h, A - 1, A - 3)
        del u64_h
        U[A - 1, A - 3] = u64
        U[A - 3, A - 1] = np.ascontiguousarray(u64.T)
        u55_h = drop_i16(u65_h, 0)
        u55 = expand_xor_half(u55_h, A - 2, A - 2)
        del u55_h
        np.maximum(u55, u55.T, out=u55)
        U[A - 2, A - 2] = u55
    else:
        u30 = expand_xor_half(u74_h, 3, 0)
        U[3, 0] = u30
        U[0, 3] = np.ascontiguousarray(u30.T)
        u20_h = np.maximum(drop_i16(u74_h, 0), drop_i16(u65_h, 1))
        u20 = expand_xor_half(u20_h, 2, 0)
        del u20_h
        U[2, 0] = u20
        U[0, 2] = np.ascontiguousarray(u20.T)
        u11 = expand_xor_half(drop_i16(u65_h, 0), 1, 1)
        np.maximum(u11, u11.T, out=u11)
        U[1, 1] = u11

    # 6. Remaining m < 2A - 4
    for m in reversed(range(2 * A - 4)):
        for a in range((m + 1) // 2, min(m, A) + 1):
            b = m - a
            v = None
            if a == A:
                v = expand_xor_half(drop_i16(U["8_half", b], 0), A, b)
            elif (a + 1, b) in U:
                v = drop_i16(U[a + 1, b], 0)
            if (a, b + 1) in U:
                u = drop_i16(U[a, b + 1], 1)
                v = u if v is None else np.maximum(v, u)
            if v is not None:
                if a == b:
                    np.maximum(v, v.T, out=v)
                U[a, b] = v
                if a != b:
                    U[b, a] = np.ascontiguousarray(v.T)
    return U


class GapScratch:
    """Single staggered-pool zero-mmap scratch shared across G7 and G6 returning gaps (r_max <= 7)."""

    def __init__(self, specs):
        """specs: list of (max_forget, C, r_max, col_chunk) tuples sharing one pool."""
        pad = 192
        max_z = 1
        t_sz = {}
        for max_forget, C, r_max, col_chunk in specs:
            r_cap = min(max_forget, r_max)
            for c in range(1, C + 1):
                r_c = min(max_forget - c, r_cap)
                max_z = max(max_z, (P[c] // 2) * P[r_c] * col_chunk)
            for t in range(r_cap + 1):
                mx = P[t] * col_chunk
                for c in range(1, C + 1):
                    r_c = min(max_forget - c, r_cap)
                    if t <= r_c:
                        mx = max(mx, (P[c] // 2) * P[t] * col_chunk)
                t_sz[t] = max(t_sz.get(t, 1), mx)
        csz = max(1, max_z // 2)
        ssz = max(1, max_z // 4)
        tot = (
            2 * (max_z + pad)
            + (csz + pad)
            + (2 * ssz + pad)
            + 2 * sum(v + pad for v in t_sz.values())
            + 512
        )
        self._pool = np.empty(tot, np.int16)
        p = 0
        self.z0 = self._pool[p : p + max_z]
        p += max_z + pad
        self.z1 = self._pool[p : p + max_z]
        p += max_z + pad
        self.cand = self._pool[p : p + csz]
        p += csz + pad
        if p & 1:
            p += 1
        self.s32 = self._pool[p : p + 2 * ssz].view(np.int32)
        p += 2 * ssz + pad
        self.lbuf = []
        for _ in range(2):
            d = {}
            for t in sorted(t_sz):
                sz = t_sz[t]
                d[t] = self._pool[p : p + sz]
                p += sz + pad
            self.lbuf.append(d)


def prep_ml_bonus(r_cap, mu32, D32, N):
    d_i, m_i = int(D32), int(mu32)
    min_b = -m_i
    max_b = max(0, d_i - 2 * m_i)
    for j in range(1, min(6, r_cap + 1)):
        bj = d_i - (j + 1) * m_i
        if bj < min_b:
            min_b = bj
        if bj > max_b:
            max_b = bj
    ml_bonus = {}
    for j in range(6, r_cap + 1):
        nb32 = N[j - 1].astype(np.int32) * d_i + (d_i - (j + 1) * m_i)
        nb_min, nb_max = int(nb32.min()), int(nb32.max())
        assert -32768 <= nb_min <= nb_max <= 32767
        if nb_min < min_b:
            min_b = nb_min
        if nb_max > max_b:
            max_b = nb_max
        ml_bonus[j] = nb32.astype(np.int16)
    return ml_bonus, min_b, max_b


def prep_j_skip(J, r_cap, mu32, N=None, D32=None):
    m_i = int(mu32)
    js = {}
    if r_cap >= 1:
        js[1] = J[1].astype(np.int32)
        for r in range(2, r_cap + 1):
            js[r] = np.maximum(J[r].astype(np.int32), np.tile(js[r - 1], 4) - m_i)
            # Also chain ML2 hairpin absorption inside J_skip[r]: B[w](Y[:w]) + J_skip[r-w](Y[w:])
            if N is not None and D32 is not None and r >= 6:
                d_i = int(D32)
                for w in range(5, r):
                    bw = (N[w].astype(np.int32) * d_i - w * m_i)[:, None] + js[r - w][None, :]
                    np.maximum(js[r], bw.ravel(), out=js[r])
    return js


def build_gaps_outer_zm(
    u_src_fn, max_forget, C, r_max, col_chunk, mu32, D32, hmin, hmax, scratch, u_half_fn, ml_bonus, min_b, max_b, j_skip=None, b_outer=None
):
    """Exact int16 XOR-half returning gaps G[0..C] with Outer ML1 N[j-1] for j >= 6 (r_max <= 7)."""
    if C == 0:
        return {0: u_src_fn(0).copy()}
    d_i, m_i = int(D32), int(mu32)
    neg_mu16 = np.int16(-m_i)
    r_cap = min(max_forget, r_max)
    assert -32768 <= hmin + min_b
    assert hmax + C * max_b <= 32767

    G = {0: u_src_fn(0).copy()}
    r_init = min(max_forget - 1, r_cap)
    layers = {}
    for t in range(r_init + 1):
        arr = u_src_fn(t)
        sz = P[t] * col_chunk
        dst = scratch.lbuf[0][t][:sz].reshape(1, P[t], col_chunk)
        np.copyto(dst, arr.reshape(1, P[t], col_chunk))
        layers[t] = dst

    z_banks = (scratch.z0, scratch.z1)
    for c in range(1, C + 1):
        r_c = min(max_forget - c, r_cap)
        pc_h = P[c] // 2
        pc1_h = P[c - 1] // 2 if c >= 2 else 1
        pt = P[r_c]
        z_sz = pc_h * pt * col_chunk
        z = z_banks[c & 1][:z_sz].reshape(pc_h, pt, col_chunk)

        src_rc = layers[r_c]
        c_buf = scratch.cand[: src_rc.size].reshape(src_rc.shape)
        np.add(src_rc, neg_mu16, out=c_buf)
        if c == 1:
            z[:] = c_buf
        else:
            z.reshape(pc1_h, 4, pt, col_chunk)[:] = c_buf[:, None, :, :]

        ct = c + r_c
        uf_h = u_half_fn(ct).reshape(pc_h, pt, col_chunk)
        np.maximum(z, uf_h, out=z)

        if c == 1:
            for j in range(1, r_c + 1):
                src_l = layers[r_c - j][0]
                view = z.reshape(2, P[j - 1], 4, P[r_c - j], col_chunk)
                if j < 6:
                    cb = scratch.cand[: src_l.size].reshape(src_l.shape)
                    np.add(src_l, np.int16(d_i - (j + 1) * m_i), out=cb)
                    cb3 = cb[None, :, :]
                else:
                    cb3 = scratch.cand[: P[j - 1] * P[r_c - j] * col_chunk].reshape(
                        P[j - 1], P[r_c - j], col_chunk
                    )
                    np.add(src_l[None, :, :], ml_bonus[j][:, None, None], out=cb3)
                for op, cl in EVEN_PAIRS:
                    np.maximum(view[op // 2, :, cl], cb3, out=view[op // 2, :, cl])
        else:
            for j in range(1, r_c + 1):
                src_l = layers[r_c - j]
                view = z.reshape(pc1_h, 4, P[j - 1], 4, P[r_c - j], col_chunk)
                if j < 6:
                    cb = scratch.cand[: src_l.size].reshape(src_l.shape)
                    np.add(src_l, np.int16(d_i - (j + 1) * m_i), out=cb)
                    cb4 = cb[:, None, :, :]
                else:
                    cb4 = scratch.cand[: pc1_h * P[j - 1] * P[r_c - j] * col_chunk].reshape(
                        pc1_h, P[j - 1], P[r_c - j], col_chunk
                    )
                    np.add(src_l[:, None, :, :], ml_bonus[j][None, :, None, None], out=cb4)
                for op, cl in PAIRS:
                    np.maximum(view[:, op, :, cl], cb4, out=view[:, op, :, cl])

        if j_skip is not None and r_c >= 1:
            js = j_skip[r_c]
            aft = u_half_fn(c).reshape(pc_h, col_chunk).astype(np.int32)
            l0_d = layers[0][:, 0, :].astype(np.int32) - m_i
            if c == 1:
                np.maximum(aft, l0_d, out=aft)
            else:
                np.maximum(aft.reshape(pc1_h, 4, col_chunk), l0_d[:, None, :], out=aft.reshape(pc1_h, 4, col_chunk))
            pt_step = max(1, min(pt, scratch.s32.size // (pc_h * col_chunk), scratch.cand.size // (pc_h * col_chunk)))
            for y0 in range(0, pt, pt_step):
                y1 = min(pt, y0 + pt_step)
                ne = pc_h * (y1 - y0) * col_chunk
                c32 = scratch.s32[:ne].reshape(pc_h, y1 - y0, col_chunk)
                np.add(aft[:, None, :], js[None, y0:y1, None], out=c32)
                assert int(c32.max()) <= 32767
                np.maximum(c32, -32768, out=c32)
                cb = scratch.cand[:ne].reshape(pc_h, y1 - y0, col_chunk)
                cb[:] = c32
                np.maximum(z[:, y0:y1, :], cb, out=z[:, y0:y1, :])
            for s in (1, 2):
                if r_c >= s:
                    pr = P[r_c - s]
                    # Discard Y[:s] into gap -> layers[r_c-s](X[:-1], Y[s:]) - (s+1)*mu
                    sl = layers[r_c - s]
                    s_mu = (s + 1) * m_i
                    c32 = scratch.s32[: sl.size].reshape(sl.shape)
                    np.subtract(sl, s_mu, out=c32)
                    np.maximum(c32, -32768, out=c32)
                    cb = scratch.cand[: sl.size].reshape(sl.shape)
                    cb[:] = c32
                    zv = z.reshape(pc1_h, (2 if c == 1 else 4), P[s], pr, col_chunk)
                    np.maximum(zv, cb[:, None, None, :, :], out=zv)
                    # Discard Y[:s] into gap -> forget into U(X + Y[s:]) - s*mu
                    if c + r_c - s <= max_forget:
                        uh = u_half_fn(c + r_c - s).reshape(pc_h, pr, col_chunk)
                        c32u = scratch.s32[: uh.size].reshape(uh.shape)
                        np.subtract(uh, s * m_i, out=c32u)
                        np.maximum(c32u, -32768, out=c32u)
                        cbu = scratch.cand[: uh.size].reshape(uh.shape)
                        cbu[:] = c32u
                        zvu = z.reshape(pc_h, P[s], pr, col_chunk)
                        np.maximum(zvu, cbu[:, None, :, :], out=zvu)
            if b_outer is not None:
                for w in sorted(b_outer):
                    if r_c >= w:
                        bw = b_outer[w]
                        pw, pr = P[w], P[r_c - w]
                        # (a) B[w](Y[:w]) + layers[r_c-w](X[:-1], Y[w:]) - mu
                        sl = layers[r_c - w].astype(np.int32) - m_i
                        # (b) B[w](Y[:w]) + U(X + Y[w:])
                        uh = u_half_fn(c + r_c - w).reshape(pc_h, pr, col_chunk).astype(np.int32)
                        if c == 1:
                            np.maximum(uh, sl, out=uh)
                        else:
                            np.maximum(uh.reshape(pc1_h, 4, pr, col_chunk), sl[:, None, :, :], out=uh.reshape(pc1_h, 4, pr, col_chunk))
                        zv = z.reshape(pc_h, pw, pr, col_chunk)
                        w_step = max(1, min(pw, scratch.s32.size // (pc_h * pr * col_chunk), scratch.cand.size // (pc_h * pr * col_chunk)))
                        for w0 in range(0, pw, w_step):
                            w1 = min(pw, w0 + w_step)
                            ne = pc_h * (w1 - w0) * pr * col_chunk
                            c32 = scratch.s32[:ne].reshape(pc_h, w1 - w0, pr, col_chunk)
                            np.add(uh[:, None, :, :], bw[None, w0:w1, None, None], out=c32)
                            assert int(c32.max()) <= 32767
                            np.maximum(c32, -32768, out=c32)
                            cb = scratch.cand[:ne].reshape(pc_h, w1 - w0, pr, col_chunk)
                            cb[:] = c32
                            np.maximum(zv[:, w0:w1], cb, out=zv[:, w0:w1])

        cur = z
        bank_out = scratch.lbuf[c & 1]
        nl = {r_c: z} if c < C else None
        for t in reversed(range(r_c)):
            n_el = pc_h * P[t] * col_chunk
            zv = cur.reshape(pc_h, P[t], 4, col_chunk)
            s32 = scratch.s32[:n_el].reshape(pc_h, P[t], col_chunk)
            s32[:] = zv[:, :, 0]
            s32 += zv[:, :, 1]
            s32 += zv[:, :, 2]
            s32 += zv[:, :, 3]
            s32 >>= 2
            dst_t = bank_out[t][:n_el].reshape(pc_h, P[t], col_chunk)
            dst_t[:] = s32
            cur = dst_t
            if nl is not None:
                nl[t] = cur
        G[c] = cur[:, 0, :].copy()
        layers = nl
    return G


def build_G8_zm(H1, U, A, mu32, D32, N, hmin, hmax, C8_req=4, r7_chunk=256, j_skip=None, b_outer=None):
    """Zero-mmap R-acting returning gaps G8[0..C8] for decision (A+1, A) with Outer ML1."""
    NH1 = P[A + 1] // 2
    max_forget = A - 1
    C8 = min(C8_req, A - 3, max_forget)
    d_i, m_i = int(D32), int(mu32)
    neg_mu16 = np.int16(-m_i)
    n5_b32 = N[5].astype(np.int32) * d_i + d_i - 7 * m_i
    n5_min, n5_max = int(n5_b32.min()), int(n5_b32.max())
    assert -32768 <= n5_min <= n5_max <= 32767
    n5_bonus = n5_b32.astype(np.int16)
    del n5_b32

    min_b = min(-m_i, d_i - (max_forget + 1) * m_i, n5_min if max_forget >= 6 else 0)
    max_b = max(0, d_i - 2 * m_i, n5_max if max_forget >= 6 else 0)
    assert -32768 <= hmin + min_b
    assert hmax + C8 * max_b <= 32767

    G8 = {0: (U["84_half"].T if A == 3 else U["8_half", 0].T).copy()}
    g8_is_T = {}
    for c in range(1, C8 + 1):
        is_T = P[A - c] < r7_chunk
        g8_is_T[c] = is_T
        G8[c] = np.empty((NH1, P[c]) if is_T else (P[c], NH1), np.int16)

    if C8 >= 1:
        lchunk = min(NH1, 256)
        max_z = P[max_forget] * lchunk
        pad = 192
        # Tight t_sz: at step c (1..C8), layer t <= max_forget - c has P[c]*P[t]*lchunk <= P[max_forget]*lchunk
        t_sz = {}
        for t in range(max_forget):
            mx = P[t] * lchunk
            for c in range(1, C8 + 1):
                if t <= max_forget - c:
                    mx = max(mx, P[c] * P[t] * lchunk)
            t_sz[t] = mx
        csz = max_z // 4
        ssz = max_z // 4
        u85_sz = P[A - 2] * lchunk
        tot = 2 * (max_z + pad) + (csz + pad) + (2 * ssz + pad) + (u85_sz + pad) + 2 * sum(v + pad for v in t_sz.values()) + 512
        pool = np.empty(tot, np.int16)
        p = 0
        z_banks = (pool[p : p + max_z], pool[p + max_z + pad : p + 2 * max_z + pad])
        p += 2 * (max_z + pad)
        cand_buf = pool[p : p + csz]
        p += csz + pad
        if p & 1:
            p += 1
        s32_buf = pool[p : p + 2 * ssz].view(np.int32)
        p += 2 * ssz + pad
        u85_s = pool[p : p + u85_sz].reshape(lchunk, P[A - 2])
        p += u85_sz + pad
        lbuf = []
        for _ in range(2):
            d = {}
            for t in range(max_forget):
                sz = t_sz[t]
                d[t] = pool[p : p + sz]
                p += sz + pad
            lbuf.append(d)

        for l0 in range(0, NH1, lchunk):
            l1 = l0 + lchunk
            _drop1_zm(H1[l0:l1], u85_s, s32_buf)
            u85_strip = u85_s.T

            def u_src_8(ct):
                if ct == A - 1:
                    return H1[l0:l1].T
                if ct == A - 2:
                    return u85_strip
                if ct == A - 3:
                    return U["84_half"][l0:l1].T
                return U["8_half", ct][l0:l1].T

            layers = {}
            for t in range(max_forget):
                sz = P[t] * lchunk
                dst = lbuf[0][t][:sz].reshape(1, P[t], lchunk)
                np.copyto(dst, u_src_8(t).reshape(1, P[t], lchunk))
                layers[t] = dst

            for c in range(1, C8 + 1):
                r_c = max_forget - c
                pc, pc1, pt = P[c], P[c - 1], P[r_c]
                z = z_banks[c & 1][: pc * pt * lchunk].reshape(pc, pt, lchunk)
                src_rc = layers[r_c]
                cb0 = cand_buf[: src_rc.size].reshape(src_rc.shape)
                np.add(src_rc, neg_mu16, out=cb0)
                z.reshape(pc1, 4, pt, lchunk)[:] = cb0[:, None, :, :]
                np.maximum(z, u_src_8(c + r_c).reshape(pc, pt, lchunk), out=z)
                for j in range(1, r_c + 1):
                    src_l = layers[r_c - j]
                    view = z.reshape(pc1, 4, P[j - 1], 4, P[r_c - j], lchunk)
                    if j < 6:
                        cb = cand_buf[: src_l.size].reshape(src_l.shape)
                        np.add(src_l, np.int16(d_i - (j + 1) * m_i), out=cb)
                        cb4 = cb[:, None, :, :]
                    else:
                        cb4 = cand_buf[: pc1 * P[5] * P[r_c - 6] * lchunk].reshape(pc1, P[5], P[r_c - 6], lchunk)
                        np.add(src_l[:, None, :, :], n5_bonus[None, :, None, None], out=cb4)
                    for op, cl in PAIRS:
                        np.maximum(view[:, op, :, cl], cb4, out=view[:, op, :, cl])
                if j_skip is not None and r_c >= 1:
                    js = j_skip[r_c]
                    aft = u_src_8(c).reshape(pc, lchunk).astype(np.int32)
                    l0_d = layers[0][:, 0, :].astype(np.int32) - m_i
                    np.maximum(aft.reshape(pc1, 4, lchunk), l0_d[:, None, :], out=aft.reshape(pc1, 4, lchunk))
                    pt_step = max(1, min(pt, s32_buf.size // (pc * lchunk), cand_buf.size // (pc * lchunk)))
                    for y0 in range(0, pt, pt_step):
                        y1 = min(pt, y0 + pt_step)
                        ne = pc * (y1 - y0) * lchunk
                        c32 = s32_buf[:ne].reshape(pc, y1 - y0, lchunk)
                        np.add(aft[:, None, :], js[None, y0:y1, None], out=c32)
                        assert int(c32.max()) <= 32767
                        np.maximum(c32, -32768, out=c32)
                        cb = cand_buf[:ne].reshape(pc, y1 - y0, lchunk)
                        cb[:] = c32
                        np.maximum(z[:, y0:y1, :], cb, out=z[:, y0:y1, :])
                    for s in (1, 2):
                        if r_c >= s:
                            pr = P[r_c - s]
                            sl = layers[r_c - s]
                            c32 = s32_buf[: sl.size].reshape(sl.shape)
                            np.subtract(sl, (s + 1) * m_i, out=c32)
                            np.maximum(c32, -32768, out=c32)
                            cb = cand_buf[: sl.size].reshape(sl.shape)
                            cb[:] = c32
                            zv = z.reshape(pc1, 4, P[s], pr, lchunk)
                            np.maximum(zv, cb[:, None, None, :, :], out=zv)
                            if c + r_c - s <= max_forget:
                                uh = u_src_8(c + r_c - s).reshape(pc, pr, lchunk)
                                c32u = s32_buf[: uh.size].reshape(uh.shape)
                                np.subtract(uh, s * m_i, out=c32u)
                                np.maximum(c32u, -32768, out=c32u)
                                cbu = cand_buf[: uh.size].reshape(uh.shape)
                                cbu[:] = c32u
                                zvu = z.reshape(pc, P[s], pr, lchunk)
                                np.maximum(zvu, cbu[:, None, :, :], out=zvu)
                    if b_outer is not None:
                        for w in sorted(b_outer):
                            if r_c >= w:
                                bw = b_outer[w]; pw, pr = P[w], P[r_c - w]
                                sl = layers[r_c - w].astype(np.int32) - m_i
                                uh = u_src_8(c + r_c - w).reshape(pc, pr, lchunk).astype(np.int32)
                                np.maximum(uh.reshape(pc1, 4, pr, lchunk), sl[:, None, :, :], out=uh.reshape(pc1, 4, pr, lchunk))
                                zv = z.reshape(pc, pw, pr, lchunk)
                                w_step = max(1, min(pw, s32_buf.size // (pc * pr * lchunk), cand_buf.size // (pc * pr * lchunk)))
                                for w0 in range(0, pw, w_step):
                                    w1 = min(pw, w0 + w_step)
                                    ne = pc * (w1 - w0) * pr * lchunk
                                    c32 = s32_buf[:ne].reshape(pc, w1 - w0, pr, lchunk)
                                    np.add(uh[:, None, :, :], bw[None, w0:w1, None, None], out=c32)
                                    assert int(c32.max()) <= 32767
                                    np.maximum(c32, -32768, out=c32)
                                    cb = cand_buf[:ne].reshape(pc, w1 - w0, pr, lchunk)
                                    cb[:] = c32
                                    np.maximum(zv[:, w0:w1], cb, out=zv[:, w0:w1])
                cur = z
                bank_out = lbuf[c & 1]
                nl = {r_c: z} if c < C8 else None
                for t in reversed(range(r_c)):
                    n_el = pc * P[t] * lchunk
                    zv = cur.reshape(pc, P[t], 4, lchunk)
                    s32 = s32_buf[:n_el].reshape(pc, P[t], lchunk)
                    s32[:] = zv[:, :, 0]
                    s32 += zv[:, :, 1]
                    s32 += zv[:, :, 2]
                    s32 += zv[:, :, 3]
                    s32 >>= 2
                    dst_t = bank_out[t][:n_el].reshape(pc, P[t], lchunk)
                    dst_t[:] = s32
                    cur = dst_t
                    if nl is not None:
                        nl[t] = cur
                if g8_is_T[c]:
                    G8[c][l0:l1, :] = cur[:, 0, :].T
                else:
                    G8[c][:, l0:l1] = cur[:, 0, :]
                layers = nl
        del pool
    return G8, C8, g8_is_T


def sweep_2shape_zm(
    H0,
    H1,
    A,
    mu32,
    D32,
    N,
    J,
    C7_req=5,
    C6_req=6,
    C8_req=4,
    r_max7_req=6,
    r_max6_req=7,
    j_R7=(0, 1, 2, 3),
    j_L7=(1, 2, 3),
    j_R6=(0, 1, 2, 3),
    j_L6=(1, 2, 3),
    delL_max=4,
    delR_max=3,
    keep_B7=(5, 7),
    keep_BR7=(),
    keep_B6=(5, 7, 8),
    rc7_req=1024,
    rc6_req=1024,
    verify=False,
    return_T1=False,
    T0_buf=None,
    h1_relax_shift=0,
    h1_neg_shift=-1,
    h1_pos_shift=-1,
    sor_num=0,
    sor_shift=0,
    neg_mult=0,
    hoist_u75=False,
    grow=False,
):
    """Zero-mmap two-shape width-2A {(A, A), (A+1, A-1)} Bellman operator."""
    d_i, m_i = int(D32), int(mu32)
    NA = P[A]
    NH = NA // 2
    N1 = P[A - 1]
    N2 = P[A - 2]
    NH1 = P[A + 1] // 2
    assert H0.dtype == np.int16 and H0.shape == (NH + 1, NH)
    assert H1.dtype == np.int16 and H1.shape == (NH1, N1)
    hmin = min(int(H0.min()), int(H1.min()))
    hmax = max(int(H0.max()), int(H1.max()))
    j_R7_a = tuple(j for j in j_R7 if 0 <= j < A)
    j_L7_a = tuple(j for j in j_L7 if 1 <= j < A)
    j_R6_a = tuple(j for j in j_R6 if 0 <= j < A - 1)
    j_L6_a = tuple(j for j in j_L6 if 1 <= j < A + 1)
    all_j_small = [j for j in set(j_R7_a) | set(j_L7_a) | set(j_R6_a) | set(j_L6_a) if j < 5]
    max_js = max(all_j_small) if all_j_small else 0
    assert -26000 <= hmin <= hmax <= 22000
    assert -32768 <= hmin - m_i
    assert -32768 <= hmin + d_i - (max_js + 2) * m_i
    assert hmax + d_i - 2 * m_i <= 32767

    if verify:
        H0.flags.writeable = False
        H1.flags.writeable = False

    r6_chunk = min(N2, 64)
    r7_chunk = 4 * r6_chunk
    U = refill_2shape_zm(H0, H1, A)
    j_skip = prep_j_skip(J, A, mu32, N=N, D32=D32)
    b_outer = {w: (N[w].astype(np.int32) * d_i - w * m_i) for w in range(5, min(A, 7) + 1)}
    G8, C8, g8_is_T = build_G8_zm(H1, U, A, mu32, D32, N, hmin, hmax, C8_req=C8_req, r7_chunk=r7_chunk, j_skip=j_skip, b_outer=b_outer)

    # Prune U entries not referenced after refill and build_G8
    j_R7_max = max(j_R7_a) if j_R7_a else 0
    j_L7_max = max(j_L7_a) if j_L7_a else 0
    j_R6_max = max(j_R6_a) if j_R6_a else 0
    j_L6_max = max(j_L6_a) if j_L6_a else 0
    keep_8_b = set(A - 2 - j for j in j_R6_a if j >= 2) | set(A - k for k in keep_BR7 if k <= A)
    keep_7_b = set(A - 1 - j for j in j_R7_a if j >= 3)
    keep_L7_a = set(A - j for j in j_L7_a if j >= 3)
    keep_L6_a = set(A + 1 - j for j in j_L6_a if j >= 3)
    if A >= 7:
        for ku in list(U.keys()):
            if isinstance(ku, tuple) and isinstance(ku[0], int):
                ua, ub = ku
                keep = (
                    (ua == A and ub in keep_7_b)
                    or (ub == A and ua <= A - 4)
                    or (ub == A - 1 and (ua <= A - 3 or ua in keep_L7_a))
                    or (ub == A - 2 and ua in keep_L6_a)
                )
                if not keep:
                    del U[ku]
            elif isinstance(ku, tuple) and ku[0] == "8_half":
                if ku[1] not in keep_8_b:
                    del U[ku]

    def _u_minmax(ua, ub):
        if ua == A + 1:
            arr = U["84_half"] if ub == A - 3 else U["8_half", ub]
        elif ua == A and ub == A - 1:
            arr = U["76_half"]
        elif ua == A and ub == A - 2:
            arr = U["75_half"]
        elif ua == A and ub == A - 3:
            arr = U["74_half"]
        elif ua == A - 1 and ub == A - 1:
            arr = U["66_k4"]
        elif ua == A - 1 and ub == A - 2:
            arr = U["65_half"]
        else:
            arr = U[ua, ub]
        return int(arr.min()), int(arr.max())

    B = {}
    all_B = (set(keep_B7) & set(range(5, A + 1))) | (set(keep_BR7) & set(range(5, A + 1))) | (set(keep_B6) & set(range(5, A + 2)))
    for k in sorted(all_B):
        b32 = N[k].astype(np.int32) * d_i - k * m_i
        bmn, bmx = int(b32.min()), int(b32.max())
        assert -32768 <= bmn <= bmx <= 32767
        if k in keep_B7 and k <= A:
            umn, umx = _u_minmax(A + 1 - k, A)
            assert -32768 <= umn + bmn and umx + bmx <= 32767
        if k in keep_BR7 and k <= A:
            umn, umx = _u_minmax(A + 1, A - k)
            assert -32768 <= umn + bmn and umx + bmx <= 32767
        if k in keep_B6 and k <= A + 1:
            umn, umx = _u_minmax(A + 2 - k, A - 1)
            assert -32768 <= umn + bmn and umx + bmx <= 32767
        B[k] = b32.astype(np.int16)
        del b32

    HP = {}
    for j in sorted(set(j_R7_a) | set(j_L7_a) | set(j_R6_a) | set(j_L6_a)):
        if j >= 5:
            hp32 = N[j].astype(np.int32) * d_i + d_i - (j + 2) * m_i
            hpmn, hpmx = int(hp32.min()), int(hp32.max())
            assert -32768 <= hpmn <= hpmx <= 32767
            if j in j_R7_a:
                umn, umx = _u_minmax(A, A - 1 - j)
                assert -32768 <= umn + hpmn and umx + hpmx <= 32767
            if j in j_L7_a:
                umn, umx = _u_minmax(A - j, A - 1)
                assert -32768 <= umn + hpmn and umx + hpmx <= 32767
            if j in j_R6_a:
                umn, umx = _u_minmax(A + 1, A - 2 - j)
                assert -32768 <= umn + hpmn and umx + hpmx <= 32767
            if j in j_L6_a:
                umn, umx = _u_minmax(A + 1 - j, A - 2)
                assert -32768 <= umn + hpmn and umx + hpmx <= 32767
            HP[j] = hp32.astype(np.int16)
            del hp32

    C7 = min(C7_req, A - 2)
    C6 = min(C6_req, A - 1)
    r_max7 = min(A - 1, r_max7_req)
    r_max6 = min(A, r_max6_req)

    for c in range(C8 + 1):
        jc = J[A - c]
        assert -32768 <= int(G8[c].min()) + int(jc.min()) <= int(G8[c].max()) + int(jc.max()) <= 32767
    jmin_7 = [int(J[A + 1 - c].min()) for c in range(C7 + 1)]
    jmax_7 = [int(J[A + 1 - c].max()) for c in range(C7 + 1)]
    jmin_6 = [int(J[A + 2 - c].min()) for c in range(C6 + 1)]
    jmax_6 = [int(J[A + 2 - c].max()) for c in range(C6 + 1)]

    ml_bon7, min_b7, max_b7 = prep_ml_bonus(r_max7, mu32, D32, N)
    ml_bon6, min_b6, max_b6 = prep_ml_bonus(r_max6, mu32, D32, N)

    if grow:
        H76_out = np.empty((NH1, NA), np.int16)
        H85_out = np.empty((2 * P[A + 1], N1), np.int16)
        T0 = None
        T1_out = None
    else:
        H76_out = None
        H85_out = None
        if T0_buf is not None:
            T0 = T0_buf
            T0.fill(np.int16(-32768))
        else:
            T0 = np.full_like(H0, np.int16(-32768))
        T1_out = np.empty_like(H1) if return_T1 else None

    rc7 = min(N1, rc7_req)
    rc6 = min(N1, rc6_req)
    assert N2 >= r6_chunk

    # Staggered single pool for main sweep scratch
    pad = 192
    sz_H0 = NA * r7_chunk
    sz_B = max(NH * r7_chunk, NH1 * r6_chunk)
    sz_H1c = NH1 * r6_chunk
    sz_U66 = N1 * r6_chunk
    sz_t7 = rc7 * r7_chunk
    sz_s32_7L = (rc7 // 4) * r7_chunk
    sz_s32_7R = rc7 * r6_chunk
    sz_t6 = rc6 * r6_chunk
    sz_s32_6L = (rc6 // 4) * r6_chunk
    sz_d86 = min(NH1, 4096) * r6_chunk
    tot = (
        (sz_H0 + pad)
        + (sz_B + pad)
        + 4 * (sz_H1c + pad)
        + (sz_U66 + pad)
        + 2 * (sz_t7 + pad)
        + 2 * (sz_t6 + pad)
        + 2 * (sz_s32_7L + pad)
        + 2 * (sz_s32_7R + pad)
        + 2 * (sz_s32_6L + pad)
        + 2 * (sz_d86 + pad)
        + 512
    )
    pool = np.empty(tot, np.int16)
    p = 0
    H0_blk = pool[p : p + sz_H0].reshape(NA, r7_chunk); p += sz_H0 + pad
    scratch_B = pool[p : p + sz_B]; p += sz_B + pad
    av7_buf = scratch_B[: NH * r7_chunk].reshape(NH, r7_chunk)
    H1_fl_neg_buf = scratch_B[: NH1 * r6_chunk].reshape(NH1, r6_chunk)
    H1_col_buf = pool[p : p + sz_H1c].reshape(NH1, r6_chunk); p += sz_H1c + pad
    H1_col_neg = H1_col_buf
    T86_col = pool[p : p + sz_H1c].reshape(NH1, r6_chunk); p += sz_H1c + pad
    u85_col_buf = pool[p : p + sz_H1c].reshape(NH1, r6_chunk); p += sz_H1c + pad
    u85_fl_buf = pool[p : p + sz_H1c].reshape(NH1, r6_chunk); p += sz_H1c + pad
    U66_blk = pool[p : p + sz_U66].reshape(N1, r6_chunk); p += sz_U66 + pad
    t7_buf = pool[p : p + sz_t7].reshape(rc7, r7_chunk); p += sz_t7 + pad
    tmp7_buf = pool[p : p + sz_t7].reshape(rc7, r7_chunk); p += sz_t7 + pad
    t6_buf = pool[p : p + sz_t6].reshape(rc6, r6_chunk); p += sz_t6 + pad
    tmp6_buf = pool[p : p + sz_t6].reshape(rc6, r6_chunk); p += sz_t6 + pad
    if p & 1:
        p += 1
    s32_7L = pool[p : p + 2 * sz_s32_7L].view(np.int32).reshape(rc7 // 4, r7_chunk); p += 2 * sz_s32_7L + pad
    if p & 1:
        p += 1
    s32_7R = pool[p : p + 2 * sz_s32_7R].view(np.int32).reshape(rc7, r6_chunk); p += 2 * sz_s32_7R + pad
    if p & 1:
        p += 1
    s32_6L = pool[p : p + 2 * sz_s32_6L].view(np.int32).reshape(rc6 // 4, r6_chunk); p += 2 * sz_s32_6L + pad
    if p & 1:
        p += 1
    d86_s32 = pool[p : p + 2 * sz_d86].view(np.int32).reshape(min(NH1, 4096), r6_chunk); p += 2 * sz_d86 + pad

    # Alias helpers7.cA/cB onto av7_buf/T86_col, and tmp_av onto T86_col? No! T86_col holds R-read during offer_block_zm!
    # Wait: offer_block_zm uses tmp_av ONLY when y0 is odd! At line 1779, T86_col ALREADY holds Phase A's R-read average!
    # So tmp_av MUST NOT alias T86_col — alias tmp_av onto H0_blk[:NH] (which is completely done after Phase A)!
    helpers7 = make_sym_helpers(A, r7_chunk, cA=av7_buf, cB=T86_col.reshape(NH, r7_chunk))
    tmp_av7 = H0_blk[:NH]
    helpers6 = make_sym_helpers(A - 1, r6_chunk)
    gap_sc = GapScratch([(A, C7, r_max7, r7_chunk), (A + 1, C6, r_max6, r6_chunk)])
    gap_sc7 = gap_sc
    gap_sc6 = gap_sc

    neg_mu = np.int16(-m_i)
    bonus0 = np.int16(d_i - 2 * m_i)
    bonus1 = np.int16(d_i - 3 * m_i)
    bonus2 = np.int16(d_i - 4 * m_i)
    bonus3 = np.int16(d_i - 5 * m_i)
    f_rc6 = flip(dig_of(rc6))
    f_r6c = flip(dig_of(r6_chunk))
    f_rc7 = flip(dig_of(rc7))
    f_r7c = flip(dig_of(r7_chunk))
    f_A2 = flip(A - 2)
    f_A3 = flip(A - 3)
    f_A4 = flip(A - 4) if A >= 4 else None
    fm6 = (N1 - 1) // 3
    fm5 = (N2 - 1) // 3
    fm4 = (P[A - 3] - 1) // 3 if A >= 4 else 0

    # Sweep-level hoisted tables (RAM-slimmed: -24 MiB vs pre-expanding u74/u84/u83!)
    has_j0_7 = 0 in j_R7_a
    has_j1_7 = 1 in j_R7_a
    u74_j2 = None
    u73_j3 = (
        (U[A, A - 4] + bonus3)
        if (3 in j_R7_a and A >= 4 and P[A - 4] < r7_chunk)
        else None
    )
    can_hoist_j1_7 = hoist_u75 and has_j1_7 and (N2 >= r7_chunk)
    jR7_loop = [
        j for j in j_R7_a
        if not (
            (j == 0 and has_j0_7 and N1 >= r7_chunk)
            or (j == 1 and can_hoist_j1_7)
            or (j == 2 and u74_j2 is not None)
            or (j == 3 and u73_j3 is not None)
        )
    ]

    has_j0_6 = 0 in j_R6_a
    has_j1_6 = 1 in j_R6_a
    u84_col_buf = None
    u84_fl_buf = None
    u83_ev = None
    u83_fl = None
    u82_j3 = (
        (expand_xor_half(U["8_half", A - 5], A + 1, A - 5) + bonus3)
        if (3 in j_R6_a and A >= 5 and P[A - 5] < r6_chunk)
        else None
    )
    u80_j5 = (
        expand_xor_half(U["8_half", 0], A + 1, 0)[:, 0]
        if (5 in j_R6_a and A == 7)
        else None
    )
    H1_delR0_neg = None
    jR6_loop = [
        j for j in j_R6_a
        if not (
            (j == 0 and has_j0_6)
            or (j == 1 and u84_col_buf is not None)
            or (j == 2 and u83_ev is not None)
            or (j == 3 and u82_j3 is not None)
            or (j == 5 and u80_j5 is not None)
        )
    ]

    # Check which u_src7 / u_half7 slices G7 actually needs
    r_init7 = min(A - 1, r_max7)
    ct7_set = set(range(r_init7 + 1))
    ct7_hset = {c + min(A - c, r_max7) for c in range(1, C7 + 1)} | set(range(1, C7 + 1))
    need_u67_f = (A - 1) in ct7_set
    need_u67_h = ((A - 1) in ct7_hset) and not need_u67_f
    need_u57_f = (A - 2) in ct7_set
    need_u57_h = ((A - 2) in ct7_hset) and not need_u57_f
    need_u47_f = (A - 3) in ct7_set
    need_u47_h = ((A - 3) in ct7_hset) and not need_u47_f

    min1 = 100000
    sum1 = 0
    n_delL7 = min(A + 1, delL_max)
    n_delL6 = min(A + 2, delL_max)
    n_delR = min(A, delR_max)
    u85_strip = min(NH1, 4096)
    u85_s32 = d86_s32[:u85_strip]
    d86_step = min(NH1, 4096)
    keep_B7_a = tuple(k for k in keep_B7 if 5 <= k <= A)
    keep_BR7_a = tuple(k for k in keep_BR7 if 5 <= k <= A)
    keep_B6_a = tuple(k for k in keep_B6 if 5 <= k <= A + 1)

    yjs_by_x = {x: tuple(int(z) for z in np.nonzero(pair[x])[0]) for x in (0, 2)}
    ljs_by_y = {y: tuple(int(z) for z in np.nonzero(pair[y])[0]) for y in range(4)}

    for r1_6_off in range(0, N2, r6_chunk):
        r1_7_off = 4 * r1_6_off
        c_fl5 = (r1_6_off ^ fm5) & ~(r6_chunk - 1)
        if H1_delR0_neg is not None:
            np.add(H1[:, r1_7_off : r1_7_off + r7_chunk], neg_mu, out=H1_delR0_neg)

        # Compute U[A+1, A-2] + bonus0 once per r1_6_off (shared across y0=0,2,1,3)
        if has_j0_6:
            for s0 in range(0, NH1, u85_strip):
                s1 = s0 + u85_strip
                _drop1_zm(H1[s0:s1, 4 * r1_6_off : 4 * (r1_6_off + r6_chunk)], u85_col_buf[s0:s1], u85_s32.ravel())
                u85_col_buf[s0:s1] += bonus0
                _drop1_zm(H1[s0:s1, 4 * c_fl5 : 4 * (c_fl5 + r6_chunk)], tmp6_buf[:u85_strip] if u85_strip <= rc6 else u85_fl_buf[s0:s1], u85_s32.ravel())
                if u85_strip <= rc6:
                    np.take(tmp6_buf[:u85_strip], f_r6c, axis=1, out=u85_fl_buf[s0:s1])
                else:
                    u85_fl_buf[s0:s1] = u85_fl_buf[s0:s1][:, f_r6c]
                u85_fl_buf[s0:s1] += bonus0

        # Hoist Phase B j=1 (u84_col/fl + bonus1) once per r1_6_off (only when yj1_6 in (1, 3)!)
        yj1_6 = (r1_6_off >> (2 * (A - 3))) & 3 if u84_col_buf is not None else -1
        if yj1_6 in (1, 3):
            off4 = r1_6_off & (P[A - 3] - 1)
            c_fl4 = (off4 ^ fm4) & ~(r6_chunk - 1)
            np.add(U["84_half"][:, off4 : off4 + r6_chunk], bonus1, out=u84_col_buf)
            np.take(U["84_half"][:, c_fl4 : c_fl4 + r6_chunk], f_r6c, axis=1, out=u84_fl_buf)
            u84_fl_buf += bonus1

        # Hoist Phase A j=0 (u76_r1) and optionally j=1 (u75_r1) once per r1_6_off (in-place += saves 8-16 MiB RSS!)
        if has_j0_7 and N1 >= r7_chunk:
            u76_r1 = extract_half_cols(U["76_half"], A, A - 1, r1_7_off, r7_chunk)
            u76_r1 += bonus0
        else:
            u76_r1 = None
        yj1_7 = (r1_7_off >> (2 * (A - 2))) & 3 if can_hoist_j1_7 else -1
        if yj1_7 in (1, 3):
            u75_r1 = extract_half_cols(U["75_half"], A, A - 2, r1_7_off & (N2 - 1), r7_chunk)
            u75_r1 += bonus1
        else:
            u75_r1 = None
        yj2_7 = (r1_7_off >> (2 * (A - 3))) & 3 if u74_j2 is not None else -1
        yj2_6 = (r1_6_off >> (2 * (A - 4))) & 3 if u83_ev is not None else -1

        ur7_slices = []
        for j in j_L7_a:
            a_rem = A - j
            if a_rem == A - 1:
                sl = np.empty((N1, r7_chunk), np.int16)
                for q in range(4):
                    extract_block_zm(U["66_k4"], A - 1, r1_7_off + q * r6_chunk, r6_chunk, helpers6, U66_blk)
                    sl[:, q * r6_chunk : (q + 1) * r6_chunk] = U66_blk
            elif a_rem == A - 2:
                sl = extract_half_T_cols(U["65_half"], A - 1, A - 2, r1_7_off, r7_chunk).copy()
            else:
                sl = U[a_rem, A - 1][:, r1_7_off : r1_7_off + r7_chunk].copy()
            if j < 5:
                sl += np.int16(d_i - (j + 2) * m_i)
            ur7_slices.append((j, a_rem, sl))

        ur6_slices = []
        for j in j_L6_a:
            a_rem = A + 1 - j
            if a_rem == A:
                sl = extract_half_cols(U["75_half"], A, A - 2, r1_6_off, r6_chunk)
            elif a_rem == A - 1:
                sl = extract_half_cols(U["65_half"], A - 1, A - 2, r1_6_off, r6_chunk)
            else:
                sl = U[a_rem, A - 2][:, r1_6_off : r1_6_off + r6_chunk].copy()
            if j < 5:
                sl += np.int16(d_i - (j + 2) * m_i)
            ur6_slices.append((j, a_rem, sl))

        for y0 in (0, 2, 1, 3):
            r6_0 = y0 * N2 + r1_6_off
            r6_1 = r6_0 + r6_chunk
            r6_fl = (r6_0 ^ fm6) & ~(r6_chunk - 1)
            r7_0 = 4 * r6_0
            r7_1 = r7_0 + r7_chunk
            ljs_y0 = ljs_by_y[y0]

            np.copyto(H1_col_buf, H1[:, r6_0:r6_1])
            extract_block_zm(H0, A, r7_0, r7_chunk, helpers7, H0_blk)

            # ---- On-the-fly G7 for r7_0:r7_1 ----
            u67_blk = extract_half_T_cols(U["76_half"], A, A - 1, r7_0, r7_chunk) if need_u67_f else None
            u67_h = extract_half_T_even_cols(U["76_half"], A, A - 1, r7_0, r7_chunk, f_r7c, f_A2) if need_u67_h else None
            u57_blk = extract_half_T_cols(U["75_half"], A, A - 2, r7_0, r7_chunk) if need_u57_f else None
            u57_h = extract_half_T_even_cols(U["75_half"], A, A - 2, r7_0, r7_chunk, f_r7c, f_A3) if need_u57_h else None
            u47_blk = extract_half_T_cols(U["74_half"], A, A - 3, r7_0, r7_chunk) if need_u47_f else None
            u47_h = extract_half_T_even_cols(U["74_half"], A, A - 3, r7_0, r7_chunk, f_r7c, f_A4) if (need_u47_h and A >= 4) else None

            def u_src7(ct):
                if ct == A - 1:
                    return u67_blk
                if ct == A - 2:
                    return u57_blk
                if ct == A - 3:
                    return u47_blk
                return U[ct, A][:, r7_0:r7_1]

            def u_half7(ct):
                if ct == A:
                    return H0_blk.reshape(4, -1, r7_chunk)[::2]
                if ct == A - 1:
                    return u67_h if u67_h is not None else u67_blk.reshape(4, -1, r7_chunk)[::2]
                if ct == A - 2:
                    return u57_h if u57_h is not None else u57_blk.reshape(4, -1, r7_chunk)[::2]
                if ct == A - 3:
                    return u47_h if u47_h is not None else u47_blk.reshape(4, -1, r7_chunk)[::2]
                return U[ct, A][:, r7_0:r7_1].reshape(4, -1, r7_chunk)[::2]

            G7 = build_gaps_outer_zm(
                u_src7, A, C7, r_max7, r7_chunk, mu32, D32, hmin, hmax, gap_sc7, u_half7, ml_bon7, min_b7, max_b7, j_skip=j_skip, b_outer=b_outer
            )
            del u67_blk, u67_h, u57_blk, u57_h, u47_blk, u47_h
            for c in range(C7 + 1):
                assert -32768 <= int(G7[c].min()) + jmin_7[c] <= int(G7[c].max()) + jmax_7[c] <= 32767

            H0_blk += neg_mu

            # ---- PHASE A: Decision (A+1, A) ----
            delR_specs = []
            for pos in range(n_delR):
                suf = P[A - 1 - pos]
                unit = 4 * suf
                if suf >= r7_chunk:
                    c0 = (r7_0 // unit) * suf + (r7_0 % suf)
                    delR_specs.append((True, c0, c0 + r7_chunk, 0, 0))
                else:
                    c0 = (r7_0 // unit) * suf
                    c1 = (r7_1 // unit) * suf
                    delR_specs.append((False, c0, c1, r7_chunk // unit, suf))

            uk7_contig = {k: np.ascontiguousarray(U[A + 1 - k, A][:, r7_0:r7_1]) for k in keep_B7_a}

            for x in (0, 2):
                xh = x // 2
                l_off = x * NA
                h_x = H0_blk[x * N1 : (x + 1) * N1]
                g0_sl = G7[0]
                gc_list = [G7[c][xh * P[c - 1] : (xh + 1) * P[c - 1]] for c in range(1, C7 + 1)]
                uk_list = [(k, B[k][x * P[k - 1] : (x + 1) * P[k - 1]], uk7_contig[k]) for k in keep_B7_a]
                pair_j0 = (u76_r1 is not None) and bool(pair[x, y0])
                pair_j1 = (u75_r1 is not None) and bool(pair[x, yj1_7])
                pair_j2 = (u74_j2 is not None) and bool(pair[x, yj2_7])
                yjs_x = yjs_by_x[x]

                for i0 in range(0, NA, rc7):
                    i1 = i0 + rc7
                    li0 = xh * NA + i0
                    li1 = xh * NA + i1

                    # 1a. Delete L[0]
                    np.copyto(t7_buf, H0_blk[i0:i1])

                    # 1b. Delete L[1..n_delL7-1]
                    for pos in range(1, n_delL7):
                        unit = P[A + 1 - pos]
                        suf = P[A - pos]
                        if unit <= rc7:
                            tv = t7_buf.reshape(rc7 // unit, 4, suf, r7_chunk)
                            np.maximum(tv, h_x.reshape(P[pos - 1], suf, r7_chunk)[i0 // unit : i1 // unit, None, :, :], out=tv)
                        else:
                            pre_idx = i0 // unit
                            off = i0 % suf
                            np.maximum(t7_buf, h_x[pre_idx * suf + off : pre_idx * suf + off + rc7], out=t7_buf)

                    # 1c. Delete R[0..n_delR-1] -> H1 - mu
                    for idx_r, (is_big, c0, c1, n_blk, suf) in enumerate(delR_specs):
                        if idx_r == 0 and H1_delR0_neg is not None:
                            np.maximum(t7_buf, H1_delR0_neg[li0:li1], out=t7_buf)
                        elif is_big:
                            np.add(H1[li0:li1, c0:c1], neg_mu, out=tmp7_buf)
                            np.maximum(t7_buf, tmp7_buf, out=t7_buf)
                        else:
                            tv = t7_buf.reshape(rc7, n_blk, 4, suf)
                            tmp_sl = tmp7_buf[:, : c1 - c0]
                            if c0 == r6_0 and c1 == r6_1:
                                np.add(H1_col_buf[li0:li1], neg_mu, out=tmp_sl)
                            else:
                                np.add(H1[li0:li1, c0:c1], neg_mu, out=tmp_sl)
                            np.maximum(tv, tmp_sl.reshape(rc7, n_blk, 1, suf), out=tv)

                    # 2a. Pair L[0]-R[j]
                    if pair_j0:
                        np.maximum(t7_buf, u76_r1[i0:i1], out=t7_buf)
                    if pair_j1:
                        np.maximum(t7_buf, u75_r1[i0:i1], out=t7_buf)
                    if pair_j2:
                        np.maximum(t7_buf, u74_j2[i0:i1], out=t7_buf)
                    if u73_j3 is not None:
                        rem3 = P[A - 4]
                        tv3 = t7_buf.reshape(rc7, r7_chunk // (4 * rem3), 4, rem3)
                        u3_sl = u73_j3[i0:i1, None, :]
                        for yj in yjs_x:
                            np.maximum(tv3[:, :, yj, :], u3_sl, out=tv3[:, :, yj, :])
                    for j in jR7_loop:
                        b_rem = A - 1 - j
                        rem_sz = P[b_rem]
                        if rem_sz >= r7_chunk:
                            yj = (r7_0 >> (2 * b_rem)) & 3
                            if pair[x, yj]:
                                bonus = np.int16(d_i - (j + 2) * m_i)
                                if j == 1:
                                    src = slice_half_rows_cols(U["75_half"], A, A - 2, i0, rc7, r7_0 & (rem_sz - 1), r7_chunk, f_rc7, f_r7c)
                                elif j == 2:
                                    src = slice_half_rows_cols(U["74_half"], A, A - 3, i0, rc7, r7_0 & (rem_sz - 1), r7_chunk, f_rc7, f_r7c)
                                else:
                                    off = r7_0 & (rem_sz - 1)
                                    src = U[A, b_rem][i0:i1, off : off + r7_chunk]
                                np.add(src, bonus, out=tmp7_buf)
                                np.maximum(t7_buf, tmp7_buf, out=t7_buf)
                        else:
                            n_sk = r7_chunk // (4 * rem_sz)
                            tv = t7_buf.reshape(rc7, n_sk, 4, rem_sz)
                            if j >= 5:
                                sk0 = r7_0 // (4 * rem_sz)
                                hp_sl = HP[j][sk0 : sk0 + n_sk]
                                cand = tmp7_buf.ravel()[: rc7 * n_sk * rem_sz].reshape(rc7, n_sk, rem_sz)
                                np.add(U[A, b_rem][i0:i1, None, :], hp_sl[None, :, None], out=cand)
                                for yj in yjs_x:
                                    np.maximum(tv[:, :, yj, :], cand, out=tv[:, :, yj, :])
                            else:
                                bonus = np.int16(d_i - (j + 2) * m_i)
                                cand = tmp7_buf.ravel()[: rc7 * rem_sz].reshape(rc7, rem_sz)
                                if j == 1:
                                    np.add(slice_half_rows_cols(U["75_half"], A, A - 2, i0, rc7, 0, rem_sz, f_rc7, flip(A - 2)), bonus, out=cand)
                                elif j == 2:
                                    np.add(slice_half_rows_cols(U["74_half"], A, A - 3, i0, rc7, 0, rem_sz, f_rc7, flip(A - 3)), bonus, out=cand)
                                else:
                                    np.add(U[A, b_rem][i0:i1], bonus, out=cand)
                                for yj in yjs_x:
                                    np.maximum(tv[:, :, yj, :], cand[:, None, :], out=tv[:, :, yj, :])

                    # 2b. Pair R[0]-L[j]
                    for j, a_rem, ur_sl in ur7_slices:
                        rem_sz = P[a_rem]
                        unit = 4 * rem_sz
                        if j >= 5:
                            if unit <= rc7:
                                n_pre = rc7 // unit
                                tv = t7_buf.reshape(n_pre, 4, rem_sz, r7_chunk)
                                hp_sl = HP[j][x * P[j - 1] + i0 // unit : x * P[j - 1] + i1 // unit]
                                cand = tmp7_buf[: n_pre * rem_sz].reshape(n_pre, rem_sz, r7_chunk)
                                np.add(ur_sl[None, :, :], hp_sl[:, None, None], out=cand)
                                for lj in ljs_y0:
                                    np.maximum(tv[:, lj, :, :], cand, out=tv[:, lj, :, :])
                            else:
                                lj = (i0 // rem_sz) & 3
                                if pair[y0, lj]:
                                    pre = x * P[j - 1] + i0 // unit
                                    np.add(ur_sl[(i0 & (rem_sz - 1)) : (i0 & (rem_sz - 1)) + rc7], HP[j][pre], out=tmp7_buf)
                                    np.maximum(t7_buf, tmp7_buf, out=t7_buf)
                        else:
                            if unit <= rc7:
                                tv = t7_buf.reshape(rc7 // unit, 4, rem_sz, r7_chunk)
                                for lj in ljs_y0:
                                    np.maximum(tv[:, lj, :, :], ur_sl[None, :, :], out=tv[:, lj, :, :])
                            else:
                                lj = (i0 // rem_sz) & 3
                                if pair[y0, lj]:
                                    off = i0 & (rem_sz - 1)
                                    np.maximum(t7_buf, ur_sl[off : off + rc7], out=t7_buf)

                    # 3a. Local stopped fold on L (c = 0..C7)
                    np.add(J[A + 1][l_off + i0 : l_off + i1, None], g0_sl, out=tmp7_buf)
                    np.maximum(t7_buf, tmp7_buf, out=t7_buf)
                    for c, gc_a in enumerate(gc_list, 1):
                        sz = P[A + 1 - c]
                        if sz <= rc7:
                            tv = t7_buf.reshape(-1, sz, r7_chunk)
                            bv = tmp7_buf.reshape(-1, sz, r7_chunk)
                            np.add(gc_a[i0 // sz : i1 // sz, None, :], J[A + 1 - c][None, :, None], out=bv)
                            np.maximum(tv, bv, out=tv)
                        else:
                            np.add(gc_a[i0 // sz : i0 // sz + 1], J[A + 1 - c][i0 % sz : i0 % sz + rc7, None], out=tmp7_buf)
                            np.maximum(t7_buf, tmp7_buf, out=t7_buf)

                    # 3b. Local stopped fold on R (c = 0..C8)
                    np.add(G8[0][0, li0:li1, None], J[A][None, r7_0:r7_1], out=tmp7_buf)
                    np.maximum(t7_buf, tmp7_buf, out=t7_buf)
                    for c in range(1, C8 + 1):
                        sz_r = P[A - c]
                        if g8_is_T[c]:
                            tv = t7_buf.reshape(rc7, r7_chunk // sz_r, sz_r)
                            bv = tmp7_buf.reshape(rc7, r7_chunk // sz_r, sz_r)
                            np.add(G8[c][li0:li1, r7_0 // sz_r : r7_1 // sz_r][:, :, None], J[A - c][None, None, :], out=bv)
                            np.maximum(tv, bv, out=tv)
                        else:
                            rc_idx = r7_0 // sz_r
                            ro = r7_0 % sz_r
                            np.add(G8[c][rc_idx, li0:li1, None], J[A - c][None, ro : ro + r7_chunk], out=tmp7_buf)
                            np.maximum(t7_buf, tmp7_buf, out=t7_buf)

                    # 4a. Direct prefix fold on L (k in keep_B7)
                    for k, bk, uk in uk_list:
                        sz = P[A + 1 - k]
                        if sz <= rc7:
                            tv = t7_buf.reshape(-1, sz, r7_chunk)
                            bv = tmp7_buf.reshape(-1, sz, r7_chunk)
                            np.add(bk[i0 // sz : i1 // sz, None, None], uk[None, :, :], out=bv)
                            np.maximum(tv, bv, out=tv)
                        else:
                            np.add(bk[i0 // sz], uk[i0 % sz : i0 % sz + rc7], out=tmp7_buf)
                            np.maximum(t7_buf, tmp7_buf, out=t7_buf)

                    # 4b. Direct prefix fold on R (k in keep_BR7) -> B[k](R[:k]) + U[A+1, A-k](L, R[k:])
                    for k in keep_BR7_a:
                        b_rem = A - k
                        sz_r = P[b_rem]
                        u8_b = U["84_half"] if (b_rem == A - 3) else U["8_half", b_rem]
                        if sz_r <= r7_chunk:
                            tv = t7_buf.reshape(rc7, r7_chunk // sz_r, sz_r)
                            bv = tmp7_buf.reshape(rc7, r7_chunk // sz_r, sz_r)
                            np.add(B[k][r7_0 // sz_r : r7_1 // sz_r][None, :, None], u8_b[li0:li1, None, :], out=bv)
                            np.maximum(tv, bv, out=tv)
                        else:
                            ro = r7_0 % sz_r
                            np.add(B[k][r7_0 // sz_r], u8_b[li0:li1, ro : ro + r7_chunk], out=tmp7_buf)
                            np.maximum(t7_buf, tmp7_buf, out=t7_buf)

                    if grow:
                        H76_out[li0:li1, r7_0:r7_1] = t7_buf
                    else:
                        # Average over L[A] -> av7_buf (for T0)
                        tv4L = t7_buf.reshape(-1, 4, r7_chunk)
                        s32_7L[:] = tv4L[:, 0]
                        s32_7L += tv4L[:, 1]
                        s32_7L += tv4L[:, 2]
                        s32_7L += tv4L[:, 3]
                        s32_7L >>= 2
                        av7_buf[xh * N1 + i0 // 4 : xh * N1 + i1 // 4] = s32_7L

                        # Average over R[A-1] -> T86_col (R-read branch of H1)
                        tv4R = t7_buf.reshape(rc7, r6_chunk, 4)
                        s32_7R[:] = tv4R[:, :, 0]
                        s32_7R += tv4R[:, :, 1]
                        s32_7R += tv4R[:, :, 2]
                        s32_7R += tv4R[:, :, 3]
                        s32_7R >>= 2
                        T86_col[li0:li1] = s32_7R

            if not grow:
                offer_block_zm(T0, A, r7_0, r7_chunk, av7_buf, helpers7, tmp_av7)
            del G7

            # ---- On-the-fly G6 for r6_0:r6_1 ----
            u76_blk = extract_half_cols(U["76_half"], A, A - 1, r6_0, r6_chunk)
            extract_block_zm(U["66_k4"], A - 1, r6_0, r6_chunk, helpers6, U66_blk)
            u56_blk = extract_half_T_cols(U["65_half"], A - 1, A - 2, r6_0, r6_chunk)

            def u_src6(ct):
                if ct == A:
                    return u76_blk
                if ct == A - 1:
                    return U66_blk
                if ct == A - 2:
                    return u56_blk
                return U[ct, A - 1][:, r6_0:r6_1]

            def u_half6(ct):
                if ct == A + 1:
                    return H1_col_buf
                if ct == A:
                    return u76_blk.reshape(4, -1, r6_chunk)[::2]
                if ct == A - 1:
                    return U66_blk.reshape(4, -1, r6_chunk)[::2]
                if ct == A - 2:
                    return u56_blk.reshape(4, -1, r6_chunk)[::2]
                return U[ct, A - 1][:, r6_0:r6_1].reshape(4, -1, r6_chunk)[::2]

            G6 = build_gaps_outer_zm(
                u_src6, A + 1, C6, r_max6, r6_chunk, mu32, D32, hmin, hmax, gap_sc6, u_half6, ml_bon6, min_b6, max_b6, j_skip=j_skip, b_outer=b_outer
            )
            for c in range(C6 + 1):
                assert -32768 <= int(G6[c].min()) + jmin_6[c] <= int(G6[c].max()) + jmax_6[c] <= 32767

            # ---- PHASE B: Decision (A+2, A-1) -> max into T86_col (L-read branch of H1) ----
            # Mutate H1_col_buf in-place to H1_col_neg after G6 is done (-4 MiB RAM!)
            H1_col_buf += neg_mu
            np.take(H1[:, r6_fl : r6_fl + r6_chunk], f_r6c, axis=1, out=H1_fl_neg_buf)
            H1_fl_neg_buf += neg_mu
            H1_fl_neg = H1_fl_neg_buf

            N_A1 = P[A + 1]
            fm_A1 = (N_A1 - 1) // 3
            a6_dec = A + 2

            uk6_map = {}
            for k in keep_B6_a:
                a_rem = a6_dec - k
                if a_rem == A:
                    uk6_map[k] = u76_blk
                elif a_rem == A - 1:
                    uk6_map[k] = U66_blk
                elif a_rem == A - 2:
                    uk6_map[k] = np.ascontiguousarray(u56_blk)
                else:
                    uk6_map[k] = np.ascontiguousarray(U[a_rem, A - 1][:, r6_0:r6_1])

            for x in (0, 2):
                xh = x // 2
                l_off = x * N_A1
                h1_x = H1_col_neg[xh * NA : (xh + 1) * NA]
                g0_sl = G6[0]
                gc_list = [G6[c][xh * P[c - 1] : (xh + 1) * P[c - 1]] for c in range(1, C6 + 1)]
                uk_list = [(k, B[k][x * P[k - 1] : (x + 1) * P[k - 1]], uk6_map[k]) for k in keep_B6_a]
                pair_j0_6 = has_j0_6 and bool(pair[x, y0])
                pair_j1_6 = (u84_col_buf is not None) and (yj1_6 in (1, 3)) and bool(pair[x, yj1_6])
                pair_j2_6 = (u83_ev is not None) and bool(pair[x, yj2_6])
                yjs_x = yjs_by_x[x]

                for i0 in range(0, N_A1, rc6):
                    i1 = i0 + rc6

                    # 1a. Delete L[0] -> H1(L[1..A+1], R_6) - mu
                    l1_lead = i0 >> (2 * A)
                    if l1_lead % 2 == 0:
                        j0 = (l1_lead // 2) * NA + (i0 & (NA - 1))
                        np.copyto(t6_buf, H1_col_neg[j0 : j0 + rc6])
                    else:
                        i_fl = (i0 ^ fm_A1) & ~(rc6 - 1)
                        j0 = ((i_fl >> (2 * A)) // 2) * NA + (i_fl & (NA - 1))
                        np.take(H1_fl_neg[j0 : j0 + rc6], f_rc6, axis=0, out=t6_buf)

                    # 1b. Delete L[1..n_delL6-1]
                    for pos in range(1, n_delL6):
                        unit = P[a6_dec - pos]
                        suf = P[A + 1 - pos]
                        if unit <= rc6:
                            tv = t6_buf.reshape(rc6 // unit, 4, suf, r6_chunk)
                            np.maximum(tv, h1_x.reshape(P[pos - 1], suf, r6_chunk)[i0 // unit : i1 // unit, None, :, :], out=tv)
                        else:
                            pre_idx = i0 // unit
                            off = i0 % suf
                            np.maximum(t6_buf, h1_x[pre_idx * suf + off : pre_idx * suf + off + rc6], out=t6_buf)

                    # 2a. Pair L[0]-R[j]
                    if pair_j0_6:
                        if l1_lead % 2 == 0:
                            np.maximum(t6_buf, u85_col_buf[j0 : j0 + rc6], out=t6_buf)
                        else:
                            np.take(u85_fl_buf[j0 : j0 + rc6], f_rc6, axis=0, out=tmp6_buf)
                            np.maximum(t6_buf, tmp6_buf, out=t6_buf)
                    if pair_j1_6:
                        if l1_lead % 2 == 0:
                            np.maximum(t6_buf, u84_col_buf[j0 : j0 + rc6], out=t6_buf)
                        else:
                            np.take(u84_fl_buf[j0 : j0 + rc6], f_rc6, axis=0, out=tmp6_buf)
                            np.maximum(t6_buf, tmp6_buf, out=t6_buf)
                    if pair_j2_6:
                        if l1_lead % 2 == 0:
                            np.maximum(t6_buf, u83_ev[j0 : j0 + rc6], out=t6_buf)
                        else:
                            np.take(u83_fl[j0 : j0 + rc6], f_rc6, axis=0, out=tmp6_buf)
                            np.maximum(t6_buf, tmp6_buf, out=t6_buf)
                    if u82_j3 is not None:
                        rem3 = P[A - 5]
                        tv3 = t6_buf.reshape(rc6, r6_chunk // (4 * rem3), 4, rem3)
                        u3_sl = u82_j3[i0:i1, None, :]
                        for yj in yjs_x:
                            np.maximum(tv3[:, :, yj, :], u3_sl, out=tv3[:, :, yj, :])
                    if u80_j5 is not None:
                        n_sk = r6_chunk // 4
                        sk0 = r6_0 // 4
                        hp_sl = HP[5][sk0 : sk0 + n_sk]
                        tv5 = t6_buf.reshape(rc6, n_sk, 4)
                        cand = tmp6_buf[:, :n_sk]
                        np.add(u80_j5[i0:i1, None], hp_sl[None, :], out=cand)
                        for yj in yjs_x:
                            np.maximum(tv5[:, :, yj], cand, out=tv5[:, :, yj])
                    for j in jR6_loop:
                        b_rem = A - 2 - j
                        rem_sz = P[b_rem]
                        if rem_sz >= r6_chunk:
                            yj = (r6_0 >> (2 * b_rem)) & 3
                            if pair[x, yj]:
                                bonus = np.int16(d_i - (j + 2) * m_i)
                                src = slice_half_rows_cols(
                                    U["84_half"] if j == 1 else U["8_half", b_rem],
                                    A + 1, b_rem, i0, rc6, r6_0 & (rem_sz - 1), r6_chunk, f_rc6, f_r6c,
                                )
                                np.add(src, bonus, out=tmp6_buf)
                                np.maximum(t6_buf, tmp6_buf, out=t6_buf)
                        else:
                            n_sk = r6_chunk // (4 * rem_sz)
                            tv = t6_buf.reshape(rc6, n_sk, 4, rem_sz)
                            src_full = slice_half_rows_cols(
                                U["84_half"] if j == 1 else U["8_half", b_rem],
                                A + 1, b_rem, i0, rc6, 0, rem_sz, f_rc6, flip(b_rem),
                            )
                            if j >= 5:
                                sk0 = r6_0 // (4 * rem_sz)
                                hp_sl = HP[j][sk0 : sk0 + n_sk]
                                cand = tmp6_buf.ravel()[: rc6 * n_sk * rem_sz].reshape(rc6, n_sk, rem_sz)
                                np.add(src_full[:, None, :], hp_sl[None, :, None], out=cand)
                                for yj in yjs_x:
                                    np.maximum(tv[:, :, yj, :], cand, out=tv[:, :, yj, :])
                            else:
                                bonus = np.int16(d_i - (j + 2) * m_i)
                                cand = tmp6_buf.ravel()[: rc6 * rem_sz].reshape(rc6, rem_sz)
                                np.add(src_full, bonus, out=cand)
                                for yj in yjs_x:
                                    np.maximum(tv[:, :, yj, :], cand[:, None, :], out=tv[:, :, yj, :])

                    # 2b. Pair R[0]-L[j]
                    for j, a_rem, ur_sl in ur6_slices:
                        rem_sz = P[a_rem]
                        unit = 4 * rem_sz
                        if j >= 5:
                            if unit <= rc6:
                                n_pre = rc6 // unit
                                tv = t6_buf.reshape(n_pre, 4, rem_sz, r6_chunk)
                                hp_sl = HP[j][x * P[j - 1] + i0 // unit : x * P[j - 1] + i1 // unit]
                                cand = tmp6_buf[: n_pre * rem_sz].reshape(n_pre, rem_sz, r6_chunk)
                                np.add(ur_sl[None, :, :], hp_sl[:, None, None], out=cand)
                                for lj in ljs_y0:
                                    np.maximum(tv[:, lj, :, :], cand, out=tv[:, lj, :, :])
                            else:
                                lj = (i0 // rem_sz) & 3
                                if pair[y0, lj]:
                                    pre = x * P[j - 1] + i0 // unit
                                    np.add(ur_sl[(i0 & (rem_sz - 1)) : (i0 & (rem_sz - 1)) + rc6], HP[j][pre], out=tmp6_buf)
                                    np.maximum(t6_buf, tmp6_buf, out=t6_buf)
                        else:
                            if unit <= rc6:
                                tv = t6_buf.reshape(rc6 // unit, 4, rem_sz, r6_chunk)
                                for lj in ljs_y0:
                                    np.maximum(tv[:, lj, :, :], ur_sl[None, :, :], out=tv[:, lj, :, :])
                            else:
                                lj = (i0 // rem_sz) & 3
                                if pair[y0, lj]:
                                    off = i0 & (rem_sz - 1)
                                    np.maximum(t6_buf, ur_sl[off : off + rc6], out=t6_buf)

                    # 3. Local stopped fold on L (c = 0..C6)
                    np.add(J[a6_dec][l_off + i0 : l_off + i1, None], g0_sl, out=tmp6_buf)
                    np.maximum(t6_buf, tmp6_buf, out=t6_buf)
                    for c, gc_a in enumerate(gc_list, 1):
                        sz = P[a6_dec - c]
                        if sz <= rc6:
                            tv = t6_buf.reshape(-1, sz, r6_chunk)
                            bv = tmp6_buf.reshape(-1, sz, r6_chunk)
                            np.add(gc_a[i0 // sz : i1 // sz, None, :], J[a6_dec - c][None, :, None], out=bv)
                            np.maximum(tv, bv, out=tv)
                        else:
                            np.add(gc_a[i0 // sz : i0 // sz + 1], J[a6_dec - c][i0 % sz : i0 % sz + rc6, None], out=tmp6_buf)
                            np.maximum(t6_buf, tmp6_buf, out=t6_buf)

                    # 4. Direct prefix fold on L (k in keep_B6)
                    for k, bk, uk in uk_list:
                        sz = P[a6_dec - k]
                        if sz <= rc6:
                            tv = t6_buf.reshape(-1, sz, r6_chunk)
                            bv = tmp6_buf.reshape(-1, sz, r6_chunk)
                            np.add(bk[i0 // sz : i1 // sz, None, None], uk[None, :, :], out=bv)
                            np.maximum(tv, bv, out=tv)
                        else:
                            np.add(bk[i0 // sz], uk[i0 % sz : i0 % sz + rc6], out=tmp6_buf)
                            np.maximum(t6_buf, tmp6_buf, out=t6_buf)

                    if grow:
                        H85_out[xh * N_A1 + i0 : xh * N_A1 + i1, r6_0:r6_1] = t6_buf
                    else:
                        # Average over L[A+1] -> max into T86_col (zero temp allocation!)
                        tv4 = t6_buf.reshape(-1, 4, r6_chunk)
                        s32_6L[:] = tv4[:, 0]
                        s32_6L += tv4[:, 1]
                        s32_6L += tv4[:, 2]
                        s32_6L += tv4[:, 3]
                        s32_6L >>= 2
                        av_i16 = tmp6_buf[: rc6 // 4]
                        av_i16[:] = s32_6L
                        dst_sl = T86_col[xh * NA + i0 // 4 : xh * NA + i1 // 4]
                        np.maximum(dst_sl, av_i16, out=dst_sl)

            if not grow:
                # Strip-based zero-mmap residual for H1 (-16 MiB peak RSS!)
                do_sor = (not verify) and (not return_T1) and (sor_num > 0)
                do_negm = (not verify) and (not return_T1) and (neg_mult > 0)
                do_h1_acc = (not verify) and (not return_T1) and (do_sor or do_negm or h1_relax_shift > 0 or h1_neg_shift >= 0 or h1_pos_shift >= 0)
                for d0 in range(0, NH1, d86_step):
                    d1 = d0 + d86_step
                    ds = d86_s32[: d1 - d0]
                    ds[:] = T86_col[d0:d1]
                    ds -= H1[d0:d1, r6_0:r6_1]
                    mv = int(ds.min())
                    if mv < min1:
                        min1 = mv
                    sum1 += int(ds.sum())
                    if do_h1_acc:
                        if do_negm:
                            np.minimum(ds, 0, out=ds)
                            if neg_mult > 1:
                                ds *= neg_mult
                        elif do_sor:
                            if sor_num > 1:
                                ds *= sor_num
                            if sor_shift > 0:
                                ds >>= sor_shift
                        elif h1_relax_shift > 0:
                            ds >>= h1_relax_shift
                        elif h1_pos_shift >= 0:
                            np.maximum(ds, 0, out=ds)
                            if h1_pos_shift > 0:
                                ds >>= h1_pos_shift
                        else:
                            np.minimum(ds, 0, out=ds)
                            if h1_neg_shift > 0:
                                ds >>= h1_neg_shift
                        ds += T86_col[d0:d1]
                        np.clip(ds, -21500, 17500, out=ds)
                        T86_col[d0:d1] = ds
                if return_T1:
                    T1_out[:, r6_0:r6_1] = T86_col
                elif not verify:
                    H1[:, r6_0:r6_1] = T86_col

            del G6, u76_blk, u56_blk, uk6_map
        del ur7_slices, ur6_slices, u76_r1, u75_r1

    # Keep H0 and H1 locked read-only after verify=True so caller can assert immutability!

    if grow:
        del (
            U, G8, B, HP, pool, gap_sc, gap_sc7, gap_sc6, H1_delR0_neg,
            u74_j2, u73_j3, u84_col_buf, u84_fl_buf, u83_ev, u83_fl, u82_j3, u80_j5,
            helpers7, helpers6,
        )
        return H76_out, H85_out

    min0 = 100000
    sum0 = 0
    do_sor0 = (not verify) and (not return_T1) and (sor_num > 0)
    do_negm0 = (not verify) and (not return_T1) and (neg_mult > 0)
    for r0 in range(0, T0.shape[0], 64):
        d0 = T0[r0 : r0 + 64].astype(np.int32) - H0[r0 : r0 + 64]
        min0 = min(min0, int(d0.min()))
        sum0 += int(d0.sum())
        if do_negm0:
            np.minimum(d0, 0, out=d0)
            if neg_mult > 1:
                d0 *= neg_mult
            d0 += T0[r0 : r0 + 64]
            np.clip(d0, -21500, 17500, out=d0)
            T0[r0 : r0 + 64] = d0
        elif do_sor0:
            if sor_num > 1:
                d0 *= sor_num
            if sor_shift > 0:
                d0 >>= sor_shift
            d0 += T0[r0 : r0 + 64]
            np.clip(d0, -21500, 17500, out=d0)
            T0[r0 : r0 + 64] = d0
    del d0

    del (
        U, G8, B, HP, pool, gap_sc, gap_sc7, gap_sc6, H1_delR0_neg,
        u74_j2, u73_j3, u84_col_buf, u84_fl_buf, u83_ev, u83_fl, u82_j3, u80_j5,
        helpers7, helpers6,
    )
    return T0, (T1_out if return_T1 else H1), min0, sum0, min1, sum1


def refill_1shape_zm(H, A):
    U = {}
    NA, NH, N1, N2 = P[A], P[A] // 2, P[A - 1], P[A - 2]
    col_chunk = min(N1, 256)
    helpers = make_sym_helpers(A, col_chunk)
    ev_buf = np.empty((NH, col_chunk), np.int16)
    s32_r = np.empty(NH * (col_chunk // 4), np.int32)
    u76_h = np.empty((NH, N1), np.int16)
    for r0 in range(0, NA, col_chunk):
        extract_block_even(H, A, r0, col_chunk, helpers, ev_buf)
        _drop1_zm(ev_buf, u76_h[:, r0 // 4 : (r0 + col_chunk) // 4], s32_r)
    del ev_buf, helpers, s32_r
    U["76_half"] = u76_h
    u66_h = drop_i16(u76_h, 0)
    U["66_k4"] = pack_k4_from_half(u66_h, A - 1)
    del u66_h
    u75_h = drop_i16(u76_h, 1)
    U["75_half"] = u75_h
    u74_h = drop_i16(u75_h, 1)
    U["74_half"] = u74_h
    u65_h = drop_i16(u75_h, 0)
    cc6 = min(N2, 256)
    h6 = make_sym_helpers(A - 1, cc6)
    ev6 = np.empty((N1 // 2, cc6), np.int16)
    s32_6 = np.empty((N1 // 2) * (cc6 // 4), np.int32)
    tmp6 = np.empty((N1 // 2, cc6 // 4), np.int16)
    for r0 in range(0, N1, cc6):
        extract_block_even(U["66_k4"], A - 1, r0, cc6, h6, ev6)
        _drop1_zm(ev6, tmp6, s32_6)
        c0, c1 = r0 // 4, (r0 + cc6) // 4
        np.maximum(u65_h[:, c0:c1], tmp6, out=u65_h[:, c0:c1])
    del ev6, h6, s32_6, tmp6
    U["65_half"] = u65_h
    if A >= 4:
        u73 = expand_xor_half(drop_i16(u74_h, 1), A, A - 4)
        U[A, A - 4] = u73
        U[A - 4, A] = np.ascontiguousarray(u73.T)
        u64 = expand_xor_half(np.maximum(drop_i16(u74_h, 0), drop_i16(u65_h, 1)), A - 1, A - 3)
        U[A - 1, A - 3] = u64
        U[A - 3, A - 1] = np.ascontiguousarray(u64.T)
        u55 = expand_xor_half(drop_i16(u65_h, 0), A - 2, A - 2)
        np.maximum(u55, u55.T, out=u55)
        U[A - 2, A - 2] = u55
    for m in reversed(range(2 * A - 4)):
        for a in range((m + 1) // 2, min(m, A) + 1):
            b = m - a
            v = drop_i16(U[a + 1, b], 0) if (a + 1, b) in U else None
            if (a, b + 1) in U:
                u = drop_i16(U[a, b + 1], 1)
                v = u if v is None else np.maximum(v, u)
            if v is not None:
                if a == b:
                    np.maximum(v, v.T, out=v)
                U[a, b] = v
                if a != b:
                    U[b, a] = np.ascontiguousarray(v.T)
    return U


def sweep_1shape_turbo(
    H, A, mu32, D32, N, J,
    C_req=4, r_max=5, j_R=(0, 1, 2), j_L=(1, 2), delL_max=2, keep_B=(5,),
    col_chunk=256, row_chunk=4096, grow=False, extract_H1=False, T0_buf=None,
):
    """Zero-mmap turbo 1-shape warm-start sweep with optional extract_H1=True for instant warm H1."""
    a = A + 1
    C = min(C_req, a - 2)
    d_i, m_i = int(D32), int(mu32)
    hmin, hmax = int(H.min()), int(H.max())
    U = refill_1shape_zm(H, A)
    NA, NH, N1 = P[A], P[A] // 2, P[A - 1]
    B = {}
    for k in range(5, a + 1):
        if k in keep_B:
            b32 = N[k].astype(np.int32) * d_i - k * m_i
            B[k] = b32.astype(np.int16)
    HP = {}
    for j in set(j_R) | set(j_L):
        if 5 <= j < a:
            HP[j] = (N[j].astype(np.int32) * d_i + d_i - (j + 2) * m_i).astype(np.int16)
    if grow:
        T = np.empty((2 * NA, NA), np.int16)
    else:
        T = T0_buf if T0_buf is not None else np.empty_like(H)
        T.fill(np.int16(-32768))
    H1_out = np.empty((2 * NA, N1), np.int16) if extract_H1 else None

    cc = min(N1, col_chunk)
    r6_chunk = cc // 4
    rc = min(N1, row_chunk)
    pad = 192
    sz_av = NH * cc
    sz_hb = NA * cc
    sz_u66 = N1 * r6_chunk
    sz_tb = rc * cc
    sz_s32 = (rc // 4) * cc
    sz_s32R = rc * r6_chunk if extract_H1 else 1
    pool = np.empty(sz_av + sz_hb + sz_u66 + 2 * sz_tb + 2 * sz_s32 + 2 * sz_s32R + 8 * pad + 256, np.int16)
    p = 0
    av_buf = pool[p : p + sz_av].reshape(NH, cc); p += sz_av + pad
    Hblk = pool[p : p + sz_hb].reshape(NA, cc); p += sz_hb + pad
    U66_blk = pool[p : p + sz_u66].reshape(N1, r6_chunk); p += sz_u66 + pad
    t_buf = pool[p : p + sz_tb].reshape(rc, cc); p += sz_tb + pad
    tmp_buf = pool[p : p + sz_tb].reshape(rc, cc); p += sz_tb + pad
    if p & 1: p += 1
    s32 = pool[p : p + 2 * sz_s32].view(np.int32).reshape(rc // 4, cc); p += 2 * sz_s32 + pad
    if p & 1: p += 1
    s32_R = pool[p : p + 2 * sz_s32R].view(np.int32).reshape(rc, r6_chunk) if extract_H1 else None

    helpers = make_sym_helpers(A, cc, cA=av_buf)
    helpers6 = make_sym_helpers(A - 1, r6_chunk)
    neg_mu = np.int16(-m_i)
    bonus0 = np.int16(d_i - 2 * m_i)
    bonus1 = np.int16(d_i - 3 * m_i)
    f_rc = flip(dig_of(rc))
    f_cc = flip(dig_of(cc))
    f_A2 = flip(A - 2)
    f_A3 = flip(A - 3)
    f_A4 = flip(A - 4) if A >= 4 else None
    n_delL = min(a, delL_max)
    rm = min(A - 1, r_max)
    ml_bon, min_b, max_b = prep_ml_bonus(rm, mu32, D32, N)
    r_init = min(A - 1, rm)
    ct_set = set(range(r_init + 1))
    ct_half_set = {c + min(A - c, rm) for c in range(1, C + 1)}
    need_u67_full = (A - 1) in ct_set
    need_u67_half = ((A - 1) in ct_half_set) and not need_u67_full
    need_u57_full = (A - 2) in ct_set
    need_u57_half = ((A - 2) in ct_half_set) and not need_u57_full
    need_u47_full = (A - 3) in ct_set
    need_u47_half = ((A - 3) in ct_half_set) and not need_u47_full
    gap_sc = GapScratch([(A, C, rm, cc)])
    jR_rest = [j for j in j_R if 2 <= j < A]
    has_j0 = 0 in j_R
    has_j1 = 1 in j_R
    u74_j2 = (extract_half_cols(U["74_half"], A, A - 3, 0, cc) + np.int16(d_i - 4 * m_i)) if (2 in jR_rest and A >= 4 and P[A - 3] == cc) else None
    u73_j3 = (U[A, A - 4] + np.int16(d_i - 5 * m_i)) if (3 in jR_rest and A >= 4 and P[A - 4] < cc) else None
    jR_loop = [j for j in jR_rest if not ((j == 2 and u74_j2 is not None) or (j == 3 and u73_j3 is not None))]

    for r1_off in range(0, N1, cc):
        r1_end = r1_off + cc
        if has_j0 and P[A - 1] >= cc:
            u76_r1 = extract_half_cols(U["76_half"], A, A - 1, r1_off, cc)
            u76_r1 += bonus0
        else:
            u76_r1 = None
        yj1_hoist = (r1_off >> (2 * (A - 2))) & 3 if (has_j1 and P[A - 2] >= cc) else -1
        if yj1_hoist in (1, 3):
            u75_r1 = extract_half_cols(U["75_half"], A, A - 2, r1_off & (P[A - 2] - 1), cc)
            u75_r1 += bonus1
        else:
            u75_r1 = None
        ur_slices = []
        for j in j_L:
            if j >= a:
                continue
            a_rem = A - j
            if a_rem == A - 1:
                sl = np.empty((N1, cc), np.int16)
                for q in range(4):
                    extract_block_zm(U["66_k4"], A - 1, r1_off + q * r6_chunk, r6_chunk, helpers6, U66_blk)
                    sl[:, q * r6_chunk : (q + 1) * r6_chunk] = U66_blk
            elif a_rem == A - 2:
                sl = extract_half_T_cols(U["65_half"], A - 1, A - 2, r1_off, cc).copy()
            else:
                sl = U[a_rem, A - 1][:, r1_off:r1_end].copy()
            if j < 5:
                sl += np.int16(d_i - (j + 2) * m_i)
            ur_slices.append((j, a_rem, sl))

        for y0 in range(4):
            r0 = y0 * N1 + r1_off
            r1 = r0 + cc
            extract_block_zm(H, A, r0, cc, helpers, Hblk)
            u67_blk = extract_half_T_cols(U["76_half"], A, A - 1, r0, cc) if need_u67_full else None
            u67_h = extract_half_T_even_cols(U["76_half"], A, A - 1, r0, cc, f_cc, f_A2) if need_u67_half else None
            u57_blk = extract_half_T_cols(U["75_half"], A, A - 2, r0, cc) if need_u57_full else None
            u57_h = extract_half_T_even_cols(U["75_half"], A, A - 2, r0, cc, f_cc, f_A3) if need_u57_half else None
            u47_blk = extract_half_T_cols(U["74_half"], A, A - 3, r0, cc) if need_u47_full else None
            u47_h = extract_half_T_even_cols(U["74_half"], A, A - 3, r0, cc, f_cc, f_A4) if (need_u47_half and A >= 4) else None

            def u_src_1(ct):
                if ct == A - 1: return u67_blk
                if ct == A - 2: return u57_blk
                if ct == A - 3: return u47_blk
                return U[ct, A][:, r0:r1]

            def u_half_1(ct):
                if ct == A: return Hblk.reshape(4, -1, cc)[::2]
                if ct == A - 1: return u67_h if u67_h is not None else u67_blk.reshape(4, -1, cc)[::2]
                if ct == A - 2: return u57_h if u57_h is not None else u57_blk.reshape(4, -1, cc)[::2]
                if ct == A - 3: return u47_h if u47_h is not None else u47_blk.reshape(4, -1, cc)[::2]
                return U[ct, A][:, r0:r1].reshape(4, -1, cc)[::2]

            G_ch = build_gaps_outer_zm(u_src_1, A, C, rm, cc, mu32, D32, hmin, hmax, gap_sc, u_half_1, ml_bon, min_b, max_b)
            del u67_blk, u67_h, u57_blk, u57_h, u47_blk, u47_h
            Hblk += neg_mu
            uk_contig = {k: np.ascontiguousarray(U[a - k, A][:, r0:r1]) for k in range(5, a + 1) if k in keep_B}

            for x in (0, 2):
                xh = x // 2
                l_off = x * NA
                h_x = Hblk[x * N1 : (x + 1) * N1]
                g0_sl = G_ch[0]
                gc_list = [G_ch[c][xh * P[c - 1] : (xh + 1) * P[c - 1]] for c in range(1, C + 1)]
                uk_list = [(k, B[k][x * P[k - 1] : (x + 1) * P[k - 1]], uk_contig[k]) for k in range(5, a + 1) if k in keep_B]
                pair_j0 = (u76_r1 is not None) and bool(pair[x, y0])
                pair_j1 = (u75_r1 is not None) and bool(pair[x, yj1_hoist])
                pair_j2 = (u74_j2 is not None) and bool(pair[x, (r0 >> (2 * (A - 3))) & 3])
                yjs_x = tuple(int(z) for z in np.nonzero(pair[x])[0])
                ljs_y0 = tuple(int(z) for z in np.nonzero(pair[y0])[0])

                for i0 in range(0, NA, rc):
                    i1 = i0 + rc
                    np.copyto(t_buf, Hblk[i0:i1])
                    for pos in range(1, n_delL):
                        unit = P[a - pos]
                        suf = P[A - pos]
                        if unit <= rc:
                            tv = t_buf.reshape(rc // unit, 4, suf, cc)
                            np.maximum(tv, h_x.reshape(P[pos - 1], suf, cc)[i0 // unit : i1 // unit, None, :, :], out=tv)
                        else:
                            pre_idx = i0 // unit
                            off = i0 % suf
                            np.maximum(t_buf, h_x[pre_idx * suf + off : pre_idx * suf + off + rc], out=t_buf)
                    if pair_j0:
                        np.maximum(t_buf, u76_r1[i0:i1], out=t_buf)
                    if pair_j1:
                        np.maximum(t_buf, u75_r1[i0:i1], out=t_buf)
                    if pair_j2:
                        np.maximum(t_buf, u74_j2[i0:i1], out=t_buf)
                    if u73_j3 is not None:
                        rem3 = P[A - 4]
                        tv3 = t_buf.reshape(rc, cc // (4 * rem3), 4, rem3)
                        u3_sl = u73_j3[i0:i1, None, :]
                        for yj in yjs_x:
                            np.maximum(tv3[:, :, yj, :], u3_sl, out=tv3[:, :, yj, :])
                    for j in jR_loop:
                        b_rem = A - 1 - j
                        rem_sz = P[b_rem]
                        if rem_sz >= cc:
                            yj = (r0 >> (2 * b_rem)) & 3
                            if pair[x, yj]:
                                src = slice_half_rows_cols(U["74_half"], A, A - 3, i0, rc, r0 & (rem_sz - 1), cc, f_rc, f_cc) if j == 2 else U[A, b_rem][i0:i1, (r0 & (rem_sz - 1)) : (r0 & (rem_sz - 1)) + cc]
                                np.add(src, np.int16(d_i - (j + 2) * m_i), out=tmp_buf)
                                np.maximum(t_buf, tmp_buf, out=t_buf)
                        else:
                            n_sk = cc // (4 * rem_sz)
                            tv = t_buf.reshape(rc, n_sk, 4, rem_sz)
                            if j >= 5:
                                sk0 = r0 // (4 * rem_sz)
                                hp_sl = HP[j][sk0 : sk0 + n_sk]
                                cand = tmp_buf.ravel()[: rc * n_sk * rem_sz].reshape(rc, n_sk, rem_sz)
                                np.add(U[A, b_rem][i0:i1, None, :], hp_sl[None, :, None], out=cand)
                                for yj in yjs_x:
                                    np.maximum(tv[:, :, yj, :], cand, out=tv[:, :, yj, :])
                            else:
                                cand = tmp_buf.ravel()[: rc * rem_sz].reshape(rc, rem_sz)
                                np.add(slice_half_rows_cols(U["74_half"], A, A - 3, i0, rc, 0, rem_sz, f_rc, flip(A - 3)) if j == 2 else U[A, b_rem][i0:i1], np.int16(d_i - (j + 2) * m_i), out=cand)
                                for yj in yjs_x:
                                    np.maximum(tv[:, :, yj, :], cand[:, None, :], out=tv[:, :, yj, :])
                    for j, a_rem, ur_sl in ur_slices:
                        rem_sz = P[a_rem]
                        unit = 4 * rem_sz
                        if j >= 5:
                            if unit <= rc:
                                n_pre = rc // unit
                                tv = t_buf.reshape(n_pre, 4, rem_sz, cc)
                                hp_sl = HP[j][x * P[j - 1] + i0 // unit : x * P[j - 1] + i1 // unit]
                                cand = tmp_buf[: n_pre * rem_sz].reshape(n_pre, rem_sz, cc)
                                np.add(ur_sl[None, :, :], hp_sl[:, None, None], out=cand)
                                for lj in ljs_y0:
                                    np.maximum(tv[:, lj, :, :], cand, out=tv[:, lj, :, :])
                            else:
                                lj = (i0 // rem_sz) & 3
                                if pair[y0, lj]:
                                    pre = x * P[j - 1] + i0 // unit
                                    np.add(ur_sl[(i0 & (rem_sz - 1)) : (i0 & (rem_sz - 1)) + rc], HP[j][pre], out=tmp_buf)
                                    np.maximum(t_buf, tmp_buf, out=t_buf)
                        else:
                            if unit <= rc:
                                tv = t_buf.reshape(rc // unit, 4, rem_sz, cc)
                                for lj in ljs_y0:
                                    np.maximum(tv[:, lj, :, :], ur_sl[None, :, :], out=tv[:, lj, :, :])
                            else:
                                lj = (i0 // rem_sz) & 3
                                if pair[y0, lj]:
                                    np.maximum(t_buf, ur_sl[(i0 & (rem_sz - 1)) : (i0 & (rem_sz - 1)) + rc], out=t_buf)
                    np.add(J[a][l_off + i0 : l_off + i1, None], g0_sl, out=tmp_buf)
                    np.maximum(t_buf, tmp_buf, out=t_buf)
                    for c, gc_a in enumerate(gc_list, 1):
                        sz = P[a - c]
                        if sz <= rc:
                            tv = t_buf.reshape(-1, sz, cc)
                            bv = tmp_buf.reshape(-1, sz, cc)
                            np.add(gc_a[i0 // sz : i1 // sz, None, :], J[a - c][None, :, None], out=bv)
                            np.maximum(tv, bv, out=tv)
                        else:
                            np.add(gc_a[i0 // sz : i0 // sz + 1], J[a - c][i0 % sz : i0 % sz + rc, None], out=tmp_buf)
                            np.maximum(t_buf, tmp_buf, out=t_buf)
                    for k, bk, uk in uk_list:
                        sz = P[a - k]
                        if sz <= rc:
                            tv = t_buf.reshape(-1, sz, cc)
                            bv = tmp_buf.reshape(-1, sz, cc)
                            np.add(bk[i0 // sz : i1 // sz, None, None], uk[None, :, :], out=bv)
                            np.maximum(tv, bv, out=tv)
                        else:
                            np.add(bk[i0 // sz], uk[i0 % sz : i0 % sz + rc], out=tmp_buf)
                            np.maximum(t_buf, tmp_buf, out=t_buf)
                    if grow:
                        T[xh * NA + i0 : xh * NA + i1, r0:r1] = t_buf
                    else:
                        tv4 = t_buf.reshape(-1, 4, cc)
                        s32[:] = tv4[:, 0]
                        s32 += tv4[:, 1]
                        s32 += tv4[:, 2]
                        s32 += tv4[:, 3]
                        s32 >>= 2
                        av_buf[xh * N1 + i0 // 4 : xh * N1 + i1 // 4] = s32
                        if extract_H1:
                            tv4R = t_buf.reshape(rc, r6_chunk, 4)
                            s32_R[:] = tv4R[:, :, 0]
                            s32_R += tv4R[:, :, 1]
                            s32_R += tv4R[:, :, 2]
                            s32_R += tv4R[:, :, 3]
                            s32_R >>= 2
                            H1_out[xh * NA + i0 : xh * NA + i1, r0 // 4 : r1 // 4] = s32_R
            if not grow:
                offer_block_zm(T, A, r0, cc, av_buf, helpers, Hblk[:NH])
            del G_ch
        del ur_slices, u76_r1, u75_r1
    return (T, H1_out) if extract_H1 else T


# ==================== INDEPENDENT SCALAR TWO-SHAPE AUDIT & LEGALITY CONTROLS ====================


def scalar_audit_2shape(N, mu32, D32):
    """Exact bit-for-bit scalar recurrence audit of sweep_2shape_zm on ALL 8,192 states at A=3, 6+6 at A=5, 2+2 at A=6."""
    from functools import lru_cache
    from itertools import product
    from random import Random

    letters = "ACGU"
    d, m = int(D32), int(mu32)

    def code(s):
        v = 0
        for ch in s:
            v = 4 * v + letters.index(ch)
        return v

    def flipword(s):
        return s.translate(str.maketrans("ACGU", "CAUG"))

    def link(x, y):
        return x + y in ("AU", "UA", "CG", "GC", "UG", "GU")

    def avg1(f):
        return sum(f(z) for z in letters) // 4

    # Deterministic XOR-symmetric synthetic J[1..8] for low-RAM pre-Phase-1 audit
    J_aud = {}
    for k in range(1, 9):
        raw = (((np.arange(P[k], dtype=np.int32) * (2903 + 17 * k) + 91) % 3001) - 3500).astype(np.int16)
        J_aud[k] = np.maximum(raw, raw[flip(k)])

    for A, full_enum, n_rand in [(3, True, 0), (5, False, 6), (6, False, 2)]:
        NH, N1, FM = P[A] // 2, P[A - 1], (P[A] - 1) // 3
        NH1 = P[A + 1] // 2
        H0 = (
            (((np.arange((NH + 1) * NH) * 7043) % 7001) - 4000)
            .astype(np.int16)
            .reshape(NH + 1, NH)
        )
        H1 = (
            (((np.arange(NH1 * N1) * 5119 + 137) % 7001) - 4000)
            .astype(np.int16)
            .reshape(NH1, N1)
        )

        def lookup0(M, l, r):
            if l[0] in "CU":
                l, r = flipword(l), flipword(r)
            cl = code(l)
            i = ((cl >> 1) & N1) | (cl & (N1 - 1))
            cr = code(r)
            if r[0] in "AG":
                j = ((cr >> 1) & N1) | (cr & (N1 - 1))
                return int(M[min(i, j), max(i, j)])
            crf = cr ^ FM
            j = ((crf >> 1) & N1) | (crf & (N1 - 1))
            return int(M[max(i, j) + 1, min(i, j)])

        def lookup1(M, l, r):
            if l[0] in "CU":
                l, r = flipword(l), flipword(r)
            cl = code(l)
            i = (0 if l[0] == "A" else P[A]) + (cl & (P[A] - 1))
            return int(M[i, code(r)])

        T0, T1, min0, sum0, min1, sum1 = sweep_2shape_zm(
            H0.copy(), H1.copy(), A, mu32, D32, N, J_aud,
            verify=True, return_T1=True, **CERT_CFG,
        )
        H0_ro = H0.copy()
        H1_ro = H1.copy()
        T0_v, _, min0_v, sum0_v, min1_v, sum1_v = sweep_2shape_zm(
            H0_ro, H1_ro, A, mu32, D32, N, J_aud,
            verify=True, return_T1=False, **CERT_CFG,
        )
        assert not H0_ro.flags.writeable and not H1_ro.flags.writeable
        assert np.array_equal(T0, T0_v) and (min0, sum0, min1, sum1) == (min0_v, sum0_v, min1_v, sum1_v)

        @lru_cache(None)
        def U(l, r):
            a, b = len(l), len(r)
            if a == A and b == A:
                return lookup0(H0, l, r)
            if a == A + 1 and b == A - 1:
                return lookup1(H1, l, r)
            if a == A - 1 and b == A + 1:
                return lookup1(H1, r, l)
            ans = []
            if a + b < 2 * A and a < A + 1:
                ans.append(avg1(lambda z: U(l + z, r)))
            if a + b < 2 * A and b < A + 1:
                ans.append(avg1(lambda z: U(l, r + z)))
            return max(ans)

        def make_Q(max_forget, r_max):
            @lru_cache(None)
            def Q(x, y, r):
                if not x:
                    return U(y, r)
                rc = min(max_forget - len(x), r_max)
                if len(y) < rc:
                    return avg1(lambda z: Q(x, y + z, r))
                best = max(U(x + y, r), Q(x[:-1], y, r) - m)
                for j, ch in enumerate(y, 1):
                    if link(x[-1], ch):
                        in_b = int(N[j - 1][code(y[: j - 1])]) * d if j >= 6 else 0
                        best = max(best, d + in_b - (j + 1) * m + Q(x[:-1], y[j:], r))
                if len(y) >= 1:
                    @lru_cache(None)
                    def Jsk(ys):
                        if len(ys) == 1:
                            return int(J_aud[1][code(ys)])
                        v = max(int(J_aud[len(ys)][code(ys)]), Jsk(ys[1:]) - m)
                        for w in range(5, len(ys)):
                            v = max(v, int(N[w][code(ys[:w])]) * d - w * m + Jsk(ys[w:]))
                        return v
                    aft = max(U(x, r), Q(x[:-1], "", r) - m)
                    val = aft + Jsk(y)
                    if val > 32767:
                        raise AssertionError(val)
                    if val >= -32768 and val > best:
                        best = val
                    for s in (1, 2):
                        if len(y) >= s:
                            v1 = max(-32768, Q(x[:-1], y[s:], r) - (s + 1) * m)
                            best = max(best, v1)
                            if len(x) + len(y) - s <= max_forget:
                                v2 = max(-32768, U(x + y[s:], r) - s * m)
                                best = max(best, v2)
                    for w in range(5, min(len(y), 7) + 1):
                        bw = int(N[w][code(y[:w])]) * d - w * m
                        aftw = max(U(x + y[w:], r), Q(x[:-1], y[w:], r) - m)
                        valw = aftw + bw
                        if valw > 32767:
                            raise AssertionError(valw)
                        if valw >= -32768 and valw > best:
                            best = valw
                return best

            return Q, Q.cache_clear

        Q7, clr7 = make_Q(A, min(A - 1, CERT_CFG["r_max7_req"]))
        Q6, clr6 = make_Q(A + 1, min(A, CERT_CFG["r_max6_req"]))
        Q8, clr8 = make_Q(A - 1, A - 1)
        C7 = min(CERT_CFG["C7_req"], A - 2)
        C6 = min(CERT_CFG["C6_req"], A - 1)
        C8 = min(CERT_CFG["C8_req"], A - 3, A - 1)
        n_delL7 = min(A + 1, CERT_CFG["delL_max"])
        n_delL6 = min(A + 2, CERT_CFG["delL_max"])
        n_delR = min(A, CERT_CFG["delR_max"])
        jR7 = tuple(j for j in CERT_CFG["j_R7"] if 0 <= j < A)
        jL7 = tuple(j for j in CERT_CFG["j_L7"] if 1 <= j < A)
        jR6 = tuple(j for j in CERT_CFG["j_R6"] if 0 <= j < A - 1)
        jL6 = tuple(j for j in CERT_CFG["j_L6"] if 1 <= j < A + 1)
        kB7 = tuple(k for k in CERT_CFG["keep_B7"] if 5 <= k <= A)
        kBR7 = tuple(k for k in CERT_CFG["keep_BR7"] if 5 <= k <= A)
        kB6 = tuple(k for k in CERT_CFG["keep_B6"] if 5 <= k <= A + 1)

        @lru_cache(None)
        def V87(l, r):
            best = max(lookup0(H0, l[:pos] + l[pos + 1 :], r) - m for pos in range(n_delL7))
            best = max(best, max(lookup1(H1, l, r[:pos] + r[pos + 1 :]) - m for pos in range(n_delR)))
            for j in jR7:
                if link(l[0], r[j]):
                    hp = int(N[j][code(r[:j])]) * d if j >= 5 else 0
                    best = max(best, d + hp - (j + 2) * m + U(l[1:], r[j + 1 :]))
            for j in jL7:
                if link(r[0], l[j]):
                    hp = int(N[j][code(l[:j])]) * d if j >= 5 else 0
                    best = max(best, d + hp - (j + 2) * m + U(l[j + 1 :], r[1:]))
            for c in range(C7 + 1):
                best = max(best, int(J_aud[A + 1 - c][code(l[c:])]) + Q7(l[:c], "", r))
            for c in range(C8 + 1):
                best = max(best, int(J_aud[A - c][code(r[c:])]) + Q8(r[:c], "", l))
            for k in kB7:
                best = max(best, int(N[k][code(l[:k])]) * d - k * m + U(l[k:], r))
            for k in kBR7:
                best = max(best, int(N[k][code(r[:k])]) * d - k * m + U(l, r[k:]))
            return best

        @lru_cache(None)
        def V96(l, r):
            best = max(lookup1(H1, l[:pos] + l[pos + 1 :], r) - m for pos in range(n_delL6))
            for j in jR6:
                if link(l[0], r[j]):
                    hp = int(N[j][code(r[:j])]) * d if j >= 5 else 0
                    best = max(best, d + hp - (j + 2) * m + U(l[1:], r[j + 1 :]))
            for j in jL6:
                if link(r[0], l[j]):
                    hp = int(N[j][code(l[:j])]) * d if j >= 5 else 0
                    best = max(best, d + hp - (j + 2) * m + U(l[j + 1 :], r[1:]))
            for c in range(C6 + 1):
                best = max(best, int(J_aud[A + 2 - c][code(l[c:])]) + Q6(l[:c], "", r))
            for k in kB6:
                best = max(best, int(N[k][code(l[:k])]) * d - k * m + U(l[k:], r))
            return best

        if full_enum:
            for s in product(letters, repeat=2 * A):
                l0, r0 = "".join(s[:A]), "".join(s[A:])
                c0 = max(avg1(lambda z: V87(l0 + z, r0)), avg1(lambda z: V87(r0 + z, l0)))
                assert lookup0(T0, l0, r0) == c0
                l1, r1 = "".join(s[: A + 1]), "".join(s[A + 1 :])
                c1 = max(avg1(lambda z: V96(l1 + z, r1)), avg1(lambda z: V87(l1, r1 + z)))
                assert lookup1(T1, l1, r1) == c1
        else:
            rng = Random(89300 + A)
            for idx_r in range(n_rand):
                l0 = "".join(letters[rng.getrandbits(2)] for _ in range(A))
                r0 = "".join(letters[rng.getrandbits(2)] for _ in range(A))
                c0 = max(avg1(lambda z: V87(l0 + z, r0)), avg1(lambda z: V87(r0 + z, l0)))
                assert lookup0(T0, l0, r0) == c0
                l1 = "".join(letters[rng.getrandbits(2)] for _ in range(A + 1))
                r1 = "".join(letters[rng.getrandbits(2)] for _ in range(A - 1))
                c1 = max(avg1(lambda z: V96(l1 + z, r1)), avg1(lambda z: V87(l1, r1 + z)))
                assert lookup1(T1, l1, r1) == c1
                if idx_r % 2 == 1:
                    U.cache_clear()
                    V87.cache_clear()
                    V96.cache_clear()
                    clr7()
                    clr6()
                    clr8()
        U.cache_clear()
        V87.cache_clear()
        V96.cache_clear()
        clr7()
        clr6()
        clr8()
        log("scalar_audit_2shape A=", A, "ok")



U_NUM = 43339
U_DEN = 100000


def certify_upper_bivariate(u_num, u_den):
    """Exact zero-float, zero-'/' bivariate generating-function first-moment upper bound on beta."""
    x = Fraction(982, 10000)
    y = Fraction(21166, 100)
    g = Fraction(1143019, 1000000)
    assert x > 0 and y > 1 and g > 1 + x + x * x
    q = Fraction(3, 8) * y
    # Quadratic fixed-point dominance proves G_<=N(x, y) <= g for all N >= 0 by induction:
    # G_0 = 1, G_1 = 1+x, G_2 = 1+x+x^2 < g; for N>=3, G_N <= 1 + x*G_{N-1} + q*x^2*(G_{N-1}-1-x-x^2)*G_{N-1} <= g.
    assert 1 + x * g + q * x * x * (g - 1 - x - x * x) * g <= g

    # Recurrence c_0=c_1=c_2=1, c_n = c_{n-1} + q * sum_{m=3}^{n-2} c_m * c_{n-2-m}
    c = [Fraction(1), Fraction(1), Fraction(1)]
    for n in range(3, 16):
        s = Fraction(0)
        for m in range(3, n - 1):
            s += c[m] * c[n - 2 - m]
        c.append(c[n - 1] + q * s)

    # Brute-force self-check for n = 0..7 against all non-crossing matchings with j - i >= 4
    def enum_matchings(lo, hi):
        if hi - lo <= 0:
            return [()]
        res = enum_matchings(lo + 1, hi)
        for j in range(lo + 4, hi):
            inside = enum_matchings(lo + 1, j)
            outside = enum_matchings(j + 1, hi)
            for a in inside:
                for b in outside:
                    res.append(((lo, j),) + a + b)
        return res

    for n in range(8):
        total = Fraction(0)
        for mset in enum_matchings(0, n):
            seen = set()
            for i, j in mset:
                assert 0 <= i < j < n and j - i >= 4
                assert i not in seen and j not in seen
                seen.add(i)
                seen.add(j)
            total += q ** len(mset)
        assert total == c[n]

    partial = Fraction(0)
    xk = Fraction(1)
    for k in range(16):
        partial += c[k] * xk
        xk *= x
    assert partial <= g
    # E[y^{N(X_n)}] <= c_n <= g * x^{-n}; Jensen gives beta <= log(1/x)/log(y) < u_num/u_den iff x^u_den * y^u_num > 1
    assert u_num > 0 and u_den > 0
    assert (x.numerator ** u_den) * (y.numerator ** u_num) > (x.denominator ** u_den) * (y.denominator ** u_num)
    u_frac = Fraction(u_num, u_den)
    log("bivariate upper certified:", str(u_frac), "partial_15 <= g ok")
    return str(u_frac)


def controls(N, N14_h):
    """Independent legality, Nussinov N[0..14], ML1+ML3+skip, B_R[5], delL/delR, G8, and 150 random 600-letter path controls."""
    from functools import lru_cache
    from random import Random

    alphabet = "ACGU"
    legal = {"AU", "UA", "CG", "GC", "UG", "GU"}
    for x in range(4):
        for y in range(4):
            assert (alphabet[x] + alphabet[y] in legal) == pair[x, y] == pair[y, x] == pair[x ^ 1, y ^ 1]

    def check(s, arcs, reward):
        assert len(arcs) == reward
        assert len({p for e in arcs for p in e}) == 2 * reward
        for i, j in arcs:
            assert 0 <= i < j < len(s) and j - i >= 4 and s[i] + s[j] in legal
            assert all(not (i < u < j < v or u < i < v < j) for u, v in arcs)

    def fold(s):
        @lru_cache(None)
        def f(i, j):
            if j - i < 5:
                return ()
            best = f(i, j - 1)
            for u in range(i, j - 4):
                if s[u] + s[j - 1] in legal:
                    val = f(i, u) + ((u, j - 1),) + f(u + 1, j - 1)
                    if len(val) > len(best):
                        best = val
            return best

        code = sum(alphabet.index(x) * P[len(s) - 1 - i] for i, x in enumerate(s))
        a = f(0, len(s))
        if len(s) == 14:
            lead = code >> 26
            if lead % 2 == 1:
                code ^= (P[14] - 1) // 3
                lead = code >> 26
            check(s, a, int(N14_h[lead // 2, code & (P[13] - 1)]))
        else:
            check(s, a, int(N[len(s)][code]))
        return a

    rng = Random(4471250)
    for k in range(15):
        for _ in range(50):
            fold("".join(alphabet[rng.getrandbits(2)] for _ in range(k)))

    for c in range(1, 12):
        for t in range(1, min(14 - c, R_GAP) + 1):
            for j in range(1, min(t, 8) + 1):
                for p in sorted(legal):
                    mid = "CAAAG" + "A" * (j - 6) if j >= 6 else "A" * (j - 1)
                    s = "A" * (c - 1) + p[0] + "CAAAG" + mid + p[1] + "A" * (t - j)
                    arcs = [(c, c + 4), (c - 1, c + 4 + j)]
                    if j >= 6:
                        arcs.append((c + 5, c + 9))
                    check(s, arcs, len(arcs))
                    assert c + 4 + j - (c - 1) >= 6
                    assert len(s[c + 5 + j :]) == t - j

    for reverse in (False, True):
        s_raw = "CAAAG" + "AGCU" + "CAAAG" + "GAUCG" + "ACGU" * 35 + "UGCA" + "CAAAG" + "A"
        s = s_raw[::-1] if reverse else s_raw
        live = list(range(len(s)))
        if reverse:
            live.reverse()
        arcs = []
        reward = 0

        def link(i, j):
            nonlocal reward
            arcs.append(tuple(sorted((i, j))))
            reward += 1

        def remove(start_idx, k):
            nonlocal reward
            block = live[start_idx : start_idx + k]
            text = "".join(s[i] for i in block)
            code = sum(alphabet.index(x) * P[k - 1 - idx] for idx, x in enumerate(text))
            if k == 14:
                lead = code >> 26
                if lead % 2 == 1:
                    code ^= (P[14] - 1) // 3
                    lead = code >> 26
                reward += int(N14_h[lead // 2, code & (P[13] - 1)])
            else:
                reward += int(N[k][code])
            for u, v in fold(text):
                arcs.append(tuple(sorted((block[u], block[v]))))
            del live[start_idx : start_idx + k]

        def pop_ml(c, j):
            if j >= 6:
                remove(c, j - 1)
                link(live[c - 1], live[c])
                del live[c - 1 : c + 1]
            else:
                link(live[c - 1], live[c + j - 1])
                del live[c - 1 : c + j]

        live.pop(2)
        live.pop(-1)
        remove(0, 5)
        remove(len(live) - 5, 5)
        remove(2, 5)
        remove(2, 5)
        for j_p in range(1, 8):
            if s[live[1]] + s[live[1 + j_p]] in legal:
                pop_ml(2, j_p)
                break
        check(s, arcs, reward)

    for _ in range(150):
        s = "".join(alphabet[rng.getrandbits(2)] for _ in range(600))
        live = list(range(len(s)))
        arcs = []
        reward = 0
        while len(live) > 70:
            if rng.getrandbits(1):
                live.reverse()
            act = rng.randrange(6)
            if act == 0:
                if rng.getrandbits(1):
                    j_p = rng.randrange(4)
                    if s[live[0]] + s[live[-1 - j_p]] in legal:
                        if j_p:
                            del live[len(live) - j_p :]
                        link(live[0], live[-1])
                        live.pop(-1)
                        live.pop(0)
                    else:
                        live.pop(rng.randrange(3))
                else:
                    j_p = rng.randrange(1, 3)
                    if s[live[-1]] + s[live[j_p]] in legal:
                        del live[:j_p]
                        link(live[0], live[-1])
                        live.pop(-1)
                        live.pop(0)
                    else:
                        live.pop(rng.randrange(3))
            elif act == 1:
                live.pop(rng.randrange(3))
            elif act == 2:
                live.pop(-1)
            elif act == 3:
                remove(0, rng.choice((5, 7)))
            elif act == 4:
                remove(len(live) - 5, 5)
            else:
                c = rng.randrange(12)
                remove(c, rng.randrange(5, 15))
                if c and rng.randrange(3) == 0:
                    remove(c, rng.randrange(5, 14))
                skips = 0
                while c and rng.randrange(5):
                    if skips < 2 and rng.randrange(4) == 0:
                        live.pop(c)
                        skips += 1
                        continue
                    j_p = rng.randrange(1, min(R_GAP, 14 - c) + 1)
                    if s[live[c - 1]] + s[live[c + j_p - 1]] in legal:
                        pop_ml(c, j_p)
                    else:
                        live.pop(c - 1)
                    c -= 1
                    skips = 0
        check(s, arcs, reward)

    for p in sorted(legal):
        assert not fold(p[0] + "AA" + p[1])
        assert fold(p[0] + "AAA" + p[1])
    log("controls passed (N[0..14], B_R[5], delL/delR, ML1+ML3+skip, 150 random 600-letter paths)")


def main():
    assert int(np.int32(-5) >> np.int32(2)) == -2
    d_i, m_i = int(D), int(mu)

    N = scores(13)
    assert int(N[11].sum()) == 10143452
    assert int(N[12].sum()) == 46654976
    assert int(N[13].sum()) == 209770788
    assert int(N[13].max()) == 5
    N14_h = scores_half_14(N)
    assert 5 * d_i <= 32767 and K * m_i <= 32767
    log("N[0..14] ready, rss KiB=", resource.getrusage(0).ru_maxrss)

    controls(N, N14_h)
    u_str = certify_upper_bivariate(U_NUM, U_DEN)
    audit_closed_gap_engine(N, mu, D)
    scalar_audit_2shape(N, mu, D)
    gc.collect()

    # ---- PHASE 1: K=14 XOR-HALF MULTILOOP LOCAL STOPPED-FOLD ENGINE (K_gap=13/14, K_ext=15/16/17, nb=64 Strided-GS) ----
    J, J14_h = init_J14(N, N14_h, mu, D)
    Fp = None
    for idx, (ke, kgap, nb) in enumerate(LOCAL_SCHED, 1):
        cmax = 11 if kgap >= 14 else 10
        sc = CGScratch14(kgap)
        Fr, Fs = closed_gap_half_k14(
            N, J, J14_h if kgap >= 14 else None, Fp, kgap, R_GAP, cmax, mu, D, sc,
            t_ret=3, save_t_max=2, save_t_deep=3, deep_c_max=9, in_pass_skip=True, j_dominates_n=True,
        )
        del sc
        del Fp
        Fp = Fs if idx < len(LOCAL_SCHED) else None
        w15_use = W15_TOP_PAIRS if ke == 15 else W15_SUB_PAIRS
        w14_use = W14_TOP_PAIRS if ke == 15 else W14_SUB_PAIRS
        ab = 5 if idx in (1, 2, 3) else None
        J, J14_h = extend_j14_vec8_gs(
            N, N14_h, J, J14_h, Fr, ke, mu, D,
            w17_pairs=W17_PAIRS, w16_pairs=W16_PAIRS, w15_pairs=w15_use, w14_pairs=w14_use,
            n_batches=nb, n_rblk16=2, n_rblk17=8, audit_batch=ab, c_max17=C_MAX_17,
            live_all_j=True, strided_qlow=True,
        )
        del Fr
        log(
            "local p", idx, "K_ext=", ke, "K_gap=", kgap, "nb=", nb,
            "J4_sum=", int(J[4].sum()),
            "max6=", int(J[6].max()),
            "rss_KiB=", resource.getrusage(0).ru_maxrss,
        )

    # Free ALL large K>=10 tables (N14_h, J14_h, Fp, N[9:], J[10..13]) before outer two-shape phase!
    del Fp, N14_h, J14_h
    del N[9:]
    for k in range(10, 14):
        del J[k]
    gc.collect()
    log("local done, freed K>=10 & K=14 half tables, rss_KiB=", resource.getrusage(0).ru_maxrss)

    # ---- PHASE 2: ZERO-MMAP TWO-SHAPE {(7, 7), (8, 6)} OUTER BELLMAN ENGINE ----
    H0 = np.zeros((P[5] // 2 + 1, P[5] // 2), np.int16)
    for _ in range(6):
        H0 = sweep_1shape_turbo(
            H0, 5, mu, D, N, J,
            C_req=3, r_max=5, j_R=(0, 1, 2, 3), j_L=(1, 2, 3), delL_max=6, keep_B=(5,),
        )
    H0 = lift_symH(H0, 5)
    for _ in range(7):
        H0 = sweep_1shape_turbo(
            H0, 6, mu, D, N, J,
            C_req=4, r_max=6, j_R=(0, 1, 2, 3, 5), j_L=(1, 2, 3, 5), delL_max=6, keep_B=(5, 6),
        )
    H13 = sweep_1shape_turbo(
        H0, 6, mu, D, N, J,
        C_req=4, r_max=6, j_R=(0, 1, 2, 3, 5), j_L=(1, 2, 3, 5), delL_max=6, keep_B=(5, 6), grow=True,
    )
    H0 = lift_add_symH(H0, H13)
    del H13
    log("outer A=6 lifted, rss_KiB=", resource.getrusage(0).ru_maxrss)
    T0_buf = np.empty_like(H0)
    for _ in range(4):
        T1s = sweep_1shape_turbo(
            H0, 7, mu, D, N, J,
            C_req=3, r_max=4, j_R=(0, 1, 2), j_L=(1, 2), delL_max=2, keep_B=(5,),
            row_chunk=4096, T0_buf=T0_buf,
        )
        H0, T0_buf = T1s, H0
        del T1s
    for _ in range(8):
        T1s = sweep_1shape_turbo(
            H0, 7, mu, D, N, J,
            C_req=4, r_max=5, j_R=(0, 1, 2), j_L=(1, 2), delL_max=2, keep_B=(5,),
            row_chunk=4096, T0_buf=T0_buf,
        )
        H0, T0_buf = T1s, H0
        del T1s
    T1s, H1 = sweep_1shape_turbo(
        H0, 7, mu, D, N, J,
        C_req=5, r_max=6, j_R=(0, 1, 2, 3), j_L=(1, 2), delL_max=3, keep_B=(5, 7),
        row_chunk=4096, extract_H1=True, T0_buf=T0_buf,
    )
    H0, T0_buf = T1s, H0
    del T1s
    gc.collect()
    log("outer 2-shape init ready, rss_KiB=", resource.getrusage(0).ru_maxrss)

    certified = False
    vm0 = -1
    vm1 = -1
    vs0 = 0
    vs1 = 0
    cert_sw = 0
    pm0 = pm1 = -1
    for sw in range(1, 8):
        use_sor = sw <= 0
        use_neg = (not use_sor) and (sw <= 2)
        do_cert = (not use_sor) and (not use_neg) and ((pm0 >= 0 and pm1 >= 0) or (sw >= 5))
        if do_cert:
            H0.flags.writeable = False
            H1.flags.writeable = False
            T0, _, m0, s0, m1, s1 = sweep_2shape_zm(
                H0, H1, 7, mu, D, N, J, verify=True, T0_buf=T0_buf, **CERT_CFG,
            )
            log(
                "outer sw", sw, "CERT",
                "m0=", m0, "s0=", s0,
                "m1=", m1, "s1=", s1,
                "range0=", (int(H0.min()), int(H0.max())),
                "range1=", (int(H1.min()), int(H1.max())),
                "rss_KiB=", resource.getrusage(0).ru_maxrss,
            )
            if m0 >= 0 and m1 >= 0:
                assert not H0.flags.writeable and not H1.flags.writeable
                vm0, vm1, vs0, vs1, cert_sw = m0, m1, s0, s1, sw
                certified = True
                break
            H0.flags.writeable = True
            H1.flags.writeable = True
        sn = 1 if use_sor else 0
        ss = 2 if use_sor else 0
        nm = 1 if use_neg else 0
        T0, H1, m0, s0, m1, s1 = sweep_2shape_zm(
            H0, H1, 7, mu, D, N, J, verify=False, T0_buf=T0_buf,
            sor_num=sn, sor_shift=ss, neg_mult=nm, **CERT_CFG,
        )
        pm0, pm1 = (-1, -1) if (use_sor or use_neg) else (m0, m1)
        log(
            "outer sw", sw, "SOR" if use_sor else ("NEG1" if use_neg else "GS"),
            "m0=", m0, "s0=", s0,
            "m1=", m1, "s1=", s1,
            "rss_KiB=", resource.getrusage(0).ru_maxrss,
        )
        H0, T0_buf = T0, H0
        del T0

    if not certified:
        raise ArithmeticError()
    assert not H0.flags.writeable and not H1.flags.writeable and vm0 >= 0 and vm1 >= 0
    log(
        "CERTIFIED read-only 2-shape Jacobi sw=", cert_sw,
        "vm0=", vm0, "vs0=", vs0,
        "vm1=", vm1, "vs1=", vs1,
        "cpu_ms=", time.process_time_ns() // 1000000,
        "peak_KiB=", resource.getrusage(0).ru_maxrss,
    )
    print(json.dumps({"interval": [str(Fraction(int(mu), int(D))), u_str]}))


if __name__ == "__main__":
    main()

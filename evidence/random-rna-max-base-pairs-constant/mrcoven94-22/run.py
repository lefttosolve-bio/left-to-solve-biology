"""Single-shape width-14 (7, 7) two-ended Bellman bound of 357/1000 for uniform RNA, mrcoven94-15.
Builds on #863 (mrcoven94-14), #798 (mrcoven94-13), #752 (mrcoven94-12), #691, #685, #673, #655,
#645 (AlfredMelson), #638 (mrcoven94-7), #628 (mrcoven94-6), #604 (mrcoven94-5), #580 (mrcoven94-4),
#565 (mrcoven94-3), #471 (mrcoven94-2), #333 (mrcoven94-1), #512 (147as001), #243 (dr-jun), and #139 (kernl).
"""

import gc
import json
import os
import resource
import sys
import time
from fractions import Fraction

if not __debug__:
    raise SystemExit(1)
for _k in (
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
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
mu = np.int32(1785)
K = 13
K_GAP = 13
R_GAP = 11
C_MAX = 10
LOCAL_SCHED = [(14, 16), (15, 16), (15, 16)] + [(16, 16)] * 8
W16_PAIRS = ((13, 2), (12, 2), (11, 1), (11, 2), (10, 1), (10, 2))
W15_TOP_PAIRS = tuple((w, t) for w in range(5, 13) for t in (1, 2) if not (w == 12 and t == 1))
W15_SUB_PAIRS = ((12, 2), (11, 1), (11, 2), (10, 1), (10, 2))
W14_TOP_PAIRS = tuple((w, t) for w in range(5, 13) for t in (1, 2) if not (w in (11, 12) and t == 1))
W14_SUB_PAIRS = ((11, 2), (10, 1), (10, 2), (9, 1), (9, 2))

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


# ==================== MULTILOOP LOCAL STOPPED FOLDS (K=13, K_gap=13, r_gap=11, c_max=10) ====================


class CGScratch:
    """Single cache-line-staggered zero-mmap scratch pool for closed_gap_half."""

    def __init__(self, K_gap=13):
        pad = 192
        top_sz = (P[K_gap] // 2) // 2
        bct_sz = 1 << 21
        cand_sz = max(P[min(11, K_gap)], top_sz // 2)
        c32_sz = 1 << 20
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


def closed_gap_half(
    N, J, F_prev, K_gap, r_gap, c_max, mu32, D32, scratch, t_ret=3, j_dominates_n=True, save_skip=False
):
    """Exact int16 XOR-half returning gaps F[c][t] (X[0] in {0, 2}) with ML1 (j >= 6) and ML3 (F_prev)."""
    d_i, m_i = int(D32), int(mu32)
    neg_mu16 = np.int16(-m_i)
    D16 = np.int16(d_i)
    F0 = []
    for t in range(r_gap + 1):
        if j_dominates_n and t >= 5 and t in J:
            F0.append(J[t].copy())
        else:
            z = N[t].astype(np.int32) * d_i - t * m_i
            if t >= 1 and t in J:
                np.maximum(z, J[t], out=z)
            F0.append(pack(z))
    for t in reversed(range(r_gap)):
        np.maximum(F0[t], av4_i16(F0[t + 1].reshape(-1, 4)), out=F0[t])

    N_bonus = {}
    for j in range(6, r_gap + 1):
        b = d_i - (j + 1) * m_i
        nb32 = N[j - 1].astype(np.int32) * d_i + b
        nb_min, nb_max = int(nb32.min()), int(nb32.max())
        assert -32768 <= nb_min <= nb_max <= 32767
        N_bonus[j] = (nb32.astype(np.int16), nb_min, nb_max)
        del nb32

    F_ret = [F0[:t_ret]]
    F_save = [None]
    prev_layer = F0

    for c in range(1, min(c_max, K_gap - 1) + 1):
        m = min(K_gap - c, r_gap)
        pc_h = P[c] // 2
        pc1_h = P[c - 1] // 2 if c >= 2 else 1
        pl_min = [int(arr.min()) for arr in prev_layer[: m + 1]]
        pl_max = [int(arr.max()) for arr in prev_layer[: m + 1]]

        def eval_t_slice(t, x_sl, pc_sub, out_z=None):
            pt = P[t]
            assert -32768 <= pl_min[t] - m_i
            z = (
                np.empty((pc_sub, pt), np.int16)
                if out_z is None
                else out_z[: pc_sub * pt].reshape(pc_sub, pt)
            )
            if c == 1:
                cb = scratch.cand[:pt]
                np.add(prev_layer[t], neg_mu16, out=cb)
                z[:] = cb[None, :]
            else:
                xp_sl = slice(x_sl.start // 4, x_sl.stop // 4)
                src = prev_layer[t].reshape(pc1_h, pt)[xp_sl]
                cb = scratch.cand[: src.size].reshape(src.shape)
                np.add(src, neg_mu16, out=cb)
                z.reshape(pc_sub // 4, 4, pt)[:] = cb[:, None, :]
            ct = c + t
            if ct < 5:
                assert -32768 <= -ct * m_i
                np.maximum(z, np.int16(-ct * m_i), out=z)
            elif not (j_dominates_n and ct in J):
                assert -32768 <= -ct * m_i and int(N[ct].max()) * d_i <= 32767
                n_h = N[ct].reshape(4, -1)[::2].reshape(pc_h, pt)[x_sl]
                ct_off = np.int16(ct * m_i)
                c_step = max(1, min(pt, (1 << 21) // max(1, pc_sub)))
                for y0 in range(0, pt, c_step):
                    y1 = min(pt, y0 + c_step)
                    dy = y1 - y0
                    b_ct = scratch.bct[: pc_sub * dy].reshape(pc_sub, dy)
                    np.copyto(b_ct, n_h[:, y0:y1], casting="unsafe")
                    b_ct *= D16
                    b_ct -= ct_off
                    np.maximum(z[:, y0:y1], b_ct, out=z[:, y0:y1])
            if ct in J:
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
                            cand = scratch.cand[: P[j - 1] * P[t - j]].reshape(P[j - 1], P[t - j])
                            np.add(prev_layer[t - j][None, :], nb[:, None], out=cand)
                        else:
                            c32 = (
                                prev_layer[t - j].astype(np.int32)[None, :]
                                + nb.astype(np.int32)[:, None]
                            )
                            np.maximum(c32, -32768, out=c32)
                            cand = c32.astype(np.int16)
                    for op_idx in range(x_sl.start, x_sl.stop):
                        op = 2 * op_idx
                        for cl in range(4):
                            if pair[op, cl]:
                                np.maximum(
                                    u[op_idx - x_sl.start, :, cl],
                                    cand,
                                    out=u[op_idx - x_sl.start, :, cl],
                                )
            else:
                xp_sl = slice(x_sl.start // 4, x_sl.stop // 4)
                for j in range(1, t + 1):
                    u = z.reshape(pc_sub // 4, 4, P[j - 1], 4, P[t - j])
                    src_v = prev_layer[t - j].reshape(pc1_h, P[t - j])[xp_sl]
                    if j < 6:
                        bonus = d_i - (j + 1) * m_i
                        assert -32768 <= pl_min[t - j] + bonus <= pl_max[t - j] + bonus <= 32767
                        cb = scratch.cand[: src_v.size].reshape(src_v.shape)
                        np.add(src_v, np.int16(bonus), out=cb)
                        cand = cb[:, None, :]
                    else:
                        nb, nb_min, nb_max = N_bonus[j]
                        assert pl_max[t - j] + nb_max <= 32767
                        if -32768 <= pl_min[t - j] + nb_min:
                            cand = scratch.cand[
                                : src_v.shape[0] * P[j - 1] * P[t - j]
                            ].reshape(src_v.shape[0], P[j - 1], P[t - j])
                            np.add(src_v[:, None, :], nb[None, :, None], out=cand)
                        else:
                            c32 = (
                                src_v.astype(np.int32)[:, None, :]
                                + nb.astype(np.int32)[None, :, None]
                            )
                            np.maximum(c32, -32768, out=c32)
                            cand = c32.astype(np.int16)
                    for op, cl in PAIRS:
                        np.maximum(u[:, op, :, cl], cand, out=u[:, op, :, cl])

            if F_prev is not None and c < len(F_prev) and F_prev[c] is not None:
                if t >= 1 and t - 1 < len(F_prev[c]):
                    fp = F_prev[c][t - 1].reshape(pc_h, P[t - 1])[x_sl]
                    assert -32768 <= int(fp.min()) - m_i
                    cb = scratch.cand[: fp.size].reshape(fp.shape)
                    np.add(fp, neg_mu16, out=cb)
                    zv = z.reshape(pc_sub, 4, P[t - 1])
                    np.maximum(zv, cb[:, None, :], out=zv)
                if t >= 1 and t in J and len(F_prev[c]) >= 1:
                    fp0 = F_prev[c][0][x_sl]
                    jt = J[t]
                    assert int(fp0.max()) + int(jt.max()) <= 32767
                    if int(fp0.min()) + int(jt.min()) >= -32768 and pc_sub * pt <= (1 << 21):
                        cb = scratch.bct[: pc_sub * pt].reshape(pc_sub, pt)
                        np.add(fp0[:, None], jt[None, :], out=cb)
                        np.maximum(z, cb, out=z)
                    else:
                        r_step = min(pc_sub, max(1, (1 << 20) // min(pt, 1 << 20)))
                        y_step = max(1, (1 << 20) // r_step)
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
        Z = [eval_t_slice(t, slice(0, pc_h), pc_h) for t in range(t_store_max + 1)]
        if has_top:
            n_chunks = 2 if pc_h <= 16 else 4
            step = pc_h // n_chunks
            for b0 in range(n_chunks):
                xs, xe = b0 * step, (b0 + 1) * step
                zc = eval_t_slice(m, slice(xs, xe), step, out_z=scratch.zc)
                zv = zc.reshape(step, P[m - 1], 4)
                n_el = step * P[m - 1]
                s = scratch.av_s32[:n_el].reshape(step, P[m - 1])
                s[:] = zv[:, :, 0]
                s += zv[:, :, 1]
                s += zv[:, :, 2]
                s += zv[:, :, 3]
                s >>= 2
                av = scratch.av_i16[:n_el].reshape(step, P[m - 1])
                av[:] = s
                np.maximum(Z[m - 1][xs:xe], av, out=Z[m - 1][xs:xe])
        if F_prev is not None and c < len(F_prev):
            F_prev[c] = None
        for t in reversed(range(t_store_max)):
            n_el = pc_h * P[t]
            zv = Z[t + 1].reshape(pc_h, P[t], 4)
            s = scratch.av_s32[:n_el].reshape(pc_h, P[t])
            s[:] = zv[:, :, 0]
            s += zv[:, :, 1]
            s += zv[:, :, 2]
            s += zv[:, :, 3]
            s >>= 2
            av = scratch.av_i16[:n_el].reshape(pc_h, P[t])
            av[:] = s
            np.maximum(Z[t], av, out=Z[t])
        packed = [zt.ravel() for zt in Z]
        del Z
        F_ret.append(packed[:t_ret])
        save_cap = min(len(packed), max(1, K_gap - 1 - c)) if save_skip else 1
        F_save.append(packed[:save_cap])
        prev_layer = packed
    return F_ret, F_save


def audit_closed_gap_engine(N, mu32, D32):
    """Bit-for-bit scalar recurrence audit of closed_gap_half (F_prev=None, F_prev!=None, ML1+ML3, j_dominates_n)."""
    d_i, m_i = int(D32), int(mu32)
    K_g, r_g, c_m = 6, 5, 5
    rng = np.random.default_rng(9415001)
    # 1. Random J with j_dominates_n=False (both F_prev=None and F_prev!=None)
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
                        if Fp_in is not None and c < len(Fp_in) and Fp_in[c] is not None:
                            if t >= 1 and t - 1 < len(Fp_in[c]):
                                v_sk = int(Fp_in[c][t - 1][xh * P[t - 1] + (y & (P[t - 1] - 1))]) - m_i
                                if v_sk > best:
                                    best = v_sk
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

    sc = CGScratch(K_g)
    Fr0, Fs0 = closed_gap_half(N, J_rand, None, K_g, r_g, c_m, mu32, D32, sc, t_ret=3, j_dominates_n=False, save_skip=True)
    ref0 = run_scalar_cg(J_rand, None)
    for c in range(c_m + 1):
        for t in range(len(Fr0[c])):
            assert list(Fr0[c][t].tolist()) == ref0[c][t], f"CG0 mismatch c={c} t={t}"

    Fp_copy = [list(x) if x is not None else None for x in Fs0]
    Fr1, Fs1 = closed_gap_half(N, J_rand, Fs0, K_g, r_g, c_m, mu32, D32, sc, t_ret=3, j_dominates_n=False, save_skip=True)
    ref1 = run_scalar_cg(J_rand, Fp_copy)
    for c in range(c_m + 1):
        for t in range(len(Fr1[c])):
            assert list(Fr1[c][t].tolist()) == ref1[c][t], f"CG1 mismatch c={c} t={t}"

    # 2. Monotone J >= N*D - k*mu: verify j_dominates_n=True == j_dominates_n=False bit-for-bit!
    J_dom = {}
    for k in range(K_g, 0, -1):
        z = N[k].astype(np.int32) * d_i - k * m_i
        if k >= 5:
            z = np.maximum(z, J_rand[k].astype(np.int32))
        else:
            z = drop_i16(J_dom[k + 1].reshape(-1, 4), 1).ravel().astype(np.int32)
        J_dom[k] = pack(z)
    Fp_a = [list(x) if x is not None else None for x in Fs1]
    Fp_b = [list(x) if x is not None else None for x in Fs1]
    Fr_f, _ = closed_gap_half(N, J_dom, Fp_a, K_g, r_g, c_m, mu32, D32, sc, t_ret=3, j_dominates_n=False)
    Fr_t, _ = closed_gap_half(N, J_dom, Fp_b, K_g, r_g, c_m, mu32, D32, sc, t_ret=3, j_dominates_n=True)
    for c in range(c_m + 1):
        for t in range(len(Fr_f[c])):
            assert np.array_equal(Fr_f[c][t], Fr_t[c][t]), f"CG dom mismatch c={c} t={t}"
    log("audit_closed_gap passed (F_prev=None, F_prev!=None, ML1+ML3, j_dominates_n)")


def _eval_scalar_k(k_len, s_val, K_ext, splits_by_k, F_ret, J, Ztop, N, d_i, m_i):
    """Top-level recursive scalar evaluator (zero closure cycles) for live Strided-GS audit."""
    best = -1000000000
    for c, t in splits_by_k[k_len]:
        w = k_len - c - t
        u_pre = s_val >> (2 * (k_len - c))
        mid = (s_val >> (2 * t)) & (P[w] - 1)
        v_suf = s_val & (P[t] - 1)
        if (u_pre >> (2 * (c - 1))) & 1:
            u_pre ^= (P[c] - 1) // 3
            v_suf ^= (P[t] - 1) // 3
        u_h = ((u_pre >> (2 * (c - 1))) // 2) * P[c - 1] + (u_pre & (P[c - 1] - 1))
        fv = int(F_ret[c][t][u_h * P[t] + v_suf])
        if t == 0:
            wv = int(Ztop[mid]) if w == K else int(J[w][mid])
        else:
            wv = int(N[w][mid]) * d_i - w * m_i
        if fv + wv > best:
            best = fv + wv
    if k_len < K_ext:
        av = sum(_eval_scalar_k(k_len + 1, (s_val << 2) | bn, K_ext, splits_by_k, F_ret, J, Ztop, N, d_i, m_i) for bn in range(4)) >> 2
        if av > best:
            best = av
    return best


def extend_j13_vec8_gs(
    N,
    J,
    F_ret,
    K_ext,
    mu32,
    D32,
    w16_pairs,
    w15_pairs,
    w14_pairs,
    n_batches=64,
    n_rblk=8,
    audit_batch=None,
):
    """Unified 8-way vectorized Strided-GS K=13 extension engine for K_ext in (14, 15, 16) with live zero-RAM scalar audit."""
    assert K_ext in (14, 15, 16)
    d_i, m_i = int(D32), int(mu32)
    D16 = np.int16(d_i)
    c_max = len(F_ret) - 1
    b = 6
    flip_top = flip(K - b)
    pb_h = P[b - 1]
    fmask_b = (P[b] - 1) // 3
    fm_K = (P[K] - 1) // 3
    jtop = J.pop(K)
    Z = {K: jtop}
    del jtop

    ks = tuple(range(14, K_ext + 1))
    dtK = max(0, b - (K_ext - K))
    d_store = {K: dtK}
    cache = {(K, 0): Z[K].reshape(P[dtK], -1, 16).transpose(0, 2, 1).copy()}
    f_cache = {}
    splits_by_k = {}
    p_sets = {14: set(w14_pairs), 15: set(w15_pairs), 16: set(w16_pairs)}

    # Overflow checks on F_ret + J / N before int16 inner loops!
    f_bounds = {}
    j_bounds = {w: (int((Z[K] if w == K else J[w]).min()), int((Z[K] if w == K else J[w]).max())) for w in range(1, K + 1)}
    n_bounds = {w: (-w * m_i, int(N[w].max()) * d_i - w * m_i) for w in range(5, K + 1)}
    for k in ks:
        splits = [(c, 0) for c in range(max(1, k - K), min(c_max, k - 3) + 1)]
        pset = p_sets[k]
        for c in range(1, c_max + 1):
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
            wmn, wmx = j_bounds[w] if t == 0 else n_bounds[w]
            assert -32768 <= fmn + wmn and fmx + wmx <= 32767
            if not (w >= 12 and t > 0) and (w, t) not in cache:
                src = (Z[K] if w == K else J[w]) if t == 0 else (N[w].astype(np.int16) * D16 - np.int16(w * m_i))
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
            if w >= 12 and t > 0:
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

    total_q = 2 * pb_h
    f_3d = {}
    for k_f in ks:
        for c, t, d, w, a, de, nw, f_T in data[k_f]:
            m = P[max(0, c - b)]
            if m > 1 and (c, t) not in f_3d:
                assert d == 0
                f_3d[c, t] = f_T.reshape(P[t], total_q, m)

    ztop_v = Z[K].reshape(P[b], -1)
    cK_v = cache[K, 0].reshape(P[dtK], 16, P[b - dtK], -1)
    stride = 256
    n_qhi = 8
    pad = 192
    r14_len = P[8] // 16
    r15_len = P[9] // 16
    r16_len = (P[10] // 16) // n_rblk
    sz14 = 4 * n_qhi * r14_len
    sz15 = 4 * n_qhi * r15_len if K_ext >= 15 else 0
    sz16 = 4 * n_qhi * r16_len if K_ext >= 16 else 0
    tot_p = 2 * (sz14 + pad) + 2 * (n_qhi * r14_len + pad) + (sz14 + pad)
    if K_ext >= 15:
        tot_p += 2 * (sz15 + pad) + 2 * (n_qhi * r15_len + pad) + (sz15 + pad)
    if K_ext >= 16:
        tot_p += 2 * (sz16 + pad) + 2 * (n_qhi * r16_len + pad) + (4 * n_qhi * (P[10] // 16) + pad)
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
    s32_14_8 = alloc_i32((n_qhi, r14_len))
    prev14_8 = alloc_i16((4, n_qhi, r14_len))
    if K_ext >= 15:
        z15_8 = alloc_i16((4, n_qhi, r15_len))
        tmp15_8 = alloc_i16((4, n_qhi, r15_len))
        s32_15_8 = alloc_i32((n_qhi, r15_len))
        prev15_8 = alloc_i16((4, n_qhi, r15_len))
    if K_ext >= 16:
        z8 = alloc_i16((4, n_qhi, r16_len))
        tmp8 = alloc_i16((4, n_qhi, r16_len))
        s32_8 = alloc_i32((n_qhi, r16_len))
        prev16_8 = alloc_i16((4, n_qhi, P[10] // 16))

    qh_offs = np.arange(n_qhi, dtype=np.int32) * stride
    nb = min(n_batches, total_q)
    assert stride % nb == 0
    n_qlow_per_b = stride // nb
    b_memo = {}

    def get_aslice(a, d_extra, nw_v, w, t, d, qd):
        if a is not None:
            return a[qd] if d_extra == 0 else a[qd >> (2 * d_extra), :, qd & (P[d_extra] - 1)]
        key = (w, t, d, qd)
        sl = b_memo.get(key)
        if sl is None:
            raw = nw_v[qd]
            bw_off = np.int16(w * m_i)
            sl = raw.reshape(1, -1).astype(np.int16) if t == 2 else np.ascontiguousarray(raw.T, dtype=np.int16)
            sl *= D16
            sl -= bw_off
            b_memo[key] = sl
        return sl

    def prep_terms(k_lvl, q_low, q_idx_8, for_k16=False):
        res = []
        for c, t, d, w, a, d_extra, nw_v, f_T in data[k_lvl]:
            m = P[max(0, c - b)]
            if d <= 4:
                aslice = get_aslice(a, d_extra, nw_v, w, t, d, q_low & (P[d] - 1))
                if m == 1:
                    fl = f_T[0, q_idx_8 // P[d]] if t == 0 else f_T[:, q_idx_8 // P[d]]
                    res.append((t, 1, True, aslice, fl))
                elif for_k16:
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
                a4 = [get_aslice(a, d_extra, nw_v, w, t, d, qh4 * 256 + q_low) for qh4 in range(4)]
                res.append((t, 1, False, a4, f_T[:, q_idx_8 // P[d]]))
        return res

    def eval_lvl(res, z_buf, tmp_buf, s32_buf, out_prev, p_above_4=None):
        for s_idx in range(4):
            s4 = 4 * s_idx
            for i_t, (t, m, shared, aslice, fl) in enumerate(res):
                dst = tmp_buf if i_t else z_buf
                if shared:
                    if t == 0:
                        if m == 1:
                            np.add(aslice[s4 : s4 + 4][:, None, :], fl[None, :, None], out=dst)
                        else:
                            np.add(aslice[s4 : s4 + 4, None, :], fl[None, :, None], out=dst.reshape(4, n_qhi * m, -1))
                    elif t == 1:
                        if m == 1:
                            np.add(aslice[s_idx : s_idx + 1][None, :, :], fl[:, :, None], out=dst)
                        else:
                            np.add(aslice[s_idx : s_idx + 1][None, :, :], fl[:, :, None], out=dst.reshape(4, n_qhi * m, -1))
                    else:
                        if m == 1:
                            np.add(aslice[None, :, :], fl[s4 : s4 + 4, :, None], out=dst)
                        else:
                            np.add(aslice[None, :, :], fl[s_idx][:, :, None], out=dst.reshape(4, n_qhi * m, -1))
                else:
                    if t == 0:
                        for qh4 in range(4):
                            a_s = aslice[qh4][s4 : s4 + 4]
                            np.add(a_s, fl[0, qh4], out=dst[:, qh4, :])
                            np.add(a_s, fl[0, qh4 + 4], out=dst[:, qh4 + 4, :])
                    elif t == 1:
                        for qh4 in range(4):
                            a_s = aslice[qh4][s_idx : s_idx + 1]
                            np.add(a_s, fl[:, qh4 : qh4 + 1], out=dst[:, qh4, :])
                            np.add(a_s, fl[:, qh4 + 4 : qh4 + 5], out=dst[:, qh4 + 4, :])
                    else:
                        for qh4 in range(4):
                            a_s = aslice[qh4]
                            np.add(a_s, fl[s4 : s4 + 4, qh4 : qh4 + 1], out=dst[:, qh4, :])
                            np.add(a_s, fl[s4 : s4 + 4, qh4 + 4 : qh4 + 5], out=dst[:, qh4 + 4, :])
                if i_t:
                    np.maximum(z_buf, tmp_buf, out=z_buf)
            if p_above_4 is not None:
                np.maximum(z_buf, p_above_4[:, :, :, s_idx], out=z_buf)
            s32_buf[:] = z_buf[0]
            s32_buf += z_buf[1]
            s32_buf += z_buf[2]
            s32_buf += z_buf[3]
            s32_buf >>= 2
            out_prev[s_idx] = s32_buf

    for bi in range(nb):
        ql0 = bi * n_qlow_per_b
        ql1 = ql0 + n_qlow_per_b
        audit_pairs = None
        if audit_batch is not None and bi == audit_batch:
            q_idx_a = 2 * stride + ql0
            q_even = q_idx_a if q_idx_a < pb_h else q_idx_a + pb_h
            s_even = (q_even << (2 * (K - b))) | 12345
            s_odd = s_even ^ fm_K
            exp_e = max(
                int(Z[K][s_even]),
                sum(_eval_scalar_k(14, (s_even << 2) | bn, K_ext, splits_by_k, F_ret, J, Z[K], N, d_i, m_i) for bn in range(4)) >> 2,
            )
            exp_o = max(
                int(Z[K][s_odd]),
                sum(_eval_scalar_k(14, (s_odd << 2) | bn, K_ext, splits_by_k, F_ret, J, Z[K], N, d_i, m_i) for bn in range(4)) >> 2,
            )
            audit_pairs = ((s_even, exp_e), (s_odd, exp_o))

        for q_low in range(ql0, ql1):
            b_memo.clear()
            q_idx_8 = qh_offs + q_low
            if K_ext >= 16:
                res16 = prep_terms(16, q_low, q_idx_8, for_k16=True)
                for s_idx in range(4):
                    s4 = 4 * s_idx
                    for rb in range(n_rblk):
                        r0 = rb * r16_len
                        r1 = r0 + r16_len
                        for i_t, (t, m, shared, aslice, fl) in enumerate(res16):
                            dst = tmp8 if i_t else z8
                            if not shared:
                                for qh4 in range(4):
                                    a_s = aslice[qh4][:, r0:r1]
                                    np.add(a_s, fl[s4 : s4 + 4, qh4 : qh4 + 1], out=dst[:, qh4, :])
                                    np.add(a_s, fl[s4 : s4 + 4, qh4 + 4 : qh4 + 5], out=dst[:, qh4 + 4, :])
                            elif t == 0:
                                if m == 1:
                                    np.add(aslice[s4 : s4 + 4, r0:r1][:, None, :], fl[None, :, None], out=dst)
                                elif m <= n_rblk:
                                    sub_n = n_rblk // m
                                    m_idx = rb // sub_n
                                    sub_rb = rb % sub_n
                                    np.add(
                                        aslice[s4 : s4 + 4, sub_rb * r16_len : (sub_rb + 1) * r16_len][:, None, :],
                                        fl[:, m_idx][None, :, None],
                                        out=dst,
                                    )
                                else:
                                    mpb = m // n_rblk
                                    np.add(
                                        aslice[s4 : s4 + 4, None, :],
                                        fl[rb][None, :, None],
                                        out=dst.reshape(4, n_qhi * mpb, -1),
                                    )
                            elif t == 1:
                                if m == 1:
                                    np.add(aslice[s_idx : s_idx + 1, r0:r1][None, :, :], fl[:, :, None], out=dst)
                                elif m <= n_rblk:
                                    sub_n = n_rblk // m
                                    m_idx = rb // sub_n
                                    sub_rb = rb % sub_n
                                    np.add(
                                        aslice[s_idx : s_idx + 1, sub_rb * r16_len : (sub_rb + 1) * r16_len][None, :, :],
                                        fl[:, :, m_idx][:, :, None],
                                        out=dst,
                                    )
                                else:
                                    mpb = m // n_rblk
                                    np.add(
                                        aslice[s_idx : s_idx + 1][None, :, :],
                                        fl[rb][:, :, None],
                                        out=dst.reshape(4, n_qhi * mpb, -1),
                                    )
                            else:
                                if m == 1:
                                    np.add(aslice[:, r0:r1][None, :, :], fl[s4 : s4 + 4, :, None], out=dst)
                                elif m <= n_rblk:
                                    sub_n = n_rblk // m
                                    m_idx = rb // sub_n
                                    sub_rb = rb % sub_n
                                    np.add(
                                        aslice[:, sub_rb * r16_len : (sub_rb + 1) * r16_len][None, :, :],
                                        fl[s4 : s4 + 4, :, m_idx][:, :, None],
                                        out=dst,
                                    )
                                else:
                                    mpb = m // n_rblk
                                    np.add(
                                        aslice[None, :, :],
                                        fl[rb][s_idx][:, :, None],
                                        out=dst.reshape(4, n_qhi * mpb, -1),
                                    )
                            if i_t:
                                np.maximum(z8, tmp8, out=z8)
                        s32_8[:] = z8[0]
                        s32_8 += z8[1]
                        s32_8 += z8[2]
                        s32_8 += z8[3]
                        s32_8 >>= 2
                        prev16_8[s_idx, :, r0:r1] = s32_8
            if K_ext >= 15:
                p16_4 = prev16_8.reshape(4, n_qhi, r15_len, 4) if K_ext >= 16 else None
                eval_lvl(prep_terms(15, q_low, q_idx_8), z15_8, tmp15_8, s32_15_8, prev15_8, p16_4)
            p15_4 = prev15_8.reshape(4, n_qhi, r14_len, 4) if K_ext >= 15 else None
            eval_lvl(prep_terms(14, q_low, q_idx_8), z14_8, tmp14_8, s32_14_8, prev14_8, p15_4)
            for qh in range(n_qhi):
                q_idx = int(q_idx_8[qh])
                q = q_idx if q_idx < pb_h else q_idx + pb_h
                u = ztop_v[q]
                np.maximum(u, prev14_8[:, qh, :].T.ravel(), out=u)
                ztop_v[q ^ fmask_b] = u[flip_top]

        if audit_pairs is not None:
            for s_w, exp_v in audit_pairs:
                got_v = int(Z[K][s_w])
                assert got_v == exp_v, f"EXT audit mismatch K_ext={K_ext} s={s_w}: {got_v} != {exp_v}"

        if bi < nb - 1:
            sh = 2 * (b - dtK)
            mask = P[b - dtK] - 1
            p_sub = P[b - dtK]
            for q_hi in range(n_qhi):
                qs_idx = q_hi * stride + ql0
                qs = qs_idx if qs_idx < pb_h else qs_idx + pb_h
                qe = qs + n_qlow_per_b
                qfs = (qs ^ fmask_b) & ~(n_qlow_per_b - 1)
                qfe = qfs + n_qlow_per_b
                for r0, r1 in ((qs, qe), (qfs, qfe)):
                    pos = r0
                    while pos < r1:
                        hi = pos >> sh
                        lo = pos & mask
                        step = min(r1 - pos, p_sub - lo)
                        cK_v[hi, :, lo : lo + step, :] = (
                            ztop_v[pos : pos + step].reshape(step, -1, 16).transpose(2, 0, 1)
                        )
                        pos += step
                    cur = ztop_v[r0:r1].ravel()
                    for k in reversed(range(b, K)):
                        cur = drop_i16(cur.reshape(-1, 4), 1).ravel()
                        s0, s1 = r0 * P[k - b], r1 * P[k - b]
                        np.maximum(J[k][s0:s1], cur, out=J[k][s0:s1])
                        cur = J[k][s0:s1]
                        if (k, 0) in cache and k >= b + 2:
                            dtk = d_store[k]
                            ck_v = cache[k, 0].reshape(P[dtk], 16, P[b - dtk], -1)
                            if dtk == 0:
                                ck_v[0, :, r0:r1, :] = cur.reshape(n_qlow_per_b, -1, 16).transpose(2, 0, 1)
                            else:
                                sh_k = 2 * (b - dtk)
                                mask_k = P[b - dtk] - 1
                                p_sub_k = P[b - dtk]
                                pos = r0
                                cur2 = cur.reshape(n_qlow_per_b, -1)
                                while pos < r1:
                                    hi = pos >> sh_k
                                    lo = pos & mask_k
                                    step = min(r1 - pos, p_sub_k - lo)
                                    ck_v[hi, :, lo : lo + step, :] = (
                                        cur2[pos - r0 : pos - r0 + step]
                                        .reshape(step, -1, 16)
                                        .transpose(2, 0, 1)
                                    )
                                    pos += step
            for k in reversed(range(1, min(b + 2, K))):
                if k < b:
                    np.maximum(J[k], drop_i16(J[k + 1].reshape(-1, 4), 1).ravel(), out=J[k])
                if (k, 0) in cache:
                    dtk = d_store[k]
                    cache[k, 0][:] = J[k].reshape(P[dtk], -1, 16).transpose(0, 2, 1)

    for k in reversed(range(1, K)):
        Z[k] = np.maximum(J[k], drop_i16(Z[k + 1].reshape(-1, 4), 1).ravel())
    return Z


# ==================== KLEIN-4 SYMMETRY & ZERO-MMAP SINGLE-SHAPE (7, 7) ENGINE ====================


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
    """Zero-mmap extract of full (P[A], col_chunk) slice H[:, r0:r0+col_chunk] from Klein-4 packed M."""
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
    """Extract only even leading-base rows (NH, col_chunk) of H[:, r0:r0+col_chunk]."""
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
    """Zero-mmap Klein-4 symmetric max-fold of (NH, col_chunk) block av into packed table T."""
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


def refill_1shape(H, A):
    """Zero-mmap refill of sub-tables U[u, v] from Klein-4 symmetric H of width (A, A)."""
    U = {}
    NA, NH, N1, N2 = P[A], P[A] // 2, P[A - 1], P[A - 2]

    def drop1(arr, out=None, s32_buf=None):
        v = arr.reshape(arr.shape[0], -1, 4)
        s = (
            s32_buf[: arr.shape[0] * v.shape[1]].reshape(arr.shape[0], v.shape[1])
            if s32_buf is not None
            else np.empty((arr.shape[0], v.shape[1]), np.int32)
        )
        s[:] = v[:, :, 0]
        s += v[:, :, 1]
        s += v[:, :, 2]
        s += v[:, :, 3]
        s >>= 2
        if out is None:
            return s.astype(np.int16)
        out[:] = s
        return out

    def drop0(arr):
        v = arr.reshape(-1, 4, arr.shape[1])
        s = v[:, 0].astype(np.int32)
        s += v[:, 1]
        s += v[:, 2]
        s += v[:, 3]
        s >>= 2
        return s.astype(np.int16)

    col_chunk = min(N1, 256)
    helpers = make_sym_helpers(A, col_chunk)
    ev_buf = np.empty((NH, col_chunk), np.int16)
    s32_r = np.empty(NH * (col_chunk // 4), np.int32)
    u76_h = np.empty((NH, N1), np.int16)
    for r0 in range(0, NA, col_chunk):
        extract_block_even(H, A, r0, col_chunk, helpers, ev_buf)
        drop1(ev_buf, out=u76_h[:, r0 // 4 : (r0 + col_chunk) // 4], s32_buf=s32_r)
    del ev_buf, helpers, s32_r
    U["76_half"] = u76_h
    u66_h = drop0(u76_h)
    U["66_k4"] = pack_k4_from_half(u66_h, A - 1)
    del u66_h
    u75_h = drop1(u76_h)
    U["75_half"] = u75_h
    u74_h = drop1(u75_h)
    U["74_half"] = u74_h
    u65_h = drop0(u75_h)
    cc6 = min(N2, 256)
    h6 = make_sym_helpers(A - 1, cc6)
    ev6 = np.empty((N1 // 2, cc6), np.int16)
    s32_6 = np.empty((N1 // 2) * (cc6 // 4), np.int32)
    tmp6 = np.empty((N1 // 2, cc6 // 4), np.int16)
    for r0 in range(0, N1, cc6):
        extract_block_even(U["66_k4"], A - 1, r0, cc6, h6, ev6)
        c0, c1 = r0 // 4, (r0 + cc6) // 4
        drop1(ev6, out=tmp6, s32_buf=s32_6)
        np.maximum(u65_h[:, c0:c1], tmp6, out=u65_h[:, c0:c1])
    del ev6, h6, s32_6, tmp6
    U["65_half"] = u65_h
    if A >= 4:
        u73 = expand_xor_half(drop1(u74_h), A, A - 4)
        U[A, A - 4] = u73
        U[A - 4, A] = np.ascontiguousarray(u73.T)
        u64 = expand_xor_half(np.maximum(drop0(u74_h), drop1(u65_h)), A - 1, A - 3)
        U[A - 1, A - 3] = u64
        U[A - 3, A - 1] = np.ascontiguousarray(u64.T)
        u55 = expand_xor_half(drop0(u65_h), A - 2, A - 2)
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


class GapScratch:
    """Single staggered-pool zero-mmap scratch for outer returning gaps G[0..C] (supports r_max <= 6)."""

    def __init__(self, max_forget, C, r_max, col_chunk):
        pad = 192
        r_cap = min(max_forget, r_max)
        max_z = 0
        for c in range(1, C + 1):
            r_c = min(max_forget - c, r_cap)
            max_z = max(max_z, (P[c] // 2) * P[r_c] * col_chunk)
        max_z = max(1, max_z)
        t_sz = {}
        for t in range(r_cap + 1):
            mx = P[t] * col_chunk
            for c in range(1, C + 1):
                r_c = min(max_forget - c, r_cap)
                if t <= r_c:
                    mx = max(mx, (P[c] // 2) * P[t] * col_chunk)
            t_sz[t] = max(1, mx)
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
            for t in range(r_cap + 1):
                sz = t_sz[t]
                d[t] = self._pool[p : p + sz]
                p += sz + pad
            self.lbuf.append(d)


def build_gaps_outer(
    u_src_fn, max_forget, C, r_max, col_chunk, mu32, D32, hmin, hmax, scratch, u_half_fn, N
):
    """Exact int16 XOR-half returning gaps G[0..C] with Outer ML1 internal hairpin N[5] at j == 6."""
    if C == 0:
        return {0: u_src_fn(0).copy()}
    d_i, m_i = int(D32), int(mu32)
    neg_mu16 = np.int16(-m_i)
    r_cap = min(max_forget, r_max)
    assert r_cap <= 6
    min_b = min(-m_i, d_i - (min(r_cap, 5) + 1) * m_i)
    max_b = max(0, d_i - 2 * m_i)
    assert -32768 <= hmin + min_b
    assert hmax + C * max_b <= 32767
    n_bon6 = None
    if r_cap >= 6:
        nb6_32 = N[5].astype(np.int32) * d_i + (d_i - 7 * m_i)
        n_bon6_min, n_bon6_max = int(nb6_32.min()), int(nb6_32.max())
        assert -32768 <= n_bon6_min <= n_bon6_max <= 32767
        assert -32768 <= hmin + n_bon6_min and hmax + C * max_b + n_bon6_max <= 32767
        n_bon6 = nb6_32.astype(np.int16)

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
                    cb3 = scratch.cand[: P[5] * P[r_c - 6] * col_chunk].reshape(
                        P[5], P[r_c - 6], col_chunk
                    )
                    np.add(src_l[None, :, :], n_bon6[:, None, None], out=cb3)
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
                    cb4 = scratch.cand[: pc1_h * P[5] * P[r_c - 6] * col_chunk].reshape(
                        pc1_h, P[5], P[r_c - 6], col_chunk
                    )
                    np.add(src_l[:, None, :, :], n_bon6[None, :, None, None], out=cb4)
                for op, cl in PAIRS:
                    np.maximum(view[:, op, :, cl], cb4, out=view[:, op, :, cl])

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


def sweep_1shape(
    H,
    A,
    mu32,
    D32,
    N,
    J,
    C_req=5,
    r_max=6,
    j_R=(0, 1, 2, 3, 5),
    j_L=(1, 2, 3, 5, 6),
    delL_max=8,
    keep_B=(5, 7),
    col_chunk=256,
    row_chunk=4096,
    grow=False,
    T0_buf=None,
):
    """Exact int16 single-shape (A, A) Bellman operator with Outer ML1 N[5], Outer Hairpins HP[5,6], and delL."""
    a = A + 1
    C = min(C_req, a - 2)
    d_i, m_i = int(D32), int(mu32)
    hmin, hmax = int(H.min()), int(H.max())
    assert -32768 <= hmin - m_i and hmax <= 32767
    U = refill_1shape(H, A)
    NA, NH, N1 = P[A], P[A] // 2, P[A - 1]
    B = {}
    for k in range(5, a + 1):
        if k in keep_B:
            b32 = N[k].astype(np.int32) * d_i - k * m_i
            bmn, bmx = int(b32.min()), int(b32.max())
            assert -32768 <= hmin + bmn and hmax + bmx <= 32767
            B[k] = b32.astype(np.int16)
    HP = {}
    for j in set(j_R) | set(j_L):
        if 5 <= j < a:
            hp32 = N[j].astype(np.int32) * d_i + d_i - (j + 2) * m_i
            hpmn, hpmx = int(hp32.min()), int(hp32.max())
            assert -32768 <= hpmn <= hpmx <= 32767
            assert -32768 <= hmin + hpmn and hmax + hpmx <= 32767
            HP[j] = hp32.astype(np.int16)
    jmin = [int(J[a - c].min()) for c in range(C + 1)]
    jmax = [int(J[a - c].max()) for c in range(C + 1)]

    if grow:
        T = np.empty((2 * NA, NA), np.int16)
    else:
        T = T0_buf if T0_buf is not None else np.empty_like(H)
        T.fill(np.int16(-32768))

    cc = min(N1, col_chunk)
    r6_chunk = cc // 4
    rc = min(N1, row_chunk)
    pad = 192
    sz_av = NH * cc
    sz_hb = NA * cc
    sz_u66 = N1 * r6_chunk
    sz_tb = rc * cc
    sz_s32 = (rc // 4) * cc
    pool = np.empty(sz_av + sz_hb + sz_u66 + 2 * sz_tb + 2 * sz_s32 + 7 * pad + 256, np.int16)
    p = 0
    av_buf = pool[p : p + sz_av].reshape(NH, cc)
    p += sz_av + pad
    Hblk = pool[p : p + sz_hb].reshape(NA, cc)
    p += sz_hb + pad
    U66_blk = pool[p : p + sz_u66].reshape(N1, r6_chunk)
    p += sz_u66 + pad
    t_buf = pool[p : p + sz_tb].reshape(rc, cc)
    p += sz_tb + pad
    tmp_buf = pool[p : p + sz_tb].reshape(rc, cc)
    p += sz_tb + pad
    if p & 1:
        p += 1
    s32 = pool[p : p + 2 * sz_s32].view(np.int32).reshape(rc // 4, cc)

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
    r_init = min(A - 1, rm)
    ct_set = set(range(r_init + 1))
    ct_half_set = {c + min(A - c, rm) for c in range(1, C + 1)}
    need_u67_full = (A - 1) in ct_set
    need_u67_half = ((A - 1) in ct_half_set) and not need_u67_full
    need_u57_full = (A - 2) in ct_set
    need_u57_half = ((A - 2) in ct_half_set) and not need_u57_full
    need_u47_full = (A - 3) in ct_set
    need_u47_half = ((A - 3) in ct_half_set) and not need_u47_full
    gap_sc = GapScratch(A, C, rm, cc)
    jR_rest = [j for j in j_R if 2 <= j < A]
    has_j0 = 0 in j_R
    has_j1 = 1 in j_R
    for j in j_R:
        if j < 5 and j < A:
            bj = d_i - (j + 2) * m_i
            assert -32768 <= hmin + bj and hmax + bj <= 32767
    for j in j_L:
        if j < 5 and j < a:
            bj = d_i - (j + 2) * m_i
            assert -32768 <= hmin + bj and hmax + bj <= 32767
    u74_j2 = (
        (extract_half_cols(U["74_half"], A, A - 3, 0, cc) + np.int16(d_i - 4 * m_i))
        if (2 in jR_rest and A >= 4 and P[A - 3] == cc)
        else None
    )
    u73_j3 = (
        (U[A, A - 4] + np.int16(d_i - 5 * m_i))
        if (3 in jR_rest and A >= 4 and P[A - 4] < cc)
        else None
    )
    jR_loop = [
        j
        for j in jR_rest
        if not ((j == 2 and u74_j2 is not None) or (j == 3 and u73_j3 is not None))
    ]

    for r1_off in range(0, N1, cc):
        r1_end = r1_off + cc
        u76_r1 = (
            (extract_half_cols(U["76_half"], A, A - 1, r1_off, cc) + bonus0)
            if (has_j0 and P[A - 1] >= cc)
            else None
        )
        yj1_hoist = (r1_off >> (2 * (A - 2))) & 3 if (has_j1 and P[A - 2] >= cc) else -1
        u75_r1 = (
            (extract_half_cols(U["75_half"], A, A - 2, r1_off & (P[A - 2] - 1), cc) + bonus1)
            if yj1_hoist in (1, 3)
            else None
        )
        ur_slices = []
        for j in j_L:
            if j >= a:
                continue
            a_rem = A - j
            bonus = np.int16(d_i - (j + 2) * m_i)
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
                sl += bonus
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
                if ct == A - 1:
                    return u67_blk
                if ct == A - 2:
                    return u57_blk
                if ct == A - 3:
                    return u47_blk
                return U[ct, A][:, r0:r1]

            def u_half_1(ct):
                if ct == A:
                    return Hblk.reshape(4, -1, cc)[::2]
                if ct == A - 1:
                    return u67_h if u67_h is not None else u67_blk.reshape(4, -1, cc)[::2]
                if ct == A - 2:
                    return u57_h if u57_h is not None else u57_blk.reshape(4, -1, cc)[::2]
                if ct == A - 3:
                    return u47_h if u47_h is not None else u47_blk.reshape(4, -1, cc)[::2]
                return U[ct, A][:, r0:r1].reshape(4, -1, cc)[::2]

            G_ch = build_gaps_outer(
                u_src_1, A, C, rm, cc, mu32, D32, hmin, hmax, gap_sc, u_half_1, N
            )
            del u67_blk, u67_h, u57_blk, u57_h, u47_blk, u47_h
            for c in range(C + 1):
                assert -32768 <= int(G_ch[c].min()) + jmin[c] <= int(G_ch[c].max()) + jmax[c] <= 32767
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
                        bonus = np.int16(d_i - (j + 2) * m_i)
                        rem_sz = P[b_rem]
                        if rem_sz >= cc:
                            yj = (r0 >> (2 * b_rem)) & 3
                            if pair[x, yj]:
                                src = (
                                    slice_half_rows_cols(U["74_half"], A, A - 3, i0, rc, r0 & (rem_sz - 1), cc, f_rc, f_cc)
                                    if j == 2
                                    else U[A, b_rem][i0:i1, (r0 & (rem_sz - 1)) : (r0 & (rem_sz - 1)) + cc]
                                )
                                np.add(src, bonus, out=tmp_buf)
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
                                if j == 2:
                                    np.add(
                                        slice_half_rows_cols(U["74_half"], A, A - 3, i0, rc, 0, rem_sz, f_rc, flip(A - 3)),
                                        bonus,
                                        out=cand,
                                    )
                                else:
                                    np.add(U[A, b_rem][i0:i1], bonus, out=cand)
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
            if not grow:
                offer_block_zm(T, A, r0, cc, av_buf, helpers, Hblk[:NH])
            del G_ch
        del ur_slices, u76_r1, u75_r1
    return T


def min_diff_chunked(T, H, step=512):
    """Exact int32 minimum and sum of (T - H) using < 4 MiB temporary RAM."""
    m0 = 1000000000
    tot = 0
    nrows = H.shape[0]
    for r0 in range(0, nrows, step):
        r1 = min(nrows, r0 + step)
        d = T[r0:r1].astype(np.int32) - H[r0:r1]
        mn = int(d.min())
        if mn < m0:
            m0 = mn
        tot += int(d.sum())
    return m0, tot


# ==================== INDEPENDENT AUDITS & LEGALITY CONTROLS ====================


def _layer_g(c, u_int, t, g_int, A, rm, U_col, N, d_i, m_i, cache):
    key = (c, u_int, t, g_int)
    if key in cache:
        return cache[key]
    if c == 0:
        val = int(U_col[t][g_int])
        cache[key] = val
        return val
    r_c = min(A - c, rm)
    if t < r_c:
        val = sum(_layer_g(c, u_int, t + 1, g_int * 4 + b, A, rm, U_col, N, d_i, m_i, cache) for b in range(4)) >> 2
        cache[key] = val
        return val
    u_last = u_int & 3
    u_pre = u_int >> 2
    best = _layer_g(c - 1, u_pre, r_c, g_int, A, rm, U_col, N, d_i, m_i, cache) - m_i
    best = max(best, int(U_col[c + r_c][(u_int << (2 * r_c)) | g_int]))
    for j in range(1, r_c + 1):
        rem_len = r_c - j
        g_rem = g_int & (P[rem_len] - 1)
        g_j = (g_int >> (2 * rem_len)) & 3
        if pair[u_last, g_j]:
            if j < 6:
                bon = d_i - (j + 1) * m_i
            else:
                sk = g_int >> (2 * (rem_len + 1))
                bon = int(N[5][sk]) * d_i + d_i - 7 * m_i
            best = max(best, _layer_g(c - 1, u_pre, rem_len, g_rem, A, rm, U_col, N, d_i, m_i, cache) + bon)
    cache[key] = best
    return best


def _read_k4(M, A, l, r):
    """Direct O(1) Klein-4 packed lookup M[l, r] with zero temporary buffers."""
    NH = P[A] // 2
    N1 = P[A - 1]
    FM = (P[A] - 1) // 3
    if (l >> (2 * (A - 1))) & 1:
        l ^= FM
        r ^= FM
    i = ((l >> (2 * (A - 1))) // 2) * N1 + (l & (N1 - 1))
    if not ((r >> (2 * (A - 1))) & 1):
        j = ((r >> (2 * (A - 1))) // 2) * N1 + (r & (N1 - 1))
        return int(M[i, j]) if i <= j else int(M[j, i])
    rf = r ^ FM
    j = ((rf >> (2 * (A - 1))) // 2) * N1 + (rf & (N1 - 1))
    return int(M[i + 1, j]) if i >= j else int(M[j + 1, i])


def scalar_audit_outer(N, mu32, D32):
    """Low-RAM (< 8 MiB, zero 32 MiB allocations!) bit-for-bit scalar audit of sweep_1shape (A=5, A=6) and Outer ML1 N[5] (r_max=6)."""
    d_i, m_i = int(D32), int(mu32)

    def audit_width_small(A, C_req, r_max, j_R, j_L, delL_max, keep_B, n_checks):
        rng = np.random.default_rng(9415100 + A)
        a = A + 1
        C = min(C_req, a - 2)
        rm = min(A - 1, r_max)
        NH = P[A] // 2
        cc = min(P[A - 1], 256)
        helpers_c = make_sym_helpers(A, cc)
        H_k4 = rng.integers(-600, 600, size=(NH + 1, NH), dtype=np.int16)
        # Canonicalize Klein-4 upper/lower triangles in place (zero full P[A]xP[A] buffer!)
        rr, cc_idx = np.ogrid[:NH, :NH]
        A_tri = np.maximum(H_k4[:NH], H_k4[:NH].T)
        H_k4[:NH] = np.where(rr <= cc_idx, A_tri, H_k4[:NH])
        B_tri = np.maximum(H_k4[1:], H_k4[1:].T)
        H_k4[1:] = np.where(rr >= cc_idx, B_tri, H_k4[1:])
        del A_tri, B_tri

        J_rand = {}
        for k in range(1, a + 1):
            jr = rng.integers(-800, 800, size=P[k], dtype=np.int16)
            fk = flip(k)
            J_rand[k] = np.maximum(jr, jr[fk])

        H_k4.flags.writeable = False
        T_vec = sweep_1shape(
            H_k4, A, mu32, D32, N, J_rand,
            C_req=C_req, r_max=r_max, j_R=j_R, j_L=j_L, delL_max=delL_max, keep_B=keep_B,
            col_chunk=cc, row_chunk=min(P[A - 1], 4096),
        )
        # Build U_ref directly via refill_1shape (for A=5, also cross-verify refill_1shape against full exact drop!)
        U_ref = refill_1shape(H_k4, A)
        if A == 5:
            # Verify refill_1shape bit-for-bit against full 1024x1024 (2 MiB) exact expectation!
            H_full = np.empty((P[5], P[5]), np.int16)
            blk = np.empty((P[5], cc), np.int16)
            for r0 in range(0, P[5], cc):
                extract_block_zm(H_k4, 5, r0, cc, helpers_c, blk)
                H_full[:, r0 : r0 + cc] = blk
            U_f = {(5, 5): H_full}
            for m in reversed(range(10)):
                for u in range(max(0, m - 5), min(m, 5) + 1):
                    v = m - u
                    best = None
                    if (u + 1, v) in U_f:
                        cand = (U_f[(u + 1, v)].reshape(P[u], 4, P[v]).astype(np.int32).sum(axis=1) >> 2).astype(np.int16)
                        best = cand if best is None else np.maximum(best, cand)
                    if (u, v + 1) in U_f:
                        cand = (U_f[(u, v + 1)].reshape(P[u], P[v], 4).astype(np.int32).sum(axis=2) >> 2).astype(np.int16)
                        best = cand if best is None else np.maximum(best, cand)
                    if u == v:
                        best = np.maximum(best, best.T)
                    U_f[(u, v)] = best
                for u in range(max(0, m - 5), min(m, 5) + 1):
                    v = m - u
                    if u > v:
                        mx = np.maximum(U_f[(u, v)], U_f[(v, u)].T)
                        U_f[(u, v)] = mx
                        U_f[(v, u)] = mx.T.copy()
            assert np.array_equal(expand_xor_half(U_ref["76_half"], 5, 4), U_f[(5, 4)])
            assert np.array_equal(expand_xor_half(U_ref["75_half"], 5, 3), U_f[(5, 3)])
            assert np.array_equal(expand_xor_half(U_ref["74_half"], 5, 2), U_f[(5, 2)])
            assert np.array_equal(expand_xor_half(U_ref["65_half"], 4, 3), U_f[(4, 3)])
            for u in range(6):
                for v in range(6):
                    if (u, v) in U_ref:
                        assert np.array_equal(U_ref[(u, v)], U_f[(u, v)])
            del H_full, blk, U_f

        def read_U(u, v, li, ri):
            if u == A and v == A:
                return _read_k4(H_k4, A, li, ri)
            if u == A - 1 and v == A - 1:
                return _read_k4(U_ref["66_k4"], A - 1, li, ri)
            if (u, v) in U_ref:
                return int(U_ref[(u, v)][li, ri])
            if (v, u) in U_ref:
                return int(U_ref[(v, u)][ri, li])
            if u < v:
                u, v, li, ri = v, u, ri, li
            key = {
                (A, A - 1): "76_half",
                (A, A - 2): "75_half",
                (A, A - 3): "74_half",
                (A - 1, A - 2): "65_half",
            }[(u, v)]
            uh = U_ref[key]
            if (li >> (2 * (u - 1))) & 1:
                li ^= (P[u] - 1) // 3
                ri ^= (P[v] - 1) // 3
            ih = ((li >> (2 * (u - 1))) // 2) * P[u - 1] + (li & (P[u - 1] - 1))
            return int(uh[ih, ri])

        def raw_eval(l_idx, r_idx):
            # Extract only the single column r_idx of U[ct, A] for ct = 0..A (tiny: <= 4096 int16!)
            U_col = {ct: np.array([read_U(ct, A, i, r_idx) for i in range(P[ct])], np.int16) for ct in range(A + 1)}
            g_cache = {}
            s = 0
            R_digs = [(r_idx >> (2 * (A - 1 - p))) & 3 for p in range(A)]
            for b in range(4):
                L_full = (l_idx << 2) | b
                L_digs = [(L_full >> (2 * (a - 1 - p))) & 3 for p in range(a)]
                best = -1000000000
                for pos in range(min(a, delL_max)):
                    l_del = 0
                    for p in range(a):
                        if p != pos:
                            l_del = (l_del << 2) | L_digs[p]
                    best = max(best, int(U_col[A][l_del]) - m_i)
                for j in j_R:
                    if j < A and pair[L_digs[0], R_digs[j]]:
                        l_rem = L_full & (P[A] - 1)
                        b_rem = A - 1 - j
                        r_rem = r_idx & (P[b_rem] - 1)
                        bon = (
                            int(N[j][r_idx >> (2 * (b_rem + 1))]) * d_i + d_i - (j + 2) * m_i
                            if j >= 5
                            else d_i - (j + 2) * m_i
                        )
                        best = max(best, read_U(A, b_rem, l_rem, r_rem) + bon)
                for j in j_L:
                    if j < a and pair[R_digs[0], L_digs[j]]:
                        a_rem = A - j
                        l_rem = L_full & (P[a_rem] - 1)
                        r_rem = r_idx & (P[A - 1] - 1)
                        bon = (
                            int(N[j][L_full >> (2 * (a_rem + 1))]) * d_i + d_i - (j + 2) * m_i
                            if j >= 5
                            else d_i - (j + 2) * m_i
                        )
                        best = max(best, read_U(a_rem, A - 1, l_rem, r_rem) + bon)
                for c in range(C + 1):
                    u_code = sum(L_digs[i] << (2 * (c - 1 - i)) for i in range(c))
                    gv = _layer_g(c, u_code, 0, 0, A, rm, U_col, N, d_i, m_i, g_cache)
                    best = max(best, gv + int(J_rand[a - c][L_full & (P[a - c] - 1)]))
                for k in keep_B:
                    if k <= a:
                        l_sk = L_full >> (2 * (a - k))
                        l_rem = L_full & (P[a - k] - 1)
                        best = max(best, int(N[k][l_sk]) * d_i - k * m_i + int(U_col[a - k][l_rem]))
                s += best
            return s >> 2

        for _ in range(n_checks):
            l = int(rng.integers(0, P[A]))
            r = int(rng.integers(0, P[A]))
            exp = max(raw_eval(l, r), raw_eval(r, l))
            got = _read_k4(T_vec, A, l, r)
            assert got == exp, f"Outer audit mismatch A={A} l={l} r={r}: {got} != {exp}"
        del H_k4, T_vec, U_ref, J_rand

    audit_width_small(5, C_req=4, r_max=4, j_R=(0, 1, 2, 3), j_L=(1, 2, 3, 5), delL_max=6, keep_B=(5,), n_checks=12)
    audit_width_small(6, C_req=5, r_max=5, j_R=(0, 1, 2, 3, 5), j_L=(1, 2, 3, 5, 6), delL_max=7, keep_B=(5, 7), n_checks=4)

    # Direct bit-for-bit scalar audit of build_gaps_outer at max_forget=7, C=5, r_max=6 (Outer ML1 N[5] at j==6)!
    rng7 = np.random.default_rng(9415777)
    cc7 = 4
    U7 = {t: rng7.integers(-500, 500, size=(P[t], cc7), dtype=np.int16) for t in range(8)}
    sc7 = GapScratch(7, 5, 6, cc7)
    G7 = build_gaps_outer(
        lambda ct: U7[ct], 7, 5, 6, cc7, mu32, D32, -500, 500, sc7,
        lambda ct: U7[ct].reshape(4, -1, cc7)[::2], N,
    )
    for col in range(cc7):
        U7_col = {t: U7[t][:, col] for t in range(8)}
        cache7 = {}
        for c in range(1, 6):
            for _ in range(4):
                xh = int(rng7.integers(0, P[c] // 2))
                u_full = ((xh // P[c - 1]) * 2) * P[c - 1] + (xh % P[c - 1])
                exp = _layer_g(c, u_full, 0, 0, 7, 6, U7_col, N, d_i, m_i, cache7)
                got = int(G7[c][xh, col])
                assert got == exp, f"Outer ML1 r_max=6 mismatch c={c} xh={xh} col={col}: {got} != {exp}"
    del U7, sc7, G7
    log("scalar_audit_outer passed (A=5, A=6, HP[5,6], Outer ML1 N[5] r_max=6)")


def controls(N):
    """Independent legality, Nussinov, ML1+ML3, outer hairpin HP[5,6], and 150 random 600-letter path controls."""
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
        check(s, a, int(N[len(s)][code]))
        return a

    rng = Random(9415357)
    for k in range(K + 1):
        for _ in range(50):
            fold("".join(alphabet[rng.getrandbits(2)] for _ in range(k)))

    # Gap pops up to c=10, t<=11 (including ML1 internal hairpin folding for j>=6)
    for c in range(1, 11):
        for t in range(1, min(K_GAP - c, R_GAP) + 1):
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

    # Explicit outer hairpin HP[5,6] (both L[0]-R[j] and R[0]-L[j]) + ML1 + ML3 + delL[0..7]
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

        # Outer hairpin on L[0:5] outside (L[5], R[0]) and on R[0:5] outside (L[0], R[5])
        for j_hp in (5, 6):
            if s[live[j_hp]] + s[live[-1]] in legal:
                remove(0, j_hp)
                link(live[0], live[-1])
                live.pop(-1)
                live.pop(0)
                break
        for j_hp in (5, 6):
            if s[live[0]] + s[live[-1 - j_hp]] in legal:
                remove(len(live) - j_hp, j_hp)
                link(live[0], live[-1])
                live.pop(-1)
                live.pop(0)
                break
        live.pop(7)  # delL pos=7
        remove(2, 5)
        remove(2, 5)  # ML3
        for j_p in range(1, 8):
            if s[live[1]] + s[live[1 + j_p]] in legal:
                pop_ml(2, j_p)
                break
        check(s, arcs, reward)

    # 150 random 600-letter executions combining all single-shape + K=13 moves (including HP[5,6], Outer ML1, ML3, delL[0..7])
    for _ in range(150):
        s = "".join(alphabet[rng.getrandbits(2)] for _ in range(600))
        live = list(range(len(s)))
        arcs = []
        reward = 0
        while len(live) > 70:
            if rng.getrandbits(1):
                live.reverse()
            act = rng.randrange(5)
            if act == 0:
                if rng.getrandbits(1):
                    j_p = rng.choice((0, 1, 2, 3, 5))
                    if s[live[0]] + s[live[-1 - j_p]] in legal:
                        if j_p >= 5:
                            remove(len(live) - j_p, j_p)
                        else:
                            del live[len(live) - j_p :]
                        link(live[0], live[-1])
                        live.pop(-1)
                        live.pop(0)
                    else:
                        live.pop(rng.randrange(8))
                else:
                    j_p = rng.choice((1, 2, 3, 5, 6))
                    if s[live[-1]] + s[live[j_p]] in legal:
                        if j_p >= 5:
                            remove(0, j_p)
                        else:
                            del live[:j_p]
                        link(live[0], live[-1])
                        live.pop(-1)
                        live.pop(0)
                    else:
                        live.pop(rng.randrange(8))
            elif act == 1:
                live.pop(rng.randrange(8))  # delL[0..7]
            elif act == 2:
                remove(0, rng.choice((5, 7)))  # B[5], B[7]
            else:
                c = rng.randrange(11)
                remove(c, rng.randrange(5, 14))
                if c and rng.randrange(3) == 0:
                    remove(c, rng.randrange(5, 14))
                skips = 0
                while c and rng.randrange(5):
                    if skips < 2 and rng.randrange(4) == 0:
                        live.pop(c)
                        skips += 1
                        continue
                    j_p = rng.randrange(1, min(R_GAP, K_GAP - c) + 1)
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
    log("controls passed (N[0..13], HP[5,6], ML1+ML3, 150 random 600-letter paths)")


def main():
    assert int(np.int32(-5) >> np.int32(2)) == -2
    d_i, m_i = int(D), int(mu)
    D16 = np.int16(d_i)

    N = scores(K)
    assert int(N[11].sum()) == 10143452
    assert int(N[12].sum()) == 46654976
    assert int(N[13].sum()) == 209770788
    assert int(N[13].max()) == 5
    assert int(N[13].max()) * d_i <= 32767 and K * m_i <= 32767
    log("N[0..13] ready, rss KiB=", resource.getrusage(0).ru_maxrss)

    controls(N)
    audit_closed_gap_engine(N, mu, D)
    scalar_audit_outer(N, mu, D)
    gc.collect()

    # ---- PHASE 1: K=13 LOCAL STOPPED-FOLD ENGINE ----
    J = {}
    for k in range(K, 0, -1):
        z = N[k].astype(np.int16)
        z *= D16
        z -= np.int16(k * m_i)
        if k < K:
            v = drop_i16(J[k + 1].reshape(-1, 4), 1).ravel()
            z = v if k < 5 else np.maximum(z, v)
        J[k] = z

    Fp = None
    for idx, (ke, nb) in enumerate(LOCAL_SCHED, 1):
        sc = CGScratch(K_GAP)
        Fr, Fs = closed_gap_half(N, J, Fp, K_GAP, R_GAP, C_MAX, mu, D, sc, t_ret=3, j_dominates_n=True)
        del sc
        del Fp
        Fp = Fs if idx < len(LOCAL_SCHED) else None
        w15_use = W15_TOP_PAIRS if ke == 15 else W15_SUB_PAIRS
        w14_use = W14_TOP_PAIRS if ke <= 15 else W14_SUB_PAIRS
        # Live zero-RAM scalar audit on K_ext=14 (p01), K_ext=15 (p02), and K_ext=16 (p04)!
        ab = 5 if idx in (1, 2, 4) else None
        J = extend_j13_vec8_gs(
            N, J, Fr, ke, mu, D,
            w16_pairs=W16_PAIRS, w15_pairs=w15_use, w14_pairs=w14_use,
            n_batches=nb, n_rblk=8, audit_batch=ab,
        )
        del Fr
        log(
            "local p", idx, "K_ext=", ke,
            "J4_sum=", int(J[4].sum()),
            "max6=", int(J[6].max()),
            "rss_KiB=", resource.getrusage(0).ru_maxrss,
        )

    # Free all large K=13 tables before outer (7, 7) phase
    del Fp
    del N[9:]
    for k in range(10, K + 1):
        del J[k]
    gc.collect()
    log("local done, freed K>=10, rss_KiB=", resource.getrusage(0).ru_maxrss)

    # ---- PHASE 2: PURE SINGLE-SHAPE (7, 7) OUTER BELLMAN ENGINE ----
    H5 = np.zeros((P[5] // 2 + 1, P[5] // 2), np.int16)
    for _ in range(6):
        H5 = sweep_1shape(
            H5, 5, mu, D, N, J,
            C_req=3, r_max=5, j_R=(0, 1, 2), j_L=(1, 2), delL_max=4, keep_B=(5,),
        )
    H6 = lift_symH(H5, 5)
    del H5
    for _ in range(7):
        H6 = sweep_1shape(
            H6, 6, mu, D, N, J,
            C_req=5, r_max=5, j_R=(0, 1, 2, 3, 5), j_L=(1, 2, 3, 5, 6), delL_max=7, keep_B=(5, 7),
        )
    H13 = sweep_1shape(
        H6, 6, mu, D, N, J,
        C_req=4, r_max=6, j_R=(0, 1, 2, 3), j_L=(1, 2, 3), delL_max=6, keep_B=(5, 7), grow=True,
    )
    H = lift_add_symH(H6, H13)
    del H6, H13
    T_buf = np.empty_like(H)
    log("outer init A=7 ready, rss_KiB=", resource.getrusage(0).ru_maxrss)

    N_FAST = 5
    certified = False
    vm0 = -1
    cert_sw = 0
    for sw in range(1, 20):
        is_fast = sw <= N_FAST
        if not is_fast:
            H.flags.writeable = False
            T = sweep_1shape(
                H, 7, mu, D, N, J,
                C_req=4, r_max=5, j_R=(0, 1, 2, 3), j_L=(1, 2, 3),
                delL_max=4, keep_B=(5, 7), col_chunk=256, row_chunk=4096, T0_buf=T_buf,
            )
        else:
            T = sweep_1shape(
                H, 7, mu, D, N, J,
                C_req=3, r_max=4, j_R=(0, 1), j_L=(1,),
                delL_max=2, keep_B=(5, 7), col_chunk=256, row_chunk=4096, T0_buf=T_buf,
            )
        m0, s_diff = min_diff_chunked(T, H)
        log(
            "outer sw", sw, "FAST" if is_fast else "CERT",
            "min=", m0, "sum=", s_diff,
            "range=", (int(H.min()), int(H.max())),
            "rss_KiB=", resource.getrusage(0).ru_maxrss,
        )
        if not is_fast and m0 >= 0:
            assert not H.flags.writeable
            vm0 = m0
            cert_sw = sw
            certified = True
            break
        if not is_fast:
            H.flags.writeable = True
        H, T_buf = T, H

    if not certified:
        raise ArithmeticError()
    assert not H.flags.writeable and vm0 >= 0
    log(
        "CERTIFIED read-only Jacobi sw=", cert_sw,
        "vm0=", vm0,
        "cpu_ms=", time.process_time_ns() // 1000000,
        "peak_KiB=", resource.getrusage(0).ru_maxrss,
    )
    print(json.dumps({"interval": [str(Fraction(int(mu), int(D))), "1/2"]}))


if __name__ == "__main__":
    main()

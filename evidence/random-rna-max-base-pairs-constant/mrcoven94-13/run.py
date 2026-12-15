"""Multiloop stopped folds and Klein-4 packed width-14 (7, 7) two-ended Bellman bound of 223/625 for uniform RNA, mrcoven94-13.
Builds on #752 (mrcoven94-12), #645 (AlfredMelson), #638 (mrcoven94-7), #628 (mrcoven94-6),
#604 (mrcoven94-5), #580 (mrcoven94-4), #565 (mrcoven94-3), #471 (mrcoven94-2),
#333 (mrcoven94-1), #512 (147as001), #243 (dr-jun), and #139 (kernl).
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
for key in (
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[key] = "1"
import numpy as np

start = time.monotonic_ns()


def log(*args):
    print(
        (time.monotonic_ns() - start) // 1000000,
        "ms",
        *args,
        file=sys.stderr,
        flush=True,
    )


D = np.int32(5000)
mu = np.int32(1784)
K = 12
SCHEDULE = [13] * 1 + [14] * 2 + [15] * 3 + [16] * 13
P = [4**i for i in range(18)]
pair = np.zeros((4, 4), bool)
for _i, _j in [(0, 3), (1, 2), (2, 3)]:
    pair[_i, _j] = pair[_j, _i] = True
PAIRS = list(zip(*pair.nonzero()))
EVEN_PAIRS = [(l, r) for l, r in PAIRS if l % 2 == 0]


def flip(a):
    return np.arange(P[a], dtype=np.int32) ^ ((P[a] - 1) // 3)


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
        return ((v[:, 0].astype(np.int32) + v[:, 1] + v[:, 2] + v[:, 3]) >> 2).astype(
            np.int16
        )
    v = t.reshape(t.shape[0], -1, 4)
    return (
        (v[:, :, 0].astype(np.int32) + v[:, :, 1] + v[:, :, 2] + v[:, :, 3]) >> 2
    ).astype(np.int16)


def scores(K_max):
    """Exact Nussinov maximum matchings N[k] for all 4^k words of length k <= K_max."""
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


# ==================== MULTILOOP LOCAL STOPPED FOLDS (K_gap=12, r_gap=11, c_max=10) ====================


def closed_gap_half(N, J, F_prev, K_gap, r_gap, c_max, mu32, D32):
    """Fast exact int16 XOR-half F[c][t] (X[0] in {0, 2}) with:
    - uncapped r_gap = K_gap - 1 (c + t <= K_gap),
    - trailing-base skip (skip Y[0] via F_prev[c][t - 1] - mu),
    - ML1: exact Nussinov folding N[j - 1](Y[:j - 1]) * D inside X[-1]-Y[j - 1] pops for j >= 6,
    - ML3: recursive multi-branch multiloop F_prev[c][0](X) + J[t](Y) for t >= 1.
    """
    d_i, m_i = int(D32), int(mu32)
    neg_mu16 = np.int16(-m_i)
    D16 = np.int16(d_i)

    F0 = []
    for t in range(r_gap + 1):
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

    F_ret = [F0[:3]]
    F_save = [None]
    prev_layer = F0

    for c in range(1, min(c_max, K_gap - 1) + 1):
        m = min(K_gap - c, r_gap)
        pc_h = P[c] // 2
        pc1_h = P[c - 1] // 2 if c >= 2 else 1

        pl_min = [int(arr.min()) for arr in prev_layer[: m + 1]]
        pl_max = [int(arr.max()) for arr in prev_layer[: m + 1]]

        def eval_t_slice(t, x_sl, pc_sub):
            pt = P[t]
            assert -32768 <= pl_min[t] - m_i
            if c == 1:
                z = np.broadcast_to(prev_layer[t] + neg_mu16, (pc_sub, pt)).copy()
            else:
                xp_sl = slice(x_sl.start // 4, x_sl.stop // 4)
                z = (
                    np.repeat(prev_layer[t].reshape(pc1_h, pt)[xp_sl], 4, axis=0)
                    + neg_mu16
                )
            ct = c + t
            assert -32768 <= -ct * m_i and int(N[ct].max()) * d_i - ct * m_i <= 32767
            n_h = N[ct].reshape(4, -1)[::2].reshape(pc_h, pt)[x_sl]
            ct_off = np.int16(ct * m_i)
            c_step = max(1, (1 << 21) // max(1, pc_sub))
            for y0 in range(0, pt, c_step):
                y1 = min(pt, y0 + c_step)
                b_ct = n_h[:, y0:y1].astype(np.int16) * D16 - ct_off
                np.maximum(z[:, y0:y1], b_ct, out=z[:, y0:y1])
                del b_ct
            if ct in J:
                j_h = J[ct].reshape(4, -1)[::2].reshape(pc_h, pt)[x_sl]
                np.maximum(z, j_h, out=z)

            if c == 1:
                for j in range(1, t + 1):
                    u = z.reshape(pc_sub, P[j - 1], 4, P[t - j])
                    if j < 6:
                        bonus = d_i - (j + 1) * m_i
                        assert (
                            -32768
                            <= pl_min[t - j] + bonus
                            <= pl_max[t - j] + bonus
                            <= 32767
                        )
                        cand = (prev_layer[t - j] + np.int16(bonus))[None, :]
                    else:
                        nb, nb_min, nb_max = N_bonus[j]
                        if (
                            -32768 <= pl_min[t - j] + nb_min
                            and pl_max[t - j] + nb_max <= 32767
                        ):
                            cand = prev_layer[t - j][None, :] + nb[:, None]
                        else:
                            assert pl_max[t - j] + nb_max <= 32767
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
                                q = u[op_idx - x_sl.start, :, cl]
                                np.maximum(q, cand, out=q)
            else:
                xp_sl = slice(x_sl.start // 4, x_sl.stop // 4)
                for j in range(1, t + 1):
                    u = z.reshape(pc_sub // 4, 4, P[j - 1], 4, P[t - j])
                    src_v = prev_layer[t - j].reshape(pc1_h, P[t - j])[xp_sl]
                    if j < 6:
                        bonus = d_i - (j + 1) * m_i
                        assert (
                            -32768
                            <= pl_min[t - j] + bonus
                            <= pl_max[t - j] + bonus
                            <= 32767
                        )
                        cand = (src_v + np.int16(bonus))[:, None, :]
                    else:
                        nb, nb_min, nb_max = N_bonus[j]
                        if (
                            -32768 <= pl_min[t - j] + nb_min
                            and pl_max[t - j] + nb_max <= 32767
                        ):
                            cand = src_v[:, None, :] + nb[None, :, None]
                        else:
                            assert pl_max[t - j] + nb_max <= 32767
                            c32 = (
                                src_v.astype(np.int32)[:, None, :]
                                + nb.astype(np.int32)[None, :, None]
                            )
                            np.maximum(c32, -32768, out=c32)
                            cand = c32.astype(np.int16)
                    for op, cl in PAIRS:
                        q = u[:, op, :, cl]
                        np.maximum(q, cand, out=q)

            if F_prev is not None and c < len(F_prev) and F_prev[c] is not None:
                if t >= 1 and t - 1 < len(F_prev[c]):
                    fp = F_prev[c][t - 1].reshape(pc_h, P[t - 1])[x_sl]
                    assert -32768 <= int(fp.min()) - m_i
                    zv = z.reshape(pc_sub, 4, P[t - 1])
                    np.maximum(zv, (fp + neg_mu16)[:, None, :], out=zv)
                if t >= 1 and t in J and len(F_prev[c]) >= 1:
                    fp0 = F_prev[c][0][x_sl]
                    jt = J[t]
                    assert int(fp0.max()) + int(jt.max()) <= 32767
                    if (
                        int(fp0.min()) + int(jt.min()) >= -32768
                        and pc_sub * pt <= (1 << 21)
                    ):
                        np.maximum(z, fp0[:, None] + jt[None, :], out=z)
                    else:
                        r_step = min(pc_sub, max(1, (1 << 20) // min(pt, 1 << 20)))
                        y_step = max(1, (1 << 20) // r_step)
                        for r0 in range(0, pc_sub, r_step):
                            r1 = min(pc_sub, r0 + r_step)
                            fp_s = fp0[r0:r1].astype(np.int32)[:, None]
                            for y0 in range(0, pt, y_step):
                                y1 = min(pt, y0 + y_step)
                                c32 = fp_s + jt[y0:y1][None, :]
                                np.maximum(c32, -32768, out=c32)
                                np.maximum(
                                    z[r0:r1, y0:y1],
                                    c32.astype(np.int16),
                                    out=z[r0:r1, y0:y1],
                                )
                                del c32
            return z

        has_top = c + m == K_gap
        t_store_max = m - 1 if has_top else m
        Z = [eval_t_slice(t, slice(0, pc_h), pc_h) for t in range(t_store_max + 1)]
        if has_top:
            n_chunks = 2
            step = pc_h // n_chunks
            for b0 in range(n_chunks):
                xs, xe = b0 * step, (b0 + 1) * step
                zc = eval_t_slice(m, slice(xs, xe), step)
                av = av4_i16(zc.reshape(step, P[m - 1], 4))
                np.maximum(Z[m - 1][xs:xe], av, out=Z[m - 1][xs:xe])
                del zc, av
        if F_prev is not None and c < len(F_prev):
            F_prev[c] = None
        for t in reversed(range(t_store_max)):
            np.maximum(Z[t], av4_i16(Z[t + 1].reshape(pc_h, P[t], 4)), out=Z[t])
        packed = [zt.ravel() for zt in Z]
        del Z
        F_ret.append(packed[:3])
        save_cap = min(len(packed), max(1, 11 - c))
        F_save.append(packed[:save_cap])
        prev_layer = packed

    return F_ret, F_save


def audit_closed_gap(N, J, F_prev, F_ret, K_gap, r_gap, c_max, mu32, D32):
    """Exact literal word recurrence audit of closed_gap_half (incl. ML1 + ML3) on random words."""
    from functools import lru_cache
    from random import Random

    d_i, m_i = int(D32), int(mu32)
    cm = min(c_max, K_gap - 1)

    def code(w):
        v = 0
        for x in w:
            v = 4 * v + x
        return v

    def at_half(arr, c, t, x, y):
        if c == 0:
            return int(arr[code(y)])
        if x[0] % 2:
            x = tuple(v ^ 1 for v in x)
            y = tuple(v ^ 1 for v in y)
        nx = x[0] // 2
        for v in x[1:]:
            nx = 4 * nx + v
        return int(arr[nx * P[t] + code(y)])

    @lru_cache(None)
    def F_ref(x, y):
        c, t = len(x), len(y)
        if c == 0:
            best = int(N[t][code(y)]) * d_i - t * m_i
            if t >= 1 and t in J:
                best = max(best, int(J[t][code(y)]))
            if t < r_gap:
                best = max(best, sum(F_ref((), y + (z,)) for z in range(4)) // 4)
            return best
        m = min(K_gap - c, r_gap)
        ct = c + t
        best = F_ref(x[:-1], y) - m_i
        best = max(best, int(N[ct][code(x + y)]) * d_i - ct * m_i)
        if ct in J:
            best = max(best, int(J[ct][code(x + y)]))
        for j in range(1, t + 1):
            if pair[x[-1], y[j - 1]]:
                in_b = int(N[j - 1][code(y[: j - 1])]) * d_i if j >= 6 else 0
                best = max(best, d_i + in_b - (j + 1) * m_i + F_ref(x[:-1], y[j:]))
        if F_prev is not None and c < len(F_prev) and F_prev[c] is not None:
            if t >= 1 and t - 1 < len(F_prev[c]):
                best = max(best, at_half(F_prev[c][t - 1], c, t - 1, x, y[1:]) - m_i)
            if t >= 1 and t in J and len(F_prev[c]) >= 1:
                best = max(best, at_half(F_prev[c][0], c, 0, x, ()) + int(J[t][code(y)]))
        if t < m:
            best = max(best, sum(F_ref(x, y + (z,)) for z in range(4)) // 4)
        return best

    rng = Random(9499 + K_gap)
    for c in range(1, min(cm, 6) + 1):
        for t in (0, 1, 2):
            if t >= len(F_ret[c]):
                continue
            for _ in range(3):
                x = tuple(rng.getrandbits(2) for _ in range(c))
                y = tuple(rng.getrandbits(2) for _ in range(t))
                got = at_half(F_ret[c][t], c, t, x, y)
                exp = F_ref(x, y)
                assert got == exp, (c, t, x, y, got, exp)


def allow_interior_w(k, w):
    if k == K + 1:
        return 5 <= w <= K
    if k == 16:
        return w in (11, 12)
    return w in (7, 9, 11, 12)


def audit_extension(N, J, Jtop_t, F_ret, Z, K_ext, mu32, D32):
    """Literal word recurrence audit against tiled extension on random length-12 words."""
    from random import Random

    rng = Random(9400 + K_ext + 100 * K)
    c_max = len(F_ret) - 1
    d_i, m_i = int(D32), int(mu32)

    def at_full(arr, word):
        n = 0
        for x in word:
            n = 4 * n + x
        return int(arr[n])

    def at_t16(arr_t, word):
        n = 0
        for x in word:
            n = 4 * n + x
        return int(arr_t[n & 15, n >> 4])

    def at_F(c, t, xword, yword):
        if xword[0] % 2:
            xword = tuple(v ^ 1 for v in xword)
            yword = tuple(v ^ 1 for v in yword)
        nx = xword[0] // 2
        for v in xword[1:]:
            nx = 4 * nx + v
        ny = 0
        for v in yword:
            ny = 4 * ny + v
        return int(F_ret[c][t][nx * P[t] + ny])

    def extension(s):
        k = len(s)
        best = -(10**9)
        if k == K:
            best = at_t16(Jtop_t, s)
        else:
            for c in range(max(1, k - K), min(c_max, k - 3) + 1):
                w = k - c
                jw = at_t16(Jtop_t, s[c:]) if w == K else at_full(J[w], s[c:])
                best = max(best, jw + at_F(c, 0, s[:c], ()))
            for c in range(1, c_max + 1):
                for t in (1, 2):
                    w = k - c - t
                    if allow_interior_w(k, w) and t < len(F_ret[c]):
                        best = max(
                            best,
                            at_full(N[w], s[c:-t]) * d_i
                            - w * m_i
                            + at_F(c, t, s[:c], s[-t:]),
                        )
        if k < K_ext:
            best = max(best, sum(extension(s + (i,)) for i in range(4)) // 4)
        return best

    n_words = 8 if K_ext >= 16 else 16
    for i in range(n_words):
        s = (i % 4,) + tuple(rng.getrandbits(2) for _ in range(K - 1))
        assert extension(s) == at_full(Z[K], s)


def extend_j12(N, J, F_ret, K_ext, mu32, D32):
    """Low-RAM tiled local extension for J[12] with in-place Z[12] reuse and on-the-fly B[12] tiles."""
    c_max = len(F_ret) - 1
    D16 = np.int16(int(D32))
    b = K_ext - 10
    flip_top = flip(K - b)
    tmp = np.empty(P[K_ext - b], np.int16)
    cache = {}
    jtop = J.pop(K)
    cache[K, 0] = jtop.reshape(-1, 16).T.copy()
    Z = {K: jtop}
    del jtop
    f_cache = {}
    data = {}
    for k in range(K + 1, K_ext + 1):
        terms = []
        splits = [(c, 0) for c in range(max(1, k - K), min(c_max, k - 3) + 1)]
        for c in range(1, c_max + 1):
            for t in (1, 2):
                w = k - c - t
                if allow_interior_w(k, w) and t < len(F_ret[c]):
                    splits.append((c, t))
        for c, t in splits:
            d = max(0, b - c)
            w = k - c - t
            f = F_ret[c][t]
            if (c, t) not in f_cache:
                f_cache[c, t] = f.reshape(P[c] // 2, P[t]).T.copy()
            f_T = f_cache[c, t]
            if w == 12 and t > 0:
                bmin = -w * int(mu32)
                bmax = int(N[w].max()) * int(D32) - w * int(mu32)
                assert -32768 <= bmin + int(f.min()) <= bmax + int(f.max()) <= 32767
                nw_v = N[w].reshape(P[d], -1, P[2 - t])
                terms.append((c, t, d, w, None, nw_v, f_T))
            else:
                if (w, t) not in cache:
                    src = (
                        J[w]
                        if t == 0
                        else (N[w].astype(np.int16) * D16 - np.int16(w * int(mu32)))
                    )
                    if t == 2:
                        cache[w, t] = src.reshape(1, -1)
                    else:
                        cache[w, t] = src.reshape(-1, P[2 - t]).T.copy()
                    del src
                a = cache[w, t].reshape(P[2 - t], P[d], -1).transpose(1, 0, 2)
                assert (
                    -32768
                    <= int(a.min()) + int(f.min())
                    <= int(a.max()) + int(f.max())
                    <= 32767
                )
                terms.append((c, t, d, w, a, None, f_T))
        data[k] = terms

    pb_h = P[b - 1]
    ztop_v = Z[K].reshape(P[b], -1)
    fmask_b = (P[b] - 1) // 3
    z_bufs = {k: np.empty(P[k - b], np.int16) for k in range(K + 1, K_ext + 1)}

    group_sz = min(pb_h, 64)
    n_hi = (2 * pb_h) // group_sz
    b_memo = {}

    for q_low in range(group_sz):
        b_memo.clear()
        for q_hi in range(n_hi):
            q_idx = q_hi * group_sz + q_low
            q = q_idx if q_idx < pb_h else q_idx + pb_h
            prev = None
            for k in reversed(range(K + 1, K_ext + 1)):
                z = z_bufs[k]
                for i_t, (c, t, d, w, a, nw_v, f_T) in enumerate(data[k]):
                    m = P[max(0, c - b)]
                    l = (q_idx // P[d]) * m
                    v = (tmp[: z.size] if i_t else z).reshape(P[2 - t], P[t], m, -1)
                    if a is not None:
                        aslice = a[q & (P[d] - 1)]
                    else:
                        qd = q & (P[d] - 1)
                        key = (w, t, d, qd)
                        aslice = b_memo.get(key)
                        if aslice is None:
                            raw = nw_v[qd]
                            bw_off = np.int16(w * int(mu32))
                            if t == 2:
                                aslice = (
                                    raw.reshape(1, -1).astype(np.int16) * D16 - bw_off
                                )
                            else:
                                aslice = (
                                    np.ascontiguousarray(raw.T, dtype=np.int16) * D16
                                    - bw_off
                                )
                            if P[d] <= group_sz:
                                b_memo[key] = aslice
                    np.add(
                        aslice[:, None, None, :],
                        f_T[:, l : l + m][None, :, :, None],
                        out=v,
                    )
                    if i_t:
                        np.maximum(z, tmp[: z.size], out=z)
                w_v = z.reshape(4, 4, -1)
                if k < K_ext:
                    np.maximum(w_v, prev.reshape(4, -1, 4).transpose(2, 0, 1), out=w_v)
                prev = (
                    (w_v[:, 0].astype(np.int32) + w_v[:, 1] + w_v[:, 2] + w_v[:, 3])
                    >> 2
                ).astype(np.int16)
            u = ztop_v[q]
            np.maximum(u, prev.T.ravel(), out=u)
            ztop_v[q ^ fmask_b] = u[flip_top]

    b_memo.clear()
    audit_extension(N, J, cache[K, 0], F_ret, Z, K_ext, mu32, D32)
    del cache, f_cache, data, tmp, z_bufs
    gc.collect()
    for k in reversed(range(1, K)):
        Z[k] = np.maximum(J[k], drop_i16(Z[k + 1].reshape(-1, 4), 1).ravel())
    return Z


def build_local(N, mu32, D32, schedule):
    # Exact bit-for-bit scalar audit of closed_gap_half (incl. ML1 + ML3) on K_gap=7
    J_sm = {
        k: (N[k].astype(np.int32) * int(D32) - k * int(mu32)).astype(np.int16)
        for k in range(1, 8)
    }
    F_r1, F_s1 = closed_gap_half(N, J_sm, None, 7, 6, 5, mu32, D32)
    audit_closed_gap(N, J_sm, None, F_r1, 7, 6, 5, mu32, D32)
    F_s1_copy = [None if x is None else [a.copy() for a in x] for x in F_s1]
    F_r2, _ = closed_gap_half(N, J_sm, F_s1, 7, 6, 5, mu32, D32)
    audit_closed_gap(N, J_sm, F_s1_copy, F_r2, 7, 6, 5, mu32, D32)
    del J_sm, F_r1, F_s1, F_s1_copy, F_r2
    log("audit_closed_gap (ML1+ML3) K_gap=7 ok")

    J = {}
    for k in range(K, 0, -1):
        z = (N[k].astype(np.int32) * int(D32) - k * int(mu32)).astype(np.int16)
        if k < K:
            v = drop_i16(J[k + 1].reshape(-1, 4), 1).ravel()
            z = v if k < 5 else np.maximum(z, v)
        J[k] = z
    F_prev = None
    c_max = K - 2
    for K_ext in schedule:
        F_ret, F_save = closed_gap_half(N, J, F_prev, K, K - 1, c_max, mu32, D32)
        del F_prev
        gc.collect()
        F_prev = F_save
        J = extend_j12(N, J, F_ret, K_ext, mu32, D32)
        del F_ret
        gc.collect()
        log(
            "J",
            K,
            "K=",
            K_ext,
            "J4=",
            int(J[4].sum()) // P[4],
            "max6=",
            int(J[6].max()),
            "rss=",
            resource.getrusage(0).ru_maxrss,
        )
    del F_prev
    gc.collect()
    return J


# ==================== KLEIN-4 PACKED WIDTH-14 (7, 7) BELLMAN OPERATOR ====================


def make_sym_helpers(A, col_chunk):
    NH = P[A] // 2
    N1 = P[A - 1]
    FM = (P[A] - 1) // 3
    fA1 = flip(A - 1)
    c_dig = 0
    while P[c_dig] < col_chunk:
        c_dig += 1
    assert P[c_dig] == col_chunk
    fc = flip(c_dig)
    rr, cc = np.ogrid[:col_chunk, :col_chunk]
    tri_le = rr <= cc
    tri_ge = rr >= cc
    cA = np.empty((NH, col_chunk), np.int16)
    cB = np.empty((NH, col_chunk), np.int16)
    return (NH, N1, FM, fA1, fc, tri_le, tri_ge, cA, cB)


def extract_block(M, A, r0, col_chunk, helpers, out=None):
    """Extract (P[A], col_chunk) slice of full H[:, r0:r0+col_chunk] from Klein-4 packed (NH+1, NH) table M."""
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

    if out is None:
        out = np.empty((P[A], col_chunk), np.int16)
    if not r_odd:
        out[0:N1] = cA[:N1]
        out[2 * N1 : 3 * N1] = cA[N1:]
        out[N1 : 2 * N1] = cB[:N1][fA1]
        out[3 * N1 : 4 * N1] = cB[N1:][fA1]
    else:
        out[0:N1] = cB[:N1][:, fc]
        out[2 * N1 : 3 * N1] = cB[N1:][:, fc]
        out[N1 : 2 * N1] = cA[:N1][fA1][:, fc]
        out[3 * N1 : 4 * N1] = cA[N1:][fA1][:, fc]
    return out


def offer_block(T, A, r0, col_chunk, av, helpers):
    """Fold (NH, col_chunk) averaged left-decision block av into Klein-4 packed (NH+1, NH) table T."""
    NH, N1, FM, fA1, fc, tri_le, tri_ge, cA, cB = helpers
    y0 = r0 >> (2 * (A - 1))
    r_odd = y0 & 1
    if not r_odd:
        j0 = (y0 // 2) * N1 + (r0 & (N1 - 1))
        j1 = j0 + col_chunk
        av_j = av
        if j0 > 0:
            np.maximum(T[:j0, j0:j1], av_j[:j0], out=T[:j0, j0:j1])
        if j1 < NH:
            np.maximum(T[j0:j1, j1:], av_j[j1:].T, out=T[j0:j1, j1:])
        d = np.maximum(av_j[j0:j1], av_j[j0:j1].T)
        blk = T[j0:j1, j0:j1]
        T[j0:j1, j0:j1] = np.where(tri_le, np.maximum(blk, d), blk)
    else:
        rf = (r0 ^ FM) & ~(col_chunk - 1)
        j0 = ((rf >> (2 * (A - 1))) // 2) * N1 + (rf & (N1 - 1))
        j1 = j0 + col_chunk
        av_j = av[:, fc]
        if j0 > 0:
            np.maximum(
                T[j0 + 1 : j1 + 1, :j0], av_j[:j0].T, out=T[j0 + 1 : j1 + 1, :j0]
            )
        if j1 < NH:
            np.maximum(T[j1 + 1 :, j0:j1], av_j[j1:], out=T[j1 + 1 :, j0:j1])
        d = np.maximum(av_j[j0:j1], av_j[j0:j1].T)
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
        out[i0:i1, i0:] = np.clip(hLA + hRA - h0A, -22000, 17500).astype(np.int16)
        del h0A, hLA, hRA
        h0B = np.repeat(np.repeat(H6[r0 + 1 : r1 + 1, :r1], 4, axis=0), 4, axis=1).astype(
            np.int32
        )
        hLB = np.repeat(H13_O[:i1, r0:r1].T, 4, axis=0).astype(np.int32)
        hRB = np.repeat(H13_O[i0:i1, :r1], 4, axis=1).astype(np.int32)
        vB = np.clip(hLB + hRB - h0B, -22000, 17500).astype(np.int16)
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


def refill_even(H, A):
    """Low-RAM refill of U[a, b] from Klein-4 packed (A, A) table H."""
    U = {}
    NA = P[A]
    NH = NA // 2
    N1 = P[A - 1]
    col_chunk = min(P[A - 1], 256)
    helpers = make_sym_helpers(A, col_chunk)
    hblk = np.empty((NA, col_chunk), np.int16)

    U_AA2_half = np.empty((NH, P[A - 2]), np.int16) if A >= 7 else None
    U_AA2 = None if A >= 7 else np.empty((NA, P[A - 2]), np.int16)
    U_A1A1 = np.empty((P[A - 1], P[A - 1]), np.int16)
    U_AA1 = np.empty((NA, P[A - 1]), np.int16) if A <= 6 else None

    for r0 in range(0, NA, col_chunk):
        extract_block(H, A, r0, col_chunk, helpers, out=hblk)
        u76 = drop_i16(hblk, 1)
        if U_AA1 is not None:
            U_AA1[:, r0 // 4 : (r0 + col_chunk) // 4] = u76
        u75 = drop_i16(u76, 1)
        c0, c1 = r0 // 16, (r0 + col_chunk) // 16
        if A >= 7:
            U_AA2_half[:N1, c0:c1] = u75[:N1]
            U_AA2_half[N1:, c0:c1] = u75[2 * N1 : 3 * N1]
        else:
            U_AA2[:, c0:c1] = u75
        U_A1A1[:, r0 // 4 : (r0 + col_chunk) // 4] = drop_i16(u76, 0)
        del u76, u75
    del hblk, helpers

    np.maximum(U_A1A1, U_A1A1.T, out=U_A1A1)
    U[A - 1, A - 1] = U_A1A1
    if A <= 6:
        U[A, A - 1] = U_AA1
        U[A - 1, A] = U_AA1.T
        U[A, A - 2] = U_AA2
        U[A - 2, A] = U_AA2.T
    else:
        U["75_half"] = U_AA2_half
        u74_h = drop_i16(U_AA2_half, 1)
        U["74_half"] = u74_h
        u65_h = drop_i16(U_AA2_half, 0)
        u65 = np.empty((P[A - 1], P[A - 2]), np.int16)
        f5 = flip(A - 2)
        n5 = P[A - 2]
        u65[:n5] = u65_h[:n5]
        u65[2 * n5 : 3 * n5] = u65_h[n5:]
        u65[n5 : 2 * n5] = u65_h[:n5][f5][:, f5]
        u65[3 * n5 : 4 * n5] = u65_h[n5:][f5][:, f5]
        del u65_h
        np.maximum(u65, drop_i16(U[A - 1, A - 1], 1), out=u65)
        U[A - 1, A - 2] = u65
        U[A - 2, A - 1] = u65.T
        u73_h = drop_i16(u74_h, 1)
        u73 = np.empty((NA, P[A - 4]), np.int16)
        f6, f3 = flip(A - 1), flip(A - 4)
        u73[:N1] = u73_h[:N1]
        u73[2 * N1 : 3 * N1] = u73_h[N1:]
        u73[N1 : 2 * N1] = u73_h[:N1][f6][:, f3]
        u73[3 * N1 : 4 * N1] = u73_h[N1:][f6][:, f3]
        del u73_h
        U[A, A - 4] = u73
        U[A - 4, A] = u73.T
        u64_h = drop_i16(u74_h, 0)
        u64 = np.empty((P[A - 1], P[A - 3]), np.int16)
        f4 = flip(A - 3)
        u64[:n5] = u64_h[:n5]
        u64[2 * n5 : 3 * n5] = u64_h[n5:]
        u64[n5 : 2 * n5] = u64_h[:n5][f5][:, f4]
        u64[3 * n5 : 4 * n5] = u64_h[n5:][f5][:, f4]
        del u64_h
        np.maximum(u64, drop_i16(U[A - 1, A - 2], 1), out=u64)
        U[A - 1, A - 3] = u64
        U[A - 3, A - 1] = u64.T
        u55 = drop_i16(U[A - 1, A - 2], 0)
        np.maximum(u55, u55.T, out=u55)
        U[A - 2, A - 2] = u55

    start_m = (2 * A - 4) if A >= 7 else (2 * A - 2)
    for m in reversed(range(start_m)):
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
                    U[b, a] = v.T
    return U


def get_uhalf_cols_T(uh, A, b_small, r0, col_chunk):
    N1 = P[A - 1]
    y0 = r0 >> (2 * (A - 1))
    if y0 % 2 == 0:
        j0 = (y0 // 2) * N1 + (r0 & (N1 - 1))
        return uh[j0 : j0 + col_chunk].T
    FM = (P[A] - 1) // 3
    rf = (r0 ^ FM) & ~(col_chunk - 1)
    j0 = ((rf >> (2 * (A - 1))) // 2) * N1 + (rf & (N1 - 1))
    c_dig = 0
    while P[c_dig] < col_chunk:
        c_dig += 1
    return uh[j0 : j0 + col_chunk][flip(c_dig)][:, flip(b_small)].T


def gaps_even_top_half(H, U, A, mu32, D32, N, C_req, r_max):
    """Exact int16 XOR-half returning gaps with Outer ML1 (N[5] at j=6) and 1-pass acyclic skip-y[0]."""
    a = A + 1
    C = min(C_req, a - 3)
    max_forget = A
    r_cap = min(max_forget, r_max)
    d_i, m_i = int(D32), int(mu32)
    neg_mu16 = np.int16(-m_i)
    n5_32 = N[5].astype(np.int32) * d_i + d_i - 7 * m_i
    n5_min, n5_max = int(n5_32.min()), int(n5_32.max())
    assert -32768 <= n5_min <= n5_max <= 32767
    n5_bonus = n5_32.astype(np.int16)
    del n5_32

    G = {0: U[0, A].copy()}
    for c in range(1, C + 1):
        G[c] = np.empty((P[c] // 2, P[A]), np.int16)
    Qt = {}
    for c in range(1, C + 1):
        for t in (1, 2):
            if c + t + 5 <= a and t <= min(max_forget - c, r_max):
                Qt[c, t] = np.empty(((P[c] // 2) * P[t], P[A]), np.int16)

    gchunk = 64 if A == 7 else min(P[A - 1], 256)
    if gchunk > P[A - 1]:
        gchunk = P[A - 1]
    helpers = make_sym_helpers(A, gchunk)
    Hchunk = np.empty((P[A], gchunk), np.int16)

    for r0 in range(0, P[A], gchunk):
        r1 = r0 + gchunk
        extract_block(H, A, r0, gchunk, helpers, out=Hchunk)
        U_A1A_chunk = drop_i16(Hchunk, 0)
        U_A2A_chunk = (
            get_uhalf_cols_T(U["75_half"], A, A - 2, r0, gchunk)
            if A >= 7
            else U[A - 2, A][:, r0:r1]
        )
        U_A3A_chunk = (
            get_uhalf_cols_T(U["74_half"], A, A - 3, r0, gchunk)
            if A >= 7
            else U[A - 3, A][:, r0:r1]
        )

        def u_src(ct):
            if ct == A:
                return Hchunk
            if ct == A - 1:
                return U_A1A_chunk
            if ct == A - 2:
                return U_A2A_chunk
            if ct == A - 3:
                return U_A3A_chunk
            return U[ct, A][:, r0:r1]

        layers = {}
        for t in range(r_cap + 1):
            layers[t] = u_src(t).reshape(1, P[t], gchunk).copy()

        for c in range(1, C + 1):
            r_c = min(max_forget - c, r_max)
            pc_h = P[c] // 2
            pc1_h = P[c - 1] // 2 if c >= 2 else 1
            pt = P[r_c]
            l_top = layers[r_c]
            assert -32768 <= int(l_top.min()) - m_i
            z = np.repeat(l_top + neg_mu16, 2 if c == 1 else 4, axis=0)
            ct = c + r_c
            uf_h = u_src(ct).reshape(4, -1, gchunk)[::2].reshape(pc_h, pt, gchunk)
            np.maximum(z, uf_h, out=z)
            if c == 1:
                for j in range(1, r_c + 1):
                    src_l = layers[r_c - j][0]
                    view = z.reshape(2, P[j - 1], 4, P[r_c - j], gchunk)
                    if j < 6:
                        bonus = d_i - (j + 1) * m_i
                        assert (
                            -32768
                            <= int(src_l.min()) + bonus
                            <= int(src_l.max()) + bonus
                            <= 32767
                        )
                        cand = (src_l + np.int16(bonus))[None, :, :]
                    else:
                        assert j == 6
                        assert (
                            -32768
                            <= int(src_l.min()) + n5_min
                            <= int(src_l.max()) + n5_max
                            <= 32767
                        )
                        cand = src_l[None, :, :] + n5_bonus[:, None, None]
                    for op, cl in EVEN_PAIRS:
                        q = view[op // 2, :, cl]
                        np.maximum(q, cand, out=q)
            else:
                for j in range(1, r_c + 1):
                    bonus = d_i - (j + 1) * m_i
                    src_l = layers[r_c - j]
                    assert (
                        -32768
                        <= int(src_l.min()) + bonus
                        <= int(src_l.max()) + bonus
                        <= 32767
                    )
                    view = z.reshape(pc1_h, 4, P[j - 1], 4, P[r_c - j], gchunk)
                    cand = src_l + np.int16(bonus)
                    for op, cl in PAIRS:
                        q = view[:, op, :, cl]
                        np.maximum(q, cand[:, None, :, :], out=q)
            next_layers = {r_c: z}
            cur = z
            for t in reversed(range(r_c)):
                zv = cur.reshape(pc_h, P[t], 4, gchunk)
                cur = (
                    (
                        zv[:, :, 0].astype(np.int32)
                        + zv[:, :, 1]
                        + zv[:, :, 2]
                        + zv[:, :, 3]
                    )
                    >> 2
                ).astype(np.int16)
                next_layers[t] = cur
            if r_c >= 1:
                q_prev = next_layers[r_c - 1]
                assert -32768 <= int(q_prev.min()) - m_i
                zv_s = z.reshape(pc_h, 4, P[r_c - 1], gchunk)
                np.maximum(zv_s, (q_prev + neg_mu16)[:, None, :, :], out=zv_s)
                next_layers = {r_c: z}
                cur = z
                for t in reversed(range(r_c)):
                    zv = cur.reshape(pc_h, P[t], 4, gchunk)
                    cur = (
                        (
                            zv[:, :, 0].astype(np.int32)
                            + zv[:, :, 1]
                            + zv[:, :, 2]
                            + zv[:, :, 3]
                        )
                        >> 2
                    ).astype(np.int16)
                    next_layers[t] = cur
            G[c][:, r0:r1] = cur[:, 0, :]
            for t in (1, 2):
                if (c, t) in Qt:
                    Qt[c, t][:, r0:r1] = next_layers[t].reshape(pc_h * P[t], gchunk)
            layers = next_layers
        del U_A1A_chunk, U_A2A_chunk, U_A3A_chunk, layers
    del Hchunk, helpers
    return G, Qt


def sweep_even_ultralite(H, A, mu32, D32, N, J, C_req=5, r_max=6, j_cap=4, grow=False):
    """Klein-4 packed even-width (A, A) two-ended Bellman operator."""
    a = A + 1
    C = min(C_req, a - 3)
    d_i, m_i = int(D32), int(mu32)
    hmin, hmax = int(H.min()), int(H.max())
    j_lim = min(A, j_cap)
    assert H.dtype == np.int16 and H.shape == (P[A] // 2 + 1, P[A] // 2)
    assert -22000 <= hmin <= hmax <= 18000
    assert -32768 <= hmin - m_i
    assert -32768 <= hmin + d_i - (j_lim + 1) * m_i
    assert hmax + d_i - 2 * m_i <= 32767

    U = refill_even(H, A)
    G, Qt = gaps_even_top_half(H, U, A, mu32, D32, N, C, r_max)

    if A >= 7:
        for k_u in list(U.keys()):
            if isinstance(k_u, tuple):
                ua, ub = k_u
                keep = (
                    (ua == A)
                    or (ub == A and ua <= a - 5)
                    or (ub == A - 1 and A - j_lim + 1 <= ua <= A - 1)
                )
                if not keep:
                    del U[k_u]

    for c in range(C + 1):
        j = J[a - c]
        assert (
            -32768
            <= int(G[c].min()) + int(j.min())
            <= int(G[c].max()) + int(j.max())
            <= 32767
        )
    B = {
        k: (N[k].astype(np.int32) * d_i - k * m_i).astype(np.int16)
        for k in range(5, a)
    }
    for k in range(5, a):
        assert (
            -32768
            <= int(B[k].min()) + int(U[a - k, A].min())
            <= int(B[k].max()) + int(U[a - k, A].max())
            <= 32767
        )
    for (c, tlen), qarr in Qt.items():
        k = a - c - tlen
        assert (
            -32768
            <= int(B[k].min()) + int(qarr.min())
            <= int(B[k].max()) + int(qarr.max())
            <= 32767
        )

    gc.collect()
    NA = P[A]
    NH = NA // 2
    N1 = P[A - 1]
    T = np.empty((2 * NA, NA), np.int16) if grow else np.full_like(H, np.int16(-32768))
    col_chunk = min(N1, 256)
    row_chunk = min(P[A - 2], 1024)
    helpers = make_sym_helpers(A, col_chunk)
    neg_mu = np.int16(-m_i)

    Hblk = np.empty((NA, col_chunk), np.int16)
    U_AA1_blk = np.empty((NA, col_chunk), np.int16) if A >= 7 else None
    u_j1_blk = np.empty((NA, col_chunk), np.int16) if A >= 7 else None
    u_j2_blk = np.empty((NA, col_chunk), np.int16) if A >= 7 else None
    t_buf = np.empty((row_chunk, col_chunk), np.int16)
    tmp_buf = np.empty((row_chunk, col_chunk), np.int16)
    s32 = None if grow else np.empty((row_chunk // 4, col_chunk), np.int32)
    av_buf = None if grow else np.empty((NH, col_chunk), np.int16)
    f6 = flip(A - 1) if A >= 7 else None
    fc3 = helpers[4] if A >= 7 else None

    for r1_off in range(0, N1, col_chunk):
        r1_end = r1_off + col_chunk
        if A <= 6:
            u_j0 = U[A, A - 1][:, r1_off:r1_end].copy()
        else:
            q_step = col_chunk // 4
            for q in range(4):
                extract_block(
                    H, A, 4 * r1_off + q * col_chunk, col_chunk, helpers, out=Hblk
                )
                U_AA1_blk[:, q * q_step : (q + 1) * q_step] = drop_i16(Hblk, 1)
            u_j0 = U_AA1_blk
            r2_off = r1_off & (P[A - 2] - 1)
            uh5 = U["75_half"]
            u_j1_blk[:N1] = uh5[:N1, r2_off : r2_off + col_chunk]
            u_j1_blk[2 * N1 : 3 * N1] = uh5[N1:, r2_off : r2_off + col_chunk]
            r2_fl = (r2_off ^ ((P[A - 2] - 1) // 3)) & ~(col_chunk - 1)
            u_j1_blk[N1 : 2 * N1] = uh5[:N1, r2_fl : r2_fl + col_chunk][f6][:, fc3]
            u_j1_blk[3 * N1 : 4 * N1] = uh5[N1:, r2_fl : r2_fl + col_chunk][f6][:, fc3]
            r3_off = r1_off & (P[A - 3] - 1)
            uh4 = U["74_half"]
            u_j2_blk[:N1] = uh4[:N1, r3_off : r3_off + col_chunk]
            u_j2_blk[2 * N1 : 3 * N1] = uh4[N1:, r3_off : r3_off + col_chunk]
            r3_fl = (r3_off ^ ((P[A - 3] - 1) // 3)) & ~(col_chunk - 1)
            u_j2_blk[N1 : 2 * N1] = uh4[:N1, r3_fl : r3_fl + col_chunk][f6][:, fc3]
            u_j2_blk[3 * N1 : 4 * N1] = uh4[N1:, r3_fl : r3_fl + col_chunk][f6][:, fc3]

        ur_slices = [
            (
                j,
                A - j,
                np.int16(d_i - (j + 2) * m_i),
                U[A - j, A - 1][:, r1_off:r1_end].copy(),
            )
            for j in range(1, j_lim)
        ]

        for y0 in range(4):
            r0 = y0 * N1 + r1_off
            r1 = r0 + col_chunk
            extract_block(H, A, r0, col_chunk, helpers, out=Hblk)

            for x in (0, 2):
                xh = x // 2
                l_off = x * NA
                h_x = Hblk[x * N1 : (x + 1) * N1] + neg_mu
                g0_sl = G[0][:, r0:r1].copy()
                gc_list = [
                    G[c][xh * P[c - 1] : (xh + 1) * P[c - 1], r0:r1].copy()
                    for c in range(1, C + 1)
                ]
                qt_list = [
                    (
                        c,
                        tlen,
                        a - c - tlen,
                        qarr[
                            xh * P[c - 1] * P[tlen] : (xh + 1) * P[c - 1] * P[tlen],
                            r0:r1,
                        ]
                        .reshape(P[c - 1], P[tlen], col_chunk)
                        .copy(),
                    )
                    for (c, tlen), qarr in Qt.items()
                ]
                uk_list = [
                    (
                        k,
                        B[k][x * P[k - 1] : (x + 1) * P[k - 1]],
                        U[a - k, A][:, r0:r1].copy(),
                    )
                    for k in range(5, a)
                ]

                for i0 in range(0, NA, row_chunk):
                    i1 = i0 + row_chunk
                    np.add(Hblk[i0:i1], neg_mu, out=t_buf)

                    # 1. Arbitrary interior deletion L[pos] (pos = 1..a-1)
                    for pos in range(1, a):
                        unit = P[a - pos]
                        suf = P[A - pos]
                        if unit <= row_chunk:
                            tv = t_buf.reshape(row_chunk // unit, 4, suf, col_chunk)
                            np.maximum(
                                tv,
                                h_x.reshape(P[pos - 1], suf, col_chunk)[
                                    i0 // unit : i1 // unit, None, :, :
                                ],
                                out=tv,
                            )
                        else:
                            pre_idx = i0 // unit
                            off = i0 % suf
                            np.maximum(
                                t_buf,
                                h_x[pre_idx * suf + off : pre_idx * suf + off + row_chunk],
                                out=t_buf,
                            )

                    # 2a. Deep extreme pairing L[0]-R[j] (j = 0..j_lim-1)
                    for j in range(j_lim):
                        b_rem = A - 1 - j
                        bonus = np.int16(d_i - (j + 2) * m_i)
                        rem_sz = P[b_rem]
                        if rem_sz >= col_chunk:
                            yj = (r0 >> (2 * b_rem)) & 3
                            if pair[x, yj]:
                                if j == 0:
                                    src = u_j0[i0:i1]
                                elif j == 1 and A >= 7:
                                    src = u_j1_blk[i0:i1]
                                elif j == 2 and A >= 7:
                                    src = u_j2_blk[i0:i1]
                                else:
                                    off = r0 & (rem_sz - 1)
                                    src = U[A, b_rem][i0:i1, off : off + col_chunk]
                                np.add(src, bonus, out=tmp_buf)
                                np.maximum(t_buf, tmp_buf, out=t_buf)
                        else:
                            n_sk = col_chunk // (4 * rem_sz)
                            tv = t_buf.reshape(row_chunk, n_sk, 4, rem_sz)
                            cand = U[A, b_rem][i0:i1] + bonus
                            for yj in range(4):
                                if pair[x, yj]:
                                    np.maximum(
                                        tv[:, :, yj, :],
                                        cand[:, None, :],
                                        out=tv[:, :, yj, :],
                                    )

                    # 2b. Dual-side deep extreme pairing R[0]-L[j] (j = 1..j_lim-1)
                    for j, a_rem, bonus, ur_sl in ur_slices:
                        rem_sz = P[a_rem]
                        unit = 4 * rem_sz
                        if unit <= row_chunk:
                            tv = t_buf.reshape(row_chunk // unit, 4, rem_sz, col_chunk)
                            cand = ur_sl + bonus
                            for lj in range(4):
                                if pair[y0, lj]:
                                    np.maximum(
                                        tv[:, lj, :, :],
                                        cand[None, :, :],
                                        out=tv[:, lj, :, :],
                                    )
                        else:
                            lj = (i0 // rem_sz) & 3
                            if pair[y0, lj]:
                                off = i0 & (rem_sz - 1)
                                np.add(ur_sl[off : off + row_chunk], bonus, out=tmp_buf)
                                np.maximum(t_buf, tmp_buf, out=t_buf)

                    # 3. Local stopped fold on L (c = 0..C)
                    np.add(J[a][l_off + i0 : l_off + i1, None], g0_sl, out=tmp_buf)
                    np.maximum(t_buf, tmp_buf, out=t_buf)
                    for c, gc_a in enumerate(gc_list, 1):
                        sz = P[a - c]
                        if sz <= row_chunk:
                            tv = t_buf.reshape(-1, sz, col_chunk)
                            bv = tmp_buf.reshape(-1, sz, col_chunk)
                            np.add(
                                gc_a[i0 // sz : i1 // sz, None, :],
                                J[a - c][None, :, None],
                                out=bv,
                            )
                            np.maximum(tv, bv, out=tv)
                        else:
                            np.add(
                                gc_a[i0 // sz : i0 // sz + 1],
                                J[a - c][i0 % sz : i0 % sz + row_chunk, None],
                                out=tmp_buf,
                            )
                            np.maximum(t_buf, tmp_buf, out=t_buf)

                    # 4. Direct prefix fold on L (k = 5..a-1)
                    for k, bk, uk in uk_list:
                        sz = P[a - k]
                        if sz <= row_chunk:
                            tv = t_buf.reshape(-1, sz, col_chunk)
                            bv = tmp_buf.reshape(-1, sz, col_chunk)
                            np.add(
                                bk[i0 // sz : i1 // sz, None, None],
                                uk[None, :, :],
                                out=bv,
                            )
                            np.maximum(tv, bv, out=tv)
                        else:
                            np.add(
                                bk[i0 // sz],
                                uk[i0 % sz : i0 % sz + row_chunk],
                                out=tmp_buf,
                            )
                            np.maximum(t_buf, tmp_buf, out=t_buf)

                    # 5. Interior direct fold on L
                    for c, tlen, k, qs in qt_list:
                        pk = P[k]
                        pt = P[tlen]
                        unit = pk * pt
                        if unit <= row_chunk:
                            tv = t_buf.reshape(-1, pk, pt, col_chunk)
                            bv = tmp_buf.reshape(-1, pk, pt, col_chunk)
                            np.add(
                                B[k][None, :, None, None],
                                qs[i0 // unit : i1 // unit, None, :, :],
                                out=bv,
                            )
                            np.maximum(tv, bv, out=tv)
                        else:
                            xc_i = i0 // unit
                            rem = i0 % unit
                            v0 = rem // pt
                            n_v = row_chunk // pt
                            tv = t_buf.reshape(n_v, pt, col_chunk)
                            bv = tmp_buf.reshape(n_v, pt, col_chunk)
                            np.add(
                                B[k][v0 : v0 + n_v, None, None],
                                qs[xc_i : xc_i + 1],
                                out=bv,
                            )
                            np.maximum(tv, bv, out=tv)

                    if grow:
                        T[xh * NA + i0 : xh * NA + i1, r0:r1] = t_buf
                    else:
                        tv4 = t_buf.reshape(-1, 4, col_chunk)
                        s32[:] = tv4[:, 0]
                        s32 += tv4[:, 1]
                        s32 += tv4[:, 2]
                        s32 += tv4[:, 3]
                        s32 >>= 2
                        av_buf[xh * N1 + i0 // 4 : xh * N1 + i1 // 4] = s32

            if not grow:
                offer_block(T, A, r0, col_chunk, av_buf, helpers)

    del (
        U,
        G,
        Qt,
        B,
        Hblk,
        U_AA1_blk,
        u_j1_blk,
        u_j2_blk,
        t_buf,
        tmp_buf,
        s32,
        av_buf,
        helpers,
    )
    return T


def scalar_audit_even(N, J, mu32, D32, C_req=5, r_max=6, j_cap=4):
    """Bit-for-bit scalar audit of sweep_even_ultralite at A=3 (all 4^6) and A=5 (64 random)."""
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

    for A, full_enum in [(3, True), (5, False)]:
        a_dec = A + 1
        C = min(C_req, a_dec - 3)
        NH, N1, FM = P[A] // 2, P[A - 1], (P[A] - 1) // 3
        H = (
            ((np.arange((NH + 1) * NH) * 7043 % 12001) - 6000)
            .astype(np.int16)
            .reshape(NH + 1, NH)
        )

        def lookup(M, l, r):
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

        T = sweep_even_ultralite(
            H, A, mu32, D32, N, J, C_req=C_req, r_max=r_max, j_cap=j_cap
        )

        @lru_cache(None)
        def U(l, r):
            if len(l) == A and len(r) == A:
                return lookup(H, l, r)
            ans = []
            if len(l) < A:
                ans.append(avg1(lambda z: U(l + z, r)))
            if len(r) < A:
                ans.append(avg1(lambda z: U(l, r + z)))
            return max(ans)

        @lru_cache(None)
        def Q0(x, y, r):
            if not x:
                return U(y, r)
            rc = min(A - len(x), r_max)
            if len(y) < rc:
                return avg1(lambda z: Q0(x, y + z, r))
            best = max(U(x + y, r), Q(x[:-1], y, r) - m)
            for j, ch in enumerate(y, 1):
                if link(x[-1], ch):
                    in_b = int(N[j - 1][code(y[: j - 1])]) * d if j >= 6 else 0
                    best = max(best, d + in_b - (j + 1) * m + Q(x[:-1], y[j:], r))
            return best

        @lru_cache(None)
        def Q(x, y, r):
            if not x:
                return U(y, r)
            rc = min(A - len(x), r_max)
            if len(y) < rc:
                return avg1(lambda z: Q(x, y + z, r))
            best = Q0(x, y, r)
            if rc >= 1:
                best = max(best, Q0(x, y[1:], r) - m)
            return best

        @lru_cache(None)
        def V(l, r):
            best = max(
                lookup(H, l[:pos] + l[pos + 1 :], r) - m for pos in range(a_dec)
            )
            for j in range(min(A, j_cap)):
                if link(l[0], r[j]):
                    best = max(best, d - (j + 2) * m + U(l[1:], r[j + 1 :]))
            for j in range(1, min(A, j_cap)):
                if link(r[0], l[j]):
                    best = max(best, d - (j + 2) * m + U(l[j + 1 :], r[1:]))
            for c in range(C + 1):
                best = max(best, int(J[a_dec - c][code(l[c:])]) + Q(l[:c], "", r))
            for k in range(5, a_dec):
                best = max(best, int(N[k][code(l[:k])]) * d - k * m + U(l[k:], r))
            for c in range(1, C + 1):
                for tlen in (1, 2):
                    k = a_dec - c - tlen
                    if k >= 5 and tlen <= min(A - c, r_max):
                        best = max(
                            best,
                            int(N[k][code(l[c : c + k])]) * d
                            - k * m
                            + Q(l[:c], l[c + k :], r),
                        )
            return best

        if full_enum:
            for s in product(letters, repeat=2 * A):
                l, r = "".join(s[:A]), "".join(s[A:])
                correct = max(avg1(lambda z: V(l + z, r)), avg1(lambda z: V(r + z, l)))
                assert lookup(T, l, r) == correct, (A, l, r, lookup(T, l, r), correct)
        else:
            rng = Random(9400 + A)
            for _ in range(64):
                l = "".join(letters[rng.getrandbits(2)] for _ in range(A))
                r = "".join(letters[rng.getrandbits(2)] for _ in range(A))
                correct = max(avg1(lambda z: V(l + z, r)), avg1(lambda z: V(r + z, l)))
                assert lookup(T, l, r) == correct, (A, l, r, lookup(T, l, r), correct)
        log("scalar_audit_even A=", A, "ok")


def controls(N):
    """Independent legality, Nussinov, multiloop (ML1+ML3), dual-side deep pairing, and deletion controls."""
    from functools import lru_cache
    from random import Random

    alphabet = "ACGU"
    legal = {"AU", "UA", "CG", "GC", "UG", "GU"}
    for x in range(4):
        for y in range(4):
            assert (
                (alphabet[x] + alphabet[y] in legal)
                == pair[x, y]
                == pair[y, x]
                == pair[x ^ 1, y ^ 1]
            )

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

    rng = Random(9413223)
    for k in range(K + 1):
        for _ in range(80):
            fold("".join(alphabet[rng.getrandbits(2)] for _ in range(k)))

    # Gap pops up to c=10, t<=11 (including ML1 internal hairpin folding for j>=6)
    for c in range(1, 11):
        for t in range(1, min(12 - c, 11) + 1):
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
            assert (c + 5) - (c - 2) > 5

    # Explicit 3-way multiloop (ML3) + ML1 + dual-side deep pairing + interior deletion in both orientations
    for reverse in (False, True):
        s_raw = "AGCU" + "CAAAG" + "GAUCG" + "CAAAG" + "ACGU" * 40 + "UGCA"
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

        live.pop(3)
        live.pop(-3)
        for j_p in range(4):
            if s[live[0]] + s[live[-1 - j_p]] in legal:
                link(live[0], live[-1 - j_p])
                del live[-1 - j_p :]
                live.pop(0)
                break
        remove(2, 5)
        remove(2, 5)  # ML3: second contiguous hairpin inside same gap!
        live.pop(2)
        for j_p in range(1, 7):
            if s[live[1]] + s[live[1 + j_p]] in legal:
                pop_ml(2, j_p)
                break
        check(s, arcs, reward)

    # 150 random 600-letter executions combining all moves (incl. ML1, ML3, dual-side deep pairs, delV)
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
                j_p = rng.randrange(4)
                if rng.getrandbits(1):
                    if s[live[0]] + s[live[-1 - j_p]] in legal:
                        link(live[0], live[-1 - j_p])
                        del live[-1 - j_p :]
                        live.pop(0)
                    else:
                        live.pop(rng.randrange(8))
                else:
                    if j_p >= 1 and s[live[-1]] + s[live[j_p]] in legal:
                        link(live[-1], live[j_p])
                        del live[: j_p + 1]
                        live.pop(-1)
                    else:
                        live.pop(rng.randrange(8))
            elif act == 1:
                live.pop(rng.randrange(8))
            else:
                c = rng.randrange(11)
                remove(c, rng.randrange(5, 13))
                if c and rng.randrange(3) == 0:
                    remove(c, rng.randrange(5, 13))  # ML3 multi-branch junction
                skips = 0
                while c and rng.randrange(5):
                    if skips < 2 and rng.randrange(4) == 0:
                        live.pop(c)
                        skips += 1
                        continue
                    j_p = rng.randrange(1, min(8, 12 - c) + 1)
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
    log("controls passed")


def main():
    N = scores(K)
    assert int(N[11].sum()) == 10143452 and int(N[12].sum()) == 46654976
    assert (np.int32(-5) >> 2) == -2
    controls(N)

    J = build_local(N, mu, D, SCHEDULE)
    del N[8:]
    J = {i: v for i, v in J.items() if i <= 8}
    gc.collect()
    log("build_local done, rss=", resource.getrusage(0).ru_maxrss)

    scalar_audit_even(N, J, mu, D, C_req=5, r_max=6, j_cap=4)
    gc.collect()

    H5 = np.zeros((P[5] // 2 + 1, P[5] // 2), np.int16)
    for _ in range(16):
        H5 = sweep_even_ultralite(H5, 5, mu, D, N, J, C_req=3, r_max=4, j_cap=4)
    H6 = lift_symH(H5, 5)
    del H5
    for _ in range(14):
        H6 = sweep_even_ultralite(H6, 6, mu, D, N, J, C_req=4, r_max=5, j_cap=4)
    H13 = sweep_even_ultralite(H6, 6, mu, D, N, J, C_req=4, r_max=5, j_cap=4, grow=True)
    H7 = lift_add_symH(H6, H13)
    del H6, H13
    gc.collect()
    log("warm-start (ADD-LIFT) done, rss=", resource.getrusage(0).ru_maxrss)

    for i in range(18):
        T = sweep_even_ultralite(H7, 7, mu, D, N, J, C_req=5, r_max=6, j_cap=4)
        m = 100000
        tot = 0
        for r0 in range(0, T.shape[0], 64):
            diff = T[r0 : r0 + 64].astype(np.int32) - H7[r0 : r0 + 64]
            m = min(m, int(diff.min()))
            tot += int(diff.sum())
        del diff
        log(
            "w14 sw",
            i + 1,
            "min=",
            m,
            "mean=",
            tot // T.size,
            "range=",
            (int(T.min()), int(T.max())),
            "rss=",
            resource.getrusage(0).ru_maxrss,
        )
        if m >= 0:
            break
        H7 = T
        del T
    else:
        raise ArithmeticError()
    log(
        "accepted sweep",
        i + 1,
        "minimum",
        m,
        "peak KiB on Linux",
        resource.getrusage(0).ru_maxrss,
    )
    print(json.dumps({"interval": [str(Fraction(int(mu), int(D))), "1/2"]}))


if __name__ == "__main__":
    main()

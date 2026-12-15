"""Uncapped-lookahead stopped folds and ultra-lite width-13 two-ended Bellman bound for uniform RNA, mrcoven94-8.
Builds on #645 (AlfredMelson), #638 (mrcoven94-7), #628 (mrcoven94-6), #604 (mrcoven94-5),
#580 (mrcoven94-4), #565 (mrcoven94-3), #471 (mrcoven94-2), #333 (mrcoven94-1),
#512 (147as001), #243 (dr-jun), and #139 (kernl).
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
mu = np.int32(1780)
K = 12
SCHEDULE = [13] * 2 + [14] * 4 + [15] * 7 + [16] * 3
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


def av4_i32(z):
    assert z.shape[-1] == 4
    return (z[..., 0] + z[..., 1] + z[..., 2] + z[..., 3]) >> 2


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


# ==================== LOCAL STOPPED FOLDS (K_gap=12, r_gap=11, skip-Y[0]) ====================


def closed_gap_half(N, J, F_prev, K_gap, r_gap, c_max, mu32, D32):
    """XOR-half F[c][t] (X[0] in {0,2} for c>=1) with uncapped r_gap=11 (c+t<=12) and skip-Y[0]."""
    F0 = []
    for t in range(r_gap + 1):
        z = N[t].astype(np.int32) * D32 - t * mu32
        if t >= 1 and t in J:
            np.maximum(z, J[t], out=z)
        F0.append(z)
    for t in reversed(range(r_gap)):
        np.maximum(F0[t], av4_i32(F0[t + 1].reshape(-1, 4)), out=F0[t])
    F0 = [pack(y) for y in F0]

    F_ret = [F0[:3]]
    F_save = [None]
    prev_layer = F0

    for c in range(1, min(c_max, K_gap - 1) + 1):
        m = min(K_gap - c, r_gap)
        pc_h = P[c] // 2
        pc1_h = P[c - 1] // 2 if c >= 2 else 1

        def eval_t_slice(t, x_sl, pc_sub):
            pt = P[t]
            if c == 1:
                z = np.broadcast_to(
                    prev_layer[t].astype(np.int32) - mu32, (pc_sub, pt)
                ).copy()
            else:
                xp_sl = slice(x_sl.start // 4, x_sl.stop // 4)
                z = (
                    np.repeat(
                        prev_layer[t].reshape(pc1_h, pt)[xp_sl], 4, axis=0
                    ).astype(np.int32)
                    - mu32
                )
            ct = c + t
            n_h = N[ct].reshape(4, -1)[::2].reshape(pc_h, pt)[x_sl]
            np.maximum(z, n_h.astype(np.int32) * D32 - ct * mu32, out=z)
            if ct in J:
                j_h = J[ct].reshape(4, -1)[::2].reshape(pc_h, pt)[x_sl]
                np.maximum(z, j_h, out=z)
            if c == 1:
                for j in range(1, t + 1):
                    u = z.reshape(pc_sub, P[j - 1], 4, P[t - j])
                    val = prev_layer[t - j].astype(np.int32) + D32 - (j + 1) * mu32
                    for op_idx in range(x_sl.start, x_sl.stop):
                        op = 2 * op_idx
                        for cl in range(4):
                            if pair[op, cl]:
                                q = u[op_idx - x_sl.start, :, cl]
                                np.maximum(q, val[None, :], out=q)
            else:
                xp_sl = slice(x_sl.start // 4, x_sl.stop // 4)
                for j in range(1, t + 1):
                    u = z.reshape(pc_sub // 4, 4, P[j - 1], 4, P[t - j])
                    val = (
                        prev_layer[t - j]
                        .reshape(pc1_h, P[t - j])[xp_sl]
                        .astype(np.int32)
                        + D32
                        - (j + 1) * mu32
                    )
                    for op, cl in PAIRS:
                        q = u[:, op, :, cl]
                        np.maximum(q, val[:, None, :], out=q)
            if (
                t >= 1
                and F_prev is not None
                and c < len(F_prev)
                and F_prev[c] is not None
                and t - 1 < len(F_prev[c])
            ):
                fp = F_prev[c][t - 1].reshape(pc_h, P[t - 1])[x_sl]
                zv = z.reshape(pc_sub, 4, P[t - 1])
                np.maximum(zv, fp[:, None, :].astype(np.int32) - mu32, out=zv)
            return z

        has_top12 = (c + m == K_gap) and (K_gap == 12)
        t_store_max = m - 1 if has_top12 else m
        Z = [eval_t_slice(t, slice(0, pc_h), pc_h) for t in range(t_store_max + 1)]
        if has_top12:
            half = pc_h // 2
            for b0 in range(2):
                xs, xe = b0 * half, (b0 + 1) * half
                zc = eval_t_slice(m, slice(xs, xe), half)
                av = av4_i32(zc.reshape(half, P[m - 1], 4))
                np.maximum(Z[m - 1][xs:xe], av, out=Z[m - 1][xs:xe])
                del zc, av
        if F_prev is not None and c < len(F_prev):
            F_prev[c] = None
        for t in reversed(range(t_store_max)):
            np.maximum(Z[t], av4_i32(Z[t + 1].reshape(pc_h, P[t], 4)), out=Z[t])
        packed = [pack(zt.ravel()) for zt in Z]
        del Z
        F_ret.append(packed[:3])
        F_save.append(packed)
        prev_layer = packed

    return F_ret, F_save


def allow_interior_w(k, w):
    if k == 13:
        return 5 <= w <= 12
    return w in (7, 9, 11, 12)


def audit_extension(N, J, J12_t, F_ret, Z, K_ext, mu32, D32):
    """Literal word recurrence audit against tiled extension on random 12-letter words."""
    from random import Random

    rng = Random(9400 + K_ext)
    c_max = len(F_ret) - 1
    d_i, m_i = int(D32), int(mu32)

    def at_full(arr, word):
        n = 0
        for x in word:
            n = 4 * n + x
        return int(arr[n])

    def at_j12(word):
        n = 0
        for x in word:
            n = 4 * n + x
        return int(J12_t[n & 15, n >> 4])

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
        if k == 12:
            best = at_j12(s)
        else:
            for c in range(max(1, k - 12), min(c_max, k - 3) + 1):
                w = k - c
                jw = at_j12(s[c:]) if w == 12 else at_full(J[w], s[c:])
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
        s = (i % 4,) + tuple(rng.getrandbits(2) for _ in range(11))
        assert extension(s) == at_full(Z[12], s)


def extend_j12(N, J, F_ret, K_ext, mu32, D32):
    """Low-RAM tiled local extension with pre-transposed f_T and q_low-reused B12 tiles."""
    c_max = len(F_ret) - 1
    D16 = np.int16(int(D32))
    b12_off = np.int16(12 * int(mu32))
    Z = {12: J[12].copy()}
    b = K_ext - 10
    flip12 = flip(12 - b)
    tmp = np.empty(P[K_ext - b], np.int16)
    cache = {}
    cache[12, 0] = J.pop(12).reshape(-1, 16).T.copy()
    data = {}
    for k in range(13, K_ext + 1):
        terms = []
        splits = [(c, 0) for c in range(max(1, k - 12), min(c_max, k - 3) + 1)]
        for c in range(1, c_max + 1):
            for t in (1, 2):
                w = k - c - t
                if allow_interior_w(k, w) and t < len(F_ret[c]):
                    splits.append((c, t))
        for c, t in splits:
            d = max(0, b - c)
            w = k - c - t
            f = F_ret[c][t]
            f_T = f.reshape(P[c] // 2, P[t]).T.copy()
            if w == 12 and t > 0:
                bmin = -12 * int(mu32)
                bmax = int(N[12].max()) * int(D32) - 12 * int(mu32)
                assert -32768 <= bmin + int(f.min()) <= bmax + int(f.max()) <= 32767
                n12_v = N[12].reshape(P[d], -1, P[2 - t])
                terms.append((c, t, d, None, n12_v, f_T))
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
                terms.append((c, t, d, a, None, f_T))
        data[k] = terms

    pb_h = P[b - 1]
    z12_v = Z[12].reshape(P[b], -1)
    fmask_b = (P[b] - 1) // 3
    z_bufs = {k: np.empty(P[k - b], np.int16) for k in range(13, K_ext + 1)}

    group_sz = min(pb_h, 64)
    n_hi = (2 * pb_h) // group_sz
    b12_memo = {}

    for q_low in range(group_sz):
        b12_memo.clear()
        for q_hi in range(n_hi):
            q_idx = q_hi * group_sz + q_low
            q = q_idx if q_idx < pb_h else q_idx + pb_h
            prev = None
            for k in reversed(range(13, K_ext + 1)):
                z = z_bufs[k]
                for i_t, (c, t, d, a, n12_v, f_T) in enumerate(data[k]):
                    m = P[max(0, c - b)]
                    l = (q_idx // P[d]) * m
                    v = (tmp[: z.size] if i_t else z).reshape(P[2 - t], P[t], m, -1)
                    if a is not None:
                        aslice = a[q & (P[d] - 1)]
                    else:
                        qd = q & (P[d] - 1)
                        key = (t, d, qd)
                        aslice = b12_memo.get(key)
                        if aslice is None:
                            raw = n12_v[qd]
                            if t == 2:
                                aslice = (
                                    raw.reshape(1, -1).astype(np.int16) * D16 - b12_off
                                )
                            else:
                                aslice = (
                                    np.ascontiguousarray(raw.T, dtype=np.int16) * D16
                                    - b12_off
                                )
                            if P[d] <= group_sz:
                                b12_memo[key] = aslice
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
            u = z12_v[q]
            np.maximum(u, prev.T.ravel(), out=u)
            z12_v[q ^ fmask_b] = u[flip12]

    b12_memo.clear()
    audit_extension(N, J, cache[12, 0], F_ret, Z, K_ext, mu32, D32)
    del cache, data, tmp, z_bufs
    gc.collect()
    for k in reversed(range(1, 12)):
        Z[k] = np.maximum(J[k], drop_i16(Z[k + 1].reshape(-1, 4), 1).ravel())
    log(
        "J12 K=",
        K_ext,
        "J4=",
        int(Z[4].sum()) // P[4],
        "max6=",
        int(Z[6].max()),
        "rss=",
        resource.getrusage(0).ru_maxrss,
    )
    return Z


def build_local(N, mu32, D32, schedule):
    J = {}
    for k in range(12, 0, -1):
        z = (N[k].astype(np.int32) * int(D32) - k * int(mu32)).astype(np.int16)
        if k < 12:
            v = drop_i16(J[k + 1].reshape(-1, 4), 1).ravel()
            z = v if k < 5 else np.maximum(z, v)
        J[k] = z
    F_prev = None
    for K_ext in schedule:
        F_ret, F_save = closed_gap_half(N, J, F_prev, 12, 11, 10, mu32, D32)
        del F_prev
        F_prev = F_save
        J = extend_j12(N, J, F_ret, K_ext, mu32, D32)
        del F_ret
    del F_prev
    gc.collect()
    return J


# ==================== ULTRA-LITE WIDTH-13 BELLMAN ====================


def expand_half(t, a, b):
    w = t.reshape(2, -1, P[b])
    z = np.empty((4, P[a - 1], P[b]), t.dtype)
    z[::2] = w
    fa1, fb = flip(a - 1), flip(b)
    for i in range(2):
        z[2 * i + 1] = w[i][fa1][:, fb]
    return z.reshape(P[a], P[b])


def refill_w13(H, w, A):
    U = {}
    for (a, b), t in H.items():
        for u, v, side in [(a - 1, b, 0), (a, b - 1, 1)]:
            if a == b and side == 0:
                continue
            cand = expand_half(drop_i16(t, side), u, v)
            if (u, v) in U:
                np.maximum(U[u, v], cand, out=U[u, v])
            else:
                U[u, v] = cand
                if u != v:
                    U[v, u] = cand.T
            if u == v:
                np.maximum(U[u, v], U[u, v].T, out=U[u, v])
    del cand
    for m in reversed(range(w - 1)):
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


def h_cols(H, a, b, r0, chunk):
    """Return full H_full[a, b][:, r0 : r0 + chunk] without expanding full H."""
    c_dig = 0
    while P[c_dig] < chunk:
        c_dig += 1
    assert P[c_dig] == chunk
    fc = flip(c_dig)
    if (a, b) in H:
        t = H[a, b]
        pa1 = P[a - 1]
        out = np.empty((P[a], chunk), np.int16)
        out[0:pa1] = t[:pa1, r0 : r0 + chunk]
        out[2 * pa1 : 3 * pa1] = t[pa1:, r0 : r0 + chunk]
        j_fl = (r0 ^ ((P[b] - 1) // 3)) & ~(chunk - 1)
        fa1 = flip(a - 1)
        out[pa1 : 2 * pa1] = t[:pa1, j_fl : j_fl + chunk][fa1][:, fc]
        out[3 * pa1 : 4 * pa1] = t[pa1:, j_fl : j_fl + chunk][fa1][:, fc]
        return out
    t = H[b, a]
    pb1 = P[b - 1]
    y0 = r0 >> (2 * (b - 1))
    if y0 % 2 == 0:
        row0 = (y0 // 2) * pb1 + (r0 & (pb1 - 1))
        return np.ascontiguousarray(t[row0 : row0 + chunk].T)
    rf = (r0 ^ ((P[b] - 1) // 3)) & ~(chunk - 1)
    row0 = ((rf >> (2 * (b - 1))) // 2) * pb1 + (rf & (pb1 - 1))
    return np.ascontiguousarray(t[row0 : row0 + chunk][fc][:, flip(a)].T)


def gaps_top_half(H, U, w, A, mu32, D32, C_req=5, r_max=5):
    """Top-only XOR-half returning gaps with gap_H (c+r_c <= a-1) and Qt."""
    G = {}
    Qt = {}
    for b in range(w - A, A + 1):
        a = w + 1 - b
        c_hi = min(a - 3, C_req)
        max_f = a - 1
        r_cap = min(max_f, r_max)
        G[0, b] = U[0, b].copy()
        G_h = {c: np.empty((P[c] // 2, P[b]), np.int16) for c in range(1, c_hi + 1)}
        Qt_h = {}
        for c in range(1, c_hi + 1):
            for t in (1, 2):
                if c + t + 5 <= a and t <= min(max_f - c, r_max):
                    Qt_h[c, t] = np.empty(((P[c] // 2) * P[t], P[b]), np.int16)

        chunk = min(P[b - 1], 256)
        while chunk > 1 and (P[max_f] // 2) * chunk > 2**20:
            chunk //= 4
        if chunk < 1:
            chunk = 1

        for r0 in range(0, P[b], chunk):
            r1 = r0 + chunk
            h_top = h_cols(H, max_f, b, r0, chunk)
            layers = {}
            for t in range(r_cap + 1):
                src = h_top if t == max_f else U[t, b][:, r0:r1]
                layers[t] = src.reshape(1, P[t], chunk).astype(np.int32)
            for c in range(1, c_hi + 1):
                r_c = min(max_f - c, r_max)
                pc_h = P[c] // 2
                pc1_h = P[c - 1] // 2 if c >= 2 else 1
                pt = P[r_c]
                z = np.repeat(layers[r_c], 2 if c == 1 else 4, axis=0) - mu32
                ct = c + r_c
                uf_src = h_top if ct == max_f else U[ct, b][:, r0:r1]
                uf_h = uf_src.reshape(4, -1, chunk)[::2].reshape(pc_h, pt, chunk)
                np.maximum(z, uf_h, out=z)
                if c == 1:
                    for j in range(1, r_c + 1):
                        view = z.reshape(2, P[j - 1], 4, P[r_c - j], chunk)
                        cand = layers[r_c - j][0] + D32 - (j + 1) * mu32
                        for op, cl in EVEN_PAIRS:
                            q = view[op // 2, :, cl]
                            np.maximum(q, cand[None, :, :], out=q)
                else:
                    for j in range(1, r_c + 1):
                        view = z.reshape(pc1_h, 4, P[j - 1], 4, P[r_c - j], chunk)
                        cand = layers[r_c - j] + D32 - (j + 1) * mu32
                        for op, cl in PAIRS:
                            q = view[:, op, :, cl]
                            np.maximum(q, cand[:, None, :, :], out=q)
                next_layers = {r_c: z}
                cur = z
                for t in reversed(range(r_c)):
                    zv = cur.reshape(pc_h, P[t], 4, chunk)
                    cur = (zv[:, :, 0] + zv[:, :, 1] + zv[:, :, 2] + zv[:, :, 3]) >> 2
                    next_layers[t] = cur
                G_h[c][:, r0:r1] = pack(cur[:, 0, :])
                for t in (1, 2):
                    if (c, t) in Qt_h:
                        Qt_h[c, t][:, r0:r1] = pack(
                            next_layers[t].reshape(pc_h * P[t], chunk)
                        )
                layers = next_layers
            del h_top, layers

        for c in range(1, c_hi + 1):
            G[c, b] = expand_half(G_h[c], c, b) if b == A else G_h[c]
        for (c, t), qh in Qt_h.items():
            Qt[c, t, b] = expand_half(qh, c + t, b) if b == A else qh
        del G_h, Qt_h
    return G, Qt


def skip_left(H, a, b, y):
    n, m = P[a - 1], P[b - 1]
    if a == b:
        h = H[b, a - 1][y // 2 * m : (y // 2 + 1) * m]
        if y % 2:
            z = np.empty((n, m), h.dtype)
            fa1, fb1 = flip(a - 1), flip(b - 1)
            for i in range(0, m, 128):
                z[:, i : i + 128] = h[fb1[i : i + 128]][:, fa1].T
            return z
        return np.ascontiguousarray(h.T)
    h = H[a - 1, b].reshape(2, n // 4, 4, m)
    z = np.empty((4, n // 4, m), h.dtype)
    z[::2] = h[:, :, y]
    fa2, fb1 = flip(a - 2), flip(b - 1)
    for i in range(0, n // 4, 128):
        z[1::2, i : i + 128] = h[:, :, y ^ 1][:, fa2[i : i + 128]][:, :, fb1]
    return z.reshape(n, m)


def sweep_ultralite(H, w, A, mu32, D32, N, J, C_req=5, r_max=5, grow=False):
    """Single-shape two-ended Bellman sweep with dual-side delV, deep pairs, interior folds, C=5."""
    assert all(
        v.dtype == np.int16 and v.shape == (P[a] // 2, P[b]) for (a, b), v in H.items()
    )
    assert all(-20000 <= int(v.min()) <= int(v.max()) <= 18000 for v in H.values())

    U = refill_w13(H, w, A)
    G, Qt = gaps_top_half(H, U, w, A, mu32, D32, C_req=C_req, r_max=r_max)

    need_U = set()
    for a in range((w + 2) // 2, A + 2 - int(grow and w % 2 == 0)):
        b = w + 1 - a
        for j in range(min(4, b)):
            need_U.add((a - 1, b - 1 - j))
        if a <= A:
            for j in range(1, min(4, a)):
                need_U.add((a - 1 - j, b - 1))
        for k in range(5, a):
            need_U.add((a - k, b))
        if a <= A:
            for k in range(5, b):
                need_U.add((a, b - k))
    U = {k: v for k, v in U.items() if k in need_U}
    gc.collect()

    for (c, b), g in G.items():
        j = J[w + 1 - b - c]
        assert (
            -32768
            <= int(g.min()) + int(j.min())
            <= int(g.max()) + int(j.max())
            <= 32767
        )
    B = {
        k: (N[k].astype(np.int32) * int(D32) - k * int(mu32)).astype(np.int16)
        for k in range(5, A + 1)
    }
    for (c, tlen, b), qarr in Qt.items():
        k = (w + 1 - b) - c - tlen
        assert (
            -32768
            <= int(B[k].min()) + int(qarr.min())
            <= int(B[k].max()) + int(qarr.max())
            <= 32767
        )
    for a in range((w + 2) // 2, A + 2 - int(grow and w % 2 == 0)):
        b = w + 1 - a
        for k in range(5, a):
            assert (
                -32768
                <= int(B[k].min()) + int(U[a - k, b].min())
                <= int(B[k].max()) + int(U[a - k, b].max())
                <= 32767
            )
        if a <= A:
            for k in range(5, b):
                assert (
                    -32768
                    <= int(B[k].min()) + int(U[a, b - k].min())
                    <= int(B[k].max()) + int(U[a, b - k].max())
                    <= 32767
                )

    out = {}
    assert grow or w % 2
    neg_mu = np.int16(-int(mu32))

    for a in range((w + 2) // 2, A + 2 - int(grow and w % 2 == 0)):
        b = w + 1 - a
        n, m = P[a - 1], P[b - 1]
        c1_hi = min(a - 3, C_req)
        c2_hi = min(b - 3, C_req)
        if grow:
            out[a, b] = np.empty((2 * n, 4 * m), np.int16)
        elif a <= A:
            out[a, b - 1] = np.empty((2 * n, m), np.int16)

        for y in range(4):
            u = skip_left(H, a, b, y)
            R = slice(y * m, (y + 1) * m)
            for x in (0, 2):
                if a == b and not grow and x == 2 and y < 2:
                    continue
                xh = x // 2
                X = slice(n * xh, n * (xh + 1))
                cols = slice(y * (m // 4), (y + 1) * (m // 4))
                h_x = u[x * P[a - 2] : (x + 1) * P[a - 2]] + neg_mu
                g0_b = G[0, b][:, R].copy()
                g_row_idx = x if b == A else xh
                g1 = [
                    G[c, b][g_row_idx * P[c - 1] : (g_row_idx + 1) * P[c - 1], R].copy()
                    for c in range(1, c1_hi + 1)
                ]
                qt1 = [
                    (
                        c,
                        tlen,
                        a - c - tlen,
                        Qt[c, tlen, b][
                            g_row_idx * P[c - 1] * P[tlen] : (g_row_idx + 1)
                            * P[c - 1]
                            * P[tlen],
                            R,
                        ]
                        .reshape(P[c - 1], P[tlen], m)
                        .copy(),
                    )
                    for c in range(1, c1_hi + 1)
                    for tlen in (1, 2)
                    if (c, tlen, b) in Qt
                ]
                uk1 = [
                    (
                        k,
                        B[k][x * P[k - 1] : (x + 1) * P[k - 1]],
                        U[a - k, b][:, R].copy(),
                    )
                    for k in range(5, a)
                ]
                if a <= A:
                    L_all = slice(x * n, (x + 1) * n)
                    g0_a_T = np.ascontiguousarray(G[0, a][:, L_all].T)
                    g2_T = [
                        np.ascontiguousarray(
                            G[c, a][y * P[c - 1] : (y + 1) * P[c - 1], L_all].T
                        )
                        for c in range(1, c2_hi + 1)
                    ]
                    qt2_T = [
                        (
                            c,
                            tlen,
                            b - c - tlen,
                            np.ascontiguousarray(
                                Qt[c, tlen, a][
                                    y * P[c - 1] * P[tlen] : (y + 1)
                                    * P[c - 1]
                                    * P[tlen],
                                    L_all,
                                ].T
                            ).reshape(n, P[c - 1], 1, P[tlen]),
                        )
                        for c in range(1, c2_hi + 1)
                        for tlen in (1, 2)
                        if (c, tlen, a) in Qt
                    ]

                chunk = min(n, max(4, 2**18 // m))
                while n % chunk != 0 or chunk % 4 != 0:
                    chunk //= 2
                tmp = np.empty((chunk, m), np.int16)
                t = np.empty_like(tmp)

                for i in range(0, n, chunk):
                    j_end = i + chunk
                    L = slice(x * n + i, x * n + j_end)

                    def offer(dest, r_arr, s_arr):
                        buf = tmp.reshape(dest.shape)
                        np.add(r_arr, s_arr, out=buf)
                        np.maximum(dest, buf, out=dest)

                    # 1. Delete L[0] (and R[0] when a <= A)
                    if a <= A:
                        np.maximum(u[i:j_end], H[a, b - 1][X][i:j_end], out=t)
                    else:
                        t[:] = u[i:j_end]
                    t += neg_mu

                    # 1b. Delete ANY interior L[pos] (pos = 1 .. a-1)
                    for pos in range(1, a):
                        unit = P[a - pos]
                        suf = P[a - 1 - pos]
                        if unit <= chunk:
                            tv = t.reshape(chunk // unit, 4, suf, m)
                            np.maximum(
                                tv,
                                h_x.reshape(P[pos - 1], suf, m)[
                                    i // unit : j_end // unit, None, :, :
                                ],
                                out=tv,
                            )
                        else:
                            pre_idx = i // unit
                            off = i % suf
                            np.maximum(
                                t,
                                h_x[pre_idx * suf + off : pre_idx * suf + off + chunk],
                                out=t,
                            )

                    # 1c. Delete ANY interior R[pos] (pos = 1 .. b-1) when a <= A
                    if a <= A:
                        h_y = (
                            H[a, b - 1][X][
                                i:j_end, y * P[b - 2] : (y + 1) * P[b - 2]
                            ]
                            + neg_mu
                        )
                        for pos in range(1, b):
                            pre_sz = P[pos - 1]
                            suf_sz = P[b - 1 - pos]
                            tv = t.reshape(chunk, pre_sz, 4, suf_sz)
                            np.maximum(
                                tv,
                                h_y.reshape(chunk, pre_sz, 1, suf_sz),
                                out=tv,
                            )

                    # 2. Pair L[0] with R[j] (j = 0 .. min(3, b-1))
                    if pair[x, y]:
                        offer(
                            t,
                            U[a - 1, b - 1][i:j_end],
                            np.int16(int(D32) - 2 * int(mu32)),
                        )
                    for j_p in range(1, min(4, b)):
                        b_rem = b - 1 - j_p
                        bonus = np.int16(int(D32) - (j_p + 2) * int(mu32))
                        tv = t.reshape(chunk, P[j_p - 1], 4, P[b_rem])
                        cand = U[a - 1, b_rem][i:j_end] + bonus
                        for rc in range(4):
                            if pair[x, rc]:
                                np.maximum(
                                    tv[:, :, rc, :],
                                    cand[:, None, :],
                                    out=tv[:, :, rc, :],
                                )

                    # 2b. Pair R[0] with L[j] (j = 1 .. min(3, a-1)) when a <= A
                    if a <= A:
                        for j_p in range(1, min(4, a)):
                            a_rem = a - 1 - j_p
                            bonus = np.int16(int(D32) - (j_p + 2) * int(mu32))
                            unit = 4 * P[a_rem]
                            if unit <= chunk:
                                tv = t.reshape(chunk // unit, 4, P[a_rem], m)
                                cand = U[a_rem, b - 1] + bonus
                                for lc_d in range(4):
                                    if pair[y, lc_d]:
                                        np.maximum(
                                            tv[:, lc_d, :, :],
                                            cand[None, :, :],
                                            out=tv[:, lc_d, :, :],
                                        )
                            else:
                                lc_d = (i // P[a_rem]) & 3
                                if pair[y, lc_d]:
                                    off = i & (P[a_rem] - 1)
                                    offer(t, U[a_rem, b - 1][off : off + chunk], bonus)

                    # 3. Local stopped fold on L (c = 0 .. c1_hi)
                    offer(t, J[a][L, None], g0_b)
                    for c, g_c in enumerate(g1, 1):
                        sz = P[a - c]
                        if sz <= chunk:
                            offer(
                                t.reshape(-1, sz, m),
                                g_c[i // sz : j_end // sz, None, :],
                                J[a - c][None, :, None],
                            )
                        else:
                            offer(
                                t,
                                g_c[i // sz : i // sz + 1],
                                J[a - c][i % sz : i % sz + chunk, None],
                            )

                    # 4. Direct prefix fold on L (ALL k = 5 .. a-1)
                    for k, bk, uk in uk1:
                        sz = P[a - k]
                        if sz <= chunk:
                            offer(
                                t.reshape(-1, sz, m),
                                bk[i // sz : j_end // sz, None, None],
                                uk[None, :, :],
                            )
                        else:
                            offer(t, uk[i % sz : i % sz + chunk], bk[i // sz])

                    # 5. Interior direct fold on L
                    for c, tlen, k, qs in qt1:
                        pk, pt = P[k], P[tlen]
                        unit = pk * pt
                        if unit <= chunk:
                            offer(
                                t.reshape(-1, pk, pt, m),
                                B[k][None, :, None, None],
                                qs[i // unit : j_end // unit, None, :, :],
                            )
                        else:
                            xc_i = i // unit
                            rem = i % unit
                            v0 = rem // pt
                            n_v = chunk // pt
                            offer(
                                t.reshape(n_v, pt, m),
                                B[k][v0 : v0 + n_v, None, None],
                                qs[xc_i : xc_i + 1],
                            )

                    # 6. Actions on R when a <= A
                    if a <= A:
                        offer(t, g0_a_T[i:j_end], J[b][R])
                        for c, g_c in enumerate(g2_T, 1):
                            offer(
                                t.reshape(chunk, P[c - 1], -1),
                                g_c[i:j_end, :, None],
                                J[b - c][None, None, :],
                            )
                        for k in range(5, b):
                            bk_r = B[k][y * P[k - 1] : (y + 1) * P[k - 1]]
                            offer(
                                t.reshape(chunk, P[k - 1], -1),
                                U[a, b - k][L, None, :],
                                bk_r[None, :, None],
                            )
                        for c, tlen, k, q_T in qt2_T:
                            pk, pt = P[k], P[tlen]
                            offer(
                                t.reshape(chunk, P[c - 1], pk, pt),
                                B[k][None, None, :, None],
                                q_T[i:j_end],
                            )

                    if grow:
                        out[a, b][X, R][i:j_end] = t
                        continue
                    if a <= A:
                        out[a, b - 1][X, cols][i:j_end] = drop_i16(t, 1)
                    if a == b and x == 0 and y >= 2:
                        block = drop_i16(t, 0).T
                        startcol = (y - 2) * (n // 4)
                        if y == 3:
                            ri = flip(a - 1) + n
                            ci = (
                                np.arange(i // 4, j_end // 4) ^ ((P[a - 2] - 1) // 3)
                            ) + startcol
                            out[a, b - 1][np.ix_(ri, ci)] = block
                        else:
                            out[a, b - 1][n:, i // 4 : j_end // 4] = block
                    if a > b:
                        dest = out[a - 1, b][
                            xh * (n // 4) + i // 4 : xh * (n // 4) + j_end // 4,
                            R,
                        ]
                        np.maximum(dest, drop_i16(t, 0), out=dest)
            del u
    del U, G, Qt, B
    return out


def scalar_sweep_ultralite(N, J, mu32, D32, C_req=5, r_max=5):
    """Bit-for-bit audit of sweep_ultralite on ALL 4^7 (4,3) states + 128 (3,4) + 32 (5,4)."""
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

    for w, A, full_enum in [(7, 4, True), (9, 5, False)]:
        b0 = w - A
        H = {
            (A, b0): (
                ((np.arange((P[A] // 2) * P[b0]) * 7043 % 12001) - 6000)
                .astype(np.int16)
                .reshape(P[A] // 2, P[b0])
            )
        }

        def lookup(M, l, r):
            if len(l) < len(r):
                l, r = r, l
            if l[0] in "CU":
                l, r = flipword(l), flipword(r)
            cl = code(l)
            row = (cl // P[len(l) - 1] // 2) * P[len(l) - 1] + (cl % P[len(l) - 1])
            return int(M[len(l), len(r)][row, code(r)])

        T = sweep_ultralite(H, w, A, mu32, D32, N, J, C_req=C_req, r_max=r_max)

        @lru_cache(None)
        def U(l, r):
            if len(l) + len(r) == w:
                return lookup(H, l, r)
            ans = []
            if len(l) < A:
                ans.append(avg1(lambda z: U(l + z, r)))
            if len(r) < A:
                ans.append(avg1(lambda z: U(l, r + z)))
            return max(ans)

        @lru_cache(None)
        def Q(x, y, r):
            if not x:
                return U(y, r)
            max_f = w - len(r)
            rc = min(max_f - len(x), r_max)
            if len(y) < rc:
                return avg1(lambda z: Q(x, y + z, r))
            best = max(U(x + y, r), Q(x[:-1], y, r) - m)
            for j, ch in enumerate(y, 1):
                if link(x[-1], ch):
                    best = max(best, d - (j + 1) * m + Q(x[:-1], y[j:], r))
            return best

        @lru_cache(None)
        def side(l, r):
            al, bl = len(l), len(r)
            c_hi = min(al - 3, C_req)
            best = max(lookup(H, l[:pos] + l[pos + 1 :], r) - m for pos in range(al))
            for j in range(min(4, bl)):
                if link(l[0], r[j]):
                    best = max(best, d - (j + 2) * m + U(l[1:], r[j + 1 :]))
            for c in range(c_hi + 1):
                best = max(best, int(J[al - c][code(l[c:])]) + Q(l[:c], "", r))
            for k in range(5, al):
                best = max(best, int(N[k][code(l[:k])]) * d - k * m + U(l[k:], r))
            for c in range(1, c_hi + 1):
                for tlen in (1, 2):
                    k = al - c - tlen
                    if k >= 5 and tlen <= min(al - 1 - c, r_max):
                        best = max(
                            best,
                            int(N[k][code(l[c : c + k])]) * d
                            - k * m
                            + Q(l[:c], l[c + k :], r),
                        )
            return best

        @lru_cache(None)
        def V(l, r):
            ans = []
            if len(r) <= A:
                ans.append(side(l, r))
            if len(l) <= A:
                ans.append(side(r, l))
            return max(ans)

        rng = Random(9400 + w)
        if full_enum:
            for l0 in "AG":
                for s in product(letters, repeat=w - 1):
                    l, r = l0 + "".join(s[: A - 1]), "".join(s[A - 1 :])
                    correct = max(
                        avg1(lambda z: V(l + z, r)), avg1(lambda z: V(l, r + z))
                    )
                    assert lookup(T, l, r) == correct, (w, l, r, lookup(T, l, r), correct)
            for _ in range(256):
                l = "CU"[rng.getrandbits(1)] + "".join(
                    letters[rng.getrandbits(2)] for _ in range(A - 1)
                )
                r = "".join(letters[rng.getrandbits(2)] for _ in range(b0))
                correct = max(avg1(lambda z: V(l + z, r)), avg1(lambda z: V(l, r + z)))
                assert lookup(T, l, r) == correct
            for _ in range(128):
                l = "".join(letters[rng.getrandbits(2)] for _ in range(b0))
                r = "".join(letters[rng.getrandbits(2)] for _ in range(A))
                correct = max(avg1(lambda z: V(l + z, r)), avg1(lambda z: V(l, r + z)))
                assert lookup(T, l, r) == correct
        else:
            for _ in range(32):
                l = "".join(letters[rng.getrandbits(2)] for _ in range(A))
                r = "".join(letters[rng.getrandbits(2)] for _ in range(b0))
                correct = max(avg1(lambda z: V(l + z, r)), avg1(lambda z: V(l, r + z)))
                assert lookup(T, l, r) == correct, (w, l, r, lookup(T, l, r), correct)
        log("scalar_sweep_ultralite w=", w, "A=", A, "ok")


def controls(N):
    """Independent Nussinov traceback, gap transition audit, interior-deletion/deep-pair/interior-fold paths."""
    from functools import lru_cache
    from random import Random

    alphabet = "ACGU"
    legal = {"AU", "UA", "CG", "GC", "GU", "UG"}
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

    rng = Random(33347194)
    for k in range(K + 1):
        for _ in range(80):
            fold("".join(alphabet[rng.getrandbits(2)] for _ in range(k)))

    for c in range(1, 11):
        for t in range(min(12 - c, 7)):
            for j in range(1, t + 1):
                for p in sorted(legal):
                    s = (
                        "A" * (c - 1)
                        + p[0]
                        + "CAAAG"
                        + "A" * (j - 1)
                        + p[1]
                        + "A" * (t - j)
                    )
                    check(s, [(c, c + 4), (c - 1, c + 4 + j)], 2)
                    assert c + 4 + j - (c - 1) >= 6
                    assert len(s[c + 5 + j :]) == t - j
            assert (c + 5) - (c - 2) > 5

    for reverse in (False, True):
        s_raw = "AGCU" + "CAAAG" + "GAUCG" + "ACGU" * 40 + "UGCA"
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

        def remove(start, k):
            nonlocal reward
            block = live[start : start + k]
            text = "".join(s[i] for i in block)
            code = sum(alphabet.index(x) * P[k - 1 - idx] for idx, x in enumerate(text))
            reward += int(N[k][code])
            for u, v in fold(text):
                arcs.append(tuple(sorted((block[u], block[v]))))
            del live[start : start + k]

        def pop(c, j):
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
        remove(2, 6)
        live.pop(2)
        for j_p in range(1, 5):
            if s[live[1]] + s[live[1 + j_p]] in legal:
                pop(2, j_p)
                break
        check(s, arcs, reward)

    for _ in range(150):
        s = "".join(alphabet[rng.getrandbits(2)] for _ in range(600))
        live = list(range(len(s)))
        arcs = []
        reward = 0
        while len(live) > 60:
            if rng.getrandbits(1):
                live.reverse()
            act = rng.randrange(5)
            if act == 0:
                j_p = rng.randrange(4)
                if s[live[0]] + s[live[-1 - j_p]] in legal:
                    link(live[0], live[-1 - j_p])
                    del live[-1 - j_p :]
                    live.pop(0)
                else:
                    live.pop(rng.randrange(8))
            elif act == 1:
                if rng.getrandbits(1):
                    live.pop(rng.randrange(8))
                else:
                    live.pop(-1 - rng.randrange(7))
            else:
                c = rng.randrange(11)
                remove(c, rng.randrange(5, 13))
                skips = 0
                while c and rng.randrange(5):
                    if skips < 2 and rng.randrange(4) == 0:
                        live.pop(c)
                        skips += 1
                        continue
                    j_p = rng.randrange(1, min(6, 12 - c) + 1)
                    if s[live[c - 1]] + s[live[c + j_p - 1]] in legal:
                        pop(c, j_p)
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

    scalar_sweep_ultralite(N, J, mu, D, C_req=5, r_max=5)
    gc.collect()

    H = {(6, 5): np.zeros((2048, 1024), np.int16)}
    for _ in range(18):
        H = sweep_ultralite(H, 11, 6, mu, D, N, J, C_req=4, r_max=4)
    H = sweep_ultralite(H, 11, 6, mu, D, N, J, C_req=5, r_max=5, grow=True)
    H = sweep_ultralite(H, 12, 7, mu, D, N, J, C_req=5, r_max=5, grow=True)
    gc.collect()
    log("grow done, rss=", resource.getrusage(0).ru_maxrss)

    for i in range(18):
        T = sweep_ultralite(H, 13, 7, mu, D, N, J, C_req=5, r_max=5)
        assert set(T) == set(H) == {(7, 6)} and T[7, 6].shape == H[7, 6].shape
        m = 100000
        tot = 0
        for x_s, y_s in zip(T[7, 6].reshape(-1, 2**18), H[7, 6].reshape(-1, 2**18)):
            diff = x_s.astype(np.int32) - y_s
            m = min(m, int(diff.min()))
            tot += int(diff.sum())
        del x_s, y_s, diff
        log(
            "w13 sw",
            i + 1,
            "min=",
            m,
            "mean=",
            tot // T[7, 6].size,
            "range=",
            (int(T[7, 6].min()), int(T[7, 6].max())),
            "rss=",
            resource.getrusage(0).ru_maxrss,
        )
        if m >= 0:
            break
        H = T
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

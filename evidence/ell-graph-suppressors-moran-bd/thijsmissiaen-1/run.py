#!/usr/bin/env python3
"""Exact self-certifying proof that ell-graphs ell_6..ell_22 are suppressors of selection
for the Birth-death (Bd) Moran process for all r > 1.

Zero floating-point arithmetic is used in any verification or positivity step:
  1. Vectorized modular block-tridiagonal solves + CRT + rational reconstruction discover
     the exact polynomial vector N_vec(r) in Z[r]^M and common denominator Q_full(r) in Z[r]
     for the symmetry-reduced Bd Markov chain on ell_{2n+2}.
  2. Exact Z[r]^M verification checks (D0 + r*D1 - L - r*U) N_vec(r) == r*b*Q_full(r)
     for every state and every power of r. Because the transient generator is an absorbing
     M-matrix (invertible for all r > 0) and Q_full(1+t) > 0 for all t > 0, this proves
     N_vec(r)/Q_full(r) is the unique exact solution for all r > 0 (zero CRT trust).
  3. Shifting r = 1 + t in exact Z[t], we certify Q_N(1+t) > 0 and prove
     G_N(t) = P_0(1+t) Q_N(1+t) - Q_0(1+t) P_N(1+t) > 0 for all t > 0 via all-nonnegative
     coefficients (with an exact integer Sturm-chain fallback).
  4. Independent cross-checks verify the certified rational functions against the full
     2^N-state Bd chain for N=6,8 (exact Fraction) and N=10 (full 1024-state mod 3 primes).
"""

from fractions import Fraction
import json
import math
import time
import numpy as np

TARGET_N_MAX = 22  # Certify every even order 6, 8, ..., 22 (n = 2..10)


def gen_primes(start: int, count: int) -> list[int]:
    res, x = [], (start if start % 2 == 1 else start - 1)
    while len(res) < count:
        ok, d = x >= 2, 3
        while ok and d * d <= x:
            if x % d == 0:
                ok = False
            d += 2
        if ok:
            res.append(x)
        x -= 2
    return res


def build_folded_system(n: int):
    """Build block-tridiagonal integer matrices for the folded (n+1)(2n+3)-state Bd chain
    on ell_{2n+2}: (D0[m] + r*D1[m]) x_m - L[m] x_{m-1} - r*U[m] x_{m+1} = r*rhs[m].
    """
    N = 2 * n + 2
    canon = lambda i, j, a, b: (i, j, a, b) if (i, j, a, b) <= (j, i, b, a) else (j, i, b, a)

    by_m, seen = [[] for _ in range(N + 1)], set()
    for i in range(n + 1):
        for j in range(n + 1):
            for a in (0, 1):
                for b in (0, 1):
                    m = i + j + a + b
                    if 1 <= m <= N - 1:
                        st = canon(i, j, a, b)
                        if st not in seen:
                            seen.add(st)
                            by_m[m].append(st)

    idx_in_m = {st: idx for m in range(1, N) for idx, st in enumerate(by_m[m])}
    L_blk, U_blk, D0_blk, D1_blk, rhs_blk = [None] * N, [None] * N, [None] * N, [None] * N, [None] * N

    for m in range(1, N):
        states = by_m[m]
        bm = len(states)
        bm_prev = len(by_m[m - 1]) if m > 1 else 0
        bm_next = len(by_m[m + 1]) if m < N - 1 else 0
        L = np.zeros((bm, bm_prev), dtype=np.int64) if m > 1 else None
        U = np.zeros((bm, bm_next), dtype=np.int64) if m < N - 1 else None
        D0 = np.zeros(bm, dtype=np.int64)
        D1 = np.zeros(bm, dtype=np.int64)
        rhs = np.zeros(bm, dtype=np.int64)

        for row, (i, j, a, b) in enumerate(states):
            fwd = []
            if i < n:
                fwd.append((canon(i + 1, j, a, b), (n - i) * ((i + j) * (n + 1) + 2 * n * a)))
            if j < n:
                fwd.append((canon(i, j + 1, a, b), (n - j) * ((i + j) * (n + 1) + 2 * n * b)))
            if a == 0:
                fwd.append((canon(i, j, 1, b), i * (n + 1) + 2 * n * b))
            if b == 0:
                fwd.append((canon(i, j, a, 1), j * (n + 1) + 2 * n * a))
            for nst, w in fwd:
                if w:
                    D1[row] += w
                    if m + 1 == N:
                        rhs[row] += w
                    else:
                        U[row, idx_in_m[nst]] += w

            bwd = []
            if i > 0:
                bwd.append((canon(i - 1, j, a, b), i * ((2 * n - i - j) * (n + 1) + 2 * n * (1 - a))))
            if j > 0:
                bwd.append((canon(i, j - 1, a, b), j * ((2 * n - i - j) * (n + 1) + 2 * n * (1 - b))))
            if a == 1:
                bwd.append((canon(i, j, 0, b), (n - i) * (n + 1) + 2 * n * (1 - b)))
            if b == 1:
                bwd.append((canon(i, j, a, 0), (n - j) * (n + 1) + 2 * n * (1 - a)))
            for nst, w in bwd:
                if w:
                    D0[row] += w
                    if m - 1 > 0:
                        L[row, idx_in_m[nst]] += w

        L_blk[m], U_blk[m], D0_blk[m], D1_blk[m], rhs_blk[m] = L, U, D0, D1, rhs

    return by_m, idx_in_m, L_blk, U_blk, D0_blk, D1_blk, rhs_blk


def batch_inv_mod(arr: np.ndarray, p: int):
    k = len(arr)
    prefix = np.empty(k, dtype=np.int64)
    acc = 1
    for i in range(k):
        v = int(arr[i])
        if v == 0:
            return None
        acc = (acc * v) % p
        prefix[i] = acc
    inv_acc = pow(acc, p - 2, p)
    res = np.empty(k, dtype=np.int64)
    for i in range(k - 1, 0, -1):
        res[i] = (inv_acc * int(prefix[i - 1])) % p
        inv_acc = (inv_acc * int(arr[i])) % p
    res[0] = inv_acc
    return res


def solve_mod_p_fast(n: int, r_vals, p: int, sys_data, weights=None, return_full: bool = False):
    """Vectorized block-tridiagonal solve mod p (p < 2^31) with K as the trailing axis."""
    by_m, idx_in_m, L_blk, U_blk, D0_blk, D1_blk, rhs_blk = sys_data
    N = 2 * n + 2
    r = np.asarray(r_vals, dtype=np.int64) % p
    K = len(r)
    H, g = [None] * N, [None] * N

    for m in range(1, N):
        bm = len(by_m[m])
        M = np.zeros((bm, bm, K), dtype=np.int64)
        idx_d = np.arange(bm)
        M[idx_d, idx_d, :] = (D0_blk[m][:, None] + D1_blk[m][:, None] * r[None, :]) % p
        c = (rhs_blk[m][:, None] * r[None, :]) % p

        if m > 1:
            L, Hprev = L_blk[m], H[m - 1]
            LH = (L @ Hprev.reshape(Hprev.shape[0], -1)).reshape(bm, bm, K) % p
            M = (M - LH) % p
            c = (c + (L @ g[m - 1]) % p) % p

        bm_next = len(by_m[m + 1]) if m < N - 1 else 0
        if bm_next:
            rhs_mat = np.empty((bm, bm_next + 1, K), dtype=np.int64)
            rhs_mat[:, :bm_next, :] = (U_blk[m][:, :, None] * r[None, None, :]) % p
            rhs_mat[:, bm_next, :] = c
        else:
            rhs_mat = c[:, None, :]

        for col in range(bm):
            inv_pivs = batch_inv_mod(M[col, col], p)
            if inv_pivs is None:
                return None
            if col + 1 < bm:
                M[col, col + 1:] = (M[col, col + 1:] * inv_pivs) % p
            rhs_mat[col] = (rhs_mat[col] * inv_pivs) % p
            if col + 1 < bm:
                fac = M[col + 1:, col]
                M[col + 1:, col + 1:] = (M[col + 1:, col + 1:] - (fac[:, None, :] * M[col, col + 1:][None, :, :]) % p) % p
                rhs_mat[col + 1:] = (rhs_mat[col + 1:] - (fac[:, None, :] * rhs_mat[col][None, :, :]) % p) % p

        for col in range(bm - 1, 0, -1):
            fac = M[:col, col]
            rhs_mat[:col] = (rhs_mat[:col] - (fac[:, None, :] * rhs_mat[col][None, :, :]) % p) % p

        if bm_next:
            H[m], g[m] = rhs_mat[:, :bm_next, :], rhs_mat[:, bm_next, :]
        else:
            g[m] = rhs_mat[:, 0, :]

    x = [None] * N
    x[N - 1] = g[N - 1]
    for m in range(N - 2, 0, -1):
        x[m] = (g[m] + np.sum((H[m] * x[m + 1][None, :, :]) % p, axis=1) % p) % p

    if weights is not None:
        acc = np.zeros(K, dtype=np.int64)
        for m in range(1, N):
            acc = (acc + (weights[m] @ x[m]) % p) % p
        return (x, acc) if return_full else acc
    if return_full:
        return x
    phi_A, phi_a = x[1][idx_in_m[(0, 1, 0, 0)]], x[1][idx_in_m[(0, 0, 0, 1)]]
    return ((n * phi_A + phi_a) % p * pow(n + 1, p - 2, p)) % p


def poly_trim_np(a: np.ndarray) -> np.ndarray:
    i = len(a) - 1
    while i > 0 and a[i] == 0:
        i -= 1
    return a[:i + 1]


def poly_mul_mod_np(a: np.ndarray, b: np.ndarray, p: int) -> np.ndarray:
    B, M = 16, (1 << 16) - 1
    a0, a1, b0, b1 = a & M, a >> B, b & M, b >> B
    c0 = np.convolve(a0, b0) % p
    c2 = np.convolve(a1, b1) % p
    c1 = (np.convolve(a0 + a1, b0 + b1) - c0 - c2) % p
    return poly_trim_np((c0 + (c1 * ((1 << B) % p)) % p + (c2 * ((1 << (2 * B)) % p)) % p) % p)


def poly_divmod_mod_np(a: np.ndarray, b: np.ndarray, p: int):
    a, b = poly_trim_np(a.copy()), poly_trim_np(b)
    if len(a) < len(b):
        return np.array([0], dtype=np.int64), a
    inv_lc, db = pow(int(b[-1]), p - 2, p), len(b) - 1
    q = np.zeros(len(a) - db, dtype=np.int64)
    for i in range(len(a) - 1, db - 1, -1):
        c = (int(a[i]) * inv_lc) % p
        q[i - db] = c
        if c:
            a[i - db:i + 1] = (a[i - db:i + 1] - (c * b) % p) % p
    return poly_trim_np(q), poly_trim_np(a)


def poly_sub_mod_np(a: np.ndarray, b: np.ndarray, p: int) -> np.ndarray:
    res = np.zeros(max(len(a), len(b)), dtype=np.int64)
    res[:len(a)] = a
    res[:len(b)] = (res[:len(b)] - b) % p
    return poly_trim_np(res)


def interpolate_poly_mod_np(xs, ys, p: int) -> np.ndarray:
    k = len(xs)
    xs_arr, dd = np.asarray(xs, dtype=np.int64) % p, np.asarray(ys, dtype=np.int64) % p
    is_consec = all((xs[i] - xs[i - 1]) % p == 1 for i in range(1, k))
    for j in range(1, k):
        invs = pow(j, p - 2, p) if is_consec else batch_inv_mod((xs_arr[j:] - xs_arr[:-j]) % p, p)
        dd[j:] = ((dd[j:] - dd[j - 1:-1]) * invs) % p
    poly = np.array([dd[k - 1]], dtype=np.int64)
    for i in range(k - 2, -1, -1):
        xi = int(xs_arr[i])
        np_ = np.empty(len(poly) + 1, dtype=np.int64)
        np_[0] = (int(dd[i]) - xi * int(poly[0])) % p
        if len(poly) > 1:
            np_[1:-1] = (poly[:-1] - (xi * poly[1:]) % p) % p
        np_[-1] = poly[-1]
        poly = np_
    return poly


def rational_reconstruct_poly_mod_np(xs, ys, p: int):
    polys = [np.array([(-x) % p, 1], dtype=np.int64) for x in xs]
    while len(polys) > 1:
        polys = [poly_mul_mod_np(polys[i], polys[i + 1], p) if i + 1 < len(polys) else polys[i]
                 for i in range(0, len(polys), 2)]
    r0, r1 = polys[0], interpolate_poly_mod_np(xs, ys, p)
    t0, t1, bound = np.array([0], dtype=np.int64), np.array([1], dtype=np.int64), len(xs) // 2
    while len(r1) - 1 >= bound:
        q, r2 = poly_divmod_mod_np(r0, r1, p)
        t2 = poly_sub_mod_np(t0, poly_mul_mod_np(q, t1, p), p)
        r0, r1, t0, t1 = r1, r2, t1, t2
    inv_lc = pow(int(t1[-1]), p - 2, p)
    return ((r1 * inv_lc) % p).tolist(), ((t1 * inv_lc) % p).tolist()


def rat_recon_int(a: int, m: int):
    r0, r1, t0, t1 = m, a % m, 0, 1
    while r1 * r1 * 2 >= m:
        q = r0 // r1
        r0, r1, t0, t1 = r1, r0 - q * r1, t1, t0 - q * t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    return (r1, t1) if (t1 * t1 * 2 < m and math.gcd(abs(r1), t1) == 1) else None


def poly_trim_int(a: list[int]) -> list[int]:
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_shift_plus_one(coeffs: list[int]) -> list[int]:
    d, res = len(coeffs) - 1, list(coeffs)
    for i in range(d):
        for j in range(d - 1, i - 1, -1):
            res[j] += res[j + 1]
    return res


def poly_mul_int(a: list[int], b: list[int]) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
    return poly_trim_int(res)


def poly_sub_int(a: list[int], b: list[int]) -> list[int]:
    return poly_trim_int([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)
                          for i in range(max(len(a), len(b)))])


def poly_primitive_part(a: list[int]) -> list[int]:
    a = poly_trim_int(a)
    g = 0
    for c in a:
        g = math.gcd(g, abs(c))
    return [c // g for c in a] if g > 1 else a


def poly_pseudo_rem(a: list[int], b: list[int]) -> list[int]:
    a, b = poly_trim_int(a), poly_trim_int(b)
    da, db = len(a) - 1, len(b) - 1
    if da < db:
        return a
    lc_b, pos_scale = b[-1], abs(b[-1])
    sgn = 1 if lc_b > 0 else -1
    for i in range(da, db - 1, -1):
        if len(a) - 1 < i or a[i] == 0:
            continue
        mul = a[i] * sgn
        a = [c * pos_scale for c in a]
        for j in range(db + 1):
            a[i - db + j] -= mul * b[j]
        a = poly_trim_int(a)
    return a


def sturm_roots_positive(poly: list[int]) -> int:
    p = poly_primitive_part(poly)
    k0 = 0
    while k0 < len(p) and p[k0] == 0:
        k0 += 1
    p = p[k0:]
    if len(p) <= 1:
        return 0
    seq = [p, poly_primitive_part([i * p[i] for i in range(1, len(p))])]
    while len(seq[-1]) > 1:
        rem = poly_pseudo_rem(seq[-2], seq[-1])
        if rem == [0]:
            break
        seq.append(poly_primitive_part([-c for c in rem]))
    sc = lambda vals: sum(1 for i in range(len(vals) - 1) if (vals[i] > 0) != (vals[i + 1] > 0))
    s0 = [next(c for c in f if c != 0) for f in seq]
    sinf = [f[-1] for f in seq]
    return sc(s0) - sc(sinf)


def phi0_polys_t(N: int):
    P0 = [math.comb(N - 1, j) for j in range(N)]
    Q0 = [sum(math.comb(k, j) for k in range(j, N)) for j in range(N)]
    return P0, Q0


def eval_poly_mod(coeffs: list[int], xs, p: int) -> np.ndarray:
    res = np.zeros(len(xs), dtype=np.int64)
    xs_m = np.asarray(xs, dtype=np.int64) % p
    for c in reversed(coeffs):
        res = (res * xs_m + (c % p)) % p
    return res


def eval_poly_fraction(coeffs: list[int], r: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * r + c
    return acc


def build_ell_graph(n: int):
    N = 2 * n + 2
    adj = [set() for _ in range(N)]
    for u in range(2 * n):
        for v in range(2 * n):
            if u != v:
                adj[u].add(v)
    a, b = 2 * n, 2 * n + 1
    adj[a].add(b)
    adj[b].add(a)
    for u in range(n):
        adj[a].add(u)
        adj[u].add(a)
    for u in range(n, 2 * n):
        adj[b].add(u)
        adj[u].add(b)
    K = 2 * n * (n + 1)
    return N, adj, [K // len(adj[u]) for u in range(N)]


def phi_full_2N_fraction(n: int, r: Fraction) -> Fraction:
    """Independent exact Fraction solver for the full 2^N-state Bd chain."""
    N, adj, inv_deg = build_ell_graph(n)
    full_mask = (1 << N) - 1
    by_m = [[] for _ in range(N + 1)]
    for mask in range(1, full_mask):
        by_m[mask.bit_count()].append(mask)
    idx_in_m = {mask: idx for m in range(1, N) for idx, mask in enumerate(by_m[m])}

    H, g = [None] * N, [None] * N
    for m in range(1, N):
        states = by_m[m]
        bm = len(states)
        bm_prev = len(by_m[m - 1]) if m > 1 else 0
        bm_next = len(by_m[m + 1]) if m < N - 1 else 0
        L = [[Fraction(0)] * bm_prev for _ in range(bm)] if m > 1 else None
        U = [[Fraction(0)] * bm_next for _ in range(bm)] if m < N - 1 else None
        M = [[Fraction(0)] * bm for _ in range(bm)]
        c = [Fraction(0)] * bm
        for row, mask in enumerate(states):
            diag = Fraction(0)
            for u in range(N):
                u_mut = (mask >> u) & 1
                w = (r if u_mut else Fraction(1)) * inv_deg[u]
                for v in adj[u]:
                    if ((mask >> v) & 1) != u_mut:
                        diag += w
                        nmask = mask ^ (1 << v)
                        if nmask == full_mask:
                            c[row] += w
                        elif nmask != 0:
                            if u_mut:
                                U[row][idx_in_m[nmask]] += w
                            else:
                                L[row][idx_in_m[nmask]] += w
            M[row][row] = diag
        if m > 1:
            Hp, gp = H[m - 1], g[m - 1]
            for i in range(bm):
                for k, lik in enumerate(L[i]):
                    if lik != 0:
                        c[i] += lik * gp[k]
                        for j, hkj in enumerate(Hp[k]):
                            if hkj != 0:
                                M[i][j] -= lik * hkj
        aug = [M[i] + (U[i] if bm_next else []) + [c[i]] for i in range(bm)]
        ncols = bm + bm_next + 1
        for col in range(bm):
            piv = next(row for row in range(col, bm) if aug[row][col] != 0)
            if piv != col:
                aug[col], aug[piv] = aug[piv], aug[col]
            inv_pv = Fraction(1) / aug[col][col]
            ac = aug[col]
            for k in range(col, ncols):
                ac[k] *= inv_pv
            for row in range(bm):
                if row != col and aug[row][col] != 0:
                    f, ar = aug[row][col], aug[row]
                    for k in range(col, ncols):
                        ar[k] -= f * ac[k]
        if bm_next:
            H[m] = [aug[i][bm:bm + bm_next] for i in range(bm)]
        g[m] = [aug[i][bm + bm_next] for i in range(bm)]

    x = [None] * N
    x[N - 1] = g[N - 1]
    for m in range(N - 2, 0, -1):
        bm, bm_next = len(by_m[m]), len(by_m[m + 1])
        x[m] = [g[m][i] + sum(H[m][i][j] * x[m + 1][j] for j in range(bm_next)) for i in range(bm)]
    return sum(x[1]) / N


def phi_full_2N_mod(n: int, r_frac: Fraction, p: int) -> int:
    """Independent exact modular solver for the full 2^N-state Bd chain."""
    N, adj, inv_deg = build_ell_graph(n)
    r = (r_frac.numerator * pow(r_frac.denominator, p - 2, p)) % p
    full_mask = (1 << N) - 1
    by_m = [[] for _ in range(N + 1)]
    for mask in range(1, full_mask):
        by_m[mask.bit_count()].append(mask)
    idx_in_m = {mask: idx for m in range(1, N) for idx, mask in enumerate(by_m[m])}

    H, g = [None] * N, [None] * N
    for m in range(1, N):
        states = by_m[m]
        bm = len(states)
        bm_prev = len(by_m[m - 1]) if m > 1 else 0
        bm_next = len(by_m[m + 1]) if m < N - 1 else 0
        L = np.zeros((bm, bm_prev), dtype=np.int64) if m > 1 else None
        U = np.zeros((bm, bm_next), dtype=np.int64) if m < N - 1 else None
        M = np.zeros((bm, bm), dtype=np.int64)
        c = np.zeros(bm, dtype=np.int64)
        for row, mask in enumerate(states):
            diag = 0
            for u in range(N):
                u_mut = (mask >> u) & 1
                w = (r * inv_deg[u]) % p if u_mut else inv_deg[u] % p
                for v in adj[u]:
                    if ((mask >> v) & 1) != u_mut:
                        diag = (diag + w) % p
                        nmask = mask ^ (1 << v)
                        if nmask == full_mask:
                            c[row] = (c[row] + w) % p
                        elif nmask != 0:
                            if u_mut:
                                U[row, idx_in_m[nmask]] = (U[row, idx_in_m[nmask]] + w) % p
                            else:
                                L[row, idx_in_m[nmask]] = (L[row, idx_in_m[nmask]] + w) % p
            M[row, row] = diag
        if m > 1:
            M = (M - (L @ H[m - 1]) % p) % p
            c = (c + (L @ g[m - 1]) % p) % p
        rhs_mat = np.column_stack([U, c]) if bm_next else c[:, None]
        for col in range(bm):
            piv = col
            while M[piv, col] == 0:
                piv += 1
            if piv != col:
                M[[col, piv]] = M[[piv, col]]
                rhs_mat[[col, piv]] = rhs_mat[[piv, col]]
            inv_pv = pow(int(M[col, col]), p - 2, p)
            if col + 1 < bm:
                M[col, col + 1:] = (M[col, col + 1:] * inv_pv) % p
            rhs_mat[col] = (rhs_mat[col] * inv_pv) % p
            if col + 1 < bm:
                fac = M[col + 1:, col]
                nz = np.nonzero(fac)[0] + (col + 1)
                if len(nz):
                    f = fac[nz - (col + 1), None]
                    M[nz, col + 1:] = (M[nz, col + 1:] - (f * M[col, col + 1:]) % p) % p
                    rhs_mat[nz] = (rhs_mat[nz] - (f * rhs_mat[col]) % p) % p
        for col in range(bm - 1, 0, -1):
            fac = M[:col, col]
            nz = np.nonzero(fac)[0]
            if len(nz):
                rhs_mat[nz] = (rhs_mat[nz] - (fac[nz, None] * rhs_mat[col]) % p) % p
        if bm_next:
            H[m], g[m] = rhs_mat[:, :bm_next], rhs_mat[:, bm_next]
        else:
            g[m] = rhs_mat[:, 0]

    x = [None] * N
    x[N - 1] = g[N - 1]
    for m in range(N - 2, 0, -1):
        x[m] = (g[m] + np.sum((H[m] * x[m + 1][None, :]) % p, axis=1) % p) % p
    return (int(np.sum(x[1]) % p) * pow(N, p - 2, p)) % p


def certify_order(n: int, primes: list[int]):
    """Compute and 100% self-certify exact Phi_{ell_{2n+2}}(r) and Phi_0(r) - Phi_{ell}(r) > 0."""
    N, t_start = 2 * n + 2, time.time()
    sys_data = build_folded_system(n)
    by_m, idx_in_m, L_blk, U_blk, D0_blk, D1_blk, rhs_blk = sys_data
    M_states = sum(len(by_m[m]) for m in range(1, N))

    rng = np.random.default_rng(202604 + n)
    weights = [None] + [rng.integers(1, 1000, size=len(by_m[m]), dtype=np.int64) for m in range(1, N)]

    p0 = primes[0]
    xs0 = list(range(1, 2 * M_states + 5))
    x0_full, ys0 = solve_mod_p_fast(n, xs0, p0, sys_data, weights=weights, return_full=True)
    P0_mod, Q0_mod = rational_reconstruct_poly_mod_np(xs0, ys0, p0)
    deg = len(Q0_mod) - 1
    P0_mod += [0] * (deg + 1 - len(P0_mod))

    cached_x = [(p0, [None] + [x0_full[m][:, :deg + 1].astype(np.int32) for m in range(1, N)])]
    P_crt, Q_crt, mod_acc, primes_used, Q_int = list(P0_mod), list(Q0_mod), p0, 1, None
    xs = list(range(1, 2 * deg + 3))

    for p in primes[1:]:
        res = solve_mod_p_fast(n, xs, p, sys_data, weights=weights, return_full=True)
        if res is None:
            continue
        x_full, ys = res
        Pp, Qp = rational_reconstruct_poly_mod_np(xs, ys, p)
        if len(Qp) - 1 != deg:
            continue
        Pp += [0] * (deg + 1 - len(Pp))
        if len(cached_x) < 120:
            cached_x.append((p, [None] + [x_full[m][:, :deg + 1].astype(np.int32) for m in range(1, N)]))

        inv = pow(mod_acc % p, p - 2, p)
        for i in range(deg + 1):
            P_crt[i] += (((Pp[i] - P_crt[i]) * inv) % p) * mod_acc
            Q_crt[i] += (((Qp[i] - Q_crt[i]) * inv) % p) * mod_acc
        mod_acc *= p
        primes_used += 1

        if primes_used % 2 == 0:
            fracs_Q = [rat_recon_int(c, mod_acc) for c in Q_crt]
            if all(r is not None for r in fracs_Q):
                fracs_P = [rat_recon_int(c, mod_acc) for c in P_crt]
                if all(r is not None for r in fracs_P):
                    lcm_den = 1
                    for _, d in fracs_P + fracs_Q:
                        lcm_den = math.lcm(lcm_den, d)
                    P_cand = [num * (lcm_den // d) for num, d in fracs_P]
                    Q_cand = [num * (lcm_den // d) for num, d in fracs_Q]
                    if Q_cand[-1] < 0:
                        P_cand, Q_cand = [-c for c in P_cand], [-c for c in Q_cand]
                    p_chk = primes[primes_used + 10]
                    y_chk = solve_mod_p_fast(n, [12345], p_chk, sys_data, weights=weights)
                    if y_chk is not None:
                        pv = int(eval_poly_mod(P_cand, [12345], p_chk)[0])
                        qv = int(eval_poly_mod(Q_cand, [12345], p_chk)[0])
                        if qv != 0 and (pv * pow(qv, p_chk - 2, p_chk)) % p_chk == int(y_chk[0]):
                            Q_int = Q_cand
                            break

    assert Q_int is not None, f"Failed to reconstruct Q(r) for N={N}"

    xs_vec, d1 = list(range(1, deg + 2)), deg + 1
    max_bits_Q = max(abs(c).bit_length() for c in Q_int)
    min_vec_primes = max(2, (max_bits_Q + 60) // 30 + 1)
    N_crt, mod_vec, vec_primes, verified = [None] * N, 1, 0, False

    def prime_x_iter():
        for p, x_c in cached_x:
            yield p, [None] + [x_c[m].astype(np.int64) for m in range(1, N)]
        used = {p for p, _ in cached_x}
        for p in primes:
            if p not in used:
                xf = solve_mod_p_fast(n, xs_vec, p, sys_data, return_full=True)
                if xf is not None:
                    yield p, xf

    for p, x_full in prime_x_iter():
        q_vals = eval_poly_mod(Q_int, xs_vec, p)
        inv_j = [0] + [pow(j, p - 2, p) for j in range(1, d1)]
        block_polys = [None] * N
        for m in range(1, N):
            dd = (x_full[m].T * q_vals[:, None]) % p
            for j in range(1, d1):
                dd[j:] = ((dd[j:] - dd[j - 1:-1]) * inv_j[j]) % p
            poly = dd[d1 - 1:d1, :].copy()
            for i in range(d1 - 2, -1, -1):
                xi = xs_vec[i]
                np_ = np.empty((poly.shape[0] + 1, dd.shape[1]), dtype=np.int64)
                np_[0] = (dd[i] - (xi * poly[0]) % p) % p
                if poly.shape[0] > 1:
                    np_[1:-1] = (poly[:-1] - (xi * poly[1:]) % p) % p
                np_[-1] = poly[-1]
                poly = np_
            block_polys[m] = poly

        if mod_vec == 1:
            for m in range(1, N):
                N_crt[m] = block_polys[m].T.tolist()
            mod_vec = p
        else:
            inv = pow(mod_vec % p, p - 2, p)
            for m in range(1, N):
                bp, nc = block_polys[m], N_crt[m]
                for row in range(len(nc)):
                    nc_row, bp_col = nc[row], bp[:, row].tolist()
                    for k in range(d1):
                        nc_row[k] += (((bp_col[k] - nc_row[k]) * inv) % p) * mod_vec
            mod_vec *= p
        vec_primes += 1

        if vec_primes >= min_vec_primes and (vec_primes - min_vec_primes) % 2 == 0:
            half = mod_vec // 2
            N_signed = [None] + [[[c - mod_vec if c > half else c for c in row] for row in N_crt[m]]
                                 for m in range(1, N)]
            all_ok = True
            for m in range(1, N):
                D0, D1, rhs = D0_blk[m].tolist(), D1_blk[m].tolist(), rhs_blk[m].tolist()
                L, U = L_blk[m], U_blk[m]
                Nm = N_signed[m]
                Nprev = N_signed[m - 1] if m > 1 else None
                Nnext = N_signed[m + 1] if m < N - 1 else None
                for row in range(len(by_m[m])):
                    d0, d1_val, rh, nr = D0[row], D1[row], rhs[row], Nm[row]
                    L_nz = [(j, int(L[row, j])) for j in range(L.shape[1]) if L[row, j] != 0] if L is not None else []
                    U_nz = [(j, int(U[row, j])) for j in range(U.shape[1]) if U[row, j] != 0] if U is not None else []
                    for k in range(deg + 2):
                        lhs = 0
                        if k <= deg:
                            lhs += d0 * nr[k]
                            for j, w in L_nz:
                                lhs -= w * Nprev[j][k]
                        if k >= 1:
                            lhs += d1_val * nr[k - 1]
                            for j, w in U_nz:
                                lhs -= w * Nnext[j][k - 1]
                            lhs -= rh * Q_int[k - 1]
                        if lhs != 0:
                            all_ok = False
                            break
                    if not all_ok:
                        break
                if not all_ok:
                    break
            if all_ok:
                NA, Na = N_signed[1][idx_in_m[(0, 1, 0, 0)]], N_signed[1][idx_in_m[(0, 0, 0, 1)]]
                P_int = [n * NA[k] + Na[k] for k in range(d1)]
                Q_phi = [(n + 1) * c for c in Q_int]
                verified = True
                break
            if vec_primes > min_vec_primes + 10:
                break

    assert verified, f"Exact Z[r]^M verification failed for N={N}"

    Pt, Qt = poly_shift_plus_one(P_int), poly_shift_plus_one(Q_phi)
    assert all(c > 0 for c in Qt), f"Q_N(1+t) not strictly positive by coefficients for N={N}"
    P0t, Q0t = phi0_polys_t(N)
    gap_num = poly_sub_int(poly_mul_int(P0t, Qt), poly_mul_int(Q0t, Pt))

    if all(c >= 0 for c in gap_num) and any(c > 0 for c in gap_num):
        cert_method = "all_coeffs_nonneg"
    else:
        roots, val_1 = sturm_roots_positive(gap_num), sum(gap_num)
        assert roots == 0 and val_1 > 0, f"Positivity failed for N={N}: roots={roots}, val(1)={val_1}"
        cert_method = "sturm_zero_roots"

    print(
        f"N={N:2d} (n={n:2d}): states={M_states:3d}, deg={deg:3d}, bits(Q)={max_bits_Q:4d}, "
        f"Z[r]_cert=PASS, pos_cert={cert_method}, time={time.time() - t_start:.2f}s",
        flush=True,
    )
    return P_int, Q_phi


def main():
    t_total = time.time()
    primes = gen_primes(2**31 - 1, 250)

    certified = {}
    for n in range(2, (TARGET_N_MAX - 2) // 2 + 1):
        certified[2 * n + 2] = certify_order(n, primes)

    t_chk = time.time()
    P6, Q6 = certified[6]
    for r in (Fraction(3, 2), Fraction(2, 1), Fraction(5, 3)):
        assert eval_poly_fraction(P6, r) / eval_poly_fraction(Q6, r) == phi_full_2N_fraction(2, r)

    P8, Q8 = certified[8]
    assert eval_poly_fraction(P8, Fraction(3, 2)) / eval_poly_fraction(Q8, Fraction(3, 2)) == phi_full_2N_fraction(3, Fraction(3, 2))

    P10, Q10 = certified[10]
    for p_chk in primes[:3]:
        for r in (Fraction(3, 2), Fraction(2, 1), Fraction(5, 3)):
            r_mod = (r.numerator * pow(r.denominator, p_chk - 2, p_chk)) % p_chk
            pv = int(eval_poly_mod(P10, [r_mod], p_chk)[0])
            qv = int(eval_poly_mod(Q10, [r_mod], p_chk)[0])
            assert (pv * pow(qv, p_chk - 2, p_chk)) % p_chk == phi_full_2N_mod(4, r, p_chk)

    print(f"Independent 2^N cross-checks (N=6,8 Fraction; N=10 mod 3 primes): PASS ({time.time() - t_chk:.2f}s)", flush=True)
    print(f"Total runtime: {time.time() - t_total:.2f}s", flush=True)
    print(json.dumps({"interval": [str(TARGET_N_MAX), str(TARGET_N_MAX)]}))


if __name__ == "__main__":
    main()

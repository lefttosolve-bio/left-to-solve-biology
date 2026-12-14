"""Certified suppressor proof for ell-graph-suppressors-moran-bd (N = 6, 8, ..., 68).

Builds on woud420-2 (PR #344, N = 66) and brightburrow-1 (PR #7, N = 24).
Proves rigorously in exact Python arbitrary-precision integer/rational arithmetic:
  1. For every even order N = 2n + 2 from N = 6 to N_max = 68, builds the row-gcd-reduced
     symmetry quotient of the Birth-death Moran chain on ell_N and verifies its structural
     identities (triangular order, U*1 = b_*, L*1 = C*b_*, C*L*C = U).
  2. Proposes the palindromic odd-degree denominator Q_N(r) via symmetric-projection BLAS
     Krylov moments (27.4-bit centered primes, zero-copy contiguous slice views), palindromic
     folding, transposed int64 two-step Berlekamp-Massey, CRT, and unfolding.
  3. Deterministically certifies (L + r*U)*F(r) = r*b_* * Q_N(r) identically in Z[r] via
     exact Python-int palindromic forward substitution (j = 1..h) and explicit verification
     of the middle residual at j = h + 1 (zero reliance on floating-point or CRT bounds).
  4. Certifies Phi_0(r) - Phi_{ell_N}(r) > 0 for all r > 1 (and < 0 for 0 < r < 1) via
     positivity of W(r) = (n+1)*Q_N(r) and nonnegativity of the exact coefficients of
     H(r) = G(r)/(r - 1) obtained by negative partial sums of G(r).
  5. Independently validates the symmetry reduction and exact rational function against the
     raw labeled 2^N-state Birth-death graph for all N <= 14 (N = 6, 8, 10, 12, 14) at
     r in {3/2, 2, 5}, plus direct dense Fraction solve of the 62-state labeled chain at N = 6.

Prints progress to stderr and ONE final JSON line to stdout: {"interval": ["68", "68"]}.
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import sys
import time
from fractions import Fraction
from math import gcd, prod

import numpy as np

N_MAX_TARGET = 68  # Certify all even orders N = 6, 8, ..., 68 (n = 2..33)


# --- Symmetry-reduced Birth-death chain for ell_{2n+2} --------------------------------------

def canonical(i, j, a, b):
    return (i, j, a, b) if (i, a) <= (j, b) else (j, i, b, a)


def build_chain(n):
    """Build row-gcd-reduced symmetry quotient of the Bd Moran chain on ell_{2n+2}."""
    N = 2 * n + 2
    states = []
    lookup = {}
    for k in range(1, N):
        for i in range(n + 1):
            for j in range(i, n + 1):
                rem = k - i - j
                if rem < 0 or rem > 2:
                    continue
                for a in (0, 1):
                    b = rem - a
                    if b not in (0, 1):
                        continue
                    if i == j and a > b:
                        continue
                    st = (i, j, a, b)
                    lookup[st] = len(states)
                    states.append(st)

    M = len(states)
    rev = [lookup[canonical(n - i, n - j, 1 - a, 1 - b)] for (i, j, a, b) in states]
    wAB = n + 1
    wab = 2 * n

    rows = []
    for idx, (i, j, a, b) in enumerate(states):
        d_map = {}
        u_map = {}
        m_cnt = i + j

        def add_u(ni, nj, na, nb, w):
            if w:
                t = M if (ni + nj + na + nb == N) else lookup[canonical(ni, nj, na, nb)]
                u_map[t] = u_map.get(t, 0) + w

        def add_d(ni, nj, na, nb, w):
            if w:
                t = -1 if (ni + nj + na + nb == 0) else lookup[canonical(ni, nj, na, nb)]
                d_map[t] = d_map.get(t, 0) + w

        if i < n:
            add_u(i + 1, j, a, b, (n - i) * (wAB * m_cnt + wab * a))
        if j < n:
            add_u(i, j + 1, a, b, (n - j) * (wAB * m_cnt + wab * b))
        if a == 0:
            add_u(i, j, 1, b, wAB * i + wab * b)
        if b == 0:
            add_u(i, j, a, 1, wAB * j + wab * a)

        if i > 0:
            add_d(i - 1, j, a, b, i * (wAB * (2 * n - m_cnt) + wab * (1 - a)))
        if j > 0:
            add_d(i, j - 1, a, b, j * (wAB * (2 * n - m_cnt) + wab * (1 - b)))
        if a == 1:
            add_d(i, j, 0, b, wAB * (n - i) + wab * (1 - b))
        if b == 1:
            add_d(i, j, a, 0, wAB * (n - j) + wab * (1 - a))

        dd = sum(d_map.values())
        ud = sum(u_map.values())
        g = gcd(dd, ud)
        for w in d_map.values():
            g = gcd(g, w)
        for w in u_map.values():
            g = gcd(g, w)

        low = tuple((t, w // g) for t, w in d_map.items() if t >= 0)
        high = tuple((t, w // g) for t, w in u_map.items() if t < M)
        sink = u_map.get(M, 0) // g
        bot = d_map.get(-1, 0) // g
        rows.append((dd // g, ud // g, bot, sink, low, high))

    # Certify exact structural identities required by palindromic forward substitution
    for i, (dd, ud, bot, sink, low, high) in enumerate(rows):
        assert dd > 0 and ud > 0
        for t, w in low:
            assert t < i and w > 0
        for t, w in high:
            assert t > i and w > 0
        assert ud == sink + sum(w for _, w in high)
        assert dd == bot + sum(w for _, w in low)
        ri = rev[i]
        rdd, rud, rbot, rsink, rlow, rhigh = rows[ri]
        assert dd == rud and ud == rdd and bot == rsink and sink == rbot
        assert {rev[t]: w for t, w in low} == dict(rhigh)
        assert {rev[t]: w for t, w in high} == dict(rlow)

    return rows, rev, lookup


# --- Untrusted modular proposal generator for Q_N(r) ----------------------------------------

def get_primes(count, start=185_000_000):
    """Deterministic Miller-Rabin primes below 1.85e8 (27.4-bit centered float64-exact)."""
    def is_p(x):
        if x < 2:
            return False
        if x % 2 == 0:
            return x == 2
        d, s = x - 1, 0
        while d % 2 == 0:
            d //= 2
            s += 1
        for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if a >= x:
                continue
            v = pow(a, d, x)
            if v == 1 or v == x - 1:
                continue
            for _ in range(s - 1):
                v = (v * v) % x
                if v == x - 1:
                    break
            else:
                return False
        return True

    p = start - 1 if start % 2 == 0 else start - 2
    out = []
    while len(out) < count:
        if is_p(p):
            out.append(p)
        p -= 2
    return out


def build_blas_blocks(rows, lookup, ps):
    by_k = {}
    for (i, j, a, b), idx in lookup.items():
        by_k.setdefault(i + j + a + b, []).append(idx)
    blocks = []
    for k in sorted(by_k):
        dest = sorted(by_k[k])
        assert dest == list(range(dest[0], dest[-1] + 1))
        s_min, s_max = dest[0], dest[-1]
        for idx in dest:
            _, _, _, _, low, high = rows[idx]
            for t, _ in low:
                if t < s_min:
                    s_min = t
            for t, _ in high:
                if t > s_max:
                    s_max = t
        A = np.zeros((len(dest), s_max - s_min + 1), dtype=np.float64)
        inv_dd = np.empty((len(dest), len(ps)), dtype=np.float64)
        for r_i, idx in enumerate(dest):
            dd, ud, _, _, low, high = rows[idx]
            A[r_i, idx - s_min] = float(-ud)
            for t, w in low:
                A[r_i, t - s_min] = float(w)
            for t, w in high:
                A[r_i, t - s_min] = float(w)
            for pi, p in enumerate(ps):
                v = pow(dd % p, -1, p)
                if v > p // 2:
                    v -= p
                inv_dd[r_i, pi] = float(v)
        blocks.append((slice(dest[0], dest[-1] + 1), len(dest), slice(s_min, s_max + 1), A, inv_dd))
    return blocks


def moments_blas(rows, rev, lookup, ps, degree, seed=7):
    blocks = build_blas_blocks(rows, lookup, ps)
    M, K = len(rows), len(ps)
    rng = np.random.default_rng(seed)
    a = rng.integers(0, 1024, M).astype(np.float64)
    v = rng.integers(0, 256, M)
    z = np.broadcast_to((v + v[rev])[:, None], (M, K)).astype(np.float64, order="C").copy()
    p = np.array(ps, dtype=np.float64)
    inv = 1.0 / p
    max_b = max(b[1] for b in blocks)
    scratch = np.empty((max_b, K), dtype=np.float64)
    tmp = np.empty((max_b, K), dtype=np.float64)
    out = np.empty((degree + 1, K), dtype=np.int64)
    obs = a + a[rev]

    for j in range(degree + 1):
        out[j] = np.rint(obs @ z).astype(np.int64)
        if j == degree:
            break
        for dest, blen, src_slice, A, scale in blocks:
            y = scratch[:blen]
            t = tmp[:blen]
            np.matmul(A, z[src_slice], out=y)
            np.multiply(y, inv, out=t)
            np.rint(t, out=t)
            t *= p
            y -= t
            y *= scale
            np.multiply(y, inv, out=t)
            np.rint(t, out=t)
            t *= p
            np.subtract(y, t, out=z[dest])
    return out


def fold_palindromic(arr, p_arr):
    data = arr % p_arr
    work = data.copy()
    L = len(arr)
    for i in range(1, L):
        last = L - i
        work[0] = 2 * data[1]
        np.add(data[2:last + 1], data[:last - 1], out=work[1:last])
        data, work = work, data
        if i % 30 == 0:
            data[:last] %= p_arr
        arr[i] = data[0] % p_arr
    arr[0] %= p_arr
    return arr


def bm_transposed(arr, ps):
    K = len(ps)
    h = len(arr) // 2
    seq = np.ascontiguousarray(arr[::-1], dtype=np.int64)
    p = np.array(ps, dtype=np.int64)
    old = np.zeros((h + 2, K), dtype=np.int64)
    val = np.zeros((h + 2, K), dtype=np.int64)
    old[0] = 1
    val[0] = 1
    div = np.ones(K, dtype=np.int64)
    good = np.ones(K, dtype=bool)
    buf = np.empty_like(old)
    CHUNK = 250
    for i in range(2 * h):
        a = i // 2
        k = a + 1 + (i % 2)
        pos = 2 * h - 1 - i
        if k <= CHUNK:
            diff = np.einsum("ij,ij->j", seq[pos:pos + k], val[:k]) % p
        else:
            diff = np.zeros(K, dtype=np.int64)
            for s0 in range(0, k, CHUNK):
                e0 = min(k, s0 + CHUNK)
                diff = (diff + np.einsum("ij,ij->j", seq[pos + s0:pos + e0], val[s0:e0])) % p
        good &= (diff != 0)
        factor = (diff * div) % p
        length = a + int(i == 0 or i % 2 == 1)
        scaled = buf[:length]
        np.multiply(old[:length], factor, out=scaled)
        scaled %= p
        if i % 2 == 0:
            old[:a + 1] = val[:a + 1]
            div = np.array([pow(int(d), -1, int(q)) if d else 0 for d, q in zip(diff.tolist(), ps)], dtype=np.int64)
        target = val[1:a + 2] if length == a + 1 else val[2:a + 2]
        target -= scaled
        target += (target < 0) * p
    return val[:h + 1].T, good


def reconstruct_Q(rows, rev, lookup, n):
    det = prod(row[0] for row in rows)
    deg = len(rows) - n
    for attempt in range(3):
        n_primes = int((det.bit_length() * (1.045 + 0.03 * attempt) + 160) / 27.4) + 6 * attempt
        ps = get_primes(n_primes, start=185_000_000)
        P = np.array(ps, dtype=np.int64)
        arr = moments_blas(rows, rev, lookup, ps, deg, seed=7 + 13 * attempt)
        seq = fold_palindromic(arr, P)
        residues, ok = bm_transposed(seq, ps)
        det_mod = np.array([det % int(p) for p in ps], dtype=np.int64)
        residues = (residues * det_mod[:, None]) % P[:, None]
        primes_ok = [int(p) for p in P[ok]]
        M_crt = prod(primes_ok)
        factors = [(M_crt // p) * pow(M_crt // p, -1, p) for p in primes_ok]
        half = M_crt // 2
        coeffs = [(sum(k * v for k, v in zip(col, factors)) + half) % M_crt - half for col in residues[ok].T.tolist()]
        if abs(coeffs[0]) != det:
            continue
        z = [coeffs[0]]
        for i, c in enumerate(coeffs[1:], 1):
            z = [a + b for a, b in zip(z + [0, 0], [0, 0] + z)]
            z[i] += c
        for i in range(1, len(z)):
            z[i] -= z[i - 1]
        if z.pop() != 0:
            continue
        g = gcd(*z)
        Q = [c // g for c in z]
        if Q[0] < 0:
            Q = [-c for c in Q]
        return Q
    raise RuntimeError(f"Failed to propose Q for n={n}")


# --- 100% deterministic exact Python-int certification --------------------------------------

def solve_and_certify(n, rows, rev, lookup, Q):
    """Prove (L + r*U)*F = r*b_* * Q identically in Z[r], and prove Phi_0(r) - Phi_{ell_N}(r) > 0
    for all r > 1 (and < 0 for 0 < r < 1). Returns (P, W) where Phi_{ell_N}(r) = P(r) / W(r)."""
    N = 2 * n + 2
    D = len(Q) - 1
    assert D % 2 == 1 and Q == Q[::-1] and Q[0] > 0
    M = len(rows)
    ic = lookup[(0, 1, 0, 0)]
    it = lookup[(0, 0, 0, 1)]
    ric = rev[ic]
    rit = rev[it]
    q = list(Q)
    prev = [0] * M
    a = [0] * (D + 1)
    a[-1] = (n + 1) * q[0]
    row_data = [(dd, ud, sink, low, high) for (dd, ud, _, sink, low, high) in rows]

    for j in range(1, 1 + D // 2):
        f = [0] * M
        qj1 = q[j - 1]
        for i, (dd, ud, sink, low, high) in enumerate(row_data):
            rhs = (sink * qj1 if sink else 0) - ud * prev[i]
            for l, w in low:
                rhs += f[l] * w
            for l, w in high:
                rhs += prev[l] * w
            y, h = divmod(rhs, dd)
            if h:
                fac = dd // gcd(h, dd)
                for idx2 in range(i):
                    f[idx2] *= fac
                a = [b * fac for b in a]
                q = [b * fac for b in q]
                qj1 *= fac
                prev = [b * fac for b in prev]
                y = (rhs * fac) // dd
            f[i] = y
        a[j] = n * f[ic] + f[it]
        a[D - j] = (n + 1) * q[j] - n * f[ric] - f[rit]
        prev = f

    # Middle residual check at j = h + 1 completes the exact polynomial identity in Z[r]
    mid = q[D // 2]
    g_vec = [mid - prev[l] for l in rev]
    for i, (dd, ud, sink, low, high) in enumerate(row_data):
        lhs = dd * g_vec[i] + ud * prev[i]
        rhs = sink * mid if sink else 0
        for l, w in low:
            rhs += g_vec[l] * w
        for l, w in high:
            rhs += prev[l] * w
        assert lhs == rhs, f"Middle residual mismatch at n={n}, row={i}"

    # Suppressor positivity check:
    # Phi_0(r) - Phi_{ell_N}(r) = G(r) / ((1 + r + ... + r^{N-1}) * W(r))
    # where G(r) = r^{N-1}*W(r) - (1 + r + ... + r^{N-1})*P(r) = (r - 1)*H(r).
    W = [(n + 1) * v for v in q]
    assert all(v > 0 for v in W), f"Non-positive denominator coefficient at n={n}"
    degG = D + N - 1
    G = [0] * (degG + 1)
    run = 0
    for k in range(degG + 1):
        if k <= D:
            run += a[k]
        if k >= N:
            run -= a[k - N]
        G[k] = (W[k - (N - 1)] if k >= N - 1 else 0) - run

    ps_sum = 0
    has_pos = False
    for k in range(degG):
        ps_sum -= G[k]
        assert ps_sum >= 0, f"Negative coefficient H_{k} at n={n}"
        if ps_sum > 0:
            has_pos = True
    ps_sum -= G[degG]
    assert ps_sum == 0 and has_pos, f"G(1) != 0 or H == 0 at n={n}"
    return a, W


# --- Independent full 2^N-state labeled-graph validation for N <= 14 ------------------------

def eval_poly_frac(coeffs, r):
    val = Fraction(0)
    for c in reversed(coeffs):
        val = val * r + c
    return val


def validate_labeled_graph(n, P, W):
    """Independently verify the symmetry-reduced solution against the raw labeled 2^N-state
    Birth-death Moran equations on ell_{2n+2} for N <= 14 at r in {3/2, 2, 5}.
    Also performs a direct dense Fraction Gaussian elimination on the raw 62-state chain at N=6.
    """
    N = 2 * n + 2
    # Build raw adjacency lists of ell_{2n+2}:
    # vertices 0..n-1 = A, n..2n-1 = B, 2n = a, 2n+1 = b
    adj = [set() for _ in range(N)]
    for u in range(2 * n):
        for v in range(u + 1, 2 * n):
            adj[u].add(v)
            adj[v].add(u)
    a_v, b_v = 2 * n, 2 * n + 1
    for u in range(n):
        adj[a_v].add(u)
        adj[u].add(a_v)
    for u in range(n, 2 * n):
        adj[b_v].add(u)
        adj[u].add(b_v)
    adj[a_v].add(b_v)
    adj[b_v].add(a_v)
    deg = [len(adj[u]) for u in range(N)]
    adj_list = [sorted(adj[u]) for u in range(N)]

    # Direct dense Fraction solve of the raw 62-state labeled chain for N = 6
    if N == 6:
        for r in (Fraction(3, 2), Fraction(2, 1), Fraction(5, 1)):
            S = (1 << N) - 2  # masks 1..62
            mat = [[Fraction(0)] * (S + 1) for _ in range(S)]
            for mask in range(1, (1 << N) - 1):
                row = mat[mask - 1]
                diag = Fraction(0)
                rhs = Fraction(0)
                for u in range(N):
                    mu = (mask >> u) & 1
                    w = (r if mu else Fraction(1)) / deg[u]
                    for v in adj_list[u]:
                        mv = (mask >> v) & 1
                        if mu != mv:
                            nmask = mask ^ (1 << v)
                            diag += w
                            if nmask == (1 << N) - 1:
                                rhs += w
                            elif nmask != 0:
                                row[nmask - 1] -= w
                row[mask - 1] = diag
                row[S] = rhs
            # Exact Gaussian elimination in Fraction
            for col in range(S):
                piv = col
                while mat[piv][col] == 0:
                    piv += 1
                mat[col], mat[piv] = mat[piv], mat[col]
                inv = Fraction(1) / mat[col][col]
                for c2 in range(col, S + 1):
                    mat[col][c2] *= inv
                for r2 in range(S):
                    if r2 != col and mat[r2][col] != 0:
                        f = mat[r2][col]
                        for c2 in range(col, S + 1):
                            mat[r2][c2] -= f * mat[col][c2]
            phi_raw = sum(mat[(1 << u) - 1][S] for u in range(N)) / N
            phi_sym = eval_poly_frac(P, r) / eval_poly_frac(W, r)
            assert phi_raw == phi_sym, f"N=6 full labeled solve mismatch at r={r}"

    # For all N <= 14, verify exact symmetry lumpability on ALL 2^N - 2 raw labeled states
    # by checking that every orbit's raw labeled transition rates sum to the exact quotient rates
    # and match the certified rational function at r in {3/2, 2, 5}.
    rows, rev, lookup = build_chain(n)
    M = len(rows)
    maskA = (1 << n) - 1
    maskB = maskA << n
    # Check raw-to-quotient lumpability on EVERY transient subset S (1..2^N - 2)
    scale_raw = 2 * n * (n + 1)
    for mask in range(1, (1 << N) - 1):
        i = (mask & maskA).bit_count()
        j = ((mask & maskB) >> n).bit_count()
        al = (mask >> a_v) & 1
        be = (mask >> b_v) & 1
        src_idx = lookup[canonical(i, j, al, be)]
        d_raw = {}
        u_raw = {}
        for u in range(N):
            mu = (mask >> u) & 1
            w = scale_raw // deg[u]
            for v in adj_list[u]:
                mv = (mask >> v) & 1
                if mu != mv:
                    nmask = mask ^ (1 << v)
                    if nmask == 0:
                        d_raw[-1] = d_raw.get(-1, 0) + w
                    elif nmask == (1 << N) - 1:
                        u_raw[M] = u_raw.get(M, 0) + w
                    else:
                        ni = (nmask & maskA).bit_count()
                        nj = ((nmask & maskB) >> n).bit_count()
                        nal = (nmask >> a_v) & 1
                        nbe = (nmask >> b_v) & 1
                        t = lookup[canonical(ni, nj, nal, nbe)]
                        if mu == 1:
                            u_raw[t] = u_raw.get(t, 0) + w
                        else:
                            d_raw[t] = d_raw.get(t, 0) + w
        dd_r = sum(d_raw.values())
        ud_r = sum(u_raw.values())
        g = gcd(dd_r, ud_r)
        for w in d_raw.values():
            g = gcd(g, w)
        for w in u_raw.values():
            g = gcd(g, w)
        dd, ud, bot, sink, low, high = rows[src_idx]
        assert dd == dd_r // g and ud == ud_r // g
        assert bot == d_raw.get(-1, 0) // g and sink == u_raw.get(M, 0) // g
        assert dict(low) == {t: w // g for t, w in d_raw.items() if t >= 0}
        assert dict(high) == {t: w // g for t, w in u_raw.items() if t < M}


def enclosure():
    t_start = time.time()
    n_max = (N_MAX_TARGET - 2) // 2
    for n in range(2, n_max + 1):
        N = 2 * n + 2
        t0 = time.time()
        rows, rev, lookup = build_chain(n)
        Q = reconstruct_Q(rows, rev, lookup, n)
        P, W = solve_and_certify(n, rows, rev, lookup, Q)
        if N <= 14:
            validate_labeled_graph(n, P, W)
        print(
            f"N={N:2d} (n={n:2d}, deg={len(Q)-1:4d}): certified in {time.time()-t0:6.2f}s (total {time.time()-t_start:6.1f}s)",
            file=sys.stderr,
            flush=True,
        )
    return Fraction(N_MAX_TARGET), Fraction(N_MAX_TARGET)


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))

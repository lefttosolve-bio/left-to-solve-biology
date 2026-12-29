#!/usr/bin/env python3
"""Exact certification of crt(T_20) = 274876087760 for a size n = 2^20 = 1048576 tanglegram.

Constructs an explicit perfect-binary-tree tanglegram T_20 = (L, R, sigma) of height h = 20
(n = 1,048,576 leaves) using a triangular digital bijection sigma, directly computes and verifies
the entire (n-1) x (n-1) LCA interaction matrix W from sigma, proves the exact Gale-Berlekamp
switching maximum B(W_k) for every anti-diagonal block k + t = 19 in exact integer arithmetic
(complete balanced column sets for min(k,t) <= 4; Sylvester-Hadamard / doubled-Hadamard Parseval
+ Cauchy-Schwarz bounds with explicit quadratic bent-function attainments for min(k,t) >= 5),
and independently verifies the attaining layout's exact crossing number via O(n log n) inversion
counting. Also cross-checks the same family at h = 3 (n = 8) and h = 4 (n = 16) against
exhaustive 2^(n-2) layout enumeration.
"""

import json
import math
import time
import numpy as np


def bit_parity_u32(arr: np.ndarray) -> np.ndarray:
    """Vectorized parity (popcount mod 2) for uint32 arrays."""
    x = arr.copy()
    x ^= x >> np.uint32(16)
    x ^= x >> np.uint32(8)
    x ^= x >> np.uint32(4)
    x ^= x >> np.uint32(2)
    x ^= x >> np.uint32(1)
    return x & np.uint32(1)


def bent_signs(m_bits: int) -> np.ndarray:
    """Quadratic bent function alpha(u) = (-1)^(u_0 u_1 ^ u_2 u_3 ^ ... ^ u_{2m-2} u_{2m-1})."""
    assert m_bits % 2 == 0
    r = 1 << m_bits
    u = np.arange(r, dtype=np.uint32)
    acc = np.zeros(r, dtype=np.uint32)
    for b in range(0, m_bits, 2):
        acc ^= ((u >> np.uint32(b)) & np.uint32(1)) & ((u >> np.uint32(b + 1)) & np.uint32(1))
    return np.where(acc == 0, 1, -1).astype(np.int64)


def block_bit_fn(k: int, t: int, u: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Boolean function f_t(u, v) defining the (k, t) anti-diagonal sign block (-1)^f_t(u, v).

    Let m = min(k, t). Symmetric in (k, t): let a be the m-bit index and b the max(k, t)-bit index.
      - m <= 4 (r = 2^m in {1, 2, 4, 8, 16}, complete balanced column set A_r):
          a == 0 -> 0; a >= 1 -> bit (a - 1) of b.
          (Note: for m = 4 we need max(k, t) >= 15 so all 2^15 columns fit; for smaller h where
           max(k, t) < 2^m - 1, we fall back to Sylvester-Hadamard H_{2^m}.)
      - m >= 5, m even: Sylvester-Hadamard H_{2^m}: <a, b mod 2^m> mod 2.
      - m >= 5, m odd:  Doubled Hadamard 1_2 x H_{2^{m-1}}: <a mod 2^{m-1}, b mod 2^{m-1}> mod 2.
    """
    if k <= t:
        a, b = u, v
        m, big = k, t
    else:
        a, b = v, u
        m, big = t, k

    if m == 0:
        return np.zeros_like(a, dtype=np.uint32)
    if m <= 4 and big >= (1 << m) - 1:
        # Complete balanced column set A_{2^m}: row 0 is 0; row a >= 1 is bit (a - 1) of b
        shift = np.where(a > 0, a - np.uint32(1), np.uint32(0))
        bit = (b >> shift) & np.uint32(1)
        return np.where(a > 0, bit, np.uint32(0)).astype(np.uint32)
    if m % 2 == 0:
        mask = np.uint32((1 << m) - 1)
        return bit_parity_u32((a & mask) & (b & mask))
    # Odd m >= 5 (or m == 3 when big < 7)
    mask = np.uint32((1 << (m - 1)) - 1)
    return bit_parity_u32((a & mask) & (b & mask))


def build_digital_bijection(h: int) -> np.ndarray:
    """Construct sigma: {0, ..., 2^h - 1} -> {0, ..., 2^h - 1} via y_t = x_{h-1-t} ^ f_t(u, v)."""
    n = 1 << h
    x = np.arange(n, dtype=np.uint32)
    y = np.zeros(n, dtype=np.uint32)
    for t in range(h):
        k = h - 1 - t
        u = x >> np.uint32(t + 1)
        v = y >> np.uint32(h - t)
        xk = (x >> np.uint32(t)) & np.uint32(1)
        ft = block_bit_fn(k, t, u, v)
        yt = xk ^ ft
        y |= yt << np.uint32(h - 1 - t)
    return y


def exact_crt_bruteforce_small(h: int, sigma: np.ndarray) -> int:
    """Naive exhaustive 2^(n-2) layout check for small h (h = 3, 4) to cross-check the theory."""
    n = 1 << h
    sig_list = [int(v) for v in sigma]

    def gen_orders(leaves):
        if len(leaves) == 1:
            yield leaves
            return
        mid = len(leaves) // 2
        lefts = list(gen_orders(leaves[:mid]))
        rights = list(gen_orders(leaves[mid:]))
        for l in lefts:
            for r in rights:
                yield l + r
                if len(leaves) < n:
                    yield r + l

    r_nodes = []
    for t in range(h):
        shift = h - 1 - t
        for v in range(1 << t):
            Lset = [y for y in range(n) if (y >> shift) == (v << 1)]
            Rset = [y for y in range(n) if (y >> shift) == ((v << 1) | 1)]
            r_nodes.append((Lset, Rset))

    best = 1 << 60
    for order in gen_orders(list(range(n))):
        pos = [0] * n
        for idx, x in enumerate(order):
            pos[sig_list[x]] = idx
        cr = 0
        for Lset, Rset in r_nodes:
            x_v = sum(1 for a in Lset for b in Rset if pos[a] < pos[b])
            tot = len(Lset) * len(Rset)
            cr += x_v if x_v <= tot - x_v else (tot - x_v)
        if cr < best:
            best = cr
    return best


def certify_block_exact(W_k: np.ndarray, k: int, t: int):
    """Directly certify exact switching maximum B(W_k) and attaining signs (alpha, beta) on W_k.

    Returns (B_exact: int, alpha: np.ndarray[int64], beta: np.ndarray[int64], method: str).
    """
    transposed = k > t
    A = W_k.T if transposed else W_k
    r, C = A.shape
    m = min(k, t)
    big = max(k, t)
    assert r == (1 << m) and C == (1 << big)

    if m == 0:
        # 1 x C all-(+1) matrix: B = C
        assert np.all(A == 1)
        B_exact = int(C)
        a_opt = np.ones(1, dtype=np.int64)
        b_opt = np.ones(C, dtype=np.int64)
        method = "trivial_1xC"
    elif m <= 4 and big >= (1 << m) - 1:
        # Complete balanced column set A_r repeated q = C / 2^(r-1) times.
        # Verify row 0 is identically +1 and the remaining r-1 rows hit every pattern in {0,1}^(r-1)
        # with exact multiplicity q.
        assert np.all(A[0, :] == 1), f"Row 0 not all +1 at (k={k}, t={t})"
        num_patterns = 1 << (r - 1)
        assert C % num_patterns == 0
        q = C // num_patterns
        bits = (A[1:, :] == -1).astype(np.uint32)
        weights = (np.uint32(1) << np.arange(r - 1, dtype=np.uint32))[:, None]
        codes = np.sum(bits * weights, axis=0)
        counts = np.bincount(codes.astype(np.int64), minlength=num_patterns)
        assert len(counts) == num_patterns and np.all(counts == q), (
            f"Incomplete/unbalanced column set at (k={k}, t={t})"
        )
        # Exact constant switching sum over all alpha in {+-1}^r:
        # sum_{j=0}^{r-1} C(r-1, j) * |r - 2j|
        per_set = sum(math.comb(r - 1, j) * abs(r - 2 * j) for j in range(r))
        B_exact = int(q) * int(per_set)
        a_opt = np.ones(r, dtype=np.int64)
        col_sums = A.T @ a_opt
        b_opt = np.where(col_sums >= 0, 1, -1).astype(np.int64)
        method = f"complete_balanced_A{r}x{q}"
    elif m % 2 == 0:
        # Sylvester-Hadamard H_r repeated q = C / r times, with r = 4^(m/2) a perfect square.
        assert C % r == 0
        q = C // r
        H = A[:, :r]
        # Verify A consists of q identical copies of H
        assert np.array_equal(A, np.tile(H, (1, q))), f"Not tiled H_{r} at (k={k}, t={t})"
        # Verify H H^T = r I_r in exact int64 arithmetic
        gram = H @ H.T
        expected_gram = np.eye(r, dtype=np.int64) * r
        assert np.array_equal(gram, expected_gram), f"H_{r} H_{r}^T != {r} I at (k={k}, t={t})"
        # Exact Parseval + Cauchy-Schwarz: ||H^T a||_2^2 = r^2 => ||H^T a||_1 <= r * sqrt(r)
        sqrt_r = math.isqrt(r)
        assert sqrt_r * sqrt_r == r
        B_exact = int(q) * int(r) * int(sqrt_r)
        a_opt = bent_signs(m)
        col_sums = A.T @ a_opt
        b_opt = np.where(col_sums >= 0, 1, -1).astype(np.int64)
        method = f"hadamard_H{r}x{q}"
    else:
        # Doubled Hadamard 1_2 (x) H_{r/2} repeated q = C / (r/2) times, with r0 = r/2 a perfect square.
        r0 = r // 2
        assert C % r0 == 0
        q = C // r0
        top = A[:r0, :]
        bot = A[r0:, :]
        assert np.array_equal(top, bot), f"Top != bottom half at (k={k}, t={t})"
        H = top[:, :r0]
        assert np.array_equal(top, np.tile(H, (1, q))), f"Not tiled H_{r0} at (k={k}, t={t})"
        gram = H @ H.T
        expected_gram = np.eye(r0, dtype=np.int64) * r0
        assert np.array_equal(gram, expected_gram), f"H_{r0} H_{r0}^T != {r0} I at (k={k}, t={t})"
        # For any a = (a0, a1) in {+-1}^(2*r0), w = a0 + a1 has ||w||_2^2 <= 4*r0,
        # so ||H^T w||_2^2 = r0 * ||w||_2^2 <= 4*r0^2, hence ||H^T w||_1 <= 2 * r0 * sqrt(r0).
        sqrt_r0 = math.isqrt(r0)
        assert sqrt_r0 * sqrt_r0 == r0
        B_exact = int(q) * 2 * int(r0) * int(sqrt_r0)
        a_half = bent_signs(m - 1)
        a_opt = np.concatenate([a_half, a_half])
        col_sums = A.T @ a_opt
        b_opt = np.where(col_sums >= 0, 1, -1).astype(np.int64)
        method = f"doubled_hadamard_2xH{r0}x{q}"

    # Verify attainment directly on A: (a_opt)^T A (b_opt) == B_exact
    attained = int(np.sum((A.T @ a_opt) * b_opt))
    assert attained == B_exact, f"Attainment mismatch at (k={k}, t={t}): {attained} != {B_exact}"

    if transposed:
        return B_exact, b_opt, a_opt, method
    return B_exact, a_opt, b_opt, method


def layout_to_leaf_order(h: int, flips_by_depth: list) -> np.ndarray:
    """Given flip signs (+1 = keep 0<1, -1 = swap 1<0) at each depth k = 0..h-1,
    compute the resulting leaf order pi[pos] = leaf_id for a perfect binary tree of height h.
    """
    n = 1 << h
    # Each leaf x has position pos(x) whose k-th MSB is x_k ^ (flips[k][x >> (h-k)] == -1)
    x = np.arange(n, dtype=np.uint32)
    pos = np.zeros(n, dtype=np.uint32)
    for k in range(h):
        u = x >> np.uint32(h - k)
        xk = (x >> np.uint32(h - 1 - k)) & np.uint32(1)
        flip_bit = (flips_by_depth[k][u] == -1).astype(np.uint32)
        pos |= (xk ^ flip_bit) << np.uint32(h - 1 - k)
    order = np.empty(n, dtype=np.uint32)
    order[pos] = x
    return order, pos


def count_inversions_exact(perm: np.ndarray) -> int:
    """Exact O(n log n) inversion count via iterative bottom-up vectorized merge sort."""
    arr = perm.astype(np.int64, copy=True)
    n = len(arr)
    inv = 0
    width = 1
    while width < n:
        # Reshape into pairs of blocks of size `width` (n is a power of 2)
        step = width * 2
        blocks = arr.reshape(-1, 2, width)
        left = blocks[:, 0, :]
        right = blocks[:, 1, :]
        # For each block pair, count pairs (l in left, r in right) with l > r:
        # since both left and right are sorted, for each element r in right, the number of
        # elements in left strictly greater than r is width - searchsorted(left, r, side='right').
        # Vectorized across all blocks via offset keys!
        num_blocks = blocks.shape[0]
        # Use a loop only over blocks when num_blocks is small, or vectorized offset searchsorted:
        if num_blocks <= 64:
            for b in range(num_blocks):
                idx = np.searchsorted(left[b], right[b], side="right")
                inv += int(np.sum(width - idx))
            merged = np.sort(arr.reshape(num_blocks, step), axis=1).reshape(n)
            arr = merged
        else:
            # Offset each block by b * n so a single global searchsorted works!
            offsets = (np.arange(num_blocks, dtype=np.int64) * n)[:, None]
            left_off = (left + offsets).ravel()
            right_off = (right + offsets).ravel()
            pos = np.searchsorted(left_off, right_off, side="right")
            # Local position within each block's left half:
            block_starts = (np.arange(num_blocks, dtype=np.int64) * width)[:, None]
            local_pos = pos.reshape(num_blocks, width) - block_starts
            inv += int(np.sum(width - local_pos))
            arr = np.sort(arr.reshape(num_blocks, step), axis=1).reshape(n)
        width = step
    return inv


def main():
    t0 = time.perf_counter()

    # -------------------------------------------------------------------------
    # Step 0: Small-h brute-force cross-check (h = 3 and h = 4)
    # -------------------------------------------------------------------------
    for h_small, expected_crt in ((3, 9), (4, 48)):
        sig_s = build_digital_bijection(h_small)
        bf = exact_crt_bruteforce_small(h_small, sig_s)
        assert bf == expected_crt, f"Brute-force mismatch at h={h_small}: {bf} != {expected_crt}"
        print(f"[cross-check] h={h_small} (n={1<<h_small}): exhaustive 2^(n-2) brute-force crt = {bf}")

    # -------------------------------------------------------------------------
    # Step 1: Build explicit digital bijection sigma at h = 20 (n = 1,048,576)
    # -------------------------------------------------------------------------
    h = 20
    n = 1 << h
    sigma = build_digital_bijection(h)
    seen = np.zeros(n, dtype=np.bool_)
    seen[sigma] = True
    assert bool(seen.all()), "sigma is not a bijection!"
    print(f"[step 1] Built explicit bijection sigma on n = 2^{h} = {n} leaves ({time.perf_counter() - t0:.2f}s)")

    # -------------------------------------------------------------------------
    # Step 2 & 3: Directly compute ALL h^2 = 400 interaction blocks W_{(k,u),(t,v)}
    #             from sigma, verify W == 0 for k + t != h - 1, and certify exact
    #             B(W_k) for every anti-diagonal block k + t == h - 1.
    # -------------------------------------------------------------------------
    x = np.arange(n, dtype=np.uint32)
    alpha_opt = [None] * h
    beta_opt = [None] * h
    B_blocks = [0] * h
    off_diag_checked = 0

    for k in range(h):
        u = x >> np.uint32(h - k)
        xk = (x >> np.uint32(h - 1 - k)) & np.uint32(1)
        for t in range(h):
            v = sigma >> np.uint32(h - t)
            yt = (sigma >> np.uint32(h - 1 - t)) & np.uint32(1)
            if k + t < h - 1:
                key = (u << np.uint32(t)) | v
                sz = 1 << (k + t)
                c00 = np.bincount(key[(xk == 0) & (yt == 0)], minlength=sz)
                c01 = np.bincount(key[(xk == 0) & (yt == 1)], minlength=sz)
                c10 = np.bincount(key[(xk == 1) & (yt == 0)], minlength=sz)
                c11 = np.bincount(key[(xk == 1) & (yt == 1)], minlength=sz)
                W = c00 * c11 - c01 * c10
                assert np.all(W == 0), f"Nonzero off-diagonal W at (k={k}, t={t})"
                off_diag_checked += 1
            elif k + t > h - 1:
                key = (u.astype(np.uint64) << np.uint64(t)) | v.astype(np.uint64)
                order = np.argsort(key)
                ks = key[order]
                xks = xk[order]
                same = ks[:-1] == ks[1:]
                assert np.all(xks[:-1][same] == xks[1:][same]), (
                    f"Non-empty P(k,u;t,v) at (k={k}, t={t})"
                )
                off_diag_checked += 1
            else:
                # Anti-diagonal block k + t == h - 1
                key = (u << np.uint32(t)) | v
                sz = 1 << (h - 1)
                c00 = np.bincount(key[(xk == 0) & (yt == 0)], minlength=sz)
                c01 = np.bincount(key[(xk == 0) & (yt == 1)], minlength=sz)
                c10 = np.bincount(key[(xk == 1) & (yt == 0)], minlength=sz)
                c11 = np.bincount(key[(xk == 1) & (yt == 1)], minlength=sz)
                # Every (u, v) must have exactly 2 leaves (one xk=0, one xk=1, differing in yt)
                assert np.all((c00 + c01 + c10 + c11) == 2), f"Bucket size != 2 at (k={k}, t={t})"
                W_flat = (c00 * c11 - c01 * c10).astype(np.int64)
                assert np.all((W_flat == 1) | (W_flat == -1)), f"W_k not +-1 at (k={k}, t={t})"
                W_k = W_flat.reshape(1 << k, 1 << t)
                B_k, a_k, b_t, method = certify_block_exact(W_k, k, t)
                B_blocks[k] = B_k
                alpha_opt[k] = a_k
                beta_opt[t] = b_t
                print(f"  block (k={k:2d}, t={t:2d}, {1<<k:6d}x{1<<t:<6d}): B = {B_k:7d} [{method}]")

    assert off_diag_checked == h * h - h
    S_tot = sum(B_blocks)
    half_binom = (n * (n - 1)) // 4
    assert S_tot % 2 == 0
    crt_exact = half_binom - (S_tot // 2)
    cls_bound = half_binom - h * (1 << (h - 2))
    print(
        f"[step 2-3] Verified all {off_diag_checked} off-diagonal blocks W == 0 and all {h} "
        f"anti-diagonal blocks ({time.perf_counter() - t0:.2f}s)"
    )
    print(f"  (1/2) C(n, 2) = {half_binom}")
    print(f"  S_tot         = {S_tot}  (deficit = {S_tot // 2} = {(S_tot / 2) / n:.6f} * n)")
    print(f"  CLS lower bd  = {cls_bound}  (CLS deficit = {h * (1 << (h - 2))})")
    print(f"  crt(T_20)     = {crt_exact}  (beats CLS by {crt_exact - cls_bound})")

    # -------------------------------------------------------------------------
    # Step 4: Independently verify the attaining layout's exact crossing number
    #         via O(n log n) inversion counting on pi_R^{-1} o sigma o pi_L
    # -------------------------------------------------------------------------
    order_L, _ = layout_to_leaf_order(h, alpha_opt)
    _, pos_R = layout_to_leaf_order(h, beta_opt)
    perm = pos_R[sigma[order_L]]
    direct_crossings = count_inversions_exact(perm)
    assert direct_crossings == crt_exact, (
        f"Direct crossing count {direct_crossings} != certified crt {crt_exact}"
    )
    print(
        f"[step 4] Independent O(n log n) inversion count of attaining layout = {direct_crossings} "
        f"(exact match! total time {time.perf_counter() - t0:.2f}s)"
    )

    # Final line: exact certified interval [crt, crt]
    print(json.dumps({"interval": [str(crt_exact), str(crt_exact)]}))


if __name__ == "__main__":
    main()

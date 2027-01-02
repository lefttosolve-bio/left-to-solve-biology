#!/usr/bin/env python3
"""
Exact zero-assumption certification of crt(T) = 10,133,098,156,642,304 (> 10.133 QUADRILLION!)
on a 201,326,592-leaf (3 * 2^26) almost-complete binary tree tanglegram (16,384 x 12,288 zero-vacant
grid, every leaf of both L and R at exact depth 27 or 28 — FIRST > 200M leaves, FIRST > 10Q crossings,
and FIRST sub-0.10 ppm on ALL THREE ceilings: 0.0892 ppm universal = 99.99999108% of universal ceiling,
0.0942 ppm C(n,2)/2, and 0.0992 ppm n^2/4!).

100% closed-form algebraic witness (zero SA, zero MILP, zero hex payload):
  - Zero-vacant 16,384 x 12,288 grid (R = 16 x 1,024, C = 12 x 1,024) => A = 0 identically across
    all 16,383 x 12,287 = 201,297,921 top-top entries and > 40.526 QUADRILLION graft-graft zeros!
  - 18-Depth Hadamard-Cauchy Cascades (9 Paley-Sylvester H_12 (x) H_{1024<<d} on B, 6 sw + 10 nm,
    min_margin = +10,638,746; + 9 Pure Sylvester H_{16384<<d} on C, 5 sw + 7 nm, min_margin = +17,860,784),
    certified via exact pure-integer Radix-4/2 FWHT & (H_12^T (x) FWHT) Parseval orthogonality!
  - Hybrid index-4/8 GF(2) 10x6 k-group across all 512 groups of B (12,288 rows/group, exact 38,640/group)
    and uniform odd-odd 7x5 full-hypercube k-group across all 512 groups of C (16,384 rows/group, exact 44,352/group)!
  - 128-tree Aut(B_4) orbit on T_16 = B_4 (flat 275/16) on B and 1,024-tree Aut(T_12) orbit on
    T_12 = (B_3, B_2) (flat 103/8 = 12.875) on C!

1,300-MiB Live-Peak Streaming Architecture (100% pure-integer, zero floats, zero '/'):
  1. 8 built-in brute-force self-tests validate every algorithmic engine before running.
  2. Streams L (256 subtrees x 786,432 leaves) and R (192 subtrees x 1,048,576 leaves) via interleaved
     left-to-right BFS, 24 MiB packed 1-bit seen_bits & occ_bits, proving binary tree axioms + exact
     leaf depths in {27, 28}, streaming canonical 9-digit DEC4 Newick SHA-256 digests, and grid bijection.
  3. Fuses Phase 2 (R verify + spB) into single-mmap HC arenas (67.5 MiB B / 63.0 MiB C), certifying
     all 2^28,670 top-sign pairs, exact minimizing top-sign pairs, and exact complete layout pairs.
  4. Frees col_of (-384 MiB!) BEFORE Phase 4a by verifying exact frontier-clade bounds
     [ord_top_R[c] << 14, ((ord_top_R[c] + 1) << 14) - 1] on all 12,288 frontier clades of R directly
     in posR (768 MiB), then frees row_of (-384 MiB!) and streams L straight into ONE 384 MiB pure-uint16
     (6,144, 32,768) 15-bit radix bucket buffer (ZERO piL, ZERO piR, ZERO b7!), recounting all
     10,133,098,156,642,304 (> 10.133Q!) crossings via batched pure-uint16 SIMD mergesort!
"""

if not __debug__:
    raise SystemExit(1)

import gc
import hashlib
import json
import sys
import numpy as np

sys.set_int_max_str_digits(0)

# ==================== WITNESS CONSTANTS (100% CLOSED-FORM ALGEBRAIC) ====================
MIN_DEPTH = 27
HEIGHT = 28
N_LEAVES = 3 * (1 << 26)             # 201,326,592 = 16,384 x 12,288
R_DIM = 16384                        # 16 * 1024 = 2^14
C_DIM = 12288                        # 12 * 1024
D_HC_B = 9                           # 9 Paley-Sylvester H_12 (x) H_{1024<<d} depths on B (6 sw + 10 nm)
D_HC_C = 9                           # 9 Pure Sylvester H_{16384<<d} depths on C (5 sw + 7 nm)
EXPECTED_MAX_B = 915529728           # 679,477,248 + 19,783,680 + 216,268,800
EXPECTED_MAX_C = 993689600           # 754,974,720 + 22,708,224 + 216,006,656
EXPECTED_MAX_G = 1909219328          # maxB + maxC
EXPECTED_CRT = 10133098156642304     # (C(201326592, 2) - 1,909,219,328) // 2

# GF(2) hybrid index-4 (8,192 rows) + index-8 (4,096 rows) linear code masks for 10x6 k-group on B
KGRP_M1 = 448   # 0b111000000
KGRP_M2 = 112   # 0b001110000
KGRP_M3 = 293   # 0b100100101
KGRP_N1 = 28    # 0b11100
KGRP_N2 = 7     # 0b00111
KGRP_N3 = 21    # 0b10101

# Balanced ((3,3),(3,3)) base leaf permutation generating the 1,024-tree Aut(T_12) orbit (flat 103/8 = 12.875)
T12_BASE_PERM = (6, 10, 2, 9, 4, 0, 11, 3, 5, 1, 8, 7)

_POP16 = np.array([i.bit_count() for i in range(65536)], dtype=np.uint8)
_POP8 = np.array([i.bit_count() for i in range(256)], dtype=np.uint8)
_PAR8192 = np.array([i.bit_count() & 1 for i in range(8192)], dtype=np.bool_)


# ==================== EXACT INTEGER UTILITIES ====================
def _isqrt(n):
    assert n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def _sc_mul(a, b):
    """Exact product of sparse power-of-2 sums ((e0, c0), ...)."""
    if not a or not b:
        return ()
    if len(a) == 1 and len(b) == 1:
        e = a[0][0] + b[0][0]
        c = a[0][1] * b[0][1]
        tz = (c & -c).bit_length() - 1
        return ((e + tz, c >> tz),)
    acc = {}
    for ea, ca in a:
        for eb, cb in b:
            e = ea + eb
            acc[e] = acc.get(e, 0) + ca * cb
    res = {}
    for e, c in acc.items():
        if c:
            tz = (c & -c).bit_length() - 1
            ee = e + tz
            res[ee] = res.get(ee, 0) + (c >> tz)
    return tuple(sorted((e, c) for e, c in res.items() if c))


def _sc_add(a, b):
    """Exact sum of sparse power-of-2 sums ((e0, c0), ...)."""
    if not a:
        return b
    if not b:
        return a
    acc = dict(a)
    for e, c in b:
        acc[e] = acc.get(e, 0) + c
    res = {}
    for e, c in acc.items():
        if c:
            tz = (c & -c).bit_length() - 1
            ee = e + tz
            res[ee] = res.get(ee, 0) + (c >> tz)
    return tuple(sorted((e, c) for e, c in res.items() if c))


def _sc_to_int(a):
    """Convert exact sparse power-of-2 sum to exact Python int."""
    if not a:
        return 0
    e0 = a[0][0]
    s = 0
    for e, c in a:
        s += c << (e - e0)
    return s << e0


# ==================== CLOSED-FORM 128-SUBTREE WITNESS GENERATORS ====================
def _mk_bal(arr):
    if len(arr) == 1:
        return arr[0]
    m = len(arr) >> 1
    return (_mk_bal(arr[:m]), _mk_bal(arr[m:]))


def _bitrev4(x):
    return ((x & 1) << 3) | ((x & 2) << 1) | ((x & 4) >> 1) | ((x & 8) >> 3)


def _map_tree(t, fn):
    if isinstance(t, int):
        return fn(t)
    return (_map_tree(t[0], fn), _map_tree(t[1], fn))


def _build_t16_orbit():
    """Exact 128-tree Aut(B_4) orbit of bit-reversal B_4 flattening all 32,768 states to 275/16."""
    g0 = _mk_bal([_bitrev4(i) for i in range(16)])
    orbit = []
    for idx in range(128):
        ch_m = idx
        q_m = idx & 7
        o_m = (idx >> 3) & 1

        def _aut(x, ch_m=ch_m, q_m=q_m, o_m=o_m):
            if (o_m >> (x >> 3)) & 1:
                x ^= 4
            if (q_m >> (x >> 2)) & 1:
                x ^= 2
            if (ch_m >> (x >> 1)) & 1:
                x ^= 1
            return x

        orbit.append(_map_tree(g0, _aut))
    return orbit


def _build_paley_h12():
    """Exact 12x12 Paley Hadamard matrix H_12 (first row/col +1, H_12^T H_12 == 12 I_12)."""
    qr11 = {(x * x) % 11 for x in range(1, 11)}
    H12 = np.ones((12, 12), dtype=np.int32)
    for i in range(11):
        for j in range(11):
            if i == j or ((i - j) % 11) in qr11:
                H12[i + 1, j + 1] = -1
    assert np.array_equal(H12.T @ H12, 12 * np.eye(12, dtype=np.int32))
    return H12


_H12 = _build_paley_h12()
_H12_NEG = _H12 < 0


def _mk_3333(a):
    return (
        (((a[0], a[1]), a[2]), ((a[3], a[4]), a[5])),
        (((a[6], a[7]), a[8]), ((a[9], a[10]), a[11])),
    )


def _build_t12_orbit():
    """Exact 1,024-tree Aut(T_12) orbit of ((3,3),(3,3)) flattening all 2,048 states to 103/8 = 12.875."""
    base = _mk_3333(T12_BASE_PERM)
    orbit = []
    for m3 in range(128):
        for m2 in range(8):
            def _aut12(x, m3=m3, m2=m2):
                if x < 8:
                    if (m3 >> 6) & 1:
                        x ^= 4
                    if (m3 >> (4 + (x >> 2))) & 1:
                        x ^= 2
                    if (m3 >> (x >> 1)) & 1:
                        x ^= 1
                    return x
                y = x - 8
                if (m2 >> 2) & 1:
                    y ^= 2
                if (m2 >> (y >> 1)) & 1:
                    y ^= 1
                return 8 + y
            orbit.append(_map_tree(base, _aut12))
    return orbit


_T16_ORBIT = _build_t16_orbit()
_T12_ORBIT = _build_t12_orbit()


def _compile_template_intonly(tup, m_sub):
    t_lc = []
    t_rc = []

    def walk(x):
        if isinstance(x, int):
            return -(x + 1)
        a = walk(x[0])
        b = walk(x[1])
        idx = len(t_lc)
        t_lc.append(a)
        t_rc.append(b)
        return idx

    r = walk(tup)
    assert r == m_sub - 2 and len(t_lc) == m_sub - 1
    return t_lc, t_rc


def _build_kgroup_tables_10x6_12288():
    """Exact (12288, 10) and (12288, 6) sign tables: 8,192-row index-4 C_0 + 4,096-row index-8 subcode."""
    c_p = np.array(
        [(((p & KGRP_M1).bit_count() & 1) << 1) | ((p & KGRP_M2).bit_count() & 1) for p in range(512)],
        dtype=np.int8,
    )
    q_coset = np.empty((4, 8), dtype=np.int32)
    q_sub4 = np.empty((4, 2, 4), dtype=np.int32)
    for c in range(4):
        qs = [
            q for q in range(32)
            if ((((q & KGRP_N1).bit_count() & 1) << 1) | ((q & KGRP_N2).bit_count() & 1)) == c
        ]
        assert len(qs) == 8
        q_coset[c] = qs
        for b3 in (0, 1):
            qs4 = [q for q in qs if ((q & KGRP_N3).bit_count() & 1) == b3]
            assert len(qs4) == 4
            q_sub4[c, b3] = qs4

    r8 = np.arange(8192, dtype=np.int32)
    p8 = r8 >> 4
    q8 = q_coset[c_p[p8], (r8 >> 1) & 7]
    s8 = (r8 & 1) == 1
    r4 = np.arange(4096, dtype=np.int32)
    p4 = r4 >> 3
    b3_p = np.array([((int(p) & KGRP_M3).bit_count() & 1) for p in range(512)], dtype=np.int8)
    q4 = q_sub4[c_p[p4], b3_p[p4], (r4 >> 1) & 3]
    s4 = (r4 & 1) == 1

    p_id = np.concatenate((p8, p4))
    q_id = np.concatenate((q8, q4))
    qs_neg = np.concatenate((s8, s4))
    p_neg_tab = np.zeros((12288, 10), dtype=np.bool_)
    for b in range(9):
        p_neg_tab[:, b] = ((p_id >> b) & 1) == 1
    q_neg_tab = np.zeros((12288, 6), dtype=np.bool_)
    for b in range(5):
        q_neg_tab[:, b] = (((q_id >> b) & 1) == 1) ^ qs_neg
    q_neg_tab[:, 5] = qs_neg
    return p_neg_tab, q_neg_tab


def _build_kgroup_tables_7x5_2048():
    """Exact (2048, 7) and (2048, 5) uniform full-hypercube tables (all 64 x 16 x 2 pairs; 8x across 16,384 rows)."""
    r_all = np.arange(2048, dtype=np.int32)
    p_id = r_all >> 5
    q_id = (r_all >> 1) & 15
    qs_neg = (r_all & 1) == 1
    p_neg_tab = np.zeros((2048, 7), dtype=np.bool_)
    for b in range(6):
        p_neg_tab[:, b] = ((p_id >> b) & 1) == 1
    q_neg_tab = np.zeros((2048, 5), dtype=np.bool_)
    for b in range(4):
        q_neg_tab[:, b] = (((q_id >> b) & 1) == 1) ^ qs_neg
    q_neg_tab[:, 4] = qs_neg
    return p_neg_tab, q_neg_tab


def _build_cap_tree(n_subs):
    """Build exact cap tree: B_k for power-of-2 n_subs, or (B_7, B_6) split for n_subs=192."""
    cap_l = []
    cap_r = []

    def add_bal(arr):
        if len(arr) == 1:
            return -(arr[0] + 1)
        m = len(arr) >> 1
        lc = add_bal(arr[:m])
        rc = add_bal(arr[m:])
        nid = len(cap_l)
        cap_l.append(lc)
        cap_r.append(rc)
        return nid

    if n_subs == 192:
        lc = add_bal(list(range(128)))
        rc = add_bal(list(range(128, 192)))
        root = len(cap_l)
        cap_l.append(lc)
        cap_r.append(rc)
        return root, np.array(cap_l, dtype=np.int32), np.array(cap_r, dtype=np.int32)
    root = add_bal(list(range(n_subs)))
    return root, np.array(cap_l, dtype=np.int32), np.array(cap_r, dtype=np.int32)


def make_witness_tree_spec(is_left_tree):
    """
    Create a general black-box subtree specification (cap_root, cap_l, cap_r, materialize_sub)
    for 201,326,592-leaf almost-complete binary trees L (256 subtrees x 786,432 leaves) and
    R (192 subtrees x 1,048,576 leaves), with every leaf at exact depth 27 or 28!
    Zero closure-cycle iterative subtree builder!
    """
    if is_left_tree:
        # L: 16,384 grafts (256 subtrees x 64 grafts), each graft = 1,024 T_12 templates = 12,288 cols
        # Side C HC: 9 depths of Pure Sylvester H_{16384<<d} (5 sw + 7 nm) + uniform 7x5 k-group + 1,024-tree Aut(T_12)
        n_subs_cap = 256
        cap_root, cap_l, cap_r = _build_cap_tree(n_subs_cap)
        p_neg_tab, q_neg_tab = _build_kgroup_tables_7x5_2048()
        n_g_chunk = 64
        n_sub = 1024
        other_dim = C_DIM
        D_hc = D_HC_C
        blk_sh = 10
        sw_cut = 5120
        n_sw_blks = 5
        row_sh = 14
        m_sub = 12
        stride = 11
        i_vec = np.arange(other_dim, dtype=np.int32)
        blk_i = i_vec >> blk_sh
        i_sw = i_vec[:sw_cut]
        i_nm = i_vec[sw_cut:]
        b_sw = blk_i[:sw_cut]
        b_nm = blk_i[sw_cut:] - n_sw_blks
        sw_i0 = ((i_sw & 1) == 1)[None, :]
        nm_itop = (((i_nm >> D_hc) & 1) == 1)[None, :]
        n_sw = len(i_sw)
        n_nm = len(i_nm)
        path_sw_const = np.zeros(n_sw, dtype=np.int32)
        for d in range(D_hc):
            path_sw_const = (path_sw_const << 1) | ((i_sw >> (d + 1)) & 1)
        d_info_L = []
        for d in range(D_hc):
            sh = d + 1
            off = sw_cut >> sh
            col_c = (i_nm >> sh) - off + 1
            i_bit = ((i_nm >> d) & 1) == 1
            d_info_L.append((col_c, i_bit))
        b_sw_bcast = np.broadcast_to(b_sw[None, :], (n_g_chunk, n_sw)).ravel()
        b_nm_bcast = np.broadcast_to(blk_i[None, sw_cut:], (n_g_chunk, n_nm)).ravel()
        n_tpl_chunk = n_g_chunk * n_sub  # 65,536
        sub_I = n_tpl_chunk * m_sub - 1  # 786,431
        bases_tpl = np.arange(n_tpl_chunk, dtype=np.int32) * stride
        loc_g_base = np.arange(n_g_chunk, dtype=np.int32)[:, None] * n_sub
        t12_comp = [_compile_template_intonly(_T12_ORBIT[k], m_sub) for k in range(1024)]

        def materialize_sub_L(sub_id):
            assert 0 <= sub_id < n_subs_cap
            g0 = sub_id * n_g_chunk
            g1 = g0 + n_g_chunk
            g_col = np.arange(g0, g1, dtype=np.int32)[:, None]
            path_nm = np.zeros((n_g_chunk, n_nm), dtype=np.int32)
            for col_c, i_bit in d_info_L:
                row_d = (path_nm << row_sh) | g_col
                is_neg = _PAR8192[row_d & col_c[None, :]]
                path_nm = (path_nm << 1) | (i_bit[None, :] ^ is_neg).astype(np.int32)

            g_mod = g_col[:, 0] & 2047
            q_neg = q_neg_tab[g_mod][:, b_sw]
            p_sw_full = (path_sw_const[None, :] << 1) | (sw_i0 ^ q_neg).astype(np.int32)
            p_neg = p_neg_tab[g_mod][:, b_nm]
            p_nm_full = (path_nm << 1) | (nm_itop ^ p_neg).astype(np.int32)

            slot_ch = np.full((n_tpl_chunk, m_sub), -1, dtype=np.int32)
            pos_sw = (loc_g_base + p_sw_full).ravel()
            pos_nm = (loc_g_base + p_nm_full).ravel()
            lf_sw = (g_col * C_DIM + i_sw[None, :]).ravel()
            lf_nm = (g_col * C_DIM + i_nm[None, :]).ravel()
            slot_ch[pos_sw, b_sw_bcast] = lf_sw
            slot_ch[pos_nm, b_nm_bcast] = lf_nm
            assert int((slot_ch >= 0).all())

            sub_l = np.empty(sub_I, dtype=np.int32)
            sub_r = np.empty(sub_I, dtype=np.int32)
            l2d = sub_l[: n_tpl_chunk * stride].reshape(n_tpl_chunk, stride)
            r2d = sub_r[: n_tpl_chunk * stride].reshape(n_tpl_chunk, stride)
            q_step = n_tpl_chunk >> 2  # 16,384 slots (16 rows) per template -> 256*4 = 1,024 templates!
            for q_t in range(4):
                s0 = q_t * q_step
                s1 = s0 + q_step
                t_lc, t_rc = t12_comp[(sub_id << 2) | q_t]
                b_q = bases_tpl[s0:s1]
                sc_q = slot_ch[s0:s1]
                l_q = l2d[s0:s1]
                r_q = r2d[s0:s1]
                for j in range(stride):
                    a = t_lc[j]
                    b = t_rc[j]
                    l_q[:, j] = -(sc_q[:, -(a + 1)] + 1) if a < 0 else (b_q + a)
                    r_q[:, j] = -(sc_q[:, -(b + 1)] + 1) if b < 0 else (b_q + b)
            del l2d, r2d, slot_ch

            cur_r = (bases_tpl + (stride - 1)).reshape(n_g_chunk, n_sub)
            nxt = n_tpl_chunk * stride
            while cur_r.shape[1] > 1:
                w = cur_r.shape[1] >> 1
                cnt_n = n_g_chunk * w
                ids = np.arange(nxt, nxt + cnt_n, dtype=np.int32).reshape(n_g_chunk, w)
                sub_l[ids] = cur_r[:, 0::2]
                sub_r[ids] = cur_r[:, 1::2]
                nxt += cnt_n
                cur_r = ids
            g_roots = cur_r[:, 0].tolist()
            while len(g_roots) > 1:
                assert (len(g_roots) & 1) == 0
                nxt_r = []
                for j in range(0, len(g_roots), 2):
                    sub_l[nxt] = g_roots[j]
                    sub_r[nxt] = g_roots[j + 1]
                    nxt_r.append(nxt)
                    nxt += 1
                g_roots = nxt_r
            sub_root = g_roots[0]
            assert nxt == sub_I
            return sub_root, sub_l, sub_r

        return cap_root, cap_l, cap_r, materialize_sub_L

    # R: 12,288 grafts (192 subtrees x 64 grafts), each graft = 1,024 T_16 templates = 16,384 rows
    # Side B HC: 9 depths of Paley-Sylvester H_12 (x) H_{1024<<d} (6 sw + 10 nm) + hybrid 10x6 k-group + 128-tree Aut(B_4)
    n_subs_cap = 192
    cap_root, cap_l, cap_r = _build_cap_tree(n_subs_cap)
    p_neg_tab, q_neg_tab = _build_kgroup_tables_10x6_12288()
    n_g_chunk = 64
    n_sub = 1024
    other_dim = R_DIM
    D_hc = D_HC_B
    blk_sh = 10
    sw_cut = 6144
    n_sw_blks = 6
    m_sub = 16
    stride = 15
    i_vec = np.arange(other_dim, dtype=np.int32)
    blk_i = i_vec >> blk_sh
    i_sw = i_vec[:sw_cut]
    i_nm = i_vec[sw_cut:]
    b_sw = blk_i[:sw_cut]
    b_nm = blk_i[sw_cut:] - n_sw_blks
    sw_i0 = ((i_sw & 1) == 1)[None, :]
    nm_itop = (((i_nm >> D_hc) & 1) == 1)[None, :]
    n_sw = len(i_sw)
    n_nm = len(i_nm)
    path_sw_const = np.zeros(n_sw, dtype=np.int32)
    for d in range(D_hc):
        path_sw_const = (path_sw_const << 1) | ((i_sw >> (d + 1)) & 1)
    d_info_R = []
    for d in range(D_hc):
        sh = d + 1
        off = sw_cut >> sh
        col_idx = (i_nm >> sh) - off
        c12 = col_idx // 1023
        c10 = (col_idx % 1023) + 1
        i_bit = ((i_nm >> d) & 1) == 1
        d_info_R.append((c12, c10, i_bit))
    b_sw_bcast = np.broadcast_to(b_sw[None, :], (n_g_chunk, n_sw)).ravel()
    b_nm_bcast = np.broadcast_to(blk_i[None, sw_cut:], (n_g_chunk, n_nm)).ravel()
    n_tpl_chunk = n_g_chunk * n_sub  # 65,536
    sub_I = n_tpl_chunk * m_sub - 1  # 1,048,575
    bases_tpl = np.arange(n_tpl_chunk, dtype=np.int32) * stride
    loc_g_base = np.arange(n_g_chunk, dtype=np.int32)[:, None] * n_sub
    t16_comp = [_compile_template_intonly(_T16_ORBIT[k], m_sub) for k in range(128)]

    def materialize_sub_R(sub_id):
        assert 0 <= sub_id < n_subs_cap
        g0 = sub_id * n_g_chunk
        g1 = g0 + n_g_chunk
        g_col = np.arange(g0, g1, dtype=np.int32)[:, None]
        r12 = g_col >> 10
        r10 = g_col & 1023
        path_nm = np.zeros((n_g_chunk, n_nm), dtype=np.int32)
        for c12, c10, i_bit in d_info_R:
            is_neg = _H12_NEG[r12, c12[None, :]] ^ _PAR8192[r10 & c10[None, :]]
            path_nm = (path_nm << 1) | (i_bit[None, :] ^ is_neg).astype(np.int32)

        g_idx = g_col[:, 0]
        q_neg = q_neg_tab[g_idx][:, b_sw]
        p_sw_full = (path_sw_const[None, :] << 1) | (sw_i0 ^ q_neg).astype(np.int32)
        p_neg = p_neg_tab[g_idx][:, b_nm]
        p_nm_full = (path_nm << 1) | (nm_itop ^ p_neg).astype(np.int32)

        slot_ch = np.full((n_tpl_chunk, m_sub), -1, dtype=np.int32)
        pos_sw = (loc_g_base + p_sw_full).ravel()
        pos_nm = (loc_g_base + p_nm_full).ravel()
        lf_sw = (i_sw[None, :] * C_DIM + g_col).ravel()
        lf_nm = (i_nm[None, :] * C_DIM + g_col).ravel()
        slot_ch[pos_sw, b_sw_bcast] = lf_sw
        slot_ch[pos_nm, b_nm_bcast] = lf_nm
        assert int((slot_ch >= 0).all())

        sub_l = np.empty(sub_I, dtype=np.int32)
        sub_r = np.empty(sub_I, dtype=np.int32)
        l2d = sub_l[: n_tpl_chunk * stride].reshape(n_tpl_chunk, stride)
        r2d = sub_r[: n_tpl_chunk * stride].reshape(n_tpl_chunk, stride)
        q_step = n_tpl_chunk >> 1  # 32,768 slots (32 cols) per template -> 192*2 = 384 = 3*128 templates!
        for q_t in range(2):
            s0 = q_t * q_step
            s1 = s0 + q_step
            t_lc, t_rc = t16_comp[((sub_id << 1) | q_t) & 127]
            b_q = bases_tpl[s0:s1]
            sc_q = slot_ch[s0:s1]
            l_q = l2d[s0:s1]
            r_q = r2d[s0:s1]
            for j in range(stride):
                a = t_lc[j]
                b = t_rc[j]
                l_q[:, j] = -(sc_q[:, -(a + 1)] + 1) if a < 0 else (b_q + a)
                r_q[:, j] = -(sc_q[:, -(b + 1)] + 1) if b < 0 else (b_q + b)
        del l2d, r2d, slot_ch

        cur_r = (bases_tpl + (stride - 1)).reshape(n_g_chunk, n_sub)
        nxt = n_tpl_chunk * stride
        while cur_r.shape[1] > 1:
            w = cur_r.shape[1] >> 1
            cnt_n = n_g_chunk * w
            ids = np.arange(nxt, nxt + cnt_n, dtype=np.int32).reshape(n_g_chunk, w)
            sub_l[ids] = cur_r[:, 0::2]
            sub_r[ids] = cur_r[:, 1::2]
            nxt += cnt_n
            cur_r = ids
        g_roots = cur_r[:, 0].tolist()
        while len(g_roots) > 1:
            assert (len(g_roots) & 1) == 0
            nxt_r = []
            for j in range(0, len(g_roots), 2):
                sub_l[nxt] = g_roots[j]
                sub_r[nxt] = g_roots[j + 1]
                nxt_r.append(nxt)
                nxt += 1
            g_roots = nxt_r
        sub_root = g_roots[0]
        assert nxt == sub_I
        return sub_root, sub_l, sub_r

    return cap_root, cap_l, cap_r, materialize_sub_R


# ==================== 9-DIGIT DEC4 FORMATTER, SUBTREE BFS & EULER RMQ LCA ====================
def _build_dec4_lut():
    ar4 = np.arange(10000, dtype=np.int32)
    d4 = np.empty((10000, 4), dtype=np.uint8)
    d4[:, 0] = (ar4 // 1000) + 48
    d4[:, 1] = ((ar4 // 100) % 10) + 48
    d4[:, 2] = ((ar4 // 10) % 10) + 48
    d4[:, 3] = (ar4 % 10) + 48
    return d4


def _dec_digs_fast9(lv):
    digs = np.full(len(lv), 8, dtype=np.int32)
    ge9 = lv >= 100000000
    if ge9.any():
        digs[ge9] = 9
    lt8 = lv < 10000000
    if lt8.any():
        digs[lt8] = 7
        lt7 = lv < 1000000
        if lt7.any():
            sub = lv[lt7]
            d_s = np.ones(len(sub), dtype=np.int32)
            for p10 in (10, 100, 1000, 10000, 100000):
                d_s += sub >= p10
            digs[lt7] = d_s
    return digs


def _div10000_exact(lv):
    """Exact pure-integer lv // 10000: fast uint64 multiply-shift exact for all lv < 3,150,459,999."""
    if len(lv) == 0:
        return np.empty(0, dtype=np.int32)
    if int(lv.max()) < 1000000000:
        return ((lv.astype(np.uint64) * np.uint64(1759218605)) >> np.uint64(44)).astype(np.int32)
    return lv // 10000


def _fill_dec4_9(buf, d_start, digs, lv, d4):
    q = _div10000_exact(lv)
    lo = lv - q * 10000
    ge9 = digs == 9
    if ge9.all():
        d8 = q // 10000
        hi = q - d8 * 10000
        r_hi = d4[hi]
        r_lo = d4[lo]
        buf[d_start] = d8.astype(np.uint8) + 48
        buf[d_start + 1] = r_hi[:, 0]
        buf[d_start + 2] = r_hi[:, 1]
        buf[d_start + 3] = r_hi[:, 2]
        buf[d_start + 4] = r_hi[:, 3]
        buf[d_start + 5] = r_lo[:, 0]
        buf[d_start + 6] = r_lo[:, 1]
        buf[d_start + 7] = r_lo[:, 2]
        buf[d_start + 8] = r_lo[:, 3]
        return
    m8 = digs == 8
    if m8.all():
        r_hi = d4[q]
        r_lo = d4[lo]
        buf[d_start] = r_hi[:, 0]
        buf[d_start + 1] = r_hi[:, 1]
        buf[d_start + 2] = r_hi[:, 2]
        buf[d_start + 3] = r_hi[:, 3]
        buf[d_start + 4] = r_lo[:, 0]
        buf[d_start + 5] = r_lo[:, 1]
        buf[d_start + 6] = r_lo[:, 2]
        buf[d_start + 7] = r_lo[:, 3]
        return
    if ge9.any():
        ds9 = d_start[ge9]
        q9 = q[ge9]
        d8 = q9 // 10000
        hi9 = q9 - d8 * 10000
        r_hi = d4[hi9]
        r_lo = d4[lo[ge9]]
        buf[ds9] = d8.astype(np.uint8) + 48
        buf[ds9 + 1] = r_hi[:, 0]
        buf[ds9 + 2] = r_hi[:, 1]
        buf[ds9 + 3] = r_hi[:, 2]
        buf[ds9 + 4] = r_hi[:, 3]
        buf[ds9 + 5] = r_lo[:, 0]
        buf[ds9 + 6] = r_lo[:, 1]
        buf[ds9 + 7] = r_lo[:, 2]
        buf[ds9 + 8] = r_lo[:, 3]
    if m8.any():
        ds8 = d_start[m8]
        r_hi = d4[q[m8]]
        r_lo = d4[lo[m8]]
        buf[ds8] = r_hi[:, 0]
        buf[ds8 + 1] = r_hi[:, 1]
        buf[ds8 + 2] = r_hi[:, 2]
        buf[ds8 + 3] = r_hi[:, 3]
        buf[ds8 + 4] = r_lo[:, 0]
        buf[ds8 + 5] = r_lo[:, 1]
        buf[ds8 + 6] = r_lo[:, 2]
        buf[ds8 + 7] = r_lo[:, 3]
    lt8 = digs < 8
    if lt8.any():
        ds_r = d_start[lt8]
        dg_r = digs[lt8]
        hi_r = q[lt8]
        lo_r = lo[lt8]
        big = dg_r > 4
        if big.any():
            ds_b = ds_r[big] + dg_r[big] - 4
            lo_b = d4[lo_r[big]]
            buf[ds_b] = lo_b[:, 0]
            buf[ds_b + 1] = lo_b[:, 1]
            buf[ds_b + 2] = lo_b[:, 2]
            buf[ds_b + 3] = lo_b[:, 3]
            hi_b = hi_r[big]
            db = dg_r[big] - 4
            dsb0 = ds_r[big]
            for dk in range(1, 5):
                km = db == dk
                if not km.any():
                    continue
                p0 = dsb0[km]
                rows = d4[hi_b[km]]
                for j in range(dk):
                    buf[p0 + j] = rows[:, 4 - dk + j]
        if not big.all():
            sm = ~big
            ds_s = ds_r[sm]
            ds_d = dg_r[sm]
            lo_s = lo_r[sm]
            for dk in range(1, 5):
                km = ds_d == dk
                if not km.any():
                    continue
                p0 = ds_s[km]
                rows = d4[lo_s[km]]
                for j in range(dk):
                    buf[p0 + j] = rows[:, 4 - dk + j]


def _extract_local_subtree(u_sub, left, right, check_visited=False, check_depth_range=None):
    """Single-pass interleaved left-to-right local BFS (guarantees strictly sorted off[a0:a1] per level!)."""
    I_tot = len(left)
    visited = np.zeros(I_tot, dtype=np.uint8) if check_visited else None
    if visited is not None:
        assert 0 <= u_sub < I_tot and visited[u_sub] == 0
        visited[u_sub] = 1
    cur_g = np.array([u_sub], dtype=np.int32)
    glob_list = [cur_g]
    loc_l_list = []
    loc_r_list = []
    lay_offs = [0]
    nxt_lid = 1
    cur_d = 0
    while True:
        lc = left[cur_g]
        rc = right[cur_g]
        ml = lc >= 0
        mr = rc >= 0
        nl = int(ml.sum())
        nr = int(mr.sum())
        n_cur = len(cur_g)
        if check_depth_range is not None:
            d_lo, d_hi = check_depth_range
            if nl < n_cur or nr < n_cur:
                assert d_lo <= cur_d + 1 <= d_hi
            if cur_d + 1 == d_hi:
                assert nl == 0 and nr == 0
        if nl == n_cur and nr == n_cur:
            if visited is not None:
                assert int(lc.max()) < I_tot and int(visited[lc].sum()) == 0
                visited[lc] = 1
                assert int(rc.max()) < I_tot and int(visited[rc].sum()) == 0
                visited[rc] = 1
            ll = np.arange(nxt_lid, nxt_lid + (n_cur << 1), 2, dtype=np.int32)
            rr = ll + 1
            nxt_lid += n_cur << 1
            cur_g = np.empty(n_cur << 1, dtype=np.int32)
            cur_g[0::2] = lc
            cur_g[1::2] = rc
        elif nl == n_cur and nr == 0:
            if visited is not None:
                assert int(lc.max()) < I_tot and int(visited[lc].sum()) == 0
                visited[lc] = 1
            ll = np.arange(nxt_lid, nxt_lid + nl, dtype=np.int32)
            rr = rc
            nxt_lid += nl
            cur_g = lc
        elif nl == 0 and nr == n_cur:
            if visited is not None:
                assert int(rc.max()) < I_tot and int(visited[rc].sum()) == 0
                visited[rc] = 1
            ll = lc
            rr = np.arange(nxt_lid, nxt_lid + nr, dtype=np.int32)
            nxt_lid += nr
            cur_g = rc
        elif nl == 0 and nr == 0:
            ll = lc
            rr = rc
            cur_g = None
        else:
            il = lc[ml]
            ir = rc[mr]
            if visited is not None:
                if nl:
                    assert int(il.max()) < I_tot and int(visited[il].sum()) == 0
                    visited[il] = 1
                if nr:
                    assert int(ir.max()) < I_tot and int(visited[ir].sum()) == 0
                    visited[ir] = 1
            has_l = ml.astype(np.int32)
            has_r = mr.astype(np.int32)
            tot_c = has_l + has_r
            pos_l = np.cumsum(tot_c, dtype=np.int32) - tot_c
            pos_r = pos_l + has_l
            cur_g = np.empty(nl + nr, dtype=np.int32)
            if nl:
                pl = pos_l[ml]
                cur_g[pl] = il
                lc[ml] = nxt_lid + pl
            if nr:
                pr = pos_r[mr]
                cur_g[pr] = ir
                rc[mr] = nxt_lid + pr
            ll = lc
            rr = rc
            nxt_lid += nl + nr
        assert nxt_lid <= I_tot
        loc_l_list.append(ll)
        loc_r_list.append(rr)
        lay_offs.append(lay_offs[-1] + n_cur)
        cur_d += 1
        if cur_g is None:
            break
        glob_list.append(cur_g)
    m_sub = nxt_lid
    if visited is not None:
        assert m_sub == I_tot and int(visited.sum()) == I_tot
        del visited
    glob_ids = np.concatenate(glob_list)
    loc_l = np.concatenate(loc_l_list)
    loc_r = np.concatenate(loc_r_list)
    del glob_list, loc_l_list, loc_r_list

    sz = np.empty(m_sub, dtype=np.int32)
    for li in range(len(lay_offs) - 2, -1, -1):
        a0, a1 = lay_offs[li], lay_offs[li + 1]
        lc = loc_l[a0:a1]
        rc = loc_r[a0:a1]
        ml = lc >= 0
        mr = rc >= 0
        if ml.all():
            sl = sz[lc]
        elif ml.any():
            sl = np.ones(a1 - a0, dtype=np.int32)
            sl[ml] = sz[lc[ml]]
        else:
            sl = 1
        if mr.all():
            sr = sz[rc]
        elif mr.any():
            sr = np.ones(a1 - a0, dtype=np.int32)
            sr[mr] = sz[rc[mr]]
        else:
            sr = 1
        sz[a0:a1] = sl + sr

    n_sub_lf = int(sz[0])
    assert n_sub_lf == m_sub + 1
    off = np.empty(m_sub, dtype=np.int32)
    off[0] = 0
    lf_id = np.empty(n_sub_lf, dtype=np.int32)
    for li in range(len(lay_offs) - 1):
        a0, a1 = lay_offs[li], lay_offs[li + 1]
        lc = loc_l[a0:a1]
        rc = loc_r[a0:a1]
        oc = off[a0:a1]
        ml = lc >= 0
        mr = rc >= 0
        if ml.all():
            sl = sz[lc]
            off[lc] = oc
        elif not ml.any():
            sl = 1
            lf_id[oc] = -(lc + 1)
        else:
            sl = np.ones(a1 - a0, dtype=np.int32)
            lci = lc[ml]
            sl[ml] = sz[lci]
            off[lci] = oc[ml]
            lf_id[oc[~ml]] = -(lc[~ml] + 1)
        or_ = oc + sl
        if mr.all():
            off[rc] = or_
        elif not mr.any():
            lf_id[or_] = -(rc + 1)
        else:
            off[rc[mr]] = or_[mr]
            lf_id[or_[~mr]] = -(rc[~mr] + 1)
    return loc_l, loc_r, lay_offs, glob_ids, sz, off, lf_id


def _build_rmq_lca(tlc, trc, top_dim):
    """Build exact O(1)-query Euler-Tour Sparse-Table RMQ LCA (~1.56 MiB for top_dim=16,384!)."""
    kT = top_dim - 1
    euler = []
    first = np.full(top_dim, -1, dtype=np.int32)
    dep_node = np.zeros(kT + 1, dtype=np.int16)
    st_s = [(0, 0, 0)]
    while st_s:
        u, d, state = st_s.pop()
        if u < 0:
            cid = -(u + 1)
            first[cid] = len(euler)
            euler.append(kT)
        elif state == 0:
            dep_node[u] = d
            euler.append(u)
            st_s.append((u, d, 1))
            st_s.append((int(tlc[u]), d + 1, 0))
        else:
            euler.append(u)
            st_s.append((int(trc[u]), d + 1, 0))
    assert int((first >= 0).all())
    E = len(euler)
    L = E.bit_length()
    st_t = np.zeros((L, E), dtype=np.int16)
    st_t[0] = np.array(euler, dtype=np.int16)
    dep_node[kT] = 30000
    for k in range(1, L):
        span = 1 << k
        if span > E:
            break
        half = span >> 1
        cnt = E - span + 1
        prev = st_t[k - 1]
        a_u = prev[:cnt]
        b_u = prev[half : half + cnt]
        st_t[k, :cnt] = np.where(dep_node[a_u] <= dep_node[b_u], a_u, b_u)
    lg2 = np.zeros(E + 1, dtype=np.int8)
    for i in range(2, E + 1):
        lg2[i] = lg2[i >> 1] + 1
    return first, st_t, dep_node, lg2


def _rmq_lca_vec(a, b, rmq):
    """Exact vectorized O(1) signed LCA for canonical DFS leaves a != b: returns (k1, v1)."""
    first, st_t, dep_node, lg2 = rmq
    fa = first[a]
    fb = first[b]
    lo = np.minimum(fa, fb)
    hi = np.maximum(fa, fb)
    kl = lg2[hi - lo + 1]
    u1 = st_t[kl, lo]
    u2 = st_t[kl, hi - (1 << kl.astype(np.int32)) + 1]
    k1 = np.where(dep_node[u1] <= dep_node[u2], u1, u2)
    v1 = np.where(a < b, 1, -1).astype(np.int16)
    return k1, v1


def _stream_newick_sub(h, off, sz, lf_id, d4, lay_offs=None):
    """Stream exact canonical DEC4 Newick bytes of a subtree into SHA-256 hasher h."""
    n_sub_lf = len(lf_id)
    if lay_offs is not None:
        open_cnt = np.zeros(n_sub_lf, dtype=np.uint8)
        close_cnt = np.zeros(n_sub_lf, dtype=np.uint8)
        for li in range(len(lay_offs) - 1):
            a0, a1 = lay_offs[li], lay_offs[li + 1]
            n_c = a1 - a0
            S = (n_sub_lf // n_c) if (n_sub_lf % n_c == 0) else 0
            ol = off[a0:a1]
            sl_ = sz[a0:a1]
            if S >= 2 and int((sl_ == S).all()) and int(ol[0]) == 0 and (n_c == 1 or int((ol[1:] - ol[:-1] == S).all())):
                open_cnt[0::S] += 1
                close_cnt[S - 1 :: S] += 1
            else:
                bc_o = np.bincount(ol, minlength=n_sub_lf)
                bc_c = np.bincount(ol + sl_ - 1, minlength=n_sub_lf)
                assert int(bc_o.max()) <= 255 and int(bc_c.max()) <= 255
                open_cnt += bc_o.astype(np.uint8)
                close_cnt += bc_c.astype(np.uint8)
    else:
        bc_o = np.bincount(off, minlength=n_sub_lf)
        bc_c = np.bincount(off + sz - 1, minlength=n_sub_lf)
        assert int(bc_o.max()) <= 255 and int(bc_c.max()) <= 255
        open_cnt = bc_o.astype(np.uint8)
        close_cnt = bc_c.astype(np.uint8)
        del bc_o, bc_c
    nbytes = 0
    CH = 524288
    for s in range(0, n_sub_lf, CH):
        e = min(n_sub_lf, s + CH)
        k = e - s
        oc = open_cnt[s:e].astype(np.int32)
        cc = close_cnt[s:e].astype(np.int32)
        lv = lf_id[s:e]
        digs = _dec_digs_fast9(lv)
        ln = oc + digs + cc + 1
        tot = int(ln.sum())
        if e == n_sub_lf:
            ln[-1] -= 1
            tot -= 1
        ends = np.cumsum(ln, dtype=np.int32)
        starts = ends - ln
        buf = np.full(tot, 40, dtype=np.uint8)
        ds = starts + oc
        _fill_dec4_9(buf, ds, digs, lv, d4)
        cs = ds + digs
        act_c = np.flatnonzero(cc > 0)
        if len(act_c):
            cc_a = cc[act_c]
            cs_a = cs[act_c]
            j = 0
            while len(cc_a):
                buf[cs_a + j] = 41
                j += 1
                km = cc_a > j
                if not km.any():
                    break
                cc_a = cc_a[km]
                cs_a = cs_a[km]
        if e == n_sub_lf:
            if k > 1:
                buf[ends[:-1] - 1] = 44
        else:
            buf[ends - 1] = 44
        h.update(buf)
        nbytes += tot
    return nbytes


def _hash_perm_chunk_update(h, lv, d4, is_last):
    d4_u32 = np.ascontiguousarray(d4).view(np.uint32).ravel()
    c16 = np.arange(16, dtype=np.int8)[None, :]
    CH = 131072
    n = len(lv)
    for s in range(0, n, CH):
        e = min(n, s + CH)
        k = e - s
        sub = lv[s:e]
        drop_last = is_last and (e == n)
        mn_v = int(sub.min())
        mx_v = int(sub.max())
        q = _div10000_exact(sub)
        lo = sub - q * 10000
        if mn_v >= 10000000 and mx_v < 100000000:
            mat = np.empty((k, 9), dtype=np.uint8)
            mat[:, 0:4] = d4[q]
            mat[:, 4:8] = d4[lo]
            mat[:, 8] = 44
            raw = mat.ravel()
            h.update(raw[:-1] if drop_last else raw)
        elif mn_v >= 100000000 and mx_v < 1000000000:
            d8 = q // 10000
            hi = q - d8 * 10000
            mat = np.empty((k, 10), dtype=np.uint8)
            mat[:, 0] = d8.astype(np.uint8) + 48
            mat[:, 1:5] = d4[hi]
            mat[:, 5:9] = d4[lo]
            mat[:, 9] = 44
            raw = mat.ravel()
            h.update(raw[:-1] if drop_last else raw)
        else:
            digs = _dec_digs_fast9(sub)
            d8 = q // 10000
            hi = q - d8 * 10000
            mat = np.empty((k, 16), dtype=np.uint8)
            m32 = mat.view(np.uint32)
            mat[:, 3] = d8.astype(np.uint8) + 48
            m32[:, 1] = d4_u32[hi]
            m32[:, 2] = d4_u32[lo]
            mat[:, 12] = 44
            raw = mat[(c16 >= (12 - digs.astype(np.int8))[:, None]) & (c16 <= 12)]
            h.update(raw[:-1] if drop_last else raw)


# ==================== STREAMING CSR + HC ACCUMULATOR ====================
def _unique_rows_fast(mat, return_inverse=False):
    m = np.ascontiguousarray(mat)
    row_view = m.view(np.dtype((np.void, m.dtype.itemsize * m.shape[1]))).ravel()
    if return_inverse:
        u_v, idx, inv, cnts = np.unique(row_view, return_index=True, return_inverse=True, return_counts=True)
        return m[idx], inv, cnts
    u_v, idx, cnts = np.unique(row_view, return_index=True, return_counts=True)
    return m[idx], cnts


class StreamCSRHCBuilder:
    """
    Incremental Subtree-Streamed Zero-Assumption CSR + Direct HC-Streaming Engine.
    Can run either standalone (Phase 3) or FUSED directly inside verify_hash_split (Phase 2),
    using 1.56 MiB Euler-Tour RMQ LCA and 14,400-bin (2,2) bincount!
    """

    def __init__(self, top_meta, map_G, n_subs, top_cat_cols, stream_hc_D, csr_cap_hint, row_cap_hint, hc_arena_words=655360):
        _, fr, tlc, trc, tlo, tmid, thi, top_csize = top_meta
        self.top_dim = len(fr)
        self.kT = self.top_dim - 1
        assert self.kT < 16384
        self.tlc = tlc
        self.trc = trc
        self.tlo = tlo
        self.tmid = tmid
        self.thi = thi
        self.map_G = map_G
        self.n_subs = n_subs
        self.stream_hc_D = stream_hc_D
        self.csize_arr = np.array(top_csize, dtype=np.int32)
        self.rmq = _build_rmq_lca(tlc, trc, self.top_dim)

        self.use_stream = top_cat_cols is not None
        self.top_pat_w = {}
        self.top_rows_streamed = 0
        self.top_nz_streamed = 0
        if self.use_stream:
            self.m_top = len(top_cat_cols)
            self.top_pos = np.full(self.kT, -1, dtype=np.int32)
            in_L = np.zeros((self.top_dim, self.m_top), dtype=np.int8)
            in_R = np.zeros((self.top_dim, self.m_top), dtype=np.int8)
            for idx_t, u_t in enumerate(top_cat_cols):
                self.top_pos[u_t] = idx_t
                in_L[tlo[u_t] : tmid[u_t] + 1, idx_t] = 1
                in_R[tmid[u_t] + 1 : thi[u_t] + 1, idx_t] = 1
            lr_sig = np.hstack((in_L, in_R))
            u_lr, blk_of = np.unique(lr_sig, axis=0, return_inverse=True)
            assert np.array_equal(lr_sig, u_lr[blk_of])
            self.n_blks = len(u_lr)
            assert self.n_blks <= 16
            self.blk_of_i32 = blk_of.astype(np.int32)
            self.bit_of = np.uint16(1) << blk_of.astype(np.uint16)
            self.u_inL = u_lr[:, : self.m_top].astype(np.int16)
            self.u_inR = u_lr[:, self.m_top :].astype(np.int16)
            # Precompute exact (n_blks x n_blks) top_pos LUT for O(1) 256-bin (1,1) counting!
            blk_tp = np.full((self.n_blks, self.n_blks), -1, dtype=np.int32)
            for ba in range(self.n_blks):
                for bb in range(self.n_blks):
                    if ba == bb:
                        continue
                    hits = [
                        jt for jt in range(self.m_top)
                        if (self.u_inL[ba, jt] and self.u_inR[bb, jt]) or (self.u_inR[ba, jt] and self.u_inL[bb, jt])
                    ]
                    assert len(hits) == 1
                    blk_tp[ba, bb] = hits[0]
            self.blk_tp_flat = blk_tp.ravel()
            # Build exact 2-bit mask -> dense id in 0..C(n_blks, 2)-1 LUT for fast (2,2) bincount!
            masks2 = [((1 << i) | (1 << j)) for i in range(self.n_blks) for j in range(i + 1, self.n_blks)]
            self.n_m2 = len(masks2)
            self.id2_lut = np.full(65536, -1, dtype=np.int16)
            for idx2, mv in enumerate(masks2):
                self.id2_lut[mv] = idx2
            self.masks2 = masks2
            self.bc_22 = np.zeros(self.n_m2 * self.n_m2, dtype=np.int64)
        else:
            self.m_top = 0
            self.top_pos = None
            self.bit_of = None
            self.bc_22 = None

        self.blk_root = {}
        for p_s in range(1, 14):
            S_b = 1 << p_s
            if S_b > self.top_dim or (self.top_dim % S_b) != 0:
                continue
            M_b = self.top_dim // S_b
            half_b = S_b >> 1
            br_b = np.full(M_b, -1, dtype=np.int32)
            cand_b = np.flatnonzero(self.csize_arr == S_b)
            if len(cand_b) >= M_b:
                for u_b in cand_b.tolist():
                    lo_u = int(tlo[u_b])
                    md_u = int(tmid[u_b])
                    hi_u = int(thi[u_b])
                    if (lo_u & (S_b - 1)) == 0 and md_u == lo_u + half_b - 1 and hi_u == lo_u + S_b - 1:
                        br_b[lo_u >> p_s] = u_b
                if int((br_b >= 0).all()):
                    self.blk_root[S_b] = br_b

        self.hc_state = [None] * stream_hc_D
        # Single-mmap arena for all HC depths (> 32 MiB => Linux mmap/munmap, ZERO brk heap trapping!)
        self.hc_arena = np.zeros((stream_hc_D, hc_arena_words), dtype=np.uint64) if stream_hc_D > 0 else None
        self.hc_rows_streamed = 0
        self.hc_nz_streamed = 0
        self.row_cap = max(64, row_cap_hint)
        self.row_cnts = np.empty(self.row_cap, dtype=np.int32)
        self.r_pos = 0
        self.nz_cap = max(256, csr_cap_hint)
        self.cols_buf = np.empty(self.nz_cap, dtype=np.int16)
        self.vals_buf = np.empty(self.nz_cap, dtype=np.int8)
        self.nz_pos = 0
        self.small_mpc = {}
        self.caseB_meta = {}
        self.pair_total = 0
        self.ng_seen = 0

    def _emit_csr(self, c_arr, v_arr, rcnt_arr):
        nr_e = len(rcnt_arr)
        if not nr_e:
            return
        if self.r_pos + nr_e > self.row_cap:
            nrc = max(self.row_cap << 1, self.r_pos + nr_e)
            tmp = np.empty(nrc, dtype=np.int32)
            tmp[: self.r_pos] = self.row_cnts[: self.r_pos]
            self.row_cnts = tmp
            self.row_cap = nrc
        self.row_cnts[self.r_pos : self.r_pos + nr_e] = rcnt_arr
        self.r_pos += nr_e
        nc = len(c_arr)
        if nc:
            assert int(np.abs(v_arr).max()) <= 127
            if self.nz_pos + nc > self.nz_cap:
                nnc = max(self.nz_cap << 1, self.nz_pos + nc)
                nc_b = np.empty(nnc, dtype=np.int16)
                nc_b[: self.nz_pos] = self.cols_buf[: self.nz_pos]
                self.cols_buf = nc_b
                nv_b = np.empty(nnc, dtype=np.int8)
                nv_b[: self.nz_pos] = self.vals_buf[: self.nz_pos]
                self.vals_buf = nv_b
                self.nz_cap = nnc
            self.cols_buf[self.nz_pos : self.nz_pos + nc] = c_arr
            self.vals_buf[self.nz_pos : self.nz_pos + nc] = v_arr
            self.nz_pos += nc

    def _hc_append_dense(self, d, k_mat, q_mat, nm_cols, sw_cols, nr_hint):
        nb = len(k_mat)
        m_d = len(nm_cols)
        qsw_d = len(sw_cols)
        st = self.hc_state[d]
        if st is None:
            assert int(((q_mat[0] == 4) | (q_mat[0] == -4)).all())
            qsw_sgn = np.where(q_mat[0] == 4, 1, -1).astype(np.int8)
            cap_w = (nr_hint + 63) >> 6
            if self.hc_arena is not None and m_d * cap_w <= self.hc_arena.shape[1]:
                col_bits = self.hc_arena[d, : m_d * cap_w].reshape(m_d, cap_w)
            else:
                cap_rows = max(nr_hint + 64, nb + 64)
                cap_w = (cap_rows + 63) >> 6
                col_bits = np.zeros((m_d, cap_w), dtype=np.uint64)
            st = {"nm": nm_cols, "sw": sw_cols, "qsw_sgn": qsw_sgn, "col_bits": col_bits, "nr": 0, "cap_w": cap_w}
            self.hc_state[d] = st
        assert int((q_mat == (4 * st["qsw_sgn"])[None, :]).all())
        assert int(((k_mat == 1) | (k_mat == -1)).all())
        r0 = st["nr"]
        r1 = r0 + nb
        need_w = (r1 + 63) >> 6
        if need_w > st["cap_w"]:
            nw = max(st["cap_w"] << 1, need_w + 16)
            nb_c = np.zeros((m_d, nw), dtype=np.uint64)
            nb_c[:, : st["cap_w"]] = st["col_bits"]
            st["col_bits"] = nb_c
            st["cap_w"] = nw
        cb = st["col_bits"]
        neg_b = k_mat == -1
        if (r0 & 63) == 0 and (nb & 63) == 0:
            w0 = r0 >> 6
            n_w = nb >> 6
            nb_t = np.ascontiguousarray(neg_b.T).reshape(m_d, n_w, 64)
            cb[:, w0 : w0 + n_w] = np.packbits(nb_t, axis=2, bitorder="little").view(np.uint64).reshape(m_d, n_w)
        else:
            pos = 0
            while pos < nb and ((r0 + pos) & 63) != 0:
                rg = r0 + pos
                cb[neg_b[pos], rg >> 6] |= np.uint64(1) << np.uint64(rg & 63)
                pos += 1
            rem = nb - pos
            full64 = rem & ~63
            if full64:
                w0 = (r0 + pos) >> 6
                n_w = full64 >> 6
                nb_t = np.ascontiguousarray(neg_b[pos : pos + full64].T).reshape(m_d, n_w, 64)
                cb[:, w0 : w0 + n_w] = np.packbits(nb_t, axis=2, bitorder="little").view(np.uint64).reshape(m_d, n_w)
                pos += full64
            while pos < nb:
                rg = r0 + pos
                cb[neg_b[pos], rg >> 6] |= np.uint64(1) << np.uint64(rg & 63)
                pos += 1
        st["nr"] = r1
        self.hc_rows_streamed += nb
        self.hc_nz_streamed += nb * (m_d + qsw_d)

    def feed_subtree(self, loc_l, loc_r, sz, off, lf_id, loc_is_top):
        """Process all graft nodes inside one extracted local subtree (exact zero-assumption certification!)."""
        g_loc = np.flatnonzero(~loc_is_top).astype(np.int32)
        ng_sub = len(g_loc)
        if not ng_sub:
            return
        self.ng_seen += ng_sub
        lu = loc_l[g_loc]
        ru = loc_r[g_loc]
        ol = off[g_loc]
        ml = lu >= 0
        mr = ru >= 0
        sz_l = np.ones(ng_sub, dtype=np.uint16)
        if ml.any():
            assert int((off[lu[ml]] == ol[ml]).all())
            sz_l[ml] = sz[lu[ml]].astype(np.uint16)
        sz_r = np.ones(ng_sub, dtype=np.uint16)
        if mr.any():
            sz_r[mr] = sz[ru[mr]].astype(np.uint16)
            assert int((off[ru[mr]] == ol[mr] + sz_l[mr].astype(np.int32)).all())
        lf_cid_dfs = self.map_G[lf_id]
        del g_loc, lu, ru, ml, mr

        self.pair_total += int((sz_l.astype(np.int64) * sz_r.astype(np.int64)).sum())
        sc_sub = (sz_l.astype(np.int32) << 16) | sz_r.astype(np.int32)
        uniq_codes = sorted(np.unique(sc_sub).tolist(), key=lambda c: -((c >> 16) + (c & 65535)))

        tlo = self.tlo
        tmid = self.tmid
        thi = self.thi
        rmq = self.rmq
        top_pos = self.top_pos
        top_dim = self.top_dim

        for code in uniq_codes:
            nla = code >> 16
            nlb = code & 65535
            q_idx = np.flatnonzero(sc_sub == code).astype(np.int32)
            K = len(q_idx)
            oa_all = ol[q_idx]
            ob_all = oa_all + nla
            del q_idx

            W_pair = nla + nlb
            is_contig = (
                K > 0
                and int(oa_all[0]) == 0
                and K * W_pair == len(lf_cid_dfs)
                and (K == 1 or int((oa_all[1:] - oa_all[:-1] == W_pair).all()))
            )

            if nla == 1 and nlb == 1:
                if self.use_stream:
                    a_all = lf_cid_dfs[0::2] if is_contig else lf_cid_dfs[oa_all]
                    b_all = lf_cid_dfs[1::2] if is_contig else lf_cid_dfs[ob_all]
                    ba = self.blk_of_i32[a_all]
                    bb = self.blk_of_i32[b_all]
                    if int((ba != bb).all()):
                        bc_p = np.bincount(ba * self.n_blks + bb, minlength=self.n_blks * self.n_blks)
                        bc_t = np.zeros(self.m_top, dtype=np.int64)
                        nz_p = np.flatnonzero(bc_p)
                        np.add.at(bc_t, self.blk_tp_flat[nz_p], bc_p[nz_p])
                        for pt_i, cnt_t in enumerate(bc_t.tolist()):
                            if cnt_t:
                                tv = tuple(1 if j == pt_i else 0 for j in range(self.m_top))
                                self.top_pat_w[tv] = self.top_pat_w.get(tv, 0) + cnt_t
                        self.top_rows_streamed += K
                        self.top_nz_streamed += K
                        continue
                CH1 = 524288
                for s in range(0, K, CH1):
                    e = min(K, s + CH1)
                    a = lf_cid_dfs[oa_all[s:e]]
                    b = lf_cid_dfs[ob_all[s:e]]
                    assert int((a != b).all())
                    k1, v1 = _rmq_lca_vec(a, b, rmq)
                    lo_k = tlo[k1]
                    md_k = tmid[k1]
                    hi_k = thi[k1]
                    ok_p = (v1 > 0) & (lo_k <= a) & (a <= md_k) & (md_k < b) & (b <= hi_k)
                    ok_n = (v1 < 0) & (lo_k <= b) & (b <= md_k) & (md_k < a) & (a <= hi_k)
                    assert int((ok_p | ok_n).all())
                    tp = top_pos[k1]
                    assert int((tp >= 0).all())
                    bc_t = np.bincount(tp, minlength=self.m_top)
                    for pt_i, cnt_t in enumerate(bc_t.tolist()):
                        if cnt_t:
                            tv = tuple(1 if j == pt_i else 0 for j in range(self.m_top))
                            self.top_pat_w[tv] = self.top_pat_w.get(tv, 0) + cnt_t
                    self.top_rows_streamed += e - s
                    self.top_nz_streamed += e - s
            elif self.use_stream and nla + nlb <= 16:
                bit_of = self.bit_of
                ch = max(4096, min(65536, 2097152 // (nla + nlb)))
                if is_contig and nla == nlb:
                    v_c = lf_cid_dfs.reshape(K, 2, nla)
                    ar_a = ar_b = None
                else:
                    v_c = None
                    ar_a = np.arange(nla, dtype=np.int32)[None, :]
                    ar_b = np.arange(nlb, dtype=np.int32)[None, :]
                if nla == 2 and nlb == 2:
                    id2 = self.id2_lut
                    n_m2 = self.n_m2
                    for s in range(0, K, ch):
                        e = min(K, s + ch)
                        if v_c is not None:
                            la = v_c[s:e, 0, :]
                            lb = v_c[s:e, 1, :]
                        else:
                            la = lf_cid_dfs[oa_all[s:e, None] + ar_a]
                            lb = lf_cid_dfs[ob_all[s:e, None] + ar_b]
                        ma = bit_of[la[:, 0]] | bit_of[la[:, 1]]
                        mb = bit_of[lb[:, 0]] | bit_of[lb[:, 1]]
                        assert int(((_POP16[ma] == 2) & (_POP16[mb] == 2) & ((ma & mb) == 0)).all())
                        k22 = id2[ma].astype(np.int32) * n_m2 + id2[mb].astype(np.int32)
                        self.bc_22 += np.bincount(k22, minlength=len(self.bc_22))
                else:
                    mpc = self.small_mpc.setdefault((nla, nlb), {})
                    for s in range(0, K, ch):
                        e = min(K, s + ch)
                        if v_c is not None:
                            la = v_c[s:e, 0, :]
                            lb = v_c[s:e, 1, :]
                        else:
                            la = lf_cid_dfs[oa_all[s:e, None] + ar_a]
                            lb = lf_cid_dfs[ob_all[s:e, None] + ar_b]
                        ma = bit_of[la[:, 0]].copy()
                        for j in range(1, nla):
                            ma |= bit_of[la[:, j]]
                        mb = bit_of[lb[:, 0]].copy()
                        for j in range(1, nlb):
                            mb |= bit_of[lb[:, j]]
                        assert int(((_POP16[ma] == nla) & (_POP16[mb] == nlb) & ((ma & mb) == 0)).all())
                        kp = (ma.astype(np.uint32) << np.uint32(self.n_blks)) | mb.astype(np.uint32)
                        uk, uc = np.unique(kp, return_counts=True)
                        for kv, cv in zip(uk.tolist(), uc.tolist()):
                            mpc[kv] = mpc.get(kv, 0) + cv
            elif (
                self.stream_hc_D > 0 and nla == nlb and K >= 2 and (nla & 1) == 0
                and (top_dim % (nla >> 1)) == 0 and (top_dim // (nla >> 1)) >= 4
                and (top_dim // (nla >> 1)) in self.blk_root and ((top_dim // (nla >> 1)) >> 1) in self.blk_root
                and ((top_dim // (nla >> 1)).bit_length() - 3) < self.stream_hc_D
            ):
                M_h = nla >> 1
                S_h = top_dim // M_h
                sh_s = S_h.bit_length() - 1
                sh_h = sh_s - 1
                sh_q = sh_s - 2
                d_c = sh_s - 2
                br_S = self.blk_root[S_h]
                br_H = self.blk_root[S_h >> 1]
                ch = max(64, min(16384, 524288 // M_h))
                v_c = lf_cid_dfs.reshape(K, 2, nla) if is_contig else None
                ar_a = None if is_contig else np.arange(nla, dtype=np.int32)[None, :]
                ar_b = None if is_contig else np.arange(nlb, dtype=np.int32)[None, :]
                ar_M = np.arange(M_h, dtype=np.int16)[None, :]
                cm = self.caseB_meta.get(nla)
                if cm is not None:
                    sw0, nm0, g_sw, g_nm, sw_cols, nm_cols, sw_perm, nm_perm = cm
                else:
                    sw0 = nm0 = g_sw = g_nm = sw_cols = nm_cols = sw_perm = nm_perm = None
                for s in range(0, K, ch):
                    e = min(K, s + ch)
                    nb = e - s
                    if v_c is not None:
                        la_s = np.sort(v_c[s:e, 0, :], axis=1)
                        lb_s = np.sort(v_c[s:e, 1, :], axis=1)
                    else:
                        la_s = np.sort(lf_cid_dfs[oa_all[s:e, None] + ar_a], axis=1)
                        lb_s = np.sort(lf_cid_dfs[ob_all[s:e, None] + ar_b], axis=1)
                    a0 = la_s[:, 0::2]
                    a1 = la_s[:, 1::2]
                    b0 = lb_s[:, 0::2]
                    b1 = lb_s[:, 1::2]
                    assert int((
                        ((a0 >> sh_s) == ar_M).all(axis=1)
                        & ((a1 >> sh_s) == ar_M).all(axis=1)
                        & (a1 > a0).all(axis=1)
                        & ((b0 >> sh_s) == ar_M).all(axis=1)
                        & ((b1 >> sh_s) == ar_M).all(axis=1)
                        & (b1 > b0).all(axis=1)
                    ).all())
                    ha0 = (a0 >> sh_h) & 1
                    ha1 = (a1 >> sh_h) & 1
                    hb0 = (b0 >> sh_h) & 1
                    hb1 = (b1 >> sh_h) & 1
                    is_sw = (ha0 == ha1) & (hb0 == hb1) & (ha0 != hb0)
                    is_nm = (ha0 == 0) & (ha1 == 1) & (hb0 == 0) & (hb1 == 1)
                    if sw0 is None:
                        sw0 = is_sw[0]
                        nm0 = is_nm[0]
                        assert int((sw0 ^ nm0).all()) and sw0.any() and nm0.any()
                        g_sw = np.flatnonzero(sw0)
                        g_nm = np.flatnonzero(nm0)
                        raw_sw = br_S[g_sw]
                        raw_nm = np.empty(len(g_nm) << 1, dtype=np.int32)
                        raw_nm[0::2] = br_H[g_nm << 1]
                        raw_nm[1::2] = br_H[(g_nm << 1) + 1]
                        sw_perm = np.argsort(raw_sw)
                        nm_perm = np.argsort(raw_nm)
                        sw_cols = raw_sw[sw_perm].tolist()
                        nm_cols = raw_nm[nm_perm].tolist()
                        if np.array_equal(sw_perm, np.arange(len(sw_perm))):
                            sw_perm = None
                        if np.array_equal(nm_perm, np.arange(len(nm_perm))):
                            nm_perm = None
                        self.caseB_meta[nla] = (sw0, nm0, g_sw, g_nm, sw_cols, nm_cols, sw_perm, nm_perm)
                    assert int(((is_sw == sw0[None, :]).all(axis=1) & (is_nm == nm0[None, :]).all(axis=1)).all())
                    qa0 = (a0[:, g_nm] >> sh_q) & 1
                    qb0 = (b0[:, g_nm] >> sh_q) & 1
                    qa1 = (a1[:, g_nm] >> sh_q) & 1
                    qb1 = (b1[:, g_nm] >> sh_q) & 1
                    assert int(((qa0 != qb0).all(axis=1) & (qa1 != qb1).all(axis=1)).all())
                    q_mat = np.where(ha0[:, g_sw] == 0, 4, -4).astype(np.int16)
                    if sw_perm is not None:
                        q_mat = q_mat[:, sw_perm]
                    k_mat = np.empty((nb, len(g_nm) << 1), dtype=np.int16)
                    k_mat[:, 0::2] = np.where(qa0 == 0, 1, -1)
                    k_mat[:, 1::2] = np.where(qa1 == 0, 1, -1)
                    if nm_perm is not None:
                        k_mat = k_mat[:, nm_perm]
                    self._hc_append_dense(d_c, k_mat, q_mat, nm_cols, sw_cols, K * self.n_subs)
            elif nla == nlb and K >= 2 and (top_dim % nla) == 0 and (top_dim // nla) in self.blk_root:
                M_u = nla
                S_u = top_dim // M_u
                sh_u = S_u.bit_length() - 1
                ch = max(1024, min(65536, 1048576 // M_u))
                v_c = lf_cid_dfs.reshape(K, 2, nla) if is_contig else None
                ar_a = None if is_contig else np.arange(nla, dtype=np.int32)[None, :]
                ar_b = None if is_contig else np.arange(nlb, dtype=np.int32)[None, :]
                g_lo_u = (np.arange(M_u, dtype=np.int32) << sh_u)[None, :]
                for s in range(0, K, ch):
                    e = min(K, s + ch)
                    nb = e - s
                    if v_c is not None:
                        la = v_c[s:e, 0, :]
                        lb = v_c[s:e, 1, :]
                    else:
                        la = lf_cid_dfs[oa_all[s:e, None] + ar_a]
                        lb = lf_cid_dfs[ob_all[s:e, None] + ar_b]
                    a_blk = np.full((nb, M_u), -1, dtype=np.int16)
                    b_blk = np.full((nb, M_u), -1, dtype=np.int16)
                    ri_b = np.arange(nb, dtype=np.int32)[:, None]
                    a_blk[ri_b, la >> sh_u] = la
                    b_blk[ri_b, lb >> sh_u] = lb
                    assert int(((a_blk >= 0).all(axis=1) & (b_blk >= 0).all(axis=1)).all())
                    assert int((a_blk != b_blk).all())
                    # O(1) blk_root LCA fast path (verified immediately by exact interval check ok_u below!)
                    if S_u >= 4 and 2 in self.blk_root:
                        sh_hu = sh_u - 1
                        is_top_h = (a_blk >> sh_hu) != (b_blk >> sh_hu)
                        is_ch = (~is_top_h) & ((a_blk >> 1) == (b_blk >> 1))
                        if int((is_top_h | is_ch).all()):
                            k_u = np.where(is_top_h, self.blk_root[S_u][None, :], self.blk_root[2][a_blk >> 1])
                            s_u = np.where(a_blk < b_blk, np.int16(1), np.int16(-1))
                        else:
                            k_u, s_u = _rmq_lca_vec(a_blk, b_blk, rmq)
                    else:
                        k_u, s_u = _rmq_lca_vec(a_blk, b_blk, rmq)
                    lo_u = tlo[k_u]
                    md_u = tmid[k_u]
                    hi_u = thi[k_u]
                    ok_u = (
                        ((s_u > 0) & (lo_u <= a_blk) & (a_blk <= md_u) & (md_u < b_blk) & (b_blk <= hi_u))
                        | ((s_u < 0) & (lo_u <= b_blk) & (b_blk <= md_u) & (md_u < a_blk) & (a_blk <= hi_u))
                    )
                    assert int(ok_u.all()) and int(((lo_u >= g_lo_u) & (hi_u < g_lo_u + S_u)).all())
                    if M_u > 1 and not int((k_u[:, 1:] > k_u[:, :-1]).all()):
                        ord_k = np.argsort(k_u, axis=1)
                        riu = np.arange(nb, dtype=np.int32)[:, None]
                        k_u = k_u[riu, ord_k]
                        s_u = s_u[riu, ord_k]
                    assert int((top_pos[k_u] < 0).all())
                    self._emit_csr(k_u.ravel(), s_u.ravel(), np.full(nb, M_u, dtype=np.int32))
            else:
                raise AssertionError(f"Unexpected graft shape ({nla}, {nlb})")

    def finalize(self, expected_ng):
        if self.use_stream:
            if self.bc_22 is not None and int(self.bc_22.any()):
                mpc22 = self.small_mpc.setdefault((2, 2), {})
                for kv in np.flatnonzero(self.bc_22).tolist():
                    i1, i2 = divmod(kv, self.n_m2)
                    kfull = (self.masks2[i1] << self.n_blks) | self.masks2[i2]
                    mpc22[kfull] = mpc22.get(kfull, 0) + int(self.bc_22[kv])
            mask_lo = (1 << self.n_blks) - 1
            for (nla, nlb), mpc in self.small_mpc.items():
                if not mpc:
                    continue
                P_exp = nla * nlb
                uk_all = list(mpc.keys())
                uc_all = [mpc[kv] for kv in uk_all]
                nu = len(uk_all)
                n_lc = np.zeros((nu, self.m_top), dtype=np.int16)
                n_rc = np.zeros((nu, self.m_top), dtype=np.int16)
                n_ld = np.zeros((nu, self.m_top), dtype=np.int16)
                n_rd = np.zeros((nu, self.m_top), dtype=np.int16)
                ma_u = np.array([kv >> self.n_blks for kv in uk_all], dtype=np.int32)
                mb_u = np.array([kv & mask_lo for kv in uk_all], dtype=np.int32)
                for b in range(self.n_blks):
                    ba = ((ma_u >> b) & 1).astype(np.int16)[:, None]
                    bb = ((mb_u >> b) & 1).astype(np.int16)[:, None]
                    n_lc += ba * self.u_inL[b][None, :]
                    n_rc += ba * self.u_inR[b][None, :]
                    n_ld += bb * self.u_inL[b][None, :]
                    n_rd += bb * self.u_inR[b][None, :]
                p1 = n_lc * n_rd
                p2 = n_ld * n_rc
                assert int(((p1 + p2).sum(axis=1, dtype=np.int32) == P_exp).all())
                mat = p1 - p2
                nz_m = mat != 0
                fnz_c = np.argmax(nz_m, axis=1)
                neg_r = mat[np.arange(nu, dtype=np.int32), fnz_c] < 0
                mat[neg_r] = -mat[neg_r]
                nnz_r = nz_m.sum(axis=1, dtype=np.int64).tolist()
                for rv, cv, nzr in zip(mat.tolist(), uc_all, nnz_r):
                    tv = tuple(rv)
                    self.top_pat_w[tv] = self.top_pat_w.get(tv, 0) + cv
                    self.top_rows_streamed += cv
                    self.top_nz_streamed += cv * nzr

        assert self.ng_seen == expected_ng
        assert self.r_pos + self.top_rows_streamed + self.hc_rows_streamed == expected_ng
        assert sum(self.top_pat_w.values()) == self.top_rows_streamed
        offs = np.empty(self.r_pos + 1, dtype=np.int32)
        offs[0] = 0
        np.cumsum(self.row_cnts[: self.r_pos], out=offs[1:])
        assert int(offs[self.r_pos]) == self.nz_pos
        nz_total = self.nz_pos + self.top_nz_streamed + self.hc_nz_streamed
        return (offs, self.cols_buf[: self.nz_pos], self.vals_buf[: self.nz_pos]), self.top_pat_w, self.hc_state, nz_total, self.pair_total


# ==================== STREAMING VERIFY + NEWICK + SPLIT (+ OPTIONAL FUSED CSR!) ====================
def stream_verify_hash_split(tree_spec, max_clade, n, expect_depth_range=None, fused_csr=None):
    """
    Single-pass subtree streaming verifier (ZERO 1 GiB full-tree arrays!):
      1. Proves rooted binary tree axioms on {0..n-1} (exact cap visited + per-subtree visited + global seen[n]).
      2. Proves EVERY leaf has exact depth inside expect_depth_range (e.g., (26, 27) for 100.66M almost-complete!).
      3. Streams exact canonical 9-digit DEC4 Newick SHA-256 bit-for-bit.
      4. Splits tree into compact top_meta + clade_of[n] (int16).
      5. When fused_csr is provided, feeds EVERY subtree directly into StreamCSRHCBuilder in the SAME pass!
    """
    cap_root, cap_l, cap_r, materialize_sub = tree_spec
    n_cap = len(cap_l)
    cap_vis = np.zeros(n_cap, dtype=np.uint8)
    tokens = []
    cap_post = []
    sub_depth_map = {}

    def walk_cap(u, d):
        if u < 0:
            sid = -(u + 1)
            sub_depth_map[sid] = d
            tokens.append(("SUB", sid))
            return
        assert 0 <= u < n_cap and cap_vis[u] == 0
        cap_vis[u] = 1
        tokens.append("(")
        walk_cap(int(cap_l[u]), d + 1)
        tokens.append(",")
        walk_cap(int(cap_r[u]), d + 1)
        tokens.append(")")
        cap_post.append(u)

    walk_cap(cap_root, 0)
    assert int(cap_vis.sum()) == n_cap
    del cap_vis

    d4 = _build_dec4_lut()
    h = hashlib.sha256()
    nbytes = 0
    seen_bits = np.zeros((n + 7) >> 3, dtype=np.uint8)
    clade_of = np.full(n, -1, dtype=np.int16)
    total_int = n_cap
    total_lf = 0
    next_cid = 0
    sub_sz = {}
    sub_top_adj = {}
    sub_root_key = {}
    fr_cid_map = {}

    for tok in tokens:
        if isinstance(tok, str):
            h.update(tok.encode())
            nbytes += 1
            continue
        sid = tok[1]
        if expect_depth_range is not None:
            sd_m = sub_depth_map[sid]
            exp_sub_dr = (expect_depth_range[0] - sd_m, expect_depth_range[1] - sd_m)
        else:
            exp_sub_dr = None
        s_root, s_l, s_r = materialize_sub(sid)
        loc_l, loc_r, lay_offs, glob_ids, sz, off, lf_id = _extract_local_subtree(
            s_root, s_l, s_r, check_visited=True, check_depth_range=exp_sub_dr
        )
        del s_l, s_r
        m_sub = len(glob_ids)
        n_sub_lf = len(lf_id)
        total_int += m_sub
        total_lf += n_sub_lf

        ll_neg = -(loc_l[loc_l < 0] + 1)
        lr_neg = -(loc_r[loc_r < 0] + 1)
        assert len(ll_neg) + len(lr_neg) == n_sub_lf
        u_sub = np.concatenate((ll_neg, lr_neg))
        del ll_neg, lr_neg
        u_sub.sort()
        assert int(u_sub[0]) >= 0 and int(u_sub[-1]) < n
        if n_sub_lf > 1:
            assert int((u_sub[1:] > u_sub[:-1]).all())
        rem3 = u_sub & 7
        for b_i in range(8):
            sb = u_sub[rem3 == b_i] >> 3
            if len(sb):
                bit_m = np.uint8(1 << b_i)
                assert int((seen_bits[sb] & bit_m).any()) == 0
                seen_bits[sb] |= bit_m
        del u_sub, rem3

        nbytes += _stream_newick_sub(h, off, sz, lf_id, d4, lay_offs)

        sub_sz[sid] = n_sub_lf
        assert n_sub_lf > max_clade
        sub_root_key[sid] = (sid, int(glob_ids[0]))
        loc_is_top = np.zeros(m_sub, dtype=np.bool_)
        st = [0]
        while st:
            ul = st.pop()
            if ul < 0 or int(sz[ul]) <= max_clade:
                fg = (sid, ul) if ul < 0 else (sid, int(glob_ids[ul]))
                cid_t = next_cid
                next_cid += 1
                fr_cid_map[fg] = cid_t
                if ul < 0:
                    clade_of[-(ul + 1)] = cid_t
                else:
                    o = int(off[ul])
                    s_u = int(sz[ul])
                    clade_of[lf_id[o : o + s_u]] = cid_t
            else:
                loc_is_top[ul] = True
                ug = (sid, int(glob_ids[ul]))
                ll_u = int(loc_l[ul])
                lr_u = int(loc_r[ul])
                gl_u = (sid, ll_u) if ll_u < 0 else (sid, int(glob_ids[ll_u]))
                gr_u = (sid, lr_u) if lr_u < 0 else (sid, int(glob_ids[lr_u]))
                sub_top_adj[ug] = (gl_u, gr_u)
                st.append(lr_u)
                st.append(ll_u)

        if fused_csr is not None:
            fused_csr.feed_subtree(loc_l, loc_r, sz, off, lf_id, loc_is_top)

        del loc_l, loc_r, lay_offs, glob_ids, sz, off, lf_id, loc_is_top

    h.update(b";")
    nbytes += 1
    assert total_int == n - 1 and total_lf == n and int(_POP8[seen_bits].sum()) == n
    del seen_bits
    assert int((clade_of >= 0).all()) and int(clade_of.max()) == next_cid - 1

    # Assemble canonical global top_meta across cap nodes (-1, u) + subtree top nodes (sid, g)
    cap_sz = {}
    for u in cap_post:
        lc = int(cap_l[u])
        rc = int(cap_r[u])
        sl = sub_sz[-(lc + 1)] if lc < 0 else cap_sz[lc]
        sr = sub_sz[-(rc + 1)] if rc < 0 else cap_sz[rc]
        cap_sz[u] = sl + sr
    assert cap_sz[cap_root] == n

    top = []
    fr = []
    st = [(-1, cap_root)]
    while st:
        key = st.pop()
        if key[0] == -1:
            u = key[1]
            top.append(key)
            lc = int(cap_l[u])
            rc = int(cap_r[u])
            kl = sub_root_key[-(lc + 1)] if lc < 0 else (-1, lc)
            kr = sub_root_key[-(rc + 1)] if rc < 0 else (-1, rc)
            st.append(kr)
            st.append(kl)
        elif key in sub_top_adj:
            top.append(key)
            gl, gr = sub_top_adj[key]
            st.append(gr)
            st.append(gl)
        else:
            fr.append(key)

    assert len(fr) == next_cid and all(fr_cid_map[f] == cid for cid, f in enumerate(fr))
    kT = len(top)
    top_dim = len(fr)
    assert kT == top_dim - 1
    node_to_ti = {u: i for i, u in enumerate(top)}
    fr_to_cid = {f: cid for cid, f in enumerate(fr)}
    tlc = np.full(kT, -1, dtype=np.int32)
    trc = np.full(kT, -1, dtype=np.int32)
    tlo = np.zeros(kT, dtype=np.int32)
    tmid = np.zeros(kT, dtype=np.int32)
    thi = np.zeros(kT, dtype=np.int32)
    for i in range(kT - 1, -1, -1):
        key = top[i]
        if key[0] == -1:
            u = key[1]
            lc = int(cap_l[u])
            rc = int(cap_r[u])
            kl = sub_root_key[-(lc + 1)] if lc < 0 else (-1, lc)
            kr = sub_root_key[-(rc + 1)] if rc < 0 else (-1, rc)
        else:
            kl, kr = sub_top_adj[key]
        if kl in node_to_ti:
            li = node_to_ti[kl]
            tlc[i] = li
            lo_i = int(tlo[li])
            mid_i = int(thi[li])
        else:
            cid = fr_to_cid[kl]
            tlc[i] = -(cid + 1)
            lo_i = cid
            mid_i = cid
        if kr in node_to_ti:
            ri = node_to_ti[kr]
            trc[i] = ri
            assert int(tlo[ri]) == mid_i + 1
            hi_i = int(thi[ri])
        else:
            cid = fr_to_cid[kr]
            trc[i] = -(cid + 1)
            assert cid == mid_i + 1
            hi_i = cid
        tlo[i] = lo_i
        tmid[i] = mid_i
        thi[i] = hi_i
    csize = (thi - tlo + 1).tolist()
    top_meta = (top, fr, tlc, trc, tlo, tmid, thi, csize)
    return h.hexdigest(), nbytes, top_meta, clade_of


def stream_build_csr_hc(tree_spec, top_meta_self, top_meta_other, map_G, max_clade_self, top_cat_cols, stream_hc_D, csr_cap_hint, row_cap_hint, expected_ng, hc_arena_words=655360):
    """Standalone subtree CSR + HC streaming pass (Phase 3 on L)."""
    _, cap_l, _, materialize_sub = tree_spec
    n_subs = len(cap_l) + 1
    top_self = top_meta_self[0]
    top_by_sub = [set() for _ in range(n_subs)]
    for sid, gid in top_self:
        if sid >= 0:
            top_by_sub[sid].add(gid)
    builder = StreamCSRHCBuilder(top_meta_other, map_G, n_subs, top_cat_cols, stream_hc_D, csr_cap_hint, row_cap_hint, hc_arena_words=hc_arena_words)
    for sid in range(n_subs):
        s_root, s_l, s_r = materialize_sub(sid)
        loc_l, loc_r, _, glob_ids, sz, off, lf_id = _extract_local_subtree(s_root, s_l, s_r)
        del s_l, s_r
        tset = top_by_sub[sid]
        loc_is_top = sz > max_clade_self
        top_lids = np.flatnonzero(loc_is_top)
        assert len(top_lids) == len(tset) and set(glob_ids[top_lids].tolist()) == tset
        builder.feed_subtree(loc_l, loc_r, sz, off, lf_id, loc_is_top)
        del loc_l, loc_r, glob_ids, sz, off, lf_id, loc_is_top
    return builder.finalize(expected_ng)


# ==================== 128-BUCKET ULTRA-LOW-RAM EXACT INVERSION ENGINE ====================
def _inv_mergesort_bucket(arr):
    """Exact pure-integer vectorized bottom-up mergesort inversion counter on int32s (< 2^30)."""
    m = len(arr)
    if m <= 1:
        return 0
    inv = 0
    S = 16
    n_blk = m // S
    if n_blk > 0:
        b = arr[: n_blk * S].reshape(n_blk, S)
        iu, ju = np.triu_indices(S, k=1)
        inv += int((b[:, iu] > b[:, ju]).sum(dtype=np.int64))
        b.sort(axis=1)
    if m > n_blk * S:
        tail = arr[n_blk * S :]
        iu, ju = np.triu_indices(len(tail), k=1)
        inv += int((tail[iu] > tail[ju]).sum(dtype=np.int64))
        tail.sort()
    w = S
    while w < m:
        w2 = w << 1
        n_full = m // w2
        if n_full > 0:
            if w <= 8192:
                sub = arr[: n_full * w2].reshape(n_full, w2)
                comb = sub << 1
                comb[:, w:] |= 1
                comb.sort(axis=1, kind="quicksort")
                ar_w = np.arange(w2, dtype=np.int32)[None, :]
                pos_sum = ((comb & 1) * ar_w).sum(axis=1, dtype=np.int64)
                inv += n_full * ((w * (3 * w - 1)) >> 1) - int(pos_sum.sum())
                sub[:] = comb >> 1
            else:
                ww = w * w
                for i in range(n_full):
                    s0 = i * w2
                    s1 = s0 + w
                    s2 = s0 + w2
                    inv += ww - int(np.searchsorted(arr[s0:s1], arr[s1:s2], side="right").sum(dtype=np.int64))
                    arr[s0:s2].sort(kind="stable")
        rem_s = n_full * w2
        if rem_s + w < m:
            L = arr[rem_s : rem_s + w]
            R = arr[rem_s + w :]
            inv += len(L) * len(R) - int(np.searchsorted(L, R, side="right").sum(dtype=np.int64))
            arr[rem_s:].sort(kind="stable")
        w = w2
    return inv


def _inv_7bit_fast(c):
    """Exact 7-pass binary value-range inversion counter on uint8 values in 0..127."""
    tot = 0
    parts = [c]
    for bit in (64, 32, 16, 8, 4, 2, 1):
        nparts = []
        for p in parts:
            if len(p) <= 1:
                continue
            hi = (p & bit) != 0
            n1 = int(hi.sum())
            if n1 == 0 or n1 == len(p):
                if bit > 1:
                    nparts.append(p)
                continue
            cs1 = np.cumsum(hi, dtype=np.int32)
            tot += int(cs1.sum(dtype=np.int64)) - ((n1 * (n1 + 1)) >> 1)
            if bit > 1:
                nparts.append(p[~hi])
                nparts.append(p[hi])
        parts = nparts
    return tot


def inversions_msb_radix_128(a_box):
    """Exact O(n log n) low-RAM 128-bucket MSB-radix + mergesort inversion counter (clears a_box[0]!)."""
    a = a_box[0]
    a_box[0] = None
    n = len(a)
    B = (n - 1).bit_length()
    if n <= 65536 or B <= 13:
        return _inv_mergesort_bucket(a)
    sh7 = B - 7
    b7 = (a >> sh7).astype(np.uint8)
    tot = 0
    seen = np.zeros(128, dtype=np.int64)
    CH7 = 262144
    for s in range(0, n, CH7):
        c = b7[s : min(n, s + CH7)]
        cnt = np.bincount(c, minlength=128).astype(np.int64)
        suf_seen = np.cumsum(seen[::-1])[::-1]
        tot += int((cnt[:-1] * suf_seen[1:]).sum())
        tot += _inv_7bit_fast(c)
        seen += cnt
    buks = [np.empty(int(seen[i]), dtype=np.int32) for i in range(128)]
    bpos = [0] * 128
    CH_SC = 2097152
    for s in range(0, n, CH_SC):
        e = min(n, s + CH_SC)
        ac = a[s:e]
        bc = b7[s:e]
        hi3 = bc >> 4
        for g8 in range(8):
            mg = hi3 == g8
            if not mg.any():
                continue
            ag = ac[mg]
            bg = bc[mg] & 15
            base_b = g8 << 4
            for sub_b in range(16):
                sub = ag[bg == sub_b]
                k = len(sub)
                if k:
                    bv = base_b | sub_b
                    buks[bv][bpos[bv] : bpos[bv] + k] = sub
                    bpos[bv] += k
    del a, b7
    for bv in range(128):
        tot += _inv_mergesort_bucket(buks[bv])
        buks[bv] = None
    return tot


def inversions_from_buks(buks_box, inv_7bit):
    """Exact O(n log n) mergesort inversion count across pre-bucketed 128-row mmap buffer (clears buks_box[0]!)."""
    buks = buks_box[0]
    buks_box[0] = None
    tot = inv_7bit
    for bv in range(128):
        tot += _inv_mergesort_bucket(buks[bv])
    del buks
    return tot


def _inv_batch_u15(arr2d):
    """Exact pure-integer vectorized uint16 SIMD mergesort inversion count on (B, m) values <= 32767 (m pow2 >= 16)."""
    B, m = arr2d.shape
    a = arr2d.copy()
    inv = 0
    S = 16
    b = a.reshape(B * (m // S), S)
    iu, ju = np.triu_indices(S, k=1)
    inv += int((b[:, iu] > b[:, ju]).sum(dtype=np.int64))
    b.sort(axis=1)
    w = S
    while w < m:
        w2 = w << 1
        n_full = (B * m) // w2
        sub = a.reshape(n_full, w2)
        comb = sub << np.uint16(1)
        comb[:, w:] |= np.uint16(1)
        comb.sort(axis=1, kind="quicksort")
        ar_w = np.arange(w2, dtype=np.int32)[None, :]
        pos_sum = ((comb & np.uint16(1)).astype(np.int32) * ar_w).sum(axis=1, dtype=np.int64)
        inv += n_full * ((w * (3 * w - 1)) >> 1) - int(pos_sum.sum())
        sub[:] = comb >> np.uint16(1)
        w = w2
    return inv


def inversions_from_buks_u15(buks_box, inv_hi):
    """Exact O(n log n) pure-uint16 batched mergesort across 15-bit radix buckets (clears buks_box[0]!)."""
    buks = buks_box[0]
    buks_box[0] = None
    n_buks = buks.shape[0]
    tot = inv_hi
    for s in range(0, n_buks, 32):
        tot += _inv_batch_u15(buks[s : min(n_buks, s + 32)])
    del buks
    return tot


def inversions_direct(piL, piR):
    n = len(piL)
    posR = [0] * n
    for i, x in enumerate(piR):
        posR[x] = i
    mp = [posR[x] for x in piL]
    inv = 0
    for i in range(n):
        mi = mp[i]
        for j in range(i + 1, n):
            if mp[j] < mi:
                inv += 1
    return inv


# ==================== EXACT ZERO-HOLE MULTILEVEL SOLVERS ====================
def _extract_sub_rows_dense(sp, row_ids, col_to_pos, n_cols):
    offs, cols, vals = sp
    nr = len(row_ids)
    out = np.zeros((nr, n_cols), dtype=np.int16)
    cnt = np.zeros(nr, dtype=np.int32)
    starts = offs[row_ids]
    ends = offs[row_ids + 1]
    lens = ends - starts
    tot = int(lens.sum())
    if tot == 0:
        return out, cnt
    row_rep = np.repeat(np.arange(nr, dtype=np.int32), lens)
    base = np.empty(nr, dtype=np.int32)
    base[0] = 0
    if nr > 1:
        np.cumsum(lens[:-1], out=base[1:])
    flat = np.repeat(starts, lens) + (np.arange(tot, dtype=np.int32) - np.repeat(base, lens))
    c_all = cols[flat]
    v_all = vals[flat]
    pos = col_to_pos[c_all]
    keep = pos >= 0
    if keep.any():
        rk = row_rep[keep]
        pk = pos[keep]
        vk = v_all[keep]
        out[rk, pk] = vk
        cnt = np.bincount(rk, minlength=nr).astype(np.int32)
    return out, cnt


def _exact_top_split_half(k_indices, top_pat_w):
    k = len(k_indices)
    assert 1 <= k <= 16
    items = [(p, w) for p, w in top_pat_w.items() if w > 0]
    R = len(items)
    assert R >= 1
    P = np.array([p for p, _ in items], dtype=np.int32)
    W = np.array([w for _, w in items], dtype=np.int64)
    assert P.shape == (R, k)
    h1 = k >> 1
    h2 = k - h1
    n1 = 1 << h1
    n2 = 1 << h2
    S1 = np.empty((n1, h1), dtype=np.int32)
    for c in range(h1):
        S1[:, c] = np.where((np.arange(n1) >> c) & 1, -1, 1)
    S2 = np.empty((n2, h2), dtype=np.int32)
    for c in range(h2):
        S2[:, c] = np.where((np.arange(n2) >> c) & 1, -1, 1)
    lo = P[:, :h1] @ S1.T
    hi = P[:, h1:] @ S2.T
    tot = np.zeros((n2, n1), dtype=np.int64)
    zc = np.zeros((n2, n1), dtype=np.int64)
    for r in range(R):
        wr = int(W[r])
        d = hi[r][:, None] + lo[r][None, :]
        tot += wr * np.abs(d)
        zc += wr * (d == 0)
    tot_f = tot.reshape(1 << k)
    zc_f = zc.reshape(1 << k)
    mx = int(tot_f.max())
    att = np.flatnonzero(tot_f == mx)
    cnt = len(att)
    u_z, c_z = np.unique(zc_f[att], return_counts=True)
    mult_sc = ()
    for zv, cv in zip(u_z.tolist(), c_z.tolist()):
        mult_sc = _sc_add(mult_sc, _sc_mul(((zv, 1),), ((0, cv),)))
    s_rep = int(att[0])
    rep_mask = 0
    for c, u in enumerate(k_indices):
        if (s_rep >> c) & 1:
            rep_mask |= 1 << u
    return mx, cnt, mult_sc, rep_mask, R


def _exact_hadamard_cauchy_zero_hole(hc_pre, K_norm, Q_sw):
    m = len(K_norm)
    qsw = len(Q_sw)
    nr = hc_pre["nr"]
    assert (nr & 1) == 0 and nr > m and 4 * qsw > m
    assert hc_pre["nm"] == K_norm and hc_pre["sw"] == Q_sw
    qsw_sgn = hc_pre["qsw_sgn"]
    W = (nr + 63) >> 6
    col_bits = hc_pre["col_bits"][:, :W]
    if (nr & 63) != 0:
        tail_mask = (np.uint64(1) << np.uint64(nr & 63)) - np.uint64(1)
        assert int((col_bits[:, W - 1] & ~tail_mask).sum()) == 0

    half_nr = nr >> 1
    col_pops = _POP16[col_bits.view(np.uint16)].sum(axis=1, dtype=np.int32)
    assert int((col_pops == half_nr).all())

    # Exact zero-assumption orthogonality proof H^T H == nr * I_m:
    # For power-of-2 nr and large m (>= 512), apply exact pure-integer Radix-4/2 Butterfly FWHT.
    # By Parseval's exact integer identity <FWHT(u), FWHT(v)> = nr * <u, v>, if every column maps
    # to a SINGLE nonzero Walsh mode +-nr at a PAIRWISE DISTINCT non-zero index r_c != 0, then
    # H^T H = nr * I_m AND 1^T H = 0 identically (zero assumptions; falls back to pairwise XOR if not!).
    proved_orth = False
    if (nr & (nr - 1)) == 0 and nr >= 8 and m >= 512:
        dtype_x = np.int16 if nr <= 16384 else np.int32
        b_ch = max(1, min(m, (2 << 20) // nr))
        seen_idx = np.zeros(nr, dtype=np.uint8)
        ok_fwht = True
        for c0 in range(0, m, b_ch):
            c1 = min(m, c0 + b_ch)
            nc = c1 - c0
            bits = np.unpackbits(col_bits[c0:c1].view(np.uint8), axis=1, bitorder="little")
            X = 1 - (bits.astype(dtype_x) << 1)
            step = 1
            while (step << 2) <= nr:
                Xv = X.reshape(nc, -1, 4, step)
                x0 = Xv[:, :, 0, :].copy()
                x1 = Xv[:, :, 1, :].copy()
                x2 = Xv[:, :, 2, :].copy()
                x3 = Xv[:, :, 3, :]
                a0 = x0 + x1
                a1 = x0 - x1
                b0 = x2 + x3
                b1 = x2 - x3
                Xv[:, :, 0, :] = a0 + b0
                Xv[:, :, 1, :] = a1 + b1
                Xv[:, :, 2, :] = a0 - b0
                Xv[:, :, 3, :] = a1 - b1
                step <<= 2
            if step < nr:
                Xv = X.reshape(nc, -1, 2, step)
                a = Xv[:, :, 0, :].copy()
                b = Xv[:, :, 1, :]
                Xv[:, :, 0, :] = a + b
                Xv[:, :, 1, :] = a - b
            nz = X != 0
            if not (int((X[:, 0] == 0).all()) and int((nz.sum(axis=1) == 1).all())):
                ok_fwht = False
                break
            idx = np.argmax(nz, axis=1)
            vals = X[np.arange(nc), idx]
            if not (int(((vals == nr) | (vals == -nr)).all()) and int(seen_idx[idx].sum()) == 0):
                ok_fwht = False
                break
            seen_idx[idx] = 1
        if ok_fwht and int(seen_idx.sum()) == m:
            proved_orth = True
    elif (nr % 12) == 0 and m >= 512:
        nr_p = nr // 12
        if nr_p >= 8 and (nr_p & (nr_p - 1)) == 0:
            # Exact zero-assumption Paley-Sylvester (H_12^T (x) FWHT_{nr_p}) Parseval orthogonality proof!
            b_ch = max(1, min(m, (2 << 20) // nr))
            seen_idx = np.zeros(nr, dtype=np.uint8)
            ok_ps = True
            h12t = _H12.T
            for c0 in range(0, m, b_ch):
                c1 = min(m, c0 + b_ch)
                nc = c1 - c0
                bits = np.unpackbits(col_bits[c0:c1].view(np.uint8), axis=1, bitorder="little")
                X = (1 - (bits.astype(np.int32) << 1)).reshape(nc, 12, nr_p)
                X = np.einsum("ij,njk->nik", h12t, X)
                step = 1
                while (step << 2) <= nr_p:
                    Xv = X.reshape(nc, 12, -1, 4, step)
                    x0 = Xv[:, :, :, 0, :].copy()
                    x1 = Xv[:, :, :, 1, :].copy()
                    x2 = Xv[:, :, :, 2, :].copy()
                    x3 = Xv[:, :, :, 3, :]
                    a0 = x0 + x1
                    a1 = x0 - x1
                    b0 = x2 + x3
                    b1 = x2 - x3
                    Xv[:, :, :, 0, :] = a0 + b0
                    Xv[:, :, :, 1, :] = a1 + b1
                    Xv[:, :, :, 2, :] = a0 - b0
                    Xv[:, :, :, 3, :] = a1 - b1
                    step <<= 2
                if step < nr_p:
                    Xv = X.reshape(nc, 12, -1, 2, step)
                    a = Xv[:, :, :, 0, :].copy()
                    b = Xv[:, :, :, 1, :]
                    Xv[:, :, :, 0, :] = a + b
                    Xv[:, :, :, 1, :] = a - b
                Xf = X.reshape(nc, nr)
                nz = Xf != 0
                if not (int((Xf[:, 0] == 0).all()) and int((nz.sum(axis=1) == 1).all())):
                    ok_ps = False
                    break
                idx = np.argmax(nz, axis=1)
                vals = Xf[np.arange(nc), idx]
                if not (int(((vals == nr) | (vals == -nr)).all()) and int(seen_idx[idx].sum()) == 0):
                    ok_ps = False
                    break
                seen_idx[idx] = 1
            if ok_ps and int(seen_idx.sum()) == m:
                proved_orth = True

    if not proved_orth:
        _M1 = np.uint64(0x5555555555555555)
        _M2 = np.uint64(0x3333333333333333)
        _M4 = np.uint64(0x0F0F0F0F0F0F0F0F)
        _M8 = np.uint64(0x0101010101010101)
        for c1 in range(m - 1):
            x = col_bits[c1][None, :] ^ col_bits[c1 + 1 :]
            x = x - ((x >> np.uint64(1)) & _M1)
            x = (x & _M2) + ((x >> np.uint64(2)) & _M2)
            x = (x + (x >> np.uint64(4))) & _M4
            x_pops = ((x * _M8) >> np.uint64(56)).sum(axis=1, dtype=np.int64)
            assert int((x_pops == half_nr).all())

    z_max = qsw - 2
    while z_max >= 0 and 4 * z_max >= m:
        z_max -= 2
    cs_ub = _isqrt(nr * nr * m)
    assert cs_ub * cs_ub <= nr * nr * m < (cs_ub + 1) * (cs_ub + 1)
    margin = (nr * 4 * qsw - (nr * 4 * z_max + cs_ub)) if z_max >= 0 else (nr * 8)
    assert margin > 0

    z_plus_mask = 0
    for j, u in enumerate(Q_sw):
        if int(qsw_sgn[j]) == -1:
            z_plus_mask |= 1 << u

    exact_val = nr * 4 * qsw
    top_cnt = 1 << (m + 1)
    mult_sc = ((m + 1, 1),)
    info = {
        "rows": nr,
        "m_norm": m,
        "q_sw": qsw,
        "z_max_case2": z_max,
        "cs_l1_ub": cs_ub,
        "strict_margin": margin,
    }
    return exact_val, top_cnt, mult_sc, z_plus_mask, info


def _exact_kgroup_paired_even_zero_hole(sp, Z_norm, C_groups, Q_groups, k_top):
    ng = len(C_groups)
    m_z = len(Z_norm)
    m_a = len(C_groups[0])
    par = m_z & 1
    assert (m_a & 1) == par and 2 <= m_z <= 12 and 2 <= m_a <= 8
    nz_s = 1 << (m_z - 1)
    na_s = 1 << (m_a - 1)

    z_sgn = np.empty((nz_s, m_z), dtype=np.int16)
    for c in range(m_z - 1):
        z_sgn[:, c] = np.where((np.arange(nz_s) >> c) & 1, -1, 1)
    z_sgn[:, m_z - 1] = 1
    a_sgn = np.empty((na_s, m_a), dtype=np.int16)
    for c in range(m_a - 1):
        a_sgn[:, c] = np.where((np.arange(na_s) >> c) & 1, -1, 1)
    a_sgn[:, m_a - 1] = 1

    DZ = np.abs(z_sgn @ z_sgn.T)
    DA = np.abs(a_sgn @ a_sgn.T)
    nv = (m_z >> 1) + 1
    nu = (m_a >> 1) + 1
    M_v = [(DZ == (2 * v + par)).astype(np.int64) for v in range(nv)]
    N_u = [(DA == (2 * u + par)).astype(np.int64) for u in range(nu)]
    pow2_z = (np.int32(1) << np.arange(m_z - 1, dtype=np.int32))[None, :]
    pow2_a = (np.int32(1) << np.arange(m_a - 1, dtype=np.int32))[None, :]

    col_to_pos = np.full(k_top, -1, dtype=np.int32)
    for c, u in enumerate(Z_norm):
        col_to_pos[u] = c

    tot_z = np.zeros(nz_s, dtype=np.int64)
    cnt_z = [1] * nz_s
    mult_z = [((0, 1),)] * nz_s
    rep_a_by_g = [None] * ng
    w_cache = {}
    n_pairs_total = 0

    for g in range(ng):
        cg = C_groups[g]
        assert len(cg) == m_a
        for j, u in enumerate(cg):
            col_to_pos[u] = m_z + j
        rids = np.asarray(Q_groups[g], dtype=np.int32)
        nr_g = len(rids)
        assert (nr_g & 1) == 0
        mat, rcnt = _extract_sub_rows_dense(sp, rids, col_to_pos, m_z + m_a)
        for u in cg:
            col_to_pos[u] = -1
        assert int((rcnt == m_z + m_a).all())
        assert int(((mat == 1) | (mat == -1)).all())

        P = mat[:, :m_z]
        Q = mat[:, m_z:]
        flip_p = P[:, m_z - 1] < 0
        if flip_p.any():
            P[flip_p] = -P[flip_p]
            Q[flip_p] = -Q[flip_p]
        pos_q = Q[:, m_a - 1] > 0
        neg_q = ~pos_q
        n_half = nr_g >> 1
        assert int(pos_q.sum()) == n_half
        n_pairs_total += n_half

        p_pos = ((P[pos_q, : m_z - 1] < 0).astype(np.int32) * pow2_z).sum(axis=1)
        q_pos = ((Q[pos_q, : m_a - 1] < 0).astype(np.int32) * pow2_a).sum(axis=1)
        p_neg = ((P[neg_q, : m_z - 1] < 0).astype(np.int32) * pow2_z).sum(axis=1)
        q_neg = ((Q[neg_q, : m_a - 1] > 0).astype(np.int32) * pow2_a).sum(axis=1)

        k_pos = p_pos * na_s + q_pos
        k_neg = p_neg * na_s + q_neg
        bc_pos = np.bincount(k_pos, minlength=nz_s * na_s)
        bc_neg = np.bincount(k_neg, minlength=nz_s * na_s)
        assert np.array_equal(bc_pos, bc_neg)
        W_g = bc_pos.reshape(nz_s, na_s).astype(np.int64)
        w_key = W_g.tobytes()

        cached = w_cache.get(w_key)
        if cached is None:
            sc = np.zeros((nz_s, na_s), dtype=np.int64)
            zc = np.zeros((nz_s, na_s), dtype=np.int64)
            for v in range(nv):
                MW = M_v[v] @ W_g
                dv_val = (v << 1) + par
                for u in range(nu):
                    C_vu = MW @ N_u[u].T
                    du_val = (u << 1) + par
                    sc += (2 * (dv_val if dv_val >= du_val else du_val)) * C_vu
                    if par == 0 and v == 0 and u == 0:
                        zc += 2 * C_vu
                    elif v == u:
                        zc += C_vu
            g_max = sc.max(axis=1)
            g_att_cnt = np.empty(nz_s, dtype=np.int64)
            g_att_mult = [None] * nz_s
            g_rep_a = np.empty(nz_s, dtype=np.int32)
            for zi in range(nz_s):
                mx_z = int(g_max[zi])
                att_a = np.flatnonzero(sc[zi] == mx_z)
                g_att_cnt[zi] = len(att_a) << 1
                g_rep_a[zi] = int(att_a[0])
                u_z, c_z = np.unique(zc[zi, att_a], return_counts=True)
                ms = ()
                for zv, cv in zip(u_z.tolist(), c_z.tolist()):
                    ms = _sc_add(ms, _sc_mul(((zv, 1),), ((1, cv),)))
                g_att_mult[zi] = ms
            cached = (g_max, g_att_cnt, g_att_mult, g_rep_a)
            w_cache[w_key] = cached

        g_max, g_att_cnt, g_att_mult, g_rep_a = cached
        tot_z += g_max
        rep_a_by_g[g] = g_rep_a
        for zi in range(nz_s):
            cnt_z[zi] *= int(g_att_cnt[zi])
            mult_z[zi] = _sc_mul(mult_z[zi], g_att_mult[zi])

    mx_all = int(tot_z.max())
    att_z = np.flatnonzero(tot_z == mx_all)
    total_cnt = 0
    total_mult = ()
    for zi in att_z.tolist():
        total_cnt += cnt_z[zi] << 1
        total_mult = _sc_add(total_mult, _sc_mul(((1, 1),), mult_z[zi]))

    z_rep = int(att_z[0])
    rep_mask = 0
    for c, u in enumerate(Z_norm):
        if c < m_z - 1 and ((z_rep >> c) & 1):
            rep_mask |= 1 << u
    for g in range(ng):
        a_rep = int(rep_a_by_g[g][z_rep])
        for j, u in enumerate(C_groups[g]):
            if j < m_a - 1 and ((a_rep >> j) & 1):
                rep_mask |= 1 << u

    info = {
        "n_groups": ng,
        "m_z": m_z,
        "m_a": m_a,
        "total_paired_rows": n_pairs_total << 1,
        "unique_group_designs": len(w_cache),
        "exact_max": mx_all,
    }
    return mx_all, total_cnt, total_mult, rep_mask, info


def exact_multilevel_hc_side_zero_hole(sp, top_pat_w, hc_stream, top_csize, D_hc):
    offs, cols, vals = sp
    k_top = len(top_csize)
    n_levels = D_hc + 2
    K_by_sz = {}
    K_top_cat = []
    max_pow = 1 << (D_hc + 1)
    for u, s in enumerate(top_csize):
        if s > max_pow:
            K_top_cat.append(u)
        else:
            K_by_sz.setdefault(s, []).append(u)

    Sw = []
    Nm = []
    for d in range(D_hc):
        assert hc_stream[d] is not None
        Sw.append(hc_stream[d]["sw"])
        Nm.append(hc_stream[d]["nm"])
    k1_norm_s = set(Nm[0])
    K1_sw = [u for u in K_by_sz[2] if u not in k1_norm_s]
    sw_last = set(Sw[D_hc - 1])
    Z_norm = [u for u in K_by_sz[max_pow] if u not in sw_last]

    levels = [Nm[d] + Sw[d] for d in range(D_hc)]
    levels.append(Z_norm + K1_sw)
    levels.append(K_top_cat)
    assert sum(len(lv) for lv in levels) == k_top
    assert len(set(u for lv in levels for u in lv)) == k_top

    u_to_lv = np.empty(k_top, dtype=np.int8)
    for lv, us in enumerate(levels):
        u_to_lv[us] = lv

    # Chunked level verification (ZERO 100 MiB full-CSR lv_col allocation!)
    n_csr_rows = len(offs) - 1
    CH_LV = 262144
    for s in range(0, n_csr_rows, CH_LV):
        e = min(n_csr_rows, s + CH_LV)
        o_s = int(offs[s])
        o_e = int(offs[e])
        lv_c = u_to_lv[cols[o_s:o_e]]
        rel_o = offs[s:e] - o_s
        mn_c = np.minimum.reduceat(lv_c, rel_o)
        mx_c = np.maximum.reduceat(lv_c, rel_o)
        assert int((mn_c == mx_c).all()) and int((mn_c == D_hc).all())
    dk_rows = np.arange(n_csr_rows, dtype=np.int32)

    n_top_rows = sum(top_pat_w.values())
    cz = 0
    for d in range(D_hc):
        cz += (k_top - len(levels[d])) * hc_stream[d]["nr"]
    cz += (k_top - len(levels[D_hc])) * n_csr_rows
    cz += (k_top - len(levels[n_levels - 1])) * n_top_rows

    ng = 1 << D_hc
    is_k1sw = np.zeros(k_top, dtype=np.bool_)
    is_k1sw[K1_sw] = True
    assert len(K1_sw) % ng == 0
    m_a_exp = len(K1_sw) // ng
    n_dk = n_csr_rows
    # Chunked streaming group extraction (ZERO 80 MiB sig, ZERO 350 MiB global np.unique, ZERO 128 MiB global argsort!)
    inv_g16 = np.empty(n_dk, dtype=np.int16)
    grp_dict = {}
    u_grps_list = []
    CH_K = 262144
    for s in range(0, n_dk, CH_K):
        e = min(n_dk, s + CH_K)
        nb_k = e - s
        starts_k = offs[s:e]
        ends_k = offs[s + 1 : e + 1]
        lens_k = ends_k - starts_k
        o0_k = int(starts_k[0])
        o1_k = int(ends_k[-1])
        tot_k = o1_k - o0_k
        c_fk = cols[o0_k:o1_k]
        keep_k = is_k1sw[c_fk]
        row_rep_k = np.repeat(np.arange(nb_k, dtype=np.int32), lens_k)
        rr_k = row_rep_k[keep_k]
        cc_k = c_fk[keep_k]
        rc_k = np.bincount(rr_k, minlength=nb_k)
        assert int((rc_k == m_a_exp).all())
        sig_c = cc_k.reshape(nb_k, m_a_exp)
        if m_a_exp > 1:
            assert int((sig_c[:, 1:] > sig_c[:, :-1]).all())
        uc_rows, inv_c, _ = _unique_rows_fast(sig_c, return_inverse=True)
        map_c = np.empty(len(uc_rows), dtype=np.int16)
        for ui_c, rv_c in enumerate(uc_rows.tolist()):
            rt = tuple(rv_c)
            gid = grp_dict.get(rt)
            if gid is None:
                gid = len(u_grps_list)
                grp_dict[rt] = gid
                u_grps_list.append(rv_c)
            map_c[ui_c] = gid
        inv_g16[s:e] = map_c[inv_c]
    assert len(u_grps_list) == ng
    assert sorted(int(x) for row in u_grps_list for x in row) == sorted(K1_sw)
    cnt_g = np.bincount(inv_g16, minlength=ng)
    q_bufs = [np.empty(int(cnt_g[g]), dtype=np.int32) for g in range(ng)]
    q_pos = [0] * ng
    for s in range(0, n_dk, CH_K):
        e = min(n_dk, s + CH_K)
        ig_c = inv_g16[s:e]
        dr_c = dk_rows[s:e]
        o_c = np.argsort(ig_c, kind="stable")
        ig_s = ig_c[o_c]
        dr_s = dr_c[o_c]
        cc_g = np.bincount(ig_s, minlength=ng).tolist()
        p_c = 0
        for g in range(ng):
            cg_k = cc_g[g]
            if cg_k:
                p0 = q_pos[g]
                q_bufs[g][p0 : p0 + cg_k] = dr_s[p_c : p_c + cg_k]
                q_pos[g] = p0 + cg_k
                p_c += cg_k
    del inv_g16, dk_rows, cnt_g, q_pos
    grp_items = [(int(q_bufs[g][0]), q_bufs[g], u_grps_list[g]) for g in range(ng)]
    grp_items.sort(key=lambda x: x[0])
    C_groups = []
    Q_groups = []
    for _, rs, us in grp_items:
        Q_groups.append(rs)
        C_groups.append(us)
    del q_bufs, grp_items, u_grps_list, grp_dict
    assert sum(len(q) for q in Q_groups) == n_dk
    for gi in range(ng):
        for gj in range(ng):
            if gi != gj:
                cz += len(C_groups[gi]) * len(Q_groups[gj])

    mx_top, cnt_top, mult_top, rep_top, npat_top = _exact_top_split_half(levels[n_levels - 1], top_pat_w)
    mx_kg, cnt_kg, mult_kg, rep_kg, dk_info = _exact_kgroup_paired_even_zero_hole(sp, Z_norm, C_groups, Q_groups, k_top)

    tot_max = mx_top + mx_kg
    tot_cnt = cnt_top * cnt_kg
    tot_mult = _sc_mul(mult_top, mult_kg)
    tot_rep = rep_top | rep_kg
    hc_infos = []
    for d in range(D_hc):
        md, cd, mud, rd, hdi = _exact_hadamard_cauchy_zero_hole(hc_stream[d], Nm[d], Sw[d])
        hc_stream[d] = None
        tot_max += md
        tot_cnt *= cd
        tot_mult = _sc_mul(tot_mult, mud)
        assert (tot_rep & rd) == 0
        tot_rep |= rd
        hc_infos.append((d, hdi))

    info = {
        "bridge_levels": 0,
        "hc_cascade_depth": D_hc,
        "k_levels": [len(lv) for lv in levels],
        "q_levels": [hd[1]["rows"] for hd in hc_infos] + [n_dk, n_top_rows],
        "top_unique_collapsed_patterns": npat_top,
        "top_exact_max": mx_top,
        "cross_zeros_proven": cz,
        "hc_layers": {f"d{d}": hdi for d, hdi in hc_infos},
        "kgroup_paired_layer": dk_info,
    }
    return tot_max, tot_cnt, tot_mult, tot_rep, info


# ==================== O(1)-CLADE STREAMING ATTAINMENT (piL, DIRECT posR, OR RADIX BUKS!) ====================
def _compute_ord_top(top_meta, s_top):
    """Compute exact frontier-clade rank order induced by top sign vector s_top."""
    _, fr_top, tlc, trc, _, _, _, _ = top_meta
    top_dim = len(fr_top)
    ord_top = np.empty(top_dim, dtype=np.int16)
    pos_t = 0
    st = [0]
    while st:
        u = st.pop()
        if u < 0:
            ord_top[-u - 1] = pos_t
            pos_t += 1
        elif s_top[u] == -1:
            st.append(int(tlc[u]))
            st.append(int(trc[u]))
        else:
            st.append(int(trc[u]))
            st.append(int(tlc[u]))
    assert pos_t == top_dim
    return ord_top


def stream_dot_pi_and_clades(
    tree_spec,
    top_meta_self,
    top_meta_other,
    s_other,
    s_self,
    map_G,
    max_clade_self,
    n,
    output_pos_inverse=False,
    posR_rk_shift=None,
    stream_radix_buks=False,
    stream_radix_buks_u15=False,
    verify_frontier_shift=None,
):
    """
    Single-pass Subtree Direct Constructive Attainment & Full-Clade Verification:
      - output_pos_inverse=True (Side R): populates posR[n] DIRECTLY (ZERO piR array!),
        hashes pi_sub L2-hot into h_piR, verifies ALL clades using O(1) posR directly, and
        when verify_frontier_shift=(fr_self, ord_top_self, sh_fr) is passed, proves EVERY frontier
        clade lands at [ord << sh_fr, ((ord+1) << sh_fr) - 1] (proving posR >> sh_fr == ord_top_R[col_of]
        across all n leaves WITHOUT keeping col_of in RAM!).
      - stream_radix_buks_u15=True (Side L, with map_G=posR and verified posR_rk_shift=14):
        NEVER allocates piL or b7! Streams m_sub = posR[pi_sub] directly into ONE pure-uint16
        (n>>15, 32768) mmap bucket buffer (384 MiB at 201M!) while counting all 13-bit cross-bucket
        inversions via batched pure-uint16 SIMD mergesort on the fly!
      - stream_radix_buks=True: 128-row int32 radix streaming (power-of-2 n >= 128).
      - Default (piL mode, used in self-tests): populates piL[n] directly.
    """
    assert not (output_pos_inverse and (stream_radix_buks or stream_radix_buks_u15))
    assert not (stream_radix_buks and stream_radix_buks_u15)
    cap_root, cap_l, cap_r, materialize_sub = tree_spec
    n_subs = len(cap_l) + 1
    top_self = top_meta_self[0]
    ord_top = _compute_ord_top(top_meta_other, s_other) if posR_rk_shift is None else None

    if verify_frontier_shift is not None:
        fr_self_v, ord_top_self_v, sh_fr_v = verify_frontier_shift
        fr_sz_v = 1 << sh_fr_v
        fr_ord_by_sub = [{} for _ in range(n_subs)]
        for cid_f, (sid_f, gid_f) in enumerate(fr_self_v):
            assert sid_f >= 0
            fr_ord_by_sub[sid_f][gid_f] = int(ord_top_self_v[cid_f])
        fr_checked_cnt = 0

    flip_cap = {}
    flip_by_sub = [{} for _ in range(n_subs)]
    for i, (sid, gid) in enumerate(top_self):
        fl = 1 if s_self[i] == -1 else 0
        if sid == -1:
            flip_cap[gid] = fl
        else:
            flip_by_sub[sid][gid] = fl

    sub_order = []
    cap_post = []

    def walk_flipped(u):
        if u < 0:
            sub_order.append(-(u + 1))
            return
        lc = int(cap_l[u])
        rc = int(cap_r[u])
        if flip_cap[u]:
            walk_flipped(rc)
            walk_flipped(lc)
        else:
            walk_flipped(lc)
            walk_flipped(rc)
        cap_post.append(u)

    walk_flipped(cap_root)

    d4 = _build_dec4_lut()
    h_pi = hashlib.sha256()
    if output_pos_inverse:
        out_arr = np.full(n, -1, dtype=np.int32)  # posR[leaf] = position in piR
        seen_bits = None
        buks_buf = None
    elif stream_radix_buks:
        assert (n & (n - 1)) == 0 and n >= 128
        cap_b = n >> 7
        sh7 = n.bit_length() - 8
        buks_buf = np.empty((128, cap_b), dtype=np.int32)
        bpos = [0] * 128
        seen_b7 = np.zeros(128, dtype=np.int64)
        inv_7bit = 0
        out_arr = None
        seen_bits = np.zeros((n + 7) >> 3, dtype=np.uint8)
    elif stream_radix_buks_u15:
        assert (n & 32767) == 0
        n_buks_u15 = n >> 15
        assert 2 <= n_buks_u15 <= 8192
        buks_buf = np.empty((n_buks_u15, 32768), dtype=np.uint16)
        bpos_u15 = np.zeros(n_buks_u15, dtype=np.int32)
        seen_u15 = np.zeros(n_buks_u15, dtype=np.int64)
        inv_hi_u15 = 0
        out_arr = None
        seen_bits = np.zeros((n + 7) >> 3, dtype=np.uint8)
    else:
        out_arr = np.empty(n, dtype=np.int32)     # piL[pos] = leaf
        seen_bits = np.zeros((n + 7) >> 3, dtype=np.uint8)
        buks_buf = None
    pi_pos = 0
    sum_abs = 0
    sub_intv = {}

    for idx_s, sid in enumerate(sub_order):
        is_last_sub = idx_s == len(sub_order) - 1
        s_root, s_l, s_r = materialize_sub(sid)
        loc_l, loc_r, lay_offs, glob_ids, sz, off, lf_id = _extract_local_subtree(s_root, s_l, s_r)
        del s_l, s_r
        m_sub = len(glob_ids)
        n_sub_lf = len(lf_id)
        fmap = flip_by_sub[sid]
        loc_is_top = sz > max_clade_self
        top_lids = np.flatnonzero(loc_is_top)
        assert len(top_lids) == len(fmap) and set(glob_ids[top_lids].tolist()) == set(fmap.keys())
        if posR_rk_shift is not None:
            rk = (map_G[lf_id] >> posR_rk_shift).astype(np.int16)
        else:
            rk = ord_top[map_G[lf_id]].copy()
        loc_flip = np.zeros(m_sub, dtype=np.uint8)

        for li in range(len(lay_offs) - 2, -1, -1):
            a0, a1 = lay_offs[li], lay_offs[li + 1]
            lay_ids = np.arange(a0, a1, dtype=np.int32)
            qs = lay_ids[~loc_is_top[a0:a1]]
            if not len(qs):
                continue
            lu = loc_l[qs]
            ru = loc_r[qs]
            ml = lu >= 0
            mr = ru >= 0
            sz_l = np.ones(len(qs), dtype=np.int32)
            if ml.any():
                sz_l[ml] = sz[lu[ml]]
            sz_r = np.ones(len(qs), dtype=np.int32)
            if mr.any():
                sz_r[mr] = sz[ru[mr]]
            off_l = off[qs]
            sc = (sz_l << 16) | sz_r
            for code in np.unique(sc).tolist():
                idx = np.flatnonzero(sc == code).astype(np.int32)
                nla = code >> 16
                nlb = code & 65535
                q_sub = qs[idx]
                oa = off_l[idx]
                ob = oa + nla
                K = len(q_sub)
                W = nla + nlb
                is_c_rk = (
                    K > 0
                    and int(oa[0]) == 0
                    and K * W == len(rk)
                    and (K == 1 or int((oa[1:] - oa[:-1] == W).all()))
                )
                if nla == 1 and nlb == 1:
                    if is_c_rk:
                        rv2 = rk.reshape(K, 2)
                        a = rv2[:, 0]
                        b = rv2[:, 1]
                        assert int((a != b).all())
                        gt = a > b
                        sum_abs += K
                        if gt.any():
                            loc_flip[q_sub[gt]] = 1
                            tmp_a = a[gt].copy()
                            a[gt] = b[gt]
                            b[gt] = tmp_a
                    else:
                        CH1 = 524288
                        for cs in range(0, K, CH1):
                            ce = min(K, cs + CH1)
                            oa_c = oa[cs:ce]
                            ob_c = ob[cs:ce]
                            a = rk[oa_c]
                            b = rk[ob_c]
                            assert int((a != b).all())
                            gt = a > b
                            sum_abs += ce - cs
                            if gt.any():
                                loc_flip[q_sub[cs:ce][gt]] = 1
                                rk[oa_c[gt]] = b[gt]
                                rk[ob_c[gt]] = a[gt]
                elif nla == 2 and nlb == 1:
                    if is_c_rk:
                        rv3 = rk.reshape(K, 3)
                        a0v = rv3[:, 0]
                        a1v = rv3[:, 1]
                        b0v = rv3[:, 2]
                        assert int(((a0v < a1v) & (b0v != a0v) & (b0v != a1v)).all())
                        inv21 = (a0v > b0v).astype(np.int8) + (a1v > b0v).astype(np.int8)
                        dot21 = 2 - (inv21 << 1)
                        sum_abs += int(np.abs(dot21).sum(dtype=np.int64))
                        neg21 = dot21 < 0
                        if neg21.any():
                            loc_flip[q_sub[neg21]] = 1
                        lo0 = np.minimum(a0v, b0v)
                        hi0 = np.maximum(a0v, b0v)
                        mid = np.minimum(hi0, a1v)
                        hi1 = np.maximum(hi0, a1v)
                        rv3[:, 0] = lo0
                        rv3[:, 1] = mid
                        rv3[:, 2] = hi1
                    else:
                        a0v = rk[oa]
                        a1v = rk[oa + 1]
                        b0v = rk[ob]
                        assert int(((a0v < a1v) & (b0v != a0v) & (b0v != a1v)).all())
                        inv21 = (a0v > b0v).astype(np.int8) + (a1v > b0v).astype(np.int8)
                        dot21 = 2 - (inv21 << 1)
                        sum_abs += int(np.abs(dot21).sum(dtype=np.int64))
                        neg21 = dot21 < 0
                        if neg21.any():
                            loc_flip[q_sub[neg21]] = 1
                        lo0 = np.minimum(a0v, b0v)
                        hi0 = np.maximum(a0v, b0v)
                        rk[oa] = lo0
                        rk[oa + 1] = np.minimum(hi0, a1v)
                        rk[ob] = np.maximum(hi0, a1v)
                elif nla == 2 and nlb == 2:
                    if is_c_rk:
                        rv4 = rk.reshape(K, 4)
                        a0v = rv4[:, 0]
                        a1v = rv4[:, 1]
                        b0v = rv4[:, 2]
                        b1v = rv4[:, 3]
                        assert int(((a0v < a1v) & (b0v < b1v) & (a0v != b0v) & (a0v != b1v) & (a1v != b0v) & (a1v != b1v)).all())
                        inv22 = (
                            (a0v > b0v).astype(np.int8) + (a0v > b1v).astype(np.int8)
                            + (a1v > b0v).astype(np.int8) + (a1v > b1v).astype(np.int8)
                        )
                        dot22 = 4 - (inv22 << 1)
                        sum_abs += int(np.abs(dot22).sum(dtype=np.int64))
                        neg22 = dot22 < 0
                        if neg22.any():
                            loc_flip[q_sub[neg22]] = 1
                        x = np.maximum(a0v, b0v)
                        y = np.minimum(a1v, b1v)
                        c0 = np.minimum(a0v, b0v)
                        c3 = np.maximum(a1v, b1v)
                        rv4[:, 0] = c0
                        rv4[:, 1] = np.minimum(x, y)
                        rv4[:, 2] = np.maximum(x, y)
                        rv4[:, 3] = c3
                    else:
                        CH22 = 524288
                        for cs in range(0, K, CH22):
                            ce = min(K, cs + CH22)
                            oa_c = oa[cs:ce]
                            ob_c = ob[cs:ce]
                            a0v = rk[oa_c]
                            a1v = rk[oa_c + 1]
                            b0v = rk[ob_c]
                            b1v = rk[ob_c + 1]
                            assert int(((a0v < a1v) & (b0v < b1v) & (a0v != b0v) & (a0v != b1v) & (a1v != b0v) & (a1v != b1v)).all())
                            inv22 = (
                                (a0v > b0v).astype(np.int8) + (a0v > b1v).astype(np.int8)
                                + (a1v > b0v).astype(np.int8) + (a1v > b1v).astype(np.int8)
                            )
                            dot22 = 4 - (inv22 << 1)
                            sum_abs += int(np.abs(dot22).sum(dtype=np.int64))
                            neg22 = dot22 < 0
                            if neg22.any():
                                loc_flip[q_sub[cs:ce][neg22]] = 1
                            x = np.maximum(a0v, b0v)
                            y = np.minimum(a1v, b1v)
                            rk[oa_c] = np.minimum(a0v, b0v)
                            rk[oa_c + 1] = np.minimum(x, y)
                            rk[ob_c] = np.maximum(x, y)
                            rk[ob_c + 1] = np.maximum(a1v, b1v)
                elif nla == 4 and nlb == 4:
                    if is_c_rk:
                        rv8 = rk.reshape(K, 8)
                        a0v = rv8[:, 0]; a1v = rv8[:, 1]; a2v = rv8[:, 2]; a3v = rv8[:, 3]
                        b0v = rv8[:, 4]; b1v = rv8[:, 5]; b2v = rv8[:, 6]; b3v = rv8[:, 7]
                        assert int(((a0v < a1v) & (a1v < a2v) & (a2v < a3v) & (b0v < b1v) & (b1v < b2v) & (b2v < b3v)).all())
                        inv44 = (
                            (a0v > b0v).astype(np.int8) + (a0v > b1v).astype(np.int8) + (a0v > b2v).astype(np.int8) + (a0v > b3v).astype(np.int8)
                            + (a1v > b0v).astype(np.int8) + (a1v > b1v).astype(np.int8) + (a1v > b2v).astype(np.int8) + (a1v > b3v).astype(np.int8)
                            + (a2v > b0v).astype(np.int8) + (a2v > b1v).astype(np.int8) + (a2v > b2v).astype(np.int8) + (a2v > b3v).astype(np.int8)
                            + (a3v > b0v).astype(np.int8) + (a3v > b1v).astype(np.int8) + (a3v > b2v).astype(np.int8) + (a3v > b3v).astype(np.int8)
                        )
                        dot44 = 16 - (inv44.astype(np.int16) << 1)
                        sum_abs += int(np.abs(dot44).sum(dtype=np.int64))
                        neg44 = dot44 < 0
                        if neg44.any():
                            loc_flip[q_sub[neg44]] = 1
                        c0 = np.minimum(a0v, b0v); d0 = np.maximum(a0v, b0v)
                        c1 = np.minimum(a1v, b1v); d1 = np.maximum(a1v, b1v)
                        c2 = np.minimum(a2v, b2v); d2 = np.maximum(a2v, b2v)
                        c3 = np.minimum(a3v, b3v); d3 = np.maximum(a3v, b3v)
                        e1 = np.minimum(c2, d0); e2 = np.maximum(c2, d0)
                        o1 = np.minimum(c3, d1); o2 = np.maximum(c3, d1)
                        r1 = np.minimum(c1, e1); r2 = np.maximum(c1, e1)
                        r3 = np.minimum(o1, e2); r4 = np.maximum(o1, e2)
                        r5 = np.minimum(o2, d2); r6 = np.maximum(o2, d2)
                        assert int(((c0 < r1) & (r1 < r2) & (r2 < r3) & (r3 < r4) & (r4 < r5) & (r5 < r6) & (r6 < d3)).all())
                        rv8[:, 0] = c0; rv8[:, 1] = r1; rv8[:, 2] = r2; rv8[:, 3] = r3
                        rv8[:, 4] = r4; rv8[:, 5] = r5; rv8[:, 6] = r6; rv8[:, 7] = d3
                    else:
                        CH44 = 262144
                        for cs in range(0, K, CH44):
                            ce = min(K, cs + CH44)
                            oa_c = oa[cs:ce]
                            ob_c = ob[cs:ce]
                            a0v = rk[oa_c]
                            a1v = rk[oa_c + 1]
                            a2v = rk[oa_c + 2]
                            a3v = rk[oa_c + 3]
                            b0v = rk[ob_c]
                            b1v = rk[ob_c + 1]
                            b2v = rk[ob_c + 2]
                            b3v = rk[ob_c + 3]
                            assert int(((a0v < a1v) & (a1v < a2v) & (a2v < a3v) & (b0v < b1v) & (b1v < b2v) & (b2v < b3v)).all())
                            inv44 = (
                                (a0v > b0v).astype(np.int8) + (a0v > b1v).astype(np.int8) + (a0v > b2v).astype(np.int8) + (a0v > b3v).astype(np.int8)
                                + (a1v > b0v).astype(np.int8) + (a1v > b1v).astype(np.int8) + (a1v > b2v).astype(np.int8) + (a1v > b3v).astype(np.int8)
                                + (a2v > b0v).astype(np.int8) + (a2v > b1v).astype(np.int8) + (a2v > b2v).astype(np.int8) + (a2v > b3v).astype(np.int8)
                                + (a3v > b0v).astype(np.int8) + (a3v > b1v).astype(np.int8) + (a3v > b2v).astype(np.int8) + (a3v > b3v).astype(np.int8)
                            )
                            dot44 = 16 - (inv44.astype(np.int16) << 1)
                            sum_abs += int(np.abs(dot44).sum(dtype=np.int64))
                            neg44 = dot44 < 0
                            if neg44.any():
                                loc_flip[q_sub[cs:ce][neg44]] = 1
                            c0 = np.minimum(a0v, b0v); d0 = np.maximum(a0v, b0v)
                            c1 = np.minimum(a1v, b1v); d1 = np.maximum(a1v, b1v)
                            c2 = np.minimum(a2v, b2v); d2 = np.maximum(a2v, b2v)
                            c3 = np.minimum(a3v, b3v); d3 = np.maximum(a3v, b3v)
                            e1 = np.minimum(c2, d0); e2 = np.maximum(c2, d0)
                            o1 = np.minimum(c3, d1); o2 = np.maximum(c3, d1)
                            r1 = np.minimum(c1, e1); r2 = np.maximum(c1, e1)
                            r3 = np.minimum(o1, e2); r4 = np.maximum(o1, e2)
                            r5 = np.minimum(o2, d2); r6 = np.maximum(o2, d2)
                            assert int(((c0 < r1) & (r1 < r2) & (r2 < r3) & (r3 < r4) & (r4 < r5) & (r5 < r6) & (r6 < d3)).all())
                            rk[oa_c] = c0; rk[oa_c + 1] = r1; rk[oa_c + 2] = r2; rk[oa_c + 3] = r3
                            rk[ob_c] = r4; rk[ob_c + 1] = r5; rk[ob_c + 2] = r6; rk[ob_c + 3] = d3
                else:
                    ch = max(1, min(65536, 2097152 // W))
                    ar_w16 = np.arange(W, dtype=np.int16)[None, :]
                    if K > 1 and not int((oa[1:] > oa[:-1]).all()):
                        o_s = np.argsort(oa)
                        oa = oa[o_s]
                        q_sub = q_sub[o_s]
                    if K >= 16 and int((oa[1:] - oa[:-1] == W).all()):
                        o0 = int(oa[0])
                        rk_v = rk[o0 : o0 + K * W].reshape(K, W)
                        for cs in range(0, K, ch):
                            ce = min(K, cs + ch)
                            sub = rk_v[cs:ce]
                            comb = sub.astype(np.uint16) << np.uint16(1)
                            comb[:, nla:] |= np.uint16(1)
                            comb.sort(axis=1, kind="quicksort")
                            assert int(((comb[:, 1:] >> np.uint16(1)) > (comb[:, :-1] >> np.uint16(1))).all())
                            pos_sum = ((comb & np.uint16(1)).astype(np.int16) * ar_w16).sum(axis=1, dtype=np.int64)
                            dot_v = 2 * pos_sum - nlb * (nlb - 1) - nla * nlb
                            sum_abs += int(np.abs(dot_v).sum())
                            neg_m = dot_v < 0
                            if neg_m.any():
                                loc_flip[q_sub[cs:ce][neg_m]] = 1
                            sub[:] = (comb >> np.uint16(1)).astype(np.int16)
                    else:
                        ar_w = np.arange(W, dtype=np.int32)[None, :]
                        for cs in range(0, K, ch):
                            ce = min(K, cs + ch)
                            idx_w = oa[cs:ce, None] + ar_w
                            comb = rk[idx_w].astype(np.uint16) << np.uint16(1)
                            comb[:, nla:] |= np.uint16(1)
                            comb.sort(axis=1, kind="quicksort")
                            assert int(((comb[:, 1:] >> np.uint16(1)) > (comb[:, :-1] >> np.uint16(1))).all())
                            pos_sum = ((comb & np.uint16(1)).astype(np.int16) * ar_w16).sum(axis=1, dtype=np.int64)
                            dot_v = 2 * pos_sum - nlb * (nlb - 1) - nla * nlb
                            sum_abs += int(np.abs(dot_v).sum())
                            neg_m = dot_v < 0
                            if neg_m.any():
                                loc_flip[q_sub[cs:ce][neg_m]] = 1
                            rk[idx_w] = (comb >> np.uint16(1)).astype(np.int16)
        del rk, off, lf_id

        for lid in np.flatnonzero(loc_is_top).tolist():
            loc_flip[lid] = fmap[int(glob_ids[lid])]
        if verify_frontier_shift is not None:
            fr_lids = np.flatnonzero(sz == fr_sz_v)
            fmap_fr = fr_ord_by_sub[sid]
            fr_gids = glob_ids[fr_lids].tolist()
            assert len(fr_lids) == len(fmap_fr) and set(fr_gids) == set(fmap_fr.keys())
        del glob_ids, loc_is_top

        pi_sub = np.empty(n_sub_lf, dtype=np.int32) if (output_pos_inverse or stream_radix_buks or stream_radix_buks_u15) else out_arr[pi_pos : pi_pos + n_sub_lf]
        loc_off = np.empty(m_sub, dtype=np.int32)
        loc_off[0] = 0
        for li in range(len(lay_offs) - 1):
            a0, a1 = lay_offs[li], lay_offs[li + 1]
            lc = loc_l[a0:a1]
            rc = loc_r[a0:a1]
            fl = loc_flip[a0:a1] != 0
            oc = loc_off[a0:a1]
            ml = lc >= 0
            mr = rc >= 0
            if ml.all():
                sl = sz[lc]
            elif ml.any():
                sl = np.ones(a1 - a0, dtype=np.int32)
                sl[ml] = sz[lc[ml]]
            else:
                sl = 1
            if mr.all():
                sr = sz[rc]
            elif mr.any():
                sr = np.ones(a1 - a0, dtype=np.int32)
                sr[mr] = sz[rc[mr]]
            else:
                sr = 1
            off_l = np.where(fl, oc + sr, oc)
            off_r = np.where(fl, oc, oc + sl)
            if ml.all():
                loc_off[lc] = off_l
            elif not ml.any():
                pi_sub[off_l] = -(lc + 1)
            else:
                loc_off[lc[ml]] = off_l[ml]
                pi_sub[off_l[~ml]] = -(lc[~ml] + 1)
            if mr.all():
                loc_off[rc] = off_r
            elif not mr.any():
                pi_sub[off_r] = -(rc + 1)
            else:
                loc_off[rc[mr]] = off_r[mr]
                pi_sub[off_r[~mr]] = -(rc[~mr] + 1)
        del loc_off, loc_flip, sz

        # L2-cache-hot streaming SHA-256 of attaining pi!
        _hash_perm_chunk_update(h_pi, pi_sub, d4, is_last_sub)

        # Independent O(1) clade contiguity verification directly from pi_sub / posR!
        mn_v = int(pi_sub.min())
        mx_v = int(pi_sub.max())
        assert mn_v >= 0 and mx_v < n
        if output_pos_inverse:
            assert int((out_arr[pi_sub] == -1).all())
            out_arr[pi_sub] = np.arange(pi_pos, pi_pos + n_sub_lf, dtype=np.int32)
            del pi_sub

            def _pos_lookup(lvs):
                p = out_arr[lvs]
                assert int(((p >= pi_pos) & (p < pi_pos + n_sub_lf)).all())
                return p
            exp_mn = pi_pos
            exp_mx = pi_pos + n_sub_lf - 1
        else:
            span = mx_v - mn_v + 1
            if span <= (n_sub_lf << 2):
                loc_p = np.full(span, -1, dtype=np.int32)
                loc_p[pi_sub - mn_v] = np.arange(n_sub_lf, dtype=np.int32)
                assert int((loc_p >= 0).sum()) == n_sub_lf  # proves all n_sub_lf values in pi_sub are distinct!

                def _pos_lookup(lvs):
                    p = loc_p[lvs - mn_v]
                    assert int((p >= 0).all())
                    return p
            else:
                o_pi = np.argsort(pi_sub).astype(np.int32)
                pi_s = pi_sub[o_pi]
                if n_sub_lf > 1:
                    assert int((pi_s[1:] > pi_s[:-1]).all())

                def _pos_lookup(lvs):
                    idx_l = np.searchsorted(pi_s, lvs)
                    assert int((pi_s[idx_l] == lvs).all())
                    return o_pi[idx_l]
            # Collision-free 16 MiB 1-bit seen_bits check & set (pi_sub already proven strictly distinct!)
            rem3 = pi_sub & 7
            for b_i in range(8):
                sb = pi_sub[rem3 == b_i] >> 3
                if len(sb):
                    bit_m = np.uint8(1 << b_i)
                    assert int((seen_bits[sb] & bit_m).any()) == 0
                    seen_bits[sb] |= bit_m
            if stream_radix_buks:
                m_sub_v = map_G[pi_sub]
                del pi_sub
                b7_sub = (m_sub_v >> sh7).astype(np.uint8)
                for s7 in range(0, n_sub_lf, 262144):
                    c7 = b7_sub[s7 : min(n_sub_lf, s7 + 262144)]
                    cnt7 = np.bincount(c7, minlength=128).astype(np.int64)
                    suf7 = np.cumsum(seen_b7[::-1])[::-1]
                    inv_7bit += int((cnt7[:-1] * suf7[1:]).sum())
                    inv_7bit += _inv_7bit_fast(c7)
                    seen_b7 += cnt7
                hi3 = b7_sub >> 4
                for g8 in range(8):
                    mg = hi3 == g8
                    if not mg.any():
                        continue
                    ag = m_sub_v[mg]
                    bg = b7_sub[mg] & 15
                    base_b = g8 << 4
                    for sub_b in range(16):
                        sub_m = ag[bg == sub_b]
                        k_m = len(sub_m)
                        if k_m:
                            bv = base_b | sub_b
                            p0 = bpos[bv]
                            assert p0 + k_m <= cap_b
                            buks_buf[bv, p0 : p0 + k_m] = sub_m
                            bpos[bv] = p0 + k_m
                del m_sub_v, b7_sub
            elif stream_radix_buks_u15:
                m_sub_v = map_G[pi_sub]
                del pi_sub
                hi_u = (m_sub_v >> 15).astype(np.uint16)
                lo_u = (m_sub_v & 32767).astype(np.uint16)
                del m_sub_v
                if (n_sub_lf & 16383) == 0:
                    hi_2d = hi_u.reshape(-1, 16384)
                    inv_hi_u15 += _inv_batch_u15(hi_2d)
                    for c_i in range(len(hi_2d)):
                        cnt_c = np.bincount(hi_2d[c_i], minlength=n_buks_u15).astype(np.int64)
                        suf_c = np.cumsum(seen_u15[::-1])[::-1]
                        inv_hi_u15 += int((cnt_c[:-1] * suf_c[1:]).sum())
                        seen_u15 += cnt_c
                else:
                    cnt_c = np.bincount(hi_u, minlength=n_buks_u15).astype(np.int64)
                    suf_c = np.cumsum(seen_u15[::-1])[::-1]
                    inv_hi_u15 += int((cnt_c[:-1] * suf_c[1:]).sum())
                    inv_hi_u15 += _inv_mergesort_bucket(hi_u.astype(np.int32))
                    seen_u15 += cnt_c
                SH_SC = np.uint32(19)
                MK_SC = np.uint32(0x7FFFF)
                CH_SC = 393216
                for s_sc in range(0, n_sub_lf, CH_SC):
                    e_sc = min(n_sub_lf, s_sc + CH_SC)
                    k_sc = e_sc - s_sc
                    h_h = hi_u[s_sc:e_sc]
                    l_h = lo_u[s_sc:e_sc]
                    cnt_h = np.bincount(h_h, minlength=n_buks_u15).astype(np.int32)
                    ar_sc = np.arange(k_sc, dtype=np.uint32)
                    key = (h_h.astype(np.uint32) << SH_SC) | ar_sc
                    key.sort(kind="quicksort")
                    hi_s = (key >> SH_SC).astype(np.int32)
                    lo_s = l_h[key & MK_SC]
                    st_l = np.cumsum(cnt_h, dtype=np.int32) - cnt_h
                    loc_rk = ar_sc.view(np.int32) - np.repeat(st_l, cnt_h)
                    assert int((bpos_u15 + cnt_h <= 32768).all())
                    dest = (hi_s << 15) + np.repeat(bpos_u15, cnt_h) + loc_rk
                    buks_buf.ravel()[dest] = lo_s
                    bpos_u15 += cnt_h
                del hi_u, lo_u
            exp_mn = 0
            exp_mx = n_sub_lf - 1

        mn = np.empty(m_sub, dtype=np.int32)
        mx = np.empty(m_sub, dtype=np.int32)
        for li in range(len(lay_offs) - 2, -1, -1):
            a0, a1 = lay_offs[li], lay_offs[li + 1]
            lc = loc_l[a0:a1]
            rc = loc_r[a0:a1]
            ml = lc >= 0
            mr = rc >= 0
            if ml.all():
                mn_l = mn[lc]
                mx_l = mx[lc]
            elif not ml.any():
                mn_l = _pos_lookup(-(lc + 1))
                mx_l = mn_l
            else:
                mn_l = np.empty(a1 - a0, dtype=np.int32)
                mx_l = np.empty(a1 - a0, dtype=np.int32)
                lci = lc[ml]
                mn_l[ml] = mn[lci]
                mx_l[ml] = mx[lci]
                pl = _pos_lookup(-(lc[~ml] + 1))
                mn_l[~ml] = pl
                mx_l[~ml] = pl
            if mr.all():
                mn_r = mn[rc]
                mx_r = mx[rc]
            elif not mr.any():
                mn_r = _pos_lookup(-(rc + 1))
                mx_r = mn_r
            else:
                mn_r = np.empty(a1 - a0, dtype=np.int32)
                mx_r = np.empty(a1 - a0, dtype=np.int32)
                rci = rc[mr]
                mn_r[mr] = mn[rci]
                mx_r[mr] = mx[rci]
                pr = _pos_lookup(-(rc[~mr] + 1))
                mn_r[~mr] = pr
                mx_r[~mr] = pr
            assert int(((mx_l + 1 == mn_r) | (mx_r + 1 == mn_l)).all())
            mn[a0:a1] = np.minimum(mn_l, mn_r)
            mx[a0:a1] = np.maximum(mx_l, mx_r)
        assert int(mn[0]) == exp_mn and int(mx[0]) == exp_mx
        if verify_frontier_shift is not None:
            for ul_f, gid_f in zip(fr_lids.tolist(), fr_gids):
                rk_exp = fmap_fr[gid_f]
                assert int(mn[ul_f]) == (rk_exp << sh_fr_v) and int(mx[ul_f]) == ((rk_exp + 1) << sh_fr_v) - 1
            fr_checked_cnt += len(fr_lids)
        sub_intv[sid] = (pi_pos, pi_pos + n_sub_lf - 1)
        pi_pos += n_sub_lf
        del loc_l, loc_r, mn, mx

    assert pi_pos == n
    if verify_frontier_shift is not None:
        assert fr_checked_cnt == len(fr_self_v)
    if output_pos_inverse:
        assert int((out_arr >= 0).all())
    else:
        assert int(_POP8[seen_bits].sum()) == n
        del seen_bits

    cap_intv = {}
    for u in cap_post:
        lc = int(cap_l[u])
        rc = int(cap_r[u])
        mn_l, mx_l = sub_intv[-(lc + 1)] if lc < 0 else cap_intv[lc]
        mn_r, mx_r = sub_intv[-(rc + 1)] if rc < 0 else cap_intv[rc]
        assert (mx_l + 1 == mn_r) or (mx_r + 1 == mn_l)
        cap_intv[u] = (mn_l if mn_l < mn_r else mn_r, mx_l if mx_l > mx_r else mx_r)
    assert cap_intv[cap_root] == (0, n - 1)
    if stream_radix_buks:
        assert int(seen_b7.sum()) == n and all(p == cap_b for p in bpos)
        return sum_abs, buks_buf, inv_7bit, h_pi.hexdigest()
    if stream_radix_buks_u15:
        assert int(seen_u15.sum()) == n and int((bpos_u15 == 32768).all())
        return sum_abs, buks_buf, inv_hi_u15, h_pi.hexdigest()
    return sum_abs, out_arr, h_pi.hexdigest()


# ==================== EIGHT BUILT-IN BRUTE-FORCE SELF-TESTS ====================
def _parse_small_newick_intonly(s, n):
    left = []
    right = []
    pos = 0

    def parse():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            a = parse()
            assert s[pos] == ","
            pos += 1
            b = parse()
            assert s[pos] == ")"
            pos += 1
            idx = len(left)
            left.append(a)
            right.append(b)
            return idx
        j = pos
        while j < len(s) and s[j].isdigit():
            j += 1
        v = int(s[pos:j])
        pos = j
        return -(v + 1)

    r = parse()
    assert s[pos] == ";" and len(left) == n - 1
    return r, np.array(left, dtype=np.int32), np.array(right, dtype=np.int32)


def _run_self_tests():
    # Self-test 1: 9-digit DEC4 formatter exactness on boundary values 0..999,999,999
    d4 = _build_dec4_lut()
    t_lv = np.array([0, 1, 9, 10, 99, 9999, 10000, 9999999, 10000000, 99999999, 100000000, 134217727, 999999999], dtype=np.int32)
    dg = _dec_digs_fast9(t_lv)
    ln = dg + 1
    ends = np.cumsum(ln, dtype=np.int32)
    starts = ends - ln
    buf = np.full(int(ln.sum()), 44, dtype=np.uint8)
    _fill_dec4_9(buf, starts, dg, t_lv, d4)
    assert buf[:-1].tobytes().decode() == ",".join(str(int(x)) for x in t_lv)

    # Self-test 2: Streaming Newick SHA-256 + exact complete-tree height check on 2-subtree B_4 (16 leaves)
    nwk16 = "((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))));"
    s0_r, s0_l, s0_ri = _parse_small_newick_intonly("(((0,1),(2,3)),((4,5),(6,7)));", 8)
    s1_r, s1_l, s1_ri = _parse_small_newick_intonly("(((8,9),(10,11)),((12,13),(14,15)));", 8)
    subs16 = [(s0_r, s0_l, s0_ri), (s1_r, s1_l, s1_ri)]
    spec16 = (0, np.array([-1], dtype=np.int32), np.array([-2], dtype=np.int32), lambda sid: subs16[sid])
    h16, b16, tm16, cl16 = stream_verify_hash_split(spec16, 4, 16, expect_depth_range=(4, 4))
    assert b16 == len(nwk16) and h16 == hashlib.sha256(nwk16.encode()).hexdigest()

    # Self-test 3: Euler-Tour Sparse-Table RMQ LCA vs exact interval definition on top_dim = 64
    rng = np.random.default_rng(20261216)
    r64, l64, ri64 = _build_cap_tree(64)
    # Build top_meta for B_6
    tlc64 = np.empty(63, dtype=np.int32)
    trc64 = np.empty(63, dtype=np.int32)
    # Re-index cap tree so root is 0 in DFS preorder
    order64 = []
    st64 = [r64]
    while st64:
        u = st64.pop()
        order64.append(u)
        if l64[u] >= 0:
            st64.append(int(ri64[u]))
            st64.append(int(l64[u]))
    mp64 = {u: i for i, u in enumerate(order64)}
    for i, u in enumerate(order64):
        lc = int(l64[u])
        rc = int(ri64[u])
        tlc64[i] = mp64[lc] if lc >= 0 else lc
        trc64[i] = mp64[rc] if rc >= 0 else rc
    rmq64 = _build_rmq_lca(tlc64, trc64, 64)
    tlo64 = np.zeros(63, dtype=np.int32)
    tmid64 = np.zeros(63, dtype=np.int32)
    thi64 = np.zeros(63, dtype=np.int32)
    for i in range(62, -1, -1):
        lc, rc = int(tlc64[i]), int(trc64[i])
        tlo64[i] = -(lc + 1) if lc < 0 else tlo64[lc]
        tmid64[i] = -(lc + 1) if lc < 0 else thi64[lc]
        thi64[i] = -(rc + 1) if rc < 0 else thi64[rc]
    aa = np.repeat(np.arange(64, dtype=np.int32), 64)
    bb = np.tile(np.arange(64, dtype=np.int32), 64)
    neq = aa != bb
    aa = aa[neq]
    bb = bb[neq]
    k_q, s_q = _rmq_lca_vec(aa, bb, rmq64)
    ok_q = (
        ((s_q > 0) & (tlo64[k_q] <= aa) & (aa <= tmid64[k_q]) & (tmid64[k_q] < bb) & (bb <= thi64[k_q]))
        | ((s_q < 0) & (tlo64[k_q] <= bb) & (bb <= tmid64[k_q]) & (tmid64[k_q] < aa) & (aa <= thi64[k_q]))
    )
    assert int(ok_q.all())

    # Self-test 4: Exact 128-bucket MSB-radix inversion counter vs O(n^2) direct (n=200) & mergesort (n=70000)
    p1 = rng.permutation(200).astype(np.int32)
    p2 = rng.permutation(200).astype(np.int32)
    pos2 = np.empty(200, dtype=np.int32)
    pos2[p2] = np.arange(200, dtype=np.int32)
    assert inversions_msb_radix_128([pos2[p1]]) == inversions_direct(p1.tolist(), p2.tolist())
    a70 = rng.permutation(70000).astype(np.int32)
    a70_c = a70.copy()
    assert inversions_msb_radix_128([a70]) == _inv_mergesort_bucket(a70_c)

    # Self-test 5: Exact _exact_top_split_half vs brute-force on k=6 (64 sign states)
    k_st = 6
    pats = {}
    for _ in range(15):
        row = tuple(int(x) for x in rng.integers(-2, 3, size=k_st))
        if any(row):
            pats[row] = pats.get(row, 0) + int(rng.integers(1, 5))
    mx_h, cnt_h, mult_h, _, _ = _exact_top_split_half(list(range(k_st)), pats)
    bf_mx = -1
    bf_cnt = 0
    bf_mult = 0
    for s in range(1 << k_st):
        sg = [-1 if ((s >> c) & 1) else 1 for c in range(k_st)]
        sc = 0
        zc = 0
        for row, w in pats.items():
            d = sum(row[c] * sg[c] for c in range(k_st))
            sc += w * abs(d)
            if d == 0:
                zc += w
        if sc > bf_mx:
            bf_mx = sc
            bf_cnt = 1
            bf_mult = 1 << zc
        elif sc == bf_mx:
            bf_cnt += 1
            bf_mult += 1 << zc
    assert mx_h == bf_mx and cnt_h == bf_cnt and _sc_to_int(mult_h) == bf_mult

    # Self-test 6: Exact zero-hole Hadamard-Cauchy vs brute force over all 2^5 sign vectors
    H8 = np.array([[1 if ((r & c).bit_count() & 1) == 0 else -1 for c in range(1, 4)] for r in range(8)], dtype=np.int16)
    cb8 = np.zeros((3, 1), dtype=np.uint64)
    for c in range(3):
        for r in range(8):
            if H8[r, c] == -1:
                cb8[c, 0] |= np.uint64(1) << np.uint64(r)
    hc_pre8 = {"nr": 8, "nm": [0, 1, 2], "sw": [3, 4], "qsw_sgn": np.array([1, -1], dtype=np.int8), "col_bits": cb8}
    mx_hc, cnt_hc, mult_hc, _, _ = _exact_hadamard_cauchy_zero_hole(hc_pre8, [0, 1, 2], [3, 4])
    bf_mx = -1
    bf_cnt = 0
    bf_mult = 0
    for s in range(32):
        x = np.array([-1 if ((s >> c) & 1) else 1 for c in range(3)], dtype=np.int16)
        y = np.array([-1 if ((s >> (3 + j)) & 1) else 1 for j in range(2)], dtype=np.int16)
        v = H8 @ x + 4 * (y[0] - y[1])
        sc = int(np.abs(v).sum())
        zc = int((v == 0).sum())
        if sc > bf_mx:
            bf_mx = sc
            bf_cnt = 1
            bf_mult = 1 << zc
        elif sc == bf_mx:
            bf_cnt += 1
            bf_mult += 1 << zc
    assert mx_hc == bf_mx and cnt_hc == bf_cnt and _sc_to_int(mult_hc) == bf_mult

    # Self-test 7: Exact same-parity (BOTH even-even 4x2 AND odd-odd 5x3!) +-paired k-group solver vs brute force
    for mz_t, ma_t, ng_t in ((4, 2, 2), (5, 3, 2)):
        k_t = mz_t + ng_t * ma_t
        r_offs = [0]
        r_cols = []
        r_vals = []
        full_M = []
        C_g = [[mz_t + g * ma_t + j for j in range(ma_t)] for g in range(ng_t)]
        Q_g = [[] for _ in range(ng_t)]
        rid = 0
        for g in range(ng_t):
            for _ in range(6):
                pv = [1 if int(x) else -1 for x in rng.integers(0, 2, size=mz_t)]
                qv = [1 if int(x) else -1 for x in rng.integers(0, 2, size=ma_t)]
                for sgn_q in (1, -1):
                    row_f = [0] * k_t
                    for c in range(mz_t):
                        row_f[c] = pv[c]
                    for j in range(ma_t):
                        row_f[C_g[g][j]] = sgn_q * qv[j]
                    full_M.append(row_f)
                    Q_g[g].append(rid)
                    rid += 1
                    for col_i in range(k_t):
                        if row_f[col_i]:
                            r_cols.append(col_i)
                            r_vals.append(row_f[col_i])
                    r_offs.append(len(r_cols))
        sp_t = (np.array(r_offs, dtype=np.int32), np.array(r_cols, dtype=np.int16), np.array(r_vals, dtype=np.int8))
        mx_kg, cnt_kg, mult_kg, _, _ = _exact_kgroup_paired_even_zero_hole(sp_t, list(range(mz_t)), C_g, Q_g, k_t)
        FM = np.array(full_M, dtype=np.int16)
        bf_mx = -1
        bf_cnt = 0
        bf_mult = 0
        for s in range(1 << k_t):
            sv = np.array([-1 if ((s >> c) & 1) else 1 for c in range(k_t)], dtype=np.int16)
            d = FM @ sv
            sc = int(np.abs(d).sum())
            zc = int((d == 0).sum())
            if sc > bf_mx:
                bf_mx = sc
                bf_cnt = 1
                bf_mult = 1 << zc
            elif sc == bf_mx:
                bf_cnt += 1
                bf_mult += 1 << zc
        assert mx_kg == bf_mx and cnt_kg == bf_cnt and _sc_to_int(mult_kg) == bf_mult

    # Self-test 8: Direct stream_dot_pi_and_clades (piL, posR, posR_rk_shift, AND stream_radix_buks + inversions_from_buks)!
    r0_r, r0_l, r0_ri = _parse_small_newick_intonly("(((0,4),(8,12)),((1,5),(9,13)));", 8)
    r1_r, r1_l, r1_ri = _parse_small_newick_intonly("(((2,6),(10,14)),((3,7),(11,15)));", 8)
    subs16R = [(r0_r, r0_l, r0_ri), (r1_r, r1_l, r1_ri)]
    spec16R = (0, np.array([-1], dtype=np.int32), np.array([-2], dtype=np.int32), lambda sid: subs16R[sid])
    _, _, tm16R, cl16R = stream_verify_hash_split(spec16R, 4, 16, expect_depth_range=(4, 4))
    sL16 = [1, -1, 1]
    sR16 = [-1, 1, -1]
    sumL16, pi16L, hpi16L = stream_dot_pi_and_clades(spec16, tm16, tm16R, sR16, sL16, cl16R, 4, 16, output_pos_inverse=False)
    sumR16, pi16R, hpi16R = stream_dot_pi_and_clades(spec16R, tm16R, tm16, sL16, sR16, cl16, 4, 16, output_pos_inverse=False)
    sumR16_inv, pos16R, hpi16R_inv = stream_dot_pi_and_clades(
        spec16R, tm16R, tm16, sL16, sR16, cl16, 4, 16, output_pos_inverse=True,
        verify_frontier_shift=(tm16R[1], _compute_ord_top(tm16R, sR16), 2),
    )
    assert sumR16 == sumR16_inv and hpi16R == hpi16R_inv
    assert all(int(pos16R[int(pi16R[i])]) == i for i in range(16))
    assert int(((pos16R >> 2) == _compute_ord_top(tm16R, sR16)[cl16R]).all())
    sumL16_s, pi16L_s, hpi16L_s = stream_dot_pi_and_clades(
        spec16, tm16, None, None, sL16, pos16R, 4, 16, output_pos_inverse=False, posR_rk_shift=2
    )
    assert sumL16_s == sumL16 and hpi16L_s == hpi16L and np.array_equal(pi16L_s, pi16L)
    assert inversions_direct(pi16L.tolist(), pi16R.tolist()) == (120 - sumL16 - sumR16) // 2

    # Verify pure-uint16 batched mergesort _inv_batch_u15 (with duplicates) AND 15-bit radix engine on n = 98,304!
    dup_u15 = rng.integers(0, 6144, size=(4, 1024), dtype=np.uint16)
    assert _inv_batch_u15(dup_u15) == sum(_inv_mergesort_bucket(dup_u15[i].astype(np.int32)) for i in range(4))
    p98 = rng.permutation(98304).astype(np.int32)
    ref98 = _inv_mergesort_bucket(p98.copy())
    b98 = np.empty((3, 32768), dtype=np.uint16)
    bp98 = np.zeros(3, dtype=np.int32)
    sn98 = np.zeros(3, dtype=np.int64)
    ih98 = 0
    for s98 in range(0, 98304, 32768):
        sub98 = p98[s98 : s98 + 32768]
        hi98 = (sub98 >> 15).astype(np.uint16)
        lo98 = (sub98 & 32767).astype(np.uint16)
        h2d98 = hi98.reshape(2, 16384)
        ih98 += _inv_batch_u15(h2d98)
        for ci98 in range(2):
            c98 = np.bincount(h2d98[ci98], minlength=3).astype(np.int64)
            ih98 += int((c98[:-1] * np.cumsum(sn98[::-1])[::-1][1:]).sum())
            sn98 += c98
        ch98 = np.bincount(hi98, minlength=3).astype(np.int32)
        ar98 = np.arange(32768, dtype=np.uint32)
        k98 = (hi98.astype(np.uint32) << np.uint32(19)) | ar98
        k98.sort(kind="quicksort")
        st98 = np.cumsum(ch98, dtype=np.int32) - ch98
        b98.ravel()[((k98 >> np.uint32(19)).astype(np.int32) << 15) + np.repeat(bp98, ch98) + (ar98.view(np.int32) - np.repeat(st98, ch98))] = lo98[k98 & np.uint32(0x7FFFF)]
        bp98 += ch98
    assert inversions_from_buks_u15([b98], ih98) == ref98

    # Also test stream_radix_buks=True + inversions_from_buks on 256-leaf B_8 x B_8 (16x16 grid, 2 subtrees x 128 leaves)!
    b_r, b_l, b_ri = _build_cap_tree(128)
    perm256 = rng.permutation(256).astype(np.int32)

    def _mk_sub256(lvs_arr):
        ll = b_l.copy()
        rr = b_ri.copy()
        ml = ll < 0
        mr = rr < 0
        ll[ml] = -(lvs_arr[-(ll[ml] + 1)] + 1)
        rr[mr] = -(lvs_arr[-(rr[mr] + 1)] + 1)
        return b_r, ll, rr

    lvs256_L = [perm256[0:128], perm256[128:256]]
    lvs256_R = [perm256.reshape(16, 16).T.ravel()[0:128], perm256.reshape(16, 16).T.ravel()[128:256]]
    spec256L = (0, np.array([-1], dtype=np.int32), np.array([-2], dtype=np.int32), lambda sid: _mk_sub256(lvs256_L[sid]))
    spec256R = (0, np.array([-1], dtype=np.int32), np.array([-2], dtype=np.int32), lambda sid: _mk_sub256(lvs256_R[sid]))
    _, _, tm256L, cl256L = stream_verify_hash_split(spec256L, 16, 256, expect_depth_range=(8, 8))
    _, _, tm256R, cl256R = stream_verify_hash_split(spec256R, 16, 256, expect_depth_range=(8, 8))
    sL256 = [1 if int(x) else -1 for x in rng.integers(0, 2, size=15)]
    sR256 = [1 if int(x) else -1 for x in rng.integers(0, 2, size=15)]
    sumR256, pi256R, hpi256R = stream_dot_pi_and_clades(spec256R, tm256R, tm256L, sL256, sR256, cl256L, 16, 256, output_pos_inverse=False)
    sumR256_inv, pos256R, hpi256R_inv = stream_dot_pi_and_clades(
        spec256R, tm256R, tm256L, sL256, sR256, cl256L, 16, 256, output_pos_inverse=True,
        verify_frontier_shift=(tm256R[1], _compute_ord_top(tm256R, sR256), 4),
    )
    assert sumR256 == sumR256_inv and hpi256R == hpi256R_inv
    assert int(((pos256R >> 4) == _compute_ord_top(tm256R, sR256)[cl256R]).all())
    sumL256, pi256L, hpi256L = stream_dot_pi_and_clades(spec256L, tm256L, tm256R, sR256, sL256, cl256R, 16, 256, output_pos_inverse=False)
    sumL256_b, buks256, inv7_256, hpi256L_b = stream_dot_pi_and_clades(
        spec256L, tm256L, None, None, sL256, pos256R, 16, 256, output_pos_inverse=False, posR_rk_shift=4, stream_radix_buks=True
    )
    assert sumL256_b == sumL256 and hpi256L_b == hpi256L
    inv256_b = inversions_from_buks([buks256], inv7_256)
    inv256_d = inversions_direct(pi256L.tolist(), pi256R.tolist())
    assert inv256_b == inv256_d == ((256 * 255) // 2 - sumL256 - sumR256) // 2

    return {
        "dec4_9digit_exact_pass": True,
        "newick_stream_b4_pass": True,
        "euler_rmq_lca_64_pass": True,
        "inversions_128bucket_pass": True,
        "top_split_half_bf_pass": True,
        "hadamard_cauchy_zero_hole_bf_pass": True,
        "kgroup_same_parity_bf_pass": True,
        "stream_dot_pi_posR_frontier_u15_radix_pass": True,
    }


# ==================== MAIN CERTIFICATION PIPELINE ====================
def main():
    st_res = _run_self_tests()

    specL = make_witness_tree_spec(True)
    specR = make_witness_tree_spec(False)

    # Phase 1: Stream 256 subtrees of L -> axioms + exact depths in {27, 28} + Newick SHA-256 + tmL + row_of!
    hL_nwk, nL_bytes, tmL, row_of = stream_verify_hash_split(specL, C_DIM, N_LEAVES, expect_depth_range=(MIN_DEPTH, HEIGHT))
    topL, frL, _, _, tloL, tmidL, thiL, topL_csize = tmL
    kL = len(topL)
    ngL = N_LEAVES - R_DIM
    assert kL == R_DIM - 1 and len(frL) == R_DIM

    # Phase 2 (FUSED!): Stream 192 subtrees of R -> verify + depths in {27, 28} + Newick SHA-256 + col_of + spB/hc_B!
    top_cat_L = [u for u, s in enumerate(topL_csize) if s > (1 << (D_HC_B + 1))]
    csrB = StreamCSRHCBuilder(
        tmL, row_of, 192, top_cat_L, D_HC_B, csr_cap_hint=100700000, row_cap_hint=6300000, hc_arena_words=983040
    )
    hR_nwk, nR_bytes, tmR, col_of = stream_verify_hash_split(
        specR, R_DIM, N_LEAVES, expect_depth_range=(MIN_DEPTH, HEIGHT), fused_csr=csrB
    )
    topR, frR, _, _, tloR, tmidR, thiR, topR_csize = tmR
    kR = len(topR)
    ngR = N_LEAVES - C_DIM
    assert kR == C_DIM - 1 and len(frR) == C_DIM
    spB, top_pat_B, hc_B, nzB, same_col = csrB.finalize(ngR)
    del csrB
    gc.collect()

    # Exact 201,326,592-leaf <-> 16,384 x 12,288 grid bijection proof via 24 MiB packed 1-bit occ_bits (ZERO vacant cells!)
    occ_bits = np.zeros((N_LEAVES + 7) >> 3, dtype=np.uint8)
    for s in range(0, N_LEAVES, 2097152):
        e = min(N_LEAVES, s + 2097152)
        gi = row_of[s:e].astype(np.int32) * C_DIM + col_of[s:e].astype(np.int32)
        gi.sort()
        assert int(gi[0]) >= 0 and int(gi[-1]) < N_LEAVES and int((gi[1:] > gi[:-1]).all())
        rem3 = gi & 7
        for b_i in range(8):
            sb = gi[rem3 == b_i] >> 3
            if len(sb):
                bit_m = np.uint8(1 << b_i)
                assert int((occ_bits[sb] & bit_m).any()) == 0
                occ_bits[sb] |= bit_m
    assert int(_POP8[occ_bits].sum()) == N_LEAVES
    del occ_bits

    # Prove ALL 16,383 x 12,287 = 201,297,921 entries of top-top matrix A == 0 directly from clade sizes!
    na_L = (tmidL - tloL + 1).astype(np.int64)
    nb_L = (thiL - tmidL).astype(np.int64)
    nc_R = (tmidR - tloR + 1).astype(np.int64)
    nd_R = (thiR - tmidR).astype(np.int64)
    a_zeros = 0
    off_pairs = 0
    CH_A = 256
    for s_a in range(0, kL, CH_A):
        e_a = min(kL, s_a + CH_A)
        p1 = (na_L[s_a:e_a, None] * nc_R[None, :]) * (nb_L[s_a:e_a, None] * nd_R[None, :])
        p2 = (na_L[s_a:e_a, None] * nd_R[None, :]) * (nb_L[s_a:e_a, None] * nc_R[None, :])
        assert int(((p1 - p2) == 0).all())
        off_pairs += int((p1 + p2).sum())
        a_zeros += (e_a - s_a) * kR
    assert a_zeros == kL * kR
    del na_L, nb_L, nc_R, nd_R
    gc.collect()

    maxB, cntB, multB, repX, infoB = exact_multilevel_hc_side_zero_hole(spB, top_pat_B, hc_B, topL_csize, D_HC_B)
    del spB, top_pat_B, hc_B
    gc.collect()

    # Phase 3: Stream 256 subtrees of L -> spC/hc_C -> certify exactC!
    top_cat_R = [u for u, s in enumerate(topR_csize) if s > (1 << (D_HC_C + 1))]
    spC, top_pat_C, hc_C, nzC, same_row = stream_build_csr_hc(
        specL, tmL, tmR, col_of, C_DIM, top_cat_R, D_HC_C,
        csr_cap_hint=100700000, row_cap_hint=8400000, expected_ng=ngL, hc_arena_words=917504
    )
    pairs = (N_LEAVES * (N_LEAVES - 1)) // 2
    assert same_row + same_col + off_pairs == pairs

    maxC, cntC, multC, repY, infoC = exact_multilevel_hc_side_zero_hole(spC, top_pat_C, hc_C, topR_csize, D_HC_C)
    del spC, top_pat_C, hc_C
    gc.collect()

    maxG = maxB + maxC
    ties = cntB * cntC
    total_min_sc = _sc_mul(multB, multC)
    assert (pairs - maxG) % 2 == 0
    crt = (pairs - maxG) // 2
    assert maxB == EXPECTED_MAX_B and maxC == EXPECTED_MAX_C and maxG == EXPECTED_MAX_G and crt == EXPECTED_CRT

    # Phase 4 (<= 1,230 MiB Live Peak at 201.33M leaves!):
    #   4a: FREE col_of (-384 MiB!) BEFORE streaming R -> posR (768 MiB), proving ALL 12,288 frontier clades
    #       of R land at [ord_top_R[c] << 14, ((ord_top_R[c]+1) << 14) - 1] (proves posR>>14 == ord_top_R[col_of]!)
    #   4b: FREE row_of (-384 MiB!) -> stream L reading (posR >> 14) directly into 384 MiB pure-uint16 (6144, 32768)
    #       15-bit radix bucket buffer while counting all 13-bit cross-bucket inversions on the fly!
    #   4c: FREE posR (-768 MiB!) -> batched pure-uint16 SIMD mergesort across all 6,144 buckets!
    sx = [(-1 if ((repX >> ui) & 1) else 1) for ui in range(kL)]
    sy = [(-1 if ((repY >> vi) & 1) else 1) for vi in range(kR)]
    ord_top_R = _compute_ord_top(tmR, sy)
    del col_of
    gc.collect()

    tmL_self = (topL,)
    sum_B, posR, h_piR = stream_dot_pi_and_clades(
        specR, tmR, tmL, sx, sy, row_of, R_DIM, N_LEAVES,
        output_pos_inverse=True, verify_frontier_shift=(frR, ord_top_R, 14)
    )
    del ord_top_R, row_of, tmR, tmL, specR, topR, frR, tloR, tmidR, thiR, topR_csize, frL, tloL, tmidL, thiL, topL_csize
    gc.collect()

    sum_C, buks_buf, inv_hi, h_piL = stream_dot_pi_and_clades(
        specL, tmL_self, None, None, sx, posR, C_DIM, N_LEAVES,
        output_pos_inverse=False, posR_rk_shift=14, stream_radix_buks_u15=True
    )
    assert sum_B == maxB and sum_C == maxC and sum_B + sum_C == maxG
    del posR, tmL_self, specL, topL
    buks_box = [buks_buf]
    del buks_buf
    gc.collect()
    inv_crt = inversions_from_buks_u15(buks_box, inv_hi)
    assert inv_crt == crt

    tm_int = _sc_to_int(total_min_sc)
    tm_bits = tm_int.bit_length()
    tm_tz = (tm_int & -tm_int).bit_length() - 1
    tm_odd = tm_int >> tm_tz
    tm_raw = tm_int.to_bytes((tm_bits + 7) >> 3, "big")
    tm_bin_sha = hashlib.sha256(tm_raw).hexdigest()
    del tm_raw
    mod20 = 10 ** 20
    tm_suf20 = f"{((tm_odd % mod20) * pow(2, tm_tz, mod20)) % mod20:020d}"

    record = {
        "n": N_LEAVES,
        "tree_family": "almost_complete_binary_tree_3x2_26",
        "min_leaf_depth": MIN_DEPTH,
        "max_leaf_depth": HEIGHT,
        "grid": "16384x12288",
        "vacant_cells": 0,
        "matching": "identity (0..201326591)",
        "left_newick_bytes": nL_bytes,
        "right_newick_bytes": nR_bytes,
        "left_newick_sha256": hL_nwk,
        "right_newick_sha256": hR_nwk,
        "attaining_pi_L_sha256": h_piL,
        "attaining_pi_R_sha256": h_piR,
        "witness_spec": {
            "hc_type_B": "paley_sylvester_H12_kron_H_1024_sh_d",
            "hc_type_C": "pure_sylvester_H_16384_sh_d",
            "hc_depths_B": D_HC_B,
            "hc_depths_C": D_HC_C,
            "block_split_B": "6_sw_10_nm_x_1024",
            "block_split_C": "5_sw_7_nm_x_1024",
            "kgroup_B_gf2_masks": [KGRP_M1, KGRP_M2, KGRP_M3, KGRP_N1, KGRP_N2, KGRP_N3],
            "kgroup_C": "uniform_7x5_odd_odd_hypercube_16384rows",
            "top_orbit_B": "128_tree_Aut_B4_bitrev",
            "top_orbit_C": "1024_tree_Aut_T12_3333",
            "attaining_top_mask_L_hex": format(repX, "x"),
            "attaining_top_mask_R_hex": format(repY, "x"),
        },
        "pairs": pairs,
        "same_row_pairs": same_row,
        "same_col_pairs": same_col,
        "off_grid_pairs": off_pairs,
        "max_signed_agreement": maxG,
        "exact_crt": crt,
        "graft_zero_entries_proven": ngL * ngR,
        "sparse_nonzeros_B": nzB,
        "sparse_nonzeros_C": nzC,
        "active_top_block_dims": [0, 0],
        "a_zeros_verified": a_zeros,
        "side_9hc_B": infoB,
        "side_9hc_C": infoC,
        "top_sign_pairs_certified": 1 << (kL + kR),
        "minimizing_top_sign_pairs": ties,
        "minimizing_complete_layout_pairs_bits": tm_bits,
        "minimizing_complete_layout_pairs_trailing_zero_bits": tm_tz,
        "minimizing_complete_layout_pairs_odd_part": str(tm_odd),
        "minimizing_complete_layout_pairs_big_endian_sha256": tm_bin_sha,
        "minimizing_complete_layout_pairs_mod_10e20": tm_suf20,
        "u15_6144bucket_recount_crossings": inv_crt,
        "self_tests": st_res,
    }
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps({"interval": [str(crt), str(crt)]}))


if __name__ == "__main__":
    main()

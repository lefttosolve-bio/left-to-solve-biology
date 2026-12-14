#!/usr/bin/env python3
"""Certified lower and upper bounds on the Nussinov random-RNA base-pair constant beta.

Proves 139/400 <= beta <= 4176/10000 (0.3475 <= beta <= 0.4176) in exact
integer / rational arithmetic:
  - Lower bound (139/400): variable-split (6,6)+(7,5)+(8,4) corner Bellman MDP
    with 1-step lookahead and adaptive local Nussinov folding up to K_max = 12.
    After an untrusted float32 warm-start (W=10 -> W=12), the potential tables
    are quantized to int64 at denominator D = 400_000_000 and every Bellman
    inequality across all 50,331,648 states is checked in exact int64 arithmetic
    with conservative floor division (arithmetic right shift >> 2).
  - Upper bound (4176/10000): tilted (t = 9/5) canonical-matching CFG under the
    (min sum j, max sum i) tie-breaker. A candidate supersolution is verified
    entrywise in exact fractions.Fraction arithmetic (M-matrix + Knaster-Tarski
    inequalities + z^4176 * s^10000 >= 1).
"""
from collections import deque
from fractions import Fraction
import json
import sys
import time
import numpy as np

MU_NUM = 139
MU_DEN = 400
UB_NUM = 4176
UB_DEN = 10000

# Base encoding: 0=A, 1=C, 2=G, 3=U. Allowed pairs: AU, UA, CG, GC, GU, UG.
PAIR = np.zeros((4, 4), dtype=np.bool_)
for _a, _b in ((0, 3), (3, 0), (1, 2), (2, 1), (2, 3), (3, 2)):
    PAIR[_a, _b] = True

# Bitmask of compatible bases (for canonical-CFG upper bound):
# A(0)->{U=8}, C(1)->{G=4}, G(2)->{C=2,U=8}=10, U(3)->{A=1,G=4}=5.
COMPAT = (8, 4, 10, 5)
ARCS = ((0, 3), (3, 0), (1, 2), (2, 1), (2, 3), (3, 2))
PAIR_LIST = [[bool(COMPAT[a] & (1 << b)) for b in range(4)] for a in range(4)]


def compute_nussinov_tables(max_k):
    """Return exact Nussinov maximum pair counts nuss[k][code] for k = 0..max_k."""
    nuss = {k: np.zeros(4**k, dtype=np.int8) for k in range(5)}
    for k in range(5, max_k + 1):
        codes = np.arange(4**k, dtype=np.int32)
        b0 = codes & 3
        bk = (codes >> (2 * (k - 1))) & 3
        best = nuss[k - 1][codes >> 2].copy()
        mask_last = (1 << (2 * (k - 1))) - 1
        best = np.maximum(best, nuss[k - 1][codes & mask_last])
        mask_in = (1 << (2 * (k - 2))) - 1
        inner = (codes >> 2) & mask_in
        p = np.where(PAIR[b0, bk], 1 + nuss[k - 2][inner], 0).astype(np.int8)
        best = np.maximum(best, p)
        for m in range(5, k - 4):
            left = codes & ((1 << (2 * m)) - 1)
            right = codes >> (2 * m)
            best = np.maximum(best, nuss[m][left] + nuss[k - m][right])
        nuss[k] = best
    return nuss


def compute_J_float(nuss, h_min, h_max_keep, mu, K_max):
    J = {}
    V = nuss[K_max].astype(np.float32) - np.float32(mu * K_max)
    if K_max <= h_max_keep:
        J[K_max] = V
    for k in range(K_max - 1, h_min - 1, -1):
        cont = V.reshape(4, 4**k).mean(axis=0)
        stop = nuss[k].astype(np.float32) - np.float32(mu * k)
        V = np.maximum(stop, cont)
        if k <= h_max_keep:
            J[k] = V
    return J


def compute_J_int(nuss, h_min, h_max_keep, mu_int, D, K_max):
    """Exact int64 adaptive local-folding table using floor(sum / 4) = sum >> 2."""
    J = {}
    V = nuss[K_max].astype(np.int64) * D - np.int64(K_max) * mu_int
    if K_max <= h_max_keep:
        J[K_max] = V
    for k in range(K_max - 1, h_min - 1, -1):
        cont = V.reshape(4, 4**k).sum(axis=0, dtype=np.int64) >> 2
        stop = nuss[k].astype(np.int64) * D - np.int64(k) * mu_int
        V = np.maximum(stop, cont)
        if k <= h_max_keep:
            J[k] = V
    return J


def flip_mask(k):
    return (4**k - 1) // 3


def expand_half(H_half, a, b):
    Sa, Sb = 4**a, 4**b
    full = np.empty((Sa, Sb), dtype=H_half.dtype)
    full[0::2, :] = H_half
    odd_L = np.arange(1, Sa, 2, dtype=np.int32)
    src_row = (odd_L ^ flip_mask(a)) >> 1
    src_col = np.arange(Sb, dtype=np.int32) ^ flip_mask(b)
    full[1::2, :] = H_half[src_row][:, src_col]
    return full


def warm_start_w10(nuss, mu, n_iter=25):
    fmu = np.float32(mu)
    S3, S4, S5, S6, S7 = 4**3, 4**4, 4**5, 4**6, 4**7
    J = compute_J_float(nuss, 4, 8, mu, 12)
    J4_3 = J[4].reshape(4, S3).T
    J5_4 = J[5].reshape(4, S4).T
    J6_5 = J[6].reshape(4, S5).T
    J7_6 = J[7].reshape(4, S6).T
    J8_7 = J[8].reshape(4, S7).T

    c3, b0_3, sh1_3 = np.arange(S3), np.arange(S3) & 3, np.arange(S3) >> 2
    c4, b0_4, sh1_4 = np.arange(S4), np.arange(S4) & 3, np.arange(S4) >> 2
    c5, b0_5, sh1_5 = np.arange(S5), np.arange(S5) & 3, np.arange(S5) >> 2
    c6, b0_6, sh1_6 = np.arange(S6), np.arange(S6) & 3, np.arange(S6) >> 2
    b5_6, hp5_6 = (c6 >> 10) & 3, PAIR[b0_6, (c6 >> 8) & 3]
    c7, b0_7, sh1_7 = np.arange(S7), np.arange(S7) & 3, np.arange(S7) >> 2
    b56_7, b6_7, hp5_7 = (c7 >> 10) & 15, (c7 >> 12) & 3, PAIR[b0_7, (c7 >> 8) & 3]

    cp55 = PAIR[b0_5[:, None], b0_5[None, :]]
    cp64 = PAIR[b0_6[:, None], b0_4[None, :]]
    cp73 = PAIR[b0_7[:, None], b0_3[None, :]]
    n5_5 = nuss[5][c5].astype(np.float32)
    n6_6 = nuss[6][c6].astype(np.float32)
    n6_7 = nuss[6][c7 & (S6 - 1)].astype(np.float32)
    n7_7 = nuss[7][c7].astype(np.float32)

    H55 = np.zeros((S5, S5), dtype=np.float32)
    H64 = np.zeros((S6, S4), dtype=np.float32)
    H73 = np.zeros((S7, S3), dtype=np.float32)
    for _ in range(n_iter):
        U = {(5, 5): H55, (6, 4): H64, (4, 6): H64.T, (7, 3): H73, (3, 7): H73.T}
        for m in range(9, -1, -1):
            a_lo, a_hi = max(0, m - 7), min(m, 7)
            for a in range(max(a_lo, (m + 1) // 2), a_hi + 1):
                b = m - a
                best = None
                if (a + 1, b) in U:
                    best = U[(a + 1, b)].reshape(4, 4**a, 4**b).mean(axis=0)
                if (a, b + 1) in U:
                    cand = U[(a, b + 1)].reshape(4**a, 4, 4**b).mean(axis=1)
                    best = cand if best is None else np.maximum(best, cand)
                if best is not None:
                    U[(a, b)] = best
                    if a != b:
                        U[(b, a)] = best.T

        T55_L = U[(4, 5)][sh1_5, :] - fmu
        T55_L = np.where(cp55, np.maximum(T55_L, np.float32(1 - 2 * mu) + U[(4, 4)][sh1_5][:, sh1_5]), T55_L)
        acc = np.zeros((S5, S5), dtype=np.float32)
        U54_shR = U[(5, 4)][:, sh1_5]
        for x in range(4):
            nx = sh1_5 + x * S4
            bx = H55[nx, :] - fmu
            bx = np.where(cp55, np.maximum(bx, np.float32(1 - 2 * mu) + U54_shR[nx, :]), bx)
            c5 = (n5_5 - np.float32(5 * mu))[:, None] + U[(1, 5)][x, :][None, :]
            bx = np.maximum(bx, np.maximum(c5, J6_5[:, x][:, None] + U[(0, 5)][0][None, :]))
            acc += bx
        T55_L = np.maximum(T55_L, acc * np.float32(0.25))
        T55 = np.maximum(T55_L, T55_L.T)

        T64 = np.maximum(U[(5, 4)][sh1_6, :] - fmu, U[(6, 3)][:, sh1_4] - fmu)
        T64 = np.where(cp64, np.maximum(T64, np.float32(1 - 2 * mu) + U[(5, 3)][sh1_6][:, sh1_4]), T64)
        accL = np.zeros((S6, S4), dtype=np.float32)
        U63_shR = U[(6, 3)][:, sh1_4]
        for x in range(4):
            nx = sh1_6 + x * S5
            bx = H64[nx, :] - fmu
            bx = np.where(cp64, np.maximum(bx, np.float32(1 - 2 * mu) + U63_shR[nx, :]), bx)
            c5 = np.float32(1 - 5 * mu) + U[(2, 4)][b5_6 + 4 * x, :]
            bx[hp5_6] = np.maximum(bx[hp5_6], c5[hp5_6])
            bx = np.maximum(bx, (n6_6 - np.float32(6 * mu))[:, None] + U[(1, 4)][x, :][None, :])
            bx = np.maximum(bx, J7_6[:, x][:, None] + U[(0, 4)][0][None, :])
            accL += bx
        T64 = np.maximum(T64, accL * np.float32(0.25))
        accR = np.zeros((S6, S4), dtype=np.float32)
        U54_shL = U[(5, 4)][sh1_6, :]
        for y in range(4):
            ny = sh1_4 + y * S3
            by = H64[:, ny] - fmu
            by = np.where(cp64, np.maximum(by, np.float32(1 - 2 * mu) + U54_shL[:, ny]), by)
            by = np.maximum(by, J5_4[:, y][None, :] + U[(6, 0)][:, 0][:, None])
            accR += by
        T64 = np.maximum(T64, accR * np.float32(0.25))

        T73 = np.maximum(U[(6, 3)][sh1_7, :] - fmu, U[(7, 2)][:, sh1_3] - fmu)
        T73 = np.where(cp73, np.maximum(T73, np.float32(1 - 2 * mu) + U[(6, 2)][sh1_7][:, sh1_3]), T73)
        accL = np.zeros((S7, S3), dtype=np.float32)
        U72_shR = U[(7, 2)][:, sh1_3]
        for x in range(4):
            nx = sh1_7 + x * S6
            bx = H73[nx, :] - fmu
            bx = np.where(cp73, np.maximum(bx, np.float32(1 - 2 * mu) + U72_shR[nx, :]), bx)
            c5 = np.float32(1 - 5 * mu) + U[(3, 3)][b56_7 + 16 * x, :]
            bx[hp5_7] = np.maximum(bx[hp5_7], c5[hp5_7])
            bx = np.maximum(bx, (n6_7 - np.float32(6 * mu))[:, None] + U[(2, 3)][b6_7 + 4 * x, :])
            bx = np.maximum(bx, (n7_7 - np.float32(7 * mu))[:, None] + U[(1, 3)][x, :][None, :])
            bx = np.maximum(bx, J8_7[:, x][:, None] + U[(0, 3)][0][None, :])
            accL += bx
        T73 = np.maximum(T73, accL * np.float32(0.25))
        accR = np.zeros((S7, S3), dtype=np.float32)
        U63_shL = U[(6, 3)][sh1_7, :]
        for y in range(4):
            ny = sh1_3 + y * 16
            by = H73[:, ny] - fmu
            by = np.where(cp73, np.maximum(by, np.float32(1 - 2 * mu) + U63_shL[:, ny]), by)
            by = np.maximum(by, J4_3[:, y][None, :] + U[(7, 0)][:, 0][:, None])
            accR += by
        T73 = np.maximum(T73, accR * np.float32(0.25))

        ref = T55[0, 0]
        H55, H64, H73 = T55 - ref, T64 - ref, T73 - ref
    return H55, H64, H73


def solve_w12_float(nuss, mu):
    """Untrusted float32 solver returning candidate potentials (H66, H75, H84)."""
    S3, S4, S5, S6, S7, S8 = 4**3, 4**4, 4**5, 4**6, 4**7, 4**8
    H55, H64, H73 = warm_start_w10(nuss, mu, n_iter=25)
    H66 = H55[np.arange(S6) & (S5 - 1)][:, np.arange(S6) & (S5 - 1)].copy()
    H75 = H64[np.arange(S7) & (S6 - 1)][:, np.arange(S5) & (S4 - 1)].copy()
    H84 = H73[np.arange(S8) & (S7 - 1)][:, np.arange(S4) & (S3 - 1)].copy()
    del H55, H64, H73

    def prep_even(a):
        c = np.arange(0, 4**a, 2, dtype=np.int32)
        return c, c & 3, c >> 2

    def prep_all(b):
        c = np.arange(4**b, dtype=np.int32)
        return c, c & 3, c >> 2

    c6e, b0_6e, sh1_6e = prep_even(6); b5_6e = (c6e >> 10) & 3; hp5_6e = PAIR[b0_6e, (c6e >> 8) & 3]
    c7e, b0_7e, sh1_7e = prep_even(7); b56_7e = (c7e >> 10) & 15; b6_7e = (c7e >> 12) & 3; hp5_7e = PAIR[b0_7e, (c7e >> 8) & 3]
    c8e, b0_8e, sh1_8e = prep_even(8); b567_8e = (c8e >> 10) & 63; b67_8e = (c8e >> 12) & 15; b7_8e = (c8e >> 14) & 3; hp5_8e = PAIR[b0_8e, (c8e >> 8) & 3]
    c4a, b0_4a, sh1_4a = prep_all(4)
    c5a, b0_5a, sh1_5a = prep_all(5)
    c6a, b0_6a, sh1_6a = prep_all(6)

    cp66e = PAIR[b0_6e[:, None], b0_6a[None, :]]
    cp75e = PAIR[b0_7e[:, None], b0_5a[None, :]]
    cp84e = PAIR[b0_8e[:, None], b0_4a[None, :]]
    n5_5a = nuss[5][c5a].astype(np.float32)
    n6_6e = nuss[6][c6e].astype(np.float32)
    n6_7e = nuss[6][c7e & (S6 - 1)].astype(np.float32)
    n7_7e = nuss[7][c7e].astype(np.float32)
    n6_8e = nuss[6][c8e & (S6 - 1)].astype(np.float32)
    n7_8e = nuss[7][c8e & (S7 - 1)].astype(np.float32)
    n8_8e = nuss[8][c8e].astype(np.float32)

    J = compute_J_float(nuss, 5, 9, mu, 12)
    J5_4 = J[5].reshape(4, S4).T
    J6_5 = J[6].reshape(4, S5).T
    J7_6e = J[7].reshape(4, S6).T[0::2]
    J8_7e = J[8].reshape(4, S7).T[0::2]
    J9_8e = J[9].reshape(4, S8).T[0::2]
    fmu = np.float32(mu)

    for it in range(40):
        U = {(6, 6): H66, (7, 5): H75, (5, 7): H75.T, (8, 4): H84, (4, 8): H84.T}
        for m in range(11, -1, -1):
            a_lo, a_hi = max(0, m - 8), min(m, 8)
            for a in range(max(a_lo, (m + 1) // 2), a_hi + 1):
                b = m - a
                best = None
                if (a + 1, b) in U:
                    best = U[(a + 1, b)].reshape(4, 4**a, 4**b).mean(axis=0)
                if (a, b + 1) in U:
                    cand = U[(a, b + 1)].reshape(4**a, 4, 4**b).mean(axis=1)
                    best = cand if best is None else np.maximum(best, cand)
                if best is not None:
                    U[(a, b)] = best
                    if a != b:
                        U[(b, a)] = best.T

        T66_Le = U[(5, 6)][sh1_6e, :] - fmu
        T66_Le = np.where(cp66e, np.maximum(T66_Le, np.float32(1 - 2 * mu) + U[(5, 5)][sh1_6e][:, sh1_6a]), T66_Le)
        acc = np.zeros((S6 // 2, S6), dtype=np.float32)
        U65_shR = U[(6, 5)][:, sh1_6a]
        U26, U16, U06 = U[(2, 6)], U[(1, 6)], U[(0, 6)][0]
        for x in range(4):
            nx = sh1_6e + x * S5
            bx = H66[nx, :] - fmu
            bx = np.where(cp66e, np.maximum(bx, np.float32(1 - 2 * mu) + U65_shR[nx, :]), bx)
            c5 = np.float32(1 - 5 * mu) + U26[b5_6e + 4 * x, :]
            bx[hp5_6e] = np.maximum(bx[hp5_6e], c5[hp5_6e])
            bx = np.maximum(bx, (n6_6e - np.float32(6 * mu))[:, None] + U16[x, :][None, :])
            bx = np.maximum(bx, J7_6e[:, x][:, None] + U06[None, :])
            acc += bx
        T66_Le = np.maximum(T66_Le, acc * np.float32(0.25))
        T66_L = expand_half(T66_Le, 6, 6)
        T66 = np.maximum(T66_L, T66_L.T)

        T75e = np.maximum(U[(6, 5)][sh1_7e, :] - fmu, U[(7, 4)][0::2][:, sh1_5a] - fmu)
        T75e = np.where(cp75e, np.maximum(T75e, np.float32(1 - 2 * mu) + U[(6, 4)][sh1_7e][:, sh1_5a]), T75e)
        accL = np.zeros((S7 // 2, S5), dtype=np.float32)
        U74_shR = U[(7, 4)][:, sh1_5a]
        U35, U25, U15, U05 = U[(3, 5)], U[(2, 5)], U[(1, 5)], U[(0, 5)][0]
        for x in range(4):
            nx = sh1_7e + x * S6
            bx = H75[nx, :] - fmu
            bx = np.where(cp75e, np.maximum(bx, np.float32(1 - 2 * mu) + U74_shR[nx, :]), bx)
            c5 = np.float32(1 - 5 * mu) + U35[b56_7e + 16 * x, :]
            bx[hp5_7e] = np.maximum(bx[hp5_7e], c5[hp5_7e])
            bx = np.maximum(bx, (n6_7e - np.float32(6 * mu))[:, None] + U25[b6_7e + 4 * x, :])
            bx = np.maximum(bx, (n7_7e - np.float32(7 * mu))[:, None] + U15[x, :][None, :])
            bx = np.maximum(bx, J8_7e[:, x][:, None] + U05[None, :])
            accL += bx
        T75e = np.maximum(T75e, accL * np.float32(0.25))
        accR = np.zeros((S7 // 2, S5), dtype=np.float32)
        U65_shL = U[(6, 5)][sh1_7e, :]
        U71e, U70e = U[(7, 1)][0::2], U[(7, 0)][0::2, 0]
        for y in range(4):
            ny = sh1_5a + y * S4
            by = H75[0::2][:, ny] - fmu
            by = np.where(cp75e, np.maximum(by, np.float32(1 - 2 * mu) + U65_shL[:, ny]), by)
            by = np.maximum(by, (n5_5a - np.float32(5 * mu))[None, :] + U71e[:, y][:, None])
            by = np.maximum(by, J6_5[:, y][None, :] + U70e[:, None])
            accR += by
        T75e = np.maximum(T75e, accR * np.float32(0.25))
        T75 = expand_half(T75e, 7, 5)

        T84e = np.maximum(U[(7, 4)][sh1_8e, :] - fmu, U[(8, 3)][0::2][:, sh1_4a] - fmu)
        T84e = np.where(cp84e, np.maximum(T84e, np.float32(1 - 2 * mu) + U[(7, 3)][sh1_8e][:, sh1_4a]), T84e)
        accL = np.zeros((S8 // 2, S4), dtype=np.float32)
        U83_shR = U[(8, 3)][:, sh1_4a]
        U44, U34, U24, U14, U04 = U[(4, 4)], U[(3, 4)], U[(2, 4)], U[(1, 4)], U[(0, 4)][0]
        for x in range(4):
            nx = sh1_8e + x * S7
            bx = H84[nx, :] - fmu
            bx = np.where(cp84e, np.maximum(bx, np.float32(1 - 2 * mu) + U83_shR[nx, :]), bx)
            c5 = np.float32(1 - 5 * mu) + U44[b567_8e + 64 * x, :]
            bx[hp5_8e] = np.maximum(bx[hp5_8e], c5[hp5_8e])
            bx = np.maximum(bx, (n6_8e - np.float32(6 * mu))[:, None] + U34[b67_8e + 16 * x, :])
            bx = np.maximum(bx, (n7_8e - np.float32(7 * mu))[:, None] + U24[b7_8e + 4 * x, :])
            bx = np.maximum(bx, (n8_8e - np.float32(8 * mu))[:, None] + U14[x, :][None, :])
            bx = np.maximum(bx, J9_8e[:, x][:, None] + U04[None, :])
            accL += bx
        T84e = np.maximum(T84e, accL * np.float32(0.25))
        accR = np.zeros((S8 // 2, S4), dtype=np.float32)
        U74_shL = U[(7, 4)][sh1_8e, :]
        U80e = U[(8, 0)][0::2, 0]
        for y in range(4):
            ny = sh1_4a + y * S3
            by = H84[0::2][:, ny] - fmu
            by = np.where(cp84e, np.maximum(by, np.float32(1 - 2 * mu) + U74_shL[:, ny]), by)
            by = np.maximum(by, J5_4[:, y][None, :] + U80e[:, None])
            accR += by
        T84e = np.maximum(T84e, accR * np.float32(0.25))
        T84 = expand_half(T84e, 8, 4)

        lo = min(float((T66 - H66).min()), float((T75 - H75).min()), float((T84 - H84).min()))
        ref = T66[0, 0]
        H66, H75, H84 = T66 - ref, T75 - ref, T84 - ref
        if lo > 5e-5:
            print(f"[LB solver] W=12 converged at sweep {it+1}, min_slack={lo:+.6f}", file=sys.stderr, flush=True)
            return H66, H75, H84
    raise RuntimeError(f"Float solver did not reach positive slack (last dlo={lo})")


def verify_lower_bound_exact_int64():
    t0 = time.time()
    # Explicit sanity check of arithmetic right shift as floor division for negative int64
    assert int(np.int64(-1) >> 2) == -1 and int(np.int64(-5) >> 2) == -2

    nuss = compute_nussinov_tables(12)
    mu = MU_NUM / MU_DEN
    H66_f, H75_f, H84_f = solve_w12_float(nuss, mu)

    D = 400_000_000  # Exact multiple of MU_DEN=400
    assert D % MU_DEN == 0
    MU_INT = (D // MU_DEN) * MU_NUM  # 139_000_000

    # Quantize to int64 and free float32 arrays to keep RSS low
    H66 = np.rint(H66_f.astype(np.float64) * D).astype(np.int64); del H66_f
    H66 = (H66 + H66.T) >> 1
    H75 = np.rint(H75_f.astype(np.float64) * D).astype(np.int64); del H75_f
    H84 = np.rint(H84_f.astype(np.float64) * D).astype(np.int64); del H84_f

    max_abs = max(int(np.max(np.abs(H66))), int(np.max(np.abs(H75))), int(np.max(np.abs(H84))))
    assert max_abs < 20 * D, f"Unexpected potential magnitude {max_abs}"

    S3, S4, S5, S6, S7, S8 = 4**3, 4**4, 4**5, 4**6, 4**7, 4**8
    J = compute_J_int(nuss, 5, 9, MU_INT, D, 12)
    J5_4 = J[5].reshape(4, S4).T
    J6_5 = J[6].reshape(4, S5).T
    J7_6 = J[7].reshape(4, S6).T
    J8_7 = J[8].reshape(4, S7).T
    J9_8 = J[9].reshape(4, S8).T

    # Build exact int64 refill tables U[(a, b)] using floor division (sum >> 2)
    U = {(6, 6): H66, (7, 5): H75, (5, 7): H75.T, (8, 4): H84, (4, 8): H84.T}
    for m in range(11, -1, -1):
        a_lo, a_hi = max(0, m - 8), min(m, 8)
        for a in range(max(a_lo, (m + 1) // 2), a_hi + 1):
            b = m - a
            best = None
            if (a + 1, b) in U:
                best = U[(a + 1, b)].reshape(4, 4**a, 4**b).sum(axis=0, dtype=np.int64) >> 2
            if (a, b + 1) in U:
                cand = U[(a, b + 1)].reshape(4**a, 4, 4**b).sum(axis=1, dtype=np.int64) >> 2
                best = cand if best is None else np.maximum(best, cand)
            if best is not None:
                U[(a, b)] = best
                if a != b:
                    U[(b, a)] = best.T

    def verify_pair_table(a, H_ab, J_next_L, J_next_R, chunk_rows):
        b = 12 - a
        Sa, Sb = 4**a, 4**b
        S_am1, S_bm1 = 4**(a - 1), 4**(b - 1)
        ca = np.arange(Sa, dtype=np.int32)
        cb = np.arange(Sb, dtype=np.int32)
        b0a, sh1a = ca & 3, ca >> 2
        b0b, sh1b = cb & 3, cb >> 2
        n_dict = {k: nuss[k][ca & (4**k - 1)].astype(np.int64) * D - np.int64(k) * MU_INT for k in range(5, a + 1)}
        if b >= 5:
            n_b = nuss[b][cb].astype(np.int64) * D - np.int64(b) * MU_INT

        # Precompute right-shifted lookups over all columns (small since b <= 6 -> Sb <= 4096)
        H_prev_a = U[(a - 1, b)]
        H_prev_b = U[(a, b - 1)]
        H_prev_ab = U[(a - 1, b - 1)]

        min_diff = 10**18
        for start in range(0, Sa, chunk_rows):
            end = min(Sa, start + chunk_rows)
            sl = slice(start, end)
            c_sl = ca[sl]
            b0a_s = b0a[sl]
            sh1a_s = sh1a[sl]
            cp = PAIR[b0a_s[:, None], b0b[None, :]]

            # Direct actions (drop L[0], drop R[0], pair L[0]-R[0])
            best = H_prev_a[sh1a_s, :] - MU_INT
            best = np.maximum(best, H_prev_b[sl][:, sh1b] - MU_INT)
            cand_p = (D - 2 * MU_INT) + H_prev_ab[sh1a_s][:, sh1b]
            best[cp] = np.maximum(best[cp], cand_p[cp])

            # Commit-L0 lookahead (reveal x in 0..3 at L[a])
            accL = np.zeros((end - start, Sb), dtype=np.int64)
            H_ab1_shR = H_prev_b[sl][:, sh1b]  # wait: inside x loop, row is nx = sh1a_s + x*S_am1!
            for x in range(4):
                nx = sh1a_s + x * S_am1
                bx = H_ab[nx, :] - MU_INT
                cand_px = (D - 2 * MU_INT) + H_prev_b[nx][:, sh1b]
                bx[cp] = np.maximum(bx[cp], cand_px[cp])
                # Hairpins of length k = 5..a on L + x
                hp5_mask = PAIR[b0a_s, (c_sl >> 8) & 3]
                tail5 = (c_sl >> 10) + (x << (2 * (a - 5)))
                c5 = (D - 5 * MU_INT) + U[(a - 4, b)][tail5, :]
                bx[hp5_mask] = np.maximum(bx[hp5_mask], c5[hp5_mask])
                for k in range(6, a + 1):
                    tail_k = (c_sl >> (2 * k)) + (x << (2 * (a - k)))
                    ck = n_dict[k][sl][:, None] + U[(a + 1 - k, b)][tail_k, :]
                    bx = np.maximum(bx, ck)
                # Adaptive fold up to K_max=12
                ck_ad = J_next_L[sl, x][:, None] + U[(0, b)][0][None, :]
                bx = np.maximum(bx, ck_ad)
                accL += bx
            best = np.maximum(best, accL >> 2)

            # Commit-R0 lookahead (reveal y in 0..3 at R[b])
            accR = np.zeros((end - start, Sb), dtype=np.int64)
            H_am1_shL = H_prev_a[sh1a_s, :]
            for y in range(4):
                ny = sh1b + y * S_bm1
                by = H_ab[sl][:, ny] - MU_INT
                cand_py = (D - 2 * MU_INT) + H_am1_shL[:, ny]
                by[cp] = np.maximum(by[cp], cand_py[cp])
                if b >= 5:
                    if b == 5:
                        c5r = n_b[None, :] + U[(a, 1)][sl, y][:, None]
                        by = np.maximum(by, c5r)
                    elif b == 6:
                        hp5r = PAIR[b0b, (cb >> 8) & 3]
                        tail5r = (cb >> 10) + (y << 2)
                        c5r = (D - 5 * MU_INT) + U[(a, 2)][sl][:, tail5r]
                        by[:, hp5r] = np.maximum(by[:, hp5r], c5r[:, hp5r])
                        c6r = n_b[None, :] + U[(a, 1)][sl, y][:, None]
                        by = np.maximum(by, c6r)
                by = np.maximum(by, J_next_R[:, y][None, :] + U[(a, 0)][sl, 0][:, None])
                accR += by
            best = np.maximum(best, accR >> 2)

            diff_min = int((best - H_ab[sl]).min())
            if diff_min < min_diff:
                min_diff = diff_min
        return min_diff

    m66 = verify_pair_table(6, H66, J7_6, J7_6, 1024)
    m75 = verify_pair_table(7, H75, J8_7, J6_5, 2048)
    m84 = verify_pair_table(8, H84, J9_8, J5_4, 8192)
    print(
        f"[LB EXACT PASS] min_diff(66)={m66}, min_diff(75)={m75}, min_diff(84)={m84} "
        f"(all >= 0 at D={D}, {time.time()-t0:.1f}s)",
        file=sys.stderr,
        flush=True,
    )
    assert m66 >= 0 and m75 >= 0 and m84 >= 0
    return Fraction(MU_NUM, MU_DEN)


def verify_upper_bound_exact_rational():
    t0 = time.time()
    t_frac = Fraction(9, 5)
    z_frac = Fraction(80, 1)
    s_frac = Fraction(160437, 1_000_000)

    # 1. Exact rational check of exponential inequality z^UB_NUM * s^UB_DEN >= 1
    assert (z_frac ** UB_NUM) * (s_frac ** UB_DEN) >= 1

    # 2. Build the 9-mask loop DFA under the (min sum j, max sum i) canonical rules
    MASKS = sorted({0, 8, 4, 12, 10, 5, 14, 13, 15})
    M_IDX = {m: i for i, m in enumerate(MASKS)}
    NM = len(MASKS)
    FORB_R4 = [[PAIR_LIST[a][c] and PAIR_LIST[d][b] for (c, d) in ARCS] for (a, b) in ARCS]

    states, idx = [], {}
    for F in MASKS:
        st = (F, 0, 0, 0)
        idx[st] = len(states)
        states.append(st)
    q = deque(states)
    trans = []
    while q:
        st = q.popleft()
        src = idx[st]
        F, m1, m2, m3 = st
        for c in range(4):
            if not (F & (1 << c)):
                nst = (F | m3, COMPAT[c], m1, m2)
                if nst not in idx:
                    idx[nst] = len(states)
                    states.append(nst)
                    q.append(nst)
                trans.append((src, c, idx[nst]))

    NS = len(states)
    order = sorted(range(NS), key=lambda i: (bin(states[i][0]).count("1"), states[i][0], states[i]))
    inv_order = [0] * NS
    for ni, oi in enumerate(order):
        inv_order[oi] = ni
    states = [states[i] for i in order]
    ST_IDX = {st: i for i, st in enumerate(states)}
    trans = [(inv_order[s], c, inv_order[d]) for (s, c, d) in trans]

    blocks, cur_F, start = [], None, 0
    for i, st in enumerate(states):
        if st[0] != cur_F:
            if cur_F is not None:
                blocks.append((cur_F, start, i))
            cur_F = st[0]
            start = i
    blocks.append((cur_F, start, NS))

    START_IDX = np.array([ST_IDX[(F, 0, 0, 0)] for F in MASKS], dtype=np.int32)
    TRANS_BY_C = [[] for _ in range(4)]
    for s_i, c, d_i in trans:
        TRANS_BY_C[c].append((s_i, d_i))
    TRANS_SRC = [np.array([x[0] for x in TRANS_BY_C[c]], dtype=np.int32) for c in range(4)]
    TRANS_DST = [np.array([x[1] for x in TRANS_BY_C[c]], dtype=np.int32) for c in range(4)]

    E_ARC = [np.zeros((NS, NM), dtype=np.float64) for _ in range(6)]
    for i, (F, m1, m2, m3) in enumerate(states):
        mi = M_IDX[F | m1 | m2 | m3]
        for k, (c, d) in enumerate(ARCS):
            if not (F & (1 << c)):
                E_ARC[k][i, mi] = 1.0

    ones = np.ones(NS)
    st0 = ST_IDX[(0, 0, 0, 0)]
    RHS_all = np.hstack(E_ARC + [ones[:, None]])

    # 3. Untrusted floating-point candidate generation
    t_f, z_f, s_f = float(t_frac), float(z_frac), float(s_frac)
    w_f = [t_f / 4, t_f / 4, 1 / (4 * t_f), 1 / (4 * t_f)]

    def make_Tf(fp):
        T = np.zeros((NS, NS))
        for c in range(4):
            if not (fp & (1 << c)):
                T[TRANS_SRC[c], TRANS_DST[c]] += w_f[c] * s_f
        return T

    def solve_I_minus_Tf(T, RHS):
        X = np.zeros_like(RHS)
        for _, sb, eb in reversed(blocks):
            rhs_blk = RHS[sb:eb].copy()
            if eb < NS:
                rhs_blk += T[sb:eb, eb:] @ X[eb:]
            X[sb:eb] = np.linalg.solve(np.eye(eb - sb) - T[sb:eb, sb:eb], rhs_blk)
        return X

    T_f_cache = {0: make_Tf(0)}
    def get_Tf(fp):
        if fp not in T_f_cache:
            T_f_cache[fp] = make_Tf(fp)
        return T_f_cache[fp]

    X0_f = solve_I_minus_Tf(T_f_cache[0], RHS_all)
    Xab_f_list = []
    H_pure_f = np.zeros(6)
    P_short_f, P_long_f, M_mat_f = [[] for _ in range(6)], [[] for _ in range(6)], [[] for _ in range(6)]
    Q_short_f, Q_long_f = [], []
    pw_f = [z_f * w_f[a] * w_f[b] * s_f * s_f for a, b in ARCS]

    T0_f = T_f_cache[0]
    for k, (a, b) in enumerate(ARCS):
        Ta, Tb, Tab = get_Tf(COMPAT[a]), get_Tf(COMPAT[b]), get_Tf(COMPAT[a] | COMPAT[b])
        v_a3 = Ta @ (Ta @ (Ta @ ones))
        Xab = solve_I_minus_Tf(Tab, np.hstack(E_ARC + [v_a3[:, None], ones[:, None]]))
        Xab_f_list.append(Xab)
        v_long = Xab[:, 6 * NM]
        H_pure_f[k] = (
            (T0_f @ (T0_f @ (T0_f @ ones)))[st0]
            + (Tb @ (T0_f @ (T0_f @ (Ta @ ones))))[st0]
            + (Tb @ (Tb @ (T0_f @ (Ta @ (Ta @ ones)))))[st0]
            + (Tb @ (Tb @ (Tb @ v_long)))[st0]
        )
        Q_short_f.append((ones + Ta @ ones + Ta @ (Ta @ ones))[START_IDX])
        Q_long_f.append(v_long[START_IDX])
        Tb2, Tb3 = Tb @ Tb, Tb @ Tb @ Tb
        for c in range(6):
            Xc = Xab[:, c * NM:(c + 1) * NM]
            P_short_f[k].append((E_ARC[c] + Tb @ E_ARC[c] + Tb2 @ E_ARC[c])[st0, :])
            P_long_f[k].append((Tb3 @ Xc)[st0, :])
            M_mat_f[k].append(Xc[START_IDX, :])

    A_f = np.zeros(6)
    for _ in range(120):
        A_new = np.zeros(6)
        for k in range(6):
            M_mid = sum(A_f[c] * M_mat_f[k][c] for c in range(6) if not FORB_R4[k][c])
            M_all = sum(A_f[c] * M_mat_f[k][c] for c in range(6))
            p_sh_all = sum(A_f[c] * P_short_f[k][c] for c in range(6))
            p_lg_all = sum(A_f[c] * P_long_f[k][c] for c in range(6))
            p_lg_r4 = sum(A_f[c] * P_long_f[k][c] for c in range(6) if not FORB_R4[k][c])
            one_c = float(p_sh_all @ (Q_short_f[k] + Q_long_f[k]) + p_lg_all @ Q_short_f[k] + p_lg_r4 @ Q_long_f[k])
            ge2 = float((p_sh_all + p_lg_r4) @ np.linalg.solve(np.eye(NM) - M_mid, M_all @ Q_short_f[k] + M_mid @ Q_long_f[k]))
            A_new[k] = pw_f[k] * (H_pure_f[k] + one_c + ge2)
        if np.max(np.abs(A_new - A_f)) < 1e-14:
            A_f = A_new
            break
        A_f = A_new

    # 4. Exact rational verification (zero floating-point trust!)
    Q_S = 10**11
    EPS = 1e-7

    def to_rat_up(val):
        if val <= 0.0:
            return Fraction(0)
        return Fraction(int(np.ceil(val * Q_S)), Q_S)

    w_rat = [t_frac / 4, t_frac / 4, 1 / (4 * t_frac), 1 / (4 * t_frac)]
    ws_rat = [wc * s_frac for wc in w_rat]
    pair_w_rat = [z_frac * w_rat[a] * w_rat[b] * s_frac * s_frac for a, b in ARCS]
    A_rat = [Fraction(int(np.ceil(v * (1.0 + 1e-6) * 10**10)), 10**10) for v in A_f]

    def sp_mul_vec(fp, v):
        out = [Fraction(0)] * NS
        for c in range(4):
            if not (fp & (1 << c)):
                wc = ws_rat[c]
                for si, di in TRANS_BY_C[c]:
                    out[si] += wc * v[di]
        return out

    def sp_mul_cols(fp, M):
        ncols = len(M[0])
        out = [[Fraction(0)] * ncols for _ in range(NS)]
        for c in range(4):
            if not (fp & (1 << c)):
                wc = ws_rat[c]
                for si, di in TRANS_BY_C[c]:
                    dst_row = M[di]
                    out_row = out[si]
                    for j in range(ncols):
                        out_row[j] += wc * dst_row[j]
        return out

    ones_rat = [Fraction(1)] * NS
    E_ARC_rat = [[[Fraction(int(E_ARC[k][i, j])) for j in range(NM)] for i in range(NS)] for k in range(6)]

    X0_pert = X0_f + EPS * X0_f[:, -1:]
    X0_rat = [[to_rat_up(X0_pert[i, j]) for j in range(6 * NM + 1)] for i in range(NS)]
    T0_X0 = sp_mul_cols(0, X0_rat)
    for i in range(NS):
        assert X0_rat[i][-1] > 0
        for j in range(6 * NM):
            rhs_ij = Fraction(int(E_ARC[j // NM][i, j % NM]))
            assert X0_rat[i][j] - T0_X0[i][j] >= rhs_ij
        assert X0_rat[i][-1] - T0_X0[i][-1] >= 1

    R_ext_rat = [[[X0_rat[int(START_IDX[mi])][k * NM + mj] for mj in range(NM)] for mi in range(NM)] for k in range(6)]

    H_pure_rat = []
    P_short_rat = [[] for _ in range(6)]
    P_long_rat = [[] for _ in range(6)]
    M_mat_rat = [[] for _ in range(6)]
    Q_short_rat = []
    Q_long_rat = []

    for k, (a, b) in enumerate(ARCS):
        fa, fb, fab = COMPAT[a], COMPAT[b], COMPAT[a] | COMPAT[b]
        va1 = sp_mul_vec(fa, ones_rat)
        va2 = sp_mul_vec(fa, va1)
        va3 = sp_mul_vec(fa, va2)

        Xab_f = Xab_f_list[k]
        Xab_pert = Xab_f + EPS * Xab_f[:, -1:]
        Xab_rat = [[to_rat_up(Xab_pert[i, j]) for j in range(6 * NM + 2)] for i in range(NS)]
        Tab_X = sp_mul_cols(fab, Xab_rat)
        for i in range(NS):
            assert Xab_rat[i][-1] > 0
            for j in range(6 * NM):
                rhs_ij = Fraction(int(E_ARC[j // NM][i, j % NM]))
                assert Xab_rat[i][j] - Tab_X[i][j] >= rhs_ij
            assert Xab_rat[i][6 * NM] - Tab_X[i][6 * NM] >= va3[i]
            assert Xab_rat[i][-1] - Tab_X[i][-1] >= 1

        v_long_rat = [Xab_rat[i][6 * NM] for i in range(NS)]
        t_aa = sp_mul_vec(0, sp_mul_vec(0, va1))
        t_a2 = sp_mul_vec(0, va2)
        h3 = sp_mul_vec(0, sp_mul_vec(0, sp_mul_vec(0, ones_rat)))[st0]
        h4 = sp_mul_vec(fb, t_aa)[st0]
        h5 = sp_mul_vec(fb, sp_mul_vec(fb, t_a2))[st0]
        h6 = sp_mul_vec(fb, sp_mul_vec(fb, sp_mul_vec(fb, v_long_rat)))[st0]
        H_pure_rat.append(h3 + h4 + h5 + h6)

        Q_short_rat.append([ones_rat[int(START_IDX[mi])] + va1[int(START_IDX[mi])] + va2[int(START_IDX[mi])] for mi in range(NM)])
        Q_long_rat.append([v_long_rat[int(START_IDX[mi])] for mi in range(NM)])

        for c in range(6):
            Xc_rat = [[Xab_rat[i][c * NM + j] for j in range(NM)] for i in range(NS)]
            tb1 = sp_mul_cols(fb, E_ARC_rat[c])
            tb2 = sp_mul_cols(fb, tb1)
            P_short_rat[k].append([E_ARC_rat[c][st0][j] + tb1[st0][j] + tb2[st0][j] for j in range(NM)])
            pl_c = sp_mul_cols(fb, sp_mul_cols(fb, sp_mul_cols(fb, Xc_rat)))
            P_long_rat[k].append(pl_c[st0])
            M_mat_rat[k].append([[Xc_rat[int(START_IDX[mi])][mj] for mj in range(NM)] for mi in range(NM)])

    for k in range(6):
        M_mid_rat = [
            [sum(A_rat[c] * M_mat_rat[k][c][i][j] for c in range(6) if not FORB_R4[k][c]) for j in range(NM)]
            for i in range(NM)
        ]
        M_all_rat = [
            [sum(A_rat[c] * M_mat_rat[k][c][i][j] for c in range(6)) for j in range(NM)]
            for i in range(NM)
        ]
        M_mid_f = np.array([[float(M_mid_rat[i][j]) for j in range(NM)] for i in range(NM)])
        last_f = np.array([
            float(sum(M_all_rat[i][j] * Q_short_rat[k][j] + M_mid_rat[i][j] * Q_long_rat[k][j] for j in range(NM)))
            for i in range(NM)
        ])
        u_f = np.linalg.solve(np.eye(NM) - M_mid_f, np.ones(NM))
        y_f = np.linalg.solve(np.eye(NM) - M_mid_f, last_f) + EPS * u_f
        u_f = u_f + EPS * u_f
        y_rat = [to_rat_up(v) for v in y_f]
        u_rat = [to_rat_up(v) for v in u_f]
        for i in range(NM):
            assert u_rat[i] > 0
            last_i = sum(M_all_rat[i][j] * Q_short_rat[k][j] + M_mid_rat[i][j] * Q_long_rat[k][j] for j in range(NM))
            assert y_rat[i] - sum(M_mid_rat[i][j] * y_rat[j] for j in range(NM)) >= last_i
            assert u_rat[i] - sum(M_mid_rat[i][j] * u_rat[j] for j in range(NM)) >= 1

        p_sh_all = [sum(A_rat[c] * P_short_rat[k][c][j] for c in range(6)) for j in range(NM)]
        p_lg_all = [sum(A_rat[c] * P_long_rat[k][c][j] for c in range(6)) for j in range(NM)]
        p_lg_r4 = [sum(A_rat[c] * P_long_rat[k][c][j] for c in range(6) if not FORB_R4[k][c]) for j in range(NM)]
        one_c = sum(
            p_sh_all[j] * (Q_short_rat[k][j] + Q_long_rat[k][j])
            + p_lg_all[j] * Q_short_rat[k][j]
            + p_lg_r4[j] * Q_long_rat[k][j]
            for j in range(NM)
        )
        ge2 = sum((p_sh_all[j] + p_lg_r4[j]) * y_rat[j] for j in range(NM))
        assert A_rat[k] >= pair_w_rat[k] * (H_pure_rat[k] + one_c + ge2)

    M_ext_rat = [[sum(A_rat[c] * R_ext_rat[c][i][j] for c in range(6)) for j in range(NM)] for i in range(NM)]
    M_ext_f = np.array([[float(M_ext_rat[i][j]) for j in range(NM)] for i in range(NM)])
    y_ext_f = np.linalg.solve(np.eye(NM) - M_ext_f, np.ones(NM)) * (1.0 + EPS)
    y_ext_rat = [to_rat_up(v) for v in y_ext_f]
    for i in range(NM):
        assert y_ext_rat[i] > 0
        assert y_ext_rat[i] - sum(M_ext_rat[i][j] * y_ext_rat[j] for j in range(NM)) >= 1

    print(
        f"[UB EXACT PASS] beta <= {UB_NUM}/{UB_DEN} verified in exact rational arithmetic ({time.time()-t0:.2f}s)",
        file=sys.stderr,
        flush=True,
    )
    return Fraction(UB_NUM, UB_DEN)


def main():
    lb = verify_lower_bound_exact_int64()
    ub = verify_upper_bound_exact_rational()
    print(json.dumps({"interval": [f"{lb.numerator}/{lb.denominator}", f"{ub.numerator}/{ub.denominator}"]}))


if __name__ == "__main__":
    main()

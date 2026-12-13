#!/usr/bin/env python3
"""Certified lower bound beta >= 137/400 (= 0.3425) for the expected maximum number of base pairs
of a uniform random RNA string over {A, C, G, U} (minimum hairpin loop 3, pairs AU/GC/GU).

Method:
  Zipper-plus-local-hairpin finite-lookahead strategy (H = 6, max offset D = 20) with exact order-4
  symmetry reduction (alphabet involution A<->C, U<->G and half-swap (o, X, Y) <-> (-o, Y, X)).
  Floating-point value iteration (warm-started from H = 5) constructs an integer potential V_int;
  we then verify 4096 * T(V_int) >= 4096 * V_int at EVERY canonical state in exact int64 arithmetic
  (with explicit overflow bounds << 2^62), followed by a direct non-crossing secondary-structure
  self-test of the exact policy on random RNA strings.
"""
import json
import sys
import time
import numpy as np

# Target certified lower bound: beta = 137/400 = 0.3425
# Alignment rate lambda = 2 * beta = 137/200 = 0.685
BETA_NUM = 137
BETA_DEN = 400
LAM_NUM = 137
LAM_DEN = 200

H = 6
D = 20
# Integer scaling: SCALE divisible by 2 * LAM_DEN (= 400) so every move reward is an exact integer.
# SCALE = 400 * 131072 = 52,428,800 -> |V_int| < 4e8 fits in int32, and 4096 * |V_int| < 2e12 << 2^60.
SCALE = 2 * LAM_DEN * 131072

R_SKIP = -(LAM_NUM * SCALE) // (2 * LAM_DEN)
R_MATCH = SCALE - (LAM_NUM * SCALE) // LAM_DEN
R_HP5 = SCALE - (5 * LAM_NUM * SCALE) // (2 * LAM_DEN)
R_HP6 = SCALE - (3 * LAM_NUM * SCALE) // LAM_DEN

# Base encoding: 0=A, 1=U, 2=C, 3=G.
# Legal pairs: A-U (0,1), C-G (2,3), U-G (1,3) and symmetric.
# Involution phi(b) = b ^ 2 swaps A<->C (0<->2) and U<->G (1<->3), preserving PAIR exactly.
PAIR = np.zeros((4, 4), dtype=bool)
for _a, _b in ((0, 1), (1, 0), (2, 3), (3, 2), (1, 3), (3, 1)):
    PAIR[_a, _b] = True


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def verify_constants():
    check(BETA_NUM * 2 * LAM_DEN == BETA_DEN * LAM_NUM, "beta/lambda mismatch")
    check(SCALE % (2 * LAM_DEN) == 0, "SCALE not divisible by 2*LAM_DEN")
    check(2 * LAM_DEN * R_SKIP == -LAM_NUM * SCALE, "R_SKIP inexact")
    check(LAM_DEN * R_MATCH == (LAM_DEN - LAM_NUM) * SCALE, "R_MATCH inexact")
    check(2 * LAM_DEN * R_HP5 == (2 * LAM_DEN - 5 * LAM_NUM) * SCALE, "R_HP5 inexact")
    check(LAM_DEN * R_HP6 == (LAM_DEN - 3 * LAM_NUM) * SCALE, "R_HP6 inexact")
    for a in range(4):
        for b in range(4):
            check(bool(PAIR[a, b]) == bool(PAIR[a ^ 2, b ^ 2]), "involution symmetry broken")


def base_at(w, h, pos):
    return (w >> (2 * (h - 1 - pos))) & 3


def warm_start_h5(d_max, lam, iters=120):
    h = 5
    s = 4 ** h
    half_s = s // 2
    q = s // 4
    half_q = q // 2
    xor_m = 0
    for _ in range(h):
        xor_m = (xor_m << 2) | 2
    xor_q = xor_m >> 2

    wx = np.arange(half_s, dtype=np.int32)
    wy = np.arange(s, dtype=np.int32)
    match_m = PAIR[base_at(wx, h, 0)[:, None], base_at(wy, h, 0)[None, :]]
    hp5_x = PAIR[base_at(wx, h, 0), base_at(wx, h, 4)]
    hp5_y = PAIR[base_at(wy, h, 0), base_at(wy, h, 4)]
    wy_f = wy ^ xor_m
    wx_f = wx ^ xor_m
    rem_hi = np.arange(half_q, q, dtype=np.int32) ^ xor_q
    rem_yf = np.arange(q, dtype=np.int32) ^ xor_q

    v = np.zeros((d_max + 1, half_s, s), dtype=np.float32)
    for _ in range(iters):
        ey = v.reshape(d_max + 1, half_s, q, 4).mean(axis=3)
        ex_lo = v.reshape(d_max + 1, half_q, 4, s).mean(axis=2)
        exy_lo = ey.reshape(d_max + 1, half_q, 4, q).mean(axis=2)
        mx_h = v.mean(axis=1)
        mx_all = 0.5 * (mx_h + mx_h[:, wy_f])
        my_all = v.mean(axis=2)
        for o in range(d_max + 1):
            if o > 0:
                best = np.tile(ey[o - 1], (1, 4)) - 0.5 * lam
            else:
                sy_lo = ex_lo[1, :, :half_s].T
                sy_hi = ex_lo[1][rem_hi][:, wx_f].T
                best = np.tile(np.concatenate([sy_lo, sy_hi], axis=1), (1, 4)) - 0.5 * lam
            if o < d_max:
                ex_q = np.concatenate([ex_lo[o + 1], ex_lo[o + 1][rem_hi][:, wy_f]], axis=0)
                np.maximum(best, np.tile(ex_q, (2, 1)) - 0.5 * lam, out=best)
            exy_q = np.concatenate([exy_lo[o], exy_lo[o][rem_hi][:, rem_yf]], axis=0)
            np.copyto(best, np.maximum(best, np.tile(exy_q, (2, 4)) + (1.0 - lam)), where=match_m)
            if o + 5 <= d_max:
                best[hp5_x] = np.maximum(best[hp5_x], mx_all[o + 5][None, :] + (1.0 - 2.5 * lam))
            if o - 5 >= 0:
                best[:, hp5_y] = np.maximum(best[:, hp5_y], my_all[o - 5][:, None] + (1.0 - 2.5 * lam))
            elif 5 - o <= d_max:
                best[:, hp5_y] = np.maximum(best[:, hp5_y], mx_all[5 - o, :half_s][:, None] + (1.0 - 2.5 * lam))
            v[o] = best
        v -= v[0, 0, 0]
    return v


def solve_h6_inplace(v, d_max, lam, iters=32):
    s = 4 ** H
    half_s = s // 2
    q = s // 4
    half_q = q // 2
    xor_m = 0
    for _ in range(H):
        xor_m = (xor_m << 2) | 2
    xor_q = xor_m >> 2

    wx = np.arange(half_s, dtype=np.int32)
    wy = np.arange(s, dtype=np.int32)
    match_m = PAIR[base_at(wx, H, 0)[:, None], base_at(wy, H, 0)[None, :]]
    hp5_x = PAIR[base_at(wx, H, 0), base_at(wx, H, 4)]
    hp5_y = PAIR[base_at(wy, H, 0), base_at(wy, H, 4)]
    hp6_x = PAIR[base_at(wx, H, 0), base_at(wx, H, 5)]
    hp6_y = PAIR[base_at(wy, H, 0), base_at(wy, H, 5)]
    wy_f = wy ^ xor_m
    wx_f = wx ^ xor_m
    rem_hi = np.arange(half_q, q, dtype=np.int32) ^ xor_q
    rem_yf = np.arange(q, dtype=np.int32) ^ xor_q
    bx = wx & 3
    by = wy & 3

    for _ in range(iters):
        mx_all = np.empty((d_max + 1, s), dtype=np.float32)
        my_all = np.empty((d_max + 1, half_s), dtype=np.float32)
        mx_by_b = np.empty((d_max + 1, 4, s), dtype=np.float32)
        my_by_b = np.empty((d_max + 1, half_s, 4), dtype=np.float32)
        for o in range(d_max + 1):
            vo = v[o]
            mx_h = vo.mean(axis=0)
            mx_all[o] = 0.5 * (mx_h + mx_h[wy_f])
            my_all[o] = vo.mean(axis=1)
            lo = vo.reshape(2, half_s // 2, s).mean(axis=1)
            mx_by_b[o, 0:2, :] = lo
            mx_by_b[o, 2:4, :] = lo[:, wy_f]
            my_by_b[o] = vo.reshape(half_s, 4, s // 4).mean(axis=2)

        for o in range(d_max + 1):
            if o > 0:
                ey_prev = v[o - 1].reshape(half_s, q, 4).mean(axis=2)
                best = np.tile(ey_prev, (1, 4)) - 0.5 * lam
                del ey_prev
            else:
                ex_lo1 = v[1].reshape(half_q, 4, s).mean(axis=1)
                sy_lo = ex_lo1[:, :half_s].T
                sy_hi = ex_lo1[rem_hi][:, wx_f].T
                best = np.tile(np.concatenate([sy_lo, sy_hi], axis=1), (1, 4)) - 0.5 * lam
                del ex_lo1, sy_lo, sy_hi

            if o < d_max:
                ex_lo = v[o + 1].reshape(half_q, 4, s).mean(axis=1)
                ex_q = np.concatenate([ex_lo, ex_lo[rem_hi][:, wy_f]], axis=0)
                np.maximum(best, np.tile(ex_q, (2, 1)) - 0.5 * lam, out=best)
                del ex_lo, ex_q

            exy_lo = v[o].reshape(half_q, 4, q, 4).mean(axis=(1, 3))
            exy_q = np.concatenate([exy_lo, exy_lo[rem_hi][:, rem_yf]], axis=0)
            np.copyto(best, np.maximum(best, np.tile(exy_q, (2, 4)) + (1.0 - lam)), where=match_m)
            del exy_lo, exy_q

            if o + 5 <= d_max:
                val = mx_by_b[o + 5][bx] + (1.0 - 2.5 * lam)
                best[hp5_x] = np.maximum(best[hp5_x], val[hp5_x])
                del val
            if o - 5 >= 0:
                val = my_by_b[o - 5][:, by] + (1.0 - 2.5 * lam)
                best[:, hp5_y] = np.maximum(best[:, hp5_y], val[:, hp5_y])
                del val
            elif 5 - o <= d_max:
                val = mx_by_b[5 - o][by, :half_s].T + (1.0 - 2.5 * lam)
                best[:, hp5_y] = np.maximum(best[:, hp5_y], val[:, hp5_y])
                del val

            if o + 6 <= d_max:
                best[hp6_x] = np.maximum(best[hp6_x], mx_all[o + 6][None, :] + (1.0 - 3.0 * lam))
            if o - 6 >= 0:
                best[:, hp6_y] = np.maximum(best[:, hp6_y], my_all[o - 6][:, None] + (1.0 - 3.0 * lam))
            elif 6 - o <= d_max:
                best[:, hp6_y] = np.maximum(best[:, hp6_y], mx_all[6 - o, :half_s][:, None] + (1.0 - 3.0 * lam))

            v[o] = best
            del best
        v -= v[0, 0, 0]


def verify_exact_int64(v_int, d_max):
    """Verify 4096 * T(V_int) >= 4096 * V_int at EVERY canonical state in exact int64 arithmetic."""
    s = 4 ** H
    half_s = s // 2
    q = s // 4
    half_q = q // 2
    xor_m = 0
    for _ in range(H):
        xor_m = (xor_m << 2) | 2
    xor_q = xor_m >> 2

    max_abs = int(max(abs(int(v_int.min())), abs(int(v_int.max()))))
    check(4096 * (max_abs + 4 * SCALE) < (1 << 60), f"int64 overflow guard failed: max_abs={max_abs}")

    wx = np.arange(half_s, dtype=np.int32)
    wy = np.arange(s, dtype=np.int32)
    match_m = PAIR[base_at(wx, H, 0)[:, None], base_at(wy, H, 0)[None, :]]
    hp5_x = PAIR[base_at(wx, H, 0), base_at(wx, H, 4)]
    hp5_y = PAIR[base_at(wy, H, 0), base_at(wy, H, 4)]
    hp6_x = PAIR[base_at(wx, H, 0), base_at(wx, H, 5)]
    hp6_y = PAIR[base_at(wy, H, 0), base_at(wy, H, 5)]
    wy_f = wy ^ xor_m
    wx_f = wx ^ xor_m
    rem_hi = np.arange(half_q, q, dtype=np.int32) ^ xor_q
    rem_yf = np.arange(q, dtype=np.int32) ^ xor_q
    bx = wx & 3
    by = wy & 3

    sx_all = np.empty((d_max + 1, s), dtype=np.int64)
    sy_all = np.empty((d_max + 1, half_s), dtype=np.int64)
    sx_by_b = np.empty((d_max + 1, 4, s), dtype=np.int64)
    sy_by_b = np.empty((d_max + 1, half_s, 4), dtype=np.int64)
    for o in range(d_max + 1):
        vo = v_int[o]
        sh = vo.sum(axis=0, dtype=np.int64)
        sx_all[o] = sh + sh[wy_f]
        sy_all[o] = vo.sum(axis=1, dtype=np.int64)
        lo = vo.reshape(2, half_s // 2, s).sum(axis=1, dtype=np.int64)
        sx_by_b[o, 0:2, :] = lo
        sx_by_b[o, 2:4, :] = lo[:, wy_f]
        sy_by_b[o] = vo.reshape(half_s, 4, s // 4).sum(axis=2, dtype=np.int64)

    min_slack = 1 << 62
    for o in range(d_max + 1):
        if o > 0:
            ey_sum = v_int[o - 1].reshape(half_s, q, 4).sum(axis=2, dtype=np.int64)
            best = np.tile(ey_sum, (1, 4)) * np.int64(1024) + np.int64(4096 * R_SKIP)
            del ey_sum
        else:
            ex_lo1 = v_int[1].reshape(half_q, 4, s).sum(axis=1, dtype=np.int64)
            sy_lo = ex_lo1[:, :half_s].T
            sy_hi = ex_lo1[rem_hi][:, wx_f].T
            best = np.tile(np.concatenate([sy_lo, sy_hi], axis=1), (1, 4)) * np.int64(1024) + np.int64(4096 * R_SKIP)
            del ex_lo1, sy_lo, sy_hi

        if o < d_max:
            ex_lo = v_int[o + 1].reshape(half_q, 4, s).sum(axis=1, dtype=np.int64)
            ex_q = np.concatenate([ex_lo, ex_lo[rem_hi][:, wy_f]], axis=0)
            np.maximum(best, np.tile(ex_q, (2, 1)) * np.int64(1024) + np.int64(4096 * R_SKIP), out=best)
            del ex_lo, ex_q

        exy_lo = v_int[o].reshape(half_q, 4, q, 4).sum(axis=(1, 3), dtype=np.int64)
        exy_q = np.concatenate([exy_lo, exy_lo[rem_hi][:, rem_yf]], axis=0)
        val_m = np.tile(exy_q, (2, 4)) * np.int64(256) + np.int64(4096 * R_MATCH)
        np.copyto(best, np.maximum(best, val_m), where=match_m)
        del exy_lo, exy_q, val_m

        if o + 5 <= d_max:
            val = sx_by_b[o + 5][bx] * np.int64(4) + np.int64(4096 * R_HP5)
            best[hp5_x] = np.maximum(best[hp5_x], val[hp5_x])
            del val
        if o - 5 >= 0:
            val = sy_by_b[o - 5][:, by] * np.int64(4) + np.int64(4096 * R_HP5)
            best[:, hp5_y] = np.maximum(best[:, hp5_y], val[:, hp5_y])
            del val
        elif 5 - o <= d_max:
            val = sx_by_b[5 - o][by, :half_s].T * np.int64(4) + np.int64(4096 * R_HP5)
            best[:, hp5_y] = np.maximum(best[:, hp5_y], val[:, hp5_y])
            del val

        if o + 6 <= d_max:
            best[hp6_x] = np.maximum(best[hp6_x], sx_all[o + 6][None, :] + np.int64(4096 * R_HP6))
        if o - 6 >= 0:
            best[:, hp6_y] = np.maximum(best[:, hp6_y], sy_all[o - 6][:, None] + np.int64(4096 * R_HP6))
        elif 6 - o <= d_max:
            best[:, hp6_y] = np.maximum(best[:, hp6_y], sx_all[6 - o, :half_s][:, None] + np.int64(4096 * R_HP6))

        lhs = v_int[o].astype(np.int64) * np.int64(4096)
        slack = int((best - lhs).min())
        if slack < min_slack:
            min_slack = slack
        check(slack >= 0, f"EXACT BELLMAN CHECK FAILED at o={o}: min_slack={slack}")
        del best, lhs
    return min_slack, max_abs, sx_all, sy_all, sx_by_b, sy_by_b


def self_test_folding(v_int, d_max, sx_all, sy_all, sx_by_b, sy_by_b, n_trials=60, m=400):
    """Run the EXACT optimal policy induced by V_int on random RNA strings of length n = 2*m + 3
    and verify every RNA secondary-structure invariant (allowed pairs, hairpin loop >= 3,
    disjoint positions, non-crossing)."""
    rng = np.random.default_rng(20261212)
    s = 4 ** H
    half_s = s // 2
    xor_m = 0
    for _ in range(H):
        xor_m = (xor_m << 2) | 2

    def lookup(o, wx, wy):
        if o < 0:
            o, wx, wy = -o, wy, wx
        if wx >= half_s:
            wx ^= xor_m
            wy ^= xor_m
        return int(v_int[o, wx, wy])

    def lookup_sx_by_b(o, b, wy):
        if o < 0:
            # E_{wx: head=b}[V(o, wx, wy)] = E_{wx: head=b}[V(-o, wy, wx)] = sy_by_b[-o, wy, b]
            o2 = -o
            if wy >= half_s:
                return int(sy_by_b[o2, wy ^ xor_m, b ^ 2])
            return int(sy_by_b[o2, wy, b])
        return int(sx_by_b[o, b, wy])

    def lookup_sy_by_b(o, wx, b):
        return lookup_sx_by_b(-o, b, wx)

    def lookup_sx_all(o, wy):
        if o < 0:
            o2 = -o
            if wy >= half_s:
                return int(sy_all[o2, wy ^ xor_m])
            return int(sy_all[o2, wy])
        return int(sx_all[o, wy])

    def lookup_sy_all(o, wx):
        return lookup_sx_all(-o, wx)

    def enc(arr):
        val = 0
        for b in arr:
            val = (val << 2) | int(b)
        return val

    total_pairs = 0
    total_len = 0
    hp_used = 0
    n = 2 * m + 3
    for _ in range(n_trials):
        x = rng.integers(0, 4, size=n, dtype=np.int32)
        X = x[:m]
        Y = x[m + 3:][::-1]
        cx = cy = 0
        pairs = []
        while cx <= m - H and cy <= m - H:
            o = cx - cy
            wx = enc(X[cx:cx + H])
            wy = enc(Y[cy:cy + H])
            best_val = -(1 << 62)
            best_act = None

            if o - 1 >= -d_max:
                wy_base = (wy << 2) & (s - 1)
                val = 1024 * sum(lookup(o - 1, wx, wy_base | c) for c in range(4)) + 4096 * R_SKIP
                if val > best_val:
                    best_val, best_act = val, "sy"
            if o + 1 <= d_max:
                wx_base = (wx << 2) & (s - 1)
                val = 1024 * sum(lookup(o + 1, wx_base | c, wy) for c in range(4)) + 4096 * R_SKIP
                if val > best_val:
                    best_val, best_act = val, "sx"
            if PAIR[X[cx], Y[cy]]:
                wx_base = (wx << 2) & (s - 1)
                wy_base = (wy << 2) & (s - 1)
                val = 256 * sum(lookup(o, wx_base | a, wy_base | b) for a in range(4) for b in range(4)) + 4096 * R_MATCH
                if val > best_val:
                    best_val, best_act = val, "m"
            if o + 5 <= d_max and PAIR[X[cx], X[cx + 4]]:
                val = 4 * lookup_sx_by_b(o + 5, int(X[cx + 5]), wy) + 4096 * R_HP5
                if val > best_val:
                    best_val, best_act = val, "hp5x"
            if o - 5 >= -d_max and PAIR[Y[cy], Y[cy + 4]]:
                val = 4 * lookup_sy_by_b(o - 5, wx, int(Y[cy + 5])) + 4096 * R_HP5
                if val > best_val:
                    best_val, best_act = val, "hp5y"
            if o + 6 <= d_max and PAIR[X[cx], X[cx + 5]]:
                val = lookup_sx_all(o + 6, wy) + 4096 * R_HP6
                if val > best_val:
                    best_val, best_act = val, "hp6x"
            if o - 6 >= -d_max and PAIR[Y[cy], Y[cy + 5]]:
                val = lookup_sy_all(o - 6, wx) + 4096 * R_HP6
                if val > best_val:
                    best_val, best_act = val, "hp6y"

            if best_act == "m":
                pairs.append((cx, n - 1 - cy))
                cx += 1
                cy += 1
            elif best_act == "sx":
                cx += 1
            elif best_act == "sy":
                cy += 1
            elif best_act == "hp5x":
                pairs.append((cx, cx + 4))
                cx += 5
                hp_used += 1
            elif best_act == "hp5y":
                pairs.append((n - 1 - (cy + 4), n - 1 - cy))
                cy += 5
                hp_used += 1
            elif best_act == "hp6x":
                pairs.append((cx, cx + 5))
                cx += 6
                hp_used += 1
            elif best_act == "hp6y":
                pairs.append((n - 1 - (cy + 5), n - 1 - cy))
                cy += 6
                hp_used += 1
            else:
                raise RuntimeError("no legal action")

        used = set()
        for i, j in pairs:
            check(0 <= i < j < n, f"index out of range: {(i, j)}")
            check(j - i - 1 >= 3, f"hairpin loop < 3: {(i, j)}")
            check(bool(PAIR[x[i], x[j]]), f"invalid pair: {x[i]}, {x[j]}")
            check(i not in used and j not in used, f"reused position in {(i, j)}")
            used.add(i)
            used.add(j)
        stack = []
        for i, j in sorted(pairs):
            while stack and stack[-1] < i:
                stack.pop()
            if stack:
                check(j < stack[-1], f"crossing pair: {(i, j)} crosses {stack[-1]}")
            stack.append(j)
        total_pairs += len(pairs)
        total_len += n
    emp = total_pairs / total_len
    check(emp > 0.335 and hp_used > 0, f"unexpected self-test density={emp:.4f}, hp_used={hp_used}")
    return emp, hp_used


def main():
    t0 = time.time()
    verify_constants()
    lam_cert = LAM_NUM / LAM_DEN
    lam_solve = lam_cert + 0.0005  # solve near fixed point so exact int64 slack > 0 everywhere at lam_cert
    v5 = warm_start_h5(D, lam_solve, iters=120)
    v = np.repeat(np.repeat(v5, 4, axis=1), 4, axis=2)
    del v5

    solve_h6_inplace(v, D, lam_solve, iters=32)
    v_int = v.view(np.int32)
    for o in range(D + 1):
        v_int[o] = np.rint(v[o].astype(np.float64) * SCALE).astype(np.int32)

    min_slack, max_abs, sx_all, sy_all, sx_by_b, sy_by_b = verify_exact_int64(v_int, D)
    emp_density, hp_used = self_test_folding(v_int, D, sx_all, sy_all, sx_by_b, sy_by_b)
    elapsed = time.time() - t0
    print(
        f"# Certified beta >= {BETA_NUM}/{BETA_DEN} ({BETA_NUM/BETA_DEN:.4f}) | "
        f"H={H} D={D} exact_int64_min_slack={min_slack} max_abs_V={max_abs} "
        f"self_test_density={emp_density:.4f} hairpins_used={hp_used} elapsed={elapsed:.1f}s",
        file=sys.stderr,
    )
    print(json.dumps({"interval": [f"{BETA_NUM}/{BETA_DEN}", "1/2"]}))


if __name__ == "__main__":
    main()

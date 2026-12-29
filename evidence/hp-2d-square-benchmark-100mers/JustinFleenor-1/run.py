"""Certified enclosure [48, 49] for hp-2d-square-benchmark-100mers (S100a).

Proves 48 <= C*(S100a) <= 49 on the 2D square lattice:
  - Lower bound 48: constructs and verifies a valid 100-bead SAW (WALK48) with 48 H-H contacts,
    and self-tests every stage of the upper-bound solver on WALK48.
  - Upper bound 49: exhaustively proves C >= 50 (half-perimeter p(H) <= 21) is impossible:
      1) Stage 1: Exact W=9 row-by-row strip DP excludes all 63 H+Q-disconnected bipartitions.
      2) Stage 2: Exact low-RAM streaming DP generates all H+Q-connected half-cores (p <= 21, W <= 10).
      3) Stage 3: All 202 parity-matched buckets undergo 2-pass packed uint64 half-sweeps,
         bucket-batched full-board constraint propagation, and exact interleaved SAW verification.

All progress logs go to stderr; stdout emits only the final JSON enclosure line.
"""
import gc
import json
import math
import sys
import time
from fractions import Fraction
import numpy as np

# =============================================================================
# Problem Constants & Sequence Structure (S100a)
# =============================================================================
S100A = (
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
)
WALK48 = (
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU"
)

W = 10
M = 1 << W
FULL = M - 1
E12 = 0b010101010101
O12 = 0b101010101010
EVEN_BITS = 0b0101010101
ODD_BITS = 0b1010101010
N_H = 55
P_MAX = 21
I_MAX = 27
NCLS = 16

ROLES = {}
for _i in range(6, 100):
    if S100A[_i] == "H":
        _pm = _i > 0 and S100A[_i - 1] == "P"
        _pp = _i < 99 and S100A[_i + 1] == "P"
        if not _pm and not _pp:
            ROLES[_i] = "pl"
        elif _pm and _pp:
            ROLES[_i] = "php"
        else:
            _p = _i - 1 if _pm else _i + 1
            ROLES[_i] = "fl" if (0 < _p < 99 and S100A[_p - 1] == "H" and S100A[_p + 1] == "H") else "op"
    else:
        ROLES[_i] = "Q" if (0 < _i < 99 and S100A[_i - 1] == "H" and S100A[_i + 1] == "H") else "P"

ROLE_LIST = ("pl", "php", "fl", "op", "Q", "P")
ROLE_TO_ID = {r: idx for idx, r in enumerate(ROLE_LIST)}
RP_ID = [ROLE_TO_ID[ROLES[i]] * 2 + (i & 1) if i >= 6 else -1 for i in range(100)]
CUT_ID = [
    (0 if S100A[i] == "H" else (1 if ROLES[i] == "Q" else 2)) * 2 + (i & 1) if i >= 6 else -1
    for i in range(100)
]

IS_P_ROLE = [ROLES[i] == "P" if i >= 6 else False for i in range(100)]
IS_H_CHAR = [S100A[i] == "H" for i in range(100)]
IS_Q_ROLE = [ROLES[i] == "Q" if i >= 6 else False for i in range(100)]

H_INDICES = [i for i in range(6, 100) if S100A[i] == "H"]
Q_EVEN = [18, 24, 54, 86]
Q_ODD = [7, 37, 43, 57, 97]
H_BIT = {idx: np.uint64(1 << k) for k, idx in enumerate(H_INDICES)}
ALL_H_MASK = np.uint64((1 << 55) - 1)
EVEN_H_BITS = np.uint64(sum(1 << k for k, idx in enumerate(H_INDICES) if idx % 2 == 0))
ODD_H_BITS = np.uint64(sum(1 << k for k, idx in enumerate(H_INDICES) if idx % 2 == 1))
PL_E_BITS = np.uint64(sum(1 << k for k, idx in enumerate(H_INDICES) if ROLES[idx] == "pl" and idx % 2 == 0))
PL_O_BITS = np.uint64(sum(1 << k for k, idx in enumerate(H_INDICES) if ROLES[idx] == "pl" and idx % 2 == 1))

HQ_IDX = [i for i in range(6, 100) if ROLES[i] != "P"]
H_ONLY_IDX = [i for i in range(6, 100) if S100A[i] == "H"]
Q_ONLY_IDX = [i for i in range(6, 100) if ROLES[i] == "Q"]

CARD_GROUPS = [
    ([i for i in range(6, 100) if ROLES[i] == "pl" and i % 2 == 0], 13),
    ([i for i in range(6, 100) if ROLES[i] == "pl" and i % 2 == 1], 14),
    ([i for i in range(6, 100) if ROLES[i] == "fl" and i % 2 == 0], 8),
    ([i for i in range(6, 100) if ROLES[i] == "fl" and i % 2 == 1], 7),
    ([i for i in range(6, 100) if ROLES[i] == "op" and i % 2 == 0], 5),
    ([i for i in range(6, 100) if ROLES[i] == "op" and i % 2 == 1], 5),
    ([i for i in range(6, 100) if ROLES[i] == "php" and i % 2 == 0], 2),
    ([i for i in range(6, 100) if ROLES[i] == "php" and i % 2 == 1], 1),
    ([i for i in range(44, 54) if i % 2 == 0], 5),
    ([i for i in range(44, 54) if i % 2 == 1], 5),
    ([i for i in range(58, 65) if i % 2 == 0], 4),
    ([i for i in range(58, 65) if i % 2 == 1], 3),
    ([i for i in range(76, 83) if i % 2 == 0], 4),
    ([i for i in range(76, 83) if i % 2 == 1], 3),
    ([i for i in range(35, 65) if S100A[i] == "H" and i % 2 == 0], 14),
    ([i for i in range(35, 65) if S100A[i] == "H" and i % 2 == 1], 12),
    ([i for i in range(15, 27) if S100A[i] == "H" and i % 2 == 0], 4),
    ([i for i in range(15, 27) if S100A[i] == "H" and i % 2 == 1], 6),
    ([16, 88], 2),
    ([i for i in range(6, 100) if S100A[i] == "H" and ROLES[i] != "pl" and i % 2 == 0], 15),
    ([i for i in range(6, 100) if S100A[i] == "H" and ROLES[i] != "pl" and i % 2 == 1], 13),
]

P_RUN_LEN = {}
for _i in range(6, 100):
    if ROLES[_i] == "P":
        _lo = _i
        while _lo > 0 and S100A[_lo - 1] == "P":
            _lo -= 1
        _hi = _i
        while _hi < 99 and S100A[_hi + 1] == "P":
            _hi += 1
        P_RUN_LEN[_i] = _hi - _lo + 1

H_RUNS = []
_cur = []
for _i in range(6, 100):
    if S100A[_i] == "H":
        _cur.append(_i)
    elif _cur:
        _lq = _cur[0] - 1 if (_cur[0] - 1 >= 6 and ROLES[_cur[0] - 1] == "Q") else None
        _rq = _cur[-1] + 1 if (_cur[-1] + 1 < 100 and ROLES[_cur[-1] + 1] == "Q") else None
        H_RUNS.append((_cur, _lq, _rq))
        _cur = []
if _cur:
    _lq = _cur[0] - 1 if (_cur[0] - 1 >= 6 and ROLES[_cur[0] - 1] == "Q") else None
    H_RUNS.append((_cur, _lq, None))

RUN_GAPS = {(1, 2): 5, (4, 5): 4, (5, 6): 2, (10, 11): 11, (11, 12): 2, (13, 14): 6}
PLAN_TINY_FIRST = [
    ("Q", 54), ("Q", 57), ("R", 9),
    ("Q", 43), ("Q", 37), ("R", 6), ("R", 5),
    ("Q", 18), ("Q", 24), ("R", 4), ("R", 2),
    ("Q", 86), ("R", 12), ("R", 13),
    ("Q", 97), ("R", 14), ("R", 15),
    ("Q", 7), ("R", 0), ("R", 1),
    ("R", 7), ("R", 3), ("R", 10), ("R", 11), ("R", 8),
]

# Precomputed bitmask lookup tables (exact integer tables)
pop = np.array([bin(m).count("1") for m in range(M)], dtype=np.int32)
runs = np.array([bin(m ^ (m << 1)).count("1") // 2 for m in range(M)], dtype=np.int32)
rev10 = np.array([int(f"{m:010b}"[::-1], 2) for m in range(M)], dtype=np.int32)
c_row = runs + pop
pop_e = pop[np.arange(M) & EVEN_BITS]
pop_o = pop[np.arange(M) & ODD_BITS]
pop_e_i8 = pop_e.astype(np.int8)
pop_o_i8 = pop_o.astype(np.int8)
horiz_nbr = ((np.arange(M) << 1) & FULL) | (np.arange(M) >> 1)
maxc10 = np.array([m.bit_length() - 1 if m else 0 for m in range(M)], dtype=np.int8)

REV4 = np.array([int(f"{m:04b}"[::-1], 2) for m in range(16)], dtype=np.uint8)
REV16 = np.array([int(f"{m:016b}"[::-1], 2) for m in range(65536)], dtype=np.uint16)


def rev32(a):
    lo = (a & np.uint32(0xFFFF)).astype(np.int32)
    hi = (a >> np.uint32(16)).astype(np.int32)
    return (REV16[lo].astype(np.uint32) << np.uint32(16)) | REV16[hi].astype(np.uint32)


SZ4 = np.array([bin(s).count("1") for s in range(16)], dtype=np.int32)
SZ5 = np.array([bin(s).count("1") for s in range(32)], dtype=np.int32)
MASK4_BY_SZ = np.array([sum((1 << s) for s in range(16) if SZ4[s] == k) for k in range(5)], dtype=np.uint16)
MASK5_BY_SZ = np.array([sum((1 << s) for s in range(32) if SZ5[s] == k) for k in range(6)], dtype=np.uint32)

EV_MASK_LUT = np.zeros((32, 32), dtype=np.uint16)
OD_MASK_LUT = np.zeros((32, 32), dtype=np.uint32)
for _ux0 in range(32):
    for _qv in range(32):
        _m4 = np.uint16(0)
        for _sz in range(max(0, _ux0 - _qv), min(4, _ux0) + 1):
            _m4 |= MASK4_BY_SZ[_sz]
        EV_MASK_LUT[_ux0, _qv] = _m4
        _m5 = np.uint32(0)
        for _sz in range(max(0, _ux0 - _qv), min(5, _ux0) + 1):
            _m5 |= MASK5_BY_SZ[_sz]
        OD_MASK_LUT[_ux0, _qv] = _m5

U0 = np.uint64(0)
U1 = np.uint64(1)
U12 = np.uint64(12)
U48 = np.uint64(48)
ROW0_MASK = np.uint64(0xFFF)
MASK60 = np.uint64((1 << 60) - 1)
C0_5 = np.uint64(sum(1 << (12 * r) for r in range(5)))
C11_5 = np.uint64(sum(1 << (12 * r + 11) for r in range(5)))
NOT_C0_5 = MASK60 ^ C0_5
NOT_C11_5 = MASK60 ^ C11_5
EXT_SIDE5 = C0_5 | C11_5
EM5 = [np.uint64(sum((E12 if ((r & 1) == p) else O12) << (12 * r) for r in range(5))) for p in (0, 1)]
OM5 = [MASK60 ^ EM5[0], MASK60 ^ EM5[1]]
VALID5 = [np.uint64((1 << (12 * k)) - 1) for k in range(6)]
VALID5_ARR = np.array(VALID5, dtype=np.uint64)
ROW_AT = [np.uint64(0xFFF) << np.uint64(12 * r) for r in range(5)]
ROW_AT_ARR = np.array(ROW_AT, dtype=np.uint64)
SH1 = np.arange(M, dtype=np.uint64) << U1


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def ceil_2sqrt(k):
    """Exact integer ceil(2 * sqrt(k)) = smallest integer h with h^2 >= 4*k."""
    if k <= 0:
        return 0
    r = math.isqrt(4 * k)
    return r if r * r >= 4 * k else r + 1


# =============================================================================
# Stage 1: Exclude All H+Q-Disconnected Cores with p(H) <= 21
# =============================================================================
def prove_disconnected_impossible():
    """Prove 0 of 63 nontrivial bipartitions of the 7 H-Q blocks survive at p <= 21."""
    t0 = time.time()
    n = len(S100A)
    blocks = []
    i = 0
    while i < n:
        if S100A[i] == "H":
            start = i
            while i < n:
                if S100A[i] == "H":
                    i += 1
                elif S100A[i] == "P" and i + 1 < n and S100A[i + 1] == "H":
                    i += 1
                else:
                    break
            end = i
            nH = sum(1 for k in range(start, end) if S100A[k] == "H")
            nQ = sum(1 for k in range(start, end) if S100A[k] == "P")
            nPlain = sum(
                1
                for k in range(start, end)
                if S100A[k] == "H"
                and not ((k > 0 and S100A[k - 1] == "P") or (k < n - 1 and S100A[k + 1] == "P"))
            )
            blocks.append((nH, nPlain, nH - nPlain, nQ))
        else:
            i += 1
    assert len(blocks) == 7 and sum(b[0] for b in blocks) == N_H

    # Every single H+Q-connected component of a disconnected core with p <= 21 has
    # p(C) <= 21 - ceil(2*sqrt(55 - |C|)) <= 18, hence W_box + H_box <= 18 => min(W, H) <= 9.
    W9 = 9
    M9 = 1 << W9
    F9 = M9 - 1
    P_DIS = 18
    N_MAX = 53
    pop9 = np.array([bin(m).count("1") for m in range(M9)], dtype=np.int32)
    runs9 = np.array([bin(m ^ (m << 1)).count("1") // 2 for m in range(M9)], dtype=np.int32)
    rev9 = np.array([int(f"{m:09b}"[::-1], 2) for m in range(M9)], dtype=np.int32)
    lm9 = (np.arange(M9) << 1) & F9
    rm9 = np.arange(M9) >> 1
    h2_9 = lm9 & rm9
    h1_9 = lm9 ^ rm9
    h0_9 = (~lm9) & (~rm9) & F9
    dc9 = runs9[None, :] + pop9[(np.arange(M9)[None, :]) & (~np.arange(M9)[:, None])]

    def canon9(xa, ta):
        k1 = (xa << 9) | ta
        k2 = (rev9[xa] << 9) | rev9[ta]
        return np.minimum(k1, k2)

    B9 = np.zeros((M9, P_DIS + 1), dtype=np.int32)
    for d in range(1, P_DIS + 1):
        rem = d - dc9
        valid = rem >= 0
        valid[:, 0] = False
        rem_safe = np.where(valid, rem, 0)
        y_idx = np.broadcast_to(np.arange(M9)[None, :], (M9, M9))
        vals = np.where(valid, pop9[None, :] + B9[y_idx, rem_safe], 0)
        B9[:, d] = np.maximum(B9[:, d - 1], vals.max(axis=1))

    reach = [np.empty(0, dtype=np.uint32) for _ in range(N_MAX + 1)]
    needed_n = sorted({sum(blocks[j][0] for j in range(7) if mask & (1 << j)) for mask in range(1, 127)})
    for rn in needed_n:
        h_cap = min(P_DIS, P_MAX - ceil_2sqrt(N_H - rn))
        hs = [h for h in range(1, h_cap + 1) if B9[0, h] >= rn]
        if hs:
            reach[rn] = np.array(hs, dtype=np.uint32)

    for rn in range(N_MAX, 0, -1):
        arr = reach[rn]
        if len(arr) == 0:
            continue
        ck = arr >> 5
        rd = (arr & 31).astype(np.int32)
        xa = (ck >> 9).astype(np.int32)
        nz_m = (xa != 0) & (B9[0, rd] >= rn)
        if np.any(nz_m):
            ck_z = canon9(np.zeros(int(nz_m.sum()), dtype=np.int32), xa[nz_m])
            z_arr = (ck_z.astype(np.uint32) << 5) | rd[nz_m].astype(np.uint32)
            arr = np.unique(np.concatenate([arr, z_arr]))
            reach[rn] = arr
            ck = arr >> 5
            rd = (arr & 31).astype(np.int32)
            xa = (ck >> 9).astype(np.int32)
        xrd = np.unique((xa << 5) | rd)
        ux = xrd >> 5
        urd = xrd & 31
        by_rn = {}
        for x_val, d_val in zip(ux.tolist(), urd.tolist()):
            dc_row = dc9[x_val]
            ok = (dc_row <= d_val) & (pop9 <= rn)
            ok[0] = False
            ys = np.nonzero(ok)[0]
            if len(ys) == 0:
                continue
            nd = d_val - dc_row[ys]
            nn = rn - pop9[ys]
            ok2 = B9[ys, nd] >= nn
            ys = ys[ok2]
            nd = nd[ok2]
            nn = nn[ok2]
            if len(ys) == 0:
                continue
            vacy = (~ys) & F9
            ny_t = (ys & h2_9[ys] & x_val) | (vacy & ((h1_9[ys] & (~x_val)) | (h0_9[ys] & x_val)))
            nck = canon9(ys, ny_t)
            packed = (nck.astype(np.uint32) << 5) | nd.astype(np.uint32)
            for n_v in np.unique(nn).tolist():
                by_rn.setdefault(n_v, []).append(packed[nn == n_v])
        for n_v, lst in by_rn.items():
            if len(reach[n_v]) > 0:
                lst.append(reach[n_v])
            reach[n_v] = np.unique(np.concatenate(lst))

    INF = 63
    U = [None] * (N_MAX + 1)
    U[0] = np.full((len(reach[0]), 10), INF, dtype=np.uint8)
    U[0][:, 0] = 0
    q_idx = np.arange(10, dtype=np.int32)
    for rn in range(1, N_MAX + 1):
        arr = reach[rn]
        if len(arr) == 0:
            U[rn] = np.empty((0, 10), dtype=np.uint8)
            continue
        u_cur = np.full((len(arr), 10), INF, dtype=np.uint8)
        ck = arr >> 5
        rd = (arr & 31).astype(np.int32)
        xa = (ck >> 9).astype(np.int32)
        ta = (ck & F9).astype(np.int32)
        xrd = (xa << 5) | rd
        order = np.argsort(xrd, kind="mergesort")
        xrd_s = xrd[order]
        diff = np.empty(len(xrd_s), dtype=bool)
        diff[0] = True
        diff[1:] = xrd_s[1:] != xrd_s[:-1]
        starts = np.nonzero(diff)[0]
        ends = np.append(starts[1:], len(xrd_s))
        for s_i, e_i in zip(starts.tolist(), ends.tolist()):
            idxs = order[s_i:e_i]
            x_val = int(xa[idxs[0]])
            d_val = int(rd[idxs[0]])
            t_g = ta[idxs]
            dc_row = dc9[x_val]
            ok = (dc_row <= d_val) & (pop9 <= rn)
            ok[0] = False
            ys = np.nonzero(ok)[0]
            if len(ys) == 0:
                continue
            nd = d_val - dc_row[ys]
            nn = rn - pop9[ys]
            ok2 = B9[ys, nd] >= nn
            ys = ys[ok2]
            nd = nd[ok2]
            nn = nn[ok2]
            if len(ys) == 0:
                continue
            vacy = (~ys) & F9
            ny_t = (ys & h2_9[ys] & x_val) | (vacy & ((h1_9[ys] & (~x_val)) | (h0_9[ys] & x_val)))
            nck = canon9(ys, ny_t)
            c_keys = (nck.astype(np.uint32) << 5) | nd.astype(np.uint32)
            imm_x = pop9[vacy & (h2_9[ys] | (h1_9[ys] & x_val))]
            best_g = u_cur[idxs]
            for n_v in np.unique(nn).tolist():
                m = nn == n_v
                ys_m = ys[m]
                ck_m = c_keys[m]
                ix_m = imm_x[m]
                pos = np.searchsorted(reach[n_v], ck_m)
                c_u = U[n_v][pos]
                xy_h = (x_val & ys_m)[None, :]
                xy_v = ((~x_val & F9) & ys_m)[None, :]
                tg_col = t_g[:, None]
                dI = pop9[xy_h & tg_col].astype(np.uint8)
                dX = ix_m[None, :] + pop9[xy_v & tg_col]
                req_q = np.maximum(0, q_idx[None, None, :] - dX[:, :, None])
                j_idx = np.arange(len(ys_m))[None, :, None]
                cand = np.minimum(INF, c_u[j_idx, req_q] + dI[:, :, None])
                np.minimum(best_g, cand.min(axis=1), out=best_g)
            u_cur[idxs] = best_g
        nz_idxs = np.nonzero((xa != 0) & (B9[0, rd] >= rn))[0]
        if len(nz_idxs) > 0:
            ck_z = canon9(np.zeros(len(nz_idxs), dtype=np.int32), xa[nz_idxs])
            z_keys = (ck_z.astype(np.uint32) << 5) | rd[nz_idxs].astype(np.uint32)
            pos_z = np.searchsorted(arr, z_keys)
            np.minimum(u_cur[nz_idxs], u_cur[pos_z], out=u_cur[nz_idxs])
        U[rn] = u_cur

    h_min = [99] * 128
    for mask in range(1, 127):
        nH = sum(blocks[j][0] for j in range(7) if mask & (1 << j))
        nPlain = sum(blocks[j][1] for j in range(7) if mask & (1 << j))
        nQ = sum(blocks[j][3] for j in range(7) if mask & (1 << j))
        h_cap = min(P_DIS, P_MAX - ceil_2sqrt(N_H - nH))
        for h in range(1, h_cap + 1):
            if B9[0, h] < nH:
                continue
            pos = int(np.searchsorted(reach[nH], np.uint32(h)))
            if pos < len(reach[nH]) and reach[nH][pos] == h and U[nH][pos, min(9, nQ)] <= nPlain:
                h_min[mask] = h
                break

    for mask in range(1, 128):
        sub = (mask - 1) & mask
        while sub > 0:
            other = mask ^ sub
            if h_min[sub] + h_min[other] < h_min[mask]:
                h_min[mask] = h_min[sub] + h_min[other]
            sub = (sub - 1) & mask

    surv = [m1 for m1 in range(1, 64) if h_min[m1] + h_min[127 ^ m1] <= P_MAX]
    assert len(surv) == 0, f"Unexpected disconnected survivor(s): {surv}"
    log(f"Stage 1 (H+Q-disconnected exclusion, W=9 DP): 0/63 bipartitions survive at p<=21 ({time.time()-t0:.2f}s)")


# =============================================================================
# Stage 2: Low-RAM Streaming Generation of All H+Q-Connected Halves (p <= 21)
# =============================================================================
def generate_halves_21():
    """Enumerate all valid upper and lower halves for H+Q-connected cores (W <= 10, p <= 21)."""
    t0 = time.time()
    lm = (np.arange(M) << 1) & FULL
    rm = np.arange(M) >> 1
    h2 = lm & rm
    h1 = lm ^ rm
    h0 = (~lm) & (~rm) & FULL
    dc_mat = runs[None, :] + pop[(np.arange(M)[None, :]) & (~np.arange(M)[:, None])]

    def canon_arr(xa, ta):
        k1 = (xa.astype(np.int32) << 10) | ta.astype(np.int32)
        k2 = (rev10[xa] << 10) | rev10[ta]
        return np.minimum(k1, k2)

    B = np.zeros((M, P_MAX + 1), dtype=np.int32)
    for d in range(1, P_MAX + 1):
        rem = d - dc_mat
        valid = rem >= 0
        valid[:, 0] = False
        rem_safe = np.where(valid, rem, 0)
        y_idx = np.broadcast_to(np.arange(M)[None, :], (M, M))
        vals = np.where(valid, pop[None, :] + B[y_idx, rem_safe], 0)
        B[:, d] = np.maximum(B[:, d - 1], vals.max(axis=1))

    reach = [np.empty(0, dtype=np.uint32) for _ in range(N_H + 1)]
    y0 = np.arange(1, M, dtype=np.int32)
    d0 = P_MAX - (runs[y0] + pop[y0])
    n0 = N_H - pop[y0]
    ok0 = (d0 >= 0) & (n0 >= 0) & (B[y0, np.maximum(0, d0)] >= n0)
    y0 = y0[ok0]
    d0 = d0[ok0]
    n0 = n0[ok0]
    t0_a = ((~y0) & FULL) & h1[y0]
    ck0 = canon_arr(y0, t0_a)
    for rn in np.unique(n0):
        m = n0 == rn
        reach[int(rn)] = np.unique((ck0[m].astype(np.uint32) << 5) | d0[m].astype(np.uint32))

    for rn in range(N_H - 1, 0, -1):
        arr = reach[rn]
        if len(arr) == 0:
            continue
        ck = arr >> 5
        rd = (arr & 31).astype(np.int32)
        xa = (ck >> 10).astype(np.int32)
        nz_m = (xa != 0) & (B[0, rd] >= rn)
        if np.any(nz_m):
            ck_z = canon_arr(np.zeros(int(nz_m.sum()), dtype=np.int32), xa[nz_m])
            z_arr = (ck_z.astype(np.uint32) << 5) | rd[nz_m].astype(np.uint32)
            arr = np.unique(np.concatenate([arr, z_arr]))
            reach[rn] = arr
            ck = arr >> 5
            rd = (arr & 31).astype(np.int32)
            xa = (ck >> 10).astype(np.int32)
        xrd = np.unique((xa << 5) | rd)
        ux = xrd >> 5
        urd = xrd & 31
        by_rn = {}
        for x_val, d_val in zip(ux.tolist(), urd.tolist()):
            dc_row = dc_mat[x_val]
            ok = (dc_row <= d_val) & (pop <= rn)
            ok[0] = False
            ys = np.nonzero(ok)[0]
            if len(ys) == 0:
                continue
            nd = d_val - dc_row[ys]
            nn = rn - pop[ys]
            ok2 = B[ys, nd] >= nn
            ys = ys[ok2]
            nd = nd[ok2]
            nn = nn[ok2]
            if len(ys) == 0:
                continue
            vacy = (~ys) & FULL
            ny_t = (ys & h2[ys] & x_val) | (vacy & ((h1[ys] & (~x_val)) | (h0[ys] & x_val)))
            nck = canon_arr(ys, ny_t)
            packed = (nck.astype(np.uint32) << 5) | nd.astype(np.uint32)
            for n_v in np.unique(nn).tolist():
                by_rn.setdefault(n_v, []).append(packed[nn == n_v])
        for n_v, lst in by_rn.items():
            if len(reach[n_v]) > 0:
                lst.append(reach[n_v])
            reach[n_v] = np.unique(np.concatenate(lst))

    INF = 63
    U = [None] * (N_H + 1)
    U[0] = np.full((len(reach[0]), 10), INF, dtype=np.uint8)
    U[0][:, 0] = 0
    q_idx = np.arange(10, dtype=np.int32)
    for rn in range(1, N_H):
        arr = reach[rn]
        if len(arr) == 0:
            U[rn] = np.empty((0, 10), dtype=np.uint8)
            continue
        u_cur = np.full((len(arr), 10), INF, dtype=np.uint8)
        ck = arr >> 5
        rd = (arr & 31).astype(np.int32)
        xa = (ck >> 10).astype(np.int32)
        ta = (ck & FULL).astype(np.int32)
        xrd = (xa << 5) | rd
        order = np.argsort(xrd, kind="mergesort")
        xrd_s = xrd[order]
        diff = np.empty(len(xrd_s), dtype=bool)
        diff[0] = True
        diff[1:] = xrd_s[1:] != xrd_s[:-1]
        starts = np.nonzero(diff)[0]
        ends = np.append(starts[1:], len(xrd_s))
        for s_i, e_i in zip(starts.tolist(), ends.tolist()):
            idxs = order[s_i:e_i]
            x_val = int(xa[idxs[0]])
            d_val = int(rd[idxs[0]])
            t_g = ta[idxs]
            dc_row = dc_mat[x_val]
            ok = (dc_row <= d_val) & (pop <= rn)
            ok[0] = False
            ys = np.nonzero(ok)[0]
            if len(ys) == 0:
                continue
            nd = d_val - dc_row[ys]
            nn = rn - pop[ys]
            ok2 = B[ys, nd] >= nn
            ys = ys[ok2]
            nd = nd[ok2]
            nn = nn[ok2]
            if len(ys) == 0:
                continue
            vacy = (~ys) & FULL
            ny_t = (ys & h2[ys] & x_val) | (vacy & ((h1[ys] & (~x_val)) | (h0[ys] & x_val)))
            nck = canon_arr(ys, ny_t)
            c_keys = (nck.astype(np.uint32) << 5) | nd.astype(np.uint32)
            imm_x = pop[vacy & (h2[ys] | (h1[ys] & x_val))]
            best_g = u_cur[idxs]
            for n_v in np.unique(nn).tolist():
                m = nn == n_v
                ys_m = ys[m]
                ck_m = c_keys[m]
                ix_m = imm_x[m]
                pos = np.searchsorted(reach[n_v], ck_m)
                c_u = U[n_v][pos]
                xy_h = (x_val & ys_m)[None, :]
                xy_v = ((~x_val & FULL) & ys_m)[None, :]
                tg_col = t_g[:, None]
                dI = pop[xy_h & tg_col].astype(np.uint8)
                dX = ix_m[None, :] + pop[xy_v & tg_col]
                req_q = np.maximum(0, q_idx[None, None, :] - dX[:, :, None])
                j_idx = np.arange(len(ys_m))[None, :, None]
                cand = np.minimum(INF, c_u[j_idx, req_q] + dI[:, :, None])
                np.minimum(best_g, cand.min(axis=1), out=best_g)
            u_cur[idxs] = best_g
        nz_idxs = np.nonzero((xa != 0) & (B[0, rd] >= rn))[0]
        if len(nz_idxs) > 0:
            ck_z = canon_arr(np.zeros(len(nz_idxs), dtype=np.int32), xa[nz_idxs])
            z_keys = (ck_z.astype(np.uint32) << 5) | rd[nz_idxs].astype(np.uint32)
            pos_z = np.searchsorted(arr, z_keys)
            np.minimum(u_cur[nz_idxs], u_cur[pos_z], out=u_cur[nz_idxs])
        U[rn] = u_cur

    def filter_by_U(x, t, n, u, I0, I1, X0, X1):
        if len(x) == 0:
            return np.zeros(0, dtype=bool)
        rn = N_H - n.astype(np.int32)
        rd = P_MAX - u.astype(np.int32)
        X0i = X0.astype(np.int32)
        X1i = X1.astype(np.int32)
        q1 = np.maximum(0, 4 - X0i) + np.maximum(0, 5 - X1i)
        q2 = np.maximum(0, 5 - X0i) + np.maximum(0, 4 - X1i)
        q_need = np.minimum(q1, q2)
        ck = canon_arr(x, t)
        packed = (ck.astype(np.uint32) << 5) | rd.astype(np.uint32)
        keep = np.zeros(len(x), dtype=bool)
        for n_v in np.unique(rn):
            m = rn == n_v
            pos = np.searchsorted(reach[int(n_v)], packed[m])
            min_add_I = U[int(n_v)][pos, q_need[m]]
            keep[m] = (I0[m].astype(np.int32) + I1[m].astype(np.int32) + min_add_I) <= I_MAX
        return keep

    def pack_sig(u, edge, x, t, X0, X1, I0, I1):
        return (
            (u.astype(np.uint64) << 39)
            | (edge.astype(np.uint64) << 38)
            | (x.astype(np.uint64) << 28)
            | (t.astype(np.uint64) << 18)
            | (X0.astype(np.uint64) << 13)
            | (X1.astype(np.uint64) << 8)
            | (I0.astype(np.uint64) << 4)
            | I1.astype(np.uint64)
        )

    def fast_loss_prune(r_lo, r_hi, depth, I0, I1):
        L = depth + 1
        if L < 2:
            return np.ones(len(r_lo), dtype=bool)
        N = len(r_lo)
        rows = [
            ((r_lo >> np.uint64(10 * r)) & np.uint64(FULL)).astype(np.int32)
            if r < 6
            else ((r_hi >> np.uint32(10 * (r - 6))) & np.uint32(FULL)).astype(np.int32)
            for r in range(L)
        ]
        rows_pad = rows + [np.zeros(N, dtype=np.int32)]
        ca = [np.zeros(N, dtype=np.int32) for _ in range(L)]
        cb = [np.zeros(N, dtype=np.int32) for _ in range(L)]
        cl = [np.zeros(N, dtype=np.int32) for _ in range(L)]
        cr = [np.zeros(N, dtype=np.int32) for _ in range(L)]
        for r in range(1, L):
            rm_r = rows[r]
            ra_r = rows[r - 1]
            rb_r = rows_pad[r + 1]
            lh = (rm_r << 1) & FULL
            rh = rm_r >> 1
            ab = ra_r & rb_r
            lr = lh & rh
            cb[r - 1] = rm_r & lr & (~ra_r) & rb_r
            if r + 1 < L:
                ca[r + 1] = rm_r & lr & ra_r & (~rb_r)
            vac = (~rm_r) & FULL
            cr[r] = ((rm_r & (~lh) & rh & ab) >> 1) & vac
            cl[r] = (((rm_r & lh & (~rh) & ab) << 1) & FULL) & vac
        l0 = np.zeros(N, dtype=np.int32)
        l1 = np.zeros(N, dtype=np.int32)
        for r in range(L):
            a = ca[r]
            b = cb[r]
            c = cl[r]
            d = cr[r]
            ge3 = (a & b & (c | d)) | (c & d & (a | b))
            eq4 = a & b & c & d
            if (r & 1) == 0:
                l1 += pop_e[ge3] + pop_e[eq4]
                l0 += pop_o[ge3] + pop_o[eq4]
            else:
                l0 += pop_e[ge3] + pop_e[eq4]
                l1 += pop_o[ge3] + pop_o[eq4]
        if depth & 1:
            l0, l1 = l1, l0
        I0i = I0.astype(np.int32)
        I1i = I1.astype(np.int32)
        return (I0i + l0 <= 14) & (I1i + l1 <= 14) & (I0i + l0 + I1i + l1 <= I_MAX)

    def rev_rows(r_lo, r_hi, depth):
        L = depth + 1
        n_lo = np.zeros_like(r_lo)
        n_hi = np.zeros_like(r_hi)
        for r in range(L):
            if r < 6:
                rm_r = ((r_lo >> np.uint64(10 * r)) & np.uint64(FULL)).astype(np.int32)
                n_lo |= rev10[rm_r].astype(np.uint64) << np.uint64(10 * r)
            else:
                rm_r = ((r_hi >> np.uint32(10 * (r - 6))) & np.uint32(FULL)).astype(np.int32)
                n_hi |= rev10[rm_r].astype(np.uint32) << np.uint32(10 * (r - 6))
        return n_lo, n_hi

    all_lo_sig, all_lo_ne, all_lo_rlo, all_lo_rhi, all_lo_len = [], [], [], [], []
    all_up_sig, all_up_ne, all_up_rlo, all_up_rhi, all_up_len = [], [], [], [], []

    def record_layer(x, t, n, u, I0, I1, X0, X1, e_loc, flags, r_lo, r_hi, depth):
        xi = x.astype(np.int32)
        ni = n.astype(np.int32)
        ui = u.astype(np.int32)
        D = 2 * ui - c_row[xi]
        m_lo = (ni <= 27) & (D <= P_MAX - 1)
        m_up = (ni >= 28) & ((D < P_MAX) | (2 * ni >= N_H + pop[xi]))
        m_any = m_lo | m_up
        if not np.any(m_any):
            return
        idx = np.nonzero(m_any)[0]
        keep_l = np.zeros(len(idx), dtype=bool)
        for cs in range(0, len(idx), 250000):
            sl = idx[cs : cs + 250000]
            keep_l[cs : cs + 250000] = fast_loss_prune(r_lo[sl], r_hi[sl], depth, I0[sl], I1[sl])
        idx = idx[keep_l]
        if len(idx) == 0:
            return
        edge = flags & np.uint8(1)
        edge_r = (flags >> np.uint8(1)) & np.uint8(1)
        pal = (flags & np.uint8(4)) != 0
        sub_lo = m_lo[idx]
        if np.any(sub_lo):
            il = idx[sub_lo]
            all_lo_sig.append(pack_sig(u[il], edge[il], x[il], t[il], X0[il], X1[il], I0[il], I1[il]))
            all_lo_ne.append(n[il].astype(np.uint16) * 64 + e_loc[il].astype(np.uint16))
            all_lo_rlo.append(r_lo[il])
            all_lo_rhi.append(r_hi[il])
            all_lo_len.append(np.full(len(il), depth + 1, dtype=np.uint8))
        sub_up = m_up[idx]
        if np.any(sub_up):
            iu = idx[sub_up]
            all_up_sig.append(pack_sig(u[iu], edge[iu], x[iu], t[iu], X0[iu], X1[iu], I0[iu], I1[iu]))
            all_up_ne.append(n[iu].astype(np.uint16) * 64 + e_loc[iu].astype(np.uint16))
            all_up_rlo.append(r_lo[iu])
            all_up_rhi.append(r_hi[iu])
            all_up_len.append(np.full(len(iu), depth + 1, dtype=np.uint8))
            sub_ur = sub_up & (~pal[idx])
            if np.any(sub_ur):
                iur = idx[sub_ur]
                all_up_sig.append(
                    pack_sig(u[iur], edge_r[iur], rev10[x[iur]], rev10[t[iur]], X1[iur], X0[iur], I1[iur], I0[iur])
                )
                all_up_ne.append(n[iur].astype(np.uint16) * 64 + (n[iur] - e_loc[iur]).astype(np.uint16))
                rlo_r, rhi_r = rev_rows(r_lo[iur], r_hi[iur], depth)
                all_up_rlo.append(rlo_r)
                all_up_rhi.append(rhi_r)
                all_up_len.append(np.full(len(iur), depth + 1, dtype=np.uint8))

    x0 = np.array([m for m in range(1, M) if m <= rev10[m]], dtype=np.int32)
    n0 = pop[x0]
    u0 = runs[x0] + n0
    ok = (n0 + B[x0, P_MAX - u0]) >= N_H
    x0 = x0[ok]
    n0 = n0[ok]
    u0 = u0[ok]
    vac0 = (~x0) & FULL
    t0_ = vac0 & h1[x0]
    x = x0.astype(np.uint16)
    t = t0_.astype(np.uint16)
    n = n0.astype(np.uint8)
    u = u0.astype(np.uint8)
    X0 = pop_e[vac0 & h2[x0]].astype(np.uint8)
    X1 = pop_o[vac0 & h2[x0]].astype(np.uint8)
    I0 = np.zeros_like(X0)
    I1 = np.zeros_like(X1)
    e_loc = pop_e[x0].astype(np.uint8)
    flags = (
        (x0 & 1).astype(np.uint8)
        | (((x0 >> 9) & 1).astype(np.uint8) << 1)
        | ((x0 == rev10[x0]).astype(np.uint8) << 2)
    )
    r_lo = x0.astype(np.uint64)
    r_hi = np.zeros(len(x0), dtype=np.uint32)
    keep0 = filter_by_U(x, t, n, u, I0, I1, X0, X1)
    x, t, n, u, I0, I1, X0, X1, e_loc, flags, r_lo, r_hi = (
        a[keep0] for a in (x, t, n, u, I0, I1, X0, X1, e_loc, flags, r_lo, r_hi)
    )
    record_layer(x, t, n, u, I0, I1, X0, X1, e_loc, flags, r_lo, r_hi, 0)

    MASK50 = np.uint64((1 << 50) - 1)
    for depth in range(1, 10):
        if len(x) == 0:
            break
        xu = x.astype(np.int32) * 32 + u.astype(np.int32)
        order = np.argsort(xu, kind="mergesort")
        x, t, n, u, I0, I1, X0, X1, e_loc, flags, r_lo, r_hi = (
            a[order] for a in (x, t, n, u, I0, I1, X0, X1, e_loc, flags, r_lo, r_hi)
        )
        xu = xu[order]
        diff = np.empty(len(xu), dtype=bool)
        diff[0] = True
        diff[1:] = xu[1:] != xu[:-1]
        starts = np.nonzero(diff)[0]
        ends = np.append(starts[1:], len(xu))
        del order, xu, diff

        kept_chunks = [[] for _ in range(12)]
        buf = [[] for _ in range(12)]
        buf_cnt = 0

        def flush_buf():
            nonlocal buf_cnt
            if buf_cnt == 0:
                return
            arrs = [np.concatenate(b) for b in buf]
            for b in buf:
                b.clear()
            buf_cnt = 0
            kp = filter_by_U(arrs[0], arrs[1], arrs[2], arrs[3], arrs[4], arrs[5], arrs[6], arrs[7])
            if np.any(kp):
                for j in range(12):
                    kept_chunks[j].append(arrs[j][kp])

        for s_i, e_i in zip(starts.tolist(), ends.tolist()):
            xc = int(x[s_i])
            uc = int(u[s_i])
            u_new_all = uc + dc_mat[xc]
            D_new_all = 2 * u_new_all - c_row
            ok_y = (D_new_all <= P_MAX) & (u_new_all <= P_MAX)
            if xc == 0:
                ok_y[0] = False
            ys = np.nonzero(ok_y)[0]
            if len(ys) == 0:
                continue
            n_g = n[s_i:e_i].astype(np.int32)
            max_ng = int(n_g.max())
            min_ng = int(n_g.min())
            t_g = t[s_i:e_i].astype(np.int32)
            I0_g = I0[s_i:e_i].astype(np.int32)
            I1_g = I1[s_i:e_i].astype(np.int32)
            X0_g = X0[s_i:e_i].astype(np.int32)
            X1_g = X1[s_i:e_i].astype(np.int32)
            el_g = e_loc[s_i:e_i].astype(np.int32)
            fl_g = flags[s_i:e_i]
            rlo_g = r_lo[s_i:e_i]
            rhi_g = r_hi[s_i:e_i]
            for y in ys.tolist():
                un = int(u_new_all[y])
                py = int(pop[y])
                n_lo = N_H - py - int(B[y, P_MAX - un])
                n_hi = N_H - 1 - py
                if max_ng < n_lo or min_ng > n_hi:
                    continue
                m = (n_g >= n_lo) & (n_g <= n_hi)
                if not np.any(m):
                    continue
                tg = t_g[m]
                dI_mask = (xc & y) & tg
                dX_mask = ((~xc) & FULL & y) & tg
                oI0 = I0_g[m] + pop_e[dI_mask]
                oI1 = I1_g[m] + pop_o[dI_mask]
                ok_I = (oI0 <= 14) & (oI1 <= 14) & ((oI0 + oI1) <= I_MAX)
                if not np.any(ok_I):
                    continue
                oI0 = oI0[ok_I]
                oI1 = oI1[ok_I]
                oX0 = X0_g[m][ok_I] + pop_e[dX_mask[ok_I]]
                oX1 = X1_g[m][ok_I] + pop_o[dX_mask[ok_I]]
                vacy = (~y) & FULL
                imm_y = vacy & (h2[y] | (h1[y] & xc))
                new_X0 = (oX1 + int(pop_e[imm_y])).astype(np.uint8)
                new_X1 = (oX0 + int(pop_o[imm_y])).astype(np.uint8)
                new_I0 = oI1.astype(np.uint8)
                new_I1 = oI0.astype(np.uint8)
                new_t = (y & h2[y] & xc) | (vacy & ((h1[y] & (~xc)) | (h0[y] & xc)))
                new_n = (n_g[m][ok_I] + py).astype(np.uint8)
                new_el = ((n_g[m][ok_I] - el_g[m][ok_I]) + int(pop_e[y])).astype(np.uint8)
                new_fl = fl_g[m][ok_I] | np.uint8((y & 1) | (((y >> 9) & 1) << 1))
                rlo_ok = rlo_g[m][ok_I]
                rhi_ok = rhi_g[m][ok_I]
                new_rhi = (rhi_ok << np.uint32(10)) | (rlo_ok >> np.uint64(50)).astype(np.uint32)
                new_rlo = ((rlo_ok & MASK50) << np.uint64(10)) | np.uint64(y)
                cnt = len(new_I0)
                buf[0].append(np.full(cnt, y, dtype=np.uint16))
                buf[1].append(np.full(cnt, new_t, dtype=np.uint16))
                buf[2].append(new_n)
                buf[3].append(np.full(cnt, un, dtype=np.uint8))
                buf[4].append(new_I0)
                buf[5].append(new_I1)
                buf[6].append(new_X0)
                buf[7].append(new_X1)
                buf[8].append(new_el)
                buf[9].append(new_fl)
                buf[10].append(new_rlo)
                buf[11].append(new_rhi)
                buf_cnt += cnt
                if buf_cnt >= 400000:
                    flush_buf()
        flush_buf()
        del x, t, n, u, I0, I1, X0, X1, e_loc, flags, r_lo, r_hi
        if not kept_chunks[0]:
            break
        x, t, n, u, I0, I1, X0, X1, e_loc, flags, r_lo, r_hi = (np.concatenate(c) for c in kept_chunks)
        del kept_chunks
        record_layer(x, t, n, u, I0, I1, X0, X1, e_loc, flags, r_lo, r_hi, depth)

    del B, reach, U
    gc.collect()
    up_sig = np.concatenate(all_up_sig)
    up_ne = np.concatenate(all_up_ne)
    up_rlo = np.concatenate(all_up_rlo)
    up_rhi = np.concatenate(all_up_rhi)
    up_len = np.concatenate(all_up_len)
    del all_up_sig, all_up_ne, all_up_rlo, all_up_rhi, all_up_len
    lo_sig = np.concatenate(all_lo_sig)
    lo_ne = np.concatenate(all_lo_ne)
    lo_rlo = np.concatenate(all_lo_rlo)
    lo_rhi = np.concatenate(all_lo_rhi)
    lo_len = np.concatenate(all_lo_len)
    del all_lo_sig, all_lo_ne, all_lo_rlo, all_lo_rhi, all_lo_len
    gc.collect()
    log(f"Stage 2 (H+Q-connected half generation): upper={len(up_sig):,}, lower={len(lo_sig):,} ({time.time()-t0:.2f}s)")
    return up_sig, up_ne, up_rlo, up_rhi, up_len, lo_sig, lo_ne, lo_rlo, lo_rhi, lo_len


# =============================================================================
# Stage 3: Packed uint64 Half-Sweeps, Full-Board Propagation & Exact SAW
# =============================================================================
def comp_maxc(rlo, rhi):
    or_m = np.zeros(len(rlo), dtype=np.int32)
    for r in range(6):
        or_m |= ((rlo >> np.uint64(10 * r)) & np.uint64(FULL)).astype(np.int32)
    for r in range(4):
        or_m |= ((rhi >> np.uint32(10 * r)) & np.uint32(FULL)).astype(np.int32)
    return maxc10[or_m]


def pack_half_u64(r_lo, r_hi, maxL):
    H0 = SH1[(r_lo & np.uint64(FULL)).astype(np.int32)]
    if maxL > 1:
        H0 |= SH1[((r_lo >> np.uint64(10)) & np.uint64(FULL)).astype(np.int32)] << np.uint64(12)
    if maxL > 2:
        H0 |= SH1[((r_lo >> np.uint64(20)) & np.uint64(FULL)).astype(np.int32)] << np.uint64(24)
    if maxL > 3:
        H0 |= SH1[((r_lo >> np.uint64(30)) & np.uint64(FULL)).astype(np.int32)] << np.uint64(36)
    if maxL > 4:
        H0 |= SH1[((r_lo >> np.uint64(40)) & np.uint64(FULL)).astype(np.int32)] << np.uint64(48)
    if maxL <= 5:
        return H0, None
    H1 = SH1[((r_lo >> np.uint64(50)) & np.uint64(FULL)).astype(np.int32)]
    if maxL > 6:
        H1 |= SH1[(r_hi & np.uint32(FULL)).astype(np.int32)] << np.uint64(12)
    if maxL > 7:
        H1 |= SH1[((r_hi >> np.uint32(10)) & np.uint32(FULL)).astype(np.int32)] << np.uint64(24)
    if maxL > 8:
        H1 |= SH1[((r_hi >> np.uint32(20)) & np.uint32(FULL)).astype(np.int32)] << np.uint64(36)
    return H0, H1


def pack_full_boards_u64(ur_lo, ur_hi, lr_lo, lr_hi, ua, la, ulen, llen):
    N = len(ua)
    L = ulen + llen
    G = L + 2
    K = (G + 4) // 5
    words = [np.zeros(N, dtype=np.uint64) for _ in range(K)]
    u_lo = ur_lo[ua]
    u_hi = ur_hi[ua]
    l_lo = lr_lo[la]
    l_hi = lr_hi[la]
    for r in range(ulen):
        rr = ulen - 1 - r
        rm = (
            ((u_lo >> np.uint64(10 * rr)) & np.uint64(FULL)).astype(np.int32)
            if rr < 6
            else ((u_hi >> np.uint32(10 * (rr - 6))) & np.uint32(FULL)).astype(np.int32)
        )
        br = 1 + r
        words[br // 5] |= SH1[rm] << np.uint64(12 * (br % 5))
    for r in range(llen):
        rm = (
            ((l_lo >> np.uint64(10 * r)) & np.uint64(FULL)).astype(np.int32)
            if r < 6
            else ((l_hi >> np.uint32(10 * (r - 6))) & np.uint32(FULL)).astype(np.int32)
        )
        br = 1 + ulen + r
        words[br // 5] |= SH1[rm] << np.uint64(12 * (br % 5))
    return words, G


def _pack_side_flat(n_keys, k_s, hc_s, ev_s, od_s, m2_s, be_s, bo_s, nxe_s, nxo_s, p_s, hl_s, mc_s):
    ord_k = np.argsort(k_s, kind="mergesort")
    k_s = k_s[ord_k]
    cnt = np.bincount(k_s, minlength=n_keys)
    en = np.cumsum(cnt, dtype=np.int32)
    st = en - cnt
    return (
        st, en, hc_s[ord_k], ev_s[ord_k], od_s[ord_k], m2_s[ord_k],
        be_s[ord_k], bo_s[ord_k], nxe_s[ord_k], nxo_s[ord_k], p_s[ord_k], hl_s[ord_k], mc_s[ord_k],
    )


def hall_subsets_u64(doms, K, use_hi):
    N = len(doms[0][0]) if use_hi else len(doms[0])
    nS = 1 << K
    u0 = [None] * nS
    u1 = [None] * nS if use_hi else None
    u0[0] = np.zeros(N, dtype=np.uint64)
    if use_hi:
        u1[0] = np.zeros(N, dtype=np.uint64)
    hall_ok = [None] * nS
    hall_ok[0] = np.ones(N, dtype=bool)
    for s in range(1, nS):
        lsb = s & -s
        bit = lsb.bit_length() - 1
        prev = s ^ lsb
        if use_hi:
            c0 = u0[prev] | doms[bit][0]
            c1 = u1[prev] | doms[bit][1]
            u0[s] = c0
            u1[s] = c1
            cnt = np.bitwise_count(c0).astype(np.int32) + np.bitwise_count(c1).astype(np.int32)
        else:
            c0 = u0[prev] | doms[bit]
            u0[s] = c0
            cnt = np.bitwise_count(c0)
        ok = cnt >= bin(s).count("1")
        tmp = s
        while tmp:
            b = tmp & -tmp
            ok &= hall_ok[s ^ b]
            tmp ^= b
        hall_ok[s] = ok
    dtype = np.uint16 if K <= 4 else np.uint32
    out = np.zeros(N, dtype=dtype)
    for s in range(nS):
        out |= np.where(hall_ok[s], dtype(1 << s), dtype(0))
    return out


def half_sweep(
    r_lo, r_hi, hlen, lo_opp, up_opp, x0_opp, even_col, qe, qo, se, so, n_ev_half, n_od_half, skip_1dir=False
):
    N = len(r_lo)
    if N == 0:
        return (
            np.empty(0, dtype=bool), np.empty(0, dtype=np.uint64),
            np.empty(0, dtype=np.uint16), np.empty(0, dtype=np.uint32), np.empty(0, dtype=np.uint8),
            np.empty(0, dtype=np.int16), np.empty(0, dtype=np.int16), np.empty(0, dtype=np.int16), np.empty(0, dtype=np.int16),
        )
    maxL = int(hlen.max())
    G = maxL + 1
    use_hi = G > 5
    ec12 = 1 - even_col
    em0 = EM5[ec12]
    om0 = OM5[ec12]
    em1 = EM5[1 - ec12]
    om1 = OM5[1 - ec12]
    cut_em = np.uint64(O12 if ec12 == 0 else E12)
    cut_om = np.uint64(E12 if ec12 == 0 else O12)

    H0, H1 = pack_half_u64(r_lo, r_hi, maxL)
    if use_hi and H1 is None:
        H1 = np.zeros(N, dtype=np.uint64)

    V0 = VALID5[min(5, G)]
    V1 = VALID5[G - 5] if use_hi else U0
    HV0 = VALID5[min(5, maxL)]
    HV1 = VALID5[maxL - 5] if maxL > 5 else U0
    EXT0 = (EXT_SIDE5 & V0) | (ROW_AT[maxL] if maxL < 5 else U0)
    EXT1 = ((EXT_SIDE5 & V1) | (ROW_AT[maxL - 5] if maxL >= 5 else U0)) if use_hi else U0
    bot_m0 = ROW_AT[maxL] if maxL < 5 else U0
    bot_m1 = ROW_AT[maxL - 5] if maxL >= 5 else U0

    lo12 = lo_opp.astype(np.uint64) << U1
    up12 = up_opp.astype(np.uint64) << U1
    x012 = x0_opp.astype(np.uint64) << U1

    ra_lo0 = ((H0 << U12) & MASK60) | lo12
    ra_up0 = ((H0 << U12) & MASK60) | up12
    rb0 = (H0 >> U12) | (((H1 & ROW0_MASK) << U48) if use_hi else U0)
    lh0 = (H0 & NOT_C11_5) << U1
    rh0 = (H0 & NOT_C0_5) >> U1
    vac0 = (~H0) & HV0
    s1l0 = ra_lo0 ^ rb0
    k1l0 = ra_lo0 & rb0
    s20 = lh0 ^ rh0
    k20 = lh0 & rh0
    ge2_l0 = k1l0 | k20 | (s1l0 & s20)
    ge3_l0 = (k1l0 & (lh0 | rh0)) | (k20 & (ra_lo0 | rb0))
    eq4_l0 = k1l0 & k20
    s1u0 = ra_up0 ^ rb0
    k1u0 = ra_up0 & rb0
    ge2_u0 = k1u0 | k20 | (s1u0 & s20)
    eq2_u0 = (k1u0 & (~k20) & (~s20)) | (k20 & (~k1u0) & (~s1u0)) | (s1u0 & s20 & (~k1u0) & (~k20))
    eq4_u0 = k1u0 & k20
    X_lo0 = vac0 & ge2_l0
    X_up0 = vac0 & ge2_u0
    I_lo0 = H0 & eq4_l0
    I_up0 = H0 & eq4_u0
    deg_le2_0 = (~ge3_l0) & V0
    deg_eq2_0 = eq2_u0 & HV0
    rig0 = H0 & ge3_l0 & (~eq4_u0)
    cb0 = (rig0 & (~ra_lo0)) >> U12
    ca_src0 = rig0 & (~rb0)
    ca0 = (ca_src0 << U12) & HV0
    cr0 = ((rig0 & (~lh0)) >> U1) & vac0
    cl0 = (((rig0 & (~rh0)) << U1) & MASK60) & vac0

    if not use_hi:
        s1v0 = ca0 ^ cb0
        k1v0 = ca0 & cb0
        s2v0 = cl0 ^ cr0
        k2v0 = cl0 & cr0
        ge1_v0 = ca0 | cb0 | cl0 | cr0
        ge2_v0 = k1v0 | k2v0 | (s1v0 & s2v0)
        ge3_v0 = (k1v0 & (cl0 | cr0)) | (k2v0 & (ca0 | cb0))
        eq4_v0 = k1v0 & k2v0
        be = (np.bitwise_count(ge3_v0 & om0) + np.bitwise_count(eq4_v0 & om0)).astype(np.int32)
        bo = (np.bitwise_count(ge3_v0 & em0) + np.bitwise_count(eq4_v0 & em0)).astype(np.int32)
        i_lo_e = np.bitwise_count(I_lo0 & em0).astype(np.int32)
        i_lo_o = np.bitwise_count(I_lo0 & om0).astype(np.int32)
        X_lo1 = X_up1 = I_lo1 = I_up1 = deg_le2_1 = deg_eq2_1 = rig1 = ge1_v1 = ge2_v1 = ge3_v1 = None
    else:
        ra1 = ((H1 << U12) & MASK60) | (H0 >> U48)
        rb1 = H1 >> U12
        lh1 = (H1 & NOT_C11_5) << U1
        rh1 = (H1 & NOT_C0_5) >> U1
        vac1 = (~H1) & HV1
        s11 = ra1 ^ rb1
        k11 = ra1 & rb1
        s21 = lh1 ^ rh1
        k21 = lh1 & rh1
        ge2_1 = k11 | k21 | (s11 & s21)
        ge3_1 = (k11 & (lh1 | rh1)) | (k21 & (ra1 | rb1))
        eq4_1 = k11 & k21
        eq2_1 = (k11 & (~k21) & (~s21)) | (k21 & (~k11) & (~s11)) | (s11 & s21 & (~k11) & (~k21))
        X_lo1 = vac1 & ge2_1
        X_up1 = X_lo1
        I_lo1 = H1 & eq4_1
        I_up1 = I_lo1
        deg_le2_1 = (~ge3_1) & V1
        deg_eq2_1 = eq2_1 & HV1
        rig1 = H1 & ge3_1 & (~eq4_1)
        cb_src1 = rig1 & (~ra1)
        cb0 |= (cb_src1 & ROW0_MASK) << U48
        cb1 = cb_src1 >> U12
        ca1 = (((rig1 & (~rb1)) << U12) | (ca_src0 >> U48)) & HV1
        cr1 = ((rig1 & (~lh1)) >> U1) & vac1
        cl1 = (((rig1 & (~rh1)) << U1) & MASK60) & vac1
        s1v0 = ca0 ^ cb0
        k1v0 = ca0 & cb0
        s2v0 = cl0 ^ cr0
        k2v0 = cl0 & cr0
        ge1_v0 = ca0 | cb0 | cl0 | cr0
        ge2_v0 = k1v0 | k2v0 | (s1v0 & s2v0)
        ge3_v0 = (k1v0 & (cl0 | cr0)) | (k2v0 & (ca0 | cb0))
        eq4_v0 = k1v0 & k2v0
        s1v1 = ca1 ^ cb1
        k1v1 = ca1 & cb1
        s2v1 = cl1 ^ cr1
        k2v1 = cl1 & cr1
        ge1_v1 = ca1 | cb1 | cl1 | cr1
        ge2_v1 = k1v1 | k2v1 | (s1v1 & s2v1)
        ge3_v1 = (k1v1 & (cl1 | cr1)) | (k2v1 & (ca1 | cb1))
        eq4_v1 = k1v1 & k2v1
        be = (
            np.bitwise_count(ge3_v0 & om0).astype(np.int32)
            + np.bitwise_count(eq4_v0 & om0).astype(np.int32)
            + np.bitwise_count(ge3_v1 & om1).astype(np.int32)
            + np.bitwise_count(eq4_v1 & om1).astype(np.int32)
        )
        bo = (
            np.bitwise_count(ge3_v0 & em0).astype(np.int32)
            + np.bitwise_count(eq4_v0 & em0).astype(np.int32)
            + np.bitwise_count(ge3_v1 & em1).astype(np.int32)
            + np.bitwise_count(eq4_v1 & em1).astype(np.int32)
        )
        i_lo_e = np.bitwise_count(I_lo0 & em0).astype(np.int32) + np.bitwise_count(I_lo1 & em1).astype(np.int32)
        i_lo_o = np.bitwise_count(I_lo0 & om0).astype(np.int32) + np.bitwise_count(I_lo1 & om1).astype(np.int32)

    de = se - be
    do = so - bo
    alive = (de >= 0) & (do >= 0)

    def adj2(a0, a1, cut_v, bm0=U0, bm1=U0):
        o0 = ((a0 & NOT_C11_5) << U1) | ((a0 & NOT_C0_5) >> U1) | ((a0 << U12) & V0) | (a0 >> U12) | cut_v | bm0
        if not use_hi:
            return o0 & V0, None
        o0 |= (a1 & ROW0_MASK) << U48
        o1 = (
            ((a1 & NOT_C11_5) << U1) | ((a1 & NOT_C0_5) >> U1) | ((a1 << U12) & V1) | (a1 >> U12) | (a0 >> U48) | bm1
        ) & V1
        return o0 & V0, o1

    m_se = np.where(de == 0, MASK60, U0)
    m_so = np.where(do == 0, MASK60, U0)
    m_qe = np.where(qe == 0, MASK60, U0)
    m_qo = np.where(qo == 0, MASK60, U0)
    qs0 = (ge2_v0 & om0 & m_se) | (ge2_v0 & em0 & m_so)
    sat0 = (ge1_v0 & om0 & m_se) | (ge1_v0 & em0 & m_so)
    req0 = qs0 | (X_lo0 & em0 & m_qe) | (X_lo0 & om0 & m_qo)
    rt0 = req0 & deg_eq2_0
    if use_hi:
        qs1 = (ge2_v1 & om1 & m_se) | (ge2_v1 & em1 & m_so)
        sat1 = (ge1_v1 & om1 & m_se) | (ge1_v1 & em1 & m_so)
        req1 = qs1 | (X_lo1 & em1 & m_qe) | (X_lo1 & om1 & m_qo)
        rt1 = req1 & deg_eq2_1
    else:
        qs1 = sat1 = req1 = rt1 = None

    ma0 = ((rt0 << U12) & HV0) & H0
    mb0 = ((rt0 >> U12) | (((rt1 & ROW0_MASK) << U48) if use_hi else U0)) & H0
    mc0 = ((rt0 & NOT_C11_5) << U1) & H0
    md0 = ((rt0 & NOT_C0_5) >> U1) & H0
    alive &= ((ma0 & mb0) | (mc0 & md0) | ((ma0 ^ mb0) & (mc0 ^ md0))) == U0
    must0 = ma0 | mb0 | mc0 | md0
    if use_hi:
        ma1 = (((rt1 << U12) | (rt0 >> U48)) & HV1) & H1
        mb1 = (rt1 >> U12) & H1
        mc1 = ((rt1 & NOT_C11_5) << U1) & H1
        md1 = ((rt1 & NOT_C0_5) >> U1) & H1
        alive &= ((ma1 & mb1) | (mc1 & md1) | ((ma1 ^ mb1) & (mc1 ^ md1))) == U0
        must1 = ma1 | mb1 | mc1 | md1
    else:
        must1 = None

    axu0, axu1 = adj2(X_up0, X_up1, x012)
    nx0 = H0 & (~I_up0) & (~axu0)
    nxe = np.bitwise_count(nx0 & em0).astype(np.int32)
    nxo = np.bitwise_count(nx0 & om0).astype(np.int32)
    if use_hi:
        nx1 = H1 & (~I_up1) & (~axu1)
        nxe += np.bitwise_count(nx1 & em1).astype(np.int32)
        nxo += np.bitwise_count(nx1 & om1).astype(np.int32)
    alive &= (be + np.maximum(0, nxe - 5) <= se) & (bo + np.maximum(0, nxo - 5) <= so)

    def empty_ret():
        return (
            np.zeros(N, dtype=bool), np.zeros(N, dtype=np.uint64), np.zeros(N, dtype=np.uint16),
            np.zeros(N, dtype=np.uint32), np.zeros(N, dtype=np.uint8),
            be.astype(np.int16), bo.astype(np.int16), nxe.astype(np.int16), nxo.astype(np.int16),
        )

    idx_al = np.nonzero(alive)[0]
    if len(idx_al) == 0:
        return empty_ret()

    Na = len(idx_al)
    H0a = H0[idx_al]
    req0a = req0[idx_al]
    Iu0a = I_up0[idx_al]
    Il0a = I_lo0[idx_al]
    Xu0a = X_up0[idx_al]
    dl0a = deg_le2_0[idx_al]
    mu0a = must0[idx_al]
    rg0a = rig0[idx_al]
    qs0a = qs0[idx_al]
    st0a = sat0[idx_al]
    mse_a = m_se[idx_al]
    mso_a = m_so[idx_al]
    up12a = up12[idx_al]
    x012a = x012[idx_al]
    nlo12a = (~lo12[idx_al]) & ROW0_MASK
    if use_hi:
        H1a = H1[idx_al]
        req1a = req1[idx_al]
        Iu1a = I_up1[idx_al]
        Il1a = I_lo1[idx_al]
        Xu1a = X_up1[idx_al]
        dl1a = deg_le2_1[idx_al]
        mu1a = must1[idx_al]
        rg1a = rig1[idx_al]
        qs1a = qs1[idx_al]
        st1a = sat1[idx_al]
    else:
        H1a = req1a = Iu1a = Il1a = Xu1a = dl1a = mu1a = rg1a = qs1a = st1a = None

    ag3_0, ag3_1 = adj2(ge3_v0[idx_al], ge3_v1[idx_al] if use_hi else None, U0)
    pl_sat0 = Iu0a | (rg0a & ag3_0)
    PL0 = (((pl_sat0 & mse_a) | (H0a & (~mse_a))) & em0 | ((pl_sat0 & mso_a) | (H0a & (~mso_a))) & om0) & (~mu0a)
    fv0 = ((~H0a) & (~req0a)) & V0
    if use_hi:
        pl_sat1 = Iu1a | (rg1a & ag3_1)
        PL1 = (((pl_sat1 & mse_a) | (H1a & (~mse_a))) & em1 | ((pl_sat1 & mso_a) | (H1a & (~mso_a))) & om1) & (~mu1a)
        fv1 = ((~H1a) & (~req1a)) & V1
    else:
        PL1 = fv1 = None

    afv0, afv1 = adj2(fv0, fv1, nlo12a, bot_m0, bot_m1)
    P0 = (fv0 & afv0) | (EXT0 & fv0)
    SP0 = P0 & (~st0a)
    QF0 = Xu0a & (~qs0a)
    if use_hi:
        P1 = (fv1 & afv1) | (EXT1 & fv1)
        SP1 = P1 & (~st1a)
        QF1 = Xu1a & (~qs1a)
    else:
        P1 = SP1 = QF1 = None
    aqf0, aqf1 = adj2(QF0, QF1, x012a)
    axu0a = axu0[idx_al]
    axu1a = axu1[idx_al] if use_hi else None
    asp0, asp1 = adj2(SP0, SP1, nlo12a, bot_m0, bot_m1)
    aop0, aop1 = adj2(P0, P1, nlo12a, bot_m0, bot_m1)
    Bu0 = H0a & (~Il0a)
    FL0 = Bu0 & ((dl0a & aqf0) | ((~dl0a) & axu0a))
    PHP0 = H0a & dl0a & aqf0 & asp0
    OP0 = Bu0 & (~mu0a) & ((dl0a & asp0) | ((~dl0a) & aop0))
    if use_hi:
        Bu1 = H1a & (~Il1a)
        FL1 = Bu1 & ((dl1a & aqf1) | ((~dl1a) & axu1a))
        PHP1 = H1a & dl1a & aqf1 & asp1
        OP1 = Bu1 & (~mu1a) & ((dl1a & asp1) | ((~dl1a) & aop1))
    else:
        FL1 = PHP1 = OP1 = None

    D12_0 = [None] * 12
    for rid, b in enumerate((PL0, PHP0, FL0, OP0, Xu0a, P0)):
        D12_0[rid * 2] = b & em0
        D12_0[rid * 2 + 1] = b & om0
    if use_hi:
        D12_1 = [None] * 12
        for rid, b in enumerate((PL1, PHP1, FL1, OP1, Xu1a, P1)):
            D12_1[rid * 2] = b & em1
            D12_1[rid * 2 + 1] = b & om1
    else:
        D12_1 = None
    C6 = [up12a & cut_em, up12a & cut_om, x012a & cut_em, x012a & cut_om, nlo12a & cut_em, nlo12a & cut_om]
    DOM0 = [D12_0[RP_ID[i]] if i >= 6 else None for i in range(100)]
    DOM1 = [D12_1[RP_ID[i]] if (use_hi and i >= 6) else None for i in range(100)]
    CUT = [C6[CUT_ID[i]] if i >= 6 else None for i in range(100)]

    if not skip_1dir:
        if not use_hi:
            F0 = [None] * 100
            F0[6] = DOM0[6]
            i = 6
            while i < 99:
                c = F0[i]
                if IS_P_ROLE[i]:
                    F0[i + 1] = (((c & NOT_C11_5) << U1) | ((c & NOT_C0_5) >> U1) | (c << U12) | (c >> U12) | CUT[i]) & DOM0[i + 1]
                else:
                    F0[i + 1] = ((c << U1) | (c >> U1) | (c << U12) | (c >> U12) | CUT[i]) & DOM0[i + 1]
                if i >= 8 and IS_P_ROLE[i + 1] and IS_P_ROLE[i] and IS_P_ROLE[i - 1] and np.array_equal(F0[i + 1], F0[i - 1]):
                    ev_v, od_v = F0[i], F0[i + 1]
                    i += 1
                    while i < 99 and IS_P_ROLE[i + 1]:
                        F0[i + 1] = ev_v
                        ev_v, od_v = od_v, ev_v
                        i += 1
                    continue
                i += 1
            b0 = DOM0[99]
            prev_b0 = None
            covH0 = np.zeros(Na, dtype=np.uint64)
            covQ0 = np.zeros(Na, dtype=np.uint64)
            i = 99
            while i >= 6:
                m0 = F0[i] & b0
                if IS_H_CHAR[i]:
                    covH0 |= m0
                elif IS_Q_ROLE[i]:
                    covQ0 |= m0
                if i > 6:
                    if IS_P_ROLE[i]:
                        nb0 = (((b0 & NOT_C11_5) << U1) | ((b0 & NOT_C0_5) >> U1) | (b0 << U12) | (b0 >> U12) | CUT[i]) & DOM0[i - 1]
                    else:
                        nb0 = ((b0 << U1) | (b0 >> U1) | (b0 << U12) | (b0 >> U12) | CUT[i]) & DOM0[i - 1]
                    if i <= 97 and IS_P_ROLE[i - 1] and IS_P_ROLE[i] and IS_P_ROLE[i + 1] and prev_b0 is not None and np.array_equal(nb0, prev_b0):
                        ev_v, od_v = b0, nb0
                        i -= 1
                        while i > 6 and IS_P_ROLE[i - 1]:
                            ev_v, od_v = od_v, ev_v
                            i -= 1
                        b0 = od_v
                        prev_b0 = None
                        continue
                    prev_b0 = b0
                    b0 = nb0
                i -= 1
            ok1 = ((H0a & (~covH0)) == U0) & ((req0a & (~covQ0)) == U0)
        else:
            F0 = [None] * 100
            F1 = [None] * 100
            F0[6] = DOM0[6]
            F1[6] = DOM1[6]
            i = 6
            while i < 99:
                c0, c1 = F0[i], F1[i]
                if IS_P_ROLE[i]:
                    F0[i + 1] = (((c0 & NOT_C11_5) << U1) | ((c0 & NOT_C0_5) >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48) | CUT[i]) & DOM0[i + 1]
                    F1[i + 1] = (((c1 & NOT_C11_5) << U1) | ((c1 & NOT_C0_5) >> U1) | (c1 << U12) | (c1 >> U12) | (c0 >> U48)) & DOM1[i + 1]
                else:
                    F0[i + 1] = ((c0 << U1) | (c0 >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48) | CUT[i]) & DOM0[i + 1]
                    F1[i + 1] = ((c1 << U1) | (c1 >> U1) | (c1 << U12) | (c1 >> U12) | (c0 >> U48)) & DOM1[i + 1]
                if i >= 8 and IS_P_ROLE[i + 1] and IS_P_ROLE[i] and IS_P_ROLE[i - 1] and np.array_equal(F0[i + 1], F0[i - 1]) and np.array_equal(F1[i + 1], F1[i - 1]):
                    e0, e1, o0, o1 = F0[i], F1[i], F0[i + 1], F1[i + 1]
                    i += 1
                    while i < 99 and IS_P_ROLE[i + 1]:
                        F0[i + 1] = e0
                        F1[i + 1] = e1
                        e0, e1, o0, o1 = o0, o1, e0, e1
                        i += 1
                    continue
                i += 1
            b0, b1 = DOM0[99], DOM1[99]
            pb0 = pb1 = None
            covH0 = np.zeros(Na, dtype=np.uint64)
            covH1 = np.zeros(Na, dtype=np.uint64)
            covQ0 = np.zeros(Na, dtype=np.uint64)
            covQ1 = np.zeros(Na, dtype=np.uint64)
            i = 99
            while i >= 6:
                m0 = F0[i] & b0
                m1 = F1[i] & b1
                if IS_H_CHAR[i]:
                    covH0 |= m0
                    covH1 |= m1
                elif IS_Q_ROLE[i]:
                    covQ0 |= m0
                    covQ1 |= m1
                if i > 6:
                    if IS_P_ROLE[i]:
                        nb0 = (((b0 & NOT_C11_5) << U1) | ((b0 & NOT_C0_5) >> U1) | (b0 << U12) | (b0 >> U12) | ((b1 & ROW0_MASK) << U48) | CUT[i]) & DOM0[i - 1]
                        nb1 = (((b1 & NOT_C11_5) << U1) | ((b1 & NOT_C0_5) >> U1) | (b1 << U12) | (b1 >> U12) | (b0 >> U48)) & DOM1[i - 1]
                    else:
                        nb0 = ((b0 << U1) | (b0 >> U1) | (b0 << U12) | (b0 >> U12) | ((b1 & ROW0_MASK) << U48) | CUT[i]) & DOM0[i - 1]
                        nb1 = ((b1 << U1) | (b1 >> U1) | (b1 << U12) | (b1 >> U12) | (b0 >> U48)) & DOM1[i - 1]
                    if i <= 97 and IS_P_ROLE[i - 1] and IS_P_ROLE[i] and IS_P_ROLE[i + 1] and pb0 is not None and np.array_equal(nb0, pb0) and np.array_equal(nb1, pb1):
                        e0, e1, o0, o1 = b0, b1, nb0, nb1
                        i -= 1
                        while i > 6 and IS_P_ROLE[i - 1]:
                            e0, e1, o0, o1 = o0, o1, e0, e1
                            i -= 1
                        b0, b1 = o0, o1
                        pb0 = pb1 = None
                        continue
                    pb0, pb1 = b0, b1
                    b0, b1 = nb0, nb1
                i -= 1
            ok1 = ((H0a & (~covH0)) == U0) & ((H1a & (~covH1)) == U0) & ((req0a & (~covQ0)) == U0) & ((req1a & (~covQ1)) == U0)
        sub = np.nonzero(ok1)[0]
        if len(sub) == 0:
            return empty_ret()
        Ns = len(sub)
        idx_s = idx_al[sub]
        S12_0 = [x[sub] for x in D12_0]
        S12_1 = [x[sub] for x in D12_1] if use_hi else None
        SC6 = [x[sub] for x in C6]
        D0 = [S12_0[RP_ID[i]] if i >= 6 else None for i in range(100)]
        D1 = [S12_1[RP_ID[i]] if (use_hi and i >= 6) else None for i in range(100)]
        CS = [SC6[CUT_ID[i]] if i >= 6 else None for i in range(100)]
        H0s = H0a[sub]
        req0s = req0a[sub]
        if use_hi:
            H1s = H1a[sub]
            req1s = req1a[sub]
    else:
        Ns = Na
        idx_s = idx_al
        D0 = DOM0
        D1 = DOM1
        CS = CUT
        H0s = H0a
        req0s = req0a
        if use_hi:
            H1s = H1a
            req1s = req1a

    if not use_hi:
        def step1(u, d, l, r, dn, cs, allow_ext):
            if allow_ext:
                ea = (u | d | l | r) & EXT0
                fu = u | l | r | ea
                fd = d | l | r | ea
                fl = u | d | l | ea
                fr = u | d | r | ea
                return (fu >> U12) & dn, ((fd << U12) | cs) & dn, ((fl & NOT_C0_5) >> U1) & dn, ((fr & NOT_C11_5) << U1) & dn
            fu = u | l | r
            fd = d | l | r
            fl = u | d | l
            fr = u | d | r
            return (fu >> U12) & dn, ((fd << U12) | cs) & dn, (fl >> U1) & dn, (fr << U1) & dn

        F = [None] * 100
        d6 = D0[6]
        F[6] = (d6, d6, d6, d6)
        i = 6
        while i < 99:
            F[i + 1] = step1(*F[i], D0[i + 1], CS[i], IS_P_ROLE[i])
            if i >= 8 and IS_P_ROLE[i + 1] and IS_P_ROLE[i] and IS_P_ROLE[i - 1] and all(np.array_equal(a, b) for a, b in zip(F[i + 1], F[i - 1])):
                ev_t, od_t = F[i], F[i + 1]
                i += 1
                while i < 99 and IS_P_ROLE[i + 1]:
                    F[i + 1] = ev_t
                    ev_t, od_t = od_t, ev_t
                    i += 1
                continue
            i += 1
        bt = (D0[99], D0[99], D0[99], D0[99])
        pbt = None
        covH0 = np.zeros(Ns, dtype=np.uint64)
        covQ0 = np.zeros(Ns, dtype=np.uint64)
        h_cov_s = np.zeros(Ns, dtype=np.uint64)
        qe_doms = {}
        qo_doms = {}
        mid_doms = {}
        i = 99
        while i >= 6:
            fu, fd, fl, fr = F[i]
            bu, bd, bl, br = bt
            if IS_H_CHAR[i]:
                m0 = (fu & (bd | bl | br)) | (fd & (bu | bl | br)) | (fl & (bu | bd | br)) | (fr & (bu | bd | bl))
                covH0 |= m0
                h_cov_s |= np.where(m0 != U0, H_BIT[i], U0)
                if i == 16 or i == 88:
                    mid_doms[i] = m0
            elif IS_Q_ROLE[i]:
                m0 = (fu & (bd | bl | br)) | (fd & (bu | bl | br)) | (fl & (bu | bd | br)) | (fr & (bu | bd | bl))
                covQ0 |= m0
                if i in Q_EVEN:
                    qe_doms[i] = m0
                else:
                    qo_doms[i] = m0
            if i > 6:
                nbt = step1(bu, bd, bl, br, D0[i - 1], CS[i], IS_P_ROLE[i])
                if i <= 97 and IS_P_ROLE[i - 1] and IS_P_ROLE[i] and IS_P_ROLE[i + 1] and pbt is not None and all(np.array_equal(a, b) for a, b in zip(nbt, pbt)):
                    ev_t, od_t = bt, nbt
                    i -= 1
                    while i > 6 and IS_P_ROLE[i - 1]:
                        ev_t, od_t = od_t, ev_t
                        i -= 1
                    bt = od_t
                    pbt = None
                    continue
                pbt = bt
                bt = nbt
            i -= 1
        ok_s = ((H0s & (~covH0)) == U0) & ((req0s & (~covQ0)) == U0)
    else:
        def step2(u0, u1, d0, d1, l0, l1, r0, r1, dn0, dn1, cs, allow_ext):
            if allow_ext:
                ea0 = (u0 | d0 | l0 | r0) & EXT0
                ea1 = (u1 | d1 | l1 | r1) & EXT1
                fu0 = u0 | l0 | r0 | ea0
                fd0 = d0 | l0 | r0 | ea0
                fl0 = u0 | d0 | l0 | ea0
                fr0 = u0 | d0 | r0 | ea0
                fu1 = u1 | l1 | r1 | ea1
                fd1 = d1 | l1 | r1 | ea1
                fl1 = u1 | d1 | l1 | ea1
                fr1 = u1 | d1 | r1 | ea1
                return (
                    ((fu0 >> U12) | ((fu1 & ROW0_MASK) << U48)) & dn0, (fu1 >> U12) & dn1,
                    ((fd0 << U12) | cs) & dn0, ((fd1 << U12) | (fd0 >> U48)) & dn1,
                    ((fl0 & NOT_C0_5) >> U1) & dn0, ((fl1 & NOT_C0_5) >> U1) & dn1,
                    ((fr0 & NOT_C11_5) << U1) & dn0, ((fr1 & NOT_C11_5) << U1) & dn1,
                )
            fu0 = u0 | l0 | r0
            fd0 = d0 | l0 | r0
            fl0 = u0 | d0 | l0
            fr0 = u0 | d0 | r0
            fu1 = u1 | l1 | r1
            fd1 = d1 | l1 | r1
            fl1 = u1 | d1 | l1
            fr1 = u1 | d1 | r1
            return (
                ((fu0 >> U12) | ((fu1 & ROW0_MASK) << U48)) & dn0, (fu1 >> U12) & dn1,
                ((fd0 << U12) | cs) & dn0, ((fd1 << U12) | (fd0 >> U48)) & dn1,
                (fl0 >> U1) & dn0, (fl1 >> U1) & dn1, (fr0 << U1) & dn0, (fr1 << U1) & dn1,
            )

        F = [None] * 100
        d60, d61 = D0[6], D1[6]
        F[6] = (d60, d61, d60, d61, d60, d61, d60, d61)
        i = 6
        while i < 99:
            F[i + 1] = step2(*F[i], D0[i + 1], D1[i + 1], CS[i], IS_P_ROLE[i])
            if i >= 8 and IS_P_ROLE[i + 1] and IS_P_ROLE[i] and IS_P_ROLE[i - 1] and all(np.array_equal(a, b) for a, b in zip(F[i + 1], F[i - 1])):
                ev_t, od_t = F[i], F[i + 1]
                i += 1
                while i < 99 and IS_P_ROLE[i + 1]:
                    F[i + 1] = ev_t
                    ev_t, od_t = od_t, ev_t
                    i += 1
                continue
            i += 1
        d90, d91 = D0[99], D1[99]
        bt = (d90, d91, d90, d91, d90, d91, d90, d91)
        pbt = None
        covH0 = np.zeros(Ns, dtype=np.uint64)
        covH1 = np.zeros(Ns, dtype=np.uint64)
        covQ0 = np.zeros(Ns, dtype=np.uint64)
        covQ1 = np.zeros(Ns, dtype=np.uint64)
        h_cov_s = np.zeros(Ns, dtype=np.uint64)
        qe_doms = {}
        qo_doms = {}
        mid_doms = {}
        i = 99
        while i >= 6:
            fu0, fu1, fd0, fd1, fl0, fl1, fr0, fr1 = F[i]
            bu0, bu1, bd0, bd1, bl0, bl1, br0, br1 = bt
            if IS_H_CHAR[i]:
                m0 = (fu0 & (bd0 | bl0 | br0)) | (fd0 & (bu0 | bl0 | br0)) | (fl0 & (bu0 | bd0 | br0)) | (fr0 & (bu0 | bd0 | bl0))
                m1 = (fu1 & (bd1 | bl1 | br1)) | (fd1 & (bu1 | bl1 | br1)) | (fl1 & (bu1 | bd1 | br1)) | (fr1 & (bu1 | bd1 | bl1))
                covH0 |= m0
                covH1 |= m1
                h_cov_s |= np.where((m0 | m1) != U0, H_BIT[i], U0)
                if i == 16 or i == 88:
                    mid_doms[i] = (m0, m1)
            elif IS_Q_ROLE[i]:
                m0 = (fu0 & (bd0 | bl0 | br0)) | (fd0 & (bu0 | bl0 | br0)) | (fl0 & (bu0 | bd0 | br0)) | (fr0 & (bu0 | bd0 | bl0))
                m1 = (fu1 & (bd1 | bl1 | br1)) | (fd1 & (bu1 | bl1 | br1)) | (fl1 & (bu1 | bd1 | br1)) | (fr1 & (bu1 | bd1 | bl1))
                covQ0 |= m0
                covQ1 |= m1
                if i in Q_EVEN:
                    qe_doms[i] = (m0, m1)
                else:
                    qo_doms[i] = (m0, m1)
            if i > 6:
                nbt = step2(bu0, bu1, bd0, bd1, bl0, bl1, br0, br1, D0[i - 1], D1[i - 1], CS[i], IS_P_ROLE[i])
                if i <= 97 and IS_P_ROLE[i - 1] and IS_P_ROLE[i] and IS_P_ROLE[i + 1] and pbt is not None and all(np.array_equal(a, b) for a, b in zip(nbt, pbt)):
                    ev_t, od_t = bt, nbt
                    i -= 1
                    while i > 6 and IS_P_ROLE[i - 1]:
                        ev_t, od_t = od_t, ev_t
                        i -= 1
                    bt = od_t
                    pbt = None
                    continue
                pbt = bt
                bt = nbt
            i -= 1
        ok_s = ((H0s & (~covH0)) == U0) & ((H1s & (~covH1)) == U0) & ((req0s & (~covQ0)) == U0) & ((req1s & (~covQ1)) == U0)

    ok_s &= np.bitwise_count(h_cov_s & EVEN_H_BITS) >= n_ev_half
    ok_s &= np.bitwise_count(h_cov_s & ODD_H_BITS) >= n_od_half
    ok_s &= np.bitwise_count(h_cov_s & PL_E_BITS) >= i_lo_e[idx_s]
    ok_s &= np.bitwise_count(h_cov_s & PL_O_BITS) >= i_lo_o[idx_s]

    ok_idx = np.nonzero(ok_s)[0]
    if len(ok_idx) == 0:
        return empty_ret()
    if use_hi:
        ev_sub = hall_subsets_u64([(qe_doms[q][0][ok_idx], qe_doms[q][1][ok_idx]) for q in Q_EVEN], 4, True)
        od_sub = hall_subsets_u64([(qo_doms[q][0][ok_idx], qo_doms[q][1][ok_idx]) for q in Q_ODD], 5, True)
        m2_sub = hall_subsets_u64(
            [(mid_doms[16][0][ok_idx], mid_doms[16][1][ok_idx]), (mid_doms[88][0][ok_idx], mid_doms[88][1][ok_idx])],
            2, True,
        ).astype(np.uint8)
    else:
        ev_sub = hall_subsets_u64([qe_doms[q][ok_idx] for q in Q_EVEN], 4, False)
        od_sub = hall_subsets_u64([qo_doms[q][ok_idx] for q in Q_ODD], 5, False)
        m2_sub = hall_subsets_u64([mid_doms[16][ok_idx], mid_doms[88][ok_idx]], 2, False).astype(np.uint8)

    idx_ok = idx_s[ok_idx]
    alive_out = np.zeros(N, dtype=bool)
    alive_out[idx_ok] = True
    h_out = np.zeros(N, dtype=np.uint64)
    h_out[idx_ok] = h_cov_s[ok_idx]
    ev_out = np.zeros(N, dtype=np.uint16)
    ev_out[idx_ok] = ev_sub
    od_out = np.zeros(N, dtype=np.uint32)
    od_out[idx_ok] = od_sub
    m2_out = np.zeros(N, dtype=np.uint8)
    m2_out[idx_ok] = m2_sub
    return alive_out, h_out, ev_out, od_out, m2_out, be.astype(np.int16), bo.astype(np.int16), nxe.astype(np.int16), nxo.astype(np.int16)


def _build_full_geom_doms(H_words, G_arr, ec, qe, qo, se, so):
    K = len(H_words)
    N = len(H_words[0])
    V_last = VALID5_ARR[G_arr - 5 * (K - 1)]
    V = [MASK60] * (K - 1) + [V_last]
    em = [EM5[ec ^ (w & 1)] & V[w] for w in range(K)]
    om = [OM5[ec ^ (w & 1)] & V[w] for w in range(K)]
    EXT = [EXT_SIDE5] * (K - 1) + [(EXT_SIDE5 & V_last) | ROW_AT_ARR[(G_arr - 1) % 5]]
    EXT[0] = EXT[0] | ROW_AT[0]

    def sh_down(W_):
        out = [(W_[0] << U12) & V[0]]
        for w in range(1, K):
            out.append(((W_[w] << U12) | (W_[w - 1] >> U48)) & V[w])
        return out

    def sh_up(W_):
        out = []
        for w in range(K - 1):
            out.append((W_[w] >> U12) | ((W_[w + 1] & ROW0_MASK) << U48))
        out.append(W_[K - 1] >> U12)
        return out

    ra = sh_down(H_words)
    rb = sh_up(H_words)
    X = [None] * K
    I = [None] * K
    eq2 = [None] * K
    deg_le2 = [None] * K
    rig = [None] * K
    cb_src = [None] * K
    ca_src = [None] * K
    cl = [None] * K
    cr = [None] * K
    for w in range(K):
        rm = H_words[w]
        raw = ra[w]
        rbw = rb[w]
        lh = rm << U1
        rh = rm >> U1
        vac = (~rm) & V[w]
        s1 = raw ^ rbw
        k1 = raw & rbw
        s2 = lh ^ rh
        k2 = lh & rh
        ge2 = k1 | k2 | (s1 & s2)
        ge3 = (k1 & (lh | rh)) | (k2 & (raw | rbw))
        eq4 = k1 & k2
        eq2[w] = ((k1 & (~k2) & (~s2)) | (k2 & (~k1) & (~s1)) | (s1 & s2 & (~k1) & (~k2))) & V[w]
        X[w] = vac & ge2
        I[w] = rm & eq4
        deg_le2[w] = (~ge3) & V[w]
        rg = rm & ge3 & (~eq4)
        rig[w] = rg
        cb_src[w] = rg & (~raw)
        ca_src[w] = rg & (~rbw)
        cr[w] = ((rg & (~lh)) >> U1) & vac
        cl[w] = ((rg & (~rh)) << U1) & vac
    cb = sh_up(cb_src)
    ca = sh_down(ca_src)
    ge1_v = [None] * K
    ge2_v = [None] * K
    ge3_v = [None] * K
    be = np.zeros(N, dtype=np.int32)
    bo = np.zeros(N, dtype=np.int32)
    for w in range(K):
        a = ca[w]
        b = cb[w]
        c = cl[w]
        d = cr[w]
        s1 = a ^ b
        k1 = a & b
        s2 = c ^ d
        k2 = c & d
        ge1_v[w] = a | b | c | d
        ge2_v[w] = k1 | k2 | (s1 & s2)
        ge3_v[w] = (k1 & (c | d)) | (k2 & (a | b))
        eq4_v = k1 & k2
        be += np.bitwise_count(ge3_v[w] & om[w]).astype(np.int32) + np.bitwise_count(eq4_v & om[w]).astype(np.int32)
        bo += np.bitwise_count(ge3_v[w] & em[w]).astype(np.int32) + np.bitwise_count(eq4_v & em[w]).astype(np.int32)
    de = se - be
    do = so - bo
    alive = (de >= 0) & (do >= 0)
    if not np.any(alive):
        return None
    m_se = np.where(de == 0, MASK60, U0)
    m_so = np.where(do == 0, MASK60, U0)
    m_qe = np.where(qe == 0, MASK60, U0)
    m_qo = np.where(qo == 0, MASK60, U0)
    qs = [(ge2_v[w] & om[w] & m_se) | (ge2_v[w] & em[w] & m_so) for w in range(K)]
    sat = [(ge1_v[w] & om[w] & m_se) | (ge1_v[w] & em[w] & m_so) for w in range(K)]
    req = [qs[w] | (X[w] & em[w] & m_qe) | (X[w] & om[w] & m_qo) for w in range(K)]
    rt = [req[w] & eq2[w] for w in range(K)]
    rt_dn = sh_down(rt)
    rt_up = sh_up(rt)
    must = [None] * K
    for w in range(K):
        rm = H_words[w]
        a = rt_dn[w] & rm
        b = rt_up[w] & rm
        c = (rt[w] << U1) & rm
        d = (rt[w] >> U1) & rm
        alive &= ((a & b) | (c & d) | ((a ^ b) & (c ^ d))) == U0
        must[w] = a | b | c | d
    idx_al = np.nonzero(alive)[0]
    if len(idx_al) == 0:
        return None

    def sl_arr(arr, idx):
        return arr[idx] if isinstance(arr, np.ndarray) else arr

    V_a = [sl_arr(V[w], idx_al) for w in range(K)]
    em_a = [sl_arr(em[w], idx_al) for w in range(K)]
    om_a = [sl_arr(om[w], idx_al) for w in range(K)]
    EXT_a = [sl_arr(EXT[w], idx_al) for w in range(K)]

    def adjKa(W_):
        up_ = [((W_[w] >> U12) | ((W_[w + 1] & ROW0_MASK) << U48)) for w in range(K - 1)] + [W_[K - 1] >> U12]
        dn_ = [((W_[0] << U12) & V_a[0])] + [(((W_[w] << U12) | (W_[w - 1] >> U48)) & V_a[w]) for w in range(1, K)]
        return [(((W_[w] & NOT_C11_5) << U1) | ((W_[w] & NOT_C0_5) >> U1) | up_[w] | dn_[w]) & V_a[w] for w in range(K)]

    Ha = [H_words[w][idx_al] for w in range(K)]
    Xa = [X[w][idx_al] for w in range(K)]
    Ia = [I[w][idx_al] for w in range(K)]
    ax = adjKa(Xa)
    nxe = np.zeros(len(idx_al), dtype=np.int32)
    nxo = np.zeros(len(idx_al), dtype=np.int32)
    for w in range(K):
        nx = Ha[w] & (~Ia[w]) & (~ax[w])
        nxe += np.bitwise_count(nx & em_a[w]).astype(np.int32)
        nxo += np.bitwise_count(nx & om_a[w]).astype(np.int32)
    ok_nx = (be[idx_al] + np.maximum(0, nxe - 5) <= se[idx_al]) & (bo[idx_al] + np.maximum(0, nxo - 5) <= so[idx_al])
    if not np.any(ok_nx):
        return None
    if not np.all(ok_nx):
        s_nx = np.nonzero(ok_nx)[0]
        idx_al = idx_al[s_nx]
        V_a = [sl_arr(V[w], idx_al) for w in range(K)]
        em_a = [sl_arr(em[w], idx_al) for w in range(K)]
        om_a = [sl_arr(om[w], idx_al) for w in range(K)]
        EXT_a = [sl_arr(EXT[w], idx_al) for w in range(K)]
        Ha = [x[s_nx] for x in Ha]
        Xa = [x[s_nx] for x in Xa]
        Ia = [x[s_nx] for x in Ia]
        ax = [x[s_nx] for x in ax]

        def adjKa(W_):
            up_ = [((W_[w] >> U12) | ((W_[w + 1] & ROW0_MASK) << U48)) for w in range(K - 1)] + [W_[K - 1] >> U12]
            dn_ = [((W_[0] << U12) & V_a[0])] + [(((W_[w] << U12) | (W_[w - 1] >> U48)) & V_a[w]) for w in range(1, K)]
            return [(((W_[w] & NOT_C11_5) << U1) | ((W_[w] & NOT_C0_5) >> U1) | up_[w] | dn_[w]) & V_a[w] for w in range(K)]

    reqa = [req[w][idx_al] for w in range(K)]
    rta = [rt[w][idx_al] for w in range(K)]
    dla = [deg_le2[w][idx_al] for w in range(K)]
    mua = [must[w][idx_al] for w in range(K)]
    rga = [rig[w][idx_al] for w in range(K)]
    qsa = [qs[w][idx_al] for w in range(K)]
    sta = [sat[w][idx_al] for w in range(K)]
    mse_a = m_se[idx_al]
    mso_a = m_so[idx_al]
    ag3 = adjKa([ge3_v[w][idx_al] for w in range(K)])
    PL = [
        (((Ia[w] | (rga[w] & ag3[w])) & mse_a | (Ha[w] & (~mse_a))) & em_a[w]
         | ((Ia[w] | (rga[w] & ag3[w])) & mso_a | (Ha[w] & (~mso_a))) & om_a[w]) & (~mua[w])
        for w in range(K)
    ]
    fv = [((~Ha[w]) & (~reqa[w])) & V_a[w] for w in range(K)]
    afv = adjKa(fv)
    P = [(fv[w] & afv[w]) | (EXT_a[w] & fv[w]) for w in range(K)]
    SP = [P[w] & (~sta[w]) for w in range(K)]
    QF = [Xa[w] & (~qsa[w]) for w in range(K)]
    aq = ax
    aqf = adjKa(QF)
    ap = adjKa(P)
    asp = adjKa(SP)
    art = adjKa([Xa[w] & rta[w] for w in range(K)])
    BH = [Ha[w] & (~Ia[w]) for w in range(K)]
    FL = [BH[w] & ((dla[w] & aqf[w]) | ((~dla[w]) & aq[w])) & ((~mua[w]) | art[w]) for w in range(K)]
    PHP = [BH[w] & dla[w] & aqf[w] & asp[w] & ((~mua[w]) | art[w]) for w in range(K)]
    OP = [BH[w] & (~mua[w]) & ((dla[w] & asp[w]) | ((~dla[w]) & ap[w])) for w in range(K)]
    D12 = [None] * 12
    for rid, arr in enumerate((PL, PHP, FL, OP, Xa, P)):
        D12[rid * 2] = [arr[w] & em_a[w] for w in range(K)]
        D12[rid * 2 + 1] = [arr[w] & om_a[w] for w in range(K)]
    DOM = [D12[RP_ID[i]] for i in range(6, 100)]
    return idx_al, Ha, reqa, fv, P, DOM, D12, V_a, EXT_a


def full_stage1a(H_words, G_arr, ec, qe, qo, se, so):
    res = _build_full_geom_doms(H_words, G_arr, ec, qe, qo, se, so)
    if res is None:
        return np.empty(0, dtype=np.int32)
    idx_al, Ha, reqa, fv, P, DOM, D12, V_a, EXT_a = res
    K = len(H_words)
    Na = len(idx_al)

    if K == 2:
        F0 = [None] * 94
        F1 = [None] * 94
        F0[0], F1[0] = DOM[0][0], DOM[0][1]
        k = 0
        while k < 93:
            c0, c1 = F0[k], F1[k]
            dn = DOM[k + 1]
            if IS_P_ROLE[6 + k]:
                F0[k + 1] = (((c0 & NOT_C11_5) << U1) | ((c0 & NOT_C0_5) >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48)) & dn[0]
                F1[k + 1] = (((c1 & NOT_C11_5) << U1) | ((c1 & NOT_C0_5) >> U1) | (c1 << U12) | (c0 >> U48) | (c1 >> U12)) & dn[1]
            else:
                F0[k + 1] = ((c0 << U1) | (c0 >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48)) & dn[0]
                F1[k + 1] = ((c1 << U1) | (c1 >> U1) | (c1 << U12) | (c0 >> U48) | (c1 >> U12)) & dn[1]
            if k >= 2 and IS_P_ROLE[7 + k] and IS_P_ROLE[6 + k] and IS_P_ROLE[5 + k] and np.array_equal(F0[k + 1], F0[k - 1]) and np.array_equal(F1[k + 1], F1[k - 1]):
                e0, e1, o0, o1 = F0[k], F1[k], F0[k + 1], F1[k + 1]
                k += 1
                while k < 93 and IS_P_ROLE[7 + k]:
                    F0[k + 1] = e0
                    F1[k + 1] = e1
                    e0, e1, o0, o1 = o0, o1, e0, e1
                    k += 1
                continue
            k += 1
        fwd_ok = (F0[93] | F1[93]) != U0
        if not np.any(fwd_ok):
            return np.empty(0, dtype=np.int32)
        if not np.all(fwd_ok):
            fs = np.nonzero(fwd_ok)[0]
            if len(fs) * 5 < Na * 4:
                idx_al = idx_al[fs]
                Na = len(fs)
                Ha = [Ha[0][fs], Ha[1][fs]]
                reqa = [reqa[0][fs], reqa[1][fs]]
                D12s = [[x[fs] for x in d] for d in D12]
                DOM = [D12s[RP_ID[i]] for i in range(6, 100)]
                seen_f = {}
                for kk in range(94):
                    fid = id(F0[kk])
                    if fid not in seen_f:
                        seen_f[fid] = (F0[kk][fs], F1[kk][fs])
                    F0[kk], F1[kk] = seen_f[fid]
        b0, b1 = DOM[93][0], DOM[93][1]
        pb0 = pb1 = None
        covH0 = np.zeros(Na, dtype=np.uint64)
        covH1 = np.zeros(Na, dtype=np.uint64)
        covQ0 = np.zeros(Na, dtype=np.uint64)
        covQ1 = np.zeros(Na, dtype=np.uint64)
        sub_al = np.ones(Na, dtype=bool)
        k = 93
        while k >= 0:
            m0 = F0[k] & b0
            m1 = F1[k] & b1
            sub_al &= (m0 | m1) != U0
            i = 6 + k
            if IS_H_CHAR[i]:
                covH0 |= m0
                covH1 |= m1
            elif IS_Q_ROLE[i]:
                covQ0 |= m0
                covQ1 |= m1
            if k > 0:
                dn = DOM[k - 1]
                if IS_P_ROLE[i]:
                    nb0 = (((b0 & NOT_C11_5) << U1) | ((b0 & NOT_C0_5) >> U1) | (b0 << U12) | (b0 >> U12) | ((b1 & ROW0_MASK) << U48)) & dn[0]
                    nb1 = (((b1 & NOT_C11_5) << U1) | ((b1 & NOT_C0_5) >> U1) | (b1 << U12) | (b0 >> U48) | (b1 >> U12)) & dn[1]
                else:
                    nb0 = ((b0 << U1) | (b0 >> U1) | (b0 << U12) | (b0 >> U12) | ((b1 & ROW0_MASK) << U48)) & dn[0]
                    nb1 = ((b1 << U1) | (b1 >> U1) | (b1 << U12) | (b0 >> U48) | (b1 >> U12)) & dn[1]
                if k <= 91 and IS_P_ROLE[5 + k] and IS_P_ROLE[6 + k] and IS_P_ROLE[7 + k] and pb0 is not None and np.array_equal(nb0, pb0) and np.array_equal(nb1, pb1):
                    e0, e1, o0, o1 = b0, b1, nb0, nb1
                    k -= 1
                    while k > 0 and IS_P_ROLE[5 + k]:
                        sub_al &= ((F0[k] & o0) | (F1[k] & o1)) != U0
                        e0, e1, o0, o1 = o0, o1, e0, e1
                        k -= 1
                    b0, b1 = o0, o1
                    pb0 = pb1 = None
                    continue
                pb0, pb1 = b0, b1
                b0, b1 = nb0, nb1
            k -= 1
        sub_al &= ((Ha[0] & (~covH0)) == U0) & ((Ha[1] & (~covH1)) == U0) & ((reqa[0] & (~covQ0)) == U0) & ((reqa[1] & (~covQ1)) == U0)
        return idx_al[np.nonzero(sub_al)[0]]

    if K == 3:
        F0 = [None] * 94
        F1 = [None] * 94
        F2 = [None] * 94
        F0[0], F1[0], F2[0] = DOM[0][0], DOM[0][1], DOM[0][2]
        k = 0
        while k < 93:
            c0, c1, c2 = F0[k], F1[k], F2[k]
            dn = DOM[k + 1]
            if IS_P_ROLE[6 + k]:
                F0[k + 1] = (((c0 & NOT_C11_5) << U1) | ((c0 & NOT_C0_5) >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48)) & dn[0]
                F1[k + 1] = (((c1 & NOT_C11_5) << U1) | ((c1 & NOT_C0_5) >> U1) | (c1 << U12) | (c0 >> U48) | (c1 >> U12) | ((c2 & ROW0_MASK) << U48)) & dn[1]
                F2[k + 1] = (((c2 & NOT_C11_5) << U1) | ((c2 & NOT_C0_5) >> U1) | (c2 << U12) | (c1 >> U48) | (c2 >> U12)) & dn[2]
            else:
                F0[k + 1] = ((c0 << U1) | (c0 >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48)) & dn[0]
                F1[k + 1] = ((c1 << U1) | (c1 >> U1) | (c1 << U12) | (c0 >> U48) | (c1 >> U12) | ((c2 & ROW0_MASK) << U48)) & dn[1]
                F2[k + 1] = ((c2 << U1) | (c2 >> U1) | (c2 << U12) | (c1 >> U48) | (c2 >> U12)) & dn[2]
            if k >= 2 and IS_P_ROLE[7 + k] and IS_P_ROLE[6 + k] and IS_P_ROLE[5 + k] and np.array_equal(F0[k + 1], F0[k - 1]) and np.array_equal(F1[k + 1], F1[k - 1]) and np.array_equal(F2[k + 1], F2[k - 1]):
                e0, e1, e2, o0, o1, o2 = F0[k], F1[k], F2[k], F0[k + 1], F1[k + 1], F2[k + 1]
                k += 1
                while k < 93 and IS_P_ROLE[7 + k]:
                    F0[k + 1] = e0
                    F1[k + 1] = e1
                    F2[k + 1] = e2
                    e0, e1, e2, o0, o1, o2 = o0, o1, o2, e0, e1, e2
                    k += 1
                continue
            k += 1
        fwd_ok = (F0[93] | F1[93] | F2[93]) != U0
        if not np.any(fwd_ok):
            return np.empty(0, dtype=np.int32)
        if not np.all(fwd_ok):
            fs = np.nonzero(fwd_ok)[0]
            if len(fs) * 5 < Na * 4:
                idx_al = idx_al[fs]
                Na = len(fs)
                Ha = [Ha[0][fs], Ha[1][fs], Ha[2][fs]]
                reqa = [reqa[0][fs], reqa[1][fs], reqa[2][fs]]
                D12s = [[x[fs] for x in d] for d in D12]
                DOM = [D12s[RP_ID[i]] for i in range(6, 100)]
                seen_f = {}
                for kk in range(94):
                    fid = id(F0[kk])
                    if fid not in seen_f:
                        seen_f[fid] = (F0[kk][fs], F1[kk][fs], F2[kk][fs])
                    F0[kk], F1[kk], F2[kk] = seen_f[fid]
        b0, b1, b2 = DOM[93][0], DOM[93][1], DOM[93][2]
        pb0 = pb1 = pb2 = None
        covH0 = np.zeros(Na, dtype=np.uint64)
        covH1 = np.zeros(Na, dtype=np.uint64)
        covH2 = np.zeros(Na, dtype=np.uint64)
        covQ0 = np.zeros(Na, dtype=np.uint64)
        covQ1 = np.zeros(Na, dtype=np.uint64)
        covQ2 = np.zeros(Na, dtype=np.uint64)
        sub_al = np.ones(Na, dtype=bool)
        k = 93
        while k >= 0:
            m0 = F0[k] & b0
            m1 = F1[k] & b1
            m2 = F2[k] & b2
            sub_al &= (m0 | m1 | m2) != U0
            i = 6 + k
            if IS_H_CHAR[i]:
                covH0 |= m0
                covH1 |= m1
                covH2 |= m2
            elif IS_Q_ROLE[i]:
                covQ0 |= m0
                covQ1 |= m1
                covQ2 |= m2
            if k > 0:
                dn = DOM[k - 1]
                if IS_P_ROLE[i]:
                    nb0 = (((b0 & NOT_C11_5) << U1) | ((b0 & NOT_C0_5) >> U1) | (b0 << U12) | (b0 >> U12) | ((b1 & ROW0_MASK) << U48)) & dn[0]
                    nb1 = (((b1 & NOT_C11_5) << U1) | ((b1 & NOT_C0_5) >> U1) | (b1 << U12) | (b0 >> U48) | (b1 >> U12) | ((b2 & ROW0_MASK) << U48)) & dn[1]
                    nb2 = (((b2 & NOT_C11_5) << U1) | ((b2 & NOT_C0_5) >> U1) | (b2 << U12) | (b1 >> U48) | (b2 >> U12)) & dn[2]
                else:
                    nb0 = ((b0 << U1) | (b0 >> U1) | (b0 << U12) | (b0 >> U12) | ((b1 & ROW0_MASK) << U48)) & dn[0]
                    nb1 = ((b1 << U1) | (b1 >> U1) | (b1 << U12) | (b0 >> U48) | (b1 >> U12) | ((b2 & ROW0_MASK) << U48)) & dn[1]
                    nb2 = ((b2 << U1) | (b2 >> U1) | (b2 << U12) | (b1 >> U48) | (b2 >> U12)) & dn[2]
                if k <= 91 and IS_P_ROLE[5 + k] and IS_P_ROLE[6 + k] and IS_P_ROLE[7 + k] and pb0 is not None and np.array_equal(nb0, pb0) and np.array_equal(nb1, pb1) and np.array_equal(nb2, pb2):
                    e0, e1, e2, o0, o1, o2 = b0, b1, b2, nb0, nb1, nb2
                    k -= 1
                    while k > 0 and IS_P_ROLE[5 + k]:
                        sub_al &= ((F0[k] & o0) | (F1[k] & o1) | (F2[k] & o2)) != U0
                        e0, e1, e2, o0, o1, o2 = o0, o1, o2, e0, e1, e2
                        k -= 1
                    b0, b1, b2 = o0, o1, o2
                    pb0 = pb1 = pb2 = None
                    continue
                pb0, pb1, pb2 = b0, b1, b2
                b0, b1, b2 = nb0, nb1, nb2
            k -= 1
        sub_al &= (
            ((Ha[0] & (~covH0)) == U0) & ((Ha[1] & (~covH1)) == U0) & ((Ha[2] & (~covH2)) == U0)
            & ((reqa[0] & (~covQ0)) == U0) & ((reqa[1] & (~covQ1)) == U0) & ((reqa[2] & (~covQ2)) == U0)
        )
        return idx_al[np.nonzero(sub_al)[0]]

    def adjKa(W_):
        up_ = [((W_[w] >> U12) | ((W_[w + 1] & ROW0_MASK) << U48)) for w in range(K - 1)] + [W_[K - 1] >> U12]
        dn_ = [((W_[0] << U12) & V_a[0])] + [(((W_[w] << U12) | (W_[w - 1] >> U48)) & V_a[w]) for w in range(1, K)]
        return [(((W_[w] & NOT_C11_5) << U1) | ((W_[w] & NOT_C0_5) >> U1) | up_[w] | dn_[w]) & V_a[w] for w in range(K)]

    F_ = [None] * 94
    F_[0] = DOM[0]
    for k in range(93):
        ac = adjKa(F_[k])
        F_[k + 1] = [ac[w] & DOM[k + 1][w] for w in range(K)]
    bcur = DOM[93]
    covH = [np.zeros(Na, dtype=np.uint64) for _ in range(K)]
    covQ = [np.zeros(Na, dtype=np.uint64) for _ in range(K)]
    sub_al = np.ones(Na, dtype=bool)
    for k in range(93, -1, -1):
        mk = [F_[k][w] & bcur[w] for w in range(K)]
        nz = np.zeros(Na, dtype=bool)
        for w in range(K):
            nz |= mk[w] != U0
        sub_al &= nz
        i = 6 + k
        if IS_H_CHAR[i]:
            for w in range(K):
                covH[w] |= mk[w]
        elif IS_Q_ROLE[i]:
            for w in range(K):
                covQ[w] |= mk[w]
        if k > 0:
            ab = adjKa(bcur)
            bcur = [ab[w] & DOM[k - 1][w] for w in range(K)]
    for w in range(K):
        sub_al &= ((Ha[w] & (~covH[w])) == U0) & ((reqa[w] & (~covQ[w])) == U0)
    return idx_al[np.nonzero(sub_al)[0]]


def full_stage1b_and_2(H_words, G_arr, ec, qe, qo, se, so, n_4dir=3):
    res = _build_full_geom_doms(H_words, G_arr, ec, qe, qo, se, so)
    if res is None:
        return np.empty(0, dtype=np.int32), None
    idx_s, Hs, Reqs, fvs, Ps, Ds, D12, V_s, EXT_s = res
    Ds = [list(d) for d in Ds]
    K = len(H_words)
    Ns = len(idx_s)

    def sl_v(arr, idx):
        return arr[idx] if isinstance(arr, np.ndarray) else arr

    def make_adj(V_):
        def adj(W_):
            up_ = [((W_[w] >> U12) | ((W_[w + 1] & ROW0_MASK) << U48)) for w in range(K - 1)] + [W_[K - 1] >> U12]
            dn_ = [((W_[0] << U12) & V_[0])] + [(((W_[w] << U12) | (W_[w - 1] >> U48)) & V_[w]) for w in range(1, K)]
            return [(((W_[w] & NOT_C11_5) << U1) | ((W_[w] & NOT_C0_5) >> U1) | up_[w] | dn_[w]) & V_[w] for w in range(K)]
        return adj

    adj_cur = make_adj(V_s)
    ec_w = [EXT_s[w] & fvs[w] for w in range(K)]
    for _ in range(10):
        ae = adj_cur(ec_w)
        nxt_ec = [(ec_w[w] | ae[w]) & fvs[w] for w in range(K)]
        if all(np.array_equal(nxt_ec[w], ec_w[w]) for w in range(K)):
            break
        ec_w = nxt_ec
    pock_sz = np.zeros(Ns, dtype=np.int32)
    for w in range(K):
        pock_sz += np.bitwise_count(fvs[w] & (~ec_w[w])).astype(np.int32)
    if np.any(pock_sz > 0):
        p_ext = [Ps[w] & ec_w[w] for w in range(K)]
        a_pext = adj_cur(p_ext)
        for i in range(6, 100):
            if IS_P_ROLE[i]:
                must_ext = (pock_sz > 0) & (pock_sz < P_RUN_LEN[i])
                if np.any(must_ext):
                    for w in range(K):
                        Ds[i - 6][w] = np.where(must_ext, Ds[i - 6][w] & p_ext[w], Ds[i - 6][w])
        must_ext6 = (pock_sz > 0) & (pock_sz < 6)
        if np.any(must_ext6):
            for w in range(K):
                Ds[0][w] = np.where(must_ext6, Ds[0][w] & a_pext[w], Ds[0][w])

    def filter_all(s_ok, M_dom, Hs_, Reqs_, idx_s_, V_, EXT_):
        return (
            [[x[s_ok] for x in mk] for mk in M_dom],
            [x[s_ok] for x in Hs_], [x[s_ok] for x in Reqs_], idx_s_[s_ok],
            [sl_v(V_[w], s_ok) for w in range(K)], [sl_v(EXT_[w], s_ok) for w in range(K)],
        )

    def check_chs(M_dom, Hs_, Reqs_, idx_s_, V_, EXT_, do_singles=True):
        Ns_ = len(idx_s_)
        ok_s = np.ones(Ns_, dtype=bool)
        for grp, need in CARD_GROUPS:
            u_g = [np.zeros(Ns_, dtype=np.uint64) for _ in range(K)]
            for idx_b in grp:
                mk = M_dom[idx_b - 6]
                for w in range(K):
                    u_g[w] |= mk[w]
            cnt = np.zeros(Ns_, dtype=np.int32)
            for w in range(K):
                cnt += np.bitwise_count(u_g[w]).astype(np.int32)
            ok_s &= cnt >= need
        for qlist in (Q_EVEN, Q_ODD):
            Kq = len(qlist)
            nS = 1 << Kq
            unions = [[np.zeros(Ns_, dtype=np.uint64) for _ in range(K)] for _ in range(nS)]
            for s in range(1, nS):
                lsb = s & -s
                bit = lsb.bit_length() - 1
                prev = s ^ lsb
                dmq = M_dom[qlist[bit] - 6]
                cnt = np.zeros(Ns_, dtype=np.int32)
                for w in range(K):
                    uw = unions[prev][w] | dmq[w]
                    unions[s][w] = uw
                    cnt += np.bitwise_count(uw).astype(np.int32)
                ok_s &= cnt >= bin(s).count("1")
        if not np.any(ok_s):
            return None
        if not np.all(ok_s):
            M_dom, Hs_, Reqs_, idx_s_, V_, EXT_ = filter_all(np.nonzero(ok_s)[0], M_dom, Hs_, Reqs_, idx_s_, V_, EXT_)
            Ns_ = len(idx_s_)
        if not do_singles:
            return M_dom, Hs_, Reqs_, idx_s_, V_, EXT_
        onceH = [np.zeros(Ns_, dtype=np.uint64) for _ in range(K)]
        twiceH = [np.zeros(Ns_, dtype=np.uint64) for _ in range(K)]
        for i in H_ONLY_IDX:
            mk = M_dom[i - 6]
            for w in range(K):
                twiceH[w] |= onceH[w] & mk[w]
                onceH[w] |= mk[w]
        uniqH = [onceH[w] & (~twiceH[w]) & Hs_[w] for w in range(K)]
        onceQ = [np.zeros(Ns_, dtype=np.uint64) for _ in range(K)]
        twiceQ = [np.zeros(Ns_, dtype=np.uint64) for _ in range(K)]
        for i in Q_ONLY_IDX:
            mk = M_dom[i - 6]
            for w in range(K):
                twiceQ[w] |= onceQ[w] & mk[w]
                onceQ[w] |= mk[w]
        uniqQ = [onceQ[w] & (~twiceQ[w]) & Reqs_[w] for w in range(K)]
        ok_p = np.ones(Ns_, dtype=bool)
        for i in H_ONLY_IDX:
            mk = M_dom[i - 6]
            hit = [mk[w] & uniqH[w] for w in range(K)]
            cnt = np.zeros(Ns_, dtype=np.int32)
            for w in range(K):
                cnt += np.bitwise_count(hit[w]).astype(np.int32)
            ok_p &= cnt <= 1
            pin = cnt == 1
            if np.any(pin):
                for w in range(K):
                    mk[w] = np.where(pin, hit[w], mk[w])
        for i in Q_ONLY_IDX:
            mk = M_dom[i - 6]
            hit = [mk[w] & uniqQ[w] for w in range(K)]
            cnt = np.zeros(Ns_, dtype=np.int32)
            for w in range(K):
                cnt += np.bitwise_count(hit[w]).astype(np.int32)
            ok_p &= cnt <= 1
            pin = cnt == 1
            if np.any(pin):
                for w in range(K):
                    mk[w] = np.where(pin, hit[w], mk[w])
        claimed = [np.zeros(Ns_, dtype=np.uint64) for _ in range(K)]
        is_single = {}
        for i in HQ_IDX:
            mk = M_dom[i - 6]
            cnt = np.zeros(Ns_, dtype=np.int32)
            for w in range(K):
                cnt += np.bitwise_count(mk[w]).astype(np.int32)
            sng = cnt == 1
            is_single[i] = sng
            if np.any(sng):
                for w in range(K):
                    sw = np.where(sng, mk[w], U0)
                    ok_p &= (claimed[w] & sw) == U0
                    claimed[w] |= sw
        for k in range(94):
            i = 6 + k
            mk = M_dom[k]
            if i in is_single:
                sng = is_single[i]
                for w in range(K):
                    mk[w] = np.where(sng, mk[w], mk[w] & (~claimed[w]))
            else:
                for w in range(K):
                    mk[w] = mk[w] & (~claimed[w])
        if not np.any(ok_p):
            return None
        if not np.all(ok_p):
            M_dom, Hs_, Reqs_, idx_s_, V_, EXT_ = filter_all(np.nonzero(ok_p)[0], M_dom, Hs_, Reqs_, idx_s_, V_, EXT_)
        return M_dom, Hs_, Reqs_, idx_s_, V_, EXT_

    def step1_k(c, dn, is_p):
        if K == 2:
            c0, c1 = c
            if is_p:
                return [
                    (((c0 & NOT_C11_5) << U1) | ((c0 & NOT_C0_5) >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48)) & dn[0],
                    (((c1 & NOT_C11_5) << U1) | ((c1 & NOT_C0_5) >> U1) | (c1 << U12) | (c0 >> U48) | (c1 >> U12)) & dn[1],
                ]
            return [
                ((c0 << U1) | (c0 >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48)) & dn[0],
                ((c1 << U1) | (c1 >> U1) | (c1 << U12) | (c0 >> U48) | (c1 >> U12)) & dn[1],
            ]
        if K == 3:
            c0, c1, c2 = c
            if is_p:
                return [
                    (((c0 & NOT_C11_5) << U1) | ((c0 & NOT_C0_5) >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48)) & dn[0],
                    (((c1 & NOT_C11_5) << U1) | ((c1 & NOT_C0_5) >> U1) | (c1 << U12) | (c0 >> U48) | (c1 >> U12) | ((c2 & ROW0_MASK) << U48)) & dn[1],
                    (((c2 & NOT_C11_5) << U1) | ((c2 & NOT_C0_5) >> U1) | (c2 << U12) | (c1 >> U48) | (c2 >> U12)) & dn[2],
                ]
            return [
                ((c0 << U1) | (c0 >> U1) | (c0 << U12) | (c0 >> U12) | ((c1 & ROW0_MASK) << U48)) & dn[0],
                ((c1 << U1) | (c1 >> U1) | (c1 << U12) | (c0 >> U48) | (c1 >> U12) | ((c2 & ROW0_MASK) << U48)) & dn[1],
                ((c2 << U1) | (c2 >> U1) | (c2 << U12) | (c1 >> U48) | (c2 >> U12)) & dn[2],
            ]
        ac = adj_cur(c)
        return [ac[w] & dn[w] for w in range(K)]

    F_ = [None] * 94
    F_[0] = Ds[0]
    for k in range(93):
        F_[k + 1] = step1_k(F_[k], Ds[k + 1], IS_P_ROLE[6 + k])
    bcur = Ds[93]
    covH = [np.zeros(Ns, dtype=np.uint64) for _ in range(K)]
    covQ = [np.zeros(Ns, dtype=np.uint64) for _ in range(K)]
    ok_s = np.ones(Ns, dtype=bool)
    M_dom = [None] * 94
    for k in range(93, -1, -1):
        mk = [F_[k][w] & bcur[w] for w in range(K)]
        M_dom[k] = mk
        nz = (
            (mk[0] | mk[1]) != U0
            if K == 2
            else ((mk[0] | mk[1] | mk[2]) != U0 if K == 3 else np.any([mk[w] != U0 for w in range(K)], axis=0))
        )
        ok_s &= nz
        i = 6 + k
        if IS_H_CHAR[i]:
            for w in range(K):
                covH[w] |= mk[w]
        elif IS_Q_ROLE[i]:
            for w in range(K):
                covQ[w] |= mk[w]
        if k > 0:
            bcur = step1_k(bcur, Ds[k - 1], IS_P_ROLE[i])
    for w in range(K):
        ok_s &= ((Hs[w] & (~covH[w])) == U0) & ((Reqs[w] & (~covQ[w])) == U0)
    if not np.any(ok_s):
        return np.empty(0, dtype=np.int32), None
    if not np.all(ok_s):
        M_dom, Hs, Reqs, idx_s, V_s, EXT_s = filter_all(np.nonzero(ok_s)[0], M_dom, Hs, Reqs, idx_s, V_s, EXT_s)
    r = check_chs(M_dom, Hs, Reqs, idx_s, V_s, EXT_s, do_singles=True)
    if r is None:
        return np.empty(0, dtype=np.int32), None
    Ds, Hs, Reqs, idx_s, V_s, EXT_s = r
    Ns = len(idx_s)

    for it in range(n_4dir):
        if K == 2:
            E0, E1 = EXT_s[0], EXT_s[1]

            def step4(u, d, l, r_, dn, is_p):
                u0, u1 = u
                d0, d1 = d
                l0, l1 = l
                r0, r1 = r_
                dn0, dn1 = dn
                if is_p:
                    ea0 = (u0 | d0 | l0 | r0) & E0
                    ea1 = (u1 | d1 | l1 | r1) & E1
                    fu0 = u0 | l0 | r0 | ea0
                    fd0 = d0 | l0 | r0 | ea0
                    fl0 = u0 | d0 | l0 | ea0
                    fr0 = u0 | d0 | r0 | ea0
                    fu1 = u1 | l1 | r1 | ea1
                    fd1 = d1 | l1 | r1 | ea1
                    fl1 = u1 | d1 | l1 | ea1
                    fr1 = u1 | d1 | r1 | ea1
                    return (
                        [((fu0 >> U12) | ((fu1 & ROW0_MASK) << U48)) & dn0, (fu1 >> U12) & dn1],
                        [(fd0 << U12) & dn0, ((fd1 << U12) | (fd0 >> U48)) & dn1],
                        [((fl0 & NOT_C0_5) >> U1) & dn0, ((fl1 & NOT_C0_5) >> U1) & dn1],
                        [((fr0 & NOT_C11_5) << U1) & dn0, ((fr1 & NOT_C11_5) << U1) & dn1],
                    )
                fu0 = u0 | l0 | r0
                fd0 = d0 | l0 | r0
                fl0 = u0 | d0 | l0
                fr0 = u0 | d0 | r0
                fu1 = u1 | l1 | r1
                fd1 = d1 | l1 | r1
                fl1 = u1 | d1 | l1
                fr1 = u1 | d1 | r1
                return (
                    [((fu0 >> U12) | ((fu1 & ROW0_MASK) << U48)) & dn0, (fu1 >> U12) & dn1],
                    [(fd0 << U12) & dn0, ((fd1 << U12) | (fd0 >> U48)) & dn1],
                    [(fl0 >> U1) & dn0, (fl1 >> U1) & dn1],
                    [(fr0 << U1) & dn0, (fr1 << U1) & dn1],
                )
        elif K == 3:
            E0, E1, E2 = EXT_s[0], EXT_s[1], EXT_s[2]

            def step4(u, d, l, r_, dn, is_p):
                u0, u1, u2 = u
                d0, d1, d2 = d
                l0, l1, l2 = l
                r0, r1, r2 = r_
                dn0, dn1, dn2 = dn
                if is_p:
                    ea0 = (u0 | d0 | l0 | r0) & E0
                    ea1 = (u1 | d1 | l1 | r1) & E1
                    ea2 = (u2 | d2 | l2 | r2) & E2
                    fu0 = u0 | l0 | r0 | ea0
                    fd0 = d0 | l0 | r0 | ea0
                    fl0 = u0 | d0 | l0 | ea0
                    fr0 = u0 | d0 | r0 | ea0
                    fu1 = u1 | l1 | r1 | ea1
                    fd1 = d1 | l1 | r1 | ea1
                    fl1 = u1 | d1 | l1 | ea1
                    fr1 = u1 | d1 | r1 | ea1
                    fu2 = u2 | l2 | r2 | ea2
                    fd2 = d2 | l2 | r2 | ea2
                    fl2 = u2 | d2 | l2 | ea2
                    fr2 = u2 | d2 | r2 | ea2
                    return (
                        [((fu0 >> U12) | ((fu1 & ROW0_MASK) << U48)) & dn0, ((fu1 >> U12) | ((fu2 & ROW0_MASK) << U48)) & dn1, (fu2 >> U12) & dn2],
                        [(fd0 << U12) & dn0, ((fd1 << U12) | (fd0 >> U48)) & dn1, ((fd2 << U12) | (fd1 >> U48)) & dn2],
                        [((fl0 & NOT_C0_5) >> U1) & dn0, ((fl1 & NOT_C0_5) >> U1) & dn1, ((fl2 & NOT_C0_5) >> U1) & dn2],
                        [((fr0 & NOT_C11_5) << U1) & dn0, ((fr1 & NOT_C11_5) << U1) & dn1, ((fr2 & NOT_C11_5) << U1) & dn2],
                    )
                fu0 = u0 | l0 | r0
                fd0 = d0 | l0 | r0
                fl0 = u0 | d0 | l0
                fr0 = u0 | d0 | r0
                fu1 = u1 | l1 | r1
                fd1 = d1 | l1 | r1
                fl1 = u1 | d1 | l1
                fr1 = u1 | d1 | r1
                fu2 = u2 | l2 | r2
                fd2 = d2 | l2 | r2
                fl2 = u2 | d2 | l2
                fr2 = u2 | d2 | r2
                return (
                    [((fu0 >> U12) | ((fu1 & ROW0_MASK) << U48)) & dn0, ((fu1 >> U12) | ((fu2 & ROW0_MASK) << U48)) & dn1, (fu2 >> U12) & dn2],
                    [(fd0 << U12) & dn0, ((fd1 << U12) | (fd0 >> U48)) & dn1, ((fd2 << U12) | (fd1 >> U48)) & dn2],
                    [(fl0 >> U1) & dn0, (fl1 >> U1) & dn1, (fl2 >> U1) & dn2],
                    [(fr0 << U1) & dn0, (fr1 << U1) & dn1, (fr2 << U1) & dn2],
                )
        else:
            def step4(u, d, l, r_, dn, is_p):
                if is_p:
                    ea = [(u[w] | d[w] | l[w] | r_[w]) & EXT_s[w] for w in range(K)]
                    fu = [u[w] | l[w] | r_[w] | ea[w] for w in range(K)]
                    fd = [d[w] | l[w] | r_[w] | ea[w] for w in range(K)]
                    fl = [u[w] | d[w] | l[w] | ea[w] for w in range(K)]
                    fr = [u[w] | d[w] | r_[w] | ea[w] for w in range(K)]
                else:
                    fu = [u[w] | l[w] | r_[w] for w in range(K)]
                    fd = [d[w] | l[w] | r_[w] for w in range(K)]
                    fl = [u[w] | d[w] | l[w] for w in range(K)]
                    fr = [u[w] | d[w] | r_[w] for w in range(K)]
                su = [((fu[w] >> U12) | ((fu[w + 1] & ROW0_MASK) << U48)) for w in range(K - 1)] + [fu[K - 1] >> U12]
                sd = [((fd[0] << U12) & V_s[0])] + [(((fd[w] << U12) | (fd[w - 1] >> U48)) & V_s[w]) for w in range(1, K)]
                return (
                    [su[w] & dn[w] for w in range(K)],
                    [sd[w] & dn[w] for w in range(K)],
                    [((fl[w] & NOT_C0_5) >> U1) & dn[w] for w in range(K)],
                    [((fr[w] & NOT_C11_5) << U1) & dn[w] for w in range(K)],
                )

        F = [None] * 94
        d0 = Ds[0]
        F[0] = (d0, d0, d0, d0)
        for k in range(93):
            F[k + 1] = step4(*F[k], Ds[k + 1], IS_P_ROLE[6 + k])
        bu = bd = bl = br = Ds[93]
        covH = [np.zeros(Ns, dtype=np.uint64) for _ in range(K)]
        covQ = [np.zeros(Ns, dtype=np.uint64) for _ in range(K)]
        ok_s = np.ones(Ns, dtype=bool)
        M_dom = [None] * 94
        for k in range(93, -1, -1):
            fu, fd, fl, fr = F[k]
            i = 6 + k
            if IS_P_ROLE[i]:
                mk = [(fu[w] | fd[w] | fl[w] | fr[w]) & (bu[w] | bd[w] | bl[w] | br[w]) for w in range(K)]
            else:
                mk = [
                    (fu[w] & (bd[w] | bl[w] | br[w]))
                    | (fd[w] & (bu[w] | bl[w] | br[w]))
                    | (fl[w] & (bu[w] | bd[w] | br[w]))
                    | (fr[w] & (bu[w] | bd[w] | bl[w]))
                    for w in range(K)
                ]
            M_dom[k] = mk
            nz = (
                (mk[0] | mk[1]) != U0
                if K == 2
                else ((mk[0] | mk[1] | mk[2]) != U0 if K == 3 else np.any([mk[w] != U0 for w in range(K)], axis=0))
            )
            ok_s &= nz
            if IS_H_CHAR[i]:
                for w in range(K):
                    covH[w] |= mk[w]
            elif IS_Q_ROLE[i]:
                for w in range(K):
                    covQ[w] |= mk[w]
            if k > 0:
                bu, bd, bl, br = step4(bu, bd, bl, br, Ds[k - 1], IS_P_ROLE[i])
        for w in range(K):
            ok_s &= ((Hs[w] & (~covH[w])) == U0) & ((Reqs[w] & (~covQ[w])) == U0)
        if not np.any(ok_s):
            return np.empty(0, dtype=np.int32), None
        if not np.all(ok_s):
            M_dom, Hs, Reqs, idx_s, V_s, EXT_s = filter_all(np.nonzero(ok_s)[0], M_dom, Hs, Reqs, idx_s, V_s, EXT_s)
        r = check_chs(M_dom, Hs, Reqs, idx_s, V_s, EXT_s, do_singles=(it < n_4dir - 1))
        if r is None:
            return np.empty(0, dtype=np.int32), None
        Ds, Hs, Reqs, idx_s, V_s, EXT_s = r
        Ns = len(idx_s)
    return idx_s, Ds


def solve_saw(H_rows, ec, qe, qo, se, so, m_dom_u64, node_limit=500000):
    """Exact interleaved Q-anchored & H-run SAW backtracker with fused bitwise pruning."""
    L = len(H_rows)
    W_G = 14
    G = L + 4
    M_ = (1 << W_G) - 1
    E = sum(1 << c for c in range(0, W_G, 2))
    O = sum(1 << c for c in range(1, W_G, 2))
    H = [0, 0] + [(r << 2) for r in H_rows] + [0, 0]
    em = [E if ((r & 1) == ec) else O for r in range(G)]
    om = [O if ((r & 1) == ec) else E for r in range(G)]
    X = [0] * G
    I = [0] * G
    ca = [0] * G
    cb = [0] * G
    cl = [0] * G
    cr = [0] * G
    for r in range(2, L + 2):
        rm = H[r]
        ra = H[r - 1]
        rb = H[r + 1]
        lh = (rm << 1) & M_
        rh = rm >> 1
        vac = (~rm) & M_
        s1 = ra ^ rb
        k1 = ra & rb
        s2 = lh ^ rh
        k2 = lh & rh
        ge2 = k1 | k2 | (s1 & s2)
        ge3 = (k1 & (lh | rh)) | (k2 & (ra | rb))
        eq4 = k1 & k2
        X[r] = vac & ge2
        I[r] = rm & eq4
        rig = rm & ge3 & (~eq4)
        cb[r - 1] = rig & (~ra)
        ca[r + 1] = rig & (~rb)
        cr[r] = ((rig & (~lh)) >> 1) & vac
        cl[r] = (((rig & (~rh)) << 1) & M_) & vac
    be = 0
    bo = 0
    ge2_v = [0] * G
    for r in range(1, L + 3):
        a, b, c, d = ca[r], cb[r], cl[r], cr[r]
        s1 = a ^ b
        k1 = a & b
        s2 = c ^ d
        k2 = c & d
        ge2_v[r] = k1 | k2 | (s1 & s2)
        ge3_v = (k1 & (c | d)) | (k2 & (a | b))
        eq4_v = k1 & k2
        be += (ge3_v & om[r]).bit_count() + (eq4_v & om[r]).bit_count()
        bo += (ge3_v & em[r]).bit_count() + (eq4_v & em[r]).bit_count()
    de = se - be
    do = so - bo
    if de < 0 or do < 0:
        return False, 0
    m_se = M_ if de == 0 else 0
    m_so = M_ if do == 0 else 0
    m_qe = M_ if qe == 0 else 0
    m_qo = M_ if qo == 0 else 0
    qs = [(ge2_v[r] & om[r] & m_se) | (ge2_v[r] & em[r] & m_so) for r in range(G)]
    req = [qs[r] | (X[r] & em[r] & m_qe) | (X[r] & om[r] & m_qo) for r in range(G)]
    H_MASK = 0
    REQ_MASK = 0
    I_EVEN_MASK = 0
    I_ODD_MASK = 0
    EXT_MASK = 0
    for r in range(G):
        H_MASK |= H[r] << (W_G * r)
        REQ_MASK |= req[r] << (W_G * r)
        I_EVEN_MASK |= (I[r] & em[r]) << (W_G * r)
        I_ODD_MASK |= (I[r] & om[r]) << (W_G * r)
        if r == 0 or r == G - 1:
            EXT_MASK |= M_ << (W_G * r)
        else:
            EXT_MASK |= (1 | (1 << (W_G - 1))) << (W_G * r)
    I_MASK = I_EVEN_MASK | I_ODD_MASK
    FULL_GRID = (1 << (W_G * G)) - 1
    P_MASK = (~H_MASK) & (~REQ_MASK) & FULL_GRID
    flat_dom = {}
    G_u64 = L + 2
    for i in HQ_IDX:
        words_i = m_dom_u64[i - 6]
        v = 0
        for br in range(G_u64):
            row12 = (int(words_i[br // 5]) >> (12 * (br % 5))) & 0xFFF
            if row12:
                v |= (row12 << 1) << (W_G * (br + 1))
        flat_dom[i] = v
    NOT_C0 = 0
    NOT_CL = 0
    for r in range(G):
        NOT_C0 |= (M_ ^ 1) << (W_G * r)
        NOT_CL |= (M_ ^ (1 << (W_G - 1))) << (W_G * r)

    def dilate(m):
        return ((m & NOT_CL) << 1) | ((m & NOT_C0) >> 1) | ((m << W_G) & FULL_GRID) | (m >> W_G)

    NBR = [dilate(1 << p) for p in range(W_G * G)]

    def gap_reach_exact(pos_src, gap_len, target_dom, free_p):
        m0 = NBR[pos_src] & free_p
        if not m0:
            return 0
        m = m0
        for _ in range(gap_len - 1):
            m = dilate(m) & free_p
            if not m:
                return 0
        out = dilate(m) & target_dom
        if not out or gap_len <= 2:
            return out
        comp = m0
        while True:
            if comp & EXT_MASK:
                return out
            nxt_c = (comp | dilate(comp)) & free_p
            if nxt_c == comp:
                break
            comp = nxt_c
            if comp.bit_count() >= gap_len:
                return out
        return out if comp.bit_count() >= gap_len else 0

    def check_p05(pos6, free_p):
        comp = NBR[pos6] & free_p
        if not comp:
            return False
        while True:
            if comp & EXT_MASK:
                return True
            nxt_c = (comp | dilate(comp)) & free_p
            if nxt_c == comp:
                return comp.bit_count() >= 6
            comp = nxt_c
            if comp.bit_count() >= 6:
                return True

    def bridge_reach_table(qa, qb, h_seq):
        tbl = {}
        m = flat_dom[qa]
        while m:
            lsb = m & -m
            pa = lsb.bit_length() - 1
            m ^= lsb
            cur = NBR[pa] & flat_dom[h_seq[0]]
            for hi in h_seq[1:]:
                if not cur:
                    break
                cur = dilate(cur) & flat_dom[hi]
            tbl[pa] = (dilate(cur) & flat_dom[qb]) if cur else 0
        return tbl

    BR_54_57 = bridge_reach_table(54, 57, [55, 56])
    BR_54_43 = bridge_reach_table(54, 43, list(range(53, 43, -1)))
    BR_43_37 = bridge_reach_table(43, 37, list(range(42, 37, -1)))
    BR_18_24 = bridge_reach_table(18, 24, list(range(19, 24)))

    FD_R8 = [flat_dom[i] for i in range(44, 54)]
    FD_R3 = [flat_dom[i] for i in range(19, 24)]

    def check_bridge_live(qa_p, qb_p, fd_seq, unvis):
        cur = NBR[qa_p] & fd_seq[0] & unvis
        if not cur:
            return False
        for dm in fd_seq[1:]:
            cur = ((cur << 1) | (cur >> 1) | (cur << W_G) | (cur >> W_G)) & dm & unvis
            if not cur:
                return False
        return (cur & NBR[qb_p]) != 0

    NP = len(PLAN_TINY_FIRST)
    rem_h = [0] * (NP + 1)
    rem_q = [0] * (NP + 1)
    rem_php = [0] * (NP + 1)
    rem_np = [0] * (NP + 1)
    rem_php_c = [0] * (NP + 1)
    rem_np_c = [0] * (NP + 1)
    for idx in range(NP - 1, -1, -1):
        kind, val = PLAN_TINY_FIRST[idx]
        bh = bq = bphp = bnp = cphp = cnp = 0
        if kind == "Q":
            bq = flat_dom[val]
        else:
            h_seq, _, _ = H_RUNS[val]
            for si in h_seq:
                bh |= flat_dom[si]
                if ROLES[si] == "php":
                    bphp |= flat_dom[si]
                    cphp += 1
                if ROLES[si] != "pl" or si == 99:
                    bnp |= flat_dom[si]
                    cnp += 1
        rem_h[idx] = rem_h[idx + 1] | bh
        rem_q[idx] = rem_q[idx + 1] | bq
        rem_php[idx] = rem_php[idx + 1] | bphp
        rem_np[idx] = rem_np[idx + 1] | bnp
        rem_php_c[idx] = rem_php_c[idx + 1] + cphp
        rem_np_c[idx] = rem_np_c[idx + 1] + cnp

    step_of_run = {val: s for s, (k, val) in enumerate(PLAN_TINY_FIRST) if k == "R"}
    RUN_META = {}
    GAP_CHECKS = [[] for _ in range(NP)]
    for s, (k, val) in enumerate(PLAN_TINY_FIRST):
        if k != "R":
            continue
        h_seq, lq, rq = H_RUNS[val]
        if lq is None and rq is not None:
            seq = list(reversed(h_seq))
            pin_s = rq
            pin_e = None
            rev = True
        else:
            seq = list(h_seq)
            pin_s = lq
            pin_e = rq
            rev = False
        m = len(seq)
        rh = [0] * (m + 1)
        rphp = [0] * (m + 1)
        rnp = [0] * (m + 1)
        cphp = [0] * (m + 1)
        cnp = [0] * (m + 1)
        rh[m] = rem_h[s + 1]
        rphp[m] = rem_php[s + 1]
        rnp[m] = rem_np[s + 1]
        cphp[m] = rem_php_c[s + 1]
        cnp[m] = rem_np_c[s + 1]
        for j in range(m - 1, -1, -1):
            si = seq[j]
            rh[j] = rh[j + 1] | flat_dom[si]
            rphp[j] = rphp[j + 1] | (flat_dom[si] if ROLES[si] == "php" else 0)
            rnp[j] = rnp[j + 1] | (flat_dom[si] if (ROLES[si] != "pl" or si == 99) else 0)
            cphp[j] = cphp[j + 1] + (1 if ROLES[si] == "php" else 0)
            cnp[j] = cnp[j + 1] + (1 if (ROLES[si] != "pl" or si == 99) else 0)
        is_pl_e = [ROLES[si] == "pl" and (si & 1) == 0 for si in seq]
        is_pl_o = [ROLES[si] == "pl" and (si & 1) == 1 for si in seq]
        fd_s = [flat_dom[si] for si in seq]
        RUN_META[s] = (val, seq, pin_s, pin_e, rev, rh, rphp, rnp, cphp, cnp, is_pl_e, is_pl_o, fd_s)

    for (ra, rb), gl in RUN_GAPS.items():
        sa, sb = step_of_run[ra], step_of_run[rb]
        if sa < sb:
            GAP_CHECKS[sb].append((ra, gl, not RUN_META[sb][4], False))
        else:
            GAP_CHECKS[sa].append((rb, gl, RUN_META[sa][4], True))

    nodes = 0
    q_pos = {}
    run_orig_start = [-1] * 16
    run_orig_end = [-1] * 16

    def solve_step(s, vis, q_vis, se_rem, so_rem):
        nonlocal nodes
        if s == NP:
            return (H_MASK & ~vis) == 0 and (REQ_MASK & ~q_vis) == 0
        if (REQ_MASK & ~q_vis & ~rem_q[s]) != 0:
            return False
        unvis_h = H_MASK & ~vis
        if (unvis_h & ~rem_h[s]) != 0:
            return False

        kind, val = PLAN_TINY_FIRST[s]
        if kind == "Q":
            nodes += 1
            if nodes > node_limit:
                return None
            cand = flat_dom[val] & ~q_vis
            if val == 57:
                cand &= BR_54_57[q_pos[54]]
            elif val == 43:
                cand &= BR_54_43[q_pos[54]]
            elif val == 37:
                cand &= BR_43_37[q_pos[43]]
            elif val == 24:
                cand &= BR_18_24[q_pos[18]]
            while cand:
                lsb = cand & -cand
                p = lsb.bit_length() - 1
                cand ^= lsb
                q_pos[val] = p
                r = solve_step(s + 1, vis, q_vis | lsb, se_rem, so_rem)
                if r is not False:
                    return r
            return False

        if unvis_h:
            a = unvis_h << W_G
            b = unvis_h >> W_G
            c = unvis_h << 1
            d = unvis_h >> 1
            s1 = a ^ b
            k1 = a & b
            s2 = c ^ d
            k2 = c & d
            d1_u = a | b | c | d
            iso = unvis_h & ~d1_u
            if iso and ((iso & ~rem_php[s]) != 0 or iso.bit_count() > rem_php_c[s]):
                return False
            ge2_u = k1 | k2 | (s1 & s2)
            leaf = unvis_h & ~ge2_u
            if leaf and ((leaf & ~rem_np[s]) != 0 or leaf.bit_count() > rem_np_c[s]):
                return False
            if s == 20:
                if not check_bridge_live(q_pos[43], q_pos[54], FD_R8, unvis_h):
                    return False
                if not check_bridge_live(q_pos[18], q_pos[24], FD_R3, unvis_h):
                    return False
                rem_c = unvis_h
                while rem_c:
                    comp = rem_c & -rem_c
                    while True:
                        nxt_c = (comp | (comp << 1) | (comp >> 1) | (comp << W_G) | (comp >> W_G)) & rem_c
                        if nxt_c == comp:
                            break
                        comp = nxt_c
                    if comp.bit_count() < 5:
                        return False
                    rem_c ^= comp
            elif 20 < s < 24:
                if not check_bridge_live(q_pos[43], q_pos[54], FD_R8, unvis_h):
                    return False

        r_id, seq, pin_s, pin_e, rev, rh_s, rphp_s, rnp_s, cphp_s, cnp_s, is_pl_e, is_pl_o, fd_s = RUN_META[s]
        m = len(seq)
        free_p = P_MASK & ~vis & ~q_vis
        cand0 = fd_s[0] & ~vis
        if pin_s is not None:
            cand0 &= NBR[q_pos[pin_s]]
        cand_end = fd_s[m - 1] & ~vis
        if pin_e is not None:
            cand_end &= NBR[q_pos[pin_e]]
        for other_r, gl, my_is_start, other_is_start in GAP_CHECKS[s]:
            opos = run_orig_start[other_r] if other_is_start else run_orig_end[other_r]
            if my_is_start:
                cand0 = gap_reach_exact(opos, gl, cand0, free_p)
            else:
                cand_end = gap_reach_exact(opos, gl, cand_end, free_p)
        if not cand0 or not cand_end:
            return False

        bdom = [0] * m
        dm0 = cand0
        if is_pl_e[0] and se_rem == 0:
            dm0 &= I_EVEN_MASK
        elif is_pl_o[0] and so_rem == 0:
            dm0 &= I_ODD_MASK
        if not dm0:
            return False
        bdom[0] = dm0
        for j in range(1, m):
            dm_ = fd_s[j] & unvis_h
            if is_pl_e[j] and se_rem == 0:
                dm_ &= I_EVEN_MASK
            elif is_pl_o[j] and so_rem == 0:
                dm_ &= I_ODD_MASK
            pr = bdom[j - 1]
            v = ((pr << 1) | (pr >> 1) | (pr << W_G) | (pr >> W_G)) & dm_
            if not v:
                return False
            bdom[j] = v
        bdom[m - 1] &= cand_end
        if not bdom[m - 1]:
            return False
        for j in range(m - 2, -1, -1):
            nx = bdom[j + 1]
            v = bdom[j] & ((nx << 1) | (nx >> 1) | (nx << W_G) | (nx >> W_G))
            if not v:
                return False
            bdom[j] = v

        def dfs_h(j, pos, v_cur, ser, sor):
            nonlocal nodes
            nodes += 1
            if nodes > node_limit:
                return None
            if j == m - 1:
                if rev:
                    run_orig_start[r_id] = pos
                else:
                    run_orig_end[r_id] = pos
                if r_id == 0 and not check_p05(pos, P_MASK & ~v_cur & ~q_vis):
                    return False
                return solve_step(s + 1, v_cur, q_vis, ser, sor)
            uh = H_MASK & ~v_cur
            if (uh & ~rh_s[j + 1]) != 0:
                return False
            npos = NBR[pos]
            nxt = npos & bdom[j + 1] & ~v_cur
            if is_pl_e[j + 1] and ser == 0:
                nxt &= I_EVEN_MASK
            elif is_pl_o[j + 1] and sor == 0:
                nxt &= I_ODD_MASK
            if not nxt:
                return False
            a = uh << W_G
            b = uh >> W_G
            c = uh << 1
            d = uh >> 1
            s1 = a ^ b
            k1 = a & b
            s2 = c ^ d
            k2 = c & d
            d1_u = a | b | c | d
            ge2_u = k1 | k2 | (s1 & s2)
            need_pos = (uh & ~rnp_s[j + 1]) & ~ge2_u
            if need_pos:
                if (need_pos & (need_pos - 1)) != 0:
                    return False
                nxt &= need_pos
                if not nxt:
                    return False
            iso = uh & ~(d1_u | npos)
            if iso and ((iso & ~rphp_s[j + 1]) != 0 or iso.bit_count() > cphp_s[j + 1]):
                return False
            leaf = uh & ~(ge2_u | (d1_u & npos))
            if leaf and ((leaf & ~rnp_s[j + 1]) != 0 or leaf.bit_count() > cnp_s[j + 1]):
                return False
            pe = is_pl_e[j + 1]
            po = is_pl_o[j + 1]
            while nxt:
                lsb = nxt & -nxt
                np_ = lsb.bit_length() - 1
                nxt ^= lsb
                nser = ser - (1 if (pe and not (lsb & I_MASK)) else 0)
                nsor = sor - (1 if (po and not (lsb & I_MASK)) else 0)
                if nser < 0 or nsor < 0:
                    continue
                r = dfs_h(j + 1, np_, v_cur | lsb, nser, nsor)
                if r is not False:
                    return r
            return False

        pe0 = is_pl_e[0]
        po0 = is_pl_o[0]
        c0 = bdom[0]
        while c0:
            lsb = c0 & -c0
            p0 = lsb.bit_length() - 1
            c0 ^= lsb
            nser = se_rem - (1 if (pe0 and not (lsb & I_MASK)) else 0)
            nsor = so_rem - (1 if (po0 and not (lsb & I_MASK)) else 0)
            if nser < 0 or nsor < 0:
                continue
            if rev:
                run_orig_end[r_id] = p0
            else:
                run_orig_start[r_id] = p0
            r = dfs_h(0, p0, vis | lsb, nser, nsor)
            if r is not False:
                return r
        return False

    return solve_step(0, 0, 0, se, so), nodes


def _eval_pairs_short_circuit(
    p_r, ui, li, evm, odm, se, so,
    uhc, uev, uod, um2, ube, ubo, unxe, unxo, uhl, umc,
    lhc, lev, lod, lm2, lbe, lbo, lnxe, lnxo, lhl, lmc,
):
    ok1 = ((uhc[ui] | lhc[li]) == ALL_H_MASK) & (uhl[ui] + lhl[li] >= np.maximum(umc[ui], lmc[li]) + 1)
    h1 = np.nonzero(ok1)[0]
    if len(h1) == 0:
        return None
    p_r = p_r[h1]
    ui = ui[h1]
    li = li[h1]
    ok2 = (
        (((uev[ui] & evm[p_r]) & lev[li]) != 0)
        & (((uod[ui] & odm[p_r]) & lod[li]) != 0)
        & ((um2[ui] & lm2[li]) != 0)
        & (ube[ui] + lbe[li] + np.maximum(0, unxe[ui] + lnxe[li] - 5) <= se[p_r])
        & (ubo[ui] + lbo[li] + np.maximum(0, unxo[ui] + lnxo[li] - 5) <= so[p_r])
    )
    h2 = np.nonzero(ok2)[0]
    if len(h2) == 0:
        return None
    return p_r[h2], ui[h2], li[h2]


def _chunked_expand_eval(
    s_idx, uk_a, lk_a, ust, lst, uc_a, lc_a, evm, odm, se, so,
    uhc, uev, uod, um2, ube, ubo, unxe, unxo, uhl, umc,
    lhc, lev, lod, lm2, lbe, lbo, lnxe, lnxo, lhl, lmc, cb,
):
    if len(s_idx) == 0:
        return
    uc_s = uc_a[s_idx].astype(np.int64)
    lc_s = lc_a[s_idx].astype(np.int64)
    prod = uc_s * lc_s
    cs = np.cumsum(prod)
    CHUNK = 2_000_000
    n = len(s_idx)
    pos = 0
    while pos < n:
        base = 0 if pos == 0 else int(cs[pos - 1])
        end = int(np.searchsorted(cs, base + CHUNK, side="right"))
        if end == pos:
            end = pos + 1
        p_sl = prod[pos:end].astype(np.int32)
        tot = int(p_sl.sum())
        offs = np.cumsum(p_sl) - p_sl
        rep = np.repeat(np.arange(end - pos, dtype=np.int32), p_sl)
        loc = np.arange(tot, dtype=np.int32) - offs[rep]
        p_r = s_idx[pos:end][rep]
        lc_r = lc_s[pos:end].astype(np.int32)[rep]
        ui = ust[uk_a[p_r]] + (loc // lc_r)
        li = lst[lk_a[p_r]] + (loc % lc_r)
        res = _eval_pairs_short_circuit(
            p_r, ui, li, evm, odm, se, so,
            uhc, uev, uod, um2, ube, ubo, unxe, unxo, uhl, umc,
            lhc, lev, lod, lm2, lbe, lbo, lnxe, lnxo, lhl, lmc,
        )
        if res is not None:
            cb(*res)
        pos = end


def _vectorized_combine_p1(
    uk_b, lk_b, ly_b, ux_b, qe_b, qo_b, se_b, so_b, evm_b, odm_b,
    ust, uen, uhc, uev, uod, um2, ube, ubo, unxe, unxo, upidx, uhl, umc,
    lst, len_, lhc, lev, lod, lm2, lbe, lbo, lnxe, lnxo, lpidx, lhl, lmc,
):
    uc_b = uen[uk_b] - ust[uk_b]
    lc_b = len_[lk_b] - lst[lk_b]
    hit_p_l = []
    us_k_l, us_e_l, us_x_l, us_qe_l, us_qo_l, us_se_l, us_so_l = [], [], [], [], [], [], []
    ls_k_l, ls_e_l, ls_x_l, ls_qe_l, ls_qo_l, ls_se_l, ls_so_l = [], [], [], [], [], [], []

    def add_hits(p_idx, ui_arr, li_arr):
        hit_p_l.append(p_idx)
        ly_ = ly_b[p_idx]
        ux_ = ux_b[p_idx]
        qev = qe_b[p_idx]
        qov = qo_b[p_idx]
        sev = se_b[p_idx]
        sov = so_b[p_idx]
        us_k_l.append(uk_b[p_idx].astype(np.int64) * 1024 + ly_.astype(np.int64))
        us_e_l.append(ui_arr)
        us_x_l.append(((~ly_ & FULL) & (horiz_nbr[ly_] | ux_)).astype(np.int32))
        us_qe_l.append(qev)
        us_qo_l.append(qov)
        us_se_l.append(sev)
        us_so_l.append(sov)
        ls_k_l.append(lk_b[p_idx].astype(np.int64) * 1024 + ux_.astype(np.int64))
        ls_e_l.append(li_arr)
        ls_x_l.append(((~ux_ & FULL) & (horiz_nbr[ux_] | ly_)).astype(np.int32))
        ls_qe_l.append(qev)
        ls_qo_l.append(qov)
        ls_se_l.append(sev)
        ls_so_l.append(sov)

    s11 = np.nonzero((uc_b == 1) & (lc_b == 1))[0]
    if len(s11) > 0:
        res = _eval_pairs_short_circuit(
            s11, ust[uk_b[s11]], lst[lk_b[s11]], evm_b, odm_b, se_b, so_b,
            uhc, uev, uod, um2, ube, ubo, unxe, unxo, uhl, umc,
            lhc, lev, lod, lm2, lbe, lbo, lnxe, lnxo, lhl, lmc,
        )
        if res is not None:
            add_hits(*res)
    sm = np.nonzero((uc_b > 1) | (lc_b > 1))[0]
    _chunked_expand_eval(
        sm, uk_b, lk_b, ust, lst, uc_b, lc_b, evm_b, odm_b, se_b, so_b,
        uhc, uev, uod, um2, ube, ubo, unxe, unxo, uhl, umc,
        lhc, lev, lod, lm2, lbe, lbo, lnxe, lnxo, lhl, lmc, add_hits,
    )
    if not hit_p_l:
        return None
    sp_idx = np.unique(np.concatenate(hit_p_l))

    def agg_seam(k_l, e_l, x_l, qe_l, qo_l, se_l, so_l, pidx_arr):
        keys = np.concatenate(k_l)
        elems = np.concatenate(e_l)
        x0s = np.concatenate(x_l)
        qes = np.concatenate(qe_l)
        qos = np.concatenate(qo_l)
        ses = np.concatenate(se_l)
        sos = np.concatenate(so_l)
        packed = (keys << np.int64(22)) | elems.astype(np.int64)
        ord_ = np.argsort(packed)
        packed = packed[ord_]
        keys = packed >> np.int64(22)
        elems = (packed & np.int64((1 << 22) - 1)).astype(np.int32)
        x0s = x0s[ord_]
        qes = qes[ord_]
        qos = qos[ord_]
        ses = ses[ord_]
        sos = sos[ord_]
        kd = np.empty(len(keys), dtype=bool)
        kd[0] = True
        kd[1:] = keys[1:] != keys[:-1]
        ks = np.nonzero(kd)[0]
        uniq_keys = keys[ks]
        key_id_of_row = np.cumsum(kd, dtype=np.int32) - 1
        x0_k = np.bitwise_or.reduceat(x0s, ks)
        qe_k = np.maximum.reduceat(qes, ks)
        qo_k = np.maximum.reduceat(qos, ks)
        se_k = np.maximum.reduceat(ses, ks)
        so_k = np.maximum.reduceat(sos, ks)
        ked = np.empty(len(packed), dtype=bool)
        ked[0] = True
        ked[1:] = packed[1:] != packed[:-1]
        u_pos = np.nonzero(ked)[0]
        kid_u = key_id_of_row[u_pos]
        p_u = pidx_arr[elems[u_pos]]
        opp_u = (uniq_keys[kid_u] & 1023).astype(np.int32)
        return uniq_keys, kid_u, p_u, opp_u, x0_k[kid_u], qe_k[kid_u], qo_k[kid_u], se_k[kid_u], so_k[kid_u]

    u_agg = agg_seam(us_k_l, us_e_l, us_x_l, us_qe_l, us_qo_l, us_se_l, us_so_l, upidx)
    l_agg = agg_seam(ls_k_l, ls_e_l, ls_x_l, ls_qe_l, ls_qo_l, ls_se_l, ls_so_l, lpidx)
    return sp_idx, u_agg, l_agg


def solve_bucket(
    A, ET, ph, ub, lb, up_sig, up_rlo, up_rhi, up_len, up_mc,
    lo_sig, lo_rlo, lo_rhi, lo_len, lo_mc,
):
    B = N_H - A
    EB = ET + (27 if ph == 0 else 28) - A
    if (A, ET) not in ub or (B, EB) not in lb:
        return (0, 0, 0, 0, 0)
    u_ev_n = ET if ph == 0 else (A - ET)
    u_od_n = A - u_ev_n
    l_ev_n = 28 - u_ev_n
    l_od_n = 27 - u_od_n
    us0, ue0 = ub[(A, ET)]
    ls0, le0 = lb[(B, EB)]

    def prep_by_x(s0, e0, sig_all, rlo_all, rhi_all, len_all, mc_all):
        sigs = sig_all[s0:e0]
        rlo = rlo_all[s0:e0]
        rhi = rhi_all[s0:e0]
        hl = len_all[s0:e0]
        mc = mc_all[s0:e0]
        sd = np.empty(len(sigs), dtype=bool)
        sd[0] = True
        sd[1:] = sigs[1:] != sigs[:-1]
        up_pos = np.nonzero(sd)[0]
        u_sigs = sigs[up_pos]
        u_st = up_pos
        u_en = np.append(up_pos[1:], len(sigs))
        ux_s = ((u_sigs >> np.uint64(28)) & np.uint64(FULL)).astype(np.int32)
        ord_x = np.argsort(ux_s, kind="mergesort")
        u_sigs = u_sigs[ord_x]
        u_st = u_st[ord_x]
        u_en = u_en[ord_x]
        ux_s = ux_s[ord_x]
        u_mhl = np.maximum.reduceat(hl, up_pos)[ord_x].astype(np.int8)
        u_mmc = np.minimum.reduceat(mc, up_pos)[ord_x].astype(np.int8)
        xd = np.empty(len(ux_s), dtype=bool)
        xd[0] = True
        xd[1:] = ux_s[1:] != ux_s[:-1]
        x_gs = np.nonzero(xd)[0]
        x_ge = np.append(x_gs[1:], len(ux_s))
        x_vals = ux_s[x_gs]
        return u_sigs, u_st, u_en, x_gs, x_ge, x_vals, u_mhl, u_mmc, rlo, rhi, hl, mc

    u_sigs, u_st, u_en, u_gs, u_ge, ux_vals, u_mhl, u_mmc, ur_lo, ur_hi, ul_en, u_mc = prep_by_x(
        us0, ue0, up_sig, up_rlo, up_rhi, up_len, up_mc
    )
    l_sigs, l_st, l_en, l_gs, l_ge, ly_vals, l_mhl, l_mmc, lr_lo, lr_hi, ll_en, l_mc = prep_by_x(
        ls0, le0, lo_sig, lo_rlo, lo_rhi, lo_len, lo_mc
    )

    uu_all = ((u_sigs >> np.uint64(39)) & np.uint64(31)).astype(np.int8)
    ued_all = ((u_sigs >> np.uint64(38)) & np.uint64(1)).astype(np.int8)
    ux_all = ((u_sigs >> np.uint64(28)) & np.uint64(FULL)).astype(np.int32)
    ut_all = ((u_sigs >> np.uint64(18)) & np.uint64(FULL)).astype(np.int32)
    uX0_all = ((u_sigs >> np.uint64(13)) & np.uint64(31)).astype(np.int8)
    uX1_all = ((u_sigs >> np.uint64(8)) & np.uint64(31)).astype(np.int8)
    uI0_all = ((u_sigs >> np.uint64(4)) & np.uint64(15)).astype(np.int8)
    uI1_all = (u_sigs & np.uint64(15)).astype(np.int8)
    Dtop_all = (2 * uu_all.astype(np.int32) - c_row[ux_all]).astype(np.int8)

    lv_all = ((l_sigs >> np.uint64(39)) & np.uint64(31)).astype(np.int8)
    led_all = ((l_sigs >> np.uint64(38)) & np.uint64(1)).astype(np.int8)
    ly_all = ((l_sigs >> np.uint64(28)) & np.uint64(FULL)).astype(np.int32)
    lt_all = ((l_sigs >> np.uint64(18)) & np.uint64(FULL)).astype(np.int32)
    lX0_all = ((l_sigs >> np.uint64(13)) & np.uint64(31)).astype(np.int8)
    lX1_all = ((l_sigs >> np.uint64(8)) & np.uint64(31)).astype(np.int8)
    lI0_all = ((l_sigs >> np.uint64(4)) & np.uint64(15)).astype(np.int8)
    lI1_all = (l_sigs & np.uint64(15)).astype(np.int8)
    Dbot_all = (2 * lv_all.astype(np.int32) - c_row[ly_all]).astype(np.int8)

    Imax0, Imax1 = (13, 14) if ph == 0 else (14, 13)
    Qmin0, Qmin1 = (4, 5) if ph == 0 else (5, 4)

    u_min_u = np.minimum.reduceat(uu_all, u_gs).astype(np.int32)
    u_min_D = np.minimum.reduceat(Dtop_all, u_gs).astype(np.int32)
    u_any_ed = np.maximum.reduceat(ued_all, u_gs)
    u_min_I0 = np.minimum.reduceat(uI0_all, u_gs).astype(np.int32)
    u_min_I1 = np.minimum.reduceat(uI1_all, u_gs).astype(np.int32)
    u_max_X0 = np.maximum.reduceat(uX0_all, u_gs).astype(np.int32)
    u_max_X1 = np.maximum.reduceat(uX1_all, u_gs).astype(np.int32)
    u_g_mhl = np.maximum.reduceat(u_mhl, u_gs).astype(np.int32)
    u_g_mmc = np.minimum.reduceat(u_mmc, u_gs).astype(np.int32)
    l_min_v = np.minimum.reduceat(lv_all, l_gs).astype(np.int32)
    l_min_D = np.minimum.reduceat(Dbot_all, l_gs).astype(np.int32)
    l_any_ed = np.maximum.reduceat(led_all, l_gs)
    l_min_I0 = np.minimum.reduceat(lI1_all, l_gs).astype(np.int32)
    l_min_I1 = np.minimum.reduceat(lI0_all, l_gs).astype(np.int32)
    l_max_X0 = np.maximum.reduceat(lX1_all, l_gs).astype(np.int32)
    l_max_X1 = np.maximum.reduceat(lX0_all, l_gs).astype(np.int32)
    l_g_mhl = np.maximum.reduceat(l_mhl, l_gs).astype(np.int32)
    l_g_mmc = np.minimum.reduceat(l_mmc, l_gs).astype(np.int32)

    pop_xy = pop[ux_vals[:, None] & ly_vals[None, :]]
    dx0_max = pop_e[(~ux_vals[:, None] & FULL) & ly_vals[None, :]] + pop_o[(~ly_vals[None, :] & FULL) & ux_vals[:, None]]
    dx1_max = pop_o[(~ux_vals[:, None] & FULL) & ly_vals[None, :]] + pop_e[(~ly_vals[None, :] & FULL) & ux_vals[:, None]]
    ok_xy = (
        ((u_any_ed[:, None] | l_any_ed[None, :]) != 0)
        & (u_min_u[:, None] + l_min_v[None, :] - pop_xy <= P_MAX)
        & (u_min_D[:, None] <= P_MAX)
        & (l_min_D[None, :] < P_MAX)
        & (u_min_I0[:, None] + l_min_I0[None, :] <= Imax0)
        & (u_min_I1[:, None] + l_min_I1[None, :] <= Imax1)
        & (u_max_X0[:, None] + l_max_X0[None, :] + dx0_max >= Qmin0)
        & (u_max_X1[:, None] + l_max_X1[None, :] + dx1_max >= Qmin1)
        & (u_g_mhl[:, None] + l_g_mhl[None, :] >= np.maximum(u_g_mmc[:, None], l_g_mmc[None, :]) + 1)
    )
    xi_arr, yi_arr = np.nonzero(ok_xy)

    ug_l, lg_l, qe_l, qo_l, se_l, so_l, uxe_l, uxo_l = [], [], [], [], [], [], [], []
    for xi, yi in zip(xi_arr.tolist(), yi_arr.tolist()):
        us, ue = int(u_gs[xi]), int(u_ge[xi])
        ls, le = int(l_gs[yi]), int(l_ge[yi])
        ux = int(ux_vals[xi])
        ly = int(ly_vals[yi])
        pxy = int(pop[ux & ly])
        lim_p = P_MAX + pxy
        ok_u0 = (uu_all[us:ue] <= lim_p - int(l_min_v[yi])) & (Dtop_all[us:ue] <= P_MAX)
        if not np.any(ok_u0):
            continue
        u_idx = np.nonzero(ok_u0)[0] + us
        ok_l0 = (lv_all[ls:le] <= lim_p - int(u_min_u[xi])) & (Dbot_all[ls:le] < P_MAX)
        if not np.any(ok_l0):
            continue
        l_idx = np.nonzero(ok_l0)[0] + ls
        ut = ut_all[u_idx]
        lt = lt_all[l_idx]
        xy_a = ux & ly
        a_uI0 = uI0_all[u_idx] + pop_e_i8[xy_a & ut]
        a_uI1 = uI1_all[u_idx] + pop_o_i8[xy_a & ut]
        a_lI0 = lI1_all[l_idx] + pop_o_i8[xy_a & lt]
        a_lI1 = lI0_all[l_idx] + pop_e_i8[xy_a & lt]
        ok_u = (a_uI0 <= Imax0 - int(a_lI0.min())) & (a_uI1 <= Imax1 - int(a_lI1.min()))
        if not np.any(ok_u):
            continue
        if not np.all(ok_u):
            u_idx = u_idx[ok_u]
            a_uI0 = a_uI0[ok_u]
            a_uI1 = a_uI1[ok_u]
            ut = ut[ok_u]
        ok_l = (a_lI0 <= Imax0 - int(a_uI0.min())) & (a_lI1 <= Imax1 - int(a_uI1.min()))
        if not np.any(ok_l):
            continue
        if not np.all(ok_l):
            l_idx = l_idx[ok_l]
            a_lI0 = a_lI0[ok_l]
            a_lI1 = a_lI1[ok_l]
            lt = lt[ok_l]
        nux_ly = (~ux & FULL) & ly
        nly_ux = (~ly & FULL) & ux
        a_uX0 = uX0_all[u_idx] + pop_e_i8[nux_ly & ut]
        a_uX1 = uX1_all[u_idx] + pop_o_i8[nux_ly & ut]
        a_lX0 = lX1_all[l_idx] + pop_o_i8[nly_ux & lt]
        a_lX1 = lX0_all[l_idx] + pop_e_i8[nly_ux & lt]
        ok_u2 = (a_uX0 >= Qmin0 - int(a_lX0.max())) & (a_uX1 >= Qmin1 - int(a_lX1.max()))
        if not np.any(ok_u2):
            continue
        if not np.all(ok_u2):
            u_idx = u_idx[ok_u2]
            a_uI0 = a_uI0[ok_u2]
            a_uI1 = a_uI1[ok_u2]
            a_uX0 = a_uX0[ok_u2]
            a_uX1 = a_uX1[ok_u2]
        ok_l2 = (a_lX0 >= Qmin0 - int(a_uX0.max())) & (a_lX1 >= Qmin1 - int(a_uX1.max()))
        if not np.any(ok_l2):
            continue
        if not np.all(ok_l2):
            l_idx = l_idx[ok_l2]
            a_lI0 = a_lI0[ok_l2]
            a_lI1 = a_lI1[ok_l2]
            a_lX0 = a_lX0[ok_l2]
            a_lX1 = a_lX1[ok_l2]
        p_sub = uu_all[u_idx][:, None] + lv_all[l_idx][None, :] - np.int8(pxy)
        ok = (
            (p_sub <= P_MAX)
            & (Dtop_all[u_idx][:, None] <= p_sub)
            & (Dbot_all[l_idx][None, :] < p_sub)
            & (a_uI0[:, None] + a_lI0[None, :] <= Imax0)
            & (a_uI1[:, None] + a_lI1[None, :] <= Imax1)
            & (a_uX0[:, None] + a_lX0[None, :] >= Qmin0)
            & (a_uX1[:, None] + a_lX1[None, :] >= Qmin1)
        )
        if not np.any(ok):
            continue
        ii, jj = np.nonzero(ok)
        ui_ = u_idx[ii]
        li_ = l_idx[jj]
        ps_ = p_sub[ii, jj]
        ok2 = (
            ((ued_all[ui_] | led_all[li_]) != 0)
            & ((Dtop_all[ui_] < ps_) | (2 * A >= N_H + int(pop[ux])))
            & (u_mhl[ui_] + l_mhl[li_] >= np.maximum(u_mmc[ui_], l_mmc[li_]) + 1)
        )
        if not np.any(ok2):
            continue
        if not np.all(ok2):
            h = np.nonzero(ok2)[0]
            ii = ii[h]
            jj = jj[h]
            ui_ = ui_[h]
            li_ = li_[h]
        ug_l.append(ui_.astype(np.int32))
        lg_l.append(li_.astype(np.int32))
        sI0 = Imax0 - (a_uI0[ii] + a_lI0[jj])
        sI1 = Imax1 - (a_uI1[ii] + a_lI1[jj])
        sX0 = a_uX0[ii] + a_lX0[jj] - Qmin0
        sX1 = a_uX1[ii] + a_lX1[jj] - Qmin1
        if ph == 0:
            qe_l.append(sX0)
            qo_l.append(sX1)
            se_l.append(sI0)
            so_l.append(sI1)
            uxe_l.append(a_uX0[ii])
            uxo_l.append(a_uX1[ii])
        else:
            qe_l.append(sX1)
            qo_l.append(sX0)
            se_l.append(sI1)
            so_l.append(sI0)
            uxe_l.append(a_uX1[ii])
            uxo_l.append(a_uX0[ii])

    if not ug_l:
        return (0, 0, 0, 0, 0)

    ug_all = np.concatenate(ug_l)
    lg_all = np.concatenate(lg_l)
    qe_all_p = np.concatenate(qe_l).astype(np.int32)
    qo_all_p = np.concatenate(qo_l).astype(np.int32)
    se_all_p = np.concatenate(se_l).astype(np.int32)
    so_all_p = np.concatenate(so_l).astype(np.int32)
    uxe_all_p = np.concatenate(uxe_l).astype(np.int32)
    uxo_all_p = np.concatenate(uxo_l).astype(np.int32)
    cls_all = (
        ((qe_all_p > 0).astype(np.int32) << 3)
        | ((qo_all_p > 0).astype(np.int32) << 2)
        | ((se_all_p > 0).astype(np.int32) << 1)
        | (so_all_p > 0).astype(np.int32)
    )
    uk_all = ug_all * NCLS + cls_all
    lk_all = lg_all * NCLS + cls_all
    ux_all_p = ux_all[ug_all]
    ly_all_p = ly_all[lg_all]
    ut_p = ut_all[ug_all]
    lt_p = lt_all[lg_all]
    lxm_all = (~ly_all_p & FULL) & ((lt_p & ux_all_p) | ((~lt_p) & horiz_nbr[ly_all_p]))
    uxm_all = (~ux_all_p & FULL) & ((ut_p & ly_all_p) | ((~ut_p) & horiz_nbr[ux_all_p]))
    evm_all_p = EV_MASK_LUT[uxe_all_p, qe_all_p]
    odm_all_p = OD_MASK_LUT[uxo_all_p, qo_all_p]

    n_uk = len(u_sigs) * NCLS
    n_lk = len(l_sigs) * NCLS
    u_lo = np.full(n_uk, FULL, dtype=np.int32)
    u_up = np.zeros(n_uk, dtype=np.int32)
    u_x0 = np.zeros(n_uk, dtype=np.int32)
    u_mqe = np.full(n_uk, -1, dtype=np.int32)
    u_mqo = np.full(n_uk, -1, dtype=np.int32)
    u_mse = np.full(n_uk, -1, dtype=np.int32)
    u_mso = np.full(n_uk, -1, dtype=np.int32)
    np.bitwise_and.at(u_lo, uk_all, ly_all_p)
    np.bitwise_or.at(u_up, uk_all, ly_all_p)
    np.bitwise_or.at(u_x0, uk_all, lxm_all)
    np.maximum.at(u_mqe, uk_all, qe_all_p)
    np.maximum.at(u_mqo, uk_all, qo_all_p)
    np.maximum.at(u_mse, uk_all, se_all_p)
    np.maximum.at(u_mso, uk_all, so_all_p)

    l_lo = np.full(n_lk, FULL, dtype=np.int32)
    l_up = np.zeros(n_lk, dtype=np.int32)
    l_x0 = np.zeros(n_lk, dtype=np.int32)
    l_mqe = np.full(n_lk, -1, dtype=np.int32)
    l_mqo = np.full(n_lk, -1, dtype=np.int32)
    l_mse = np.full(n_lk, -1, dtype=np.int32)
    l_mso = np.full(n_lk, -1, dtype=np.int32)
    np.bitwise_and.at(l_lo, lk_all, ux_all_p)
    np.bitwise_or.at(l_up, lk_all, ux_all_p)
    np.bitwise_or.at(l_x0, lk_all, uxm_all)
    np.maximum.at(l_mqe, lk_all, qe_all_p)
    np.maximum.at(l_mqo, lk_all, qo_all_p)
    np.maximum.at(l_mse, lk_all, se_all_p)
    np.maximum.at(l_mso, lk_all, so_all_p)

    def run_p1_flat(n_keys, st, en, rlo_a, rhi_a, len_a, mc_a, lo_m, up_m, x0_m, mqe, mqo, mse, mso, ec, is_lo, nev, nod):
        ak = np.nonzero(mqe >= 0)[0]
        if len(ak) == 0:
            return None
        si = ak // NCLS
        cnts = en[si] - st[si]
        tot = int(cnts.sum())
        offs = np.cumsum(cnts) - cnts
        rep_idx = np.repeat(np.arange(len(ak)), cnts)
        phys_idx = st[si[rep_idx]] + (np.arange(tot) - offs[rep_idx])
        k_i = ak[rep_idx]
        al = np.zeros(tot, dtype=bool)
        hc = np.zeros(tot, dtype=np.uint64)
        ev = np.zeros(tot, dtype=np.uint16)
        od = np.zeros(tot, dtype=np.uint32)
        m2 = np.zeros(tot, dtype=np.uint8)
        be = np.zeros(tot, dtype=np.int16)
        bo = np.zeros(tot, dtype=np.int16)
        nxe = np.zeros(tot, dtype=np.int16)
        nxo = np.zeros(tot, dtype=np.int16)
        hl_all = len_a[phys_idx]
        for hl_v in np.unique(hl_all).tolist():
            gidx = np.nonzero(hl_all == hl_v)[0]
            for st_c in range(0, len(gidx), 8192):
                sl = gidx[st_c : st_c + 8192]
                p_sl = phys_idx[sl]
                k_sl = k_i[sl]
                a, h, e, o, m, b1, b2, n1, n2 = half_sweep(
                    rlo_a[p_sl], rhi_a[p_sl], len_a[p_sl], lo_m[k_sl], up_m[k_sl], x0_m[k_sl],
                    ec, mqe[k_sl], mqo[k_sl], mse[k_sl], mso[k_sl], nev, nod, skip_1dir=False,
                )
                al[sl] = a
                hc[sl] = h
                ev[sl] = e
                od[sl] = o
                m2[sl] = m
                be[sl] = b1
                bo[sl] = b2
                nxe[sl] = n1
                nxo[sl] = n2
        surv = np.nonzero(al)[0]
        if len(surv) == 0:
            return None
        ev_s = REV16[ev[surv]] if is_lo else ev[surv]
        od_s = rev32(od[surv]) if is_lo else od[surv]
        m2_s = REV4[m2[surv]] if is_lo else m2[surv]
        p_s = phys_idx[surv]
        return _pack_side_flat(n_keys, k_i[surv], hc[surv], ev_s, od_s, m2_s, be[surv], bo[surv], nxe[surv], nxo[surv], p_s, len_a[p_s], mc_a[p_s])

    u_f = run_p1_flat(n_uk, u_st, u_en, ur_lo, ur_hi, ul_en, u_mc, u_lo, u_up, u_x0, u_mqe, u_mqo, u_mse, u_mso, ph, False, u_ev_n, u_od_n)
    l_f = run_p1_flat(n_lk, l_st, l_en, lr_lo, lr_hi, ll_en, l_mc, l_lo, l_up, l_x0, l_mqe, l_mqo, l_mse, l_mso, 1 - ph, True, l_ev_n, l_od_n)
    if u_f is None or l_f is None:
        return (0, 0, 0, 0, 0)

    ust, uen = u_f[0], u_f[1]
    lst, len_ = l_f[0], l_f[1]
    both_m = (uen[uk_all] > ust[uk_all]) & (len_[lk_all] > lst[lk_all])
    if not np.any(both_m):
        return (0, 0, 0, 0, 0)
    bidx = np.nonzero(both_m)[0]
    uk_b = uk_all[bidx]
    lk_b = lk_all[bidx]
    ly_b = ly_all_p[bidx]
    ux_b = ux_all_p[bidx]
    qe_b = qe_all_p[bidx]
    qo_b = qo_all_p[bidx]
    se_b = se_all_p[bidx]
    so_b = so_all_p[bidx]
    evm_b = evm_all_p[bidx]
    odm_b = odm_all_p[bidx]
    c1_res = _vectorized_combine_p1(uk_b, lk_b, ly_b, ux_b, qe_b, qo_b, se_b, so_b, evm_b, odm_b, *u_f, *l_f)
    if c1_res is None:
        return (0, 0, 0, 0, 0)
    sp_idx, u_agg, l_agg = c1_res

    def run_ex_arr(agg, rlo_a, rhi_a, len_a, mc_a, ec, is_lo, nev, nod):
        uniq_keys, kid_all, p_all, opp_all, x0_all, qe_all, qo_all, se_all, so_all = agg
        tot = len(p_all)
        n_keys = len(uniq_keys)
        al = np.zeros(tot, dtype=bool)
        hc = np.zeros(tot, dtype=np.uint64)
        ev = np.zeros(tot, dtype=np.uint16)
        od = np.zeros(tot, dtype=np.uint32)
        m2 = np.zeros(tot, dtype=np.uint8)
        be = np.zeros(tot, dtype=np.int16)
        bo = np.zeros(tot, dtype=np.int16)
        nxe = np.zeros(tot, dtype=np.int16)
        nxo = np.zeros(tot, dtype=np.int16)
        hl_all = len_a[p_all]
        for hl_v in np.unique(hl_all).tolist():
            gidx = np.nonzero(hl_all == hl_v)[0]
            for st_c in range(0, len(gidx), 8192):
                sl = gidx[st_c : st_c + 8192]
                a, h, e, o, m, b1, b2, n1, n2 = half_sweep(
                    rlo_a[p_all[sl]], rhi_a[p_all[sl]], len_a[p_all[sl]], opp_all[sl], opp_all[sl], x0_all[sl],
                    ec, qe_all[sl], qo_all[sl], se_all[sl], so_all[sl], nev, nod, skip_1dir=True,
                )
                al[sl] = a
                hc[sl] = h
                ev[sl] = e
                od[sl] = o
                m2[sl] = m
                be[sl] = b1
                bo[sl] = b2
                nxe[sl] = n1
                nxo[sl] = n2
        surv = np.nonzero(al)[0]
        if len(surv) == 0:
            return None, uniq_keys
        ev_s = REV16[ev[surv]] if is_lo else ev[surv]
        od_s = rev32(od[surv]) if is_lo else od[surv]
        m2_s = REV4[m2[surv]] if is_lo else m2[surv]
        p_s = p_all[surv]
        return _pack_side_flat(n_keys, kid_all[surv], hc[surv], ev_s, od_s, m2_s, be[surv], bo[surv], nxe[surv], nxo[surv], p_s, len_a[p_s], mc_a[p_s]), uniq_keys

    u_ex, u_ukeys = run_ex_arr(u_agg, ur_lo, ur_hi, ul_en, u_mc, ph, False, u_ev_n, u_od_n)
    l_ex, l_ukeys = run_ex_arr(l_agg, lr_lo, lr_hi, ll_en, l_mc, 1 - ph, True, l_ev_n, l_od_n)
    if u_ex is None or l_ex is None:
        return (0, 0, 0, 0, 0)

    ust2, uen2, uhc2, uev2, uod2, um22, ube2, ubo2, unxe2, unxo2, upidx2, uhl2, umc2 = u_ex
    lst2, len2, lhc2, lev2, lod2, lm22, lbe2, lbo2, lnxe2, lnxo2, lpidx2, lhl2, lmc2 = l_ex
    ukid_sp = np.searchsorted(u_ukeys, uk_b[sp_idx].astype(np.int64) * 1024 + ly_b[sp_idx].astype(np.int64)).astype(np.int32)
    lkid_sp = np.searchsorted(l_ukeys, lk_b[sp_idx].astype(np.int64) * 1024 + ux_b[sp_idx].astype(np.int64)).astype(np.int32)
    uc2 = uen2[ukid_sp] - ust2[ukid_sp]
    lc2 = len2[lkid_sp] - lst2[lkid_sp]
    bm2 = (uc2 > 0) & (lc2 > 0)
    if not np.any(bm2):
        return (0, 0, 0, 0, 0)
    b2 = np.nonzero(bm2)[0]
    ukid2 = ukid_sp[b2]
    lkid2 = lkid_sp[b2]
    sp2 = sp_idx[b2]
    uc2 = uc2[b2]
    lc2 = lc2[b2]
    qe2 = qe_b[sp2]
    qo2 = qo_b[sp2]
    se2 = se_b[sp2]
    so2 = so_b[sp2]
    evm2 = evm_b[sp2]
    odm2 = odm_b[sp2]

    p2_up_l, p2_lo_l, p2_qe_l, p2_qo_l, p2_se_l, p2_so_l = [], [], [], [], [], []

    def add_p2(p_r, ui, li):
        p2_up_l.append(upidx2[ui])
        p2_lo_l.append(lpidx2[li])
        p2_qe_l.append(qe2[p_r])
        p2_qo_l.append(qo2[p_r])
        p2_se_l.append(se2[p_r])
        p2_so_l.append(so2[p_r])

    s11 = np.nonzero((uc2 == 1) & (lc2 == 1))[0]
    if len(s11) > 0:
        res = _eval_pairs_short_circuit(
            s11, ust2[ukid2[s11]], lst2[lkid2[s11]], evm2, odm2, se2, so2,
            uhc2, uev2, uod2, um22, ube2, ubo2, unxe2, unxo2, uhl2, umc2,
            lhc2, lev2, lod2, lm22, lbe2, lbo2, lnxe2, lnxo2, lhl2, lmc2,
        )
        if res is not None:
            add_p2(*res)
    sm2 = np.nonzero((uc2 > 1) | (lc2 > 1))[0]
    _chunked_expand_eval(
        sm2, ukid2, lkid2, ust2, lst2, uc2, lc2, evm2, odm2, se2, so2,
        uhc2, uev2, uod2, um22, ube2, ubo2, unxe2, unxo2, uhl2, umc2,
        lhc2, lev2, lod2, lm22, lbe2, lbo2, lnxe2, lnxo2, lhl2, lmc2, add_p2,
    )
    if not p2_up_l:
        return (0, 0, 0, 0, 0)

    up_all = np.concatenate(p2_up_l)
    lo_all = np.concatenate(p2_lo_l)
    qe_all = np.concatenate(p2_qe_l)
    qo_all = np.concatenate(p2_qo_l)
    se_all = np.concatenate(p2_se_l)
    so_all = np.concatenate(p2_so_l)
    p2_cnt = len(up_all)
    ul_all = ul_en[up_all].astype(np.int32)
    ll_all = ll_en[lo_all].astype(np.int32)
    G_all = ul_all + ll_all + 2
    K_all = (G_all + 4) // 5
    ec_all = (ph + ul_all - 1) & 1

    saw_cands = []
    p3_cnt = 0
    for K_val in np.unique(K_all).tolist():
        for ec_val in (0, 1):
            m_ke = (K_all == K_val) & (ec_all == ec_val)
            if not np.any(m_ke):
                continue
            idx_ke = np.nonzero(m_ke)[0]
            s1_w = [[] for _ in range(K_val)]
            s1_G, s1_ua, s1_la, s1_qe, s1_qo, s1_se, s1_so = [], [], [], [], [], [], []
            for st_b in range(0, len(idx_ke), 65536):
                sl = idx_ke[st_b : st_b + 65536]
                ua_b = up_all[sl]
                la_b = lo_all[sl]
                ul_b = ul_all[sl]
                ll_b = ll_all[sl]
                words_b = [np.zeros(len(sl), dtype=np.uint64) for _ in range(K_val)]
                key_ul = ul_b * 16 + ll_b
                for kv in np.unique(key_ul).tolist():
                    km = np.nonzero(key_ul == kv)[0]
                    w_sub, _ = pack_full_boards_u64(ur_lo, ur_hi, lr_lo, lr_hi, ua_b[km], la_b[km], kv // 16, kv % 16)
                    for w in range(K_val):
                        words_b[w][km] = w_sub[w]
                G_b = G_all[sl]
                qe_b_ = qe_all[sl]
                qo_b_ = qo_all[sl]
                se_b_ = se_all[sl]
                so_b_ = so_all[sl]
                for st_c in range(0, len(sl), 4096):
                    ed_c = min(len(sl), st_c + 4096)
                    w_c = [words_b[w][st_c:ed_c] for w in range(K_val)]
                    s_idx = full_stage1a(w_c, G_b[st_c:ed_c], ec_val, qe_b_[st_c:ed_c], qo_b_[st_c:ed_c], se_b_[st_c:ed_c], so_b_[st_c:ed_c])
                    if len(s_idx) > 0:
                        g_idx = st_c + s_idx
                        for w in range(K_val):
                            s1_w[w].append(words_b[w][g_idx])
                        s1_G.append(G_b[g_idx])
                        s1_ua.append(ua_b[g_idx])
                        s1_la.append(la_b[g_idx])
                        s1_qe.append(qe_b_[g_idx])
                        s1_qo.append(qo_b_[g_idx])
                        s1_se.append(se_b_[g_idx])
                        s1_so.append(so_b_[g_idx])
            if not s1_G:
                continue
            W_s1 = [np.concatenate(s1_w[w]) for w in range(K_val)]
            G_s1 = np.concatenate(s1_G)
            ua_s1 = np.concatenate(s1_ua)
            la_s1 = np.concatenate(s1_la)
            qe_s1 = np.concatenate(s1_qe)
            qo_s1 = np.concatenate(s1_qo)
            se_s1 = np.concatenate(s1_se)
            so_s1 = np.concatenate(s1_so)
            for st_c in range(0, len(G_s1), 8192):
                ed_c = min(len(G_s1), st_c + 8192)
                w_c = [W_s1[w][st_c:ed_c] for w in range(K_val)]
                idx_s, Ds_s = full_stage1b_and_2(
                    w_c, G_s1[st_c:ed_c], ec_val, qe_s1[st_c:ed_c], qo_s1[st_c:ed_c], se_s1[st_c:ed_c], so_s1[st_c:ed_c], n_4dir=3
                )
                if Ds_s is not None and len(idx_s) > 0:
                    p3_cnt += len(idx_s)
                    for pos_i, orig_i in enumerate(idx_s.tolist()):
                        g_i = st_c + orig_i
                        m_dom_i = [[Ds_s[k][w][pos_i] for w in range(K_val)] for k in range(94)]
                        saw_cands.append((int(ua_s1[g_i]), int(la_s1[g_i]), int(qe_s1[g_i]), int(qo_s1[g_i]), int(se_s1[g_i]), int(so_s1[g_i]), m_dom_i))

    killed = 0
    hit = 0
    sol = 0
    for ua, la, qev, qov, sev, sov, m_dom_i in saw_cands:
        ulen, llen = int(ul_en[ua]), int(ll_en[la])
        rows = [
            ((int(ur_lo[ua]) >> (10 * (ulen - 1 - r))) if (ulen - 1 - r) < 6 else (int(ur_hi[ua]) >> (10 * (ulen - 1 - r - 6)))) & FULL
            for r in range(ulen)
        ]
        rows += [
            ((int(lr_lo[la]) >> (10 * r)) if r < 6 else (int(lr_hi[la]) >> (10 * (r - 6)))) & FULL
            for r in range(llen)
        ]
        r, _ = solve_saw(rows, (ph + ulen - 1) & 1, qev, qov, sev, sov, m_dom_i, node_limit=500000)
        if r is False:
            killed += 1
        elif r is None:
            hit += 1
        else:
            sol += 1
    return (p2_cnt, p3_cnt, killed, hit, sol)


# =============================================================================
# Stage 0: Explicit Lower Bound Verification (WALK48) & End-to-End Self-Test
# =============================================================================
def verify_lower_bound_and_selftest():
    """Verify WALK48 is a valid 48-contact SAW of S100a and passes every solver stage."""
    assert len(S100A) == 100 and S100A.count("H") == N_H
    assert len(WALK48) == 99
    dirs = {"U": (0, 1), "D": (0, -1), "L": (-1, 0), "R": (1, 0)}
    pts = [(0, 0)]
    for ch in WALK48:
        dx, dy = dirs[ch]
        x, y = pts[-1]
        pts.append((x + dx, y + dy))
    assert len(pts) == 100 and len(set(pts)) == 100, "WALK48 is not self-avoiding"
    for i in range(99):
        assert abs(pts[i + 1][0] - pts[i][0]) + abs(pts[i + 1][1] - pts[i][1]) == 1

    # Count exact non-sequential H-H contacts directly
    pos_to_idx = {p: i for i, p in enumerate(pts)}
    contacts = 0
    for i, (x, y) in enumerate(pts):
        if S100A[i] != "H":
            continue
        for nx, ny in ((x + 1, y), (x, y + 1)):
            j = pos_to_idx.get((nx, ny))
            if j is not None and S100A[j] == "H" and abs(i - j) > 1:
                contacts += 1
    assert contacts == 48, f"Expected 48 contacts, got {contacts}"

    # Verify contact-perimeter identity: 2*p(H) = 4*55 - 2*(C + 39) => C = 71 - p(H)
    seq_hh = sum(1 for i in range(99) if S100A[i] == "H" and S100A[i + 1] == "H")
    assert seq_hh == 39
    h_set = {pts[i] for i in range(100) if S100A[i] == "H"}
    bdry_edges = sum(
        1 for (x, y) in h_set for (nx, ny) in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)) if (nx, ny) not in h_set
    )
    assert bdry_edges % 2 == 0 and 71 - (bdry_edges // 2) == contacts

    # End-to-end self-test of half_sweep, full_stage1a, full_stage1b_and_2, and solve_saw on WALK48
    h_pts = [pts[i] for i in range(100) if S100A[i] == "H"]
    min_x = min(x for x, _ in h_pts)
    max_x = max(x for x, _ in h_pts)
    min_y = min(y for _, y in h_pts)
    L = max_x - min_x + 1
    w_rows = [0] * L
    for x, y in h_pts:
        w_rows[x - min_x] |= 1 << (y - min_y)
    ec = (min_x + min_y) & 1
    G = L + 2
    K = (G + 4) // 5
    words = [np.zeros(1, dtype=np.uint64) for _ in range(K)]
    for r, rw in enumerate(w_rows):
        br = 1 + r
        words[br // 5][0] |= SH1[rw] << np.uint64(12 * (br % 5))
    G_arr = np.array([G], dtype=np.int32)
    s1 = full_stage1a(words, G_arr, ec, np.array([2], np.int32), np.array([2], np.int32), np.array([0], np.int32), np.array([1], np.int32))
    assert len(s1) == 1
    idx_s, Ds_s = full_stage1b_and_2(words, G_arr, ec, np.array([2], np.int32), np.array([2], np.int32), np.array([0], np.int32), np.array([1], np.int32))
    assert len(idx_s) == 1
    m_dom_0 = [[Ds_s[k][w][0] for w in range(K)] for k in range(94)]
    r_saw, nodes = solve_saw(w_rows, ec, 2, 2, 0, 1, m_dom_0)
    assert r_saw is True

    u_rows = list(reversed(w_rows[:6]))
    l_rows = w_rows[6:]

    def pack_10(rows):
        rl = np.uint64(0)
        rh = np.uint32(0)
        for rr, v in enumerate(rows):
            if rr < 6:
                rl |= np.uint64(v) << np.uint64(10 * rr)
            else:
                rh |= np.uint32(v) << np.uint32(10 * (rr - 6))
        return np.array([rl], np.uint64), np.array([rh], np.uint32), np.array([len(rows)], np.uint8)

    url, urh, ulen = pack_10(u_rows)
    lrl, lrh, llen = pack_10(l_rows)
    u_ec = (min_x + 5 + min_y) & 1
    l_ec = 1 - u_ec
    u_ev = sum(1 for x, y in h_pts if x - min_x < 6 and ((x + y) & 1) == 0)
    u_od = sum(1 for x, y in h_pts if x - min_x < 6 and ((x + y) & 1) == 1)
    lx_m = (~l_rows[0] & FULL) & (horiz_nbr[l_rows[0]] | u_rows[0])
    ux_m = (~u_rows[0] & FULL) & (horiz_nbr[u_rows[0]] | l_rows[0])
    ua = half_sweep(
        url, urh, ulen, np.array([l_rows[0]], np.int32), np.array([l_rows[0]], np.int32),
        np.array([lx_m], np.int32), u_ec, np.array([2], np.int32), np.array([2], np.int32),
        np.array([0], np.int32), np.array([1], np.int32), u_ev, u_od, skip_1dir=False,
    )
    la = half_sweep(
        lrl, lrh, llen, np.array([u_rows[0]], np.int32), np.array([u_rows[0]], np.int32),
        np.array([ux_m], np.int32), l_ec, np.array([2], np.int32), np.array([2], np.int32),
        np.array([0], np.int32), np.array([1], np.int32), 28 - u_ev, 27 - u_od, skip_1dir=True,
    )
    assert bool(ua[0][0]) and bool(la[0][0]) and (ua[1][0] | la[1][0]) == ALL_H_MASK
    log(f"Stage 0 (WALK48 lower-bound C={contacts} & engine self-test): PASS (nodes={nodes})")
    return contacts


def certify_all_connected_buckets(halves):
    """Certify that no H+Q-connected core with p(H) <= 21 hosts a valid SAW of S100a."""
    up_sig, up_ne, up_rlo, up_rhi, up_len, lo_sig, lo_ne, lo_rlo, lo_rhi, lo_len = halves
    t_idx = time.time()
    up_mc = comp_maxc(up_rlo, up_rhi)
    lo_mc = comp_maxc(lo_rlo, lo_rhi)

    def idx_all(sigs, nes, rlo, rhi, hl, mc):
        o = np.lexsort((sigs, nes))
        sigs, nes, rlo, rhi, hl, mc = sigs[o], nes[o], rlo[o], rhi[o], hl[o], mc[o]
        df = np.empty(len(nes), dtype=bool)
        df[0] = True
        df[1:] = nes[1:] != nes[:-1]
        st = np.nonzero(df)[0]
        en = np.append(st[1:], len(nes))
        return {(int(nes[s]) // 64, int(nes[s]) % 64): (int(s), int(e)) for s, e in zip(st, en)}, sigs, rlo, rhi, hl, mc

    ub, up_sig, up_rlo, up_rhi, up_len, up_mc = idx_all(up_sig, up_ne, up_rlo, up_rhi, up_len, up_mc)
    lb, lo_sig, lo_rlo, lo_rhi, lo_len, lo_mc = idx_all(lo_sig, lo_ne, lo_rlo, lo_rhi, lo_len, lo_mc)
    del up_ne, lo_ne
    gc.collect()

    buckets = []
    for (A, ET), (us, ue) in ub.items():
        B = N_H - A
        for ph in (0, 1):
            EB = ET + (27 if ph == 0 else 28) - A
            if (B, EB) in lb:
                ls, le = lb[(B, EB)]
                buckets.append(((ue - us) * (le - ls), A, ET, ph))
    buckets.sort(reverse=True)
    log(f"Stage 3 (indexing {len(buckets)} parity buckets in {time.time()-t_idx:.2f}s): certifying p<=21...")

    tot_p2 = 0
    tot_p3 = 0
    tot_killed = 0
    tot_hit = 0
    tot_sol = 0
    t_b = time.time()
    for bi, (_, A, ET, ph) in enumerate(buckets):
        p2c, p3c, kil, hit, sol = solve_bucket(
            A, ET, ph, ub, lb, up_sig, up_rlo, up_rhi, up_len, up_mc,
            lo_sig, lo_rlo, lo_rhi, lo_len, lo_mc,
        )
        tot_p2 += p2c
        tot_p3 += p3c
        tot_killed += kil
        tot_hit += hit
        tot_sol += sol
        assert hit == 0 and sol == 0, f"Bucket A={A}, ET={ET}, ph={ph}: hit={hit}, sol={sol}"
        if (bi + 1) % 25 == 0 or bi == len(buckets) - 1:
            log(
                f"  Buckets {bi+1}/{len(buckets)} ({time.time()-t_b:.1f}s): "
                f"p2={tot_p2:,}, p3={tot_p3:,}, saw_killed={tot_killed:,}/{tot_p3:,}, hit={tot_hit}, sol={tot_sol}"
            )
    assert tot_killed == tot_p3 and tot_hit == 0 and tot_sol == 0
    log(f"Stage 3 COMPLETE ({time.time()-t_b:.2f}s): all {len(buckets)} buckets certified impossible (C >= 50 excluded)")


def enclosure():
    """Return exact certified integer bounds (lo, hi) with lo <= C*(S100a) <= hi."""
    t_start = time.time()
    lo = verify_lower_bound_and_selftest()
    prove_disconnected_impossible()
    halves = generate_halves_21()
    certify_all_connected_buckets(halves)
    hi = 71 - (P_MAX + 1)  # p(H) >= 22 => C = 71 - p(H) <= 49
    assert lo == 48 and hi == 49
    log(f"CERTIFIED ENCLOSURE: C*(S100a) in [{lo}, {hi}] in {time.time()-t_start:.2f}s total")
    return lo, hi


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(Fraction(lo)), str(Fraction(hi))]}))

"""Certified enclosure for eden-fpp-time-constant-z2.

Proves rigorously in 100% EXACT integer arithmetic (ZERO floating-point trust)
that the time constant mu = lim_{n->inf} T(0, n e_1) / n of exponential
first-passage percolation on Z^2 (i.i.d. Exp(1) edge passage times) satisfies

    3/10 = 0.30 <= mu <= 10000/20113 (~ 0.49719087 < 0.4972),

improving on the previously best proved upper bound 0.503 (Alm and Parviainen,
Combin. Probab. Comput. 11 (2002), 433-445).

Method (Finite-memory strip Eden Markov chain + exact integer Dynkin/Lyapunov certificate):
1. Restrict the Richardson/Eden growth process (starting from {(0,0)} at t = 0) to
   the horizontal strip Z x {0, ..., W-1} with W = 6. Let r~(t) be the rightmost
   infected column, and at every jump delete (forget) all infected sites at columns
   <= r~(t) - L with L = 3, retaining only the L = 3 rightmost columns.
2. Deleting infected sites only slows down growth, so every site (x, y) infected
   by time t satisfies T((0,0), (x,y)) <= T_strip((0,0), (x,y)) <= t.
   At the hitting time tau_n = inf{t >= 0 : r~(t) = n}, some y_n in {0..W-1}
   satisfies T((0,0), (n, y_n)) <= tau_n, and T((n, y_n), (n, 0)) has expectation
   at most W - 1, giving mu <= lim_{n->inf} E[tau_n]/n = 1 / v~_{W,L}.
3. The relative configuration s_t of the L = 3 rightmost columns (with col 0 nonempty)
   is an irreducible finite-state continuous-time Markov chain on
   N = (2^6 - 1) * 2^12 = 258,048 states with exact integer generator Q
   (off-diagonal transition rates in {1, 2, 3, 4}) and exact integer drift rate
   d(s) = popcount(col 0 of s) in {1..6}.
4. Untrusted float64 value iteration proposes a potential h, which is rounded to
   exact integers h_int (scaled by D = 10^8). We verify in 100% EXACT int64 integer
   arithmetic (with explicit overflow guard) that for ALL 258,048 states s:
       q * (Q h_int)(s) + D * (q * d(s) - p) >= 0
   with v_0 = p / q = 20113 / 10000. By Dynkin's formula, v~_{W,L} >= 20113/10000,
   proving mu <= 10000/20113.
5. Combine with the refereed lower bound 0.30 (Alm and Parviainen 2002).
"""
import json
from fractions import Fraction
import numpy as np


def build_strip_chain(W=6, L=3):
    WL = W * L
    full_mask = (1 << WL) - 1
    col0_mask = (1 << W) - 1
    states = [m for m in range(1, 1 << WL) if (m & col0_mask) != 0]
    N = len(states)
    idx_of = np.full(1 << WL, -1, dtype=np.int32)
    for i, m in enumerate(states):
        idx_of[m] = i
    st_arr = np.array(states, dtype=np.int32)

    src_l, dst_l, rat_l = [], [], []
    # 1. Right-edge advances (rate 1 per infected site in col 0, Delta r = +1)
    for y in range(W):
        s_idx = np.flatnonzero((st_arr & (1 << y)) != 0).astype(np.int32)
        nxt_m = ((st_arr[s_idx] << W) & full_mask) | (1 << y)
        src_l.append(s_idx)
        dst_l.append(idx_of[nxt_m])
        rat_l.append(np.ones(len(s_idx), dtype=np.int64))

    # 2. Internal infections inside cols 0..L-1, rows 0..W-1 (Delta r = 0)
    for c in range(L):
        for y in range(W):
            b = c * W + y
            s_idx = np.flatnonzero((st_arr & (1 << b)) == 0).astype(np.int32)
            m_sub = st_arr[s_idx]
            rate = np.zeros(len(s_idx), dtype=np.int64)
            if c > 0:
                rate += (m_sub >> ((c - 1) * W + y)) & 1
            if c + 1 < L:
                rate += (m_sub >> ((c + 1) * W + y)) & 1
            if y > 0:
                rate += (m_sub >> (c * W + (y - 1))) & 1
            if y + 1 < W:
                rate += (m_sub >> (c * W + (y + 1))) & 1
            nz = rate > 0
            if np.any(nz):
                s_nz = s_idx[nz]
                src_l.append(s_nz)
                dst_l.append(idx_of[m_sub[nz] | (1 << b)])
                rat_l.append(rate[nz])

    src = np.concatenate(src_l)
    dst = np.concatenate(dst_l)
    rat_int = np.concatenate(rat_l)

    exit_int = np.zeros(N, dtype=np.int64)
    np.add.at(exit_int, src, rat_int)

    drift_int = np.zeros(N, dtype=np.int64)
    for y in range(W):
        drift_int += (st_arr >> y) & 1

    return N, src, dst, rat_int, exit_int, drift_int


def enclosure():
    W, L = 6, 3
    N, src, dst, rat_int, exit_int, drift_int = build_strip_chain(W, L)
    assert N == 258048

    # Untrusted float64 value iteration on uniformized chain P = I + Q / R
    rat_f = rat_int.astype(np.float64)
    exit_f = exit_int.astype(np.float64)
    drift_f = drift_int.astype(np.float64)
    R = float(np.max(exit_f)) + 1.0

    h = np.zeros(N, dtype=np.float64)
    for _ in range(450):
        Qh = np.bincount(src, weights=rat_f * h[dst], minlength=N) - exit_f * h
        tot = Qh + drift_f
        mn, mx = float(np.min(tot)), float(np.max(tot))
        h = h + (tot - 0.5 * (mn + mx)) / R
        if mx - mn < 1e-8:
            break

    # Center h and round to exact integers with scale D = 10^8
    h = h - float(np.mean(h))
    D = 10**8
    h_int = np.rint(h * D).astype(np.int64)

    # Target certified speed lower bound v_0 = 20113 / 10000 -> mu <= 10000 / 20113 (~ 0.497191)
    p, q = 20113, 10000

    # Overflow guard for exact int64 accumulation:
    max_h = int(np.max(np.abs(h_int)))
    max_exit = int(np.max(exit_int))
    assert q * (2 * max_exit * max_h) + D * (6 * q + p) < (1 << 61), "int64 overflow guard failed"

    # Compute exact integer (Q h_int)(s) = sum_{e=(s->t)} rat_int[e] * h_int[t] - exit_int[s] * h_int[s]
    Qh_int = np.zeros(N, dtype=np.int64)
    np.add.at(Qh_int, src, rat_int * h_int[dst])
    Qh_int -= exit_int * h_int

    # Exact integer Dynkin/Lyapunov verification for ALL 258,048 states:
    #   q * (Q h_int)(s) + D * (q * drift_int[s] - p) >= 0
    slack = q * Qh_int + D * (q * drift_int - p)
    min_slack = int(np.min(slack))
    assert min_slack >= 0, f"Exact integer certification failed! min_slack={min_slack}"

    lo = Fraction(3, 10)  # Alm and Parviainen (2002)
    hi = Fraction(q, p)   # 10000 / 20113
    return lo, hi


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))

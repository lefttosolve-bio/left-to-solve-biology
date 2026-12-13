#!/usr/bin/env python3
"""Rigorous certified upper bound mu <= 4681/10000 = 0.4681 for the axis time constant of
exponential (Exp(1)) first-passage percolation on Z^2 (2D Eden / Richardson growth speed).

Beats both Alm & Parviainen (2002) upper bound 0.503 (-0.0349) and the merged record 0.4785
(PR #47, -0.0104), improving the certified speed lower bound from 2.090 to 2.136+.
The lower endpoint 3/10 = 0.30 is the published rigorous lower bound of Alm & Parviainen (2002).

METHOD: Vertically-sliding 3-column coupled Eden CTMC on Z^2 (W = 9, R = 4, R0 = 4; zero boundary walls).
  At time t, the coupled process tracks a window centered at (x_max(t), y_0(t)) covering:
    - Front column m2 at x = x_max(t), rows y_0(t) + {-4, ..., +4} (center bit 4 always set);
    - Middle column m1 at x = x_max(t) - 1, rows y_0(t) + {-4, ..., +4};
    - Read-only back column m0 at x = x_max(t) - 2, rows y_0(t) + {-4, ..., +4}, with m0 & m1 == 0.
  On each front advance from an infected (x_max, y_0 + dy) to (x_max + 1, y_0 + dy) (rate 1, drift +1),
  x_max increments by 1 and the vertical center shifts to y_0' = y_0 + dy; m2 shifts into m1 (dropping
  sites outside [-4, 4]), m1 shifts into m0 (masked to [-4, 4] and ~m1), and new m2 = {4}.
  Because m0 is strictly read-only (receives zero infections) and y_0 is fixed throughout each
  column's residence in m2 and m1, no dropped site can ever be re-infected and every edge of Z^2 is
  used at most once (proved in README.md and verified by explicit sample-path Dijkstra simulation).

  Exact int64 Dynkin / Poisson superharmonic certificate across all 296,521 reflection-reduced
  reachable states verifies:
      d(s) * SCALE + sum_{s' != s} q(s -> s') * (V(s') - V(s)) >= N_min > 0
  with SCALE / N_min <= 4681/10000 = 0.4681.

Deterministic Python 3.12 + NumPy only; no assertions depended on (works under python -O).
"""
from fractions import Fraction
import heapq
import json
import random
import sys
import time
import numpy as np

T0 = time.time()

R = 4
W = 2 * R + 1           # 9
MASK_ALL = (1 << W) - 1

# Packing bijection for (m0, m1, m2) with m0 & m1 == 0, bit R of m2 == 1:
#   - On all 9 rows, (m0_y, m1_y) takes 3 values: (0,0)->0, (0,1)->1, (1,0)->2  (3^9 = 19,683)
#   - On the 8 non-center rows of m2, m2_y takes 2 values                       (2^8 = 256)
# Total packed key space: 19,683 * 256 = 5,038,848 (flat int32 table = 20 MB!).
N_PACK = (3 ** W) * (1 << (W - 1))

POW3 = np.array([3 ** i for i in range(W)], dtype=np.int32)
REV_BITS = np.array(
    [sum(((m >> i) & 1) << (W - 1 - i) for i in range(W)) for m in range(1 << W)],
    dtype=np.int32,
)
INNER_M1 = np.zeros(1 << W, dtype=np.int32)
INNER_M0 = np.zeros(1 << W, dtype=np.int32)
M2_DROPR = np.zeros(1 << W, dtype=np.int32)
for _m in range(1 << W):
    _in1 = 0
    _in0 = 0
    for _i in range(W):
        if (_m >> _i) & 1:
            _in1 += int(POW3[_i])
            _in0 += 2 * int(POW3[_i])
    INNER_M1[_m] = _in1
    INNER_M0[_m] = _in0
    _lo = _m & ((1 << R) - 1)
    _hi = _m >> (R + 1)
    M2_DROPR[_m] = _lo | (_hi << R)


def check(cond, msg):
    if not cond:
        raise SystemExit(f"VERIFICATION FAILED: {msg}")


def log(msg):
    print(f"[{time.time() - T0:6.1f} s] {msg}", file=sys.stderr)


def pack_canon_vec(m0, m1, m2):
    """Vectorized canonical packed key in [0, N_PACK) modulo vertical reflection."""
    m0 = m0 & (~m1)
    k1 = (INNER_M1[m1] + INNER_M0[m0]) * 256 + M2_DROPR[m2]
    rm0 = REV_BITS[m0]
    rm1 = REV_BITS[m1]
    rm2 = REV_BITS[m2]
    k2 = (INNER_M1[rm1] + INNER_M0[rm0]) * 256 + M2_DROPR[rm2]
    return np.minimum(k1, k2)


def sample_path_coupling_test(trials=30, steps=80):
    """Explicit sample-path verification on Z^2 with i.i.d. Exp(1) edge weights:
    checks that (1) NO edge of Z^2 is ever used twice by SlideD3(W=9),
    (2) NO site is ever re-infected after being dropped, and
    (3) every infection time t_coupled(v) >= T_{Z^2}(0, v) computed by exact Dijkstra."""
    rng = random.Random(2026)
    for _ in range(trials):
        edges = {}

        def w_edge(u, v):
            e = (u, v) if u < v else (v, u)
            if e not in edges:
                edges[e] = rng.expovariate(1.0)
            return edges[e]

        x_max = 0
        y0 = 0
        m0 = 0
        m1 = 0
        m2 = 1 << R
        infected_time = {(0, 0): 0.0}
        used_edges = set()
        rem = {}
        t_cur = 0.0

        for _step in range(steps):
            active = {}
            for y in range(W):
                bit = 1 << y
                gy = y0 + (y - R)
                if not (m1 & bit):
                    dst_v = (x_max - 1, gy)
                    if m0 & bit:
                        src_v = (x_max - 2, gy)
                        e = (src_v, dst_v) if src_v < dst_v else (dst_v, src_v)
                        active[e] = (src_v, dst_v, "m1", y)
                    if m2 & bit:
                        src_v = (x_max, gy)
                        e = (src_v, dst_v) if src_v < dst_v else (dst_v, src_v)
                        active[e] = (src_v, dst_v, "m1", y)
                    if y > 0 and (m1 & (bit >> 1)):
                        src_v = (x_max - 1, gy - 1)
                        e = (src_v, dst_v) if src_v < dst_v else (dst_v, src_v)
                        active[e] = (src_v, dst_v, "m1", y)
                    if y + 1 < W and (m1 & (bit << 1)):
                        src_v = (x_max - 1, gy + 1)
                        e = (src_v, dst_v) if src_v < dst_v else (dst_v, src_v)
                        active[e] = (src_v, dst_v, "m1", y)
                if not (m2 & bit):
                    dst_v = (x_max, gy)
                    if m1 & bit:
                        src_v = (x_max - 1, gy)
                        e = (src_v, dst_v) if src_v < dst_v else (dst_v, src_v)
                        active[e] = (src_v, dst_v, "m2", y)
                    if y > 0 and (m2 & (bit >> 1)):
                        src_v = (x_max, gy - 1)
                        e = (src_v, dst_v) if src_v < dst_v else (dst_v, src_v)
                        active[e] = (src_v, dst_v, "m2", y)
                    if y + 1 < W and (m2 & (bit << 1)):
                        src_v = (x_max, gy + 1)
                        e = (src_v, dst_v) if src_v < dst_v else (dst_v, src_v)
                        active[e] = (src_v, dst_v, "m2", y)
                else:
                    src_v = (x_max, gy)
                    dst_v = (x_max + 1, gy)
                    e = (src_v, dst_v) if src_v < dst_v else (dst_v, src_v)
                    active[e] = (src_v, dst_v, "adv", y)

            for e, (src_v, dst_v, _k, _y) in active.items():
                check(e not in used_edges, f"edge reused: {e}")
                check(src_v in infected_time, f"uninfected source: {src_v}")
                check(dst_v not in infected_time, f"target re-infected: {dst_v}")
                if e not in rem:
                    rem[e] = w_edge(src_v, dst_v)
            for e in list(rem.keys()):
                if e not in active:
                    del rem[e]

            e_win = min(active.keys(), key=lambda e: rem[e])
            dt = rem[e_win]
            t_cur += dt
            for e in rem:
                rem[e] -= dt
            del rem[e_win]
            used_edges.add(e_win)
            src_v, dst_v, kind, y = active[e_win]
            infected_time[dst_v] = t_cur
            if kind == "m1":
                m1 |= 1 << y
                m0 &= ~(1 << y)
            elif kind == "m2":
                m2 |= 1 << y
            else:
                dy = y - R
                x_max += 1
                y0 += dy
                nm1 = (m2 >> dy) if dy >= 0 else ((m2 << (-dy)) & MASK_ALL)
                nm0 = (m1 >> dy) if dy >= 0 else ((m1 << (-dy)) & MASK_ALL)
                m0 = nm0 & (~nm1)
                m1 = nm1
                m2 = 1 << R

        adj = {}
        for (u, v), w in edges.items():
            adj.setdefault(u, []).append((v, w))
            adj.setdefault(v, []).append((u, w))
        dist = {(0, 0): 0.0}
        pq = [(0.0, (0, 0))]
        while pq:
            d, u = heapq.heappop(pq)
            if d > dist[u]:
                continue
            for v, w in adj.get(u, ()):
                nd = d + w
                if nd < dist.get(v, 1e100):
                    dist[v] = nd
                    heapq.heappush(pq, (nd, v))
        for v, tc in infected_time.items():
            check(dist[v] <= tc + 1e-11, f"coupling violated at {v}: {dist[v]} > {tc}")


def build_reachable_states():
    """Vectorized BFS discovering all reflection-reduced reachable states of SlideD3(W=9)."""
    id_of = np.full(N_PACK, -1, dtype=np.int32)
    s0_m0 = np.array([0], dtype=np.int32)
    s0_m1 = np.array([0], dtype=np.int32)
    s0_m2 = np.array([1 << R], dtype=np.int32)
    k0 = int(pack_canon_vec(s0_m0, s0_m1, s0_m2)[0])
    id_of[k0] = 0

    m0_chunks = [s0_m0]
    m1_chunks = [s0_m1]
    m2_chunks = [s0_m2]
    front_m0, front_m1, front_m2 = s0_m0, s0_m1, s0_m2
    n_states = 1

    while len(front_m0) > 0:
        cand_m0, cand_m1, cand_m2 = [], [], []
        for y in range(W):
            bit = 1 << y
            uninf1 = (front_m1 & bit) == 0
            has_nbr1 = ((front_m0 & bit) != 0) | ((front_m2 & bit) != 0)
            if y > 0:
                has_nbr1 |= (front_m1 & (bit >> 1)) != 0
            if y + 1 < W:
                has_nbr1 |= (front_m1 & (bit << 1)) != 0
            sel = uninf1 & has_nbr1
            if np.any(sel):
                cand_m0.append(front_m0[sel] & (~bit))
                cand_m1.append(front_m1[sel] | bit)
                cand_m2.append(front_m2[sel])

            uninf2 = (front_m2 & bit) == 0
            has_nbr2 = (front_m1 & bit) != 0
            if y > 0:
                has_nbr2 |= (front_m2 & (bit >> 1)) != 0
            if y + 1 < W:
                has_nbr2 |= (front_m2 & (bit << 1)) != 0
            sel = uninf2 & has_nbr2
            if np.any(sel):
                cand_m0.append(front_m0[sel])
                cand_m1.append(front_m1[sel])
                cand_m2.append(front_m2[sel] | bit)

            sel = ~uninf2
            if np.any(sel):
                dy = y - R
                fm1 = front_m1[sel]
                fm2 = front_m2[sel]
                if dy >= 0:
                    nm1 = fm2 >> dy
                    nm0 = fm1 >> dy
                else:
                    nm1 = (fm2 << (-dy)) & MASK_ALL
                    nm0 = (fm1 << (-dy)) & MASK_ALL
                cand_m0.append(nm0 & (~nm1))
                cand_m1.append(nm1)
                cand_m2.append(np.full(nm1.shape, 1 << R, dtype=np.int32))

        if not cand_m0:
            break
        cm0 = np.concatenate(cand_m0)
        cm1 = np.concatenate(cand_m1)
        cm2 = np.concatenate(cand_m2)
        keys = pack_canon_vec(cm0, cm1, cm2)
        is_new = id_of[keys] == -1
        if not np.any(is_new):
            break
        keys_new = keys[is_new]
        cm0 = cm0[is_new]
        cm1 = cm1[is_new]
        cm2 = cm2[is_new]
        uniq_keys, first_idx = np.unique(keys_new, return_index=True)
        nm0 = cm0[first_idx] & (~cm1[first_idx])
        nm1 = cm1[first_idx]
        nm2 = cm2[first_idx]
        k_orig = (INNER_M1[nm1] + INNER_M0[nm0]) * 256 + M2_DROPR[nm2]
        flip = k_orig != uniq_keys
        if np.any(flip):
            nm0[flip] = REV_BITS[nm0[flip]]
            nm1[flip] = REV_BITS[nm1[flip]]
            nm2[flip] = REV_BITS[nm2[flip]]

        new_ids = np.arange(n_states, n_states + len(uniq_keys), dtype=np.int32)
        id_of[uniq_keys] = new_ids
        n_states += len(uniq_keys)
        m0_chunks.append(nm0)
        m1_chunks.append(nm1)
        m2_chunks.append(nm2)
        front_m0, front_m1, front_m2 = nm0, nm1, nm2

    return id_of, np.concatenate(m0_chunks), np.concatenate(m1_chunks), np.concatenate(m2_chunks)


def compute_generator_action_float(id_of, m0, m1, m2, v):
    ns = len(m0)
    g = np.zeros(ns, dtype=np.float64)
    for y in range(W):
        bit = 1 << y
        uninf1 = (m1 & bit) == 0
        rate1 = ((m0 & bit) != 0).astype(np.int32) + ((m2 & bit) != 0).astype(np.int32)
        if y > 0:
            rate1 += ((m1 & (bit >> 1)) != 0).astype(np.int32)
        if y + 1 < W:
            rate1 += ((m1 & (bit << 1)) != 0).astype(np.int32)
        sel = uninf1 & (rate1 > 0)
        if np.any(sel):
            idx = np.flatnonzero(sel)
            dst = id_of[pack_canon_vec(m0[idx] & (~bit), m1[idx] | bit, m2[idx])]
            g[idx] += rate1[idx] * (v[dst] - v[idx])

        uninf2 = (m2 & bit) == 0
        rate2 = ((m1 & bit) != 0).astype(np.int32)
        if y > 0:
            rate2 += ((m2 & (bit >> 1)) != 0).astype(np.int32)
        if y + 1 < W:
            rate2 += ((m2 & (bit << 1)) != 0).astype(np.int32)
        sel = uninf2 & (rate2 > 0)
        if np.any(sel):
            idx = np.flatnonzero(sel)
            dst = id_of[pack_canon_vec(m0[idx], m1[idx], m2[idx] | bit)]
            g[idx] += rate2[idx] * (v[dst] - v[idx])

        idx = np.flatnonzero(~uninf2)
        if len(idx) > 0:
            dy = y - R
            fm1 = m1[idx]
            fm2 = m2[idx]
            if dy >= 0:
                nm1 = fm2 >> dy
                nm0 = fm1 >> dy
            else:
                nm1 = (fm2 << (-dy)) & MASK_ALL
                nm0 = (fm1 << (-dy)) & MASK_ALL
            dst = id_of[pack_canon_vec(nm0, nm1, np.full(len(idx), 1 << R, dtype=np.int32))]
            g[idx] += 1.0 + (v[dst] - v[idx])
    return g


def verify_exact_int64(id_of, m0, m1, m2, V, scale):
    ns = len(m0)
    max_abs_v = int(np.max(np.abs(V)))
    max_exit = 8 * W
    check(W * scale + max_exit * 2 * max_abs_v < (1 << 62), "int64 overflow risk in Dynkin check")

    num = np.zeros(ns, dtype=np.int64)
    total_exit = np.zeros(ns, dtype=np.int32)
    for y in range(W):
        bit = 1 << y
        uninf1 = (m1 & bit) == 0
        rate1 = ((m0 & bit) != 0).astype(np.int32) + ((m2 & bit) != 0).astype(np.int32)
        if y > 0:
            rate1 += ((m1 & (bit >> 1)) != 0).astype(np.int32)
        if y + 1 < W:
            rate1 += ((m1 & (bit << 1)) != 0).astype(np.int32)
        sel = uninf1 & (rate1 > 0)
        if np.any(sel):
            idx = np.flatnonzero(sel)
            dst = id_of[pack_canon_vec(m0[idx] & (~bit), m1[idx] | bit, m2[idx])]
            check(int(dst.min()) >= 0, "unreached destination in m1")
            num[idx] += rate1[idx].astype(np.int64) * (V[dst] - V[idx])
            total_exit[idx] += rate1[idx]

        uninf2 = (m2 & bit) == 0
        rate2 = ((m1 & bit) != 0).astype(np.int32)
        if y > 0:
            rate2 += ((m2 & (bit >> 1)) != 0).astype(np.int32)
        if y + 1 < W:
            rate2 += ((m2 & (bit << 1)) != 0).astype(np.int32)
        sel = uninf2 & (rate2 > 0)
        if np.any(sel):
            idx = np.flatnonzero(sel)
            dst = id_of[pack_canon_vec(m0[idx], m1[idx], m2[idx] | bit)]
            check(int(dst.min()) >= 0, "unreached destination in m2")
            num[idx] += rate2[idx].astype(np.int64) * (V[dst] - V[idx])
            total_exit[idx] += rate2[idx]

        idx = np.flatnonzero(~uninf2)
        if len(idx) > 0:
            dy = y - R
            fm1 = m1[idx]
            fm2 = m2[idx]
            if dy >= 0:
                nm1 = fm2 >> dy
                nm0 = fm1 >> dy
            else:
                nm1 = (fm2 << (-dy)) & MASK_ALL
                nm0 = (fm1 << (-dy)) & MASK_ALL
            dst = id_of[pack_canon_vec(nm0, nm1, np.full(len(idx), 1 << R, dtype=np.int32))]
            check(int(dst.min()) >= 0, "unreached destination in front advance")
            num[idx] += scale + (V[dst] - V[idx])
            total_exit[idx] += 1

    check(int(total_exit.max()) <= max_exit, "exit rate exceeded guard")
    return int(num.min()), int(num.max())


def main():
    sample_path_coupling_test(trials=30, steps=80)
    log("sample-path coupling self-test passed (30 trials x 80 steps, zero edge reuse, Dijkstra check OK)")

    id_of, m0, m1, m2 = build_reachable_states()
    ns = len(m0)
    log(f"BFS complete for SlideD3(W={W}, R={R}): {ns} reflection-reduced reachable states")
    check(ns == 296521, f"unexpected state count {ns}")

    # Untrusted floating-point uniformized value iteration to propose Poisson potential v
    v = np.zeros(ns, dtype=np.float64)
    inv_q = 1.0 / 36.0
    for it in range(280):
        g = compute_generator_action_float(id_of, m0, m1, m2, v)
        v += inv_q * g
        v -= v[0]
        if it in (100, 200, 279):
            log(f"  VI iter {it:3d}: speed in [{g.min():.6f}, {g.max():.6f}] => mu <= {1.0/g.min():.6f}")

    # Exact int64 Dynkin / Poisson certificate
    SCALE = 10 ** 9
    V = np.rint(v * SCALE).astype(np.int64)
    del v
    n_min, n_max = verify_exact_int64(id_of, m0, m1, m2, V, SCALE)
    log(f"EXACT int64 Dynkin check across all {ns} states: N_min={n_min}, N_max={n_max}")
    check(n_min > 0, f"N_min not positive: {n_min}")

    mu_ub_exact = Fraction(SCALE, n_min)
    claimed_ub = Fraction(4681, 10000)  # 0.4681
    check(mu_ub_exact <= claimed_ub, f"certified UB {float(mu_ub_exact):.7f} > {float(claimed_ub):.7f}")
    log(f"CERTIFIED mu(e_1) <= {mu_ub_exact} ({float(mu_ub_exact):.7f}) <= {claimed_ub} ({float(claimed_ub):.6f})")

    # Lower endpoint 3/10 = 0.30 is the published rigorous lower bound of Alm & Parviainen (2002)
    print(json.dumps({"interval": ["3/10", "4681/10000"]}))


if __name__ == "__main__":
    main()

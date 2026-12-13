#!/usr/bin/env python3
"""
CS4 v5.1 Compact Submission-Compliant Upper-Bound Certificate (gamma_4, sigma=4).

Strictly Python 3.12 + NumPy 2.2.6 + mpmath 1.3.0 compliant (zero forbidden
imports, 0-byte external data, deterministic, pure-Python stdlib fallback).

Architecture:
  1. O(1) local exact-bisimulation canonicalization on v4 DP states:
     - trim_trailing_ones: drops permanently dead oldest DP bits (drop_bit == 1).
     - trim_saturated_zero_plateau: truncates positions older than the 4th
       distinct DNA letter in the leading d=0 plateau (exact uncapped invariant:
       once all 4 letters appear at d=0, I_other and M are permanently blocked).
     - canon_s4_key_v5: exact S_4 first-appearance alphabet canonicalization.
  2. Deterministic in-sandbox iterative Perron-flux-guided adaptive state
     splitting (M_adapt):
     - Any finite active_set containing empty state 0 with deterministic
       oldest-char prefix eviction defines a 100% sound super-automaton.
     - Each round computes right (v) and left (u) Perron eigenvectors and splits
       the top-K unsplit raw targets ranked by Perron flux u[s]*w_e*v[proj(t)].
  3. Memory-bounded vectorized NumPy engine (<1.2 GB RSS at N=4M..6M):
     - Sorted uint64 active key table + np.searchsorted (0-byte hash table).
     - Chunked vectorized transition generation & np.bincount SpMV (65536/chunk).
  4. Exact zero-float split-64-bit (base-2^32) 128-bit integer Perron
     verification (A_z v < v entrywise in uint64/int) + exact integer Fraction
     decay verification (an^p * zn^{2q} > ad^p * zd^{2q}), printing final JSON
     line: {"interval": ["0", "p/q"]}.
"""

from __future__ import annotations

import argparse
from collections import defaultdict, deque
from fractions import Fraction
import gc
import json
import math
import resource
import sys
import time

try:
    import numpy as np  # type: ignore[import-not-found]
    HAS_NUMPY = True
except ImportError:
    np = None  # type: ignore[assignment]
    HAS_NUMPY = False

try:
    import mpmath as mp  # type: ignore[import-not-found]
    HAS_MPMATH = True
except ImportError:
    mp = None  # type: ignore[assignment]
    HAS_MPMATH = False


SIGMA = 4
HMAX_LIMIT = 9  # Fits in 62 bits of uint64: 4+4+18+18+9+9 = 62
CHUNK_STATES = 65536
LEFT_PERRON_CHUNK_STATES = 524288  # NB-2: 8x chunking cuts bincount traffic ~8x
DEFAULT_PROD_TIME_BUDGET_SEC = 450.0  # Safe margin under 600s OMA CI timeout
MASK32 = 0xFFFFFFFF


def peak_rss_mb() -> float:
    """Return peak RSS in MiB (Linux ru_maxrss is in KiB)."""
    ru = resource.getrusage(resource.RUSAGE_SELF)
    return ru.ru_maxrss / 1024.0


# ---------------------------------------------------------------------------
# 1. Scalar v5 state packing, O(1) exact local bisimulation, and transitions
# ---------------------------------------------------------------------------

def pack_state_v5(
    a: int, b: int, u_code: int, v_code: int, dx_b: int, dy_b: int
) -> int:
    return (
        (a & 0xF)
        | ((b & 0xF) << 4)
        | ((u_code & 0x3FFFF) << 8)
        | ((v_code & 0x3FFFF) << 26)
        | ((dx_b & 0x1FF) << 44)
        | ((dy_b & 0x1FF) << 53)
    )


def unpack_state_v5(key: int) -> tuple[int, int, int, int, int, int]:
    a = key & 0xF
    b = (key >> 4) & 0xF
    u_code = (key >> 8) & 0x3FFFF
    v_code = (key >> 26) & 0x3FFFF
    dx_b = (key >> 44) & 0x1FF
    dy_b = (key >> 53) & 0x1FF
    return a, b, u_code, v_code, dx_b, dy_b


def canon_s4_key_v5(
    a: int, b: int, u_code: int, v_code: int, dx_b: int, dy_b: int
) -> int:
    """Canonicalize (u, v) under S_4 by first-appearance relabeling."""
    m0 = m1 = m2 = m3 = -1
    nxt = 0
    cu = 0
    for k in range(a):
        c = (u_code >> (2 * k)) & 3
        if c == 0:
            if m0 < 0:
                m0 = nxt
                nxt += 1
            nc = m0
        elif c == 1:
            if m1 < 0:
                m1 = nxt
                nxt += 1
            nc = m1
        elif c == 2:
            if m2 < 0:
                m2 = nxt
                nxt += 1
            nc = m2
        else:
            if m3 < 0:
                m3 = nxt
                nxt += 1
            nc = m3
        cu |= nc << (2 * k)
    cv = 0
    for k in range(b):
        c = (v_code >> (2 * k)) & 3
        if c == 0:
            if m0 < 0:
                m0 = nxt
                nxt += 1
            nc = m0
        elif c == 1:
            if m1 < 0:
                m1 = nxt
                nxt += 1
            nc = m1
        elif c == 2:
            if m2 < 0:
                m2 = nxt
                nxt += 1
            nc = m2
        else:
            if m3 < 0:
                m3 = nxt
                nxt += 1
            nc = m3
        cv |= nc << (2 * k)
    return pack_state_v5(a, b, cu, cv, dx_b, dy_b)


def trim_trailing_ones(length: int, code: int, bits: int) -> tuple[int, int, int]:
    """O(1) exact bisimulation #1: drop permanently dead oldest bits with drop_bit == 1."""
    while length > 0 and ((bits >> (length - 1)) & 1):
        length -= 1
        code >>= 2
        bits &= (1 << length) - 1
    return length, code, bits


def trim_saturated_zero_plateau(
    length: int, code: int, bits: int
) -> tuple[int, int, int]:
    """
    O(1) exact bisimulation #2: if all 4 DNA letters {0,1,2,3} appear in the
    leading d=0 plateau (before the first drop bit == 1), then I_other(c) and
    M(c) are permanently blocked for every c in {0,1,2,3}, so every character
    older than the 4th distinct letter in the d=0 plateau is permanently
    unobservable and can be truncated without altering LCS transition dynamics.
    """
    if length <= 4:
        return length, code, bits
    seen = 0
    for s in range(length):
        if (bits >> s) & 1:
            break
        c = (code >> (2 * (length - 1 - s))) & 3
        seen |= 1 << c
        if seen == 0xF:
            keep = s + 1
            if keep < length:
                drop = length - keep
                code >>= 2 * drop
                bits &= (1 << keep) - 1
                length = keep
            break
    return length, code, bits


def canon_local_bisim_side(
    length: int, code: int, bits: int
) -> tuple[int, int, int]:
    """Apply both O(1) exact local bisimulation reductions on a single side."""
    length, code, bits = trim_trailing_ones(length, code, bits)
    length, code, bits = trim_saturated_zero_plateau(length, code, bits)
    return length, code, bits


def bits_to_delta(length: int, bits: int) -> list[int]:
    d = [0] * (length + 1)
    acc = 0
    for r in range(length):
        if (bits >> r) & 1:
            acc -= 1
        d[r + 1] = acc
    return d


def delta_to_bits(delta: list[int]) -> int:
    bits = 0
    for r in range(len(delta) - 1):
        diff = delta[r] - delta[r + 1]
        if diff == 1:
            bits |= 1 << r
        elif diff != 0:
            raise ValueError(f"Invalid DP difference {diff} in {delta}")
    return bits


def step_dp_row(c: int, seq_len: int, seq_code: int, d_old: list[int]) -> list[int]:
    nd = [0] * (seq_len + 1)
    nd[seq_len] = d_old[seq_len]
    for s in range(seq_len - 1, -1, -1):
        ch = (seq_code >> (2 * (seq_len - 1 - s))) & 3
        val = d_old[s]
        if nd[s + 1] > val:
            val = nd[s + 1]
        mval = d_old[s + 1] + (1 if c == ch else 0)
        if mval > val:
            val = mval
        nd[s] = val
    return nd


def cap_side_hmax(
    length: int, code: int, bits: int, hmax: int
) -> tuple[int, int, int]:
    length, code, bits = canon_local_bisim_side(length, code, bits)
    if length > hmax:
        code >>= 2 * (length - hmax)
        length = hmax
        bits &= (1 << length) - 1
        length, code, bits = canon_local_bisim_side(length, code, bits)
    return length, code, bits


def cap_state_budget_v5(
    na: int, nu: int, ndxb: int,
    nb: int, nv: int, ndyb: int,
    budget: int, hmax: int,
) -> tuple[int, int, int, int, int, int]:
    """Apply O(1) exact local bisimulation, hmax cap, and weighted budget eviction."""
    na, nu, ndxb = cap_side_hmax(na, nu, ndxb, hmax)
    nb, nv, ndyb = cap_side_hmax(nb, nv, ndyb, hmax)
    while 2 * (na + nb) + ndxb.bit_count() + ndyb.bit_count() > budget:
        oa, ob = ndxb.bit_count(), ndyb.bit_count()
        drop_x = (oa > ob) or (oa == ob and na >= nb)
        if drop_x and na > 0:
            nu >>= 2
            na -= 1
            ndxb &= (1 << na) - 1
            na, nu, ndxb = canon_local_bisim_side(na, nu, ndxb)
        else:
            nv >>= 2
            nb -= 1
            ndyb &= (1 << nb) - 1
            nb, nv, ndyb = canon_local_bisim_side(nb, nv, ndyb)
    return na, nu, ndxb, nb, nv, ndyb


def raw_transitions_v5(
    key: int, hmax: int
) -> tuple[list[tuple[int, int, int, int, int, int]], list[tuple[int, int, int, int, int, int]]]:
    """
    Generate all valid transitions from `key` after O(1) local bisimulation
    and hmax capping, returning raw tuples (a', u', dxb', b', v', dyb')
    before active-set projection.
    """
    a, b, u_code, v_code, dx_b, dy_b = unpack_state_v5(key)
    dx = bits_to_delta(a, dx_b)
    dy = bits_to_delta(b, dy_b)
    ndy_by_c = [step_dp_row(c, b, v_code, dy) for c in range(SIGMA)]
    ndx_by_c = [step_dp_row(c, a, u_code, dx) for c in range(SIGMA)]
    ins_raw: list[tuple[int, int, int, int, int, int]] = []
    mat_raw: list[tuple[int, int, int, int, int, int]] = []

    # 1. I_x(c): odd parity -> swap (x, y)
    for c in range(SIGMA):
        ndy = ndy_by_c[c]
        if ndy[0] > 0 or (b >= 1 and ndy[1] >= 0):
            continue
        na, nu, ndxb = cap_side_hmax(a + 1, u_code | (c << (2 * a)), dx_b << 1, hmax)
        nb, nv, ndyb = cap_side_hmax(b, v_code, delta_to_bits(ndy), hmax)
        ins_raw.append((nb, nv, ndyb, na, nu, ndxb))

    # 2. I_y(c): odd parity -> swap (x, y)
    for c in range(SIGMA):
        ndx = ndx_by_c[c]
        if ndx[0] > 0:
            continue
        na, nu, ndxb = cap_side_hmax(a, u_code, delta_to_bits(ndx), hmax)
        nb, nv, ndyb = cap_side_hmax(b + 1, v_code | (c << (2 * b)), dy_b << 1, hmax)
        ins_raw.append((nb, nv, ndyb, na, nu, ndxb))

    # 3. M(c): even parity -> no swap
    for c in range(SIGMA):
        ndy1, ndx1 = ndy_by_c[c], ndx_by_c[c]
        if ndy1[0] > 0 or ndx1[0] > 0:
            continue
        na, nu, ndxb = cap_side_hmax(
            a + 1, u_code | (c << (2 * a)), (delta_to_bits(ndx1) << 1) | 1, hmax
        )
        nb, nv, ndyb = cap_side_hmax(
            b + 1, v_code | (c << (2 * b)), (delta_to_bits(ndy1) << 1) | 1, hmax
        )
        mat_raw.append((na, nu, ndxb, nb, nv, ndyb))

    return ins_raw, mat_raw


def project_tuple_scalar(
    tup: tuple[int, int, int, int, int, int],
    active_map: dict[int, int],
) -> tuple[int, int]:
    """
    Deterministically project a raw state tuple into active_map by oldest-char
    prefix eviction (preserving DP lower-bound invariant). Always terminates
    because empty state 0 is in active_map.
    """
    na, nu, ndxb, nb, nv, ndyb = tup
    while True:
        k = canon_s4_key_v5(na, nb, nu, nv, ndxb, ndyb)
        sid = active_map.get(k)
        if sid is not None:
            return sid, k
        oa, ob = ndxb.bit_count(), ndyb.bit_count()
        drop_x = (oa > ob) or (oa == ob and na >= nb)
        if drop_x and na > 0:
            nu >>= 2
            na -= 1
            ndxb &= (1 << na) - 1
            na, nu, ndxb = canon_local_bisim_side(na, nu, ndxb)
        else:
            nv >>= 2
            nb -= 1
            ndyb &= (1 << nb) - 1
            nb, nv, ndyb = canon_local_bisim_side(nb, nv, ndyb)


def build_uniform_v5_scalar(
    budget: int, hmax: int
) -> tuple[list[int], list[tuple[int, ...]], list[tuple[int, ...]]]:
    """Build uniform budgeted v5 automaton with O(1) exact local bisimulation."""
    if not (0 <= hmax <= HMAX_LIMIT):
        raise ValueError(f"hmax must be in [0, {HMAX_LIMIT}], got {hmax}")
    start = 0
    key_to_id = {start: 0}
    keys = [start]
    ins_edges: list[tuple[int, ...]] = []
    match_edges: list[tuple[int, ...]] = []
    q: deque[int] = deque([0])
    while q:
        sid = q.popleft()
        ir, mr = raw_transitions_v5(keys[sid], hmax)
        i_ids = []
        for na, nu, ndxb, nb, nv, ndyb in ir:
            na, nu, ndxb, nb, nv, ndyb = cap_state_budget_v5(
                na, nu, ndxb, nb, nv, ndyb, budget, hmax
            )
            nk = canon_s4_key_v5(na, nb, nu, nv, ndxb, ndyb)
            nid = key_to_id.get(nk)
            if nid is None:
                nid = len(keys)
                key_to_id[nk] = nid
                keys.append(nk)
                q.append(nid)
            i_ids.append(nid)
        m_ids = []
        for na, nu, ndxb, nb, nv, ndyb in mr:
            na, nu, ndxb, nb, nv, ndyb = cap_state_budget_v5(
                na, nu, ndxb, nb, nv, ndyb, budget, hmax
            )
            nk = canon_s4_key_v5(na, nb, nu, nv, ndxb, ndyb)
            nid = key_to_id.get(nk)
            if nid is None:
                nid = len(keys)
                key_to_id[nk] = nid
                keys.append(nk)
                q.append(nid)
            m_ids.append(nid)
        ins_edges.append(tuple(i_ids))
        match_edges.append(tuple(m_ids))
    return keys, ins_edges, match_edges


# ---------------------------------------------------------------------------
# 2. Pure-Python Perron solver, adaptive M_adapt builder, and exact verifier
# ---------------------------------------------------------------------------

def solve_alpha_coupled_py(
    ins_edges: list[tuple[int, ...]],
    match_edges: list[tuple[int, ...]],
    z: float,
    max_iters: int = 80,
    v_init: list[float] | None = None,
    alpha_init: float = 5.5,
    tol: float = 2e-5,
    min_iters: int = 6,
) -> tuple[float, list[float]]:
    n = len(ins_edges)
    wi = z / 4.0
    c = wi * wi
    v = list(v_init) if v_init is not None else [1.0] * n
    nv = [0.0] * n
    alpha = alpha_init
    for it in range(max_iters):
        wm = alpha * c
        sum_v = 0.0
        sum_si = 0.0
        sum_sm = 0.0
        mx = 0.0
        rmax = 0.0
        rmin = 1e300
        for s in range(n):
            vs = v[s]
            si = 0.0
            for t in ins_edges[s]:
                si += v[t]
            sm = 0.0
            for t in match_edges[s]:
                sm += v[t]
            val = wi * si + wm * sm
            nv[s] = val
            sum_v += vs
            sum_si += si
            sum_sm += sm
            if val > mx:
                mx = val
            r = val / vs
            if r > rmax:
                rmax = r
            if r < rmin:
                rmin = r
        if it >= min_iters and (rmax - rmin) < tol and abs(rmax - 1.0) < tol:
            break
        if sum_sm > 0.0:
            a_new = (sum_v - wi * sum_si) / (c * sum_sm)
            if a_new < 1.05:
                a_new = 1.05
            elif a_new > 40.0:
                a_new = 40.0
            alpha = a_new
        inv = 1.0 / mx if mx > 0.0 else 1.0
        v = [x * inv if x * inv > 1e-15 else 1e-15 for x in nv]
    return alpha, v


def power_iteration_rmax_py(
    ins_edges: list[tuple[int, ...]],
    match_edges: list[tuple[int, ...]],
    z: float,
    alpha: float,
    iters: int = 80,
    v_init: list[float] | None = None,
    stop_below: float | None = None,
) -> tuple[float, list[float]]:
    n = len(ins_edges)
    wi = z / 4.0
    wm = alpha * wi * wi
    v = [x if x > 1e-4 else 1e-4 for x in v_init] if v_init is not None else [1.0] * n
    nv = [0.0] * n
    rmax = 1.0
    for _ in range(iters):
        mx = 0.0
        rmax = 0.0
        rmin = 1e300
        for s in range(n):
            si = 0.0
            for t in ins_edges[s]:
                si += v[t]
            sm = 0.0
            for t in match_edges[s]:
                sm += v[t]
            val = wi * si + wm * sm
            nv[s] = val
            if val > mx:
                mx = val
            r = val / v[s]
            if r > rmax:
                rmax = r
            if r < rmin:
                rmin = r
        if stop_below is not None and rmax < stop_below:
            return rmax, v
        if stop_below is not None and rmin >= 1.0:
            return rmax, v
        inv = 1.0 / mx if mx > 0.0 else 1.0
        v = [x * inv if x * inv > 1e-4 else 1e-4 for x in nv]
    return rmax, v


def left_perron_py(
    ins_edges: list[tuple[int, ...]],
    match_edges: list[tuple[int, ...]],
    z: float,
    alpha: float,
    iters: int = 25,
) -> list[float]:
    n = len(ins_edges)
    wi = z / 4.0
    wm = alpha * wi * wi
    u = [1.0 / n] * n
    for _ in range(iters):
        nu = [0.0] * n
        for s in range(n):
            us_i = u[s] * wi
            for t in ins_edges[s]:
                nu[t] += us_i
            us_m = u[s] * wm
            for t in match_edges[s]:
                nu[t] += us_m
        sm = sum(nu)
        if sm > 0.0:
            inv = 1.0 / sm
            u = [x * inv for x in nu]
    return u


def build_adaptive_schedule(base_n: int, target_n: int) -> list[int]:
    """Deterministic geometric growth schedule from base_n to target_n."""
    if target_n <= base_n:
        return []
    sched: list[int] = []
    cur = base_n
    while cur < target_n:
        nxt = int(cur * 2.5)
        if nxt >= target_n or target_n / nxt < 1.35:
            sched.append(target_n)
            break
        sched.append(nxt)
        cur = nxt
    return sched


def build_m_adapt_py(
    base_b: int,
    hmax: int,
    target_n: int,
    z_guide: float = 0.60,
    verbose: bool = False,
) -> tuple[list[int], list[tuple[int, ...]], list[tuple[int, ...]], list[float], float]:
    """
    Deterministic Perron-flux-guided adaptive state splitting (pure Python).
    Returns (keys, ins_edges, match_edges, v_warm, alpha_est).
    """
    keys, ins_e, mat_e = build_uniform_v5_scalar(base_b, hmax)
    active_map = {k: i for i, k in enumerate(keys)}
    alpha_est = 5.2
    v_vec: list[float] | None = None

    schedule = build_adaptive_schedule(len(keys), target_n)
    alpha_est, v_vec = solve_alpha_coupled_py(
        ins_e, mat_e, z_guide, max_iters=60, v_init=v_vec, alpha_init=alpha_est
    )
    if verbose:
        u_est = -2.0 * math.log(z_guide) / math.log(alpha_est)
        print(
            f"[v5-py] base B={base_b}: N={len(keys)} U(z={z_guide:.2f})={u_est:.6f}",
            file=sys.stderr,
            flush=True,
        )

    for r_idx, next_n in enumerate(schedule, start=1):
        u_vec = left_perron_py(ins_e, mat_e, z_guide, alpha_est, iters=24)
        wi = z_guide / 4.0
        wm = alpha_est * wi * wi
        cand_flux: dict[int, float] = defaultdict(float)
        for s, k in enumerate(keys):
            us = u_vec[s]
            if us < 1e-13:
                continue
            ir, mr = raw_transitions_v5(k, hmax)
            for tup in ir:
                rk = canon_s4_key_v5(tup[0], tup[3], tup[1], tup[4], tup[2], tup[5])
                if rk not in active_map:
                    pid, _ = project_tuple_scalar(tup, active_map)
                    cand_flux[rk] += us * wi * v_vec[pid]
            for tup in mr:
                rk = canon_s4_key_v5(tup[0], tup[3], tup[1], tup[4], tup[2], tup[5])
                if rk not in active_map:
                    pid, _ = project_tuple_scalar(tup, active_map)
                    cand_flux[rk] += us * wm * v_vec[pid]

        need = next_n - len(keys)
        if need <= 0 or not cand_flux:
            break
        # Deterministic tie-breaking: quantize flux to 1e-12 bucket, then key asc
        ranked = sorted(
            cand_flux.items(),
            key=lambda kv: (-round(kv[1], 12), kv[0]),
        )[:need]
        for rk, _ in ranked:
            active_map[rk] = len(keys)
            keys.append(rk)

        ins_e = []
        mat_e = []
        for k in keys:
            ir, mr = raw_transitions_v5(k, hmax)
            ins_e.append(tuple(project_tuple_scalar(t, active_map)[0] for t in ir))
            mat_e.append(tuple(project_tuple_scalar(t, active_map)[0] for t in mr))

        v_vec = list(v_vec) + [1.0] * len(ranked)
        alpha_est, v_vec = solve_alpha_coupled_py(
            ins_e, mat_e, z_guide, max_iters=60, v_init=v_vec, alpha_init=alpha_est
        )
        if verbose:
            u_est = -2.0 * math.log(z_guide) / math.log(alpha_est)
            print(
                f"[v5-py] round {r_idx}: N={len(keys)} U(z={z_guide:.2f})={u_est:.6f} "
                f"rss={peak_rss_mb():.1f}MB",
                file=sys.stderr,
                flush=True,
            )

    return keys, ins_e, mat_e, v_vec, alpha_est


# ---------------------------------------------------------------------------
# 3. Exact split-64-bit (base-2^32) 128-bit integer arithmetic (scalar + NumPy)
# ---------------------------------------------------------------------------

def mul_u64_split32_scalar(a: int, b: int) -> tuple[int, int]:
    """Exact 128-bit product of two unsigned 64-bit ints using base-2^32 splitting."""
    a_lo = a & MASK32
    a_hi = (a >> 32) & MASK32
    b_lo = b & MASK32
    b_hi = (b >> 32) & MASK32
    lo0 = a_lo * b_lo
    m1 = a_hi * b_lo
    m2 = a_lo * b_hi
    m = (m1 + m2) & 0xFFFFFFFFFFFFFFFF
    cm = 1 if m < m1 else 0
    mid_lo = (m & MASK32) << 32
    p_lo = (lo0 + mid_lo) & 0xFFFFFFFFFFFFFFFF
    c1 = 1 if p_lo < lo0 else 0
    p_hi = a_hi * b_hi + (m >> 32) + (cm << 32) + c1
    return p_hi, p_lo


def add_u128_scalar(
    a_hi: int, a_lo: int, b_hi: int, b_lo: int
) -> tuple[int, int]:
    s_lo = (a_lo + b_lo) & 0xFFFFFFFFFFFFFFFF
    carry = 1 if s_lo < a_lo else 0
    s_hi = a_hi + b_hi + carry
    return s_hi, s_lo


def lt_u128_scalar(a_hi: int, a_lo: int, b_hi: int, b_lo: int) -> bool:
    return (a_hi < b_hi) or (a_hi == b_hi and a_lo < b_lo)


def verify_exact_decay(
    z_frac: Fraction, alpha_frac: Fraction, bound_frac: Fraction
) -> bool:
    """
    Zero-float exact integer verification of exponential decay condition:
      alpha^p * z^{2q} > 1  <=>  an^p * zn^{2q} > ad^p * zd^{2q}
    with strict domain guards (0 < z < 1, alpha > 1, bound_frac > 0).
    """
    if not (Fraction(0) < z_frac < Fraction(1)):
        return False
    if not (alpha_frac > Fraction(1)):
        return False
    if bound_frac <= 0:
        return False
    zn, zd = z_frac.numerator, z_frac.denominator
    an, ad = alpha_frac.numerator, alpha_frac.denominator
    p, q = bound_frac.numerator, bound_frac.denominator
    ok = pow(an, p) * pow(zn, 2 * q) > pow(ad, p) * pow(zd, 2 * q)
    if ok and HAS_MPMATH:
        with mp.workdps(50):
            z_mp = mp.mpf(zn) / mp.mpf(zd)
            a_mp = mp.mpf(an) / mp.mpf(ad)
            u_mp = -2 * mp.log(z_mp) / mp.log(a_mp)
            if not (u_mp < mp.mpf(p) / mp.mpf(q)):
                return False
    return ok


def verify_exact_integer_py(
    ins_edges: list[tuple[int, ...]],
    match_edges: list[tuple[int, ...]],
    z_frac: Fraction,
    alpha_frac: Fraction,
    v_int: list[int],
    bound_frac: Fraction,
    use_split64: bool = True,
) -> tuple[bool, float]:
    """
    Zero-float exact integer verification of:
      (1) v_int[s] >= 1 for all s
      (2) W_I * sum_{t in ins[s]} v_int[t] + W_M * sum_{t in mat[s]} v_int[t] < D * v_int[s]
      (3) alpha^p * z^{2q} > 1 (exact integer powers)
    """
    if not verify_exact_decay(z_frac, alpha_frac, bound_frac):
        return False, 0.0
    n = len(ins_edges)
    if len(match_edges) != n or len(v_int) != n or n == 0:
        return False, 0.0

    zn, zd = z_frac.numerator, z_frac.denominator
    an, ad = alpha_frac.numerator, alpha_frac.denominator
    D = (4 * zd) * (4 * zd) * ad
    W_I = zn * (4 * zd) * ad
    W_M = an * zn * zn

    min_slack_num: int | None = None
    min_slack_den = 1
    can_split64 = use_split64 and (D < (1 << 50)) and (W_I < (1 << 50)) and (W_M < (1 << 50))

    for s in range(n):
        vs = v_int[s]
        if vs < 1:
            return False, 0.0
        si = 0
        for t in ins_edges[s]:
            si += v_int[t]
        sm = 0
        for t in match_edges[s]:
            sm += v_int[t]

        if can_split64 and vs < (1 << 32) and si < (1 << 36) and sm < (1 << 36):
            p1_hi, p1_lo = mul_u64_split32_scalar(W_I, si)
            p2_hi, p2_lo = mul_u64_split32_scalar(W_M, sm)
            l_hi, l_lo = add_u128_scalar(p1_hi, p1_lo, p2_hi, p2_lo)
            r_hi, r_lo = mul_u64_split32_scalar(D, vs)
            if not lt_u128_scalar(l_hi, l_lo, r_hi, r_lo):
                return False, 0.0
            # Reconstruct exact slack for telemetry only
            lhs = (l_hi << 64) | l_lo
            rhs = (r_hi << 64) | r_lo
        else:
            lhs = W_I * si + W_M * sm
            rhs = D * vs
            if lhs >= rhs:
                return False, 0.0

        slack_num = rhs - lhs
        if min_slack_num is None or slack_num * min_slack_den < min_slack_num * rhs:
            min_slack_num = slack_num
            min_slack_den = rhs

    min_rel_slack = (min_slack_num / min_slack_den) if min_slack_num is not None else 0.0
    return True, min_rel_slack


# ---------------------------------------------------------------------------
# 4. Vectorized NumPy engine (chunked transitions, CSR, SpMV, split-64 verify)
# ---------------------------------------------------------------------------

if HAS_NUMPY:
    _POPCOUNT_LUT = np.array([bin(i).count("1") for i in range(512)], dtype=np.int8)

    def _trim_trailing_ones_np(
        length: "np.ndarray", code: "np.ndarray", bits: "np.ndarray"
    ) -> tuple["np.ndarray", "np.ndarray", "np.ndarray"]:
        length = length.copy()
        code = code.copy()
        bits = bits.copy()
        for _ in range(HMAX_LIMIT + 1):
            sh = np.maximum(length - 1, 0).astype(np.uint64)
            mask = (length > 0) & (((bits >> sh) & np.uint64(1)) != np.uint64(0))
            if not np.any(mask):
                break
            length[mask] -= 1
            code[mask] >>= np.uint64(2)
            bits[mask] &= (np.uint64(1) << length[mask].astype(np.uint64)) - np.uint64(1)
        return length, code, bits

    def _trim_saturated_zero_plateau_np(
        length: "np.ndarray", code: "np.ndarray", bits: "np.ndarray"
    ) -> tuple["np.ndarray", "np.ndarray", "np.ndarray"]:
        cand = length > 4
        if not np.any(cand):
            return length, code, bits
        idx = np.nonzero(cand)[0]
        l_sub = length[idx]
        c_sub = code[idx]
        b_sub = bits[idx]
        seen = np.zeros(len(idx), dtype=np.uint8)
        alive = np.ones(len(idx), dtype=np.bool_)
        keep = l_sub.copy()
        max_l = int(l_sub.max())
        for s in range(max_l):
            s_u64 = np.uint64(s)
            act = alive & (s < l_sub) & (((b_sub >> s_u64) & np.uint64(1)) == np.uint64(0))
            if not np.any(act):
                break
            shift = np.uint64(2) * (l_sub[act].astype(np.uint64) - np.uint64(1 + s))
            ch = ((c_sub[act] >> shift) & np.uint64(3)).astype(np.uint8)
            seen[act] |= (np.uint8(1) << ch)
            hit = act & (seen == 0xF)
            if np.any(hit):
                keep[hit] = s + 1
                alive[hit] = False
            stopped = alive & (s < l_sub) & (((b_sub >> s_u64) & np.uint64(1)) != np.uint64(0))
            alive[stopped] = False
        shrunk = keep < l_sub
        if np.any(shrunk):
            drop = (l_sub[shrunk] - keep[shrunk]).astype(np.uint64)
            c_sub[shrunk] >>= (np.uint64(2) * drop)
            b_sub[shrunk] &= (np.uint64(1) << keep[shrunk].astype(np.uint64)) - np.uint64(1)
            l_sub[shrunk] = keep[shrunk]
            length = length.copy()
            code = code.copy()
            bits = bits.copy()
            length[idx] = l_sub
            code[idx] = c_sub
            bits[idx] = b_sub
        return length, code, bits

    def _cap_side_hmax_np(
        length: "np.ndarray", code: "np.ndarray", bits: "np.ndarray", hmax: int
    ) -> tuple["np.ndarray", "np.ndarray", "np.ndarray"]:
        length, code, bits = _trim_trailing_ones_np(length, code, bits)
        length, code, bits = _trim_saturated_zero_plateau_np(length, code, bits)
        over = length > hmax
        if np.any(over):
            drop = (length[over] - hmax).astype(np.uint64)
            code[over] >>= (np.uint64(2) * drop)
            length[over] = hmax
            bits[over] &= np.uint64((1 << hmax) - 1)
            length, code, bits = _trim_trailing_ones_np(length, code, bits)
            length, code, bits = _trim_saturated_zero_plateau_np(length, code, bits)
        return length, code, bits

    def _canon_s4_keys_np(
        a: "np.ndarray",
        b: "np.ndarray",
        u_code: "np.ndarray",
        v_code: "np.ndarray",
        dx_b: "np.ndarray",
        dy_b: "np.ndarray",
    ) -> "np.ndarray":
        m = len(a)
        mp_arr = np.full((m, 4), -1, dtype=np.int8)
        nxt = np.zeros(m, dtype=np.int8)
        rows = np.arange(m, dtype=np.int32)
        cu = np.zeros(m, dtype=np.uint64)
        max_a = int(a.max()) if m > 0 else 0
        for k in range(max_a):
            act = k < a
            if not np.any(act):
                break
            r_act = rows[act]
            c = ((u_code[act] >> np.uint64(2 * k)) & np.uint64(3)).astype(np.int8)
            nc = mp_arr[r_act, c]
            unseen = nc < 0
            if np.any(unseen):
                ru = r_act[unseen]
                cu_ch = c[unseen]
                new_val = nxt[ru]
                mp_arr[ru, cu_ch] = new_val
                nxt[ru] += 1
                nc = mp_arr[r_act, c]
            cu[act] |= (nc.astype(np.uint64) << np.uint64(2 * k))
        cv = np.zeros(m, dtype=np.uint64)
        max_b = int(b.max()) if m > 0 else 0
        for k in range(max_b):
            act = k < b
            if not np.any(act):
                break
            r_act = rows[act]
            c = ((v_code[act] >> np.uint64(2 * k)) & np.uint64(3)).astype(np.int8)
            nc = mp_arr[r_act, c]
            unseen = nc < 0
            if np.any(unseen):
                ru = r_act[unseen]
                cv_ch = c[unseen]
                new_val = nxt[ru]
                mp_arr[ru, cv_ch] = new_val
                nxt[ru] += 1
                nc = mp_arr[r_act, c]
            cv[act] |= (nc.astype(np.uint64) << np.uint64(2 * k))
        return (
            (a.astype(np.uint64) & np.uint64(0xF))
            | ((b.astype(np.uint64) & np.uint64(0xF)) << np.uint64(4))
            | ((cu & np.uint64(0x3FFFF)) << np.uint64(8))
            | ((cv & np.uint64(0x3FFFF)) << np.uint64(26))
            | ((dx_b.astype(np.uint64) & np.uint64(0x1FF)) << np.uint64(44))
            | ((dy_b.astype(np.uint64) & np.uint64(0x1FF)) << np.uint64(53))
        )

    def _step_dp_row_batch_np(
        c: int, seq_len: "np.ndarray", seq_code: "np.ndarray", bits: "np.ndarray"
    ) -> tuple["np.ndarray", "np.ndarray", "np.ndarray"]:
        """
        Vectorized step_dp_row for a single character c over a batch of states.
        Returns (nd0, nd1, nd_bits) where nd0 = nd[0], nd1 = nd[1] (0 if len==0).
        """
        m = len(seq_len)
        max_l = int(seq_len.max()) if m > 0 else 0
        # d_old[r] for r = 0..max_l
        d_old = np.zeros((m, max_l + 1), dtype=np.int8)
        acc = np.zeros(m, dtype=np.int8)
        for r in range(max_l):
            act = r < seq_len
            acc = acc - (((bits >> np.uint64(r)) & np.uint64(1)).astype(np.int8) & act.astype(np.int8))
            d_old[:, r + 1] = acc
        nd = np.zeros((m, max_l + 1), dtype=np.int8)
        rows = np.arange(m, dtype=np.int32)
        nd[rows, seq_len] = d_old[rows, seq_len]
        for s in range(max_l - 1, -1, -1):
            act = s < seq_len
            if not np.any(act):
                continue
            shift = np.uint64(2) * (seq_len[act].astype(np.uint64) - np.uint64(1 + s))
            ch = ((seq_code[act] >> shift) & np.uint64(3)).astype(np.int8)
            val = np.maximum(d_old[act, s], nd[act, s + 1])
            mval = d_old[act, s + 1] + (ch == c).astype(np.int8)
            nd[act, s] = np.maximum(val, mval)
        nd0 = nd[:, 0]
        nd1 = nd[:, 1] if max_l >= 1 else np.zeros(m, dtype=np.int8)
        nd_bits = np.zeros(m, dtype=np.uint64)
        for r in range(max_l):
            act = r < seq_len
            diff = (nd[:, r] - nd[:, r + 1]) == 1
            nd_bits |= ((diff & act).astype(np.uint64) << np.uint64(r))
        return nd0, nd1, nd_bits

    def _project_batch_np(
        na: "np.ndarray",
        nu: "np.ndarray",
        ndxb: "np.ndarray",
        nb: "np.ndarray",
        nv: "np.ndarray",
        ndyb: "np.ndarray",
        sorted_keys: "np.ndarray",
    ) -> tuple["np.ndarray", "np.ndarray", "np.ndarray"]:
        """
        Vectorized projection of a batch of raw states into sorted_keys.
        Returns (dst_ids, raw_keys, was_evicted).
        """
        m = len(na)
        raw_keys = _canon_s4_keys_np(na, nb, nu, nv, ndxb, ndyb)
        n_active = len(sorted_keys)
        pos = np.searchsorted(sorted_keys, raw_keys)
        found = (pos < n_active) & (sorted_keys[np.minimum(pos, n_active - 1)] == raw_keys)
        dst_ids = np.full(m, -1, dtype=np.int32)
        dst_ids[found] = pos[found].astype(np.int32)
        was_evicted = ~found

        if not np.any(was_evicted):
            return dst_ids, raw_keys, was_evicted

        rem_idx = np.nonzero(was_evicted)[0]
        ra = na[rem_idx].copy()
        ru = nu[rem_idx].copy()
        rdx = ndxb[rem_idx].copy()
        rb = nb[rem_idx].copy()
        rv = nv[rem_idx].copy()
        rdy = ndyb[rem_idx].copy()

        while len(rem_idx) > 0:
            oa = _POPCOUNT_LUT[rdx.astype(np.int32)]
            ob = _POPCOUNT_LUT[rdy.astype(np.int32)]
            drop_x = ((oa > ob) | ((oa == ob) & (ra >= rb))) & (ra > 0)
            drop_y = ~drop_x

            if np.any(drop_x):
                ru[drop_x] >>= np.uint64(2)
                ra[drop_x] -= 1
                rdx[drop_x] &= (np.uint64(1) << ra[drop_x].astype(np.uint64)) - np.uint64(1)
                ra_x, ru_x, rdx_x = _trim_trailing_ones_np(ra[drop_x], ru[drop_x], rdx[drop_x])
                ra_x, ru_x, rdx_x = _trim_saturated_zero_plateau_np(ra_x, ru_x, rdx_x)
                ra[drop_x], ru[drop_x], rdx[drop_x] = ra_x, ru_x, rdx_x
            if np.any(drop_y):
                rv[drop_y] >>= np.uint64(2)
                rb[drop_y] -= 1
                rdy[drop_y] &= (np.uint64(1) << rb[drop_y].astype(np.uint64)) - np.uint64(1)
                rb_y, rv_y, rdy_y = _trim_trailing_ones_np(rb[drop_y], rv[drop_y], rdy[drop_y])
                rb_y, rv_y, rdy_y = _trim_saturated_zero_plateau_np(rb_y, rv_y, rdy_y)
                rb[drop_y], rv[drop_y], rdy[drop_y] = rb_y, rv_y, rdy_y

            ck = _canon_s4_keys_np(ra, rb, ru, rv, rdx, rdy)
            cpos = np.searchsorted(sorted_keys, ck)
            cfound = (cpos < n_active) & (sorted_keys[np.minimum(cpos, n_active - 1)] == ck)
            if np.any(cfound):
                dst_ids[rem_idx[cfound]] = cpos[cfound].astype(np.int32)
                keep = ~cfound
                rem_idx = rem_idx[keep]
                ra, ru, rdx = ra[keep], ru[keep], rdx[keep]
                rb, rv, rdy = rb[keep], rv[keep], rdy[keep]

        return dst_ids, raw_keys, was_evicted

    def build_csr_for_sorted_keys_np(
        sorted_keys: "np.ndarray",
        hmax: int,
    ) -> tuple["np.ndarray", "np.ndarray", "np.ndarray", "np.ndarray"]:
        """Build chunked CSR (ins_ptr, ins_dst, mat_ptr, mat_dst) for sorted_keys."""
        n = len(sorted_keys)
        ins_deg = np.zeros(n, dtype=np.int32)
        mat_deg = np.zeros(n, dtype=np.int32)
        ins_chunks: list["np.ndarray"] = []
        mat_chunks: list["np.ndarray"] = []

        for s0 in range(0, n, CHUNK_STATES):
            s1 = min(s0 + CHUNK_STATES, n)
            ck = sorted_keys[s0:s1]
            m = s1 - s0
            a = (ck & np.uint64(0xF)).astype(np.int8)
            b = ((ck >> np.uint64(4)) & np.uint64(0xF)).astype(np.int8)
            u_code = (ck >> np.uint64(8)) & np.uint64(0x3FFFF)
            v_code = (ck >> np.uint64(26)) & np.uint64(0x3FFFF)
            dx_b = (ck >> np.uint64(44)) & np.uint64(0x1FF)
            dy_b = (ck >> np.uint64(53)) & np.uint64(0x1FF)

            ndy_list = [_step_dp_row_batch_np(c, b, v_code, dy_b) for c in range(SIGMA)]
            ndx_list = [_step_dp_row_batch_np(c, a, u_code, dx_b) for c in range(SIGMA)]

            ins_src_list = []
            ins_dst_list = []
            mat_src_list = []
            mat_dst_list = []

            for c in range(SIGMA):
                # 1. Ix
                ndy0, ndy1, ndy_b = ndy_list[c]
                ok_ix = (ndy0 <= 0) & ~((b >= 1) & (ndy1 >= 0))
                if np.any(ok_ix):
                    idx = np.nonzero(ok_ix)[0]
                    na, nu, ndxb = _cap_side_hmax_np(
                        a[idx] + 1,
                        u_code[idx] | (np.uint64(c) << (np.uint64(2) * a[idx].astype(np.uint64))),
                        dx_b[idx] << np.uint64(1),
                        hmax,
                    )
                    nb, nv, ndyb = _cap_side_hmax_np(b[idx], v_code[idx], ndy_b[idx], hmax)
                    dids, _, _ = _project_batch_np(nb, nv, ndyb, na, nu, ndxb, sorted_keys)
                    ins_src_list.append(idx.astype(np.int32))
                    ins_dst_list.append(dids)

                # 2. Iy
                ndx0, _, ndx_b = ndx_list[c]
                ok_iy = ndx0 <= 0
                if np.any(ok_iy):
                    idx = np.nonzero(ok_iy)[0]
                    na, nu, ndxb = _cap_side_hmax_np(a[idx], u_code[idx], ndx_b[idx], hmax)
                    nb, nv, ndyb = _cap_side_hmax_np(
                        b[idx] + 1,
                        v_code[idx] | (np.uint64(c) << (np.uint64(2) * b[idx].astype(np.uint64))),
                        dy_b[idx] << np.uint64(1),
                        hmax,
                    )
                    dids, _, _ = _project_batch_np(nb, nv, ndyb, na, nu, ndxb, sorted_keys)
                    ins_src_list.append(idx.astype(np.int32))
                    ins_dst_list.append(dids)

                # 3. M
                ok_m = (ndy0 <= 0) & (ndx0 <= 0)
                if np.any(ok_m):
                    idx = np.nonzero(ok_m)[0]
                    na, nu, ndxb = _cap_side_hmax_np(
                        a[idx] + 1,
                        u_code[idx] | (np.uint64(c) << (np.uint64(2) * a[idx].astype(np.uint64))),
                        (ndx_b[idx] << np.uint64(1)) | np.uint64(1),
                        hmax,
                    )
                    nb, nv, ndyb = _cap_side_hmax_np(
                        b[idx] + 1,
                        v_code[idx] | (np.uint64(c) << (np.uint64(2) * b[idx].astype(np.uint64))),
                        (ndy_b[idx] << np.uint64(1)) | np.uint64(1),
                        hmax,
                    )
                    dids, _, _ = _project_batch_np(na, nu, ndxb, nb, nv, ndyb, sorted_keys)
                    mat_src_list.append(idx.astype(np.int32))
                    mat_dst_list.append(dids)

            if ins_src_list:
                isrc = np.concatenate(ins_src_list)
                idst = np.concatenate(ins_dst_list)
                order = np.argsort(isrc, kind="mergesort")
                isrc = isrc[order]
                idst = idst[order]
                ins_deg[s0:s1] = np.bincount(isrc, minlength=m)
                ins_chunks.append(idst)
            if mat_src_list:
                msrc = np.concatenate(mat_src_list)
                mdst = np.concatenate(mat_dst_list)
                order = np.argsort(msrc, kind="mergesort")
                msrc = msrc[order]
                mdst = mdst[order]
                mat_deg[s0:s1] = np.bincount(msrc, minlength=m)
                mat_chunks.append(mdst)

        ins_ptr = np.empty(n + 1, dtype=np.int32)
        ins_ptr[0] = 0
        np.cumsum(ins_deg, out=ins_ptr[1:])
        ins_dst = np.concatenate(ins_chunks) if ins_chunks else np.empty(0, dtype=np.int32)

        mat_ptr = np.empty(n + 1, dtype=np.int32)
        mat_ptr[0] = 0
        np.cumsum(mat_deg, out=mat_ptr[1:])
        mat_dst = np.concatenate(mat_chunks) if mat_chunks else np.empty(0, dtype=np.int32)
        return ins_ptr, ins_dst, mat_ptr, mat_dst

    def _spmv_chunked_np(
        ins_ptr: "np.ndarray",
        ins_dst: "np.ndarray",
        mat_ptr: "np.ndarray",
        mat_dst: "np.ndarray",
        v: "np.ndarray",
        wi: float,
        wm: float,
        nv_out: "np.ndarray",
    ) -> tuple[float, float, float, float, float]:
        """Chunked SpMV nv_out = wi * A_I v + wm * A_M v using <10 MB temp RAM."""
        n = len(v)
        sum_si = 0.0
        sum_sm = 0.0
        mx = 0.0
        rmax = 0.0
        rmin = 1e300
        for s0 in range(0, n, CHUNK_STATES):
            s1 = min(s0 + CHUNK_STATES, n)
            m = s1 - s0
            ip0, ip1 = int(ins_ptr[s0]), int(ins_ptr[s1])
            si = np.zeros(m, dtype=np.float64)
            if ip1 > ip0:
                nz_i = ins_ptr[s0 + 1 : s1 + 1] > ins_ptr[s0:s1]
                starts_i = ins_ptr[s0:s1][nz_i] - ip0
                si[nz_i] = np.add.reduceat(v[ins_dst[ip0:ip1]], starts_i)

            mp0, mp1 = int(mat_ptr[s0]), int(mat_ptr[s1])
            sm = np.zeros(m, dtype=np.float64)
            if mp1 > mp0:
                nz_m = mat_ptr[s0 + 1 : s1 + 1] > mat_ptr[s0:s1]
                starts_m = mat_ptr[s0:s1][nz_m] - mp0
                sm[nz_m] = np.add.reduceat(v[mat_dst[mp0:mp1]], starts_m)

            val = wi * si + wm * sm
            nv_out[s0:s1] = val
            sum_si += float(si.sum())
            sum_sm += float(sm.sum())
            c_mx = float(val.max())
            if c_mx > mx:
                mx = c_mx
            ratios = val / v[s0:s1]
            c_rmax = float(ratios.max())
            c_rmin = float(ratios.min())
            if c_rmax > rmax:
                rmax = c_rmax
            if c_rmin < rmin:
                rmin = c_rmin
        return sum_si, sum_sm, mx, rmax, rmin

    def solve_alpha_coupled_np(
        ins_ptr: "np.ndarray",
        ins_dst: "np.ndarray",
        mat_ptr: "np.ndarray",
        mat_dst: "np.ndarray",
        z: float,
        max_iters: int = 80,
        v_init: "np.ndarray | None" = None,
        alpha_init: float = 5.0,
        tol: float = 2e-5,
        min_iters: int = 6,
    ) -> tuple[float, "np.ndarray"]:
        n = len(ins_ptr) - 1
        wi = z / 4.0
        c = wi * wi
        v = v_init.copy() if v_init is not None else np.ones(n, dtype=np.float64)
        nv = np.empty(n, dtype=np.float64)
        alpha = alpha_init
        for it in range(max_iters):
            wm = alpha * c
            sum_v = float(v.sum())
            sum_si, sum_sm, mx, rmax, rmin = _spmv_chunked_np(
                ins_ptr, ins_dst, mat_ptr, mat_dst, v, wi, wm, nv
            )
            if it >= min_iters and (rmax - rmin) < tol and abs(rmax - 1.0) < tol:
                break
            if sum_sm > 0.0:
                a_new = (sum_v - wi * sum_si) / (c * sum_sm)
                alpha = max(1.05, min(40.0, a_new))
            inv = 1.0 / mx if mx > 0.0 else 1.0
            np.multiply(nv, inv, out=v)
            np.maximum(v, 1e-15, out=v)
        return alpha, v

    def power_iteration_rmax_np(
        ins_ptr: "np.ndarray",
        ins_dst: "np.ndarray",
        mat_ptr: "np.ndarray",
        mat_dst: "np.ndarray",
        z: float,
        alpha: float,
        iters: int = 60,
        v_init: "np.ndarray | None" = None,
        stop_below: float | None = None,
    ) -> tuple[float, "np.ndarray"]:
        n = len(ins_ptr) - 1
        wi = z / 4.0
        wm = alpha * wi * wi
        v = np.maximum(v_init, 1e-4) if v_init is not None else np.ones(n, dtype=np.float64)
        nv = np.empty(n, dtype=np.float64)
        rmax = 1.0
        for _ in range(iters):
            _, _, mx, rmax, rmin = _spmv_chunked_np(
                ins_ptr, ins_dst, mat_ptr, mat_dst, v, wi, wm, nv
            )
            if stop_below is not None and rmax < stop_below:
                return rmax, v
            if stop_below is not None and rmin >= 1.0:
                return rmax, v
            inv = 1.0 / mx if mx > 0.0 else 1.0
            np.multiply(nv, inv, out=v)
            np.maximum(v, 1e-4, out=v)
        return rmax, v

    def left_perron_np(
        ins_ptr: "np.ndarray",
        ins_dst: "np.ndarray",
        mat_ptr: "np.ndarray",
        mat_dst: "np.ndarray",
        z: float,
        alpha: float,
        iters: int = 24,
    ) -> "np.ndarray":
        n = len(ins_ptr) - 1
        wi = z / 4.0
        wm = alpha * wi * wi
        u = np.full(n, 1.0 / n, dtype=np.float64)
        nu = np.empty(n, dtype=np.float64)
        for _ in range(iters):
            nu.fill(0.0)
            for s0 in range(0, n, LEFT_PERRON_CHUNK_STATES):
                s1 = min(s0 + LEFT_PERRON_CHUNK_STATES, n)
                ip0, ip1 = int(ins_ptr[s0]), int(ins_ptr[s1])
                if ip1 > ip0:
                    deg_i = ins_ptr[s0 + 1 : s1 + 1] - ins_ptr[s0:s1]
                    w_i = np.repeat(u[s0:s1] * wi, deg_i)
                    nu += np.bincount(ins_dst[ip0:ip1], weights=w_i, minlength=n)
                mp0, mp1 = int(mat_ptr[s0]), int(mat_ptr[s1])
                if mp1 > mp0:
                    deg_m = mat_ptr[s0 + 1 : s1 + 1] - mat_ptr[s0:s1]
                    w_m = np.repeat(u[s0:s1] * wm, deg_m)
                    nu += np.bincount(mat_dst[mp0:mp1], weights=w_m, minlength=n)
            sm = float(nu.sum())
            if sm > 0.0:
                np.multiply(nu, 1.0 / sm, out=u)
        return u

    def _select_top_candidates_np(
        sorted_keys: "np.ndarray",
        u_vec: "np.ndarray",
        v_vec: "np.ndarray",
        z_guide: float,
        alpha_est: float,
        hmax: int,
        need: int,
    ) -> "np.ndarray":
        """
        Chunked Perron-flux candidate scoring for unsplit raw target keys.
        Periodically compacts candidate arrays to keep peak RAM < 200 MB.
        """
        n = len(sorted_keys)
        wi = z_guide / 4.0
        wm = alpha_est * wi * wi
        keep_cap = max(need * 3, 250000)

        acc_keys = np.empty(0, dtype=np.uint64)
        acc_flux = np.empty(0, dtype=np.float64)
        buf_keys: list["np.ndarray"] = []
        buf_flux: list["np.ndarray"] = []
        buf_len = 0

        def flush_buf() -> None:
            nonlocal acc_keys, acc_flux, buf_keys, buf_flux, buf_len
            if not buf_keys:
                return
            all_k = np.concatenate([acc_keys] + buf_keys) if len(acc_keys) else np.concatenate(buf_keys)
            all_f = np.concatenate([acc_flux] + buf_flux) if len(acc_flux) else np.concatenate(buf_flux)
            buf_keys.clear()
            buf_flux.clear()
            buf_len = 0
            order = np.argsort(all_k, kind="mergesort")
            sk = all_k[order]
            sf = all_f[order]
            uniq_mask = np.empty(len(sk), dtype=np.bool_)
            uniq_mask[0] = True
            uniq_mask[1:] = sk[1:] != sk[:-1]
            starts = np.nonzero(uniq_mask)[0]
            uk = sk[starts]
            uf = np.add.reduceat(sf, starts)
            if len(uk) > keep_cap:
                part_idx = np.argpartition(-uf, keep_cap)[:keep_cap]
                uk = uk[part_idx]
                uf = uf[part_idx]
            acc_keys = uk
            acc_flux = uf

        for s0 in range(0, n, CHUNK_STATES):
            s1 = min(s0 + CHUNK_STATES, n)
            u_ch = u_vec[s0:s1]
            active_mask = u_ch >= 1e-13
            if not np.any(active_mask):
                continue
            sub = np.nonzero(active_mask)[0]
            ck = sorted_keys[s0 + sub]
            us = u_ch[sub]

            a = (ck & np.uint64(0xF)).astype(np.int8)
            b = ((ck >> np.uint64(4)) & np.uint64(0xF)).astype(np.int8)
            u_code = (ck >> np.uint64(8)) & np.uint64(0x3FFFF)
            v_code = (ck >> np.uint64(26)) & np.uint64(0x3FFFF)
            dx_b = (ck >> np.uint64(44)) & np.uint64(0x1FF)
            dy_b = (ck >> np.uint64(53)) & np.uint64(0x1FF)

            ndy_list = [_step_dp_row_batch_np(c, b, v_code, dy_b) for c in range(SIGMA)]
            ndx_list = [_step_dp_row_batch_np(c, a, u_code, dx_b) for c in range(SIGMA)]

            for c in range(SIGMA):
                # 1. Ix
                ndy0, ndy1, ndy_b = ndy_list[c]
                ok_ix = (ndy0 <= 0) & ~((b >= 1) & (ndy1 >= 0))
                if np.any(ok_ix):
                    idx = np.nonzero(ok_ix)[0]
                    na, nu, ndxb = _cap_side_hmax_np(
                        a[idx] + 1,
                        u_code[idx] | (np.uint64(c) << (np.uint64(2) * a[idx].astype(np.uint64))),
                        dx_b[idx] << np.uint64(1),
                        hmax,
                    )
                    nb, nv, ndyb = _cap_side_hmax_np(b[idx], v_code[idx], ndy_b[idx], hmax)
                    dids, rkeys, ev = _project_batch_np(nb, nv, ndyb, na, nu, ndxb, sorted_keys)
                    if np.any(ev):
                        buf_keys.append(rkeys[ev])
                        buf_flux.append(us[idx[ev]] * wi * v_vec[dids[ev]])
                        buf_len += int(ev.sum())

                # 2. Iy
                ndx0, _, ndx_b = ndx_list[c]
                ok_iy = ndx0 <= 0
                if np.any(ok_iy):
                    idx = np.nonzero(ok_iy)[0]
                    na, nu, ndxb = _cap_side_hmax_np(a[idx], u_code[idx], ndx_b[idx], hmax)
                    nb, nv, ndyb = _cap_side_hmax_np(
                        b[idx] + 1,
                        v_code[idx] | (np.uint64(c) << (np.uint64(2) * b[idx].astype(np.uint64))),
                        dy_b[idx] << np.uint64(1),
                        hmax,
                    )
                    dids, rkeys, ev = _project_batch_np(nb, nv, ndyb, na, nu, ndxb, sorted_keys)
                    if np.any(ev):
                        buf_keys.append(rkeys[ev])
                        buf_flux.append(us[idx[ev]] * wi * v_vec[dids[ev]])
                        buf_len += int(ev.sum())

                # 3. M
                ok_m = (ndy0 <= 0) & (ndx0 <= 0)
                if np.any(ok_m):
                    idx = np.nonzero(ok_m)[0]
                    na, nu, ndxb = _cap_side_hmax_np(
                        a[idx] + 1,
                        u_code[idx] | (np.uint64(c) << (np.uint64(2) * a[idx].astype(np.uint64))),
                        (ndx_b[idx] << np.uint64(1)) | np.uint64(1),
                        hmax,
                    )
                    nb, nv, ndyb = _cap_side_hmax_np(
                        b[idx] + 1,
                        v_code[idx] | (np.uint64(c) << (np.uint64(2) * b[idx].astype(np.uint64))),
                        (ndy_b[idx] << np.uint64(1)) | np.uint64(1),
                        hmax,
                    )
                    dids, rkeys, ev = _project_batch_np(na, nu, ndxb, nb, nv, ndyb, sorted_keys)
                    if np.any(ev):
                        buf_keys.append(rkeys[ev])
                        buf_flux.append(us[idx[ev]] * wm * v_vec[dids[ev]])
                        buf_len += int(ev.sum())

            if buf_len >= 2_000_000:
                flush_buf()

        flush_buf()
        if len(acc_keys) == 0:
            return np.empty(0, dtype=np.uint64)
        # Deterministic sort: quantized flux desc, key asc
        q_flux = np.round(acc_flux * 1e12).astype(np.int64)
        order = np.lexsort((acc_keys, -q_flux))
        take = min(need, len(order))
        return acc_keys[order[:take]]

    def build_m_adapt_np(
        base_b: int,
        hmax: int,
        target_n: int,
        z_guide: float = 0.62,
        verbose: bool = True,
    ) -> tuple[
        "np.ndarray",
        "np.ndarray",
        "np.ndarray",
        "np.ndarray",
        "np.ndarray",
        "np.ndarray",
        float,
    ]:
        """Deterministic Perron-flux-guided M_adapt builder in NumPy."""
        base_keys, _, _ = build_uniform_v5_scalar(base_b, hmax)
        sorted_keys = np.sort(np.array(base_keys, dtype=np.uint64))
        ins_ptr, ins_dst, mat_ptr, mat_dst = build_csr_for_sorted_keys_np(sorted_keys, hmax)
        alpha_est, v_vec = solve_alpha_coupled_np(
            ins_ptr, ins_dst, mat_ptr, mat_dst, z_guide, max_iters=60, alpha_init=4.5
        )
        if verbose:
            u_est = -2.0 * math.log(z_guide) / math.log(alpha_est)
            print(
                f"[v5-np] base B={base_b}: N={len(sorted_keys)} "
                f"E={len(ins_dst)+len(mat_dst)} U(z={z_guide:.2f})={u_est:.6f} "
                f"rss={peak_rss_mb():.1f}MB",
                file=sys.stderr,
                flush=True,
            )

        schedule = build_adaptive_schedule(len(sorted_keys), target_n)
        n_rounds = len(schedule)
        for r_idx, next_n in enumerate(schedule, start=1):
            t_r = time.time()
            u_vec = left_perron_np(ins_ptr, ins_dst, mat_ptr, mat_dst, z_guide, alpha_est, iters=22)
            # Free old CSR before candidate scoring to lower peak RSS during flush_buf()
            del ins_ptr, ins_dst, mat_ptr, mat_dst
            gc.collect()
            need = next_n - len(sorted_keys)
            new_keys = _select_top_candidates_np(
                sorted_keys, u_vec, v_vec, z_guide, alpha_est, hmax, need
            )
            del u_vec
            if len(new_keys) == 0:
                ins_ptr, ins_dst, mat_ptr, mat_dst = build_csr_for_sorted_keys_np(sorted_keys, hmax)
                break

            old_keys = sorted_keys
            old_v = v_vec
            sorted_keys = np.sort(np.concatenate([old_keys, new_keys]))
            # Warm-start v_vec by mapping old_keys into new sorted positions
            v_vec = np.ones(len(sorted_keys), dtype=np.float64)
            old_pos = np.searchsorted(sorted_keys, old_keys)
            v_vec[old_pos] = old_v
            del old_keys, old_v, new_keys
            gc.collect()

            ins_ptr, ins_dst, mat_ptr, mat_dst = build_csr_for_sorted_keys_np(sorted_keys, hmax)
            is_final = r_idx == n_rounds
            alpha_est, v_vec = solve_alpha_coupled_np(
                ins_ptr, ins_dst, mat_ptr, mat_dst, z_guide,
                max_iters=55 if is_final else 45,
                v_init=v_vec,
                alpha_init=alpha_est,
                tol=2e-5 if is_final else 3e-5,
            )
            if verbose:
                u_est = -2.0 * math.log(z_guide) / math.log(alpha_est)
                print(
                    f"[v5.1-np] round {r_idx}: N={len(sorted_keys)} "
                    f"E={len(ins_dst)+len(mat_dst)} U(z={z_guide:.2f})={u_est:.6f} "
                    f"dt={time.time()-t_r:.1f}s rss={peak_rss_mb():.1f}MB",
                    file=sys.stderr,
                    flush=True,
                )

        return sorted_keys, ins_ptr, ins_dst, mat_ptr, mat_dst, v_vec, alpha_est

    def _mul_u64_split32_np(
        scalar_a: int, b_u64: "np.ndarray"
    ) -> tuple["np.ndarray", "np.ndarray"]:
        """Exact vectorized 128-bit product (uint64 scalar_a * uint64[] b_u64)."""
        a_lo = np.uint64(scalar_a & MASK32)
        a_hi = np.uint64((scalar_a >> 32) & MASK32)
        b_lo = b_u64 & np.uint64(MASK32)
        b_hi = b_u64 >> np.uint64(32)
        lo0 = a_lo * b_lo
        m1 = a_hi * b_lo
        m2 = a_lo * b_hi
        m = m1 + m2
        cm = (m < m1).astype(np.uint64)
        mid_lo = (m & np.uint64(MASK32)) << np.uint64(32)
        p_lo = lo0 + mid_lo
        c1 = (p_lo < lo0).astype(np.uint64)
        p_hi = a_hi * b_hi + (m >> np.uint64(32)) + (cm << np.uint64(32)) + c1
        return p_hi, p_lo

    def verify_exact_integer_split64_np(
        ins_ptr: "np.ndarray",
        ins_dst: "np.ndarray",
        mat_ptr: "np.ndarray",
        mat_dst: "np.ndarray",
        z_frac: Fraction,
        alpha_frac: Fraction,
        v_u32: "np.ndarray",
        bound_frac: Fraction,
    ) -> tuple[bool, float]:
        """
        Zero-float exact 128-bit split-64-bit integer Perron verification in NumPy:
        Checks v_u32[s] >= 1 and W_I * si + W_M * sm < D * v_u32[s] for EVERY state
        using exact base-2^32 uint64 arithmetic (zero floating-point operations),
        plus exact integer decay check an^p * zn^{2q} > ad^p * zd^{2q}.
        """
        if not verify_exact_decay(z_frac, alpha_frac, bound_frac):
            return False, 0.0
        n = len(ins_ptr) - 1
        if n <= 0 or len(mat_ptr) != n + 1 or len(v_u32) != n:
            return False, 0.0
        if int(ins_ptr[0]) != 0 or int(mat_ptr[0]) != 0:
            return False, 0.0
        if int(ins_ptr[-1]) != len(ins_dst) or int(mat_ptr[-1]) != len(mat_dst):
            return False, 0.0
        if v_u32.dtype != np.uint32:
            raise ValueError(f"v_u32 must have dtype uint32, got {v_u32.dtype}")
        if int(v_u32.min()) < 1 or int(v_u32.max()) >= (1 << 32):
            return False, 0.0

        zn, zd = z_frac.numerator, z_frac.denominator
        an, ad = alpha_frac.numerator, alpha_frac.denominator
        D = (4 * zd) * (4 * zd) * ad
        W_I = zn * (4 * zd) * ad
        W_M = an * zn * zn
        if D >= (1 << 50) or W_I >= (1 << 50) or W_M >= (1 << 50):
            raise ValueError("Integer weights exceed split-64 safe bound 2^50")

        min_rel_slack = 1.0
        for s0 in range(0, n, CHUNK_STATES):
            s1 = min(s0 + CHUNK_STATES, n)
            m = s1 - s0

            # Exact integer row sums si, sm in uint64 via reduceat (zero floats!)
            si = np.zeros(m, dtype=np.uint64)
            ip0, ip1 = int(ins_ptr[s0]), int(ins_ptr[s1])
            if ip1 > ip0:
                nz_i = ins_ptr[s0 + 1 : s1 + 1] > ins_ptr[s0:s1]
                starts_i = ins_ptr[s0:s1][nz_i] - ip0
                si[nz_i] = np.add.reduceat(
                    v_u32[ins_dst[ip0:ip1]].astype(np.uint64), starts_i
                )

            sm = np.zeros(m, dtype=np.uint64)
            mp0, mp1 = int(mat_ptr[s0]), int(mat_ptr[s1])
            if mp1 > mp0:
                nz_m = mat_ptr[s0 + 1 : s1 + 1] > mat_ptr[s0:s1]
                starts_m = mat_ptr[s0:s1][nz_m] - mp0
                sm[nz_m] = np.add.reduceat(
                    v_u32[mat_dst[mp0:mp1]].astype(np.uint64), starts_m
                )

            if int(si.max()) >= (1 << 36) or int(sm.max()) >= (1 << 36):
                raise ValueError("Row sum exceeds split-64 safe bound 2^36")

            vs = v_u32[s0:s1].astype(np.uint64)
            with np.errstate(over='ignore'):
                p1_hi, p1_lo = _mul_u64_split32_np(W_I, si)
                p2_hi, p2_lo = _mul_u64_split32_np(W_M, sm)
                l_lo = p1_lo + p2_lo
                c2 = (l_lo < p1_lo).astype(np.uint64)
                l_hi = p1_hi + p2_hi + c2
                r_hi, r_lo = _mul_u64_split32_np(D, vs)
            ok_chunk = (l_hi < r_hi) | ((l_hi == r_hi) & (l_lo < r_lo))
            if not bool(np.all(ok_chunk)):
                return False, 0.0

            # Approximate relative slack for diagnostic reporting only
            rhs_f = r_hi.astype(np.float64) * 18446744073709551616.0 + r_lo.astype(np.float64)
            lhs_f = l_hi.astype(np.float64) * 18446744073709551616.0 + l_lo.astype(np.float64)
            c_min = float(((rhs_f - lhs_f) / rhs_f).min())
            if c_min < min_rel_slack:
                min_rel_slack = c_min

        return True, min_rel_slack


# ---------------------------------------------------------------------------
# 5. End-to-end certification driver (NumPy or pure-Python fallback)
# ---------------------------------------------------------------------------

def _pick_bound_fraction(z_f: float, alpha_f: float) -> Fraction:
    est = -2.0 * math.log(z_f) / math.log(alpha_f)
    bf = Fraction(est + 5e-7).limit_denominator(50000)
    if float(bf) <= est:
        bf = Fraction(int(math.ceil(est * 100000)), 100000)
    return bf


def _parse_z_grid(spec: str) -> list[int]:
    """Parse comma-separated z grid as milli-ints ('630,635') or floats ('0.63,0.635')."""
    out: list[int] = []
    for raw in spec.split(","):
        tok = raw.strip()
        if not tok:
            continue
        if "." in tok:
            zm = int(round(float(tok) * 1000.0))
        else:
            zm = int(tok)
        if not (1 <= zm <= 999):
            raise ValueError(f"Invalid z grid entry {tok!r} (expected 0 < z < 1)")
        out.append(zm)
    if not out:
        raise ValueError("Empty z grid specification")
    return out


def certify_m_adapt(
    base_b: int,
    hmax: int,
    target_n: int,
    z_milli_list: list[int],
    z_guide: float = 0.60,
    verbose: bool = False,
    time_budget_sec: float | None = None,
) -> dict:
    """Build M_adapt, warm-start certify z, quantize to uint32, and verify zero-float."""
    t_start = time.time()
    scale_u32 = 1_000_000_000  # fits in uint32 (< 2^30), max row sum < 8e9 < 2^34

    if HAS_NUMPY:
        sorted_keys, ins_ptr, ins_dst, mat_ptr, mat_dst, v_vec, alpha_est = build_m_adapt_np(
            base_b, hmax, target_n, z_guide=z_guide, verbose=verbose
        )
        build_sec = time.time() - t_start
        n_states = len(sorted_keys)
        n_edges = len(ins_dst) + len(mat_dst)
        del sorted_keys
        gc.collect()

        deltas = (15, 40, 100, 250, 600, 1500) if n_states >= 1_000_000 else (5, 15, 40, 100, 250, 600, 1500)
        best_rec = None
        z_checked = 0
        budget_stopped = False
        for z_idx, zm in enumerate(z_milli_list):
            if best_rec is not None and time_budget_sec is not None:
                if (time.time() - t_start) >= time_budget_sec:
                    budget_stopped = True
                    if verbose:
                        print(
                            f"[v5.1-np] wall-clock budget {time_budget_sec:.1f}s reached "
                            f"after {z_checked} z-point(s); keeping bound={best_rec['bound_exact']}",
                            file=sys.stderr,
                            flush=True,
                        )
                    break
            z_frac = Fraction(zm, 1000)
            z_f = zm / 1000.0
            warm_match = z_idx == 0 and abs(z_f - z_guide) < 1e-9
            alpha_est, v_vec = solve_alpha_coupled_np(
                ins_ptr, ins_dst, mat_ptr, mat_dst, z_f,
                max_iters=15 if warm_match else 45,
                v_init=v_vec,
                alpha_init=alpha_est,
                tol=2e-5,
                min_iters=1 if warm_match else 6,
            )
            a_base = int(math.floor(alpha_est * 100000))
            for delta in deltas:
                a_num = a_base - delta
                if a_num <= 100000:
                    continue
                alpha_frac = Fraction(a_num, 100000)
                rmax, v_vec = power_iteration_rmax_np(
                    ins_ptr, ins_dst, mat_ptr, mat_dst, z_f, float(alpha_frac),
                    iters=35 if warm_match else 50,
                    v_init=v_vec,
                    stop_below=0.99998,
                )
                if rmax >= 1.0:
                    continue
                v_u32 = np.maximum(1, np.rint(v_vec * scale_u32).astype(np.int64)).astype(np.uint32)
                bound_frac = _pick_bound_fraction(z_f, float(alpha_frac))
                t_chk = time.time()
                ok, min_slack = verify_exact_integer_split64_np(
                    ins_ptr, ins_dst, mat_ptr, mat_dst, z_frac, alpha_frac, v_u32, bound_frac
                )
                chk_sec = time.time() - t_chk
                if ok:
                    z_checked += 1
                    if best_rec is None or bound_frac < best_rec["_bound_frac"]:
                        best_rec = {
                            "_bound_frac": bound_frac,
                            "backend": "numpy_split64",
                            "verified": True,
                            "base_b": base_b,
                            "hmax": hmax,
                            "states": n_states,
                            "edges": n_edges,
                            "avg_degree": round(n_edges / n_states, 3),
                            "z": f"{z_frac.numerator}/{z_frac.denominator}",
                            "alpha": f"{alpha_frac.numerator}/{alpha_frac.denominator}",
                            "bound_exact": f"{bound_frac.numerator}/{bound_frac.denominator}",
                            "bound_decimal": round(float(bound_frac), 12),
                            "min_relative_slack": f"{min_slack:.3e}",
                            "build_sec": round(build_sec, 4),
                            "verify_sec": round(chk_sec, 4),
                            "total_sec": round(time.time() - t_start, 4),
                            "peak_rss_mb": round(peak_rss_mb(), 2),
                            "z_points_certified": z_checked,
                            "budget_stopped": budget_stopped,
                        }
                    break
        if best_rec is None:
            raise RuntimeError(f"Failed to certify M_adapt target_n={target_n}")
        best_rec["z_points_certified"] = z_checked
        best_rec["budget_stopped"] = budget_stopped
        best_rec["total_sec"] = round(time.time() - t_start, 4)
        best_rec.pop("_bound_frac")
        return best_rec

    # Pure-Python fallback
    keys, ins_e, mat_e, v_vec, alpha_est = build_m_adapt_py(
        base_b, hmax, target_n, z_guide=z_guide, verbose=verbose
    )
    build_sec = time.time() - t_start
    n_states = len(keys)
    n_edges = sum(len(x) + len(y) for x, y in zip(ins_e, mat_e))

    deltas = (15, 40, 100, 250, 600, 1500) if n_states >= 1_000_000 else (5, 15, 40, 100, 250, 600, 1500)
    best_rec = None
    z_checked = 0
    budget_stopped = False
    for z_idx, zm in enumerate(z_milli_list):
        if best_rec is not None and time_budget_sec is not None:
            if (time.time() - t_start) >= time_budget_sec:
                budget_stopped = True
                if verbose:
                    print(
                        f"[v5.1-py] wall-clock budget {time_budget_sec:.1f}s reached "
                        f"after {z_checked} z-point(s); keeping bound={best_rec['bound_exact']}",
                        file=sys.stderr,
                        flush=True,
                    )
                break
        z_frac = Fraction(zm, 1000)
        z_f = zm / 1000.0
        warm_match = z_idx == 0 and abs(z_f - z_guide) < 1e-9
        alpha_est, v_vec = solve_alpha_coupled_py(
            ins_e, mat_e, z_f,
            max_iters=15 if warm_match else 45,
            v_init=v_vec,
            alpha_init=alpha_est,
            tol=2e-5,
            min_iters=1 if warm_match else 6,
        )
        a_base = int(math.floor(alpha_est * 100000))
        for delta in deltas:
            a_num = a_base - delta
            if a_num <= 100000:
                continue
            alpha_frac = Fraction(a_num, 100000)
            rmax, v_vec = power_iteration_rmax_py(
                ins_e, mat_e, z_f, float(alpha_frac),
                iters=35 if warm_match else 50,
                v_init=v_vec,
                stop_below=0.99998,
            )
            if rmax >= 1.0:
                continue
            v_int = [max(1, int(round(x * scale_u32))) for x in v_vec]
            bound_frac = _pick_bound_fraction(z_f, float(alpha_frac))
            t_chk = time.time()
            ok, min_slack = verify_exact_integer_py(
                ins_e, mat_e, z_frac, alpha_frac, v_int, bound_frac, use_split64=True
            )
            chk_sec = time.time() - t_chk
            if ok:
                z_checked += 1
                if best_rec is None or bound_frac < best_rec["_bound_frac"]:
                    best_rec = {
                        "_bound_frac": bound_frac,
                        "backend": "pure_python_split64",
                        "verified": True,
                        "base_b": base_b,
                        "hmax": hmax,
                        "states": n_states,
                        "edges": n_edges,
                        "avg_degree": round(n_edges / n_states, 3),
                        "z": f"{z_frac.numerator}/{z_frac.denominator}",
                        "alpha": f"{alpha_frac.numerator}/{alpha_frac.denominator}",
                        "bound_exact": f"{bound_frac.numerator}/{bound_frac.denominator}",
                        "bound_decimal": round(float(bound_frac), 12),
                        "min_relative_slack": f"{min_slack:.3e}",
                        "build_sec": round(build_sec, 4),
                        "verify_sec": round(chk_sec, 4),
                        "total_sec": round(time.time() - t_start, 4),
                        "peak_rss_mb": round(peak_rss_mb(), 2),
                        "z_points_certified": z_checked,
                        "budget_stopped": budget_stopped,
                    }
                break
    if best_rec is None:
        raise RuntimeError(f"Failed to certify M_adapt target_n={target_n}")
    best_rec["z_points_certified"] = z_checked
    best_rec["budget_stopped"] = budget_stopped
    best_rec["total_sec"] = round(time.time() - t_start, 4)
    best_rec.pop("_bound_frac")
    return best_rec


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="CS4 v5.1 compact upper-bound certificate for gamma_4 (DNA LCS)."
    )
    p.add_argument(
        "--mode",
        choices=("self-test", "small-bench", "prod"),
        default="prod",
        help="Execution mode (default: prod).",
    )
    p.add_argument("--target-n", type=int, default=None, help="Override target M_adapt state count.")
    p.add_argument("--base-b", type=int, default=None, help="Override base uniform budget B.")
    p.add_argument("--hmax", type=int, default=9, help="Max per-side window length (<= 9).")
    p.add_argument(
        "--z-grid",
        "--z-milli",
        dest="z_grid",
        type=str,
        default=None,
        help="Comma-separated z grid as floats ('0.63,0.635') or milli-ints ('630,635').",
    )
    p.add_argument(
        "--time-budget",
        type=float,
        default=None,
        help="Hard wall-clock budget in seconds for multi-z certification loop (prod default: 450s).",
    )
    p.add_argument("--json-out", type=str, default=None, help="Optional path to write diagnostic JSON.")
    p.add_argument("--quiet", action="store_true", help="Suppress stderr progress logs.")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    verbose = not args.quiet

    if args.mode == "self-test":
        base_b = args.base_b if args.base_b is not None else 10
        target_n = args.target_n if args.target_n is not None else 2500
        z_grid = [520, 550, 580]
        z_guide = 0.55
        time_budget_sec = args.time_budget
    elif args.mode == "small-bench":
        base_b = args.base_b if args.base_b is not None else 10
        target_n = args.target_n if args.target_n is not None else 41760
        z_grid = [560, 580, 600]
        z_guide = 0.58
        time_budget_sec = args.time_budget
    else:  # prod
        base_b = args.base_b if args.base_b is not None else 12
        target_n = args.target_n if args.target_n is not None else 5_500_000
        z_grid = [630]
        z_guide = 0.63
        time_budget_sec = (
            args.time_budget if args.time_budget is not None else DEFAULT_PROD_TIME_BUDGET_SEC
        )

    if args.z_grid:
        z_grid = _parse_z_grid(args.z_grid)

    rec = certify_m_adapt(
        base_b=base_b,
        hmax=args.hmax,
        target_n=target_n,
        z_milli_list=z_grid,
        z_guide=z_guide,
        verbose=verbose,
        time_budget_sec=time_budget_sec,
    )

    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fh:
            json.dump(rec, fh, indent=2)
            fh.write("\n")

    if verbose:
        print(
            f"[v5.1] CERTIFIED mode={args.mode} backend={rec['backend']} "
            f"N={rec['states']} E={rec['edges']} bound={rec['bound_exact']} "
            f"({rec['bound_decimal']:.9f}) total={rec['total_sec']}s rss={rec['peak_rss_mb']}MB",
            file=sys.stderr,
            flush=True,
        )

    # OMA sandbox contract: last stdout line MUST be {"interval": ["lo", "hi"]}
    print(json.dumps({"interval": ["0", rec["bound_exact"]]}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

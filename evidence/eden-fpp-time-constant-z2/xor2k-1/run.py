#!/usr/bin/env python3
"""Certified rigorous upper bound on the exponential FPP time constant mu on Z^2.

Method
------
Consider exponential first-passage percolation on Z^2 with i.i.d. Exp(1) edge
weights {tau_e}. We couple the full infected set I(t) = {v : T(0, v) <= t}
with a monotone finite-window process I_tilde(t) <= I(t) on the open strip
G_W = Z x {0, ..., W-1} subset Z^2, starting from I_tilde(0) = {(0, 0)}.

Let X(t) = max{x : (x, y) in I_tilde(t)} be the rightmost infected column, and
let k(t) = |{y : (X(t), y) in I_tilde(t)}| in {1, ..., W}. We retain only
vertices inside the 3-column window {X(t)-2, X(t)-1, X(t)} x {0, ..., W-1}
under progressive pruning parameters (K_act, K_pas) = (1, 3):

  - Columns 0 and -1 (relative to X(t)) are always active.
  - Column -2 is active (vertical + East + West edges) while k(t) <= K_act,
    becomes passive (only East edges into uninfected sites of column -1; dead
    sites whose East neighbor is already infected are pruned) when
    K_act < k(t) <= K_pas, and is pruned completely when k(t) > K_pas.
  - Column -3 is pruned immediately whenever X(t) advances by +1.

Because the lexicographic pair (X(t), k(t)) is monotonically non-decreasing,
every undirected edge of G_W enters the active boundary at most once on a
single contiguous time interval. By memorylessness of Exp(1), the relative
window configuration S(t) = {(x - X(t), y) : (x, y) in I_tilde(t)} is a
finite-state CTMC with integer generator Q and East-advance drift r(s) = k(s).

We quotient S(t) by vertical mirror symmetry y -> W-1-y (an exact lumping),
find an approximate Poisson potential h via Jacobi-preconditioned BiCGSTAB,
round H = round(S * h) to int64, and verify in exact overflow-checked int64
arithmetic that for every reachable canonical state s:

    sum_{s' != s} Q_{s, s'} (H(canon(s')) - H(s)) + S * r(s) >= V_int.

Lifting h(u) = H(canon(u)) / S to the unlumped chain gives (Q h)(u) + r(u) >=
V_int / S everywhere, whence Optional Stopping + Monotone Convergence yields
E[T_tilde_n] <= (n + 2 ||h||_inf) / (V_int / S), and the triangle inequality
across the finite width-W column gives mu <= S / V_int.
"""

from fractions import Fraction
import json
import sys
import time
import numpy as np

W = 10
K_ACT = 1
K_PAS = 3
SCALE = 10**8

MASK_COL = (1 << W) - 1
MASK_2 = (1 << (2 * W)) - 1
MASK_3 = (1 << (3 * W)) - 1


def make_tables():
    """Precompute W-bit vertical reflection and popcount lookup tables."""
    size = 1 << W
    rev = np.zeros(size, dtype=np.int32)
    pop = np.zeros(size, dtype=np.int8)
    for m in range(size):
        r = 0
        for b in range(W):
            if (m >> b) & 1:
                r |= 1 << (W - 1 - b)
        rev[m] = r
        pop[m] = m.bit_count()
    return rev, pop


def canon_vec(arr, rev, pop):
    """Apply progressive-pruning normalization and vertical mirror canonicalization."""
    out = arr.astype(np.int32, copy=True)
    k = pop[out & MASK_COL]

    # k > K_PAS: prune column -2 completely
    m_prune = k > K_PAS
    if np.any(m_prune):
        out[m_prune] &= MASK_2

    # K_ACT < k <= K_PAS: passive column -2 (drop vertices whose East neighbor in col -1 is infected)
    m_pas = (k > K_ACT) & (~m_prune)
    if np.any(m_pas):
        sub = out[m_pas]
        c1 = (sub >> W) & MASK_COL
        c2 = ((sub >> (2 * W)) & MASK_COL) & (~c1 & MASK_COL)
        out[m_pas] = (sub & MASK_2) | (c2 << (2 * W))

    refl = (
        rev[out & MASK_COL]
        | (rev[(out >> W) & MASK_COL] << W)
        | (rev[(out >> (2 * W)) & MASK_COL] << (2 * W))
    )
    return np.minimum(out, refl)


def generate_reachable_states(rev, pop):
    """Vectorized BFS from {(0, 0)} returning a sorted int32 array of canonical states."""
    s0 = canon_vec(np.array([1], dtype=np.int32), rev, pop)
    known = s0.copy()
    frontier = s0.copy()

    while frontier.size > 0:
        c0 = frontier & MASK_COL
        c1 = (frontier >> W) & MASK_COL
        c2 = (frontier >> (2 * W)) & MASK_COL
        k = pop[c0]

        chunks = []

        # 1. East advance transitions from column 0
        for y in range(W):
            bit = 1 << y
            act = frontier[(c0 & bit) != 0]
            if act.size:
                chunks.append(canon_vec(((act << W) & MASK_3) | bit, rev, pop))

        # 2. Internal transitions into column 0 (vertical + East from col -1)
        adj0 = (((c0 << 1) & MASK_COL) | (c0 >> 1) | c1) & (~c0 & MASK_COL)
        for y in range(W):
            bit = 1 << y
            act = frontier[(adj0 & bit) != 0]
            if act.size:
                chunks.append(canon_vec(act | bit, rev, pop))

        # 3. Internal transitions into column -1 (vertical + East from col -2 + West from col 0)
        adj1 = (((c1 << 1) & MASK_COL) | (c1 >> 1) | c2 | c0) & (~c1 & MASK_COL)
        for y in range(W):
            bit = 1 << y
            act = frontier[(adj1 & bit) != 0]
            if act.size:
                chunks.append(canon_vec(act | (bit << W), rev, pop))

        # 4. Internal transitions into column -2 (only while k <= K_ACT: vertical + West from col -1)
        m_act = k <= K_ACT
        if np.any(m_act):
            f_sub = frontier[m_act]
            c1_sub = c1[m_act]
            c2_sub = c2[m_act]
            adj2 = (((c2_sub << 1) & MASK_COL) | (c2_sub >> 1) | c1_sub) & (~c2_sub & MASK_COL)
            for y in range(W):
                bit = 1 << y
                act = f_sub[(adj2 & bit) != 0]
                if act.size:
                    chunks.append(canon_vec(act | (bit << (2 * W)), rev, pop))

        if not chunks:
            break

        cand = np.unique(np.concatenate(chunks))
        del chunks
        pos = np.searchsorted(known, cand)
        is_new = (pos == known.size) | (known[np.minimum(pos, known.size - 1)] != cand)
        new_states = cand[is_new]
        if new_states.size == 0:
            break

        known = np.union1d(known, new_states)
        frontier = new_states

    return known


def build_solver_transitions(states, rev, pop):
    """Precompute grouped transitions (adv_list, int_list, r, d_diag) for fast BiCGSTAB."""
    n = states.size
    c0 = states & MASK_COL
    c1 = (states >> W) & MASK_COL
    c2 = (states >> (2 * W)) & MASK_COL
    k = pop[c0]

    r = k.astype(np.int32)
    d_diag = r.astype(np.float64)

    adv_list = []
    for y in range(W):
        bit = 1 << y
        act = np.nonzero((c0 & bit) != 0)[0].astype(np.int32)
        if act.size:
            ns = canon_vec(((states[act] << W) & MASK_3) | bit, rev, pop)
            dst = np.searchsorted(states, ns).astype(np.int32)
            keep = dst != act
            adv_list.append((act[keep], dst[keep]))

    int_list = []
    cols = (c0, c1, c2)
    for c in range(3):
        cc = cols[c]
        c_east = cols[c + 1] if c + 1 < 3 else None
        c_west = cols[c - 1] if c > 0 else None
        col_ok = (k <= K_ACT) if c == 2 else np.ones(n, dtype=bool)
        for y in range(W):
            bit = 1 << y
            uninf = col_ok & ((cc & bit) == 0)
            rate = np.zeros(n, dtype=np.int8)
            if y > 0:
                rate += ((cc >> (y - 1)) & 1).astype(np.int8)
            if y + 1 < W:
                rate += ((cc >> (y + 1)) & 1).astype(np.int8)
            if c_east is not None:
                rate += ((c_east >> y) & 1).astype(np.int8)
            if c_west is not None:
                rate += ((c_west >> y) & 1).astype(np.int8)
            act = np.nonzero(uninf & (rate > 0))[0].astype(np.int32)
            if act.size:
                rt = rate[act]
                d_diag[act] += rt
                ns = canon_vec(states[act] | (bit << (c * W)), rev, pop)
                dst = np.searchsorted(states, ns).astype(np.int32)
                keep = dst != act
                int_list.append((act[keep], dst[keep], rt[keep]))

    return adv_list, int_list, r, d_diag


def solve_potential_bicgstab(adv_list, int_list, r, d_diag, max_iters=140, tol=5e-8):
    """Solve Q h + r = v * 1 (with h[0] = 0) via Jacobi-preconditioned BiCGSTAB.

    This solver is untrusted: its output is rounded to int64 and independently
    certified in exact integer arithmetic by verify_exact_certificate().
    """
    n = r.size
    inv_d = 1.0 / d_diag

    def apply_Q(h):
        out = np.zeros(n, dtype=np.float64)
        for act, dst in adv_list:
            out[act] += h[dst] - h[act]
        for act, dst, rt in int_list:
            out[act] += rt * (h[dst] - h[act])
        return out

    def matvec(x):
        v = x[0]
        h = x.copy()
        h[0] = 0.0
        return (apply_Q(h) - v) * inv_d

    b = -r.astype(np.float64) * inv_d
    b_norm = float(np.linalg.norm(b))
    x = np.zeros(n, dtype=np.float64)
    x[0] = 2.12

    res = b - matvec(x)
    r_hat = res.copy()
    rho = alpha = omega = 1.0
    v_vec = np.zeros(n, dtype=np.float64)
    p_vec = np.zeros(n, dtype=np.float64)

    for it in range(1, max_iters + 1):
        rho_new = float(np.dot(r_hat, res))
        if abs(rho_new) < 1e-30:
            break
        beta = (rho_new / rho) * (alpha / omega)
        p_vec = res + beta * (p_vec - omega * v_vec)
        v_vec = matvec(p_vec)
        denom = float(np.dot(r_hat, v_vec))
        if abs(denom) < 1e-30:
            break
        alpha = rho_new / denom
        s_vec = res - alpha * v_vec
        if float(np.linalg.norm(s_vec)) < tol * b_norm:
            x += alpha * p_vec
            break
        t_vec = matvec(s_vec)
        tt = float(np.dot(t_vec, t_vec))
        omega = float(np.dot(t_vec, s_vec)) / tt if tt > 0.0 else 0.0
        x += alpha * p_vec + omega * s_vec
        res = s_vec - omega * t_vec
        rho = rho_new
        rel = float(np.linalg.norm(res)) / b_norm
        if it % 10 == 0 or rel < tol:
            print(f"[solver] iter={it:3d} rel_res={rel:.3e} v_est={x[0]:.8f}", file=sys.stderr, flush=True)
        if rel < tol:
            break

    h = x.copy()
    h[0] = 0.0
    return h


def verify_exact_certificate(states, H, scale, rev, pop):
    """Independent zero-trust exact int64 verification directly from state bitmasks.

    Verifies:
      1. `states` is strictly sorted, every entry is canonical, and canon(s_0) is present.
      2. `states` is closed under every allowed transition of the progressive-pruning CTMC.
      3. No intermediate int64 arithmetic can overflow.
      4. Computes exact V_int = min_s (sum_{s' != s} Q_{s, s'} (H[s'] - H[s]) + scale * r(s)).
    """
    n = states.size
    assert states.dtype == np.int32 and H.dtype == np.int64 and H.size == n
    assert n >= 1 and np.all(states[:-1] < states[1:]), "states must be strictly sorted"

    # Verify every state is canonical and has non-empty column 0
    assert np.all(canon_vec(states, rev, pop) == states), "non-canonical state present"
    c0 = states & MASK_COL
    assert np.all(c0 != 0), "empty front column"

    # Verify initial state {(0, 0)} is in states
    s0 = int(canon_vec(np.array([1], dtype=np.int32), rev, pop)[0])
    p0 = int(np.searchsorted(states, s0))
    assert p0 < n and int(states[p0]) == s0, "initial state missing"

    # Compute exact int64 overflow bound before accumulating
    h_span = int(H.max()) - int(H.min())
    max_possible_row_rate = W + 4 * 3 * W  # upper bound on total outgoing rate per state
    assert max_possible_row_rate * h_span + scale * W < (1 << 62), "int64 overflow risk"

    c1 = (states >> W) & MASK_COL
    c2 = (states >> (2 * W)) & MASK_COL
    k = pop[c0]

    qh = np.zeros(n, dtype=np.int64)
    qh += k.astype(np.int64) * np.int64(scale)

    # 1. Advance transitions (each active (0, y) fires East at rate 1)
    for y in range(W):
        bit = 1 << y
        act = np.nonzero((c0 & bit) != 0)[0]
        if act.size:
            ns = canon_vec(((states[act] << W) & MASK_3) | bit, rev, pop)
            dst = np.searchsorted(states, ns)
            assert np.all(dst < n) and np.all(states[dst] == ns), "state space not closed (advance)"
            qh[act] += H[dst] - H[act]

    # 2. Internal transitions into cols 0, -1 (always) and col -2 (only when k <= K_ACT)
    cols = (c0, c1, c2)
    for c in range(3):
        cc = cols[c]
        c_east = cols[c + 1] if c + 1 < 3 else None
        c_west = cols[c - 1] if c > 0 else None
        col_ok = (k <= K_ACT) if c == 2 else np.ones(n, dtype=bool)
        for y in range(W):
            bit = 1 << y
            uninf = col_ok & ((cc & bit) == 0)
            rate = np.zeros(n, dtype=np.int64)
            if y > 0:
                rate += ((cc >> (y - 1)) & 1).astype(np.int64)
            if y + 1 < W:
                rate += ((cc >> (y + 1)) & 1).astype(np.int64)
            if c_east is not None:
                rate += ((c_east >> y) & 1).astype(np.int64)
            if c_west is not None:
                rate += ((c_west >> y) & 1).astype(np.int64)
            act = np.nonzero(uninf & (rate > 0))[0]
            if act.size:
                ns = canon_vec(states[act] | (bit << (c * W)), rev, pop)
                dst = np.searchsorted(states, ns)
                assert np.all(dst < n) and np.all(states[dst] == ns), "state space not closed (internal)"
                qh[act] += rate[act] * (H[dst] - H[act])

    v_int_min = int(qh.min())
    v_int_max = int(qh.max())
    assert v_int_min > 0, f"non-positive certified speed: {v_int_min}"
    return v_int_min, v_int_max


def main():
    t0 = time.perf_counter()
    rev, pop = make_tables()

    states = generate_reachable_states(rev, pop)
    t_bfs = time.perf_counter() - t0
    print(f"[bfs] W={W} K_act={K_ACT} K_pas={K_PAS} canonical_states={states.size:,} time={t_bfs:.2f}s",
          file=sys.stderr, flush=True)

    t1 = time.perf_counter()
    adv_list, int_list, r, d_diag = build_solver_transitions(states, rev, pop)
    print(f"[build] time={time.perf_counter() - t1:.2f}s", file=sys.stderr, flush=True)

    t2 = time.perf_counter()
    h_float = solve_potential_bicgstab(adv_list, int_list, r, d_diag)
    print(f"[solve] time={time.perf_counter() - t2:.2f}s", file=sys.stderr, flush=True)

    # Free solver structures before exact independent verification
    del adv_list, int_list, r, d_diag

    H = np.rint(h_float * SCALE).astype(np.int64)
    del h_float

    t3 = time.perf_counter()
    v_min, v_max = verify_exact_certificate(states, H, SCALE, rev, pop)
    t_ver = time.perf_counter() - t3

    upper = Fraction(SCALE, v_min)
    print(
        f"[verify] EXACT int64 PASS in {t_ver:.2f}s: "
        f"v in [{v_min}/{SCALE}, {v_max}/{SCALE}] "
        f"([{v_min / SCALE:.8f}, {v_max / SCALE:.8f}]), "
        f"mu <= {upper.numerator}/{upper.denominator} ({float(upper):.8f}), "
        f"total={time.perf_counter() - t0:.2f}s",
        file=sys.stderr,
        flush=True,
    )

    # Exact rational enclosure: mu >= 0 trivially (Exp(1) > 0), mu <= S / V_min certified above.
    print(json.dumps({"interval": ["0", f"{upper.numerator}/{upper.denominator}"]}))


if __name__ == "__main__":
    main()

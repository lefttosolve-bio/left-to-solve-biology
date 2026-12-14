#!/usr/bin/env python3
"""Certified lower and upper bounds for d_wedge: 7 <= d_wedge <= 12.

Proves using exact integer bitmask arithmetic (pure Python 3.12 stdlib, zero
floating-point operations) that:
  1. For every dimension n in {1, 2, 3, 4, 5, 6}, no n-dimensional and-net has
     both no fixed point and no local negative cycle (so d_wedge >= 7).
  2. Ruet's explicit 12-dimensional and-net (arXiv:1512.01573) has no fixed
     point and no local negative cycle across all 2^12 = 4096 states
     (so d_wedge <= 12).

Outputs {"interval": ["7", "12"]} as the final line on stdout.
"""

import json
import sys
import time


# ---------------------------------------------------------------------------
# Part 1: Definition-level verifier (used for n = 1 base case and n = 12)
# ---------------------------------------------------------------------------

def has_negative_cycle_scc(n, adj):
    """Return True iff the signed digraph adj on 0..n-1 has a negative cycle.

    A signed digraph has no negative cycle iff every strongly connected
    component (SCC) admits a consistent 2-coloring col[v] in {0, 1} such that
    every arc u -> v inside the SCC satisfies col[v] == col[u] (for sign +1)
    or col[v] != col[u] (for sign -1), including self-loops.
    """
    index_counter = 0
    indices = [-1] * n
    lowlink = [0] * n
    on_stack = [False] * n
    stack = []
    sccs = []

    def strongconnect(v):
        nonlocal index_counter
        indices[v] = index_counter
        lowlink[v] = index_counter
        index_counter += 1
        stack.append(v)
        on_stack[v] = True
        for w, _ in adj[v]:
            if indices[w] == -1:
                strongconnect(w)
                if lowlink[w] < lowlink[v]:
                    lowlink[v] = lowlink[w]
            elif on_stack[w]:
                if indices[w] < lowlink[v]:
                    lowlink[v] = indices[w]
        if lowlink[v] == indices[v]:
            comp = []
            while True:
                w = stack.pop()
                on_stack[w] = False
                comp.append(w)
                if w == v:
                    break
            sccs.append(comp)

    for v in range(n):
        if indices[v] == -1:
            strongconnect(v)

    for comp in sccs:
        comp_set = set(comp)
        col = {comp[0]: 0}
        queue = [comp[0]]
        while queue:
            u = queue.pop()
            cu = col[u]
            for v, sgn in adj[u]:
                if v not in comp_set:
                    continue
                need = cu if sgn == 1 else (1 - cu)
                if v in col:
                    if col[v] != need:
                        return True
                else:
                    col[v] = need
                    queue.append(v)
    return False


def verify_andnet_definition(n, P, N):
    """Directly verify an and-net (P, N) against the problem definition.

    Returns (fixed_points, neg_cycle_states) over all 2^n states in F_2^n.
    """
    for i in range(n):
        if set(P[i]) & set(N[i]):
            raise AssertionError(f"P[{i}] and N[{i}] are not disjoint")

    def eval_f(x):
        out = 0
        for i in range(n):
            val = 1
            for j in P[i]:
                if not ((x >> j) & 1):
                    val = 0
                    break
            if val:
                for j in N[i]:
                    if (x >> j) & 1:
                        val = 0
                        break
            if val:
                out |= 1 << i
        return out

    fp_count = 0
    neg_states = 0
    for x in range(1 << n):
        fx = eval_f(x)
        if fx == x:
            fp_count += 1
        adj = [[] for _ in range(n)]
        for j in range(n):
            fxj = eval_f(x ^ (1 << j))
            diff = fx ^ fxj
            if diff:
                xj = (x >> j) & 1
                for i in range(n):
                    if (diff >> i) & 1:
                        # Covariant (+1) iff f_i(x) == x_j when f_i flips with x_j
                        fi = (fx >> i) & 1
                        sgn = 1 if fi == xj else -1
                        adj[j].append((i, sgn))
        if has_negative_cycle_scc(n, adj):
            neg_states += 1
    return fp_count, neg_states


def certify_n1():
    """Base case n = 1: exhaustively check all 3 one-dimensional and-nets."""
    cases = [
        ([[]], [[]]),      # f_0 = 1
        ([[0]], [[]]),     # f_0 = x_0
        ([[]], [[0]]),     # f_0 = 1 + x_0
    ]
    for P, N in cases:
        fp, neg = verify_andnet_definition(1, P, N)
        if fp == 0 and neg == 0:
            raise AssertionError("Unexpected counterexample at n = 1")
    print("[n=1] Certified UNSAT (3/3 nets checked directly)", file=sys.stderr, flush=True)


def certify_ruet12():
    """Verify Ruet's 12-dimensional and-net (arXiv:1512.01573) has no fixed point
    and no local negative cycle across all 2^12 = 4096 states."""
    t0 = time.monotonic_ns()
    n = 12
    P = [[] for _ in range(n)]
    N = [[] for _ in range(n)]
    for i in range(4):
        ip = 4 + 2 * i
        ipp = 5 + 2 * i
        P[ip].extend([i, ipp])
        P[ipp].append(i)
        N[(i + 1) % 4].append(ip)
        N[(i + 2) % 4].extend([i, ipp])

    fp, neg = verify_andnet_definition(n, P, N)
    if fp != 0 or neg != 0:
        raise AssertionError(f"Ruet 12D check failed: fp={fp}, neg={neg}")
    ms = (time.monotonic_ns() - t0) // 1_000_000
    print(
        f"[n=12] Certified Ruet 12D upper bound: fp=0, neg_states=0/4096 ({ms} ms)",
        file=sys.stderr,
        flush=True,
    )


# ---------------------------------------------------------------------------
# Part 2: Exact inductive lower-bound certification for n = 2, 3, 4, 5, 6
# ---------------------------------------------------------------------------

def make_var_masks(n):
    full = (1 << (1 << n)) - 1
    X = [0] * n
    for s in range(1 << n):
        for i in range(n):
            if (s >> i) & 1:
                X[i] |= 1 << s
    nX = [full ^ x for x in X]
    return full, X, nX


def precompute_options(n):
    """Precompute bitmasks for all M = 3^(n-1) - 1 non-constant, self-loop-free
    and-net clauses f_i for each vertex i in 0..n-1."""
    full, X, nX = make_var_masks(n)
    M = (3 ** (n - 1)) - 1
    all_opts_mask = (1 << M) - 1
    num_states = 1 << n

    pm_arr = [[0] * M for _ in range(n)]
    nm_arr = [[0] * M for _ in range(n)]
    eq_arr = [[0] * M for _ in range(n)]
    pe_arr = [[None] * M for _ in range(n)]
    ne_arr = [[None] * M for _ in range(n)]
    act_arr = [[None] * M for _ in range(n)]
    killers = [[0] * num_states for _ in range(n)]

    has_pos_edge = [[[0] * num_states for _ in range(n)] for _ in range(n)]
    has_neg_edge = [[[0] * num_states for _ in range(n)] for _ in range(n)]

    for i in range(n):
        others = [j for j in range(n) if j != i]
        for idx in range(M):
            code = idx + 1  # skip 0 (empty clause f_i === 1)
            pm = 0
            nm = 0
            c = code
            for j in others:
                r = c % 3
                c //= 3
                if r == 1:
                    pm |= 1 << j
                elif r == 2:
                    nm |= 1 << j

            fi = full
            lits = []
            for j in others:
                if (pm >> j) & 1:
                    fi &= X[j]
                    lits.append((j, 1))
                elif (nm >> j) & 1:
                    fi &= nX[j]
                    lits.append((j, -1))

            diff = fi ^ X[i]
            eq = full ^ diff

            pe = [0] * n
            ne = [0] * n
            k = len(lits)
            pref = [full] * (k + 1)
            for t in range(k):
                j, sgn = lits[t]
                pref[t + 1] = pref[t] & (X[j] if sgn == 1 else nX[j])
            suff = full
            for t in range(k - 1, -1, -1):
                j, sgn = lits[t]
                mask = pref[t] & suff
                if sgn == 1:
                    pe[j] = mask
                else:
                    ne[j] = mask
                suff &= X[j] if sgn == 1 else nX[j]

            pm_arr[i][idx] = pm
            nm_arr[i][idx] = nm
            eq_arr[i][idx] = eq
            pe_arr[i][idx] = tuple(pe)
            ne_arr[i][idx] = tuple(ne)
            act_arr[i][idx] = tuple((j, pe[j], ne[j]) for j in others if pe[j] or ne[j])

            bit = 1 << idx
            d = diff
            while d:
                lsb = d & -d
                killers[i][lsb.bit_length() - 1] |= bit
                d ^= lsb

            for j in others:
                m = pe[j]
                while m:
                    lsb = m & -m
                    has_pos_edge[i][j][lsb.bit_length() - 1] |= bit
                    m ^= lsb
                m = ne[j]
                while m:
                    lsb = m & -m
                    has_neg_edge[i][j][lsb.bit_length() - 1] |= bit
                    m ^= lsb

    no_pos_edge = [
        [[all_opts_mask ^ has_pos_edge[i][j][s] for s in range(num_states)] for j in range(n)]
        for i in range(n)
    ]
    no_neg_edge = [
        [[all_opts_mask ^ has_neg_edge[i][j][s] for s in range(num_states)] for j in range(n)]
        for i in range(n)
    ]

    # Options with P_i = empty and |N_i| < k (for min-degree symmetry breaking on v0)
    pure_neg_lt = [[0] * n for _ in range(n)]
    for i in range(n):
        for idx in range(M):
            if pm_arr[i][idx] == 0:
                deg = nm_arr[i][idx].bit_count()
                bit = 1 << idx
                for k in range(deg + 1, n):
                    pure_neg_lt[i][k] |= bit

    return (
        full, M, all_opts_mask, pm_arr, nm_arr, eq_arr,
        pe_arr, ne_arr, act_arr, killers, no_pos_edge, no_neg_edge, pure_neg_lt
    )


def certify_dimension_n(n):
    """Assuming no counterexample exists in dimensions 1..n-1, exhaustively
    certify that no counterexample exists in dimension n.

    By the induction hypothesis, any n-dimensional counterexample has:
      - no negative self-loops (i not in N_i),
      - no positive self-loops (i not in P_i),
      - no constant components (P_i U N_i != empty).
    """
    t0 = time.monotonic_ns()
    (
        full, M, all_opts_mask, pm_arr, nm_arr, eq_arr,
        pe_arr, ne_arr, act_arr, killers, no_pos_edge, no_neg_edge, pure_neg_lt
    ) = precompute_options(n)

    # Canonical choices for vertex 0: P_0 = empty, N_0 = {1, ..., k} for 1 <= k <= n-1
    v0_opts = []
    for k in range(1, n):
        target_nm = sum(1 << j for j in range(1, k + 1))
        for idx in range(M):
            if pm_arr[0][idx] == 0 and nm_arr[0][idx] == target_nm:
                v0_opts.append((k, idx))
                break

    nodes = 0
    found = 0

    def assign_and_recurse(best_v, c, rem, fp_mask, dom, Pos, Neg):
        nfp = fp_mask & eq_arr[best_v][c]
        pec = pe_arr[best_v][c]
        nec = ne_arr[best_v][c]
        act_c = act_arr[best_v][c]
        Pos_k = Pos[best_v]
        Neg_k = Neg[best_v]

        new_Pos = [row[:] for row in Pos]
        new_Neg = [row[:] for row in Neg]
        new_dom = dom[:]
        rem_set = set(rem)

        # Incrementally update signed reachability (Pos, Neg) when adding all
        # incoming edges into best_v, and filter unassigned domains by deltas.
        for u in range(n):
            pu = pec[u]
            nu = nec[u]
            Pos_u = Pos[u]
            Neg_u = Neg[u]
            for j, pj, nj in act_c:
                if pj:
                    pu |= Pos_u[j] & pj
                    nu |= Neg_u[j] & pj
                if nj:
                    pu |= Neg_u[j] & nj
                    nu |= Pos_u[j] & nj
            if pu or nu:
                old_p_uk = Pos_u[best_v]
                old_n_uk = Neg_u[best_v]
                dp = pu & ~old_p_uk
                dn = nu & ~old_n_uk
                if dp:
                    new_Pos[u][best_v] = old_p_uk | dp
                if dn:
                    new_Neg[u][best_v] = old_n_uk | dn

                is_rem = u in rem_set
                du = new_dom[u] if is_rem else 0
                if is_rem:
                    if dp:
                        nneg = no_neg_edge[u][best_v]
                        m = dp
                        while m:
                            lsb = m & -m
                            du &= nneg[lsb.bit_length() - 1]
                            if du == 0:
                                return
                            m ^= lsb
                    if dn:
                        npos = no_pos_edge[u][best_v]
                        m = dn
                        while m:
                            lsb = m & -m
                            du &= npos[lsb.bit_length() - 1]
                            if du == 0:
                                return
                            m ^= lsb

                nPu = new_Pos[u]
                nNu = new_Neg[u]
                for w in range(n):
                    pkv = Pos_k[w]
                    nkv = Neg_k[w]
                    add_p = 0
                    add_n = 0
                    if pu:
                        if pkv:
                            add_p |= pu & pkv
                        if nkv:
                            add_n |= pu & nkv
                    if nu:
                        if nkv:
                            add_p |= nu & nkv
                        if pkv:
                            add_n |= nu & pkv
                    if add_p:
                        dpw = add_p & ~nPu[w]
                        if dpw:
                            nPu[w] |= dpw
                            if is_rem:
                                nneg = no_neg_edge[u][w]
                                m = dpw
                                while m:
                                    lsb = m & -m
                                    du &= nneg[lsb.bit_length() - 1]
                                    if du == 0:
                                        return
                                    m ^= lsb
                    if add_n:
                        dnw = add_n & ~nNu[w]
                        if dnw:
                            nNu[w] |= dnw
                            if is_rem:
                                npos = no_pos_edge[u][w]
                                m = dnw
                                while m:
                                    lsb = m & -m
                                    du &= npos[lsb.bit_length() - 1]
                                    if du == 0:
                                        return
                                    m ^= lsb
                if is_rem:
                    new_dom[u] = du

        dfs(rem, nfp, new_dom, new_Pos, new_Neg)

    def propagate_fp(unassigned, fp_mask, dom):
        """Unit propagation on remaining fixed-point candidate states."""
        changed = True
        while changed:
            changed = False
            s_mask = fp_mask
            while s_mask:
                lsb = s_mask & -s_mask
                s = lsb.bit_length() - 1
                s_mask ^= lsb
                killer_v = -1
                killer_cnt = 0
                for v in unassigned:
                    if dom[v] & killers[v][s]:
                        killer_v = v
                        killer_cnt += 1
                        if killer_cnt > 1:
                            break
                if killer_cnt == 0:
                    return False
                if killer_cnt == 1:
                    nd = dom[killer_v] & killers[killer_v][s]
                    if nd != dom[killer_v]:
                        dom[killer_v] = nd
                        if nd == 0:
                            return False
                        changed = True
        return True

    def dfs(unassigned, fp_mask, dom, Pos, Neg):
        nonlocal nodes, found
        nodes += 1
        if not unassigned:
            if fp_mask == 0:
                found += 1
            return

        if fp_mask != 0:
            if not propagate_fp(unassigned, fp_mask, dom):
                return

        if len(unassigned) == 1:
            v = unassigned[0]
            if dom[v]:
                found += dom[v].bit_count()
            return

        # Choose minimum of vertex-MRV and state-cover-MRV
        best_v = unassigned[0]
        best_v_cnt = dom[best_v].bit_count()
        for v in unassigned[1:]:
            c = dom[v].bit_count()
            if c < best_v_cnt:
                best_v_cnt = c
                best_v = v

        best_s = -1
        best_s_cnt = best_v_cnt
        s_mask = fp_mask
        while s_mask:
            lsb = s_mask & -s_mask
            s = lsb.bit_length() - 1
            s_mask ^= lsb
            tot = 0
            for v in unassigned:
                tot += (dom[v] & killers[v][s]).bit_count()
                if tot >= best_s_cnt:
                    break
            if tot < best_s_cnt:
                best_s_cnt = tot
                best_s = s
                if best_s_cnt <= 2:
                    break

        if best_s != -1:
            # Disjoint state-cover branching on best_s
            cur_dom = dom[:]
            vs = sorted(unassigned, key=lambda v: (cur_dom[v] & killers[v][best_s]).bit_count())
            for v in vs:
                kv = cur_dom[v] & killers[v][best_s]
                if kv:
                    rem = [u for u in unassigned if u != v]
                    d = kv
                    while d:
                        lsb = d & -d
                        c = lsb.bit_length() - 1
                        d ^= lsb
                        assign_and_recurse(v, c, rem, fp_mask, cur_dom, Pos, Neg)
                    cur_dom[v] &= ~killers[v][best_s]
                    if cur_dom[v] == 0:
                        break
        else:
            rem = [u for u in unassigned if u != best_v]
            d = dom[best_v]
            while d:
                lsb = d & -d
                c = lsb.bit_length() - 1
                d ^= lsb
                assign_and_recurse(best_v, c, rem, fp_mask, dom, Pos, Neg)

    e0 = 1  # state (1, 0, ..., 0), which is NOT killed by f_0
    for k, c0 in v0_opts:
        base_dom = [all_opts_mask] * n
        base_dom[0] = 1 << c0
        for u in range(1, n):
            base_dom[u] &= ~pure_neg_lt[u][k]

        init_P = [[0] * n for _ in range(n)]
        init_N = [[0] * n for _ in range(n)]
        nfp = full & eq_arr[0][c0]
        pe0 = pe_arr[0][c0]
        ne0 = ne_arr[0][c0]
        ok = True
        for u in range(1, n):
            init_P[u][0] = pe0[u]
            init_N[u][0] = ne0[u]
            du = base_dom[u]
            m = pe0[u]
            nneg = no_neg_edge[u][0]
            while m:
                lsb = m & -m
                du &= nneg[lsb.bit_length() - 1]
                m ^= lsb
            m = ne0[u]
            npos = no_pos_edge[u][0]
            while m:
                lsb = m & -m
                du &= npos[lsb.bit_length() - 1]
                m ^= lsb
            if du == 0:
                ok = False
                break
            base_dom[u] = du

        if not ok:
            continue

        # Case A: some vertex in {1..k} kills e0 -> WLOG vertex 1
        # Stabilizer is S_{2..k} x S_{k+1..n-1}; since f_1(e0)=1, P_1 <= {0},
        # so canonicalize N_1 to prefixes on {2..k} and {k+1..n-1}.
        candA = base_dom[1] & killers[1][e0]
        canonA = 0
        d = candA
        while d:
            lsb = d & -d
            c = lsb.bit_length() - 1
            d ^= lsb
            nm = nm_arr[1][c]
            g1 = [(nm >> j) & 1 for j in range(2, k + 1)]
            g2 = [(nm >> j) & 1 for j in range(k + 1, n)]
            if g1 == sorted(g1, reverse=True) and g2 == sorted(g2, reverse=True):
                canonA |= lsb
        if canonA:
            domA = base_dom[:]
            domA[1] = canonA
            remA = list(range(2, n))
            d = canonA
            while d:
                lsb = d & -d
                c1 = lsb.bit_length() - 1
                d ^= lsb
                assign_and_recurse(1, c1, remA, nfp, domA, init_P, init_N)

        # Case B: no vertex in {1..k} kills e0, so some vertex in {k+1..n-1}
        # kills e0 -> WLOG vertex k+1. Stabilizer is S_{1..k} x S_{k+2..n-1}.
        if k < n - 1:
            domB = base_dom[:]
            okB = True
            for u in range(1, k + 1):
                domB[u] &= ~killers[u][e0]
                if domB[u] == 0:
                    okB = False
                    break
            if okB:
                vB = k + 1
                candB = domB[vB] & killers[vB][e0]
                canonB = 0
                d = candB
                while d:
                    lsb = d & -d
                    c = lsb.bit_length() - 1
                    d ^= lsb
                    nm = nm_arr[vB][c]
                    g1 = [(nm >> j) & 1 for j in range(1, k + 1)]
                    g2 = [(nm >> j) & 1 for j in range(k + 2, n)]
                    if g1 == sorted(g1, reverse=True) and g2 == sorted(g2, reverse=True):
                        canonB |= lsb
                if canonB:
                    domB[vB] = canonB
                    remB = [u for u in range(1, n) if u != vB]
                    d = canonB
                    while d:
                        lsb = d & -d
                        cB = lsb.bit_length() - 1
                        d ^= lsb
                        assign_and_recurse(vB, cB, remB, nfp, domB, init_P, init_N)

    if found != 0:
        raise AssertionError(f"Counterexample found at n={n}: count={found}")
    ms = (time.monotonic_ns() - t0) // 1_000_000
    print(f"[n={n}] Certified UNSAT: nodes={nodes}, found=0 ({ms} ms)", file=sys.stderr, flush=True)


def main():
    certify_n1()
    for n in (2, 3, 4, 5, 6):
        certify_dimension_n(n)
    certify_ruet12()
    print(json.dumps({"interval": ["7", "12"]}))


if __name__ == "__main__":
    main()

"""Certified lower bound d_wedge >= 7 (enclosure [7, 12]) for the smallest
dimension of an and-net with no local negative cycle and no fixed point.

Theorem proved from scratch by this script (pure Python 3.12 stdlib, exact
integer/bitmask arithmetic, zero floating-point operations):
    Every extended and-net of dimension n <= 6 (where each coordinate f_i is
    either a conjunction of literals prod_{j in P_i} x_j * prod_{j in N_i} (1-x_j)
    with P_i disjoint from N_i, or the constant 0 function) that has no local
    negative cycle has at least one fixed point.

In particular, every ordinary and-net of dimension n <= 6 with no local
negative cycle has a fixed point, establishing d_wedge >= 7 (improving the
previously known lower bound d_wedge >= 6 from Tonello-Farcot-Chaouiya 2018).
Combined with Ruet's 12-dimensional construction (arXiv:1512.01573, Discrete
Appl. Math. 2017), this certifies the enclosure d_wedge in [7, 12].

Proof structure (complete induction on n = 1, 2, 3, 4, 5, 6):
  1. Base case n = 1: verified directly over all 4 extended 1-dimensional
     and-nets {0, 1, x_0, 1 - x_0}.
  2. Lemma 1 (No negative self-loops): if i in N_i (with P_i disjoint from N_i),
     evaluate at x* with x*_j = 1 iff j in P_i. Then all literals of f_i other
     than (1 - x_i) evaluate to 1 at x*, so f_i(x*) = 1 and f_i(x* ^ e_i) = 0;
     hence i ->- i is a local negative 1-cycle in G(f)(x*).
  3. Lemma 2 (No constant-0 or constant-1 coordinate): if f is an n-dimensional
     extended and-net (n >= 2) with f_k identically c in {0, 1}, restricting to
     the hyperplane {x : x_k = c} gives an (n-1)-dimensional extended and-net g:
       - If c = 1: g_i(y) = 0 whenever f_i == 0 or k in N_i, else drop k from P_i.
       - If c = 0: g_i(y) = 0 whenever f_i == 0 or k in P_i, else drop k from N_i.
     Any fixed point y of g yields the fixed point (y, x_k = c) of f, and for
     every y, G(g)(y) is the induced subgraph of G(f)(y, x_k = c) on V minus {k}.
     By induction on n - 1, no such counterexample exists.
  4. Exhaustive exact search for pure non-constant n-dimensional and-nets
     without negative self-loops (n = 2, 3, 4, 5, 6):
       - Symmetry breaking (exact, lossless):
         (a) State 0 = (0,...,0) is not a fixed point, so Z = {i : P_i = empty}
             is nonempty. Permute coordinates so vertex 0 is in Z with minimal
             |N_0| = k >= 1 among all vertices in Z, and N_0 = {1, ..., k}.
             Every vertex j in {1..n-1} with P_j = empty satisfies |N_j| >= k.
         (b) State e_0 = (1, 0,...,0) has f_0(e_0) = 1 = (e_0)_0 (since P_0 =
             empty and 0 not in N_0), so some vertex v in {1..n-1} must kill
             e_0 (i.e. f_v(e_0) = 1, meaning P_v subseteq {0} and 0 not in N_v).
             * Case A: some v in {1..k} kills e_0. Using the stabilizer
               S_{1..k} x S_{k+1..n-1}, permute v to 1, and permute N_1 inside
               {2..k} and inside {k+1..n-1} to prefixes (since P_1 subseteq {0},
               P_1 is unaffected).
             * Case B: no v in {1..k} kills e_0, and some v in {k+1..n-1}
               kills e_0 (requires k < n - 1). Restrict all j in {1..k} to fix
               e_0, permute v to k+1 via S_{k+1..n-1}, and permute N_{k+1}
               inside {1..k} and inside {k+2..n-1} to prefixes.
       - Exact state-driven hitting-set branching:
         At every search node, if alive_fp == 0 (all 2^n states killed with no
         local negative cycle on assigned vertices), setting unassigned vertices
         to identity f_j(x) = x_j produces a valid counterexample immediately.
         Otherwise pick an alive state x* in alive_fp minimizing the total
         number of killer rows across unassigned vertices, and partition all
         completions disjointly by the first unassigned vertex v that kills x*
         (earlier vertices are restricted to fix x*). Every partial assignment
         is checked for pairwise local negative 2-cycles (compat2) and exact
         bit-parallel signed reachability (has_neg_cycle_through).
  5. Built-in independent cross-checks:
       - Brute-force enumeration of all 7^2 = 49 (n=2) and 19^3 = 6,859 (n=3)
         extended and-nets using an independent literal Tarjan-SCC + 2-coloring
         local negative-cycle checker.
       - Agreement test between the literal 2-coloring checker and our
         bit-parallel reachability checker on 200 deterministic n=6 and-nets.
       - Positive control verifying that disabling negative-cycle filtering
         immediately finds a 3-dimensional fixed-point-free and-net.
"""

import json
import time


def literal_has_fixed_point(n, spec):
    """Independent literal fixed-point check.
    spec[i] is None for constant 0, or (P_i, N_i) bitmasks.
    """
    for x in range(1 << n):
        ok = True
        for i in range(n):
            entry = spec[i]
            if entry is None:
                val = 0
            else:
                P, N = entry
                val = 1 if ((x & P) == P and (x & N) == 0) else 0
            if val != ((x >> i) & 1):
                ok = False
                break
        if ok:
            return True
    return False


def literal_has_local_neg_cycle(n, spec):
    """Independent literal checker matching the problem definition directly:
    for each state x in {0,1}^n, construct G(f)(x) via finite differences
    f_i(x ^ e_j) != f_i(x), find strongly connected components (Tarjan), and
    test whether each SCC admits a consistent 2-coloring (every positive arc
    keeps color, every negative arc flips color). A signed digraph has no
    negative cycle iff every SCC is 2-colorable.
    """
    num_states = 1 << n

    def eval_i(i, x):
        entry = spec[i]
        if entry is None:
            return 0
        P, N = entry
        return 1 if ((x & P) == P and (x & N) == 0) else 0

    for x in range(num_states):
        fx = [eval_i(i, x) for i in range(n)]
        adj = [[] for _ in range(n)]
        for i in range(n):
            for j in range(n):
                fxj = eval_i(i, x ^ (1 << j))
                if fxj != fx[i]:
                    xj = (x >> j) & 1
                    # Positive if f_i changes in same direction as x_j:
                    # i.e. (fxj - fx[i]) and ((1 - xj) - xj) have same sign.
                    df = fxj - fx[i]
                    dx = (1 - xj) - xj
                    sign = 1 if (df * dx > 0) else -1
                    if i == j and sign == -1:
                        return True
                    adj[j].append((i, sign))

        # Tarjan SCC
        index = 0
        indices = [-1] * n
        lowlink = [0] * n
        on_stack = [False] * n
        stack = []
        sccs = []

        def strongconnect(v):
            nonlocal index
            indices[v] = index
            lowlink[v] = index
            index += 1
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

        # 2-color each SCC
        for comp in sccs:
            if len(comp) == 1:
                v = comp[0]
                for w, sgn in adj[v]:
                    if w == v and sgn == -1:
                        return True
                continue
            comp_set = set(comp)
            color = {comp[0]: 0}
            queue = [comp[0]]
            head = 0
            while head < len(queue):
                u = queue[head]
                head += 1
                cu = color[u]
                for w, sgn in adj[u]:
                    if w not in comp_set:
                        continue
                    want = cu if sgn == 1 else (1 - cu)
                    if w not in color:
                        color[w] = want
                        queue.append(w)
                    elif color[w] != want:
                        return True
    return False


def verify_base_and_cross_checks():
    """Verify base case n=1, brute-force n=2,3 extended and-nets, positive
    control, and agreement between bit-parallel reachability and literal SCC
    2-coloring on n=6.
    """
    # 1. Base case n = 1: all 4 extended and-nets
    ext_n1 = [None, (0, 0), (1, 0), (0, 1)]
    for row in ext_n1:
        spec = [row]
        if not literal_has_fixed_point(1, spec) and not literal_has_local_neg_cycle(1, spec):
            raise RuntimeError(f"Base case n=1 failed on {spec}")

    # 2. Brute-force n = 2 (all 7^2 = 49 extended and-nets) and n = 3 (all 19^3 = 6,859)
    for n in (2, 3):
        full = (1 << n) - 1
        opts = [None]
        for P in range(1 << n):
            rem = full ^ P
            N = rem
            while True:
                opts.append((P, N))
                if N == 0:
                    break
                N = (N - 1) & rem
        # Sanity check count: 3^n + 1? Wait: for n=2, 3^2+1 = 10; for n=3, 3^3+1 = 28 (with self-loops included!)
        expected = (3 ** n) + 1
        if len(opts) != expected:
            raise RuntimeError(f"Unexpected extended row count for n={n}: {len(opts)} != {expected}")
        if n == 2:
            for r0 in opts:
                for r1 in opts:
                    spec = [r0, r1]
                    if not literal_has_fixed_point(2, spec) and not literal_has_local_neg_cycle(2, spec):
                        raise RuntimeError(f"Brute force n=2 counterexample: {spec}")
        else:
            # For n=3, exclude negative self-loops (covered by Lemma 1, also verified below) to check 19^3 = 6,859
            opts_no_nsl = [
                [r for r in opts if r is None or not ((r[1] >> i) & 1)]
                for i in range(3)
            ]
            for i in range(3):
                if len(opts_no_nsl[i]) != 19:
                    raise RuntimeError(f"Unexpected n=3 no-NSL row count: {len(opts_no_nsl[i])}")
            for r0 in opts_no_nsl[0]:
                for r1 in opts_no_nsl[1]:
                    for r2 in opts_no_nsl[2]:
                        spec = [r0, r1, r2]
                        if not literal_has_fixed_point(3, spec) and not literal_has_local_neg_cycle(3, spec):
                            raise RuntimeError(f"Brute force n=3 counterexample: {spec}")

    # 3. Verify Lemma 1 explicitly on all rows with i in N_i for n = 1, 2, 3
    for n in (1, 2, 3):
        full = (1 << n) - 1
        for P in range(1 << n):
            rem = full ^ P
            N = rem
            while True:
                if N & 1:  # 0 in N_0
                    spec = [(P, N)] + [None] * (n - 1)
                    if not literal_has_local_neg_cycle(n, spec):
                        raise RuntimeError(f"Lemma 1 failed for n={n}, P={P}, N={N}")
                if N == 0:
                    break
                N = (N - 1) & rem

    # 4. Positive control: 3-cycle f_0 = ~x_2, f_1 = ~x_0, f_2 = ~x_1
    cyc3 = [(0, 4), (0, 1), (0, 2)]
    if literal_has_fixed_point(3, cyc3):
        raise RuntimeError("Positive control failed: 3-cycle unexpectedly has fixed point")
    if not literal_has_local_neg_cycle(3, cyc3):
        raise RuntimeError("Positive control failed: 3-cycle unexpectedly has no local negative cycle")


def build_bit_parallel_tables(n):
    num_states = 1 << n
    rows_P = [[] for _ in range(n)]
    rows_N = [[] for _ in range(n)]
    rows_fix = [[] for _ in range(n)]
    rows_ap = [[] for _ in range(n)]
    rows_an = [[] for _ in range(n)]

    for i in range(n):
        bit_i = 1 << i
        for P in range(num_states):
            remN = ((num_states - 1) ^ P) & ~bit_i
            N = remN
            while True:
                if P != 0 or N != 0:
                    fix = 0
                    ap = [0] * n
                    an = [0] * n
                    for x in range(num_states):
                        val = 1 if ((x & P) == P and (x & N) == 0) else 0
                        if val == ((x >> i) & 1):
                            fix |= 1 << x
                        for j in range(n):
                            bj = 1 << j
                            if P & bj:
                                P2 = P ^ bj
                                if (x & P2) == P2 and (x & N) == 0:
                                    ap[j] |= 1 << x
                            elif N & bj:
                                N2 = N ^ bj
                                if (x & P) == P and (x & N2) == 0:
                                    an[j] |= 1 << x
                    rows_P[i].append(P)
                    rows_N[i].append(N)
                    rows_fix[i].append(fix)
                    rows_ap[i].append(tuple(ap))
                    rows_an[i].append(tuple(an))
                if N == 0:
                    break
                N = (N - 1) & remN

    expected_rows = 2 * (3 ** (n - 1)) - 1
    for i in range(n):
        if len(rows_P[i]) != expected_rows:
            raise RuntimeError(f"Row count mismatch at n={n}: {len(rows_P[i])} != {expected_rows}")

    return rows_P, rows_N, rows_fix, rows_ap, rows_an


def bit_parallel_has_any_neg_cycle(n, rows_ap, rows_an, chosen):
    """Check whether full n-vertex assignment `chosen` has any local negative
    cycle by checking signed reachability from every vertex v = 0..n-1.
    """
    verts = list(range(n))
    for v in verts:
        rp = [0] * n
        rn = [0] * n
        for u in verts:
            ru = chosen[u]
            rp[u] = rows_ap[u][ru][v]
            rn[u] = rows_an[u][ru][v]
        if rn[v]:
            return True
        for _ in range(1, n):
            changed = False
            nrp = rp[:]
            nrn = rn[:]
            for u in verts:
                ru = chosen[u]
                apu = rows_ap[u][ru]
                anu = rows_an[u][ru]
                addp = 0
                addn = 0
                for w in verts:
                    rpw = rp[w]
                    if rpw:
                        addp |= rpw & apu[w]
                        addn |= rpw & anu[w]
                    rnw = rn[w]
                    if rnw:
                        addp |= rnw & anu[w]
                        addn |= rnw & apu[w]
                if (addp & ~nrp[u]) or (addn & ~nrn[u]):
                    nrp[u] |= addp
                    nrn[u] |= addn
                    changed = True
            if nrn[v]:
                return True
            if not changed:
                break
            rp = nrp
            rn = nrn
    return False


def solve_exact_n(n, check_neg_cycles=True, run_agreement_test=False):
    num_states = 1 << n
    all_states = (1 << num_states) - 1
    rows_P, rows_N, rows_fix, rows_ap, rows_an = build_bit_parallel_tables(n)
    num_rows = len(rows_P[0])

    if run_agreement_test:
        # Deterministic LCG test of 200 pseudo-random n-dimensional and-nets
        state = 123456789
        for _ in range(200):
            chosen_t = []
            spec_t = []
            for i in range(n):
                state = (1103515245 * state + 12345) & 0x7FFFFFFF
                ri = state % num_rows
                chosen_t.append(ri)
                spec_t.append((rows_P[i][ri], rows_N[i][ri]))
            lit_fp = literal_has_fixed_point(n, spec_t)
            fast_fp = True
            m = all_states
            for i in range(n):
                m &= rows_fix[i][chosen_t[i]]
            fast_fp = (m != 0)
            if lit_fp != fast_fp:
                raise RuntimeError("Fixed-point disagreement between literal and bit-parallel checkers")
            lit_nc = literal_has_local_neg_cycle(n, spec_t)
            fast_nc = bit_parallel_has_any_neg_cycle(n, rows_ap, rows_an, chosen_t)
            if lit_nc != fast_nc:
                raise RuntimeError("Local-negative-cycle disagreement between literal and bit-parallel checkers")

    kills_x = [[0] * num_states for _ in range(n)]
    fixes_x = [[0] * num_states for _ in range(n)]
    for i in range(n):
        rf = rows_fix[i]
        for ri in range(num_rows):
            bit_r = 1 << ri
            fm = rf[ri]
            for x in range(num_states):
                if (fm >> x) & 1:
                    fixes_x[i][x] |= bit_r
                else:
                    kills_x[i][x] |= bit_r

    full_dom = (1 << num_rows) - 1
    compat2 = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            tbl = [0] * num_rows
            if not check_neg_cycles:
                tbl = [full_dom] * num_rows
            else:
                ap_i = rows_ap[i]
                an_i = rows_an[i]
                ap_j = rows_ap[j]
                an_j = rows_an[j]
                for ri in range(num_rows):
                    api_j = ap_i[ri][j]
                    ani_j = an_i[ri][j]
                    if api_j == 0 and ani_j == 0:
                        tbl[ri] = full_dom
                    else:
                        mask = 0
                        for rj in range(num_rows):
                            if (api_j & an_j[rj][i]) == 0 and (ani_j & ap_j[rj][i]) == 0:
                                mask |= 1 << rj
                        tbl[ri] = mask
            compat2[i][j] = tbl

    def has_neg_cycle_through(v, assigned_list, chosen):
        rp = [0] * n
        rn = [0] * n
        for u in assigned_list:
            ru = chosen[u]
            rp[u] = rows_ap[u][ru][v]
            rn[u] = rows_an[u][ru][v]
        if rn[v]:
            return True
        steps = len(assigned_list)
        for _ in range(1, steps):
            changed = False
            nrp = rp[:]
            nrn = rn[:]
            for u in assigned_list:
                ru = chosen[u]
                apu = rows_ap[u][ru]
                anu = rows_an[u][ru]
                addp = 0
                addn = 0
                for w in assigned_list:
                    rpw = rp[w]
                    if rpw:
                        addp |= rpw & apu[w]
                        addn |= rpw & anu[w]
                    rnw = rn[w]
                    if rnw:
                        addp |= rnw & anu[w]
                        addn |= rnw & apu[w]
                if (addp & ~nrp[u]) or (addn & ~nrn[u]):
                    nrp[u] |= addp
                    nrn[u] |= addn
                    changed = True
            if nrn[v]:
                return True
            if not changed:
                break
            rp = nrp
            rn = nrn
        return False

    nodes = 0
    found = False

    def dfs(depth, assigned_list, unass_list, alive_fp, chosen, doms):
        nonlocal nodes, found
        if found:
            return
        nodes += 1
        if alive_fp == 0:
            found = True
            return
        if depth == n:
            return

        best_x = -1
        best_tot = 10**9
        best_cpv = None
        m_fp = alive_fp
        while m_fp:
            lsb = m_fp & -m_fp
            x = lsb.bit_length() - 1
            m_fp ^= lsb
            tot = 0
            cpv = []
            for j in unass_list:
                c = (doms[j] & kills_x[j][x]).bit_count()
                cpv.append(c)
                tot += c
                if tot >= best_tot:
                    break
            else:
                if tot == 0:
                    return
                if tot < best_tot:
                    best_tot = tot
                    best_x = x
                    best_cpv = cpv
                    if best_tot == 1:
                        break

        order = [idx for idx, c in enumerate(best_cpv) if c > 0]
        order.sort(key=lambda idx: best_cpv[idx])

        cur_doms = doms[:]
        last_depth = (depth == n - 1)
        for idx in order:
            v = unass_list[idx]
            next_assigned = assigned_list + [v]
            next_unass = [j for j in unass_list if j != v]
            rf_v = rows_fix[v]
            km = cur_doms[v] & kills_x[v][best_x]
            while km:
                lsb = km & -km
                rv = lsb.bit_length() - 1
                km ^= lsb
                next_fp = alive_fp & rf_v[rv]
                if last_depth and next_fp != 0:
                    continue
                chosen[v] = rv
                if check_neg_cycles and depth >= 2 and has_neg_cycle_through(v, next_assigned, chosen):
                    continue
                if next_fp == 0:
                    found = True
                    return
                next_doms = cur_doms[:]
                ok = True
                c2_v = compat2[v]
                for j in next_unass:
                    nd = cur_doms[j] & c2_v[j][rv]
                    if nd == 0:
                        ok = False
                        break
                    next_doms[j] = nd
                if not ok:
                    continue
                dfs(depth + 1, next_assigned, next_unass, next_fp, chosen, next_doms)
                if found:
                    return

            cur_doms[v] &= fixes_x[v][best_x]
            if cur_doms[v] == 0:
                break

    def is_prefix_canonical(mask, lo, hi):
        seen_zero = False
        for i in range(lo, hi + 1):
            if (mask >> i) & 1:
                if seen_zero:
                    return False
            else:
                seen_zero = True
        return True

    chosen = [-1] * n
    jobs = 0
    for k in range(1, n):
        targetN = ((1 << k) - 1) << 1
        r0 = next(r for r in range(num_rows) if rows_P[0][r] == 0 and rows_N[0][r] == targetN)
        chosen[0] = r0
        base_doms = [0] * n
        for j in range(1, n):
            d = compat2[0][j][r0]
            for rj in range(num_rows):
                if rows_P[j][rj] == 0 and rows_N[j][rj].bit_count() < k:
                    d &= ~(1 << rj)
            base_doms[j] = d
        alive0 = all_states & rows_fix[0][r0]

        # Case A: some vertex in {1..k} kills e_0 = 1 -> WLOG vertex 1
        km = base_doms[1] & kills_x[1][1]
        while km:
            lsb = km & -km
            r1 = lsb.bit_length() - 1
            km ^= lsb
            if not is_prefix_canonical(rows_N[1][r1], 2, k):
                continue
            if not is_prefix_canonical(rows_N[1][r1], k + 1, n - 1):
                continue
            chosen[1] = r1
            doms = base_doms[:]
            ok = True
            for j in range(2, n):
                doms[j] = base_doms[j] & compat2[1][j][r1]
                if doms[j] == 0:
                    ok = False
                    break
            if ok:
                jobs += 1
                dfs(2, [0, 1], list(range(2, n)), alive0 & rows_fix[1][r1], chosen, doms)
                if found:
                    return True, jobs, nodes

        # Case B: no vertex in {1..k} kills e_0, some vertex in {k+1..n-1} kills e_0 -> WLOG vertex k+1
        if k < n - 1:
            domsB = base_doms[:]
            okB = True
            for j in range(1, k + 1):
                domsB[j] &= fixes_x[j][1]
                if domsB[j] == 0:
                    okB = False
                    break
            if okB:
                v = k + 1
                km = domsB[v] & kills_x[v][1]
                while km:
                    lsb = km & -km
                    rv = lsb.bit_length() - 1
                    km ^= lsb
                    if not is_prefix_canonical(rows_N[v][rv], 1, k):
                        continue
                    if not is_prefix_canonical(rows_N[v][rv], k + 2, n - 1):
                        continue
                    chosen[v] = rv
                    doms = domsB[:]
                    unass = [j for j in range(1, n) if j != v]
                    ok = True
                    for j in unass:
                        doms[j] = domsB[j] & compat2[v][j][rv]
                        if doms[j] == 0:
                            ok = False
                            break
                    if ok:
                        jobs += 1
                        dfs(2, [0, v], unass, alive0 & rows_fix[v][rv], chosen, doms)
                        if found:
                            return True, jobs, nodes

    return found, jobs, nodes


def main():
    t0 = time.perf_counter()
    print("Step 1: Base case n=1, Lemma 1 check, brute-force n=2,3, positive control...", flush=True)
    verify_base_and_cross_checks()

    # Positive control on solver itself: relaxing negative-cycle check on n=3 must find a solution
    found_relaxed, _, _ = solve_exact_n(3, check_neg_cycles=False)
    if not found_relaxed:
        raise RuntimeError("Positive control failed: relaxed n=3 solver did not find a solution")
    print("  Cross-checks and positive controls passed.", flush=True)

    print("Step 2: Exhaustive inductive verification for n = 2, 3, 4, 5, 6...", flush=True)
    for n in (2, 3, 4, 5, 6):
        tn = time.perf_counter()
        found, jobs, nodes = solve_exact_n(
            n,
            check_neg_cycles=True,
            run_agreement_test=(n == 6),
        )
        dt = time.perf_counter() - tn
        print(
            f"  n={n}: found={found}, depth2_jobs={jobs}, nodes={nodes}, elapsed={dt:.2f}s",
            flush=True,
        )
        if found:
            raise RuntimeError(f"Unexpected counterexample found at n={n}!")

    total_dt = time.perf_counter() - t0
    print(f"All checks passed in {total_dt:.2f}s. Certified d_wedge >= 7 (enclosure [7, 12]).", flush=True)
    print(json.dumps({"interval": ["7", "12"]}))


if __name__ == "__main__":
    main()

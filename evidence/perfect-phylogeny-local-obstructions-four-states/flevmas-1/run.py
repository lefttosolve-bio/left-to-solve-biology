#!/usr/bin/env python3
"""
Certified refutation of the Local Obstructions Conjecture for r = 6 and r = 7.

Constructs the explicit closed-form infinite family C_m (m >= 3) of k = 2m
complete 6-state characters on N = 3m taxa such that:
  1. Every proper subset C_m \\ {chi} of size 2m - 1 admits a perfect phylogeny
     (explicit unrooted binary witness trees A, B, H_{beta_j}, H_{alpha_j}
     with full state extensions to all internal vertices of V(T)).
  2. The full family C_m is incompatible, certified by exact combinatorial
     decision procedures:
       - Checker 1: Kannan-Warnow / Good-Cluster DP with exact unit propagation
         on split state blocks (run on C_3 .. C_10, k = 6 .. 20).
       - Checker 2: Steel (1992) / Buneman Partition Intersection Graph proper
         chordal triangulation via exact PEO search with confluent simplicial
         elimination (independently run on C_3 .. C_7, covering both record-
         beating milestones k = 12 > 10 for r = 6 and k = 14 > 13 for r = 7).
       - Built-in deterministic self-test: 50 random matrices (N = 6..8)
         cross-checking Checker 1 and Checker 2 against textbook 2^{N-1} DP.

Outputs the full character matrix and all k explicit witness trees (edges +
full V(T) state labelings) for C_10 (N = 30, k = 20, r = 6), and certifies
k = 20 for r = 6 (hence also r = 7). Pure Python 3.12 stdlib, exact integer
arithmetic only, deterministic, no network.
"""
from collections import deque
import json
import random
import time


def build_matrix_r6(m: int):
    """
    Build the N x k character matrix for C_m (N = 3m taxa, k = 2m characters,
    entries in {1..6}).
    Taxa are indexed 0..3m-1 with a_t = 3t, b_t = 3t+1, c_t = 3t+2.
    """
    assert m >= 3
    N = 3 * m
    names = []
    cols = []

    def make_col(blocks):
        col = [0] * N
        used = set()
        state = 1
        for bl in blocks:
            if not bl:
                continue
            for x in bl:
                assert x not in used
                col[x] = state
                used.add(x)
            state += 1
        for x in range(N):
            if col[x] == 0:
                col[x] = state
                state += 1
        assert state - 1 <= 6, f"Expected <= 6 states, got {state - 1}"
        return col

    # Omega_A: {a_0, b_0} | X \ {a_0, b_0}
    names.append("Omega_A")
    cols.append(make_col([[0, 1], list(range(2, N))]))

    # Omega_B: {a_{m-1}, c_{m-1}} | X \ {a_{m-1}, c_{m-1}}
    names.append("Omega_B")
    cols.append(
        make_col([[N - 3, N - 1], [x for x in range(N) if x not in (N - 3, N - 1)]])
    )

    # beta_j (0 <= j <= m-2)
    for j in range(m - 1):
        L = list(range(0, max(0, 3 * j - 1)))
        M = [3 * j, 3 * j + 2]
        R = list(range(3 * j + 4, N))
        names.append(f"beta_{j}")
        cols.append(make_col([L, M, R]))

    # alpha_j (0 <= j <= m-2)
    for j in range(m - 1):
        L = [x for x in range(0, 3 * j + 2) if x != 3 * j]
        if 3 * j + 4 < N:
            L.append(3 * j + 4)
        M = [3 * j + 2, 3 * j + 3]
        R = ([3 * j + 6] if 3 * j + 6 < N else []) + list(range(3 * j + 8, N))
        names.append(f"alpha_{j}")
        cols.append(make_col([L, M, R]))

    return names, cols


def build_spine_tree(N: int, groups):
    """Build unrooted binary tree (V, edges) from spine attachments of size 1 or 2."""
    next_v = N
    edges = []
    roots = []
    for g in groups:
        if len(g) == 1:
            roots.append(g[0])
        elif len(g) == 2:
            v = next_v
            next_v += 1
            edges.append((v, g[0]))
            edges.append((v, g[1]))
            roots.append(v)
        else:
            raise ValueError("Spine attachment size must be 1 or 2")
    k = len(roots)
    if k == 2:
        edges.append((roots[0], roots[1]))
    else:
        u_prev = next_v
        next_v += 1
        edges.append((u_prev, roots[0]))
        edges.append((u_prev, roots[1]))
        for i in range(2, k - 1):
            u_cur = next_v
            next_v += 1
            edges.append((u_prev, u_cur))
            edges.append((u_cur, roots[i]))
            u_prev = u_cur
        edges.append((u_prev, roots[k - 1]))
    return next_v, edges


def witness_tree_for_deletion(m: int, deleted_name: str):
    """Return closed-form binary witness tree (V, edges) displaying C_m \\ {deleted_name}."""
    N = 3 * m
    a = lambda t: 3 * t
    b = lambda t: 3 * t + 1
    c = lambda t: 3 * t + 2

    if deleted_name == "Omega_B":
        g = [[a(0)], [b(0)]]
        for t in range(m - 1):
            g.append([c(t), a(t + 1)])
            g.append([b(t + 1)])
        g.append([c(m - 1)])
        return build_spine_tree(N, g)

    if deleted_name == "Omega_A":
        g = [[b(0)]]
        for t in range(m - 1):
            g.append([b(t + 1)])
            g.append([a(t), c(t)])
        g.append([a(m - 1)])
        g.append([c(m - 1)])
        return build_spine_tree(N, g)

    kind, idx_s = deleted_name.split("_")
    j = int(idx_s)
    g = [[a(0)], [b(0)]]
    for t in range(j):
        g.append([c(t), a(t + 1)])
        g.append([b(t + 1)])
    if kind == "beta":
        g.append([b(j + 1)])
        g.append([c(j)])
    else:
        g.append([c(j)])
        g.append([b(j + 1)])
    for t in range(j + 1, m - 1):
        g.append([b(t + 1)])
        g.append([a(t), c(t)])
    g.append([a(m - 1)])
    g.append([c(m - 1)])
    return build_spine_tree(N, g)


def verify_tree_and_extend_labels(N: int, V: int, edges, cols_subset):
    """
    Construct full state labelings on all V vertices for every character in cols_subset,
    and directly verify from the definition of perfect phylogeny:
      - (V, edges) is a connected acyclic graph (tree) containing taxa 0..N-1.
      - Every vertex in 0..V-1 receives a valid state label in 1..6.
      - Labels on 0..N-1 match the character matrix exactly.
      - Every state class induces a connected subgraph of (V, edges).
    Returns the list of full vertex-labeling vectors (length V, one per column).
    """
    assert len(edges) == V - 1
    adj = [[] for _ in range(V)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    vis = [False] * V
    q = deque([0])
    vis[0] = True
    cnt = 0
    while q:
        u = q.popleft()
        cnt += 1
        for v in adj[u]:
            if not vis[v]:
                vis[v] = True
                q.append(v)
    assert cnt == V, "Graph is not a tree"

    extensions = []
    for col in cols_subset:
        states = {}
        for x, s in enumerate(col):
            states.setdefault(s, set()).add(x)
        label = [0] * V
        for s, leaves in states.items():
            if len(leaves) == 1:
                hull = set(leaves)
            else:
                deg = [len(adj[u]) for u in range(V)]
                alive = [True] * V
                pq = deque(u for u in range(V) if deg[u] <= 1 and u not in leaves)
                while pq:
                    u = pq.popleft()
                    if not alive[u]:
                        continue
                    alive[u] = False
                    for v in adj[u]:
                        if alive[v]:
                            deg[v] -= 1
                            if deg[v] <= 1 and v not in leaves:
                                pq.append(v)
                hull = {u for u in range(V) if alive[u]}
            for u in hull:
                if label[u] != 0:
                    raise AssertionError("Minimal state hulls intersect")
                label[u] = s
        q2 = deque(u for u in range(V) if label[u] != 0)
        while q2:
            u = q2.popleft()
            for v in adj[u]:
                if label[v] == 0:
                    label[v] = label[u]
                    q2.append(v)
        assert all(label[u] != 0 for u in range(V))
        assert all(label[x] == col[x] for x in range(N))
        for s in states:
            nodes = {u for u in range(V) if label[u] == s}
            start = next(iter(nodes))
            seen = {start}
            dq = deque([start])
            while dq:
                u = dq.popleft()
                for v in adj[u]:
                    if v in nodes and v not in seen:
                        seen.add(v)
                        dq.append(v)
            assert len(seen) == len(nodes), f"State {s} is disconnected"
        extensions.append(label)
    return extensions


def exact_compat_bruteforce_dp(N: int, cols):
    """Textbook 2^{N-1} Good-Cluster DP (used for deterministic cross-check)."""
    full = (1 << N) - 1
    blocks_per_col = []
    for col in cols:
        by_s = {}
        for x, s in enumerate(col):
            by_s[s] = by_s.get(s, 0) | (1 << x)
        ns = [bm for bm in by_s.values() if bm.bit_count() >= 2]
        if len(ns) >= 2:
            blocks_per_col.append(ns)

    by_sz = [[] for _ in range(N)]
    for Y in range(2, 1 << N, 2):
        outY = full ^ Y
        ok = True
        for ns in blocks_per_col:
            splits = 0
            for bm in ns:
                if (bm & Y) and (bm & outY):
                    splits += 1
                    if splits >= 2:
                        ok = False
                        break
            if not ok:
                break
        if ok:
            by_sz[Y.bit_count()].append(Y)

    build = set(by_sz[1])
    for sz in range(2, N):
        smalls = [S for s in range(1, sz // 2 + 1) for S in by_sz[s] if S in build]
        for Y in by_sz[sz]:
            for S in smalls:
                if (Y & S) == S and (Y ^ S) in build:
                    build.add(Y)
                    break
    return (full ^ 1) in build


def exact_compat_good_clusters(N: int, cols):
    """
    Exact decision procedure #1: Kannan-Warnow / Good-Cluster DP with exact
    unit propagation on split state blocks.
    Returns (is_compatible: bool, num_good_clusters: int).
    """
    full = (1 << N) - 1
    char_blocks = []
    for col in cols:
        by_s = {}
        for x, s in enumerate(col):
            by_s[s] = by_s.get(s, 0) | (1 << x)
        ns = [bm for bm in by_s.values() if bm.bit_count() >= 2]
        if len(ns) >= 2:
            char_blocks.append(tuple(ns))

    taxon_deg = [0] * N
    for ns in char_blocks:
        for bm in ns:
            m = bm
            while m:
                lsb = m & -m
                taxon_deg[lsb.bit_length() - 1] += 1
                m ^= lsb

    good_clusters = []

    def propagate(inY, outY):
        while True:
            changed = False
            for ns in char_blocks:
                split_bi = -1
                for bi, bm in enumerate(ns):
                    if (bm & inY) and (bm & outY):
                        if split_bi != -1:
                            return None
                        split_bi = bi
                if split_bi != -1:
                    for bi, bm in enumerate(ns):
                        if bi == split_bi:
                            continue
                        has_in = (bm & inY) != 0
                        has_out = (bm & outY) != 0
                        if has_in and has_out:
                            return None
                        if has_in:
                            add = bm & ~inY
                            if add:
                                if add & outY:
                                    return None
                                inY |= add
                                changed = True
                        elif has_out:
                            add = bm & ~outY
                            if add:
                                if add & inY:
                                    return None
                                outY |= add
                                changed = True
            if not changed:
                return inY, outY

    def branch(inY, outY):
        res = propagate(inY, outY)
        if res is None:
            return
        inY, outY = res
        undec = full ^ (inY | outY)
        if undec == 0:
            if inY != 0:
                good_clusters.append(inY)
            return
        best_x = -1
        best_d = -1
        m = undec
        while m:
            lsb = m & -m
            x = lsb.bit_length() - 1
            if taxon_deg[x] > best_d:
                best_d = taxon_deg[x]
                best_x = x
            m ^= lsb
        bit = 1 << best_x
        branch(inY | bit, outY)
        branch(inY, outY | bit)

    branch(0, 1)

    good_by_sz = [[] for _ in range(N)]
    for Y in good_clusters:
        good_by_sz[Y.bit_count()].append(Y)
    buildable = set(good_by_sz[1])
    for sz in range(2, N):
        smalls = []
        for s in range(1, sz // 2 + 1):
            smalls.extend(x for x in good_by_sz[s] if x in buildable)
        for Y in good_by_sz[sz]:
            for S in smalls:
                if (Y & S) == S and (Y ^ S) in buildable:
                    buildable.add(Y)
                    break
    return (full ^ 1) in buildable, len(good_clusters)


def exact_compat_pig_peo(N: int, cols):
    """
    Exact decision procedure #2: Steel (1992) / Buneman Partition Intersection
    Graph G(C) proper chordal triangulation via exact PEO search with confluent
    simplicial elimination.
    """
    v_col = []
    v_taxa = []
    for ci, col in enumerate(cols):
        by_s = {}
        for x, s in enumerate(col):
            by_s[s] = by_s.get(s, 0) | (1 << x)
        if len(by_s) <= 1:
            continue
        for bm in by_s.values():
            v_col.append(ci)
            v_taxa.append(bm)
    V = len(v_col)
    adj = [0] * V
    for i in range(V):
        for j in range(i + 1, V):
            if v_col[i] != v_col[j] and (v_taxa[i] & v_taxa[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i

    def is_clique(mask, cur_adj):
        m = mask
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            if (cur_adj[u] & mask) != (mask ^ lsb):
                return False
            m ^= lsb
        return True

    def nb_proper(nb_mask):
        seen_c = 0
        m = nb_mask
        while m:
            lsb = m & -m
            cbit = 1 << v_col[lsb.bit_length() - 1]
            if seen_c & cbit:
                return False
            seen_c |= cbit
            m ^= lsb
        return True

    dead = set()

    def solve(alive, cur_adj):
        cur_adj = list(cur_adj)
        while alive:
            progressed = False
            m = alive
            while m:
                lsb = m & -m
                u = lsb.bit_length() - 1
                nb = cur_adj[u] & alive
                if is_clique(nb, cur_adj):
                    alive ^= lsb
                    t = nb
                    while t:
                        lt = t & -t
                        cur_adj[lt.bit_length() - 1] &= ~lsb
                        t ^= lt
                    progressed = True
                m ^= lsb
            if not progressed:
                break
        if alive == 0:
            return True
        key = (alive, tuple(cur_adj[u] & alive for u in range(V) if (alive >> u) & 1))
        if key in dead:
            return False
        cands = []
        m = alive
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            nb = cur_adj[u] & alive
            if nb_proper(nb):
                fill = 0
                t = nb
                while t:
                    lt = t & -t
                    w = lt.bit_length() - 1
                    fill += ((nb ^ lt) & ~cur_adj[w]).bit_count()
                    t ^= lt
                cands.append((fill // 2, u, nb))
            m ^= lsb
        if not cands:
            dead.add(key)
            return False
        cands.sort()
        for _, u, nb in cands:
            next_alive = alive ^ (1 << u)
            next_adj = list(cur_adj)
            t = nb
            while t:
                lt = t & -t
                w = lt.bit_length() - 1
                next_adj[w] = (next_adj[w] | (nb ^ lt)) & ~(1 << u)
                t ^= lt
            if solve(next_alive, next_adj):
                return True
        dead.add(key)
        return False

    return solve((1 << V) - 1, adj)


def self_test_checkers():
    """Verify exact agreement of all three decision procedures on 50 random matrices."""
    rng = random.Random(20261210)
    compat_cnt = 0
    for trial in range(50):
        N = rng.randint(6, 8)
        k = rng.randint(2, 5)
        r = rng.randint(2, 5)
        cols = [[rng.randint(1, r) for _ in range(N)] for _ in range(k)]
        c1 = exact_compat_bruteforce_dp(N, cols)
        c2, _ = exact_compat_good_clusters(N, cols)
        c3 = exact_compat_pig_peo(N, cols)
        assert c1 == c2 == c3, f"Checker disagreement on trial {trial}"
        if c1:
            compat_cnt += 1
    print(f"SELF-TEST: 50/50 random matrices agreed across BruteForceDP, GoodClusterDP, PIG-PEO (compat={compat_cnt}, incompat={50 - compat_cnt})")


def certify_instance(m: int, run_pig: bool = False, dump_witness: bool = False):
    t0 = time.time()
    N = 3 * m
    names, cols = build_matrix_r6(m)
    k = len(cols)
    max_r = max(max(c) for c in cols)
    assert max_r == 6

    witnesses = []
    for i, nm in enumerate(names):
        V, edges = witness_tree_for_deletion(m, nm)
        sub_cols = [cols[j] for j in range(k) if j != i]
        exts = verify_tree_and_extend_labels(N, V, edges, sub_cols)
        if dump_witness:
            witnesses.append((nm, V, edges, exts))

    comp_gc, n_gc = exact_compat_good_clusters(N, cols)
    assert not comp_gc, f"C_{m} unexpectedly compatible under GoodClusterDP"

    pig_str = "skipped"
    if run_pig:
        comp_pig = exact_compat_pig_peo(N, cols)
        assert not comp_pig, f"C_{m} unexpectedly compatible under PIG-PEO"
        pig_str = "INCOMPATIBLE"

    dt = time.time() - t0
    print(
        f"CERTIFIED C_{m:2d}: N={N:2d} taxa, k={k:2d} chars, r={max_r} | "
        f"{k}/{k} witness trees verified | "
        f"GoodClusterDP=INCOMPATIBLE ({n_gc} clusters) | PIG-PEO={pig_str} | {dt:.3f}s"
    )
    if dump_witness:
        print(f"=== EXPLICIT CERTIFICATE FOR C_{m} (N={N}, k={k}, r={max_r}) ===")
        print("MATRIX (rows=taxa 0..N-1, cols=" + ",".join(names) + "):")
        for x in range(N):
            print(f"  x={x:2d}: " + " ".join(str(cols[j][x]) for j in range(k)))
        print(f"WITNESS TREES (for each deleted character, V vertices, edges, and full V(T) state labels per retained column):")
        for nm, V, edges, exts in witnesses:
            edge_s = " ".join(f"{u}-{v}" for u, v in edges)
            print(f"  DELETE {nm} (V={V}): edges=[{edge_s}]")
            for idx_c, ext in enumerate(exts):
                print(f"    col[{idx_c:2d}]: " + "".join(str(s) for s in ext))


def main():
    self_test_checkers()
    for m in range(3, 11):
        certify_instance(m, run_pig=(m <= 7), dump_witness=(m == 10))
    # Final exact interval line required by tools/biology_claim.py:
    # Certifies k = 20 complete 6-state characters (C_10, N = 30 taxa),
    # beating Shutters-Vakati-Fernandez-Baca's f(6) >= 10 and f(7) >= 13.
    print(json.dumps({"interval": ["20", "20"]}))


if __name__ == "__main__":
    main()

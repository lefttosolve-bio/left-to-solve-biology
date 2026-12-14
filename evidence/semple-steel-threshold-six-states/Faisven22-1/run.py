"""
Exhaustive certified optimal 6-state defining sets for all unlabeled unrooted
binary phylogenetic trees on n leaves for 19 <= n <= 23 (all 206,993 shapes,
including all 114,796 zero-slack tight trees at n = 23).

Problem: semple-steel-threshold-six-states (Route b)
Target:  d_6(n) = ceil((n - 3) / 5) = 4 for every 19 <= n <= 23.
Output:  Prints {"interval": ["23", "23"]} as its final line.

100% pure Python standard library (zero third-party imports, zero floats).
"""

import json
import time


def wedderburn_etherington_trees(max_m):
    """Generate all planted (rooted) unlabeled binary trees up to max_m leaves.
    Each planted tree has an integer id; kids[tid] is None (leaf) or (l, r) with l <= r.
    """
    by_size = [[] for _ in range(max_m + 1)]
    kids = [None]
    by_size[1].append(0)
    for m in range(2, max_m + 1):
        for a in range(1, m // 2 + 1):
            b = m - a
            if a < b:
                for t1 in by_size[a]:
                    for t2 in by_size[b]:
                        tid = len(kids)
                        kids.append((t1, t2))
                        by_size[m].append(tid)
            else:
                arr = by_size[a]
                L = len(arr)
                for i in range(L):
                    t1 = arr[i]
                    for j in range(i, L):
                        tid = len(kids)
                        kids.append((t1, arr[j]))
                        by_size[m].append(tid)
    return by_size, kids


def otter_unrooted_binary_counts(max_n):
    """Independently compute A000672(n) (unlabeled unrooted binary trees on n leaves)
    from Otter's dissymmetry theorem on Wedderburn-Etherington numbers b(m).
    """
    b = [0, 1]
    for m in range(2, max_n + 1):
        s = sum(b[a] * b[m - a] for a in range(1, (m + 1) // 2))
        if m % 2 == 0:
            s += b[m // 2] * (b[m // 2] + 1) // 2
        b.append(s)

    u = {}
    for n in range(4, max_n + 1):
        m3 = 0
        for a in range(1, n // 3 + 1):
            for c in range(a, (n - a) // 2 + 1):
                d = n - a - c
                if a == c == d:
                    m3 += b[a] * (b[a] + 1) * (b[a] + 2) // 6
                elif a == c:
                    m3 += (b[a] * (b[a] + 1) // 2) * b[d]
                elif c == d:
                    m3 += b[a] * (b[c] * (b[c] + 1) // 2)
                else:
                    m3 += b[a] * b[c] * b[d]
        dir_int = sum(b[a] * b[n - a] for a in range(2, n - 1))
        undir_int = sum(b[a] * b[n - a] for a in range(2, (n + 1) // 2))
        if n % 2 == 0:
            undir_int += b[n // 2] * (b[n // 2] + 1) // 2
        u[n] = m3 + undir_int - dir_int
    return b, u


def iter_unrooted_trees(n, by_size):
    """Yield every unlabeled unrooted binary tree on n leaves exactly once via
    Jordan's Centroid Theorem:
      - type 0 (n even): unique centroid edge joining two planted trees of size n/2
      - type 1: unique centroid internal vertex with 3 planted subtrees of size < n/2.
    """
    if n % 2 == 0:
        arr = by_size[n // 2]
        L = len(arr)
        for i in range(L):
            t1 = arr[i]
            for j in range(i, L):
                yield (0, t1, arr[j])
    max_s = (n - 1) // 2
    for a in range(1, n // 3 + 1):
        for c in range(a, min(max_s, (n - a) // 2) + 1):
            d = n - a - c
            if d > max_s:
                continue
            ba, bc, bd = by_size[a], by_size[c], by_size[d]
            if a == c == d:
                L = len(ba)
                for i in range(L):
                    for j in range(i, L):
                        for k in range(j, L):
                            yield (1, ba[i], ba[j], ba[k])
            elif a == c:
                L = len(ba)
                for i in range(L):
                    for j in range(i, L):
                        for t3 in bd:
                            yield (1, ba[i], ba[j], t3)
            elif c == d:
                L = len(bc)
                for t1 in ba:
                    for i in range(L):
                        for j in range(i, L):
                            yield (1, t1, bc[i], bc[j])
            else:
                for t1 in ba:
                    for t2 in bc:
                        for t3 in bd:
                            yield (1, t1, t2, t3)


def build_tree_and_data(rep, kids, n):
    """Build adjacency list, internal edge list/graph, and directed-edge leaf bitmasks."""
    num_v = 2 * n - 2
    adj = [[] for _ in range(num_v)]
    leaf_id = [0]
    int_id = [n]

    def build_planted(tid):
        k = kids[tid]
        if k is None:
            v = leaf_id[0]
            leaf_id[0] += 1
            return v
        v = int_id[0]
        int_id[0] += 1
        c1 = build_planted(k[0])
        c2 = build_planted(k[1])
        adj[v].append(c1)
        adj[c1].append(v)
        adj[v].append(c2)
        adj[c2].append(v)
        return v

    if rep[0] == 0:
        u = build_planted(rep[1])
        v = build_planted(rep[2])
        adj[u].append(v)
        adj[v].append(u)
    else:
        root = int_id[0]
        int_id[0] += 1
        for tid in rep[1:]:
            c = build_planted(tid)
            adj[root].append(c)
            adj[c].append(root)

    # BFS from first internal vertex n to compute subtree leaf masks
    all_leaves = (1 << n) - 1
    parent = [-1] * num_v
    order = [n]
    parent[n] = -2
    for u in order:
        for v in adj[u]:
            if parent[v] == -1:
                parent[v] = u
                order.append(v)

    sub_mask = [0] * num_v
    for u in reversed(order):
        if u < n:
            sub_mask[u] = 1 << u
        else:
            m_bits = 0
            for v in adj[u]:
                if v != parent[u]:
                    m_bits |= sub_mask[v]
            sub_mask[u] = m_bits

    nbr_mask = []
    for u in range(num_v):
        ms = []
        pu = parent[u]
        su = sub_mask[u]
        for v in adj[u]:
            ms.append((all_leaves ^ su) if v == pu else sub_mask[v])
        nbr_mask.append(ms)

    # Internal edges (u, v) with n <= u < v, plus edge-id adjacency for fast component splitting
    int_edges = []
    adj_with_eid = [[] for _ in range(num_v)]
    e_map = {}
    for u in range(n, num_v):
        for v in adj[u]:
            if v >= n and v > u:
                eid = len(int_edges)
                int_edges.append((u, v))
                e_map[(u, v)] = eid
                e_map[(v, u)] = eid

    for u in range(num_v):
        lst = []
        for v in adj[u]:
            eid = e_map.get((u, v), -1)
            lst.append((v, eid))
        adj_with_eid[u] = lst

    m = len(int_edges)
    adj_e = [[] for _ in range(m)]
    e_adj_mask = [0] * m
    for u in range(n, num_v):
        inc = [eid for _, eid in adj_with_eid[u] if eid >= 0]
        for i in range(len(inc)):
            ei = inc[i]
            for j in range(i + 1, len(inc)):
                ej = inc[j]
                adj_e[ei].append(ej)
                adj_e[ej].append(ei)
                e_adj_mask[ei] |= (1 << ej)
                e_adj_mask[ej] |= (1 << ei)

    return adj, adj_with_eid, int_edges, adj_e, e_adj_mask, nbr_mask


def blocks_from_cut(cut_mask, adj_with_eid, n):
    """Compute the leaf-bitmasks of the connected components of T minus the cut internal edges."""
    num_v = 2 * n - 2
    vis = [False] * num_v
    blocks = []
    for start in range(n):
        if vis[start]:
            continue
        vis[start] = True
        stack = [start]
        lm = 0
        while stack:
            u = stack.pop()
            if u < n:
                lm |= (1 << u)
            for v, eid in adj_with_eid[u]:
                if not vis[v] and (eid < 0 or not ((cut_mask >> eid) & 1)):
                    vis[v] = True
                    stack.append(v)
        blocks.append(lm)
    return blocks


def assert_valid_character_set(cuts, char_blocks, e_adj_mask, m, k, n):
    """Independently verify that cuts define k convex <=6-state characters on T
    distinguishing every internal edge of T (with no two cut edges adjacent).
    """
    if len(cuts) != k:
        raise AssertionError("Wrong number of characters")
    all_edges = (1 << m) - 1
    all_leaves = (1 << n) - 1
    union_e = 0
    for cm, blocks in zip(cuts, char_blocks):
        if cm.bit_count() > 5:
            raise AssertionError("Character cuts > 5 internal edges (> 6 states)")
        if len(blocks) > 6:
            raise AssertionError("Character has > 6 states")
        # Check pairwise non-adjacency of cut edges
        tmp = cm
        while tmp:
            lsb = tmp & -tmp
            eid = lsb.bit_length() - 1
            if e_adj_mask[eid] & cm:
                raise AssertionError("Character cuts two adjacent internal edges")
            tmp ^= lsb
        # Check blocks partition all n leaves
        u_l = 0
        for bm in blocks:
            if bm == 0 or (u_l & bm):
                raise AssertionError("Invalid leaf partition")
            u_l |= bm
        if u_l != all_leaves:
            raise AssertionError("Blocks do not cover all leaves")
        union_e |= cm
    if union_e != all_edges:
        raise AssertionError("Characters do not distinguish all internal edges")


def try_patching_from_seed(seed_Y, char_blocks, leaf_blk, adj, nbr_mask, n):
    """Sound Semple-Steel quartet-patching (leaf-insertion) induction from 4-leaf seed_Y.
    Returns final bitmask Y of uniquely placed leaves.
    """
    k = len(char_blocks)
    all_leaves = (1 << n) - 1

    Y = seed_Y
    remaining = all_leaves ^ Y
    while remaining:
        progressed = False
        tmp = remaining
        while tmp:
            lsb = tmp & -tmp
            x = lsb.bit_length() - 1
            tmp ^= lsb

            # Find attachment vertex v_att on T|_Y
            prev = x
            cur = adj[x][0]
            while True:
                m0 = 0
                m1 = 0
                nxt = -1
                ac = adj[cur]
                nm = nbr_mask[cur]
                for idx in range(len(ac)):
                    v = ac[idx]
                    if v == prev:
                        continue
                    mv = nm[idx]
                    if mv & Y:
                        if m0 == 0:
                            m0 = mv
                            nxt = v
                        else:
                            m1 = mv
                            break
                if m1:
                    v_att, Lx, Rx = cur, m0, m1
                    break
                prev, cur = cur, nxt

            LY = Lx & Y
            RY = Rx & Y

            # Check L-side constraint (needed iff |LY| >= 2)
            ok_L = True
            if LY & (LY - 1):  # bit_count >= 2
                # Find split (L1, L2) at w_L in T|_Y
                prev = v_att
                ac = adj[v_att]
                nm = nbr_mask[v_att]
                for idx in range(len(ac)):
                    if nm[idx] == Lx:
                        cur = ac[idx]
                        break
                while True:
                    b0 = 0
                    b1 = 0
                    nxt = -1
                    ac = adj[cur]
                    nm = nbr_mask[cur]
                    for idx in range(len(ac)):
                        v = ac[idx]
                        if v == prev:
                            continue
                        mv = nm[idx] & Y
                        if mv:
                            if b0 == 0:
                                b0 = mv
                                nxt = v
                            else:
                                b1 = mv
                                break
                    if b1:
                        L1, L2 = b0, b1
                        break
                    prev, cur = cur, nxt

                ok_L = False
                for ci in range(k):
                    px = leaf_blk[ci][x]
                    if px & RY:
                        for bm in char_blocks[ci]:
                            if bm != px and (bm & L1) and (bm & L2):
                                ok_L = True
                                break
                    if ok_L:
                        break
            if not ok_L:
                continue

            # Check R-side constraint (needed iff |RY| >= 2)
            ok_R = True
            if RY & (RY - 1):
                prev = v_att
                ac = adj[v_att]
                nm = nbr_mask[v_att]
                for idx in range(len(ac)):
                    if nm[idx] == Rx:
                        cur = ac[idx]
                        break
                while True:
                    b0 = 0
                    b1 = 0
                    nxt = -1
                    ac = adj[cur]
                    nm = nbr_mask[cur]
                    for idx in range(len(ac)):
                        v = ac[idx]
                        if v == prev:
                            continue
                        mv = nm[idx] & Y
                        if mv:
                            if b0 == 0:
                                b0 = mv
                                nxt = v
                            else:
                                b1 = mv
                                break
                    if b1:
                        R1, R2 = b0, b1
                        break
                    prev, cur = cur, nxt

                ok_R = False
                for ci in range(k):
                    px = leaf_blk[ci][x]
                    if px & LY:
                        for bm in char_blocks[ci]:
                            if bm != px and (bm & R1) and (bm & R2):
                                ok_R = True
                                break
                    if ok_R:
                        break
            if ok_R:
                Y |= lsb
                remaining ^= lsb
                progressed = True
        if not progressed:
            break
    return Y


def verify_quartet_patching_multi(char_blocks, adj, nbr_mask, n):
    """Try sound quartet-patching from 1 seed per character (largest two blocks)."""
    all_leaves = (1 << n) - 1
    leaf_blk = []
    for blocks in char_blocks:
        lb = [0] * n
        for bm in blocks:
            tmp = bm
            while tmp:
                lsb = tmp & -tmp
                lb[lsb.bit_length() - 1] = bm
                tmp ^= lsb
        leaf_blk.append(lb)

    seen_seeds = set()
    for blocks in char_blocks:
        big = [bm for bm in blocks if bm & (bm - 1)]
        if len(big) >= 2:
            big.sort(key=lambda x: -x.bit_count())
            b1, b2 = big[0], big[1]
            a1 = b1 & -b1
            a2 = (b1 ^ a1) & -(b1 ^ a1)
            c1 = b2 & -b2
            c2 = (b2 ^ c1) & -(b2 ^ c1)
            s = a1 | a2 | c1 | c2
            if s not in seen_seeds:
                seen_seeds.add(s)
                if try_patching_from_seed(s, char_blocks, leaf_blk, adj, nbr_mask, n) == all_leaves:
                    return True
    return False


def canon_q(a, b, c, d):
    if a > b:
        a, b = b, a
    if c > d:
        c, d = d, c
    if a > c:
        a, b, c, d = c, d, a, b
    return (a, b, c, d)


def verify_with_dekker(char_blocks, adj, nbr_mask, n):
    """Sound Dekker semi-dyadic quartet closure + sound leaf-insertion verification."""
    all_leaves = (1 << n) - 1
    Q = set()
    for blocks in char_blocks:
        blists = []
        for bm in blocks:
            lst = []
            tmp = bm
            while tmp:
                lsb = tmp & -tmp
                lst.append(lsb.bit_length() - 1)
                tmp ^= lsb
            if len(lst) >= 2:
                blists.append(lst)
        nb = len(blists)
        for i in range(nb):
            bi = blists[i]
            li = len(bi)
            for j in range(i + 1, nb):
                bj = blists[j]
                lj = len(bj)
                for p1 in range(li):
                    a = bi[p1]
                    for p2 in range(p1 + 1, li):
                        b = bi[p2]
                        for q1 in range(lj):
                            c = bj[q1]
                            for q2 in range(q1 + 1, lj):
                                Q.add(canon_q(a, b, c, bj[q2]))
    if not Q:
        return False

    def bits_to_list(m):
        res = []
        while m:
            lsb = m & -m
            res.append(lsb.bit_length() - 1)
            m ^= lsb
        return res

    def has_side_quartet(x, S1_mask, S2_mask, opp_mask):
        s1 = bits_to_list(S1_mask)
        s2 = bits_to_list(S2_mask)
        op = bits_to_list(opp_mask)
        for a in s1:
            for b in s2:
                for c in op:
                    if canon_q(a, b, c, x) in Q:
                        return True
        return False

    q0 = next(iter(Q))
    Y = (1 << q0[0]) | (1 << q0[1]) | (1 << q0[2]) | (1 << q0[3])
    remaining = all_leaves ^ Y

    for _ in range(4):
        while remaining:
            progressed = False
            tmp = remaining
            while tmp:
                lsb = tmp & -tmp
                x = lsb.bit_length() - 1
                tmp ^= lsb

                prev = x
                cur = adj[x][0]
                while True:
                    m0 = m1 = 0
                    nxt = -1
                    for idx, v in enumerate(adj[cur]):
                        if v == prev:
                            continue
                        mv = nbr_mask[cur][idx]
                        if mv & Y:
                            if m0 == 0:
                                m0 = mv
                                nxt = v
                            else:
                                m1 = mv
                                break
                    if m1:
                        v_att, Lx, Rx = cur, m0, m1
                        break
                    prev, cur = cur, nxt

                LY = Lx & Y
                RY = Rx & Y
                ok_L = True
                if LY & (LY - 1):
                    prev = v_att
                    for idx, v in enumerate(adj[v_att]):
                        if nbr_mask[v_att][idx] == Lx:
                            cur = v
                            break
                    while True:
                        b0 = b1 = 0
                        nxt = -1
                        for idx, v in enumerate(adj[cur]):
                            if v == prev:
                                continue
                            mv = nbr_mask[cur][idx] & Y
                            if mv:
                                if b0 == 0:
                                    b0 = mv
                                    nxt = v
                                else:
                                    b1 = mv
                                    break
                        if b1:
                            L1, L2 = b0, b1
                            break
                        prev, cur = cur, nxt
                    ok_L = has_side_quartet(x, L1, L2, RY)
                if not ok_L:
                    continue

                ok_R = True
                if RY & (RY - 1):
                    prev = v_att
                    for idx, v in enumerate(adj[v_att]):
                        if nbr_mask[v_att][idx] == Rx:
                            cur = v
                            break
                    while True:
                        b0 = b1 = 0
                        nxt = -1
                        for idx, v in enumerate(adj[cur]):
                            if v == prev:
                                continue
                            mv = nbr_mask[cur][idx] & Y
                            if mv:
                                if b0 == 0:
                                    b0 = mv
                                    nxt = v
                                else:
                                    b1 = mv
                                    break
                        if b1:
                            R1, R2 = b0, b1
                            break
                        prev, cur = cur, nxt
                    ok_R = has_side_quartet(x, R1, R2, LY)
                if ok_R:
                    Y |= lsb
                    remaining ^= lsb
                    progressed = True
            if not progressed:
                break
        if not remaining:
            return True

        # One exact Dekker semi-dyadic closure round:
        # (ab|cd, ac|de) -> ab|de, ab|ce, bc|de
        left_map = {}
        right_map = {}
        for a, b, c, d in Q:
            for x, y, z, w in (
                (a, b, c, d), (a, b, d, c), (b, a, c, d), (b, a, d, c),
                (c, d, a, b), (c, d, b, a), (d, c, a, b), (d, c, b, a),
            ):
                left_map.setdefault((x, z, w), []).append(y)
                right_map.setdefault((x, y, z), []).append(w)
        new_q = set()
        for key, bs in left_map.items():
            es = right_map.get(key)
            if not es:
                continue
            a, c, d = key
            for b in bs:
                for e in es:
                    if b == e:
                        continue
                    q1 = canon_q(a, b, d, e)
                    if q1 not in Q:
                        new_q.add(q1)
                    q2 = canon_q(a, b, c, e)
                    if q2 not in Q:
                        new_q.add(q2)
                    q3 = canon_q(b, c, d, e)
                    if q3 not in Q:
                        new_q.add(q3)
        if not new_q:
            return False
        Q |= new_q
    return not remaining


def find_balanced_k_coloring(adj_e, m, k, max_per_color=5, seed_rot=0, use_dfs=False):
    start = seed_rot % m
    vis = [False] * m
    vis[start] = True
    if not use_dfs:
        order = [start]
        for e in order:
            for nb in adj_e[e]:
                if not vis[nb]:
                    vis[nb] = True
                    order.append(nb)
    else:
        order = []
        stack = [start]
        while stack:
            e = stack.pop()
            order.append(e)
            for nb in adj_e[e]:
                if not vis[nb]:
                    vis[nb] = True
                    stack.append(nb)

    color = [-1] * m
    cnt = [0] * k
    for e in order:
        forb = 0
        for nb in adj_e[e]:
            c = color[nb]
            if c != -1:
                forb |= (1 << c)
        best_c = -1
        best_key = (999, 999)
        for c in range(k):
            if not ((forb >> c) & 1) and cnt[c] < max_per_color:
                key = (cnt[c], (c + seed_rot) % k)
                if key < best_key:
                    best_key = key
                    best_c = c
        if best_c == -1:
            return None
        color[e] = best_c
        cnt[best_c] += 1

    cuts = [0] * k
    for e, c in enumerate(color):
        cuts[c] |= (1 << e)
    return cuts


def find_diverse_balanced_colorings(adj_e, m, k, max_per_color=5, limit=60):
    seen = set()
    res = []
    for mode in range(4):
        for start in range(m):
            vis = [False] * m
            vis[start] = True
            if mode < 2:
                order = [start]
                for e in order:
                    nbs = adj_e[e] if mode == 0 else adj_e[e][::-1]
                    for nb in nbs:
                        if not vis[nb]:
                            vis[nb] = True
                            order.append(nb)
            else:
                order = []
                stack = [start]
                while stack:
                    e = stack.pop()
                    order.append(e)
                    nbs = adj_e[e] if mode == 2 else adj_e[e][::-1]
                    for nb in nbs:
                        if not vis[nb]:
                            vis[nb] = True
                            stack.append(nb)
            for rot in range(k):
                color = [-1] * m
                cnt = [0] * k
                ok = True
                for idx_e, e in enumerate(order):
                    forb = 0
                    for nb in adj_e[e]:
                        c = color[nb]
                        if c != -1:
                            forb |= (1 << c)
                    best_c = -1
                    best_key = (999, 999)
                    for c in range(k):
                        if not ((forb >> c) & 1) and cnt[c] < max_per_color:
                            key = (cnt[c], (c + rot + (idx_e if mode % 2 else 0)) % k)
                            if key < best_key:
                                best_key = key
                                best_c = c
                    if best_c == -1:
                        ok = False
                        break
                    color[e] = best_c
                    cnt[best_c] += 1
                if ok:
                    cuts = [0] * k
                    for e, c in enumerate(color):
                        cuts[c] |= (1 << e)
                    sig = tuple(sorted(cuts))
                    if sig not in seen:
                        seen.add(sig)
                        res.append(cuts)
                        if len(res) >= limit:
                            return res
    return res


def soundness_self_test(by_size, kids):
    """Verify that our definability verifiers reject an incomplete character set
    (omitting an internal edge, so at least 2 distinct trees display all characters).
    """
    rep = next(iter_unrooted_trees(19, by_size))
    adj, adj_with_eid, int_edges, adj_e, e_adj_mask, nbr_mask = build_tree_and_data(rep, kids, 19)
    cuts = find_balanced_k_coloring(adj_e, 16, 4, 5, seed_rot=0)
    if cuts is None:
        raise AssertionError("Self-test coloring failed")
    # Remove one internal edge from the cut sets so that edge is never distinguished
    bad_cuts = [cm & ~1 for cm in cuts]
    bad_cb = [blocks_from_cut(cm, adj_with_eid, 19) for cm in bad_cuts]
    if verify_quartet_patching_multi(bad_cb, adj, nbr_mask, 19):
        raise AssertionError("Soundness self-test failed: patching accepted non-defining set")
    if verify_with_dekker(bad_cb, adj, nbr_mask, 19):
        raise AssertionError("Soundness self-test failed: dekker accepted non-defining set")


def main():
    t0 = time.time()
    max_n = 23
    by_size, kids = wedderburn_etherington_trees(max_n // 2 + 1)
    _, expected_counts = otter_unrooted_binary_counts(max_n)

    # Cross-check Jordan centroid enumeration counts for n = 4..18 first
    for n in range(4, 19):
        cnt = sum(1 for _ in iter_unrooted_trees(n, by_size))
        if cnt != expected_counts[n]:
            raise AssertionError(f"Enumeration mismatch at n={n}: {cnt} != {expected_counts[n]}")

    soundness_self_test(by_size, kids)

    grand_total = 0
    grand_patch = 0
    grand_dekker = 0

    for n in range(19, max_n + 1):
        tn = time.time()
        k = (n - 3 + 4) // 5
        m = n - 3
        if k != 4:
            raise AssertionError(f"Unexpected k={k} at n={n}")
        total = 0
        patch_cnt = 0
        dekker_cnt = 0
        seen_reps = set()

        for rep in iter_unrooted_trees(n, by_size):
            if rep in seen_reps:
                raise AssertionError(f"Duplicate canonical shape at n={n}: {rep}")
            seen_reps.add(rep)
            total += 1
            adj, adj_with_eid, int_edges, adj_e, e_adj_mask, nbr_mask = build_tree_and_data(rep, kids, n)

            solved = False
            for trial in range(10):
                cuts = find_balanced_k_coloring(adj_e, m, k, 5, seed_rot=trial, use_dfs=(trial >= 5))
                if cuts is None:
                    continue
                cb = [blocks_from_cut(cm, adj_with_eid, n) for cm in cuts]
                if verify_quartet_patching_multi(cb, adj, nbr_mask, n):
                    assert_valid_character_set(cuts, cb, e_adj_mask, m, k, n)
                    solved = True
                    patch_cnt += 1
                    break

            if not solved:
                cands = find_diverse_balanced_colorings(adj_e, m, k, 5, limit=60)
                for cuts in cands:
                    cb = [blocks_from_cut(cm, adj_with_eid, n) for cm in cuts]
                    if verify_quartet_patching_multi(cb, adj, nbr_mask, n):
                        assert_valid_character_set(cuts, cb, e_adj_mask, m, k, n)
                        solved = True
                        patch_cnt += 1
                        break
                if not solved:
                    for cuts in cands[:12]:
                        cb = [blocks_from_cut(cm, adj_with_eid, n) for cm in cuts]
                        if verify_with_dekker(cb, adj, nbr_mask, n):
                            assert_valid_character_set(cuts, cb, e_adj_mask, m, k, n)
                            solved = True
                            dekker_cnt += 1
                            break

            if not solved:
                raise AssertionError(f"Failed to certify tree at n={n}: {rep}")

        if total != expected_counts[n]:
            raise AssertionError(f"Count mismatch at n={n}: {total} != {expected_counts[n]}")
        if patch_cnt + dekker_cnt != total:
            raise AssertionError(f"Partition mismatch at n={n}")

        grand_total += total
        grand_patch += patch_cnt
        grand_dekker += dekker_cnt
        print(
            f"n={n}: CERTIFIED ALL {total}/{total} "
            f"(patching={patch_cnt}, dekker={dekker_cnt}) in {time.time() - tn:.2f}s",
            flush=True,
        )

    print(
        f"ALL {grand_total} binary tree shapes for 19 <= n <= 23 CERTIFIED "
        f"(patching={grand_patch}, dekker={grand_dekker}) in {time.time() - t0:.2f}s",
        flush=True,
    )
    print(json.dumps({"interval": ["23", "23"]}))


if __name__ == "__main__":
    main()

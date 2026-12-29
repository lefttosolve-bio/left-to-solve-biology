import json
import random

# Witness for n = 22:
# L has 11 cherries (2k, 2k+1) for k=0..10 under a 7+4 top tree.
# R is the balanced 22-leaf binary tree (11+11 split).
# pi[r] = leaf of L matched to leaf r of R.
N = 22
PI = [14, 11, 7, 20, 12, 1, 8, 17, 3, 19, 4, 13, 6, 15, 9, 18, 2, 21, 10, 5, 16, 0]


def make_split(n: int, left_sz: int):
    """Build rooted binary tree on leaves 0..n-1 with root split (left_sz, n - left_sz)."""
    lc = {}
    rc = {}
    nxt = [n]

    def build(l: int, r: int, forced_mid: int = 0) -> int:
        if r - l == 1:
            return l
        mid = l + forced_mid if forced_mid > 0 else l + (r - l + 1) // 2
        a = build(l, mid, 0)
        b = build(mid, r, 0)
        u = nxt[0]
        nxt[0] += 1
        lc[u] = a
        rc[u] = b
        return u

    root = build(0, n, left_sz)
    assert nxt[0] == 2 * n - 1
    leaves_in = {i: [i] for i in range(n)}
    for u in range(n, 2 * n - 1):
        leaves_in[u] = leaves_in[lc[u]] + leaves_in[rc[u]]
    return root, lc, rc, leaves_in


def make_cherry_L(n: int, left_cherries: int):
    """Build L with K = n // 2 cherries (2k, 2k+1) under a K-leaf top tree."""
    assert n % 2 == 0
    k_cnt = n // 2
    top_root, top_lc, top_rc, _ = make_split(k_cnt, left_cherries)
    lc = {}
    rc = {}
    for k in range(k_cnt):
        lc[n + k] = 2 * k
        rc[n + k] = 2 * k + 1

    def map_node(u: int) -> int:
        return (n + u) if u < k_cnt else (n + k_cnt + (u - k_cnt))

    for u in range(k_cnt, 2 * k_cnt - 1):
        v = n + k_cnt + (u - k_cnt)
        lc[v] = map_node(top_lc[u])
        rc[v] = map_node(top_rc[u])

    root = map_node(top_root)
    leaves_in = {i: [i] for i in range(n)}
    for u in range(n, 2 * n - 1):
        leaves_in[u] = leaves_in[lc[u]] + leaves_in[rc[u]]
    return root, lc, rc, leaves_in


def build_outer_orders(n: int, L_root: int, L_lc: dict, L_rc: dict):
    """Enumerate all 2^(K-2) outer cherry orderings of L (root flip fixed to 0)."""
    k_cnt = n // 2
    start_int = n + k_cnt
    num_outer = 1 << (k_cnt - 2)
    orders = []
    for mask in range(num_outer):
        cp = [0] * k_cnt
        idx = [0]

        def dfs(u: int):
            if u < start_int:
                cp[u - n] = idx[0]
                idx[0] += 1
                return
            bit = 0 if u == L_root else ((mask >> (u - start_int)) & 1)
            if bit == 0:
                dfs(L_lc[u])
                dfs(L_rc[u])
            else:
                dfs(L_rc[u])
                dfs(L_lc[u])

        dfs(L_root)
        orders.append((mask, cp))
    return orders


def exact_crt_cherry(n: int, R_lc: dict, R_rc: dict, R_leaves: dict, pi: list, orders: list):
    """Exact crt(T) via cherry-LCA decoupling and concavity of min(x, tot - x)."""
    k_cnt = n // 2
    nv = n - 1
    inv_pi = [0] * n
    for r, l in enumerate(pi):
        inv_pi[l] = r

    tot = [0] * nv
    m_cnt = [0] * nv
    cdir = [[0] * k_cnt for _ in range(nv)]
    lca_count_per_cherry = [0] * k_cnt

    for vi in range(nv):
        v = n + vi
        a, b = R_lc[v], R_rc[v]
        set_a = set(R_leaves[a])
        set_b = set(R_leaves[b])
        tot[vi] = len(set_a) * len(set_b)
        mc = 0
        for k in range(k_cnt):
            r0, r1 = inv_pi[2 * k], inv_pi[2 * k + 1]
            if r0 in set_a and r1 in set_b:
                cdir[vi][k] = 1
                mc += 1
                lca_count_per_cherry[k] += 1
            elif r1 in set_a and r0 in set_b:
                cdir[vi][k] = -1
                mc += 1
                lca_count_per_cherry[k] += 1
        m_cnt[vi] = mc

    # Fundamental invariant: each cherry has a unique LCA in R
    assert all(c == 1 for c in lca_count_per_cherry), f"Expected unique LCA per cherry: {lca_count_per_cherry}"

    best_min = None
    best_om = None
    for mask, cp in orders:
        s = 0
        for vi in range(nv):
            v = n + vi
            bx = 0
            for la in R_leaves[R_lc[v]]:
                ca = cp[pi[la] >> 1]
                for lb in R_leaves[R_rc[v]]:
                    if ca > cp[pi[lb] >> 1]:
                        bx += 1
            m = m_cnt[vi]
            t = tot[vi]
            v0 = min(bx, t - bx)
            v1 = min(bx + m, t - (bx + m))
            s += min(v0, v1)
        if best_min is None or s < best_min:
            best_min = s
            best_om = (mask, cp)
    return best_min, best_om, cdir, tot


def exact_crt_brute(n: int, R_lc: dict, R_rc: dict, R_leaves: dict, pi: list, orders: list):
    """Full 2^(n-2) enumeration over all outer orders and all 2^(n/2) cherry flips."""
    k_cnt = n // 2
    nv = n - 1
    best_min = None
    for _, cp in orders:
        for fm in range(1 << k_cnt):
            pL = [0] * n
            for k in range(k_cnt):
                base = 2 * cp[k]
                f = (fm >> k) & 1
                pL[2 * k] = base + f
                pL[2 * k + 1] = base + (1 - f)
            s = 0
            for vi in range(nv):
                v = n + vi
                la_list = R_leaves[R_lc[v]]
                lb_list = R_leaves[R_rc[v]]
                x = sum(1 for la in la_list for lb in lb_list if pL[pi[la]] > pL[pi[lb]])
                t = len(la_list) * len(lb_list)
                s += min(x, t - x)
            if best_min is None or s < best_min:
                best_min = s
    return best_min


def verify_attaining_layout(n: int, R_root: int, R_lc: dict, R_rc: dict, R_leaves: dict, pi: list, best_om, cdir, tot):
    """Reconstruct an explicit layout (order_L, order_R) attaining best_min and count crossings directly."""
    k_cnt = n // 2
    nv = n - 1
    _, cp = best_om

    # Compute base_x for each vi
    base_x = [0] * nv
    for vi in range(nv):
        v = n + vi
        bx = 0
        for la in R_leaves[R_lc[v]]:
            ca = cp[pi[la] >> 1]
            for lb in R_leaves[R_rc[v]]:
                if ca > cp[pi[lb] >> 1]:
                    bx += 1
        base_x[vi] = bx

    # Choose each cherry flip f_k in {0, 1} to push its unique LCA vi toward the better endpoint
    flips = [0] * k_cnt
    for vi in range(nv):
        m = sum(1 for k in range(k_cnt) if cdir[vi][k] != 0)
        if m == 0:
            continue
        bx = base_x[vi]
        t = tot[vi]
        # Push to bx (d=0) or bx+m (d=m)
        want_m = min(bx + m, t - (bx + m)) < min(bx, t - bx)
        for k in range(k_cnt):
            if cdir[vi][k] != 0:
                if want_m:
                    flips[k] = 1 if cdir[vi][k] == 1 else 0
                else:
                    flips[k] = 0 if cdir[vi][k] == 1 else 1

    pL = [0] * n
    for k in range(k_cnt):
        base = 2 * cp[k]
        pL[2 * k] = base + flips[k]
        pL[2 * k + 1] = base + (1 - flips[k])

    # Choose R flips greedily at each internal node v
    r_flip = {}
    for vi in range(nv):
        v = n + vi
        la_list = R_leaves[R_lc[v]]
        lb_list = R_leaves[R_rc[v]]
        x = sum(1 for la in la_list for lb in lb_list if pL[pi[la]] > pL[pi[lb]])
        t = len(la_list) * len(lb_list)
        r_flip[v] = 1 if (t - x) < x else 0

    order_R = []

    def dfs_R(u: int):
        if u < n:
            order_R.append(u)
            return
        if r_flip[u] == 0:
            dfs_R(R_lc[u])
            dfs_R(R_rc[u])
        else:
            dfs_R(R_rc[u])
            dfs_R(R_lc[u])

    dfs_R(R_root)
    assert len(order_R) == n and set(order_R) == set(range(n))

    # Direct O(n^2) inversion count on (pL, order_R)
    crossings = 0
    for i in range(n):
        for j in range(i + 1, n):
            if pL[pi[order_R[i]]] > pL[pi[order_R[j]]]:
                crossings += 1
    return crossings


def main():
    # 1. Self-test: exact_crt_cherry == exact_crt_brute on n=10 (30 random perms)
    L10_r, L10_lc, L10_rc, _ = make_cherry_L(10, 3)
    _, R10_lc, R10_rc, R10_leaves = make_split(10, 5)
    ord10 = build_outer_orders(10, L10_r, L10_lc, L10_rc)
    rng = random.Random(42)
    for _ in range(30):
        p = list(range(10))
        rng.shuffle(p)
        b_exact = exact_crt_brute(10, R10_lc, R10_rc, R10_leaves, p, ord10)
        b_cherry, _, _, _ = exact_crt_cherry(10, R10_lc, R10_rc, R10_leaves, p, ord10)
        assert b_exact == b_cherry, f"Self-test mismatch: {b_exact} != {b_cherry}"

    # 2. Verify n=22 witness
    assert len(PI) == N and set(PI) == set(range(N))
    L_root, L_lc, L_rc, _ = make_cherry_L(N, 7)
    R_root, R_lc, R_rc, R_leaves = make_split(N, 11)
    orders = build_outer_orders(N, L_root, L_lc, L_rc)

    crt_val, best_om, cdir, tot = exact_crt_cherry(N, R_lc, R_rc, R_leaves, PI, orders)
    direct_crossings = verify_attaining_layout(N, R_root, R_lc, R_rc, R_leaves, PI, best_om, cdir, tot)
    assert crt_val == direct_crossings == 94, f"Expected 94, got crt={crt_val}, direct={direct_crossings}"

    print(f"Verified n={N} witness: crt(T) = {crt_val} (direct attaining layout crossings = {direct_crossings})")
    print(json.dumps({"interval": [str(crt_val), str(crt_val)]}))


if __name__ == "__main__":
    main()

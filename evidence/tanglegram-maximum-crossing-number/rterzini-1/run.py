#!/usr/bin/env python3
"""Certified exact crossing number crt(T) = 48 for a size-16 tanglegram.

Both rooted binary trees L and R are the complete binary tree on 16 leaves:
  - Internal nodes: 0..14 (root = 0), with children (2*u + 1, 2*u + 2).
  - Leaves: 15..30, indexed as leaf i = 15 + i for i in 0..15.
  - Perfect matching: leaf i of L is matched to leaf PI[i] of R.

For each of the 2^(n-2) = 2^14 = 16,384 distinct layouts of L (up to global
reversal at the root, which does not change the minimum over R-layouts), the
minimum crossing number over all layouts of R equals:
    sum_{v internal in R} min(x_v, |A_v| * |B_v| - x_v)
where A_v, B_v are the leaf sets of the two child subtrees of v in R, and x_v
counts pairs (a in A_v, b in B_v) whose matched L-leaves appear with a before b.

This script enumerates all 16,384 layouts of L in exact integer arithmetic and
prints {"interval": ["48", "48"]}, certifying gamma(16) >= 48 (improving the
published lower bound gamma(16) >= 44 by +4).
"""
import json

N = 16
# Complete binary tree parent array on 2*N - 1 = 31 nodes (root 0 has parent -1)
PARENT_L = [-1] + [(u - 1) // 2 for u in range(1, 2 * N - 1)]
PARENT_R = [-1] + [(u - 1) // 2 for u in range(1, 2 * N - 1)]
# Matching: leaf i of L (node 15+i) matched to leaf PI[i] of R (node 15+PI[i])
PI = [2, 14, 5, 9, 10, 1, 6, 13, 3, 11, 4, 12, 0, 15, 7, 8]


def children_from_parent(parent):
    ch = [[] for _ in range(len(parent))]
    for u, p in enumerate(parent):
        if p >= 0:
            ch[p].append(u)
    return ch


def subtree_leaves(node, ch, n_leaves):
    if not ch[node]:
        return [node - (n_leaves - 1)]
    return subtree_leaves(ch[node][0], ch, n_leaves) + subtree_leaves(ch[node][1], ch, n_leaves)


def leaves_order(node, flip_mask, ch, n_leaves):
    if not ch[node]:
        return [node - (n_leaves - 1)]
    l, r = ch[node][0], ch[node][1]
    if (flip_mask >> node) & 1:
        l, r = r, l
    return leaves_order(l, flip_mask, ch, n_leaves) + leaves_order(r, flip_mask, ch, n_leaves)


def main() -> None:
    assert len(PI) == N and sorted(PI) == list(range(N)), "PI must be a bijection on 0..15"
    ch_L = children_from_parent(PARENT_L)
    ch_R = children_from_parent(PARENT_R)

    # Verify both L and R are valid rooted binary trees with 16 leaves
    internal_L = [u for u in range(2 * N - 1) if ch_L[u]]
    internal_R = [u for u in range(2 * N - 1) if ch_R[u]]
    assert len(internal_L) == N - 1 and all(len(ch_L[u]) == 2 for u in internal_L)
    assert len(internal_R) == N - 1 and all(len(ch_R[u]) == 2 for u in internal_R)

    # Precompute (A_v, B_v, |A_v|*|B_v|) for every internal vertex v of R
    R_splits = []
    for v in internal_R:
        A = subtree_leaves(ch_R[v][0], ch_R, N)
        B = subtree_leaves(ch_R[v][1], ch_R, N)
        R_splits.append((A, B, len(A) * len(B)))

    # Exact minimum over all 2^(N-2) = 16,384 layouts of L (root bit 0 fixed to 0)
    min_crt = 10**9
    for mask in range(1 << (N - 2)):
        ord_L = leaves_order(0, mask << 1, ch_L, N)
        pos_R = [0] * N
        for idx, l_leaf in enumerate(ord_L):
            pos_R[PI[l_leaf]] = idx
        cr = 0
        for A, B, prod in R_splits:
            x = 0
            for a in A:
                pa = pos_R[a]
                for b in B:
                    if pa < pos_R[b]:
                        x += 1
            cr += x if x < prod - x else prod - x
        if cr < min_crt:
            min_crt = cr

    assert min_crt == 48, f"Expected crt(T) = 48, got {min_crt}"
    print(json.dumps({"interval": [str(min_crt), str(min_crt)]}))


if __name__ == "__main__":
    main()

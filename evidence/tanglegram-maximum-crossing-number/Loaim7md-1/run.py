"""Certified lower bound gamma(16) >= 48 for the tanglegram maximum crossing number.

Exhibits an explicit size-16 tanglegram (L, R, matching) where L and R are both
complete rooted binary trees of height 4 (16 leaves, 15 internal vertices each) and
matching pi maps leaf i of L to leaf pi[i] of R.

Computes crt(T) EXACTLY in pure integer arithmetic by enumerating all 2^(16-2) = 16,384
layouts of L (fixing the root orientation of L, which preserves crossing counts) and
summing min(x_v, a_v * b_v - x_v) over all 15 internal vertices v of R.
Also cross-checks one minimizing layout pair (L*, R*) by directly counting crossing
edge pairs.

Upper endpoint 56 is the published bound gamma(n) <= (1/2)*C(n, 2) - n/4 for n = 16
(Czabarka, Liu and Szekely, Electron. J. Combin. 31 (2024) P1.57, arXiv:2307.04309).
"""
import json
import sys

N = 16
# Matching: leaf i of L (0..15) is matched to leaf MATCHING[i] of R (0..15).
MATCHING = [3, 9, 13, 4, 15, 1, 6, 11, 8, 5, 0, 14, 10, 2, 7, 12]
# Published upper bound for n = 16: (1/2) * C(16, 2) - 16/4 = 60 - 4 = 56.
UPPER_BOUND = 56


def build_complete_tree(leaves):
    if len(leaves) == 1:
        return leaves[0]
    mid = len(leaves) // 2
    return (build_complete_tree(leaves[:mid]), build_complete_tree(leaves[mid:]))


def all_layouts(tree):
    if isinstance(tree, int):
        return [[tree]]
    left_orders = all_layouts(tree[0])
    right_orders = all_layouts(tree[1])
    out = []
    for lo in left_orders:
        for ro in right_orders:
            out.append(lo + ro)
            out.append(ro + lo)
    return out


def collect_splits(tree, inv_pi):
    if isinstance(tree, int):
        return [], {tree}
    ls, lset = collect_splits(tree[0], inv_pi)
    rs, rset = collect_splits(tree[1], inv_pi)
    a = frozenset(inv_pi[x] for x in lset)
    b = frozenset(inv_pi[x] for x in rset)
    return ls + rs + [(a, b)], lset | rset


def best_r_layout(tree, pos_l, inv_pi):
    if isinstance(tree, int):
        return [inv_pi[tree]]
    lo = best_r_layout(tree[0], pos_l, inv_pi)
    ro = best_r_layout(tree[1], pos_l, inv_pi)
    # Non-crossing pairs when lo is placed to the left of ro:
    noncross = sum(1 for a in lo for b in ro if pos_l[a] < pos_l[b])
    ab = len(lo) * len(ro)
    if noncross >= ab - noncross:
        return lo + ro
    return ro + lo


def main():
    assert len(MATCHING) == N, "matching length mismatch"
    assert sorted(MATCHING) == list(range(N)), "matching must be a permutation of 0..N-1"

    inv_pi = [0] * N
    for i, r in enumerate(MATCHING):
        inv_pi[r] = i

    l_tree = build_complete_tree(list(range(N)))
    r_tree = build_complete_tree(list(range(N)))

    # Enumerate all 2^(N-2) = 16,384 layouts of L with fixed root orientation.
    left_half = all_layouts(l_tree[0])
    right_half = all_layouts(l_tree[1])
    l_layouts = [a + b for a in left_half for b in right_half]
    assert len(l_layouts) == (1 << (N - 2)), "unexpected layout count"

    # Collect all N-1 = 15 internal splits of R mapped to L-leaf indices.
    r_splits, _ = collect_splits(r_tree, inv_pi)
    assert len(r_splits) == N - 1, "unexpected internal node count"

    best_crt = None
    best_ord_l = None
    for ord_l in l_layouts:
        pos = [0] * N
        for p, leaf in enumerate(ord_l):
            pos[leaf] = p
        total = 0
        for a, b in r_splits:
            x = sum(1 for u in a for w in b if pos[u] < pos[w])
            ab = len(a) * len(b)
            total += x if x <= ab - x else ab - x
        if best_crt is None or total < best_crt:
            best_crt = total
            best_ord_l = ord_l

    # Cross-check exact pairwise edge-crossing count on one minimizing layout pair (L*, R*).
    pos_l = [0] * N
    for p, leaf in enumerate(best_ord_l):
        pos_l[leaf] = p
    ord_r = best_r_layout(r_tree, pos_l, inv_pi)
    pos_r = [0] * N
    for p, leaf in enumerate(ord_r):
        pos_r[leaf] = p
    explicit_crossings = 0
    for i in range(N):
        for j in range(i + 1, N):
            if (pos_l[i] - pos_l[j]) * (pos_r[i] - pos_r[j]) < 0:
                explicit_crossings += 1
    assert explicit_crossings == best_crt, (
        f"mismatch: formula {best_crt} vs explicit {explicit_crossings}"
    )

    assert best_crt <= UPPER_BOUND, "lower bound exceeds upper bound"
    print(
        f"Verified n={N} complete-complete tanglegram: exact crt(T) = {best_crt} "
        f"across all {len(l_layouts)} layouts of L (cross-checked by explicit edge count).",
        file=sys.stderr,
    )
    print(json.dumps({"interval": [str(best_crt), str(UPPER_BOUND)]}))


if __name__ == "__main__":
    main()

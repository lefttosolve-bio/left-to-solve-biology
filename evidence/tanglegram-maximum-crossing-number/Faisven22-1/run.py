"""Certified lower bound for tanglegram-maximum-crossing-number (n = 16).

Exhibits an explicit size-16 tanglegram T = (L, R, pi) whose exact tangle
crossing number is crt(T) = 48, proving

    48 <= gamma(16) <= 56,

improving on the published lower bound gamma(16) >= 44 (Czabarka, Liu and
Szekely, Electron. J. Combin. 31 (2024) P1.57) by +4.

Method:
1. Both L and R are complete rooted binary trees on 16 leaves {0, ..., 15}
   (internal nodes at depths 0, 1, 2, 3; root splits {0..7} | {8..15}, etc.).
   Leaf r of R is matched to leaf PERM[r] of L, where
       PERM = [1, 10, 14, 6, 3, 13, 8, 5, 15, 4, 2, 11, 12, 0, 9, 7].
2. For any fixed layout of L, the crossing status of a pair of matching edges
   depends only on the flip at their lowest common ancestor v in R. Hence
       crt(T) = min_{layout of L} sum_{internal v of R} min(x_v, a_v * b_v - x_v),
   where x_v counts pairs (a in left(v), b in right(v)) with pos_L(PERM[a]) < pos_L(PERM[b]).
   By symmetry of reversing the entire layout of L, the root flip of L is redundant,
   so minimizing over all 2^(16-2) = 16,384 non-root flip assignments of L is exact.
3. run.py evaluates all 16,384 layouts in 100% exact integer arithmetic (NumPy int16),
   confirms crt(T) == 48, and independently verifies an explicit minimizing layout of (L, R)
   by directly counting all C(16,2) = 120 edge-pair crossings.
4. Upper bound gamma(16) <= (1/2) * C(16,2) - 16/4 = 56 (Czabarka-Liu-Szekely 2024).
"""
import json
import numpy as np


# Matching: leaf r of R (0..15) is matched to leaf PERM[r] of L (0..15).
# Both L and R are the complete binary tree on 16 leaves:
#   Newick(L) = ((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))));
#   Newick(R) = ((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))));
PERM = [1, 10, 14, 6, 3, 13, 8, 5, 15, 4, 2, 11, 12, 0, 9, 7]


def enclosure():
    assert len(PERM) == 16 and sorted(PERM) == list(range(16))

    # Enumerate all 2^14 = 16,384 layouts of L (root flip fixed to 0)
    masks = np.arange(1 << 14, dtype=np.int32)
    pos_L = np.zeros((1 << 14, 16), dtype=np.int16)
    for leaf in range(16):
        b3 = (leaf >> 3) & 1
        b2 = (leaf >> 2) & 1
        b1 = (leaf >> 1) & 1
        b0 = leaf & 1
        f2 = (masks >> b3) & 1
        f1 = (masks >> (2 + ((b3 << 1) | b2))) & 1
        f0 = (masks >> (6 + ((b3 << 2) | (b2 << 1) | b1))) & 1
        pos_L[:, leaf] = ((b3 << 3) | ((b2 ^ f2) << 2) | ((b1 ^ f1) << 1) | (b0 ^ f0)).astype(np.int16)

    # All 15 internal nodes of complete binary tree R (8 cherries + 4 depth-2 + 2 depth-1 + 1 root)
    r_nodes = [
        (list(range(0, 8)), list(range(8, 16))),
        (list(range(0, 4)), list(range(4, 8))),
        (list(range(8, 12)), list(range(12, 16))),
        ([0, 1], [2, 3]), ([4, 5], [6, 7]), ([8, 9], [10, 11]), ([12, 13], [14, 15]),
        ([0], [1]), ([2], [3]), ([4], [5]), ([6], [7]),
        ([8], [9]), ([10], [11]), ([12], [13]), ([14], [15]),
    ]

    # Exact integer crossing count minimized over all 16,384 layouts of L
    tot = np.zeros(1 << 14, dtype=np.int16)
    for left, right in r_nodes:
        ab = len(left) * len(right)
        x = np.zeros(1 << 14, dtype=np.int16)
        for a in left:
            pa = PERM[a]
            for b in right:
                x += (pos_L[:, pa] < pos_L[:, PERM[b]]).astype(np.int16)
        tot += np.minimum(x, ab - x)

    crt = int(np.min(tot))
    assert crt == 48, f"Expected crt=48, got {crt}"

    # Independent direct verification on one minimizing layout (build explicit R-order and count inversions)
    best_idx = int(np.argmin(tot))
    pL = pos_L[best_idx].tolist()

    def build_r_order(leaves):
        if len(leaves) == 1:
            return leaves
        mid = len(leaves) // 2
        left = build_r_order(leaves[:mid])
        right = build_r_order(leaves[mid:])
        # Count crossings if (left, right) vs (right, left)
        c_lr = sum(1 for a in left for b in right if pL[PERM[a]] > pL[PERM[b]])
        c_rl = sum(1 for a in left for b in right if pL[PERM[a]] < pL[PERM[b]])
        return (left + right) if c_lr <= c_rl else (right + left)

    r_ord = build_r_order(list(range(16)))
    # Direct inversion count of pL[PERM[r_ord[i]]] over all C(16,2) = 120 pairs
    seq = [pL[PERM[r]] for r in r_ord]
    direct_cross = sum(1 for i in range(16) for j in range(i + 1, 16) if seq[i] > seq[j])
    assert direct_cross == crt == 48

    # Upper bound gamma(16) <= (1/2) C(16,2) - 16/4 = 56
    return crt, 56


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))

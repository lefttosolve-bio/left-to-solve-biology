"""Certified exact crossing number for a size-21 rooted binary tanglegram.

Computes crt(L, R) = 83 for an explicit 21-leaf tanglegram (identity leaf matching)
using two independent exact methods:
  1. Full signed-agreement matrix Gray-code enumeration over all 2^(n-2) = 524,288
     non-root flip patterns of L (with optimal per-column signs on R), run in both
     orientations (L, R) and (R, L).
  2. Cherry-reduced exact enumeration that analytically optimizes independent cherry
     rows via max_{s in {+1,-1}} |b + s| = |b| + 1, enumerating all flips of the
     remaining non-root, non-cherry internal vertices.

Also cross-checks both methods on the published n = 8 control (Czabarka-Liu-Szekely
2024, Fig. 3; crt = 9).

Witness attribution:
  The explicit n = 21 witness is the one reported in left-to-solve-biology PR #130
  (notes/tanglegram-maximum-crossing-number/t-choudhury-3.md), obtained there by
  grafting leaf 20 onto PR #52's n = 20 witness and applying one rooted NNI.
  This submission certifies only the lower bound gamma(21) >= 83 via exact
  executable evidence; it does not claim an exact maximum for gamma(21).
"""

from ast import literal_eval
from itertools import combinations
import json

# Published n = 8 control (Czabarka-Liu-Szekely 2024, Fig. 3), crt = 9.
CONTROL_N = 8
CONTROL_L = "(((4,1),(7,6)),((5,2),(0,3)))"
CONTROL_R = "(((5,1),(0,6)),((4,3),(7,2)))"
CONTROL_CRT = 9

# Explicit n = 21 witness (identity matching between leaves 0..20 of L and R).
# Attributed to PR #130 (t-choudhury-3.md), built from PR #52 (jaykobdetar).
N = 21
WITNESS_L = "((((6,2),(15,9)),(((18,(7,20)),(17,16)),((5,4),(13,0)))),(((3,14),(1,19)),((12,11),(8,10))))"
WITNESS_R = "(((((2,19),7),(12,13)),((3,5),(16,(9,10)))),(((1,18),(6,(4,8))),(((14,20),15),(0,(11,17)))))"


def validate_and_pair_map(tree_str, n):
    """Parse a binary tree tuple string, validate leaves are 0..n-1, and map each
    unordered leaf pair (x < y) to (internal_vertex_id, sign), where sign is +1 if
    x is in the left subtree and -1 if x is in the right subtree."""
    tree = literal_eval(tree_str)
    nxt = 0
    pairs = {}
    cherries = set()

    def visit(node):
        nonlocal nxt
        if isinstance(node, int):
            return [node]
        if not isinstance(node, tuple) or len(node) != 2:
            raise ValueError(f"Expected binary tuple or int leaf, got {node!r}")
        left = visit(node[0])
        right = visit(node[1])
        row = nxt
        nxt += 1
        if len(left) == 1 and len(right) == 1:
            cherries.add(row)
        for x in left:
            for y in right:
                if x < y:
                    pairs[(x, y)] = (row, 1)
                elif y < x:
                    pairs[(y, x)] = (row, -1)
                else:
                    raise ValueError(f"Duplicate leaf {x}")
        return left + right

    leaves = visit(tree)
    if sorted(leaves) != list(range(n)):
        raise ValueError(f"Invalid leaf set for n={n}: {sorted(leaves)}")
    if nxt != n - 1:
        raise ValueError(f"Expected {n - 1} internal vertices, got {nxt}")
    expected_pairs = set(combinations(range(n), 2))
    if set(pairs.keys()) != expected_pairs:
        raise ValueError("Pair map does not cover all unordered leaf pairs")
    return pairs, cherries, nxt


def build_agreement_matrix(l_str, r_str, n):
    pl, ch_l, ml = validate_and_pair_map(l_str, n)
    pr, ch_r, mr = validate_and_pair_map(r_str, n)
    A = [[0] * mr for _ in range(ml)]
    for p, (i, sx) in pl.items():
        j, sy = pr[p]
        A[i][j] += sx * sy
    return A, ch_l, ch_r


def crt_full_gray(l_str, r_str, n):
    """Exact crt by enumerating all 2^(n-2) non-root flip patterns of L."""
    A, _, _ = build_agreement_matrix(l_str, r_str, n)
    m = n - 1
    # Root is visited last (index m - 1); fix its sign to +1 by global sign symmetry.
    cols = [sum(A[i][j] for i in range(m)) for j in range(m)]
    nz = [[(j, A[i][j]) for j in range(m) if A[i][j] != 0] for i in range(m - 1)]
    best = sum(abs(v) for v in cols)
    prev = 0
    for step in range(1, 1 << (m - 1)):
        g = step ^ (step >> 1)
        diff = g ^ prev
        bit = diff.bit_length() - 1
        if g & diff:
            for j, v in nz[bit]:
                cols[j] -= 2 * v
        else:
            for j, v in nz[bit]:
                cols[j] += 2 * v
        prev = g
        s = sum(abs(v) for v in cols)
        if s > best:
            best = s
    total = n * (n - 1) // 2
    if (total - best) % 2 != 0:
        raise AssertionError("Parity mismatch in signed agreement")
    return (total - best) // 2


def crt_cherry_reduced(l_str, r_str, n):
    """Independent exact crt by analytically optimizing cherry rows of L."""
    A, ch_l, _ = build_agreement_matrix(l_str, r_str, n)
    m = n - 1
    root = m - 1
    non_ch = [i for i in range(m) if i != root and i not in ch_l]
    ch_bonus = [0] * m
    for i in ch_l:
        nz_entries = [(j, A[i][j]) for j in range(m) if A[i][j] != 0]
        if len(nz_entries) != 1 or abs(nz_entries[0][1]) != 1:
            raise AssertionError("Cherry row must have exactly one +-1 entry")
        ch_bonus[nz_entries[0][0]] += 1

    cols = list(A[root])
    for i in non_ch:
        for j in range(m):
            cols[j] += A[i][j]
    nz = [[(j, A[i][j]) for j in range(m) if A[i][j] != 0] for i in non_ch]
    bonus_sum = sum(ch_bonus)
    best = sum(abs(v) for v in cols) + bonus_sum
    prev = 0
    for step in range(1, 1 << len(non_ch)):
        g = step ^ (step >> 1)
        diff = g ^ prev
        bit = diff.bit_length() - 1
        if g & diff:
            for j, v in nz[bit]:
                cols[j] -= 2 * v
        else:
            for j, v in nz[bit]:
                cols[j] += 2 * v
        prev = g
        s = sum(abs(v) for v in cols) + bonus_sum
        if s > best:
            best = s
    total = n * (n - 1) // 2
    if (total - best) % 2 != 0:
        raise AssertionError("Parity mismatch in cherry-reduced agreement")
    return (total - best) // 2


def main():
    # Verify n = 8 control by both methods in both orientations.
    assert crt_full_gray(CONTROL_L, CONTROL_R, CONTROL_N) == CONTROL_CRT
    assert crt_full_gray(CONTROL_R, CONTROL_L, CONTROL_N) == CONTROL_CRT
    assert crt_cherry_reduced(CONTROL_L, CONTROL_R, CONTROL_N) == CONTROL_CRT
    assert crt_cherry_reduced(CONTROL_R, CONTROL_L, CONTROL_N) == CONTROL_CRT

    # Verify n = 21 witness by both independent exact methods in both orientations.
    c_lr_full = crt_full_gray(WITNESS_L, WITNESS_R, N)
    c_rl_full = crt_full_gray(WITNESS_R, WITNESS_L, N)
    c_lr_red = crt_cherry_reduced(WITNESS_L, WITNESS_R, N)
    c_rl_red = crt_cherry_reduced(WITNESS_R, WITNESS_L, N)

    assert c_lr_full == c_rl_full == c_lr_red == c_rl_red, (
        c_lr_full,
        c_rl_full,
        c_lr_red,
        c_rl_red,
    )
    val = str(c_lr_full)
    print(f"Control n={CONTROL_N}: crt={CONTROL_CRT} (both methods, both orientations OK)")
    print(f"Witness n={N}: crt={c_lr_full} (full Gray-code 2^{N-2}={1<<(N-2)} and cherry-reduced match in both orientations)")
    print(json.dumps({"interval": [val, val]}))


if __name__ == "__main__":
    main()

"""Certified exact crossing number for a size-26 rooted binary tanglegram.

Computes crt(L, R) = 123 for an explicit 26-leaf rooted binary tanglegram
(identity leaf matching) in pure Python integer arithmetic, establishing the
certified lower bound gamma(26) >= 123 (no exact maximum is claimed).

Exactness argument:
  Let A be the (n-1) x (n-1) integer signed-agreement matrix between internal
  splits of L and R (Czabarka, Liu, and Szekely 2024, arXiv:2307.04309).
  Then crt(L, R) = (C(n, 2) - max_{s in {+1,-1}^{n-1}} sum_j |sum_i s_i A[i][j]|) / 2.
  1. Global negation fixes the root sign s_root = +1 without loss of generality.
  2. Each cherry row i of L (an internal vertex whose two children are single
     leaves) covers exactly one leaf pair, so row i has exactly one nonzero entry
     A[i][j_i] in {+1, -1}. For any fixed signs on all other rows, letting
     b = sum_{k != i} s_k A[k][j_i], we have max_{s_i in {+1,-1}} |b + s_i A[i][j_i]|
     = |b| + 1. Thus every cherry row adds +1 independently to the maximum.
  3. Both L and R have 13 cherries, leaving 25 - 1 - 13 = 11 non-root, non-cherry
     internal vertices. Enumerating all 2^11 = 2,048 flip patterns via Gray code
     gives the exact value of crt(L, R) and crt(R, L).

Controls:
  - Verifies the published n = 8 control (Czabarka-Liu-Szekely 2024, Fig. 3,
    crt = 9) by both full 2^6 enumeration and cherry-reduced enumeration in both
    orientations.
  - Verifies an n = 10 test pair by both full 2^8 enumeration and cherry-reduced
    enumeration in both orientations to confirm agreement between the two code paths.
  - Verifies the n = 26 witness in both orientations (L, R) and (R, L), and
    independently checks crt(L, R) via a direct leaf-order crossing count on the
    minimizing layout (proving crt(L, R) <= 123 alongside the exhaustive lower bound).
"""

from ast import literal_eval
from itertools import combinations
import json

CONTROL8_N = 8
CONTROL8_L = "(((4,1),(7,6)),((5,2),(0,3)))"
CONTROL8_R = "(((5,1),(0,6)),((4,3),(7,2)))"
CONTROL8_CRT = 9

# Explicit n = 26 witness (identity matching between leaves 0..25 of L and R).
# Discovered via randomized 2-swap local search maximizing exact crt.
N = 26
WITNESS_L = "(((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15)))),((((16,17),(18,19)),((20,21),(22,23))),(24,25)))"
WITNESS_R = "(((((2,18),(14,3)),((10,24),(5,21))),(((17,1),(23,11)),((12,7),(9,22)))),((((4,20),(6,15)),((8,25),(16,0))),(19,13)))"


def validate_and_pair_map(tree_str, n):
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
        raise ValueError(f"Invalid leaf set for n={n}")
    if nxt != n - 1:
        raise ValueError(f"Expected {n - 1} internal vertices, got {nxt}")
    if set(pairs.keys()) != set(combinations(range(n), 2)):
        raise ValueError("Pair map incomplete")
    return pairs, cherries, nxt


def build_agreement_matrix(l_str, r_str, n):
    pl, ch_l, ml = validate_and_pair_map(l_str, n)
    pr, _, mr = validate_and_pair_map(r_str, n)
    A = [[0] * mr for _ in range(ml)]
    for p, (i, sx) in pl.items():
        j, sy = pr[p]
        A[i][j] += sx * sy
    return A, ch_l


def crt_full_gray(l_str, r_str, n):
    """Exact crt enumerating all 2^(n-2) non-root flip patterns of L."""
    A, _ = build_agreement_matrix(l_str, r_str, n)
    m = n - 1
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
    assert (total - best) % 2 == 0
    return (total - best) // 2


def crt_cherry_reduced(l_str, r_str, n):
    """Exact crt optimizing cherry rows analytically and enumerating all other
    non-root flip patterns via Gray code. Also returns an attaining sign vector."""
    A, ch_l = build_agreement_matrix(l_str, r_str, n)
    m = n - 1
    root = m - 1
    non_ch = [i for i in range(m) if i != root and i not in ch_l]
    ch_col = {}
    for i in ch_l:
        nz_entries = [(j, A[i][j]) for j in range(m) if A[i][j] != 0]
        if len(nz_entries) != 1 or abs(nz_entries[0][1]) != 1:
            raise AssertionError("Cherry row must have exactly one +-1 entry")
        ch_col[i] = nz_entries[0]

    cols = list(A[root])
    for i in non_ch:
        for j in range(m):
            cols[j] += A[i][j]
    nz = [[(j, A[i][j]) for j in range(m) if A[i][j] != 0] for i in non_ch]
    bonus = len(ch_l)
    best = sum(abs(v) for v in cols) + bonus
    best_g = 0
    best_cols = cols[:]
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
        s = sum(abs(v) for v in cols) + bonus
        if s > best:
            best = s
            best_g = g
            best_cols = cols[:]

    # Reconstruct a full pair of optimal sign vectors (sl, sr) for direct verification.
    sl = [1] * m
    for bit, i in enumerate(non_ch):
        if best_g & (1 << bit):
            sl[i] = -1
    for i, (j, aij) in ch_col.items():
        # Match sign of best_cols[j] (treat 0 as +1).
        target = 1 if best_cols[j] >= 0 else -1
        sl[i] = target * aij
    full_cols = [sum(sl[i] * A[i][j] for i in range(m)) for j in range(m)]
    assert sum(abs(v) for v in full_cols) == best
    sr = [1 if v >= 0 else -1 for v in full_cols]

    total = n * (n - 1) // 2
    assert (total - best) % 2 == 0
    return (total - best) // 2, sl, sr


def direct_layout_crossings(l_str, r_str, sl, sr, n):
    """Independently compute the crossing count of the explicit layout (sl, sr)
    by ordering the leaves of L and R and counting inversions."""
    def order(tree_str, signs):
        tree = literal_eval(tree_str)
        nxt = 0

        def visit(node):
            nonlocal nxt
            if isinstance(node, int):
                return [node]
            left = visit(node[0])
            right = visit(node[1])
            s = signs[nxt]
            nxt += 1
            return left + right if s == 1 else right + left

        return visit(tree)

    ol = order(l_str, sl)
    or_ = order(r_str, sr)
    pos_r = {leaf: idx for idx, leaf in enumerate(or_)}
    seq = [pos_r[leaf] for leaf in ol]
    inv = 0
    for i in range(n):
        for j in range(i + 1, n):
            if seq[i] > seq[j]:
                inv += 1
    return inv


def main():
    # Published n = 8 control (crt = 9).
    assert crt_full_gray(CONTROL8_L, CONTROL8_R, CONTROL8_N) == CONTROL8_CRT
    assert crt_full_gray(CONTROL8_R, CONTROL8_L, CONTROL8_N) == CONTROL8_CRT
    c8_lr, s8l, s8r = crt_cherry_reduced(CONTROL8_L, CONTROL8_R, CONTROL8_N)
    c8_rl, _, _ = crt_cherry_reduced(CONTROL8_R, CONTROL8_L, CONTROL8_N)
    assert c8_lr == c8_rl == CONTROL8_CRT
    assert direct_layout_crossings(CONTROL8_L, CONTROL8_R, s8l, s8r, CONTROL8_N) == CONTROL8_CRT

    # Cross-check full vs cherry-reduced on n = 10 subtree test.
    t10_l = "((((0,1),(2,3)),(4,5)),((6,7),(8,9)))"
    t10_r = "((((2,7),(0,5)),(9,3)),((6,1),(8,4)))"
    assert crt_full_gray(t10_l, t10_r, 10) == crt_cherry_reduced(t10_l, t10_r, 10)[0]
    assert crt_full_gray(t10_r, t10_l, 10) == crt_cherry_reduced(t10_r, t10_l, 10)[0]

    # Exact certification of n = 26 witness in both orientations.
    c_lr, sl, sr = crt_cherry_reduced(WITNESS_L, WITNESS_R, N)
    c_rl, sl2, sr2 = crt_cherry_reduced(WITNESS_R, WITNESS_L, N)
    inv_lr = direct_layout_crossings(WITNESS_L, WITNESS_R, sl, sr, N)
    inv_rl = direct_layout_crossings(WITNESS_R, WITNESS_L, sl2, sr2, N)
    assert c_lr == c_rl == inv_lr == inv_rl, (c_lr, c_rl, inv_lr, inv_rl)

    val = str(c_lr)
    print(f"Control n={CONTROL8_N}: crt={CONTROL8_CRT} (full + cherry-reduced + direct inversion count OK)")
    print(f"Witness n={N}: crt={c_lr} (cherry-reduced 2^11=2048 flips + direct layout inversion count match in both orientations)")
    print(json.dumps({"interval": [val, val]}))


if __name__ == "__main__":
    main()

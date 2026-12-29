"""Certified exact minimum crossing number for an explicit 44-leaf rooted binary tanglegram
(https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

Computes crt(T) = 391 exactly in integer arithmetic (Python stdlib only; no floats, no NumPy):
  - Builds the exact 43 x 43 LCA-sign matrix W with
      crt(x, y) = (C(n, 2) - x^T W y) / 2,
    so crt(T) = (C(n, 2) - max_{x in {+-1}^43} ||W^T x||_1) / 2.
  - Verifies that all 22 cherry internal nodes of L have exactly one nonzero entry (+1 or -1) in W,
    so flipping them optimally adds exactly +1 per cherry to ||W^T x||_1 for every choice of the
    remaining 21 non-cherry signs.
  - Fixes the root orientation of L to +1 (by simultaneous global left-right reflection symmetry)
    and exhaustively evaluates all 2^20 = 1,048,576 non-cherry sign vectors via exact Gray code.
  - Reconstructs an attaining layout (ordL, ordR) and directly counts crossings across all
    C(44, 2) = 946 pairs of matching edges, asserting equality with (946 - best_gb) // 2 = 391.

Prints ONE JSON line last: {"interval": ["391", "391"]}.
"""
import json
from fractions import Fraction

N = 44
TREE_L = (
    "((((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15)))),"
    "((((16,17),(18,19)),((20,21),(22,23))),(((24,25),(26,27)),((28,29),(30,31))))),"
    "((((32,33),(34,35)),((36,37),(38,39))),((40,41),(42,43))))"
)
TREE_R = TREE_L
# Matching M[i] = leaf in R matched to leaf i in L (0-indexed)
MATCHING = [
    38, 17, 18, 3, 0, 42, 14, 25, 32, 7, 41,
    28, 37, 11, 13, 23, 39, 20, 5, 19, 8, 9,
    27, 34, 35, 4, 2, 30, 24, 40, 15, 21, 26,
    43, 22, 6, 1, 29, 10, 36, 33, 16, 31, 12,
]


def parse_newick(s):
    def rec(i):
        if s[i] == "(":
            left, i = rec(i + 1)
            assert s[i] == ","
            right, i = rec(i + 1)
            assert s[i] == ")"
            return (left, right), i + 1
        j = i
        while j < len(s) and s[j].isdigit():
            j += 1
        assert j > i
        return int(s[i:j]), j

    tree, pos = rec(0)
    assert pos == len(s)
    return tree


def leaves_of(node):
    if isinstance(node, int):
        return [node]
    return leaves_of(node[0]) + leaves_of(node[1])


def internal_nodes_postorder(node):
    if isinstance(node, int):
        return []
    return internal_nodes_postorder(node[0]) + internal_nodes_postorder(node[1]) + [node]


def build_lca_sign(tree, n):
    nodes = internal_nodes_postorder(tree)
    assert len(nodes) == n - 1
    lca = [[0] * n for _ in range(n)]
    sgn = [[0] * n for _ in range(n)]
    for u, nd in enumerate(nodes):
        left_leaves = leaves_of(nd[0])
        right_leaves = leaves_of(nd[1])
        for a in left_leaves:
            for b in right_leaves:
                lca[a][b] = u
                sgn[a][b] = 1
                lca[b][a] = u
                sgn[b][a] = -1
    return nodes, lca, sgn


def layout_leaves(node, nodes, signs):
    if isinstance(node, int):
        return [node]
    u = next(idx for idx, nd in enumerate(nodes) if nd is node)
    a = layout_leaves(node[0], nodes, signs)
    b = layout_leaves(node[1], nodes, signs)
    return (a + b) if signs[u] == 1 else (b + a)


def enclosure():
    n = N
    m = n - 1
    c2 = n * (n - 1) // 2
    assert len(MATCHING) == n and sorted(MATCHING) == list(range(n))

    L = parse_newick(TREE_L)
    R = parse_newick(TREE_R)
    assert sorted(leaves_of(L)) == list(range(n))
    assert sorted(leaves_of(R)) == list(range(n))

    Ln, lcaL, sL = build_lca_sign(L, n)
    Rn, lcaR, sR = build_lca_sign(R, n)

    # Exact signed LCA interaction matrix W (43 x 43)
    W = [[0] * m for _ in range(m)]
    for i in range(n):
        pi = MATCHING[i]
        for j in range(i + 1, n):
            pj = MATCHING[j]
            W[lcaL[i][j]][lcaR[pi][pj]] += sL[i][j] * sR[pi][pj]

    # Separate cherries of L and verify each row has exactly one nonzero entry +-1
    cherries = []
    non_cherries = []
    for u, nd in enumerate(Ln):
        if isinstance(nd[0], int) and isinstance(nd[1], int):
            cherries.append(u)
        else:
            non_cherries.append(u)

    cherry_bonus = [0] * m
    cherry_target = {}
    for u in cherries:
        nz = [(v, W[u][v]) for v in range(m) if W[u][v] != 0]
        assert len(nz) == 1 and abs(nz[0][1]) == 1
        v, w = nz[0]
        cherry_bonus[v] += 1
        cherry_target[u] = (v, w)

    c_sum = sum(cherry_bonus)
    k = len(non_cherries)
    # Root is the last node in postorder (index k - 1 in non_cherries)
    assert Ln[non_cherries[k - 1]] is L

    A = [W[u] for u in non_cherries]
    sparse = [[(v, A[r][v]) for v in range(m) if A[r][v] != 0] for r in range(k)]

    col = [sum(A[r][v] for r in range(k)) for v in range(m)]
    x = [1] * k
    best_gb = c_sum + sum(abs(c) for c in col)
    best_x = x[:]

    # Exact Gray-code enumeration of all 2^(k-1) = 1,048,576 assignments with x[root] = +1
    total_states = 1 << (k - 1)
    prev_g = 0
    for idx in range(1, total_states):
        g = idx ^ (idx >> 1)
        bit = (g ^ prev_g).bit_length() - 1
        prev_g = g
        delta = -2 if x[bit] == 1 else 2
        x[bit] = -x[bit]
        for v, w in sparse[bit]:
            col[v] += delta * w
        gb = c_sum
        for c in col:
            gb += c if c >= 0 else -c
        if gb > best_gb:
            best_gb = gb
            best_x = x[:]

    assert (c2 - best_gb) % 2 == 0
    crt = (c2 - best_gb) // 2

    # Reconstruct an explicit attaining layout and verify crossings directly
    col_check = [sum(best_x[r] * A[r][v] for r in range(k)) for v in range(m)]
    signsL = [1] * m
    for r, u in enumerate(non_cherries):
        signsL[u] = best_x[r]
    for u in cherries:
        v, w = cherry_target[u]
        want = 1 if col_check[v] >= 0 else -1
        signsL[u] = want if w > 0 else -want
        col_check[v] += signsL[u] * w
    assert sum(abs(c) for c in col_check) == best_gb
    signsR = [1 if c >= 0 else -1 for c in col_check]

    ordL = layout_leaves(L, Ln, signsL)
    ordR = layout_leaves(R, Rn, signsR)
    assert sorted(ordL) == list(range(n)) and sorted(ordR) == list(range(n))
    posL = {leaf: p for p, leaf in enumerate(ordL)}
    posR = {leaf: p for p, leaf in enumerate(ordR)}
    direct_cr = sum(
        1
        for i in range(n)
        for j in range(i + 1, n)
        if (posL[i] < posL[j]) != (posR[MATCHING[i]] < posR[MATCHING[j]])
    )
    assert direct_cr == crt, f"mismatch {direct_cr} != {crt}"

    print(f"n={n}, C(n,2)={c2}, non_cherries={k}, cherries={len(cherries)}, states={total_states}")
    print(f"max ||W^T x||_1 = {best_gb}, exact crt(T) = {crt}, direct attaining crossings = {direct_cr}")
    return Fraction(crt), Fraction(crt)


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))

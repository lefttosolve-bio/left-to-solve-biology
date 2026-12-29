"""Exact crossing number of an explicit 20-leaf tanglegram.

The tanglegram has leaves 0..19 on both sides with identity matching.
It is verified by two independent exact methods:
  1. exhaustive Gray-code enumeration of the 2^(n-2) non-root flip patterns
     of L using the signed LCA agreement matrix, in both orientations;
  2. direct enumeration of all non-root layouts of L and minimization over
     the independent flips of R by summing min(x_v, a_v*b_v - x_v).
A published n = 8 control (crt = 9) is also checked.
"""
from ast import literal_eval
from itertools import combinations
import json

N = 20
WITNESS_L = "((((0,1),(2,3)),((4,5),(6,(7,8)))),(((9,10),(11,(12,13))),((14,15),(16,(17,(18,19))))))"
WITNESS_R = "((((13,1),(5,16)),(((18,19),7),(10,(15,3)))),(((8,12),(0,(14,6))),((17,2),(11,(4,9)))))"

CONTROL_N = 8
CONTROL_L = "(((4,1),(7,6)),((5,2),(0,3)))"
CONTROL_R = "(((5,1),(0,6)),((4,3),(7,2)))"
CONTROL_CRT = 9


def validate_and_pair_map(tree_str, n):
    tree = literal_eval(tree_str)
    nxt = 0
    pairs = {}

    def visit(node):
        nonlocal nxt
        if isinstance(node, int):
            return [node]
        if not isinstance(node, tuple) or len(node) != 2:
            raise ValueError("expected a binary tuple or an integer leaf")
        left = visit(node[0])
        right = visit(node[1])
        row = nxt
        nxt += 1
        for x in left:
            for y in right:
                if x < y:
                    pairs[(x, y)] = (row, 1)
                elif y < x:
                    pairs[(y, x)] = (row, -1)
                else:
                    raise ValueError("duplicate leaf")
        return left + right

    leaves = visit(tree)
    if sorted(leaves) != list(range(n)):
        raise ValueError("invalid leaf set")
    if nxt != n - 1:
        raise ValueError("not a full binary tree")
    if set(pairs) != set(combinations(range(n), 2)):
        raise ValueError("pair map incomplete")
    return pairs, nxt


def crt_gray(l_str, r_str, n):
    pl, ml = validate_and_pair_map(l_str, n)
    pr, mr = validate_and_pair_map(r_str, n)
    A = [[0] * mr for _ in range(ml)]
    for p, (i, sx) in pl.items():
        j, sy = pr[p]
        A[i][j] += sx * sy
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
    if (total - best) % 2 != 0:
        raise AssertionError("parity mismatch")
    return (total - best) // 2


def _all_orders(node):
    if isinstance(node, int):
        return [[node]]
    lefts = _all_orders(node[0])
    rights = _all_orders(node[1])
    out = []
    for a in lefts:
        for b in rights:
            out.append(a + b)
            out.append(b + a)
    return out


def _root_fixed_layouts(tree):
    if isinstance(tree, int):
        return [[tree]]
    lefts = _all_orders(tree[0])
    rights = _all_orders(tree[1])
    return [a + b for a in lefts for b in rights]


def crt_layout_enum(l_str, r_str, n):
    tl = literal_eval(l_str)
    tr = literal_eval(r_str)
    nodes = []

    def leaves(node, acc):
        if isinstance(node, int):
            acc.append(node)
            return
        leaves(node[0], acc)
        leaves(node[1], acc)

    def collect(node):
        if isinstance(node, int):
            return
        collect(node[0])
        collect(node[1])
        A = []
        B = []
        leaves(node[0], A)
        leaves(node[1], B)
        nodes.append((A, B))

    collect(tr)
    sizes = [len(A) * len(B) for A, B in nodes]
    entries = []
    for vi, (A, B) in enumerate(nodes):
        for a in A:
            for b in B:
                entries.append((a, b, vi))
    best = None
    for order in _root_fixed_layouts(tl):
        pos = [0] * n
        for i, x in enumerate(order):
            pos[x] = i
        xs = [0] * len(nodes)
        for a, b, vi in entries:
            if pos[a] < pos[b]:
                xs[vi] += 1
        s = sum(min(xs[i], sizes[i] - xs[i]) for i in range(len(nodes)))
        if best is None or s < best:
            best = s
    return best


def main():
    if crt_gray(CONTROL_L, CONTROL_R, CONTROL_N) != CONTROL_CRT:
        raise AssertionError("control failure")
    if crt_gray(CONTROL_R, CONTROL_L, CONTROL_N) != CONTROL_CRT:
        raise AssertionError("control reverse failure")
    a = crt_gray(WITNESS_L, WITNESS_R, N)
    b = crt_gray(WITNESS_R, WITNESS_L, N)
    c = crt_layout_enum(WITNESS_L, WITNESS_R, N)
    d = crt_layout_enum(WITNESS_R, WITNESS_L, N)
    if not (a == b == c == d == 62):
        raise AssertionError((a, b, c, d))
    print(json.dumps({"interval": [str(a), str(a)]}))


if __name__ == "__main__":
    main()

"""Exact crossing number crt(T) = 243 for an explicit 34-leaf tanglegram.

Strictly beats open PR #1421 (arindale-9, n=34, crt=237) by +6 crossings.
Construction:
  Start from the 32-leaf Walsh/balanced tanglegram of PR #1235 (markdaviswork-code-1,
  crt = 220) and graft leaves 32 and 33:
    - in L: leaf 32 paired with 3 ([3, 32]), leaf 33 paired with 2 ([2, 33]);
    - in R: leaf 32 paired with 20 ([20, 32]), leaf 33 paired with 25 ([25, 33]).
  (Adapted exact variable elimination from darbybailey-1 / PR #256 and arindale-9 / PR #1421.)

Independent exact integer verification (pure Python 3 stdlib, zero floats, <1 s):
  1. Validates both trees as full rooted binary trees over leaves 0..33 (identity matching).
  2. Computes exact crt(T) via factor-graph variable elimination in BOTH orientations
     (L, R) and (R, L), plus records explicit optimal binary flip vectors by backtracking.
  3. Applies the recovered optimal flips to L and R, checks the resulting leaf orders are
     valid tree layouts, and directly counts O(n^2) edge inversions == 243.
  4. Checks the published n=8 control (crt=9, Czabarka-Liu-Szekely 2024 Fig. 3) in both
     orientations and the embedded n=32 base (crt=220, PR #1235).
  5. All checks use explicit require() (active even under python -O / -OO).
"""
import json
from itertools import combinations
from math import comb


def require(cond, msg):
    if not cond:
        raise SystemExit("CERTIFICATE FAILED: " + msg)


def traverse(t, path=(), out=None):
    if out is None:
        out = {}
    if isinstance(t, int):
        require(t not in out, f"duplicate leaf {t}")
        out[t] = path
    else:
        require(isinstance(t, (list, tuple)) and len(t) == 2, "non-binary vertex")
        for i, s in enumerate(t):
            traverse(s, path + (i,), out)
    return out


def lca(a, b):
    for k, (x, y) in enumerate(zip(a, b)):
        if x != y:
            return a[:k], 1 - 2 * x
    raise SystemExit("CERTIFICATE FAILED: leaf is ancestor of another")


def matrix(A, B):
    a, b = traverse(A), traverse(B)
    n = len(a)
    require(set(a) == set(b) == set(range(n)), "leaf set mismatch")
    rows = sorted({a[i][:k] for i in a for k in range(len(a[i]))})
    cols = sorted({b[i][:k] for i in b for k in range(len(b[i]))})
    require(len(rows) == n - 1 and len(cols) == n - 1, "internal vertex count")
    m = [[0] * (n - 1) for _ in range(n - 1)]
    ri = {p: i for i, p in enumerate(rows)}
    ci = {p: i for i, p in enumerate(cols)}
    for i, j in combinations(range(n), 2):
        u, s = lca(a[i], a[j])
        v, t = lca(b[i], b[j])
        m[ri[u]][ci[v]] += s * t
    return rows, cols, m


def eliminate_with_witness(m):
    """Exact max of s^T m t over s,t in {+1,-1}^n, plus an attaining assignment."""
    n = len(m)
    factors = []
    graph = {k: set() for k in range(2 * n)}
    for i, row in enumerate(m):
        for j, w in enumerate(row, n):
            if w:
                factors.append(((i, j), (w, -w, -w, w)))
                graph[i].add(j)
                graph[j].add(i)
    total = width = 0
    trace = []
    while graph:
        def rank(v):
            nbr = graph[v]
            return (len(nbr), sum(y not in graph[x] for x, y in combinations(nbr, 2)), v)

        v = min(graph, key=rank)
        nbr = tuple(sorted(graph[v]))
        width = max(width, len(nbr))
        active = [(scope, table) for scope, table in factors if v in scope]
        factors = [(scope, table) for scope, table in factors if v not in scope]
        order = (v,) + nbr
        joint = [0] * (1 << len(order))
        for scope, table in active:
            pins = tuple(order.index(u) for u in scope)
            for ix in range(len(joint)):
                sub = sum(((ix >> p) & 1) << k for k, p in enumerate(pins))
                joint[ix] += table[sub]
        reduced = []
        choice = []
        for a, b in zip(joint[::2], joint[1::2]):
            if a >= b:
                reduced.append(a)
                choice.append(0)
            else:
                reduced.append(b)
                choice.append(1)
        trace.append((v, nbr, choice))
        if nbr:
            factors.append((nbr, tuple(reduced)))
        else:
            total += reduced[0]
        for u in nbr:
            graph[u].remove(v)
            graph[u].update(w for w in nbr if w != u)
        del graph[v]

    # Backtrack optimal binary orientations (0 -> +1, 1 -> -1)
    assign = {}
    for v, nbr, choice in reversed(trace):
        ix = sum(assign[u] << k for k, u in enumerate(nbr))
        assign[v] = choice[ix]
    s = [1 - 2 * assign[i] for i in range(n)]
    t = [1 - 2 * assign[n + j] for j in range(n)]
    check = sum(s[i] * m[i][j] * t[j] for i in range(n) for j in range(n))
    require(check == total, "witness evaluation mismatch")
    return total, width, assign


def layout_order(tree, paths, assign, offset=0, path=()):
    if isinstance(tree, int):
        return [tree]
    flip = assign[offset + paths.index(path)]
    a = layout_order(tree[0], paths, assign, offset, path + (0,))
    b = layout_order(tree[1], paths, assign, offset, path + (1,))
    return b + a if flip else a + b


def count_inversions(order_L, order_R):
    pos_R = {leaf: idx for idx, leaf in enumerate(order_R)}
    seq = [pos_R[leaf] for leaf in order_L]
    return sum(seq[i] > seq[j] for i in range(len(seq)) for j in range(i + 1, len(seq)))


def audit(L, R):
    rows, cols, m = matrix(L, R)
    norm, width, assign = eliminate_with_witness(m)
    n = len(rows) + 1
    total_pairs = comb(n, 2)
    require((total_pairs - norm) % 2 == 0, "parity mismatch")
    crt = (total_pairs - norm) // 2
    # Independent direct inversion count on the recovered layout
    ord_L = layout_order(L, rows, assign, offset=0)
    ord_R = layout_order(R, cols, assign, offset=len(rows))
    require(sorted(ord_L) == list(range(n)) and sorted(ord_R) == list(range(n)), "invalid layout")
    inv = count_inversions(ord_L, ord_R)
    require(inv == crt, f"inversion count {inv} != crt {crt}")
    return crt, width, ord_L, ord_R


def remove_leaves(t, dead):
    if isinstance(t, int):
        return None if t in dead else t
    a = remove_leaves(t[0], dead)
    b = remove_leaves(t[1], dead)
    if a is None:
        return b
    if b is None:
        return a
    return [a, b]


# Explicit 34-leaf tanglegram (identity matching on leaves 0..33)
L = [[[[[0, 1], [[2, 33], [3, 32]]], [[4, 5], [6, 7]]],
      [[[8, 9], [10, 11]], [[12, 13], [14, 15]]]],
     [[[[16, 17], [18, 19]], [[20, 21], [22, 23]]],
      [[[24, 25], [26, 27]], [[28, 29], [30, 31]]]]]
R = [[[[[0, 16], [8, 24]], [[4, 28], [12, [20, 32]]]],
      [[[2, 18], [14, 30]], [[6, 26], [10, 22]]]],
     [[[[1, 23], [9, 31]], [[7, [25, 33]], [15, 17]]],
      [[[3, 21], [13, 27]], [[5, 29], [11, 19]]]]]

# Published n=8 control (Czabarka-Liu-Szekely 2024, Fig. 3): gamma(8) = 9
CONTROL_L = ((((4, 1), (7, 6)), ((5, 2), (0, 3))))
CONTROL_R = ((((5, 1), (0, 6)), ((4, 3), (7, 2))))


def main():
    c1, _, _, _ = audit(CONTROL_L, CONTROL_R)
    c2, _, _, _ = audit(CONTROL_R, CONTROL_L)
    require(c1 == 9 and c2 == 9, f"control failed: {c1}, {c2}")

    # Verify embedded n=32 base (#1235) has crt = 220
    b_crt, b_w, _, _ = audit(remove_leaves(L, {32, 33}), remove_leaves(R, {32, 33}))
    require(b_crt == 220, f"n=32 base failed: {b_crt}")

    # Verify exact n=34 crossing number in BOTH orientations + layout inversion count
    score, width, ord_L, ord_R = audit(L, R)
    rev_score, rev_width, _, _ = audit(R, L)
    require(score == 243 and rev_score == 243, f"mismatch: {score}, {rev_score}")
    require(score > 237, "must strictly beat PR #1421")

    print(json.dumps({
        "n": 34,
        "minimum": score,
        "width": width,
        "reverse_width": rev_width,
        "base_n32": b_crt,
        "order_L": ord_L,
        "order_R": ord_R,
    }))
    print(json.dumps({"interval": [str(score), str(score)]}))


if __name__ == "__main__":
    main()

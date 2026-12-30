"""Trusted checker for tanglegram-maximum-crossing-number (tools/biology_verify.py): re-derives crt(T), the tanglegram
crossing number, of a submitted tanglegram exactly, by exact signed-matrix maximization over the layout flips.

object.json: {"L": <tree>, "R": <tree>}
  a tree is a nested JSON list: a leaf is an integer label, an internal vertex a list of exactly two subtrees;
  both trees have the leaves 0..n-1, each exactly once, and the matching joins equal labels.
For each pair of leaves, its two lowest common ancestor flips determine whether the pair contributes a crossing.
The signed agreement matrix can be reduced by removing degree-one vertices and splitting disconnected components.
Within each remaining component the shorter side is enumerated in Gray-code order, with one sign fixed;
the opposite signs maximize each signed sum independently. These are exact integer transformations.
Cell: "n=<n>"; value: crt(T). n <= 32 (larger: a maintainer).
"""
import sys

OBJECT = '{"L": nested pairs of leaf labels 0..n-1, "R": the same}'
MAX_N = 32


SIDE = "lower"   # the object shows the quantity is at least its value


class Refused(Exception):
    pass


class Beyond(Refused):
    """Not decided here: larger than this checker takes, or past its search budget. A maintainer decides (exit 3, never red)."""


def parse(t, n_hint=None):
    """(leaves in left-to-right order, internal vertices as (left leaves, right leaves), root first)."""
    order, internal = [], []

    def walk(x, depth):
        if depth > 200:
            raise Beyond("tree deeper than 200 (more leaves than this checker takes: not decided here, a maintainer decides)")
        if isinstance(x, int) and not isinstance(x, bool):
            order.append(x)
            return [x]
        if isinstance(x, list) and len(x) == 2:
            slot = len(internal)
            internal.append(None)
            a = walk(x[0], depth + 1)
            b = walk(x[1], depth + 1)
            internal[slot] = (a, b)
            return a + b
        raise Refused("a tree is nested lists of exactly two subtrees, with integer leaf labels")

    walk(t, 0)
    return order, internal


def derive(o):
    if not isinstance(o, dict) or set(o) != {"L", "R"}:
        raise Refused("expected exactly the keys L and R")
    lorder, linternal = parse(o["L"])
    rorder, rinternal = parse(o["R"])
    n = len(lorder)
    if n < 2:
        raise Refused(f"n = {n} leaves: this checker takes 2 to {MAX_N}")
    if n > MAX_N:
        raise Beyond(f"n = {n} leaves: this checker takes 2 to {MAX_N} (larger: not decided here, a maintainer decides)")
    if sorted(lorder) != list(range(n)) or sorted(rorder) != list(range(n)):
        raise Refused(f"both trees must have the leaves 0..{n - 1}, each exactly once")
    # Signed coefficient for a left and a right lowest common ancestor:
    # +1 if these base orders agree, -1 otherwise. Reversing either of the
    # two LCAs toggles precisely this pair of leaves.
    def pair_lca(groups):
        out = {}
        for i, (a, b) in enumerate(groups):
            for p in a:
                for q in b:
                    out[p, q] = i, 1
                    out[q, p] = i, -1
        return out

    lca_l, lca_r = pair_lca(linternal), pair_lca(rinternal)
    m = n - 1
    matrix = [[0] * m for _ in range(m)]
    for p in range(n):
        for q in range(p + 1, n):
            u, a = lca_l[p, q]
            v, b = lca_r[p, q]
            matrix[u][v] += a * b

    # Maximize x^T M y for independent signs at all internal vertices.
    # The number of crossings is (number of leaf pairs - agreement)/2.
    agreement = max_agreement(matrix)
    return f"n={n}", (n * (n - 1) // 2 - agreement) // 2


def max_agreement(matrix):
    """Exact maximization of a signed bipartite bilinear form.

    A degree-one vertex may choose its sign to align with its only edge, no
    matter what its neighbor's sign is. Removing that edge adds its absolute
    coefficient to the maximum. This applies recursively, including cancellation
    zeros. Remaining disconnected components optimize independently.
    """
    from collections import deque
    m, n = len(matrix), len(matrix[0])
    adj = [{} for _ in range(m + n)]
    for i, row in enumerate(matrix):
        for j, z in enumerate(row):
            if z:
                adj[i][m + j] = z
                adj[m + j][i] = z
    pending = deque(i for i, row in enumerate(adj) if len(row) == 1)
    total = 0
    while pending:
        i = pending.popleft()
        if len(adj[i]) != 1:
            continue
        j, z = adj[i].popitem()
        total += abs(z)
        del adj[j][i]
        if len(adj[j]) == 1:
            pending.append(j)

    seen = set()
    for i, row in enumerate(adj):
        if not row or i in seen:
            continue
        component = [i]
        seen.add(i)
        for v in component:
            for u in adj[v]:
                if u not in seen:
                    component.append(u)
                    seen.add(u)
        left = [v for v in component if v < m]
        right = [v for v in component if v >= m]
        if len(left) > len(right):
            left, right = right, left
        # All signs of a component may be negated simultaneously, so fix
        # one sign. Choose the largest-degree vertex to fix and visit the
        # sparsest remaining rows most often in Gray-code order.
        left.sort(key=lambda v: len(adj[v]))
        ridx = {v: j for j, v in enumerate(right)}
        sums = [sum(adj[v].values()) for v in right]
        groups = [[(ridx[v], z) for v, z in adj[u].items()] for u in left[:-1]]
        value = best = sum(abs(z) for z in sums)
        signs = 0
        for step in range(1, 1 << len(groups)):
            g = (step & -step).bit_length() - 1
            delta = 2 if signs & (1 << g) else -2
            signs ^= 1 << g
            for j, z in groups[g]:
                value -= abs(sums[j])
                sums[j] += delta * z
                value += abs(sums[j])
            best = max(best, value)
        total += best
    return total

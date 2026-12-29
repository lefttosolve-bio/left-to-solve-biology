"""Exact crossing number of an explicit 33-leaf tanglegram.

Adapted under Apache-2.0 from darbybailey-1/run.py (biology PR #256).
The witness is a new 33-leaf pair obtained by grafting leaf 31 onto leaf 27/16 and leaf 32 onto leaf 10/13 of the
31-leaf witness of PR #256.  The script computes the exact signed-agreement
maximum by variable elimination over the binary orientation factors and
prints the resulting exact crossing-number interval.
"""
from itertools import combinations
from math import comb
import json


def traverse(t, path=(), out=None):
    if out is None:
        out = {}
    if isinstance(t, int):
        if t in out:
            raise ValueError("duplicate leaf")
        out[t] = path
    else:
        if len(t) != 2:
            raise ValueError("non-binary vertex")
        for i, s in enumerate(t):
            traverse(s, path + (i,), out)
    return out


def lca(a, b):
    for k, (x, y) in enumerate(zip(a, b)):
        if x != y:
            return a[:k], 1 - 2 * x
    raise ValueError("one leaf is ancestor of another")


def matrix(A, B):
    a, b = traverse(A), traverse(B)
    n = len(a)
    if set(a) != set(b) or set(a) != set(range(n)):
        raise ValueError("leaf mismatch")
    rows = sorted({a[i][:k] for i in a for k in range(len(a[i]))})
    cols = sorted({b[i][:k] for i in b for k in range(len(b[i]))})
    m = [[0] * (n - 1) for _ in range(n - 1)]
    ri = {p: i for i, p in enumerate(rows)}
    ci = {p: i for i, p in enumerate(cols)}
    for i, j in combinations(range(n), 2):
        u, s = lca(a[i], a[j])
        v, t = lca(b[i], b[j])
        m[ri[u]][ci[v]] += s * t
    return rows, cols, m


def eliminate(m):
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
        reduced = tuple(max(a, b) for a, b in zip(joint[::2], joint[1::2]))
        if nbr:
            factors.append((nbr, reduced))
        else:
            total += reduced[0]
        for u in nbr:
            graph[u].remove(v)
            graph[u].update(w for w in nbr if w != u)
        del graph[v]
    return total, width


def audit(trees):
    a, b, m = matrix(*trees)
    norm, width = eliminate(m)
    count = comb(len(a) + 1, 2)
    assert (count - norm) % 2 == 0
    return ((count - norm) // 2, width)


L = [[[[0, 3], [[1, 2], 4]], [[[5, 7], 9], [6, 8]]],
     [[[[[[10, 32], 29], [27, 31]], [14, [28, 30]]], [[[11, 25], [12, 26]], 13]],
      [[[[15, 18], 17], [16, 19]], [[[20, 22], 24], [21, 23]]]]]
R = [[[[[0, 26], 15], [[5, 10], 20]], [[[1, 11], 21], [[6, 28], [16, 31]]]],
     [[[[2, 29], 22], [[[7, 30], 12], 17]],
      [[[[[3, 27], 18], [13, 32]], [8, 23]], [[[4, 14], 24], [[9, 25], 19]]]]]

CONTROL_L = ((((4, 1), (7, 6)), ((5, 2), (0, 3))))
CONTROL_R = ((((5, 1), (0, 6)), ((4, 3), (7, 2))))


def main():
    if audit([CONTROL_L, CONTROL_R])[0] != 9:
        raise AssertionError("control failure")
    if audit([CONTROL_R, CONTROL_L])[0] != 9:
        raise AssertionError("control reverse failure")
    score, width = audit([L, R])
    rev, _ = audit([R, L])
    if score != 223 or rev != 223:
        raise AssertionError((score, rev))
    print(json.dumps({"n": 33, "minimum": score, "width": width}))
    print(json.dumps({"interval": [str(score), str(score)]}))


if __name__ == "__main__":
    main()

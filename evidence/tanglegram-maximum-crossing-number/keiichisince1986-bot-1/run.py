"""Exact minimum crossing number of one 29-leaf tanglegram. Standard library, integers only.

Both trees carry the labels 0..28 and equal labels are matched.
For a vertex v of the left tree with child sets A, B and a vertex w of the
right tree with child sets C, D put H[v][w] = |A&C||B&D| - |A&D||B&C|.
Swapping children flips signs, so (pairs without crossing) - (crossings)
equals x^T H y for signs x, y, and crt = (n(n-1)/2 - max x^T H y) / 2.
"""
import json
from itertools import combinations, product

N = 29
LEFT = (((((0, 4), ((2, 3), 6)), (1, 5)), ((7, 10), ((8, 9), 11))), ((((12, 14), 16), (13, 15)), ((((17, 22), ((19, 20), 21)), (18, 23)), (((24, 26), 25), (27, 28)))))
RIGHT = ((((0, 27), ((7, 12), 17)), ((((1, 13), 18), (8, 24)), (2, 19))), ((((3, 14), 20), (9, 25)), ((((4, 15), 28), (10, 21)), (((5, 16), 22), ((6, 26), (11, 23))))))


def vertices(tree):
    """Child label sets of every inner vertex, children before parents."""
    out = []

    def go(t):
        if isinstance(t, int):
            return frozenset([t])
        a, b = go(t[0]), go(t[1])
        assert not a & b
        out.append((a, b))
        return a | b

    assert go(tree) == frozenset(range(N)) and len(out) == N - 1
    return out


def leaf_order(tree, sign):
    """Leaves from top to bottom; sign -1 exchanges the two children."""
    k = iter(range(N - 1))

    def go(t):
        if isinstance(t, int):
            return [t]
        a, b = go(t[0]), go(t[1])
        return a + b if sign[next(k)] > 0 else b + a

    return go(tree)


def best_reply(H, rows, cols, y):
    """Signs for rows maximising the sum over rows x cols, and the value."""
    total, signs, ways = 0, {}, 1
    for i in rows:
        v = sum(H[i][j] * y[j] for j in cols)
        total += abs(v)
        signs[i] = 1 if v >= 0 else -1
        ways *= 1 + (v == 0)
    return total, signs, ways


def main():
    L, R = vertices(LEFT), vertices(RIGHT)
    H = [[len(a & c) * len(b & d) - len(a & d) * len(b & c) for c, d in R] for a, b in L]
    # Every pair of leaves is counted at exactly one pair of vertices.
    pairs = sum(len(a & c) * len(b & d) + len(a & d) * len(b & c) for a, b in L for c, d in R)
    assert pairs == N * (N - 1) // 2
    # Split the vertices by size so that small x small is a zero block.
    # Then, for fixed signs of the large vertices on both sides, every small
    # vertex has its own best sign, and the maximum is a finite enumeration.
    size = lambda p: len(p[0]) + len(p[1])
    cut_l, cut_r = min(
        ((s, t) for s in range(2, N + 1) for t in range(2, N + 1)
         if all(H[i][j] == 0 for i in range(N - 1) for j in range(N - 1)
                if size(L[i]) < s and size(R[j]) < t)),
        key=lambda c: (sum(size(p) >= c[0] for p in L) + sum(size(p) >= c[1] for p in R), c))
    big_l = [i for i in range(N - 1) if size(L[i]) >= cut_l]
    big_r = [j for j in range(N - 1) if size(R[j]) >= cut_r]
    low_l = [i for i in range(N - 1) if i not in big_l]
    low_r = [j for j in range(N - 1) if j not in big_r]
    assert all(H[i][j] == 0 for i in low_l for j in low_r)
    T = [list(c) for c in zip(*H)]
    xs = [dict(zip(big_l, s)) for s in product((1, -1), repeat=len(big_l))]
    ys = [dict(zip(big_r, s)) for s in product((1, -1), repeat=len(big_r))]
    from_y = [best_reply(H, low_l, big_r, y) for y in ys]
    from_x = [best_reply(T, low_r, big_l, x) for x in xs]
    best, ways, keep = -1, 0, None
    for x, (vx, sx, wx) in zip(xs, from_x):
        row = {j: sum(H[i][j] * x[i] for i in big_l) for j in big_r}
        for y, (vy, sy, wy) in zip(ys, from_y):
            value = vx + vy + sum(row[j] * y[j] for j in big_r)
            if value > best:
                best, ways, keep = value, 0, ({**x, **sy}, {**y, **sx})
            if value == best:
                ways += wx * wy
    assert (pairs - best) % 2 == 0
    crt = (pairs - best) // 2
    # Count the inversions of one optimal layout directly.
    top, bottom = leaf_order(LEFT, keep[0]), leaf_order(RIGHT, keep[1])
    place = {v: k for k, v in enumerate(bottom)}
    assert sum(place[a] > place[b] for a, b in combinations(top, 2)) == crt
    print("large vertices", len(big_l), len(big_r), "zero block", len(low_l), "x", len(low_r))
    print("maximum of x^T H y", best, "optimal layout pairs", ways)
    print("one optimal layout", top, bottom)
    print(json.dumps({"interval": [str(crt), str(crt)]}))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    main()

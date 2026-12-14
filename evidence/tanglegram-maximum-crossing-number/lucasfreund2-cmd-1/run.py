"""Exact tanglegram crossing minima. Leaf labels on the two trees match."""
from itertools import combinations, count, product
import json

# n: (claimed minimum, top L, top R, left attachments, right attachments)
SAMPLES = {
    37: (
        290, ((0, 1), (2, (3, 4))), (((0, 1), (2, 3)), ((4, 5), (6, 7))),
        [
            ((0, (1, 2)), ((3, 4), (5, 6))),
            (((7, 8), (9, 10)), ((11, 12), (13, 14))),
            (((15, 16), 17), ((18, 19), (20, 21))),
            (((22, 23), (24, 25)), ((26, 27), 28)),
            (((29, 30), (31, 32)), ((33, 34), (35, 36))),
        ],
        [
            (((9, 20), 22), (3, 35)),
            ((5, 24), ((11, 18), 29)),
            ((7, 26), (1, 31)),
            ((13, 15), 33),
            ((12, 23), ((0, 16), 34)),
            (((8, 19), 27), (4, 30)),
            ((2, 25), ((10, 17), 32)),
            ((14, 28), ((6, 21), 36)),
        ],
    ),
    41: (
        363, ((0, 1), ((2, 3), (4, 5))), ((0, 1), ((2, 3), (4, (5, 6)))),
        [
            ((0, (1, (2, 3))), (4, (5, 6))),
            ((7, (8, (9, 10))), ((11, 12), 13)),
            ((14, (15, (16, 17))), (18, (19, 20))),
            ((21, (22, 23)), (24, (25, 26))),
            ((27, (28, (29, 30))), (31, (32, 33))),
            (34, ((35, (36, 37)), (38, (39, 40)))),
        ],
        [
            (((11, 19), 29), ((2, 22), 39)),
            (((5, 16), 32), (25, (9, 36))),
            ((24, (4, 28)), (18, (8, 38))),
            (((12, 21), 31), ((1, 15), 35)),
            (((7, 23), 27), ((0, 14), 37)),
            ((17, (10, 30)), ((3, 26), 34)),
            (((6, 20), 33), (13, 40)),
        ],
    ),
    59: (
        782, ((0, 1), ((2, 3), (4, 5))), (((0, 1), (2, 3)), ((4, 5), ((6, 7), (8, 9)))),
        [
            ((((0, 1), 2), (3, 4)), (((5, 6), 7), (8, 9))),
            (((10, 11), (12, (13, 14))), (((15, 16), 17), (18, 19))),
            (((20, 21), (22, 23)), ((24, (25, 26)), (27, 28))),
            (((29, 30), (31, (32, 33))), ((34, (35, 36)), (37, 38))),
            (((39, 40), ((41, 42), 43)), ((44, (45, 46)), (47, 48))),
            (((49, 50), (51, (52, 53))), ((54, (55, 56)), (57, 58))),
        ],
        [
            (((10, 29), 47), ((8, 20), 55)),
            (((18, 27), 41), ((0, 35), 52)),
            (((5, 32), 39), (25, (15, 49))),
            (((13, 37), 45), ((3, 22), 57)),
            (((1, 24), 44), ((16, 34), 54)),
            ((21, (12, 42)), ((6, 31), 51)),
            (((17, 30), 46), ((2, 23), 50)),
            (((7, 26), 40), ((11, 36), 56)),
            (((4, 33), 43), ((14, 28), 53)),
            (((9, 38), 48), (19, 58)),
        ],
    ),
    61: (
        839, ((0, (1, 2)), ((3, 4), (5, 6))), ((0, (1, 2)), ((3, (4, 5)), (6, (7, 8)))),
        [
            ((0, (1, 2)), (((3, 4), 5), (6, (7, 8)))),
            (((9, (10, 11)), ((12, 13), 14)), ((15, 16), 17)),
            ((18, (19, 20)), ((21, 22), (23, (24, 25)))),
            ((26, (27, 28)), ((29, 30), (31, (32, 33)))),
            (((34, (35, 36)), ((37, 38), 39)), (40, (41, 42))),
            (((43, (44, 45)), (46, (47, 48))), (49, (50, 51))),
            ((((52, 53), 54), (55, (56, 57))), (58, (59, 60))),
        ],
        [
            ((12, 37), ((32, (3, 44)), (24, 52))),
            (((7, 41), (19, 50)), ((10, 29), 56)),
            ((35, (21, 47)), ((1, 27), (15, 59))),
            ((30, (9, 46)), ((6, 34), (23, 55))),
            (((4, 26), (16, 49)), (38, (22, 53))),
            (((0, 40), (18, 43)), (31, (13, 58))),
            ((11, 36), ((20, 45), (28, (5, 54)))),
            (((2, 39), 48), (14, 57)),
            ((17, 42), ((25, 51), (33, (8, 60)))),
        ],
    ),
}


def require(ok):
    if not ok:
        raise ArithmeticError("invalid witness or inconsistent score")


def graft(top, forest, n):
    """IDs 0..t-1 for top splits, t..n-2 for all remaining splits."""
    t = len(forest)-1
    ids = [count(), count(t)]
    splits = [None]*(n-1)

    def visit(tree, bottom):
        if isinstance(tree, int):
            if not bottom:
                return visit(forest[tree], True)
            require(0 <= tree < n)
            return tree, 1 << tree
        i = next(ids[bottom])
        left, a = visit(tree[0], bottom)
        right, b = visit(tree[1], bottom)
        require(not (a & b))
        splits[i] = a, b
        return (i, left, right), a | b

    root, labels = visit(top, False)
    require(labels == (1 << n)-1 and next(ids[0]) == t and next(ids[1]) == n-1)
    return root, splits, t


def newick(t):
    if isinstance(t, int):
        return str(t)
    return "(" + newick(t[1]) + "," + newick(t[2]) + ")"


def order(t, signs):
    if isinstance(t, int):
        return [t]
    i, a, b = t
    if signs[i] < 0:
        a, b = b, a
    return order(a, signs) + order(b, signs)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def opt(fixed, rows):
    """Each unfixed sign is independent given the opposite top."""
    coeff = [dot(row, fixed) for row in rows]
    return sum(map(abs, coeff)), tuple(1 if z >= 0 else -1 for z in coeff)


def certify(n, top_l, top_r, rows, columns):
    left, ls, t = graft(top_l, rows, n)
    right, rs, u = graft(top_r, columns, n)
    mat = []
    for a, b in ls:
        row = []
        for c, d in rs:
            row.append((a & c).bit_count()*(b & d).bit_count()
                       - (a & d).bit_count()*(b & c).bit_count())
        mat.append(row)
    require(all(v == 0 for row in mat[t:] for v in row[u:]))
    tr = list(zip(*mat))
    # Fix the left root by simultaneous sign reversal. Keep every right sign.
    right_options = []
    for y in product((1, -1), repeat=u):
        val, inner_l = opt(y, mat[t:])
        right_options.append((y, val, inner_l))
    best = -1
    tested = 0
    for suffix in product((1, -1), repeat=t-1):
        x = (1,) + suffix
        val_r, inner_r = opt(x, tr[u:])
        weights = [dot(col[:t], x) for col in tr[:u]]
        for y, val_l, inner_l in right_options:
            score = val_r + val_l + dot(weights, y)
            tested += 1
            if score > best:
                best = score
                sx, sy = x + inner_l, y + inner_r
    require(tested == 2**(t+u-1))
    require(best == dot(sx, [dot(row, sy) for row in mat]))
    xorder, yorder = order(left, sx), order(right, sy)
    require(sorted(xorder) == sorted(yorder) == list(range(n)))
    pos = {k: i for i, k in enumerate(yorder)}
    crossings = sum(pos[a] > pos[b] for a, b in combinations(xorder, 2))
    require(n*(n-1)//2 - 2*crossings == best)
    print("n =", n, "top combinations =", tested, "agreement =", best,
          "minimum crossings =", crossings)
    print("L", newick(left)+";")
    print("R", newick(right)+";")
    print("matching", [(k, k) for k in range(n)])
    print("attaining orders", xorder, yorder)
    return crossings


def main():
    for n, (target, *trees) in sorted(SAMPLES.items()):
        answer = certify(n, *trees)
        require(answer == target)
    require(n == 61)
    print(json.dumps({"interval": [str(answer)]*2}))


if __name__ == "__main__":
    main()

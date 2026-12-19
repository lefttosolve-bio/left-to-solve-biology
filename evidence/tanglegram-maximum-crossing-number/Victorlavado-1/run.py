"""Exact tangle crossing number of explicit tanglegrams (integer arithmetic only).

A tanglegram is given as two nested pairs over the labels 0..n-1; equal labels
are matched.  For a pair of labels only the child orders at its two lowest
common ancestors matter, so with a sign per internal vertex (x for the left
tree, y for the right tree, -1 = children exchanged)

    (pairs in the same order) - (pairs in opposite order) = x^T H y,
    H[u][v] = |A&C||B&D| - |A&D||B&C|,

where A, B are the leaf sets of the children of u and C, D those of v.  Hence
crossings(x, y) = (C(n,2) - x^T H y) / 2 and crt = (C(n,2) - G) / 2 with
G = max over all sign vectors of x^T H y.

G is computed exactly: pick rows S and columns T of H that meet every nonzero
entry (checked by assertion).  For fixed signs on S and T the form is linear
in every other sign, so its maximum over them is

    x_S^T H[S,T] y_T + sum_{v not in T} |x_S^T H[S,v]| + sum_{u not in S} |H[u,T] y_T|,

and all 2^|S| * 2^|T| sign choices on S and T are enumerated.
"""
import itertools
import json
import sys

import numpy as np


def parse(tree, n):
    """Children leaf sets (as 0/1 rows) of every internal vertex, in post-order."""
    left, right = [], []

    def rec(t):
        if isinstance(t, int):
            v = np.zeros(n, dtype=np.int64)
            assert 0 <= t < n
            v[t] = 1
            return v
        assert len(t) == 2, "vertex is not binary"
        a, b = rec(t[0]), rec(t[1])
        left.append(a)
        right.append(b)
        return a + b

    full = rec(tree)
    assert full.min() == 1 and full.max() == 1, "labels are not exactly 0..n-1"
    assert len(left) == n - 1
    return np.array(left), np.array(right)


def count_leaves(t):
    return 1 if isinstance(t, int) else sum(count_leaves(c) for c in t)


def signed_matrix(L, R):
    n = count_leaves(L)
    assert count_leaves(R) == n
    A, B = parse(L, n)
    C, D = parse(R, n)
    same = (A @ C.T) * (B @ D.T)
    opp = (A @ D.T) * (B @ C.T)
    # every unordered pair of labels is counted once, at its two lowest common ancestors
    assert int(same.sum() + opp.sum()) == n * (n - 1) // 2
    return n, same - opp


def cover(H):
    """Greedy set of rows and columns meeting every nonzero entry of H."""
    nz = H != 0
    S, T = [], []
    while nz.any():
        r, c = nz.sum(axis=1), nz.sum(axis=0)
        if r.max() >= c.max():
            i = int(r.argmax())
            S.append(i)
            nz[i, :] = False
        else:
            j = int(c.argmax())
            T.append(j)
            nz[:, j] = False
    return sorted(S), sorted(T)


def all_signs(k):
    idx = np.arange(1 << k, dtype=np.int64)[:, None]
    return 1 - 2 * ((idx >> np.arange(k, dtype=np.int64)[None, :]) & 1)


def max_agreement(H):
    """G = max of x^T H y over all sign vectors, with maximising x and y."""
    m = H.shape[0]
    S, T = cover(H)
    assert len(S) <= 16 and len(T) <= 16, "cover too large to enumerate"
    rest_r = [u for u in range(m) if u not in S]
    rest_c = [v for v in range(H.shape[1]) if v not in T]
    assert not H[np.ix_(rest_r, rest_c)].any(), "S and T do not cover H"
    xs, ys = all_signs(len(S)), all_signs(len(T))
    colpart = xs @ H[np.ix_(S, rest_c)]            # 2^|S| x free columns
    rowpart = H[np.ix_(rest_r, T)] @ ys.T          # free rows x 2^|T|
    total = xs @ H[np.ix_(S, T)] @ ys.T
    total = total + np.abs(colpart).sum(axis=1)[:, None] + np.abs(rowpart).sum(axis=0)[None, :]
    G = int(total.max())
    i, j = np.unravel_index(int(total.argmax()), total.shape)
    x = np.ones(m, dtype=np.int64)
    y = np.ones(H.shape[1], dtype=np.int64)
    x[S], y[T] = xs[i], ys[j]
    y[rest_c] = np.where(colpart[i] < 0, -1, 1)
    x[rest_r] = np.where(rowpart[:, j] < 0, -1, 1)
    assert int(x @ H @ y) == G
    return G, x, y, len(S), len(T)


def layout(tree, signs):
    """Leaf order after exchanging the children of the vertices with sign -1 (post-order index)."""
    k = [0]

    def rec(t):
        if isinstance(t, int):
            return [t]
        a, b = rec(t[0]), rec(t[1])
        s = signs[k[0]]
        k[0] += 1
        return a + b if s > 0 else b + a

    return rec(tree)


def crossings(order_l, order_r):
    pos = {lab: i for i, lab in enumerate(order_r)}
    seq = [pos[lab] for lab in order_l]
    return sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])


def crt(L, R):
    """Exact tangle crossing number, with one optimal pair of leaf orders."""
    n, H = signed_matrix(L, R)
    G, x, y, s, t = max_agreement(H)
    pairs = n * (n - 1) // 2
    assert (pairs - G) % 2 == 0
    value = (pairs - G) // 2
    ol, orr = layout(L, x), layout(R, y)
    assert crossings(ol, orr) == value, "the reconstructed layout does not attain the minimum"
    return n, value, G, (s, t), ol, orr


def brute(L, R):
    """Minimum over every layout of both trees, by direct counting (tiny n only)."""
    n = count_leaves(L)
    best = None
    for x in itertools.product((1, -1), repeat=n - 1):
        ol = layout(L, x)
        for y in itertools.product((1, -1), repeat=n - 1):
            c = crossings(ol, layout(R, y))
            best = c if best is None else min(best, c)
    return best


def random_tree(labels, rng):
    items = list(labels)
    while len(items) > 1:
        i = rng.randrange(len(items))
        a = items.pop(i)
        j = rng.randrange(len(items))
        b = items.pop(j)
        items.append((a, b))
    return items[0]


def selftest():
    import random
    rng = random.Random(12345)
    for _ in range(60):
        n = rng.randrange(3, 8)
        perm = list(range(n))
        rng.shuffle(perm)
        L, R = random_tree(range(n), rng), random_tree(perm, rng)
        assert crt(L, R)[1] == brute(L, R)


def to_tuple(x):
    return x if isinstance(x, int) else tuple(to_tuple(c) for c in x)


# n: (left tree, right tree); leaves are 0..n-1 and equal labels are matched
WITNESSES = {
    49: (((((((27,25),26),23),((22,24),21)),(((28,31),33),(30,((34,32),29)))),((((44,((47,45),48)),((46,42),43)),(((19,(18,14)),(((17,15),20),16)),((0,(5,(4,6))),((2,3),1)))),((((38,37),40),(((41,39),36),35)),(((9,11),12),((8,(10,7)),13))))),
         ((((((45,31),38),17),((10,24),3)),(((4,25),39),(18,((46,32),11)))),((((20,((41,27),48)),((34,6),13)),(((37,(30,2)),(((23,9),44),16)),((0,(35,(28,42))),((14,21),7)))),((((26,19),40),(((47,33),12),5)),(((15,29),36),((8,(22,1)),43)))))),
    50: ((((((28,29),(23,(22,24))),((21,27),((25,26),20))),((((16,15),((19,10),17)),((13,11),((18,12),14))),(((35,34),((33,39),30)),((31,36),(37,(32,38)))))),((((9,7),((5,8),3)),((2,4),((1,0),6))),(((45,43),(48,(47,41))),(((49,46),(40,42)),44)))),
         (((((19,9),(39,(29,49))),((21,41),((1,11),31))),((((22,2),12),(42,32)),((25,(5,15)),(45,35)))),(((((40,20),10),(0,30)),((8,38),((48,28),18))),((((26,(36,6)),(46,16)),(((23,3),(33,43)),13)),(((47,17),((27,7),37)),((4,14),(24,(34,44)))))))),
    51: (((((((5,4),0),(7,6)),((1,2),3)),(((49,42),((43,44),(48,46))),((50,45),47))),(((((40,(37,38)),(35,39)),(36,(41,34))),((((14,16),8),(13,9)),((11,12),(10,15)))),((((25,32),(30,29)),((26,28),(31,(27,33)))),(((21,19),((23,24),20)),((18,17),22))))),
         (((((((7,41),32),(24,(15,49))),(((43,26),35),((1,18),9))),(16,(33,50))),(((21,4),12),((46,38),29))),(((((30,(5,39)),((13,22),47)),((10,(2,19)),((44,27),36))),(((34,(17,42)),(25,(0,8))),((28,(45,37)),(11,(20,3))))),((23,(40,48)),(31,(14,6)))))),
    52: ((((((9,12),(14,13)),((15,8),(10,11))),(((39,43),(40,36)),((38,41),(37,42)))),((((1,2),(5,7)),((6,3),(4,0))),((((29,35),(32,33)),((28,34),(30,31))),((((48,45),(47,50)),((49,46),(51,44))),(((16,(21,20)),(18,(17,19))),((24,(27,22)),(26,(23,25)))))))),
         (((((31,(18,39)),((3,11),47)),((49,((33,13),20)),(5,(25,41)))),((((8,44),16),(28,((22,36),0))),(((1,9),45),(29,(37,17))))),((((51,(43,27)),((15,35),7)),((26,(50,(14,34))),(6,(21,42)))),((((24,40),48),(19,(4,(12,32)))),((2,(46,38)),(30,(10,23))))))),
    54: ((((((42,(44,39)),(((43,37),41),((38,40),36))),(((2,(3,0)),((4,6),1)),((7,5),8))),((((34,29),32),((31,33),28)),(35,(27,30)))),((((19,(18,21)),(20,(23,22))),((26,25),24)),((((16,15),11),(((13,17),9),((12,10),14))),(((53,(49,50)),((52,47),45)),(51,(46,48)))))),
         (((((((51,33),(42,24)),(15,6)),(((18,0),(27,9)),(45,36))),((14,41),((5,23),(32,50)))),((((19,37),(28,10)),(1,46)),(((47,38),((29,11),(2,20))),(((8,53),(35,26)),(44,17))))),(((49,4),((22,40),(31,13))),((((43,25),(52,34)),(7,16)),((30,21),((12,39),(3,48))))))),
    55: ((((((41,36),(37,(38,34))),((39,(42,35)),((43,33),40))),(((3,(0,5)),(2,4)),((7,(10,1)),(6,(9,8))))),((((((25,27),22),((24,23),26)),((28,(31,30)),(32,29))),(((50,54),(51,(46,45))),(((48,49),53),((52,47),44)))),(((14,(19,12)),((16,20),18)),(((17,21),11),(15,13))))),
         (((((11,(33,22)),(0,44)),(((1,45),((12,34),23)),(((42,20),53),(31,9)))),(((((6,28),(39,17)),50),((36,47),((3,14),25))),((((40,51),29),(7,18)),(((37,15),48),(26,4))))),(((((13,2),46),(35,24)),((30,41),((52,8),19))),((((32,10),(43,54)),21),((49,38),((16,5),27)))))),
    56: (((((((29,31),(30,26)),((25,28),(27,24))),((((32,34),(33,36)),((38,35),(37,39))),(((50,52),(55,54)),((48,49),(51,53))))),((((47,40),(43,45)),((41,46),(44,42))),(((7,4),(6,3)),((5,2),(1,0))))),((((15,8),(10,12)),((11,14),(13,9))),(((21,18),(17,22)),((19,16),(23,20))))),
         ((((((17,33),1),(((9,25),41),49)),((((31,23),7),55),((15,39),47))),(((50,(42,(18,26))),(34,(2,10))),(((43,35),(11,27)),(3,(51,19))))),(((((20,44),52),(36,(28,(4,12)))),(((21,37),45),(((29,13),5),53))),((((14,46),54),((30,(22,6)),38)),((0,(8,48)),((24,(32,16)),40)))))),
    57: ((((((40,47),46),((39,(42,38)),(44,(43,(45,41))))),(((4,0),5),(3,((8,(7,2)),(1,6))))),((((32,(28,36)),(((35,33),29),(34,(37,(30,31))))),(((48,49),53),((((51,50),56),(55,54)),52))),((((22,(20,(25,(26,21)))),(18,19)),(24,(27,23))),((17,13),((((10,12),9),14),(11,(16,15))))))),
         (((((54,(15,45)),((6,25),35)),((((0,18),28),((9,38),48)),((27,(56,47)),((8,17),37)))),(((((20,((40,11),30)),((42,51),((3,32),22))),((52,(23,4)),((43,33),13))),(((39,49),19),(29,(1,10)))),(((16,(7,36)),(55,(26,46))),(((44,34),14),(53,(5,24)))))),((31,(41,12)),(21,(50,2))))),
    58: (((((((32,31),37),((35,38),(34,30))),(36,(33,29))),(((3,(8,4)),(((5,1),6),(0,(2,7)))),((((21,25),(26,24)),((22,27),23)),(20,(19,28))))),(((10,(12,16)),(((18,9),(15,11)),((13,14),17))),(((((40,43),46),(42,(41,45))),(47,(39,44))),((((54,55),52),((51,49),(56,53))),((48,50),57))))),
         (((((17,27),((7,46),(56,37))),(((36,45),((6,16),(26,55))),((57,28),((18,8),(47,38))))),(((31,11),((40,21),(50,1))),((((30,39),(10,0)),(49,20)),((52,23),((33,42),(3,13)))))),((((24,43),((4,14),(34,53))),((35,15),((5,54),(25,44)))),(((29,48),(19,9)),((12,2),((51,22),(32,41))))))),
    62: (((((((36,37),((34,35),(33,32))),(30,31)),(((52,46),((49,48),(51,50))),(53,47))),(((17,21),((15,14),((19,18),(20,16)))),(((9,10),(8,11)),(12,13)))),((((0,1),((7,6),((4,5),(3,2)))),((44,43),((38,39),((40,41),(45,42))))),((((60,61),((58,59),(56,57))),(54,55)),((28,22),((29,25),((26,27),(24,23))))))),
         ((((((37,61),(7,13)),((29,53),(21,45))),((((19,5),59),((35,27),(43,51))),(((8,54),(38,30)),((14,22),(46,0))))),(((16,40),(48,56)),((24,10),(2,32)))),(((((20,6),(36,28)),((44,12),(60,52))),((((3,33),(49,25)),(41,(17,57))),(((15,23),(39,31)),((9,55),(47,1))))),(((42,11),(34,26)),((50,4),(18,58)))))),
}
# values found beforehand; run.py recomputes each one and stops if any differs
EXPECTED = {'49': 533, '50': 561, '51': 575, '52': 598, '54': 660, '55': 680, '56': 713, '57': 722, '58': 754, '62': 872}
PRIMARY = 56


def newick(t):
    return str(t) if isinstance(t, int) else "(" + ",".join(newick(c) for c in t) + ")"


if __name__ == "__main__":
    selftest()
    print(json.dumps({"selftest": "exact method equals brute force over all layouts on 60 random tanglegrams with 3 to 7 leaves"}))
    for n in sorted(WITNESSES):
        L, R = WITNESSES[n]
        m, value, G, cov, order_l, order_r = crt(L, R)
        assert m == n and value == EXPECTED[str(n)], (n, value)
        print(json.dumps({"n": n, "crt": value, "max_agreement": G, "pairs": n * (n - 1) // 2,
                          "enumerated_signs": cov, "left": newick(L) + ";", "right": newick(R) + ";",
                          "matching": "label i on the left to label i on the right",
                          "optimal_left_order": order_l, "optimal_right_order": order_r}))
    v = str(EXPECTED[str(PRIMARY)])
    print(json.dumps({"interval": [v, v]}))

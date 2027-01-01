"""Two 40-leaf pairs, a sharp grid theorem and the shortest rate examples.
By sturdy4days with Codex (gpt-6.3-astra), CC BY-SA 4.0.
Python 3.12 + NumPy, no files or network. The final interval concerns the
two printed witnesses. The unrestricted upper proof is in the README.
"""

import json
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, gcd

import numpy as np

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")


def leaves(t):
    return (t,) if isinstance(t, int) else leaves(t[0]) + leaves(t[1])


def layouts(t):
    if isinstance(t, int):
        yield (t,)
        return
    a, b = t
    for x in layouts(a):
        for y in layouts(b):
            yield x + y
            yield y + x


def best_order(graft, rank):
    if isinstance(graft, int):
        return 0, (graft,)
    u, a = best_order(graft[0], rank)
    v, b = best_order(graft[1], rank)
    z = sum(rank[x] > rank[y] for x in a for y in b)
    return min((u + v + z, a + b), (u + v + len(a) * len(b) - z, b + a))


def shared(top, grafts):
    labels = sorted(leaves(top))
    assert labels == list(range(len(labels)))
    assert all(sorted(leaves(t)) == labels for t in grafts)

    def score(order):
        rank = {x: i for i, x in enumerate(order)}
        pieces = [best_order(t, rank) for t in grafts]
        return sum(z for z, _ in pieces), order, [v for _, v in pieces]

    return min(map(score, layouts(top)))


def map_tree(t, f):
    if isinstance(t, int):
        return f(t)
    return tuple(map_tree(c, f) for c in t)


@cache
def shapes(n):
    """Unordered shapes, leaves numbered left to right in one reference order."""
    if n == 1:
        return [0]
    out = []
    for i in range(1, n // 2 + 1):
        for j, a in enumerate(shapes(i)):
            for b in shapes(n - i)[j if 2 * i == n else 0 :]:
                out.append((a, map_tree(b, lambda x, offset=i: x + offset)))
    return out


def splits(t):
    out = []

    def visit(t):
        if isinstance(t, int):
            return 1 << t
        a, b = map(visit, t)
        out.append((a, b))
        return a | b

    visit(t)
    return out


@cache
def universe(n):
    """All unordered splits of all nonempty label subsets and all top signs."""
    choices = [[] for _ in range(1 << n)]
    parts = []
    for s in range(1, 1 << n):
        a = (s - 1) & s
        while a > (s ^ a):
            choices[s].append(len(parts))
            parts.append((a, s ^ a))
            a = (a - 1) & s
    # Fix the first postorder sign. A complete reversal preserves every cost.
    h = 1 << (n - 2)
    S = np.ones((n - 1, h), dtype=np.int16)
    for j in range(n - 2):
        S[j + 1] = 1 - 2 * ((np.arange(h) >> j) & 1)
    pc = np.array([i.bit_count() for i in range(1 << n)], dtype=np.int16)
    return choices, parts, np.array(parts).T, pc, S


def table(n, t):
    _, _, (a, b), pc, S = universe(n)
    coeff = np.column_stack(
        [pc[a & x] * pc[b & y] - pc[b & x] * pc[a & y] for x, y in splits(t)]
    )
    cost = (pc[a] * pc[b])[:, None] - np.abs(coeff @ S)
    assert np.all(cost >= 0) and not np.any(cost & 1)
    return cost // 2


def optimize(n, fees):
    """Maximize an additive split fee. Reduced losses telescope down a tree."""
    choices, parts, *_ = universe(n)
    local = fees.tolist()
    v = [0] * (1 << n)
    for s, ids in enumerate(choices):
        for i in ids:
            a, b = parts[i]
            local[i] += v[a] + v[b]
            v[s] = max(v[s], local[i])
    return v, local


def profiles(n, cost, v, local, budget):
    choices, parts, *_ = universe(n)
    zero = np.zeros(cost.shape[1], dtype=np.int16)

    def gen(s, room):
        if not s & (s - 1):
            yield room, zero
            return
        for i in choices[s]:
            rem = room - (v[s] - local[i])
            if rem >= 0:
                a, b = parts[i]
                for left, p in gen(a, rem):
                    for right, q in gen(b, left):
                        yield right, p + q + cost[i]

    full = (1 << n) - 1
    P = np.stack([p for _, p in gen(full, budget)])
    return np.unique(P, axis=0)


def weights(n):
    # Word bits are numbered from the low end. The fixed first sign
    # in the postorder traversal has no bit.
    def at(t):
        def bit(j):
            return (t >> j) & 1

        if n == 7:
            return 5 if bit(0) == bit(4) else 4
        if n == 9:
            return 7 if bit(0) == bit(2) == bit(4) else 4
        assert n == 10
        if bit(2) != bit(6):
            return 6
        return 11 if bit(1) == bit(5) else 1

    return np.array([at(j) for j in range(1 << (n - 2))], dtype=np.int64)


def sub(a, t, b):
    if not t:
        return a
    return tuple(x - t * y for x, y in zip(a, b))


def echelon(rows):
    # Apply only integral changes of spanning family, preserving the Z-span.
    rows = [tuple(map(int, row)) for row in rows]
    basis = []
    for j in range(len(rows[0])):
        q = [row for row in rows if row[j]]
        if not q:
            continue
        rows = [row for row in rows if not row[j]]
        a = q.pop()
        while q:
            b = q.pop()
            while b[j]:
                a, b = b, sub(a, a[j] // b[j], b)
            rows.append(b)
        if a[j] < 0:
            a = tuple(-x for x in a)
        basis = [(i, sub(r, r[j] // a[j], a)) for i, r in basis]
        basis.append((j, a))
    assert not any(map(any, rows))
    return basis


class Lattice:
    def __init__(self, P, w):
        self.h = P.shape[1]
        self.base = tuple(map(int, P[0]))
        self.rows = echelon(P - P[0])
        self.w = tuple(map(int, w))
        self.count = Counter()
        # Before row r, all accessible values at each coordinate are
        # congruent modulo the gcd of the remaining coefficients.
        self.div = [[0] * self.h for _ in range(len(self.rows) + 1)]
        for r in reversed(range(len(self.rows))):
            i, a = self.rows[r]
            assert (
                not any(a[:i])
                and a[i] > 0
                and sum(v * t for v, t in zip(self.w, a)) == 0
            )
            self.div[r] = [gcd(x, y) for x, y in zip(a, self.div[r + 1])]
        assert all(
            not any(self.reduce(sub(tuple(map(int, row)), 1, self.base))) for row in P
        )

    def reduce(self, row):
        for j, b in self.rows:
            if row[j] < 0 or row[j] >= b[j]:
                row = sub(row, row[j] // b[j], b)
        return row

    def witness(self, x, unused, r=0):
        self.count[r] += 1
        w = self.w
        pivot = self.rows[r][0] if r < len(self.rows) else self.h
        # Also subtract all determined coordinates at or after the pivot.
        for j, d in enumerate(self.div[r]):
            if d:
                unused -= w[j] * (x[j] % d)
            else:
                if x[j] < 0:
                    return None
                unused -= w[j] * x[j]
            if unused < 0:
                return None
        if pivot == self.h:
            assert unused == 0
            return x
        _, b = self.rows[r]
        assert b[pivot] == self.div[r][pivot]
        total = sum(v * g for v, g in zip(w, x))
        for t in range(unused // (w[pivot] * b[pivot]) + 1):
            y = sub(x, x[pivot] // b[pivot] - t, b)
            z = self.witness(y, total, r + 1)
            if z is not None:
                return z
        return None


def short_tuples(P, loss, k, q, budget):
    # Each 16-bit digit contains one coordinate. Its high bit tests
    # comparison with q after adding the same offset to all digits.
    def pack(row):
        return sum(int(x) << (16 * j) for j, x in enumerate(row))

    assert k <= 5 and 0 <= q < 32768 and 0 <= P.min() and k * int(P.max()) < 32768
    group = sorted((int(d), pack(p)) for d, p in zip(loss, P) if d <= budget)
    ones = pack([1] * P.shape[1])
    flag = 32768 * ones
    count = 0

    def visit(left, j, remaining, value):
        nonlocal count
        if not left:
            count += 1
            assert ((value + (32768 - q) * ones) & flag) != flag
            return
        for a in range(j, len(group)):
            d, v = group[a]
            if d * left > remaining:
                break
            visit(left - 1, a, remaining - d, value + v)

    visit(k, 0, budget, 0)
    return count


# Newick without commas, one digit per leaf. A leading factor repeats a tree.
EXAMPLES = {
    (
        10,
        97,
        4,
    ): "(((93)((71)(62)))((80)(54))) (((93)(61))(((80)(52))(74))) (((94)(60))((82)((71)(53)))) ((((90)(62))(74))((81)(53)))",
    (2, 0, 1): "(01)",
    (3, 0, 1): "((20)1)",
    (3, 0, 2): "((20)1) ((10)2)",
    (4, 1, 1): "((31)(20))",
    (4, 1, 2): "((31)(20)) ((21)(30))",
    (5, 2, 1): "((4(21))(30))",
    (5, 2, 2): "((40)(3(21))) (((40)2)(31))",
    (5, 2, 3): "((4(21))(30)) ((40)(3(21))) (((40)2)(31))",
    (5, 2, 4): "((41)(3(20))) ((40)(3(21))) ((4(20))(31)) (((41)2)(30))",
    (6, 4, 1): "(((51)3)(4(20)))",
    (6, 4, 2): "((5(30))(4(21))) (((51)3)((40)2))",
    (6, 4, 3): "((5(21))(4(30))) (((50)2)(4(31))) (((51)3)((40)2))",
    (6, 4, 4): "((5(21))(4(30))) ((5(20))(4(31))) (((51)3)((40)2)) (((50)3)((41)2))",
    (
        7,
        8,
        11,
    ): "((6(4(20)))(5(31))) 2*(((60)2)(5(4(31)))) (((60)3)(5(4(21)))) (((61)2)(5(4(30)))) 2*((6((41)2))((50)3)) 2*((6((40)3))((51)2)) (((61)3)(5((40)2))) ((((61)3)4)((50)2))",
    (
        7,
        8,
        16,
    ): "2*((6(4(31)))(5(20))) 2*((6((41)2))(5(30))) (((61)3)(5(4(20)))) 2*(((60)3)(5(4(21)))) 2*(((60)2)(5((41)3))) 2*((6((40)3))((51)2)) (((61)3)(5((40)2))) 2*(((61)2)(5((40)3))) 2*((((60)2)4)((51)3))",
    (7, 10, 1): "(((62)4)((5(30))1))",
    (7, 10, 2): "(((61)(30))((52)4)) ((6(31))((50)(42)))",
    (7, 10, 3): "((6(42))((50)(31))) (((61)(40))((52)3)) (((60)3)((52)(41)))",
    (
        7,
        10,
        4,
    ): "((62)(((50)4)(31))) (((62)(30))(5(41))) (((6(31))(50))(42)) (((61)(40))((52)3))",
    (
        7,
        10,
        5,
    ): "(((61)(30))((52)4)) ((6(31))((50)(42))) ((6(42))((50)(31))) (((61)(40))((52)3)) (((60)3)((52)(41)))",
    (
        7,
        10,
        6,
    ): "(((62)3)((51)(40))) (((62)(30))(5(41))) ((((60)4)(52))(31)) (((61)(5(30)))(42)) (((61)4)((50)(32))) (((61)(40))((52)3))",
    (
        7,
        10,
        7,
    ): "((6(32))((50)(41))) (((6(40))(31))(52)) (((62)4)((50)(31))) (((62)(30))(5(41))) ((62)(((50)3)(41))) ((6(30))((51)(42))) (((62)(40))((51)3))",
    (
        7,
        10,
        8,
    ): "((6(32))((50)(41))) ((6(41))((50)(32))) ((6(31))((52)(40))) (((62)(30))(5(41))) (((60)4)((52)(31))) (((60)(31))((52)4)) (((61)(40))((52)3)) (((60)3)((51)(42)))",
    (
        7,
        10,
        9,
    ): "((6(42))((51)(30))) (((60)(31))(5(42))) (((62)(30))(5(41))) (((62)(31))(5(40))) ((6(31))((50)(42))) (((62)3)((50)(41))) (((61)(40))((52)3)) (((60)4)((51)(32))) (((60)3)((51)(42)))",
    (
        7,
        10,
        10,
    ): "((62)((5(40))(31))) ((6(41))((52)(30))) (((62)(30))(5(41))) (((60)((52)4))(31)) (((6(31))(50))(42)) (((62)3)((50)(41))) (((61)(42))(5(30))) ((((61)3)(40))(52)) (((61)(40))((52)3)) (((60)3)((51)(42)))",
    (
        7,
        10,
        11,
    ): "((6(32))((50)(41))) ((6(41))((50)(32))) ((6(31))((52)(40))) (((62)(30))(5(41))) (((60)4)((52)(31))) (((60)(31))((52)4)) 2*(((61)(40))((52)3)) (((60)3)((51)(42))) ((6(42))((50)(31))) (((60)3)((52)(41)))",
    (
        7,
        10,
        12,
    ): "(((62)4)((51)(30))) ((6(32))((50)(41))) ((6(41))((50)(32))) ((6(31))((52)(40))) (((61)(30))((52)4)) ((6(30))((52)(41))) (((62)(31))(5(40))) (((61)(42))(5(30))) (((61)(40))((52)3)) (((60)4)((51)(32))) (((60)(32))((51)4)) (((60)(42))((51)3))",
    (8, 22, 1): "(((73)(51))((60)(42)))",
    (8, 22, 2): "(((72)(50))((63)(41))) (((71)(42))((60)(53)))",
    (8, 22, 3): "(((73)(51))((60)(42))) (((72)(50))((63)(41))) (((71)(42))((60)(53)))",
    (8, 22, 4): "2*(((72)(50))((63)(41))) 2*(((71)(42))((60)(53)))",
    (
        8,
        22,
        5,
    ): "(((73)(51))((60)(42))) 2*(((72)(50))((63)(41))) 2*(((71)(42))((60)(53)))",
    (
        8,
        22,
        6,
    ): "(((73)(41))((62)(50))) (((73)(40))((62)(51))) (((72)(50))((63)(41))) (((71)(52))((60)(43))) (((70)(53))((61)(42))) (((71)(42))((60)(53)))",
    (
        8,
        22,
        7,
    ): "(((73)(51))((60)(42))) (((73)(41))((62)(50))) (((72)(51))((60)(43))) (((72)(50))((63)(41))) (((72)(40))((61)(53))) (((70)(53))((61)(42))) (((71)(42))((60)(53)))",
    (
        8,
        22,
        8,
    ): "(((72)(51))((63)(40))) (((73)(51))((60)(42))) (((73)(41))((62)(50))) (((72)(50))((63)(41))) (((72)(40))((61)(53))) (((70)(53))((61)(42))) (((71)(42))((60)(53))) (((70)(43))((61)(52)))",
    (
        9,
        39,
        76,
    ): "7*((8(52))((7(30))(6(41)))) 7*(((8(31))(6(40)))(7(52))) 3*((8(50))((7(32))(6(41)))) (((8(32))(6(51)))(7(40))) 3*(((8(40))(6(32)))(7(51))) 7*((8(41))((7(32))(6(50)))) 2*(((8(31))(6(42)))(7(50))) 6*(((8(30))(6(52)))(7(41))) 2*((8(31))((7(40))(6(52)))) 7*(((82)4)(((70)5)((61)3))) 7*(((81)5)(((70)4)((62)3))) 3*((((80)4)((62)5))((71)3)) ((((82)3)((70)5))((61)4)) 7*((((80)3)((61)5))((72)4)) (((82)3)(((70)4)((61)5))) 4*((((82)3)((60)4))((71)5)) ((((81)3)((70)4))((62)5)) 2*(((80)4)(((72)3)((61)5))) ((((80)5)((62)3))((71)4)) 2*((((80)5)((61)4))((72)3)) 2*((((81)3)((70)5))((62)4))",
    (
        10,
        97,
        48,
    ): "(((94)((82)(51)))((73)(60))) (((92)(50))((84)((73)(61)))) (((94)((71)(63)))((80)(52))) 2*(((94)(61))(((82)(50))(73))) 2*(((93)((72)(60)))((84)(51))) (((93)((74)(50)))((82)(61))) 2*(((93)(51))((84)((72)(60)))) 2*(((92)((74)(51)))((83)(60))) ((((91)(62))(84))((70)(53))) (((92)(60))((84)((71)(53)))) (((93)(50))(((82)(61))(74))) 2*(((94)(50))((82)((73)(61)))) ((((91)(62))(83))((70)(54))) (((93)((80)(62)))((71)(54))) (((93)((71)(54)))((80)(62))) (((93)((70)(64)))((81)(52))) (((92)((80)(64)))((71)(53))) 2*(((94)((70)(62)))((81)(53))) 2*(((91)(54))((83)((70)(62)))) 2*(((90)(64))((83)((71)(52)))) (((93)((80)(52)))((71)(64))) (((91)(52))((83)((70)(64)))) 2*((((91)(62))(73))((80)(54))) 2*(((90)(63))((84)((71)(52)))) 2*(((91)(63))(((80)(52))(74))) (((91)(62))((84)((70)(53)))) 2*((((91)(64))(72))((80)(53))) (((90)(53))((82)((71)(64)))) ((((90)(52))(84))((71)(63))) 2*((((90)(52))(73))((81)(64))) ((((91)(53))(82))((70)(64))) 2*(((92)((71)(53)))((80)(64))) 2*((((90)(54))(72))((81)(63)))",
}


# Reorder sign words before pivoting. These are speed hints only.
FIRST = {
    8: [21, 29, 1, 19, 18, 10, 22, 2, 31, 28, 30, 15, 0, 13, 7, 24],
    9: [30, 21, 5, 16, 28, 24, 6, 8, 7, 13, 20, 2, 10, 9, 4, 27],
    10: [0, 31, 4, 2, 21, 14, 25, 30, 15, 18, 20, 10, 5, 23, 3, 13],
}


def exclude(P, w, L, cases, index):
    """Try all multisets of positive losses, allowing lattice moves for free.
    For each (k, q, cap) rule out k grafts attaining at least q.
    cap=None is the periodic case with no restriction on the number of losses.
    """
    if P.shape[1] == 32:
        J = FIRST[index] + [i for i in range(32) if i not in FIRST[index]]
        assert sorted(J) == list(range(32))
        P, w = P[:, J], w[J]
    X = Lattice(P[L == 0], w)
    weight = X.w
    peak = sum(t * x for t, x in zip(X.base, weight))
    total = sum(weight)
    gens = sorted(
        {
            (int(d), X.reduce(sub(tuple(map(int, p)), 1, X.base)))
            for p, d in zip(P, L)
            if d
        }
    )

    def word(v):
        return sum((x & 1) << j for j, x in enumerate(v))

    # Weighted distance to the parity projection of the lattice.
    span = {0}
    for _, r in X.rows:
        z = word(r)
        span |= {a ^ z for a in span}

    @cache
    def dist(y):
        return min(
            sum(t for j, t in enumerate(weight) if (a ^ y) >> j & 1) for a in span
        )

    delta = [word(v) for _, v in gens]
    discount = min(
        [Fraction(1)]
        + [Fraction(d, dist(y)) for (d, _), y in zip(gens, delta) if dist(y) > d]
    )
    num, den = discount.numerator, discount.denominator

    def search(x, par, slack, cap, start):
        if den * slack < num * dist(par):
            return
        assert X.witness(x, slack) is None
        if cap == 0:
            return
        for j in range(start, len(gens)):
            d, r = gens[j]
            if d > slack:
                break
            par1 = par ^ delta[j]
            if den * (slack - d) >= num * dist(par1):
                search(
                    sub(x, -1, r), par1, slack - d, None if cap is None else cap - 1, j
                )

    for k, q, cap in cases:
        slack = k * peak - q * total
        assert slack >= 0
        x = X.reduce(tuple(k * a - q for a in X.base))
        search(x, word(x), slack, cap, 0)
    return len(X.rows), len(gens), sum(X.count.values())


BETA = [
    None,
    None,
    Fraction(0),
    Fraction(1, 2),
    Fraction(3, 2),
    Fraction(11, 4),
    Fraction(19, 4),
    Fraction(41, 6),
    Fraction(41, 4),
    Fraction(252, 19),
    Fraction(821, 48),
]
TOP = [None, None, 0, 0, 1, 2, 4, 10, 22, 39, 97]
PERIOD = [None, None, 1, 2, 2, 4, 4, 12, 8, 76, 48]


def principal(m, k):
    """Target shared cost on the indicated top, for m<=8."""
    x = int(k * BETA[m])
    if m == 5 and k % 4 == 3:
        return x - 1
    if m == 7:
        return x - (0 if k % 12 in (0, 2, 8) else 2 if k % 12 in (5, 11) else 1)
    if m == 8 and k % 8 in (1, 4, 5):
        return x - 1
    assert 2 <= m <= 8
    return x


def target(m, k):
    return principal(m, k) + int(m == 7 and k in (11, 16))


def example(m, i, k):
    def parse(s):
        it = iter(s)

        def subtree():
            c = next(it)
            if c.isdigit():
                return int(c)
            assert c == "("
            t = (subtree(), subtree())
            assert next(it) == ")"
            return t

        t = subtree()
        assert next(it, None) is None
        return t

    out = []
    for chunk in EXAMPLES[m, i, k].split():
        factor, sep, tree = chunk.partition("*")
        n = int(factor) if sep else 1
        assert n > 0
        out.extend([parse(tree if sep else factor)] * n)
    assert len(out) == k and all(sorted(leaves(t)) == list(range(m)) for t in out)
    return out


def verify_examples(m):
    index = TOP[m]
    period = PERIOD[m]
    best = BETA[m]
    top = shapes(m)[index]
    totals = []
    for k in range(1, period + 1) if m <= 8 else [period]:
        value = shared(top, example(m, index, k))[0]
        if m <= 8:
            assert value == principal(m, k)
        if k == period:
            assert value == best * period
        totals.append(value)
    if m == 7:
        for k in (11, 16):
            assert shared(shapes(m)[8], example(m, 8, k))[0] == target(m, k)
    print(
        "width", m, "top", index, "period", period, "shared scores", totals, flush=True
    )


def tests(m, i, M, W):
    """Return tuples (k, target+1, maximum number of positive losses).
    On other tops test all k not already settled by the mean.
    """
    if m >= 9:
        return []
    cases = []
    if i == TOP[m]:
        for k in range(1, PERIOD[m] + 1):
            q = principal(m, k) + 1
            if k * M >= q * W:
                cases.append((k, q, None))
    elif m in (5, 7, 8):
        gap = BETA[m] - Fraction(M, W)
        assert gap > 0
        # target+1 > k*beta - 2. Larger k are settled by this gap.
        k = 1
        while k * gap < 2:
            q = target(m, k) + 1
            if k * M >= q * W:
                cases.append((k, q, k))
            k += 1
    return cases


def minimum_period(m, P):
    if m != 9:
        assert m in (7, 8) or BETA[m].denominator == PERIOD[m]
        return
    # Project the zero-loss profiles onto one linear form modulo 16.
    a = [0, 1, 2, 15, 8, 11, 8, 1, 2, 15, 2, 13, 4, 1, 0, 15, 8, 4, 4, 0, 12, 2]
    x = P[:, : len(a)] @ np.array(a, dtype=np.int64)
    c = int(x[0]) % 16
    assert len(P) == 192 and np.all(x % 16 == c)
    assert c == 4 and sum(a) == 128
    print("width 9 residue", c, "mask sum", sum(a), "modulus", 16)


def four_grafts(i, A, v, scores):
    # Exclude a cost of 68 with four ten-leaf grafts. Both the
    # uniform and weighted budgets must hold for each single graft.
    M = v[-1]
    budget = 4 * M - 68 * 256
    if budget < 0:
        return
    P = profiles(10, A, v, scores, budget)
    if i == 97:
        w = weights(10)
        high = optimize(10, A @ w)[0][-1]
        assert high == 26272 and int(sum(w)) == 1536
        P = P[P @ w >= 68 * 1536 - 3 * high]
    masks = {90: [1, 4, 8, 16], 96: [1, 2, 4, 8], 97: [2, 4, 32, 64]}[i]
    # Add the costs on words agreeing at the four specified places.
    y = np.array(
        [sum(((t & m) != 0) << j for j, m in enumerate(masks)) for t in range(256)]
    )
    assert np.bincount(y).tolist() == [16] * 16
    G = np.column_stack([P[:, y == j].sum(axis=1) for j in range(16)])
    X = np.unique(G, axis=0)
    trials = short_tuples(X, M - X.sum(axis=1), 4, 68 * 16, budget)
    print(
        "ten-leaf top", i, "profiles, types, trials", len(P), len(X), trials, flush=True
    )


def prove(m):
    rate = BETA[m]
    shape_count = len(shapes(m))
    assert shape_count == [0, 1, 1, 1, 2, 3, 6, 11, 23, 46, 98][m]
    verify_examples(m)
    short = 0
    for i, t in enumerate(shapes(m)):
        A = table(m, t)
        w = np.ones(A.shape[1], dtype=np.int64)
        v, scores = optimize(m, A.sum(1))
        if m == 10:
            four_grafts(i, A, v, scores)
        if v[-1] > rate * A.shape[1]:
            assert i == TOP[m] and m in (7, 9, 10)
            w = weights(m)
            assert np.min(w) >= 1 and np.max(w) <= 11
            v, scores = optimize(m, A @ w)
        W = int(w.sum())
        M = v[-1]
        assert M <= W * rate
        if i == TOP[m]:
            assert M == W * rate
        elif m >= 7:
            assert M < W * rate
        cases = tests(m, i, M, W)
        if m == 9 and i == TOP[m]:
            P = profiles(m, A, v, scores, 0)
            assert np.all(P @ w == M)
            minimum_period(m, P)
        elif i == TOP[m]:
            minimum_period(m, None)
        if not cases:
            continue
        budget = max(k * M - q * W for k, q, _ in cases)
        P = profiles(m, A, v, scores, budget)
        L = M - P @ w
        assert min(L) == 0 and max(L) <= budget
        long = []
        for k, q, cap in cases:
            if cap is not None and (i <= 7 or (i, k) == (9, 4)):
                assert m == 7
                short += short_tuples(P, L, k, q, k * M - q * W)
            else:
                long.append((k, q, cap))
        if long:
            if i == TOP[m]:
                T = Lattice(P[L == 0], w)
                r = PERIOD[m]
                assert not any(T.reduce(tuple(r * x - int(r * rate) for x in T.base)))
            counts = exclude(P, w, L, long, i)
            print(
                "top",
                i,
                "max/weight",
                M,
                W,
                "profiles",
                len(P),
                "lattice (rank, generators, visits)",
                counts,
                "excluded graft counts",
                [k for k, q, _ in long],
                flush=True,
            )
    print("rate", str(rate), "shapes", shape_count, "direct tuples", short, flush=True)


N = 40
LEFT = [
    [[[[7, 2], [4, 1]], [[6, 3], [5, 0]]], [[[15, 11], [12, 8]], [[14, 9], [13, 10]]]],
    [
        [[[23, 18], [21, 16]], [[22, 17], [20, 19]]],
        [
            [[[31, 26], [29, 24]], [[30, 25], [28, 27]]],
            [[[39, 32], [36, 35]], [[38, 33], [37, 34]]],
        ],
    ],
]
RIGHT = [
    [
        [[[32, [16, 0]], [24, 8]], [[33, [17, 1]], [25, 9]]],
        [[[34, 2], [[26, 10], 18]], [[35, 3], [[27, 11], 19]]],
    ],
    [
        [[[36, [20, 12]], [28, 4]], [[37, [21, 13]], [29, 5]]],
        [[[38, 14], [30, [22, 6]]], [[39, 15], [31, [23, 7]]]],
    ],
]


def split(tree, groups):
    """The split at each internal vertex, and the vertices above the blocks."""
    branches = {}
    whole = set()
    upper = []

    def visit(t, i):
        if type(t) is int:
            return frozenset([t])
        a, b = t
        x, y = visit(a, 2 * i), visit(b, 2 * i + 1)
        assert x.isdisjoint(y)
        branches[i] = (x, y)
        z = x | y
        if z in groups:
            whole.add(z)
        if len(z) > len(groups[0]):
            upper.append(i)
        return z

    assert visit(tree, 1) == frozenset(range(N))
    assert whole == set(groups) and len(upper) == len(groups) - 1
    assert len(branches) == N - 1
    return branches, sorted(upper)


def coefficients(left, right, X, Y):
    H = {}
    pairs = 0
    for i, (a, b) in left.items():
        for j, (c, d) in right.items():
            plus = len(a & c) * len(b & d)
            minus = len(a & d) * len(b & c)
            if i not in X and j not in Y:
                assert plus + minus == 0
            if i in X and j in Y:
                assert plus == minus
            H[i, j] = plus - minus
            pairs += plus + minus
    assert pairs == comb(N, 2)
    return H


def direct_score(upper, free, matrix):
    # Each component has its own simultaneous reversal. Fix its upper root
    # to +1, count both orientations, and recover one maximizing assignment.
    assert upper[0] == 1 and free
    best = -1
    ways = 0
    for bits in product((1, -1), repeat=len(upper) - 1):
        signs = dict(zip(upper, (1,) + bits))
        values = {j: sum(signs[i] * matrix[i, j] for i in upper) for j in free}
        score = sum(map(abs, values.values()))
        if score > best:
            best, ways = score, 0
            witness = signs, {j: 1 if v >= 0 else -1 for j, v in values.items()}
        if score == best:
            ways += 2 << sum(v == 0 for v in values.values())
    return best, ways, witness


def layout(t, signs, i=1):
    if type(t) is int:
        return [t]
    a, b = layout(t[0], signs, 2 * i), layout(t[1], signs, 2 * i + 1)
    return a + b if signs[i] > 0 else b + a


def exact(L, R, r, c):
    assert r * c == 40
    rows = [frozenset(range(c * i, c * i + c)) for i in range(r)]
    cols = [frozenset(range(j, N, c)) for j in range(c)]
    left, X = split(L, rows)
    right, Y = split(R, cols)
    H = coefficients(left, right, X, Y)
    a, u, (x, lower_right) = direct_score(X, sorted(set(right) - set(Y)), H)
    b, v, (y, lower_left) = direct_score(
        Y, sorted(set(left) - set(X)), {(j, i): w for (i, j), w in H.items()}
    )
    if r == 5:
        assert (a, u, b, v) == (36, 2560, 40, 2048)
    else:
        assert (a, b) == (30, 46)
    print("upper sign maxima and multiplicities", a, u, b, v)
    orders = [layout(L, x | lower_left), layout(R, y | lower_right)]
    rank = {k: i for i, k in enumerate(orders[1])}
    minimum = sum(rank[i] > rank[j] for i, j in combinations(orders[0], 2))
    assert sorted(orders[0]) == sorted(orders[1]) == list(range(N))
    assert 2 * minimum + a + b == comb(N, 2)
    return minimum, u * v, orders


def newick(t):
    return str(t) if type(t) is int else "(" + newick(t[0]) + "," + newick(t[1]) + ")"


def other_pair():
    p, q = shapes(4)[1], shapes(10)[97]
    rows = example(10, 97, 4)
    cols = example(4, 1, 2) * 5
    assert shared(q, rows)[0] == 67 and shared(p, cols)[0] == 15
    ltree = map_tree(p, lambda i: map_tree(rows[i], lambda j: 10 * i + j))
    rtree = map_tree(q, lambda j: map_tree(cols[j], lambda i: 10 * i + j))
    return ltree, rtree


def witness(L, R, r, c):
    value, multiplicity, attaining = exact(L, R, r, c)
    assert value == 352
    print(
        json.dumps(
            {
                "grid": [r, c],
                "L": newick(L) + ";",
                "R": newick(R) + ";",
                "matching": list(range(N)),
                "layout": attaining,
                "ways": multiplicity,
            }
        )
    )
    return value


if __name__ == "__main__":
    value = witness(LEFT, RIGHT, 5, 8)
    assert witness(*other_pair(), 4, 10) == value
    for m in range(2, 11):
        prove(m)
    print(json.dumps({"interval": [str(value), str(value)]}))

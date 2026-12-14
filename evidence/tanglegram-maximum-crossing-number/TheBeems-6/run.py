"""Verify exact minimum crossing numbers of explicit tanglegrams."""

import ast
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import numpy as np
import json
from math import comb


def parse_tree(newick, n):
    tree = ast.literal_eval(newick.rstrip(";"))
    labels = []

    def visit(node):
        if type(node) is int:
            labels.append(node)
        else:
            if not isinstance(node, tuple) or len(node) != 2:
                raise ValueError("Every internal node must have two children")
            for child in node:
                visit(child)

    visit(tree)
    if sorted(labels) != list(range(n)):
        raise ValueError("Each label from 0 through n-1 must occur once")
    return tree


def splits(tree):
    """Return postorder child label sets and the root's complete label set."""
    nodes = []

    def visit(node):
        if isinstance(node, int):
            return 1 << node
        left, right = map(visit, node)
        nodes.append((left, right))
        return left | right

    mask = visit(tree)
    return nodes, mask


def signed_factors(left_nodes, right_nodes):
    factors = []
    pairs = 0
    for i, (a, b) in enumerate(left_nodes):
        for j, (c, d) in enumerate(right_nodes, len(left_nodes)):
            ac, ad = (a & c).bit_count(), (a & d).bit_count()
            bc, bd = (b & c).bit_count(), (b & d).bit_count()
            pairs += ac * bd + ad * bc
            weight = ac * bd - ad * bc
            if weight:
                factors.append(((i, j), (weight, -weight, -weight, weight)))
    return factors, pairs


def maximize(factors):
    """Eliminate variables by exact maximization over their two signs."""
    constant = 0
    trace = []
    widest = 0

    while factors:
        neighborhoods = {}
        for scope, table in factors:
            for var in scope:
                neighborhoods.setdefault(var, set()).update(scope)
        var = min(neighborhoods, key=lambda x: (len(neighborhoods[x]), x))
        neighbors = tuple(sorted(neighborhoods[var] - {var}))
        widest = max(widest, len(neighbors))
        positions = {x: i for i, x in enumerate(neighbors)}

        affected = []
        unaffected = []
        for scope, table in factors:
            if var not in scope:
                unaffected.append((scope, table))
                continue
            projection = [
                (positions[x], i) for i, x in enumerate(scope) if x != var
            ]
            affected.append((projection, 1 << scope.index(var), table))

        best_scores = []
        choices = bytearray()
        for bits in range(1 << len(neighbors)):
            positive = negative = 0
            for projection, flip_bit, table in affected:
                index = sum(((bits >> p) & 1) << q for p, q in projection)
                positive += table[index]
                negative += table[index | flip_bit]
            best_scores.append(max(positive, negative))
            choices.append(negative > positive)

        minimum = min(best_scores)
        constant += minimum
        if max(best_scores) != minimum:
            unaffected.append((neighbors, tuple(s - minimum for s in best_scores)))
        factors = unaffected
        trace.append((var, neighbors, choices))

    flips = {}
    for var, neighbors, choices in reversed(trace):
        # A variable absent from all remaining nonconstant factors is free.
        index = sum(flips.get(x, 0) << i for i, x in enumerate(neighbors))
        flips[var] = choices[index]
    return constant, flips, widest


def layout(tree, flips, first=0):
    next_vertex = first

    def visit(node):
        nonlocal next_vertex
        if isinstance(node, int):
            return [node]
        left, right = map(visit, node)
        flip = flips.get(next_vertex, 0)
        next_vertex += 1
        return right + left if flip else left + right

    return visit(tree)


def crossings(left_order, right_order):
    right_pos = {label: i for i, label in enumerate(right_order)}
    return sum(right_pos[a] > right_pos[b] for a, b in combinations(left_order, 2))


def exact_crossings(left, right, n, check_layout=True):
    left_nodes, left_mask = splits(left)
    right_nodes, right_mask = splits(right)
    if left_mask != right_mask or left_mask.bit_count() != n:
        raise ValueError("Trees must have the same set of n labels")
    factors, pairs = signed_factors(left_nodes, right_nodes)
    if len(left_nodes) != n - 1 or len(right_nodes) != n - 1 or pairs != comb(n, 2):
        raise ValueError("Tree or pair count is invalid")
    score, flips, widest = maximize(factors)
    result, remainder = divmod(pairs - score, 2)
    if remainder or not 0 <= result <= pairs:
        raise ArithmeticError("Invalid agreement score")
    if check_layout:
        left_order = layout(left, flips)
        right_order = layout(right, flips, n - 1)
        if crossings(left_order, right_order) != result:
            raise ArithmeticError("Reconstructed layout does not attain the minimum")
    return result, score, widest


WITNESSES = {
    26: (137,
        "((((((6,0),3),(4,2)),(5,1)),(((12,7),(10,8)),(11,9))),(((19,14),((18,(16,15)),(17,13))),((25,22),((24,20),(23,21)))));",
        "((((20,0),(13,7)),(((21,1),(14,8)),((22,2),(15,9)))),(((23,3),(16,10)),(((24,4),(17,11)),((5,18),((25,12),(19,6))))));",
    ),
    28: (162,
        "(((((6,0),(4,2)),((5,1),3)),(((13,7),(11,9)),((12,8),10))),(((20,(18,16)),((19,15),(17,14))),((27,(25,23)),((26,22),(24,21)))));",
        "((((21,0),(14,7)),(((22,1),(15,8)),((23,2),(16,9)))),((((24,3),(17,10)),((25,11),(18,4))),(((26,12),(19,5)),((27,13),(20,6)))));",
    ),
    29: (171,
        "(((((0,5),3),((1,2),4)),(((6,9),10),((7,8),11))),((((12,14),16),((13,15),17)),(((18,21),((19,22),20)),(((23,25),28),((24,26),27)))));",
        "(((((0,18),12),(6,23)),((1,19),((7,13),24))),((((2,14),(8,25)),(((3,26),15),(9,20))),(((4,21),((10,27),16)),((5,28),((11,22),17)))));",
    ),
    30: (189,
        "(((((5,0),(3,2)),(4,1)),(((11,6),(9,8)),(10,7))),(((17,13),((16,12),(15,14))),((((23,18),(21,19)),(22,20)),((29,26),((28,25),(27,24))))));",
        "(((((24,0),12),(18,6)),((((25,1),13),(19,7)),((26,2),(20,(14,8))))),(((27,3),(21,(15,9))),(((28,10),(22,(16,4))),((29,(17,11)),(23,5)))));",
    ),
}


def small_controls():
    def orders(tree):
        if isinstance(tree, int):
            return [(tree,)]
        return [
            order
            for left in orders(tree[0])
            for right in orders(tree[1])
            for order in (left + right, right + left)
        ]

    controls = [
        ("0;", "0;", 1, 0),
        ("(0,1);", "(1,0);", 2, 0),
        ("((0,1),(2,3));", "((0,2),(1,3));", 4, 1),
        ("((0,1),(2,(3,4)));", "((0,3),(4,(1,2)));", 5, None),
    ]
    for left, right, n, expected in controls:
        left, right = parse_tree(left, n), parse_tree(right, n)
        literal = min(crossings(l, r) for l in orders(left) for r in orders(right))
        if exact_crossings(left, right, n)[0] != literal:
            raise ArithmeticError("Elimination disagrees with literal layout enumeration")
        if expected is not None and literal != expected:
            raise ArithmeticError("Literal control disagrees with its known value")


def verify_grid(n, left, right):
    rows, cols, holes = {
        26: (4, 7, {(1, 5), (3, 5)}),
        28: (4, 7, set()),
        29: (5, 6, {(3, 2)}),
        30: (5, 6, set()),
    }[n]
    cells = [(i, j) for i in range(rows) for j in range(cols) if (i, j) not in holes]
    assert len(cells) == n
    for axis, (tree, count) in enumerate(((left, rows), (right, cols))):
        clades = {a | b for a, b in splits(tree)[0]}
        for k in range(count):
            assert sum(1 << label for label, cell in enumerate(cells)
                       if cell[axis] == k) in clades


# Top shapes, layouts and profiles adapted from TheBeems PR #335 (Apache-2.0).
@cache
def shapes(n):
    if n == 1:
        return ((),)
    return tuple((a, b) for i in range(1, n // 2 + 1)
                 for a, b in product(shapes(i), shapes(n - i))
                 if 2 * i < n or a <= b)


def layouts(t, start=0):
    if not t:
        return [(start,)]
    a = layouts(t[0], start)
    b = layouts(t[1], start + len(a[0]))
    return [p for x, y in product(a, b) for p in (x + y, y + x)]


def attachment_tables(t):
    orders = layouts(t)[::2]  # fix the root flip
    n = len(orders[0])
    def imbalance(h):
        return np.array([abs(n - 1 - 2 * p.index(h)) for p in orders])

    @cache
    def profiles(a):
        if a & (a - 1) == 0:
            return {(0,) * len(orders)}
        result = set()
        b = (a - 1) & a
        while b > a // 2:  # exactly one child contains the high bit
            cut = tuple(abs(sum(1 if p.index(i) < p.index(j) else -1
                                for i in range(n) if b >> i & 1
                                for j in range(n) if (a ^ b) >> j & 1))
                        for p in orders)
            for x, y in product(profiles(b), profiles(a ^ b)):
                result.add(tuple(u + v + z for u, v, z in zip(x, y, cut)))
            b = (b - 1) & a
        return result

    @cache
    def reduced(a):
        values = np.array(sorted(profiles(a), key=sum), dtype=np.int64)
        keep = np.ones(len(values), dtype=bool)
        for i, x in enumerate(values):
            if keep[i]:
                keep[i+1:] &= ~(values[i+1:] >= x).all(axis=1)
        return values[keep]

    return imbalance, reduced



def undominated_triples(rows):
    # Lexicographic order ensures that the first coordinate never decreases.
    out = []
    for a in sorted(set(rows)):
        if not any(j <= a[1] and k <= a[2] for i, j, k in out):
            out.append(a)
    return out


def five_side():
    # Keep every top layout separately for the five-row order.
    candidates = set()
    for t in shapes(5):
        rank, get = attachment_tables(t)
        v = get(31)
        combs = np.array(list(combinations_with_replacement(range(len(v)), 5)))
        sums = np.unique(v[combs].sum(axis=1), axis=0)
        for hole in range(5):
            q = rank(hole)
            for w in get(31 ^ (1 << hole)):
                scores = sums + w
                bounds = np.stack([scores[:, q == k].max(axis=1, initial=-1000)
                                   for k in (0, 2, 4)], axis=1)
                candidates.update(map(tuple, np.unique(bounds, axis=0).tolist()))
    return undominated_triples(candidates)


def six_side():
    # Relax a maximum to a rounded conditional mean on this side only.
    candidates = []
    for t in shapes(6):
        rank, get = attachment_tables(t)
        for hole in range(6):
            q = rank(hole)
            groups = [q == x for x in (1, 3, 5)]

            def project(mask):
                return undominated_triples(
                    tuple(int(v[g].sum()) for g in groups) for v in get(mask))

            full = project(63)
            pool = project(63 ^ (1 << hole))
            for _ in range(4):
                pool = undominated_triples(
                    tuple(a + b for a, b in zip(u, w)) for u in pool for w in full)

            def even_ceiling(total, count):
                if not count:
                    return -1000
                return 2 * ((total + 2 * count - 1) // (2 * count))

            for v in pool:
                candidates.append(tuple(even_ceiling(a, int(g.sum()))
                                        for a, g in zip(v, groups)))
    return undominated_triples(candidates)


def verify_5_by_6():
    # With one hole, 5 full and one incomplete column have 56 pairs.
    # Four full and one incomplete row have 70 pairs.
    P, Q = five_side(), six_side()
    bound29 = min(max(a + b + h * k
                      for h, a in zip((0, 2, 4), A) for k, b in zip((1, 3, 5), B))
                  for A in P for B in Q)
    assert (len(P), len(Q), bound29) == (28, 21, 64)
    assert (comb(29, 2) - bound29) // 2 == 171

    # Without a hole it suffices to average over the full top order.
    def min_sum(n):
        return min(int(attachment_tables(t)[1]((1 << n) - 1).sum(axis=1).min())
                   for t in shapes(n))

    a, b = min_sum(5), min_sum(6)
    assert (a, b) == (36, 88)
    # 6 * 10 pairs on one side and 5 * 15 on the other.
    even = 2 * ((6 * a + 15) // 16)
    odd = 1 + 2 * ((5 * b - 16 + 31) // 32)
    assert (even, odd) == (28, 29)
    assert (comb(30, 2) - even - odd) // 2 == 189
    print("5x6 grid score bounds", len(P), len(Q), bound29, a, b, even, odd)


def exact4():
    result=[]
    for t in shapes(4):
        rank,get=attachment_tables(t)
        v=get(15)
        orders=layouts(t)[::2]
        for i,j in combinations(range(4),2):
            h=np.array([abs(6-2*(p.index(i)+p.index(j))) for p in orders])
            for seq in combinations_with_replacement(range(len(v)),6):
                a=v[list(seq)].sum(axis=0)+1
                result.append(tuple(int(a[h==k].max(initial=-1000)) for k in (0,2,4)))
    return undominated_triples(result)


def pair_test(v, w, cap):
    # Combine one full row with one short row, twice.
    max_sum = int(cap.sum())
    lower = int(v.sum(1).min() + w.sum(1).min())
    if max_sum < 2 * lower:
        return 0
    slack = max_sum - 2 * lower
    v = v[v.sum(1) <= v.sum(1).min() + slack]
    w = w[w.sum(1) <= w.sum(1).min() + slack]
    entries = (v[:, None, :] + w[None, :, :]).reshape(-1, len(cap))
    entries = entries[entries.sum(1) <= lower + slack]
    masks = {}
    for first in entries:
        bits = -1
        for index, value in enumerate(cap - first):
            if (index, value) not in masks:
                allowed = entries[:, index] <= value
                masks[index, value] = int.from_bytes(
                    np.packbits(allowed, bitorder='little').tobytes(), 'little')
            bits &= masks[index, value]
            if bits == 0:
                break
        if bits:
            print("FOUND", cap, first, entries[(bits & -bits).bit_length() - 1])
            raise ArithmeticError("Unexpected feasible combination")
    return len(entries)


def grid26_upper():
    P = exact4()
    assert len(P) == 8
    stats = []
    for t in shapes(7):
        rank, get = attachment_tables(t)
        v = get(127)
        count = 0
        for hole in range(7):
            q = rank(hole)
            w = get(127 ^ (1 << hole))
            for p in P:
                cap = 49 - np.maximum.reduce([p[i] + 2 * i * q for i in range(3)])
                count += pair_test(v, w, cap)
        stats.append(count)
    print("4x7 with two holes in one column", stats)
    assert (comb(26, 2) - 51) // 2 == 137


def grid28_upper():
    @cache
    def shapes(n):
        if n == 1:
            return ((),)
        return tuple(
            (left, right)
            for size in range(1, n // 2 + 1)
            for left, right in product(shapes(size), shapes(n - size))
            if size != n - size or left <= right
        )

    def top_orders(shape):
        labels = iter(range(7))

        def place(node):
            if not node:
                return [(next(labels),)]
            return [
                order
                for left, right in product(place(node[0]), place(node[1]))
                for order in (left + right, right + left)
            ]

        # Reversing the entire opposite order preserves every profile.
        return place(shape)[::2]

    def profiles(shape, n):
        orders = top_orders(shape)
        size = len(orders)
        earlier = []
        for order in orders:
            seen = 0
            prefix = [0] * n
            for leaf in order:
                prefix[leaf] = seen
                seen |= 1 << leaf
            earlier.append(prefix)

        @cache
        def cut(a, b):
            if a.bit_count() > b.bit_count():
                a, b = b, a
            leaves = [i for i in range(n) if a & (1 << i)]
            pairs = len(leaves) * b.bit_count()
            counts = [sum((order[x] & b).bit_count() for x in leaves) for order in earlier]
            return tuple(min(x, pairs - x) for x in counts)

        @cache
        def generate(mask):
            if mask & (mask - 1) == 0:
                return {(0,) * size}
            result = set()
            first = (mask - 1) & mask
            # The child with the largest label has mask > floor(mask / 2).
            while first > mask // 2:
                second = mask ^ first
                root = cut(first, second)
                for left, right in product(generate(first), generate(second)):
                    result.add(tuple(a + b + c for a, b, c in zip(left, right, root)))
                first = (first - 1) & mask
            return result

        return generate((1 << n) - 1), size

    def can_reach(values, size, groups, threshold, max_total):
        minimum_total = size * threshold
        ordered = sorted(
            (p for p in values if sum(p) + (groups - 1) * max_total >= minimum_total),
            key=lambda p: (sum(p), p),
            reverse=True,
        )
        kept = []
        for profile in ordered:
            if not any(all(a >= b for a, b in zip(old, profile)) for old in kept):
                kept.append(profile)

        def pack(row):
            return sum(value << (8 * i) for i, value in enumerate(row))

        # Each coordinate sums at most 4 * floor(C(7,2)/2) = 40.
        # The high bit in every byte tests the coordinate's threshold.
        guard = pack((128,) * size)
        target = pack((threshold,) * size)
        suffix_max = [0] * len(kept)
        coordinate_max = (0,) * size
        for i in reversed(range(len(kept))):
            coordinate_max = tuple(map(max, zip(kept[i], coordinate_max)))
            suffix_max[i] = pack(coordinate_max)
        rows = [(sum(row), pack(row)) for row in kept]

        def enough(vector):
            return (guard + vector - target) & guard == guard

        def try_suffix(start, count, total, vector):
            if not enough(vector + count * suffix_max[start]):
                return False
            for i in range(start, len(rows)):
                next_sum, next_vector = rows[i]
                if total + count * next_sum < minimum_total:
                    break
                combined = vector + next_vector
                if count == 1:
                    if enough(combined):
                        return True
                elif try_suffix(i, count - 1, total + next_sum, combined):
                    return True
            return False

        possible = bool(kept) and try_suffix(0, groups, 0, 0)
        return possible, len(ordered), len(kept)

    if tuple(len(shapes(n)) for n in range(1, 8)) != (1, 1, 1, 2, 3, 6, 11):
        raise ArithmeticError("Unexpected count of top tree shapes")
    column_bound = max(7 * max(map(sum, points)) // size
                       for points, size in (profiles(shape, 4) for shape in shapes(4)))
    rows = []
    for shape in shapes(7):
        points, size = profiles(shape, 7)
        max_total = max(map(sum, points))
        mean_bound = 4 * max_total // size
        if mean_bound < 27:
            rows.append((max_total, len(points), 0, 0))
            continue
        possible, retained, undominated = can_reach(points, size, 4, 27, max_total)
        rows.append((max_total, len(points), retained, undominated))
        if possible:
            raise ArithmeticError("A row profile combination reaches 27")
    answer = comb(4, 2) * comb(7, 2) + 26 + column_bound
    if answer != 162:
        raise ArithmeticError("Unexpected complete 4-by-7 upper bound")
    print("4-by-7 profile counts", rows)
    print("Complete 4-by-7 upper bound", answer)
    return answer


def main():
    small_controls()
    grid26_upper()
    grid28_upper()
    verify_5_by_6()
    for n, (expected, left, right) in WITNESSES.items():
        verify_grid(n, parse_tree(left, n), parse_tree(right, n))
        value, score, width = exact_crossings(parse_tree(left, n), parse_tree(right, n), n)
        if value != expected:
            raise ArithmeticError("Calculated minimum differs from the witness claim")
        print(json.dumps({
            "n": n,
            "left": left,
            "right": right,
            "matching": [[i, i] for i in range(n)],
            "minimum": value,
            "maximum_agreement_score": score,
            "maximum_elimination_degree": width,
        }))
    primary = str(WITNESSES[30][0])
    print(json.dumps({"interval": [primary, primary]}))


if __name__ == "__main__":
    main()

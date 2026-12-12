"""Exact maximum tanglegram crossing counts on 13, 15 and 17 leaves.

The free-column recursion and shifted comparison adapt ajghergich's PR #305.
Consistent projection follows woud420's candidate #2614. The instances come
from candidate #654. See README.md for attributions, changes and CC BY-SA 4.0.
"""

import json
from bisect import bisect_right
from collections import defaultdict
from functools import cache, lru_cache
from itertools import combinations_with_replacement, groupby, permutations, product

N = 17
SCALE = 1 << N
LEAF = ()
CHERRY = (LEAF, LEAF)

WITNESSES = {
    13: (
        [[[0, [[1, 2], 3]], [4, [5, [6, [7, 8]]]]], [[[9, 10], 11], 12]],
        [[[0, 1], 2], [[[3, 4], 5], [[[[6, 7], 8], 9], [10, [11, 12]]]]],
        [11, 7, 2, 5, 8, 12, 3, 9, 0, 6, 1, 4, 10],
    ),
    15: (
        [[[5, [11, 4]], [12, [13, 14]]], [[3, [7, 6]], [[0, [2, 10]], [9, [8, 1]]]]],
        [[[[0, 1], [4, [12, 10]]], [[7, 3], [[11, 6], 8]]], [[13, 2], [[14, 5], 9]]],
        [9, 8, 1, 7, 13, 10, 2, 4, 5, 12, 6, 11, 3, 0, 14],
    ),
    17: (
        [
            [[[[0, 1], 2], [3, [4, [5, 9]]]], [12, [8, 10]]],
            [[[6, 11], 7], [13, [[14, 15], 16]]],
        ],
        [
            [[0, 1], [[2, 3], 4]],
            [[[5, 6], [[7, 8], [[9, 10], 11]]], [[[12, 13], 14], [15, 16]]],
        ],
        [1, 14, 7, 11, 15, 6, 3, 16, 2, 4, 10, 8, 12, 9, 5, 0, 13],
    ),
}
EXPECTED = {13: 27, 15: 39, 17: 52}


def require(test):
    if not test:
        raise ArithmeticError("unexpected census or inequality")


@cache
def splits(t):
    if isinstance(t, int):
        return frozenset([t]), ()
    (a, A), (b, B) = map(splits, t)
    require(a.isdisjoint(b))
    return a | b, A + B + ((a, b),)


def matrix(t, u):
    left, A = splits(t)
    right, B = splits(u)
    require(left == right)
    return tuple(
        tuple(len(a & c) * len(b & d) - len(a & d) * len(b & c) for c, d in B)
        for a, b in A
    )


def vectors(rows):
    choices = [(0,) * len(rows[0])]
    for row in rows:
        choices = [
            tuple(i + s * j for i, j in zip(v, row)) for v in choices for s in (1, -1)
        ]
    return choices


def witness(n):
    left, right, matching = WITNESSES[n]
    require(sorted(matching) == list(range(n)))
    inverse = {x: i for i, x in enumerate(matching)}

    def relabel(t, perm):
        if isinstance(t, int):
            return perm[t]
        return tuple(relabel(a, perm) for a in t)

    a = relabel(left, range(n))
    b = relabel(right, inverse)
    require(splits(a)[0] == frozenset(range(n)))
    best = max(sum(map(abs, v)) for v in vectors(matrix(a, b)))
    result = (n * (n - 1) // 2 - best) // 2
    print("Leaves", n, "signed maximum", best, "minimum crossings", result)
    print("L =", str(a).replace(" ", "") + ";")
    print("R =", str(b).replace(" ", "") + ";")
    print("Match equal labels.")
    require(result == EXPECTED[n])
    return result


@cache
def size(t):
    return sum(map(size, t)) if t else 1


@cache
def cherries(t):
    return 1 if t == CHERRY else sum(map(cherries, t))


@lru_cache(maxsize=16384)
def curve(A):
    """Scaled expectations of the absolute shifted signed sum."""
    counts = {0: 1}
    for d in A:
        after = defaultdict(int)
        for s, k in counts.items():
            after[s + d] += k
            after[s - d] += k
        counts = after
    # For integer shifts the first difference changes by twice the
    # mass of the signed sum at the negated shift.
    values = [sum(abs(s) * k for s, k in counts.items())]
    delta = counts.get(0, 0)
    for t in range(sum(A)):
        values.append(values[-1] + delta)
        delta += 2 * counts.get(-t - 1, 0)
    return tuple(x << (N - len(A)) for x in values)


@lru_cache(maxsize=120000)
def mean(A):
    if not A:
        return 0
    if 2 * A[0] >= sum(A):
        return A[0] * SCALE
    return curve(A[1:])[A[0]]


def retain(values):
    if len(values) == 1:
        return tuple(values)
    kept = []
    for b in sorted(values, key=lambda v: (sum(v), v)):
        if not any(all(x <= y for x, y in zip(curve(a), curve(b))) for a in kept):
            kept.append(b)
    return tuple(kept)


def merge(A, B, d):
    return tuple(sorted(A + B + ((d,) if d else ()), reverse=True))


def totals(types):
    r, rr, b, bb, rb = types
    return r + 2 * rr + rb, b + 2 * bb + rb


@cache
def free(types):
    """Profiles from arbitrary trees on contracted color types."""
    red, blue = totals(types)
    if red * blue == 0 or sum(types) == 1:
        return ((),)
    out = set()
    for u in product(*(range(x + 1) for x in types)):
        if not any(u):
            continue
        v = tuple(a - b for a, b in zip(types, u))
        if u > v:
            continue
        r, b = totals(u)
        d = abs(r * blue - b * red)
        out.update(merge(A, B, d) for A, B in product(free(u), free(v)))
    return retain(out)


@cache
def fees(r, b, i, j):
    a = r - 2 * i
    c = b - 2 * j
    return tuple(
        z * SCALE + min(map(mean, free((a - z, i, c - z, j, z))))
        for z in range(1 + min(a, c))
    )


@cache
def first(t):
    if not t:
        return (0,)
    if t == CHERRY:
        return (SCALE, SCALE)
    a, b = t
    table = [1000 * SCALE] * (1 + size(t) // 2)
    for i, x in enumerate(first(a)):
        for j, y in enumerate(first(b)):
            for z, fee in enumerate(fees(size(a), size(b), i, j)):
                k = i + j + z
                table[k] = min(table[k], x + y + fee)
    return tuple(table)


@lru_cache(maxsize=50000)
def root_profiles(t, r):
    """One fully colored tree. Group by numbers of red and blue cherries."""
    if not t:
        return {(0, 0): ((),)}
    if t == CHERRY:
        return {(int(r == 2), int(r == 0)): ((),)}
    a, b = t
    out = defaultdict(set)
    for x in range(max(0, r - size(b)), min(r, size(a)) + 1):
        d = abs(x * size(t) - r * size(a))
        U, V = root_profiles(a, x), root_profiles(b, r - x)
        for ((i, j), As), ((k, l), Bs) in product(U.items(), V.items()):
            out[i + k, j + l].update(merge(A, B, d) for A, B in product(As, Bs))
    return {key: retain(vals) for key, vals in out.items()}


@lru_cache(maxsize=24000)
def root_fees(t, r):
    if t == CHERRY:
        require(r == 1)
        return {(0, 0): SCALE}
    a, b = t
    out = {}
    for x in range(max(0, r - size(b)), min(r, size(a)) + 1):
        d = abs(x * size(t) - r * size(a))
        U, V = root_profiles(a, x), root_profiles(b, r - x)
        for ((i, j), As), ((k, l), Bs) in product(U.items(), V.items()):
            key = i + k, j + l
            z = cherries(t) - sum(key)
            cost = z * SCALE + min(mean(merge(A, B, d)) for A, B in product(As, Bs))
            if key not in out or cost < out[key]:
                out[key] = cost
    return out


def subtree_fees(t):
    a, b = t
    return {
        (i, j): x + y for i, x in enumerate(first(a)) for j, y in enumerate(first(b))
    }


def root_bound(t, u):
    values = subtree_fees(u)
    return min(values[k] + fee for k, fee in root_fees(t, size(u[0])).items())


def tables(rows):
    groups = defaultdict(list)
    for j, row in enumerate(rows):
        for key, cost in row.items():
            groups[key].append((cost, j))
    out = {}
    for key, items in groups.items():
        thresholds = []
        masks = [0]
        for fee, block in groupby(sorted(items), key=lambda x: x[0]):
            mask = masks[-1]
            for _, j in block:
                mask |= 1 << j
            thresholds.append(fee)
            masks.append(mask)
        out[key] = thresholds, masks
    return out


def query(table, row, limit):
    allowed = 0
    for key, cost in row.items():
        if key in table:
            fees, masks = table[key]
            allowed |= masks[bisect_right(fees, limit - cost)]
    return allowed


def root_screen(n, limit):
    shapes = [[], [LEAF]]
    for s in range(2, n + 1):
        row = []
        for i in range(1, s // 2 + 1):
            if 2 * i == s:
                row.extend(combinations_with_replacement(shapes[i], 2))
            else:
                row.extend(product(shapes[i], shapes[s - i]))
        shapes.append(row)
    groups = defaultdict(list)
    for t in shapes[n]:
        if min(first(t)) <= limit:
            groups[size(t[0])].append(t)
    passed = []
    for i, A in sorted(groups.items()):
        for j, B in sorted(groups.items()):
            if j > i:
                break
            costs = tables(subtree_fees(u) for u in B)
            fees = tables(root_fees(u, i) for u in B)
            for index, t in enumerate(A):
                live = query(costs, root_fees(t, j), limit)
                if i == j:
                    live &= (1 << (index + 1)) - 1
                if live:
                    live &= query(fees, subtree_fees(t), limit)
                while live:
                    bit = live & -live
                    passed.append((t, B[bit.bit_length() - 1]))
                    live -= bit
    for f in (root_fees, root_profiles):
        f.cache_clear()
    print("Shapes and pairs after root test", len(shapes[n]), len(passed), flush=True)
    return passed


# Projected tree IDs 0,1,2 represent empty, singleton and original cherry.
# The unmarked tree (1,1) has a different ID from a surviving original cherry.
children = [(), (), (1, 1)]
weight = [0, 1, 2]
marked = [0, 0, 1]


@cache
def join(i, j):
    if i > j:
        return join(j, i)
    if not i:
        return j
    children.append((i, j))
    weight.append(weight[i] + weight[j])
    marked.append(marked[i] + marked[j])
    return len(children) - 1


@cache
def project(t):
    if not t:
        return 1
    if t == CHERRY:
        return 2
    return join(*map(project, t))


@lru_cache(maxsize=600)
def colors(t, r):
    if t == 1:
        return ((r, 1 - r, ()),)
    if t == 2:
        return ((r, 2 - r, ()),)
    a, b = children[t]
    out = defaultdict(set)
    for x in range(max(0, r - weight[b]), min(r, weight[a]) + 1):
        d = abs(x * weight[t] - r * weight[a])
        for (i, j, A), (k, l, B) in product(colors(a, x), colors(b, r - x)):
            out[join(i, k), join(j, l)].add(merge(A, B, d))
    return tuple((i, j, A) for (i, j), values in out.items() for A in retain(values))


def charge(t, i, j, A):
    return (marked[t] - marked[i] - marked[j]) * SCALE + mean(A)


@lru_cache(maxsize=1024)
def choices(t, r):
    groups = defaultdict(dict)
    for i, j, A in colors(t, r):
        row = groups[marked[i], marked[j]]
        cost = charge(t, i, j, A)
        if (i, j) not in row or cost < row[i, j]:
            row[i, j] = cost
    return tuple(
        (k, l, sorted((cost, i, j) for (i, j), cost in values.items()))
        for (k, l), values in groups.items()
    )


@cache
def directional(t, u):
    if weight[t] <= 2:
        return (weight[t] - 1) * SCALE
    a, b = u
    A, B = first(a), first(b)
    best = 1000 * SCALE
    for k, l, values in choices(t, size(a)):
        base = A[k] + B[l]
        for fee, i, j in values:
            if fee + base >= best:
                break
            x = directional(i, a)
            if fee + x + B[l] < best:
                best = min(best, fee + x + directional(j, b))
    return best


def possible(t, u, limit):
    a, b = u
    A, B = first(a), first(b)
    for k, l, values in choices(project(t), size(a)):
        base = A[k] + B[l]
        for fee, i, j in values:
            if fee + base > limit:
                break
            x = directional(i, a)
            if fee + x + B[l] <= limit and fee + x + directional(j, b) <= limit:
                return True
    return False


def projected_screen(pairs, limit):
    for _ in range(2):
        pairs.sort(key=lambda q: (q[0], size(q[1][0])))
        pairs = [(u, t) for t, u in pairs if possible(t, u, limit)]
        print("Pairs after directional test", len(pairs), flush=True)
    return pairs


@cache
def full(t):
    return (1 << size(t)) - 1


@lru_cache(maxsize=80000)
def projected(t, m):
    if not m:
        return 0
    if m == full(t):
        return project(t)
    a, b = t
    return join(projected(a, m & full(a)), projected(b, m >> size(a)))


@cache
def masks(t):
    if not t:
        return ()
    a, b = t
    h = size(a)
    return (
        masks(a)
        + tuple((x << h, y << h) for x, y in masks(b))
        + ((full(a), full(b) << h),)
    )


@lru_cache(maxsize=80000)
def options(t, m, r):
    if not r:
        return (0,)
    if r == m.bit_count():
        return (m,)
    a, b = t
    h = size(a)
    x, y = m & full(a), m >> h
    symmetric = a == b and m == full(t)
    return tuple(
        i | (j << h)
        for k in range(max(0, r - y.bit_count()), min(r, x.bit_count()) + 1)
        for i in options(a, x, k)
        for j in options(b, y, r - k)
        if not symmetric or i <= j
    )


@cache
def ordinary(t):
    return tuple(i for i, (x, y) in enumerate(masks(t)) if (x | y).bit_count() > 2)


@lru_cache(maxsize=100000)
def column(t, u, m, x):
    a, b = u
    y = m ^ x
    row = tuple(
        (x & i).bit_count() * (y & j).bit_count()
        - (x & j).bit_count() * (y & i).bit_count()
        for i, j in masks(t)
    )
    A = tuple(sorted((abs(row[i]) for i in ordinary(t) if row[i]), reverse=True))
    U, I, J = projected(t, m), projected(t, x), projected(t, y)
    delta = (
        charge(U, I, J, A) + directional(I, a) + directional(J, b) - directional(U, u)
    )
    require(delta >= 0)
    return delta, row


def extend(sums, col, limit):
    if not sums:
        return [col] if sum(map(abs, col)) <= limit else None
    out = []
    for v in sums:
        a = tuple(x + y for x, y in zip(v, col))
        if sum(map(abs, a)) > limit:
            return None
        b = tuple(x - y for x, y in zip(v, col))
        if sum(map(abs, b)) > limit:
            return None
        out.extend((a, b))
    return out


def exclude(pairs, g):
    calls = branches = 0

    def visit(t, frontier, slack, sums):
        nonlocal calls, branches
        calls += 1
        s, i = max((size(u), i) for i, (u, _) in enumerate(frontier))
        require(s > 2)
        u, m = frontier[i]
        a, b = u
        parity = (
            sum(size(v) // 2 for v, _ in frontier)
            - s // 2
            + size(a) // 2
            + size(b) // 2
        )
        for x in options(t, m, size(a)):
            branches += 1
            delta, col = column(t, u, m, x)
            if delta > slack:
                continue
            values = extend(sums, col, g - parity)
            if values is None:
                continue
            after = frontier[:i] + ((a, x), (b, m ^ x)) + frontier[i + 1 :]
            visit(t, after, slack - delta, values)

    for t, u in pairs:
        cost = directional(project(t), u)
        reverse = directional(project(u), t)
        if reverse > cost:
            t, u, cost = u, t, reverse
        visit(t, ((u, full(t)),), g * SCALE - cost, ())
    print("Partial assignments and split choices", calls, branches)


def cross_check():
    def label(t, indices):
        return tuple(label(c, indices) for c in t) if t else next(indices)

    def direct(left, right):
        rows = matrix(left, right)
        keep = [
            row for row, (a, b) in zip(rows, splits(left)[1]) if len(a) + len(b) > 2
        ]
        independent = len(rows) - len(keep)
        if not keep:
            return independent * SCALE
        values = vectors(keep)
        return independent * SCALE + sum(sum(map(abs, v)) for v in values) * (
            SCALE // len(values)
        )

    cases = matches = 0
    trees = [[], [LEAF]]
    for n in range(2, 7):
        trees.append(
            [
                (a, b)
                for k in range(1, n)
                for a, b in product(trees[k], trees[n - k])
                if a <= b
            ]
        )
        for t, u in product(trees[n], repeat=2):
            left = label(t, iter(range(n)))
            costs = [direct(left, label(u, iter(q))) for q in permutations(range(n))]
            optimum = min(costs)
            require(first(u)[cherries(t)] <= root_bound(t, u) <= optimum)
            require(directional(project(t), u) == optimum)
            cases += 1
            matches += len(costs)
    print("Small shape pairs and matchings cross-checked", cases, matches)
    require(cases == 51)


CENSUS = {13: (4419, 99), 15: (5545, 88), 17: (383409, 782)}


def main():
    cross_check()
    for n in (13, 15, 17):
        lo = witness(n)
        g = n * (n - 1) // 2 - 2 * (lo + 1)
        pairs = root_screen(n, g * SCALE)
        root_count = len(pairs)
        pairs = projected_screen(pairs, g * SCALE)
        require((root_count, len(pairs)) == CENSUS[n])
        exclude(pairs, g)
        hi = (n * (n - 1) // 2 - (g + 1)) // 2
        require(lo == hi)
        print("Maximum", n, hi, flush=True)
        for f in (
            directional,
            colors,
            choices,
            projected,
            column,
            options,
            first,
            project,
        ):
            f.cache_clear()
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()

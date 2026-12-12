"""Exact maximum tangle crossing number on 20 leaves. See README.md.

The free-column recursion, shifted comparison and shape screen adapt
ajghergich's PR #305 for n=20. See README.md for attribution, changes
and the CC BY-SA 4.0 license. All calculations use integers.
"""

import json
from collections import defaultdict
from functools import cache, lru_cache
from itertools import combinations_with_replacement, permutations, product

N = 20
SCALE = 1 << N
LIMIT = 32 * SCALE
LEAF = ()
CHERRY = (LEAF, LEAF)

# jaykobdetar's PR #52, expressed as nested tuples on the same labels.
WITNESS_L = (
    (((6, 2), (15, 9)), (((18, 7), (17, 16)), ((5, 4), (13, 0)))),
    (((3, 14), (1, 19)), ((12, 11), (8, 10))),
)
WITNESS_R = (
    ((((2, 19), 7), (12, 13)), ((3, 5), (16, (9, 10)))),
    (((1, 18), (6, (4, 8))), (((14, 15), 0), (11, 17))),
)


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


def witness():
    labels, _ = splits(WITNESS_L)
    require(labels == frozenset(range(N)))
    A = matrix(WITNESS_L, WITNESS_R)
    left = vectors(A[:9])[:256]
    right = vectors(A[9:])
    best = max(sum(abs(x + y) for x, y in zip(u, v)) for u, v in product(left, right))
    print("L =", str(WITNESS_L).replace(" ", "") + ";")
    print("R =", str(WITNESS_R).replace(" ", "") + ";")
    print("Match equal labels 0 through 19. Maximum signed score", best)
    require(best == 34)
    return (190 - best) // 2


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


@cache
def mean(A):
    if not A:
        return 0
    if 2 * A[0] >= sum(A):
        return A[0] * SCALE
    return curve(A)[0]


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


@cache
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


@cache
def root_fees(t, r):
    m = cherries(t)
    return tuple(
        (i, j, (m - i - j) * SCALE + min(map(mean, values)))
        for (i, j), values in root_profiles(t, r).items()
    )


def root_bound(t, u):
    a, b = u
    x, y = first(a), first(b)
    return min(x[i] + y[j] + fee for i, j, fee in root_fees(t, size(a)))


def root_screen():
    shapes = [[], [LEAF]]
    for n in range(2, N + 1):
        row = []
        for i in range(1, n // 2 + 1):
            if 2 * i == n:
                row.extend(combinations_with_replacement(shapes[i], 2))
            else:
                row.extend(product(shapes[i], shapes[n - i]))
        shapes.append(row)
    groups = defaultdict(list)
    for t in shapes[N]:
        for k, cost in enumerate(first(t)):
            if cost <= LIMIT:
                groups[cherries(t), k].append(t)
    count = 0
    passed = []
    for (i, j), left in sorted(groups.items()):
        if i > j:
            continue
        pairs = (
            combinations_with_replacement(left, 2)
            if i == j
            else product(left, groups.get((j, i), ()))
        )
        for t, u in pairs:
            count += 1
            if root_bound(t, u) <= LIMIT and root_bound(u, t) <= LIMIT:
                passed.append((t, u))
    print(
        "Shapes, initial pairs, after conditioning on roots",
        len(shapes[N]),
        count,
        len(passed),
    )
    require((len(shapes[N]), count, len(passed)) == (293547, 443149, 296))
    for func in (first, free, root_fees, root_profiles, size, cherries, fees):
        func.cache_clear()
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


@cache
def colors(t, r, k=0, h=0):
    """Both projected children, coefficients and a possible block violation."""
    here = weight[t] == k and r != h
    if t == 1:
        return ((r, 1 - r, (), here),)
    if t == 2:
        return ((r, 2 - r, (), here),)
    a, b = children[t]
    out = defaultdict(set)
    for x in range(max(0, r - weight[b]), min(r, weight[a]) + 1):
        d = abs(x * weight[t] - r * weight[a])
        for (i, j, A, p), (l, m, B, q) in product(
            colors(a, x, k, h), colors(b, r - x, k, h)
        ):
            out[join(i, l), join(j, m), here or p or q].add(merge(A, B, d))
    return tuple(
        (i, j, A, bad) for (i, j, bad), values in out.items() for A in retain(values)
    )


def charge(t, i, j, A):
    return (marked[t] - marked[i] - marked[j]) * SCALE + mean(A)


@cache
def directional(t, u):
    require(weight[t] == size(u))
    if not u:
        return 0
    a, b = u
    return min(
        charge(t, i, j, A) + directional(i, a) + directional(j, b)
        for i, j, A, _ in colors(t, size(a))
    )


@cache
def violation(t, u, grid):
    """Minimum directional expectation with at least one failed block test."""
    infinity = 1000 * SCALE
    if grid and weight[t] == 5:
        return infinity
    a, b = u
    if grid:
        k, h = weight[t] // 5, size(a) // 5
        require(weight[t] == 5 * k and size(a) == 5 * h and 0 < h < k)
    else:
        k, h = 2, 1
    best = infinity
    for i, j, A, bad in colors(t, size(a), k, h):
        x, y = directional(i, a), directional(j, b)
        if bad:
            cost = x + y
        elif grid:
            cost = min(violation(i, a, True) + y, x + violation(j, b, True))
        else:
            continue
        best = min(best, charge(t, i, j, A) + cost)
    return best


def substitute(t, f):
    if isinstance(t, int):
        return f(t)
    return tuple(substitute(s, f) for s in t)


def inflate(t, block):
    return substitute(t, lambda _: block)


def canonical(t):
    return tuple(sorted(map(canonical, t)))


def pair(t, u):
    return tuple(sorted((canonical(t), canonical(u))))


# All shapes on four and five leaves, with one labeling apiece.
A4 = ((0, 1), (2, 3))
C4 = (0, (1, (2, 3)))
P = (0, 1), (2, (3, 4))
Q = 0, ((1, 2), (3, 4))
C5 = 0, (1, (2, (3, 4)))


def final_shapes(passed):
    surviving = [
        pair(t, u)
        for t, u in passed
        if directional(project(t), u) <= LIMIT and directional(project(u), t) <= LIMIT
    ]
    grids = [
        (inflate(t, inflate(u, LEAF)), inflate(u, inflate(t, LEAF)))
        for t, u in [(C4, C5), (A4, P)]
    ]
    p, q = inflate(P, CHERRY), inflate(Q, CHERRY)
    halves = [((q, p), (p, p)), ((p, p), (p, p))]
    require(sorted(surviving) == sorted(pair(t, u) for t, u in grids + halves))
    print("Pairs after projecting both children", len(surviving))
    tests = [violation(project(u), t, True) for t, u in grids]
    for t, u in halves:
        tests.extend((violation(project(t), u, False), violation(project(u), t, False)))
    print("Scaled lower bounds if a required split fails", tests)
    require(min(tests) > LIMIT)


def side(t, n):
    """Largest sum over the outer orders of the optimal attachment cost."""
    return max(
        sum(
            (n * (n - 1) // 2 - sum(map(abs, v))) // 2
            for v in vectors(matrix(t, substitute(t, p.__getitem__)))
        )
        for p in permutations(range(n))
    )


def grid_bound():
    scores = [(side(t, 4), side(u, 5)) for t, u in [(C4, C5), (A4, P)]]
    print("Maximum sums of attachment minima", scores)
    require(scores == [(10, 40), (12, 44)])
    return 60 + max(5 * a // 8 + 4 * b // 16 for a, b in scores)


@cache
def block_profiles(t):
    rows = [
        vectors(matrix(P, substitute(t, p.__getitem__))) for p in permutations(range(5))
    ]
    return {
        bytes(sum(abs(a + b) for a, b in zip(u, v)) for u in U[:8] for v in V)
        for U, V in product(rows, repeat=2)
    }


def compatible(left, right):
    """Count profile pairs with coordinatewise sum at most twelve."""
    masks = []
    for scores in zip(*right):
        row = [0] * 13
        for j, score in enumerate(scores):
            if score <= 12:
                row[score] |= 1 << j
        for j in range(1, 13):
            row[j] |= row[j - 1]
        masks.append(row)
    count = 0
    for scores in left:
        live = (1 << len(right)) - 1
        for row, score in zip(masks, scores):
            if score > 12:
                live = 0
                break
            live &= row[12 - score]
            if not live:
                break
        count += live.bit_count()
    return count


def halves_bound():
    p, q = block_profiles(P), block_profiles(Q)
    print("Profiles for P and Q", len(p), len(q))
    require((len(p), len(q)) == (2548, 1584))
    require(compatible(p, q) == compatible(p, p) == 0)
    return (190 - 20 - 13) // 2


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


def main():
    cross_check()
    lower = witness()
    final_shapes(root_screen())
    upper = max((190 - 33) // 2, grid_bound(), halves_bound())
    require(lower == upper == 78)
    print(json.dumps({"interval": [str(lower), str(upper)]}))


if __name__ == "__main__":
    main()

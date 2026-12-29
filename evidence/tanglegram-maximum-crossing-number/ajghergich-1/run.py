"""Exact maximum tangle crossing number on 18 leaves. See README.md for the proof."""
from collections import defaultdict
from fractions import Fraction
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement, product
import json

N = 18
SCALE = 1 << N
LIMIT = 27 * SCALE
LEAF = ()
CHERRY = (LEAF, LEAF)
TRIPLE = (LEAF, CHERRY)
SIX = (TRIPLE, TRIPLE)
BALANCED = (SIX, (SIX, SIX))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


@cache
def size(t):
    return sum(map(size, t)) if t else 1


@cache
def cherries(t):
    return 1 if t == CHERRY else sum(map(cherries, t))


@lru_cache(maxsize=4096)
def curve(coeffs):
    """Return 2^18 times E|t + signed sum| for t from zero to the sum of magnitudes."""
    counts = {0: 1}
    for c in coeffs:
        after = defaultdict(int)
        for s, n in counts.items():
            after[s + c] += n
            after[s - c] += n
        counts = after
    return tuple(sum(abs(t + s) * n for s, n in counts.items()) << (N - len(coeffs))
                 for t in range(sum(coeffs) + 1))


def mean(coeffs):
    return curve(coeffs)[0]


def cheaper(a, b):
    """Beyond the shorter curve, its expected absolute value equals the shift."""
    x, y = curve(a), curve(b)
    return len(x) <= len(y) and all(p <= q for p, q in zip(x, y))


def retain(values):
    kept = []
    for b in sorted(values, key=lambda seq: (sum(seq), seq)):
        if not any(cheaper(a, b) for a in kept):
            kept.append(b)
    return tuple(kept)


def join(a, b, d):
    return tuple(sorted(a + b + ((d,) if d else ()), reverse=True))


# A split on the right colors its two children red and blue on the left.
# After contracting left cherries, a colored leaf has one of five types.
def totals(types):
    r, rr, b, bb, rb = types
    return r + 2 * rr + rb, b + 2 * bb + rb


@cache
def free_profiles(types):
    """Allow every binary tree on the five types, with repetitions."""
    red, blue = totals(types)
    if red * blue == 0 or sum(types) == 1:
        return ((),)
    out = set()
    for a in product(*(range(n + 1) for n in types)):
        if not any(a):
            continue
        b = tuple(n - k for n, k in zip(types, a))
        if a > b:
            continue
        r, s = totals(a)
        d = abs(r * blue - s * red)
        for u, v in product(free_profiles(a), free_profiles(b)):
            out.add(join(u, v, d))
    return retain(out)


@cache
def free_fees(red, blue, i, j):
    """i and j count left cherries contained in the respective children."""
    a, b = red - 2 * i, blue - 2 * j
    fees = []
    for z in range(min(a, b) + 1):
        types = a - z, i, b - z, j, z
        fees.append(z * SCALE + min(map(mean, free_profiles(types))))
    return tuple(fees)


def update(table, k, value):
    if k not in table or value < table[k]:
        table[k] = value


@cache
def first(t):
    """Price a right subtree by its number of whole left cherries."""
    if not t:
        return {0: 0}
    if t == CHERRY:
        return {0: SCALE, 1: SCALE}
    a, b = t
    out = {}
    for (i, x), (j, y) in product(first(a).items(), first(b).items()):
        for z, cost in enumerate(free_fees(size(a), size(b), i, j)):
            update(out, i + j + z, x + y + cost)
    return out


def shape_pairs():
    trees = [[], [LEAF]]
    for n in range(2, N + 1):
        shapes = []
        for a in range(1, n // 2 + 1):
            b = n - a
            if a == b:
                shapes.extend(combinations_with_replacement(trees[a], 2))
            else:
                shapes.extend(product(trees[a], trees[b]))
        trees.append(shapes)
    groups = defaultdict(list)
    for t in trees[N]:
        for k, cost in first(t).items():
            if cost <= LIMIT:
                groups[cherries(t), k].append(t)
    pairs = []
    for (i, j), left in sorted(groups.items()):
        if i == j:
            pairs.extend(combinations_with_replacement(left, 2))
        if i < j:
            pairs.extend(product(left, groups.get((j, i), ())))
    print('Ordinary tree shapes:', len(trees[N]))
    print('Pairs after the first bound:', len(pairs))
    require(len(trees[N]) == 56011 and len(pairs) == 51, 'shape census')
    return pairs


@cache
def fixed_profiles(t, red, blue):
    """Color the fixed left subtree t. Record RR, BB, RB and a triple test."""
    if red + blue > size(t):
        return {}
    if not t:
        return {(0, 0, 0, False): ((),)}
    if t == CHERRY:
        key = (int(red == 2), int(blue == 2), int(red == blue == 1), False)
        return {key: ((),)}
    a, b = t
    bad_here = size(t) == 3 and (red, blue) != (1, 1)
    out = defaultdict(set)
    for r in range(red + 1):
        for s in range(blue + 1):
            if r + s > size(a) or red + blue - r - s > size(b):
                continue
            d = abs(r * blue - s * red)
            left = fixed_profiles(a, r, s)
            right = fixed_profiles(b, red - r, blue - s)
            for ((i, j, z, p), u), ((k, m, w, q), v) in product(left.items(), right.items()):
                key = i + k, j + m, z + w, p or q or bad_here
                out[key].update(join(x, y, d) for x, y in product(u, v))
    return {key: retain(values) for key, values in out.items()}


@cache
def second(left, t, require_bad=False):
    """Use the fixed left shape. The optional test is only for BALANCED."""
    if size(t) <= 2:
        return first(t)
    a, b = t
    x = second(left, a, require_bad)
    y = second(left, b, require_bad)
    profiles = fixed_profiles(left, size(a), size(b))
    out = {}
    for (i, j, z, bad), values in profiles.items():
        if require_bad and t == (SIX, SIX) and not bad:
            continue
        if i in x and j in y:
            cost = x[i] + y[j] + z * SCALE + min(map(mean, values))
            update(out, i + j + z, cost)
    return out


def bound(left, right, require_bad=False):
    return second(left, right, require_bad)[cherries(left)]


def upper_bound():
    pairs = shape_pairs()
    remaining = []
    excluded = []
    for left, right in pairs:
        score = max(bound(left, right), bound(right, left))
        if score <= LIMIT:
            remaining.append((left, right))
        else:
            excluded.append(score)
    print('Pairs after the fixed-shape bound:', len(remaining))
    print('Smallest exclusion at this stage:', Fraction(min(excluded), SCALE))
    require(remaining == [(BALANCED, BALANCED)], 'second census')
    restricted = bound(BALANCED, BALANCED, True)
    print('Bound if a triple misses the required distribution:', Fraction(restricted, SCALE))
    require(restricted > LIMIT, 'triple test')
    # The same test applies with the two shapes exchanged. The README proves
    # that the remaining matrices split into two 6-by-2 blocks (one transposed)
    # and a 3-by-3 sign matrix, after the twelve cherry contributions.
    low = 6 * min(mean((1, 1)), mean((2,)))
    middle = 3 * mean((1, 1, 1))
    total = 12 * SCALE + 2 * low + middle
    print('Bound with all triples distributed:', Fraction(total, SCALE))
    require(total > LIMIT, 'last block bound')
    return (N * (N - 1) // 2 - 29) // 2


# Attaining example by chambersmason, Biology PR 95, matching equal labels.
LEFT = (((6, (12, 11)), ((16, 9), 10)),
        (((14, (17, 3)), (0, (1, 2))), ((15, (13, 4)), ((5, 7), 8))))
RIGHT = (((((6, 13), 2), (3, (10, 8))), ((7, (11, 14)), ((0, 9), 15))),
         ((4, (16, 17)), ((5, 12), 1)))


def split_masks(tree):
    """Each bit records one unordered label pair. Each split owns its pairs."""
    bits = {p: 1 << i for i, p in enumerate(combinations(range(N), 2))}
    flips = []

    def visit(t):
        if isinstance(t, int):
            return [t]
        a, b = map(visit, t)
        flips.append(sum(bits[min(x, y), max(x, y)] for x in a for y in b))
        return a + b

    order = visit(tree)
    require(sorted(order) == list(range(N)), 'witness labels')
    start = sum(bit for (x, y), bit in bits.items() if order.index(x) > order.index(y))
    require(len(flips) == N - 1 and sum(flips) == (1 << len(bits)) - 1, 'witness splits')
    return start, flips


def lower_bound():
    left, moves = split_masks(LEFT)
    right, parts = split_masks(RIGHT)
    orders = [left ^ right]
    for mask in moves:
        orders += [v ^ mask for v in orders]
    best = min(sum(min((v & s).bit_count(), (~v & s).bit_count()) for s in parts)
               for v in orders)
    print('L =', str(LEFT).replace(' ', '') + ';')
    print('R =', str(RIGHT).replace(' ', '') + ';')
    print('Matching: identical labels 0 through 17')
    print('Left layouts:', len(orders), 'minimum crossings:', best)
    return best


if __name__ == '__main__':
    lo = lower_bound()
    hi = upper_bound()
    require(lo == hi == 62, 'interval')
    print(json.dumps({'interval': [str(lo), str(hi)]}))

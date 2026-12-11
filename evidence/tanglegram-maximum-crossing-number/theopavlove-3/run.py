"""Exact maximum tangle crossing number gamma(n) of size-n tanglegrams, for n <= 8.

Quantity: gamma(7), the largest tangle crossing number of a size-7 tanglegram.
Claim:    gamma(7) = 5, printed on the last line as {"interval": ["5", "5"]}.

A tanglegram is a pair of rooted binary trees L, R with n leaves each plus a perfect
matching between the two leaf sets.  A layout chooses the left/right order of the two
children of every internal vertex of L and of R; its crossing number is the number of
pairs of matching edges whose leaves appear in opposite orders on the two sides.
crt(T) is the minimum of that number over all layouts, and gamma(n) = max crt(T).

Everything below is exact integer arithmetic, standard library only, no floating point
and no randomness.  gamma(7) = 5 is proved by enumerating every tanglegram of size 7 up
to relabelling (114345 of them) and evaluating crt exactly; README.md carries the
argument that the enumeration is complete and the value exact.
"""

import json
import sys
from itertools import permutations

# A tree is ('L', label) for a leaf and ('N', left, right) for an internal vertex.
# The two children of an internal vertex are unordered: a layout decides their order.


def leaf(x):
    return ('L', x)


def node(a, b):
    return ('N', a, b)


def leaf_labels(t):
    if t[0] == 'L':
        return [t[1]]
    return leaf_labels(t[1]) + leaf_labels(t[2])


def orders_of(t):
    """Every left-to-right leaf order that a layout of t can produce."""
    if t[0] == 'L':
        return [(t[1],)]
    out = set()
    for x in orders_of(t[1]):
        for y in orders_of(t[2]):
            out.add(x + y)
            out.add(y + x)
    return sorted(out)


def splits(t):
    """For every internal vertex v of t: the leaves below each child, and a_v * b_v."""
    out = []

    def rec(u):
        if u[0] == 'L':
            return [u[1]]
        a = rec(u[1])
        b = rec(u[2])
        out.append((tuple(a), tuple(b), len(a) * len(b)))
        return a + b

    rec(t)
    return out


def positions(order):
    """The position of every leaf in a layout order."""
    return {lab: i for i, lab in enumerate(order)}


def sum_for_order(sp, pos):
    """sum over the internal vertices v of R of min(x_v, a_v*b_v - x_v), for one layout of L.

    x_v counts the pairs (p, q) with p below one child of v, q below the other, whose
    leaves appear in that order in the layout of L that `pos` describes.
    """
    total = 0
    for a, b, ab in sp:
        x = 0
        for p in a:
            pp = pos[p]
            for q in b:
                if pp < pos[q]:
                    x += 1
        total += x if x < ab - x else ab - x
    return total


def crt_formula(L, R):
    """crt(T) from the formula: min over the layouts of L of the sum over the vertices of R.

    Justification: every pair of matching edges has a unique lowest common ancestor v in R,
    and flipping v exchanges exactly the pairs counted by x_v with those counted by
    a_v*b_v - x_v, so the best flip at v is chosen independently and contributes
    min(x_v, a_v*b_v - x_v).  The flip at the root leaves every term unchanged.
    """
    sp = splits(R)
    return min(sum_for_order(sp, positions(o)) for o in orders_of(L))


def inversions(p, q):
    posq = {v: i for i, v in enumerate(q)}
    c = 0
    for i in range(len(p)):
        pi = posq[p[i]]
        for j in range(i + 1, len(p)):
            if pi > posq[p[j]]:
                c += 1
    return c


def crt_definition(L, R):
    """crt(T) straight from the definition: the fewest crossing pairs over all layouts of BOTH trees."""
    return min(inversions(ol, orr) for ol in orders_of(L) for orr in orders_of(R))


def shapes(n):
    """Every unordered binary tree shape with n leaves (1, 1, 1, 2, 3, 6, 11, 23 for n = 1..8)."""
    if n == 1:
        return [leaf(0)]
    out = []
    for k in range(1, n // 2 + 1):
        for a in shapes(k):
            for b in shapes(n - k):
                if k == n - k and repr(a) > repr(b):
                    continue
                out.append(node(a, b))
    return out


def key(t):
    """Canonical name of a labelled tree, with the children of a vertex unordered."""
    if t[0] == 'L':
        return str(t[1])
    a, b = key(t[1]), key(t[2])
    if a > b:
        a, b = b, a
    return '(' + a + ',' + b + ')'


def canonical(shape, n):
    """The shape with its leaves labelled 1, 2, ..., n from left to right (the normal form of L)."""
    it = iter(range(1, n + 1))

    def rec(u):
        if u[0] == 'L':
            return leaf(next(it))
        return node(rec(u[1]), rec(u[2]))

    return rec(shape)


def labelled_trees(shape, n):
    """Every distinct labelling of the leaves of `shape` with 1..n, children unordered."""
    seen = {}
    for perm in permutations(range(1, n + 1)):
        it = iter(perm)

        def rec(u):
            if u[0] == 'L':
                return leaf(next(it))
            return node(rec(u[1]), rec(u[2]))

        t = rec(shape)
        seen.setdefault(key(t), t)
    return list(seen.values())


def shape_bound(shape):
    """sum over the internal vertices of floor(a*b/2): an upper bound for crt, for any L and labelling."""
    total = [0]

    def rec(u):
        if u[0] == 'L':
            return 1
        a = rec(u[1])
        b = rec(u[2])
        total[0] += (a * b) // 2
        return a + b

    rec(shape)
    return total[0]


def best_crt_with(sp, layouts, best):
    """min over the layouts of L (each a position map, in `layouts`) of the sum for R (its splits `sp`).

    Stops as soon as the value is at most `best`, because such a tanglegram cannot improve on it.
    """
    v = None
    for pos in layouts:
        c = sum_for_order(sp, pos)
        if v is None or c < v:
            v = c
            if v <= best:
                return v
    return v


def gamma(n, progress=True):
    """gamma(n) and a witness tanglegram, by enumerating every size-n tanglegram up to relabelling.

    Normal form: relabelling the leaves does not change crt (a layout of the relabelled tree
    is the relabelled layout, and crossings depend only on the relative orders of the matched
    leaves), so L can be taken in the form canonical(shape, n), which fixes the matching as
    the identity, and R can be any labelled tree on 1..n.  Enumerating every shape of L and
    every labelled R therefore meets every size-n tanglegram up to relabelling.
    """
    S = shapes(n)
    Ls = []
    for s in S:
        L = canonical(s, n)
        Ls.append((L, [positions(o) for o in orders_of(L)]))
    bounds = [shape_bound(s) for s in S]
    best, witness = -1, None
    for i in sorted(range(len(S)), key=lambda i: -bounds[i]):
        if bounds[i] <= best:
            break  # crt <= shape_bound(R) <= best, so neither this shape nor any later one can win
        Rs = labelled_trees(S[i], n)
        if progress:
            print("  n=%d: %d labelled trees of shape bound %d" % (n, len(Rs), bounds[i]), file=sys.stderr)
        for R in Rs:
            sp = splits(R)
            for L, layouts in Ls:
                v = best_crt_with(sp, layouts, best)
                if v > best:
                    best, witness = v, (L, R)
                    if progress:
                        print("  n=%d: better tanglegram, crt = %d" % (n, best), file=sys.stderr)
    return best, witness


def main():
    # Control 1: on fixed small tanglegrams the formula equals the definition.
    checked = 0
    for n in (3, 4, 5, 6):
        S = shapes(n)
        for s in S:
            L = canonical(s, n)
            for s2 in S:
                for R in labelled_trees(s2, n)[:2]:
                    a, b = crt_formula(L, R), crt_definition(L, R)
                    if a != b:
                        print("control 1 FAILED at n=%d: formula %d, definition %d" % (n, a, b), file=sys.stderr)
                        return 1
                    checked += 1
    print("control 1: formula = definition on %d fixed small tanglegrams" % checked, file=sys.stderr)

    # Control 2: the same enumeration reproduces the published exact value gamma(8) = 9
    # (Czabarka-Liu-Szekely 2024, Fig. 3) and the small values below it.
    for n, expected in ((4, 1), (5, 2), (6, 4)):
        v, _ = gamma(n, progress=False)
        if v != expected:
            print("control 2 FAILED at n=%d: %d" % (n, v), file=sys.stderr)
            return 1
        print("control 2: gamma(%d) = %d" % (n, v), file=sys.stderr)
    v8, _ = gamma(8, progress=False)
    if v8 != 9:
        print("control 2 FAILED at n=8: %d, the published value is 9" % v8, file=sys.stderr)
        return 1
    print("control 2: gamma(8) = 9, the published exact value (Czabarka-Liu-Szekely 2024)", file=sys.stderr)

    # The quantity: gamma(7).
    g7, (L7, R7) = gamma(7)
    by_definition = crt_definition(L7, R7)
    print("witness of size 7: L = %s" % key(L7), file=sys.stderr)
    print("witness of size 7: R = %s" % key(R7), file=sys.stderr)
    print("witness crt: formula %d, definition %d" % (g7, by_definition), file=sys.stderr)
    if by_definition != g7:
        print("the witness does not have the value the formula gives", file=sys.stderr)
        return 1
    S7 = shapes(7)
    classes = len(S7) * sum(len(labelled_trees(s, 7)) for s in S7)
    print("gamma(7) = %d: %d size-7 tanglegram classes enumerated (%d shapes of L, %d labelled trees R)"
          % (g7, classes, len(S7), sum(len(labelled_trees(s, 7)) for s in S7)), file=sys.stderr)
    print(json.dumps({"interval": [str(g7), str(g7)]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())

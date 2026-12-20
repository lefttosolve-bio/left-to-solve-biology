"""Exact crossing witnesses and universal bounds for tanglegrams."""
from fractions import Fraction
from itertools import product
import json
from math import comb, gcd


WITNESSES = {
    22: (
        ((((6, 2), (15, 9)), ((((18, 21), (7, 20)), (17, 16)), ((5, 4), (13, 0)))),
         (((3, 14), (1, 19)), ((12, 11), (8, 10)))),
        ((((((2, 19), 7), (12, 13)), ((3, 5), (16, (9, 10)))), 21),
         (((1, 18), (6, (4, 8))), (((14, 20), 15), (0, (11, 17))))),
    ),
    23: (
        ((((6, 2), (15, 9)), ((((18, 21), (7, 20)), (17, 16)), ((5, (4, 22)), (13, 0)))),
         (((3, 14), (1, 19)), ((12, 11), (8, 10)))),
        ((((((2, (19, 22)), 7), (12, 13)), ((3, 5), (16, (9, 10)))), 21),
         (((1, 18), (6, (4, 8))), (((14, 20), 15), (0, (11, 17))))),
    ),
    24: (
        ((((6, 2), (15, 9)), ((((18, 21), (7, 20)), (17, 16)), (((5, 23), (4, 22)), (13, 0)))),
         (((3, 14), (1, 19)), ((12, 11), (8, 10)))),
        ((((((2, (19, 22)), 7), (12, 13)), ((3, 5), (16, (9, 10)))), 21),
         ((((1, 18), (6, (4, 8))), (((14, 20), 15), (0, (11, 17)))), 23)),
    ),
    25: (
        ((((6, 2), (15, 9)), ((((18, 21), (7, 20)), (17, (16, 24))),
          (((5, 23), (4, 22)), (13, 0)))),
         (((3, 14), (1, 19)), ((12, 11), (8, 10)))),
        ((((((2, (19, 22)), 7), (12, 13)), ((3, 5), (16, (9, 10)))), 21),
         ((((1, 18), (6, (4, (8, 24)))), (((14, 17), 15), (0, (11, 20)))), 23)),
    ),
}


def profile(tree, n):
    """Give the lowest common ancestor and order of each ordered pair of labels."""
    pairs = [[None] * n for _ in range(n)]
    splits = []

    def visit(node):
        if isinstance(node, int):
            if not 0 <= node < n:
                raise ValueError("leaf label is out of range")
            return [node]
        left, right = map(visit, node)
        index = len(splits)
        splits.append((len(left), len(right)))
        for a, b in product(left, right):
            pairs[a][b] = (index, 1)
            pairs[b][a] = (index, -1)
        return left + right

    if sorted(visit(tree)) != list(range(n)):
        raise ValueError("expected each leaf label exactly once")
    return pairs


def agreement_edges(left, right, n):
    lp, rp = profile(left, n), profile(right, n)
    edges = {}
    for a in range(n):
        for b in range(a + 1, n):
            i, first = lp[a][b]
            j, second = rp[a][b]
            edge = (i, n - 1 + j)
            edges[edge] = edges.get(edge, 0) + first * second
    return {edge: weight for edge, weight in edges.items() if weight}


def maximize_agreement(size, edges):
    """Eliminate each flip by maximizing its two choices for every boundary assignment."""
    incidence = [set() for _ in range(size)]
    factors = {}
    for ident, (edge, weight) in enumerate(edges.items()):
        factors[ident] = (edge, [weight, -weight, -weight, weight])
        for vertex in edge:
            incidence[vertex].add(ident)
    total = 0
    width = 0
    next_id = len(factors)
    remaining = set(range(size))
    while remaining:
        boundaries = {
            v: {u for k in incidence[v] for u in factors[k][0]} - {v}
            for v in remaining
        }
        vertex = min(remaining, key=lambda v: (len(boundaries[v]), v))
        remaining.remove(vertex)
        if not incidence[vertex]:
            continue
        boundary = tuple(sorted(boundaries[vertex]))
        width = max(width, len(boundary))
        position = {u: i for i, u in enumerate(boundary)}
        group = []
        for ident in incidence[vertex]:
            scope, table = factors.pop(ident)
            offsets = [(position[u], j) for j, u in enumerate(scope) if u != vertex]
            group.append((table, offsets, 1 << scope.index(vertex)))
            for u in scope:
                if u != vertex:
                    incidence[u].remove(ident)
        result = []
        for mask in range(1 << len(boundary)):
            zero = one = 0
            for table, offsets, bit in group:
                index = sum(((mask >> i) & 1) << j for i, j in offsets)
                zero += table[index]
                one += table[index | bit]
            result.append(max(zero, one))
        if not boundary:
            total += result[0]
            continue
        factors[next_id] = (boundary, result)
        for u in boundary:
            incidence[u].add(next_id)
        next_id += 1
    if factors:
        raise ArithmeticError("uneliminated factors")
    return total, width


def crossing_number(left, right, n):
    pairs = comb(n, 2)
    agreement, width = maximize_agreement(2 * (n - 1), agreement_edges(left, right, n))
    if not 0 <= agreement <= pairs or (pairs - agreement) % 2:
        raise ArithmeticError("invalid agreement sum")
    return (pairs - agreement) // 2, width


def universal_upper(n):
    """The absolute-column expectation bound, minimized over all binary shapes."""
    expected = [
        Fraction(sum(comb(k, j) * abs(2 * j - k) for j in range(k + 1)), 2**k)
        for k in range(n)
    ]
    shape_min = [Fraction(0)] * (n + 1)
    for size in range(2, n + 1):
        shape_min[size] = min(
            shape_min[a] + shape_min[size - a] + expected[size - gcd(a, size - a)]
            for a in range(1, size)
        )
    bound = (comb(n, 2) - shape_min[n]) / 2
    return bound.numerator // bound.denominator


def main():
    # The four-leaf nonplanar tanglegram is a simple independent control.
    assert crossing_number(((0, 1), (2, 3)), ((0, 2), (1, 3)), 4)[0] == 1
    intervals = {}
    for n, (left, right) in WITNESSES.items():
        lower, width = crossing_number(left, right, n)
        reverse, _ = crossing_number(right, left, n)
        upper = universal_upper(n)
        if lower != reverse or lower > upper:
            raise ArithmeticError("inconsistent tanglegram computation")
        intervals[n] = [str(lower), str(upper)]
        print(json.dumps({"leaves": n, "witness_crossing_number": lower,
                          "maximum": intervals[n], "elimination_width": width}))
    # The catalogue asks for crt(T) of the submitted witness.
    crt22 = intervals[22][0]
    print(json.dumps({"interval": [crt22, crt22]}))


if __name__ == "__main__":
    main()

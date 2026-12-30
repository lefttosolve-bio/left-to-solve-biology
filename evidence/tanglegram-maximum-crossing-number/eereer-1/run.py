"""An exact 257-leaf tanglegram certificate. Standard library only."""
import json
from collections import Counter
from itertools import combinations, product
from math import comb


# Each word is the leaf order of a perfect eight-leaf tree. See PR 299.
WORDS = ("14260537", "14360527", "04261537", "35162407",
         "05261437", "35062417", "25163407", "34062517")

# In group zero, tokens 0 and 16 both stand for the opposite group zero.
SPECIAL = (((((10, 3), 6), (2, 14)), ((12, (8, 1)), 4)),
           (((13, 5), (0, 9)), ((15, 7), (16, 11))))


def balanced(items):
    if len(items) == 1:
        return items[0]
    mid = len(items) // 2
    return balanced(items[:mid]), balanced(items[mid:])


def relabel(tree, label):
    if isinstance(tree, int):
        return label(tree)
    x, y = tree
    return relabel(x, label), relabel(y, label)


def ordinary(i):
    """The ith sixteen-leaf Walsh graft of atlasruntime-2."""
    def bit(j):
        return ((i & j).bit_count() % 2) ^ int(i >= 8 and j == 0)

    half = [2*j + bit(j) for j in map(int, WORDS[i % 8])]
    return balanced(half + [a ^ 1 for a in half])


def witness():
    groups = [SPECIAL] + [ordinary(0 if i == 8 else i) for i in range(1, 16)]
    rows = [relabel(g, lambda j: 256 if j == 16 else 16*i + j)
            for i, g in enumerate(groups)]
    cols = [relabel(g, lambda i: 256 if i == 16 else 16*i + j)
            for j, g in enumerate(groups)]
    # Reverse the identity of the two matching edges in the doubled cell.
    cols[0] = relabel(cols[0], lambda x: 256-x if x in (0, 256) else x)
    return balanced(rows), balanced(cols)


def newick(t):
    if isinstance(t, int):
        return str(t)
    return '(' + newick(t[0]) + ',' + newick(t[1]) + ')'


def analyze(t, splits, assignment=None):
    """Number the internal vertices in preorder, across both trees."""
    if isinstance(t, int):
        return [t]
    i = len(splits)
    splits.append(None)
    a = analyze(t[0], splits, assignment)
    b = analyze(t[1], splits, assignment)
    splits[i] = (a, b)
    return b + a if assignment and assignment[i] else a + b


def orientations(splits, first, last):
    # One entry per pair, keyed by increasing labels. Record whether
    # the larger label precedes the smaller one in the original drawing.
    pairs = {}
    for v in range(first, last):
        x, y = splits[v]
        for a, b in product(x, y):
            key = min(a, b), max(a, b)
            assert a != b and key not in pairs
            pairs[key] = v, a > b
    return pairs


def eliminate(nvars, weights):
    """Maximize signed agreement and count all maximizing flip vectors.

    Tables store (best signed score, number of ways to obtain that score).
    All variables, even isolated ones, are eliminated exactly once.
    """
    graph = {v: set() for v in range(nvars)}
    factors = []
    for (u, v), w in weights.items():
        if not w:
            continue
        graph[u].add(v)
        graph[v].add(u)
        factors.append(((u, v), {(x, y): (w if x == y else -w, 1)
                                 for x, y in product(range(2), repeat=2)}))
    history = []
    total, multiplicity, width = 0, 1, 0
    while graph:
        v = min(graph, key=lambda x: (len(graph[x]), x))
        boundary = tuple(sorted(graph.pop(v)))
        width = max(width, len(boundary))
        for x in boundary:
            graph[x].discard(v)
        for x, y in combinations(boundary, 2):
            graph[x].add(y)
            graph[y].add(x)
        local = [(s, f) for s, f in factors if v in s]
        factors = [(s, f) for s, f in factors if v not in s]
        table, choice = {}, {}
        for bits in product(range(2), repeat=len(boundary)):
            point = dict(zip(boundary, bits))
            results = []
            for flip in (0, 1):
                point[v] = flip
                score, ways = 0, 1
                for scope, factor in local:
                    val, count = factor[tuple(point[x] for x in scope)]
                    score += val
                    ways *= count
                results.append((score, ways))
            best = max(s for s, _ in results)
            table[bits] = best, sum(c for s, c in results if s == best)
            choice[bits] = int(results[1][0] > results[0][0])
        history.append((v, boundary, choice))
        if boundary:
            factors.append((boundary, table))
        else:
            value, count = table[()]
            total += value
            multiplicity *= count
    assert not factors
    assignment = {}
    for v, boundary, choice in reversed(history):
        assignment[v] = choice[tuple(assignment[x] for x in boundary)]
    return total, multiplicity, assignment, width


def certify(left, right):
    splits = []
    a = analyze(left, splits)
    cut = len(splits)
    b = analyze(right, splits)
    n = len(a)
    assert sorted(a) == sorted(b) == list(range(n))
    assert cut == n-1 and len(splits) == 2*n-2
    first = orientations(splits, 0, cut)
    second = orientations(splits, cut, len(splits))
    assert first.keys() == second.keys() and len(first) == comb(n, 2)
    weights = Counter()
    for pair, (u, x) in first.items():
        v, y = second[pair]
        weights[u, v] += 1 if x == y else -1
    best, count, flips, width = eliminate(len(splits), weights)
    rest = comb(n, 2) - best
    assert rest % 2 == 0
    layouts = []
    lorder = analyze(left, layouts, flips)
    rorder = analyze(right, layouts, flips)
    rank = {x: i for i, x in enumerate(rorder)}
    direct = sum(rank[x] > rank[y] for x, y in combinations(lorder, 2))
    assert direct == rest // 2
    return dict(n=n, crossings=direct, signed_max=best, max_boundary=width,
                minimizing_layout_pairs=count, left_order=lorder, right_order=rorder)


if __name__ == "__main__":
    L, R = witness()
    result = certify(L, R)
    assert result['n'] == 257
    print(json.dumps(dict(L=newick(L)+';', R=newick(R)+';', matching='equal labels')))
    print(json.dumps(result))
    value = str(result['crossings'])
    print(json.dumps(dict(interval=[value, value])))

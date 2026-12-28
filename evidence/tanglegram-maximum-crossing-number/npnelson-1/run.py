"""Exact minimum crossings of an explicit 100-leaf tanglegram. No dependencies."""

import ast
import json
from collections import Counter
from itertools import combinations

TREE = "((((((0,1),((2,3),(4,5))),((6,7),((8,9),(10,11)))),(((12,13),((14,15),(16,17))),((18,19),((20,21),(22,23))))),((((24,25),((26,27),(28,29))),((30,31),((32,33),(34,35)))),(((36,37),((38,39),(40,41))),(((42,43),(44,45)),((46,47),(48,49)))))),(((((50,51),((52,53),(54,55))),((56,57),((58,59),(60,61)))),(((62,63),((64,65),(66,67))),((68,69),((70,71),(72,73))))),((((74,75),((76,77),(78,79))),((80,81),((82,83),(84,85)))),(((86,87),((88,89),(90,91))),(((92,93),(94,95)),((96,97),(98,99)))))));"
MATCH = [
    85,
    27,
    23,
    62,
    45,
    73,
    75,
    6,
    99,
    3,
    50,
    47,
    76,
    28,
    94,
    37,
    18,
    60,
    57,
    12,
    33,
    64,
    8,
    90,
    1,
    59,
    83,
    39,
    70,
    15,
    88,
    42,
    11,
    97,
    55,
    31,
    87,
    40,
    81,
    20,
    24,
    68,
    34,
    52,
    78,
    17,
    4,
    92,
    49,
    66,
    54,
    44,
    71,
    16,
    93,
    41,
    25,
    51,
    82,
    2,
    7,
    74,
    98,
    21,
    65,
    46,
    30,
    84,
    9,
    86,
    29,
    61,
    22,
    69,
    43,
    96,
    19,
    58,
    35,
    89,
    56,
    10,
    36,
    67,
    80,
    14,
    79,
    48,
    5,
    72,
    95,
    26,
    91,
    13,
    38,
    53,
    63,
    32,
    77,
    0,
]


def unpack(text, n):
    """Both trees use this same numbered Newick shape."""
    assert text.endswith(";")
    tree = ast.literal_eval(text[:-1])
    children = {}
    lca = {}

    def visit(t, u):
        if type(t) is int:
            return [t]
        a, b = t
        children[u] = (2 * u, 2 * u + 1)
        l = visit(a, 2 * u)
        r = visit(b, 2 * u + 1)
        for i in l:
            for j in r:
                lca[i, j] = lca[j, i] = u
        return l + r

    assert visit(tree, 1) == list(range(n))
    assert len(children) == n - 1 and len(lca) == n * (n - 1)
    return tree, lca


def matrix(match, lca):
    n = len(match)
    assert sorted(match) == list(range(n))
    weights = Counter()
    for i, j in combinations(range(n), 2):
        a, b = match[i], match[j]
        weights[-lca[a, b], lca[i, j]] += 1 if a < b else -1
    return {k: w for k, w in weights.items() if w}


def maximize(edges):
    """Maximize sum of signed edge weights by exact binary variable elimination."""
    graph = {}
    factors = []
    for (a, b), w in edges.items():
        graph.setdefault(a, set()).add(b)
        graph.setdefault(b, set()).add(a)
        factors.append(((a, b), (w, -w, -w, w)))
    answer = 0
    history = []
    width = 0
    while graph:
        u = min(graph, key=lambda v: (len(graph[v]), v))
        neighbors = tuple(sorted(graph.pop(u)))
        width = max(width, len(neighbors))
        for v in neighbors:
            graph[v].remove(u)
            graph[v].update(neighbors)
            graph[v].remove(v)
        # u is first so masks 2k and 2k+1 differ only in u.
        bag = (u,) + neighbors
        bucket = [(vs, z) for vs, z in factors if u in vs]
        factors = [(vs, z) for vs, z in factors if u not in vs]
        scores = [0] * (1 << len(bag))
        for vs, vals in bucket:
            # local index of each global mask by incremental bit removal
            bits = [1 << vs.index(v) if v in vs else 0 for v in bag]
            local = [0]
            for bit in bits:
                local.extend([mask | bit for mask in local])
            for k, t in enumerate(local):
                scores[k] += vals[t]
        even, odd = scores[::2], scores[1::2]
        pick = [int(a < b) for a, b in zip(even, odd)]
        history.append((u, neighbors, pick))
        out = list(map(max, even, odd))
        if neighbors:
            factors.append((neighbors, out))
        else:
            answer += out[0]
    assert not factors
    signs = {}
    for u, vs, pick in reversed(history):
        signs[u] = pick[sum(signs[v] << j for j, v in enumerate(vs))]
    assert answer == sum(
        w if signs[a] == signs[b] else -w for (a, b), w in edges.items()
    )
    return answer, signs, width


def layout(tree, signs, side, u=1):
    if type(tree) is int:
        return [tree]
    l = layout(tree[0], signs, side, 2 * u)
    r = layout(tree[1], signs, side, 2 * u + 1)
    return r + l if signs.get(side * u, 0) else l + r


def check(text, match, claimed):
    n = len(match)
    tree, lca = unpack(text, n)
    edges = matrix(match, lca)
    optimum, signs, width = maximize(edges)
    left = layout(tree, signs, 1)
    right = layout(tree, signs, -1)
    position = {v: i for i, v in enumerate(right)}
    inv = sum(position[match[a]] > position[match[b]] for a, b in combinations(left, 2))
    assert 2 * inv + optimum == n * (n - 1) // 2 and inv == claimed
    return inv, optimum, width, len(edges)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    value, optimum, width, edges = check(TREE, MATCH, 2318)
    print("L and R", TREE)
    print("matching", MATCH)
    print(
        "nonzero entries",
        edges,
        "width",
        width,
        "maximum agreement minus disagreement",
        optimum,
    )
    print(json.dumps({"interval": [str(value), str(value)]}))

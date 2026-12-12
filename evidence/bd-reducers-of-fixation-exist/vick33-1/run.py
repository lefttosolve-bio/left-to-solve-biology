"""Exact certificate for the twelve-vertex unweighted Bd reducer."""
from collections import Counter
from math import gcd, lcm, prod
import json

FULL = (1 << 12) - 1
# Each triangle begins with a degree-three vertex. The other two are hubs.
EDGES = [(s+i, s+j) for s in (0, 3, 6, 9) for i in range(3) for j in range(i)]
EDGES += [(0, 3), (6, 9)]
EDGES += [(i, j) for i in (1, 2, 4, 5) for j in (7, 8, 10, 11)]
degree = Counter(i for edge in EDGES for i in edge)
assert len(set(tuple(sorted(e)) for e in EDGES)) == len(EDGES) == 30
assert all(degree[i] == (6 if i % 3 else 3) for i in range(12))
reached = {0}
for _ in range(11):
    for i, j in EDGES:
        if i in reached or j in reached:
            reached.update((i, j))
assert len(reached) == 12


def key(x):
    def triangle(i):
        return ((x >> i) & 1, ((x >> (i+1)) & 3).bit_count())

    def side(i):
        return tuple(sorted((triangle(i), triangle(i+3))))

    return tuple(sorted((side(0), side(6))))


representatives = {key(x): x for x in range(FULL+1)}
states = sorted(representatives, key=lambda k: representatives[k].bit_count())
index = {k:i for i,k in enumerate(states)}
N = len(states) - 2
assert N == 229 and index[key(0)] == 0 and index[key(FULL)] == N+1


def jumps(x):
    counts = Counter()
    for i, j in EDGES:
        a, b = (x >> i) & 1, (x >> j) & 1
        if a != b:
            counts[a, index[key(x ^ (1 << j))]] += 6 // degree[i]
            counts[b, index[key(x ^ (1 << i))]] += 6 // degree[j]
    return counts


rows = [jumps(representatives[k]) for k in states]
for x in range(FULL+1):
    assert jumps(x) == rows[index[key(x)]]
for row in rows[1:-1]:
    factor = gcd(*row.values())
    for k in row:
        row[k] //= factor


def order():
    # Simultaneous row and column permutation to reduce fill.
    graph = {i:{j for _,j in rows[i] if 0 < j <= N} for i in range(1,N+1)}
    for i in graph:
        for j in graph[i]:
            graph[j].add(i)
    result = []
    while graph:
        i = min(graph, key=lambda i: (len(graph[i]), i))
        neighbors = graph.pop(i)
        for j in neighbors:
            graph[j].discard(i)
            graph[j].update(neighbors - {j})
        result.append(i)
    return result


ORDER = order()
POS = {i:k for k,i in enumerate(ORDER)}
POS[N+1], POS[0] = N, N+1


def exact(x, y):
    q, rem = divmod(x, y)
    assert rem == 0
    return q


def determinants(r):
    # The last two columns correspond to fixation and extinction.
    matrix = []
    for j in ORDER:
        row = {}
        total = 0
        for (mutant, i), v in rows[j].items():
            rate = v*r if mutant else v
            total += rate
            row[POS[i]] = row.get(POS[i], 0) - rate
        row[POS[j]] = total
        matrix.append(row)
    for background in (0, FULL):
        matrix.append(Counter(POS[index[key(background ^ (1 << i))]]
                              for i in range(12)))

    # Each stored row equals its current Schur row times scale[j].
    scale = [1]*(N+2)
    leading = 1
    for k in range(N):
        pivot = matrix[k]
        if scale[k] != leading:
            pivot = {i:exact(x*leading, scale[k]) for i,x in pivot.items()}
        new = pivot.pop(k)
        assert new > 0
        for j in range(k+1, N+2):
            row = matrix[j]
            v = row.pop(k, 0)
            if not v:
                continue
            z = {i:x*new for i,x in row.items()}
            for i,x in pivot.items():
                z[i] = z.get(i, 0) - v*x
            matrix[j] = {i:exact(x, scale[j]) for i,x in z.items() if x}
            scale[j] = new
        leading = new
    return (leading, exact(matrix[N][N]*leading, scale[N]),
            exact(matrix[N+1][N+1]*leading, scale[N+1]))

def interpolate(vals):
    # Homogeneous Lagrange interpolation at [a:b].
    f = [1]
    for a,b in vals:
        f = [b*x - a*y for x,y in zip([0]+f, f+[0])]
    ds = [prod(a*v-b*u for u,v in vals if (u,v)!=(a,b)) for a,b in vals]
    scale = lcm(*ds)
    out = [[0]*len(vals) for _ in range(2)]
    for ((a,b), pair), den in zip(vals.items(), ds):
        t = 0
        for i in reversed(range(len(vals))):
            t, rem = divmod(f[i+1]+a*t, b)
            assert rem == 0
            for row, y in zip(out, pair):
                row[i] += t*(scale//den)*y
        assert -a*t == f[0]
    for row in out:
        for i,y in enumerate(row):
            row[i], rem = divmod(y,scale)
            assert rem == 0
    return out

def certificate(vals):
    D, Q = interpolate(vals)
    assert D==D[::-1] and all(x>0 for x in D)
    assert Q[:11]==[0]*11 and all(x>0 for x in Q[11:])
    assert sum(D)==sum(Q)
    # P = (12 r^11 D - (1+...+r^11) Q) / r^11
    P=[12*x - sum(Q[i:i+12]) for i,x in enumerate(D)]
    for _ in range(2):
        for i in range(1,len(P)):
            P[i] += P[i-1]
        assert P.pop()==0
    assert P[-2:] == [0, 0] and all(x > 0 for x in P[:-2])
    return D,Q,P


def run():
    vals = {}
    for r in range(1, 117):
        d, q, h = determinants(r)
        if r <= 115:
            vals[r, 1] = (d, q)
        if r > 1:
            vals[1, r] = (d, h)
        else:
            assert d == q == h
    assert len(vals) == N+1
    D, Q, P = certificate(vals)
    print("Degrees of D, Q and reduced sign polynomial:", N, N, len(P)-3)
    print(json.dumps({"interval": ["1","1"]}))


if __name__ == "__main__":
    run()

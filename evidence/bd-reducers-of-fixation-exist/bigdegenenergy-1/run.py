#!/usr/bin/env python3
"""Find and certify a weighted Bd reducer by exact integer arithmetic."""
import itertools
import json
import math
import sys

# Polynomials are tuples in ascending order, with () denoting zero.
def trim(a):
    n = len(a)
    while n and a[n - 1] == 0:
        n -= 1
    return tuple(a[:n])


def add(a, b):
    c = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        c[i] += x
    for i, x in enumerate(b):
        c[i] += x
    return trim(c)


def scale(a, k):
    return trim(tuple(k * x for x in a))


def mul(a, b):
    if not a or not b:
        return ()
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return trim(c)


def div_monic(a, b):
    assert len(b) >= 2 and b[-1] == 1
    if len(a) < len(b):
        return (), a
    work = list(a)
    q = [0] * (len(a) - len(b) + 1)
    for k in reversed(range(len(q))):
        q[k] = work[k + len(b) - 1]
        for j, v in enumerate(b):
            work[k + j] -= q[k] * v
    return trim(q), trim(work)


def det(A):
    n = len(A)
    result = ()
    for p in itertools.permutations(range(n)):
        if not all(A[i][j] for i, j in enumerate(p)):
            continue
        inversions = sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        term = ((-1) ** inversions,)
        for i, j in enumerate(p):
            term = mul(term, A[i][j])
        result = add(result, term)
    return result


def counts(mask):
    return ((mask & 3).bit_count(), (mask & 12).bit_count())


def build(w):
    # Vertices 0,1 and 2,3 are the two groups. Work from all 16 masks,
    # then check that the two group counts are sufficient to lump the rates.
    n = len(w)
    full = (1 << n) - 1
    assert n == 4 and all(len(row) == n for row in w)
    for i in range(n):
        assert w[i][i] == 0
        for j in range(n):
            assert w[i][j] == w[j][i] >= 0
    seen = {0}
    while True:
        more = seen | {v for u in seen for v in range(n) if w[u][v] > 0}
        if more == seen:
            break
        seen = more
    assert len(seen) == n
    degree = [sum(row) for row in w]
    L = math.lcm(*degree)
    rates = {}
    for mask in range(1, full):
        row = {}
        for u in range(n):
            mutant = (mask >> u) & 1
            for v in range(n):
                if not w[u][v] or mutant == ((mask >> v) & 1):
                    continue
                target = counts(mask ^ (1 << v))
                c = (L // degree[u]) * w[u][v]
                term = (0, c) if mutant else (c,)
                row[target] = add(row.get(target, ()), term)
        source = counts(mask)
        assert source not in row
        if source in rates:
            assert rates[source] == row, 'Lumping failed'
        else:
            rates[source] = row
    states = sorted(rates)
    assert len(states) == 7
    index = {s: i for i, s in enumerate(states)}
    A = [[() for _ in states] for _ in states]
    B = [() for _ in states]
    for s, row in rates.items():
        i = index[s]
        for t, val in row.items():
            A[i][i] = add(A[i][i], val)
            if t in index:
                j = index[t]
                A[i][j] = add(A[i][j], scale(val, -1))
            elif t == counts(full):
                B[i] = add(B[i], val)
            else:
                assert t == counts(0)
    return A, B, [index[counts(1 << u)] for u in range(n)]


def fixation(w):
    A, b, singleton_cols = build(w)
    d = scale(det(A), len(singleton_cols))
    assert d
    u = ()
    for j in sorted(set(singleton_cols)):
        m = [row.copy() for row in A]
        for i in range(len(m)):
            m[i][j] = b[i]
        u = add(u, scale(det(m), singleton_cols.count(j)))
    g = math.gcd(*d, *u)
    if d[-1] < 0:
        g = -g
    return tuple(x // g for x in u), tuple(x // g for x in d)


def find_certificate():
    print('Searching K_{2,2} plus one integer-weighted chord.', file=sys.stderr)
    for k in range(1, 33):
        w = ((0, 0, 1, 1), (0, 0, 1, 1), (1, 1, 0, k), (1, 1, k, 0))
        u, d = fixation(w)
        n = len(w)
        moran = (1,) * n
        top = (0,) * (n - 1) + (1,)
        gap = add(mul(top, d), scale(mul(moran, u), -1))
        factor = mul(top, mul((-1, 1), (-1, 1)))
        q, rem = div_monic(gap, factor)
        if min(d) <= 0 or rem or not q or min(q) <= 0:
            continue
        assert gap == mul(factor, q)
        print(f'Certified weight matrix: {w}', file=sys.stderr)
        print(f'Fixation numerator coefficients: {u}', file=sys.stderr)
        print(f'Fixation denominator coefficients: {d}', file=sys.stderr)
        print(f'Coefficients of cleared gap divided by r^{n-1}(r-1)^2: {q}',
              file=sys.stderr)
        return True
    raise RuntimeError('No certificate found in the search range')


if __name__ == '__main__':
    exists = int(find_certificate())
    print(json.dumps({'interval': [str(exists), str(exists)]}))

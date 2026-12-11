#!/usr/bin/env python3
"""Exact modular certificate; certify(n) returns polynomials in ascending order."""
import itertools
import json
import math
import sys

import numpy as np


MAX_N = 24


def chain(n):
    size = (n, n, 1, 1)
    degree = (2*n, 2*n, n+1, n+1)
    scale = math.lcm(*degree)
    adj = ((0, 1, 2), (0, 1, 3), (0, 3), (1, 2))
    empty, full = (0,)*4, size

    def rep(s):
        i, j, a, b = s
        return min(s, (j, i, b, a))

    states = sorted((s for s in itertools.product(*(range(k+1) for k in size))
                     if s == rep(s) and s not in (empty, full)),
                    key=lambda s: (sum(s), s))
    m = len(states)
    assert m == 2*(n+1)**2+n-1
    ix = {s: i for i, s in enumerate(states)}
    c = [0]*m
    for g, k in enumerate(size):
        c[ix[rep(tuple(int(h == g) for h in range(4)))]] += k
    entries = []
    rhs = []
    bound_sq = sum(x*x for x in c)
    for i, s in enumerate(states):
        row = {i: [0, 0]}
        for g in range(4):
            for h in adj[g]:
                for typ, delta in ((0, -1), (1, 1)):
                    pairs = ((size[g]-s[g])*s[h] if typ == 0 else
                             s[g]*(size[h]-s[h]))
                    if not pairs:
                        continue
                    w = pairs*(scale//degree[g])
                    dst = s[:h]+(s[h]+delta,)+s[h+1:]
                    row[i][typ] += w
                    if dst != empty:
                        j = m if dst == full else ix[rep(dst)]
                        row.setdefault(j, [0, 0])[typ] -= w
        z0, z1 = row.pop(m, [0, 0])
        assert z0 == 0
        # Divide the entire equation by a positive integer, not by a polynomial.
        d = math.gcd(z1, *(v for pair in row.values() for v in pair))
        b = -z1//d
        rhs.append(b)
        squares = b*b
        for j, (v, u) in sorted(row.items()):
            v, u = v//d, u//d
            assert abs(v)+abs(u) < 2**30
            entries.append((i, j, v, u))
            squares += (abs(v)+abs(u))**2
        bound_sq *= squares
    return entries, rhs, c, math.isqrt(bound_sq)


def primes(L):
    p = ((2**31-2)//(2*L))*(2*L)+1
    while p > 2**30:
        if all(p % d for d in range(3, math.isqrt(p)+1, 2)):
            yield p
        p -= 2*L
    raise ArithmeticError('prime search exhausted')


def vinv(a, p):
    # p is prime and each component of a is nonzero. No signed overflow.
    e = p-2
    b = a.copy()  # e is odd
    while e > 1:
        e >>= 1
        a = a*a % p
        if e & 1:
            b = b*a % p
    return b


def interpolate(values, root, a, p, rev):
    L = len(rev)
    z = values[:, rev].copy()
    w = pow(root, -1, p)
    h = 1
    while h < L:
        step = pow(w, L//(2*h), p)
        powers = np.array([pow(step, k, p) for k in range(h)], dtype=np.int64)
        y = z.reshape(-1, L//(2*h), 2*h)
        left = y[:, :, :h].copy()
        right = y[:, :, h:]*powers % p
        y[:, :, :h] = (left+right) % p
        y[:, :, h:] = (left-right) % p
        h *= 2
    norm = pow(L, -1, p)
    ai = pow(a, -1, p)
    powers = np.array([norm*pow(ai, k, p) % p for k in range(L)], dtype=np.int64)
    return z*powers % p


def evaluate(entries, b, c, right, below, L, p):
    m = len(b)
    a = next(x for x in range(2, p) if pow(x, (p-1)//2, p) == p-1)
    root = pow(a, (p-1)//L, p)
    points = np.array([a*pow(root, i, p) % p for i in range(L)], dtype=np.int64)
    H = np.zeros((m, m, L), dtype=np.int64)
    for i, j, v, u in entries:
        H[i, j] = (v+u*points) % p
    rhs = np.array(b, dtype=np.int64)[:, None]*points % p
    det = np.ones(L, dtype=np.int64)
    for i in range(m):
        pivot = H[i, i]
        if np.any(pivot == 0):
            return None  # discard prime; no assumption of nonzero minors needed
        det = det*pivot % p
        inv = vinv(pivot, p)
        rows = slice(i+1, below[i])
        cols = slice(i+1, right[i])
        f = H[rows, i]*inv % p
        block = H[rows, cols]
        block -= f[:, None, :]*H[i, cols]
        np.remainder(block, p, out=block)
        rhs[rows] = (rhs[rows]-f*rhs[i]) % p
        # Normalize upper part of equation for efficient back substitution.
        H[i, cols] = H[i, cols]*inv % p
        rhs[i] = rhs[i]*inv % p
    for i in range(m-1, -1, -1):
        cols = slice(i+1, right[i])
        # Sum only after reducing products. At most m*(p-1) in this sum.
        rhs[i] = (rhs[i] - np.sum(H[i, cols]*rhs[cols] % p, axis=0)) % p
    q = sum(c[i]*rhs[i] for i in range(m) if c[i]) % p
    return np.array([det, det*q % p]), root, a


def shift_one(poly):
    # Coefficients of poly(1+t), by Horner multiplication by 1+t.
    cur = [poly[-1]]
    for v in reversed(poly[:-1]):
        cur = [cur[0]+v]+[x+y for x, y in zip(cur, cur[1:])]+[cur[-1]]
    return cur


def certify(n):
    entries, b, c, B = chain(n)
    m = len(b)
    assert m*(2**31) < 2**63 and sum(c)*(2**31) < 2**63
    right, below = [0]*m, [0]*m
    for i, j, _, _ in entries:
        right[i] = max(right[i], j+1)
        below[j] = max(below[j], i+1)
    right = list(itertools.accumulate(right, max))
    below = list(itertools.accumulate(below, max))
    L = 1 << m.bit_length()
    bits = L.bit_length()-1
    rev = [int(f'{i:0{bits}b}'[::-1], 2) for i in range(L)]
    accum = [[0]*(m+1) for _ in range(2)]
    P, count = 1, 0
    N = 2*n+2
    print(f'order {N}: {m} transient orbits, CRT bound {B.bit_length()} bits', file=sys.stderr, flush=True)
    for p in primes(L):
        result = evaluate(entries, b, c, right, below, L, p)
        if result is None:
            continue
        vals, root, a = result
        residues = interpolate(vals, root, a, p, rev)
        assert not np.any(residues[:, m+1:])
        recip = pow(P, -1, p)
        accum = [[x+P*((y-x)*recip % p) for x, y in zip(row, lin)]
                 for row, lin in zip(accum, residues.tolist())]
        P *= p
        count += 1
        if P > 2*B:
            break
    assert P > 2*B
    D, Q = [[x if 2*x < P else x-P for x in row] for row in accum]
    assert all(abs(x) <= B for x in D+Q)
    den = shift_one(D)
    assert den[0] > 0 and all(x >= 0 for x in den)
    G = [0]*(m+N)
    for k, x in enumerate(D):
        G[k+N-1] += N*x
    for k, x in enumerate(Q):
        for j in range(N):
            G[k+j] -= x
    gap = shift_one(G)
    assert all(x >= 0 for x in gap) and any(x > 0 for x in gap)
    print(f'order {N} certified with {count} primes; first positive gap term t^{next(i for i,x in enumerate(gap) if x)}',
          file=sys.stderr, flush=True)
    return D, Q, gap


def main():
    last = 0
    for n in range(2, MAX_N//2):
        certify(n)
        last = 2*n+2
    assert last == MAX_N and last > 10
    print(json.dumps({'interval': [str(last), str(last)]}))


if __name__ == '__main__':
    main()

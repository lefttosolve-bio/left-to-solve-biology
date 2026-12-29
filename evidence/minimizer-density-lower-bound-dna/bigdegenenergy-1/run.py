#!/usr/bin/env python3
"""Synthesize and check a forward scheme using integer arithmetic only."""
from fractions import Fraction
from itertools import product
import json
import sys

W, K, Q = 3, 4, 4
N = W + K
L = N - 1


def words(q):
    return product(range(q), repeat=L)


def encode(word, q):
    i = 0
    for x in word:
        i = i * q + x
    return i


def rotation_orbits(q):
    """Each orbit is in the order given by cyclic left shift."""
    m = q**N
    high = q**L
    seen = bytearray(m)
    for s in range(m):
        if seen[s]:
            continue
        cycle = []
        t = s
        while not seen[t]:
            seen[t] = 1
            cycle.append(t)
            t = (q*t) % m + t // high
        if t != s:
            raise ArithmeticError('rotation did not close')
        yield cycle


def binary_scheme():
    """Find the binary seed by finite-domain constraint search."""
    def legal(row):
        pairs = tuple(zip(row, row[1:] + row[:1]))
        return (all(a <= b + 1 for a, b in pairs)
                and sum(a != b + 1 for a, b in pairs) == (N + W - 1)//W)

    patterns = tuple(p for p in product(range(W), repeat=N) if legal(p))
    cycles = tuple(tuple(s//2 for s in c) for c in rotation_orbits(2)
                   if len(c) == N)

    def search(domains):
        # Each bit mask records the still-possible offsets of a window.
        while True:
            before = domains[:]
            for cycle in cycles:
                support = [0]*N
                for row in patterns:
                    if all(domains[i] & (1 << x) for i, x in zip(cycle, row)):
                        for j, x in enumerate(row):
                            support[j] |= 1 << x
                for i, m in zip(cycle, support):
                    domains[i] &= m
                    if not domains[i]:
                        return None
            if domains == before:
                break
        i = min((i for i, m in enumerate(domains) if m.bit_count() > 1),
                key=lambda j: (domains[j].bit_count(), j), default=None)
        if i is None:
            return tuple(m.bit_length() - 1 for m in domains)
        for x in range(W):
            if domains[i] & (1 << x):
                trial = domains[:]
                trial[i] = 1 << x
                solution = search(trial)
                if solution is not None:
                    return solution
        return None

    d = [(1 << W)-1] * (2**L)
    d[1] = 1 << (W - 1)  # 000001
    d[2**(L-1)] = 1      # 100000
    result = search(d)
    if result is None:
        raise ArithmeticError('no binary seed found')
    return result


def build_scheme():
    """Return f in base-4 index order, with A,C,G,T = 0,1,2,3."""
    binary = f = binary_scheme()
    for q in range(3, Q + 1):
        new = q - 1
        f = tuple(binary[encode((x == new for x in u), 2)]
                  if all(x in (0, new) for x in u)
                  else f[encode((0 if x == new else x for x in u), q-1)]
                  for u in words(q))
    return f


def count_charged(f, q):
    windows = q**L
    if len(f) != windows or any(not 0 <= x < W for x in f):
        raise ArithmeticError('invalid lookup table')
    charged = 0
    for s in range(q**N):
        a, b = f[s//q], f[s % windows]
        if a > b + 1:
            raise ArithmeticError(f'forward violation at context {s}')
        charged += (a != b + 1)
    return charged


def necklace_lower_count(q):
    primitive = {}
    bound = 0
    for p in range(1, N+1):
        if N % p:
            continue
        primitive[p] = q**p - sum(a for e, a in primitive.items() if p % e == 0)
        necklaces, rem = divmod(primitive[p], p)
        if rem:
            raise ArithmeticError('nonintegral necklace count')
        bound += necklaces * ((p + W - 1)//W)
    return bound


def main():
    f = build_scheme()
    print(f'Synthesized ({W},{K}) scheme with {len(f)} entries', file=sys.stderr)
    count = count_charged(f, Q)
    if count != necklace_lower_count(Q):
        raise ArithmeticError('scheme does not attain the lower bound')
    # For comparison: t=1 mod-minimizer, leftmost least symbol, same window.
    reference = tuple(u.index(min(u)) % W for u in words(Q))
    ref_count = count_charged(reference, Q)
    if count >= ref_count:
        raise ArithmeticError('reference scheme was not strictly improved')
    den = Q**N
    print(f'Checked all {den} contexts: {count} charged (reference {ref_count})',
          file=sys.stderr)
    density = str(Fraction(count, den))
    print(json.dumps({'interval': [density, density]}))


if __name__ == '__main__':
    main()

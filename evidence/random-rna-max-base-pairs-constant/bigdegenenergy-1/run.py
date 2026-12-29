"""Exact lower and upper certificates for the uniform RNA pairing constant."""
import json
import sys
from fractions import Fraction

import numpy as np


# Alphabet order A, C, G, U. A one denotes an allowed pair.
COMPAT = ((0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 1), (1, 0, 1, 0))


def lower_bound():
    # State = two w-letter suffixes and two binary vectors of w arm drops.
    w = 3
    mask = (1 << (2 * w)) - 1
    count = 1 << (6 * w)
    ids = np.arange(count, dtype=np.int32)
    a = ids >> (4 * w)
    b = (ids >> (2 * w)) & mask
    m = np.array(COMPAT, dtype=np.int32)
    suffix_a = [None] + [(a >> (2 * (k - 1))) & 3 for k in range(1, w + 1)]
    suffix_b = [None] + [(b >> (2 * (k - 1))) & 3 for k in range(1, w + 1)]

    def old_arm(offset):
        arm = [np.zeros(count, dtype=np.int32)]
        for k in range(w):
            arm.append(arm[-1] - ((ids >> (offset + k)) & 1))
        return arm

    def advance(arm, suffix, new_letter):
        other_arm = [None] * (w + 1)
        for k in range(w, 0, -1):
            v = np.maximum(arm[k - 1], arm[k] + m[new_letter, suffix[k]])
            if k < w:
                v = np.maximum(v, other_arm[k + 1])
            other_arm[k] = v
        return other_arm

    row, col = old_arm(0), old_arm(w)
    rows = [advance(row, suffix_b, x) for x in range(4)]
    cols = [advance(col, suffix_a, y) for y in range(4)]

    destinations = []
    total_gain = np.zeros(count, dtype=np.int64)
    for x in range(4):
        for y in range(4):
            gain = np.maximum(np.maximum(rows[x][1], cols[y][1]), m[x, y])
            assert 0 <= int(gain.min()) <= int(gain.max()) <= 1
            total_gain += gain
            new_a = ((a << 2) | x) & mask
            new_b = ((b << 2) | y) & mask
            target = (new_a << (4 * w)) | (new_b << (2 * w))
            for i, arm in enumerate((rows[x], cols[y])):
                prev = gain
                for k in range(1, w + 1):
                    drop = prev - arm[k]
                    assert 0 <= int(drop.min()) <= int(drop.max()) <= 1
                    target |= drop << (i * w + k - 1)
                    prev = arm[k]
            assert 0 <= int(target.min()) <= int(target.max()) < count
            destinations.append(target)

    scale = 1 << 40
    steps = 40
    # Each update increases the global upper bound on V by at most scale.
    # The undivided accumulator is thus at most 16 * steps * scale.
    assert 16 * steps * scale < 1 << 63
    scaled_gain = total_gain * scale
    v = np.zeros(count, dtype=np.int64)
    for _ in range(steps):
        h = scaled_gain.copy()
        for target in destinations:
            h += v[target]
        h //= 16
        d = int((h - v).min())
        v = h
    # Use the last Bellman residual and round down to a millionth.
    grid = 10**6
    print(f'Lower certificate: {count} states, residual {d}/{scale}', file=sys.stderr)
    return Fraction((d * grid) // (2 * scale), grid)


def solve(matrix, rhs):
    """Exact dense Gauss-Jordan elimination."""
    n = len(rhs)
    a = [list(row) + [y] for row, y in zip(matrix, rhs)]
    for j in range(n):
        p = next(i for i in range(j, n) if a[i][j] != 0)
        a[j], a[p] = a[p], a[j]
        pivot = a[j][j]
        a[j] = [x / pivot for x in a[j]]
        for i in range(n):
            if i != j:
                c = a[i][j]
                a[i] = [x - c * y for x, y in zip(a[i], a[j])]
    x = [row[-1] for row in a]
    assert all(sum(a * b for a, b in zip(row, x)) == y for row, y in zip(matrix, rhs))
    return x


def upper_bound():
    # z is the length activity; b is the cap per compatible ordered
    # endpoint type of a whole paired block, including its interior.
    z, b = Fraction(7, 50), Fraction(41, 5000)
    u = z / 4
    m = COMPAT
    deg = list(map(sum, m))
    mat = [[Fraction(0) for _ in range(8)] for _ in range(8)]
    for a in range(4):
        for c in range(4):
            mat[a][c] = u
            mat[a][4 + c] = b * sum(m[c][d] * (1 - m[a][d]) for d in range(4))
            mat[4 + a][c] = u * (1 - m[a][c])
            mat[4 + a][4 + c] = b * deg[c]
    assert all(min(row) >= 0 and sum(row) < 1 for row in mat)
    first = [u] * 4 + [b * d for d in deg]
    cont = solve([[(i == j) - mat[i][j] for j in range(8)] for i in range(8)], [1] * 8)
    f = 1 + sum(a * c for a, c in zip(first, cont))
    assert f >= 1 / (1 - z)
    interior = f - 1 - z - z*z
    assert interior > 0
    t = 16 * b / (z*z * interior)
    assert t > 1 and t * (z / 4)**2 * interior == b

    # Smallest grid point p/q whose exponential tail factor z*t**(p/q)
    # exceeds one; only integer powers and comparisons are needed.
    q = 10000
    zn, zd = z.numerator**q, z.denominator**q
    tn, td = t.numerator, t.denominator

    def passes(p):
        return zn * tn**p > zd * td**p

    lo, hi = 0, q // 2
    assert not passes(lo) and passes(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    assert passes(hi)
    print(f'Upper certificate: weighted sum <= {f}, pair activity {t}', file=sys.stderr)
    return Fraction(hi, q)


def main():
    lo = lower_bound()
    hi = upper_bound()
    assert Fraction(30, 100) < lo <= hi < Fraction(49, 100)
    assert hi - lo < Fraction(1, 10)
    print(json.dumps({'interval': [str(lo), str(hi)]}))


if __name__ == '__main__':
    main()

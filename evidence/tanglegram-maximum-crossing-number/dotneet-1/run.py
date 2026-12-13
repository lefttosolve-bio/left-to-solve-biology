"""Exact minimum over layouts of one 32768-leaf tanglegram.

dotneet with OpenAI Codex (gpt-6).
See README.md for the reductions, integer bounds and credits, particularly
the paired Walsh argument of mrcoven94 and the point sets in #6180.
"""
import json
from functools import lru_cache
from itertools import accumulate, combinations, product
from math import isqrt

import numpy as np

HEIGHT = 15
N = 1 << HEIGHT
FULL = (1 << 32) - 1

# All lists below are construction data. The search for them is unnecessary.
P16 = [0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 679, 978, 633, 461, 387]
P32 = [
    0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 45, 116, 147, 429, 71, 479,
    480, 444, 285, 54, 248, 451, 235, 65, 314, 245, 226, 442, 404, 90, 139, 303,
]
TWIST = [0, 1, 2, 4]
PERMS = [
    [31, 6, 10, 21, 19, 17, 18, 4, 27, 30, 25, 16, 20, 29, 23, 2,
     7, 14, 0, 9, 11, 28, 5, 26, 15, 13, 8, 3, 12, 1, 24, 22],
    [0, 31, 30, 19, 9, 26, 20, 21, 4, 22, 7, 27, 29, 18, 28, 16,
     24, 12, 23, 6, 14, 10, 25, 2, 8, 5, 17, 1, 11, 3, 15, 13],
    [31, 0, 17, 24, 23, 29, 22, 26, 10, 21, 25, 7, 30, 4, 19, 28,
     15, 11, 6, 12, 27, 2, 13, 1, 18, 14, 5, 20, 9, 3, 8, 16],
    [25, 30, 21, 7, 10, 20, 16, 8, 13, 24, 29, 28, 0, 31, 18, 27,
     17, 19, 1, 23, 5, 4, 6, 15, 9, 26, 22, 2, 14, 3, 12, 11],
]


def character(n, a):
    """Bits of a Walsh column, with one for a minus sign."""
    return sum(1 << i for i in range(n) if (i & a).bit_count() % 2)


def paired(n, perm, flip=0):
    """Stack two n-row Walsh blocks with both relative signs."""
    assert sorted(perm) == list(range(n))
    out = []
    for i, j in enumerate(perm):
        u, v = character(n, i) ^ flip, character(n, j) ^ flip
        x = u | (v << n)
        out.extend((x, x ^ (((1 << n) - 1) << n)))
    return out


def score(r, cols, mask):
    return sum(abs(r - 2 * (v ^ mask).bit_count()) for v in cols)


def small(r):
    cols = list(range(1 << (r - 1))) * ((N // (2 * r)) >> (r - 1))
    values = [score(r, cols, mask) for mask in range(1 << r)]
    assert min(values) == max(values)
    return cols, 0, values[0]


def affine(points, d):
    """Fix the first d+1 signs and exhaust the other signs directly."""
    r = len(points)
    assert points[:d + 1] == [0] + [1 << i for i in range(d)]
    assert min(points) >= 0 and max(points) < 1 << d
    cols = [
        sum(1 << i for i, p in enumerate(points) if (p & j).bit_count() % 2)
        for j in range(1 << d)
    ]
    signs = np.asarray(cols, dtype=np.uint32)
    m = 1 << (r - d - 1)
    value = -1
    for start in range(0, m, 8192):
        masks = np.arange(start, min(start + 8192, m), dtype=np.uint32) << (d + 1)
        dist = np.bitwise_count(masks[:, None] ^ signs).astype(np.int16)
        scores = np.abs(r - 2 * dist).sum(axis=1, dtype=np.int32)
        i = int(scores.argmax())
        if scores[i] > value:
            mask, value = int(masks[i]), int(scores[i])
    return cols, mask, value


# 64-row block. Truth tables of degree <= 2 in five variables are
# 32-bit integers. Coordinate i of a word is its bit i, for i from 0.
def solver_for(perm):
    """Right inverse of the map (A,B) -> A XOR (B composed with perm)."""
    basis = {}
    for side in range(2):
        for monomial in range(32):
            if monomial.bit_count() > 2:
                continue
            word = sum(1 << x for x in range(32) if x & monomial == monomial)
            image = word if not side else sum(
                1 << i for i, j in enumerate(perm) if word >> j & 1
            )
            witness = word << (32 * side)
            while image:
                lead = image.bit_length()
                if lead not in basis:
                    basis[lead] = image, witness
                    break
                v, w = basis[lead]
                image ^= v
                witness ^= w
    assert len(basis) == 31  # kernel = simultaneous complementation
    lifts = []
    for k in range(32):
        v, w = 1 ^ (1 << k), 0
        while v:
            x, y = basis[v.bit_length()]
            v ^= x
            w ^= y
        a, b = w & FULL, w >> 32
        assert a ^ sum(((b >> j) & 1) << i for i, j in enumerate(perm)) == 1 ^ (1 << k)
        lifts.append(w)
    return np.array(lifts, dtype=np.uint64)


@lru_cache(None)
def subsets(k):
    return np.array(list(combinations(range(32), k)), dtype=np.int8)


def sums_of(lifts, k):
    """Image of every weight-k mask under a linear map."""
    ix = subsets(k)
    out = lifts[ix[:, 0]]
    for i in range(1, k):
        out ^= lifts[ix[:, i]]
    return out


def permute(x, p):
    out = np.zeros_like(x)
    for i, j in enumerate(p):
        out |= ((x >> j) & 1) << i
    return out


def profiles(anchor):
    """All label changes in the three other batches for an odd half."""
    deltas = [character(32, k ^ TWIST[anchor]) for k in TWIST if k != TWIST[anchor]]
    rows = []
    for a, b in product(range(32), range(2)):
        linear = character(32, a) ^ (b * FULL)
        choices = [(linear & v, linear & (v ^ FULL)) for v in deltas]
        rows.extend(product(*choices))
    return np.unique(np.asarray(rows, dtype=np.uint32), axis=0)


def odd_odd(lifts, changes, others):
    """If one batch has two mismatches, count across all remaining batches."""
    labels = sums_of(lifts, 2)
    top, bot = labels.astype(np.uint32), (labels >> 32).astype(np.uint32)
    rights = np.column_stack([
        permute(changes[:, j], PERMS[k]) for j, k in enumerate(others)
    ])
    # Each entry in a row is a 32-bit error mask for one other batch.
    delta = (changes[:, None, :] ^ rights[None, :, :]).reshape(-1, 3).T.copy()
    base = [top ^ permute(bot, PERMS[k]) for k in others]
    minimum = 128
    for v in zip(*base, strict=True):
        counts = np.bitwise_count(v[0] ^ delta[0])
        for j in (1, 2):
            counts += np.bitwise_count(v[j] ^ delta[j])
        minimum = min(minimum, 2 + int(counts.min()))
    assert minimum >= 16
    return minimum


def separated(x, y, t):
    """Check Hamming distance > t for every pair of 48-bit words.

    A close pair has at most t//2 errors in at least one 24-bit half.
    Every surviving candidate is compared literally to all of y.
    """
    ball = np.array([
        sum(1 << i for i in ix)
        for k in range(t // 2 + 1) for ix in combinations(range(24), k)
    ], dtype=np.uint32)
    near = np.zeros(len(x), dtype=bool)
    hits = np.zeros(1 << 24, dtype=bool)
    for shift in (0, 24):
        u = (x >> shift).astype(np.uint32) & 0xFFFFFF
        v = (y >> shift).astype(np.uint32) & 0xFFFFFF
        keys = (v[:, None] ^ ball).ravel()
        hits[keys] = True
        near |= hits[u]
        hits[keys] = False
    keep = x[near]
    for start in range(0, len(keep), 2048):
        assert np.all(np.bitwise_count(keep[start:start + 2048, None] ^ y) > t)


def mixed(anchor, lifts, changes, others):
    """One half has residue 0 mod 4, with a fully labeled anchor."""
    for reverse in (False, True):
        # Orient the comparison so the residue-0 half is indexed first.
        a, b = lifts.astype(np.uint32), (lifts >> 32).astype(np.uint32)
        if reverse:
            a, b = b, a
        for bits in product(range(2), repeat=3):
            base = np.zeros(32, dtype=np.uint64)
            delta = np.zeros(len(changes), dtype=np.uint64)
            pos = 0
            for j, k in enumerate(others):
                direction = TWIST[k] ^ TWIST[anchor]
                for u, v in enumerate(PERMS[k]):
                    if reverse:
                        u, v = v, u
                    if (u & direction).bit_count() % 2 != bits[j]:
                        continue
                    err = ((a >> u) ^ (b >> v)) & 1
                    change = (changes[:, j] >> v) & 1
                    base |= err.astype(np.uint64) << pos
                    delta |= change.astype(np.uint64) << pos
                    pos += 1
            assert pos == 48
            for k in (2, 4, 6):
                separated(sums_of(base, k), delta, 7 - k)


def block64():
    assert len(set(TWIST)) == 4 and all(0 <= t < 32 for t in TWIST)
    cols = []
    minima = []
    for e, (t, p) in enumerate(zip(TWIST, PERMS, strict=True)):
        cols.extend(paired(32, p, 1 << t))
        lifts, changes = solver_for(p), profiles(e)
        others = [k for k in range(4) if k != e]
        minima.append(odd_odd(lifts, changes, others))
        mixed(e, lifts, changes, others)
    assert minima == [22, 22, 18, 22]
    # A simple attaining sign vector from a rank-four quadratic.
    z = sum(1 << i for i in range(32) if ((i & 3) == 3) != ((i & 12) == 12))
    mask = (z ^ 1) | ((z ^ 2) << 32)
    return cols, mask, 1856


# 128-row block.
def spectra(parity, size, energy, largest):
    """All nonincreasing lists of absolute coefficients divided by 2.

    The entries all have the given parity. Return them at original scale.
    """
    if energy == size * parity:
        yield [2 * parity] * size
        return
    if size == 0:
        return
    top = isqrt(energy - (size - 1) * parity)
    top -= (top - parity) % 2
    for x in range(min(largest, top), parity, -2):
        rest = energy - x * x
        if rest > (size - 1) * x * x:
            break
        for tail in spectra(parity, size - 1, rest, x):
            yield [2 * x] + tail


def quadratic_weights(dim):
    half = 1 << (dim - 1)
    return {half} | {
        half + s * (half >> r)
        for r in range(dim // 2 + 1) for s in (-1, 1)
    }


def folded_support(hole, max_tens):
    """Enumerate ternary functions on F2^5 vanishing exactly in 'hole'.

    If their transform has only magnitudes 2, 6 and 10, there must
    be strictly more than max_tens occurrences of 10.
    """
    pos = sorted(set(range(32)) - set(hole))
    pivots = {}
    free = []
    for p in pos:
        v = 32 + p
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
        else:
            free.append(p)
    assert len(pivots) == 6
    size = 1 << len(free)
    for lo in range(0, size, 16384):
        idx = np.arange(lo, min(size, lo + 16384))
        f = np.zeros((len(idx), 32), dtype=np.int16)
        f[:, pos] = 1
        f[:, free] = 1 - 2 * ((idx[:, None] >> np.arange(len(free))) & 1)
        for step in (1, 2, 4, 8, 16):
            block = f.reshape(-1, 2, step)
            a, b = block[:, 0], block[:, 1]
            diff = a - b
            a += b
            b[:] = diff
        w = np.abs(f)
        possible = (w.max(axis=1) <= 10) & (w[:, 0] % 4 == 2)
        w = w[possible]
        # Filter the entire spectrum before checking its histogram.
        w = w[np.all(w % 4 == 2, axis=1)]
        assert np.all((w == 10).sum(axis=1) > max_tens)


def check_holes():
    # A normalized four-point support, then all options for eight points
    # spanning a four-flat with exactly two full-size coefficients.
    folded_support([0, 1, 2, 3], 1)
    first = [0, 1, 2, 4, 8]
    count = 0
    for tail in combinations(sorted(set(range(16)) - set(first)), 3):
        hole = first + list(tail)
        mags = [
            abs(sum((-1) ** ((i & j).bit_count()) for i in hole)) for j in range(32)
        ]
        if sorted(mags) == [0] * 22 + [4] * 8 + [8] * 2:
            folded_support(hole, 0)
            count += 1
    assert count == 10


def sign_normalize(w):
    return [x if x % 8 == 2 else -x for x in w]


def admissible(w):
    """Necessary, not sufficient, conditions proved in the README."""
    if w[0] % 4 == 2:
        signed = sign_normalize(w)
        if abs(sum(signed)) != 64:
            return False
        if sum(x % 16 != 2 for x in signed) not in quadratic_weights(6):
            return False
        # A quadratic of weight 16 has affine support of codimension 2.
        return not (w.count(14) == 12 and w.count(10) == 16 and w.count(2) == 36)
    a = [x for x in w if x % 8 == 0]
    if len(a) != 32:
        return len(a) in (0, 64)
    if sum(x % 16 == 8 for x in a) not in quadratic_weights(5):
        return False
    support, rem = divmod(sum(x * x for x in a), 128)
    if rem or max(a) > 2 * support:
        return False
    if support == 0:
        other = [x // 2 for x in w if x % 8]
        return abs(sum(sign_normalize(other))) == 32
    if support == 4 and w.count(8) == 8:
        if w.count(12) == 24 or (w.count(12) == 21 and w.count(20) == 1):
            return False
    if support == 8 and w.count(16) == 2 and w.count(8) == 8 and w.count(12) == 20:
        return False
    return True


def block128():
    check_holes()
    partial = [0] * 65
    count = 0
    for parity in (0, 1):
        for w in spectra(parity, 64, 1024, 32 - parity):
            if admissible(w):
                count += 1
                for k, v in enumerate(accumulate(w), 1):
                    partial[k] = max(partial[k], v)
    assert count == 3670
    bound = max(partial[i] + partial[64 - i] for i in range(65))
    assert bound == 692
    # Pair the two spectra in opposite orders for the attaining mask.
    top, bot = 0xB590426BD53E920F, 0x080DA9860237E2AD

    def magnitudes(x):
        return [abs(64 - 2 * (x ^ character(64, j)).bit_count()) for j in range(64)]

    u, v = magnitudes(top), magnitudes(bot)
    assert sum(sorted(u)[-30:]) == 332 and sum(sorted(v)[-34:]) == 360
    p = [None] * 64
    for i, j in zip(sorted(range(64), key=u.__getitem__),
                    sorted(range(64), key=v.__getitem__, reverse=True), strict=True):
        p[i] = j
    return paired(64, p), top | (bot << 64), 2 * bound


def tree(lo, hi):
    if lo + 1 == hi:
        return str(lo)
    mid = (lo + hi) // 2
    return '(' + tree(lo, mid) + ',' + tree(mid, hi) + ')'


def layout(flips):
    order = [0]
    for k, row in enumerate(flips):
        assert len(row) == 1 << k and set(row) <= {'0', '1'}
        order = [2 * i + (b ^ int(row[i])) for i in order for b in (0, 1)]
    return order


def inversions(seq):
    """Bottom-up mergesort counts crossings of the displayed layout."""
    count = 0
    step = 1
    while step < N:
        out = []
        for lo in range(0, N, 2 * step):
            left = lo
            right = mid = lo + step
            hi = mid + step
            while left < mid and right < hi:
                if seq[left] < seq[right]:
                    out.append(seq[left])
                    left += 1
                else:
                    out.append(seq[right])
                    right += 1
                    count += mid - left
            out.extend(seq[left:mid])
            out.extend(seq[right:hi])
        seq = out
        step *= 2
    assert seq == list(range(N))
    return count


def sign(blocks, k, u, v):
    j = HEIGHT - 1 - k
    if k > j:
        u, v = v, u
    return (blocks[min(k, j)][0][v] >> u) & 1


def construct(blocks):
    matching = []
    for x in range(N):
        y = 0
        for t in range(HEIGHT):
            bit = sign(blocks, HEIGHT - 1 - t, x >> (t + 1), y)
            y = (y << 1) | (bit ^ ((x >> t) & 1))
        matching.append(y)
    # Depth sums HEIGHT and HEIGHT-1 on the actual matching.
    for k in range(HEIGHT + 1):
        cells = {(x >> (HEIGHT - k), y >> k) for x, y in enumerate(matching)}
        assert len(cells) == N
        if k == HEIGHT:
            continue
        t = HEIGHT - 1 - k
        for x, y in enumerate(matching):
            s = sign(blocks, k, x >> (t + 1), y >> (k + 1))
            assert ((x >> t) ^ (y >> k)) & 1 == s
    return matching


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    blocks = [small(r) for r in (1, 2, 4, 8)]
    blocks.extend([affine(P16, 10), affine(P32, 9), block64(), block128()])
    left, right = [None] * HEIGHT, [None] * HEIGHT
    maxima = [None] * HEIGHT
    for k, (cols, mask, optimum) in enumerate(blocks):
        j = HEIGHT - 1 - k
        r = 1 << k
        assert 0 <= mask < (1 << r) and len(cols) == 1 << j
        assert all(0 <= c < (1 << r) for c in cols)
        assert score(r, cols, mask) == optimum
        rows = ''.join(str((mask >> i) & 1) for i in range(r))
        columns = ''.join(str(int(2 * (mask ^ c).bit_count() > r)) for c in cols)
        left[k], right[j] = rows, columns
        if k != j:
            left[j], right[k] = columns, rows
        maxima[k] = maxima[j] = optimum
    matching = construct(blocks)
    value, rem = divmod(N * (N - 1) // 2 - sum(maxima), 2)
    assert rem == 0
    positions = {x: i for i, x in enumerate(layout(right))}
    assert inversions([positions[matching[x]] for x in layout(left)]) == value
    newick = tree(0, N) + ';'
    data = dict(L=newick, R=newick, matching=matching, left_flips=left,
                right_flips=right, layer_maxima=maxima)
    line = json.dumps(data, separators=(',', ':'))
    assert len(line) < 999000
    print(line)
    print(json.dumps(dict(interval=[str(value)] * 2)))


if __name__ == '__main__':
    main()

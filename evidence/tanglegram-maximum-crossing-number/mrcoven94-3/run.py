"""Exact 32768-leaf witness mrcoven94-3. See README.md for the proof.
Adapted from dotneet-1 (PR 513) and mrcoven94-2 (PR 489).
New 64 x 256 permutations, distance bound and small-instance checks.
CC BY-SA 4.0."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import defaultdict
from functools import lru_cache
from itertools import accumulate, combinations, product
from math import isqrt
from struct import Struct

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
    [19, 8, 23, 2, 27, 25, 29, 28, 16, 10, 31, 21, 22, 17, 24, 0,
     5, 3, 1, 7, 15, 4, 26, 20, 11, 6, 13, 30, 14, 9, 18, 12],
    [22, 29, 27, 26, 12, 28, 13, 23, 25, 31, 1, 17, 18, 19, 24, 16,
     30, 10, 14, 6, 3, 0, 7, 9, 20, 2, 4, 8, 21, 15, 11, 5],
    [20, 1, 19, 26, 8, 30, 27, 28, 14, 10, 22, 25, 17, 24, 29, 4,
     7, 0, 21, 11, 3, 5, 2, 23, 9, 18, 16, 31, 12, 15, 6, 13],
    [12, 1, 9, 13, 7, 20, 24, 31, 17, 14, 28, 26, 10, 19, 8, 22,
     29, 15, 25, 16, 3, 11, 4, 21, 27, 30, 18, 0, 6, 23, 2, 5],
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


def small(r, n=N):
    cols = list(range(1 << (r - 1))) * ((n // (2 * r)) >> (r - 1))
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
    if r == 16:
        value, mask = max((score(r, cols, x << 11), x << 11) for x in range(32))
        return cols, mask, value
    assert r == 32 and d == 9
    # Split 22 free bits into 11+11. Pack 2048 scores per addition.
    fmt = Struct("<2048H")
    lookup = {}
    for c in cols:
        b = c >> 21
        if b not in lookup:
            high = [(b ^ y).bit_count() for y in range(2048)]
            lookup[b] = [int.from_bytes(fmt.pack(*(abs(32-2*(t+h)) for h in high)),
                                        "little") for t in range(22)]
    terms = [(c & ((1 << 21)-1), lookup[c >> 21]) for c in cols]
    value = -1
    for x in range(2048):
        low = x << 10
        packed = sum(row[(a ^ low).bit_count()] for a, row in terms)
        scores = fmt.unpack(packed.to_bytes(fmt.size, "little"))
        v = max(scores)
        if v > value:
            value, mask = v, low | (scores.index(v) << 21)
    return cols, mask, value


# Binary algebra for the 64 x 256 block. Positions in a batch always
# follow the TOP frequency, even when the even half is on the bottom.
MON = [i for i in range(32) if i.bit_count() <= 2]
Q = [sum(1 << j for j in range(32) if j & i == i) for i in MON]
H = [character(32, j) for j in range(32)]
ALL = (1 << 128) - 1
INDEX = [[i for p in PERMS for i in range(32)], sum(PERMS, [])]


def linear(cols, x):
    ans = 0
    while x:
        bit = x & -x
        ans ^= cols[bit.bit_length()-1]
        x ^= bit
    return ans


def basis(cols):
    pivots = {}
    for i, x in enumerate(cols):
        y = 1 << i
        while x:
            j = x.bit_length()-1
            if j not in pivots:
                pivots[j] = x, y
                break
            u, v = pivots[j]
            x, y = x ^ u, y ^ v
    return [pivots[j] for j in sorted(pivots, reverse=True)]


def reduce_word(pivots, x):
    """Return a linear remainder and a lift of the removed part."""
    y = 0
    for u, v in pivots:
        if x >> (u.bit_length()-1) & 1:
            x, y = x ^ u, y ^ v
    return x, y


def project(x, positions):
    return sum(((x >> i) & 1) << j for j, i in enumerate(positions))


def field(x, e):
    return (x >> (32*e)) & FULL


def repeat(q, side):
    return project(q, INDEX[side])


MAP = [repeat(q, side) for side in (0, 1) for q in Q]


def lifts(cols, size):
    pivots = basis(cols)
    assert len(pivots) == 31
    return [reduce_word(pivots, 1 << i) for i in range(size)]


@lru_cache(None)
def anchor(e):
    cols = [field(c, e) for c in MAP]
    inv = [v for _, v in lifts(cols, 32)]
    assert all(linear(cols, v) == (1 ^ (1 << i)) for i, v in enumerate(inv))
    return inv


def affine_masks():
    return [h ^ c for h in H for c in (0, FULL)]


@lru_cache(None)
def profiles(e, side):
    """All possible changes in nearest labels relative to batch e."""
    ds = [H[t ^ TWIST[e]] for t in TWIST]
    out = set()
    for f in affine_masks():
        choices = [(0,) if k == e else (f & d, f & (FULL ^ d))
                   for k, d in enumerate(ds)]
        for row in product(*choices):
            out.add(sum(project(row[k], INDEX[side][32*k:32*k+32]) << (32*k)
                        for k in range(4)))
    assert len(out) == 505
    return sorted(out)


@lru_cache(None)
def unchanged(e, side):
    """All sets of known even labels when e is fully divisible."""
    masks = [ALL]
    for k, t in enumerate(TWIST):
        if k == e:
            continue
        batch = FULL << (32*k)
        d = repeat(H[t ^ TWIST[e]], side) & batch
        masks = [m ^ u for m in masks for u in (d, batch ^ d)]
    return masks


def even_even():
    for e, f in product(range(4), repeat=2):
        if e == f:
            continue  # anchor(e) already checks this rank
        for a, b in product(unchanged(e, 0), unchanged(f, 1)):
            assert len(basis([x & a & b for x in MAP])) == 31


def odd_odd():
    # If all batches have >=4 errors and the total is <=17, all have 4.
    # Otherwise try each possible anchor of weight 2.
    ball = [sum(1 << i for i in ix) for k in range(3)
            for ix in combinations(range(16), k)]
    for e in range(4):
        delta = [a ^ b for a in profiles(e, 0) for b in profiles(e, 1)]
        other = [i for i in range(4) if i != e]
        images = [linear(MAP, x) for x in anchor(e)]
        pairs = [x ^ y for x, y in combinations(images, 2)]
        fours = [a ^ b ^ c ^ d for a, b, c, d in combinations(images, 4)] if e == 0 else []
        for k in other:
            # One of the other batches must have <=4 errors. One
            # of its two 16-bit pieces must therefore have <=2.
            for shift in (32*k, 32*k+16):
                buckets = [[] for _ in range(65536)]
                for y in delta:
                    buckets[(y >> shift) & 65535].append(y)
                for x in pairs + (fours if k == other[0] else []):
                    key = (x >> shift) & 65535
                    for b in ball:
                        for y in buckets[key ^ b]:
                            assert (x ^ y).bit_count() >= 18


def mixed_without_anchor(side):
    # Before the four single twists, this even half is odd. Its
    # nearest labels survive wherever the twist gives a multiple of 8.
    for m in set(range(32)) - set(TWIST):
        for choices in product((0, FULL), repeat=4):
            mask = sum(field(repeat(H[t ^ m] ^ c, side), k) << (32*k)
                       for k, (t, c) in enumerate(zip(TWIST, choices)))
            assert mask.bit_count() == 64
            pivots = basis([x & mask for x in MAP])
            assert len(pivots) == 31
            errors = {reduce_word(pivots, 1 << j)[0] for j in range(128)
                      if mask >> j & 1}
            assert 0 not in errors
            for d in profiles(0, 1-side):
                rem, lift = reduce_word(pivots, d & mask)
                assert rem not in errors
                assert rem or lift == 0  # zero lift forces constant labels


def near(e, pos, shifts):
    """Yield every possible (anchor error word, projected odd change)
    with at most nine mismatches among 32+48 known positions."""
    other = [project(x, pos) for x in MAP]
    changes = sorted({project(d, pos) for d in shifts})
    yy = np.array(changes, dtype=np.int64)
    # Two or four errors at the full anchor. Its lift fixes all
    # predictions on the other 48 positions, up to the odd change.
    images = np.array([linear(other, v) for v in anchor(e)], dtype=np.int64)
    for k in (2, 4):
        sets = list(combinations(range(32), k))
        words = np.bitwise_xor.reduce(images[np.array(sets)], axis=1)
        for start in range(0, len(words), 1024):
            d = np.bitwise_count(words[start:start+1024, None] ^ yy)
            if int(d.min()) + k <= 9:
                for i, j in zip(*np.nonzero(d <= 9-k)):
                    yield sum(1 << t for t in sets[start+int(i)]), changes[int(j)]

    # Six or eight errors at the anchor leave at most three elsewhere.
    # Solve on those 48 positions instead. Equal remainders mean the
    # XOR is in the image. The lift determines the anchor errors.
    inv = lifts(other, 48)
    rem = [u for u, _ in inv]
    pred = [field(linear(MAP, v), e) for _, v in inv]
    by_rem = defaultdict(list)
    for y in changes:
        by_rem[linear(rem, y)].append((linear(pred, y), y))
    for t in range(4):
        for loc in combinations(range(48), t):
            u = v = 0
            for i in loc:
                u ^= rem[i]
                v ^= pred[i]
            for a, y in by_rem.get(u, ()):
                k = (v ^ a).bit_count()
                if k in (6, 8) and k+t <= 9:
                    yield v ^ a, y


def span(words):
    out = [0]
    for v in words:
        out.extend([x ^ v for x in out])
    return out


MOMENTS = [sum(((q >> i) & 1) << j for j, q in enumerate(Q)) for i in range(32)]
PIVOTS = basis(MOMENTS)
KERNEL = np.array(span(Q), dtype=np.int64)


@lru_cache(None)
def from_label(label, odd):
    """All 32-sign inputs with W = 8*label + (2 if odd else 0) mod 16."""
    residues = [8*((label >> j) & 1) + 2*odd for j in range(32)]
    coeff = residues.copy()
    for step in (1, 2, 4, 8, 16):
        for j in range(32):
            if j & step:
                coeff[j] -= coeff[j ^ step]
    target = 0
    for i, m in enumerate(MON):
        scale = (-2)**(1+m.bit_count())
        assert coeff[m] % scale == 0
        target |= ((coeff[m] // scale) & 1) << i
    rem, x = reduce_word(PIVOTS, target)
    assert rem == 0
    masks = KERNEL ^ x
    for h, r in zip(H, residues):
        values = 32 - 2*np.bitwise_count(masks ^ h).astype(np.int64)
        masks = masks[(values-r) % 16 == 0]
    return masks


def magnitudes(masks, e, side):
    cols = [H[j] ^ (1 << TWIST[e]) ^ (1 << TWIST[i//32])
            for i, j in enumerate(INDEX[side])]
    d = np.bitwise_count(masks[:, None] ^ np.array(cols, dtype=np.int64))
    return np.abs(32 - 2*d.astype(np.int64))


def bits(x):
    return np.array([(x >> i) & 1 for i in range(128)], dtype=np.int64)


def finish_mixed(e, side, known, error, delta):
    # MAP acts on the top label and the complement of the bottom label.
    w = linear(anchor(e), error)
    a, b = linear(Q, w & 65535), FULL ^ linear(Q, w >> 16)
    if side:
        a, b = b, a
    tests = 0
    for a, b in ((a, b), (FULL ^ a, FULL ^ b)):
        even = from_label(a, False)
        u = magnitudes(even, e, side)
        u = u[np.all((u % 8 == 0) == bits(known), axis=1)]
        if not len(u):
            continue
        odd_labels = repeat(b, 1-side) ^ delta
        # If the even coordinate targets 0 or 8 respectively, the odd
        # target has label 1 or 0. A wrong odd label costs 32 extra.
        label = bits(odd_labels)
        cost = np.minimum(u*u + 32*(1-label), (u-8)**2 + 32*label)
        u = u[cost.sum(axis=1) < 1088]  # odd baseline contributes another 512
        if not len(u):
            continue
        # Multiplying a normalized spectrum by a character translates
        # the input. Global negation does not affect any magnitudes.
        normalized = from_label(b, True).tolist()
        for t in range(32):
            masks = np.array([project(x, [i ^ t for i in range(32)])
                              for x in normalized], dtype=np.int64)
            v = magnitudes(masks, e, 1-side)
            nearest = ((v+4)//8) & 1
            v = v[np.all(nearest == label, axis=1)]
            tests += len(u)*len(v)
            for row in u:
                assert np.all(2*np.maximum(row, v).sum(axis=1) <= 1848)
    return tests


def mixed():
    cases = [0]*10
    tests = 0
    for side in (0, 1):
        mixed_without_anchor(side)
        for e in range(4):
            shifts = profiles(e, 1-side)
            for mask in unchanged(e, side):
                pos = [i for i in range(128) if i//32 != e and mask >> i & 1]
                assert len(pos) == 48
                for error, change in near(e, pos, shifts):
                    for delta in shifts:
                        if project(delta, pos) == change:
                            w = linear(MAP, linear(anchor(e), error))
                            assert field(w, e) == error
                            cases[((w ^ delta) & mask).bit_count()] += 1
                            tests += finish_mixed(e, side, mask, error, delta)
    assert cases == [0]*7 + [1, 21, 79] and tests == 692


def block64():
    cols = []
    for e, p in enumerate(PERMS):
        cols.extend(paired(32, p, 1 << TWIST[e]))
        anchor(e)
    assert TWIST == [0, 1, 2, 4]
    assert len(PIVOTS) == len(basis(Q)) == len(Q) == 16
    assert all(linear(MOMENTS, q) == 0 for q in Q)
    even_even()
    odd_odd()
    mixed()
    z = sum(1 << i for i in range(32) if ((i & 3) == 3) != ((i & 12) == 12))
    return cols, (z ^ 1) | ((z ^ 2) << 32), 1848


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
        f = np.zeros((len(idx), 32), dtype=np.int64)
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


def sign(h, blocks, k, u, v):
    j = h - 1 - k
    if k > j:
        u, v = v, u
    return (blocks[min(k, j)][0][v] >> u) & 1


def construct(blocks, h=HEIGHT):
    n = 1 << h
    matching = []
    for x in range(n):
        y = 0
        for t in range(h):
            bit = sign(h, blocks, h - 1 - t, x >> (t + 1), y)
            y = (y << 1) | (bit ^ ((x >> t) & 1))
        matching.append(y)
    # Depth sums h and h-1 on the actual matching.
    for k in range(h + 1):
        cells = {(x >> (h - k), y >> k) for x, y in enumerate(matching)}
        assert len(cells) == n
        if k == h:
            continue
        t = h - 1 - k
        for x, y in enumerate(matching):
            s = sign(h, blocks, k, x >> (t + 1), y >> (k + 1))
            assert ((x >> t) ^ (y >> k)) & 1 == s
    return matching


def orders(lo, n):
    if n == 1:
        yield (lo,)
        return
    for a in orders(lo, n//2):
        for b in orders(lo+n//2, n//2):
            yield a+b
            yield b+a


def brute(matching):
    # For each actual leaf order encode the order of every edge pair.
    # Test the full Cartesian product, in chunks of 64 left layouts.
    n = len(matching)
    pairs = list(combinations(range(n), 2))
    left, right = [], []
    for order in orders(0, n):
        pos = [order.index(i) for i in range(n)]
        for out, ids in ((left, range(n)), (right, matching)):
            word = sum((pos[ids[i]] > pos[ids[j]]) << k
                       for k, (i, j) in enumerate(pairs))
            out.append((word & ((1 << 60)-1), word >> 60))
    assert len(left) == len(right) == 1 << (n-1) and len(pairs) <= 120
    a, b = np.array(left, dtype=np.int64).T.copy()
    x, y = np.array(right, dtype=np.int64).T.copy()
    best = len(pairs)
    for i in range(0, len(a), 64):
        d = np.bitwise_count(a[i:i+64, None] ^ x).astype(np.int64)
        d += np.bitwise_count(b[i:i+64, None] ^ y)
        best = min(best, int(d.min()))
    return best


def crosscheck(h):
    n = 1 << h
    blocks = [small(1 << k, n) for k in range((h+1)//2)]
    matching = construct(blocks, h)
    total = sum(blocks[min(k, h-1-k)][2] for k in range(h))
    minimum = brute(matching)
    assert minimum == {3: 9, 4: 48}[h]
    assert 2*minimum + total == n*(n-1)//2


def main():
    crosscheck(3)
    crosscheck(4)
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
    assert maxima[:8] == [16384, 8192, 6144, 4480, 3232, 2396, 1848, 1384]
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

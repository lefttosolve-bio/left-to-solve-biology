"""Affine sign blocks in a 16384-leaf tanglegram.
sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.
See README.md for the proof. The 64-row block and target argument
are due to mrcoven94, upstream PR 489 at 3dada373fa29e5d390d51b63d8b9617e7b4374d8.
"""

import json
from collections import Counter
from itertools import combinations
from math import comb

import numpy as np

D = 14
N = 1 << D
POINTS16 = (0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 246, 216, 297, 436, 135, 434)
POINTS32 = (
    0,
    1,
    2,
    4,
    8,
    16,
    32,
    64,
    128,
    225,
    94,
    171,
    205,
    119,
    219,
    51,
    208,
    68,
    47,
    89,
    124,
    181,
    54,
    230,
    147,
    25,
    142,
    6,
    250,
    241,
    197,
    125,
)
# These permutations and the 64-row attaining mask are from mrcoven94-2.
FIRST = (
    22,
    1,
    7,
    17,
    15,
    14,
    25,
    13,
    24,
    27,
    10,
    23,
    3,
    20,
    28,
    4,
    8,
    2,
    30,
    11,
    0,
    12,
    26,
    6,
    5,
    31,
    16,
    18,
    29,
    21,
    19,
    9,
)
SECOND = (
    7,
    27,
    19,
    5,
    6,
    18,
    31,
    3,
    10,
    9,
    17,
    8,
    26,
    1,
    12,
    29,
    11,
    28,
    4,
    20,
    13,
    24,
    23,
    14,
    0,
    30,
    25,
    16,
    21,
    15,
    2,
    22,
)
WITNESS = 1311258207 + (3504755719 << 32)


def coefficient(n, k):
    """The unnormalized Boolean Fourier coefficient at weight k."""
    return sum(
        (-1) ** j * comb(k, j) * comb(n - k, i) * abs(n - 2 * (i + j))
        for j in range(k + 1)
        for i in range(n - k + 1)
    )


def bit_columns(points, count):
    return [
        sum(((v & a).bit_count() & 1) << i for i, v in enumerate(points))
        for a in range(count)
    ]


def direct(n, masks, x):
    return sum(abs(n - 2 * (x ^ v).bit_count()) for v in masks)


def affine(points, dimension):
    n = len(points)
    assert (n, dimension) in {(16, 9), (32, 8)}
    assert len(set(points)) == n and 0 <= min(points) and max(points) < 1 << dimension
    rank = dimension + 1
    assert points[:rank] == (0,) + tuple(1 << k for k in range(dimension))
    masks = bit_columns(points, 1 << dimension)
    assert len(set(masks)) == len(masks)
    free = n - rank
    count = 1 << free
    # A dual word has even weight and zero XOR of the selected points.
    # Its last 'free' bits force its first 'rank' bits.
    xor = np.zeros(count, dtype=np.uint16)
    for k, v in enumerate(points[rank:]):
        xor[1 << k : 2 << k] = xor[: 1 << k] ^ v
    weight = np.bitwise_count(np.arange(count, dtype=np.uint32)) + np.bitwise_count(xor)
    weight += weight & 1
    assert weight.max() <= n
    a = np.array([coefficient(n, w) for w in range(n + 1)], dtype=np.int64)[weight]
    # Every intermediate has magnitude at most 2^23 * 32 * 2^32 = 2^60.
    for k in range(free):
        z = a.reshape(-1, 2, 1 << k)
        old = z[:, 0, :].copy()
        z[:, 0, :] += z[:, 1, :]
        z[:, 1, :] = old - z[:, 1, :]
    assert np.all(a % (2 * count) == 0)
    a //= 2 * count
    assert np.min(a) >= 0
    x = int(a.argmax()) << rank
    best = int(a.max())
    assert direct(n, masks, x) == best
    # Count all ordered row and column sign pairs attaining this maximum.
    ways = 0
    attaining = np.flatnonzero(a == best)
    assert len(attaining) == (4 if n == 16 else 26)
    for u in attaining:
        dots = [n - 2 * ((int(u) << rank) ^ v).bit_count() for v in masks]
        assert sum(map(abs, dots)) == best
        ways += (1 << rank) << dots.count(0)
    return masks, x, best, ways


def quadratics():
    bits = bit_columns(range(32), 32)
    lin = [bits[1 << j] for j in range(5)]
    polys = [0]
    for m in [(1 << 32) - 1, *lin, *(a & b for a, b in combinations(lin, 2))]:
        polys += [p ^ m for p in polys]
    assert len(set(polys)) == 1 << 16
    assert all(p.bit_count() % 2 == 0 for p in polys)
    return polys


def relocate(all_words, perm):
    assert sorted(perm) == list(range(32))
    # The characters at top index j are paired with bottom index perm[j].
    lookup = []
    for start in range(0, 32, 8):
        lookup.append(
            [
                sum(((i >> b) & 1) << perm[start + b] for b in range(8))
                for i in range(256)
            ]
        )
    return [
        sum(t[(x >> (8 * j)) & 255] for j, t in enumerate(lookup)) for x in all_words
    ]


def agree(a, b):
    # Count pairs of quadratic truth tables agreeing at the tested positions.
    hits = Counter(b)
    assert sum(hits[x] for x in a) == 2


def block64():
    allbits = (1 << 32) - 1
    labels = quadratics()
    u, v = (relocate(labels, perm) for perm in (FIRST, SECOND))
    agree(u, labels)
    agree(v, labels)
    even = sum(1 << i for i in range(0, 32, 2))
    for front, back, q in ((u, v, SECOND), (v, u, FIRST)):
        for side in (even, allbits ^ even):
            moved = relocate([side], q)[0]
            for bottom in (even, allbits ^ even):
                # Keep the two restrictions in disjoint fields, even if their
                # index sets overlap.
                agree(
                    ((a & bottom) + ((b & moved) << 32) for a, b in zip(front, back)),
                    ((z & bottom) + ((z & moved) << 32) for z in labels),
                )
    # The ten finite checks above and the distance argument give at most 952.
    h = bit_columns(range(32), 32)
    masks = []
    for perm, change in ((FIRST, 0), (SECOND, 3)):
        for j, b in enumerate(perm):
            top = h[j] ^ change
            low = h[b] ^ change
            masks += [top + (low << 32), top + ((low ^ allbits) << 32)]
    assert direct(64, masks, WITNESS) == 952
    return masks, WITNESS, 952, None


def layer(n):
    b = N // (2 * n)
    if n <= 8:
        masks = list(range(1 << (n - 1))) * (b >> (n - 1))
        x = 0
        values = [direct(n, masks, a) for a in range(1 << n)]
        assert len(set(values)) == 1
        best = values[0]
        ways = sum(
            1 << sum(n == 2 * (a ^ v).bit_count() for v in masks) for a in range(1 << n)
        )
    elif n == 64:
        masks, x, best, ways = block64()
    else:
        masks, x, best, ways = affine(POINTS16, 9) if n == 16 else affine(POINTS32, 8)
    assert len(masks) == b and all(0 <= v < 1 << n for v in masks)
    signs = [(x >> i) & 1 for i in range(n)]
    fields = [n - 2 * (x ^ v).bit_count() for v in masks]
    assert sum(map(abs, fields)) == best
    return masks, signs, [int(w < 0) for w in fields], best, x, ways


def tree(lo, hi):
    if hi - lo == 1:
        return str(lo)
    mid = (lo + hi) // 2
    return "(" + tree(lo, mid) + "," + tree(mid, hi) + ")"


def inversions(p):
    # Count earlier values greater than the current one.
    n = len(p)
    seen = [0] * (n + 1)
    ans = 0
    for i, y in enumerate(p):
        u = y + 1
        ans += i
        while u:
            ans -= seen[u]
            u &= u - 1
        u = y + 1
        while u <= n:
            seen[u] += 1
            u += u & (-u)
    return ans


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    blocks = [layer(1 << k) for k in range(D // 2)]
    # Build the right leaf from the low left bit up.
    matching = []
    for x in range(N):
        y = 0
        for t in range(D):
            k = D - t - 1
            u = x >> (t + 1)
            i, j = (u, y) if k < t else (y, u)
            columns = blocks[min(k, t)][0]
            y = y * 2 + (((x >> t) ^ (columns[j] >> i)) & 1)
        matching.append(y)
    assert sorted(matching) == list(range(N))
    # Verify every complementary box on actual leaf data and recover its sign.
    for k in range(D):
        t = D - k - 1
        cols = blocks[min(k, t)][0]
        visits = bytearray(N // 2)
        for x, y in enumerate(matching):
            u, v = x >> (t + 1), y >> (k + 1)
            i, j = (u, v) if k < t else (v, u)
            a, b = (x >> t) & 1, (y >> k) & 1
            assert (a ^ b) == ((cols[j] >> i) & 1)
            visits[(u << t) + v] |= 1 << a
        assert visits.count(3) == N // 2
    # Build the two leaf orderings using the optimal signs, then check directly.
    left = [None] * D
    right = [None] * D
    for k, (_, s, t, _, _, _) in enumerate(blocks):
        left[k] = right[k] = s
        left[D - 1 - k] = right[D - 1 - k] = t
    assert all(len(row) == 1 << k for k, row in enumerate(left))

    def position(leaf, flips):
        a = 0
        for k in range(D):
            shift = D - 1 - k
            a = (a << 1) + (((leaf >> shift) & 1) ^ flips[k][leaf >> (shift + 1)])
        return a

    perm = [-1] * N
    for x, y in enumerate(matching):
        perm[position(x, left)] = position(y, right)
    assert sorted(perm) == list(range(N))
    scores = [b[3] for b in blocks]
    assert [b[5] for b in blocks[:-1]] == [
        2,
        2**2050,
        2**772,
        2**288,
        2**108,
        48301604864,
    ]
    value = N * (N - 1) // 4 - sum(scores)
    assert inversions(perm) == value
    newick = tree(0, N) + ";"

    data = {
        "L": newick,
        "R": newick,
        "matching": list(enumerate(matching)),
        "left_flips": left,
        "right_flips": right,
        "layer_maxima": scores + scores[::-1],
        "row_masks": [z[4] for z in blocks],
        "attaining_sign_pairs_through_32": [z[5] for z in blocks[:-1]],
    }
    line = json.dumps(data, separators=(",", ":"))
    assert len(line) < 999000
    print(line)
    print(json.dumps({"interval": [str(value), str(value)]}))


if __name__ == "__main__":
    main()

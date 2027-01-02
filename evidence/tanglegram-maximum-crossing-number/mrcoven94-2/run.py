"""Integer certificate for a 16384-leaf tanglegram. Python 3.12."""
import json
from itertools import combinations
from struct import Struct

if not __debug__:
    raise RuntimeError("Run without -O or -OO")

D = 14
N = 1 << D
FULL = (1 << 32) - 1
SHIFTS = {16: (43592, 29192, 15432, 14432, 43048),
          32: (2659747880, 3703630528, 2241625824)}
P = (22, 1, 7, 17, 15, 14, 25, 13, 24, 27, 10, 23, 3, 20, 28, 4,
     8, 2, 30, 11, 0, 12, 26, 6, 5, 31, 16, 18, 29, 21, 19, 9)
Q = (7, 27, 19, 5, 6, 18, 31, 3, 10, 9, 17, 8, 26, 1, 12, 29,
     11, 28, 4, 20, 13, 24, 23, 14, 0, 30, 25, 16, 21, 15, 2, 22)
ROWS64 = 1311258207 | (3504755719 << 32)


def check(ok):
    if not ok:
        raise ArithmeticError("failed certificate check")


def span(generators):
    words = [0]
    for g in generators:
        words.extend([x ^ g for x in words])
    return words


def walsh(r):
    return [sum(((i & j).bit_count() & 1) << i for i in range(r))
            for j in range(r)]


def table(r):
    if r <= 8:
        return list(range(0, 1 << r, 2)) * ((N // (2*r)) // (1 << (r-1)))
    if r in SHIFTS:
        return [v ^ s for s in span(SHIFTS[r]) for v in walsh(r)]
    check(r == 64)
    h = walsh(32)
    # In the second batch change signs at indices 0 and 1 in each half.
    return [(h[j] ^ s) | ((h[perm[j]] ^ s ^ sign) << 32)
            for perm, s in ((P, 0), (Q, 3))
            for sign in (0, FULL) for j in range(32)]


def binary_rank(words):
    basis = {}
    for x in words:
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x
                break
            x ^= basis[i]
    return len(basis)


def move(x, perm):
    return sum(((x >> i) & 1) << perm[i] for i in range(32))


def bound64():
    # A score above 952 leaves less than 64 excess squared distance.
    # The README shows that one of these maps must then have a
    # nonconstant kernel vector. Rank 31 leaves only equal constants.
    h = walsh(32)
    bits = [h[1 << i] for i in range(5)]
    basis = [FULL] + bits + [a & b for a, b in combinations(bits, 2)]
    check(binary_rank(basis) == len(basis) == 16)
    for p, q in ((P, Q), (Q, P)):
        check(sorted(p) == list(range(32)))
        first = [move(w, p) for w in basis]
        second = [move(w, q) for w in basis]
        check(binary_rank(first + basis) == 31)
        # Top fully divisible by 8 in batch p, bottom in batch q.
        # I and J are the unchanged top and bottom half-spectra.
        for i in (bits[0], FULL ^ bits[0]):
            for j in (bits[0], FULL ^ bits[0]):
                k = move(i, q)
                images = [(a & j) | ((b & k) << 32)
                          for a, b in zip(first, second)]
                images += [(a & j) | ((a & k) << 32) for a in basis]
                check(binary_rank(images) == 31)
    return 952, ROWS64


def check_group(r, cols, pivots):
    # Signed columns form a group. Every orbit of row masks has exactly
    # one representative vanishing on all the indicated coordinates.
    group = set(cols) | {c ^ ((1 << r) - 1) for c in cols}
    mask = sum(1 << i for i in pivots)
    check(len(group) == 2*len(cols) == 1 << len(pivots))
    check(len({g & mask for g in group}) == len(group))
    check(all((a ^ b) in group for a in group for b in group))


def optimize32(cols):
    pivots = (0, 1, 2, 4, 8, 16, 18, 19, 22)
    check_group(32, cols, pivots)
    lows = span(1 << i for i in range(16) if i not in pivots)
    highs = span(1 << i for i in range(16) if i+16 not in pivots)
    check(len(lows) == 2048 and len(highs) == 4096)
    pairs = [(c & 65535, c >> 16) for c in cols if (c >> 16) < 32768]
    check(len(pairs) == 128 and all((c ^ 0xffff0000) in cols for c in cols))

    # |a+b| + |a-b| = 2 max(|a|, |b|). One unsigned 16-bit digit
    # per high mask. Each digit sum is at most 128*32, so no carries.
    fmt = Struct("<4096H")
    lookup = []
    for _, b in pairs:
        dots = [abs(16 - 2*(y ^ b).bit_count()) for y in highs]
        lookup.append([int.from_bytes(fmt.pack(*(2*max(t, v) for v in dots)),
                                      "little") for t in range(0, 17, 2)])
    best = -1
    for x in lows:
        packed = sum(row[abs(8 - (x ^ a).bit_count())]
                     for (a, _), row in zip(pairs, lookup))
        scores = fmt.unpack(packed.to_bytes(fmt.size, "little"))
        value = max(scores)
        if value > best:
            best = value
            arg = x | (highs[scores.index(value)] << 16)
    return best, arg


def optimize(r, cols):
    check(len(cols)*r == N//2 and all(0 <= c < 1 << r for c in cols))
    if r == 64:
        score, rows = bound64()
    elif r == 32:
        score, rows = optimize32(cols)
    else:
        if r == 16:
            pivots = (0, 1, 2, 3, 4, 5, 6, 8, 9, 10)
            check_group(r, cols, pivots)
            masks = span(1 << i for i in range(r) if i not in pivots)
        else:
            masks = range(1 << (r-1))  # global negation
        score, rows = max((sum(abs(r - 2*(x ^ c).bit_count()) for c in cols), x)
                          for x in masks)
    check(0 <= rows < 1 << r)
    dots = [r - 2*(rows ^ c).bit_count() for c in cols]
    check(sum(map(abs, dots)) == score)
    return score, [rows >> i & 1 for i in range(r)], [int(v < 0) for v in dots]


def build_matching(tables):
    partners = []
    for x in range(N):
        y = 0
        for t in range(D):
            k = D - 1 - t
            p = x >> (D-k)
            i, j = (p, y) if k <= t else (y, p)
            bit = ((x >> t) ^ (tables[min(k, t)][j] >> i)) & 1
            y = (y << 1) | bit
        partners.append(y)
    check(sorted(partners) == list(range(N)))
    # Reconstruct all two-match boxes from the permutation. Index each
    # box by its shorter prefix first, then its longer prefix.
    for k in range(D):
        t = D - 1 - k
        cols = tables[min(k, t)]
        seen = bytearray(N)
        for x, y in enumerate(partners):
            p, q = x >> (D-k), y >> (D-t)
            i, j = (p, q) if k <= t else (q, p)
            left = (x >> t) & 1
            right = (y >> k) & 1
            seen[2*(i*len(cols) + j) + left] += 1
            check((left ^ right) == ((cols[j] >> i) & 1))
        check(seen == bytes([1])*N)
    return partners


def rank(x, flips):
    pos = 0
    for k in range(D):
        child = (x >> (D-1-k)) & 1
        pos = 2*pos + (child ^ flips[k][x >> (D-k)])
    return pos


def recount(partners, left, right):
    order = [-1]*N
    for x, y in enumerate(partners):
        order[rank(x, left)] = rank(y, right)
    check(sorted(order) == list(range(N)))
    seen = total = 0
    for pos in order:
        total += (seen >> (pos + 1)).bit_count()
        seen |= 1 << pos
    return total


def newick(start, size):
    if size == 1:
        return str(start)
    h = size // 2
    return "(" + newick(start, h) + "," + newick(start+h, h) + ")"


def main():
    tables = [table(1 << k) for k in range(D//2)]
    partners = build_matching(tables)
    left, right, scores = {}, {}, []
    for k, cols in enumerate(tables):
        value, a, b = optimize(1 << k, cols)
        scores.append(value)
        t = D - 1 - k
        left[k], right[t] = a, b
        left[t], right[k] = b, a
    check(scores == [8192, 4096, 3072, 2240, 1624, 1232, 952])
    blocks = scores + scores[::-1]
    crossings = recount(partners, left, right)
    check(2*crossings + sum(blocks) == N*(N-1)//2)
    tree = newick(0, N) + ";"
    print(json.dumps(dict(left=tree, right=tree, matching=partners,
                          block_maxima=blocks, left_flips=left, right_flips=right)))
    print(json.dumps({"interval": [str(crossings)] * 2}))


if __name__ == "__main__":
    main()

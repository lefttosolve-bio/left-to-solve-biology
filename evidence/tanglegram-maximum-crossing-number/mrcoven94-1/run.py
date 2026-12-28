"""Exact crossing minimum for one 8192-leaf tanglegram. Python 3.12."""
import json
from itertools import combinations
from struct import Struct

D = 13
N = 1 << D

# Outside blocks from green87945, PR 260. A set bit means a minus sign.
SHIFTS = {16: (9448, 18504, 63072, 61472), 32: (2120724770, 877711460)}

# Middle block: column j of the upper Walsh matrix is paired with
# column PERM[j] of the lower Walsh matrix, with both relative signs.
PERM = (24, 27, 22, 8, 18, 6, 10, 11, 3, 13, 2, 29, 0, 21, 19, 12,
        14, 4, 5, 28, 30, 7, 31, 15, 9, 20, 1, 26, 23, 16, 17, 25)
MIDDLE_ROWS = 4262863668 | (1891404864 << 32)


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
    if r < 64:
        h = walsh(r)
        return [v ^ shift for shift in span(SHIFTS[r]) for v in h]
    h = walsh(32)
    check(sorted(PERM) == list(range(32)))
    return [h[j] | ((h[PERM[j]] ^ mask) << 32)
            for mask in (0, 0xffffffff) for j in range(32)]


def middle_bound():
    # A score above 496 would force complementary balanced quadratic
    # supports after permuting the coordinates (proof in README).
    h = walsh(32)
    variables = [h[1 << i] for i in range(5)]
    monomials = [0xffffffff] + variables
    monomials.extend(x & y for x, y in combinations(variables, 2))
    balanced = {w for w in span(monomials) if w.bit_count() == 16}
    check(len(balanced) == 36518)
    for word in balanced:
        moved = sum(((word >> j) & 1) << PERM[j] for j in range(32))
        check((0xffffffff ^ moved) not in balanced)
    return 496, MIDDLE_ROWS


def optimize32(cols):
    # Signed columns form an XOR group. Translating a row mask by a
    # group member preserves the score and can clear the eight pivots.
    group = set(cols) | {c ^ 0xffffffff for c in cols}
    pivots = (0, 1, 2, 3, 4, 5, 8, 16)
    mask = sum(1 << i for i in pivots)
    check(len(set(cols)) == 128)
    check(len(group) == 256 and len({g & mask for g in group}) == 256)
    check(all((a ^ b) in group for a in group for b in group))
    lows = span(1 << i for i in range(16) if i not in pivots)
    highs = range(0, 65536, 2)  # bit 16 is the first bit of the high half
    check(len(lows) * len(highs) == 1 << 24)

    # Pair columns whose high halves are opposites. The two absolute
    # dot products add to twice the larger absolute half dot product.
    pairs = [(c & 65535, c >> 16) for c in cols if (c ^ 0xffff0000) > c]
    check(len(pairs) == 64 and all((c ^ 0xffff0000) in cols for c in cols))

    # One packed integer holds one unsigned 16-bit digit per high mask.
    # The sum in any digit is at most 64*32 = 2048, so no carries cross.
    fmt = Struct("<32768H")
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
    check(len(cols) * r == N // 2 and all(0 <= c < 1 << r for c in cols))
    if r == 64:
        score, rows = middle_bound()
    elif r == 32:
        score, rows = optimize32(cols)
    else:
        # Simultaneously negating all row signs preserves the objective.
        score, rows = max((sum(abs(r - 2*(x ^ c).bit_count()) for c in cols), x)
                          for x in range(1 << (r-1)))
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
    tables = [table(1 << k) for k in range(7)]
    partners = build_matching(tables)
    left, right, scores = {}, {}, []
    for k, cols in enumerate(tables):
        value, a, b = optimize(1 << k, cols)
        scores.append(value)
        left[k], right[12-k] = a, b
        if k < 6:
            left[12-k], right[k] = b, a
    check(scores == [4096, 2048, 1536, 1120, 816, 632, 496])
    blocks = scores + scores[-2::-1]
    crossings = recount(partners, left, right)
    check(2*crossings + sum(blocks) == N*(N-1)//2)
    tree = newick(0, N) + ";"
    print(json.dumps(dict(left=tree, right=tree, matching=partners,
                          block_maxima=blocks)))
    print(json.dumps({"interval": [str(crossings)] * 2}))


if __name__ == "__main__":
    main()

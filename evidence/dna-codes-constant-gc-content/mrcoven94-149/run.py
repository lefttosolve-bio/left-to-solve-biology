"""Ordinary GC(11,8,5). Verify a witness, an unrestricted upper bound,
and optimality under a coordinate permutation of order five.
"""

if not __debug__:
    raise SystemExit(1)

from functools import lru_cache
from itertools import combinations
from math import comb
import json

SEEDS = (
    "GTGTAGCCAAA",
    "ACTACTTGGCA",
    "TACGTTCGAAC",
    "CCTTGTCTCAT",
    "GGCAATGAGAT",
    "CGAATCTGTAG",
    "AAAAACCCCCT",
    "CCCCCAAAAAA",
    "TTTTTGGGGGT",
    "GGGGGTTTTTA",
)


def shift(s):
    return s[1:5] + s[0] + s[6:10] + s[5] + s[-1]


def witness():
    words = []
    for i, seed in enumerate(SEEDS):
        s = seed
        for _ in range(5 if i < 6 else 1):
            words.append(s)
            s = shift(s)
        assert s == seed
    assert len(set(words)) == len(words) == 34
    for word in words:
        assert len(word) == 11 and set(word) <= set("ACGT")
        assert sum(c in "GC" for c in word) == 5
    hist = [0] * 12
    for x, y in combinations(words, 2):
        hist[sum(a != b for a, b in zip(x, y))] += 1
    assert hist == [0] * 8 + [400, 95, 42, 24]
    assert sum(hist) == comb(len(words), 2)
    return words, hist


def squares(hits, bins):
    q, s = divmod(hits, bins)
    return (bins - s) * q * q + s * (q + 1) ** 2


def upper():
    # Fix a GC letter in one column, then delete that column.
    m = 13

    def score(r, j, t):
        u, v = 4 - r, 6 - r
        signed_at = v - 2 * t
        return signed_at + v + 2 * (u - j)

    allowed = [
        score(r, j, t)
        for r in range(5)
        for j in range(5 - r)
        for t in range(7 - r)
        if 2 * r + j + t >= 8
    ]
    floor = squares(m * 6, 10) + 2 * squares(m * 4, 20)
    ceiling = m * score(0, 0, 0) + m * (m - 1) * max(allowed)
    assert len(allowed) == 26 and floor == 890 > ceiling == 884
    bound = 22 * (m - 1) // 5
    assert bound == 52
    return dict(
        excluded_block=m,
        types=len(allowed),
        maximum=max(allowed),
        diagonal=score(0, 0, 0),
        floor=floor,
        ceiling=ceiling,
        upper=bound,
    )


# Prefix of length ten in base four, low digit first. ACTG = 0,1,2,3.
# The final letter is handled separately.
def rot(x):
    return ((x & 0xFF3FC) >> 2) | ((x & 3075) << 8)


def wt(x):
    return ((x | x >> 1) & 0x55555).bit_count()


def orbit(x):
    y = rot(x)
    return (x, y, rot(y), rot(rot(y)), rot(rot(rot(y))))


def catalog():
    L = [[], []]
    for x in range(1048576):
        c = 5 - (x & 0x55555).bit_count()
        if c in (0, 1):
            y = rot(x)
            if (
                x < y
                and x < rot(y)
                and x < rot(rot(y))
                and x < rot(rot(rot(y)))
                and wt(x ^ y) >= 8
                and wt(x ^ rot(y)) >= 8
            ):
                L[c].append(x)
    return L


# For every possible query block, bitsets of prefixes with at most
# zero, one, two or three equal letters in this block.
def masks(A, offset):
    full = (1 << len(A)) - 1
    where = [[0] * 4 for _ in range(5)]
    for i, x in enumerate(A):
        b = 1 << i
        for j in range(5):
            where[j][(x >> (offset + 2 * j)) & 3] |= b
    T = []
    for x in range(1024):
        a, b, c, d = full, 0, 0, 0
        for j in range(5):
            v = where[j][(x >> (2 * j)) & 3]
            d = (d & ~v) | (c & v)
            c = (c & ~v) | (b & v)
            b = (b & ~v) | (a & v)
            a &= ~v
        T.append((a, a | b, a | b | c, a | b | c | d))
    return T


def bits(s):
    while s:
        b = s & -s
        yield b.bit_length() - 1
        s -= b


# The two functions allow three or two prefix agreements respectively.
def tables(L):
    A = sum(L, [])
    X = masks(A, 0)
    Y = masks(A, 10)

    def cross(x):
        p = -1
        for y in orbit(x):
            a, b, c, d = X[y & 1023]
            e, f, g, h = Y[y >> 10]
            p &= (a & h) | (b & g) | (c & f) | (d & e)
        return (p & ((1 << len(L[0])) - 1), p >> len(L[0]))

    def same(x, c):
        p = -1
        for y in orbit(x):
            a, b, k, _ = X[y & 1023]
            e, f, g, _ = Y[y >> 10]
            p &= (a & g) | (b & f) | (k & e)
        if c:
            return p >> len(L[0])
        return p & ((1 << len(L[0])) - 1)

    return cross, same


# Relative shifts, simultaneous multipliers, block exchange,
# and independent sign flips per block and per class.
def roots(L):
    unseen = set(L)
    for x in L:
        if x not in unseen:
            continue
        yield x
        for a in (1, 2, 3, 4):
            for b in range(5):
                u = sum((x >> (2 * ((a * i) % 5)) & 3) << (2 * i) for i in range(5))
                v = sum(
                    (x >> (10 + 2 * ((a * i + b) % 5)) & 3) << (2 * i) for i in range(5)
                )
                for t in (u + 1024 * v, v + 1024 * u):
                    G = t & 0x55555
                    for s in (0, G & 341, (~G) & 341, 341):
                        for z in (0, G & 349184, (~G) & 349184, 349184):
                            unseen.discard(min(orbit(t ^ ((s | z) << 1))))
    assert not unseen


def symmetry():
    # A single 5-cycle would force five identical columns.
    assert 5 < 8 and 11 - 5 < 8 and 4 < 34
    L = catalog()
    assert list(map(len, L)) == [17760, 13440]
    raw, local = tables(L)

    # Cache only a fraction of the compatibility graph.
    @lru_cache(maxsize=3000)
    def cross(i):
        return raw(i)

    @lru_cache(maxsize=5000)
    def same(i, c):
        return local(i, c)

    def meet(P, x, c):
        B = cross(x)
        return tuple(
            a & (same(x, c % 2) if j == c else B[j % 2]) for j, a in enumerate(P)
        )

    def clique(P, k):
        if k == 1:
            return any(P)
        if sum(t.bit_count() for t in P) < k:
            return False
        B = list(P)
        for c, s in enumerate(P):
            for i in bits(s):
                B[c] ^= 1 << i
                if clique(meet(B, L[c % 2][i], c), k - 1):
                    return True
        return False

    def edges(s, c):
        for i in bits(s):
            s ^= 1 << i
            for j in bits(s & same(L[c][i], c)):
                yield L[c][i], L[c][j]

    # First rule out a triple with the same final letter. In the
    # remaining 2+2+2+1 case normalize two doubles to A and C.
    tot = [0] * 7
    for c in (1, 0):
        V = L[c]
        for x in roots(V):
            tot[c] += 1
            P = meet([-1] * 4, x, c)
            for y, z in edges(P[c], c):
                tot[2 + c] += 1
                assert not clique(meet(meet(P, y, c), z, c), 4)
            if c:
                continue
            for i in bits(P[0]):
                tot[4] += 1
                A = meet(P, V[i], 0)
                for u, v in edges(A[1], 1):
                    tot[5] += 1
                    B = meet(meet(A, u, 1), v, 1)
                    for a, b in ((2, 3), (3, 2)):
                        for g, h in edges(B[a], a % 2):
                            tot[6] += 1
                            assert not (B[b] & cross(g)[b % 2] & cross(h)[b % 2])
    assert tot == [34, 28, 133, 0, 1796, 10499, 6]
    # Fixed words have constant blocks, and must differ on both blocks.
    assert 5 + 1 < 8
    bound = 6 * 5 + 4
    return dict(
        prefixes=list(map(len, L)),
        roots=tot[:2],
        triples=tot[2:4],
        doubles=tot[4:],
        upper=bound,
    )


def main():
    words, hist = witness()
    dual = upper()
    order_five = symmetry()
    assert order_five["upper"] == len(words)
    print(
        json.dumps(
            dict(
                table="GC",
                n=11,
                d=8,
                w=5,
                size=len(words),
                words=words,
                distances=hist,
                dual=dual,
                order_five=order_five,
            )
        )
    )
    print(json.dumps({"interval": [str(len(words)), str(dual["upper"])]}))


if __name__ == "__main__":
    main()

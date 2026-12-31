"""Exact lower and upper certificates for A_4^(GC,RC)(9,7,4)."""

import json
from collections import Counter
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Run without -O or -OO. Assertions check the certificate.")

WORDS = (
    "TACCACCAA",
    "AGGTATGGT",
    "CTTGAAACC",
    "GCAAAGTTG",
    "TCATCAGAC",
    "AAGCCAATG",
    "GATACTGCA",
    "CTGACCTAT",
)
ALPHABET = "ATCG"
COMP = str.maketrans(ALPHABET, "TAGC")


def popcount(z):
    return z.bit_count() if hasattr(int, "bit_count") else bin(z).count("1")


def encode(word):
    return sum(ALPHABET.index(c) << (2 * i) for i, c in enumerate(word))


def verify_lower():
    assert len(WORDS) == len(set(WORDS)) == 8
    for word in WORDS:
        assert len(word) == 9 and set(word) <= set(ALPHABET)
        assert word.count("G") + word.count("C") == 4

    def distance(x, y):
        h = sum(a != b for a, b in zip(x, y))
        z = encode(x) ^ encode(y)
        assert h == popcount((z | (z >> 1)) & 0x15555)
        assert h >= 7
        return h

    direct = Counter(distance(x, y) for x, y in combinations(WORDS, 2))
    reverse = Counter()
    for y in WORDS:
        rc = y[::-1].translate(COMP)
        # Reverse two-bit digits, toggling the low bit of each.
        z = encode(y)
        assert encode(rc) == sum((((z >> (2*i)) & 3) ^ 1) << (16-2*i)
                                 for i in range(9))
        for x in WORDS:
            reverse[distance(x, rc)] += 1
    assert direct == {7: 22, 8: 6} and reverse == {7: 60, 8: 4}
    print("GC,RC n=9 d=7 w=4", *WORDS)
    print("Unordered distances", dict(direct), "ordered RC distances", dict(reverse))


# Delete the center and store (left half, reverse complement of right half).
# Each half is a base-four index. RC swaps the two halves.
HALVES = list(product(range(4), repeat=4))
GC = [sum(c >= 2 for c in h) for h in HALVES]
DIFF = [sum(c != 0 for c in h) for h in HALVES]


def candidates(weight):
    return [(a, b) for a in range(256) for b in range(256)
            if GC[a] + GC[b] == weight and DIFF[a ^ b] >= 3]


def first_type(word):
    # Count mixed pairs, equal GC pairs, and equal AT pairs.
    a, b = word
    mixed = gc = at = 0
    for u, v in zip(HALVES[a], HALVES[b]):
        if (u ^ v) >= 2:
            mixed += 1
        elif u == v:
            if u >= 2:
                gc += 1
            else:
                at += 1
    return 10 * mixed + 2 * gc + at


def local_key(a, b, c, d):
    # Canonicalize two rows at one mirrored pair. A common swap of
    # endpoints and a common relabeling within each class are allowed.
    def label(row):
        first = [None, None]
        value = 0
        for letter in row:
            group = letter >> 1
            if first[group] is None:
                first[group] = letter & 1
            value = 4 * value + (letter ^ first[group])
        return value

    return min(label((a, b, c, d)), label((b, a, d, c)))


LOCAL = {q: local_key(*q) for q in product(range(4), repeat=4)}


def pair_key(x, y):
    a, b = x
    c, d = y
    return tuple(sorted(LOCAL[q] for q in zip(HALVES[a], HALVES[b],
                                              HALVES[c], HALVES[d])))


def fits(x, y, same):
    a, b = x
    c, d = y
    return (DIFF[a ^ c] + DIFF[b ^ d] >= 6 + same and
            DIFF[a ^ d] + DIFF[b ^ c] >= 6)


def half_masks(pool, side):
    # Bit i denotes pool[i]. Tabulate at most 0, 1, 2 agreements
    # with each possible query half on the indicated side of the pool.
    hits = [[0] * 4 for _ in range(4)]
    for i, w in enumerate(pool):
        bit = 1 << i
        for j, c in enumerate(HALVES[w[side]]):
            hits[j][c] |= bit
    full = (1 << len(pool)) - 1
    out = []
    for half in HALVES:
        zero = one = two = full
        for j, c in enumerate(half):
            miss = full ^ hits[j][c]
            two = (two & miss) | one
            one = (one & miss) | zero
            zero &= miss
        out.append((zero, one, two))
    return out


def compatibility(pool):
    left, right = half_masks(pool, 0), half_masks(pool, 1)

    def mask(word, same):
        # At most 1 direct outside agreement if centers match, else 2.
        # At most 2 crossed agreements in either case.
        a, b = word
        p, q, r = left[a]
        s, t, u = right[b]
        direct = (p & t) | (q & s) if same else (p & u) | (q & t) | (r & s)
        p, q, r = left[b]
        s, t, u = right[a]
        return direct & ((p & u) | (q & t) | (r & s))

    return mask


def search(first, kind, a_words, c_words):
    # The first A-centered row has minimum type. The second has
    # minimum pair key relative to the first, with ties retained.
    rows = sorted((pair_key(first, y), y) for y, t in a_words
                  if t >= kind and fits(first, y, True))
    aa = [y for _, y in rows]
    cc = [y for y in c_words if fits(first, y, False)]
    to_a = compatibility(aa)
    to_c = compatibility(cc)
    adj = [to_a(y, True) for y in aa]
    cross = [to_c(y, False) for y in aa]
    cadj = [to_c(y, True) for y in cc]
    pairs = triples = fours = fives = singles = edges = 0
    for i, (key, _) in enumerate(rows):
        if i and key == rows[i - 1][0]:
            continue
        pairs += 1
        # Intersect neighborhoods, choosing each remaining index in
        # increasing order. There are no self edges.
        js = adj[i] & (-1 << i)
        triples += popcount(js)
        while js:
            j = (js & -js).bit_length() - 1
            js &= js - 1
            ks = js & adj[j]
            fours += popcount(ks)
            while ks:
                k = (ks & -ks).bit_length() - 1
                ks &= ks - 1
                ls = ks & adj[k]
                while ls:
                    l = (ls & -ls).bit_length() - 1
                    ls &= ls - 1
                    fives += 1
                    us = cross[i] & cross[j] & cross[k] & cross[l]
                    singles += popcount(us)
                    while us:
                        u = (us & -us).bit_length() - 1
                        us &= us - 1
                        vs = us & cadj[u]
                        while vs:
                            v = (vs & -vs).bit_length() - 1
                            vs &= vs - 1
                            edges += 1
                            assert not (vs & cadj[v]), "compatible C triangle"
    return pairs, triples, fours, fives, singles, edges


def verify_upper():
    # Six words with a common letter would need 105 distance units
    # in eight coordinates, which can supply at most 104.
    assert 15 * 7 > 8 * (15 - 2)
    # The 18 doubled rows saturate all 18 A and T slots of capacity 5.
    assert 18 * (9 - 4) == 9 * 2 * 5
    assert 18 - 2 * 5 == 2 * 4  # four C and four G centers by RC
    a_words = [(w, first_type(w)) for w in candidates(4)]
    c_words = candidates(3)
    roots = {t: w for w, t in a_words}
    assert sorted(roots) == [0, 1, 2, 20, 21, 22, 40]
    counts = [search(x, t, a_words, c_words) for t, x in sorted(roots.items())]
    totals = tuple(map(sum, zip(*counts)))
    print("A pairs, triples, fours, fives, C vertices, C edges", totals)
    assert totals == (567, 57650, 238982, 10704, 82504, 11564)
    print("No compatible C triangle. Nine RC pairs are impossible.")


if __name__ == "__main__":
    verify_lower()
    verify_upper()
    print(json.dumps({"interval": [str(len(WORDS))] * 2}))

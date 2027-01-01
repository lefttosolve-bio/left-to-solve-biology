"""Exact integer certificate for A_4^{GC,RC}(19, 8, 9) in [68068, 1320033].

Constructs 68,068 reverse-complement constant-GC DNA words of length 19,
GC-weight 9, and minimum Hamming/reverse-complement distance 8 by palindromic
3-letter center symbol-splitting of the extremal Hermitian self-dual [18, 9, 8]_4
code S_18 (MacWilliams-Odlyzko-Sloane-Ward; Grassl's BKLC tables).

Verification uses standard-library exact integer arithmetic only, rejects
optimized Python (-O / -OO), reads no files, and exhaustively checks all
C(136136, 2) = 9,266,437,180 unordered pairs of the doubled code C U rc(C)
directly on the emitted 19-letter DNA strings.
"""
import base64
from collections import Counter
from functools import cache
import hashlib
import json
from math import comb
import zlib

if not __debug__:
    raise SystemExit(1)

N, D, W = 19, 8, 9
LETTERS = "ATCG"
COMP = str.maketrans("ATCG", "TAGC")

# GF(4) multiplication table with 0,1,2,3 representing 0, 1, u, u+1 (u^2 = u+1)
# and XOR addition. High bit (value >= 2) indicates GC class {C, G}; low bit
# selects within class (0=A, 1=T, 2=C, 3=G), so XOR by 1 is Watson-Crick complement.
MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)

# Systematic 9x18 generator matrix of the extremal Hermitian self-dual
# [18, 9, 8]_4 code S_18 (Grassl, codetables.de/BKLC/BKLC.php?q=4&n=18&k=9).
ROWS_S18 = (
    "100000000122002222",
    "010000000032320313",
    "001000000031233023",
    "000100000220222201",
    "000010000213332232",
    "000001000120310321",
    "000000100332302130",
    "000000010333031220",
    "000000001122133001",
)

# Palindromic 3-letter center tag map TAG[(g_out, a, b)] -> 3-letter DNA string
# of GC-weight 9 - g_out, mapping middle digits (pos 8, pos 9) of S_18 to
# positions (8, 9, 10) of the length-19 DNA word.
# Satisfies rc(TAG[(g_out, a, b)]) == TAG[(g_out, a^1, b^1)] and
# d_H(TAG[(g1, a1, b1)], TAG[(g2, a2, b2)]) >= (a1 != a2) + (b1 != b2)
# for all 24 x 24 ordered pairs (including across distinct g_out layers).
TAG = {
    (9, 0, 2): "AAA", (9, 1, 3): "TTT", (9, 0, 3): "TAT", (9, 1, 2): "ATA",
    (8, 0, 0): "AAC", (8, 1, 1): "GTT", (8, 0, 1): "AAG", (8, 1, 0): "CTT",
    (8, 2, 2): "ACA", (8, 3, 3): "TGT", (8, 2, 3): "TTC", (8, 3, 2): "GAA",
    (7, 0, 2): "ACC", (7, 1, 3): "GGT", (7, 0, 3): "AGC", (7, 1, 2): "GCT",
    (7, 2, 0): "TCG", (7, 3, 1): "CGA", (7, 2, 1): "GTG", (7, 3, 0): "CAC",
    (6, 2, 2): "GCG", (6, 3, 3): "CGC", (6, 2, 3): "GGG", (6, 3, 2): "CCC",
}

ONES18 = sum(1 << (2 * i) for i in range(18))
HIGH18 = ONES18 << 1
OUTER_HIGH18 = sum(2 << (2 * i) for i in range(18) if i not in (8, 9))


def pack18(digits):
    return sum(d << (2 * i) for i, d in enumerate(digits))


def weight18(x):
    return ((x | (x >> 1)) & ONES18).bit_count()


def flip18(x):
    """Reverse outer 16 coordinates (0..7 <-> 17..10) and fix middle pair (8, 9)."""
    res = ((x >> 16) & 15) << 16
    for i in range(8):
        res |= ((x >> (2 * i)) & 3) << (2 * (17 - i))
        res |= ((x >> (2 * (17 - i))) & 3) << (2 * i)
    return res


def involution_t(x):
    """Involution T(x) = flip18(x) ^ 1^18 on S_18."""
    return flip18(x) ^ ONES18


def rc(word):
    return word.translate(COMP)[::-1]


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b, strict=True))


def verify_tag_table():
    assert len(TAG) == 24
    for (g1, a1, b1), t1 in TAG.items():
        assert g1 in (6, 7, 8, 9)
        assert 0 <= a1 <= 3 and 0 <= b1 <= 3
        assert len(t1) == 3 and set(t1) <= set(LETTERS)
        assert sum(c in "CG" for c in t1) == W - g1
        # Parity check: total GC weight of S_18 words is even.
        assert (g1 + (a1 >> 1) + (b1 >> 1)) % 2 == 0
        # Exact Watson-Crick compatibility with T: (a, b) -> (a^1, b^1).
        mate_key = (g1, a1 ^ 1, b1 ^ 1)
        assert mate_key in TAG and rc(t1) == TAG[mate_key]
        for (g2, a2, b2), t2 in TAG.items():
            req = int(a1 != a2) + int(b1 != b2)
            assert hamming(t1, t2) >= req


def parent_code_s18():
    assert len(ROWS_S18) == 9
    rows = [[int(c) for c in row] for row in ROWS_S18]
    assert all(len(r) == 18 and all(0 <= d <= 3 for d in r) for r in rows)
    parent = [0]
    for row in rows:
        multiples = [pack18(MUL[m][d] for d in row) for m in range(4)]
        parent = [x ^ y for y in multiples for x in parent]
    space = set(parent)
    assert len(space) == len(parent) == 1 << 18
    # Every codeword of S_18 has even GC weight and nonzero weight >= 8.
    assert all((x & HIGH18).bit_count() % 2 == 0 for x in parent)
    assert min(map(weight18, parent[1:])) == D
    # S_18 contains 1^18 and is preserved by flip18 (check all 18 binary generators).
    assert ONES18 in space
    assert all(flip18(parent[1 << i]) in space for i in range(18))
    return parent


def encode19(x, tag3):
    left = "".join(LETTERS[(x >> (2 * i)) & 3] for i in range(8))
    right = "".join(LETTERS[(x >> (2 * i)) & 3] for i in range(10, 18))
    return left + tag3 + right


def construct():
    verify_tag_table()
    parent = parent_code_s18()
    reps = []
    mates = []
    layer_counts = Counter()
    for x in parent:
        g_out = (x & OUTER_HIGH18).bit_count()
        a = (x >> 16) & 3
        b = (x >> 18) & 3
        key = (g_out, a, b)
        if key not in TAG:
            continue
        tx = involution_t(x)
        assert tx != x and involution_t(tx) == x
        assert (tx & OUTER_HIGH18).bit_count() == g_out
        mate_key = (g_out, (tx >> 16) & 3, (tx >> 18) & 3)
        assert mate_key == (g_out, a ^ 1, b ^ 1)
        if x < tx:
            w = encode19(x, TAG[key])
            mw = encode19(tx, TAG[mate_key])
            reps.append(w)
            mates.append(mw)
            layer_counts[g_out] += 1
    assert layer_counts == {9: 11440, 8: 25740, 7: 22880, 6: 8008}
    assert len(reps) == len(mates) == 68068
    assert all(rc(w) == mw for w, mw in zip(reps, mates, strict=True))
    reps.sort()
    return reps, dict(sorted(layer_counts.items()))


def verify_emitted_code(reps):
    # Basic sanity checks on helper routines.
    assert hamming("ACGT", "ACGT") == 0 and hamming("ACGT", "TGCA") == 4
    assert rc("AACGTT") == "AACGTT" and rc("ACG") == "CGT"

    m = len(reps)
    assert m == 68068
    mates = [rc(w) for w in reps]
    assert all(rc(mw) == w for w, mw in zip(reps, mates, strict=True))
    words = reps + mates
    assert len(words) == len(set(words)) == 2 * m == 136136
    letter_set = set(LETTERS)
    for w in words:
        assert len(w) == N and set(w) <= letter_set
        assert sum(c in "CG" for c in w) == W

    self_dist = Counter(hamming(w, mw) for w, mw in zip(reps, mates, strict=True))
    assert min(self_dist) >= D
    assert self_dist == {9: 1800, 11: 5568, 13: 11976, 15: 20816, 17: 20544, 19: 7364}
    # Witness that the minimum distance 8 is attained.
    assert any(hamming(reps[0], w) == D for w in reps[1:500])

    # Exhaustive pairwise distance >= 8 check on all C(136136, 2) = 9,266,437,180
    # unordered pairs of C U rc(C) directly on the emitted ASCII letters.
    # Bit j of each integer tracks earlier word j; three bit planes accumulate
    # mismatch counts modulo 8 and `far` latches any carry out of the 4s bit.
    assert D == 8
    same = [dict.fromkeys(LETTERS, 0) for _ in range(N)]
    prefix = 0
    pairs = 0
    for w in words:
        bit = prefix + 1
        one = two = four = far = 0
        for col, ch in zip(same, w, strict=True):
            diff = prefix ^ col[ch]
            col[ch] |= bit
            c2 = one & diff
            one ^= diff
            c4 = two & c2
            two ^= c2
            far |= four & c4
            four ^= c4
        assert far == prefix
        pairs += far.bit_count()
        prefix |= bit
    expected_pairs = comb(2 * m, 2)
    assert pairs == expected_pairs == 9266437180
    return pairs, dict(sorted(self_dist.items()))


def min_sum_sq(total, bins):
    """Exact minimum of sum_{i=1}^{bins} x_i^2 for integers x_i >= 0 summing to total."""
    q, r = divmod(total, bins)
    return (bins - r) * q * q + r * (q + 1) * (q + 1)


def plotkin_int_gc(n, d, w):
    """Exact integer Cauchy-Schwarz Plotkin bound for A_4^{GC}(n, d, w)."""
    den = 2 * n * d - (2 * n * n - w * w - (n - w) * (n - w))
    if den <= 0:
        return None
    hi = (2 * n * d) // den + 2
    for m in range(hi, 0, -1):
        lhs = n * m * m - min_sum_sq(m * w, 2 * n) - min_sum_sq(m * (n - w), 2 * n)
        if lhs >= m * (m - 1) * d:
            return m
    return 1


@cache
def binary_ub(n, d):
    """Exact integer Plotkin / Johnson upper bound for A_2(n, d)."""
    if d > n:
        return 1
    if 2 * d > n:
        hi = (2 * d) // (2 * d - n) + 2
        for m in range(hi, 0, -1):
            if n * (m * m - min_sum_sq(m, 2)) >= m * (m - 1) * d:
                return m
        return 1
    return min(1 << (n - d + 1), 2 * binary_ub(n - 1, d))


@cache
def king_plotkin_gc_ub(n, d, w):
    """Self-contained exact integer upper bound for A_4^{GC}(n, d, w).

    Combines King (EJC 2003, Thm. 2) constant-GC shortening recursion with
    exact integer Cauchy-Schwarz Plotkin bounds for constant-GC, quaternary,
    and binary codes.
    """
    if w < 0 or w > n:
        return 0
    if d > n:
        return 1
    if w == 0 or w == n:
        return binary_ub(n, d)
    ub = comb(n, w) * (1 << n)
    if d == n:
        ub = min(ub, 4)
    p = plotkin_int_gc(n, d, w)
    if p is not None:
        ub = min(ub, p)
    if 4 * d > 3 * n:
        hi = (4 * d) // (4 * d - 3 * n) + 2
        for m in range(hi, 0, -1):
            if n * (m * m - min_sum_sq(m, 4)) >= m * (m - 1) * d:
                ub = min(ub, m)
                break
    if n > d:
        if w > 0:
            ub = min(ub, (2 * n * king_plotkin_gc_ub(n - 1, d, w - 1)) // w)
        if w < n:
            ub = min(ub, (2 * n * king_plotkin_gc_ub(n - 1, d, w)) // (n - w))
    return ub


def upper_bound_gcrc():
    # For any GCRC(19, 8, 9) code C, C and rc(C) are disjoint (since d >= 8 > 0)
    # and C U rc(C) is a GC(19, 8, 9) code of size 2|C|, so |C| <= A_4^{GC}(19,8,9) // 2.
    gc_ub = king_plotkin_gc_ub(N, D, W)
    assert gc_ub == 2640066
    gcrc_ub = gc_ub // 2
    assert gcrc_ub == 1320033
    return gcrc_ub


def compress_columns(reps):
    cols = []
    for i in range(N):
        raw = "".join(w[i] for w in reps).encode("ascii")
        cols.append(base64.b64encode(zlib.compress(raw, 9)).decode("ascii"))
    # Round-trip decode verification.
    decoded_cols = [zlib.decompress(base64.b64decode(c, validate=True)) for c in cols]
    assert len(decoded_cols) == N and all(len(c) == len(reps) for c in decoded_cols)
    rebuilt = [bytes(row).decode("ascii") for row in zip(*decoded_cols, strict=True)]
    assert rebuilt == reps
    return cols


if __name__ == "__main__":
    reps, layer_counts = construct()
    pairs_checked, self_distances = verify_emitted_code(reps)
    upper = upper_bound_gcrc()
    compressed_words = compress_columns(reps)
    words_sha256 = hashlib.sha256("\n".join(reps).encode("ascii")).hexdigest()
    record = json.dumps(
        {
            "table": "GCRC",
            "n": N,
            "d": D,
            "w": W,
            "size": len(reps),
            "doubled_size": 2 * len(reps),
            "pairs_checked": pairs_checked,
            "layer_counts": layer_counts,
            "self_distances": self_distances,
            "upper_bound": upper,
            "words_sha256": words_sha256,
            "encoding": "base64(zlib(ASCII columns))",
            "words": compressed_words,
        },
        separators=(",", ":"),
    )
    claim = json.dumps({"interval": [str(len(reps)), str(upper)]})
    assert len(record.encode("utf-8")) + len(claim.encode("utf-8")) + 2 < 950000
    print(record)
    print(claim)

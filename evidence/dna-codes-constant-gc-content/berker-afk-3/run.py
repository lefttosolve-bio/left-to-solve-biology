"""Exact integer certificate for A_4^{GC,RC}(18, 8, 9) in [30780, 347378].

Constructs 30,780 reverse-complement constant-GC DNA words of length 18,
GC-weight 9, and minimum Hamming/reverse-complement distance 8 via a 10-key
nonlinear two-symbol center substitution on Grassl's extremal Hermitian
self-dual [18, 9, 8]_4 code S_18 (MacWilliams-Odlyzko-Sloane-Ward).

Verification uses standard-library exact integer arithmetic only, rejects
optimized Python (-O / -OO), reads no files, checks all 100 ordered tag
distance inequalities, and exhaustively verifies all
C(61560, 2) = 1,894,786,020 unordered pairs of the doubled code C U rc(C)
directly on the emitted 18-letter ASCII DNA strings.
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

N, D, W = 18, 8, 9
LETTERS = "ATCG"
COMP = str.maketrans("ATCG", "TAGC")

# GF(4) multiplication table with 0,1,2,3 representing 0, 1, u, u+1 (u^2 = u+1)
# and XOR addition. Digits 0,1,2,3 map to A,T,C,G, so XOR by 1 is Watson-Crick
# complement and high bit (value >= 2) indicates GC class {C, G}.
MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)

# Systematic 9x18 generator matrix of S_18 = [18, 9, 8]_4
# (Grassl, codetables.de/BKLC/BKLC.php?q=4&n=18&k=9).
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

# Five representative keys (g_out, a, b) -> 2-letter center DNA tag of GC weight 9 - g_out.
# Mates are (g_out, a^2, b^2) -> rc(tag), forming 10 disjoint keys total.
REP_TAGS = {
    (9, 1, 2): "AA",
    (7, 1, 2): "CC",
    (8, 1, 1): "AC",
    (8, 1, 0): "TC",
    (8, 0, 0): "TG",
}

ONES18 = sum(1 << (2 * i) for i in range(N))
TWOS18 = ONES18 << 1
OUTER_HIGH18 = sum(2 << (2 * i) for i in range(N) if i not in (8, 9))
LEFT8_XOR3 = (1 << 16) - 1  # XOR every digit in positions 0..7 by 3


def pack18(digits):
    return sum(d << (2 * i) for i, d in enumerate(digits))


def weight18(x):
    return ((x | (x >> 1)) & ONES18).bit_count()


def flip18(x):
    """Reverse outer 16 coordinates (0..7 <-> 17..10) while fixing middle (8, 9)."""
    res = x & 0xF0000
    for i in range(8):
        res |= ((x >> (2 * i)) & 3) << (2 * (17 - i))
        res |= ((x >> (2 * (17 - i))) & 3) << (2 * i)
    return res


def rc(word):
    return word.translate(COMP)[::-1]


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b, strict=True))


def gc_weight(word):
    return sum(ch in "CG" for ch in word)


def render18(v, tag2):
    left = "".join(LETTERS[(v >> (2 * i)) & 3] for i in range(8))
    right = "".join(LETTERS[(v >> (2 * i)) & 3] for i in range(10, N))
    return left + tag2 + right


def verify_tag_table():
    tag = dict(REP_TAGS)
    for (g, a, b), t in REP_TAGS.items():
        tag[(g, a ^ 2, b ^ 2)] = rc(t)
    assert len(tag) == 10
    for (g1, a1, b1), t1 in tag.items():
        assert g1 in (7, 8, 9) and len(t1) == 2 and set(t1) <= set(LETTERS)
        assert gc_weight(t1) == W - g1
        assert tag[(g1, a1 ^ 2, b1 ^ 2)] == rc(t1)
        for (_, a2, b2), t2 in tag.items():
            assert hamming(t1, t2) >= int(a1 != a2) + int(b1 != b2)
    return tag


def parent_code_s18():
    rows = [[int(c) for c in row] for row in ROWS_S18]
    assert len(rows) == 9 and all(len(r) == N for r in rows)
    parent = [0]
    for row in rows:
        muls = [pack18(MUL[m][d] for d in row) for m in range(4)]
        parent = [x ^ y for y in muls for x in parent]
    space = set(parent)
    assert len(space) == len(parent) == 1 << 18
    assert all((x & TWOS18).bit_count() % 2 == 0 for x in parent)
    assert min(map(weight18, parent[1:])) == D
    assert TWOS18 in space
    assert all(flip18(parent[1 << i]) in space for i in range(18))
    return parent, space


def construct():
    tag = verify_tag_table()
    parent, space = parent_code_s18()
    reps = []
    key_counts = Counter()
    for x in parent:
        # XOR first 8 outer digits by 3; under T(x) = flip18(x) ^ 2^18,
        # outer positions map by 3 ^ 2 = 1 (exact Watson-Crick complement + reversal).
        v = x ^ LEFT8_XOR3
        g_out = (v & OUTER_HIGH18).bit_count()
        a = (x >> 16) & 3
        b = (x >> 18) & 3
        key = (g_out, a, b)
        if key not in REP_TAGS:
            continue
        tx = flip18(x) ^ TWOS18
        assert tx != x and tx in space
        tv = tx ^ LEFT8_XOR3
        mkey = ((tv & OUTER_HIGH18).bit_count(), (tx >> 16) & 3, (tx >> 18) & 3)
        assert mkey == (g_out, a ^ 2, b ^ 2) and mkey not in REP_TAGS
        w = render18(v, tag[key])
        mw = render18(tv, tag[mkey])
        assert rc(w) == mw
        reps.append(w)
        key_counts[key] += 1
    assert [key_counts[k] for k in REP_TAGS] == [5720, 5720, 6470, 6400, 6470]
    assert len(reps) == 30780
    reps.sort()
    layer_counts = {
        9: key_counts[(9, 1, 2)],
        8: key_counts[(8, 1, 1)] + key_counts[(8, 1, 0)] + key_counts[(8, 0, 0)],
        7: key_counts[(7, 1, 2)],
    }
    return reps, layer_counts


def verify_emitted_code(reps):
    assert hamming("ACGT", "ACGT") == 0 and hamming("ACGT", "TGCA") == 4
    assert rc("AACGTT") == "AACGTT" and rc("ACG") == "CGT"

    m = len(reps)
    assert m == 30780
    mates = [rc(w) for w in reps]
    assert all(rc(mw) == w for w, mw in zip(reps, mates, strict=True))
    words = reps + mates
    assert len(words) == len(set(words)) == 2 * m == 61560
    letter_set = set(LETTERS)
    for w in words:
        assert len(w) == N and set(w) <= letter_set and gc_weight(w) == W

    self_dist = Counter(hamming(w, mw) for w, mw in zip(reps, mates, strict=True))
    assert min(self_dist) == D
    assert self_dist == {8: 920, 10: 2060, 12: 6168, 14: 7872, 16: 10752, 18: 3008}

    # Exhaustive pairwise distance >= 8 check on all C(61560, 2) = 1,894,786,020
    # unordered pairs of C U rc(C) directly on the emitted ASCII strings.
    assert D == 8
    same = [dict.fromkeys(LETTERS, 0) for _ in range(N)]
    prefix = pairs = 0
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
    assert pairs == comb(2 * m, 2) == 1894786020
    return pairs, dict(sorted(self_dist.items()))


def min_sum_sq(total, bins):
    q, r = divmod(total, bins)
    return (bins - r) * q * q + r * (q + 1) * (q + 1)


def plotkin_int_gc(n, d, w):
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
    gc_ub = king_plotkin_gc_ub(N, D, W)
    assert gc_ub == 694756
    gcrc_ub = gc_ub // 2
    assert gcrc_ub == 347378
    return gcrc_ub


def compress_columns(reps):
    cols = []
    for i in range(N):
        raw = "".join(w[i] for w in reps).encode("ascii")
        cols.append(base64.b64encode(zlib.compress(raw, 9)).decode("ascii"))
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
            "layer_counts": layer_counts,
            "pairs_checked": pairs_checked,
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

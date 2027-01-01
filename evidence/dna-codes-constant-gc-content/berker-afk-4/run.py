"""Exact integer certificate for A_4^{GC,RC}(18, 7, 9) in [61646, 1771492].

Constructs 61,646 reverse-complement constant-GC DNA words of length 18,
GC-weight 9, and minimum Hamming/reverse-complement distance 7 from Grassl's
extremal Hermitian self-dual [18, 9, 8]_4 code S_18 using the fixed-point-omitted
reversal involution T = flip18, symmetric outer scaling, self-RC 2-letter center
tags (CG, GC, AT, TA) across g_out in {7, 8, 9} (base 60,912), and 734 extra
conflict-free oriented pairs (367 each at g_out = 7 and g_out = 9).

Verification uses standard-library exact integer arithmetic only, rejects
optimized Python (-O / -OO), reads no files, and exhaustively verifies all
C(123292, 2) = 7,600,396,986 unordered pairs of the doubled code C U rc(C)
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

N, D, W = 18, 7, 9
LETTERS = "ATCG"
COMP = str.maketrans("ATCG", "TAGC")

MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)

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

# Symmetric outer scaling pattern Y = 11211321 (mirrored on right half);
# digits multiplied by Y^2 in GF(4) (1->1, 2->3, 3->2), right half complemented,
# and positions (7, 10) toggled by XOR 2 to enrich outer GC-weight 8.
YS = "11211321"
COEF = [int("0132"[int(c)]) for c in YS + "00" + YS[::-1]]
TAG = {
    7: ("CG", "GC", "CC", "CC"),
    8: ("AC", "TC", "AG", "TG"),
    9: ("AT", "TA", "AA", "AA"),
}


def pack18(digits):
    return sum(int(d) << (2 * i) for i, d in enumerate(digits))


ONES18 = pack18("1" * N)
GCMASK = pack18("0213"[int(c)] for c in YS + "00" + YS[::-1])
OFFSET = (1 << 14) | (1 << 20)
# Fixed symmetric S_18 word toggling all 16 outer GC classes while fixing middle digit a.
Z_SHIFT = 61897479835


def flip18(x):
    return (x & 0xF0000) | sum(((x >> (2 * i)) & 3) << (34 - 2 * i) for i in range(N) if i not in (8, 9))


def weight18(x):
    return ((x | (x >> 1)) & ONES18).bit_count()


def g_outer(x):
    y = x & GCMASK
    return ((y ^ (y >> 1) ^ OFFSET) & ONES18).bit_count()


def mid_a(x):
    return (x >> 16) & 3


def rc(word):
    return word.translate(COMP)[::-1]


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b, strict=True))


def encode18(x, tag2):
    s = "".join(
        LETTERS[MUL[m][(x >> (2 * i)) & 3] ^ int(i >= 10) ^ (2 if i in (7, 10) else 0)]
        for i, m in enumerate(COEF)
    )
    return s[:8] + tag2 + s[10:]


def parent_code_s18():
    parent = [0]
    for row in ROWS_S18:
        muls = [pack18(MUL[m][int(c)] for c in row) for m in range(4)]
        parent = [x ^ y for y in muls for x in parent]
    space = set(parent)
    assert len(space) == len(parent) == 1 << 18
    assert min(map(weight18, parent[1:])) == 8
    assert all(flip18(parent[1 << j]) in space for j in range(18))
    return parent, space


def augment_layer(bases, extra, ds):
    """Select conflict-free oriented extra pairs (a=3 sharing a=2's tag) via ascending conflict degree."""
    ids = {x: i for i, x in enumerate(extra)}
    forb = {x: 0 for x in bases}
    marks = []
    for j, x in enumerate(extra):
        nbrs = [x ^ d for d in ds if (x ^ d) in bases]
        for y in nbrs:
            forb[y] |= 1 << j
        marks.append(nbrs)
    cand = (1 << len(extra)) - 1
    for x in bases:
        cand &= ~(forb[x] & forb[flip18(x)])
    chosen = []
    forced = set()
    rank = []
    conflict = [0] * len(extra)
    for i, x in enumerate(extra):
        if (cand >> i) & 1:
            ban = (1 << i) | (1 << ids[flip18(x)])
            for y in marks[i]:
                ban |= forb[flip18(y)]
            conflict[i] = cand & ban
            rank.append((conflict[i].bit_count(), i))
    for _, j in sorted(rank):
        if not ((cand >> j) & 1):
            continue
        chosen.append(extra[j])
        cand &= ~conflict[j]
        forced.update(marks[j])
    assert all(flip18(y) not in forced for y in forced)
    return chosen, forced


def construct():
    parent, space = parent_code_s18()
    ds = [x for x in parent if mid_a(x) == 1 and ((x >> 18) & 3) != 0 and weight18(x) == 8]
    assert len(ds) == 168

    initial = []
    by = {7: [set(), []], 9: [set(), []]}
    for x in parent:
        k = g_outer(x)
        if k not in TAG:
            continue
        if k != 8 and mid_a(x) >= 2:
            if mid_a(x) == 2:
                by[k][0].add(x)
            else:
                by[k][1].append(x)
        elif x < flip18(x):
            initial.append(x)

    assert Z_SHIFT in space and flip18(Z_SHIFT) == Z_SHIFT and mid_a(Z_SHIFT) == 0
    assert ((Z_SHIFT & GCMASK) ^ ((Z_SHIFT & GCMASK) >> 1)) & ONES18 == ONES18 ^ (5 << 16)

    chosen7, mark7 = augment_layer(by[7][0], by[7][1], ds)
    chosen9 = [x ^ Z_SHIFT for x in chosen7]
    mark9 = {x ^ Z_SHIFT for x in mark7}
    assert len(chosen7) == len(chosen9) == 367

    forced = mark7 | mark9
    extras = chosen7 + chosen9
    for k in (7, 9):
        initial.extend(x for x in by[k][0] if x < flip18(x))

    assert Counter((g_outer(x), mid_a(x)) for x in initial) == {
        (k, l): (6648 if k == 8 else 5720)
        for k in TAG
        for l in range(4 if k == 8 else 3)
    }
    assert len(initial) == 60912

    derived = [flip18(x) if x in forced else x for x in initial] + extras
    reps = []
    for x in derived:
        t = TAG[g_outer(x)][mid_a(x)]
        w = encode18(x, t)
        assert encode18(flip18(x), rc(t)) == rc(w)
        reps.append(w)
    assert len(reps) == 61646
    reps.sort()
    extra_counts = {7: len(chosen7), 9: len(chosen9)}
    return reps, extra_counts


def verify_emitted_code(reps):
    assert hamming("ACGT", "ACGT") == 0 and hamming("ACGT", "TGCA") == 4
    assert rc("AACGTT") == "AACGTT" and rc("ACG") == "CGT"

    m = len(reps)
    assert m == 61646
    mates = [rc(w) for w in reps]
    assert all(rc(mw) == w for w, mw in zip(reps, mates, strict=True))
    words = reps + mates
    assert len(words) == len(set(words)) == 2 * m == 123292
    letter_set = set(LETTERS)
    for w in words:
        assert len(w) == N and set(w) <= letter_set
        assert sum(ch in "CG" for ch in w) == W

    self_dist = Counter(hamming(w, mw) for w, mw in zip(reps, mates, strict=True))
    assert min(self_dist) == 8 >= D
    assert self_dist == {8: 2144, 10: 6326, 12: 14720, 14: 23616, 16: 6016, 18: 8824}
    assert any(hamming(reps[0], w) == D for w in reps[1:500])

    # Exhaustive pairwise distance >= 7 check across all C(123292, 2) = 7,600,396,986
    # unordered pairs of C U rc(C) directly on the emitted ASCII strings.
    # Distance >= 7 iff carry >= 8 (`far`) OR (one & two & four) == 1 (exact 7).
    assert D == 7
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
        ok = far | (one & two & four)
        assert ok == prefix
        pairs += ok.bit_count()
        prefix |= bit
    assert pairs == comb(2 * m, 2) == 7600396986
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
    assert gc_ub == 3542984
    gcrc_ub = gc_ub // 2
    assert gcrc_ub == 1771492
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
    reps, extra_counts = construct()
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
            "base_size": 60912,
            "extra_counts": extra_counts,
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

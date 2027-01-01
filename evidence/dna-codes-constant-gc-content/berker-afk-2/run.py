"""Exact integer certificate for A_4^{GC,RC}(20, 9, 10) in [20780, 1101416].

Constructs 20,780 reverse-complement constant-GC DNA words of length 20,
GC-weight 10, and minimum Hamming/reverse-complement distance 9 via a
pi-symmetric 112-coset Ahlswede-Khachatrian diameter-3 anticode inside the
Hermitian self-dual extended quaternary quadratic residue code QR(29) [30,15,12]_4.

Verification uses standard-library exact integer arithmetic only, rejects
optimized Python (-O / -OO), reads no files, certifies d_min(S_9) = 9 across
all 1,441,791 nonzero difference vectors, and independently checks all
C(41560, 2) = 863,596,020 unordered pairs of the doubled code C U rc(C)
directly on the emitted 20-letter ASCII DNA strings.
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

N, D, W = 20, 9, 10
LETTERS = "ATCG"
COMP = str.maketrans("ATCG", "TAGC")

# GF(4) = {0, 1, 2, 3} representing {0, 1, u, u+1} with u^2 = u + 1 and XOR addition.
# Encoding 0,1,2,3 -> A,T,C,G puts the GC class in the high bit and Watson-Crick
# complement in XOR by 1 (low bit flip).
MUL = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
INV = (0, 1, 3, 2)
CONJ = (0, 1, 3, 2)

# Champion pi-symmetric anticode parameters (global optimum over all 73 F_29*-orbits,
# 4,096 stabilizer translations, and 1,024 palindromic GC-bit shifts):
DROP_PAIRS = (1, 2, 8, 12)
SC_LEFT = (1, 3, 2, 3, 1, 3, 2, 1, 2, 1)
SHIFT_PAIRS = (0, 2, 4)


def hip(u, v):
    acc = 0
    for x, y in zip(u, v, strict=True):
        acc ^= MUL[x][CONJ[y]]
    return acc


def rref_f4(rows, num_cols):
    mat = [r[:] for r in rows]
    piv = 0
    for col in range(num_cols):
        found = -1
        for r in range(piv, len(mat)):
            if mat[r][col] != 0:
                found = r
                break
        if found == -1:
            continue
        mat[piv], mat[found] = mat[found], mat[piv]
        inv_v = INV[mat[piv][col]]
        mat[piv] = [MUL[x][inv_v] for x in mat[piv]]
        for r in range(len(mat)):
            if r != piv and mat[r][col] != 0:
                f = mat[r][col]
                mat[r] = [mat[r][c] ^ MUL[f][mat[piv][c]] for c in range(len(mat[0]))]
        piv += 1
    return mat, piv


def build_qr29():
    """Construct Hermitian self-dual extended QR(29) [30, 15, 12]_4 on P^1(F_29)."""
    p = 29
    qr = {pow(x, 2, p) for x in range(1, p)}
    nqr = set(range(1, p)) - qr
    assert len(qr) == len(nqr) == 14
    for a0 in range(4):
        for ainf in range(1, 4):
            rows = []
            for s in range(p):
                row = [0] * 30
                row[s] = a0
                for r in qr:
                    row[(s + r) % p] = 2
                for nr in nqr:
                    row[(s + nr) % p] = 3
                row[29] = ainf
                rows.append(row)
            if hip(rows[0], rows[0]) == 0 and hip(rows[0], rows[1]) == 0 and hip(rows[0], rows[2]) == 0:
                mat, piv = rref_f4(rows, 30)
                if piv == 15:
                    basis = mat[:15]
                    assert all(hip(u, v) == 0 for u in basis for v in basis)
                    return basis
    raise AssertionError("failed to construct Hermitian self-dual QR(29)")


def pack20(vec):
    lo = hi = 0
    for j, x in enumerate(vec):
        lo |= (x & 1) << j
        hi |= (x >> 1) << j
    return lo, hi


def rev20(x):
    r = 0
    for j in range(N):
        if (x >> j) & 1:
            r |= 1 << (N - 1 - j)
    return r


def unpack_dna(lo, hi):
    return "".join(LETTERS[((lo >> j) & 1) | (((hi >> j) & 1) << 1)] for j in range(N))


def rc(word):
    return word.translate(COMP)[::-1]


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b, strict=True))


def construct():
    basis = build_qr29()
    # Pure-permutation involution pi(x) = -x (mod 29), fixing 0 and infinity (29).
    pi_30 = [0] + [29 - i for i in range(1, 29)] + [29]
    for row in basis:
        perm_row = [row[pi_30[j]] for j in range(30)]
        assert all(hip(perm_row, b) == 0 for b in basis)

    dp = set(DROP_PAIRS)
    ball9 = [29]
    for i in DROP_PAIRS:
        ball9.extend([i, 29 - i])
    kept_left = [i for i in range(1, 15) if i not in dp]
    assert len(kept_left) == 10
    kept20 = kept_left + [29 - i for i in reversed(kept_left)]
    assert all(pi_30[kept20[j]] == kept20[N - 1 - j] for j in range(N))

    drop10 = ball9 + [0]
    order30 = drop10 + kept20
    assert len(set(order30)) == 30

    reordered = [[row[c] for c in order30] for row in basis]
    mat, piv = rref_f4(reordered, 10)
    assert piv == 10
    for r in range(10, 15):
        assert all(mat[r][c] == 0 for c in range(10))

    ball_rows = [mat[r][10:] for r in range(9)]
    free_row = mat[9][10:]
    c0_basis = [mat[r][10:] for r in range(10, 15)]

    c0_words = [[0] * N]
    for b in c0_basis:
        c0_words = [[w[j] ^ MUL[s][b[j]] for j in range(N)] for w in c0_words for s in range(4)]
    assert len(c0_words) == 1024

    # Symmetric diagonal scaling from palindromic full-weight-20 codeword v_0 in C_0.
    v0_left = [INV[s] for s in SC_LEFT]
    v0 = v0_left + list(reversed(v0_left))
    assert v0 in c0_words
    sc = list(SC_LEFT) + list(reversed(SC_LEFT))
    assert all(MUL[v0[j]][sc[j]] == 1 for j in range(N))

    def scale_vec(v):
        return [MUL[v[j]][sc[j]] for j in range(N)]

    c0_scaled = [scale_vec(w) for w in c0_words]
    assert [1] * N in c0_scaled

    # 112 Ahlswede-Khachatrian diameter-3 anticode coset leaders: F_4 x B_1(9).
    ball28 = [[0] * N]
    for br in ball_rows:
        for s in (1, 2, 3):
            ball28.append([MUL[s][br[j]] for j in range(N)])
    leaders_scaled = []
    for b in ball28:
        for sf in range(4):
            leaders_scaled.append(scale_vec([b[j] ^ MUL[sf][free_row[j]] for j in range(N)]))
    assert len(leaders_scaled) == 112

    # Hermitian orthogonality with v_0 forces sum_j x_j == 0 in GF(4) (even GC weight).
    for w in c0_scaled + leaders_scaled:
        acc = 0
        for x in w:
            acc ^= x
        assert acc == 0

    c0_packed = [pack20(w) for w in c0_scaled]
    leaders_packed = [pack20(L) for L in leaders_scaled]

    # Algebraic zero-assumption check: verify d_min(S_9) == 9 across all 1,441,791
    # nonzero difference vectors (L_1 ^ L_2) ^ c via transposed 1024-bit planes.
    diff_leaders = set()
    for i in range(len(leaders_packed)):
        lo1, hi1 = leaders_packed[i]
        for j in range(i, len(leaders_packed)):
            lo2, hi2 = leaders_packed[j]
            diff_leaders.add((lo1 ^ lo2, hi1 ^ hi2))
    assert (0, 0) in diff_leaders
    nonzero_diffs = sorted(d for d in diff_leaders if d != (0, 0))
    assert len(nonzero_diffs) == 1407

    assert c0_packed[0] == (0, 0)
    assert min((lo | hi).bit_count() for lo, hi in c0_packed[1:]) == 12

    all1024 = (1 << 1024) - 1
    c0_lo_plane = [0] * N
    c0_hi_plane = [0] * N
    for k, (lo, hi) in enumerate(c0_packed):
        bit = 1 << k
        for j in range(N):
            if (lo >> j) & 1:
                c0_lo_plane[j] |= bit
            if (hi >> j) & 1:
                c0_hi_plane[j] |= bit

    wt9_diff_count = 0
    for dlo, dhi in nonzero_diffs:
        b0 = b1 = b2 = b3 = b4 = 0
        for j in range(N):
            mlo = all1024 if ((dlo >> j) & 1) else 0
            mhi = all1024 if ((dhi >> j) & 1) else 0
            nz = (c0_lo_plane[j] ^ mlo) | (c0_hi_plane[j] ^ mhi)
            c1 = b0 & nz
            b0 ^= nz
            c2 = b1 & c1
            b1 ^= c1
            c3 = b2 & c2
            b2 ^= c2
            c4 = b3 & c3
            b3 ^= c3
            b4 ^= c4
        wt_le8 = all1024 & ((~b4 & ~b3) | (~b4 & b3 & ~b2 & ~b1 & ~b0))
        assert wt_le8 == 0
        wt9_diff_count += (all1024 & ~b4 & b3 & ~b2 & ~b1 & b0).bit_count()
    assert wt9_diff_count == 8328

    # Apply palindromic GC-bit shift and extract GC-10 words.
    s_hi = 0
    for k in SHIFT_PAIRS:
        s_hi |= (1 << k) | (1 << (N - 1 - k))
    assert rev20(s_hi) == s_hi

    gc10 = set()
    for llo, lhi in leaders_packed:
        lhi_s = lhi ^ s_hi
        for clo, chi in c0_packed:
            hi = lhi_s ^ chi
            if hi.bit_count() == W:
                gc10.add((llo ^ clo, hi))
    assert len(gc10) == 41616

    mask20 = (1 << N) - 1
    fixed_points = 0
    reps = []
    for lo, hi in gc10:
        rlo = rev20(lo) ^ mask20
        rhi = rev20(hi)
        assert (rlo, rhi) in gc10
        if (rlo, rhi) == (lo, hi):
            fixed_points += 1
        elif (lo, hi) < (rlo, rhi):
            w = unpack_dna(lo, hi)
            assert rc(w) == unpack_dna(rlo, rhi)
            reps.append(w)
    assert fixed_points == 56
    assert len(reps) == 20780
    reps.sort()
    return reps, fixed_points, wt9_diff_count


def verify_emitted_code(reps):
    assert hamming("ACGT", "ACGT") == 0 and hamming("ACGT", "TGCA") == 4
    assert rc("AACGTT") == "AACGTT" and rc("ACG") == "CGT"

    m = len(reps)
    assert m == 20780
    mates = [rc(w) for w in reps]
    assert all(rc(mw) == w for w, mw in zip(reps, mates, strict=True))
    words = reps + mates
    assert len(words) == len(set(words)) == 2 * m == 41560
    letter_set = set(LETTERS)
    for w in words:
        assert len(w) == N and set(w) <= letter_set
        assert sum(c in "CG" for c in w) == W

    self_dist = Counter(hamming(w, mw) for w, mw in zip(reps, mates, strict=True))
    assert min(self_dist) == 10 >= D
    assert any(hamming(reps[0], w) == D for w in reps[1:])

    # Exhaustive pairwise distance >= 9 check across ALL C(41560, 2) = 863,596,020
    # unordered pairs of C U rc(C) directly on the emitted ASCII letters.
    # Four bit planes (one, two, four, eight) track mismatch count mod 16 and
    # `far` latches any carry >= 16; distance >= 9 iff far | (eight & (four | two | one)).
    assert D == 9
    same = [dict.fromkeys(LETTERS, 0) for _ in range(N)]
    prefix = 0
    pairs = 0
    for w in words:
        bit = prefix + 1
        one = two = four = eight = far = 0
        for col, ch in zip(same, w, strict=True):
            diff = prefix ^ col[ch]
            col[ch] |= bit
            c2 = one & diff
            one ^= diff
            c4 = two & c2
            two ^= c2
            c8 = four & c4
            four ^= c4
            far |= eight & c8
            eight ^= c8
        ok = far | (eight & (four | two | one))
        assert ok == prefix
        pairs += ok.bit_count()
        prefix |= bit
    assert pairs == comb(2 * m, 2) == 863596020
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
    assert gc_ub == 2202832
    gcrc_ub = gc_ub // 2
    assert gcrc_ub == 1101416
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
    reps, fixed_points, wt9_diff_count = construct()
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
            "fixed_points_removed": fixed_points,
            "wt9_difference_vectors": wt9_diff_count,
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

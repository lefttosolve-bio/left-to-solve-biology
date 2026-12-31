"""Certified bounds 41,896 <= A_4^{GC}(20, 9, 10) <= 1,194,316 for ordinary constant-GC DNA codes.

Pure Python 3.12 stdlib exact integer arithmetic (zero floating-point operations).
- Lower bound (41,896): exact weight-10 GC slice of a nonlinear 112-coset diameter-3
  ball inside the extended quadratic-residue code QR(29) [30, 15, 12]_4 over GF(4).
  Deleting the five J-pairs E union J(E) = {0, 29, 1, 2, 3, 20, 8, 22, 9, 26} under
  J(x) = 2/x (mod 29, 0 <-> inf), allowing all 112 patterns of the Ahlswede-Khachatrian
  maximum diameter-3 set S_9 = F_4 x B_1(9) on the 10 deleted coordinates yields
  112 * 1,024 = 114,688 codewords of minimum Hamming distance 9. Scaling the 20 kept
  coordinates by the Hermitian conjugate of a full-weight-20 base codeword forces even
  GC parity on all 15 rows and Watson-Crick self-complementarity (K_1), and shifting by
  G_SHIFT = 0x3CC00 concentrates 41,896 words (36.53%, 2.07x uniform) at exact GC weight 10.
  All 1,407 nonzero difference cosets in S_9 - S_9 (1,440,768 words, certifying all
  6,576,611,328 pairs of the 112-coset ball with zero assumptions) and all 41,896
  emitted literal 20-character ASCII DNA strings are directly verified.
- Upper bound (1,194,316): exact pure-integer association-scheme PSD (145 terms) +
  occupancy (3 cells) dual refutation of m = 1,194,317 (sharpening raw Delsarte LP
  1,198,586 by -4,270 words).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

N = 20
D = 9
W = 10
EXPECTED_LOWER = 41896
EXPECTED_UPPER = 1194316
M_EXCL = EXPECTED_UPPER + 1

# GF(4) = {0, 1, 2 (omega), 3 (omega^2)} with omega^2 + omega + 1 = 0 (addition = XOR)
MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
INV4 = (0, 1, 3, 2)
CONJ4 = (0, 1, 3, 2)

# Column order on P^1(F_29) = {0..28, 29=inf}:
# First 10 deleted (5 J-pairs for J(x)=2/x mod 29), last 20 kept (10 J-pairs)
COL_ORDER = (
    0, 29, 1, 2, 3, 20, 8, 22, 9, 26,
    4, 15, 5, 12, 6, 10, 7, 21, 11, 16, 13, 18, 14, 25, 17, 24, 19, 23, 27, 28,
)
# Conjugate-paired coordinate scaling (Hermitian conjugate of a weight-20 codeword in C_0)
MULTS = (2, 3, 3, 2, 1, 1, 1, 1, 2, 3, 3, 2, 2, 3, 3, 2, 2, 3, 2, 3)
FREE_COORD = 0
G_SHIFT = 0x3CC00

ALPHABET = ("A", "T", "C", "G")
WC_TRANS = str.maketrans("ATCG", "TAGC")

# Exact pure-integer association-scheme PSD dual weights (a, b) -> (c_{a,b,ell}, ...)
DUAL = {
    (0, 0): (0, 0, 16550042732157000, 1342082067196418, 67470436282651, 2671368598788, 90218438835, 2660204363, 51477059, 0, 0),
    (1, 0): (3970682742450249880, 942377038746066150, 82298219684943452, 4551294820687357, 192586017076376, 6882947156716, 226462077095, 8746388641, 841421402, 280764653),
    (1, 1): (7401869360057476130, 918024787602354958, 59498824660534640, 2698583918768490, 95356465293501, 2677475665913, 52416656932, 111492951, 33855327, 63821994),
    (2, 0): (7546474976257032752, 1240755438536511914, 93031590002268055, 4564936509189201, 166437840186413, 4581924389033, 80207085627, 0, 23300865),
    (2, 1): (18606668166518487134, 2043922367648312194, 118463658677048423, 4732494019772207, 138367948998045, 2587132246175, 0, 0, 789214669),
    (2, 2): (9982005660278573238, 955701476445757722, 47272069040825581, 1514849608758884, 28795990920814, 0, 0, 4500001368, 0),
    (3, 0): (8114430925302830637, 1281432676324074216, 90564949895508268, 3970881346257561, 112930761506718, 1526462555179, 1762426781, 0),
    (3, 1): (17432914658440130482, 1773146056634967344, 92081128923696691, 3031341757210095, 56131314378782, 0, 43148729315, 0),
    (3, 2): (16637666106447537946, 1394415404247681781, 56142297502604622, 1179888143232627, 0, 0, 184505819462, 0),
    (3, 3): (5843007716033795273, 385691698137085583, 9649239238524552, 0, 0, 1423607677719, 199794724447, 0),
    (4, 0): (5299223614204193987, 984644301534457081, 65474626581559448, 2054570968506252, 6223991235516, 0, 0),
    (4, 1): (13171474789726153514, 1235471523062561043, 54242725464683832, 1143447695385326, 0, 2020266327431, 0),
    (4, 2): (10748532573053240904, 732114109123694120, 19045984109798124, 0, 0, 2958739088385, 0),
    (4, 3): (6061096443465093000, 249427837179582682, 0, 0, 22517790856476, 0, 0),
    (4, 4): (1015625206740863679, 0, 0, 246853348860696, 0, 0, 4897883905966),
    (5, 0): (2736347199676647609, 760665296374279797, 40700713024206119, 0, 0, 0),
    (5, 1): (8026608860096225161, 692637624082878696, 21667261492779156, 0, 43224107282184, 0),
    (5, 2): (5175497427646965290, 225062307089423987, 0, 0, 31323628444179, 0),
    (5, 3): (2052365350636259437, 0, 0, 570101486286084, 0, 0),
    (5, 4): (590679852636411753, 0, 3246588837767679, 0, 0, 131202457481537),
    (5, 5): (0, 144971, 0, 0, 0, 0),
    (6, 0): (0, 534883959100261981, 6119218656561969, 0, 0),
    (6, 1): (2124460181812534387, 224256932577682832, 0, 0, 0),
    (6, 2): (528244234931871468, 0, 1776588795245286, 0, 0),
    (6, 3): (0, 0, 5863255545318780, 0, 0),
    (6, 4): (0, 23807009882267348, 0, 0, 0),
    (6, 5): (284928350731722062, 0, 0, 4288997698775273, 0),
    (6, 6): (389478192697053055, 0, 0, 4790399898897434, 0),
    (7, 0): (2889272233533540429, 1071390233232525143, 114624569277012233, 0),
    (7, 1): (0, 272909824842356779, 0, 0),
    (7, 2): (395996945013488601, 251317116151414182, 0, 0),
    (7, 4): (1560168724798218078, 0, 0, 0),
    (7, 5): (66184811865106776, 0, 62131698233930945, 0),
    (7, 7): (486758536933830873, 0, 0, 108477646026371576),
    (8, 0): (4496658603115264219, 3099051717599145937, 0),
    (8, 1): (1898506612480085010, 0, 0),
    (8, 3): (2601552519946503087, 0, 0),
    (8, 6): (7949166167871799386, 0, 0),
    (8, 7): (5973033253149554407, 0, 0),
    (8, 8): (11387991624913589702, 0, 0),
    (9, 0): (0, 29552533984306937996),
    (9, 1): (5072881413029567652, 0),
    (9, 8): (75625106189077162872, 0),
    (9, 9): (24625882826859163368, 0),
    (10, 0): (92419582165253202123,),
    (10, 1): (150196989849560270854,),
    (10, 9): (2211719248563753503152,),
    (10, 10): (577848633277052824382,),
}

# Exact pure-integer occupancy cell dual weights (a, b, c, d) -> weight
CELLS = {
    (6, 2, 0, 0): 137223404792310069149,
    (7, 1, 0, 0): 25020373450729109107,
    (8, 0, 0, 0): 3597760996671858640241,
}


def build_scaled_qr29_rows() -> list[list[int]]:
    # Verify GF(4) axioms directly
    for x in range(4):
        assert MUL4[0][x] == 0 and MUL4[x][0] == 0
        assert MUL4[1][x] == x and MUL4[x][1] == x
        if x:
            assert MUL4[x][INV4[x]] == 1 and CONJ4[x] == MUL4[x][x]
        for y in range(4):
            assert MUL4[x][y] == MUL4[y][x]
            for z in range(4):
                assert MUL4[x][y ^ z] == (MUL4[x][y] ^ MUL4[x][z])
                assert MUL4[MUL4[x][y]][z] == MUL4[x][MUL4[y][z]]
    assert (MUL4[2][2] ^ 2 ^ 1) == 0

    # Construct extended QR(29) [30, 15, 12]_4 directly over GF(4)
    is_qr = {(x * x) % 29 for x in range(1, 29)}
    assert len(is_qr) == 14
    raw_rows = []
    for i in range(29):
        row = [0] * 30
        row[i] = 2
        row[29] = 2
        for j in range(29):
            if j != i and ((j - i) % 29) in is_qr:
                row[j] = 1
        raw_rows.append(row)

    # Permute columns by COL_ORDER and compute RREF
    assert len(COL_ORDER) == 30 and len(set(COL_ORDER)) == 30
    mat = [[r[c] for c in COL_ORDER] for r in raw_rows]
    basis = []
    piv_cols = []
    for row in mat:
        for b, p in zip(basis, piv_cols):
            fac = row[p]
            if fac:
                for j in range(p, 30):
                    row[j] ^= MUL4[fac][b[j]]
        p = next((j for j in range(30) if row[j]), -1)
        if p != -1:
            inv = INV4[row[p]]
            row = [MUL4[x][inv] for x in row]
            for b in basis:
                fac = b[p]
                if fac:
                    for j in range(p, 30):
                        b[j] ^= MUL4[fac][row[j]]
            basis.append(row)
            piv_cols.append(p)

    assert len(basis) == 15
    # Verify Hermitian self-duality on the full length-30 code
    for a in range(15):
        for b in range(15):
            acc = 0
            for j in range(30):
                acc ^= MUL4[basis[a][j]][CONJ4[basis[b][j]]]
            assert acc == 0

    # Sort rows by pivot column and confirm first 10 pivots are columns 0..9
    paired = sorted(zip(piv_cols, basis))
    piv_cols = [p for p, _ in paired]
    basis = [r for _, r in paired]
    assert piv_cols[:10] == list(range(10))

    # Apply coordinatewise scaling MULTS (bijective Hamming isometry on GF(4)^20)
    assert len(MULTS) == N and all(m in (1, 2, 3) for m in MULTS)
    scaled = [[MUL4[MULTS[j]][row[10 + j]] for j in range(N)] for row in basis]
    return scaled


def build_and_verify_lower_bound() -> tuple[list[str], list[str], dict[str, int | str]]:
    scaled = build_scaled_qr29_rows()
    scaled_strs = ["".join(str(x) for x in row) for row in scaled]

    # Convert each of the 15 rows and its 4 GF(4) multiples into 20-bit (hi, lo) masks
    rh = [[0] * 4 for _ in range(15)]
    rl = [[0] * 4 for _ in range(15)]
    for i in range(15):
        for s in range(4):
            h = 0
            lo = 0
            for j in range(N):
                v = MUL4[s][scaled[i][j]]
                if v & 2:
                    h |= 1 << j
                if v & 1:
                    lo |= 1 << j
            rh[i][s] = h
            rl[i][s] = lo
            # Verify even GC weight on every generator row and multiple
            assert (h.bit_count() & 1) == 0

    # Build the 1,024-word GF(4)-linear base code C_0 = span(rows 10..14)
    gh = []
    gl = []
    for i in range(10, 15):
        gh.append(rh[i][1])
        gl.append(rl[i][1])
        gh.append(rh[i][2])
        gl.append(rl[i][2])
    bh = [0] * 1024
    bl = [0] * 1024
    for m in range(1, 1024):
        lsb = m & -m
        bit = lsb.bit_length() - 1
        prev = m ^ lsb
        bh[m] = bh[prev] ^ gh[bit]
        bl[m] = bl[prev] ^ gl[bit]

    # Directly verify C_0 has minimum nonzero weight 12 >= 9 and contains K_1 = (0, 0xFFFFF)
    min_c0_wt = N
    has_k1 = False
    for m in range(1, 1024):
        wt = (bh[m] | bl[m]).bit_count()
        if wt < min_c0_wt:
            min_c0_wt = wt
        if bh[m] == 0 and bl[m] == (1 << N) - 1:
            has_k1 = True
    assert min_c0_wt == 12 and min_c0_wt >= D
    assert has_k1

    # Construct the 112-pattern Ahlswede-Khachatrian diameter-3 set S_9 = F_4 x B_1(9)
    pats = []
    for sf in range(4):
        p0 = sf << (2 * FREE_COORD)
        pats.append(p0)
        for c in range(10):
            if c == FREE_COORD:
                continue
            for s in (1, 2, 3):
                pats.append(p0 | (s << (2 * c)))
    assert len(pats) == 112 and len(set(pats)) == 112

    # Explicitly compute ALL distinct nonzero differences u = p1 ^ p2 in S_9 - S_9
    diff_pats = {p1 ^ p2 for p1 in pats for p2 in pats if p1 != p2}
    assert len(diff_pats) == 1407

    def pat_vec(pat: int) -> tuple[int, int]:
        uh = 0
        ul = 0
        for c in range(10):
            s = (pat >> (2 * c)) & 3
            if s:
                uh ^= rh[c][s]
                ul ^= rl[c][s]
        return uh, ul

    # Bit-parallel 1024-bit column packing of C_0 for exact zero-assumption verification
    # of EVERY ONE of the 1,407 nonzero difference cosets (1,440,768 words -> all 6.57B pairs!)
    all_1024 = (1 << 1024) - 1
    bh_col = [0] * N
    bl_col = [0] * N
    for m in range(1024):
        hm = bh[m]
        lm = bl[m]
        bit_m = 1 << m
        for j in range(N):
            if (hm >> j) & 1:
                bh_col[j] |= bit_m
            if (lm >> j) & 1:
                bl_col[j] |= bit_m

    for u in diff_pats:
        uh, ul = pat_vec(u)
        b0 = b1 = b2 = b3 = b4 = 0
        for j in range(N):
            ch = (bh_col[j] ^ all_1024) if ((uh >> j) & 1) else bh_col[j]
            cl = (bl_col[j] ^ all_1024) if ((ul >> j) & 1) else bl_col[j]
            x = ch | cl
            c0 = b0 & x
            b0 ^= x
            c1 = b1 & c0
            b1 ^= c0
            c2 = b2 & c1
            b2 ^= c1
            c3 = b3 & c2
            b3 ^= c2
            b4 ^= c3
        # Weight >= 9 iff bit4 == 1 (16..20) OR (bit3 == 1 (8..15) AND (b2|b1|b0) != 0)
        ge9 = b4 | (b3 & (b2 | b1 | b0))
        assert ge9 == all_1024

    # Materialize ALL 41,896 weight-10 literal 20-char ASCII DNA strings
    # Shift by G_SHIFT (XOR symbol with 2 on bits of G_SHIFT -> exact coordinatewise bijection!)
    assert (G_SHIFT.bit_count() & 1) == 0
    # Precompute 10-bit chunk -> 5-char ASCII lookup table (size 1024) for fast exact encoding
    chunk_lut = [
        "".join(ALPHABET[(((g5 >> k) & 1) << 1) | ((t5 >> k) & 1)] for k in range(5))
        for g5 in range(32)
        for t5 in range(32)
    ]

    words_raw = []
    coset_counts = []
    for p in pats:
        lh, ll = pat_vec(p)
        lh_s = lh ^ G_SHIFT
        cnt = 0
        for m in range(1024):
            g = lh_s ^ bh[m]
            if g.bit_count() == W:
                t = ll ^ bl[m]
                w = (
                    chunk_lut[((g & 31) << 5) | (t & 31)]
                    + chunk_lut[(((g >> 5) & 31) << 5) | ((t >> 5) & 31)]
                    + chunk_lut[(((g >> 10) & 31) << 5) | ((t >> 10) & 31)]
                    + chunk_lut[(((g >> 15) & 31) << 5) | ((t >> 15) & 31)]
                )
                words_raw.append(w)
                cnt += 1
        coset_counts.append(cnt)

    assert sum(coset_counts) == EXPECTED_LOWER
    words = sorted(words_raw)
    assert len(words) == EXPECTED_LOWER
    word_set = set(words)
    assert len(word_set) == EXPECTED_LOWER

    # Explicitly verify length 20, alphabet {A, C, G, T}, exact GC weight 10, and WC closure
    for w in words:
        assert isinstance(w, str) and len(w) == N
        c_gc = w.count("C") + w.count("G")
        c_at = w.count("A") + w.count("T")
        assert c_gc == W and c_at == N - W
        assert w.translate(WC_TRANS) in word_set

    # Verify an explicit attaining d = 9 witness pair inside the materialized word list
    wit_a = "CAAAAAACCCGATGTCCGGA"
    wit_b = "CAAGAGAGCTGCTATTAGGC"
    assert wit_a in word_set and wit_b in word_set
    assert sum(1 for ca, cb in zip(wit_a, wit_b) if ca != cb) == D

    words_concat = "".join(words)
    assert len(words_concat) == EXPECTED_LOWER * N
    words_sha256 = hashlib.sha256(words_concat.encode("ascii")).hexdigest()

    meta = {
        "n_cosets": len(pats),
        "total_ball_words": len(pats) * 1024,
        "n_diff_cosets_checked": len(diff_pats),
        "base_c0_min_weight": min_c0_wt,
        "wc_self_complementary": True,
        "min_coset_wt10": min(coset_counts),
        "max_coset_wt10": max(coset_counts),
        "d9_witness_pair": [wit_a, wit_b],
        "words_concat_sha256": words_sha256,
    }
    return words, scaled_strs, meta


@cache
def kraw(n: int, a: int, j: int) -> int:
    return sum(
        (-1 if i & 1 else 1) * comb(j, i) * comb(n - j, a - i)
        for i in range(a + 1)
    )


@cache
def contrast(a: int, b: int, ell: int, r: int) -> int:
    return sum(
        (-1 if i & 1 else 1)
        * comb(ell, i)
        * perm(W - r - a, ell - i)
        * perm(N - W - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = N - W - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast(a, b, ell, r)


def cell_kernel(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    u = W - r
    v = N - W - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def cell_collisions(a: int, b: int, c: int, d: int, m: int) -> int:
    num_cells = (
        comb(N, a)
        * comb(N - a, b)
        * comb(N - a - b, c)
        * comb(N - a - b - c, d)
        * (1 << (a + b))
    )
    hits = m * comb(W, a) * comb(N - W, b) * comb(W - a, c) * comb(N - W - b, d)
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound() -> dict[str, int]:
    assert W == N - W
    psd_terms = []
    for (a, b), row in DUAL.items():
        assert 0 <= b <= a <= W
        assert len(row) == min(W - a, N - W - b) + 1
        for ell, coeff in enumerate(row):
            assert isinstance(coeff, int) and coeff >= 0
            if coeff > 0:
                assert not (a == 0 and b == 0 and ell == 0)
                psd_terms.append((a, b, ell, coeff))

    cell_terms = []
    for (a, b, c, d), coeff in CELLS.items():
        assert 0 <= a <= W and 0 <= b <= N - W
        assert 0 <= c <= W - a and 0 <= d <= N - W - b
        assert (a, b, c, d) != (0, 0, 0, 0)
        assert isinstance(coeff, int) and coeff > 0
        cell_terms.append((a, b, c, d, coeff))

    @cache
    def score_sym(r: int, lo: int, hi: int) -> int:
        total = 0
        for a, b, ell, coeff in psd_terms:
            total += coeff * (
                psd_kernel(a, b, ell, r, lo, hi) + psd_kernel(a, b, ell, r, hi, lo)
            )
        for a, b, c, d, coeff in cell_terms:
            total += coeff * (
                cell_kernel(a, b, c, d, r, lo, hi) + cell_kernel(a, b, c, d, r, hi, lo)
            )
        return total

    diag = score_sym(0, 0, 0)
    assert diag > 0

    off_vals = []
    for r in range(W + 1):
        for j in range(W - r + 1):
            for t in range(N - W - r + 1):
                if 2 * r + j + t >= D:
                    lo, hi = (j, t) if j <= t else (t, j)
                    off_vals.append(score_sym(r, lo, hi))

    assert len(off_vals) == 411
    max_off = max(off_vals)
    cap = M_EXCL * diag + M_EXCL * (M_EXCL - 1) * max_off
    floor = 2 * sum(
        coeff * cell_collisions(a, b, c, d, M_EXCL)
        for a, b, c, d, coeff in cell_terms
    )
    diff = floor - cap
    assert diff > 0

    return {
        "m_excluded": M_EXCL,
        "upper_bound": EXPECTED_UPPER,
        "raw_delsarte_lp_ub": 1198586,
        "n_psd_terms": len(psd_terms),
        "n_cell_terms": len(cell_terms),
        "n_distance_classes": len(off_vals),
        "diag": diag,
        "max_off": max_off,
        "floor": floor,
        "cap": cap,
        "floor_minus_cap": diff,
    }


def main() -> None:
    words, scaled_strs, lb_meta = build_and_verify_lower_bound()
    ub_cert = verify_upper_bound()
    payload = {
        "problem": "dna-codes-constant-gc-content",
        "variant": "ordinary-gc",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": len(words),
        "upper_bound": ub_cert["upper_bound"],
        "min_distance": D,
        "construction": {
            "family": "qr29-112-coset-diameter-3-ball",
            "col_order": list(COL_ORDER),
            "mults": list(MULTS),
            "free_coord": FREE_COORD,
            "gc_shift_mask": f"0x{G_SHIFT:05x}",
            "scaled_rows": scaled_strs,
        },
        "lower_bound_verification": lb_meta,
        "upper_bound_certificate": ub_cert,
        "words_concat": "".join(words),
    }
    print(json.dumps(payload, separators=(",", ":")))
    print(json.dumps({"interval": [str(len(words)), str(ub_cert["upper_bound"])]}))


if __name__ == "__main__":
    main()

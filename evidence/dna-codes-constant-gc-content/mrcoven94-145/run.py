"""Certified interval for A_4^(GC)(20, 12, 10) in pure Python 3.12 exact integer arithmetic.

Proves:
    792 <= A_4^(GC)(20, 12, 10) <= 9,083

- Lower bound (792): exact weight-10 constant-GC slice of the single coset
  (e_16 + e_18) + C_4 of a new Hermitian self-orthogonal [20, 5, 12]_4 linear code C_4
  over GF(4) (not obtainable from shortening the extended quadratic-residue code QR(29)).
  The parent code C_4 has 18 distinct projective columns in PG(4, 4) with two identical
  column pairs (16, 17) and (18, 19), exact weight enumerator
  A_0 = 1, A_12 = 222, A_14 = 240, A_16 = 399, A_18 = 144, A_20 = 18,
  and binary GC-coordinate projection exactly equal to the 10-dimensional binary code
  Ham[8, 4, 4]_2 x Ham[8, 4, 4]_2 x A^2 (where A = {00, 11}). Shifting the GC bits on
  coordinates 16 and 18 fixes GC weight 1 in each of the two tail pairs and yields
  (14 * 14 + 1 + 1) * 4 = 198 * 4 = 792 distinct 20-nt DNA words of exact GC weight 10
  and minimum pairwise Hamming distance 12 — attaining the global maximum coset slice
  over Ham[8, 4, 4]_2 x Ham[8, 4, 4]_2 x A^2 (77.34375% of all 1,024 parent words).
  This beats Gaborit-King (2010) / SAMP (2011) (520) by +272 words (+52.3077%),
  doubled Gaborit-King / Aboluion-Smith-Perkins (2012) / Limbachiya-Rao-Gupta (2016) RC
  (2 * 179 = 358) by +434 words (+121.2291%), and doubled open RC PR #740
  (2 * 382 = 764) by +28 words (+3.6649%). Every one of the C(792, 2) = 313,236
  unordered pairs is directly verified character-by-character on the literal ASCII
  strings, and all 792 sorted strings are emitted verbatim in stdout.

- Upper bound (9,083): exact pure-integer association-scheme PSD (31 symmetrized /
  57 unsymmetrized terms) + occupancy (2 symmetrized / 4 unsymmetrized cells:
  (4, 1, 0, 0), (1, 4, 0, 0), (5, 0, 0, 0), (0, 5, 0, 0)) dual refutation of m = 9,084
  on S(20, 10) over all 305 unsymmetrized (r, j, t) triples with 2r + j + t >= 12,
  sharpening the raw S(20, 10) Delsarte LP (9,158) by -75 words, 1-step GC Johnson
  lifting from S(19, 9) (4 * 2,279 = 9,116) by -33 words, and 2-step GC Johnson
  lifting via S(18, 9) (9,104) by -21 words.
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import hashlib
import json
from math import comb, perm

# Primary table cell parameters
N = 20
D = 12
W = 10
EXPECTED_LOWER = 792
EXPECTED_UPPER = 9083
M_EXCL = EXPECTED_UPPER + 1

# Five GF(4) generator rows of the Hermitian self-orthogonal [20, 5, 12]_4 parent code C_4.
# GF(4) = {0, 1, w, w^2} with w^2 + w + 1 = 0 encoded as digits 0=0, 1=1, 2=w, 3=w+1.
# For each digit d = g + 2*t (g = d & 1, t = d >> 1), the GC bit is g and letter is:
#   0 -> 'A' (g=0, t=0), 2 -> 'T' (g=0, t=1), 1 -> 'C' (g=1, t=0), 3 -> 'G' (g=1, t=1).
G4_ROWS = (
    "20023113002200220022",
    "02310231022002202222",
    "03212103002222002200",
    "11111111200202200000",
    "02022020220011332222",
)
# Coset shift vector e_16 + e_18 in GF(4)^20 (flips GC bit at coordinates 16 and 18)
SHIFT_COORDS = (16, 18)
SHIFT_MASK = (1 << 16) | (1 << 18)

DIGIT_TO_BASE = ("A", "C", "T", "G")
VALID_CHARS = frozenset("ACGT")
GC_CHARS = frozenset("CG")
COMP_TABLE = str.maketrans("ACGT", "TGCA")

MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)
CONJ4 = (0, 1, 3, 2)
INV4 = (0, 1, 3, 2)

# Basis of extended binary Hamming code Ham[8, 4, 4]_2
HAM844_BASIS = (0b11110000, 0b11001100, 0b10101010, 0b11111111)

# Symmetrized (a >= b) pure-integer PSD dual weights (a, b, ell, coeff) on S(20, 10) at d = 12
PSD_SYM = (
    (0, 0, 2, 3415587907940),
    (0, 0, 3, 151324647679),
    (0, 0, 4, 3258821611),
    (0, 0, 5, 42181615),
    (1, 0, 0, 274918420721199),
    (1, 0, 1, 73463334088884),
    (1, 0, 2, 3865269573078),
    (1, 0, 3, 93675257777),
    (1, 0, 4, 1265448463),
    (1, 1, 0, 1211006848146513),
    (1, 1, 1, 87141233516435),
    (1, 1, 2, 2492505978006),
    (1, 1, 3, 36267948121),
    (2, 0, 0, 397552753175730),
    (2, 0, 1, 51477074559188),
    (2, 0, 2, 1816541795719),
    (2, 0, 3, 29535371928),
    (2, 1, 0, 821754646953683),
    (2, 1, 1, 40760078980506),
    (2, 1, 2, 761626910511),
    (2, 2, 0, 401047722435314),
    (2, 2, 1, 12532741326263),
    (3, 0, 0, 147689755629197),
    (3, 0, 1, 18206828379395),
    (3, 0, 2, 478858710661),
    (3, 1, 0, 304963372264709),
    (3, 1, 1, 10316065987910),
    (3, 2, 0, 100261930613096),
    (4, 0, 0, 3921810253190),
    (4, 0, 1, 4049695326515),
    (4, 1, 0, 64795125223294),
)

# Symmetrized pure-integer occupancy cell weights (a, b, c, d, coeff)
CELL_SYM = (
    (4, 1, 0, 0, 1134937772349533),
    (5, 0, 0, 0, 3208381779055750),
)


def span_ham844() -> frozenset[int]:
    out = set()
    for mask in range(16):
        v = 0
        for b in range(4):
            if (mask >> b) & 1:
                v ^= HAM844_BASIS[b]
        out.add(v)
    assert len(out) == 16
    return frozenset(out)


def build_and_verify_lower_bound() -> tuple[dict, list[str], dict[tuple[int, int, int], int]]:
    """Construct C_4 and (e_16 + e_18) + C_4, extract the 792 GC-10 words, and certify all pairs."""
    # Parse and verify 5x20 GF(4) generator matrix
    assert len(G4_ROWS) == 5
    gen = tuple(tuple(int(ch) for ch in row) for row in G4_ROWS)
    for row in gen:
        assert len(row) == N
        assert all(0 <= x <= 3 for x in row)

    # Verify exact Hermitian self-orthogonality <row_i, row_j>_H == 0 for all 25 pairs
    for i in range(5):
        for j in range(5):
            ip = 0
            for col in range(N):
                ip ^= MUL4[gen[i][col]][CONJ4[gen[j][col]]]
            assert ip == 0

    # Verify projective column geometry in PG(4, 4): 18 distinct points, collinear pairs (16,17) and (18,19)
    pcols: list[tuple[int, ...]] = []
    for col in range(N):
        vec = tuple(gen[r][col] for r in range(5))
        lead = next(x for x in vec if x != 0)
        inv = INV4[lead]
        pcols.append(tuple(MUL4[x][inv] for x in vec))
    groups: dict[tuple[int, ...], list[int]] = {}
    for col, pc in enumerate(pcols):
        groups.setdefault(pc, []).append(col)
    collinear_groups = sorted(g for g in groups.values() if len(g) > 1)
    assert len(groups) == 18
    assert collinear_groups == [[16, 17], [18, 19]]
    # Columns in each pair are in fact strictly identical (not merely proportional)
    for r in range(5):
        assert gen[r][16] == gen[r][17]
        assert gen[r][18] == gen[r][19]

    # Enumerate all 4^5 = 1,024 codewords of the linear parent code C_4
    ham844 = span_ham844()
    parent_words_seen: set[tuple[int, ...]] = set()
    parent_gc_masks: set[int] = set()
    parent_weight_enum: dict[int, int] = {}
    gc_weight_hist_shifted: dict[int, int] = {}

    words_unsorted: list[str] = []
    for idx in range(1024):
        c0 = idx & 3
        c1 = (idx >> 2) & 3
        c2 = (idx >> 4) & 3
        c3 = (idx >> 6) & 3
        c4 = (idx >> 8) & 3
        coeffs = (c0, c1, c2, c3, c4)

        digits = [0] * N
        for r in range(5):
            cr = coeffs[r]
            if cr:
                grow = gen[r]
                mul_cr = MUL4[cr]
                for col in range(N):
                    digits[col] ^= mul_cr[grow[col]]

        dtup = tuple(digits)
        parent_words_seen.add(dtup)

        wt = sum(1 for x in digits if x != 0)
        parent_weight_enum[wt] = parent_weight_enum.get(wt, 0) + 1
        assert wt == 0 or (wt >= D and (wt & 1) == 0)

        # Unshifted binary GC projection g(u)
        g_raw = 0
        for col in range(N):
            if digits[col] & 1:
                g_raw |= 1 << col
        parent_gc_masks.add(g_raw)
        assert (g_raw & 0xFF) in ham844
        assert ((g_raw >> 8) & 0xFF) in ham844
        assert ((g_raw >> 16) & 1) == ((g_raw >> 17) & 1)
        assert ((g_raw >> 18) & 1) == ((g_raw >> 19) & 1)

        # Apply coset shift e_16 + e_18 (flips GC bit on coordinates 16 and 18)
        g_shifted = g_raw ^ SHIFT_MASK
        gc_w = g_shifted.bit_count()
        gc_weight_hist_shifted[gc_w] = gc_weight_hist_shifted.get(gc_w, 0) + 1

        if gc_w == W:
            digits_shifted = list(digits)
            for sc in SHIFT_COORDS:
                digits_shifted[sc] ^= 1
            dna = "".join(DIGIT_TO_BASE[x] for x in digits_shifted)
            words_unsorted.append(dna)

    assert len(parent_words_seen) == 1024
    assert len(parent_gc_masks) == 1024
    assert parent_weight_enum == {0: 1, 12: 222, 14: 240, 16: 399, 18: 144, 20: 18}
    assert gc_weight_hist_shifted == {2: 4, 6: 112, 10: 792, 14: 112, 18: 4}
    assert len(words_unsorted) == EXPECTED_LOWER

    # Sort lexicographically and certify every literal ASCII string directly
    words_sorted = sorted(words_unsorted)
    assert len(words_sorted) == EXPECTED_LOWER
    for i, word in enumerate(words_sorted):
        assert len(word) == N
        assert all(ch in VALID_CHARS for ch in word)
        assert sum(1 for ch in word if ch in GC_CHARS) == W
        if i > 0:
            assert words_sorted[i - 1] < word

    # Pack each verified literal ASCII string into (g_mask, t_mask) and verify exact bijection
    # with the literal characters, AND check ALL C(792, 2) = 313,236 unordered pairs directly
    # character-by-character on the literal strings!
    g_masks = [0] * EXPECTED_LOWER
    t_masks = [0] * EXPECTED_LOWER
    for i, word in enumerate(words_sorted):
        gm = 0
        tm = 0
        for pos, ch in enumerate(word):
            if ch == "C" or ch == "G":
                gm |= 1 << pos
            if ch == "T" or ch == "G":
                tm |= 1 << pos
        assert gm.bit_count() == W
        g_masks[i] = gm
        t_masks[i] = tm

    dist_hist = [0] * (N + 1)
    ordered_rjt_counts: dict[tuple[int, int, int], int] = {(0, 0, 0): EXPECTED_LOWER}
    min_dist = N + 1
    total_pairs = 0

    for i in range(EXPECTED_LOWER):
        wi = words_sorted[i]
        gi = g_masks[i]
        ti = t_masks[i]
        for j_idx in range(i + 1, EXPECTED_LOWER):
            wj = words_sorted[j_idx]
            # Direct character-by-character literal string Hamming distance
            dh_str = 0
            for c1, c2 in zip(wi, wj):
                if c1 != c2:
                    dh_str += 1

            # Cross-check with exact (r, j, t) association-scheme coordinates from bitmasks
            gj = g_masks[j_idx]
            tj = t_masks[j_idx]
            gc_diff = gi ^ gj
            r = (gi & ~gj).bit_count()
            assert r == (gj & ~gi).bit_count()
            same_gc = gi & gj
            same_at = (~gi & ~gj) & ((1 << N) - 1)
            t_diff = ti ^ tj
            j_flips = (same_gc & t_diff).bit_count()
            t_flips = (same_at & t_diff).bit_count()
            dh_scheme = 2 * r + j_flips + t_flips
            assert dh_str == dh_scheme
            assert dh_str == (gc_diff | t_diff).bit_count()
            assert dh_str >= D

            if dh_str < min_dist:
                min_dist = dh_str
            dist_hist[dh_str] += 1
            total_pairs += 1

            # Record both ordered pairs (i, j) and (j, i) for full-code UB empirical audit
            key = (r, j_flips, t_flips)
            ordered_rjt_counts[key] = ordered_rjt_counts.get(key, 0) + 2

    assert total_pairs == EXPECTED_LOWER * (EXPECTED_LOWER - 1) // 2
    assert sum(ordered_rjt_counts.values()) == EXPECTED_LOWER * EXPECTED_LOWER
    assert min_dist == D
    assert sum(dist_hist[:D]) == 0
    assert sum(dist_hist) == total_pairs
    assert dist_hist[12] == 69176
    assert dist_hist[13] == 0
    assert dist_hist[14] == 72640
    assert dist_hist[15] == 0
    assert dist_hist[16] == 120316
    assert dist_hist[17] == 0
    assert dist_hist[18] == 44864
    assert dist_hist[19] == 0
    assert dist_hist[20] == 6240

    # Non-RC / complement diagnostics (informational; primary table imposes no RC constraint)
    word_set = frozenset(words_sorted)
    comp_in_code = sum(1 for w in words_sorted if w.translate(COMP_TABLE) in word_set)
    rc_in_code = sum(1 for w in words_sorted if w[::-1].translate(COMP_TABLE) in word_set)
    self_rc = sum(1 for w in words_sorted if w[::-1].translate(COMP_TABLE) == w)
    assert comp_in_code == 0 and rc_in_code == 0 and self_rc == 0

    sha256_sorted = hashlib.sha256(("\n".join(words_sorted) + "\n").encode("ascii")).hexdigest()

    lb_payload = {
        "n": N,
        "d": D,
        "w": W,
        "size": EXPECTED_LOWER,
        "parent_code": "Hermitian_self_orthogonal_[20,5,12]_4_non_QR29",
        "generator_rows_gf4": list(G4_ROWS),
        "coset_shift_coords": list(SHIFT_COORDS),
        "parent_distinct_projective_columns": 18,
        "parent_identical_column_pairs": collinear_groups,
        "parent_weight_enumerator": {str(k): parent_weight_enum[k] for k in sorted(parent_weight_enum)},
        "gc_projection_code": "Ham[8,4,4]_2 x Ham[8,4,4]_2 x A^2",
        "shifted_gc_weight_histogram": {
            str(k): gc_weight_hist_shifted[k] for k in sorted(gc_weight_hist_shifted)
        },
        "direct_literal_all_pairs_checked": total_pairs,
        "minimum_hamming_distance": min_dist,
        "distance_histogram": {str(d): dist_hist[d] for d in range(D, N + 1)},
        "comp_in_code_count": comp_in_code,
        "rc_in_code_count": rc_in_code,
        "self_rc_count": self_rc,
        "words_sorted_sha256": sha256_sorted,
        "words": words_sorted,
    }
    return lb_payload, words_sorted, ordered_rjt_counts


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
    hits = (
        m
        * comb(W, a)
        * comb(N - W, b)
        * comb(W - a, c)
        * comb(N - W - b, d)
    )
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound(ordered_rjt_counts: dict[tuple[int, int, int], int]) -> dict:
    """Certify A_4^(GC)(20, 12, 10) <= 9,083 via exact integer PSD + occupancy dual."""
    psd_terms: list[tuple[int, int, int, int]] = []
    for a, b, ell, coeff in PSD_SYM:
        assert coeff > 0
        psd_terms.append((a, b, ell, coeff))
        if a != b:
            psd_terms.append((b, a, ell, coeff))

    cell_terms: list[tuple[int, int, int, int, int]] = []
    for a, b, c, d, coeff in CELL_SYM:
        assert coeff > 0
        cell_terms.append((a, b, c, d, coeff))
        if (a, c) != (b, d):
            cell_terms.append((b, a, d, c, coeff))

    def score(r: int, j: int, t: int) -> int:
        s = 0
        for a, b, ell, coeff in psd_terms:
            s += coeff * psd_kernel(a, b, ell, r, j, t)
        for a, b, c, d, coeff in cell_terms:
            s += coeff * cell_kernel(a, b, c, d, r, j, t)
        return s

    diag = score(0, 0, 0)
    max_off = None
    checked_triples = 0
    for r in range(W + 1):
        u = W - r
        v = N - W - r
        for j in range(u + 1):
            for t in range(v + 1):
                if 2 * r + j + t >= D:
                    val = score(r, j, t)
                    if max_off is None or val > max_off:
                        max_off = val
                    checked_triples += 1
    assert max_off is not None and checked_triples == 305

    floor_val = sum(
        coeff * cell_collisions(a, b, c, d, M_EXCL)
        for a, b, c, d, coeff in cell_terms
    )
    cap_val = M_EXCL * diag + M_EXCL * (M_EXCL - 1) * max_off
    gap_val = floor_val - cap_val
    assert gap_val > 0
    assert M_EXCL - 1 == EXPECTED_UPPER
    assert EXPECTED_LOWER <= EXPECTED_UPPER

    # Full-code empirical check across all 792 * 792 = 627,264 ordered pairs of our own witness
    psd_emp = sum(
        cnt * sum(coeff * psd_kernel(a, b, ell, r, j, t) for a, b, ell, coeff in psd_terms)
        for (r, j, t), cnt in ordered_rjt_counts.items()
    )
    assert psd_emp >= 0
    cell_emp = sum(
        cnt * sum(coeff * cell_kernel(a, b, c, d, r, j, t) for a, b, c, d, coeff in cell_terms)
        for (r, j, t), cnt in ordered_rjt_counts.items()
    )
    cell_floor_code = sum(
        coeff * cell_collisions(a, b, c, d, EXPECTED_LOWER)
        for a, b, c, d, coeff in cell_terms
    )
    assert cell_emp >= cell_floor_code
    assert psd_emp + cell_emp <= EXPECTED_LOWER * diag + EXPECTED_LOWER * (EXPECTED_LOWER - 1) * max_off

    return {
        "method": "S(20,10)_PSD_plus_occupancy_exact_integer_dual",
        "m_excluded": M_EXCL,
        "certified_upper": EXPECTED_UPPER,
        "sym_psd_terms": len(PSD_SYM),
        "unsym_psd_terms": len(psd_terms),
        "sym_cell_terms": len(CELL_SYM),
        "unsym_cell_terms": len(cell_terms),
        "occupancy_cells": [[a, b, c, d] for a, b, c, d, _ in cell_terms],
        "checked_triples": checked_triples,
        "diag": str(diag),
        "max_off": str(max_off),
        "cap": str(cap_val),
        "floor": str(floor_val),
        "gap": str(gap_val),
        "empirical_full_792_psd_nonneg": psd_emp >= 0,
        "empirical_full_792_occ_above_floor": cell_emp >= cell_floor_code,
    }


def main() -> None:
    lb_payload, _words_sorted, ordered_rjt_counts = build_and_verify_lower_bound()
    ub_payload = verify_upper_bound(ordered_rjt_counts)

    record = {
        "problem": "dna-codes-constant-gc-content",
        "table": "GC",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": EXPECTED_LOWER,
        "upper_bound": EXPECTED_UPPER,
        "construction": "Hermitian_self_orthogonal_[20,5,12]_4_Ham844xHam844xA2_GC_slice",
        "lower_bound_certificate": lb_payload,
        "upper_bound_certificate": ub_payload,
    }
    claim = {"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}
    print(json.dumps(record, separators=(",", ":")))
    print(json.dumps(claim))


if __name__ == "__main__":
    main()

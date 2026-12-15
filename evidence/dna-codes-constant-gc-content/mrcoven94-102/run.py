"""Certified bounds 216 <= A_4^{GC}(20, 13, 10) <= 1804 for ordinary constant-GC DNA codes.

Pure Python 3.12 stdlib exact integer arithmetic (zero floating-point operations).
- Lower bound (216): exact weight-10 GC slice of an explicit 8-generator F_2-additive
  (20, 2^8 = 256, 13)_4 quaternary code matching the size of optimal GF(4)-linear
  [20, 4, 13]_4 while breaking F_4-linearity to concentrate 84.375% of codewords at
  exact GC weight 10 (a 4.79x enrichment over uniform weight-10 density 184,756/2^20).
  Its GC-mask projection is W_6 = <[10, 5, 4]_2^{dbl}, 0x55555> (shortened extended
  Hamming [16, 11, 4]_2 doubled onto ten adjacent pairs), shifted by G_SHIFT = 0x000C0
  (positions {6, 7}, giving 32 + 22 = 54 of 64 masks at GC weight 10) and paired with
  the Plotkin-optimal 2-dimensional binary kernel K_2 = [20, 2, 13]_2 (4 words per
  GC mask, nonzero weights {13, 13, 14} from a (7, 7, 6) coordinate partition). Every
  literal 20-character ASCII DNA string and all C(216, 2) = 23,220 unordered pairs are
  directly verified on the emitted strings.
- Upper bound (1804): exact pure-integer association-scheme PSD (17 terms) + occupancy
  (2 cells) dual refutation of m_sub = 452 on S(19, 9) proving A_4^{GC}(19, 13, 9) <= 451,
  lifted by single-coordinate GC Johnson double-counting 10 * |C| <= 40 * A_4^{GC}(19, 13, 9)
  to A_4^{GC}(20, 13, 10) <= 4 * 451 = 1804 (sharpening raw S(20, 10) Delsarte LP 1817
  by -13 words, standard Johnson 1816 by -12 words, and direct S(20, 10) occupancy-LP
  1808 by -4 words).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import json
from math import comb, perm
from operator import ne

N = 20
D = 13
W = 10
EXPECTED_LOWER = 216
EXPECTED_UPPER = 1804

# Punctured subcode parameters for single-coordinate GC Johnson lifting:
# 10 * |C| = sum_{i=0}^{19} sum_{ch in {'C','G'}} |C_{i, ch}| <= 40 * A_4^{GC}(19, 13, 9)
SUB_N = 19
SUB_W = 9
SUB_UPPER = 451
SUB_M_EXCL = SUB_UPPER + 1

# Systematic generator rows of shortened extended Hamming [10, 5, 4]_2
H10_5_4_ROWS = (0x033, 0x055, 0x096, 0x107, 0x219)
ALT_PAIR_MASK = 0x55555
# Single-pair GC shift (positions {6, 7}) achieving exact global max 32 + 22 = 54 wt-10 masks
G_SHIFT = 0x000C0
# Linear map f: W_6 -> F_2^20 defining the additive (20, 2^8 = 256, 13)_4 code with K_2
F_BASIS = (0x95D8C, 0x9664F, 0x8DE36, 0xAA8D6, 0x6B2C7, 0x27B96)
# Plotkin-optimal 2-dim binary kernel K_2 = [20, 2, 13]_2 (weights 13, 13, 14)
K1_WORD = 0x6DB6D
K2_WORD = 0xB6DB6

# Exact pure-integer unsymmetrized association-scheme PSD dual weights on S(19, 9)
DUAL = {
    (0, 0): (0, 0, 724930, 19708, 0, 0, 0, 0, 0, 0),
    (0, 1): (6503699, 13344147, 463817, 0, 0, 0, 0, 0, 0, 0),
    (0, 2): (115125179, 7421072, 0, 0, 0, 0, 0, 0, 0),
    (0, 3): (76733941, 0, 0, 0, 0, 0, 0, 0),
    (1, 0): (0, 11963894, 423046, 0, 0, 0, 0, 0, 0),
    (1, 1): (115125179, 7421072, 0, 0, 0, 0, 0, 0, 0),
    (1, 2): (49424277, 0, 0, 0, 0, 0, 0, 0, 0),
    (2, 0): (120658177, 6116409, 0, 0, 0, 0, 0, 0),
    (2, 1): (76733941, 0, 0, 0, 0, 0, 0, 0),
    (3, 0): (27245011, 0, 0, 0, 0, 0, 0),
}

# Exact pure-integer occupancy cell dual weights (a, b, c, d) -> weight on S(19, 9)
CELLS = {
    (1, 2, 0, 0): 218477309,
    (3, 0, 0, 0): 395911437,
}

ALPHABET = ("A", "T", "C", "G")
VALID_CHARS = frozenset(ALPHABET)
GC_CHARS = frozenset(("C", "G"))


def double_10_to_20(mask10: int) -> int:
    out = 0
    for i in range(10):
        if (mask10 >> i) & 1:
            out |= 3 << (2 * i)
    return out


def encode_word(g_mask: int, t_mask: int) -> str:
    return "".join(
        ALPHABET[(((g_mask >> pos) & 1) << 1) | ((t_mask >> pos) & 1)]
        for pos in range(N)
    )


def build_and_verify_lower_bound() -> tuple[list[str], dict[str, int], dict[str, int], list[int]]:
    # 1. Verify H10_5_4_ROWS generates a binary [10, 5, 4]_2 code
    b10_span = [0] * 32
    for m in range(1, 32):
        lsb = m & -m
        bit = lsb.bit_length() - 1
        b10_span[m] = b10_span[m ^ lsb] ^ H10_5_4_ROWS[bit]
        assert b10_span[m].bit_count() >= 4

    g_basis = [double_10_to_20(r) for r in H10_5_4_ROWS] + [ALT_PAIR_MASK]
    assert len(g_basis) == 6 and len(F_BASIS) == 6

    # 2. Verify K_2 = {0, K1, K2, K1 ^ K2} is a binary [20, 2, 13]_2 kernel (weights 13, 13, 14)
    k_words = (0, K1_WORD, K2_WORD, K1_WORD ^ K2_WORD)
    assert len(set(k_words)) == 4
    k_wts = sorted(k.bit_count() for k in k_words[1:])
    assert k_wts == [13, 13, 14]
    assert all(k.bit_count() >= D for k in k_words[1:])

    g_span = [0] * 64
    f_span = [0] * 64
    for m in range(1, 64):
        lsb = m & -m
        bit = lsb.bit_length() - 1
        prev = m ^ lsb
        g_span[m] = g_span[prev] ^ g_basis[bit]
        f_span[m] = f_span[prev] ^ F_BASIS[bit]
        assert g_span[m].bit_count() >= 8

    # 3. Verify the full 256-word F_2-additive (20, 2^8, 13)_4 parent code has min distance 13
    parent_wt = [0] * (N + 1)
    parent_wt[0] = 1
    for kv in k_words[1:]:
        w = kv.bit_count()
        assert w >= D
        parent_wt[w] += 1
    for m in range(1, 64):
        g = g_span[m]
        fv = f_span[m]
        for kv in k_words:
            w = (g | (fv ^ kv)).bit_count()
            assert w >= D
            parent_wt[w] += 1
    assert sum(parent_wt) == 256
    assert all(parent_wt[k] == 0 for k in range(1, D))

    # 4. Extract shifted weight-10 GC slice (54 of 64 masks x 4 kernel words = 216 words)
    wt10_masks = 0
    words_raw = []
    for m in range(64):
        g = g_span[m] ^ G_SHIFT
        if g.bit_count() == W:
            wt10_masks += 1
            fv = f_span[m]
            for kv in k_words:
                words_raw.append(encode_word(g, fv ^ kv))
    assert wt10_masks == 54

    words = sorted(words_raw)
    assert len(words) == EXPECTED_LOWER
    word_set = set(words)
    assert len(word_set) == EXPECTED_LOWER

    # 5. Direct string-level verification of length, alphabet, GC weight, and all 23,220 pairs
    for w in words:
        assert isinstance(w, str) and len(w) == N
        assert set(w) <= VALID_CHARS
        assert sum(1 for ch in w if ch in GC_CHARS) == W

    hist = [0] * (N + 1)
    min_d = N
    n_words = len(words)
    for i in range(n_words):
        wi = words[i]
        for j in range(i + 1, n_words):
            dist = sum(map(ne, wi, words[j]))
            if dist < min_d:
                min_d = dist
            hist[dist] += 1

    assert min_d == D
    assert sum(hist) == n_words * (n_words - 1) // 2
    assert all(hist[k] == 0 for k in range(D))

    hist_dict = {str(k): hist[k] for k in range(N + 1) if hist[k] > 0}
    parent_dict = {str(k): parent_wt[k] for k in range(N + 1) if parent_wt[k] > 0}
    return words, hist_dict, parent_dict, g_basis


@cache
def kraw(n: int, a: int, j: int) -> int:
    return sum(
        (-1 if i & 1 else 1) * comb(j, i) * comb(n - j, a - i)
        for i in range(a + 1)
    )


@cache
def contrast_sub(a: int, b: int, ell: int, r: int) -> int:
    return sum(
        (-1 if i & 1 else 1)
        * comb(ell, i)
        * perm(SUB_W - r - a, ell - i)
        * perm(SUB_N - SUB_W - r - b, ell - i)
        * (perm(r, i) ** 2)
        for i in range(ell + 1)
    )


def psd_kernel_sub(a: int, b: int, ell: int, r: int, j: int, t: int) -> int:
    u = SUB_W - r
    v = SUB_N - SUB_W - r
    if a > u or b > v:
        return 0
    return kraw(u, a, j) * kraw(v, b, t) * contrast_sub(a, b, ell, r)


def cell_kernel_sub(a: int, b: int, c: int, d: int, r: int, j: int, t: int) -> int:
    u = SUB_W - r
    v = SUB_N - SUB_W - r
    if a > u or b > v:
        return 0
    return comb(u - j, a) * comb(v - t, b) * comb(u - a, c) * comb(v - b, d)


def cell_collisions_sub(a: int, b: int, c: int, d: int, m: int) -> int:
    num_cells = (
        comb(SUB_N, a)
        * comb(SUB_N - a, b)
        * comb(SUB_N - a - b, c)
        * comb(SUB_N - a - b - c, d)
        * (1 << (a + b))
    )
    hits = (
        m
        * comb(SUB_W, a)
        * comb(SUB_N - SUB_W, b)
        * comb(SUB_W - a, c)
        * comb(SUB_N - SUB_W - b, d)
    )
    q, e = divmod(hits, num_cells)
    return (num_cells - e) * q * q + e * (q + 1) * (q + 1)


def verify_upper_bound(words: list[str]) -> dict[str, int]:
    # 1. Validate PSD and occupancy cell dual coefficients on S(19, 9)
    psd_terms = []
    for (a, b), row in DUAL.items():
        assert 0 <= a <= SUB_W and 0 <= b <= SUB_N - SUB_W
        assert len(row) == min(SUB_W - a, SUB_N - SUB_W - b) + 1
        for ell, coeff in enumerate(row):
            assert isinstance(coeff, int) and coeff >= 0
            if coeff > 0:
                assert not (a == 0 and b == 0 and ell == 0)
                psd_terms.append((a, b, ell, coeff))

    cell_terms = []
    for (a, b, c, d), coeff in CELLS.items():
        assert 0 <= a <= SUB_W and 0 <= b <= SUB_N - SUB_W
        assert 0 <= c <= SUB_W - a and 0 <= d <= SUB_N - SUB_W - b
        assert (a, b, c, d) != (0, 0, 0, 0)
        assert isinstance(coeff, int) and coeff > 0
        cell_terms.append((a, b, c, d, coeff))

    def score_psd(r: int, j: int, t: int) -> int:
        return sum(coeff * psd_kernel_sub(a, b, ell, r, j, t) for a, b, ell, coeff in psd_terms)

    def score_cell(r: int, j: int, t: int) -> int:
        return sum(coeff * cell_kernel_sub(a, b, c, d, r, j, t) for a, b, c, d, coeff in cell_terms)

    def score(r: int, j: int, t: int) -> int:
        return score_psd(r, j, t) + score_cell(r, j, t)

    # 2. Direct empirical cross-check of the PSD >= 0 and occupancy identity on a real
    #    S(19, 9) punctured subcode extracted from our 216-word code
    sub_code = [w[1:] for w in words if w[0] == "C"]
    assert len(sub_code) > 0
    for sw in sub_code:
        assert len(sw) == SUB_N and sum(1 for ch in sw if ch in GC_CHARS) == SUB_W
    psd_sum = 0
    cell_sum = 0
    for x in sub_code:
        for y in sub_code:
            r = 0
            j = 0
            t = 0
            for cx, cy in zip(x, y):
                gx = cx in GC_CHARS
                gy = cy in GC_CHARS
                if gx and not gy:
                    r += 1
                elif gx and gy and cx != cy:
                    j += 1
                elif (not gx) and (not gy) and cx != cy:
                    t += 1
            psd_sum += score_psd(r, j, t)
            cell_sum += score_cell(r, j, t)
    assert psd_sum >= 0
    assert cell_sum >= sum(
        coeff * cell_collisions_sub(a, b, c, d, len(sub_code))
        for a, b, c, d, coeff in cell_terms
    )

    # 3. Exhaustive unsymmetrized check over all 202 (r, j, t) triples on S(19, 9) with 2r + j + t >= 13
    diag = score(0, 0, 0)
    assert diag > 0

    off_vals = []
    for r in range(min(SUB_W, SUB_N - SUB_W) + 1):
        for j in range(SUB_W - r + 1):
            for t in range(SUB_N - SUB_W - r + 1):
                if 2 * r + j + t >= D:
                    off_vals.append(score(r, j, t))

    assert len(off_vals) == 202
    max_off = max(off_vals)
    cap = SUB_M_EXCL * diag + SUB_M_EXCL * (SUB_M_EXCL - 1) * max_off
    floor = sum(
        coeff * cell_collisions_sub(a, b, c, d, SUB_M_EXCL)
        for a, b, c, d, coeff in cell_terms
    )
    assert floor > cap

    # 4. Single-coordinate GC Johnson lifting:
    #    For any C in S(20, 10) with min distance >= 13,
    #    W * |C| = sum_{i=0}^{N-1} sum_{ch in {'C','G'}} |C_{i, ch}| <= (2 * N) * A_4^{GC}(19, 13, 9)
    lift_num = (2 * N) * SUB_UPPER
    assert lift_num % W == 0
    lifted_upper = lift_num // W
    assert lifted_upper == EXPECTED_UPPER

    return {
        "sub_n": SUB_N,
        "sub_d": D,
        "sub_w": SUB_W,
        "sub_m_excluded": SUB_M_EXCL,
        "sub_upper": SUB_UPPER,
        "lifted_upper": lifted_upper,
        "psd_terms": len(psd_terms),
        "cell_terms": len(cell_terms),
        "distance_triples_checked": len(off_vals),
        "diag": diag,
        "max_off": max_off,
        "floor": floor,
        "cap": cap,
        "margin": floor - cap,
        "empirical_subcode_size": len(sub_code),
    }


def main() -> None:
    words, hist_dict, parent_dict, g_basis = build_and_verify_lower_bound()
    ub_info = verify_upper_bound(words)

    cert = {
        "problem": "dna-codes-constant-gc-content",
        "table": "ordinary_gc",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": len(words),
        "upper_bound": EXPECTED_UPPER,
        "construction": "W6_x_K2_additive_256_weight10_slice",
        "g_basis_hex": [f"0x{x:05X}" for x in g_basis],
        "f_basis_hex": [f"0x{x:05X}" for x in F_BASIS],
        "k_basis_hex": [f"0x{K1_WORD:05X}", f"0x{K2_WORD:05X}"],
        "g_shift_hex": f"0x{G_SHIFT:05X}",
        "parent_additive_size": 256,
        "parent_weight_distribution": parent_dict,
        "pair_count": len(words) * (len(words) - 1) // 2,
        "distance_histogram": hist_dict,
        "upper_bound_certificate": ub_info,
        "words": words,
    }
    print(json.dumps(cert, separators=(",", ":")))
    print(json.dumps({"interval": [str(EXPECTED_LOWER), str(EXPECTED_UPPER)]}))


if __name__ == "__main__":
    main()

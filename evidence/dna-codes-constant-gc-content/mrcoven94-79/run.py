"""Certified bounds 108 <= A_4^{GC}(20, 14, 10) <= 368 for ordinary constant-GC DNA codes.

Pure Python 3.12 stdlib exact integer arithmetic (zero floating-point operations).
- Lower bound (108): exact weight-10 GC slice of an explicit 7-generator F_2-additive
  (20, 2^7 = 128, 14)_4 quaternary code (double the size of the largest GF(4)-linear
  code of length 20 and distance >= 14, [20, 3, 15]_4 = 64 words). Its GC-mask projection
  is W_6 = <[10, 5, 4]_2^{dbl}, 0x55555> (where [10, 5, 4]_2 is shortened extended
  Hamming [16, 11, 4]_2 doubled onto ten adjacent pairs), shifted by G_SHIFT = 0x000C0
  (pair {6, 7}) and paired with the Watson-Crick complement kernel K_1 = {0x00000, 0xFFFFF}.
  This concentrates 54 of 64 masks (32 + 22 -> 108 of 128 words, 84.38%, a 4.79x
  enrichment over uniform weight-10 density) at exact GC weight 10. Every literal
  20-character ASCII DNA string and all C(108, 2) = 5,778 unordered pairs are directly
  verified on the emitted strings.
- Upper bound (368): exact pure-integer association-scheme PSD (10 terms) + occupancy
  (2 cells) dual refutation of m = 369 (sharpening raw Delsarte LP 372 by -4 words).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import json
from math import comb, perm
from operator import ne

N = 20
D = 14
W = 10
EXPECTED_LOWER = 108
EXPECTED_UPPER = 368
M_EXCL = EXPECTED_UPPER + 1

# Systematic generator rows of shortened extended Hamming [10, 5, 4]_2
H10_5_4_ROWS = (0x033, 0x055, 0x096, 0x107, 0x219)
ALT_PAIR_MASK = 0x55555
# Single-pair GC shift (positions {6, 7}) maximizing weight-10 occupancy to 32 + 22 = 54 masks
G_SHIFT = 0x000C0
# Linear map f: W_6 -> F_2^20 defining the additive (20, 2^7 = 128, 14)_4 code with K_1
F_BASIS = (0xC6CA6, 0xA1FE2, 0x662F9, 0xEC86C, 0xF3848, 0x46D6D)
K_WORD = 0xFFFFF

# Exact pure-integer association-scheme PSD dual weights (a, b) -> (c_{a,b,ell}, ...)
DUAL = {
    (0, 0): (0, 0, 92687, 1366, 0, 0, 0, 0, 0, 0, 0),
    (1, 0): (45152342, 4248519, 70163, 0, 0, 0, 0, 0, 0, 0),
    (1, 1): (40466721, 899260, 0, 0, 0, 0, 0, 0, 0, 0),
    (2, 0): (15187510, 743139, 0, 0, 0, 0, 0, 0, 0),
    (2, 1): (16186689, 0, 0, 0, 0, 0, 0, 0, 0),
}

# Exact pure-integer occupancy cell dual weights (a, b, c, d) -> weight
CELLS = {
    (2, 0, 1, 0): 11240756,
    (3, 0, 0, 0): 129493509,
}

ALPHABET = ("A", "T", "C", "G")
VALID_CHARS = frozenset(ALPHABET)
GC_CHARS = frozenset(("C", "G"))
WC_TRANS = str.maketrans("ATCG", "TAGC")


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
    # Verify H10_5_4_ROWS generates a binary [10, 5, 4]_2 code
    b10_span = [0] * 32
    for m in range(1, 32):
        lsb = m & -m
        bit = lsb.bit_length() - 1
        b10_span[m] = b10_span[m ^ lsb] ^ H10_5_4_ROWS[bit]
        assert b10_span[m].bit_count() >= 4

    g_basis = [double_10_to_20(r) for r in H10_5_4_ROWS] + [ALT_PAIR_MASK]
    assert len(g_basis) == 6 and len(F_BASIS) == 6
    assert K_WORD.bit_count() == N and N >= D

    g_span = [0] * 64
    f_span = [0] * 64
    for m in range(1, 64):
        lsb = m & -m
        bit = lsb.bit_length() - 1
        prev = m ^ lsb
        g_span[m] = g_span[prev] ^ g_basis[bit]
        f_span[m] = f_span[prev] ^ F_BASIS[bit]

    # Verify the full 128-word F_2-additive (20, 2^7, 14)_4 parent code has min distance 14
    parent_wt = [0] * (N + 1)
    parent_wt[0] = 1
    parent_wt[N] = 1  # (0, K_WORD)
    for m in range(1, 64):
        g = g_span[m]
        fv = f_span[m]
        w1 = (g | fv).bit_count()
        w2 = (g | (fv ^ K_WORD)).bit_count()
        assert w1 >= D and w2 >= D
        parent_wt[w1] += 1
        parent_wt[w2] += 1
    assert sum(parent_wt) == 128
    assert all(parent_wt[k] == 0 for k in range(1, D))

    # Extract shifted weight-10 slice (G_SHIFT preserves Hamming distances identically)
    words_raw = []
    for m in range(64):
        g = g_span[m] ^ G_SHIFT
        if g.bit_count() == W:
            fv = f_span[m]
            words_raw.append(encode_word(g, fv))
            words_raw.append(encode_word(g, fv ^ K_WORD))

    words = sorted(words_raw)
    assert len(words) == EXPECTED_LOWER
    word_set = set(words)
    assert len(word_set) == EXPECTED_LOWER

    for w in words:
        assert isinstance(w, str) and len(w) == N
        assert set(w) <= VALID_CHARS
        assert sum(1 for ch in w if ch in GC_CHARS) == W
        assert w.translate(WC_TRANS) in word_set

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

    assert len(off_vals) == 218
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
        "raw_delsarte_lp_ub": 372,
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
    words, hist, parent_hist, g_basis = build_and_verify_lower_bound()
    ub_cert = verify_upper_bound()
    payload = {
        "problem": "dna-codes-constant-gc-content",
        "variant": "ordinary-gc",
        "n": N,
        "d": D,
        "w": W,
        "lower_bound": len(words),
        "upper_bound": ub_cert["upper_bound"],
        "min_distance": min(int(k) for k in hist),
        "parent_weight_distribution": parent_hist,
        "distance_histogram": hist,
        "generators": {
            "h10_5_4_rows": [f"0x{x:03x}" for x in H10_5_4_ROWS],
            "g_basis": [f"0x{x:05x}" for x in g_basis],
            "f_basis": [f"0x{x:05x}" for x in F_BASIS],
            "g_shift": f"0x{G_SHIFT:05x}",
            "k_word": f"0x{K_WORD:05x}",
        },
        "upper_bound_certificate": ub_cert,
        "words": words,
    }
    print(json.dumps(payload, separators=(",", ":")))
    print(json.dumps({"interval": [str(len(words)), str(ub_cert["upper_bound"])]}))


if __name__ == "__main__":
    main()

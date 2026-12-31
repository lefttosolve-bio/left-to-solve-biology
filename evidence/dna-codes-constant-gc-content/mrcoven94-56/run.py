"""Certified bounds 396 <= A_4^{GC}(16, 10, 8) <= 1434 for ordinary constant-GC DNA codes.

Pure Python 3.12 stdlib exact integer arithmetic (zero floating-point operations).
- Lower bound (396): exact weight-8 GC slice of an explicit 9-generator F_2-additive
  (16, 2^9 = 512, 10)_4 quaternary code with GC-mask projection W_8 = <U_7, 0x5555>
  (where U_7 is the doubled binary [8, 7, 2]_2 code, concentrating 198 of 256 masks,
  or 77.34%, at exact GC weight 8) and complement kernel K_1 = {0x0000, 0xFFFF}
  (198 * 2 = 396 words). Every literal 16-character DNA string and all
  C(396, 2) = 78,210 unordered pairs are directly verified on the emitted ASCII strings.
- Upper bound (1434): exact pure-integer association-scheme PSD + occupancy (CELLS)
  refutation of m = 1435 (sharpening raw Delsarte LP 1464 by -30 words).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import json
from math import comb, perm
from operator import ne

N = 16
D = 10
W = 8
EXPECTED_LOWER = 396
EXPECTED_UPPER = 1434
M_EXCL = EXPECTED_UPPER + 1

# Basis of W_8 = <U_7, 0x5555>, where U_7 = doubled [8, 7, 2]_2 (198 wt-8 masks / 256)
G_BASIS = (0x000F, 0x0033, 0x00C3, 0x0303, 0x0C03, 0x3003, 0xC003, 0x5555)
# Linear map f: W_8 -> F_2^16 defining the (16, 2^9, 10)_4 additive code with K_1 = {0, 0xFFFF}
F_BASIS = (0x62EF, 0x54F4, 0x17F3, 0x81F8, 0x98AF, 0xBEC2, 0xD34E, 0x005A)
K_WORD = 0xFFFF

# Exact pure-integer association-scheme PSD dual weights (a, b) -> [c_{a,b,ell}]
DUAL = {
    (0, 0): (0, 0, 234065857, 11260158, 225912, 0, 0, 0, 0),
    (1, 0): (17676652790, 7444046429, 422670712, 9036497, 0, 0, 0, 0),
    (1, 1): (43730815292, 3489812594, 87962928, 0, 0, 0, 0, 0),
    (2, 0): (36641874226, 4384755645, 122278542, 0, 0, 0, 0),
    (2, 1): (50893026632, 2111110281, 0, 0, 0, 0, 0),
    (2, 2): (8368981166, 0, 0, 0, 0, 0, 0),
    (3, 0): (10863876086, 823574717, 0, 0, 0, 0),
    (3, 1): (10706471326, 0, 0, 0, 0, 0),
}

# Exact pure-integer occupancy cell dual weights (a, b, c, d) -> weight
CELLS = {
    (3, 1, 0, 0): 96503856079,
    (4, 0, 0, 0): 267807397302,
}

ALPHABET = ("A", "T", "C", "G")
VALID_CHARS = frozenset(ALPHABET)
GC_CHARS = frozenset(("C", "G"))


def encode_word(g_mask: int, t_mask: int) -> str:
    return "".join(
        ALPHABET[(((g_mask >> pos) & 1) << 1) | ((t_mask >> pos) & 1)]
        for pos in range(N)
    )


def build_and_verify_lower_bound() -> tuple[list[str], dict[str, int]]:
    assert len(G_BASIS) == 8 and len(F_BASIS) == 8
    assert K_WORD.bit_count() == N and N >= D

    g_span = [0] * 256
    f_span = [0] * 256
    for mask in range(1, 256):
        lsb = mask & -mask
        bit = lsb.bit_length() - 1
        prev = mask ^ lsb
        g_span[mask] = g_span[prev] ^ G_BASIS[bit]
        f_span[mask] = f_span[prev] ^ F_BASIS[bit]

    # Verify the full 512-word additive (16, 2^9, 10)_4 parent code has min distance 10
    for mask in range(1, 256):
        g = g_span[mask]
        f_val = f_span[mask]
        assert (g | f_val).bit_count() >= D
        assert (g | (f_val ^ K_WORD)).bit_count() >= D

    words_raw = []
    for mask in range(256):
        g = g_span[mask]
        if g.bit_count() == W:
            f_val = f_span[mask]
            words_raw.append(encode_word(g, f_val))
            words_raw.append(encode_word(g, f_val ^ K_WORD))

    words = sorted(words_raw)
    assert len(words) == EXPECTED_LOWER
    assert len(set(words)) == EXPECTED_LOWER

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

    assert min_d >= D
    assert sum(hist) == n_words * (n_words - 1) // 2
    assert all(hist[k] == 0 for k in range(D))
    hist_dict = {str(k): hist[k] for k in range(N + 1) if hist[k] > 0}
    return words, hist_dict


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

    def score(r: int, j: int, t: int) -> int:
        total = 0
        for a, b, ell, coeff in psd_terms:
            total += coeff * (
                psd_kernel(a, b, ell, r, j, t) + psd_kernel(a, b, ell, r, t, j)
            )
        for a, b, c, d, coeff in cell_terms:
            total += coeff * (
                cell_kernel(a, b, c, d, r, j, t) + cell_kernel(a, b, c, d, r, t, j)
            )
        return total

    diag = score(0, 0, 0)
    assert diag > 0

    off_vals = []
    for r in range(W + 1):
        for j in range(W - r + 1):
            for t in range(N - W - r + 1):
                if 2 * r + j + t >= D:
                    off_vals.append(score(r, j, t))

    assert len(off_vals) == 162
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
        "raw_delsarte_lp_ub": 1464,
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
    words, hist = build_and_verify_lower_bound()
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
        "distance_histogram": hist,
        "generators": {
            "g_basis": [f"0x{x:04x}" for x in G_BASIS],
            "f_basis": [f"0x{x:04x}" for x in F_BASIS],
            "k_word": f"0x{K_WORD:04x}",
        },
        "upper_bound_certificate": ub_cert,
        "words": words,
    }
    print(json.dumps(payload, separators=(",", ":")))
    print(json.dumps({"interval": [str(len(words)), str(ub_cert["upper_bound"])]}))


if __name__ == "__main__":
    main()

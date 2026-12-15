"""Certified bounds 792 <= A_4^{GC}(16, 9, 8) <= 7940 for ordinary constant-GC DNA codes.

Pure Python 3.12 stdlib exact integer arithmetic (zero floating-point operations).
- Lower bound (792): explicit weight-8 GC slice of an additive (16, 2^10, 9)_4 code
  with GC-mask projection V_8 = RM(1, 3) (+) RM(1, 3) (198 weight-8 masks) and
  2-dimensional binary kernel K_2 of minimum weight 9 (4 words per mask, 198 * 4 = 792).
  Every literal 16-character DNA string and all C(792, 2) = 313,236 unordered pairs are
  directly verified on the emitted ASCII strings.
- Upper bound (7940): exact pure-integer association-scheme PSD + occupancy (CELLS)
  refutation of m = 7941 (sharpening raw Delsarte LP 8028 by -88 words).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import json
from math import comb, perm
from operator import ne

N = 16
D = 9
W = 8
EXPECTED_LOWER = 792
EXPECTED_UPPER = 7940
M_EXCL = EXPECTED_UPPER + 1

# Basis of V_8 = <RM(1, 4), x0*x1, x0*x2, x0*x3> = RM(1, 3) (+) RM(1, 3)
G_BASIS = (0xFFFF, 0xAAAA, 0xCCCC, 0xF0F0, 0xFF00, 0x8888, 0xA0A0, 0xAA00)
# Linear map f: V_8 -> F_2^16
F_BASIS = (0xE24D, 0xF639, 0x3CB2, 0xDC45, 0x9628, 0x44D1, 0x36D6, 0x9FD9)
# Binary kernel K_2 = <0xAE69, 0xF4B5> with nonzero weights (9, 10, 9)
K_BASIS = (0xAE69, 0xF4B5)

# Exact pure-integer association-scheme PSD dual weights (a, b) -> [c_{a,b,ell}]
DUAL = {
    (0, 0): (0, 0, 577461102, 45214630, 1624101, 45306, 0, 0, 0),
    (1, 0): (57147141260, 20091620165, 1749608824, 67450426, 1812232, 0, 0, 0),
    (1, 1): (127467811836, 14700555788, 648074028, 17730168, 0, 0, 0, 0),
    (2, 0): (105782039374, 19126385217, 995356887, 29780000, 0, 0, 0),
    (2, 1): (223128309427, 16279561745, 531905041, 0, 0, 0, 0),
    (2, 2): (66159213629, 3445792377, 0, 0, 0, 0, 0),
    (3, 0): (49831458983, 7446381422, 361494946, 0, 0, 0),
    (3, 1): (87178547126, 4810326158, 0, 0, 0, 0),
    (3, 2): (41349508518, 0, 0, 0, 0, 0),
    (4, 0): (0, 3142562647, 0, 0, 0),
    (4, 1): (16374405373, 0, 0, 0, 0),
    (5, 0): (21336346395, 0, 0, 0),
}

# Exact pure-integer occupancy cell dual weights (a, b, c, d) -> weight
CELLS = {
    (4, 1, 0, 0): 799203300640,
    (5, 0, 0, 0): 640421187930,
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
    assert len(G_BASIS) == 8 and len(F_BASIS) == 8 and len(K_BASIS) == 2
    k_words = (0, K_BASIS[0], K_BASIS[1], K_BASIS[0] ^ K_BASIS[1])
    for kw in k_words[1:]:
        assert kw.bit_count() >= D

    g_span = [0] * 256
    f_span = [0] * 256
    for mask in range(1, 256):
        lsb = mask & -mask
        bit = lsb.bit_length() - 1
        prev = mask ^ lsb
        g_span[mask] = g_span[prev] ^ G_BASIS[bit]
        f_span[mask] = f_span[prev] ^ F_BASIS[bit]

    words_raw = []
    for mask in range(256):
        g = g_span[mask]
        if g.bit_count() == W:
            f_val = f_span[mask]
            for kw in k_words:
                words_raw.append(encode_word(g, f_val ^ kw))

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

    assert len(off_vals) == 190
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
        "raw_delsarte_lp_ub": 8028,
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
            "k_basis": [f"0x{x:04x}" for x in K_BASIS],
        },
        "upper_bound_certificate": ub_cert,
        "words": words,
    }
    print(json.dumps(payload, separators=(",", ":")))
    print(json.dumps({"interval": [str(len(words)), str(ub_cert["upper_bound"])]}))


if __name__ == "__main__":
    main()

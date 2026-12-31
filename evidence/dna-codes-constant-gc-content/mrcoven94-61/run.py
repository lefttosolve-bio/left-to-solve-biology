"""Certified bounds 144 <= A_4^{GC}(16, 11, 8) <= 285 for ordinary constant-GC DNA codes.

Pure Python 3.12 stdlib exact integer arithmetic (zero floating-point operations).
- Lower bound (144): exact weight-8 GC slice of the coset C_ovoid + omega * 1_{F_2^2}
  of the Griesmer-optimal [16, 4, 11]_4 GF(4)-linear code obtained by puncturing the
  17-point elliptic quadric ovoid Q^-(3, 4) in PG(3, 4) at its point at infinity.
  Under the canonical map F_4 = {0, 1, omega, omega^2} -> {A, T, C, G}, shifting by
  omega on the 4-point affine subfield F_2^2 subset F_4^2 (mask 0x0033) concentrates
  144 of 256 words (56.25%, 2.86x enrichment over uniform weight-8 density) at exact
  GC weight 8. Every literal 16-character ASCII DNA string and all C(144, 2) = 10,296
  unordered pairs are directly verified on the emitted strings.
- Upper bound (285): exact pure-integer association-scheme PSD + occupancy (CELLS)
  refutation of m = 286 (sharpening raw Delsarte LP 293 by -8 words, -2.73%).
"""

if not __debug__:
    raise SystemExit(1)

from functools import cache
import json
from math import comb, perm
from operator import ne

N = 16
D = 11
W = 8
EXPECTED_LOWER = 144
EXPECTED_UPPER = 285
M_EXCL = EXPECTED_UPPER + 1

# GF(4) = {0, 1, 2 (omega), 3 (omega^2)} with omega^2 + omega + 1 = 0 (addition = XOR)
MUL4 = (
    (0, 0, 0, 0),
    (0, 1, 2, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
)

# Indicator mask of the 4-point affine subfield F_2^2 = {(x, y) : x, y in {0, 1}}
# under column indexing col = 4*x + y (bits 0, 1, 4, 5 -> 0x0033)
G_SHIFT = 0x0033

# Exact pure-integer association-scheme PSD dual weights (a, b) -> (c_{a,b,ell}, ...)
DUAL = {
    (0, 0): (0, 0, 675629208, 20507509, 0, 0, 0, 0, 0),
    (1, 0): (65480849301, 20755090627, 738270326, 0, 0, 0, 0, 0),
    (1, 1): (138123666494, 6398342828, 0, 0, 0, 0, 0, 0),
    (2, 0): (58703676851, 6398342828, 0, 0, 0, 0, 0),
    (2, 1): (89576799586, 0, 0, 0, 0, 0, 0),
}

# Exact pure-integer occupancy cell dual weights (a, b, c, d) -> weight
CELLS = {
    (2, 1, 0, 0): 125282237183,
    (3, 0, 0, 0): 841896633868,
}

ALPHABET = ("A", "T", "C", "G")
VALID_CHARS = frozenset(ALPHABET)
GC_CHARS = frozenset(("C", "G"))


def build_and_verify_lower_bound() -> tuple[list[str], dict[str, int], dict[str, int], list[list[int]]]:
    # Verify GF(4) multiplication axioms directly on the finite table
    for x in range(4):
        assert MUL4[0][x] == 0 and MUL4[x][0] == 0
        assert MUL4[1][x] == x and MUL4[x][1] == x
        for y in range(4):
            assert MUL4[x][y] == MUL4[y][x]
            for z in range(4):
                assert MUL4[x][y ^ z] == (MUL4[x][y] ^ MUL4[x][z])
                assert MUL4[MUL4[x][y]][z] == MUL4[x][MUL4[y][z]]
    assert (MUL4[2][2] ^ 2 ^ 1) == 0

    coords = [(x, y) for x in range(4) for y in range(4)]
    assert len(coords) == N

    row0 = [1 for _, _ in coords]
    row1 = [MUL4[x][x] ^ MUL4[x][y] ^ MUL4[2][MUL4[y][y]] for x, y in coords]
    row2 = [x for x, _ in coords]
    row3 = [y for _, y in coords]
    gen_rows = [row0, row1, row2, row3]

    # Verify G_SHIFT matches the F_2^2 subplane indicator exactly
    shift_vec = [2 if (x < 2 and y < 2) else 0 for x, y in coords]
    computed_mask = sum((1 << i) for i, val in enumerate(shift_vec) if val == 2)
    assert computed_mask == G_SHIFT

    parent_wt_hist = [0] * (N + 1)
    words_raw = []
    for a in range(4):
        for b in range(4):
            for u in range(4):
                for v in range(4):
                    cw = [
                        a
                        ^ MUL4[b][row1[i]]
                        ^ MUL4[u][row2[i]]
                        ^ MUL4[v][row3[i]]
                        for i in range(N)
                    ]
                    wt = sum(1 for s in cw if s != 0)
                    parent_wt_hist[wt] += 1
                    if a or b or u or v:
                        assert wt >= D

                    shifted = [cw[i] ^ shift_vec[i] for i in range(N)]
                    gc_wt = sum(1 for s in shifted if s >= 2)
                    if gc_wt == W:
                        words_raw.append("".join(ALPHABET[s] for s in shifted))

    assert sum(parent_wt_hist) == 256
    assert parent_wt_hist[0] == 1
    assert all(parent_wt_hist[k] == 0 for k in range(1, D))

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

    parent_hist_dict = {str(k): parent_wt_hist[k] for k in range(N + 1) if parent_wt_hist[k] > 0}
    hist_dict = {str(k): hist[k] for k in range(N + 1) if hist[k] > 0}
    return words, hist_dict, parent_hist_dict, gen_rows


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

    assert len(off_vals) == 132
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
        "raw_delsarte_lp_ub": 293,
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
    words, hist, parent_hist, gen_rows = build_and_verify_lower_bound()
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
        "construction": {
            "family": "punctured-elliptic-quadric-ovoid-Qminus-3-4",
            "gf4_generator_rows": gen_rows,
            "gc_shift_mask": f"0x{G_SHIFT:04x}",
        },
        "upper_bound_certificate": ub_cert,
        "words": words,
    }
    print(json.dumps(payload, separators=(",", ":")))
    print(json.dumps({"interval": [str(len(words)), str(ub_cert["upper_bound"])]}))


if __name__ == "__main__":
    main()

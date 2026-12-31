"""Certify 21 <= A_4^GC(18, 14, 9) <= 28 with exact integer arithmetic.

Pure Python standard library (`json` only), zero floats, zero true division,
and explicit ValueError checks (immune to `python3 -O`).

Lower bound (>= 21):
  Explicitly embeds 21 distinct length-18 DNA words over {A, C, G, T}, each
  with exact GC-weight 9, and checks all 210 unordered pairs have Hamming
  distance at least 14. The first 18 words form a single orbit under the
  order-18 symmetry g(x) = complement(rotate_right_1(x)); the last 3 words
  extend that orbit to 21 codewords, beating the Gaborit-King (2010) bound
  20v (and unimproved in owhs/DNA_GC_codes_2026).

Upper bound (<= 28):
  Proves King's (2003) exact integer Plotkin bound directly at (18, 14, 9):
  if a code of size M = 29 existed, the ordered pairwise Hamming-distance sum
  would satisfy 29 * 28 * 14 <= 29^2 * 18 - sum_i (a_i^2 + t_i^2 + c_i^2 + g_i^2).
  Minimizing a_i^2 + t_i^2 + c_i^2 + g_i^2 over nonnegative integers with
  a_i + t_i = 29 - s_i, c_i + g_i = s_i, and sum_i s_i = 29 * 9 = 261 gives
  minimum agreement 18 * 211 = 3798, yielding the strict contradiction
  11368 > 11340 = 15138 - 3798.
"""
import json

TABLE = "GC"
N = 18
D = 14
W = 9
ALPHABET = ("A", "C", "G", "T")
GC_SET = ("C", "G")
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
PREVIOUS_GK_LOWER = 20
CLAIMED_UPPER = 28

CODEWORDS = [
    "ATCTCACTGCTGCAGGTT",
    "ATAGAGTGACGACGTCCA",
    "TTATCTCACTGCTGCAGG",
    "CAATAGAGTGACGACGTC",
    "GGTTATCTCACTGCTGCA",
    "TCCAATAGAGTGACGACG",
    "CAGGTTATCTCACTGCTG",
    "CGTCCAATAGAGTGACGA",
    "TGCAGGTTATCTCACTGC",
    "GACGTCCAATAGAGTGAC",
    "GCTGCAGGTTATCTCACT",
    "ACGACGTCCAATAGAGTG",
    "CTGCTGCAGGTTATCTCA",
    "TGACGACGTCCAATAGAG",
    "CACTGCTGCAGGTTATCT",
    "AGTGACGACGTCCAATAG",
    "CTCACTGCTGCAGGTTAT",
    "AGAGTGACGACGTCCAAT",
    "TCGCGAGAAAGCGATCTT",
    "GAGAGCACGCTAGAAAGA",
    "AATCTTTCTCGCACGTGC",
]


def hamming_distance(x, y):
    total = 0
    for idx in range(N):
        if x[idx] != y[idx]:
            total += 1
    return total


def rotate_right_complement(word):
    shifted = word[-1] + word[:-1]
    out = []
    for ch in shifted:
        out.append(COMPLEMENT[ch])
    return "".join(out)


def verify_lower_bound(words):
    count = len(words)
    if count <= PREVIOUS_GK_LOWER:
        raise ValueError(
            f"code size {count} does not strictly beat GK bound {PREVIOUS_GK_LOWER}"
        )
    seen = set()
    for idx, word in enumerate(words):
        if not isinstance(word, str) or len(word) != N:
            raise ValueError(f"word {idx} does not have length {N}")
        if word in seen:
            raise ValueError(f"duplicate codeword at index {idx}: {word}")
        seen.add(word)
        gc_count = 0
        for ch in word:
            if ch not in ALPHABET:
                raise ValueError(f"invalid base {ch!r} in word {idx}: {word}")
            if ch in GC_SET:
                gc_count += 1
        if gc_count != W:
            raise ValueError(
                f"word {idx} has GC weight {gc_count}, expected {W}: {word}"
            )

    pair_count = 0
    min_dist = N + 1
    for i in range(count):
        wi = words[i]
        for j in range(i + 1, count):
            dist = hamming_distance(wi, words[j])
            if dist < D:
                raise ValueError(
                    f"distance violation for pair ({i}, {j}): {dist} < {D}"
                )
            if dist < min_dist:
                min_dist = dist
            pair_count += 1

    expected_pairs = (count * (count - 1)) // 2
    if pair_count != expected_pairs:
        raise ValueError(f"pair count mismatch: {pair_count} != {expected_pairs}")

    # Informational algebraic structure check: first 18 words form one orbit
    # under right-cyclic-shift-by-1 composed with Watson-Crick complement.
    cur = words[0]
    orbit = []
    for _ in range(N):
        orbit.append(cur)
        cur = rotate_right_complement(cur)
    if cur != words[0]:
        raise ValueError("orbit generator did not return to start after 18 steps")
    if set(orbit) != set(words[:N]):
        raise ValueError("first 18 words do not match the Z_18 complement orbit")

    return count


def half_sq_min(k):
    a = k // 2
    b = k - a
    return a * a + b * b


def verify_upper_bound():
    m_test = CLAIMED_UPPER + 1
    # Exhaustively confirm hsq(k) achieves min(a^2 + b^2) for a + b = k.
    hsq_table = []
    for k in range(m_test + 1):
        best = k * k
        for a in range(k + 1):
            b = k - a
            val = a * a + b * b
            if val < best:
                best = val
        if best != half_sq_min(k):
            raise ValueError(f"hsq mismatch at k={k}: {best} != {half_sq_min(k)}")
        hsq_table.append(best)

    # Confirm g(s) = hsq(s) + hsq(M - s) is discretely convex on [0, M].
    g_table = []
    for s in range(m_test + 1):
        g_table.append(hsq_table[s] + hsq_table[m_test - s])
    for s in range(1, m_test):
        left_diff = g_table[s] - g_table[s - 1]
        right_diff = g_table[s + 1] - g_table[s]
        if right_diff < left_diff:
            raise ValueError(f"g(s) is not discretely convex at s={s}")

    # By discrete convexity, minimizing sum_{i=1}^N g(s_i) subject to
    # sum s_i = M * W and 0 <= s_i <= M puts coordinates at q and q + 1.
    total_gc = m_test * W
    q, r = divmod(total_gc, N)
    if q < 0 or q + (1 if r > 0 else 0) > m_test:
        raise ValueError("balanced allocation out of bounds")
    min_agree = (N - r) * g_table[q]
    if r > 0:
        min_agree += r * g_table[q + 1]

    # Ordered-pair Plotkin inequality:
    # M * (M - 1) * D <= M^2 * N - sum_i (a_i^2 + t_i^2 + c_i^2 + g_i^2)
    #                  <= M^2 * N - min_agree.
    lhs = m_test * (m_test - 1) * D
    rhs = m_test * m_test * N - min_agree
    if not (lhs > rhs):
        raise ValueError(
            f"Plotkin bound does not refute M={m_test}: lhs={lhs} <= rhs={rhs}"
        )
    return CLAIMED_UPPER


def main():
    lo = verify_lower_bound(CODEWORDS)
    hi = verify_upper_bound()
    if lo > hi:
        raise ValueError(f"inconsistent interval: lo={lo} > hi={hi}")
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()

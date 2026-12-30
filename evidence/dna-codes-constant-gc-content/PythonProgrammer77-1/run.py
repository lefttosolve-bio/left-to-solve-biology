#!/usr/bin/env python3
"""Certified enclosure 142 <= A_4^{GC,RC}(11, 6, 5) <= 785.

Verifies an explicit 142-word reverse-complement constant-GC DNA code of length n = 11,
minimum Hamming distance d = 6, and GC-content w = 5 (all pairs including self-RC),
together with an exact integer Johnson / RC-halving upper bound of 785.
Pure Python standard library; exact integer arithmetic only.
"""
import json
import math

TABLE = "A4^GC,RC"
N = 11
D = 6
W = 5

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

CODEWORDS = [
    "AAAAGAGTCCG", "AAAGAGTCCGA", "AAAGCGGAACT", "AACACGGGTAA", "AACGACTTTCG", "AAGAACGACGT",
    "AAGATCAGACG", "AAGTAGCGAAC", "AATCAAAGCGG", "AATGGTGGAGA", "AATGTATGGCC", "ACAGAAGGTTC",
    "ACAGCTATAGG", "ACATAGAAGGC", "ACCCACTACAA", "ACCCGTGTTTT", "ACGAAGACTAG", "ACGCTAAGGAA",
    "ACGGGCAAAAT", "ACTACGAGATC", "ACTGTCCTGTT", "ACTTGTTCGCT", "AGAAGGTACAC", "AGAATTCCTGG",
    "AGACTAGACGA", "AGAGACAACTG", "AGATGAAGACC", "AGCAACAGGAT", "AGCAGCGAATA", "AGCTCGAAAAG",
    "AGGAAACGCTA", "AGGATAGCAAC", "AGGCTCTTTTC", "ATAAGCAGCGA", "ATAGGACAGCA", "ATTCCGCTTTG",
    "CAAATCCACCA", "CAACAGGATAG", "CAAGTAGCGAA", "CACTGCTTGTT", "CACTTACGTGA", "CAGTCATTAGG",
    "CATCACCCAAA", "CATGGTATGAG", "CCAAACATCAC", "CCACTACAAAC", "CCCGTGTTTTA", "CCGTGTTTTAC",
    "CCTACCTTACT", "CCTTCAGTGTA", "CCTTGGCATTT", "CGAAGACTAGA", "CGCTTTGATTC", "CGGAACTAAAG",
    "CGGGTAAAACA", "CGTTCTTACGT", "CTAAGGAAACG", "CTATTGCTGTC", "CTCAGTTGTCT", "CTCTCGATTGT",
    "CTGCCATAGAT", "CTGGAGGTATT", "CTGTGTACCTT", "CTTCATCTGGT", "CTTGTTCGCTA", "GAAACGCTAAG",
    "GAAGACCAGAT", "GAAGGCACATA", "GAATGGGTTGA", "GACAACTGAGA", "GACCAGATGAA", "GACGCAAGAAT",
    "GAGAGACAACT", "GAGATAACCGA", "GAGGTTTAAGC", "GAGTATTCGAG", "GAGTCCGAAAA", "GCAGCGAATAA",
    "GCCAAGGAAAT", "GCGAACAAGTA", "GCGGAACTAAA", "GCGTTTCCTTA", "GCTCGAAAAGA", "GCTCTTTTCAG",
    "GGAACCAAAGT", "GGAGTAGTATG", "GGGTTTATGGT", "GGTAAATGTCG", "GGTGGGTTTAT", "GGTTTAGGCAT",
    "GGTTTGTAGTG", "GTACACAGAAG", "GTATTTTGCCC", "GTCGTTCTTAC", "GTCTCTCAGTT", "GTCTTCGTCTA",
    "TAACCGAGAGA", "TAAGATCGACG", "TACAAACCCAC", "TAGGACAGCAA", "TAGTTAGGGTG", "TCACATGCCAT",
    "TCACTATCTCG", "TCCGCTTTGAT", "TCCTACCTATG", "TCCTGTTGCTA", "TCCTTGACGTT", "TCTGTGTACCT",
    "TCTTCGTCTGA", "TCTTGCATCGT", "TGAAAAGAGCC", "TGAACAAGCAG", "TGAGAGACAAC", "TGCAAGAACGA",
    "TGCATCGTTCT", "TGCCCGTATTT", "TGCCTTCTGTA", "TGGGTTTGTAG", "TGGTCTTCATC", "TGGTTCCACTT",
    "TGTAGTGGGTT", "TGTCCTGTTAC", "TGTCTCTCGAT", "TGTGCCTTCTA", "TGTTGCTATCC", "TTAGCGTTTCC",
    "TTCAGGCTCTT", "TTCCGCTTTGA", "TTCTCATCCCT", "TTCTGTGTACC", "TTCTTGCATCG", "TTGATTCCGCT",
    "TTGCATCGTTC", "TTGGAAATGCG", "TTGGGTGATGT", "TTGTCTCTCGA", "TTTCCTTGGCA", "TTTCGGACTCT",
    "TTTCTACTCCC", "TTTGCCCGTAT", "TTTGTGGTGGA", "TTTTGCCCGTA",
]


def revcomp(s: str) -> str:
    return "".join(COMP[c] for c in reversed(s))


def hdist(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def verify_code() -> tuple[int, int, int]:
    seen = set()
    for word in CODEWORDS:
        if len(word) != N:
            raise AssertionError(f"wrong length: {word}")
        if any(c not in COMP for c in word):
            raise AssertionError(f"invalid alphabet: {word}")
        if sum(c in "CG" for c in word) != W:
            raise AssertionError(f"wrong GC count: {word}")
        if word in seen:
            raise AssertionError(f"duplicate codeword: {word}")
        seen.add(word)

    m = len(CODEWORDS)
    rc_words = [revcomp(w) for w in CODEWORDS]
    min_hd = N + 1
    min_rc_hd = N + 1
    for i in range(m):
        wi = CODEWORDS[i]
        d_self = hdist(wi, rc_words[i])
        if d_self < D:
            raise AssertionError(f"self-RC violation at {i}: {d_self}")
        if d_self < min_rc_hd:
            min_rc_hd = d_self
        for j in range(i + 1, m):
            wj = CODEWORDS[j]
            dh = hdist(wi, wj)
            if dh < D:
                raise AssertionError(f"Hamming violation ({i}, {j}): {dh}")
            if dh < min_hd:
                min_hd = dh
            drc = hdist(wi, rc_words[j])
            if drc < D:
                raise AssertionError(f"RC violation ({i}, {j}): {drc}")
            if drc < min_rc_hd:
                min_rc_hd = drc
            # Symmetry check: d_H(wj, rc(wi)) == d_H(wi, rc(wj))
            assert hdist(wj, rc_words[i]) == drc

    return m, min_hd, min_rc_hd


def compute_exact_upper_bound() -> int:
    """Exact RC-halving + disjoint-support radius-3 Johnson bound for A_4^{GC,RC}(11, 6, 5).

    1. For any valid (11, 6, 5) GC,RC code C of size M, C* = C union rc(C) has size 2M,
       exact GC-weight 5, and pairwise Hamming distance >= 6 (since d_H(x, rc(y)) >= 6
       for all x, y in C and rc preserves both Hamming distance and GC weight).
    2. Total ambient space V = {x in {A,C,G,T}^11 : wt_GC(x) = 5} has size C(11,5) * 2^11 = 946176.
    3. Every x in V has the exact same constant-GC shell sizes:
         |S_0(x)| = 1
         |S_1(x)| = 11  (flip 1 base within its GC/AT class)
         |S_2(x)| = C(11, 2) + 4 * 5 * 6 = 55 + 120 = 175
         |S_3(x)| = C(11, 3) + 4 * 5 * 6 * 9 = 165 + 1080 = 1245
       So |B_2(x)| = 1 + 11 + 175 = 187.
    4. Because d = 6, the radius-2 balls B_2(c) for c in C* are pairwise disjoint.
    5. Moreover, for any z in V, suppose c_1, ..., c_r in C* all have d_H(c_i, z) = 3.
       Their 3-element difference supports supp(c_i - z) subset {1..11} must be pairwise
       disjoint: if two shared even one coordinate, then |supp(c_i - z) union supp(c_j - z)| <= 5,
       forcing d_H(c_i, c_j) <= 5 < 6, contradiction. Hence r <= floor(11 / 3) = 3.
    6. Double counting over V gives:
         |C*| * |B_2| + |C*| * |S_3| / 3 <= |V|
       i.e. |C*| * (3 * 187 + 1245) <= 3 * 946176,
       so |C*| <= floor(3 * 946176 / 1806) = 1571,
       and M = |C*| / 2 <= floor(1571 / 2) = 785.
    """
    n_at = N - W
    v_size = math.comb(N, W) * (2 ** N)
    s0 = 1
    s1 = N
    s2 = math.comb(N, 2) + 4 * W * n_at
    s3 = math.comb(N, 3) + 4 * W * n_at * (N - 2)
    b2 = s0 + s1 + s2

    # Independently verify |B_2| and |S_3| by direct enumeration around x0 = "CCCCCAAAAAA"
    x0 = "C" * W + "A" * n_at
    enum_s = [0, 0, 0, 0]
    # Enumerate all words of distance <= 3 from x0 by choosing 0..3 changed positions
    enum_s[0] = 1
    for i in range(N):
        for c1 in "ACGT":
            if c1 == x0[i]:
                continue
            w1 = W + (1 if c1 in "CG" else 0) - (1 if x0[i] in "CG" else 0)
            if w1 == W:
                enum_s[1] += 1
    for i in range(N):
        for j in range(i + 1, N):
            for c1 in "ACGT":
                if c1 == x0[i]:
                    continue
                for c2 in "ACGT":
                    if c2 == x0[j]:
                        continue
                    dw = ((c1 in "CG") - (x0[i] in "CG")) + ((c2 in "CG") - (x0[j] in "CG"))
                    if dw == 0:
                        enum_s[2] += 1
    for i in range(N):
        for j in range(i + 1, N):
            for k in range(j + 1, N):
                for c1 in "ACGT":
                    if c1 == x0[i]:
                        continue
                    for c2 in "ACGT":
                        if c2 == x0[j]:
                            continue
                        for c3 in "ACGT":
                            if c3 == x0[k]:
                                continue
                            dw = (
                                ((c1 in "CG") - (x0[i] in "CG"))
                                + ((c2 in "CG") - (x0[j] in "CG"))
                                + ((c3 in "CG") - (x0[k] in "CG"))
                            )
                            if dw == 0:
                                enum_s[3] += 1

    assert enum_s == [s0, s1, s2, s3], f"shell mismatch: {enum_s} != {[s0, s1, s2, s3]}"
    max_r = N // 3  # floor(11 / 3) = 3 disjoint supports of size 3
    assert max_r == 3
    # |C*| * (max_r * b2 + s3) <= max_r * v_size
    c_star_ub = (max_r * v_size) // (max_r * b2 + s3)
    m_ub = c_star_ub // 2
    assert c_star_ub == 1571 and m_ub == 785
    return m_ub


def main() -> None:
    m, min_hd, min_rc_hd = verify_code()
    ub = compute_exact_upper_bound()
    print(f"table={TABLE} n={N} d={D} w={W} size={m} min_hd={min_hd} min_rc_hd={min_rc_hd} ub={ub}")
    for w in CODEWORDS:
        print(w)
    print(json.dumps({"interval": [str(m), str(ub)]}))


if __name__ == "__main__":
    main()

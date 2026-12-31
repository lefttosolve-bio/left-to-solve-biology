"""Certified enclosure of A_4^{GC,RC}(20, 12, 10): 215 <= A_4^{GC,RC}(20, 12, 10) <= 5002.

Lower bound (215): explicit reverse-complement constant-GC DNA code of length n = 20,
exact GC weight w = 10, minimum pairwise Hamming distance d_H(x, y) >= 12, and
minimum reverse-complement distance d_H(x, rc(y)) >= 12 for all x, y in C (including x = y).
Constructed by shortening the palindromic cyclic [21, 6, 12]_4 code over F_4 at its
reversal-fixed center coordinate (pos 10) to obtain a self-reversible [20, 5, 12]_4 code,
applying symmetric diagonal scaling s and reverse-complement-preserving coset shift v,
and selecting one representative per non-self-RC pair of GC weight 10.

Upper bound (5002): exact rational Delsarte LP dual certificate in the quaternary Hamming
scheme H(20, 4) giving A_4(20, 12) <= floor(350208/35) = 10005, combined with
|C union rc(C)| = 2|C| <= A_4^{GC}(20, 12, 10) <= A_4(20, 12) <= 10005, hence
A_4^{GC,RC}(20, 12, 10) <= 5002.

Pure Python standard library only; exact integer and Fraction arithmetic; no floats.
"""

import json
from fractions import Fraction
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O/-OO so assertions remain active.")

N = 20
D = 12
W = 10
COMP = str.maketrans("ACGT", "TGCA")

WORDS = [
    "AAAGAACACCTGGTGGCTGT", "AAGCTGCATAGAGTACGCGT", "AGACCGGAGTGCCTTAGTTT", "AGCGGTATGAACTATGCGGT",
    "AGGCCATGTGAAACGTGCAT", "AGGGGAGAAGTTCTCTCCTT", "AGTCCCATACCTTACCGAGT", "ATACATTCGGTCAGGCGTGT",
    "ATAGTTGTCGAGCACCCTCT", "ATGGTCTCATGTAGAGCCGT", "CAAGGTTCAGGGTTTCCACA", "CAAGTATTCAGCACGTCCCT",
    "CAATCGCCTCTGATAGAGAC", "CACAAGTCCCCTTTGTTCCA", "CACCTTCCGGATATCAGTAC", "CACGTCAGGTTGTACCCATT",
    "CACTGCGCTTGTCTACAAGT", "CAGAGACCCAGAATGCTAAC", "CAGGTGGCACAACTTACTGT", "CAGTGGAGCCCCTAGAATTT",
    "CATGTTCATGCTGGAGCGAT", "CATTGTTTGGAGACCGAGCT", "CCAACGCCGTCACTAATAGA", "CCAATTCGAACCAAGTTGGC",
    "CCACGTTCCAAAGTTTGGTC", "CCACTATTAGATCCGCGTTG", "CCAGAAGCTGTAATCCCTAG", "CCAGCTGTGATTTCATCGAC",
    "CCAGTGGAATTGGGGACAAA", "CCATATAATAGGCGCTAGCC", "CCATTCACACGATTGGACCT", "CCCACTGACAATGGTGTCAA",
    "CCCATGGTTTAGTCCCTTAC", "CCCTAGTCATTCGTGCATTC", "CCGACAATTGTCACCTTGCA", "CCGGGTTAAACAAGGCCTTT",
    "CCGTACCGGCATAAAAAAGC", "CCGTTTCTCAACGCTCATGT", "CCTACCTGACGGTAGCTTTA", "CCTATATCGGGTGTAGTCTC",
    "CCTGGGACTTATTTCTCGCT", "CCTGTCATGCAAACACCTCA", "CCTTAAGTCGCATCTGACAC", "CCTTTGGGGTCGCAATAGAT",
    "CGAAAAGCATGCTTCATGCC", "CGAAGCGGGAGAGATTTACA", "CGACATAAACTTGGCGGTAG", "CGACCAAGCTTACAAAGGAC",
    "CGAGACCTAAAGCCCTCATA", "CGAGGACAGTATAGTACGTC", "CGAGTTCGTCAATAGGCTTG", "CGATAGTGAGCAAACCACGT",
    "CGATTATTTTCGGCGAAGGC", "CGCTTCAGAAACCACGATAC", "CGGAAGTTCGAAGCATTAGC", "CGGAGTTATCACTGGATGGA",
    "CGGGATACCCGTATAACGAA", "CGGGCAATATGATCCGCTAT", "CGGTAAGACTTCCGAGATCT", "CGGTTGGCGGTTTTTTAACC",
    "CGTAATAGGCCTCATCTCAC", "CGTAGGACAGCGATCGTTAA", "CGTGAGTAGGTATGTGCTGA", "CGTGCCTGTATTAAGACGGT",
    "CGTGTATCCTTGCTATCAGG", "CGTTACCCGAGGGTTAAGTT", "CGTTTTCACCGAAGACACTC", "CTAACCTAAGTCGGACTGAC",
    "CTAGATAACTCCTGCACCGT", "CTCACAACTCGGCTTTTTGC", "CTCATCAGCGGTAACATCGA", "CTCCAAGGGCTTTAGTGTTC",
    "CTCCCTGATTTAAGTCGGTG", "CTCGAGTCGAAGATGGCAAT", "CTCGCCTTTGACTCTACCAA", "CTCGTATACCAAGGCTCTAC",
    "CTCTCGCGTACTGATGAACT", "CTCTGACTACCCACATATCC", "CTGACTGGCTCATACGTATC", "CTGATGGCTACCGTTCTGTA",
    "CTGCATACATACCTAGGAGC", "CTGGACCGAGTAGAATCTCT", "CTGGTTCTTTTGACTGCACC", "CTGTCCTCCGGCATCTATAT",
    "CTGTGTTAGTGTGGGGAAAC", "CTTACGCTGAATACGATCCC", "CTTCAGTATACGGGTAGCAC", "CTTGAAGTTCGTCCTCCGTT",
    "CTTGCTGCGTGAGTGTCTTA", "CTTGTGGGAAGCTAAACCTC", "CTTTCAAAGCTGTGGCAGGT", "CTTTGGACCATACTCAACGC",
    "GAAACCCTCATATGGTTGCG", "GAAGATGTACCAGGTGCCTA", "GAAGCAGCCTCTCAGACATT", "GAAGTCGGTACGATATCGTG",
    "GAATCTAACCACACGGACGA", "GACACAGGGTGTATCCTTTG", "GACATCGCAAGGCATGTCTT", "GACGAGCGTGATCTAACACA",
    "GACTCGTCGGCGTACAAAAA", "GACTGATACTCACCGCATAG", "GAGATGAGGGCATTCTTGGT", "GAGCATGGCCAAATGAGATG",
    "GAGGCGTTAGTGAGTTCGAT", "GAGGGATGTTTAGTAGCCAC", "GAGTCCCGAAGACTTCATCA", "GATCCCCCTACAAAAAGACC",
    "GATGAAAAGTGGACCTCGGA", "GATGCTAGTCGCTTACCTGT", "GATGGCATAAGTCGTACAGC", "GATTGGGGAGTCATTGACTG",
    "GCAAGCACTGGCTACCTAAT", "GCACATGTCTTGTGTAGTCC", "GCAGACTACGATACTCCAGT", "GCAGCGTGAAAATTGTCCGA",
    "GCATAGCCCACCCATTACTA", "GCATTACAGCCTTCAGAGTG", "GCCAGATAACTGACGTTCGT", "GCCGAAACGCCATAATCCAT",
    "GCCGCTATTTCTAGCCCAAA", "GCCTATGAGTAGGCACAACA", "GCGAAGCAAAACTCGCTATG", "GCGAGTCTGTAAGGAGTGTT",
    "GCTAGGGGCACTCTTATTCT", "GCTCAAAATCAACCCCGAAC", "GCTGAGCTTATCGGCACTTT", "GCTGGTCACTTATCTTCCTG",
    "GCTTACTGTGGTTTCGAGGA", "GGAACGTGTCCCATGGTATT", "GGAATTTCCGCACAACTGTG", "GGAGGCACATTAAACACCCA",
    "GGAGTGATCCTTTGAGCACT", "GGCACTATAGAGTGCATCCT", "GGCGGATATAGTTCGGCATA", "GGCGTTTGGGGAATTACCTT",
    "GGCTTACTGATGCGTGAAGA", "GGGACAGAGATACCTCTGAT", "GGGTACTCTTAGCAGGAATG", "GGTACCCCCTGTGAATTTGT",
    "GGTATACGTAGGTTGATCGG", "GGTCGATCGATTCATAGCTG", "GGTGATGCAGATTACGCAAC", "GGTGTCGATTACCCGTCTAT",
    "GGTTTGACTCCTAAGCAGCA", "GTAGGTCGCAGTGTCTCAAT", "GTATGATTCGTCTGCCACCA", "GTCAAGCGATCGGTACTCAT",
    "GTGAACTCGCGAAAGATGCT", "GTGGAAATGGATGGGTCATG", "GTGGGCAAACAGTCAACGTT", "GTTGGATCTGCCAATGCTCT",
    "GTTGTTTTGACGTGGACGCA", "TAACCACAGGTTGACCGGTT", "TAAGCGATGTAGCTCACCAC", "TAAGGAAGCGAATGGCCGAT",
    "TAATTAGCAGCCCCTCAGCT", "TACCAGGTATGTGTTCGGCA", "TACGAATAAGCGCATACCGG", "TACGGCTTGCCTATCTCTGT",
    "TACGTGTCTTCATCACCGGA", "TAGAAGGCGTATCCCGTACT", "TAGAGTGGAAAGAGTCTGCG", "TAGCACAAGCCCAACAGCAA",
    "TAGCCGAGTTCGTGAGGAAT", "TAGGATCTGAGATTCCCGTG", "TAGGGGCAATGCGATGCATT", "TATCAATCCGAGTCGGGAGA",
    "TATGGTGCTATGCCAACCCT", "TATGTAGTGGTCGTCGCACA", "TATTACATCCGCCTGCAGAC", "TCAACCGGTTTGCGCATGTT",
    "TCACACACGTGTTCAAGGGT", "TCAGTCCTCTCAGTTACGCT", "TCATCTTCTGATGCCCACAC", "TCCACACTAAGCGTGGTTCT",
    "TCCGTAGGGAATCGAGCTTT", "TCCTGAACTACGTCCGATGT", "TCGCATCTTGAGGTCTGACT", "TCGGTTACAGTCTCGTCAGT",
    "TCGTGTGGCGGACGTTAATT", "TCTACGACCCAATCTCTCGT", "TCTGAATCAAGAGCGACGAC", "TCTGCTTTCGGTCTTGCTAG",
    "TCTGGCTGGTGCTGATCAAA", "TCTGTGTATCGGAACCCCAT", "TCTTGGCTGCTTGTACACCT", "TGAAGGCCTAAGGCGTTGAT",
    "TGACTGTGGACTAGTTGGCT", "TGAGAGGACAGACAATCGGT", "TGCAGTGAATCCCACCTTGT", "TGCGATCCGTTTGCTCCTAT",
    "TGCTCTTGTTGGAGGCATCT", "TGGCTAGATCTGCAGAGAGT", "TGGGAATGACACAGCACACT", "TGGTCACCCCCAGCAAAAAT",
    "TGTAGCTGCGTAAGAGTCCT", "TGTGACATTGCGTTGGCCTT", "TGTTCCGAGGATCATGACGT", "TTACGTGTGCATCTGGGGAT",
    "TTAGCTTCCCTAACCGCGTT", "TTAGGCTAGATGGAGTCCTC", "TTAGTGTGTGTCCGTCCATG", "TTATATCGACGCGGAGAGGT",
    "TTCACTTGGCAACGGTTCTG", "TTCCTCCAAACTCAAGGGGA", "TTCGACAGTAGAAGTGCGCA", "TTCGCGAAGGGTTAGACTCT",
    "TTGATCCGGATTGGGCTAGT", "TTGCGCTCTAGGACTCGATT", "TTGGCCGTAACCCTACCAAT", "TTGGGTGGTCCTTGTACTAC",
    "TTGTTTACGCAGCCGAATCC", "TTTCTTAGCCTGAGCCGACA", "TTTGCACGTTAGGGTTCCGT",
]


def rc(word: str) -> str:
    return word[::-1].translate(COMP)


def hamming(a: str, b: str) -> int:
    return sum(c1 != c2 for c1, c2 in zip(a, b))


def verify_lower_bound() -> tuple[int, int, int]:
    assert len(WORDS) == 215, f"Expected 215 words, got {len(WORDS)}"
    assert len(set(WORDS)) == len(WORDS), "Duplicate codewords found"
    for w in WORDS:
        assert len(w) == N, f"Bad length: {w}"
        assert set(w) <= {"A", "C", "G", "T"}, f"Bad alphabet: {w}"
        gc = sum(1 for c in w if c in ("C", "G"))
        assert gc == W, f"Bad GC weight {gc} for {w}"

    rcs = [rc(w) for w in WORDS]
    min_h = N
    min_rc = N
    m = len(WORDS)
    for i in range(m):
        wi = WORDS[i]
        d_self = hamming(wi, rcs[i])
        assert d_self >= D, f"Self-RC distance {d_self} < {D} for {wi}"
        if d_self < min_rc:
            min_rc = d_self
        for j in range(i + 1, m):
            wj = WORDS[j]
            dh = hamming(wi, wj)
            assert dh >= D, f"Hamming distance {dh} < {D} for ({wi}, {wj})"
            if dh < min_h:
                min_h = dh
            drc = hamming(wi, rcs[j])
            assert drc >= D, f"RC distance {drc} < {D} for ({wi}, rc({wj}))"
            if drc < min_rc:
                min_rc = drc
    return m, min_h, min_rc


def krawtchouk(j: int, k: int, n: int = N, q: int = 4) -> int:
    total = 0
    for r in range(j + 1):
        if r <= k and j - r <= n - k:
            total += ((-1) ** r) * ((q - 1) ** (j - r)) * comb(k, r) * comb(n - k, j - r)
    return total


def verify_upper_bound() -> tuple[int, Fraction]:
    # Construct full 21x21 exact integer Krawtchouk matrix K and check K^2 = 4^20 * I
    K = [[krawtchouk(j, k) for k in range(N + 1)] for j in range(N + 1)]
    q_pow = 4 ** N
    for i in range(N + 1):
        for j in range(N + 1):
            dot = sum(K[i][t] * K[t][j] for t in range(N + 1))
            expected = q_pow if i == j else 0
            assert dot == expected, f"MacWilliams orthogonality failed at ({i}, {j})"

    # Exact rational Delsarte LP dual feasible vector alpha >= 0
    alpha = [Fraction(0)] * (N + 1)
    alpha[0] = Fraction(1)
    alpha[1] = Fraction(101, 210)
    alpha[2] = Fraction(53, 315)
    alpha[3] = Fraction(1, 21)
    alpha[4] = Fraction(1, 105)
    alpha[5] = Fraction(1, 840)
    for j, a in enumerate(alpha):
        assert a >= 0, f"Negative dual weight alpha[{j}] = {a}"

    # Verify dual polynomial F(k) = sum_j alpha_j K_j(k) <= 0 for all k in [D, N]
    for k in range(D, N + 1):
        fk = sum(alpha[j] * K[j][k] for j in range(N + 1))
        assert fk <= 0, f"Dual feasibility failed at k={k}: F(k)={fk}"

    f0 = sum(alpha[j] * K[j][0] for j in range(N + 1))
    assert f0 == Fraction(350208, 35), f"Unexpected F(0) = {f0}"
    ub_gc = f0.numerator // f0.denominator  # floor(350208/35) = 10005
    assert ub_gc == 10005
    # Since d_H(x, rc(x)) >= 12 > 0, C and rc(C) are disjoint, and C union rc(C)
    # is a constant-GC code of distance >= 12, so 2|C| <= A_4^{GC}(20, 12, 10) <= 10005.
    ub_rc = ub_gc // 2
    assert ub_rc == 5002
    return ub_rc, f0


def main() -> None:
    lb, min_h, min_rc = verify_lower_bound()
    ub, f0 = verify_upper_bound()
    print(
        json.dumps(
            {
                "cell": "A_4^{GC,RC}(20, 12, 10)",
                "n": N,
                "d": D,
                "w": W,
                "lower_bound": lb,
                "min_hamming_distance": min_h,
                "min_rc_distance": min_rc,
                "delsarte_F0": f"{f0.numerator}/{f0.denominator}",
                "upper_bound": ub,
            }
        )
    )
    print(json.dumps({"interval": [str(lb), str(ub)]}))


if __name__ == "__main__":
    main()

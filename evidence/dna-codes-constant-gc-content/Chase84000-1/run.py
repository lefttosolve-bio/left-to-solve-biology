"""Exact determination A_4^{GC}(19, 15, 9) = 19 (Gaborit-King Table 1).

Certifies both the lower bound >= 19 (an explicit 19-word cyclic equidistant
constant-GC code over {A, C, G, T}) and the matching upper bound <= 19 (exact
integer column-agreement DP refuting M = 20). Pure Python standard library,
exact integer arithmetic only.
"""
import json
import sys

N = 19
D = 15
W = 9

WORDS = [
    "AATGCCGCTTACTTGAGAC",
    "ACAATGCCGCTTACTTGAG",
    "ACTTGAGACAATGCCGCTT",
    "AGACAATGCCGCTTACTTG",
    "ATGCCGCTTACTTGAGACA",
    "CAATGCCGCTTACTTGAGA",
    "CCGCTTACTTGAGACAATG",
    "CGCTTACTTGAGACAATGC",
    "CTTACTTGAGACAATGCCG",
    "CTTGAGACAATGCCGCTTA",
    "GACAATGCCGCTTACTTGA",
    "GAGACAATGCCGCTTACTT",
    "GCCGCTTACTTGAGACAAT",
    "GCTTACTTGAGACAATGCC",
    "TACTTGAGACAATGCCGCT",
    "TGAGACAATGCCGCTTACT",
    "TGCCGCTTACTTGAGACAA",
    "TTACTTGAGACAATGCCGC",
    "TTGAGACAATGCCGCTTAC",
]


def verify_lower_bound() -> int:
    if len(WORDS) != 19 or len(set(WORDS)) != 19:
        sys.exit("duplicate or wrong word count")
    alphabet = set("ACGT")
    for w in WORDS:
        if len(w) != N:
            sys.exit(f"wrong length: {w}")
        if not (set(w) <= alphabet):
            sys.exit(f"invalid alphabet: {w}")
        if sum(1 for c in w if c in "CG") != W:
            sys.exit(f"wrong GC weight: {w}")
    for i in range(len(WORDS)):
        wi = WORDS[i]
        for j in range(i + 1, len(WORDS)):
            wj = WORDS[j]
            dist = sum(1 for a, b in zip(wi, wj) if a != b)
            if dist < D:
                sys.exit(f"distance violation: {wi} vs {wj} -> {dist}")
    return len(WORDS)


def min_agreements_dp(m: int, n: int, w: int) -> int:
    """Exact minimum number of pairwise coordinate agreements over all n-column
    histograms (a_p, t_p, c_p, g_p) with a_p+t_p+c_p+g_p = m and sum(c_p+g_p) = m*w.
    """
    # Exact minimum column agreements for each possible GC count g in 0..m
    col_min = [None] * (m + 1)
    for g in range(m + 1):
        best = None
        at = m - g
        for c_cnt in range(g + 1):
            g_cnt = g - c_cnt
            gc_ag = c_cnt * (c_cnt - 1) // 2 + g_cnt * (g_cnt - 1) // 2
            for a_cnt in range(at + 1):
                t_cnt = at - a_cnt
                ag = gc_ag + a_cnt * (a_cnt - 1) // 2 + t_cnt * (t_cnt - 1) // 2
                if best is None or ag < best:
                    best = ag
        col_min[g] = best

    target_gc = m * w
    dp = {0: 0}
    for _ in range(n):
        ndp = {}
        for tot, val in dp.items():
            for g in range(m + 1):
                nt = tot + g
                if nt > target_gc:
                    break
                nv = val + col_min[g]
                prev = ndp.get(nt)
                if prev is None or nv < prev:
                    ndp[nt] = nv
        dp = ndp
    return dp[target_gc]


def verify_upper_bound(m_forbidden: int) -> int:
    min_ag = min_agreements_dp(m_forbidden, N, W)
    max_allowed = (N - D) * (m_forbidden * (m_forbidden - 1) // 2)
    if not (min_ag > max_allowed):
        sys.exit(f"upper bound failed: min_ag={min_ag} <= max_allowed={max_allowed}")
    return m_forbidden - 1


def main() -> None:
    lo = verify_lower_bound()
    hi = verify_upper_bound(20)
    if lo != 19 or hi != 19:
        sys.exit(f"unexpected interval [{lo}, {hi}]")
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()

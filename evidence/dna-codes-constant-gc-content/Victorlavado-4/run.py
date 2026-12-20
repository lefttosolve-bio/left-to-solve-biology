"""Certified enclosure of A_4^GC(17, 13, 8): an explicit code of 26 words and an exact upper bound (ordinary constant-GC table, no reverse-complement condition).

Problem: https://lefttosolve.com/biology/p/dna-codes-constant-gc-content

Lower bound: the 26 literal words below are checked directly (length, alphabet, GC weight,
distinctness, every pairwise Hamming distance).

Upper bound: an exhaustive integer certificate for a Johnson-type column argument.
  Lemma. Let K words of a code with parameters (n, d, w) carry the same letter L in one column.
  Delete that column. The K shortened words have GC weight w' = w - [L in {C,G}], and two of them
  agree in at most n - d - 1 of the remaining n - 1 columns. A column in which the K words show the
  letters A, T, C, G with multiplicities (a, t, c, g) contains C(a,2)+C(t,2)+C(c,2)+C(g,2) agreeing
  pairs and c + g letters of {C, G}. Hence a necessary condition is the existence of n - 1 histograms
  with   sum of (c + g) = K * w'   and   sum of agreeing pairs <= (n - d - 1) * C(K, 2).
  min_agreements() minimises the number of agreeing pairs exactly over all such choices
  (all histograms, dynamic programme over the columns), so such a group of K words is excluded
  by exhaustion whenever the minimum exceeds the cap.
  If no K_GC words share a letter of {C, G} in a column, each column holds at most 2 * (K_GC - 1)
  letters of {C, G}; a code of size M has exactly M * w of them, so M <= 2 n (K_GC - 1) / w.
  In the same way M <= 2 n (K_AT - 1) / (n - w).

Standard library only, exact integer arithmetic, no floats. Runs in well under a second.
"""
import json
import sys
from math import comb

N, D, W = 17, 13, 8

WORDS = """
AAGGTTCATAAACGGGC
ACCGGATGCACATACTT
ACTTTCACGCTGCATGT
AGCTTGGGTTAGACATG
AGGAGTTTACGGTCTAC
ATATCCTTGAATGGCCG
CAACCTCGATCAGATAG
CATCGCTGTGTTAGGTA
CATGAGATGACGGTATC
CCAGTTGTCATCACTCA
CGGTTATCAGCACTACA
CTGGACGAAGAGAACAT
CTTACACTCCGAAGAGT
GAATGTGAGGCTTCAGT
GACCTGCTTCTCTTCAT
GCCAATAGTCGTGAACA
GGTCAACAGTAGTGTCA
GTACTCTACTGCCAATC
GTAGCGACACAATCGTA
GTTGGAGCTAGTCTTAG
TATAGGAACTTACCCCG
TCCTCAAATGCCAGTAC
TCGAACCCAATCTGATG
TGAAAGTGCGACGTTGT
TGGCCTACGTGTATCTT
TTCCAAGTATTTGCGGC
""".split()


def fail(msg):
    print("CHECK FAILED: " + msg)
    sys.exit(1)


def check_code(words):
    """Verify the witness and return its pairwise distance histogram."""
    if len(set(words)) != len(words):
        fail("duplicate words")
    for x in words:
        if len(x) != N:
            fail("wrong length: " + x)
        if any(ch not in "ACGT" for ch in x):
            fail("bad alphabet: " + x)
        if sum(ch in "CG" for ch in x) != W:
            fail("wrong GC weight: " + x)
    hist = {}
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            dist = sum(1 for p, q in zip(words[i], words[j]) if p != q)
            if dist < D:
                fail("distance %d between %s and %s" % (dist, words[i], words[j]))
            hist[dist] = hist.get(dist, 0) + 1
    return hist


def min_agreements(K, cols, gc_total):
    """Exact minimum, over all ways to give each of `cols` columns a histogram (a, t, c, g) with
    a + t + c + g = K, such that the c + g values sum to gc_total, of the total number of agreeing
    pairs sum C(a,2) + C(t,2) + C(c,2) + C(g,2). Returns None if gc_total cannot be met."""
    best = {}  # best[s] = fewest agreeing pairs in one column having exactly s letters in {C, G}
    for a in range(K + 1):
        for t in range(K + 1 - a):
            for c in range(K + 1 - a - t):
                g = K - a - t - c
                pairs = comb(a, 2) + comb(t, 2) + comb(c, 2) + comb(g, 2)
                s = c + g
                if s not in best or pairs < best[s]:
                    best[s] = pairs
    dp = {0: 0}  # dp[total GC letters so far] = fewest agreeing pairs
    for _ in range(cols):
        nxt = {}
        for tot, val in dp.items():
            for s, pairs in best.items():
                key = tot + s
                if key <= gc_total and (key not in nxt or val + pairs < nxt[key]):
                    nxt[key] = val + pairs
        dp = nxt
    return dp.get(gc_total)


def refuted(K, letter_is_gc):
    """True if no K words of an (N, D, W) code can share one letter of the given class in a column."""
    w_short = W - (1 if letter_is_gc else 0)
    need = min_agreements(K, N - 1, K * w_short)
    cap = (N - D - 1) * comb(K, 2)
    return need is None or need > cap, need, cap


def upper_bound():
    """Smallest refuted multiplicities give the bound; any larger group contains a refuted one."""
    report = {}
    bounds = []
    for is_gc, name, weight in ((True, "GC", W), (False, "AT", N - W)):
        K = 2
        while True:
            ok, need, cap = refuted(K, is_gc)
            if ok:
                break
            K += 1
            if K > 4 * len(WORDS) + 8:
                fail("no refutation found")
        report[name] = {"refuted_multiplicity": K, "min_agreeing_pairs": need, "pair_cap": cap}
        bounds.append((2 * N * (K - 1)) // weight)
    return min(bounds), report


hist = check_code(WORDS)
lower = len(WORDS)
upper, report = upper_bound()
print(json.dumps({"table": "GC", "n": N, "d": D, "w": W, "words": WORDS,
                  "distance_histogram": {str(k): hist[k] for k in sorted(hist)},
                  "upper_certificate": report, "lower": lower, "upper": upper}))
if upper < lower:
    fail("inconsistent bounds")
print(json.dumps({"interval": [str(lower), str(upper)]}))

"""Certified enclosure of A_4^{GC,RC}(19, 14, 9): an explicit reverse-complement code of 19 words and an
exact upper bound (second Gaborit-King table: constant GC-content and the reverse-complement condition).

Problem: https://lefttosolve.com/biology/p/dna-codes-constant-gc-content

Lower bound. The 19 literal words below are checked directly: length, alphabet, GC weight, distinctness,
Hamming distance d(x, y) >= 14 for every pair of distinct words, and d(x, rc(y)) >= 14 for ALL ordered
pairs (x, y), including x = y, where rc reverses the word and exchanges A<->T and C<->G.

Upper bound. Two steps, both in exact integer arithmetic.
  (1) If C satisfies the conditions with M words, then C together with rc(C) is an ordinary constant-GC
      code with 2M words: rc keeps the GC weight and all distances, d(x, rc(y)) >= d > 0 shows that no
      word of rc(C) lies in C and gives the mixed distances. Hence A^{GC,RC}(n,d,w) <= floor(A^{GC}(n,d,w)/2).
  (2) A^{GC}(n,d,w) <= UB(n,d,w), the smallest of three numbers:
      (a) Johnson step on a letter of {C,G}: the words with a fixed letter of {C,G} in a fixed column, with
          that column deleted, form a code with parameters (n-1, d, w-1), so there are at most
          UB(n-1,d,w-1) of them; a column then holds at most 2*UB(n-1,d,w-1) letters of {C,G}, and a code
          of M words has exactly M*w such letters in n columns: M <= floor(2n*UB(n-1,d,w-1)/w).
      (b) the same on {A,T}: M <= floor(2n*UB(n-1,d,w)/(n-w)).
      (c) column counting (tried only if 4d > 3n, for K <= 150): K words of an (n,d,w) code agree pairwise
          in at most n-d columns; a column with letter multiplicities (a,t,c,g) holds
          C(a,2)+C(t,2)+C(c,2)+C(g,2) agreeing pairs and c+g letters of {C,G}. If the exact minimum of
          the number of agreeing pairs over all n-tuples of histograms with GC total K*w exceeds
          (n-d)*C(K,2), no K words exist and M <= K-1.
      Base cases: UB = 1 if d > n (two distinct words are at distance at most n), UB = 0 if w < 0 or w > n.

Standard library only, no floats, no randomness, no input files.
"""
import json
import sys
from functools import lru_cache
from math import comb

N, D, W = 19, 14, 9

WORDS = """
AAAGCGACCATAGTGACCA
AAGCGACCAAATAGTGACC
ACCAAAGCGATGACCATAG
ACGTCCTGTCCTGCTAAAT
ACTATGGTCTGCTTTGGTC
AGATTTAGCGAGGACGTAC
AGCAGATTTGACGTACAGG
AGCGACCAAACATAGTGAC
ATGGTCACTTGTCGCTTTG
CACTATGGTTCTTTGGTCG
CAGATTTAGGGGACGTACA
CCAAAGCGAAGTGACCATA
CGTCCTGTACTCTGCTAAA
CTGTACGTCCTAAATCTGC
GATTTAGCAGCAGGACGTA
GCGACCAAAACCATAGTGA
GGGGGGGGGTAAAAAAAAA
GTCCTGTACCATCTGCTAA
TAGCAGATTGCGTACAGGA
""".split()

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def fail(msg):
    print("CHECK FAILED: " + msg)
    sys.exit(1)


def revcomp(x):
    return "".join(COMPLEMENT[ch] for ch in reversed(x))


def hamming(x, y):
    return sum(1 for p, q in zip(x, y) if p != q)


def check_code(words):
    """Verify the witness; return the histograms of d(x,y), x<y, and of d(x, rc(y)) over all ordered pairs."""
    if len(set(words)) != len(words):
        fail("duplicate words")
    for x in words:
        if len(x) != N:
            fail("wrong length: " + x)
        if any(ch not in "ACGT" for ch in x):
            fail("bad alphabet: " + x)
        if sum(ch in "CG" for ch in x) != W:
            fail("wrong GC weight: " + x)
    direct, crossed = {}, {}
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            dist = hamming(words[i], words[j])
            if dist < D:
                fail("distance %d between %s and %s" % (dist, words[i], words[j]))
            direct[dist] = direct.get(dist, 0) + 1
    for x in words:
        for y in words:
            dist = hamming(x, revcomp(y))
            if dist < D:
                fail("distance %d between %s and the reverse complement of %s" % (dist, x, y))
            crossed[dist] = crossed.get(dist, 0) + 1
    return direct, crossed


@lru_cache(maxsize=None)
def column_best(K):
    """best[s] = fewest agreeing pairs in one column of K letters having exactly s letters in {C, G}."""
    best = {}
    for a in range(K + 1):
        for t in range(K + 1 - a):
            for c in range(K + 1 - a - t):
                g = K - a - t - c
                pairs = comb(a, 2) + comb(t, 2) + comb(c, 2) + comb(g, 2)
                s = c + g
                if s not in best or pairs < best[s]:
                    best[s] = pairs
    return best


def min_agreements(K, cols, gc_total):
    """Exact minimum of the total number of agreeing pairs over all choices of one histogram per column
    (cols columns, K letters each) whose numbers of letters in {C, G} sum to gc_total. None if impossible."""
    best = column_best(K)
    dp = {0: 0}
    for _ in range(cols):
        nxt = {}
        for tot, val in dp.items():
            for s, pairs in best.items():
                key = tot + s
                if key <= gc_total and (key not in nxt or val + pairs < nxt[key]):
                    nxt[key] = val + pairs
        dp = nxt
    return dp.get(gc_total)


@lru_cache(maxsize=None)
def counting_bound(n, d, w):
    """K - 1 for the first K <= 150 refuted by column counting, or None (bound (c); only if 4d > 3n)."""
    if 4 * d <= 3 * n:
        return None
    for K in range(2, 151):
        need = min_agreements(K, n, K * w)
        if need is None or need > (n - d) * comb(K, 2):
            return K - 1
    return None


@lru_cache(maxsize=None)
def UB(n, d, w):
    """Upper bound on the size of an ordinary constant-GC code of length n, distance d, GC weight w."""
    if w < 0 or w > n:
        return 0
    if d > n:
        return 1
    candidates = [4 ** n]
    cb = counting_bound(n, d, w)
    if cb is not None:
        candidates.append(cb)
    if w > 0:
        candidates.append((2 * n * UB(n - 1, d, w - 1)) // w)
    if n - w > 0:
        candidates.append((2 * n * UB(n - 1, d, w)) // (n - w))
    return min(candidates)


direct, crossed = check_code(WORDS)
lower = len(WORDS)
gc_upper = UB(N, D, W)
upper = gc_upper // 2
print(json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "words": WORDS,
                  "distance_histogram": {str(k): direct[k] for k in sorted(direct)},
                  "revcomp_distance_histogram": {str(k): crossed[k] for k in sorted(crossed)},
                  "ordinary_gc_upper": gc_upper,
                  "johnson_inputs": {"UB(%d,%d,%d)" % (N - 1, D, W - 1): UB(N - 1, D, W - 1),
                                     "UB(%d,%d,%d)" % (N - 1, D, W): UB(N - 1, D, W)},
                  "lower": lower, "upper": upper}))
if upper < lower:
    fail("inconsistent bounds")
print(json.dumps({"interval": [str(lower), str(upper)]}))

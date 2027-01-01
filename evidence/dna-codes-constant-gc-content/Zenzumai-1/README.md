# 81 words for the reverse-complement cell (n, d, w) = (13, 8, 6)

**Result.** 81 <= A_4^{GC,RC}(13, 8, 6) <= 383.

The new part is the lower bound, 81. The upper bound is the one of pull request #984, re-derived here. The exact value remains open.

| Source for A_4^{GC,RC}(13, 8, 6) | Lower bound |
| --- | ---: |
| Limbachiya, Rao, Gupta (2016), [Table XII](https://arxiv.org/pdf/1607.00266) | 62 |
| [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026) (`GCRC_n13_d8`) | 67 |
| Pull request #984 (mrcoven94) | 79 |
| This contribution | **81** |

On 1 January 2027, a search of the DNA-code pull requests of this repository (open and closed) found no value above 79 for this cell. The literature check was not exhaustive.

## Credit

The search started from the 79-word code of **pull request #984 by mrcoven94**. This code derives directly from it: 47 of the 81 words are shared, up to reverse complement.

## How the code was found

The search ran over all C(13, 6) * 2^13 = 14,057,472 words of length 13 with 6 letters C or G, keeping for each word the number of conflicts with the current code.

1. The code of #984 is maximal: no word can be added to it. It is not rigid, though: 140 words outside the code conflict with only one of its words.
2. A plateau walk swaps a codeword for a word whose only conflict is that codeword (the size does not change), with a short tabu list and rare random moves, and adds any word that becomes free. It reached 80 words, then 81, within a few seconds.
3. A second method, a tabu search at fixed size that removes conflicts one at a time, also reached 81 words from the same start, with a different code.

Longer runs of both methods did not find 82 words. This does not show that 81 is optimal.

## Error analysis

`run.py` uses integers and strings only, so there is no rounding. It does not depend on the search: it rechecks the explicit list.

**Lower bound.** For the 81 listed words it checks the length, the alphabet, exactly 6 letters C or G, the absence of duplicates, d(x, y) >= 8 for all x != y, and d(x, revcomp(y)) >= 8 for all x, y, including x = y. Each word is listed as the smaller, in alphabetical order, of itself and its reverse complement; this changes none of the conditions.

**Upper bound.** Write A(n, 8, w) for the ordinary constant-GC maximum.

- *A(10, 8, 4) <= 12.* Suppose 13 such words exist. Two distinct words agree in at most 2 positions, so the agreements over all ordered pairs, equal pairs included, number at most 13\*10 + 13\*12\*2 = 442. That number is also the sum, over positions and letters, of the squared letter counts. The 52 letters C/G fall into 20 buckets, which gives at least 140; the 78 letters A/T fall into 20 buckets, which gives at least 306. The total is at least 446 > 442, a contradiction.
- *Shortening.* The words with a fixed letter at a fixed position, with that position removed, form a shorter code with the same distance. Counting over A/T letters gives 7 A(11, 8, 4) <= 22\*12, so A(11, 8, 4) <= 37. Counting over C/G letters gives 5 A(12, 8, 5) <= 24\*37, so A(12, 8, 5) <= 177, and 6 A(13, 8, 6) <= 26\*177, so A(13, 8, 6) <= 767.
- *Reverse complement.* Since d(x, revcomp(y)) >= 8 for all x, y in C, the sets C and revcomp(C) are disjoint and their union is an ordinary code. Hence 2|C| <= 767 and |C| <= 383.

## Tools

The search programs (C) were written and run by an AI agent, Claude Fable 5.2. The code was then rechecked by separately written programs, including one by Claude Opus 5.6, which also prepared these files.

Reproduce with `python3 -I run.py` (Python 3.12, standard library, under a second).

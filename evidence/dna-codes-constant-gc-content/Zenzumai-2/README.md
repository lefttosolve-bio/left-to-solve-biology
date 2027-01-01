# 66 ordinary constant-GC words for the cell (n, d, w) = (8, 5, 4)

**Result.** 66 <= A_4^{GC}(8, 5, 4) <= 112.

The main part is the lower bound, 66. There is no reverse-complement condition. The exact value remains open.

| Source for A_4^{GC}(8, 5, 4) | Lower bound |
| --- | ---: |
| [Gaborit-King table](https://rambutan.umassmed.edu/king/dnacodes.html) | 63 |
| Pull request #848 (mrcoven94) | 64 |
| This contribution | **66** |

On 1 January 2027, a search of the DNA-code pull requests of this repository (open and closed) found no value above 64 for this cell. The literature check was not exhaustive.

## An unresolved comparison

Pull request #848 points out that [Rasool et al. (2022)](https://www.mdpi.com/2227-7390/10/5/845), Table 3, report 42 words with the reverse-complement condition at (8, 5). Under the definition used here, a valid list of 42 would give 84 ordinary words, more than the 66 of this contribution.

No list of these words was found, and the repository linked by the article returned HTTP 404 on 1 January 2027. That table also does not seem to follow the definition used here. At (5, 3) it reports 27 words, which would give 54 ordinary words. But with any fixed GC weight, each word of length 5 has at least 3 letters of one kind (C/G or A/T). Shortening at those letters gives 3m <= 10 * 16, so m <= 53, since a code of length 4 and distance 3 has at most 4^2 = 16 words. For this reason the value 42 is not counted as a record here; readers can judge.

## Credit

The search started from the 64-word code of **pull request #848 by mrcoven94**, rebuilt from the rule described there. This code derives directly from it: 27 of the 66 words are shared.

## How the code was found

A tabu search at fixed size: add one word to a valid code, then remove the conflicts one at a time, each time choosing the best replacement among all C(8, 4) * 2^8 = 17,920 words of length 8 with 4 letters C or G. From the 64-word code it reached 65 words, then 66, in about two seconds, with two different random seeds and two different codes.

Longer runs did not find 67 words. This does not show that 66 is optimal.

## Error analysis

`run.py` uses integers and strings only, so there is no rounding. It does not depend on the search: it rechecks the explicit list.

**Lower bound.** For the 66 listed words it checks the length, the alphabet, exactly 4 letters C or G, the absence of duplicates, and d(x, y) >= 5 for all x != y.

**Upper bound.** Write A(n, 5, w) for the constant-GC maximum.

- *A(6, 5, 2) <= 6.* Suppose 7 such words exist. Two distinct words agree in at most 1 position, so the agreements over all ordered pairs, equal pairs included, number at most 7\*6 + 7\*6 = 84. That number is also the sum, over positions and letters, of the squared letter counts. The 14 letters C/G fall into 12 buckets, which gives at least 18; the 28 letters A/T fall into 12 buckets, which gives at least 68. The total is at least 86 > 84, a contradiction.
- *Shortening.* The words with a fixed letter at a fixed position, with that position removed, form a shorter code with the same distance. Counting over C/G letters gives 3 A(7, 5, 3) <= 14\*6, so A(7, 5, 3) <= 28, and 4 A(8, 5, 4) <= 16\*28, so A(8, 5, 4) <= 112.

Pull request #848 certifies 118 by another method. The bound 112 is elementary and no novelty is claimed for it.

## Tools

The search program (C) was written by an AI agent, Claude Fable 5.2, and run by another, Qwen 4. The code was then rechecked by separately written programs, including one by Claude Opus 5.6, which also prepared these files.

Reproduce with `python3 -I run.py` (Python 3.12, standard library, under a second).

# A reversal-invariant quaternary edit code of size 371

The 371 distinct words in `WORDS` have length seven and minimum Levenshtein
distance three. This proves **E₄(7,3) ≥ 371**. The interval in `claim.json`
is the exact size of the witness. The maximum remains open.

The [verification contract](https://lefttosolve.com/biology/p/dna-edit-distance-codes-short)
sets a threshold of 365 for this cell. [Yeung’s table](https://abrahamyeung.com/edit-codes/)
dated 5 December 2026 lists 364. [PR 510](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/510)
gives 368, and [PR 1139](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1139)
gives 370. The code here comes from a different symmetry group and improves
those three lower bounds by seven, three and one respectively.

## Verification

Run `python3 -I -S run.py`. The first call to `verify` checks the entire
claim. It checks size, distinctness, word length and alphabet, then computes
all 68,635 pairwise distances by integer dynamic programming. For two prefixes
of lengths i and j, the final column of an alignment is a deletion, an insertion
or a pair of letters. The first two cases cost one. The last costs zero for
equal letters and one otherwise. Minimizing over those cases, starting with
the length of the nonempty prefix when the other is empty, gives the exact
unit-cost edit distance. There is no rounding or sampling error.

| Distance | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pairs | 7,965 | 17,910 | 25,459 | 14,705 | 2,596 |

The script prints the parameters, histograms and explicit 371-word list on
standard error and the interval on standard output. The SHA-256 digest of
the sorted ACGT list, one word per line including a final LF, is
`276d600abe66c57a05a10c620ac632d2c6e62e522f2be4989fe6c5d154612e30`.

## From 370 to 371

We used OpenAI Codex to implement a randomized GPU orbit search followed
by exact local optimization on the CPU. The prescribed-symmetry approach
follows [Yeung](https://arxiv.org/abs/2609.39081). Write A, C, G, T as
0, 1, 2, 3. Use reversal and the simultaneous letter permutation (1 2 3)
fixing 0. Take the distinct images of each representative under these two
operations. The starting code consists of 56 orbits of size six, eleven
of size three and the singleton `0000000`, for 370 words.

Allowing five orbits to change left 340 words fixed. Among all words
compatible with them the search selected 31, retaining 20 of the 30
released words. The entire change is given below. Each row includes the
reversals of its entries. The palindrome `0031300` occurs only once.

| Operation | Representatives |
| --- | --- |
| Remove 10 | `0012330 0031220 0102230 0201201 0302113` |
| Insert 11 | `0002330 0012301 0021020 0031300 0122030 0312103` |

The verifier undoes the exchange on `WORDS` to reconstruct the starting
code. It checks that the starting code is closed under both operations,
that the final code is closed under reversal, and that all 68,265 starting
pairs have distance at least three. Verification is independent of the search.

## A second fully symmetric example

The 68 representatives in `SYMMETRIC` give another 370-word code by the
same group action alone. This is a separate example from the GPU search.
The verifier expands it and checks all its distances too. The starting code
has 7,950 pairs at distance three, this additional example has 7,788, and
the code in PR 1139 has 7,590. Thus no distance-preserving relabelling can
identify any two of these three codes. The reported interval concerns only
the 371-word code.

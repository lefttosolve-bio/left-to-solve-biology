# 26 ordinary constant-GC words at (17, 13, 8)

**Result.** $26 \le A_4^{\mathrm{GC}}(17,13,8) \le 45$, certified interval `["26", "45"]`.

This is the cell $n = 17$, $d = 13$, $w = \lfloor 17/2 \rfloor = 8$ of the first
[Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (ordinary constant-GC codes, no
reverse-complement condition) of the
[problem](https://lefttosolve.com/biology/p/dna-codes-constant-gc-content).
The new part is the lower bound: an explicit code of 26 words, two more than the table.

| Source for $A_4^{\mathrm{GC}}(17,13,8)$ | Lower bound |
| --- | ---: |
| Gaborit–King table (23 June 2010), entry `24 v` | 24 |
| [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026) (Oct 2026) | no entry for this cell |
| #1207 (same author, 19 December 2026) | 25 |
| this submission | **26** |

When this was prepared (20 December 2026) the only open pull request of this repository on this cell was
#1207, by the same author, with 25 words; this submission supersedes it.
The exact value stays open. The upper bound 45 is not new: it is the Johnson-type bound of
King (Electron. J. Combin. 10, 2003, R33) for this cell, recomputed here from scratch so that the
program prints a complete enclosure.

## The code

```text
AAGGTTCATAAACGGGC ACCGGATGCACATACTT ACTTTCACGCTGCATGT
AGCTTGGGTTAGACATG AGGAGTTTACGGTCTAC ATATCCTTGAATGGCCG
CAACCTCGATCAGATAG CATCGCTGTGTTAGGTA CATGAGATGACGGTATC
CCAGTTGTCATCACTCA CGGTTATCAGCACTACA CTGGACGAAGAGAACAT
CTTACACTCCGAAGAGT GAATGTGAGGCTTCAGT GACCTGCTTCTCTTCAT
GCCAATAGTCGTGAACA GGTCAACAGTAGTGTCA GTACTCTACTGCCAATC
GTAGCGACACAATCGTA GTTGGAGCTAGTCTTAG TATAGGAACTTACCCCG
TCCTCAAATGCCAGTAC TCGAACCCAATCTGATG TGAAAGTGCGACGTTGT
TGGCCTACGTGTATCTT TTCCAAGTATTTGCGGC
```

Every word has length 17 and exactly eight letters in {C, G}. Of the 325 unordered pairs,
274 are at Hamming distance 13, 33 at distance 14 and 18 at distance 15.

## What run.py checks (lower bound)

`run.py` holds the 26 words as literal strings and checks, with plain string comparisons:
no duplicates, length 17, alphabet {A, C, G, T}, exactly eight letters of {C, G} in every word, and
Hamming distance at least 13 for all 325 pairs. Any failure stops the program with exit status 1
before an interval is printed. This is all that the lower bound 26 rests on.

## Upper bound 45 (exact integer certificate)

Suppose $K$ words of a code with parameters $(n,d,w)$ carry the same letter $L$ in one column.
Delete that column. The shortened words have GC weight $w' = w - [L \in \{C,G\}]$ and length
$n-1$, and two of them agree in at most $n-d-1$ of the remaining columns, because they already
agree in the deleted one and differ in at least $d$ places. Count agreeing pairs column by column:
a column in which the $K$ words show A, T, C, G with multiplicities $(a,t,c,g)$ contains
$\binom a2+\binom t2+\binom c2+\binom g2$ agreeing pairs and $c+g$ letters of {C, G}. So there must be
$n-1$ histograms with

$$\sum (c+g) = K\,w' \qquad\text{and}\qquad \sum \Bigl[\tbinom a2+\tbinom t2+\tbinom c2+\tbinom g2\Bigr] \le (n-d-1)\tbinom K2 .$$

`min_agreements` computes the exact minimum of the left sum of agreeing pairs under the first
condition: it lists all histograms of total $K$, keeps for each value of $c+g$ the fewest agreeing
pairs, and combines the 16 columns by a dynamic programme over the running GC total. For
$(17,13,8)$ it prints

| Letter class of $L$ | $K$ | Required GC total | Minimum agreeing pairs | Cap $(n-d-1)\binom K2$ |
| --- | ---: | ---: | ---: | ---: |
| {A, T} | 13 | 104 | 240 | 234 |
| {C, G} | 12 | 84 | 204 | 198 |

so no 13 words share an A or a T in a column (a larger group would contain 13 such words). Every
column therefore holds at most $2\cdot 12 = 24$ letters of {A, T}. A code of $M$ words has exactly
$9M$ such letters in its 17 columns, hence $9M \le 17\cdot 24 = 408$ and $M \le 45$. The {C, G}
row gives the weaker $8M \le 17 \cdot 22$, $M \le 46$; the program takes the minimum.

All arithmetic is exact integer arithmetic (`math.comb`, integer division by a positive integer
for the final floor). There are no floats, no randomness and no input files.

## Reproduction

```text
python -I run.py
```

Python 3.12, standard library only. The first output line is a JSON record with the parameters,
the words, the distance histogram and the numbers of the upper certificate; the last line is

```json
{"interval": ["26", "45"]}
```

Run time is well under one second on one core, memory a few megabytes.

## References and tools

Gaborit–King table (link above) for the entry 24; King, *Bounds for DNA codes with constant GC-content*,
Electron. J. Combin. 10 (2003), R33, for the Johnson-type bound.
Prepared with Claude Code (Anthropic, model claude-fable-5-2). `run.py` is self-contained.

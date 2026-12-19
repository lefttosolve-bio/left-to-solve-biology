# 26 ordinary constant-GC words at (13, 10, 6)

**Result.** $26 \le A_4^{\mathrm{GC}}(13,10,6) \le 33$, certified interval `["26", "33"]`.

This is the cell $n = 13$, $d = 10$, $w = \lfloor 13/2 \rfloor = 6$ of the first
[Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (ordinary constant-GC codes, no
reverse-complement condition) of the
[problem](https://lefttosolve.com/biology/p/dna-codes-constant-gc-content).
The new part is the lower bound: an explicit code of 26 words.

| Source for $A_4^{\mathrm{GC}}(13,10,6)$ | Lower bound |
| --- | ---: |
| Gaborit–King table (23 June 2010), entry `20 l` | 20 |
| [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026) (`GC_n13_d10`, Oct 2026) | 21 |
| this submission | **26** |

When this was prepared (19 December 2026) no open pull request of this repository claimed this cell.
The exact value stays open. The upper bound 33 is not new: it is the Johnson-type bound of
King (Electron. J. Combin. 10, 2003, R33) for this cell, recomputed here from scratch so that the
program prints a complete enclosure.

## The code

```text
AACTGCCATCTTG AAGATCTGATCCC ACACAAGAAAGCG ACTAGTGCTGCAA
AGCCCTTTGACTT AGGAAGAAGCAGA ATTGCCAGCAAAG CACGCTACATTGA
CAGCACATTGGAT CCAGATTGTCATC CGGTTTGACATAC CTAATCCCGAGTA
CTTTGAGTGCACT GAAACTCACGACT GATTAGGGCTGTA GCCAAACTGTTAC
GGTCTAACAGATC GTCGTGTAACGAT GTGCGATGTATGA TAACGGTCGTAAG
TCCTTCTTCGAGA TCGGGAAACTCTT TGATCACGACCAA TGTGTTCTTTGCG
TTCTAGACTACCC TTGACGGTAGTTG
```

Every word has length 13 and exactly six letters in {C, G}. Of the 325 unordered pairs,
309 are at Hamming distance 10 and 16 at distance 12; no other distance occurs.

## What run.py checks (lower bound)

`run.py` holds the 26 words as literal strings and checks, with plain string comparisons:
no duplicates, length 13, alphabet {A, C, G, T}, exactly six letters of {C, G} in every word, and
Hamming distance at least 10 for all 325 pairs. Any failure stops the program with exit status 1
before an interval is printed. This is all that the lower bound 26 rests on.

## Upper bound 33 (exact integer certificate)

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
pairs, and combines the 12 columns by a dynamic programme over the running GC total. For
$(13,10,6)$ it prints

| Letter class of $L$ | $K$ | Required GC total | Minimum agreeing pairs | Cap $(n-d-1)\binom K2$ |
| --- | ---: | ---: | ---: | ---: |
| {A, T} | 10 | 60 | 96 | 90 |
| {C, G} | 9 | 45 | 75 | 72 |

so no 10 words share an A or a T in a column (a larger group would contain 10 such words). Every
column therefore holds at most $2\cdot 9 = 18$ letters of {A, T}. A code of $M$ words has exactly
$7M$ such letters in its 13 columns, hence $7M \le 13\cdot 18 = 234$ and $M \le 33$. The {C, G}
row gives the weaker $6M \le 13 \cdot 16$, $M \le 34$; the program takes the minimum.

All arithmetic is exact integer arithmetic (`math.comb`, integer division by a positive integer
for the final floor). There are no floats, no randomness and no input files.

## Reproduction

```text
python -I run.py
```

Python 3.12, standard library only. The first output line is a JSON record with the parameters,
the words, the distance histogram and the numbers of the upper certificate; the last line is

```json
{"interval": ["26", "33"]}
```

Run time is well under one second on one core, memory a few megabytes.

## References and tools

Gaborit–King table (link above) for the entry 20; King, *Bounds for DNA codes with constant GC-content*,
Electron. J. Combin. 10 (2003), R33, for the Johnson-type bound; the owhs repository for the value 21.
Prepared with Claude Code (Anthropic, model claude-fable-5-2). `run.py` is self-contained.

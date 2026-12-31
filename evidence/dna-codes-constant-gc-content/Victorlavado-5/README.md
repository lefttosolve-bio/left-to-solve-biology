# 19 reverse-complement constant-GC words at (19, 14, 9)

**Result.** $19 \le A_4^{\mathrm{GC,RC}}(19,14,9) \le 50$, certified interval `["19", "50"]`.

This is the cell $n = 19$, $d = 14$, $w = \lfloor 19/2 \rfloor = 9$ of the second
[Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) of the
[problem](https://lefttosolve.com/biology/p/dna-codes-constant-gc-content): every word has exactly nine
letters in {C, G}, distinct words are at Hamming distance at least 14, and $d_H(x, \overline{y}^{R}) \ge 14$
for all words $x, y$ of the code, including $x = y$, where $\overline{y}^{R}$ is the reverse complement.
The new part is the lower bound, one word more than the table.

| Source for $A_4^{\mathrm{GC,RC}}(19,14,9)$ | Lower bound |
| --- | ---: |
| Gaborit–King table (23 June 2010), entry `18 v` | 18 |
| [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026) (Oct 2026) | no entry for this cell |
| this submission | **19** |

When this was prepared (20 December 2026) no open pull request of this repository claimed this cell;
#759 concerns the ordinary cell $A_4^{\mathrm{GC}}(19,14,9)$. The exact value stays open, and the gap to
the upper bound is large.

## The code

```text
AAAGCGACCATAGTGACCA AAGCGACCAAATAGTGACC ACCAAAGCGATGACCATAG
ACGTCCTGTCCTGCTAAAT ACTATGGTCTGCTTTGGTC AGATTTAGCGAGGACGTAC
AGCAGATTTGACGTACAGG AGCGACCAAACATAGTGAC ATGGTCACTTGTCGCTTTG
CACTATGGTTCTTTGGTCG CAGATTTAGGGGACGTACA CCAAAGCGAAGTGACCATA
CGTCCTGTACTCTGCTAAA CTGTACGTCCTAAATCTGC GATTTAGCAGCAGGACGTA
GCGACCAAAACCATAGTGA GGGGGGGGGTAAAAAAAAA GTCCTGTACCATCTGCTAA
TAGCAGATTGCGTACAGGA
```

Each word is the lexicographically smaller member of its pair $\{x, \overline{x}^{R}\}$. Among the 171
pairs of distinct words the distances are 14 (101 pairs), 15 (49) and 16 (21). Among
the 361 ordered pairs $(x, y)$ the distances $d_H(x, \overline{y}^{R})$ are 14 (194), 15 (91), 16 (66),
17 (9) and 19 (1).

## What run.py checks (lower bound)

`run.py` holds the 19 words as literal strings and checks with plain string operations: no
duplicates, length 19, alphabet {A, C, G, T}, exactly nine letters of {C, G} per word, distance at
least 14 for all 171 unordered pairs, and distance at least 14 between $x$ and the reverse complement
of $y$ for all $19^2 = 361$ ordered pairs, the 19 pairs with $x = y$ included. Any failure ends the
program with exit status 1 before an interval is printed. The lower bound 19 rests on this alone.

## Upper bound 50 (exact integer arithmetic)

**Step 1.** If $C$ satisfies the conditions and has $M$ words, then $C \cup \overline{C}^{R}$ is an
ordinary constant-GC code with $2M$ words: the reverse complement keeps the GC weight and all
distances, and $d_H(x, \overline{y}^{R}) \ge 14 > 0$ shows both that the two halves are disjoint and
that mixed pairs are far apart. So $A_4^{\mathrm{GC,RC}}(n,d,w) \le \lfloor A_4^{\mathrm{GC}}(n,d,w)/2 \rfloor$.

**Step 2.** The function `UB(n, d, w)` bounds $A_4^{\mathrm{GC}}(n,d,w)$ by the smallest of:

* (a) $\lfloor 2n\,\mathrm{UB}(n-1,d,w-1)/w \rfloor$. The words with a fixed letter of {C, G} in a fixed
  column, with that column deleted, form a code with parameters $(n-1,d,w-1)$. A column therefore
  holds at most $2\,\mathrm{UB}(n-1,d,w-1)$ letters of {C, G}, and $M$ words contain exactly $Mw$ such
  letters in $n$ columns.
* (b) $\lfloor 2n\,\mathrm{UB}(n-1,d,w)/(n-w) \rfloor$, the same argument for {A, T}.
* (c) Column counting, used only when $4d > 3n$. $K$ words of a code agree pairwise in at most $n-d$
  columns. A column with letter multiplicities $(a,t,c,g)$ contains
  $\binom a2+\binom t2+\binom c2+\binom g2$ agreeing pairs and $c+g$ letters of {C, G}.
  `min_agreements` computes the exact minimum of the number of agreeing pairs over all $n$-tuples of
  histograms with GC total $Kw$ (all histograms of total $K$, then a dynamic programme over the
  columns). If it exceeds $(n-d)\binom K2$, no $K$ words exist, so the size is at most $K-1$. The
  program tries $K = 2, \dots, 150$ and uses the first refuted $K$, if there is one.

Base cases: a code with $d > n$ has at most one word, and there is no word with $w < 0$ or $w > n$.
These are the Johnson-type bounds of King (Electron. J. Combin. 10, 2003, R33) together with a
Plotkin-type count; nothing here is new. For this cell the program prints
$\mathrm{UB}(18,14,8) = 24$ and $\mathrm{UB}(18,14,9) = 28$, hence
$A_4^{\mathrm{GC}}(19,14,9) \le \min(\lfloor 38\cdot 24/9\rfloor, \lfloor 38\cdot 28/10\rfloor) = 101$,
the same value as the upper end of #759, and $A_4^{\mathrm{GC,RC}}(19,14,9) \le 50$.

Only integers occur (`math.comb`, integer floor division by a positive integer). There are no
floats, no randomness and no input files.

## Reproduction

```text
python -I run.py
```

Python 3.12, standard library only. The first output line is a JSON record with the parameters, the
words, both distance histograms and the numbers of the upper bound; the last line is

```json
{"interval": ["19", "50"]}
```

Run time is a few seconds on one core.

## References and tools

Gaborit–King table (link above) for the entry 18; King, *Bounds for DNA codes with constant GC-content*,
Electron. J. Combin. 10 (2003), R33, for the Johnson-type bounds. Prepared with Claude Code (Anthropic,
model claude-fable-5-2). `run.py` is self-contained.

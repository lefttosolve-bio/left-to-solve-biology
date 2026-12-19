# New lower bound: $A_4^{mathrm{GC,RC}}(18, 12, 9) ge 56$

**Result.** $56 le A_4^{mathrm{GC,RC}}(18, 12, 9) le 450$, certified interval `["56", "450"]`.

This strictly improves the open reverse-complement cell $(n, d, w) = (18, 12, 9)$ in the second
[Gaborit–King DNA code table](https://rambutan.umassmed.edu/king/dnacodes.html)
(`Lower bounds for A_4^{GC,RC}(n,d,w)`, last updated 23 June 2010), where row $n = 18$, column
$d = 12$ is listed as `49 v` (and remains 49 in Aboluion–Smith–Perkins 2012, Table 8, and was not
updated in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026)).

| Source for $A_4^{mathrm{GC,RC}}(18, 12, 9)$ | Lower bound |
| --- | ---: |
| Gaborit–King table (23 June 2010), entry `49 v` | 49 |
| Aboluion–Smith–Perkins (2012), Table 8 | 49 |
| This submission | **56** |

## 1. Construction and verification ($A_4^{mathrm{GC,RC}}(18, 12, 9) ge 56$)

The 56 codewords are extracted from a constant-GC weight-9 coset slice of a monomial-scaled,
reverse-invariant $[18, 4, 12]_4$ extension of the elliptic quadric (ovoid) code $Q^-(3, 4)$ over
$mathbb{F}_4$, followed by independent-set selection on the reverse-complement conflict graph.

`run.py` stores all 56 words explicitly and verifies directly using exact string and integer
operations that:
- all 56 words are distinct,
- every word has length 18 over `{A, C, G, T}`,
- every word has exactly 9 letters in `{C, G}`,
- all $inom{56}{2} = 1540$ unordered pairs $(x, y)$ satisfy $d_H(x, y) ge 12$, and
- all $56^2 = 3136$ pairs $(x, y)$ (including $x = y$) satisfy $d_H(x, mathrm{rc}(y)) ge 12$.

## 2. Upper bound ($A_4^{mathrm{GC,RC}}(18, 12, 9) le 450$)

Since adjoining reverse complements produces $2|C|$ distinct words of length 18, GC weight 9, and
pairwise Hamming distance $ge 12$, we have $A_4^{mathrm{GC,RC}}(18, 12, 9) le lfloor A_4^{mathrm{GC}}(18, 12, 9)/2 floor$.
`run.py` recomputes King's (2003, Theorem 2) exact integer Johnson recursion seeded by the exact
column-agreement Plotkin bound, giving $A_4^{mathrm{GC}}(18, 12, 9) le 900$ and therefore
$A_4^{mathrm{GC,RC}}(18, 12, 9) le 450$.

## 3. Error analysis

All checks and bounds in `run.py` use Python arbitrary-precision exact integers and exact character
comparisons, with zero floating-point arithmetic, zero randomization, and zero external dependencies.
The enclosure `["56", "450"]` is exact.

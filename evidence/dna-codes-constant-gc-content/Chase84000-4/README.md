# New lower bound: $A_4^{\mathrm{GC,RC}}(15, 10, 7) \ge 40$

**Result.** $40 \le A_4^{\mathrm{GC,RC}}(15, 10, 7) \le 218$, certified interval `["40", "218"]`.

This strictly improves the open reverse-complement cell $(n, d, w) = (15, 10, 7)$ in the second
[Gaborit–King DNA code table](https://rambutan.umassmed.edu/king/dnacodes.html)
(`Lower bounds for A_4^{GC,RC}(n,d,w)`, last updated 23 June 2010), where row $n = 15$, column
$d = 10$ is listed as `37 v` (and remains 37 in Aboluion–Smith–Perkins 2012, Table 8, and was not
updated in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026)).

| Source for $A_4^{\mathrm{GC,RC}}(15, 10, 7)$ | Lower bound |
| --- | ---: |
| Gaborit–King table (23 June 2010), entry `37 v` | 37 |
| Aboluion–Smith–Perkins (2012), Table 8 | 37 |
| This submission | **40** |

## 1. Construction and verification ($A_4^{\mathrm{GC,RC}}(15, 10, 7) \ge 40$)

The 40 codewords are extracted from a constant-GC weight-7 coset slice of a monomial-scaled, reverse-invariant $[15, 4, 10]_4$ twice-punctured elliptic quadric (ovoid) code over $\mathbb{F}_4$, followed by independent-set selection on the reverse-complement conflict graph.

`run.py` stores all 40 words explicitly and verifies directly using exact string and integer
operations that:
- all 40 words are distinct,
- every word has length 15 over `{A, C, G, T}`,
- every word has exactly 7 letters in `{C, G}`,
- all $\binom{40}{2} = 780$ unordered pairs $(x, y)$ satisfy $d_H(x, y) \ge 10$, and
- all $40^2 = 1600$ pairs $(x, y)$ (including $x = y$) satisfy $d_H(x, \mathrm{rc}(y)) \ge 10$.

## 2. Upper bound ($A_4^{\mathrm{GC,RC}}(15, 10, 7) \le 218$)

Since adjoining reverse complements produces $2|C|$ distinct words of length 15, GC weight 7, and
pairwise Hamming distance $\ge 10$, we have $A_4^{\mathrm{GC,RC}}(15, 10, 7) \le \lfloor A_4^{\mathrm{GC}}(15, 10, 7)/2 \rfloor$.
`run.py` recomputes King's (2003, Theorem 2) exact integer Johnson recursion seeded by the exact
column-agreement Plotkin bound, giving $A_4^{\mathrm{GC,RC}}(15, 10, 7) \le 218$.

## 3. Error analysis

All checks and bounds in `run.py` use Python arbitrary-precision exact integers and exact character
comparisons, with zero floating-point arithmetic, zero randomization, and zero external dependencies.
The enclosure `["40", "218"]` is exact.

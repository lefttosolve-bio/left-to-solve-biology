# New lower bound: $A_4^{\mathrm{GC,RC}}(17, 12, 8) \ge 36$

**Result.** $36 \le A_4^{\mathrm{GC,RC}}(17, 12, 8) \le 112$, certified interval `["36", "112"]`.

This strictly improves the open reverse-complement cell $(n, d, w) = (17, 12, 8)$ in the second
[Gaborit–King DNA code table](https://rambutan.umassmed.edu/king/dnacodes.html)
(`Lower bounds for A_4^{GC,RC}(n,d,w)`, last updated 23 June 2010), where row $n = 17$, column
$d = 12$ is listed as `30 c` (and remains 30 in Aboluion–Smith–Perkins 2012, Table 8, and was not
updated in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026)).

| Source for $A_4^{\mathrm{GC,RC}}(17, 12, 8)$ | Lower bound |
| --- | ---: |
| Gaborit–King table (23 June 2010), entry `30 c` | 30 |
| Aboluion–Smith–Perkins (2012), Table 8 | 30 |
| This submission | **36** |

## 1. Construction and verification ($A_4^{\mathrm{GC,RC}}(17, 12, 8) \ge 36$)

The 36 codewords are extracted from a constant-GC weight-8 coset slice of a monomial-scaled, reverse-invariant $[17, 4, 12]_4$ elliptic quadric (ovoid) code $Q^-(3, 4)$ over $\mathbb{F}_4$, followed by independent-set selection on the reverse-complement conflict graph.

`run.py` stores all 36 words explicitly and verifies directly using exact string and integer
operations that:
- all 36 words are distinct,
- every word has length 17 over `{A, C, G, T}`,
- every word has exactly 8 letters in `{C, G}`,
- all $\binom{36}{2} = 630$ unordered pairs $(x, y)$ satisfy $d_H(x, y) \ge 12$, and
- all $36^2 = 1296$ pairs $(x, y)$ (including $x = y$) satisfy $d_H(x, \mathrm{rc}(y)) \ge 12$.

## 2. Upper bound ($A_4^{\mathrm{GC,RC}}(17, 12, 8) \le 112$)

Since adjoining reverse complements produces $2|C|$ distinct words of length 17, GC weight 8, and
pairwise Hamming distance $\ge 12$, we have $A_4^{\mathrm{GC,RC}}(17, 12, 8) \le \lfloor A_4^{\mathrm{GC}}(17, 12, 8)/2 \rfloor$.
`run.py` recomputes King's (2003, Theorem 2) exact integer Johnson recursion seeded by the exact
column-agreement Plotkin bound, giving $A_4^{\mathrm{GC,RC}}(17, 12, 8) \le 112$.

## 3. Error analysis

All checks and bounds in `run.py` use Python arbitrary-precision exact integers and exact character
comparisons, with zero floating-point arithmetic, zero randomization, and zero external dependencies.
The enclosure `["36", "112"]` is exact.

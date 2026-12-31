# New lower bound: $A_4^{\mathrm{GC,RC}}(17, 12, 8) \ge 36$

**Result.** $36 \le A_4^{\mathrm{GC,RC}}(17, 12, 8) \le 112$, certified interval `["36", "112"]`.

This improves the open reverse-complement cell $(n, d, w) = (17, 12, 8)$ in the second
[Gaborit-King DNA code table](https://rambutan.umassmed.edu/king/dnacodes.html)
(`Lower bounds for A_4^{GC,RC}(n,d,w)`, last updated 23 June 2010), where row $n = 17$,
column $d = 12$ is listed as `30 c` (and has no entry in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026), Oct 2026).

| Source for $A_4^{\mathrm{GC,RC}}(17, 12, 8)$ | Lower bound |
| --- | ---: |
| Gaborit-King table (23 June 2010), entry `30 c` | 30 |
| owhs/DNA_GC_codes_2026 (Oct 2026) | no entry |
| This submission (`valentin641-1`) | **36** |

No open pull request on `lefttosolve-bio/left-to-solve-biology` claimed cell `(17, 12, 8)`
at the time of submission (20 December 2026).

## 1. Construction and verification ($A_4^{\mathrm{GC,RC}}(17, 12, 8) \ge 36$)

Consider the elliptic quadric (ovoid) $x_0 x_1 + x_2^2 + x_2 x_3 + \omega x_3^2 = 0$ in
$\mathrm{PG}(3, 4)$, which has 17 points and defines a $[17, 4, 12]_4$ linear code $C$
of 256 words over $\mathbb{F}_4$. The linear involution
$\tau(x_0, x_1, x_2, x_3) = (x_1, x_0, x_2 + x_3, x_3)$ preserves the quadric with
exactly one fixed point $(1, 1, 1, 0)$ and 8 swapped pairs; ordering the 17 coordinates
symmetrically around the fixed center makes $C$ exactly closed under coordinate reversal.

Applying a symmetric nonzero diagonal scaling $s_{16-i} = s_i$ and a coset shift $v$
with $v_{16-i} = v_i \oplus 3$ ($i \ne 8$), and restricting to the half-space
$w_8 \in \{\mathrm{A}, \mathrm{C}\}$ (disjoint from its complement $\{\mathrm{T}, \mathrm{G}\}$),
guarantees $d_H(w, \mathrm{rc}(w')) \ge d_H(w, \mathrm{rev}(w')) \ge 12$ whenever
$w \ne \mathrm{rev}(w')$. Selecting one word per non-self-reversible $\{\text{word}, \text{rev}\}$
pair of GC weight 8 yields 36 valid words.

`run.py` stores all 36 words explicitly and verifies directly using exact string and
integer operations that:
- all 36 words are distinct,
- every word has length 17 over `{A, C, G, T}`,
- every word has exactly 8 letters in `{C, G}`,
- all $\binom{36}{2} = 630$ unordered pairs satisfy $d_H(x, y) \ge 12$, and
- all $36^2 = 1296$ pairs $(x, y)$ (including $x = y$) satisfy $d_H(x, \mathrm{rc}(y)) \ge 12$.

## 2. Upper bound ($A_4^{\mathrm{GC,RC}}(17, 12, 8) \le 112$)

For any `GC,RC` code $C$ with $d \ge 1$, $C$ and $\mathrm{rc}(C)$ are disjoint and their
union is a `GC` code of size $2|C|$, so
$A_4^{\mathrm{GC,RC}}(17, 12, 8) \le \lfloor A_4^{\mathrm{GC}}(17, 12, 8) / 2 \rfloor$.
`run.py` computes an exact integer upper bound on $A_4^{\mathrm{GC}}(n, d, w)$ via
King's (2003, *Electron. J. Combin.* 10, R33, Theorem 2) Johnson inequalities
$A_4^{\mathrm{GC}}(n, d, w) \le \lfloor 2n A_4^{\mathrm{GC}}(n-1, d, w-1) / w \rfloor$ and
$A_4^{\mathrm{GC}}(n, d, w) \le \lfloor 2n A_4^{\mathrm{GC}}(n-1, d, w) / (n-w) \rfloor$,
seeded by the exact Cauchy-Schwarz/Plotkin column-agreement bound
$M \le \lfloor 2nd / (2nd - n^2 - 2nw + 2w^2) \rfloor$ whenever the denominator is positive.
This yields $A_4^{\mathrm{GC}}(17, 12, 8) \le 225$ and hence
$A_4^{\mathrm{GC,RC}}(17, 12, 8) \le 112$.

## 3. Error analysis

All verifications and bounds in `run.py` use Python arbitrary-precision integers and exact
character comparisons, with zero floating-point arithmetic, zero randomization, and zero
external dependencies.

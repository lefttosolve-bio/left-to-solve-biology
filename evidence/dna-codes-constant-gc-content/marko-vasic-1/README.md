# Exact determination: $A_4^{\mathrm{GC,RC}}(19, 15, 9) = 9$

This certificate closes the open reverse-complement cell $(n, d, w) = (19, 15, 9)$ in the [Gaborit–King DNA code table](https://rambutan.umassmed.edu/king/dnacodes.html) (`Lower bounds for A_4^{GC,RC}(n,d,w)`, last updated June 23, 2010), where row $n = 19$, column $d = 15$ is listed as `8^v` (variable neighborhood search from Montemanni–Smith `[MS]`/`[MS2]`, without an optimality mark `.` from King 2003 or `:` from Chee–Ling 2008). This cell was not updated in the October 2026 repository [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026) and remains open in the literature (King 2003, Gaborit–King 2005, Chee–Ling 2008, Aboluion 2011 / Aboluion–Smith–Perkins 2012, Limbachiya et al. 2016/2018). Note that this is the **reverse-complement** table $A_4^{\mathrm{GC,RC}}(19, 15, 9)$, distinct from the ordinary constant-GC table $A_4^{\mathrm{GC}}(19, 15, 9)$ (which imposes no reverse-complement constraint).

We simultaneously improve the lower bound from $8$ to $9$ via an explicit $100\%$-equidistant $9$-word reverse-complement code and prove the matching exact integer upper bound $\le 9$, establishing

$$A_4^{\mathrm{GC,RC}}(19, 15, 9) = 9$$

with certified interval `["9", "9"]`.

## 1. Lower bound: $A_4^{\mathrm{GC,RC}}(19, 15, 9) \ge 9$

Let $\Sigma = \{A, C, G, T\}$ with Watson–Crick complementation $\overline{A} = T$, $\overline{T} = A$, $\overline{C} = G$, $\overline{G} = C$, and reverse complement $\mathrm{rc}(x_0 \dots x_{18}) = \overline{x_{18}} \dots \overline{x_0}$.

We construct the code using an order-$6$ twisted reverse-complement symmetry $g : \Sigma^{19} \to \Sigma^{19}$ satisfying $g^3 = \mathrm{rc}$. Define the coordinate permutation $\pi$ of $\{0, \dots, 18\}$ with three $6$-cycles and fixed center coordinate $9$:
- $(0 \to 1 \to 2 \to 18 \to 17 \to 16 \to 0)$,
- $(3 \to 4 \to 5 \to 15 \to 14 \to 13 \to 3)$,
- $(6 \to 7 \to 8 \to 12 \to 11 \to 10 \to 6)$,
- $(9 \to 9)$,

and define $(g(x))_{\pi(p)} = \overline{x_p}$. Since $\pi^3(p) = 18 - p$ for every $p \in \{0, \dots, 18\}$ and complementation has order $2$, $g^3(x) = \mathrm{rc}(x)$ identically. Selecting three seed words (`GTTTTGCTTAAGTCGGCGA`, `CGACGTAGCAACCATTCAA`, `TGCTTAGCTCTTCTCCCAT`) generates three disjoint $g$-orbits of size $6$ whose union is the $18$-word doubled code $D = C \cup \mathrm{rc}(C)$; taking $\{s, g(s), g^2(s)\}$ from each orbit yields the explicit $9$-word code $C$:

```text
GTTTTGCTTAAGTCGGCGA
GCAGAATGATCAACCCCTA
GCGGCTGACATTTGGTATT
CGACGTAGCAACCATTCAA
GGCTGCTTCTGGGAAATTT
ACCTACCAAACCGTTGAAG
TGCTTAGCTCTTCTCCCAT
GACAAAACGGAGAGGTTAG
ACTCTTTTGCCTCCATTCG
```

Every word in $C$ has length $19$ over $\{A, C, G, T\}$ and exact GC weight $9$. Furthermore, $C \cap \mathrm{rc}(C) = \varnothing$, and in the $18$-word doubled code $D = C \cup \mathrm{rc}(C)$, **every** unordered pair among all $\binom{18}{2} = 153$ pairs achieves exact Hamming distance $15$—including all $\binom{9}{2} = 36$ pairs $(x_i, x_j)$ ($i \ne j$), all $72$ cross reverse-complement pairs $(x_i, \mathrm{rc}(x_j))$ ($i \ne j$), and all $9$ self-mate pairs $(x_i, \mathrm{rc}(x_i))$. Column-wise, all $18$ outer columns of $D$ attain the Plotkin minimum of $32$ agreements (`GC` $\in \{8, 9\}$) and the middle column $9$ has counts $(A=6, C=3, G=3, T=6)$ ($36$ agreements), yielding exact Plotkin tightness $18 \cdot 32 + 36 = 612 = \binom{18}{2} \cdot 4$.

## 2. Upper bound: $A_4^{\mathrm{GC,RC}}(19, 15, 9) \le 9$

Suppose for contradiction that a valid code $C' \subseteq \{A, C, G, T\}^{19}$ has $|C'| \ge 10$; choose a $10$-word subset $C_{10} \subseteq C'$.

1. **Doubling reduction.** Because $d_H(x, \mathrm{rc}(y)) \ge 15 > 0$ for all $x, y \in C_{10}$ (including $x = y$), the sets $C_{10}$ and $\mathrm{rc}(C_{10})$ are disjoint. Because $\mathrm{rc}$ is a bijective, GC-preserving Hamming isometry ($d_H(\mathrm{rc}(x), \mathrm{rc}(y)) = d_H(x, y) \ge 15$ and $w_{\mathrm{GC}}(\mathrm{rc}(x)) = w_{\mathrm{GC}}(x) = 9$), the doubled set $D' = C_{10} \cup \mathrm{rc}(C_{10})$ consists of $M = 20$ distinct words of length $19$, exact GC weight $9$, and pairwise Hamming distance at least $15$.
2. **Upper bound on total coordinate agreements.** Let $S$ be the sum of coordinate agreements over all $\binom{20}{2} = 190$ unordered pairs of distinct words in $D'$. Each pair agrees in at most $19 - 15 = 4$ positions, so
   $$S \le \binom{20}{2} \cdot 4 = 190 \cdot 4 = 760.$$
3. **Lower bound on $S$ (King's GC-aware column-histogram bound, exact integer LP dual).** For any column $j \in \{0, \dots, 18\}$ with letter histogram $h_j = (a_j, c_j, g_j, t_j)$ ($a_j + c_j + g_j + t_j = 20$), define
   $$P(h_j) = \binom{a_j}{2} + \binom{c_j}{2} + \binom{g_j}{2} + \binom{t_j}{2}, \qquad G(h_j) = c_j + g_j.$$
   For every quadruple of integers $(a, c, g, t)$ summing to $20$, the exact algebraic identity
   $$2\bigl(P(h) + G(h) - 50\bigr) = (a - 5)(a - 6) + (t - 5)(t - 6) + (c - 4)(c - 5) + (g - 4)(g - 5) \ge 0$$
   holds because every product $m(m - 1)$ of consecutive integers is non-negative. Hence $P(h) + G(h) \ge 50$ for every valid column histogram (verified exhaustively in `run.py` over all $\binom{23}{3} = 1{,}771$ histograms). Summing over all $19$ columns and using $\sum_{j=0}^{18} G(h_j) = 20 \cdot 9 = 180$ gives
   $$S = \sum_{j=0}^{18} P(h_j) \ge 19 \cdot 50 - 180 = 950 - 180 = 770.$$
   (Equivalently, this certifies the integer LP dual multipliers $(50, -1)$ for the histogram relaxation, and `run.py` independently confirms $\min S = 770$ via exact integer dynamic programming over all $19$-column GC allocations summing to $180$.)

Combining the two inequalities yields $770 \le S \le 760$, a contradiction. Therefore $|C'| \le 9$, proving $A_4^{\mathrm{GC,RC}}(19, 15, 9) \le 9$ (in fact $2 A_4^{\mathrm{GC,RC}}(19, 15, 9) \le A_4^{\mathrm{GC}}(19, 15, 9) \le 19 \implies A_4^{\mathrm{GC,RC}}(19, 15, 9) \le 9$).

## 3. Verification, Error Analysis, and Runtime

`run.py` uses only the Python 3.12 standard library (`json`, `sys`, `itertools.combinations`, `math.comb`) and 100% exact arbitrary-precision integer arithmetic:
- **Zero-float guarantee:** No floating-point numbers, rounding, tolerances, randomness, or external data appear anywhere in the verification. Every check uses explicit `if ...: raise ValueError(...)` guards so Python `-O` cannot bypass any assertion.
- **Lower-bound checks:** Verifies complement involution/isometry/GC-preservation, cardinality $9$, distinctness, length $19$, alphabet $\{A, C, G, T\}$, GC weight $9$, all $72$ ordered distinct codeword pairs, all $81$ reverse-complement pairs (including all $9$ self-mate pairs $x = y$), exact equidistance ($d_H = 15$ on all $153$ pairs in $D$), and exact generation by the order-$6$ symmetry $g^3 = \mathrm{rc}$.
- **Upper-bound checks:** Exhaustively checks all $1{,}771$ histograms for both the exact algebraic identity and $P(h) + G(h) \ge 50$, independently computes the exact $19$-column DP minimum $770$, and checks $770 > 760$.
- **Reproducibility & local Docker runtime:** Verified locally via `tools/biology_evidence_check.py` (exit `0`) and `BIOLOGY_SANDBOX=docker bash tools/biology_run.sh` (`lts-biology-run:ba0c7bb96b07`, Python 3.12-slim, `--network none`, 1 CPU, 2 GB RAM, `--read-only`), completing in ~2 s wall-clock including container startup (~0.2 s Python execution; `biology_run.sh` exit `3` / `certified`, `needs review` since the problem JSON has no machine target) and emitting `{"interval": ["9", "9"]}` as its sole `stdout` line.

## References

- O. D. King, *Bounds for DNA codes with constant GC-content*, Electron. J. Combin. 10 (2003), R33, arXiv:math/0306197.
- P. Gaborit and O. D. King, *Linear constructions for DNA codes*, Theor. Comput. Sci. 334 (2005), 99–113; tables at https://rambutan.umassmed.edu/king/dnacodes.html.
- Y. M. Chee and S. Ling, *Improved lower bounds for constant GC-content DNA codes*, IEEE Trans. Inform. Theory 54 (2008), 391–394.
- R. Montemanni and D. H. Smith, *Construction of constant GC-content DNA codes via a variable neighbourhood search algorithm*, J. Math. Model. Algorithms 7 (2008), 311–326; MIC 2009.
- N. Aboluion, D. H. Smith, and S. Perkins, *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Math. 312 (2012), 1062–1075.

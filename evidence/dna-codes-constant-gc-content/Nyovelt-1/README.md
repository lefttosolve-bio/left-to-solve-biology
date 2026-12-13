# Exact determination: $A_4^{\mathrm{GC,RC}}(20, 16, 10) = 8$

This certificate closes the open reverse-complement cell $(n, d, w) = (20, 16, 10)$ in the [Gaborit–King DNA code table](https://rambutan.umassmed.edu/king/dnacodes.html), where the entry is listed as `7 v` (Montemanni–Smith variable neighborhood search, without an optimality mark `.` or `:`), and which was not updated in the October 2026 table (`owhs/DNA_GC_codes_2026`).

We simultaneously improve the lower bound from $7$ to $8$ and prove the matching upper bound $8$, establishing the exact value

$$A_4^{\mathrm{GC,RC}}(20, 16, 10) = 8$$

(certified interval `["8", "8"]`). In fact, the upper bound $A_4^{\mathrm{RC}}(20, 16) \le 8$ holds even without the constant-GC constraint.

## 1. Lower bound: $A_4^{\mathrm{GC,RC}}(20, 16, 10) \ge 8$

We identify the DNA alphabet with $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ via $A \leftrightarrow 0$, $T \leftrightarrow 1$, $C \leftrightarrow \omega$, $G \leftrightarrow \omega^2$. Under this bijection, Watson–Crick complementation is simply addition of $1 \in \mathbb{F}_4$ ($0+1=1$, $\omega+1=\omega^2$), and the GC letters are $\{\omega, \omega^2\}$.

A $2$-dimensional $\mathbb{F}_4$-linear $(20, 16, 16)$ equidistant simplex code is obtained by taking four nonzero scalar multiples of each of the five projective points of $\mathbb{P}^1(\mathbb{F}_4)$ as columns of a $2 \times 20$ generator matrix $G$. Choosing $G$ palindromically ($g_{19-j} = g_j$ for $0 \le j \le 9$) and an affine shift $c \in \mathbb{F}_4^{20}$ satisfying $c_{19-j} = c_j + 1 + v_0 \cdot g_j$ for a fixed nonzero $v_0 \in \mathbb{F}_4^2$ ensures that the $16$-word affine coset $D = \{xG + c : x \in \mathbb{F}_4^2\}$ is closed under reverse-complement via the fixed-point-free involution $x \mapsto x + v_0$. Selecting column scalars and $c_{0..9}$ so that every codeword has exact GC weight $10$ and taking one representative from each reverse-complement mate pair yields the following $8$-word code $C$:

```text
CACTGACATCACACGTAGCA
CAGAACACAACGCATCTCCA
CAAGCGTGGTGAGTAACTCA
CATCTTGTCGTTTGCGGACA
GTCTCGACCGTTCAAAAGGT
GTGATTCAGTGAACCGTCGT
GTAGGAGTAACGTGGTCTGT
GTTCACTGTCACGTTCGAGT
```

Every word in $C$ has length $20$ and exact GC weight $10$. In the doubled set $D = C \cup \overline{C}^R$ of $16$ distinct words, every unordered pair (including all $8$ mate pairs $(x, \overline{x}^R)$) has exact Hamming distance $16$.

## 2. Upper bound: $A_4^{\mathrm{GC,RC}}(20, 16, 10) \le A_4^{\mathrm{RC}}(20, 16) \le 8$

Suppose for contradiction that a code $C' \subseteq \{A, C, G, T\}^{20}$ of size $k = 9$ satisfies $d_H(x, y) \ge 16$ for all distinct $x, y \in C'$ and $d_H(x, \overline{y}^R) \ge 16$ for all $x, y \in C'$ (including $x = y$). Adjoining the reverse complements produces $D' = C' \cup \overline{C'}^R$:

1. **Cardinality and distance of $D'$.** Since $d_H(x, \overline{y}^R) \ge 16 > 0$ for all $x, y \in C'$, the sets $C'$ and $\overline{C'}^R$ are disjoint; since reverse-complementation is a bijective isometry of Hamming space ($d_H(\overline{x}^R, \overline{y}^R) = d_H(x, y) \ge 16$), all $2k = 18$ words in $D'$ are distinct and have pairwise Hamming distance at least $16$.
2. **Upper bound on total agreements.** Each of the $\binom{18}{2} = 153$ unordered pairs of distinct words in $D'$ agrees in at most $n - d = 20 - 16 = 4$ positions, so the total number of coordinate-level agreeing pairs across all $20$ columns is at most
   $$153 \times 4 = 612.$$
3. **Lower bound on total agreements.** In any single column $j \in \{1, \dots, 20\}$, let $h = (h_A, h_C, h_G, h_T)$ be the non-negative integer letter multiplicities summing to $18$. The number of agreeing pairs in column $j$ is
   $$c(h) = \binom{h_A}{2} + \binom{h_C}{2} + \binom{h_G}{2} + \binom{h_T}{2}.$$
   By convexity (and verified exhaustively in `run.py` over all $\binom{18+3}{3} = 1{,}330$ non-negative integer $4$-tuples summing to $18$), $c(h) \ge 32$, attained at permutations of $(5, 5, 4, 4)$ where $2\binom{5}{2} + 2\binom{4}{2} = 20 + 12 = 32$. Summing over all $20$ columns gives at least
   $$20 \times 32 = 640$$
   agreeing pairs.

Since $640 > 612$, no $9$-word code exists. Thus $A_4^{\mathrm{GC,RC}}(20, 16, 10) \le A_4^{\mathrm{RC}}(20, 16) \le 8$.

## 3. Verification and Error Analysis

`run.py` uses only the Python standard library (`json`, `math.comb`) and exact arbitrary-precision integer arithmetic, with zero floating-point operations and zero rounding or truncation error:

- **Lower-bound check:** Verifies length $20$, alphabet $\{A, C, G, T\}$, GC weight $10$, uniqueness, all $\binom{8}{2} = 28$ distinct pairs $(x, y)$, all $64$ reverse-complement pairs $(x, \overline{y}^R)$, and all $\binom{16}{2} = 120$ pairs in $C \cup \overline{C}^R$.
- **Upper-bound check:** Verifies the isometry properties of Watson–Crick complementation on all $16$ letter pairs, exhaustively enumerates all $1{,}330$ four-letter histograms summing to $18$, checks $\min_h c(h) = 32$, and asserts $20 \times 32 = 640 > 612 = \binom{18}{2} \cdot 4$.

Run `python3 -I run.py`; it completes in well under one second and prints `{"interval": ["8", "8"]}` as its final line.

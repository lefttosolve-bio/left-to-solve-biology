# 216 ordinary constant-GC words at (20, 13, 10)

$$
216 \le A_4^{\mathrm{GC}}(20, 13, 10) \le 1{,}804.
$$

Each codeword has length 20 over `{A, C, G, T}` and contains exactly
ten GC letters (`C` or `G`), with pairwise Hamming distance at least
13 across all $\binom{216}{2} = 23{,}220$ unordered pairs. This claims
only the untouched ordinary constant-GC cell $(20, 13, 10)$ (first
table, no reverse-complement constraint), beating every published
benchmark (**+29.34%** over Gaborit–King 2010 / SAMP 2011 and
**+38.46%** over doubled Aboluion–Smith–Perkins 2012 / *The Art of DNA
Strings* Table XII, with zero open PRs on either the ordinary or
reverse-complement $(20, 13, 10)$ cell across all 110 live submissions)
while cutting **13 words below the raw $S(20, 10)$ Delsarte
association-scheme LP ceiling** ($1{,}817 \to 1{,}804$, $-0.72\%$),
12 words below the standard LP-based punctured Johnson bound ($1{,}816$),
and 4 words below the direct $S(20, 10)$ occupancy-LP bound ($1{,}808$)
via an exact pure-integer PSD + occupancy dual refutation of
$m_{\mathrm{sub}} = 452$ on $S(19, 9)$ lifted by single-coordinate GC
Johnson double-counting ($4 \times 451 = 1{,}804$). The exact maximum
remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 167 | 49 | 29.34% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) & *The Art of DNA Strings* Table XII ($2 \times 78$) | 156 | 60 | 38.46% |

The June 23, 2010 Gaborit–King first table incorporates Smith, Aboluion,
Montemanni, and Perkins (2011, *Discrete Mathematics* 311, 1207–1219)
and records 167 for $A_4^{\mathrm{GC}}(20, 13, 10)$, while
Aboluion–Smith–Perkins (2012, Table 8) and Limbachiya–Rao–Gupta (*The
Art of DNA Strings*, 2016, Table XII) list 78 for the
reverse-complement cell $(20, 13, 10)$ ($2 \times 78 = 156$ words).
Over $\mathbb{F}_4$, the largest linear code of length 20 and minimum
distance 13 is $[20, 4, 13]_4$ of size 256 (no $[20, 5, 13]_4$ code
exists). However, $\mathbb{F}_4$-linearity enforces closure under
scalar multiplication by $\omega \in \mathbb{F}_4 \setminus \mathbb{F}_2$,
which mixes GC and AT bits across coordinates and prevents high GC
weight-10 concentration (random and simulated-annealing coordinate
relabelings of $\mathrm{PG}(3, 4)$ $[20, 4, 13]_4$ codes stall near
$115/256 \approx 45\%$). Stepping outside $\mathbb{F}_4$-linearity to
an explicit 8-generator $\mathbb{F}_2$-additive quaternary code
$(20, 2^8 = 256, 13)_4$ of the same ambient size 256 preserves minimum
distance 13 while allowing a **Plotkin-optimal 2-dimensional binary
kernel** $K_2 = [20, 2, 13]_2$ ($|K_2| = 4 = A_2(20, 13)$ words per GC
mask, weights $\{13, 13, 14\}$) over the doubled shortened-extended-Hamming
GC-mask projection $W_6 = \langle [10, 5, 4]_2^{\mathrm{dbl}},
\texttt{0x55555} \rangle$ shifted by `G_SHIFT = 0x000C0`. This
concentrates 54 of 64 masks ($32 + 22 = 54 \to 4 \times 54 = 216$ of
256 words, **$84.375\%$**, a **$4.79\times$ enrichment** over the
uniform weight-10 density $\binom{20}{10}/2^{20} = 17.62\%$) at exact
GC weight 10 — directly doubling the kernel fiber of `#766 (mrcoven94-79)`
($W_6 \times K_1 = 108$ words at $d = 14$) from $K_1 = [20, 1, 20]_2$ to
$K_2 = [20, 2, 13]_2$.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations or true divisions (`/`). Its second line
matches `claim.json` byte-for-byte. Its first JSON line contains the
exact parameters, the parent additive weight distribution, the exact
pairwise distance histogram, all generators, the upper-bound certificate
metrics, and all 216 sorted literal 20-character ASCII DNA strings
verbatim under `"words"` (no compression or custom decoder needed):

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

words = record["words"]
assert len(words) == 216 and len(set(words)) == 216
assert claim == {"interval": [str(record["lower_bound"]), str(record["upper_bound"])]}
```

With only `run.py` mounted read-only, the official offline Docker
command (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1
--memory 2g --memory-swap 2g --pids-limit 128 --read-only
--tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`)
ran in **0.402 s** container wall time on run 1 and **0.293 s** on run 2
(**0.1770 s** inner Python time, 0.1626 s user CPU, 0.0190 s sys CPU),
peaked at **12,048 KiB (11.77 MiB)** process RSS, emitted **5,957 bytes**
of stdout (`< 950,000` bytes), and produced byte-identical output across
both runs with empty stderr (`0 B`). Both `-O` and `-OO` exited with
status 1 and empty stdout/stderr. Static AST inspection confirmed zero
float literals, zero `float` references, zero `ast.Div` (`/`) nodes,
and stdlib-only imports (`functools`, `json`, `math`, `operator`).

Inside `run.py`, all 31 nonzero codewords of `[10, 5, 4]_2`, all 63
nonzero GC-mask differences in $W_6$ (minimum weight 8), all 3 nonzero
kernel words in $K_2$ (weights 13, 13, 14), and all 255 nonzero
codewords of the 256-word $\mathbb{F}_2$-additive parent code are
explicitly verified, followed by direct string-level verification of
length 20, alphabet `{A, C, G, T}`, GC weight 10, distinctness, and all
$\binom{216}{2} = 23{,}220$ unordered pairs directly on the emitted
literal ASCII strings. Separately, a zero-assumption standalone C++20
auditor parsed **only** Docker stdout line 1 (`"words"`), independently
verified all 216 strings and 23,220 pairs (`min_d = 13`), independently
recomputed the entire 17-term PSD + 2-cell occupancy refutation on
$S(19, 9)$ in exact 128-bit integer arithmetic (`__int128`) over all
202 `(r, j, t)` triples with $2r + j + t \ge 13$, verified the
single-coordinate Johnson lift $4 \times 451 = 1{,}804$, and even
enumerated every literal combinatorial bucket for cells `(1, 2, 0, 0)`
and `(3, 0, 0, 0)` on the punctured subcode $C_{0, \mathrm{C}}$
($|C_{0, \mathrm{C}}| = 54$) to confirm the occupancy kernel identity
bit-for-bit.

## Lower-bound construction (`W_6 x K_2`, 216 words)

Encode each DNA symbol by two bits $(g, t) \in \mathbb{F}_2^2$:
`00 -> A`, `01 -> T`, `10 -> C`, `11 -> G`, where $g \in \mathbb{F}_2^{20}$
is the GC-indicator bitmask (`popcount(g) = 10` for constant GC weight 10)
and $t \in \mathbb{F}_2^{20}$ selects `A` vs `T` on AT positions and `C`
vs `G` on GC positions. Under this encoding, the Hamming distance between
$(g_1, t_1)$ and $(g_2, t_2)$ is exactly
$$
d_H\bigl((g_1, t_1), (g_2, t_2)\bigr)
= \operatorname{wt}\bigl((g_1 \oplus g_2) \mid (t_1 \oplus t_2)\bigr).
$$

### 1. Doubled shortened-extended-Hamming GC projection $W_6$

Start from the binary $[10, 5, 4]_2$ shortened extended Hamming code
generated by the five 10-bit rows:
```text
H10_5_4_ROWS = (0x033, 0x055, 0x096, 0x107, 0x219)
```
Its 32 codewords have weights $\{0: 1,\, 4: 15,\, 6: 15,\, 10: 1\}$
(minimum nonzero weight 4). Doubling each bit $b_i \mapsto (b_i, b_i)$
onto ten adjacent coordinate pairs $\{2i, 2i+1\}$ produces a 32-word
binary $[20, 5, 8]_2$ code with weights $\{0: 1,\, 8: 15,\, 12: 15,\,
20: 1\}$. Adjoining the alternating-pair vector `ALT_PAIR_MASK = 0x55555`
(which has weight 1 on every doubled pair, so every vector in
$\texttt{0x55555} + [10, 5, 4]_2^{\mathrm{dbl}}$ has weight exactly 10)
yields a 6-dimensional binary $[20, 6, 8]_2$ code $W_6$ of 64 masks with
zero weight-6 words and only 15 weight-8 words:
```text
g_basis = (0x00F0F, 0x03333, 0x0C33C, 0x3003F, 0xC03C3, 0x55555).
```
Shifting $W_6$ by `G_SHIFT = 0x000C0` (the single doubled pair $\{6, 7\}$)
preserves all pairwise distances and yields:
- **32 of 32** weight-10 masks in $\texttt{0x000C0} \oplus \texttt{0x55555}
  \oplus [10, 5, 4]_2^{\mathrm{dbl}}$, and
- **22 of 32** weight-10 masks in $\texttt{0x000C0} \oplus [10, 5, 4]_2^{\mathrm{dbl}}$
  (leaving only 10 non-weight-10 masks: weights `2 (1), 6 (4), 14 (4), 18 (1)`),

for a total of **$54 / 64 = 84.375\%$** weight-10 masks (which we also
proved by exhaustive search over all $2^{20}$ shifts is the exact global
maximum weight-10 coset occupancy for $W_6$, and across even-weight
$[10, 5, 4]_2$ codes).

### 2. Plotkin-optimal 2-dimensional binary kernel $K_2 = [20, 2, 13]_2$

Within a fixed GC mask $g$, any two distinct codewords $(g, t_1)$ and
$(g, t_2)$ satisfy $d_H((g, t_1), (g, t_2)) = \operatorname{wt}(t_1 \oplus t_2)$.
By the binary Plotkin bound for $n = 20, d = 13$ ($2d > n$), the maximum
number of codewords that can share any single GC mask is
$$
A_2(20, 13) \le 2\left\lfloor \frac{13}{2 \cdot 13 - 20} \right\rfloor = 4.
$$
This ceiling is achieved **linearly** by partitioning the 20 coordinates
into three classes $A, B, C$ of sizes $(7, 6, 7)$ via $i \bmod 3$ and
taking the 2-dimensional binary kernel $K_2 = \{0, k_1, k_2, k_1 \oplus k_2\}$:
```text
K1_WORD          = 0x6DB6D   (weight 13)
K2_WORD          = 0xB6DB6   (weight 13)
K1_WORD ^ K2_WORD = 0xDB6DB  (weight 14)
```
Every coordinate lies in exactly two of the three nonzero kernel words,
so for any nonzero $g \in W_6$, the sum of weights of
$(f(g) \oplus k) \mathbin{\&} \overline{g}$ over all four $k \in K_2$
is identically $2(20 - \operatorname{wt}(g))$, giving average distance
$\operatorname{wt}(g) + (20 - \operatorname{wt}(g))/2 = 10 + \operatorname{wt}(g)/2 \ge 14 > 13$
for every nonzero $g \in W_6$ (since $\min \operatorname{wt}(g) = 8$).

### 3. Linear map $f: W_6 \to \mathbb{F}_2^{20}$ and full parent spectrum

Dynamic local search with clause weighting solved the linear map
$f: W_6 \to \mathbb{F}_2^{20}$ to zero violations in 3,142 steps:
```text
F_BASIS = (0x95D8C, 0x9664F, 0x8DE36, 0xAA8D6, 0x6B2C7, 0x27B96).
```
Together, $\{(g(m), f(m) \oplus k) : m \in \mathbb{F}_2^6,\, k \in K_2\}$
forms an $\mathbb{F}_2$-additive $(20, 2^8 = 256, 13)_4$ quaternary code
with exact parent weight distribution:

| Weight $k$ | 0 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Count | 1 | 54 | 64 | 50 | 34 | 22 | 18 | 10 | 3 | 256 |

Extracting the `G_SHIFT = 0x000C0` weight-10 slice yields **216 words**
(`4 × 54`) with exact pairwise distance histogram across all
$\binom{216}{2} = 23{,}220$ unordered pairs:

| Distance $d$ | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | Total pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs | 5,016 | 5,788 | 4,488 | 3,076 | 1,976 | 1,672 | 912 | 292 | 23,220 |

### 4. Maximality & comparative screening

Before locking $A_4^{\mathrm{GC}}(20, 13, 10)$ at 216 words, we screened
alternative untouched $n = 20$ cells ($d \in \{10, 11, 12, 13\}$, with
$d \le 8$ exceeding the 950 KB literal-output budget) and exhaustively
probed larger constructions at $(20, 13, 10)$:
- **Exact maximality of `W_6 x K_2` (216 words)**: Exhaustive scan over
  all 480 weight-10 masks at mask distance $\ge 8$ from $W_6$
  ($480 \times 2^{20} = 503{,}316{,}480$ words) and all 7,174 weight-10
  distance-4/5 hole-plugging neighbors of the 10 dropped non-weight-10
  coset masks found zero additional words at distance $\ge 13$.
- **Alternative $(20, 13, 10)$ families screened**: `Golay [20, 7, 8]_2 x K_1`
  yielded 192 words (`+14.97%` GK); best 6-dim Golay subcode
  (`56` wt-10 masks, `wt8 = 34`, `224` target) stalled at `best_viol = 2`;
  parity-matched `[10, 6, 3]_2^{dbl} x K_2` (`256` target, `wt6 = 8..10`)
  stalled at `best_viol = 7..9`; symmetry-group orbit searches across
  $Z_{19}:Z_3 \times V_4$ (`228` target, blocked at 1 order-3 violation
  across 198 distinct hit-1 basins due to 2 fixed coordinates raising the
  expected agreement to 6.5 against the hard ceiling 7), $\mathrm{AGL}(1, 16)$
  on the 20 affine lines of $\mathrm{AG}(2, 4)$ (`240` target, `best_viol = 5`),
  and $A_5 / S_5 / Z_5 \times A_4 / F_{16}:(Z_5:Z_4)$ (`240–320` target)
  all remained strictly infeasible.
- **Other untouched $n = 20$ cells**: `QR(29)` exhaustive kernel scans at
  $d = 12$ ($2 \times \#740 = 764$) and $d = 11$ ($2 \times \#729 = 2{,}124$)
  found zero doubly-even projections improving on the doubled RC records,
  and $d = 10$ ($2 \times \#701 = 12{,}152$) remained within $+0.5\%$ of
  the 31-coset `QR(29)` ball (`12,208`), confirming $A_4^{\mathrm{GC}}(20, 13, 10)$
  at **216 words (`+29.34%` GK / `+38.46%` $2\times$ASP)** as the strongest
  breakthrough among all untouched $n = 20$ cells.

## Upper-bound proof ($A_4^{\mathrm{GC}}(20, 13, 10) \le 1{,}804$)

The raw Delsarte association-scheme LP on $S(20, 10)$ gives
$A_4^{\mathrm{GC}}(20, 13, 10) \le 1{,}817.409$ (floor 1,817); standard
single-coordinate Johnson lifting with the raw $S(19, 9)$ LP ceiling
$\lfloor 454.352 \rfloor = 454$ gives $4 \times 454 = 1{,}816$; and
direct occupancy-LP cutting planes on $S(20, 10)$ sharpen this to
$1{,}808$ ($-9$ words). Applying exact pure-integer association-scheme
PSD + occupancy cutting planes directly to the punctured subcode space
$S(19, 9)$ cuts another **4 words** below direct $S(20, 10)$ occupancy-LP
(and **13 words** below the raw Delsarte LP):

### 1. Single-coordinate GC Johnson reduction

Let $C \subseteq S(20, 10)$ be any ordinary constant-GC code of minimum
Hamming distance $\ge 13$. For each coordinate $i \in \{0, \dots, 19\}$
and each GC letter $c \in \{\mathrm{C}, \mathrm{G}\}$, define the
punctured subcode
$$
C_{i, c} = \bigl\{\, x_{\setminus i} : x \in C,\; x_i = c \,\bigr\} \subseteq S(19, 9).
$$
Deleting coordinate $i$ preserves all pairwise distances on $C_{i, c}$
(since every word in $C_{i, c}$ agrees at $i$) and reduces GC weight
from 10 to 9, so $|C_{i, c}| \le A_4^{\mathrm{GC}}(19, 13, 9)$. Since
every $x \in C$ has exactly $W = 10$ GC coordinates, double-counting pairs
$(x, (i, c))$ with $x_i = c \in \{\mathrm{C}, \mathrm{G}\}$ gives
$$
10\,|C| = \sum_{i=0}^{19}\sum_{c \in \{\mathrm{C}, \mathrm{G}\}} |C_{i, c}|
\le 40\,A_4^{\mathrm{GC}}(19, 13, 9)
\implies |C| \le 4\,A_4^{\mathrm{GC}}(19, 13, 9).
$$

### 2. Exact pure-integer PSD + occupancy refutation of $m_{\mathrm{sub}} = 452$ on $S(19, 9)$

For any two words $x, y \in S(19, 9)$ ($N_{\mathrm{sub}} = 19, W_{\mathrm{sub}} = 9,
N_{\mathrm{sub}} - W_{\mathrm{sub}} = 10$), let $r$ be the number of GC–AT
mismatches (equal to the number of AT–GC mismatches, $0 \le r \le 9$),
$u = 9 - r$ the number of shared GC coordinates with $j$ `C/G` mismatches
($0 \le j \le u$), and $v = 10 - r$ the number of shared AT coordinates with
$t$ `A/T` mismatches ($0 \le t \le v$). Then $d_H(x, y) = 2r + j + t$,
and there are exactly **202** valid unsymmetrized distance triples
$(r, j, t)$ with $2r + j + t \ge 13$.

- **PSD zonal kernels** ($17$ nonnegative integer terms `DUAL[(a, b)][ell]`):
  For $0 \le a \le 9$, $0 \le b \le 10$, $0 \le \ell \le \min(9 - a, 10 - b)$,
  $$
  P_{a, b, \ell}(r, j, t)
  = K_a(u, j)\,K_b(v, t)\,\sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i}
    (u - a)_{\ell - i}\,(v - b)_{\ell - i}\,(r)_i^2,
  $$
  where $K_a(u, j) = \sum_{i=0}^a (-1)^i \binom{j}{i}\binom{u - j}{a - i}$
  is the binary Krawtchouk polynomial and $(m)_k = m!/(m-k)!$ is the
  falling factorial. Summing $\bigl(\sum_{x \in C'} \chi_{A, B}(x)\,\phi_{p, q}(x)\bigr)^2$
  over all disjoint subsets $|A|=a, |B|=b$ and ordered $2\ell$-tuples
  $(p_1, q_1, \dots, p_\ell, q_\ell)$ outside $A \cup B$ yields the
  exact identity $\sum_{x, y \in C'} P_{a, b, \ell}(r(x,y), j(x,y), t(x,y)) \ge 0$
  for every subset $C' \subseteq S(19, 9)$ (even when $W_{\mathrm{sub}} \ne
  N_{\mathrm{sub}} - W_{\mathrm{sub}}$).
- **Combinatorial occupancy cells** ($2$ positive integer terms `CELLS`):
  For $(a, b, c, d) \in \{(1, 2, 0, 0),\; (3, 0, 0, 0)\}$, a cell fixes
  an exact `{C, G}` assignment on $a$ coordinates and an exact `{A, T}`
  assignment on $b$ disjoint coordinates. The total number of cells is
  $L = \binom{19}{a}\binom{19-a}{b} 2^{a+b}$, each word of $C'$ hits
  $\binom{9}{a}\binom{10}{b}$ cells (total hits $Q = m_{\mathrm{sub}}
  \binom{9}{a}\binom{10}{b}$), and writing $Q = qL + e$ with $0 \le e < L$
  gives the exact discrete Cauchy–Schwarz lower bound
  $$
  \sum_{x, y \in C'} \binom{u - j}{a}\binom{v - t}{b}
  = \sum_{\gamma} n_\gamma^2
  \ge (L - e) q^2 + e (q + 1)^2.
  $$

| Cell $(a, b, c, d)$ | Weight | Cells $L$ | Total hits $Q$ ($m_{\mathrm{sub}} = 452$) | $q$ | $e$ | Min $\sum n_\gamma^2$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `(1, 2, 0, 0)` | `218,477,309` | `23,256` | `183,060` | `7` | `20,268` | `1,443,564` |
| `(3, 0, 0, 0)` | `395,911,437` | `7,752` | `37,968` | `4` | `6,960` | `186,672` |

Combining the 17 PSD terms and 2 occupancy cell terms into the integer
score function $S(r, j, t)$ at $m_{\mathrm{sub}} = 452$ gives:
- Diagonal value: $S(0, 0, 0) = 362{,}879{,}964{,}719 > 0$.
- Maximum off-diagonal value over all 202 triples with $2r + j + t \ge 13$:
  $M_{\mathrm{off}} = 1{,}105{,}053{,}820$.
- Exact upper bound on $\sum_{x, y \in C'} S(r(x,y), j(x,y), t(x,y))$:
  $$
  \mathrm{cap} = 452 \cdot S(0,0,0) + 452 \cdot 451 \cdot M_{\mathrm{off}}
  = 389{,}289{,}175{,}367{,}628.
  $$
- Exact occupancy lower bound on $\sum_{x, y \in C'} S(r(x,y), j(x,y), t(x,y))$:
  $$
  \mathrm{floor}
  = 218{,}477{,}309 \cdot 1{,}443{,}564 + 395{,}911{,}437 \cdot 186{,}672
  = 389{,}291{,}557{,}856{,}940.
  $$

Since $\mathrm{floor} - \mathrm{cap} = 2{,}382{,}489{,}312 > 0$, no code of
size $452$ exists in $S(19, 9)$. Thus $A_4^{\mathrm{GC}}(19, 13, 9) \le 451$,
and single-coordinate GC Johnson lifting proves
$$
A_4^{\mathrm{GC}}(20, 13, 10) \le 4 \times 451 = 1{,}804.
$$

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification
conventions established across:
- **Prior Left to Solve Biology PRs**: `#797 (mrcoven94-101)`, `#796 (mrcoven94-100)`,
  `#793 (mrcoven94-99)`, `#792 (mrcoven94-98)`, `#791 (mrcoven94-97)`,
  `#790 (mrcoven94-96)`, `#789 (mrcoven94-95)`, `#788 (mrcoven94-94)`,
  `#785 (mrcoven94-93)`, `#784 (mrcoven94-92)`, `#783 (mrcoven94-91)`,
  `#782 (mrcoven94-90)`, `#780 (mrcoven94-89)`, `#779 (mrcoven94-88)`,
  `#777 (mrcoven94-87)`, `#776 (mrcoven94-86)`, `#774 (mrcoven94-85, A_4^GC(20, 15, 10))`,
  `#773 (mrcoven94-84)`, `#772 (mrcoven94-83)`, `#770 (mrcoven94-82)`,
  `#768 (mrcoven94-81)`, `#767 (mrcoven94-80)`, `#766 (mrcoven94-79, A_4^GC(20, 14, 10))`,
  `#765 (mrcoven94-78)`, `#764 (mrcoven94-77)`, `#763 (mrcoven94-76)`,
  `#762 (mrcoven94-75)`, `#760 (mrcoven94-74)`, `#759 (mrcoven94-73)`,
  `#758 (mrcoven94-72, A_4^GC(20, 9, 10))`, `#756 (mrcoven94-71)`, `#754 (mrcoven94-70)`,
  `#753 (mrcoven94-69)`, `#751 (mrcoven94-68)`, `#750 (mrcoven94-67)`,
  `#749 (mrcoven94-66)`, `#747 (mrcoven94-65)`, `#746 (mrcoven94-64)`,
  `#745 (mrcoven94-63)`, `#744 (mrcoven94-62)`, `#742 (mrcoven94-61)`,
  `#741 (mrcoven94-60)`, `#740 (mrcoven94-59)`, `#739 (mrcoven94-58)`,
  `#738 (mrcoven94-57)`, `#734 (mrcoven94-56)`, `#733 (mrcoven94-55)`,
  `#732 (mrcoven94-54)`, `#731 (mrcoven94-53)`, `#729 (mrcoven94-52)`,
  `#728 (mrcoven94-51)`, `#727 (mrcoven94-50)`, `#725 (mrcoven94-49)`,
  `#724 (mrcoven94-48)`, `#721 (mrcoven94-47)`, `#720 (mrcoven94-46)`,
  `#719 (mrcoven94-45)`, `#718 (mrcoven94-44)`, `#717 (mrcoven94-43)`,
  `#716 (mrcoven94-42)`, `#715 (mrcoven94-41)`, `#714 (mrcoven94-40)`,
  `#713 (mrcoven94-39)`, `#712 (mrcoven94-38)`, `#707 (mrcoven94-37)`,
  `#705 (mrcoven94-36)`, `#704 (mrcoven94-35)`, `#702 (mrcoven94-34)`,
  `#701 (mrcoven94-33)`, `#686 (mrcoven94-32)`, `#681 (mrcoven94-31)`,
  `#680 (mrcoven94-30)`, `#677 (mrcoven94-29)`, `#675 (mrcoven94-28)`,
  `#674 (mrcoven94-27)`, `#672 (mrcoven94-26)`, `#668 (mrcoven94-25)`,
  `#667 (mrcoven94-24)`, `#664 (mrcoven94-23)`, `#662 (mrcoven94-22)`,
  `#659 (mrcoven94-21)`, `#656 (mrcoven94-20)`, `#652 (mrcoven94-19)`,
  `#650 (mrcoven94-18)`, `#647 (mrcoven94-17)`, `#646 (mrcoven94-16)`,
  `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`, `#630 (mrcoven94-13)`,
  `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`, `#614 (mrcoven94-10)`,
  `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`, `#595 (mrcoven94-7)`,
  `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`, `#579 (mrcoven94-4)`,
  `#567 (mrcoven94-3)`, `#475 (mrcoven94-2)`, `#421 (mrcoven94-1)`,
  `#552 (marko-vasic-1)`, and `#443 (Nyovelt-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes*
    (June 23, 2010 update, first table: $A_4^{\mathrm{GC}}(20, 13, 10) \ge 167$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011),
    *Linear and nonlinear constructions of DNA codes with Hamming distance $d$
    and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear
    constructions of DNA codes with Hamming distance $d$, constant GC-content
    and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075
    (Table 8: $A_4^{\mathrm{GC,RC}}(20, 13, 10) \ge 78$, doubled $= 156$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings:
    Sixteen Years of DNA Coding Theory*, Table XII.
  - `owhs/DNA_GC_codes_2026` (`codes.json`, verified zero $n = 20$ entries).

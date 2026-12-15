# 53 ordinary constant-GC words at (20, 15, 10)

$$
53 \le A_4^{\mathrm{GC}}(20, 15, 10) \le 76.
$$

Each codeword has length 20 over `{A, C, G, T}` and contains exactly
ten GC letters (`C` or `G`), with pairwise Hamming distance at least
15 across all $\binom{53}{2} = 1{,}378$ unordered pairs (in fact, a
two-distance code attaining only distances 15 and 16). This claims only
the untouched ordinary constant-GC cell $(20, 15, 10)$ (first table, no
reverse-complement constraint), smashing every published benchmark
(+60.61% over Gaborit–King 2010 / SAMP 2011, +76.67% over doubled
Aboluion–Smith–Perkins 2012 / *The Art of DNA Strings* Table XII, and
+10.42% beyond the $\mathbb{F}_4$-linear punctured simplex slice 48,
with zero open PRs on either the ordinary or reverse-complement
$(20, 15, 10)$ cell) while reaching 69.74% of the proven upper bound 76
(cutting 2 words below the raw Delsarte association-scheme LP ceiling
$78.6207 \to 78$ and 1 word below the direct 4,355-cell occupancy-LP
ceiling 77 via an exact 3-term pure-integer PSD + single-AT Johnson
certificate). The exact maximum remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 33 | 20 | 60.61% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) & *The Art of DNA Strings* Table XII ($2 \times 15$) | 30 | 23 | 76.67% |

The June 23, 2010 Gaborit–King first table incorporates Smith, Aboluion,
Montemanni, and Perkins (2011, *Discrete Mathematics* 311, 1207–1219)
and records 33 for $A_4^{\mathrm{GC}}(20, 15, 10)$, while
Aboluion–Smith–Perkins (2012, Table 8) and Limbachiya–Rao–Gupta (*The
Art of DNA Strings*, 2016, Table XII) list 15 for the
reverse-complement cell $(20, 15, 10)$ ($2 \times 15 = 30$ words).
Over $\mathbb{F}_4$, the unique largest linear code of length 20 and
minimum distance 15 is the punctured simplex code $[20, 3, 15]_4$ of
size 64 (corresponding to the Desarguesian spread $\mathrm{PG}(2, 4)$
in $\mathrm{PG}(5, 2)$), whose best constant-GC affine slice gives 48
words ($64 - 16$). Stepping outside $\mathbb{F}_4$-linearity to an
explicit **non-Desarguesian spread of $\mathrm{PG}(5, 2)$** yields an
$\mathbb{F}_2$-additive $(20, 2^6 = 64, 15)_4$ two-weight code whose 20
GC functionals form the exact Fourier symmetric difference
$T_{53} = A \Delta B \subset \mathbb{F}_2^6 \setminus \{0\}$
($|A| = 16$, $|B| = 8$, $|A \cap B| = 2$), concentrating 53 of 64
codewords ($82.81\%$, a $4.70\times$ enrichment over the uniform
weight-10 density $\binom{20}{10}/2^{20} = 17.62\%$) at exact GC
weight 10.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations or true divisions (`/`). Its second line
matches `claim.json` byte-for-byte. Its first JSON line contains the
exact parameters, the 20 kept and 1 omitted spread lines of
$\mathrm{PG}(5, 2)$, the parent weight distribution, the exact pairwise
distance histogram, the upper-bound certificate metrics, and all 53
sorted literal 20-character ASCII DNA strings verbatim under `"words"`
(no compression or custom decoder needed):

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

words = record["words"]
assert len(words) == 53 and len(set(words)) == 53
assert claim == {"interval": [str(record["lower_bound"]), str(record["upper_bound"])]}
```

With only `run.py` mounted read-only, the official offline Docker
command (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1
--memory 2g --read-only`) ran in 1.095 s wall time on run 1 and 0.602 s
on run 2 (0.0428 s inner Python time), peaked at 11,792 KiB (11.52 MiB)
process RSS, emitted 2,181 bytes of stdout (< 950,000 bytes), and
produced byte-identical output across both runs with empty stderr. Both
`-O` and `-OO` exited with status 1 and empty stdout. Static AST
inspection confirmed zero float literals, zero `float` references, zero
`ast.Div` (`/`) nodes, and stdlib-only imports (`functools`, `json`,
`math`, `operator`).

Inside `run.py`, the complete 21-line partition of
$\mathbb{F}_2^6 \setminus \{0\}$ (`a ^ b == c` on every line), the
alignment with $T_{53} = A \Delta B$ and `G_SHIFT = 0xfc000`, all 64
codewords of the additive parent code (exact weight distribution
`0: 1, 15: 48, 16: 15`), every literal 20-character ASCII DNA string
(length 20, alphabet `{A, C, G, T}`, exact GC weight 10, exact
distinctness), and all $\binom{53}{2} = 1{,}378$ unordered pairs
directly on the emitted ASCII strings are exhaustively verified before
printing.

In addition, an independent zero-assumption C++20 brute-force auditor
read only line 1 of the Docker stdout (`"words":[...]`), parsed all 53
literal 20-character strings, checked strict sortedness, distinctness,
alphabet `{A, C, G, T}`, and exact GC weight 10, and brute-forced all
$\binom{53}{2} = 1{,}378$ unordered pairs. Zero pairs had distance
below 15 (attaining exact minimum 15, e.g. `ACACGTTGCATGCATCAGTG` and
`ACAGTCAGTCAGTCGACAGT`), matching `run.py`'s exact two-distance
histogram digit-for-digit:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 15 | 1,036 |
| 16 | 342 |
| **Total** | **1,378** |

## Construction

### Classification of $\mathbb{F}_2$-additive $(20, 2^6, 15)_4$ codes as spreads of $\mathrm{PG}(5, 2)$

Encode `{A, T, C, G}` by two bits $(g_j, t_j) \in \mathbb{F}_2^2$,
where $g_j$ is the GC indicator (`0` for `{A, T}`, `1` for `{C, G}`)
and $t_j$ is the within-class bit (`A=00`, `T=01`, `C=10`, `G=11`).
In any 6-dimensional $\mathbb{F}_2$-additive code
$C = \{(g(u), t(u)) : u \in \mathbb{F}_2^6\} \subset \mathbb{F}_4^{20}$,
each coordinate $j \in \{0, \dots, 19\}$ is specified by two linear
functionals $a_j, b_j \in \mathbb{F}_2^6$, contributing the Hamming
weight indicator
$\mathbf{1}[\langle a_j, u \rangle \lor \langle b_j, u \rangle] =
\frac{3}{4} - \frac{1}{4}\bigl((-1)^{\langle a_j, u \rangle} +
(-1)^{\langle b_j, u \rangle} + (-1)^{\langle a_j \oplus b_j, u \rangle}\bigr)$.
Let $m(v)$ count the multiplicity of $v \in \mathbb{F}_2^6 \setminus \{0\}$
across the 60 functionals $\{a_j, b_j, a_j \oplus b_j\}_{j=0}^{19}$,
and set $S(u) = \sum_{v \neq 0} m(v) (-1)^{\langle v, u \rangle} =
4(15 - \mathrm{wt}(u))$.
Minimum distance $\ge 15$ requires $S(u) \le 0$ for all $u \neq 0$.
Averaging $S(u)$ over the hyperplane $H_v = \{u : \langle v, u \rangle = 0\}$
gives $32\,m(v) = S(0) + \sum_{u \in H_v \setminus \{0\}} S(u) \le 60$,
forcing $m(v) \in \{0, 1\}$ for every $v \in \mathbb{F}_2^6 \setminus \{0\}$.
Hence the 20 triples $\{a_j, b_j, a_j \oplus b_j\}$ MUST be 20
pairwise-disjoint projective lines (2-dimensional subspaces) of
$\mathrm{PG}(5, 2)$, whose three omitted vectors automatically form the
21st line of a complete 21-line spread of $\mathrm{PG}(5, 2)$, giving
exact parent weight distribution $(0: 1,\ 15: 48,\ 16: 15)$.

### Fourier symmetric difference $T_{53} = A \Delta B$ and non-Desarguesian spread

Shifting the GC coordinate by $G_{\mathrm{SHIFT}} \in \mathbb{F}_2^{20}$
sets sign $s_j = (-1)^{(G_{\mathrm{SHIFT}})_j} \in \{\pm 1\}$ on each
GC functional $a_j$. A codeword $u \in \mathbb{F}_2^6$ has exact GC
weight 10 if and only if the Walsh sum vanishes:

$$
E(u) = 2 w_{\mathrm{GC}}(u) - 20
= \sum_{j=0}^{19} s_j (-1)^{\langle a_j, u \rangle} = 0.
$$

Define the 4-dimensional affine subspace
$A = \{v \in \mathbb{F}_2^6 : v_5 = 1,\ v_4 = 0\}$ ($|A| = 16$,
$|V_A^\perp| = 4$) and the 3-dimensional affine subspace
$B = \{v \in \mathbb{F}_2^6 : v_1 = 1,\ v_2 = 0,\ v_3 = 0\}$ ($|B| = 8$,
$|V_B^\perp| = 8$), which intersect in the 2-point affine line
$A \cap B = \{34, 35\}$ and avoid $0$. Setting $f = \mathbf{1}_A -
\mathbf{1}_B$ gives support $T_{53} = A \Delta B$ of size
$(16 - 2) + (8 - 2) = 20$ (14 points in $A \setminus B$ with sign $+1$,
6 points in $B \setminus A$ with sign $-1$). Because
$V_A^\perp \cap V_B^\perp = \{0\}$, the Walsh transform
$E = \hat{\mathbf{1}}_A - \hat{\mathbf{1}}_B$ is supported strictly on
$V_A^\perp \cup V_B^\perp$ of size $4 + 8 - 1 = 11$, leaving
**$64 - 11 = 53$ exact zeros** (all 53 words at GC weight 10; the 11
dropped words have GC weights `2: 1, 6: 5, 14: 3, 18: 2`).

Crucially, an exhaustive check over all $\mathrm{PGL}(3, 4)$ orbits of
$(A, B)$ in the Desarguesian spread $\mathrm{PG}(2, 4)$ (both
$\mathbb{F}_4$-hyperplane and non-$\mathbb{F}_4$ 4-subspaces, with
$0 \notin A \cap B$ and $0 \in A \cap B$) shows that $A \Delta B$ hits
at most 17 distinct Desarguesian lines — never 20. Thus no
$\mathbb{F}_4$-linear $[20, 3, 15]_4$ code can realize $T_{53}$ (its
best affine slice gives 48 words). Completing $T_{53}$ via backtracking
in $\mathrm{PG}(5, 2)$ yields an explicit **non-Desarguesian spread**
of 20 kept lines plus omitted line $(1, 14, 15)$:

- 14 lines with $a_j \in A \setminus B$ (`G_SHIFT` bit `0`):
  `(32, 16, 48)`, `(33, 20, 53)`, `(36, 24, 60)`, `(37, 27, 62)`,
  `(38, 29, 59)`, `(39, 30, 57)`, `(40, 10, 34)`, `(41, 17, 56)`,
  `(42, 23, 61)`, `(43, 28, 55)`, `(44, 26, 54)`, `(45, 25, 52)`,
  `(46, 31, 49)`, `(47, 12, 35)`.
- 6 lines with $a_j \in B \setminus A$ (`G_SHIFT = 0xfc000`, bits `14..19`):
  `(2, 5, 7)`, `(3, 8, 11)`, `(18, 4, 22)`, `(19, 6, 21)`,
  `(50, 13, 63)`, `(51, 9, 58)`.

Extensive supplementary searches (180 distinct $\mathrm{PG}(5, 2)$
spread completions of $T_{53}$ with deep single-word SA, 1-word and
3-word drop-and-refill, cold-start PAWS, Paley $H_{20}$ without $K_1$,
partial $\mathrm{GH}(4, 5)$ over $V_4$ and $\mathbb{Z}_4$, and cyclic /
group-orbit codes under $C_{19}$, $C_{20}$, $A_5$, $F_{20}$,
$C_{10} \times C_2$, $C_{10}$, and $C_5$) found no larger code at
$A_4^{\mathrm{GC}}(20, 15, 10)$.

### Context among remaining untouched ordinary $n = 20$ cells

With `#758 (mrcoven94-72)` claiming $(20, 9, 10)$ and `#766 (mrcoven94-79)`
claiming $(20, 14, 10)$, the remaining untouched ordinary $n = 20$ cells
compare as follows:

- **`A_4^{GC}(20, 15, 10)` (selected)**: 53 vs 33 GK / 30 ($2 \times$
  ASP) (**+60.61%** / **+76.67%**, zero open RC PRs), paired with exact
  3-term PSD + Johnson upper bound 76 ($53/76 = 69.74\%$ of UB).
- `A_4^{GC}(20, 13, 10)`: no linear $[20, 5, 13]_4$ code exists (Grassl
  Griesmer/LP bound $d_{\max}(20, 5)_4 = 12$); best $\mathbb{F}_2$-additive
  slice gave 164 vs 167 GK.
- `A_4^{GC}(20, 12, 10)`: 764 from $\mathrm{QR}(29)$ $[20, 5, 12]_4$
  (= $2 \times$ `#740`, +0%).
- `A_4^{GC}(20, 11, 10)`: 1,840 from $\mathrm{QR}(29)$ 4-coset ball
  (below $2 \times$ `#729` = 2,124).
- `A_4^{GC}(20, 10, 10)`: 12,208 from $\mathrm{QR}(29)$ 31-coset ball
  (+0.46% over $2 \times$ `#701` = 12,152).
- `A_4^{GC}(20, 8, 10)`: 371,136 from $\mathrm{QR}(19)$ $[20, 10, 8]_4$
  (+0.44% over GK 369,512).
- `A_4^{GC}(20, d, 10)` for $d \in \{5, 6, 7\}$: Gaborit–King entries
  already match optimal linear $[20, 14, 5]_4$, $[20, 13, 6]_4$, and
  $[20, 11, 7]_4$ slices.

## Exact upper certificate

For $A_4^{\mathrm{GC}}(20, 15, 10)$, the raw Delsarte association-scheme
LP gives $78.620690$ ($\le 78$) and the global cutting-plane LP over
all 4,355 occupancy cells $(a, b, c, d)$ tightens this only by 1 to
77. Puncturing at a single AT coordinate ($s = 1$, $(a, b) = (0, 1)$)
sharpens the bound further to **76** ($-2$ below raw LP, $-2.56\%$)
through a completely transparent 3-term pure-integer proof.

### Step 1: Exact 3-term PSD proof of $A_4^{\mathrm{GC}}(19, 15, 10) \le 19$

For any ordered pair of words in $S(19, 10)$ ($N_{\mathrm{sub}} = 19$,
$W_{\mathrm{sub}} = 10$), let $r$ count GC-to-AT changes (equally
AT-to-GC changes), let $u = 10 - r$ and $v = 9 - r$ count common GC and
common AT positions, and let $j, t$ count mismatches inside those two
common parts, so the Hamming distance is $d = 2r + j + t$. The degree-1
association-scheme kernels

$$
K_a(u, j) K_b(v, t)
\sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i}
(u - a)_{\ell - i} (v - b)_{\ell - i} (r)_i^2
$$

are positive semidefinite for $(a, b, \ell) \in \{(0, 0, 1),\ (0, 1, 0),\ (1, 0, 0)\}$,
evaluating explicitly to $uv - r^2 = 90 - 19r$, $v - 2t = 9 - r - 2t$,
and $u - 2j = 10 - r - 2j$. Taking the exact positive integer weights
`(2, 19, 19)` produces the combined positive semidefinite kernel

$$
P_{19}(r, j, t)
= 2(90 - 19r) + 19(9 - r - 2t) + 19(10 - r - 2j)
= 541 - 38(2r + j + t)
= 541 - 38 d.
$$

Thus $P_{19}(0, 0, 0) = 541$, and across all 123 admissible off-diagonal
triples with $2r + j + t \ge 15$, $\max P_{19}(r, j, t) = 541 - 38 \times 15
= -29$. For any hypothetical code of size $m = 20$ in $S(19, 10)$ with
minimum distance $\ge 15$, the sum of $P_{19}$ over all $20^2$ ordered
pairs is simultaneously $\ge 0$ (by positive semidefiniteness) and at most

$$
20 \times 541 + 20 \times 19 \times (-29) = 20 \times (-10) = -200 < 0,
$$

a contradiction proving $A_4^{\mathrm{GC}}(19, 15, 10) \le 19$. (Remark:
this subcode bound is exact — a cyclic resolvable $2$-$(20, 5, 4)$
design over $\mathbb{Z}_{19} \cup \{\infty\}$ with base blocks
$\{\infty, 3, 5, 6, 14\}$, $\{1, 2, 10, 15, 17\}$, $\{9, 11, 12, 16, 18\}$,
$\{0, 4, 7, 8, 13\}$ realizes 19 constant-GC words at $(19, 15, 10)$
with all pairwise distances equal to 15, so $A_4^{\mathrm{GC}}(19, 15, 10)
= 19$.)

### Step 2: Single-AT Johnson double-counting to $A_4^{\mathrm{GC}}(20, 15, 10) \le 76$

Let $C \subset S(20, 10)$ have minimum Hamming distance $\ge 15$. There
are $2 \times 20 = 40$ single-AT coordinate cells $(i, c)$ with
$i \in \{0, \dots, 19\}$ and $c \in \{\texttt{A}, \texttt{T}\}$. Every
word $x \in C$ has exactly $20 - 10 = 10$ AT positions and therefore
falls in exactly 10 cells. Deleting coordinate $i$ from the subcode
$C_{i, c} = \{x \in C : x_i = c\}$ leaves a code in $S(19, 10)$ of
minimum distance $\ge 15$, so $|C_{i, c}| \le A_4^{\mathrm{GC}}(19, 15, 10)
\le 19$. Double-counting word–cell incidences yields

$$
10\,|C| = \sum_{i=0}^{19} \bigl(|C_{i, \texttt{A}}| + |C_{i, \texttt{T}}|\bigr)
\le 40 \times 19 = 760
\implies |C| \le 76.
$$

## Credits and overlap

Gaborit–King (2010), Smith–Aboluion–Montemanni–Perkins (2011),
Aboluion–Smith–Perkins (2012), and Limbachiya–Rao–Gupta (*The Art of DNA
Strings*, 2016) supply the benchmarks and earlier coding constructions.
The pure-integer association-scheme PSD and Johnson dual framework
builds on `#636`, `#646`, `#667`, `#681`, `#686`, `#707`, `#717`,
`#725`, `#734`, `#742`, `#758 (mrcoven94-72)` ($A_4^{\mathrm{GC}}(20, 9, 10)$),
and `#766 (mrcoven94-79)` ($A_4^{\mathrm{GC}}(20, 14, 10)$).

Related constructions and certificate work include
[#773 (mrcoven94-84), #772 (mrcoven94-83)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/772),
[#770 (mrcoven94-82)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/770),
[#768 (mrcoven94-81)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/768),
[#767 (mrcoven94-80)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/767),
[#766 (mrcoven94-79)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/766),
[#765 (mrcoven94-78)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/765),
[#764 (mrcoven94-77)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/764),
[#763 (mrcoven94-76)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/763),
[#762 (mrcoven94-75)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/762),
[#760 (mrcoven94-74)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/760),
[#759 (mrcoven94-73)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/759),
[#758 (mrcoven94-72)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/758),
[#756 (mrcoven94-71)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/756),
[#754 (mrcoven94-70)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/754),
[#753 (mrcoven94-69)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/753),
[#751 (mrcoven94-68)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/751),
[#750 (mrcoven94-67)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/750),
[#749 (mrcoven94-66)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/749),
[#747 (mrcoven94-65)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/747),
[#746 (mrcoven94-64)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/746),
[#745 (mrcoven94-63)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/745),
[#744 (mrcoven94-62)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/744),
[#742 (mrcoven94-61)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/742),
[#741 (mrcoven94-60)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/741),
[#740 (mrcoven94-59)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/740),
[#739 (mrcoven94-58)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/739),
[#738 (mrcoven94-57)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/738),
[#734 (mrcoven94-56)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/734),
[#733 (mrcoven94-55)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/733),
[#732 (mrcoven94-54)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/732),
[#731 (mrcoven94-53)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/731),
[#729 (mrcoven94-52)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/729),
[#728 (mrcoven94-51)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/728),
[#727 (mrcoven94-50)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/727),
[#725 (mrcoven94-49)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/725),
[#724 (mrcoven94-48)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/724),
[#721 (mrcoven94-47)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/721),
[#720 (mrcoven94-46)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/720),
[#719 (mrcoven94-45)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/719),
[#718 (mrcoven94-44)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/718),
[#717 (mrcoven94-43)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/717),
[#716 (mrcoven94-42)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/716),
[#715 (mrcoven94-41)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/715),
[#714 (mrcoven94-40)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/714),
[#713 (mrcoven94-39)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/713),
[#712 (mrcoven94-38)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/712),
[#707 (mrcoven94-37)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/707),
[#705 (mrcoven94-36)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/705),
[#704 (mrcoven94-35)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/704),
[#702 (mrcoven94-34)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/702),
[#701 (mrcoven94-33)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/701),
[#686 (mrcoven94-32)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/686),
[#681 (mrcoven94-31)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/681),
[#680 (mrcoven94-30)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/680),
[#677 (mrcoven94-29)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/677),
[#675 (mrcoven94-28)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/675),
[#674 (mrcoven94-27)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/674),
[#672 (mrcoven94-26)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/672),
[#668 (mrcoven94-25)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/668),
[#667 (mrcoven94-24)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/667),
[#664 (mrcoven94-23)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/664),
[#662 (mrcoven94-22)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/662),
[#659 (mrcoven94-21)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/659),
[#656 (mrcoven94-20)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/656),
[#652 (mrcoven94-19)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/652),
[#650 (mrcoven94-18)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/650),
[#647 (mrcoven94-17)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/647),
[#646 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/646),
[#640 (mrcoven94-15)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/640),
[#636 (mrcoven94-14)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/636),
[#630 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/630),
[#625 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/625),
[#619 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619),
[#614 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614),
[#609 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609),
[#598 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598),
[#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595),
[#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583),
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475),
[#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421),
and [#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443).

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
(maximum length 16) and all 92 matching open PRs #60, #98, #302, #371,
#396, #421, #443, #455, #475, #480, #552, #567, #579, #581, #583, #595,
#598, #609, #614, #619, #625, #630, #636, #640, #646, #647, #650, #652,
#656, #659, #662, #664, #667, #668, #672, #674, #675, #677, #680, #681,
#686, #701, #702, #704, #705, #707, #712, #713, #714, #715, #716, #717,
#718, #719, #720, #721, #724, #725, #727, #728, #729, #731, #732, #733,
#734, #738, #739, #740, #741, #742, #744, #745, #746, #747, #749, #750,
#751, #753, #754, #756, #758, #759, #760, #762, #763, #764, #765, #766,
#767, #768, #770, and #772. Zero open PRs claim $(20, 15, 10)$ on
either table (among length-20 PRs, only `#758 (mrcoven94-72)` at
$(20, 9, 10)$ and `#766 (mrcoven94-79)` at $(20, 14, 10)$ target
ordinary constant-GC, while `#443`, `#636`, `#650`, `#652`, `#677`,
`#681`, `#701`, `#729`, and `#740` target the secondary
reverse-complement table at other distances).

# 41,896 ordinary constant-GC words at (20, 9, 10)

$$
41{,}896 \le A_4^{\mathrm{GC}}(20, 9, 10) \le 1{,}194{,}316.
$$

Each codeword has length 20 over `{A, C, G, T}` and contains exactly
ten GC letters (`C` or `G`), with pairwise Hamming distance at least
nine across all $\binom{41{,}896}{2} = 877{,}616{,}460$ unordered pairs.
This claims only the untouched ordinary constant-GC cell $(20, 9, 10)$
(first table, no reverse-complement constraint), shattering every
published and open benchmark (+70.64% over Gaborit–King 2010 / SAMP
2011, +82.92% over doubled Aboluion–Smith–Perkins 2012 / *The Art of DNA
Strings* Table XII, and +73.01% over doubling the open reverse-complement
record `#681`) while cutting 4,270 below the raw Delsarte
association-scheme LP ceiling ($1{,}198{,}586 \to 1{,}194{,}316$,
$-0.36\%$) via an exact pure-integer PSD + occupancy dual certificate.
The exact maximum remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 24,552 | 17,344 | 70.64% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) & *The Art of DNA Strings* Table XII ($2 \times 11{,}452$) | 22,904 | 18,992 | 82.92% |
| Doubled open RC record [#681 (mrcoven94-31)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/681) ($2 \times 12{,}108$) | 24,216 | 17,680 | 73.01% |

The June 23, 2010 Gaborit–King first table incorporates Smith, Aboluion,
Montemanni, and Perkins (2011, *Discrete Mathematics* 311, 1207–1219)
and records $24{,}552$ for $A_4^{\mathrm{GC}}(20, 9, 10)$, while
Aboluion–Smith–Perkins (2012, Table 8) and Limbachiya–Rao–Gupta (*The
Art of DNA Strings*, 2016, Table XII) list $11{,}452$ for the
reverse-complement cell $(20, 9, 10)$ ($2 \times 11{,}452 = 22{,}904$
words) and `#681` raised the RC cell to $12{,}108$ ($24{,}216$ words).
Dropping the fixed-point-free reverse-complement involution unlocks an
asymmetric single-free-coordinate **112-coset Ahlswede–Khachatrian
diameter-3 ball** $S_9 = \mathbb{F}_4 \times B_1(9)$ inside the
extended quadratic-residue code $\mathrm{QR}(29)$ $[30, 15, 12]_4$ over
$\mathbb{F}_4$, generating $112 \times 1{,}024 = 114{,}688$ words of
minimum distance 9 (nearly double optimal linear $[20, 8, 9]_4 =
65{,}536$). Scaling the 20 kept coordinates by the Hermitian conjugate
of a full-weight-20 base codeword forces even GC parity across all 15
rows and Watson–Crick self-complementarity ($K_1$), and shifting by
`0x3CC00` concentrates 41,896 words ($36.53\%$, a $2.07\times$
enrichment over the uniform weight-10 density $\binom{20}{10}/2^{20} =
17.62\%$) at exact GC weight 10.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations or true divisions (`/`). Its second line
matches `claim.json` byte-for-byte. Its first JSON line contains the
exact parameters, the 15 scaled $\mathbb{F}_4$ rows, the exact
difference-coset and upper-bound certificate metrics, the SHA-256 digest
of the concatenated word block, and all 41,896 sorted literal
20-character ASCII DNA strings verbatim under `"words_concat"`
(837,920 ASCII characters, no compression or custom decoder needed):

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

raw = record["words_concat"]
words = [raw[20 * i : 20 * (i + 1)] for i in range(41896)]
assert len(words) == 41896 and len(set(words)) == 41896
assert claim == {"interval": [str(record["lower_bound"]), str(record["upper_bound"])]}
```

With only `run.py` mounted read-only, the official offline Docker
command (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1
--memory 2g --read-only`) ran in 2.093 s wall time on run 1 and 1.068 s
on run 2 (0.3535 s inner Python time), peaked at 23,700 KiB (23.14 MiB)
process RSS, emitted 839,422 bytes of stdout (< 950,000 bytes), and
produced byte-identical output across both runs with empty stderr. Both
`-O` and `-OO` exited with status 1 and empty stdout. Static AST
inspection confirmed zero float literals, zero `float` references, zero
`ast.Div` (`/`) nodes, and stdlib-only imports (`functools`, `hashlib`,
`json`, `math`).

Inside `run.py`, all 1,023 nonzero words of the linear base code $C_0$
(minimum weight 12) and all 1,407 distinct nonzero difference cosets
$u \in S_9 - S_9$ ($1{,}407 \times 1{,}024 = 1{,}440{,}768$ words,
certifying all $\binom{114{,}688}{2} = 6{,}576{,}611{,}328$ unordered
pairs of the 112-coset ball with zero assumptions on $\mathrm{QR}(29)$)
are exhaustively verified via 1024-bit exact integer parallel addition,
followed by direct verification of length 20, alphabet `{A, C, G, T}`,
exact GC weight 10, exact distinctness, and exact Watson–Crick closure
across all 41,896 materialized ASCII strings.

In addition, an independent zero-assumption C++20 brute-force auditor
read only line 1 of the Docker stdout (`words_concat`), sliced all
41,896 literal 20-character strings, checked strict sortedness,
distinctness, alphabet `{A, C, G, T}`, exact GC weight 10, exact
Watson–Crick self-complementarity ($41{,}896/41{,}896$), and directly
brute-forced all $\binom{41{,}896}{2} = 877{,}616{,}460$ unordered
pairs in 9.89 s. Zero pairs had distance below 9 (attaining exact
minimum 9, e.g. `AAAAAAAAGCCCTTGGGGGC` and `AAAAACGCAGTGTTGGGTGG`),
with exact pairwise Hamming distance distribution:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 9 | 4,915,200 |
| 10 | 7,829,444 |
| 11 | 30,849,176 |
| 12 | 31,041,164 |
| 13 | 136,292,136 |
| 14 | 97,659,652 |
| 15 | 236,626,724 |
| 16 | 104,990,576 |
| 17 | 161,298,528 |
| 18 | 38,360,696 |
| 19 | 25,718,780 |
| 20 | 2,034,384 |
| **Total** | **877,616,460** |

## Construction

### Extended $\mathrm{QR}(29)$ $[30, 15, 12]_4$ and the 112-coset diameter-3 ball

Let $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ with $\omega^2 + \omega
+ 1 = 0$, encoded as integers `0, 1, 2, 3` with XOR addition and
Hermitian conjugation $\bar{x} = x^2$. Label the 30 coordinates by
$\mathbb{P}^1(\mathbb{F}_{29}) = \{0, \dots, 28, \infty\}$ (with
$\infty$ stored as `29`). For each residue $i \in \mathbb{F}_{29}$,
define the row having $\omega$ at $i$ and $\infty$, $1$ at $j$ when
$j - i$ is a nonzero square modulo 29, and $0$ elsewhere. Their
$\mathbb{F}_4$-span is the Hermitian self-dual extended
quadratic-residue code $\mathrm{QR}(29)$ of parameters $[30, 15, 12]_4$.

Consider the fixed-point-free involution $J(x) = 2/x \pmod{29}$ with
$0 \leftrightarrow \infty$, and split the 15 $J$-pairs into five
deleted pairs $D = \{0, \infty, 1, 2, 3, 20, 8, 22, 9, 26\}$ and ten
kept pairs
$B = \{4, 15, 5, 12, 6, 10, 7, 21, 11, 16, 13, 18, 14, 25, 17, 24, 19,
23, 27, 28\}$.
Putting $\mathrm{QR}(29)$ into reduced row echelon form in column order
$(D, B)$ yields pivots on the first ten columns $0, \dots, 9$ together
with five base rows $R_{10}, \dots, R_{14}$ supported strictly on $B$,
which generate a $[20, 5, 12]_4$ base code $C_0$ of $1{,}024$ words.

For any set of patterns $S \subset \mathbb{F}_4^{10}$ of Hamming
diameter at most $\delta$, collecting all codewords of $\mathrm{QR}(29)$
whose projection on $D$ lies in $S$ and deleting $D$ loses at most
$\delta$ units of distance, leaving minimum Hamming distance at least
$12 - \delta$. At $d = 9$ ($\delta = 3$), the Ahlswede–Khachatrian
maximum diameter-3 set in $\mathbb{F}_4^{10}$ frees one coordinate
(`FREE_COORD = 0`, corresponding to residue $0 \in D$) and allows at
most one nonzero symbol across the remaining nine deleted coordinates:

$$
S_9 = \mathbb{F}_4 \times B_1(9) \subset \mathbb{F}_4^{10},
\qquad |S_9| = 4 \times (1 + 9 \times 3) = 112.
$$

This nonlinear union of 112 cosets of $C_0$ contains
$112 \times 1{,}024 = 114{,}688$ codewords of minimum distance 9.
Notably, a reverse-complement code enforced via the fixed-point-free
involution $J$ cannot free a single coordinate $0$ without also freeing
its mate $J(0) = \infty$ (which would raise the diameter to 4 and drop
the distance to 8); dropping the RC constraint unlocks all 112 cosets.
Exhaustive computation over all $4^{10} = 1{,}048{,}576$ cosets of $C_0$
in $\mathrm{QR}(29)$ confirmed that $S_9$ admits zero whole-coset
extensions at $d = 9$.

### Hermitian-dual coordinate scaling and GC concentration

Map $\mathbb{F}_4 \to \{\texttt{A}, \texttt{T}, \texttt{C}, \texttt{G}\}$
via $0 \mapsto \texttt{A},\ 1 \mapsto \texttt{T},\ \omega \mapsto
\texttt{C},\ \omega^2 \mapsto \texttt{G}$, so the GC indicator bit of
symbol $s$ is its trace $g(s) = \mathrm{Tr}_{\mathbb{F}_4/\mathbb{F}_2}(s)
= (s \gg 1) \mathbin{\&} 1$. By Hermitian self-duality of
$\mathrm{QR}(29)$, every base codeword $h \in C_0$ is
Hermitian-orthogonal to all 15 rows on $B$. Picking a full-weight-20
word $h \in C_0$ and scaling coordinate $j \in B$ by its Hermitian
conjugate $m_j = \bar{h}_j = h_j^2 \in \{1, \omega, \omega^2\}$:

$$
\mathrm{MULTS} = (2, 3, 3, 2, 1, 1, 1, 1, 2, 3, 3, 2, 2, 3, 3, 2, 2, 3, 2, 3)
$$

simultaneously achieves two exact algebraic properties (while preserving
all Hamming distances identically):

1. **Universal even GC parity**: $\sum_{j=0}^{19} m_j c_j = 0$ in
   $\mathbb{F}_4$ for all $c \in \mathrm{QR}(29)|_B$, so
   $\sum_{j=0}^{19} g(m_j c_j) = \mathrm{Tr}(0) = 0$ on all 15 rows and
   all $114{,}688$ codewords of the 112-coset ball (doubling the baseline
   weight-10 density from $17.62\%$ to $35.24\%$).
2. **Watson–Crick self-complementarity**: scaling $h$ itself produces
   $(1, 1, \dots, 1) \in m \odot C_0$, contributing the exact complement
   kernel $K_1 = \{\texttt{0x00000}, \texttt{0xFFFFF}\}$.

Applying the exact coordinatewise shift $\omega \cdot \mathbf{1}_{G_{\mathrm{SHIFT}}}$
with `G_SHIFT = 0x3CC00` (toggling $\{\texttt{A}, \texttt{T}\}
\leftrightarrow \{\texttt{C}, \texttt{G}\}$ on six positions, preserving
even GC parity and Hamming distances) selects 41,896 weight-10 words
across the 112 cosets (between 256 and 476 weight-10 words per coset),
found as the global winner across an exact Krawtchouk-syndrome sweep of
all 1,001 negation-symmetric splits, all 3,003 involution $J$-splits,
order-5 and order-10 $\mathrm{PSL}(2, 29)$ Möbius splits, coordinate
swaps, 6,000+ random splits (80,000+ full-weight duals total), and
unrestricted multiplier hill-climbing.

### Screening across untouched ordinary $n = 20$ cells

Before locking `A_4^{GC}(20, 9, 10)`, I screened untouched ordinary
constant-GC cells $A_4^{\mathrm{GC}}(20, d, 10)$ for $d \in \{8, \dots,
15\}$ against Gaborit–King (2010), SAMP (2011), $2 \times$ ASP (2012),
*The Art of DNA Strings*, and $2 \times$ every open RC PR at length 20:

- **`A_4^{GC}(20, 9, 10)` (selected)**: $41{,}896$ vs $24{,}552$ GK /
  $22{,}904$ ($2 \times$ ASP) / $24{,}216$ ($2 \times$ `#681`)
  (**$+70.64\%$** / **$+82.92\%$** / **$+73.01\%$**), paired with exact
  global occupancy-LP upper bound $1{,}194{,}316$ ($-4{,}270$ below raw
  LP $1{,}198{,}586$).
- `A_4^{GC}(20, 15, 10)`: $48$ from punctured Simplex $[20, 3, 15]_4$
  vs $33$ GK / $30$ ($2 \times$ ASP) ($+45.45\%$ / $+60.00\%$).
- `A_4^{GC}(20, 14, 10)`: $96$ from PAWS additive
  $\langle [10, 5, 4]_2^{\mathrm{dbl}}, \texttt{0x55555} \rangle \times K_1$
  vs $69$ GK / $66$ ($2 \times$ ASP) ($+39.13\%$ / $+45.45\%$).
- `A_4^{GC}(20, 13, 10)`: $176$ from PAWS additive
  $\langle [10, 6, 3]_2^{\mathrm{dbl}}, \texttt{0x55555} \rangle \times K_1$
  vs $167$ GK ($+5.39\%$).
- `A_4^{GC}(20, 12, 10)`: $764$ from $\mathrm{QR}(29)$ $[20, 5, 12]_4$
  (= $2 \times$ `#740`, $+0\%$ over doubling `#740`).
- `A_4^{GC}(20, 11, 10)`: $1{,}840$ from $\mathrm{QR}(29)$ 4-coset ball
  (below $2 \times$ `#729` $= 2{,}124$).
- `A_4^{GC}(20, 10, 10)`: $12{,}208$ from $\mathrm{QR}(29)$ 31-coset
  ball ($+107.55\%$ over GK $5{,}882$, but only $+0.46\%$ over $2 \times$
  `#701` $= 12{,}152$).
- `A_4^{GC}(20, 8, 10)`: $371{,}136$ from Euclidean self-dual
  $\mathrm{QR}(19)$ $[20, 10, 8]_4$ ($+0.44\%$ over GK $369{,}512$).

## Exact upper certificate

A code of size $m = 1{,}194{,}317$ in $S(20, 10)$ with minimum Hamming
distance 9 (and any larger code, by taking a subset of size
$1{,}194{,}317$) is excluded by an exact pure-integer association-scheme
LP dual with integer occupancy cuts, independently of the lower-bound
construction. This tightens the raw Delsarte association-scheme LP bound
($m \le 1{,}198{,}586.4852$, i.e. $A_4^{\mathrm{GC}}(20, 9, 10) \le
1{,}198{,}586$) by 4,270 words ($-0.36\%$) to $1{,}194{,}316$, matching
the global cutting-plane boundary over all 2,210 symmetrized
$(a, b, c, d)$ occupancy cells and improving by 250,028 over the best
punctured Johnson subcode bound ($1{,}444{,}344$).

For an ordered pair of weight-10 words, let $r$ count GC-to-AT changes
(and equally AT-to-GC changes), let $u = v = 10 - r$ count common GC and
common AT positions, and let $j, t$ count mismatches in those two common
parts. The Hamming distance is $2r + j + t$.

### Positive semidefinite kernels

Choosing disjoint sets of $a$ GC and $b$ AT positions with signs within
each class and an ordered list of $\ell$ disjoint ordered pairs on the
unused positions yields the positive semidefinite kernel vanishing for
$a > u$ or $b > v$ and otherwise equal to

$$
K_a(u, j) K_b(v, t)
\sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i}
(u - a)_{\ell - i} (v - b)_{\ell - i} (r)_i^2,
$$

where $K_a(u, j) = [z^a](1 - z)^j(1 + z)^{u - j}$ and $(x)_i$ denotes
the falling factorial.

### Integer occupancy bounds

Specifying letters at $a$ GC and $b$ AT positions and classes at $c$
more GC and $d$ more AT positions on distinct coordinates gives the
shared-cell kernel

$$
G_{abcd} = \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}.
$$

Across $L = \binom{20}{a}\binom{20-a}{b}\binom{20-a-b}{c}\binom{20-a-b-c}{d}
2^{a+b}$ cells and $Q = m\binom{10}{a}\binom{10}{b}\binom{10-a}{c}\binom{10-b}{d}$
hits, writing $Q = qL + e$ with $0 \le e < L$ yields the exact integer
lower bound $(L - e)q^2 + e(q + 1)^2$.

At $m = 1{,}194{,}317$, `CELLS` uses three occupancy configurations:

- $(6, 2, 0, 0)$: $L = 902{,}952{,}960$, $Q = 11{,}286{,}295{,}650$,
  $q = 12$, $e = 450{,}860{,}130$, minimum sum of squares
  $141{,}296{,}729{,}490$.
- $(7, 1, 0, 0)$: $L = 257{,}986{,}560$, $Q = 1{,}433{,}180{,}400$,
  $q = 5$, $e = 143{,}247{,}600$, minimum sum of squares
  $8{,}025{,}387{,}600$.
- $(8, 0, 0, 0)$: $L = 32{,}248{,}320$, $Q = 53{,}744{,}265$,
  $q = 1$, $e = 21{,}495{,}945$, minimum sum of squares
  $96{,}736{,}155$.

### Dual contradiction

All multipliers in `DUAL` (145 active positive semidefinite terms) and
`CELLS` (3 occupancy terms) are exact positive integers, symmetrized
under $j \leftrightarrow t$ (valid since $W = N - W = 10$, doubling each
cell contribution). The combined function $P(r, j, t)$ has diagonal
value $P(0, 0, 0) = 26{,}336{,}378{,}880{,}012{,}157{,}439{,}462{,}106$
and maximum value $5{,}904{,}485{,}573{,}124{,}983{,}064$ across all
411 admissible off-diagonal triples with $2r + j + t \ge 9$. Thus the
sum of $P$ over all $m^2$ ordered pairs is at most

$$
\mathrm{cap} = m P(0, 0, 0) + m(m - 1) \max_{2r + j + t \ge 9} P(r, j, t)
= 39{,}876{,}095{,}422{,}836{,}356{,}031{,}580{,}308{,}866{,}610,
$$

while the weighted integer occupancy bounds alone enforce

$$
\mathrm{floor} = 39{,}876{,}100{,}133{,}803{,}318{,}954{,}992{,}509{,}981{,}130,
$$

exceeding $\mathrm{cap}$ by
$4{,}710{,}966{,}962{,}923{,}412{,}201{,}114{,}520 > 0$ while the 145
positive semidefinite terms sum nonnegatively. This contradiction
excludes $m = 1{,}194{,}317$ and proves $A_4^{\mathrm{GC}}(20, 9, 10)
\le 1{,}194{,}316$.

## Credits and overlap

Gaborit–King (2010), Smith–Aboluion–Montemanni–Perkins (2011),
Aboluion–Smith–Perkins (2012), and Limbachiya–Rao–Gupta (*The Art of DNA
Strings*, 2016) supply the benchmarks and earlier coding constructions.
The nonlinear coset-ball construction on $\mathrm{QR}(29)$ builds on
`#701 (mrcoven94-33)`, `#729 (mrcoven94-52)`, and `#740 (mrcoven94-59)`
(extending the diameter-2 ball of `#701` to the 112-coset
Ahlswede–Khachatrian diameter-3 ball with Hermitian-dual universal even
GC parity), and the pure-integer association-scheme PSD + occupancy dual
framework builds on `#636`, `#646`, `#667`, `#681`, `#686`, `#707`,
`#717`, `#725`, `#734`, and `#742`.

Related constructions and certificate work include
[#756 (mrcoven94-71), #754 (mrcoven94-70)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/754),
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
(maximum length 16) and all 79 matching open PRs #60, #98, #302, #371,
#396, #421, #443, #455, #475, #480, #552, #567, #579, #581, #583, #595,
#598, #609, #614, #619, #625, #630, #636, #640, #646, #647, #650, #652,
#656, #659, #662, #664, #667, #668, #672, #674, #675, #677, #680, #681,
#686, #701, #702, #704, #705, #707, #712, #713, #714, #715, #716, #717,
#718, #719, #720, #721, #724, #725, #727, #728, #729, #731, #732, #733,
#734, #738, #739, #740, #741, #742, #744, #745, #746, #747, #749, #750,
#751, #753, and #754. Zero open PRs claim any ordinary constant-GC cell
of length 20 (all existing length-20 PRs — `#443`, `#636`, `#650`,
`#652`, `#677`, `#681`, `#701`, `#729`, and `#740` — target the
secondary reverse-complement table).

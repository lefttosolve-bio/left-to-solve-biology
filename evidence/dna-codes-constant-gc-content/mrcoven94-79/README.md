# 108 ordinary constant-GC words at (20, 14, 10)

$$
108 \le A_4^{\mathrm{GC}}(20, 14, 10) \le 368.
$$

Each codeword has length 20 over `{A, C, G, T}` and contains exactly
ten GC letters (`C` or `G`), with pairwise Hamming distance at least
14 across all $\binom{108}{2} = 5{,}778$ unordered pairs (in fact,
every pairwise distance is even: 14, 16, 18, or 20). This claims only
the untouched ordinary constant-GC cell $(20, 14, 10)$ (first table,
no reverse-complement constraint), beating every published benchmark
(+56.52% over Gaborit–King 2010 / SAMP 2011 and +63.64% over doubled
Aboluion–Smith–Perkins 2012 / *The Art of DNA Strings* Table XII, with
zero open PRs on either the ordinary or reverse-complement $(20, 14, 10)$
cell) while cutting 4 words below the raw Delsarte association-scheme
LP ceiling ($372 \to 368$, $-1.08\%$, and 54 below the best punctured
Johnson subcode bound 422) via a compact exact pure-integer PSD +
occupancy dual certificate. The exact maximum remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 69 | 39 | 56.52% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) & *The Art of DNA Strings* Table XII ($2 \times 33$) | 66 | 42 | 63.64% |

The June 23, 2010 Gaborit–King first table incorporates Smith, Aboluion,
Montemanni, and Perkins (2011, *Discrete Mathematics* 311, 1207–1219)
and records 69 for $A_4^{\mathrm{GC}}(20, 14, 10)$, while
Aboluion–Smith–Perkins (2012, Table 8) and Limbachiya–Rao–Gupta (*The
Art of DNA Strings*, 2016, Table XII) list 33 for the
reverse-complement cell $(20, 14, 10)$ ($2 \times 33 = 66$ words).
Over $\mathbb{F}_4$, no linear $[20, 4, 14]_4$ code exists (the largest
$\mathbb{F}_4$-linear code of length 20 and minimum distance $\ge 14$
is the punctured simplex code $[20, 3, 15]_4$ of size 64). Stepping
outside $\mathbb{F}_4$-linearity to an explicit 7-generator
$\mathbb{F}_2$-additive quaternary code $(20, 2^7 = 128, 14)_4$ doubles
the parent ambient size to 128 words, and pairing its doubled
shortened-extended-Hamming GC projection
$W_6 = \langle [10, 5, 4]_2^{\mathrm{dbl}}, \texttt{0x55555} \rangle$
with the single-pair shift `G_SHIFT = 0x000C0` and the Watson–Crick
complement kernel $K_1 = \{\texttt{0x00000}, \texttt{0xFFFFF}\}$
concentrates 54 of 64 masks ($32 + 22 \to 108$ of 128 words, $84.38\%$,
a $4.79\times$ enrichment over the uniform weight-10 density
$\binom{20}{10}/2^{20} = 17.62\%$) at exact GC weight 10.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations or true divisions (`/`). Its second line
matches `claim.json` byte-for-byte. Its first JSON line contains the
exact parameters, the parent weight distribution, the exact pairwise
distance histogram, the exact generators, the upper-bound certificate
metrics, and all 108 sorted literal 20-character ASCII DNA strings
verbatim under `"words"` (no compression or custom decoder needed):

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

words = record["words"]
assert len(words) == 108 and len(set(words)) == 108
assert claim == {"interval": [str(record["lower_bound"]), str(record["upper_bound"])]}
```

With only `run.py` mounted read-only, the official offline Docker
command (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1
--memory 2g --read-only`) ran in 0.984 s wall time on run 1 and 0.836 s
on run 2 (0.0964 s inner Python time), peaked at 12,048 KiB (11.77 MiB)
process RSS, emitted 3,311 bytes of stdout (< 950,000 bytes), and
produced byte-identical output across both runs with empty stderr. Both
`-O` and `-OO` exited with status 1 and empty stdout. Static AST
inspection confirmed zero float literals, zero `float` references, zero
`ast.Div` (`/`) nodes, and stdlib-only imports (`functools`, `json`,
`math`, `operator`).

Inside `run.py`, the 31 nonzero codewords of `[10, 5, 4]_2`, all 127
nonzero codewords of the additive $(20, 2^7 = 128, 14)_4$ parent code,
every literal 20-character ASCII DNA string (length 20, alphabet
`{A, C, G, T}`, exact GC weight 10, exact distinctness, exact
Watson–Crick self-complementarity), and all $\binom{108}{2} = 5{,}778$
unordered pairs directly on the emitted ASCII strings are exhaustively
verified before printing.

In addition, an independent zero-assumption C++20 brute-force auditor
read only line 1 of the Docker stdout (`"words":[...]`), parsed all 108
literal 20-character strings, checked strict sortedness, distinctness,
alphabet `{A, C, G, T}`, exact GC weight 10, exact Watson–Crick
self-complementarity ($108/108$), and brute-forced all
$\binom{108}{2} = 5{,}778$ unordered pairs. Zero pairs had distance
below 14 (attaining exact minimum 14, e.g. `AAAAATTAGGCCCCATGGGC` and
`AAATCCCGATATCCGCGCTT`), matching `run.py`'s distance histogram
digit-for-digit:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 14 | 3,384 |
| 16 | 1,734 |
| 18 | 456 |
| 20 | 204 |
| **Total** | **5,778** |

## Construction

### Additive $(20, 2^7 = 128, 14)_4$ parent code via $W_6 \times K_1$

Encode `{A, T, C, G}` by two bits $(g_i, t_i) \in \mathbb{F}_2^2$,
where $g_i \in \{0, 1\}$ is the GC indicator (`0` for `{A, T}`, `1` for
`{C, G}`) and $t_i \in \{0, 1\}$ is the within-class letter bit (`A=00`,
`T=01`, `C=10`, `G=11`). Under this encoding, the Hamming distance
between $(g, t)$ and $(g', t')$ is
$\mathrm{wt}\bigl((g \oplus g') \mathbin{|} (t \oplus t')\bigr)$,
so an $\mathbb{F}_2$-linear subspace of $\mathbb{F}_2^{20} \times
\mathbb{F}_2^{20}$ gives a distance-invariant $\mathbb{F}_2$-additive
quaternary code whose minimum Hamming distance equals the minimum
union-weight $\mathrm{wt}(g \mathbin{|} t)$ over all nonzero pairs.

Start from the systematic shortened extended Hamming code
$[10, 5, 4]_2$ with generator rows:

```text
H10_5_4_ROWS = (0x033, 0x055, 0x096, 0x107, 0x219)
```

whose weight distribution is $(0: 1,\ 4: 18,\ 6: 8,\ 8: 5)$. Doubling
each bit $i \in \{0, \dots, 9\}$ onto the adjacent pair $\{2i, 2i+1\}$
yields a 32-element binary code $C_{\mathrm{dbl}} \subset
\mathbb{F}_2^{20}$ with minimum distance 8 and weight distribution
$(0: 1,\ 8: 18,\ 12: 8,\ 16: 5)$. Adjoining the alternating pair mask
$\texttt{ALT\_PAIR\_MASK} = \texttt{0x55555}$ produces the 6-dimensional
GC-mask space

$$
W_6 = C_{\mathrm{dbl}} \cup (\texttt{0x55555} \oplus C_{\mathrm{dbl}})
\subset \mathbb{F}_2^{20}, \qquad |W_6| = 64,
$$

with basis `g_basis = (0x00f0f, 0x03333, 0x0c33c, 0x3003f, 0xc03c3, 0x55555)`.
Every nonzero mask in $C_{\mathrm{dbl}}$ has weight $\ge 8$, and every
mask in $\texttt{0x55555} \oplus C_{\mathrm{dbl}}$ has exact weight 10
(since toggling any doubled pair $\{2i, 2i+1\}$ flips one `0` to `1`
and one `1` to `0`, preserving weight 10 across all 32 elements).

Assigning each basis vector of $W_6$ its within-class vector from

```text
F_BASIS = (0xC6CA6, 0xA1FE2, 0x662F9, 0xEC86C, 0xF3848, 0x46D6D)
```

and adjoining the 1-dimensional all-ones complement kernel
$K_1 = \{\texttt{0x00000}, \texttt{0xFFFFF}\}$ (which contributes the
word `(0, 0xFFFFF)` of weight 20 and pairs every codeword with its
Watson–Crick complement) defines an $\mathbb{F}_2$-additive
$(20, 2^7 = 128, 14)_4$ parent code with exact even weight distribution:

$$
0: 1, \qquad 14: 74, \qquad 16: 39, \qquad 18: 10, \qquad 20: 4.
$$

### Single-pair GC shift and optimality checks

Translating the GC coordinate by `G_SHIFT = 0x000C0` (the single
doubled pair $\{6, 7\}$, corresponding to bit 3 of $[10, 5, 4]_2$)
preserves every pairwise Hamming distance identically while reshaping
the GC-weight profile of both cosets:

- On the alternating coset `0x55555 ^ G_SHIFT ^ C_dbl`: because
  `G_SHIFT` is pair-aligned, all **32 / 32** masks retain exact GC
  weight 10.
- On the even-pair coset `G_SHIFT ^ C_dbl`: toggling bit 3 of
  $[10, 5, 4]_2$ maps every weight-4 codeword missing bit 3 and every
  weight-6 codeword containing bit 3 to weight 5 (doubled weight 10),
  yielding weight distribution $(2: 1,\ 6: 4,\ 10: 22,\ 14: 4,\ 18: 1)$
  and contributing **22** more weight-10 masks.

Together, $32 + 22 = 54$ of the 64 masks lie at exact GC weight 10,
producing $54 \times 2 = 108$ codewords ($84.38\%$ of the 128-word
parent code). Two exhaustive C++ checks confirmed local and family-wide
extremality:

1. **Global optimality across shortened $[10, 5, 4]_2$ codes**:
   enumerating all $\binom{16}{5} = 4{,}368$ systematic 5-column
   subsets of the extended Hamming parity matrix (473 valid
   $[10, 5, 4]_2$ codes) established 22 as the global maximum weight-5
   coset size, making $32 + 22 = 54$ masks (108 words) the exact ceiling
   for $\langle [10, 5, 4]_2^{\mathrm{dbl}}, \texttt{0x55555} \rangle
   \times K_1$.
2. **Exhaustive $K_1$-pair maximality**: enumerating all 480 weight-10
   masks in $\mathbb{F}_2^{20}$ at Hamming distance $\ge 8$ from the 54
   selected masks and testing every one of the $2^{19} = 524{,}288$
   complementary $K_1$-pairs per mask ($251{,}658{,}240$ candidate
   pairs) confirmed zero compatible extensions at minimum distance 14.

### Screening across remaining untouched ordinary $n = 20$ cells

Before locking `A_4^{GC}(20, 14, 10)`, I screened the remaining
untouched ordinary constant-GC cells $A_4^{\mathrm{GC}}(20, d, 10)$
(excluding $d = 9$, already claimed by `#758 (mrcoven94-72)`) against
Gaborit–King (2010), SAMP (2011), $2 \times$ ASP (2012), *The Art of
DNA Strings*, and $2 \times$ every open RC PR at length 20:

- **`A_4^{GC}(20, 14, 10)` (selected)**: 108 vs 69 GK / 66
  ($2 \times$ ASP) (**+56.52%** / **+63.64%**, zero open RC PRs),
  paired with exact global occupancy-LP upper bound 368 ($-4$ below raw
  LP 372).
- `A_4^{GC}(20, 15, 10)`: 48 from punctured simplex $[20, 3, 15]_4$ vs
  33 GK / 30 ($2 \times$ ASP) (+45.45% / +60.00%, exact occupancy-LP
  upper bound 76 vs raw LP 78).
- `A_4^{GC}(20, 13, 10)`: 164 from
  $\langle [10, 6, 3]_2^{\mathrm{dbl}}, \texttt{0x55555} \rangle \times K_1$
  vs 167 GK (occupancy-LP upper bound 1,808 vs raw LP 1,817).
- `A_4^{GC}(20, 12, 10)`: 764 from $\mathrm{QR}(29)$ $[20, 5, 12]_4$
  (= $2 \times$ `#740`, +0%).
- `A_4^{GC}(20, 11, 10)`: 1,840 from $\mathrm{QR}(29)$ 4-coset ball
  (below $2 \times$ `#729` = 2,124).
- `A_4^{GC}(20, 10, 10)`: 12,208 from $\mathrm{QR}(29)$ 31-coset ball
  (+0.46% over $2 \times$ `#701` = 12,152).
- `A_4^{GC}(20, 8, 10)`: 371,136 from Euclidean self-dual
  $\mathrm{QR}(19)$ $[20, 10, 8]_4$ (+0.44% over GK 369,512).
- `A_4^{GC}(20, d, 10)` for $d \in \{5, 6, 7\}$: Gaborit–King entries
  94,595,072, 23,688,192, and 1,478,048 already match optimal linear
  $[20, 14, 5]_4$, $[20, 13, 6]_4$, and $[20, 11, 7]_4$ slices.

## Exact upper certificate

A code of size $m = 369$ in $S(20, 10)$ with minimum Hamming distance
14 (and any larger code, by taking a subset of size 369) is excluded by
an exact pure-integer association-scheme LP dual with integer occupancy
cuts, independently of the lower-bound construction. This tightens the
raw Delsarte association-scheme LP bound ($m \le 372.0736$, i.e.
$A_4^{\mathrm{GC}}(20, 14, 10) \le 372$) by 4 words ($-1.08\%$) to
368, matching the global cutting-plane boundary over all 2,210
symmetrized $(a, b, c, d)$ occupancy cells and improving by 54 over the
best punctured Johnson subcode bound (422, from $s = 2$, $(a, b) =
(2, 0)$ with $A_4^{\mathrm{GC}}(18, 14, 8) \le 25$).

For an ordered pair of weight-10 words, let $r$ count GC-to-AT changes
(and equally AT-to-GC changes), let $u = v = 10 - r$ count common GC
and common AT positions, and let $j, t$ count mismatches in those two
common parts. The Hamming distance is $2r + j + t$.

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

At $m = 369$, `CELLS` uses two occupancy configurations:

- $(2, 0, 1, 0)$: $L = 13{,}680$, $Q = 132{,}840$, $q = 9$,
  $e = 9{,}720$, minimum sum of squares $1{,}292{,}760$.
- $(3, 0, 0, 0)$: $L = 9{,}120$, $Q = 44{,}280$, $q = 4$,
  $e = 7{,}800$, minimum sum of squares $216{,}120$.

### Dual contradiction

All multipliers in `DUAL` (10 active positive semidefinite terms,
degree cap $a + b \le 3$) and `CELLS` (2 occupancy terms) are exact
positive integers, symmetrized under $j \leftrightarrow t$ (valid since
$W = N - W = 10$, doubling each cell contribution). The combined
function $P(r, j, t)$ has diagonal value
$P(0, 0, 0) = 103{,}679{,}943{,}520$ and maximum value
$344{,}212{,}492$ across all 218 admissible off-diagonal triples with
$2r + j + t \ge 14$. Thus the sum of $P$ over all $m^2$ ordered pairs
is at most

$$
\mathrm{cap} = m P(0, 0, 0) + m(m - 1) \max_{2r + j + t \ge 14} P(r, j, t)
= 84{,}999{,}201{,}872{,}544,
$$

while the weighted integer occupancy bounds alone enforce

$$
\mathrm{floor} = 85{,}035{,}473{,}783{,}280,
$$

exceeding $\mathrm{cap}$ by $36{,}271{,}910{,}736 > 0$ while the 10
positive semidefinite terms sum nonnegatively. This contradiction
excludes $m = 369$ and proves $A_4^{\mathrm{GC}}(20, 14, 10) \le 368$.

## Credits and overlap

Gaborit–King (2010), Smith–Aboluion–Montemanni–Perkins (2011),
Aboluion–Smith–Perkins (2012), and Limbachiya–Rao–Gupta (*The Art of DNA
Strings*, 2016) supply the benchmarks and earlier coding constructions.
The $\mathbb{F}_2$-additive quaternary $(g, t)$-decomposition and
pure-integer association-scheme PSD + occupancy dual framework build on
`#636`, `#646`, `#667`, `#681`, `#686`, `#707`, `#717`, `#725`,
`#734`, `#742`, and `#758 (mrcoven94-72)` ($A_4^{\mathrm{GC}}(20, 9, 10)$).

Related constructions and certificate work include
[#765 (mrcoven94-78), #764 (mrcoven94-77)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/764),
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
(maximum length 16) and all 86 matching open PRs #60, #98, #302, #371,
#396, #421, #443, #455, #475, #480, #552, #567, #579, #581, #583, #595,
#598, #609, #614, #619, #625, #630, #636, #640, #646, #647, #650, #652,
#656, #659, #662, #664, #667, #668, #672, #674, #675, #677, #680, #681,
#686, #701, #702, #704, #705, #707, #712, #713, #714, #715, #716, #717,
#718, #719, #720, #721, #724, #725, #727, #728, #729, #731, #732, #733,
#734, #738, #739, #740, #741, #742, #744, #745, #746, #747, #749, #750,
#751, #753, #754, #756, #758, #759, #760, #762, #763, and #764. Zero
open PRs claim $(20, 14, 10)$ on either table (among length-20 PRs,
only `#758 (mrcoven94-72)` targets ordinary constant-GC at $(20, 9, 10)$,
while `#443`, `#636`, `#650`, `#652`, `#677`, `#681`, `#701`, `#729`,
and `#740` target the secondary reverse-complement table at other
distances).

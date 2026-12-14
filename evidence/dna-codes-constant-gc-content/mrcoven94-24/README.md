# 3,840 reverse-complement representatives at (16, 8, 8)

$$
3{,}840 \le A_4^{\mathrm{GC,RC}}(16,8,8) \le 18{,}208.
$$

Each representative contains eight GC letters. Adjoining its reverse
complement for every representative gives 7,680 distinct words of
minimum Hamming distance eight. This improves one secondary table cell.
The exact maximum remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 3,264 | 576 | 17.65% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 3,776 | 64 | 1.69% |

The 2012 number comes from [Mikhail Levit's numerical comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The comparison covers all 170 entries and lists both numbers for
length 16, distance eight. The 2012 table allows the best weight.
This witness holds the weight fixed at eight.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations. Its last line matches `claim.json`. The
first JSON line gives the table, parameters, size, verification counts,
and the explicit sorted list of all 3,840 16-letter DNA representatives
under `"words"`. This reader uses only the output.

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

assert claim == {"interval": [str(record["size"]), str(record["upper_bound"])]}
for word in record["words"]:
    print(word)
```

With only `run.py` mounted, the official offline Docker command took
2.96 seconds wall time (2.271 seconds inner Python time) and emitted
73,246 bytes. A second run with the same limits produced byte-identical
output and measured 13,296 KiB peak process RSS. Both `-O` and `-OO`
exited with status 1 and empty stdout.

An independent C++ brute-force check parsed only the emitted JSON
`"words"` list (3,840 strictly sorted canonical representatives
satisfying $w < \mathrm{rc}(w)$), doubled it to 7,680 distinct words
of length 16 and GC weight 8, and directly evaluated all
$\binom{7680}{2} = 29{,}487{,}360$ unordered pairwise Hamming distances.
The minimum pairwise distance and minimum self-distance were both 8,
with zero pairs below distance 8. Across the 3,840 representatives the
self-distance histogram is 640 at distance 8, 2,304 at distance 12, and
896 at distance 16. Across all 29,487,360 unordered word pairs in the
doubled code the exact distance distribution is 1,574,400 at distance 8,
5,775,360 at distance 10, 13,916,160 at distance 12, 7,495,680 at
distance 14, and 725,760 at distance 16.

## Construction

Use two 16-bit masks $(g,t)$ for a length-16 DNA word. At position
$i \in \{0,\dots,15\}$ use letter $2g_i + t_i$ in zero-based `ATCG`
order, so $g_i=1$ marks GC letters (`C` or `G`) and $t_i \mapsto 1-t_i$
is Watson–Crick complementation (`A <-> T`, `C <-> G`).

Identify the 16 coordinate positions with $\mathbb{F}_{16} =
\mathbb{F}_2[\alpha]/(\alpha^4+\alpha+1)$ (primitive polynomial
`0x13`), and let $\omega = \alpha^5$ generate the subfield
$\mathbb{F}_4 \subset \mathbb{F}_{16}$. Associate each bit pair
$(g_x, t_x)$ with $c_x = g_x \omega + t_x \in \mathbb{F}_4$. Let $C_0$
be the affine-invariant extended quaternary BCH code of length 16
defined by overall parity $\sum_{x \in \mathbb{F}_{16}} c_x = 0$ and
the five power-sum syndromes $\sum_{x \in \mathbb{F}_{16}} c_x x^e = 0$
for $e \in \{1, 2, 3, 5, 10\}$ over $\mathbb{F}_{16}$ (with $0^e = 0$).
Over $\mathbb{F}_2$ these equations have rank 18, leaving a
14-dimensional binary subspace ($4^7 = 16{,}384$ words): a
Griesmer-optimal $[16, 7, 8]_4$ linear code over $\mathbb{F}_4$.

Coordinate bit reversal $i \mapsto 15 - i$ acts on $\mathbb{F}_{16}$ as
the affine translation $x \mapsto x + 15$, so $C_0$ is invariant under
simultaneous bit reversal $(g,t) \mapsto (Rg, Rt)$, where $R$ reverses
16 bits. Shift $C_0$ by the constant pair
$(\Delta g, \Delta t) = (\text{0x005A}, \text{0x00FF})$. Because
$\Delta g \oplus R(\Delta g) = \text{0x5A5A}$ and
$\Delta t \oplus R(\Delta t) \oplus \text{0xFFFF} = 0$, and
$(\text{0x5A5A}, 0) \in C_0$, the shifted coset
$C_0 + (\Delta g, \Delta t)$ is closed under reverse complement
$(g, t) \mapsto (Rg, \text{0xFFFF} \oplus Rt)$.

Restricting $C_0 + (\Delta g, \Delta t)$ to GC weight 8 selects 240
distinct GC masks (16 palindromic masks with $g = Rg$ and 112
non-palindromic reversed pairs $\{g, Rg\}$), each carrying a 32-word
affine $\mathrm{RM}(1,4)$ fiber of $t$-masks, for $240 \times 32 =
7{,}680$ doubled words. Unlike the unshifted weight-8 slice of $C_0$
(150 masks, 4,800 words, 224 self-reverse-complement words, yielding
only 2,288 representatives), the shifted coset contains zero
self-reverse-complement words and zero words with self-distance below
8. Selecting the canonical representative $w < \mathrm{rc}(w)$ from each
pair yields exactly $7{,}680 / 2 = 3{,}840$ representatives.

Exhaustive offline verification over all $\binom{16}{8} = 12{,}870$
weight-8 GC masks confirmed that this 7,680-word doubled code is
maximal inside the entire $12{,}870 \cdot 2^{16} = 843{,}448{,}320$-word
weight-8 DNA space: no single weight-8 DNA word can be added at
distance at least 8 from the doubled code.

### Checking the doubled code

`certify_code` takes only the 3,840 candidate strings and verifies
every constraint independently of how they were generated:

1. Letter bijection, GC classification, and Watson–Crick complementation
   for all four bit pairs $(g_i, t_i)$.
2. Strict lexicographic order, length 16, alphabet `{A,C,G,T}`, GC
   weight 8, canonical orientation $w < \mathrm{rc}(w)$, and explicit
   self-distance $d(w, \mathrm{rc}(w)) \ge 8$ for all 3,840 strings.
3. Distinctness of all 7,680 strings in $C \cup \mathrm{rc}(C)$ and an
   exact round-trip re-encoding of every doubled string into its
   $(g, t)$ bit planes.
4. Exhaustive pairwise Hamming distance certification across all
   $\binom{7680}{2} = 29{,}487{,}360$ unordered pairs of distinct words:
   - Within each of the 240 GC masks, every unordered pair of $t$-masks
     is tested directly ($240 \cdot \binom{32}{2} = 119{,}040$ pairs).
   - Across each of the 9,840 distinct mask pairs with
     $\mathrm{wt}(g_1 \oplus g_2) < 8$, every word pair $(t_1, t_2)$ is
     tested directly ($9{,}840 \cdot 32^2 = 10{,}076{,}160$ pairs).
   - Across the remaining 18,840 distinct mask pairs with
     $\mathrm{wt}(g_1 \oplus g_2) \ge 8$ ($19{,}292{,}160$ word pairs),
     $\mathrm{wt}((g_1 \oplus g_2) \mathbin{\mathrm{OR}} (t_1 \oplus t_2))
     \ge \mathrm{wt}(g_1 \oplus g_2) \ge 8$ holds unconditionally.

## Exact upper certificate

A code of 18,209 representatives would give $m = 36{,}418$ distinct
words after doubling. Reverse complement preserves Hamming distance and
GC weight, and cross distances at least eight ensure disjoint halves.
Any larger code contains a subset of size $m = 36{,}418$. The following
association-scheme LP dual with integer occupancy cuts excludes every
such doubled code, independently of the construction, tightening the
raw Delsarte association-scheme LP bound ($m \le 36{,}613$, i.e.
$A_4^{\mathrm{GC,RC}}(16, 8, 8) \le 18{,}306$) by 98 to $18{,}208$.

For an ordered pair of weight-8 words, let $r$ count GC-to-AT changes.
There are also $r$ changes from AT to GC. Write $u = 8 - r$ and
$v = 8 - r$ for the numbers of common GC and common AT positions, and
let $j, t$ count mismatches in those two common parts. The Hamming
distance is $2r + j + t$.

### Positive semidefinite kernels

Choose disjoint sets of $a$ GC and $b$ AT positions. Give a word
feature zero if it fails any class requirement; otherwise take the
product of signs on the selected letters, using opposite signs within
each class. On the unused positions choose an ordered list of $\ell$
disjoint ordered pairs $(i, k)$ and multiply the feature by $g_i - g_k$
for each pair, where $g_i \in \{0, 1\}$ indicates GC membership.

Summing the product of the two features over all choices and dividing
by $2^\ell$ defines a positive semidefinite kernel whose sum over all
ordered word pairs (including the diagonal) is a nonnegative sum of
squares. Writing $K_a(u, j) = [z^a](1 - z)^j(1 + z)^{u - j}$ and
$(x)_i$ for falling factorials, the kernel vanishes when $a > u$ or
$b > v$, and otherwise equals

$$
K_a(u, j) K_b(v, t)
\sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i}
(u - a)_{\ell - i} (v - b)_{\ell - i} (r)_i^2.
$$

### Integer occupancy bounds

Specify letters at $a$ GC and $b$ AT positions, then only classes at
$c$ more GC and $d$ more AT positions, all on distinct coordinates. The
kernel counting specifications shared by an ordered pair of words is

$$
G_{abcd} = \binom{u - j}{a} \binom{v - t}{b} \binom{u - a}{c} \binom{v - b}{d},
$$

with impossible choices counted as zero. There are $L$ specifications
and $Q$ total hits across $m$ words, where

$$
L = \binom{16}{a}\binom{16 - a}{b}\binom{16 - a - b}{c}
\binom{16 - a - b - c}{d} 2^{a + b}, \qquad
Q = m \binom{8}{a}\binom{8}{b}\binom{8 - a}{c}\binom{8 - b}{d}.
$$

The sum of $G_{abcd}$ over all ordered word pairs is the sum of squared
cell occupancies. Writing $Q = qL + e$ with $0 \le e < L$, every
integer occupancy $h$ satisfies $(h - q)(h - q - 1) \ge 0$, giving the
exact integer lower bound $(L - e)q^2 + e(q + 1)^2$.

At $m = 36{,}418$, `CELLS` uses two occupancy configurations:
- $(4, 2, 0, 0)$: $L = 7{,}687{,}680$, $Q = 71{,}379{,}280$, $q = 9$,
  $e = 2{,}190{,}160$, minimum sum of squares $664{,}315{,}120$.
- $(5, 1, 0, 0)$: $L = 3{,}075{,}072$, $Q = 16{,}315{,}264$, $q = 5$,
  $e = 939{,}904$, minimum sum of squares $87{,}215{,}744$.

### Dual contradiction

Numerical LP search suggested the weights; all stored multipliers and
every verification step use exact integers. In `DUAL` each row indexed
by $(a, b)$ starts at $\ell = 0$, and in `CELLS` the keys are
$(a, b, c, d)$. Each multiplier applies to both the displayed kernel
and the kernel with $j, t$ interchanged; because $W = N - W = 8$,
interchanging GC and AT classes preserves the space and yields the same
occupancy lower bound, doubling each cell contribution.

The checker validates all indices and positive signs, then sums the 72
active positive semidefinite terms and 2 occupancy terms (with their
interchanged versions) to form a function $P(r, j, t)$. The diagonal
value is $P(0, 0, 0) = 3{,}251{,}404{,}798{,}297{,}240{,}552$. Across
all 215 admissible off-diagonal triples with $2r + j + t \ge 8$, the
maximum value is $27{,}294{,}918{,}617{,}816$. Thus the sum of $P$ over
all $m^2$ ordered pairs is at most

$$
\mathrm{cap} = m P(0, 0, 0) + m(m - 1) \max_{2r + j + t \ge 8} P(r, j, t)
= 154{,}609{,}117{,}394{,}814{,}588{,}418{,}432.
$$

The weighted integer occupancy bounds alone give a lower bound of

$$
\mathrm{floor} = 154{,}615{,}132{,}308{,}164{,}792{,}988{,}640,
$$

which exceeds $\mathrm{cap}$ by
$6{,}014{,}913{,}350{,}204{,}570{,}208 > 0$, while the remaining 72
positive semidefinite terms sum nonnegatively. This contradiction
excludes $m = 36{,}418$ and proves $A_4^{\mathrm{GC,RC}}(16, 8, 8) \le
18{,}208$.

## Credits and overlap

Gaborit–King (2010) and Aboluion–Smith–Perkins (2012) supply the
benchmarks and earlier coding constructions. The integer association-scheme
dual framework with PSD kernels and occupancy cuts is adapted from
`#636` and `#646`; the shifted extended quaternary BCH construction,
explicit all-pairs checker, and integer dual multipliers here are
specific to `(16, 8, 8)` RC.

Related constructions and certificate work include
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

I excluded all previously claimed cells, including `(16, 5, 8)` RC from
`#647 (mrcoven94-17)`. I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 32 matching open PRs #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652, #656, #659, #662,
and #664. None claimed the reverse-complement cell `(16, 8, 8)`.

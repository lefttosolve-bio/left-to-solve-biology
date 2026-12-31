# 72,704 reverse-complement representatives at (16, 6, 8)

$$
72{,}704 \le A_4^{\mathrm{GC,RC}}(16,6,8) \le 283{,}429.
$$

Each representative contains eight GC letters. Adjoining its reverse
complement for every representative gives 145,408 distinct words of
minimum Hamming distance six (and minimum self-distance eight). This
improves one secondary table cell by over 31% over the previous best
known constructions. The exact maximum remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 55,376 | 17,328 | 31.29% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 55,424 | 17,280 | 31.18% |

The 2012 number comes from [Mikhail Levit's numerical comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The comparison covers all 170 entries and lists both numbers for
length 16, distance six. The 2012 table allows the best weight (matching
the extended quaternary BCH $[16, 9, 6]_4$ slice at weight 8). This
nonlinear witness holds the GC weight fixed at eight and breaks cleanly
past the $[16, 9, 6]_4$ linear barrier.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations. Its last line matches `claim.json`. The
first JSON line gives the table, parameters, size, verification counts,
and a compact lossless encoding of all 72,704 canonical 16-letter DNA
representatives under `"words"` (`zlib` level 9 + `base64` of GC-mask
grouped little-endian 16-bit XOR-delta $(g, t)$ bit planes). This
standalone reader recovers all 72,704 DNA strings using only `result.txt`:

```python
import base64, json, zlib

LETTERS = "ATCG"
with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

assert claim == {"interval": [str(record["size"]), str(record["upper_bound"])]}
raw = zlib.decompress(base64.b64decode(record["words"]))
pos = 0
words = []
while pos < len(raw):
    gm = int.from_bytes(raw[pos:pos + 2], "little")
    cnt = int.from_bytes(raw[pos + 2:pos + 4], "little")
    pos += 4
    tm = 0
    for _ in range(cnt):
        tm ^= int.from_bytes(raw[pos:pos + 2], "little")
        pos += 2
        words.append(
            "".join(LETTERS[(((gm >> i) & 1) << 1) | ((tm >> i) & 1)] for i in range(16))
        )
assert pos == len(raw) and len(words) == record["size"]
```

With only `run.py` mounted, the official offline Docker command took
7.452 seconds wall time (5.130 seconds inner Python time) and emitted
12,984 bytes. A second run with the same limits produced byte-identical
output and measured 23,672 KiB (23.12 MiB) peak process RSS. Both `-O`
and `-OO` exited with status 1 and empty stdout.

An independent C++ brute-force verifier decoded only the emitted Docker
stdout `"words"` payload (72,704 canonical 16-letter DNA strings
satisfying $w < \mathrm{rc}(w)$), doubled it to 145,408 distinct words
of length 16 and GC weight 8 across 840 GC masks (56 palindromic and
784 non-palindromic in 392 reversed pairs), and directly checked all
$\binom{145{,}408}{2} = 10{,}571{,}670{,}528$ unordered pairwise Hamming
distances. Both minimum pairwise distance ($\ge 6$, attained at 6) and
minimum self-distance ($\ge 6$, attained at 8) passed with zero pairs
below distance 6. Across the 72,704 canonical representatives the exact
self-distance histogram is 10,880 at distance 8, 46,080 at distance 12,
and 15,744 at distance 16. Across all 10,571,670,528 unordered pairs in
the doubled code the exact distance distribution is:

- $d = 6$: 26,758,144
- $d = 7$: 68,880,384
- $d = 8$: 189,998,080
- $d = 9$: 568,190,976
- $d = 10$: 1,206,657,024
- $d = 11$: 1,838,450,688
- $d = 12$: 2,372,919,296
- $d = 13$: 2,183,682,048
- $d = 14$: 1,429,074,944
- $d = 15$: 567,914,496
- $d = 16$: 119,144,448

## Construction

Use two 16-bit masks $(g, t)$ for a length-16 DNA word. At position
$i \in \{0,\dots,15\}$ use letter $2g_i + t_i$ in zero-based `ATCG`
order, so $g_i = 1$ marks GC letters (`C` or `G`) and $t_i \mapsto
1 - t_i$ is Watson–Crick complementation (`A <-> T`, `C <-> G`).
Reverse complementation acts as $(g, t) \mapsto (Rg, \text{0xFFFF}
\oplus Rt)$, where $R$ reverses 16 bits ($i \mapsto 15 - i$).

### Nonlinear Klein-quadric coset packing in $\mathrm{RM}(2, 4) / \mathrm{RM}(1, 4)$

The classical $[16, 9, 6]_4$ extended quaternary BCH code achieves at
most $A_4^{\mathrm{GC,RC}}(16, 6, 8) = 55{,}424$ (Aboluion–Smith–Perkins
2012) because its binary $t$-fibers are linear $[16, 7, 6]_2$ codes of
size 128 ($4$ cosets of $\mathrm{RM}(1, 4)$ per GC mask across the 870
weight-8 masks of $\mathrm{RM}(2, 4)$). However, the nonlinear
Nordstrom–Robinson code $\mathrm{NR}_{16}$ packs up to 8 mutually
bent-separated cosets of $\mathrm{RM}(1, 4)$ (256 binary words at
minimum distance 6) inside $\mathrm{RM}(2, 4)$.

Identify the 16 coordinate positions with $\mathbb{F}_2^4$. The
second-order Reed–Muller code $\mathrm{RM}(2, 4)$ ($[16, 11, 4]_2$)
splits over $\mathrm{RM}(1, 4)$ ($[16, 5, 8]_2$, 32 words) into 64
cosets indexed by quadratic forms $c \in \mathbb{F}_2^6$ with Pfaffian
invariant $\mathrm{Pf}(c) \in \mathbb{F}_2$:

- $c = 0$: minimum weight 0 (contains 30 weight-8 masks).
- 35 Klein-quadric cosets $Q^+(5, 2)$ ($\mathrm{Pf}(c) = 0$, $c \ne 0$):
  minimum weight 4 (each contains 24 weight-8 masks and 4 weight-4
  words).
- 28 bent cosets ($\mathrm{Pf}(c) = 1$): minimum weight 6 (0 weight-8
  masks).

For $(g, t)$ with $g \in Q_g + \mathrm{RM}(1, 4)$ (GC weight 8) and
$t \in Q_c + \mathrm{RM}(1, 4) + \Delta t$ (constant shift $\Delta t =
\text{0x00FF}$):

1. **Exact conflict structure.** Within a fixed GC coset $g$, two
   $t$-cosets $c_1 \ne c_2$ have minimum distance $< 6$ if and only if
   $c_1 \oplus c_2 \in Q^+(5, 2)$ (minimum weight 4); bent differences
   give distance $\ge 6$. Across two distinct GC cosets $g_1 \ne g_2$,
   if $u = g_1 \oplus g_2$ is bent, every pair $(c_1, c_2)$ has
   distance $\ge 6$; if $u \in Q^+(5, 2)$, $(g_1, c_1)$ and $(g_2, c_2)$
   conflict if and only if $c_2 \in \{c_1, c_1 \oplus u\}$ (only $2/64$
   forbidden pairs).
2. **Exact reverse-complement closure.** Bit reversal $i \mapsto 15 - i$
   acts on $\mathbb{F}_2^4$ as $x \mapsto x \oplus 15$, which fixes
   every coset of $\mathrm{RM}(1, 4)$ in $\mathrm{RM}(2, 4)$ pointwise.
   Since $\Delta t \oplus R(\Delta t) \oplus \text{0xFFFF} = 0$, every
   pair $(g, c)$ generates an RC-closed block of $24 \times 32 = 768$
   words. For non-palindromic masks $g \ne Rg$, every word has
   $d(w, \mathrm{rc}(w)) \ge 8$; for the 7 palindromic GC cosets (8
   palindromic masks each), 56 of the 64 $t$-cosets have zero words of
   self-distance $< 6$, while 8 $t$-cosets drop 16 words per palindromic
   mask (128 words = 64 RC pairs per bad vertex).

Using the orthogonal decomposition $\mathbb{F}_2^6 = E_1 \perp E_2 \perp
H_3$ into two elliptic planes and a hyperbolic plane, an order-3
orthogonal symmetry $A \in O^+(6, 2)$ acting fixed-point-freely on
$E_1 \perp E_2$ and fixing $H_3$ (extended to an order-18 subgroup of
$O^+(6, 2) \ltimes \mathbb{F}_2^6$) produces an explicit 190-vertex
independent set `COSET_PAIRS` in the $35 \times 64$ Klein-quadric
conflict graph (8 GC cosets carrying full 8-coset $\mathrm{NR}_{16}$
fibers, 18 carrying 6 cosets, and 9 carrying 2 cosets: $8\cdot 8 +
18\cdot 6 + 9\cdot 2 = 190$). This 190-vertex set is strictly
2-dominating in the entire $36 \times 64$ graph (every non-selected
vertex has at least 2 conflicts into the set). Conjugating across all
$40{,}320 \times 64$ elements of $O^+(6, 2) \ltimes \mathbb{F}_2^6$
minimizes palindromic self-distance drops to 512 words (4 bad vertices
$\times$ 128 words), leaving $190 \times 768 - 512 = 145{,}408$ doubled
words and exactly $145{,}408 / 2 = 72{,}704$ canonical RC
representatives ($+31.18\%$ over Aboluion–Smith–Perkins 2012, $+31.29\%$
over Gaborit–King 2010).

### Checking the doubled code

`certify_decoded` independently verifies every constraint directly on
the round-trip decoded `"words"` payload emitted to stdout:

1. Letter bijection, GC classification, Watson–Crick complementation,
   exact lexicographic agreement of `LEX_RANK` with `A < C < G < T`,
   and involutivity of `rev16` across all 65,536 masks.
2. Independent verification of $\mathrm{RM}(1, 4)$ linearity (all
   $32 \times 32$ XOR closures), nonzero minimum weight $8 \ge 6$,
   linearity of `QREP` across all $64 \times 64$ pairs, and exact
   disjointness of all 2,048 words of $\mathrm{RM}(2, 4)$ into 64
   cosets.
3. Round-trip decoding of the emitted base64+zlib payload to all 72,704
   representatives, verifying for every representative length 16,
   alphabet `{A,C,G,T}`, GC weight 8, canonical orientation
   $w < \mathrm{rc}(w)$, explicit self-distance $d(w, \mathrm{rc}(w))
   \ge 6$ (attaining minimum 8), and exact distinctness of all 145,408
   words in $C \cup \mathrm{rc}(C)$ across 840 GC masks.
4. Exhaustive certification of all $\binom{145{,}408}{2} =
   10{,}571{,}670{,}528$ unordered pairs of distinct words:
   - Within each of the 840 GC masks, every distinct coset pair is
     verified via the directly computed coset-weight table `min_w`
     (14,570,496 within-mask pairs).
   - Across all $\binom{840}{2} = 352{,}380$ distinct GC-mask pairs,
     327,180 pairs satisfy $\mathrm{wt}(g_1 \oplus g_2) \ge 6$
     (9,807,261,696 word pairs, guaranteed distance $\ge 6$ on the GC
     plane alone), and for all 25,200 short GC-mask pairs
     ($\mathrm{wt}(g_1 \oplus g_2) = 4$, spanning 140 distinct weight-4
     differences, 749,838,336 word pairs), the exact minimum distance
     $\min_{r \in \mathrm{RM}(1, 4)} \mathrm{wt}((g_1 \oplus g_2)
     \mathbin{\mathrm{OR}} (Q_{c_1 \oplus c_2} \oplus r)) \ge 6$ is
     computed exhaustively and checked for every active coset pair
     $(c_1, c_2)$.

## Exact upper certificate

A code of 283,430 representatives would give $m = 566{,}860$ distinct
words after doubling. Reverse complement preserves Hamming distance and
GC weight, and cross distances at least six ensure disjoint halves. Any
larger code contains a subset of size $m = 566{,}860$. The following
exact pure-integer association-scheme LP dual with integer occupancy
cuts excludes every such doubled code, independently of the
construction, tightening the raw Delsarte association-scheme LP bound
($m \le 567{,}859.09$, i.e. $A_4^{\mathrm{GC,RC}}(16, 6, 8) \le
283{,}929$) by exactly 500 to $283{,}429$.

For an ordered pair of weight-8 words, let $r$ count GC-to-AT changes
(and equally AT-to-GC changes), let $u = v = 8 - r$ count common GC and
common AT positions, and let $j, t$ count mismatches in those two common
parts. The Hamming distance is $2r + j + t$.

### Positive semidefinite kernels

Choose disjoint sets of $a$ GC and $b$ AT positions, assign feature zero
if a word fails any class requirement and otherwise the product of signs
within each class, and on the unused positions choose an ordered list of
$\ell$ disjoint ordered pairs $(i, k)$ multiplying by $g_i - g_k$.
Summing over all choices and dividing by $2^\ell$ yields a positive
semidefinite kernel vanishing for $a > u$ or $b > v$ and otherwise equal
to

$$
K_a(u, j) K_b(v, t)
\sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i}
(u - a)_{\ell - i} (v - b)_{\ell - i} (r)_i^2,
$$

where $K_a(u, j) = [z^a](1 - z)^j(1 + z)^{u - j}$ and $(x)_i$ denotes
the falling factorial.

### Integer occupancy bounds

Specify letters at $a$ GC and $b$ AT positions and classes at $c$ more
GC and $d$ more AT positions on distinct coordinates. The shared-cell
kernel is

$$
G_{abcd} = \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}.
$$

Across $L = \binom{16}{a}\binom{16-a}{b}\binom{16-a-b}{c}\binom{16-a-b-c}{d}
2^{a+b}$ cells and $Q = m\binom{8}{a}\binom{8}{b}\binom{8-a}{c}\binom{8-b}{d}$
hits, writing $Q = qL + e$ with $0 \le e < L$, every integer occupancy
$h$ satisfies $(h - q)(h - q - 1) \ge 0$, giving the exact integer lower
bound $(L - e)q^2 + e(q + 1)^2$.

At $m = 566{,}860$, `CELLS` uses four occupancy configurations:

- $(5, 0, 2, 0)$: $L = 7{,}687{,}680$, $Q = 95{,}232{,}480$, $q = 12$,
  $e = 2{,}980{,}320$, minimum sum of squares $1{,}181{,}533{,}920$.
- $(5, 3, 0, 0)$: $L = 184{,}504{,}320$, $Q = 1{,}777{,}672{,}960$,
  $q = 9$, $e = 117{,}134{,}080$, minimum sum of squares
  $17{,}170{,}397{,}440$.
- $(6, 0, 1, 0)$: $L = 5{,}125{,}120$, $Q = 31{,}744{,}160$, $q = 6$,
  $e = 993{,}440$, minimum sum of squares $197{,}419{,}040$.
- $(6, 1, 0, 0)$: $L = 10{,}250{,}240$, $Q = 126{,}976{,}640$, $q = 12$,
  $e = 3{,}973{,}760$, minimum sum of squares $1{,}575{,}378{,}560$.

### Dual contradiction

All multipliers in `DUAL` (116 active positive semidefinite terms) and
`CELLS` (4 occupancy terms) are exact positive integers, symmetrized
under $j \leftrightarrow t$ (valid since $W = N - W = 8$, doubling each
cell contribution). The combined function $P(r, j, t)$ has diagonal
value $P(0, 0, 0) = 3{,}251{,}404{,}799{,}999{,}562{,}688{,}864$ and
maximum value $465{,}416{,}932{,}164{,}352$ across all 251 admissible
off-diagonal triples with $2r + j + t \ge 6$. Thus the sum of $P$ over
all $m^2$ ordered pairs is at most

$$
\mathrm{cap} = m P(0, 0, 0) + m(m - 1) \max_{2r + j + t \ge 6} P(r, j, t)
= 1{,}992{,}643{,}604{,}736{,}116{,}757{,}150{,}651{,}520,
$$

while the weighted integer occupancy bounds alone enforce

$$
\mathrm{floor} = 1{,}992{,}645{,}599{,}807{,}450{,}434{,}752{,}747{,}520,
$$

exceeding $\mathrm{cap}$ by $1{,}995{,}071{,}333{,}677{,}602{,}096{,}000 > 0$
while the 116 positive semidefinite terms sum nonnegatively. This
contradiction excludes $m = 566{,}860$ and proves
$A_4^{\mathrm{GC,RC}}(16, 6, 8) \le 283{,}429$.

## Credits and overlap

Gaborit–King (2010) and Aboluion–Smith–Perkins (2012) supply the
benchmarks and earlier coding constructions. The integer
association-scheme dual framework with PSD kernels and occupancy cuts is
adapted from `#636`, `#646`, and `#667`; the nonlinear Klein-quadric
$\mathrm{RM}(2, 4) / \mathrm{RM}(1, 4)$ coset-packing construction,
order-3/order-18 orthogonal symmetry search, round-trip lossless
encoding and exhaustive checker, and exact integer dual multipliers here
are specific to `(16, 6, 8)` RC.

Related constructions and certificate work include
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

I excluded all previously claimed cells, including `(16, 5, 8)` RC from
`#647 (mrcoven94-17)` and `(16, 8, 8)` RC from `#667 (mrcoven94-24)`. I
checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 40 matching open PRs #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652, #656, #659, #662,
#664, #667, #668, #672, #674, #675, #677, #680, and #681. None claimed
the reverse-complement cell `(16, 6, 8)`.

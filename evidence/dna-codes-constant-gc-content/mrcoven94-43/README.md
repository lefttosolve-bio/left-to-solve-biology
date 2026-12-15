# 145,920 ordinary constant-GC words at (16, 6, 8)

$$
145{,}920 \le A_4^{\mathrm{GC}}(16,6,8) \le 566{,}859.
$$

Each codeword has length 16 over `{A, C, G, T}` and contains exactly
eight GC letters (`C` or `G`), with pairwise Hamming distance at least
six across all $\binom{145{,}920}{2} = 10{,}646{,}250{,}240$ unordered
pairs. This claims only the ordinary constant-GC cell $(16, 6, 8)$
(first table, no reverse-complement constraint), improving the published
lower bound by 31.03% while slashing 1,000 below the raw Delsarte
association-scheme LP ceiling ($567{,}859 \to 566{,}859$) via an exact
pure-integer PSD + occupancy dual certificate. The exact maximum remains
open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 111,360 | 34,560 | 31.03% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) ($2 \times 55{,}424$) | 110,848 | 35,072 | 31.64% |

The June 23, 2010 Gaborit–King first table already incorporates the
linear and nonlinear ordinary constant-GC constructions of Smith,
Aboluion, Montemanni, and Perkins (2011, *Discrete Mathematics* 311,
1207–1219) and records $111{,}360^{\mathrm{c}}$ from the extended
quaternary BCH $[16, 9, 6]_4$ slice ($870 \times 128 = 111{,}360$).
This nonlinear witness lifts the 190-vertex Klein-quadric
$\mathrm{RM}(2, 4) / \mathrm{RM}(1, 4)$ coset-packing of
`#686 (mrcoven94-32)` into the ordinary GC table without the
reverse-complement constraint: dropping the shift $\Delta t$ and the
512 palindromic self-RC exclusions yields the full unpruned
$190 \times 24 \times 32 = 145{,}920$ words ($+512$ words above the
doubled `#686` code $145{,}408$, and $+34{,}560$ above the published
111,360 benchmark).

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations or true divisions (`/`). Its last line matches
`claim.json`. The first JSON line gives the table, parameters, size,
upper bound, verification counts, an exact distance-6 witness pair, and
a compact lossless encoding of all 145,920 16-letter DNA words under
`"words"` (`zlib` level 9 + `base64` of GC-mask grouped little-endian
16-bit XOR-delta $(g, t)$ bit planes). This standalone reader recovers
all 145,920 DNA strings using only `result.txt`:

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

With only `run.py` mounted read-only, the official offline Docker
command (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1
--memory 2g --read-only`) ran in 1.599 s wall time on run 1 and 0.964 s
on run 2 (0.586 s inner Python time), peaked at 17,800 KiB (17.38 MiB)
process RSS, emitted 8,397 bytes of stdout, and produced byte-identical
output across both runs. Both `-O` and `-OO` exited with status 1 and
empty stdout. Static AST inspection confirmed zero float literals, zero
`float` references, zero `ast.Div` (`/`) nodes, and stdlib-only imports
(`base64`, `functools`, `json`, `math`, `zlib`).

An independent zero-assumption C++ brute-force auditor decoded only the
emitted Docker stdout `"words"` payload into 145,920 explicit
16-character ASCII DNA strings, verified length 16, alphabet
`{A, C, G, T}`, GC weight 8, and exact distinctness across all 840 GC
masks, and directly computed the Hamming distance of all
$\binom{145{,}920}{2} = 10{,}646{,}250{,}240$ unordered pairs in 26.211
seconds. Zero pairs had distance below 6 (attaining exact minimum 6,
e.g. `CCCCCGATCGATAAAA` and `CCCGCCATCCTAAATA`), with exact complete
pairwise distance distribution:

- $d = 6$: 26,898,432
- $d = 7$: 69,378,048
- $d = 8$: 191,580,672
- $d = 9$: 571,760,640
- $d = 10$: 1,215,700,992
- $d = 11$: 1,850,646,528
- $d = 12$: 2,390,808,576
- $d = 13$: 2,197,757,952
- $d = 14$: 1,440,067,584
- $d = 15$: 571,686,912
- $d = 16$: 119,963,904

## Construction

Encode a length-16 DNA word by two 16-bit masks $(g, t)$ with letter
$2g_i + t_i$ in zero-based `ATCG` order at position
$i \in \{0,\dots,15\}$, so $g_i = 1$ marks GC letters (`C` or `G`).

### Nonlinear Klein-quadric coset packing in $\mathrm{RM}(2, 4) / \mathrm{RM}(1, 4)$

Identify the 16 positions with $\mathbb{F}_2^4$. The second-order
Reed–Muller code $\mathrm{RM}(2, 4)$ ($[16, 11, 4]_2$) partitions over
$\mathrm{RM}(1, 4)$ ($[16, 5, 8]_2$, 32 words) into 64 cosets indexed by
quadratic forms $c \in \mathbb{F}_2^6$ with Pfaffian
$\mathrm{Pf}(c) \in \mathbb{F}_2$:

- $c = 0$: minimum weight 0 (contains 30 weight-8 masks).
- 35 Klein-quadric cosets $Q^+(5, 2)$ ($\mathrm{Pf}(c) = 0, c \ne 0$):
  minimum weight 4 (each contains 24 weight-8 masks and 4 weight-4 words).
- 28 bent cosets ($\mathrm{Pf}(c) = 1$): minimum weight 6 (0 weight-8 masks).

A linear $[16, 9, 6]_4$ slice caps at 4 $\mathrm{RM}(1, 4)$-cosets (128
binary words) per GC mask, yielding $870 \times 128 = 111{,}360$. By
contrast, the nonlinear Nordstrom–Robinson code $\mathrm{NR}_{16}$ packs
up to 8 mutually bent-separated $\mathrm{RM}(1, 4)$-cosets (256 binary
words at distance 6) inside $\mathrm{RM}(2, 4)$ on a single GC mask.

For $(g, t)$ with $g \in Q_g + \mathrm{RM}(1, 4)$ ($\mathrm{wt}(g) = 8$)
and $t \in Q_c + \mathrm{RM}(1, 4)$:

1. Within a fixed GC coset $g$, two $t$-cosets $c_1 \ne c_2$ conflict
   (distance $< 6$) if and only if $c_1 \oplus c_2 \in Q^+(5, 2)$; bent
   differences guarantee distance $\ge 6$.
2. Across two distinct GC cosets $g_1 \ne g_2$, if $u = g_1 \oplus g_2$
   is bent then every pair $(c_1, c_2)$ has distance $\ge 6$; if
   $u \in Q^+(5, 2)$, $(g_1, c_1)$ and $(g_2, c_2)$ conflict if and only
   if $c_2 \in \{c_1, c_1 \oplus u\}$.

The explicit 190-vertex independent set `COSET_PAIRS` (found via the
order-3/order-18 orthogonal symmetry in $O^+(6, 2) \ltimes \mathbb{F}_2^6$
from `#686`) assigns 8 GC cosets full 8-coset $\mathrm{NR}_{16}$ fibers,
18 GC cosets 6-coset fibers, and 9 GC cosets 2-coset fibers
($8\cdot 8 + 18\cdot 6 + 9\cdot 2 = 190$ pairs). Without the RC
constraint, zero words are dropped from any coset, giving
$190 \times 24 \times 32 = 145{,}920$ words across 840 GC masks (4,560
$\mathrm{RM}(1, 4)$ blocks). This code is strictly 2-dominating in both
the $36 \times 64$ coset-level graph and the $870 \times 64$ mask-level
graph, and exhaustive checking confirmed zero free words on any of the
30 masks of $c = 0$ ($30 \times 65{,}536 = 1{,}966{,}080$ candidates)
and zero free words across 40 sampled masks outside $\mathrm{RM}(2, 4)$
($2{,}621{,}440$ candidates).

### Screening across uncontested $n = 16$ cells

Before locking `A_4^{GC}(16, 6, 8)`, I screened the remaining
uncontested $n = 16, w = 8$ ordinary-GC and RC cells:

- **`A_4^{GC}(16, 6, 8)` (selected)**: $145{,}920$ vs $111{,}360$
  ($+34{,}560$ words, **$+31.03\%$**), paired with exact global
  occupancy-LP upper bound $566{,}859$ ($-1{,}000$ below raw Delsarte
  LP $567{,}859$).
- `A_4^{GC}(16, 10, 8)`: $216$ vs $177$ ($+39$ words, $+22.03\%$) via
  correlated $\mathrm{RM}(2, 4) \times \mathrm{RM}(2, 4)$ packing
  ($\{0, 30\} \times 4$ blocks).
- `A_4^{GC}(16, 11, 8)`: $144$ vs $117$ GK / $136$ ($2 \times$ ASP 2012)
  ($+23.08\%$ / $+5.88\%$) via mutually bent $\{1, 38, 61\} \times 2$
  blocks.
- `A_4^{GC,RC}(16, 3, 8)`: $13{,}178{,}880$ vs $13{,}174{,}400$
  ($+4{,}480$ reps, $+0.0340\%$) via mirror-symmetric $[16, 13, 3]_4$.

### Self-contained verification in `run.py`

`certify_decoded` independently verifies every constraint directly on
the round-trip decoded `"words"` payload emitted to stdout:

1. Letter bijection, GC classification, $\mathrm{RM}(1, 4)$ linearity
   and minimum nonzero weight $8$, `QREP` linearity, and exact partition
   of all 2,048 words of $\mathrm{RM}(2, 4)$ into 64 cosets.
2. Round-trip decoding of the emitted base64+zlib payload to all 145,920
   distinct words across 840 strictly increasing weight-8 GC masks,
   confirming exact 32-word $\mathrm{RM}(1, 4)$ coset structure (4,560
   blocks) and literal 16-character ASCII DNA formatting.
3. Exhaustive certification of all $\binom{145{,}920}{2} =
   10{,}646{,}250{,}240$ unordered pairs of distinct words:
   - 14,623,488 within-mask pairs across all 840 GC masks via the
     directly computed coset minimum-weight table `min_w`.
   - 9,876,652,032 cross-mask pairs across 327,180 GC-mask pairs with
     $\mathrm{wt}(g_1 \oplus g_2) \ge 6$.
   - 754,974,720 cross-mask pairs across all 25,200 short GC-mask pairs
     ($\mathrm{wt}(g_1 \oplus g_2) = 4$, spanning 140 distinct weight-4
     differences), where $\min_{r \in \mathrm{RM}(1, 4)}
     \mathrm{wt}((g_1 \oplus g_2) \mathbin{\mathrm{OR}} (Q_{c_1 \oplus c_2}
     \oplus r)) \ge 6$ is computed exhaustively and asserted for every
     active coset pair $(c_1, c_2)$.

## Exact upper certificate

A code of size $m = 566{,}860$ in $S(16, 8)$ with minimum Hamming
distance 6 (and any larger code, by taking a subset of size
$m = 566{,}860$) is excluded by the following exact pure-integer
association-scheme LP dual with integer occupancy cuts, independently of
the construction. This tightens the raw Delsarte association-scheme LP
bound ($m \le 567{,}859.09$, i.e. $A_4^{\mathrm{GC}}(16, 6, 8) \le
567{,}859$) by exactly 1,000 to $566{,}859$, matching the global
cutting-plane optimum over all $(a, b, c, d)$ occupancy cells.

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
value $P(0, 0, 0) = 3{,}251{,}404{,}799{,}999{,}082{,}861{,}288$ and
maximum value $465{,}416{,}875{,}973{,}504$ across all 251 admissible
off-diagonal triples with $2r + j + t \ge 6$. Thus the sum of $P$ over
all $m^2$ ordered pairs is at most

$$
\mathrm{cap} = m P(0, 0, 0) + m(m - 1) \max_{2r + j + t \ge 6} P(r, j, t)
= 1{,}992{,}643{,}586{,}680{,}056{,}839{,}450{,}876{,}640,
$$

while the weighted integer occupancy bounds alone enforce

$$
\mathrm{floor} = 1{,}992{,}645{,}599{,}832{,}982{,}359{,}477{,}094{,}400,
$$

exceeding $\mathrm{cap}$ by $2{,}013{,}152{,}925{,}520{,}026{,}217{,}760 > 0$
while the 116 positive semidefinite terms sum nonnegatively. This
contradiction excludes $m = 566{,}860$ and proves
$A_4^{\mathrm{GC}}(16, 6, 8) \le 566{,}859$.

## Credits and overlap

Gaborit–King (2010), Smith–Aboluion–Montemanni–Perkins (2011), and
Aboluion–Smith–Perkins (2012) supply the benchmarks and earlier coding
constructions. The nonlinear Klein-quadric
$\mathrm{RM}(2, 4) / \mathrm{RM}(1, 4)$ coset-packing witness builds
directly on `#686 (mrcoven94-32)` (recovering all 512 words lost to
palindromic RC trimming), and the pure-integer association-scheme PSD +
occupancy dual framework builds on `#636`, `#646`, `#667`, `#686`, and
`#707` (re-solved globally over all occupancy cells via zero-cancellation
cutting planes).

Related constructions and certificate work include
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

I excluded all previously claimed cells, including `(16, 5, 8)` RC
(`#647`), `(16, 8, 8)` RC (`#667`), `(16, 6, 8)` RC (`#686`),
`(16, 4, 8)` RC (`#707`), and `(16, 13, 8)` RC (`#396`). I checked all
39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 51 matching open PRs #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652, #656, #659, #662,
#664, #667, #668, #672, #674, #675, #677, #680, #681, #686, #701, #702,
#704, #705, #707, #712, #713, #714, #715, and #716. None claimed any
ordinary constant-GC cell of length 16, including `(16, 6, 8)`.

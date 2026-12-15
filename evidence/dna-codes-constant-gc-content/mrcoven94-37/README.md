# 3,294,720 reverse-complement representatives at (16, 4, 8)

$$
3{,}294{,}720 \le A_4^{\mathrm{GC,RC}}(16,4,8) \le 5{,}823{,}190.
$$

Each representative has length 16 over `{A, C, G, T}` and contains
exactly eight GC letters. Adjoining the reverse complement of every
representative produces 6,589,440 distinct words of minimum Hamming
distance 4 and minimum self-distance $d(w, \mathrm{rc}(w)) = 4$ (zero
self-reverse-complement words). This improves the secondary
reverse-complement table cell $(16, 4, 8)$ strictly above both
Gaborit–King (2010) and Aboluion–Smith–Perkins (2012), while the exact
pure-integer association-scheme LP + occupancy dual upper bound slashes
5,233 below the raw Delsarte association-scheme LP ceiling
($5{,}828{,}423 \to 5{,}823{,}190$). The exact maximum remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 3,293,600 | 1,120 | 0.0340% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 3,293,600 | 1,120 | 0.0340% |

The 2012 value comes from [Mikhail Levit's numerical comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt),
which covers all 170 entries and records 3,293,600 in both the 2010 and
2012 tables for length 16, distance 4. Both earlier entries obtain a
$[16, 12, 4]_4$ slice at GC weight 8 ($12{,}870 \times 512 =
6{,}589{,}440$ words) whose zero-shift coset contains 2,240
self-reverse-complement words across the 70 palindromic GC masks,
yielding $(6{,}589{,}440 - 2{,}240) / 2 = 3{,}293{,}600$
representatives. Ordering coordinates by a mirror-symmetric affine
elliptic quadric ovoid $Q^-(3, 4) \subset \mathrm{PG}(3, 4)$ and
applying the exact RC-invariant coset shift $z = 10$ eliminates all
2,240 self-reverse-complement words, recovering all 1,120 lost
representative pairs ($3{,}293{,}600 + 1{,}120 = 3{,}294{,}720$) with
zero distance-2 self-pairs ($d(w, \mathrm{rc}(w)) \ge 4$ everywhere).

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations or true divisions (`/`). Its last line matches
`claim.json`. The first JSON line reports the table, parameters, size,
verification counts, witness pairs, exact self-distance histogram, and a
compact lossless dictionary encoding of all 3,294,720 canonical
16-letter DNA representatives under `"words"` (`zlib` level 9 + `base64`
of 68 little-endian 16-bit monotone-delta $t$-tables and 6,470
delta-encoded GC-mask groups). This standalone reader recovers all
3,294,720 DNA strings directly from `result.txt` with zero syndrome or
reversal logic:

```python
import base64, json, struct, zlib

LETTERS = "ATCG"
with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

assert claim == {"interval": [str(record["size"]), str(record["upper_bound"])]}
raw = zlib.decompress(base64.b64decode(record["words"]))
off = 0
n_tables, n_groups = struct.unpack_from("<HH", raw, off)
off += 4
tables = []
for _ in range(n_tables):
    (cnt,) = struct.unpack_from("<H", raw, off)
    off += 2
    vals = []
    cur = 0
    for idx, (delta,) in enumerate(struct.iter_unpack("<H", raw[off : off + 2 * cnt])):
        cur = delta if idx == 0 else cur + delta
        vals.append(cur)
    off += 2 * cnt
    tables.append(vals)

words = []
g = 0
for _ in range(n_groups):
    dg, tid = struct.unpack_from("<HB", raw, off)
    off += 3
    g += dg
    for t in tables[tid]:
        words.append(
            "".join(LETTERS[(((g >> i) & 1) << 1) | ((t >> i) & 1)] for i in range(16))
        )
assert off == len(raw) and len(words) == record["size"]
```

With only `run.py` mounted read-only, the official offline Docker
command (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1
--memory 2g --read-only`) ran in 2.265 s wall time on run 1 and 1.398 s
on run 2 (0.578 s inner Python time), peaked at 16,968 KiB (16.57 MiB)
process RSS, emitted 13,610 bytes of stdout, and produced byte-identical
output across both runs. Both `-O` and `-OO` exited with status 1 and
empty stdout. Static AST inspection confirmed zero float literals, zero
`float` references, zero `ast.Div` (`/`) nodes, and stdlib-only imports
(`base64`, `functools`, `json`, `math`, `struct`, `zlib`).

An independent zero-assumption C++ auditor decoded only the emitted
Docker stdout `"words"` payload into 3,294,720 explicit 16-character
ASCII DNA strings, verified alphabet `{A, C, G, T}`, length 16, GC
weight 8, exact reverse-complement distinctness across all 6,589,440
doubled words ($C \cap \mathrm{rc}(C) = \emptyset$ across all
$\binom{16}{8} = 12{,}870$ GC masks), exact minimum self-distance
$d(w, \mathrm{rc}(w)) = 4$, and exhaustively checked all
$\binom{6{,}589{,}440}{2} = 21{,}710{,}356{,}462{,}080$ unordered
pairwise Hamming distances directly in DNA space (1,683,601,920
within-mask pairs with $d_{\min} = 4$; all 411,840 distance-2 GC-mask
pairs spanning 107,961,384,960 word pairs with zero $d \le 3$
collisions; all remaining pairs have $\mathrm{wt}(g_1 \oplus g_2) \ge 4$)
in 7.855 seconds. Across all 3,294,720 canonical representatives, the
exact self-distance histogram computed independently in both `run.py` and
the C++ auditor matches digit-for-digit:

- $d(w, \mathrm{rc}(w)) = 4$: 9,600 (witness `TTATGGGCCCCCAAAA`)
- $d(w, \mathrm{rc}(w)) = 6$: 61,440
- $d(w, \mathrm{rc}(w)) = 8$: 263,936
- $d(w, \mathrm{rc}(w)) = 10$: 557,056
- $d(w, \mathrm{rc}(w)) = 12$: 1,072,512
- $d(w, \mathrm{rc}(w)) = 14$: 913,408
- $d(w, \mathrm{rc}(w)) = 16$: 416,768

Pairwise distance 4 is attained (e.g., `CCGCGGGCAAAAAAAA` and
`GGCGGGGCAAAAAAAA`).

## Construction

Encode a length-16 DNA word by two 16-bit masks $(g, t)$ with letter
$2g_i + t_i$ in zero-based `ATCG` order at coordinate
$i \in \{0,\dots,15\}$, so $g_i = 1$ marks GC letters (`C`, `G`) and
$t_i \mapsto 1 - t_i$ is Watson–Crick complementation (`A <-> T`,
`C <-> G`). Reverse complementation acts as $(g, t) \mapsto (Rg,
\text{0xFFFF} \oplus Rt)$, where $R$ reverses 16 bits ($i \mapsto
15 - i$).

### Mirror-symmetric affine ovoid $Q^-(3, 4)$ and zero-self-RC shift

Over $\mathbb{F}_4 = \{0, 1, u, u+1\}$ ($u^2 = u + 1$), identify the 16
coordinate indices $i = 4x + y \in \{0,\dots,15\}$ with affine points
$(x, y) \in \mathbb{F}_4^2$, and form the $4 \times 16$ parity-check
matrix $H$ whose $i$-th column is

$$
\mathrm{col}_i = \bigl(1,\; x,\; y,\; x^2 + xy + u y^2\bigr)^{\!\top}
\in \mathbb{F}_4^4.
$$

These 16 columns are 16 of the 17 points of the elliptic quadric ovoid
$Q^-(3, 4) \subset \mathrm{PG}(3, 4)$; no three columns are
$\mathbb{F}_4$-linearly dependent, so $\ker(H)$ is a linear
$[16, 12, 4]_4$ MDS-ovoid code of minimum distance 4. Mapping each
coordinate $(g_i, t_i)$ to $g_i u + t_i \in \mathbb{F}_4$, row 0
$(1,\dots,1)$ imposes $(\sum g_i)u + \sum t_i = 0$. On the constant-GC
slice $\mathrm{wt}(g) = 8$, the $u$-component $\sum g_i \equiv 0 \pmod 2$
vanishes automatically, leaving 7 binary parity bits $A_i$ (for $g_i$)
and $B_i$ (for $t_i$, with bit 0 equal to 1 enforcing $\mathrm{wt}(t)
\equiv 0 \pmod 2$).

Bit reversal $i \mapsto 15 - i = i \oplus 15$ acts on $\mathbb{F}_4^2$
as the affine translation $(x, y) \mapsto (x + 3, y + 3)$ (where
$3 = u + 1$), which satisfies

$$
Q(x + 3, y + 3) = Q(x, y) + 3x + 3y + u \cdot 3^2
$$

and is therefore a linear automorphism of the column span of $H$.
Setting the 7-bit syndrome shift to $z = 10$ (even bit 0, so every
$t$-mask has even weight):

$$
S = \bigl\{(g, t) \in \{0,1\}^{16} \times \{0,1\}^{16} : \mathrm{wt}(g) = 8,\; A(g) \oplus B(t) = 10\bigr\}
$$

satisfies:

1. **Exact size and distance 4.** Every even 7-bit syndrome in
   $\{0, 2, \dots, 126\}$ has exactly 512 $t$-masks under $B$, giving
   $|S| = \binom{16}{8} \times 512 = 6{,}589{,}440$ words. Because $S$
   is a coset of a linear subcode of $\ker(H)$, every nonzero difference
   $(u, v) = (g_1 \oplus g_2, t_1 \oplus t_2)$ has even $\mathrm{wt}(u)$
   and $A(u) \oplus B(v) = 0$; `certify_decoded` exhaustively verifies
   all $16 \cdot 3 + \binom{16}{2}\cdot 9 + \binom{16}{3}\cdot 27 =
   16{,}248$ nonzero 4-ary displacements of Hamming weight $\le 3$ have
   no valid solution.
2. **Exact reverse-complement closure.** Across all 12,870 weight-8
   masks $g$, $(g, t) \in S \iff (Rg, \text{0xFFFF} \oplus Rt) \in S$.
   All 6,400 non-palindromic GC-mask pairs $\{g, Rg\}$ ($g < Rg$) have
   $\mathrm{wt}(g \oplus Rg) \in \{4, 8, 12, 16\} \ge 4$ automatically,
   contributing $6{,}400 \times 512 = 3{,}276{,}800$ canonical
   representatives.
3. **Zero self-RC words and $d(w, \mathrm{rc}(w)) \ge 4$ on all 70
   palindromic GC masks.** On the 70 self-reverse masks $g = Rg$, the
   target $t$-syndromes hit only 4 even rows (`rk` $\in \{5, 21, 37,
   53\}$). Because $z = 10$ avoids the anti-palindromic syndrome fiber
   and every $t$ has even weight (so $\mathrm{wt}(t \oplus \text{0xFFFF}
   \oplus Rt)$ cannot equal 2), every one of the $70 \times 512 =
   35{,}840$ words on palindromic masks satisfies $t \ne \text{0xFFFF}
   \oplus Rt$ and $d(w, \mathrm{rc}(w)) \ge 4$, splitting cleanly into
   $70 \times 256 = 17{,}920$ canonical representatives with
   $t < \text{0xFFFF} \oplus Rt$.

Combining both pieces yields $3{,}276{,}800 + 17{,}920 = 3{,}294{,}720$
canonical representatives ($6{,}589{,}440$ doubled words).

### Cell selection across untouched $n = 16, w = 8$ RC cells

Screening the three remaining uncontested $n = 16, w = 8$ RC cells
against both Gaborit–King (2010) and Aboluion–Smith–Perkins (2012):

- `(16, 4, 8)` RC **(selected)**: $3{,}294{,}720$ vs $3{,}293{,}600$
  ($+1{,}120$ reps, $+0.0340\%$ strictly above both 2010 and 2012),
  paired with exact pure-integer upper bound $5{,}823{,}190$ ($-5{,}233$
  below raw Delsarte LP $5{,}828{,}423$, ratio $1.767\times$).
- `(16, 3, 8)` RC: $13{,}178{,}880$ vs $13{,}174{,}400$ ($+4{,}480$ reps,
  identical $+0.0340\%$ lower-bound improvement via mirror-symmetric
  $[16, 13, 3]_4$), $4\times$ larger to decode and audit.
- `(16, 7, 8)` RC: exhaustive testing across extended quaternary BCH
  $[16, 8, 7]_4$, all 306 $S_{18}$ shorten+puncture slices, all 645
  fixed-point-free involutions in $\mathrm{AGL}(4, 2)$, and all 256
  partial `C <-> G` swaps yields at least 128 self-RC words on 8
  palindromic masks, capping at $(27{,}840 - 128)/2 = 13{,}856$ (tying
  ASP 2012 without a strict improvement).

## Exact upper certificate

A code of 5,823,191 representatives would give $m = 11{,}646{,}382$
distinct words after doubling. Reverse complement preserves Hamming
distance and GC weight, and cross distances at least four ensure
disjoint halves. Any larger code contains a subset of size
$m = 11{,}646{,}382$. The exact pure-integer association-scheme LP dual
with integer occupancy cuts excludes every such doubled code,
independently of the construction, tightening the raw Delsarte
association-scheme LP ceiling ($m \le 11{,}656{,}846.49$, i.e.
$A_4^{\mathrm{GC,RC}}(16, 4, 8) \le 5{,}828{,}423$) by exactly 5,233 to
$5{,}823{,}190$ (matching the global cutting-plane optimum over all
$(a, b, c, d)$ occupancy cells).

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

At $m = 11{,}646{,}382$, `CELLS` uses four occupancy configurations:

- $(6, 1, 0, 7)$: $L = 369{,}008{,}640$, $Q = 2{,}608{,}789{,}568$,
  $q = 7$, $e = 25{,}729{,}088$, minimum sum of squares
  $18{,}467{,}359{,}680$.
- $(6, 3, 1, 0)$: $L = 3{,}444{,}080{,}640$, $Q = 36{,}523{,}053{,}952$,
  $q = 10$, $e = 2{,}082{,}247{,}552$, minimum sum of squares
  $388{,}135{,}262{,}592$.
- $(7, 1, 0, 7)$: $L = 210{,}862{,}080$, $Q = 745{,}368{,}448$,
  $q = 3$, $e = 112{,}782{,}208$, minimum sum of squares
  $2{,}687{,}234{,}176$.
- $(7, 2, 0, 0)$: $L = 210{,}862{,}080$, $Q = 2{,}608{,}789{,}568$,
  $q = 12$, $e = 78{,}444{,}608$, minimum sum of squares
  $32{,}325{,}254{,}720$.

### Dual contradiction

All multipliers in `DUAL` (136 active positive semidefinite terms) and
`CELLS` (4 occupancy terms) are exact positive integers, symmetrized
under $j \leftrightarrow t$ (valid since $W = N - W = 8$, doubling each
cell contribution). The combined function $P(r, j, t)$ has diagonal
value $P(0, 0, 0) = 32{,}514{,}047{,}999{,}998{,}270{,}102{,}632$ and
maximum value $426{,}134{,}628$ across all 272 admissible off-diagonal
triples with $2r + j + t \ge 4$. Thus the sum of $P$ over all $m^2$
ordered pairs is at most

$$
\mathrm{cap} = m P(0, 0, 0) + m(m - 1) \max_{2r + j + t \ge 4} P(r, j, t)
= 378{,}671{,}081{,}174{,}450{,}623{,}368{,}041{,}449{,}800,
$$

while the weighted integer occupancy bounds alone enforce

$$
\mathrm{floor} = 378{,}671{,}088{,}174{,}048{,}018{,}996{,}895{,}801{,}344,
$$

exceeding $\mathrm{cap}$ by $6{,}999{,}597{,}395{,}628{,}854{,}351{,}544 > 0$
while the 136 positive semidefinite terms sum nonnegatively. This
contradiction excludes $m = 11{,}646{,}382$ and proves
$A_4^{\mathrm{GC,RC}}(16, 4, 8) \le 5{,}823{,}190$.

## Credits and overlap

Gaborit–King (2010) and Aboluion–Smith–Perkins (2012) supply the
benchmarks and earlier coding constructions. The pure-integer
association-scheme dual framework with PSD kernels and occupancy cuts is
adapted from `#636`, `#646`, `#667`, and `#686`; the mirror-symmetric
affine ovoid $Q^-(3, 4)$ coordinate ordering, zero-self-RC coset shift
$z = 10$, round-trip lossless dictionary encoding and exhaustive
verifier, and exact integer dual multipliers here are specific to
`(16, 4, 8)` RC.

Related constructions and certificate work include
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

I excluded all previously claimed cells, including `(16, 5, 8)` RC from
`#647 (mrcoven94-17)`, `(16, 8, 8)` RC from `#667 (mrcoven94-24)`, and
`(16, 6, 8)` RC from `#686 (mrcoven94-32)`. I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 45 matching open PRs #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652, #656, #659, #662,
#664, #667, #668, #672, #674, #675, #677, #680, #681, #686, #701, #702,
#704, and #705. None claimed the reverse-complement cell `(16, 4, 8)`.

# 2,146,048 reverse-complement representatives at (18, 5, 9)

$$
2{,}146{,}048 \le A_4^{\mathrm{GC,RC}}(18,5,9) \le 11{,}741{,}612.
$$

Each representative contains nine GC letters. Adjoining its reverse
complement for every representative gives 4,292,096 distinct words
of minimum Hamming distance at least five. This improves one secondary
table cell. The exact maximum remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 698,592 | 1,447,456 | 207.20% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 699,624 | 1,446,424 | 206.74% |

The 2012 number comes from [Mikhail Levit's numerical comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The comparison covers all 170 entries and lists both numbers for
length 18, distance five. The 2012 table allows the best weight.
This witness holds the weight fixed at nine.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier
takes no input and uses standard-library integer arithmetic. Its
last line matches `claim.json`. The first JSON line gives the table,
parameters, size, verification count and a compressed list of all
representatives.

Both byte strings use zlib followed by base64. All integers are
little-endian. A five-byte group record gives a three-byte GC mask
and a two-byte dictionary key. Each dictionary record gives its
two-byte key and 256 three-byte XOR differences, starting from zero.
The first letter is bit zero. This decoder uses only the output.

```python
import base64
import json
import zlib

def raw(s):
    return zlib.decompress(base64.b64decode(s, validate=True))

def read(b, i, n):
    return int.from_bytes(b[i:i+n], "little")

def decode(record):
    data = raw(record["words"]["blocks"])
    groups = raw(record["words"]["groups"])
    assert len(data) == 1024*770 and len(groups) == 8383*5
    blocks = {}
    for i in range(0, len(data), 770):
        k = read(data, i, 2)
        row = []
        t = 0
        for j in range(i+2, i+770, 3):
            t ^= read(data, j, 3)
            row.append(t)
        blocks[k] = row
    for i in range(0, len(groups), 5):
        g = read(groups, i, 3)
        for t in blocks[read(groups, i+3, 2)]:
            yield "".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                          for j in range(18))

with open("result.txt") as f:
    for word in decode(json.loads(f.readline())):
        print(word)
```

With only `run.py` mounted, the official offline Docker command took
7.316 seconds and emitted 58,253 bytes. A second run with the same
limits produced identical bytes and measured 31,660 KiB peak process
RSS. Both `-O` and `-OO` exited with status 1 and empty stdout.
An independent decode counted 22,208 representatives with self-distance
six and none with smaller self-distance. From the decoded low-mask
dictionary I also recovered the binary checksum columns and checked
all 4,120,095 unordered pairs of different blocks whose GC masks
differ in two or four places. For each such pair I ruled out every
low-mask displacement that would give distance below five. The
remaining distinct blocks have GC masks at distance at least six.

## Construction

Use two binary masks $g,t$ of length 18. At position $i$ use letter
$2g_i+t_i$ in zero-based ATCG order. For a list of column labels
$B$, let $B(t)$ be the XOR of the labels at positions set in $t$.
Define $A(g)$ likewise. The arrays in `run.py` have 12-bit entries.

A block $(g,k)$ contains every word with that GC mask and $B(t)=k$.
The program enumerates all $2^{18}$ low masks. It finds 1,024 nonempty
blocks of low masks, each containing 256 distinct values. The list
`GROUPS` stores $4096g+k$ for each of the 8,383 representative blocks.
A word's syndrome is $A(g)\oplus B(t)$.

### Finding the blocks

I searched for column pairs with a common symmetry. On the syndrome
space the involution is $T(v)=v\oplus((v\mathbin{\&}31)\ll7)$.
It exchanges each label and its mirror. The search used nine pairs
of two-dimensional binary spaces whose projections onto the bottom
five bits have disjoint nonzero vectors. I varied the remaining bits
to reduce the number of dependencies involving up to four positions.

Start with syndrome 65. There are 24,380 eligible weight-nine GC masks.
The only nonzero differences of weight below five with syndrome zero
are $(540,512)$ and $(57600,256)$ in decimal $(g,t)$ notation.
Their GC masks are reversals of one another. These differences define
a graph on the eligible GC masks. Join two masks when their XOR is
540 or 57600. Of the eligible masks, 8,268 are isolated. The rest
form edges and four-cycles because the two changes act on disjoint
sets of positions. Keep all isolated masks and one side of each
bipartite component, coupling the choices under reversal. This gives
16,324 blocks including mates, or 8,162 representative blocks.

For a candidate block of a different syndrome, each short difference
to the initial syndrome either forbids the candidate at an isolated
mask or forces a side choice for a component, whenever the changed
mask is eligible. I discarded incompatible choices and conflicts with
the candidate's own mate. A search on the remaining candidates
allowed two insertions together only if their side choices agreed and
all distances between the two blocks and their mates were sufficient.
It selected 221 additional representative blocks, contributing 56,576
representatives. The certificate stores the resulting list directly.
The checker does not depend on reproducing or trusting this search.

### Checking the doubled code

Let $R$ reverse 18 bits. The mate of $(g,t)$ is
$(Rg,\mathbf1\oplus Rt)$. The verifier checks the letter bijection,
GC classification and complement mapping at each position for every
bit combination. It tests the low-mask involution and its syndrome
$T(B(t))\oplus B(\mathbf1)$ on every low mask. Since this map is
injective and block sizes agree, it takes the entire block onto the
asserted mate block.

For every representative block the verifier checks both 18-bit mask
ranges, both GC weights, $g<Rg$, and uniqueness of both block keys
in the doubled collection. Within a block the low masks are strictly
increasing. Different block keys cannot share a word because its
mask and checksum determine its key. The checker tests the compression
round trip. If $g$ and $Rg$ alone differ in fewer than five positions,
it also explicitly checks each of the 256 self-distances using both
bit planes.

For two words let $u$ and $v$ be the XORs of their GC and low masks.
The distance is the number of set bits in $u\mathbin{\mathrm{OR}}v$.
The checker enumerates all 271,323 nonzero differences of weights
one through four, choosing the support and one of the three nonzero
bit pairs at each position. For each such difference insert $u$ into

$$
F[A(u)\oplus B(v)].
$$

Group all 16,766 doubled blocks by syndrome. For every pair of
syndromes $s,t$, the verifier excludes $g\oplus h\in F[s\oplus t]$
for every pair of their GC masks. It either tests each mask pair
or tests each forbidden displacement against the other set of masks,
whichever takes fewer iterations. Linearity of the XOR checks would
place every short pair in precisely such a test. This includes
within-block pairs since $0\notin F[0]$. The count covers all
281,098,756 ordered block pairs, accounting for both orders by
symmetry. Thus all 9,211,041,890,560 unordered pairs of distinct
words in the doubled collection satisfy the distance bound.

## Exact upper certificate

A code of 11,741,613 representatives would give $m=23{,}483{,}226$
distinct words after doubling. Reverse complement preserves Hamming
distance and GC weight. Cross distances at least five ensure disjoint
halves. Any larger code contains a subset of the proposed size.
The following association-scheme LP dual excludes every such doubled
code, independently of the construction.

For an ordered pair, let $r$ count GC-to-AT changes. There are also
$r$ changes from AT to GC. Write $u=9-r$ and $v=9-r$ for the numbers
of common GC and common AT positions. Let $j,t$ count mismatches in
those two common parts. The distance is $2r+j+t$.

### Positive semidefinite kernels

Choose disjoint sets of $a$ GC and $b$ AT positions. Give a word
feature zero if it fails any class requirement. Otherwise take the
product of signs on the selected letters, using opposite signs within
each class. On the unused positions choose an ordered list of
$\ell$ disjoint ordered pairs $(i,k)$. Multiply the feature by
$g_i-g_k$ for each pair, where $g_i$ indicates GC membership.

Sum the products of the two features over all choices, dividing by
$2^\ell$. Summing this kernel over all ordered word pairs including
the diagonal gives a nonnegative sum of squares with that normalization.
Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_i$ for falling
factorials. The kernel vanishes when $a>u$ or $b>v$. Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The first two factors sum the letter signs. A position pair gives
product $+1$ between common GC and common AT, $-1$ between opposite
changes and zero otherwise. Either orientation contributes equally.
Choosing the negative pairs and assigning distinct positions yields
the displayed sum.

### Integer occupancy bounds

Specify letters at $a$ GC and $b$ AT positions, then only classes
at $c$ more GC and $d$ more AT positions. All positions are distinct.
The kernel counting specifications shared by the two words is

$$
G_{abcd}=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d,
$$

with impossible choices counted as zero. There are $L$ specifications
and $Q$ total hits, where

$$
L=\binom{18}a\binom{18-a}b\binom{18-a-b}c
\binom{18-a-b-c}d2^{a+b},\qquad
Q=m\binom9a\binom9b\binom{9-a}c\binom{9-b}d.
$$

The sum of this kernel over ordered word pairs is the sum of squared
occupancies. Write $Q=qL+e$, $0\le e<L$. Each integer occupancy $h$
satisfies $(h-q)(h-q-1)\ge0$. Summing gives the lower bound
$(L-e)q^2+e(q+1)^2$.

### Dual contradiction

Numerical LP search suggested the weights. All stored multipliers
and all verification steps use integers. In `DUAL` each row indexed
by $(a,b)$ starts at $\ell=0$. In `CELLS` the keys are $(a,b,c,d)$.
Each multiplier applies to both the displayed kernel and the kernel
with $j,t$ interchanged. Interchanging classes preserves the space
since both weights equal nine, so the two occupancy bounds coincide.

The checker validates the indices and signs. It adds the 184 active
positive semidefinite terms and five occupancy terms with their
interchanged versions to form a function $P$. The diagonal value is
61846310929844769624491928838963200. Across all 363 admissible
off-diagonal triples with $2r+j+t\ge5$ the maximum is
444261037082078133382348800. Thus the sum of $P$ is at most

$$
mP(0,0,0)+m(m-1)\max_{2r+j+t\ge5}P(r,j,t).
$$

The weighted occupancy bounds alone exceed this cap by
76096993334114701858818455647027200. The remaining totals are
nonnegative. This contradiction gives the upper endpoint.

## Credits and overlap

Gaborit–King (2010) and Aboluion–Smith–Perkins (2012) supply the
benchmarks and earlier coding constructions. I adapted the binary
mask representation, compressed list format and parts of the integer
dual checker from #636. The syndrome checks build on #640. The
column search, block selection and dual multipliers here are specific
to (18, 5, 9).

Related constructions and certificate work include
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
[#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421)
and [#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443).

I excluded the previously assigned cells, including (19, 6, 9) RC
from mrcoven94-15. I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 24 matching open PRs #60, #98, #302, #371, #396, #421,
#443, #455, #475, #480, #552, #567, #579, #581, #583, #595,
#598, #609, #614, #619, #625, #630, #636 and #640.
None claimed the reverse-complement cell (18, 5, 9).

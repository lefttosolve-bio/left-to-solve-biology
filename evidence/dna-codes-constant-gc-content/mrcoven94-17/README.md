# 211,328 reverse-complement representatives at (16, 5, 8)

$$
211{,}328 \le A_4^{\mathrm{GC,RC}}(16,5,8) \le 946{,}883.
$$

This improves one secondary cell. The code has 211,328 words of
length 16, each with exactly eight C or G letters. Adding all reverse
complements gives 422,656 distinct words of minimum Hamming distance
five. The smallest distance from a word to its own mate is six.
The exact maximum remains open.

| Published comparison | Lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 55,376 | 155,952 | 281.62% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 55,376 | 155,952 | 281.62% |

The 2012 comparison uses [Mikhail Levit's transcription and comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It accounts for 170 entries, with 137 unchanged, 33 increases and no
decreases. The entry for length 16 and distance five is unchanged.
The nearby increase to 55,424 is for distance six. The 2012 comparison
allows the best weight, while this construction fixes weight eight.

## Reproduce the word list

Run `python -I run.py > result.txt` with Python 3.12. No inputs or
third-party packages are needed. All certificate arithmetic uses
integers. The first JSON line contains the parameters, all codewords
and two histograms indexed by distance starting at zero. The final
line is `{"interval": ["211328", "946883"]}`.

The list is transposed for compression. Each of the 16 entries in
`words` is a base64-encoded zlib stream containing one column of
211,328 ASCII letters. The following decoder needs only the output.

```python
import base64
import json
import zlib

with open("result.txt") as f:
    record = json.loads(f.readline())
columns = [zlib.decompress(base64.b64decode(s, validate=True))
           for s in record["words"]]
assert len(columns) == 16 and all(len(c) == 211328 for c in columns)
for row in zip(*columns, strict=True):
    print(bytes(row).decode("ascii"))
```

## Construction and lower certificate

Number positions from zero on the left. At position $i$, take the
zero-based letter $2g_i+t_i$ of ATCG. Thus $g$ is the GC mask,
and complement flips all bits of $t$. Bit zero in each integer
is position zero. For labels $A_i$ define $A(g)$ as the XOR of the
labels at the set bits of $g$, and similarly for $B(t)$.

Use the arrays `A` and `B` in `run.py`. The doubled set is exactly

$$
S=\{(g,t): |g|=8,\quad A(g)\oplus B(t)=26\}.
$$

I searched for eight pairs of binary two-dimensional subspaces
in the 12-bit checksum space. The two subspaces in each pair
correspond to mirror positions and are exchanged by
$T(x)=x\oplus((x\mathbin{\&}31)\ll7)$. For the first eight positions
I chose subspaces whose projections onto the bottom five bits had
disjoint sets of nonzero vectors. I then varied the remaining bits
to eliminate zero sums involving up to four positions.

Once those sums were excluded, each position still allowed a choice
of which nonzero vector to assign to a change within a letter class.
I tried binary linear functionals invariant under $T$ and nonzero
on each subspace. For each position the unique nonzero vector
annihilated by the functional became $B_i$. Either remaining vector
could serve as $A_i$. This preserves the short-sum exclusion. I
compared the resulting numbers of weight-eight words for checksums
compatible with reverse complement. In the selected assignment,
$B(65535)=3328=T(26)\oplus26$.

The checker enumerates all 65,536 low masks. Each of 512 attained
checksums has exactly 128 preimages. There are 3,302 weight-eight
masks $g$ for which $26\oplus A(g)$ is attained, so $|S|=422,656$.
The checker visits the full set in strictly increasing order of
$2^{16}g+t$. It constructs every word, checks its alphabet, length
and GC count, and compares its literal Watson–Crick reverse complement
to the letter string obtained from $(Rg,65535\oplus Rt)$, where
$R$ reverses 16 bits. It checks membership of every mate, involution
and every self-distance. Exactly one member of each pair has the
smaller integer key. Those members form the emitted code. Each
compressed column is decompressed and checked before printing.

### All distances in the doubled set

For two words write $u=g\oplus h$ and $v=t\oplus k$. A position
differs precisely when at least one bit differs, so the Hamming
distance is the population count of $u\mathbin{\mathrm{OR}}v$.
Linearity implies $A(u)=B(v)$ for every difference in $S$.
The checker enumerates all 163,668 nonzero differences of weight
at most four by choosing positions and one of three nonzero bit
pairs at each. None satisfies the checksum equality.

The program also counts every distance with multiplicity. It groups
all 10,903,204 ordered GC-mask pairs by $u$. For each pair and each
$v$ with $B(v)=A(u)$, any of the 128 choices of the first low mask
$t$ determines a unique second mask $k=t\oplus v$ in the required
block. Conversely every ordered word pair occurs this way exactly
once. The histogram totals 178,638,094,336, with 422,656 diagonal
pairs, zero at distances one through four and 74,776,576 ordered
pairs at distance five. This accounts for all 89,318,835,840
unordered pairs of distinct words, including all cross distances.

## Exact association-scheme LP dual

Suppose there are 946,884 representatives. A larger code would
contain a subset of that size. Reverse complement preserves weight
and distance, and the cross-distance constraint makes the two
halves disjoint. Doubling therefore gives $m=1,893,768$ words of
minimum distance at least five. The following argument applies to
any such set, regardless of its construction.

For an ordered word pair let $r$ count GC-to-AT changes. There are
equally many AT-to-GC changes. Write $u=8-r$ and $v=8-r$ for the
numbers of common GC and common AT positions. Let $j,t$ count
letter mismatches in those common parts respectively. The distance
is $2r+j+t$.

### Nonnegative kernel sums

Choose disjoint sets of $a$ GC and $b$ AT positions. Assign a word
feature zero if it fails any required class. Otherwise multiply
the signs of its selected letters, giving the two letters of each
class opposite signs. From the unused positions choose an ordered
list of $\ell$ disjoint ordered pairs $(i,k)$. Multiply the feature
by $g_i-g_k$ for each pair, with $g_i$ the GC indicator.

Sum the products of two words' features over these choices and
divide by $2^\ell$. The sum of this kernel over all ordered words
including the diagonal is nonnegative, since each feature contributes
a square after summing over words. Write $(x)_i$ for a falling
factorial and $K_a(n,j)=[z^a](1-z)^j(1+z)^{n-j}$. The kernel
vanishes if $a>u$ or $b>v$. Otherwise it equals

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The first factors sum the sign products. A position pair contributes
$+1$ between common GC and common AT, $-1$ between opposite changes
and zero otherwise. The two orientations cancel the normalization.
Choosing which $i$ pairs are negative and assigning distinct
positions gives the falling factorials.

### Integer occupancies

Specify individual letters at $a$ GC and $b$ AT positions, then
only the classes at $c$ further GC and $d$ further AT positions.
All chosen positions are distinct. The number of specifications
shared by the two words is

$$
G_{abcd}=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d,
$$

with impossible choices counted as zero. The number of specifications
$L$ and the total number of matches $Q$ across the code are

$$
L=\binom{16}a\binom{16-a}b\binom{16-a-b}c
\binom{16-a-b-c}d2^{a+b},\qquad
Q=m\binom8a\binom8b\binom{8-a}c\binom{8-b}d.
$$

The sum of $G$ over ordered word pairs is the sum of squares of
integer occupancies. Write $Q=qL+e$ with $0\le e<L$. Each
occupancy $h$ satisfies $(h-q)(h-q-1)\ge0$, so the sum of squares
is at least $(L-e)q^2+e(q+1)^2$.

### Contradiction

A numerical search suggested multipliers. The certificate stores
integers and the checker validates the indices and signs. Each
`DUAL` row indexed by $(a,b)$ starts with $\ell=0$, and `CELLS`
uses $(a,b,c,d)$. Each multiplier weights the corresponding kernel
and its version with $j,t$ exchanged. Since each class has size
eight, exchanging classes preserves the space and both occupancy
bounds agree.

The combined function $P$ uses 128 positive semidefinite terms
and four occupancy terms before symmetrization. Its diagonal value
is 61574054175778032832970273587200. The maximum over all 263
off-diagonal triples with $2r+j+t\ge5$ is 8912830186598022036172800.
Consequently the sum over the proposed code is at most

$$
mP(0,0,0)+m(m-1)\max_{2r+j+t\ge5}P(r,j,t).
$$

The weighted occupancy lower bounds alone exceed that cap by
34826234699952269248383184896000. The remaining terms have
nonnegative totals. This contradiction proves the upper endpoint.

## Reproduction checks

The official offline Docker run with only `run.py` mounted took 6.915 seconds and printed 29,933 bytes. A second run measured 30,124 KiB peak process RSS and reproduced identical bytes. Both `-O` and `-OO` exited with status 1 and empty stdout.

I independently decoded the printed columns, formed the mates
using letter substitution and reversal, and checked every word
and its uniqueness. Of the 211,328 representatives, 7,440 attain
the minimum self-distance six. Using two bits per letter, I took
the XOR of each doubled word with a common reference word and
reduced those differences to a binary basis of dimension 20.
Every pairwise difference lies in this span. Enumerating all
1,048,575 nonzero elements gave minimum letter weight five.
A separate calculation using a recurrence for the position pairs
also reproduced the dual margin above.

## Credits and scope

The construction builds on the mirrored checksum search of
[#646 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/646)
and the syndrome approach of #640. The integer kernel checker
adapts #646 and #636. The ASCII column list follows the column
compression idea in #619. The labels, weight-eight selection and
dual multipliers here are specific to this cell.

Earlier constructions and certificates include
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

I excluded all previously assigned cells, including (18, 5, 9) RC
from #646, and checked all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
I checked the bodies and README changes of all 25 matching open PRs
on December 14, 2026, covering #60, #98, #302, #371, #396, #421,
#443, #455, #475, #480, #552, #567, #579, #581, #583, #595, #598,
#609, #614, #619, #625, #630, #636, #640 and #646. None claimed
(16, 5, 8) RC.

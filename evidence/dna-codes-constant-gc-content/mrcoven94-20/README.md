# 133,750,784 reverse-complement representatives at (18, 3, 9)

$$
133{,}750{,}784 \le A_4^{\mathrm{GC,RC}}(18,3,9) \le 286{,}621{,}506.
$$

Every word has exactly nine GC letters. Adjoining the reverse
complements gives 267,501,568 distinct words at minimum distance at
least three. The interval counts representatives. The exact maximum
remains open.

| Source | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 44,808,192 | 88,942,592 | 198.50% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 44,933,184 | 88,817,600 | 197.67% |

The 2012 figures come from [Mikhail Levit's comparison of the 170 entries](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The comparison allows the best weight for the 2012 figures. This
construction fixes the weight at nine. Percentages are rounded for
display. The verification uses only integers.

## Choice of cell

I compared four RC cells at length 18 and weight nine. The last
column gives the smallest integer size that would beat the percentage
gains above against both corresponding benchmarks.

| Distance | 2010 | 2012 | Size needed to surpass both gains |
| ---: | ---: | ---: | ---: |
| 3 | 44,808,192 | 44,933,184 | 133,750,785 |
| 4 | 11,202,048 | 11,266,112 | 33,535,379 |
| 6 | 698,592 | 699,624 | 2,085,272 |
| 7 | 41,784 | 43,632 | 129,878 |

Distance three gave the largest improvement I could certify. In the
distance-four screen, the 18 outer columns from #630 with checksum 96
gave 24,420 eligible masks and 2,048 words per mask before halving,
below the threshold. I also screened single binary checksums with
7, 11 and 15 bits for distances 4, 6 and 7 respectively. At each of
these dimensions one more independent bit would already put a
full-rank low-mask construction below the threshold, even if all
48,620 class masks were eligible.

I sampled 10,000 paired column arrays per dimension, reflecting labels
by XOR with their right shift by half the dimension rounded up.
Of these, 9,686, 8,881 and 5,765 respectively had full low-mask rank.
Each full-rank sample admitted a nonzero difference of even class
weight and distance below the target with zero checksum. This screening
guided the choice of cell. It gives no upper bound for the other
distances. Only the distance-three cell is claimed here.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and the 28 [matching open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content)
on 14 December 2026. The PRs were #60, #98, #302, #371, #396, #421,
#443, #455, #475, #480, #552, #567, #579, #581, #583, #595, #598,
#609, #614, #619, #625, #630, #636, #640, #646, #647, #650 and #652.
None claimed any of the four cells in the table above.

## Reproduction and explicit word list

Run `python -I run.py > result.txt` with Python 3.12. The program
uses only the standard library. Its last line matches `claim.json`.
The first line is a JSON record containing the parameters and a
losslessly compressed list of representatives. The following decoder
uses only that record. It streams the list in the order stored.

```python
import base64
import json
import zlib

def raw(text):
    return zlib.decompress(base64.b64decode(text, validate=True))

def read24(data, i):
    return int.from_bytes(data[i:i+3], "little")

def decode(record):
    data = raw(record["words"]["blocks"])
    groups = raw(record["words"]["groups"])
    assert len(data) == 32*8192*3 and len(groups) == 16327*4
    rows = []
    for start in range(0, len(data), 8192*3):
        t = 0
        row = []
        for j in range(start, start+8192*3, 3):
            t ^= read24(data, j)
            row.append(t)
        rows.append(row)
    for i in range(0, len(groups), 4):
        g = read24(groups, i)
        for t in rows[groups[i+3]]:
            yield "".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                          for j in range(18))

with open("result.txt") as f:
    record = json.loads(f.readline())
for word in decode(record):
    print(word)
```

Each four-byte group gives a little-endian 24-bit GC mask and a
one-byte dictionary index. The dictionary lists all 32 rows in index
order. Each row contains 8,192 little-endian 24-bit XOR differences
starting from zero. The first letter of a word is at bit zero.
The verifier checks both compression round trips before printing.

In the offline image `lts-biology-run:ba0c7bb96b07`, with only
`run.py` mounted, the prescribed command took 9.345 seconds including
Docker startup and printed 73,363 bytes. A second run under the same
limits measured 31,592 KiB peak process RSS with `resource.getrusage`
and produced identical bytes. Both `-O` and `-OO` exited with status 1
and empty stdout.

## How the list was found

Write a word as two 18-bit masks $g,t$. The letter index at position
$i$ in ATCG order is $2g_i+t_i$. For a label array $L$, let $L(x)$
be the XOR of the labels where $x$ has a one. A group has one
weight-nine mask $g$ and all low masks $t$ with $B(t)=k$ for a
specified five-bit key $k$. Call $A(g)\oplus k$ its syndrome.

I started with the five-bit checksum and three-color approach of #636.
I searched mirror pairs of labels with $T(v)=v\oplus((v\gg3)\ll1)$.
At the mirror of position $i$ the two labels are $T(A_i)\oplus1$
and $T(B_i)$. The search kept the $B_i$ distinct and nonzero.
An exchange of class bits at $i,j$ can produce distance two only
when the syndrome difference equals an XOR between endpoints in
$\{A_i,A_i\oplus B_i\}$ and $\{A_j,A_j\oplus B_j\}$.

The search led to twelve positions, listed in `ACTIVE`, on which to
vary the syndrome between 24 and 25. The other six positions can be
filled in every way consistent with weight nine. For each possible
weight on the twelve positions, I used vertices consisting of a
12-bit mask and a syndrome choice, paired with the reflected mask
and the opposite choice. A shared mask or a forbidden exchange gives
a conflict. Repeated insertions, removals and greedy refills found
independent sets. Complementing all twelve bits transfers a selection
of weight $k$ to weight $12-k$.

`ZERO` lists the masks using syndrome 24. Reversing them gives the
masks using 25. The counts in the third column include both choices.

| Active weight | Masks in ZERO | Active masks | Completions per mask |
| ---: | ---: | ---: | ---: |
| 3 | 73 | 146 | 1 |
| 4 | 166 | 332 | 6 |
| 5 | 265 | 530 | 15 |
| 6 | 310 | 620 | 20 |
| 7 | 265 | 530 | 15 |
| 8 | 166 | 332 | 6 |
| 9 | 73 | 146 | 1 |

This gives 32,576 groups. For unused class masks I searched all 32
syndromes, rejecting any insertion that would conflict with a chosen
group or its own mate. The 39 pairs in `EXTRA` each specify a class
mask and syndrome. Each supplies one group and its mate, giving 32,654
groups in all. The certificate records the selections, so reproducing
the heuristic search is unnecessary.

## Lower-bound checks

Let $R$ reverse 18 bits. The verifier checks the letter map over
all four symbols at each position, including GC classification,
complementation, and the mismatch rule. Both planes have exactly 18
binary coordinates, including leading zeros. Complement toggles the
low bit, so reverse complement maps $(g,t)$ to
$(Rg,\mathbf1\oplus Rt)$.

The program partitions every one of the $2^{18}$ low masks by its
key. It verifies strict ordering within every row and the image key
of every mask under the low-plane involution. Since this map is
injective and both rows have size 8,192, its image is the whole mate
row. Each class mask is used once and has weight nine, as does its
reflection. The verifier checks disjointness of the two halves and
that the selected rows are precisely closed under reverse complement.
No mask equals its own reflection since its weight is odd. Keeping
$g<Rg$ picks one group per orbit.

For a pair of words put $u=g\oplus h$ and $v=t\oplus t'$. Distance
is the popcount of the bitwise OR of $u,v$. The program enumerates
all $18\cdot3+\binom{18}2\cdot9=1,431$ nonzero differences of
distance below three. For each $u$ it records all corresponding
$B(v)$. Linearity implies that any violating pair must have its
two keys XOR to one of these values.

* For $u=0$ the forbidden set excludes zero. This checks every
  distinct pair within a group.
* The program checks all 961,080 unordered group pairs at class
  distance two for a forbidden key difference.
* The other 532,164,451 unordered pairs of different groups have
  class distance at least four since the two weights are equal.

Together these checks cover all 35,778,544,307,478,528 unordered
pairs of distinct words in the doubled code. For each representative
whose class distance to its own reflection is below three, the
program also measures its self-distance directly on both planes.
An independent decode recovered the low columns from singleton
masks, checked every low key by XOR, and checked all class exchanges
by testing the four possible low displacements. Grouping the decoded
masks by their XOR with their mates gave minimum self-distance four,
attained by 80,512 representatives.

## Exact upper bound

Suppose 286,621,507 representatives exist. Doubling gives
$m=573{,}243{,}014$ distinct words of weight nine and minimum
distance three. Reverse complement is an isometry and the cross
condition makes the halves disjoint. A larger code contains such
a subset. The following association-scheme LP dual applies to any
such doubled code.

For an ordered pair let $r$ count GC-to-AT changes. There are also
$r$ AT-to-GC changes. Let $u=v=9-r$ be the common GC and AT counts.
Let $j,t$ count letter mismatches within those common GC and AT
positions, respectively. Their distance is $2r+j+t$.

### Positive semidefinite terms

Choose disjoint sets of $a$ GC and $b$ AT positions. On a word
with the wrong classes give the feature value zero. Otherwise
multiply the signs of its chosen letters, assigning opposite signs
within each class. On unused positions choose an ordered sequence
of $\ell$ disjoint ordered pairs $(i,k)$ and multiply the feature
by $g_i-g_k$ for every pair.

Sum products of two words' features over these choices and divide
by $2^\ell$. The total over all ordered word pairs, including the
diagonal, is a nonnegative sum of squares with that normalization.
Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use $(x)_i$ for falling
factorials. The kernel vanishes if $a>u$ or $b>v$. Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The first factors sum the signs on the common classes. A pair of
positions contributes positively between common GC and common AT
positions and negatively between opposite changes. All other pairs
give zero. Both orientations have the same product. Choosing the
negative pairs and assigning distinct positions yields the sum.

### Integer occupancies

Specify exact letters at $a$ GC and $b$ AT positions and classes only
at another $c$ GC and $d$ AT positions, all disjoint. Two words
share the following number of specifications, with impossible
choices counted as zero.

$$
G_{abcd}=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d.
$$

The number $L$ of specifications and total number $Q$ of hits are

$$
L=\binom{18}a\binom{18-a}b\binom{18-a-b}c
\binom{18-a-b-c}d2^{a+b},\qquad
Q=m\binom9a\binom9b\binom{9-a}c\binom{9-b}d.
$$

Summing $G$ over ordered pairs counts the sum of squares of the
occupancies. Write $Q=qL+e$ with $0\le e<L$. For each integer
occupancy $h$, $(h-q)(h-q-1)\ge0$. Summing gives a lower bound of
$(L-e)q^2+e(q+1)^2$ for the sum of squares.

### Dual contradiction

Numerical search suggested an active set. Solving for the weights
over the rationals and clearing denominators gave the integer
multipliers in the program. Each row of `DUAL` fixes $(a,b)$ and
starts at $\ell=0$. The keys of `CELLS` are $(a,b,c,d)$. The verifier
checks the indices and signs and adds each term together with its
version interchanging $j,t$. The latter is valid by interchanging
the two equal-sized classes, preserving the occupancy bound.

Let $P$ be this weighted sum of 201 nonzero positive semidefinite
terms and two occupancy terms, each with its interchange. Its
diagonal value is 45,315,284,023,287,742,464,000. Over all 378
off-diagonal triples satisfying $2r+j+t\ge3$, its maximum is zero.
The total is therefore at most $mP(0,0,0)$. The two weighted
occupancy bounds with their interchanges alone exceed that cap by
9,125,994,699,134,337,024,000. The remaining terms have nonnegative
totals. This contradiction proves the upper endpoint without
numerical tolerances.

## Credits

Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 provide benchmarks and earlier constructions.
I adapted the two-plane dictionary and integer LP checker from #646.
The search builds on the checksum and color methods of #636 and
#625. The active-mask selections, extra groups and dual weights
here are specific to this cell.

Related contributions include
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
[#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421)
and [#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443).

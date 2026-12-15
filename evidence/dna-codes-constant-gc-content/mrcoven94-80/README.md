# 190,447,616 ordinary constant-GC words at (19, 4, 9)

$$
\boxed{190447616\le A_4^{\mathrm{GC}}(19,4,9)\le573413442}
$$

This claims one cell of the first table. Each word has length 19,
exactly nine C or G letters and distance at least four from every
other word. There is no reverse-complement condition. The exact
maximum remains open.

| Benchmark | Ordinary size | Words added | Gain |
| --- | ---: | ---: | ---: |
| Gaborit–King, first table | 94,595,072 | 95,852,544 | 101.33% |
| Twice Aboluion–Smith–Perkins | 47,295,520 | 143,152,096 | 302.68% |
| Twice The Art of DNA Strings, Table XII | 47,295,520 | 143,152,096 | 302.68% |
| Twice [#630](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/630) | 189,505,536 | 942,080 | 0.50% |

The construction uses a parity choice that depends on four positions.
A fixed parity on the last six positions gives at most 46,332 groups
with these labels. Varying the parity gives 46,496 groups of 4,096
words. The upper proof uses the integer dual from #630 on an odd
number of ordinary words.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The first JSON
line contains the parameters, the complete list in dictionary form,
pair counts and the upper proof totals. The last line matches
`claim.json` byte for byte.

```json
{"interval": ["190447616", "573413442"]}
```

The specified offline one-CPU run in `lts-biology-run:ba0c7bb96b07`
with only `run.py` mounted read-only took 4.006 seconds including
startup and emitted 203,246 bytes. A repeat in Python 3.12.16 under
the same limits measured 49,288 KiB peak process RSS with
`resource.getrusage` and gave identical output. Both `-O` and `-OO`
exited 1 with empty stdout. The certificate uses standard-library
integer arithmetic and requires no search tools.

### Reading every word

Each four-byte group stores its 19-bit GC mask in three little-endian
bytes and a one-byte index into 128 rows. Each row stores 4,096
successive low masks as three-byte XOR differences, starting from
zero. The list can be decoded from stdout alone. This example streams
the words in group order.

```python
import base64
import json
import zlib

def decode(result):
    def raw(name):
        return zlib.decompress(base64.b64decode(result["words"][name], validate=True))

    def read24(data, i):
        return int.from_bytes(data[i:i+3], "little")

    data, groups = raw("blocks"), raw("groups")
    assert len(data) == 128*4096*3 and len(groups) == 46496*4
    rows = []
    for start in range(0, len(data), 4096*3):
        row, t = [], 0
        for i in range(start, start+4096*3, 3):
            t ^= read24(data, i)
            row.append(t)
        rows.append(row)
    for i in range(0, len(groups), 4):
        g = read24(groups, i)
        for t in rows[groups[i+3]]:
            yield "".join("ATCG"[2*((g >> j) & 1)+((t >> j) & 1)]
                          for j in range(19))

with open("result.txt") as stream:
    result = json.loads(stream.readline())
for word in decode(result):
    print(word)
```

## Construction

Use the two masks $g,t$ and the ATCG order of the decoder. Position
zero is the least significant bit. For a label array $L$ write $L(x)$
for the XOR of the entries indexed by the set bits of $x$. Use the
following labels, with the last six positions separated.

```text
A   18 40  8 34  50 11 61 49 41  22 47 31 23 | 41  57  47  35  13  62
B  103 94 78 70 121 73 88 83 65 104 82 66 69 | 91 101 102 113 120 124
```

Use every weight-nine mask $g$ satisfying this rule. Let $k$ count
its ones on $F=\{1,3,9,11\}$. Require odd weight on $R=\{13,\ldots,18\}$
when $k$ is one or two, and even weight there otherwise. Include
the entire row of low masks $t$ satisfying $B(t)=A(g)$.

### Why four positions can control the parity

If two class masks agree, a distance below four would give a vanishing
sum of one to three distinct $B_i$. The labels are distinct with
their top bit set, excluding all three cases. Otherwise distance below
four requires exactly two class changes, say $i,j$. The low difference
must have even weight since $A_i\oplus A_j<64$. It is either empty or
a pair touching $i$ or $j$. Thus an obstruction is possible precisely
when one of

$$
A_i\oplus A_j\oplus B_i,\quad A_i\oplus A_j\oplus B_j
$$

is a member of the array $B$. Indeed a hit at the same index allows
the empty difference, and a hit at a different index specifies the
two low flips.

Draw an edge for each such obstruction. For the displayed arrays the
neighbors of the last six positions are as follows. There are no other
edges.

| Position | Neighbors |
| ---: | --- |
| 13 | 5, 8, 12 |
| 14 | 0, 7 |
| 15 | 0, 2, 5, 7, 10, 12 |
| 16 | 2, 4, 6, 7, 10, 12 |
| 17 | 0, 4, 6, 8 |
| 18 | 2, 5, 6 |

Every edge avoids $F$ and crosses into $R$. Exchanging a one and a
zero on an edge keeps $k$ fixed and changes the parity on $R$, so
both masks cannot be present. For fixed bits on $F$, the number of
class masks of parity $p$ on $R$ is

$$
\sum_{j\equiv p\pmod 2}\binom6j\binom9{9-k-j}.
$$

Take the larger count in each row and multiply by the number of
choices on $F$.

| $k$ | Even | Odd | Chosen groups including choices on $F$ |
| ---: | ---: | ---: | ---: |
| 0 | 2,515 | 2,490 | 2,515 |
| 1 | 3,195 | 3,240 | 12,960 |
| 2 | 3,195 | 3,240 | 19,440 |
| 3 | 2,515 | 2,490 | 10,060 |
| 4 | 1,521 | 1,482 | 1,521 |

### Finding the labels

I used simulated annealing on 13 pairs $(x_i,y_i)$ of six-bit labels
with distinct $z_i=x_i\oplus y_i$. I penalized off-diagonal sums
$x_i\oplus y_j$ hitting a diagonal label and a shortage of unused
sums. Once all 13 diagonals avoided those sums, I used six additional
unused labels for the remaining $z_i$. I chose the last six $x_i$
by backtracking so that within this part the off-diagonal sums
also avoided all 19 labels. Then $A_i=x_i$ and $B_i=64+z_i$.
A common XOR on the last six $x_i$ preserves their internal tests
and changes the crossing edges. I searched these translations for
disconnected graphs and chose parity separately by the weights of
the components.

As a check I built the bipartite graph on all 92,378 weight-nine
masks with the forbidden exchanges above. A maximum matching had
45,882 edges, so any selection of entire rows for these fixed
labels has at most 46,496 groups. This restriction concerns only
these labels and this row assignment.

## Verifying all pairs

The program checks that each of the 128 rows has 4,096 strictly
increasing low masks with the correct checksum. For each row, position
and possible high bit, it builds the column of 4,096 letters and
checks alphabet and GC membership. For every emitted group it checks
that the 19 selected columns give weight nine throughout. Group masks
are strictly increasing. Both bits are recoverable from a letter, so
all words are distinct. Both streams are decoded and checked.

For two groups $g,h$, put $u=g\oplus h$. At each fixed starting low
mask $t$, XOR by $t$ maps the ending row bijectively to the whole row
with key $A(u)$, by linearity of $B$. For a low difference $v$ in this
row the distance is the popcount of $u\lor v$. This accounts for
every pair without comparing strings one at a time.

For $u=0$ the verifier tests every nonzero entry of row zero. For
each of the 171 two-bit differences it permutes the bit vector of
present groups by XOR with $u$. Intersecting with the original vector
counts all ordered starts. Whenever this count is positive, the
verifier checks all 4,096 low differences. All other distinct groups
have at least four class changes because the weights agree.

| Class changes | Groups or unordered group pairs | Word pairs per entry |
| --- | ---: | ---: |
| Zero | 46,496 | $\binom{4096}{2}$ |
| Two | 1,072,158 | $4096^2$ |
| Four or more | 1,079,843,602 | $4096^2$ |

The sum is $\binom{190447616}{2}=18,135,147,124,817,920$.
Exactly 43,641,364,480 pairs attain distance four. To include
four-bit class differences in this count, the verifier tests all
16 submasks as possible low differences. It splits the four bits
into two pairs and intersects the corresponding permuted vectors.
Translating both vectors by the first pair shows this counts exactly
the required starts. Each low difference gives 4,096 ordered pairs
per start. Finally divide by two.

A separate audit decoded the Docker output and checked all
190,447,616 words. I computed the XOR autocorrelation of the class
indicator by a Walsh transform and scanned the decoded row for every
occurring difference. This recovered the pair total and minimum
count, with zero pairs at distances one through three. I also
tested all 128 possible row keys at each weight-nine mask against
the existing groups, excluding keys by differences of weight zero
through three. None survived, so no single word can be added with
this code fixed.

## Upper certificate for any ordinary code

Suppose at least $m=573413443$ words exist. Keep exactly $m$ of
them. For an ordered pair, let $r$ be the number of changes from GC
to AT. There are also $r$ changes in the opposite direction. Write
$u=9-r$ and $v=10-r$. Let $j$ and $t$ count mismatches among the $u$
shared GC positions and the $v$ shared AT positions respectively.
The distance is $2r+j+t$. All kernel totals below include diagonal
pairs.

### Positive semidefinite kernels

Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(s)_i$ be the
falling factorial. When $a\le u$ and $b\le v$ use the kernel

$$
P_{ab\ell}=K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Otherwise the kernel is zero. To see its Gram representation, select
disjoint sets of $a$ GC and $b$ AT positions. The feature is zero
unless the word has the indicated classes. When it does, take the
product of $(-1)$ raised to each selected low bit. On unused
coordinates take an ordered list of $\ell$ oriented pairs with
distinct endpoints. Multiply the feature by $g_s-g_h$ for each
pair $(s,h)$, using the word's GC indicators.

Sum products of the two words' features over all selections and
lists, then divide by $2^\ell$ for the orientations. Signed choices
on the shared positions give the two $K$ factors. Each contrast
pair must connect either a shared GC to a shared AT position
(positive) or two opposite class changes (negative). Choosing which
$i$ pairs are negative and assigning distinct endpoints gives the
displayed sum. Thus the kernel is positive semidefinite and its total
is a sum of squares scaled by $2^{-\ell}$.

### Occupancy inequalities

A pattern prescribes letters at $a$ GC and $b$ AT positions, then
classes only at $c$ more GC and $d$ more AT positions, all disjoint.
The shared pattern count is

$$
H_{abcd}=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d
$$

with value zero when $a>u$ or $b>v$. There are

$$
L=\binom{19}a\binom{19-a}b\binom{19-a-b}c
\binom{19-a-b-c}d 2^{a+b},\qquad
Q=m\binom9a\binom{10}b\binom{9-a}c\binom{10-b}d
$$

patterns and total hits respectively. The kernel total is the sum
of squared occupancies. Write $Q=qL+e$ with $0\le e<L$. Since each
integer occupancy $h$ satisfies $(h-q)(h-q-1)\ge0$, the total is at
least $(L-e)q^2+e(q+1)^2$.

### Exact contradiction

Use the weights of #630. For key $(a,b)$, `DUAL` lists scores
starting at $\ell=0$. The two keys in `CELLS` are $(1,7,0,3)$ and
$(6,5,1,0)$. For each kernel $G$ with nonzero stored score $s$,
use multiplier $1316818944000s/G(0,0,0)$. The program checks all
index ranges, positivity and exact divisions. Call the weighted
sum of 413 Gram kernels and two occupancy kernels $F$, and the
weighted sum of the two occupancy lower bounds $T$.

The diagonal and the maximum over all 427 triples satisfying
$0\le r\le9$, $0\le j\le9-r$, $0\le t\le10-r$ and $2r+j+t\ge4$
are

$$
F_0=75508168344886705573289102171738112000,\qquad
F_*=17999962840363714041013862400.
$$

The total of $F$ must be at least $T$ and at most
$mF_0+m(m-1)F_*$. Integer evaluation gives

$$
T-mF_0-m(m-1)F_*=69961497517791474100776867070675353600>0.
$$

This excludes $m$, proving the stated upper bound. An independent
calculation multiplied sign polynomials, recursed on the first
contrast pair and counted patterns by choosing class sets before
exact-letter subsets. It reproduced the same gap.

## Comparison across the seven distances

I ranked the trials by percentage improvement over the largest
published comparison in each row and required strict improvement
over twice any matching open RC claim. An RC code and its mates
form an ordinary code of twice the size since reflection with
complementation preserves GC count and distances, and the RC
constraint separates the halves. I kept the tabulated comparisons
even where a source maximizes over several weights.

| Distance | First table | Twice ASP | Twice survey GC,RC | Twice open RC | Trial size |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 94,595,072 | 47,295,520 | 47,295,520 | 189,505,536 (#630) | 190,447,616 |
| 5 | 22,404,096 | 2,955,592 | 1,477,544 | 19,397,632 (#619) | 23,648,768 |
| 6 | 5,922,048 | 1,477,544 | 1,477,544 | 4,708,832 (#640) | 5,912,192 |
| 7 | 370,128 | 184,504 | 184,504 | 300,650 (#674) | 369,512 |
| 8 | 92,378 | 23,084 | 23,084 | 72,644 (#609) | 92,784 |
| 11 | 615 | 570 | 570 | none | 582 |
| 13 | 83 | 78 | 78 | none | 72 |

For five through eight I used the four corresponding scaled
parents of #619, #640, #674 and #609 without imposing RC. Their
binary dimensions are 26, 24, 20 and 18. Projection to the high
bits gave ranks 18, 18, 18 and 16. I counted weight-nine masks
in every coset of each projected space and multiplied by the
kernel size. For eleven and thirteen I repeated the trials of
#762 using the two translates of #746 and the two seed families
of #751 respectively, checking the distances directly. Four gives
the largest gain found. This comparison does not establish a
maximum over all constructions. Only distance four is submitted.

### Sources and overlap

The [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
includes [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I checked [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
against the second King table. It gives 137 ties and 33 increases,
with no missing entries or decreases. In row 19 the increases are
at distances five through eight.

In The Art of DNA Strings by Limbachiya, Rao and Gupta,
[Table XI](https://arxiv.org/pdf/1607.00266#page=10) classifies
bounds without giving numerical ordinary entries.
[Table XII](https://arxiv.org/pdf/1607.00266#page=12) and
[Table XIII](https://arxiv.org/pdf/1607.00266#page=13) give GC,RC
entries. I used their printed values, including the difference
from ASP at distance five.

I checked all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, length, alphabet, weight, distinctness and distances,
including mates in the 22 RC entries. Lengths run from 7 to 16.

On December 14, 2026 I checked the changed paths for all 680
[open Biology pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #766 and reviewed the 88 matching submission READMEs.
None claimed one of the seven ordinary cells. The matching RC
entries are recorded above.

## Credits

The checksum search and dictionary representation build on
[#760 (mrcoven94-74)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/760)
and #659. I adapted the integer dual from
[#630 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/630).
I used [#762 (mrcoven94-75)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/762)
at $A_4^{\mathrm{GC}}(19,9,9)$ and #753 (mrcoven94-69) for
comparison methods, search trials and verification. Related work
includes #766 (mrcoven94-79), #765 (mrcoven94-78), #764 (mrcoven94-77),
#763 (mrcoven94-76), #759 (mrcoven94-73), #758 (mrcoven94-72),
#756 (mrcoven94-71), #754 (mrcoven94-70),
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
#734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52), #728 (mrcoven94-51),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45),
#718 (mrcoven94-44),
#717 (mrcoven94-43), #716 (mrcoven94-42), #715 (mrcoven94-41),
#714 (mrcoven94-40), #713 (mrcoven94-39), #712 (mrcoven94-38),
#707 (mrcoven94-37), #705 (mrcoven94-36), #704 (mrcoven94-35),
#702 (mrcoven94-34), #701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #680 (mrcoven94-30), #677 (mrcoven94-29),
#675 (mrcoven94-28), #674 (mrcoven94-27), #672 (mrcoven94-26),
#668 (mrcoven94-25), #667 (mrcoven94-24), #664 (mrcoven94-23),
#662 (mrcoven94-22), #659 (mrcoven94-21), #656 (mrcoven94-20),
#652 (mrcoven94-19), #650 (mrcoven94-18), #647 (mrcoven94-17),
#646 (mrcoven94-16), #640 (mrcoven94-15), #636 (mrcoven94-14),
#630 (mrcoven94-13), #625 (mrcoven94-12), #619 (mrcoven94-11),
#614 (mrcoven94-10), #609 (mrcoven94-9), #598 (mrcoven94-8),
#595 (mrcoven94-7), #583 (mrcoven94-6), #581 (mrcoven94-5),
#579 (mrcoven94-4), #567 (mrcoven94-3), #475 (mrcoven94-2),
#421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).

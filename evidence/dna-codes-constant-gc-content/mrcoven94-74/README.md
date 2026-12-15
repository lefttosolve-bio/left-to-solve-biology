# 50,372,608 ordinary constant-GC words at length 18 and distance four

$$
\boxed{50{,}372{,}608\le A_4^{\mathrm{GC}}(18,4,9)\le166{,}189{,}220}
$$

This submission claims one cell of the first table. Every word has
exactly nine C or G letters. The minimum Hamming distance is four.
There is no reverse-complement condition. The maximum remains open.

| Benchmark | Ordinary comparison | Words added | Gain |
| --- | ---: | ---: | ---: |
| First Gaborit–King table | 26,357,760 | 24,014,848 | 91.11% |
| Twice Aboluion–Smith–Perkins | 22,532,224 | 27,840,384 | 123.56% |
| Twice The Art of DNA Strings, Table XII | 22,464,576 | 27,908,032 | 124.23% |
| Twice [#659](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/659) | 50,012,160 | 360,448 | 0.72% |

The key change from #659 is a split into 14 and 4 positions.
Moving the parity check from six positions to four admits 176 more
class masks, each with 2,048 words. This requires new checksum
columns that work for all 91 pairs in the larger part. I found
them by searching for 14 binary triples with four unused sums.
The upper proof evaluates the #659 dual on an odd number of ordinary
words, one below its excluded even size.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The first JSON
line includes the parameters, pair counts, upper proof totals and
the entire list in dictionary form. The last line matches `claim.json`.
All certificate calculations use standard-library integers.

A prescribed offline run in `lts-biology-run:ba0c7bb96b07` with one CPU
and only `run.py` mounted read-only took 9.890 seconds including startup.
It emitted 111,915 bytes. A repeat using Python 3.12.16 and
`resource.getrusage` measured 36,928 KiB peak process RSS. Both outputs
matched the local run byte for byte. Both `-O` and `-OO` exited 1
with empty stdout. A final repeat of the prescribed command took
9.487 seconds. The accompanying memory check measured 37,060 KiB
peak RSS and the output was unchanged.

### Reading every word

The list stores each low-mask row once. Each group gives a class
mask followed by a one-byte row index. Each row stores successive
XOR differences from a starting value of zero. All masks occupy
three little-endian bytes. The following decoder needs only stdout.
It streams the words in group order without the construction or any
search.

```python
import base64
import json
import zlib

def decode(record):
    def raw(name):
        return zlib.decompress(base64.b64decode(record["words"][name], validate=True))

    def read24(data, i):
        return int.from_bytes(data[i:i+3], "little")

    data, groups = raw("blocks"), raw("groups")
    assert len(data) == 128*2048*3 and len(groups) == 24596*4
    rows = []
    for start in range(0, len(data), 2048*3):
        t = 0
        row = []
        for i in range(start, start+2048*3, 3):
            t ^= read24(data, i)
            row.append(t)
        rows.append(row)
    for i in range(0, len(groups), 4):
        g = read24(groups, i)
        for t in rows[groups[i+3]]:
            yield "".join("ATCG"[2*((g >> j) & 1)+((t >> j) & 1)]
                          for j in range(18))

with open("result.txt") as stream:
    for word in decode(json.loads(stream.readline())):
        print(word)
```

## Construction

Represent a word by two 18-bit masks $g,t$. At position $i$,
starting at bit zero, use digit $2g_i+t_i$ in alphabet ATCG.
For an array $A$, let $A(g)$ denote the XOR of its entries selected
by $g$. The code consists of all pairs satisfying

$$
|g|=9,\qquad \sum_{i=14}^{17}g_i\equiv0\pmod2,\qquad A(g)=B(t).
$$

The arrays appear here in coordinate order, with the split marked.

```text
A    16 26  1  19 48  20 63  9 38   0 22 58  24  49 |  0  3   4  16
B    64 65 93 115 73 104 66 87 83 119 98 84 114 123 | 86 88 113 127
```

The program tests odd parity in the first part, equivalent to even
parity in the second. The three possible weights in the last four
positions give

$$
\binom{14}{9}+6\binom{14}{7}+\binom{14}{5}
=2002+20592+2002=24596.
$$

The checker partitions all $2^{18}$ low masks by $B(t)$ and finds
128 rows of 2,048 distinct masks each. In every selected block it
checks the 18 letter columns across all 2,048 words, including
their alphabets and class membership. Distinct class masks separate
groups. The strictly increasing low masks distinguish all entries
within each group because the two bits can be recovered from each
letter. Both packed streams are decoded and checked before output.

### Finding the columns

Write $x_i=A_i$, $z_i=B_i-64$, $y_i=x_i\oplus z_i$. For each part
we want $x_i\oplus y_j$ to avoid the entire set of 18 labels $z_k$
whenever $i\ne j$ within that part. On the first 14 positions I
varied pairs $(x_i,y_i)$ of six-bit numbers with distinct diagonal
sums $z_i$. I penalized off-diagonal sums hitting those 14 labels
and a shortage of unused labels. The final off-diagonal sums miss
the 14 diagonal labels and also 22, 24, 49 and 63. Those four
numbers became the last four $z_i$. I then assigned the last four
$x_i$ by backtracking, testing the avoidance condition within that
part. The unsuccessful searches for splits with larger first parts
give no impossibility result.

To see why this works, consider a difference $(u,v)$ between two
words. Its distance is the popcount of the bitwise OR of $u$ and
$v$. With $u=0$, no nonempty sum of up to three distinct $B_i$
vanishes, since they are distinct with the top bit set. Otherwise
a distance below four requires exactly two class changes $i,j$ in
the same part. The checksum requires $A_i\oplus A_j=B(v)$, so $v$
has even weight. Within a support of size at most three, $v$ must
be empty or have two positions with at least one in $\{i,j\}$.
If empty then $x_i\oplus y_j=z_j$. If $v$ uses $j,k$ then
$x_i\oplus y_j=z_k$, and the other case exchanges $i,j$.
All contradict avoidance.

### Pair audit

The verifier also checks distance independently of this argument.
It enumerates each nonzero difference of weight below four by its
support and the three possible nonzero digit differences. For each
class change $u$ it records every forbidden low-key XOR $B(v)$.
It checks zero is absent for $u=0$, then tests every pair of groups
at class distance two against the corresponding set. Distinct
weight-nine masks have positive even distance, so all remaining
group pairs are separated by their class bits alone.

| Type | Blocks or unordered block pairs | Word pairs per entry |
| --- | ---: | ---: |
| Same block | 24,596 | $\binom{2048}{2}$ |
| Two class changes | 635,778 | $2048^2$ |
| At least four class changes | 301,833,532 | $2048^2$ |

The sum is $\binom{50372608}{2}=1{,}268{,}699{,}793{,}174{,}528$.
For weight-four differences the verifier counts all starts as well.
If $u$ changes $a,b$ positions in the two parts, $a,b$ must both
be even. Among changed positions the initial mask must have exactly
$(a+b)/2$ ones to retain weight nine. The function `starts` chooses
those ones and the remaining ones by binomial coefficients, enforcing
the parity in the first part. Each permitted mask gives 2,048 starts
when $A(u)=B(v)$. Dividing by two gives 10,883,248,128 unordered
pairs at distance four.

A separate audit decoded the Docker output, checked every word and
computed the class-mask XOR autocorrelation by a Walsh transform.
For each difference $u$ it scanned the entire decoded low row at
$A(u)$, weighting each distance by the ordered class-pair count
times 2,048. This reproduced both counts above and zero pairs
at distances one through three. I also tested all 48,620 weight-nine
masks against all 128 candidate low keys. For each neighboring code
block at class distance zero or two, I eliminated keys realized by
differences of weight zero through three. Every key was eliminated.
Thus no single word can be added with the code fixed. This does
not prove optimality.

## Upper certificate for an arbitrary ordinary code

Suppose a code has at least $m=166{,}189{,}221$ words. Keep exactly
$m$. All sums below use ordered pairs including the diagonal. For a
pair let $r$ be the number of GC-to-AT changes. There are also $r$
AT-to-GC changes. Put $u=9-r$. Among the $u$ common GC and $u$
common AT positions let $j,t$ count respective letter mismatches.
The distance is $2r+j+t$.

### Association-scheme kernels

Let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and write $(x)_k$ for a
falling factorial. For $u\ge\max(a,b)$ define

$$
P_{ab\ell}=K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Set it to zero otherwise. This is a positive semidefinite kernel.
Choose disjoint sets of $a$ GC and $b$ AT positions. The feature
is zero on a word that fails a specified class. Otherwise multiply
the signs of its low bits on those positions, with sign $(-1)^v$
for bit $v$. On unused positions choose an ordered list of $\ell$
ordered pairs of distinct endpoints with no repetitions. Multiply
the feature by the product of $g_p-g_q$ over these pairs $(p,q)$.

Sum the feature outer products over all choices and divide by
$2^\ell$. The two sign sums give the two $K$ factors. In a product
of two features each contrast contributes positively for common GC
paired with common AT, negatively for opposite changes, and zero
otherwise. Choose the $i$ negative contrasts and assign distinct
endpoints to obtain the factorials. Each contrast has two equivalent
orientations. This proves the formula and hence nonnegativity of its
total, a normalized sum of squares.

### Integer occupancies

Specify exact letters on $a$ GC and $b$ AT positions, and just
classes on $c$ further GC and $d$ further AT positions, all disjoint.
Here $d$ is a local index. The number of shared specifications is

$$
Q_{abcd}=\binom{u-j}a\binom{u-t}b\binom{u-a}c\binom{u-b}d,
$$

with impossible choices contributing zero. The number of bins
and the number of hits are

$$
L=\binom{18}a\binom{18-a}b\binom{18-a-b}c
\binom{18-a-b-c}d2^{a+b},\qquad
H=m\binom9a\binom9b\binom{9-a}c\binom{9-b}d.
$$

Put $H=qL+e$ with $0\le e<L$. The total of $Q$ is the sum of squared
occupancies. Summing $(h-q)(h-q-1)\ge0$ over the integer bin sizes $h$
bounds this total below by $(L-e)q^2+e(q+1)^2$.

| Index | Bins | Hits | $q$ | $e$ |
| --- | ---: | ---: | ---: | ---: |
| (7,1,0,8) | 4,032,737,280 | 53,845,307,604 | 13 | 1,419,722,964 |
| (7,5,0,0) | 60,222,210,048 | 753,834,306,456 | 12 | 31,167,785,880 |

### Integer dual evaluation

I used the multipliers from #659. In `DUAL` each row fixes $(a,b)$
and lists coefficients starting at $\ell=0$. The two `CELLS` entries
multiply $Q$. Each term is added with its interchange $j\leftrightarrow t$,
which has the same lower bound by class symmetry. The checker tests
all indices and signs, then evaluates the resulting score on the
diagonal and all 372 possible triples with $2r+j+t\ge4$.

The 199 nonzero PSD terms and two occupancy terms give diagonal
$D_0=2091864440156632438413312000$ and off-diagonal maximum
$P_*=1602654906488832000$. The occupancy terms alone force the total
to be at least $391908820343026155535025307648000000$. Subtracting
$mD_0+m(m-1)P_*$ leaves

$$
1896467072797956100958208000>0.
$$

This contradiction establishes the upper endpoint. A separate
evaluation expanded the sign polynomials by multiplication, recursed
on the first contrast and used the equivalent occupancy bound
$(2q+1)H-q(q+1)L$. It gave the same gap. The proof uses no
symmetry of the constructed list and no reverse-complement assumption.

## Comparison across the seven eligible distances

I ranked the certified lower bounds I found by percentage gain over
the largest published comparison $B$ for each distance. I also
required a strict improvement over twice every corresponding open RC
claim. The last column is the minimum size that would beat both that
open comparison and the selected ratio $50372608/26357760=86/45$.
The rows other than distance four are comparisons only.

| Distance | First table | Twice ASP | Twice survey RC | Twice open RC | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 26,357,760 | 22,532,224 | 22,464,576 | 50,012,160 (#659) | 50,372,609 |
| 5 | 5,601,024 | 1,399,248 | 1,399,248 | 4,292,096 (#646) | 10,704,180 |
| 6 | 1,400,704 | 1,399,248 | 1,477,544 | 1,562,880 (#675) | 2,823,751 |
| 7 | 97,520 | 87,264 | 87,264 | 114,276 (#672) | 186,372 |
| 8 | 87,516 | 21,816 | 87,264 | 51,480 (#598) | 167,253 |
| 9 | 5,508 | 5,382 | 5,382 | 6,400 (#704) | 10,527 |
| 12 | 180 | 98 | 98 | 144 (#583) | 345 |

An RC code and its reverse complements are disjoint by the RC
distance condition, including the condition on each word with its own
mate. Their union has twice the size and preserves weight and minimum
distance. Where a table optimizes over weights, I use the reported
number as a conservative benchmark.

I read row 18 of the first [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
It includes [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with King's RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties, 33 increases, zero decreases and no missing
cells. The length-18 increases end at distance nine. I kept the
separate numbers from [The Art of DNA Strings, Tables XI, XII and XIII](https://arxiv.org/pdf/1607.00266#page=10)
by Limbachiya, Rao and Gupta. Table XI classifies bounds, including
ordinary GC, without numerical entries. Tables XII and XIII give GC
with RC. I doubled their printed numbers even where they differ from ASP.

I checked sizes, uniqueness, lengths, alphabets and GC weights of
all 36,696 words in the 39 records of
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The lengths range from seven to sixteen. On December 14, 2026 I
checked changed paths for 671 [open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #756 and reviewed the 80 matching submission summaries.
The credits below plus #60, #98, #302, #371, #396, #455 and #480
account for all matches. None claims an eligible ordinary cell.

### Scope of the search

At distance twelve I reproduced the 256-word affine-plane trial
from #751. The 32,640 pairs split into 19,968 at distance twelve
and 12,672 at sixteen. The gain over 180 is 42.22%.
For the distance-nine parent in #704 I reproduced the search in
#751 over GC projections with fixed total parity. Matching XOR sums
of two halves of nine columns gave 23,268 assignments and 409,920
offset classes. The largest slice had 6,400 words.

I also screened the family of single quaternary linear codes and
their translates with arbitrary coordinate-wise letter permutations.
The parent itself must have the target minimum distance. The
following ceilings are for this family only. Other constructions
could change the ranking.

| Distance | Largest dimension considered | Upper limit on weight-nine slice |
| ---: | ---: | ---: |
| 5 | 12 | 7,614,464 |
| 6 | 11 | 2,123,264 |
| 7 | 9 | 155,584 |
| 8 | 9 | 155,584 |
| 9 | 7 | 10,494 |
| 12 | 4 | 256 |

The dimension limits follow from Grassl's length-18 quaternary
entries at dimensions [13](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=13),
[12](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=12),
[10](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=10),
[8](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=8)
and [5](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=5).
Smaller dimensions than the ones in the table satisfy the displayed
limits by size alone. For distance twelve the same is true at
dimension four.

Here are details of the screen, extending the character argument
in #659. Any two-letter subset is an affine binary line. Scale
each coordinate so that the GC bit is the high bit up to a flip.
For dimension $k$ let $H$ be the binary high projection before
translation, $U=H^\perp$, $r=\dim U$. The low-only binary subcode
has dimension $2k-18+r$ and sits inside $H$ by field multiplication.
Thus when the all-ones vector belongs to $U$ the low-only code
is even.

The binary dimension limits for distances 5, 6, 7, 8, 9 are
10, 9, 7, 6, 3 respectively. For five use disjoint radius-two
balls. For nine use the binary Griesmer bound, since
$9+5+3+2=19$. For six, seven and eight the first excluded
dimensions 10, 8 and 7 would force exact distances by Griesmer.
Deleting the support of a minimum word loses one dimension and
leaves distance at least half the original rounded up, by comparing
each lift with its sum with that word. Iteration gives Griesmer.
The residual parameters would be $(12,9,3),(11,7,4),(10,6,4)$.
Puncture once in the last two cases. Disjoint radius-one balls
exceed the ambient size in all three cases.

For a nonempty slice choose a weight-nine offset $s$ in it.
By character orthogonality its size equals

$$
4^k\frac{48620}{2^{18}}
\sum_{v\in U}(-1)^{v\cdot s}
\frac{[z^{|v|}](1-z^2)^9}{\binom{18}{|v|}}.
$$

Indeed the projection is uniform on $s+H$, and the character
average on the weight-nine layer equals the average over supports
of size $|v|$ against a fixed weight-nine mask. The summand is
unchanged by complementing $v$. It is one at zero and all ones.
At weight two it is $-(-1)^{v\cdot s}/17$. Outside weights
0, 2, 16, 18 its magnitude is at most $1/85$.

In the span of $U$ and all ones the weight-two vectors form the
edges of disjoint cliques. The sum of their signs with the minus
included on a clique of size $q$ is at most $\lfloor q/2\rfloor$,
by splitting vertices by their bits in $s$. This is at most the
$q-1$ independent edges in its span. The combined edge span has
dimension at most seven since eight generators cover at most 16
positions and cannot span all ones. More precisely, let $p=2$ if
all ones belongs to $U$ and $p=1$ otherwise. The edge dimension
is at most $h=r+1-p$, because the enlarged space has dimension
$h+1\le8$ and its edge span misses all ones. Each edge has $p$
representatives counting complements in $U$. Bounding the remaining
terms gives the following ceiling on the sum.

$$
p+ph/17+(2^r-p-ph)/85.
$$

For distances five and six use $r\le4,5$ respectively. For seven
and eight use $r\le7$ when $p=1$ and $r\le6$ when $p=2$, by evenness.
For nine use $r\le7$. Only $r=7,p=2$ at distance nine needs another
step.

In that case no two projected columns coincide. Otherwise the
two scaled field columns agree on the full code by field linearity.
Shortening on them would yield a length-16 subcode of dimension at
least six and distance nine, excluded by
[Grassl's dimension-six entry](https://www.codetables.de/BKLC/BKLC.php?q=4&n=16&k=6).
Thus there are no edges. Among the 63 nonzero complement classes
in $U$, at least two lack a weight-four representative. Otherwise
remove the single exceptional class if present and select at least
31 weight-four representatives with no two differing by the
exceptional class, by taking one from each pair under addition of
that class. Every two then differ in exactly four positions, since
their difference has weight at most eight and represents a class
of weights four and fourteen. Together with zero this contradicts
the limit of 19 equidistant points in real dimension 18, obtained by
translating one to zero and taking the positive definite Gram matrix
of the remaining points. The exceptional terms have magnitude at
most $1/221$. Hence the sum is at most $2+122/85+4/221$,
giving 10,494 words as claimed.

## Credits

The block dictionary, short-difference checks and the integer dual
multipliers come from #659 (mrcoven94-21), building on #630 and
#656. I changed the partition and checksum arrays, checked the
ordinary list directly, counted minimum pairs and reevaluated the
dual at the ordinary excluded size. The search comparisons also
draw on #704, #746 and #751.

#759 (mrcoven94-73), #758 (mrcoven94-72), #756 (mrcoven94-71), #754 (mrcoven94-70), #753 (mrcoven94-69),
#751 (mrcoven94-68, ordinary $A_4^{\mathrm{GC}}(18,13,9)$),
#750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65),
#746 (mrcoven94-64, ordinary $A_4^{\mathrm{GC}}(18,11,9)$),
#745 (mrcoven94-63, RC at $(12,3,6)$),
#744 (mrcoven94-62), #742 (mrcoven94-61), #741 (mrcoven94-60),
#740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
#734 (mrcoven94-56), #733 (mrcoven94-55), #732 (mrcoven94-54),
#731 (mrcoven94-53), #729 (mrcoven94-52), #728 (mrcoven94-51),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45),
#718 (mrcoven94-44), #717 (mrcoven94-43), #716 (mrcoven94-42),
#715 (mrcoven94-41), #714 (mrcoven94-40), #713 (mrcoven94-39),
#712 (mrcoven94-38), #707 (mrcoven94-37), #705 (mrcoven94-36),
#704 (mrcoven94-35), #702 (mrcoven94-34), #701 (mrcoven94-33),
#686 (mrcoven94-32), #681 (mrcoven94-31), #680 (mrcoven94-30),
#677 (mrcoven94-29), #675 (mrcoven94-28), #674 (mrcoven94-27),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #650 (mrcoven94-18),
#647 (mrcoven94-17), #646 (mrcoven94-16), #640 (mrcoven94-15),
#636 (mrcoven94-14), #630 (mrcoven94-13), #625 (mrcoven94-12),
#619 (mrcoven94-11), #614 (mrcoven94-10), #609 (mrcoven94-9),
#598 (mrcoven94-8), #595 (mrcoven94-7), #583 (mrcoven94-6),
#581 (mrcoven94-5), #579 (mrcoven94-4), #567 (mrcoven94-3),
#552 (marko-vasic-1), #475 (mrcoven94-2), #443 (Nyovelt-1),
#421 (mrcoven94-1).

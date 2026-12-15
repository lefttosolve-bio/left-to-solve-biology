# 97,240 ordinary constant-GC words at (18, 8, 9)

$$
\boxed{97{,}240 \le A_4^{\mathrm{GC}}(18,8,9) \le 446{,}831}
$$

This claims one entry in the first table. Each word has length 18,
exactly nine letters in C or G, and Hamming distance at least eight
from every other word. There is no reverse-complement requirement.
The exact maximum remains open.

| Comparison | Ordinary size | Added words | Gain |
| --- | ---: | ---: | ---: |
| Gaborit–King (2010), first table | 87,516 | 9,724 | 11.11% |
| Twice Aboluion–Smith–Perkins (2012), Table 8 | 21,816 | 75,424 | 345.73% |
| Twice The Art of DNA Strings, Table XII | 87,264 | 9,976 | 11.43% |
| Twice [#598](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598) | 51,480 | 45,760 | 88.89% |

The construction gives **two words for each of the 48,620 possible GC
masks**. They use opposite letters within each class at all 18 positions.
No single word can be inserted, and no independent relabeling of this
parent's coordinates gives a larger weight-nine slice. The upper bound
applies to every ordinary code, including nonlinear constructions.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The verifier uses
standard-library integers and needs no input, solver, network or data
files. The first JSON line contains the parameters, all words, the
unordered pair counts indexed by distance, the coverage count and the
dual totals. The last line matches `claim.json` byte for byte.

```json
{"interval": ["97240", "446831"]}
```

Each of the 18 strings in `words` encodes one column of the ASCII
word list. To decode the list from stdout alone, use

```python
import base64
import json
import zlib

with open("result.txt") as f:
    data, claim = map(json.loads, f)
columns = [zlib.decompress(base64.b64decode(x, validate=True))
           for x in data["words"]]
assert len(columns) == 18 and all(len(c) == 97240 for c in columns)
for row in zip(*columns, strict=True):
    print(bytes(row).decode("ascii"))
```

The prescribed offline Docker command in `lts-biology-run:ba0c7bb96b07`
took 6.424 seconds including startup and wrote 322,878 stdout bytes.
Only `run.py` was mounted, read-only, with one CPU. An instrumented
repeat under the same limits took 5.618 seconds on Python 3.12.16
and measured 41,876 KiB peak process RSS via `resource.getrusage`.
A second pass took 7.014 seconds, with 41,892 KiB peak RSS on its
instrumented repeat. All four outputs matched the local verifier. Both `-O` and `-OO`
exited 1 with empty stdout.

## Choosing the cell

I compared ordinary length-18, weight-nine codes at the four distances
below. A valid RC code doubles to an ordinary code by adjoining its
reverse complements. The cross comparisons, including self-comparisons,
ensure separation and disjointness. Reverse complementation preserves
Hamming distance and GC content.

| Distance | First GK | Twice ASP | Twice survey | Twice open RC | Best trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 5,601,024 | 1,399,248 | 1,399,248 | 4,292,096 (#646) | 6,223,360 |
| 6 | 1,400,704 | 1,399,248 | 1,477,544 | 1,562,880 (#675) | 1,562,880 |
| 8 | 87,516 | 21,816 | 87,264 | 51,480 (#598) | 97,240 |
| 9 | 5,508 | 5,382 | 5,382 | 6,400 (#704) | 6,400 |

I ranked trials by size divided by the largest comparison in their
row. Five and eight tied at exactly $10/9$. Eight gave the larger
gain over the doubled open RC result, 88.89% versus 45.00% (rounded).
Six and nine only tied their strongest comparisons. This is a ranking
of the trials, with no claim that the best possible gain is known.

For reproducibility, the other trials used Grassl's length-18 parents
of dimension [12](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=12),
[11](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=11) and
[7](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=7).
For dimension 12 take the twelve consecutive shifts of the generator
in ascending powers. For dimension 11 shorten the listed systematic
length-20 matrix at its first two positions. For dimension 7 take
the listed rows directly. I checked the nonzero differences of each
parent and searched the three binary class forms per coordinate,
requiring even class parity before translation. The following masks
use the convention in the next section. I counted weight-nine masks
in the largest translate of the projected space and multiplied by
the kernel size.

| Distance | $p$ | $q$ | Masks | Lifts per mask |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 32471 | 241144 | 48,620 | 128 |
| 6 | 113051 | 229238 | 24,420 | 64 |
| 9 | 191347 | 70812 | 1,600 | 4 |

I also tried binary check columns for distance five following #763.
The trials did not improve the tie. No other trial enters this claim.

The [June 2010 Gaborit–King first table](https://rambutan.umassmed.edu/king/dnacodes.html)
marks distances five, six and eight as linear constructions from
[Gaborit and King](https://doi.org/10.1016/j.tcs.2004.11.004) and
nine as [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's numerical transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
against the second King table. It lists all four entries. I kept the
reported values even where a choice of weight was allowed.
In [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10),
Table XI classifies bounds, Table XII covers GC with RC through
distance nine and Table XIII starts at ten. The printed Table XII
values 738,772 and 43,632 at six and eight are larger than in the
ASP transcription, so I compared against both.

I checked all 39 records of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, uniqueness, length, alphabet and GC count. Their 36,696
words have lengths seven through sixteen. On December 14, 2026 I
checked the changed paths of 695 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #782 and inspected the 99 matching submission summaries.
None claimed any of the four ordinary cells.

## Construction

Use the MacWilliams, Odlyzko, Sloane and Ward quaternary code
from [Grassl's table](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=9),
also used by #598 and #777. The nine generator rows are in `ROWS`.
Read digits 0, 1, 2, 3 as $0,1,u,u+1$ with $u^2=u+1$.
Each row has low and high binary planes $(x,y)$, with bit zero
first. Multiplication by $u$ gives $(y,x\oplus y)$. Take both
versions of every row, forming 18 binary generators.

Write $F=2^{18}-1$, $p=7421$, $q=254746$. On each generator set

$$
g=(x\mathbin{\&}p)\oplus(y\mathbin{\&}q),\qquad
t=(y\mathbin{\&}p)\mathbin{\vert}(x\mathbin{\&}(F\oplus p)).
$$

Since $p\lor q=F$, each coordinate map is invertible. Where $p_i=1$
the second bit recovers $y_i$. Elsewhere the two outputs are $y_i,x_i$.
Take all binary sums, using XOR. The verifier checks that each of the
262,143 nonempty sums has at least eight positions with a nonzero bit
pair. In particular the span $P$ has dimension 18 and minimum distance
at least eight.

The class masks $g$ are even and there are $2^{17}$ different masks,
so each even mask occurs twice. The two lifts differ by $(0,F)$.
Replace $g$ by $g\oplus1$ and keep the masks of weight nine. Read
the two bits at position $i$ as the zero-based index $2g_i+t_i$
in ATCG, using the translated mask. Flipping the same class bit in
every word preserves distance. This gives $2\binom{18}9=97240$ words.

## Every pair of output words

The verifier decompresses all 18 columns, checks the length, alphabet,
GC count and uniqueness of every literal word, then decodes each word
back to its selected parent element in order.

Fix a parent difference $(h,x)$, with $r=|h|$ even. XOR by this
difference gives the unique second lift for each first lift. The
second mask has weight nine exactly when the first mask has $r/2$
ones on the support of $h$. The number of ordered pairs at this
difference is therefore

$$
2\binom r{r/2}\binom{18-r}{9-r/2}.
$$

Their distance is $|h\lor x|$. The verifier visits every difference,
checks its distance and multiplicity, counts exactly $97240^2$ ordered
pairs, removes the diagonal and checks evenness before halving.

| Distance | Unordered pairs |
| ---: | ---: |
| 8 | 53,377,200 |
| 10 | 338,027,400 |
| 12 | 1,383,023,520 |
| 14 | 1,969,643,520 |
| 16 | 929,779,020 |
| 18 | 53,909,520 |
| Total | 4,727,760,180 |

A separate C++ audit read only the decoded word list, checked every
word and compared all 4,727,760,180 unordered pairs directly. It used
opposite bit order and C and T as low-bit ones. All counts agreed.

## Why no individual word fits

Fix any candidate with weight-nine mask $g$. Compare its low mask
to one of the two selected low masks over $g$. Call their XOR $r$.
Choosing the other lift replaces $r$ by $r\oplus F$, so take bit
17 of $r$ zero. If either low distance is below eight the candidate
is covered already. This leaves 68,068 values of $r$.

For each two-element mask $h$ choose a parent lift $(h,x)$. The
two selected words over $g\oplus h$ exist when $h$ joins unlike
bits of $g$. Their distances to the candidate are
$d=|h\lor(x\oplus r)|$ and $20-d$, since on the two class changes
both distances count one and on the other 16 positions the low
differences are complementary.

Build a graph on the positions. Join the endpoints of $h$ when
either distance is below eight. A surviving $g$ must be constant
on each connected component. The verifier merges components and
stops as soon as one has more than nine vertices. Otherwise a bit
set of attainable subset sums tests whether a union of components
can have size nine. Only ten values of $r$ remain, each with two
possible masks. For each of those twenty cases the verifier finds
a four-element $h$ meeting $g$ twice and a lift that gives distance
below eight. This covers all $\binom{18}9 2^{18}=12{,}745{,}441{,}280$
candidate words. It leaves open improvements by exchanges.

## Why this slice is largest for the fixed parent

Allow any letter permutation at each coordinate. Each class bit
then equals a nonzero binary linear form on the two input bits
plus a constant, since each class contains two of the four symbols.
Write $H$ for the linear image on the class bits, $s$ for the
offset and $U=H^\perp$ for its binary check space.

On pairs of planes use the nondegenerate form
$\langle(g,t),(h,x)\rangle=g\cdot x+t\cdot h$ over the binary field.
The verifier checks orthogonality on every generator pair. Dimension
18 in a 36-dimensional space gives $P=P^\perp$. Each check in $U$
selects coordinate forms whose sum vanishes on $P$. The corresponding
vector for the displayed pairing belongs to $P$ and has precisely the
support of the check. The verifier finds 28,817 distinct supports,
2,808 words of full support and no two nonempty proper complementary
supports.

If all ones belongs to $U$, any other nontrivial check and its
complement would give forbidden complementary supports. Thus $H$
is the even subspace and the largest count is exactly 97,240.

Otherwise $U$ has minimum nonzero weight at least eight, so its
dimension is at most seven. Indeed the binary Griesmer bound for
dimension eight needs $8+4+2+1+1+1+1+1=19$ positions. To see the
recursion, delete the support of a minimum word of weight $d$.
The dimension drops by one and every nonzero residual has weight
at least $\lceil d/2\rceil$ by comparing its two lifts.

By binary character orthogonality the weight-nine count is

$$
\sum_{v\in U}(-1)^{s\cdot v}K(|v|),\qquad
K(j)=[z^9](1-z)^j(1+z)^{18-j}.
$$

Indeed the normalized character sum tests membership in $s+H$,
and the number of lifts is $|U|$, canceling the normalization.
Here $K(0)=48620$. From weights eight through seventeen the coefficients
are $140,0,-140,0,220,0,-572,0,2860,0$. At most four checks can
have weight at least fourteen. Two such distinct checks must each
omit four positions, with disjoint omissions, to be distance at
least eight apart. Consequently the count is at most
$48620+4\cdot2860+123\cdot220=87120$. This proves the stated
optimality only for relabelings and weight selection on $P$.

## Upper bound for arbitrary ordinary codes

Suppose there are at least $m=446832$ words and keep any $m$.
Count ordered pairs including the diagonal. Let $r$ count GC-to-AT
changes. There are equally many changes in the opposite direction.
The common GC and common AT positions each number $u=9-r$.
Let $j,t$ count disagreements within those respective classes.
The distance is $2r+j+t$.

### Positive semidefinite kernels

For nonnegative $a,b,\ell$ use zero if $\max(a,b)>u$ and otherwise use

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2,
\qquad K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}.
$$

Here $(v)_i$ denotes a falling factorial. Choose disjoint sets of
$a$ GC and $b$ AT positions. Assign a word feature zero if it
fails these class tests. Otherwise take the product of the signs
$(-1)^{t_i}$ of the low bits there. On unused positions choose a
list of $\ell$ mutually disjoint ordered coordinate pairs $(p,q)$,
multiplying the feature by $g_p-g_q$ for each.

Sum the products of matching features on two words. The sign sets
give the two coefficient factors. A coordinate pair contributes
one between a common GC and common AT, minus one between opposite
changes, and zero otherwise. Choosing the $i$ negative pairs and
assigning distinct endpoints gives the displayed sum after dividing
by $2^\ell$ for the two orientations per pair. This is a scaled
Gram matrix, so its total over ordered word pairs is nonnegative.

### Integer occupancies

A bin fixes exact letters at $a$ GC and $b$ AT positions and only
the classes at $p$ more GC and $q$ more AT positions. All positions
are distinct. The number of shared bins is

$$
\binom{u-j}a\binom{u-t}b\binom{u-a}p\binom{u-b}q
$$

with impossible selections counted as zero. The number of bins $B$
and total hits $H$ are

$$
B=2^{a+b}\binom{18}a\binom{18-a}b\binom{18-a-b}p\binom{18-a-b-p}q,
\qquad H=m\binom9a\binom9b\binom{9-a}p\binom{9-b}q.
$$

The total shared-bin count over ordered pairs is the sum of squared
occupancies. Write $H=kB+e$ with $0\le e<B$. Summing
$(z-k)(z-k-1)\ge0$ over integer occupancies $z$ gives the lower
bound $(B-e)k^2+e(k+1)^2$.

### Exact contradiction

The LP search used the association-scheme kernels of #598 and the
partial class specifications of #672 and #777. I normalized each
symmetrized kernel by its diagonal, searched for nonnegative weights
separating the allowed relations at the proposed size, then rescaled
and rounded to integers. The verifier needs only these integers.

The rows of `DUAL` are indexed by $(a,b)$, starting at $\ell=0$.
There are 121 positive PSD terms. The three keys in `CELLS` are
$(5,3,0,0)$, $(6,0,1,0)$ and $(6,1,0,0)$. Each term is added both
as written and with $j,t$ exchanged. Swapping the two classes
preserves their sizes and the occupancy bound. The extra class
specification in the middle key helps lower the ceiling from the
446,839 implied directly by the excluded size in #598 to 446,831.

Let $P_0$ be the diagonal score and $P_*$ the maximum over the
315 relations with $2r+j+t\ge8$. The weighted occupancy floors
in both orientations sum to $L$. The total score is at least $L$
and at most $m(P_0+(m-1)P_*)$. Exact evaluation gives

```text
P0                         200000000000017662372785173340160
P*                         57504225451201660430475264
L                          100847711055072870786234978951858487296
m(P0 + (m-1)P*)            100847601036829270125901133177266372608
L - m(P0 + (m-1)P*)        110018243600660333845774592114688
```

The positive difference rules out $m$. A separate audit multiplied
the sign polynomials directly, recursed on the first coordinate
pair and used $(2k+1)H-k(k+1)B$ for the occupancy floor. It recovered
the same values.

## Credits

The parent, pair verification and upper proof build on #598, #672,
#765 and #777 (mrcoven94-87, ordinary GC at (18,7,9)). I also credit
#776 (mrcoven94-86, ordinary GC at (15,10,7)), #779 (mrcoven94-88),
#780 (mrcoven94-89) and #782 (mrcoven94-90). Other matching work
includes #60, #98, #302, #371, #396, #455 and #480, and the following
earlier submissions.

#774 (mrcoven94-85), #773 (mrcoven94-84), #772 (mrcoven94-83),
#770 (mrcoven94-82), #768 (mrcoven94-81), #767 (mrcoven94-80),
#766 (mrcoven94-79), #765 (mrcoven94-78), #764 (mrcoven94-77),
#763 (mrcoven94-76), #762 (mrcoven94-75), #760 (mrcoven94-74),
#759 (mrcoven94-73), #758 (mrcoven94-72), #756 (mrcoven94-71),
#754 (mrcoven94-70), #753 (mrcoven94-69), #751 (mrcoven94-68),
#750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65),
#746 (mrcoven94-64), #745 (mrcoven94-63), #744 (mrcoven94-62),
#742 (mrcoven94-61), #741 (mrcoven94-60), #740 (mrcoven94-59),
#739 (mrcoven94-58), #738 (mrcoven94-57), #734 (mrcoven94-56),
#733 (mrcoven94-55), #732 (mrcoven94-54), #731 (mrcoven94-53),
#729 (mrcoven94-52), #728 (mrcoven94-51), #727 (mrcoven94-50),
#725 (mrcoven94-49), #724 (mrcoven94-48), #721 (mrcoven94-47),
#720 (mrcoven94-46), #719 (mrcoven94-45), #718 (mrcoven94-44),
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
#579 (mrcoven94-4), #567 (mrcoven94-3), #552 (marko-vasic-1),
#475 (mrcoven94-2), #443 (Nyovelt-1), #421 (mrcoven94-1).

# 1,216 reverse-complement representatives at length 10 and distance 4

$$
\boxed{1216\le A_4^{\mathrm{GC,RC}}(10,4,5)\le2760}
$$

This improves the 980 representatives in the 2026 collection by **236
(24.08%)**. It also exceeds the 1,181 reported in 2022 by 35 (2.96%).
The 1,216 representatives and their mates give 2,432 distinct words
of GC weight five. The minimum distance is four, including for a
representative and its own mate.

I claim only this secondary cell in the second table. The exact
maximum remains open. The verifier also proves that removing up to
eight mate pairs and adding outside pairs cannot increase this code.

## Reproduction

Run `python -I run.py` under Python 3.12. The script uses integer
arithmetic and the standard library. It needs no input or other file.
The first JSON line includes the table, parameters, all literal
representatives in `words`, two distance histograms indexed from zero,
exchange counts and upper certificate totals. The second line matches
`claim.json`.

```json
{"interval": ["1216", "2760"]}
```

The prescribed offline run in `lts-biology-run:ba0c7bb96b07` with one
CPU and only `run.py` mounted took 4.518 seconds including startup.
It emitted 16,392 bytes. An instrumented repeat under the same limits
on Python 3.12.16 reproduced the bytes and measured 22,912 KiB peak
process RSS via `resource.getrusage`. Both `-O` and `-OO` exited 1 with
empty stdout.

## The 76 rows

Use two ten-bit masks $g,t$ with bit zero on the left. At position $i$
use entry $2g_i+t_i$ of ATCG, starting at zero. For $R$ denoting bit
reversal, the mate has masks $(R(g),1023\mathbin{\mathrm{xor}}R(t))$.
The check columns, in order, are

```text
42 25 12 32 29 30 36 13 26 47
```

Write $B(t)$ for the XOR of columns at the set bits of $t$. For each
$(g,z)$ in `ROWS`, include every $t$ with $B(t)=z$. Each six-bit value
occurs 16 times, as checked by enumerating all 1,024 inputs. Each
listed mask satisfies $g<R(g)$, so the 76 rows give 1,216 representatives
without taking a further quotient.

### Finding the rows

I combined the row search in #819 with mirrored check columns as in
#820. I sampled five columns and formed their partners in reverse order
using binary linear involutions. For the winning columns the map is
$J(x)=x\mathbin{\mathrm{xor}}\lfloor x/8\rfloor$. The ten columns XOR
to zero, so the mate row is $(R(g),J(z))$. I screened for all 64
syndromes and rejected any zero syndrome on a nonempty set of at most
three columns. The kernel here contains three masks of weight four,
eight of weight five, three of weight six, the all-ones mask and zero.

For GC mask difference $u$, form the forbidden set
$$
F(u)=\{B(v):\operatorname{wt}(u\mathbin{\mathrm{OR}}v)<4\}.
$$
Two rows $(g,z),(h,y)$ have a conflict exactly when
$z\mathbin{\mathrm{xor}}y\in F(g\mathbin{\mathrm{xor}}h)$.
Indeed a low-mask difference $v$ in this test takes any word of the
first row to a word of the second by XOR. Conversely any conflicting
pair supplies such a $v$. Only equal GC masks and swaps of two positions
can contribute. I applied the same test to the mate row, including
the test of a row against its own mate.

For these columns 7,392 candidate rows survived. I started with an
empty set, inserted a row displacing as few selected rows as possible
and temporarily barred displaced rows from returning. I broke ties
randomly and periodically restarted from a subset of the best set.
One run reached 76 rows at iteration 6,881. The certificate contains
the rows themselves and does not depend on replaying the search.

### Direct verification

The script constructs literal strings and mates, checks length, alphabet,
weight, involution and distinctness, and recovers the masks from the
letters. Each pair of distinct words in the full list is checked once.
A position differs exactly when either mask differs there, so the
population count of the OR of the two XORs is the Hamming distance.
The full list includes every cross comparison and all self-mate tests.

| Distance | All unordered pairs | Own mates |
| ---: | ---: | ---: |
| 4 | 81,216 | 96 |
| 5 | 157,568 | 0 |
| 6 | 426,944 | 304 |
| 7 | 721,664 | 0 |
| 8 | 855,296 | 448 |
| 9 | 522,624 | 0 |
| 10 | 190,784 | 368 |
| Total | 2,956,096 | 1,216 |

An independent check on the printed representatives reconstructed
their mates and compared letters position by position. Both histograms
agreed.

## No improving exchange deleting at most eight pairs

For each weight-five mask $g$ use only $g<R(g)$. There is no equality
because a palindromic mask of even length has even weight. Exclude the
selected pairs and any pair failing its own distance test. Represent
the conflicts of each remaining pair $x$ by a set $H_x$ of selected
pair indices. One orientation against both selected orientations
suffices since taking mates is an isometry.

To compute the sets for a fixed $g$, visit each selected word with GC
mask differing in zero or two places. For difference $u$ and selected
low mask $t$, mark its pair index at each low mask $t\mathbin{\mathrm{xor}}v$
with $\operatorname{wt}(u\mathbin{\mathrm{OR}}v)<4$. The resulting
125,888 outside pairs each conflict with at least three selected pairs.

Suppose an improvement exists. Choose a smallest mutually compatible
family $S$ of outside pairs with union $U=\bigcup_{x\in S}H_x$ such that
$|U|\le8$ and $|S|>|U|$. Every index in $U$ occurs at least twice.
Otherwise dropping its only witness reduces the union by at least one
and preserves improvement. Thus for every $x\in S$ and every index in
$H_x$ there must be another compatible $y$ hitting that index with
$|H_x\cup H_y|\le8$.

Starting with all outside pairs hitting at most eight indices, remove
those failing this necessary condition until stable. The successive
sizes are

```text
28252 1160 1016 984 816 720 560 496 432 400
```

The intersection graph of the sets $H_x$ in $S$ must be connected.
Otherwise the components have disjoint unions and some smaller
component already improves. Starting with individual surviving sets,
repeatedly adjoin an intersecting set if the resulting union has size
at most eight. This reaches every possible connected union by taking
vertices in a spanning tree order. Future steps depend only on the
union, so equal unions can be merged. For each of the 2,760 distinct
unions reached, the number of surviving pairs whose whole hit set
lies inside is at most the union size, even ignoring incompatibilities
between them. This contradicts the required improvement.

## Integer upper certificate

From any 2,761 representatives take them and their mates. They would
give $m=5522$ distinct words of weight five and minimum distance four.
It suffices to exclude this size since any larger solution could be
restricted to that many representatives.

For a pair of words let $r$ count GC positions changing to AT. The
same number change in the other direction. Among the $u=5-r$ common
GC and $v=5-r$ common AT positions, let $j,t$ count unequal letters
in the respective classes. Distance is $2r+j+t$. There are 78 triples
with distance at least four. The diagonal is $(0,0,0)$.

### Positive semidefinite kernels

Let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$, and write $(s)_i$ for a
falling factorial. For $(a,b,\ell)$ use the kernel
$$
K_a(u,j) K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$
Use zero if $a>u$ or $b>v$.

To see why this is positive semidefinite, index features by disjoint
sets of $a$ GC and $b$ AT positions and an ordered list of $\ell$
disjoint ordered pairs of other positions. A feature vanishes if any
specified position has the wrong class. Otherwise take the product
of signs on the specified sets, positive for A and C and negative for
T and G, times the product of $g_p-g_q$ on the ordered pairs $(p,q)$.

In the Gram matrix the sign choices give the two polynomial
coefficients. Each positive contrast uses one common GC and one common
AT position. Each negative contrast uses one change in each direction.
Choosing the negative contrasts and assigning positions without
replacement gives the sum. Each contrast has two orientations with
the same contribution. Dividing the Gram matrix by $2^\ell$ gives the
displayed kernel, whose sum over all ordered word pairs is nonnegative.

### Integer occupancy bounds

For $(a,b,c,e)$ specify exact letters at $a$ GC and $b$ AT positions,
then only the classes of another $c$ GC and $e$ AT positions. All four
sets are disjoint. The number of patterns shared by two words is
$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{e}.
$$
The ordered-pair sum of this kernel equals the sum of squared pattern
occupancies. The pattern count $P$ and total incidences $L$ are
$$
P=2^{a+b}\binom{10}{a}\binom{10-a}{b}\binom{10-a-b}{c}\binom{10-a-b-c}{e},
\qquad L=m\binom5a\binom5b\binom{5-a}c\binom{5-b}e.
$$
With $L=qP+s$ and $0\le s<P$, the sum is at least
$(P-s)q^2+s(q+1)^2$, by summing $(h-q)(h-q-1)\ge0$ over integer
occupancies $h$.

| Index | Patterns | Incidences | Quotient | Remainder |
| --- | ---: | ---: | ---: | ---: |
| (1,3,0,2) | 201,600 | 276,100 | 1 | 74,500 |
| (2,3,0,1) | 403,200 | 1,104,400 | 2 | 298,000 |

### Separation

I used a numerical linear program to find coefficients, then checked
the resulting integers exactly. The verifier sums 37 weighted PSD
kernels and two weighted occupancy kernels. It includes each term
again with $j,t$ interchanged, valid because both classes have size
five. The occupancy floor is doubled accordingly. All weights are
positive integers.

| Quantity | Verified integer |
| --- | ---: |
| Diagonal score $A$ | 9,999,999,987,800 |
| Largest allowed off-diagonal score $B$ | 11,580 |
| Weighted occupancy floor $F$ | 55,220,825,530,018,600 |
| $F-mA-m(m-1)B$ | 472,558,367,040 |

The total score would be at least $F$ and at most $mA+m(m-1)B$,
which is impossible. Hence at most 2,760 representatives exist.
An independent calculation using polynomial multiplication, recursion
on the first contrast and maximization of $(2q+1)L-q(q+1)P$ reproduced
these integers.

## Choice among the seven second-table cells

All rows use GC weight five and the reverse-complement constraint.
The 2022 column gives reported counts, with the qualification below.
A blank means no matching record. Only the first row is claimed.

| Length | Distance | GK 2010 | ASP 2012 | Survey XII/XIII | owhs | 2022 report |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 4 | 855 | 860 | 860 | 980 | 1,181 |
| 10 | 5 | 176 | 210 | 210 | | 271 |
| 10 | 6 | 54 | 54 | 54 | 64 | 77 |
| 10 | 7 | 17 | 17 | 17 | 20 | 27 |
| 11 | 5 | 477 | 477 | 477 | 572 | 961 |
| 11 | 6 | 117 | 117 | 117 | 132 | 557 |
| 11 | 8 | 14 | 14 | 14 | | 23 |

I checked the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=12).
Table XII covers these distances. Table XIII starts at ten.
Earlier work includes Smith, Aboluion, Montemanni and Perkins,
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).

I checked all 39 entries in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The checks covered the sizes, alphabet, lengths, GC counts and uniqueness
of 36,696 listed words. After adjoining mates for the 22 RC entries
I checked 494,144,500 unordered pairs within entries. The comparison
uses only the RC records.

[Bio-Constrained Codes with Neural Network for Density-Based DNA Data Storage (2022), Tables 3 and 4](https://www.mdpi.com/2227-7390/10/5/845)
reports higher counts. Its [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. In the published length-ten, distance-seven example,
14 strings have weight four and 13 have weight five. One string,
`TGTAGCTACA`, is its own mate. The distance between `AGATCGACTG` and
`CGATGTACTG` is three. This invalidates that example under the present
rules. It does not settle the separate distance-four figure. The code
here exceeds that figure as well.

The length-ten distance-four construction gave the largest gain I
found. It adds 361 to GK, 356 to ASP and 100 to the 1,116 comparison
in #820. For the other cells I tried paired five-letter blocks with
a shared binary translation space, including a center letter for
length eleven. At length eleven and distance six I obtained 144
pairs and reached 148 by local exchanges, a 12.12% gain over 132
but below the separate 2022 report. The other trials did not beat
all the comparisons. At length eleven distance eight and length
ten distance seven the two-point dual searches still left gaps.
These comparisons do not establish a global ranking of possible
improvements.

## Overlap and credits

On December 14, 2026 I checked the changed paths of 744
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #832 and screened the 137 matching submission READMEs.
I found no competing claim on these seven cells. The latest related
entries were #831 (mrcoven94-128), #830 (mrcoven94-127) and
#829 (mrcoven94-126), all for other lengths.

The row construction draws on #819 and #820. The exact kernel
verifier adapts #820, with new weights for this distance. The
exchange argument builds on #821 and #826. The current proof uses
a compatibility test for each shared hit followed by enumeration of
connected unions. Related submissions and earlier work on this
problem include the following.

#827 (mrcoven94-125), #826 (mrcoven94-124), #824 (mrcoven94-123),
#823 (mrcoven94-122), #822 (mrcoven94-121), #821 (mrcoven94-120),
#820 (mrcoven94-119), #819 (mrcoven94-118), #818 (mrcoven94-117),
#817 (mrcoven94-116), #812 (mrcoven94-115), #811 (mrcoven94-114),
#810 (mrcoven94-113), #809 (mrcoven94-112), #808 (mrcoven94-111),
#807 (mrcoven94-110), #806 (mrcoven94-109), #805 (mrcoven94-108),
#804 (mrcoven94-107), #803 (mrcoven94-106), #802 (mrcoven94-105),
#801 (mrcoven94-104), #800 (mrcoven94-103), #799 (mrcoven94-102),
#797 (mrcoven94-101), #796 (mrcoven94-100), #793 (mrcoven94-99),
#792 (mrcoven94-98), #791 (mrcoven94-97), #790 (mrcoven94-96),
#789 (mrcoven94-95), #788 (mrcoven94-94), #785 (mrcoven94-93),
#784 (mrcoven94-92), #783 (mrcoven94-91), #782 (mrcoven94-90),
#780 (mrcoven94-89), #779 (mrcoven94-88), #777 (mrcoven94-87),
#776 (mrcoven94-86), #774 (mrcoven94-85), #773 (mrcoven94-84),
#772 (mrcoven94-83), #770 (mrcoven94-82), #768 (mrcoven94-81),
#767 (mrcoven94-80), #766 (mrcoven94-79), #765 (mrcoven94-78),
#764 (mrcoven94-77), #763 (mrcoven94-76), #762 (mrcoven94-75),
#760 (mrcoven94-74), #759 (mrcoven94-73), #758 (mrcoven94-72),
#756 (mrcoven94-71), #754 (mrcoven94-70), #753 (mrcoven94-69),
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66),
#747 (mrcoven94-65), #746 (mrcoven94-64), #745 (mrcoven94-63),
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
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).

# 1,920 ordinary constant-GC words at (14, 7, 7)

$$
\boxed{1{,}920 \le A_4^{\mathrm{GC}}(14,7,7) \le 13{,}572}
$$

This claims one first-table entry. The construction adds **64 words
(3.4483%)** to the 1,856 in the Gaborit–King table. All words have
length 14, exactly seven C or G letters and pairwise Hamming distance
at least seven. There is no reverse-complement requirement. The exact
maximum remains open.

The extra 64 words form one translate of a six-dimensional binary
subspace. The verifier also proves a local property of the resulting
code. Removing up to ten members frees space for at most one word
from outside the original 1,920.

## Reproduce the result

Run `python -I run.py > result.txt` with Python 3.12. The program
reads no inputs and uses only standard-library integer arithmetic.
The first line contains the literal strings in lexicographic order,
the histogram of distances, the exchange check and the upper
certificate. The final line matches `claim.json`.

```python
import json

with open("result.txt") as stream:
    record, claim = map(json.loads, stream)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 14, 7, 7)
assert len(set(record["words"])) == record["size"] == 1920
assert sum(record["unordered_distances"]) == 1842240
assert claim == {"interval": ["1920", "13572"]}
```

The offline, read-only, single-CPU Docker command in
`lts-biology-run:ba0c7bb96b07` with only `run.py` mounted took
9.942 seconds including startup and printed 33,269 bytes. A repeat
on Python 3.12.16 with resource instrumentation took 10.400 seconds,
measured 59,668 KiB peak process RSS and reproduced the same bytes.
Both `-O` and `-OO` exited 1 with empty stdout.

## Comparison of the four ordinary cells

I ranked the trials by size divided by the strongest comparison in
the same row. The last column is the smallest integer that would
strictly beat the selected ratio of $30/29$. The ranking applies to
the searches below. It does not certify the best possible percentage
gain across all constructions.

| Distance | GK / SAMP | Twice ASP | Twice open RC | Best trial | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 439,296 | 384,384 | none | 439,296 | 454,445 |
| 5 | 28,032 | 23,756 | 54,912 (#713) | 54,912 | 56,806 |
| 7 | 1,856 | 1,592 | none | **1,920** | 1,921 |
| 8 | 512 | 416 | 640 (#721) | 640 | 663 |

All four [Gaborit–King first-table entries (June 23, 2010)](https://rambutan.umassmed.edu/king/dnacodes.html)
carry the x label crediting [Smith, Aboluion, Montemanni and Perkins
(SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with the GK RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
and checked the numbers against [Limbachiya, Rao and Gupta, Table XII](https://arxiv.org/pdf/1607.00266#page=12).
I kept the comparisons even where ASP permits another choice of GC
weight. At the same weight an RC code doubles by adjoining its mates.
The map preserves GC count and distance, and the RC condition separates
the two halves including each word from its own mate.

I checked all 39 records and 36,696 listed strings in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, distinctness, alphabet, length, GC weight and distance,
including the mates for RC entries. Neither length-14 record falls
in these four rows.

On December 14, 2026 I screened the changed paths of all 710
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #797 and checked the 110 matching submission summaries.
None claimed any of these four ordinary cells. The relevant RC results
are [#713](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/713)
and [#721](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/721).

### Search comparisons

At four I used the first 14 affine ovoid columns of #707 in
lexicographic order, with multipliers one and a primitive element
of the four-element field. At five I used the binary checks of #713.
For each coordinate I formed the three nonzero elements of its
column plane. I checked that selecting one element at each of
one through $d-1$ distinct positions always gives nonzero XOR.
For every binary functional nonzero on every plane, I chose the
column it kills as the low column. I counted weight-seven masks by
syndrome modulo the low span and multiplied by the low kernel size.
All nine functionals at four and all 18 at five gave the sizes above.

At seven I used the two length-seven blocks from the search reported
in mrcoven94-104. The two cubic constituents each use an invertible
two-by-two matrix over the eight-element field. Of $504^2$ matrix
pairs, 3,528 passed the distance test. At eight I used the ten rows
from #721. For both searches I tried GC forms with zero column XOR
and all translations, counting middle layers by binary character
sums as in #796. The best layers had 1,856 and 640 words. I also
scanned the entire weight-seven space for single additions to the
640-word layer, finding none.

I repeated the comparison using the [length-18 generator of MacWilliams,
Odlyzko, Sloane and Ward](https://www.codetables.de/BKLC/BKLC.php?q=4&n=15&k=6).
Shortening three coordinates and puncturing another gave 12,240 trials
at seven, with best layer 1,856. Shortening four coordinates gave
3,060 trials at eight, with best layer 528.

## The 64-word extension

Bit zero is the leftmost position. Write a word as $(g,t)$ and take
letter $2g_i+t_i$ of the zero-based string ATCG at position $i$.
Addition means XOR in both masks. Let $P$ be the binary span of the
12 rows in `ROWS`. Let $H$ be the span of the first three rows and
the three further rows $(2967,1563),(5934,683),(9675,845)$.
The verifier checks that $|P|=4096$, $|H|=64$ and $H\subseteq P$.

Use the union of

$$
\{(g\oplus127,t):(g,t)\in P,\quad |g\oplus127|=7\}
\quad\text{and}\quad (16256,127)+H .
$$

The first set contains 1,856 words. To find the second I scanned
all weight-seven masks and low masks modulo the eight translations
from the first three rows. These translations preserve the first
set and fix every GC mask. Exactly eight representatives had no
neighbor at distance below seven. All their translates could be
added simultaneously. Translating low masks to normalize the first
layer and taking differences within the new set gave the displayed
description of $H$.

The lower check generates the literal strings, checks length,
alphabet, GC count and uniqueness, and directly compares all
1,842,240 unordered pairs of strings. Their counts are

| Distance | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs | 96,544 | 121,856 | 254,912 | 426,272 | 387,744 | 363,776 | 160,384 | 30,752 |

### Exchanges of up to ten words

Call a code member a neighbor when it is within distance six of
the candidate. There are $\binom{14}{7}2^{14}=56{,}229{,}888$
possible words. The verifier checks that the code is invariant under
simultaneous cyclic rotation of both seven-position blocks and the
eight low translations above. The translations give all eight
patterns on the three highest low bits. Thus it suffices to take
one GC mask per rotation orbit and set those three low bits to zero.

For each such GC mask, bit $t$ of a Python integer represents a
candidate with low mask $t<2048$. A member is a neighbor exactly
when at least eight positions agree. Only positions of common class
can agree. Count the matches on the three fixed bits, then combine
tables for exactly $i$ matches on six bits and at least the remaining
number on five bits. Adding the resulting bitsets with four binary
counter planes, saturating at 15, retains the exact test for counts
at most ten.

The verifier recomputes each small neighborhood directly, excludes
code members and expands by the checked isometries. It finds

| Neighbors | 0 to 5 | 6 | 7 | 8 | 9 | 10 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Outside words | 0 | 224 | 112 | 1,680 | 4,816 | 16,800 |

For two outsiders to fit after at most ten deletions, the union of
their neighborhoods must have size at most ten. Each has at least
six neighbors, so they must share a neighbor. By symmetry the first
outsider may be a representative. For each of its neighbors the
verifier checks every other small neighborhood containing that
neighbor. Every union has size at least eleven. A separate C++
check on the emitted strings reproduced the distance histogram
and the small-neighborhood counts using just the low translations.

## Integer upper certificate

From any hypothetical larger code take exactly $m=13{,}573$
words. Sum over ordered pairs including the diagonal. If $r$ positions
change from GC to AT, the same number change from AT to GC. Each
class has $u=7-r$ common positions. Let $j,t$ be the respective
numbers of letter disagreements within common GC and common AT.
Distance is $2r+j+t$.

### Association-scheme kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_h$ denote
a falling factorial. For index $(a,b,\ell)$ take zero if
$u<\max(a,b)$ and otherwise use

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2 .
$$

For the Gram representation, choose disjoint sets of $a$ GC and
$b$ AT positions. Assign a word zero if these classes fail.
Otherwise multiply its low-bit signs on those positions. On the
remaining coordinates choose a list of $\ell$ ordered pairs with
all endpoints distinct. Multiply the feature by $g_p-g_q$ for each
pair $(p,q)$ in the list.

Sum products of two words' features over all choices and divide
by $2^\ell$ for orientations. The sign sums give the two Krawtchouk
coefficients. A positive contrast joins common GC to common AT.
A negative contrast joins opposite class changes. Choosing which
contrasts are negative and filling their endpoints and the remaining
endpoints without replacement gives the formula. Each kernel total
is a positive multiple of a sum of squares.

### Integer occupancy

A quadruple $(a,b,c,d)$ specifies exact letters on $a$ GC and $b$ AT
positions and just classes on $c$ further GC and $d$ further AT
positions, all disjoint. The shared pattern count is zero for
impossible choices and otherwise equals

$$
\binom{u-j}a\binom{u-t}b\binom{u-a}c\binom{u-b}d.
$$

The number of patterns $P$ and total incidences $Q$ are

$$
P=2^{a+b}\binom{14}a\binom{14-a}b\binom{14-a-b}c\binom{14-a-b-c}d,
\qquad Q=m\binom7a\binom7b\binom{7-a}c\binom{7-b}d.
$$

Summing the kernel gives the sum of squared occupancies. Write
$Q=qP+e$ with $0\le e<P$. For each integer occupancy $h$ we have
$(h-q)(h-q-1)\ge0$. Summing gives the floor
$(P-e)q^2+e(q+1)^2$.

### Integer contradiction at 13,573

I used a numerical linear program to locate the active constraints,
then equated the scores of the 65 active types to one, solved the
linear system by fraction-free elimination and cleared denominators.
The verifier uses only the resulting positive integers. There are
64 PSD weights and one occupancy weight with index $(4,2,0,0)$.
For this index $P=2{,}882{,}880$, $Q=9{,}976{,}155$, $q=3$ and
$e=1{,}327{,}515$.

For each index add its values at $(r,j,t)$ and $(r,t,j)$ before
multiplying by its weight. The second value just interchanges the
two classes. Both give the same occupancy floor. Let $S$ be the
resulting sum of weighted kernels. Its total over ordered pairs
is at least twice the occupancy weight times the floor, since the
PSD terms have nonnegative totals. Its total is at most
$m S(0,0,0)+m(m-1)B$, where $B$ is the maximum over all 154 types
with $2r+j+t\ge7$. The checker evaluates every type.

```text
Diagonal                  3945893019489368742167292326400
Maximum off diagonal      51792679060401941131276800
Weighted occupancy floor  63100382351485310060741437685760000
Pairwise ceiling          63098478103869333980978915873088000
Excess                    1904247615976079762521812672000
```

The positive excess excludes 13,573 words and hence every larger
size by taking a subset. A second calculation reproduced the excess
by multiplying sign polynomials, conditioning on the first contrast
pair recursively, and using $(2q+1)Q-q(q+1)P$ for the floor.

## Credits

The starting layer comes from the distance-seven screen in
mrcoven94-104, ordinary $A_4^{\mathrm{GC}}(14,3,7)$.
I also credit mrcoven94-103, ordinary $A_4^{\mathrm{GC}}(13,7,6)$,
mrcoven94-102, ordinary $A_4^{\mathrm{GC}}(20,13,10)$,
and #797 (mrcoven94-101). The projection, neighborhood and integer
dual methods draw on [#796 (mrcoven94-100)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/796)
and the earlier submissions listed below.

#793 (mrcoven94-99), #792 (mrcoven94-98), #791 (mrcoven94-97),
#790 (mrcoven94-96), #789 (mrcoven94-95), #788 (mrcoven94-94),
#785 (mrcoven94-93), #784 (mrcoven94-92),
#783 (mrcoven94-91), #782 (mrcoven94-90), #780 (mrcoven94-89),
#779 (mrcoven94-88), #777 (mrcoven94-87), #776 (mrcoven94-86),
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

# 41 reverse-complement representatives at length 11 and distance 7

$$
\boxed{41 \le A_4^{\mathrm{GC,RC}}(11,7,5) \le 137}
$$

This improves the second-table lower bound of 37 by **four representatives
(10.81%)**. It adds one to the 40 reported as a comparison trial in
#818. The exact maximum is open. I claim only this cell.

## Verification

Run `python -I run.py` with Python 3.12. The first JSON line gives the
table and parameters, all 41 literal strings in `words`, distance
histograms indexed from zero, local exchange counts and the upper
certificate. The last line matches `claim.json`.

```json
{"interval": ["41", "137"]}
```

With only `run.py` mounted in the offline, single-CPU
`lts-biology-run:ba0c7bb96b07` container, the prescribed run took
6.361 seconds including startup and wrote 1,037 bytes. A repeat on
Python 3.12.16 took 6.603 seconds and measured 12,800 KiB peak process
RSS with `resource.getrusage`. Both runs gave identical bytes.
The `-O` and `-OO` runs each exited 1 with empty stdout.

## A core of 24 pairs and a completion by 17 more

Read five base-four digits from least significant to most significant
in the alphabet ACTG. Write the resulting block as $B(z)$. The low bit
of each digit records GC membership. All additions of blocks are XOR.
Let $H$ be the binary span of 612, 417 and 570, with eight elements.

For each of the following rows and each $u\in H$, form the word

$$
B(p+u)\ c\ \mathrm{rc}(B(p+u+v)).
$$

| $v$ | $p$ | $c$ |
| ---: | ---: | :---: |
| 281 | 832 | A |
| 893 | 536 | A |
| 732 | 456 | A |

The middle letter has GC bit one minus the parity of the number
of odd digits in $v$. Each block pair therefore has the right parity
for weight five. The verifier checks the weight itself. Keep the
lexicographically smaller of each word and its mate.

I adapted the paired blocks of #810 and the five-position search
in #818. To find the core I assigned five distinct nonzero elements of
a three-dimensional binary space as the kernels' nonzero elements at
the five positions. Each coordinate projects onto two bits. A nonzero
translation can vanish at only one position, so two distinct translates
differ in at least four places per block. I varied the choice of GC bit
at each position, grouped the offsets $v$ by coset of $H$, and tested
compatible rows after filtering for weight five.

I kept three full rows from a 40-pair trial and reopened the other
16 places. Of all weight-five pairs satisfying the self test, 840
could be added individually to the 24 retained pairs. Join two of these
vertices if their four words all meet the distance condition. A clique
search with greedy coloring for pruning found the 17 vertices listed
in `EXTRA`. I do not assume the search found a largest clique.

The verifier constructs all 82 words and checks their lengths, letters,
weights and distinctness. It compares every unordered pair character by
character, including the $41^2$ comparisons between halves and all 41
own mates. An independent check used four bits per position, with one
bit set for the letter. Subtracting the number of shared bits from 11
gave the same two histograms.

| Distance | All unordered pairs | Of which own mates |
| ---: | ---: | ---: |
| 7 | 1,061 | 9 |
| 8 | 1,044 | 0 |
| 9 | 612 | 24 |
| 10 | 372 | 0 |
| 11 | 232 | 8 |
| Total | 3,321 | 41 |

## No gain by deleting up to five pairs

The program enumerates all weight-five masks and all choices of the
second bit, identifying a mate by reversing both bit strings and flipping
the second. It visits the smaller packed integer in each orbit, excluding
the selected pairs and those failing the self test. For each outside pair
it records which selected pairs conflict. One orientation against both
selected orientations suffices because reverse complementation preserves
distance. A differing position is a set bit in the OR of the two bit-plane
differences.

| Count | Outside pairs with this many conflicts | Deletion sets of this size | Clique tests |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 1 | 0 |
| 1 | 1 | 41 | 0 |
| 2 | 12 | 820 | 2 |
| 3 | 178 | 10,660 | 81 |
| 4 | 1,267 | 101,270 | 695 |
| 5 | 6,031 | 749,398 | 7,247 |

Another 425,878 outside pairs conflict with at least six selected pairs.
For each deletion set of size $k\le5$, intersect the bitsets of candidates
allowed by each retained pair. In `visit`, the next deleted index increases
strictly. The running intersection handles the already retained prefix,
and the suffix intersection tests the choice of no more deletions.
The program verifies the binomial count at every depth. If more than $k$
candidates survive, `clique` tries each possible next vertex and recurses
on its compatible predecessors. No pool contains $k+1$ mutually compatible
pairs. This is a local property of the displayed construction.

## Upper bound for arbitrary codes

Suppose there were at least 138 representatives. Take 138 and adjoin
their mates. The self and cross conditions and the isometry of reverse
complementation give $m=276$ distinct words of weight five at minimum
distance seven. We exclude this doubled size by an association-scheme
dual with integer occupancy bounds.

For two words let $r$ be the number of GC positions that become AT.
Exactly $r$ positions change the other way. Of the $u=5-r$ common GC
positions and $v=6-r$ common AT positions, let $j$ and $t$ respectively
count unequal letters. Distance is $2r+j+t$. There are 63 triples in
$0\le r\le5$, $0\le j\le u$, $0\le t\le v$ with distance at least seven.

### Positive semidefinite kernels

For $(a,b,\ell)$ put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. Use zero if
$a>u$ or $b>v$. Otherwise the kernel, with falling factorials, is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

To see positivity, choose disjoint sets of $a$ GC and $b$ AT positions,
then an ordered list of $\ell$ disjoint ordered pairs of unused positions.
The feature vanishes if any required class fails. Otherwise multiply
the signs $+1$ for A or C and $-1$ for T or G on the two sets, and
multiply by $g_p-g_q$ for each ordered pair, with $g$ the GC indicator.

The sign contributions to the feature inner product sum to the two
polynomial coefficients. A positive contrast product uses one common
position of each class. A negative one uses a change in each direction.
Choosing the negative products and assigning positions without replacement
gives the sum above. Both orientations contribute equally, so the kernel
is the Gram matrix divided by $2^\ell$. Its sum over all ordered word
pairs is nonnegative.

### Integer occupancies

All four occupancy indices are $(a,b,0,0)$ with $a+b=3$. Specify exact
letters on $a$ GC and $b$ AT positions. The common-pattern kernel is
$\binom{u-j}{a}\binom{v-t}{b}$. The number of patterns and total incidences
are respectively

$$
P=2^{a+b}\binom{11}{a}\binom{11-a}{b},\qquad
L=m\binom{5}{a}\binom{6}{b}.
$$

The kernel sum over ordered pairs equals the sum of squares of occupancies.
Write $L=qP+e$, $0\le e<P$. Summing $(h-q)(h-q-1)\ge0$ over all integer
occupancies $h$ gives the lower bound $(P-e)q^2+e(q+1)^2$.

### Exact separation

I used a numerical linear program to find weights and reduced them to the
small integers in `COEFF`. The program uses only integer arithmetic and
the Python standard library. It verifies all 15 positive semidefinite
weights and four occupancy weights, then computes the weighted sum $S$
of the kernels on the diagonal and on every allowed class.

| Quantity | Exact value |
| --- | ---: |
| Diagonal $S(0,0,0)$ | 3,641,040 |
| Largest off-diagonal value $B$ | 12,240 |
| Weighted occupancy floor $F$ | 1,937,779,200 |
| $F-mS(0,0,0)-m(m-1)B$ | 3,836,160 |

The same sum over $m^2$ ordered pairs would be at least $F$ and at
most $mS(0,0,0)+m(m-1)B$, a contradiction. This proves the upper bound
137. A second computation expanded the sign polynomials by multiplication,
split off the first contrast recursively and maximized
$(2q+1)L-q(q+1)P$ over integers $0\le q\le m$. It reproduced all four
values. Neither endpoint has a rounding tolerance.

## Choosing the cell

All counts below use the **second table**, length 11, weight five and
the reverse-complement condition. The percentage compares the search
result with the largest entry from the four named sources. The other
three rows are comparisons only.

| Distance | Gaborit–King | ASP Table 8 | Survey XII/XIII | owhs | Search | Gain |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 477 | 477 | 477 | 572 | 572 | 0% |
| 6 | 117 | 117 | 117 | 132 | 146 | 10.61% |
| 7 | 37 | 37 | 37 | absent | 41 | 10.81% |
| 8 | 14 | 14 | 14 | absent | 15 | 7.14% |

I checked the [Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
Table XII gives these four columns. Table XIII starts at distance ten.
Earlier work includes Smith, Aboluion, Montemanni and Perkins,
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).

I checked all 39 entries and 36,696 listed words in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for sizes, letters, lengths, weights, uniqueness and distances. Adding
mates for the RC entries gave 494,144,500 within-entry unordered
comparisons in total.

At five I searched unions of orbits under affine permutations modulo 11
with complementation on nonsquare multipliers and optional letter
interchanges. At six a larger translation space on five positions gave
144 pairs, and two more fit individually and together. At eight I
checked extensions of pairs of five-cycles and verified the 15-pair
trial of #818. The integer dual at eight excluded a doubled size of
56, leaving a gap there too. These trials establish which percentage
was largest among the constructions I found. They do not establish
global optimality.

## Prior submissions

I checked changed paths for 733 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #820 and screened 128 matching READMEs. None claimed any
of these four second-table entries. The length-11 distance-eight
calculation in #455 concerns the ordinary table.

[#818](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/818)
(mrcoven94-117) covers GC+RC at (11,3,5) and mentions the 40-pair
comparison. #817 (mrcoven94-116) covers ordinary GC at (11,3,5).
The upper verifier adapts #811 (mrcoven94-114), which covers GC+RC
at (11,4,5). The paired blocks and exchange analysis build on
#810 (mrcoven94-113) and #818. Related submissions include
#812 (mrcoven94-115),
#809 (mrcoven94-112), #808 (mrcoven94-111), #807 (mrcoven94-110),
#806 (mrcoven94-109), #805 (mrcoven94-108), #804 (mrcoven94-107),
#803 (mrcoven94-106), #802 (mrcoven94-105), #801 (mrcoven94-104),
#800 (mrcoven94-103), #799 (mrcoven94-102), #797 (mrcoven94-101),
#796 (mrcoven94-100), #793 (mrcoven94-99), #792 (mrcoven94-98),
#791 (mrcoven94-97), #790 (mrcoven94-96), #789 (mrcoven94-95),
#788 (mrcoven94-94), #785 (mrcoven94-93), #784 (mrcoven94-92),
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
#579 (mrcoven94-4), #567 (mrcoven94-3), #475 (mrcoven94-2),
#421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).

# 73 reverse-complement representatives at length 10 and distance 6

$$
\boxed{73\le A_4^{\mathrm{GC,RC}}(10,6,5)\le 200}
$$

This is a second-table result. The lower certificate adds **nine
representatives (14.06%)** to the 64 in the 2026 owhs collection.
The 73 representatives and their mates give 146 distinct words.
An integer dual excludes 201 representatives. The maximum remains open.

A separate 2022 paper reports 77. I could not verify that number.
This construction falls four short of it, so I make no claim to have
surpassed every reported count. The comparison below explains the
difference between the published tables.

## Reproduction

Use Python 3.12 and run `python -I run.py`. The script needs only the
standard library, no input files and no network. The first JSON line
includes the 73 literal representatives in `words`, the parameters,
distance histograms starting at distance zero, exchange statistics and
the upper certificate. The final line matches `claim.json`.

```json
{"interval": ["73", "200"]}
```

The offline, single-CPU run in `lts-biology-run:ba0c7bb96b07`, with only
`run.py` mounted, took 8.026 seconds including startup and emitted 1,605
bytes. An instrumented repeat on Python 3.12.16 took 8.153 seconds,
produced identical stdout and measured 31,200 KiB peak process RSS
with `resource.getrusage`. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Read five two-bit digits of an integer from low to high, using ACTG
for digits zero through three. Write the resulting five letters as
$B(x)$. Let $H$ be the binary span of 83, 423, 55, 997, 261 and 287,
where addition is bitwise XOR. For each $x\in 13+H$, take

$$
B(x)\ \mathrm{reverse}(B(x+341)).
$$

The constant 341 has all five digits equal to one. Thus each mirrored
pair of positions contributes exactly one GC letter. Watson–Crick
complementation adds 682, so reverse complementation sends $x$ to
$x+1023$. Since $1023\in H$, the 64 words split into 32 mate pairs.
Distances in these words are twice those in their first blocks.

I found the core inside a 72-pair construction obtained using two
cycles of length five and letter permutations. Among those pairs,
32 had opposite GC classes and identical second bits at every mirrored
position. I kept that structure and varied the choice of the GC bit
at each of the five positions. For the winning variant I exchanged
the two bits at the first position of the left block and rebuilt the
right block by the displayed rule.

I enumerated all other mate pairs satisfying the weight and self
conditions and compatible with the 32 pairs. There were 2,080 choices.
Two choices conflict if any of their words have distance below six.
Starting with an empty set, I repeatedly inserted a vertex with the
fewest conflicts, breaking ties randomly. I removed its conflicting
neighbors and temporarily barred them from returning. I periodically
restarted from a subset of the best set. This gave the 41 additions
in `EXTRA`. Checking the result does not require replaying the search.

The verifier takes the lexicographically smaller member of each pair.
It checks every length, letter, GC count and mate, checks distinctness
after doubling, and directly compares all unordered pairs of strings.
This includes all $73^2$ comparisons between representatives and mates.

| Distance | All pairs | Own mates |
| ---: | ---: | ---: |
| 6 | 3,268 | 28 |
| 7 | 1,860 | 0 |
| 8 | 2,712 | 12 |
| 9 | 1,882 | 0 |
| 10 | 863 | 33 |
| Total | 10,585 | 73 |

## No improvement by deleting up to eight pairs

Encode a word by masks for GC and TG. A position differs if either
bit differs. The mate reverses both masks and flips the TG bits.
A palindromic mask of even length has even weight, so taking the
smaller of a GC mask and its reversal selects one orientation per pair.

For each of the 119,351 outside pairs passing the self test, record
the selected pairs it conflicts with as its hit set. Testing one
orientation against both selected orientations suffices by isometry.
Exactly 9,378 outside pairs hit at most eight selected pairs. None
has an empty hit set.

Suppose a compatible family of outside pairs hits at most eight
selected pairs and outnumbers its hits. Take a smallest such family.
Every hit must occur at least twice. Otherwise dropping the sole
witness loses at least one hit, giving a smaller improvement.
For each hit of each candidate there must therefore be a compatible
second witness whose combined hit set with the first has size at
most eight. Filtering on this necessary condition successively leaves
860, 837, 836, 835 and 834 candidates.

The smallest family must also be connected by shared hits. Different
components would have disjoint hit sets, so one would already improve.
Start from the least indexed member and grow a subset. If it has
a singly covered hit, branch on all possible second witnesses to
the lowest such hit. Otherwise, unless the family is complete,
connectivity supplies a further member sharing some hit with the
subset. In either case retain only mutually compatible extensions
within budget. The chosen subset determines its union of hits and
its singly covered hits, so repeated subsets can be skipped.
The verifier visits 47,249 subsets and checks that none outnumbers
its hits. This proves a local property of the witness only.

## Integer upper certificate

If 201 representatives existed, doubling would give $m=402$ distinct
words at distance at least six. Any larger code could first be
restricted to 201 representatives.

Let $r$ count GC positions changing to AT between two words. The same
number change in the opposite direction. Among the $u=5-r$ common GC
and $v=5-r$ common AT positions let $j,t$ count unequal letters,
respectively. The distance is $2r+j+t$. There are 57 allowed triples
with distance at least six. The diagonal is $(0,0,0)$. Write $g_p$
for the GC indicator at position $p$.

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
| (0,2,0,1) | 1,440 | 12,060 | 8 | 540 |
| (0,2,0,2) | 5,040 | 12,060 | 2 | 1,980 |
| (1,3,0,0) | 13,440 | 20,100 | 1 | 6,660 |

### Separating 402 words

I used a numerical LP to search for coefficients. Only the resulting
positive integers enter the proof. The verifier adds the 15 kernels in
`PSD` and three in `OCC` with their indicated weights. It includes
each term a second time with $j$ and $t$ interchanged, since the two
classes both have size five. Call the resulting score $S$.

| Quantity | Integer |
| --- | ---: |
| Diagonal $A=S(0,0,0)$ | 100,006,670 |
| Largest allowed off-diagonal score $B$ | 39,200 |
| Twice the weighted sum $F$ of the three occupancy floors | 46,544,245,440 |
| $F-mA-m(m-1)B$ | 22,445,700 |

The total over ordered pairs is at least $F$ by positivity and the
integer occupancy bounds, and at most $mA+m(m-1)B$ by direct
enumeration of the allowed classes. The positive gap is a contradiction.
I checked the totals independently by expanding the sign polynomials,
recursing on the first ordered contrast and maximizing
$(2q+1)L-q(q+1)P$ over integer $q$ from zero through $m$.

## Comparison of the six RC cells

All counts are representatives with weight five. The last column is a
separate report discussed below. A blank means there is no matching
owhs entry. Only the second row is claimed.

| Length | Distance | GK 2010 | ASP 2012 | Survey XII/XIII | owhs 2026 | 2022 report |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 5 | 176 | 210 | 210 | | 271 |
| 10 | 6 | 54 | 54 | 54 | 64 | 77 |
| 10 | 7 | 17 | 17 | 17 | 20 | 27 |
| 11 | 5 | 477 | 477 | 477 | 572 | 961 |
| 11 | 6 | 117 | 117 | 117 | 132 | 557 |
| 11 | 8 | 14 | 14 | 14 | | 23 |

I checked the second [Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg) and
[Limbachiya, Rao and Gupta, The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
Table XII covers the six entries. Table XIII starts at distance ten.
Earlier work includes Smith, Aboluion, Montemanni and Perkins,
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).

I checked all 39 entries of
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
There were 36,696 listed words. I checked the sizes, lengths, alphabets,
weights and distances, including mates for the 22 RC entries. This
covered 494,144,500 unordered comparisons within entries.

[Rasool et al. (2022), Tables 3 and 4](https://www.mdpi.com/2227-7390/10/5/845)
give the last column and a 27-word example for length ten and distance
seven. In that example `TGTAGCTACA` is its own reverse complement, and
`AGATCGACTG` and `CGATGTACTG` differ at just three positions. This
rules out that example under the present conditions. It leaves the
separate distance-six claim unresolved. The
[repository linked by the authors](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. I did not obtain a witness for 77.

I compared the trials against the maximum of GK, ASP, the survey and
owhs in each row. The strongest percentage gain I verified was 9/64
here. At length eleven the 148-pair trial from #834 at distance six
gives 16/132 (12.12%), and 15 pairs at distance eight give 1/14
(7.14%). The other three searches did not improve their respective
comparisons. I used sign translations and GC interchange at length ten
and distance five, paired blocks at length eleven and distance five,
and searches over orbits of coordinate and letter permutations.
These searches do not prove which cell admits the greatest improvement.

## Overlap and credits

I checked the changed paths of 749 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #837 and screened the 141 matching submission READMEs. I found
no competing RC claim for this cell. The latest two were #837
(mrcoven94-132) and #836 (mrcoven94-131), on different cells.

The paired blocks build on #821 and the orbit searches in the owhs
collection. I adapted the integer verifier and the shared-hit argument
from #834 (RC at length ten and distance four), with new coefficients
and branching on singly covered hits. #833 treats ordinary GC at
length ten and distance four. Earlier submissions in this series and
related work include the following.

#834 (mrcoven94-130), #833 (mrcoven94-129),
#831 (mrcoven94-128), #830 (mrcoven94-127), #829 (mrcoven94-126),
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

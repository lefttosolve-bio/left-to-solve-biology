# 750 reverse-complement representatives at length 11 and distance 5

$$
\boxed{750\le A_4^{\mathrm{GC,RC}}(11,5,5)\le 2056}
$$

This second-table construction adds **178 representatives (31.12%)**
to the 572 in the owhs collection and **273 (57.23%)** to the 477
in Gaborit–King and Aboluion–Smith–Perkins. It gives 1,500 distinct
words after adjoining the mates. The exact maximum remains open.

Rasool et al. report 961. I could not verify that larger figure.
The improvement here is relative to the reproducible collection
and the named older tables. The comparison below gives details.

## Reproduction

Run `python -I run.py` under Python 3.12. The first line is JSON
containing the parameters, all 750 representatives in `words`,
distance histograms indexed from zero, exchange counts and dual
totals. The last line matches `claim.json`.

```json
{"interval": ["750", "2056"]}
```

The prescribed offline Docker run in `lts-biology-run:ba0c7bb96b07`
mounted only `run.py`. It took 3.092 seconds including startup and
emitted 11,187 bytes. An instrumented repeat under Python 3.12.16
gave identical output in 3.405 seconds and measured 22,144 KiB
peak process RSS. Both `-O` and `-OO` exited 1 with empty stdout.
The program uses only standard-library integer computations. No
search software or input file is required.

## A construction with one exceptional coordinate

I started from the length-eleven quaternary cyclic construction
used in the ordinary-code comparisons of #846 and #848. The key
choice here is a labeling in which taking a mate preserves the
check equation whenever the middle letter is A or T.

Number positions from 0 to 10. Let $g,s$ be eleven-bit masks, with
bit zero on the left. For a list $L$ of eleven integers write $L[v]$
for the XOR of the entries selected by mask $v$. Use the two lists
`G` and `S` in the program. Enumerate the solutions of

$$
 |g|=5,\qquad G[g]\oplus S[s]=15.
$$

Flip bits 6 through 10 of $s$ to get $t$. At each position use
$g_i+2t_i$ as an index into ACTG starting at zero. The program
groups masks $s$ by check value to generate all 1,848 solutions.

To see the symmetry, write a ten-bit check value in five base-four
digits. Let $J$ reverse the digits and interchange 2 and 3 in each.
This is binary linear. The columns of S reflect under $J$. The
columns of G do too, except that $J(G_5)=G_5\oplus S_5$.
Also $J(15)=640=15\oplus S_5$. In the unflipped masks a mate reverses
both masks and toggles only bit 5 of $s$. Thus the mate has check
value $15\oplus g_5 S_5$.

There are 1,008 solutions with $g_5=0$. They give a closed core
of 504 pairs. Of the other 840 solutions, 20 fail the self-distance
test. Each of the remaining 820 represents a different pair and is
compatible with the core. I joined two vertices when either distance
between their pairs was below five. The resulting graph had 5,330
edges. I repeatedly inserted a vertex with the fewest selected
neighbors, breaking ties randomly, and removed those neighbors.
I temporarily barred removed vertices from returning and restarted
from subsets of the best set. This found an independent set of 246.
The program stores its orientations in `EXTRA` and checks membership
in the second group. It prints the smaller word of each pair.

### Direct check

The lower bound is independent of the search and symmetry argument.
The verifier checks every length, letter, GC weight and double
reverse complement. It checks distinctness of all 1,500 words and
computes all 1,124,250 unordered distances. The two bit planes mark
GC and TG respectively. Two letters differ exactly when either bit
differs, so the population count of the OR of the two plane differences
is Hamming distance. The middle column includes the own-mate comparisons.

| Distance | Unordered pairs | Own mates |
| ---: | ---: | ---: |
| 5 | 49,516 | 60 |
| 6 | 114,598 | 0 |
| 7 | 142,598 | 154 |
| 8 | 308,566 | 0 |
| 9 | 309,901 | 333 |
| 10 | 145,126 | 0 |
| 11 | 53,945 | 203 |

I separately recomputed the histograms by comparing the printed
strings character by character.

### Local optimality

The program also rules out a larger family obtained by removing
at most seven selected pairs and inserting outside pairs. This
property applies only to the displayed construction.

For each eligible outside pair let its hits be the selected pairs
incompatible with it. Enumerate one orientation by comparing the GC
mask with its reversal, breaking ties by packed word. Skip selected
words and those too close to their own mates. Comparing one orientation
against all 1,500 words suffices by isometry.

For speed, split the positions into blocks of five and six. For each
possible block and radius zero through four, store the bit set of
words within that radius on the block. When a letter is appended,
a match allows the previous radius and a mismatch costs one.
Intersect the two block sets for each split of radius four and
take their union. Fold the two halves of the result to merge mates.
Of 466,578 outside pairs, none has zero hits and 14,380 have at most
seven.

A smallest improving set of insertions hits each displaced pair at
least twice. Otherwise deleting the unique attacker preserves the
improvement. It is connected by shared hits, since otherwise some
component improves by itself. Every hit therefore needs a second
compatible attacker with combined hit count at most seven. Repeating
this necessary test leaves 301 candidates.

Start with each possible least surviving index. If any hit is covered
once, branch over its other attackers. Otherwise branch over candidates
sharing any hit with the chosen set. Connectivity ensures an extension
of any proper subset along a minimal improvement. Check compatibility
and the seven-hit limit on every branch and cache the chosen subsets.
The verifier visits 301, 689, 764, 372, 90, 19 and 1 subsets of sizes
one through seven. None outnumbers its hits.

## Integer upper certificate

Suppose 2,057 representatives existed. Adjoining mates gives $m=4114$
distinct words of weight five and minimum distance five. Any larger
family contains such a subfamily. The proof bounds ordered pairs
in this doubled code.

For words $x,y$, let $r$ count positions changing from GC to AT.
The same number change in the other direction. Let $j,t$ count
disagreements among the $u=5-r$ shared GC positions and $v=6-r$
shared AT positions. Distance is $2r+j+t$. There are 90 allowed
off-diagonal types.

### Positive semidefinite kernels

Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and write $(x)_i$ for a
falling factorial. The 62 entries of `PSD` weight the kernels

$$
 K_a(u,j)K_b(v,t)
 \sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2,
$$

taken as zero if $a>u$ or $b>v$. Each has nonnegative sum over
all ordered pairs including the diagonal.

Indeed, choose disjoint subsets of sizes $a,b$ and an ordered list
of $\ell$ ordered position pairs, all disjoint. A word's feature
is zero unless the subsets have classes GC and AT respectively.
Otherwise multiply their letter signs (positive for C or A, negative
for G or T) and the contrasts $g_p-g_q$ on the position pairs.
Summing products of two words' signs over subset choices gives
the two Krawtchouk factors. A positive contrast product uses one
shared GC and one shared AT position. A negative product uses one
class change in each direction. Choosing the negative slots and
assigning unused positions gives the sum above. Both orientations
contribute equally, so the Gram matrix is $2^\ell$ times the
kernel.

### Integer occupancies

Each of the six `OCC` patterns $(a,b,c,e)$ specifies exact letters
on $a$ GC and $b$ AT positions and just the class on another $c$ GC
and $e$ AT positions. All positions are disjoint. Two words share

$$
 H=\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{e}
$$

patterns, with impossible choices contributing zero. There are

$$
 P=\binom{11}a\binom{11-a}b\binom{11-a-b}c
 \binom{11-a-b-c}e 2^{a+b}
$$

bins and $L=mH(0,0,0)$ hits. The sum of $H$ over ordered pairs
is the sum of squared bin occupancies. For $L=qP+s$ with $0\le s<P$,
it is at least $(P-s)q^2+s(q+1)^2$. Moving one hit between two
bins differing by at least two decreases the sum of squares until
the occupancies differ by at most one.

### Disjoint balls and the contradiction

For each fixed $x$ form centers by flipping $p$ GC letters and $q$
AT letters within their classes. Use the six choices and positive
weights in `BALL`. Let $B(x,y)$ be the weighted count of those
centers within radius two of $y$. Each center is near at most one
codeword since the minimum distance is five. Thus the sum over
$y\ne x$ is at most the weighted number $B_0$ of centers.
The verifier enumerates 126 centers per type. Coordinate permutations
and within-class letter swaps allow the first word to be CCCCCAAAAAA
and put the changed positions first within each relevant group.
Letters changing class always disagree with the center.

Write $F$ for the weighted sum of PSD and occupancy kernels. Its
total is at least the weighted occupancy floor. Its diagonal is $A$.
The verifier maximizes $F-B$ over all allowed off-diagonal types,
calling the result $U$. Hence the total is at most
$m(A+B_0)+m(m-1)U$.

| Quantity | Exact value |
| --- | ---: |
| $A$ | 118752766035739637760 |
| $B_0$ | 11185462139998003200 |
| $U$ | 5623785859507200 |
| Occupancy floor | 629952488023148230026240 |
| Total ceiling | 629725287636974564259840 |
| Contradiction | 227200386173665766400 |

I found the support with a linear program and solved the equal-score
equations on 74 tight types by rational elimination, clearing
denominators. Only the integer inequalities are needed for verification.
I independently reproduced the gap by multiplying the sign polynomials,
recursing on the first contrast, counting center overlaps with binomial
coefficients and maximizing $(2q+1)L-q(q+1)P$ over integer $q$.

## Comparison and limits

All six rows use the reverse-complement condition and weight
$\lfloor n/2\rfloor$. I checked the doubled trial lists for all six.
Only the first row is submitted. A blank owhs cell means absent.

| n | d | GK 2010 | ASP 2012 | Survey XII | owhs | Checked trial | Rasool 2022 report |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 5 | 477 | 477 | 477 | 572 | 750 | 961 |
| 11 | 6 | 117 | 117 | 117 | 132 | 148 | 557 |
| 11 | 8 | 14 | 14 | 14 | | 15 | 23 |
| 10 | 5 | 176 | 210 | 210 | | 208 | 271 |
| 10 | 7 | 17 | 17 | 17 | 20 | 20 | 27 |
| 9 | 6 | 21 | 21 | 19 | | 22 | 36 |

The ranking uses the largest of GK, ASP, survey and owhs in each
row. The gain of 178/572 exceeds the other positive gains of 16/132,
1/14 and 1/21. This compares the witnesses checked here and leaves
open what other searches could find. The other rows reuse exploratory
work associated with #834, #838 and #844.

I checked the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=12).
Survey Table XII covers these cells. Table XIII starts at distance ten.
Earlier constructions include Smith, Aboluion, Montemanni and Perkins
([SAMP, 2011](https://doi.org/10.1016/j.disc.2010.03.005)).

I checked all 39 entries of
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The 36,696 listed words passed size, length, alphabet, weight and
uniqueness checks. Adding mates in all 22 RC entries gave
494,144,500 within-entry unordered distance checks.

[Rasool et al. (2022), Tables 3 and 4](https://mdpi-res.com/d_attachment/mathematics/mathematics-10-00845/article_deploy/mathematics-10-00845.pdf)
give the last column and a separate 27-word example for length ten
and distance seven. In that example 14 words have weight four and
13 have weight five. TGTAGCTACA is its own mate, and AGATCGACTG
and CGATGTACTG differ in three positions. That example fails the
present constraints. This leaves the distinct 961 figure unresolved.
The [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404 and I obtained no witness for 961.

## Overlap and credits

I checked changed paths across 762 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #851 and screened all 147 matching submission READMEs.
I found no submission claiming any of these six RC cells. The
length-eleven RC claims in #818, #811 and #821 concern distances
three, four and seven. #849 (mrcoven94-138) concerns ordinary
length twenty.

The code adapts the exchange verification of #844 and the
association-scheme and occupancy kernels of #838. The labeling,
independent set, center weights and dual here are specific to the
present cell. I credit the following contributions to this problem.

#848 (mrcoven94-137), #846 (mrcoven94-136), #844 (mrcoven94-135),
#840 (mrcoven94-134), #838 (mrcoven94-133), #837 (mrcoven94-132),
#836 (mrcoven94-131), #834 (mrcoven94-130), #833 (mrcoven94-129),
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

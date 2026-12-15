# 216 reverse-complement pairs of length ten at distance five

$$
\boxed{216\le A_4^{\mathrm{GC,RC}}(10,5,5)\le617}
$$

The 216 representatives improve on 210 in Aboluion–Smith–Perkins
Table 8 and Survey Table XII by **6 pairs (2.86%)**. They improve on
176 in the second Gaborit–King table by **40 pairs (22.73%)**.
The owhs collection has no RC entry here. Rasool et al. report a
larger value of 271 for which I could not verify a witness. The
percentages refer only to the named benchmarks. The maximum remains open.

## Reproduction

Run `python -I run.py` with Python 3.12. The first line gives the
parameters, all representatives in `words`, histograms indexed by
distance, exchange counts and the integer dual calculation. The last
line matches `claim.json`.

```json
{"interval": ["216", "617"]}
```

The prescribed offline Docker run with one CPU, image
`lts-biology-run:ba0c7bb96b07` and only `run.py` mounted read-only
took 3.618 seconds including startup. It printed 3,373 bytes. A
measured repeat on Python 3.12.16 produced identical bytes in
3.873 seconds. Peak process RSS was 18,560 KiB and the cgroup peak
was 14,221,312 bytes. Both `-O` and `-OO` exited 1 with empty stdout.
The verifier uses only standard-library integer arithmetic.

## Construction

Read bits from least significant to most significant. The class bit
$g_i$ and sign bit $s_i$ select letter $g_i+2s_i$ in ACTG, starting
at zero. A mate reverses both masks and flips every sign.

Let $H$ be the XOR span of 944, 891 and 252. For each of the 27
seeds $(g,s)$ in `SEEDS`, take the eight representatives
$(g,s\oplus h)$ for $h\in H$. The subgroup is closed under bit
reversal. Its seven nonzero elements have weights 5, 5, 5, 5, 6, 6
and 8. Thus each seed together with its mate generates a block of
16 words using sign translations and the reverse complement.

The earlier 208-pair trial discussed in #852 and #869 used a further
symmetry exchanging GC and AT. I dropped this requirement. I formed
all 12,288 internally valid blocks and linked two when some cross
distance was below five. This gave 20,722,688 edges. A tabu search
sampled blocks, favoring additions that displaced the fewest selected
blocks. After a stall it restarted from a random part of the best set.
The 27-block solution appeared at iteration 779,434 with seed 953.
Only the resulting seeds are needed to reproduce the proof.

The verifier checks length, alphabet and GC count on all 432 words,
checks uniqueness and compares every unordered pair directly. This
includes each word against its mate and both ways of comparing words
from different pairs. I separately checked the emitted list using
two binary masks and a population count.

| Distance | All unordered pairs | Own mates |
| ---: | ---: | ---: |
| 5 | 8,288 | 0 |
| 6 | 14,576 | 52 |
| 7 | 20,640 | 0 |
| 8 | 25,688 | 112 |
| 9 | 18,464 | 0 |
| 10 | 5,440 | 52 |
| Total | 93,096 | 216 |

## Exchanges without sign symmetry

No improvement can remove seven or fewer representative pairs.
The verifier enumerates the 119,424 possible pairs satisfying the
individual conditions. A weight-five mask cannot equal its reversal,
so one orientation suffices. For each outside pair, its neighborhood
consists of the selected pairs with a conflict. For each five-letter
half, `blocks` computes bitsets of words at distance at most zero
through four. Combining the two halves with total budget four finds
all conflicts. The two bits for a selected pair are then combined.

Suppose $S$ is a smallest mutually compatible set of outside pairs
whose neighborhood $B$ has size at most seven and $|B|<|S|$. Every
member of $B$ must touch at least two members of $S$, since otherwise
deleting the unique incident outsider preserves the improvement.
The incidence graph must also be connected, since otherwise one
component improves on its own.

There are 21,728 outsiders with at most seven conflicts. For each
neighbor of an outsider, some compatible second outsider must share
that neighbor while their combined neighborhood fits the budget.
Repeated filtering leaves 1,608, then 1,572, then 1,568 candidates.
The recursion starts with the least index in $S$. It branches on
all possible partners of a neighbor covered just once, or on all
adjacent extensions when every neighbor is covered twice or more.
The two necessary conditions guarantee a branch inside $S$ until
an improvement appears. The program checks 1,568 singletons, 8,443
pairs, 1,006 triples and 13 quadruples. No branch improves.

## Upper bound

Any 618 representatives would give $m=1236$ ordinary words after
including their mates. A larger set also contains that many pairs.
Apply the integer weights of #858 at this even cardinality. No
odd-cardinality correction is needed.

For an ordered pair $(x,y)$, let $r$ count changes from GC to AT.
There are also $r$ opposite changes. Write $u=v=5-r$ for the numbers
of shared GC and AT positions. Let $j,t$ count sign differences on
these respective positions. Off the diagonal, $2r+j+t\ge5$.

### Positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use falling factorials
$(x)_i$. Each association-scheme kernel in `PSD` is

$$
K_a(u,j)K_b(v,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2 .
$$

It vanishes if $u<a$ or $v<b$. Choose disjoint sets of $a$ GC and
$b$ AT positions, then a list of $\ell$ ordered pairs of further
positions, with all positions distinct. For a word with the prescribed
classes, multiply the signs on the two sets and the differences of
GC indicators on the ordered pairs. Use zero when a class requirement
fails. Treat these values as a feature vector over all choices.

In the inner product the sign sums give the two polynomial
coefficients. A position pair contributes $+1$ when joining shared
GC to shared AT, and $-1$ when joining opposite changes. Choosing
$i$ negative slots and assigning their positions gives the factorial
sum, with a further $2^\ell$ choices of orientations. Thus the kernel
is a Gram matrix divided by $2^\ell$, and its sum over ordered word
pairs including the diagonal is nonnegative.

### Occupancy and distance constraints

For each $(a,b,c,e)$ in `OCC`, use bins prescribing letters at $a$
GC and $b$ AT positions, and only the class at $c$ more GC and $e$
more AT positions. The kernel counts common bins,

$$
H(x,y)=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}e.
$$

Impossible selections contribute zero. The bin count is
$P=\binom{10}a\binom{10-a}b\binom{10-a-b}c\binom{10-a-b-c}e2^{a+b}$.
There are $mH(x,x)=qP+s$ hits with $0\le s<P$. Summing the kernel
gives the sum of squared occupancies, minimized by balancing them
as evenly as possible. This yields $(P-s)q^2+s(q+1)^2$.

Let $F$ combine both families using the positive integer multipliers.
Let $B=19353600$. Complementing every letter of $x$ without reversal
gives a center at distance $10-j-t$ from $y$. At most one word can
be within distance two of that center by the triangle inequality.
Maximize $F(x,y)-B[10-j-t\le2]$ over the 69 permitted off-diagonal
types to obtain $U$. Consequently the sum of $F$ is at most
$m(F(x,x)+B)+m(m-1)U$.

| Quantity | Integer |
| --- | ---: |
| Diagonal | 309,698,400 |
| Adjusted maximum $U$ | 40,800 |
| Weighted occupancy floor | 469,247,385,600 |
| Ceiling | 468,987,840,000 |
| Contradiction | 259,545,600 |

I reproduced this gap separately by enumerating sign subsets,
recursing on the first ordered pair and maximizing
$(2q+1)mH(x,x)-q(q+1)P$ over integer $q$ for each bin family.

## Benchmark checks

Only the first row is claimed. The trial column gives the largest
verified size available in this comparison, including the checked
owhs lists. The first row had the largest percentage gain over the
maximum of the four benchmark columns. This ranks the witnesses
found here and does not bound what other searches could achieve.

| n, d, w | GK 2010 | ASP 2012 | Survey XII | owhs | Trial | Rasool 2022 report |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 10, 5, 5 | 176 | 210 | 210 | absent | 216 | 271 |
| 10, 7, 5 | 17 | 17 | 17 | 20 | 20 | 27 |
| 8, 3, 4 | 528 | 528 | 528 | 560 | 560 | 617 |
| 8, 4, 4 | 128 | 128 | 128 | 136 | 136 | 148 |
| 8, 5, 4 | 28 | 28 | 28 | 30 | 30 | 42 |

I checked the second [Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
Table XIII starts at distance ten. Earlier work includes Smith,
Aboluion, Montemanni and Perkins [SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).

I checked all 39 entries of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The 36,696 listed words passed size, alphabet, length, GC and
distinctness checks. I included mates for all 22 RC entries and
checked 494,144,500 unordered distances across the 39 entries.

[Rasool et al., Table 3](https://mdpi-res.com/d_attachment/mathematics/mathematics-10-00845/article_deploy/mathematics-10-00845.pdf#page=18)
gives the last column. Their [code link](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. The separate 27-word example in Table 4 at
distance seven has 14 words of GC weight four and 13 of weight five.
One word, `TGTAGCTACA`, equals its mate. This rules out that example
under these constraints and leaves the 271 report unresolved.

## Overlap and credits

I checked the changed paths of 788 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #877 and screened all 155 matching submission READMEs.
I found no competing claim for these five RC entries. The matching
triples in #98 (sobrien032-1), #848 and #858 concern ordinary codes.

I credit #872 (mrcoven94-146), #871 (mrcoven94-145),
#869 (mrcoven94-144), #862 (mrcoven94-143), #860 (mrcoven94-142),
#858 (mrcoven94-141), #855 (mrcoven94-140), #852 (mrcoven94-139)
and #849 (mrcoven94-138). The search used the sign subgroup from
the earlier 208-pair exploration. The exchange verifier adapts
#852, and the upper verifier uses the dual from #858. The earlier
contributions to this problem include the following.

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

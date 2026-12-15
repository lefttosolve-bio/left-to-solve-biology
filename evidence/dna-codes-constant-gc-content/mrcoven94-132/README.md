# 11,520 ordinary constant-GC words at (10, 3, 5)

$$
\boxed{11{,}520\le A_4^{\mathrm{GC}}(10,3,5)\le17{,}797}
$$

This adds **898 words (+8.45%)** to 10,622 in the
[first Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html)
and **512 (+4.65%)** to the 11,008 obtained by doubling
[#820](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/820).
The optimum remains open. Only ordinary Hamming distance is required.

A separate [2022 RC report, Table 3](https://www.mdpi.com/2227-7390/10/5/845)
lists 5,914. That would imply 11,828 ordinary words if it satisfies
all the problem's conditions. I could not verify that figure. The
witness here falls 308 short of that comparison.

## Reproduction

Run `python -I run.py` in Python 3.12. The first JSON line includes
all 11,520 literal strings in sorted order, the parameters, pair
counts indexed by distance, exchange diagnostics and dual totals.
The second line matches `claim.json`.

```json
{"interval": ["11520", "17797"]}
```

The program uses only standard library integer arithmetic. No other
file, package, solver, network or random choice is needed. With only
`run.py` mounted read-only in the offline one-CPU Docker image
`lts-biology-run:ba0c7bb96b07`, the run took 4.150 seconds including
startup and printed 150,434 bytes. A repeat on Python 3.12.16 took
4.372 seconds, produced identical bytes and recorded 15,520 KiB
peak process RSS with `resource.getrusage`. Both `-O` and `-OO`
exited 1 with empty stdout.

## A construction from 18 seeds

Read bit zero at the left. The masks $g,t$ record membership in
CG and TG respectively. Letter $i$ is entry $2g_i+t_i$ of ATCG,
numbered from zero. For a ten-bit mask $t$, write $B(t)$ for the
XOR of the labels selected by $t$ in the following list.

```text
B = (1, 3, 15, 4, 9, 2, 12, 11, 13, 8)
```

A row $(g,z)$ contains every word with that GC mask and $B(t)=z$.
The verifier enumerates all 1,024 low masks and checks that each
of the 16 checksums has exactly 64 preimages.

Let $R$ advance positions cyclically within each block of five,
sending 4 to 0 and 9 to 5. The permutation $S$ below, indexed from
zero, satisfies $B(Rt)=S(B(t))$ on every mask.

```text
S = (0, 3, 12, 15, 9, 10, 5, 6, 2, 1, 14, 13, 11, 8, 7, 4)
```

For each seed in `SEEDS` use ten successive rows beginning with
the seed. If $g_H$ is $g$ restricted to positions 5 through 9,
the next row is

$$
(g,z)\longmapsto
\bigl(Rg\oplus1023,\ S(z\oplus B(g_H))\bigr).
$$

On the letters this toggles the low bit at GC positions in the
second block, rotates both blocks and exchanges the two classes
everywhere. Each step preserves pairwise distances, and exchanging
the classes preserves weight five at length ten. The verifier checks
return to each seed, 180 different GC masks and $180\cdot64=11520$
distinct words.

### Search and distance checks

I searched over permutations of four-bit checksums induced by
invertible binary linear maps, choosing ten distinct nonzero labels
in whole cycles. I grouped rows into orbits of the induced coordinate
permutation with optional class exchange and within-class swaps.
I discarded orbits with internal conflicts and sought compatible
unions by inserting an orbit, removing its conflicts and temporarily
blocking their return. For the selected solution I relabelled the
low mask by $t\mapsto t\oplus(g\mathbin{\&}262)$ to simplify the
orbit rule. The search is unnecessary for verification.

Within one row the nonzero distinct labels forbid differences of
weight one or two. Different masks can conflict only when separated
by a swap of positions $i,j$. Then the forbidden checksum differences
are $0,B_i,B_j,B_i\oplus B_j$, the four possibilities for a low
difference supported on the swap.

The verifier checks length, alphabet, exactly five G or C letters,
both recovered masks and uniqueness on the literal words.
For each string it compares every partner, one bit per partner.
For each position the mismatch bitset advances the masks for at
least one, two and three mismatches, updating the largest threshold
first. The third mask must contain exactly the other 11,519 words.

For a second count, distance is the weight of the bitwise OR of
the mask differences. Between two rows of checksums $z,z'$ each
low difference of checksum $z\oplus z'$ occurs 64 times. Within
one row each nonzero difference of checksum zero occurs 32 times
on unordered pairs. An independent C++ check compared the printed
strings character by character on all 66,349,440 unordered pairs
and reproduced the counts.

| Distance | Pairs |
| ---: | ---: |
| 3 | 307,840 |
| 4 | 1,237,760 |
| 5 | 3,757,440 |
| 6 | 9,885,440 |
| 7 | 16,178,560 |
| 8 | 18,460,800 |
| 9 | 12,462,720 |
| 10 | 4,058,880 |

### No improvement by deleting at most eight words

This part allows arbitrary individual additions. For an outsider
$y$ let $N(y)$ be its code neighbors at distance below three.
For a set $Y$ take the union $N(Y)$. For the same GC mask, enumerate
all low differences of weight below three with the required
checksum. Across masks use the four swap differences above.
Translations by the kernel of $B$ preserve the code and act
transitively on each outside row. Thus one list of relative offsets
per row suffices. All $252\cdot1024-11520=246528$ outsiders have
at least two neighbors.

If an improvement exists, take an inclusion-minimal compatible
set $Y$ of additions with $|N(Y)|<|Y|$ and $|N(Y)|\le8$. Every
proper subset has at least its own number of neighbors. Removing
any one addition shows that $|N(Y)|=|Y|-1$ and each deletion is
shared. For $y\in Y$ with $k$ neighbors, at least $k$ other members
must share a deletion with $y$. Indeed, those sharing none have
at least their own number of neighbors outside $N(y)$, so number
at most $|Y|-1-k$.

The verifier indexes the offsets by the code mask. Two offsets
to the same codeword determine the relative low difference by XOR.
For each candidate it tests that every deletion can be shared,
then recursively tries all compatible choices of $k$ sharing
words using at most $8-k$ additional deletions. Failure excludes
the candidate's entire row by symmetry. Starting with rows having
at most eight neighbors, successive counts are 2,642, 100, 60,
40, 20 and zero.

## Integer upper certificate

Assume $m=17798$ words. For an ordered pair let $r$ count GC positions
lost, equal to those gained. There are $u=5-r$ common GC and $v=5-r$
common AT positions. Let $j,t$ be their respective disagreement
counts. These three indices describe the pair up to coordinate
permutations and independent letter exchanges within each class
at each position. The distance is $2r+j+t$.

The association-scheme dual in `WEIGHTS` has 76 Gram terms and two
occupancy terms. I used a numerical linear program to locate the
support, solved the tight equations over the rationals and cleared
denominators. The exact check uses only the resulting positive
integers and tests every allowed pair type.

### Positive semidefinite terms

For key $(a,b,\ell)$ choose disjoint sets of $a$ GC and $b$ AT
positions. A feature vanishes if the word fails these prescriptions.
Otherwise multiply the signs of the low bits on the selected
positions, with zero giving $+1$ and one giving $-1$. On the unused
positions take an ordered list of $\ell$ disjoint unordered pairs.
For each pair $i<k$ multiply the feature by $g_i-g_k$.
Summing the outer products of all feature columns yields a positive
semidefinite matrix. Its sum over all ordered word pairs is a sum
of squares.

Write $(x)_s$ for a falling factorial and define
$$
K_a(u,j)=\sum_{i=0}^a(-1)^i\binom ji\binom{u-j}{a-i}.
$$
The signed selections contribute $K_a(u,j)K_b(v,t)$. A contrast
contributes $-1$ for a lost position paired with a gained position,
$+1$ for common GC paired with common AT, and zero otherwise.
Choosing the negative slots and assigning distinct endpoints gives
the entry
$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom{\ell}{i}
(r)_i^2(u-a)_{\ell-i}(v-b)_{\ell-i}.
$$
The entry is zero if $a>u$ or $b>v$.

### Occupancy terms

A pattern $(a,b,p,q)$ prescribes exact letters at $a$ GC and $b$ AT
positions and classes alone at another $p$ GC and $q$ AT positions.
The number matching both words is
$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{p}\binom{v-b}{q},
$$
zero if the exact selections cannot fit. Its ordered-pair sum is
the sum of squared pattern populations. There are
$$
B=\binom{10}a\binom{10-a}b\binom{10-a-b}p\binom{10-a-b-p}q2^{a+b}
$$
patterns and each word matches
$H=\binom5a\binom5b\binom{5-a}p\binom{5-b}q$.
Write $mH=Bk+s$ with $0\le s<B$. Moving a hit from a larger
population to one smaller by at least two reduces the sum of
squares. Thus the minimum is $(B-s)k^2+s(k+1)^2$.

| Pattern | Coefficient | B | H | k | s | Minimum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (1,3,0,2) | 66,769,920 | 201,600 | 50 | 4 | 83,500 | 3,977,100 |
| (3,3,0,0) | 193,536,000 | 268,800 | 100 | 6 | 167,000 | 11,847,800 |

The weighted sum over ordered pairs must be at least
**2,558,526,469,632,000**. The diagonal is 127,734,660,000.
All 84 types at distance at least three score at most 900,000,
with 81 attaining that value. Therefore the same total is at most

$$
m\cdot127734660000+m(m-1)\cdot900000
=2{,}558{,}497{,}384{,}080{,}000.
$$

The contradiction is 29,085,552,000. Every larger code has a
subset of size 17,798. An independent check enumerated the sign
choices and used a recurrence on the first contrast pair to
reproduce the entries and the gap.

## Choice of cell and comparison sources

I ranked the six trials by their ratio to the strongest of the
ordinary table, twice ASP, the verified owhs lists and twice the
open RC submissions or trials. This ranks the trials I found,
without asserting optimality across constructions. Only the
length-ten distance-three interval is submitted.

| Ordinary cell | GK with SAMP | Twice ASP | owhs ordinary | Twice owhs RC | Twice open RC | Trial |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (9,3,4) | 3,012 | 2,708 | 3,072 | 3,072 | none | 3,168 |
| (9,4,4) | 555 | 550 | 613 | 628 | 712 | 680 |
| (9,6,4) | 48 | 42 | 54 | none | 44 | 54 |
| (9,7,4) | 18 | 16 | none | none | 16 | 18 |
| (10,3,5) | 10,622 | 9,084 | none | none | 11,008 | **11,520** |
| (10,5,5) | 504 | 420 | none | none | 374 | 504 |

* The [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
  marks 504 with x for [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
  I checked SAMP numerically via that update. The
  [available text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
  describes Table 7 without exposing its numerical rows.
* I checked [Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
  of [Aboluion–Smith–Perkins (ASP, 2012)](https://doi.org/10.1016/j.disc.2011.11.021).
  I included doubles even where weight choices are allowed. Adjoining
  the reverse complements doubles a valid RC code because the map
  preserves weight and Hamming distance and all cross comparisons,
  including the self comparisons, meet the minimum.
* I verified all 39 entries in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
  I checked sizes, lengths, alphabets, weights and distinctness,
  covering 36,696 listed words and 494,144,500 unordered distance
  comparisons after adjoining the RC mates where applicable.
* [#820](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/820)
  claims 5,504 representatives and lists 187 at distance five.
  [#421](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421)
  closes the RC cell at (9,7,4) with eight. The new
  [#836](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/836)
  claims 356 at (9,4,4) and reports a trial of 22 at (9,6,4).
  Its 712 overtook my 680 before selection.
* [Rasool et al. (2022)](https://www.mdpi.com/2227-7390/10/5/845)
  give a smaller ordinary count in Table 1. The unverified doubles
  from RC Table 3, in the order above, are 3,654, 860, 72, 22,
  11,828 and 542. The [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
  returned HTTP 404. The 22 is impossible under the present rules
  by the argument below. That does not resolve the other rows.
  I excluded these RC reports from the verified comparison and
  make no claim to exceed them.

At length nine and distance three the checksum search gave 99
rows of 32, a 3.125% gain. At four I shortened the fifth position
of #833 at C and exchanged orbits under low translations by
0, 85, 187 and 238. At six I tried exchanges from owhs without
improvement. My two-point and occupancy calculation excluded
101, leaving a gap above 54. At length ten and distance five I
used the twelve-bit construction from #745 with rotation seed
744, shortened at the last position and punctured at the first.
For the remaining masks $x,y$ in generator order the class mask
$(x\mathbin{\&}119)\oplus(y\mathbin{\&}922)\oplus1$ gave 504.

The first-table 18 at (9,7,4) already meets the counting bound
implicit in #421. I checked 18 by rotating GTGGCATAA and GATTCTACC
cyclically, obtaining 135 pairs at seven and 18 at eight.
Six words agreeing at a position would require total distance
$15\cdot7=105$ on the eight remaining positions. Each position
has at least two agreeing pairs among six letters, allowing only
$8\cdot13=104$. Thus each position has at most five of each
letter. There are at most $9\cdot2\cdot5=90$ A or T slots, and
each word requires five. This gives 18 without a new closure.

## Prior submissions and credits

I screened changed paths for 748 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #836 and checked 140 matching submission READMEs. None
claimed ordinary (10,3,5). The checksum construction and verifier
build on #817 and #820. The dual and occupancy proof adapt #809,
#817 and [#833 (mrcoven94-129), ordinary (10,4,5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/833).
The following credits list prior problem submissions.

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
#552 (marko-vasic-1), #480 (Faisven22-1), #475 (mrcoven94-2),
#455 (brightburrow-1), #443 (Nyovelt-1), #421 (mrcoven94-1),
#396 (mv2sa-1), #371 (TaifengYi-1), #302 (pankajarm-1),
#98 (sobrien032-1), #60 (chambersmason-1).

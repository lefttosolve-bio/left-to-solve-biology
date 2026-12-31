# 736 ordinary constant-GC words at length nine and distance four

$$
\boxed{736\le A_4^{\mathrm{GC}}(9,4,4)\le1397}
$$

The 736 words improve the strongest verified comparison by **24 words
(3.37%)**. That comparison is the 712 words obtained by doubling
[#836](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/836).
The gain over the ordinary Gaborit–King entry is **181 words (32.61%)**.
This submission concerns one ordinary cell. Its maximum remains open.

There are 32,768 ways to assign the sign classes in this construction
on its fixed set of 46 GC masks. For the particular assignment given
here, deleting at most nine words and adding arbitrary words cannot
increase the size.

## Reproduction

Run `python -I run.py` under Python 3.12. The first JSON line contains
all 736 strings in `words`, the parameters, distance histogram, rank,
exchange statistics and integer bound. The second line matches
`claim.json`.

```json
{"interval": ["736", "1397"]}
```

The offline one-CPU Docker command with image
`lts-biology-run:ba0c7bb96b07` and only `run.py` mounted read-only
took 4.589 seconds including startup. It emitted 10,127 bytes.
An instrumented repeat on Python 3.12.16 took 4.451 seconds with
identical stdout, peak process RSS of 24,940 KiB and cgroup peak of
20,676,608 bytes. Both `-O` and `-OO` exited 1 with empty stdout.
All calculations in the verifier use standard-library integers.

## Construction

Arrange the nine positions as a three by three array in row order.
Read masks from the least significant bit. A class bit $g_i$ and a
sign bit $s_i$ select letter $g_i+2s_i$ of ACTG, indexed from zero.
Thus $g$ records the four GC positions.

The six bits of $P(s)$ are the three row parities followed by the
three column parities. Their sum is even. The upper left two by two
square of signs is free. After filling it, the remaining signs are
forced by the margins, with the two prescriptions at the bottom
right agreeing. Each even parity vector has 16 preimages.

For every $(g,z)$ in `ROWS` use all 16 words with $P(s)=z$. Any two
signs in this group differ on an array with even row and column sums.
A nonempty such array has at least four ones. Between groups, four
or more class changes suffice. A swap of two positions needs two
additional sign disagreements outside those positions.

I searched the graph on the $126\cdot32=4032$ groups. An edge
indicates a pair of words at distance below four. Common translations
by a zero-parity sign array act transitively in each group, so testing
one word against the other group suffices. I counted 1,110,816 edges.
A tabu search inserted a group while evicting as few selected
neighbors as possible, temporarily banning evicted groups. It
restarted from subsets of the best solution after stalls. With seed
555 it reached 46 groups at iteration 498,727. The search used the
coordinate order 0,2,4,1,3,5,6,7,8 to read out the grid from its
internal masks. Only the resulting 46 entries are required to verify
the claim.

The verifier checks the length, alphabet and weight of each output
word and compares all unordered pairs directly. A second check
encoded each emitted string by its GC and TG masks and counted the
bits of the OR of the two mask differences. Both gave these counts.

| Distance | Unordered pairs |
| ---: | ---: |
| 4 | 18,704 |
| 5 | 27,504 |
| 6 | 63,584 |
| 7 | 79,072 |
| 8 | 61,984 |
| 9 | 19,632 |
| Total | 270,480 |

## Counting assignments on the same masks

The first five parity bits determine the sixth. For masks differing
on a two-element set $h$, the possible sign differences are precisely
all preimages of the XOR of their parity vectors. For each of the 36
choices of $h$, `assignments` tests every sign difference and finds
the five-bit values $z$ for which every preimage $s$ satisfies
$|h\cup\operatorname{supp}(s)|\ge4$.

For each $h$ it collects the linear forms $v$ with $v\cdot z=1$
modulo two on that allowed set. It verifies the converse on all 32
values. Substituting the XOR of the two unknown group labels for $z$
gives 388 equations on 230 bits. Elimination with the right side in
bit zero checks consistency and gives rank 215. There are therefore
$2^{230-215}=32768$ distinct labeled codes of this form. Different
assignments change at least one entire group.

## Unrestricted exchanges

For each of the 63,776 outside words let its neighborhood consist of
the selected words within distance three. The program computes one
neighborhood per outside group and translates it by all 16 zero-parity
arrays. It keeps individual outsiders with at most nine neighbors.

Suppose a smallest compatible set of outsiders $S$ has neighborhood
$B$ with $|B|\le9$ and $|S|>|B|$. Every member of $B$ must have at
least two neighbors in $S$, since removing its sole neighbor from
$S$ would preserve the strict inequality. The incidence graph must
be connected, since one component would otherwise improve by itself.

The stable sort keeps groups contiguous. Translating the entire
exchange lets us start with the first word of its earliest group.
The search still permits every other individual word in that group.
At each step it covers a selected word hit just once if one exists.
Otherwise connectivity permits adding a word meeting the current
neighborhood. It tries every such compatible extension within the
budget, remembering visited sets per starting word. Any smallest
improvement would be reached. The search checked 2,487, 11,612,
9,840, 1,907, 267 and 8 sets of sizes one through six respectively.
None had fewer neighbors than members, and no larger set was reached.

## Upper certificate

Assume a code of size at least 1,398 and take $m=1398$ words.
For an ordered pair, let $r$ count GC positions changing to AT.
The same number change from AT to GC. Let $u=4-r$ and $v=5-r$.
Of the shared GC and AT positions, let $j$ and $t$ respectively
have different signs. Distance is $2r+j+t$.

### Association-scheme kernels

Use $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and falling factorials
$(x)_i$. A triple $(a,b,\ell)$ in `DUAL` specifies

$$
K_a(u,j)K_b(v,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Use zero if $a>u$ or $b>v$. For positivity, index coordinates of a
feature vector by disjoint sets of $a$ GC and $b$ AT positions,
and an ordered list of $\ell$ disjoint ordered pairs from the
remaining positions. Set a coordinate to zero when a class
requirement fails. Otherwise multiply the signs $(-1)^{s_i}$ on
the two sets and the differences $g_p-g_q$ on the pairs.

Summing feature products on the two sets gives the polynomial
coefficients. A nonzero pair product joins shared GC to shared AT
with positive sign, or opposite class changes with negative sign.
Choosing the $i$ negative slots and assigning distinct positions
gives the factorial sum. Each pair admits two orientations.
The displayed kernel is the Gram matrix divided by $2^\ell$.
Its total over all ordered word pairs is nonnegative.

### Integer occupancy

A quadruple $(a,b,c,e)$ specifies bins fixing exact letters at $a$
GC and $b$ AT positions and classes at $c$ additional GC and $e$
additional AT positions. The number of shared bins is

$$
H(x,y)=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}e.
$$

There are $P=2^{a+b}\binom9a\binom{9-a}b\binom{9-a-b}c
\binom{9-a-b-c}e$ bins. Write $mH(x,x)=qP+s$ with $0\le s<P$.
The kernel total is the sum of squared bin occupancies. Moving a
hit between bins differing by two or more lowers that sum when
the more occupied bin gives up the hit. Hence the minimum is
$(P-s)q^2+s(q+1)^2$.

Weight the 41 positive semidefinite terms and four occupancy terms
by their positive integer coefficients. The diagonal is 12,059,712,000.
The largest value over the 57 permitted off-diagonal types is zero.
The total is therefore at most 16,859,477,376,000. The weighted
occupancy floors require 16,862,230,425,600. This contradiction by
2,753,049,600 excludes 1,398 words without assuming any symmetry.

I independently obtained the same gap by enumerating sign subsets,
recursing on the first contrast pair and maximizing
$(2q+1)mH(x,x)-q(q+1)P$ over integer $q$ for each family of bins.

## Benchmark and scope

For a valid RC code, adding the mates doubles its size. The mate
map preserves distance and GC weight. The cross comparisons, including
each word against its own mate, give disjointness and the required
separation. All comparisons below refer to weight four.

| Source at length nine, distance four | Ordinary | RC | Ordinary from RC |
| --- | ---: | ---: | ---: |
| Gaborit–King with SAMP | 555 | 275 | 550 |
| Aboluion–Smith–Perkins, Table 8 | | 275 | 550 |
| Limbachiya–Rao–Gupta, Table XII | | 273 | 546 |
| owhs | 613 | 314 | 628 |
| #836 | | 356 | 712 |
| This certificate | 736 | | |

I used the [June 2010 Gaborit–King tables](https://rambutan.umassmed.edu/king/dnacodes.html)
for the numerical comparison with Smith, Aboluion, Montemanni and
Perkins [SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
The update marks SAMP improvements with x and credits 555 to GK.
The [available article text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
describes Table 7 without its numeric rows. I checked
[Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta (2016), Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
Table XIII starts at distance ten.

I checked both relevant lists in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json),
including all mates in the second list. I also reconstructed the
712 words of #836 from its 184 seeds. All three lists passed size,
length, distinctness, alphabet, GC and pairwise distance checks.

[Rasool et al. (2022), Table 3](https://www.mdpi.com/2227-7390/10/5/845)
report 430 RC representatives. If valid here these would imply 860
ordinary words. Their [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. I could not verify that figure and do not claim
to exceed it.

### PR audit

I checked changed paths across all 789 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #878 and checked the 156 matching submission READMEs at
their head commits. No ordinary claim covered this cell. #833 and
#837 mention ordinary trials of 642 and 680 under different claims.
#836 claims only the RC cell. I counted its full doubled size.

The following distances had no open claim for the corresponding
table at $w=\lfloor n/2\rfloor$. This includes entries already
marked optimal in GK. The last column restricts RC to the requested
search scope.

| Length | Ordinary, unclaimed | RC, unclaimed | RC, eligible |
| ---: | --- | --- | --- |
| 8 | 3, 6, 7, 8 | 3, 4, 5, 6, 7, 8 | 3, 4, 5 |
| 9 | 4, 6, 7, 8, 9 | 8, 9 | none |
| 10 | 6, 7, 8, 9, 10 | 7, 8, 9, 10 | 7 |
| 11 | 5, 6, 8, 9, 10, 11 | 9, 10, 11 | none |

I chose the largest verified percentage gain I found. The search
does not prove that no other cell admits a larger gain.

## Credits

The grid search uses sign translations related to #833. The
exchange argument adapts #878 (mrcoven94-147), which treats
$A_4^{\mathrm{GC,RC}}(10,5,5)$. The dual uses the ordinary
length-nine calculation from the work on #837 and the kernel
method of #836. I also credit #552 (marko-vasic-1), #443 (Nyovelt-1)
and the full series below.

#878 (mrcoven94-147), #872 (mrcoven94-146), #871 (mrcoven94-145), #869 (mrcoven94-144),
#862 (mrcoven94-143), #860 (mrcoven94-142), #858 (mrcoven94-141), #855 (mrcoven94-140),
#852 (mrcoven94-139), #849 (mrcoven94-138), #848 (mrcoven94-137), #846 (mrcoven94-136),
#844 (mrcoven94-135), #840 (mrcoven94-134), #838 (mrcoven94-133), #837 (mrcoven94-132),
#836 (mrcoven94-131), #834 (mrcoven94-130), #833 (mrcoven94-129), #831 (mrcoven94-128),
#830 (mrcoven94-127), #829 (mrcoven94-126), #827 (mrcoven94-125), #826 (mrcoven94-124),
#824 (mrcoven94-123), #823 (mrcoven94-122), #822 (mrcoven94-121), #821 (mrcoven94-120),
#820 (mrcoven94-119), #819 (mrcoven94-118), #818 (mrcoven94-117), #817 (mrcoven94-116),
#812 (mrcoven94-115), #811 (mrcoven94-114), #810 (mrcoven94-113), #809 (mrcoven94-112),
#808 (mrcoven94-111), #807 (mrcoven94-110), #806 (mrcoven94-109), #805 (mrcoven94-108),
#804 (mrcoven94-107), #803 (mrcoven94-106), #802 (mrcoven94-105), #801 (mrcoven94-104),
#800 (mrcoven94-103), #799 (mrcoven94-102), #797 (mrcoven94-101), #796 (mrcoven94-100),
#793 (mrcoven94-99), #792 (mrcoven94-98), #791 (mrcoven94-97), #790 (mrcoven94-96),
#789 (mrcoven94-95), #788 (mrcoven94-94), #785 (mrcoven94-93), #784 (mrcoven94-92),
#783 (mrcoven94-91), #782 (mrcoven94-90), #780 (mrcoven94-89), #779 (mrcoven94-88),
#777 (mrcoven94-87), #776 (mrcoven94-86), #774 (mrcoven94-85), #773 (mrcoven94-84),
#772 (mrcoven94-83), #770 (mrcoven94-82), #768 (mrcoven94-81), #767 (mrcoven94-80),
#766 (mrcoven94-79), #765 (mrcoven94-78), #764 (mrcoven94-77), #763 (mrcoven94-76),
#762 (mrcoven94-75), #760 (mrcoven94-74), #759 (mrcoven94-73), #758 (mrcoven94-72),
#756 (mrcoven94-71), #754 (mrcoven94-70), #753 (mrcoven94-69), #751 (mrcoven94-68),
#750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61), #741 (mrcoven94-60),
#740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57), #734 (mrcoven94-56),
#733 (mrcoven94-55), #732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52),
#728 (mrcoven94-51), #727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45), #718 (mrcoven94-44),
#717 (mrcoven94-43), #716 (mrcoven94-42), #715 (mrcoven94-41), #714 (mrcoven94-40),
#713 (mrcoven94-39), #712 (mrcoven94-38), #707 (mrcoven94-37), #705 (mrcoven94-36),
#704 (mrcoven94-35), #702 (mrcoven94-34), #701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #680 (mrcoven94-30), #677 (mrcoven94-29), #675 (mrcoven94-28),
#674 (mrcoven94-27), #672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21), #656 (mrcoven94-20),
#652 (mrcoven94-19), #650 (mrcoven94-18), #647 (mrcoven94-17), #646 (mrcoven94-16),
#640 (mrcoven94-15), #636 (mrcoven94-14), #630 (mrcoven94-13), #625 (mrcoven94-12),
#619 (mrcoven94-11), #614 (mrcoven94-10), #609 (mrcoven94-9), #598 (mrcoven94-8),
#595 (mrcoven94-7), #583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1).

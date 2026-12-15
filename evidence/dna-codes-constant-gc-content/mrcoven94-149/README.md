# 34 ordinary constant-GC words at length eleven and distance eight

$$
\boxed{34\le A_4^{\mathrm{GC}}(11,8,5)\le52}
$$

The construction adds **one word (3.03%)** to the verified 33 in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
It adds two words (6.25%) to the first Gaborit–King table. The
unrestricted maximum remains open. This submission claims a single
ordinary GC cell.

**34 is optimal among codes admitting a coordinate permutation of
order five.** The verifier checks this separately. Any larger code
must break every such symmetry. A published report of 23 reverse-
complement representatives would imply 46 ordinary words if valid
here. I could not verify that report. The comparisons below distinguish
it from the checked lists.

## Reproduction

Run `python -I run.py` with Python 3.12. No input file or dependency
outside the standard library is required. The first JSON line gives
the parameters, all 34 literal strings in `words`, the unordered
distance counts starting at distance zero, the integer dual totals
and the symmetry search counts. The last line matches `claim.json`.

```json
{"interval": ["34", "52"]}
```

The prescribed offline one-CPU run in `lts-biology-run:ba0c7bb96b07`
mounted only `run.py` read-only. It took 5.830 seconds including
startup and printed 901 bytes. An instrumented repeat under the same
limits on Python 3.12.16 took 5.874 seconds and printed identical bytes.
Peak process RSS was 68,540 KiB by `resource.getrusage` and cgroup
memory.peak was 65,478,656 bytes. Both `-O` and `-OO` exited 1 with
empty stdout. The verifier uses integer operations throughout.

## Lower bound

Rotate positions 1 through 5 and 6 through 10 one place to the left
simultaneously. Keep position 11 fixed. Include all distinct rotations
of each row.

| First block | Second block | Last letter | Orbit size |
| --- | --- | --- | ---: |
| GTGTA | GCCAA | A | 5 |
| ACTAC | TTGGC | A | 5 |
| TACGT | TCGAA | C | 5 |
| CCTTG | TCTCA | T | 5 |
| GGCAA | TGAGA | T | 5 |
| CGAAT | CTGTA | G | 5 |
| AAAAA | CCCCC | T | 1 |
| CCCCC | AAAAA | A | 1 |
| TTTTT | GGGGG | T | 1 |
| GGGGG | TTTTT | A | 1 |

I started with four fixed words. Each uses a different letter in
each block. I kept internally separated orbits of size five whose
words were all at distance at least eight from those four words.
For the last four rows above this left 13,440 orbits. Joining two
orbits when every cross distance was at least eight gave a graph in
which I found six mutually adjacent vertices.

The program regenerates the words, checks the rotations, alphabet,
lengths, weight and distinctness, then compares the strings directly
in all 561 unordered pairs.

| Distance | 8 | 9 | 10 | 11 |
| --- | ---: | ---: | ---: | ---: |
| Pairs | 400 | 95 | 42 | 24 |

## Unrestricted integer upper certificate

This uses the shortening argument of #455 and the signed kernel
of #862. Suppose 13 words agree on a specified C or G in a given
column. Deleting that column leaves length ten, GC weight four
and minimum distance at least eight.

For an ordered pair of shortened words let $r$ count GC positions
changing to AT. The reverse change has the same count. There are
$u=4-r$ common GC and $v=6-r$ common AT positions. Let $j,t$ count
different letters within these respective sets. The distance is
$2r+j+t$. Use the constant-GC association-scheme score

$$
F=(v-2t)+v+2(u-j).
$$

The first term is positive semidefinite. At each position map A to
1, T to $-1$ and C and G to 0. The dot product is $v-2t$, so the
ordered sum including the diagonal is a squared norm.

The other two kernels count common AT positions and twice the
common exact GC letters. Their ordered sums are sums of squared
occupancies. For $h=qb+s$ hits in $b$ bins with $0\le s<b$, the
minimum is $B(h,b)=(b-s)q^2+s(q+1)^2$. Moving a hit from a larger
bin to a smaller one reduces the sum whenever their counts differ
by at least two. There are 78 AT hits in ten bins and 52 GC hits
in twenty position-letter bins. Consequently

$$
\sum_{x,y} F(x,y)\ge B(78,10)+2B(52,20)=610+280=890.
$$

The diagonal score is 20. The program enumerates all 26 allowed
off-diagonal types and finds a maximum of four. The total is at
most $13\cdot20+13\cdot12\cdot4=884$, a contradiction. Each of
the 22 GC position-letter bins in the original code therefore has
at most 12 words. Every word hits five bins, so $5M\le264$ and
$M\le52$. No symmetry is assumed here.

## Exact result with an order-five coordinate permutation

An order-five permutation on eleven positions consists of one or
two 5-cycles and the remaining fixed positions. A lone cycle moves
fewer than eight letters. Invariance would force each word to be
constant on that cycle. Words with the same constant could differ
in at most six positions, giving at most four words in total.

With two cycles, relabel coordinates to obtain the rotation used in
the construction. Fixed words are constant on both blocks. Two of
them agreeing on the first block would differ in at most six
positions. Thus there are at most four fixed words. Every other
orbit has size five. Excluding seven mutually compatible nonfixed
orbits will prove the bound $6\cdot5+4=34$.

### Orbit list and distance tests

Encode the prefix of ten letters in base four, low digit first,
with ACTG represented by 0, 1, 2, 3. The low bit of each digit
indicates GC. A digit of an XOR is nonzero precisely at a mismatch.
The program visits all $4^{10}$ prefixes and retains the strict
minimum of each nonfixed orbit with the required weight and
internal separation. Distances to shifts one and two cover the
other two nonidentity shifts by symmetry.

There are 17,760 prefixes for each of A and T as the last letter,
and 13,440 for each of C and G. Compatibility requires at most
two prefix agreements when the last letters agree, or three when
they differ. Compare one representative with all five rotations
of the other. Simultaneous rotation preserves distance, so these
tests cover the entire pair of orbits.

For each possible five-letter query block, `masks` keeps bitsets of
prefixes matching in at most zero, one, two or three positions of
that block. It first counts exact matches, moving a bit up one
count whenever the letters agree. For a total budget $k$, take
the union over $i=0,\ldots,k$ of the intersections for budgets
$i$ and $k-i$ in the two blocks. Intersect over all five shifts.
The resulting neighbor sets are computed as needed and cached.

### Exhaustive cases

For the first chosen orbit, `roots` removes images under a common
nonzero multiplier of the indices modulo five, a relative shift,
block exchange, and independently swapping A with T or C with G
throughout either block. Each map preserves GC weight and distance
and sends rotation orbits to rotation orbits. The multiplier merely
changes the generator of the cyclic group. Hence a search starting
at each remaining root covers all possibilities. There are 34 roots
for final A and 28 for final C. Swapping within either class at the
last position is independent of these operations.

1. If at least three orbits end in one letter, normalize that letter
   to A or C. For every root enumerate all edges among its neighbors
   ending in the same letter. This gives 133 rooted triples for A and
   zero for C. The recursion attempts four more orbits with any last
   letters. It removes candidates in order and intersects the remaining
   list with each chosen neighborhood. Every possible extension has
   a first candidate in that order. No extension succeeds.
2. Otherwise the four counts must be 2, 2, 2, 1 in some order.
   At least one GC letter and one AT letter occur twice, so normalize
   these to C and A. Starting with a root ending in A gives 1,796
   choices of an A pair. The common neighbors give 10,499 extensions
   by a C pair. Six extensions by a further T or G pair survive.
   None has a common neighbor ending in the remaining letter.

These counts are visits after the stated reductions. They need
not count inequivalent codes. The calculation rules out seven
orbits even without requiring any fixed words.

## Comparison and scope

| Source at (11,8,5) | Ordinary | RC | Ordinary by doubling RC |
| --- | ---: | ---: | ---: |
| Gaborit–King including SAMP | 32 | 14 | 28 |
| Aboluion–Smith–Perkins, Table 8 | | 14 | 28 |
| Limbachiya–Rao–Gupta, Table XII | | 14 | 28 |
| owhs | 33 | | |
| #862 | | 15 | 30 |
| This certificate | 34 | | |

For a valid RC list, adjoining the reverse complements doubles
the size. The mate map preserves distance and GC weight, and
the required cross distances include every word against its
own mate. I reconstructed the 30 words of
[#862](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/862)
from its three seeds and checked their distances. I also checked
the owhs list at commit `e3b6ed8a4d1ba2efc7420401deca3061dd5dc853`.
The 33 distinct words have 407 pairs at distance eight and 121 at ten.

I used the [June 2010 Gaborit–King tables](https://rambutan.umassmed.edu/king/dnacodes.html)
for the numerical comparison with Smith, Aboluion, Montemanni and
Perkins [SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
The update marks SAMP improvements with x and lists 32 as a
lexicographic construction. I checked
[Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266#page=12).
Table XIII starts at distance ten.

[Rasool et al. (2022), Table 3](https://www.mdpi.com/2227-7390/10/5/845)
report 23 RC representatives at length eleven and distance eight.
Their [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. I could not check a list of 23 at weight five
and do not claim to surpass that figure.

### PR audit and selection

I checked changed paths across 795 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #884. Among 157 matching submissions, #862 treats the RC
cell, #455 uses 52 as an intermediate upper bound and #840 cites
the 33-word benchmark. None claims this ordinary cell. I used
the preceding audit's cached READMEs for unchanged head commits
and the supplied #880 reference.

The largest verified percentage gain I found in the requested set
was 1/33. This compares the constructions found in the search.
It does not establish which cell could yield the largest future
improvement. The other ordinary benchmarks included 1,120 at
length eight and distance three, 54 at length nine and distance
six, 44 at length ten and distance seven, and 1,848 and 472 at
length eleven and distances five and six. At length ten and
distance six, 152 exceeds twice the 73 in #838. The RC benchmarks
at length eight were 560, 136 and 30 for distances three through
five and at length ten the distance-seven benchmark was 20.

## Credits

I credit #880 (mrcoven94-148) for the ordinary $A_4^{GC}(9,4,4)$
audit and certificate format, #862 for its order-five analysis
of the RC problem and shortening dual, and #455 for the earlier
upper calculation. I also credit #552 (marko-vasic-1), #443
(Nyovelt-1) and the following series.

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

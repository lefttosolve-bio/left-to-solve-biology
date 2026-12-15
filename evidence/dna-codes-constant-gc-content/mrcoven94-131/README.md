# 356 reverse-complement representatives at length nine and distance four

$$
\boxed{356\ \le\ A_4^{\mathrm{GC,RC}}(9,4,4)\ \le\ 698}
$$

This single second-table result adds 42 representatives to the 314 in
owhs (+13.38%) and 81 to the 275 in Gaborit–King and ASP (+29.45%).
Rasool et al. report 430 in 2022. **356 falls short of that figure.**
The claim here is the certified interval and the improvement over the
named tables and explicit 2026 collection. The exact maximum remains open.

## Reproduce the certificate

Run `python -I run.py` with Python 3.12. The first JSON line contains
the 356 literal representatives in `words`, the parameters, two distance
histograms indexed from zero, local exchange counts and the upper
certificate. The second line matches `claim.json`.

```json
{"interval": ["356", "698"]}
```

Only Python standard library integers are used for the numerical checks.
All data are embedded. Optimization flags that disable assertions are
rejected. The search and the linear programming solver are unnecessary
for verification.

The final offline test under Python 3.12.16 used the one-CPU
`lts-biology-run:ba0c7bb96b07` image with only `run.py` mounted.
It took 11.388 seconds including startup and emitted 4,781 bytes.
A repeat with process accounting reproduced the output and measured
20,592 KiB peak RSS. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Start with the 184 strings in `SEEDS`. Apply reversal, letterwise
complement (A with T and C with G), and their composition to each seed.
Take the set of images including the seed. Twelve sets have size two
and 172 have size four. In each set retain exactly the strings smaller
than their reverse complements in Python's lexicographic order.
This gives $12+2(172)=356$ representatives.

### How I found the seeds

In temporary coordinates numbered 0 through 8, the mate operation
complements all letters and exchanges positions 0 through 3 with 4
through 7 in order, fixing the center position 8 under the permutation.
Reading the coordinates in order 0,1,2,3,8,7,6,5,4 gives the usual
reverse complement.

I grouped weight-four words into orbits under this mate operation,
letterwise complement and two position permutations. Their image
lists, giving the destination of each position from 0 to 8, are
`031247568` and `527416308`. I kept internally separated orbits
without fixed words of the mate operation. I joined two orbits by
a conflict edge when some cross distance was below four. The search
inserted an orbit, removed its conflicting neighbors and temporarily
barred removed orbits from returning. I used the net change in words
and randomized tie breaking. Eleven orbits gave 648 words, or 324 pairs.

I then allowed individual mate pairs to move. In each round I restricted
the search to the incumbent and outside pairs with few conflicts against
it, recomputing that pool after a round. The final set retains 264 of the
original 324 pairs and adds 92. It still admits letterwise complement
as a symmetry. The verifier needs only the final seeds.

### Direct check

The verifier reconstructs all mates, checks that taking a mate twice
is the identity, checks all lengths, letters and GC counts, and requires
712 distinct strings. It compares the letters at all nine positions for
each unordered pair of distinct strings. This includes every comparison
between a representative and any mate, including its own.

| Distance | Unordered pairs | Own mates |
| ---: | ---: | ---: |
| 4 | 14,956 | 0 |
| 5 | 32,484 | 120 |
| 6 | 53,344 | 0 |
| 7 | 75,664 | 72 |
| 8 | 58,080 | 0 |
| 9 | 18,588 | 164 |
| Total | 253,116 | 356 |

## Local optimality under up to seven deletions

Consider each outside pair $x$ of a word and its mate that satisfies
the self-distance condition. Let $H_x$ be the set of selected pairs
conflicting with it. For this enumeration the two bits of each letter
indicate membership in GC and in TG. XOR each bit plane separately and
count the ones in the OR to get distance. Reverse both planes and
invert the TG plane to take the mate. One orientation of $x$ against
both orientations of each selected pair suffices by the isometry.
The smaller packed word accounts for each pair once, even when the GC
mask is palindromic.

No $H_x$ is empty. Pairs with more than seven conflicts cannot enter.
For a proposed improving set of new, mutually compatible pairs, remove
only the union of their conflict sets. Join two new pairs if their
conflict sets intersect. Distinct connected components have disjoint
unions of conflicts, so some component must itself improve the size.

Starting with all individual conflict sets, `exchanges` repeatedly adds
an intersecting set by union, keeping at most seven indices. Every
connected component has an ordering in which each new set meets the
earlier union. Thus the search visits its union, including cases where
some sets add no new indices. For each visited union of size $s$, gather
all candidates whose conflicts are subsets of that union. If more than
$s$ survive, recursively try each candidate with its compatible
predecessors to test for a clique of size $s+1$. No test succeeds.

| Size | Outside pairs with this many conflicts | Distinct connected unions | Clique tests |
| ---: | ---: | ---: | ---: |
| 1 | 2 | 2 | 0 |
| 2 | 16 | 16 | 0 |
| 3 | 148 | 110 | 0 |
| 4 | 214 | 365 | 0 |
| 5 | 1,024 | 1,580 | 32 |
| 6 | 2,338 | 5,344 | 172 |
| 7 | 4,452 | 20,776 | 514 |

There are 22,458 other outside pairs with at least eight conflicts.
This calculation concerns the neighborhood of this particular code.

## Upper bound for any construction

If 699 representatives exist, choose 699 and include their mates.
The distance conditions and the isometry give $m=1398$ distinct words
of weight four and minimum distance four. The following integer dual
excludes this size, without assuming any symmetry of the witness.

For a pair of words let $r$ count positions changing from GC to AT.
There are also $r$ changes in the opposite direction. Put $u=4-r$ and
$v=5-r$. Let $j,t$ count mismatches among the $u$ common GC and $v$
common AT positions respectively. Distance is $2r+j+t$.

### Positive semidefinite terms

Use $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and falling factorials
$(x)_i$. Each triple $(a,b,\ell)$ in `COEFF` gives the kernel

$$
K_a(u,j)K_b(v,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2 .
$$

It is zero when $a>u$ or $b>v$. To see positive semidefiniteness,
index features by disjoint sets of $a$ GC and $b$ AT positions and
an ordered list of $\ell$ disjoint ordered pairs of remaining positions.
Require the indicated classes on the two sets, returning zero if
they fail. Multiply the letter signs (+1 on A,C and −1 on T,G)
on these sets by the product of $g_p-g_q$ over the ordered pairs,
where $g$ indicates GC membership.

In a feature inner product the two sets give the two polynomial
coefficients. A positive contrast product uses a common GC and a
common AT position. A negative one uses one change in each direction.
Choosing the $i$ negative slots and assigning unused positions gives
the falling factorials. Both orientations of each pair contribute
equally. The displayed kernel is therefore the Gram matrix divided
by $2^\ell$. Its sum over all ordered pairs including the diagonal is
nonnegative.

### Occupancy terms

A quadruple $(a,b,c,d)$ specifies exact letters on $a$ GC and $b$ AT
positions and class only on $c$ further GC and $d$ further AT positions.
All four sets are disjoint. The number of shared patterns is

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

There are $P=2^{a+b}\binom9a\binom{9-a}b\binom{9-a-b}c
\binom{9-a-b-c}d$ patterns. Total incidences are
$L=m\binom4a\binom5b\binom{4-a}c\binom{5-b}d$. The sum of the kernel
is the sum of squared pattern occupancies. Moving a hit from a larger
to a smaller bin when the difference is at least two strictly decreases
that sum. Writing $L=qP+e$ with $0\le e<P$ gives the lower bound
$(P-e)q^2+e(q+1)^2$ used by `collisions`.

### Integer comparison

I obtained a support by linear programming, then solved the active
equalities over the rationals and cleared denominators. The verifier
checks all 40 triple and four quadruple weights, the index ranges
and the score on all 57 triples with $0\le r\le4$, $0\le j\le u$,
$0\le t\le v$ and $2r+j+t\ge4$.

The diagonal score is 567,238,804,675,200. All allowed off-diagonal
scores are at most zero. The total score is therefore at most
792,999,848,935,929,600. The weighted occupancy floors require at least
793,129,340,963,957,760. The gap of 129,492,028,028,160 rules out 699
representatives. I independently recomputed the scores with polynomial
multiplication and a recurrence on the first contrast pair.

## Benchmark and overlap checks

All counts below are for the second table at weight four.

| n | d | Gaborit–King | ASP Table 8 | Survey XII | owhs | Rasool Table 3 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 3 | 528 | 528 | 528 | 560 | 617 |
| 8 | 4 | 128 | 128 | 128 | 136 | 148 |
| 8 | 5 | 28 | 28 | 28 | 30 | 42 |
| 9 | 3 | 1,354 | 1,354 | 1,354 | 1,536 | 1,827 |
| 9 | 4 | 275 | 275 | 273 | 314 | 430 |
| 9 | 5 | 67 | 67 | 65 | 75 | 121 |
| 9 | 6 | 21 | 21 | 19 | unavailable | 36 |

I used the second [Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html),
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005)
and [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021).
I checked an image of Table 8 and the [comparison by Mikhail Levit](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18).
In [The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=12),
Table XII covers these cells and XIII starts at distance ten.
I screened all 39 entries in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and checked the six relevant doubled word lists directly.

[Rasool et al. (2022), Table 3](https://www.mdpi.com/2227-7390/10/5/845)
reports larger numbers. I could not verify the 430-word list. The
separate example at length ten in Table 4 includes TGTAGCTACA, a
reverse-complement fixed point, as noted by #820. That issue does
not settle the length-nine claim.

Among my trials, 356 gave the largest percentage increase over the
stronger of owhs and the three earlier tables. Comparison searches
at length nine gave 83 at distance five and 22 at distance six.
Neither is a submission here. For length eight at distance five and
length nine at distance six I found feasible abstract pair counts for
62 and 46 doubled words respectively in the PSD and occupancy relaxation.
Those counts give no construction. The relaxation did not close either
cell.

I checked changed paths for all 747 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #835 and screened all 139 matching READMEs. I found no claim
for these seven RC cells. In particular #98 concerns ordinary (8,4,4)
and #60 and #302 concern ordinary (9,5,4). The RC entry in #421
has distance seven. The recent #833 and #834 concern length ten.

## Credits

The orbit search builds on the approach documented by owhs. The
verification and the kernel proof adapt #820 and #821. The exact
closure in #809 illustrates the integer occupancy argument. The
connected exchange test is related to #834. I credit #831
(mrcoven94-128) for the length-16 distance-three weight-eight RC work
and acknowledge the earlier contributions below.

#830 (mrcoven94-127), #829 (mrcoven94-126), #827 (mrcoven94-125),
#826 (mrcoven94-124), #824 (mrcoven94-123), #823 (mrcoven94-122),
#822 (mrcoven94-121), #821 (mrcoven94-120), #820 (mrcoven94-119),
#819 (mrcoven94-118), #818 (mrcoven94-117), #817 (mrcoven94-116),
#812 (mrcoven94-115), #811 (mrcoven94-114), #810 (mrcoven94-113),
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
#421 (mrcoven94-1), #552 (marko-vasic-1), #443 (Nyovelt-1).

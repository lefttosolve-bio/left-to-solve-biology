# 1,664 reverse-complement representatives at length nine and distance three

$$
\boxed{1664\le A_4^{\mathrm{GC,RC}}(9,3,4)\le 2412}
$$

This second-table witness adds 128 representatives (8.33%) to the
1,536 in owhs and 310 (22.90%) to the 1,354 in the three tables below.
The 3,328 words obtained by adjoining mates also exceed the ordinary
3,200-word example in #846. This submission claims only the RC cell.
The maximum remains open.

Rasool et al. report 1,827 for this cell. I could not verify that
figure. The percentages above refer to the named benchmarks.

## Reproduction

Run `python -I run.py` using Python 3.12. The first JSON line gives
the table, parameters, all 1,664 representatives in `words`, distance
histograms indexed from zero, exchange counts and upper certificate.
The final line matches `claim.json`.

```json
{"interval": ["1664", "2412"]}
```

Only `run.py` was mounted read-only in the prescribed offline one-CPU
Docker image `lts-biology-run:ba0c7bb96b07`. The run took 7.715 seconds
including startup and printed 20,507 bytes. A repeat with measurement
under Python 3.12.16 produced identical bytes in 6.402 seconds, with
14,080 KiB peak process RSS. Both `-O` and `-OO` exited 1 with empty
stdout. Verification uses only Python standard-library integer operations.

## Construction

Use temporary coordinates 0 through 8, bit zero first. A class mask
$g$ marks C or G, and a sign mask $t$ marks T or G. For a mask $t$,
let $B[t]$ be the XOR of the labels at its set bits.

```
B = (1, 2, 3, 4, 5, 8, 9, 14, 15)
P = (0, 3, 4, 1, 2, 7, 8, 5, 6)
S = (0, 1, 4, 5, 2, 3, 6, 7, 14, 15, 10, 11, 12, 13, 8, 9)
```

A row $(g,z)$ contains all words with class mask $g$ and $B[t]=z$.
Every row has 32 words since the labels span four binary dimensions.
Within a row any two signs differ in at least three places because the
labels are distinct and nonzero.

The key choice is the involution $P$ exchanging positions 1 and 3,
2 and 4, 5 and 7, and 6 and 8. It fixes position 0. Applying $P$ to
both masks, then toggling sign bit 0, sends a row to

$$
(g,z)\longmapsto(Pg,S[z]\mathbin{\mathrm{xor}}1).
$$

The program checks this identity on all 512 sign masks. Read positions
in order $1,2,5,6,0,8,7,4,3$ and toggle the last four signs. In these
coordinates $P$ reverses the order. Each exchanged pair has exactly one
sign toggled by the coordinate convention. Together with the change
at position 0, this gives the Watson-Crick reverse complement.

The 52 entries in `SEEDS` select one row from each of 52 disjoint
pairs. The verifier generates $52\cdot32=1664$ representatives,
checks their mates and confirms that all 104 class masks are distinct.

### Search

I adapted the row search of #846. I screened linear permutations of
the four-bit labels for an involution with four exchanged coordinate
pairs and one fixed position. The checksum shift must allow the
central letter to change sign. The displayed permutation and shift
meet this condition.

I joined two row pairs by a conflict if some two constituent words
had distance below three. Different class masks can conflict only if
they differ on a swap of positions $i,j$. The checksum difference
must then be one of $0,B_i,B_j,B_i\mathbin{\mathrm{xor}}B_j$, since
the sign differences must be confined to the swapped positions.
Different rows at the same mask conflict because every four-bit
value is a sum of at most two labels. Indeed, the set of nine labels
and its translate intersect in the 16-element space.

I repeatedly inserted a row pair with few conflicts, removing its
selected neighbors and temporarily barring their reinsertion. Random
tie breaking and restarts produced first 51 and then 52 pairs. The
search is unnecessary for verification.

## Direct distance check

The verifier checks length, alphabet, GC weight, distinctness and the
mate involution on all 3,328 words. It compares each representative
directly to its own mate. It also packs the printed letters into two
bit planes. The OR of the two plane differences marks exactly the
mismatching positions. Counting the set bits for every unordered pair
checks both orientations, including all cross distances.

| Distance | All unordered pairs | Own mates |
| ---: | ---: | ---: |
| 3 | 67,584 | 48 |
| 4 | 264,704 | 0 |
| 5 | 619,776 | 304 |
| 6 | 1,320,960 | 0 |
| 7 | 1,638,400 | 720 |
| 8 | 1,206,144 | 0 |
| 9 | 418,560 | 592 |
| Total | 5,536,128 | 1,664 |

I independently recomputed both histograms by comparing the printed
strings character by character after generating their mates.

## Exchange check

Even allowing changes that break RC symmetry, no deletion of at most
11 individual words from this doubled code permits more insertions
than deletions. This is a property of this construction only.

For an outside word let its hits be the selected words within distance
two. At the same class mask the possible sign offsets are all masks
of weight at most two with the required checksum difference. At a
swap they are the four offsets described above, filtered by checksum.
Every other class mask is too far away. The program checks all
61,184 outside words by rows. Hit counts range from two to eleven.

Consider an inclusion-minimal compatible set of insertions outnumbering
the union of its hits, with that union of size at most eleven. Every
hit must occur at least twice. Dropping the only insertion responsible
for a hit would otherwise retain an improvement. The incidence graph
must be connected since some component would otherwise improve alone.

Starting from one insertion, the recursion tracks all hits and those
covered once. If a hit is covered once, it branches over its other
attackers. Otherwise it branches over insertions sharing any current
hit. Connectivity guarantees such a choice for any proper nonempty
subset of a minimal improvement. It rejects incompatible additions
and branches exceeding the budget. Earlier sibling choices are skipped
in later siblings since a completion can take its earliest choice first.

Sign translations with checksum zero preserve the selected code and
act transitively within a row. All signs in a branch can be recorded
relative to its root. The inverse hit index recovers each candidate
by XOR with its offset from a known hit. Once no improvement contains
a root, that row and its mate can both be removed by symmetry.
The verifier eliminates all outside rows.

## Integer upper certificate

If 2,413 representatives existed, adjoining mates would give
$m=4826$ distinct words of weight four and distance at least three.
A larger code would contain such a subfamily. I use the ordinary
association-scheme dual from #846 on these words. The even size lets
us use the dual directly.

For an ordered pair of words let $r$ be the number of GC positions
lost, equal to the number gained. Write $u=4-r$, $v=5-r$ for the
numbers of shared GC and AT positions. Let $j,t$ be the disagreements
on those respective sets. Distance is $2r+j+t$.

### Positive semidefinite terms

Write $(x)_i$ for a falling factorial and put

$$
K_a(u,j)=\sum_i(-1)^i\binom ji\binom{u-j}{a-i}.
$$

For each triple $(a,b,\ell)$ in `PSD`, the kernel is zero when
$a>u$ or $b>v$. Otherwise its value is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i(r)_i^2
 (u-a)_{\ell-i}(v-b)_{\ell-i}.
$$

To see positivity, select disjoint sets of $a$ GC and $b$ AT
positions, then an ordered list of $\ell$ disjoint unordered pairs
of remaining positions. The corresponding feature is zero unless the
classes match the prescriptions. Otherwise multiply the letter signs
on the sets, positive for A or C and negative for T or G, and multiply
by $g_p-g_q$ for each pair $p<q$.

Summing products of features over the set choices gives the two
sign polynomials. A contrast product is positive for one shared GC
and one shared AT position, negative for a loss and a gain, and zero
otherwise. Selecting negative slots and assigning unused coordinates
gives the displayed sum. This Gram kernel has nonnegative total over
all ordered word pairs, equal to the sum of squared feature sums.

### Occupancy terms

A bin specifies exact letters on $a$ GC and $b$ AT positions. Each
of the two `OCC` kernels counts shared bins by
$\binom{u-j}a\binom{v-t}b$. The number of bins and total hits are

$$
P=\binom9a\binom{9-a}b2^{a+b},\qquad
L=m\binom4a\binom5b.
$$

The ordered-pair sum is the sum of squared integer bin counts.
For $L=qP+s$ with $0\le s<P$ it is at least
$(P-s)q^2+s(q+1)^2$. Moving a hit from a larger to a smaller
bin decreases the sum of squares whenever the counts differ by two
or more.

### Contradiction

Use the positive integer multipliers in `PSD` and `OCC`. Enumerating
the 63 allowed off-diagonal types gives a maximum score of zero.
The diagonal score is 508,354,560. The total score is therefore at
most $4826\cdot508354560=2453319106560$. The two weighted occupancy
floors alone give at least 2,453,548,769,280. The contradiction gap
is **229,662,720**. This proves the upper endpoint.

I independently checked the integer totals by enumerating sign
subsets, recursing on the first contrast and maximizing
$(2q+1)L-q(q+1)P$ over integer $q$ for each occupancy floor.

## Benchmarks and scope

All rows use the reverse-complement table. The checked column includes
the best witness I verified for each row, including the owhs baseline
where no trial surpassed it. A blank means no owhs entry. Only the
length-nine, distance-three row is submitted.

| n, d, w | GK 2010 | ASP 2012 | Survey XII | owhs | Checked | Rasool 2022 report |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8, 3, 4 | 528 | 528 | 528 | 560 | 560 | 617 |
| 8, 4, 4 | 128 | 128 | 128 | 136 | 136 | 148 |
| 8, 5, 4 | 28 | 28 | 28 | 30 | 30 | 42 |
| 9, 3, 4 | 1354 | 1354 | 1354 | 1536 | 1664 | 1827 |
| 9, 6, 4 | 21 | 21 | 19 | | 22 | 36 |
| 10, 5, 5 | 176 | 210 | 210 | | 208 | 271 |
| 10, 7, 5 | 17 | 17 | 17 | 20 | 20 | 27 |

The relative gain $128/1536=1/12$ exceeds the other positive
gain $1/21$. This compares the checked witnesses against the maximum
of the first four numeric columns. It does not establish optimality
of the search. I rechecked the 22-pair and 208-pair trials also
discussed in #862.

I used the second [Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
Table XIII begins at distance ten. Earlier work includes Smith,
Aboluion, Montemanni and Perkins
([SAMP, 2011](https://doi.org/10.1016/j.disc.2010.03.005)).

I checked all 39 entries in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
All 36,696 listed words passed the size, length, alphabet, weight and
distinctness checks. Including mates for the RC entries gave
494,144,500 within-entry unordered distances, all meeting their
respective thresholds.

[Rasool et al. (2022), Table 3](https://mdpi-res.com/d_attachment/mathematics/mathematics-10-00845/article_deploy/mathematics-10-00845.pdf#page=18)
reports the last column. The authors' [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. Their Table 4 example for $(10,7,5)$ includes
`TGTAGCTACA`, which equals its own reverse complement and fails the
self-distance test. That issue does not settle the separate report
of 1,827 at $(9,3,4)$. I found no verifiable list for that figure.

## Prior submissions

I checked changed paths for 778 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #867 and screened the 152 matching submission READMEs.
I found no competing claim for any of the seven RC cells. The
earlier ordinary claim for $(9,3,4)$ is #846.

I credit #862 (mrcoven94-143) for the length-eleven, distance-eight
RC certificate and comparison, #860 (mrcoven94-142), #858
(mrcoven94-141), #855 (mrcoven94-140), #852 (mrcoven94-139) and
#849 (mrcoven94-138). I adapted the checksum labels, row search,
exchange argument and integer dual from #846. The reflection,
central sign shift and 52 row pairs here give an RC-closed construction.
The following earlier submissions also contributed to this line of work.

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

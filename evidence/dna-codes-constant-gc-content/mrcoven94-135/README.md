# 83 reverse-complement representatives at length nine and distance five

$$
\boxed{83\le A_4^{\mathrm{GC,RC}}(9,5,4)\le183}
$$

This is one second-table result. The code adds **8 representatives
(10.67%)** to the 75 in the owhs collection and **16 (23.88%)** to
the 67 in both Gaborit–King and Aboluion–Smith–Perkins. The 83
representatives and their mates give 166 distinct words.

[#836](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/836)
already mentions a trial of 83 while claiming a different cell.
Here I give a separate witness, an exhaustive check of exchanges
removing up to seven pairs, and an integer proof excluding 184 pairs.
The exact maximum remains open. Rasool et al. report 121, which exceeds
83. I could not verify that count.

## Reproduce

Run `python -I run.py` with Python 3.12. The first JSON line gives
the parameters, all representatives in `words`, distance histograms,
the dual certificate totals and exchange counts. The last line matches
`claim.json`.

```json
{"interval": ["83", "183"]}
```

All arithmetic in the verifier uses integers. The search programs and
LP solver are unnecessary. The prescribed offline Docker command with
only `run.py` mounted took 11.197 seconds including startup and emitted
1,902 bytes. A second run in `lts-biology-run:ba0c7bb96b07` under
Python 3.12.16 reproduced the output and measured 30,276 KiB peak
process RSS. Both `-O` and `-OO` exited 1 with empty stdout.

## How the code was found

Number positions 0 through 8. I grouped weight-four words into orbits
under three isometries.

1. Reverse the word and complement all letters.
2. Move letters by the cycles (0 1 2) and (8 7 6).
3. Complement the eight noncentral letters. At the center interchange
   C and G, leaving A and T fixed.

I discarded orbits with a pair at distance below five. Two remaining
orbits conflict if any cross distance is below five. Starting with no
orbits, I inserted an orbit and removed all its conflicting neighbors,
favoring a large net gain with random tie breaking. Removed orbits
were temporarily barred from coming back. The search found thirteen
orbits of size twelve and two of size four, giving 82 mate pairs.

I then allowed individual mate pairs to move. Each round used the
current pairs and outside pairs conflicting with at most three to six
of them, varying the cutoff between rounds. I rebuilt that pool as the
solution changed. The final code retains 52 of the 82 original pairs.
Only the literal final representatives are needed for the certificate.

### Direct verification

The verifier checks the length, alphabet, weight and reverse-complement
involution for every word. It checks 166 distinct strings, then compares
all nine positions for every unordered pair. This covers ordinary
distances, all cross distances to mates and the 83 self comparisons.
The second column includes the third.

| Distance | Unordered pairs | Own mates |
| ---: | ---: | ---: |
| 5 | 3,282 | 24 |
| 6 | 2,816 | 0 |
| 7 | 2,894 | 18 |
| 8 | 3,934 | 0 |
| 9 | 769 | 41 |
| Total | 13,695 | 83 |

### Exchange check

For an outside pair $x$, let $H_x$ be the set of selected pairs
conflicting with it. The low nine bits mark GC positions and the
high nine bits mark T or G. Reversal reverses both planes, and
complement inverts the high plane. Distance is the population count
of the OR of the two plane differences. By isometry one orientation
of $x$ against both of each selected pair suffices.

The verifier enumerates all masks of weight four. It keeps the smaller
of a GC mask and its reversal. For a palindromic mask it breaks the tie
by the packed word. After removing selected pairs and pairs too close
to their own mates, 30,925 outside pairs remain. None has zero conflicts.
Of these, 9,498 hit at most seven selected pairs.

An improvement requires mutually compatible outside pairs whose number
exceeds the size of the union of their hit sets. Choose such a family
minimal under inclusion. Each displaced pair must be hit twice or more,
since dropping its sole attacker would preserve the improvement.
The family is connected by shared hits, since otherwise some component
would already improve.

For each candidate and each of its hits, require another compatible
candidate sharing that hit with union size at most seven. Repeating
this filter leaves 2,544 and then 2,540 candidates. No member of a
minimal improvement can disappear. The verifier tries each possible
least index as a seed. When a hit is covered once, it branches over
candidates covering that hit. When all hits are covered at least twice,
it branches over candidates meeting the union. Connectivity guarantees
such an extension for a proper subset of a minimal improvement.
The recursion checks compatibility and the union limit on each step
and memoizes the chosen index set. It visits 2,540, 36,262, 23,966,
4,272, 314, 2 and 0 subsets of sizes one through seven respectively.
No visited set beats its hit count. This rules out improvements by
deleting up to seven pairs from this specific code.

## Upper certificate

Suppose 184 representatives exist. Include their mates. The RC conditions
and isometry give $m=368$ distinct weight-four words of minimum distance
five. Any larger family also contains such a subfamily.

For two words let $r$ count the GC positions of the first that are AT
in the second. The reverse change occurs $r$ times. Among the $u=4-r$
common GC and $v=5-r$ common AT positions let $j,t$ count mismatches
respectively. Distance is $2r+j+t$. Define

$$
H(x,y)=\binom{u-j}{3}.
$$

This counts triples of positions on which the two words have the
same three GC letters. Each diagonal entry is four.

### Five centers per word

For each $x$, leave all four GC letters unchanged and complement
four of the five AT letters. The five choices give five centers.
Let $B(x,y)$ count centers within distance two of $y$. The radius-two
balls about different codewords are disjoint, so for each fixed $x$,

$$
\sum_{y\ne x}B(x,y)\le5.
$$

For every allowed pair, $H(x,y)\le B(x,y)$. The verifier checks all
48 allowed triples. By permuting coordinates and interchanging C with G
or A with T independently in each coordinate, the first word can be
taken as CCCC followed by five As. Within each class the changed
positions can be put first. The actual letter at a change of class
cannot affect the comparison to any center. This justifies the
canonical second word used for each triple.

One can also see the inequality directly. If all four GC letters
agree then all five AT letters differ and all five centers work.
If exactly three GC letters agree and the GC masks coincide, at
least four AT letters differ. Flip four of those. If the masks
differ, one position changes class each way and at least three of
the four common AT letters differ. Flip the differing common AT
letters and if necessary the AT position changing class. This gives
a center with only the two class changes left.

### Association scheme and occupancy

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use falling factorials
$(s)_i$. The association-scheme kernels used here are

$$
P_{a,\ell}=K_a(u,j)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(v)_{\ell-i}(r)_i^2,
$$

with value zero when $a>u$. For a Gram representation choose $a$
GC positions and an ordered list of $\ell$ ordered pairs, with
all positions disjoint. The feature is zero unless the chosen GC
positions have the required class. Otherwise multiply their signs
(+1 for C and −1 for G) and the contrasts $g_p-g_q$ on the pairs,
where $g$ indicates GC membership. Summing products of the signs
gives $K_a$. A positive contrast product uses a common GC and a
common AT position. A negative product uses a change in each
direction. The choice of negative slots and the assignments of
unused positions give the displayed sum. The two orientations of
each pair give an overall factor $2^\ell$. Hence each kernel is
positive semidefinite.

The nine positive integer weights in `PSD` give a kernel $P$.
The verifier checks on every pair type, including the diagonal,

$$
P=10080H-240.
$$

Its sum over ordered pairs is nonnegative. Together with the ball
bound this already gives $m^2/42\le\sum H\le9m$, or at most 189
representatives.

Integer occupancies sharpen this. There are $\binom93 2^3=672$
patterns specifying three GC positions and their letters. The
occupancies sum to $4m=1472$. Their squares sum to $\sum H$ over
ordered pairs including the diagonal. Moving one hit from a bin
to another with at least two fewer hits decreases the sum of squares.
Thus the minimum is $544\cdot2^2+128\cdot3^2=3328$. This alone
contradicts $9m=3312$.

For a single integer dual the verifier scores ordered distinct pairs by

$$
P+6\cdot10080H-7\cdot10080B.
$$

Each score is at most $-240$. Subtracting the known diagonals from
the PSD and occupancy bounds gives the following incompatible totals.

| Bound on the sum | Value |
| --- | ---: |
| Lower from PSD, occupancies and the five centers | −32,328,960 |
| Upper from all 48 allowed types | −32,413,440 |
| Contradiction | 84,480 |

I also recomputed the polynomial by multiplication and the contrasts
by conditioning on the first ordered pair. An independent check against
all 60,976 weight-four words at distance at least five from the fixed
first word confirmed the maximum score.

## Comparison and scope

All entries below count RC representatives with GC weight four.
The final column is a separate report. Only the row with 83 in
this submission is claimed.

| n | d | GK 2010 | ASP 2012 | Survey XII | owhs | Trial | Rasool 2022 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 3 | 528 | 528 | 528 | 560 | 544 | 617 |
| 8 | 4 | 128 | 128 | 128 | 136 | 134 | 148 |
| 8 | 5 | 28 | 28 | 28 | 30 | 30 | 42 |
| 9 | 3 | 1,354 | 1,354 | 1,354 | 1,536 | 1,376 | 1,827 |
| 9 | 5 | 67 | 67 | 65 | 75 | 83 | 121 |
| 9 | 6 | 21 | 21 | 19 | absent | 22 | 36 |

I checked the second [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=12).
Survey Table XII covers the six cells. Table XIII begins at distance ten.
Earlier work includes Smith, Aboluion, Montemanni and Perkins
([SAMP, 2011](https://doi.org/10.1016/j.disc.2010.03.005)).

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The 36,696 listed words passed size, length, alphabet, weight and
distinctness checks. Including mates for all 22 RC entries, I checked
494,144,500 unordered distances within entries.

[Rasool et al. (2022), Table 3](https://www.mdpi.com/2227-7390/10/5/845)
reports 121 for this cell. The [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. Their separate example in Table 4 includes
`TGTAGCTACA`, its own reverse complement. That example fails the
self-distance rule, which leaves the distinct claim of 121 unresolved.

I checked the doubled lists for all six trials. The largest percentage
increase I found over the maximum of GK, ASP, the survey and owhs was
8/75. The other positive gain was 1/21. This compares the searches
performed here and does not establish the best possible improvement.

## Overlap and credits

I reviewed changed paths across 755 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #843 and screened all 143 matching READMEs. I found no
submission claiming these six RC cells. #60 and #302 concern ordinary
GC at (9,5,4), and #98 concerns ordinary GC at (8,4,4).
The RC claims of #836 and #421 have distances four and seven.
#840 (mrcoven94-134) proves the ordinary GC interval [84, 275]
for (11,7,5).

The orbit search builds on the owhs approach. The exchange procedure
and integer kernels adapt #838 (mrcoven94-133) and #836 (mrcoven94-131).
The five-center argument and coefficients above are specific to this
certificate. I also credit #837 (mrcoven94-132) and the earlier work
in this series.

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

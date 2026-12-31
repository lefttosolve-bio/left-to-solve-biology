# 84 ordinary constant-GC words at length 11 and distance 7

$$
\boxed{84 \le A_4^{\mathrm{GC}}(11,7,5) \le 275}
$$

The 84 words improve on 75 in the first Gaborit–King table by
**12%**, on 80 in the owhs collection by **5%**, and on twice
the 41 representatives in [#821](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/821)
by **2.44%**. The exact maximum is open. This is a single ordinary
GC claim. No reverse-complement condition is imposed.

[#822](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/822)
already mentioned an 84-word trial while claiming a different cell.
Here I give the explicit witness and a further result. Among codes
containing four complete 20-word orbits of the signed rotation below,
**84 is optimal even when all other words may be chosen individually**.
Of the 2,560 completions of size 84, this witness is one of 64 minimizing
the number of pairs at the minimum distance.

There is an unresolved comparison with a [2022 report, Table 3](https://www.mdpi.com/2227-7390/10/5/845).
Its 59 RC representatives would imply 118 ordinary words if valid
under these rules. I could not verify the list and make no claim of
beating that figure.

## Reproduction

Run `python -I run.py` using Python 3.12. The first stdout line is JSON
containing the table, parameters, all 84 literal strings in `words`,
unordered pair counts indexed by distance, the four-orbit enumeration
and the dual totals. The last line matches `claim.json`.

```json
{"interval": ["84", "275"]}
```

The prescribed one-CPU offline Docker run in
`lts-biology-run:ba0c7bb96b07` mounted only `run.py` read-only.
It took 9.204 seconds including startup and printed 1,809 bytes.
A repeat on Python 3.12.16 with `resource.getrusage` took 10.620
seconds, measured 77,412 KiB peak process RSS and produced identical
bytes. Both `-O` and `-OO` exited 1 with empty stdout.

## Lower certificate

Number positions 0 through 10 from the left. Keep position 10 fixed,
rotate the first ten one place to the right and swap A with T or C
with G on the letter crossing from 9 to 0. Denote this operation by
$R$. It preserves length, GC weight and Hamming distance. Ten steps
swap the letters in their respective classes at all ten moving
positions. Twenty steps restore the word.

Take the stated number of consecutive iterates starting at each seed.

| Seed | Period |
| --- | ---: |
| `GATCTGGTTAG` | 20 |
| `GCGTCTTTAAC` | 20 |
| `GGAGGTCATAT` | 20 |
| `CGTGGGATAAA` | 20 |
| `GACTGACTGAA` | 4 |

The verifier checks the return times, length 11, alphabet, exactly
five C or G letters, and distinctness. It counts mismatches directly
on the strings for all 3,486 unordered pairs. A second check packs
each word as $g+2^{11}t$, where $g$ selects C and G and $t$ selects
T and G. The OR of the two mask differences has one bit per mismatch.
A separate C++ pass counted shared one-hot letter bits on the emitted
words and reproduced the histogram.

| Distance | 7 | 8 | 9 | 10 | 11 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pairs | 1,020 | 1,220 | 580 | 426 | 240 |

## Exhaustive check with four full orbits

I started from the signed-rotation search of #822. I enumerated all
sets of four compatible full orbits, allowed arbitrary extra words
and ranked the largest completions by their number of distance-seven
pairs. An initial pass without symmetry reduction gave the same
residual counts and distribution of distance-seven pairs as the
faster enumeration in the verifier.

The $\binom{11}{5}2^{11}=946176$ weight-five strings split into
47,312 orbits. There are 5,040 of size 20 passing the internal distance
test. Testing one representative against the rest suffices by applying
a common power of $R$ to any pair. For the same reason an outside
orbit is compatible with a full orbit precisely when its representative
is at distance at least seven from each member of the full orbit.
An internally invalid outside orbit can still supply individual words.

The helper `filter_rows` works with one bit per representative. After
each position, its five bitsets mark at least one through five matches
with the current word. Updating in descending order counts the position
once. Five matches forbid the representative. Intersecting the survivors
for every member of a full orbit gives its compatible neighbors.

Restricting to earlier full neighbors and descending through their
intersections lists every compatible four-orbit core once. There are
27,072. To reduce repeated work, the verifier partitions them into 423
classes under five explicit isometries.

* Swap C and G in the first ten positions.
* At position 10, swap A and T, or separately swap C and G.
* For $s=3$ or $19$, send position $i<10$ to $si\bmod 10$ and flip
  the within-class bit if $\lfloor si/10\rfloor$ is odd. The last
  position stays fixed.

Each transformation permutes coordinates and swaps letters only within
their classes. The program checks the induced permutation on all full
orbits using every member. Closing under these permutations gives
equivalent extension problems, preserving the distance histogram.
The program weights each representative by the exact size of its class.

For each representative, intersect the four compatibility masks on
**all** orbits. Expand every remaining bit into its individual words.

| Individually eligible words | Cores |
| ---: | ---: |
| 0 | 25,472 |
| 4 | 1,536 |
| 8 | 64 |

No remaining bit represents another valid full orbit. The verifier
tests every five-subset of the eligible words and finds a conflicting
pair in each. It tests all four-subsets for compatibility and counts
distance-seven pairs in every successful completion. Since there can
be no fifth full orbit, every completion has a unique four-orbit core.
This proves the restricted maximum and the minimum count of 1,020
among its maximizers. The following upper bound applies without
any symmetry assumption.

## Association-scheme dual for the unrestricted cell

Suppose $m=276$ distinct words exist. For an ordered pair, let $r$
be the number of GC positions lost, also the number gained. There are
$u=5-r$ common GC and $v=6-r$ common AT positions. Let $j,t$ count
disagreements within those two sets. These indices describe a pair up
to coordinate permutations and independent swaps within the two letter
classes at each position. The distance is $2r+j+t$.

The two-point certificate combines 15 positive semidefinite kernels
and four exact pattern counts. I checked the support with a numerical
linear program and used the integer coefficients from the length-11
trial behind #822. Only their signs and the exact resulting inequalities
matter. The verifier uses no numerical optimization.

### Gram matrices

For a key $(a,b,\ell)$ in `PSD`, choose disjoint sets of $a$ prescribed
GC positions and $b$ prescribed AT positions. A feature is zero unless
the prescriptions hold. Otherwise multiply the signs $(-1)^{t_i}$
of the within-class bits on these positions. On the unused positions
choose an ordered list of $\ell$ disjoint unordered pairs. Multiply by
$g_i-g_k$ for each such pair $i<k$. The kernel sums products of the
same feature on two words over all choices. Its total on ordered word
pairs is a sum of squares.

With $(z)_h$ the falling factorial and
$K_a(u,j)=\sum_i(-1)^i\binom ji\binom{u-j}{a-i}$, the entry is zero if
$a>u$ or $b>v$. Otherwise it equals

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The first factors count selected signs by the number of disagreements.
A nonzero contrast joins either common GC to common AT, giving $+1$,
or a lost GC to a gained GC, giving $-1$. Choosing the $i$ negative
slots and assigning distinct endpoints gives the displayed sum.

### Integral occupancy

All `OCC` keys have the form $(a,b,0,0)$ with $a+b=3$. Choose
$a$ GC and $b$ AT positions and specify each letter exactly. The
number of shared patterns is $\binom{u-j}a\binom{v-t}b$. Its total
over ordered word pairs is the sum of squared bin occupancies.
There are $P=2^{a+b}\binom{11}a\binom{11-a}b$ bins receiving
$L=m\binom5a\binom6b$ hits. For $L=qP+s$, $0\le s<P$, the sum
of squares is at least $(P-s)q^2+s(q+1)^2$. Moving a hit from a bin
to another with at least two fewer hits strictly decreases the sum.

The weighted occupancy minima alone give **1,937,779,200**.
The program checks positive integer weights and evaluates the
combined score on the diagonal and all 63 possible off-diagonal
types at distance at least seven. The diagonal score is 3,641,040
and the largest off-diagonal score is 12,240. Thus the total is at most

$$
276\cdot3641040+276\cdot275\cdot12240=1933943040.
$$

The contradiction has gap 3,836,160. Every larger code would contain
a 276-word subset. An independent check using polynomial multiplication
for the signs, recursion on the first contrast and integer supporting
lines for the squares reproduced the gap. All certificate computations
are exact integers, with zero rounding error.

## Benchmark audit and cell selection

I ranked the five ordinary trials against the largest of the specified
same-cell comparisons. Only distance seven at length eleven improved
that maximum. These searches do not establish a global ranking of
all possible constructions.

| Ordinary cell | First GK including SAMP | Twice ASP | owhs ordinary | Twice owhs RC | Twice open RC claim or trial | Best size checked |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (13,4,6) | 109,824 | 54,752 | none | none | 109,824 | 109,824 |
| (11,5,5) | 1,848 | 954 | none | 1,144 | 1,144 | 1,848 |
| (11,6,5) | 472 | 234 | none | 264 | 296 | 472 |
| (11,7,5) | 75 | 74 | 80 | none | 82 | **84** |
| (11,8,5) | 32 | 28 | 33 | none | 30 | 33 |

The [Gaborit–King tables of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
mark 472 with the x credit for [Smith, Aboluion, Montemanni and Perkins
(SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005). I checked
SAMP numerically through that update. The [available article text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
describes Table 7 but omits the numerical rows.

For [Aboluion, Smith and Perkins (ASP, 2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I checked [Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [The Art of DNA Strings, Table XII](https://arxiv.org/pdf/1607.00266#page=12).
I included the comparisons even where weight may vary. For a valid RC
code at this weight, adjoining all reverse complements doubles its size.
The map preserves GC weight and distance, and the cross distances,
including to each word's own mate, guarantee disjointness and separation.

I checked all 39 entries in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
There were 36,696 listed words. Checks covered lengths, alphabet,
weights, uniqueness, sizes and distances. Including mates in the 22
RC entries gave 494,144,500 unordered comparisons within entries.

I checked changed paths for 750 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #838 and screened the 142 matching submission READMEs.
None claimed these five ordinary cells. The length-13 RC comparison
is [#716](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/716).
At length eleven I included the 572, 41 and 15 from #821 at distances
five, seven and eight and the 148 at six reported by
[#834](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/834)
and [#838](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/838).
Only the 41 was the primary claim for that length and those distances.

At length 13 I checked the two checksum arrays of #716. Each mask has
64 low-bit choices, zero-syndrome nonzero low differences have weight
at least four, and no swap of GC positions permits a low difference
with union weight below four. This gives 109,824, tying the first table.
At length 11 and distance five I checked the five shifts of
$(1,2,2,0,3,3,1)$ as checks over the field with $2^2=2+1$ in binary
label notation. At six I shortened the additive parents with rotating
masks 744 and 2634 used in #817. Both reached 472. At seven I also tried retaining just three full signed orbits.
For each retained core I formed the graph of individually eligible
words, joined pairs at distance at least seven and searched for a
25-clique with greedy coloring to prune branches. I found no such
completion. At eight I checked the 33-word owhs list and tried the
same approach with two ordinary cyclic orbits of length eleven,
seeking 12 additional words. These extra searches were exploratory.
Only the four-orbit result at seven is certified by the verifier. The two-point calculation excluded 56, and the shortening
argument in #455 gives an upper bound of 52. I did not close that cell.

### Other reported counts

[Rasool et al. (2022), Table 3](https://www.mdpi.com/2227-7390/10/5/845)
lists 961, 557, 59 and 23 RC words for length eleven and distances five
through eight. These would double to 1,922, 1,114, 118 and 46 if the
lists meet the problem's conditions. The [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. As #838 notes, the separate length-ten example in
Table 4 includes the self-reverse-complement word `TGTAGCTACA` and
two words at distance three, `AGATCGACTG` and `CGATGTACTG`, despite
a stated distance of seven. That example does not settle the length-eleven
numbers. The 84 words here fall 34 short of twice the unverified 59.

## Credits

The signed rotation and integer dual build on the comparison work for
#822. The enumeration here allows every possible individual completion
of four full orbits. The bitset checks draw on #837, and the separation
of Gram and occupancy terms follows #809 and #821. Related contributions
to the same problem include the following PRs.

#838 (mrcoven94-133), #837 (mrcoven94-132),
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

# 304 reverse-complement representatives at (13, 7, 6)

$$
304 \le A_4^{\mathrm{GC,RC}}(13,7,6) \le 1841.
$$

This improves the 209 representatives in the 2026 collection by
**95 pairs (45.45%)**. The earlier tables give 206. A comparison
trial in [#741](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/741)
reached 211, so the gain over that trial is 93 pairs (44.08%).

I claim one entry of the second table. The exact maximum remains
open. The 304 representatives and their mates form a set of 608
distinct words. Every word has six G or C letters. All 184,528
unordered pairs differ in at least seven places.

## Reproduction and scope

Run `python -I run.py` under Python 3.12. The first JSON line contains
the parameters, the literal representatives in `words`, histograms
indexed by distance, two checks on the construction and the integer
upper certificate totals. The second line matches `claim.json`.

```json
{"interval": ["304", "1841"]}
```

The prescribed offline Docker command with image
`lts-biology-run:ba0c7bb96b07`, one CPU and only `run.py` mounted
read-only took 9.895 seconds including startup and wrote 5,453 bytes.
An instrumented repeat under the same limits on Python 3.12.16
took 7.889 seconds, measured 37,280 KiB peak process RSS with
`resource.getrusage` and produced identical stdout. Both `-O` and
`-OO` exited 1 with empty stdout.

The verifier uses standard-library integer arithmetic throughout.
The search for rows and the numerical linear program used to find
multipliers are unnecessary for verification. The local results
below describe this construction. Only the upper certificate bounds
arbitrary codes.

## Constructing the code

Read a block of six base-four digits from least to most significant.
Digits 0, 1, 2, 3 denote A, C, T, G. A digit's low bit marks GC
membership and flipping its high bit complements the letter.
Write $B(x)$ for this block and use XOR for addition.

Take the binary span $U$ generated in order by
$170,2720,1868,3035,4024,3008$. Write $h(u)$ for the coefficient of
3008 in $u$. The verifier checks that the span has size 64. For
each of the 16 rows $(v,p)$ in `SLICES` take every $u\in U$ and form

$$
B(p+u)\quad c\quad \mathrm{rc}(B(p+u+v)).
$$

The low bit of $c$ is the parity of the number of odd digits in $v$.
Its high bit is $h(u)$. In every row $v\in U$ and $h(v)=1$.
Replacing $u$ by $u+v$ exchanges the blocks and complements the
center, giving exactly the mate. The 1,024 distinct parent words
have even GC weight. Keep the 608 words of weight six, then take
the lexicographically smaller member of each mate pair.

### How I found the rows

I adapted the diagonal translations of #732 and the odd-length
construction of #741. I sampled binary spaces on six symbols,
requiring every nonzero $z$ to satisfy
$2\operatorname{wt}(z)+h(z)\ge7$ where weight counts nonzero digits.
The first two generators of the chosen space preserve all class bits.
For each $v$ in the second half of the span I tried offsets $p$
modulo the kernel of $h$. I scored a row by its number of weight-six
mate pairs.

Two rows are compatible if every difference of their words has
weight at least seven. For $z=p+p'+u$ the two blocks contribute
$\operatorname{wt}(z)+\operatorname{wt}(z+v+v')$. Add one if the
two center parities differ or if $h(u)=1$. Test every $u\in U$.
I searched the resulting compatibility graph for a large total
score, favoring rows with many high-scoring compatible neighbors.
Allowing a nonlinear choice of rows gives the 16 listed in the
verifier.

### Direct distance check

The program constructs the mates from literal letters and checks
length, alphabet, GC weight and uniqueness on the doubled list.
It compares every pair character by character, including all
$304^2$ cross comparisons, and checks each self-distance separately.
A separate check assigned one bit per letter in each four-bit field
and subtracted the number of common bits from 13. Both histograms agreed.

| Distance | All unordered pairs | Of which own mates |
| ---: | ---: | ---: |
| 7 | 17,440 | 72 |
| 8 | 28,640 | 0 |
| 9 | 32,872 | 84 |
| 10 | 41,760 | 0 |
| 11 | 39,152 | 48 |
| 12 | 21,648 | 0 |
| 13 | 3,016 | 100 |
| Total | 184,528 | 304 |

## Two checks on this construction

### Relabeling the parent

For coordinatewise letter permutations commuting with reverse
complement, the two input letters assigned to GC on the left can
be any two-element subset. On the right the mirrored position must
use the complement images of those letters. At the center only AT
and CG are possible. Every such choice extends to permutations by
choosing the left bijections and reflecting them by complementation,
with a complement-preserving bijection at the center.

The verifier visits all $2\cdot6^6=93,312$ choices. Bit $j$ in
counter $k$ records that parent word $j$ currently has $k$ selected
positions. Each position moves matching bits from counter $k$ to
$k+1$. Counts greater than six can be dropped. The largest layer
has 608 words, attained by 16 choices.

### Exchanges of up to seven pairs

For each outside mate pair $x$ with self-distance at least seven,
let $N(x)$ consist of the selected pairs conflicting with it.
A conflict occurs if either selected word agrees in seven or more
positions with the chosen orientation of $x$. Since reverse
complementation is an isometry this covers both orientations.

The verifier considers all $\binom{13}6 2^{13}$ possible words
up to choosing one orientation of each pair. It uses masks for
GC membership and for membership in TG. For each GC mask, bit $t$
denotes the candidate with TG mask $t$. Only positions of matching
class can agree. The left six positions supply bit sets for exactly
$k$ agreements, the right seven for at least $7-k$. Intersect and
take the union over $k$. OR the hits from a pair before adding
to three binary counters and a flag that stays set once the count
reaches eight. Recompute the neighbor set directly for every
surviving outside candidate. No outside pair has zero conflicts.

For insertions to replace at most seven pairs, their union of
neighbors must have size at most seven. Connect neighbor sets
when they intersect. Separate components require disjoint deletions.
Starting from single sets, repeatedly adjoining an intersecting set
enumerates every connected union of size at most seven. A set already
contained in the union can be skipped during expansion. For each
union, sum the multiplicities of every neighbor set contained in it.
This counts all freed candidates before testing their mutual distances.

| Size | Outside pairs of this degree | Connected unions | Most pairs freed |
| ---: | ---: | ---: | ---: |
| 1 | 0 | 0 | 0 |
| 2 | 0 | 0 | 0 |
| 3 | 48 | 48 | 1 |
| 4 | 380 | 388 | 2 |
| 5 | 1,372 | 1,504 | 2 |
| 6 | 5,104 | 6,776 | 3 |
| 7 | 16,292 | 31,172 | 4 |

Every nonempty component frees strictly fewer pairs than it removes.
Thus any change to the set of pairs deleting at most seven and
inserting outside pairs strictly decreases size.

A separate C++ scan used packed quaternary digits and direct comparisons
to the representatives and reproduced the counts for degrees zero
through seven.

## Exact association-scheme upper certificate

If $M\ge1842$, adjoining the mates gives at least 3,684 ordinary
words of weight six and minimum distance seven. Indeed, the self
and cross conditions make the two halves disjoint, and reverse
complementation preserves weight and distance. Take any $m=3683$
words of this doubled code. I rule out such a subset.

For an ordered pair of words, write $r$ for the number of changes
from GC to AT. There are also $r$ changes from AT to GC. There are
$u=6-r$ common GC positions and $v=7-r$ common AT positions. Let
$j$ and $t$ count disagreements within these respective sets.
Distance is $2r+j+t$. The verifier checks the diagonal and all
118 triples with $0\le r\le6$, $0\le j\le u$, $0\le t\le v$ and
$2r+j+t\ge7$.

### Positive semidefinite kernels

Let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and write $(x)_k$ for
the falling factorial. For a triple $(a,b,\ell)$ assign zero if
$a>u$ or $b>v$. Otherwise use

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

To see positivity, choose disjoint sets of $a$ GC and $b$ AT
positions and an ordered list of $\ell$ disjoint ordered position
pairs outside these sets. A feature vanishes on a word failing
any chosen class requirement. Otherwise multiply the letter signs
on the chosen sets, taking A and C positive, T and G negative.
Multiply also by $g_p-g_q$ on each position pair $(p,q)$, where
$g$ denotes the word's binary GC indicator.

Sum products of the two words' features over all choices. The
sign sums give the two polynomial coefficients. A contrast with
positive product consumes one common GC and one common AT position.
A negative product consumes one change in each direction.
Choosing which $i$ contrasts are negative gives the binomial factor,
and assigning distinct endpoints gives the falling factorials.
Either orientation works for each pair. Dividing this Gram matrix by
$2^\ell$ gives the kernel above, so its sum over ordered word pairs
is nonnegative.

### Integer occupancy kernels

For $(a,b,c,d)$ record a pattern on four disjoint position sets
specifying $a$ exact GC letters, $b$ exact AT letters, $c$ additional
GC positions and $d$ additional AT positions. The shared-pattern
count is zero if $a>u$ or $b>v$, and otherwise equals

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

The total number of patterns $P$ and incidences $L$ are

$$
P=2^{a+b}\binom{13}a\binom{13-a}b\binom{13-a-b}c\binom{13-a-b-c}d,
\qquad
L=m\binom6a\binom7b\binom{6-a}c\binom{7-b}d.
$$

The sum over ordered word pairs is the sum of squared pattern
occupancies. Write $L=qP+e$, $0\le e<P$. For every integer occupancy
$h$, $(h-q)(h-q-1)\ge0$. Summing yields the lower bound
$(P-e)q^2+e(q+1)^2$.

### Contradiction

The 66 triples and five quadruples in `COEFF` have positive integer
multipliers. For their combined kernel let $A$ be the diagonal,
$B$ the largest allowed off-diagonal value and $F$ the weighted sum
of occupancy lower bounds. The total on our $m$ words is at least
$F$ and at most $mA+m(m-1)B$. Recomputing with integers gives

```text
A                        3682653823260998487
B                            226608946230669
F                    16638323546676642048012
F - m A - m (m-1) B      2109557907851061177
```

The strictly positive difference excludes $m=3683$. Thus
$2M\le3682$ and $M\le1841$. A second calculation multiplied the
sign polynomials, recursed on the first contrast and maximized
$(2q+1)L-q(q+1)P$ over integers from zero to $m$ for each pattern
type. It reproduced all four totals.

## Choice of cell

I ranked the six second-table trials against the largest reported
lower bound $B$ in the four source columns. The last column is the
first size strictly above $304B/209=16B/11$. The comparison covers
the families screened here. Other families could change the ranking.

| $(n,d,w)$ | GK 2010 | ASP 2012 | Survey XII | owhs | Trial or family ceiling | Needed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (12,4,6) | 14,624 | 14,784 | 14,784 | absent | 15,104 | 21,505 |
| (12,5,6) | 1,381 | 1,848 | 1,848 | absent | 1,984 | 2,689 |
| (12,6,6) | 924 | 924 | 924 | absent | 944 | 1,345 |
| (13,7,6) | 206 | 206 | 206 | 209 | **304** | 305 |
| (14,4,7) | 192,192 | 192,192 | 192,192 | absent | 153,600 | 279,553 |
| (14,7,7) | 749 | 796 | 796 | absent | 640 | 1,158 |

I used the [Gaborit–King second table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
The page credits Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005) for x entries
in the ordinary table. [Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
allows the best GC weight. The [accessible article text](https://www.academia.edu/143159466/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
gives the caption but omits the numeric cells. I used
[Mikhail Levit's comparison of the transcription with GK](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
which lists 33 increases and 137 ties. All six values agree with
Limbachiya, Rao and Gupta, [The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
All six occur in XII. XIII starts at distance ten.

I checked all 39 entries and 36,696 listed words in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, alphabet, length, GC weight, distinctness and distances.
Including mates for RC entries gave 494,144,500 unordered comparisons.
Only `GCRC_n13_d7` matches these six cells. I separately checked
the 422 words of the #741 trial. The 252 in #803 was the threshold
for beating that submission's percentage.

For length 12 I repeated the restricted screens from #745. At four
the six conflicting swaps of its checksum rows form a matching.
Twenty GC masks contain three complete pairs. Flipping the first
singly occupied pair partitions the other 904 masks into conflicting
pairs, allowing at most $(20+904/2)64/2=15104$ representatives using
whole rows. At five and six I enumerated mirrored binary GC forms
with even parity and paired shifts of the shortened #718 kernel
and the two circulants in #745. The largest layers had 3,968 and
1,888 words before mate checks. At five one layer retained 1,968
pairs after removing fixed words. At length 14 I repeated the #715
checksum trial omitting a mirrored position pair and obtained
1,200 groups of 128 representatives. At seven I reconstructed the
#732 trial from 12 cosets of the space generated by cyclic shifts
of block 89 and checked the 1,280-word layer.

On December 14, 2026 I screened changed paths of all 722
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #809 and checked the 121 matching submission summaries.
None claims any of these six RC cells. #800 and #804 cover ordinary
codes, while #741 discusses the 211 pairs as a comparison.

## Related work and credits

The search draws on #732 and #741. I adapted the local exchange
check of #808 (mrcoven94-111) and #800 (mrcoven94-103) and the
integer upper verifier of #803 (mrcoven94-106). Other recent work
on this problem includes #809 (mrcoven94-112), #807 (mrcoven94-110),
#806 (mrcoven94-109), #805 (mrcoven94-108), #804 (mrcoven94-107),
#802 (mrcoven94-105), #801 (mrcoven94-104) and #799 (mrcoven94-102).

Earlier submissions on this problem include the following.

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
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1),
#443 (Nyovelt-1).

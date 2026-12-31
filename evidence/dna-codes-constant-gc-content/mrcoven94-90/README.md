# 115 reverse-complement representatives at (19, 12, 9)

$$
115 \le A_4^{\mathrm{GC,RC}}(19,12,9) \le 1139.
$$

The construction adds 16 representatives to the published lower bound
of 99, an increase of 16.16%. The 115 representatives and their reverse
complements form 230 distinct words. Every word contains exactly nine
C or G letters. The minimum distance is twelve across the 230 words
and thirteen between a representative and its own mate.

This submission claims one secondary cell in the second table. The
upper bound applies to every family in that cell. The maximum remains
open.

## Reproduction

Run `python -I run.py` with Python 3.12. The first line is JSON with
the parameters, all 115 literal representatives in `words`, two
histograms indexed by distance starting at zero and the upper proof
totals. The last line matches `claim.json` byte for byte.

```json
{"interval": ["115", "1139"]}
```

The program uses only standard-library integer calculations. It needs
no input, data file, solver or network access. With only `run.py`
mounted read-only, the prescribed offline one-CPU Docker run in
`lts-biology-run:ba0c7bb96b07` took 0.909 seconds including startup
and printed 2,954 bytes. A repeat under the same restrictions using
Python 3.12.16 and `resource.getrusage` measured 11,648 KiB peak
process RSS. The outputs were identical. Both `-O` and `-OO` exited
with status 1 and empty stdout.

| Hamming distance | Unordered pairs among 230 words | Representative and own mate |
| ---: | ---: | ---: |
| 12 | 3,212 | 0 |
| 13 | 6,852 | 32 |
| 14 | 7,498 | 0 |
| 15 | 3,230 | 56 |
| 16 | 1,410 | 0 |
| 17 | 2,014 | 4 |
| 18 | 1,908 | 0 |
| 19 | 211 | 23 |
| Total | 26,335 | 115 |

The verifier reverses each word and interchanges A with T and C with G.
It checks length, alphabet, weight and distinctness on the doubled list.
It compares every unordered pair character by character and separately
checks all 115 self comparisons. The right column is a subset of the
middle column. An independent audit read the Docker output, encoded each
letter by a single set bit in a four-bit field and subtracted the count
of shared bits from 19. It reproduced both columns.

## Choice of cell

I compared gains against the largest published RC value in each row.
The last column gives the first integer exceeding the ratio 115/99 at
that benchmark. The comparison covers the constructions screened here.
It does not establish the best possible percentage across all codes.

| RC cell | 2010 | 2012 | Survey | Needed to beat ratio |
| --- | ---: | ---: | ---: | ---: |
| (19, 11, 9) | 285 | 285 | 285 | 332 |
| (19, 12, 9) | 99 | 99 | 99 | 116 |
| (20, 6, 10) | 11,806,240 | 11,806,240 | 11,806,240 | 13,714,320 |
| (20, 8, 10) | 184,756 | 184,756 | 368,504 | 428,061 |

I used the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
The superscript v at 99 credits the variable neighborhood searches
of Montemanni and Smith. The tables also credit [Smith, Aboluion,
Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005)
for entries marked x.

[Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
give maxima across GC weights. Table 8 covers distances 3 through 11
and Table 9 covers 12 through 30. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
includes the captions but omits the numerical rows. I checked the
numbers through [Mikhail Levit's comparison of the 2012 transcription with King](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties and 33 increases, with no missing entries or decreases.
All four cells above are ties. I also checked Limbachiya, Rao and Gupta,
The Art of DNA Strings, [Table XII](https://arxiv.org/pdf/1607.00266#page=12)
and [Table XIII](https://arxiv.org/pdf/1607.00266#page=13).

I checked all 39 entries and 36,696 listed words of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, length, alphabet, GC count, uniqueness and distances including
mates for RC entries. All lengths are 7 through 16. On December 14,
2026, I checked changed paths across 694 [open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #781 and reviewed the 98 matching READMEs. They comprise
mrcoven94-1 through mrcoven94-89 and #60, #98, #302, #371, #396,
#443, #455, #480 and #552. None claims these four RC cells. #753
and #772 concern the ordinary length-19 cells. #740 discusses the
length-19 RC parameters while claiming (20, 12, 10).

At length 20 a literal list improving even the smaller survey bound
needs at least 7,370,100 letter bytes before JSON punctuation. I chose
a literal list for the [verification contract](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
and a 950,000-byte output limit. For comparison, the distance-eight
trial of 193,216 in #681 falls below the survey. The dimension-13
family screened there at six yielded at most 11,844,096 before
subtracting fixed points.

My distance-eleven trial extended the 198 pairs of #733 using the
center bit from its last input position. I added 48 pairs with C
and G centers for 246 representatives. This fell below 285. I used
the following reproducible screen in the raw mask convention of #733.
Keep its 396 balanced outside words, putting A or T at the center
according to bit eight of the input, numbered from zero. For nine-bit
integers $i$ in increasing order with odd parity in the low eight
bits, try the two raw masks
$(513i\oplus511\oplus304,H(i)\oplus8259)$ with center C.
Use the same low offset 221 and display order as #733. Keep weight
eight on the outside and accept a pair only if the whole doubled
set still has distance at least eleven.

## How the 115 pairs were found

### A 95-pair starting set

I used the quaternary quadratic evaluation from #583 and #742.
Encode $0,1,\omega,\omega+1$ by $0,1,2,3$, with $\omega^2=\omega+1$.
Addition is XOR. For an integer $i=64a+16b+4c+e$ use its four
base-four digits to form

$$
f_i(x,y)=a(x^2+xy+\omega y^2)+bx+cy+e.
$$

Replacing $x$ by $x+1$ sends the parameter tuple to
$T(a,b,c,e)=(a,b,c+a,e+a+b)$. This is an involution. Take the
smaller index of each two-element orbit. At position $j=4y+x$
multiply the evaluation by the field element with digit
$1+(\lfloor343/3^{\lfloor j/2\rfloor}\rfloor\bmod3)$.
Flip the low bit at odd positions and use the result as a zero-based
index in ATCG. The common multiplier on each adjacent pair means
that applying $T$ exchanges the two positions and complements both
letters. Read the even positions in order, then a three-letter tag,
then the odd positions in reverse order. The corresponding mate uses
the reverse complement of the tag.

The 16 outside letters must contain 6 through 9 GC letters. Searching
the three field multipliers on each of eight pairs gave the choice
343, with respectively 16, 23, 28 and 28 eligible orbits at those
four weights. The entries of `TAGS` follow increasing index order.
The tags supply the missing GC letters and distinguish close pairs.

### Keeping several tags available

For each tag weight, form all three-letter strings of that weight
and pair them with their reverse complements. Use the smaller member
in digit order ATCG and sort these members in that order. Assign
pair number $j$ starting at zero to the coefficient $a=j\bmod4$.
Either orientation of each assigned tag is available. This gives two
choices per orbit for weights zero and three and six for weights one
and two. Distinct words with the same $a$ differ on the outside by
a nonzero affine function, which has at most four zeros. Different
$a$ values have disjoint tag lists. The verifier checks the final
choices directly.

For an extra pair to coexist with the starting set, each outside
word must already be at distance at least nine from all 190 starting
outside words, since a tag supplies at most three differences. I
screened the 16-letter strings at GC weights 6 through 9 using this
test, identifying mates by swapping adjacent positions and flipping
low bits. I tried tags of the required weight, rejected self distances
below twelve and marked the compatible tag choices for each starting
orbit. This gave 278,586 candidate records after discarding empty
choices.

During the search I retained a subset of extra pairs, tried new
candidates in varying order and intersected the allowed tag sets
separately for all 95 orbits. Every new pair also had to be compatible
with all retained extra pairs. This reached 19 extra pairs. Removing
five and searching compatible replacements gave six in their place.
The final 20 pairs appear in `EXTRA` by their representatives.
As a local check I held the 95 outside pairs fixed but allowed their
tags to change within the assigned lists. I tried deleting up to seven
of the 20 extra pairs. For each deletion set I filtered the candidate
records by distance to retained pairs and intersected the available
tags at each starting orbit. A depth-first search over compatible
subsets, pruning empty tag sets and insufficient remaining candidates,
found no size increase. This check concerns the stated pool and tag
lists only. The distance proof uses the final strings directly.

## Exact upper bound

Suppose 1,140 representatives exist. Adjoining their reverse
complements gives $m=2280$ distinct words, since the cross condition
includes self mates and reverse complementation preserves distances.
All have GC weight nine. It suffices to exclude this ordinary family.
I used the integer dual from [#753](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/753)
and checked it again in this verifier.

For an ordered pair of words, let $r$ positions change from GC to AT.
Another $r$ change from AT to GC. Among $u=9-r$ common GC and $v=10-r$
common AT positions, let $j$ and $t$ count unequal letters respectively.
The distance is $2r+j+t$. All kernel sums below include the diagonal.

### Positive semidefinite kernels

For a triple $(a,b,\ell)$ in `COEFF`, define
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use falling factorials
$(s)_k$. The kernel is zero if $a>u$ or $b>v$. Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell (-1)^i\binom\ell i
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2 .
$$

Select disjoint sets of $a$ GC and $b$ AT positions. Give a word
feature zero if any selected class fails. Otherwise take the product
of the low-bit signs on those positions and multiply by $g_p-g_q$
for each of an ordered list of $\ell$ ordered pairs of unused positions,
all endpoints distinct. Here $g$ is the word's GC indicator.

Sum products of two words' features over these choices. The selected
signs give the two polynomial coefficients. Each positive contrast
joins a common GC to a common AT. A negative contrast joins two
opposite class changes. Choosing which $i$ contrasts are negative
and assigning endpoints without replacement gives the sum above
after division by $2^\ell$ for the two orientations of every pair.
Thus the kernel is a scaled Gram matrix. Its total is nonnegative.

### Integer occupancies and contradiction

The two four-index terms $(a,b,0,0)$ specify exact letters on $a$
GC and $b$ AT positions. The common-pattern count is
$\binom{u-j}a\binom{v-t}b$. There are
$P=2^{a+b}\binom{19}a\binom{19-a}b$ patterns and
$L=m\binom9a\binom{10}b$ incidences. Write $L=qP+e$ with
$0\le e<P$. The total counts squared occupancies. Since every
integer occupancy $h$ satisfies $(h-q)(h-q-1)\ge0$, the total is
at least $(P-e)q^2+e(q+1)^2$.

The verifier validates the 31 signed terms and two occupancy terms
and their positive integer weights. Let $H$ be the weighted occupancy
lower bound, $S$ the diagonal score and $U$ the largest off-diagonal
score. The verifier checks all 242 triples with $0\le r\le9$,
$0\le j\le9-r$, $0\le t\le10-r$ and $2r+j+t\ge12$.

```text
H                     11552241579273254309520
S                         2280927992954266790
U                            1222268694112922
H - mS - m(m-1)U           670948483489765680
```

The positive gap contradicts the upper estimate $mS+m(m-1)U$ for
the same sum. The ordinary bound is 2,279, hence the representative
bound is 1,139. A separate integer audit multiplied the sign
polynomials directly and recursed on the first contrast pair.
It recovered the same gap.

## Credits

The lower construction builds on #583 and #742. The alternate trial
uses #733. The upper verifier adapts #753, including its multipliers.
The RC checks follow #740, #729, #724 and #714. #776 (mrcoven94-86)
covers ordinary GC at (15, 10, 7). Related work on this problem includes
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
#475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).

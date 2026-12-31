# 1,923 reverse-complement representatives at (15, 7, 7)

$$
1{,}923 \le A_4^{\mathrm{GC,RC}}(15,7,7) \le 20{,}665.
$$

The construction adds 323 representatives to the published lower bound of
1,600, a **20.1875% increase**. The 1,923 strings and their reverse
complements form 3,846 distinct strings with minimum distance seven.
Every string has exactly seven G or C letters.

This is a single secondary entry in the second table. The exact maximum
remains open. [#741](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/741)
already reports 1,923 as a comparison trial in its submission for
(13, 6, 6). This certificate matches that count with a different code.
Its doubled list has 197,147 unordered pairs at distance seven, compared
with 197,245 in the earlier trial. The percentage above uses the
published tables as the baseline.

## Reproduce the result

Run `python -I run.py` with Python 3.12. The program uses exact integer
arithmetic and the standard library. It reads no files. The first JSON
line gives the table, parameters, the explicit list of representatives
in `words`, distance histograms indexed from zero and the upper bound
calculation. The last line matches `claim.json`.

```json
{"interval": ["1923", "20665"]}
```

The prescribed single-CPU offline Docker run in
`lts-biology-run:ba0c7bb96b07` mounted only `run.py` read-only. It took
3.781 seconds including startup and wrote 35,056 bytes. An instrumented
repeat with Python 3.12.16 took 3.735 seconds, gave identical stdout
and measured 12,904 KiB peak process RSS via `resource.getrusage`.
Both `-O` and `-OO` exited 1 with empty stdout.

## Choice of cell

I compared the eight assigned second-table entries using the largest
reported baseline $B$ in each row. The last column gives the count
needed to exceed the selected percentage, $\lfloor1923B/1600\rfloor+1$.
The comparison ranks the trials examined. Other constructions could
change the ranking.

| (n, d, w) | Gaborit–King | ASP | Survey XII | owhs | Trial or family ceiling | Needed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (12, 4, 6) | 14,624 | 14,784 | 14,784 | absent | 15,104 | 17,769 |
| (12, 5, 6) | 1,381 | 1,848 | 1,848 | absent | 1,984 | 2,222 |
| (12, 6, 6) | 924 | 924 | 924 | absent | 944 | 1,111 |
| (12, 7, 6) | 87 | 87 | 87 | 100 | 64 | 121 |
| (13, 7, 6) | 206 | 206 | 206 | 209 | 211 | 252 |
| (14, 4, 7) | 192,192 | 192,192 | 192,192 | absent | 153,600 | 230,991 |
| (14, 7, 7) | 749 | 796 | 796 | absent | 640 | 957 |
| (15, 7, 7) | 1,600 | 1,600 | 1,600 | absent | 1,923 | 1,924 |

The first column of bounds uses the [Gaborit–King second table, June 23,
2010](https://rambutan.umassmed.edu/king/dnacodes.html).
The page credits Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005) for entries
marked x in the ordinary table. For [Aboluion, Smith and Perkins
(2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021), which
allows the best GC weight, I used [Mikhail Levit's comparison of the
transcribed entries](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records 137 ties and 33 increases. I cross-checked the numbers
against Limbachiya, Rao and Gupta, [The Art of DNA Strings, Tables XII
and XIII](https://arxiv.org/pdf/1607.00266#page=12). All eight entries
are in XII. XIII starts at distance ten.

I checked all 39 entries and 36,696 listed words in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for counts, alphabet, length, weight, uniqueness and distances, adjoining
mates for RC entries. Only GCRC_n12_d7 and GCRC_n13_d7 matched.

On December 14, 2026 I checked changed paths for 710
[open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #797 and reviewed the 110 matching submission READMEs. None
claims any of these eight cells. In particular #738 and #741 mention
length 15 at distance seven as a trial. Their claims cover other cells.

I repeated the following restricted comparisons. Only the last row
enters the interval in this submission.

* At length 12 I used the families in #745. For distance four the
  six conflicting swaps form a matching. Of 924 class masks, 20 contain
  three complete pairs. Flipping the first singly occupied pair matches
  the others into conflicts, giving at most $(20+904/2)64/2=15104$
  representatives from whole rows. At five and six I enumerated
  mirrored GC projections and paired shifts of the shortened checksum
  code and two circulant codes respectively. The largest layers had
  3,968 and 1,888 words before checking mate orbits. At seven the
  paired projection with low kernel $\{0,255,3855,4080\}$ admits no
  six independent pair lifts. Exhausting the low cosets already fails
  at the fourth prescribed pair. At most $2^5\cdot4/2=64$ pairs fit
  in that family.
* At length 13 I rechecked all distances on the 422 words of the
  #741 comparison. At length 14 I repeated the #715 checksum screen
  with one pair of positions removed, reaching 1,200 groups of 128
  representatives. At distance seven I reconstructed the #732 trial
  from 12 cosets of the diagonal space generated by the seven cyclic
  shifts of block 89 and checked all pairs on the 1,280-word layer.

## Constructing the representatives

The parent uses the two-block construction of #738 as developed for
the comparison in #741. Starting with `OFFSET`, take all XOR sums
with subsets of the 13 integers in `ROWS`. Each resulting integer
is $2^{15}g+t$. At bit position $i$ read the symbol numbered
$2g_i+t_i$ in ATCG, starting at zero. Read positions 0 through 6,
then 14, then 13 down to 7. Reversal exchanges the two seven-bit
blocks. Complementation flips every bit of $t$.

Of 8,192 distinct integers, 3,776 have seven set bits in $g$.
Their strings are closed under reverse complementation. Keep the
lexicographically smaller word of each pair. The parent has 1,888
representatives. Remove the 39 strings in `REMOVE` and insert the 74
strings in `ADD`. The verifier checks both set operations.

To find the exchange I used a graph of reverse-complement pairs.
I retained candidates meeting the self-distance test with at most
two neighboring parent pairs in the initial search pool. A conflict
means some two strings from the two pairs differ in fewer than seven
positions. I repeatedly inserted a candidate, removed its conflicts
and filled free positions, favoring insertions that left other
candidates available. The program stores the final exchange so the
search is unnecessary for verification.

The verifier forms mates by literal reversal and A/T, C/G exchanges.
It checks lengths, alphabets, weights, distinctness and every
self-distance. It recodes each string with two fresh masks in reading
order. The OR of the two mask differences marks exactly the positions
where the strings differ. Every unordered pair in the doubled list
is tested, including both orientations of each cross comparison.
An independent check of Docker stdout used one set bit per letter in
a four-bit field. Subtracting the number of shared bits from 15 gave
the same counts. The last column is a subset of the middle column.

| Distance | Unordered pairs | Own mate |
| ---: | ---: | ---: |
| 7 | 197,147 | 21 |
| 8 | 308,548 | 0 |
| 9 | 672,993 | 203 |
| 10 | 1,131,460 | 0 |
| 11 | 1,672,156 | 676 |
| 12 | 1,652,012 | 0 |
| 13 | 1,138,973 | 485 |
| 14 | 497,608 | 0 |
| 15 | 123,038 | 538 |
| Total | 7,393,935 | 1,923 |

## Integer upper certificate

If 20,666 representatives existed, we could adjoin their mates and
obtain $m=41332$ distinct ordinary words of weight seven and minimum
distance seven. This uses the self condition and the fact that reverse
complement is an isometry preserving weight. Any larger family would
contain such a subfamily.

For an ordered pair let $r$ count GC-to-AT changes. There are also
$r$ AT-to-GC changes. Set $u=7-r$ and $v=8-r$. Of the common GC and
common AT positions, respectively, let $j$ and $t$ count differing
letters. The verifier enumerates all 190 triples with $0\le r\le7$,
$0\le j\le u$, $0\le t\le v$ and $2r+j+t\ge7$.

### Positive semidefinite kernels

For a triple $(a,b,\ell)$ in `COEFF`, define
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. The kernel is zero if $a>u$
or $b>v$. Otherwise, writing $(x)_k$ for the falling factorial, it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom\ell i
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

To see positivity, choose disjoint sets of $a$ GC and $b$ AT positions.
Give each word a feature equal to zero if these class tests fail.
Otherwise multiply its low-bit signs on those positions and multiply
by $g_p-g_q$ for each of an ordered list of $\ell$ disjoint ordered
pairs of unused positions. Sum products of the two words' features
over all choices. The selected signs give the two polynomial
coefficients. Each positive contrast joins common GC to common AT.
Each negative contrast joins a GC-to-AT change to an AT-to-GC change.
Choosing which $i$ contrasts are negative and counting positions
without replacement gives the sum above, after dividing by
$2^\ell$ for orientations. The kernel is a scaled Gram matrix.
Its sum over ordered pairs is nonnegative.

### Integer occupancies

A quadruple $(a,b,c,d)$ specifies disjoint sets of positions for
$a$ exact GC letters, $b$ exact AT letters, $c$ further GC classes
and $d$ further AT classes. A pair shares

$$
\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d
$$

patterns. There are
$P=2^{a+b}\binom{15}a\binom{15-a}b\binom{15-a-b}c\binom{15-a-b-c}d$
possible patterns and
$L=m\binom7a\binom8b\binom{7-a}c\binom{8-b}d$
incidences. The ordered-pair kernel sum is the sum of squared
occupancies. Write $L=qP+e$ with $0\le e<P$. Summing
$(h-q)(h-q-1)\ge0$ over the integer occupancies $h$ gives the lower
bound $(P-e)q^2+e(q+1)^2$.

### Contradiction

I used linear programming to select multipliers offline, then rounded
and checked the resulting integers. The proof combines 127 positive
semidefinite kernels and five occupancy kernels with positive integer
weights. Let $F$ be the weighted occupancy lower bound, $S$ the
diagonal score and $U$ the largest admissible off-diagonal score.
The total must satisfy $F\le mS+m(m-1)U$.

```text
F                  114893266899444449104752
S                       2405827436106345990
U                             9047017276322
F - mS - m(m-1)U         652003354884142848
```

The positive gap excludes 41,332 ordinary words. Halving the upper
bound 41,331 and rounding down gives 20,665 representatives.
An independent calculation multiplied the sign polynomials directly,
recursed on the first contrast and maximized $(2q+1)L-q(q+1)P$
over integers $0\le q\le m$ for each pattern type. It reproduced
all four numbers.

## Related submissions

The upper certificate adapts the kernel and occupancy checks in
#788. The construction and exchange search build directly on the
comparison work in #738 and #741. The following submissions cover
related cells and methods.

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

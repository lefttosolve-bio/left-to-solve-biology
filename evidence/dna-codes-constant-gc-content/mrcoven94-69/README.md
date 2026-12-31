# 385 ordinary constant-GC words at (19, 12, 9)

$$
385 \le A_4^{\mathrm{GC}}(19,12,9) \le 2{,}279.
$$

This claims a single entry of the first table. Every word has 19
letters, including nine C or G letters. The minimum Hamming distance
is twelve. There is no reverse-complement condition. The exact
maximum remains open.

| Comparison | Prior size | Added | Increase |
| --- | ---: | ---: | ---: |
| Gaborit–King (2010), first table | 213 | 172 | 80.75% |
| Twice Aboluion–Smith–Perkins (2012) | 198 | 187 | 94.44% |

## Reproduction

Run `python -I run.py` under Python 3.12. The first JSON line
contains the table, parameters, all 385 literal strings in `words`,
the histogram of unordered pairs indexed by distance, and the
integer upper certificate totals. The second line matches
`claim.json` byte for byte.

```json
{"interval": ["385", "2279"]}
```

The prescribed one-CPU offline Docker run in
`lts-biology-run:ba0c7bb96b07`, with only `run.py` mounted read-only,
took 1.647 seconds including startup and emitted 8,923 bytes.
A second timed run took 0.825 seconds with identical output.
A repeat under the same restrictions using Python 3.12.16 measured
11,520 KiB peak process RSS via `resource.getrusage` and gave the
same output. Both `-O` and `-OO` exited 1 with empty stdout.

The verifier checks length, alphabet, GC count and uniqueness on
the actual strings. It compares all 73,920 pairs character by
character. The entire computation uses standard-library integer
arithmetic. A separate audit packed the output into two bit planes,
then counted set bits in the union of the two XOR differences.
It recovered the same histogram.

| Distance | 12 | 14 | 16 | 18 |
| --- | ---: | ---: | ---: | ---: |
| Unordered pairs | 29,782 | 16,373 | 26,394 | 1,371 |

## Constructing the lower bound

Use two binary masks $(g,t)$, reading bit zero first. At position
$j$, use digit $2g_j+t_j$ as a zero-based index into `ATCG`.
The last position is bit 18. For a nine-bit integer $i$, let $H(i)$
be the XOR of the following rows selected by its set bits, in order
from the least significant bit.

```text
40102 76557 149075 58162 87148 145561 201620 173409 116938
```

These rows are from the distance-twelve trial reported in
[PR #746](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/746).
The new construction takes two layers and makes two exchanges.

1. For each even-weight $i$, use $g=513i\oplus511$ and $t=H(i)$.
   Multiplication by 513 repeats the nine bits in two blocks.
   Flipping the first block leaves one GC letter per pair. These
   256 words end in A.
2. For each weight-four $i$, use $g=513i+2^{18}$ and
   $t=H(i)\oplus1539$. The two copies contribute eight GC letters
   and the final C contributes one. This gives another 126 words.
3. In the second layer replace the words indexed by 51 and 297
   with the following five T-ending words, listed as $(g,t)$.

| Removed index | Inserted masks |
| ---: | --- |
| 51 | (28213, 433407), (91825, 425933) |
| 297 | (150311, 513236), (160057, 370780), (184681, 520100) |

The verifier checks the original 382 words, checks that each
insertion conflicts with exactly the indicated original word,
then independently checks the entire $256+124+5=385$ word set.

### Finding the exchanges

On the first 18 positions let
$P=\{(513i,H(i)):\operatorname{wt}(i)\text{ even}\}$.
The first layer there is $P+(511,0)$, using XOR addition. A new
word ending in a different letter needs distance eleven from that
translate. For the second layer I looked for low masks $b$ such
that every $(g,t)\in P$ satisfies
$\operatorname{wt}((g\oplus511)\lor(t\oplus b))\ge11$.
There were 312 such masks, including 1539.

I then searched for insertions with a single conflict in the
382-word seed. For each displaced word I formed compatible groups
among its replacements and checked which groups could coexist.
The displayed exchanges add three words overall.

I also checked the resulting set for improvements after removing
at most two words. This auxiliary C++ search is separate from the
certificate. It found zero direct additions, 514 outside words
with one conflict and 1,967 with two. No two compatible words
shared the same single conflict. For each pair of deletions, no
three compatible candidates had all their conflicts in that pair.

To cover the $\binom{19}{9}2^{19}=48,432,676,864$ possible words,
partition the first 18 positions into translates of $P$. Relative
to the first layer, representatives have high mask
$u\oplus513p$ and arbitrary low mask $b$, where $0\le u<512$
and $p\in\{0,1\}$. Indeed, $u$ is the XOR of the two nine-bit
high blocks and $p$ is the parity of the second block. Translation
by $P$ reduces that block uniquely to $p$. If three or more
differences to the first layer have weight below eleven, the
entire translate is impossible even after two deletions. For each
surviving translate I checked both last letters consistent with
weight nine and counted conflicts with the full set. These local
checks give no global optimality claim.

## Choosing the cell

I ranked trials by their percentage increase over the largest
comparison in each row. The columns below refer to length 19,
weight nine. Doubling an RC family by adjoining its reverse
complements preserves GC weight and minimum distance. The RC
condition separates the two halves. Where a publication maximizes
over weights, I kept its reported number as a conservative threshold.

| Distance | First table | Twice ASP | Twice survey GC,RC | Twice open RC | Trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 94,595,072 | 47,295,520 | 47,295,520 | 189,505,536 (#630) | output limit |
| 5 | 22,404,096 | 2,955,592 | 1,477,544 | 19,397,632 (#619) | output limit |
| 6 | 5,922,048 | 1,477,544 | 1,477,544 | 4,708,832 (#640) | output limit |
| 7 | 370,128 | 184,504 | 184,504 | 300,650 (#674) | output limit |
| 8 | 92,378 | 23,084 | 23,084 | 72,644 (#609) | output limit |
| 9 | 7,038 | 7,356 | 7,356 | 12,932 (#712) | 12,320 |
| 11 | 615 | 570 | 570 | none | 582 |
| 12 | 213 | 198 | 198 | none | 385 |
| 13 | 83 | 78 | 78 | none | 44 |
| 14 | 38 | 36 | 36 | none | 44 |

The [problem contract](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
asks for the explicit list. For distances four through eight even
92,378 words take 1,755,182 bytes of letters alone, exceeding the
950,000-byte budget.

For nine, I used the 14-row span of #712. Take the outer planes
$(y\oplus1022,x)$ and also flip all 18 high bits together with
the new low bit, then retain weight nine. For eleven, I used
the unfiltered 512-word parent of #746 with a final A, plus its
translate by $(990,102596)$ on the first 18 positions with a
final T, then retained weight nine. For thirteen and fourteen
I took the first 19 lexicographic triples over the field of four
elements with first nonzero entry one as simplex columns. Use
digits $0,1,\omega,1+\omega$ with $\omega^2=1+\omega$,
XOR the high mask with 31 and retain weight nine. I checked
pairwise distances on these trials. The comparison establishes the
best percentage found in this search. Other constructions could
give larger improvements.

### Sources and overlap check

The [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
includes [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
Its entry at distance twelve is marked v for variable neighborhood
search. For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with King's RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties, 33 increases and no missing cells or decreases.
The only changes at length 19 are at distances five through eight.

[Table XI of The Art of DNA Strings by Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10)
classifies methods for bounding ordinary GC and other codes. It
gives no numerical ordinary sizes. I doubled the GC,RC values in
[Table XII](https://arxiv.org/pdf/1607.00266#page=12) and
[Table XIII](https://arxiv.org/pdf/1607.00266#page=13) separately,
including the discrepancy with ASP at distance five. Table XIV
has no GC constraint.

I checked all 39 entries of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, lengths, alphabet, GC count, distinctness and distances,
including mates for RC entries. Their lengths range from seven
through sixteen. On December 14, 2026 I checked the changed paths
of all 666 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #751 and the 77 matching READMEs. These were the submissions
credited below plus #60, #98, #302, #371, #396, #455 and #480.
None claimed any ordinary cell in the comparison.

## Upper bound for arbitrary ordinary families

Assume there are at least $m=2280$ words and take exactly $m$.
Sum kernels over all ordered pairs, including the diagonal.
For two words let $r$ positions change from GC to AT. Exactly
$r$ change in the other direction. Put $u=9-r$ and $v=10-r$.
Among common GC and common AT positions, respectively, let $j$
and $t$ count unequal letters. The distance is $2r+j+t$.

### Positive semidefinite association-scheme kernels

Let $K_a(u,j)$ be the coefficient of $z^a$ in
$(1-z)^j(1+z)^{u-j}$ and $(h)_i$ the falling factorial.
For $(a,b,\ell)$ use zero when $u<a$ or $v<b$, and otherwise use

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2 .
$$

Choose disjoint sets of $a$ GC and $b$ AT positions, followed
by a list of $\ell$ ordered pairs of other positions with all
endpoints distinct. A word has feature zero if any selected class
is wrong. Otherwise multiply its low-bit signs $(-1)^{t_j}$ on the selected
sets and multiply by $g_p-g_q$ for each ordered pair $(p,q)$.

Sum products of two words' features over the choices. The signs
give the polynomial coefficients. A positive endpoint product
joins a common GC and a common AT, while a negative one joins
opposite class changes. Choose the $i$ negative pairs and assign
the endpoints without replacement. The two orientations per pair
produce a factor $2^\ell$. Dividing by it gives the displayed
kernel. Its total is a scaled sum of squares and is nonnegative.

### Occupancy kernels

An index $(a,b,c,d)$ specifies exact letters at $a$ GC and $b$ AT
positions and only membership at another $c$ GC and $d$ AT positions.
The number of patterns common to two words is

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d},
$$

with the same zero convention. There are $P_0$ patterns and $H_0$
word-pattern incidences, given by

$$
P_0=2^{a+b}\binom{19}a\binom{19-a}b\binom{19-a-b}c\binom{19-a-b-c}d,
\qquad
H_0=m\binom9a\binom{10}b\binom{9-a}c\binom{10-b}d.
$$

Write $H_0=qP_0+e$ with $0\le e<P_0$. Every integer occupancy $h$
satisfies $(h-q)(h-q-1)\ge0$. Summing shows that the kernel total,
the sum of squared occupancies, is at least
$(P_0-e)q^2+e(q+1)^2$.

### Integer contradiction

A numerical LP was used only to find the weights. For each kernel
I subtracted its guaranteed sum divided by $m^2$, normalized the
diagonal to one and minimized the sum of nonnegative multipliers
with all allowed off-diagonal scores at most $-1$. I undid the
normalization, scaled by $10^{15}$ and rounded to integers,
dropping zeros. The PSD-only search gave an upper endpoint of
2,296. Including integer occupancies reduces that endpoint by 17.

The proof depends only on the 33 positive integers in `COEFF`.
The verifier validates the indices and evaluates the weighted
sum of 31 Gram kernels and two occupancy kernels. The latter fix
four exact AT letters, or three exact GC letters and one exact
AT letter. Let $S$ be the combined diagonal, $U$ the largest
off-diagonal score and $H$ the weighted sum of the two occupancy
floors. The verifier enumerates all 242 triples with $0\le r\le9$,
$0\le j\le9-r$, $0\le t\le10-r$ and $2r+j+t\ge12$.

```text
S                     2280927992954266790
U                        1222268694112922
H                 11552241579273254309520
H - mS - m(m-1)U       670948483489765680
```

The same ordered sum must be at least $H$ and at most
$mS+m(m-1)U$. The positive gap is a contradiction. A separate
audit reproduced these integers by multiplying the sign
polynomials and recursing on whether the first contrast pair
has a positive or negative endpoint product.

## Credits

The direct starting point was #746. The integer verifier adapts
[#747 (mrcoven94-65), ordinary GC at (19,10,9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/747)
and the PSD and occupancy approach in #741 and #734. The paired
mask search also draws on #733 and #712. The publications and
owhs data are linked above. Related submissions include
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
#734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52), #728 (mrcoven94-51),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45),
#718 (mrcoven94-44),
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
#421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).

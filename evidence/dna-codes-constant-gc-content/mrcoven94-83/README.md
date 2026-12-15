# 764 ordinary constant-GC words at length 19 and distance 11

$$
\boxed{764\le A_4^{\mathrm{GC}}(19,11,9)\le11963}
$$

This improves the first Gaborit–King table by 149 words (24.23%).
It also exceeds twice the Aboluion–Smith–Perkins entry by 194 words
(34.04%). The claim concerns one ordinary GC cell. There is no
reverse-complement constraint. The maximum remains open.

## Reproduction

Run `python -I run.py > result.txt` in Python 3.12. The first line
is JSON containing the table, parameters, 764 literal strings in
`words`, unordered pair counts indexed by distance and the integer
upper certificate totals. The second line matches `claim.json` exactly.

```json
{"interval": ["764", "11963"]}
```

The specified offline one-CPU Docker command in
`lts-biology-run:ba0c7bb96b07`, mounting only `run.py` read-only,
took 1.781 seconds including startup and emitted 17,284 bytes.
A repeat under the same limits with Python 3.12.16 measured 11,520 KiB
peak process RSS using `resource.getrusage`. Its output matched
byte for byte. Both `-O` and `-OO` exited 1 with empty stdout.
The verifier uses only the standard library and integer arithmetic.

## Four layers from nine bits

The starting point is the nine-row map from the trial in
[#746](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/746)
also used in [#753](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/753).
For each even-weight nine-bit integer $i$, let $H(i)$ be the XOR of
the rows selected by its set bits, starting at bit zero.

```text
40102 76557 149075 58162 87148 145561 201620 173409 116938
```

Read the two 19-bit masks $(g,t)$ from bit zero upward. Digit
$2g_j+t_j$ indexes ATCG from zero. For each $u,v\in\{0,1\}$ take

$$
g=513i\oplus511(1-v)\oplus 2^{18}v,\qquad
t=H(i)\oplus515v\oplus524287u.
$$

Keep the words with nine high bits set. Multiplication by 513
repeats the nine bits in two blocks. When $v=0$, the first block
is inverted, so each of the nine pairs contributes one GC letter.
All 256 indices work for each ending A or T. When $v=1$, each pair
has equal high bits and the last letter is C or G. The index must
have weight four, giving $\binom94=126$ words per ending. This gives
$2(256+126)=764$.

The choice of the two low-mask shifts is important. Flipping every
low bit supplies the T and G layers. For the shift to the C layer,
I tested 18-bit integers $b$ in increasing order. I required both
$b$ and $b\oplus262143$ to satisfy

$$
\min_{i\text{ even weight}}
\operatorname{wt}\big((513i\oplus511)\mathbin{\mathrm{OR}}(H(i)\oplus b)\big)
\ge10.
$$

The final letter supplies the eleventh difference. The first shift
passing both tests was 515. The verifier checks the whole construction
before filtering. Removing the common high offset 511 gives a binary
linear image because the even-weight inputs form a subspace. Every
nonzero difference is among its 1,023 nonzero elements.

### Checks on the actual strings

The verifier also checks length, alphabet, GC content and uniqueness
directly, then compares all 291,466 unordered pairs character by
character. An independent audit of Docker stdout encoded each letter
as one set bit in a four-bit field. Subtracting the number of shared
set bits from 19 recovered the same distribution.

| Distance | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs | 20,448 | 58,728 | 19,152 | 33,264 | 90,144 | 50,526 | 9,072 | 3,024 | 7,108 |

### Separate insertion search

With the 764 words fixed, I checked whether one more word could be
inserted. This auxiliary search is independent of the interval proof.

The two A and T layers are invariant together under flipping all low
bits. It suffices to test candidates with final low bit zero, then
double the count. On the first 18 positions write the candidate as

$$
(511\oplus a\oplus513i,\ b\oplus H(i)),
\qquad 0\le a<1024,\quad 0\le b<2^{18}.
$$

This is unique. The top eight bits of the high mask determine bits
one through eight of $i$, then even parity determines bit zero.
The last high bit must be $p=\operatorname{wt}(a)\bmod2$ to make
the total odd. Keep only weight nine.

For each $(a,b)$, loop over every even-weight nine-bit $k$. Set
$x=a\oplus513k$ and $s=\operatorname{wt}(x\mathbin{\mathrm{OR}}(b\oplus H(k)))$.
Require $s+p\ge11$ and $19+\operatorname{wt}(x)-s\ge11$.
These are the distances to the A and T layers as $k$ ranges over
differences of indices. All passing shifts had $p=1$.

| Weight-nine indices per shift | Passing shifts |
| ---: | ---: |
| 0 | 73,128 |
| 70 | 2,016 |
| 126 | 73,128 |

Of $\binom{19}9 2^{19}=48,432,676,864$ possible strings, 18,710,496
pass the A and T checks. For each surviving high mask I checked the
minimum binary distance to the 126 high masks of the C layer. It was
at most two. The distances to a C word and its G partner sum to 19
plus that high-mask distance, hence at most 21. They cannot both be
at least eleven. This proves maximality under insertion only.

## Upper bound for arbitrary ordinary codes

Suppose there are at least $m=11964$ words and keep exactly $m$.
For an ordered pair, $r$ positions change from GC to AT and another
$r$ change from AT to GC. Write $u=9-r$ and $v=10-r$. Let $j$ count
letter mismatches on the $u$ common GC positions, and $t$ on the $v$
common AT positions. Distance is $2r+j+t$. All kernel sums below
include the diagonal.

### Association-scheme PSD kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_k$ denote
a falling factorial. For a triple $(a,b,\ell)$ use

$$
P_{ab\ell}=K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Use zero if $u<a$ or $v<b$. To see positivity, select disjoint sets
of $a$ GC and $b$ AT positions. The feature vanishes on words that
fail the class requirements. Otherwise multiply their selected
low-bit signs $(-1)^{t_s}$, where $t_s$ is the low bit at position
$s$. For an ordered list of $\ell$ pairs of unused, distinct
endpoints, also multiply by $g_s-g_h$ for each pair $(s,h)$, with
$g$ the word's GC indicators.

Sum products of features over all choices and divide by $2^\ell$
for pair orientations. Selecting signs gives the two polynomial
coefficients. A nonzero pair product joins common GC to common AT
with sign plus, or opposite changes of class with sign minus.
Choosing the $i$ negative pairs and filling endpoints without
replacement gives the displayed sum. Thus these kernels are scaled
Gram matrices. Their sums over all ordered word pairs are nonnegative.

### Integer occupancy inequalities

All three quadruple keys have the form $(a,b,0,0)$. Fix exact letters
on $a$ GC and $b$ AT positions. The number of patterns shared by two
words is

$$
B_{ab}=\binom{u-j}{a}\binom{v-t}{b}.
$$

There are $L=\binom{19}a\binom{19-a}b2^{a+b}$ such patterns, with
$Q=m\binom9a\binom{10}b$ hits in total. Summing $B_{ab}$ over ordered
pairs gives the sum of squared pattern occupancies. Put $Q=qL+e$
with $0\le e<L$. Each integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$, so the sum is at least $(L-e)q^2+e(q+1)^2$.

### Integer contradiction

To find the coefficients I subtracted each guaranteed kernel sum
divided by $m^2$ from its entries, then scaled its diagonal to one.
I minimized the sum of nonnegative multipliers subject to every
allowed off-diagonal score being at most $-1$. I undid the scaling,
multiplied by $10^{16}$ and rounded the retained weights. The
numerical search plays no role in verification.

The verifier checks the indices and the 54 positive integer weights
in `COEFF`. Let $F$ be their weighted sum of 51 Gram kernels and
three occupancy kernels. The latter use $(a,b)=(0,5),(1,4),(4,1)$.
Let $T$ be the corresponding weighted sum of occupancy floors.
The diagonal is $F_0$. The verifier computes the maximum $F_*$ over
all 280 triples with $0\le r\le9$, $0\le j\le9-r$, $0\le t\le10-r$
and $2r+j+t\ge11$.

```text
F_0                     119644715726779074905
F_*                          9130731316512827
T                   2738321145205674120707544
T - m F_0 - m(m-1) F_*   52815171793821910560
```

The sum of $F$ must be at least $T$ and at most
$mF_0+m(m-1)F_*$. The positive difference excludes $m$, proving
the upper bound. An independent check expanded the sign polynomials
by multiplication, recursed on the first contrast pair and counted
the occupancy patterns by selecting the two class sets first. It
reproduced the same gap.

## Comparing the six ordinary cells

I ranked the trial sizes by percentage gain over the largest
published comparison in each row. Adjoining all reverse complements
to an RC code doubles its size because the RC condition separates
the two halves and the operation preserves distances and GC count.
I also required a strict improvement over twice each matching open
RC claim. For sources allowing multiple weights I used the reported
maximum as a conservative comparison.

| Distance | First table | Twice ASP | Twice survey GC,RC | Twice open RC | Trial size |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 22,404,096 | 2,955,592 | 1,477,544 | 19,397,632 (#619) | 23,648,768 |
| 6 | 5,922,048 | 1,477,544 | 1,477,544 | 4,708,832 (#640) | 5,912,192 |
| 7 | 370,128 | 184,504 | 184,504 | 300,650 (#674) | 369,512 |
| 8 | 92,378 | 23,084 | 23,084 | 72,644 (#609) | 92,784 |
| 11 | 615 | 570 | 570 | none | 764 |
| 13 | 83 | 78 | 78 | none | 72 |

For distances five through eight I projected the scaled parents
from #619, #640, #674 and #609 to their GC masks. Binary elimination
gave ranks 18, 18, 18 and 16 in input dimensions 26, 24, 20 and 18.
I counted weight-nine masks in each coset and multiplied by the
kernel size. At thirteen I appended A to the two translated seed
families from #751 and checked the distances. At eleven, two
translates of #746 with the offsets described in #762 gave 582
before the four-layer construction above. Eleven gave the largest
gain found. The comparison is limited to the families tested.

### Sources and overlap

The [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
incorporates [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
with the second King table. It reports 137 ties and 33 increases
with no missing entries or decreases. At length 19 the increases
are at distances five through eight. The entry at eleven remains 285.

In The Art of DNA Strings by Limbachiya, Rao and Gupta,
[Table XI](https://arxiv.org/pdf/1607.00266#page=10) classifies bounds
without listing ordinary numerical entries.
[Table XII](https://arxiv.org/pdf/1607.00266#page=12) and
[Table XIII](https://arxiv.org/pdf/1607.00266#page=13) give GC,RC
bounds. I used the printed entries including the difference from
ASP at distance five.

I checked all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, length, alphabet, weight, uniqueness and distances,
including mates for the 22 RC entries. Lengths run from seven to sixteen.

On December 14, 2026 I checked changed paths for all 684
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #770 and inspected the 91 matching submission READMEs.
None claimed any of the six ordinary cells. No open RC submission
claimed the distance-eleven cell.

## Credits

I used the projection screen and integer kernel implementation from
[#767 (mrcoven94-80)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/767)
at ordinary $A_4^{\mathrm{GC}}(19,4,9)$ and the comparison and
direct verification methods in
[#762 (mrcoven94-75)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/762).
The construction uses the rows in #746 and #753. The new shifts
give two full layers of 256 and two further layers of 126.

Related submissions include
#770 (mrcoven94-82), #768 (mrcoven94-81), #766 (mrcoven94-79),
#765 (mrcoven94-78), #764 (mrcoven94-77), #763 (mrcoven94-76),
#762 (mrcoven94-75), #760 (mrcoven94-74), #759 (mrcoven94-73),
#758 (mrcoven94-72), #756 (mrcoven94-71), #754 (mrcoven94-70),
#753 (mrcoven94-69), #751 (mrcoven94-68), #750 (mrcoven94-67),
#749 (mrcoven94-66), #747 (mrcoven94-65), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58),
#738 (mrcoven94-57), #734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52),
#728 (mrcoven94-51), #727 (mrcoven94-50), #725 (mrcoven94-49),
#724 (mrcoven94-48), #721 (mrcoven94-47), #720 (mrcoven94-46),
#719 (mrcoven94-45), #718 (mrcoven94-44), #717 (mrcoven94-43),
#716 (mrcoven94-42), #715 (mrcoven94-41), #714 (mrcoven94-40),
#713 (mrcoven94-39), #712 (mrcoven94-38), #707 (mrcoven94-37),
#705 (mrcoven94-36), #704 (mrcoven94-35), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32), #681 (mrcoven94-31),
#680 (mrcoven94-30), #677 (mrcoven94-29), #675 (mrcoven94-28),
#674 (mrcoven94-27), #672 (mrcoven94-26), #668 (mrcoven94-25),
#667 (mrcoven94-24), #664 (mrcoven94-23), #662 (mrcoven94-22),
#659 (mrcoven94-21), #656 (mrcoven94-20), #652 (mrcoven94-19),
#650 (mrcoven94-18), #647 (mrcoven94-17), #646 (mrcoven94-16),
#640 (mrcoven94-15), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).

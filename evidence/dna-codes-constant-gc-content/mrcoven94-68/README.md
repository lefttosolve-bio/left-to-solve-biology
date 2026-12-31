# 72 ordinary constant-GC words of length 18 and minimum distance 13

$$
\boxed{72\le A_4^{\mathrm{GC}}(18,13,9)\le150}
$$

The construction adds 26 words to the first Gaborit–King table's 46
(+56.52%). It exceeds the doubled Aboluion–Smith–Perkins value of 42 by
30 (+71.43%). This submission claims only the ordinary table cell
$(18,13,9)$. There is no reverse-complement condition. The exact maximum
is open.

Two seeds on a pair of nine-point planes generate the 72 words. The
upper certificate uses positive semidefinite kernels on the constant-GC
space, integer occupancies, a local bound on the number of distant
neighbors and a parity correction for 151 words. The parity term alone
changes the final comparison from a shortfall of 105,856 to a strict
contradiction by 143,840.

## Reproduction

Run `python -I run.py > result.txt` under Python 3.12. The first JSON
line contains `table`, `n`, `d`, `w`, all 72 literal strings in `words`,
an unordered distance histogram indexed from zero and the upper proof
totals. The second line matches `claim.json` exactly. The verifier needs
only the standard library and uses integer arithmetic throughout.

The prescribed offline one-CPU run in
`lts-biology-run:ba0c7bb96b07`, with only `run.py` mounted read-only,
took 1.140 seconds including startup and emitted 1,874 bytes. A repeat
in that image with Python 3.12.16 and `resource.getrusage` measured
11,264 KiB peak process RSS. Both outputs matched the local run byte
for byte. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Use two copies of the grid $\mathbb F_3^2$. Number a point $(r,c)$
in copy $k$ by $9k+3r+c$, starting at zero. Two 18-bit integers $g,t$
give the two bits of each letter, least significant bit first. Decode
$2g_i+t_i$ in the zero-based alphabet ATCG. The seeds are

| $g$ | $t$ |
| ---: | ---: |
| 6751 | 99874 |
| 6124 | 69753 |

In both copies and both masks simultaneously, move every bit at
$(r,c)$ to $(r+p,c+q)$ modulo three. Take all nine translations
$(p,q)$. For each resulting row, XOR every digit by the same element
of $\{0,1,2,3\}$. Each seed has nine high bits set. The letter shift
either keeps those bits or complements them, preserving weight nine.

I searched for pairs of translation orbits. For two unshifted rows,
tabulate the four possible XOR differences across the coordinates.
Every pair of shifted versions has distance at least 13 precisely when
each difference occurs at most five times. This forces the two balanced
high masks to be at binary distance 8 or 10, since their distance is
even and lies between 8 and 10. I applied this filter before testing
low masks. I found a 68-word construction under cyclic translation on
17 positions, then found the two compatible nine-point orbits above.

The verifier checks the lengths, alphabet, GC counts and distinctness
of the actual strings, then compares every unordered pair character by
character. A separate audit encoded each character by one set bit in
a four-bit block and reproduced these counts from Docker stdout.

| Distance | Pairs |
| ---: | ---: |
| 13 | 1,512 |
| 14 | 648 |
| 15 | 288 |
| 16 | 0 |
| 17 | 0 |
| 18 | 108 |
| Total | 2,556 |

A separate extension test enumerated the 24,310 weight-nine masks up
to complementation. None has distance 8 or 10 to every high mask of
the 18 unshifted rows. Hence no single word can be added with the
whole code fixed. This test says nothing about changing several rows.

## Upper bound

Suppose an arbitrary code has at least 151 words. Keep exactly $m=151$.
All scores below count ordered pairs including the diagonal.

### Association-scheme kernels

For a pair of words let $r$ count positions changing from GC to AT.
Exactly $r$ also change from AT to GC. There are $u=9-r$ common
positions in each class. Among them let $j,t$ count disagreements in
GC and AT respectively. The Hamming distance is $h=2r+j+t$.

For a triple $(a,b,\ell)$ put
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. With falling factorials $(s)_k$,
use zero when $u<\max(a,b)$ and otherwise define

$$
P_{ab\ell}(r,j,t)=K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

These are Gram kernels. Choose disjoint sets of $a$ GC positions and
$b$ AT positions. A word's feature vanishes if any specified class
fails. Otherwise multiply the signs $(-1)^{t_i}$ of its low bits on
those positions. Multiply also by the product of $g_p-g_q$ for a
list of $\ell$ ordered pairs of unused positions, all endpoints
distinct. Sum outer products over the choices and divide by $2^\ell$.

Indeed the two sign sums give the two coefficients $K$. A positive
contrast uses one common GC and one common AT position. A negative
one uses two positions with opposite class changes. Choosing the $i$
negative contrasts and assigning distinct endpoints gives the displayed
sum. The two orientations per pair account for the divisor. Thus each
kernel has nonnegative total over any code.

The occupancy kernel $Q=\binom{u-j}{2}$ counts shared patterns of two
exact GC letters in two specified positions. The score adds each
kernel and its class exchange ($j,t$ swapped), with these weights.

| Kernel | Multiplier |
| --- | ---: |
| $P_{002}$ | 11 |
| $P_{100}$ | 768 |
| $P_{101}$ | 352 |
| $P_{110}$ | 2,176 |
| $P_{200}$ | 1,632 |
| $Q$ | 10,880 |

### Minimum total from occupancy and parity

For $Q$ there are $4\binom{18}{2}=612$ bins and
$151\binom92=5436$ hits. Its total is the sum of squared bin sizes.
Moving a hit from a larger bin to one smaller by at least two reduces
that sum. The minimum therefore has 72 bins of size eight and 540
of size nine. The AT exchange gives the same lower bound. Together
they contribute at least

$$
2\cdot10880(72\cdot8^2+540\cdot9^2)=1052052480.
$$

For each unordered pair of coordinates, partition the 151 words by
their two class bits. At least one of the four counts is odd. In that
class pattern the sum of the products of the two low-bit signs is an
odd integer, so its square is at least one. The GC-GC and AT-AT
patterns appear in $P_{200}$ and its exchange. The two mixed
patterns each appear in $P_{110}$ and again in its exchange. Thus
every coordinate pair contributes at least $\min(1632,2\cdot2176)$
from these separate Gram terms. The total score is at least

$$
1052052480+153\cdot1632=1052302176.
$$

### A bound in each row

Fix a center word. If $x$ other words are at distance 18 and $y$ at
distance 17, then

$$
5x+2y\le62.
$$

For a violation one can select $a$ words at distance 18 and $b$ at
distance 17 for one of the following 14 pairs. The verifier checks
coverage for every $x+y\le150$.

| $a$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $b$ | 32 | 29 | 27 | 24 | 22 | 19 | 17 | 14 | 12 | 9 | 7 | 4 | 2 | 0 |

To rule out a pair, repeat each selected distance-18 word $s$ times
and each distance-17 word $t$ times. Let $k=as+bt$ and $e=bt$.
These copies have $e$ matches to the center across all coordinates.
Let $B(H,P)=P\binom{q}{2}+rq$ where $H=Pq+r$ and $0\le r<P$.
This is the minimum number of unordered collisions for $H$ hits
in $P$ bins, by the same balancing argument.

Count agreements between unordered pairs of copies in 18 bins for
the center symbols and 54 for the other symbols. Different words
agree in at most five positions, copies of the same word in 18. Thus

$$
B(e,18)+B(18k-e,54)
\le5\binom{k}{2}+13\left(a\binom{s}{2}+b\binom{t}{2}\right).
$$

Testing $(s,t)=(1,1),(2,1),(3,2)$ contradicts this inequality in
all cases except $(9,9)$ and $(11,4)$.

For the two exceptions define
$F(i,j)=A\binom{i}{2}+Bij+C\binom{j}{2}$.

| $(a,b)$ | $A$ | $B$ | $C$ | $U$ | $V$ | $L$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (9,9) | 9 | 6 | 4 | 39 | 27 | 105 |
| (11,4) | 4 | 3 | 2 | 16 | 12 | 40 |

For each of the 54 noncenter bins let $i,j$ be its occupancies
from the two sets of neighbors. The verifier checks
$F(i,j)\ge Ui+Vj-L$ for every $0\le i\le a$, $0\le j\le b$.
The sums of $i,j$ are $18a,17b$. Each distinct pair contributes
its nonnegative weight at most five times. In both cases the constants
give the contradiction

$$
5F(a,b)\ge\sum F(i,j)\ge18aU+17bV-54L>5F(a,b).
$$

### Final score comparison

The program enumerates all 153 allowed off-diagonal types. A separate
check enumerated the contrast pairs directly for all 385 types,
including distances below 13. The score equals
$9600+8704(h-14)(h-15)$.

| Distance | Score |
| --- | ---: |
| 0 | 1,837,440 |
| 13, 16 | 27,008 |
| 14, 15 | 9,600 |
| 17 | 61,824 |
| 18 | 114,048 |

Above 27,008 the excess is $17408\cdot2$ at distance 17 and
$17408\cdot5$ at 18. Summing the row bound gives at most

$$
151(1837440+150\cdot27008+17408\cdot62)=1052158336.
$$

This is 143,840 below the required total. The contradiction excludes
151 words and hence every larger code. No step assumes that the
hypothetical code has the symmetries of the construction.

## Comparison and scope

I ranked the constructions checked by percentage improvement over
the largest of the first three numeric columns. I also required a
strict improvement over twice any matching open RC construction.
The last column is the smallest integer that would clear the open
comparison and strictly exceed the selected ratio $72/46$. Blank
RC coverage is shown as “none”.

| $d$ | First table | Twice ASP | Twice survey RC | Twice open RC | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 26,357,760 | 22,532,224 | 22,464,576 | 50,012,160 (#659) | 50,012,161 |
| 5 | 5,601,024 | 1,399,248 | 1,399,248 | 4,292,096 (#646) | 8,766,821 |
| 6 | 1,400,704 | 1,399,248 | 1,477,544 | 1,562,880 (#675) | 2,312,678 |
| 7 | 97,520 | 87,264 | 87,264 | 114,276 (#672) | 152,641 |
| 8 | 87,516 | 21,816 | 87,264 | 51,480 (#598) | 136,982 |
| 9 | 5,508 | 5,382 | 5,382 | 6,400 (#704) | 8,622 |
| 12 | 180 | 98 | 98 | 144 (#583) | 282 |
| 13 | 46 | 42 | 42 | none | 73 |

Doubling an RC code at the same weight is valid because reverse
complementation preserves distance and GC count, and the RC
condition separates the two copies, including each word and its own
mate. When a source maximizes over weights I use its number as a
conservative benchmark.

The first [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
incorporates [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription to King's RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties, 33 increases, zero decreases and no missing
cells. The length-18 changes end at distance nine, leaving 21 at
distance thirteen.

[Table XI of The Art of DNA Strings by Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10)
identifies applicable kinds of bounds, including ordinary GC. It
has no numerical ordinary cells. The survey column doubles the
printed values of [Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12),
which impose both GC and RC. Table XIV omits GC.

I checked the declared sizes, uniqueness, alphabets, lengths and
GC counts of all 36,696 words across 39 entries in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Lengths range from seven to sixteen. On December 14, 2026 I checked
the paths of 664 [open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #749 and then the new #750. I inspected all 76 matching
submission READMEs. The credits below plus #60, #98, #302, #371,
#396, #455 and #480 account for all of them. None claims an eligible
ordinary cell. No matching open RC claim was found for distance 13.

### Limits of the search

The [problem's verification note](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
asks for an explicit list. At distances four through eight even the
smallest first-table entry requires at least $87516\cdot18=1575288$
bytes as literal characters before separators. These rows exceed the
stdout budget.

At distance nine I checked the 14-generator parent from
[#704](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/704).
It has 16,384 words and minimum distance nine. Any coordinate-wise
assignment of two of four symbols to GC is a nonzero binary linear
form on the two bits followed by an optional flip. If the 18 forms
have nonzero sum on the parent, only 8,192 inputs have odd GC count
for any choice of flips. Otherwise, matching the sums in the two
halves of nine positions gave 23,268 assignments. I checked their
409,920 offset classes, obtaining at most 6,400 words. Specifically,
for projected span $V$ and offset $s$ the weight-nine population is

$$
2^{14-18}\sum_{z\in V^\perp}(-1)^{z\cdot s}
[X^9](1-X)^{|z|}(1+X)^{18-|z|}.
$$

This follows from character orthogonality on the span, accounting
for the multiplicity of each mask. A Walsh transform evaluates all
offset classes. This screen concerns that parent only.

At distance twelve the paired construction discussed in #746 gave
256 words (+42.22% over 180). I also checked an affine-plane version
with one input bit per grid point and even input parity. Use opposite
class bits at corresponding grid points. For the low bit sum the input
bits at the other points in the same row or column on the first grid,
and in the same row or same diagonal of slope $-1$ on the second,
modulo two. Exhaustive comparison gave 19,968 pairs at distance 12
and 12,672 at 16.

The selected gain is the largest among these trials. There is no
claim of optimality across all possible constructions. Only the
distance-13 certificate enters the reported interval.

## Credits

The two-mask representation and comparison methods build on #704,
#734 and #746. The upper proof uses the sign and contrast kernels
and integer occupancy approach of the related submissions. The
local neighbor inequalities and odd-pattern correction above are
included in full so the verifier is self-contained.

#750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65),
#746 (mrcoven94-64, ordinary $A_4^{\mathrm{GC}}(18,11,9)$),
#745 (mrcoven94-63, RC at $(12,3,6)$),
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
#552 (marko-vasic-1), #475 (mrcoven94-2), #443 (Nyovelt-1),
#421 (mrcoven94-1).

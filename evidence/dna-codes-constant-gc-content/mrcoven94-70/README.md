# 64 ordinary constant-GC words at (14, 10, 7)

$$
64 \le A_4^{\mathrm{GC}}(14,10,7) \le 132.
$$

This claims one cell in the first table. There is no reverse-complement
condition. The exact maximum remains open.

| Comparison | Size | Added | Increase |
| --- | ---: | ---: | ---: |
| Gaborit and King (2010), credited to SAMP (2011) | 49 | 15 | 30.61% |
| Twice Aboluion, Smith and Perkins (2012) | 42 | 22 | 52.38% |
| Twice the 26 reverse-complement representatives in owhs (2026) | 52 | 12 | 23.08% |

Run `python -I run.py` with Python 3.12. It needs no input. The first
JSON line gives the parameters, 64 literal strings in `words`, counts
of unordered pairs by distance starting at zero and the two upper
certificates. The last line matches `claim.json`. All checks use
standard-library integer arithmetic and the program rejects optimized
mode. No search or numerical optimizer is needed to reproduce the proof.

## A pair of positions for each message bit

Take the 64 binary vectors of length seven and even weight. Number
their bits from zero, least significant first. Bit $x_i$ controls
positions $2i$ and $2i+1$. Their GC bits are $x_i$ and $1-x_i$.
Consequently each pair has exactly one GC letter and the GC pattern
determines the message.

Each position also has a mask from the corresponding row of `CUTS`.
Its low bit is the parity of the intersection of the mask with the
message. Index `ATCG` from zero by twice the GC bit plus the low bit.
The first mask in each row applies to the first position of its pair.

| Bit | First mask | Second mask |
| ---: | ---: | ---: |
| 0 | 14 | 22 |
| 1 | 25 | 41 |
| 2 | 49 | 81 |
| 3 | 37 | 67 |
| 4 | 13 | 73 |
| 5 | 19 | 69 |
| 6 | 7 | 35 |

For a message difference of weight two, four positions differ in
their GC bits. We need six more disagreements from the other ten
positions. Each mask splits the other six message bits into two sets
of three. It separates nine of their fifteen unordered pairs, the
most possible. Over all 14 masks there are $14\cdot9=126$ separations,
exactly the $21\cdot6$ required. This gives a small search. Choose
two balanced splits per row, subtract their contributions from a
budget of six for each pair of bits and backtrack if any budget
becomes negative. On completion check that each weight-four difference
gets at least two extra disagreements. Weight six already changes
twelve positions.

The verifier constructs every word and checks its length, alphabet
and GC count. It checks distinctness and compares the strings directly
at all 14 positions of each of the 2,016 unordered pairs.

| Distance | 10 | 12 | 14 |
| --- | ---: | ---: | ---: |
| Pairs | 1,568 | 224 | 224 |

## Upper certificates

Both arguments use ordered pairs including self-pairs. For a family
of $P$ patterns with $L$ total hits among the words, the number of
shared patterns summed over ordered pairs is the sum of squared
pattern occupancies. Its lower bound is

$$
Q(L,P)=(P-e)q^2+e(q+1)^2,\qquad L=qP+e,\quad 0\le e<P.
$$

Moving one hit from a larger occupancy to a smaller one decreases
the sum if the counts differ by at least two. This proves the bound
even if balancing every pattern at once is impossible.

If $r$ GC positions change to AT, then $r$ AT positions change to GC.
Let $j,t$ count letter disagreements on the common GC and common AT
positions respectively. The Hamming distance is $2r+j+t$. For each
certificate the program enumerates all such types at distance at
least ten. If the diagonal score is $S$ and the maximum off-diagonal
score is $B$, any $m$ words have total score at most
$mS+m(m-1)B$. A strict contradiction at $m$ excludes all larger sizes
by taking subsets.

### Direct association-scheme PSD and occupancy dual

Take $m=137$. Both common class sizes are $u=7-r$. Write
$x=u-2j$, $y=u-2t$, $a=u-j$ and $b=u-t$. Thus $a,b$ count exact
GC and AT agreements. The following terms define the score in
`direct_dual`.

| Term | Coefficient |
| --- | ---: |
| $[u(u-1)]^2-2u^2r^2+[r(r-1)]^2$ | 97 |
| $(x+y)[u(u-1)-r^2]$ | 1,248 |
| $(x^2+y^2-2u)/2$ | 15,288 |
| $xy$ | 936 |
| $\binom{u}{2}$ | 2,184 |
| $a\binom{b}{2}+b\binom{a}{2}$ | 57,408 |

The first four kernels are positive semidefinite (PSD). Here is a
Gram representation. For each word let $g_i$ be the GC indicator.
Use two signs per position, one for each class. A sign is zero
outside its class, and is $+1,-1$ on C,G or on A,T respectively.
The two sums of sign products across positions for a pair of words
are $x$ and $y$.

1. Use features $(g_p-g_q)(g_s-g_v)$ over ordered distinct endpoints
   and divide the kernel by four. Each contrast in the product of
   two words joins common GC to common AT with positive sign or joins
   opposite changes with negative sign. Both orientations contribute
   equally. With two positive contrasts there are $[u(u-1)]^2$ choices
   after removing orientations. With one negative there are $2u^2r^2$,
   and with two negatives there are $[r(r-1)]^2$.
2. Use one class sign and one contrast on two other positions. Sum
   over both classes and divide the kernel by two. Choosing a common
   sign position leaves $u(u-1)$ positive and $r^2$ negative choices
   up to orientation.
3. Use products of two signs of the same class on unordered pairs of
   positions. Squaring each sign sum counts the $u$ common positions
   on its diagonal, then counts each distinct pair twice.
4. Use a GC sign times an AT sign and sum over their positions.

Each Gram kernel sums to a nonnegative multiple of a sum of squares.
The last two terms count pairs of AT positions regardless of letter,
then triples of exact letters with a one-to-two split between the
classes in either order. Their combined guarantee is

$$
H=2184 Q(21m,91)+2\cdot57408 Q(147m,8736).
$$

There are $14\binom{13}{2}2^3=8736$ possible triples for each
orientation. Each word hits $7\binom{7}{2}=147$ of them.
A numerical linear program suggested the terms. Solving the tight
score equalities over the rationals and clearing denominators gave
the displayed integers. Only the integer inequalities are used.

| Types | $S$ | $B$ | $H$ | Ceiling | Gap |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 87 | 18,516,708 | 171,108 | 5,741,899,800 | 5,724,873,252 | 17,026,548 |

This gives an upper bound of 136 directly on the length-14 space.

### Shortening sharpens the bound to 132

Any 133 words have 34 sharing the same first letter. If the letter
is AT, interchange the two classes everywhere by a fixed alphabet
permutation. This preserves distance and weight seven at length 14.
Delete the shared GC letter. The resulting $m=34$ words have length
13, weight six and distance at least ten.

Now $a=6-r-j$ and $b=7-r-t$. Use the score

$$
2\binom b2+2a+ab.
$$

These are three incidence Gram kernels for exact letters. They count
two AT positions, one GC position and a GC position paired with an AT
position. Since $a+b\le3$ off the diagonal, the score is at most
six. The diagonal is 96. The three occupancy bounds give

$$
2Q(21m,312)+2Q(6m,26)+Q(42m,624)
=10000 > 34\cdot96+34\cdot33\cdot6=9996.
$$

Here the pattern counts are $4\binom{13}{2}$, $2\cdot13$ and
$4\cdot13\cdot12$. The verifier checks all 57 allowed types.
This excludes the shortened set and hence excludes 133 original words.
The argument applies to arbitrary ordinary codes. It uses no pairing
of positions or closure assumption on those codes.

## Choosing the cell

I compared each trial to the largest benchmark in its row. An RC code
can be doubled by adjoining all reverse complements. The condition
includes each word against itself, so the two halves are disjoint.
Reverse complementation preserves distances, and the RC condition
covers pairs from different halves. I kept the doubled ASP benchmarks
even where the source permits a choice of weight.

The last column is the smallest integer strictly above $64/52$ times
the row maximum. The chosen gain is the largest I obtained in the
tested families. This comparison cannot establish the best possible
gain across all constructions.

| Distance | Ordinary GK | Twice ASP | Twice owhs RC | Twice open RC | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1,537,536 | 1,537,536 | None | 1,736,128 (#715) | 2,136,773 |
| 4 | 439,296 | 384,384 | None | None | 540,673 |
| 5 | 28,032 | 23,756 | None | 54,912 (#713) | 67,585 |
| 6 | 7,424 | 7,424 | None | 8,192 (#732) | 10,083 |
| 7 | 1,856 | 1,592 | None | None | 2,285 |
| 8 | 512 | 416 | None | 640 (#721) | 788 |
| 9 | 112 | 98 | 104 | None | 138 |
| 10 | 49 | 42 | 52 | None | 65 |

The [Gaborit and King tables (2010)](https://rambutan.umassmed.edu/king/dnacodes.html)
credit the first-table entry at ten to [Smith, Aboluion, Montemanni
and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with the GK RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The numbers agree with Tables XII and XIII of [Limbachiya, Rao and
Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10).

I checked all 39 records of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Only two have length 14. Both are RC. I doubled the actual lists of
52 and 26 representatives and checked minimum distances nine and ten.
On December 14, 2026 I checked changed paths for 668 [open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #753 and reviewed 78 matching READMEs. The four relevant RC
claims appear in the table. PR #567 covers RC distance eleven. I found
no ordinary claim in the eight cells.

### Trial details

At distances three to five a compact JSON array of literal words
would already exceed the output budget at the sizes in the last
column. Even 67,585 words require $17\cdot67585+1$ bytes in that format.

At six I tried all ordered choices of two positions to fix to C and
A in the 16-position construction of #717, following the shortening
idea of #750. There were 144 choices giving 9,792 words and 96 giving
9,632. The two evaluations on the binary affine low masks are independent,
so exactly eight of 32 low masks in each retained block survive.

At six and eight I screened the additive parents from #732 and #721.
For each coordinate I tried the three nonzero binary linear forms on
the two letter bits as possible GC bits. I matched partial XORs to
get zero total form, then counted weight-seven words for each
translation of the projected space. This suffices when seeking more
than half the parent, since a nonzero total form gives exactly half
odd weights. These trials reached 8,192 and 640 words respectively.

At seven I used two seven-position blocks with a simultaneous cyclic
shift. I tested 3,528 generator sets of binary dimension twelve and
minimum distance at least seven. They came from two dimension-two
subspaces over the eight-element field, one for each cubic factor of
$z^7-1$ over the binary field. The same GC screen gave at most 1,856.

At nine I took the first 14 affine points of the quaternary ovoid
used in #749, in lexicographic order of the two field parameters.
The projection search gave 130 words. At ten I tried the balanced
splits above. I checked all $\binom{14}{7}2^{14}=56{,}229{,}888$
weight-seven strings for a possible addition to the resulting list.
Only the 64 listed strings had just one codeword within distance nine,
counting themselves. All others had at least two. This rules out a
single addition to this particular list. These searches are separate
from the proof of the interval.

## Reproduction checks

With only `run.py` mounted read-only, the offline Docker command in
`lts-biology-run:ba0c7bb96b07` took 1.051 seconds including startup.
It emitted 1,575 bytes. A second run with Python 3.12.16 measured
11,136 KiB peak process RSS and gave identical output. Both `-O`
and `-OO` exited with status 1 and empty stdout. An independent
calculation packed each output word in base four, verified every
distance and reproduced both dual totals using falling factorials
and successive odd increments for squared counts.

## Credits

[PR #749 (mrcoven94-66)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/749)
at $(17,10,8)$ and [PR #734 (mrcoven94-56)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/734)
at $(16,10,8)$ supplied the mask and dual methods. The seven pairs of balanced
splits give the construction here. The shortened score supplies
the final upper bound. Other related work includes #753 (mrcoven94-69),
#751 (mrcoven94-68),
#750 (mrcoven94-67), #747 (mrcoven94-65), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61) and
#741 (mrcoven94-60). Further submissions checked, by PR and directory,
are listed below.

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

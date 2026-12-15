# 3,114 ordinary constant-GC words at (19, 10, 9)

$$
3{,}114 \le A_4^{\mathrm{GC}}(19,10,9) \le 73{,}990.
$$

This claims one ordinary table entry. The minimum distance is ten,
attained by 244,115 of the 4,846,941 unordered pairs. Every word
has exactly nine C or G letters. The exact maximum remains open.

| Comparison | Earlier size | Words added | Increase |
| --- | ---: | ---: | ---: |
| Gaborit–King first table | 2,047 | 1,067 | 52.13% |
| Twice Aboluion–Smith–Perkins | 1,920 | 1,194 | 62.19% |
| Twice [#714](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/714) | 2,232 | 882 | 39.52% |

The construction uses 34 translates of a 256-word space. A choice
of the GC test in each position makes 32 entire translates have
odd GC weight after shifting. Filtering them at weight nine gives
the 3,114 words. The verifier also checks that this is the largest
layer for the 24 projections and all binary shifts specified below.

## Reproduction

Run `python -I run.py > result.txt` in Python 3.12. The first JSON
line gives the parameters, the explicit sorted list in `words`, the
unordered pair counts indexed by distance and the upper certificate
totals. The second line matches `claim.json` byte for byte. The
program uses only standard-library integer arithmetic and reads no
files.

The prescribed one-CPU, offline, read-only Docker run with only
`run.py` mounted in `lts-biology-run:ba0c7bb96b07` took 4.94 seconds
including startup and emitted 69,023 bytes. A repeat with memory
instrumentation on Python 3.12.16 took 4.92 seconds and measured
13,696 KiB peak process RSS with `resource.getrusage`. Both outputs
matched the local run. Both `-O` and `-OO` exited 1 with empty stdout.

The program checks lengths, alphabet, GC counts and distinctness
on the literal strings. It packs each letter as one set bit in its
own four-bit field. XOR of two packed strings has two set bits per
disagreement. The program checks the resulting distance for every
pair. An independent audit compared the emitted strings character
by character and recovered the same counts.

| Distance | Pairs | Distance | Pairs |
| ---: | ---: | ---: | ---: |
| 10 | 244,115 | 15 | 203,644 |
| 11 | 65,370 | 16 | 1,314,308 |
| 12 | 778,746 | 17 | 76,026 |
| 13 | 140,790 | 18 | 236,750 |
| 14 | 1,782,586 | 19 | 4,606 |

## Choosing the cell

All rows have length 19 and GC weight nine. I compared increases
against the largest available value in each row. Adjoining reverse
complements doubles a valid RC family since the two parts are
disjoint and separated, and the operation preserves distances and
GC count. I used published RC figures even where the authors allow
another weight. This makes the screen conservative.

| Distance | First table | Twice ASP | Twice survey GC,RC | Twice open RC | Trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 756,760,576 | 94,204,160 | 94,204,160 | 1,012,214,016 (#625) | size limit |
| 4 | 94,595,072 | 47,295,520 | 47,295,520 | 189,505,536 (#630) | size limit |
| 5 | 22,404,096 | 2,955,592 | 1,477,544 | 19,397,632 (#619) | size limit |
| 6 | 5,922,048 | 1,477,544 | 1,477,544 | 4,708,832 (#640) | size limit |
| 7 | 370,128 | 184,504 | 184,504 | 300,650 (#674) | size limit |
| 8 | 92,378 | 23,084 | 23,084 | 72,644 (#609) | size limit |
| 9 | 7,038 | 7,356 | 7,356 | 12,932 (#712) | 12,320 |
| 10 | 2,047 | 1,920 | 1,920 | 2,232 (#714) | 3,114 |
| 11 | 615 | 570 | 570 | none | 234 |
| 12 | 213 | 198 | 198 | none | 117 |
| 13 | 83 | 78 | 78 | none | 44 |
| 14 | 38 | 36 | 36 | none | 44 |

I read the [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html),
which incorporates [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
the [available text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits the numerical cells. I used [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
against King's second table. It lists 137 ties and 33 increases,
with no omissions or decreases. At length 19 the increases are at
distances five through eight.

[Table XI of The Art of DNA Strings by Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10)
classifies types of bounds. Its ordinary GC row has no numerical
entries. The survey column above doubles the GC,RC values printed
in [Table XII](https://arxiv.org/pdf/1607.00266#page=12) and
[Table XIII](https://arxiv.org/pdf/1607.00266#page=13), including
the difference from ASP at distance five. Table XIV omits GC weight.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for sizes, lengths, alphabets, weights, distinctness and distances,
including mates for RC. Lengths range from seven to sixteen.
On December 14, 2026 I checked the changed paths of all 661
[open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #746 and inspected the 73 matching READMEs. These are the
66 credited submissions below plus #60, #98, #302, #371, #396,
#455 and #480. None claims any ordinary cell in the comparison.

The [verification note](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
requires an explicit list. Even the smallest first-table size for
distances three through eight requires 1,755,182 bytes for the
letters alone, above the 950,000-byte output budget.

For distance nine I used the 14 rows of #712 on the outside
coordinates with high plane $y$, low plane $x$ and an added
coordinate. The extra generator flips every outside high bit
and the new low bit. At distances eleven and twelve I used the
field spans of the last five and last four rows of `ROWS`,
respectively, with the GC projection below. For thirteen and
fourteen I used the quaternary simplex code, taking the first
19 lexicographic triples with first nonzero entry one as columns
and using the high bit for GC. I optimized binary shifts of these
fixed projections using the Walsh transform and checked all
distances. The best percentage among these trials is at ten.
The screen does not bound unexplored constructions.

## Construction at distance ten

The parent follows the extended quadratic-residue approach of
[#701](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/701)
and #714. Use digits $0,1,2,3$ for $0,1,\omega,1+\omega$ over
the field of four elements with $\omega^2=1+\omega$. In two
binary planes $(x,y)$ read digit $2x_i+y_i$ with bit zero first.
Addition is XOR and multiplication by $\omega$ sends $(x,y)$
to $(x\oplus y,x)$.

For provenance, index columns by the residues modulo 29 and infinity.
For each finite $i$ put 2 at $i$ and infinity, 1 at finite $j$
when $j-i$ is a nonzero square, and 0 elsewhere. Let
$E=(1,2,5,7,13)$ and $B$ list the remaining integers from 1 to 14
in increasing order. Reduce the rows over the field, clearing
pivots above and below in column order $E,-E,\infty,B,-B,0$.
Deleting the first eleven columns of the fifteen independent
reduced rows gives `ROWS`. The program includes these rows directly.

Let $P$ be the span of the last four rows. Let $Q$ consist of zero
and all three nonzero multiples of each of the first eleven rows.
This retains parent words with at most one nonzero deleted digit.
The verifier checks $|P|=256$, $|Q|=34$ and $|P+Q|=8704$. It checks
the minimum distance of the parent on differences $p+q+q'$,
using closure of $P$ under addition.

For masks $U=245214$, $V=287281$ and $s=514048$, take

$$
g=(x\mathbin{\&} V)\oplus(y\mathbin{\&} U)\oplus s,
\qquad
t=(y\mathbin{\&} V)\oplus(x\mathbin{\&}(524287\oplus V)).
$$

Every bit of $U\lor V$ is one, so the two outputs at a position
give a permutation of the four digits. Keep words with exactly
nine set bits in $g$. Read $2g_i+t_i$ in zero-based `ATCG` order.

I searched 715 choices of $E$ containing 1 and also sampled 12,000
column orders. For each I tested projection masks $(u,v)$ formed
by adding a member of $P$ to one of the first eleven rows and
requiring $u\lor v=524287$. This gives 24 choices for the displayed
parent. For the selected choice only the last two offsets in
$Q$ have odd unshifted GC parity, and the shift has odd weight.

### Checking the shift search

For each of the 24 projections let $L$ be the unshifted linear
GC mask map and $S=L(P)$. The verifier checks that $|S|=256$.
It eliminates the pivot bits of a basis of $S$. The masks on the
eleven nonpivot bits form a set of 2,048 representatives, one per
coset. Write $R$ for reduction to a representative. Tabulate
$T(a)$, the number of weight-nine masks among $a\oplus S$.
For each representative $a$ the number of surviving words is

$$
\sum_{q\in Q} T(a\oplus R(L(q))).
$$

Adding an element of $S$ to the shift permutes each translate.
Thus the maximum 3,114 checked by `check_shifts` covers every
19-bit shift for these projections.

I separately checked whether one more word could be appended.
For each of 92,378 GC masks and each ten-bit prefix of the low
plane, start with a bit set of all 512 suffixes. For an existing
word, the mismatches from the class mask and low prefix are fixed.
Intersect with the suffixes supplying the remaining mismatches on
positions with equal classes. Every intersection eventually became
empty. This auxiliary check covers 48,432,676,864 possible words
and establishes maximality under inclusion only. The staged verifier
does not rely on or repeat that search.

## Upper bound for every ordinary code

Suppose there are at least $m=73991$ words and keep exactly $m$.
Sum over ordered pairs including the diagonal. If $r$ positions
change from GC to AT then $r$ change the other way. There are
$u=9-r$ common GC and $v=10-r$ common AT positions. Write $j,t$
for their respective disagreement counts. Distance is $2r+j+t$.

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
is wrong. Otherwise multiply its low-bit signs on the selected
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

A numerical LP guided the search. I subtracted each guaranteed
total divided by $m^2$ from each kernel, scaled the diagonal to
one and minimized the sum of nonnegative weights subject to every
allowed off-diagonal score being at most $-1$. I undid the scaling,
rounded the weights to integers after multiplication by $10^{15}$
and discarded zeros. Only the final integers enter the proof.

The verifier checks 83 positive semidefinite terms and five
occupancy terms in `COEFF`. Let $H$ be the weighted occupancy
lower bound, $S$ the combined diagonal and $U_0$ the largest
combined score among the 315 triples with $0\le r\le9$,
$0\le j\le9-r$, $0\le t\le10-r$ and $2r+j+t\ge10$.

```text
S                      73991878457407471739
U0                         1131499917832033
H                 11669247698644037356993404
H - m S - m(m-1) U0    11856703267641068085
```

The positive difference contradicts the upper estimate
$mS+m(m-1)U_0$ on the same sum. A separate calculation multiplying
the sign polynomials and counting endpoint matchings with binomial
coefficients and factorials gave the same difference.

## Credits

The projection search builds on the parent constructions in
#701, #712 and #714 and the focused GC layer in #734. The integer
kernel checks adapt #741 (mrcoven94-60, (13,6,6) RC) and #734.
The historical tables, survey, transcription and owhs repository
are linked above. Related entries are #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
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

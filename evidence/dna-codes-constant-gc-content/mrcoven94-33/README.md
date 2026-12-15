# 6,076 reverse-complement representatives at (20, 10, 10)

$$
6{,}076 \le A_4^{\mathrm{GC,RC}}(20,10,10) \le 134{,}478.
$$

This adds 3,208 representatives to both historical lower bounds, an
increase of 111.85%. Adjoining reverse complements gives 12,152
distinct words of GC weight ten. The minimum distance is ten, attained
by 1,818,444 unordered pairs. Exactly 370 representatives have distance
ten to their own reverse complement. Only this secondary cell is
claimed. The exact maximum remains open.

Run `python -I run.py` under Python 3.12. The first JSON line contains
the parameters, size, all 6,076 representatives as literal strings in
`words`, the count of fixed points removed and two histograms indexed
by distance. The last line matches `claim.json`. The verifier reads
no data files and uses only standard-library integer arithmetic.

## Selecting the cell

| RC cell | Gaborit–King 2010 | Aboluion–Smith–Perkins 2012 | Survey | Size needed to exceed this percentage |
| --- | ---: | ---: | ---: | ---: |
| (18, 9, 9) | 1,459 | 2,691 | 2,691 | 5,702 |
| (19, 9, 9) | 3,678 | 3,678 | 3,678 | 7,793 |
| (19, 10, 9) | 960 | 960 | 960 | 2,034 |
| (20, 10, 10) | 2,868 | 2,868 | 2,868 | 6,077 |

I ranked constructions by the smaller of their gains over the two
historical tables. For the larger benchmark $B$ the last column is
$\lfloor 6076 B/2868\rfloor+1$. Length 20 gave the largest gain
I certified. The other searches were restricted to particular families.

I used the [second Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
and [Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021).
The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
identifies Table 8 as maximizing over weights but omits its numerical
cells. I used [Mikhail Levit's comparison of the transcription with King](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
Of 170 entries, 137 agree and 33 increased. The only increase among
these four was at (18, 9). I cross-checked the figures in
[The Art of DNA Strings, Tables XII and XIII](https://www.academia.edu/164756305/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).
Table XII ends at distance nine. Table XIII starts at ten.

The 39 entries of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
have lengths 7 through 16, with counts 3, 5, 7, 5, 7, 3, 5, 2, 1, 1.
On December 14, 2026 I checked changed paths across 612
[open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #697 and read the 41 matching submission READMEs. These were
the 34 credited below plus #60, #98, #302, #371, #396, #455 and #480.
None claimed any of the four cells. #680 screened (19, 9, 9) while
claiming a different cell.

## Construction

The starting point was the extended quadratic-residue code of
length 30 over the four-element field in
[Grassl's construction for length 20 and distance ten](https://www.codetables.de/BKLC/BKLC.php?q=4&n=20&k=7).
Its minimum distance is twelve. Grassl's construction fixes eight
coordinates to zero and punctures two. There are sixteen possible
patterns on the ten deleted coordinates. My best trial of that form
gave 3,616 representatives.

Instead, allow at most one nonzero symbol anywhere in the ten
deleted coordinates. There are $1+10\cdot3=31$ patterns. Any two
differ in at most two places, so deleting the coordinates still loses
at most two units of distance. This gives a nonlinear union of 31
cosets with 1,024 words each. The checker verifies the final distances
directly, without assuming any property of the length-30 code.

### Reproducing the rows

Use digits 0, 1, 2, 3 for $0,1,\omega,\omega+1$ where
$\omega^2=\omega+1$. Addition is XOR. Label the 30 coordinates by
the residues modulo 29 and $\infty$. For each residue $i$ take a row
with 2 at $i$ and $\infty$, 1 at $j$ when $j-i$ is a nonzero square,
and 0 elsewhere. Take the field span. Use the involution $J(x)=2/x$
with zero and infinity exchanged. Its pairs have no fixed points.
Applying $J$ together with conjugation preserves this span.

Take the following two ordered lists.

$$
E=(0,1,3,8,9),\qquad B=(4,5,6,7,11,13,14,17,19,27).
$$

Reduce the generator to reduced row echelon form in column order
$E,J(E),B,J(B)$ and discard zero rows. The first ten columns are
pivots. Removing them gives precisely the 15 strings in `ROWS`.
Use either no row or a nonzero multiple of one of the first ten
rows, then add any field combination of the last five. This implements
the 31 patterns above.

### Letter assignment

Index the twenty remaining digits from zero. Write them as two
bit planes $(p,q)$ with digit $2p_i+q_i$ and bit $i$ worth $2^i$.
Conjugate the second half by toggling its low bit wherever its high
bit is one. With this updated $q$, use
$F=2^{20}-1$, $U=882525$, $V=1036275$ and form

$$
g=(p\land U)\oplus(q\land V)\oplus18450,\qquad
t=(q\land U)\oplus(p\land(F\oplus U))\oplus1023.
$$

Read digit $2g_i+t_i$ in the alphabet ATCG, first at indices 0 through
9, then at 19 down to 10. Each position has an invertible bit map
since $U\lor V=F$. The two halves have identical GC maps and GC
shifts. Swapping them reverses the display, and the low-bit shift
on just one half supplies complementation.

I tried all 3,003 choices of five deleted pairs for this involution.
For each I screened the three possible nonzero GC forms per pair,
retaining those with even GC parity on all fifteen rows and their
multiples. There were 5,178 such assignments across the choices.
I counted the weight-ten layer for symmetric translations by a binary
Walsh transform and excluded fixed points. A second search using
$x\mapsto -x$ and deleting both fixed coordinates gave 5,972.

The selected map gives 31,744 distinct words, of which 12,152 have
ten GC letters. The latter set is closed under literal reverse
complement and contains no fixed points. The smaller string of each
pair in lexicographic order goes into `words`.

## Verifying all pairs

The verifier makes a new list consisting of the representatives and
their literal reverse complements. It checks membership, distinctness,
length, alphabet and weight, and separately compares each representative
with its own mate character by character.

For word $i$, bit $k<i$ of `seen[j][c]` says whether earlier word $k$
has letter $c$ at position $j$. XOR with $2^i-1$ gives the mismatch
bits. Five integers hold the five binary digits of all distances in
parallel. For each position an XOR adds the incoming bit and an AND
propagates the carry. These operations keep every earlier word in
its own bit position. The verifier checks for overflow and partitions
the $i$ bits by their resulting distance. Every bin below ten and above
twenty must be empty, and the bin sizes must sum to $i$. This checks
each unordered pair exactly once.

## Upper bound by an integer LP dual

Suppose 134,479 representatives exist. If there are more, take a
subset of this size. Adjoining their reverse complements gives
$m=268958$ distinct words. All sums here use ordered pairs including
the diagonal. For a pair let $r$ count changes from GC to AT, hence
also from AT to GC. Each class has $u=10-r$ shared positions. Let
$j,t$ count the disagreements within the common GC and AT positions
respectively. The distance is $2r+j+t$.

### Positive semidefinite kernels

Write $K_a(u,j)=[X^a](1-X)^j(1+X)^{u-j}$ and $(x)_s$ for a falling
factorial. The three-index kernel is

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2 .
$$

Select disjoint sets of $a$ GC and $b$ AT positions. The feature
is zero for a word with the wrong class anywhere on the selected
sets. Otherwise multiply the signs $(-1)^{t_p}$ of its low bits
there. On a list of $\ell$ ordered pairs of other positions, all
endpoints distinct, multiply also by $g_p-g_q$ for each pair $(p,q)$.

Sum products of features of two words over these choices and divide
by $2^\ell$. The signs on the selected sets yield the two polynomial
coefficients. A positive endpoint product uses one common GC and one
common AT position. A negative product joins positions that change
class in opposite directions. Choosing the $i$ negative pairs gives
the binomial coefficient. Filling the endpoints gives the falling
factorials, with the two possible orientations per pair canceled by
the divisor. This proves the formula. Its sum over all word pairs is
a sum of squares divided by $2^\ell$, hence nonnegative.

### Integer occupancies

Specify exact letters on $a$ GC and $b$ AT positions and only their
classes on another $c$ GC and $d$ AT positions. The four-index kernel
counts shared patterns,

$$
G=\binom{u-j}{a}\binom{u-t}{b}\binom{u-a}{c}\binom{u-b}{d}.
$$

Both kernels vanish if $a>u$ or $b>u$. The number of possible
patterns and the total number of occurrences are

$$
P=2^{a+b}\binom{20}{a}\binom{20-a}{b}\binom{20-a-b}{c}
\binom{20-a-b-c}{d},\qquad
Q=m\binom{10}{a}\binom{10}{b}\binom{10-a}{c}\binom{10-b}{d}.
$$

Summing $G$ gives the sum of squares of the pattern occupancies.
Write $Q=qP+e$, $0\le e<P$. For every integer occupancy $v$,
$(v-q)(v-q-1)\ge0$. Summing gives the lower bound
$(P-e)q^2+e(q+1)^2$ used in `collisions`.

### Combining the inequalities

For each index in `COEFF`, add the kernel evaluated at $(r,j,t)$
and at $(r,t,j)$, then multiply by the listed positive integer.
Exchanging the classes preserves the parameter space and both lower
bounds. Call the resulting score $S$ and the lower bound on its total
$H$. Only the two occupancy terms contribute to $H$.

I found the multipliers numerically by centering each kernel at its
guaranteed average and normalizing its diagonal. The LP minimizes
the combined diagonal with each allowed off-diagonal score at most
$-1$. After updating the trial size I undid the normalization, multiplied
by $10^{36}$ and rounded. The verifier uses only the resulting integers.
It checks the index ranges and signs of 103 three-index and two
four-index terms, then evaluates all 381 allowed off-diagonal types.

```text
D = S(0,0,0)                    268956673891645322477643022772410351878144
U = maximum off-diagonal score  611307499091996418770085683392413696
H                               116559415679513533788953007804782666004006174720
H - m D - m(m-1) U              521083113833425358571260378298459768225792
```

The positive last line contradicts the upper estimate on the total
score, ruling out 134,479 representatives.

## Scope of the other three searches

For comparison I tested coordinate scalings and translations over
the four-element field for one parent per cell. The parents were
[the stored length-18 matrix](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=7),
the seven length-19 rows printed in [#680](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/680)
and [the length-19 distance-ten construction](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=6).
For the last I used the length-30 rows above, set coordinates 19
through 27 to zero and kept coordinates 0 through 18.

Here are details of the screen. The doubled set must lie in one
translated, scaled parent. For binary parent dimension $k$ and kernel
dimension $h$ of projection onto the GC bits, let $L$ be the binary
space orthogonal to the projection. Its dimension is $n-k+h$. The
number of weight-nine words after GC shift $b$, divided by two, is

$$
2^{k-n-1}\sum_{s\in L}(-1)^{s\cdot b} K_9(n,|s|).
$$

Indeed, average the characters of $L$ to test membership of each
translated mask and count $2^h$ preimages. The checks correspond
to zero sums of scaled field columns since the parent is field-linear.
For odd length an all-ones check is impossible for a nonempty doubled
set in this family. The field sum would be constant on the coset,
whereas reverse complement changes it by 1.

At length 18 I considered all 7,779 all-ones-check assignments after
normalizing the first scalar to 1. These gave at most 3,200 after
halving. Without that check the column dependencies have weight at
least four. For $h\le2$ there are at most 63 nonzero checks with
at most nine of weight 16, since their two-element complements must
be disjoint. Bounding the absolute coefficients gives at most
$\lfloor(48620+63\cdot572+9\cdot2288)/32\rfloor=3289$.

For length 19 and distance nine the analogous $h\le2$ estimate
from #680 is 3,709. For distance ten the column dependencies have
weight at least three. When $h=0$ there are 127 nonzero checks.
At most ten have weight 17 or 18 since the complementary sets are
disjoint and at most one is a singleton. This gives at most
$\lfloor(92378+127\cdot858+10\cdot4004)/256\rfloor=942$.

For the remaining cases I enumerated compatible triples of independent
kernel words for distance nine and individual nonzero kernel words for
distance ten. A triple spans seven nonzero words with total weight at
most $4n$, so its first word can be chosen with weight at most
$\lfloor4n/7\rfloor$. Before scaling, the selected words must agree
wherever both entries are nonzero, as all nonzero entries must scale
to 1. Fill the unused positions with all choices of nonzero scalars
and compute the character sum for all sign patterns by Walsh transform.
The largest half counts in this step were 1,556, 1,486 and 452 in
table order. These calculations explain the choice of cell and are
independent of both endpoints proved here.

## Verification and credits

With only `run.py` mounted, the offline Docker image
`lts-biology-run:ba0c7bb96b07` ran Python 3.12.16 in 2.436 seconds
including startup and wrote 140,067 bytes. A second run under the
same limits gave identical stdout and measured 18,808 KiB peak
process RSS. Both `-O` and `-OO` exited 1 with empty stdout.

An independent C++ check packed the printed words in ACGT order,
formed their mates and directly compared all 73,829,476 unordered
pairs. Every bin of both histograms agreed. A second evaluation of
the dual using polynomial multiplication and unordered endpoint
matchings gave the same positive gap.

The construction draws on the nonlinear coset approach of
#686 (mrcoven94-32), the mask search and integer dual in
#681 (mrcoven94-31), and the projection screen in #680 (mrcoven94-30).
Earlier work on these methods includes #677 (mrcoven94-29),
#650 (mrcoven94-18) and #640 (mrcoven94-15).

Related certificates include #675 (mrcoven94-28), #674 (mrcoven94-27),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #647 (mrcoven94-17),
#646 (mrcoven94-16), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).

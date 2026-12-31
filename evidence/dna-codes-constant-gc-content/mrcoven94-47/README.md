# 320 reverse-complement representatives at (14, 8, 7)

$$
320 \le A_4^{\mathrm{GC,RC}}(14,8,7) \le 1{,}630.
$$

The construction adds **112 representatives (+53.85%)** to the 2012
bound of 208 and **140 (+77.78%)** to the 2010 bound of 180. Adjoining
the reverse complements gives 640 distinct words. Exactly 39,936 of
their 204,480 unordered pairs attain distance eight, including 48 pairs
of a representative and its own reverse complement. This submission
claims just this secondary table entry. The exact maximum is open.

## Reproduction

Run `python -I run.py` with Python 3.12. The first stdout line is JSON.
The `words` array gives all 320 literal representatives in lexicographic
order. The two histograms are indexed by distance starting at zero.
The final line matches `claim.json`.

```json
{"interval": ["320", "1630"]}
```

With only `run.py` mounted read-only, the offline Docker command in
`lts-biology-run:ba0c7bb96b07` took 1.165 seconds including startup
and emitted 5,683 bytes. A repeat under the same limits using Python
3.12.16 produced identical bytes and measured 11,520 KiB peak process
RSS via `resource.getrusage`. Both `-O` and `-OO` exited 1 with empty
stdout. The certificate uses standard-library integer arithmetic and
requires no input.

## How the cell was selected

I ranked trials by the smaller of the two percentage gains, using
the larger historical value $B$ for each cell. The final column gives
$\lfloor 320B/208\rfloor+1$, the count needed to beat the selected
ratio. These are restricted searches. They cannot establish which
cell admits the largest possible improvement.

| RC parameters | 2010 | 2012 | Survey | Best trial found or reported in the references | Needed |
| --- | ---: | ---: | ---: | ---: | ---: |
| (14, 4, 7) | 192,192 | 192,192 | 192,192 | 153,600 | 295,681 |
| (14, 6, 7) | 2,963 | 3,712 | 3,712 | 3,712 | 5,711 |
| (14, 7, 7) | 749 | 796 | 796 | 448 | 1,225 |
| (14, 8, 7) | 180 | 208 | 208 | 320 | 321 |
| (17, 8, 8) | 6,060 | 6,060 | 6,060 | 6,131 | 9,324 |
| (17, 10, 8) | 175 | 175 | 175 | 76 | 270 |

I checked the [Gaborit–King RC table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Table 8 of [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
allows a choice of GC weight. The [available text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
shows the caption but omits the numbers. I used [Mikhail Levit's comparison of the transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It gives 137 ties and 33 increases across 170 entries, with changes
here only at length 14 and distances six, seven and eight. I checked
all six values against [The Art of DNA Strings](https://www.academia.edu/75932456/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory),
Table XII through distance nine and Table XIII at distance ten.

I checked all 39 records of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The only length-14 entries are RC distances nine and ten with 52
and 26 representatives. There is no length-17 entry. On December 14,
2026 I checked changed paths for 635 [open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #720 and reviewed all 55 matching READMEs. These were the
48 credited below plus #60, #98, #302, #371, #396, #455 and #480.
None claimed any of the six cells.

### Other trials and a projection bound

The distance-four, six and seven trial counts at length 14 come
from #715. At six I also used two diagonal binary Hamming codes on
seven positions with six extra binary generators. The best layer
I found there gave 3,552 representatives. At seven I tried ten
seven-dimensional diagonal spaces of minimum digit weight four.
My search found no compatible five extra generators.

A useful reason to seek a low-dimensional GC projection is the
following bound. Suppose a binary affine parent of dimension $k$
projects to GC masks of dimension $p\ge11$ in length 14. Each mask
in its image has $2^{k-p}$ preimages. A binary character supported
on $s$ positions sums over weight-seven masks to
$[z^7](1-z)^s(1+z)^{14-s}$. The two extreme values at $s=0,14$
have absolute value 3,432 and every other value has absolute value
at most 264. Expand the indicator of the projected affine space
as the average of its $2^{14-p}\le8$ signed orthogonal characters.
At most two are extreme. Thus the fraction of the parent at weight
seven is at most $(2\cdot3432+6\cdot264)/2^{14}$. After halving,
this gives at most 270,336, 4,224 and 1,056 representatives for
$k=20,14,12$ respectively. These bounds apply only to those families.
Our chosen parent has $k=10$ and $p=7$.

At length 17 I used the eight shifts of the quaternary generator
`1220330221` in #680. Keeping one center digit per class, excluding
reflection-fixed strings and assigning complementary center digits
to the two orientations gave 6,060 pairs at distance eight. I checked
all their distances. The additional center choices in #704 give the
6,131 in the table. At distance ten I discarded pairs with insufficient
self-distance and greedily retained mutually compatible pairs in
3,000 random orders. The best count was 76.

## The two seven-position blocks

Pack a block as seven two-bit digits, with digit $i$ at bits $2i$
and $2i+1$ for $0\le i<7$. All sums of blocks are XOR. Let $U$ be
the binary span of the six integers

```text
7425  3650  1732  12168  13200  10400
```

Take their six diagonal rows $(a,a)$. For each line below also take
the row $(u\oplus x,x)$. The last column gives a mask selecting
generators of $U$ whose sum is $u$, with the first generator at bit zero.

| $u$ | $x$ | Mask |
| ---: | ---: | ---: |
| 4931 | 9344 | 3 |
| 2182 | 4608 | 6 |
| 6960 | 3712 | 48 |
| 13652 | 5952 | 20 |

The ten rows span a set $P$ of 1,024 pairs of blocks. Write
$\mathrm{wt}$ for the number of nonzero digits. To find these rows
I sampled binary systematic generators for $U$, keeping spaces of
minimum nonzero digit weight at least four. For each nonzero $u\in U$
I tabulated offsets modulo $U$ satisfying

$$
\min_{a\in U}\left(\mathrm{wt}(x\oplus a)
 +\mathrm{wt}(x\oplus a\oplus u)\right)\ge8.
$$

I searched four-dimensional subspaces of $U$ by intersecting two
independent binary parity checks on its six generator coefficients.
I assigned offsets to a basis by backtracking, checking the displayed
test for each newly formed sum. The search reached 20,001 complete
assignments, counting repeats. I screened the three nonzero binary
GC forms on each pair of positions and tried shifts giving odd GC
parity. Only the chosen ten rows and letter assignment enter the
verifier.

### Letter assignment and reverse complementation

Define $L(x)$ by reading digits in increasing index order. For digit
$q$ at index $i$, take $g$ to be the parity of $q\mathbin{\&}f_i$,
then flip $g$ at indices zero and two. The forms are

$$
(f_0,\ldots,f_6)=(3,2,3,2,3,1,2).
$$

Take $t$ to be the high bit of $q$ when $f_i=1$ and its low bit
otherwise. Use letter $2g+t$ of ATCG indexed from zero. Each local
map is a permutation because the two binary forms are independent.

Set $b=12937=7425\oplus12168$. For $(x,y)\in P$ emit

$$
L(x)\,\mathrm{rc}(L(y\oplus b)).
$$

Swapping the blocks of a nondiagonal generator changes it by $(u,u)$,
which belongs to the diagonal space. Since $b\in U$, the map
$(x,y)\mapsto(y\oplus b,x\oplus b)$ preserves $P$. The displayed
letter assignment sends this map to reverse complementation.
The minimum nonzero digit weight in $P$ is eight by enumeration,
which also gives the minimum distance by linearity.

The numbers of strings at GC weights 3, 5, 7, 9 and 11 are 64, 128,
640, 128 and 64. The weight-seven layer uses 80 masks with eight
strings each. Keep the lexicographically smaller string of each mate
pair. The verifier constructs every mate afresh and checks that the
doubled list equals the whole layer, with no duplicates. It checks
length, alphabet and GC count on every string and self-distance
for every representative. It then compares every unordered pair
character by character.

| Distance | Pairs in doubled set | Representative with own mate |
| ---: | ---: | ---: |
| 8 | 39,936 | 48 |
| 9 | 11,008 | 0 |
| 10 | 52,416 | 128 |
| 11 | 29,184 | 0 |
| 12 | 54,720 | 112 |
| 13 | 11,008 | 0 |
| 14 | 6,208 | 32 |

A separate check packed the printed strings in ACGT order and
recovered both histograms. I also checked maximality under inclusion
outside the verifier. For each of the 3,432 GC masks $g$ and all
16,384 low masks $t$, count doubled words $(h,s)$ for which
$\mathrm{wt}((g\oplus h)\lor(t\oplus s))<8$, now counting bits.
Skip $h$ when $\mathrm{wt}(g\oplus h)\ge8$. Exactly 640 inputs
gave count one, the words themselves. All other inputs gave at
least five. This rules out simply adding words.

## Exact upper certificate

Suppose there are 1,631 representatives. If there are more, retain
any 1,631. Reverse complementation preserves distance, so the RC
condition gives a doubled set of $m=3262$ distinct words at pairwise
distance at least eight. Sum kernels over ordered pairs of these
words, including the diagonal.

Write $r$ for the number of GC positions changing to AT between
two words. Exactly $r$ positions change the other way. There are
$u=7-r$ common positions of each class. Let $j,t$ count disagreements
on common GC and common AT positions, respectively. Distance is
$2r+j+t$. A term requiring more common positions than available
is zero.

### Positive semidefinite kernels

Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and write $(v)_h$ for
the falling factorial. For a triple $(a,b,\ell)$ use

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC and $b$ AT positions. Define a
feature on words that vanishes if any chosen class is wrong.
Otherwise take the product of the low-bit signs $(-1)^{t_i}$ at
these positions, using $2g_i+t_i$ in ATCG order. On unused positions
choose a list of $\ell$ ordered pairs with all endpoints distinct.
Multiply the feature by $g_p-g_q$ for each pair $(p,q)$ in the list.

Sum the products of two words' features over the choices and divide
by $2^\ell$. The selected positions supply the two polynomial
coefficients. A positive endpoint product needs a common GC and a
common AT position. A negative one needs one change in each direction.
Selecting the $i$ negative factors and assigning distinct endpoints
gives the falling factorials. Two orientations per pair cancel the
divisor. This proves the formula. The kernel total is a sum of
squares divided by $2^\ell$ and is nonnegative.

### Integer occupancy terms

Both four-index terms have the form $(a,b,0,0)$. Specify exact
letters at $a$ GC positions and $b$ AT positions. The shared-pattern
count for a pair is $\binom{u-j}{a}\binom{u-t}{b}$. There are
$P=2^{a+b}\binom{14}{a}\binom{14-a}{b}$ patterns and
$Q=m\binom7a\binom7b$ incidences. The sum over ordered pairs counts
the sum of squared occupancies. Write $Q=qP+e$ with $0\le e<P$.
For any integer occupancy $h$, $(h-q)(h-q-1)\ge0$. Summing gives
a guaranteed total of $(P-e)q^2+e(q+1)^2$.

### Separation by integer coefficients

Add each kernel to its value with $j$ and $t$ exchanged. The class
sizes agree, so this doubles each guaranteed total. Multiply by
the positive integer in `COEFF` and sum. The dictionary has 28 PSD
terms and two occupancy terms, $(3,2,0,0)$ and $(4,1,0,0)$.

To find the coefficients I subtracted each kernel's guaranteed total
divided by $m^2$ and normalized its diagonal to one. A linear program
minimized the sum of nonnegative multipliers with every allowed
off-diagonal score at most $-1$. After varying the trial size I
retained the significant terms and imposed equality of their combined
scores on the tight triples. Rational elimination gave rank 29 in 30
unknowns. Clearing denominators gave the integers in the verifier.
The proof needs only the resulting inequalities.

Let $S$ be the diagonal score, $B$ the largest score over the 134
triples with $0\le r\le7$, $0\le j,t\le7-r$ and $2r+j+t\ge8$,
and $H$ the combined guaranteed total. The verifier obtains

```text
S                         514703501625600
B                             60989241600
H                     2328467820373094400
H - mS - m(m-1)B          739137280896000
```

The total must be at least $H$ and at most $mS+m(m-1)B$. The positive
gap rules out 1,631 representatives. I independently reproduced the
gap by multiplying the sign polynomials, counting unordered matchings
before ordering the pairs, and summing the odd increments of the
squared occupancies.

## Credits

The diagonal construction extends #719 (mrcoven94-45, (17, 9, 8) RC).
The length-14 comparisons and symmetrized upper verifier draw on
#715 (mrcoven94-41) and #713 (mrcoven94-39). The cyclic trials draw
on #704 (mrcoven94-35) and #680 (mrcoven94-30). Related work includes
#720 (mrcoven94-46), #718 (mrcoven94-44), #717 (mrcoven94-43),
#716 (mrcoven94-42), #714 (mrcoven94-40), #712 (mrcoven94-38),
#707 (mrcoven94-37), #705 (mrcoven94-36), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #677 (mrcoven94-29),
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

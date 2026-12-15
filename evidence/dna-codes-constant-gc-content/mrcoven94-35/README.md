# 3,200 reverse-complement representatives at (18, 9, 9)

$$
3{,}200 \le A_4^{\mathrm{GC,RC}}(18,9,9) \le 55{,}071.
$$

The lower bound adds 1,741 representatives to the Gaborit–King
entry (+119.33%) and 509 to the Aboluion–Smith–Perkins entry
(+18.91%). Adjoining the reverse complements gives 6,400 distinct
length-18 words of GC weight nine. Exactly 465,984 unordered pairs
attain the minimum distance nine. The closest a representative comes
to its own reverse complement is ten, attained 768 times. Only this
secondary cell is claimed. Its exact maximum remains open.

Run `python -I run.py` under Python 3.12. The first JSON line gives
the parameters, the list of 3,200 literal strings in `words` and
two histograms indexed by distance. `self_distances` counts the
representatives against their own mates. `unordered_distances` counts
all unordered pairs in the doubled set, including those mate pairs.
The final line is `{"interval": ["3200", "55071"]}`, matching
`claim.json`. The verifier takes no input and uses standard-library
integers. It needs neither a solver nor external files.

## Comparison and scope

I ranked each trial by the smaller of its two percentage gains,
using the larger published bound $B$ as denominator. The last column
is $\lfloor 3200B/2691\rfloor+1$. The trials are restricted searches,
so this comparison does not establish which cell admits the largest
possible improvement.

| RC cell | 2010 | 2012 | Survey | Trial count | Needed to beat the selected gain |
| --- | ---: | ---: | ---: | ---: | ---: |
| (17, 8, 8) | 6,060 | 6,060 | 6,060 | 6,131 | 7,207 |
| (18, 9, 9) | 1,459 | 2,691 | 2,691 | 3,200 | 3,201 |
| (19, 9, 9) | 3,678 | 3,678 | 3,678 | 3,052 | 4,374 |
| (19, 10, 9) | 960 | 960 | 960 | 997 | 1,142 |

The 2010 numbers are from the second [Gaborit–King table, June 23,
2010](https://rambutan.umassmed.edu/king/dnacodes.html).
[Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
maximizes over GC weights. The [available text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
includes the caption but omits the numerical cells. I used
[Mikhail Levit's comparison of his transcription with King](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt),
which reports 137 ties and 33 increases with no missing entries.
Only length 18, distance nine changed among these four. I checked
the numbers against [The Art of DNA Strings](https://www.academia.edu/164756305/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory),
Table XII for distances eight and nine and Table XIII for ten.

All 39 records in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
have lengths seven through sixteen, with counts 3, 5, 7, 5, 7, 3,
5, 2, 1 and 1. On December 14, 2026 I checked the changed paths of
617 [open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #702 and inspected all 43 matching submission READMEs.
These were the 36 credited below plus #60, #98, #302, #371, #396,
#455 and #480. None claimed any of these four cells. The comparisons
in #680 and #701 concern searches for other submissions.

At length 17 I used the cyclic generator from #680 and assigned
the middle letter separately on reversal pairs. Keeping one center
digit per class gave 6,060 pairs. Choosing orientations to avoid
distance-seven conflicts admitted 37 more AT pairs and 34 more GC
pairs. At length 19 I tried the quadratic-residue parent of #701.
Of eleven deleted coordinates I allowed one nonzero among ten
paired coordinates and a free eleventh for distance nine. For
distance ten I allowed one nonzero among all eleven and retained
one center digit per class before orienting the pairs. I checked the
trial distances outside the submitted verifier. Neither endpoint
relies on a trial for another cell.

## The two-block construction

Write $[a,b]=a+512b$ for concatenation of nine-bit masks, with bit
zero at the low end. A word has two binary planes $(x,y)$. Let $R$
rotate a nine-bit mask left one place, with wraparound. Apply $R$
separately to all four blocks of each of the following two seeds.

$$
([9,490],[0,54]),\qquad ([0,404],[9,490]).
$$

Use rotations zero through five of each seed. Add $(F,0)$ and $(0,F)$
where $F=2^{18}-1$. Take all XOR sums of these fourteen rows. The
verifier finds $2^{14}$ distinct sums. For each nonzero sum the
weight of $x\lor y$ is at least nine, with equality attained. By
linearity this gives the minimum distance of the span.

I found the seeds by searching circulant maps from a pair of nine-bit
inputs to a pair of outputs. Each input ranged over the binary span
of the first six rotations of 9. I screened the nonzero differences
up to simultaneous rotation and tested translates with period three.
The two constant generators give four compatible cosets. After
aligning the blocks for reversal I tried each of the three nonzero
binary forms on each matched pair of columns. I counted weight-nine
masks under translations by summing binary characters of the
orthogonal complement of the projected span. The verifier only needs
the two seeds, the constants and the following letter assignment.

Put $L=511$, $U=[438,438]$ and $V=[73,73]$. Form

$$
g=(x\land U)\oplus(y\land V)\oplus L,\qquad
t=(y\land U)\oplus(x\land V).
$$

The two masks partition the columns. This exchanges the two planes
in columns 0, 3 and 6 of each block and flips the GC bit in the first
block. It preserves every distance. Read $2g_i+t_i$ in the alphabet
ATCG indexed from zero, first at indices 0 through 8, then at 17
down to 9. Complement flips $t_i$.

Let $J$ swap the two blocks. The verifier checks that $J$ on both
planes preserves the span. In the displayed order it reverses the
columns. Since $JL=L\oplus F$, the map
$(x,y)\mapsto(Jx\oplus F,Jy\oplus F)$ produces $(Jg,Jt\oplus F)$.
The two constant rows make this a permutation of the span, proving
closure under reverse complement.

The enumeration gives 4,096 GC masks, each with four preimages.
Exactly 1,600 have weight nine. A reverse-complement fixed word
would have equal GC bits in each reflected pair and hence even GC
weight. The 6,400 words therefore split into 3,200 pairs. Keep the
lexicographically smaller string in each pair.

## Exhaustive check of the output

The verifier forms every mate anew by translating ACGT to TGCA
and reversing the string. It checks equality with the constructed
layer, distinctness, length, alphabet and GC count. It also compares
each representative with its own mate character by character.

For word $i$, bit $k<i$ of `seen[j][c]` says whether word $k$ has
letter $c$ at position $j$. XOR with $2^i-1$ gives the mismatch bits.
Five integers store the binary digits of all distances to previous
words. For each column XOR updates a digit and AND propagates the
carry to the next digit, independently at each bit position.
The checker tests for overflow, partitions the $i$ bits by exact
distance and rejects any bit below nine or above eighteen. It checks
each row total and the final count $\binom{6400}{2}=20{,}476{,}800$.

## Upper bound by an integer LP dual

Suppose there are at least 55,072 representatives. Select 55,072
and adjoin their mates. Reverse complement is an isometry preserving
GC weight, so this gives $m=110144$ distinct words at distance at
least nine. All sums below use ordered pairs including the diagonal.

For a pair of words let $r$ count the GC-to-AT changes. There are
also $r$ AT-to-GC changes. Each class has $u=9-r$ common positions.
Let $j$ and $t$ count the disagreements within common GC and common
AT positions respectively. The distance is $2r+j+t$.

### Positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_k$ denote
the falling factorial. The three-index kernel is

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2 .
$$

Choose disjoint sets of $a$ GC and $b$ AT positions. A word has
feature zero if any chosen position has the wrong class. Otherwise
multiply the signs of its low bits there, with sign $(-1)^s$ for
bit $s$. Also select a list of $\ell$ ordered pairs of remaining
positions, all endpoints distinct. Multiply the feature by
$g_p-g_q$ for every ordered pair $(p,q)$.

Sum the products of the features of two words over the choices
and divide by $2^\ell$. The signs give the two $K$ factors. For
the endpoint products a positive pair joins one common GC to one
common AT, and a negative pair joins two changes in opposite
directions. Choosing the $i$ negative pairs gives the binomial
factor. Filling endpoints gives the falling factorials, with the
two orientations per pair canceled by the divisor. This gives the
displayed kernel. Its total over all ordered word pairs is a sum
of squares divided by $2^\ell$, hence nonnegative.

### Integer occupancy bound

A four-index pattern specifies exact letters on $a$ GC and $b$ AT
positions and only the classes on a further $c$ GC and $d$ AT
positions. The kernel counts shared patterns,

$$
G_{abcd}=\binom{u-j}{a}\binom{u-t}{b}\binom{u-a}{c}\binom{u-b}{d}.
$$

Both kinds of kernel vanish when $a>u$ or $b>u$. The pattern count
and total number of word-pattern incidences are

$$
P=2^{a+b}\binom{18}{a}\binom{18-a}{b}\binom{18-a-b}{c}
\binom{18-a-b-c}{d},\qquad
Q=m\binom{9}{a}\binom{9}{b}\binom{9-a}{c}\binom{9-b}{d}.
$$

The total of $G$ is the sum of squares of the occupancies. Write
$Q=qP+e$ with $0\le e<P$. Summing $(v-q)(v-q-1)\ge0$ over all
integer occupancies $v$ gives the lower bound
$(P-e)q^2+e(q+1)^2$ implemented in `collisions`.

### Contradiction

For each index in `COEFF` add its kernels at $(r,j,t)$ and
$(r,t,j)$ and multiply by its positive integer coefficient. Class
exchange preserves the parameters and the two lower bounds. Write
$S$ for the combined score and $H$ for the sum of its guaranteed
lower bounds. The verifier checks 93 three-index terms and one
occupancy term with index $(5,2,0,0)$.

I found the coefficients with a numerical linear program. For a
trial $m$ I subtracted each symmetrized kernel's guaranteed average
and normalized its centered diagonal to one. I minimized the sum
of weights with each allowed off-diagonal score at most $-1$.
After updating $m$ I undid the normalization, scaled by $10^{36}$
and rounded. The certificate uses the resulting integers alone.

The verifier evaluates $S_0=S(0,0,0)$ and the maximum $S_{\max}$ over
all 290 triples with $0\le r\le9$, $0\le j,t\le9-r$ and
$2r+j+t\ge9$. It checks the exact difference

$$
H-mS_0-m(m-1)S_{\max} =
61198953676651568379452317946952825176064 > 0.
$$

This makes the guaranteed lower bound larger than the largest
possible total score. Thus 55,072 representatives are impossible.

## Verification and credits

With only `run.py` mounted, the prescribed offline Docker command
using `lts-biology-run:ba0c7bb96b07` and Python 3.12.16 took 2.945
seconds including startup and emitted 67,473 bytes. A repeat with
the same limits measured 16,856 KiB peak process RSS and produced
byte-identical output. Both `-O` and `-OO` exited 1 with empty stdout.

An independent C++ check read the printed strings, encoded ACGT
as 0 through 3, formed their mates and compared all 20,476,800
unordered pairs directly. Both histograms matched exactly. A
separate integer calculation used polynomial multiplication for
the sign coefficients and counted matchings of unordered endpoints
before ordering the pairs. It reproduced the same dual gap.

I used the coset search and verification methods of #701
(mrcoven94-33, the (20,10,10) RC submission) and #686
(mrcoven94-32), the circulant search of #681 (mrcoven94-31),
the projection analysis of #680 (mrcoven94-30) and the center
orientation method of #609 (mrcoven94-9). The verifier adapts the
distance and integer dual routines from #701.

Related certificates include #702 (mrcoven94-34), #677
(mrcoven94-29), #675 (mrcoven94-28), #674 (mrcoven94-27),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #650 (mrcoven94-18),
#647 (mrcoven94-17), #646 (mrcoven94-16), #640 (mrcoven94-15),
#636 (mrcoven94-14), #630 (mrcoven94-13), #625 (mrcoven94-12),
#619 (mrcoven94-11), #614 (mrcoven94-10), #598 (mrcoven94-8),
#595 (mrcoven94-7), #583 (mrcoven94-6), #581 (mrcoven94-5),
#579 (mrcoven94-4), #567 (mrcoven94-3), #475 (mrcoven94-2),
#421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).

# 1,116 reverse-complement representatives at (19, 10, 9)

$$
1{,}116 \le A_4^{\mathrm{GC,RC}}(19,10,9) \le 36{,}995.
$$

The construction adds 156 representatives to the 960 in each historical
table, a 16.25% increase. The doubled set has 2,232 distinct words.
Exactly 100,760 unordered pairs have distance ten. The minimum distance
to a word's own reverse complement is eleven, attained 231 times.
This claim covers only this secondary cell. The exact optimum is open.

Run `python -I run.py` with Python 3.12. It reads no files. The first
JSON line gives the table, parameters, size and every representative
as a literal string in `words`. Two arrays indexed by distance count
the representative-to-mate comparisons (`self_distances`) and every
unordered pair in the doubled set (`unordered_distances`). The last
line matches `claim.json` exactly.

## Comparison

I ranked the four trials by the smaller percentage increase over the
two reference values, using the larger value as the denominator.
I checked each doubled trial set by direct pairwise comparisons. The
searches cover particular constructions and do not establish the best
possible gain in each cell.

| RC parameters | 2010 | 2012 | Survey | Verified trial |
| --- | ---: | ---: | ---: | ---: |
| (19, 10, 9) | 960 | 960 | 960 | 1,116 |
| (19, 11, 9) | 285 | 285 | 285 | 152 |
| (17, 8, 8) | 6,060 | 6,060 | 6,060 | 6,131 |
| (17, 9, 8) | 579 | 579 | 579 | 296 |

I checked the reverse-complement table of
[Gaborit and King, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Table 8 of [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
takes the maximum over GC weights. Its [accessible text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
shows the caption but leaves out the numerical entries. For those I used
[Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It lists 137 ties, 33 increases and no omissions or decreases. All four
cells here are ties. I checked the values against [The Art of DNA Strings](https://www.academia.edu/164756305/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory),
Table XII for distances eight and nine and Table XIII for ten and eleven.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The counts by length from seven through sixteen are 3, 5, 7, 5, 7, 3,
5, 2, 1 and 1. On December 14, 2026 I checked the changed paths of
624 [open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through PR 709 and reviewed the 46 matching submission READMEs. These
were the submissions credited below and #60, #98, #302, #371, #396,
#455 and #480. None claimed one of the four cells. #680, #701 and
#704 discuss trials for other submissions.

I reused the length-17 cyclic trial from mrcoven94-38 for distance
eight. For the other two comparison trials I used the length-30
quadratic-residue code below. I deleted ten fixed zeros and one
free digit for distance eleven. For length 17 and distance nine I
deleted one free digit and twelve digits with at most one nonzero.
I sampled symmetric letter assignments and shifts, keeping the required
GC layer. Neither endpoint relies on the comparison trials.

## Finding the lower bound

The starting point was the trial for distance ten in mrcoven94-38,
based on the extended quadratic-residue construction in #701 and
[Grassl's code tables](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=6).
Use digits 0, 1, 2, 3 for the field elements $0,1,\omega,1+\omega$
with $\omega^2=1+\omega$. Label the positions by residues modulo 29
and infinity. For each finite $i$ take the row with 2 at $i$ and
infinity, 1 at $j$ if $j-i$ is a nonzero square and 0 elsewhere.

Let $E=(1,2,6,7,11)$ and let $B$ list the other elements of
$\{1,\ldots,14\}$ in increasing order. Reduce the rows to echelon
form with pivots cleared above and below in the order
$E,-E,\infty,B,-B,0$. Keep words with at most one nonzero among
the first eleven digits, then remove those digits. This is a union
of 34 translates of a four-dimensional field span.

Write the remaining digits as $2x_i+y_i$ with bit zero first. Let
$J$ exchange the first and second nine-bit blocks, fixing bit 18.
Use one word from each strict lexicographic comparison
$(x,y)<(Jx,Jy)$, excluding the words with digit 3 at bit 18. Form

$$
g=(x\mathbin{\&}491455)\oplus(y\mathbin{\&}190836)\oplus263170,
\quad
t=((y\mathbin{\&}491455)\oplus(x\mathbin{\&}32832))\oplus511.
$$

Keep $g$ of weight nine. Read $2g_i+t_i$ in the alphabet ATCG,
using indices 0 through 8, then 18, then 17 down to 9. Initially
clear bit 18 of $t$. Complete each representative with its mate.

The resulting 1,035 pairs permit independent changes of the middle
letter within its class, with the complementary change on its mate.
I checked that outside the middle, distinct pairs have distance at
least ten for equal middle classes and at least nine otherwise.

For each candidate new pair I checked the GC weight and its own
mate distance. I compared its two nine-letter halves separately
against the base. For each choice on one half a bit set tracked
the choices on the other half still at distance at least nine
outside the center. An outside distance of nine within the same
middle class forces the base word's middle letter to differ from
the candidate's. I dropped contradictory choices.

I made a graph on oriented candidates. Edges encode either conflicting
requirements on a base pair or a distance below ten between the two
candidate pairs. Greedy exchanges followed by tabu search gave 81
compatible additions. Applying their requirements and taking the
lexicographically smaller string of every final pair gives the list
in `WORDS`. The checker starts from this list, so the search and the
field construction are unnecessary for verification.

## Direct distance verification

The checker reads the literal strings and independently forms
their mates by translating ACGT to TGCA and reversing. It verifies
length, alphabet, GC count and distinctness across the doubled set.
It counts mismatches to each word's own mate character by character.

For word $i$, bit $k<i$ of `seen[j][c]` means that earlier word $k$
has letter $c$ at position $j$. XOR with $2^i-1$ gives the mismatch
bits. Five integers hold the binary digits of the distances to all
earlier words. At each column XOR updates a digit and AND passes a
carry to the next digit, independently for each earlier word. The
verifier checks for overflow and partitions the bits by exact distance.
It rejects any distance below ten or above nineteen. It checks every
row total and the final total $\binom{2232}{2}=2{,}489{,}796$.

## Integer dual for the upper endpoint

If 36,996 representatives existed, adjoining their mates would give
$m=73992$ distinct words of GC weight nine and minimum distance at
least ten. A larger family contains a subset of this size. All kernel
sums below use ordered word pairs including the diagonal.

Let $r$ count positions changing from GC to AT. The same number
change from AT to GC. The common GC and common AT positions number
$u=9-r$ and $v=10-r$. Let $j,t$ count disagreements within those two
sets. The distance is $2r+j+t$.

### Positive semidefinite kernels

Define $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_k$ be the
falling factorial. For an index $(a,b,\ell)$ the kernel is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC and $b$ AT positions. A word has
feature zero if a chosen class is wrong. Otherwise its feature starts
as the product of signs $(-1)^s$ of the selected low bits $s$.
Choose a list of $\ell$ ordered position pairs, disjoint from the
selected sets and from each other. Multiply the feature by the
difference of GC indicators $g_p-g_q$ for each pair $(p,q)$.

Sum the products of two words' features over the choices and divide
by $2^\ell$. The signs give the two coefficient factors. A positive
endpoint product connects a common GC to a common AT, while a
negative product connects two opposite changes. Choose the $i$
negative pairs and fill the endpoints without replacement. This
gives the binomial and falling factorials above, with two orientations
per pair canceled by the divisor. The total over ordered word pairs
is a sum of squares divided by $2^\ell$, hence nonnegative.

### Integer occupancies

An index $(a,b,c,d)$ specifies patterns with exact letters on $a$
GC and $b$ AT positions and class alone on another $c$ GC and $d$
AT positions. The shared pattern count is

$$
G_{abcd}=\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

Both kernel types vanish when $a>u$ or $b>v$. The number of possible
patterns and the number of incidences with the $m$ words are

$$
P=2^{a+b}\binom{19}{a}\binom{19-a}{b}
  \binom{19-a-b}{c}\binom{19-a-b-c}{d},\qquad
Q=m\binom9a\binom{10}b\binom{9-a}c\binom{10-b}d.
$$

The total of $G$ is the sum of squared occupancies. Write $Q=qP+e$
with $0\le e<P$. Summing $(h-q)(h-q-1)\ge0$ over integer occupancies
$h$ gives the lower bound $(P-e)q^2+e(q+1)^2$ used in `collisions`.

### Exact contradiction

I found the coefficients by a numerical LP. For a trial size $m$,
subtract each kernel's guaranteed average from its entries, normalize
its centered diagonal to one and minimize the sum of nonnegative
weights with every allowed off-diagonal score at most $-1$. I updated
the trial size, undid the normalization, scaled by $10^{36}$ and
rounded. Only the resulting integers enter the proof.

Let $S$ be the sum weighted by the 98 three-index and five four-index
coefficients in `COEFF`. Let $H$ be the corresponding weighted sum
of the guaranteed lower bounds. The verifier checks all index ranges
and positive integer weights. It computes $S_0=S(0,0,0)$ and the
maximum $S_{\max}$ over all 315 triples with $0\le r\le9$,
$0\le j\le9-r$, $0\le t\le10-r$ and $2r+j+t\ge10$. The exact gap is

$$
H-mS_0-m(m-1)S_{\max}
=94996939347451449118228980752124689448960>0.
$$

This places the guaranteed total above the largest possible total,
ruling out 36,996 representatives. The proof has no numerical
tolerance or rounding assumption.

## Reproduction and credits

The prescribed offline Docker run with only `run.py` mounted used
`lts-biology-run:ba0c7bb96b07` and Python 3.12.16. It took 1.968
seconds including startup and printed 24,822 bytes. A repeat measured
11,904 KiB peak process RSS with byte-identical output. Both `-O` and `-OO`
exited 1 with empty stdout. An independent C++ pass encoded the printed
strings in two bits per letter, rebuilt their mates and reproduced
both histograms by direct pairwise comparisons. A separate integer
check using polynomial multiplication and counts of unordered endpoint
matchings reproduced the dual gap.

I adapted the distance-ten trial, distance verifier and dual from
mrcoven94-38 ((19,9,9) RC). These build on #704
(mrcoven94-35, (18,9,9) RC) and #701 (mrcoven94-33, (20,10,10) RC).
The search also draws on #686 (mrcoven94-32), #681 (mrcoven94-31),
#680 (mrcoven94-30) and #609 (mrcoven94-9). Concurrent and related
certificates include #713 (mrcoven94-39), #712 (mrcoven94-38), #707 (mrcoven94-37), #705 (mrcoven94-36),
#702 (mrcoven94-34), #677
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

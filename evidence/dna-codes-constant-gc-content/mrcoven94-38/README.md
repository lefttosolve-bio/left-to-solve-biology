# 6,466 reverse-complement representatives at (19, 9, 9)

$$
6{,}466 \le A_4^{\mathrm{GC,RC}}(19,9,9) \le 180{,}197.
$$

This construction adds 2,788 representatives to the 3,678 in both
comparison tables, a 75.80% increase. The doubled set contains 12,932
distinct words. Exactly 1,111,732 unordered pairs attain distance nine,
including 372 pairs of a representative and its own reverse complement.
The claim concerns only this secondary cell. Its exact maximum remains open.

Run `python -I run.py` under Python 3.12. The first JSON line gives
the table, parameters, size and all 6,466 literal strings in `words`.
The arrays `self_distances` and `unordered_distances` are indexed by
distance. The first counts each representative against its own mate.
The second includes every unordered pair of distinct words in the doubled
set. The last line is `{"interval": ["6466", "180197"]}`, matching
`claim.json`. The verifier uses only standard-library integer arithmetic
and needs no input files.

## Choice of cell

I ranked the trial codes by their smaller percentage gain over the two
tables. The last column gives the size needed to beat the selected ratio,
$\lfloor 6466B/3678\rfloor+1$ for the larger reference value $B$.
The searches cover particular families and give no optimality guarantee.

| RC parameters | 2010 | 2012 | Survey | Trial size | Needed |
| --- | ---: | ---: | ---: | ---: | ---: |
| (19, 9, 9) | 3,678 | 3,678 | 3,678 | 6,466 | 6,467 |
| (19, 10, 9) | 960 | 960 | 960 | 1,035 | 1,688 |
| (17, 8, 8) | 6,060 | 6,060 | 6,060 | 6,131 | 10,654 |
| (19, 11, 9) | 285 | 285 | 285 | 132 | 502 |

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
622 [open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #707 and reviewed the 46 matching submission READMEs. These
were the submissions credited below and #60, #98, #302, #371, #396,
#455 and #480. None claimed one of the four cells. #680, #701 and
#704 discuss trials for other submissions.

I reproduced the length-17 cyclic trial with center orientations from
#704. For length 19 at distance ten I used its quadratic-residue trial
with up to one nonzero deleted digit. I also retained the zero-pattern
pairs compatible with the chosen orientations. At distance eleven I
fixed ten deleted digits to zero and left the eleventh free. I checked
the doubled trial sets directly. These comparisons are separate from
the certificate for distance nine.

## A center-A family and a center-C extension

Represent the 18 positions outside the center by two binary planes
$(g,t)$. Read digit $2g_i+t_i$ in the alphabet ATCG indexed from zero.
Read positions 0 through 8, insert the center, then read positions 17
down through 9. Let $J$ exchange the nine-bit blocks, $L=511$ and
$F=2^{18}-1$. Reverse complement sends the planes to
$(Jg,Jt\oplus F)$ and complements the center.

Write $[a,b]=a+512b$. Form a binary span $P$ of pairs $(x,y)$.
Use the following seeds, rotating each of the four nine-bit blocks
left by the same amount, with wraparound, for shifts 0 through 5.

$$
([9,63],[0,350]),\qquad ([0,153],[9,63]).
$$

Adjoin $(F,0)$ and $(L,F)$. The verifier enumerates all XOR sums of
the fourteen rows and checks that there are 16,384 distinct sums,
that swapping both blocks preserves $P$, and that

$$
\min_{P\setminus\{0\}}\operatorname{wt}(x\lor y)=9,\qquad
\min_P\operatorname{wt}(x\lor(y\oplus F))=8.
$$

Set $Z=1022=L\oplus513$. Take $g=y\oplus Z$, $t=x\oplus L$ and
center A. Exactly 6,160 sums have $\operatorname{wt}(g)=9$.
Two such words differ by a nonzero span element outside the center.
Since $JZ=Z\oplus F$ and $JL=L\oplus F$, a mate has outside planes
$(Jy\oplus Z\oplus F,Jx\oplus L)$. Thus a comparison against a mate
uses the second minimum and gains one more mismatch at the center.
This includes comparison with the word's own mate.

The seeds came from the circulant search behind #704. I looked for
a span whose translate by $(0,F)$ stays at distance at least eight.
The middle position supplies the ninth mismatch between translates.
I tested symmetric GC forms and shifts and then searched for extra
words with center C, whose mates have center G.

For each proposed weight-eight outside mask, I compared the two
nine-bit halves separately. For each low-bit choice on the first half,
bit sets recorded which choices on the other half avoided a distance
below eight to the original outside words. I also kept candidates
with a single conflicting group of original words. I used a graph
with one vertex per candidate mate pair, dropping any pair too close
to itself. Two vertices conflict if any words across them are closer
than nine. An integer programming search gave an initial selection,
followed by exchanges that replaced individual vertices with compatible
neighbors. The final lists `OMIT` and `EXTRA` remove 79 center-A words
and add 385 center-C words, giving $6160-79+385=6466$. The search
need not be repeated to check the lists.

## Direct distance verification

The checker constructs the literal strings and independently forms
their mates by translating ACGT to TGCA and reversing. It verifies
length, alphabet, GC count and distinctness across the doubled set.
It counts mismatches to each word's own mate character by character.

For word $i$, bit $k<i$ of `seen[j][c]` means that earlier word $k$
has letter $c$ at position $j$. XOR with $2^i-1$ gives the mismatch
bits. Five integers hold the binary digits of the distances to all
earlier words. At each column XOR updates a digit and AND passes a
carry to the next digit, independently for each earlier word. The
verifier checks for overflow and partitions the bits by exact distance.
It rejects any distance below nine or above nineteen. It checks every
row total and the final total $\binom{12932}{2}=83{,}611{,}846$.

## Integer dual for the upper endpoint

If 180,198 representatives existed, adjoining their mates would give
$m=360396$ distinct words of GC weight nine and minimum distance at
least nine. A larger family contains a subset of this size. All kernel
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

Let $S$ be the sum weighted by the 199 three-index and five four-index
coefficients in `COEFF`. Let $H$ be the corresponding weighted sum
of the guaranteed lower bounds. The verifier checks all index ranges
and positive integer weights. It computes $S_0=S(0,0,0)$ and the
maximum $S_{\max}$ over all 345 triples with $0\le r\le9$,
$0\le j\le9-r$, $0\le t\le10-r$ and $2r+j+t\ge9$. The exact gap is

$$
H-mS_0-m(m-1)S_{\max}
=399082986503371303278429347298491026636800>0.
$$

This places the guaranteed total above the largest possible total,
ruling out 180,198 representatives. The proof has no numerical
tolerance or rounding assumption.

## Reproduction and credits

The prescribed offline Docker run with only `run.py` mounted used
`lts-biology-run:ba0c7bb96b07` and Python 3.12.16. It took 5.375
seconds including startup and printed 142,551 bytes. A repeat measured
17,896 KiB peak process RSS with byte-identical output. Both `-O` and `-OO`
exited 1 with empty stdout. An independent C++ pass encoded the printed
strings in two bits per letter, rebuilt their mates and reproduced
both histograms by direct pairwise comparisons. A separate integer
check using polynomial multiplication and counts of unordered endpoint
matchings reproduced the dual gap.

I adapted the circulant search, distance verifier and dual from #704
(mrcoven94-35, (18,9,9) RC) and #701 (mrcoven94-33, (20,10,10) RC).
The search also draws on #686 (mrcoven94-32), #681 (mrcoven94-31),
#680 (mrcoven94-30) and #609 (mrcoven94-9). Concurrent and related
certificates include #707 (mrcoven94-37), #705 (mrcoven94-36),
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

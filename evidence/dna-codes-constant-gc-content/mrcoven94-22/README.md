# 25,880 reverse-complement representatives at (17, 7, 8)

$$
25{,}880 \le A_4^{\mathrm{GC,RC}}(17,7,8) \le 225{,}579.
$$

This improves the lower bound of 12,864 by 13,016 representatives
(101.18%). Each word has eight G or C letters. The 25,880 words
and their reverse complements give 51,760 distinct words at minimum
distance seven. This is a secondary table entry. Its maximum remains
open.

## Benchmarks and choice of distance

I read row 17 of the second [Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of Tables 8 and 9](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records 137 unchanged entries and 33 increases. All four cells
below were unchanged. I also checked those numbers in
[Table XII of The Art of DNA Strings](https://www.academia.edu/75932456/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).
The comparison uses the reported 2012 values even where the authors
allow a choice of weight.

I compared only RC codes of length 17 and GC weight eight.
The final column gives the smallest count that would improve on
the percentage achieved here, computed as
$\lfloor B\cdot25880/12864\rfloor+1$ for benchmark $B$.

| Distance | 2010 | 2012 | Needed to exceed this gain |
| ---: | ---: | ---: | ---: |
| 3 | 26,355,520 | 26,355,520 | 53,022,455 |
| 4 | 6,587,200 | 6,587,200 | 13,252,234 |
| 6 | 97,450 | 97,450 | 196,052 |
| 7 | 12,864 | 12,864 | 25,881 |

Distance seven gave the largest increase I could certify. The family
comparison below explains why I chose it. Other constructions could
change the ranking. Only the distance-seven interval is claimed.

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
None had length 17. On 14 December 2026 I checked the READMEs of
all 30 [matching open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content).
They were #60, #98, #302, #371, #396, #421, #443, #455, #475, #480,
#552, #567, #579, #581, #583, #595, #598, #609, #614, #619, #625,
#630, #636, #640, #646, #647, #650, #652, #656 and #659.
None claimed any of the four cells. The length-17 RC claim in #614
has a different distance.

## Reproduction

Run `python -I run.py` under Python 3.12. The first line is JSON with
the table, parameters, size, checks and the complete list of plain
17-letter strings in `words`. The second line matches `claim.json`.
The program takes no inputs, uses standard-library integer arithmetic
and refuses optimized execution.

In the official offline image `lts-biology-run:ba0c7bb96b07`, with
only `run.py` mounted, the prescribed command took 8.393 seconds
including startup and printed 517,970 bytes. A second run with
the same limits measured 34,572 KiB peak process RSS via
`resource.getrusage` and produced identical bytes. Both `-O` and
`-OO` exited with status 1 and empty stdout.

An independent checker read the output strings, packed the letters
in ACGT order, reconstructed all mates and recomputed every pairwise
distance using two-bit XOR and popcount. It matched every histogram
entry, including the self-mate counts.

## Constructing the list

Use the digits 0, 1, 2, 3 for $0,1,u,u+1$ in the field with
$u^2=u+1$. Addition is XOR. The corresponding letters are A, T, C, G.
The high bit marks GC and complement adds 1. Index positions from
zero on the left.

I searched products of two degree-four factors of $x^{17}+1$ over
this field. The coefficient strings `11211` and `12121`, constant
term first, give the product `131121131`. Take its nine shifts
starting in positions 0 through 8 with zeros elsewhere. Multiply
each column by the corresponding field element below and take the
quaternary span $P$. Add the offset to get the coset.

```text
scale    33311131113111333
offset   10000320000000000
```

I chose mirror-symmetric scalings by testing the GC projection of
the scaled span. The useful projections have many masks of weight
eight. The checker builds all $4^9$ sums, using each scaled row and
its multiple by $u$ as binary generators. Every nonempty combination
has weight at least seven, and some have weight seven. This proves
injectivity and the distance bound on all differences.

Both the generating string and the scale are palindromes, so reversal
$R$ preserves $P$. For the offset $b$, the vector
$\mathbf1+b+R(b)$ is `01111231113211110`. It is the combination
with field coefficients `023131320` in increasing shift order,
checked at binary message 46,968. Thus $x\mapsto R(x)+\mathbf1$
preserves $P+b$.

The high bits have even parity separately on each of these sets.

```text
1 2 4 7  9 12 14 15
0 3 5 6 10 11 13 16
```

The checker counts eight lifts for each of the $2^{15}$ possible
masks with these parities. A weight-eight mask must have zero at the
center. The number of such masks is
$\sum_{i=0,2,4,6,8}\binom8i^2=6470$. Hence there are
$6470\cdot8=51760$ words. Reverse complement exchanges center A
with center T. Taking all words with center A gives exactly half.

## Checking distances on the printed words

The checker computes the mates directly from the strings and verifies
that they are exactly the center-T half. It checks length, alphabet,
weight and distinctness on the full union. It compares every word in
the list with its own mate. The self-distances are distributed as follows.

| Distance | 7 | 9 | 11 | 13 | 15 | 17 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Representatives | 640 | 2,072 | 4,352 | 7,808 | 7,808 | 3,200 |

For each word, the checker compares all earlier words in parallel
with one bit per earlier word. For each letter position it constructs
the mismatch bits and adds them into three counter bits per pair.
An overflow bit remembers whether the count ever reached eight.
A pair passes if it overflowed or its three bits are all one.
This covers all 1,339,522,920 unordered pairs on the actual strings.

A separate Walsh calculation recovers the complete ordered distance
histogram including the diagonal. Let $f$ indicate selected messages
in the 18-bit binary message space, and let $H$ be its unnormalized
Walsh transform. By orthogonality of binary characters,

$$
2^{-18}H((Hf)^2)(z)=\sum_x f(x)f(x+z).
$$

The difference of words indexed by $x$ and $x+z$ is the parent
word indexed by $z$. The offset cancels. The checker verifies each
division, groups the counts by parent weight and checks the total
and minimum nonzero distance. There are 19,685,376 ordered pairs
at distance seven.

## Integer association-scheme LP dual

Suppose there were at least 225,580 representatives. Keep exactly
that many and adjoin their reverse complements. The RC constraints
make the halves disjoint, and reverse complement is an isometry.
This gives $m=451160$ distinct words of weight eight and distance at
least seven. The following argument applies to any such set, regardless
of its construction.

For an ordered pair, write $r$ for the number of GC positions changed
to AT. The same number change from AT to GC. Put $u=8-r$ and $v=9-r$.
Let $j$ and $t$ count mismatches within the common GC and common AT
positions respectively. These relations have distance $2r+j+t$.

### Kernels with nonnegative totals

Take disjoint subsets of $a$ GC and $b$ AT positions. Define a feature
on a word to be zero if the prescribed classes fail. Otherwise take
the product of the signs $(-1)^{\text{low bit}}$ on those positions.
From the remaining positions choose an ordered sequence of $\ell$
disjoint ordered pairs $(p,q)$. For each pair multiply the feature
by $g_p-g_q$, where $g$ is the GC mask.

Sum the product of the features of two words over all choices and
divide by $2^\ell$. The total over all ordered word pairs is a sum of
squares divided by $2^\ell$, hence nonnegative. For the relation
$(r,j,t)$ this kernel vanishes when $a>u$ or $b>v$. Otherwise, writing
$(x)_i$ for the falling factorial and
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$, it equals

$$
F_{ab\ell}=K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The Krawtchouk factors sum the sign products. Positive pairs join a
common GC position to a common AT position. Negative pairs join
a GC-to-AT change to an AT-to-GC change. Both orientations contribute
equally. Choosing the $i$ negative pairs and assigning distinct
positions gives the displayed formula.

### Occupancy inequalities

Specify exact letters on $a$ GC and $b$ AT positions, and only the
classes on another $c$ GC and $d$ AT positions. All sets are disjoint.
Two words share

$$
G_{abcd}=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d
$$

such specifications, with impossible choices counted as zero. The
three terms used here all have $c=d=0$. The number of specifications
$L$ and the total hits $Q$ are

$$
L=\binom{17}a\binom{17-a}b\binom{17-a-b}c
\binom{17-a-b-c}d2^{a+b},\qquad
Q=m\binom8a\binom9b\binom{8-a}c\binom{9-b}d.
$$

Summing $G$ over ordered pairs counts the sum of the squared
occupancies. Write $Q=qL+e$ with $0\le e<L$. For each integer
occupancy $h$ we have $(h-q)(h-q-1)\ge0$. Thus the sum is at least
$(L-e)q^2+e(q+1)^2$. This gives a linear constraint on the pair
distribution for fixed $m$.

### Excluding the next size

I used numerical LP to choose active constraints, solved the resulting
linear system over the rationals and cleared denominators. The verifier
uses the resulting integers alone. It checks the signs and index ranges
of all 218 nonzero multipliers. Each `DUAL` row fixes $(a,b)$ and
starts at $\ell=0$. The three `CELLS` keys specify $(a,b,c,d)$.

Let $S$ be the weighted sum of the 215 kernels $F$ and three kernels
$G$. The checker evaluates $S(0,0,0)$ and every one of the 280
off-diagonal relations with $2r+j+t\ge7$. The total is at most
$mS(0,0,0)+m(m-1)\max S(r,j,t)$, where the maximum is over these
280 relations. The weighted occupancy lower bounds alone exceed
this cap. The exact numbers are given below.

```text
diagonal      2912742044724077818212636108607608222274499277629455663104000
maximum       1394809987731559102598470085713826701867078339854336000
excess        4282784462424402816410376735659471123852444089996359499776000
```

The remaining kernels have nonnegative totals. This contradiction
excludes 225,580 representatives, giving the upper endpoint 225,579.

## How the other three distances were screened

These comparisons concern specific families. They impose no restrictions
on the upper certificate above.

For distances three and four I considered the dictionary method of
#656 and #659. With one full low-bit checksum block per GC mask,
of rank at least five and seven respectively, even using all masks
gives at most $\binom{17}8 2^{17-5}/2=49{,}786{,}880$ and
$\binom{17}8 2^{17-7}/2=12{,}446{,}720$ representatives.
Neither reaches the corresponding threshold.

I also bounded weight-eight slices of single affine quaternary codes
in the ATCG mapping above, requiring the doubled set to be contained
in the slice. I used dimensions 14, 13 and 10 for distances 3, 4
and 6 as in Grassl's entries for
[dimension 14](https://www.codetables.de/BKLC/BKLC.php?q=4&n=17&k=14),
[dimension 13](https://www.codetables.de/BKLC/BKLC.php?q=4&n=17&k=13)
and [dimension 10](https://www.codetables.de/BKLC/BKLC.php?q=4&n=17&k=10).
This screen permits coordinate scaling and translation. Independent
nonlinear changes to the selected words can escape these bounds.

Let $k$ be the parent dimension. Project its linear part onto the
high bits. The kernel $L$ is binary with dimension $h$ and distance
at least the parent distance. Write $U$ for the binary orthogonal
complement of the image, of dimension $s=17-2k+h$. If $U$ contains
the all-ones vector, the sum of the quaternary digits vanishes on
the linear part. Indeed its high bit vanishes even after multiplication
by $u$, so its low bit vanishes too. The sum is then constant on the
coset. Reverse complement changes it by 1 at odd length, so such a
coset cannot contain a word and its mate.

Otherwise the number of representatives is bounded by

$$
\frac{4^k}{2^{18}}\sum_{z\in U}
\left|[x^8](1-x)^{|z|}(1+x)^{17-|z|}\right|.
$$

To see this, expand membership in the translated projection by
averaging the binary characters indexed by $U$. Sum over masks of
weight eight, discard the translation signs by absolute values,
multiply by $2^h$ lifts and divide by two. The term at zero is
24,310. The terms at weights 1, 2, 15 and 16 have magnitude 1,430.
Every other possible nonzero term has magnitude at most 286.

At distance three the disjoint radius-one balls give $18\cdot2^h\le
2^{17}$, so $h\le12$ and $s\le1$. At distance four, puncturing one
binary position gives $17\cdot2^h\le2^{16}$, so $h\le11$ and
$s\le2$. Using 1,430 for each nonzero term gives respective ceilings
of 26,357,760 and 7,321,600 representatives.

At distance six we have $h\le8$. Otherwise take a nine-dimensional
binary subcode. Griesmer forces minimum weight six, since distance
seven would need at least 19 positions. Removing the support of a
minimum word leaves dimension eight and distance at least three on
11 positions. The only kernel words are zero and the minimum word,
and adding the latter to a lift lets us keep at most three ones
on the removed support. This contradicts $12\cdot2^8>2^{11}$.
Here the binary Griesmer inequality
$n\ge\sum_{i=0}^{h-1}\lceil d/2^i\rceil$ follows by iterating the same
removal step with residual distance at least $\lceil d/2\rceil$.

Thus $s\le5$. For $s\le4$ even 15 terms of 1,430 suffice.
For $s=5$, adjoin the all-ones vector to $U$ and form a graph on
the 17 positions plus a dummy position. A weight-one vector in
the enlarged space gives an edge to the dummy. A weight-two vector
gives its ordinary edge. These edges correspond bijectively to
the four exceptional weights in $U$, using complementation when
needed. Each connected component is a clique by addition of edges.
The edge span has dimension at most five. Otherwise a basis of six
edges would have to cover all 17 positions to span the all-ones vector.

A six-vertex clique is impossible. The even subcode of $L$ has
dimension at least seven and is orthogonal to the enlarged space.
Its bits agree throughout each clique, with dummy bit zero. Setting
the common bit to zero costs at most one dimension. Deleting at
least five fixed positions would leave dimension at least six and
distance at least six on at most 12 positions, whereas Griesmer
requires at least 14. A clique of size $q$ costs $q-1$ dimensions,
so the largest possible edge count is $\binom52+\binom22=11$.
This bounds the number of representatives by
$4(24310+11\cdot1430+20\cdot286)=183040$, below 196,052.

## Credits

Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 provided the benchmarks. I used the association
scheme and occupancy method of #614 and #659, recomputing the
multipliers for this cell. The direct bit counters and Walsh check
follow the verification approach of #598. The cyclic generator,
scaling, offset and selected list are specific to this construction.

Related contributions in this series include
[#659 (mrcoven94-21)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/659),
[#656 (mrcoven94-20)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/656),
[#652 (mrcoven94-19)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/652),
[#650 (mrcoven94-18)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/650),
[#647 (mrcoven94-17)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/647),
[#646 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/646),
[#640 (mrcoven94-15)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/640),
[#636 (mrcoven94-14)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/636),
[#630 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/630),
[#625 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/625),
[#619 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619),
[#614 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614),
[#609 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609),
[#598 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598),
[#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595),
[#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583),
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475),
[#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).

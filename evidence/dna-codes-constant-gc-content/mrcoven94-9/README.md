# 36,322 reverse-complement words at (19, 8, 9)

$$
36{,}322 \le A_4^{\mathrm{GC,RC}}(19,8,9) \le 689{,}411.
$$

Each word has length 19 and exactly nine letters in C or G. The minimum
Hamming distance in the set of words and their reverse complements is
eight. The exact maximum remains open.

| Comparison for length 19 and distance 8 | Published lower bound | Increase |
| --- | ---: | ---: |
| [Gaborit–King, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html), second table | 11,319 | 220.9% |
| [Aboluion, Smith and Perkins, 2012](https://doi.org/10.1016/j.disc.2011.11.021), Table 8 | 11,542 | 214.7% |

Table 8 takes the maximum over GC weights. The comparison uses its
reported number, without assuming which weight attained it. I checked
the number in [Mikhail Levit's transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
and [Table XII of The Art of DNA Strings](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).
The percentages are rounded to one decimal place.

Run `python3 -I run.py` with Python 3.12. The first JSON line contains
the table, parameters and all 36,322 representatives. The last line is
`{"interval": ["36322", "689411"]}`. The verifier uses standard-library
integers only and rejects optimized Python. It reads no files.

## A reflection that fixes two middle letters

The starting point is the quaternary quadratic-residue construction
for [19,9,8] in [Grassl's tables](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=9).
Use digits 0, 1, 2, 3 for $0,1,u,u+1$, where $u^2=u+1$. Addition is XOR.
Conjugation squares a digit, exchanging 2 and 3 and fixing 0 and 1.

Index the positions by $i=-9,\ldots,9$ modulo 19. For the nonzero
quadratic residues $Q$, take the seed

$$
s_i=3\mathbin{\mathrm{XOR}}[i\in Q]\mathbin{\mathrm{XOR}}(2[i=0]).
$$

For $j=0,\ldots,8$ take the row whose entry at $i$ is $s_{i-j}$
multiplied in the field by the corresponding digit of `SCALE`.
The checker enumerates their span $P$. It checks that all $4^9$ words
are distinct, every nonzero word has weight at least eight, and every
word has an even number of high bits set. Each field coefficient uses
two successive message bits, starting with the least significant bits
for row zero. XOR of messages therefore gives the difference of words.

Let $T$ reverse the positions and conjugate each digit. This binary
linear involution sends all 18 binary generators into $P$, so it
preserves $P$. The translation `OFFSET` is also fixed by $T$. After
adding it, read the outer digits in order 0, 1, 2, 3 as follows.

| Positions | 0 | 1 | 2 | 3 |
| --- | --- | --- | --- | --- |
| Left of center | A | T | C | G |
| Right of center | T | A | C | G |

On these positions $T$ now acts by reverse complement. At the center
use A for 2 and T for 3. Give 0 and 1 the GC class. This reverses the
high-bit test at the center, as implemented by `MASK`. Filtering for
weight nine gives the following counts.

| Middle digit | Eligible words | Representatives | Middle letter of representative |
| --- | ---: | ---: | --- |
| 2 and 3 | 49,040 | 24,520 | A |
| 0 | 21,872 | 10,936 | C |
| 1 | 21,872 | 866 | C |

There is a problem with a fixed letter mapping at the center. The
involution fixes each of 0 and 1, whereas complement must exchange C
and G. For these digits, assign C to the chosen member of each retained
two-element orbit and G to its image under $T$. Discard fixed words.
The digit-zero group has no fixed words. The digit-one group has 120.

The only possible loss of distance occurs when a zero and a one
receive the same letter. Only original distance-eight pairs can then
violate the bound. It suffices to exclude such pairs among the chosen
C representatives. The G pairs are their images under the isometry $T$.

## Choosing orientations by Walsh convolution

Sort the smaller members of the 10,876 nontrivial digit-one orbits as
packed integers, with the leftmost digit least significant. Indices
$2k$ and $2k+1$ mean member $k$ of that sorted list and its reflection,
respectively, starting at zero. The 866 indices in `PICKS` specify a
set $E$ of digit-one representatives.

I found them by searching an independent set graph. A vertex is an
oriented digit-one orbit. Join opposite orientations of the same
orbit. Also join two vertices if their distance-eight neighbors would
block opposite members of a digit-zero orbit. I used greedy selection
and local changes to the selected vertices. The verifier needs only
the resulting indices and checks the blocking condition directly.

On the binary message space let $f$ indicate $E$ and let $g$ indicate
the 72 parent words of weight eight with middle digit one. The
unnormalized Walsh transform $H$ has entries $(-1)^{v\cdot x}$. Then

$$
H((Hf)(Hg))(z) = 2^{18}\sum_x f(x)g(x+z).
$$

Expanding the pointwise product gives this identity because summing a
binary character over the space gives zero unless the character is
constant. A positive output at a digit-zero word means that placing C
there would lose distance against some member of $E$. For each
digit-zero orbit take its smaller member unless blocked, in which case
take its reflection. The checker verifies that none chosen are blocked.
This yields $24{,}520+10{,}936+866=36{,}322$ representatives.

## Exhaustive check on the emitted letters

The checker independently forms all Watson–Crick reverse complements
and compares their set with the encoded reflections. It checks length,
alphabet, GC weight and distinctness for all 72,644 words. It directly
counts all 36,322 distances to the word's own mate. The smallest is
nine. The first two representatives have distance eight.

For each new word, bit $j$ of an integer refers to earlier word $j$.
At each position the checker forms a mask of all earlier mismatches.
Three bit planes accumulate the distances modulo eight. The first carry
out of the third plane permanently marks a pair as passing, including
distances that reach sixteen. Every earlier bit must be marked. This
covers all 2,638,539,046 unordered pairs in the doubled code.

## Upper bound for arbitrary codes

A reverse-complement code of size 689,412 would double to $m=1{,}378{,}824$
distinct words of GC weight nine and distance at least eight. Indeed,
reverse complement is an isometry preserving GC weight, and every
cross distance is positive, including each self-mate distance. A larger
code would have such a subset. We rule out this doubled size without
assuming linearity or the construction above.

For an ordered pair of words write $r$ for the number of GC to AT
changes. There are also $r$ AT to GC changes. There are $u=9-r$
positions with both letters GC and $v=10-r$ with both AT. Let $j,t$
count unequal letters in those two sets. The distance is $2r+j+t$.

### Kernels with nonnegative total

Choose disjoint sets of $a$ GC and $b$ AT positions. A feature is zero
if a word fails those class conditions. Otherwise multiply the signs
of its letters on the chosen positions, using opposite signs within
each class. On the remaining positions choose an ordered list of
$\ell$ disjoint ordered pairs $(i,k)$ and multiply by $g_i-g_k$ for
each pair, where $g_i$ is the GC indicator.

Sum products of corresponding features of two words over the choices,
then divide by $2^\ell$. Summing this kernel over all ordered word
pairs including the diagonal gives a nonnegative multiple of a sum of
squares. Set $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and write $(x)_i$
for the falling factorial. The kernel indexed by $(a,b,\ell)$ is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

It vanishes if $a>u$ or $b>v$. The two Krawtchouk factors sum the
signs over the first sets. A remaining position pair contributes
$+1$ when joining a common GC to a common AT, $-1$ when joining
opposite changes, and zero otherwise. The two orientations cancel
the normalization for each pair. This gives the falling factorials.

### Integer counts for partially specified positions

A cell fixes exact letters on $a$ GC and $b$ AT positions, then fixes
only the classes on another $c$ GC and $d$ AT positions, all disjoint.
The kernel counts specifications shared by both words,

$$
G_{abcd}=\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

Use zero when a set cannot fit. The kernel total is the sum of squared
cell occupancies. There are $L$ cells and $Q$ total hits, where

$$
L=\binom{19}{a}\binom{19-a}{b}\binom{19-a-b}{c}
\binom{19-a-b-c}{d}2^{a+b},
\qquad
Q=m\binom9a\binom{10}b\binom{9-a}c\binom{10-b}d.
$$

Write $Q=qL+e$ with $0\le e<L$. Each integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. Summing gives the lower bound
$(L-e)q^2+e(q+1)^2$ on the kernel total.

### Exact dual check

Numerical linear programming suggested the weights. All inequalities
below are checked with integers. In `DUAL` the list for $(a,b)$ starts
at $\ell=0$. In `CELLS` each key is $(a,b,c,d)$. For a kernel $G$
and stored positive weight $w$, the multiplier is
$1316818944000w/G(0,0,0)$. The checker verifies exact divisibility.

Let $F$ be the weighted sum of the 265 active kernels. Its diagonal
value is 26336378880000553063956480000. Over all 370 triples with
$0\le r\le9$, $0\le j\le u$, $0\le t\le v$ and $2r+j+t\ge8$ the
maximum is 3080866588020574617600. Thus the total is at most
$mF(0,0,0)+m(m-1)\max F$. The weighted cell lower bounds alone exceed
this cap by 13722782409882453444938956800. All other totals are
nonnegative. This contradiction proves the claimed upper endpoint.

## Related work and overlap

The construction builds on Gaborit and King's linear methods, the
involution searches of Aboluion, Smith and Perkins, and the Walsh and
letter-switching methods of [#598 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598)
and [#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595).
The upper argument extends the integer counts in #598 to partially
specified positions. [King's counting bounds](https://arxiv.org/abs/math/0306197)
and [#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583)
also informed this certificate.

Earlier related contributions include
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).

I checked the evidence in the 17 open problem PRs #60, #98, #302,
#371, #396, #421, #443, #455, #475, #480, #552, #567, #579, #581,
#583, #595 and #598, and all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
None claimed this reverse-complement cell.

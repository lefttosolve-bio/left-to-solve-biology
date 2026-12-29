# 25,740 reverse-complement words at (18, 8, 9)

$$
25{,}740 \le A_4^{\mathrm{GC,RC}}(18,8,9) \le 223{,}419.
$$

The lower bound improves the 10,496 in row 18, column 8 of the second
[Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html)
by 145.2%. It also improves the later figure of 10,908 by 136.0% after
rounding. That comparison uses [Mikhail Levit's table transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
of [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021).
The exact maximum remains open.

Run `python3 -I run.py` under Python 3.12. The first line is a JSON object
with the table, parameters and all 25,740 representatives. The last line
is `{"interval": ["25740", "223419"]}`. The verifier uses standard-library
integers, needs no external files or network and rejects optimized Python.

## Turning two fixed positions into a reverse-complement pair

The starting point is the quaternary [18,9,8] code of MacWilliams,
Odlyzko, Sloane and Ward in [Grassl's code tables](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=9).
Use digits 0, 1, 2, 3 for $0,1,u,u+1$ with $u^2=u+1$. Addition is XOR.
Read digits as A, T, C, G in that order. Complement adds 1 and the high
bit indicates GC membership.

I searched for involutions preserving the supports of minimum-weight
words. The useful one exchanges eight pairs of positions and fixes two.
To reproduce the form in `ROWS`, divide the original columns by the
corresponding digits of `132313231232312211` in the field. Reorder them
by the following one-based indices and row-reduce over the field.

```text
2 4 6 7 8 9 11 12 1 16 15 18 14 13 10 17 5 3
```

The verifier works directly from the resulting matrix. It constructs
the span $P$ of all nine rows and checks that the $4^9$ sums are distinct
and that the minimum nonzero weight is eight. By linearity this is the
minimum distance. The map $p$ reverses all positions except positions
9 and 10, which it fixes individually. Each permuted generator belongs
to $P$, so $p(P)=P$.

Translate every word by $b$ as given below. The checker also verifies
that $s$ belongs to $P$ and checks the last identity.

```text
b              000000000011000300
s              112111003300111211
s + b + p(b)   111111113311111111
```

Consequently $T(x)=p(x)+s+b+p(b)$ preserves the translate $P+b$.
On the outer 16 letters it acts by reverse complement. In the middle
it adds 3 to both digits, switching their GC classes without exchanging
their positions.

Take as $C$ the weight-nine words in $P+b$ with an AT letter at position
9 and a GC letter at position 10. The high-bit patterns of $P$ are
exactly the even-weight binary vectors, each twice, as checked by
enumeration. Since $b$ has odd GC weight, each odd pattern occurs twice
in the translate. Thus $|C|=2\binom{16}{8}=25{,}740$.

The image $T(C)$ consists of the weight-nine words with opposite middle
classes. In this half alone, replace the middle pair $(a,b')$ by
$(b'+2,a+2)$. This is an isometry within the half. Across halves both
middle positions always disagree, before and after the replacement.
The outer positions are unchanged. Applied after $T$, the replacement
sends an original pair $(c,d)$ to $(d+1,c+1)$, precisely the missing
step of reverse complement. The resulting set is therefore
$C\cup\mathrm{rc}(C)$ with all distances preserved. This includes
each word paired with its own mate.

## Two exhaustive distance checks

The checker reconstructs the reverse complements from the printed
representatives and checks equality with the transformed second half.
It verifies the alphabet, length, GC weight and distinctness of all
51,480 words. It compares all 25,740 self-mate pairs directly. Exactly
640 attain distance eight.

For each word, bit $j$ of a Python integer represents earlier word $j$.
The checker forms a mismatch mask at every position, then adds each
mask into three binary counter bits per earlier word. A carry out of
the third bit permanently marks that distance as at least eight.
Every earlier word must be marked. This checks all 1,325,069,460
unordered pairs on the actual letters.

A second computation gives the complete distance distribution. Before
the middle-pair replacement, let $f$ indicate the two selected halves
on the 18 binary message bits. The ordering of `parent` uses two new
bits for each successive row coefficient. The difference of two parent
words is the parent word indexed by the XOR of their messages. The
translation cancels and the replacement preserves distances.

For the unnormalized Walsh transform $H$ with entries
$(-1)^{v\cdot x}$, the component of $H((Hf)^2)$ at $z$ equals
$2^{18}\sum_x f(x)f(x+z)$. Indeed, after expanding the pointwise
square, the sum over $v$ vanishes unless the two messages sum to $z$.
The verifier checks exact divisibility, removes the diagonal and
groups the ordered counts by the weight of the difference.

| Distance | 8 | 10 | 12 | 14 | 16 | 18 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ordered pairs | 33,837,600 | 196,990,416 | 766,922,496 | 1,085,739,264 | 533,069,400 | 33,579,744 |

## Upper bound for arbitrary codes

Any RC code of size 223,420 would give $m=446{,}840$ distinct words
of weight nine and distance at least eight by adjoining its reverse
complements. This follows from the cross-distance condition and the
isometry of reverse complement. A larger code contains such a subset.
The following integer linear programming certificate rules out this
doubled size. The argument uses no linearity or symmetry of the words.

For an ordered pair of words let $r$ count positions of type GC in
the first and AT in the second. There are also $r$ changes the other
way. Set $n'=9-r$. Among the $n'$ common GC positions let $j$ count
unequal letters, and among the $n'$ common AT positions let $t$ count
unequal letters. The distance is $2r+j+t$.

### Kernels with nonnegative total

For $a,b,\ell\ge0$, choose disjoint position sets of sizes $a,b$,
requiring GC on the first and AT on the second. A feature is zero on
failure. Otherwise start with the product of the signs $(-1)^{\text{low bit}}$
at the chosen positions. From the remaining positions choose an ordered
list of $\ell$ disjoint ordered pairs $(i,k)$. For each, multiply by
$g_i-g_k$, where $g_i$ is the GC indicator of the word.

Sum the products of corresponding features of the two words over all
such choices and divide by $2^\ell$. The sum of this kernel over all
ordered word pairs, including the diagonal, is nonnegative because
it is a positive multiple of a sum of squares.

Write $K_a(n',j)=[z^a](1-z)^j(1+z)^{n'-j}$. Summing over the first
two sets gives $K_a(n',j)K_b(n',t)$. The remaining positions have
type pairs GC/GC, AT/AT, GC/AT and AT/GC with counts
$n'-a,n'-b,r,r$. A pair of positions contributes $+1$ when joining
the first two types, $-1$ when joining the last two, and zero otherwise.
The two orientations cancel the normalization factor per pair.
Writing $(x)_k$ for the falling factorial, the remaining factor is

$$
B_{ab\ell}(r)=\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(n'-a)_{\ell-i}(n'-b)_{\ell-i}(r)_i^2.
$$

The checker adds the expression with $a,b$ exchanged, using the same
$B$. It returns zero when either set cannot fit. These symmetrized
kernels have coefficients in `DUAL`, indexed by $(a,b)$ and then by
$\ell$ starting at zero.

### Integer counts of exact letters

For the additional terms in `CELLS`, specify the exact letters on
$a$ GC and $b$ AT positions. The unsymmetrized kernel counts shared
specifications and equals $\binom{n'-j}{a}\binom{n'-t}{b}$. Its sum
over ordered word pairs is the sum of squared occupancies of

$$
L=\binom{18}{a}\binom{18-a}{b}2^{a+b}
\quad\text{cells with total occupancy}\quad
Q=m\binom9a\binom9b.
$$

Write $Q=qL+e$ with $0\le e<L$. Each integer occupancy $v$ satisfies
$(v-q)(v-q-1)\ge0$, so the sum is at least
$(L-e)q^2+e(q+1)^2$. Exchanging $a,b$ gives the same lower bound.
The checker adds both kernels and doubles this contribution.

### Checking the contradiction

The coefficients were found by numerical linear programming, then
rounded and checked independently with integers. For each kernel $G$
and stored weight $v$, the actual multiplier is
$263363788800v/G(0,0,0)$. The checker verifies positivity and zero
remainder. Let $F$ be the resulting weighted sum.

The diagonal value is 13168189440000263363788800. Enumerating all
315 triples with $0\le r\le9$, $0\le j,t\le9-r$ and $2r+j+t\ge8$
gives a maximum of 4362074286564556800. Thus the total sum is at most
$mF(0,0,0)+m(m-1)\max F$. The integer cell contributions alone exceed
this cap by 19783386660893047957094400. The other kernels have
nonnegative totals, proving the contradiction.

## Sources and overlap

The construction builds on the linear-code methods of Gaborit and King
and the Walsh approach of [#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595),
which treats ordinary GC at (18, 10, 9). [King's counting bounds](https://arxiv.org/abs/math/0306197)
and [#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583)
informed the upper certificate. Earlier related certificates include
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).

The open problem PRs checked were #60, #98, #302, #371, #396, #421,
#443, #455, #475, #480, #552, #567, #579, #581, #583 and #595.
Neither those claims nor the 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
cover this reverse-complement cell.

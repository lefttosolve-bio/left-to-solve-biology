# 72 reverse-complement words at (18, 12, 9)

The certified interval for the reverse-complement table is

$$
72 \le A_4^{\mathrm{GC,RC}}(18,12,9) \le 300.
$$

The [Gaborit–King tables](https://rambutan.umassmed.edu/king/dnacodes.html)
of June 23, 2010 give $49^v$ in row 18, column 12 of the second table.
The superscript credits Montemanni and Smith. The construction adds 23
words, an increase of nearly 47%. The ordinary GC table has a different
entry. None of the 39 records in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
or the other problem PRs checked covers this reverse-complement cell.

There is also a separate result for the requested length-13 cell,
$10 \le A_4^{\mathrm{GC,RC}}(13,10,6) \le 15$. The new part there is the
upper bound. Both maxima remain open. Only the length-18 interval is
reported in claim.json.

## Construction

Write $R$ for reversal followed by exchanging A with T and C with G.
Use the field of four elements in the order $0,1,t,t+1$ with
$t^2=t+1$. Encode these elements by the digits 0 through 3, respectively,
and map the digits to A, T, C, G in that order. Addition is binary XOR.

For $p=(a,b,c,d)$ evaluate
$$
f_p(x,y)=a(x^2+xy+t y^2)+bx+cy+d.
$$
For each $y$ in field order take $x=0,t$ in that order. Multiply
the value by $t$ for $y=0,1$ and leave it unchanged otherwise.
Convert the eight values to letters to form $H(p)$. Define
$$
T(p)=(a,b,c+a,d+a+b).
$$
Then $f_{T(p)}(x,y)=f_p(x+1,y)$ and $T^2$ is the identity. Pairing
$x$ with $x+1$ lets the two outside blocks use all 16 evaluation points.

1. Enumerate the 256 parameter tuples. Retain those with $p<T(p)$ in
   lexicographic order for which $H(p)R(H(T(p)))$ contains eight G or C
   letters.
2. Insert two letters between the blocks. Use AC for $a=0$, AG for
   $a=1$ and TC for $a=t+1$. Each case contributes 24 words.
   No tuple with $a=t$ survives.
3. Take the resulting 72 words for $C$. Applying $R$ exchanges the two
   parameter tuples in each pair and reverses and complements the tag.

The choice of multiplier by $y$ came from searching for many evaluations
of GC weight eight. The tags contribute one more GC symbol. Words from
different values of $a$ have different tags even after applying $R$,
so one extra difference is guaranteed. Within a class, two different
polynomials differ by a nonzero affine function, with at most four
zeros on the plane. The checker directly verifies all distances.

| Hamming distance | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Unordered pairs in the doubled set | 3248 | 3456 | 1680 | 0 | 712 | 1152 | 48 |

## Upper bound at length 18

For either cell, the reverse-complement condition makes $C$ and $R(C)$
disjoint. Since $R$ preserves distances and GC weight, their union has
twice the size and still satisfies the ordinary constraints. It suffices
here to exclude any $m=602$ rows of length 18, weight nine and distance
at least 12. We give a cubic Delsarte bound with an integer correction
on triples of columns.

### Character sums

Identify a letter $x$ with its two bits. Write $\chi_s(x)=(-1)^{s\cdot x}$
using the binary dot product. For each choice of $k$ positions and a
nonzero label $s$ on each, sum the product of the corresponding signs
over the rows, then square that sum. Let $S_k$ add these squares over
the choices. In particular $S_0=m^2$.

For two rows with $u$ agreements, the sum of sign products over the
three nonzero labels at a position is 3 for a match and $-1$ otherwise.
By expanding the squares, $S_k$ is the sum over ordered row pairs,
including the diagonal, of the coefficient $K_k(u)$ of $z^k$ in
$(1+3z)^u(1-z)^{18-u}$. The checker verifies for every $0\le u\le18$
that
$$
32(u-6)(u-3)(u-2)=144+72K_1(u)+16K_2(u)+3K_3(u).
$$
The left side is nonpositive at the allowed off-diagonal integers
$0,\ldots,6$. Consequently
$$
144m^2+72S_1+16S_2+3S_3 \le 32\cdot2880m. \tag{1}
$$

Label 2 gives the GC sign, positive on A and T. Its sum over positions
is zero on each row. Let $g_{ij}$ sum the product of these signs at
positions $i,j$ over rows. Squaring the zero row sums gives
$\sum_{i<j} g_{ij}=-9m$. Replacing each $g_{ij}^2$ in $S_2$ with
$(g_{ij}+32)^2$ therefore reduces the global sum $S_2$ by
$B=64\cdot 9m-153\cdot 32^2$.

### An integer bound on each triple

On a given triple of positions, let $U,V,W$ be the sums of squares
of the single, double and triple character sums supported there,
respectively. Use the replacement above in $V$. Put
$L=3U/17+V/3+W$. Each position lies in 136 triples and each pair in
16. Thus the left side of (1) equals
$$
144m^2+16B+3\sum_{\text{triples}} L. \tag{2}
$$

We show $L\ge108$ individually. First, $W\ge36$. At each position the
parities of the negative counts of the three nontrivial signs have
the form $(u,v,u\mathbin{\mathrm{xor}}v)$. A product of signs has
negative-count parity equal to the XOR of its individual parities.
Enumerating the four patterns at each of three positions shows that
at least nine of the 27 products have even negative counts. For each,
the character sum is 2 modulo 4 since $602\equiv2\pmod4$.

Let $h$ count rows in the 64 letter triples. Use reference counts $b$
equal to 8 when all three letters have the same GC status and 10
otherwise. Their sum is 608. Their only nonconstant nonzero character
sums are $-32$ on the three GC pairs, checked by enumeration.
Write $e=h-b$ and $E=\sum e^2$. Since $\sum e=-6$ and the errors are
integers, $E$ is even and at least 6.

Character orthogonality gives a total squared transform of $64E$
for $e$. The constant term contributes 36. The three GC pair
coefficients are $g_{ij}+32$.
Thus $U+V+W=64E-36$ exactly.

* If $E\ge8$, nonnegativity gives
  $17L\ge3(64E-36)+14W\ge3\cdot476+14\cdot36>17\cdot108$.
* If $E=6$, exactly six distinct cells have error $-1$ and all
  others have zero error. At one position let $r_x$ count how many of
  these six cells use letter $x$. Its contribution to $U$ is
  $4\sum_x r_x^2-36$ by orthogonality. Summing the squared counts over
  three positions counts 18 diagonal matches and twice the number of
  agreements among unordered pairs of the six cells. Each pair agrees
  in at most two positions. Hence
  $U\le4(18+4\binom62)-108=204$. It follows that
  $51L=17\cdot348-8U+34W\ge51\cdot108$.

Substituting in (2) gives at least 55,491,840. The right side of (1)
is 55,480,320. This contradiction excludes 602 rows. Any larger
reverse-complement code would contain 301 representatives and would
give precisely such a set after doubling.

## Separate upper bound for (13, 10, 6)

The verifier includes ten representatives matching the table entry
$10^v$. To rule out 16, suppose that doubling 16 representatives gives
32 rows. For counts $(a,t,c,g)$ in any column, the program enumerates
all histograms and checks
$$
\binom a2+\binom t2+\binom c2+\binom g2\ge112+16-c-g.
$$
Thus the total number of agreements over unordered row pairs is
at least $13\cdot128-32\cdot6=1472$. Each pair agrees at most three
times. Mates agree an even number of times since the middle letter
changes and all other matches occur in mirrored pairs. Consequently
the total is at most $3\binom{32}2-16=1472$.
Equality forces two matches for every mate pair and three for every
other pair.

Let $A(x,y)$ count agreements. On the 16 representatives form the
binary matrix with entries
$A(x,y)+A(x,R(y))$ modulo two. It is the identity by the forced
counts, with $13+2$ on the diagonal and $3+3$ elsewhere before
reduction.

Store one mirrored pair as its left letter and the complement of
its right letter. Then $R$ interchanges the two stored letters. The
local contribution for states $(a,b)$ and $(c,d)$ is the parity of
the four comparisons of one letter from each state. The program
constructs the entire 16-state matrix and checks binary rank two.
At the center the four-state matrix tests membership in the same
complement pair and also has rank two. The matrices on the actual
representatives select rows and columns of these local matrices,
possibly with repetition, which cannot increase rank. Their sum has
rank at most $6\cdot2+2=14$, contradicting rank 16.

## Replay and credits

Run `python3 -I run.py` in Python 3.12. The first line identifies the
length-18 table cell and lists all 72 words. The final line is
`{"interval": ["72", "300"]}`. The checker uses only standard-library
integer operations. It rejects optimized execution. It checks the
alphabet, length, GC count, distinctness, all ordered crossed distances
including self comparisons and every unordered pair in each doubled
code. The search software and external tables are unnecessary for replay.

The construction uses the finite-field approach of Gaborit and King,
[Linear constructions for DNA codes](https://rambutan.umassmed.edu/king/dnacodes.html)
(2005). The table comparison uses their 2010 update and the October
2026 collection by owhs linked above. [King's bounds](https://arxiv.org/abs/math/0306197)
and earlier certificates informed the counting arguments and checks.
These include [#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579)
and [#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581)
at distance 14, [#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).

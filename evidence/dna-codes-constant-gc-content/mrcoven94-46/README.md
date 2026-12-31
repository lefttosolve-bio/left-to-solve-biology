# 13,120 reverse-complement representatives at (15, 6, 7)

$$
13{,}120 \le A_4^{\mathrm{GC,RC}}(15,6,7) \le 77{,}687.
$$

The lower bound adds 6,486 representatives to the 2010 entry
(+97.77%) and 6,472 to the 2012 entry (+97.35%). This submission
claims one secondary table cell. The exact maximum remains open.

The 13,120 words and their reverse complements form a set of
26,240 distinct words. Exactly 2,116,096 unordered pairs have
distance six. The least distance to a word's own reverse complement
is seven, attained by 1,056 representatives. The set is maximal
under inclusion. Every other word of length 15 and GC weight seven
has at least seven neighbors at distance below six in the set.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The first
JSON line includes the complete list of literal DNA strings and
two histograms indexed by distance. The last line matches
`claim.json`. No solver or auxiliary file is needed.

```python
import json

with open("result.txt") as f:
    data = json.loads(f.readline())
    claim = json.loads(f.readline())
assert (data["table"], data["n"], data["d"], data["w"]) == ("GC,RC", 15, 6, 7)
words = data["words"]
assert len(words) == data["size"] == 13120
assert sum(data["self_distances"]) == 13120
assert sum(data["unordered_distances"]) == 344255680
assert claim == {"interval": ["13120", "77687"]}
```

With only `run.py` mounted, the prescribed offline Docker run in
`lts-biology-run:ba0c7bb96b07` took 5.647 seconds including startup
and printed 236,473 bytes. An instrumented repeat under the same
limits took 4.738 seconds, gave identical output and measured
35,992 KiB peak process RSS using `resource.getrusage` on Python
3.12.16. Both `-O` and `-OO` exited with status 1 and empty stdout.

A separate C++ checker read the emitted strings, encoded them in
ACGT order, reconstructed the mates, checked length, alphabet,
weight and distinctness, and directly measured all 344,255,680
unordered distances. Both histograms agreed. A second integer
calculation with polynomial multiplication and unordered endpoint
matchings reproduced the upper certificate's gap.

## Benchmarks and selection

I compared the smaller of the two percentage gains, using the larger
historical lower bound $B$ as denominator. The last column gives
$\lfloor 13120B/6648\rfloor+1$, the first size that would improve
on the selected ratio. A blank means the repository has no entry.

| RC distance at length 15, weight 7 | 2010 | 2012 | Table XII | owhs 2026 | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 411,821 | 411,821 | 411,821 | | 812,740 |
| 6 | 6,634 | 6,648 | 6,648 | | 13,121 |
| 7 | 1,600 | 1,600 | 1,600 | | 3,158 |
| 8 | 347 | 410 | 410 | 395 | 810 |

I used the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
[Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
allows a choice of GC weight. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
includes its caption but omits the numerical cells. I used
[Mikhail Levit's comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
covering 170 entries, with 137 ties and 33 increases. Only distances
six and eight changed among these four. I checked all four values
against [The Art of DNA Strings, Table XII](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The only length-15 record is `GCRC_n15_d8`, with 395 representatives.

On December 14, 2026 I checked changed paths for 634
[open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #719 and reviewed the 54 matching submission READMEs.
These were the 47 credited below plus #60, #98, #302, #371,
#396, #455 and #480. The other length-15 entries were #371 and
#480 at distance twelve, #702 at five and #705 at three. None
claimed the four cells in the table.

### Search scope

Distance six gave the best gain I found. The ranking is specific
to the searches. Only distance six is certified by this submission.

At four I tried a 14-position checksum with a separate central
letter. For each outer GC mask the low-bit checksum had 128
preimages. I kept all weight-seven masks for center A, with their
T mates. For center C I used one outer weight-six mask from each
nontrivial reversal orbit, with the G mates. The trial count was
$128(\binom{14}7+(\binom{14}6-\binom73)/2)=629248$.

At seven and eight I tested binary linear spaces of dimensions
14 and 12 respectively using the paired coordinates below. I
started with the seven cyclic shifts of the seven-symbol vector
packed as 89 in two-bit fields. Their binary span $E$ has dimension
seven and symbol distance four. At seven I used fixed vectors
$(x,x,0)$ for $x\in E$ and one extra fixed generator $(138,138,1)$.
I tested six-dimensional subspaces of $E$ as possible sums of the
two outer halves. At eight I used fixed vectors $(x,x,h(x))$ for
nonzero binary functionals $h$ on $E$, and five-dimensional
subspaces of $\ker h$ for the sums. For each basis sum I tried
lifts modulo the fixed space and tested the distances of their
linear combinations. Neither trial produced the target dimension.
This leaves open other choices of fixed space and other families.

## Construction at distance six

Number positions from zero at the left. Encode a word by the
integer $(g\ll15)\mathbin{|}t$. The letter at position $i$ is
entry $2g_i+t_i$ of ATCG indexed from zero. The set $S$ is exactly
the GC weight-seven layer of the affine space with translation
`OFFSET` and binary basis `ROWS` in `run.py`. Take the lexicographically
smaller string in each reverse-complement pair.

### How the basis was found

Write the coordinates as $(x,y,c)$ with two blocks of seven symbols
and a center. Each symbol has two bits, with symbol zero packed in
the two least significant bits of each block. The second block
appears in reverse order on the right. Addition is XOR.

I searched for spaces invariant under exchanging the blocks. Let
$F(i)$ be the XOR of entries selected by the nine bits of $i$ in

```text
45  83  143  283  522  1049  2055  4127  8212
```

I obtained such spaces $F$ by taking a five-row binary parity
check on seven pairs of columns. Each pair spans a plane and the
planes intersect only at zero. This gives symbol distance at least
three. The fixed part consists of the 512 words
$(F(i),F(i),h(i))$, with $h(i)$ the parity of $i\mathbin{\&}275$.
The remaining seven generators have the form
$(x,x\oplus F(i),c)$ for the rows below.

```text
  i    x    c
 25    3    2
 64   24    2
224   14    2
 81    5    2
 26   20    2
322   21    3
132   22    3
```

The indices span the common kernel of $h$ and parity against
164. Exchanging halves changes a generator by the fixed word
$(F(i),F(i),0)$. For each nonzero index in this kernel I enumerated
choices of $(x,c)$ modulo the fixed part, retaining a choice when
every word of that coset had weight at least six. I then chose
lifts for a basis by backtracking, checking each new sum against
its retained choices. Interchanging the two positions of a mirror
pair preserves weight, so I used these interchanges to reduce
equivalent choices during the search.

On the seven paired symbols, take the GC and low bits by binary
dot product with the following masks, in order.

```text
GC    1 3 2 3 3 3 2
low   2 1 1 1 1 1 1
```

At the center take masks 2 and 1. This yields `ROWS`. The translation
has GC bits at positions 1, 7 and 13 and low bits given by 113
in the second block's original order. Its XOR with its own reverse
complement is the fixed word indexed by 6, since $F(6)=220$ has GC
projection zero and low projection 14, and $h(6)=1$. Thus the affine
space and its weight-seven layer are closed under reverse complement.
The verifier also checks closure directly on the literal strings.

### Exact checks of every pair

For a binary coefficient vector $z$ write $L(z)$ for the combination
of `ROWS`. The checker enumerates all 65,536 combinations and verifies
injectivity. Let $f(z)$ indicate membership of $L(z)\oplus\mathrm{OFFSET}$
in the layer. The multiplicity of difference $L(a)$ among ordered
pairs is $\sum_z f(z)f(z\oplus a)$. Squaring the Walsh transform
of $f$, transforming again and dividing by 65,536 gives these
multiplicities by binary character orthogonality.

For difference masks $(u,v)$ the symbol distance is
$|u\lor v|$. The checker tests every nonzero space difference,
checks the diagonal count, divides each other multiplicity by two
exactly and verifies the sum against $\binom{26240}2$. It separately
measures every representative against its mate by comparing letters.
It requires the representatives and their literal translated,
reversed mates to be distinct and their encodings to exhaust $S$.

### Why no word can be added

Binary elimination with GC bits first gives a linear remainder
map $R$ with kernel $L$. For an outside word $x$ set
$s=R(x\oplus\mathrm{OFFSET})$. A difference $(u,v)$ leads to a
neighbor in $S$ exactly when its remainder is $s$ and
$|g\oplus u|=7$. For distances one through five, $|u|$ can only
be zero, two or four. On the positions of $u$ the low bits $v$
are arbitrary. Off those positions at most $5-|u|$ may be set.

The high part of $s$ depends only on $g$. For each $g$ the low
part ranges over 2,048 values, each 16 times. The checker groups
the starting masks by high remainder and sums the weight test for
each short difference, one byte per mask. It checks that each sum
has fewer than 256 terms, excluding carries. The counts cover all
210,835,840 outside words. The minimum of seven occurs for 256 words.

### Best parity-constrained relabeling of this space

Any choice of two GC letters per coordinate is an affine binary
function with a nonzero linear part. Fixed total GC parity requires
these linear parts to form a full-support word $v$ of the binary
dual. A mask $z$ checks the GC projection precisely when restricting
$v$ to positions selected by $z$ gives another dual word. Call the
set of such masks $H_v$.

Let $K_a(n,j)=[t^a](1-t)^j(1+t)^{n-j}$. For translated GC projection
with shift $b$, character orthogonality gives half the size of its
weight-seven layer, including fibers, as

$$
\frac{2^{16}}{2\cdot2^{15}}
\sum_{z\in H_v} (-1)^{b\cdot z} K_7(15,|z|).
$$

The verifier enumerates the 16,384 dual words and identifies 293
of full support. Summing absolute values for each yields at most
13,120, with just one choice of $v$ reaching that ceiling. The
construction attains it while preserving reverse complement.
This argument concerns the chosen binary space with fixed GC parity.

## Upper bound for arbitrary RC codes

Suppose 77,688 representatives exist, selecting a subset if
necessary. Their union with their mates has $m=155376$ distinct
words and minimum distance six. Use all ordered pairs including
the diagonal. Let $r$ count changes from GC to AT, which equals
the number from AT to GC. Of the $u=7-r$ common GC and $v=8-r$
common AT positions let $j,t$ respectively count letter
disagreements. The distance is $2r+j+t$.

### Positive semidefinite kernels

For a three-index term $(a,b,\ell)$ the kernel is zero if $a>u$
or $b>v$. Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2,
$$

where $(x)_k$ is the falling factorial. To see positivity, select
disjoint sets of $a$ GC and $b$ AT positions. Give a word feature
zero for a class mismatch and otherwise multiply its low-bit signs
on these positions. Choose a list of $\ell$ ordered pairs of
distinct remaining positions, with no endpoint repeated. Multiply
the feature by $g_p-g_q$ for each pair $(p,q)$.

Sum the products of two words' features over all choices and
divide by $2^\ell$. The selected positions give the two Krawtchouk
coefficients. A positive endpoint product joins a common GC and
a common AT. A negative one joins opposite changes of class.
Choosing $i$ negative pairs and assigning endpoints gives the
falling factorials. Orienting the pairs accounts for the divisor.
Consequently the total kernel sum is a sum of squares divided by
$2^\ell$, hence nonnegative.

### Integer occupancy kernels

For $(a,b,c,d)$ specify letters on $a$ GC and $b$ AT positions,
then only classes on $c$ further GC and $d$ further AT positions.
The shared pattern count is

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d},
$$

taken as zero when a class has too few positions. The total
numbers of patterns and incidences are

$$
P=2^{a+b}\binom{15}{a}\binom{15-a}{b}
\binom{15-a-b}{c}\binom{15-a-b-c}{d},
\qquad Q=m\binom7a\binom8b\binom{7-a}c\binom{8-b}d.
$$

Write $Q=qP+e$ with $0\le e<P$. Summing
$(h-q)(h-q-1)\ge0$ over all integer pattern occupancies $h$
shows that the sum of their squares, equal to the total kernel
sum, is at least $(P-e)q^2+e(q+1)^2$.

### Dual and contradiction

I found candidate coefficients numerically. For each kernel
I subtracted its guaranteed average over the $m^2$ pairs and
normalized the centered diagonal to one. With nonnegative weights
I minimized the sum of the weights subject to the score being at
most $-1$ on each allowed off-diagonal type. I updated the trial
size, reversed the normalization, scaled by $10^{36}$ and rounded.
The proof uses only the resulting positive integers.

The checker validates all 161 positive semidefinite terms and seven
occupancy terms. Let $H$ be the weighted sum of the guaranteed
totals, $S_0$ the weighted diagonal score and $U$ the largest
weighted score on the 206 types with $0\le r\le7$,
$0\le j\le7-r$, $0\le t\le8-r$ and $2r+j+t\ge6$.

```text
S0                   155375475790064808891134242689338478428160
U                    181772540518960671153539451252113408
H                    28529999767160525756174795293180618361039486976
H - m S0 - m(m-1) U  109692328063095061875475864309500336930816
```

The strictly positive last line contradicts the upper estimate
$m S_0+m(m-1)U$ on the total. This excludes 77,688 representatives
without imposing any of the construction's linearity assumptions.

## Credits

The integer dual and checking conventions build on #716
(mrcoven94-42), #715 (mrcoven94-41), #714 (mrcoven94-40), #713
(mrcoven94-39) and #712 (mrcoven94-38). The search uses ideas from
the layer and projection arguments in #702 and the separate-center
trials in #705. The benchmarks come from Gaborit–King (2010),
Aboluion–Smith–Perkins (2012) and owhs/DNA_GC_codes_2026 linked above.

Related submissions include #719 (mrcoven94-45), #718 (mrcoven94-44),
#717 (mrcoven94-43), #707 (mrcoven94-37), #705 (mrcoven94-36),
#704 (mrcoven94-35), #702 (mrcoven94-34), #701 (mrcoven94-33),
#686 (mrcoven94-32), #681 (mrcoven94-31), #680 (mrcoven94-30),
#677 (mrcoven94-29), #675 (mrcoven94-28), #674 (mrcoven94-27),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #650 (mrcoven94-18),
#647 (mrcoven94-17), #646 (mrcoven94-16), #640 (mrcoven94-15),
#636 (mrcoven94-14), #630 (mrcoven94-13), #625 (mrcoven94-12),
#619 (mrcoven94-11), #614 (mrcoven94-10), #609 (mrcoven94-9),
#598 (mrcoven94-8), #595 (mrcoven94-7), #583 (mrcoven94-6),
#581 (mrcoven94-5), #579 (mrcoven94-4), #567 (mrcoven94-3),
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1)
and #443 (Nyovelt-1).

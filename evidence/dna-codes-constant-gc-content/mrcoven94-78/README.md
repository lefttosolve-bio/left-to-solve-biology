# 270 ordinary constant-GC words of length 18 and distance 12

$$
\boxed{270\le A_4^{\mathrm{GC}}(18,12,9)\le598}
$$

This claims one cell in the first table. Every word has nine C or G
letters. The minimum Hamming distance is twelve. No reverse-complement
condition is imposed. The exact maximum remains open.

| Comparison | Ordinary benchmark | Words added | Gain |
| --- | ---: | ---: | ---: |
| Gaborit–King, first table, credited to SAMP | 180 | 90 | 50.00% |
| Twice Aboluion–Smith–Perkins, Table 8 | 98 | 172 | 175.51% |
| Twice The Art of DNA Strings, Table XIII | 98 | 172 | 175.51% |
| Twice [#583](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583) | 144 | 126 | 87.50% |
| Earlier trial in [#746](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/746) | 256 | 14 | 5.47% |

The construction replaces 16 words of the earlier trial with 30.
The exchanges share the words they displace. For the upper bound,
integer occupancies alone with the displayed multipliers fall short
at 599. A correction using parity at one, two and three positions
makes the contradiction strict by 66,453,972,032.

## Reproduction

Run `python -I run.py > result.txt` under Python 3.12. The first JSON
line gives the parameters, all 270 literal strings in `words`, the
unordered pair histogram indexed by distance and the upper proof
totals. The last line matches `claim.json` byte for byte. Verification
uses only standard-library integers. It requires no input or search.

The prescribed offline one-CPU command in `lts-biology-run:ba0c7bb96b07`
with only `run.py` mounted read-only took 1.318 seconds including startup.
It printed 6,069 bytes. A repeat under the same restrictions using
Python 3.12.16 and `resource.getrusage` measured 11,500 KiB peak process
RSS. Both outputs matched the local run. Both `-O` and `-OO` exited 1
with empty stdout.

The verifier checks distinctness, alphabet, length and GC count on
the final strings. It compares the 18 letters for every unordered pair.

| Distance | 12 | 14 | 16 | 18 | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pairs | 21,009 | 2,628 | 12,618 | 60 | 36,315 |

A separate audit packed each letter into a four-bit field with a
single set bit and recovered the histogram by counting shared bits.
It recomputed the scores by polynomial multiplication and recursion
on the first contrast, and verified the column minimum by dynamic
programming over the sum and the number of odd entries.

## A star and a cycle of exchanges

Use two 18-bit masks $(g,t)$ with bit zero first. XOR $g$ with
511, then read the two bits per position as a digit $2g_i+t_i$ in
zero-based ATCG order. This fixed offset applies to all words below.

For each even-weight nine-bit integer $i$, start with $(513i,H(i))$.
The first mask repeats $i$ twice, so the offset gives one GC position
in each pair. For $H(i)$ take the XOR of the following rows from
#746 selected by the bits of $i$, least significant first.

```text
40102 76557 149075 58162 87148 145561 201620 173409 116938
```

These 256 mask pairs before translation form a binary linear space
$P$. A new word conflicts with an old word if their distance is
below twelve. I searched translates of $P$ for candidates with two
conflicts. Adding the same element of $P$ to a candidate and to the
old list permutes its conflict set. For example, a representative
$(255\cdot512,145407)$ conflicts at indices 46 and 209. Adding the
parent indexed by 46 shifts those conflicts to 0 and 255. Weight
nine must be checked after each shift.

I used representatives $(512y,x)$ for all even-weight nine-bit $y$
and all 18-bit $x$. This covers candidates whose first nine high bits
before the offset have even parity and whose total high parity is
even. There were 18 representatives with exactly two conflicts.
Translating them and retaining weight nine gave 1,260 candidates
on 315 distinct pairs of displaced indices. I searched compatible
groups, scoring the number inserted less the number of distinct
indices displaced.

The fifteen records in `EXCHANGE` each give an edge $(i,j)$ and
two replacements $(a,b),(c,e)$. The verifier checks each replacement
against all 256 originals and requires exactly the declared conflicts.
The selected edges have two disjoint components.

* The star joins 0 to the nine masks $511-2^j$ for $0\le j<9$.
  It replaces ten words with eighteen.
* The cycle runs through 105, 150, 329, 178, 77, 402 and back to
  105. It replaces six words with twelve.

The final comparison includes all pairs across these components.
The search is only a way to find the list.

### Check for small improvements

In a separate C++ search I checked for insertions after removing
at most two of the 270 words. This calculation is outside the
certificate and neither endpoint depends on it.

To cover both parities of the first half, take representatives
$((512y)\mathbin{\mathrm{xor}}(513s),x)$ with $s=0,1$, $y$ even
in Hamming weight and $x$ arbitrary as above. Adding a unique member
of $P$ reduces the first high block to the integer 0 or 1 according
to its parity. Total high parity before the offset must be even, so
these representatives cover all candidates. The weight filter on
their translates counts $\binom{18}9 2^{18}=12,745,441,280$ words.

Stop examining a representative at 19 conflicts with the parent.
Every translate then has at least three conflicts after the 16
removals. Otherwise translate the conflict indices by XOR, drop
removed indices and compare against the 30 insertions. Excluding the
list itself, I found zero words with zero or one conflict. Exactly
45 words had two conflicts, distributed over 39 pairs of indices.
There were 33 pairs with one replacement and six with two. Thus no
deletion of at most two words can increase the size by reinsertion.

## Upper certificate for an arbitrary ordinary code

If there are at least 599 words, keep $m=599$ of them. All kernel
totals use ordered pairs including the diagonal. For a pair let $r$
count changes from GC to AT, hence also from AT to GC. Each class
has $u=9-r$ positions common to both words. Write $j,t$ for the
numbers of mismatches on common GC and common AT positions. The
distance is $2r+j+t$.

### Association-scheme score

With $(z)_i$ the falling factorial and
$K_a(u,j)=[x^a](1-x)^j(1+x)^{u-j}$, use the kernels

$$
P_{ab\ell}=K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
 (u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Use zero when $u<\max(a,b)$. These kernels are positive semidefinite.
Choose disjoint sets of $a$ GC positions and $b$ AT positions. On a
word meeting the classes multiply the low-bit signs $(-1)^{t_i}$
there, and use zero on all other words. Multiply by $\ell$ contrasts
$g_p-g_q$ of the actual GC bits on a list of ordered pairs of unused
positions with all endpoints distinct.

Sum these feature outer products and divide by $2^\ell$. The two sign
choices summed over subsets give the $K$ factors. A contrast product
on two words is positive on a common GC paired with a common AT,
negative on opposite changes and zero otherwise. The factorials
assign distinct endpoints after choosing the negative terms. The
division removes the two orientations per pair. In particular every
total is a normalized sum of squares.

The occupancy kernels count shared specifications of exact letters
at $a$ GC and $b$ AT positions and classes alone at $p$ more GC and
$q$ more AT positions, all disjoint.

$$
Q_{abpq}=\binom{u-j}a\binom{u-t}b\binom{u-a}p\binom{u-b}q.
$$

Impossible choices contribute zero. The bin count $L$ and hit count
$H$ for this orientation are

$$
L=\binom{18}a\binom{18-a}b\binom{18-a-b}p\binom{18-a-b-p}q2^{a+b},
\qquad H=m\binom9a\binom9b\binom{9-a}p\binom{9-b}q.
$$

The total of $Q$ is the sum of squared bin sizes. For $H=kL+e$,
$0\le e<L$, this is at least $(L-e)k^2+e(k+1)^2$ by balancing.

The score adds the two orientations $j,t$ and $t,j$ of every
kernel, even for symmetric indices. The dictionaries `PSD` and
`OCC` in the verifier give the positive integer multipliers. The
occupancy floor is 10,210,275,241,205,760. The diagonal is
6,691,640,014,080 and the maximum over the 190 allowed off-diagonal
triples is 17,318,810,880. Thus the score total is at most

$$
m\big(6691640014080+(m-1)17318810880\big)
=10211925063271680.
$$

### Parity correction for the sign features

A pattern specifies the GC or AT class at each selected position.
Call it odd if an odd number of rows realize it. A sum of signs on
an odd pattern has square at least one. Denote the multipliers of
$P_{100},P_{101},P_{110},P_{201},P_{210},P_{300}$ by $A,B,C,D,E,F$
respectively, with digits denoting separate indices.

Allocate the contributions of odd triples to their constituent pairs.
A homogeneous triple contributes at least $F$, split equally among
its pairs. A mixed triple contributes at least $E$. Give $2E/5$ to
its same-class pair and $3E/10$ to each other pair. These allocations
use each triple only once.

For an odd same-class pair, let $k$ count remaining positions where
the extension in that class is odd. Each hit has seven such positions,
so $k$ is odd. At each of the other $16-k$ positions the extension in
the opposite class is odd. For $P_{201}$ let $b_i$ be the signed sum
on the same-class extension at $i$, using the signs of the pair.
The one-contrast contribution is $\sum_{i<j}(b_i-b_j)^2$, at least
$k(16-k)$ by opposite parities. The pair therefore accounts for at
least

$$
S=\min_{k=1,3,\ldots,15}
\left(Dk(16-k)+(16-k)2E/5+kF/3\right)=3237367392.
$$

For an odd mixed pair, the two orientations of $P_{110}$ contribute
at least $2C$. Each of 16 remaining positions gives one odd mixed
extension. The bound here is $T=2C+16(3E/10)=12933064704$.

Split each pair bound equally between its endpoints. From each
mixed endpoint reserve $R=733308464$ for later. At a column take
the unique odd class and let $s$ be its low-bit sign sum. For the
other 17 positions let $b_i$ be the sum of these same signs restricted
to rows where position $i$ is also in that class. Thus $\sum b_i=8s$.
The number $h$ of odd $b_i$ is even. There are $h$ odd same-class
pair incidences and $17-h$ odd mixed incidences at this endpoint.
Discard any unreserved amounts on the even class. The sign terms
and allocated amounts give at least

$$
A s^2+B\left(17\sum b_i^2-64s^2\right)
+hS/2+(17-h)(T/2-R)\ \ge\ 83397262032.
$$

To verify the last inequality negate all signs if needed. For odd
$s\ge9$ the first term alone suffices. For $s=1,3,5,7$ and each
even $h$, minimize the sum of squares. If two entries differ by
more than two, transferring two units from the larger to the smaller
preserves parity and decreases the sum of squares. Therefore three
consecutive integers suffice. The verifier tries every possible
bottom value, from $\lfloor8s/17\rfloor-2$ to $\lfloor8s/17\rfloor$,
and solves for the three multiplicities.

### Pure class contrasts and the reserved amounts

Write $z_i$ for the GC count in column $i$, $z_{ij}$ for the joint
GC count, and $p$ for the number of odd $z_i$. Since $\sum z_i=9m$,
$p$ is odd. There are $w=p(18-p)$ column pairs of different parity.
For each such pair the two mixed counts $z_i-z_{ij}$ and
$z_j-z_{ij}$ have opposite parity, giving at least $2wR$ reserved
over their endpoints.

Define the symmetric off-diagonal array

$$
b_{ij}=z_{ij}-(z_i+z_j)/2+9m/34.
$$

Every row sums to zero since $\sum_{j\ne i}z_{ij}=8z_i$.
The sum of $P_{002}$ over codeword pairs for one orientation is

$$
\frac14\sum_{i,j,k,l\ \mathrm{distinct}}
(b_{ik}-b_{il}-b_{jk}+b_{jl})^2
=544\sum_{i<j}b_{ij}^2.
$$

Indeed the subtracted row and column terms cancel in each contrast.
In the expansion the square coefficient is $2\cdot16\cdot15$,
the coefficient of each unordered product of adjacent edges is
$-4\cdot15$, and that of disjoint edges is 8. By zero row sums
the adjacent products sum to minus the sum of squares. Since all
edges sum to zero, the disjoint products sum to half the sum of
squares. This gives $480+60+4=544$.

As $9m\equiv19\pmod{34}$, the absolute residual is at least $15/34$
on equal parities and $2/34$ otherwise. Both orientations contribute.
Minimizing the following over all nine odd $p$ gives a lower bound
on the PSD total.

$$
18\cdot83397262032+2wR+
2\cdot6589275\cdot544\,
\frac{(153-w)15^2+w\cdot2^2}{34^2}
\ \ge\ 1716276037952.
$$

Adding this to the occupancy floor exceeds the cap by 66,453,972,032.
This excludes 599 words and every larger size.

## Choice among the six distances

I ranked the improvements I could certify by gain over the largest
published benchmark in each row and required a strict improvement
over twice the corresponding open RC claim. The last column gives
the size needed to exceed the selected 50% gain and the open
comparison. Only distance twelve enters the interval.

| Distance | First table | Twice ASP | Twice survey | Twice open RC | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 5,601,024 | 1,399,248 | 1,399,248 | 4,292,096 (#646) | 8,401,537 |
| 6 | 1,400,704 | 1,399,248 | 1,477,544 | 1,562,880 (#675) | 2,216,317 |
| 7 | 97,520 | 87,264 | 87,264 | 114,276 (#672) | 146,281 |
| 8 | 87,516 | 21,816 | 87,264 | 51,480 (#598) | 131,275 |
| 9 | 5,508 | 5,382 | 5,382 | 6,400 (#704) | 8,263 |
| 12 | 180 | 98 | 98 | 144 (#583) | 271 |

An RC code and its reverse complements are disjoint because the
crossed distance condition includes each word with itself. Their union
preserves minimum distance and weight. Where the published number
allows other weights I used it as a conservative benchmark.

I read row 18 of the first [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
It credits [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005)
at distances seven, nine and twelve. For [Aboluion, Smith and Perkins
(ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with the second King table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties, 33 increases, no decreases and no missing cells.
At length 18 the increases end at distance nine.
In [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10),
Table XI classifies bounds without numerical ordinary entries. Tables
XII and XIII report GC with RC. I doubled their figures as printed,
including 738,772 at distance six.

I checked sizes, uniqueness, alphabet, lengths and GC weights of all
36,696 strings in the 39 entries of
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Lengths range from seven through sixteen. On December 14, 2026 I
checked the changed paths of all 677 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #763 and reviewed the 85 matching submission READMEs.
The credits below plus #60, #98, #302, #371, #396, #455 and #480
account for the matches. None claims any of these six ordinary
cells. The earlier 256-word trials are acknowledged above.

### What the comparison rules out

I extended the linear-code screen of #760. Consider a single
quaternary linear code of minimum distance at least the target,
followed by arbitrary independent permutations of the letters in
each position and restriction to GC weight nine. The ceilings below
hold for this family. They do not bound general nonlinear searches.
I also repeated the constant-parity projection search on the #704
parent at distance nine. Its 23,268 form assignments and 409,920
offset classes peaked at 6,400 words.

| Distance | Maximum field dimension used | Upper limit for this family |
| ---: | ---: | ---: |
| 5 | 12 | 7,614,464 |
| 6 | 11 | 2,123,264 |
| 7 | 9 | 141,856 |
| 8 | 9 | 130,592 |
| 9 | 7 | 8,192 |

The dimension limits use Grassl's length-18 quaternary entries at
dimensions [13](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=13),
[12](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=12),
[10](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=10)
and [8](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=8).
Smaller dimensions meet the limits by size alone. None of these
references is needed for either reported endpoint.

Write $k$ for the maximum dimension in a row. Every two-letter
subset is an affine binary line, so after scaling the field columns
the GC bits are the high bits up to an offset. Before translation let
$H$ be the binary high projection and $U=H^\perp$ of dimension $r$.
The low-only subcode has binary dimension $2k-18+r$ and lies inside
$H$ upon field multiplication. Each vector of $U$ is a field parity
check on the scaled code, since the high bit of its dot product
vanishes even after multiplying the code by any scalar.

For distances five, six, eight and nine the low-only dimension is at
most 10, 9, 6 and 3 respectively. For five use disjoint radius-two
balls. For nine use binary Griesmer since $9+5+3+2=19$. For six
and eight the first excluded dimensions 10 and 7 would meet
Griesmer exactly. Deleting the support of a minimum word leaves
dimension one less and distance at least half rounded up by comparing
each lift with its sum with that word. The residual parameters would
be $(12,9,3)$ and $(10,6,4)$. Puncture once in the latter case.
Disjoint radius-one balls are impossible in both. Likewise distance
seven excludes dimension eight by the residual $(11,7,4)$ followed
by puncturing. If $U$ contains all ones the low-only code is even,
so distance seven then uses the dimension bound for eight.

For a nonempty slice choose an offset $s$ of weight nine inside it.
Character orthogonality gives the size

$$
4^k\frac{48620}{2^{18}}
\sum_{v\in U}(-1)^{v\cdot s}
\frac{[z^{|v|}](1-z^2)^9}{\binom{18}{|v|}}.
$$

Indeed the high projection is uniform on $s+H$, and the average
character on weight-nine masks can be taken by fixing such a mask
and varying the support of the character. Complementing $v$ leaves
its summand unchanged. At weights zero and eighteen the term is one.
At weight two it is $-(-1)^{v\cdot s}/17$. Other than these weights
and their complements the magnitude is at most $1/85$, dropping to
at most $1/221$ when weights four and fourteen are excluded as well.

Put $p=2$ if all ones belongs to $U$ and $p=1$ otherwise. The
weight-two vectors in the span of $U$ and all ones form disjoint
complete graphs by addition. In a component on $b$ vertices, splitting
by the bits of $s$ shows the signed sum of edge numerators is at
most $\lfloor b/2\rfloor\le b-1$. Let $h$ be the combined edge
rank. It is at most $r+1-p$, since at most eight independent edges
cannot cover 18 positions and so cannot span all ones. Each edge
has $p$ representatives counting complements in $U$. The character
sum is therefore at most

$$
p+ph/17+(2^r-p-ph)/85.
$$

At distances five and six use $r\le4,5$ respectively. At seven
and eight with $p=1$ use $r\le7,6$. For $p=2$ both have $r\le6$.
The following refinements handle the remaining cases.

* At distance seven with $p=2$, three independent edges would form
  a forest on $3+c$ positions in $c$ nonempty components. Their
  field checks force equal letters along each edge. Shortening on
  this forest leaves length $15-c$ and dimension at least $9-c$.
  Quaternary Griesmer at distance seven requires length at least
  $7+2+(9-c-2)=16-c$. Thus $h\le2$.
* At distances eight and nine with $p=2$, a weight-two check is
  impossible. Shortening on its two equal coordinates would contradict
  Grassl at length 16 and dimension
  [8](https://www.codetables.de/BKLC/BKLC.php?q=4&n=16&k=8)
  or [6](https://www.codetables.de/BKLC/BKLC.php?q=4&n=16&k=6)
  respectively.
* At distance eight the only remaining case needing refinement is
  $p=2,r=6$. In the five-dimensional quotient by all ones at least
  three nonzero classes lack a weight-four representative. Otherwise
  a hyperplane avoids the at most two exceptions, by taking a linear
  form equal to one on each exception. The weight-four representatives
  on that hyperplane together with zero are closed under addition,
  since a sum has weight at most eight and cannot have weight fourteen.
  This would give a binary space of dimension four whose nonzero
  weights sum to 60, impossible since each active position contributes
  eight. The size is at most $97240(1+28/85+3/221)=130592$.
* At distance nine with $p=1$ at most half of $4^7$ words have odd
  parity. With $p=2$ there are at most 63 nonzero complement classes.
  Two distinct weight-four checks meeting in a position would have
  union size $b\le7$. Their independent field checks allow shortening
  on this union with dimension at least $7-b+2=9-b$. Quaternary
  Griesmer requires length at least $9+3+(9-b-2)=19-b$, exceeding
  $18-b$. Hence at most four classes have weight-four representatives,
  giving at most $(48620/8)(1+4/85+59/221)=7986$ words.

## Credits

The starting rows are from #746. The affine-plane trial of #751,
the exchanges of #753, and the integer dual methods in #583, #659,
#746, #751 and #760 informed this search. The exchange list, final
pair checks and odd-size correction above concern only the ordinary
distance-twelve entry.

#764 (mrcoven94-77), #763 (mrcoven94-76), #762 (mrcoven94-75), #760 (mrcoven94-74, ordinary $A_4^{\mathrm{GC}}(18,4,9)$),
#759 (mrcoven94-73, ordinary $A_4^{\mathrm{GC}}(19,14,9)$),
#758 (mrcoven94-72),
#756 (mrcoven94-71), #754 (mrcoven94-70), #753 (mrcoven94-69),
#751 (mrcoven94-68, ordinary $A_4^{\mathrm{GC}}(18,13,9)$),
#750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65),
#746 (mrcoven94-64, ordinary $A_4^{\mathrm{GC}}(18,11,9)$),
#745 (mrcoven94-63, RC at $(12,3,6)$),
#744 (mrcoven94-62), #742 (mrcoven94-61), #741 (mrcoven94-60),
#740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
#734 (mrcoven94-56), #733 (mrcoven94-55), #732 (mrcoven94-54),
#731 (mrcoven94-53), #729 (mrcoven94-52), #728 (mrcoven94-51),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45),
#718 (mrcoven94-44), #717 (mrcoven94-43), #716 (mrcoven94-42),
#715 (mrcoven94-41), #714 (mrcoven94-40), #713 (mrcoven94-39),
#712 (mrcoven94-38), #707 (mrcoven94-37), #705 (mrcoven94-36),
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
#552 (marko-vasic-1), #475 (mrcoven94-2), #443 (Nyovelt-1),
#421 (mrcoven94-1).

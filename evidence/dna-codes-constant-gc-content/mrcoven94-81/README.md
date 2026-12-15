# 55,680 ordinary constant-GC words at (17, 7, 8)

$$
\boxed{55{,}680 \le A_4^{\mathrm{GC}}(17,7,8) \le 451{,}158}
$$

This submission claims one cell of the first table. Each word has
length 17 and exactly eight C or G letters. The minimum Hamming
distance is seven. There is no reverse-complement requirement.
The exact maximum remains open.

| Comparison | Size | Added words | Increase |
| --- | ---: | ---: | ---: |
| Gaborit–King, ordinary GC | 48,620 | 7,060 | 14.52% |
| Twice the 25,880 representatives of [#662](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/662) | 51,760 | 3,920 | 7.57% |
| Twice Aboluion–Smith–Perkins | 25,728 | 29,952 | 116.42% |

The key change from #662 is a new column scaling of the same cyclic
code. Five independent parity checks on GC positions leave 870 eligible
masks with 64 lifts each. The size is the largest possible for this
parent under independent letter permutations at the 17 positions.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The program takes
no input. It uses only the standard library and exact integer arithmetic.
The first JSON line contains the parameters, the entire ASCII word list
in 17 compressed columns, the pair histogram and the upper certificate
totals. The second line equals `claim.json` byte for byte.

```json
{"interval": ["55680", "451158"]}
```

This reader prints every word using the output alone.

```python
import base64
import json
import zlib

with open("result.txt") as stream:
    data, claim = map(json.loads, stream)
assert (data["table"], data["n"], data["d"], data["w"]) == ("GC", 17, 7, 8)
cols = [zlib.decompress(base64.b64decode(s, validate=True))
        for s in data["words"]]
assert len(cols) == 17 and all(len(c) == 55680 for c in cols)
for row in zip(*cols, strict=True):
    print(bytes(row).decode("ascii"))
```

The prescribed offline command in `lts-biology-run:ba0c7bb96b07` with
one CPU and only `run.py` mounted read-only took 9.14 seconds including
startup and printed 76,808 bytes. An instrumented repeat under the
same limits on Python 3.12.16 measured 36,228 KiB peak process RSS
using `resource.getrusage`. A final run took 9.98 seconds and its instrumented repeat used
36,224 KiB. The outputs matched the local output.
Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Use digits 0, 1, 2, 3 for $0,1,u,u+1$ over the field with $u^2=u+1$.
Addition is XOR. Digit $2g_i+t_i$ gives letter number $2g_i+t_i$ in
zero-based ATCG order. Bit zero of a mask gives the first letter.
The high mask $g$ records GC positions.

Take nine rows by starting the generator below at positions zero
through eight in a row of 17 zeros. Multiply every column by its
scale digit using field multiplication. Take all linear combinations
over the field. No translation is needed.

```text
generator  131121131
scale      12313332233313211
```

The program generates the span by adjoining each row and its
multiple by $u$ as binary generators. Every difference is a sum
of these rows. The minimum symbol weight among the nonempty sums
is seven, proving injectivity and separation. The symbol weight
is the population count of the bitwise OR of the two masks.

### How the scaling was found

In the unscaled orthogonal code I looked for a word of weight 16
with many smaller words obtained by zeroing some of its digits.
The eight shifts of `1330220331` generate that orthogonal code.
The verifier checks orthogonality against all nine rows and checks
the weights of all $4^8-1$ nonzero combinations. The word
`12313332233313210` has 30 such restrictions of weight eight.
Use its nonzero entries as column multipliers and put 1 at the
last position. Each restriction then requires even high-bit parity
on its support, because the corresponding sum of scaled digits
is zero.

The verifier finds 4,096 distinct high masks, all of even parity
on the first 16 positions. The projection therefore has binary
dimension 12. Exactly 870 masks have weight eight and every mask
has 64 lifts. All selected words end in A or T.

### Checking the printed list

The verifier decodes the compressed columns, compares the list to
the generated strings and checks each word's alphabet, length, GC
count and uniqueness. For word $i$ it compares all earlier words
in parallel. Each earlier word has one bit in a positional equality
mask. Adding the 17 mismatch masks uses three binary counter bits
per pair and a sticky overflow bit. A distance passes if the count
ever reached eight or the final three bits are all one. This checks
each of the 1,550,103,360 unordered pairs on the actual strings.

For a second count, let $f$ indicate the selected 18-bit messages.
With $H$ the unnormalized binary Walsh transform and the square
taken entrywise, orthogonality gives

$$
2^{-18} H((Hf)^2)(z)=\sum_x f(x)f(x\oplus z).
$$

The distance for message difference $z$ is the parent weight at
$z$. The verifier checks every division, counts ordered pairs by
distance, removes the diagonal and divides by two.

| Distance | Unordered pairs |
| ---: | ---: |
| 7 | 11,412,480 |
| 8 | 13,745,280 |
| 9 | 79,150,080 |
| 10 | 57,937,920 |
| 11 | 341,898,240 |
| 12 | 164,951,040 |
| 13 | 490,997,760 |
| 14 | 128,593,920 |
| 15 | 223,088,640 |
| 16 | 26,424,000 |
| 17 | 11,904,000 |

A separate audit decoded stdout with the first letter at the most
significant bit and used A and C for the low-bit ones. It checked
that each of the 870 low-mask sets was a translate of the same
64-element binary space and recovered every histogram entry by
summing distances over those translates.

## Maximum for this cyclic parent

Each choice of two GC letters is a binary affine function of the
two digit bits. Its linear part is the high bit after multiplication
by some nonzero field element. Thus independent letter permutations
give exactly the GC projections obtained by scaling and then
translating the high mask.

For a quaternary linear parent of dimension $k$ let $P$ be the
projected binary space, $s$ the binary offset, $U=P^\perp$ and

$$
K(j)=[z^8](1-z)^j(1+z)^{17-j}.
$$

The slice size is

$$
\frac{4^k}{2^{17}}\sum_{y\in U}(-1)^{s\cdot y}K(|y|).
$$

Indeed, expand membership in $P+s$ by averaging the binary
characters of $U$, sum over weight-eight masks and multiply by
the number $4^k/|P|$ of lifts per mask. Every $y\in U$ gives a
quaternary dual word with that support. The sum of scaled digits
over its support has high bit zero for every codeword. Applying
the same check to its multiple by $u$ forces the low bit to vanish too.

For this parent $k=9$ and all nonzero weights in $U$ are in
$\{8,10,12,14,16\}$. Its dimension is at most five. Otherwise
a six-dimensional subspace has a word of weight eight, since the
sum of the 63 nonzero weights is at most $17\cdot32$. Delete the
support of this word. The kernel consists of zero and that word.
Every remaining nonzero image has weight at least four, since
adding the deleted word lets us choose a lift with at most four
ones in those eight positions. This gives a binary length-nine
code of dimension five and distance at least four. Puncturing once
leaves 32 disjoint radius-one balls of size nine in only 256 points.

Two distinct words of weights at least 14 would sum to weight
at most six. A word of weight 16 and one of weight 12 would also
sum to weight at most six. For dimension $b$, the total weight
is at most $17\cdot2^{b-1}$ since every active position is one
half the time. The verifier enumerates weight counts satisfying
these restrictions, using eight as a lower estimate for the
weights eight and ten. They have equal absolute coefficient 70.
The largest absolute-sum bound is

$$
2(24{,}310+1{,}430+30\cdot70)=55{,}680.
$$

The printed list attains this bound. The upper certificate for
arbitrary codes below makes no assumption about their parent.

## Choice of cell and overlap check

I ranked constructions by percentage gain over the largest ordinary
or doubled RC benchmark in each row. An RC code doubles by adjoining
all its reverse complements. The condition including self-comparisons
keeps the halves disjoint and supplies every cross distance. The map
preserves distances and GC weight. I retained the reported benchmarks
even where the source allowed a choice of weight.

| Distance | First GK | Twice ASP | Twice survey RC | Twice open RC | Size to beat the selected gain |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 26,357,760 | 13,174,400 | 13,174,400 | 15,057,920 (#680) | 28,353,943 |
| 5 | 1,555,840 | 195,040 | 195,040 | 1,276,224 (#614) | 1,673,671 |
| 6 | 390,080 | 194,900 | 194,900 | 309,152 (#664) | 419,623 |
| 7 | 48,620 | 25,728 | 25,728 | 51,760 (#662) | 55,681 |
| 8 | 24,310 | 12,120 | 12,120 | 12,278 (#739) | 26,152 |
| 12 | 123 | 60 | 60 | None found | 133 |

The final column is one plus the floor of the row benchmark times
$55680/51760$. I checked the [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html),
which incorporates [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
All six first-table entries have the linear construction marker c.
For [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with King's RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It gives 137 ties and 33 increases with no missing entries. Of the
six rows only distance five changed, from 97,450 to 97,520.
In [The Art of DNA Strings by Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10),
Table XI classifies bounds by constraint. Tables XII and XIII give
the RC and GC counts doubled in the survey column.

I checked all 39 records in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/main/codes.json).
Their lengths range from seven to sixteen. On December 14, 2026
I checked changed paths across 681 [open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #767 and examined the 89 matching submission READMEs.
None claimed any of these six ordinary cells.

### Scope of the comparison

The following bounds concern the families screened here. Other
constructions could change the ranking. Only distance seven is claimed.

For a scaled quaternary linear parent, let $h$ be the dimension of
the binary kernel of projection. It has length 17 and at least the
parent distance, and $\dim U=17-2k+h$. The coefficients $K(j)$ for
$j=0$ through 8 are
$24310,1430,-1430,-286,286,110,-110,-70,70$. They are symmetric
about the middle because eight is even.

* At four, take any dimension-13 linear parent. Puncturing the
  binary kernel once and packing radius-one balls gives
  $17\cdot 2^h\le 2^{16}$. Thus $\dim U\le2$. Even allowing
  the all-ones vector gives at most $512(2\cdot24310+2\cdot1430)
  =26{,}357{,}760$.
* At five I used the [length-21 construction of #614](https://www.codetables.de/BKLC/BKLC.php?q=4&n=17&k=11)
  generated by the 15 shifts of `3130131`. Enumerating its 4,095
  nonzero dual words gave minimum weight 12. Shortening on four
  coordinates punctures the dual, leaving minimum weight at least
  eight. Here $k=11$ and radius-two packing gives $154\cdot2^h
  \le2^{17}$, so $\dim U\le4$.
* At six I used the [length-20 parent of #640](https://www.codetables.de/BKLC/BKLC.php?q=4&n=17&k=10).
  Its 16,383 nonzero dual words have minimum weight eight.
  Shortening on three coordinates leaves $k=10$ and dual minimum
  at least five. The kernel has $h\le8$. A nine-dimensional
  subcode would have minimum six by the binary Griesmer bound.
  Deleting a minimum support as above leaves dimension eight and
  distance at least three on 11 bits, violating
  $12\cdot2^8\le2^{11}$. Thus $\dim U\le5$. In one shortening
  I found disjoint dual words of weights six and eleven. After
  scaling by their sum the nonzero binary dual weights were
  6, 11 and 17. Offsetting by one bit in each part gives
  $8(48620+2\cdot110)=390{,}720$ words.

For five and six, if all ones belongs to $U$, the remaining nonzero
weights are between eight and nine, or between five and twelve,
respectively, by complementation. This gives bounds
$32(48620+14\cdot70)=1{,}587{,}200$ and
$8(48620+30\cdot110)=415{,}360$. If all ones is absent, at most
one weight is 15 or 16, since two such vectors sum to weight at
most four. Replacing the sum in the character bound by
$24310+1430+(2^{\dim U}-2)286$ for positive dimension gives
smaller bounds. Dimension zero uses just the 24,310 term.

* At eight I used the eight shifts of `1220330221` from
  [#739](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/739).
  Here $k=8$ and Griesmer gives $h\le6$, so $\dim U\le7$.
  I enumerated the 262,143 nonzero dual words, finding minimum
  weight seven and no two disjoint supports covering all positions.
  Thus if all ones belongs to $U$ it spans $U$, giving at most
  24,310. Otherwise at most one weight is 15 or 16. Supports of
  weight 13 or more have pairwise disjoint complements, since an
  intersection would give distance at most six. There are at most
  four words of weight 13. A word of weight 14 or more precludes
  a second such word. Thus $ (24310+5\cdot1430+122\cdot110)/2$
  suffices in this case.
* At twelve I used a cyclic 256-word parent. Work modulo
  $x^8+x^5+x^4+x^3+1$ over the binary field and identify each
  residue with its eight coefficient bits, constant term first.
  For messages $m$ of eight bits, use the two binary dot products
  with $x^i$ and $212x^i$ at position $i$, where 212 denotes the
  residue with that bit mask. I checked all 255 nonzero weights
  were at least twelve. The three possible class forms use
  multipliers 1, 212 and 213. If total parity varies, at most
  128 words survive. For constant parity the 17 chosen columns
  must XOR to zero. Multiplication by 212 cycles the choices
  and preserves the projected space, so fix the first choice to 1.
  I found 168,216 assignments, or 9,896 after cyclic rotation and
  renormalization. For each I enumerated the binary dependencies
  and took the Walsh transform of their $K$ values in basis order
  to test all offset signs. The maximum was 123.

For the Griesmer bounds above, iterating deletion of a minimum
support gives $n\ge\sum_{j=0}^{h-1}\lceil d/2^j\rceil$ since the
remaining dimension drops by one and the minimum distance is
at least half the previous one, rounded up.

## Exact upper bound

Suppose a code contains $m=451{,}159$ words, taking a subset if
necessary. All kernel totals sum over ordered pairs including the
diagonal. For a pair let $r$ count positions changing from GC to AT.
The same number change the other way. There are $u=8-r$ common GC
positions and $v=9-r$ common AT positions. Write $j,t$ for the
numbers of unequal letters on these respective sets. The distance
is $2r+j+t$. The verifier enumerates all 280 triples in the ranges
$0\le r\le8$, $0\le j\le u$, $0\le t\le v$ with distance at least seven.

### Positive semidefinite kernels

For the association scheme on this constant-weight space, define
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(s)_i$ denote a falling
factorial. For each triple $(a,b,\ell)$ use the kernel

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Set it to zero if $a>u$ or $b>v$. To see positivity, choose disjoint
sets of $a$ positions required to be GC and $b$ required to be AT.
Choose a list of $\ell$ ordered pairs of additional positions, with
all endpoints different. A word's feature is zero on a failed
requirement. Otherwise multiply the low-bit signs $(-1)^{t_k}$ on
the two selected sets and the contrasts $g_p-g_q$ on the pairs
$(p,q)$, using the word's bit planes.

Sum products of features of the two words over all choices. The
selected sets contribute the two polynomial coefficients, since
equal letters give sign product one and unequal letters give minus
one. Each nonzero contrast product comes from either a common GC
and a common AT endpoint (positive), or opposite directions of class
change (negative). Pick the $i$ negative pairs, then assign endpoints
without replacement. Each pair has two orientations. This gives
$2^\ell$ times the displayed kernel. The total of the kernel is
therefore a positive multiple of a sum of squares.

### Integer occupancies

For $(a,b,c,d)$ use disjoint position sets with exact letters at
$a$ GC and $b$ AT positions, plus class alone at $c$ GC and $d$ AT
positions. The common pattern count is

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d},
$$

again zero if $a>u$ or $b>v$. The number $P$ of possible patterns
and total number $L$ of word-pattern incidences are

$$
P=2^{a+b}\binom{17}{a}\binom{17-a}{b}\binom{17-a-b}{c}
   \binom{17-a-b-c}{d},
\qquad
L=m\binom8a\binom9b\binom{8-a}c\binom{9-b}d.
$$

Writing $L=qP+e$, $0\le e<P$, each integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. Sum over the patterns. The kernel total counts
the sum of squared occupancies, so it is at least
$(P-e)q^2+e(q+1)^2$.

### Contradiction

I used the positive multipliers of #662 at the odd size 451,159.
That PR tested 451,160 after doubling an RC code. The kernel and
occupancy arguments apply to ordinary codes at either size. The
verifier recomputes the occupancy quotients and remainders at the
odd size. In `DUAL` the key is $(a,b)$ and each row begins at
$\ell=0$. The 215 nonzero PSD coefficients and three occupancy
coefficients in `CELLS` are positive integers.

Let $S$ be the weighted diagonal score, $V$ the largest allowed
off-diagonal score and $H$ the sum of weighted occupancy guarantees.
The sum over ordered pairs must be at least $H$ and at most
$mS+m(m-1)V$. The verifier obtains the following integers.

```text
S               2912742044724077818212636108607608222274499277629455663104000
V               1394809987731559102598470085713826701867078339854336000
H               1598016261476880119550139905897982361793445590605286361329303552000
mS + m(m-1)V    1598014981310189607017075078979087724904446655894495392921878528000
gap             1280166690512533064826918894636888998934710790968407425024000
```

The positive gap rules out 451,159 words and hence every larger
size. I independently recovered these totals by multiplying the
sign polynomials, recursing on the first contrast pair and evaluating
the occupancy bound as $(2q+1)L-q(q+1)P$.

## Credits

The cyclic parent, parallel distance checks, Walsh audit and integer
multipliers build on #662 (mrcoven94-22). The column encoding follows
#763. The association-scheme explanation and verifier also draw on
[#764 (mrcoven94-77)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/764)
at $A_4^{\mathrm{GC}}(17,9,8)$ and #749. The 2010 and 2012 tables,
SAMP, the survey and owhs are credited above. Related submissions
include #765 (mrcoven94-78), #766 (mrcoven94-79), #767 (mrcoven94-80) and the following.

```text
#763 (mrcoven94-76), #762 (mrcoven94-75), #760 (mrcoven94-74), #759 (mrcoven94-73),
#758 (mrcoven94-72), #756 (mrcoven94-71),
#754 (mrcoven94-70, ordinary GC at (14, 10, 7)), #753 (mrcoven94-69),
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65),
#746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
#734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52), #728 (mrcoven94-51),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45),
#718 (mrcoven94-44),
#717 (mrcoven94-43), #716 (mrcoven94-42), #715 (mrcoven94-41),
#714 (mrcoven94-40), #713 (mrcoven94-39), #712 (mrcoven94-38),
#707 (mrcoven94-37), #705 (mrcoven94-36), #704 (mrcoven94-35),
#702 (mrcoven94-34), #701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #680 (mrcoven94-30), #677 (mrcoven94-29),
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
```

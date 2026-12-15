# 392,320 ordinary constant-GC words at (17, 6, 8)

$$
\boxed{392{,}320\le A_4^{\mathrm{GC}}(17,6,8)\le1{,}893{,}799}
$$

This claims one cell of the first table. Every word has length 17,
exactly eight C or G letters and Hamming distance at least six from
every other word. There is no reverse-complement condition. The exact
maximum remains open.

| Comparison | Earlier size | Added words | Gain |
| --- | ---: | ---: | ---: |
| Gaborit–King, first table | 390,080 | 2,240 | 0.5742% |
| Distance-six trial reported in [#768](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/768) | 390,720 | 1,600 | 0.4095% |
| Twice [#664](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/664) | 309,152 | 83,168 | 26.90% |
| Twice Aboluion–Smith–Perkins or survey | 194,900 | 197,420 | 101.29% |

The search found three independent parity checks on the GC positions.
The six checks other than zero and all ones have weights eight or nine.
All six increase the count of eligible words. The verifier also proves
that this is the largest slice obtainable by shortening the specified
length-20 parent at three positions and permuting the alphabet separately
at each remaining position.

## Reproduction and explicit list

Run `python -I run.py > result.txt` under Python 3.12. No input files or
external packages are needed. The first JSON line contains the complete
list as 17 compressed ASCII columns, the distance counts, the projection
search summary and the upper certificate totals. The second line matches
`claim.json` byte for byte.

```json
{"interval": ["392320", "1893799"]}
```

To read the list from stdout alone, use the following decoder.

```python
import base64
import json
import zlib

with open("result.txt") as f:
    obj, claim = map(json.loads, f)
assert (obj["table"], obj["n"], obj["d"], obj["w"]) == ("GC", 17, 6, 8)
cols = [zlib.decompress(base64.b64decode(c, validate=True)) for c in obj["words"]]
assert len(cols) == 17 and all(len(c) == 392320 for c in cols)
for row in zip(*cols, strict=True):
    print(bytes(row).decode("ascii"))
```

The prescribed offline one-CPU Docker run in
`lts-biology-run:ba0c7bb96b07` took 4.92 seconds including startup
and printed 93,317 bytes. Only `run.py` was mounted, read-only.
An instrumented run under the same limits measured 44,132 KiB peak
process RSS with `resource.getrusage` in Python 3.12.16. Both runs
and a local run agreed byte for byte. A second offline run took
5.48 seconds. Its instrumented repeat used 44,128 KiB peak RSS. The verifier uses integer
arithmetic throughout. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Represent the field with four elements by digits $0,1,2,3$ for
$0,1,u,u+1$ with $u^2=u+1$. Addition is XOR. Map these digits to
A, T, C, G in order. A digit $2g_i+t_i$ has class bit $g_i$ and
low bit $t_i$. Position zero is the least significant bit of a mask.

Start with the [Edel–Bierbrauer code listed by Grassl](https://www.codetables.de/BKLC/BKLC.php?q=4&n=17&k=10).
The parity-check matrix `PARENT` in the verifier comes from transposing
the last seven columns of the systematic generator and adjoining an
identity matrix. Shorten at zero-based positions 1, 6 and 17. In the
remaining order multiply coordinates by `13132221231133111` in the
field. This divides the check columns by those same digits and gives
the following matrix $H$.

```text
22331103102100000
02030232100020000
22023330333002000
31203133230000100
10212332313000000
12330212031000010
10133300023000001
```

Take every word satisfying $Hx=0$ and $|g|=8$. Write $A(g)$ for the
XOR of the columns of $uH$ selected by $g$ and $B(t)$ for the XOR
of the columns of $H$ selected by $t$. The test is $A(g)=B(t)$.
There are 2,048 possible low syndromes, each with 64 preimages.
Exactly 6,130 weight-eight masks have a matching syndrome, giving
$6{,}130\cdot64=392{,}320$ words.

## Checking all words and pairs

The verifier decompresses its output columns and checks each resulting
string for length, alphabet and GC count. It recovers both masks from
the actual letters, checks the syndrome equation and requires the
34-bit keys $2^{17}g+t$ to increase strictly. This proves distinctness.
It also checks the weights of all $4^{10}-1$ nonzero words in the
linear code before slicing.

Let $f$ indicate the 6,130 selected masks. The unnormalized Walsh
transform $F$ gives the ordered multiplicities

$$
c(z)=\sum_g f(g)f(g\oplus z)
=2^{-17}F((Ff)^2)(z).
$$

This follows by expanding the square and using character orthogonality.
The verifier checks exact divisibility and the total. For any ordered
mask pair of difference $z$ and any of the 64 first low masks, the
second low mask is uniquely $t\oplus v$ for each $v$ satisfying
$B(v)=A(z)$. Conversely every pair occurs this way. The program
checks the distance $|z\mathbin{\mathrm{OR}}v|$ for every occurring
combination, with multiplicity $64c(z)$. Only $z=v=0$ is diagonal.
Removing these terms and dividing by two accounts for all
76,957,295,040 unordered pairs.

| Distance | Pairs |
| ---: | ---: |
| 6 | 87,200,448 |
| 7 | 190,314,880 |
| 8 | 686,707,712 |
| 9 | 2,350,580,288 |
| 10 | 5,245,919,232 |
| 11 | 9,794,793,984 |
| 12 | 14,697,425,536 |
| 13 | 16,853,733,760 |
| 14 | 14,369,987,392 |
| 15 | 8,765,198,976 |
| 16 | 3,326,598,464 |
| 17 | 588,834,368 |

A separate check read the emitted columns with reversed bit order and
used A and C for the low-bit ones. It recovered a common 64-element
binary subspace, checked that every low-mask set was a translate,
and reproduced the histogram by directly enumerating the unordered
pairs of distinct GC masks and adding the within-mask counts.

## Maximum for this construction family

The seven original checks are independent. The verifier checks that
the syndromes of errors of weight at most two are distinct and disjoint
from those of weight three. Splitting a putative nonzero error of weight
at most five into two parts proves distance at least six. The dual
minimum is eight by enumeration, so deleting three check columns
preserves rank seven. Each shortening therefore has dimension ten.

Each two-letter GC class is the high bit after a nonzero field scaling,
possibly flipped. This covers all six choices at a position. For a
scaled dimension-$k$ code let $P$ be the binary image of the high bits,
$U=P^\perp$ and $s$ the flip mask. Define

$$
K(j)=[z^8](1-z)^j(1+z)^{17-j}.
$$

Expanding membership in $P+s$ as the average of the characters of $U$
and multiplying by $4^k/|P|$ lifts gives the slice size

$$
\frac{4^k}{2^{17}}\sum_{y\in U}(-1)^{s\cdot y}K(|y|).
$$

The binary vectors in the scaled quaternary dual are precisely $U$.
Indeed a high-bit check on all words holds also on their multiples
by $u$, which forces the low-bit check as well. If the projection
kernel has binary dimension $h$, then $\dim U=17-2k+h$.

At distance six, puncture the binary kernel once and pack radius-two
balls. This gives $137\cdot2^h\le2^{16}$, hence $h\le8$ and
$\dim U\le5$. Without all ones, at most one nonzero check has weight
15 or 16, since two sum to weight at most four and the punctured
dual minimum is at least five. Then $8(24310+1430+30\cdot286)$
bounds the slice and falls short.

With all ones, the scaling must itself be the restriction of a dual
word with no zeros on the retained positions. Normalize the first
nonzero digit of the original dual word to one. A global multiplier
does not change the scaled linear code. The verifier tries every such
word and every 17-element subset of its support. For each, it solves
binary equations on the 14 binary generators of the original dual.
At a retained position with scale $x+uy$ and dual symbol $a+ub$,
the condition $ay+bx=0$ forces the symbol to be zero or the scale.
On this kernel its quotient by the scale is $ax+b(1+x)$ over the
binary field. Elimination thus yields the binary checks. The Walsh
transform of the $K$ values in basis order tests all offset characters.

| Dimension of $U$ | Trials |
| ---: | ---: |
| 1 | 22,960 |
| 2 | 53,400 |
| 3 | 6,360 |

The maximum over these 82,720 trials is attained with no flips.
For the displayed code the check weights are $0,8,8,8,9,9,9,17$.
Since $K(8)=K(9)=70$, the count is $8(2\cdot24310+6\cdot70)$.

## Choice of cell

I compared the five eligible ordinary cells at length 17 and weight
eight. An RC code doubles by adjoining its reverse complements.
The RC condition includes self-comparisons, so the halves are disjoint
and have the required cross distances. The map preserves weight and
distance. I retained the tabulated benchmarks even where the authors
allowed a choice of weight.

| Distance | First GK | Twice ASP | Twice survey RC | Twice open RC | Needed to beat the selected gain |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 26,357,760 | 13,174,400 | 13,174,400 | 15,057,920 (#680) | 26,509,118 |
| 5 | 1,555,840 | 195,040 | 195,040 | 1,276,224 (#614) | 1,564,775 |
| 6 | 390,080 | 194,900 | 194,900 | 309,152 (#664) | 392,321 |
| 8 | 24,310 | 12,120 | 12,120 | 12,278 (#739) | 24,450 |
| 12 | 123 | 60 | 60 | None found | 124 |

The last column is $1+\lfloor B\cdot392320/390080\rfloor$ for the
largest published or doubled RC benchmark $B$. The first table is
largest throughout. The code also exceeds the higher distance-six
trial of 390,720 in #768.

I used the [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html),
which incorporates [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
All five entries carry the GK linear construction marker c.
For [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription to King's RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties, 33 increases and no omissions. Among these rows only the
distance-five entry increased, from 97,450 to 97,520.
In [The Art of DNA Strings by Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10),
Table XI classifies bounds by constraint. Tables XII and XIII give
the GC and RC entries doubled in the survey column.

I checked all 39 entries of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/main/codes.json)
for size, distinctness, length, alphabet and weight. Lengths range
from seven to sixteen. On December 14, 2026 I checked changed paths
across 685 [open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #771 and reviewed all 91 matching submission summaries.
I also checked the subsequent #772 (mrcoven94-83) at length 19.
None claimed any of these five ordinary cells.

### Limits of the comparison

Six gave the largest gain I could certify. The following screens
bound specific families. Other constructions could change the ranking.

* At four, a dimension-13 linear parent has $17\cdot2^h\le2^{16}$
  by puncturing the binary kernel and packing radius-one balls.
  Thus $\dim U\le2$. Even allowing all ones, the slice is at most
  $512(2\cdot24310+2\cdot1430)=26{,}357{,}760$.
* At five I used the [length-21 code of #614](https://www.codetables.de/BKLC/BKLC.php?q=4&n=17&k=11)
  generated by 15 shifts of `3130131`. The same full-support search
  over four deletions gave 24,444 trials, all with $\dim U=1$,
  hence at most 1,555,840 words. The original dual minimum was 12
  by enumeration. Without all ones the shortened dual minimum is
  at least eight and radius-two packing gives $154\cdot2^h\le2^{17}$,
  so $\dim U\le4$. Even $32(24310+15\cdot1430)$ falls short.
* At eight I used the eight shifts of `1220330221` from
  [#739](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/739).
  Enumerating the 262,143 nonzero dual words gave minimum seven and
  no two nonempty complementary supports. Thus all ones, if present,
  spans $U$ and gives 24,310. Otherwise $h\le6$ by the binary
  Griesmer bound ($8+4+2+1+1+1+1>17$), giving $\dim U\le7$.
  Checks of weight at least 13 have disjoint complements, as overlap
  gives distance at most six. At most four have weight 13 and at
  most one has larger weight. Thus $(24310+5\cdot1430+122\cdot110)/2$
  suffices.
* At twelve I reran the cyclic parent screen of #768. Use binary
  polynomials modulo $x^8+x^5+x^4+x^3+1$, constant bit first.
  The two symbol bits are binary dot products of an eight-bit message
  with $x^i$ and $212x^i$ for $0\le i<17$. The class forms use
  multipliers 1, 212 and 213. For constant parity their XOR must
  vanish. Normalize the first choice to 1 by multiplying by a power
  of 212. I found 168,216 assignments or 9,896 after rotation and
  renormalization. Applying the character sum with $4^k=256$ to
  every offset gave maximum 123.

For variable parity in the last screen, restrict to the 128 messages
of even output parity. If any nonconstant character has a nonzero
coefficient in the weight function, its unnormalized correlation
with weight minus eight has magnitude at least 64. Each bit contributes
a signed half-character plus a constant. At least eight messages must
therefore miss weight eight, since the largest absolute deviation
for even weights is eight. Otherwise all nonconstant forms cancel
in pairs, leaving at least one constant form. This cannot happen.
The 51 possible forms are distinct and no three from distinct positions
sum to zero, checked directly from the multipliers. A constant form
on the restricted space must be the original parity form, and an equal
pair of remaining restricted linear parts would sum to that same form.

## Upper bound for arbitrary ordinary codes

Assume a code of size $m=1{,}893{,}800$, taking a subset if necessary.
In each ordered pair, let $r$ be the number of GC positions changing
to AT. The same number change back. Of the $u=8-r$ shared GC and
$v=9-r$ shared AT positions, let $j,t$ respectively have unequal
letters. Distance is $2r+j+t$. The verifier enumerates all 296
off-diagonal types with $0\le r\le8$, $0\le j\le u$, $0\le t\le v$
and distance at least six.

### Positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_k$ denote
a falling factorial. For each triple in the association scheme dual
use the kernel

$$
P_{ab\ell}=K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The value is zero if $a>u$ or $b>v$. To obtain a Gram matrix,
choose disjoint sets of $a$ GC and $b$ AT positions and a list of
$\ell$ ordered pairs of further positions, all endpoints distinct.
A word failing a class requirement contributes zero. Otherwise
multiply its low-bit signs on the two sets and its class differences
$g_p-g_q$ on the ordered pairs $(p,q)$.

Sum the products of these features for two words over all choices.
The two sets give the coefficients $K_a,K_b$ since a mismatch
negates the sign. A nonzero contrast product has either a shared GC
and shared AT endpoint, giving $+1$, or two opposite class changes,
giving $-1$. Choose which $i$ pairs are negative and assign distinct
endpoints. The two orientations per pair give $2^\ell P_{ab\ell}$.
Thus the total of each kernel over all ordered word pairs is
nonnegative by the sum of squares identity.

### Occupancy kernels

Specify exact letters at $a$ GC and $b$ AT positions and only the
class at another $c$ GC and $d$ AT positions. The common pattern
count is zero for $a>u$ or $b>v$ and otherwise equals

$$
Q_{abcd}=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d.
$$

There are $L$ patterns and $T$ incidences with the code, where

$$
L=2^{a+b}\binom{17}a\binom{17-a}b\binom{17-a-b}c
\binom{17-a-b-c}d,
\qquad T=m\binom8a\binom9b\binom{8-a}c\binom{9-b}d.
$$

The total kernel value is the sum of squared pattern occupancies.
For $T=qL+e$, $0\le e<L$, every integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. Summing gives a lower bound
$(L-e)q^2+e(q+1)^2$.

### Integer contradiction

I used the multipliers of [#664](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/664).
That proof applies them to the doubled code. The same inequalities
apply directly to an ordinary code of this size. In `DUAL`, each
$(a,b)$ row starts at $\ell=0$. The verifier checks the indices
and positivity of all 237 nonzero PSD multipliers and six occupancy
multipliers in `CELLS`.

Let $S$ be the weighted diagonal value, $V$ the maximum weighted
off-diagonal value and $H_0$ the weighted sum of occupancy lower
bounds. The full score is at least $H_0$ and at most $mS+m(m-1)V$.

```text
S              20938215036267468944424286956661427625647517696000
V              1818455049546705630274401615888249237504000
H_0            46174654986089808560931484066855386718065500973170688000
mS+m(m-1)V     46174638021201551371405344704147998807939398441369600000
gap            16964888257189526139362707387910126102531801088000
```

The positive gap excludes this size and all larger sizes. A separate
audit reproduced the totals by multiplying the sign polynomials,
recursing on the first contrast pair and using the equivalent
occupancy formula $(2q+1)T-q(q+1)L$.

## Credits

The projection search extends [#768 (mrcoven94-81)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/768)
at $A_4^{\mathrm{GC}}(17,7,8)$. The parent and upper certificate draw
on #640 and #664. The grouped distance count and literal column
encoding build on #767 and #763. The table sources, SAMP, survey and
owhs are credited above. Related submissions include #770 (mrcoven94-82),
#767 (mrcoven94-80), #766 (mrcoven94-79), #765 (mrcoven94-78),
#764 (mrcoven94-77) and the following.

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

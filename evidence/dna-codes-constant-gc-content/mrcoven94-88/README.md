# 1,574,400 ordinary constant-GC words at (17, 5, 8)

$$
\boxed{1{,}574{,}400 \le A_4^{\mathrm{GC}}(17,5,8) \le 6{,}533{,}402}
$$

This is one claim in the first table. Each word has length 17 and
eight letters in C or G. The minimum Hamming distance is five.
There is no reverse-complement condition. The exact maximum is open.

| Benchmark | Ordinary size | Words added | Gain |
| --- | ---: | ---: | ---: |
| Gaborit–King, first table | 1,555,840 | 18,560 | 1.1929% |
| Twice [#614](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614) | 1,276,224 | 298,176 | 23.36% |
| Twice Aboluion–Smith–Perkins or survey | 195,040 | 1,379,360 | 707.22% |

The construction assigns four labels to the positions with multiplicities
7, 4, 4 and 2. This makes one label sum occur 6,150 times among
weight-eight masks, compared with the average 6,077.5. Each additional
mask contributes 256 words. The verifier also proves that changing
the alphabet permutations of this parent cannot increase the count.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The verifier uses
only the standard library and exact integers. The first line contains
the parameters, all words in compressed ASCII columns, the pair
histogram, projection counts and upper certificate totals. The second
line matches `claim.json`.

```json
{"interval": ["1574400", "6533402"]}
```

Read all words in order from stdout alone with this decoder.

```python
import base64
import json
import zlib

with open("result.txt") as f:
    result, claim = map(json.loads, f)
assert (result["table"], result["n"], result["d"], result["w"]) == ("GC", 17, 5, 8)
cols = [zlib.decompress(base64.b64decode(x, validate=True)) for x in result["words"]]
assert len(cols) == 17 and all(len(col) == 1574400 for col in cols)
for row in zip(*cols, strict=True):
    print(bytes(row).decode("ascii"))
```

The prescribed one-CPU offline Docker run in
`lts-biology-run:ba0c7bb96b07` took 8.20 seconds including startup and
printed 237,217 bytes. Only `run.py` was mounted, read-only.
An instrumented repeat under the same limits on Python 3.12.16
measured 62,344 KiB peak process RSS with `resource.getrusage` and
produced identical stdout. A second timed run took 13.39 seconds.
Its instrumented repeat measured 62,220 KiB peak RSS. All four
outputs agreed byte for byte. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Encode a word by two 17-bit masks $g,t$, with bit zero first. At
position $i$ use the letter of index $2g_i+t_i$ in zero-based ATCG
order. For a list $A$ let $A(g)$ denote the XOR of entries selected
by $g$. Use these decimal labels.

```text
A  3072 2560 3127 2584 2829 3751 2051 3808 2073 3201 3086 2158 2050 3007 2331 2132 2048
B    76  312  256  453   70  489  148  170  102   64  112  470  223  295  251  444  202
```

Take every pair with $|g|=8$ and $A(g)\oplus B(t)=1536$.
Each $A_i$ is $2048+512c_i+x_i$ with $0\le c_i<4$ and
$0\le x_i<512$. All $B_i$ are below 512. The 2048 bit cancels
because the weight is even. The next two bits require the XOR
of the selected $c_i$ to be three. Enumeration gives the following
counts.

| XOR | Weight-eight masks | Words at this target |
| ---: | ---: | ---: |
| 0 | 6,040 | 1,546,240 |
| 1 | 6,060 | 1,551,360 |
| 2 | 6,060 | 1,551,360 |
| 3 | 6,150 | 1,574,400 |

Each of the 512 values of $B(t)$ has exactly 256 preimages.
Thus the last row supplies $6{,}150\cdot256$ words.

### Finding the labels

I adapted the search of [#763](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/763)
to nine low check bits and two group bits. I sampled $B_i$ greedily,
keeping zero, all singles and all sums of two distinct entries
different. For each position there are two errors changing the GC
class, with low syndromes $x_i$ and $x_i\oplus B_i$.

Within each group I chose the $x_i$ by backtracking. Every sum of two
class-changing errors at different positions of the same group must
avoid the reserved low syndromes and all earlier such pair sums.
A common translation of a group preserves this test, so its first
$x_i$ can start at zero. After finding a group of seven I tried
different partitions of the ten remaining positions. Finally I
translated one group by a value missing from the XORs of one
class-changing error per group. This prevents cancellation across
four distinct groups. Earlier group sizes $(5,4,4,4)$ and $(6,5,4,2)$
gave 1,569,280 and 1,571,840 words.

## Checking all words and pairs

At each position the three changes have syndromes
$A_i,B_i,A_i\oplus B_i$. The program checks the
$1+3\cdot17+9\binom{17}{2}=1{,}276$ error syndromes through
weight two for distinctness. A nonzero difference of weight at
most four would split into two different errors of weight at most
two with the same syndrome. This also proves distance at least five
for the parent before restricting the GC weight.

The verifier decompresses the actual output and checks every word
for length, alphabet and GC count. It recovers the masks from the
letters, checks their syndrome and requires the keys $2^{17}g+t$ to
increase strictly. This checks distinctness and the order used for
the pair calculation.

For an independent distance test let $f$ indicate the 6,150 masks.
The unnormalized binary Walsh transform $F$ gives the ordered counts

$$
c(u)=\sum_g f(g) f(g\oplus u)=2^{-17}F((Ff)^2)(u).
$$

Expand the square and sum characters to obtain the identity.
The program checks divisibility and the sum of the counts. For a
mask pair of difference $u$ and any of the 256 starting low masks,
the other low mask is uniquely $t\oplus v$ for every $v$ with
$B(v)=A(u)$. The common target cancels. The verifier checks
$|u\mathbin{\mathrm{OR}}v|$ for every occurring combination
and adds $256c(u)$ to its bin. Removing the diagonal $u=v=0$
and halving gives all 1,239,366,892,800 unordered pairs.

| Distance | Pairs |
| ---: | ---: |
| 5 | 188,041,984 |
| 6 | 809,735,936 |
| 7 | 3,298,434,560 |
| 8 | 12,335,062,016 |
| 9 | 36,233,254,400 |
| 10 | 84,636,965,888 |
| 11 | 158,723,013,120 |
| 12 | 235,716,082,176 |
| 13 | 271,267,314,944 |
| 14 | 232,729,836,800 |
| 15 | 140,316,452,864 |
| 16 | 53,454,911,232 |
| 17 | 9,657,786,880 |

A separate C++ audit started from the decoded columns, reversed the
bit order and assigned low bit one to A and C. It checked that all
low-mask sets were translates of the same 256-element subspace.
Direct enumeration of unordered pairs of different GC masks, plus
the within-mask pairs, reproduced the histogram without a transform.

## Maximum over alphabet permutations of this parent

Before applying the target offset, the twelve independent binary
checks define a 22-dimensional kernel. Every choice of two GC letters
at a position is a nonzero linear form on its two bits with a possible
flip. Let $P$ be the image of the kernel under these 17 forms,
$U=P^\perp$ and $s$ the flips, including the effect of the affine
target. Put

$$
K(j)=[z^8](1-z)^j(1+z)^{17-j}.
$$

The number of words of weight eight is

$$
32\sum_{y\in U}(-1)^{s\cdot y}K(|y|).
$$

Indeed, average the characters of $U$ to test membership in $P+s$,
then multiply by the common number $2^{22}/|P|$ of lifts.
The kernel of the projection has dimension $h=5+\dim U$. At each
position its symbol has only two possible values, so this is a
binary code with distance at least five. Radius-two packing gives
$154\cdot2^h\le 2^{17}$ and $\dim U\le4$. Without all ones in $U$,
the slice is at most $32(24310+15\cdot1430)=1{,}464{,}320$.

With all ones present, the tuple of local forms must be in the
binary row span of the check matrix. The program enumerates all
4,096 row combinations. Ten have full support. For each such
$(a,b)$, another row combination $(x,y)$ uses only zero or the
specified local form precisely when $x_i b_i=y_i a_i$ throughout.
The supports of these compatible combinations are exactly $U$.
The program generates them in binary basis order and takes the
Walsh transform of the $K$ values to test every flip character.
Nine choices give dimension one and one gives dimension three.
The maximum is 1,574,400.

### Additional search with fixed low labels

I also screened the larger family with the displayed $B$, arbitrary
$A_i=2048+512c_i+x_i$ and arbitrary target, requiring distance five
on the whole additive parent. This separate C++ calculation is
outside the verifier. Neither endpoint depends on it.

For each group put its positions in increasing order. Translate the
first pair of low syndromes to $0,B_i$. For the second position $j$
choose the smallest representative modulo the span of $B_i,B_j$.
This removes the remaining common translation by $B_i$ and the
irrelevant swap of the second pair. For each later position $k$
choose one representative modulo $B_k$. Reject any collision of
within-group pair sums with the reserved syndromes or one another.

The search found 145,921 groups of six, 40 of seven and none of
eight, so larger groups are impossible. To check the group sizes,
enumerate $0\le a\le b\le c\le d\le7$ summing to 17. By the
four-character filter on group labels, the largest mask count is

$$
\max_{i,j\in\{-1,1\}}
\frac{24310+iK(a+b)+jK(a+c)+ijK(a+d)}4.
$$

Only $(0,4,6,7)$, $(2,2,6,7)$ and $(0,5,6,6)$ can exceed 6,150.
No group of seven and group of six had both disjoint positions and
disjoint pair sums. There were 58 unordered compatible pairs of
groups of six. In each case the remaining five positions failed
the same group search with both sets of pair sums reserved.
This rules out all three patterns for these low labels.

## Choice of cell

The largest percentage increase I certified among the four ordinary
length-17 trials at weight eight was at distance five. The last
column gives $1+\lfloor B\cdot1574400/1555840\rfloor$, where $B$
is the largest benchmark in the row. The comparison does not rule
out different constructions.

| Distance | First GK | Twice ASP | Twice survey | Twice open RC | Needed for a larger gain |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 26,357,760 | 13,174,400 | 13,174,400 | 15,057,920 (#680) | 26,672,189 |
| 5 | 1,555,840 | 195,040 | 195,040 | 1,276,224 (#614) | 1,574,401 |
| 8 | 24,310 | 12,120 | 12,120 | 12,278 (#739) | 24,601 |
| 12 | 123 | 60 | 60 | None found | 125 |

An RC code doubles to an ordinary one by adjoining the reverse
complements. That map preserves weight and distance. The RC condition
including self-comparisons ensures disjointness and the cross distances.

I checked the [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html),
including [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
All four entries have superscript c for the GK linear construction.
For [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
against King's second table. It gives 137 ties, 33 increases and no
omissions. Only distance five changed in these four rows, from 97,450
to 97,520. I retained the tabulated sizes even where the weight
could vary. In [The Art of DNA Strings by Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10),
Table XI classifies bounds by constraint. Tables XII and XIII give
the GC plus RC values used in the survey column.

I checked all 39 records in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/main/codes.json)
for size, distinctness, length, alphabet and GC count. Their lengths
range from seven through sixteen. On December 14, 2026 I checked the
changed paths of all 690 [open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #777 and reviewed the claims of the 96 matching submissions.
None claimed these four ordinary cells.

### Other trials and limitations

* At distance four, the analogous projection bound for an additive
  parent of binary dimension 26 gives $h=9+\dim U$. Puncturing the
  binary kernel once and packing radius-one balls gives
  $17\cdot2^h\le2^{16}$, so $\dim U\le2$. The slice has at most
  $512(2\cdot24310+2\cdot1430)=26{,}357{,}760$ words.
* At eight I checked the quaternary span of the eight shifts of
  `1220330221` from [#739](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/739).
  The digits represent $0,1,u,1+u$ with $u^2=u+1$.
  Its 262,143 nonzero dual words have minimum weight seven and
  no two nonempty complementary supports. Every binary projection
  check corresponds to a quaternary dual word on the same support,
  since each local form is the trace of a field multiple and the
  code is closed under field scaling. Thus all ones, when present,
  spans $U$ and gives at most 24,310. Otherwise the binary kernel
  has dimension at most six by the Griesmer bound, so $\dim U\le7$.
  Complements of supports of weight at least 13 must be disjoint
  by minimum distance seven. At most four have weight 13 and at
  most one has higher weight. The resulting bound is
  $(24310+5\cdot1430+122\cdot110)/2=22{,}440$.
* At twelve I tested the 123-word slice of the cyclic parent from
  #768 and #773. In the binary polynomial basis modulo
  $x^8+x^5+x^4+x^3+1$ with constant bit first, take dot products of
  each eight-bit message with the forms $x^i,212x^i,213x^i$.
  Use the zero-based selectors `00000000000022122` for the class
  bit and the next selector modulo three for the low bit. Keep
  weight eight. I counted conflicts at distance below twelve against
  these 123 words for all $\binom{17}8 2^{17}=3{,}186{,}360{,}320$
  candidates. The original words each conflict only with themselves.
  Every other candidate has at least four conflicts, so deleting
  up to three originals cannot give an improvement by replacement.

## Upper bound for arbitrary ordinary codes

Assume a code of size $m=6{,}533{,}403$, taking a subset if necessary.
In each ordered pair, let $r$ be the number of GC positions changing
to AT. The same number change back. Of the $u=8-r$ shared GC and
$v=9-r$ shared AT positions, let $j,t$ respectively have unequal
letters. Distance is $2r+j+t$. The verifier enumerates all 308
off-diagonal types with $0\le r\le8$, $0\le j\le u$, $0\le t\le v$
and distance at least five.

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

The dual uses the multipliers of [#614](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614)
after multiplying each stored weight by 7,315,660,800 and dividing
by its positive diagonal kernel value. All quotients are integers.
The original contradiction tested 6,533,404 words in a doubled code.
Here the proof applies directly to an arbitrary ordinary code and
tests the smaller odd size 6,533,403. Each row of `DUAL` with index
$(a,b)$ begins at $\ell=0$. The verifier checks all indices and
the positivity of the 273 nonzero PSD coefficients and four occupancy
coefficients in `CELLS`.

Let $S$ be the weighted diagonal value, $V$ the maximum weighted
off-diagonal value and $H_0$ the weighted sum of occupancy lower
bounds. The full score is at least $H_0$ and at most $mS+m(m-1)V$.

```text
S              1463132160000000627500805120000
V              43142901874132890009600
H_0            11400803146630042563869935437348864000
mS+m(m-1)V     11400801833561396290860552843742617600
gap            1313068646273009382593606246400
```

The positive gap excludes this size and all larger sizes. A separate
audit reproduced the totals by multiplying the sign polynomials,
recursing on the first contrast pair and using the equivalent
occupancy formula $(2q+1)T-q(q+1)L$.

## Credits

The grouped verification and projection argument build on
[#773 (mrcoven94-84)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/773)
at $A_4^{\mathrm{GC}}(17,6,8)$,
[#768 (mrcoven94-81)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/768)
and [#767 (mrcoven94-80)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/767).
The low-label search builds on #763 and the dual on #614.
Related work includes #777 (mrcoven94-87), #776 (mrcoven94-86),
#774 (mrcoven94-85), #772 (mrcoven94-83), #770 (mrcoven94-82),
#766 (mrcoven94-79), #765 (mrcoven94-78), #764 (mrcoven94-77)
and the following.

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

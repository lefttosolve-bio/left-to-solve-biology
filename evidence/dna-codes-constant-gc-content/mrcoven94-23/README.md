# 154,576 reverse-complement representatives at (17, 6, 8)

$$
154{,}576 \le A_4^{\mathrm{GC,RC}}(17,6,8) \le 946{,}899.
$$

The construction adds 57,126 representatives to the previous 97,450,
a 58.62% increase against both tables below. The representatives and
their reverse complements form a set of 309,152 distinct words with
exactly eight GC letters and minimum distance six. This is a secondary
table entry. The exact maximum remains open.

## Comparison and scope

I checked row 17 of the second
[Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of Tables 8 and 9](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
All three entries were unchanged. I cross-checked the numbers in
[Table XII of The Art of DNA Strings](https://www.academia.edu/75932456/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).
I use the reported benchmarks even where a choice of GC weight was allowed.

| RC distance at length 17 and weight 8 | 2010 | 2012 | Count needed to beat this percentage |
| ---: | ---: | ---: | ---: |
| 3 | 26,355,520 | 26,355,520 | 41,805,345 |
| 4 | 6,587,200 | 6,587,200 | 10,448,672 |
| 6 | 97,450 | 97,450 | 154,577 |

For a baseline $B$ the last column is
$\lfloor B\cdot154576/97450\rfloor+1$. Distance six gave the
largest improvement I could certify. The family comparisons below
explain this choice. Other constructions could change the ranking.
Only the distance-six interval is claimed.

I checked all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
None had length 17. On December 14, 2026 I checked the READMEs of all
31 [matching open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content).
They were #60, #98, #302, #371, #396, #421, #443, #455, #475, #480,
#552, #567, #579, #581, #583, #595, #598, #609, #614, #619, #625,
#630, #636, #640, #646, #647, #650, #652, #656, #659 and #662.
None claimed any of the three cells. The length-17 RC results in
#614 and #662 concern other distances.

## Reproduction and explicit list

Run `python -I run.py > result.txt` under Python 3.12. Only the
standard library is required. The first JSON line contains the
parameters and every representative as literal DNA letters stored
column by column. The last line matches `claim.json`. To recover the
words from the first line alone, use this decoder.

```python
import base64
import json
import zlib

with open("result.txt") as f:
    record = json.loads(f.readline())
m = record["size"]
data = zlib.decompress(base64.b64decode(record["words"], validate=True))
assert len(data) == 17*m
for i in range(m):
    print(data[i::m].decode("ascii"))
```

The verifier decodes its own payload and compares every column to
the checked strings. With only `run.py` mounted, the prescribed
offline command in `lts-biology-run:ba0c7bb96b07` took 7.785 seconds
including startup and printed 53,166 bytes. A separate run under
the same limits measured 65,892 KiB peak RSS with `resource.getrusage`
and returned identical bytes. Both `-O` and `-OO` exited with status 1
and empty stdout.

## Constructing the lower bound

Use digits 0, 1, 2, 3 for $0,1,u,u+1$ in the field with $u^2=u+1$.
Addition is XOR. Write each digit as $2g_i+t_i$. Bit zero of each
mask is the leftmost coordinate. The packed integer is $2^{17}g+t$.

I started with the generator rows in [#640](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/640).
I imposed zeros at the two endpoints, removed those coordinates and
multiplied the surviving columns by the digits of `11113322133221111`
in order. The resulting span has the basis `ROWS` in the verifier.
The search considered shortening at mirror pairs and scalings compatible
with reversal and squaring. Verification starts directly from `ROWS`.

The ten rows and their multiples by $u$ generate a binary space $P$.
Elimination checks rank 20. Squaring a digit changes $(g_i,t_i)$
to $(g_i,t_i\oplus g_i)$. Write $R$ for bit reversal. The map

$$
T(g,t)=(Rg,R(t\oplus g))
$$

is a binary linear involution. The checker reduces all reflected
generators against the basis, proving $T(P)=P$. It enumerates all
$2^{20}$ elements, retaining 390,080 with $|g|=8$.

Map digits on the left eight positions to A,T,C,G in order and on
the right eight to T,A,C,G. Under these bijections $T$ gives Watson–Crick
reverse complement outside the center. Use the following middle letters
for a chosen parent $x$ and its partner $T(x)$.

| Digit of $x$ | Letter | Digit of $T(x)$ | Mate letter | Representatives |
| ---: | :---: | ---: | :---: | ---: |
| 2 | C | 3 | G | 92,800 |
| 0 | A | 0 | T | 10,816 |
| 1 | A | 1 | T | 50,960 |

All eligible digit-2 words are chosen. For digit 0 take the 338 GC
masks in `EXTRA`, with 32 lifts each. The masks are disjoint from
their reversals. During the search I changed this set by adding,
removing and swapping masks, scoring the number of representatives
left after the digit-1 exclusions. The final list suffices to verify
the result.

A potential conflict with a digit-1 word requires a weight-six
difference in $P$ with center digit 1. There are 106 such differences,
with 79 different GC masks. For each digit-0 mask in `EXTRA`, XOR it
with all 79 masks to form the forbidden digit-1 masks. For every pair
of digit-1 parents exchanged by $T$, choose the smaller permitted
packed integer, omitting the pair if neither is permitted. Omit any
fixed point. This rule works also when the GC mask equals its reversal.

## Checking all distances

The checker spells both members of every selected pair. It checks
length, alphabet, GC weight, global distinctness, the exact reverse
complement and every self-distance. The self-distance counts are
4,000 at seven, 9,752 at nine, 28,096 at eleven, 50,216 at thirteen,
43,888 at fifteen and 18,624 at seventeen.

The following exhaustive difference test covers all 47,787,324,976
unordered pairs in the doubled code.

1. The two lists of parent words are disjoint and have no repeats.
   Every distinct pair has a nonzero XOR in $P$. For a difference
   $(g,t)$ the distance is the popcount of $g\mathbin{\mathrm{OR}}t$.
   The full enumeration verifies minimum nonzero weight six and
   finds 972 differences of weight six.
2. The verifier tests the letter maps on all digits at each position.
   Only the middle can lose a mismatch. Across the two halves the
   middle letters lie in disjoint sets. Within a half the only loss
   possible is between digits 0 and 1 since the other digit is
   exclusively 2 or exclusively 3.
3. In each half separately, for every selected digit-0 parent $y$
   and each of the 106 weight-six differences $z$ with center digit 1,
   the checker verifies that $y\oplus z$ is absent from that half.
   This checks the actual selected parents independently of the
   mask exclusions. A larger original distance can lose one and
   still meet six.

As a separate audit I decoded the stdout payload, generated all mates
from the letters and packed the strings with two bits per letter in
ACGT order. A direct comparison of all 47,787,324,976 unordered pairs
found zero below six and 54,711,648 at six. The difference test above
is the one used inside `run.py`.

## Exact association-scheme LP upper bound

Suppose there are at least 946,900 representatives. Take exactly
that many with their mates. Reverse complement preserves distances
and the cross condition makes the halves disjoint. The resulting
$m=1{,}893{,}800$ words have weight eight and distance at least six.
The upper certificate applies to any such set.

For an ordered pair let $r$ count GC positions changing to AT.
Exactly $r$ AT positions change to GC. There are $u=8-r$ common GC
and $v=9-r$ common AT positions. Let $j,t$ count letter mismatches
in these respective common classes. The distance is $2r+j+t$.

### Kernels with nonnegative totals

Choose disjoint sets of $a$ GC and $b$ AT positions. Define a feature
to be zero on words failing those class requirements. Otherwise take
the product of the signs $(-1)^{t_i}$ on the chosen positions, where
$t_i$ is the low bit in ATCG order. On unused positions take an
ordered sequence of $\ell$ disjoint ordered pairs $(p,q)$. Multiply
the feature by $g_p-g_q$ for each pair.

Sum the products of the two words' features over all choices and
divide by $2^\ell$. Its sum over ordered word pairs is a sum of
squares divided by $2^\ell$, hence nonnegative. For $a>u$ or $b>v$
the kernel is zero. Otherwise, with $(x)_i$ the falling factorial and
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$, the kernel is

$$
F_{ab\ell}=K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The two Krawtchouk factors sum the sign products. Each nonzero pair
factor joins either a common GC to a common AT (positive), or a
GC-to-AT change to an AT-to-GC change (negative). Choose the $i$
negative pairs and assign distinct positions of each kind. The two
orientations per pair cancel the normalizing denominator.

### Integer occupancy inequalities

A specification fixes letters at $a$ GC and $b$ AT positions and
classes alone at $c$ further GC and $d$ further AT positions, all
disjoint. For a pair the number of shared specifications is

$$
G_{abcd}=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d
$$

with impossible selections counted as zero. The number of specifications
$L$ and total number of hits $Q$ over the code are

$$
L=\binom{17}a\binom{17-a}b\binom{17-a-b}c
\binom{17-a-b-c}d2^{a+b},\qquad
Q=m\binom8a\binom9b\binom{8-a}c\binom{9-b}d.
$$

The total of $G$ over ordered pairs is the sum of squared occupancy
counts. Write $Q=qL+e$ with $0\le e<L$. Each integer count $h$
satisfies $(h-q)(h-q-1)\ge0$, so summing gives a lower bound
$(L-e)q^2+e(q+1)^2$. For fixed $m$ this bounds a linear function of
the pair distribution.

### Integer contradiction

I used numerical optimization to identify active relations and solved
the resulting system over the rationals, then cleared denominators.
The verifier only uses integers. Each `DUAL` row fixes $(a,b)$ and
starts at $\ell=0$. Each `CELLS` key gives $(a,b,c,d)$. The checker
validates all indices and the positivity of all 243 nonzero weights.

Let $S$ be the weighted sum of 237 kernels $F$ and six kernels $G$.
Its total is at least the weighted sum of the six occupancy lower
bounds. Its total is at most $mS(0,0,0)+m(m-1)\max S(r,j,t)$, taking
the maximum over all 296 relations with $2r+j+t\ge6$. The verifier
evaluates every relation and checks the following integers.

```text
diagonal     20938215036267468944424286956661427625647517696000
maximum      1818455049546705630274401615888249237504000
lower - cap  16964888257189526139362707387910126102531801088000
```

The positive excess excludes $m$ words, so there are at most
946,899 representatives. The exclusion uses no assumptions about
the construction of the lower bound.

## Screening the other two distances

These family limits are only for choosing a target. In the checksum
families each selected GC mask $g$ uses one complete row of low masks
$t$ satisfying $B(t)=A(g)\oplus s(g)$, with binary linear $A,B$.
The rows here describe the doubled set. Rank $k$ of $B$ gives
$2^{17-k}$ words per row.

At distance three I considered the two-syndrome scheme of #656,
allowing an arbitrary choice of $s(g)$ from two fixed values.
The low columns must be distinct and nonzero, so $k\ge5$.
For $k\ge6$ even all masks give only 24,893,440 representatives.
For rank five consider the 34 endpoints $A_i,A_i\oplus B_i$ in
five bits. Quotient by the line generated by the difference between
the two syndrome choices. There are 16 buckets, so one contains
at least three endpoints.

Exchanging GC bits at $i,j$ produces a forbidden pair of distance
two if $s(g)\oplus s(g')$ equals an XOR between their endpoints.
Indeed, the low bits can then differ only at $i,j$ while realizing
the required row difference. If two endpoints in the crowded bucket
come from one position, exchanging that position with a third
endpoint's position is forbidden for either choice of the syndrome
difference. This loses at least $\binom{15}7=6435$ masks.

Otherwise take three different positions in the bucket. Fix all
other bits and consider the three arrangements with exactly one
of these positions set, or the three with exactly one unset. For
each arrangement XOR its syndrome with the endpoint at the unique
set or unset position. The three results occupy at most two values,
so at least one arrangement must be omitted. This loses at least
$\binom{14}7+\binom{14}6=6435$ masks. The family therefore gives
at most $17875\cdot2048=36{,}608{,}000$ representatives.

At distance four I screened the rank-seven check of #659 with
a fixed syndrome, allowing additional GC restrictions. Its low
columns all have a common bit equal to one. Thus the parity of $t$
is an affine function of $g$. Reversal and complementation of 17
low bits flips that parity. Therefore $g$ has odd intersection
with the symmetric difference of a fixed position set and its
reversal. Its even size $h$ ranges from zero to sixteen. Evaluating
$\sum_{i\text{ odd}}\binom hi\binom{17-h}{8-i}$ gives at most 12,870
masks, or 6,589,440 representatives. For rank at least eight even
all masks give at most 6,223,360.

I also used the affine quaternary family screen of #662 at dimensions
14 and 13 respectively. Here the doubled set lies in one translated
linear code in uniform ATCG order. For dimension $k$ let $h$ be the
binary dimension of the kernel of projection onto GC bits. The kernel
has minimum distance at least the parent distance. Binary radius-one
packing gives $18\cdot2^h\le2^{17}$ for distance three and, after
puncturing one coordinate, $17\cdot2^h\le2^{16}$ for distance four.
The orthogonal space of the projected image has dimension
$s=17-2k+h$, at most one and two respectively.

That orthogonal space cannot contain all ones. Otherwise every linear
word has zero high-bit sum, and multiplication by $u$ forces the
low-bit sum to vanish too. The translated words would have constant
digit sum, which reverse complement changes at odd length. Expanding
the translated projection indicator in binary characters, each
weight-eight sum has magnitude
$|[x^8](1-x)^i(1+x)^{17-i}|$ for character weight $i$. This is
24,310 at zero and at most 1,430 for $1\le i\le16$. Multiplying
by $2^h$ lifts and halving gives at most
$2^{h-s-1}(24310+(2^s-1)1430)$ representatives. The two ceilings
are 26,357,760 and 7,321,600. All these family ceilings are below
the thresholds in the comparison table.

## Credits

Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 supply the benchmarks. The construction
uses the parent matrix and middle-letter method of #640, also
developed in #614. The shortening, scaling and selected mask list
here are specific to this cell. I adapted the integer kernel checker
and the affine comparison from
[#662 (mrcoven94-22)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/662).
The proof also draws on the occupancy and checksum methods in #659
and #656. I computed the LP multipliers for this distance.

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

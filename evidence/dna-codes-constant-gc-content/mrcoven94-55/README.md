# 198 reverse-complement representatives at (18, 11, 9)

$$
198 \le A_4^{\mathrm{GC,RC}}(18,11,9) \le 1802.
$$

The lower bound adds **65 representatives (+48.87%)** to 133 in
each historical table. Including the reverse complements gives 396
distinct words. Exactly 11,472 of the 78,210 unordered pairs have
distance eleven. The smallest distance from a representative to its
own mate is twelve, attained by 70 representatives.

This submission claims one secondary table entry. The upper bound
applies to every code in the cell. The exact maximum remains open.

## Reproduction

Run `python -I run.py > result.txt` in Python 3.12. The program uses
only the standard library and integer arithmetic. It needs no input
files or solver. The first line contains the sorted literal strings
in `words` and two histograms indexed by distance from zero. The
second line matches `claim.json` byte for byte.

```python
import json

with open("result.txt") as stream:
    record, claim = map(json.loads, stream)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC,RC", 18, 11, 9)
assert len(record["words"]) == record["size"] == 198
assert sum(record["self_distances"]) == 198
assert sum(record["unordered_distances"]) == 78210
assert claim == {"interval": ["198", "1802"]}
```

The prescribed one-CPU offline Docker run with only `run.py` mounted
in `lts-biology-run:ba0c7bb96b07` took 1.85 seconds including startup
and printed 4,418 bytes. A repeat with the same limits under Python
3.12.16 took 2.35 seconds and measured 11,520 KiB peak process RSS
with `resource.getrusage`. The bytes agreed. Both `-O` and `-OO`
exited 1 with empty stdout.

An independent check reconstructed the mates from stdout and encoded
each letter by one set bit in a four-bit field. Subtracting the number
of shared bits from 18 gave the same two histograms. A separate dual
calculation multiplied linear factors for the sign polynomials and
recursed on the first contrast pair. It reproduced the integer gap.

## Comparison and scope

I ranked trials by the smaller of the two percentage gains over the
2010 and 2012 tables, also requiring a strict improvement over the
survey. The last column is the first count needed both to beat the
survey and to exceed the selected ratio of 198/133. These comparisons
do not establish the largest gain possible across all constructions.

| RC parameters | 2010 | 2012 | Survey | Needed |
| --- | ---: | ---: | ---: | ---: |
| (20, 6, 10) | 11,806,240 | 11,806,240 | 11,806,240 | 17,576,207 |
| (20, 8, 10) | 184,756 | 184,756 | 368,504 | 368,505 |
| (18, 11, 9) | 133 | 133 | 133 | 199 |
| (19, 11, 9) | 285 | 285 | 285 | 425 |

I checked the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Table 8 of [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
gives maxima over GC weights. The [available article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
contains the caption but omits the numerical rows. I used
[Mikhail Levit's comparison of the 2012 transcription against King](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
for the numbers. It reports 137 ties, 33 increases and no decreases
or omissions. All four cells are ties. I also checked Limbachiya,
Rao and Gupta's [The Art of DNA Strings](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory),
Table XII for distances six and eight and Table XIII for eleven.

All 39 entries of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
have lengths seven through sixteen. On December 14, 2026 I checked
the changed paths of 647 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #732 and reviewed the 63 matching submission READMEs.
They comprise mrcoven94-1 through mrcoven94-54, #60, #98, #302,
#371, #396, #443, #455, #480 and #552. None claims one of the four
RC cells. The comparisons in #681, #714, #724 and #729 include
trials for other submissions.

The [problem's verification note](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
calls for an explicit list of codewords. At length 20 even the smaller
survey threshold requires 7,370,100 letter bytes to improve, before
any JSON punctuation. Both cells exceed the 950,000-byte limit.

At length 19 I tried one GC letter in each of nine coordinate pairs,
an AT center and one low mask per input. Even using all 512 inputs
allows at most 256 representatives in this family. I also checked a
length-19 trial obtained by inserting an AT center in the construction
below. Use input bit 8 to choose A or T, since that bit flips under
the mate map. The trial retained 198 pairs at minimum distance eleven.
The symmetric quadratic-residue shortening screened in #729 is also
limited to 256 representatives under its stated GC-map assumptions.

## Construction

Number bits from zero, least significant first. Each raw word has an
18-bit GC mask and an 18-bit low mask. Let $p=(0\ 1)(2\ 3)(4\ 5)$
fix 6, 7 and 8. Write $p(x)$ for the corresponding permutation of a
nine-bit mask. Define $H(i)$ by XORing rows selected by the bits of
$i$. Row $j$ has lower block $B_j$ and upper block $p(B_{p(j)})$ for

```text
B = 420 381 235 280 213 458 110 5 380
```

Use the 256 inputs $0\le i<512$ with even weight on bits 0 through 7.
For each input and $v\in\{0,1\}$ take
$$
g=513i\oplus511\oplus(255v),\qquad
t=H(i)\oplus(12920v).
$$
To display the word, XOR $t$ with 221. Read the letters of ATCG
indexed from zero by twice the GC bit plus the displayed low bit.
Read positions 0 through 8, then $9+p(j)$ for $j=8,7,\ldots,0$.

Let $J$ exchange the blocks and apply $p$ in both. Reversal acts
by $J$. Complement flips every displayed low bit. On raw masks
the mate is therefore $(Jg,Jt\oplus140066)$, since
$221\oplus J(221)\oplus(2^{18}-1)=140066=H(511)$.
The row definition gives $JH(i)=H(p(i))$ and
$J(12920)=12920\oplus H(255)$. The mate keeps $v$ and sends
$i$ to $p(i)\oplus511\oplus(255v)$, preserving the parity constraint.

For $v=0$ each coordinate pair contributes one GC, giving 256 words.
For $v=1$ the first eight pairs each contribute zero or two, and the
last pair contributes one. Exactly $2\binom84=140$ inputs have weight
nine. The other GC weights are 1, 5, 13 and 17 with multiplicities
2, 56, 56 and 2. An odd GC weight prevents a fixed point of reverse
complementation at even length. Take the lexicographically smaller
word of each orbit in the weight-nine layer.

The program verifies the 512-element binary span before translation,
including its minimum nonzero digit weight. It then checks closure
of the displayed parent and reconstructs every mate from the literal
representatives by reversal and A/T, C/G exchange. It checks exact
length, alphabet, GC count and uniqueness across both halves. It
compares all 198 self distances and every unordered pair in the
doubled set character by character.

## Finding the rows and shift

I started with the paired GC masks of #724. Restricting to even
parity on the first eight bits leaves room for an additional
generator. I varied the bits of $B$ by simulated annealing, keeping
the block symmetry. For each nonzero allowed difference $i$ I
penalized a deficit below eleven in the population count of
$(513i)\mathbin{\mathrm{OR}}H(i)$. I then tested shifts with GC
mask 255 and low mask $y$ satisfying $Jy=y\oplus H(255)$.
The 30 successful base matrices I screened for this permutation
yielded 38 such shifts giving distance eleven. For each resulting
parent I also tried all $3^9$ assignments of a common nonzero
binary GC form on the two positions exchanged by reversal, with
symmetric offsets. A nonconstant total parity leaves at most 256
odd-weight words. For constant odd parity I searched offsets modulo
the symmetric projected translations. The largest layer I found
contained 396 words.

I separately tested whether another single weight-nine word could
be added to the chosen layer. The following enumeration describes
that search. It is outside the timed verifier and neither endpoint
depends on it.

Every candidate can be written uniquely as
$(513i\oplus511\oplus a,H(i)\oplus y)$ with an allowed input $i$,
$0\le y<2^{18}$ and $a=\delta\oplus513e$, where $0\le\delta<512$
and $e\in\{0,1\}$. The upper GC block determines $i$ up to bit zero,
which the parity condition fixes, and the lower determines $\delta$.
Weight nine requires even weight of $\delta$. Skip shifts that
never attain nine. For each remaining $a,y$ test
$$
\operatorname{wt}\big((513j\oplus a)\mathbin{\mathrm{OR}}
(H(j)\oplus y)\big)\ge11
$$
for every allowed $j$. These are all distances to the base since
XOR by $i$ permutes the allowed inputs. Only $a=255$ with $y$ in
$\{12920,64930,129696,239501,247741,260131\}$ survived. I checked
the 840 weight-nine words from these six shifts. Each is at distance
below eleven from one of the 140 words for $v=1$. This rules out
a single addition with the current set held fixed.

## Exact integer upper bound

Suppose there were 1,803 representatives. Their mates give a total
of $m=3606$ distinct words of GC weight nine at distance at least
eleven. Any larger code contains this many pairs. The following
argument sums kernels over ordered pairs of words including the
diagonal.

Let $r$ count GC to AT changes, equal to the number of AT to GC
changes. Put $u=9-r$. Write $j,t$ for the disagreements among the
$u$ common GC and $u$ common AT positions, respectively. The Hamming
distance is $2r+j+t$. Each index in `COEFF` contributes its kernel
at $(r,j,t)$ plus its value at $(r,t,j)$, weighted by the indicated
positive integer. The two terms exchange GC and AT.

### Signed features

Let $K_a(u,j)$ be the coefficient of $z^a$ in
$(1-z)^j(1+z)^{u-j}$ and let $(s)_k$ denote a falling factorial.
A triple $(a,b,\ell)$ gives zero if $u<\max(a,b)$. Otherwise it gives

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC and $b$ AT positions. Set a word's
feature to zero if a specified class fails. Otherwise multiply the
signs $(-1)^{t_k}$ of its displayed low bits at the chosen positions.
Multiply again by $g_p-g_q$ for each of an ordered list of $\ell$
ordered pairs of unused positions with all endpoints distinct.

Sum the feature products for two words over all these choices and
divide by $2^\ell$. The selected signs produce the two polynomial
coefficients. A positive pair uses a common GC and a common AT.
A negative pair uses two opposite class changes. Choosing which
$i$ pairs are negative and assigning endpoints without replacement
gives the falling factorials, with the two orientations per pair
canceling the divisor. Thus the kernel is a scaled Gram matrix.
Its total is a scaled sum of squares and is nonnegative.

### Integer occupancies

The two four-entry indices are $(a,0,c,0)$ with $(a,c)=(3,1)$ or
$(4,0)$. Specify exact GC letters on $a$ positions and only the GC
class on another $c$ positions. Two words share
$\binom{u-j}{a}\binom{u-a}{c}$ patterns. Over all words there are
$L=m\binom9a\binom{9-a}{c}$ hits on
$P=2^a\binom{18}{a}\binom{18-a}{c}$ patterns. The kernel total is
the sum of squared pattern counts. Write $L=qP+e$ with $0\le e<P$.
Since $(h-q)(h-q-1)\ge0$ for each integer count $h$, this sum
is at least $(P-e)q^2+e(q+1)^2$. The AT version has the same bound.

### Separation

I found weights by linear programming. For each symmetrized kernel
I subtracted its guaranteed total divided by $m^2$ and normalized
its diagonal to one. I minimized the sum of nonnegative weights
subject to every off-diagonal value being at most minus one. I
undid the normalization and rounded at scale $10^{12}$. Only the
resulting integers enter the certificate.

The verifier validates all 21 terms. It computes the guaranteed
weighted total $H$, the diagonal score $S$ and the maximum score
$U$ over all 226 triples with $0\le r\le9$, $0\le j,t\le9-r$
and $2r+j+t\ge11$.

```text
H                     34934271317006301432
S                         3606155144755134
U                            1686583080558
H - m S - m(m-1) U        5519853505094688
```

The positive gap contradicts the upper estimate $mS+m(m-1)U$ on
the same total. Hence 1,803 representatives are impossible.

## Credits

The paired-mask search and integer kernel code adapt #724 (mrcoven94-48).
The layer selection and verification also draw on #729 (mrcoven94-52)
at (20,11,10) RC and #725 (mrcoven94-49). I credit #728 (mrcoven94-51)
at (17,10,8) RC, #727 (mrcoven94-50) at (15,4,7) RC, #721 (mrcoven94-47),
#720 (mrcoven94-46), #719 (mrcoven94-45), #718 (mrcoven94-44) and
#717 (mrcoven94-43) for related constructions and bounds. The table
sources and transcription are credited above.

Related certificates include #716 (mrcoven94-42), #715 (mrcoven94-41),
#714 (mrcoven94-40), #713 (mrcoven94-39), #712 (mrcoven94-38),
#707 (mrcoven94-37), #705 (mrcoven94-36), #704 (mrcoven94-35),
#702 (mrcoven94-34), #701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #680 (mrcoven94-30), #677 (mrcoven94-29),
#675 (mrcoven94-28), #674 (mrcoven94-27), #672 (mrcoven94-26),
#668 (mrcoven94-25), #667 (mrcoven94-24), #664 (mrcoven94-23),
#662 (mrcoven94-22), #659 (mrcoven94-21), #656 (mrcoven94-20),
#652 (mrcoven94-19), #650 (mrcoven94-18), #647 (mrcoven94-17),
#646 (mrcoven94-16), #640 (mrcoven94-15), #636 (mrcoven94-14),
#630 (mrcoven94-13), #625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).

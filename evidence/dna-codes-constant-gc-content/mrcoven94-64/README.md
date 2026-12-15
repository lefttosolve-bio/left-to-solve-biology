# 416 ordinary constant-GC words at length 18 and distance 11

$$
416 \le A_4^{\mathrm{GC}}(18,11,9) \le 3597.
$$

The 416 words improve the first Gaborit–King table by 134 words
(47.52%). They also exceed twice the 2012 reverse-complement entry
by 150 words (56.39%) and twice the 198 representatives in
[#733](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/733)
by 20 words (5.05%). This submission claims one ordinary table entry.
There is no reverse-complement constraint. The exact maximum remains open.

The lower bound comes from a 512-word additive code. A parity check
on six of nine pairs lets 416 words survive the GC filter. The upper
bound combines an integer association-scheme dual with occupancy
inequalities and a binary rank bound on the number of pairs that
must score below the dual maximum.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The first JSON
line contains `table`, `n`, `d`, `w`, the literal list in `words`,
the distance histogram indexed from zero and the upper certificate
totals. The second line matches `claim.json` byte for byte. No other
file, network connection or solver is needed. The verifier uses
standard-library integer arithmetic and exits 1 if assertions are off.

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 11 | 15,888 |
| 12 | 12,752 |
| 13 | 15,888 |
| 14 | 13,392 |
| 15 | 16,016 |
| 16 | 4,992 |
| 17 | 6,864 |
| 18 | 528 |
| Total | 86,320 |

With only `run.py` mounted read-only in the offline image
`lts-biology-run:ba0c7bb96b07`, the prescribed one-CPU run took
1.51 seconds including startup and printed 9,172 bytes. A repeat
under Python 3.12.16 using `resource.getrusage` took 1.12 seconds
and measured 11,648 KiB peak process RSS. Both outputs agreed with
the local run. The `-O` and `-OO` runs each exited 1 with empty stdout.

A separate audit read the output, assigned each letter one bit in a
four-bit field, and counted shared bits to reproduce the histogram.
It recomputed the dual by multiplying sign polynomials and recursing
on the first contrast pair. It obtained the same positive gap.

## Comparison across the eligible distances

I ranked the constructions I found by percentage gain over the
largest published comparison $B$ in each row. I required a strict
improvement over twice every matching open RC submission as well.
Doubling is valid because the RC condition separates the code from
its reflected complements, and reflection with complementation
preserves distances and GC count. For published tables that allow
other weights, I used the reported maximum as a conservative benchmark.

The final column is the smallest size that would exceed both the
open comparison and the selected ratio $416/282$. No other cell is claimed.

| $d$ | First table | Twice ASP | Twice survey RC | Twice open RC | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 210,862,080 | 89,866,368 | 89,866,368 | 267,501,568 (#656) | 311,058,955 |
| 4 | 26,357,760 | 22,532,224 | 22,464,576 | 50,012,160 (#659) | 50,012,161 |
| 5 | 5,601,024 | 1,399,248 | 1,399,248 | 4,292,096 (#646) | 8,262,504 |
| 6 | 1,400,704 | 1,399,248 | 1,477,544 | 1,562,880 (#675) | 2,179,640 |
| 7 | 97,520 | 87,264 | 87,264 | 114,276 (#672) | 143,860 |
| 8 | 87,516 | 21,816 | 87,264 | 51,480 (#598) | 129,102 |
| 9 | 5,508 | 5,382 | 5,382 | 6,400 (#704) | 8,126 |
| 11 | 282 | 266 | 266 | 396 (#733) | 417 |
| 12 | 180 | 98 | 98 | 144 (#583) | 266 |
| 13 | 46 | 42 | 42 | none | 68 |

I read the first [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Its superscript x credits [Smith, Aboluion, Montemanni and Perkins
(SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
I used [Mikhail Levit's comparison of the transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
for the numeric entries of [Aboluion, Smith and Perkins (ASP, 2012)](https://doi.org/10.1016/j.disc.2011.11.021).
The comparison reports 137 ties with the second King table and
33 increases, with no decreases or missing cells. At length 18 the
increases run from distance three through nine.

[Table XI of The Art of DNA Strings by Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10)
classifies types of bounds, including those for ordinary GC. It has
no numerical ordinary entries. For an additional comparison I doubled
the GC and RC entries of [Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12)
as printed, even where they differ from ASP. Table XIV omits the GC
constraint.

I checked the sizes, distinctness, lengths, alphabets and weights
of all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Their lengths range from seven to sixteen. On December 14, 2026 I
checked paths for all 659 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #744 and inspected the 71 matching submission READMEs. The
64 credited below and #60, #98, #302, #371, #396, #455 and #480
cover all matches. None claims an ordinary cell in the table above.

### Search limits

The [verification note](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
calls for an explicit list. At distances three through eight, even
87,516 unquoted length-18 strings require 1,575,288 bytes. I screened
those distances out for literal output.

At distance nine I checked the two-block parent in #704 and the
[stored linear generator at CodeTables](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=7).
Both parents have 16,384 words and minimum distance nine. I checked
all $3^{18}$ assignments of one nonzero binary form per letter position.
The projected ranks were at least twelve and eleven respectively.
For constant total parity I checked all offset classes by the transform
below. Both parents peaked at 6,400.

For variable parity, the odd half projects uniformly to an affine
space of dimension at least ten. On it, $\binom{\mathrm{wt}(g)}2$
modulo two is the quadratic function $\sum_{i<j}g_i g_j$. Its
polar form on even directions is the binary dot product. This
cannot vanish identically since a self-orthogonal subspace in 18
bits has dimension at most nine. Take two directions where the
polar form is one. In every coset of their span the four function
values sum to one modulo two. At most three can vanish, as required
for weight nine. Thus at most $8192\cdot3/4=6144$ words survive.

At distance twelve, a trial with all even nine-bit inputs $i$, GC
mask $513i\oplus511$ and low mask given by the XOR of the rows
selected by $i$ gave 256 words, a 42.22% gain over 180. The rows
were 40102, 76557, 149075, 58162, 87148, 145561, 201620, 173409
and 116938. I checked the minimum over all pairs.

At distance thirteen an additive parent with that minimum distance
has at most 64 words, short of 68. Otherwise take seven independent
binary generators. Encoding each letter $(a,b)$ as $(a,b,a+b)$
over the binary field doubles every distance. The 127 nonzero
words have even weight at least 26 and average at most
$54\cdot64/127<28$. Choose a word of weight 26 and project onto
its 28 zero coordinates. A word outside its span and the sum of
that word with the chosen word have combined weight at least 52.
Their contributions on the deleted coordinates sum to 26. Thus
the projection has weight at least 13 outside a one-dimensional
kernel. This contradicts the [Baumert–McEliece upper bound of
12 at binary length 28 and dimension six](https://www.codetables.de/BKLC/BKLC.php?q=2&n=28&k=6).

These comparisons rank the trials and families considered. They
do not prove that no other construction can achieve a larger gain.

## Construction for distance eleven

Use bits numbered from zero. The GC bit $g_j$ and low bit $t_j$
give letter $2g_j+t_j$ in zero-based ATCG order. Let $H(i)$ be
the XOR of the entries of `ROWS` selected by the nine bits of $i$.

```text
80074 156564 54625 49714 70700 141337 206477 183571 105062
```

Take all $0\le i<512$ of even parity on bits 0 through 5 and
$v\in\{0,1\}$. Use bitwise XOR in

$$
g=513i\oplus(63v)\oplus1022,\qquad
t=H(i)\oplus(233471v).
$$

There are 256 choices of $i$. Since $513i$ repeats $i$ twice
and $1022=511\oplus513$, each pair $(j,9+j)$ has opposite GC
bits when $v=0$. All 256 words have weight nine. When $v=1$,
the first six pairs have equal bits and the last three are still
split. The equal pairs take the first six bits of $i\oplus1$,
which range over all odd-parity patterns. Three of those six
bits must be one. This contributes $2^3\binom63=160$ words.
The two other weights, five and thirteen, occur 48 times each.

I adapted the paired masks of #733, changing the parity check from
eight pairs to six. The offset flips the first pair so that an odd
number of the six equal pairs can be GC. I searched the low-bit map
by simulated annealing with simultaneous three-cycles on indices
$(0,1,2)$, $(3,4,5)$ and $(6,7,8)$ in each block. I flipped orbits of
matrix entries, penalizing a deficit $s$ below eleven by $s(s+1)/2$
on nonzero differences. Only the displayed constants enter the proof.

Removing the common offset leaves an additive parent. The program
checks all 511 nonzero differences from zero by counting bits of
$g\lor t$ before translation. It then constructs the literal strings
and checks every retained length, letter, weight and distinctness.
It compares all 86,320 unordered pairs character by character.

### Further checks outside the verifier

For each parent projection I chose one of the three nonzero linear
forms on the two bits of each letter. With arbitrary offsets this
covers all assignments of two letters to the GC class at each
position. A nonzero XOR of the 18 forms on the input space allows
only half the parent to have odd weight. Otherwise let $V$ be the
projected binary span and $k$ the binary input dimension. The
number of inputs at weight nine after offset $s$ is

$$
2^{k-18}\sum_{z\in V^\perp}(-1)^{z\cdot s}
[x^9](1-x)^{|z|}(1+x)^{18-|z|}.
$$

This follows by expanding the indicator of $V+s$ in binary
characters and accounting for the common fiber size. A Walsh
transform enumerates the offset classes. For the distance-eleven
parent 756,357 assignments passed the parity test. The maximum
over their 387,811,328 offset classes was 416.

I also tested single-word additions with the chosen set held fixed.
Write a candidate as a translate of a $v=0$ word by masks
$(a,y)$ with $a=\delta\oplus513b$, $0\le\delta<512$ and $b$
a bit. This parametrization is unique because the upper nine GC
bits fix $i$ except for bit zero, which the parity check determines.
Only even-weight $\delta$ can preserve odd total weight. For every
such $a$ and every 18-bit $y$, testing all 256 differences against
the unshifted base suffices by linearity. The surviving translates
gave 7,230 weight-nine candidates. Each failed a distance check
against the 160 retained words with $v=1$. Neither search is needed
to certify the interval.

## Upper bound for arbitrary codes

Suppose a code contains at least $m=3598$ words and keep exactly
$m$. All kernel totals count ordered pairs including the diagonal.
Let $r$ count GC-to-AT changes. There are also $r$ AT-to-GC changes.
Each class has $u=9-r$ common positions. Let $j,t$ count disagreements
in common GC and common AT positions respectively. The distance is
$h=2r+j+t$. The score sums each kernel at $(r,j,t)$ and $(r,t,j)$
with its positive integer multiplier in `COEFF`. The exchange of
classes preserves all bounds.

### Positive semidefinite kernels

For a triple $(a,b,\ell)$ put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$
and write $(s)_k$ for a falling factorial. Use zero for
$u<\max(a,b)$ and otherwise use

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Select disjoint sets of $a$ GC and $b$ AT positions. A word has
feature zero if any requested class fails. Otherwise multiply the
signs of its low bits at those positions. Also multiply by
$g_p-g_q$ for each of a list of $\ell$ ordered pairs of unused
positions, all endpoints distinct. Sum products of two words'
features over all choices and divide by $2^\ell$.

The selected signs produce the two polynomial coefficients. A
positive contrast product uses a common GC and a common AT position.
A negative product uses opposite class changes. Choose which $i$
pairs are negative and assign endpoints without replacement. The
orientations cancel the divisor. This gives the displayed kernel
as a scaled Gram matrix, so its total is nonnegative.

### Occupancy inequalities

The quadruples $(a,0,p,0)$ specify exact GC letters at $a$ positions
and GC membership at another $p$. Two words share
$\binom{u-j}{a}\binom{u-a}{p}$ patterns. The total counts squared
occupancies over $P=2^a\binom{18}{a}\binom{18-a}{p}$ patterns
with $L=m\binom9a\binom{9-a}{p}$ hits. Write $L=qP+e$,
$0\le e<P$. Each integer occupancy $v$ satisfies
$(v-q)(v-q-1)\ge0$, so the total is at least
$(P-e)q^2+e(q+1)^2$. The AT version has the same lower bound.

I used an LP to identify active terms, then solved the equal-score
equations over the rationals and cleared denominators. The verifier
checks all 19 Gram terms and two occupancy terms directly. The
weighted total is at least $H=300288564550840320$. Evaluating the
diagonal and all 226 allowed off-diagonal triples gives these scores.

| Distance | Score |
| --- | ---: |
| 0 | 31,137,212,695,680 |
| 11, 14, 15, 18 | 14,562,737,280 |
| 12, 17 | −12,383,280,000 |
| 13, 16 | −407,272,320 |

### Why some pairs must lose score

Over $\mathbb F_2$ form the matrix
$R_{xy}=1+\binom{d_H(x,y)}2\pmod2$.
Its diagonal is one. Among allowed off-diagonal distances its
ones occur exactly at 12, 13, 16 and 17. Call these exceptional
pairs. Each loses at least $P_0=14970009600$ relative to the
peak $U=14562737280$.

For bits $(a,b)$ and $(c,d)$, the mismatch indicator in this
field is $e=(a+c)+(b+d)+(a+c)(b+d)$. The verifier checks the
16 inputs and expands $1+\sum_{i<j}e_i e_j$ as a matrix of
coefficients of left and right bit monomials. XOR elimination
gives rank 704. Evaluating monomials at any list of words
multiplies the coefficient matrix on the left and right, so
$\operatorname{rank} R\le704$.

One can also bound the rank by hand. Write
$e_i=f_i(x)+f_i(y)+b_i(x,y)$ with $f(a,b)=a+b+ab$ and
$b_i=ad+bc$. The two one-sided sums absorb the constant and have
combined rank at most two. Products $f_i(x)f_j(y)$ together
have rank at most 18. Mixed terms with one $b_j$ and one $f_i$
use at most 36 single bits on one side in each orientation.
Each $b_i b_j$ has rank at most four. The sum is at most
$2+18+72+4\binom{18}2=704$.

Let $B$ count ordered exceptional pairs off the diagonal and let
$d_x$ be their count in row $x$. In a uniformly random ordering
keep each word that precedes all its exceptional neighbors.
The retained principal submatrix is an identity, hence has size
at most 704. Cauchy–Schwarz gives

$$
704\ge\sum_x\frac{1}{1+d_x}\ge\frac{m^2}{m+B}.
$$

Thus $B\ge\lceil m^2/704\rceil-m=14791$. With diagonal score
$S=31137212695680$, the total is at most

$$
mS+m(m-1)U-14791P_0=300281303121246720.
$$

This falls short of $H$ by **7,261,429,593,600**. The contradiction
excludes 3,598 words, and every larger code contains a subset of
that size. The upper proof uses no symmetry or additivity assumption
on the hypothetical code.

## Credits

I used the additive layer and integer verification ideas of #734,
the paired construction of #733, and the projection and dual methods
of #740. The search and comparisons also draw on #739 at (17,8,8)
RC, #738 and #704. The following list credits the related submissions
by PR and evidence directory, including #740 at (20,12,10) RC.

#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61), #741 (mrcoven94-60),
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

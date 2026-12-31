# 13,500 ordinary constant-GC words at (19, 9, 9)

$$
\boxed{13500\le A_4^{\mathrm{GC}}(19,9,9)\le360394}
$$

The construction gains 6,462 words (+91.82%) over the first Gaborit–King
table and 6,144 words (+83.52%) over twice the Aboluion–Smith–Perkins
entry. It exceeds the stronger comparison from doubling
[#712](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/712)
by 568 words (+4.39%). This is one ordinary GC claim. The code has no
reverse-complement requirement. Its size is a lower bound and the
maximum remains open.

## Running the certificate

Run `python -I run.py` with Python 3.12. The first JSON line contains
the parameters, all 13,500 sorted literal strings in `words`, the
unordered distance counts indexed from zero and the upper certificate.
The last line matches `claim.json` byte for byte.

```json
{"interval": ["13500", "360394"]}
```

With just `run.py` mounted in the prescribed read-only offline
`lts-biology-run:ba0c7bb96b07` container on one CPU, this took 2.245
seconds including startup and produced 297,608 bytes. A repeat under
Python 3.12.16 gave identical stdout and 21,448 KiB peak process RSS
according to `resource.getrusage`. Both `-O` and `-OO` exited 1 with
empty stdout. The program uses only the standard library and integer
arithmetic. It makes no solver calls.

## Constructing the words

Take the first fourteen mask pairs in `ROWS` from the span of #712.
Add the fifteenth pair $(0,262143)$. For each of the 32,768 subsets,
let $(x,y)$ be its bitwise XOR sum and let $c$ indicate selection of
the last pair. On the first 18 positions set

$$
g=(x\mathbin{\&}U)\oplus(y\mathbin{\&}V)\oplus S,\qquad
t=(x\mathbin{\&}V)\oplus(y\mathbin{\&}\neg V)
$$

with $(U,V,S)=(187099, 75044, 1007)$. Read both masks from the least significant
bit up. Decode $2g_j+t_j$ in the alphabet ATCG numbered from zero
and append digit $c$ in that alphabet. Thus each high bit records
membership in the GC class. Retain weight nine. Exactly 6,400
strings end in A and 6,400 in T.

The coordinate map before translation is invertible since at least
one of the two selection bits is set at every position. With $V_j=1$
the low bit recovers $x_j$, and the high bit then recovers $y_j$.
With $V_j=0$ the map leaves both bits unchanged. Translation by $S$
preserves distance. The verifier checks every nonzero parent
difference by counting the set bits of $x\lor y$ and adding $c$.

The key choice is which binary linear form represents GC at each
position. I tried $x_j,y_j,x_j\oplus y_j$ independently at all 18
positions, requiring even total parity before adding the shift.
For each such projection I computed parity checks of its image by
binary elimination. Counting weight-nine masks by their parity-check
values gives the number in each translate, before multiplying by the
size of the projection kernel. This found a 12,800-word starting set,
compared with 12,320 under the original projection of #712.

### Exchanges

For each weight-eight mask on the first 18 positions, I searched
for low masks compatible with all but at most one starting word.
Appending C or G guarantees a mismatch at the last position, so
an outside distance of eight suffices. I reduced the search by low
mask translations that preserve the outside set. For each prefix,
a 64-bit set tracks allowed six-bit suffixes. A second set tracks
suffixes that still work if one conflict is allowed. The four
low-mask translations are 0, 122227, 190365 and 211694. After
restoring these translations the search found 828 outside words
with no conflict and 10,224 with one. Each has two possible endings.

I made one graph vertex per word, treating the two new endings
independently. Edges join words closer than nine. Starting with the
12,800 original vertices, I used greedy insertions, local exchanges
and randomized changes to the independent set. The final lists
`REMOVE` and `ADD` give the two 18-bit masks and final digit of each
changed word. They yield $12800-286+986=13500$. All search choices
are dispensable for checking this result.

### Checking every pair

The verifier checks distinctness, length 19, alphabet and GC count
on the resulting literal strings. For each string, it compares
all 19 letters to those of every earlier string. Bit $k$ in a
position and letter mask represents earlier string $k$. Each bit
of a selected mask is one for an agreement.

At each binary place, three such masks reduce to their XOR and
their majority. The XOR stays at the current place and the majority
moves to the next one. Two remaining masks use XOR and AND. This
adds all 19 indicators independently for every earlier string,
with no carries between comparisons. For agreement bits $a,b,c,d,e$
of weights $1,2,4,8,16$, the mask $e\lor(d\land(c\lor(a\land b)))$
detects all counts above ten. It must vanish. The verifier also
partitions the comparisons by exact distance and checks each row
total. A separate C++ audit packed the printed letters into two-bit
fields and directly reproduced all 91,118,250 unordered comparisons.

| Distance | Pairs |
| ---: | ---: |
| 9 | 1,219,656 |
| 10 | 2,860,544 |
| 11 | 4,479,702 |
| 12 | 9,542,010 |
| 13 | 14,994,186 |
| 14 | 19,287,080 |
| 15 | 17,698,709 |
| 16 | 12,218,188 |
| 17 | 6,513,779 |
| 18 | 1,907,391 |
| 19 | 397,005 |

## Upper bound for arbitrary ordinary codes

Suppose a code has at least 360,395 words. Keep exactly $m=360395$.
The integer coefficients come from [the #712 verifier](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/d490f69eae863a23bbc5a295519c94f34aa1a862/evidence/dna-codes-constant-gc-content/mrcoven94-38/run.py). Here the proof evaluates
the dual directly at an odd ordinary code size, recomputing all
occupancy floors. It needs no pairing assumption. All sums count
ordered word pairs including the diagonal.

For a pair let $r$ positions change from GC to AT. Equally many
change from AT to GC. Let $u=9-r$ and $v=10-r$ be the counts of
common GC and common AT positions. Denote the disagreements within
them by $j,t$ respectively. The distance is $2r+j+t$.

### Association-scheme positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(s)_k$ for the
falling factorial. Each triple $(a,b,\ell)$ in `COEFF` specifies

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Use zero if $a>u$ or $b>v$. To see positivity, choose disjoint
sets of $a$ GC and $b$ AT positions. A feature vanishes for words
with any wrong chosen class. Otherwise take the product of the
signs of the selected low bits, using $(-1)^{t_p}$ at position $p$.
On the remaining positions choose an ordered list of $\ell$ disjoint
ordered pairs. Multiply the feature by $g_p-g_q$ for each pair $(p,q)$.

In the Gram matrix, summing over selected signs gives the two
$K$ factors. A positive pair contribution joins a common GC to a
common AT. A negative contribution joins changes in opposite
directions. Choose the $i$ negatives and assign distinct endpoints
of each type. This yields the falling factorials and a factor
$2^\ell$ for orientations. Dividing the Gram matrix by this factor
gives exactly the displayed kernel. Its total is nonnegative.

### Integer occupancy kernels

A quadruple $(a,b,c,f)$ fixes exact letters at $a$ GC and $b$ AT
positions and fixes only classes at another $c$ GC and $f$ AT
positions. The number of shared patterns is

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{f},
$$

again zero when $a>u$ or $b>v$. There are

$$
B=2^{a+b}\binom{19}a\binom{19-a}b\binom{19-a-b}c\binom{19-a-b-c}f,
\qquad H=m\binom9a\binom{10}b\binom{9-a}c\binom{10-b}f
$$

bins and hits respectively. This kernel sums to the sum of squared
bin occupancies. Write $H=qB+s$ with $0\le s<B$. Summing the
integer inequality $(z-q)(z-q-1)\ge0$ over occupancies $z$ gives
a floor of $(B-s)q^2+s(q+1)^2$.

### Contradiction

Let $F$ be the weighted sum of the 199 Gram and five occupancy
kernels, and $L$ the weighted sum of the five floors. All weights
are positive integers. The program checks their indices and evaluates
the diagonal $F_0=F(0,0,0)$ and the maximum $F_*$ over all 345
triples with $0\le r\le9$, $0\le j\le9-r$, $0\le t\le10-r$
and $2r+j+t\ge9$. Thus the total is at least $L$ and at most
$mF_0+m(m-1)F_*$. Yet exact evaluation gives

$$
L-mF_0-m(m-1)F_*=38625293879704943970530524390819801071616>0.
$$

This excludes 360,395 words. An independent check using polynomial
multiplication for signs and unordered endpoint matchings for the
contrast factors reproduced the gap.

## Comparison and scope

I screened the eight eligible ordinary length-19, weight-nine cells.
For the published comparisons I retained reported maxima even where a
source permits other weights. A reverse-complement code gives an
ordinary code twice as large by adjoining all mates. The operation
preserves weight and distances, and the RC condition separates the
two halves. I required strict improvement over the doubled open
claim as well as both published comparisons.

| Distance | First table | Twice ASP | Twice survey GC,RC | Twice open RC | Best trial here |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 94,595,072 | 47,295,520 | 47,295,520 | 189,505,536 (#630) | output limit |
| 5 | 22,404,096 | 2,955,592 | 1,477,544 | 19,397,632 (#619) | output limit |
| 6 | 5,922,048 | 1,477,544 | 1,477,544 | 4,708,832 (#640) | output limit |
| 7 | 370,128 | 184,504 | 184,504 | 300,650 (#674) | output limit |
| 8 | 92,378 | 23,084 | 23,084 | 72,644 (#609) | output limit |
| 9 | 7,038 | 7,356 | 7,356 | 12,932 (#712) | 13,500 |
| 11 | 615 | 570 | 570 | none | 582 |
| 13 | 83 | 78 | 78 | none | 72 |

The [problem](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
asks for explicit strings. Even 92,378 bare strings use 1,755,182
letter bytes, beyond the 950,000-byte limit. For distance eleven
I used the parent of #746 with GC offset 1022 and final A, then
another copy with additional mask shifts $(990,102596)$ and final
T, filtering both for weight nine. For thirteen I appended A to
the two translated seed families of #751. I checked the distances
of both trials directly. Nine gave the largest percentage gain
found. This comparison makes no claim of optimality over all
possible searches.

### Sources

The [Gaborit–King first table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
incorporates [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
against the second King table. It reports 137 ties, 33 increases
and no missing cells or decreases. At length 19 the increases are
at distances five through eight. The distance-nine entry stays 3,678.

In Limbachiya, Rao and Gupta's The Art of DNA Strings,
[Table XI](https://arxiv.org/pdf/1607.00266#page=10) catalogues types
of bounds without numeric ordinary cells.
[Table XII](https://arxiv.org/pdf/1607.00266#page=12) and
[Table XIII](https://arxiv.org/pdf/1607.00266#page=13) report GC,RC
values. I used the printed numbers, including the difference from
ASP at distance five.

I checked all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, distinctness, length, alphabet, weight and distances,
including reflected complements for the 22 RC entries. Their
lengths range from seven through sixteen.

On December 14, 2026 I checked the changed paths of 675 open
[Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #761. I reviewed the 83 matching submission READMEs,
including #60, #98, #302, #371, #396, #455, #480 and #760. None claimed
an eligible ordinary cell.

## Credits

The span, search for extra words and integer dual build on
[#712 (mrcoven94-38)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/712).
I used the verification and comparison methods of #759 (mrcoven94-73)
at (19,14,9) and
[#753 (mrcoven94-69)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/753).
Related work includes #758 (mrcoven94-72) at (20,9,10),
#756 (mrcoven94-71), #754 (mrcoven94-70),
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65), #746 (mrcoven94-64),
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

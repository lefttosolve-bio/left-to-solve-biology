# 1,888 ordinary constant-GC words at (17, 9, 8)

$$
1{,}888 \le A_4^{\mathrm{GC}}(17,9,8) \le 29{,}057.
$$

This is a single first-table claim. Each word has length 17 and exactly
eight letters in $\{C,G\}$. The minimum Hamming distance is nine.
There is no reverse-complement constraint. The exact maximum is open.

| Comparison | Size | Added words | Increase |
| --- | ---: | ---: | ---: |
| Gaborit–King, ordinary GC | 1,530 | 358 | 23.40% |
| Twice Aboluion–Smith–Perkins | 1,158 | 730 | 63.04% |
| Twice the 880 representatives in [PR #719](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/719) | 1,760 | 128 | 7.27% |

## Reproduce the certificate

Run `python -I run.py` using Python 3.12. The program needs no input or
other files. It uses the standard library and integer arithmetic. The
first JSON line gives the table, parameters, literal sorted list in
`words`, pair histogram indexed by distance and upper certificate totals.
The last line matches `claim.json` exactly.

```json
{"interval": ["1888", "29057"]}
```

With only `run.py` mounted read-only in the offline one-CPU Docker image
`lts-biology-run:ba0c7bb96b07`, the prescribed command took 1.210 seconds
including startup and emitted 38,245 bytes. A second run with the same
limits under Python 3.12.16 measured 12,288 KiB peak process RSS with
`resource.getrusage` and gave identical output. Both `-O` and `-OO`
exited 1 with empty stdout.

## Lower bound

Use two 17-bit masks $(g,t)$. Read bit zero first, with letter
$2g_i+t_i$ in zero-based ATCG order. Thus $g$ marks GC positions.
The twelve rows in `ROWS` generate all 4,096 binary sums under XOR.
The verifier checks the size and minimum nonzero symbol weight nine.
Indeed the number of nonzero letters of a difference of mask pairs
is the population count of the bitwise OR of its two planes. Every
difference of distinct sums is another nonzero sum.

Translate each high mask by XOR with 6,144, leaving the low mask
unchanged. The translation preserves distances. The GC weights are

| Weight | 2 | 4 | 6 | 8 | 10 | 12 | 14 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Words | 8 | 208 | 536 | 1,888 | 952 | 464 | 40 |

Keep weight eight. The verifier checks uniqueness, length, alphabet
and weight directly on the output strings. To check every unordered
pair it encodes each letter with one set bit in its own four-bit
field. The XOR has two set bits per disagreement, so half its bit
count is the Hamming distance. An independent audit compared all
1,781,328 pairs character by character and obtained the same counts.

| Distance | Pairs |
| ---: | ---: |
| 9 | 84,592 |
| 10 | 152,912 |
| 11 | 188,688 |
| 12 | 328,416 |
| 13 | 392,640 |
| 14 | 344,848 |
| 15 | 200,080 |
| 16 | 76,944 |
| 17 | 12,208 |

### Finding the generator

I adapted the two-block construction of #719. Here all six independent
block directions get their own offsets. Two of the six also supply the
last digit. This lets the two blocks differ by any member of the full
six-dimensional space.

Pack eight digits into an integer with digit $i$ in bits $2i,2i+1$.
Write $U$ for the XOR span of 37441, 64258, 30596, 14920, 5584 and
35552. Begin with six rows $(a,a,0)$ for these six generators. The
first two entries are blocks and the last entry is digit 16. For each
row of the table append $(x\oplus u,x,z)$.

| $u$ | $x$ | $z$ |
| ---: | ---: | ---: |
| 19916 | 517 | 0 |
| 9359 | 213 | 0 |
| 40752 | 404 | 0 |
| 61461 | 653 | 0 |
| 37441 | 712 | 1 |
| 30596 | 242 | 2 |

The six $u$ values form a basis of $U$. I searched over block spaces
of minimum nonzero digit weight five, choosing the four-dimensional
subspace with last digit zero first. For each candidate $u$ and
offset $x$ modulo $U$ I tabulated

$$
F(u,x)=\min_{a\in U}\bigl(\operatorname{wt}(a\oplus x)
                  +\operatorname{wt}(a\oplus x\oplus u)\bigr).
$$

Here weight counts nonzero digits. For every nonempty sum of the
first four directions I required $F\ge9$. For each remaining direction
I retained offsets giving $F\ge8$ after addition of any of the first
sixteen sums, including zero. I tested the sum of the two remaining
directions the same way. Its last digit is three. Thus all three
nonzero last digits supply the additional difference needed.

On each block use forms $f=(2,3,3,1,3,3,1,2)$ and use form 2 on the
last digit. At digit $q$, the GC bit is the parity of the bitwise AND
of $q$ and its form. The low plane takes the high bit of $q$ for
form 1 and the low bit otherwise. This invertible relabeling gives
`ROWS` before translation. I tested forms giving even total GC parity
and searched the cosets of the projected binary span for a large
weight-eight layer. I screened 9,321 generator records of this form
using the same GC form at corresponding positions in the two blocks.
These records may include equivalent codes. The winning projection
has binary rank ten, so 472 masks of weight eight give four words each.
None of this search is needed at verification time.

## Choosing the cell

I screened the following length-17, weight-eight rows. The comparison
for ranking was the largest of the four numerical benchmarks in
each row. An RC family doubles to an ordinary one by adjoining its
reverse complements. The RC condition includes self comparisons,
separates the two halves and supplies all cross distances. Within
each half the distances agree because reverse complementation is an
isometry. I kept published maxima over weights as conservative
thresholds even when the weight could vary.

| Distance | Ordinary GK | Twice ASP | Twice survey RC | Twice open RC | Best trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 26,357,760 | 13,174,400 | 13,174,400 | 15,057,920 (#680) | output limit |
| 5 | 1,555,840 | 195,040 | 195,040 | 1,276,224 (#614) | output limit |
| 6 | 390,080 | 194,900 | 194,900 | 309,152 (#664) | output limit |
| 7 | 48,620 | 25,728 | 25,728 | 51,760 (#662) | output limit |
| 8 | 24,310 | 12,120 | 12,120 | 12,278 (#739) | 24,310 |
| 9 | 1,530 | 1,158 | 1,158 | 1,760 (#719) | 1,888 |
| 12 | 123 | 60 | 60 | none | 123 |

The [problem contract](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
asks for an explicit list. A compact JSON array of 51,761 length-17
strings takes 1,035,221 bytes, exceeding 950,000 even without metadata.
This rules out a winning literal JSON list here at distances four
through seven. At eight I tested the cyclic parent of #739 and
shortenings of the [stored length-18 code](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=9).
At twelve I used the elliptic quadric generator described in #749.
In each case I tested binary GC forms with constant total parity
and offsets. The selected gain is the largest I found in these
trials. The search does not prove optimality.

### Tables and overlap

The [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
marks 1,530 with x, crediting [Smith, Aboluion, Montemanni and
Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription to King's RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records 137 ties, 33 increases and no missing cells or decreases.
Of these seven entries, only distance five changed, from 97,450 to
97,520. In [The Art of DNA Strings by Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10),
Table XI classifies bounds by constraint without giving numerical
ordinary GC entries. Tables XII and XIII report the GC and RC sizes
doubled in the survey column.

I checked all 39 entries of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/main/codes.json).
Their lengths range from seven to sixteen. On December 14, 2026
I checked changed paths for 676 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #762 and the 84 matching submission READMEs. I also checked
#763, which claims (16, 5, 8). None claims one of the seven ordinary
cells above.

## Exact upper bound

Suppose a code contains $m=29{,}058$ words, taking a subset if
necessary. All kernel totals sum over ordered pairs including the
diagonal. For a pair let $r$ count positions changing from GC to AT.
The same number change the other way. There are $u=8-r$ common GC
positions and $v=9-r$ common AT positions. Write $j,t$ for the
numbers of unequal letters on these respective sets. The distance
is $2r+j+t$. The verifier enumerates all 235 triples in the ranges
$0\le r\le8$, $0\le j\le u$, $0\le t\le v$ with distance at least nine.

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

I used a numerical linear program to find candidate multipliers.
After subtracting each guaranteed total divided by $m^2$ and
normalizing each diagonal to one, I minimized the sum of nonnegative
coefficients subject to every allowed off-diagonal score being at
most minus one. I reversed the normalization, scaled by $10^{16}$
and rounded. The verification uses only the resulting integers.

The verifier checks the indices and positive multipliers for 111
PSD kernels and five occupancy kernels. For their weighted sum let
$S$ be the diagonal, $U$ the maximum allowed off-diagonal value
and $H$ the sum of the weighted occupancy guarantees.

```text
S                    290573150898852950377
U                         4648025716716053
H               12368314336119537765512256
mS + m(m-1)U    12367980778715337105081084
gap                  333557404200660431172
```

The total must be at least $H$ and at most $mS+m(m-1)U$, contradicting
the positive gap. Thus the size is at most 29,057. I independently
reproduced the totals by multiplying the sign polynomials, recursing
on the first contrast pair and writing the occupancy bound as
$(2q+1)L-q(q+1)P$.

## Credits

The block search builds on #719. The verifier adapts the integer
association-scheme and occupancy checks in #749 and #753. The
tables, survey and owhs data are linked above. Related work includes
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

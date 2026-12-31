# 588 ordinary constant-GC words at (17, 10, 8)

$$
588 \le A_4^{\mathrm{GC}}(17,10,8) \le 5427.
$$

This submission claims one cell in the first table. Every word has
length 17 and eight letters in {C, G}. Of the 172,578 unordered pairs,
42,864 attain the minimum Hamming distance ten. There is no
reverse-complement requirement. The exact maximum remains open.

| Comparison | Previous size | Added | Increase |
| --- | ---: | ---: | ---: |
| Gaborit and King, ordinary GC | 380 | 208 | 54.74% |
| Twice Aboluion, Smith and Perkins | 350 | 238 | 68.00% |
| Twice the 288 representatives in [PR #728](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/728) | 576 | 12 | 2.08% |

## Verification

Run `python -I run.py` with Python 3.12. The program takes no input
and uses only the standard library and integer arithmetic. It checks
both bounds before printing. Its first JSON line gives the table,
parameters, sorted list of literal strings under `words`, histogram
of unordered pairs indexed by distance and upper certificate totals.
The second line matches `claim.json`.

```json
{"interval": ["588", "5427"]}
```

With only `run.py` mounted read-only, the prescribed offline Docker
command in `lts-biology-run:ba0c7bb96b07` took 1.711 seconds including
startup and printed 12,202 bytes. A second run under the same limits
on Python 3.12.16 measured 11,520 KiB peak process RSS using
`resource.getrusage` and produced identical stdout. Both `-O` and
`-OO` exited with status 1 and empty stdout.

An independent check packed the output strings in base four and
recomputed every distance. It also reproduced the upper certificate
using polynomial multiplication, matchings of contrast endpoints
and odd increments of squared occupancies.

## Construction

The starting point is the full 512-word additive parent in
[PR #734, mrcoven94-56](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/734).
The choice to use the full parent matters. Some words outside its
weight-eight layer become eligible after translation.

Write a word as a pair of binary masks $(g,t)$. The letter at position
$i$ has index $2g_i+t_i$ in zero-based `ATCG` order. Read the bits
least significant first. Addition of mask pairs means componentwise
XOR. The symbol weight of $(g,t)$ is the number of set bits in
$g\mathbin{\mathrm{OR}}t$, so the distance between words is the
symbol weight of their sum.

Let $C$ be the span on 16 positions of the first nine rows in
`ROWS`. The last of these is $(0,65535)$. Use the translate
$s=(1094,21147)$ and take the following two sets.

| First sixteen positions | Last letter | Parent size | With eight GC positions |
| --- | --- | ---: | ---: |
| $C$ | A | 512 | 396 |
| $C+s$ | T | 512 | 192 |

Within either set every nonzero difference lies in $C$ and has
weight at least ten. Across the sets every difference in the first
sixteen positions lies in $C+s$ and has weight at least nine.
The final letter supplies one more difference. In the program the
tenth generator is $(1094,21147+2^{16})=(1094,86683)$. It implements
the translation and sets the last letter to T in one step.

The program verifies all 1,024 sums and both minimum weights. It
keeps the 588 words with eight GC positions, checks their length,
alphabet, GC count and distinctness, then compares every pair of
the actual strings character by character.

| Distance | 10 | 12 | 14 | 16 |
| --- | ---: | ---: | ---: | ---: |
| Unordered pairs | 42,864 | 56,448 | 63,888 | 9,378 |

### Finding the translate

There are $4^{16}/512=8,388,608$ cosets. The GC masks of $C$ form a
space of size 256. I visited each 16-bit GC offset in increasing
order, skipping offsets already covered by adding the GC space to
a previous offset. For each of the 256 representatives I tested all
low offsets from 0 through 32,767. The kernel on the low bits is
$\{0,65535\}$, so this visits every coset exactly once. Reject a
coset as soon as any of its 512 members has weight less than nine.
The only survivor had representative $(1094,21147)$.

I separately tested whether the list admits a single additional word.
For each weight-eight mask $g$ and each existing word $(h,u)$,
put $e=g\oplus h$. A low mask $t$ is forbidden if
$|e|+|(t\oplus u)\mathbin{\mathrm{AND}}\neg e|<10$.
For each eight-bit prefix of $t$ I formed the union of forbidden
nine-bit suffixes with bitsets. All $\binom{17}{8}2^{17} =
3,186,360,320$ candidates were covered. This rules out single
additions to this list only. Neither search is needed for verification.

## Comparison across the eight eligible distances

I ranked the trials against the largest comparison in each row.
For an RC code whose condition includes each word against its own
mate, adjoining every reverse complement doubles the size. The two
halves are disjoint, reversal and complementation preserve distance,
and the RC condition supplies the distances across halves. I retained
the doubled comparison even when a source optimizes over GC weights.
The last column is one plus the floor of the comparison times
$588/576$, the size needed to exceed the selected ratio.

| Distance | Ordinary GK | Twice ASP | Twice survey RC | Twice open RC | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 26,357,760 | 13,174,400 | 13,174,400 | 15,057,920 (#680) | 26,906,881 |
| 5 | 1,555,840 | 195,040 | 195,040 | 1,276,224 (#614) | 1,588,254 |
| 6 | 390,080 | 194,900 | 194,900 | 309,152 (#664) | 398,207 |
| 7 | 48,620 | 25,728 | 25,728 | 51,760 (#662) | 52,839 |
| 8 | 24,310 | 12,120 | 12,120 | 12,278 (#739) | 24,817 |
| 9 | 1,530 | 1,158 | 1,158 | 1,760 (#719) | 1,797 |
| 10 | 380 | 350 | 350 | 576 (#728) | 589 |
| 12 | 123 | 60 | 60 | None found | 126 |

The [Gaborit and King tables of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
incorporate [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
The first table credits SAMP at distance nine and a lexicographic
construction at ten. For Table 8 of [Aboluion, Smith and Perkins (ASP, 2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription against the GK RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The only change in these eight rows is 97,450 to 97,520 at distance
five. Table XI in [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10)
classifies bounds by constraint and gives no numerical ordinary GC
row. Tables XII and XIII give the numerical RC comparisons above.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Their lengths range from seven through sixteen. On December 14,
2026 I checked changed paths for 662 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #747 and the 74 matching submission READMEs. None claimed
any of the eight ordinary cells here. PR #744 covers distance eleven,
which was excluded from the search.

At distances four through seven even the smallest winning JSON list
would need 51,761 words. The compact JSON array used here needs
20 bytes per word including delimiters, plus one byte for the array.
That alone exceeds the 950,000-byte limit.

At eight, nine and ten I tested the additive parents of #739, #719
and #728. At twelve I used the quaternary code with columns
$(1,x,y,x^2+xy+\omega y^2)$ for $x,y\in\mathbb F_4$ and
$(0,0,0,1)$, where $\omega^2=\omega+1$. For each parent I considered
the three nonzero binary forms at every position as possible GC
bits. I matched XORs of the first eight and last nine forms to get
constant total parity. For every such assignment I tested translations
using the character sum below, or bounded it by summing absolute values.
The best counts were 24,310, 1,760, 576 and 123, respectively.

For a parent of size $Q$ with projected binary space $P$, the count
at GC shift $s$ is

$$
\frac{Q}{2^{17}}\sum_{y\in P^\perp}(-1)^{y\cdot s}
[z^8](1-z)^{|y|}(1+z)^{17-|y|}.
$$

This follows by expanding the indicator of $P+s$ in binary characters
and counting each projected mask with its multiplicity $Q/|P|$.
At distance nine I repeated the constant-parity search on 1,260
two-block generator records from the search behind #719. This did
not improve 1,760. At distance ten I also fixed
the first seven rows of #734 and the complement row, then tried all 30 low
masks for the eighth row that preserve distance ten. For each
resulting parent I checked for translates with cross-distance at
least nine. None gave a larger weight-eight layer with A and T
as the final letters.

The two translates above gave the largest verified percentage gain
in these trials. The search was limited to specific constructions.

## Integer association-scheme PSD and occupancy certificate

Suppose there are at least 5,428 words and take any $m=5428$ of them.
All totals below sum over ordered pairs including the diagonal.
If $r$ GC positions change class to AT, exactly $r$ AT positions
change to GC. Among the $u=8-r$ common GC and $v=9-r$ common AT
positions let $j,t$ count letter disagreements. The distance is
$2r+j+t$. The two common class sizes differ, so the calculation
keeps the classes separate.

### Positive semidefinite terms

For a triple $(a,b,\ell)$ define $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$
and write $(x)_s$ for a falling factorial. The kernel vanishes when
$a>u$ or $b>v$. Otherwise it is

$$
K_a(u,j)K_b(v,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

To see positivity, choose disjoint sets of $a$ GC and $b$ AT
positions. A word failing a chosen class gets feature zero.
Otherwise take the product of the signs of its low bits on these
sets, using sign $(-1)^t$ for bit $t$. Multiply by $g_p-g_q$ for
each of an ordered list of $\ell$ ordered pairs of unused positions
with all endpoints distinct.

Sum the two words' feature products over all choices. The sign
sums give the two polynomial coefficients. A nonzero endpoint
pair either joins common GC to common AT with positive product,
or joins opposite class changes with negative product. Choose the
$i$ negative pairs and assign all endpoints without replacement.
Each pair has two orientations. Dividing by $2^\ell$ gives exactly
the displayed kernel. Its total is a positive scaling of a sum of
squares, so it is nonnegative.

### Occupancy terms

A quadruple $(a,b,c,d)$ specifies exact letters on $a$ GC and $b$
AT positions and only the class on another $c$ GC and $d$ AT
positions, all disjoint. The shared pattern count is

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d},
$$

with zero for impossible choices. The number of patterns $P$ and
the total number of hits $L$ are

$$
P=2^{a+b}\binom{17}a\binom{17-a}b\binom{17-a-b}c\binom{17-a-b-c}d,
\qquad L=m\binom8a\binom9b\binom{8-a}c\binom{9-b}d.
$$

The kernel total equals the sum of squared pattern occupancies.
Writing $L=qP+e$ with $0\le e<P$, the minimum is
$(P-e)q^2+e(q+1)^2$. Moving a hit from a larger count to a
smaller one decreases the sum whenever they differ by at least two.

### Contradiction

I used linear programming to select terms, solved the tight score
equalities by rational elimination and cleared denominators. The
verifier uses only the resulting positive integers in `WEIGHTS`.
It checks the indices and coefficients of 47 PSD terms and four
occupancy terms. This is the same excluded size as the doubled
certificate in #728. Here the calculation applies directly to
arbitrary ordinary codes, including odd sizes.

Let $H$ be the weighted occupancy minimum, $S$ the diagonal score
and $B$ the largest score over all 206 types with $2r+j+t\ge10$.
The sum of scores over the ordered pairs must be at least $H$ by
positivity and occupancy, and at most $mS+m(m-1)B$ by the distance
condition. The verifier recomputes the following integers.

```text
S                      4,328,409,551,017,039,488
B                            581,723,519,465,088
H                 40,630,916,226,077,175,398,400
mS + m(m-1)B      40,630,876,538,784,303,163,392
difference                39,687,292,872,235,008
```

The positive difference excludes 5,428 words. Any larger code
would contain a subset of that size, so the upper bound is 5,427.

## Credits

PR #734 supplied the first nine generators. PR #728 supplied the
strongest comparison and the previous dual for the doubled size.
I adapted the asymmetric kernels and verification approach of #719
and #744 (mrcoven94-62) for ordinary GC at (17, 11, 8). Related work
includes #742 (mrcoven94-61) for ordinary GC at (16, 11, 8),
#741 (mrcoven94-60), #745 (mrcoven94-63), #746 (mrcoven94-64) and
#747 (mrcoven94-65).
The remaining related submissions are listed by PR and evidence directory.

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
#552 (marko-vasic-1), #480 (Faisven22-1), #475 (mrcoven94-2),
#455 (brightburrow-1), #443 (Nyovelt-1), #421 (mrcoven94-1),
#396 (mv2sa-1), #371 (TaifengYi-1), #302 (pankajarm-1),
#98 (sobrien032-1), #60 (chambersmason-1).

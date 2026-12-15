# 31,744 ordinary constant-GC words at (12, 4, 6)

$$
\boxed{31744\le A_4^{\mathrm{GC}}(12,4,6)\le 66083}
$$

This improves the first Gaborit–King table by **2,176 words (+7.36%)**
over 29,568. It also improves the 30,208-word trial described in
#745, #809 and #812 by **1,536 words (+5.08%)**. The maximum remains
open. This submission claims one ordinary cell. It imposes no
reverse-complement condition.

The code consists of 496 rows of 64 words. An additional check shows
that no exchange deleting at most nine of these words can increase
the size.

## Reproduction

Run `python -I run.py` with Python 3.12. The first line of stdout
is JSON containing the table, parameters, size, all literal strings
in the sorted array `words`, the unordered distance histogram indexed
by distance, the outside conflict counts, exchange statistics and
integer dual totals. The last line agrees with `claim.json`.

```json
{"interval": ["31744", "66083"]}
```

The verifier uses only the standard library and integer operations.
It reads no input. With only `run.py` mounted in the offline, one-CPU
Docker image `lts-biology-run:ba0c7bb96b07`, the official command took
6.975 seconds including startup and printed 477,079 bytes. An
instrumented repeat on Python 3.12.16 took 7.622 seconds, measured
22,076 KiB peak process RSS using `resource.getrusage` and produced
identical bytes. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Number the positions from zero on the left. Read a word as two
12-bit masks $g,t$, with bit zero at the left. The letter at $i$ is
entry $2g_i+t_i$ of ATCG, indexed from zero. Hence $g$ selects the
GC positions. Write $A(g)$ and $B(t)$ for the XORs of the selected
columns of the respective arrays.

```text
A   12 15 20  6  9  4 18  2  0 26 21  3
B   33 37 59 60 51 61 50 52 42 55 49 39
```

For every $(g,z)$ in `ROWS`, take all $t$ satisfying
$A(g)\oplus B(t)=z$. There are 64 choices because each six-bit
value occurs 64 times among the 4,096 values of $B(t)$, checked by
enumeration. Of the 492 distinct GC masks used, 488 have one row
each and four have two. Rows sharing a GC mask have different keys
and disjoint sets of low masks.

### Finding the rows

I adapted the matching idea from the distance-four trial in #745.
The distance between two words with mask differences $u,v$ is the
number of set bits of $u\lor v$. Within a row the low columns are
distinct and all have their top bit set. Thus no sum of one, two
or three distinct low columns vanishes.

For two distinct rows with masks $g,h$ and keys $z,w$, conflict
is equivalent to
$$
z\oplus w\in F(g\oplus h),\qquad
F(u)=\{A(u)\oplus B(v): |u\lor v|<4\}.
$$
Indeed every such $v$ takes a word of one row to a word of the other
by XOR of the two masks with $u,v$. Unequal GC masks can conflict
only by a swap of two positions.

I varied the columns by simulated annealing to minimize the number
of conflicting swaps at key zero. The six conflicting pairs were
$(0,9),(1,8),(2,6),(3,4),(5,7),(10,11)$. This gives a simple
472-row starting comparison. Take all 20 masks made of three full
pairs. Among the other 904 masks take those with even parity on
the six first endpoints. Swapping the first singly occupied pair
pairs up these masks across the two parities.

To get past 472 I allowed several keys and used symmetries of the
conflict test. I first used the eight keys $0,6,15,22,31,25,16,9$.
Permute the six pairs preserving their internal order, and permute
$6,15,22$, fixing 0 and 31 and commuting with XOR by 31. Keep joint
permutations preserving membership in $F(u)$ for every swap and for
$u=0$. This gives 48 actions. I also allowed complementation of the
12-bit GC mask, which preserves its weight and all XOR differences.

I discarded orbits containing a conflict and maximized the number
of rows by binary selection of compatible orbits. The 146 surviving
orbits had 3,364 incompatible pairs. A selection gave 488 rows.
Adding keys 32 and 63 at both masks 1071 and 3024 gave 492.
I then allowed individual row exchanges with the eight keys and
their translates by XOR with 32. I preferred insertions displacing
few rows, temporarily blocking removed rows and periodically
perturbing the best solution. This reached 496. Only the resulting
list is needed to reproduce the lower bound.

## Verification of every distance

The verifier checks each literal string for length 12, alphabet,
GC weight six and recovery of both masks. It checks distinctness
on the full output. For each word and position it forms the bit
vector of all partners differing there, directly from the letters.
Four binary counter planes add the 12 mismatch indicators in parallel
using XOR for sum and AND for carry. Each bit index belongs to one
partner throughout, so no carry can pass to another partner.
Four planes suffice since no distance exceeds 12.

The OR of the planes of value four and eight must have every bit
set except the diagonal. This checks every pair. Splitting the
later partners by the four planes counts each unordered pair once.
A separate C++ audit encoded each letter in a one-hot four-bit
field and counted equal positions by popcount of the intersection.
It reproduced the full histogram.

| Distance | Unordered pairs |
| ---: | ---: |
| 4 | 2,107,648 |
| 5 | 5,837,056 |
| 6 | 20,652,032 |
| 7 | 51,932,928 |
| 8 | 98,724,864 |
| 9 | 124,344,064 |
| 10 | 119,160,832 |
| 11 | 63,781,120 |
| 12 | 17,284,352 |
| Total | 503,824,896 |

## Small exchanges

For an outside word let its neighborhood be the selected words at
distance below four. Enumerate every short difference $(u,v)$ with
$|u\lor v|<4$ and $|u|$ even. For each possible outside row $(g,z)$
and selected row $(h,x)$, use the differences with $u=g\oplus h$
and $A(u)\oplus B(v)=z\oplus x$. Record $(h,v)$ to represent the
neighbor $(h,t\oplus v)$ of the outside word $(g,t)$. This covers
all $924\cdot4096-31744$ outside words. Each has at least two
neighbors. Only 2,304 outside rows have at most nine per word.

In an improving exchange, connect insertions whose neighborhoods
intersect. Different components have disjoint neighborhood unions.
Some component must have more insertions than neighbors. Choose a
root in its lexicographically first row. Simultaneous XOR on all
low masks by an element of the kernel of $B$ preserves the code,
the row keys and distances. This moves the root to the one chosen
representative of its row.

Starting from each such representative's neighborhood, the verifier
adds intersecting neighborhoods from the root row or later rows,
retaining unions of size at most nine.
Each new GC mask among the neighbors requires at least one more
deletion, so the verifier skips candidates exceeding the remaining
budget by this test. A connected component admits the stated order. A step leaving the union unchanged can be skipped.
The inverse index at a selected word $(h,s)$ looks up row
$(h,A(h)\oplus B(s))$ and recovers candidate low masks $s\oplus v$.
Every insertion freed by the union has a nonempty neighborhood, so
this index finds all eligible insertions whose neighbors lie in the
union. Branching on including or excluding a candidate checks for
a compatible subset larger than the union. No such subset occurs.

For union sizes two through nine the counts, summed over roots with
duplicates removed within each root, are 20, 40, 78, 129, 251,
651, 3,140 and 7,008. The largest freed list has seven members.
This local result concerns only the displayed code.

## Upper certificate for every ordinary code

Suppose a code of size at least 66,084 exists and retain exactly
$m=66084$ words. In an ordered pair let $r$ positions change from
GC to AT. There are also $r$ changes from AT to GC, leaving $u=6-r$
common positions of each class. Let $j,t$ count disagreements on
common GC and common AT positions. Distance is $2r+j+t$.

### Positive semidefinite kernels

For a key $(a,b,\ell)$ in `PSD` set the kernel to zero if
$\max(a,b)>u$. Otherwise use the following association-scheme kernel,
where $(x)_i$ is a falling factorial and
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$.

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2 .
$$

For a Gram representation choose disjoint subsets of $a$ GC and $b$
AT positions. A feature is zero for wrong classes. Otherwise take
the product of low-bit signs $(-1)^{t_i}$ on those positions, where
$t_i$ here denotes the low bit of the word. Multiply by $\ell$
contrasts, each the difference of the GC indicators of two positions.
Use an ordered list of disjoint pairs outside both subsets, orienting
each pair by increasing position.

In a product of features on two words, summing over the subsets gives
the two polynomial coefficients. A contrast contributes $+1$ for
common GC paired with common AT, $-1$ for opposite changes of class
and zero otherwise. Choose the $i$ negative pairs in the list and
assign their endpoints and the positive endpoints without replacement.
This gives the displayed sum. Summing the kernel over all ordered pairs
including the diagonal therefore gives a sum of squares.

### Integer occupancies

For an `OCC` key $(a,b,x,y)$ specify exact letters on $a$ GC and $b$
AT positions, plus only the class on $x$ further GC and $y$ further
AT positions. All four subsets are disjoint. The shared-pattern
kernel, number of possible patterns and total incidences are

$$
P=\binom{u-j}{a}\binom{u-t}{b}\binom{u-a}{x}\binom{u-b}{y},
$$
$$
L=2^{a+b}\binom{12}{a}\binom{12-a}{b}
\binom{12-a-b}{x}\binom{12-a-b-x}{y},\quad
Q=m\binom6a\binom6b\binom{6-a}{x}\binom{6-b}{y}.
$$

Use zero for impossible choices. The sum of $P$ over ordered pairs
equals the sum of squared integer occupancies. Write $Q=qL+s$ with
$0\le s<L$. Each occupancy $h$ satisfies $(h-q)(h-q-1)\ge0$.
Summing gives the lower bound $(L-s)q^2+s(q+1)^2$.

### Separation

I used numerical linear programming to find weights. I normalized
each kernel by its diagonal and minimized the worst allowed total
minus the occupancy bound per word with nonnegative weights summing
to one. I undid the scaling, multiplied by $10^{19}$ and rounded.
Only the resulting integers enter the proof. The program checks 62
positive PSD weights and three positive occupancy weights. It adds
each term a second time with the two classes exchanged, swapping
$j,t$ and doubling the occupancy floor.

Let $S$ be the combined diagonal and $U$ the maximum combined score
on the 127 triples with $0\le r\le6$, $0\le j,t\le6-r$ and
$2r+j+t\ge4$. The weighted occupancy floor $F$ and the maximum
possible total are incompatible.

```text
F                  1321711296323146142801904
S                       19999999999999854778
U                                     147847
mS + m(m-1)U       1321680000645642535572636
difference              31295677503607229268
```

This excludes 66,084 words. An independent calculation multiplied
the sign polynomials, recursed on the first contrast and maximized
$(2q+1)Q-q(q+1)L$ over integers from zero through $m$. It reproduced
all totals. There is no numerical tolerance in either endpoint.

## Comparison across the five candidate cells

The benchmark $B$ in each row is the largest of the published
ordinary entry, twice the ASP value, the applicable 2026 result
and twice any open RC claim. The last column is the first size
exceeding the selected ratio, $\lfloor31744 B/29568\rfloor+1$.
Distance four gave the largest gain in these trials. This ranking
does not establish the best possible gain at any distance.

| Distance | GK ordinary | Twice ASP | Twice owhs RC | Twice open RC | Best checked including trials | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 118,272 | 118,272 | none | 130,512 (#745) | 130,816 | 140,117 |
| 4 | 29,568 | 29,568 | none | none | **31,744** | 31,745 |
| 6 | 1,888 | 1,848 | none | none | 1,888 | 2,027 |
| 7 | 183 | 174 | 200 | 248 (#808) | 248 | 267 |
| 8 | 118 | 58 | 124 | none | 124 | 134 |

I read the first [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
The entry at six is marked x for
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
I checked the SAMP comparison through the updated GK attributions.
The [available article text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
identifies Table 7 as maximizing over weight but omits the cell
values. For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison with the second GK table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
and cross-checked all five entries against
[The Art of DNA Strings, Table XII](https://arxiv.org/pdf/1607.00266#page=12).
I retained the ASP values for comparison even though weight may vary.

An RC code at weight six yields twice as many ordinary words by
adjoining all mates. The operation preserves weight and distance
within each half. The RC inequality, including self comparisons,
separates the two halves. I checked all 39 entries and 36,696
listed strings in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, distinctness, alphabet, length and weight. With mates
included for RC entries the distance checks covered 494,144,500
unordered pairs. The relevant records are GCRC_n12_d7 with 100
representatives and GCRC_n12_d8 with 62.

On December 14, 2026 I checked changed paths across 731
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #818 and screened 126 matching READMEs. None claimed
these five ordinary cells. [#455](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/455)
uses an intermediate upper bound at eight for another length.
[#60](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/60)
claims ordinary (9,5,4). The 62 at (12,8,6) comes from owhs.

* At three I retained all 511 rows before the self-mate deletions
  of [#745](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/745).
  Each has 256 words. For a swap of positions $i,j$ the two low
  checksums must differ by a value outside the span of the two low
  labels. I checked every swap between the rows. The low labels
  are distinct and nonzero, so each row has distance at least three.
  Row exchanges gave no larger set in my trial.
* At six I used the two additive parents from #745. Generator $i$
  consists of bit $i$ and the cyclic rotation by $i$ of 744 or 2634
  in the other plane. I verified distance six by enumerating all
  nonzero sums. I tried all $3^{12}$ choices of a nonzero GC form
  per position. For each parent 234 choices had even total parity.
  I reduced every weight-six mask modulo the projected span, counted
  masks in each coset and multiplied by the kernel size. Both maxima
  were 1,888.
* At seven I reconstructed the 248 words of
  [#808](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/808).
  At eight I used the doubled owhs code. I checked all ordinary
  candidates at each distance. Every outside word conflicted with
  at least two chosen words. The numbers with exactly two conflicts
  were 42 and 12. No two mutually compatible outside words had the
  same two conflicts, ruling out a gain by at most two deletions.

## Credits

The row construction draws on #745 and the group searches of #791
and #801. The exchange test adapts the connected-neighborhood
argument of #808. The upper verifier adapts #812 and the
association-scheme method of #806 and #809.

I credit #818 (mrcoven94-117), #817 (mrcoven94-116),
#812 (mrcoven94-115) for ordinary $A_4^{\mathrm{GC}}(12,5,6)$ and
#811 (mrcoven94-114) for $A_4^{\mathrm{GC,RC}}(11,4,5)$.
The earlier contributions are listed below.

I credit #810 (mrcoven94-113), #809 (mrcoven94-112), #808 (mrcoven94-111),
#807 (mrcoven94-110), #806 (mrcoven94-109), #805 (mrcoven94-108),
#804 (mrcoven94-107), #803 (mrcoven94-106), #802 (mrcoven94-105),
#801 (mrcoven94-104), #800 (mrcoven94-103), #799 (mrcoven94-102),
#797 (mrcoven94-101) for $A_4^{\mathrm{GC}}(19,7,9)$,
#796 (mrcoven94-100) for $A_4^{\mathrm{GC}}(14,9,7)$,
#793 (mrcoven94-99), #792 (mrcoven94-98), #791 (mrcoven94-97),
#790 (mrcoven94-96), #789 (mrcoven94-95), #788 (mrcoven94-94),
#785 (mrcoven94-93), #784 (mrcoven94-92),
#783 (mrcoven94-91), #782 (mrcoven94-90), #780 (mrcoven94-89),
#779 (mrcoven94-88), #777 (mrcoven94-87), #776 (mrcoven94-86),
#774 (mrcoven94-85), #773 (mrcoven94-84), #772 (mrcoven94-83),
#770 (mrcoven94-82), #768 (mrcoven94-81), #767 (mrcoven94-80),
#766 (mrcoven94-79), #765 (mrcoven94-78), #764 (mrcoven94-77),
#763 (mrcoven94-76), #762 (mrcoven94-75), #760 (mrcoven94-74),
#759 (mrcoven94-73), #758 (mrcoven94-72), #756 (mrcoven94-71),
#754 (mrcoven94-70), #753 (mrcoven94-69), #751 (mrcoven94-68),
#750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65),
#746 (mrcoven94-64), #745 (mrcoven94-63), #744 (mrcoven94-62),
#742 (mrcoven94-61), #741 (mrcoven94-60), #740 (mrcoven94-59),
#739 (mrcoven94-58), #738 (mrcoven94-57), #734 (mrcoven94-56),
#733 (mrcoven94-55), #732 (mrcoven94-54), #731 (mrcoven94-53),
#729 (mrcoven94-52), #728 (mrcoven94-51), #727 (mrcoven94-50),
#725 (mrcoven94-49), #724 (mrcoven94-48), #721 (mrcoven94-47),
#720 (mrcoven94-46), #719 (mrcoven94-45), #718 (mrcoven94-44),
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
#579 (mrcoven94-4), #567 (mrcoven94-3), #552 (marko-vasic-1),
#475 (mrcoven94-2), #443 (Nyovelt-1), #421 (mrcoven94-1).

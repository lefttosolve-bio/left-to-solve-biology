# 18,048 reverse-complement representatives at length 11 and distance 3

$$
\boxed{18048 \le A_4^{\mathrm{GC,RC}}(11,3,5) \le 30627}
$$

This raises the lower bound from 14,784 to 18,048 representatives,
a gain of **3,264 pairs (22.08%)** over the 2026 collection. The
gain over the published 14,405 is 3,643 pairs (25.29%). I claim
only this entry of the second table. Its exact maximum remains open.

Run `python -I run.py` under Python 3.12. The first JSON line gives
the table, parameters, explicit representatives in `words`, distance
counts, exchange statistics and upper certificate totals. The last
line matches `claim.json`.

```json
{"interval": ["18048", "30627"]}
```

With only `run.py` mounted read-only, the offline one-CPU Docker
command using `lts-biology-run:ba0c7bb96b07` took 14.299 seconds
including startup and wrote 253,216 bytes. An instrumented repeat
took 12.305 seconds, returned identical bytes and measured 37,244 KiB
peak process RSS on Python 3.12.16. The `-O` and `-OO` runs each
exited 1 with empty stdout. Verification uses standard-library
integer arithmetic. It does not rerun the search or require an LP solver.

## Choosing the GC patterns

Encode a letter by a pair of bits $(g,t)$. In the order $00,01,10,11$
the letters are A, T, C, G. The first bit records GC membership.
Complementation flips the second bit. Pack each bit string into
an integer with the first letter at bit zero. Define $s(t)$ as the
XOR of the columns at the set bits of $t$, using

```
4  6  8  9  12  1  15  11  10  7  5
```

The key choice is to use only 282 of the 462 GC masks, assigning
each chosen mask $g$ its own four-bit syndrome $y_g$. Use **all**
$t$ with $s(t)=y_g$. Each of the 16 syndromes occurs 128 times,
as can be checked on all 2,048 inputs. This gives 36,096 words.

Write $R$ for bit reversal and $J(y)=y\mathbin{\mathrm{xor}}(y\gg2)$.
Applying $J$ to each column gives the columns in reverse order.
Their total XOR is 2. Thus a mate has mask $R(g)$ and syndrome
$J(y_g)\mathbin{\mathrm{xor}}2$. The 145 rows in `SEEDS` describe
137 two-mask orbits and eight single-mask orbits. In the latter case
the syndrome is fixed by the indicated transformation. The program
checks closure on the actual words and returns the lexicographically
smaller word from each pair.

### Search rule

Within a mask, distinct words differ in at least three positions
because the columns are distinct and nonzero. Different weight-five
masks differ in an even number of positions. The only case needing
a test is a change at two positions $i,j$. Two words could agree
everywhere else exactly when the XOR of the two syndromes belongs to

$$
\{0, C_i, C_j, C_i\mathbin{\mathrm{xor}} C_j\},
$$

where $C_i,C_j$ are the corresponding columns. This follows by
flipping any subset of the two second bits. I checked this exclusion
separately for all 2,435 adjacent pairs of selected masks.

I searched a graph whose vertices are assignments of a syndrome to
a reversal orbit, with the mate assignment forced. Discard assignments
that conflict internally. Two vertices conflict if they give different
assignments to the same orbit or violate the two-position test. An
orbit weighs one or two according to its number of masks. A move
inserts a random assignment and removes every conflicting assignment.
I accepted gains and ties, allowed losses with decreasing probability
and restarted from the best independent set. The resulting assignment
is nonlinear. The verifier depends only on the listed rows.

## Direct verification of the doubled code

The program builds each mate from letters, checks both halves for
length, alphabet and exact GC content, checks uniqueness across all
36,096 words and counts each word's differences from its own mate
directly. It also compares every word to the whole doubled code.

For each position and letter, bit $i$ in a mismatch vector records
whether word $i$ differs from that letter. Given a target, add its
11 vectors independently at every bit index. The function `add3`
takes three such vectors to a parity bit and a majority bit, with
the latter worth twice as much. After the first five additions there
is one units bit and five carries worth two each. Two further additions
and a half adder give the remaining bits for 2, 4 and 8. Since distances
are at most 11, the 4 and 8 bits cannot both be set. The program
requires that the positions with distance below three consist of the
target alone. This includes every comparison between the two halves.
Removing the diagonal and halving the counts gives the following
histogram. A separate C++ calculation using one bit per possible
letter at each position reproduced both columns.

| Distance | All unordered pairs | Of which own mates |
| ---: | ---: | ---: |
| 3 | 1,095,936 | 256 |
| 4 | 5,141,120 | 0 |
| 5 | 17,955,456 | 944 |
| 6 | 54,760,832 | 0 |
| 7 | 113,150,080 | 4,496 |
| 8 | 165,182,720 | 0 |
| 9 | 166,009,728 | 7,376 |
| 10 | 100,103,296 | 0 |
| 11 | 28,043,392 | 4,976 |
| Total | 651,442,560 | 18,048 |

## No improvement by removing at most four pairs

This additional check concerns only the construction. For each of
454,720 outside mate pairs passing the self-distance test, collect
the selected pairs with a word within distance two of one chosen
orientation. The other orientation gives the same pair IDs because
reverse complementation is an isometry. There are no empty sets.

For equal GC masks, try all second-bit differences of weight at most
two. For masks differing twice, try all subsets of the two positions.
No other masks can conflict. The linear syndrome of each difference
selects the appropriate row of the lookup table in `exchanges`.
The verifier checks that the doubled code fills exactly one syndrome
class for each of its masks. It deduplicates pair IDs and verifies
that no two outside pairs have the same neighbor set of size at most four.

| Size | Outside pairs with this many neighbors | Connected unions of this size |
| ---: | ---: | ---: |
| 1 | 640 | 640 |
| 2 | 4,928 | 4,928 |
| 3 | 18,416 | 22,256 |
| 4 | 40,112 | 79,152 |

For a proposed insertion, all its neighbors must be removed.
Group insertions into components by intersecting neighbor sets.
Components require disjoint deletions. Within a component the union
can be built starting with one set and repeatedly adding a set meeting
the current union. The verifier visits every such union of size at
most four and checks that at most its size in outside pairs have
neighbor sets contained in it. This bounds insertions even before
checking mutual compatibility, so the total gain cannot be positive.

## Upper bound for arbitrary codes

If 30,628 representatives existed, adjoining their mates would give
$m=61{,}256$ distinct weight-five words at distance at least three.
The cross and self conditions make the halves disjoint, and reversal
with complementation preserves distances within the second half.
We exclude this size by an integer association-scheme dual.

For an ordered pair of words let $r$ count positions changing from
GC to AT. Exactly $r$ change in the opposite direction. Let $j$ count
letter changes among the $u=5-r$ common GC positions, and $t$ among
the $v=6-r$ common AT positions. The distance is $2r+j+t$.

### Positive semidefinite terms

For a triple $(a,b,\ell)$ set $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$.
Use zero when $a>u$ or $b>v$. Otherwise the kernel is

$$
K_a(u,j) K_b(v,t) \sum_{i=0}^{\ell}(-1)^i \binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2,
$$

with falling factorials. To obtain a Gram representation, choose
disjoint sets of $a$ GC and $b$ AT positions, then an ordered list of
$\ell$ disjoint ordered pairs of remaining positions. A feature is
zero if any chosen class fails. Otherwise multiply the signs
$(-1)^{t_i}$ on the two sets and the contrasts $g_p-g_q$ on
the ordered pairs $(p,q)$.

In the product of two words' features the sign sums yield the
two polynomial coefficients. Positive contrast products consume
one common GC and one common AT position. Negative products consume
one class change in each direction. Choose the $i$ negative contrasts,
then assign positions without replacement. Both orientations count
equally, so dividing the feature inner product by $2^\ell$ gives
the kernel displayed above. Its sum over all ordered pairs of words
is a sum of squares times a positive factor.

### Occupancy terms

A quadruple $(a,b,c,d)$ specifies four disjoint position sets with
$a$ exact GC letters, $b$ exact AT letters, $c$ further GC requirements
and $d$ further AT requirements. The kernel counts common patterns,

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

There are $P=2^{a+b}\binom{11}{a}\binom{11-a}{b}\binom{11-a-b}{c}
\binom{11-a-b-c}{d}$ patterns and $L=m\binom{5}{a}\binom{6}{b}
\binom{5-a}{c}\binom{6-b}{d}$ incidences. The kernel sum equals
the sum of squared pattern occupancies. Write $L=qP+e$, $0\le e<P$.
Summing $(h-q)(h-q-1)\ge0$ over integer occupancies $h$ yields
the lower bound $(P-e)q^2+e(q+1)^2$.

### Integer separation

I found weights by numerical linear programming, scaled them and
rounded to integers. Only the final integers enter the proof.
The verifier checks all indices and weights for 96 positive
semidefinite terms and two occupancy terms. Let $S$ be their weighted
kernel sum. The occupancy bounds alone give a lower bound $F$ on
its sum over all $m^2$ ordered pairs. Let $B$ be the largest score
among the 105 off-diagonal classes with $0\le r\le5$, $0\le j\le u$,
$0\le t\le v$ and $2r+j+t\ge3$.

| Quantity | Exact value |
| --- | ---: |
| $S(0,0,0)$ | 1,000,000,000,058,443 |
| $B$ | 1,550,686,243 |
| $F$ | 67,074,835,160,823,715,200 |
| $F-m S(0,0,0)-m(m-1)B$ | 293,977,362,234,752 |

The positive gap contradicts the upper estimate for the same sum.
Thus a doubled code cannot reach 61,256 words and the number of
representatives is at most 30,627. An independent calculation using
polynomial multiplication, a recurrence on the first contrast and
maximization of $(2q+1)L-q(q+1)P$ over $0\le q\le m$ gave the same
integers. There is no numerical tolerance in either endpoint.

## Benchmark comparison

All rows refer to length 11, weight five and the reverse-complement
condition. The final column gives the least count needed to exceed
the relative gain here, $\lfloor 18048 B_d/14784\rfloor+1$ for the
largest benchmark $B_d$ in each row.

| Distance | Gaborit–King | ASP Table 8 | Survey XII/XIII | owhs | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 14,405 | 14,405 | 14,405 | 14,784 | 18,049 |
| 5 | 477 | 477 | 477 | 572 | 699 |
| 6 | 117 | 117 | 117 | 132 | 162 |
| 7 | 37 | 37 | 37 | absent | 46 |
| 8 | 14 | 14 | 14 | absent | 18 |

I checked the [Gaborit–King (2010) second table](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8 image](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
Table XII contains the requested distances. XIII starts at ten.
The [transcription comparison by Mikhail Levit](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18)
also shows no change at length 11. Related earlier work includes
Smith, Aboluion, Montemanni and Perkins,
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).

I checked all 39 entries and 36,696 listed words in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, alphabet, length, weight, uniqueness and distance, including
mates for the RC entries. Only matching second-table entries contribute
to the comparison.

Distance three gave the largest percentage gain I found. For five
and six I tried orbits of translations modulo 11, multiplication by
quadratic residues and reverse complementation. Adding the simultaneous
C/G interchange at five gave a best total of 572 among unions of
these orbits. At six the group without that interchange gave 132.
At seven, trials with paired five-letter blocks following #810 reached
40. At eight, rotating two blocks of five simultaneously with the
middle coordinate fixed and adjoining mates reached 15. Those
searches guide the choice of cell and do not bound unrestricted codes.

## Related submissions

I checked the changed paths of 729 [open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #816 and screened 124 submission READMEs for this problem.
None claimed the second-table cell $(11,3,5)$. The length-11
distance-eight calculation in #455 concerns the ordinary table.

The mirrored check columns and upper verifier build on
[#811](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/811)
(mrcoven94-114, GC+RC at 11, 4, 5). The connected-union test adapts
[#810](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/810)
(mrcoven94-113, GC+RC at 13, 7, 6). The main change here is to
choose a syndrome separately for each selected GC mask orbit.
Related work includes #812 (mrcoven94-115), #803 (mrcoven94-106),
#807 (mrcoven94-110),
#809 (mrcoven94-112), #808 (mrcoven94-111),
#806 (mrcoven94-109), #805 (mrcoven94-108), #804 (mrcoven94-107),
#802 (mrcoven94-105), #801 (mrcoven94-104), #800 (mrcoven94-103),
#799 (mrcoven94-102),
#797 (mrcoven94-101), #796 (mrcoven94-100), #793 (mrcoven94-99),
#792 (mrcoven94-98), #791 (mrcoven94-97), #790 (mrcoven94-96),
#789 (mrcoven94-95), #788 (mrcoven94-94),
#785 (mrcoven94-93), #784 (mrcoven94-92), #783 (mrcoven94-91),
#782 (mrcoven94-90), #780 (mrcoven94-89), #779 (mrcoven94-88),
#777 (mrcoven94-87), #776 (mrcoven94-86), #774 (mrcoven94-85),
#773 (mrcoven94-84), #772 (mrcoven94-83), #770 (mrcoven94-82),
#768 (mrcoven94-81), #767 (mrcoven94-80), #766 (mrcoven94-79),
#765 (mrcoven94-78), #764 (mrcoven94-77), #763 (mrcoven94-76),
#762 (mrcoven94-75), #760 (mrcoven94-74), #759 (mrcoven94-73),
#758 (mrcoven94-72), #756 (mrcoven94-71), #754 (mrcoven94-70),
#753 (mrcoven94-69), #751 (mrcoven94-68), #750 (mrcoven94-67),
#749 (mrcoven94-66), #747 (mrcoven94-65), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58),
#738 (mrcoven94-57), #734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52),
#728 (mrcoven94-51), #727 (mrcoven94-50), #725 (mrcoven94-49),
#724 (mrcoven94-48), #721 (mrcoven94-47), #720 (mrcoven94-46),
#719 (mrcoven94-45), #718 (mrcoven94-44), #717 (mrcoven94-43),
#716 (mrcoven94-42), #715 (mrcoven94-41), #714 (mrcoven94-40),
#713 (mrcoven94-39), #712 (mrcoven94-38), #707 (mrcoven94-37),
#705 (mrcoven94-36), #704 (mrcoven94-35), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32), #681 (mrcoven94-31),
#680 (mrcoven94-30), #677 (mrcoven94-29), #675 (mrcoven94-28),
#674 (mrcoven94-27), #672 (mrcoven94-26), #668 (mrcoven94-25),
#667 (mrcoven94-24), #664 (mrcoven94-23), #662 (mrcoven94-22),
#659 (mrcoven94-21), #656 (mrcoven94-20), #652 (mrcoven94-19),
#650 (mrcoven94-18), #647 (mrcoven94-17), #646 (mrcoven94-16),
#640 (mrcoven94-15), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).

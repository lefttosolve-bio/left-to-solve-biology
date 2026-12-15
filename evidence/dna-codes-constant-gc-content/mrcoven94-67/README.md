# 36,480 ordinary constant-GC words at (15, 6, 7)

$$
36{,}480 \le A_4^{\mathrm{GC}}(15,6,7) \le 155{,}375.
$$

This submission claims one first-table cell. Each word has 15 letters
and exactly seven C or G letters. The minimum Hamming distance is six.
There is no reverse-complement constraint. The maximum remains open.

The lower bound adds 8,640 words to the ordinary table entry of 27,840
(+31.03%). It also exceeds twice the 13,120 representatives of #720 by
10,240 (+39.02%). The construction shortens the ordinary code of #717
at one fixed C. The verifier also proves that deleting at most eight
words and adding new words cannot increase the size of this particular
code.

## Reproduction

Run `python -I run.py > result.txt` using Python 3.12. The program needs
no other files or packages. The first line gives the parameters, sorted
literal word list, pair histogram indexed by distance, neighborhood
counts and integer dual totals. The last line matches `claim.json`.

```python
import json

with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 15, 6, 7)
assert len(record["words"]) == record["size"] == 36480
assert sum(record["unordered_distances"]) == 665376960
assert claim == {"interval": ["36480", "155375"]}
```

With only `run.py` mounted in `lts-biology-run:ba0c7bb96b07`, the
offline one-CPU Docker command took 13.10 seconds including startup
and printed 657,320 bytes. An instrumented repeat on Python 3.12.16
gave identical stdout and reported 66,584 KiB peak process RSS via
`resource.getrusage`. Both `-O` and `-OO` exited with status 1 and
empty stdout.

An independent C++ check repacked the literal strings in ACGT order
and counted mismatches on every pair. The resulting histogram agreed.
A separate integer calculation using polynomial multiplication and
recursion on endpoint choices reproduced the dual totals.

## Comparison across the assigned cells

The comparison uses the largest entry in each row. When RC distances
include each word against its own mate, adjoining all mates gives twice
as many ordinary words. The third column doubles the RC counts in both
ASP and the survey, which agree here. The last column gives the smallest
integer size that would strictly beat the ratio $36480/27840$.

| Distance | Ordinary GK | Twice ASP and twice survey RC | Twice open RC | Comparison | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 6,589,440 | 3,292,480 | 6,589,440 (#705) | 6,589,440 | 8,634,439 |
| 4 | 1,647,360 | 823,642 | 1,414,144 (#727) | 1,647,360 | 2,158,610 |
| 5 | 103,680 | 51,340 | 111,968 (#702) | 111,968 | 146,717 |
| 6 | 27,840 | 13,296 | 26,240 (#720) | 27,840 | 36,481 |
| 7 | 6,960 | 3,200 | None | 6,960 | 9,121 |
| 8 | 1,920 | 820 | 1,024 (#738) | 1,920 | 2,516 |
| 9 | 240 | 218 | None | 240 | 315 |
| 10 | 124 | 74 | None | 124 | 163 |

The [June 2010 Gaborit–King first table](https://rambutan.umassmed.edu/king/dnacodes.html)
credits the distance-six entry to [Smith, Aboluion, Montemanni and Perkins
(SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's numerical comparison with the GK RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The changes at length 15 are 6,648 at six and 410 at eight.
Twice 6,648 is 13,296, giving a gain of 174.37% here.
In [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10),
Table XI maps bound methods to constraints. It has no numerical
ordinary GC row. Tables XII and XIII contain the numerical GC,RC rows.

I checked all 39 records of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The sole length-15 entry is RC at eight with 395 representatives.
On December 14, 2026 I inspected the changed paths of all 664 open
[biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #749 and the 75 matching submission READMEs. The five
in-range RC claims appear above. I found no ordinary claim at length
15 for distances three through ten. The ordinary claim in #480 and
the RC claim in #371 both concern distance twelve.

Distances three through five already exceed the explicit-list output
budget at their comparison sizes. At five even the letters alone need
1,679,520 bytes. I screened the punctured and shortened quaternary BCH
parent of #667 for seven and eight, respectively. At nine I tested all
16 punctures of the paired-mask parent of #734 and 520 additive
512-word parents from a search with an order-three symmetry. At ten I
tested a 256-word parent from that search and a twice-punctured
quaternary ovoid code.

For each parent I tried each of the three nonzero binary linear GC
forms at each position. For a target above half the parent, only choices
whose XOR is zero can succeed, since otherwise exactly half the words
have odd GC weight. I matched partial XORs on eight and seven positions
and counted weight-seven words in translated projections by a binary
Walsh transform. The best counts from the constant-parity search were
6,960, 1,920, 292 and 126 for distances seven through ten. Six gave the
largest relative improvement I found. This comparison is limited to
the constructions screened. Only the two endpoints for six are claimed
and certified here.

## Construction

Index the 15 positions by the nonzero four-bit vectors in increasing
integer order. Let $L$ be the 16 evaluation masks of binary linear
forms on these vectors. Let $Q_a$ be the evaluation mask of the sum of
the square-free quadratic monomials selected by the six bits of $a$.
Use the variable pairs 01, 02, 03, 12, 13, 23 in that order, starting
with the least significant bit. All mask sums are XOR.

For each of the 190 pairs $(a,b)$ in `COSET_PAIRS`, take

$$
g=\mathbf 1+Q_a+x,\qquad t=Q_b+y,\qquad x,y\in L.
$$

Retain $g$ of weight seven. Each pair gives 12 such choices and all
16 choices of $y$, hence $190\cdot12\cdot16=36{,}480$ words.
Read $2g_i+t_i$ in zero-based `ATCG` order. In the length-16
construction, the omitted point is the zero vector. Requiring C there
fixes the GC constant term to one and the low constant term to zero.
Deleting a coordinate identical in every word preserves distance.

The program recovers both masks from every emitted string and checks
the partition into 2,280 blocks of 16. It also measures distances
directly on the letters. For each position and letter an integer marks
the indices carrying that letter. Intersecting with the earlier indices
counts each unordered pair once. At each bit position a full adder
replaces three match bits by a sum bit and a carry of twice the value.
Reducing 15 inputs gives four match-count bits. Counts of at least ten
fail the check. Splitting the indices by all four bits gives the exact
histogram.

| Distance | Pairs | Distance | Pairs |
| ---: | ---: | ---: | ---: |
| 6 | 4,202,880 | 11 | 144,581,760 |
| 7 | 9,756,288 | 12 | 149,425,536 |
| 8 | 23,947,584 | 13 | 103,019,904 |
| 9 | 62,536,320 | 14 | 45,002,112 |
| 10 | 113,971,968 | 15 | 8,932,608 |


## Why no exchange of up to eight deletions improves the code

Call a codeword a neighbor of an outside word if their distance is
below six. There are $\binom{15}{7}2^{15}-36480=210{,}825{,}600$
outside words. All have at least three neighbors. These are the full
counts at degrees up to eight.

| Neighbors | 3 | 4 | 5 | 6 | 7 | 8 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Words | 192 | 2,304 | 2,304 | 2,592 | 1,152 | 4,032 |

Translating every low mask by an element of $L$ preserves the code.
Thus every low coset has a constant neighbor count for fixed GC mask.
Extend the four linear and six quadratic basis masks to a full binary
basis. Dropping the four linear coefficients leaves a quotient index
in $0,\ldots,2047$.

For GC difference $u$ and low difference $v$, the distance is the
weight of their bitwise OR. Only $|u|=0,2,4$ can contribute. Enumerate
all $v$ arbitrary on $u$ with fewer than $6-|u|$ bits outside it.
For each quotient index count the resulting differences in its coset.
Against block $(g,b)$ these counts apply at GC mask $g+u$ after
XORing the quotient index by $b$. Each difference gives exactly one
codeword in that block for a fixed candidate. The program performs
the permutation by swapping groups of adjacent lanes. Counts use
16-bit lanes, enough even for the entire code. Selected words have
only themselves within distance five and are excluded. Guard bits
allow parallel comparison against nine without borrowing between lanes.

For the remaining 12,576 candidates the program recovers the actual
neighbor sets. Translating a class representative by linear index $k$
permutes each block's 16 indices by XOR with $k$. Any three neighbor
sets with union of size at most eight include an intersecting pair,
since each has at least three elements. Every intersecting pair has
union of size at least seven, so the third must meet that union too.
The verifier checks the 12,672 intersecting pairs with union of size
at most eight and every possible third set meeting such a union.
It finds 288 distinct triple unions, each of size eight and each
containing only three full neighbor sets. Thus after up to eight
deletions at most three outside words can enter. With fewer than
three deletions none can enter. This proves the exchange claim even
before testing the new words against one another.

## Upper certificate for arbitrary codes

Assume a code has at least $m=155376$ words and select exactly $m$.
All kernel totals below are over ordered pairs including the diagonal.
Write $r$ for the number of GC positions changing to AT. The same
number change in the opposite direction. There are $u=7-r$ shared GC
and $v=8-r$ shared AT positions. Let $j,t$ count letter mismatches
within those respective groups. Distance is $2r+j+t$.

### Positive semidefinite kernels

Let $K_a(u,j)$ be the coefficient of $z^a$ in
$(1-z)^j(1+z)^{u-j}$ and let $(x)_k$ denote a falling factorial.
An index $(a,b,\ell)$ scores zero if $a>u$ or $b>v$. Otherwise its
association-scheme kernel is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC and $b$ AT coordinates. Give each
word zero if it lacks the required classes, and otherwise multiply
the signs $(-1)^{t_p}$ of its low bits there. Multiply this feature
by $g_p-g_q$ for each of an ordered list of $\ell$ ordered pairs
of other positions, using each endpoint at most once.

Sum products of the two words' features over these choices. The
sign sums give the two coefficients. A nonzero endpoint pair joins
common opposite classes with product one, or opposite changes with
product negative one. Choose the $i$ negative pairs and assign
endpoints without replacement. Each pair has two orientations, so
the sum is $2^\ell$ times the kernel. Its total over the code is
therefore a positive multiple of a sum of squares.

### Occupancy kernels

An index $(a,b,c,d)$ fixes letters at $a$ GC and $b$ AT positions
and classes alone at $c$ further GC and $d$ further AT positions.
All positions are disjoint. The shared pattern count is

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d},
$$

taken as zero for impossible choices. The pattern count $P$ and
total number of incidences $I$ are

$$
P=2^{a+b}\binom{15}{a}\binom{15-a}{b}\binom{15-a-b}{c}\binom{15-a-b-c}{d},
\qquad
I=m\binom7a\binom8b\binom{7-a}{c}\binom{8-b}{d}.
$$

The total shared count is the sum of squares of pattern occupancies.
For $I=qP+e$ with $0\le e<P$, this is at least
$(P-e)q^2+e(q+1)^2$, since moving a unit between two occupancies
differing by at least two reduces their squared sum if directed
towards the smaller one.

### Exact contradiction

A numerical linear program supplied candidate weights. I scaled
and rounded them to integers, then checked the inequality directly.
The verifier validates all 161 PSD and seven occupancy indices and
their positive integer weights. Let $H$ be the weighted occupancy
floor, $S$ the diagonal score and $B$ the largest score among all
206 pair types with distance at least six.

```text
S                       9,999,999,999,999,967,608,526,336
B                              11,698,920,943,698,899,776
H               1,836,197,097,520,611,559,159,759,896,576
mS + m(m-1)B    1,836,190,038,112,665,366,234,081,678,336
gap                     7,059,407,946,192,925,678,218,240
```

The combined total must be at least $H$ and at most $mS+m(m-1)B$.
The positive gap excludes $m$, proving the upper endpoint. No
floating-point operation or external solver enters the verification.

## Credits

The 190 quadratic pairs come from #686 and #717. The fixed-C
shortening, direct letter check and exchange calculation here use
their packing. The PSD and occupancy verification adapts #719, #720
and #744. In particular #720 already used the exclusion of 155,376
for a doubled RC code. The paired projection in #734 motivated the
puncture search. The benchmark sources and authors are linked above.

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
#567 (mrcoven94-3), #552 (marko-vasic-1), #480 (Faisven22-1),
#475 (mrcoven94-2), #455 (brightburrow-1), #443 (Nyovelt-1),
#421 (mrcoven94-1), #396 (mv2sa-1), #371 (TaifengYi-1),
#302 (pankajarm-1), #98 (sobrien032-1), #60 (chambersmason-1).

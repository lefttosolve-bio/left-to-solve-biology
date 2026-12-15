# 112,960 ordinary constant-GC words at (15, 5, 7)

$$
\boxed{112960 \le A_4^{\mathrm{GC}}(15,5,7) \le 541696}
$$

This is one claim in the first table. Every word has length 15,
exactly seven letters in C or G and Hamming distance at least five
from every other word. There is no reverse-complement constraint.
The exact maximum remains open.

| Comparison | Size | Added words | Gain |
| --- | ---: | ---: | ---: |
| Twice [#702](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/702) | 111,968 | 992 | 0.8860% |
| Gaborit–King first table, credited to SAMP | 103,680 | 9,280 | 8.9506% |
| Twice ASP or twice the survey RC entry | 51,340 | 61,620 | 120.0234% |

The construction keeps groups of 32 words from the checksum construction
in #702 and changes which groups are present. Dropping the requirement
to take whole reverse-complement orbits allows independent exchanges.
The final list is maximal under inclusion. The checker proves that
every omitted word has a neighbor at distance at most four.

## Reproduction

Run `python -I run.py > result.txt` on Python 3.12. Only the standard
library is used. The first JSON line contains the parameters, the
complete ASCII list compressed with zlib and encoded as base64, and
the verification totals. The last line equals `claim.json`.

```json
{"interval": ["112960", "541696"]}
```

This decoder reads all words from stdout alone.

```python
import base64
import json
import zlib

with open("result.txt") as stream:
    record, claim = map(json.loads, stream)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 15, 5, 7)
raw = zlib.decompress(base64.b64decode(record["words"], validate=True))
words = raw.decode("ascii").splitlines()
assert len(set(words)) == len(words) == record["size"] == 112960
assert claim == {"interval": [str(len(words)), "541696"]}
```

The prescribed offline one-CPU Docker run in
`lts-biology-run:ba0c7bb96b07` with only `run.py` mounted read-only
took 6.145 seconds including startup and printed 716,400 bytes.
An instrumented repeat on Python 3.12.16 under the same limits
took 7.305 seconds and measured 38,384 KiB peak process RSS with
`resource.getrusage`. The outputs agreed byte for byte.
Both `-O` and `-OO` exited 1 with empty stdout.

## Choosing the cell

I used the largest comparison in each row, including twice any
relevant RC lower bound. If the RC condition includes each word
against itself, adjoining all reverse complements doubles the size.
The condition separates the two halves and prevents duplicates
across them. The isometry preserves distances within the added half.

| Distance | Ordinary GK | Twice ASP and twice survey RC | Twice owhs RC | Twice open RC | Best trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 6,589,440 | 3,292,480 | none | 6,589,440 (#705) | 6,589,440 |
| 4 | 1,647,360 | 823,642 | none | 1,414,144 (#727) | 1,647,360 |
| 5 | 103,680 | 51,340 | none | 111,968 (#702) | **112,960** |
| 7 | 6,960 | 3,200 | none | none | 6,960 |
| 8 | 1,920 | 820 | 790 | 1,024 (#738) | 1,920 |

The [June 23, 2010 Gaborit–King tables](https://rambutan.umassmed.edu/king/dnacodes.html)
mark the ordinary entries at five and eight with x for
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
I checked [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
indirectly using [Mikhail Levit's comparison of its transcription with the GK RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
Among these five distances the only change is 347 to 410 at eight.
I included the published numbers even where the choice of GC weight
was allowed. In [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10),
Table XI classifies bound methods by constraint. It has no numerical
ordinary row. Table XII gives the same five RC entries as ASP.
Table XIII starts at distance ten.

I checked all 39 entries in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for list size, distinctness, length, alphabet and GC count.
The only length-15 entry is RC at eight with 395 representatives.
On December 14, 2026 I checked changed paths for all 696
[open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #783 and read the 100 matching submission summaries.
None claimed an ordinary entry in these five rows.

### Other constructions screened

Represent a symbol by the pair of bits $(g_i,t_i)$ indexing the alphabet
ATCG by $2g_i+t_i$. At distance three I used positions $x$ running over
the nonzero elements of the binary field of order 16 with modulus
$X^4+X+1$. The two contributions for the high and low bits are
$(0,x)$ and $(1,x+Xx)$ in one bit plus a field element. Require
zero total sum. The low contributions are distinct and nonzero.
A pair of class changes has positions with disjoint possible contributions
$\{(0,x),(1,Xx)\}$, so it cannot cancel. The 32 low syndromes are
equally frequent. At four I used columns
$(1,x,y,x^2+xy+\omega y^2)$ over the four-element field with
$\omega^2=\omega+1$, omitting $(\omega+1,\omega+1)$.
The high contribution is the column times $\omega$ and the low
contribution is the column. Require sum $(\omega,0,0,0)$.
I checked all nonzero errors on at most three coordinates for
nonzero syndrome and counted the 128 equally frequent low syndromes.
For both trials I counted all compatible low masks for each weight-seven
mask.

For seven and eight I used the extended quaternary BCH parent from
[#667](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/667),
respectively punctured and shortened at one position. I checked the
minimum weights of both binary spans and tried all choices of a nonzero
binary GC form per position whose sum vanishes. Matching the sums
on the first seven and last eight positions enumerates these choices.
For each choice I counted all translates by a Walsh transform on
the quotient by the projected space. Equivalently, for parity-check
matrix $H$ of the projection, the number of masks in syndrome $s$
is the inverse binary transform of
$[z^7](1-z)^{|H^Ty|}(1+z)^{15-|H^Ty|}$ at $s$, by character
orthogonality. Multiply by the common fiber size to count words.
Distance five gave the largest percentage improvement in these trials.
The search gives no global comparison of all possible constructions.

## Construction at distance five

Use the two 15-bit masks above, bit zero first. For a label array
$L$, let $L(x)$ denote the XOR of its entries selected by $x$.
I used the following columns from #702.

```text
A 2161 1709 3511 1980 2495 3878 1573 32 1189 3110 1599 2492 1591 45 241
B 2955 2830 2971 2689 789 2834 1159 2048 1799 530 2453 2561 1563 3086 3595
```

Group $(g,k)$ contains all pairs $(g,t)$ with $B(t)=k$.
Enumeration gives 1,024 syndromes, the 12-bit integers with bits
five and six zero. Each occurs 32 times. Start with $|g|=7$ and
$k=A(g)\oplus111$. Bit five of every $A_i$ is one. Bit six is
one only at the first and last positions. Exactly one of those
two positions must therefore be GC. There are
$2\binom{13}{6}=3432$ initial groups. Remove the groups indexed
by the masks in `REMOVE` and insert the pairs in `EXTRA`.
Both arrays are explicit in the program.

$$
(3432-234+332)\,32=3530\,32=112960.
$$

I generated candidate exchanges by enumerating difference masks
$(u,v)$ of symbol weight below five. For each candidate I recorded
which initial groups conflicted with it. In a binary optimization
over candidates with at most two initial conflicts, a chosen group
requires every conflicting initial group to be removed, and no
two chosen groups may conflict. I maximized additions minus removals,
first concentrating on the neighborhood of the exchanges in #702.
This produced 3,500 groups. I then recomputed conflicts against
the changed list, tried equal-size swaps, and filled newly available
groups. I also tried removing two conflicting groups to admit one,
favoring moves that freed another candidate. I kept the largest
independent set found. The search tools and their numerical choices
are unnecessary for verification.

## Verification of every word and pair

The checker decodes its own printed representation and tests every
word for length, alphabet and GC count. It recovers $(g,t)$ from
the letters and checks the exact group and low-mask index.
Strict increase of $(g,B(t),t)$ rules out duplicates.

For two groups $(g,k),(h,l)$ put $u=g\oplus h$. Each possible
low difference $v$ satisfies $B(v)=k\oplus l$. Conversely, each
such $v$ pairs every $t$ of the first group with exactly one
$t\oplus v$ of the second. The distance is the population count of
$u\mathbin{\mathrm{OR}}v$. For each distinct group pair the checker
either verifies $|u|>5$ or evaluates all 32 possible low differences,
reusing results only for the same $(u,k\oplus l)$. Within one group
the 31 nonzero differences of syndrome zero each occur 16 times
among unordered pairs. This covers 6,379,924,320 pairs, of which 8,412,512
attain five. A separate C++ pass encoded the emitted strings in ACGT
order and directly recounted every pair. Its histogram was

| Distance | Unordered pairs |
| ---: | ---: |
| 5 | 8,412,512 |
| 6 | 28,332,928 |
| 7 | 91,572,832 |
| 8 | 270,096,288 |
| 9 | 600,228,992 |
| 10 | 1,045,868,896 |
| 11 | 1,398,423,200 |
| 12 | 1,404,687,232 |
| 13 | 996,902,496 |
| 14 | 441,321,312 |
| 15 | 94,077,632 |

### No single word can be added

Each of the $\binom{15}{7}2^{15}$ words belongs to one of
6,589,440 groups. A conflicting difference to a selected group
works for every word in the candidate group by the bijection above.
For class differences $u$ of weight zero or two the checker forms
the set of $B(v)$ with $|u\mathbin{\mathrm{OR}}v|<5$. Compressing
out the two always-zero bits preserves XOR. The checker uses one
bit per compressed syndrome and swaps adjacent blocks of length
$2^j$ to translate indices by XOR with $2^j$. This gives all 1,024
translations. For each weight-seven mask, it clears every conflicting
syndrome using all selected groups with these class differences.
Selected groups clear themselves using the zero difference.
The 1,397 remaining candidates each have an explicit conflict
at a class difference of weight four, checked by enumeration.
This certifies maximality for this list only.

## Integer association-scheme PSD and occupancy dual

Assume there is a code of size at least $m=541697$ and take any
$m$ words. All kernel totals here use ordered pairs, including the
diagonal. I use the integer multipliers from #702 with this odd
ordinary test size. The occupancy lower bounds are recomputed at
$m$, since rounding matters.

For two words let $r$ count positions changing from GC to AT.
The same number change in the other direction. Let $u=7-r$ and
$v=8-r$ be the sizes of the common GC and common AT parts. Let
$j,t$ count letter differences within those parts. These relation
parameters determine all the kernels below. The distance is
$2r+j+t$.

### Positive semidefinite terms

For each key $(a,b,\ell)$ choose disjoint sets of $a$ GC and $b$ AT
coordinates. Use a feature that is zero if the word fails the specified
classes, and otherwise is the product of the low-bit signs
$(-1)^{t_i}$ on those coordinates. On the remaining coordinates choose
an ordered list of $\ell$ ordered pairs of distinct endpoints, all
$2\ell$ endpoints different. Multiply the feature by $g_i-g_k$ for
each pair $(i,k)$. Sum the products of two words' features over
all choices and divide by $2^\ell$. This is a Gram kernel. Its
total over the code is a sum of squares divided by $2^\ell$ and
is nonnegative.

Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_i$ denote
a falling factorial. The value is zero if $a>u$ or $b>v$.
Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(r)_i^2(u-a)_{\ell-i}(v-b)_{\ell-i}.
$$

The polynomial coefficients sum the signed selections. A nonzero
pair contribution is positive for one common GC endpoint and one
common AT endpoint, negative for two endpoints changing classes in
opposite directions. Choosing the negative pairs and filling their
endpoints gives the formula. Either orientation gives the same
product, canceling the divisor.

### Occupancy terms

For a key $(a,b,c,d)$ specify letters at $a$ GC and $b$ AT coordinates,
then only classes at $c$ additional GC and $d$ additional AT coordinates.
Count patterns shared by both words. The kernel vanishes if $a>u$ or
$b>v$ and otherwise equals

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

There are $P$ possible patterns and $Q$ total occurrences, where

$$
P=2^{a+b}\binom{15}{a}\binom{15-a}{b}
\binom{15-a-b}{c}\binom{15-a-b-c}{d},
\qquad
Q=m\binom7a\binom8b\binom{7-a}{c}\binom{8-b}{d}.
$$

The ordered-pair total is the sum of squared integer occupancies.
Write $Q=qP+e$ with $0\le e<P$. Summing
$(z-q)(z-q-1)\ge0$ over pattern counts $z$ gives the lower bound
$(P-e)q^2+e(q+1)^2$.

### Contradiction

The program validates all 186 PSD and three occupancy multipliers
in `COEFF` and their index ranges. For their weighted sum $S$,
let $H$ be the weighted occupancy lower bound, $T=S(0,0,0)$
and $U$ the maximum over the 218 off-diagonal relation types
with $2r+j+t\ge5$. A code of size $m$ would imply
$H\le mT+m(m-1)U$. Exact evaluation gives

```text
T      541696880676788693344256035710786902949888
U      213786431468380127481227283141754880
H      356168201277052806709263601005020287955124617216
limit  356168017664912891751668457043298179783900266496
gap    183612139914957595143961722108171224350720
```

Here the limit is $mT+m(m-1)U$. The positive gap excludes $m$
and every larger size by taking subsets. An independent calculation
using polynomial multiplication, recursion on endpoint choices
and the equivalent occupancy expression $(2q+1)Q-q(q+1)P$
reproduced the totals.

## Prior work and credits

[#702](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/702)
provided the checksum labels, the original exchange neighborhood
and the dual coefficients. [#750](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/750)
and [#770](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/770)
provided examples of ordinary verification and local maximality
tests. I also used the compressed-list precedent in
[#763](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/763).
I credit the following earlier submissions to the
[constant-GC problem](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
for the comparison records, constructions and certificate methods.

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

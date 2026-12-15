# 158,208 ordinary constant-GC words at (12, 3, 6)

$$
\boxed{158208\le A_4^{\mathrm{GC}}(12,3,6)\le 228744}
$$

This first-table code adds **27,696 words (+21.22%)** to the 130,512
obtained by doubling [#745](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/745).
It adds 27,392 (+20.94%) to the 130,816-word trial in
[#819](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/819)
and 39,936 (+33.77%) to the first Gaborit–King table.
Even taking the unverified 2022 report of 67,761 RC words at face
value, the gain over its double is **22,686 (+16.74%)**.
The exact maximum remains open. There is no reverse-complement constraint.

The witness consists of 618 groups of 256 words. Even if individual
words may be removed, no exchange deleting at most 12 words increases
its size. That additional statement concerns this particular witness.

## Reproduction and explicit list

Use Python 3.12 and run `python -I run.py > result.txt`. The first line
is a JSON record with the parameters, list of words, distance counts
indexed from zero, exchange statistics and upper certificate totals.
The second line matches `claim.json`.

```json
{"interval": ["158208", "228744"]}
```

The list shares repeated prefixes to fit the output limit. Each of
15,744 space-separated blocks begins with a seven-letter prefix followed
by one or more five-letter suffixes. Each suffix is a separate entry.
All letters are literal. No construction data are needed to read the list.
The verifier decodes every entry and checks it against the original.

```python
import json

with open("result.txt") as f:
    record, claim = map(json.loads, f)
words = [b[:7] + b[i:i+5] for b in record["words"].split()
         for i in range(7, len(b), 5)]
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 12, 3, 6)
assert words == sorted(set(words))
assert len(words) == record["size"] == 158208
assert sum(record["unordered_distances"]) == 12514806528
```

The one-CPU offline Docker command in `lts-biology-run:ba0c7bb96b07`
mounted only `run.py` read-only. It took 14.827 seconds including startup
and wrote 917,847 bytes. A repeat under the same limits on Python
3.12.16 took 9.203 seconds and gave identical output. It measured
53,620 KiB peak process RSS with `resource.getrusage`. Both `-O` and
`-OO` exited 1 with empty stdout.

## Construction

Read bit zero at the left. The symbol at position $i$ is entry
$2g_i+t_i$ of ATCG, indexed from zero. Thus $g$ marks GC positions
and $t$ marks T or G. For a label list $L$, let $L(x)$ be the XOR
of the labels selected by the set bits of $x$. The program uses

```text
B    5 14  3  2 13  8 11  4 12  7 10  1
A   11  4  6  8
```

Write $g=p+256q$ with $0\le p<256$. Retain masks of weight six
for which the offset table `C` in the program has $C[p]\ge0$.
Take all low masks satisfying

$$
B(t)= C[p]\oplus A(q).
$$

There are respectively 22, 32, 53, 32 and 22 retained prefixes of
weights 2 through 6. Multiplying by the numbers of possible suffixes
gives $22+4\cdot32+6\cdot53+4\cdot32+22=618$ rows. Exhausting the
4,096 low masks verifies that every checksum has 256 preimages.

### How the offsets were found

I extended the edge construction of #801 and #817 to eight prefix
positions. The cycle through $(10,15,1,2,0,13,5,14)$, including its
closing edge, gives the first eight low labels by XOR of endpoints.
The isolated edges $(11,7),(4,3),(6,12),(8,9)$ give the remaining
labels and their first endpoints give $A$.

Each search vertex assigned an offset to one prefix. Its weight was
$\binom4{6-|p|}$. At most one offset could be chosen per prefix.
Two GC masks can conflict only if equal or separated by a swap.
For a swap of $i,j$, the forbidden checksum differences are
$0,B_i,B_j,B_i\oplus B_j$ because the low difference must vanish
outside these two positions. This tests a swap within the prefix
directly. For a swap with suffix position $j$, first XOR the
corresponding suffix label from $A$ into the offset difference.
The disjoint suffix edges prevent conflicts for suffix-only swaps.

I sampled insertions, deleted conflicting assignments and temporarily
blocked their reinsertion. Restarts from perturbed high-scoring sets
improved an initial 602 rows to 618. The supplied table fully specifies
the result. The verifier needs neither the search nor a random seed.

### Verification of all pairs

The program checks length, alphabet, weight, both recovered masks
and global uniqueness on the literal words. For rows $(g,z),(h,y)$
and any first low mask $t$ with checksum $z$, the map
$\delta\mapsto t\oplus\delta$ sends the entire checksum class
$z\oplus y$ bijectively onto the second row. The distance is
$|(g\oplus h)\lor\delta|$, independent of $t$. Thus for each unordered
pair of different rows, every tested difference represents exactly
256 pairs. Equal values of $(g\oplus h,z\oplus y)$ are counted together.
Within a row, skip zero and count 128 unordered pairs per remaining
difference, since each occurs in both orientations.

| Distance | Unordered pairs |
| ---: | ---: |
| 3 | 6,973,440 |
| 4 | 36,768,000 |
| 5 | 147,680,256 |
| 6 | 525,516,800 |
| 7 | 1,301,971,968 |
| 8 | 2,387,924,736 |
| 9 | 3,182,793,728 |
| 10 | 2,886,807,552 |
| 11 | 1,616,385,024 |
| 12 | 421,985,024 |

A separate C++ audit decoded the list using ACGT order and compared
all 12,514,806,528 unordered pairs individually. Its histogram agreed
in every bin.

### Exchanges of up to 12 words

For an outside word $x$ let $N(x)$ be the chosen words within distance
two. At fixed GC mask one can flip zero, one or two low bits. At a
different mask the only possibility is a swap with any low differences
on its two positions. `outside` enumerates these possibilities by mask
and checksum. It records neighbors as a GC mask and an XOR offset
relative to the outside low mask. The minimum outside count is four.
Every chosen word has 222 other words in this radius, giving a second
check on the total number of incidences.

Suppose an improving exchange exists. Take an inclusion-minimal
compatible set $X$ of new words with
$|\bigcup_{x\in X}N(x)|<|X|$ and union size at most 12. Each word
in the union must occur in at least two neighborhoods. Otherwise
removing its sole incident member from $X$ preserves the strict
inequality. This gives a short exhaustive test.

Root at a word in the least (mask, checksum) row in $X$. Keep all
low masks relative to that root's low mask. The root's offsets and
all subsequent XOR differences are independent of which of its 256
low masks was used. The verifier tracks neighbors seen once and
neighbors seen more often. Pick a neighbor $(h,u)$ seen once.
For every possible further row incident to it with offset $v$, the
relative low mask is forced to be $u\oplus v$. The inverse lists
are in descending row order, so stopping below the root skips no
member of $X$. Reject distance conflicts and unions larger than 12.
If already at 12, a quick test of another neighbor can reject a
branch before checking the whole union.

Some remaining member of $X$ must cover the selected singleton.
Thus a branch could follow $X$ until there were no singletons.
All 44,996 visited nodes across 12,290 possible root rows still
had a singleton. This rules out the exchange.

## Integer upper certificate

Use $m=228745$. Every larger ordinary code has a subset of that
size. I adapted the local and association-scheme dual of #745,
applying it directly to odd $m$ and adding a parity occupancy floor.
All sums over codeword pairs in this section are ordered. Write
$V_k=4096\binom{12}{k}$.

### The association scheme

Let $r$ count changes from GC to AT. The opposite change occurs
equally often. The common GC positions and the common AT positions
each number $u=6-r$. Let $j$ and $t$ count letter differences
on these respective sets. Distance is $2r+j+t$. These triples
classify pairs up to permutations of positions and independent
interchanges of the two letters in either class at each position.
Consequently it suffices to evaluate one pair of each type, as in
`upper_bound`. All these operations preserve the local counts below.

Write $(x)_i$ for the falling factorial and
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. For $(a,b,l)$ use the kernel

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^l (-1)^i\binom li (u-a)_{l-i}(u-b)_{l-i}(r)_i^2,
$$

with value zero if $a>u$ or $b>u$. Here is a Gram representation.
Choose disjoint sets of $a$ GC and $b$ AT positions. Give the word
feature zero if any required membership fails. Otherwise start with
the product of $(-1)^{t_i}$ for the low bits at all selected positions.
Multiply by $g_p-g_q$ for each of an ordered list of $l$ directed
pairs from the remaining positions, with no repeated endpoints.

Sum the products of two words' features over these choices and divide
by $2^l$. The two polynomials count the sign products. A directed
pair gives a positive factor for common GC joined to common AT, and
a negative factor for opposite class changes. Choose $i$ negative
slots, then assign distinct endpoints. Either orientation works
for each slot, accounting for the divisor. This yields exactly the
kernel. Its sum on the code is a sum of squares divided by $2^l$.
The program checks 74 positive integer coefficients and adds each
kernel together with the one exchanging $a,b$.

For $(6,6,0)$ the two selected sets specify the whole GC mask.
In each mask split the $k$ words between even and odd low parity,
with occupancies $e,o$. Its contribution to this kernel is

$$
(e-o)^2=2(e^2+o^2)-k^2\ge k\bmod 2.
$$

Moving one word from the larger bin to the smaller reduces the
sum of squares whenever they differ by at least two. The verifier
checks the balanced value for every $0\le k\le4096$. At odd $m$
some mask has odd occupancy. The two copies of this kernel therefore
give a floor of $2\cdot1036559462400=2073118924800$ for the weighted
Gram sum.

### Counts near a center of weight six

At each center outside the code, let $c=(g,a,i,j,b,s)$ count codewords
at the following displacements in order.

| Count | Displacement |
| --- | --- |
| $g$ | Flip a GC low bit |
| $a$ | Flip an AT low bit |
| $i$ | Flip two GC low bits |
| $j$ | Flip two AT low bits |
| $b$ | Flip one low bit in each class |
| $s$ | Change one position in each direction between the classes |

At most one single flip occurs. Two double flips must use disjoint
positions, and neither may touch a single flip. Two swaps sharing
a GC position and its new letter would differ in at most two places.
So each GC position supports at most two swaps. The same holds
for AT, and a swap must avoid a single flip. Hence

$$
g+a\le1,\quad 2i+b+g\le6,\quad 2j+b+a\le6,\quad
s\le12-2(g+a).
$$

Let $L$ be `LINEAR` and $Q$ the symmetric matrix with upper triangle
`QUAD` in row order. The verifier enumerates all 1,320 nonnegative
integer tuples satisfying the inequalities and checks

$$
72+L\cdot c+\sum_{p,q}Q_{pq}c_p(c_q-[p=q])\ge0.
$$

Sum over $V_6-m$ centers. Each codeword has $(6,6,15,15,36,144)$
centers in these relations, all outside the code. For the quadratic
part enumerate the 222 centers near the first word of each ordered
distinct pair. If the second word is also near, add $Q_{pq}$ for
the two relations. The subtraction on the diagonal of the polynomial
excludes using the same codeword twice.

### Counts at weights five and seven

At a weight-five center let $A$ count codewords reached by changing one
AT position to GC. Let $C$ count words reached by such a change plus
a low flip at another AT position. We have $A\le1$ and $C\le7$,
since two uses of the same low flip in $C$ would give distance at
most two. Thus $(1-A)(7-C)\ge0$.

Every word contributes at 12 centers for $A$ and 72 for $C$.
For a cross term the single change must avoid both positions of
the second word's changes. The ordered type is $(1,0,1)$. Conversely
each such pair determines a unique center by taking the second
word's letter at the first word's GC to AT change and leaving the
rest of the first word unchanged. Writing $N_{rjt}$ for ordered
pair counts yields

$$7V_5-156m+N_{101}\ge0.$$

Exchanging classes gives the analogous inequality at weight seven
with $N_{110}$ and $V_7=V_5$. Multiply each by 3,144.

### Contradiction

Add the three local sums with the multipliers above, scale their
sum by 6,812,467,200 and add the weighted Gram sum. The result is
at least the occupancy floor. Its constant term is
$H=6812467200(72V_6+44016V_5)$. Write $D_0$ for the coefficient
of $m$ including the Gram diagonal. Let $U$ be the largest remaining
pair coefficient across all 133 types of distance at least three.
The exact calculation gives

```text
H                     974603896372592640000
D0                    -4611902509555200
U                     1535500800
H + m D0 + m(m-1) U   -2128253434560000
occupancy floor       2073118924800
gap                   2130326553484800
```

The ceiling is below the floor, excluding $m$. Even the weaker
floor zero would suffice here. An independent calculation using
polynomial multiplication, unordered matchings and direct symbol
changes reproduced these totals. The submitted computation uses
only standard-library integers, with no numerical tolerance.

## Comparison and choice of cell

I compared the four ordinary length-12 cells below. A valid RC code
gives twice as many ordinary words by adjoining all mates. Reverse
complementation preserves distance and weight, and the RC condition
including self comparisons separates the two halves.

The conservative comparison $B$ takes the maximum of the five
benchmark columns, including the unverified 2022 figures. The final
column is the first size that would improve on the selected ratio,
$\lfloor158208B/135522\rfloor+1$. Distance three gave the largest
gain among these trials. This comparison cannot rule out larger
improvements from other constructions.

| Distance | GK ordinary | Twice ASP | Twice owhs RC | Twice open RC | Twice reported 2022 RC | Best checked here | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 118,272 | 118,272 | none | 130,512 | 135,522 | **158,208** | 158,209 |
| 6 | 1,888 | 1,848 | none | none | 2,184 | 1,888 | 2,550 |
| 7 | 183 | 174 | 200 | 248 | 262 | 248 | 306 |
| 8 | 118 | 58 | 124 | none | 82 | 124 | 145 |

The [2022 paper, Table 3](https://www.mdpi.com/2227-7390/10/5/845)
flagged by #820 reports 67,761, 1,092, 131 and 41 RC words for
these distances. Its ordinary Table 2 ends at length ten. I could
not verify the length-12 lists, so I used the doubled figures as
comparison thresholds only. The present construction exceeds even
135,522 by **22,686 words (+16.74%)**.

I read the first [Gaborit–King table of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Its distance-six entry bears the x credit for
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
The [accessible article text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
identifies Table 7 as maximizing over weight but omits its numbers.
I checked SAMP through the updated GK table and its source labels.
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison with the second GK table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
and cross-checked 59,136, 924, 87 and 29 against
[The Art of DNA Strings, Table XII](https://arxiv.org/pdf/1607.00266#page=12).
I included these comparisons even where the table allows a choice
of weight.

I checked all 39 records and 36,696 listed words of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, distinctness, alphabet, length and weight. The distance
audit included the mates of RC entries and covered 494,144,500
unordered pairs. At length 12 the applicable entries are GCRC_n12_d7
with 100 representatives and GCRC_n12_d8 with 62. The 62 come from
owhs. [#60](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/60)
claims ordinary (9,5,4).

On December 14, 2026 I checked changed paths across 734
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #821 and screened 129 matching submission READMEs.
None claimed these four ordinary entries. The relevant RC submissions
are #745 and [#808](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/808).

* At three I reconstructed the 511 rows of #745, checked all swaps,
  and counted 304 fixed words removed from 130,816. The remainder
  gives the doubled benchmark of 130,512.
* At six I tested the two additive parents described in #745 and
  #819. The binary generators pair the $i$th unit bit with the cyclic
  shift by $i$ of 744 or 2634. I checked distance six on all nonzero
  sums. For each parent I tried the $3^{12}$ ways of selecting one
  nonzero binary class form per coordinate. For the 234 forms per
  parent with even total parity I counted weight-six masks in each
  coset of the projected span and multiplied by the kernel size.
  Both maxima were 1,888.
* At seven I reconstructed all 248 words from #808. At eight I used
  the 124 words from owhs including mates. I checked both ordinary
  lists directly, then tested every other word in the weight-six
  layer. The minimum outside conflict count was two in each case,
  attained by 42 and 12 outside words respectively. No two compatible
  candidates had the same two conflicts. Neither code can grow by
  deleting at most two words. I found no closure at eight.

## Credits

I used the row and dual methods of #745, the edge and offset
constructions of #801 and #817, and the exchange checks of #808
and #819. I credit #819 (mrcoven94-118) for ordinary
$A_4^{\mathrm{GC}}(12,4,6)$ and its comparison trials, #820
(mrcoven94-119) for the 2022 paper reference and #821
(mrcoven94-120) for its separate length-11 RC result.
The supplied references also include #812 and #809. The papers and owhs collection above provided the comparison
data.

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

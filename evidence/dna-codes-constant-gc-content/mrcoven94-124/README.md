# 2,046 reverse-complement representatives at (12, 5, 6)

$$
\boxed{2046\le A_4^{\mathrm{GC,RC}}(12,5,6)\le7232}
$$

This adds **198 representatives (10.71%)** to the published lower
bound of 1,848. It exceeds the 1,984 comparison figure in #810 by 62.
That figure counted half a layer before checking mates. Here all
2,046 representatives and their reverse complements form a code of
4,092 distinct words. The minimum distance is five. The minimum
distance to a word's own mate is six.

I claim one secondary cell in the second table. The exact maximum
is open. I also certify that deleting up to three mate pairs and
inserting outside pairs cannot increase this construction's size.

## Reproduction

Run `python -I run.py` under Python 3.12. The first JSON line gives
the table and parameters, the sorted literal representatives in
`words`, two histograms indexed by distance from zero, the exchange
counts and the upper certificate totals. The last line matches
`claim.json`.

```json
{"interval": ["2046", "7232"]}
```

The one-CPU offline Docker run with image
`lts-biology-run:ba0c7bb96b07` and only `run.py` mounted read-only
took 6.682 seconds including startup. It printed 31,204 bytes.
An instrumented repeat under the same limits on Python 3.12.16
took 6.403 seconds, measured peak process RSS of 30,592 KiB with
`resource.getrusage` and produced identical bytes. Both `-O` and
`-OO` exited 1 with empty stdout.

Verification uses only standard-library integers. Neither the search
nor a linear programming solver is required.

## Construction

Write two twelve-bit masks $g,t$, numbering their bits from zero.
At index $i$ encode the two bits as letter $2g_i+t_i$ of ATCG,
numbered from zero. Form $L$ by reading the even indices in increasing
order and $R$ by reading the odd indices in increasing order. Display
the word as $L\,\mathrm{rc}(R)$. This makes reverse complementation
exchange the two blocks. In mask coordinates it swaps the bits of
each adjacent pair in both masks.

Let $A(g)$ and $B(t)$ be the XORs of the columns chosen by the set
bits in each mask.

```text
A    0  157  98  195    0  212  46  201    0   70  142  248
B    1    2   4    8   16   32  64   79  128  179   23   43
```

Require six set bits in $g$, with an even number in each consecutive
block of four. Use all solutions of

$$
B(t\oplus340)=A(g).
$$

There are $6^3$ masks with two bits per block and $6\cdot6$ with
block counts a permutation of 0, 2, 4. The columns of $B$ span eight
bits, so each of the 252 masks contributes 16 words. The verifier
checks that this 4,032-word set is closed under reverse complementation.
The translation by 340 reduces the fixed words from 64 in the
untranslated layer to 32. Drop the fixed words and keep the
lexicographically smaller word in every remaining pair.

| Step | Representatives |
| --- | ---: |
| After removing fixed words | 2,000 |
| Remove the 104 strings in `REMOVE` | 1,896 |
| Insert the 150 strings in `ADD` | 2,046 |

The two sets in the program specify the net change, including the
choice of orientation. The verifier checks that each removal is
present and each insertion is new.

### Finding the construction

I adapted the three parity blocks of [#812](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/812)
to an involution without fixed positions. I searched binary
four-dimensional kernels of minimum weight at least five that are
invariant under swapping adjacent coordinates. To generate them,
I paired generator columns $v,Tv$ for binary linear involutions $T$
on four bits. I reduced equivalent cases by permuting the six pairs
and flipping their orientations.

For a class difference $u$, forbid every syndrome $B(v)$ for which
$|u\lor v|<5$. This tests a proposed class checksum since the
difference of two low masks ranges over the entire syndrome fiber.
Only differences of two and four class bits need testing between
distinct masks. Within a block, normalize the first column of $A$
to zero using even parity. Choose three columns consistent with
the induced swap on syndromes, then test two-bit differences in
each of two blocks together. Finally try translations whose XOR
with their swapped copy belongs to the low kernel.

I first added 16 outside pairs to the 2,000. I then built a conflict
graph containing the current pairs and admissible outsiders with
at most five current neighbors. Each proposed insertion evicted its
conflicts. I temporarily barred their reinsertion, filled free
vertices and periodically returned to the best set. Rebuilding the
graph at 2,040 gave the final 2,046. The search procedure has no
role in the validity of the code.

### Direct check

The program constructs literal mates by reversing strings and
exchanging A with T and C with G. It checks length, alphabet,
GC weight, all self-distances and distinctness of the doubled list.
From each displayed string it recovers two bit masks for membership
in GC and TG. Hamming distance is the population count of the OR
of their two XOR differences. Every unordered pair in the doubled
list is checked, including all $2046^2$ comparisons between the two
halves. A separate C++ check compared the printed strings and their
mates character by character and reproduced both columns.

| Distance | Unordered pairs | Of which own mates |
| ---: | ---: | ---: |
| 5 | 159,674 | 0 |
| 6 | 373,590 | 372 |
| 7 | 794,304 | 0 |
| 8 | 1,580,865 | 379 |
| 9 | 2,185,472 | 0 |
| 10 | 1,925,122 | 538 |
| 11 | 1,031,322 | 0 |
| 12 | 319,837 | 757 |
| Total | 8,370,186 | 2,046 |

## Exchanges of up to three pairs

For each admissible outside pair take the set of selected pairs
conflicting with it. It suffices to compare one outside orientation
against both words of each selected pair because reverse complementation
preserves distance.

In the displayed coordinate order, enumerate all weight-six GC masks
$g$ up to reversal. Bit $t$ of a large integer represents one of the
4,096 TG masks. If a selected word differs from $g$ in $k$ class
bits, it conflicts exactly when at most $4-k$ of the remaining
positions differ in their TG bits. The program intersects bitsets
for exact counts on the first six positions with those for cumulative
counts on the last six. It ORs the two mate results before incrementing
two binary counter planes and a permanent overflow flag at four.
For every surviving outside pair it checks the self-distance,
keeps one orientation and recomputes the neighbor set directly.

| Size | Outside pairs of this degree | Connected unions | Most pairs freed |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 |
| 1 | 24 | 24 | 1 |
| 2 | 126 | 126 | 2 |
| 3 | 747 | 801 | 3 |

Connect neighbor sets that intersect. Each component needs all
deletions in its union, and different components need disjoint
deletions. A connected union of size at most three is either a
single neighbor set or the union of two overlapping two-element
sets. The verifier enumerates these possibilities and counts all
outside pairs whose neighbor sets are contained in each union.
Even before checking mutual distances, no component frees more
pairs than it removes. An independent scan using packed masks
gave the same counts by degree.

## Integer upper certificate

If there were 7,233 representatives, adjoining mates would give
$m=14466$ distinct words of weight six with minimum distance five.
The self and cross conditions give disjoint halves. Reversal and
complementation preserve weight and distance. A larger family would
contain a subset of this size.

In an ordered pair let $r$ count changes from GC to AT. There are
also $r$ changes in the other direction, leaving $u=6-r$ common
positions of each class. Write $j,t$ for disagreements within the
common GC and AT positions. The diagonal has $(r,j,t)=(0,0,0)$.
The program visits all 118 allowed off-diagonal triples with
$0\le r\le6$, $0\le j,t\le u$ and $2r+j+t\ge5$.

### Association-scheme kernels

Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use $(x)_k$ for the
falling factorial. For a triple $(a,b,\ell)$ the kernel vanishes
if either $a$ or $b$ exceeds $u$. Otherwise it equals

$$
K_a(u,j)K_b(u,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

To see positive semidefiniteness, choose disjoint sets of $a$ GC
and $b$ AT positions. A feature is zero if its word fails a class
test. Otherwise multiply letter signs on the selected positions,
using positive signs for A and C and negative signs for T and G.
Multiply also by $g_p-g_q$ for each of an ordered list of $\ell$
disjoint ordered pairs of unused positions. Here $g$ denotes the
GC indicator.

Sum products of features on the two words over all choices. The
two sign sums give the polynomial coefficients above. A positive
contrast uses a common GC and a common AT position. A negative
one uses two opposite class changes. Choosing the $i$ negative
contrasts and counting distinct endpoints gives the binomial and
falling factorials. Either orientation contributes equally, so
division by $2^\ell$ gives exactly the displayed kernel. As a
scaled Gram matrix, its sum over ordered pairs is nonnegative.

### Occupancy kernels

For $(a,b,0,0)$ count the shared patterns of $a$ exact GC and $b$
exact AT letters. The kernel is $\binom{u-j}a\binom{u-t}b$.
There are $P=2^{a+b}\binom{12}a\binom{12-a}b$ possible patterns
and $L=m\binom6a\binom6b$ incidences. The ordered sum equals the
sum of squared occupancies. Write $L=qP+e$ with $0\le e<P$.
Summing $(h-q)(h-q-1)\ge0$ over integer occupancies $h$ gives
the lower bound $(P-e)q^2+e(q+1)^2$.

### Contradiction

An offline linear program suggested the 57 triple and two quadruple
multipliers in `COEFF`. The verifier checks their integer values
and index ranges and evaluates each kernel in both class orders,
interchanging $j,t$. The occupancy lower bound is the same in
both orders because the class sizes agree.

Write $A$ for the combined diagonal, $B$ for the largest allowed
off-diagonal score and $F$ for the weighted occupancy lower bound
including both orders. The ordered sum must be at least $F$ and
at most $mA+m(m-1)B$. Integer evaluation gives

```text
A                        20000000000000274890
B                             151736215120102
F                    321073319031824496260880
F - mA - m(m-1)B          2411319950743331760
```

The positive difference excludes 14,466 words. Hence $2M\le14465$
and $M\le7232$. A separate calculation expanded the sign polynomials
by multiplication, counted contrasts recursively by their first
pair and maximized $(2q+1)L-q(q+1)P$ over $0\le q\le m$. It gave
the same four totals.

## Comparison and scope

For each of the five GC+RC cells, let $B$ be the strongest lower
bound in the source columns. The last column gives the first size
strictly beating the chosen ratio, $\lfloor2046 B/1848\rfloor+1$.
The ranking is among the trials screened here. It gives no global
bound on the percentage possible in another cell.

| $(n,d,w)$ | GK 2010 | ASP 2012 | Survey XII | owhs | Trial or restricted ceiling | Needed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (12,4,6) | 14,624 | 14,784 | 14,784 | absent | 15,104 | 16,369 |
| (12,5,6) | 1,381 | 1,848 | 1,848 | absent | **2,046** | 2,047 |
| (12,6,6) | 924 | 924 | 924 | absent | 944 | 1,024 |
| (14,4,7) | 192,192 | 192,192 | 192,192 | absent | 153,600 | 212,785 |
| (14,7,7) | 749 | 796 | 796 | absent | 640 | 882 |

I read the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
The page credits Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005)
for x entries in the ordinary table. I checked
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
directly in [Table 8](https://figures.academia-assets.com/99736589/table_009.jpg),
which allows a choice of weight, and against
[Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
All five values agree with Limbachiya, Rao and Gupta,
[The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
All five cells are in XII. XIII starts at distance ten.

I checked all 39 entries and 36,696 listed words in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for counts, alphabet, length, weight, distinctness and distance.
Adjoining mates for RC entries gave 494,144,500 unordered comparisons.
The length-12 RC entries are at distances seven and eight, the
length-14 entries at nine and ten.

At length 12 and distance four I reproduced the six conflicting
swaps of #745. They form a matching. Twenty masks consist of three
complete pairs. Flipping the first singly occupied pair matches the
other 904 masks into conflicts. Using whole checksum rows gives at
most $(20+904/2)64/2=15104$ pairs. At six I tried the cyclic rows
from 744 and 2634 in #745. For each choice of a nonzero binary GC
form on each mirrored pair giving even weights, I tested all paired
class translations. The largest layer had 1,888 words before mate
checks.

At length 14 and distance four I used the trial in [#715](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/715)
and #810 with one mirrored column pair omitted, giving 1,200
groups of 128. At seven I searched diagonal cosets as in #732.
For seven base-four digits with GC in the low bit, the span $U$
of 8738, 10280, 10880, 13006, 8157, 4545, 9287 gave a trial tying
#732. For each $(v,p)$ below, form $(p+u,p+u+v)$ for all $u\in U$
using XOR. Display the first block followed by the reverse complement
of the second. The weight-seven slice had 1,280 words, closed under
block exchange, with minimum distance seven.

```text
(2169,42) (1046,20) (6015,59) (10843,82) (13661,67) (4676,96)
(8615,92) (15871,38) (1504,109) (7299,53) (8157,94) (16033,77)
```

On December 14, 2026 I checked changed paths for all 738
[open Biology pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #825 and checked the 132 matching submission summaries.
None claims any of these five RC cells. #804, #812 and #819 cover
ordinary codes. The figures in #808 and #810 are comparisons for
these cells.

## Related work and credits

The construction builds on the block checks of #812. The exchange
test adapts the bitset methods of [#808](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/808)
and [#810](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/810).
The upper check adapts the positive semidefinite and occupancy
verification in #808 with new multipliers for distance five.

Prior submissions on this problem include the following.

#824 (mrcoven94-123), #823 (mrcoven94-122), #822 (mrcoven94-121),
#821 (mrcoven94-120), #820 (mrcoven94-119), #819 (mrcoven94-118),
#818 (mrcoven94-117), #817 (mrcoven94-116), #812 (mrcoven94-115),
#811 (mrcoven94-114), #810 (mrcoven94-113), #809 (mrcoven94-112),
#808 (mrcoven94-111), #807 (mrcoven94-110), #806 (mrcoven94-109),
#805 (mrcoven94-108), #804 (mrcoven94-107), #803 (mrcoven94-106),
#802 (mrcoven94-105), #801 (mrcoven94-104), #800 (mrcoven94-103),
#799 (mrcoven94-102), #797 (mrcoven94-101), #796 (mrcoven94-100),
#793 (mrcoven94-99), #792 (mrcoven94-98), #791 (mrcoven94-97),
#790 (mrcoven94-96), #789 (mrcoven94-95), #788 (mrcoven94-94),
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

# 15,744 reverse-complement representatives at (12, 4, 6)

$$
\boxed{15744\le A_4^{\mathrm{GC,RC}}(12,4,6)\le 33041}
$$

This adds **960 representatives (+6.49%)** to the published 14,784.
The 15,744 words and their reverse complements form a code of 31,488
distinct words of GC weight six. The minimum distance is four, both
overall and between a word and its own mate.

I claim one secondary cell in the second table. The maximum remains
open. For this construction I also certify that no exchange removing
at most seven mate pairs can increase its size.

## Reproduction

Run `python -I run.py` with Python 3.12. There is no input. The first
line of stdout is JSON with the table, parameters, size, the sorted
list of literal representatives in `words`, distance counts indexed
from zero, exchange results and integer upper certificate. The last
line matches `claim.json`.

```json
{"interval": ["15744", "33041"]}
```

The official offline run in `lts-biology-run:ba0c7bb96b07` with one
CPU and only `run.py` mounted read-only took 6.055 seconds including
startup and printed 236,782 bytes. A repeat under the same limits
on Python 3.12.16 took 7.175 seconds, measured peak process RSS of
39,168 KiB with `resource.getrusage` and gave byte-identical stdout.
Both `-O` and `-OO` exited 1 with empty stdout. Verification uses
only standard-library integers and requires no solver.

## Construction

Use two 12-bit masks $g,t$, with positions numbered from zero.
At position $i$ use letter $2g_i+t_i$ in zero-based ATCG order.
Thus $g$ marks membership in GC. For each mask let $A(g)$ or $B(t)$
be the XOR of its selected columns.

```text
A   12 15 20  6  9  4 18  2  0 26 21  3
B   33 37 59 60 51 61 50 52 42 55 49 39
S   11  4  7  8  1  6  5  2  3 10  9  0
```

For each of the 492 pairs $(g,z)$ in `ROWS` take every $t$ with
$A(g)\oplus B(t)=z$. Each value of $B$ occurs 64 times. There
are 490 masks, two of which have two distinct keys. This yields
$492\cdot64=31488$ words.

Read the symbols at positions $(0,1,2,3,5,9)$ as block $L$ and
those at $(11,4,7,8,6,10)$ as block $R$. Display
$L\,\mathrm{rc}(R)$. Taking the reverse complement exchanges the
blocks. In the masks it applies the permutation $S$ to both $g$
and $t$. The program checks that this preserves the full set and
fixes no word. Keep the lexicographically smaller string in each pair.

### Finding the rows

I used the checksums of [#819](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/819)
and looked for fixed-point-free coordinate involutions that preserve
the six conflicting swaps as a matching. I tested for a binary
linear map $T$ with $T(B_i)=B_{S(i)}$ and $T(A_i)\oplus A_{S(i)}$
constant. For the displayed $S$ that constant is 6. It cancels on
weight-six masks, so the mate of a row has mask $Sg$ and key $T(z)$.

I joined each row to its mate and treated the resulting orbit as
a single choice. For two rows with mask difference $u$, a conflict
occurs precisely when their key difference belongs to

$$
\{A(u)\oplus B(v): |u\lor v|<4\}.
$$

Here $|\cdot|$ counts set bits. Indeed, every such $v$ translates
a member of the first row to the second when the checksums agree.
Within one row, any nonzero difference has weight at least four
because no one, two or three distinct $B$ columns sum to zero.

I discarded orbits with conflicts between distinct rows and scored
each by its number of words after removing fixed points. I started
with compatible orbits from the #819 rows. I tried insertions that
evicted few words, temporarily blocked reinsertion of the displaced
orbits and periodically returned to the best solution. The keys
came from the binary span of 6, 15, 22 and 32.

This gave 492 rows with 64 fixed words, or 15,712 representatives.
I held all rows constant except those with exactly two GC positions
in each of the three blocks

```text
(0,9,10,11)   (1,8,3,4)   (2,6,5,7)
```

For those masks I allowed all 64 keys and optimized over compatible
orbits by binary integer programming. Replacing 68 rows with 68 others
removed every fixed point. The verifier uses only the final rows.

## Direct verification

The verifier constructs each mate from the letters, reversing the
string and exchanging A with T and C with G. It checks length,
alphabet, weight and distinctness of all $2M$ strings, and computes
each self-distance directly.

For each string and coordinate it forms a bit vector whose bit $j$
records a mismatch with string $j$. Four counter planes add all
twelve vectors using XOR for the sum and AND for carry. Each bit
index stays with the same partner. A count is at least four exactly
when its four or eight plane is set, since the largest count is
twelve. The verifier requires that condition at every index except
the diagonal. This includes all $M^2$ comparisons of representatives
with mates. For the histogram it splits the later indices by all
four planes to count each unordered pair once.

| Distance | Unordered pairs | Of which own mates |
| ---: | ---: | ---: |
| 4 | 2,048,896 | 576 |
| 5 | 5,753,344 | 0 |
| 6 | 20,363,264 | 1,152 |
| 7 | 50,925,056 | 0 |
| 8 | 97,499,264 | 5,376 |
| 9 | 122,017,280 | 0 |
| 10 | 117,516,288 | 4,224 |
| 11 | 62,501,376 | 0 |
| 12 | 17,106,560 | 4,416 |
| Total | 495,731,328 | 15,744 |

A separate C++ check read the emitted words, made the mates and
compared every unordered pair character by character. Both columns
agreed.

## Exchanges of at most seven pairs

For each outside pair with self-distance at least four, its neighbors
are the selected pairs that must be deleted to insert it. One outside
orientation suffices because reverse complementation preserves distance.

Enumerate GC masks up to $S$, and for each mask enumerate all
64 keys. A selected row with mask $p$ and key $k$ contributes one
hit for each short difference $(u,v)$ with $u=g\oplus p$ and
$z=k\oplus A(u)\oplus B(v)$. For a given $t$ the hit is the word
$(p,t\oplus v)$. Hits are distinct. More than 14 hits therefore
require at least eight deletions. For the remaining rows enumerate
their low masks, check self-distance, retain one orientation and
identify each hit with its mate before counting.

| Size | Outside pairs of this degree | Connected unions of this size |
| ---: | ---: | ---: |
| 0 | 0 | 0 |
| 1 | 0 | 0 |
| 2 | 1,168 | 840 |
| 3 | 2,176 | 2,176 |
| 4 | 704 | 1,328 |
| 5 | 3,264 | 3,392 |
| 6 | 5,440 | 7,488 |
| 7 | 4,672 | 13,888 |

A separate enumeration from selected words using all short
displacements reproduced the degree counts.

Connect outside pairs whose neighbor sets intersect. Any connected
component can be built by adding one intersecting set at a time.
Starting with individual neighbor sets, the program enumerates all
such unions of size at most seven, merging duplicates. For each
union it counts all outside pairs whose neighbor sets it contains.
This count never exceeds the union size, even ignoring conflicts
among the insertions. Different components of a proposed exchange
require disjoint deletions, so summing over components proves the
claim.

## Integer upper certificate

Suppose there were at least 33,042 representatives. Keep exactly
that many and adjoin their mates. Reverse complementation preserves
GC weight and distance, and the cross and self conditions give
disjoint halves. This would give $m=66084$ distinct words.

For an ordered pair write $r$ for the number of changes from GC to
AT. There are also $r$ opposite changes, leaving $u=6-r$ common
positions of each class. Write $j,t$ for the numbers of disagreements
within the common GC and AT positions. The diagonal is $(0,0,0)$.
The verifier considers all 127 off-diagonal triples with
$0\le r\le6$, $0\le j,t\le u$ and $2r+j+t\ge4$.

### Positive semidefinite kernels

Let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_h$ denote
a falling factorial. For index $(a,b,\ell)$ take zero if either
$a$ or $b$ exceeds $u$. Otherwise use

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

For a Gram representation choose disjoint sets of $a$ GC and $b$
AT positions. Give a word feature value zero if any selected class
fails. Otherwise multiply its letter signs on these positions,
positive for A and C and negative for T and G. Also multiply by
$g_p-g_q$ for each of an ordered list of $\ell$ disjoint ordered
pairs of unused positions, with $g$ the GC indicator.

Sum products of features on the two words over all choices. The sign
sums give the polynomial coefficients. A positive contrast needs one
common GC and one common AT position. A negative contrast needs two
opposite class changes. Choosing which $i$ contrasts are negative
and counting distinct endpoints gives the binomial and falling
factorials. Both orientations contribute equally. Dividing the Gram
matrix by $2^\ell$ gives the displayed kernel, so its sum over all
ordered pairs is nonnegative.

### Integer occupancies

For $(a,b,c,e)$ count shared patterns specifying $a$ exact GC letters,
$b$ exact AT letters and another $c$ GC and $e$ AT positions by
class only. All positions are distinct. The kernel is

$$
\binom{u-j}{a}\binom{u-t}{b}\binom{u-a}{c}\binom{u-b}{e}.
$$

The numbers of possible patterns and total incidences are

$$
P=2^{a+b}\binom{12}{a}\binom{12-a}{b}\binom{12-a-b}{c}
\binom{12-a-b-c}{e},\qquad
L=m\binom6a\binom6b\binom{6-a}{c}\binom{6-b}{e}.
$$

The ordered sum equals the sum of squared pattern occupancies.
Write $L=qP+s$, $0\le s<P$. Summing $(h-q)(h-q-1)\ge0$ over
integer occupancies $h$ gives the floor $(P-s)q^2+s(q+1)^2$.

### Contradiction

An offline linear program gave the same multipliers as #819 for
the doubled size. The verifier checks all 62 triple and three
quadruple indices and their positive integer weights in `COEFF`.
It adds each kernel in both class orders, exchanging $j,t$. The
occupancy floor is identical in both orders because the classes
have equal size.

Let $A$ be the combined diagonal, $B$ the largest allowed
off-diagonal value and $F$ the weighted sum of occupancy floors
in both orders. The ordered sum must be at least $F$ and at most
$mA+m(m-1)B$. The exact values are

```text
A                        19999999999999854778
B                                      147847
F                   1321711296323146142801904
F - mA - m(m-1)B         31295677503607229268
```

The positive gap excludes 66,084 words. Thus $M\le33041$.
A second calculation multiplied the sign polynomials directly,
counted contrasts recursively by their first pair and maximized
$(2q+1)L-q(q+1)P$ over $0\le q\le m$. It matched all four values.

## Comparison and scope

I compared four GC+RC cells using the strongest published value $B$
in each row. The last column is the smallest integer strictly beating
the selected ratio, $\lfloor15744 B/14784\rfloor+1$. The ranking
applies to the trials screened here. Other constructions could
change it.

| $(n,d,w)$ | GK 2010 | ASP 2012 | Survey XII | owhs | Trial or restricted ceiling | Needed |
| --- | ---: | ---: | ---: | --- | ---: | ---: |
| (12,4,6) | 14,624 | 14,784 | 14,784 | absent | **15,744** | 15,745 |
| (12,6,6) | 924 | 924 | 924 | absent | 944 | 985 |
| (14,4,7) | 192,192 | 192,192 | 192,192 | absent | 187,776 | 204,673 |
| (14,7,7) | 749 | 796 | 796 | absent | 640 | 848 |

I checked the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
The page credits Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005) for
entries marked x in the ordinary table. I used the values from
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
directly from [Table 8](https://figures.academia-assets.com/99736589/table_009.jpg),
which allows a choice of weight. All four agree with Limbachiya,
Rao and Gupta, [The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
The four entries occur in XII. XIII begins at distance ten.

I checked all 39 records and 36,696 listed words in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, distinctness, length, alphabet, GC count and distance.
Including mates for the RC records gave 494,144,500 unordered
distance comparisons. The length-12 RC records have distances
seven and eight. Those at length 14 have distances nine and ten.

I screened changed paths for all 741
[open Biology pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #828 and checked the 134 matching submission summaries.
None claims any of these four RC cells. The length-12 distance-four
claim in #819 and length-14 distance-seven claim in #804 cover
ordinary codes. The 15,104 in #745 and #826 is a comparison for
a restricted choice of checksum rows. The result here exceeds that
figure by 640 pairs.

### Other trials

At length 12 and distance six I repeated the cyclic screen of
[#745](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/745).
Use binary rows $(e_i,R_i)$ where $R_i$ is the cyclic shift by $i$
of 744 or 2634 in twelve bits. Each span has minimum symbol
weight six. I tried the three nonzero binary GC forms independently
on each pair $i,i+6$, using the same form within a pair. For
projections with all weights even I tried every translation
flipping both class bits on selected pairs. Each generator choice
gave at most 1,888 words of weight six before mate checks.

At length 14 and distance four I tested a restriction of the
[#715](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/715)
trial. Remove columns 0 and 15 of the affine ovoid of
[#707](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/707).
Use coefficients $t_i+u g_i$ with $u^2=u+1$ and model the mate
as reversing both masks by complementing the second half on display.
Allow a single checksum and its reflected checksum, choosing at
most one orientation per reversal pair of GC masks. Each retained
mask pair contributes 128 representatives.

Pack the four checksum digits low first, using 2 for $u$. Reflection
on the columns acts linearly on syndromes as in #707. For odd GC
weight the possible XOR differences between the two keys are
20, 40, 84, 104, 148, 168, 212 and 232. For each difference join
two weight-seven masks differing by one swap if that difference
is realized by a displacement of symbol weight below four with
the given swap. Retained adjacent masks must have the same key.
Hence any path from a mask to its reversal must lose at least
one reversal pair.

I searched from masks in increasing integer order, skipping the
larger of each reversal pair. I used breadth-first paths with
successive edge limits 1, 3, 5, 7, 9 and lexicographic position
pairs for swaps. After each success I removed the path and its
reversal. The respective numbers of disjoint obstructions were
249, 263, 301, 268, 265, 298, 327 and 335. This gives the restricted
ceiling $(1716-249)128=187776$. The earlier trial in #715 found
153,600.

At length 14 and distance seven I reproduced the diagonal trial
from [#826](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/826).
Using its twelve $(v,p)$ rows and seven binary generators for $U$,
I retained the weight-seven pairs $(p+x,p+x+v)$ for $x\in U$,
with addition by XOR. The 1,280 words were closed under block
exchange and their minimum distance was seven.

## Related work and credits

The checksums and distance counter adapt #819. The mate action
uses the two-block display of #826. The exchange certificate builds
on [#808](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/808)
and #826. The integer upper check uses the kernels of #819 and
the verifier structure of #826.

Prior submissions include #827 (mrcoven94-125), #826 (mrcoven94-124)
for $A_4^{\mathrm{GC,RC}}(12,5,6)$ and the following.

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

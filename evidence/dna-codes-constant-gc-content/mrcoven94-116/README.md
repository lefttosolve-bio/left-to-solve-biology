# 39,552 ordinary constant-GC words at (11, 3, 5)

$$
\boxed{39{,}552\le A_4^{\mathrm{GC}}(11,3,5)\le61{,}255}
$$

This first-table construction adds **6,916 words (+21.19%)** to
32,636 in the [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html).
The exact maximum remains open. The code also resists every exchange
that deletes at most nine words and inserts more than it deletes.

## Reproduction

Run `python -I run.py` in Python 3.12. No inputs or packages are
needed. The first JSON line contains the parameters, all 39,552
literal strings in `words`, the unordered distance histogram indexed
from zero, the exchange counts and the upper certificate. The last
line matches `claim.json`.

```json
{"interval": ["39552", "61255"]}
```

The official offline one-CPU Docker run in
`lts-biology-run:ba0c7bb96b07` with only `run.py` mounted took
13.797 seconds including startup and wrote 554,399 bytes. An
instrumented repeat under the same limits on Python 3.12.16 took
14.798 seconds, measured 20,960 KiB peak process RSS with
`resource.getrusage` and gave identical output. Both `-O` and
`-OO` exited 1 with empty stdout.

## Construction

Write the letter at position $i$ as entry $2g_i+t_i$ of ATCG,
numbered from zero. Read bit zero at the left. The two 11-bit masks
mark GC membership and the choice within each class. Write $B(t)$
for the XOR of the labels selected by $t$ in the first row below,
and $A(z)$ for the corresponding XOR in the second row.

```text
B    5 11  1  3  6 10  9 14  2 15  8
A   12 13  0  9 15
```

Split $g=p+64z$, with $0\le p<64$. Use this table $C$ starting at
index zero, with a dot indicating an omitted entry.

```text
14  .  4  5  . 12 15  .  5  4  . 14 14  .  4  5
 . 15 12  .  0  4  . 14 13  .  7  6  . 15 12  .
 0  1  . 11 11  .  1  0  . 10  9  .  0  1  . 11
 8  .  2  3  . 10  9  .  3  2  .  8  8  .  2  .
```

Keep every weight-five mask with an entry at $p$. For that mask
take the entire row of low masks satisfying

$$
 B(t)= C[p]\oplus A(z).
$$

There are 309 retained masks and 128 words per row. The four-bit
checksum takes each value equally often, as checked by enumerating
all 2,048 inputs.

### Finding the table

I used the edge labelling idea from [#801](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/801).
The first six positions come from consecutive edges of the cycle
$(4,1,10,11,8,14)$, including the closing edge. The remaining five
edges are $(12,5),(13,3),(0,2),(9,6),(15,7)$. Each low label is
the XOR of the two endpoints. The five isolated edges supply the
first endpoints in $A$.

The search let each six-bit prefix choose its own checksum offset
or omit itself. Its weight in the objective was
$\binom{5}{5-|p|}$. I inserted entries, removed conflicting entries
and temporarily blocked their reinsertion. This search need not be
repeated. Within a row, the distinct nonzero labels forbid differences
of weight one or two. Different GC masks can conflict only if they
swap two bits $i,j$. Then their checksum difference must belong to
$\{0,B_i,B_j,B_i\oplus B_j\}$, since the low difference must vanish
off those two positions. This supplies a short test for conflicts.

### Checking the strings

The program checks every string's length, alphabet and GC count,
then checks uniqueness. For each literal string it compares all
strings in parallel using one bit per partner. At a position the
mismatch mask advances the sets with at least one, two and three
mismatches, updating the highest threshold first. After eleven
positions the third set must contain exactly the other 39,551 strings.
This tests both directions of every pair.

For a second count, the distance is the weight of the bitwise OR
of the two mask differences. Between different rows of checksums
$s,s'$ each low difference of checksum $s\oplus s'$ occurs 128 times,
once per first low mask. Within a row, each nonzero difference
of checksum zero occurs 64 times on unordered pairs. An independent
C++ check recoded the printed letters as four-bit unit vectors and
counted agreements directly on all 782,160,576 pairs. The counts agree.

| Distance | Unordered pairs |
| ---: | ---: |
| 3 | 1,359,168 |
| 4 | 6,087,872 |
| 5 | 21,516,736 |
| 6 | 66,117,952 |
| 7 | 134,783,808 |
| 8 | 199,383,296 |
| 9 | 199,082,816 |
| 10 | 120,390,592 |
| 11 | 33,438,336 |

## Exchanges of up to nine words

For each outside word $x$ of weight five let $N(x)$ be the set of
codewords at distance below three. For a set of outsiders take the
union of these neighborhoods. Every outside word has at least two
neighbors. The program counts all $462\cdot2048-39552=906624$
outside words by neighborhood size.

Suppose an exchange gained words with at most nine deletions. Among
the inserted words choose an inclusion-minimal set $S$ with
$|N(S)|<|S|$. The entire insertion has this inequality since all
its neighbors must have been deleted. Write $k=|N(S)|\le9$.
Minimality gives $|S|=k+1$ and every neighbor must occur for at
least two members of $S$, by considering each single removal from $S$.

Fix $x\in S$ with $d_x=|N(x)|$. Those other members of $S$ whose
neighborhoods avoid $N(x)$ have at most $k-d_x$ neighbors together.
By minimality there are at most $k-d_x$ such members. Thus at least
$d_x$ others share a neighbor with $x$. They must be separated
from $x$ and each other by distance at least three and require at
most $9-d_x$ distinct additional deletions together.

The verifier applies these necessary conditions repeatedly. It
represents outsiders by $(g,s)$, with $s=B(t)$. Adding any low
mask of checksum zero preserves the code and acts transitively on
each such row. Store neighbors by high mask and low offset relative
to the outsider. At fixed high mask enumerate low differences of
weight at most two. For a swap enumerate the four differences
supported there. These are all possible neighbors.

For each neighbor, the inverse list gives every outsider sharing it.
If their two offsets to that neighbor are $v,w$, the outsiders'
low difference is exactly $v\oplus w$. This identifies an individual
partner relative to $x$, even if several have the same syndrome.
Discard a row if some neighbor cannot be shared, or if the recursion
`fit` cannot choose $d_x$ distinct compatible partners with the stated
budget. Each branch charges the chosen partner's additional neighbors
and removes those already paid for from later sets. No row containing
a member of $S$ can be discarded while all rows meeting $S$ remain.
The numbers of rows go from 4,644 with degree at most nine to 45,
then 9, then zero. This contradicts the existence of $S$.

## Upper bound for arbitrary ordinary codes

Suppose there are $m=61256$ words. For a pair let $r$ count GC to
AT changes, hence also AT to GC changes. Put $u=5-r$, $v=6-r$.
Let $j,t$ be the numbers of disagreements among the $u$ common GC
and $v$ common AT positions, respectively. The distance is $2r+j+t$.

### Positive semidefinite kernels

Use the ordinary constant-GC association scheme. Define
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and write $(x)_i$ for the falling
factorial. For $a\le u,b\le v$ the kernel with index $(a,b,l)$ is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{l}(-1)^i\binom li
(u-a)_{l-i}(v-b)_{l-i}(r)_i^2 .
$$

Otherwise it is zero. To see positive semidefiniteness, assign sign
$+1$ to A and C and $-1$ to T and G. Use features indexed by disjoint
sets of $a$ GC and $b$ AT positions, followed by an ordered list
of $l$ unordered pairs, with all positions distinct. Multiply the
signs on the chosen sets, giving zero if a required class is wrong.
For each pair $p<q$ multiply by $X_p-X_q$ with $X$ the GC indicator.

The inner product sums the sign choices to the two polynomial
coefficients. A contrast product contributes $+1$ between a common
GC and a common AT position, or $-1$ between the two opposite
class changes. Choosing the $i$ negative pairs and assigning distinct
endpoints gives the displayed sum. Thus each kernel sums to a squared
norm over all ordered word pairs including the diagonal.

### Occupancy and contradiction

For $a$ exact GC letters and $b$ exact AT letters at distinct specified
positions, the number of shared patterns is
$\binom{u-j}{a}\binom{v-t}{b}$. There are
$P=\binom{11}{a}\binom{11-a}{b}2^{a+b}$ patterns and
$L=m\binom5a\binom6b$ hits. The ordered sum of the shared-pattern
kernel is the sum of squared occupancies. Moving one hit from a
larger to a smaller count decreases this sum if the counts differ by
at least two. Its minimum for $L=qP+s$, $0\le s<P$, is therefore
$(P-s)q^2+s(q+1)^2$.

| $(a,b)$ | Patterns | Hits | Minimum sum | Multiplier |
| --- | ---: | ---: | ---: | ---: |
| (3,4) | 1,478,400 | 9,188,400 | 57,356,400 | 58,358,876,021,725,680 |
| (4,3) | 1,478,400 | 6,125,600 | 25,562,400 | 29,788,088,865,075,396 |

The last two indices in `OCC` are zero. The score adds these weighted
kernels to the 97 Gram kernels with positive integer weights in
`PSD`. I used HiGHS to find candidate multipliers offline. The
certificate uses only the resulting integers, recomputing all scores,
signs of weights and the contradiction exactly.

| Quantity | Value |
| --- | ---: |
| Diagonal score $D_0$ | 61,255,612,028,063,680,716 |
| Maximum $U$ over 105 types of distance at least three | 94,985,149,813,692 |
| Weighted occupancy minimum $F$ | 4,108,710,079,457,110,095,062,400 |
| Ceiling $mD_0+m(m-1)U$ | 4,108,680,495,583,239,189,085,056 |
| Excess of minimum over ceiling | 29,583,873,870,905,977,344 |

The total must be at least $F$ and at most the smaller ceiling.
This excludes 61,256 and any larger code by taking a subset. An
independent check used polynomial multiplication, recursion on
the first contrast and the maximum of $(2q+1)L-q(q+1)P$ over
$0\le q\le m$ for each occupancy bound. It reproduced these integers.

## Comparison across distances

I compared each construction against the largest baseline $B$ in
its row. The final column is $\lfloor39552B/32636\rfloor+1$,
the first size that would give a larger relative gain. Dashes indicate
no corresponding record. These are comparisons of trials. The
other five maxima and the largest gain possible remain undetermined.

| Distance | GK ordinary | Twice ASP | owhs ordinary | Twice owhs RC | Twice open RC | Trial | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 32,636 | 28,810 | - | 29,568 | - | **39,552** | 39,553 |
| 4 | 7,392 | 4,914 | 7,552 | 5,324 | 7,424 | 7,552 | 9,153 |
| 5 | 1,848 | 954 | - | 1,144 | - | 1,848 | 2,240 |
| 6 | 472 | 234 | - | 264 | - | 472 | 573 |
| 7 | 75 | 74 | 80 | - | - | 77 | 97 |
| 8 | 32 | 28 | 33 | - | - | 33 | 40 |

The [Gaborit–King tables of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
credit the distance-six entry to [Smith, Aboluion, Montemanni and Perkins
(SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of its transcription with GK](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports no change at length 11. The six values agree with
[The Art of DNA Strings, Table XII](https://arxiv.org/pdf/1607.00266#page=12).
I included them even though ASP allows a choice of weight.

Adjoining reverse complements doubles an RC code. The operation
preserves distance and weight, and the RC requirement including
self comparisons separates the halves. I checked all 39 records in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Size, distinctness, length, alphabet and weight checks covered 36,696
listed words. With mates included for RC records, the distance checks
covered 494,144,500 unordered pairs.

On December 14, 2026 I checked changed paths across 729
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #816 and screened the 124 matching READMEs. None claimed
the six ordinary cells. [#811](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/811)
claims 3,712 RC pairs at distance four. #455 uses an intermediate
upper bound of 52 at eight in a proof for length thirteen.

### Other trials

* At four I removed every pair of columns in turn from the two
  label arrays of #716, adding bit 128 to each high label. For
  each binary functional nonzero on every column plane I selected
  the nonzero element it killed as low label and either other
  element as high label. I maximized the number of weight-five
  masks in a syndrome modulo the low span, multiplying by the
  low kernel size. At five I used the five shifts of
  $(1,2,2,0,3,3,1)$ in eleven positions as checks over the field
  of four elements, with $2^2=3=2+1$ in binary notation. The two
  labels are the column and its multiple by 2. In both trials I
  verified no sum of nonzero plane elements at fewer than the
  required number of distinct positions vanished.
* At six I took the length-twelve generator rows of #745, an
  identity bit paired with the corresponding rotation of 744 or
  2634. I checked distance by enumeration and shortened at the
  last symbol. For each choice of nonzero binary forms on the
  eleven symbol pairs summing to zero, I maximized the weight-five
  layer over translations. Both parents gave 472.
* At seven and eight I tested unions of cyclic orbits, retaining
  orbits with internal distance at least the target and joining
  two when all cross distances qualified. The checked seeds,
  written as $g+2048t$, were 195809, 208139, 355909, 379061,
  453528, 2029741, 384216 at seven and 227762, 765284, 412755
  at eight. Each orbit has size eleven. At eight I also punctured
  each coordinate of the full 48-word parent of #809 and tested
  all six choices of the GC pair independently at each surviving
  position. The largest weight-five layer there had 29 words.
  The PSD and occupancy search did not close either distance.

## Credits

The checksum search builds on #791 and #801. The score evaluation
adapts the integer dual of #806. The exchange check builds on the
neighborhood methods of #806 and #808. I also credit
[#809](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/809)
for the exact result $A_4^{\mathrm{GC}}(12,9,6)=44$ and its matrix
construction. The following are related submissions and contributors.

#812 (mrcoven94-115), #811 (mrcoven94-114), #810 (mrcoven94-113), #809 (mrcoven94-112), #808 (mrcoven94-111),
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

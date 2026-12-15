# 22 reverse-complement pairs at length nine and distance six

$$
\boxed{22\le A_4^{\mathrm{GC,RC}}(9,6,4)\le 45}
$$

The lower bound adds **one representative (4.76%)** to the 21 in
the second Gaborit–King table and in Aboluion–Smith–Perkins Table 8.
The owhs collection has no RC entry for this cell. Rasool et al.
report 36, which I could not verify. The percentage refers to the
two named tables. The exact maximum remains open.

The 22 pairs are the exploratory result mentioned in #862 and #869.
This submission certifies them for this cell. It also proves that
no exchange removing at most seven pairs improves the code. The upper
bound uses a separate integer dual for each possible pair of endpoint
letters. Four of the sixteen cases can use the self-distance condition
inside the block, reducing the upper bound to 45 representatives.

## Reproduction

Run `python -I run.py` with Python 3.12. The first JSON line contains
the parameters, representatives in `words`, distance histograms,
exchange counts and the five distinct dual calculations. The last
line matches `claim.json`.

```json
{"interval": ["22", "45"]}
```

The verifier uses standard-library integer operations and no input
files. The prescribed offline single-CPU Docker run with only `run.py`
mounted read-only in `lts-biology-run:ba0c7bb96b07` took 4.766 seconds
including startup and printed 1,493 bytes. A measured repeat under
Python 3.12.16 took 4.773 seconds, produced identical bytes and
reported 22,784 KiB peak process RSS and 18,522,112 bytes of cgroup
peak memory. Both `-O` and `-OO` exited 1 with empty stdout.

## Checking the witness

The 22 representatives in `WORDS` give 44 words after adjoining
their reverse complements. The program checks every length, letter,
GC count and mate, then checks distinctness and all 946 unordered
distances directly on strings. This covers both orientations of
every pair, including each representative against its own mate.

| Distance | Unordered pairs of words | Representative with its own mate |
| ---: | ---: | ---: |
| 6 | 502 | 0 |
| 7 | 172 | 6 |
| 8 | 192 | 0 |
| 9 | 80 | 16 |

A symmetry helps describe how the witness was found. Complement
letters at positions 2, 3, 4, 6, 7 and 8, numbering from one.
This involution commutes with reverse complement. The 44 words
split into eleven groups of four under the two maps. In a search
with this symmetry one can discard each group with an internal
conflict, then join groups when all cross distances are at least
six. The verifier checks the symmetry separately. The exchange test does not assume
this symmetry.

## Exchange certificate

The test enumerates all weight-four class masks and all nine-bit
sign masks. A class bit marks C or G and a sign bit marks T or G.
XOR in each plane, followed by OR of the planes, marks exactly the
unequal positions. Reversing both masks and flipping every sign
produces the mate.

Keep the smaller packed member of each pair with self-distance at
least six and discard the 22 selected pairs. This leaves 25,034
outside pairs. The conflict mask of an outside pair marks each
selected representative too close to either orientation. These
two comparisons suffice because taking mates is an isometry.

Only outsiders with at most seven conflicts can enter an improving
exchange of the stated size. For these the program builds a graph
whose edges mean compatibility. For one word and a list of words,
the bit sets in `bad` track at least one, two, three and four
matching positions. Updating in descending order uses each position
only once. Four matches mean distance below six. The test takes the
union of these conflicts for the two orientations.

At each selected pair, `walk` either keeps it and intersects the
candidates with its compatible set, or deletes it if the budget
allows. With $h$ deletions an improvement needs $h+1$ mutually
compatible outsiders. A branch with at most $h$ candidates can be
discarded since the set can only shrink. At each remaining leaf,
`clique` tries the largest index in turn and recurses on its
lower-index neighbors. Every possible clique appears in descending
order. None reaches the required size. Any removed pair later
reinserted can be counted as kept, so this covers arbitrary exchanges
up to the limit.

## Upper bound by endpoint letters

Suppose a code has $M$ representatives. Its union with the mates
has $2M$ distinct words at distance at least six. Group these words
by the ordered pair of first and last letters. Inside a block the
seven interior positions carry the entire distance. Their GC weight
$w$ is four minus the number of GC endpoints.

A block is closed under taking mates exactly when its two endpoint
letters are complementary. In these four blocks the size is even.
Each word has distance seven from its own mate inside the block.
Indeed the middle letter differs and the other differences occur
in reflected pairs, so the distance is odd and at least six.

### Association-scheme kernels

For two interiors let $r$ count GC positions lost, also the number
gained. Write $v=7-w$, $u=w-r$ and $z=v-r$. Let $j,t$ count
disagreements at shared GC and shared AT positions respectively.
The distance is $2r+j+t$ and the agreement count is $E=u-j+z-t$.

The following kernel is positive semidefinite on the weight slice.

$$
P=7[(u-2j)+(z-2t)]+2(uz-r^2).
$$

The two terms in brackets are Gram kernels. At each coordinate give
C and G signs $+1,-1$ and give both AT letters zero, then do the
same separately for A and T. For the last kernel take the vector
of all differences $g_i-g_k$ for $i<k$, where $g$ is the GC mask.
The inner product counts shared GC paired with shared AT positively,
and a loss paired with a gain negatively. Its value is $uz-r^2$.
Thus the sum of $P$ over all ordered pairs including the diagonal
is nonnegative, being a weighted sum of squares.

### Integer occupancy dual

Use the score $F=P+28E$. The program also checks the identity
$P=14E-w^2-v^2$ at every evaluated type. Each agreement contributes
one shared position-letter bin. On $m$ words the fourteen GC bins
receive $mw$ hits and the fourteen AT bins receive $mv$ hits.
For $L=14q+s$ with $0\le s<14$, put

$$
B(L)=(14-s)q^2+s(q+1)^2.
$$

Moving a hit between two counts differing by at least two, from
larger to smaller, decreases the sum of squares. Thus the ordered
sum of $F$ is at least $28[B(mw)+B(mv)]$.

The verifier enumerates every type with distance at least six.
Write $f_0$ for the diagonal, $f$ for the maximum off the diagonal
and $f_*$ for the maximum at odd allowed distance. The ordered sum
is at most

$$
m f_0+[m(m-1)-p]f+p f_*,
$$

where $p=m$ for a closed block and zero otherwise. In a closed
block take exactly $m/2$ whole pairs if available. In other blocks
take any $m$ words. This justifies testing a single excluded size
for each row.

| Interior GC | Closed | Excluded size | Lower total | Upper total | Gap | Block cap | Blocks |
| ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | no | 8 | 3,360 | 3,104 | 256 | 7 | 2 |
| 4 | yes | 6 | 1,960 | 1,872 | 88 | 4 | 2 |
| 3 | no | 8 | 3,360 | 3,104 | 256 | 7 | 8 |
| 2 | no | 5 | 1,596 | 1,585 | 11 | 4 | 2 |
| 2 | yes | 4 | 1,120 | 1,048 | 72 | 2 | 2 |

Every gap is strictly positive. Summing the caps gives
$2M\le 2(7)+2(4)+8(7)+2(4)+2(2)=90$, proving $M\le45$.

## Scope and comparisons

I checked the six RC cells below. A blank denotes no RC entry.
The checked column includes the best verified witness available
to this search, including the owhs witness when it was strongest.

| n, d, w | GK 2010 | ASP 2012 | Survey XII | owhs | Checked | Rasool 2022 report |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8, 3, 4 | 528 | 528 | 528 | 560 | 560 | 617 |
| 8, 4, 4 | 128 | 128 | 128 | 136 | 136 | 148 |
| 8, 5, 4 | 28 | 28 | 28 | 30 | 30 | 42 |
| 9, 6, 4 | 21 | 21 | 19 | | 22 | 36 |
| 10, 5, 5 | 176 | 210 | 210 | | 208 | 271 |
| 10, 7, 5 | 17 | 17 | 17 | 20 | 20 | 27 |

The only positive gain over the maximum of the first four benchmark
columns was $1/21$. I rechecked the earlier 208-pair trial and
obtained a different 208-pair witness using a search over sign
cosets. Both fall two pairs short of 210. Additional searches used
coordinate permutations, letter swaps and unions of compatible
orbits. The ranking applies to the witnesses checked here. Only
the length-nine, distance-six RC cell is claimed.

I used the second [Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, Survey Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
Table XIII starts at distance ten. I also credit Smith, Aboluion,
Montemanni and Perkins ([SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005)).

I checked all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
All 36,696 listed words passed the length, alphabet, weight, size
and distinctness checks. Including the RC mates, all 494,144,500
within-entry unordered distances met their thresholds.

[Rasool et al. (2022), Table 3](https://mdpi-res.com/d_attachment/mathematics/mathematics-10-00845/article_deploy/mathematics-10-00845.pdf#page=18)
gives the last column. The [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. In a different cell, their Table 4 contains
`TGTAGCTACA`, which equals its reverse complement. This prevents
using that example as an RC witness but does not resolve their
report of 36 here.

## Prior work

I checked the changed paths of 780 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #869 and screened the 153 matching submission READMEs.
I found no overlapping RC claim. The claims at #98 (sobrien032-1),
#848 and #858 for matching parameter triples concern ordinary codes.

I credit #869 (mrcoven94-144) for the RC construction at $(9,3,4)$
and the six-cell comparison, #862 (mrcoven94-143) for the earlier
22-pair trial discussion, #860 (mrcoven94-142), #858 (mrcoven94-141),
#855 (mrcoven94-140), #852 (mrcoven94-139) and #849 (mrcoven94-138).
The exchange check draws on #852 and #869. The dual applies the
sign and class contrasts from this series to seven interior positions
and counts the forced own-mate comparisons in closed blocks.
The earlier contributions in this series include the following.

#848 (mrcoven94-137), #846 (mrcoven94-136), #844 (mrcoven94-135),
#840 (mrcoven94-134), #838 (mrcoven94-133), #837 (mrcoven94-132),
#836 (mrcoven94-131), #834 (mrcoven94-130), #833 (mrcoven94-129),
#831 (mrcoven94-128), #830 (mrcoven94-127), #829 (mrcoven94-126),
#827 (mrcoven94-125), #826 (mrcoven94-124), #824 (mrcoven94-123),
#823 (mrcoven94-122), #822 (mrcoven94-121), #821 (mrcoven94-120),
#820 (mrcoven94-119), #819 (mrcoven94-118), #818 (mrcoven94-117),
#817 (mrcoven94-116), #812 (mrcoven94-115), #811 (mrcoven94-114),
#810 (mrcoven94-113), #809 (mrcoven94-112), #808 (mrcoven94-111),
#807 (mrcoven94-110), #806 (mrcoven94-109), #805 (mrcoven94-108),
#804 (mrcoven94-107), #803 (mrcoven94-106), #802 (mrcoven94-105),
#801 (mrcoven94-104), #800 (mrcoven94-103), #799 (mrcoven94-102),
#797 (mrcoven94-101), #796 (mrcoven94-100), #793 (mrcoven94-99),
#792 (mrcoven94-98), #791 (mrcoven94-97), #790 (mrcoven94-96),
#789 (mrcoven94-95), #788 (mrcoven94-94), #785 (mrcoven94-93),
#784 (mrcoven94-92), #783 (mrcoven94-91), #782 (mrcoven94-90),
#780 (mrcoven94-89), #779 (mrcoven94-88), #777 (mrcoven94-87),
#776 (mrcoven94-86), #774 (mrcoven94-85), #773 (mrcoven94-84),
#772 (mrcoven94-83), #770 (mrcoven94-82), #768 (mrcoven94-81),
#767 (mrcoven94-80), #766 (mrcoven94-79), #765 (mrcoven94-78),
#764 (mrcoven94-77), #763 (mrcoven94-76), #762 (mrcoven94-75),
#760 (mrcoven94-74), #759 (mrcoven94-73), #758 (mrcoven94-72),
#756 (mrcoven94-71), #754 (mrcoven94-70), #753 (mrcoven94-69),
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66),
#747 (mrcoven94-65), #746 (mrcoven94-64), #745 (mrcoven94-63),
#744 (mrcoven94-62), #742 (mrcoven94-61), #741 (mrcoven94-60),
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
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).

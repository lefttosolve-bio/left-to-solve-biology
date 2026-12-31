# 5,504 reverse-complement representatives at length 10 and distance 3

$$
\boxed{5504 \le A_4^{\mathrm{GC,RC}}(10,3,5) \le 8898}
$$

This improves the 4,542 in Gaborit–King and ASP Table 8 by
**962 representatives (+21.18%)**. A separate 2022 paper reports
5,914, which I could not verify. See the comparison below.

The code and its mates contain 11,008 distinct words. Every word
has five GC letters. The minimum distance between distinct words is three, and the minimum
distance to a word's own mate is four.

I claim this one secondary cell. The exact maximum remains open.

## Reproduction

Run `python -I run.py` under Python 3.12. The program uses standard
library integer arithmetic, takes no inputs and refuses to run with
assertions disabled. Its first JSON line gives the table, parameters,
all 5,504 literal representatives in `words`, distance histograms
indexed by distance, counts of outside pairs indexed by number of
conflicts, and upper certificate totals. The final line matches
`claim.json`.

```json
{"interval": ["5504", "8898"]}
```

The prescribed single-CPU offline Docker run with only `run.py` mounted
read-only in `lts-biology-run:ba0c7bb96b07` took 10.061 seconds including
startup and wrote 72,068 bytes. A repeat on Python 3.12.16 measured
17,244 KiB peak process RSS with `resource.getrusage` and produced
identical output. Both `-O` and `-OO` exited 1 with empty stdout.

## A four-bit checksum and a residue modulo three

Use masks $g,t$ of ten bits, with bit zero at the leftmost position.
The letter at position $i$ is entry $2g_i+u_i$ of ATCG, indexed from
zero, where $u=t\mathbin{\mathrm{xor}}992$. This flips the low bit
on the last five positions. Thus $g$ marks GC membership and
reverse complementation of the letters simply reverses both $g,t$.
Write $R$ for ten-bit reversal.

Let $A(g)$ and $B(t)$ be the XORs of the selected columns below.

```text
i    0   1   2   3   4   5   6   7   8   9
A    4   6   1   2  10   8   2   1   7   5
B   12  10   9  14   5   4  13  11   8  15
```

A row $(g,z)$ contains every $t$ for which $B(t)=z$. Each row has
64 words, checked by enumerating the 1,024 masks. For every weight-five
$g$, form

$$
h=(g_2+g_3+g_4-g_5-g_6-g_7)\bmod 3.
$$

Each residue occurs 84 times. Omit residue zero. For the other two
use $z=A(g)\mathbin{\mathrm{xor}}(3+h)$, giving 168 rows. The linear
map $J(z)=z\mathbin{\mathrm{xor}}\lfloor z/4\rfloor$ reverses both
column lists and exchanges 4 and 5. Since reversal negates $h$,
the mate of row $(g,z)$ is row $(R(g),J(z))$.

Remove the rows at masks 346 and 661 and their reversals. Insert
the following rows and their mates.

| $g$ | $z$ | $R(g)$ | $J(z)$ |
| ---: | ---: | ---: | ---: |
| 110 | 5 | 472 | 4 |
| 173 | 2 | 724 | 2 |
| 299 | 1 | 850 | 1 |
| 551 | 7 | 913 | 6 |

There are now $168-4+8=172$ rows. Take the lexicographically smaller
word from each mate pair, giving $172\cdot64/2=5504$ representatives.

### How the columns and exchange were found

Within a row, the nonzero distinct low columns exclude differences
in one or two positions. Across different masks the only dangerous
case is a swap at positions $i,j$. A conflict occurs exactly when the
XOR of row checksums is in $\{0,B_i,B_j,B_i\mathbin{\mathrm{xor}}B_j\}$.
These are the four possible low differences supported on those positions.

For the initial rows, view position $i$ as the edge with endpoints
$A_i$ and $A_i\mathbin{\mathrm{xor}}B_i$. If the swap preserves $h$,
the edges must be disjoint. Otherwise one edge must be disjoint
from the other translated by XOR with $4\mathbin{\mathrm{xor}}5=1$.
I searched for two edges in positions 0 and 1 and three in positions
2 through 4, filling their mirrors by $J$. I required distinct nonzero
edge differences, disjoint edges within each residue coefficient
group and the translated test across groups.

I then searched a graph of row assignments paired under reversal.
Inserting an assignment removed conflicting assignments and temporarily
blocked their reinsertion. The exchange above took the count from 84 to
86 pairs of rows. The swap test passes for all 1,400 adjacent pairs of
final masks. The search is unnecessary for verification.

## Checking the code

The verifier constructs the mates from literal letters. It checks
alphabet, length, weight and uniqueness on all 11,008 words. It compares
each representative to its own mate letter by letter. It also checks
all 60,582,528 unordered pairs in the doubled set, including all
$5504^2$ cross comparisons. A position differs exactly when the class
bit or the within-class bit differs. The program counts the set bits
in the OR of the two mask differences.

| Distance | Unordered pairs | Of which own mates |
| ---: | ---: | ---: |
| 3 | 264,448 | 0 |
| 4 | 1,181,824 | 416 |
| 5 | 3,359,232 | 0 |
| 6 | 8,993,920 | 1,216 |
| 7 | 14,926,080 | 0 |
| 8 | 16,763,392 | 2,080 |
| 9 | 11,396,096 | 0 |
| 10 | 3,697,536 | 1,792 |

An independent C++ check reconstructed the mates, tested the letter
constraints and compared the emitted words and mates character by
character. Both histograms agreed.

### No gain from removing up to four pairs

For each unused RC pair with self-distance at least three, record
the selected pairs that must be deleted before insertion. Inspecting
one orientation suffices by RC invariance. The smaller GC mask fixes
this orientation since no even-length palindrome has odd weight.
For a fixed outside word, all possible conflicts have either the
same GC mask and at most two low flips (56 possibilities), or a
swap of GC and AT positions and low changes confined to them
($25\cdot4=100$ possibilities).

The verifier checks 121,600 eligible outside pairs. Each conflicts
with at least two selected pairs. Exactly 1,792 conflict sets have
size two, 2,976 have size three and 13,280 have size four. All sets
of size at most four are distinct. Regard the two-element sets as
edges. The verifier checks that this graph has no triangles or
four-cycles, that no triple contains an edge, and that each recorded
four-set contains at most one smaller recorded set.

A deletion of at most four pairs can only enable insertions whose
conflict sets lie inside the deletion. If a recorded four-set is
present there are at most two such insertions. With only edges, the
induced graph is a forest. A triple on three deletions allows no
edges. On four deletions, one triple allows at most three edges,
two triples allow at most one, and three or four triples allow none.
In every case the insertion count is at most the deletion count.
This argument concerns local changes to this code.

## Upper certificate for arbitrary codes

Suppose 8,899 representatives exist. Adjoining their mates gives
$m=17798$ distinct ordinary words of distance at least three.
The cross constraints ensure disjointness, including for own mates,
and RC preserves distances. A larger code would also give this size
by selecting a subset first.

For a pair of words let $r$ count changes from GC to AT. Exactly $r$
positions change in the opposite direction. Among the $u=5-r$ common
GC positions and $u$ common AT positions let $j,t$ count letter
disagreements respectively. The distance is $2r+j+t$.

### Positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_k$ for a falling
factorial. For each triple $(a,b,\ell)$ in `PSD` use zero if $a>u$
or $b>u$. Otherwise the kernel is

$$
 K_a(u,j)K_b(u,t)
 \sum_{i=0}^\ell (-1)^i\binom\ell i
 (u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC and $b$ AT positions and an ordered
list of $\ell$ disjoint ordered pairs of unused positions. The
corresponding feature vanishes if any class requirement fails.
Otherwise multiply the within-class signs on both sets (positive for
A or C, negative for T or G) and the contrasts $g_p-g_q$ on the
ordered pairs.

In the feature inner product the signs give the two polynomial
coefficients. A positive contrast product uses one common GC and
one common AT. A negative product uses one change in each direction.
Choose the $i$ negative contrasts and count the available positions
without replacement. Dividing by $2^\ell$ for the two orientations
of each contrast gives the displayed kernel. Its sum over ordered
word pairs is a scaled sum of squares.

### Integer occupancies

A quadruple $(a,b,c,d)$ in `OCC` specifies disjoint sets of positions
for $a$ exact GC letters, $b$ exact AT letters, $c$ further GC classes
and $d$ further AT classes. The number of shared patterns is zero
if $a>u$ or $b>u$, and otherwise

$$
 \binom{u-j}a\binom{u-t}b\binom{u-a}c\binom{u-b}d.
$$

The number of patterns and total incidences are

$$
 P=2^{a+b}\binom{10}a\binom{10-a}b\binom{10-a-b}c\binom{10-a-b-c}d,
 \qquad L=m\binom5a\binom5b\binom{5-a}c\binom{5-b}d.
$$

The ordered-pair sum counts squared pattern occupancies. Write
$L=qP+e$ with $0\le e<P$. Summing $(h-q)(h-q-1)\ge0$ over integer
occupancies $h$ gives the lower bound $(P-e)q^2+e(q+1)^2$.

### Contradiction

For each kernel add its copy with $j,t$ interchanged, which exchanges
GC and AT. The two occupancy floors agree since both classes have
size five. Form the score $S$ with the 45 positive weights in `PSD`
and the two in `OCC`. Linear programming supplied candidate weights.
Only the stored integers enter the proof. The verifier checks their
signs and indices and evaluates all 84 allowed off-diagonal classes.

| Quantity | Integer |
| --- | ---: |
| Diagonal $S(0,0,0)$ | 1,000,000,000,000,005,356 |
| Maximum off-diagonal $B$ | 7,045,855,867,316 |
| Weighted occupancy floor $F$ | 20,030,009,628,021,017,529,400 |
| $F-mS(0,0,0)-m(m-1)B$ | 227,693,917,576,683,416 |

The sum of scores must be at least $F$ yet cannot exceed
$mS(0,0,0)+m(m-1)B$. The positive difference excludes 8,899
representatives. An independent calculation multiplied the sign
polynomials, recursed on the first contrast and maximized
$(2q+1)L-q(q+1)P$ over $0\le q\le m$. It reproduced all four integers.

## Comparison and scope

For the five assigned second-table cells I compared each trial to
the largest count in the four specified sources. A blank means no
matching entry. The last column is the first size that would exceed
the selected ratio, $\lfloor5504B_d/4542\rfloor+1$, with $B_d$ the
largest specified count. The comparison ranks the trials I found.
It gives no global optimality guarantee.

| Distance | 2010 | ASP Table 8 | Survey XII/XIII | owhs | Trial | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 4,542 | 4,542 | 4,542 | | 5,504 | 5,505 |
| 4 | 855 | 860 | 860 | 980 | 1,116 | 1,188 |
| 5 | 176 | 210 | 210 | | 187 | 255 |
| 6 | 54 | 54 | 54 | 64 | 66 | 78 |
| 7 | 17 | 17 | 17 | 20 | 16 | 25 |

I used the [Gaborit–King second table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
and its references including Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
Its two changes at length ten are 855 to 860 and 176 to 210.
The same counts appear in [Limbachiya, Rao and Gupta, The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
Table XII covers all five distances. Table XIII begins at ten.

I checked [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Across all 39 records and 36,696 listed words I verified lengths,
alphabets, weights, sizes, distinctness and pair distances, adjoining
mates for the 22 RC records. Three of the five length-ten records
are RC. The ordinary counts of 152 and 44 concern a different table.

### A higher reported count that I could not verify

[Bio-Constrained Codes with Neural Network for Density-Based DNA Data Storage (2022), Table 3](https://www.mdpi.com/2227-7390/10/5/845)
reports 5,914, 1,181, 271, 77 and 27 at length ten. My 5,504 is
below the first figure. The [data repository linked by the paper](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404, so I could not check its distance-three list.

The paper's Table 4 illustrates its length-ten, distance-seven entry.
Of the 27 words, 14 have GC weight four and 13 have weight five.
The word `TGTAGCTACA` is its own reverse complement. The two strings
`AGATCGACTG` and `CGATGTACTG` differ in just three positions.
This example fails the stated problem constraints. That does not
disprove the separate 5,914 figure. I claim an improvement over the
specified tables only.

### Other searches

For distances four through seven I sampled binary spaces $U$ of
five-letter blocks and tried rows $(p+u,p+u+v)$ with $u,v\in U$,
$v$ fixed per row, and addition by XOR of two-bit digits. Displaying
the second block in reverse-complement order makes RC exchange the
blocks. I searched for compatible rows, retained weight-five words
and tested pair exchanges at distances four through six. These trials
are comparisons only.

I also tested whether the positive semidefinite and occupancy
inequalities above could close six or seven. At six the relaxation
admits a rational distribution of ordered pairs for 400 doubled words.
At seven it admits one for 84. I solved for the active equalities
over the rationals and checked all 285 nontrivial kernel inequalities
up to interchange of GC and AT. The distributions have respectively
25 and nine nonzero off-diagonal classes after symmetry reduction,
with common denominators 12,249 and 27. These fractional solutions
do not construct codes. They explain why this relaxation did not
close either cell.

## Prior submissions and credits

I checked the changed paths of all 732 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #819 and reviewed the 127 matching submission READMEs.
None claimed these five second-table cells. I also checked closed
and merged PRs. The length-ten claims in #148 and #181 concern
ordinary distance six. The length-ten calculations in #455 concern
ordinary distance eight.

The mirrored labels and verifier adapt #811. The two-block
comparison uses ideas from #810 and #808. The upper proof follows
the kernel method of #809, #811 and #812. Related length-eleven
checksum constructions appear in #817 and #818.

#819 (mrcoven94-118), #818 (mrcoven94-117), #817 (mrcoven94-116),
#812 (mrcoven94-115), #811 (mrcoven94-114), #810 (mrcoven94-113),
#809 (mrcoven94-112), #808 (mrcoven94-111), #807 (mrcoven94-110),
#806 (mrcoven94-109), #805 (mrcoven94-108), #804 (mrcoven94-107),
#803 (mrcoven94-106), #802 (mrcoven94-105), #801 (mrcoven94-104),
#800 (mrcoven94-103), #799 (mrcoven94-102), #797 (mrcoven94-101),
#796 (mrcoven94-100), #793 (mrcoven94-99), #792 (mrcoven94-98),
#791 (mrcoven94-97), #790 (mrcoven94-96), #789 (mrcoven94-95),
#788 (mrcoven94-94), #785 (mrcoven94-93), #784 (mrcoven94-92),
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
#614 (mrcoven94-10), #609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7), #583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4), #567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).

# 14,336 ordinary constant-GC words at (13, 5, 6)

$$
\boxed{14{,}336\le A_4^{\mathrm{GC}}(13,5,6)\le45{,}324}
$$

The construction adds **128 words (+0.90%)** to the 14,208 obtained
by doubling #718. It adds **5,722 words (+66.43%)** to 8,614 in the
first Gaborit–King table. This is one ordinary cell, with no
reverse-complement condition. The maximum remains open.

## Reproduce the interval

Run `python -I run.py` under Python 3.12. The program uses only the
standard library and integer operations. It reads no files or inputs.
The first JSON line includes all 14,336 literal strings in sorted
order, a distance histogram indexed from zero, the distribution of
conflict counts outside the code, an exchange check and the upper
certificate totals. The last line matches `claim.json`.

```json
{"interval": ["14336", "45324"]}
```

The offline one-CPU Docker run in `lts-biology-run:ba0c7bb96b07`
with only `run.py` mounted read-only took 7.475 seconds including
startup and emitted 230,251 bytes. A measured repeat on Python
3.12.16 with the same restrictions took 5.843 seconds, used 23,116
KiB peak process RSS by `resource.getrusage` and produced identical
output. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Use two 13-bit masks $g,t$, reading bit zero at the left. At position
$i$ use letter $2g_i+t_i$ of ATCG, numbered from zero. Thus $g$
selects the GC positions. Define $A(g)$ and $B(t)$ as XORs of the
entries selected by the set bits in the respective rows.

```text
A    270  561  785  339  512  98  424  91  806  256  13  190    0
B    105  150  202  236  240   1    2   4    8   16  32   64  128
```

Take all words with $|g|=6$ and $A(g)\oplus B(t)=256$.
The high two bits of A, numbered 8 and 9, group the coordinates as follows.

| High part | Positions |
| ---: | --- |
| 0 | 5, 7, 10, 11, 12 |
| 1 | 0, 3, 6, 9 |
| 2 | 1, 4 |
| 3 | 2, 8 |

The high part of $A(g)$ takes values 0, 1, 2 and 3 respectively
428, 448, 420 and 420 times on the 1,716 masks of weight six.
Choosing 1 gives 448 rows. The last eight B columns form a basis,
so each low byte has 32 preimages. This gives $448\cdot32=14336$.

### Finding the columns

I combined the four classes of #718 with the block search of #812.
The doubled code of #718 has class sizes 4, 4, 3, 2 and 444 rows.
I tried other partitions and binary low kernels of dimension five
and distance at least five. For the displayed B the first five
columns describe the eight remaining bits of a systematic generator
for the kernel. I found candidates by varying the last eight columns
of a generator with five identity columns and testing all 31 nonzero
messages.

For an even GC difference $u$ of weight two or four, forbid every
byte $B(v)$ with $|u\lor v|<5$ as the low part of $A(u)$. Only
differences with zero high part matter. A pair must lie in one
class. Four positions must lie in one class, split into two pairs
within classes, or use one position in each class. I assigned the
low bytes inside each class with the last byte fixed to zero, testing
the first two cases while combining the assignments. Adding 38 to
each byte of class 3 by XOR handles the last case. This shift
preserves the within-class tests. The verifier needs only the final
columns.

### Checking every pair

The program enumerates the 32,768 pairs of masks with even $|g|$
and $A(g)=B(t)$. Every nonzero pair has $|g\lor t|\ge5$.
The XOR of any two constructed words belongs to this binary space
when expressed in masks, and its symbol weight is their distance.

The verifier also checks length, alphabet, GC weight and uniqueness
directly on the output strings. For every word it computes all
distances from the literal letters in parallel. A mismatch at a
position adds one to a four-bit counter for that partner. The four
bit planes use XOR for addition and AND for carry, with separate
bit indices for separate partners. Thirteen positions cannot overflow.
The test for at least five accepts precisely the bit for eight or
the bit for four together with either of the two lower bits.
Exactly the self index must fail. Restricting the histogram to later
partners counts all 102,753,280 unordered pairs once. Of these,
864,608 attain distance five. An independent C++ pass compared the
strings letter by letter and reproduced the full histogram.

### No improvement by deleting at most nine words

For a word outside the code let $z=B(t)$ and
$s=A(g)\oplus z\oplus256$. Its conflicts are exactly the words
$(g\oplus u,t\oplus v)$ with

$$
0<|u\lor v|<5,\quad |g\oplus u|=6,\quad A(u)\oplus B(v)=s.
$$

The check groups differences by $s$ and counts conflicts for every
outside row $(g,z)$. Adding a low mask of checksum zero by XOR
preserves the code and all distances, and acts transitively within
each row. Every outside word has at least three conflicts.

Suppose a set of mutually compatible additions has more members
than its union of conflicts, with union size at most nine. Take a
minimal such set. Every conflict must occur at least twice. Otherwise
dropping its sole owner loses one addition and frees at least one
deletion, contradicting minimality.

Start with all outside rows having at most nine conflicts. For one
representative per row and each of its conflicts $(h,u)$, look for
another compatible addition sharing that conflict whose combined
conflict set with the representative has size at most nine.
Indexing by $h$ is exhaustive because each recorded low difference
$v$ forces the other low mask to be $u\oplus v$. Check its checksum,
the mutual distance and the union size. If any conflict has no such
partner, the entire row can be removed by transitivity. No member
of a minimal improving set can be removed in any round. The remaining
row counts are 5,726, 13, 2, 1 and 0, proving the assertion.

## Exact upper bound

Take a subset of $m=45325$ words if that many exist. Use ordered
pairs including the diagonal. In the constant-GC association scheme
let $r$ be the number of changes from GC to AT. The reverse change
has the same count. Write $u=6-r$, $v=7-r$ for the common class
sizes and $j,t$ for disagreements within those classes. Distance is
$2r+j+t$.

### Positive semidefinite terms

Let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$, and let $(p)_q$ be the
falling factorial. Each key $(a,b,\ell)$ in `PSD` gives the kernel

$$
K_a(u,j)K_b(v,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Use zero if $a>u$ or $b>v$. To see positivity, choose disjoint
sets of $a$ GC and $b$ AT positions. The feature is zero on a
wrong class and otherwise starts as the product of low-bit signs
on these positions. Multiply by the differences of GC indicators
on an ordered list of $\ell$ disjoint oriented pairs of remaining
positions. Sum feature products over choices and divide by $2^\ell$
to forget orientations. The two signed subset sums give the two
$K$ factors. Each positive pair joins common GC to common AT.
Each negative pair joins opposite changes. Choosing the negative
slots and their distinct endpoints gives the displayed sum.
This is a scaled Gram matrix, so the sum of its entries is nonnegative.

### Integer occupancies

A key $(a,b,x,y)$ in `OCC` specifies exact letters at $a$ GC and
$b$ AT positions and only classes at $x$ further GC and $y$ further
AT positions. All four sets are disjoint. The pair kernel counts
shared patterns and equals

$$
\binom{u-j}a\binom{v-t}b\binom{u-a}x\binom{v-b}y
$$

with the same zero convention. The number of patterns and total
incidences are respectively

$$
L=2^{a+b}\binom{13}a\binom{13-a}b\binom{13-a-b}x\binom{13-a-b-x}y,
\qquad Q=m\binom6a\binom7b\binom{6-a}x\binom{7-b}y.
$$

The ordered sum is the sum of squared occupancies. For $Q=qL+s$
with $0\le s<L$, this is at least $(L-s)q^2+s(q+1)^2$ by summing
$(h-q)(h-q-1)\ge0$ over integer occupancies $h$.

### Contradiction

I used a numerical LP to find weights, centering each kernel by
its guaranteed average, normalizing its diagonal to one and
minimizing total nonnegative weight with allowed off-diagonal scores
at most $-1$. I undid the normalization and rounded scaled weights
to integers. Only the resulting integers are used for certification.

The verifier checks 117 positive semidefinite weights and six
occupancy weights. It sums their guaranteed contributions, evaluates
the diagonal and maximizes the weighted score over all 146 allowed
off-diagonal types. The total must be at most $m$ times the diagonal
plus $m(m-1)$ times the largest off-diagonal score.

```text
Diagonal                       65956196658048577393919872
Largest off-diagonal                152597914778469384064
Guaranteed sum            3302971274936733895550314741760
Maximum possible sum      3302948081613983644296749257600
Gap                            23193322750251253565484160
```

The positive gap excludes 45,325 words and every larger size.
An independent integer check reproduced it using polynomial
multiplication for the signed sums, recursion on the first endpoint
pair and the occupancy bound $(2q+1)Q-q(q+1)L$.

## Comparison and scope

I ranked the trials against the largest benchmark in each row.
The final column gives the first integer strictly above that
benchmark times $14336/14208$. Distance five gave the largest
percentage gain in these searches. They do not bound what other
constructions could achieve.

| Distance | GK ordinary | Twice ASP | Twice open RC | Trial | Needed to exceed selected ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 473,088 | 334,526 | 449,536 (#731) | 451,072 | 477,351 |
| 4 | 109,824 | 54,752 | 109,824 (#716) | 109,824 | 110,814 |
| 5 | 8,614 | 7,948 | 14,208 (#718) | 14,336 | 14,337 |

At three I adapted the prefix search of #817. I used cycles
$(15,1,14,2)$ and $(11,10,3,4,0,8)$ and isolated edges
$(12,9),(5,7),(6,13)$. Each edge XOR supplies a low column.
For each ten-bit prefix of the GC mask I varied a checksum offset
or omitted the prefix. The suffix adds the XOR of the corresponding
first endpoints of the three isolated edges. I checked the 881
selected masks of 512 words each by ruling out nonzero differences
of distance below three within and between rows. At four I checked
the full checksum construction of #716, with 64 low masks for each
of 1,716 GC masks. At five I checked the 444 rows of #718 before
searching for the new construction.

The [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
marks these entries c, c and m. It incorporates improvements from
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005)
under the label x. I checked SAMP indirectly through that update.
The [available article text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
describes Table 7 as maximizing over weight but omits the numerical
cells. For [Aboluion–Smith–Perkins (ASP, 2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I read 167,263, 27,376 and 3,974 in
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg).
I included the doubled comparisons even though ASP allows a
choice of weight.

For the same weight, adjoining reverse complements doubles an RC
code because the map preserves distances and weight and the RC
condition separates the two halves, including self comparisons.
I used the open claims of 224,768 in
[#731](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/731),
54,912 in [#716](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/716)
and 7,104 in [#718](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/718).

I checked all 39 records of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Checks covered sizes, lengths, alphabet, GC counts, distinctness
and distances for 36,696 listed words. Including mates in the RC
checks gave 494,144,500 unordered comparisons. No entry covers
these three cells in either table.

On December 14, 2026 I checked changed paths for 736
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #823 and screened the 131 matching submissions. None
claimed these three ordinary cells.

## Credits

The construction builds on the checksum projection of #718 and
the block search of #812. The distance checker uses the bit planes
of #819. The upper proof follows the association-scheme and
occupancy certificates of #718, #806, #817 and #819. I also credit
#821 (mrcoven94-120) for $A_4^{\mathrm{GC,RC}}(11,7,5)$ and the
other contributors to the problem listed below.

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
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1),
#443 (Nyovelt-1).

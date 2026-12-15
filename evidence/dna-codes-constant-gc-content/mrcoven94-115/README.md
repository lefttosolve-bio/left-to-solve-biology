# 4,128 ordinary constant-GC words at (12, 5, 6)

$$
\boxed{4128\le A_4^{\mathrm{GC}}(12,5,6)\le14465}
$$

This first-table construction adds **432 words (+11.69%)** to the
published 3,696. It improves the 3,968-word trial in #745 and #809
by 160 words (+4.03%). The only constraints are GC weight six and
ordinary Hamming distance at least five. The exact maximum remains open.

Three parity checks give a layer of 4,032 words. Six further groups of
16 words fit outside that layer. The verifier also proves that removing
up to seven words from the resulting code cannot yield a net gain.

## Reproduction

Run `python -I run.py` with Python 3.12. The first line is JSON with
the parameters, the sorted list of literal strings in `words`, the
unordered distance histogram indexed from zero, the exchange counts
and the upper certificate totals. The last line matches `claim.json`.

```json
{"interval": ["4128", "14465"]}
```

The program takes no input and uses only standard-library integer
arithmetic. In the offline one-CPU Docker image
`lts-biology-run:ba0c7bb96b07` with only `run.py` mounted read-only,
the run took 3.958 seconds including startup and printed 62,681 bytes.
A Python 3.12.16 repeat with `resource.getrusage` measured 30,408 KiB
peak process RSS and produced identical bytes. Both `-O` and `-OO`
exited 1 with empty stdout.

## Construction

Number positions 0 through 11 from the left. In position $i$ use
letter $2g_i+t_i$ of ATCG, indexed from zero. Thus $g$ marks GC and
$t$ marks T or G. Read masks with bit zero at the left. All checksum
additions are XOR. Let $A(g)$ and $B(t)$ be the sums of the selected
columns in these two lists.

```text
A   275 269 543 1059 1236 732 1258 693 390 256 512 1024
B   169 210 228  248    1   2    4   8  16  32  64  128
```

A row $(g,z)$ consists of the 16 choices of $t$ with $B(t)=z$.
The final eight columns of B give a binary basis. The parent is
$A(g)=B(t)$. The high three bits of A require even GC parity
separately on each of the following blocks.

* $\{0,1,8,9\}$
* $\{2,5,7,10\}$
* $\{3,4,6,11\}$

At weight six there are $6^3=216$ masks with two GC positions per
block. Another $6\cdot6=36$ have block weights 0, 2, 4 in some
order. Each mask gives one row, for $252\cdot16=4032$ words.
The program enumerates all 8,192 parent words and checks minimum
nonzero symbol weight five. Linearity gives distance five in the parent.

Add the following rows, all outside the parent.

| GC mask $g$ | Low checksum $z$ |
| ---: | ---: |
| 1198 | 222 |
| 1443 | 218 |
| 1811 | 121 |
| 2284 | 138 |
| 2652 | 41 |
| 2897 | 45 |

### How the rows were found

I searched for a binary length-12, dimension-four low kernel of
distance at least five and a partition into three four-element blocks.
For each candidate kernel I used a systematic check B. For each block
I fixed the low eight bits of the last A column to zero and varied
the other three bytes. Adding a common byte to all four columns
does not affect even subsets.

For a difference $u$ of GC masks define
$F(u)=\{B(v): |u\lor v|<5\}$. Within one block I discarded a
choice if the low checksum for any nonempty even subset $u$ was in
$F(u)$. Between blocks I tested every pair of two-element subsets
in the same way on their union. Those tests cover every nonzero GC
difference of weight below five allowed by the parity checks.

I combined mutually compatible choices and screened for additional
rows. A proposed $(g,z)$ is compatible with $(h,x)$ for $g\ne h$
exactly when $z\oplus x\notin F(g\oplus h)$. The six extra rows
above passed against all parent rows in the layer and against each
other. The search is unnecessary for verification.

### Pairwise verification

The verifier checks every literal string for length, alphabet and
weight and checks the number of distinct strings. It recovers both
masks from the letters and checks all 8,518,128 unordered pairs
individually. A position differs exactly when at least one bit
differs, so Hamming distance is the popcount of
$(g\oplus h)\lor(t\oplus s)$. A separate C++ check compared
the emitted strings letter by letter and reproduced these counts.

| Distance | Pairs |
| ---: | ---: |
| 5 | 175,872 |
| 6 | 338,144 |
| 7 | 819,360 |
| 8 | 1,673,616 |
| 9 | 2,155,520 |
| 10 | 1,983,072 |
| 11 | 1,051,872 |
| 12 | 320,672 |

## A certificate against small exchanges

For an outside word $(g,t)$ let $z=B(t)$. In each selected row
$(h,x)$ its conflicts are precisely $(h,t\oplus v)$ with
$B(v)=x\oplus z$ and $|(g\oplus h)\lor v|<5$.
The list of pairs $(h,v)$ depends only on $(g,z)$. The program
builds these lists by enumerating all possible short differences.
Only GC differences of weight 0, 2 or 4 can occur. This covers all
$924\cdot4096-4128$ outside words. Each has at least three conflicts.
Exactly 6,846 outside rows have at most seven conflicts per word.

For each such row, choose two conflicts $(h,v),(k,w)$ with $h<k$.
Give this pair the label $(h,k,v\oplus w)$. For a specific outside
word the label represents the unordered pair of codewords
$(h,t\oplus v),(k,t\oplus w)$. These pairs are distinct for all
16 choices of $t$ in the row since the endpoint at $h$ determines
$t$ for the chosen $v$. Distinct labels cannot represent a common
pair since the pair itself determines the label.

The verifier uses augmenting paths to assign three labels per outside
row. It then checks all 20,538 assignments for validity, global
uniqueness and multiplicity three. For each assignment fix one
witnessing conflict pair throughout the row. If $r\le7$ deletions
free $s$ outside words, their $3s$ distinct pairs must all lie among
the deletions. Thus $3s\le\binom r2\le3r$, even before testing
compatibility among the proposed insertions.

## Upper certificate for any ordinary code

From any code larger than 14,465 retain $m=14466$ words. For an
ordered pair let $r$ positions change from GC to AT. Equal weights
give $r$ changes in the opposite direction. Each class has $u=6-r$
common positions. Write $j,t$ for the numbers of disagreements in
common GC and common AT positions, respectively. Distance is
$2r+j+t$.

### Association-scheme kernels

For each key $(a,b,\ell)$ in `PSD` use zero if $a>u$ or $b>u$.
Otherwise let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and write
$(x)_i$ for the falling factorial. The kernel is

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2 .
$$

Choose disjoint subsets of $a$ GC and $b$ AT positions. Use the
product of their low-bit signs as a feature, zero if a class is
wrong. From the remaining positions take an ordered list of $\ell$
disjoint ordered pairs. Multiply the feature by the difference of
GC indicators at the endpoints of each pair.

Sum products of these features for two words over all choices and
divide by $2^\ell$ for the orientations. The signed subset choices
give the two polynomial coefficients. A positive endpoint product
joins common GC to common AT. A negative one joins opposite class
changes. Choosing $i$ negative pairs and assigning endpoints without
replacement gives the displayed sum. This Gram representation makes
the total over ordered pairs including the diagonal nonnegative.

### Occupancy terms

Both `OCC` keys have the form $(a,b,0,0)$. Specify exact letters at
$a$ GC and $b$ AT positions. The pair shares
$\binom{u-j}a\binom{u-t}b$ such patterns. There are
$L=2^{a+b}\binom{12}a\binom{12-a}b$ patterns and
$Q=m\binom6a\binom6b$ incidences. The sum of shared counts over
ordered pairs equals the sum of squared pattern occupancies.
Write $Q=qL+s$ with $0\le s<L$. For each integer occupancy $h$,
$(h-q)(h-q-1)\ge0$. Summing gives the floor
$(L-s)q^2+s(q+1)^2$.

### Contradiction

I used a numerical linear program only to find coefficients.
I normalized kernels by their diagonal, constrained their combined
diagonal to one, and maximized the occupancy floor less the diagonal
and worst allowed off-diagonal contributions. After reversing the
normalization I scaled by $10^{18}$ and rounded. The verifier checks
the resulting 57 positive PSD weights and two positive occupancy
weights with integers. It adds a copy of every term with GC and AT
interchanged. This swaps $j,t$ and doubles the occupancy floor.

For the weighted sum let $F$ be the guaranteed floor, $S$ the diagonal
and $U$ the maximum over all 118 allowed triples with $0\le r\le6$,
$0\le j,t\le6-r$ and $2r+j+t\ge5$. The total must be at least $F$
and at most $mS+m(m-1)U$.

```text
F                  16053665951591197508556
S                      1000000000001206532
U                            7586811333771
mS + m(m-1)U       16053545506508855743902
difference              120445082341764654
```

The positive difference excludes 14,466 words. An independent
integer check multiplied the sign polynomials, recursed on the
first contrast pair and maximized $(2q+1)Q-q(q+1)L$ over
$0\le q\le m$. It reproduced the totals.

## Comparison across the six ordinary cells

I ranked the constructions checked here by gain over the strongest
benchmark $B$ in each row. The final column gives the first size
that would exceed the selected ratio, $\lfloor4128B/3696\rfloor+1$.
The search does not establish which distance allows the largest
possible improvement. Only distance five is claimed.

| Distance | GK ordinary | Twice ASP | owhs doubled | Twice open RC | Best checked including benchmarks | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 118,272 | 118,272 | none | 130,512 (#745) | 130,512 | 145,767 |
| 4 | 29,568 | 29,568 | none | none | 30,208 | 33,025 |
| 5 | 3,696 | 3,696 | none | none | **4,128** | 4,129 |
| 6 | 1,888 | 1,848 | none | none | 1,888 | 2,109 |
| 7 | 183 | 174 | 200 | 248 (#808) | 248 | 277 |
| 8 | 118 | 58 | 124 | none | 124 | 139 |

The [Gaborit–King tables (2010)](https://rambutan.umassmed.edu/king/dnacodes.html)
attribute the ordinary entries at five and six to
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison against the second GK table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
and checked the six entries against
[The Art of DNA Strings, Table XII](https://arxiv.org/pdf/1607.00266#page=12).
I included the ASP values even though that table allows a choice of
weight.

A reverse-complement code doubles by adjoining all its mates.
The operation preserves distances and weight within each half,
and the RC constraint including self comparisons separates the
two halves. I checked all 39 records and 36,696 listed strings in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for sizes, alphabet, length, distinctness and weight. Including
mates for RC records, distance checks covered 494,144,500 unordered
pairs. The two relevant entries have 100 representatives at seven
and 62 at eight.

On December 14, 2026 I checked changed paths across 723
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #810 and screened the 122 matching READMEs. None claimed
one of the six ordinary cells.
[#745](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/745)
and [#808](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/808)
claim the two RC entries shown. #455 uses an intermediate bound
at eight for a different length. #745, #803, #808 and #810 discuss
1,984 as a distance-five RC trial. Even doubling that trial gives
3,968, below this construction.

### Other comparisons

I reproduced the shorter-column trials of #809. At three use
$A_i=32+i$ and $B_i=16\oplus i\oplus xi$, where $xi$ is binary
polynomial multiplication by $x$ modulo $x^4+x+1$. The zero
syndrome gives 118,272 words. At four and five I tested all
single-position deletions from #716 and #718 respectively, adding
bit 128 to each first label at four. For each binary functional
nonzero on every column plane, the unique nonzero element it kills
is the low label. Either remaining element can serve as high label.
I counted weight-six masks by checksum modulo the low span and
multiplied by the low kernel size. The maxima were 30,208 and
3,968. For each chosen set of labels I checked all nonempty sums
of one nonzero plane element per position on fewer than $d$
positions for nonvanishing.

At six I used the dimension-12 parents from #745 with generator
rows consisting of one identity bit and a cyclic rotation of 744
or 2634 in the other plane. Both have minimum symbol distance six.
I tried each nonzero binary GC form per opposite coordinate pair,
retaining projections of even weight and testing all paired class
flips. Both maxima were 1,888. At seven and eight the strongest
comparisons are the doubled witnesses above. The earlier trials
in #809 also fell below the sizes needed in those rows.

## Credits

The two-plane checks and projection searches build on #716, #718,
#745 and #809. The dual verifier adapts the association-scheme
and occupancy calculations of #806. The exchange proof uses a
matching of conflict pairs, building on the local checks in #804,
#806 and #808.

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

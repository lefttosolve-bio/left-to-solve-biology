# 3,200 ordinary constant-GC words of length nine

$$
\boxed{3200\le A_4^{\mathrm{GC}}(9,3,4)\le4824}
$$

The witness adds **128 words (4.17%)** to the verified 3,072 in
[owhs](https://github.com/owhs/DNA_GC_codes_2026) and **188 (6.24%)**
to the first Gaborit–King table. It also adds 32 words (1.01%) to the
3,168-word exploratory result in [#837](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/837).
The exact maximum remains open. This claim uses ordinary Hamming
distance with no reverse-complement requirement.

The upper certificate uses the parity of the feature sums to exclude
4,825. A separate exhaustive check rules out improving this particular
witness by deleting at most eleven words and adding any number of
individual words.

One comparison remains unresolved. [Rasool et al. (2022)](https://www.mdpi.com/2227-7390/10/5/845)
give 864 in ordinary Table 1 but report 1,827 in RC Table 3. If that
RC list meets the stated conditions, it yields 3,654 ordinary words,
454 more than this witness. I could not verify the list. The
[linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. The percentages above compare against the named
baselines only.

## Reproduction

Run `python -I run.py` with Python 3.12. The first JSON line gives
the parameters, all 3,200 sorted strings in `words`, pair counts,
exchange statistics and dual totals. The last line matches `claim.json`.

```json
{"interval": ["3200", "4824"]}
```

The verifier uses standard library integer arithmetic. No search data,
solver or network is needed. With only `run.py` mounted read-only, the
offline one-CPU Docker run in `lts-biology-run:ba0c7bb96b07` took 3.544
seconds including startup and printed 39,033 bytes. A repeat on Python
3.12.16 took 3.602 seconds, produced identical bytes and recorded
14,336 KiB peak process RSS with `resource.getrusage`. Both `-O` and
`-OO` exited 1 with empty stdout.

## Construction

Number the positions from zero at the left. A word has two nine-bit
masks $g,t$. Membership in CG sets $g_i$, and membership in TG sets
$t_i$. Thus letter $i$ is entry $2g_i+t_i$ in ATCG. Let $B(t)$ be
the XOR of the following labels at the positions selected by $t$.

```text
B = (1, 2, 3, 4, 5, 8, 9, 14, 15)
S = (0, 1, 4, 5, 8, 9, 12, 13, 14, 15, 10, 11, 6, 7, 2, 3)
```

A row $(g,z)$ contains all words with class mask $g$ and $B(t)=z$.
All 16 rows at any mask have 32 words each. Let $R$ send positions
around the cycles $(1,3,5,7)$ and $(2,4,6,8)$ and fix position zero.
The verifier checks $B(Rt)=S[B(t)]$ for all 512 masks.

Starting at each of the 25 seeds in `SEEDS`, take four successive
rows under

$$
(g,z)\longmapsto(Rg, S[z\mathbin{\mathrm{xor}}g_0]\mathbin{\mathrm{xor}}2).
$$

On words, toggle $t_0$ if $g_0=1$, rotate both masks, then toggle
$t_1$. Each operation preserves weight and distance. The row map
returns to each seed after four steps. All 100 selected class masks
are distinct, giving $100\cdot32=3200$ words.

I searched over nine-element subsets of the nonzero four-bit labels
up to invertible linear maps. For permutations of labels induced by
linear maps I varied the within-class letter swaps, grouped rows into
orbits and discarded internally conflicting orbits. I repeatedly
inserted an orbit, removing its conflicts and temporarily barring their
reinsertion. This search need not be reproduced to check the certificate.

Within a row, different low masks differ in at least three places
because the labels are nonzero and distinct. Two different class
masks can conflict only on a swap of positions $i,j$. In that case
the forbidden XORs of the two checksums are precisely zero, $B_i$,
$B_j$ and $B_i\mathbin{\mathrm{xor}}B_j$.

The program checks length, alphabet, weight, both recovered masks and
uniqueness on the literal strings. For each word, bit $i$ represents
earlier partner $i$. At each position matching bits retain their
distance and differing bits advance one bin. Updating from large to
small distances counts all 5,118,400 pairs once. An independent C++
loop comparing the strings character by character gave the same counts.

| Distance | Unordered pairs |
| ---: | ---: |
| 3 | 61,824 |
| 4 | 244,480 |
| 5 | 556,032 |
| 6 | 1,239,040 |
| 7 | 1,495,168 |
| 8 | 1,132,224 |
| 9 | 389,632 |

## Exchange certificate

For each outsider $y$ let $N(y)$ be the selected words within distance
two. An improvement with at most eleven deletions would give a
compatible set $Y$ with $|N(Y)|<|Y|$ and $|N(Y)|\le11$, taking unions
of neighborhoods. Choose such a set minimal under inclusion. Each
deletion must touch at least two additions, since otherwise dropping
its sole addition preserves the strict inequality. The incidence graph
is connected, since some component would otherwise improve by itself.

For each outside row the program indexes neighbors by class mask and
low-mask XOR relative to the outsider. Equal class masks allow all
low differences of weight at most two in the required checksum.
A swap allows the four differences supported on the swap. These
cover all cases. Of 61,312 outsiders, all have at least two neighbors
and 128 have twelve. The remaining 1,912 rows enter the search.

Translations of $t$ by the kernel of $B$ preserve the code and act
transitively in a row. The row map above also preserves the code.
Thus a single root represents its entire orbit. The recursion records
all low masks relative to that root. It keeps the deletions touched
so far and the subset touched just once. If that subset is nonempty,
it picks one such deletion and branches over every compatible addition
touching it. Otherwise it branches over additions touching any existing
deletion. Connectedness guarantees this suffices until a strict gain.
The inverse index recovers each candidate's relative low mask by XOR
through the shared deletion.

The recursion skips candidates exceeding the budget and forbids earlier
sibling choices in later branches. Any completion can take its earliest
eligible choice first. Once a root fails, its whole orbit is absent
from every minimal improvement and may be removed from future searches.
All rows are eliminated. No symmetry is imposed on the proposed changes.

## Integer upper certificate

Assume $m=4825$. For an ordered pair let $r$ count lost GC positions,
also the number gained. The common GC and AT positions number
$u=4-r$ and $v=5-r$. Count disagreements within them by $j$ and $t$.
Distance is $2r+j+t$. The score is a positive integer combination of
55 Gram kernels and two occupancy kernels. A numerical linear program
suggested the support. Solving the tight equations over the rationals
and clearing denominators gave the integers in `PSD` and `OCC`.
Only the integers and the inequalities below enter verification.

### Gram kernels

For $(i,j',\ell)$ choose disjoint sets of $i$ GC and $j'$ AT
positions. A feature vanishes unless these prescriptions hold.
Otherwise multiply the signs of the low bits there, zero giving
$+1$ and one giving $-1$. On remaining coordinates choose an ordered
list of $\ell$ disjoint unordered pairs. For each pair $p<q$
multiply by $g_p-g_q$. The Gram kernel sums products of the same
feature on two words. Its ordered-pair total is the sum of squared
column sums.

Write $(x)_s$ for the falling factorial and set
$K_i(u,j)=\sum_k(-1)^k\binom jk\binom{u-j}{i-k}$.
The entry vanishes if $i>u$ or $j'>v$. Otherwise it is

$$
K_i(u,j) K_{j'}(v,t)
\sum_{k=0}^{\ell}(-1)^k\binom{\ell}k(r)_k^2
(u-i)_{\ell-k}(v-j')_{\ell-k}.
$$

The two sign factors count selections by their disagreements.
A contrast gives a negative product on a lost and a gained position,
a positive product on common GC and common AT, and zero otherwise.
Choosing the negative slots and assigning distinct endpoints gives
the sum.

### A parity correction for odd code sizes

An odd column sum contributes at least one to its square. Modulo two,
signs disappear and a contrast tests whether its endpoints have
different classes. Thus only GC masks occurring an odd number of times
matter. There are an odd number $h$ of them, from 1 to 125.

Here is the recursion in `parity_floor`. After prescribing $a$ GC and
$b$ AT positions, consider any family of $h$ distinct residual masks
with $u=4-a$ ones and $v=5-b$ zeros. For original key $(i,j',\ell)$
with $i\ge a,j'\ge b$, count odd residual columns with $i-a,j'-b$
prescriptions and $\ell$ contrasts. Weight each by the original
coefficient times

$$
\frac{9!}{(i+j')_{a+b}}.
$$

The scale makes every weight integral. The empty family costs zero.
For a singleton, every column hitting its mask is odd, giving exactly

$$
\binom{u}{i-a}\binom{v}{j'-b}(4-i)_\ell(5-j')_\ell
$$

such columns per key. Otherwise, for keys without remaining
prescriptions keep the constant column when $h$ is odd and discard
pure contrast terms, which are nonnegative.

For all other keys, split on each remaining coordinate in turn.
Restrict the family to masks with a one there for the GC child and
a zero for the AT child, deleting that coordinate. Each residual column
is counted once for each of its $i+j'-a-b$ remaining prescriptions.
Its parity is unchanged in each corresponding child because it already
requires that class. The child weight divides by precisely this
multiplicity. Consequently the sum of child costs over all coordinates
accounts for these keys exactly before taking lower bounds.

Put $s=u+v$. If the GC child has size $r$, capacity requires

$$
\max(0,h-\binom{s-1}{u})\le r\le\min(h,\binom{s-1}{v}).
$$

The AT child has size $h-r$. At least
$q=\max(2,\lceil\log_2 h\rceil)$ coordinates vary for $h>1$.
Distinct constant-weight masks differ in at least two positions,
and $q'$ varying positions allow at most $2^{q'}$ masks. Use the
minimum child sum with $0<r<h$ for $q$ coordinates and the unrestricted
minimum for the rest. This gives a valid lower bound by induction.
Minimizing at the root over odd $h$ and removing the scale gives
**447,713,280**. The minimum occurs at $h=1$.

### Occupancy and contradiction

The two occupancy terms specify exact letters at $a$ GC and $b$ AT
positions. Their last two indices are zero. The common pattern count
is $\binom{u-j}a\binom{v-t}b$. The sum over ordered pairs is the sum of
squared pattern populations. There are
$P=2^{a+b}\binom9a\binom{9-a}b$ bins, with $H=\binom4a\binom5b$
hits per word. Write $mH=kP+s$. Moving a hit between bins differing
by at least two, from larger to smaller, decreases the sum of squares.
Thus its minimum is $(P-s)k^2+s(k+1)^2$.

| $(a,b)$ | Weight | P | H | k | s | Minimum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (3,0) | 2,257,920 | 672 | 4 | 28 | 484 | 554,436 |
| (3,2) | 1,290,240 | 40,320 | 40 | 4 | 31,720 | 930,600 |

The verifier checks the score on every allowed pair type. Of the
63 off-diagonal types, 60 score zero and three score below zero.
The diagonal scores 508,354,560. The total would have to satisfy

$$
2452569477120+447713280\le\text{total}\le4825\cdot508354560
=2452810752000.
$$

The lower endpoint exceeds the upper by **206,438,400**. Every larger
code has a subset of size 4,825, proving the upper bound. I separately
checked the signs by polynomial multiplication, the contrasts by
conditioning on the first pair, the occupancy minima by integer
supporting lines and the parity recursion using rational arithmetic.

## Comparison and credits

I ranked the six trials by percentage gain over the largest specified
same-cell comparison. Only the first row improved that benchmark.
This comparison concerns the constructions checked here. It does
not determine the best possible gain across all constructions.

| Ordinary cell | First GK with SAMP | Twice ASP | owhs GC | Twice owhs RC | Twice open RC including trials | Checked size |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (9,3,4) | 3,012 | 2,708 | 3,072 | 3,072 | 2,752 | **3,200** |
| (9,6,4) | 48 | 42 | 54 | none | 44 | 54 |
| (10,5,5) | 504 | 420 | none | none | 374 | 504 |
| (11,5,5) | 1,848 | 954 | none | 1,144 | 1,144 | 1,848 |
| (11,6,5) | 472 | 234 | none | 264 | 296 | 472 |
| (13,4,6) | 109,824 | 54,752 | none | none | 109,824 | 109,824 |

I checked the [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
It marks 504 and 472 with x for [Smith, Aboluion, Montemanni and
Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
The SAMP numerical check is through that update. The available
[article text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
describes Table 7 without its numerical rows.

I doubled [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg),
including comparisons even where weight may vary. For a valid RC code
at the required weight, adjoining all reverse complements doubles the
size. The map preserves GC count and distance, and the cross comparisons
including each word with its own mate give disjointness and separation.

I checked all 39 entries of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The 36,696 listed words passed checks of size, alphabet, length, weight
and uniqueness. Including mates for the 22 RC entries, I checked
494,144,500 unordered pairs within entries.

I checked changed paths for 757 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #845 and screened the 144 matching submission READMEs. None
claimed ordinary (9,3,4). [#844](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/844)
(mrcoven94-135) claims RC (9,5,4) and lists 1,376 and 22 at distances
three and six. #836 also reports 22. The other RC comparisons use
187 from #820, 572 from #821, 148 from #834 and #838, and 54,912
from [#716](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/716).

I checked the 54-word owhs list and the shortened and punctured
504-word construction described in #837. For length eleven I checked
the degree-six polynomial with coefficients (1,2,2,0,3,3,1) over
the four-element field at distance five and shortened additive
constructions with rotation seeds 744 and 2634 at six. At length
thirteen I verified the checksum sizes and forbidden differences
of the doubled #716 construction. These checks reproduced the
comparison sizes in [#840](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/840).

The row search and exchange analysis build on #837. The integer
kernels follow #809, #821 and #840. The four-step construction,
connected exchange enumeration and odd-column correction are used
here for (9,3,4). Prior submissions to the same problem include

#844 (mrcoven94-135),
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

# 64 ordinary constant-GC words of length eight and distance five

$$
\boxed{64\le A_4^{\mathrm{GC}}(8,5,4)\le118}
$$

The 64 words improve on the 63 in the first Gaborit–King table by
**one word (1.59%)**. They also improve on twice the 30 reverse-complement
representatives in the owhs collection by **four words (6.67%)**.
This is one ordinary GC claim. It imposes no reverse-complement condition.
The maximum remains open.

The witness has a further property. No deletion of at most nine words
permits the addition of more words than were deleted, even when the
changes need not preserve any symmetry.

One comparison is unresolved. [Rasool et al. (2022)](https://www.mdpi.com/2227-7390/10/5/845)
give 36 and 41 in Tables 1 and 2 at length eight and distance five,
and report 42 reverse-complement representatives in Table 3. A valid
list of 42 at weight four would yield 84 ordinary words. I could not
verify that list. The [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. The percentages above apply only to the named comparisons.

I also checked the 70-word list in
[DNA codes from skew dihedral group ring, Table 2](https://www.aimsciences.org/article/doi/10.3934/amc.2022076).
The words `ACTGTGGA` and `TCCGTGAA` differ only at positions one,
three and seven. This excludes that list at distance five.

## Reproduction

Run `python -I run.py` with Python 3.12. The first JSON line gives the
parameters, all 64 literal strings in `words`, the unordered distance
histogram, the exchange check and the dual totals. The last line
matches `claim.json`.

```json
{"interval": ["64", "118"]}
```

The prescribed offline one-CPU Docker run in
`lts-biology-run:ba0c7bb96b07` mounted only `run.py` read-only.
It took 6.423 seconds including startup and printed 1,326 bytes.
A repeat under the same limits with Python 3.12.16 took 5.773 seconds,
gave identical bytes and recorded 21,632 KiB peak process RSS via
`resource.getrusage`. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Number positions from one. Rotate the first six letters one place
to the right, swap C and G in position seven, and swap A and T in
position eight. This map preserves both distance and GC weight.
Its sixth power is the identity.

I searched over permutations combined with letter swaps. For the
map above I discarded orbits with an internal distance below five.
I joined two remaining orbits if every cross distance was at least
five and searched for a clique weighted by orbit size. The twelve
seeds in `SEEDS` give ten orbits of size six and two of size two.
No search heuristic is needed to check them.

The program tests every length, letter and GC count, checks orbit
closure and uniqueness, and compares the strings at every position
in all 2,016 unordered pairs.

| Distance | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: |
| Pairs | 830 | 493 | 405 | 288 |

### Exhaustive exchange check

For each of the 17,856 outside words, let its neighbors be the
witness words at distance below five. The program represents a
letter by two bits, one indicating GC and the other indicating T
or G. A position differs if either bit differs. This lets the
program compute distance by an OR of two XOR differences and a
population count.

An improvement exists within budget if some mutually compatible
set $S$ of outsiders has neighborhood $B$ satisfying
$|B|\le9$ and $|S|>|B|$. Deleting extra words cannot help.
Only 15,014 outsiders have degree at most nine. Consider an
inclusion-minimal improving set.

1. Every neighbor touches at least two members of $S$. If a neighbor
   touches only one, removing that member loses at least one neighbor
   and preserves the strict inequality. All degrees are at least two.
2. The incidence graph between $S$ and $B$ is connected. Otherwise
   one component alone gives a strict improvement.

The recursion tracks the chosen outsiders, the union of their neighbors
and the neighbors covered exactly once. If any are covered once,
pick one and branch over its remaining compatible incident outsiders.
If none are covered once, connectivity guarantees a next outsider
touching some current neighbor unless the improvement is complete.
Prune when the union exceeds nine. Earlier sibling choices are
blocked in later branches because any completion can take its first
eligible member first.

A failed root cannot occur in any minimal improvement. The signed
rotation carries the witness onto itself, so the same holds for all
rotations of that root. Removing those roots from consideration is
therefore valid by induction. The check eliminates every eligible
root. This argument concerns exchanges around the displayed code only.

## Integer association-scheme bound

Suppose a code has $m=119$ words. For two words let $r$ count the
GC positions lost, equal to the number gained. There are $u=4-r$
common GC and $v=4-r$ common AT positions. Let $j,t$ count the
disagreements within those two sets. The distance is $2r+j+t$.
The program combines 16 positive semidefinite (PSD) kernels and four
occupancy kernels with the positive integer coefficients in `PSD`
and `OCC`. A linear program suggested the support. Solving the tight
equations over the rationals and clearing denominators gave the
displayed integers. The verifier uses only exact integer arithmetic.

### Signed features and parity

For a key $(a,b,\ell)$ choose disjoint sets of $a$ GC and $b$ AT
positions. A feature vanishes unless those classes occur. Otherwise
multiply the signs of the letters there, with A and C positive,
T and G negative. On the remaining positions choose an ordered list
of $\ell$ disjoint unordered pairs. For each pair $p<q$ multiply
by $g_p-g_q$, where $g$ indicates GC membership.

The Gram kernel sums products of matching features. Its total over
ordered word pairs including the diagonal is the sum of squares of
the column sums. In particular each kernel gives a nonnegative total.

Put $K_a(u,j)=\sum_i(-1)^i\binom ji\binom{u-j}{a-i}$ and write
$(x)_s$ for a falling factorial. For $a\le u,b\le v$ the entry is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(r)_i^2(u-a)_{\ell-i}(v-b)_{\ell-i}.
$$

Otherwise it is zero. The first two factors count sign choices by
the number of disagreements selected. Each contrast product is
negative for a lost and gained pair, positive for common GC paired
with common AT, and zero otherwise. Choosing the negative slots and
assigning distinct endpoints yields the sum.

For each unordered triple of positions, the eight class assignments
partition the 119 words. At least one assignment occurs an odd number
of times. Its signed column sum is odd, so its square is at least one.
All four keys $(a,3-a,0)$ occur with weight at least 35,280. Distinct
triples give distinct columns. Consequently the weighted PSD total is
at least $\binom83\cdot35280=1,975,680$.

### Exact letter occupancy

For $(a,b)$ prescribe specific letters on $a$ GC and $b$ AT positions.
Two words hit $\binom{u-j}a\binom{v-t}b$ common prescriptions.
The number of bins is $c=\binom8a\binom{8-a}b2^{a+b}$, and each word
hits $h=\binom4a\binom4b$ bins. The kernel total is the sum of squared
occupancies. Moving one hit from a larger bin to a smaller one decreases
that sum whenever the sizes differ by at least two. Thus for
$mh=cq+s$, $0\le s<c$, the total is at least $(c-s)q^2+s(q+1)^2$.

| $(a,b)$ | Bins | Hits per word | $q$ | $s$ | Minimum | Weight |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (0,3) | 448 | 4 | 1 | 28 | 532 | 564,480 |
| (1,2) | 1,344 | 24 | 2 | 168 | 6,216 | 282,240 |
| (2,1) | 1,344 | 24 | 2 | 168 | 6,216 | 40,320 |
| (3,0) | 448 | 4 | 1 | 28 | 532 | 806,400 |

The weighted occupancy floor is 2,734,341,120. The combined diagonal
is 22,302,720. Over all 33 allowed off-diagonal types the maximum
entry is 5,760. Hence the same ordered sum would satisfy

$$
2,736,316,800\le \text{total}
\le119\cdot22302720+119\cdot118\cdot5760=2,734,905,600.
$$

The contradiction has margin **1,411,200**. A larger code would
contain a 119-word subset, proving the upper bound. I also checked
the entries independently by enumerating the position selections
and disjoint pair lists, and obtained the same margin using integer
supporting lines for the occupancy floors.

## Comparison and credits

I ranked trials by percentage gain over the largest listed same-cell
benchmark. Only the first improved it. These are search results,
with no claim that all possible constructions have been compared.

| Ordinary cell | First GK with SAMP | Twice ASP | owhs GC | Twice owhs RC | Twice open RC claim or trial | Checked size |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (8,5,4) | 63 | 56 | none | 60 | 60 | **64** |
| (8,3,4) | 1,056 | 1,056 | 1,120 | 1,120 | 1,088 | 1,120 |
| (9,6,4) | 48 | 42 | 54 | none | 44 | 54 |
| (10,5,5) | 504 | 420 | none | none | 374 | 504 |
| (11,5,5) | 1,848 | 954 | none | 1,144 | 1,144 | 1,848 |
| (11,6,5) | 472 | 234 | none | 264 | 296 | 472 |
| (13,4,6) | 109,824 | 54,752 | none | none | 109,824 | 109,824 |

The [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
credits the 63 to Montemanni and Smith. It marks 504 and 472 with
x for [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
I checked the SAMP numbers through that update. The available
[article text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
describes Table 7 without its numerical rows.

I doubled [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg),
including entries even where weight may vary. Adjoining all reverse
complements to a valid RC code at this weight doubles the size.
The map preserves distance and weight. The cross distances including
each word to its own mate ensure separation and disjointness.

I checked all 39 entries of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
All 36,696 listed words passed size, alphabet, length, weight and
uniqueness checks. Adding mates for the 22 RC entries gave 494,144,500
unordered distance checks within entries.

I checked the changed paths of 759 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #847 and screened the 145 matching submission READMEs. None
claimed these seven ordinary cells. RC comparisons include trials
in #844 for lengths eight and nine, #820 for ten, #821, #834 and
#838 for eleven, and the 54,912 representatives in
[#716](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/716).

For the six other trials I checked the owhs lists at lengths eight
and nine, the shortened and punctured 504-word construction of #837,
the length-eleven polynomial checks with coefficients (1,2,2,0,3,3,1)
and the shortened additive construction with rotation seed 744,
and the checksum arrays of #716. At lengths up to eleven I counted
conflicts with every outside word by XOR convolution. At length
thirteen I counted by syndrome. The minimum outside degrees in
table order after the first row were 3, 3, 2, 5, 5 and 5. None
permitted an immediate addition.

The orbit search builds on [#840](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/840).
The exchange proof and the parity correction build on
[#846 (mrcoven94-136)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/846)
for ordinary (9,3,4). Here the triple columns alone give enough parity
correction. The kernels follow #809, #821 and #840. Prior submissions
to this problem include

#846 (mrcoven94-136), #844 (mrcoven94-135),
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

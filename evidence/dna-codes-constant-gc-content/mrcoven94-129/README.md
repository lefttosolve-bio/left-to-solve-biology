# 2,592 ordinary constant-GC words at (10, 4, 5)

$$
\boxed{2592 \le A_4^{\mathrm{GC}}(10,4,5) \le 5521}
$$

The construction adds **576 words (+28.57%)** to the 2,016 in the
[first Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html).
It adds 360 (+16.13%) to twice the 1,116-representative trial in
[#820](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/820).
Even doubling the separate 2022 report of 1,181 leaves a gain of
**230 words (+9.74%)**.

This is a single ordinary GC claim. Every word has five letters from
C and G. There is no reverse-complement condition. The optimum remains
open. The upper certificate excludes 5,522 words, and a separate
search proves that deleting up to eight words from this witness cannot
lead to a larger code by insertion.

## Reproduction

Run `python -I run.py` on Python 3.12. The program takes no inputs.
The first line is a JSON object with the parameters, all 2,592 literal
strings in `words`, unordered pair counts indexed by distance, exchange
statistics and the dual totals. The last line matches `claim.json`.

```json
{"interval": ["2592", "5521"]}
```

With only `run.py` mounted read-only in the one-CPU offline image
`lts-biology-run:ba0c7bb96b07`, the run took 5.481 seconds including
startup and printed 34,501 bytes. A repeat on Python 3.12.16 with
`resource.getrusage` took 5.047 seconds, measured 59,116 KiB peak
process RSS and gave identical output. Both `-O` and `-OO` returned
1 with empty stdout. Only standard library integer operations are
needed to check the certificates.

## Construction and distance verification

Number positions from zero at the left. Let $g$ mark membership in
the GC class and $t$ membership in TG, using bit $i$ for position $i$.
The letter is entry $2g_i+t_i$ of ATCG, indexed from zero.

For each of the 324 strings in `SEEDS`, keep its $g$ and replace $t$
by $t\oplus v$ for each member of the following binary space.

$$
T=\{0,165,363,462,594,759,825,924\}.
$$

A set bit swaps A with T and C with G. The verifier checks closure
under XOR and checks that each seed has the smallest $t$ in its orbit.
It tests length, alphabet and GC count on each generated string,
encodes it again and checks the predicted masks. It verifies
distinctness both as strings and as mask pairs.

For every unordered pair, XOR the GC masks and XOR the TG masks.
A position differs precisely when either XOR has that bit set.
The number of set bits after OR gives the Hamming distance.
An independent check using direct letter comparisons on stdout gave
the same counts for all 3,357,936 pairs.

| Distance | Pairs |
| ---: | ---: |
| 4 | 91,872 |
| 5 | 180,928 |
| 6 | 486,528 |
| 7 | 820,224 |
| 8 | 953,360 |
| 9 | 615,744 |
| 10 | 209,280 |

### Finding the seeds

I started with two blocks of five letters, adapting the block idea
described in #820. Regard each letter as two bits. I used an
eight-dimensional binary space $U$ of five-letter blocks, with
each nonzero block supported on at least two positions. I generated
it with two independent binary parity checks on the blocks by
choosing a basis of the two-bit alphabet separately at each position
and requiring the sum in those bases to vanish.

Partition the words by cosets of $\{(u,u):u\in U\}$ and keep only
weight-five members. Within a coset every nonzero difference has
weight at least four. I searched for mutually compatible cosets,
favoring insertions with the largest net number of words after
removing conflicts. This gave 2,208 words. The subgroup of translations
preserving each GC position was exactly $T$ in the low mask.
I split the cosets into these much smaller orbits, allowing parts
of a coset to move independently. Repeatedly inserting an orbit,
deleting its conflicts and temporarily excluding the deleted orbits
gave 324 orbits. The final set keeps 720 of the
initial words and introduces 1,872. The search choices play no role
in verification.

For reproducibility, the following eight blocks span the starting
space $U$ under bitwise XOR in the ATCG encoding.

```text
GTAAA ATGAA AAGCA AAACT CCAAT ACTAA AATGA AAAGG
```

These 17 coset representatives specify the 2,208-word starting set
after restriction to weight five.

```text
GGGGCAAAAA CGCGGATAAA CGGCTGTAAA CCGTGCTAAA CTCCGCAAAA GCGACTGAAA
CGACCAGAAA CCCTAGGAAA CCAGACCAAA GGTGTCCAAA GCAGTGGAAA GGAAGCGAAA
GCGCAATCAA GGCTCATCAA CCGAACACAA GGGTTTGCAA GGCCTAAACA
```

## Checking exchanges of individual words

Write $C$ for the witness and $N(y)$ for the set of members of $C$
within distance three of an outside word $y$ of weight five. For a
set $Y$ of additions write $N(Y)$ for their union. A set of mutually
compatible additions improves the code with at most eight deletions
if $|N(Y)|<|Y|$ and $|N(Y)|\le8$.

The verifier enumerates conflicts from each member of $C$. With no
change to $g$ there are 175 nonzero low differences of weight at most
three. Otherwise the only possible class change is one swap. There
are 25 swaps and for each, four choices on those two low bits and
nine choices off them (zero or one of eight). These are all the
possibilities because the class difference has even weight.

Translations in $T$ preserve the witness and the distances. The
program counts hits at canonical outside words and checks coverage
of exactly $\binom{10}{5}2^{10}-2592=255456$ outside words after
translation. Thus none can be inserted outright. It expands the lists
of size at most eight to individual words, leaving 40,384 candidates.
The additions in an exchange need not be a union of orbits.

Suppose $Y$ is an inclusion-minimal improving set. Every proper subset
$Z$ satisfies $|N(Z)|\ge |Z|$. Removing one word shows
$|N(Y)|=|Y|-1$ and every deletion must be hit at least twice.
The bipartite incidence graph on $Y$ and $N(Y)$ is connected,
since otherwise some component improves by itself.

For $y\in Y$ let $k=|N(y)|$. At least $k$ other members of $Y$
must share a deletion with $y$. Indeed the members sharing none
have at least as many neighbors as their number, all outside $N(y)$,
so their number is at most $|Y|-1-k$. The routine `possible` checks
that every deletion of $y$ can be shared. Its helper `enough` tries
all compatible choices of $k$ sharing words with at most $8-k$
additional deletions in the union. A failure excludes the entire
orbit by symmetry. Repeating gives 1,136, then 880, then 816 survivors.

Finally `expand` starts at each surviving orbit representative.
If a deletion has been hit only once, the search branches over every
compatible survivor that hits it without exceeding the budget.
If no such deletion exists and more words are needed, connectedness
allows the next word to touch a deletion already seen. The search
then branches over all such choices. Each step adds a distinct word,
and nine words would already improve. No branch succeeds.

## Upper bound by an integer association-scheme dual

Suppose there are $m=5522$ words. For an ordered pair write $r$ for
the number of GC positions lost, also the number gained. There are
$u=5-r$ common GC positions and $u$ common AT positions. Let $j,t$
count disagreements in these two sets respectively. The distance is
$2r+j+t$. These three indices classify pairs up to permuting positions
and independently swapping letters within each class at each position.

The verifier sums a positive integer combination of pair matrices.
The 67 coefficients appear in `WEIGHTS`. I found the support using
a numerical LP, imposed symmetry between the two classes and solved
the tight linear equations over the rationals. Clearing denominators
gave the integers used here. The verifier checks the inequalities
directly and requires no solver or tolerance.

### The 63 positive semidefinite kernels

For key $(a,b,\ell)$, select disjoint sets of $a$ GC positions and
$b$ AT positions. The feature is zero unless the classes agree with
the prescription. Otherwise multiply the low signs $(-1)^{t_i}$
at those positions, where $t_i$ is the word's low bit. On the
remaining positions select an ordered list of $\ell$ disjoint
unordered pairs. For each pair with $i<k$, multiply the feature by
$g_i-g_k$. Take the Gram matrix across all these features. Its sum
on ordered word pairs is a sum of squares.

Write $(x)_s$ for the falling factorial and define
$$
K_a(u,j)=\sum_{i=0}^a(-1)^i\binom ji\binom{u-j}{a-i}.
$$
The signed choices give $K_a(u,j)K_b(u,t)$. Of the $\ell$ contrasts,
say $i$ join a lost GC position to a gained one, contributing minus
one each. The rest join common GC to common AT, contributing plus
one. All other choices vanish. Assigning distinct endpoints in the
ordered slots therefore multiplies the signed choices by
$$
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(r)_i^2(u-a)_{\ell-i}(u-b)_{\ell-i}.
$$
If $a>u$ or $b>u$ the entry is zero. This is `entry` for three indices.

### Four integer occupancy bounds

A pattern $(a,b,p,q)$ specifies exact letters on $a$ GC and $b$ AT
positions, and only the class on another $p$ GC and $q$ AT positions.
All sets are disjoint. The pair entry counts patterns matching both
words and equals
$$
\binom{u-j}{a}\binom{u-t}{b}\binom{u-a}{p}\binom{u-b}{q}.
$$
Again use zero if either exact set cannot fit. Over ordered pairs
the sum is the sum of the squared pattern populations, including
the diagonal. The number of patterns and the hits per word are
$$
B=\binom{10}{a}\binom{10-a}{b}\binom{10-a-b}{p}
\binom{10-a-b-p}{q}2^{a+b},\qquad
H=\binom5a\binom5b\binom{5-a}p\binom{5-b}q.
$$
Write $mH=Bk+s$ with $0\le s<B$. Moving a hit between bins whose
counts differ by two or more, from larger to smaller, reduces the
sum of squares. Thus it is at least $(B-s)k^2+s(k+1)^2$.

| Pattern and its class swap | Coefficient each | B | H | k | s | Minimum each |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (1,3,4,0) and (3,1,0,4) | 591,736,320 | 201,600 | 50 | 1 | 74,500 | 425,100 |
| (2,3,0,1) and (3,2,1,0) | 940,101,120 | 403,200 | 200 | 2 | 298,000 | 3,102,800 |

The weighted floor is **6,336,985,729,536,000**. The diagonal entry
is 1,147,571,712,000. Exhausting all 78 triples with distance at
least four gives maximum off-diagonal entry zero. The total is thus
at most **6,336,890,993,664,000**, falling short by 94,735,872,000.
This contradiction excludes 5,522 and every larger size by taking
a subset.

## Cell selection and comparisons

I ranked the trials by the ratio to the largest comparison count
in their row. Only the length-ten distance-four result is submitted.
The ranking applies to the constructions tested. It gives no guarantee
about the largest possible improvement elsewhere.

| Ordinary cell | GK with SAMP | Twice ASP | owhs GC | Twice owhs RC | Twice open RC including trials | Twice 2022 report | Trial here |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| (9,3,4) | 3,012 | 2,708 | 3,072 | 3,072 | none | 3,654 | 2,912 |
| (9,4,4) | 555 | 550 | 613 | 628 | none | 860 | 642 |
| (9,6,4) | 48 | 42 | 54 | none | none | 72 | 45 |
| (9,7,4) | 18 | 16 | none | none | 16 | 22 | known ceiling 18 |
| (10,3,5) | 10,622 | 9,084 | none | none | 11,008 | 11,828 | 11,008 |
| (10,4,5) | 2,016 | 1,720 | none | 1,960 | 2,232 | 2,362 | **2,592** |
| (10,5,5) | 504 | 420 | none | none | 374 | 542 | 252 |

For an RC code satisfying the self comparisons, adjoining the mates
doubles its size. The mate map preserves weight and Hamming distance,
and all cross distances are at least the required minimum. I included
reported doubles as comparison thresholds even without a witness.

* The [first GK table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
  credits [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005)
  with the mark x on 504. The 2,016 has mark v for variable
  neighborhood search. I checked SAMP numerically through the GK
  update. The [available article text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
  describes Table 7 but did not expose its numerical rows.
* I read [Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
  of [Aboluion–Smith–Perkins (ASP, 2012)](https://doi.org/10.1016/j.disc.2011.11.021)
  directly and checked [Mikhail Levit's comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
  I included these counts even where weight choices are allowed.
* I checked all 39 records in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
  The checks covered sizes, distinctness, lengths, alphabets and
  weights on 36,696 listed words and 494,144,500 unordered distance
  checks after adjoining mates for RC records.
* [#820](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/820)
  claims 5,504 at distance three. Its comparison table also reports
  1,116 and 187 at distances four and five.
  [#421](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421)
  closes the RC cell at (9,7,4) with eight.
* [Bio-Constrained Codes with Neural Network for Density-Based DNA Data Storage, Table 3 (2022)](https://www.mdpi.com/2227-7390/10/5/845)
  gives the additional reported counts. I could not verify a
  1,181-word RC witness. The length-nine distance-seven report
  cannot satisfy this problem's conditions, since 22 would exceed
  the ordinary ceiling below. This does not settle the other reports.

At (9,7,4), the 18 from GK already meets the bound implicit in
[#421](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421)
and [King, Theorems 2 and 4](https://arxiv.org/abs/math/0306197).
Six words with a given letter at a fixed position would require
$15\cdot7=105$ total distance on eight remaining positions. Even
a balanced split of six into four letters has two agreeing pairs,
so at most $8\cdot13=104$ is possible. Thus the 18 position and
letter choices for A or T have capacity five each. Each word needs
five slots, giving at most 18 words. I claim no new closure there.

At (9,6,4), I tested cyclic orbits and obtained five orbits of nine.
The two-point and occupancy calculation excluded 101, leaving a gap
above the 54 from owhs. At distance three I varied a checksum on
prefixes of the GC mask as in #817, obtaining 91 groups of 32 at
length nine and 172 groups of 64 at length ten. At (9,4,4) I used
four paired positions and a final position, followed by individual
exchanges. At (10,5,5) I shortened the length-eleven check construction
described in #822 and varied the GC mask offset.

## Prior submissions and credits

On December 14, 2026 I screened the changed paths of 744
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #832 and checked the 137 matching submission READMEs.
No open submission claimed ordinary (10,4,5).

The paired-block starting point draws on #820. The mask distance
calculation and exchange argument build on #817 and #823. The
upper certificate uses the sign and class contrasts and occupancy
method of #809, #817, #822 and #823. The exact RC results of #421,
#443 and #552 are related precedents. The following list credits
the prior submissions on this problem by PR and submission identifier.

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
#552 (marko-vasic-1), #480 (Faisven22-1), #475 (mrcoven94-2),
#455 (brightburrow-1), #443 (Nyovelt-1), #421 (mrcoven94-1),
#396 (mv2sa-1), #371 (TaifengYi-1), #302 (pankajarm-1),
#98 (sobrien032-1), #60 (chambersmason-1).

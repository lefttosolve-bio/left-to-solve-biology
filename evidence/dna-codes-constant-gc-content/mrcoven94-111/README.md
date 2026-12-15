# 124 reverse-complement representatives at length 12 and distance 7

$$
124 \le A_4^{\mathrm{GC,RC}}(12,7,6) \le 546.
$$

This improves the 100 representatives in the 2026 collection by **24%**.
The 124 representatives and their mates give 248 distinct words with
six G or C letters each. Every pair differs in at least seven positions.
No exchange that removes at most seven representatives can increase
the size. The exact maximum remains open.

This submission claims one cell of the second table.

## Reproduction

Run `python -I run.py` with Python 3.12. The standalone verifier uses
standard-library integer arithmetic. It prints a JSON record with
the literal representatives in `words`, distance counts indexed from
zero, exchange statistics and upper certificate totals. The final line
matches `claim.json`.

```json
{"interval": ["124", "546"]}
```

The official offline Docker run in `lts-biology-run:ba0c7bb96b07`
mounted only `run.py` read-only on one CPU. It took 8.431 seconds
including startup and printed 2,356 bytes. A repeat under the same
limits using Python 3.12.16 and `resource.getrusage` took 7.444
seconds, measured 22,144 KiB peak process RSS and produced identical
stdout. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Use six base-four digits per block, least significant first. Digits
0, 1, 2 and 3 stand for A, C, T and G. Complementation toggles the
high bit of each digit. The low bit indicates membership in GC.
All additions below are bitwise XOR.

Let $U$ be the binary span of 170, 2720, 3575, 117 and 754. For
each row and each $u\in U$, take blocks $a=p+u$ and $b=a+v$.
Display the complement of $a$ followed by the reversal of $b$.
Reverse complementation then exchanges the blocks. Since $v$ is
nonzero and belongs to $U$, this replaces $u$ by $u+v$ and has no
fixed point. Keep the words of weight six.

| $v$ | $p$ | Words retained |
| ---: | ---: | ---: |
| 3575 | 4 | 32 |
| 223 | 3780 | 32 |
| 1445 | 964 | 32 |
| 2570 | 3652 | 32 |
| 3421 | 3712 | 32 |
| 557 | 2692 | 16 |
| 3952 | 3140 | 32 |
| 1879 | 192 | 32 |

I adapted the diagonal coset search of [#732](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/732).
The first two generators change only high bits. Together they give
four choices at each projected block, and their three nonzero sums
each change four letters per block. I searched for three further
generators giving a space of minimum block distance four. I scored
each candidate row by its number of retained mate pairs and searched
for mutually compatible rows. For two rows the distance test before
weight selection minimizes
$\mathrm{wt}(z)+\mathrm{wt}(z+v+v')$ over $z\in p+p'+U$,
where weight here counts nonzero base-four digits.

Choose the lexicographically smaller string of each of the 120 pairs.
I searched for exchanges using outside pairs conflicting with at most
four original pairs. Inserting a pair removes its conflicts and may
free other candidates. The final exchange deletes the four strings in
`REMOVE` and adds the eight in `ADD`. The verifier checks these sets
and the resulting code directly. Repeating the search is unnecessary.

## Distance checks

The program constructs every mate from the letters. It checks length,
alphabet, weight and distinctness on the doubled list. It compares
every unordered pair character by character, including all $124^2$
cross comparisons, and checks each self comparison separately.

| Distance | All unordered pairs | Of which own mates |
| ---: | ---: | ---: |
| 7 | 6,624 | 0 |
| 8 | 2,478 | 60 |
| 9 | 13,632 | 0 |
| 10 | 108 | 0 |
| 11 | 6,624 | 0 |
| 12 | 1,162 | 64 |
| Total | 30,628 | 124 |

An independent check read the emitted strings, assigned one bit per
letter in each four-bit field and subtracted the number of shared bits
from 12. It reproduced both columns.

## Exchange check

This additional check concerns this particular code. For an outside
mate pair $x$, write $N(x)$ for the selected pairs it conflicts with.
The verifier covers all $\binom{12}{6}2^{12}$ words by scanning GC
masks and low masks, using one orientation under reverse complement.
Here the low mask marks T or G. This is a fresh encoding of the
printed strings. It discards selected words and self distances below
seven.

For each GC mask, one 4,096-bit integer represents a set of low masks.
A conflict requires six or more matching letters. The two half tables
test at least $i$ matches on the left and $6-i$ on the right for
$i=0,\ldots,6$. OR the hits against both members of each selected pair
before counting, so each pair contributes at most once. The fourth
counter bit stays set once the count reaches eight. The verifier then
recomputes every smaller neighborhood directly. There are no empty
neighborhoods.

If an exchange improves the size, some connected component of the
insertions, linked by overlapping neighborhoods, has more insertions
than neighbors. Indeed, distinct components have disjoint neighbor
sets. For each connected union of at most seven neighbors, collect
all candidates whose neighborhoods lie in the union. The program
builds every such union by starting at a single neighborhood and
adding intersecting neighborhoods in connected order. Steps adding
no new neighbor can be skipped. A branch on taking or omitting each
candidate checks that no compatible subset exceeds the union size.

| Size | Outside pairs of this degree | Connected unions | Largest candidate list |
| ---: | ---: | ---: | ---: |
| 1 | 0 | 0 | 0 |
| 2 | 32 | 24 | 2 |
| 3 | 55 | 59 | 3 |
| 4 | 285 | 401 | 2 |
| 5 | 530 | 1,879 | 5 |
| 6 | 1,874 | 10,131 | 7 |
| 7 | 4,410 | 59,130 | 8 |

## Integer association-scheme upper certificate

A family of 547 representatives gives 1,094 distinct ordinary words
after adjoining mates. This uses the self condition and the fact that
reverse complementation preserves distance and GC weight. Choose any
$m=1093$ of those words. The following certificate rules out such a
subset, so $2M\le1092$.

For an ordered pair let $r$ count GC-to-AT changes. There are also
$r$ AT-to-GC changes. Each class has $u=6-r$ common positions.
Let $j,t$ count letter disagreements on the common GC and AT
positions, respectively. The verifier treats the diagonal separately
and checks all 90 triples with $0\le r\le6$, $0\le j,t\le u$ and
$2r+j+t\ge7$.

### Positive semidefinite terms

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_k$ denote
a falling factorial. For a triple $(a,b,\ell)$ the kernel is zero
when $a>u$ or $b>u$. Otherwise it is

$$
K_a(u,j)K_b(u,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC and $b$ AT positions. A feature is
zero if the word fails any class test. Otherwise take the product
of letter signs on these positions, positive for A and C and negative
for T and G. Multiply by $g_p-g_q$ for each of an ordered list of
$\ell$ disjoint ordered pairs of unused positions, where $g$ is the
GC indicator.

Sum products of two words' features over all choices. The selected
signs produce the two polynomial coefficients. A positive contrast
uses common GC and common AT endpoints, a negative one uses opposite
class changes. The falling factorials count distinct endpoints after
choosing the $i$ negative contrasts. Each pair allows two orientations.
Dividing the resulting Gram matrix by $2^\ell$ gives the displayed
kernel. Its sum over ordered pairs is nonnegative.

### Occupancy terms

For $(a,b,0,0)$ count shared patterns of $a$ exact GC and $b$ exact AT
letters. The kernel is $\binom{u-j}a\binom{u-t}b$. There are
$P=2^{a+b}\binom{12}a\binom{12-a}b$ patterns and
$L=m\binom6a\binom6b$ incidences. The ordered-pair sum is the sum of
squared pattern occupancies. Write $L=qP+e$ with $0\le e<P$.
Summing $(h-q)(h-q-1)\ge0$ over integer occupancies $h$ gives the
lower bound $(P-e)q^2+e(q+1)^2$.

### Contradiction

I selected multipliers by linear programming offline, combined the
two class orders symmetrically and rounded to integers. The verifier
uses 41 positive semidefinite terms and four occupancy terms with
positive integer multipliers. Let $F$ be the weighted occupancy lower
bound, $S$ the diagonal score and $U$ the largest allowed off-diagonal
score. The total must satisfy $F\le mS+m(m-1)U$.

```text
F                 146314915824612480
S                     99436683322198
U                        31526305994
F - mS - m(m-1)U       2209276475402
```

The positive excess proves $M\le546$. A separate calculation multiplied
the sign polynomials, recursed on the first contrast, and maximized
$(2q+1)L-q(q+1)P$ over integers from zero to $m$ for each occupancy
term. All four totals agreed.

## Choice of cell

For each assigned RC entry I compared with the largest reported lower
bound $B$ across the four columns. The last column gives the first
count above $124B/100$. The comparison ranks the trials examined.
It does not establish the best possible improvement across all codes.

| $(n,d,w)$ | GK 2010 | ASP 2012 | Survey XII | owhs | Trial or family ceiling | Needed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (12,4,6) | 14,624 | 14,784 | 14,784 | absent | 15,104 | 18,333 |
| (12,5,6) | 1,381 | 1,848 | 1,848 | absent | 1,984 | 2,292 |
| (12,6,6) | 924 | 924 | 924 | absent | 944 | 1,146 |
| (12,7,6) | 87 | 87 | 87 | 100 | **124** | 125 |
| (13,7,6) | 206 | 206 | 206 | 209 | 211 | 260 |
| (14,4,7) | 192,192 | 192,192 | 192,192 | absent | 153,600 | 238,319 |
| (14,7,7) | 749 | 796 | 796 | absent | 640 | 988 |

I used the [Gaborit–King second table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Its x labels credit Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005) in the
ordinary table. For [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021),
which allows a choice of GC weight, I used
[Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records 137 ties and 33 improvements. All seven values agree with
Limbachiya, Rao and Gupta, [The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
The seven cells are in XII. XIII starts at distance ten.

I checked all 39 records and 36,696 listed strings in
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, alphabet, length, weight, uniqueness and distance. Adjoining
mates for RC records gave 494,144,500 unordered comparisons in total.
Only `GCRC_n12_d7` and `GCRC_n13_d7` matched. The selected cell gains
24 representatives over the former and 37 over the older tables.

I repeated the restricted screens from #745 and mrcoven94-106.
At length 12 and distance four, six conflicting swaps form a matching
on the 12 positions. Of 924 GC masks, 20 are unions of three pairs.
Toggling the first singly occupied pair matches the remaining masks
into conflicts. At most $(20+904/2)64/2=15104$ representatives fit
if entire checksum rows are retained. At five and six, I enumerated
mirrored class projections and paired translations for the shortened
#718 code and the two circulant generators in #745. Their largest
weight-six layers contained 3,968 and 1,888 words before the mate
checks. At five I also constructed a 1,968-pair layer after discarding
fixed words.

At length 13 I checked all distances on the 422 words of the #741
trial. The 252 in the mrcoven94-106 comparison is the threshold to
exceed that submission's percentage. The trial has 211 representatives.
At length 14 I repeated the #715 checksum screen with one position
pair omitted, obtaining 1,200 groups of 128 representatives. I also
reconstructed the #732 trial at seven from 12 diagonal cosets based
on the cyclic shifts of block 89 and verified the 1,280-word layer.

On December 14, 2026 I checked changed paths for 715
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #802 and screened the 114 matching submission READMEs.
None claimed any of these seven RC cells. In particular, #800 covers
the ordinary table, and #741 and #745 discuss trials in other cells.

## Related work

The two-block construction follows #732. The exchange method and
integer certificate build on mrcoven94-106, GC,RC (15,7,7), and
#802 (mrcoven94-105), GC,RC (16,10,8). The neighborhood proof adapts the
ordinary-code argument of #800 (mrcoven94-103), GC (13,7,6), to
whole mate pairs. Related ordinary constructions include
#801 (mrcoven94-104), GC (14,3,7), and #799 (mrcoven94-102), GC (20,13,10).

Earlier submissions on this problem include the following.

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

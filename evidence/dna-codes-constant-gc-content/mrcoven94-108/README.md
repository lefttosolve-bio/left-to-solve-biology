# 382 reverse-complement representatives at length 16 and distance 9

$$
382 \le A_4^{\mathrm{GC,RC}}(16,9,8) \le 3970.
$$

This improves the second-table lower bound of 243 by 139 representatives
(**57.20%**). The 382 representatives and their mates form 764 distinct
words of GC weight eight. The minimum distance among all 764 words is
nine. The minimum distance to a word's own mate is ten. This submission
claims only this cell. The exact maximum remains open.

## Reproduction

Run `python -I run.py` with Python 3.12. Only the standard library is
needed. All certificate calculations use integers. The first JSON line
gives the parameters, all representatives as literal strings in `words`,
distance histograms indexed from zero and the dual totals. The last line
matches `claim.json`.

```json
{"interval": ["382", "3970"]}
```

With only `run.py` mounted read-only, the one-CPU offline run in
`lts-biology-run:ba0c7bb96b07` took 1.177 seconds including startup
and emitted 7,667 bytes. A repeat on Python 3.12.16 measured 11,392 KiB
peak process RSS with identical output. Both `-O` and `-OO` exited 1
with empty stdout. A separate audit used one-hot letter masks for
distances, polynomial multiplication for the sign coefficients and
a first-pair recurrence for the contrast. It reproduced both histograms
and the certificate totals.

## Construction

Use five-bit inputs $x,y$ in the range 0 through 31. Define a block
$B(x,y)$ of eight letters indexed by $i=0,\ldots,7$. Write $x_k,i_k$
for bits numbered from the least significant end. Its GC bit is

$$
g_i(x)=x_0+x_1 i_0+x_2 i_1+x_3 i_2 \pmod 2.
$$

The low bit $t_i$ is the parity of the bitwise AND of $x+32y$ with
column $i$ of the following list.

```
551  1007  676  617  727  936  25  874
```

Read $2g_i+t_i$ in zero-based ATCG order. Concatenate the first block
and the reverse complement of the block with swapped inputs to form

$$
W(x,y)=B(x,y)\,\mathrm{rc}(B(y,x)).
$$

Thus $\mathrm{rc}(W(x,y))=W(y,x)$. Take $x>y$ and retain words with eight
GC letters. The 32 inputs give two constant-zero masks, two constant-one
masks and 28 balanced masks, since each nonconstant affine function
takes each value four times. Hence $\binom{28}{2}+2\cdot2=382$ input
pairs qualify. The 28 balanced diagonal inputs would give self-RC words
and are excluded.

The GC projection follows the two Reed–Muller blocks of
[#725](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/725).
I searched for a low-bit map with the block exchange built in. Before
applying RC to the second block, the two-block map is binary linear.
For each nonzero input difference I counted the positions with at least
one nonzero bit. I minimized the sum of deficits below nine, testing
single column-bit flips and increasing weights on persistent violations.
Swapping the two inputs preserves distance, so only one orientation
was needed during search. The verifier uses the final columns directly.

The verifier checks the length, alphabet and GC count of every word and
mate, then tests all unordered pairs of the doubled set. The last column
below counts a subset of the middle column.

| Distance | Pairs among 764 words | Representative with own mate |
| ---: | ---: | ---: |
| 9 | 25,232 | 0 |
| 10 | 36,640 | 96 |
| 11 | 54,976 | 0 |
| 12 | 54,136 | 144 |
| 13 | 52,672 | 0 |
| 14 | 51,258 | 98 |
| 15 | 12,864 | 0 |
| 16 | 3,688 | 44 |
| Total | 291,466 | 382 |

## Why 3,971 representatives are impossible

Adjoining all mates to 3,971 representatives gives 7,942 distinct
words with the required GC weight and minimum distance, since RC is
an isometry preserving GC weight. Select any $m=7941$ of those words.
The following ordinary association-scheme dual uses the integer
multipliers of #725 to exclude this subset.

For an ordered pair let $r$ count GC-to-AT changes. There are equally
many AT-to-GC changes. The pair has $u=8-r$ common GC positions and
$u$ common AT positions. Let $j,t$ count disagreements within them,
respectively. The verifier scores the diagonal separately and tests all
190 triples with $0\le r\le8$, $0\le j,t\le u$ and $2r+j+t\ge9$.

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use falling factorials
$(x)_k$. For a positive entry at index $\ell$ in row $(a,b)$ of
`PSD`, the kernel is zero if $a>u$ or $b>u$. Otherwise it is

$$
K_a(u,j)K_b(u,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

To see positive semidefiniteness, select disjoint sets of $a$ GC and
$b$ AT positions. A word gets value zero if any selected class fails.
Otherwise multiply its selected letter signs (A and C positive, T and
G negative) by $g_p-g_q$ for each of an ordered list of $\ell$ disjoint
ordered pairs of unused positions. Summing products of these features
over all choices gives the two sign coefficients and the contrast sum
above, up to the factor $2^\ell$ for orientations. A positive contrast
uses common GC and common AT endpoints. A negative contrast uses the
two opposite class changes. The falling factorials count endpoints
without replacement. The total over all ordered word pairs is therefore
a positive scaling of a sum of squares.

For each $(a,b)$ in `OCC`, the number of shared exact-letter patterns
is $\binom{u-j}{a}\binom{u-t}{b}$. There are
$P=2^{a+b}\binom{16}{a}\binom{16-a}{b}$ patterns and
$L=m\binom8a\binom8b$ incidences. Their ordered-pair sum is the sum
of squared occupancies. Write $L=qP+e$, $0\le e<P$. Every integer
occupancy $h$ satisfies $(h-q)(h-q-1)\ge0$, giving the lower bound
$(P-e)q^2+e(q+1)^2$.

Each term is added in both class orders with the same nonnegative
weight. This doubles the occupancy floor because both classes have
size eight. Let $F$ be that weighted floor, $S$ the diagonal score and
$U$ the largest allowed off-diagonal score. The sum of scores must
satisfy $F\le mS+m(m-1)U$. The verifier obtains

```text
F                   47325413905147207200
S                       3251404830930256
U                           341062392234
F - mS - m(m-1)U        1499076292303944
```

The positive gap is a contradiction. Thus $2M\le7940$, giving $M\le3970$.

## Cell selection

I compared the four candidate RC cells against the largest published
entry in each row. The final column is the smallest integer that would
beat the ratio $382/243$.

| Distance | Gaborit–King 2010 | ASP 2012 | Survey XII/XIII | To exceed ratio |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 13,174,400 | 13,174,400 | 13,174,400 | 20,710,374 |
| 7 | 12,864 | 13,856 | 13,856 | 21,782 |
| 9 | 243 | 243 | 243 | 383 |
| 11 | 52 | 68 | 68 | 107 |

The [Gaborit–King (2010) second table](https://rambutan.umassmed.edu/king/dnacodes.html)
credits Montemanni and Smith for 243 and incorporates results by Smith,
Aboluion, Montemanni and Perkins [SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
I checked [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
through [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records increases at seven and eleven and ties at three and nine.
The survey values come from Limbachiya, Rao and Gupta,
[The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
I checked all 39 entries and 36,696 words in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Its only length-16 entry has distance twelve.

At distance three, a binary linear kernel within one GC mask has
disjoint radius-one balls of size 17. Its size is a power of two
at most $65536/17$, hence at most 2,048. An RC-closed slice of an
affine binary parent therefore gives at most
$\binom{16}{8}\cdot2048/2=13{,}178{,}880$ representatives, as in
the screen of #707.

At seven I checked all 32 cosets of the binary $\mathrm{RM}(2,4)$
projection. At most 870 masks have weight eight. With 32 words per
mask this gives at most 13,920 representatives before removing fixed
words. At eleven I checked all 512 cosets of the GC projection of
the punctured ovoid in #742. At most 72 masks have weight eight,
giving at most 72 representatives with two words per mask.

At nine I also tried reversal permutations within the two blocks
and searched for an extra pair with all 764 words held fixed.
For the latter check I enumerated weight-eight masks and all low
masks up to block exchange in the raw coordinates. No additional
nonfixed pair survived the distance tests. These searches rank the
families tried. Neither certificate depends on search completeness.

## Prior submissions

The [open PR review](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
covered changed paths for 710 open PRs through #797 and the 110
matching submission READMEs. No submission claims the selected RC
cell. The ordinary result in #725 supplies the projection and upper
dual. The new columns make block exchange implement RC. The verification
and proof presentation adapt mrcoven94-105 (GC,RC at 16,10,8) and
#788. Related ordinary GC submissions include mrcoven94-104 (14,3,7),
mrcoven94-103 (13,7,6) and mrcoven94-102 (20,13,10).

Related submissions on this problem include
#797 (mrcoven94-101), #796 (mrcoven94-100), #793 (mrcoven94-99),
#792 (mrcoven94-98), #791 (mrcoven94-97), #790 (mrcoven94-96),
#789 (mrcoven94-95), #788 (mrcoven94-94),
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

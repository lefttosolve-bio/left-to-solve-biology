# 196 reverse-complement representatives at length 16 and distance 10

$$
196 \le A_4^{\mathrm{GC,RC}}(16,10,8) \le 717.
$$

The lower bound adds 113 representatives to the published 83, an
increase of **136.14%**. The 196 representatives and their reverse
complements form 392 distinct words. The minimum Hamming distance is
ten, including 32 representatives at distance ten from their own mate.
This submission claims one cell in the second table. Its exact maximum
remains open.

## Reproduction

Run `python -I run.py` with Python 3.12. The verifier needs no input,
solver, network or other file. It uses only standard-library integer
arithmetic. The first JSON line gives the parameters, the 196 literal
representatives in `words`, distance histograms indexed from zero and
the upper certificate totals. The final line matches `claim.json`.

```json
{"interval": ["196", "717"]}
```

With only `run.py` mounted read-only, the offline one-CPU Docker
command in `lts-biology-run:ba0c7bb96b07` took 0.762 seconds including
startup and wrote 4,109 bytes. A second run on Python 3.12.16 using
`resource.getrusage` reported 11,264 KiB peak process RSS and identical
output. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Write a word as two 16-bit masks $(g,t)$, with bits numbered from zero.
A set bit in $g$ selects GC. To display the word, XOR $t$ with 255 and
read each digit $2g_j+t_j$ in zero-based ATCG order. Use positions
0 through 7, then $8+p(j)$ for $j=7,6,\ldots,0$, where $p$ exchanges
0 with 1 and 2 with 3. The other four indices stay fixed.

Let $J$ exchange the two bytes and apply $p$ within each byte. This is
reversal in display order. Reversal takes the display offset 255 to
65280, and complementation flips all 16 low bits. Thus the displayed
reverse complement acts on the raw masks by $(g,t)\mapsto(Jg,Jt)$.

For an eight-bit input $x$ let $H(x)$ be the XOR of the rows in
`ROWS` selected by its set bits. Use both $k=0$ and $k=65535$.

| Input | GC mask | Low mask | Words |
| --- | --- | --- | ---: |
| All even-weight $x$ | $257x\oplus255$ | $H(x)\oplus839\oplus k$ | 256 |
| Weight four except 15 and 240 | $257x$ | $H(x)\oplus s(x)\oplus k$ | 136 |

Here $s(x)=255$ for $83,92,163,172$ and zero otherwise. The first
row has one GC per pair of corresponding byte positions. The second
has two GC letters on each of four pairs.

The GC masks follow the paired construction of [#734](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/734).
I searched for a new low-bit map with the reversal symmetry used in
[#733](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/733).
For each even nonzero difference $x$, let $z$ count set bits of $H(x)$
outside $257x$. I varied the rows using weighted penalties for violations
of $10-2\,\mathrm{wt}(x)\le z\le 6$. This tests both choices of the
complement bit. I then searched the low shifts for the first row.

For these rows, $JH(x)$ differs from $H(p(x))$ by 65535 if bits 4 and
6 of $x$ differ, and by zero otherwise. Also $J(839)\oplus839=H(255)$.
The first row sends $x$ to $p(x)\oplus255$, which has no fixed input.
In the second row with no exclusions or switches, exactly the inputs
15, 83, 92, 163, 172 and 240 yield self-reverse-complement words.
Dropping all six would give 192 representatives. A search over low
shifts compatible with the first row recovered four of the six inputs.
For each recovered input, $J(255)\oplus255=65535$ exchanges the two
choices of $k$ under the mate operation. The remaining two inputs are
omitted. Taking the lexicographically smaller word of each orbit
gives 196 representatives.

## Direct checks

The verifier reconstructs every mate from the emitted strings. It checks
the alphabet, length, weight and distinctness on both halves, and compares
every unordered pair character by character. This includes all $196^2$
cross comparisons. The last column is a subset of the middle column.

| Distance | Pairs among 392 words | Representative with own mate |
| ---: | ---: | ---: |
| 10 | 25,792 | 32 |
| 12 | 24,464 | 56 |
| 14 | 25,792 | 64 |
| 16 | 588 | 44 |
| Total | 76,636 | 196 |

An independent check of Docker stdout encoded each letter as a single
set bit in a four-bit field. Subtracting the count of shared bits from
16 reproduced both columns.

## Why 718 representatives are impossible

Adjoining all mates to 718 representatives would give 1,436 distinct
words of weight eight and minimum distance ten. Reverse complementation
is an isometry and preserves GC weight. Select any $m=1435$ of these
words. The following ordinary association-scheme certificate uses the
integer multipliers of #734 to exclude this subset.

For an ordered pair let $r$ count GC-to-AT changes. There are equally
many AT-to-GC changes. The pair has $u=8-r$ common GC positions and
$u$ common AT positions. Let $j,t$ count disagreements within them,
respectively. The verifier scores the diagonal separately and tests all
162 triples with $0\le r\le8$, $0\le j,t\le u$ and $2r+j+t\ge10$.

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
$U$ the largest allowed off-diagonal score. Necessarily
$F\le mS+m(m-1)U$. The exact calculation gives

```text
F                 879894937547951080
S                    325140477665336
U                       200838016010
F - mS - m(m-1)U      35891132976020
```

The positive excess rules out the subset, so $2M\le1434$ and
$M\le717$. A separate calculation multiplied the sign polynomials,
recursed on the first contrast pair and maximized
$(2q+1)L-q(q+1)P$ over integers $0\le q\le m$ for each occupancy
term. It reproduced all four integers.

## Selection and benchmarks

The last column gives the smallest representative count that would
strictly exceed the ratio $196/83$ using the largest listed benchmark
in that row. Distance ten gave the strongest improvement found in
this screen. This is not an optimality claim across constructions.

| Distance | Gaborit–King 2010 | ASP 2012 | Survey | Needed to exceed ratio |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 13,174,400 | 13,174,400 | 13,174,400 | 31,110,632 |
| 7 | 12,864 | 13,856 | 13,856 | 32,721 |
| 9 | 243 | 243 | 243 | 574 |
| 10 | 83 | 83 | 83 | 197 |
| 11 | 52 | 68 | 68 | 161 |

At distance three, within each of the 12,870 GC masks the binary
low bits have disjoint radius-one balls of size 17. Even allowing
$\lfloor65536/17\rfloor$ words per mask gives at most 24,806,925
representatives. At distance eleven the ordinary bound 285 in
[#742](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/742)
allows at most 142 representatives.

At distance seven I screened the size limit of the additive
$2^{16}$-word family that includes the extended quaternary BCH
construction. The binary kernel of its GC projection has size
at most $65536/697$ by disjoint radius-three balls. Hence the
projection has rank at least ten. Even allowing affine shifts, at
most $255/256$ of the parent can have GC weight eight. Indeed the sum
of the 16 GC signs on the input space is an integer combination of
binary characters. It cannot vanish identically, as cancellation
would require every coordinate character to occur at least twice,
giving rank at most eight. Its mean square is at least one by
orthogonality and each square is at most 256. Thus at most 32,640
representatives fit in such a parent. At distance nine the
$2^{10}$-word additive family used by
[#725](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/725)
allows at most 512 representatives even before the GC restriction.
These two family screens leave larger or different parents open.

For distance ten I also searched for additional mate pairs with
the first 256 words held fixed. I grouped GC masks by translations
$257x$ for even-weight $x$, translating low bits by $H(x)$, which
preserves this base. Testing all low masks modulo complementation
for a weight-eight member of each group left 2,240 compatible
complement pairs after expansion, all on doubled weight-four masks.
Filtering by distance to the mate left 1,930. I grouped the candidates
by GC mask up to $J$ and searched compatible choices across groups.
I found no extension to 197 representatives. Neither endpoint of
the interval relies on that search.

I used the [Gaborit–King (2010) second table](https://rambutan.umassmed.edu/king/dnacodes.html),
which credits Montemanni and Smith for the entry 83 and includes
work by Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
The [Aboluion–Smith–Perkins (2012) Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
values are from [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports increases at distances seven and eleven and ties for
the other three. The survey columns come from Limbachiya, Rao and
Gupta, [The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
I checked all 39 entries and 36,696 words in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Its sole length-16 entry has distance twelve.

## Prior submissions

The [open PR review](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
covered changed paths for 710 open PRs through #797 and 110 matching
submission READMEs. None claims any of the five RC cells above.
The 396 words in #734 address ordinary GC. The present witness
uses a different low-bit map and four switches to enforce RC.
The verification format follows #788 and #782.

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

# 60 ordinary constant-GC words at (19, 14, 9)

$$
\boxed{60\le A_4^{\mathrm{GC}}(19,14,9)\le101}
$$

The 60 words improve the first Gaborit–King table's 38 by 22
(+57.89%). They exceed twice the Aboluion–Smith–Perkins value of 18
by 24 (+66.67%). This claims one ordinary GC cell. There is no
reverse-complement constraint. The exact maximum remains open.

The construction keeps 60 of the 64 words of a binary affine code.
Below I show that 60 is the most one can retain from any binary
affine parent of minimum distance at least 14. The bound of 101
applies to arbitrary codes.

## Reproduction

Run `python -I run.py` with Python 3.12. The first JSON line gives
the parameters, the sorted list of literal strings in `words`, the
unordered distance histogram indexed from zero and the integer
certificate totals. The final line matches `claim.json`.

```json
{"interval": ["60", "101"]}
```

The one-CPU offline Docker command in the question, using
`lts-biology-run:ba0c7bb96b07` with only `run.py` mounted read-only,
took 0.641 seconds including startup and printed 1,825 bytes.
An instrumented repeat in Python 3.12.16 gave identical output and
11,136 KiB peak process RSS via `resource.getrusage`. Both `-O`
and `-OO` exited 1 with empty stdout. The verifier uses only the
standard library and integer arithmetic.

It checks the parent minimum distance and then independently checks
the 60 strings for uniqueness, length, alphabet, GC weight and every
pairwise distance. Of 1,770 pairs, 1,350 have distance 14 and 420 have
distance 16. A separate audit packed each emitted letter as a single
set bit in a four-bit field and counted shared bits. It reproduced
both counts.

## Constructing the code

Write $p(x,a)$ for the parity of the bitwise AND of $x$ and $a$.
For $0\le x<64$ use these three rows of 19 entries.

```text
a    1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 16 32 32
b   34 61 49 42 49 41 27 21 23 39 20 22 51 38 53 43 44 24 25
s    1  1  1  1  1  1  1  1  1  1  1  1  1  1  1  0  1  0  1
```

For column $(a,b,s)$ take digit $2(p(x,a)\oplus s)+p(x,b)$
in zero-based ATCG order. The final two pairs each contribute
one GC letter. If the low four bits of $x$ are nonzero, eight
of the first 15 parities are one. Complementing them leaves seven
GC letters there, hence nine in total. The four other inputs give
weight 17. This explains the size $15\cdot4=60$.

### Finding the columns

A letter difference with bits $(g,t)$ contributes either zero
or two ones to $(g,t,g\oplus t)$. Thus each column corresponds
to a triple of binary linear forms $a,b,a\oplus b$. It suffices
to arrange that the 57 forms have binary weight at least 28
on every nonzero input difference.

I fixed the GC forms above and designed the multiset of all 57
forms first. Start with the integers 1 through 63, remove
$17,18,19,33,36,37,48,54,55$ and add another copy of each of
$16,32,49$. The 63 original forms have weight 32 on each
nonzero difference. The modified multiset has weights 28 and 32
on 48 and 15 differences respectively.

After subtracting the 19 required GC forms, I searched for a
partition of the remainder into pairs $b,c$ with $b\oplus c=a$.
I used a binary selection variable for each candidate triple,
with equality constraints for the prescribed multiplicities of
the first entries and the remaining entries. The rows above
are one solution. The numerical search is unnecessary for verification.

I also tested all $\binom{19}{9}2^{19}=48,432,676,864$ potential
words for insertion into the 60. For each GC mask and 13-bit
prefix of the low mask I kept a 64-bit set of possible suffixes.
For each existing word I counted the prefix mismatches, then
intersected with the suffixes giving enough additional mismatches
on the last six positions. No candidate survived. This separate
search establishes maximality under insertion only.

### Why 60 is optimal within this construction class

Here a binary affine parent means an affine subspace of the 38
letter bits with minimum quaternary distance at least 14 before
the GC filter. This section is independent of the interval proof.

First, any length-19 quaternary parent of this distance has size
at most 112. For two words at distance $h$, put $K=57-4h$.
It is the inner product of their 57 signs obtained by encoding
each letter as $((-1)^g,(-1)^t,(-1)^{g+t})$. Let $L$ be the
inner product for all products of two signs from different
positions, taking each unordered pair once. Within a position
the product of any two signs is the third. Thus
$K^2=57+2K+2L$ and
$$
16(h-14)(h-19)=(K-1)(K+19)=38+20K+2L.
$$
Both Gram sums are nonnegative. The polynomial is nonpositive
off the diagonal and equals $16\cdot14\cdot19$ on it. Summing
over ordered pairs of $M$ words gives $38M^2\le4256M$.

An affine size above 60 must therefore be 64. Parametrize it
injectively by six bits. Let $F(x)$ be the sum of the 19 GC signs
$(-1)^{g_i(x)}$ minus one. The desired inputs are exactly its
zeros. Its Walsh expansion has at most 20 nonzero coefficients.

If $F$ has one to three exceptional inputs, translate one to zero.
All exceptions then lie in a subspace of dimension at most two.
The Fourier coefficients depend only on the restriction of the
character to that subspace, so each nonzero restriction value
contributes at least 16 nonzero coefficients (at least 32 in
dimension at most one). With three exceptional inputs the subspace
has size four. A single nonzero Fourier coefficient on that
subspace would give a multiple of a character, nonzero on all
four inputs. Thus at least two are needed, again giving at least
32 coefficients, impossible.

Finally, if $F$ vanishes identically, the constant term requires
at least one constant GC bit. Every nonconstant GC form must occur
with both signs to cancel. Of the 57 binary forms for differences,
at most 56 are nonzero. At least 56 are necessary since
$63\cdot28>55\cdot32$. Hence exactly one is zero and some nonzero
form repeats. On the 31 nonzero inputs annihilating that repeated
form the total weight is at most $54\cdot16=864$, less than
$31\cdot28=868$. This excludes the last case.

## Upper bound for every ordinary code

### A positive semidefinite and occupancy dual after fixing one letter

Fix a coordinate and a specified C or G. Suppose 25 words have that
letter there. Keep exactly $m=25$ and delete that coordinate. Each
remaining word has length 18, weight eight and minimum pairwise
distance at least 14. All sums below count ordered pairs including
the diagonal.

In the constant-GC association scheme let $r$ positions change from
GC to AT, and hence $r$ from AT to GC. Let $u=8-r$ and $v=10-r$.
Write $j,t$ for disagreements among the common GC and common AT
positions respectively. The distance is $h=2r+j+t$. Use three
kernels with the following integer coefficients.

| Kernel | Value | Coefficient |
| --- | ---: | ---: |
| Exact GC letter occupancy | $u-j$ | 36 |
| AT letter sign | $v-2t$ | 18 |
| GC membership contrast | $uv-r^2$ | 1 |

The second kernel is the Gram matrix of vectors having entries
$+1$ at A, $-1$ at T and zero elsewhere. For the third, take
the features $g_p-g_q$ for all $p<q$, with $g$ the GC indicator.
A pair of positions joining common GC and common AT contributes
one, and two opposite class changes contribute minus one. All
other products vanish. Both kernels are positive semidefinite
and their totals are nonnegative.

The first total is the sum of squared occupancies in the 36
coordinate and GC letter bins. For $H$ hits in $B$ bins, write
$H=qB+e$ with $0\le e<B$. Each integer occupancy $z$ satisfies
$(z-q)(z-q-1)\ge0$. Summing gives the lower bound
$(B-e)q^2+e(q+1)^2$. Here $H=200$ and $B=36$, so the weighted
total is at least $36(16\cdot25+20\cdot36)=40320$.

The combined score is $36(18-h)-100$ since $uv-r^2=18v-100$.
The verifier checks all 112 permitted off-diagonal types, ranging
over $0\le r\le8$, $0\le j\le u$, $0\le t\le v$ and $h\ge14$.
The diagonal is 548 and the largest off-diagonal is 44. Hence the
same total is at most $25\cdot548+25\cdot24\cdot44=40100$.
The contradiction has gap 220.

### Returning to length 19

Every coordinate and specified GC letter now has occupancy at most
24. The 38 bins have total capacity 912. Each word uses nine, so
there can be at most $\lfloor912/9\rfloor=101$ words.

The verifier also checks the equivalent full-length dual at size
102. Let $P$ count common exact GC letters. For the 38-dimensional
GC letter incidence vectors $z$, the centered vectors
$38z-9\mathbf1$ have inner product $38(38P-81)$. Thus $38P-81$
is positive semidefinite. Add the occupancy kernel $P$ to get
$39P-81$. The sum is at least $32\cdot24^2+6\cdot25^2=22182$
from 918 hits. Since each occupancy is at most 24, the sum of
$P$ is at most $24\cdot918$. This bounds the combined sum above
by $39\cdot24\cdot918-81\cdot102^2=16524$, a contradiction.

## Comparison and scope

I compared the nine eligible distances at length 19 and weight nine.
For each I used the largest of the first table, the doubled published
RC values and the doubled matching open RC claims. A valid RC set
can be doubled by adjoining its reverse complements because that
operation preserves distance and GC count and the RC condition
separates the two halves. I kept published maxima over other weights
as conservative thresholds.

| Distance | First table | Twice ASP | Twice survey GC,RC | Twice open RC | Trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 94,595,072 | 47,295,520 | 47,295,520 | 189,505,536 (#630) | output limit |
| 5 | 22,404,096 | 2,955,592 | 1,477,544 | 19,397,632 (#619) | output limit |
| 6 | 5,922,048 | 1,477,544 | 1,477,544 | 4,708,832 (#640) | output limit |
| 7 | 370,128 | 184,504 | 184,504 | 300,650 (#674) | output limit |
| 8 | 92,378 | 23,084 | 23,084 | 72,644 (#609) | output limit |
| 9 | 7,038 | 7,356 | 7,356 | 12,932 (#712) | 12,320 |
| 11 | 615 | 570 | 570 | none | 582 |
| 13 | 83 | 78 | 78 | none | 72 |
| 14 | 38 | 36 | 36 | none | 60 |

The [problem specification](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
asks for an explicit list. Even 92,378 strings need 1,755,182 bytes
of letters alone. That excludes distances four through eight under
the 950,000-byte output budget.

At distance nine I used the 14 generators of #712. For each sum
$(x,y)$ use $(y\oplus1022,x)$ on the first 18 coordinates and
append A. Also complement every first-plane bit on those 18
coordinates and append T. Keep weight nine. At eleven I used the
512-word parent of #746 with high mask shifted by 1022 and final A,
and a second copy with the additional XOR shift $(990,102596)$
and final T, again keeping weight nine. At thirteen I appended A
to the two translated seed families of #751. I checked all pairs
for those trials separately. Fourteen gave the largest percentage
gain found. The comparison does not rule out better constructions
outside the search.

### Sources and overlap

The [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
incorporates [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
The entry 38 carries superscript v for variable neighborhood search.
For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with King's second table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties and 33 increases, with no omissions or decreases.
At length 19 the increases are confined to distances five through eight.

[Table XI of The Art of DNA Strings by Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10)
classifies bounds and has no numerical ordinary GC entries. The
survey column doubles the GC,RC entries from [Table XII](https://arxiv.org/pdf/1607.00266#page=12)
and [Table XIII](https://arxiv.org/pdf/1607.00266#page=13) as printed.
This preserves the difference from ASP at distance five.

I verified the sizes, lengths, alphabets, GC weights, distinctness
and pairwise distances of all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json),
including mates for the 22 RC entries. The lengths range from seven
through sixteen.

On December 14, 2026 I checked the changed paths of the 670
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #755 and checked #756 separately. I inspected all 80
matching READMEs, comprising mrcoven94-1 through mrcoven94-71 and
#60, #98, #302, #371, #396, #443, #455, #480 and #552. None
claimed any of these nine ordinary cells.

## Credits

The comparison and verifier build on
[#753 (mrcoven94-69), ordinary GC at (19,12,9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/753)
and [#747 (mrcoven94-65)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/747).
The shortening argument uses the occupancy approach of #579 and
the association-scheme kernels of #741 and #734. The binary
triple representation also appears in #746. Related submissions
include #758 (mrcoven94-72), #756 (mrcoven94-71), #754 (mrcoven94-70),
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
#734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52), #728 (mrcoven94-51),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45),
#718 (mrcoven94-44),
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
#579 (mrcoven94-4), #567 (mrcoven94-3), #475 (mrcoven94-2),
#421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).

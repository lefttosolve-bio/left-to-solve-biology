# 126 ordinary constant-GC words at (15, 10, 7)

$$
\boxed{126\le A_4^{\mathrm{GC}}(15,10,7)\le357}
$$

This claims one cell in the first table. Each word has length 15,
exactly seven letters from C and G, and Hamming distance at least
ten from every other word. There is no reverse-complement condition.
The exact maximum remains open.

The construction adds two words to the published ordinary bound
of 124 (**1.61%**). It exceeds the doubled RC benchmark of 74 by
52 words (70.27%). The size 126 appeared as a trial for this cell
in #750 and #770. Here a cyclic construction gives the explicit list.
The verifier also proves that 126 is best for this parent under all
coordinatewise alphabet permutations and that deleting up to seven
members cannot enable a larger code. The upper bound of 357 applies
to every code at these parameters.

## Reproduction

Run `python -I run.py > result.txt` in Python 3.12. The first line
contains all 126 literal strings, the parameters, the pair histogram,
the two checks on the construction and the integer upper certificate
totals. The final line matches `claim.json`.

```python
import json

with open("result.txt") as stream:
    data, claim = map(json.loads, stream)
assert (data["table"], data["n"], data["d"], data["w"]) == ("GC", 15, 10, 7)
assert len(set(data["words"])) == data["size"] == 126
assert sum(data["unordered_distances"]) == 7875
assert claim == {"interval": ["126", "357"]}
```

With only `run.py` mounted read-only in `lts-biology-run:ba0c7bb96b07`,
the offline one-CPU command took 9.225 seconds including startup and
printed 2,828 bytes. An instrumented repeat on Python 3.12.16 took
8.123 seconds and measured 14,976 KiB peak process RSS using
`resource.getrusage`. The outputs were identical. Both `-O` and
`-OO` exited with status 1 and empty stdout. The verifier uses only
standard-library integer arithmetic and has no input dependencies.

## Choice of cell

The comparison uses the largest benchmark $B$ in each row.
Adjoining the reverse complement of each RC representative gives
twice as many ordinary words. The map preserves distance and GC
weight, and the RC condition covers all cross pairs including each
word against its own mate. The last column gives the first integer
size strictly exceeding the ratio $126/124$ at that benchmark.

| Distance | Ordinary GK | Twice ASP | Twice open RC | Twice owhs RC | $B$ | Trial | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 6,589,440 | 3,292,480 | 6,589,440 (#705) | none | 6,589,440 | 6,589,440 | 6,695,722 |
| 4 | 1,647,360 | 823,642 | 1,414,144 (#727) | none | 1,647,360 | 1,647,360 | 1,673,931 |
| 5 | 103,680 | 51,340 | 111,968 (#702) | none | 111,968 | 103,680 | 113,774 |
| 7 | 6,960 | 3,200 | none | none | 6,960 | 6,960 | 7,073 |
| 8 | 1,920 | 820 | 1,024 (#738) | 790 | 1,920 | 1,920 | 1,951 |
| 10 | 124 | 74 | none | none | 124 | **126** | 127 |

The [Gaborit–King tables of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
mark 124 with x, crediting [Smith, Aboluion, Montemanni and Perkins
(SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005). For
[Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription against the
second King table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
Of the six rows above, the only change is from 347 to 410 at eight.

I checked all 39 entries and 36,696 listed words in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, alphabet, length, GC count, uniqueness within entries and
pairwise distances, including the mates for RC entries. The sole
length-15 entry is RC at eight with 395 representatives. On December
14, 2026 I checked changed paths across 688
[open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #774 and inspected the 94 matching submission READMEs.
No PR claimed any of the six ordinary cells in the comparison.

For three and four I used binary checksums on the GC and low bits.
There are 6,435 masks and respectively 1,024 and 256 low-bit choices
per mask. At three, index coordinates by nonzero four-bit vectors
$x$. Use columns $x$ and $16\oplus x\oplus\alpha x$ respectively,
with multiplication modulo $X^4+X+1$ and $\alpha=X$, targeting zero.
At four use the nonzero pairs $(x,y)$ over the field of four elements.
For $h=(1,x,y,x^2+xy+u y^2)$ use columns $uh$ and $h$, targeting
$(u,0,0,0)$, with $u^2=u+1$. I checked every nonzero error with
even GC-change count and support below the intended distance.

At five I screened 798 additive cyclic parents of binary dimension
18. At seven, eight and ten I screened respectively 18, six and six
quaternary cyclic generator polynomials of dimensions seven, six and
four. I tried the projections with constant total parity and all
translation classes. The 6,960 and 1,920 examples also resisted
single additions in a scan by low-bit cosets. The table ranks the
trials tested. Only the distance-ten interval is claimed here.

## Cyclic construction

Use digits $0,1,2,3$ for $0,1,u,u+1$ respectively. Addition is XOR.
Form four length-15 rows by placing the following generator at
offsets zero through three and filling the other positions with zero.
Use all 256 quaternary linear combinations. The second sequence
selects a GC test separately at each position.

```text
generator   310131332011
selection   200211222100000
```

For a digit with binary bits $(a,b)$, form the triple
$(a,b,a\oplus b)$. A selector $k$ picks entry $k$ as the high bit
and entry $(k+1)\bmod 3$ as the low bit, indexed from zero. Toggle
the high bit at position six, also indexed from zero. Decode the
result as a digit in ATCG order. These are alphabet permutations,
so the Hamming distances are preserved.

The program spans the four rows and their multiples by $u$ over
the binary field. It verifies cyclic shift closure and minimum
nonzero symbol weight ten. The GC weights $1,3,5,7,9,11,13,15$
occur $1,9,32,126,61,25,2,0$ times. Keep the weight-seven words.

For the lower endpoint the verifier checks length, alphabet, weight
and uniqueness on the strings and compares all 7,875 unordered
pairs letter by letter. The first two strings in the sorted list
are `AAACTATCGGTGACC` and `AAAGCAGGTTCTAGG`.

| Hamming distance | 10 | 11 | 12 | 13 | 14 | 15 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Unordered pairs | 3,108 | 2,671 | 495 | 0 | 1,412 | 189 |

## Maximum over alphabet permutations of this parent

Every choice of two digits as GC is one of the three binary tests
or its complement. Write a test as $c_i\cdot m+e_i$ on the eight
message bits $m$. Let $s$ be the XOR of the 15 selected columns.

If $s\ne0$, exactly 128 messages have odd GC weight. On this affine
hyperplane each test is constant or takes each value 64 times.
The sum of the 128 weights is a multiple of 64. If at least 127
weights were seven, the remaining one would therefore also have to
be seven. But the verifier checks that the 45 available columns are
distinct and nonzero, and no three from different positions sum to
zero. At most one selected column can equal $s$. If none does, the
average is $15/2$. If one does, the remaining 14 restrict to distinct
nonconstant linear parts on the hyperplane, since a collision would
mean two columns sum to $s$. Their signed characters are orthogonal,
so their sum has positive variance. Neither case permits constant
weight seven.

If $s=0$, the verifier matches XORs from the first seven and last
eight positions. This yields 56,118 selections. Cyclic closure allows
one lexicographically least rotation per orbit, leaving 3,750.
For each selection let $L$ be the binary map from messages to the
15 unshifted test bits. Elimination tracks column subsets, giving
a basis of $H=\ker L^T$. Each new dependence includes its new
column, so it doubles the list of relations.

For an offset $e$, character orthogonality gives the exact count

$$
\#\{m:|Lm+e|=7\}
=\frac{256}{2^{15}}\sum_{z\in H}(-1)^{z\cdot e}
 [X^7](1-X)^{|z|}(1+X)^{15-|z|}.
$$

Indeed the coefficient sums the character over weight-seven masks,
and summation over messages kills every character outside $H$.
A Walsh transform in the relation basis evaluates all sign choices
induced by offsets. Its largest entry over the scan is 16,128.
Dividing by 128 gives 126, attained above.

## No improvement by deleting up to seven members

For each of the $\binom{15}{7}2^{15}=210,862,080$ words in the
layer, count its conflicts, meaning members of the constructed
code at distance below ten. Each member conflicts only with itself.
The counts for words outside the code are as follows.

| Conflicts | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Outsiders | 0 | 0 | 0 | 1 | 4 | 45 | 362 | 2,287 |

The verifier handles seven prefix and eight suffix symbols separately.
Within each suffix GC weight, each suffix has one bit. For each
member, a mask $B_k$ marks suffixes within $k$ mismatches so far.
Initially all nonnegative budgets pass. For the next position with
agreement mask $E$, update $B_k$ to
$(B_k\cap E)\cup B_{k-1}$ in descending order, with $B_{-1}$
empty. For a prefix at distance $h$, the hit mask is $B_{9-h}$.

Three bit planes count hits modulo eight. The first carry past
seven clears that suffix's live bit permanently. Processing stops
early only if all live bits are clear. For each survivor the program
recounts conflicts individually and stores the actual set of
conflicting indices for each outsider, retaining repetitions.

Among the 2,699 outsiders with fewer than eight conflicts, 73 pairs,
two triples and zero quadruples have union of conflict sets of size
at most seven. The verifier enumerates subsets in descending index
order, pruning a branch when the union already exceeds seven.
Thus removing fewer than three members admits no outsider.
Removing three through seven admits at most three. In either case
the code cannot grow. This is a property of this particular list.

## Integer upper certificate

Suppose $m=358$ words exist. Any larger code would contain such a
subset. In an ordered pair, let $r$ positions change from GC to
AT. The same number change from AT to GC. Write $u=7-r$ and
$v=8-r$ for the common GC and AT counts, and $j,t$ for the
respective numbers of letter mismatches there. The verifier scores
the diagonal and every one of the 120 relations satisfying

$$
0\le r\le7,\quad 0\le j\le u,\quad 0\le t\le v,
\qquad 2r+j+t\ge10.
$$

The score $F$ is a positive integer combination of 16
positive-semidefinite association-scheme kernels and three
occupancy kernels. The exact multipliers are in `WEIGHTS`.
All score totals below include the diagonal and both pair orders.

### Positive-semidefinite terms

For a three-entry key $(a,b,\ell)$ put
$K_a(u,j)=[X^a](1-X)^j(1+X)^{u-j}$. Use falling factorials
$(x)_i$, zero when $i>x$. For $u<a$ or $v<b$ the term vanishes.
Otherwise its value is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (r)_i^2 (u-a)_{\ell-i}(v-b)_{\ell-i}.
$$

Choose disjoint sets of $a$ GC and $b$ AT positions. A word's
feature is zero if a class fails, and otherwise starts with the
product of $(-1)^{\text{low bit}}$ at the chosen positions.
Multiply by $g_p-g_q$ for each of an ordered list of $\ell$
ordered pairs of fresh, distinct endpoints, where $g$ is the
GC indicator vector.

Sum the products of two words' features over every choice.
The selected sets give the two $K$ factors. Each endpoint pair
contributes $+1$ when it joins common GC to common AT, or $-1$
when it joins opposite types of change. All other pairs give zero.
Selecting $i$ negative slots and assigning unused endpoints gives
the falling factorials. The two orientations per pair supply an
extra factor $2^\ell$. Hence the displayed kernel is a Gram matrix
divided by $2^\ell$. Its sum over the code is nonnegative.

### Integer occupancies

Each four-entry key $(a,b,0,0)$ specifies exact letters on three
positions, $a$ GC and $b$ AT. Two words share
$\binom{u-j}{a}\binom{v-t}{b}$ such patterns. Summing this value
over word pairs gives the sum of squared pattern occupancies.
The pattern count $P$ and total number of hits $H$ are

$$
P=8\binom{15}{a}\binom{15-a}{b},\qquad
H=m\binom7a\binom8b.
$$

Write $H=kP+e$ with $0\le e<P$. Transferring one hit between
occupancies differing by at least two, from larger to smaller,
reduces the sum of squares. The minimum is therefore
$(P-e)k^2+e(k+1)^2$.

### Contradiction

Adding the three weighted occupancy minima gives a lower bound
$L$ for the total score. Let $B$ be the largest allowed
off-diagonal score. The program obtains these integers.

| Quantity | Value |
| --- | ---: |
| $F(0,0,0)$ | 9,999,991,684 |
| $B$ | 32,693,987 |
| $L$ | 7,759,394,872,824 |
| $U=mF(0,0,0)+m(m-1)B$ | 7,758,484,725,394 |
| $L-U$ | 910,147,430 |

The total cannot be at least $L$ and at most $U$. Thus 358 words
are impossible. Numerical optimization was used to find the
multipliers only. A separate audit of the emitted strings using
ACGT order reproduced the distance histogram. Polynomial
multiplication for the sign factors and recursion on the first
endpoint pair independently reproduced the integer gap.

## Credits

#770 (mrcoven94-82, ordinary $A_4^{\mathrm{GC}}(15,9,7)$) and
#750 (mrcoven94-67) supplied the earlier length-15 comparisons,
the 126-word trial, and the basis for the upper certificate and
neighborhood checks. #768 (mrcoven94-81) motivated the cyclic
projection search. The published sources and the owhs comparison
are linked above. Related submissions in this series include the
following.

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

# 183,040 ordinary constant-GC words at (18, 7, 9)

$$
\boxed{183040 \le A_4^{\mathrm{GC}}(18,7,9) \le 1445035}
$$

This is a single entry in the first table. Each word has exactly nine
C or G letters and the minimum Hamming distance is seven. There is no
reverse-complement condition. The construction is maximal under
insertion of one word. The exact maximum remains open.

| Comparison | Ordinary benchmark | Words added | Gain |
| --- | ---: | ---: | ---: |
| Gaborit–King (2010), first table, credited to SAMP | 97,520 | 85,520 | 87.69% |
| Twice Aboluion–Smith–Perkins (2012) | 87,264 | 95,776 | 109.75% |
| Twice The Art of DNA Strings, Table XII | 87,264 | 95,776 | 109.75% |
| Twice [#672](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/672) | 114,276 | 68,764 | 60.17% |

The main change from #672 is to keep two layers of a length-16
projection. A prefix of weight seven can end in any of CC, CG, GC,
GG. A prefix of weight nine can end in any of AA, AT, TA, TT. Each
layer can therefore encode the same four labels, and endings from
different layers always disagree twice.

## Reproduction

Run `python -I run.py > result.txt` under Python 3.12. The verifier
uses standard-library integer arithmetic with no external input,
solver or search. The first JSON line includes the parameters, every
letter of every word, the unordered pair histogram indexed by distance,
the prefix coverage count and the dual totals. The last line matches
`claim.json`.

```json
{"interval": ["183040", "1445035"]}
```

Each of the 18 compressed columns contains one ASCII letter per
word, in the same order. This decoder needs only stdout.

```python
import base64
import json
import zlib

with open("result.txt") as f:
    result, claim = map(json.loads, f)
cols = [zlib.decompress(base64.b64decode(c, validate=True))
        for c in result["words"]]
assert len(cols) == 18 and all(len(c) == 183040 for c in cols)
for row in zip(*cols, strict=True):
    print(bytes(row).decode("ascii"))
```

The prescribed one-CPU offline Docker run in
`lts-biology-run:ba0c7bb96b07`, mounting only `run.py` read-only,
took 12.712 seconds including startup and printed 25,630 bytes.
A repeat under the same limits with Python 3.12.16 measured 41,804
KiB peak process RSS via `resource.getrusage` and gave identical
output. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction

Start from the [MacWilliams, Odlyzko, Sloane and Ward code in Grassl's
tables](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=9),
also used in #598 and #672. The nine rows in `ROWS` are its generator
matrix. The digits 0, 1, 2, 3 denote $0,1,u,u+1$ with $u^2=u+1$.
Addition is XOR. Generate the binary span of the rows and their
multiples by $u$.

Set aside columns 0 and 15, numbering from zero. Call their digits
$a,b$ respectively. Multiply each remaining column by the corresponding
digit in `012213211232112022`, where the zeros mark the omitted
columns. Write the scaled prefix in two binary planes $(g,t)$ with
digit $2g_i+t_i$ at position $i$, least significant bit first. Replace
$g$ by $g\oplus1$, toggling the first class bit, then read the digits
in zero-based ATCG order. Let $k$ be the weight of the resulting mask.

| $k$ | $a=0$ | $a=1$ | $a=2$ | $a=3$ | Words |
| ---: | --- | --- | --- | --- | ---: |
| 7 | CC | CG | GC | GG | 91,520 |
| 9 | AA | AT | TA | TT | 91,520 |

Discard all other weights and append the indicated pair. The digit
$b$ is discarded. The verifier checks all 262,143 nonzero message
differences for parent weight at least eight, including the two
reserved digits. Thus the prefix already separates distinct messages
by at least six. When it separates them by exactly six, both omitted
digits differ. Different values of $a$ force different endings, even
across layers. This gives distance at least seven.

### Finding the two layers

I searched for dual words of weight 16 in the Hermitian self-dual
parent. Conjugating such a word gives a scaling whose 16 retained
digits sum to zero. This forces even GC parity. A single class flip
then allows both odd layers. Among the choices I used one with
a small projected space, which also makes the coverage test cheap.
The verifier directly checks the parity and sizes.

In fact this reaches the largest possible count for this parent
when any two columns are removed, all other columns are independently
relabeled and at most one two-letter ending is used per prefix.
The following argument only concerns that family.

Every partition into two pairs is an affine binary function of
the two bits of a digit. Let $H$ be the image of the linear parts
on the 16 positions, $s$ the offset and $U=H^\perp$. A binary
check gives a field dual word of the same weight by incorporating
the column scales. Indeed the high bit of its dot product vanishes
on every parent word and on every multiple by $u$, so the dot
product vanishes. The conjugated generator rows are orthogonal
to the original rows, as can be checked by field multiplication.
The dual thus has minimum weight eight. Binary Griesmer gives
$\dim U\le5$ since $8+4+2+1+1+1>16$.

By character orthogonality the number of eligible prefixes is

$$
4\sum_{v\in U}(-1)^{s\cdot v}K(|v|),\qquad
K(j)=\sum_{i=7}^9 [z^i](1-z)^j(1+z)^{16-j}.
$$

The factor is $4^9/2^{16}$. Here $K(0)=35750$, $K(16)=-10010$,
$K(8)=70$. If the all-ones check is present, every other nonzero
check has weight eight by complementation. In the odd translate
only weights seven and nine contribute, and their combined
coefficient at eight vanishes. This gives $8(11440+11440)=183040$.
For the even translate the count is at most $4(25740+30\cdot70)$.
Without all ones the absolute coefficients at weights 8 through 15
are at most 286, giving at most $4(35750+31\cdot286)$.

## Checking all pairs

The verifier sorts the packed parent words and checks strict increase
of the untranslated prefixes that survive. The translation is
invertible. It checks each final word's length, alphabet and GC count
and round-trips the compressed columns.

There are 2,048 parent class masks, each with 128 lifts. Exactly
1,430 masks survive translation and filtering. For each class
difference $r$ the verifier counts every ordered pair of surviving
masks with XOR $r$, keeping separate counts for equal and unequal
weights. For each parent difference $(r,s,a,b)$ and each such mask
pair there are exactly 128 ordered word pairs. XOR by the difference
sends each first lift to a unique second lift. The prefix distance
is the population count of $r\lor s$. The suffix distance is the
population count of the two-bit label difference $a$ for equal
weights, and two for unequal weights. The program checks both
distances whenever the corresponding pairs occur, removes exactly
183,040 diagonal pairs and checks divisibility by two.

| Distance | Unordered pairs | Distance | Unordered pairs |
| ---: | ---: | ---: | ---: |
| 7 | 40,514,560 | 13 | 3,342,213,120 |
| 8 | 68,069,120 | 14 | 3,565,286,400 |
| 9 | 342,865,920 | 15 | 2,502,865,920 |
| 10 | 469,655,040 | 16 | 2,003,980,160 |
| 11 | 1,671,608,320 | 17 | 475,637,760 |
| 12 | 2,124,416,000 | 18 | 144,616,960 |

### Why no further word fits

The low masks with untranslated class mask zero form a binary kernel
of size 128. At each retained mask the entire low fiber is a translate
of that kernel. The verifier partitions all 65,536 low masks into
512 cosets, then enumerates all pairs of error masks supported
together on at most four of the 16 positions. For each retained
mask it adds these errors to the first low lift and marks every
resulting class mask and low coset. The same error can be applied
to every kernel translate, so a mark covers the whole coset.

All 2,342,912,000 possible prefixes of GC weight seven, eight or nine
are covered. Any weight-nine word of length 18 must have such a
prefix. Some selected word is therefore within distance four on
the prefix and at most two on the ending. No single insertion is
possible. This does not exclude exchanges or other constructions.

A separate C++ audit read the decoded ASCII list alone. It checked
uniqueness, lengths, letters and weights, then directly compared all
16,751,729,280 unordered pairs using two bit planes with the opposite
bit order and A and G as low-bit ones. Every histogram entry agreed.

## Upper bound for every ordinary code

Suppose there are at least $m=1445036$ words. Keep any $m$ of them.
The following uses the symmetrized integer multipliers from
[the verifier in #672](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/9ac3a6c73dc288e2e4402a4ca914261ecf3abb5d/evidence/dna-codes-constant-gc-content/mrcoven94-26/run.py).
The proof applies directly to arbitrary ordinary words. In particular
the excluded size is tested before any rounding or division for RC.

Count ordered pairs including the diagonal. In this section $r$
counts GC-to-AT changes. The same number change from AT to GC.
There are $u=9-r$ common GC positions and $u$ common AT positions.
If $j,t$ count disagreements within those respective sets, the
distance is $2r+j+t$.

### Positive semidefinite kernels

For a triple $(a,b,\ell)$ let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$
and write $(x)_i$ for a falling factorial. The kernel is zero when
$\max(a,b)>u$, and otherwise equals

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC positions and $b$ AT positions.
The feature is zero on words with a wrong class there. Otherwise
take the product of $(-1)^{t_i}$ for the low bits at those positions.
On the unused coordinates choose a list of $\ell$ mutually disjoint
ordered pairs $(p,q)$ and include a factor $g_p-g_q$ for each.

Sum the products of matching features on two words. Choosing the sign
sets gives the two coefficient factors. A coordinate pair contributes
positively when it links a common GC to a common AT and negatively
when it links changes of opposite directions. Choose the $i$ negative
pairs and assign the endpoints without replacement. Either orientation
has the same product. Dividing the Gram matrix by $2^\ell$ gives the
displayed kernel, so its total is nonnegative.

### Integer occupancies

For $(a,b,p,q)$ a bin specifies exact letters at $a$ GC and $b$ AT
positions, and classes alone at an additional $p$ GC and $q$ AT
positions, all disjoint. The number of shared bins is zero for
$\max(a,b)>u$ and otherwise is

$$
\binom{u-j}a\binom{u-t}b\binom{u-a}p\binom{u-b}q.
$$

There are $B$ bins and $H$ hits over all words, where

$$
B=2^{a+b}\binom{18}a\binom{18-a}b\binom{18-a-b}p\binom{18-a-b-p}q,
\qquad H=m\binom9a\binom9b\binom{9-a}p\binom{9-b}q.
$$

The sum of the shared-bin kernel equals the sum of squared
occupancies. Write $H=kB+e$ with $0\le e<B$. Summing
$(z-k)(z-k-1)\ge0$ over integer occupancies $z$ gives the lower
bound $(B-e)k^2+e(k+1)^2$.

### Exact contradiction

Each row of `DUAL` is indexed by $(a,b)$ and starts at $\ell=0$.
The verifier takes all 144 positive PSD weights and the three
occupancy weights in `CELLS`. Each term is added both as written
and with $j,t$ interchanged. Exchanging the classes preserves
both proofs since each class has size nine.

Let $P$ be the score, $P_0$ its diagonal, $B_*$ the maximum over
the 335 triples of distance at least seven and $L$ the sum of
the weighted occupancy floors in both orientations. The score
total is at least $L$ and at most $m(P_0+(m-1)B_*)$.

```text
P0                    1985976428094473004785576295255095811385344000
B*                    945526400708328795418460908038144000
L - m(P0 + (m-1)B*)   341061057709974094306480041410251352801280000
```

The positive difference excludes $m$. A separate calculation used
polynomial multiplication for the sign coefficients, recursion on
the first coordinate pair for the contrast and the equivalent
occupancy floor $(2k+1)H-k(k+1)B$. It reproduced the totals.

## Choice of distance and sources

I compared only ordinary length-18, weight-nine cells at distances
five through nine. An RC code can be doubled by adjoining all its
reverse complements. The self-comparisons ensure disjointness, the
cross comparisons give the required separation and reversal with
complementation preserves distance and GC count. I used the larger
benchmarks even where authors allowed a choice of weight. The last
column is the smallest size beating the selected percentage against
the largest comparison in each row, $\lfloor183040B/114276\rfloor+1$.

| Distance | First GK | Twice ASP | Twice survey | Twice open RC | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 5,601,024 | 1,399,248 | 1,399,248 | 4,292,096 (#646) | 8,971,363 |
| 6 | 1,400,704 | 1,399,248 | 1,477,544 | 1,562,880 (#675) | 2,503,322 |
| 7 | 97,520 | 87,264 | 87,264 | 114,276 (#672) | 183,041 |
| 8 | 87,516 | 21,816 | 87,264 | 51,480 (#598) | 140,178 |
| 9 | 5,508 | 5,382 | 5,382 | 6,400 (#704) | 10,252 |

The [first Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html)
credits [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005)
at distances seven and nine. For [Aboluion–Smith–Perkins (ASP, 2012),
Table 8](https://doi.org/10.1016/j.disc.2011.11.021) I used
[Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
with the second King table. It lists increases for all five entries.
In [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10),
Table XI classifies types of bounds. Table XII gives GC with RC
through distance nine. I kept the printed 738,772 and 43,632 at
six and eight respectively. Table XIII starts at ten.

I checked all 39 entries of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for count, distinctness, alphabet, length and GC weight. Their 36,696
words have lengths seven through sixteen. On December 14, 2026
I checked the changed paths of 688 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #774 and inspected all 94 matching submission summaries.
None claimed one of these five ordinary cells.

### Limits of the comparison

Distance seven gave the largest improvement I could certify. Here
is a screen following #765 for the other four distances. It covers
one quaternary linear parent with the required minimum distance,
arbitrary independent letter permutations, and restriction to weight
nine. It makes no optimality claim over other nonlinear methods.

| Distance | Maximum field dimension $k$ | Ceiling for this family |
| ---: | ---: | ---: |
| 5 | 12 | 8,388,608 |
| 6 | 11 | 2,123,264 |
| 8 | 9 | 132,704 |
| 9 | 7 | 8,192 |

The dimension limits use the length-18 Grassl entries at
[13](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=13),
[12](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=12),
[10](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=10)
and [8](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=8).
Smaller parents meet the ceilings by size. As in the projection
argument above, let $U$ be the binary check space of the GC image
and $r=\dim U$. Without all ones in $U$ at most half the parent
has odd weight. Otherwise the low-only binary kernel has dimension
$2k-18+r$.

At five, binary radius-two balls bound this kernel's dimension by
ten. At six, puncturing once and using the same argument gives
nine. At eight the dimension is at most six. Indeed a binary
$[18,7,8]$ would meet Griesmer, so a minimum word has weight eight.
Deleting its support leaves dimension six and distance at least
four by comparing each lift with its sum with that word. Puncturing
again would give 64 disjoint radius-one balls of size ten in 512
points. At nine binary Griesmer gives dimension at most three.
Thus $r\le4,5,6,7$ respectively.

Character orthogonality gives the size as $4^k/2^{18}$ times the
signed sum over $U$ of $[z^9](1-z)^j(1+z)^{18-j}$ at $j=|v|$,
with signs $(-1)^{s\cdot v}$. Complementary checks contribute
equally for an odd translation. The coefficients for weights zero
through nine are
`48620, 0, -2860, 0, 572, 0, -220, 0, 140, 0`.
Weight-two checks form disjoint complete graphs by addition. In a
component of size $b$, the offset splits the vertices into two
parts, so the signed contribution divided by 2860 is at most
$2\lfloor b^2/4\rfloor-\binom b2\le b-1$. The sum of these ranks
is at most $r-1$ since a forest basis of at most seven edges cannot
cover all 18 coordinates. Counting complements, the signed sum is
therefore at most
$97240+5720(r-1)+572(2^r-2r)$.
This suffices at five and six.

At eight and nine a weight-two field check would allow shortening
on its two dependent positions at a cost of at most one dimension.
This contradicts Grassl at length 16 and dimension
[eight](https://www.codetables.de/BKLC/BKLC.php?q=4&n=16&k=8)
or [six](https://www.codetables.de/BKLC/BKLC.php?q=4&n=16&k=6).
At eight this leaves $97240+62\cdot572=132704$.
At nine two distinct weight-four checks cannot meet. On a union
of size $b\le7$ their two field equations allow shortening to
dimension at least $9-b$ at length $18-b$, whereas quaternary
Griesmer requires at least $9+3+(7-b)=19-b$. Hence there are
at most four weight-four checks. The resulting ceiling with fixed
parity is $(97240+8\cdot572+118\cdot220)/16=7986$.

## Credits

The parent and two-position approach build on #598 and #672.
The dual coefficients are from #672. The checks of projection sizes,
integer kernels and output formats draw on #765, #762, #760 and
#768. The odd two-layer construction, exact distance accounting and
coverage test here concern only the ordinary distance-seven entry.

The matching submissions include the following prior work, plus
#60, #98, #302, #371, #396, #455 and #480.

#776 (mrcoven94-86), #774 (mrcoven94-85), #773 (mrcoven94-84), #772 (mrcoven94-83),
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

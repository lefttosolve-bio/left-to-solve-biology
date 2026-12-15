# 9,792 ordinary constant-GC words at (14, 6, 7)

$$
\boxed{9{,}792\le A_4^{\mathrm{GC}}(14,6,7)\le47{,}189}
$$

This submission claims one cell in the first table. The code has length
14, GC weight seven and minimum Hamming distance six. There is no
reverse-complement constraint. The exact maximum remains open.

The lower bound improves on the 7,424 ordinary entry by **2,368 words
(31.90%)**. The strongest comparison comes from doubling the 4,096
representatives in [#732](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/732).
The gain over those 8,192 words is **1,600 (19.53%)**.

[#754](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/754)
reported 9,792 as a screening result while claiming a different cell.
Here the shortened code is given explicitly. The verifier proves that
no deletion of at most eight words permits a net increase. A separate
integer dual gives 47,192, and an additional counting inequality on
words with identical GC positions lowers that ceiling by three.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The program takes
no input. It uses standard-library integer arithmetic and refuses to run
with assertions disabled. The first JSON line contains the sorted literal
strings in `words`, the distance histogram indexed from zero, local
exchange statistics and the two upper certificates. The last line is
identical to `claim.json`.

```python
import json

with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 14, 6, 7)
assert len(record["words"]) == record["size"] == 9792
assert sum(record["unordered_pairs"]) == 47936736
assert claim == {"interval": ["9792", "47189"]}
```

The one-CPU, offline, read-only Docker command with only `run.py`
mounted in `lts-biology-run:ba0c7bb96b07` took 7.247 seconds including
startup and emitted 167,303 bytes. An instrumented repeat on Python
3.12.16 took 6.113 seconds, produced identical bytes and measured
61,884 KiB peak process RSS with `resource.getrusage`. Both `-O`
and `-OO` exited 1 with empty stdout.

An independent C++ check encoded the printed strings in ACGT order and
compared every pair, reproducing the histogram. A second calculation
of both duals used polynomial multiplication, recursion on the first
pair of endpoints and odd increments of squared occupancies. It matched
both gaps below.

## Comparison across the seven ordinary cells

For an RC code, adjoining all reverse complements doubles its size.
The RC condition separates the two halves, including each word from
its own mate. Reverse complementation preserves weight and distance.
I used the largest comparison in each row. The last column gives the
smallest integer size strictly exceeding that comparison times
$9792/8192$. Only the distance-six interval is claimed. The ranking
covers the searches described below. It does not establish a global
optimum across constructions.

| Distance | Ordinary GK | Twice ASP | Twice owhs RC | Twice open RC | Trial | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1,537,536 | 1,537,536 | none | 1,736,128 (#715) | 1,757,184 | 2,075,216 |
| 4 | 439,296 | 384,384 | none | none | 439,296 | 525,097 |
| 5 | 28,032 | 23,756 | none | 54,912 (#713) | 54,912 | 65,638 |
| 6 | 7,424 | 7,424 | none | 8,192 (#732) | 9,792 | 9,793 |
| 7 | 1,856 | 1,592 | none | none | 1,856 | 2,219 |
| 8 | 512 | 416 | none | 640 (#721) | 640 | 766 |
| 9 | 112 | 98 | 104 | none | 130 | 134 |

The [Gaborit–King tables, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
credit the ordinary distance-six result to [Smith, Aboluion, Montemanni
and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with the GK RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
I retained the doubled benchmarks even where ASP allows a choice of
weight. The seven RC values agree with Table XII of [Limbachiya, Rao
and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10).

I checked all 39 entries and 36,696 listed strings in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, length, alphabet, GC count, uniqueness and distance. I included
the mates for all 22 RC entries. Only the 52 representatives at nine
occur in the seven rows above. On December 14, 2026 I checked changed
paths for all 690 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #777 and reviewed the 96 matching submission READMEs. None
claimed one of these ordinary cells. The four in-range RC claims are
shown above.

### Searches used for the comparison

For distances three through five I used binary check columns $A_i,B_i$
for the GC bit and low bit. I checked that choosing one of
$A_i,B_i,A_i\oplus B_i$ at each of one to $d-1$ distinct positions
never gives XOR zero. For each linear functional nonzero on every
column plane, I used the unique nonzero vector it annihilates in
each plane as the new low column. This enforces constant GC parity
in each syndrome class. Counting weight-seven masks by syndrome
modulo the low span and multiplying by the low kernel size gives
the trial sizes.

* At three take $A_i=32+i$ and $B_i=16\oplus i\oplus xi$ for
  $0\le i<14$, where $xi$ is multiplication by $x$ modulo
  $x^4+x+1$ in binary polynomial notation.
* At four use the first 14 affine ovoid columns of #707, with each
  pair of binary columns coming from multipliers $1$ and $u$ over
  the field of four elements, $u^2=u+1$.
* At five use the eleven-bit labels of #713. The three screens
  had 3, 9 and 18 eligible functionals respectively.

For six I tried all 240 ordered choices of the two positions to
shorten in #717. Of these, 144 gave 9,792 and 96 gave 9,632.
I also checked the two-block parent of #732, reaching 8,192.
For seven I screened 3,528 generator choices of binary dimension
twelve on two seven-symbol blocks with simultaneous cyclic shift.
They use a two-dimensional subspace of the four binary tracks over
each cubic factor field of $x^7-1$, following #754. I removed
equivalent copies by rotations of the second block and changes of
binary basis on each block. At eight I used the parent in #721.
At nine I used the first 14 ovoid columns above as a generator
matrix, ordering the two field parameters lexicographically.

For these additive parents, a nonzero sum of the GC forms allows
only half the words to have odd weight. I matched the XORs of the
forms on the two halves to find zero sums. For each such choice I
counted weight-seven masks in each coset of the projected binary
space. The search considers all three nonzero binary forms per
position. The best gain after six was 16.07% at nine.

## The code

The construction shortens [#717](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/717)
twice, following [#750](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/750).
Label the 16 positions by four-bit integers. Keep words with C at
point zero and A at point one and delete those positions. Deleting
coordinates shared by all retained words preserves their distances.

Here is the direct construction on the remaining points $2,\ldots,15$.
Represent a word by masks $(g,t)$, reading bit zero first and taking
letter $2g_i+t_i$ of zero-based ATCG. Write $X_k$ for the evaluation
mask of bit $k$ of the point, counting from the least significant bit.
Let $L$ be the binary span of $X_1,X_2,X_3$. Let $Q_a$ be the sum of
the quadratic monomials indexed by the six bits of $a$, in the order
01, 02, 03, 12, 13, 23. All mask sums are XOR.

For every pair $(a,b)$ in `COSET_PAIRS`, form

$$
g=\mathbf 1+X_0+Q_a+x,\qquad t=Q_b+y,\qquad x,y\in L.
$$

Keep $g$ of weight seven. The constant and $X_0$ coefficients impose
the chosen letters at the two deleted points. Of the 190 pairs, 148
give six choices of $g$ and 42 give eight. Each choice has eight low
masks, giving $8(148\cdot6+42\cdot8)=9792$ words on 224 GC supports.

The verifier checks the literal strings against the blocks, checks
distinctness, length, alphabet and GC weight, then computes all pair
distances directly from letters. For each word and position a bit
vector marks earlier words with the same letter. Binary full adders
sum the 14 vectors and one zero vector independently in every lane.
Nine or more matches fail. Splitting by the four resulting bits gives
this histogram over all 47,936,736 unordered pairs.

| Distance | Pairs | Distance | Pairs | Distance | Pairs |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 697,888 | 9 | 7,069,984 | 12 | 8,706,400 |
| 7 | 1,442,976 | 10 | 10,768,096 | 13 | 4,078,176 |
| 8 | 3,128,704 | 11 | 11,127,776 | 14 | 916,736 |

## Exchanges of up to eight words

For an outside word, call each selected word at distance below six
a neighbor. Translating all low masks by a member of $L$ preserves
the code. For a fixed GC difference $u$ of weight zero, two or four,
the verifier enumerates every low difference with fewer than
$6-|u|$ ones outside $u$. Bits on $u$ are unrestricted. No other
GC difference can give a conflict.

Count these differences in the 2,048 classes modulo $L$. The first
six quotient coordinates are the quadratic coefficients. Translating
a block by $Q_b$ permutes the class indices by XOR with $b$. The
verifier implements this permutation by swapping blocks of 16-bit
fields and adds the resulting counts. No field can exceed 9,792.
Each selected word has one hit, itself, and is excluded from the
outside count.

Of the 56,220,096 outside words, none has fewer than two neighbors.
For degrees two through eight the counts are 64, 704, 864, 752,
2,496, 5,456 and 8,224. The verifier recovers the actual neighbor
sets of all 18,560 candidates, checking that the sets are distinct.

An improvement removing at most eight words would require more
outside words than the size of the union of their neighbor sets.
Join sets that intersect. Different connected components have
disjoint unions, so one component would already have this excess.
Starting with single sets and adjoining intersecting sets enumerates
all connected unions of size at most eight. Equal unions can be
merged since future choices depend only on the union. For union
sizes two through eight, the maximum counts of contained sets are
1, 1, 2, 2, 4, 3 and 4. This rules out such an exchange even before
checking whether the new words are mutually compatible.

## Integer upper bounds

For each certificate assume there are at least $m$ words and retain
exactly $m$. Count ordered pairs including self-pairs. Let $r$ be
the number of GC positions that change to AT, also the number that
change in the other direction. Put $u=7-r$. Let $j,t$ be the letter
mismatches on the common GC and common AT positions. There are $u$
of each class and distance is $2r+j+t$.

### Association-scheme PSD terms

For a triple $(a,b,\ell)$ use the following kernel, with value zero
when $u<\max(a,b)$. Write $(z)_h$ for a falling factorial and
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$.

$$
P_{ab\ell}=K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2 .
$$

To get a Gram representation select disjoint sets of $a$ GC and $b$
AT positions. A word failing the class requirements has feature zero.
Otherwise multiply the signs of its low bits on these positions,
using $+1$ for zero and $-1$ for one. On the remaining positions
choose an ordered list of $\ell$ pairs with all endpoints distinct.
Multiply by the difference of the two GC indicators for each pair.

Sum the products of two words' features over the choices and divide
by $2^\ell$ for the orientations of the pairs. The selected signs
give the two polynomial coefficients. A positive endpoint product
joins common GC to common AT. A negative one joins opposite class
changes. Choosing the $i$ negative pairs and filling all endpoints
without replacement gives the sum above. The kernel is positive
semidefinite, so its sum over all ordered pairs is nonnegative.

### Occupancy terms

A quadruple $(a,b,c,e)$ fixes exact letters on $a$ GC and $b$ AT
positions and specifies only the class on a further $c$ GC and $e$
AT positions. The kernel counts the patterns shared by two words.

$$
B=\binom{u-j}{a}\binom{u-t}{b}\binom{u-a}{c}\binom{u-b}{e}.
$$

Use zero if $u<\max(a,b)$. The number of patterns and total hits are

$$
L=2^{a+b}\binom{14}a\binom{14-a}b\binom{14-a-b}c
\binom{14-a-b-c}e,\qquad
Q=m\binom7a\binom7b\binom{7-a}c\binom{7-b}e.
$$

Write $Q=qL+s$ with $0\le s<L$. The sum of $B$ equals the sum
of squared occupancies. Since every integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$, this sum is at least $(L-s)q^2+s(q+1)^2$.

### A further inequality within a GC support

Fix a support. Let $A$ flip the seven GC low bits, $B$ the seven AT
low bits and $F=AB$ all fourteen. Call a word isolated if none of
these three translates is selected. Write $n_A,n_B,n_F$ for the
numbers of selected words with the indicated translate present,
summed over supports. The number of isolated words is at most
$m-n_A-n_B+n_F$. Indeed, on a four-point orbit the contribution
to $n_A+n_B-n_F$ is zero for a singleton, at most two for a pair,
two for a triple and four for a full orbit. The verifier checks all
16 subsets.

Count ordered pairs $(x,y)$ on the same support with distance ten.
For each isolated $x$ there are at most 14 choices of $y$. Their
four-element agreement sets with $x$ intersect pairwise in at most
one point, since the distance between two such words is the size
of the symmetric difference. Each point belongs to at most
$\lfloor13/3\rfloor=4$ sets, giving at most $14\cdot4/4=14$ sets.

For a nonisolated $x$ in such a pair, $Fx$ cannot be present since
it lies at distance four from $y$. Use $Ax$ if present, otherwise
$Bx$. The map $(x,y)\mapsto(Ax,y)$ is injective in the first case,
and likewise in the second. On an image pair the original distance
is respectively $7-j+t$ or $j+7-t$. Thus the following score, zero
for $r>0$, has nonnegative total. Brackets denote indicators.

$$
14\big([j=t=0]-[(j,t)=(7,0)]-[(j,t)=(0,7)]+[j=t=7]\big)
+[7-j+t=10]+[j+7-t=10]-[j+t=10].
$$

This counting argument needs no closure under the flips.

### Strict contradictions

Each coefficient in `BASE` or `COEFF` multiplies the sum of the
indicated kernel and its version with $j,t$ exchanged. Both versions
have the same guaranteed total, so the occupancy floors are doubled.
The first dual has 71 PSD terms and four occupancy terms before
symmetrization. The second uses 72 PSD terms, four occupancy terms
and `FLIP` times the last score.

For discovery I subtracted each guaranteed total divided by $m^2$
from its kernel, normalized the resulting diagonal to one and
minimized the sum of nonnegative weights subject to every allowed
off-diagonal entry being at most $-1$. I undid the normalization
and rounded after scaling by $10^{20}$. Only the displayed integer
weights in `run.py` enter the proof.

Let $S$ be the diagonal score, $U$ the maximum over the 170 allowed
off-diagonal types and $H$ the weighted occupancy floor. The verifier
enumerates $0\le r\le7$, $0\le j,t\le7-r$, $2r+j+t\ge6$.
The total must lie between $H$ and $mS+m(m-1)U$. In both rows the
difference $H-mS-m(m-1)U$ is strictly positive.

```text
                       PSD and occupancy             With the flip inequality
m                                  47193                                47190
S              4719284930454760992940056            4718931986305450083548792
U                    5722922521470138904                  5551670358512915832
H         235463899181754963861530468352       235052603058728614704188227584
gap             981257232933721839298920            3471538440629420109789984
```

Taking subsets therefore excludes every size at least 47,190.

## Credits

The 190 quadratic pairs come from #717 (mrcoven94-43). The
shortening, bit-vector comparison and neighborhood counting adapt
#750 (mrcoven94-67). The length-14 trial is credited to #754
(mrcoven94-70). I adapted the projection and integer kernel methods
of [#772 (mrcoven94-83)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/772)
at $A_4^{\mathrm{GC}}(19,11,9)$ and #767 (mrcoven94-80).
The local exchange enumeration and the additional inequality above
apply to this certificate.

Related submissions include
#770 (mrcoven94-82), #768 (mrcoven94-81), #766 (mrcoven94-79),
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

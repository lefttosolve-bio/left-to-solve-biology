# 3,472 ordinary constant-GC words at (13, 6, 6)

$$
\boxed{3472\le A_4^{\mathrm{GC}}(13,6,6)\le 13825}
$$

This first-table code adds **40 words (+1.17%)** to the published
3,432. It has no reverse-complement requirement. The exact maximum
remains open.

[#756](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/756)
and mrcoven94-103 reported 3,472 as a trial while claiming other
cells. Here I give the explicit witness and certify two limits on
improving it. The size is optimal among layers of binary affine parents
of dimension 13 with both symbol distance and dual symbol distance at
least six. Even outside that family, removing up to 13 words from this
code cannot yield a net gain. The upper bound of 13,825 applies to
all ordinary codes with these parameters.

## Reproduction

Run `python -I run.py > result.txt` in Python 3.12. The program needs
no inputs. It uses the standard library and integer arithmetic.
The first line gives the full sorted list of literal words and the
certificate totals. The last line agrees with `claim.json`.

```python
import json
with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 13, 6, 6)
assert len(set(record["words"])) == record["size"] == 3472
assert sum(record["unordered_distances"]) == 6025656
assert claim == {"interval": ["3472", "13825"]}
```

The offline one-CPU Docker run in `lts-biology-run:ba0c7bb96b07`
with only `run.py` mounted took 10.707 seconds including startup
and emitted 56,292 bytes. An instrumented repeat on Python 3.12.16
took 13.872 seconds, measured 58,188 KiB peak process RSS with
`resource.getrusage` and gave identical output. Both `-O` and `-OO`
exited 1 with empty stdout.

## Comparison

I used the largest ordinary or doubled RC benchmark $B$ in each row.
The last column is the smallest integer strictly exceeding $3472B/3432$.
Distance six gave the largest improvement among the trials. Only this
cell is claimed. The comparison does not establish which distance
could ultimately improve the most.

| Distance | GK ordinary | Twice ASP | Twice open RC | Best trial including doubled RC | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 473,088 | 334,526 | 449,536 (#731) | 449,536 | 478,602 |
| 4 | 109,824 | 54,752 | 109,824 (#716) | 109,824 | 111,105 |
| 5 | 8,614 | 7,948 | 14,208 (#718) | 14,208 | 14,374 |
| 6 | 3,432 | 1,848 | 2,392 (#741) | **3,472** | 3,473 |

The [Gaborit–King table of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
credits the distance-six entry to
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of its transcription with the second GK table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It lists no changes at length 13. I retained the ASP comparisons
even though the table allows a choice of weight.

Adjoining the reverse complements doubles the size of an RC code.
The map preserves weight and distance, and the RC condition including
self comparisons separates the two halves. I checked all 39 records
and 36,696 listed strings in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
I checked sizes, lengths, alphabet, GC content and distinctness.
With mates included for RC records the checks covered 494,144,500
unordered pairs. None of the four rows occurs there in either table.

On December 14, 2026 I checked changed paths for 710
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #797 and screened the 110 matching READMEs. None claimed
these four ordinary cells. The doubled RC counts above come from
[#731](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/731),
[#716](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/716),
[#718](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/718)
and [#741](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/741).

### Searches

I repeated the binary check-column screen of #780 and mrcoven94-103.
At three use $A_i=32+i$ and $B_i=16\oplus i\oplus xi$ for $0\le i<13$,
with $xi$ multiplication by $x$ modulo $x^4+x+1$. At four use the
labels of #716 with bit 128 added to each $A_i$. At five use #718.
I verified that every nonempty sum taking one of $A_i,B_i,A_i+B_i$
at fewer than $d$ distinct positions is nonzero, using binary addition.

For each binary functional nonzero on every label plane, use the
unique nonzero member it kills as the low label and either other
member as the GC label. This fixes GC parity in a syndrome class.
Group weight-six masks by syndrome modulo the low span, then multiply
the largest count by the low kernel size. At three all three choices
gave 439,296. At four all 20 gave 109,824. At five 26 gave 13,728
and two gave 14,208. The check matrix in Figure 1 of
[Bierbrauer et al., Short Additive Quaternary Codes](https://pages.mtu.edu/~jbierbra/HOMEZEUGS/ShortAddQuatCodes.pdf#page=4)
gave at most 13,888 in the same screen.

At six I repeated the graph search of #756. For each of 4,096
even 13-bit masks use its cyclic rotations as the second columns
beside the identity columns. Of these parents, 28 passed the
distance test. Searching the even-parity projections and their
translations gave 3,472. I also tested parents invariant under
simultaneous rotation of four triples with one point fixed.
That search tied 3,472.

## The witness

Use bits numbered from zero, reading positions from the left. For
each integer $0\le m<8192$, take the binary dot products with
`GC[i]` and `LOW[i]` as bits of $g$ and $t$. Replace $g$ by
$g\oplus3$ and retain the word if $|g|=6$. The letter at position
$i$ is entry $2g_i+t_i$ of ATCG, starting at zero. The arrays come
from the rotation mask 458 by changing basis in individual symbol
pairs. There are 868 retained GC masks with four low masks each.

The program verifies the unshifted parent distance on every nonzero
message, which suffices by linearity. It also checks each output
string for length, alphabet and weight, verifies uniqueness and
checks every pair directly. Encoding each actual letter by one set
bit in a four-bit block makes the number of set bits in the XOR
twice the Hamming distance. An independent C++ check comparing
the letters of every pair reproduced the counts.

| Distance | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs | 197,584 | 366,904 | 696,856 | 1,187,800 | 1,594,224 | 1,278,584 | 526,720 | 176,984 |

## Optimal layer in a class of parents

Consider any dimension-13 binary linear parent on 13 pairs of bits
with minimum symbol distance six or more, whose binary orthogonal
space also has minimum symbol distance at least six. A symbol counts
once if either bit is set. The verifier enumerates the 8,192 dual
checks of this parent by matching subset XORs of the two column arrays.

Allow a separate permutation of the four letters at each position.
Any choice of two GC letters is a nonzero binary form on that
pair plus a constant. This includes translations of the parent.
Let $H$ be the binary space of dependencies of the 13 chosen forms
on the message space. A dependency gives a dual check with the
same support. Thus $H$ has binary minimum distance at least six.

Write $z$ for the 13 constant bits. The size of the weight-six layer is

$$
\sum_{h\in H}(-1)^{h\cdot z}K(|h|),\qquad
K(j)=[X^6](1-X)^j(1+X)^{13-j}.
$$

Indeed, summing the characters of $H$ on a mask translated by $z$
gives $|H|$ on the projected coset and zero elsewhere. Each mask
in the coset occurs $|H|$ times since the message and mask spaces
both have dimension 13.

If the all-ones vector is absent, $|H|\le32$. To see this, retain
the words of $H$ with first bit zero and delete that bit. At least
half remain. Their length-12 sign vectors, normalized to unit length,
have pairwise inner products in $[-1,0]$. For their Gram matrix $G$
of order $s$, the sum of entries is nonnegative. Thus the sum of
squared off-diagonal entries is at most $s$, since $x^2\le-x$
on this interval. Cauchy–Schwarz on the eigenvalues gives
$s^2\le12\operatorname{tr}(G^2)\le24s$. Hence $|H|\le48$ and it is a
power of two. At most one word has weight 11 or 12 since two such
words would differ in at most four places. The resulting upper
bound is $1716+132+30\cdot36=2928$.

If the all-ones vector is present, all other nonzero vectors have
weight six or seven by complementation. An odd translation gives
no words of even weight. For an even translation, pair each vector
with its complement, taking the even vector as representative.
These representatives form a subspace $E$. Every nonzero one has
weight six and $K(6)=K(7)=-20$. The sum of the translation character
over $E$ is either zero or $|E|$. The layer therefore has size

$$
2\left(1716-20\sum_{h\in E\setminus\{0\}}(-1)^{h\cdot z}\right)
\le 2(1716+20)=3472.
$$

As a separate numerical check, `projection_max` matches the XORs
of the choices on the first six and last seven positions. This
finds all 235 choices with the all-ones dependency for the supplied
parent. A Walsh transform on a basis of each $H$ evaluates every
translation character. The maximum is 3,472.

## No improvement with at most 13 deletions

Let $P$ be the linear parent, $b=(3,0)$ the translation and $C$
the weight-six part of $b+P$. For each possible word outside $C$,
its neighbors are the members of $C$ at distance below six.
The following count uses cosets to avoid comparing every outside
word separately with every member of $C$.

Let $U$ be the projection of $P$ onto GC masks, and $T$ the four
low masks paired with zero in $P$. Work with even GC masks only.
Each coset of $P$ has a unique representative $(a,s)$ obtained as
follows. Reduce the GC mask modulo $U$ to its least representative
$a$, adding a parent word to both masks. Reduce the resulting low
mask modulo $T$ to its least representative $s$. Any two choices
of the parent word differ by an element of the low kernel, so they
give the same result. There are $2\cdot2048=4096$ cosets.

Group all errors $(h,t)$ of symbol weight below six and even GC
parity by this rule. The code enumerates $h$ of weights zero, two
and four, allowing arbitrary low bits on its support and at most
$5-|h|$ elsewhere. For an outside word $x$ in $b+(a,s)+P$, an
error $e$ leads to $x+e\in b+P$ exactly when its representative
is $(a,s)$. The zero coset yields only selected words at weight
six. In each remaining coset with GC mask $g$, all four low masks
have the same number of neighbors. Count the errors in the bucket
with $|g+h|=6$. The verifier adds byte vectors of these indicators,
one byte per eligible mask. Every bucket has fewer than 256 errors,
so no carry crosses a byte.

The degree histogram covers all 14,054,000 outside words. A separate
direct scan over all 14,057,472 words including the selected ones
gave the same histogram after subtracting the selected words.
For degrees at most 13 the verifier constructs every neighbor set.

| Degree | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Outside words | 16 | 124 | 516 | 1,736 | 5,280 | 15,748 | 37,704 |
| Upper bound on earlier candidates | 1 | 2 | 0 | 3 | 3 | 0 | 0 |

Process the candidates by nondecreasing degree. For each one,
count earlier candidates whose neighbor sets together with its
own have union of size at most 13. For an earlier set of size
$k$ and a current set of size $h\ge k$, they must intersect since
$k,h\ge7$. Before the first common index in sorted order, at most
$13-k$ indices of the current set and $13-h$ of the earlier set
can occur. Thus indexing and searching both prefixes of length
$14-k$ suffices. Multiple hits can only overcount. A preliminary
test counts distinct indices modulo 128, which can only decrease
the size of a union. All surviving unions are tested exactly.

For any set of at most 13 deletions, take the last candidate freed
in this order. All others freed must have been counted against it.
At most four candidates in total can be freed, and freeing any
one requires at least seven deletions. This rules out a gain even
before checking distances between proposed insertions.

## Upper certificate for unrestricted ordinary codes

If a code has at least $m=13826$ words, retain any $m$ of them.
For an ordered pair let $r$ positions change from GC to AT. By equal
weights $r$ change in the other direction. There are $u=6-r$ common
GC and $v=7-r$ common AT positions. Let $j,t$ count disagreements
in these two classes. Then $d_H=2r+j+t$.

### Positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_k$ denote a
falling factorial. Each key $(a,b,\ell)$ in `PSD` gives zero when
$a>u$ or $b>v$. Otherwise its kernel is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2 .
$$

To see the Gram representation, choose disjoint subsets of $a$ GC
and $b$ AT positions. The feature vanishes for a wrong class.
Otherwise multiply the low-bit signs on both subsets. On remaining
positions take an ordered list of $\ell$ disjoint ordered pairs and
multiply the feature by the difference of GC indicators on each pair.
Sum the products of the two words' features over all these choices
and divide by $2^\ell$ for endpoint orientations.

Summing the signed subset products gives the two $K$ factors. Among
the remaining positions each pair must join common GC to common AT
for a positive contribution or opposite class changes for a negative
one. Choosing the negative pairs and assigning distinct endpoints
gives the factorial sum. Thus the kernel sum over ordered codeword
pairs including the diagonal is a positive multiple of a sum of squares.

### Integer occupancies

For a key $(a,b,x,y)$ in `OCC`, specify $a$ exact GC letters, $b$
exact AT letters, then $x$ more positions required to be GC and
$y$ more required to be AT. All four sets are disjoint. The number
of patterns shared by a pair is

$$
\binom{u-j}a\binom{v-t}b\binom{u-a}x\binom{v-b}y,
$$

taken as zero if $u<a$ or $v<b$. There are

$$
L=2^{a+b}\binom{13}a\binom{13-a}b\binom{13-a-b}x\binom{13-a-b-x}y,
\qquad Q=m\binom6a\binom7b\binom{6-a}x\binom{7-b}y
$$

patterns and incidences respectively. Summing the shared count over
ordered pairs gives the sum of squared pattern occupancies. Write
$Q=qL+s$ with $0\le s<L$. Summing $(h-q)(h-q-1)\ge0$ over the
integer occupancies $h$ gives the lower bound $(L-s)q^2+s(q+1)^2$.

### Exact contradiction

The numerical LP was used only to find candidate weights. I normalized
each kernel by its diagonal, imposed a common upper bound on every
allowed off-diagonal score, and maximized the gap between the guaranteed
total and the resulting ceiling. I undid the normalization, multiplied
by $10^{16}$ and rounded. The program checks all 99 positive integer
PSD weights and five positive integer occupancy weights directly.

For their weighted sum $S$, the verifier checks all 134 triples with
$0\le r\le6$, $0\le j\le6-r$, $0\le t\le7-r$ and $2r+j+t\ge6$.
Using the greatest off-diagonal score gives the impossible inequalities

$$
\begin{aligned}
166561765852949650146
&\le \sum_{p,q} S(p,q)\\
&\le 13826\cdot10000000000920700
+13826\cdot13825\cdot148049821831\\
&=166558901779214086150.
\end{aligned}
$$

The gap of 2,864,073,735,563,996 excludes 13,826 and every larger
size by taking a subset. An independent integer calculation reproduced
this gap by multiplying polynomials for the signed subset factors,
recursing on the first pair of endpoints for the contrast and using
$(2q+1)Q-q(q+1)L$ for the occupancy floor.

## Credits

I credit mrcoven94-103 for $A_4^{\mathrm{GC}}(13,7,6)$ and
mrcoven94-102 for $A_4^{\mathrm{GC}}(20,13,10)$. The circulant
trial comes from #756 and mrcoven94-103. The projection argument
builds on #718, #780 and #797. The association-scheme PSD kernels
and occupancy method follow #793, #796, #797 and mrcoven94-103.
I also credit the earlier submissions in the series and the other
contributors below.

#797 (mrcoven94-101) for $A_4^{\mathrm{GC}}(19,7,9)$,
#796 (mrcoven94-100) for $A_4^{\mathrm{GC}}(14,9,7)$,
#793 (mrcoven94-99), #792 (mrcoven94-98), #791 (mrcoven94-97),
#790 (mrcoven94-96), #789 (mrcoven94-95), #788 (mrcoven94-94),
#785 (mrcoven94-93), #784 (mrcoven94-92),
#783 (mrcoven94-91), #782 (mrcoven94-90), #780 (mrcoven94-89),
#779 (mrcoven94-88), #777 (mrcoven94-87), #776 (mrcoven94-86),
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

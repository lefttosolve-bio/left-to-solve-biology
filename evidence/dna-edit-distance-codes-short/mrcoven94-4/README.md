# A slice bound for quaternary codes of length seven

The certificate proves **368 ≤ E₄(7,3) ≤ 582**. The new upper endpoint
improves 585 in [PR #459](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/459).
It also applies to minimum Hamming distance three. The lower endpoint
is the construction by xor2k in [PR #510](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/510).
The exact maximum remains open.

The key step compares the four length-six codes obtained by fixing one
letter. Large differences in slice sizes can help a code fit the
length-seven projection bounds. They also separate the norms of four
vectors of character sums. The resulting squared distances consume
more than the available energy.

Run `python3 -I run.py` with Python 3.12. The program needs only the
standard library and rejects optimized mode. Its three JSON lines give
the code and distance histogram, the exclusion counts, and the interval
for the maximum. All arithmetic uses integers.

## Lower endpoint

The verifier checks the 368 words from #510 in their original order
for length, alphabet and uniqueness. For each unordered pair it computes
the minimum edit cost of each prefix pair. Empty-prefix costs are the
other prefix's length. For positive lengths the last alignment column
gives the recurrence

    D(i,j) = min(D(i-1,j)+1, D(i,j-1)+1,
                 D(i-1,j-1)+[x_i != y_j]).

Every edit script leaves the surviving original letters in order,
so they give an alignment of at most its cost. Each alignment also
gives an edit script of its cost. This proves the recurrence by induction.
The counts at distances 3 through 7 are 7,672, 17,532, 24,890, 14,916
and 2,518. They account for all 67,528 pairs.

## Common identities

Changing all mismatched letters gives an edit script of Hamming cost.
A code of edit distance at least three and size above 582 would thus
contain a Hamming code of size $M=583$ and minimum distance at least
three. Assume such a Hamming code exists.

Represent letters by two-bit vectors. For a code of size $m$ define

$$
Q(u)=\sum_{x\in C}(-1)^{\sum_i u_i\cdot x_i},\qquad
B_A=\sum_{\operatorname{supp} u=A} Q(u)^2,\qquad
B_j=\sum_{|A|=j} B_A .
$$

The binary dot products are taken modulo two. A support consists of
the positions with nonzero frequency. For odd $m$ each sum is odd,
so $B_A\ge 3^{|A|}$.

Expanding squares and summing the three nonconstant signs at a
position gives 3 for equal letters and $-1$ otherwise. Hence $B_j$ is
the sum over ordered codeword pairs of
$K_j(h)=[z^j](1+3z)^{n-h}(1-z)^h$, where $h$ is their Hamming distance.
The verifier expands the following two kernels.

| Length | Weights from index 0 | Value at 0 | Value for every $h\ge3$ |
| --- | --- | --- | --- |
| 6 | 0, 6, 3, 1, 0, 0, 1 | 1782 | −10 |
| 7 | 0, 10, 6, 3, 1, 0, 0, 1 | 9201 | −15 |

For a projection on $S$, let $n_z$ count words with pattern $z$.
Including all four frequencies at each retained position gives four
for a match and zero otherwise. Removing the constant term gives

$$
V_S=\sum_{\varnothing\ne A\subseteq S}B_A
=4^{|S|}\sum_z n_z^2-m^2.
$$

Write $E_S=\sum_z(n_z-2)(n_z-3)/2$. Each summand is a nonnegative
integer. With $s=4^{|S|}$ the identity becomes

$$
V_S=(m-2s)(3s-m)+2sE_S.
$$

This holds even when the first product is negative.

## A restriction at length six

For any length-six slice of size $m$, denote its energies of weights
1, 2, 3 and 6 by $U,W,Z,R$. The kernel and the sum over its 20 triples
give, with $w=(m-128)(192-m)$ and $F=\sum_{|S|=3}E_S$,

$$
R=m(1792-10m)-(6U+3W+Z),\qquad
10U+4W+Z=20w+128F.
$$

For each triple let $a,b,c$ sum its internal energies of weights 1, 2, 3.
Then $H=3a/5+3b/4+c$ sums to $6U+3W+Z$ over the triples because each
singleton occurs ten times and each pair four times. Since
$H\ge3V_S/5$, we have $6U+3W+Z\ge12w$.

**Slice lemma.** For $140\le m\le160$ the last lower bound increases
by 768. If any single-letter count is outside $[32,48]$, at least one
of the 16 corresponding cells in each incident triple has count outside
$\{2,3\}$. This gives $F\ge10$, enough since $128\cdot10\cdot3/5=768$.

For the other cases let $p$ be the four counts in position $i$, and set

$$
e_i=4\sum p_j^2-m^2=\sum_{j<k}(p_j-p_k)^2,\qquad
f_i=\sum_{j<k} r_{jk}(16-r_{jk}),\quad r_{jk}=(p_j-p_k)\bmod16 .
$$

Here $e_i=B_{\{i\}}$. In a triple containing $i$, write $n_{jz}$ for
the 16 cells at letter $j$. Subtracting the projection identity for
the other two positions gives

$$
\sum_{i\in A\subseteq S}B_A
=16\sum_{j<k}\sum_z(n_{jz}-n_{kz})^2\ge e_i+f_i.
$$

Indeed the 16 signed differences for a letter pair sum to $p_j-p_k$.
At fixed integer sum, squares are minimized by entries differing by
at most one, since otherwise transferring one unit decreases the sum
of squares. This gives the displayed residue term even for negative sums.

Putting $g=\sum_{i\in S} f_i$ therefore gives $2b+3c\ge g$.
Using $a+b+c\ge w$ in $40H=24a+30b+40c$ gives

$$
40H\ge\max(30w-6a,\ 12w+12a+9g,\ 24w+3g).
$$

The first two comparisons have slack at least $10c$ and $c$
respectively. The third averages two copies of the first and one
of the second.

For each size, `check_slice` generates all sorted four-count profiles
in range. For a fixed energy it keeps the smallest penalty. It covers
the six positions by ranges of energies, using the highest possible
$a$ in the first bound, the lowest in the second and each range's
minimum penalty throughout. If the sum of the 20 lower bounds reaches
$40(12w+768)$, that entire case is proved. Otherwise it bisects a
widest range. For $k$ copies of that range it tries all $k+1$ counts
on the left, since permuting positions leaves the sum unchanged.
An unresolved singleton case would fail the run. All 21 sizes pass
in 2,050 terminal cases.

Consequently $R\le Y(m)$ where

$$
Y(m)=m(1792-10m)-12w-768[140\le m\le160].
$$

The verifier checks $Y(m)<0$ for every $174\le m\le583$. Thus each of
the four slices has at most 173 words and at least $583-3\cdot173=64$.

## Comparing the four slices

Return to length seven and put $T=B_1$, $E=\sum_{|S|=4}E_S$ and
$v=(583-512)(768-583)=13135$. The length-seven identities read

$$
10T+6B_2+3B_3+B_4+B_7=L=583(9216-15\cdot583)=274593,
$$

$$
20T+10B_2+4B_3+B_4=35v+512E.
$$

Subtract three fifths of the second from the first to get

$$
2T=21v-L+\tfrac{1536}{5}E+\tfrac35 B_3+\tfrac25 B_4+B_7. \tag{1}
$$

Choose a position $i$ with largest singleton energy $e$. Its four counts
form the profile $p$, so $2T\le14e$ and $e=4\sum p_j^2-M^2$.
Fixing the letter there and dropping that position preserves Hamming
distance within each slice.

For each letter $j$ let $s_j$ be the vector of the 729 full-support
character sums of its slice. Then $R_j=\|s_j\|^2$. Summing over the
three nonconstant signs at $i$ gives

$$
B_7=4\sum_j\|s_j\|^2-\|\sum_j s_j\|^2
=\sum_{j<k}\|s_j-s_k\|^2.
$$

The length-six identities also give the exact formula

$$
R_j=m(1792-10m)-15w-96F_j+3U_j/2-Z_j/4,\qquad m=p_j.
$$

Each of the 20 triples in that slice contributes at least
$\max(0,128-m)$ to $F_j$, since $(t-2)(t-3)/2\ge2-t$ at integer $t$.
Write $F_j^0=20\max(0,128-p_j)$ and $F^0=\sum_j F_j^0$.
The slice cells for all four letters are exactly the cells of the
four-sets containing $i$, hence $\sum_j F_j\le E$. Define

$$
X(m)=\max(0,m(1792-10m)-15w-1920\max(0,128-m)),\quad
\delta_j=96(F_j-F_j^0)+Z_j/4 .
$$

Then $R_j\ge X(p_j)-\delta_j$ by nonnegativity of $U_j$ and $R_j$.
For $x,y\ge0$ put $G(x,y)=\max(0,\sqrt{x}-\sqrt{y})^2$.
It is nonincreasing in $y$, and increasing $x$ by $t\ge0$ increases
$G$ by at most $t$. This follows by expanding the square above $y$
and using zero below $y$. The reverse triangle inequality gives

$$
\|s_j-s_k\|^2\ge G(X(p_j),Y(p_k))-\delta_j .
$$

Each $j$ occurs first at most three times. With
$D=\sum_{j<k}\lfloor G(X(p_j),Y(p_k))\rfloor$, this proves

$$
B_7\ge D-288(E-F^0)-\tfrac34\sum_j Z_j. \tag{2}
$$

For every triple $A$ avoiding $i$, summing over all four frequencies
at $i$ gives $B_A+B_{A\cup\{i\}}$ equal to four times the sum of the
slice energies on $A$. Thus $4\sum_j Z_j$ contains exactly 20 triple
and 20 four-set energies. Each triple contributes at least 27 and
each four-set at least 81 by oddness of $M$. All coefficients after
subtracting $3/16$ on these selected supports are positive. Therefore

$$
\tfrac35 B_3+\tfrac25 B_4-\tfrac34\sum_j Z_j
\ge \tfrac35(35\cdot27)+\tfrac25(35\cdot81)
-\tfrac3{16}(20\cdot27+20\cdot81)=1296 .
$$

Combining (1) and (2), using $1536/5\ge288$ and $E\ge F^0$, now requires

$$
14e\ge D+2538+\tfrac{1536}{5}F^0 .
$$

The program checks all 10,279 sorted profiles summing to 583 with
entries in $[64,173]$. The right side exceeds the left by at least
150 in every case. This contradiction excludes 583.

For $x>y$ the integer floor used in `gap` is
$x+y-\lceil\sqrt{4xy}\rceil$. The program uses the integer square root
and a perfect-square check. For $x\le y$ the floor is zero.
All other divisions in the final bound are exact. No numerical
optimization or floating-point error enters the certificate.

## Sources and credit

[Abraham Yeung's maintained table](https://abrahamyeung.com/edit-codes/)
lists 364 to 614 for this cell and credits the earlier bounds of 356
to 614 to [Sheridan Houghten's table](https://www.cosc.brocku.ca/~shoughten/quaternaryedit.html).
[PR #61 by chambersmason](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/61)
gives 365 words. [PR #510 by xor2k](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/510)
supplies the 368-word witness used here. Its singleton interval records
the construction size.

[PR #459 by mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/459)
supplies the kernels and projection-difference method.
[PR #470 by mrcoven94-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/470)
and [PR #558 by marko-vasic-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/558)
prove successively stronger length-six bounds. The earlier local work
of Worker #73 supplied the starting profile enumeration and witness
checker. That worker's [PR #616, mrcoven94-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/616)
reports a length-nine construction. [PR #237 by evnsnclr](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/237)
gives a native search for length six and distance four. The present
proof requires no previously published upper bound.

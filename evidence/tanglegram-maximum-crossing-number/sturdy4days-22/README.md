# A 16,384-leaf tanglegram attaining 67,083,364 crossings

The matching printed by `run.py` gives
$$
\boxed{\gamma(16384)\ge 67{,}083{,}364}.
$$
The claimed interval is the exact minimum over layouts of **this pair**. The unrestricted maximum at this size remains open. This improves [mrcoven94's PR 489](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/489) by four crossings and [woud420's PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) by 28.

The change that gives the improvement is a new $32\times256$ sign matrix with maximum **1,228** in place of 1,232. Its construction uses 32 points in eight binary dimensions. A second point set gives an alternative $16\times512$ block tying 1,624. For the $64\times128$ block I keep [mrcoven94's construction and bound](https://github.com/mrcoven94/left-to-solve-biology/tree/3dada373fa29e5d390d51b63d8b9617e7b4374d8/evidence/tanglegram-maximum-crossing-number/mrcoven94-2), with a separate implementation of the finite part of the proof.

Run `python3 -I -B run.py > output.txt` using Python 3.12, NumPy 2 and assertions. The first line is plain JSON. The strings `L` and `R` are Newick trees. The list `matching` gives the matched pairs of zero-based leaf labels. The two lists of flips are indexed by depth and then **original** prefix, with 1 for a child swap. The second line gives the interval. The checker uses no search files or external data.

## 1. The seven matrices

Each matrix occurs twice, once in each orientation. With $r$ rows, write a column as the mask of positions having entry $-1$, starting at bit zero. For row mask $x$ the optimal column signs give the score
$$
 S(x)=\sum_c|r-2\,\mathrm{wt}(x\oplus c)|.
$$
Write $B=\max_x S(x)$. The following table also gives a maximizing row mask. The last column counts all **ordered row and column sign pairs** attaining $B$ for one copy through 32 rows.

| Rows | Columns | $B$ | Mask | Sign pairs attaining $B$ |
|---:|---:|---:|---:|---:|
| 1 | 8192 | 8192 | 0 | $2$ |
| 2 | 4096 | 4096 | 0 | $2^{2050}$ |
| 4 | 2048 | 3072 | 0 | $2^{772}$ |
| 8 | 1024 | 2240 | 0 | $2^{288}$ |
| 16 | 512 | 1624 | 8192 | $2^{108}$ |
| 32 | 256 | 1228 | 167748096 | $48{,}301{,}604{,}864$ |
| 64 | 128 | 952 | 15052811194885224031 | Uncounted |

Through eight rows each column pattern up to negation occurs with the same multiplicity. The code enumerates all row masks. For any optimal mask, if $z$ columns have zero dot product, exactly $2^z$ choices of the column signs attain its score.

## 2. One transform for each point set

The two lists of points are `POINTS16` and `POINTS32`. They were chosen by a search. All that matters for the proof is the explicit list at each size. With $d=9$ for $r=16$, and $d=8$ for $r=32$, each point $p_i$ is a vector in $\mathbb F_2^d$, with coordinate zero in the low bit. For every $y\in\mathbb F_2^d$ take the column with bits $p_i\cdot y$. The columns and their complements form the affine evaluation code $C$ of dimension $d+1$. The first $d+1$ points are zero and the standard basis vectors, so projection to the first $d+1$ bits is bijective on $C$.

Let $f(x)=|r-2\,\mathrm{wt}(x)|$. Its unnormalized Fourier coefficient at any binary word of weight $w$ is
$$
 \widehat f_w=\sum_{j=0}^w\sum_{i=0}^{r-w}
 (-1)^j\binom wj\binom{r-w}i\,|r-2(i+j)|.
$$
Indeed the overlap of the two supports has size $j$ and the remaining weight is $i$. Since $f$ is invariant under complement, Fourier inversion and character cancellation give, with $m=2^{r-d-1}$,
$$
 S(x)=\frac12\sum_{v\in C}f(x+v)
 =\frac{1}{2m}\sum_{s\in C^\perp}\widehat f_{\mathrm{wt}(s)}(-1)^{s\cdot x}.
$$
A dual word has even weight and its selected points XOR to zero. Its final $r-d-1$ bits are free. The XOR of their points forces the $d$ basis coordinates and parity forces bit zero. Every row-mask coset has exactly one representative whose first $d+1$ bits vanish. Thus the sum on the right is a Walsh transform in the free coordinates only.

The program uses signed 64-bit arrays. Each intermediate has magnitude at most $2^{23}\cdot32\cdot2^{32}=2^{60}$. All denominators are checked by exact remainders. The transform covers **64** representatives with 16 rows and **8,388,608** with 32 rows. In the latter case exactly 26 representatives maximize the score. Translation by a word of $C$ permutes the columns up to negation, preserving the number of zero dot products. For the last column of the table sum $2^z$ on the maximizing representatives and multiply by $2^{d+1}$.

## 3. Verifying the 64-row block of PR 489

The argument in this section is due to mrcoven94. The code here enumerates quadratic truth tables and counts coincidences directly. This replaces the rank computations in that proof.

Write $h_j(i)=(-1)^{i\cdot j}$ on five bits. For permutation $p$ and each $j$ stack $h_j$ above $\pm h_{p(j)}$, taking both signs. Do this for `FIRST` and `SECOND`. For the second batch negate rows 0 and 1 in each 32-row half. Write $W$ for the 32 Walsh coefficients of a half of the row signs and $W'$ for the coefficients after those two negations. In a paired column calculation let $u,v$ be the corresponding two coefficients at $j,p(j)$ in the same batch. The contribution is $2\max(|u|,|v|)$. The squared Euclidean distance to the nearest of $(\pm8,0),(0,\pm8)$ is
$$
 u^2+v^2+64-16\max(|u|,|v|).
$$
Each of the four transforms has squared norm $32^2=1024$ by orthogonality. Summed over all 64 pairs this distance is $E=8192-8S$. We exclude $E<576$.

Every target coordinate is a multiple of eight. Its **label** is that multiple divided by eight, taken modulo two. The labels of the targets in a pair must be complementary. For one half with signs $z_i$,
$$
 W(j)=\sum_i z_i\prod_{b:i_b=1}(1-2j_b),\qquad
 W'(j)-W(j)=-2(z_0+z_1(-1)^{j_0}).
$$
The difference is zero on one parity class of $j$ and $\pm4$ on the other. The coefficients of $W$ of degrees at least 1, 2 and 3 are divisible by 4, 8 and 16 respectively. Indeed the coefficient for a monomial of degree $k$ is $(-2)^k$ times a sum of $2^{5-k}$ signs. The same holds for $W'$. All their values share one even residue modulo four.

**Residue 2.** Both transforms pay at least 4 per coordinate in squared distance, thus 256 in this half. For either transform, say $W$, the Boolean function $\ell=(W-2)/4\bmod 2$ is affine. The nearest multiple of eight is $R=W-2(-1)^\ell$. The label $R/8\bmod2$ is a polynomial of degree at most two. To check this, write $(-1)^\ell$ as a signed product of factors $1-2j_b$. Then $R$ has coefficients of degree at least three divisible by 16, and all its coefficients are divisible by eight by successive differences of its values. Using a target with a different label costs at least $6^2-2^2=32$ extra.

**Residue 0.** For either transform $W/4\bmod2$ is affine. Every nonzero such function has weight at least 16, and each one costs at least 16 in squared distance. At least one of the two functions is nonzero because the difference is $\pm4$ on half the indices. Thus this half also costs at least 256. Under $E<576$ both cannot be nonzero since the other half alone costs at least 256. The transform divisible everywhere by eight has label $W/8\bmod2$ of degree at most two by the same coefficient argument. Changing such a label costs at least 64 extra. On the unchanged half of the indices this same label applies in the other batch.

Call a transform fully labeled when the preceding paragraphs give labels on every index. A full label has even weight since every monomial of degree at most two on five bits does. It cannot be identically one, since then every magnitude would be at least 6, violating the squared norm. The two halves together have less than 64 extra distance available.

* If both transforms in a batch are fully labeled, their labels after pairing must be complementary except possibly at one position. Even weight forces no exception. For each batch, `agree` checks that among **all** pairs of degree-at-most-two Boolean polynomials, exactly two agree at every paired position. These are the two equal constant pairs. Applying this to one label and the complement of the other would force an all-one full label.
* Otherwise both halves have residue 0 with their everywhere-divisible transforms in opposite batches. Let $p$ be the permutation where the top is everywhere divisible, $q$ the other. Take $I,J$ to be the unchanged top and bottom parity classes. On bottom indices $J$ in the first of these batches, and $q(I)$ in the other, both coordinates are divisible by eight. The two full labels paired there must be complementary throughout, since even one change costs 64. For each of the two orders and four choices of $I,J$, `agree` again finds only two agreeing polynomial pairs when both restrictions are imposed simultaneously. This gives the same contradiction.

The ten counts use the $2^{16}$ truth tables generated by the constant, five linear and ten square-free quadratic monomials. The program checks distinctness. It stores multiplicities for one side and sums the multiplicities matching the other, so duplicate restrictions are counted correctly. Hence $E\ge576$ and $S\le952$. The displayed row mask attains 952 by direct summation.

## 4. From independent blocks to the actual matching

Both trees are perfect with depth 14. At depths $k,t$ with $k+t=13$ use the matrix with $2^{\min(k,t)}$ rows, indexed by the shorter prefix, and columns indexed by the longer. For left word $x$ construct the right word $y$ from its most significant end. With $t$ bits known, take the next bit to be bit $t$ of $x$ counted from the low end, XOR the matrix bit at these prefixes. The left prefix has length $k=13-t$.

The verifier checks bijectivity and every depth-sum-13 box in the completed matching. Each contains the two possible next left bits and satisfies the prescribed XOR relation. Splitting either way shows that every depth-sum-14 box contains one match. Smaller combined depths have uniform counts by subdivision. Greater combined depths have at most one match.

For two internal vertices, let $a,b,c,d$ be the four counts at their child intersections in row order. Each pair of labels contributes once to agreements minus crossings at its two lowest common ancestors. The coefficient is $ad-bc$ and exchanging children negates the corresponding row or column. Outside depth sum 13 this coefficient vanishes by the box counts. At sum 13 the child table is a permutation matrix with the prescribed sign. All complementary layer pairs use disjoint signs. Transposition preserves the maximum. Thus the exact signed maximum is twice the sum of the seven $B$ values, or **42,808**. The minimum number of crossings is
$$
 \frac{\binom{16384}{2}-42{,}808}{2}=67{,}083{,}364.
$$
The program also builds a layout from the displayed masks and optimal column choices and checks its inversions with a binary indexed tree.

## Prior work and credit

[Czabarka, Liu and Székely](https://doi.org/10.37236/12194) gave the signed formulation. The prefix construction is due to [NickPlaysCrypto](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1). See also woud420's PR 294, [green87945's PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) on signed-column groups and [dr-jun's PR 414](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/414) on paired transforms. I use the approach of [my earlier 65,536-leaf certificate #5487](https://github.com/sturdy4days/left-to-solve-biology/tree/16833309fc24ccac598c301843fc3f94fda35beb/evidence/tanglegram-maximum-crossing-number/sturdy4days-10) for the affine blocks and the matching. Credit for the 64-row permutations, attaining mask and squared-distance proof belongs to mrcoven94, building on [PR 460](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/460). This is a different witness from PR 489.

By sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.

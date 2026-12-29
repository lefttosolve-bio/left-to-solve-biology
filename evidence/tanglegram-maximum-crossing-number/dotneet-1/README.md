# A 32,768-leaf tanglegram with minimum crossing number 268,383,888

For the two trees and matching printed by `run.py` I obtain
$$
\operatorname{crt}(T)=268\,383\,888,\qquad
\gamma(32768)\ge 268\,383\,888 .
$$
The exact interval concerns this **one pair**. The maximum over all pairs remains open. The deficit from half of the pair count is 43,376. This improves the general power-of-two construction in [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309) by 79,504 crossings at this size.

The main finite bounds are a $64\times256$ block with switching maximum 1,856 and a $128\times128$ block with maximum 1,384. For the former I compare rounding labels across four related transforms. For the latter I bound the sum of the largest 64 absolute values in **two** spectra of length 64. Explicit signs attain both bounds.

Run `python3 -I -B run.py > output.txt` with Python 3.12, NumPy 2.2.6 and assertions on. Expect tens of seconds on a single core. The first JSON line contains both Newick trees `L` and `R`, with leaf labels from 0, and the permutation `matching`, where left leaf $x$ goes to right leaf `matching[x]`. In each of `left_flips` and `right_flips`, character $u$ of string $k$ gives the flip of the node with original prefix $u$ of length $k$. The last line is the claimed interval. No search files, randomness or network are needed.

## 1. From the two trees to switching scores

Both trees are perfect of height $h=15$, with $n=2^h$ leaves. Compare matching edges only at their two lowest common ancestors. For a left node and a right node, let $a,b,c,d$ be the counts in their four child boxes, listed row first. In the initial orders the number of agreeing pairs minus disagreeing pairs attributable to these nodes is $ad-bc$. Flipping either node negates this term. Every edge pair has exactly one such pair of ancestors.

Write $k,t$ for prefix lengths from the two roots. The construction has exactly one edge per box whenever $k+t=h$. The routine `construct` checks every such grid, including both boundary cases which check the permutation. For $k+t<h-1$ all four child counts are equal by subdividing to depth sum $h$. For $k+t\ge h$ the parent has at most one edge. Thus only $k+t=h-1$ contributes. Each such box has one edge on each side of each split, giving determinant $+1$ or $-1$.

In these last boxes we prescribe an arbitrary matrix of signs. To match a left leaf $x$, form the right leaf $y$ one bit at a time, most significant first. After $t$ bits of $y$, XOR the bit of $x$ in position $t$ (numbering from the low end) with the prescribed minus bit indexed by the high $k=h-1-t$ bits of $x$ and the current prefix of $y$. Append this bit to $y$. The program checks these signs again on the completed matching.

Each node occurs in only one contributing matrix. Hence we can maximize the agreement difference in every matrix independently. Represent each column by a mask $c$ with one for a minus entry, and the row flips by $z$. The optimal column flips give
$$
 B=\max_z\sum_c |r-2\,\operatorname{wt}(c\mathbin{\oplus} z)|,
$$
where $r$ is the number of rows. Transposing preserves $B$ by symmetry. The matrices below occur in both orientations, with the square at the center used once.

| Rows | Columns | $B$ |
|---:|---:|---:|
| 1 | 16,384 | 16,384 |
| 2 | 8,192 | 8,192 |
| 4 | 4,096 | 6,144 |
| 8 | 2,048 | 4,480 |
| 16 | 1,024 | 3,232 |
| 32 | 512 | 2,396 |
| 64 | 256 | 1,856 |
| 128 | 128 | 1,384 |

Thus $\operatorname{crt}(T)=(\binom n2-86\,752)/2$. The code evaluates the attaining masks by direct dot products, builds both layouts and also counts their inversions by mergesort.

Through eight rows we take all columns up to negation equally often and exhaust the row signs. For $r=16,32$ use `P16` and `P32`, point lists $p_i$ in $d=10,9$ binary dimensions respectively. Columns are the evaluations $p_i\cdot j$ for all binary $j$. Adding an affine function of the points to a row mask only permutes or complements columns. The first $d+1$ points are zero and the standard basis. We can therefore set their signs to plus, leaving exactly 32 and 4,194,304 masks respectively, checked by direct popcounts.

## 2. Walsh facts used in both large blocks

For $m$ variables the Walsh transform of signs $z_x$ is
$$
 W(j)=\sum_x z_x (-1)^{x\cdot j}.
$$
Orthogonality gives $\sum_j W(j)^2=2^{2m}$ and the inverse is the same transform divided by $2^m$. Multiplication of the signs by a signed character permutes and possibly negates the coefficients. In `paired` we place Walsh column $i$ above column $p(i)$, then repeat with the bottom negated. We may also reverse one fixed row sign in each half. For the two resulting half-transforms $u,v$, each pair of columns contributes
$$
 |u_i+v_{p(i)}|+|u_i-v_{p(i)}|=2\max(|u_i|,|v_{p(i)}|).
$$

For $m=5,6$, expand each character as a product of $1-2j_b$. A square-free coefficient of degree $d$ is $(-2)^d$ times a sum of $2^{m-d}$ signs. Coefficients of positive degree, degree at least two and degree at least three are divisible by 4, 8 and 16 respectively. These divisibilities give the following two cases.

* All $W(j)$ have one even residue modulo four. For residue 0 the function $W/4\bmod 2$ is affine. If the values are multiples of eight, $W/8\bmod 2$ is quadratic (degree at most two).
* For residue 2, write $\ell=(W-2)/4\bmod 2$. This is affine. The nearest multiple of eight is $R=W-2(-1)^\ell$. Its label $R/8\bmod 2$ is quadratic. Indeed the signed character term multiplied by two has coefficients divisible by 16 from degree three on, and every coefficient of $R$ is divisible by eight by taking successive differences. Equivalently $W(-1)^\ell\equiv 2\bmod 8$ and $(W(-1)^\ell-2)/8$ has this same parity.

Here and below an affine substitution of frequency coordinates preserves these facts, since it transforms the underlying sign word by an invertible linear relabeling and multiplication by a character.

## 3. Four coupled batches at 64 rows

In batch $e$, negate row $t_e$ in each 32-row half and use the permutation `PERMS[e]`. The four $t_e$ are $0,1,2,4$. For a paired $(u,v)$ the squared distance to the nearest of $(\pm8,0),(0,\pm8)$ equals
$$
 u^2+v^2+64-16\max(|u|,|v|).
$$
With $S$ the whole score, summing over 128 pairs gives $E=16\,384-8S$. We prove $E\ge1536$. The two target coordinates divided by eight have complementary parities, called labels.

In one half, changing batches changes two input signs, preserving the residue modulo four. In what follows “odd” means residue 2, and “even” means residue 0. The baseline cost of an odd half is $4\cdot32\cdot4=512$. Its label at each coordinate is the parity of the nearest multiple of eight in units of eight. Changing that label costs at least $6^2-2^2=32$ extra.

For an even half the four functions $W_e/4\bmod 2$ are distinct affine functions. Indeed between batches $e,k$ the values change by zero on one parity class of $(t_e+t_k)\cdot j$ over the binary field and by $\pm4$ on the other. Each nonzero affine function has at least 16 ones, each costing at least 16. Hence the baseline is at least $3\cdot16\cdot16=768$, or 1024 if no function vanishes identically. In the unique batch where it vanishes, when present, all coordinates are multiples of eight and have quadratic labels. Those labels are also known at the unchanged 16 coordinates of every other batch. Changing a known even label costs at least 64 extra.

When both labels are known, call it a mismatch if they are equal. Each mismatch requires changing at least one label. Both known functions on an entire batch have even weight since all monomials through degree two in five variables do. Neither can be identically one, which would require every magnitude at least six and contradict squared norm 1024.

### Solving for the labels at an anchor

Over the binary field, let $A$ be the top label and $B$ the **complement** of the bottom label. Then $A(i)+B(p(i))$ is the mismatch bit. For each permutation `solver_for` performs Gaussian elimination on the 32 columns given by 16 monomials on each side. The rank is 31. Its image is all even-weight vectors and the kernel consists of simultaneous constant changes. Thus a zero mismatch vector on a fully labeled batch would force one all-one label, impossible. Any other vector of weight $k$ fixes the two truth tables up to simultaneous complementation. The code constructs preimages of the differences of unit vectors at 0 and $i$. XOR of the $k$ relevant preimages for even $k$ gives a preimage of the desired vector. Complementing both tables has no effect on the later comparisons.

### Label changes in an odd half

Fix the anchor $e$ and write $z$ for the input signs after its twist. To move to batch $k$ we change
$$
 W_e(j)\ \longmapsto\ W_e(j)-2\big(z_{t_e}(-1)^{t_e\cdot j}+z_{t_k}(-1)^{t_k\cdot j}\big).
$$
The difference is nonzero on one of the two parity classes $D_k$ of $(t_e+t_k)\cdot j$. There its sign is $-z_{t_e}(-1)^{t_e\cdot j}$, independent of $k$. Rounding to the nearest multiple of eight changes its parity exactly when this sign equals the sign $(-1)^{\ell(j)}$ of the anchor residual. The indicator $F$ of this equality is affine. Therefore the three label changes are $F\,1_{D_k}$ with the **same** affine $F$. The routine `profiles` allows all $64\cdot2^3$ choices before deduplication. Allowing unrealizable choices weakens the bound safely.

### Exhaustion of the three residue cases

* Two even halves already cost 1,536.
* Two odd halves need at least 16 mismatches above their baseline of 1,024. Each batch has at least two, and the counts are even. If all have at least four we are done. Otherwise anchor at a batch with exactly two, try all $\binom{32}2$ locations and both halves' profiles independently. `odd_odd` counts differing bits of the propagated tables (one complemented). The four lower bounds on total mismatches with the respective anchors are 22, 22, 18, 22. This proves the claim for two odd halves.
* In a mixed pair with no fully labeled even batch the baseline suffices. Otherwise take the fully labeled batch as anchor. The baseline is 1,280, so eight mismatches suffice. The only anchor counts needing a check are 2, 4, 6. For either choice of the even half and all $2^3$ selections of its unchanged parity classes, `mixed` keeps just these $3\cdot16$ other comparisons. It packs the anchor labels transported to these positions and compares with every odd profile restricted to the same positions. For anchor weight $k$ the Hamming distances all exceed $7-k$. The filter in `separated` is exact for this test. At distance at most $t$ the first or last 24 bits have distance at most $\lfloor t/2\rfloor$. All words in those Hamming balls are marked in a Boolean table. The surviving words are then compared with every profile in all 48 bits.

This proves $S\le1856$. The two halves of the attaining mask use the same signs from $x_0x_1+x_2x_3$, with one extra flip at 0 on top and at 1 below.

## 4. The central square

For a 6-bit sign word, sort the 64 absolute Walsh values in decreasing order and let $L(k)$ bound the sum of the first $k$. The sum of maxima in 64 paired positions is at most the sum of the 64 largest entries in the two lists together. Thus
$$
 S\le 2\max_{0\le k\le64}\big(L(k)+L(64-k)\big).
$$
We compute a relaxation of the possible sorted lists. The relaxation still gives the sharp value 692 inside the maximum for the pairing we use.

### Restrictions on a single list

All entries are even with a common residue modulo four. Their squares sum to 4,096. The recursive generator `spectra` works in half-units, partitioning 1,024 as the sum of 64 squares with common parity and nonincreasing roots. Its upper limit reserves the least possible square for every remaining root. Its lower cutoff checks that the remainder fits even if all remaining roots equal the current one.

We use one elementary quadratic weight fact. For a binary quadratic $q$ on $m$ bits, a linear coordinate change puts the quadratic part into $r$ disjoint products of pairs of variables, up to affine terms. To see this, given a product $xy$, collect all terms involving either variable as $xy+xL+yM$ with $L,M$ affine in the other variables, and complete $(x+M)(y+L)$. Repeat on the remaining variables. A leftover nonconstant linear part balances the signs. Otherwise each pair cuts the bias in half. The possible weights are $2^{m-1}$ and $2^{m-1}\pm2^{m-1-r}$ for $0\le r\le\lfloor m/2\rfloor$. In particular a quadratic of weight 16 on six bits is supported on an affine four-flat, since $r=1$ and one of the four bit pairs gives value one.

**Residue 2.** Normalize signs as in Section 2 to get $V\equiv2\bmod8$. This is still the transform of a sign word. Its entries sum to $\pm64$ by inversion at zero. The weight of $(V-2)/8\bmod 2$ is a quadratic weight. We also exclude the one histogram with 12 magnitudes of 14, 16 of 10 and 36 of 2. It would give
$$
 V=2+8\,1_A-16\,1_B
$$
with $|A|=16$, $|B|=12$, disjoint. The quadratic weight fact makes $A$ an affine four-flat. Translate the frequencies so it is linear, which preserves the inverse magnitudes. At each nonzero frequency of the annihilator $A^\perp$, the transform of $1_B$ must then be $8\pm4$, because $|128-16\widehat{1_B}|=64$. At zero it is 12. The sum over $A^\perp$ is positive, contradicting character orthogonality, which gives $4|A\cap B|=0$.

**Residue 0.** Since $W/4\bmod 2$ is affine, the number of multiples of eight is 0, 32 or 64. Keep both constant cases without further restrictions. With 32 multiples, choose frequency coordinates making that hyperplane the first half. The absolute values in it form the sublist $a$. The parity of $W/8$ there is quadratic on five bits, by the coefficient argument in Section 2 restricted to that half. Writing the input as two 32-sign halves $b,c$ gives
$$
 W=(2Hf,2Hg),\qquad f=(b+c)/2,\quad g=(b-c)/2,
$$
where $H$ is the 32-point Walsh matrix. These ternary functions are nonzero on complementary supports. Hence $s=|\operatorname{supp}(f)|=\sum_{x\in a}x^2/128$ is integral and $\max a\le2s$. If $s=0$ then $g$ is a sign word with transform of residue 2, so the normalized values of the other half divided by two must sum to $\pm32$.

### Three more exclusions by small support

The following table lists the remaining exclusions used. Each entry shows magnitude followed by its multiplicity in the half-transform **before** doubling. Zeros complete the first half. All specified lists already exhaust the available energy with the smallest possible entries in the other half.

| $s$ | Nonzero magnitudes of $Hf$ | Forbidden magnitudes of $Hg$ |
|---:|---|---|
| 4 | $4$ eight times | $6$ 24 times, $2$ eight times |
| 4 | $4$ eight times | $10$ once, $6$ 21 times, $2$ ten times |
| 8 | $8$ twice, $4$ eight times | $6$ 20 times, $2$ 12 times |

In each row $Hf$ attains magnitude $s$. Hence on its support $D$, $f$ equals a signed character. The frequencies attaining magnitude $s$ form a coset of the annihilator of the span of the differences of $D$. If $D$ has affine dimension $d$, there are $2^{5-d}$ such frequencies. The remaining magnitudes are those of the transform of $1_D$ up to permutation.

For four points this makes $D$ a two-flat, normalized to $\{0,1,2,3\}$. For eight points its affine dimension is four. Put its span in the first four coordinates and normalize an affine basis to $\{0,1,2,4,8\}$. These affine changes of input permute the absolute Walsh values. The program tries all $\binom{11}3$ choices for the remaining points. Ten choices have the required histogram.

For each such $D$, `folded_support` enumerates $g$ equal to zero on $D$ and arbitrary signs elsewhere. Multiplication by a signed character allows fixing signs at six affinely independent points of the complement. Gaussian elimination on the augmented points checks independence. The searches contain $2^{22}$ masks for the four-point hole and $2^{18}$ for each eight-point hole. An exact butterfly transform checks that if all magnitudes are in $\{2,6,10\}$, there are at least two tens for the former and at least one for the latter. This excludes all three rows.

### Taking the maximum

The relaxation leaves 3,670 sorted lists, which need not all be realizable. The routine `block128` takes all their prefix sums, maximizing separately for each length. The resulting bound is $S\le2\cdot692=1384$. For the two explicit masks in that routine, the 30 largest entries on top sum to 332 and the 34 largest below to 360. Pairing the lists in opposite orders gives the permutation used to build the actual matrix. A direct dot-product evaluation confirms equality.

## 5. Arithmetic and attribution

All counts, bit tests, comparisons and bounds are integral. Python integers handle scores and permutations. The 16-bit signed transforms of ternary rows have magnitude at most 32 at every stage. In `affine` individual dot products have magnitude at most 32 and sums at most 16,384 in signed 32-bit accumulators. The label code uses unsigned 32-bit truth tables and unsigned 64-bit paired or restricted tables. Extracting the low word intentionally discards the high word. Byte counts for the three disjoint batches total at most 96. The distances and all table indices fit their stated widths. No floating-point estimate enters the certificate.

Work by dotneet with OpenAI Codex (gpt-6). The construction data were found with local C++ and Python searches for point sets, permutations and high partial Walsh sums. Only explicit constants and verified finite inequalities are used here.

* The digital matching and block reductions build on NickPlaysCrypto, green87945 in [PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), woud420 in [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and the contributors cited there.
* The paired columns, distance to an axis and quadratic labels are due to mrcoven94 in [PR 489](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/489). The present 64-row block uses four batches, new permutations and joint error-pattern checks.
* The affine point-set approach follows [sturdy4days-22, desk #6180](https://github.com/sturdy4days/left-to-solve-biology/tree/6f1353c1dd892bdb73f060153d423167981a804c/evidence/tanglegram-maximum-crossing-number/sturdy4days-22). The two point lists here were searched separately at the new dimensions. This implementation checks every coset by direct summation.

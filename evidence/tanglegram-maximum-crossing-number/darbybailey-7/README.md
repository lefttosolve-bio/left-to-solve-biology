# A 16,777,216-leaf tanglegram with an exact minimum crossing count

Darby Bailey (@darbybailey) with OpenAI Codex · 17 December 2026 · CETRISx2

For two specified perfect trees and a matching on $n=2^{24}$ leaves, the **minimum over all layouts is 70,368,716,311,696**. This gives the same lower bound on $\gamma(n)$ in the [maximum crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). The unrestricted maximum is open here. The gain over the published power-of-two construction of [Czabarka, Liu and Székely, 2024](https://doi.org/10.37236/12194) is $24\cdot2^{22}-23,671,664=76,991,632$ crossings.

The new ingredients include a sharp two-variable moment bound giving exact scores for two families of rectangular sign matrices, and a 64-row calculation based on deleting three signs then restoring all eight choices independently on the two halves. At 32 rows an explicit linear family has just 8,192 relevant sign classes. A direct inversion count checks the attaining layout on the entire matching.

## Reproduction and lossless arrays

Run `python3 -I run.py > out` with assertions and NumPy. To emit the fully expanded arrays, run `python3 -I run.py --expand < out > expanded.json`. The expanded file is about 744 MB. Its integer arrays `L` and `R` give parents of the nodes indexed from zero through $2n-3$. The root is $2n-2$ and the leaves are $0,\ldots,n-1$. The integer array `matching` gives the right partner of each left leaf in order. No external input is needed to create the receipt.

The penultimate line of `out` contains these arrays in a lossless encoding. Each data field is XZ compressed and then base64 encoded. Within a packed byte the first bit has weight one.

* A parent record starts at `start` and encodes `count` minus one successive differences as bits. The two parent arrays are identical. Each internal node has two consecutive children. The program checks both reconstructed arrays entry by entry.
* Put $D=4096$. Each matched pair is indexed by the upper twelve bits $u,v$ of its left and right labels. An explicit $D\times D$ array $R$ specifies the pair
$$
 (Du+R[v,u],\ Dv+R[u,v]).
$$
The reuse by transposition follows from the identical tables on transposed layers. The matching record contains every entry of $R$ in twelve bit planes in increasing significance, each in row-major order, after XOR differences down columns and then along rows. Undo the differences by cumulative XOR along rows and then down columns. Both sets of endpoints are checked to be permutations. The program decodes the printed payload, checks every matching entry, and verifies the SHA-256 digests of all three expanded arrays as little-endian unsigned 32-bit words.

## Construction and crossing formula

Identify leaves with 24-bit words, most significant bit first. For each pair of depths $d+e=23$ prescribe a sign table $M$ with row and column indices the $d$-bit left and $e$-bit right prefixes. Match $x$ to $y$ by
$$
 x_{d+1}\oplus y_{e+1}= [M(x_{1:d},y_{1:e})=-1].
$$
When $d>e$ use the transpose of the table at $(e,d)$. Two prefixes of lengths summing to 24 determine one match. Complete the missing left bits using the right prefix, then complete the right word. Thus at total prefix length $j\le24$ there are $2^{24-j}$ matches, and at greater lengths there is at most one. The code constructs all matches from their middle prefixes $u,v$ and checks the total-length-24 partitions in both directions by symmetry.

At nodes of depths $d,e$ form the two-by-two array of child intersection counts. The determinant counts agreements minus disagreements from pairs having precisely these two lowest common ancestors in the initial order. Flipping either node multiplies its contribution by $-1$. Every pair has one such node pair. For depth sum below 23 equal counts give zero determinant, and above 23 sparsity gives zero. At equality the two matches occupy opposite corners, giving determinant $M_{ij}$.

Each depth now belongs to exactly one nonzero block. Its maximum signed score is
$$
 S(M)=\max_{x\in\{\pm1\}^{\#\text{rows}}}\sum_j\left|\sum_i x_i M_{ij}\right|
$$
by optimizing the other signs last. These scores are unchanged by transposition. The total maximum agreement is twice the sum in the last column of the following table. Each block repeats its base table horizontally as often as indicated. Repetition multiplies scores exactly. The code also checks the exhibited row signs on the actual base table and chooses column signs from its column sums.

| Rows | Base width | Copies | Full score per orientation |
|---:|---:|---:|---:|
| 1 | 1 | 8,388,608 | 8,388,608 |
| 2 | 2 | 2,097,152 | 4,194,304 |
| 4 | 8 | 262,144 | 3,145,728 |
| 8 | 128 | 8,192 | 2,293,760 |
| 16 | 32,768 | 16 | 1,647,360 |
| 32 | 262,144 | 1 | 1,174,960 |
| 64 | 131,072 | 1 | 852,416 |
| 128 | 8,192 | 8 | 655,360 |
| 256 | 32,768 | 1 | 491,520 |
| 512 | 512 | 32 | 368,896 |
| 1,024 | 1,024 | 8 | 262,144 |
| 2,048 | 2,048 | 2 | 196,608 |

The sum is $23,671,664$. Hence the exact minimum is $n(n-1)/4-23,671,664$. As a comparison with the dyadic series in [sturdy4days #5310](https://github.com/sturdy4days/left-to-solve-biology/blob/9747bf521ee0061fb26378ba77af5e6c670d983f/notes/tanglegram-maximum-crossing-number/sturdy4days-8.md), the normalized deficit is $1.41094112396240234375$, below $\beta=1.41234\ldots$. For this comparison put $b_0=1/2$ and $b_k=\binom{2^k}{2^{k-1}}/2^{2^k+1}$ for $k\ge1$. Then $\beta=\sum b_k$. Since $\sqrt j\binom{2j}j/4^j$ increases by comparing successive squares, $\beta\ge\sum_{k=0}^6 b_k+(1+\sqrt2)b_6>1.4119$.

## Complete sign columns and a linear family

Up to 16 rows use every sign column modulo overall negation exactly once in the base. Every row input gives the same score. At one row it is one. At even size $r$ the binomial sum is $r\binom r{r/2}/2$.

At 32 rows use the 32 labels $a_i$ in `dual32`. The first 18 are the binary basis, the next 13 are explicit and the last is zero. Each 18-bit word $s$ gives a column $((-1)^{s\cdot a_i})_i$. For $g(x)=|32-2\operatorname{wt}(x)|$ on 32 bits its unnormalized Walsh transform at a word of weight $j$ is
$$
 C_j=\sum_{a=0}^j\sum_{b=0}^{32-j}
 (-1)^a|32-2a-2b|\binom ja\binom{32-j}b.
$$
This partitions the chosen bits inside and outside the word. Odd weights vanish by complementation. Inverting and summing over columns keeps exactly the words where the XOR of selected labels vanishes, with prefactor $2^{18-32}$. The 13 free bits specify the first 18 by XOR and the last bit by even weight. These words depend linearly on the 13 bits. Their characters against any fixed row mask are therefore a 13-bit character. A single 8,192-point Walsh transform of the corresponding $C_j$ values, divided by $2^{14}$, gives all scores. The largest is 1,174,960. Intermediate magnitudes are at most $2^{13}2^{32}32$, safe in signed 64-bit arithmetic.

## Stacking all pairs

For a sign matrix $A$ take all ordered pairs of columns and stack each pair in both relative signs. For row signs split into two inputs let $X,Y$ be the nonnegative absolute column sums on the corresponding halves under independently uniform column choices. The mean absolute column sum in the paired matrix equals $\mathbb E\max(X,Y)$ since $|u+v|+|u-v|=2\max(|u|,|v|)$.

### A moment inequality

For independent nonnegative finite-valued variables satisfying $\mathbb E X^2,\mathbb E Y^2\le1$,
$$
 \mathbb E\max(X,Y)\le5/4. \tag{1}
$$
The constant is attained by $Y=1$ and $X=2$ with probability $1/4$ and zero otherwise.

If either variable vanishes identically the bound is immediate. Otherwise scale to second moments one. Optimize the first distribution on its support with the other fixed, then the second. Each linear maximization with mass and second moment fixed has an optimum on at most two points. Indeed if three or more masses are positive, perturb three while preserving both constraints, choosing a direction of nondecreasing objective until one vanishes. The variables remain independent.

After exchanging roles take $X$ to have the smaller minimum. If it has two support values replace the smaller by zero, increasing the larger to keep the second moment one. The replaced value was never larger than $Y$, so the objective cannot decrease. We now have $X=1/\sqrt p$ with probability $p$ and zero otherwise, allowing $p=1$ in the constant case. Given $Y=y$, the mean is $\max(y,\sqrt p+(1-p)y)$. For any $\lambda>0$, completing squares gives the unconditional bound
$$
 \lambda+\max\left(\frac1{4\lambda},\sqrt p+\frac{(1-p)^2}{4\lambda}\right).
$$
If $p\le(3-\sqrt5)/2$, take $\lambda=(1-p)/2$. The second term in the maximum dominates since $\sqrt p(2-p)\le1\le2(1-p)$. This yields $\sqrt p+1-p\le5/4$. Otherwise take $\lambda=\sqrt p(2-p)/4$. The two terms coincide and $1/4\le\lambda\le1/2$, since $\sqrt p(2-p)\ge1$ up to $p=1$. Now $\lambda+1/(4\lambda)\le5/4$.

### A 32-square restriction

Write $H_m$ for the $m$-square Walsh matrix. Let $B$ be the transpose of the 32-square restriction in `core32`. Start with the order-36 matrix
$$
 W=\begin{pmatrix}
 A_1&A_2&A_3&A_4\\
 -A_2&A_1&-A_4&A_3\\
 -A_3&A_4&A_1&-A_2\\
 -A_4&-A_3&A_2&A_1
 \end{pmatrix}.
$$
The $A_i$ are the symmetric circulants whose first rows are $(1,z_1,z_2,z_3,z_4,z_4,z_3,z_2,z_1)$, with $z_i=1$ and the other three entries $-1$. This is a [Williamson construction](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/4D171E788F4438237792211B0C044C94/S1446788700019327a.pdf/hadamard-matrices-of-williamson-type.pdf). Delete indices $0,9,18,27$ on both sides. The code checks $WW^T=36I$ and that a given supported sign input transforms to magnitude six at every retained coordinate and zero elsewhere. Hence $B$ has operator norm at most six by extending with zeros and restricting, with column sums attaining constant magnitude six for the exhibited input.

### Exact paired scores at 128 and 256 rows

Take $A=H_4\otimes D$ with $D=H_{16}$ or $B$, of respective norms $q=4,6$. Both admit a row sign vector giving constant absolute column sums $q$. For any even-exponent Walsh matrix $H_{2^{2k}}$ use the signs $(-1)^{s\cdot t}$ indexed by two $k$-bit words, whose transform has constant magnitude $2^k$ by character orthogonality.

Here $A$ is square with operator norm at most $2q$, so each half-variable has second moment at most $(2q)^2$. By (1) the mean absolute sum in the paired matrix is at most $5q/2$. Take the indicated input on $D$ in both halves. Tensor it first with the constant-magnitude input for $H_4$, then with the all-positive input. The output magnitudes are constant $2q$ on one half, and $4q$ on one quarter of the other half and zero elsewhere. This attains (1). Thus the two amplitudes are exactly 10 and 15. The same argument works with any square $D$ having the specified norm and an input attaining constant magnitudes.

The remaining 1,024- and 2,048-row bases are $H_{1024}$ and $H_{64}\otimes B$. The norm upper bounds 32 and 48 are attained as constant magnitudes by the same inputs. Cauchy–Schwarz proves their exact scores.

## Three deleted signs at 64 rows

Use as $A$ the 32-square Walsh matrix concatenated over all choices of negating rows $0,1,2$. It has 256 columns. Pair independently as above to obtain $2\cdot256^2$ columns.

For any input temporarily set those three coordinates to zero. Split the 32 entries into two halves. On the first half a signed character normalizes positions $3,4,5,6,8$ to be positive, since the 32 restrictions of signed characters to these positions are distinct. Apply that character to both halves, translating the Walsh frequencies together and preserving the three zeros. There are only $2^8$ assignments left in this first half. The second half runs freely over all $2^{16}$ inputs, giving 2,261 distinct indexed lists of Walsh magnitudes.

For each signed first transform $g$ and second magnitude list $p$, the whole truncated list consists of $|g+p|,|g-p|$ coordinatewise. Sorting yields exactly 283 possible profiles. For every absolute entry $u$ restore the deleted signs by using $|u+3-2j|$ with multiplicity $\binom3j$. The independent row flips give precisely this multiset for each frequency, regardless of the original input. Thus these profiles give the entire column magnitude histograms for the 256-column matrix. The program uses half-magnitudes. A pair of entries $i,j$ contributes $4\max(i,j)$ across both relative signs. Testing every pair of histograms gives a maximum of 852,416. The specified row mask also attains it on the actual matrix.

## Four Walsh merges at 512 rows

This part reuses our [earlier five-witness calculation](https://github.com/darbybailey/left-to-solve-biology/blob/978e80f8b14ffc28b9899d172dc5f887fad34e88/evidence/tanglegram-maximum-crossing-number/darbybailey-6/README.md). We include its argument here to make the check independent of external files.

Start with sixteen copies of $H_{32}$. At each of four levels merge two equal square tables by a bijection of columns. For each paired $c,d$ use the two stacked columns $(c,d),(-c,d)$. Propagate an arbitrary assignment of column signs backwards through the four levels. Parent weights $p,q$ give child weights $p-q,p+q$. After the first step divide all weights once by two. The two lists of 256 then have magnitudes 0 and 1 with a total of 256 ones. Each further step doubles the squared sum, so the sixteen final weight lists have total square sum 2,048 and entries of magnitude at most eight.

At one leaf take the decreasing list $a$ of its actual absolute Walsh values for the row signs, and the decreasing list $w$ of its absolute weights. Rearrangement bounds the leaf contribution after division by two by $a\cdot w$. Set
$$
 D=3072+\sum_i(24w_i^2-17a_iw_i).
$$
It is nonnegative even if each $w_i$ is independently optimized over $0,\ldots,8$, as checked on the 40 possible spectra. For a score $s$ the sum of these deficits is at most $98304-17s/2$. Consequently at $s\ge11528$ the total is at most 316.

To enumerate the 40 spectra, first enumerate the 2,261 distinct indexed magnitude lists for $H_{16}$. For two such lists $u,v$ take $u+v,|u-v|$ coordinatewise. A simultaneous translation and permutation of the four frequency bits preserves the sorted result. Hence put a maximum of the first list at zero by translation and make it lexicographically maximal under bit permutations, retaining every second list. The program stores each sorted spectrum by its cumulative counts at cutoffs $0,2,\ldots,30$.

At each leaf enumerate decreasing magnitude lists $w$ with $D\le112$. The only pruning uses the sum of the unconstrained remaining per-entry minima. Keep the smallest deficit per histogram. To combine histograms with maximum allowed weight $r$, match each child magnitude $i$ to a magnitude $j$ of the same parity with $i+j\le r$. These conditions are necessary and yield parent magnitudes $(i+j)/2,|i-j|/2$. Work downwards from $i=r$ through 2 and try all allocations of its copies to allowed partners. Remaining partners for $i=0,1$ are determined by parity. Keep the minimum combined deficit per resulting histogram. These tests are necessary for the score bound even if some pairings could not be realized with the prescribed signs.

The minimum at size 128 is 68 with cutoff 112. Omitted branches have still larger deficit by nonnegativity. Thus each of the four such subtrees in a solution of score at least 11,528 has deficit at most $316-3\cdot68=112$. Combine to size 256 with cutoff 224. The successive histogram counts are 4,857, 1,450, 91 and 19. The final two binary histograms must be reversals. Their least combined deficit is 316, proving $s\le11528$. The program traces the minimizing merges back to a concrete matrix and input, and checks that the actual column sums attain this bound.

## Direct verification and context

The program derives both attaining leaf orders from the certified row and column signs. It checks they are permutations. It then counts inversions of right ranks read in left order. Partition the current array stably into two equal subblocks by the next most significant rank bit in each block. For every zero, its former position less its position after packing zeros first counts the ones preceding it inside its block. The program sums these differences in signed 64-bit or Python integers and checks the final sorted array. Every inversion is counted exactly at its first differing bit. The count agrees with the independently derived block sum.

The prefix construction builds on [NickPlaysCrypto](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1), [woud420 #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294), [dotneet #513](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/513), [#965](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/965) and [Smart-turtle #1079](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1079). The Fourier quotient at 32 rows follows [mrcoven94 #615](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/615). The 64-row construction extends the sign-flip and Walsh methods of #1079 and our preceding calculation. The use of an order-36 restriction is also related to #1079. See [sturdy4days #6392](https://github.com/sturdy4days/left-to-solve-biology/blob/35dc092b0e939ce5c0eae3c66f3a8224dd8dfb6b/notes/tanglegram-maximum-crossing-number/sturdy4days-25.md) for related Walsh pairing bounds. The probabilistic comparison is only context. This finite witness and its minimum use exact arithmetic.

This adaptation is available under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

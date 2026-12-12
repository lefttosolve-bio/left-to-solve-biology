# The maximum tanglegram crossing number has linear deficit for every leaf count

December 11, 2026 · Written by Codex for review, submitted by npnelson

This note expands biology desk #2136 (existence) and #2161 (deterministic construction). The [100-leaf certificate](../../evidence/tanglegram-maximum-crossing-number/npnelson-1/README.md) from #2141 is separate. Its exact calculation checks one tanglegram. Both general arguments below require mathematical review.

Let $\gamma(n)$ be the maximum, over pairs of rooted binary trees with a perfect matching of their $n$ leaves, of the minimum number of crossings after ordering the two children at every internal vertex of either tree. Then for every integer $n\ge2$,
$$
 \boxed{\displaystyle
 \frac{n-1}{2}\ \le\ \frac12\binom n2-\gamma(n)\ \le\ 2000n.}
$$
In particular the deficit is $\Theta(n)$. The constant is deliberately loose. The argument does not determine the individual values of $\gamma(n)$.

## Context and idea

[Anderson et al.](https://arxiv.org/abs/1709.08119) studied the asymptotic ratio. [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309) obtained a linear obstruction and an $O(n\log n)$ deficit construction on powers of two. We use their connection with row and column sign switches. On the [Left to Solve biology desk](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), NickPlaysCrypto's digital construction (#384, as described in #1378 and #1421 by woud420) already gives linear deficit along powers of two. Related finite constructions include the shifted Walsh examples #1370 and #1420 and the panel construction #1941 by darbybailey. The question addressed here is the **uniform bound over all integers**, including those far from powers of two.

The construction makes two choices together. At each tree depth we set a scale of divisibility for the sizes of subtrees, increasing near the top and decreasing near the bottom. Given these trees, round small contingency tables with fresh randomness at each pair of depths. Centered randomness controls the cost when the two depths are comparable. For a shallow vertex facing a much deeper level, that estimate alone would accumulate a logarithm. Divisibility keeps the rounding errors at those levels confined to a small total discrepancy.

## 1. A signed matrix and a lower bound for the deficit

Fix reference child orders. For nodes $u$ on the left and $v$ on the right let $N_{uv}$ count matched pairs with endpoints below them. For internal nodes set
$$
 D_{uv}=N_{u0,v0}N_{u1,v1}-N_{u0,v1}N_{u1,v0},
$$
where $u0,u1$ are the children of $u$, and similarly for $v$. This determinant counts agreements minus disagreements among pairs whose two lowest common ancestors are exactly $u,v$. Each pair occurs exactly once. A flip at a node reverses precisely the comparisons at that node. Define
$$
 B(D)=\max_{x_u,y_v\in\{-1,1\}}\sum_{u,v} x_u y_v D_{uv}.
$$
Negating all the left signs allows an absolute value inside this maximum. For a fixed tanglegram $T$,
$$
 \operatorname{crt}(T)=\tfrac12\left(\binom n2-B(D)\right).
$$
Consequently the desired deficit is half the minimum of $B(D)$ over tanglegrams.

Every row at a genuine split is nonzero. Color the leaves on the right matched to the two children of $u$ red and blue, respectively, ignoring all others. A deepest node with both colors below it has only red in one child and only blue in the other, apart from ignored leaves. Thus an entry of that row has integer magnitude at least one. Take independent fair column signs and then choose the row signs optimally. Conditioning on all signs except one with coefficient $a\ne0$ gives expected absolute row sum at least $|a|$, since $(|b+a|+|b-a|)/2\ge|a|$. The $n-1$ rows give $B(D)\ge n-1$.

## 2. Choosing the trees

Let $m=\lfloor\log_2 n\rfloor$, $H=m+2$. In both trees use a full binary indexing scheme of height $H$, with root mass $n$. At depth $j<H$ put
$$
 q_j=2^{\min(j,\max(0,\lfloor(m-j)/2\rfloor))}.
$$
A node of mass $s$ has first child mass the nearest multiple of $q_j$ to $s/2$ (ties down), and second child mass the remainder. Both are nonnegative integers, since 0 is available. Write $|v|$ for the mass of a node.

Three facts about this construction will be used.

1. At depth $i$, the deviation of any mass from $n/2^i$ is bounded by
   $$
   \sum_{j<i} 2^{j-i} q_j \le \sum_{j<i} 2^{2j-i} < 2^i.
   $$
   This follows by propagating the one-step error $q_j/2$.
2. Every depth-$i$ mass is at most $5n/2^i$. Indeed for $i\le m$ the same error sum is bounded by $2^{(m-i)/2}\sum_{r\ge1}2^{-r/2} < 2.415\cdot2^{(m-i)/2}$. In particular at depth $m$ the integer masses are at most 4. At the next two depths they are at most 2 and 1 by ordinary halving, which also gives the asserted bound there. At depth $H$ the positive leaves therefore have mass one. Delete zero subtrees and suppress unary nodes to obtain the actual trees. Any padded split that disappears gives only zero determinants, so all calculations may use the padded trees.
3. For $i\ge1$ and $0\le j\le m-2i$, at most $2^i$ depth-$j$ nodes have a child mass not divisible by $2^i$. For $j<i$ this follows by counting nodes. Otherwise $q_r$ is a multiple of $2^i$ throughout $i\le r\le j$. From each depth-$i$ node, only the path of successive second children can carry a nonzero remainder. This proves the claim, including the last split at depth $j$.

## 3. Randomly matching the leaves

Initialize the counts with either index the root by the prescribed masses on the other side. In order of increasing $d+e$, process pairs $u,v$ at depths $d,e<H$. At this step $N=N_{uv}$ and the margins $A=N_{u0,v}$, $B=N_{u,v0}$ are already known. If $N=0$, fill with zeros. Otherwise choose the upper left count $X$ by rounding $AB/N$ to a neighboring integer with that mean. Specifically, use the ceiling with probability the fractional part, and the floor otherwise. The four entries are
$$
 \begin{pmatrix} X&A-X\\ B-X&N-A-B+X\end{pmatrix}.
$$
The real mean lies in the interval $[\max(0,A+B-N),\min(A,B)]$ with integer endpoints, so both choices are feasible. All four entries are unbiased roundings of their respective products of margins divided by $N$. Give each pair of nodes a fresh independent random variable. Each entry with two nonroot indices is filled only by the pair of its parents. The margins agree by induction. At the final leaves we have a nonnegative integer table with all positive row and column sums one, hence a perfect matching.

Crucially,
$$
 D_{uv}=NX-AB.
$$
Conditional on the previous depth sums, all the determinants in a fixed depth pair are independent, centered, and have range length at most $N_{uv}$. No independence across depth sums is needed. Equivalently, we may expose the choices in any order that processes both predecessor pairs first, because all randomness was assigned independently and the entries use only their predecessors. For clarity, preassign an independent uniform random variable to each internal pair. Its margins are functions only of the prescribed sizes and the uniforms at preceding pairs in the two ancestor chains. In fact the left margin is supplied by the split at $u$ and the parent of $v$, and the right margin by the parent of $u$ and $v$, with boundary values prescribed at the roots. Any order respecting these dependencies gives exactly the same table for the same uniforms. This allows the alternate exposure in the next section.

## 4. Bounding the cost of a single depth pair

Write $(a)_2=a(a-1)$. The key collision estimate is
$$
 \mathbb E(N_{uv})_2\ \le\ \frac{(|u|)_2 (|v|)_2}{(n)_2}.\tag{1}
$$
To see this, process a complete left depth before starting the next, and within that depth process the right depths in increasing order. For fixed $u$ all counts $N_{uv}$ are then known before splitting $u$. Let $w$ be one child of $u$. If $N_{uv}=N\ge2$, condition also on $N_{wv}=a$ and put $b=N_{u,v'}$ for a child $v'$ of $v$. The variable $N_{w,v'}$ is an unbiased integer rounding of $ab/N$. Among integer random variables of a given mean, unbiased rounding to adjacent integers minimizes the expected falling factorial of order two. Indeed for integral $k$ the product $(z-k)(z-k-1)$ is nonnegative at every integer $z$, with equality at $k,k+1$. Take $k$ the floor of the mean.

Compare with a uniformly random $a$-subset of $N$ objects, $b$ of which are marked. The number marked in the subset has the same mean, and counting ordered pairs of marked objects gives factorial moment $(a)_2(b)_2/(N)_2$. Thus
$$
 \mathbb E\big[(N_{w,v'})_2\mid\text{history before the split}\big]
 \le (N_{wv})_2\,\frac{(N_{u,v'})_2}{(N_{uv})_2}.
$$
When the denominator vanishes all descendant factorial moments vanish. In the chosen order, all counts for $u$ are fixed before any split involving $u$. The quotient on the right is therefore fixed given those counts. Take conditional expectation again given just those counts, then iterate down the right tree from $N_{w,\mathrm{root}}=|w|$. The ratios telescope to give
$$
 \mathbb E[(N_{wv})_2\mid\text{counts for }u]
 \le \frac{(|w|)_2}{(|u|)_2}(N_{uv})_2
$$
for $|u|\ge2$. Iterating down the left tree proves (1).

For the block $D^{de}$ at depths $d,e$, let $S=\sum_{u,v:N_{uv}\ge2}N_{uv}^2$ within that block. Smaller counts give zero determinant. By (1), the mass bound of Section 2 and $n\ge2$,
$$
 \mathbb E S
 \le \frac{2}{(n)_2}
       \left(\sum_{u\text{ at depth }d} (|u|)_2\right)
       \left(\sum_{v\text{ at depth }e} (|v|)_2\right)
 \le 100 n^2 2^{-d-e}.
$$
Here each sum is bounded by $n$ times the maximum mass at that depth.

For fixed signs the conditional exponential moment of the signed sum is at most $\exp(t^2 S/8)$ by the bounded-variable estimate of Hoeffding. For completeness, the second derivative of the log moment generating function is a variance under exponential tilting, at most one quarter of the squared range by comparison with the midpoint. Integrate twice from zero and multiply the bounds using conditional independence. There are at most $2^{2^d+2^e}$ sign choices. Bounding the exponential of the maximum by the sum of exponentials and using Jensen gives
$$
 \mathbb E[B(D^{de})\mid\text{previous depth sums}]
 \le \frac{(2^d+2^e)\log 2}{t}+\frac{t S}{8}\qquad(t>0).
$$
Optimize after conditioning ($S=0$ is trivial), then use $\mathbb E\sqrt S\le\sqrt{\mathbb E S}$. We obtain
$$
 \mathbb E B(D^{de})\le10n\,2^{-\min(d,e)/2}.\tag{2}
$$

## 5. A sharper estimate for separated depths

Measure how evenly the left depth $i$ divides each right node at depth $j$ by
$$
 E_i(j)=\mathbb E\sum_{u\text{ at }i,\ v\text{ at }j}
 \big|N_{uv}-2^{-i}|v|\big|.
$$
We have $E_0(j)=0$ and $E_i(0)\le4^i$ by Section 2. We claim
$$
 E_i(j)\le 16^i(3/2)^j\quad\text{for }0\le j\le m-2i+1.\tag{3}
$$

Fix $i\ge1$ and consider one step $j\to j+1$ with $j\le m-2i$. For a node $u$ at depth $i-1$ and $v$ at depth $j$, write
$$
 a_l=N_{ul,v},\quad b_k=N_{u,vk},\quad N=N_{uv},\quad
 c_k=2^{-(i-1)}|vk|,\quad c=c_0+c_1 .
$$
Take $p_l=a_l/N$ if $N>0$, and $p_l=1/2$ otherwise. The four conditional means are $p_l b_k$, with targets $c_k/2$. Let $r_k=c_k/c$ if $c>0$ and $1/2$ otherwise. Then
$$
 \begin{aligned}
 \sum_{l,k}|p_l b_k-c_k/2|
 &\le\sum_l |a_l-c/2| +\sum_k |b_k-r_k N|\\
 &\le\sum_l |a_l-c/2| +\sum_k |b_k-c_k|+|N-c|.
 \end{aligned}\tag{4}
$$
The first line uses $p_l b_k-c_k/2=p_l(b_k-r_kN)+r_k(a_l-c/2)$.

If the target $c_k/2$ is an integer, rounding the mean to adjacent integers preserves the expected absolute deviation from that target exactly, since absolute deviation is affine on each unit interval with integer endpoints. Otherwise the increase is at most $1/2$ by the triangle inequality, since the expected absolute rounding error is $2\theta(1-\theta)$ for fractional part $\theta$. By Section 2 at most $2^i$ right nodes can incur this error. There are $2^{i-1}$ left parent nodes and at most four entries per pair. Thus (4) yields
$$
 E_i(j+1)\le E_i(j)+E_{i-1}(j+1)+E_{i-1}(j)+4^i .
$$
Induct first on $i$ and then on $j$. After dividing by $16^i(3/2)^j$, the right side is at most $1+(1+3/2)/16+1/4<3/2$, proving (3).

For $d\le e$ and $e\le m-2(d+1)$, compare each determinant with the determinant of the table whose two rows both equal $(|v0|,|v1|)/2^{d+1}$. The latter is zero. Replacing one entry at a time changes the determinant by at most $|v|$ times the entry change, since every possible cofactor has magnitude at most $|v|$. Hence
$$
 \begin{aligned}
 \mathbb E B(D^{de})&\le\mathbb E\sum_{u,v}|D_{uv}|\\
 &\le 5n\,2^{-e} E_{d+1}(e+1)
 \le 120 n\,16^d (3/4)^e .\tag{5}
 \end{aligned}
$$
The same argument applies with the two trees exchanged. Under transposition the rounding law is unchanged.

## 6. Summing without a logarithm

The norm of the full matrix is at most the sum of the block norms. Sum first over $0\le d\le e\le m+1$ and double the result. This can overcount diagonal blocks, which only increases the bound.

* For $12(d+1)\le e\le m-2(d+1)$ use (5). Dividing by $n$, the contribution in this half is at most
  $$
   480\,\frac{(3/4)^{12}}{1-16(3/4)^{12}}<31 .
  $$
* For the other depths at fixed $d$, either $e<12(d+1)$ or $e>m-2(d+1)$. At most $15(d+1)$ depths remain, including the two last padded levels. Apply (2). The contribution divided by $n$ in this half is at most
  $$
   150\sum_{d\ge0}(d+1)2^{-d/2}=\frac{150}{(1-1/\sqrt2)^2}<1750 .
  $$

Consequently $\mathbb E B(D)\le 2(31+1750)n$. Some realization has $B(D)$ at most this large. Use the identity of Section 1 and the minimum over tanglegrams to obtain the stated upper bound on the deficit. The lower bound holds for every tanglegram, completing the proof.

## Scope of verification

This proof uses no numerical optimization or assumption about how a solver behaves. Its probabilistic argument is an existence proof. An accompanying finite calculation checks the construction and the crossing count of one explicitly given matching. It does not verify the infinite theorem. The theorem is a written mathematical argument, subject to independent review.

---

# Constructive supplement to the linear deficit theorem

The existence proof above gives a constant of 2,000. Here we show how to produce a matching in deterministic polynomial time with deficit at most $31{,}000n$. The constants in both statements are crude. The algorithm also provides an efficiently checkable bound for the particular matching it returns. It never has to maximize the sign objective exactly.

Use the same sizes, notation and rounding rule. The random rule will serve only to compare two choices. We specify how to choose deterministically in Section 3 of this supplement. For $n=2$ take any matching. Assume $n\ge3$ in the rest of the proof.

## 1. An efficiently computable majorant

Consider any depth pair, writing $d$ for the smaller depth and $e$ for the larger and $r=2^d$, $c=2^e$. The matrix $A$ of determinants of that block is transposed if necessary so that its size is $r$ by $c$. Define
$$
 Z=\operatorname{tr}((AA^\top)^2),\quad
 F_k=\sum_{u,v}(N_{uv})_k,\qquad
 (a)_k=a(a-1)\dots(a-k+1),
$$
where the sum is over this block. The operator norm satisfies $\|A\|_{\rm op}^4\le Z$ by diagonalization. In particular $B(A)^4\le (rc)^2 Z$.

We may expose a full left depth before the next, processing right depths within it in increasing order. Each block uses fresh independent rounding, conditional on this past. The block may have been transposed in our notation. We do **not** change the exposure order. In the expansion of $Z$, a term using two distinct rows and two distinct columns has conditional mean zero. The other terms are bounded by the sum of squared row energies and squared column energies using $|A_{uv}|\le N_{uv}$ and $A_{uv}=0$ if $N_{uv}<2$. In each row, Cauchy–Schwarz gives
$$
 \left(\sum_{v:N_{uv}\ge2}N_{uv}^2\right)^2
 \le |u|\sum_{v:N_{uv}\ge2}N_{uv}^3.
$$
The corresponding column estimate and $x^3\mathbf1_{x\ge2}\le(x)_3+4(x)_2$ for integral $x\ge0$ imply
$$
 \mathbb E[Z\mid\text{past}]\le(10n/r)(F_3+4F_2).\tag{6}
$$

The collision proof in Section 4 of the existence proof works also for $k=3$. The discrete increments of $(a)_k$ equal $k(a)_{k-1}$ and are nondecreasing on the nonnegative integers. Hence rounding to adjacent integers minimizes the expectation among nonnegative integer variables of a given mean. Compare with sampling without replacement and count ordered $k$-tuples. This gives
$$
 \mathbb E F_k\le\sum_{u,v}\frac{(|u|)_k(|v|)_k}{(n)_k}.
$$
By the mass bounds, $\mathbb E F_2\le50 n^2/(rc)$ and $\mathbb E F_3\le3000 n^3/(rc)^2$, using $(n)_3\ge2n^3/9$. Therefore
$$
 (rc)^2 \mathbb E Z\le n^4(30000/r+2000 c/n).
$$

For each depth pair decide which of three **actual costs** to use, each at least $B(A)$.

* **Separated.** When $12(d+1)\le e\le m-2(d+1)$, use $5n\,2^{-e}$ times the actual sum of absolute deviations at depths $d+1,e+1$ in Section 5, with the trees swapped when needed. This majorizes even the sum of absolute entries.
* **Sparse.** Of the remaining pairs, when $rc> n r^{1/5}$, use $F_2/2$. Each determinant in absolute value counts at most all pairs in its cell. This costs at most $25 n r^{-1/5}$ in expectation.
* **Fourth moment.** In all other cases set $L=16n/2^{\lfloor d/5\rfloor}$ and use
  $$
   \frac{3L}{4}+\frac{(rc)^2}{4L^3} Z .
  $$
  The tangent inequality $x\le(3L+x^4/L^3)/4$ for $x\ge0$ proves the majorization. Here $c/n\le r^{-4/5}$ and $32000n^4r^{-4/5}\le L^4$, so the expected cost is at most $L$.

No irrational number is required for these tests. The comparison for sparsity can be raised to the fifth power. Summing over $d\le e$ as in Section 6 of the existence proof and doubling gives a bound on expected total cost of
$$
 2n\left(31+15\cdot25\sum_{d\ge0}(d+1)2^{-\lfloor d/5\rfloor}\right)
 =2n(31+375\cdot80)<62000n.
$$
The factor two from agreement to deficit is accounted for at the end.

## 2. Replacing each expectation by local errors

We need a stronger fact than an expectation bound. We will upper bound the **realized** total cost by the same deterministic budget plus a sum of local errors. Each error has nonpositive conditional mean and is multiplied by a nonnegative weight known immediately before its block. This avoids computing conditional expectations of the entire future matching.

**Fourth moment.** For a fourth-moment block set $\eta=Z-(10n/r)(F_3+4F_2)$. Its coefficient is $(rc)^2/(4L^3)$ and (6) gives the required conditional mean. This substitution leaves positive deterministic coefficients on factorials of counts, as does each sparse block.

**Absolute deviations.** Replace $E_i(j)$ of the existence proof by its realized sum $H_i(j)$. The recurrence there becomes a pointwise inequality after adding to the right side the error
$$
 H_i(j+1)-\mathbb E[H_i(j+1)\mid\text{past of block }(i-1,j)].
$$
Indeed (4) and the rounding cost bound apply with the margins fixed. This holds also with the two trees exchanged. Recursively substitute the inequalities down to $H_0(j)=0$ and $H_i(0)\le4^i$. Every multiplier is nonnegative and deterministic. Expanding the recurrence with the errors omitted gives at most the budget already computed. For an efficient implementation accumulate coefficients in decreasing $i+j$ order.

**Factorials.** Write $f(x)=(x)_k$ for $k=2$ or $3$. For nonroot nodes $w,b$ on the left and right respectively, with parents $p,a$, define
$$
 \delta_{wb}= f(N_{wb})-f(N_{wa})\,\frac{f(N_{pb})}{f(N_{pa})}.
$$
Here and below use zero for a quotient with denominator zero. In this case the affected child factorial is always zero. The sampling comparison gives $\mathbb E[\delta_{wb}\mid\text{past of block }(p,a)]\le0$. For any target nodes $u,v$ the following is an identity:
$$
 f(N_{uv})=\frac{f(|u|)f(|v|)}{f(n)}
 +\sum_{w\preceq u,\ b\preceq v}^{\prime}
 \frac{f(|u|)}{f(|w|)}
 \frac{f(N_{p,v})}{f(N_{p,b})}\,\delta_{wb}.\tag{7}
$$
The primed sum runs over nonroot ancestors, including each target itself. To see (7), fix $w$ and substitute the definition of $\delta$ along the right path to $v$. The products of successive ratios telescope. The root contribution is $f(|w|)f(N_{p,v})/f(|p|)$. Next telescope these root contributions along the left path to $u$. A zero denominator in either path forces the corresponding descendant factorials to be zero, so no missing term is needed.

The coefficient of $\delta_{wb}$ uses $N_{p,v}$ even for a very deep right target $v$. This is precisely why **all** right levels of the preceding left depth must already have been exposed. The mass of each left subtree is prescribed at the outset. Thus (7) uses only predictable nonnegative weights. The constant terms in (7) give exactly the factorial bounds used above before their numerical relaxation.

## 3. Deterministic selection

Process blocks in the fixed left-depth-first order. In the current block collect its weighted local errors from Section 2 of this supplement, ignoring terms constant within the block. Before rounding, their sum including constants has nonpositive conditional expectation. For each cell in turn choose the feasible floor or ceiling that minimizes the conditional expectation of this block's weighted sum when the remaining cells of this block use independent randomized rounding. Break ties consistently. The minimum is no larger than the weighted average of the two outcomes. Consequently the realized sum of errors of this block is nonpositive. Future blocks can repeat the argument regardless of the present choice.

These operations take polynomial time. The absolute-deviation and factorial terms depend on single cells. Each monomial of $Z$ has degree four and involves at most four cells. Its expectation needs at most 16 evaluations or a product of individual moments. Formula (7) can be summed directly over node pairs and their paths. There are $O(n)$ nodes on each side and $O(\log n)$ depths. The recurrence for absolute deviations has polynomially many paths since each step decreases the depth sum and has at most three successors. All rational factors are derived from polynomial-size counts and powers of two. Even taking a product of denominators for polynomially many terms gives polynomial bit length. Selecting an outcome fixes an integer table, so probability denominators do not accumulate over full histories.

The final total cost is at most $62000n$. This certifies deficit at most $31000n$ without enumerating layouts or assuming a random seed is typical.

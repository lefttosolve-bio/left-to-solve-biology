# A 16-strategy partnership game with exactly 572 stable strategies

**Contributors** • [eereer](https://github.com/eereer) and OpenAI Codex (GPT-6). Codex searched for the matrix, wrote the exact census and perturbation proof, and ran the local checks.

For the [finite-dimensional target](https://lefttosolve.com/biology/p/max-number-of-ess), the symmetric integer matrix in `run.py` has exactly **572** evolutionarily stable strategies (ESSs). Consequently **U₁₆ ≥ 572**. Each support has size seven. The singleton interval in `claim.json` counts this one game. The maximum over all games of order 16 remains open. The comparison $572^{24}<15120^{16}$ puts this example below the catalog's asymptotic benchmark.

All entries are between 1 and 9,957,127. **Every symmetric real perturbation with entries in [−1, 1] preserves all 572 supports.** For example, independently choosing −1, 0 or 1 on and above the diagonal and reflecting across it gives $3^{136}$ labeled integer games with at least 572 ESSs each. The exact census is for the central matrix only.

## Reproduction

Run `python3 -IB run.py` with Python 3.12 and its standard library. The only input is the matrix in the file. The program computes the interval from scratch. It reconstructs the supports, checks margins and verifies the perturbation inequalities with arbitrary-precision integers. Every division must have zero remainder. Checks remain enabled under Python optimization.

`object.json` provides the same matrix and the 572 masks for an independent rational check. From the root of the biology repository run

```sh
python3 -IB tools/biology_verify.py evidence/max-number-of-ess/eereer-1 problems/max-number-of-ess.json
```

Bit $i$ of a mask indicates strategy $i$, numbered 0 through 15. The object checker establishes a lower bound from the listed supports. The exhaustive calculation and perturbation proof are separate parts of `run.py`.

## How this extends the earlier example

[Table 2 of Bomze, Schachinger and Ullrich](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf) gives 536 at order 16. I used the integer matrix and support data from [mrcoven94's PR #893](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), [revision 496625d](https://github.com/mrcoven94/left-to-solve-biology/blob/496625d122b1321cb444c1ef9a58b6a31903efb8/evidence/max-number-of-ess/mrcoven94-17/run.py). I independently counted 570 ESSs for that matrix. Its construction builds on woud420-5. The new game keeps 566 supports and changes precisely the ten extensions of $T=\{0,2,3,6,10,12\}$, mask 5197.

| Change | Extra strategy in $T\cup\{j\}$ | Masks |
| --- | --- | --- |
| Remove | 9, 11, 14, 15 | 5709, 7245, 21581, 37965 |
| Add | 1, 4, 5, 7, 8, 13 | 5199, 5213, 5229, 5325, 5453, 13389 |

For discovery, I used the six strongly negative eigenvalues of the old game projected to the sum-zero subspace to initialize a section of the simplex. I screened changes to six-element sets and fitted the signs of the section's minors. I then adjusted a six-row constraint matrix $G$ and a symmetric reward $R$ by damped least squares, penalizing small active weights and outside gaps. Normalizing gap residuals by the length of their feasible direction helped distinguish the promising change. For finite payoffs $R-M G^T G$, I decreased the penalty in stages, refitting against the actual stationarity systems and their sensitivity to payoff changes. A positive rescaling, a constant shift and rounding produced the displayed matrix. The search used Python, NumPy and SciPy with Codex (GPT-6). Floating-point search contributes no premise to either verification.

## Exhaustive integer count

Write $c=1+\max A_{ij}$, $J=\mathbf1\mathbf1^T$ and $B=cJ-A$. On the simplex, maximizing $x^TAx$ is equivalent to minimizing $x^TBx$. Let $S$ be a nonempty support. In formulas on this face use $B_S=B_{SS}$.

At a strict local minimum, stationarity gives $B_S x=\lambda\mathbf1$ with $\lambda=x^TB_S x>0$ because every entry of $B$ is positive. The quadratic form of $B_S$ must be positive definite on the sum-zero space. Indeed, both directions of a short tangent line are feasible on the face, and a zero or negative quadratic term would preclude a strict minimum. Every vector on the face's coordinate space decomposes as $a x+u$ with $\mathbf1^Tu=0$. Its quadratic form is $a^2\lambda+u^TB_Su$ because the cross term vanishes. Thus **$B_S$ must be positive definite**.

The recursion adds indices in increasing order. At each prefix it eliminates the chosen columns of $[B\mid\mathbf1]$ by fraction-free elimination. Each remaining entry is the bordered minor on the chosen prefix and the indicated extra row and column. This follows by induction from the determinant identity for a two-row and two-column extension, dividing by the previous leading determinant (initially 1). In particular the new pivot is the determinant of the new principal block. A nonpositive pivot rules out that block and every superset, since a principal submatrix of a positive definite matrix is positive definite. If the last index is $j$, exactly $2^{15-j}$ supports have that prefix. The code accounts for all $2^{16}-1=65535$ nonempty supports, including pruned branches.

For a surviving block, Sylvester's criterion gives positive definiteness. Back substitution solves

$$B_S w = D\mathbf1,\qquad D=\det B_S.$$

Cramer's rule gives integral $w$. Nonpositive entries exclude the proposed support. Otherwise $x=w/s$, where $s=\mathbf1^Tw$, is the unique possible point and $\lambda=D/s$. For each outside index $j$ put $g_j=B_{jS}x-\lambda$. A negative gap gives a feasible descent direction. The program stops on any unresolved zero gap after the negative gaps have been excluded. All remaining candidates have strict gaps.

Positive tangent curvature and strict outside gaps suffice. On the face, strict convexity gives a strict minimum at $x$. Write a nearby point with outside mass $t>0$ as $(1-t)p+tq$ for $p$ on the face and $q$ supported outside. The derivative of the quadratic at $t=0$ is $2(q^TBp-p^TBp)$. It is uniformly positive for $p$ near $x$ by the finite gap bounds. The quadratic coefficient is uniformly bounded on the product of the two simplices. Hence sufficiently small positive outside mass strictly raises the value. Each counted support therefore gives exactly one ESS. The program also checks $\min_{i\in S}x_i>29/10000$ and $g_j>11/4$.

## Uniform perturbation certificate

Fix a counted support and put $k=7$. Let $L$ have columns $e_i-e_b$ for $i\in S$ except the last index $b$. Define

$$H=L^TB_S L,\qquad Q=L H^{-1}L^T.$$

The program verifies an integer inverse identity $H Y=d I$ with $d>0$, then forms $q=dQ$ by adding the balancing row and column. Put $r_i=\sum_h |Q_{ih}|$. For every support it checks the following by cross multiplication.

$$k r_i < 1,\qquad r_i<x_i,\qquad 1+\|x^T+B_{jS}Q\|_1<g_j\quad(j\notin S).$$

For a symmetric perturbation $F$ with $|F_{ij}|\le1$, the new minimization matrix is $B-F$. Set $E=F_{SS}$. Along $B_S-tE$ for $0\le t\le1$ the tangent Hessian stays positive definite. If it became singular there would be a nonzero tangent vector $v$ with $L^T(B_S-tE)v=0$. Since $QB_Sv=v$ on the tangent space, $v=tQEv$. This contradicts $\|QE\|_\infty\le k\max_i r_i<1$ for the maximum absolute row sum norm.

Thus there is a continuous family of unique stationary points $x_t$ on the affine face. Subtracting the stationarity equations and applying $Q$ gives $x_t-x=tQEx_t$. Up to and including a first zero coordinate, $x_t$ is a probability vector, so $|(x_t-x)_i|\le r_i<x_i$. This excludes such a zero. Multiplication of the perturbed stationarity equation by $x^T$ gives $\lambda_t=\lambda-tx^T E x_t$. The new outside gap therefore equals

$$g_j+t(x^T+B_{jS}Q)E x_t-tF_{jS}x_t.$$

It stays positive by the last checked inequality. The same strict-minimum argument applies throughout the box. Further supports in perturbed games are allowed by this lower bound.

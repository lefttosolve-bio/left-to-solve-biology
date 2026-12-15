# Two weighted rectangular games and four dimension-specific ESS bounds

For the [symmetric game problem](https://lefttosolve.com/biology/p/max-number-of-ess), the following counts are exact for the **particular matrices** constructed here. They bound the unrestricted maxima from below.

| Strategies | Catalog lower bound | This construction |
| ---: | ---: | ---: |
| 16 | 536 | 540 |
| 17 | 784 | 804 |
| 22 | 6,300 | 6,480 |
| 23 | 9,060 | 9,360 |

The last line encloses $U_{23}$ in $[9360,1352078]$. The upper bound is $\binom{23}{11}$ by the support antichain property in the problem. The 23-strategy result also exceeds the 9,252 from [PR 183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183). These are improvements on the secondary target. No improvement to the asymptotic rate is claimed.

## Construction

All indices start at zero. The symmetric integer payoff matrix is $A=-Q$, so maximize payoff by minimizing cost. Start with a three-row grid with $m$ columns, index $3j+i$ for row $i$ and column $j$. Let $x$ denote cell masses, $R$ their three row totals, $L$ the column totals and $y$ the masses on extra strategies. The cost is

$$a\|R\|^2+b\|L\|^2-\|x\|^2+2y^T C R+y^T D y.$$

The extra strategies interact with whole rows. They can favor one row and penalize another independently of the column. Varying these interactions preserves the column symmetry while changing which subsets can coexist. The small entries below were obtained by numerical search over these interactions followed by integer rounding and exact testing.

| Grid | $a$ | $b$ | Rows of $C$ | Rows of $D$ |
| --- | ---: | ---: | --- | --- |
| 3 by 5 | 64 | 47 | (-22,107,7) | (173) |
| 3 by 6 | 17 | 76 | (11,-3,-5), (-7,9,4) | (99,78), (78,88) |

The first matrix has 16 strategies. The second has 20, including the extra strategies 18 and 19. Its 2,700 maxima serve as a starting point only. [Desk candidate 2166](https://github.com/woud420/left-to-solve-biology/tree/15c5117a8995e36283180f9426f3f036c47c7a93/evidence/max-number-of-ess/woud420-1) already reports 3,000 at 20 by a signed-column construction.

## Why the base counts are exact

For nonnegative masses write $u=\sum x$ and $v=\sum y$. The grid part is at least $(a/3+b/m-1)u^2$ by Cauchy–Schwarz and $\|x\|^2\le u^2$. The two full costs are therefore bounded below respectively by

$$29u^2-44uv+173v^2,\qquad 17u^2-14uv+78v^2.$$

Both are positive for nonzero masses. At a strict local minimum $p$ on support $S$, all active costs equal $c=p^T Qp>0$. The quadratic form on the sum-zero subspace of that face must be positive definite, since a zero direction gives a constant segment and a negative direction gives descent. Every vector on $S$ is a multiple of $p$ plus a sum-zero vector. Their cross term vanishes, so $Q_{SS}$ itself must be positive definite.

The program checks the successive leading minors by fraction-free Gaussian elimination. The pivot at each step is the corresponding leading determinant by the Bareiss identity. A nonpositive pivot excludes the support. Otherwise the only possible stationary point is proportional to $Q_{SS}^{-1}\mathbf 1$. With $d=\det Q_{SS}$ the program recovers the integral vector $z=dQ_{SS}^{-1}\mathbf 1$ by back substitution. It rejects any nonpositive coordinate and checks the equalities on the support directly. The normalized point is $p=z/\sum z$ on $S$ and zero elsewhere. The common payoff is $-d/\sum z$.

An inactive cost below $d$ against $z$ gives an improving direction, so such a candidate is rejected. Among the remaining candidates the checker requires every inactive cost strictly above $d$. An unresolved tie aborts the run. These strict inequalities and positive definiteness suffice. Indeed, moving mass $t$ off the face gives a first-order cost increase at least a positive constant times $t$, while quadratic terms involving inactive coordinates are bounded by a constant times $t$ times the perturbation norm. The quadratic term on the active coordinates is positive for a nonzero active perturbation.

`exhaust` covers all nonempty supports up to ordinary column permutations. A column has a three-bit mask, including zero for an empty column. Sort these masks and independently choose the extra strategies. This leaves $2\binom{12}{5}-1=1583$ and $4\binom{13}{6}-1=6863$ cases. The checker compares the entire surviving sets against the two template lists. Unscrambling the column permutations gives 540 and 2,700 distinct labelled supports.

## Adding mutually exclusive alternatives

Give a parent strategy several versions. Keep all costs between different families, keep each diagonal entry, and charge one extra unit between distinct versions of the same parent. Thus the new cost equals the cost of the aggregated masses plus twice the sum of pairwise products within each family. At a local minimum no two versions of one parent can be active, since transferring mass between them has strictly negative second derivative. On a face selecting one representative per family the original cost is recovered. Every new strict local minimum must project to an original one. Conversely each original minimum lifts by any choice of one version per active parent. An unused version of an active parent has strictly higher cost by the mass of that parent. All other inactive inequalities are inherited.

In particular with $k_i$ copies **in addition** to each original strategy, the count is

$$\sum_{\text{base supports }S}\ \prod_{i\in S}(1+k_i).$$

* Copy strategy 0 of the small game. It occurs in 264 supports, giving $540+264=804$.
* Copy 18 and 19 of the larger game. Exactly 2,160 supports use one of them and 540 use both. This gives $2160\cdot2+540\cdot4=6480$.
* Also copy strategy 2. Of the preceding 6,480 supports, 2,880 use it, giving $6480+2880=9360$.

`best_split` expands the product by counting supports containing each selected subset of parents. It maximizes over all multisets of the prescribed number of added copies, even repeated parents. Repeated indices in a chosen subset contribute zero, as the underlying supports are sets. The three choices above are optimal within their respective base games and copy budgets. This restricted optimality makes no assertion about other matrices.

## Reproduction and context

Run `python3 -I run.py` under Python 3.12 with assertions enabled. In addition to the exhaustive base classification, the verifier generates every claimed labelled support in memory, deduplicates it, and independently tests it against the actual matrix of that dimension. All divisions must be exact. There is no floating-point tolerance, dependency, data file or network access.

The rectangular starting point is inspired by [PR 53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The multiplicative counting principle is related to the substitution construction in [Bomze, Schachinger and Ullrich, Corollary 8 and Tables 1–2](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf). The contributions here are the two specific weighted games with extra strategies, their complete counts, and the optimized choices yielding the four bounds. The result concerns an abstract model.

# A 54-strategy symmetric integer game with exactly 3,028,564,896 ESSs

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), the main result is
$$
U(A_{54})=3{,}028{,}564{,}896,\qquad
1.498229902868<U(A_{54})^{1/54}<1.498229902869.
$$

The printed interval is for **$U(A_{54})$**. I also give an independent 57-strategy game. Both counts are exact for the specified matrices and give lower bounds on the corresponding unknown maxima $U_n$. In a partnership game the ESSs are the strict local maxima of the quadratic payoff on the simplex.

| Order | Exact $N=U(A_n)$ | Previous block | Gain | Strict rate interval for $N^{1/n}$ |
|---:|---:|---:|---:|---|
| 54 | 3,028,564,896 | 3,002,782,560 | 25,782,336 | (1.498229902868, 1.498229902869) |
| 57 | 10,179,293,108 | 10,167,803,988 | 11,489,120 | (1.498214491003, 1.498214491004) |

The verifier checks both intervals by integer powering, as well as $N^{24}>15120^n$ and $N^{57}>10167803988^n$ for both games. Here $15120$ is the order-24 benchmark. The 54-strategy game has the larger rate. The direct sum argument below yields
$$
\gamma\ge U(A_{54})^{1/54}>1.498229902868.
$$

The comparison uses the 57-strategy constituent of [PR 1104](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1104) and the 54-strategy constituent of [PR 1063](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1063). The latter combines two copies of the same block. See also [PR 1058](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1058) and [PR 1060](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1060). I used the layouts of PRs 1063 and 1104 and their published parameters to initialize the search. The underlying five-row constructions include [PR 993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and [PR 998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998). The new ingredients here are a single shifted column margin in each layout, the two parameter sets and the search by weighted exchanges of signed inequalities.

## Reproduction

Run `python3.12 -I run.py` with assertions enabled. Only the standard library is needed. The verifier processes every feasible labeled placement of the four split columns, separating the possible positions of the shifted column. It counts all remaining completions by exact coefficient extraction. The arguments below certify stationarity, strict inactive inequalities and negative tangent curvature for every member of each class. As an additional check, it directly solves one concrete support per row tree for each game. The complete ordered lists of supports are lazy generators. The verifier does not iterate over billions of masks individually.

### Checking any single support

Run the following from the directory containing `run.py`. All row, column and strategy indices start at zero. Use exact integer or rational arithmetic throughout. Floating point is unsuitable for the large cancellations in these matrices.

```python
from runpy import run_path
r = run_path("run.py")
n = 54
params = r["PARAMETERS"][n]
cert = r["build"](**params)
I = next(cert.support_list())
a, D = cert.verify(cert.matrix(), I)
assert min(a) > 0 and sum(a) == D
```

One can set `n = 57` or supply any candidate support as a tuple `I` of distinct strategy indices. The returned integers give $p_{I_j}=a_j/D$, with zero mass elsewhere. The corresponding vector in the proof is $x=Sp$. To check this independently, use the columns of $J$ given by subtracting the last active coordinate vector $e$ from the others. Solve $(-J^TA_{II}J)t=J^TA_{II}e$ and set $p_I=e+Jt$. Test the leading minors of $-J^TA_{II}J$, positivity of $p_I$, equality of all active payoffs and strict inequality at every other strategy. The method `cert.verify` implements this separate test directly on the matrix.

## Matrices

Use five rows numbered 0 to 4 and $w=n/3$ labeled columns numbered from zero. The masks, singleton quotas and offsets $(m,q,d)$ are as follows.

| $n$ | $m$ | $q$ | $d$ |
|---:|---|---|---|
| 54 | `7,7,13,13,14,14,14,21,21,22,22,25,25,26,26,26,26,28` | `2,3,3,3,3` | `-1112,162,596,598,-252` |
| 57 | `7,13,14,14,19,21,22,22,25,25,25,25,26,26,26,7,13,14,21` | `3,3,3,3,3` | `-573,-3060,-5557,4435,4746` |

Retain cell $(i,c)$ when bit $i$ in $m_c$ is set. Number the strategies by increasing $5c+i$. Each column retains three rows. Each tuple in `data` gives the three $h^c_{ij}$ in lexicographic order of retained pairs $i<j$, then the three $u^c_i$ in increasing row order. Set $L=10^{13}$ and $T=10^{70}$. Give column $t$ the target $B_t=L+4s_t$, where all $s_t=0$ except $s_1=8$ at order 54 or $s_4=9$ at order 57. Set $S=\sum_t B_t$. The incidence tree will have $r=w+4$ occupied cells.

Let $C$ be the unsigned incidence matrix, with one row per row node and one per column node. The target $b$ has row entries $q_i L+4L/5-4d_i$ and column entries $B_t$. Since $\sum d_i=-\sum s_t$ and $\sum q_i=w-4$, each side sums to $S$. For distinct retained rows in column $c$, put $P^c_{ij}=L+5h^c_{ij}=P^c_{ji}$. Define $Q$ to have entries $-P^c_{ij}$ on these pairs, zero elsewhere, and $f_{ic}=Lu_i^c$. The matrix constructed in `matrix()` is

$$
A=S^2Q+S(f\mathbf1^T+\mathbf1 f^T)
-T(SC-b\mathbf1^T)^T(SC-b\mathbf1^T).
$$

For a simplex vector $p$ use mass variables $x=Sp$. Then $p^TAp=F(x)=x^TQx+2 f^Tx-T\|Cx-b\|^2$. The verifier checks $0.99L\le P^c_{ij}\le1.01L$ and $|u_i^c|\le L/100$. Thus $\|Q\|_2\le 4L$ by absolute row sums.

## Candidate trees and reference flows

Choose a tree on the five rows. Assign its four edges distinct column labels, each retaining both endpoints. For all other columns choose one retained row each, with $q_i$ singletons in row $i$. This gives an incidence tree on $r+1$ nodes with $r$ edges. Orient the row tree away from its centroid, the unique row whose removal leaves branches of size at most two. The verifier checks this property for all generated trees.

At the target margins give each singleton its full column mass $B_t$. For a split column $t$ directed from parent $i$ to child $j$ with child subtree $H$, let $E(H)$ contain all singleton columns in $H$ and all split columns with both endpoints in $H$. Give $j$ the mass

$$
b'=L-|H|L/5-4\sum_{k\in H}d_k-4\sum_{z\in E(H)}s_z,
$$

and give $i$ mass $a=B_t-b'$. Indeed, after accounting for the singleton columns and the $|H|-1$ internal tree edges, the residual row demand of $H$ is met by $b'$. The only shifted column lies in $E(H)$ exactly when its singleton row or the parent endpoint of its split edge belongs to $H$. Both split masses exceed $L/10$. This constructs a vector $y$ with $Cy=b$ for every candidate. The enumeration produces at least one such tree in each game, independently of any optimality claim.

## Why no other support can maximize locally

At any local maximum $x$, use the feasible direction $y-x$. The first derivative inequality and the entry bounds give

$$
T\|Cx-b\|^2\le (Qx+f)^T(x-y)
\le 4LS^2+2L^2 S<T.
$$

All margins differ from their targets by less than 1 and are positive. Hence every row and column is occupied. A cycle in the graph of positive entries admits a two-sided alternating motion preserving both margins. Each column traversed adds $2P^c_{ij}>0$ to its quadratic coefficient, contradicting local maximality.

In a connected component with row set $I$ and $j$ columns, its two sides have equal mass. Thus

$$
\left|\sum_{i\in I}(q_i+4/5)L-jL\right|
<24+4\sum_i |d_i|+4\sum_t|s_t|<L/5.
$$

The left side is a multiple of $L/5$, so it vanishes. Reducing the resulting equation modulo five gives $5\mid |I|$. Every component contains a row, hence the support is connected and has exactly $r$ entries. At least $w-4$ columns are singletons. No row can hold $q_i+1$ of them because $(q_i+1)(\min_t B_t-1)>b_i+1$. Since the quotas sum to $w-4$, equality holds for all quotas and each remaining column has degree two. Contracting these four split columns gives exactly one of the candidate row trees. This argument includes points with inactive ties or fewer active cells.

## Verification on every candidate face

Let $I$ now denote the $r$ active strategies in a candidate, with $C_I$ its incidence submatrix. For a vector $v$ on its tree, delete an edge and subtract the sums of the two types of margins on one side of the cut. This recovers the edge coefficient up to sign. By Cauchy–Schwarz,

$$
\|v\|^2\le r(r+1)\|C_I v\|^2.
$$

Therefore $G=TC_I^TC_I-Q_{II}\succeq \beta I_r$ with $\beta=\lfloor T/(r(r+1))\rfloor-4L>0$. For any prefix $J$ of the tangent basis of differences with the last active coordinate,

$$
-J^TA_{II}J=S^2J^TGJ\succeq S^2\beta J^TJ\succ0.
$$

This gives positive leading principal minors of the negative projected matrix simultaneously on all these faces.

With $h=(Qy+f)_I$, the supported stationary solution in mass coordinates is explicitly

$$
x_I=y_I+G^{-1}(h-\lambda\mathbf1),\qquad
\lambda=\frac{\mathbf1^TG^{-1}h}{\mathbf1^TG^{-1}\mathbf1}.
$$

It is unique since $G$ is positive definite. The displacement has sum zero, so taking its inner product against the stationarity equation yields
$\|x-y\|\le\|h\|/\beta\le105L^2/\beta<L/10$. The solution is positive on $I$ and $p=x/S$ solves the required bordered system.

For an absent cell $e$, add one on it and alternate signs on the tree path between its endpoints to form $D_e$. This preserves every margin and the mass. The corresponding cycle has at most 24 edges, so $\|D_e\|<5$. The change in the half derivative from reference to stationary point satisfies

$$
|D_e^TQ(x-y)|\le5\cdot4L\cdot105L^2/\beta<1.
$$

At the reference point all such derivatives are integers. At the stationary point their signs are the signs of the inactive payoffs minus the common active payoff, since all supported payoffs are equal and $D_e$ has just one outside entry.

### Computing the signs

Choose row potentials $v_i$ so that $v_i+(Qy+f)_{ic}$ is constant among active rows in each column. Set the centroid potential to zero. The split from $i$ to $j$ in column $c$ gives

$$
v_j-v_i=L(u_i^c-u_j^c)+P^c_{ij}(a-b').
$$

For its remaining row $k$, the reference half derivative is

$$
g=v_k-v_i+L(u_k^c-u_i^c)+P^c_{ij}b'-P^c_{ki}a-P^c_{kj}b'.
$$

The potentials and column constants cancel on the alternating cycle. For a singleton in row $i$, the analogous expression is $v_k-v_i+L(u_k^c-u_i^c)-P^c_{ki}B_c$. The verifier checks the potential range is below $0.9L^2$ on every completable labeled placement, so the latter is at most $(0.9+0.02-0.99^2)L^2<0$. It verifies every split gap is nonzero. All signs therefore persist. Each placement with no positive gap contributes one strict local maximum per completion, by strict complementarity and negative tangent curvature. A positive gap gives a profitable feasible direction. There are no undecided zero gaps.

## Labeled enumeration and independent checks

The 125 Prüfer words generate 125 distinct row trees. For each, `placements` assigns all possible distinct column labels to the four ordered edges, respecting the masks. When the shifted column is a singleton, also fix its row and reduce that row's quota by one. For the remaining free labels $F$ and remaining quotas $q'$ the number of completions is

$$
[z_0^{q'_0}\cdots z_4^{q'_4}]\prod_{t\in F}\left(\sum_{i\in\mathrm{rows}(t)}z_i\right).
$$

The recurrence `completions` removes one labeled column and decrements one positive quota. A support determines all split columns, their row pairs and every singleton, so each completion occurs exactly once. The row potentials, the split gaps and the uniform singleton estimate apply to every completion in the class, as all remaining singleton columns have equal mass.

| Order | Positive split gaps | Completable classes | Completed supports |
|---:|---:|---:|---:|
| 54 | 0 | 188,561 | 3,028,564,896 |
| 54 | 1 | 6,291 | 104,443,564 |
| 54 | 2 | 40 | 597,924 |
| 54 | **Total** | **194,892** | **3,133,606,384** |
| 57 | 0 | 251,135 | 10,179,293,108 |
| 57 | 1 | 11,593 | 447,419,960 |
| 57 | 2 | 128 | 4,908,628 |
| 57 | **Total** | **262,856** | **10,631,621,696** |

For every row tree in each game, `direct` takes one concrete passing support, constructs the projected system directly from the entries of $A$, and performs fraction-free Bareiss elimination. The successive pivots are its leading principal minors. Back substitution scaled by the determinant checks positive masses, equality of all active payoffs and strict inequalities at every other strategy. No numerical tolerances are used.

## Why a weighted exchange helps

Here is a reduction for finding parameters on such five-row layouts. Fix $u,h,d,s$ and first regard $L$ as a variable. In units of $L^2/5$, the leading row potentials are 0 at the centroid, $-1$ at a neighbor with one child, $-3$ at a leaf adjacent to the centroid and $-4$ at a leaf of depth two. The leading split gap in the same units is the third-row potential minus the parent potential minus the child subtree size. It is negative except for the following equality case.

Let $c,i,j$ be the row labels of a two-edge branch starting at the centroid. Let $b$ carry $c$ to $i$ and $m$ carry $i$ to $j$. The equality case occurs exactly when $m$ also retains $c$. Write $S_i$ for the sum of the shifts $s_t$ of all singleton columns assigned to row $i$. The coefficient of $L$ in the gap at this equality case is

$$
\begin{aligned}
G(c,i,j,b,m)={}&u_i^b-u_c^b+u_c^m-u_i^m
+h_{ic}^b+4h_{ij}^m-h_{ic}^m-4h_{jc}^m\\
&-8d_i-12d_j-4s_b-12s_m-8S_i-12S_j.
\end{aligned}
$$

For example, the mass entering $i$ on column $b$ is $3L/5-4(d_i+d_j+S_i+S_j+s_m)$, and the mass entering $j$ on $m$ is $4L/5-4(d_j+S_j)$. Substitution gives the formula. The extra terms depending on the two column labels let us vary the critical inequalities. Since there is just one shifted column, `first_order` can check the sign at every possible contribution to $S_i,S_j$. Each indexed form has constant nonzero sign over these choices in both examples. The verifier also tests the resulting signs against every actual split gap at the stated finite value of $L$.

Each tree has at most two such tests because distinct branches have disjoint pairs of noncentral rows. For index $t=(c,i,j,b,m)$ write $z_t=1$ if $G(t)>0$ and 0 otherwise. Let $a_t$ be the total number of completions carrying test $t$, and $a_{ts}$ the number carrying both $t$ and $s$. If $N_0$ counts all completions, the number passing for sufficiently large $L$ is exactly

$$
N_0-\sum_t a_t z_t+\sum_{t<s}a_{ts}z_tz_s .
$$

This formula follows by inclusion-exclusion and provides a weighted objective for the search. Linear feasibility decides whether a set of tests can all have $G<0$, by scaling them to $G\le-1$. If nonnegative weights, at least one positive, make the weighted sum of the forms identically zero, at least one positively weighted test must fail. I used such certificates to branch on replacements for sets of failed tests. After finding better signs I minimized the maximum coefficient magnitude and rounded scaled solutions to integers. The discovery calculations used NumPy and SciPy. They are unnecessary for verification.

There are 524 indexed forms on the 54-strategy layout, of which 50 are positive. On the 57-strategy layout 61 of 568 forms are positive.

## Consequence for other orders

For nonnegative $a,b$ with $a+b>0$, use $a$ copies of $A_{54}$ and $b$ copies of $A_{57}$ as diagonal blocks and put a single integer $B$ larger than every block entry between blocks. Every local maximum must use each block, since otherwise an absent block pays $B$ against the incumbent. At fixed positive block masses the normalized points must be strict local maxima in their own blocks for the combined point to be strict.

Conversely choose one strict maximum per block, with values $v_i$. The objective as a function of block masses $t_i$ is

$$
B-\sum_i (B-v_i)t_i^2.
$$

Its unique maximizing masses are proportional to $(B-v_i)^{-1}$. At these masses the joint point is a strict local maximum because nearby changes of the normalized points only lower their respective values, strictly so for each changed point. This gives exactly $U(A_{54})^a U(A_{57})^b$ ESSs of this particular game. In particular the 54-strategy result supplies the stated asymptotic lower bound.

# A game with 3,041,998,489 evolutionarily stable strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), the symmetric integer matrix $A$ in `matrix()` has

$$
U(A)=3{,}041{,}998{,}489,\qquad
1.498352702310 < U(A)^{1/54} < 1.498352702311.
$$

The interval in `claim.json` counts ESSs of **this game**. It gives a lower bound for $U_{54}$ and, by the product construction below, $\gamma>1.498352702310$. The optimal game and the exact asymptotic rate remain open.

Run `python3 -IB run.py` from this directory. The certificate uses only integer arithmetic and Python's standard library. The function `support_list()` yields all passing supports lazily as tuples of zero-based strategy indices. The verification counts whole classes, with a direct linear algebra check on one support per row tree.

## What changed

The column layout, quotas and starting pattern of inequalities come from [gh-solve-agent, PR #1278](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1278) at `a13de2e8`. The shifted margin, proof technique and weighted exchanges build on [PengbiaoXuEPFL, PR #1257](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1257), following #53, #993, #998, #1063 and #1104. The published benchmark in the question is $15120^{1/24}$ from Bomze, Schachinger and Ullrich.

I shifted column 11 by seven units and refit the row margins and payoffs. Five previously failing branch tests now pass, at the cost of one new failure. Using the indices defined below, the changes are

| Change | $(c,i,j,b,m)$ |
|---|---|
| Pass | $(0,3,1,11,3)$ and $(0,3,2,11,4)$ |
| Pass | $(4,3,2,11,m)$ for $m=15,16,17$ |
| Fail | $(0,3,4,3,11)$ |

An independent enumeration compared the two games by choosing four split labels, omitting one row in each, stripping leaves to compute the flows and checking all split gaps. Of the 3,146,862,188 candidates, 3,033,819,581 pass in both, 8,178,908 enter and 2,024,250 leave. The net gain over the 3,035,843,831 in #1278 is **6,154,658**.

For discovery, I grouped interchangeable columns, scored changes by the number of labelled completions including overlaps, and used linear programming to test proposed sign patterns. When a new inequality made the system infeasible, dual multipliers suggested constraints to trade away. A final fit on labelled columns enforced both signs uniformly over possible singleton placements, followed by rounding. The search used Python, NumPy and SciPy. Neither numerical optimization nor any previous count is needed to prove the result.

## Matrix

Rows are $0,\ldots,4$ and columns are $0,\ldots,17$. A strategy is a retained cell. Each entry of `DATA` gives a bit mask of three rows, a column shift $s_z$, the three $u_{zi}$ in increasing row order, and offsets $p^z_{ij}$ on the three unordered pairs in lexicographic order. Order cells by column and then row. Set

$$
L=10^{13},\quad T=10^{60},\quad B_z=L+s_z,\quad S=\sum_z B_z,\quad
b_i=(q_i+4/5)L+D_i
$$

with $q=(2,3,3,3,3)$ and $D=(491,59,-363,-239,59)$. The target vector $b$ appends all $B_z$ after the five row targets. Let $C$ be the unsigned row-column incidence matrix with one column per retained cell. Put $f_{zi}=Lu_{zi}$ and $P^z_{ij}=L+p^z_{ij}$. Set $Q_{zi,zj}=-P^z_{ij}$ for distinct cells in one column and zero elsewhere. Write $\mathbf1$ for the all-ones vector. Then

$$
A=S^2Q+S(f\mathbf1^\top+\mathbf1 f^\top)-T(SC-b\mathbf1^\top)^\top(SC-b\mathbf1^\top).
$$

On the probability simplex put $x=Sp$. The objective is $p^\top A p=F(x)=x^\top Qx+2f^\top x-T\|Cx-b\|^2$. Symmetry makes the ESSs precisely the strict local maxima. We use $\|Q\|_2\le3L$ by absolute row sums, $|Q_{ab}|\le2L$ and $|f_a|\le L^2$.

## Why the candidate supports are exhaustive

Choose a tree on the five rows, subdivide each edge with a distinct column retaining its endpoints, and assign each remaining column to one retained row, with exactly $q_i$ such singletons at row $i$. This is a tree on 23 nodes with 22 active cells. Root the row tree at its unique centroid $c$. Each branch has one or two other rows. Give each singleton mass $B_z$. For a split edge in column $z$ with child subtree $H$, give the child the mass

$$
y_{z,\text{child}}=(1-|H|/5)L+\sum_{i\in H}D_i-\sum_{t\in E(H)}s_t,
$$

where $E(H)$ includes the singletons of $H$ and the split edges internal to $H$. Give the parent the rest of $B_z$. This is the total demand of $H$ less its internal supply, so $Cy=b$. All active masses exceed $L/10$. The enumeration exhibits such trees.

At any local maximum $x$, apply the first derivative condition toward one such feasible $y$. Using $\|x-y\|_1\le2S$ gives

$$
T\|Cx-b\|^2\le (Qx+f)^\top(x-y)\le 4LS^2+2L^2S<T.
$$

Thus every margin has error below one. All nodes are occupied. A cycle in the support would allow a two-sided alternating variation with zero margin change and strictly positive quadratic coefficient, since each traversed column contributes $2P^z_{ij}>0$. This excludes cycles.

In a connected component with rows $I$ and $k$ columns, the two sides have equal mass. Consequently $|(\sum_{i\in I}q_i+4|I|/5-k)L|$ is bounded by $23+\sum_i |D_i|+\sum_z|s_z|<L/5$. It is a multiple of $L/5$ and must vanish. Hence $5$ divides $|I|$, proving connectedness. The support has 22 edges and at least 14 singleton columns. No row can contain more than $q_i$ singletons, since $(q_i+1)(L-1)>b_i+1$. Their quotas sum to 14, forcing equality everywhere and degree two at the other four columns. This recovers exactly the candidate form.

## Why integer signs suffice

For a candidate $I$ and vector $v$ on it, cutting one tree edge expresses its coefficient as a signed sum of entries of $C_Iv$ over a component. Cauchy-Schwarz gives $\|v\|^2\le22\cdot23\|C_Iv\|^2$. Thus

$$
G=TC_I^\top C_I-Q_{II}\succeq\beta I,\qquad
\beta=\lfloor T/(22\cdot23)\rfloor-3L>0 .
$$

This gives negative tangent curvature and a unique stationary point on the affine face. It solves $G(x_I-y_I)=(Qy+f)_I-\lambda\mathbf1$ with $\mathbf1^\top(x_I-y_I)=0$. Taking the inner product with $x_I-y_I$ gives $\|x-y\|\le100L^2/\beta<1$, since $\|Qy+f\|\le3LS+\sqrt{54}L^2$. The solution is interior to this face.

For an absent cell $e$, adding it creates a cycle. Let $d_e$ alternate $+1,-1$ around the cycle starting with $+1$ at $e$. Then $Cd_e=0$, $\mathbf1^\top d_e=0$ and $\|d_e\|<5$. At the stationary point, $d_e^\top(Qx+f)$ has the sign of the outside payoff minus the common active payoff. Replacing $x$ by $y$ changes it by at most $5\cdot3L\cdot100L^2/\beta<1$. The reference value is integral. Every reference sign below is strict, so it persists. A positive sign rules out a maximum. If all are negative, strict complementarity and the negative tangent curvature give a strict local maximum. In detail, for small displacements the linear loss in total outside mass dominates all quadratic terms involving outside mass, and the remaining tangent quadratic term is strictly negative for nonzero tangent motion.

## Checking all reduced payoffs with 512 tests

Write $h=Qy+f$. Set $v_c=0$ and propagate row potentials so that $v_i+h_{zi}$ agrees on both active cells in each split column. For any absent row $k$ in a column with active row $i$, the reduced payoff is $v_k+h_{zk}-v_i-h_{zi}$. Indeed, row potentials and the common adjusted payoff of each column cancel on the alternating cycle.

First set all shifts, row offsets, pair offsets and rewards to zero. In units of $L^2/5$, the potentials at the centroid, a middle row, a leaf adjacent to the centroid and a depth-two leaf are respectively $0,-1,-3,-4$. A singleton gap is at most $4-5=-1$. For a split from $i$ to the child subtree $H$, the gap is $v_k-v_i-|H|$ in those units. It is at most $-1$ except when $i$ is the middle of a two-edge branch and $k=c$. That case has zero leading gap.

These negative leading signs persist at the specified parameters. Each mass divided by $L$ changes by less than $10^{-6}$ by the flow formula and `bounds()`. Each $P/L$ changes by less than $10^{-8}$ and $|u|/L<10^{-8}$. Each $h/L^2$ therefore changes by less than $3\cdot10^{-6}$ using at most two active cells per column. Potentials are sums of at most two differences of such values. Each gap changes by less than $10^{-4}L^2$, well below $L^2/5$.

For the exceptions write $c,i,j$ for the branch, with $b$ labelling $ci$ and $m$ labelling $ij$. Column $m$ also retains $c$. Write $s_i',s_j'$ for the total shifts on singleton columns assigned to these two rows. The child masses on $b,m$ are

$$
y=3L/5+D_i+D_j-s_m-s_i'-s_j',\qquad
w=4L/5+D_j-s_j'.
$$

The exact reduced payoff at the missing centroid in column $m$ is

$$
L(u_{mc}-u_{mi})-L(u_{bc}-u_{bi})-P^b_{ci}(B_b-2y)
-P^m_{ci}(B_m-w)+(P^m_{ij}-P^m_{cj})w.
$$

This is affine in the singleton shifts. Starting with zero singleton shifts, `exceptional_tests()` adds the smallest and largest possible contribution of each remaining shifted column, allowing it to go to $i$, to $j$ when retained, or to neither. This relaxation encloses every completion. All 512 intervals avoid zero, the minimum absolute margin is 9,999,951,277,813, and 52 tests have positive gaps.

## Counting and cross-checking

For each centroid, partition the four remaining rows into singleton branches and ordered pairs, choosing the branch containing the least remaining row first. This generates each tree once. Assign distinct eligible labels to its four edges. The support recovers the row tree, labels and singleton choices. For each placement passing the branch tests, count all singleton choices with the coefficient

$$
[z_0^{q_0}\cdots z_4^{q_4}]\prod_{t\ \mathrm{free}}\left(\sum_{i\ \mathrm{retained\ by}\ t} z_i\right).
$$

Removing one factor and decrementing a positive quota computes it exactly. Sorting the masks permits caching, with one factor for every labelled column, including repeated masks.

| Centroid | Passing supports |
|---|---:|
| 0 | 367,354,425 |
| 1 | 597,368,136 |
| 2 | 750,264,732 |
| 3 | 729,793,516 |
| 4 | 597,217,680 |
| **Total** | **3,041,998,489** |

For one passing support on each of the 125 trees, `direct()` independently builds $-J^\top A_{II}J$ with columns of $J$ the differences from the last active basis vector. Bareiss elimination checks positive leading minors and solves for the stationary point scaled by the determinant. It checks strict positivity, normalization, equality of active payoffs and strict inequalities for every inactive payoff directly on $A$.

## Growth rate

For each $k$, place $k$ copies of $A$ on the diagonal and fill every off-block entry with a common integer $B$ larger than every entry of $A$. Pick a strict maximum of value $v_i$ in each block. At the chosen normalized points the objective in block masses $t_i$ is $B-\sum_i(B-v_i)t_i^2$. It is uniquely maximized with all masses positive and proportional to $1/(B-v_i)$. In a neighborhood, any change in a normalized point strictly reduces its block value. Thus each tuple gives a distinct strict local maximum and $U_{54k}\ge U(A)^k$. Taking the limsup proves the claimed bound. The two decimal endpoints and the comparison with $15120^{1/24}$ are checked by integer powering.

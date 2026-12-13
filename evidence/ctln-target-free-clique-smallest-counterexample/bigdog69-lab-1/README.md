# How far can the nine-neuron counterexample move from standard weights?

The nine-neuron network in [jaykobdetar’s submission #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54/files) has a stable equilibrium in which every neuron is active, although some directed connections are missing. This calculation asks how much the two model parameters can change independently before that example fails.

## Result

Let ε = (1 + u)/4 and δ = (1 + v)/2. Thus u and v are fractional changes from the standard values. For the fixed graph and a unit drive, the equilibrium is positive and strictly linearly stable for **every** |u|, |v| ≤ r precisely when 0 ≤ r < R, where

**0.00314158665091304513 < R < 0.00314158665091304514.**

Both parameters can therefore change by up to 0.31415% independently. A 0.31416% guarantee would already be false. The first failure occurs when ε decreases and δ increases by the same relative fraction R. A pair of complex eigenvalues reaches the imaginary axis there. The equilibrium remains positive. The angular frequency of this pair lies strictly between 0.47524217333085 and 0.47524217333086 in inverse model time units.

The sharp radius applies to this graph, its full-support equilibrium and this definition of relative perturbation. Other directions allow larger changes. The calculation gives no lower bound on the number of neurons required for other graphs and makes no prediction about disease. [Submission #253](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/253) gives a related common neighborhood for all sizes from nine upward in a different coordinate system. Its radius cannot be compared directly to independent percentage changes in ε and δ.

## Reproduce

Run `python3 -I run.py` in this directory. The script uses only Python’s standard library, with integers and exact fractions throughout. The final JSON interval [1,1] encodes yes to the separate standard-weight existence question, part (b), as in #123. It is not a neuron count. Earlier output lines give the sharp radius and the two additional checks below.

## Model and verification

Number vertices 0 through 8. Each row of the missing-edge matrix N is encoded by one integer, with bit j in row i marking the absent edge j → i. The masks from #54 are

`160, 24, 290, 128, 320, 130, 10, 272, 10`.

The script checks that the diagonal of N vanishes and some off-diagonal entry is present. The scaled matrix A = 4(I − W) has diagonal 4. Its off-diagonal entries are 3 − u on edges and 6 + 2v on missing edges. The full-support fixed point satisfies Ax = 4·1. Since every vertex is active, there are no off-support inequalities and the Jacobian equals −A/4.

At u = v = 0, the direct check recovers

x = (232, 88, 400, 280, 124, 16, 196, 340, 196) / 1729.

### Exact signs on an entire square

The checker uses the larger square |u|, |v| ≤ 0.0032. It verifies ε < δ/(1 + δ) at the largest ε and smallest δ, so the entire square is legal. It computes bivariate determinant polynomials by Laplace expansion with cached minors. For each polynomial P of degree at most d in u and f in v, to prove its sign on the closed square of radius r = a/b it expands

b^(d+f) (1+x)^d (1+y)^f P(r(x−1)/(x+1), r(y−1)/(y+1)).

If every coefficient has the desired strict sign, the result holds for x,y ≥ 0. It includes the two upper faces at infinity because the leading coefficients have the same strict sign, including the top corner coefficient. This argument covers the continuum without sampling or rounding.

All 511 nonempty principal determinants and 2,304 determinants obtained by replacing one column with ones have a fixed nonzero sign on the larger square. This proves the stronger network nondegeneracy condition. The full determinant and all nine full-system replacements are positive. Cramer’s rule gives a positive equilibrium throughout.

### Sharpness

Write p(s) = det(sI + A) = Σ cᵢ s^(9−i). The coefficient cᵢ is the sum of all order-i principal minors, with c₀ = 1. The checker proves each coefficient positive. Let Hₖ be the leading Hurwitz determinant of order k, using entry c_(2j−i+1) at zero-based row i and column j, with missing indices set to zero.

On the larger square H₁ through H₇ are strictly positive, and H₉ = c₉ H₈. By Routh–Hurwitz, stability is equivalent to H₈ > 0 there. The checker certifies ∂H₈/∂u > 0 and ∂H₈/∂v < 0 on that square, so the unique worst point of each smaller square is (−r, r). The function H₈(−r, r) decreases strictly from positive at zero to negative at 0.0032. Rational bisection brackets its unique zero. A separate sign check on the full square at the lower endpoint and a negative corner check at the upper endpoint verify the bracket. Every larger closed square contains the first failure.

### What happens at the boundary?

The Routh rows start with the odd and even parts of p. As polynomials, each subsequent row is the preceding pair’s first member minus the second member times s and the ratio of their leading coefficients. The first column through the degree-two row is 1, H₁, H₂/H₁, …, H₇/H₆. At H₈ = 0, the degree-one row vanishes. Hence the greatest common divisor of the odd and even parts, up to scaling, is the degree-two row

(H₇/H₆) s² + c₉.

Its two roots are purely imaginary and simple as roots of p. A repeated imaginary pair in p would force a common divisor of degree at least four for p(s) and p(−s), and thus for the odd and even parts. All other roots remain in the left half-plane by continuity from inside the stable square. At the critical point the squared angular frequency for −A/4 is c₉ H₆/(16 H₇). The checker bounds these three positive polynomials by exact termwise interval evaluation over the corner bracket. Just past the threshold H₈ < 0, so the Routh first column has two sign changes, and positivity of all coefficients precludes any positive real root. One complex conjugate pair has crossed.

## Relationship to existing work

- [Left to Solve problem](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample) and [Geneson’s preprint](https://arxiv.org/abs/2607.21396) give the model and context.
- [#54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) supplies the graph. [#138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138) and [#222](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/222) report exhaustive minimality calculations at standard parameters. Their lower bounds are unnecessary here.
- [#123](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/123/files) investigates two parameter slices and rectangles in transformed coordinates. [#124](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/124/files) investigates a common neighborhood across network sizes. This calculation gives the sharp worst case for independent relative changes of the original parameters on the #54 graph.

# Changing the wiring of the nine-neuron example

Starting from [jaykobdetar’s graph in #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54/files), toggle any one, two or three distinct ordered edges. A toggle adds a missing edge or removes an existing one. Self-loops are excluded. For each resulting graph, ask whether all nine neurons can be active at a strictly linearly stable equilibrium when ε = 1/4, δ = 1/2 and θ = 1.

| Changed directed edges | Graphs tested | Stable positive full support |
|---|---:|---:|
| 1 | 72 | 0 |
| 2 | 2,556 | 2 |
| 3 | 59,640 | 0 |
| Total | 62,268 | 2 |

The two successful changes reroute one input. With vertices numbered 0 through 8, either replace 6 → 2 by 8 → 2, or replace 6 → 7 by 8 → 7. The new graphs are isomorphic to each other by exchanging vertices 6 and 8. Their outgoing degree distributions differ from the original graph’s, so neither is a relabeling of it. The test leaves open the possibility of stable patterns involving fewer neurons.

## Why both changes work for all legal parameter values where the original works

Vertices 6 and 8 have identical missing-input masks, with both cross-connections present. For A = 4(I − W) and any vector x, the difference between components 6 and 8 of Ax is 4ε(x₆ − x₈). All three matrices therefore preserve the subspace x₆ = x₈, and the induced action on the one-dimensional quotient is multiplication by 4ε. The only change to Ax between networks is a multiple of x₆ − x₈ at the rewired target. Thus all three matrices act identically on that subspace, and they have identical characteristic polynomials. Every full-support solution of Ax = 4·1 lies in the same subspace because ε > 0. Their full-support stability and positivity regions coincide, including the sharp radius in the main note. This argument concerns the full-support state. It does not establish the same nondegeneracy properties for every smaller subsystem.

## Reproduce

Run `python3 -I run.py`. The program needs only the Python standard library.

The checker visits every subset of size 1, 2 or 3 of the 72 possible directed edges exactly once and checks the totals against the binomial coefficients. For each graph it forms A = I + 3J + 3N, where J is all ones and N marks missing edges off the diagonal. All principal systems are nonsingular since A reduces to the identity modulo 3. Replacing any single column of any such system with ones also gives determinant 1 modulo 3.

The checker uses fraction-free Bareiss elimination. Its successive pivots are leading principal minors, all nonzero. A strictly stable Jacobian −A/4 requires det(A) > 0. For positive determinant, the checker solves A z = det(A)·1 by integer back substitution. The entries of z are integral by Cramer’s rule and have the same signs as the fixed point. It computes det(sI + A) by the integer Faddeev–LeVerrier recurrence, rejecting nonpositive coefficients as incompatible with strict stability. Finally, it checks strict positivity down the first column of the Routh array using exact fractions. Routh–Hurwitz makes this equivalent to strict stability. A zero pivot already fails a necessary strict determinant condition.

# One network per size that works across a full range of weights

**Result.** For each integer $n\ge87$, a single directed graph on $n$ vertices admits a stable, strictly positive, full-support fixed point for **every** legal CTLN pair with $\delta/\varepsilon\le2$. The graph has missing arcs, so the active neurons do not form a clique. At $n=86$ the same construction fails for at least one legal pair. Thus 87 is the sharp starting size for this particular family to cover the entire range at every subsequent size. Other graphs can be much smaller at particular weights.

The graph comes from [Left to Solve biology #121](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/121), which already used it at the standard parameters for $n\ge53$. [Submission #124](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/124) verifies a neighborhood of those parameters. The construction builds on [Liu’s clique blow-up method](https://arxiv.org/abs/2612.00072v2). This computation checks a different parameter region and locates its sharp threshold for this family.

## Graph and parameters

Number seven classes from 0 to 6. Their sizes, as a column vector $w$, are $(1,1,1,3,4,1,K)^T$ with $K=n-11$. Each class has all directed edges between distinct members. Across classes, missing incoming edges to each target class are specified by the following lists of source classes, in target order.

$$
\{3,4\},\quad \{2\},\quad \{0\},\quad \{5\},\quad \{1,5\},\quad \{0,1\},\quad \{0\}.
$$

Write $N$ for this seven-by-seven missing-edge matrix and $L=N\operatorname{diag}(w)$. Let $a=(1-\varepsilon)/\varepsilon$ and $c=1+\delta/\varepsilon$. Legality amounts to $a(c-2)>1$ with $a>0$. The checker covers the larger region $2\le c\le3$, $a\ge1$.

On vectors constant within each class, $(I-W)/\varepsilon$ acts as
$$
 Q=I+cL+a\mathbf1w^T.
$$
On vectors with zero sum in each class it acts as the identity. These complementary spaces span the full state space. The condition for linear stability on full support is therefore that every eigenvalue of $Q$ has positive real part.

## Exact arithmetic check

Run `python3 -I run.py` using Python 3.10 or later. The checker uses the standard library and no external data. It constructs determinants directly from the graph using sparse polynomials with integer coefficients. There is no sampling of parameter values.

Set $c=(2u+3v)/(u+v)$, $a=1+t$, $K=76+\ell$ for $u,v,t,\ell\ge0$ and $u+v>0$. To prove a polynomial strictly positive over this domain, the code verifies that all nonzero coefficients are positive and that the pure powers $u^d,v^d$ have positive coefficients, where $d$ is its homogeneous degree in $u,v$.

1. **Positivity.** The final column of $L$ is zero, so $L$ is independent of $K$. The determinant and all seven Cramer numerators of $(I+cL)y=\mathbf 1$ are strictly positive after scaling both sides by $u+v$. The solution $y$ is positive. For unit drive the class values $y/[\varepsilon(1+a w^Ty)]$ give the full-support equilibrium.
2. **Stability.** The code expands $\det(zI+Q)$ using $s=z+1$. It verifies divisibility by $s^2$, removes these two stable roots, and multiplies the remaining quintic by $(u+v)^5$ to clear denominators. The leading coefficient is $(u+v)^5$. If its coefficients in descending powers of $z$ are $d_0,\ldots,d_5$, the Hurwitz matrix has entries $d_{2j+1-i}$ for zero-based $i,j$, taking coefficients outside this range to be zero. The five leading minors have 24, 99, 256, 525 and 936 nonzero terms respectively. Each passes the strict positivity check above, proving stability by the Routh–Hurwitz criterion.
3. **Failure at the preceding size.** At $K=75$, $c=3$, $a=1001/1000$, take $(u,v,t,\ell)=(0,1,1/1000,-1)$ in the same polynomial identity. The legal weights are $(\varepsilon,\delta)=(1000/2001,2000/2001)$. The fourth Hurwitz minor is exactly $-21735304330375747377/500000000000$. Strict stability fails there.

Full support leaves no inactive neurons to test. The claim for all weights concerns this equilibrium. The stronger condition of nonsingularity on every principal subsystem is immediate at the standard pair $a=c=3$, because every principal block of $(I-W)/\varepsilon$ is the identity modulo 3 and replacing any one column by ones still gives determinant 1 modulo 3. The calculation does not require that extra condition throughout the region.

## Global nondegeneracy on the standard ray

For the same family and $n\ge87$, consider the entire ray $\delta=2\varepsilon$, so $c=3$ and legality means $a>1$. There are **exactly eleven exceptions** to global nondegeneracy. They occur at
$$
 a=\frac{80}{7j},\qquad
 \varepsilon=\frac{7j}{80+7j},\qquad j=1,\ldots,11 .
$$
At each such pair the stable full-support fixed point persists. A proper principal system becomes singular. The standard value $a=3$ avoids all eleven.

To verify this, write $N'$ for the vertex-level missing-arc matrix on any nonempty subset. Put $B=I+3N'$. Its determinant and every determinant obtained by replacing one column by ones are each 1 modulo 3. For the replaced-column tests, adding $a\mathbf1\mathbf1^T$ has no effect, since each other column just gains a multiple of the replacement column. Thus the only potential obstruction is
$$
 \det(B+a\mathbf1\mathbf1^T)=\det(B)\,[1+a\mathbf1^T B^{-1}\mathbf1]=0.
$$

The solution of $By=\mathbf1$ is constant within each occupied class by symmetry and uniqueness. The function named ray_exceptions enumerates the $2\cdot2\cdot2\cdot4\cdot5\cdot2=320$ choices of vertex counts $w'_i$ in classes 0 through 5. The clone count $m$ in class 6 can be arbitrary because its missing-arc column vanishes. Consequently the seven-variable system with matrix $I+3N\operatorname{diag}(w'_0,\ldots,w'_5,0)$ gives the common values $v_i$ independently of $m$. Values for empty classes never feed into the occupied ones. The system is invertible modulo 3, and every $v_i$ is nonzero by the replaced-column test.

The scalar $\mathbf1^TB^{-1}\mathbf1$ is therefore $s(m)=\sum_{i=0}^5 w'_i v_i + m v_6$. Solving $-1<s(m)<0$ for nonnegative integer $m$ captures exactly the legal singular cases with $a=-1/s(m)$. The only core counts that work are $(1,1,1,3,1,0)$, with $m=20+j$ for $1\le j\le11$. All occur because $K\ge76$. The checker uses exact fractions and verifies these counts together with the corresponding rational values.

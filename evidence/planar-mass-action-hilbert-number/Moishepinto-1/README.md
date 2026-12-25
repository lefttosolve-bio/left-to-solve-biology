# Thirteen limit cycles on a reversible tree of nine reaction pairs

## Result

A single connected, fully reversible, two-species trimolecular network with nine reversible pairs has at least **13 distinct hyperbolic limit cycles** in the open positive quadrant. There are **exactly 13** periodic orbits entirely contained in the closed disk in transformed coordinates specified below. Six attract and seven repel. The disk has just one equilibrium, a stable focus. All statements hold simultaneously for every independent variation of the 18 directed rates by at most $10^{-100}$ in absolute value.

The interval [13,13] counts the cycles certified here for this example in that disk. There is no global upper bound claim. In particular this is an example in $\mathbb{W}_3$ and gives $W(3)\ge13$. The [problem](https://lefttosolve.com/biology/p/planar-mass-action-hilbert-number) asks for at least four.

### What changes

[mrcoven94's PR #578](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/578) already certifies thirteen cycles on 15 reversible pairs. This contribution preserves that count with **nine pairs**, a tree on all ten complexes. A connected undirected graph on ten vertices needs at least nine edges. This minimality statement is restricted to connected fully reversible networks using all ten complexes. Networks on fewer complexes and weakly reversible graphs without paired edges are different optimization problems.

The example has different coefficients, rates, and orbit scales. The proof below controls the gaps between annuli as well as the annuli themselves, and covers a closed 18-dimensional box of rates. It does not use a numerical trajectory or a premise that the earlier example works.

## Reproduction and data

Run `python3 -IB run.py` with Python 3.12. Only the standard library is used. Checks remain active under Python optimization. Every numerator in `PAIRS` is divided by $10^{100}$. The order in a row is source, target, forward numerator, reverse numerator. A complex $(i,j)$ represents $iX+jY$ and $0$ denotes the empty complex.

The tree has a chain

$$
0\rightleftharpoons X+Y\rightleftharpoons 2X+Y
\rightleftharpoons 3X\rightleftharpoons 2X
\rightleftharpoons X+2Y\rightleftharpoons 3Y
\rightleftharpoons 2Y
$$

and two more pairs $0\rightleftharpoons X$ and $0\rightleftharpoons Y$. Every rate stays positive in the stated box. The checker verifies molecularity, distinct edges, reverse edges, maximum undirected degree three, and reachability from every vertex.

Use $z=(x,y)$ for the two concentrations. For each directed edge $p\to q$ with rate $k_{pq}$, add $k_{pq}(q-p)x^{p_1}y^{p_2}$ to the velocity. Put $w=(X,Y)=T(z-c)$ using the row-major matrix and center in `MATRIX` and `CENTER`, both scaled by $10^{100}$. The transformed velocity is $A(w)=T\dot z$. Throughout, $r=\|w\|_2$ and
$$
R=29/10000,\qquad \mathcal D=\{z:\|T(z-c)\|_2\le R\}.
$$
This is an ellipse in the original coordinates. The program checks $T$ is invertible and each $c_i$ exceeds $R$ times the absolute row sum of $T^{-1}$ in that row. In particular $\mathcal D$ is strictly inside the positive quadrant.

## Enclosing the field

The program expands each mass-action monomial after substituting $z=c+T^{-1}w$. It computes nominal coefficients exactly and bounds the change of each coefficient by summing its absolute rate sensitivities times $10^{-100}$. It then rounds each nominal coefficient to units $1/B$, $B=10^{200}$, and checks that the recorded integer radius covers both roundoff and the entire parameter uncertainty. Symbols $F,E$ denote these integer midpoints and absolute radii. For any admissible rates, each scaled field coefficient lies in $[F-E,F+E]$.

Write $J(X,Y)=(-Y,X)$ and $A(w)=Jw+N(w)$. Set $m_0=10^{-4}$, $s_0=m_0/5$, $\tau=51/10000$ and $r_{\ast}=(1-\tau)s_0$. Absolute coefficient sums give
$$
\|N(0)\|<r_{\ast}/4,\qquad \sup_{r\le R}\|DN(w)\|<1/4.
$$
For the derivative, a degree-$d$ monomial contributes at most $dR^{d-1}$ times its absolute coefficient to the sum of all absolute Jacobian entries, which dominates the Euclidean operator norm. Thus $w\mapsto JN(w)$ is a contraction mapping the closed disk of radius $r_{\ast}$ into itself. Its fixed point is the only zero of $A$ in the larger disk by the same Lipschitz bound. The program also tests $\|N(w)\|/r<1/2$ throughout $r_{\ast}\le r\le R$ by bounding the constant contribution at $r_{\ast}$ and all other degrees at $R$. Hence $\dot\theta=(X A_2-Y A_1)/r^2>1/2$ there.

## Two exact polynomial tests

The program constructs two rational polynomials $H,V$ of degree at most 58, with no constant term and $H=r^2/2+O(r^3)$. It tests
$$
P=\nabla H\cdot A,\qquad D=\operatorname{div} A+\nabla V\cdot A.
$$
The angular differentiation recurrence is only a way to choose useful polynomials. It successively cancels nonradial terms against $Jw\cdot\nabla$, rounding the chosen coefficients to the $1/B$ grid. Every subsequent bound uses the resulting finite polynomials directly. All degrees through 60 are recomputed, including the effect of the constant velocity.

For either test, consider the nominal polynomial in units of $B^{-2}$. In even degree $d$ take its $X^d$ coefficient $L_d$ and subtract $L_d(X^2+Y^2)^{d/2}$ from that row. In odd degree put $L_d=0$. Let $e_d$ be the sum of absolute coefficients left in the row plus a bound on its possible change from the rate box. This latter bound uses absolute derivative coefficients multiplied by the field radii, plus differentiated radii for the divergence. Since both coordinates are bounded by $r$, the signed test with sign $\sigma$ is bounded below by
$$
B^{-2} C(r),\qquad C(r)=\sum_{d=0}^{60}(\sigma L_d-e_d)r^d.
$$
To check a complete interval $[a,b]$, take a positive common denominator $q$ of its endpoints and expand
$$
q^{60}(1+t)^{60} C\left(\frac{a+bt}{1+t}\right).
$$
The integer coefficient of $t^j$ must exceed $10^{-102}B^2 q^{60}\binom{60}{j}$ for every $j=0,\ldots,60$. Dividing back proves the desired strict bound including both endpoints. There are 28 such interval tests. No sampled values, floating-point tolerances, or assumptions on omitted Taylor terms enter the proof.

## From the signs to an exact local count

For $0<r\le R$ both $2H/r^2$ and $w\cdot\nabla H/r^2$ differ from 1 by less than $1/100$. For the cubic part $H_3=\sum h_jX^{3-j}Y^j$ this uses
$$
|H_3|\le r^3\sqrt{\sum h_j^2/\binom 3j}<1.1r^3
$$
by Cauchy–Schwarz and the binomial identity. Higher rows use absolute coefficient sums and Euler's homogeneous identity. It follows that each level $2H=s^2$ below is a smooth, star-shaped Jordan curve meeting each ray once in the collar $[(1-\tau)s,(1+\tau)s]$. The two strict collar inequalities and containment in the disk are checked explicitly.

Begin with the core level $s_0$. For $i=0,\ldots,12$ form the two levels
$$
m_i=10^{-4}(33/25)^i,\qquad s_i^-=(1-13/1000)m_i,\qquad s_i^+=(1+13/1000)m_i .
$$
All collars are strictly ordered and disjoint. Each interval test extends from the **lower** end of the first collar to the **upper** end of the second, or to the disk endpoint where appropriate.

| Region | Test | Certified sign |
|---|---|---|
| Origin through the core level | $D$ | negative |
| Core level through the first inner level | $P$ | negative |
| Band from $s_i^-$ through $s_i^+$ | $D$ | $(-1)^i$ |
| Gap following band $i$ through the next inner level, or $R$ for the last band | $P$ | $(-1)^i$ |

A periodic orbit cannot cross a level with a strict, uniform crossing direction. The core contains no periodic orbit, by the divergence theorem applied to $e^V A$ on the interior of any proposed orbit. Its divergence is $e^V D<0$ there. At the unique equilibrium $D$ equals the trace, hence the trace is negative. The Jacobian has no real eigenvector because the determinant of $[u, (J+DN)u]$ is positive for every unit vector $u$. Thus the equilibrium is a stable focus. The gaps contain no periodic orbit because $H$ is strictly monotone along trajectories there.

In each band the two boundary signs point inward in forward time for odd $i$ and in reversed time for even $i$. In that time direction the band traps trajectories and the angular speed has magnitude greater than $1/2$. The one-turn map on a closed radial segment is continuous, sends the endpoints inward and has a fixed point. On any such periodic orbit, the integral of $\nabla V\cdot A$ over a period vanishes. The transverse multiplier in forward time is therefore $\exp(\int D\,dt)$ by the planar variational equation. It is strictly above one for even $i$ and below one for odd $i$.

Every periodic orbit in the band gives a fixed point of the one-turn map, since a strictly increasing interval map has no higher-period points. Strict increase follows from uniqueness of solutions with angle as independent variable. All fixed points are hyperbolic and attracting in the trapping direction. Two such fixed points are impossible since the displacement would have to cross back from negative to positive between them. Equivalently, zeros are isolated, finite on the compact segment, and every zero crosses in the same direction. Hence there is exactly one cycle per band. This proves the local count and the global lower bound.

## Discovery and credit

The initial cubic coefficients came from [PR #578 at 614ca9e9](https://github.com/mrcoven94/left-to-solve-biology/tree/614ca9e9b54a17598f496ac703c4dfa7385e6842/evidence/planar-mass-action-hilbert-number/mrcoven94-2), following [#425](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/425). I used its rotation-based barrier and corrected divergence ideas. Earlier desk notes 1158 and 1772 discuss local exclusion and rate variation for the nine-cycle example in [#109](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/109).

I refitted the normalized quadratic and cubic coefficients numerically, targeting a radial drift proportional to $r^2\prod_i(r^2-m_i^2)$ through degree 28. I searched for a spanning tree by checking which pairs of complex differences can positively span the coefficient at each vertex. A translation and a shear set three unwanted coefficients at the leaves to zero in the search model. The final rates were rounded to rational numbers with a common denominator. The verification begins from those numbers alone. Discovery used Python, NumPy, SciPy, SymPy and mpmath with Codex (GPT-6).

See [Craciun and Erban](https://arxiv.org/abs/2406.05057) for the classes of planar mass-action systems. The rate box is very small. This is a result about the polynomial model. No experimental or clinical inference is intended.

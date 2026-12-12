# Infinitely many rational birth–death reducers on a pair and a clique

With uniform initialization, a five-vertex complete graph with weights **6, 66, 121** reduces fixation at every positive nonneutral fitness. Give one pair weight 6, all six edges from that pair to the remaining triple weight 66, and the three edges in the triple weight 121.

Part 1 alone proves the existence claim $[1,1]$. Earlier contributors already found reducers. The main extension here is about *rational* weights. For every integer $b\ge3$ the neutral tangency equation for two groups of sizes $2,b$ has a branch described by an elliptic curve with dense rational points. The program checks strictly positive coefficients at specific points for every order **5 through 32**. Together these facts give infinitely many pairwise nonproportional rational reducers at each of these orders. Clearing denominators gives integer weights.

## 1. Exact five-vertex certificate

Let $r$ be mutant fitness. The uniform fixation probability is $r^4 P(r)/D(r)$. The coefficients below start at degree zero.

    P = [189382299, 812408651, 1684734470, 2131969410,
         1679318045, 811621151, 191712774]
    D = [191712774, 1003333925, 2684487370, 4828529680,
         6493282125, 7103042252, 6493282125, 4828529680,
         2684487370, 1003333925, 191712774]
    C = [4439, 11817, 15313, 37923, 51903, 33484, 3496]

Write $S_N(r)=1+r+\cdots+r^{N-1}$. The gap is

$$
\frac{r^4}{S_5(r)}-\frac{r^4P(r)}{D(r)}
=\frac{525r^4(r-1)^2 C(r)}{S_5(r)D(r)}.
$$

All coefficients of $C,D$ are positive. In Bernstein form the coefficients of $(1-t)^6 C(t/(1-t))$ are $C_k/\binom6k$, positive for all seven indices. This covers $0<r<1$ and $r>1$.

Here is how `run.py` derives the function. Write $i,j$ for the numbers of mutants in the pair $A$ and the clique $B$ of size $b$. The weighted degrees for this example are 204 and 374. After removing holding events and multiplying by 34 times total fitness, the directed edge rates before applying mutant fitness are $(1,6,11,11)$ in the order $AA,BA,AB,BB$. The program enumerates all 30 transient labelled sets and both directions of every edge crossing the cut. It checks the summed rates against the count process below. Gains always have the extra factor $r$.

### Determinants for any two groups of these sizes

Normalize the undirected weights $AA,AB,BB$ to $(x,1,y)$, with $x,y>0$. Put

$$
N=b+2,\quad s=\frac{x+b}{2+(b-1)y},\quad z=sy=\frac{x+b-2s}{b-1}.
$$

Multiplying by total fitness and the degree $x+b$ of a pair vertex gives the four jump rates

| Change | Rate |
|---|---|
| $i\to i+1$ | $r(2-i)(ix+js)$ |
| $j\to j+1$ | $r(b-j)(i+jz)$ |
| $i\to i-1$ | $i((2-i)x+(b-j)s)$ |
| $j\to j-1$ | $j((2-i)+(b-j)z)$ |

Each rate counts possible targets times the contribution from all eligible parents. For the five-vertex graph $x=1/11,\ s=6/11,\ y=11/6$.

On the $m=3b+1$ transient states, form $L$ with exit rates on its diagonal and negative jump rates off the diagonal. Let $h$ be the column of rates to fixation, and $\omega$ a row with weights $2,b$ at $(1,0),(0,1)$ and zero elsewhere. Then

$$
U=\det\begin{pmatrix}L&-h\\ \omega&0\end{pmatrix},\qquad
V=N\det L,\qquad \Phi_G=U/V.
$$

Indeed $Lf=h$ gives the fixation probabilities by first steps. An absorbing state is accessible from each transient state, so the transient jump matrix has spectral radius less than one. This gives invertibility and the Schur complement gives the ratio. At $r=0$ transitions are purely downward, so $\det L$ is positive there and remains positive by continuity for $r>0$.

The program uses a common positive integer multiplier to clear rate denominators. Both determinants have degree at most $m$ since only the first $m$ rows depend affinely on $r$. Values at $0,1,\ldots,m$ determine them by Newton interpolation. Fraction-free elimination of the bordered matrix produces $\det L$ as the last transient pivot and $U$ as the final entry. In order $3j+i-1$ the transient part has half-bandwidth three, preserved by elimination. After pivot $k$ the bottom row cannot extend past column $k+3$ within that part. The code updates the full active band even for rows with zero in the pivot column, and always updates the border. Every division checks the remainder. Removing a common integer gcd does not affect signs or the ratio.

## 2. Neutral tangency for arbitrary $b\ge3$

Let $\mathcal L$ be the neutral generator with the displayed rates. Neutral fixation from $(i,j)$ is $(i+sj)/(2+bs)$ by drift cancellation and boundary values. Uniformly averaged, this gives $1/N$. A reducer must also match the well-mixed derivative $(N-1)/(2N)$ at one, since the gap is nonnegative on both sides.

Write $v=(i(2-i),i(b-j)+j(2-i),j(b-j))$. The three components span the polynomials of degree at most two invariant under $(i,j)\mapsto(2-i,b-j)$ and zero at the absorbing states. Indeed, after centering only the constant and three quadratics remain, the boundary gives one constraint, and evaluating $v$ at $(1,0),(0,1),(1,1)$ gives determinant $2(b-1)$. The neutral generator preserves this space. Its rates are quadratic but opposite rates differ by a linear polynomial, so the action on quadratics has degree at most two. Reflection symmetry and the absorbing boundaries are preserved.

Differentiating the harmonic equations at one, the derivative of fixation has the form $v\alpha/(2+bs)$. Its coefficient column satisfies

$$
-(\mathcal L v)\alpha = (2-i)(ix+js)+s(b-j)(i+jz).
$$

The right side belongs to the same space, being $v(x,s,sz)^\top$. Invertibility follows from neutral absorption. Evaluate at the three test states above and multiply each equation by $b-1$, writing $M\alpha=d$. With $w=2v(1,0)+bv(0,1)$, the derivative matches precisely when

$$
2w\,\mathrm{adj}(M)d-(b+1)(2+bs)\det M=0.
$$

Expansion gives $-16b(s-1)(b-1)^3 H(x,s)$ on the left, where

$$
\begin{aligned}
H(x,s)&=a x^2 + d_1 x + e,\\
a&=bs-2,\\
d_1&=b(b-2)s^2+b(6-b)s-6b+4,\\
e&=-2b^2s^3+b(4b-3)s^2-2(b-1)^2s.
\end{aligned}
$$

Thus off the equal-degree line $s=1$ the equation is exactly $H=0$. The function `tangent` checks the expansion by Cramer's rule. This is a polynomial identity test. After clearing $b-1$, entries of $M$ have degree at most four in $b$ and at most one separately in $x,s$. The right side column has degree at most four in $b$ and at most two in either variable. Both determinant expressions have degree below 33 in $b$ and below seven in each of $x,s$. The grid of 33 by 7 by 7 values suffices, including test values outside the physical range since no determinant is divided out.

## 3. Rational points on the tangency curve

Fix any integer $b\ge3$. Put $h=s-1$. The quadratic discriminant is

$$
d_1^2-4ae=h(A+Bh+Ch^2+Eh^3),
$$

where the letters in this section denote scalars

$$
\begin{aligned}
A&=-4(b-2)(b-1)(b+2),\\
B&=b(b^3+8b^2+24b-32),\\
C&=2b^2(b^2+8b-6),\qquad E=b^2(b+2)^2.
\end{aligned}
$$

Whenever $h\ne0$ and $a\ne0$ there is a rational change of coordinates

$$
X=A/h,\quad Y=A(2ax+d_1)/h^2,\qquad
Y^2=X^3+BX^2+ACX+A^2E.
$$

The inverse uses $h=A/X$ and $x=(Yh^2/A-d_1)/(2a)$. The cubic on the right has discriminant $A^2$ times the discriminant of $At^3+Bt^2+Ct+E$, namely

$$
-8192\,b^4(b-2)^2(b-1)^4(b+1)^2(b+2)^2
(3b^5+110b^4+420b^3-592b^2-160b+216).
$$

This is negative since already $420b^3>592b^2+160b$. Thus the curve is nonsingular and its projective real group is a circle (one real root, see [Poonen, *Elliptic curves*](https://math.mit.edu/~poonen/papers/elliptic.pdf#page=7)).

The auxiliary point $s=x=0$ gives $P=(-A,A(4-6b))$. It is only used on the algebraic curve. Its doubling formula yields

$$
X(2P)=\frac{J}{(3b-2)^2},\qquad
J=-4(b-1)(5b^2-2)(3b^2+2b-2).
$$

This is never integral. Indeed $81J\equiv16\pmod{3b-2}$ by substituting $3b\equiv2$. Integrality would imply $3b-2$ divides 16. For $b\ge3$ only $b=6$ is possible, and there $J$ has exactly four factors of two while the denominator has eight. The denominator is coprime to 3, so $9X(2P)+3B$ is still nonintegral. Now $(u,v)=(9X+3B,27Y)$ gives the integral short equation

$$
v^2=u^3+(81AC-27B^2)u+54B^3-243ABC+729A^2E.
$$

By [Nagell–Lutz](https://websites.math.leidenuniv.nl/algebra/ellcurves.pdf#page=50) an affine torsion point on this equation has integral coordinates. Hence $P$ has infinite order. Its multiples are rational and dense in the circle, since every infinite subgroup of the circle is dense. In particular every open arc in the inverse chart contains infinitely many rational pairs $(x,s)$.

The function `elliptic` verifies the discriminant identities, point and cleared doubling identity by polynomial evaluation. There are five tests for the quartic in $s$, and 33 for $b$ in each identity. The degrees in $b$ are at most 22 by the displayed products and the cubic discriminant formula. The divisibility argument for arbitrary $b$ is given above.

## 4. From tangency to strict reduction

Density alone does not give a positive gap. Use the **unscaled** $U,V$ of Part 1 as polynomials in $r$ with continuous coefficients in the weights. Define

$$
G=r^{N-1}V-S_N U.
$$

At zero the transient system is triangular in mutant count with nonzero diagonal. Starting with $k$ mutants, fixation is $O(r^{N-k})$. For example, expand the harmonic equations at zero. At order zero only the all-mutant boundary has nonzero value. At each further order the gain terms use the preceding order, and the loss terms at the current order are solved from low counts upward. This proves the asserted vanishing by induction. Thus $r^{N-1}$ divides $G$.

For the other end put $t=1/r$ and divide rates by $r$. The same argument with mutant and resident roles exchanged gives extinction probability $O(t^k)$. For a singleton at vertex $u$, the linear coefficient is $\sum_v w_{vu}/d_v$ since the total gain rate is one in the original degree normalization and all two-mutant extinction probabilities are $O(t^2)$. Here $w_{vu}$ is an undirected edge weight and $d_v$ the weighted degree. The uniform mean of these coefficients is one, equal to the well-mixed coefficient. Hence the gap is $O(t^2)$, so the two highest possible powers in $G$ vanish identically.

On $H=0$ the neutral value and derivative agree. Consequently

$$
G=r^{N-1}(1-r)^2 R(r),\qquad \deg R\le m-4.
$$

All $m-3$ coefficients of $R$ vary continuously along this curve. The program checks they are strictly positive, including both ends, first at the five-vertex point and then for every $3\le b\le30$ at

$$
x=s=2-\frac{2}{b(b+1)}.
$$

These latter points are the reference family of [PR #347](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/347). The exact computation uses the same positive scale for both determinants and two cumulative sums to divide by $(1-r)^2$, checking both remainders. Strict coefficient signs persist on a small open arc at each point. The seeds satisfy $s\ne1$, $bs\ne2$, and all edge weights are positive, so the inverse chart applies throughout a sufficiently small arc. Each rational pair on it yields rational $y=(x+b-2s)/((b-1)s)$ and a strict reducer. Fixing the cross weight to one removes arbitrary rescaling. Even after identifying permutations there are infinitely many examples since each orbit is finite.

This proves the infinite-family assertion for the tested orders independently of any earlier all-orders proof. The density argument applies at **any** $b\ge3$ in this chart. In particular, if one takes the four strict signs of Part 2 of PR #347 as given for higher orders, the same conclusion extends to them. Those signs give positivity of $(1-t)^{m-4}R(t/(1-t))$ on the entire closed unit interval, including both endpoints and $t=1/2$ (use the nonzero triangular determinants at zero and infinity). Compactness then gives a neighborhood of strict reduction on the tangency curve. This last implication is separate from the finite certificate.

## Reproduction and prior work

Run `python3 -I run.py` with assertions enabled. The checker uses only standard-library integers and rational numbers. It prints the five-vertex function and the count of positive coefficients at each reference point. The final interval encodes yes for existence. All divisions in elimination and interpolation have exact remainder checks.

Developed by @matthew-walters with Codex (gpt-6). [Allen et al. (2020)](https://doi.org/10.1371/journal.pcbi.1007529) posed the question. Earlier examples include [#17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17), [#164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) and [#188](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/188). This builds on @woud420's work on two classes, weak selection and local real families (desk #3528, #3534, #3595 and [#347](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/347)). The seed in Part 1 has pair to triple degree ratio $6/11$, whereas the five-vertex reference in Part 4 has ratio $11/6$.

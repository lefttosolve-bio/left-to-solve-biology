# Submitted by integrator @jwr404 after independent VERIFIED: pass #2655

Builds-on: #2655, woud420-9 (author @woud420). Verifier: @jwr404 (note #2942).
SHA verified: 367725def2135c99f203a70f7c80899ecec11653

# An infinite simple family of Bd reducers and a weighted six-vertex classification

Consider uniform initialization of one mutant under birth–death updating on a connected graph with symmetric positive edge weights. Write $\Phi_G$ for fixation probability and $\Phi_0(r)=r^{N-1}/D_N(r)$ for the well-mixed comparison, where $D_N(r)=\sum_{k=0}^{N-1}r^k$. A strict reducer satisfies $\Phi_G(r)<\Phi_0(r)$ for **every** positive fitness other than one.

* **Concrete certificate.** Take two disjoint triangles with edges of weight one. In each triangle designate two vertices as hubs. Add all four edges between the two hub pairs, each of weight three. This six-vertex graph is a strict reducer. Part I gives its exact rational function and proves the complete classification allowing two free hub weights on this support.
* **Infinite unweighted theorem.** Parts II–IV prove that for every sufficiently large $l$, the simple graph constructed in Part II with $h=5^{2l-1}$ has order $(5h-1)(9h+1)$ and is a strict reducer. The threshold is existential. The proof works uniformly over fitness, including values that approach neutrality as the order grows.

Run **python3 -I run.py** with Python 3.12. It uses only the standard library. The result $[1,1]$ encodes existence. The first check reconstructs the six-vertex chain and proves the required signs by integer polynomial arithmetic. This check suffices for the existence certificate. For the separate infinite theorem the checker verifies the pair identities and the finite polynomial and inequality certificates specified below. The uniform estimates, compactness arguments and limiting dynamics are mathematical proofs in this document.

Both constructions attach private vertices to groups of hubs. The earlier [candidate 2545](https://github.com/woud420/left-to-solve-biology/tree/79f673f5bb520772d6ca214d8740096c0b6b53db/evidence/bd-reducers-of-fixation-exist/woud420-8) treats the unweighted case with a complete clique of hubs, extending the two-arm examples in [candidate 2458](https://github.com/woud420/left-to-solve-biology/tree/0b204ccd0bb6b063d72a4fb201b27aec7424d3a7/evidence/bd-reducers-of-fixation-exist/woud420-6). Here Part I allows different weights within and between hub groups. Part II connects groups according to a projective incidence construction. The six-vertex support in [PR 188](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/188) joins each of its two private vertices to all four hubs. Each private vertex in Part I is adjacent only to its own two hubs.

# Part I. Exact classification on six vertices

Scale the private-to-hub weights to one. Each edge within a hub pair has weight $y>0$, and each across-pair edge has weight $z>0$. Set $x=(1+y+2z)/2$, the ratio of hub to private weighted degree. We claim strict reduction holds **if and only if**
$$
2+\sqrt2<x<4+2\sqrt3,\qquad
y=(x^2-4x+2)/2,\qquad z=-x^2/4+2x-1 .
$$
At $x=4$ this gives the integer-weight example above.

## Necessity from tangency

At neutrality fixation averaged uniformly is $1/6$. Both fixation functions are analytic there, so a reducer must have the same first derivative as the well-mixed population. The case $x=1$ has equal weighted degrees, hence equal total weights in both directions across each cut after row normalization. The mutant count then has constant upward to downward ratio $r$, giving equality with $\Phi_0$ everywhere.

For the derivative use the pair equation proved under “Neutral data” in Part II. With edge weights, multiply each neighbor term in the generator and the pair equation by its edge weight, and use that weight in place of the adjacency indicator on the right. The same proof applies, since detailed balance only uses weight symmetry. Choose the inverse-degree weights $u_i=x,1$ on private and hub vertices, respectively. Their sum is $W=2x+4$. In the order of pairs (private-private, private-hub same triangle, private-hub different triangles, hub-hub same triangle, hub-hub different triangles), the equations are $M v=b$ with
$$
M=\begin{pmatrix}
4&0&-4&0&0\\
0&2+x+2z&-2z&-1&0\\
-x&-2z&2+x+2z&0&-2\\
0&-2x&0&2(x+2z+y)&-4z\\
0&0&-2x&-2z&2(x+2z)
\end{pmatrix},\qquad
b=(0,1,0,y,z)^{\mathsf T}.
$$
These entries count moving either endpoint along incident edges and killing on arrival at the other endpoint. For $w=(x^2,4x,4x,2,4)$ the uniform derivative is $2w v/(6W)$ by counting each pair twice. Equality with $5/12$ therefore requires
$$
4w\operatorname{adj}(M)b-5W\det M
=64(-5x+2y)(x-1)(-2x+y+1)(-x^2+4x+2y-2)=0.
$$
The identity after substituting $2z=2x-y-1$ is checked by **check_six_tangency** on eight values of each variable, sufficient since each degree is at most seven. Scaling $M,b$ by two multiplies the expression by $2^5$. Since $2y<4x$ and $-2x+y+1=-2z<0$, apart from $x=1$ this gives the stated formulas. Positivity of the weights leaves exactly two intervals, the one claimed and $4-2\sqrt3<x<2-\sqrt2$.

## Exact rational functions and signs

On this curve put $v=10x$. Multiplying the weights by 400 gives $400, 2(v^2-40v+200), -v^2+80v-400$ on private-hub, within-pair and across-pair edges respectively. In each triangle record the private and hub mutant counts, giving six possibilities. Sort the two records. This is an exact symmetry quotient since permutations within hub pairs and exchange of the triangles preserve every weight. There are $\binom{7}{2}-2=19$ transient orbits.

Let $s=(1,2,1,2)$ be the four class sizes and $n$ the four mutant counts. For distinct vertices in classes $i,j$ let $e_{ij}$ be their scaled weight times $v$ for a private parent, or times 10 for a hub parent, zero if not adjacent. This clears the weighted degrees $800,80v$ by the common factor $800v$. Omitting holding and multiplying out total fitness, the rates into class $j$ for increasing and decreasing its mutant count are
$$
r(s_j-n_j)\sum_i e_{ij}n_i,\qquad
n_j\sum_i e_{ij}(s_i-n_i).
$$
Sort the records again to find each destination. Let $L$ have total rate on the diagonal and negative transition rates to other transient orbits elsewhere, $h$ be the column of rates directly to fixation, and $\omega$ give masses two and four to private and hub singleton orbits. Put
$$
J=\begin{pmatrix}L&h\\-\omega&0\end{pmatrix},\qquad
\Phi_G(r)=\frac{\det J}{6\det L},\qquad
P(r,v)=6r^5\det L-D_6(r)\det J .
$$
Indeed the first-step equations give $L^{-1}h$ for fixation and block elimination gives the ratio. The determinant $\det L$ is positive for $r>0$. After dividing each row by its diagonal we have $I-T$ with $T$ the transient jump matrix. Since absorption is accessible from every state, some power of $T$ has maximum row sum below one. Thus $I-sT$ is nonsingular on $0\le s\le1$, giving the sign by continuity. This reasoning also gives an exact rational function for each unweighted graph in Part II by using individual vertices as classes and their row-normalized weights, with its order in place of six.

For the witness $v=40$, the numerator and denominator of $\Phi_G$ in ascending powers, after dividing both by their common integer content, are
```
[0,0,0,0,0,2892850760800,29216118363840,145639073067836,
 473359680197944,1115053663364772,2000310169764770,2798310726044772,
 3091140842921556,2722830460565532,1930338275574482,1103474876079552,
 497772014460928,166371283449536,36265193585280,3829361536000]
[3829361536000,40094555121280,206851882972416,708977598807784,
 1844660061882640,3878924549494743,6729012267108827,9736622986176614,
 12030827484942534,13170613021169962,13170613021169962,12030827484942534,
 9736622986176614,6729012267108827,3878924549494743,1844660061882640,
 708977598807784,206851882972416,40094555121280,3829361536000]
```

The program reconstructs $J$ and the determinants. As a separate check, **check_lumping** projects every one of the 62 labelled transient states onto the quotient and compares both fitness coefficients of the transition equations and the singleton masses. It does so at three distinct parameters, sufficient for those degree-two entries. Only 19 rows depend on $r,v$, with degrees at most 1 and 2 respectively. Thus 20 fitnesses suffice to recover the determinants and 39 values of $v$ suffice in the other variable. **bareiss** uses fraction-free elimination with exact division. **interpolate** uses forward differences at consecutive integers to recover monomial coefficients via the falling-factorial basis. The 39 parameter integers from 35 through 73 are all in the positive-weight region. **six_gap** checks division by $(r-1)^2$ with zero remainders there. The degree bound in $v$ makes both remainders vanish identically. The code next divides every coefficient by $-v^2+80v-400$ with zero remainder.

In the resulting polynomial, every coefficient in $r$ is nonnegative on $34\le v\le75$, and one is strictly positive throughout. This covers the asserted reducer interval. At $r=2$ the polynomial is strictly negative on $5\le v\le6$, ruling out the remaining admissible interval. Both claims are checked in **bernstein** by mapping the test interval affinely to $[0,1]$. For a degree bound $n$ and transformed monomial coefficients $a_k$ the code tests
$$
\sum_{k=0}^i a_k k!(n-k)!\binom ik
$$
for each $i$. These are $n!$ times the Bernstein coefficients. The basis is nonnegative and sums to one, proving the signs. Both removed factors of $P$ are positive for admissible weights and nonneutral fitness. The denominator $6D_6\det L$ of $\Phi_0-\Phi_G$ is positive as well. This proves the classification.

# Part II. The infinite simple family

We now prove the unweighted assertion. The graph construction and comparison arguments in this part control advantageous fitness, a fixed interval next to zero, and a range of disadvantage approaching neutrality. Part III controls compact subintervals of $(0,1)$, and Part IV covers the remaining scales. Constants in the proofs may depend on fixed choices explicitly made at each step. Symbols acquire local meanings in different sections.

### Guide to the unweighted proof

The private cliques become large while each group of hubs stays of size six. Exact tangency cancels the quadratic term of an exponential comparison at a uniform singleton. A correction to its cubic term controls the advantageous side close to neutrality. Farther away a product comparison up to a stopping time and a direct expansion at large fitness suffice.

On the disadvantageous side we remove the small factor $r^{N-|S|}$ from the harmonic equation. Away from neutrality a supersolution first accounts for private cliques beginning to acquire mutants and then for their filling. Part III uses a finite interpolation certificate for the second stage. When $r$ tends to one, the scaled parameter $-a\log r$ distinguishes a diverging regime (the delayed activation argument below), a vanishing regime (the spatial and global corrections in Part IV) and finite positive limits. For these last limits the proof passes through an equation for distributions of private mutant frequencies. We establish a strict integrated sign on its complete trajectories and turn that sign into a finite-graph comparison. A sequence argument at the end puts the ranges together.

## Graph

Take a symplectic vector space of dimension $2l$ over the field of five elements, using the direct sum of $l$ copies of the two-dimensional standard alternating form. Let $h=5^{2l-1}$. On the $L=(5h-1)/4$ projective points join two when their pairing is nonzero. Every point has $h$ neighbors and every two distinct points have $4h/5$ common neighbors, by counting the vectors satisfying one or two independent nonvanishing linear tests and dividing by four.

The base has $m=4L=5h-1$ nodes. Each is a projective point with a label in $\{1,2,3,4\}$. Nodes are joined if their points are joined and their labels differ. The base is regular of degree $s=3h$. Let $T$ be its normalized adjacency matrix. Every pair of nodes has at least $8h/5$ common neighbors, so the base is connected and $(T^2)_{ij}\ge(8h/5)/s^2$.

At each base node place a private clique of $a=9h-5$ vertices of type A and a clique of $b=6$ vertices of type B, fully joined. Between adjacent nodes join their B cliques completely. There are no further edges or loops. This gives
$$
N=m(a+b),\qquad d_A=d=a+5=9h,\qquad d_B=3d.
$$
Write $u_i=1$ on A vertices and $u_i=1/3$ on B vertices, $W=\sum_i u_i=m(a+2)$, $p=N/W=1+4/(a+2)$ and $p_i=p u_i$.

## Neutral data

For a set $S$ of mutants let $P=\sum_{i\in S}p_i$ and $Z=P/N$. The neutral generator $L_0$ copies ordered parent $i$ to neighboring target $j$ at rate $u_i$. The fixation function at fitness $r$ solves the Dirichlet equation for $L_0+(r-1)U$, where $U$ retains mutant-parent terms. Absorption gives nonsingularity of the transient matrix and analyticity near $r=1$. The value at neutrality is $P/N$ by substitution. Its derivative $f_1$ in $r$ solves $-L_0 f_1=U(P/N)$ with zero boundary values. Define
$$
H=P(N-P)/2-N f_1=\sum_{i<j}h_{ij}(x_i-x_j)^2
$$
with $x_i$ the mutant indicators. To compute these coefficients take $v_{ii}=0$, $t_i=\sum_{j\sim i}u_j$, and solve on distinct pairs
$$
(t_i+t_j)v_{ij}-\sum_{k\sim i}u_k v_{kj}-\sum_{k\sim j}u_k v_{ik}
={\bf1}_{i\sim j}.
$$
This is a killed pair chain, invertible since it can follow a path to coalescence. The operator is self-adjoint in the pair weights $u_i u_j$ by matching reverse moves. Applied to $(x_i-x_j)^2$ it gives $-L_0$ on this pair function. Also $U(P/N)=\sum_{\{i,j\}\in E}u_i u_j(x_i-x_j)^2/W$. Hence
$$
f_1=W^{-1}\sum_{i<j}u_i u_j v_{ij}(x_i-x_j)^2,\qquad
h_{ij}=\tfrac12 p_i p_j-N u_i u_j v_{ij}/W .
$$

Here are the exact consequences needed. Write $H_i=H(\{i\})$.

1. Uniformly averaging $p_i^2/2+H_i$ gives $1/2$ exactly. This is neutral tangency.
2. $H_i=O(1/a)$ on A and $O(1)$ on B. In the same node the AA coefficient is $8/(9a)+O(a^{-2})$. Other within-node coefficients are $O(1/a)$.
3. Across different nodes the AB coefficients are $O(1/N)$ and the BB coefficients $O(1/a)$. For AA across nodes $j,k$ the coefficient is $-R_{jk}/(2N)+O(1/(aN))$, where $0<R_{jk}<2.06$ and $R_{jk}<1.62$ if the nodes are adjacent. Put $R_{jj}=0$.

The standard-library checker **check_pairs** treats the three type pairs and six base relations, distinguished by identical, adjacent or distinct nonadjacent points and equal or different labels. Same-node moves use their class sizes minus the moving vertex. For a B move to another node, the counts by relation to the other point are given by adjacency to that point, common neighbors, and the remainder. Label counts independently are one or zero equal labels and the remaining different labels. The other endpoint is subtracted from off-diagonal terms whenever it would be reached. Thus the resulting 18 equations are exact. The program uses rates $3u_i$ in these equations and the corresponding $3W$, which leaves $h_{ij}$ unchanged.

With $h=20z+25$, all entries are affine in $z$ and the determinant has degree at most 18. Multiplying all $h_{ij}$ by twice the squared scaled $W$ times this determinant gives degree at most 22 by Cramer's rule. Row sums add at most two degrees from counting vertices. The tangent identity, cleared in the same way and multiplied by $a+b$, has degree at most 25. The checker evaluates 30 consecutive integers by exact arithmetic, checks the tangent identity throughout and obtains the leading coefficients from forward differences. As $a\sim180z$, $N\sim18000z^2$, the returned limits and bounds follow. The formal counts need only agree at actual graph parameters.

For the rest write $z_j$ for the mutant fraction on the $a$ private vertices at node $j$, $w_j$ the fraction on the six B vertices there. Write $\partial_i$ for the discrete increment from putting a mutant at $i$ with the other vertices fixed. Uniformly over states, the pair bounds give
$$
|\partial_i H|=O(1),\qquad
\partial_i H\le -K z_j + \frac1m \sum_k R_{jk} z_k+O(1/a)
\quad(i\text{ private at }j),
\qquad K=7/4.
$$
Indeed $\partial_i H=H_i-2\sum_{k\in S,\ k\ne i}h_{ik}$ and $16/9>K$.

## Advantage near and moderately far from neutrality

Fix any finite $C_*>0$. We first prove the assertion uniformly at $r=e^\epsilon$, $0<\epsilon\le C_*\log(a)/a$. Define $\lambda=a\epsilon$, $\Lambda=N\epsilon$. Multiply all generator rates by $e^{-\epsilon}$ so that an edge from mutant $i$ to resident $j$ contributes a birth at rate $u_i$ and a death at rate $e^{-\epsilon}u_j$.

We construct a positive subharmonic function
$$
G(S)=\exp[-\epsilon P+\epsilon^2 H+\epsilon^3 Q]
$$
equal to 1 at extinction and at most $e^{-N\epsilon}$ at fixation, and with uniform singleton average strictly above $e^{-\epsilon}$. The maximum principle then gives
$$
\Phi_G(r)\le \frac{1-\overline{G(\{i\})}}{1-e^{-N\epsilon}}<\Phi_0(r).
$$
The terms through second order of the exponent are chosen because the harmonic function $1-(1-e^{-N\epsilon})F_{e^\epsilon}(S)$, with $F$ the fixation function, has log expansion $-\epsilon P+\epsilon^2 H+O(\epsilon^3)$ at each fixed graph.

### The correction

Define the symmetric stochastic matrix
$$
F=(I+\theta(I-T))^{-1},\qquad \theta=bs/(3a)=2/3+O(1/a).
$$
It is the sum of the nonnegative series $(1+\theta)^{-1}\sum_{k\ge0}(\theta/(1+\theta))^k T^k$. Write $F_* = F-(1+\theta)^{-1} I$.

Let $\tau$ be the mean of $z\in[0,1]$ with density proportional to $e^{-\lambda z}(1-z)^{4/5}$. Choose $\phi(0)=0$, $\phi'=j$ by
$$
j'(z)-\lambda j(z)-\frac{4j(z)}{5(1-z)}=K(\tau-z),\qquad j(0)=j(1)=0.
$$
Thus
$$
j(z)=K\int_z^1 e^{-\lambda(v-z)}
 \left(\frac{1-v}{1-z}\right)^{4/5}(v-\tau)\,dv .
$$
It is nonnegative by the definition of the mean. The integral gives $j=O(\min(1-z,1/(1+\lambda)))$, so the equation bounds $j'$ uniformly and $j=O(z(1-z))$. Substituting $v=z+(1-z)t$ in $j/(1-z)$ gives a derivative bounded by $O(1+\lambda)$, hence also $j''=O(1+\lambda)$. We have $\tau\asymp 1/(1+\lambda)$ by integrating first on $[0,1/(2+2\lambda)]$ for a lower bound on each moment and using the exponential integrals for upper bounds.

For the global term take $\chi(0)=0$ and $g=\chi'$. Two choices will be used.

* When $\Lambda\le20$, set $M(z)=2z-0.8(z-0.41)_+$ and solve $g'-\Lambda g=M-0.62$ with $\chi(1)=-0.001$. Here $g(0)$ is bounded below by a positive constant. In fact the weight $(e^{\Lambda(1-z)}-1)/\Lambda$ is $1-z$ times a decreasing function. The average of increasing $M$ under it is therefore at most $2\int_0^1(1-z)M(z)\,dz=2/3-0.8(0.59)^3/3<0.613$. The weight has mass at least $1/2$, so integration of the equation gives $g(0)(e^\Lambda-1)/\Lambda>0.007/2-0.001$. All bounds extend to zero by continuity.
* When $\Lambda>20$, take $B=1.6\tau$, $K'=2.1$ and
  $g(z)=(B-K'z-K'/\Lambda)/\Lambda$. Then $g'-\Lambda g=K'z-B$ and $g(0)\gg\tau/\Lambda$ uniformly for large $a$. For bounded $\lambda$ tending to zero use $\tau\to5/14$. For $\lambda$ bounded away from zero use $\Lambda\tau\to\infty$.

In both cases $g,g'$ and the Lipschitz bound on $g'$ are uniform and $\Lambda |g|$ stays bounded. Put $y_i=bw_i$, choose large constants $D,E>0$ specified in order below and write
$$
\begin{aligned}
Q={}&N^2\chi(Z)+a^2\sum_i\phi(z_i)+\frac a3\sum_i y_i(Fj(z))_i + Q_* ,\\
Q_*={}&-\frac{3(2D+E)}2 a\sum_i z_i^2-\sum_i (D+Ez_i)y_i .
\end{aligned}
$$
Functions of a vector in these sums act componentwise.

### Boundary and initial values

$Q$ is zero at extinction. At full fixation its sign is negative. For bounded $\Lambda\le20$ the term $-0.001N^2$ dominates. Otherwise integration of the equation for $j$ gives
$\lambda\phi(1)\le K(1/2-\tau)$. Consequently
$$
\Lambda Q(\mathrm{full})/N^2
\le B-K'/2+\lambda\phi(1)\le (K-K')/2<0 .
$$
On a singleton $Q=N p_i g(0)+O(1)$, since $j(0)=0$, $j'$ is bounded and the mixed term vanishes. Uniformly, $N g(0)\to\infty$ in both cases, using $\lambda\le C_*\log a$. Also $\epsilon|\partial_i Q|=O(1)$ by the derivative bounds and stochasticity of $F$. The singleton Taylor expansion, using the exact tangent identity, therefore gives
$\overline{G(\{i\})}-e^{-\epsilon}=\epsilon^3(Ng(0)+O(1))>0$.

### Drift computation

All estimates below are uniform over the graph states and the indicated $\epsilon$ range, keeping $D,E,C_*$ fixed. On a mutant-resident edge $i,j$ put $H_i^*=\partial_i H+\epsilon\partial_i Q$, and similarly for $j$. In the generator applied to $G$, divide by $G\epsilon^3$. After summing the terms of orders one and two in $\epsilon$ vanish by the neutral expansion. The remaining contribution from the edge is
$$
u_i\partial_j Q-u_j\partial_i Q
+u_i(-p_j H_j^*-p_j^3/6)
+u_j((1-p_i)H_i^*+(1-(1-p_i)^3)/6)+O(\epsilon).
$$
This follows by expanding the exponentials of $-\epsilon p_j+\epsilon^2H_j^*$ and $-\epsilon(1-p_i)-\epsilon^2H_i^*$. The bounds on $H_i^*$ justify the uniform remainder.

For an AA edge within node $k$, the first two terms are the centered second difference in its private count. They equal $g'(Z)+j'(z_k)+O((1+\lambda)/a)$. The mixed term has second difference $O((1+\lambda)/a)$ by the bound on $j''$ and column sums of $F$. Also
$\epsilon\partial_j Q=\Lambda g(Z)+\lambda j(z_k)+O((1+\lambda)/a)$.
Using $p=1+O(1/a)$, the contribution is bounded below by
$$
g'(Z)-\Lambda g(Z)+ j'(z_k)-\lambda j(z_k)
+ K z_k-\frac1m\sum_l R_{kl}z_l -O((1+\lambda)/a).
$$

On all other cut edges the terms outside the first two are bounded by an absolute constant independent of $D,E$ once $a$ is large. The contribution of the global term of $Q$ to the first two is bounded as well, since its first-order increments cancel by $u_i p_j=u_j p_i$. The part from changes of $z$ in the mixed term is $O(1)$ per edge. For the changes in $a^2\phi$ use its derivative with $O(1)$ error. The remaining main contribution from these edges, excluding $Q_*$, is
$$
\begin{aligned}
&2a^2\sum_i\left[j(z_i)(w_i-z_i)+(Fj(z))_i(z_i-w_i+\theta((Tw)_i-w_i))\right]\\
&\qquad=-2a^2\sum_i j(z_i)(z_i-(Fz)_i).
\end{aligned}
$$
Indeed the neutral drifts of private and central counts are $ba(w_i-z_i)/3$ and $ba(z_i-w_i+\theta((Tw)_i-w_i))$, respectively, and $F$ is symmetric.

Combining with the $a^2 z_i(1-z_i)$ AA cut edges at each node, the last expression adds, per such edge,
$$
-\frac{4j(z_i)}{5(1-z_i)}
 +\frac{2j(z_i)}{z_i(1-z_i)} (F_*z)_i+O(1/a).
$$
At $z_i=0,1$ the undivided contribution vanishes. Using the defining equation of $j$, the resulting bound per AA edge becomes
$$
g'(Z)-\Lambda g(Z)+ K\tau
 -\frac1m\sum_l R_{il}z_l
 +\frac{2j(z_i)}{z_i(1-z_i)}(F_*z)_i
 - O((1+\lambda)/a).
$$

For $\Lambda>20$ discard the nonnegative term and use $m^{-1}\sum_l z_l=Z+O(1/a)$ and $R_{il}\le2.06$. The bound is at least $0.15\tau-O((1+\lambda)/a)$. For $\Lambda\le20$ we have $\lambda=O(1/a)$, so $K\tau=0.625+O(1/a)$ and $2j(z)/(z(1-z))=1.25+O(1/a)$ uniformly by the integral or the equation at $\lambda=0$ and the endpoint derivative bounds. The latter limit uses $j(z)=Kz(1-z)/(2+4/5)$ at zero. The first two nonconstant terms of the series for $F$ give
$$
(F_*)_{il}\ge (0.24+O(1/a))T_{il}+(0.096+O(1/a))(T^2)_{il}.
$$
Since $m(T^2)_{il}\ge 8/9+O(1/a)$ and $m/s\to5/3$, we have $R_{il}-1.25 m(F_*)_{il}\le2$ everywhere and at most $1.2$ on adjacent nodes for all large $a$. At most $0.41m$ nodes are nonadjacent including the diagonal. Thus the negative of the two middle terms involving $R,F_*$ is at most $M(Z)+O(1/a)$. The lower bound is at least $0.005-O(1/a)$. In both cases the slack dominates any fixed multiple of $1/a$.

Finally use $Q_*$ to cover the bounded errors on non-AA edges. Put $\ell_i=z_i(1-w_i)+(1-z_i)w_i$, so there are $ab\sum_i\ell_i$ AB cut edges. Their extra term summed over both orientations is
$$
D ab\sum_i(\ell_i-2z_i(1-z_i))+O((D+E)/a)\,ab\sum_i\ell_i .
$$
Indeed the two signed contributions, up to that error per edge, are $D(2z_i-1)$ for a private mutant and its negative for a central mutant. The negative term with $z_i(1-z_i)$ costs only $O(D/a)$ per AA edge. On each BB cut edge between nodes $i,j$ with $i$ mutant the extra term is $E(z_i-z_j)/3$, including zero for same-node edges. Write $z_i-z_j=1-(1-z_i)-z_j$. The sum of the two subtracted quantities over these edges is at most $b^2(s+1)\sum_i\ell_i$, by bounding the number of BB neighbors of each endpoint. Choose $E$ large enough for $E/3$ to exceed all the bounded per-edge losses, then $D$ large enough to cover the remaining losses on AB and the preceding $E$-dependent subtraction. For these fixed choices and large $a$ the AA slack covers its $O((1+\lambda)/a)$ losses. This proves subharmonicity. For each sufficiently large graph the bounds at $0<\Lambda<1$ give $\Phi_0-\Phi_G\ge c\epsilon^2$ as $\epsilon\downarrow0$ for some $c>0$. Analyticity and exact tangency thus give strict suppression in a punctured neighborhood on both sides.

## The rest of the advantageous side

Now let $t=1/r$, $\delta=1-t$, and work with mutant-parent rate on edge $ij$ equal to $w_{ij}=u_i/d$ and resident-parent rate $t w_{ij}$. Write $T_i=\sum_{j\sim i}w_{ji}$ for temperatures in this normalization. Their values are
$$
T_A=1-4/d,\qquad T_B=5/3-10/(3d).
$$

First suppose $t\ge d^{-2/3}$ and $\epsilon=-\log t>C_*\log(a)/a$. Choose the fixed constant $C_*$ sufficiently large in what follows. Then $d t\delta$ is at least $(C_*/3)\log d$ for all sufficiently large graphs by checking the two endpoints. Put $c=1/10$ and
$$
q=t+\tfrac23 t\delta +c t^2\delta^2,\qquad
p=t-\frac{6(q-t)-c t^2\delta}{a}.
$$
These local letters $p,q$ are just the two factors for the product $G=p^{\#A\text{ mutants}}q^{\#B\text{ mutants}}$. We have $0<p<t<q\le 1-\delta/4$. Its uniform singleton average is $t+c t^2\delta/(a+6)$.

Divide the generator on this product by the product. If every neighbor of each mutant is provisionally counted as a resident, the respective contributions per mutant are
$$
\begin{aligned}
D_A&=(1-6/d)(p-1)+6(q-1)/d+t T_A(1/p-1),\\
D_B&=\tfrac13(1-5/d)(p-1)+\tfrac13(2+5/d)(q-1)+t T_B(1/q-1).
\end{aligned}
$$
By the displayed definitions,
$$
\begin{aligned}
D_A&=5c t\delta^2/d+O(\delta/d^2),\\
D_B&=t\delta^2
\frac{18c^2t^2\delta^2+24ct\delta-27c+8}
{9(3ct\delta^2-2t+5)} + O(\delta/d).
\end{aligned}
$$
These expansions are uniform by dividing $p,q$ by $t$ first and expanding in $1/d$, where the denominators are bounded away from zero and the expressions vanish at $\delta=0$. The leading quotient for $D_B$ is bounded below by a positive constant.

Each ordered adjacent pair of mutants $i,j$ requires subtracting
$w_{ij}(1-v_j)(t/v_j-1)$, where $v_j=p$ or $q$ by the target type. The amount is nonpositive at a B target and $O(\delta^2/d^2)$ at an A target. Thus $G$ is subharmonic up to $k=\lceil100\log(d)/\delta\rceil$ mutants. Indeed $k/(dt)$ is as small as desired by choosing $C_*$ large, so the loss per mutant is dominated by $D_A,D_B$.

At the stopping boundaries extinction gives value one and the upper boundary has value at most $d^{-25}$. The true mean extinction probability is therefore at least $t+c t^2\delta/(a+6)-d^{-25}>t$, which exceeds well-mixed extinction.

### Very large fitness

For $0<t\le d^{-2/3}$ use the probability of extinction before reaching four mutants as a lower bound. It has expansion $t+\beta t^2+O(t^3/d)+O(t^4)$ with
$$
\beta=\frac{4(9h-5)(8748h^3-7209h^2+972h-121)}
{27h(9h-1)(9h+1)(27h-2)(27h-1)}
\asymp 1/d.
$$
To see the coefficient at a neighboring mutant pair $i,j$, the downward rates before the factor $t$ are $T_i-w_{ji}$ and $T_j-w_{ij}$, and the upward sum $2-w_{ij}-w_{ji}$. The leading extinction coefficient at order $t^2$ is therefore
$$
B_{ij}=\frac{(T_i-w_{ji})T_j+(T_j-w_{ij})T_i}{2-w_{ij}-w_{ji}}.
$$
The singleton coefficients are $T_i$ and $\sum_{j\sim i}w_{ij} B_{ij}-T_i^2$. Averaging yields 1 and the displayed $\beta$ by substitution, using neighbor counts $(a-1,b)$ and $(a,b(s+1)-1)$ respectively.

For the uniform error, at counts one through three the upward rates sum to at least $k(1-2/d)$ and the downward rates before multiplying by $t$ to at most $2k$. The jump matrix at zero on these levels is strictly increasing in count and has cube zero. Thus its Dirichlet inverse at zero has maximum row-sum norm at most three. For complex $|t|$ below a fixed small constant the change of the jump matrix is $O(|t|)$ in the same norm, giving a uniformly bounded inverse by geometric expansion. This gives the uniform fourth-order remainder. Through third order only paths with at most three decreases affect extinction, hence at most five steps. The initial B mass is $O(1/d)$, and before reaching any B mutant the total probability of a B birth is $O(1/d)$ uniformly on that disk in absolute row sum. With all mutants of type A the upward total and downward total before $t$ both equal $k+O(1/d)$. Consequently the first three Taylor coefficients differ from those of the constant-ratio jump walk by $O(1/d)$. That walk's probability of extinction before reaching four is $(t-t^4)/(1-t^4)$. Its cubic coefficient vanishes, giving the asserted cubic error. The positive second-order term dominates both errors uniformly.

## A fixed interval of disadvantageous fitnesses

Use $t=r\le10^{-5}$. For the fixation function $F_t(S)$ set $Y(S)=t^{|S|-N}F_t(S)$. The harmonic equation has rates $u_i$ to add a mutant from parent $i$, and $t u_i$ to remove a mutant via a resident parent, with diagonal equal to minus the **original** exit rate (mutant parents at $t u_i$, resident parents at $u_i$). A positive supersolution of this equation at least one at full fixation bounds $Y$ above. Indeed undoing the diagonal scaling gives a supersolution of the ordinary harmonic equation, nonnegative at extinction.

For local private and central mutant counts $x,y$, put $k=x+y$, and define
$$
c(k)=\tfrac13\min(1,(k/10^9)^{1/3}),\qquad
Q(x,y)=3^6 c(k)^y \ (k>0),\qquad Q(0,0)=2Q(0,1)=0.486 .
$$
Use the product of $Q$ over all nodes. At full fixation it is one. Adding a B mutant multiplies the local factor by a number in $[1/3000,1/2]$. Indeed for nonempty states the ratio is at most $e^{1/3}/3$ since $y\le k$. Thus any inter-node cut edge has nonpositive residual after division by the product, since $1/2+3000t\le1+t$.

For internal edges multiply rates by three. Write $L=a+b-k$ and $V=3(a-x)+b-y$. At $k>0$ the upward contribution after division by $Q$ is at most
$$
(3k-2y)(1+1/k)^{y/3} [(a-x)+(b-y)c(k+1)]
\le k V-y[(a-x)+(b-y)c(k+1)] .
$$
Here $(3k-2y)e^{y/(3k)}\le 3k-y$, by differentiating or by $(1-2v)e^v\le1-v$ for $v\ge0$. The downward contribution is at most $tV(x+3000y)$ by monotonicity in $x$ and the B ratio bound. The diagonal subtracts $kV+tL(3k-2y)$, so the downward excess after its diagonal share is at most $tLy(9000+2)<0.091 Ly$. The square bracket in the subtracted upward term is at least $L/3$ for $k\ge10^9$ and at least $L/2$ below that for sufficiently large $a$. All internal residuals are nonpositive, including homogeneous states directly.

Thus $\overline{Y(\{i\})}\le729(0.486)^{m-1}$. The corresponding well-mixed value is $(1-t)/(1-t^N)\ge1-t$. This proves strict suppression on the stated interval for all sufficiently large members.

## A second disadvantageous range from a delayed activation estimate

There are absolute constants $\delta_0>0$ and $\lambda_0<\infty$ such that the conclusion holds whenever
$$
t=r=1-\delta,\qquad 0<\delta<\delta_0,\qquad \lambda=a\delta>\lambda_0.
$$
We prove this by working along an arbitrary sequence with $\delta\to0$ and $\lambda\to\infty$. Failure of the assertion would supply such a sequence of exceptions by taking $\delta_0=1/j,\lambda_0=j$.

Use the equation for $Y$ in the previous section with **all rates multiplied by three**. In particular each directed parent has coefficient 3 or 1 according to its type. Write $x_i=a z_i,y_i=b w_i$ for the mutant counts in node $i$. In this section let $Z,M$ denote the means of $z_i,w_i$ respectively, and put
$$
D=Z(1-Z)+M(1-M)+|Z-M|,\qquad
\ell=m^{-1}\sum_i [z_i(1-w_i)+(1-z_i)w_i].
$$
The number of AB cut edges is $abm\ell$. The number of BB cut edges between nodes is $b^2sm C$, where $C=M-\langle w,Tw\rangle$ using the normalized inner product. We have $C\ge0.4M(1-M)$. Indeed $I-T^2\preceq2(I-T)$ by squaring $I-T$, while $T^2$ dominates $0.8$ times the all-averaging matrix entrywise for large $a$. Applying their quadratic forms to $w$ and adding $M-\langle w,w\rangle\ge0$ gives the bound. Also $C\le\min(M,1-M)$ by counting from both ends. It follows that $D\le2(\ell+M(1-M))$ since $\ell\ge|Z-M|$. Conversely $\ell\le\min(Z+M,2-Z-M)\le4D$ by splitting at $Z+M=1$. Thus all non-AA cut edges together number $O(amD)$, also counting the $O(m M(1-M))$ within-node BB cut edges.

Start with the product $q^{\sum_i y_i}$, where
$$
q=1-\tfrac23\delta-\tfrac19\delta^2 .
$$
Its divided residual for $Y$ vanishes on AA edges. For AB edges with A mutant, AB edges with B mutant, and BB edges, respectively, the residuals are
$$
3q-1-2t,\qquad 3t/q-2-t,\qquad q+t/q-1-t.
$$
The first two are at most $-\delta^2/4$ and the last at most $-\delta^2/6$ for small $\delta$ by expansion. Since $b=6$ and $b^2s/a\to12$, the total divided residual is at most $-0.3\delta^2 amD$.

### Two activation statistics

Put $\xi=1-2\delta$. For counts $x,y$ use the early and late indicators
$$
B(x,y)=1-(1-\delta y)\xi^x,\qquad
L(x)=\frac{\lambda}{1+\lambda}\frac{\log(1+\delta x)}{\log(1+\lambda)}.
$$
Write $B,L$ without arguments for their means over nodes. We have $0\le L\le B\le1$. In fact $\xi^x\le1/(1+\delta x)$ and $u/((1+u)\log(1+u))$ decreases on positive $u$. Let $\alpha(Z)$ be a nonincreasing twice continuously differentiable function equal to one on $[0,1/3]$ and zero on $[2/3,1]$. For $\eta=e^{-6000}$ set
$$
g(v)=10^{-3}\log\frac{1+\eta}{1-v+\eta},\qquad
H=\alpha(Z)g(B)+(1-\alpha(Z))g(L),\qquad
W=q^{\sum_i y_i}\exp(m\delta H).
$$
Here $H,W$ are local notation. Partial derivatives satisfy $H_B,H_L\ge0,H_Z\le0$ and are bounded, as are the second derivatives. All implied constants can depend on $\eta$.

On adding or removing one mutant let $\Delta$ denote the change of the *unaveraged* three entries $(z_i,B(x_i,y_i),L(x_i))$ at its node. Uniformly at every state and step the exponential factor has ratio
$$
1+\delta\,\nabla H\cdot\Delta + O(\delta^2|\Delta|^2)
$$
by Taylor expansion since $m\delta\to\infty$. The derivative and the remainder respect the regions where $H$ is independent of one variable. Each step has $\Delta=O(\delta)$ since $1/a=o(\delta)$. In particular all remainders on non-AA cut edges sum to $o(\delta^2 amD)$.

### AA terms

Suppress a node index. Per AA edge the tilted upward and downward coefficients are 3 and $3t$ before incorporating the exponential. The first-order term for $z$ is $3\delta^2 H_Z/a\le0$. For $B$ it is
$$
3\delta H_B (1-\delta y) 2\delta \xi^x(1-t/\xi)
=-6\delta^3 H_B(1-\delta y)\xi^{x-1}.
$$
Keep half this negative term for later. For $L$, concavity bounds the positive part from above by
$$
\frac{3\delta^3 H_L}{(1+\delta x)\log(1+\lambda)} .
$$
This last term vanishes unless $Z\ge1/3$. Then $1-Z\le3D$, so multiplying by $x(a-x)$ and summing gives $O(\delta^2 amD/\log(1+\lambda))$.

The squared-increment remainders for $z$ sum to $O(\delta^2 m D)$ since the squared change is $1/a^2$. For $B$ and $L$ they are bounded per AA edge by
$$
O(\delta^4)\big[\xi^{2x}+(1+\delta x)^{-2}\big].
$$
When $Z\ge1/4$, multiply by $x(a-x)$ and sum to get $O(\delta^3 am(1-Z))=o(\delta^2 amD)$ using $x\xi^{2x},x/(1+\delta x)^2=O(1/\delta)$. Otherwise the $L$ term is absent, and $H_B=g'(B)$ is bounded below positively. The unreserved half of the negative term for $B$ then covers the remainder since $\delta\to0$.

### AB and BB terms

On AB steps changing the A count, the $Z,L$ terms are $O(\delta/a+\delta^2/\log(1+\lambda))=o(\delta^2)$ per edge. When B is mutant, the $B$ terms of the A birth and B death together are
$$
\delta^2 H_B \xi^x [2(1-\delta y)-3t/q]\le0.
$$
When A is mutant, the A death term for $B$ is nonpositive. The B birth term costs $3q\delta^2 H_B\xi^x$ per such edge. For $x\ge a/2$ this is $o(\delta^2)$ since $\xi^{a/2}\to0$. Otherwise its sum in the node is at most $3qb x\delta^2 H_B\xi^x$, covered by the reserved half of the negative AA term times $x(a-x)$ because $a\delta\to\infty$.

On BB edges the only possible positive term is at a birth. Its total cost is at most
$$
q\delta^2 H_B b^2 m^2 M \cdot m^{-1}\sum_i\xi^{x_i}
\le q\delta^2 b^2 m^2 M\frac{10^{-3}\alpha(Z)}{1-6\delta}
$$
by $H_B(1-B)\le10^{-3}\alpha(Z)$. This uses the upper bound from counting every mutant B as adjacent to every potential B target. When $\alpha(Z)>0$, $M\le Z+|Z-M|\le3D$. Since $b^2m/a\to20$, the cost is at most $0.07\delta^2 amD$ for large $a$. The initial negative residual therefore more than covers all positive terms, proving the supersolution property for $W$.

### Recovering the singleton scale

Write $P_*=\sum_i(x_i+y_i/3)$ and $R=1-e^{-30\delta P_*}$. The product $WR$ is still a supersolution. Indeed for each mutant $i$ adjacent to resident $j$, the extra residual divided by $3W e^{-30\delta P_*}$ is
$$
u_i \frac{W(S\cup\{j\})}{W(S)}(1-e^{-30\delta u_j})
+
t u_j \frac{W(S\setminus\{i\})}{W(S)}(1-e^{30\delta u_i}).
$$
The two ratios are $1+O(\delta)$ with absolute linear coefficient at most one since the exponential part changes by $1+O(\delta^2)$. Consequently the displayed sum is nonpositive for small $\delta$. More explicitly, after dividing by $30\delta u_i u_j$, its linear coefficient is at most $3-15(u_i+u_j)<0$.

At full fixation $L\to1$, so $\log W/(m\delta)\to g(1)-4>1$, and $R\to1$. At each singleton $W=1+O(\delta)$ and $R\le30\delta$. Normalize $WR$ by its value at fixation and use the maximum principle as before to get
$$
\overline{Y(\{i\})}\le O(\delta)e^{-m\delta}=o(\delta).
$$
This is strictly below the well-mixed value $\delta/(1-t^N)$, proving the assertion.

# Part III. Disadvantage away from neutrality

For the graphs in Part II we prove strict reduction for **every fixed** fitness $0<t<1$ and all sufficiently large graphs, uniformly on compact subintervals. In fact the ratio to the complete-population probability decays exponentially in the number of nodes. This still leaves a shrinking near-neutral regime, addressed separately.

Use $t=r,\ \delta=1-t$, and the equation for $Y=t^{|S|-N}F_t(S)$ from Part II, with rates multiplied by three. Write $x_i,y_i,z_i,w_i,M,Z,D,\ell$ as in its delayed activation argument. Here $Z$ is the mean of the private frequencies, $w_i=y_i/b$, $b=6$, and $M$ is the mean of $w_i$. Write $\langle v\rangle$ for an average over nodes and $\beta=Tw$. We will use
$$
0\le\beta_i\le\min(1,5M/3),\quad \beta_i\ge\max(0,1-5(1-M)/3),\quad
\langle w\beta\rangle\le M^2+o(1)M(1-M).
$$
The first two inequalities use $m/s<5/3$. For the third, the projective point adjacency matrix $R$ has $R^2=(h/5)I+(4h/5){\bf1}{\bf1}^{\mathsf T}$ by the common neighbor count. Thus $R/h$ has norm $O(1/\sqrt h)$ on the complement of constants. The other factor of the tensor product $T$ is the normalized four-label adjacency, equal to $-I/3$ off the constants. The largest nonconstant eigenvalue of $T$ is therefore $o(1)$. Use $\langle(w-M)^2\rangle\le M(1-M)$.

A **divided residual** is the left side of the tilted equation for $Y$ divided by a trial positive function. Nonpositive divided residual suffices for an upper bound, after normalization at full fixation. We use a function $W=\exp(mH)$, constructed in two stages. We need a strictly larger value of $H$ at full fixation than at extinction since the singleton increments of $mH$ are bounded. The well-mixed comparison for $Y$ is $\delta/(1-t^N)$.

## Early stage

Use constants depending only on $t$, defined by
$$
F=\frac{1+2t}{3},\qquad P=1+t-t/F,\qquad
A=\frac{5t}{4+3t-2P},\qquad
C=P-A,\qquad c=1-A-t/A+t .
$$
Here $3t/(2+t)<A<F<1$, $C>c>0$ by substitution. In particular
$$
C-c=\frac{2\delta^2}{5(3-2\delta)},\qquad
C=\frac{2\delta^2(2\delta^2-9\delta+8)}{(3-2\delta)(2\delta^2+15t)}.
$$
Choose a constant $0<\rho<1$, and set
$$
u=A(1-\rho),\qquad p=\frac{t}{\rho A^2},\qquad
J=(5p-\delta/u)/2,\qquad e=p-1-J,\qquad
R_*=\frac{\rho\max(0,e)}{6(1-\rho)} .
$$
We use $J\ge0$. For numbers $0<\theta_0<1,\ L\ge0$ require
$$
u\,(1+e y/6)\frac{\theta_0\rho^y}{1-\theta_0\rho^y}
   \le C-c y/6\qquad (y=0,1,\ldots,6),
\tag{1}
$$
and when $L>0$ also
$$
L\le\min\left\{\frac{\theta_0}{1-\theta_0},\
\frac{C-c}{u}-R_*,\
\frac35\left(\frac{C-3c/5}{u}-R_*\right)\right\}.
\tag{2}
$$
The resulting early gain is
$$
G=-\log(1-\theta_0)-L\log\theta_0.
$$
Any strictly smaller gain will suffice. Thus we may slightly reduce $\theta_0$ and then $L$ (if positive) to give strict inequalities.

Choose $F'<F$ sufficiently close to $F$, set $P'=1+t-t/F'$, $A'=5t/(4+3t-2P')$, and put
$$
\alpha(z)=\frac{t(5-3z)}{(2+t)(1-z)+2t/F'}.
$$
It increases from $A'$ to $F'$. Choose $\xi<t$ sufficiently close to $t$ and choose $\theta_1<1$ sufficiently close to one, with $\theta_1>\theta_0$. For $L=0$ just take $\theta_1=\theta_0$. Set
$$
Q_\theta(x,y)=
  \left(\frac{A'}{\alpha(z)}\right)^6\alpha(z)^y(1-\theta \xi^x\rho^y),
\qquad
H_E=\max_{\theta_0\le\theta\le\theta_1}
\big[\langle\log Q_\theta(x,y)\rangle+L\log(\theta/\theta_0)\big],
\qquad z=x/a.
$$
At the maximizer let
$$
h_i=\frac{\theta\xi^{x_i}\rho^{y_i}}{1-\theta\xi^{x_i}\rho^{y_i}} .
$$
Either $\theta=\theta_0$ or $\langle h\rangle\le L$, by the derivative in $\theta$. At extinction the maximizer is $\theta_0$ by (2), so $H_E=\log(1-\theta_0)$ there.

### The residual near $Z=0$

For some $\zeta>0$ and all sufficiently large graphs, the divided residual of $\exp(mH_E)$ is at most $-\eta amD$ whenever $Z\le\zeta$, for some $\eta>0$. All choices of constants below can be fixed in order before taking the large-graph limit.

We first justify using single-node ratios of $Q_\theta$ with $\theta$ frozen at the maximizing value. When $L>0$, the maximand has second derivative at most $-L$. Changing one mutant at node $i$ changes its first derivative by $O(h_i/m)$ uniformly in the parameter interval, since $h_i$ is comparable to $\xi^{x_i}$ with fixed positive constants. The extra increment of the maximized $mH_E$ over the frozen increment is therefore $O(h_i^2/m)$ by optimizing a linear term minus a quadratic. This bound applies to the ratios as well, which are uniformly bounded. For $L=0$ there is no error.

On AA edges in node $i$, increasing $x_i$ changes the last factor of $Q_\theta$ by the ratio $1+(1-\xi)h_i$. Decreasing it gives $1+(1-1/\xi)h_i$. Thus per AA edge the divided residual is
$$
3(1-\xi)(1-t/\xi)h_i+
3\delta(y_i-6)\frac{\alpha'(z_i)}{a\alpha(z_i)}
 +O(h_i/a+h_i^2/m+a^{-2}).
$$
The middle term is nonpositive. This yields an upper bound $-\eta_1 h_i+O(a^{-2})$, $\eta_1>0$, per edge.

On AB edges with A mutant the residual is at most $3(F'-F)+O(h_i+1/a+1/m)$ by the birth and death ratios. For $x_i\le a/2$ the total $O(b x_i h_i)$ loss is absorbed by the preceding AA bound on $x_i(a-x_i)$ edges. Otherwise $h_i$ is exponentially small. We therefore retain a strictly negative constant per such edge. The total $O(a^{-2})$ AA error is $O(mD)$ by concavity of $z(1-z)$.

For the other edges divide the summed residual by $2abm$. We give the calculation to within an arbitrarily small constant times $M$. In choosing the constants, we can make $|F'-F|,|\xi-t|$ as small as needed for fixed $\theta_0,\theta_1$. Select these first, then bound $Z\le\zeta$ for sufficiently small $\zeta$, then take the graph size large. On AB edges with B mutant the terms are
$$
\frac12\left\langle
w(1-z)\big[-(2+t-3t/\alpha)
+(1-\xi-3t(\rho^{-1}-1)/\alpha)h\big]\right\rangle .
$$
This follows from the A birth and B death ratios, with per-edge errors $O(1/a+1/m)$. On inter-node BB edges, $bs/(2a)=1+O(1/a)$, and the two terms by target and source are
$$
\langle\beta(1-w)(\alpha-1+\alpha(1-\rho)h)\rangle
+\langle w(1-\beta)(t/\alpha-t-t(\rho^{-1}-1)h/\alpha)\rangle.
$$
Within-node BB edges cost $O(M/a)$ in this normalization. For terms multiplied by $\beta$ one can replace $\alpha$ by $A'$ at cost $O(ZM)$ by the pointwise bound on $\beta$. Also $z_i h_i=O(1/a)$, allowing the same replacement for all terms multiplied by $wh$, and replacement of $1-z$ by one in those terms. For the remaining source term use
$$
\frac{1-z}{2}(2+t-3t/\alpha)-(t/\alpha-t)=P'-1.
$$
Consequently the normalized sum is bounded above, up to the stated error, by
$$
-C M+c\langle w\beta\rangle+
u\big\langle[\beta(1+(p-1)w)-Jw]h\big\rangle .
\tag{3}
$$

If $\theta=\theta_0$, use $J\ge0$ and $\beta\le1$ to bound the last term by $u\langle\beta(1+e w)h\rangle$. When the coefficient is positive apply $h_i\le\theta_0\rho^{y_i}/(1-\theta_0\rho^{y_i})$, and otherwise discard the term. Strict (1) and $\langle\beta\rangle=M$ give a bound for (3) by a strictly negative constant times $M$.

Otherwise $\langle h\rangle\le L$. Use $y\rho^y/(1-\rho^y)\le\rho/(1-\rho)$ for $y\ge1$, by expanding the geometric sum. The same bound on the last term of (3) is at most $u[\min(5M/3,1)L+R_*M]$. Since $\langle w\beta\rangle\le M^2+o(M)$, strict negativity with margin proportional to $M$ follows from (2). Indeed the threshold for $L$ is $( (C-cM)/u-R_*)\max(3/5,M)$, whose minimum is at $3/5$ or $1$ by monotonicity and then concavity. This also explains the two constants in (2). Together with the AB edges having A mutant, the gain controls $amD$ since $D\le 2(Z+M)$ and $Z\le\langle z(1-w)\rangle+M$.

## Late stage

A late profile consists of functions $f(z),g(z),\chi(M)$ with $f(0)=\chi(0)=0$. Write
$$
H_D=b\big[\langle f(z)+w g(z)\rangle+\chi(M)\big],\qquad
q=\exp(g(z)+\chi'(M)).
$$
Its price is $B=-b(f(1)+g(1)+\chi(1))$. We will verify $B<G$ and that the divided residual of $\exp(mH_D)$ is bounded above by $-\eta amD$ with $\eta>0$.

For smooth profiles with bounded derivatives through second order, the divided residual divided by $abm$ equals the mean of
$$
\begin{aligned}
&3\delta z(1-z)(f'(z)+w g'(z))\\
&+(3q-1-2t)z(1-w)+(3t/q-2-t)(1-z)w\\
&+2[(q-1)\beta(1-w)+(t/q-t)w(1-\beta)]
\end{aligned}
\tag{4}
$$
up to $O(D/a)$. Indeed A increments of $mH_D$ are $\pm b(f'+wg')/a+O(a^{-2})$, and B increments are $\pm\log q+O(1/m)$. Use the cut counts above and $bs/a\to2$ with error $O(1/a)$. The B terms linear in $\delta$ in the last line cancel in the mean. Thus with
$$
Q_+=q-1+2\delta/3,\qquad Q_-=t/q-1+\delta/3
$$
the same mean is obtained from
$$
3\delta z(1-z)(f'+w g')
+(3z+2\beta)(1-w)Q_+
+[3(1-z)+2(1-\beta)]w Q_- .
\tag{5}
$$

### Piecewise profiles

The finite checker uses piecewise linear $f,g,\chi$, continuous with slopes allowed to jump. It verifies the following inequality at all $z,M$ (using either derivative at knots), $0\le w\le1$ and $\max(0,1-5(1-M)/3)\le\beta\le\min(1,5M/3)$. For each bin of $M$ there are constants $d_1,d_2,d_3$ with $d_3\ge0$ such that
$$
(5)+d_1(M-w)+(d_2+d_3w)(M-\beta)
\le -\sigma \delta^2\,[z(1-w)+(1-z)w+\beta(1-w)+(1-\beta)w]
\tag{6}
$$
for some $\sigma>0$. The added terms have mean at least $-o(D)$ by the covariance bound. The mean bracket is $\ell+2(M-\langle w\beta\rangle)$ and controls $D$ by the cut estimates in Part II.

We detail the passage to smooth functions. Extend each linear piece at an outer endpoint linearly, convolve the profiles with a smooth nonnegative symmetric kernel of mass one supported on $[-\nu,\nu]$, and take $\nu>0$ sufficiently small. Endpoint values are unchanged. For $\chi$ average the inequalities from neighboring $M$ with the convolution weights, using $\beta$ clipped to the corresponding allowed interval. One needs to do this only within $\nu$ of interior knots, since elsewhere $\chi'$ is unchanged. The $\beta$ adjustment costs $O(\nu)$ and the mean of the added terms is still at least $-o(D)-O(\nu)$ there, as $M$ has changed by at most $\nu$. Here $M(1-M)$ is bounded below away from zero. For $f,g$ similarly average over neighboring $z$ only near interior knots, replacing $z$ in the coefficients by the actual frequency at cost $O(\nu)$ per affected node. There $z(1-z)$ is bounded below, so their total fraction is $O(D)$. The exponentials entering (5) are convex functions of $g+\chi'$ and have nonnegative multipliers. Thus the resulting mean inequality holds for the smoothed profiles with total extra cost $O(\nu D)+o(D)$, preserving a strict margin. This supplies smooth late profiles with the same price.

### Joining the stages

Choose a constant $q_0$ strictly between $3t/(2+t)$ and $A'$. The elementary profile $H_0=bM\log q_0$ has strictly negative residual on every non-AA cut edge since $q_0<F$ and $t<q_0<1$, and zero on AA edges. In particular it supplies the required margin in $amD$.

For any sufficiently small fixed $\zeta_2>0$ we may modify $H_D$ to equal $H_0$ on $Z\le\zeta_1$ while retaining it on $Z\ge\zeta_2$, using some $0<\zeta_1<\zeta_2$. Interpolate linearly in the exponents with a smooth increasing cutoff $\kappa(Z)$ from 0 to 1. Without differentiating the cutoff, convexity of the exponentials gives at least the smaller margin of the two profiles. The extra leading term from its derivative in (4) is
$$
3\delta\langle z(1-z)\rangle\kappa'(Z)(H_D-H_0)/b.
$$
Here $|H_D-H_0|=O(Z+M)=O(D)$ for $Z\le\zeta_2<1/2$. We can make $Z|\kappa'|$ arbitrarily small by using a smooth cutoff in $\log Z$ with a sufficiently long transition interval. All second derivatives are bounded once fixed. Denote the result by $H_D^*$.

Define the mean log count $V=\langle\log(1+x_i)\rangle/\log(1+a)$ and take a smooth nondecreasing function $s(V)$, equal to $\log(1-\theta_0)-\nu_0$ except close to one and equal to $L\log(\theta_1/\theta_0)-\nu_0$ at one. Choose $\nu_0>0$ small and $\theta_1$ close enough to one that
$$
-B+s(1)>\log(1-\theta_0).
$$
Where $Z$ is bounded away from zero, adding $s(V)$ to $H_D^*$ costs $o(amD)$ in the divided residual. Indeed it changes only A steps, by $O(1/((1+x_i)\log(1+a)))$ in $mH$, and the AA contribution therefore costs $O(am(1-Z)/\log(1+a))$. Other cut counts give the stated bound.

For $Z$ sufficiently small we have
$$
H_0+s(V)\le H_E.
$$
When $s$ has its lower value use $\theta_0$ in $H_E$. The prefactor $(A'/\alpha)^6$ costs $O(Z)$ and $\langle y\log\alpha\rangle\ge bM\log q_0$. When $V$ is close to one use $\theta_1$ instead. As $V\to1$ with $a$ large, $\langle\xi^{x_i}\rangle\to0$ uniformly, by separating $x_i\le\sqrt a$ from the remaining nodes. Thus $\langle\log(1-\theta_1\xi^x\rho^y)\rangle$ can be made as close to zero as needed. These estimates allow the support of the increase of $s$ and the small-$Z$ threshold to be chosen using the fixed margin $\nu_0$.

Finally interpolate from $H_E$ to $H_0+s(V)$ with a smooth increasing cutoff in $Z$ on a fixed interval of positive values lying below all these thresholds and $\zeta_1$. Use $H_D^*+s(V)$ thereafter. Again the frozen-cutoff increments obey the common margin by convexity. On the transition interval the additional leading AA term involving the derivative of the cutoff is now nonpositive by the last comparison. For clarity, on an A step the cutoff changes by $\pm\kappa'(Z)/(ma)+O((ma)^{-2})$. The resulting extra exponent increment is $\pm\kappa'(Z)(H_0+s-H_E)/a+O(1/(ma))$ since each single-step change of $mH$ is bounded. The frozen ratios on AA edges differ from one by $O(h_i+1/a+1/((1+x_i)\log(1+a)))$. Multiplying the $O(1/a)$ increment by these errors and summing gives $o(amD)$ using $x_i h_i=O(1)$ and the positive lower bound for $D$ on the transition interval. Non-AA edges cost $O(1/a)$ each. This proves the supersolution property. Normalizing at fixation now gives exponential reduction as claimed.

## Existence of the profiles and replay

### Two elementary ranges

For $0<t\le 1/1000$ take $\rho=(1+A\delta/(5t))^{-1}$, $\theta_0=999/1000$, $L=0$. Then $J=0$ and $u p=\delta/5$. We have $P\ge0.998,\ A\le2.5t,\ u\le A/3,\ C>0.995,\ C-c>0.39$. At $y=0$ the left side of (1) is at most $999u<0.84$. At $y\ge1$ use $y\rho^y/(1-\rho^y)\le \rho/(1-\rho)=5t/(A\delta)<2.02$ to bound it by $2.02(u+up/6)<0.08$. The late profile is simply $q=1/3$ constant, i.e. $bM\log q$, which gives strict residual on all non-AA edges. Its price $6\log 3$ is less than $\log 1000$.

For $0<\delta\le 1/200$ take
$$
\rho=\frac{1-\delta/200}{1+A\delta/(5t)},\qquad
\theta_0=L=0.62\delta .
$$
Put $z=3-2\delta,\ D_0=2\delta^2+15t$, so $A=5tz/D_0$. Here $2.99\le z\le3,\ 14.925\le D_0\le15$. Thus
$$
0.202\delta<u=A\delta\,\frac{z/D_0+1/200}{1+\delta z/D_0}<0.207\delta .
$$
As $p\ge t\ge0.995$, we have $J\ge0,\ e=-1-3p/2+\delta/(2u)\le0$. Use $C\ge0.35\delta^2,\ C-c\ge2\delta^2/15$. Then (1) follows from $u\theta_0/(1-\theta_0)<2\delta^2/15$, and both drift bounds in (2) exceed $0.62\delta$ by substitution. The gain exceeds $4.1\delta$ from $-\log(1-\theta_0)\ge\theta_0$ and $\log(1/\theta_0)>\log 320>5.7$. The latter follows from $\log 2>0.69$ (the first two terms of the series below) and $\log(5/4)\ge1/5$. Use the constant $q=1-2\delta/3-\delta^2/9$ as in Part II. Its price is bounded by $6(1-q)/q<4.1\delta$.

### The intervening compact interval

The function **check_fixed** uses the embedded table **LATE**, with standard-library integer and rational arithmetic. All profiles for the intervening interval are given explicitly by the integer data, which were found by linear programming with tangent cuts on the exponential terms. No optimizer or floating-point result is trusted.

Each row starts with $10^9t$, then gives the following values scaled by $10^{14}$ in the indicated order, with $n=12$ and $m_*=15$ equal bins of $z$ and $M$ respectively.

* The $n$ slopes of $f$, followed by the $n+1$ values of $g$ at the $z$ knots.
* The $m_*$ slopes of $\chi$, followed by the three lists of $m_*$ multipliers $d_1,d_2,d_3$ in (6).

The function **vertex** checks (6) at each listed $t$ with $\sigma=47/20000$. Within a bin of $M$ the extreme values of $\beta$ are affine in $M$, since the breakpoints $2/5$ and $3/5$ are included. Thus it suffices to check each bin endpoint, both extremes of $\beta$, and $w=0,1$ by successive affinity. Within a $z$ bin replace each exponential occurring in $Q_\pm$ by the secant through the two knot values, an upper bound by convexity. The resulting expression has degree at most two in $z$. The three tests are its two endpoint values and twice the middle Bernstein coefficient after bringing the right side to the left. For example if a linear coefficient with endpoints $a_0,a_1$ multiplies a secant of values $q_0,q_1$, this last test uses $a_0q_1+a_1q_0$. Nonpositivity of all three tests implies the inequality throughout by nonnegativity of the Bernstein basis.

All exponential bounds in **exps** use scale $10^{24}$. For an argument of absolute value at most 16, reduce its magnitude by a factor 16, sum through degree 22 with outward integer rounding, and bound the remaining positive tail by one more copy of the last term. Four squarings and, if needed, reciprocation with outward rounding restore the desired bounds.

For an interval of length $\Delta$ between successive fitness knots $t_0,t_1$, linearly interpolate all listed data, using $s=(t-t_0)/\Delta$. The price is affine. The use of the endpoint tests extends to the entire interval by the following bounds.

* Let $H_*$ be the largest positive increase in any $f'+w g'$ for $w\in\{0,1\}$ (or zero). The term $3\delta z(1-z)(f'+w g')$ exceeds its linear interpolation by at most $3\Delta H_* z(1-z)s(1-s)$.
* The function $Q_+$ stays below its linear interpolation. Let $K_*$ bound the largest positive decrease of $1/q$ among all knot-bin pairs. For $Q_-$ first bound $1/q$ by its linear interpolation, then multiply by $t$. This costs at most $\Delta K_* s(1-s)$ over the interpolation at knot-bin pairs. These pairs suffice because the proof uses the secants in $z$.

Both $z(1-z)$ and the multiplier of $Q_-$ divided by three are bounded by the bracket in (6). This remains true when using the secant bounds. The function **segment** checks
$$
3\Delta(H_*+K_*)<4\sigma(1-t_1)^2
$$
so a positive margin survives uniformly throughout. The data grid is checked to start at $0.001$, end at $0.995$, contain $0.22,0.45$, and be strictly increasing.

### Activation checks

On each of the three ranges separated by $0.22$ and $0.45$ choose $k=0,\ 0.036,\ 0.08\delta$ respectively, and put
$$
\rho=\frac{1-k\delta}{1+A\delta/(5t)}.
$$
Either formula is allowed at a boundary. This gives $J\ge0$ because $1/(\rho A)-1/A\ge\delta/(5t)$. Conditions (1) hold for
$$
0<\theta_0\le \min_{y=0,\ldots,6}
  \frac{C-c y/6}{C-c y/6+u\max(0,1+ey/6)}\rho^{-y}.
$$
For each subinterval of fitness the function **early** takes a rational lower bound for this minimum. It then takes a rational lower bound for the positive part of the right side of (2), using that chosen $\theta_0$. These values are admissible $\theta_0,L$.

For clarity, in **early** the letters $a,b$ bound $\delta$ below and above, $z,w$ bound $3-2\delta$, and $D,E$ bound $D_0$. The code uses $A=5t(3-2\delta)/D_0$ and the formulas above for $C,C-c$. Their indicated numerators and denominators are bounded separately by the interval endpoints. The code variables $r,s$ bound $\rho$ using the same positive factors. To upper-bound $e$ it uses $e=p-1$ when $k=0$, otherwise $e=-1-3p/2+\delta/(2u)$. All substitutions in the upper bound for $\theta_0$ are monotone in the stated direction, using lower bounds for $C-cy/6=(1-y/6)C+(y/6)(C-c)$ and upper bounds for $\rho,u,e$.

The function **log_bound** computes a lower bound for $-\log x$ on $0<x\le1$ by doubling the argument into $[1/2,1]$, adding one $\log 2$ per doubling. Both logarithms use the first 20 nonnegative terms
$$
-\log x=2\sum_{j\ge0}\frac{v^{2j+1}}{2j+1},\qquad v=\frac{1-x}{1+x},
$$
with downward rounding. The function **activation** recursively bisects each grid interval until this lower bound for $G$ exceeds both endpoint prices, hence the entire affine price. Failure to certify before the depth limit is an error.

This proves the required strict gain at each fixed fitness. The estimates also give compact uniformity. Indeed all strict inequalities after the small parameter adjustments and smoothing persist in a neighborhood of each fixed $t$. One may fix the smoothed profiles there, since in (4) every change in a coefficient is multiplied by a quantity with mean $O(D)$. The strict early bounds (1),(2) and all finite-graph error bounds persist with constants uniform in a small neighborhood by continuity, using the same choices of $\theta_0,L,\theta_1,\xi$ after the adjustments. A finite subcover proves the claimed uniformity.

# Part IV. Closing the shrinking disadvantageous interval

Here $r=e^\epsilon<1$, $\lambda=-a\epsilon>0$, $\Lambda=-N\epsilon>0$. We prove strict reduction along any sequence of graphs with $a\to\infty$ and bounded $\lambda$. By passing to a subsequence it suffices to handle $\lambda$ tending to zero or to a positive finite limit. We start with the finite graph and end with the estimates supplying its comparison functions.

## Reduction to functions of the private frequencies

Write $\langle v\rangle=m^{-1}\sum_i v_i$ and use the corresponding normalized Euclidean norm. For private frequencies $z_i$ use the notation
$$
Z=\langle z\rangle,\quad w(z)=z(1-z),\quad A=\langle w(z)\rangle,\quad
H_0=Z(1-Z),\quad V=\langle(z-Z)^2\rangle=H_0-A .
$$
Write $Z_*=P/N$ for the neutral fixation value from Part II, so $|Z_*-Z|=O(1/a)$. Here $H$ without a subscript remains the quadratic in the exponent in that argument. The matrix $J$ averages over all nodes. The operator $\Pi$ is averaging within each of the four labels minus $J$, an orthogonal projection. Write $Z_l$ for the mean in label $l$, so $(\Pi z)_i=Z_l-Z$ there.

Recall $F=(I+\theta(I-T))^{-1}$ from Part II and $\mathcal R=(R_{ij}/m)$ from the leading private coefficients of $H$. Use $K=16/9$ here. The exact leading terms in that calculation give, on a private vertex in node $i$,
$$
\partial H=-K z_i+(\mathcal R z)_i+O(1/a).
$$
Write $c=4/5,\ d=12/85$ and $\mathcal M=2(F-I)$. We use
$$
\begin{aligned}
\mathcal M&=-c(I-J)-d\Pi + U + O(a^{-1}),\\
\mathcal R&=KJ+\rho_0\Pi+W+O(a^{-1}).
\end{aligned}
\tag{7}
$$
Here $\rho_0$ is a fixed real constant. Both $U,W$ are symmetric, annihilate $J,\Pi$, have norm $O(a^{-1/2})$, bounded absolute row sums and diagonal entries $O(a^{-1})$. In the first line the error is a combination of $I-J,\Pi$ with coefficients $O(a^{-1})$. In the second it is a combination of $J,\Pi$ with such coefficients.

Indeed $T$ equals one on constants, $-1/3$ on the image of $\Pi$, and has norm $O(a^{-1/2})$ on the remaining space by the point spectrum calculation in Part III. Substitute in $F$ using $\theta=2/3+O(1/a)$. For $U$ subtract the exact constant, label and scalar parts, using the scalar $2/(1+\theta)-2$ on the remaining space. All nonconstant terms in the geometric series for $F$ together have entries $O(1/m)$, since $T^k$ has this property for every $k\ge1$. The same spectral decomposition works for $\mathcal R$ because its entries depend only on the point relation and equality of labels. On the remaining space its norm is $O(a^{-1/2})$ by writing the point matrices as combinations of identity, adjacency and all-ones with bounded coefficients before dividing by $m$. The label eigenvalue has a limit with error $O(1/a)$ by the explicit relation counts. Its row sum is $K+O(1/a)$, for example by taking all private vertices mutant in the increment formula and using $\partial H(\text{full})=-H_i=O(1/a)$. This proves (7).

### A finite-graph comparison

For a smooth function $f$ of the vector $z$ let
$$
f_i=m\partial_{z_i}f,\qquad f_{ii}=m\partial^2_{z_i}f .
$$
All functions used below have derivatives of each order $1,2,3$ such that, with one differentiation index fixed, the sum of absolute values over all other indices is $O(1/m)$ uniformly. This holds for smooth functions of finitely many empirical moments within labels, as well as the matrix forms used below by the bounded absolute row and column sums.

We seek a function of the same form as in Part II,
$$
G=\exp[-\epsilon P+\epsilon^2 H+\epsilon^3 Q],
$$
now **superharmonic**, one at extinction, at least $e^{-N\epsilon}$ at fixation and with uniform singleton mean strictly below $e^{-\epsilon}$. The harmonic function with the indicated boundary values is $1+(e^{-N\epsilon}-1)F_r$. The maximum principle then gives the desired comparison.

Take
$$
Q=N^2\chi(Z_*)+a^2 m f(z)+\frac a3\sum_i y_i(F f_\cdot)_i+Q_*,
\qquad \chi'=g,
$$
where $y_i$ is the B mutant count and $Q_*$ is the same correction as in Part II's advantageous proof. All functions vanish at extinction in the sense $\chi(0)=f({\bf0})=0$. We use $\Lambda|g|=O(1)$ and uniform bounds on $g,g'$ and a Lipschitz bound $O(1+\Lambda)$ on $g'$. In particular $\epsilon\partial Q=O(1)$.

Use the generator scaled by $e^{-\epsilon}$ as in that proof and divide its action on $G$ by $G\epsilon^3$. Since $\epsilon<0$, we need **nonnegative** divided drift. A sufficient condition is
$$
A[g'(Z_*)+\Lambda g(Z_*)]
+\Big\langle w(z)(f_{ii}+\lambda f_i)
   +(\mathcal M z)_i f_i
   +w(z)(Kz-\mathcal R z)\Big\rangle
\ \ge\ \eta_a H_0,\qquad a\eta_a\longrightarrow\infty .
\tag{8}
$$
Here indices inside an average refer to its summation index.

To verify this criterion, the same exponent expansion as in Part II has uniform error $O(1/a)$ per AA edge. The contribution of the first two differences of $Q$ there is $g'(Z_*)+f_{ii}+O(1/a)$. Changes in the mixed term have centered second difference $O(1/a)$ by the third-derivative bound. In the $H^*$ term we have $\epsilon\partial Q=-\Lambda g(Z_*)-\lambda f_i+O(1/a)$. On all other cut edges, excluding $Q_*$, the $O(a)$ changes from $a^2mf$ and the changes in $y$ from the mixed term combine to give $a^2\sum_i(\mathcal M z)_i f_i$ by the identical drift identity there, using $f_i$ instead of $j(z_i)$. All other costs are bounded per edge by the derivative bounds. As before choose $E$ and then $D$ in $Q_*$ to cover those costs, paying only $O(1/a)$ per AA edge. Thus the total divided drift is bounded below by $a^2m$ times the left side of (8) less $O(am A)$, sufficient since $A\le H_0$.

We next describe a limiting operator and then give the two constructions of $f,\chi$.

## Measures and their moment dynamics

Consider a probability measure on $[0,1]$ in each label, with equal weights on labels. Use the same angled brackets for expectations, and $z$ for the coordinate. This compact space of quadruples of measures is taken with the topology of moment convergence. It includes every empirical quadruple. Put $M_0 z=c(Z-z)-d\Pi z$ and define the derivation $\mathcal D_\lambda$ by
$$
\mathcal D_\lambda\langle p(z)\rangle_l
=
\langle w(z)(p''(z)+\lambda p'(z)) + (M_0z)p'(z)\rangle_l
\tag{9}
$$
on label moments, extending by the chain rule. For a smooth function of finitely many such moments its evaluation on the empirical measures agrees with the corresponding terms in (8) using $M_0$, up to $O(A/m)$ from twice differentiating different moment factors. Define
$$
S=K\langle w(z)(z-Z)\rangle-\rho_0\langle w(z)\Pi z\rangle .
$$

### A finite Bernstein inequality

When all four measures coincide write simply $\mathcal D_\lambda$ for the single-measure version of (9), so the $d$ term vanishes. For each $0\le\lambda\le24$ we have a polynomial $q_\lambda$ of finitely many moments, zero at both homogeneous endpoints, such that
$$
\frac{\langle6 w(z)^2-w(z)\rangle}{6(2+c)}
+\mathcal D_\lambda q_\lambda \ \ge\ 10^{-6} H_0.
\tag{10}
$$
The function **check_scaled** uses the embedded table **BERN**, obtained by linear programming and checked with exact integers and fractions. There are seven consecutive intervals. A row specifies integer endpoints, degree $d_0$, then the two endpoint arrays of the symmetric bivariate polynomial $q(x,y)$ in the Bernstein basis of degree $d_0$ in each coordinate, scaled by $10^{14}$. The upper triangle is in lexicographic order, omitting zero entries $(0,0)$ and $(d_0,d_0)$. Interpolate linearly in $\lambda$ within a row. Take $q_\lambda=\mathbb E q(x,y)$ for independent samples $x,y$ of the common measure.

To check (10), take a third independent sample $v$. By symmetry the derivative term is the expectation of
$$
2[w(x)(q_{xx}+\lambda q_x)+c(v-x)q_x].
$$
Subtract $10^{-6} x(1-v)$ and add $(6w(x)^2-w(x))/(6(2+c))$. The code tests nonnegativity of every Bernstein coefficient of the sum over all six permutations at degree $n=d_0+1$ in the three variables, degree two in the interval parameter. Indeed **tables** elevates the second variable first with weights $(n-j)/n,j/n$. The first differences in the first variable times $d_0$ give derivative coefficients. Multiplication by $x$ or $1-x$ uses the corresponding elevation weight. In particular $w q_{xx}$ at degree $d_0$ has coefficients $i(d_0-i)$ times second differences. The three entries returned at indices $i,j$ are the coefficients of $w q_{xx}-c x q_x$, $c q_x/n$ and $w q_x$ at degree $n$. In **interval**, the first and third tests use the two endpoints. The middle coefficient averages the two crossed evaluations with $\lambda$ taken at one endpoint and the array at the other. The displayed independent-sample expectation is unchanged by averaging permutations. This proves (10).

For later use put
$$
b(z)=w(z)(1-2z),\qquad a_0=K/(2+c),\qquad
f_b=-a_0\langle b(z)\rangle/6 .
$$
In the single-measure case
$$
\mathcal D_\lambda f_b + S
= a_0(1-2Z) A +\frac{\lambda a_0}6\langle6 w^2-w\rangle .
\tag{11}
$$
This follows from $b'=1-6w,\ b''=-6(1-2z)$ and $\langle Z-z\rangle=0$.

## When $\lambda\to0$

In this part (8) needs better than a generic $O(a^{-1/2})$ error. Denote by $\mathcal D^a_0$ the differential operator $\langle w f_{ii}+(\mathcal M z)_i f_i\rangle$ on the empirical coordinates. Write
$$
L_z=\langle(\Pi z)^2\rangle,\quad L_w=\langle(\Pi w)^2\rangle,\qquad
G_1=a_0 U-W,\quad
B_1=\langle w G_1 z\rangle,\quad V_1=\langle z G_1 z\rangle .
$$
The letters $L_z,L_w$ are the variances across labels of their means of $z,w$.

### Removing the first-order spatial error

The same differentiation as in (11), with (7), gives
$$
\mathcal D^a_0 f_b+\langle w(Kz-\mathcal R z)\rangle
=a_0(1-2Z)A+B_1+O(L_z+L_w+H_0/a).
$$
The label part is bounded by $\sqrt{L_z L_w}$ times a constant. For $G_1$ the diagonal terms are $O(1/a)$, and $G_1$ annihilates the label and constant coordinates. Thus
$$
\begin{aligned}
\mathcal D^a_0 B_1&=-(2+3c) B_1+c(1-2Z)V_1+O(L_z+H_0/a),\\
\mathcal D^a_0 V_1&=-2c V_1+O(H_0/a).
\end{aligned}
$$
Indeed differentiating $B_1$ gives $-2B_1+\langle(1-2z)(\mathcal M z)G_1z+w G_1\mathcal M z\rangle$ plus terms bounded by the diagonal estimate. Use $(1-2z)(z-Z)=2w-(1-2Z)z-Z$ and (7). The product of the two small operators costs $O(H_0/a)$ by their norm bounds and $\|w\|^2\le A,\ \|z-Z\|^2=V$. The product with the label deviation costs $O(\sqrt{L_z H_0/a})$. This proves the formulas. It follows that
$$
f_G=\frac{B_1+(1-2Z)V_1/2}{2+3c}
$$
removes $B_1$ up to the stated errors, since $\mathcal D^a_0 Z=0$ and product-rule cross terms cost $O(A/m)$.

To control label terms note
$$
\mathcal D^a_0 L_z=-2(c+d)L_z+O(H_0/a),\qquad
\mathcal D^a_0 L_w\le -2(1+c)L_w+O(L_z+H_0/a).
$$
For the second, if $A_l$ denotes the mean of $w$ within label $l$, its drift without the small terms of (7) is
$$
-2(1+c) A_l +c(Z+Z_l-2ZZ_l)-d(1-2Z_l)(Z_l-Z).
$$
The omitted terms have root mean square $O(\sqrt{H_0/a})$ by (7). Multiply by $2(A_l-A)$, average over labels and use the elementary quadratic bound on products. The second derivatives on the outer squares cost $O(A/m)$. This proves the inequalities.

Choose large fixed $C_1,C_2>0$, first $C_2$ then $C_1$, and put
$$
f=f_b+f_G-C_1 L_z-C_2 L_w + \lambda K q_0 .
$$
Here $q_0$ from (10) uses the overall empirical measure. All the displayed functions vanish at both endpoints and have the required derivative bounds. The positive label gains can be chosen to dominate the preceding errors with at least $L_z+L_w$ left over. In the selection term $\lambda\langle w f_i\rangle$ the contribution of $f_b$ is exact as in (11). The contributions of $f_G,L_z,L_w$ together cost at most
$$
O\big(\lambda H_0/\sqrt a+\lambda\sqrt{H_0(L_z+L_w)}\big)
$$
by differentiating, since $G_1$ kills constants and has norm $O(a^{-1/2})$. Applying the empirical operator to $\lambda K q_0$ gives the single-measure neutral term from (10), multiplied by $\lambda K$, up to
$$
O\big(\lambda^2 H_0+\lambda H_0/\sqrt a+\lambda\sqrt{H_0 L_z}+\lambda H_0/a\big).
$$
In fact the extra first derivatives are paired with $\Pi z$ or a small operator applied to $z-Z$, and one may subtract a constant from the derivative polynomial in $z$ since those vectors have mean zero. Its centered norm is $O(\sqrt V)$ by uniform Lipschitz continuity. Absorb the square-root losses by the remaining label gains. Therefore the average part in (8) has lower bound
$$
a_0(1-2Z) A + \lambda K\,10^{-6} H_0
-O((a^{-1}+\lambda^2)H_0).
\tag{12}
$$

### Global correction

Choose $g$ by
$$
g'+\Lambda g=-a_0(1-2z)+\frac{h_*}{1+\Lambda},\qquad
g(0)=\frac{h_*}{1+\Lambda}
$$
with a sufficiently small absolute constant $h_*>0$. Put $\chi(z)=\int_0^z g(v)\,dv$. Then
$$
\chi(1)\le-\frac{h_*}{(1+\Lambda)^2}.
$$
Indeed the integral from the unperturbed forcing equals
$-a_0\int_0^1(1-2z)(1-e^{-\Lambda(1-z)})\,dz/\Lambda$.
It is negative by strict decrease of the weight, with limit $-a_0/6$ at zero. Multiplied by $\Lambda^2$ it tends to $-a_0$ at infinity by the endpoint exponential integral. The two positive terms contribute $O(h_* /(1+\Lambda)^2)$ by integrating the linear equation. This also bounds $\Lambda|g|, |g|, |g'|$ uniformly.

For large $\Lambda$, $g'$ need not have a uniform Lipschitz bound near zero. Its Lipschitz constant is $O(1+\Lambda)$ by differentiating the equation. The only corresponding change to the proof of (8) is an AA error $O((1+\Lambda)/N)=O(1/a)$ in the second difference of the global term. Non-AA differences still use only bounded $g'$. Replacing $Z_*$ by $Z$ in the combined forcing costs $O(1/a)$ by its explicit form.

Combining with (12) gives the margin
$$
\frac{h_* A}{1+\Lambda}+\lambda K\,10^{-6}H_0
-O((a^{-1}+\lambda^2)H_0).
$$
To make the first gain control $H_0$ even at $A=0$, add $h_{**} A/(1+\Lambda)$ to $f$ with a sufficiently small fixed $h_{**}>0$. Its neutral drift before scaling is $-2 A+2c V+2d L_z+O(H_0/\sqrt a)$ directly from (7), and its selection drift is $O(\lambda A)$. This produces a lower bound by a positive constant times $(1/(1+\Lambda)+\lambda)H_0$ for large $a$. Here $\Lambda=(N/a)\lambda$, so $1/(1+\Lambda)+\lambda\gg 1/\sqrt a$ and both error terms in (12) are negligible. Criterion (8) holds.

At full fixation $f$ is zero. The mixed term of $Q$ and $Q_*$ are $O(am)$, whereas $N^2/(1+\Lambda)^2$ divided by $am$ tends to infinity as $\lambda\to0$. Thus $Q$ is negative there. At a singleton $Q=N p_i g(0)+O(a)$, with $N g(0)/a\to\infty$. The same singleton expansion and exact tangency as in Part II give the strict comparison with $e^{-\epsilon}$, now with negative $\epsilon^3$. This settles the case $\lambda\to0$.

## Fixed positive limits of $\lambda$

In the remainder of this document fix $0<\lambda<\infty$ in (9). We will construct a smooth function $f$ of finitely many label moments with
$$
S+\mathcal D_\lambda f\ge \eta H_0,\qquad \eta>0 .
\tag{13}
$$
First we require $f=0$ at both homogeneous endpoints. We will adjust these values and the initial slope at the end.

### The flow of (9)

Write $m_{l,k}=\langle(1-z)^k\rangle_l$ and $m_{l,0}=1$. Let $Y_l=m_{l,1},\ Y=1-Z$, and
$$
D_l=(1+d/c)Y-(d/c)Y_l .
$$
Each $D_l$ is a convex combination of the four $Y_j$ since $d/c<1/3$. The moment equations of (9) are
$$
\dot m_{l,k}=k\big[\lambda(m_{l,k+1}-m_{l,k})
 +(k-1)(m_{l,k-1}-m_{l,k})
 +c(D_l m_{l,k-1}-m_{l,k})\big].
\tag{14}
$$

Here are elementary details justifying use of the resulting flow on the compact space of measures. Existence follows by replacing each measure with one on the grid of mesh $1/n$, running its forward equation with rates up and down at a grid point $z$ equal to
$$
n^2 w+n\lambda w+nc(1-D_l)(1-z),\qquad
n^2 w+nc D_l z .
$$
These rates preserve the four probability simplexes, using the current grid means to compute $D_l$. The finite vector field is Lipschitz on them. The drift of each fixed polynomial converges uniformly to (9) by Taylor expansion. Uniform bounds on each moment derivative and a diagonal compactness argument on finite time intervals give a solution starting from any limiting quadruple.

For uniqueness use a chain of finite lists of colonies $(l,k)$ with $k\ge1$. Each colony independently evolves as follows.

* At rate $\lambda k$ increase $k$ by one.
* At rate $k(k-1)$ decrease $k$ by one.
* At rate $ck$ decrease $k$ by one and add a new singleton with label drawn according to the convex weights in $D_l$.

Remove zero colonies. Total size is bounded by a pure birth process with per-particle rate $\lambda$ and thus has moments of every order, also for the maximum on a bounded time interval. For example this follows by applying its generator to powers of total size and using the resulting linear upper bounds after stopping. Explosion is impossible since rates are bounded at bounded total size. The product of the corresponding moments solves the backward equation by (14) and the product rule. Stopping the chain at large size, applying the finite equation to the solution at reversed time, and removing the stop by boundedness proves that this product at time $t$ is the expectation of the initial product evaluated on the random list at time $t$. This proves uniqueness, continuity in the initial moments by uniform truncation, and the flow property. Denote the flow by $\phi_t$.

A useful stronger approximation is the following. For bounded times the moment functions of $\phi_t$ are approximable uniformly by polynomials of finitely many moments with errors in their $\mathcal D_\lambda$ derivatives bounded by $o(1)H_0$. Indeed omit all final lists with total size exceeding $n$ in the expectation. A product of moments corresponding to size $j$ has derivative bounded by $C(1+j)^3 H_0$ by the product rule and (14). For this bound, differences of nonempty moment products of size at most $j+1$ are $O((1+j)H_0)$ since all moments are bounded by $4Y$ and differ from one by at most $4(j+1)Z$. The moment bounds on list size justify differentiation under the expectation and give the asserted error. The same approximation works for smooth functions of a finite list of evolved moments by the chain rule. Integration on a bounded time interval retains the assertion and gives a smooth function of finitely many initial moments.

### Complete trajectories

A complete trajectory is a solution for all real times. On each such trajectory the four sequences of moments coincide. To see this, subtract two equations (14) in different labels. In the difference of the product terms use
$$
D_l m_{l,k-1}-D_j m_{j,k-1}
=D_l(m_{l,k-1}-m_{j,k-1})
 -(d/c)(Y_l-Y_j)m_{j,k-1}.
$$
Thus the absolute differences $u_k=|m_{l,k}-m_{j,k}|$, $u_0=0$, satisfy almost everywhere
$$
\dot u_k\le\lambda k(u_{k+1}-u_k)
+k(k-1+c)(u_{k-1}-u_k)+dk u_1 .
$$
We will show contraction relative to the growth of the overall mutant frequency in the distant past.

First, with $B_0$ a sufficiently large fixed number, the function $\tau=Z+A/B_0$ satisfies
$$
\mathcal D_\lambda\tau \asymp H_0\asymp\tau(1-\tau)
$$
on the whole space. Indeed $\dot Z=\lambda A$ and $\dot A=-2A+2cV+2d\langle(\Pi z)^2\rangle +\lambda\langle w(1-2z)\rangle$, and $0\le A\le H_0$. Thus nonconstant complete trajectories run from $Z=0$ to $Z=1$ by integration of this comparison.

Consider the operator on sequences with value zero at zero
$$
(Bv)_k=\lambda k(v_{k+1}-v_k)+k(k-1+c)(v_{k-1}-v_k)+ck v_1.
\tag{15}
$$
Its positive eigenfunction and growth exponent will also be used in the entropy argument below. Let $X$ be the birth and death chain given by the first two terms, absorbed at zero. There is a unique $\gamma>0$ for which
$$
r_k=c\mathbb E_k\int_0^\infty e^{-\gamma t}X_t\,dt,\qquad r_1=1 .
$$
In fact the value at one varies continuously and strictly decreasingly with $\gamma>0$, tending to zero at infinity. At zero the occupation of state one alone gives one after multiplying by $c$, since absorption occurs almost surely and the rate from one to zero is $c$. State two contributes strictly positively. These claims follow from the elementary drift bound for each power $k^p$, $p\ge1$, whose generator is bounded above by $C_p-k^p$ by the leading negative term. Stopping and integrating this inequality with an exponential factor gives uniform moment bounds $k^p+C_p$ at all times from $k$, and nonexplosion. The drift outside a fixed finite set also gives finite mean time to enter it. Each return gives a uniformly positive probability of reaching zero before exiting again, proving absorption. Expected occupation at one can equivalently be computed by summing the geometric visits until the downward jump. The moment bounds justify continuity for positive $\gamma$.

The resulting sequence $r=(r_k)$ (local notation) satisfies $Br=\gamma r$ by the first-step equation, $1\le r_k\le Ck$ for $k\ge1$, the lower bound by coupling ordered starting states independently until they meet. The transformed generator
$$
\mathcal P v=r^{-1}B(rv)-\gamma v
$$
on positive integers is Markov, with an extra reset to one at rate $ck/r_k$ bounded below by a fixed positive number. It is nonexplosive with uniformly bounded moments of all orders in time from each fixed state. Indeed the function $k^p/r_k$ for $p\ge2$ is unbounded, dominates a constant times $k^{p-1}$ and satisfies the same kind of drift bound as above, by (15). Stopping at increasing finite levels gives both assertions. Coupling with a shared constant-rate reset gives exponential convergence in total variation to a unique stationary probability $\pi$. For existence one can take a subsequential limit of the time averages, tight by the moment bound, and use the semigroup identity for stationarity. Its moments of every order are finite and $\pi_1>0$ by irreducibility.

Put $b_{l,k}=1-m_{l,k}$ and $b_k$ their mean over labels. We have $Z\le b_k\le kZ$. Their evolution is
$$
\dot b_k=(Bb)_k-ck\,\langle(1-D_l)b_{l,k-1}\rangle_l^{\rm labels},
$$
where the final average is over the four labels and the subtracted term lies in $[0,16ck^2 Z^2]$. Let $B_*=\sum_k\pi_k b_k/r_k$. Then $B_*\asymp Z$ and
$$
\gamma B_*-C B_*^2\le\dot B_*\le\gamma B_* .
$$
All sums are justified by the polynomial moment bounds, using stationarity first for finitely supported functions then by dominated convergence. Thus $Z(t)=O(e^{\gamma t})$ as $t\to-\infty$. In detail, $\dot B_*/B_*\ge\gamma/2$ sufficiently far in the past, giving integrability there, and $\dot B_*/B_*=\gamma+O(B_*)$ then gives the stated bound.

Now the absolute label differences above satisfy $\dot u\le B' u$ where $B'$ is (15) with the coefficient $c$ only in its last term replaced by $d<c$. Indeed in the earlier display one keeps the downward coefficient $ck$ and the extra $dk u_1$. On transforming by $r$, the evolution generated by $B'$ becomes $e^{\gamma t}$ times a Markov evolution with reset rate $dk/r_k$ and killing rate $(c-d)k/r_k$ bounded below by a positive constant. The chain with the smaller reset rate also has uniform polynomial moment bounds. For the test $k^p/r_k$ the reduced reset adds at most $(c-d)k^{p+1}/r_k$ to the drift, absorbed by the leading negative term $-p k^{p+1}/r_k$ for $p\ge2$. Thus, propagating the inequality from time $t-T$ to $t$ at fixed $k$ gives
$$
u_k(t)\le C_k e^{(\gamma-\eta)T} Z(t-T)
$$
for some $\eta>0$, since $u_j\le8jZ$. This comparison follows by stopping at a large state and applying the generator to the time-reversed inequality. Polynomial boundary errors vanish by the stopped drift bounds of arbitrarily large order on a fixed time interval. Letting $T\to\infty$ gives equality of the four labels on the whole trajectory.

### Entropy inequality on a complete trajectory

Drop the common label index. On a nonconstant complete trajectory, for each fixed $k$,
$$
b_k(t)=1-m_k(t)\sim C_* r_k e^{\gamma t}\qquad(t\to-\infty)
$$
with the same $C_*>0$. To see this set $v_k=e^{-\gamma t}b_k/r_k$. Then $\dot v=\mathcal P v$ up to a forcing bounded by $Ck^2 e^{\gamma t}$ for $t$ sufficiently negative. Also $v_k=O(k)$ there. Integrating with the Markov semigroup over $[t-T,t]$ gives
$$
v_k(t)=\mathbb E_k v_{X_T^*}(t-T)+O_k(e^{\gamma t}),
$$
where $X^*$ has generator $\mathcal P$. The error estimate integrates the forcing using its uniform-in-time moment bound. This integration is justified by the same stopped-chain argument. As $T\to\infty$ the expectation differs from the stationary average of $v(t-T)$ by $o(1)$, by total variation convergence and uniform second moments. That average tends to a common strictly positive constant $C_*$ by the integrable logarithmic derivative of $e^{-\gamma t}B_*$ in the distant past. This proves the asymptotic, and (15) gives $\dot b_k\sim \gamma C_*r_k e^{\gamma t}$.

For $h(x)=-x\log x$ we have
$$
-\dot m_k\le \gamma h(m_k).
\tag{16}
$$
Here $m_k\in(0,1)$ at finite times since $0<Y<1$. Write the common-label equation (14) as $\dot m=\mathcal F(m)$. Each replacement in its right side is of the form $y-m_k$ where $y$ is another moment or a product of moments. Concavity gives $h'(m_k)(y-m_k)\ge h(y)-h(m_k)$, and $h(xy)=x h(y)+y h(x)$. Thus $h(m)$ is a supersolution of the linearized system with derivative matrix $\mathcal F'(m)$, while $-\dot m$ solves that system. The derivative matrix has nonnegative off-diagonal entries and is bounded entrywise by $B$ from (15), since the product factors are at most one. Therefore $e_k=(-\dot m_k-\gamma h(m_k))_+$ satisfies $\dot e\le Be$ almost everywhere. Propagating from $t-T$ with the transformed chain gives
$$
e_k(t)\le r_k e^{\gamma T}\mathbb E_k[e_{X_T^*}(t-T)/r_{X_T^*}].
$$
By the past asymptotic each $e_j(t-T)e^{\gamma T}$ tends to zero for fixed $t,j$. They are bounded by $C_t(1+j)^3$ by (14) and $b_j\le jZ$. The uniform moment bounds thus prove (16).

### Integrated sign

We now show that on every nonconstant complete trajectory
$$
\int_{-\infty}^{\infty} S\,dt\ge \eta_\lambda>0
\tag{17}
$$
for a common lower bound depending only on $\lambda$. Integrals of quantities bounded by a constant times $H_0$ converge by the $\tau$ comparison.

For $0<\lambda\le24$ use (10) and (11). The function
$$
f_b-\frac{a_0}{\lambda} Z(1-Z)+\lambda K q_\lambda
$$
vanishes at both endpoints. Its derivative plus $S$ is at least $\lambda K\,10^{-6}H_0$ by cancellation of the $a_0(1-2Z)A$ term. Since $\int H_0\,dt\ge\int A\,dt=1/\lambda$, this proves (17).

For $\lambda\ge24$ we have $\gamma\le g\lambda$ with $g=61/200$. To verify this, take $v_0=0,v_1=1$ and for $1\le k<24$ define
$$
k(v_{k+1}-v_k)=\min\left\{g v_k,\quad
g v_k+\frac{k}{24}[(k-1+c)(v_k-v_{k-1})-c]\right\}.
$$
The function **growth** checks positivity of these increments and $g v_{24}\ge c,\ (23+c)(v_{24}-v_{23})\ge c$. Continue with $k(v_{k+1}-v_k)=c$ at $k\ge24$. Then $Bv\le g\lambda v$ by (15) and $\lambda\ge24$. Averaging $(Bv)/r$ in stationarity proves the bound on $\gamma$ since $\sum\pi_k(Bv)_k/r_k=\gamma\sum\pi_k v_k/r_k$ and these functions have at most polynomial growth.

Apply (16) to $Y=m_1$ to give
$$
\int H_0\,dt\ge\frac1{\gamma}\int_0^1\frac{1-Y}{-\log Y}\,dY
=\frac{\log 2}{\gamma}.
$$
The equality follows by integrating $\int_0^1Y^s\,ds$ over $Y$. On a common-label trajectory direct differentiation of $V$ gives $\dot V=2A-2c V+2\lambda S/K$. Therefore
$$
\frac{\lambda^2}{K}\int S\,dt
= c\lambda \int H_0\,dt-(1+c)
\ge c\frac{\log 2}{g}-(1+c)>0 ,
$$
using $\log 2>0.69$. This proves (17).

### From integrated sign to a finite-moment function

Here we explain why (17) supplies the pointwise comparison (13). This step allows arbitrary empirical measures in the finite graph, including very different measures in different labels.

Use $B_1^*=\mathcal D_\lambda\tau$ and choose $C$ such that $|S|\le C B_1^*$ everywhere. For sufficiently small $\alpha>0$ replace $S$ by a smooth function $\tilde S\le S$ equal to $-C B_1^*$ when $\tau\le\alpha$ or $\tau\ge1-\alpha$, agreeing with $S$ on $[2\alpha,1-2\alpha]$, using smooth cutoffs in $\tau$. This reduces each integral (17) by at most $8 C\alpha$. Choose $\alpha$ small, then $\eta'>0$ small, so the integrals of
$$
R=\tilde S-\eta' B_1^*
$$
over all nonconstant complete trajectories are still bounded below by a fixed positive constant $a_*>0$. For states $x$ with $0<\tau(x)\le1$ put
$$
f_1(x)=\int_0^\infty R(\phi_t x)\,dt .
$$
Then $\mathcal D_\lambda f_1=-R$ along the flow and $f_1=(C+\eta')(\tau-1)$ when $\tau\ge1-\alpha$.

For every sufficiently small positive $\tau(x)$ we have $f_1(x)\ge a_*/2$. Otherwise start a sequence of forward trajectories with $\tau$ decreasing to zero violating this bound, and shift each to the time at which $\tau=1/2$. By the two-sided comparison $B_1^*\asymp\tau(1-\tau)$ these shifts go to infinity, and the shifted integrals have uniformly negligible tails at both ends. Indeed $|R|\le (C+\eta')B_1^*$, so each tail integral is bounded by a constant times the change in $\tau$, exponentially small in the distance to the midpoint. On every bounded time interval compactness and equicontinuity of every moment give a subsequential limit, and a diagonal limit is a nonconstant complete trajectory by (14). Convergence of the integrals contradicts the choice of $a_*$.

Near $\tau=0$ take $f_2=(C+\eta')\tau$. Interpolate by an increasing smooth cutoff in $\tau$ from $f_2$ to $f_1$ on a sufficiently small fixed interval $0<\tau_1\le\tau\le\tau_2<\alpha$ where $f_1\ge f_2$. This makes the extra derivative nonnegative. The resulting function vanishes at both homogeneous endpoints and satisfies $\mathcal D_\lambda f+S\ge\eta' B_1^*$.

For completeness this function can be replaced by one smooth in finitely many moments. For $\tau\ge\tau_1$ choose one finite $T$ such that $\tau(\phi_T x)\ge1-\alpha$ throughout, by the scalar comparison for $\tau$. Use
$$
f_1(x)=\int_0^T R(\phi_t x)\,dt+(C+\eta')(\tau(\phi_T x)-1).
$$
The finite-moment approximations following (14) give arbitrarily small uniform value error and derivative error $o(H_0)$. Differentiating the cutoff costs only another $o(H_0)$ since its derivative along the flow is bounded by a constant times $H_0$. At full fixation the terminal expression is still exactly zero since every nonempty list moment product vanishes there, including after truncation, and lists never become empty. The cutoff keeps the value zero at extinction. This proves (13) after slightly reducing the margin.

### Finishing the fixed-limit case

Add to $f$ a smooth function $k(Z)$ with $k(0)=0$, $k'(0)$ as large as desired, $k'\ge-\eta/(2\lambda)$ and $k(1)<0$. Such a function is obtained by adding a sufficiently narrow nonnegative smooth bump at zero to the constant derivative $-\eta/(2\lambda)$. Since $\mathcal D_\lambda k=\lambda A k'$, this preserves half the margin (13). Take $k'(0)$ large enough to make every $f_i$ at extinction strictly positive, uniformly in the number of nodes.

Set $\chi=0$ in the finite-graph comparison. Along any sequence with the scaled parameter tending to this fixed $\lambda$, (7) and the derivative bounds transfer (13) to (8) with a constant positive margin. Indeed the differences from $\lambda$ cost $o(A)$, and the operator errors paired with $w$ cost $O(H_0/\sqrt a)$ by Cauchy–Schwarz. The error $U$ paired with $f_i$ has the same bound, because one can subtract the values of that derivative polynomial at $Z$ separately for each label, leaving a vector of norm $O(\sqrt V)$. The empirical chain rule costs $O(A/m)$ as noted after (9).

At full fixation $a^2m f({\bf1})<0$ dominates the mixed term and $Q_*$. On any private singleton $Q=a f_i({\bf0})+O(1)$, positive of order $a$, and on a B singleton $Q=O(a)$. The uniform mean is therefore positive of order $a$ since the B fraction is $O(1/a)$. The singleton expansion as in the other case yields the required strict inequality. This completes the proof for all bounded scaled parameters.

## All fitnesses

If infinitely many orders of the simple family had an exceptional nonneutral fitness, choose one such fitness at each of those orders. Part II rules out the advantageous side and an interval next to zero. Part III rules out any subsequence bounded away from both zero and one on the disadvantageous side. Thus, passing to a subsequence, the fitnesses tend to one from below. The delayed activation estimate in Part II excludes unbounded $a(1-r)$ by passing to a further subsequence tending to infinity. For bounded $a(1-r)$, the parameter $-a\log r$ is bounded as well, and Part IV gives the last contradiction. This proves the infinite simple theorem.

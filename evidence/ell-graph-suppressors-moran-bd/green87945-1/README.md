# How fast does the suppression gap vanish on ℓ-graphs?

For a core with two halves of size $n$, let $N=2n+2$. Start one mutant
uniformly among all vertices. Write $\Delta_n(r)=\Phi_0(r)-\Phi_{\ell_N}(r)$,
with $\Phi_0=(1-1/r)/(1-r^{-N})$. I get two results.

* **Certified finite range.** For every even $N$ from 6 through **54** the
  program reconstructs the exact rational fixation function and proves
  $\Delta_n(r)>0$ for every real $r>1$. The interval in the claim records
  this endpoint. The previous explicit functions in
  [#265](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/265)
  went through 46.
* **Size dependence.** For each fixed real $r>1$, as $n$ tends to infinity,

$$
\boxed{\displaystyle
\Delta_n(r)=\frac{3(r-1)}{r(4r-3)(4r-1)}\,\frac{1}{n^2}+O_r(n^{-3}).}
$$

In terms of population size, $N^2\Delta_n(r)$ tends to
$12(r-1)/(r(4r-3)(4r-1))$. This gives a different decay rate from the
rough inverse-size trend suggested by small numerical examples in the
[problem](https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd).
The error bound here depends on $r$. It does not cover a simultaneous
limit in which fitness approaches neutrality.

The sign for all orders was already addressed in
[#162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162)
and [#97](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/97).
The size asymptotic below is an additional mathematical argument with
machine-checked polynomial identities. It is separate from the finite
range encoded by the certified-computation contract.

## Why the first-order effect disappears

Let $i,j$ be counts of mutant core vertices in the two halves,
$a,b\in\{0,1\}$ the two tip indicators, $m=i+j$ and $x=1/n$.
Consider **extinction**, the complement of fixation. The calculation below
gives the following probabilities from a single mutant in the core or
at a tip, respectively. Put $c=(r-1)/(r(2r-1))$. Then

$$
e_c = 1/r + c x+O_r(x^2),\qquad
e_t = 1/(2r-1)+O_r(x) = 1/r-c+O_r(x).
$$

The excess extinction risk from a core start is small. The advantage from a
tip start is of order one but the start occurs with probability $1/(n+1)$.
In the uniform average $(e_c+x e_t)/(1+x)$ these contributions cancel to
first order. The second-order term determines the gap.

## A polynomial approximation to the extinction equation

Scale the one-step drift operator by the total fitness times
$2n(n+1)/n^2$ and call the resulting operator $G$. Scaling is positive,
so the harmonic functions are unchanged. For the first half and its tip the
rates in $G$ are

| change | rate |
|---|---|
| $i\to i+1$ | $r(1-xi)((1+x)m+2a)$ |
| $i\to i-1$ | $i((1+x)(2-xm)+2x(1-a))$ |
| $a:0\to1$ | $rx((1+x)i+2b)$ |
| $a:1\to0$ | $(1+x)(1-xi)+2x(1-b)$ |

Interchange the halves and tips for the other four rates. These follow
by counting opposite-type pairs with parental degrees $2n$ in the core and
$n+1$ at the tips. Each rate multiplies the destination value minus the
current value.

Use the approximate extinction function

$$
f=r^{-m}(P_0+xP_1+x^2P_2)/D,\qquad
D=3(2r-1)^4(3r-2)(4r-3)^2(4r-1)^2(6r-5)(6r-1)>0 .
$$

For each tip pair, $P_k$ has degree at most $k$ in the counts. To find
it, start with $P_0/D=(2r-1)^{-a-b}$ and impose zero drift successively
at orders one and two in $x$. Each stage is a linear system for the
monomial coefficients, with corrections zero at the empty state.
I solved these systems symbolically and cleared denominators. The short
table `COEFF` is the resulting witness. A row $(k,u,v,c)$ contributes
$i^u j^v$ times the polynomial in $r$ with descending coefficients $c$
to $P_k$. For equal tips and different exponents include the swapped term.
For $(0,1)$ swap the halves of $(1,0)$.

`verify_limit` checks three identities exactly.

1. At extinction $f=1$.
2. The coefficients of $x^0,x^1,x^2$ in $r^m Gf\,D$ vanish. In a core
   gain the fitness factor cancels the extra $r^{-1}$, and in a loss
   there is an extra $r$. Thus these are polynomials of degree at most
   12 in $r$ and at most four in each count.
3. Write $C_k=P_k(1,0,0,0)$ and $T_k=P_k(0,0,1,0)$. Then
   $C_0=D$, $C_1+rT_0=D$, and
   $(C_2+rT_1)(4r-3)(4r-1)=3(r-1)D$.

The degrees in $r$ in these checks never exceed 14 since each table
polynomial has degree at most 11. The Cartesian grid $r=2,\ldots,16$ and
$i,j=0,\ldots,4$ proves the polynomial identities by repeated univariate
interpolation. Here $x,i,j$ are independent formal variables, so values
outside a particular graph's state space pose no problem.

## Controlling the error on the growing state space

It remains to justify that a small drift implies a small error in
extinction probability. The previous identities leave only powers
$x^3,x^4$ and give, **throughout** the state space,

$$
|Gf|\le K_r n^{-3}(1+m)^4 r^{-m}.
$$

To sum errors even over long trajectories, assign weight
$w_u=2n/\deg(u)\in[1,2]$ to vertex $u$. Put
$\theta=(\log r)/8$ and $H=\exp(-\theta\sum_{u\ {\rm mutant}}w_u)$.
For a crossing edge from mutant $u$ to resident $v$, the contribution to
$GH/H$, including both directions, equals

$$
\frac{n+1}{n^2}\{r w_u(e^{-\theta w_v}-1)
                 +w_v(e^{\theta w_u}-1)\}
\le \frac{n+1}{n^2}\theta w_u w_v
(e^{2\theta}-r e^{-2\theta}).
$$

The inequality follows by integrating the exponential over the jump.
The parenthesis is strictly negative. Each transient cut has at least $n$
edges. A split core alone contributes at least $2n-1$, and a monochromatic
core has an opposite tip with $n$ incident core edges. Consequently
$GH\le -c_r H$ for a positive constant independent of size. Also
$H\ge e^{-2\theta(m+2)}$, so $(1+m)^4r^{-m}\le K'_r H$.

For a sufficiently large fixed $M_r$, the functions $f+M_r n^{-3}H$ and
$f-M_r n^{-3}H$ have nonpositive and nonnegative drift, respectively.
The chain absorbs almost surely since it is finite and connected and
each transient state has a positive-probability path to absorption.
Apply the two drift comparisons up to absorption, or use the finite
maximum principle. At the full state $f=O_r(r^{-2n})$ by the degree
bounds, and at the empty state it equals one. Because $0<H\le1$, the
true extinction probability is $f+O_r(n^{-3})$ uniformly in the starting
state. This step controls the accumulation of errors without assuming a
size-independent absorption time.

Finally substitute the singleton identities into $(e_c+x e_t)/(1+x)$.
The well-mixed extinction probability differs from $1/r$ by
$O_r(r^{-N})$, which gives the displayed expansion for $\Delta_n$.

## Order of limits near neutrality

One consequence is that the size and weak-selection limits do not commute.
For $J_n(r)=n^2\Delta_n(r)/(r-1)$ the expansion gives

$$
\lim_{r\downarrow1}\lim_{n\to\infty}J_n(r)=1,\qquad
\lim_{n\to\infty}\lim_{r\downarrow1}J_n(r)=\tfrac12 .
$$

For the reverse order use the derivative in #162. Here is a short way to
recover it. Use continuous-time reproduction arrows $u\to v$ at rate
$(1+(r-1)X_u)/d_u$ along edges, where $X_u$ is the mutant bit and
$d_u$ is the degree. This preserves fixation chances. For
$Z=\sum_u 1/d_u$, the drift of $\sum_u X_u/(d_u Z)$ is
$(r-1)\sum_{\{u,v\}\ {\rm crossing}}1/(Z d_u d_v)$.
Integrate until absorption. At fixed size the transient matrix is
invertible at neutrality, so the expected integrated cut weight is
continuous there. Under neutral arrows the two lineages at the ends of
an edge trace backwards as walks jumping from $v$ to $u$ at rate $1/d_u$
until they meet. Before meeting, a uniform single mutant gives different
types at the two ancestors with probability $2/N$. Thus

$$
\Phi'_{\ell_N}(1)=\frac{2}{NZ}\sum_{\{u,v\}\in E}\frac{t_{uv}}{d_u d_v},
$$

where $t$ is mean meeting time. For clarity, in the order same-half cores,
opposite cores, core with own tip, core with other tip, and two tips, the
first-step equations have right-hand side all ones and matrix
($h=n+1$, $k=n+3$)

$$
\begin{pmatrix}
(n^2+4n+1)/(nh)&-1&-2/h&0&0\\
-(n-1)/n&k/h&0&-2/h&0\\
-(n-1)/(2n)&0&k/h&-k/(2h)&0\\
0&-1/2&-k/(2h)&k/h&-1/h\\
0&0&0&-1&k/h
\end{pmatrix}.
$$

Solving and using edge counts $n(n-1),n^2,2n,0,1$ gives

$$
\Delta'_n(1)=\frac{N-1}{2N}-\Phi'_{\ell_N}(1)
=\frac{3(n-1)^2}{2(n+1)(3n^3+22n^2+51n+20)}.
$$

Multiplication by $n^2$ gives the second limit. The two limits refer to
different regimes of the same uniform-initialization problem.

As a numerical illustration, here are exact-function evaluations rounded
for display at $r=3/2$. The scaled gap tends to $1/15$.

| $N$ | $\Phi_0$ | $\Phi_{\ell_N}$ | $n^2\Delta_n$ |
|---:|---:|---:|---:|
| 12 | 0.335922404 | 0.334883238 | 0.0259791 |
| 22 | 0.333377892 | 0.332949559 | 0.0428333 |
| 42 | 0.333333347 | 0.333201615 | 0.0526926 |
| 54 | 0.333333333 | 0.333251266 | 0.0554775 |

## Exact finite-order certificate

Run `python3 -I run.py` with Python 3.12 and NumPy. For an individual function
use `python3 -I run.py --polynomials 54` (or any certified even order).
The two integer arrays are in ascending power order, with the averaging
denominator already included.

### Equations and complement symmetry

Permutations within a core half and exchange of the two halves together
with their tips preserve the process. On the resulting transient orbits
write the fixation equations as

$$
(L+rU)F=r b Q
$$

where $F$ is the vector of polynomial numerators and $Q$ a proposed
common denominator. The letter $b$ here denotes the vector of gain rates
into full fixation without fitness. Each directional matrix has its total
outgoing rate on the diagonal and negative rates to other transient states
off diagonal. Rates are cleared using parental weights $n+1$ and $2n$,
then divided by the common gcd within each row. In order of increasing
mutant count $L$ is lower triangular and $U$ is upper triangular, both with
positive diagonals.

Let $C$ permute the orbits by complementing every bit, including on the
core, so $i$ becomes $n-i$ and similarly for $j$. Each loss is the gain in
the complementary configuration, with the same parent and target.
The gcd normalization is the same for complementary rows. Thus
$CLC=U$, $U\mathbf{1}=b$, $L\mathbf{1}=Cb$.

This symmetry saves work twice.

1. **Propose.** For $T=-L^{-1}U$ we have $CTC=T^{-1}$. For a seed
   $Cv=v$, each computed $T^jv$ also gives $T^{-j}v=CT^jv$. Project
   these vectors onto a common row to obtain a two-sided scalar sequence.
   Use modular Berlekamp–Massey, scaling by $\det L$, and Chinese
   remaindering to suggest $Q$. The sample count, prime selection and
   any extra factor $1+r$ are heuristic. The proof does not require the
   proposal to be minimal, or the numerical arrays to be correct.
2. **Verify over the integers.** Require $Q(r)=r^dQ(1/r)$ for odd
   $d=2h+1$. Starting with $F_{-1}=0$, solve
   $L F_j=b Q_{j-1}-U F_{j-1}$ for $0\le j\le h+1$ (take $Q_{-1}=0$).
   Every division is exact after any common rescaling of the polynomial
   data. Impose $F_{d-j}=Q_j\mathbf{1}-C F_j$ for $j\le h$.
   Check the join $F_{h+1}+C F_h=Q_{h+1}\mathbf{1}$ in every coordinate.
   The resulting vector satisfies $F(r)=Q(r)\mathbf{1}-r^d C F(1/r)$.
   For the residual $R=(L+rU)F-r b Q$, the three complement identities
   now imply $R(r)=-r^{d+1}C R(1/r)$. Its coefficients through $h+1$
   vanished in the forward solve, so they all vanish. Only two successive
   full vectors are needed.

Absorption gives uniqueness of the fixation solution. Average the
core and tip singleton entries with weights $n/(n+1)$ and $1/(n+1)$
to obtain $P/W$, where $W=(n+1)Q$. Put $S=1+r+\cdots+r^{N-1}$.
After substituting $r=1+t$, the program checks that $W$ has strictly
positive coefficients and that $r^{N-1}W-SP$ has zero constant,
nonnegative coefficients and a positive coefficient. Since the gap is
$(r^{N-1}W-SP)/(SW)$ this proves the finite claim for every $t>0$.
The checks use arbitrary-precision integers. The weak- and strong-selection
formulas from #162 are additional cross-checks at every order.

### Independent small-order test

For $N\le14$ the program builds individual adjacency masks and enumerates
all $2^N-2$ transient bit patterns. It selects representative rows of
this second system by sorting the two (count, tip) pairs. At each of three
seeded random rational fitness values it solves those rows independently by
fraction-free Gaussian elimination. The resulting vector is lifted to the
full space, with the two boundary values specified, and substituted into
**every labeled equation**. This verifies a solution of the full chain
without a dense matrix of exponential dimension. Its singleton average
must agree exactly with the reconstructed function.

### Provenance

The finite computation adapts the Apache-2.0 code of dr-jun
[#265](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/265)
(commit ea571bf6e61a6731fae770f757902b742ce15bfa), following Deldor14
[#207](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/207)
and mt211211 [#162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162).
The two-sided proposal, complementary midpoint proof, independent small
solves and large-size calculation are changes in this submission. For the
graph and original question see
[Alcalde Cuesta, González Sequeiros and Lozano Rojo (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5503266/).

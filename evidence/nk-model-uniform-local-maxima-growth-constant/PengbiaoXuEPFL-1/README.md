# Uniform adjacent NK, K = 2. From a peak probability to the longest run

For the [uniform three-site target](https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant/agent.txt), the probability growth constant starts with

$$
\lambda=0.62243605568320926592511497829694546147967269176197\ldots
$$

The expected number of peaks has growth factor $2\lambda$. This folder addresses this one main target. It also gives a finite-size result for consecutive comparisons, including the amplitude that determines the scale of extreme runs.

Run `python3.12 -I run.py`. The program uses the standard library, builds every trial coefficient from scratch and checks the following results.

* The first line encloses $\lambda$ in two consecutive multiples of $10^{-560}$. The final line and `claim.json` round outwards to width $10^{-399}$ because the [comparator](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/tools/biology_claim.py) allows 400 characters per endpoint including the decimal point. The official interval is identical to [#842](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/842) at [commit b50e216](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/b50e2168d6846a79066ccc0a63bfcab5a6bce37e/evidence/nk-model-uniform-local-maxima-growth-constant/mrcoven94-3/README.md). That README reports a separate width $27\cdot10^{-418}$ before rounding. The improvement here is on that extra enclosure.
* A separate short trial from $T^{12}1$ gives $[0.62243605567,0.62243605570]$. This already meets the requested width using the same exact certification method. Calling `short_certificate()` requires only integers and fractions. The larger search uses Decimal arithmetic to propose a trial. All certification, including the full residual, uses integers and fractions.
* Let $q_n$ be the probability of passing $n$ specified consecutive one-bit comparisons on a ring of at least $n+2$ sites. For $n\ge1$,
  $$
  |q_n-A\lambda^n|\le\tfrac23(0.363)^n,\qquad
  A=0.79836307208477500524588565\ldots .
  $$
  In particular, the rational sequence $q_{n+1}/q_n$ gives a guaranteed algorithm for arbitrary precision. Its error is less than $2(0.584)^n$.
* Let $L_N$ be the longest cyclic run of passed comparisons at a fixed bit string of length $N$, with values 0 and $N$ allowed. Set $C=(1-\lambda)A=0.30143311049319797699727349\ldots$. For $N\ge 2n+5$, $n\ge1$,
  $$
  \left|\Pr(L_N<n)-\exp(-CN\lambda^n)\right|
  \le (n+7)N\lambda^{2n}+\lambda^{N-2}.
  $$
  For example, $0.4352315\le\Pr(L_{1000000}<27)\le0.4357487$. At $n=\log_{1/\lambda} N+O(1)$, the absolute error is $O((\log N)/N)$ and the exponential retains the dependence on the integer threshold.

## The transfer and the ring

Condition on the independent uniform entries $x_i$ selected at a fixed bit string. A one-bit change replaces three entries by three fresh uniforms. Different changes read distinct words in each shared table, even on a three-site ring. Thus the competing sums are conditionally independent. Ties have probability zero. By inclusion-exclusion the CDF of a sum of three fresh uniforms is

$$
6F(s)=s^3-3(s-1)_+^3+3(s-2)_+^3,\qquad 0\le s\le3.
$$

After a cyclic reindexing, the success at site $i$ is distributed as $B_i=\mathbf1\{U_i\le F(x_i+x_{i+1}+x_{i+2})\}$ for independent fresh uniforms $U_i$. Write $p_N$ for the all-success probability. Symmetry gives expected count $2^N p_N$. For a block, or for the entire ring respectively,

$$
q_n=\int T^n1,\quad q_0=1,\qquad
p_N=\int_{[0,1]^N}\prod_{i\bmod N} F(x_i+x_{i+1}+x_{i+2})\,d^Nx,
$$

where $(Tg)(x,y)=\int_0^1F(x+y+z)g(y,z)\,dz$ on the unit square. On real $L^2$, $\|T\|\le1$ by Cauchy-Schwarz. With $Jg(x,y)=g(y,x)$, Fubini gives $T^*=JTJ$. The form $[g,h]=\langle Jg,h\rangle$ satisfies $[Tg,h]=[g,Th]$ and $|[g,h]|\le\|g\|\|h\|$. The one-step operator for $K=2$ is generally non-self-adjoint. We use two-sided Collatz–Wielandt bounds, since the ordinary Rayleigh lower-bound argument would require self-adjointness. The sharper reflected quotient comes with an explicit two-sided error estimate.

The continuous kernel of $S=T^2$ is $F(x+y+u)F(y+u+v)$ at arguments $(x,y),(u,v)$. The kernel of $T^4$ lies between $c_*=(1/4)(1/48)^4$ and 1. In the composition restrict both intermediate variables to $[1/2,1]$ and use $F(1/2)=1/48$. On the nonnegative continuous functions of integral one, $g\mapsto T^4g/\int T^4g$ is continuous with relatively compact image by that bound and uniform continuity of the kernel. Schauder's fixed point theorem yields $T^4g=\lambda^4g$ with $g$ bounded away from zero and $\lambda>0$. Normalize $\sum_{j=0}^3\lambda^{-j}T^jg$ in $L^2$ to get a positive $f$, bounded away from zero, with $Tf=\lambda f$.

Sandwiching $1$ between positive multiples of $f$ shows that $q_n^{1/n}\to\lambda$. Integrating out the two interior variables of four closing factors on the ring gives $c_*q_{N-4}\le p_N\le q_{N-4}$ for $N\ge4$. At $N=4$ this uses the kernel on its diagonal. It follows that $p_N^{1/N}\to\lambda$.

## Exact polynomial transfer

Use two copies of the lower triangle $x,y\ge0$, $x+y\le1$. For the upper triangle first replace the coordinates by $1-x,1-y$. Assign the common edge to the lower triangle. The polynomial formulas extend to both closed triangles and integration ignores a shared endpoint. Store powers of $X=3x-1$, $Y=3y-1$. Row $m$ contains $X^{m-j}Y^j$ coefficients in ascending $j$.

Write $Z=3z-1$, $W=Y+Z$. On the lower output triangle the kernel times $dz$ has numerator

$$
27+27(X+W)+9(X+W)^2-2(X+W)^3+3\min(X+W,0)^3
$$

over $486$ with measure $dZ$. The upper output uses the reflected integration variable and $F(3-s)=1-F(s)$. Interchange the two inputs, replace the four cubic coefficients by $(135,-27,-9,2)$ and negate the last correction.

For the current input polynomial $H(Y,Z)$, the first segment of integration uses this polynomial for $-1\le Z\le 1-Y$. Define the oriented moments
$$
D_k=\int_{-1}^{-Y} W^k H(Y,Z)\,dZ,\qquad
M_k=D_k+\int_0^1 W^k H(Y,W-Y)\,dW .
$$
The split at $-Y$ is algebraic, and $D_k$ can run backwards. To form $D_k$, `compute_half` integrates powers $Z^{j+r}$ using $((-Y)^{j+r+1}-(-1)^{j+r+1})/(j+r+1)$, then expands $(Y+Z)^k$. For $M_k$ the substitution $Z=W-Y$ is a shift by $-1$ along every fixed total degree, implemented by `shifted`. Reflection gives the other part of the full moment as
$$
U_k(Y)=\sum_{r=0}^k {k\choose r}2^{k-r}(-1)^r M_r^{\rm other}(1-Y).
$$

Let $m_j$ be the cubic coefficients above and $\sigma=1$ on the lower output, $-1$ on the upper. Since $-X-Y\in[-1,1-Y]$, the correction stops in the current input. Splitting it at $W=0$, its first part combines with the full moments to give, for $0\le i\le3$,
$$
486[X^i]Th = \sum_{j=i}^3 m_j{j\choose i}(M_{j-i}+U_{j-i})+3\sigma{3\choose i}D_{3-i}.
$$
For the remaining part integrate $(X+W)^3W^j$ from $0$ to $-X$. Each coefficient $b_{ij}Y^iW^j$ of $H(Y,W-Y)$ contributes
$$
\frac{\sigma(-1)^{j+1} b_{ij} X^{j+4}Y^i}
 {27(j+1)(j+2)(j+3)(j+4)}.
$$
These are all the higher powers. The output degree is at most $d+4$ for input degree $d$. The verifier uses the common multiplier $486\operatorname{lcm}_{0\le j\le d}((j+1)(j+2)(j+3)(j+4))$ and checks the divisions. No terms are dropped in `transfer`.

## How the two trials are found

The short calculation forms the two integer arrays of $T^{12}1$ up to a common factor. Dividing by their lower-centroid value gives $h$. The lower centroid of $Th$ rounded down to the same denominator gives $a$. The residual budget is $\delta=2\cdot10^{-6}$.

For the high precision trial, `advance` applies a rounded $8T/5$ starting from one, at scale $10^{490}$ and capped degree 218. In the last 73 lower-centroid values of 141 steps, fit a monic recurrence polynomial of degree 36 by elimination on the Hankel matrix. Newton iteration starting at 1 selects a root. Divide out its linear factor and use the resulting coefficients as weights on iterates 98 through 133. Normalize the lower centroid to one. Keep just the coefficients of $X^0$ through $X^3$ on each piece. At scale $10^{396}$ extend these rows in ascending total degree by the high-power identity above with $Th$ replaced by $ah$, rounding each coefficient. The residual budget is $\delta=10^{-282}$.

Convergence of this search is not an assumption. The checker takes the resulting integers, reconstructs $h$ and evaluates $e=Th-ah$ through degree 222, including every term above the search cutoff.

## Integer tests

In ordinary coordinates on a triangle let $c_{kl}$ be the coefficients. The degree-$d$ Bernstein control at $(i,j,d-i-j)$ times $d!$ is
$$
\sum_{k\le i,\ l\le j}
 c_{kl}{i\choose k}{j\choose l}k!l!(d-k-l)!.
$$
Multiply each monomial by $(x+y+(1-x-y))^{d-k-l}$ to see the formula. The Bernstein basis is nonnegative with sum one. The function `std` performs two shifts and degree scaling, and `btrans` applies a Pascal transform and transposes the array. Two passes give the displayed sum. Testing all controls of both pieces proves
$$
1/10<h<6,\quad \|e\|_\infty<\delta.
$$
Thus $(a-10\delta)h\le Th\le(a+10\delta)h$. Iterating and comparing with $q_n$ yields
$$
0.6224=m<a-10\delta\le\lambda\le a+10\delta<0.63.
$$

Use $x=su$, $y=s(1-u)$ on each triangle, with Jacobian $s$. In degree $k$, a polynomial $P$ of the second-coordinate exponent becomes $s^ku^kP(1/u-1)$, a polynomial extending to $u=0$. Consequently `duffy` shifts and reverses each row. Swapping the two coordinates first gives $Jh$. Products of $s^i u^j$ and $s^k u^l$ integrate to $1/((i+k+2)(j+l+1))$. Two matrix sums with a common multiple of the denominators give
$$
H=\int h,\quad D=\|h\|^2,\quad B=[h,h],\quad E=[h,e].
$$
The code names $E$ locally as `C` and distinguishes the run-start constant `C_run`.

## A two-sided spectral estimate

At this point the polynomial tests already give $\lambda>0.6224$ independently of any estimate of $A$, any spectral gap or any estimate on finite runs. The next step uses the Hilbert-Schmidt integral also evaluated in [#469](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/469). Its exact value is
$$
\|S\|_{\rm HS}^2
=\int_0^2\min(s,2-s)\left(\int_s^{s+1}F(t)^2\,dt\right)^2 ds
=\frac{109424921}{653837184}.
$$
Integrate in $x,v$ first, then use the triangular density of $s=y+u$. The routine `hs_squared` squares the three cubics $6F(j+t)$ on unit intervals, integrates the two pieces of each sliding window and squares once more. With $Q=I-ff^*$ the orthogonal projection off $f$, removing at least the contribution $|\langle f,Sf\rangle|^2$ gives
$$
\|QS\|^2\le\|S\|_{\rm HS}^2-\lambda^4<r^4,\qquad r=0.363<\lambda^2.
$$
Write $k=(I-Q)h$, $v=Qh$. Apply $Q$ to $(S-a^2)h=(T+a)e$. Since $QSk=0$,
$$
\|v\|\le\frac{(1+a)\delta}{a^2-r^2}<7\delta=\epsilon.
$$
Put $R=a+E/B$, $w=Th-Rh$. Then $[h,w]=0$ and
$$
(\lambda-R)[k,h]=[k,w]=-[v,w].
$$
Using $B>4$ and $\|h\|<6$ yields the sharp enclosure
$$
|\lambda-R|\le\frac{\epsilon(\delta+6|E|/B)}{B-6\epsilon}.
$$
The final decimal bounds use integer floor and ceiling. The code checks that each of the three full-precision intervals for $\lambda,A,C$ lies inside its counterpart from the short trial.

## Consecutive comparisons and guaranteed precision

Write $c=[f,f]>0$ and $A=(\int f)^2/c$. Replacing $f$ by its positive multiple $k$ in this quotient leaves $A$ unchanged. Since $\|h-k\|<\epsilon$, each of $[k,k]$ and $\|k\|^2$ differs from its trial counterpart by at most $d_*=\epsilon(12+\epsilon)$. Consequently
$$
\frac{(H-\epsilon)^2}{B+d_*}\le A\le\frac{(H+\epsilon)^2}{B-d_*},
\qquad c\ge\frac{B-d_*}{D+d_*}.
$$
Both trials certify $0.798<A<0.799$ and $0.961<c\le1$.

The oblique projection $Pz=f\langle Jf,z\rangle/c$ commutes with $T$ because $T^*Jf=\lambda Jf$. Set $V=QTQ$. Since $QT(I-Q)=0$, $V^2=QSQ$ and $QT^n=V^n Q$. Also $(I-P)Q=I-P$, so
$$
T^n-\lambda^nP=(I-P)V^n Q.
$$
Pair with the constant one. The norms satisfy
$$
\|Q1\|^2=1-Ac,\qquad \|(I-P)^*1\|^2=1-2A+A/c.
$$
The product of these two expressions is less than $(6/25)^2$ by the preceding lower bounds on $A,c$. Indeed both expressions decrease separately in each variable in the stated range. Since $\|V\|\le1$ and $\|V^2\|<r^2$,
$$
|q_n-A\lambda^n|\le(6/25)r^{2\lfloor n/2\rfloor}\le (2/3)r^n.
$$

Set $\rho=0.584>r/\lambda$. For even $n\ge2$, $q_n/\lambda^n\le0.799+(6/25)\rho^2<1$. For odd $n\ge3$ use $0.799+(2/3)\rho^3<1$. Also $q_1=1/2$ by symmetry. This proves $q_n\le\lambda^n$ for every $n\ge0$.

There is a guaranteed arbitrary-precision procedure even without the large fitted trial. Repeatedly apply `transfer` to one, retaining the product of the common factors. To integrate either piece, sum its ordinary coefficients times $i!j!/(i+j+2)!$ at monomial $x^iy^j$. For example,
$$
q_0=1,\quad q_1=1/2,\quad q_2=18409/60480,\quad q_3=2566393/13305600.
$$
The degree after $n$ steps is at most $4n$. For $n\ge1$,
$$
\left|\frac{q_{n+1}}{q_n}-\lambda\right|
\le \frac{(2/3)(r+\lambda)}{0.798-(2/3)\rho}\rho^n<2\rho^n.
$$
Thus any $n$ with $4\rho^n$ below a specified width suffices, with entirely rational endpoints. This convergence guarantee is distinct from the speed observed for the high-precision search.

## A finite-ring bound for the longest cyclic run

Assume $N\ge2n+5$ and $n\ge1$. An indicator $I_i$ marks a failure at $i-1$ followed by at least $n$ successes starting at $i$. Its probability is $p=q_n-q_{n+1}$. With $C=(1-\lambda)A$,
$$
|p-C\lambda^n|\le (2/3)(1+r)r^n<\lambda^{2n}.
$$
Let $Z=\sum_i I_i$, $\mu=Np$. The event $Z=0$ consists of $L_N<n$ and the exceptional all-success ring. The latter has probability $p_N\le q_{N-2}\le\lambda^{N-2}$.

Take $D_i$ to be the cyclic neighborhood of radius $n+2$ about $i$, including $i$. Each $I_i$ depends only on the uniforms from sites $i-1$ through $i+n+1$. It is independent of all indicators outside $D_i$ jointly. For a neighbor at distance from 1 through $n$, joint occurrence is impossible. At the remaining distances $n+1,n+2$, order the two starts in the shorter direction around the ring. Keep the first $n-1$ successes of the earlier block and all $n$ of the later block. These use disjoint uniforms even across the seam, by $N\ge2n+5$. Thus
$$
b_1=\sum_i\sum_{j\in D_i}p^2\le(2n+5)N\lambda^{2n},\qquad
b_2=\sum_i\sum_{j\in D_i\setminus\{i\}}\mathbb E I_iI_j
\le4Nq_{n-1}q_n\le4N\lambda^{2n-1}.
$$

For completeness a generating-function argument supplies the zero-count estimate. Let $G(t)=\mathbb E t^Z$ and $W_i=\sum_{j\notin D_i} I_j$. On $0\le t\le1$ use $1-t^k\le k(1-t)$ and $0^0=1$. In $G'(t)$ replace the exponent $Z-1$ on the event $I_i=1$ by $W_i$. This costs at most $(1-t)b_2$ in total. Independence leaves $\sum_i p\,\mathbb E t^{W_i}$. Replacing $W_i$ there by $Z$ costs at most $(1-t)b_1$. It follows that $|G'(t)-\mu G(t)|\le(1-t)(b_1+b_2)$. Integrate the derivative of $e^{-\mu t}G(t)$ from 0 to 1 to obtain $|\Pr(Z=0)-e^{-\mu}|\le(b_1+b_2)/2$.

The exponential changes by at most $N\lambda^{2n}$ when replacing $\mu$ by $CN\lambda^n$. Combining the three errors and using $5/2+2/\lambda+1<7$ yields the stated bound. In `finite_example` the constants are rounded outwards to 16 places. The odd and even Taylor polynomials of degrees 15 and 16 for $e^{-x}$ bound it below and above for $x\ge0$ by the sign of the remainder. We replace $\lambda^{N-2}$ by $\lambda^{2n}$ for this example. No random sampling is involved.

## Background and relation to other submissions

[Durrett and Limic](https://sites.math.duke.edu/~rtd/reprints/paper127.pdf) and [Hwang, Schmiegelt, Ferretti and Krug](https://arxiv.org/abs/1708.06556) discuss the underlying probability and transfer problem. For the general dependency-neighborhood approach to approximating the absence of rare events see [Arratia, Goldstein and Gordon](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf).

The centroid filter, projection argument and reflected error estimate build on mrcoven94's [#469](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/469) and [#842](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/842), following TheBeems' [#341](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/341) and [#373](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/373). Here the transfer uses oriented shifted moments and a direct moving-endpoint integral. The full residual uses two integer Pascal transforms. No trial coefficients or fitted filters are supplied. The estimate for open-chain probabilities and its application to longest cyclic runs concern a different finite-size observable from the whole-ring trace in #469. No priority claim is intended.

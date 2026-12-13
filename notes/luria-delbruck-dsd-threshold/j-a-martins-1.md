# Complete monotonicity of the canonical mode thresholds

**Status.** A computer-assisted mathematical proof for independent review, not a Lean verification or an experimental result. The qualitative [problem](https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold) has a proposed [formal solution](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/6). The [public handoff linked from PR 392](https://github.com/dhirabhishek/left-to-solve-biology/blob/aa1ff7266776ad48a9c5f82d9e9932029637ff1a/CANCER-HANDOFF.md#shape-of-the-critical-values-in-the-canonical-sequence) reports finite-order estimates and explicitly leaves all orders open. Here the proposed extension is an all-orders statement with the optimal Cauchy-kernel coefficient. The auxiliary finite-order argument in Appendix A is not needed beyond its analytic-root and coefficient sections and an elementary collocation lemma.

## Statement

For $m\ge2$ let $G(m)$ be the strictly positive solution of
$$
\psi_g(m-1)=\psi_g(m),\qquad \psi_g(x)=x(x^{-g}-(x+1)^{-g}).
$$
Thus the zero-based sequence is $\gamma_i=G(i+2)$. There exists a continuous $h$ with
$$
G(m)=\int_0^\infty e^{-mt}h(t)\,dt,\qquad
h(0)=1/2,\qquad h(t)>1/2\quad(t>0).
$$

It follows that $G(m)-1/(2m)$ has strictly alternating derivatives and strictly alternating forward differences of **all orders** and arbitrary positive increments. For every $r\ge1$ and any two strictly increasing lists of nonnegative real nodes, the kernel
$$
\left[G(m+x_i+y_j)-\frac{1}{2(m+x_i+y_j)}\right]_{i,j=1}^r
$$
has strictly positive determinant. In particular, for identical node lists, the threshold matrix strictly dominates one half the Cauchy matrix in quadratic-form order. The coefficient $1/2$ cannot be increased since $mG(m)\longrightarrow 1/2$.

## 1. The branch at infinity and small transform arguments

Use the equation
$$
F(z,g)=(1-z)^{1-g}+(1+z)^{-g}-2+z=0,\qquad z=1/m.
$$
The analytic-root and exact-coefficient sections of README.md, implemented by **verify.py**, give a branch $G(s)=\sum_{n\ge1}c_n s^{-n}$ holomorphic at infinity and on $|s|\ge3/2$ (continuation through the boundary by simplicity). They show
$$
c_1=1/2,\qquad c_2=1/12,\qquad c_1,\ldots,c_{1024}>0,\qquad |c_n|\le(3/2)^n.
$$
The exact $c_2$ follows by substitution in $H=F/(gz^2)=g-(g+1)z/2+(g+1)^2(g+2)z^2/12+O(z^3)$. For clarity, $H$ here uses the coefficient $(g+1)(g+2)(2g+2)/24$ at $z^2$, not a bound.

Define the entire function
$$
h(t)=\sum_{n\ge1}\frac{c_n t^{n-1}}{(n-1)!}.
$$
Termwise Laplace integration is justified by $|h(t)|\le(3/2)e^{3t/2}$ for $t\ge0$. For $0<t\le200$ the absolute tail after $n=1024$ is at most
$$
\frac{t}{200}\cdot\frac32\frac{300^{1024}}{1024!}\frac{1}{1-300/1025}
<\frac{t}{400}<c_2t .
$$
The first factor uses $(t/200)^{n-1}\le t/200$. Hence $h(t)>1/2$ there. It remains to prove this on the unbounded interval.

## 2. Analytic continuation to a slit half-plane

Write $\sigma=9/10$. For $\operatorname{Re}s\ge\sigma$, $|s|\le3/2$, off the cut $[\sigma,1]$, put
$$
z=1/s,\quad w=1-z,\quad L=-\log w,\quad M=\log(2-w),\quad a=M/L.
$$
Use principal logarithms with one-sided boundary values. In the upper half-plane $L=u-iv$ with $0\le v\le\pi$. Since
$$
|w|^2=1-(2\operatorname{Re}s-1)/|s|^2\le29/45,
$$
we have $u>1/5$ (for example $e^{2/5}<3/2$ by its Taylor series). Also $\operatorname{Re}(2-w)>1$. In the variable $T=(1-g)L$ the equation becomes
$$
\Phi(L,T)=e^{-T}+e^{aT-M}-1-w=0.
$$
Introduce the rational center, all decimals exact,
$$
p(L)=\frac{1.03640L+0.11055L^2+0.05819L^3}
{1+0.69345L+0.15500L^2+0.08396L^3}.
$$
Write $E=e^{-p}$, $J=e^{ap-M}$. The finite disk certificate **diskproof.py**, detailed below, verifies that the denominator does not vanish, $|p|\le1.9$, $|a|\le1$, and
$$
|E+J-1-w|+\frac{|E|+|J||a|^2}{180}
<\frac{|aJ-E|}{10}. \tag{1}
$$
This is also verified on the upper lip; conjugation gives the lower half. At $|T-p|=1/10$ the nonlinear Taylor remainder of $\Phi$ after its linear term has modulus at most $(|E|+|J||a|^2)/180$ because $e^{1/10}\le10/9$. Rouché's theorem applied to $(aJ-E)(T-p)$ gives one simple zero in each such disk. The strict inequality and uniqueness make the zero a holomorphic function of the parameter wherever $L$ is holomorphic; the root disks vary continuously so local branches agree. We have $|T|\le2$, whence $|G|=|1-T/L|\le11$ in this region.

At $s=3/2$, $L=\log3$ and the verifier checks $1/10<p(L)<L-1/10$. The unique root is real by conjugation, and $0<1-T/L<1$, so it agrees with the exterior germ: the strict-convexity proof in Appendix A requires only $s-1>0$, not $s\ge2$, and the positive root lies inside the exterior branch's unit disk. The two germs agree by simplicity. They continue to agree along the connected arc $|s|=3/2$, $\operatorname{Re}s\ge\sigma$: equality extends locally by uniqueness and is closed by continuity. This glues the inside and outside branches to a bounded analytic continuation on the slit region. The outside branch satisfies $|G|<1$.

## 3. Sign and size on the cut

For $\sigma<x<1$ at the upper boundary, $w<0$ and $L=\log(x/(1-x))-i\pi$. Since $|T|\le2$, $|G-1|\le2/\pi<1$. If $G$ were real, the imaginary part of $e^{(G-1)L}$ would force $G-1$ to be an integer. The only possibility $G=1$ fails because $F(z,1)=z^2/(1+z)>0$. Thus $\operatorname{Im}G(x+i0)$ never vanishes there. The same disk certificate gives
$$
\operatorname{Im}G(x+i0)<-1/20\quad\text{for }\ 97/100\le x\le98/100.
$$
Continuity now gives negative imaginary part on the entire upper lip.

## 4. Inverse Laplace density for large arguments

Put $B(s)=G(s)-1/(2s)$. For $|s|\ge3$ the coefficient bound gives $|B(s)|\le(9/2)|s|^{-2}$. Consequently for $t>0$
$$
h(t)-1/2=\frac{1}{2\pi i}\int_{3-i\infty}^{3+i\infty}e^{st}B(s)\,ds.
$$
Indeed, the absolutely integrated series starts at $s^{-2}$; close each term to the left and take its residue at zero. Shift the contour to $\operatorname{Re}s=\sigma$, going around the cut. The horizontal segments vanish by the same quadratic decay, and the short circular arcs at the cut endpoints vanish by boundedness. The two lip values are conjugate, so
$$
h(t)-1/2=
\frac{1}{2\pi i}\int_{\sigma-i\infty}^{\sigma+i\infty}e^{st}B(s)\,ds
-\frac1\pi\int_{\sigma}^{1}e^{xt}\operatorname{Im}G(x+i0)\,dx .
$$
The vertical integral uses the respective one-sided limits at height zero. Its absolute value is at most $13 e^{\sigma t}$: for $|\operatorname{Im}s|\le3$ use $|B|\le12$, and outside this segment use $(9/2)|\operatorname{Im}s|^{-2}$, giving $(72+3)/(2\pi)<13$. The cut contribution is positive and is at least $e^{0.97t}/8000$ using Section 3 and $\pi<4$. For $t\ge200$ this exceeds $13e^{0.9t}$ since $e^{14}>13\cdot8000$. This completes the proof of the strict lower bound on $h$.

## 5. Consequences

The original sequence has an explicit Hausdorff moment representation. Substitute $y=e^{-t}$:
$$
\gamma_i=\int_0^1 y^i\,[y h(-\log y)]\,dy.
$$
The residual sequence $\gamma_i-1/(2(i+2))$ has density $y(h(-\log y)-1/2)$, strictly positive for $0<y<1$.

The proof also extends to real $m>1$. The cut formula and boundedness give $h(t)=O(e^t)$, hence the integral is analytic on $\operatorname{Re}m>1$ and agrees with the continued $G$ there by the identity theorem. For real $m>1$ the integral is positive, solves $F=0$, and so gives the unique positive root by the same strict-convexity argument (which only needs $m-1>0$).

Differentiate the integral or take successive signed forward differences: a derivative of signed order $k$ inserts $t^k$, and each signed difference of positive step $b$ inserts $1-e^{-bt}$. All factors are strictly positive for $t>0$. Use $h(t)-1/2$ for the residual kernel.

For the determinant, expand by permutations and apply Fubini with weight $e^{-mt}(h(t)-1/2)dt$. Symmetrizing the variables gives the integral over $0<t_1<\cdots<t_r$ of
$$
\det[e^{-x_i t_j}]\,\det[e^{-y_i t_j}]
\prod_{j=1}^r e^{-m t_j}(h(t_j)-1/2)\,dt_j.
$$
Both determinants have sign $(-1)^{r(r-1)/2}$ and are nonzero: reverse the orders of the exponential rates to make them increasing, then all initial Wronskians are positive by the Vandermonde formula, and use the elementary collocation argument in Appendix A. This gives strict positivity and proves the quadratic-form comparison by Sylvester's criterion.

## 6. Audit trail for the disk certificate

Run **python3 verify.py** and **python3 diskproof.py** with Python 3.8 or newer; only the standard library is needed. The first uses exact rational and integer interval checks. The second uses integer complex disks at scale $S=10^{15}$: a triple $(a,b,r)$ contains the complex disk of center $(a+ib)/S$ and radius $r/S$.

* Norms are rounded outward by integer square root. Products use the radii bound $|x|r_y+|y|r_x+r_xr_y$; inversion uses $r/(|x|(|x|-r))$. Each truncating complex operation allows three units of last place, covering the square-root-of-two center truncation and the radius truncation. All division tests exclude zero denominators.
* Exponentials use degree 18 at the center divided by 64, remainder at most $3/19!<1/S$, then six squarings. Input variation with radius $r<1$ adds at most $|e^{x_0}|r/(1-r)$. For $M$ use $\log2-\sum_{j=1}^{48}(w_0/2)^j/j$, with $|w_0|\le0.9$. The tail is below $1/S$ and variation adds at most $r/(2-|w_0|-r)$. The enclosure of $\log 2$ is checked via $2\operatorname{atanh}(1/3)$.
* For $u\in[1/5,32]$, $-v\in[-\pi,0]$, cover with squares of side $0.4$, enclosing each in a disk. A square is discarded only if $|z|<2/3$ or $9|z|^2>10\operatorname{Re}z$ throughout, excluding the domain. Otherwise check (1) directly or bound the residual by its center value plus the disk radius times a bound on the derivative
$$
(aJ-E)p'(L)+J\big((M'-a)p(L)/L-M'\big)+w,\qquad M'=w/(2-w).
$$
If undecided, subdivide into four squares; failure at depth 12 raises an error. Observed: 359 discarded, 276 direct, 1,805 derivative checks, maximum depth 5.
* For $u\ge32$ use $q=1/L$, $|q|\le1/32$, $|w|<10^{-13}$. Divide numerator and denominator of $p$ by $L^3$ and evaluate $p=\log 2+(p-\log 2)$ after collecting the numerator of the difference, to reduce overestimation. The far check uses the stronger bound with $|J|$ instead of $|J||a|^2$.
* For the cut subinterval use $\log(x/(1-x))\in[3.4,4]$. The 60 disks centered at $3.405+0.01j-3.141i$ for $j=0,\ldots,59$ with radius $0.006$ cover the relevant line, since $3.14<\pi<22/7$. Enclose $1-(p(L)+\delta)/L$ with $|\delta|\le0.1$.

These finite checks certify the numerical inequalities, not the analytic argument or any claim of priority. No all-order positivity of the individual Taylor coefficients is assumed.

---

## Appendix A. Analytic root, coefficient certificate, and collocation

A computer-assisted mathematical extension for the [canonical sequence](https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold). This is not a Lean submission or an experimental finding. The [existing solution proposal](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/6) addresses the qualitative mode statement. A [public prior note](https://github.com/dhirabhishek/left-to-solve-biology/blob/aa1ff7266776ad48a9c5f82d9e9932029637ff1a/CANCER-HANDOFF.md#shape-of-the-critical-values-in-the-canonical-sequence) gives alternating finite differences through order 32 for increments at least one, and positive definite symmetric matrices through size 17 for gaps at least one. We adapt the same normalized equation but use a complex disk estimate, coefficient enclosures, and derivative matrices to remove both spacing restrictions.

### Claim

Let $\psi_g(x)=x(x^{-g}-(x+1)^{-g})$, and let $G(m)$ be the unique strictly positive root of $\psi_g(m-1)=\psi_g(m)$ for real $m\ge2$. The problem's zero-based sequence is $\gamma_i=G(i+2)$.

For every $0\le\lambda\le0.499999$, put $f(m)=G(m)-\lambda/m$.

1. For $0\le k\le78$, $(-1)^k f^{(k)}(m)>0$. Consequently the signed forward differences of $f$ of the same orders are strictly positive for **arbitrary positive increments**, not just integers or increments at least one.
2. For $1\le r\le32$ and any two strictly increasing lists of nonnegative real numbers $x_1,\ldots,x_r$ and $y_1,\ldots,y_r$,
$$
\det[f(m+x_i+y_j)]_{i,j=1}^r>0 .
$$
In particular, for identical node lists, the matrix of $G$ strictly dominates $0.499999$ times the corresponding Cauchy matrix in quadratic-form order.

This argument alone does not give all orders. The companion ALL_ORDERS.md adds analytic continuation and inversion to address all orders separately; its proof does not depend on the finite-order tail or Laguerre estimates here.

### Analytic root and a uniform coefficient bound

For $z=1/m$ use the normalized equation
$$
F(z,g)=(1-z)^{1-g}+(1+z)^{-g}-2+z=0.
$$
This is $m^{g-1}$ times the difference of the two $\psi$ values. For real $m\ge2$, $F(z,0)=0$ and $F$ is strictly convex in $g$. Its derivative at zero is negative: writing $n=m-1$ gives $mF_g(z,0)=n\log(1+1/n)-(n+1)\log(1+1/(n+1))<0$ because $x\log(1+1/x)$ is strictly increasing on $x>0$. Also $F(z,1)=z^2/(1+z)>0$. This gives the unique positive root in $(0,1)$.

For complex $|z|<1$ take the logarithms continued from $z=0$. Remove the trivial root by defining $H=F/(gz^2)$ with removable singularities filled in. Write $(v)_k=v(v+1)\cdots(v+k-1)$, with $(v)_0=1$. The binomial series has coefficient of $z^{j-2}$ in $H$ equal to
$$
\frac{(g+1)_{j-2}}{j!}
\begin{cases}
2g+j-2,& j\ {\rm even},\\
-j,& j\ {\rm odd}.
\end{cases}
$$
In particular $H(0,g)=g$. Pair neighbors by multiplying by $1+z$:
$$
(1+z)H=g+\frac{g-1}{2}z+
\sum_{j\ge4}\frac{(g-1)(g+1)_{j-3}}{j!}
\begin{cases}
2g+3j-4,& j\ {\rm even},\\
j,& j\ {\rm odd}
\end{cases}
z^{j-2}.
$$

On $|g|=1$ let $s=|1-g|/2$. For $j\ge4$ the modulus of the coefficient just displayed equals
$$
2s\prod_{\ell=1}^{j-3}
\sqrt{1-\frac{4\ell s^2}{(\ell+1)^2}}
\begin{cases}
\displaystyle \frac{3j-2}{j(j-1)}
\sqrt{1-\frac{8(3j-4)s^2}{(3j-2)^2}}, & j\ {\rm even},\\
1/(j-1),& j\ {\rm odd}.
\end{cases}
$$
It is at most 2. At $R=2/3$, split $s\in[0,1]$ into 128 equal intervals. Use each interval's upper endpoint for the factor $s$ outside the roots and its lower endpoint inside the roots. Round each square root upwards to a multiple of $10^{-7}$ using integer square root. Sum through $j=30$, including the bound $sR$ on the linear term, and add $2R^{29}/(1-R)$ for the tail. The attached verifier gives
$$
|(1+z)H-g|<0.932197<1\qquad (|g|=1,\ |z|\le R).
$$
By Rouché's theorem there is exactly one zero in $|g|<1$ counted with multiplicity; thus it is simple. The implicit function theorem and uniqueness give a holomorphic branch $g(z)=\sum_{n\ge1}c_nz^n$ on the disk, with $g(0)=0$. Cauchy's bound gives $|c_n|\le(3/2)^n$. The unique positive real root above shows $G(m)=g(1/m)$ for $m\ge2$.

### Exact finite checks

The accompanying standard-library Python verifier checks $c_1,\dots,c_{1024}>0$ by integer interval arithmetic. Here is why the check suffices. The series for $H$ starts with $g-(g+1)z/2+\cdots$, so $c_1=1/2$. Given the first $n-1$ coefficients, $n\ge2$, set the remaining coefficients provisionally to zero, obtaining the polynomial $p$. Then
$$
c_n=-2[z^{n+3}]F(z,p(z)).
$$
Indeed $F=gz^2H$ and $H(z,g(z))=0$, so $H(z,p(z))=-c_n z^n+O(z^{n+1})$ since $H_g(0,0)=1$. This proves the formula without dividing numerically by a small number.

To implement it, write $A=-p\log(1-z)$, $B=-p\log(1+z)$, $U=\exp A$, $V=\exp B$. Compute $A_j$ by summing $c_i/(j-i)$ over $1\le i<n$, $i<j$, and $B_j$ by including the signs $(-1)^{j-i}$. For $T=A,B$ and $W=\exp T$,
$$
W_j=T_j+\frac1j\sum_{i=2}^{j-2} i T_i W_{j-i},
$$
using $T_0=T_1=W_1=0$ and $W_0=1$. Only indices $n+1,n+2,n+3$ need recomputation, and the provisional coefficient sought is $U_{n+3}+V_{n+3}-U_{n+2}$. After finding $c_n$, the values at index $n+1$ change by $+c_n$ for $A,U$ and $-c_n$ for $B,V$; these corrected values are final.

Every pair of integers $(x,e)$ encloses $(x\pm e)/S$ for the same scale $S$. To divide an integer center and radius by a positive integer $b$, use $\lfloor x/b\rfloor$ and $\lfloor e/b\rfloor+2$. For multiplication before rescaling, use center $xy$ and radius $|x|f+|y|e+ef$ for the product of $(x,e)$ and $(y,f)$. Tests require strictly positive lower endpoints. No floating-point decision is used.

### Derivatives

Set $N=1024$. In $(-1)^k f^{(k)}$ the first term contributes at least $10^{-6}k!m^{-k-1}$. The other checked terms contribute positively. After division by $k!m^{-k-1}$ the absolute tail is at most
$$
2\sum_{n>N}(3/4)^n\binom{n+k-1}{k}
\ \le\
\frac{2(3/4)^{N+1}\binom{N+78}{78}}{1-\tfrac34(1+78/(N+1))}<10^{-6}.
$$
The ratio bound uses $k\le78$ and $n\ge N+1$. Uniform convergence locally at $m\ge2$ justifies differentiation term by term. Integrating a signed derivative over a box of side lengths given by the increments proves the forward-difference claim.

### Mixed derivatives and the spacing-free determinant bound

For any $1\le r\le32$ consider the matrix $[(-1)^{i+j} f^{(i+j)}(m)]_{0\le i,j<r}$. A term $m^{-n}$ in the series gives the quadratic form, at the vector of coefficients of a polynomial $P$ of degree $<r$,
$$
\int_0^\infty e^{-mx}\frac{x^{n-1}}{(n-1)!}P(x)^2\,dx .
$$
The first term therefore dominates $10^{-6}$ times the form for $n=1$, and the other checked terms are positive. After rescaling $u=mx$, write $Q(u)=P(u/m)$. The polynomials $L_i(u)=\sum_{a=0}^i(-1)^a\binom ia u^a/a!$ are orthonormal for $e^{-u}du$ on $[0,\infty)$: integrating the product of two generating functions $(1-t)^{-1}\exp(-ut/(1-t))$ with parameters $s,t$ near zero gives $(1-st)^{-1}$. Thus Cauchy–Schwarz gives
$$
Q(u)^2\le\left(\int_0^\infty e^{-v}Q(v)^2\,dv\right)\sum_{i=0}^{31} L_i(u)^2.
$$
For $q=n-1$ define the integer
$$
B(q)=\sum_{i=0}^{31}\sum_{a,b=0}^i
\binom ia\binom ib\binom{q+a+b}a\binom{q+b}b .
$$
Expanding the squares and taking absolute values shows that $B(q)$ bounds the integral of $e^{-u}u^q/q!$ times the sum of squares. Each summand's ratio on incrementing $q$ is $1+(a+b)/(q+1)\le1+62/(q+1)$. Hence the absolute tail divided by the $n=1$ form is at most
$$
2\sum_{n>N}(3/4)^n B(n-1)
\ \le\
\frac{2(3/4)^{N+1}B(N)}
{1-\tfrac34(1+62/(N+1))}<10^{-6}.
$$
This proves strict positive definiteness of the mixed-derivative matrices. Conjugating by $\operatorname{diag}((-1)^i)$ removes the signs, preserving positive definiteness.

Finally, functions $v_1,\ldots,v_r$ with strictly positive initial Wronskians have strictly positive collocation determinants at ordered distinct nodes. To see it, divide each row by the positive $v_1$ at that node, and subtract consecutive rows from bottom to top. Expand along the first column. The remaining determinant is the integral, over the successive node intervals, of a collocation determinant for $(v_j/v_1)'$, $2\le j\le r$. Its initial Wronskians of size $k$ equal the original ones of size $k+1$ divided by $v_1^{k+1}$, by the product rule and expansion along the constant column. Induction proves strict positivity since the integration points are strictly ordered in the interior.

Apply this argument first in $y$ to the functions $f^{(i)}(m+x+y)$, $0\le i<r$, at fixed $x$. Their initial Wronskians are the positive mixed-derivative determinants just obtained. The resulting collocation determinants, transposed, are precisely the initial Wronskians in $x$ for the functions $f(m+x+y_j)$. Apply the argument again in $x$ to conclude. When the two lists coincide, Sylvester's criterion gives the claimed strict quadratic-form bound.

### Reproduction

Run **python3 verify.py** under Python 3.8 or newer. The finite checks are not a formalization of the analytic steps. The first ten enclosures are printed only as a cross-check; the proof uses the one-sided integer tests, not the printed approximations.

## Appendix B. Standalone checkers

Save the first block as `verify.py` and the second as `diskproof.py`; run each with Python 3.

```python
"""Finite integer and rational checks for the threshold-shape bounds."""
from fractions import Fraction as Q
from math import comb, isqrt

N, K, d = 1024, 78, 32

def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def sqrt_up(x):
    scale = 10**7
    return Q(1+isqrt(x.numerator*scale**2//x.denominator), scale)


def rouche():
    bins, J, r = 128, 30, Q(2, 3)
    worst = 0
    for b in range(bins):
        s, t = Q(b, bins), Q(b+1, bins)
        bound = t*r
        prod = 1
        for j in range(4, J+1):
            l = j-3
            prod *= sqrt_up(1-4*l*s*s/(l+1)**2)
            factor = (Q(1, j-1) if j%2 else
                      Q(3*j-2, j*(j-1))*sqrt_up(1-8*(3*j-4)*s*s/(3*j-2)**2))
            bound += 2*t*prod*factor*r**(j-2)
        bound += 2*r**(J-1)/(1-r)
        worst = max(worst, bound)
    check(worst < Q(932197,10**6), 'Rouche bound')
    print('Rouche upper bound, millionths:', 1+int(worst*10**6), flush=True)


def coefficients(L):
    # A pair (v,e) encloses [(v-e)/S, (v+e)/S].
    S = 1 << (4*L+64)
    c = [(0, 0), (S//2, 0)]
    A, B, U, V = [[(0, 0)]*(L+4) for _ in range(4)]
    U[0] = V[0] = (S, 0)
    A[2] = U[2] = c[1]
    B[2] = V[2] = (-S//2, 0)

    def update(j, T, W):
        u, v = T[j]
        p, q = 0, 0
        for i in range(2,j-1):
            x,e = T[i]
            y,f = W[j-i]
            p += i*x*y
            q += i*(abs(x)*f+abs(y)*e+e*f)
        W[j] = (u+p//(j*S), v+q//(j*S)+2)

    for n in range(2,L+1):
        # Higher coefficients of g are provisionally zero.
        for j in range(n+1,n+4):
            a, b, e = 0, 0, 0
            for i in range(1,n):
                x,f = c[i]
                k = j-i
                term = x//k
                a += term
                b += -term if k%2 else term
                e += f//k+2
            A[j], B[j] = (a,e), (b,e)
            update(j, A, U)
            update(j, B, V)
        x = -2*(U[n+3][0]+V[n+3][0]-U[n+2][0])
        e = 2*(U[n+3][1]+V[n+3][1]+U[n+2][1])
        check(x>e, 'coefficient '+str(n))
        c.append((x,e))
        for T,sign in ((A,1),(U,1),(B,-1),(V,-1)):
            y,f = T[n+1]
            T[n+1] = (y+sign*x,f+e)
    print('Positive coefficients:', L, 'upper bound on final radius: 2^', c[-1][1].bit_length()-(4*L+64))
    print('First ten intervals, outward endpoints in 1e-12 units:',
          [((x-e)*10**12//S, -((e-x)*10**12//S)) for x,e in c[1:11]])


def tails():
    factor = 2*Q(3,4)**(N+1)
    def bound(order, first_sum):
        ratio = Q(3*(N+1+order), 4*(N+1))
        check(ratio<1, 'geometric ratio')
        upper = factor*first_sum/(1-ratio)
        check(upper<Q(1,10**6), 'geometric tail')
        return 1+int(upper*10**12)
    print('Derivative tail upper bound, trillionths:', bound(K,comb(N+K,K)))
    total = sum(comb(i,a)*comb(i,b)*comb(N+a+b,a)*comb(N+b,b)
                for i in range(d) for a in range(i+1) for b in range(i+1))
    print('Quadratic form tail upper bound, trillionths:', bound(2*d-2,total))


if __name__ == '__main__':
    rouche()
    tails()
    coefficients(N)
```

```python
"""Rigorous Rouché check in the slit half-plane. Python integer disks."""
from math import isqrt, factorial
from fractions import Fraction as Q

S = 10**15
def chk(bool_, desc='failed inequality'):
    if not bool_: raise ArithmeticError(desc)

class Disk:
    __slots__=('a','b','r','mu')
    def __init__(self,a,b=0,r=0):
        self.a,self.b,self.r=a,b,r
        self.mu=isqrt(a*a+b*b)
    def lo(self): return max(0,self.mu-self.r)
    def hi(self): return self.mu+1+self.r
    def mid(self): return Disk(self.a,self.b)
    def __neg__(self):return Disk(-self.a,-self.b,self.r)
    def __add__(x,y):return Disk(x.a+y.a,x.b+y.b,x.r+y.r)
    def __sub__(x,y):return Disk(x.a-y.a,x.b-y.b,x.r+y.r)
    def __mul__(x,y):
        rad=((x.mu+1)*y.r+x.r*y.hi())//S+3
        return Disk((x.a*y.a-x.b*y.b)//S,(x.a*y.b+x.b*y.a)//S,rad)
    def inv(x):
        if not x.lo(): raise ZeroDivisionError
        den=x.a*x.a+x.b*x.b
        return Disk(x.a*S*S//den,-x.b*S*S//den,
                    x.r*S*S//(x.mu*x.lo())+3)
    def __truediv__(x,y):return x*y.inv()
    def div(x,k):
        return Disk(x.a//k,x.b//k,x.r//k+3)
    def wide(x,r):return Disk(x.a,x.b,x.r+r)

one = Disk(S)
two = Disk(2*S)
log2 = Disk(693147180559945,0,1)

def exp(x):
    # Taylor in x/64, enclosing the discarded terms by 3/19!
    if x.r>=S or x.hi()>64*S: raise ZeroDivisionError
    v=x.mid().div(64)
    e=one
    for j in range(18,0,-1):
        e=one+(v*e).div(j)
    e=e.wide(1)
    for _ in range(6):e=e*e
    return e.wide(e.hi()*x.r//(S-x.r)+1)

def log_two_minus(w):
    # At w0 center: log(2-w0)=log(2)-sum((w0/2)^k/k).
    if w.mu+1>9*S//10 or w.hi()>=2*S: raise ZeroDivisionError
    v=w.mid().div(2)
    a=Disk(0)
    for j in range(48,0,-1):
        a=v*(one.div(j)+a)
    return (log2-a).wide(2 + w.r*S//(2*S-w.hi()))

A,B,C = (Disk(i*(S//100000)) for i in [103640,11055,5819])
D,E,F = (Disk(i*(S//100000)) for i in [69345,15500,8396])
def ratio(l):
    n1=A+l*(B+l*C)
    n=l*n1
    d1=D+l*(E+l*F)
    d=one+l*d1
    return n/d

def evaluate(l):
    w=exp(-l)
    m=log_two_minus(w)
    t=ratio(l)
    a=m/l
    e=exp(-t)
    f=exp(a*t-m)
    return w,m,t,a,e,f

def certify(l):
    try:
        w=exp(-l)
        z=one-w
        if 3*z.hi()<2*S or 9*z.lo()**2>10*S*(z.a+z.r):
            return 0
        w,m,t,a,e,f=evaluate(l)
        if t.hi()>19*S//10 or a.hi()>S: return -1
        # Absolute bound for the t-nonlinear terms on radius 1/10.
        rem = (e.hi()+f.hi()*a.hi()**2//(S*S)+1)//180+1
        dt = a*f-e
        slack = dt.lo()//10-rem
        if slack<=0:return -1
        # Enclose the residual at the center rational function.
        if (e+f-one-w).hi()<slack:return 1
        # Sharper: evaluate at the point and bound variation by derivatives.
        tc = (A+l*(B+B+l*(C+C+C))-t*(D+l*(E+E+l*(F+F+F))))/(one+l*(D+l*(E+l*F)))
        md=w/(two-w)
        dl=dt*tc+f*((md-a)*t/l-md)+w
        w0,m0,t0,a0,e0,f0=evaluate(l.mid())
        val=(e0+f0-one-w0).hi()+dl.hi()*l.r//S+1
        if val<slack:return 2
    except ZeroDivisionError: pass
    return -1

def compact():
    # Rectangles of initial width 0.4. The union covers [0.2,32] x [-pi,0].
    count=[0,0,0]
    depth=0
    def visit(a,b,h,k):
        nonlocal depth
        val=certify(Disk(a,b,isqrt(2*h*h)+1))
        if val>=0:
            count[val]+=1
            depth=max(depth,k)
            return
        if k>=12:raise ArithmeticError(('undecided',a,b,h))
        u=(h+1)//2
        for da in (-u,u):
            for db in (-u,u):
                visit(a+da,b+db,u,k+1)
    for i in range(80):
        for j in range(8):
            visit((2*i+2)*S//5,-(2*j+1)*S//5,S//5,0)
    print('Compact boxes by check:',count,'max depth:',depth)

def side():
    chk(3*S<factorial(19))
    chk(Q(9,20)**49/(1-Q(9,20))<Q(1,S))
    ln=2*sum(Q(1,(2*k+1)*3**(2*k+1)) for k in range(20))
    chk(Q(log2.a-1,S)<ln<ln+Q(3,3**41)<Q(log2.a+1,S))
    # Uniform half-plane part u>=32, q=1/L, |q|<=1/32.
    q=Disk(0,0,S//32)
    w=Disk(0,0,100)    # e^-32 < 10^-13
    chk(sum(Q(32**j,factorial(j)) for j in range(40))>10**13)
    m=log_two_minus(w)
    t=log2+(C-F*log2+q*(B-E*log2+q*(A-D*log2-q*log2)))/(F+q*(E+q*(D+q)))
    a=m*q
    e=exp(-t); f=exp(a*t-m)
    chk(t.hi()<19*S//10 and a.hi()<S)
    chk(180*(e+f-one-w).hi()+e.hi()+f.hi()<18*(a*f-e).lo(),'far half-plane')
    # Real-axis gluing point L=log(3); 1.09 < log 3 < 1.10.
    l=Disk(1095*S//1000,0,5*S//1000)
    chk(exp(l.mid()-Disk(5*S//1000)).hi()<3*S<exp(l.mid()+Disk(5*S//1000)).lo())
    t=ratio(l)
    chk(t.a-t.r>S//10 and t.a+t.r+S//10<l.lo(),'gluing')
    # Upper lip of m in [.97,.98] corresponds to 3.4<=u<=4 and v=pi.
    chk(exp(Disk(34*S//10)).hi()*3<97*S and exp(Disk(4*S)).lo()>49*S)
    for j in range(60):
        l=Disk((3405+10*j)*S//1000,-3141*S//1000,6*S//1000)
        g=one-ratio(l).wide(S//10)/l
        chk(g.b+g.r<-S//20,'jump')
    chk(Q(3,2)*Q(300**1024,factorial(1024))/(1-Q(300,1025))<Q(1,2))
    chk(exp(Disk(14*S)).lo()>13*8000*S,'contour dominance')
    print('Far half-plane, gluing, cut and density checks passed.')

if __name__=='__main__':
    side()
    compact()
```

---

## Appendix C. A stronger route: positivity of every Taylor coefficient

**Scope.** This is a separate computer-assisted argument for independent review. It uses the disk arithmetic of **diskproof.py** and the exterior root and coefficient checks from **verify.py**, but not the contour inversion in **ALL_ORDERS.md**. The principal extra claim is $c_n>0$ for every $n\ge1$ in the expansion
$$
G(s)=\sum_{n\ge1}c_n s^{-n},\qquad
(1-1/s)^{1-G(s)}+(1+1/s)^{-G(s)}-2+1/s=0.
$$
This immediately implies complete monotonicity on the entire real interval $s>1$, even after subtracting **any finite initial sum** of this series. It also implies the strictly positive Laplace density and total positivity results of the other argument. For a full replay run **python3 -I verify.py**, **python3 -I diskproof.py** and **python3 -I annulus.py** in the same folder. The middle command includes the checks of the common elementary constants.

### 1. Strategy

By the first two technical sections of Appendix A, the exterior branch $G$ is holomorphic on $|s|\ge3/2$, solves the equation above, is the unique zero of $H(1/s,g)$ in $|g|<1$, and $c_1,\ldots,c_{1024}$ are strictly positive. Here $H$ removes the factors $g/s^2$ from the equation.

We continue this branch across the annulus $19/20\le |s|\le3/2$, slit on its two real segments ending at $s=1$ and $s=-1$. We establish $|G|\le5$ and
$$
-\operatorname{Im}G(x+i0)-|\operatorname{Im}G(-x+i0)|>0
\qquad(0.95\le x<1),
\tag{1}
$$
with a lower bound of $1/50$ for $0.97\le x\le0.98$. This makes the right cut outweigh the worst possible contribution of the left cut for either parity of $n$.

Indeed, integrate $G(s)s^{n-1}/(2\pi i)$ counterclockwise on a large circle and shrink to $|s|=0.95$. By conjugation the upper lip contributes minus its imaginary part divided by $\pi$ after combination with the lower lip. The arcs around endpoints vanish since $G$ is bounded. With $I_n$ the inner-circle integral,
$$
c_n=I_n-\frac1\pi\int_{0.95}^{1}x^{n-1}
  \left(\operatorname{Im}G(x+i0)+(-1)^{n-1}\operatorname{Im}G(-x+i0)\right)dx .
$$
Thus $c_n>0.97^{n-1}/20000-5\cdot0.95^n>0$ for $n\ge1025$. The final comparison is checked by exact rationals at $n=1025$ and improves with increasing $n$.

### 2. Two charts for the annulus

Use a sign $\varepsilon\in\{+1,-1\}$ with $\operatorname{Re}(\varepsilon/s)\ge0$. Put
$$
z=\varepsilon/s,\qquad w=1-z,\qquad L=-\log w,\qquad M=\log(2-w).
$$
Use principal logarithms with the appropriate one-sided limits on cuts. In either chart $2/3\le|z|\le20/19$, $\operatorname{Re} z\ge0$, and $|w|^2\le1+(20/19)^2$, so $u=\operatorname{Re}L>-0.6$. Also $|\operatorname{Im}L|\le\pi$. By conjugation it is enough to check $-\pi\le\operatorname{Im}L\le0$. Both $|L|$ and $|M|$ exceed $1/2$ because $|e^{-L}-1|=|e^M-1|=|z|\ge2/3$ and $e^{1/2}<5/3$.

The original equation, using a local unknown $T$, becomes:

* **Right chart** $\varepsilon=1$: $G=1-T/L$, $a=M/L$,
$$
\Phi_+=e^{-T}+e^{aT-M}-1-w=0.
$$
* **Left chart** $\varepsilon=-1$: $G=1-T/M$, $a=L/M$,
$$
\Phi_-=e^T+e^{L-aT}-3+w=0.
$$

For $-0.6\le u\le14$, use the following rational centers $p=p_\pm(L)$:
$$
p_+=\frac{0.998265L+0.114209L^2+0.038795L^3}
{1+0.609251L+0.188075L^2+0.055969L^3},
$$
$$
p_-=\frac{1.003133L+0.518848L^2+0.100873L^3+0.019653L^4}
{1+1.026950L+0.429975L^2+0.094207L^3+0.017889L^4}.
$$
The respective radii are $R_+=1/20$, $R_-=1/25$. Denote the two exponential terms at the center by $E,J$, respectively. The disk certificate proves that denominators do not vanish, $|p|<1.9$, $|a|R\le1$, and
$$
|\Phi_\pm(L,p)|+
\frac{R^2}{2}\big(|E|(1+2R)+|J||a|^2(1+2|a|R)\big)
<R|\partial_T\Phi_\pm(L,p)|. \tag{2}
$$
The nonlinear Taylor terms are bounded by the second summand because $e^r\le1+2r$ for $0\le r\le1$. Rouché therefore selects one simple zero in each disk; these zeros are holomorphic locally and glue within each chart by uniqueness and continuity of the disks. In particular $|T|<2$ and $|G|\le5$.

### 3. Unbounded part of the charts

Suppose $u\ge14$, so $|w|=e^{-u}<10^{-6}$ and $|M-\log2|\le e^{-u}$. Write $b=\log2$, $c=\log3$.

**Right.** On $|T-b|\le0.1$, $|T|<0.8$. Thus $|(M/L)T-M+b|\le0.56/u+e^{-u}<0.561/u$ and
$$
|e^{(M/L)T-M}-1/2|+|w|<0.3/u,
$$
using $|e^\eta-1|\le|\eta|/(1-|\eta|)$ for $|\eta|<1$. On the boundary $|e^{-T}-1/2|\ge(0.1-0.1^2/(2(1-0.1)))/2>0.047$. This selects one simple zero by comparison with $e^{-T}-1/2$. At that zero $|e^{-(T-b)}-1|<0.6/u$, whence $|T-b|<1/u$ by the logarithm series and $|T-b|<0.1$.

**Left.** On $|T-c|\le0.05$, $G=1-T/M$ differs from $1-c/b$ by less than $0.073$, using $|M-b|<10^{-6}$. Thus $\operatorname{Re}G<-0.5$ and $|\operatorname{Im}G|<0.1$. It follows that
$$
|e^{LG}|+|w|\le e^{-u/2+\pi/10}+e^{-u}<2 e^{-u/2}<0.002.
$$
On the boundary $|e^T-3|\ge3(0.05-0.05^2/(2(1-0.05)))>0.14$. Comparison with $e^T-3$ selects one simple zero. At that zero the logarithm series gives $|T-c|< e^{-u/2}$.

For $u=14$ the certificate encloses the compact disks strictly inside these larger disks for all $|\operatorname{Im}L|\le\pi$, gluing the two constructions in each chart. All branches have $|G|\le5$.

### 4. Agreement of the two charts with the exterior germ

At $s=3/2$ in the right chart and $s=-3/2$ in the left chart, $L=\log3$. The respective disks for $G$ are checked to lie inside $|G|<1$ and exclude zero. Consequently each selected zero is the exterior root by uniqueness for $H$. Agreement extends along each connected outer semicircle: it is open by the simple-root property for the chart equation and closed by continuity. Along the two imaginary-axis segments the right and left charts then agree, starting at their shared exterior endpoints and continuing by the same argument. The charts there represent the same original equation with the same logarithms. Conjugation gives the other half of each chart, and at its uncut real points the selected zero is real by uniqueness. This gives the asserted single bounded branch throughout the slit annulus.

### 5. Comparison of boundary values

At the two cuts with $x>0$, set $u=\log(x/(1-x))$. The upper lip for $s=x$ uses $L=u-i\pi$ in the right chart. At $s=-x$ the upper lip uses $u+i\pi$ in the left chart; since only the absolute imaginary part is needed there, we may use the conjugate $u-i\pi$ in both charts.

For $\log19\le u\le14$, the disk certificate verifies (1) directly, including the stronger $1/50$ lower bound on $3.4\le u\le4$, a range containing the indicated $x$ interval. For $u\ge14$, use the estimates from Section 3. In the right chart
$$
-\operatorname{Im}G(x+i0)
=\operatorname{Im}(T/L)
\ge \frac{b\pi-\sqrt{1+\pi^2/u^2}}{u^2+\pi^2}
>\frac{1}{u^2+10}.
$$
In the left chart $M$ is real and greater than $b$, so
$$
|\operatorname{Im}G(-x+i0)|<1.5e^{-u/2}<\frac1{u^2+10}.
$$
The last comparison holds at $u=14$ and the function $(u^2+10)e^{-u/2}$ decreases thereafter. This proves (1).

### 6. Reproducing and auditing the finite certificate

The integer disks are described in Section 6 of the main note. The variant here uses 170 terms for $\log(2-w)$ at centers $0.9<|w_0|\le1.6$, with the discarded tail bounded by $0.8^{171}/0.2<10^{-15}$. The checker validates this rational inequality, the enclosure of $\log3=2\operatorname{atanh}(1/2)$ and $3.141<\pi<3.142$ by Machin's identity.

Each chart starts with 37 by 8 squares of side $0.4$ covering $[-0.6,14]\times[-\pi,0]$, with outward disk enclosures. An entire square is discarded only if inconsistent with $2/3\le|z|\le20/19$ or $\operatorname{Re}z\ge0$. All others must pass (2), after subdivision if necessary. To avoid interval dependency the residual can be enclosed by its point value plus the disk radius times a bound on the derivative. With $d=\partial_T\Phi(L,p)$, $M'=w/(2-w)$ the derivatives in the two charts are
$$
d p'+J((M'-a)p/L-M')+w,\qquad
d p'+J(1-(1-aM')p/M)-w.
$$
Observed counts (discarded, direct, derivative): right $(420,0,3719)$, left $(664,4715,18113)$, maximum depth 6; failure at depth 14 raises an error.

The cut comparison starts with $u\in[2.94,14]$, bisecting until certified, with $\pi$ enclosed by $3.1415\pm0.0005$. In each chart three Newton steps at the center give a **trial center only**. The checker verifies inclusion of the entire disk of radius $0.002$ inside the earlier root disk and verifies (2) again about this constant trial center with $p'=0$. The resulting enclosures of the imaginary parts certify (1) and the stronger bound wherever the interval meets $[3.4,4]$. There were 191 accepted intervals.

### 7. Consequence for truncation and derivatives

The series in $1/s$ converges for $s>1$ by the holomorphic continuation on $|s|>1$. The sum is the strictly positive solution by the equation and uniqueness. For each fixed $j\ge0$ the residual after deleting $n=1,\ldots,j$ is a convergent positive sum of powers $s^{-n}$. Termwise differentiation on compact subsets of $s>1$ proves strict alternating derivatives of every order. Equivalently, apply Tonelli to the positive series of Laplace densities $\sum_{n>j} c_n t^{n-1}/(n-1)!$. This provides the positive measure for all the determinant and difference conclusions without shifting a Bromwich contour.

### 8. Probability interpretation and parity-aware bounds

The right real limit is $G(1^+)=1$ by the boundedness of $T$ and $L\to+\infty$. By monotone convergence $\sum_{n\ge1}c_n=1$. Thus the coefficients are a probability law: let $\Pr(K=n)=c_n$, and, independently, take independent uniform variables $U_j$ on $(0,1)$. For $X=\prod_{j=1}^K U_j$,
$$
\mathbb E[X^q]=\sum_{n\ge1}c_n(q+1)^{-n}=G(q+1)\quad(q>0),
\qquad \gamma_i=\mathbb E[X^{i+1}].
$$
The event $K=1$ has probability $1/2$ and contributes the exact uniform component.

In the left chart as $s\to-1$ from $s<-1$, $T\to\log3$ and $M\to\log2$ by Section 3, giving $G(-1^-)=1-\log_2 3$. Since the coefficients sum to one, dominated convergence gives $\Pr(K\text{ odd})=(\log_2 3)/2$ and $\Pr(K\text{ even})=1-(\log_2 3)/2$. For $0<z<1$, after truncation at index $j$, let $r_e,r_o$ be the remaining even and odd masses, and $e,o$ the first even and odd indices greater than $j$. Then
$$
0<G(1/z)-\sum_{n=1}^{j}c_nz^n<r_e z^e+r_o z^o.
$$


Save the block below as `annulus.py`.

```python
"""Annulus certificate; imports the integer disk primitives from diskproof."""
# Import the companion checker explicitly even under python -I.
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from diskproof import Disk, exp, log2, chk, S, Q, one, two, isqrt

three=Disk(3*S)
log3=Disk(1098612288668110,0,1)
rp=[998265,114209,38795]
rq=[609251,188075,55969]
lp=[1003133,518848,100873,19653]
lq=[1026950,429975,94207,17889]
params=[([Disk(i*(S//10**6)) for i in p],[Disk(i*(S//10**6)) for i in q])
        for p,q in ((rp,rq),(lp,lq))]
def poly(x,p):
    y=Disk(0);dy=Disk(0)
    for i in reversed(p):
        dy=dy*x+y
        y=y*x+i
    return y,dy

def ratio(l,left):
    p,q=params[left]
    n,dn=poly(l,[Disk(0)]+p)
    d,dd=poly(l,[one]+q)
    c=n/d
    return c,(dn-c*dd)/d

def logm(w):
    if w.mu+1>8*S//5 or w.hi()>=2*S: raise ZeroDivisionError
    v=w.mid().div(2)
    a=Disk(0)
    limit=48 if w.mu+1<=9*S//10 else 170
    for j in range(limit,0,-1):
        a=v*(one.div(j)+a)
    return (log2-a).wide(2 + w.r*S//(2*S-w.hi()))

def vals(l,left,center=None):
    w=exp(-l);m=logm(w)
    p,pd=ratio(l,left)
    if center is not None:p=center;pd=Disk(0)
    md=w/(two-w)
    if left:
        a=l/m
        e=exp(p);f=exp(l-a*p)
        d=e-a*f
        R=e+f-three+w
        der=d*pd+f*(one-(one-a*md)*p/m)-w
    else:
        a=m/l
        e=exp(-p);f=exp(a*p-m)
        d=a*f-e
        R=e+f-one-w
        der=d*pd+f*((md-a)*p/l-md)+w
    return p,d,R,der,a,e,f,m

def rouche(l,left,R,center=None):
    p,d,r,dl,a,e,f,m=vals(l,left,center)
    if p.hi()>=19*S//10 or a.hi()*R>S*S:return -1
    # exp(q)<=1+2q for 0<=q<=1
    nonlinear= (e.hi()*R**2*(S+2*R)*S**3+
                f.hi()*R**2*a.hi()**2*(S**2+2*a.hi()*R))//(2*S**6)+2
    slack=d.lo()*R//S-nonlinear
    if slack<=0:return -1
    if r.hi()<slack:return 1
    r0=vals(l.mid(),left,center)[2]
    return 2 if r0.hi()+dl.hi()*l.r//S+1<slack else -1

RAD=[S//20,S//25]
def check_box(l,left):
    try:
        w=exp(-l); z=one-w
        if 3*z.hi()<2*S or 19*z.lo()>20*S or z.a+z.r<0:return 0
        return rouche(l,left,RAD[left])
    except ZeroDivisionError:return -1

def compact(left):
    count=[0,0,0]
    depth=0
    def visit(a,b,h,k):
        nonlocal depth
        val=check_box(Disk(a,b,isqrt(2*h*h)+1),left)
        if val>=0:
            count[val]+=1
            depth=max(depth,k)
            return
        if k>=14:raise ArithmeticError(('undecided',left,a,b,h))
        u=(h+1)//2
        for da in (-u,u):
            for db in (-u,u):
                visit(a+da,b+db,u,k+1)
    for i in range(37):
        for j in range(8):
            visit((2*i-2)*S//5,-(2*j+1)*S//5,S//5,0)
    print('Annulus boxes',left,count,'maximum depth',depth)

def side():
    # Bound pi via Machin's identity with alternating series remainders.
    def atan(k,n):
        return sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(n))
    chk(Q(3141,1000)<16*atan(5,6)-4*atan(239,5))
    chk(16*atan(5,5)-4*atan(239,6)<Q(3142,1000))
    chk(5*Q(95,100)**1025<Q(97,100)**1024/20000)
    chk(exp(Disk(S//2)).hi()*3<5*S)
    chk(exp(Disk(32*S//100)).hi()*5<7*S)
    chk(Q(4,5)**171/(1-Q(4,5))<Q(1,S))
    ln=2*sum(Q(1,(2*k+1)*2**(2*k+1)) for k in range(32))
    chk(Q(log3.a-1,S)<ln<ln+Q(3,2**65)<Q(log3.a+1,S))
    z=Disk(14*S)
    chk(exp(z).lo()>10**6*S)
    chk(exp(Disk(7*S)).lo()>1000*S)
    for left in [False,True]:
        t=ratio(log3,left)[0].wide(RAD[left])
        if not left:den=log3
        else:den=logm(exp(-log3))
        g=one-t/den
        chk(g.hi()<S and g.lo()>0,'exterior branch')
        for k in range(320):
            l=Disk(14*S,-(2*k+1)*S//200,S//200)
            tar=log3 if left else log2
            rad=S//20 if left else S//10
            chk((ratio(l,left)[0]-tar).hi()+RAD[left]<rad,('joining',left,k))
    print('Analytic junctions passed.')

def jump():
    # 2.94 <= log(19), log(97/3)>=3.4, log(49)<=4.
    chk(exp(Disk(294*S//100)).hi()<19*S)
    chk(exp(Disk(34*S//10)).hi()*3<97*S and exp(Disk(4*S)).lo()>49*S)
    count=0
    def visit(uc,h,depth):
        nonlocal count
        L=Disk(uc,-31415*S//10000,isqrt(h*h+(S//2000)**2)+1)
        try:
            g=[]
            for left in [False,True]:
                c=ratio(L.mid(),left)[0].mid()
                for j in range(3):
                    p,d,r,*_=vals(L.mid(),left,c)
                    c=(p-r/d).mid()
                R=S//500
                if (ratio(L,left)[0]-c).hi()+R>=RAD[left]:break
                if rouche(L,left,R,c)<=0:break
                den=logm(exp(-L)) if left else L
                g.append(one-c.wide(R)/den)
            else:
                J=-g[0].b-g[0].r-abs(g[1].b)-g[1].r
                if J>(S//50 if uc+h>=34*S//10 and uc-h<=4*S else 0):
                    count+=1
                    return
        except ZeroDivisionError:pass
        if depth>=16:raise ArithmeticError(('jump undecided',uc,h))
        u=(h+1)//2
        visit(uc-u,u,depth+1)
        visit(uc+u,u,depth+1)
    visit(847*S//100,553*S//100,0)
    print('Jump boxes',count)

if __name__=='__main__':
    side()
    compact(False)
    compact(True)
    jump()

```

---

## Appendix D. Endpoint law and high differences of the canonical mode thresholds

**Analytic addendum for independent review.** Sections 1–4 use only the
continuation, positive Laplace density and contour identity in
the main note. It needs no positivity conjecture for the
individual Taylor coefficients beyond the finite certificate there. All
logarithms are natural. The conclusions concern the specified mathematical
threshold equation.

### Results

Write $c=\log 2$ and let $G(m)$ denote the unique positive solution of
$\psi_g(m-1)=\psi_g(m)$ for $m>1$, with the convention $G(1)=1$ by
continuous extension. Let $\Delta_b f(m)=f(m+b)-f(m)$, where $b>0$.
Then the density of the Laplace representation satisfies
$$
 h(t)\sim\frac{c\,e^t}{t(\log t)^2}\qquad(t\to\infty).
$$
For each **fixed** $m>1$ and $b>0$, set $a=(m-1)/b$. As the integer $k$
tends to infinity,
$$
\begin{aligned}
 (-1)^k\Delta_b^k G(m)
 &\sim\frac{c\,\Gamma(a)}{k^a\log k\,(\log\log k)^2},\\
 (-1)^k G^{(k)}(m)
 &\sim\frac{c\,\Gamma(k)}{(m-1)^k(\log k)^2}.
\end{aligned}
$$
In particular for the canonical sequence $\gamma_i=G(i+2)$ and fixed
nonnegative integer $i$,
$$
(-1)^k\Delta^k\gamma_i\sim
\frac{(\log 2)\,i!}{k^{i+1}\log k\,(\log\log k)^2}.
$$
At the extended endpoint the different law is
$(-1)^k\Delta_b^kG(1)\sim c/\log\log k$. No finite derivative at $m=1$
is asserted. All equivalent formulas for differences and derivatives here
are unchanged on replacing $G(m)$ by $G(m)-1/(2m)$.

### 1. Boundary expansion

Use the notation of the continuation proof:
$w=1-1/s$, $L=-\log w$, $M=\log(2-w)$,
$T=(1-G(s))L$, and $\zeta=1/L$. The equation is
$$
 e^{-T}+\exp((\zeta T-1)M)-1-w=0.
$$
As $s$ tends to $1$ either along the positive real axis from the right
or on the upper lip from the left, $w,\zeta\to 0$ and $|T|\le2$.
Every accumulation point solves $e^{-T}=1/2$, with only $T=c$ allowed
in the closed radius-two disk. Hence $T\to c$ and $G(s)\to1$. At this
point the partial derivatives of the left side in $T,\zeta$ are
$-1/2,c^2/2$. Holomorphic implicit inversion, treating $w,\zeta$ as
independent small variables, gives
$$
 T=c+c^2\zeta+O(|\zeta|^2+|w|).
$$
On the upper lip $s=x+i0$, $x<1$, put $u=\log(x/(1-x))$. Here
$L=u-i\pi$, $w=-e^{-u}$, $\operatorname{Im}\zeta=\pi/(u^2+\pi^2)$
and $\operatorname{Im}\zeta^2=O(u^{-3})$. Using $G=1-\zeta T$ gives
$$
 \rho(x):=-\operatorname{Im}G(x+i0)/\pi
 =\frac{c}{u^2+\pi^2}+O(u^{-3})
 \sim \frac{c}{\log^2(1/(1-x))}\quad(x\uparrow 1).
$$
In particular the leading constant is fixed by the branch at $1$.

### 2. Density and domain

With $\sigma=9/10$, the contour identity and vertical bound give
$$
 h(t)=\frac12+O(e^{\sigma t})+\int_\sigma^1 e^{xt}\rho(x)\,dx .
$$
The lip density is bounded. Substitute $y=t(1-x)$ in the integral and
multiply by $t e^{-t}(\log t)^2$. For fixed $y>0$ its new integrand tends
to $c e^{-y}$. For $0<y\le\sqrt t$ we have $\log(t/y)\ge\frac12\log t$,
so the expansion above gives a bound $C e^{-y}$ for all sufficiently large
$t$. The remaining integral is $O((\log t)^2e^{-\sqrt t})$ by boundedness.
Dominated convergence proves the claimed density asymptotic.

Thus $g(t):=e^{-t}h(t)$ is bounded, continuous, positive and integrable,
with $g(t)\sim c/(t\log^2 t)$. The Laplace integral for $G$ is holomorphic
on $\operatorname{Re}m>1$ and agrees with the continued function there
by the identity theorem. Its real value is the required positive root:
strict convexity in the real exponent, negative initial slope and the
positive value at exponent one hold for every $m>1$ by the same calculation
as in Appendix A. Equivalently, the continued integral is
positive and solves the original equation. Monotone convergence as
$m\downarrow1$ gives $\int_0^\infty g(t)\,dt=1$. The density estimate
also implies divergence for every real $m<1$, and
$\int_0^\infty t\,g(t)\,dt=\infty$.

### 3. Forward differences

Taking signed differences inside the integral gives
$$
 (-1)^k\Delta_b^kG(m)
 =\int_0^\infty e^{-(m-1)t}(1-e^{-bt})^k g(t)\,dt.
$$
For $m>1$ put $v=k e^{-bt}$, $\tau=\log(k/v)/b$. This becomes
$$
 \frac{k^{-a}}{b}\int_0^k v^{a-1}(1-v/k)^k g(\tau)\,dv .
$$
For fixed $v>0$ the product $g(\tau)\log k\,(\log\log k)^2$ tends to
$bc$. On $0<v\le\sqrt{k}$ the product is uniformly bounded because
$\tau\ge\log k/(2b)$; use $v^{a-1}e^{-v}$ as an integrable majorant
after a constant factor. The remainder on $\sqrt k<v<k$ tends to zero
even after normalization, by boundedness of $g$ and the exponential
tail. This proves the first formula.

For $m=1$, the tail integral of $g$ from $T$ to infinity is asymptotic
to $c/\log T$ by direct comparison. The contribution for
$t<(\log k)/(2b)$ is bounded by $e^{-\sqrt k}\int g$. On
$t\ge2(\log k)/b$ the multiplier $(1-e^{-bt})^k$ is at least
$(1-k^{-2})^k\to1$. The two tail integrals at these cutoffs are both
asymptotic to $c/\log\log k$, proving the endpoint formula by squeezing.

### 4. Derivatives

Put $\lambda=m-1>0$. If $Y$ has the gamma density
$\lambda^k t^{k-1}e^{-\lambda t}/\Gamma(k)$ for $t>0$, then
$$
 (-1)^kG^{(k)}(m)=\frac{\Gamma(k)}{\lambda^k}\,\mathbb E[Yg(Y)].
$$
On $k/(2\lambda)\le Y\le 2k/\lambda$, the expression $Yg(Y)$ is
uniformly $(1+o(1))c/(\log k)^2$. Outside this interval the probability
is at most $4/k$ by the mean and variance of $Y$ and Chebyshev's
inequality, while $t g(t)$ is bounded. This proves the second formula.

For the residual $G(m)-1/(2m)$, replace $g(t)$ by
$g(t)-e^{-t}/2$, still nonnegative and with exactly the same asymptotic
tail. None of the preceding estimates for differences or derivatives
change.


### 5. Optional extension: the coefficients themselves

This section additionally uses the **two-cut** identity and estimates from
Appendix C. It is not needed for Sections 1–4.
Let $\gamma_{\rm E}$ be Euler's constant. The same boundary singularity
controls the coefficient sequence and the transform density, including
their first relative correction:
$$
\begin{aligned}
c_n&=\frac{c}{n(\log n)^2}
\left(1+\frac{2(c-\gamma_{\rm E})}{\log n}
       +O((\log n)^{-2})\right),\\
e^{-t}h(t)&=\frac{c}{t(\log t)^2}
\left(1+\frac{2(c-\gamma_{\rm E})}{\log t}
       +O((\log t)^{-2})\right).
\end{aligned}
$$

To see this, the implicit function in Section 1 has real coefficients at
$(\zeta,w)=(0,0)$. Thus for some real $d$,
$T=c+c^2\zeta+d\zeta^2+O(|\zeta|^3+|w|)$. Because
$\operatorname{Im}\zeta^3=O(u^{-4})$ and
$\operatorname{Im}\zeta^2=2\pi/u^3+O(u^{-5})$,
$$
\rho(x)=c/u^2+2c^2/u^3+O(u^{-4}),\qquad u=\log(x/(1-x)).
$$
The left-cut estimate in COEFFICIENTS.md is
$|\operatorname{Im}G(-x+i0)|=O(e^{-u/2})=O((1-x)^{1/2})$ near $1$.
It follows by boundedness on the remaining compact segment and
$x^{n-1}\le e^{-(n-1)(1-x)}$ that its entire contribution is
$O(n^{-3/2})$, for either parity. The inner circle costs $O(0.95^n)$.

In the right-cut integral for $c_n$ now use $y=-n\log x$. The integral is
$$
 \frac1n\int_0^{-n\log(0.95)} e^{-y}\rho(e^{-y/n})\,dy.
$$
For $e^{-t}h(t)$, the right-cut integral in Section 2 already has the
same form with $1/t$ outside and argument $1-y/t$ in place of
$e^{-y/n}$. In either formula let $R=n$ or $t$, and $L_0=\log R$.
On $R^{-1/2}\le y\le R^{1/2}$ the corresponding $u$ equals
$L_0-\log y+O(y/R)$. Uniform Taylor bounds on this interval give
$$
 \rho=\frac{c}{L_0^2}
       +\frac{2c\log y+2c^2}{L_0^3}
       +O\!\left(\frac{1+(\log y)^2}{L_0^4}\right).
$$
Indeed $|\log y|\le L_0/2$ and $y/R\le R^{-1/2}$. The portions removed
at both ends are negligible to this precision by boundedness of $\rho$;
the same is true of the displayed comparison terms by integrability of
$e^{-y}(1+|\log y|^2)$ and the explicit cutoffs. Finally
$\int_0^\infty e^{-y}\log y\,dy=\Gamma'(1)=-\gamma_{\rm E}$, giving both
formulas. In particular these estimates do not require inferring the sign
of any finite coefficient from an asymptotic approximation.



# Uniform adjacent NK with K = 1

The probability growth constant starts with
$0.57166775290498935357542446374754235497647782803702\ldots$.
The first line of `python -I run.py` gives two consecutive decimal endpoints of width $10^{-474500}$. This narrows the uniform two-site interval in [#866](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/866) by a factor of $10^{474101}$. The last line and `claim.json` retain its width $10^{-399}$. The verifier proves that no endpoint allowed by the 400-character rule can separate the new bounds from either end of that old cell. The repository comparator checks only the last line.

There is also an exact result. **Every nonzero eigenvalue of this uniform two-site operator is transcendental**, including the peak probability growth constant. The proof below uses the constant term of the exponential equation in [#620](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/620). The program checks the equation symbolically, then uses its value as a pointwise residual. No assumption about conditioning or simplicity of a determinant zero is needed.

## Model and boundary conditions

Change the independent uniform table values to $[-1,1]$ by a common increasing affine map. Condition on the entries for a fixed genotype on a ring with $N\ge2$. Each single flip replaces two entries with fresh ones. Distinct flips use different addresses even in a shared table, so those comparisons are conditionally independent. Ties have probability zero. The sum CDF and transfer with probability measure $d\mu(y)=dy/2$ are

$$
K(x,y)=\tfrac12+\tfrac{x+y}{2}-\tfrac{(x+y)|x+y|}{8},
\qquad (Tg)(x)=\int_{-1}^1 K(x,y)g(y)\,d\mu(y).
$$

The fixed-genotype peak probability $p_N$ is the cyclic integral of $\prod_i K(x_i,x_{i+1})$. The expected number is $2^N p_N$. The operator is compact self-adjoint. Pairing the Hilbert-Schmidt kernels of $T$ and $T^{N-1}$ gives $p_N=\sum_i\lambda_i^N$. Also $\sum_i\lambda_i^2=1/3$ since a continuous sum evaluated in its own CDF is uniform. We prove the largest eigenvalue exceeds $1/2$, so it is simple and all other eigenvalues have strictly smaller modulus. By square summability, $p_N^{1/N}$ tends to that eigenvalue $\lambda$. The expected count has base $2\lambda$.

For $t\ne0$ put $L=1/(4t^3)$. Differentiation gives $(Tg)'''(x)=-g(-x)/4$. An eigenfunction with eigenvalue $L$ is continuous by its equation and then smooth by this identity. Consider all solutions of

$$
g'''(x)=-t^3 g(-x).
$$

Write $g_k(x)=g^{(k)}(x)/t^k$ and $m_k=(g_k(-1)+g_k(1))/2$. Use three linear forms

$$
A=m_2,\qquad B=m_1-tg_2(-1),\qquad
R=m_0-tg_1(-1)-t^2g_2(-1).
$$

For any such solution $q=g-Tg/L$ is quadratic or lower. At the endpoints $(Tg)''(1)=-(Tg)''(-1)$ and $(Tg)'(-1)+(Tg)'(1)=2(Tg)''(-1)$ by the kernel formula. Thus $A=B=0$ makes $q''=q'=0$. Integration by parts gives

$$
(Tg)(-1)/L=-\tfrac14\int_{-1}^1(1-y)^2 g'''(y)\,dy
=g''(-1)+g'(-1)-\tfrac12(g(1)-g(-1)).
$$

Hence $q(-1)=R$. All three forms vanish for an eigenfunction, and conversely their vanishing suffices. With just the first two zero we have the useful exact identity $Tg=L(g-R)$.

## Determinant and transcendence

Let $M$ map $(g_0(0),g_1(0),g_2(0))$ to $(A,B,R)$. The initial triple determines the solution. Indeed $g^{(6)}=-t^6 g$ and the next three initial derivatives follow by reflection. To exhibit a basis put $r=(\sqrt3+i)/2$, $X=\exp(\sqrt3 t/2)$ and $Y=\exp(it/2)$. For $w=i,r,r-i$ take

$$
g(x)=\exp(wtx)-w^3\exp(-wtx).
$$

Each solves the reflection equation since $w^6=-1$. Their initial matrix $U$ has determinant $-6\sqrt3(1-i)$, so they span. Put $c=\cos t$, $s=\sin t$, $h=\cosh(\sqrt3 t)$ and $j=\sqrt3\sinh(\sqrt3 t)$. Then

$$
\begin{aligned}
F(t)={}&3+(3-2t^2)(c^2-s^2)-8t(1+t)sc\\
&+(6+2t^2)hc+4t(1-t)jc-4t(1+t)hs-2t^2js,\\
\det M={}&-F(t)/12.
\end{aligned}
$$

The routine `symbolic` expands this identity in the Laurent variables $X,Y$ with integer coefficients in $t,r$, reducing by $r^4=r^2-1$. The positive endpoint exponentials in column order are $Y^2,XY,X/Y$. The columns in `boundary` are the doubled forms, giving $2MU$. It checks $6\det(2MU)+4F\det U=0$ and computes the coefficient of $X^0Y^0$ in $4F$ as 12.

Suppose a nonzero eigenvalue were algebraic. Then a cube root $t$ of its reciprocal divided by four (that is, $t^3=1/(4L)$) would be nonzero algebraic. The distinct pairs $(a,b)$ in $X^aY^b$ give distinct algebraic exponents $(a\sqrt3+bi)t/2$. By the Lindemann-Weierstrass theorem their exponentials are linearly independent over the algebraic numbers. The nonzero constant coefficient therefore forbids $F(t)=0$, contradicting the eigen-equation. This applies to negative eigenvalues too.

## Turning one residual into a positive test

Take the exact decimal $t$ in `DIGITS` with the point placed at the left. The first two rows of $M$ are denoted $A_j,B_j$, indexed from zero. For column $j$, the normalized derivative of order $k$ at $x$ has series

$$
\sum_{n\ge0,\ d=j+3n\ge k}
(-1)^{\lfloor n/2\rfloor+(j+1)(n\bmod2)}
\frac{(tx)^{d-k}}{(d-k)!}.
$$

The signs follow by differentiating the reflected equation at zero. In `positive_trial` use $d<18$ and the first twelve digits $z$ of $t$. Each derivative through order two at either endpoint changes by less than $3\cdot10^{-12}$ from the argument shift (bound its derivative by $e$). The omitted series at $z$ is at most $1/(16!(1-1/17))<10^{-13}$. Since $0.75<t<0.76$, each matrix entry in these rows has error below $10^{-10}$, including the factor $t$ in $B$. The computed entries have modulus below one. Every two-column minor thus has error below $10^{-8}$ by expansion.

Write $D_{ij}=A_i B_j-A_j B_i$. The checks give $D_{12}<-1$, $|D_{20}|<0.88$ and $|D_{01}|<0.25$ after allowing for these errors. The solution with initial triple $(1,D_{20}/D_{12},D_{01}/D_{12})$ has $A=B=0$ and $R=\det M/D_{12}$. The same series bounds it from below throughout the domain, with $v=0.76$,

$$
g(x)\ge 1-0.88v-0.25v^2/2-v^3/(6(1-v/4))>1/10.
$$

Consequently $|Tg/g-L|\le 10L|F(t)|/12<|F(t)|$. Integrating the lower comparison against $g$ gives the Rayleigh lower bound. For the upper bound, an eigenfunction for the positive top eigenvalue is continuous. At a maximum of its modulus divided by $g$, kernel nonnegativity gives the upper comparison. Thus $|\lambda-L|\le |F(t)|$. The lower comparison exceeds $1/2$ by the bound on $t$ and the residual below.

## Rigorous evaluation by blocks of digits

Write $P=474524$. The search proposal was obtained outside the verifier by Newton iteration on $F$ starting near $0.759041354372835655434048732$, doubling precision with MPFR via gmpy2 and retaining a decimal prefix. Neither that arithmetic nor a correct prefix is assumed. Only the displayed rational $t$ enters the proof. The verifier uses standard-library integers, fractions and decimal arithmetic with explicit rounding bounds.

Split the digits of $t$ after 6, 12, 24, and so on up to $P$. A block from offset $a$ to $b$ represents its integer times $10^{-b}$, denoted $x$, with $0\le x<10^{-a}$. These numbers sum exactly to $t$. For $k=-1,3$ the two polynomials calculated by `series`, after removing their common factor $(2n-1)!$, are

$$
\sum_{l=0}^{n-1}\frac{(kx^2)^l}{(2l)!},\qquad
x\sum_{l=0}^{n-1}\frac{(kx^2)^l}{(2l+1)!}.
$$

In `block(a,b)` the indices instead refer to terms. The power starts at zero at the left edge, and term $l$ has multiplier $(2b-1)!/(2l+1)!$ times $(2l+1,1)$. The third return is the product of $(2l)(2l+1)$ in the block, with factor one at zero. The right product therefore scales the left polynomials to the common factorial. This proves the merging rule.

For the trigonometric pair the limiting values are $(\cos x,\sin x)$. For the hyperbolic pair they are $(\cosh(\sqrt3 x),\sinh(\sqrt3 x)/\sqrt3)$. The addition formulas in `evaluate` combine these blocks with a shared product of factorials $f$, storing the second hyperbolic component multiplied by three. Only one reciprocal is needed.

The loop chooses an integer $k$ (a separate index) with $n\ge3\cdot10^k$ and $2n(a+k)\ge P+40$. Since $(2n)!\ge(2n/e)^{2n}$ by integration of $\log$, we have

$$
\frac{(2\cdot10^{-a})^{2n}}{(2n)!}
\le (3\cdot10^{-a}/n)^{2n}\le10^{-P-40}.
$$

For both pairs measure size by $|u|+\sqrt{|k|}|v|$ in the series convention (second component before the factor three, $k=-1$ or $3$). This is submultiplicative under the addition formulas. Each block, including the sum of absolute Taylor terms, has size at most $e^{2x}$. Its tail has size at most $e^{2x}10^{-P-40}$ by the exponential series. Telescoping over fewer than 32 blocks and using $e^{2t}<8$ gives error below $10^{-P-36}$ in each final component, including the rescaling for $j$.

### Arithmetic error

The context uses $P+80$ significant digits with rounding toward zero. Float operations, subnormals and clamping are trapped, as are overflow and invalid operations. The inputs and block shifts are exact. Every basic arithmetic result therefore equals the exact operation on its operands times a factor in $[1-u,1]$, $u=10^{1-(P+80)}$. This relative statement concerns each operation before propagating earlier errors. We bound absolute error through cancellation as follows.

* Expand a computed numerator as a sum of signed monomials, keeping each rounding factor attached. A power of index $l$ uses at most $3l$ factors after expanding repeated squares ($kx^2$ costs two). A factorial product for a block of length $m$ uses at most $m-1$. A monomial in either block polynomial uses at most $6m$ by induction. The left branch appends at most the right length plus two, the right branch at most three times the left length plus two. This includes rounding the sum even when signs differ.
* Each combined monomial takes one component per block, with at most four more factors per block for the final $x$, addition formulas and scaling. The denominator has at most the sum of the term counts in factors. Allowing for reciprocal and final multiplication, each normalized monomial differs from its exact value by a multiplier between $(1-u)^{10^8}$ and $(1-u)^{-10^8}$, since the sum of counts is checked below $10^6$. The deviation is below $3\cdot10^8u$ by Bernoulli's inequality. The absolute monomial sums after exact normalization are below 16 by the same $e^{2t}$ bound. With the tails included each component error is below $10^{-P-35}$.
* In the final expression for $F$ all four components have modulus below 16, $|t|<1$, and each term uses at most two components. Replacing both component factors costs at most $33\cdot10^{-P-35}$ per product. The sum of absolute scalar coefficients after expanding in $t$ is below 100. With fewer than 100 further rounding factors per monomial and absolute sum below $100\cdot16^2$, the total error in $F$ is below $10^{-P}$.

The stored residual is below $10^{3-P}$ in modulus. The computed center $1/(4t^3)$ differs from $L$ by less than $10u$ by the same product bound. The margin $10^{6-P}$ covers both errors and the rounding of the two comparisons (below $u$ each). Scaling the integral endpoints by powers of ten is exact. The strict checks show that one decimal cell of the stated width contains the entire enclosure.

## Why the JSON interval stays the same

The [claim parser](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/tools/biology_claim.py) accepts a decimal or a fraction of at most 400 characters. Inside this cell, a decimal finer than 399 places needs at least 400 significant digits plus punctuation, even allowing an exponent. A fraction $p/q$ here has $p>q/2$. If $q\ge2\cdot10^{199}$ then both integers take at least 200 digits, plus the slash.

For the other fractions, `format_limit` searches by continued fractions and checks two rationals $a/b,c/d$ strictly straddling the entire JSON cell, with positive denominators, $bc-ad=1$ and $b+d>2\cdot10^{199}$. Any fraction strictly between them has $q=b(cq-dp)+d(bp-aq)\ge b+d$. Thus neither endpoint can move inward. The first line is the precision improvement for human review. Truncating its endpoints to 399 places gives the same prefix, and the lower endpoint goes strictly beyond that prefix.

## Scope and credit

The [problem](https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant/agent.txt) lists three adjacent targets. The best full widths found in the open submissions were $10^{-399}$ for uniform $K=1$ and $10^{-16384}$ for Gaussian $K=1$ in [#866, mrcoven94-4](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/866), and $27\cdot10^{-418}$ for uniform $K=2$ in [#842, mrcoven94-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/842). Only uniform $K=1$ is treated here. The additional cases of uniform $K=3,4$, Gaussian $K=2$ and random neighborhoods do not appear as targets or as enclosures in the 20 open submissions reviewed.

The scalar equation comes from skippyssk in #620. The boundary argument also builds on Zjjj10's six-dimensional determinant in #178. The centered kernel, endpoint format and continued-fraction check adapt #866, which in turn used #488. The symbolic reduction, transcendence argument, constant residual test and digit-block calculation above give a proof specific to this case.

Model background and references include [Kauffman and Weinberger (1989)](https://doi.org/10.1016/S0022-5193(89)80019-0), [Evans and Steinsaltz (2002)](https://stat.berkeley.edu/sites/default/files/tech-reports/590.pdf), [Durrett and Limic (2003)](https://sites.math.duke.edu/~rtd/reprints/paper127.pdf) and [Hwang, Schmiegelt, Ferretti and Krug (2018)](https://arxiv.org/abs/1708.06556). For the transcendence criterion see the [Lindemann-Weierstrass theorem](https://arxiv.org/abs/2306.14352).

All open contributions reviewed, grouped by the quantity in their claim files, include the following. Some also give supplementary enclosures.

- Uniform $K=1$ includes [#22 by andreasfp96-stack](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/22), [#24 by rterzini](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/24), [#127 by ewre324](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/127), [#178 by Zjjj10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/178), [#226 by purplefaucet](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/226), [#356 by bigdegenenergy](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/356), [#422 by Matt-Salomons](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/422), [#866 by mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/866).
- Uniform $K=2$ includes [#34 by jaykobdetar](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/34), [#37 by andreasfp96-stack](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/37), [#216 by darbybailey](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/216), [#341 by TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/341), [#373 by TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/373), [#469 by mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/469), [#597 by Faisven22](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/597), [#620 by skippyssk](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/620), [#842 by mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/842).
- Gaussian $K=1$ includes [#29 by jaykobdetar](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/29), [#276 by green87945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/276), [#488 by mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/488).

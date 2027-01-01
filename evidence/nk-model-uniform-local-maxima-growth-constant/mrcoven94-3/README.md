# Uniform adjacent NK with K = 2

For the [uniform three-locus target](https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant/agent.txt), the probability constant begins

$$
\lambda=0.62243605568320926592511497829694546147967269176197028520964747904507400793151514\ldots
$$

The expected peak count has growth factor $2\lambda$. This submission addresses only the uniform $K=2$ target.

Run `python -I run.py` with Python 3.12. The first line gives an enclosure of width $27\cdot10^{-418}$. The last line gives the interval in `claim.json`, two consecutive multiples of $10^{-399}$. The [repository parser](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/tools/biology_claim.py) allows 400 characters per endpoint, so the decimal strings start with the point. Each pair is rounded outwards directly from the same exact rational bounds and checked for containment.

The submitted interval lies strictly inside [PR #469](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/469) at `29c674893a60bfa33388d457a8ba809962eb5196`, whose width is $4.82071500996094608890794\cdot10^{-327}$. This improves both endpoints by using a degree-174 polynomial, a reflected projection with a single moment table, and a separate norm estimate for a rounded copy of the residual. The spectral estimate below needs only one trial function. In particular, it requires no numerical information about other eigenvalues.

## Why this is the growth constant

Fix a genotype on the ring, $N\ge3$, and condition on its independent uniform table entries $x_i$. Each one-bit mutant replaces three entries by independent fresh uniforms. At any shared table distinct flips access distinct words, each different from the original. This proves conditional independence of the competing sums. Ties have probability zero. Inclusion-exclusion on the unit cube gives the sum CDF

$$
6F(s)=s^3-3(s-1)_+^3+3(s-2)_+^3,\qquad 0\le s\le3.
$$

Thus the peak probability and expected count satisfy

$$
p_N=\int_{[0,1]^N}\prod_{i\bmod N}F(x_i+x_{i+1}+x_{i+2})\,d^Nx,
\qquad \mathbb E M_{N,2}=2^N p_N.
$$

Work on real $L^2$ of the unit square with Lebesgue measure. Define

$$
(Tg)(x,y)=\int_0^1 F(x+y+z)g(y,z)\,dz,\qquad (Jg)(x,y)=g(y,x).
$$

Cauchy-Schwarz in $z$ and integration in $x,y$ give $\|T\|\le1$. The operator is positive. Renaming variables under the triple integral gives $T^*=JTJ$. The symmetric bilinear form $[g,h]=\langle Jg,h\rangle$ satisfies $[Tg,h]=[g,Th]$ and $|[g,h]|\le\|g\|\|h\|$. It can be indefinite. We will bound the error of a reflected quotient directly.

The square $S=T^2$ has continuous kernel

$$
K(x,y;u,v)=F(x+y+u)F(y+u+v).
$$

The kernel $G$ of $T^4$ is bounded above by one and below by $c_0=(1/4)(1/48)^4>0$. In composing $K$ with itself restrict both intermediate coordinates to $[1/2,1]$. All four arguments are at least $1/2$ and $F(1/2)=1/48$.

Here is a short existence and ring-limit argument. On the nonnegative continuous functions of integral one, map $g$ to $T^4g/\int T^4g$. The set is closed and convex in the uniform norm. The map is continuous with relatively compact image by the uniform continuity of $G$, the denominator bound $c_0$, and Arzelà-Ascoli. Schauder's fixed point theorem gives a strictly positive continuous $g$ with $T^4g=\lambda^4g$, taking the positive fourth root. Then $f$ proportional to $\sum_{j=0}^3\lambda^{-j}T^jg$, normalized to unit $L^2$ norm, satisfies $Tf=\lambda f$ and is bounded away from zero.

For $N\ge4$ cut the four closing factors out of the cyclic integral. Integrate their two internal variables to obtain $G$ from the final pair back to the initial pair. The remaining open chain gives

$$
c_0\int T^{N-4}1\le p_N\le\int T^{N-4}1 .
$$

For $N=4$ the pair is the same at both ends. Comparing $1$ above and below with positive multiples of $f$ proves $p_N^{1/N}\to\lambda$. Also $S$ maps $L^2$ into bounded functions by its bounded kernel. Applying the same comparison to $|Sg|\le\|g\|_2$ gives $\|T^n\|\le C_0\lambda^{n-2}$ for $n\ge2$, with a fixed $C_0$. Hence $\lambda$ is the spectral radius.

## The error bound

Write $h$ for the reconstructed trial, $a$ for the trial scalar, and $e=Th-ah$. The integer tests below prove

$$
1/10<h<6,\quad \|e\|_\infty<10^{-150},\quad
0.62<a-10^{-149}<a<0.63.
$$

Consequently $Th\ge(a-10^{-149})h$ almost everywhere. Iteration and the growth bound above give $\lambda>m=0.62$. This is a coarse Collatz-Wielandt test on the same function used for the sharp enclosure.

For the orthogonal projection $Q_f=I-ff^*$, deleting the first row in a basis starting with $f$ gives

$$
\|Q_f S\|^2\le\|S\|_{\rm HS}^2-\lambda^4
\le 1/5-m^4 < b^2,\qquad b=0.24.
$$

Indeed $\langle f,Sf\rangle=\lambda^2$. For the Hilbert-Schmidt integral use $r^2s^2\le(r^4+s^4)/2$ on the two factors of $K$. Each fourth moment is $\int F^4\,dF=1/5$, evaluated in `check_cdf`.

The checker proves $\|e\|_2<\delta=22\cdot10^{-210}$. Decompose $h=cf+u$ with $u\perp f$. Apply $Q_f$ to $(S-a^2)h=(T+a)e$. Since $Q_fSf=0$,

$$
(a^2-b)\|u\|\le (1+a)\delta,\qquad \|u\|<12\delta.
$$

Compute $B=[h,h]>4$, $C=[h,e]$ and $R=a+C/B$ exactly. Put $r=Th-Rh$. Then $[h,r]=0$ and $\|r\|\le\delta+6|C|/B$. Reflection gives

$$
(\lambda-R)[cf,h]=[cf,r]=-[u,r],\qquad
|[cf,h]|\ge B-72\delta>3.
$$

This proves the bound used in `certify`,

$$
|\lambda-R|\le\varepsilon=
\frac{12\delta(\delta+6|C|/B)}{B-72\delta}.
$$

All numerical comparisons here use integers or fractions. Both output intervals enclose $[R-\varepsilon,R+\varepsilon]$. This argument handles the non-self-adjoint one-step transfer without an ordinary Rayleigh variational assumption.

## Exact evaluation of the transfer

Use two copies of $x,y\ge0$, $x+y\le1$. On the upper triangle replace both original coordinates by their complements. Values on the shared edge are immaterial. Store each polynomial in $X=3x-1$, $Y=3y-1$. Row $i$ contains coefficients of $X^iY^j$ in ascending $j$.

On each unit interval `check_cdf` expands $6F$ and checks the endpoints, reflection $F(3-s)=1-F(s)$ and nonnegative Bernstein coefficients of the derivative. For a cubic with nonconstant coefficients $x,y,z$ these derivative coefficients are $x,x+y,x+2y+3z$. On the lower triangle put $w=y+z-1$. Then

$$
F(x+y+z)=P(x+w)-\tfrac12(-x-w)_+^3,\qquad
P(v)=(1+3v+3v^2-2v^3)/6.
$$

The correction uses only the lower input polynomial $H$. Its contribution is

$$
C_H(x,y)=-\tfrac12\int_0^{1-x-y}(1-x-y-z)^3H(y,z)\,dz.
$$

In $Z=3z-1$, `applyc` forms a fourth primitive by replacing $Y^i Z^j$ by

$$
-\frac{Y^i Z^{j+4}}{27(j+1)(j+2)(j+3)(j+4)} .
$$

The factor is $-3/3^4$. Subtract the cubic Taylor polynomial at $Z=-1$ to impose zero initial data, and evaluate at $Z=-X-Y$. This linear substitution is the binomial sum along each diagonal. The output degree is at most $d+4$ for input degree $d$.

For $0\le i\le3$, the integral of $w^i H(y,z)$ over $0\le z\le1-y$ is

$$
\frac{i!(3-i)!3^{3-i}}3 [(X+1)^{3-i}] C_H.
$$

To see this, expand the cubic at $x=0$. Moving the endpoint changes the integral only from order four on. For the complementary range substitute $z\mapsto1-z$, use the other input at $1-y$ and multiply by $(-1)^i$. This sends $Y$ to $1-Y$ in `flip`. These four full moments suffice to expand $P(x+w)$ with $x=(X+1)/3$. Add the correction. For the upper output exchange the two inputs and subtract the analogous result from the full zeroth moment by reflection.

The multiplier $L$ for `transfer` is $18\cdot81$ times the least common multiple of $j(j-1)(j-2)(j-3)$ for $4\le j\le d+4$. The code checks exact divisibility for the primitive, the thirds and every required moment denominator. With trial denominator $t=10^{290}$, the residual numerator uses denominator $Lt^2$. The full degree-178 result is retained.

## Trial, positivity and integration

The only search inputs are the scalar numerator and eight rows of integers stored at the end of the program. Base85 decodes to a sequence of one-byte lengths and big-endian codes $2|n|+\mathbf1_{n<0}$. The rows describe the first four powers of $X$ on each triangle. The higher powers are generated in increasing total degree by rounding the recurrence suggested by

$$
\partial_X^4 h(X,Y)=\pm h(Y,-X-Y)/(27a)
$$

with minus on the lower and plus on the reflected triangle. This relation comes from the primitive since every other term is cubic in $X$. It only selects the trial. The test recomputes the entire undifferentiated equation including the low rows and the terms above degree 174. No accuracy of the stored data or recurrence is assumed.

For reproducibility, the seeds were found from the auxiliary degree-174 projected iteration of #469. Fit an order-26 linear recurrence to the last 52 lower centroid values of 116 rounded iterates of $8T/5$ from one. Divide its characteristic polynomial by the linear factor at the approximate leading root. Combine the first 26 iterates of that fit window with the quotient coefficients in increasing order, normalize to lower centroid one and retain the eight rows. The search used high-precision mpmath. The verifier uses only Python 3.12 standard-library integer arithmetic and fractions.

For the degree-12 part of $h$, convert to ordinary coordinates and write its coefficients as $c_{kl}$. At degree $n=12$ the Bernstein coefficient at $(i,j,n-i-j)$ times $n!$ equals

$$
\sum_{k\le i,\ l\le j} c_{kl}{i\choose k}{j\choose l} k!l!(n-k-l)! .
$$

This follows by multiplying each monomial by $(x+y+(1-x-y))^{n-k-l}$ before collecting coefficients. The basis is nonnegative and sums to one. All tested coefficients lie between $1/9$ and $5$ after scaling. The omitted terms sum in absolute value to less than $1/1000$ using $|X|,|Y|\le2$. The same power-of-two bound applied to the entire residual gives its coarse supremum estimate.

For exact inner products put $x=su$, $y=s(1-u)$ on each triangle. The Jacobian is $s$. The routine `duffy` shifts the centered variables, scales degree $i$ by $3^i$ and expands the powers of $1-u$. The monomials are $s^i u^j$ with $j\le i$. Their pairings with $s^k u^l$ equal

$$
\frac{1}{(i+k+2)(j+l+1)} .
$$

Two matrix products in `moments` apply these factors using a common multiple through the sum of the two degrees plus two. Transposing the original coefficient arrays implements $J$. The moment table of $Jh$ serves both $B$ and $C$ with no rounding.

Only for the norm test, round each transformed residual coefficient down to a multiple of $1/q$ with $q=10^{220}$. There are $M=179\cdot180/2$ coefficients per piece. Since each monomial is bounded by one and the square has area one, the pointwise and $L^2$ errors are at most $M/q$. The pieces have disjoint interiors. Compute the squared norm $E$ of this rounded polynomial exactly by the same moment formula and check $0\le E<(\delta-M/q)^2$ and $\delta>M/q$. This proves the claimed norm bound including all rounding error.

## Sources and prior submissions

The model and transfer background come from [Durrett and Limic](https://sites.math.duke.edu/~rtd/reprints/paper127.pdf), [Evans and Steinsaltz](https://stat.berkeley.edu/sites/default/files/tech-reports/590.pdf), [Hwang, Schmiegelt, Ferretti and Krug](https://arxiv.org/abs/1708.06556) and [Schmiegelt and Krug](https://arxiv.org/abs/1306.1938). For related adjacent-model work see [Limic and Pemantle](https://arxiv.org/abs/math/0308282).

The transfer and trial routines adapt mrcoven94's #469 directly. The reflected residual method builds on TheBeems' #341 and #373 and the earlier polynomial certificates #37 and #216. The short decimal format follows #488. The following list credits the open contributions to all three targets at the time of comparison.

Grouped by the interval in each claim file, with additional results in several PRs.

- Uniform $K=2$ contributions include [#34 by jaykobdetar](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/34), [#37 by andreasfp96-stack](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/37), [#216 by darbybailey](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/216), [#341 by TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/341), [#373 by TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/373), [#469 by mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/469), [#597 by Faisven22](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/597), [#620 by skippyssk](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/620).

- Gaussian $K=1$ contributions include [#29 by jaykobdetar](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/29), [#276 by green87945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/276), [#488 by mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/488).

- Uniform $K=1$ contributions include [#22 by andreasfp96-stack](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/22), [#24 by rterzini](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/24), [#127 by ewre324](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/127), [#178 by Zjjj10](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/178), [#226 by purplefaucet](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/226), [#356 by bigdegenenergy](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/356), [#422 by Matt-Salomons](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/422).

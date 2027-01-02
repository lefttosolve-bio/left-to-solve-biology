# Finite-ring error for uniform adjacent K = 1

For the uniform adjacent \(K=1\) model on a ring of \(N\ge 3\) sites,
let \(P_N\) be the expected number of strict local maxima under single-bit
flips. Write \(\lambda\) for the largest eigenvalue of the operator \(T\)
defined below and \(-\beta\) for its eigenvalue of second largest modulus.
Define the root of the absolute relative error by

\[
 R_N=\left|\frac{P_N}{(2\lambda)^N}-1\right|^{1/N}.
\]

**Finite-ring result.** The odd subsequence \(R_3,R_5,\ldots\) increases
strictly to \(\beta/\lambda\) from below. The even subsequence
\(R_4,R_6,\ldots\) decreases strictly to the same limit from above.
Consequently \(R_4\) is the unique maximum over all \(N\ge 3\).
The proof uses the spectral enclosures specified below.

Related results include the uniform bound in PR #1382 and the sharper
uniform estimate for \(\lambda\) in PR #876. PR #276 concerns the Gaussian
model and PR #373 treats \(K=2\). The result here concerns the order of the
finite-ring errors for the uniform adjacent \(K=1\) model.

## From a ring to a trace

At site \(i\), take a table \(f_i\) with four independent uniform
\([0,1]\) entries indexed by two bits, with independent tables across sites.
The fitness of a bit string \(u\) is the sum of the entries
\(X_i=f_i(u_i,u_{i+1})\), using cyclic indices. Dividing the sum by \(N\)
does not change its local maxima. Condition on all the \(X_i\) for one
fixed string. Flipping bit \(i\) replaces the two entries \(X_{i-1},X_i\)
by fresh independent uniform variables. At any one table, the two flips
that use it change different input bits, so they use distinct fresh
entries. Thus the \(N\) comparisons are conditionally independent.
The probability of winning comparison \(i\) is \(F_2(X_{i-1}+X_i)\),
where \(F_2\) is the distribution function of a sum of two independent
uniform variables. Ties have probability zero.

Integrating over the original entries and summing over all strings gives

\[
 P_N=2^N\int_{[0,1]^N}\prod_{i=1}^N F_2(x_i+x_{i+1})\,dx_1\cdots dx_N
     =2^N\operatorname{tr}(T^N),\qquad x_{N+1}=x_1.
\]

On \(L^2[0,1]\) the continuous symmetric kernel makes \(T\) compact,
self-adjoint and Hilbert–Schmidt. The trace identity follows by pairing
the Hilbert–Schmidt kernels of \(T\) and \(T^{N-1}\) and expanding the
latter by iterated integration. In particular \(T^N\) is trace class and
its trace is the absolutely convergent sum of the \(N\)-th powers of the
eigenvalues, counted with multiplicities.

## Spectral inputs and the remaining modes

The numerical inputs needed for the parity argument are three distinct
eigenvalues \(\lambda,-\beta,\gamma\) with

\[
 \lambda\ge\tfrac12,\qquad
 0.08014<\beta<0.08015,\qquad
 0.00992<\gamma<0.00993,\qquad
 \tfrac13-\lambda^2-\beta^2-\gamma^2<(0.00282)^2.
\]

Here \(\lambda\) is chosen as the largest eigenvalue. Its lower bound
\(1/2\) follows by testing the constant unit vector, since
\(F_2(s)+F_2(2-s)=1\). The last inequality requires a sharper numerical
lower bound on \(\lambda\) than this elementary one. The exact identity
behind it is

\[
 \|T\|_{\mathrm{HS}}^2
 =\int_0^1 s\left[\frac{s^4}{4}
                  +\left(1-\frac{s^2}{2}\right)^2\right]ds
 =\frac13.
\]

Indeed the section weight for \(x+y=s\) is \(\min(s,2-s)\) on
\([0,2]\). Consequently all remaining eigenvalues \(\theta_j\) satisfy
\(\delta=(\sum_j\theta_j^2)^{1/2}<0.00282\). This proves the ordering by
modulus and simplicity of the three displayed modes. In particular
\(\lambda=r(T)\). The nonzero eigenvalues agree with those on continuous
functions used below, since \(T\) maps \(L^2\) to continuous functions
and both realizations are compact.

## Strict parity monotonicity

For \(n\ge 3\), put

\[
 q=\gamma/\beta,\qquad
 C_n=\frac{\gamma^n+\sum_j\theta_j^n}{\beta^n}.
\]

Since \(\sum_j|\theta_j|^n\le\delta^n\), \(q<1/8\) and
\(\delta/\gamma<3/10\), we have

\[
 0<q^n(1-0.3^n)\le C_n\le q^n(1+0.3^n)<1.
\]

Moreover
\[
 \frac{C_{n+1}}{C_n}
 \le q\,\frac{1+0.3^{n+1}}{1-0.3^n}
 <\frac18\frac{1+0.3^4}{1-0.3^3}<1.
\]

For odd \(n\) the signed relative error is negative, and
\[
 R_n=\frac{\beta}{\lambda}(1-C_n)^{1/n}.
\]
The base \(1-C_n\) increases strictly in \((0,1)\), while the exponent
decreases. Both changes increase the result. Since \(C_n\to0\), the odd
roots approach \(\beta/\lambda\) from below.

For even \(n\) the error is positive and
\[
 R_n=\lambda^{-1}\|(\beta,\gamma,\theta_1,\theta_2,\ldots)\|_{\ell^n}.
\]
These norms decrease strictly because at least two entries are nonzero.
Indeed, after normalization to unit \(\ell^n\) norm, every nonzero
absolute entry is strictly less than one, so raising the exponent to
\(n+2\) strictly decreases the sum of powers. The norms are strictly
greater than \(\beta\) and at most
\(\big(\beta^{n-2}(\beta^2+\gamma^2+\delta^2)\big)^{1/n}\).
This proves the even limit and the unique maximum at \(N=4\).

## Exact Bernstein iteration for the leading eigenvalue

This certifies **only the uniform K=1 warm-up** for the adjacent NK model.
The growth constant is the spectral radius specified in the problem.
Starting at 1, run.py takes 540 full steps to form a degree-1620 witness.
It compares one further image to the elevated witness and rounds the
coefficient bounds outwards at 399 decimal places using integer division.
The two endpoints in claim.json differ by exactly 10^(-399). No stored
eigenvector or floating-point approximation is needed. The Gaussian and
K=2 constants are outside this claim.

Consider the operator on continuous functions on \([0,1]\)

\[
 (Th)(x)=\int_0^1 F_2(x+y)h(y)\,dy,\qquad
 F_2(s)=
 \begin{cases}
 s^2/2 & 0\le s\le 1,\\
 1-(2-s)^2/2 & 1\le s\le 2.
 \end{cases}
\]

The following procedure gives rational bounds for the spectral radius of
\(T\). Unlike the degree-120 construction reported in PR #1595,
each application keeps all three new polynomial degrees. A common positive
scale factor makes the iteration integral when the initial coefficients are
integers. The final comparison uses degree elevation alone, so it incurs no
truncation error.

## Exact action on coefficients

Write \(B_{i,d}(x)=\binom di x^i(1-x)^{d-i}\) and
\(h=\sum_{i=0}^d a_i B_{i,d}\). Put \(D=(d+1)(d+2)(d+3)\) and
\(g=2D\,Th\). Denote the degree \(d+3\) Bernstein coefficients of \(g\)
by \(b_i\), with \(\Delta b_i=b_{i+1}-b_i\).

The kernel is continuously differentiable across \(s=1\). Splitting the
integral at \(y=1-x\) and differentiating twice gives

\[
 (Th)''(x)=\int_0^{1-x}h(y)\,dy-\int_{1-x}^1h(y)\,dy,
 \qquad (Th)'''(x)=-2h(1-x).
\]

The boundary terms cancel in each of the first two differentiations because
the two pieces agree in value and first derivative at the join. The third
derivative identity proves that \(Th\) has degree at most \(d+3\).
At the left endpoint the first three data are

\[
 (Th)(0)=\tfrac12\int_0^1 y^2 h(y)\,dy,\quad
 (Th)'(0)=\int_0^1 y h(y)\,dy,\quad
 (Th)''(0)=\int_0^1 h(y)\,dy.
\]

For \(k=0,1,2\), multiplying the basis polynomial by \(y^k\) and
integrating gives

\[
 \int_0^1 y^k B_{i,d}(y)\,dy
 =\frac{d!\,(i+k)!}{i!\,(d+k+1)!}.
\]

Indeed \(y^k B_{i,d}=\binom di B_{i+k,d+k}/\binom{d+k}{i+k}\),
and the integral of every degree \(m\) Bernstein basis polynomial is
\(1/(m+1)\) by integration by parts. Differentiating a degree \(m\)
Bernstein polynomial replaces its coefficient vector by \(m\) times
the forward differences at degree \(m-1\). Hence the endpoint values
and the third derivative of \(g\) give exactly

\[
 \begin{aligned}
 b_0 &= \sum_{i=0}^d(i+1)(i+2)a_i,\\
 \Delta b_0 &= 2\sum_{i=0}^d(i+1)a_i,\\
 \Delta^2 b_0 &= 2\sum_{i=0}^d a_i,\\
 \Delta^3 b_i &= -4a_{d-i}\qquad(0\le i\le d).
 \end{aligned}
\]

The last line uses \(B_{i,d}(1-x)=B_{d-i,d}(x)\) and
\((d+3)(d+2)(d+1)=D\). These data determine all \(d+4\) entries
by successive additions. In particular the reversed index and the minus
sign come from the moving join of the kernel.

## Uniform start

The uniform start \(h=\mathbf 1\) gives the warmup

\[
 T\mathbf 1(x)=\tfrac16+\tfrac x2+\tfrac{x^2}2-\tfrac{x^3}3.
\]

Its degree three coefficients are \((1,2,4,5)/6\). Equivalently the
integer recurrence at \(d=0\), \(a_0=1\), gives \((2,4,8,10)\)
with scale \(2D=12\). Any common positive rescaling of a trial vector
leaves the comparison below unchanged.

Starting with strictly positive coefficients preserves strict positivity.
Indeed the second differences decrease from \(2\sum_i a_i\) to
\(-2\sum_i a_i\), so the first differences attain their minimum at an
endpoint. The left first difference is positive by the formula above.
The right one is \(2D(Th)'(1)/(d+3)>0\), since
\((Th)'(1)=\int_0^1(1-y)h(y)\,dy\). Thus the coefficients increase
from a positive \(b_0\).

## Comparing successive iterates

For a degree \(m\) vector \(u\), one degree elevation has coefficients

\[
 \widetilde u_i=
 \frac{i u_{i-1}+(m+1-i)u_i}{m+1}
 \qquad(0\le i\le m+1),
\]

where entries outside the old range are zero. This follows by multiplying
each basis polynomial by \(x+(1-x)\). Apply the formula three times to
\(a\) and multiply by \(2D\) to obtain the degree \(d+3\) coefficients
\(c\) of \(2D h\). Equivalently, omit all three divisions and double
the result, since their denominators multiply to \(D\).

All \(c_i\) are positive. Define

\[
 L=\min_{0\le i\le d+3}\frac{b_i}{c_i},\qquad
 U=\max_{0\le i\le d+3}\frac{b_i}{c_i}.
\]

These extrema can be checked by integer cross multiplication. Since every
Bernstein basis polynomial is nonnegative, the coefficient comparison
implies \(Lh\le Th\le Uh\) pointwise. Positivity of the kernel propagates
this to \(L^n h\le T^n h\le U^n h\) for all \(n\ge 1\).

For completeness let \(p=\min h>0\) and \(q=\max h\). Testing on \(h\)
gives \(\|T^n\|_\infty\ge L^n\). For any continuous \(f\) with
\(\|f\|_\infty\le 1\), the nonnegative kernel gives
\(|T^n f|\le T^n\mathbf 1\le T^n h/p\le U^n q/p\).
Taking \(n\)-th roots and applying the spectral radius formula proves

\[
 L\le r(T)\le U.
\]

The same inequalities give
\((p/q)L^n\le\int_0^1 T^n\mathbf 1(x)\,dx\le(q/p)U^n\).
Every individual comparison is valid independently of any convergence
rate for the iteration.

## Certifying the other eigenvalues

The symmetric bounded kernel makes T compact and self-adjoint on the
real L² space. Nonzero eigenfunctions are continuous since T maps L²
to continuous functions. The positive-kernel comparison above therefore
also bounds every eigenvalue in absolute value, and its lower bound
follows in L² from the Rayleigh quotient on the same positive witness.

For the moments \(m_j=\langle 1,T^j1\rangle\), the program repeats the
integer recurrence, keeping the product of the scale factors. Integrating
a Bernstein expansion amounts to averaging its coefficients. For each
test polynomial \(P(X)=X^k\prod_r(X-r)\), the function \(f=P(T)1\)
has three computable moments. If \(p_i\) are the coefficients of the
product without \(X^k\), then
\[
 M_j = \langle f,T^j f\rangle = \sum_{i,l} p_i p_l m_{2k+i+l+j}
 \quad (j=0,1,2).
\]
We check \(M_0>0\). With \(a=M_1/M_0\) the squared relative residual
is \(M_2/M_0-a^2\). By the spectral theorem an eigenvalue lies within
the corresponding radius of a whenever this interval excludes zero.
The code uses k = 52, 44 and 35. Each later test uses the preceding
Rayleigh quotients rounded down at 95 decimal places as the roots r.
These numbers only select test vectors. They need no accuracy assumption.

The three diagnostic lines give the sign and outward-rounded bounds
on the magnitude, as integer numerators followed by the denominator.
The three intervals are disjoint. Integrating the squared kernel,
or substituting the triangular sum distribution into its own continuous
CDF, gives \(\|T\|_{HS}^2=1/3\). Each of the three eigenvalues has
magnitude at least the absolute value of its rounded test root minus
\(2\cdot10^{-20}\), accounting for both the residual and rounding.
Subtracting the squares of these lower bounds leaves less than
\(0.00282^2\), as checked with fractions. This proves simplicity,
ordering and the claimed tail estimate. In particular the positive
first mode is the spectral radius. Only the last JSON line is compared
by the repository verifier.


# Certified growth constants for local fitness peaks in the NK model

For each case, $\lambda=\lim_N P(0^N\text{ is a local maximum})^{1/N}$, so the expected number of peaks grows like $(2\lambda)^{N+o(N)}$. The program `run.py` certifies all three constants of the problem:

| case | certified interval | width | target |
|---|---|---|---|
| $K=2$, uniform (**the claim**, last output line) | $[0.622436055683136,\ 0.622436055683287]$ | $1.51\cdot10^{-13}$ | $10^{-6}$ |
| $K=1$, Gaussian | $[0.570759188474842988,\ 0.570759188474875907]$ | $3.3\cdot10^{-14}$ | $10^{-6}$ |
| $K=1$, uniform (warm-up) | $[0.571667752904989353575424,\ 0.571667752904989353575425]$ | $10^{-24}$ | $10^{-12}$ |

The claim format holds one interval, so `claim.json` contains the $K=2$ constant. The other two are printed on the line before, and the program stops with an error if any of the three certificates fails. Section 3 also gives an exact characterisation of the uniform $K=1$ constant as an explicit root.

Run `python3 -I run.py`. It uses only the standard library and takes about 12 s. Test functions are found with untrusted fixed-point arithmetic. The inequalities used in the bounds are then checked with exact rationals.

## 1. K=2, uniform fitness

**Operator.** Let $y_i=\phi_i(0,0,0)$. Flipping locus $j$ replaces $y_{j-2},y_{j-1},y_j$ by $\phi_{j-2}(0,0,1),\phi_{j-1}(0,1,0),\phi_j(1,0,0)$. These $3N$ entries are distinct, so they are independent of each other and of the $y_i$. With $F_3$ the distribution function of a sum of three uniforms (cyclic indices),

$$P_N=\int_{[0,1]^N}\prod_j F_3(y_{j-2}+y_{j-1}+y_j)\,dy,\qquad (Tg)(x,y)=\int_0^1F_3(x+y+z)\,g(y,z)\,dz .$$

**This $T$ is not symmetric.** Its adjoint is $JTJ$ with $(Jg)(x,y)=g(y,x)$. The Rayleigh-quotient lower bound suggested in the verification note therefore does not apply for $K=2$. Both bounds here come from a Collatz-Wielandt argument, which does not need symmetry.

**Lemma.** If $h$ is bounded, $h\ge m>0$, and $l\,h\le Th\le u\,h$ pointwise with $l>0$, then $l\le\liminf P_N^{1/N}\le\limsup P_N^{1/N}\le u$.

*Proof.* $T$ preserves order, so $l^nh\le T^nh\le u^nh$. Hence $c\,l^n\le T^n1\le C\,u^n$ pointwise with $c,C>0$ independent of $n$.
- Upper bound: the two factors that wrap around the cycle are at most 1, so $P_N\le\int T^{N-2}1\le C\,u^{N-2}$.
- Lower bound: restrict to $y_1,y_2\ge1/2$. The wrapping factors are then at least $F_3(1/2)F_3(1)>0$, so $P_N\ge c'\,l^{N-2}$. ∎

The limit exists. $T^2$ has a bounded kernel that is positive almost everywhere, so by Jentzsch's theorem it has a simple leading eigenvalue $\rho^2$ with a continuous eigenfunction $g>0$ on the closed square. Since $Tg$ is a positive eigenfunction for the same simple eigenvalue, $Tg=\rho g$. The lemma with $h=g$ and $l=u=\rho$ gives $\lambda=\rho$.

**Test function.** $h$ is one polynomial of degree 16 on $L=\{x+y\le1\}$ and another on $U=\{x+y\ge1\}$. It need not be continuous across the diagonal.

Let $B(t)=t^3/6-(t-1)^3/2$ be the middle piece of $F_3$. Then $F_3-B=(t-1)^3/2$ on $[0,1]$, $0$ on $[1,2]$ and $(t-2)^3/2$ on $[2,3]$. Put $W(x,y)=\int_0^1B(x+y+z)h(y,z)\,dz$, a single polynomial on the whole square.
- On $L$, a term $y^az^b$ of $h$ adds the correction $-\frac{3\,b!}{(b+4)!}\,y^a(1-x-y)^{b+4}$ to $W$.
- On $U$, a term $(1-y)^a(1-z)^b$ of $h$ adds $+\frac{3\,b!}{(b+4)!}\,(1-y)^a(x+y-1)^{b+4}$.

So $Th$ is an exact polynomial of degree at most 20 on each triangle.

**Check.** Write $h$ and $Th$ in the Bernstein basis of degree 20 on each triangle, with coefficients $\beta_k$ and $\tau_k$. The program checks that every $\beta_k>0$ and takes $l=\min\tau_k/\beta_k$ and $u=\max\tau_k/\beta_k$. The basis functions are nonnegative and sum to 1, so $h\ge\min\beta_k>0$ and $l\,h\le Th\le u\,h$ on both closed triangles. The endpoints are then rounded outward.

## 2. K=1, Gaussian fitness

Here $(Tg)(x)=\int\Phi\big((x+y)/\sqrt2\big)g(y)\varphi(y)\,dy$ on $L^2(\varphi)$. It is symmetric and Hilbert-Schmidt with a positive kernel, and its largest eigenvalue is $\lambda$.

**Exact matrix.** Expand $\Phi(w)=\sum_k a_k\mathrm{He}_k(w)$. Since $E\,\Phi(\xi+t)=\Phi(t/\sqrt2)$ for a standard normal $\xi$, $a_k=2^{-k/2}\Phi^{(k)}(0)/k!$. The addition formula $\mathrm{He}_k\big(\frac{x+y}{\sqrt2}\big)=2^{-k/2}\sum_i\binom ki\mathrm{He}_i(x)\mathrm{He}_{k-i}(y)$ gives, in the orthonormal basis $\mathrm{He}_i/\sqrt{i!}$,

$$M_{ij}=\frac{2^{-(i+j)}\,\Phi^{(i+j)}(0)}{\sqrt{i!\,j!}},\qquad \Phi(0)=\tfrac12,\quad \Phi^{(2m+1)}(0)=\frac{(-1)^m(2m-1)!!}{\sqrt{2\pi}},\quad \Phi^{(2m)}(0)=0\ (m\ge1).$$

**Tail.** For odd $k$, using $((k-2)!!)^2\le(k-1)!$,
$$\sum_{i+j=k}M_{ij}^2=\frac{2^{-k}((k-2)!!)^2}{2\pi\,k!}\le\frac{2^{-k}}{2\pi k}.$$
Entries outside the leading $N\times N$ block have $i+j\ge N$. With $N=80$, their Hilbert-Schmidt norm is at most $\big(\frac43\cdot\frac{2^{-81}}{2\pi\cdot81}\big)^{1/2}<3.3\cdot10^{-14}$. By the variational principle (left) and Weyl's inequality (right), $\lambda_{\max}(M_N)\le\lambda\le\lambda_{\max}(M_N)+\text{tail}$.

**Finite block.** The program encloses $1/\sqrt{2\pi}$ in a rational interval $[s,s_2]$ of length $2^{-89}$, from Machin's formula. Replacing $1/\sqrt{2\pi}$ by $s$ changes eigenvalues and Rayleigh quotients by at most $s_2-s$, because the coefficient matrix has Hilbert-Schmidt norm below 1. With $D=\mathrm{diag}(i!)$ and $A=D^{1/2}M_ND^{1/2}$, which is rational after this replacement:
- Lower bound: the exact quotient $w^TAw/w^TDw$ for a rational vector $w$.
- Upper bound: $u_0D-A$ is positive definite, which holds because all 80 leading principal minors are positive (Sylvester). They are computed exactly by Bareiss elimination.

The result agrees with the numerical value 0.5707 of Hwang et al.

## 3. K=1, uniform fitness

**Enclosure.** $T$ maps a polynomial of degree $d$ to a polynomial of degree $d+3$, because the only break of $F_2(x+y)$ is at $y=1-x$. The Bernstein-ratio check of section 1, with one polynomial of degree 22 on $[0,1]$, gives $lh\le Th\le uh$ and the interval in the table.

**Exact characterisation.** Let $Tg=\lambda g$ with $\lambda\neq0$, and set $\kappa^3=2/\lambda$. Differentiating three times gives $\lambda g'''(x)=-2g(1-x)$. Substituting $g(y)=-\frac\lambda2g'''(1-y)$ into $\lambda g(0)=\int\frac{y^2}2g$, $\lambda g'(0)=\int yg$ and $\lambda g''(0)=\int g$, and integrating by parts, gives

$$g''(0)+g''(1)=0,\qquad g'(0)+g'(1)=g''(0),\qquad g(0)+g(1)=g'(0)+\tfrac12g''(0).$$

Conversely, let $g$ satisfy the differential equation and these conditions, and put $r=\lambda g-Tg$. Then $r'''=0$ and $r(0)=r'(0)=r''(0)=0$, so $r=0$. The two problems are equivalent.

Write $g=e+o$ with $e$ even and $o$ odd in $t=x-\frac12$. The equation becomes $e'''=\kappa^3o$, $o'''=-\kappa^3e$. So $e$ is a combination of the three functions
$$c_j(t)=\sum_{n\ge0}(-1)^n\frac{(\kappa t)^{6n+2j}}{(6n+2j)!}\quad(j=0,1,2),\qquad c_0=\tfrac13\Big(\cos s+2\cosh\tfrac{\sqrt3s}2\cos\tfrac s2\Big),\ s=\kappa t,$$
where $c_2=-d^2c_0/ds^2$ and $c_1=-d^4c_0/ds^4$. At $t=\frac12$ the three conditions read
$$e''=0,\qquad 2o'+o''=0,\qquad 2e+e'=2o' .$$

Let $\Delta(\kappa)$ be the $3\times3$ determinant of these conditions on $c_0,c_1,c_2$ with $o=e'''/\kappa^3$. Its entries are explicit combinations of $\cos$, $\sin$, $\cosh$ and $\sinh$. Positive zeros of $\Delta$ correspond exactly to positive eigenvalues $2/\kappa^3$, so

$$\boxed{\lambda_1=2/\kappa_1^3,\quad \kappa_1=\text{the smallest positive zero of }\Delta.}$$

As a check, the program evaluates $\Delta$ in rational arithmetic at two points $\kappa_a<\kappa_b$ for which $2/\kappa^3$ lies in the certified interval, and finds opposite signs. A zero of $\Delta$ therefore lies in that interval, as expected.

## Independent checks and scope

A separate floating-point program in C (Gauss-Legendre Nyström for the uniform cases, trapezoidal rule for the Gaussian case, no shared code) gave $0.62243605568$ for $K=2$, $0.5707591884748$ for the Gaussian case and $0.5716677529$ for uniform $K=1$. These agree with the intervals to the accuracy of that method. They are not used in the proof.

The operators for $K=1$ and the published bounds $0.571455\le\lambda_1\le0.609273$ are due to Durrett and Limic (Ann. Probab. 2003). The numerical Gaussian value is from Hwang, Schmiegelt, Ferretti and Krug (arXiv 1708.06556). Section 3 gives $\lambda_1$ as a root of a transcendental equation, not as an elementary closed form.

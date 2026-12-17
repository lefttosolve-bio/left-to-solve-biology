# The exceptional ring of size five in the uniform adjacent NK model

For $K=2$ let $M_N$ be the expected number of local peaks on a ring of $N\ge3$ loci. Write $\lambda$ for the growth constant of the probability of a peak at a fixed genotype. I get a rational interval of width $2.633\cdot10^{-117}$ for $\lambda$, strictly inside the width $6.9\cdot10^{-95}$ interval in [my PR 341](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/341). The central new result is about finite rings. Define

$$d_N=\frac{M_N}{(2\lambda)^N}-1,\qquad b_N=|d_N|^{1/N}.$$

* The **unique maximum** of $b_N$ occurs at $N=5$. In fact $0.333<b_5<0.338$, $d_5<0$, and $b_N<0.333$ at every other size. This improves the uniform error factor 0.417 for $N\ge4$ in PR 341 and includes $N=3$.
* For $N\ge4$ there is an oscillatory correction
  $$|d_N-2\operatorname{Re}((\gamma/\lambda)^N)|\le 0.169^N,$$
  where $\gamma$ is within $4\cdot10^{-12}$ of $-0.047799128135385+0.176602847112780i$.
  The error $d_N$ takes both signs infinitely often, with $\limsup b_N=|\gamma|/\lambda<0.294$.

Only the uniform three-site case is claimed here. The script runs with Python 3.12 and no third-party packages. It checks all numerical inequalities with integers or fractions and rounds the growth enclosure out to 130 decimal places. The claim uses 120. The transfer and leading-root proof below reuse PR 341 at bafc9e5922480311039f940d140f102704f88d5f with higher degree and precision. The three-column construction, contour argument, phase analysis and extremal size result are new to this submission.


## From the ring to finite matrices

Let $p_N=M_N/2^N$. By symmetry this is the peak probability at the zero genotype. Conditional on the $N$ table entries there, each bit flip replaces three entries. Different flips use distinct fresh entries, even in a shared table. Each comparison therefore contributes the distribution function of a sum of three independent uniforms,

$$6F(t)=t^3-3(t-1)_+^3+3(t-2)_+^3,\qquad 0\le t\le3.$$

For $N\ge3$, $p_N$ is the integral over the unit cube in $N$ dimensions of the cyclic product of $F(x_i+x_{i+1}+x_{i+2})$. For instance $p_3=1/4$ since the original and the three replacement sums are independent with the same continuous law. Define

$$
(Tg)(x,y)=\int_0^1 F(x+y+z)g(y,z)\,dz,\qquad (Jg)(x,y)=g(y,x).
$$

For the proof use the $n$ equal-subinterval midpoints in each variable and replace the integral by their average. The matrix $T_n$ on ordered pairs has entries $F(x+y+z)/n$ from $(x,y)$ to $(y,z)$ and zeros elsewhere. Use the average inner product. Then $T_n^*=JT_nJ$, and $\|T_n\|\le1$ by Cauchy–Schwarz. The matrix $A_n=T_n^2$ has strictly positive entries $K((x,y),(z,w))/n^2$, with

$$K((x,y),(z,w))=F(x+y+z)F(y+z+w).$$

Write $\lambda_n$ for the positive Perron root of $T_n$ and $f_n$ for its positive unit Perron vector. For fixed $N\ge3$, $\mathrm{tr}(T_n^N)\to p_N$ by the cyclic product formula.

For completeness $\lambda_n$ converges. Our trial below is uniformly positive and bounded, with $mh\le Th\le Mh$. The grid averages $T_nh$ approach $Th$ uniformly on grid points because the integrands in $z$ have uniformly bounded derivatives on each of a bounded number of pieces and at most one jump. Hence every limit point is in $[m,M]$ by the Perron ratio bounds. Take any subsequence with $\lambda_n\to\lambda>0$. Rescale the grid eigenvectors to maximum one and extend them to the square by applying the kernel $K$ with grid averaging and dividing by $\lambda_n^2$. The extensions agree with the grid values and are uniformly bounded and equicontinuous. A uniformly convergent subsequence has nonnegative limit $g$ of maximum one. Passing to the limit gives $T^2g=\lambda^2g$. Since $K$ is positive in the interior in its second argument, $g>0$ everywhere. The continuous positive function $g+Tg/\lambda$ has eigenvalue $\lambda$ under $T$. Applying the grid ratio bounds to this function gives convergence of the entire sequence. The finite-ring estimate below identifies $\lambda$ with the required exponential base.

## Exact transfer on two triangles

Use local coordinates $(X,Y)=(x,y)$ if $x+y\le1$ and $(1-x,1-y)$ otherwise. Each polynomial piece is given on $X,Y\ge0$, $X+Y\le1$. Either trace can be taken on the shared edge. No continuity of the trial across it is assumed.

Let $S=X+Y$ and use the integration variable $z$ on the lower piece and the reflected variable $1-z$ on the upper piece, calling the local variable $u$ in either case. For $0\le u\le1-Y$ the input polynomial is the current piece at $(Y,u)$. On the rest it is the other piece at $(1-Y,1-u)$. The CDF argument $t$ is $S+u$ below and $3-S-u$ above.

First integrate the full cubic $t^3-3(t-1)^3$ against the input. Function `local` forms the four moments of $u$ by the binomial theorem and ordinary integration on both intervals. Restore the truncated powers on $0\le u\le1-S$ by adding $-3(1-S-u)^3$ below and $+3(1-S-u)^3$ above. For a monomial $Y^i u^j$ this correction uses

$$\int_0^{1-S}u^j(1-S-u)^3\,du=\frac{(1-S)^{j+4}}{4\binom{j+4}{4}}.$$

The common denominator in `transfer` includes the final factor six. Each application raises the total degree by at most four.

To generate $h$, iterate at degree 48, eliminating terms above degree 48 by subtracting multiples of falling factorials $(48X)_{\underline a}(48Y)_{\underline b}$ with $a+b>48$. These vanish on the triangular interpolation grid. This projection and normalization use rounded integers only to choose the trial. The actual bound recomputes $Th$ exactly, **without projection**.

Convert both polynomials on each triangle to Bernstein coefficients of degree 52. A monomial $X^aY^b$ contributes at index $(i,j)$ the factor $\binom ia\binom jb a!b!(52-a-b)!/52!$. This follows by multiplying by $(X+Y+1-X-Y)^{52-a-b}$. The code omits the common divisor $52!$. All coefficients of $h$ are positive. As the basis is nonnegative and sums to one, the minimum and maximum coefficient ratios $m,M$ give the claimed pointwise bounds. In particular $m>0.62243$.

## Reflected residual and compression

Use square integrals and write

$$
 B=\langle h,h\rangle,\quad D=\langle Jh,h\rangle,\quad
 R=\langle Jh,Th\rangle/D,\quad W=\|Th-Rh\|^2 .
$$

The same quantities indexed by $n$ use the sampled trial and $T_n$. They converge to the integrals by the uniform quadrature observation above. All integrals use $\int_\triangle X^iY^j=i!j!/(i+j+2)!$. We have $D>0$ and $m\le R\le M$.

The squared Frobenius norm of $A_n$ tends to $H=\int K^2=109424921/653837184$. Indeed, fix $s=y+z$ and integrate in $x,w$ independently. For $i=0,1$ let $G_i(u)=15120\int_0^1 F(i+u+x)^2dx$. Integrating the three successive squares of $6F(i+v)$ on unit intervals gives the following coefficients in increasing order.

    G0 = [60,420,1260,2100,1470,-252,-840,180]
    G1 = [4398,10080,5040,-5040,-2310,1512,420,-180]

Specifically the three cubics are $v^3$, $1+3v+3v^2-2v^3$ and $5+3v-3v^2+v^3$. Integrate 420 times their squares on $[u,1]$ for piece $i$ and $[0,u]$ for piece $i+1$. The density of $s$ gives $15120^2 H=\int_0^1(uG_0^2+(1-u)G_1^2)\,du$.

Work now on sufficiently fine grids, suppressing the index $n$. Let $Q$ be orthogonal projection onto $f^\perp$, $C=QA|_{f^\perp}$, and $e=Qh$. In an orthonormal basis starting with $f$, the first column of $A$ is $(\lambda^2,0,\ldots)^t$. Thus $\|C\|^2\le\|A\|_F^2-\lambda^4<0.132^2$ eventually, by the strict limiting bound on $H-m^4$. Since $QAf=0$,

$$
 (R^2 I-C)e=Q(RI+T)(RI-T)h,\qquad
 \|e\|\le\frac{R+1}{R^2-0.132}\sqrt W<7\sqrt W
$$

with the non-strict version if $W=0$. The rational tests for the limiting values are strict. Since $J(h-e)$ is a left eigenvector and $\langle Jh,(T-RI)h\rangle=0$,

$$
 (\lambda-R)\langle J(h-e),h\rangle=-\langle Je,(T-RI)h\rangle .
$$

The code checks $56^2BW<D^2$, so the inner product on the left is at least $7D/8$. Passing to the limit yields $|\lambda-R|\le8W/D$. This step uses the reflected residual, with no variational principle for a nonsymmetric matrix.

## A three-dimensional trial space

We need the subleading terms of the ring probability. Write

$$c=0.622436055683209,\qquad \beta=x+iy=-0.047799128135385+0.176602847112780i.$$

Use a second, smaller set of trial polynomials, independently of the degree-48 enclosure. Take a degree-16 iterate $h_0$ as an approximate positive eigenfunction. Subtract two earlier iterates after matching their inner products against $Jh_0$ to high precision. This removes most of the leading component. Call the rescaled difference $u$ and put $a=Tu-xu$, $b=yu$. The candidate columns form $V=[h_0,a,b]$, with $h_0$ also rescaled as in the code. The complex column $z=a+ib$ is designed to approximate an eigenvector at $\beta$. The choices and rounded coefficients need no accuracy assumption.

Use the real matrix $L$ specified by
$$VL=[c h_0,\ xa-yb,\ ya+xb].$$
Thus $L$ is normal with eigenvalues $c,\beta,\bar\beta$. The list in the program stores the columns of $L$ as rows. Evaluate $TV$ exactly and compute $A^*V=JT^2JV$ by two more polynomial integrations per reflected column. With $G=V^*V$ and $B_0=(A^*V)^*(A^*V)$ the rational checks give

$$
\det G>0,\quad \operatorname{tr}G<1.1^2,\quad \operatorname{tr}G^{-1}<4.1^2,\quad
\|z\|>0.9,\quad \|TV-VL\|_F<10^{-14},\quad
H-\operatorname{tr}(G^{-1}B_0)<0.011^2 .
$$

These inequalities hold on all sufficiently fine midpoint grids, replacing $H$ by $\|A_n\|_F^2$. Indeed every Gram entry converges by the same uniform piecewise quadrature as above. The first transfer of a bounded piecewise polynomial with a possible jump on the diagonal $x+y=1$ is continuous by dominated convergence in the integration variable. Further transfers use the sup-norm contraction and ordinary uniform quadrature on continuous functions.

In the next two sections work on such finite grids, dropping subscripts. Use the operator norm unless marked $F$. The Gram determinant ensures full rank. Set $V^+=G^{-1}V^*$ and $P=VV^+$, the orthogonal projection onto $S=\operatorname{ran}V$. We have $\|V\|<1.1$, $\|V^+\|<4.1$ from the traces. Since $\|PA\|_F^2=\operatorname{tr}(G^{-1}B_0)$,

$$\|(I-P)A\|_F<0.011,\qquad \|A\|_F<0.41.$$

## Certifying the three modes

Correct the action on the trial space by setting
$$A_0=A-(AV-VL^2)V^+.$$
Then $A_0 V=VL^2$. Factoring the residual as $T(TV-VL)+(TV-VL)L$ gives
$\|A_0-A\|<(1+0.63)10^{-14}\cdot4.1<\eta=10^{-13}$.

Take the three circles of radius $r=0.009$ about $c^2,\beta^2,\bar\beta^2$. They are disjoint, since $0.033<|\beta|^2<0.034$, $-4xy>3r$ and $c>0.62$. In $S\oplus S^\perp$ the matrix $A_0$ is block upper triangular. The top block is similar to $L^2$ via $V$, so its resolvent norm on the circles is at most $1.1\cdot4.1/r<600$. The bottom block is the compression of $A$ to $S^\perp$ of norm less than $0.011$. Its resolvent norm is below $1/(0.033-r-0.011)<80$. The upper-right block is unchanged from $A$, of norm below $0.41$. Block inversion therefore bounds the full resolvent by

$$600+80+0.41\cdot600\cdot80<M_0=21000.$$

The Neumann series bounds the resolvent along the interpolation from $A_0$ to $A$ by $M_0/(1-\eta M_0)$. For clarity, the integral of the resolvent over a positively oriented circle divided by $2\pi i$ projects onto the generalized eigenspaces inside, as follows by integrating the Jordan blocks. Its trace is the integer rank, constant along the interpolation by continuity. There is exactly one eigenvalue counted with multiplicity inside each circle for $A_0$, hence also for $A$. The respective projections satisfy

$$
\|\Pi\|\le r M_0/(1-\eta M_0)<190,\qquad
\|\Pi-\Pi_0\|\le r\eta M_0^2/(1-\eta M_0)<5\cdot10^{-7}=:\delta
$$

by the resolvent identity. The first circle contains $\lambda_n^2$ for large $n$ by the leading enclosure. On the second circle's eigenspace, $T$ acts by some scalar $\gamma_n$ because it commutes with $A=T^2$ and hence with $\Pi$. The sign of this square root matters. Here $\Pi_0z=z$, and $\|(T-\beta I)z\|<1.5\cdot10^{-14}$ by the real column residual. Thus

$$
|\gamma_n-\beta|\le\frac{\|\Pi\|\|(T-\beta I)z\|}{(1-\delta)\|z\|}<4\cdot10^{-12}.
$$

Reality gives the conjugate mode on the third circle.

## Trace remainder and the worst size

Let $E$ be the sum of the three exact eigenspaces, and $P_E$ its **orthogonal** projection. The three $\Pi_0$ sum to the identity on $S$, and the three corresponding $\Pi$ have range in $E$. Hence $\|(I-P_E)P\|\le3\delta$ by comparing their sums on $S$. We get

$$
\|(I-P_E)A\|_F
\le\|(I-P)A\|_F+3\delta\|A\|_F
<0.011+3\delta\cdot0.41<(0.169\,\lambda)^2.
$$

Here $\lambda$ is the limiting root, using its certified lower endpoint. Schur triangularize $T$ with its invariant space $E$ first. The remaining diagonal entries of $A$ are the squares of the remaining eigenvalues of $T$, so the sum of fourth powers of their moduli is bounded by the square of the last Frobenius estimate. By monotonicity of sequence norms their $N$th powers have absolute sum at most $(0.169\,\lambda)^N$ for $N\ge4$.

Choose a convergent subsequence of $\gamma_n$ with limit $\gamma$. The same subsequence works for every fixed $N$. In fact $\gamma$ is an eigenvalue of the continuous transfer. Normalize the corresponding complex grid eigenvectors to maximum modulus one. Extend them by the grid average against $K$ divided by $\gamma_n^2$, just as for the positive mode. Since $|\gamma_n|$ stays bounded away from zero, these extensions are uniformly bounded and equicontinuous. A further subsequence converges uniformly to a continuous function of maximum modulus one. The one-step eigen-equation passes to the limit at any point by approaching it with grid points, using uniform convergence and ordinary quadrature for the continuous limit. Taking limits of the traces and dividing by $\lambda^N$ gives the asserted correction with $0.169<|\gamma/\lambda|<0.294$. In particular $p_N^{1/N}\to\lambda$. For $N\ge6$,

$$b_N\le(2\cdot0.294^6+0.169^6)^{1/6}<0.333$$

by the same norm monotonicity. At $N=3$ use $p_3=1/4$. For $N=4,5$, the script evaluates $2\operatorname{Re}((\beta/c)^N)$ exactly. Both ratios have modulus below one and $|\gamma/\lambda-\beta/c|<10^{-10}$, so add an error of $2N\,10^{-10}+0.169^N$ in either direction by telescoping powers. This gives $|d_4|<0.333^4$ and $-0.338^5<d_5<-0.333^5$, proving uniqueness.

Finally, put $\theta=\arg\gamma$. Since $\gamma$ is nonreal, the Cesàro means of $\cos(N\theta)$ and $\cos^2(N\theta)$ are zero and $1/2$ respectively by geometric summation. The cosine exceeds $1/4$ infinitely often and is below $-1/4$ infinitely often. For example, if it were eventually in $[-1/4,1]$, the inequality $t^2\le3t/4+1/4$ there would contradict the second mean. Apply the same reasoning to its negative. On both subsequences the main oscillation dominates the remainder exponentially. This proves both the sign statement and the claimed limsup.

## Sources

The polynomial method builds on [PR 37](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/37) and [PR 216](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/216) at 4b1ac5c9dcb17ed0da2dabf2aa347aac865c7398, via [PR 341](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/341). For background on the random model see [Hwang et al.](https://arxiv.org/abs/1708.06556). The proof above uses only the cyclic integral and finite matrices.


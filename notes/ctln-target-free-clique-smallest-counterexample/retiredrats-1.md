# Sublinear upper bound for the unrestricted CTLN stability threshold

A supplementary mathematical note on [the CTLN problem](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample). The scope here is the growth question in [Liu, Section 5, p. 11](https://arxiv.org/pdf/2612.00072#page=11). The original two finite or fixed-parameter questions have candidate answers elsewhere. This note gives no new certified interval for either.

## Result and context

For a directed loopless graph on $n$ vertices write $N_{ij}=1$ if $i\ne j$ and $j\to i$ is missing, and $N_{ij}=0$ otherwise. Take legal parameters $\delta>0$, $0<\varepsilon<\delta/(1+\delta)$ and positive drive. Put $q=\delta(1-\varepsilon)/\varepsilon$. Let $q^*(n)$ be the supremum of $q$ for which a nonclique on exactly $n$ vertices admits a globally nondegenerate CTLN with a linearly stable full-support equilibrium, giving an empty class value one. This is the convention of [Liu, Section 1](https://arxiv.org/pdf/2612.00072#page=2).

**Theorem.** For every $\kappa>0$, for all sufficiently large $n$ depending only on $\kappa$, no such equilibrium exists at $q\ge\kappa n$, even if global nondegeneracy is dropped. In particular,
$$
q^*(n)=o(n).
$$

Section 5 below records the quantitative bound $q^*(n)=O(n/\log\log\log n)$ for sufficiently large $n$. The iterated logarithm makes this estimate primarily asymptotic.

[Geneson](https://arxiv.org/pdf/2607.21396) proved the sufficient threshold $q\ge n-2-(n-3)\varepsilon/2$. Liu proved divergence and later [a squared-logarithm lower bound](https://arxiv.org/abs/2612.31900). [PR 1259](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1259), desk #15861, proposes square-root lower growth and a square-root upper bound under equal activity. Desk notes [#19519 and #19632](https://lefttosolve.com/api/desk/board?problem=ctln-target-free-clique-smallest-counterexample&since=19518) give further spectral estimates under arithmetic hypotheses on a common factor. The argument below uses the same missing-matrix convention and works for all real legal parameters. There is no degree bound, symmetry or common-factor assumption. The sharp order remains open.

We use standard Perron–Frobenius, unitary Schur triangularization, Gauss–Lucas and Rouché. The arithmetic input is the integrality of a pair of characteristic coefficient lists. The spectral estimates and the use of these lists are proved below.

## 1. Reduction

Suppose to the contrary that $n\to\infty$ along examples with $q\ge\kappa n$ for fixed $0<\kappa<1$. Use $J=\mathbf1\mathbf1^T$ and
$$
t=1+\delta/\varepsilon,\quad h=1/t,\quad c=(1-\varepsilon)/(\varepsilon+\delta),\quad
A=N+cJ.
$$
The active coefficient matrix is $I-W=(\varepsilon+\delta)(hI+A)$. Thus every eigenvalue of $A$ has real part greater than $-h$. Also
$$
q=(t-1)c/(c+h)<t,\qquad h<1/(\kappa n).
$$
Full support gives $(N+hI)x=b\mathbf1$ for some $x>0$ and $b>0$, by moving the $J$ term to the right. If column $j$ of $N$ contains a one, then $x_j<b$, whereas an empty row $j$ would force $x_j=b/h>b$. Hence every nonzero column has a nonzero corresponding row. Following successive ones from a nonempty row produces a directed cycle because $N\ne0$. Consequently $\rho(N)\ge1$.

Let $m$ be the number of ones in $N$. Write $\lambda=nc+D$ for the Perron eigenvalue of $A$, and $\mu_1,\ldots,\mu_p$ for the other **nonzero** eigenvalues with algebraic multiplicities. Then $\lambda\ge1$ and $D>0$ by strict comparison with $cJ$. In fact for a positive Perron vector $u$ with sum $n$ one has $\lambda u_i\ge nc$, so $nD=\mathbf1^T Nu\ge mnc/\lambda$. Also $\sum\mu_i=-D$ and $p\le\operatorname{rank}N\le m$. It follows that
$$
D<ph,\qquad
Dt\ \ge\ \frac{mc t}{nc+D}\ \ge\ \frac mn\frac{ct}{c+h}\ >\ \frac{mq}{n}\ \ge\ \kappa m.
\tag{1}
$$
In particular $p>\kappa m$, $m<n/\kappa$, $D\ge1/(3n)$ for large $n$. For the last bound, if $D<1/2$ then $nc=\lambda-D\ge1/2$ so $D\ge(m/n)nc/\lambda\ge1/(2n)$.

We can suppose $m\to\infty$. Otherwise pass to a bounded subsequence on which relabeling gives $N=M\oplus0_{n-a}$ with $M$ fixed of order $a$. Then $D=O(1/n)$ and $nc\ge1/2$. On the span of the first $a$ coordinates and the normalized remaining constant vector, $A$ acts as $M\oplus0+c vv^T$, with $v=(1,\dots,1,\sqrt{n-a})^T$. Its characteristic polynomial divided by $nc$ is
$$
\det(zI-M)\left(\frac{z}{nc}-\frac{n-a}{n}\right)
-\frac{z}{n}\mathbf1^T\operatorname{adj}(zI-M)\mathbf1.
$$
Take a subsequence with $1/(nc)\to b_0$. The limit is $(b_0z-1)\det(zI-M)$. Since $M$ has trace zero and Perron root at least one, the limit has a zero in the open left half-plane. Rouché gives zeros there bounded away from the imaginary axis, contradicting stability.

## 2. Small mean modulus without a degree bound

We show
$$
S:=\sum_{i=1}^p|\mu_i|=o(m).
\tag{2}
$$
Write $P$ for the orthogonal projection off the right Perron vector. Then $B=PAP$ has the spectrum of $A$ with $\lambda$ replaced by zero, by triangular blocking with the Perron line first. Moreover,
$$
\operatorname{rank}(B-N)\le3,\qquad \|B-N\|_F\le3\sqrt m.
$$
Indeed $PNP-N$ is a sum of two rank-one terms of Frobenius norm at most $\sqrt m$ each. For a unit Perron vector the sine of its angle with the constants is at most $\sqrt m/\lambda$, by projecting the eigenvector equation off the constants. Thus $\|cPJP\|_F\le nc\min(1,m/\lambda^2)\le\sqrt m$.

Here are two elementary matrix estimates. Use $\langle X,Y\rangle=\operatorname{Re}\operatorname{tr}(X^*Y)$, and write $\|X\|_4=(\operatorname{tr}((X^*X)^2))^{1/4}$ for the Schatten norm. Let $U(X)$ retain entries strictly above the diagonal and let $L(X)$ retain those strictly below. Put $\mathcal S=U-L$. If $C=U(X)$, then $C^*C$ and $C^*X$ coincide on and above the diagonal. Consequently
$$
\|C\|_4^4\le2\|C^*X\|_F^2\le2\|C\|_4^2\|X\|_4^2.
$$
The second inequality is Cauchy–Schwarz for $CC^*$ and $XX^*$. Applying the same estimate to the lower half shows $\|\mathcal S X\|_4\le2\sqrt2\|X\|_4$. Also, for $\operatorname{rank}E\le r$,
$$
|\langle X,E\rangle|\le r^{1/4}\|X\|_4\|E\|_F.
\tag{3}
$$
Indeed project the columns of $X$ onto the range of $E$ and use Cauchy–Schwarz on $XX^*$ against that projection.

Fix a large integer $s\ge2$. Give vertex $i$ degree equal to its row sum plus its column sum in $N$. Choose $s$ consecutive disjoint bands $(a,a^8]$, starting with $a=s$ and using the previous upper endpoint as the next lower endpoint. In at least one band the sum of the degrees is at most $2m/s$. Use this band. Its $a$ can depend on $n$, but is bounded in terms of $s$ alone.

Split $N=N_0+N_1+N_2$. Put all ones incident to a vertex of degree greater than $a^8$ in $N_2$, and from the remainder put those touching the chosen band in $N_1$. The rest form $N_0$. Set $E=N_2+B-N$. We have $B=N_0+N_1+E$ and
$$
\|N_0\|_{\rm op}\le a,\quad \|N_0\|_F\le\sqrt m,\quad
\|N_1\|_F\le\sqrt{2m/s},\quad
\|E\|_F\le4\sqrt m,\quad \operatorname{rank}E\le r:=3+4m/a^8.
$$
The operator bound follows from both maximum sums. The high-degree vertices cover $N_2$ by their rows and columns.

Use one unitary basis making $B$ upper triangular. In this basis write $B=H+K$ with Hermitian $H$ and skew-Hermitian $K$, and use subscripts $0,1,E$ for the corresponding decompositions of $N_0,N_1,E$. Write $D_0(X)$ for the diagonal part and $X^\circ=X-D_0(X)$. Upper triangularity says $K^\circ=\mathcal S H$. The diagonal of $H$ has absolute sum at most $2ph$ since the negative real parts each have magnitude less than $h$ and the total sum is $-D$. Hence
$$
\|D_0(H_0)\|_F^2
=\langle D_0(H_0),H-H_1-H_E\rangle
\le2aph+C m/\sqrt s+C m^{3/4}a^{1/2}r^{1/4}.
\tag{4}
$$
Here and below $C$ is absolute. For the middle term use Frobenius Cauchy–Schwarz. For the last term use (3), since $H_E$ has rank at most $2r$ and every matrix with operator norm at most $a$ and Frobenius norm at most $\sqrt m$ has fourth norm at most $a^{1/2}m^{1/4}$.

Next put $X=\mathcal S H_0$ and $Y=K_0^\circ$. We have
$$
\begin{aligned}
\|H_0^\circ\|_F^2-\|K_0^\circ\|_F^2
&=\langle X+Y,X-Y\rangle,\\
X-Y&=K_1^\circ+K_E^\circ-\mathcal S H_1-\mathcal S H_E.
\end{aligned}
$$
The terms indexed by $1$ contribute at most $Cm/\sqrt s$ in absolute value. For the other two pairings use (3) with $X+Y$ against $K_E$ and $\mathcal S(X+Y)$ against $H_E$. This uses that $X+Y$ has zero diagonal and $\mathcal S$ is self-adjoint for the matrix inner product. Both test matrices have fourth norm at most $C a^{1/2}m^{1/4}$ by the estimates above. Thus
$$
\big|\|H_0^\circ\|_F^2-\|K_0^\circ\|_F^2\big|
\le Cm/\sqrt s+C m^{3/4}a^{1/2}r^{1/4}.
$$
Since $\|H_0\|_F^2-\|K_0\|_F^2=\operatorname{tr}(N_0^2)\ge0$, (4) gives
$$
\|D_0(K_0)\|_F^2\le2aph+Cm/\sqrt s+C m^{3/4}a^{1/2}r^{1/4}.
$$
Divide by $m$, first let $n$ tend to infinity at fixed $s$, then let $s\to\infty$. The right side after division has upper limit at most $C/\sqrt s+C/s^{3/2}$ at the first stage. On the $p$ positions of the nonzero eigenvalues, the sum of the absolute imaginary parts is at most
$$
\sqrt p\big(\|D_0(K_0)\|_F+\sqrt{2m/s}\big)+\sqrt{2r}\,4\sqrt m.
$$
For the last term the absolute diagonal sum is bounded by the nuclear norm, then by rank and Frobenius norm. The same two limits give $o(m)$. The absolute real-part sum is at most $2ph=o(m)$, proving (2).

## 3. Integrality prevents unrestricted cancellation

Form the polynomials
$$
G(z)=\prod_{i=1}^p(z-\mu_i)=\sum_{\ell=0}^p g_\ell z^{p-\ell},
\qquad
\det(zI-A)=z^{n-p-1}(z-\lambda)G(z)=\sum_{j=0}^n b_j z^{n-j}.
$$
In particular $g_0=1$, $g_p\ne0$, and $b_j=g_j-\lambda g_{j-1}$, with missing coefficients set to zero. Define $L=\lceil\kappa m/1000\rceil$. We claim
$$
|g_\ell|\le \exp(O(m))\,|g_p|\qquad (L\le\ell\le p).
\tag{5}
$$
Constants may depend on $\kappa$. First, for every fixed $C>0$, eventually
$$
\max_{j\ge L}|b_j|/(1+\lambda)\le e^{-Cm}.
\tag{6}
$$
Indeed $|g_j|\le S^j/j!\le(eS/j)^j$ for $j\ge1$, and $S=o(m)$. This applies also to $g_{j-1}$ throughout that range.

By multilinearity and the rank of $J$, $b_j=v_j+c w_j$ for integers $v_j,w_j$ independent of $c$. Here $v_j$ is the signed sum of the principal minors of order $j$ in $N$. If row $i$ has $d_i$ ones, Hadamard gives
$$
|v_j|\le\prod_i(1+\sqrt{d_i})\le2^m,\qquad |w_j|\le n\sqrt{j}\,2^m\quad(j\ge1).
$$
For $w_j$ choose one row made of ones in the selected minor and use the same estimate on the remaining rows. We also have
$$
w_j=-n v_{j-1}+O(e^{4m})\qquad (1\le j\le\min(n,m+1)).
\tag{7}
$$
Indeed at most $2m$ indices touch a one of $N$. Each isolated index as the chosen row contributes precisely $-v_{j-1}$ by expansion in its column. Each remaining choice has contribution bounded by $\sqrt j\,2^m$.

If $n\le e^{10m}$, all numbers $v_j,w_j$ are at most $e^{O(m)}$ in absolute value. Any two vectors $(v_j,w_j)$, $(v_k,w_k)$ with $j,k\ge L$ have integer determinant zero. To see this, for $c\le1$ express that determinant as $b_j w_k-b_k w_j$, using $\lambda\le nc+\sqrt m$. For $c>1$ use $(v_j b_k-v_k b_j)/c$ and $\lambda/c\le n+\sqrt m$. Either expression tends to zero by (6). Since $b_{p+1}=-\lambda g_p\ne0$, proportionality and an integer coordinate of magnitude at least one in its vector give
$$
|b_j|\le e^{O(m)}|b_{p+1}|\quad(j\ge L).
\tag{8}
$$

If $n>e^{10m}$, (1) yields $D\le m/(\kappa n)=o(1)$, hence $nc\ge1/2$. Let $i$ be the largest index with $v_i\ne0$. Then $i\le m$, and $|b_{i+1}|=c|w_{i+1}|\ge cn/2$ by (7). Since $\lambda=nc+D$ and $D=o(1)$, this gives $|b_{i+1}|/(1+\lambda)\ge1/8$ eventually. Thus $i+1<L$ by (6). For $L\le j\le p+1$ we now have $v_j=v_{j-1}=0$, and (7) bounds the integers $w_j$ by $e^{O(m)}$. This proves (8) again, since $w_{p+1}\ne0$.

Finally, iterating $g_\ell=(g_{\ell+1}-b_{\ell+1})/\lambda$ gives $g_\ell=-\sum_{j=\ell+1}^{p+1} b_j/\lambda^{j-\ell}$. Each term removes at least one factor $\lambda$ from (8), so $\lambda\ge1$ proves (5).

## 4. Two incompatible consequences of stability

**First,** $|g_p|<n^{-p/4}$ for all sufficiently large members of the sequence. To prove this, suppose the opposite on a subsequence and put
$$
F(z)=\prod_i(z+\mu_i+2h)=(-1)^pG(-z-2h).
$$
The linear factors for real roots and paired quadratic factors for conjugates have positive coefficients. Also $F(0)\ge |g_p|$ because $|\mu_i+2h|^2-|\mu_i|^2=4h(\Re\mu_i+h)>0$.

At least $3p/4$ roots satisfy $|\mu_i+2h|\le a:=4(S/p+2h)=o(1)$. Choose whole real or conjugate groups among them of total size $k$ with $p/2\le k\le p/2+2$. Selecting their highest powers in $F(z)/F(0)$ gives
$$
[z^k]F(z)/F(0)\ge a^{-k}.
$$
This exceeds $e^{Cm}$ eventually for every fixed $C$, since $p>\kappa m$. On the other hand, in the shifted expansion of $G$, indices $\ell\ge L$ contribute in absolute value at most $e^{O(m)}$ after normalization by (5) and the binomial theorem. The indices $\ell<L$ have $|g_\ell|\le e^S$, and their powers of $2h$ have exponent $p-\ell-k\ge p/3$ eventually. Their total normalized contribution is at most
$$
(p+1)2^p e^S(2/(\kappa n))^{p/3} n^{p/4}\le e^{O(m)}.
$$
This contradiction proves the first consequence.

**Second,** the derivative of $G$ of order $p-d$, made monic, where $d=\lfloor p/32\rfloor$, has every root in $\Re z>-h$ by Gauss–Lucas. Its root sum is $-dD/p$. The coefficient of $z^{d-\ell}$ is $g_\ell\binom{d}{\ell}/\binom{p}{\ell}$. Drop all terms with $\ell\ge L$ to obtain a monic polynomial $T$ with at most $L-1$ nonzero roots counted with multiplicity. On the unit disk the dropped sum is bounded by $e^{O(m)}n^{-p/4}$ by (5) and the first consequence.

Choose a radius $r_0$ in $[D/(8p),D/(4p)]$ at distance at least $D/(100pd)$ from all $d$ root moduli of $T$. The excluded intervals have total length less than $D/(8p)$. On this circle, which lies in the unit disk,
$$
|T(z)|\ge(D/(100pd))^d\ge(300 n^3)^{-d}>e^{O(m)}n^{-p/4}
$$
for large $n$, using $D\ge1/(3n)$, $d\le p/32$ and $m<p/\kappa$. Rouché leaves at most $L-1$ derivative roots outside the circle. Their real parts exceed $-h$, and all other roots have real part at least $-D/(4p)$. Consequently
$$
\frac{dD}{p}\le \frac{dD}{4p}+(L-1)h
<\frac{dD}{4p}+\frac D{1000},
$$
by (1). This is impossible for $d\ge p/40$. The contradiction proves the theorem.

## 5. Quantitative version

Here are details keeping track of the rate. All logarithms are natural. For large $n$ put $B_*=\log\log\log n$, $Q=10^7$, and allow $\kappa=Q/B_*$, eventually less than one. We show that the same contradiction holds for $q\ge\kappa n$. This is an asymptotic estimate, with no specified finite onset.

First, a separate estimate for sparse graphs. Let $R$ be the maximum column sum of $N$. Multiplying the equation for the normalized Perron vector by $\mathbf1^T N$ yields
$
(nc+D)nD=nc m+\mathbf1^TN^2u\le nc m+RnD.
$
Hence $c(nD-m)\le D(R-D)$. Since $\operatorname{tr}(A^2)=n^2c^2+2cm+\operatorname{tr}(N^2)$,
$
\sum_i|\mu_i|^2
=2\sum_i(\Re\mu_i)^2-\operatorname{tr}(A^2)+\lambda^2
\le 8p^2 h^2+2m p h .
$
Thus $S/m\le\sqrt{8m h^2+2m h}$. In particular if $n>e^{10m}$, then $S=o(1)$ and $D=o(1)$. With $i$ the largest index where $v_i\ne0$, we have $i\ge2$ by the positive Perron root of $N$ and zero trace. The proof of (7) gives the explicit error $2m(1+\sqrt j)2^m$ for $w_j+n v_{j-1}$. At $j=i+1$ it is $o(n)$ even for bounded $m$. Therefore $|b_{i+1}|/(1+\lambda)\ge1/8$ eventually, contradicting $|g_i|+|g_{i+1}|=o(1)$. We can restrict to $n\le e^{10m}$. Now $m\ge(\log n)/10$, $p\ge\kappa m\to\infty$, and $p\log n/m\to\infty$.

For $m\ge\sqrt n$, in Section 2 take $s=\lfloor (\log\log n)/(3\log8)\rfloor$. Then $a\le s^{8^s}\le n^{1/100}$ eventually. In the estimate for $\|D_0(K_0)\|_F^2/m$, the first term is at most $2ah$ and the last is at most $C(a^{1/2}m^{-1/4}+a^{-3/2})$. Hence $S/m=O(s^{-1/4})$. For $m<\sqrt n$ the sparse estimate gives the same bound. In both cases
$
S/m=O(e^{-B_*/4}).
$

Consequently $eS/j\le e^{-B_*/8}$ for $j\ge L-1\ge\kappa m/2000$ eventually. The left side of (6) is at most $e^{-Qm/16000}=e^{-625m}$. This single exponential suffices: $|v_j|,|w_j|\le e^{12m}$ for all relevant indices $j\le p+1$, and $(1+\lambda)/\max(1,c)\le e^{11m}$. The integer determinant argument gives (8) with multiplier $e^{12m}$ and (5) with $e^{14m}$.

In Section 4 the small-modulus cutoff $4(S/p+2h)$ is at most $e^{-B_*/8}$ eventually. Thus the selected normalized coefficient is at least $e^{Qm/16}$. The opposite bound from (5) is at most $e^{20m}$ for large $n$, since $2h\le n^{-9/10}$ and $(2h)^{p/3}n^{p/4}\le1$. Finally the derivative argument still applies because $p\log n/m\to\infty$ and $L-1<\kappa m/1000<Dt/1000$. This proves $q^*(n)=O(n/\log\log\log n)$.

## Provenance

The problem and notation are from the linked brief and Liu. The comparison with the uniform and common-factor approaches uses #15861, #19519 and #19632. No estimate from those approaches is required for the proof. The two questions in the brief should be evaluated under their separate verification contracts. This supplementary argument is for mathematical review, with no new graph certificate or Lean proof claimed.

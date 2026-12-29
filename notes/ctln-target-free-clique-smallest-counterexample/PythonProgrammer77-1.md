# Upper and lower bounds for CTLN stability thresholds

This is a supplementary result for the asymptotic problem in [Liu, §5](https://arxiv.org/pdf/2612.00072#page=11) associated with [the CTLN question](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample). The two finite checks in the brief have separate submissions. This note concerns large networks.

Take a common drive $\theta>0$ and dynamics $\dot x=-x+[Wx+\theta\mathbf1]_+$ with componentwise positive part. The diagonal of $W$ vanishes. Off diagonal $W_{ij}=-1+\varepsilon$ on edges $j\to i$ and $-1-\delta$ otherwise, with $\delta>0$ and $0<\varepsilon<\delta/(1+\delta)$. Full support means $x_i>0$ for all $i$. Liu considers the supremum $q^*(n)$ of the quantity below over stable full-support nonclique examples on $n$ vertices with global nondegeneracy, assigning one to an empty class.

**Theorem.** On a loopless nonclique with $n$ vertices, any linearly stable full-support equilibrium satisfies

$$
q=\frac{\delta(1-\varepsilon)}{\varepsilon}
=O\left(\frac{n}{\sqrt{\log\log n}}\right).
$$

This holds without any arithmetic condition on the parameters, global nondegeneracy, or equality of the activities. In particular the same upper bound holds for $q^*(n)$. All logs are natural. The exact order is open.

[PR 1259](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1259) proposes a lower bound of order $\sqrt n$ and a matching upper bound for equal activity. I build on the unrestricted argument of [PR 1366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1366), in particular the triangular projection and the final polynomial comparison. This version strengthens my earlier exponent $1/8$. The key changes are to choose two adjacent low-mass bands, estimate a quadratic sum plus a small absolute sum, and compare integer coefficient pairs in two stages. A gap between non-proportional pairs becomes a whole interval of zero coefficients.

Sections 6–7 give additional bounds. Rational rank-one parameters of polynomial height allow $O(n/\log\log n)$. For equal activity, the Schur–Siegel–Smyth trace constant improves the upper coefficient of $\sqrt n$ in desk note 19519. An extension covers some unequal-activity networks and bounds the widths of exceptional parameter intervals.

**Lower bound.** Sections 8–10 build on the binary realization of [PR 1259](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1259). The construction with pendant edges in Section 10 gives

$$
\liminf_{n\to\infty} \frac{q^*(n)}{\sqrt n}\ge
\liminf_{n\to\infty} \frac{q_{\rm u}(n)}{\sqrt n}\ge 1/\sqrt2,
$$

where $q_{\rm u}$ imposes equal activity. The construction uses an integer polynomial chosen by approximating a logarithm. With a fixed-point-free automorphism as well, the lower coefficient is at least $1/2$.

Section 11 gives the same bounds on the asymptotic coefficients as for equal activity for a class with unequal activities. It suffices that the counts of missing walks of length two be an affine function of the missing degrees. No restriction on the real parameters is needed.

Section 12 uses the number of length-two walks of the missing graph to get $q=O_\eta(n/\log n)$ if this count is at most $n^{2-\eta}$ for fixed $\eta>0$. This applies to arbitrary real parameters. In particular it holds if the activity ratio is at most $n^{1-\eta}$.

Section 13 proves square-root growth with $c=1$ in the class having at least $n$ missing edges and at most $2\sqrt n$ missing two-step walks per missing edge on average. It gives bounds for other rational and irrational parameters, including a lower bound on the number of nonzero eigenvalues.

Section 14 proves that the Section 7 constant is exactly sharp if the missing matrix may instead be nonnegative rational with integral characteristic polynomial and positive constant integer row sum. The binary realization question remains open.

Section 15 uses a log determinant averaged over a real interval. For bounded numbers of occupied dyadic scales of missing input counts **or** missing output counts it proves $q=O(n/\log n)$ even for arbitrary real parameters. For example with two occupied scales on one side and rational $c$ of polynomial height, $q=O(n^{3/4}(\log n)^{1/4})$. It imposes no activity regularity or upper bound on the number of two-step walks.

Section 16 gives a second proof of the general estimate (3). If every vertex subset has bounded average incident count of missing edges within it, the new method gives $q=O(n/\sqrt{\log n})$ for real parameters and $q=O(n/\log n)$ for polynomial-height rational $c$. This includes arbitrarily many degree scales and does not require bounded maximum degree.

Section 17 removes the arithmetic assumption for a polynomial bound with few occupied dyadic degree scales. With $t$ the smaller number of occupied scales on the input and output sides, $q=O(n^{1-1/B})$ for $B=\max(512,32\cdot 2^t)$. Repeated differentiation and truncation reduce the degree faster than they reduce the magnitude of the trace.

Section 18 treats equitable groups of missing inputs or outputs with arbitrary real parameters. For three groups I obtain $O(n^{5/6}(\log n)^{1/3})$. More generally the exponent uses Fibonacci numbers. The square-root upper bound of Section 11 now applies also when the counts of missing output walks span at most two dimensions. A separate criterion using common integer factors gives the stronger logarithmic estimate of Section 16 for some real parameters.

Section 19 treats permutation symmetries. In the Cayley case, with $r$ reciprocal missing neighbors per vertex, it gives $(q+1)^2(r+2)<n-1$ for sufficiently large $q$. There are also orbit bounds extending to unequal activities and a necessary degree bound for all equal-activity networks.

## 1. Parameters and spectrum

Suppose the theorem fails. Along a sequence with $n\to\infty$, put $s=\log\log n$ and $\kappa=q/n$, so $\kappa\sqrt s\to\infty$. Write $N_{ij}=1$ if $i\ne j$ and $j\to i$ is missing and zero otherwise. Let $m$ count its ones and $J$ be all ones. Define

$$
h=\frac{\varepsilon}{\varepsilon+\delta},\quad
c=\frac{1-\varepsilon}{\varepsilon+\delta},\quad A=N+cJ.
$$

As $I-W=(\varepsilon+\delta)(hI+A)$, all eigenvalues of $A$ have real parts greater than $-h$. We have $q=(1/h-1)c/(c+h)$ and $h<(n\kappa)^{-1}$. The fixed point yields $(N+hI)x=b\mathbf1$ for some $x>0$ and $b>0$. A nonempty column $j$ implies $x_j<b$, so row $j$ cannot be empty. Starting with a one and following rows to columns therefore finds a cycle. In particular $\rho(N)\ge1$.

Write the Perron root of $A$ as $\lambda=nc+D\ge1$, and let $\mu_1,\ldots,\mu_p$ be all other nonzero eigenvalues with multiplicity. By strict Perron comparison $D>0$. Rank and trace give $p\le m$, $\sum\mu_i=-D$, $D<ph$. For a Perron vector $u$ of sum $n$, each $u_i\ge nc/\lambda$. Thus $nD=\mathbf1^T Nu\ge mnc/\lambda$. Using $p<n$ gives

$$
p>D/h\ge\frac{mc}{h(nc+D)}>\frac{mq}{n}=\kappa m,
\qquad m<n/\kappa. \tag{1}
$$

Also $D\ge1/(2n)$, since if $D<1/2$ then $nc/\lambda>1/2$.

Set $S=\sum |\mu_i|$. We first record a sparse estimate. For $R$ the largest column sum of $N$, multiplying $\lambda u=nc\mathbf1+Nu$ by $\mathbf1^TN$ gives $c(nD-m)\le D(R-D)$. Indeed $\mathbf1^TN^2u\le R nD$. The sum of the absolute real parts of the $\mu_i$ is at most $2ph$. Using $\operatorname{tr}A^2=n^2 c^2+2cm+\operatorname{tr}N^2$ gives

$$
\sum |\mu_i|^2\le 8p^2h^2+2DR,\qquad S/m\le \sqrt{8mh^2+2mh}. \tag{2}
$$


In particular $S/m\le n^{-1/5}$ eventually if $m<\sqrt n$.

## 2. A quadratic estimate with a small remainder

For $m\ge\sqrt n$ we claim a decomposition $\mu_j=y_j+z_j$ satisfying

$$
\sum_j|y_j|^2=O(m/s),\qquad \sum_j|z_j|=O(m/s^2). \tag{3}
$$

Use the orthogonal projection $P$ off $u$. Then $B=PAP$ has the spectrum of $A$ with $\lambda$ replaced by zero, by placing the Perron line first. The difference $B-N$ has rank at most three and Frobenius norm at most $3\sqrt m$. Indeed $PNP-N$ is the sum of two rank-one corrections of norm at most $\sqrt m$ each. The eigenvector equation projected off the constants bounds the sine of the angle to the constants by $\sqrt m/\lambda$, so $\|cPJP\|_F\le nc\min(1,m/\lambda^2)\le\sqrt m$.

Fix a unitary basis making $B$ upper triangular. In this basis denote the Hermitian and skew-Hermitian parts of $X$ by $H_X,K_X$, the diagonal by $D_0X$, and the off-diagonal part by $X^\circ$. Use the real Frobenius inner product. Write $\mathcal S$ for the strictly upper part minus the strictly lower part. Thus $K_B^\circ=\mathcal S H_B$. The map $\mathcal S$ is self-adjoint for that inner product and bounded by $2\sqrt2$ in Schatten 4-norm. For the latter, if $C$ is the strictly upper part of $X$, then $C^*C$ agrees with $C^*X$ on and above the diagonal. Hence $\|C\|_4^4\le2\|C^*X\|_F^2\le2\|C\|_4^2\|X\|_4^2$, and likewise below the diagonal. We also use

$$
|\langle L,E\rangle|\le r^{1/4}\|L\|_4\|E\|_F
\quad(\operatorname{rank}E\le r),
$$

by projecting $L$ onto the column space of $E$ and applying Cauchy–Schwarz to $LL^*$ and the projection.

In the vertex basis classify each one of $N$ by the larger of the two endpoint degrees, counting row plus column sums. Let $a_1=s$, $a_{i+1}=a_i^8$, $1\le i\le t=\lfloor s/(3\log8)\rfloor$. Then $a_{t+1}\le n^{1/100}$ eventually. Let $X_0$ retain entries of class at most $s$ and $X_i$ those in $(a_i,a_{i+1}]$. The $X_i$ are orthogonal for the Frobenius inner product in every unitary basis. For each $i\ge1$ put $L_i=\sum_{j<i}X_j$ and $E_i=B-L_i-X_i$. We have

$$
\|L_i\|_{op}\le a_i,\quad \|L_i\|_F\le\sqrt m,\quad
\|E_i\|_F\le4\sqrt m,\quad
\operatorname{rank}E_i\le r_i=3+4m/a_i^8.
$$

The first bound uses both maximum sums. The last follows by covering the entries of higher class with the rows and columns of at most $2m/a_i^8$ vertices.

For fixed $i$ abbreviate $L=L_i$, $Y=X_i$, $E=E_i$, $U=\mathcal S H_L+K_L^\circ$. The following two forms are real bilinear and bounded in absolute value by an absolute constant times the product of Frobenius norms.

$$
F_1(L,Y)=\langle D_0 H_L,H_Y\rangle,\qquad
F_2(L,Y)=\langle U,K_Y^\circ-\mathcal S H_Y\rangle.
$$

For $E$ in the second slot, both forms are bounded by $C m^{3/4}a_i^{1/2}r_i^{1/4}$. Indeed transfer $\mathcal S$ to $U$ in the second term of $F_2$, use that $U$ has zero diagonal, and apply the rank estimate to each part of $E$ of rank at most $2r_i$. Every first-slot test matrix has fourth norm $O(a_i^{1/2}m^{1/4})$ by the preceding bounds, including the diagonal projection by its operator and Frobenius bounds.

Now $\|D_0 H_L\|_F^2=\langle D_0H_L,H_B\rangle-F_1(L,Y)-F_1(L,E)$, where the first term is at most $2a_i ph$. Also

$$
\|H_L^\circ\|_F^2-\|K_L^\circ\|_F^2
=\langle U,\mathcal S H_L-K_L^\circ\rangle
=F_2(L,Y)+F_2(L,E).
$$

Since $\|H_L\|_F^2-\|K_L\|_F^2=\operatorname{tr}L^2\ge0$ by entrywise nonnegativity in the vertex basis, we get

$$
\|D_0 K_L\|_F^2
\le2a_i ph+\sum_{b=1}^2 |F_b(L_i,X_i)|+C m^{3/4}a_i^{1/2}r_i^{1/4}. \tag{4}
$$


For $i\ge2$ split $L_i=L_{i-1}+X_{i-1}$. The rank estimate used for $F_b(L_i,E_i)$ applies also to $F_b(L_{i-1},X_i)$, since $X_i$ has rank at most $4m/a_i$. Hence, for $b=1,2$,

$$
|F_b(L_i,X_i)|\le C m a_{i-1}^{-3/2}+C\|X_{i-1}\|_F\|X_i\|_F .
$$

There is an $i$ between 2 and $t$ with $\|X_{i-1}\|_F^2+\|X_i\|_F^2=O(m/s)$, since the sum is at most $2m$ over all these indices. In (4), $a_i ph/m\le a_i h$ and $a_i^{1/2}(r_i/m)^{1/4}=O(a_i^{1/2}m^{-1/4}+a_i^{-3/2})$. This gives $\|D_0K_{L_i}\|_F^2=O(m/s)$.

On the nonzero diagonal entries of the triangular matrix $B$, put the real parts and the diagonal of $K_{L_i+X_i}$ into $y$, and the diagonal of $K_{E_i}$ into $z$. The absolute sum of real parts is at most $2ph$, with $(ph)^2=o(m/s)$ in this range. The full absolute diagonal sum of $E_i$ is bounded by its nuclear norm, at most $\sqrt{r_i}\|E_i\|_F=O(m/s^2)$. This proves (3).

## 3. Coefficient estimates

Set $r=p+1$ and write

$$
\det(I-zA)=(1-\lambda z)\prod_{j=1}^p(1-\mu_j z)
=\sum_{i=0}^r b_i z^i,\qquad
b_i=v_i+cw_i,\qquad M_i=|b_i|/\lambda.
$$

Here $v_i,w_i$ are integers, expanding the principal minors using the rank-one perturbation. Use $v_i,w_i$ also for higher indices in the determinant polynomial with $c$ treated as an indeterminate, even if the actual coefficient is zero. Put $H_i=\max(1,|v_i|,|w_i|)$. For $1\le i\le m+1$,

$$
 H_i\le 2n(Cm/i)^{i/2}. \tag{5}
$$

In fact $|1+z|\le\exp(\Re z+|z|^2/2)$. Apply this to the eigenvalue factors in $\det(I-zT)$ for $T=N$ and $T=N+J/n$. Both have trace at most one and $\|T\|_F\le\sqrt m+1$. Since the sum of squared eigenvalue moduli is at most $\|T\|_F^2$, the modulus on $|z|=R$ is at most $\exp(R+2mR^2)$. Take $R=\sqrt{i/m}$ in Cauchy's estimate for $v_i$ and $v_i+w_i/n$ and subtract. Also $H_i\le n\exp(O(m))$ for every such $i$.

We can restrict to $n\le e^{10m}$. Otherwise (2) gives $S=o(1)$, $D=o(1)$. Let $i$ be maximal with $v_i\ne0$. The Perron root of $N$ and zero trace imply $2\le i\le m$. We have $w_{i+1}=-nv_i+O(e^{4m})$ with an error $o(n)$, also for bounded $m$. Indeed each isolated index chosen as the ones row contributes $-v_i$ upon expanding in its column. There are at most $2m$ other choices. Each is bounded in absolute value by $\sqrt{i+1}\prod_r(1+\sqrt{d_r})\le\sqrt{i+1}\,2^m$ using the row sums $d_r$ of $N$, and $|v_i|\le2^m$. Thus $|b_{i+1}|/\lambda\ge cn/(2\lambda)\ge1/4$ eventually. But this ratio is bounded above by $S^i/i!+S^{i+1}/(i+1)!$ by the product formula, a contradiction.


Put $L=\lceil\kappa m/10^8\rceil$. Now $L\to\infty$, $p>10^8(L-1)$ and $\kappa<1$. We will use the integer bound

$$
|v_i w_j-v_j w_i|\le(n+\sqrt m)(M_iH_j+M_jH_i). \tag{6}
$$

Indeed $\lambda\le nc+\sqrt m$ by the operator norm. For $c\le1$ replace $v$ by $b$ in the determinant. For $c>1$ replace $w$ by $b/c$. When the right side tends to zero, the two pairs are proportional in the sense of vanishing determinant. If $(v_j,w_j)\ne(0,0)$, using a nonzero coordinate of absolute value at least one gives $M_i\le H_i M_j$.

Our intermediate goal in both size ranges is

$$
 M_i\le n^{-p/110}\quad(10L\le i\le r). \tag{7}
$$

If $m<\sqrt n$, $M_j\le S^j/j!+S^{j-1}/(j-1)!$ implies $M_j\le n^{-j/6}$ for all $L\le j\le r$, by (2), $m/j\le10^8/\kappa$ and $L\to\infty$. Since $H_j\le\exp(O(m))$ and $L\log n/m\to\infty$, (6) gives proportionality for all indices at least $L$ up to $r$. Taking $j=r$ with $b_r\ne0$ proves (7).

Suppose henceforth $m\ge\sqrt n$. Define positive coefficients $a_i$ by

$$
 \sum_{i=0}^r a_i z^i=(1+(\lambda+h)z)\prod_{j=1}^p(1+(\mu_j+h)z),\qquad A_i=a_i/\lambda.
$$

All shifted real linear factors and quadratic factors from conjugate pairs have strictly positive coefficients. Let $P_d$ be the degree-$d$ coefficient omitting the Perron factor, without normalization. For a sufficiently large absolute $C_0$ put

$$
 U=\frac{C_0}{\sqrt{\kappa s}},\qquad V=\frac{C_0}{\sqrt\kappa}.
$$

We have $U\to0$, $UV\to0$, and

$$
 H_j\le V^j,\quad M_j\le U^j\quad (L\le j\le r),\qquad
 P_d\le U^d\quad (L\le d\le p). \tag{8}
$$

The first follows from (5) as $\log n=o(L)$. For the others, group the non-Perron factors into real and conjugate factors, either unshifted or shifted. Replace each coefficient of each group by its modulus. At $R>0$ the product is at most

$$
 \exp\left(C\left[(ph+m/s^2)R+(m/s)R^2\right]\right). \tag{9}
$$

To check this, the absolute linear terms sum to at most $3phR$. For a quadratic group with root parameter $\nu=\mu_j$ or $\mu_j+h$, its remaining logarithmic cost is bounded by $\log(1+|\nu|^2R^2)$. This is at most $2(|y_j|+h)^2R^2+2\sqrt2|z_j|R$, by splitting the square and using $\log(1+t^2)\le2t$ for $t\ge0$. Apply (3). For degree $d\ge L-1$, take $R=\sqrt{ds/m}$, so the exponent is $O(d)$, since $d/m\gg1/\sqrt s$ eventually. The coefficient is at most $(C\sqrt{m/(ds)})^d$. For $M_j$ use degrees $j,j-1$ and $\lambda\ge1$, enlarging $C_0$ to absorb the one-step loss uniformly since $L\gg\log s$. This proves (8). Taking $R=1$ gives

$$
 \sum_i(M_i+A_i)+\sum_d P_d\le\exp(O(m)).
$$

## 4. From short comparisons to a long interval

Shifting in both directions and taking absolute values gives

$$
 A_i\le\sum_{u\le i}\binom{r-u}{i-u}h^{i-u}M_u,\qquad
 M_k\le\sum_{j\le k}\binom{r-j}{k-j}h^{k-j} A_j. \tag{10}
$$

In each sum the multipliers total at most $\exp(rh)$ by comparison to $(rh)^d/d!$ for index difference $d$. For $d\ge L/(100\log s)$ each multiplier is at most $n^{-0.9d}$ eventually, since $(erh/d)^d$ bounds it and $r\le m+1$, $h<1/(n\kappa)$. All $\exp(O(m))$ factors below can be absorbed in $n^{o(L/\log s)}$.

For $1\le t<j$ write

$$
 A_j\le A_t P_{j-t}+A_{t+1}P_{j-t-1}. \tag{11}
$$

Indeed each term in the product for $a_j$ selects degrees from the grouped factors. Put the Perron factor first. Keep the initial factors through the first time the selected degree reaches or crosses $t$. This gives degree $t$ or $t+1$. The remaining positive degrees come only from non-Perron factors. Extending each selection by zero degrees, the two selections determine the original one by addition. Summing over all possible pairs of selections thus gives an upper bound by positivity.

Fix $10L\le k\le r$ and suppose $M_k>0$. We show two alternatives.

**Proportional pairs.** If all pairs with $\lceil k/4\rceil\le u\le k$ are proportional to $(v_k,w_k)$, then

$$
 M_k\le n^{-k/100}. \tag{12}
$$

Take $t=\lfloor k/3\rfloor$. For $i=t,t+1$ the terms $u<\lceil k/4\rceil$ in (10) contribute at most $n^{-k/20}$ eventually. In the others, $M_u\le H_u M_k$, hence

$$
 A_i\le n^{-k/20}+e^{rh}V^{0.34k} M_k.
$$

In the second sum in (10), $j<0.95k$ contributes at most $n^{-k/30}$ eventually. For the remaining $j$, (11) applies with both remaining degrees at least $0.60k$. Using (8) and summing the multipliers, the coefficient on $M_k$ on the right is at most $2e^{2rh}V^{0.34k}U^{0.60k}=o(1)$ since $UV\to0$ and $rh=o(k)$. The errors imply (12).

**A gap between pairs.** Otherwise there are two consecutive nonzero pairs in that interval, at $a<b$, with nonvanishing determinant. Indeed proportionality is transitive among nonzero pairs only. Necessarily

$$
 g=b-a> b/\log s\ge k/(4\log s).
$$

If this failed, (6) and (8) would bound the determinant by $2(n+\sqrt m)(U^{1-1/\log s}V)^b=o(1)$, since $U^{-1/\log s}=O(1)$ and $\log n=o(L)$. All pairs strictly between $a$ and $b$ vanish. Set $t=a+\lfloor g/2\rfloor$. In the first sum of (10) for $i=t,t+1$, nonzero terms have $u\le a$. Thus $A_i\le n^{-g/3}$ eventually. In the second sum the part $j< k-g/10$ is at most $n^{-g/15}$. For every other $j$ use (11) and $P_d\le e^{O(m)}$. As $m=o(g\log n)$, this gives $M_k\le n^{-g/20}$.

In both cases $M_k\le n^{-k/(100\log s)}$ for all sufficiently large $n$. Substituting this estimate and $H_j\le e^{O(m)}$ into (6) gives proportionality of **all** pairs with indices between $10L$ and $r$. Now use the proportional case again for $k=r$, since $r/4\ge10L$ and $b_r\ne0$. This gives (12) at the top degree. Comparing each pair to that top pair yields $M_i\le H_i M_r\le n^{-p/110}$ for $10L\le i\le r$, proving (7).

## 5. Contradiction from the derivative

Write $G(z)=\prod_{i=1}^p(z-\mu_i)=\sum_{i=0}^p g_i z^{p-i}$. From $b_j=g_j-\lambda g_{j-1}$ with out-of-range indices set to zero, backward substitution gives $|g_i|\le\sum_{j>i}M_j$ since $\lambda\ge1$. Thus $|g_i|\le n^{-p/120}$ for $i\ge 10L$ eventually, using $p\log n/m\to\infty$.

Take the derivative of order $p-d$ of $G$, made monic, for $d=\lfloor p/1000\rfloor$. By Gauss–Lucas its roots have real parts greater than $-h$. Their sum is $-dD/p$. Its coefficients are $g_i\binom{d}{i}/\binom{p}{i}$ for $0\le i\le d$. Delete all terms with $i\ge 10L$, leaving a monic polynomial $T$ with at most $10L-1$ nonzero roots. On the unit disk the discarded sum has modulus at most $(d+1)n^{-p/120}$.

Choose a radius in $[D/(8p),D/(4p)]$ at distance at least $D/(100pd)$ from every root modulus of $T$. The intervals excluded have total length at most $D/(50p)$. On the resulting circle, within the unit disk,

$$
 |T(z)|\ge (D/(100pd))^d\ge (200n^3)^{-d}>(d+1)n^{-p/120}
$$

eventually. Rouché therefore places at most $10L-1$ roots of the normalized derivative outside the circle. Bounding their real parts by stability and the others by the radius gives

$$
\frac{dD}{p}\le\frac{dD}{4p}+(10L-1)h
\le\frac{dD}{4p}+\frac D{10^6}
$$

by (1) and $10Lh\le D/10^6$ eventually. This contradicts $d\ge p/2000$ for large $n$. This proves the theorem.

## 6. A narrower range for the rank-one parameter

Here and in the next section put $u=c/(1+c)\in(0,1)$. This scalar is unrelated to the Perron vector used earlier. For each fixed graph the coefficients of
$$
(1-u)\det(XI-N-cJ)
$$
are affine integer polynomials in $u$, by the rank-one identity. There are absolute constants $K,\gamma>0$ such that, for all sufficiently large $n$, any example at
$$
q\ge K n/s,\qquad s=\log\log n
$$
must have $u$ in **a single graph-dependent interval** of length at most $\exp(-\gamma\sqrt n/s)$. Furthermore, along any sequence with rational $u$ of denominator $\exp(o(\sqrt n/s))$ we have $q=O(n/s)$, with no degree hypothesis. The latter conclusion also addresses exact cancellation at an interval center.

Here are details about the change of scale from Sections 1–5. Assume $\kappa\ge K/s$ with $K\ge1$. Now $h<s/n$. Sections 1–2 still give (1)–(4) with absolute constants. In particular $ph\le s$ and $a_i h\le n^{1/100}s/n$, sufficient for all real-part errors in the dense case. The exclusion of $n>e^{10m}$ in Section 3 still applies, since then $S,D=o(1)$ by (1)–(2).

In fact $m<\sqrt n$ is impossible. The sparse proof of (7) still works. We have $L\to\infty$, $m/L=O(s)$ and $L\log n/m\to\infty$. From $S/m\le n^{-1/5}$ and $m/j=O(s)$ the factorial bound still gives $M_j\le n^{-j/6}$ for $j\ge L$ through $r$. Thus (6) and $H_j\le\exp(O(m))$ again give proportionality and (7) by comparison with $r$. Section 5 uses only (7), $p\log n/m\to\infty$, $D/h>\kappa m$, $p>\kappa m$ and the elementary size and stability bounds, so its contradiction is unchanged.

For $m\ge\sqrt n$, Cauchy–Schwarz and (3) give
$$
S/p\le C\big((\kappa s)^{-1/2}+1/(\kappa s^2)\big)\le1/2
$$
by fixing $K$ large enough. The last nonzero coefficient in descending order of the displayed polynomial therefore has absolute value at most
$$
\frac{\lambda}{1+c}(S/p)^p\le(n+\sqrt m)2^{-p},\qquad p>K\sqrt n/s.
$$
Any nonzero evaluation at a rational point of denominator $b$ is at least $1/b$ in absolute value. This proves the rational statement. For arbitrary $u$, take the last coefficient which is nonzero **as a polynomial** in $u$. Either it vanishes at the given point or the same exponential smallness holds. A nonzero integer constant is impossible and a nonconstant affine integer polynomial has slope of absolute value at least one. This proves the interval assertion, shrinking $\gamma$ to absorb constants.

## 7. A square-root bound via the Schur–Siegel–Smyth trace constant

Let $\Lambda$ be the liminf of trace divided by degree for distinct totally positive algebraic integers. We obtain
$$
\limsup_{n\to\infty}\frac{q_{\rm u}(n)}{\sqrt n}\le\frac1{\sqrt\Lambda}
$$
for the equal-activity variant of PR 1259, with unrestricted real parameters. For example the bound $\Lambda\ge1.80203$ of [Orloski, Talebizadeh Sardari and Smith](https://arxiv.org/abs/2401.03252) gives a constant below $0.745$. This strengthens the $1/\sqrt{1.713}$ in desk note 19519. Any improvement to the trace lower bound transfers directly.

There is also a version for unequal activity. Let $R$ now be the **smaller** of the maximum row sum and maximum column sum of $N$. Suppose $R\le B D$ for a fixed $B\ge1$. For example this holds if the row sums, or the column sums, are all in $[a,Ba]$ for some $a>0$, by Perron comparison. Then

* if $u$ is rational with denominator $\exp(o(\sqrt n))$, the limsup of $q/\sqrt n$ is at most $B/\sqrt\Lambda$,
* for each fixed $\eta>0$, the $u$ giving examples with $q/\sqrt n\ge B/\sqrt\Lambda+\eta$ are confined, for each graph, to at most $C_{B,\eta}$ intervals each of length at most $\exp(-\gamma_{B,\eta}\sqrt n)$ for some $\gamma_{B,\eta}>0$, for all sufficiently large $n$.

These are statements about sequences of solutions or a fixed graph at each size. No union over all graphs is taken in the interval assertion.

### 7.1. A measure lemma

Let $\nu$ be a probability on $[0,\infty)$ with finite first moment satisfying
$$
\int\log|Q|\,d\nu\ge0
$$
for every nonzero integer polynomial $Q$. Then its mean is at least $\Lambda$. For compact support this follows from [Alexander Smith, Theorem 1.5](https://arxiv.org/pdf/2111.12660#page=4) on an enclosing interval $[0,L]$ of length greater than four, hence capacity greater than one. The distinct irreducible monic polynomials supplied by that theorem have nonnegative real roots, and only $X$ can have a zero root. Their means converge by compactness.

For completeness, to pass from unbounded support take the probability $\sigma$ uniform on $[0,16]$. For every complex $z$,
$$
\int\log|x-z|\,d\sigma(x)\ge c_0(1+\log(1+|z|))
$$
with an absolute $c_0>0$. Indeed projecting to the real axis only decreases the integral, whose real minimum is $\log8-1$ at the midpoint by integration. For $|z|\ge32$ use $|x-z|\ge |z|/2$. Put $\epsilon_L=\int_{x>L}(1+\log(1+x))\,d\nu$. The removed tail contributes at most $\epsilon_L(1+\log(1+|z|))$ to each logarithmic factor by the triangle inequality. Replace it by $(1+1/c_0)\epsilon_L\sigma$ and normalize the result. Each factor integral before normalization can only increase, as can the contribution of the logarithm of the absolute leading coefficient, which is nonnegative. Thus the compact probabilities satisfy all the tests. Their means tend to that of $\nu$ by the finite first moment. This proves the lemma.

### 7.2. Spectral estimate

Use either $N$ or $N^T$ so that the maximum column sum is $R$. Each non-Perron root $\mu$ of $A$ has modulus at most $R$. To see this take an eigenvector of the transpose. Its complex entries have zero in their convex hull by orthogonality to the positive Perron vector of the original matrix. The entries after multiplication by the transposed missing matrix therefore lie in $R$ times that convex hull. The constant vector from the $J$ term does not affect diameter. The original diameter is nonzero, so comparison gives $|\mu|\le R$.

Omit any conjugation-closed selection of purely imaginary non-Perron roots, including zeros, and denote the remaining non-Perron list by $\xi_1,\dots,\xi_l$. Thus their sum is $-D$ and $l>D/h\ge1/(Bh)$. With $x_i=\Re\xi_i$ we have $\sum |x_i|\le2lh$ and $x_i^2\le(R-h)x_i+Rh$. The sum of the remaining squares is at least the full non-Perron sum of squares. Using the trace computation and $c(nD-m)\le D(R-D)$ in Section 1 gives
$$
\sum|\xi_i|^2
\le 2\sum x_i^2+2DR-D^2
\le 2lhR+2hD-D^2
\le (Bl+1)^2h^2. \tag{13}
$$

Suppose $q/\sqrt n\ge B/\sqrt\Lambda+\eta$ along a sequence. Since $h<1/q$, we have $l\gg\sqrt n$ and (13) gives
$$
\limsup \frac1l\sum |\xi_i|^2
\le \frac{B^2}{(B/\sqrt\Lambda+\eta)^2}<\Lambda.
$$
The empirical measures of $-\xi_i^2$ have bounded first absolute moment. Pass to a weak limit along a subsequence by tightness. It is supported on $[0,\infty)$ since the mean absolute real part of $\xi_i$ tends to zero and the $\xi_i$ are tight. By lower semicontinuity its first moment is strictly below $\Lambda$. We will contradict the measure lemma in two ways.

### 7.3. Rational values

Write $u=a/b$ in lowest terms. The integer polynomial
$$
(b-a)\det(XI-N-cJ)
$$
has positive leading coefficient $b-a$. Strip all irreducible rational factors with only purely imaginary roots, using primitive integral factors with positive leading coefficient. Keep the Perron root and use the remaining non-Perron list in (13). The polynomial left has integer coefficients by Gauss's lemma and leading coefficient at most $b-a$.

Fix any nonconstant integer polynomial $Q$, and let $V(X)=Q(-X^2)$ have degree $d$. Before taking a resultant, strip also all factors shared with $V$, with full multiplicity. For all large $n$ any such factor must have a root with strictly positive real part bounded away from zero in terms of $V$. In fact negative real parts among the fixed roots are eventually excluded by stability, and factors consisting entirely of imaginary roots were removed already. Hence this step discards $o(l)$ roots since $\sum|x_i|\le2lh$, with at most one additional Perron root. A fixed factor has bounded degree.

The absolute resultant with $V$ of what remains is a positive integer. Its leading-coefficient contribution is at most $b^d$. If present, the Perron factor contributes at most $C_Q(1+n b)^d$ since $\lambda\le n(1+c)$. Thus
$$
\frac1l\sum_{\text{retained }i}\log|Q(-\xi_i^2)|\ge-o(1)
$$
when $\log b=o(\sqrt n)$. The measures on the retained points with masses $1/l$ have the same weak limit $\nu$. The positive tails of $\log|Q|$ are uniformly integrable by the bounded first absolute moments and logarithmic growth. Upper semicontinuity, first truncating the logarithm below and above and then removing the truncations, gives $\int\log|Q|\,d\nu\ge0$. Constants are automatic. Section 7.1 now gives the contradiction.

In particular for equal activity the missing row sum is constant $d_0>0$. Then $D=R=d_0$ and the non-Perron eigenvalues are independent of $c$, by acting on the quotient by the constant line. Use $c=1$ in the polynomial argument with the original $h$, since the proof here only requires the half-plane bound, $h<1/q$ and the spectral estimates. This gives the claimed uniform constant. The identical argument applies to constant column sums by transposition.

### 7.4. Exceptional intervals for arbitrary real values

Start instead with the integer pencil
$$
L(u,X)=(1-u)\det(XI-N-cJ).
$$
Strip every purely imaginary rational factor (meaning all its roots are purely imaginary) common to both coefficient polynomials in $X$ in this affine pencil, using common multiplicities. More explicitly take the appropriate monic factors of the gcd of $L(0,X)$ and the coefficient of $u$. Their integrality follows from monicity of $L(0,X)$. Use this list of removals for (13), including exactly the common zero factors if there are any. Keeping additional zero or purely imaginary roots at special parameter values causes no problem.

For each fixed $Q,V$ as above also strip every common factor of the pencil dividing a power of $V$. The same argument as in Section 7.3 discards only $o(l)$ further roots on any putative sequence. The resultant of the resulting pencil with $V$ is a **nonzero integer polynomial** $R_Q(u)$ of degree at most $d$. Indeed it is a constant times a product of affine evaluations at the fixed roots of $V$. None vanishes identically after common factors are removed. Though the polynomial depends on the graph, its degree bound does not.

If along a putative sequence every fixed test satisfies
$$
\liminf n^{-1/2}\log |R_Q(u)|\ge0,
$$
the log-integral proof still works. In the resultant the factor $(1-u)^d$ times any retained Perron contribution is bounded above by $C_Q(1+n)^d$ since $(1-u)\lambda\le n$. If the Perron root was stripped, the leading coefficient factor alone is at most one. We therefore obtain the same impossible limit measure.

It follows that there are finitely many fixed tests and some $\epsilon>0$, depending only on $B,\eta$, such that for every sufficiently large example above the threshold at least one of these tests satisfies $|R_Q(u)|<e^{-\epsilon\sqrt n}$. Otherwise enumerate all nonconstant integer polynomials and choose counterexamples with increasing orders meeting the opposite inequalities for the first $j$ tests at $\epsilon=1/j$. This would be the impossible sequence. For each test an integer constant cannot be this small, and a nonconstant polynomial has leading coefficient of magnitude at least one. Thus $u$ is within $e^{-\epsilon\sqrt n/d}$ of the real part of one of its at most $d$ complex roots. This proves the interval statement after adjusting the exponent.

The restrictions in Sections 6 and 7 matter. The estimates do not preclude isolated or exceptionally narrow parameter ranges, and the degree ratio in Section 7 can grow on unrestricted networks. The order of $q^*(n)$ remains open.

## 8. A larger lower bound from integer polynomials

Here is a construction independent of the upper bounds. Write $q_{\rm a}$ for the version with equal activity and a fixed-point-free graph automorphism, as in [PR 1259](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1259). I obtain

$$
\liminf_{n\to\infty}\frac{q^*(n)}{\sqrt n}
\ \ge\ \liminf_{n\to\infty}\frac{q_{\rm u}(n)}{\sqrt n}
\ \ge\ \frac1{\sqrt{12}},\qquad
\liminf_{n\to\infty}\frac{q_{\rm a}(n)}{\sqrt n}
\ \ge\ \frac1{\sqrt{24}}.
$$

These improve the respective constants about $0.19939$ and $0.14099$ in PR 1259 to about $0.28868$ and $0.20412$. They also hold with rational parameters. For background see [Liu's divergence result](https://arxiv.org/abs/2612.00072) and [squared-logarithm lower bound](https://arxiv.org/abs/2612.31900).

I use the powered path polynomial and first-return method of PR 1259. The changes are to allow arbitrary positive integer trace per factor, to design an integer polynomial at the start of the recurrence by approximating a logarithm, and to realize the modified coefficients with the same limiting cost per unit of squared threshold. In particular, the integer polynomial here need not come from changing a few edge weights of a skew path.

### 8.1. The polynomial to put at the start

Fix $\eta>0$. Put $r=1/\sqrt2$. Choose $0<\beta<1$ sufficiently close to one that $2/(1+\beta)<1+\eta/2$. We will use a polynomial
$$
B(t)=\sum_{i=0}^m b_i t^i\in\mathbb Z[t],\qquad b_0=1,\quad b_1=a\in\mathbb Z_{>0},
$$
without zeros on a disk of radius strictly larger than $r$. On a fixed such closed disk we can make
$$
g(t)=a^{-1}\log B(t)
\quad\text{arbitrarily close to}\quad
g_0(t)=\frac{t}{1+2\beta t^2}
$$
uniformly, with the logarithm zero at zero.

To see this take disk radius $r'$ strictly between $r$ and $\min(1,1/\sqrt{2\beta})$. Approximate $g_0$ by a Taylor polynomial with rational coefficients, keeping the linear coefficient one. For each positive exponent $i$ use
$$
t^i=-\sum_{j\ge1}\frac{\mu(j)}{j}\log(1-t^{ij})
$$
where $\mu$ is the Möbius function. This follows by expanding the logarithm and summing over divisors. The series converges absolutely and uniformly on the disk. Truncate, always keeping the first term. Clearing denominators with a positive integer $a$ and exponentiating yields a product of integer powers of $1-t^j$ whose linear coefficient is $a$. For a negative power, replace each reciprocal by $1+t^j+\cdots+t^{Mj}$. Its logarithmic error is $\log(1-t^{(M+1)j})$, uniformly negligible for this fixed finite product as $M$ grows. This preserves the linear coefficient and proves the assertion.

Choose the approximation close enough to have the following two properties. First,
$$
0<g_o(t)\le t\quad (0<t\le r),\qquad
g_o(t)=(g(t)-g(-t))/2 .
$$
Indeed the error of the odd part vanishes through order two and therefore is bounded by the uniform approximation error times $(t/r')^3$. On this interval $g_0(t)/t\ge1/(1+\beta)$ and $(t-g_0(t))/t^3\ge2\beta/(1+\beta)$. Second, for every real $\theta$ and $u=\cos\theta$,
$$
\sqrt2\,u\,\Re\big(g(r e^{i\theta})-g(-r e^{i\theta})\big)\le1+\eta .
$$
For $g_0$ the left side equals
$$
\frac{2(1+\beta)u^2}{(1-\beta)^2+4\beta u^2}\le\frac2{1+\beta}.
$$
Fix $B,a$ once these two conditions hold. All subsequent constants may depend on this choice.

### 8.2. A strip for every root

Set $U_0=U_1=1$, $U_j=U_{j-1}+2z^2 U_{j-2}$ and
$$
P_j(z)=\sum_{i=0}^{\min(j,m)} b_i z^i U_{j-i}(z),\qquad H_k(X)=X^k P_k(1/X).
$$
For $j\ge m+1$ the same two-step recurrence holds for $P_j$ (at $j=m+1$ use $U_1=U_0$). We claim
$$
\limsup_{k\to\infty}\frac{k}{a}
\max_{H_k(\lambda)=0}(-\Re\lambda)\le1+\eta.
$$

Consider a root with $w=-\lambda$ and $\Re w>0$. Choose $v$ with $w=\sqrt2(v-v^{-1})$ and $|v|>1$, and write $y=-1/v$. The two roots for the recurrence of $X^j U_j(1/X)$ at $X=w$ are $\sqrt2 v,\sqrt2 y$. The closed form is $2^{j/2}(v^{j+1}-y^{j+1})/(v-y)$. Substitution in $(-1)^k H_k(-w)$ gives
$$
v^{k+1}B(-r/v)=y^{k+1}B(-r/y).
$$
The factor on the left multiplying $v^{k+1}$ is bounded away from zero, whereas $|B(-r/y)|\le C|v|^m$. Hence $\log|v|=O(1/k)$ uniformly. Along any subsequence with $v/|v|\to e^{i\theta}$,
$$
2(k+1)\log|v|\longrightarrow
a\,\Re\big(g(r e^{i\theta})-g(-r e^{i\theta})\big),
$$
by real coefficients and the nonvanishing on the circle. Since $\Re w=\sqrt2 (|v|-|v|^{-1})\cos(\arg v)$, the claim follows from Section 8.1 by compactness. Roots with $\Re w\le0$ already satisfy the required upper bound.

### 8.3. Coefficients for the initial steps

For all sufficiently large $j$, $P_j$ has strictly positive integer coefficients through degree $j$ and satisfies
$$
[z^{2l+1}]P_j\le a[z^{2l}]P_j\quad(0\le 2l\le j).
$$
Here and below missing coefficients are zero. Define
$$
E(t)=\sum_i b_{2i} t^{2i}, \qquad O(t)=\sum_i b_{2i+1} t^{2i}.
$$
On $[0,r]$ both are strictly positive, since $B(t)$ and $B(-t)$ are positive there and $g_o(t)>0$ for $t>0$. Also
$$
\frac{O(t)}{E(t)}=\frac{\tanh(a g_o(t))}{t}\le a
$$
by continuity at zero.

For $2l\le j$ put $\tau=l/(j-l)$ and $t=\sqrt{\tau/2}$. Direct coefficient extraction using $[z^{2l}]U_j=2^l\binom{j-l}{l}$ gives
$$
\frac{[z^{2l}]P_j}{2^l\binom{j-l}{l}}
=\sum_i b_{2i}2^{-i}\frac{(l)_i}{(j-l)_i}=E(t)+O_B(\tau/j),
$$
with falling factorials. For $2l+1\le j$ the odd coefficient divided by the same normalizer equals
$$
(1-\tau)\sum_i b_{2i+1}2^{-i}\frac{(l)_i}{(j-l-1)_i}
=(1-\tau)\big(O(t)+O_B(\tau/j)\big).
$$
For either estimate there are only finitely many terms. For $i\ge1$ the first ratio of factors is $\tau+O(\tau/j)$ and each subsequent one is $\tau+O_B(1/j)$, uniformly including $l<i$. Thus the normalized coefficients are positive in range for large $j$. The difference between $a$ times the first and the second has main term at least $a\tau E(t)$, which dominates the errors uniformly for $\tau>0$. At $l=0$ the inequality is equality.

### 8.4. A binary realization with variable trace

We construct for all sufficiently large $k$ a zero-diagonal binary matrix $N$ of constant row sum $d$ satisfying
$$
\det(I-zN)=(1-dz)P_k(z)^L,\qquad d=aL,\qquad
L=4k/a^2+O_B(1),
$$
of order at most $3kL+O_B(k)$. This part is combinatorial. A state in a directed acyclic multigraph, with arcs toward older states, has polynomial $F_v=1+z\sum_{v\to w}F_w$, counting paths from it, with multiplicity. We need a root with polynomial $P_k^L$, using at most $d$ outgoing arcs per state.

Fix $J>m+2$ large enough for Section 8.3 to apply from $J-1$ onward. Take $P=P_k$ and
$$
m_k=[z^2]P=2(k-1)+b_2,\quad L=2\lceil m_k/a^2\rceil,\quad M=d/2.
$$
In particular $m_k\le aM$. The index $J$ stays fixed as $k$ increases.

A round with index $i=0,\ldots,L-1$ starts with an ordered pool of $ia$ distinct states whose polynomial sum is $S_i=(P^i-1)/z$. Initially it is empty. In the round we build states for $P^i Q$ with various $Q$. For $Q=1$ simply point to the pool. For
$$
Q=1+e z+z^2\sum_j Q_j,\qquad 1\le e\le a,
$$
suppose we already have the list of target states for $P^i Q_j$, all made in this round, with repeats allowed. We want an outgoing list of $ia+e$ distinct states of polynomial sum
$$
S_i+eP^i+z\sum_j P^i Q_j .
$$
Indeed pointing to this gives $P^i Q$. Assume there are at most $eM$ target entries.

**Making the list.** Cut the targets into $e$ consecutive bins of size at most $M$, filling from the left with fixed boundaries. Append $e$ principal states to a copy of the old pool, one per bin. Each points to the original pool and the first $C=d-ia$ entries of its bin, or the whole bin if smaller. This already works if $C\ge M$.

If $C<M$, set $i'=L-1-i$. In the original pool the $a$ slots appended in round $i'$ still hold their original states. In fact $i'<L/2$, and as the later overflow rounds progress the indices of groups used for replacements strictly decrease, starting at $L/2-1$. Each such original state has outdegree at most $i'a+M$, leaving at least
$$
d-i'a-M=ia+a-M\ge M-C
$$
free places. For each overflowing bin, in the corresponding slot of the copied list put a fresh state that copies the outgoing row of that slot's old state and also points to the excess targets of this bin. The slot change adds just $z$ times the corresponding target sum. This proves the required identity, with all states within the degree bound. Only the final list of the round changes the pool kept for later rounds.

**Starting the recurrence.** Each of $P_{J-1},P_J$ has a finite recursive description by the displayed rule for $Q$. In general, for a polynomial with constant one, all coefficients positive through its degree, and the inequalities of Section 8.3, use $e=[z]Q$. If its degree is at least two, make $[z^2]Q$ children. Distribute $[z^3]Q$ as their linear coefficients, at most $a$ per child, filling the first child first. Put every higher coefficient, shifted down by two, into that first child. The coefficient inequalities persist, and if a higher coefficient exists then the first child has positive linear coefficient. Children with zero linear coefficient are simply one. This terminates. All these fixed descriptions, including every sublist length, fit the assumption on target counts for sufficiently large $k$, since $M\to\infty$. Use distinct states for different child occurrences.

**Growing the recurrence.** Make $G_{J-1}=P^i P_{J-1}$ and the target list for $P^i P_J$ as just described. For each $j=J,\ldots,k$ use $e=a$ and that list with two copies of each state $G_l=P^i P_l$ for $J-1\le l\le j-2$ appended in order. This works by
$$
P_j=P_J+2z^2\sum_{l=J-1}^{j-2} P_l .
$$
The target count is $[z^2]P_j\le m_k$. For $j<k$ create $G_j$ pointing to the resulting list. For $j=k$ keep only the list. Its sum is $(P^{i+1}-1)/z$, giving the next pool. After the last round create a root $o$ pointing to the final pool of $d$ states.

**Size and spectrum.** Reuse each principal or replacement state when the same bin and same part of its prefix is used again within this growing recurrence. Only one bin prefix or overflow changes when two targets are appended, except when a bin boundary or a capacity boundary is crossed. There are at most $2a$ boundaries, independent of $k$. Thus at most $k+O_B(1)$ principal and replacement states are used per round, including the fixed initial work. Reused states have different identities across different slots, and each list still has distinct members. There are at most $k+O_B(1)$ other states per round.

Complete every outgoing row to degree $d$ by adding arcs to $o$, obtaining a nonnegative integer matrix $D$. There are no loops. If $p_j=[z^j]P^L$, the numbers of first returns to $o$ of lengths $j\ge1$ are $d p_{j-1}-p_j$, by extending each path avoiding a return. As every cycle uses $o$, expansion by disjoint cycles gives
$$
\det(I-zD)=1-\sum_{j\ge1}(d p_{j-1}-p_j)z^j=(1-dz)P^L.
$$
Give $o$ exactly $d$ clones, each principal or replacement state one, and every other state two. This suffices for each row multiplicity. The pool and the lists used to realize the polynomials $P^i Q$ have distinct entries. Repeated targets occur at most twice and are of the $G_l$ type. In any copied row the extra targets are new in the current round, so cannot duplicate old targets. Principal and replacement states are never used as the $G_l$ or recursive target states. This yields at most $3kL+O_B(k)$ vertices as claimed.

Each clone of $v$ now points to the first $D_{vw}$ clones of $w$ for each $w$. The binary matrix has image in the subspace of vectors constant on clone classes, on which it acts as $D$. This proves the determinant identity without any diagonalizability assumption.

### 8.5. Passing to all orders and parameters

The order bound is $12k^2/a^2+O_B(k)$. For every sufficiently large $n$ take $k=\lfloor a\sqrt{n/12}-n^{1/4}\rfloor$ and add as many vertices as needed, using zero new columns and rows pointing to $d$ old vertices. For the automorphism version take $k=\lfloor a\sqrt{n/24}-n^{1/4}\rfloor$ and two disjoint copies of the missing matrix. Add the remaining vertices, at least two, with identical rows pointing to both members of $d/2$ old pairs and with zero new columns. Here $d$ is even. Swapping the two copies and cycling the new vertices gives the required automorphism.

Write $t=1+\delta/\varepsilon$. The constant row sum gives a positive uniform equilibrium for any positive drive. The coefficient $I-W$ is positive on the constant line, and on the quotient it acts as $\varepsilon(I+tN)$. The non-Perron roots to check come from $H_k$, together with possible zeros and an additional positive $d$ for the doubled case. Section 8.2 therefore allows any $t$ below $k/[a(1+2\eta)]$ for all large $k$.

Choose rational $q>1$ just below this bound minus one, within one unit, and set $\delta=q\varepsilon/(1-\varepsilon)$ for small positive rational $\varepsilon$. Then $t=1+q/(1-\varepsilon)$ is still below the bound and the parameters are legal. As in [PR 1259, §8](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1259) and [Liu, Lemma 2.1](https://arxiv.org/pdf/2612.00072#page=3), global nondegeneracy can be ensured at this same $q$. The principal determinants of $I-W$ and those with a column replaced by ones are rational functions in $\varepsilon$. At the algebraic test value $\varepsilon=1+q$ the principal matrices are $(1+q)I-qJ$, with row sum $1-(l-1)q\ne0$ in order $l$. All tested determinants are nonzero there, so only finitely many values need be avoided. The graph is not a clique since $d>0$.

Divide by $\sqrt n$, let $n\to\infty$ at fixed $\eta$, and then let $\eta\downarrow0$. This proves both lower bounds. The argument is asymptotic. The initial polynomial and the minimum size needed for the construction can be very large.


## 9. Periodic paths give a lower coefficient of one half

The following strengthens Section 8. Keep its notation for the threshold variants. I obtain, also with rational legal parameters,

$$
\liminf\frac{q^*(n)}{\sqrt n}
\ge\liminf\frac{q_{\rm u}(n)}{\sqrt n}\ge\frac12,
\qquad
\liminf\frac{q_{\rm a}(n)}{\sqrt n}\ge\frac1{\sqrt8}.
$$

All limits here are as $n\to\infty$. The method uses just one weight 2 per period, which keeps the spectral approximation on a circle of radius strictly below one while the mean weight approaches one. We first fix an even period $p\ge4$ and an arbitrarily small $\eta>0$. All implicit constants until the final limits may depend on these choices and the fixed polynomials constructed from them.

### 9.1. Periodic transfer equation

Let $b_i=2$ when $i\equiv1\pmod p$, and $b_i=1$ otherwise. Write $D_0=D_1=1$ and

$$
D_j(z)=D_{j-1}(z)+b_{j-1}z^2 D_{j-2}(z),\qquad
R_j(w)=w^jD_j(1/w).
$$

Thus $R_j=wR_{j-1}+b_{j-1}R_{j-2}$ with $R_0=1,R_1=w$. The roots of $R_j$ are imaginary, since it is the characteristic polynomial of the real skew path matrix with upper weights $\sqrt{b_i}$ and opposite lower weights. Equivalently $i^{-j}R_j(ix)$ is the characteristic polynomial of the symmetric path with the same positive weights.

Put $T_i(w)=\left(\begin{smallmatrix}w&b_i\\1&0\end{smallmatrix}\right)$ and $Q(w)=\operatorname{tr}(T_p\cdots T_1)$. This is even monic of degree $p$ with nonnegative integer coefficients, constant 3, next-to-leading even coefficient $p+1$, and positive coefficient at degree 2. Indeed the trace enumerates cyclic choices of disjoint dimers of weight $b_i$ with uncovered vertices of weight $w$. The product has determinant 2. Put $r=1/\sqrt2$ and use the equation

$$
Q(w)=t^{-1}+2t,\qquad t'=1/(2t). \tag{14}
$$

For $|t|=r$ the $p$ solutions $w$ are all imaginary and simple, uniformly separated from zero. Here are details to cover even the endpoints. At $w=ix$, conjugate the factors by $\operatorname{diag}(i,1)$ and divide by $i$ to get $\left(\begin{smallmatrix}x&-b_j\\1&0\end{smallmatrix}\right)$. The product divided by $\sqrt2$ has determinant 1 and trace $i^{-p}Q(ix)/\sqrt2$. A trace $2\cos\theta$ thus imposes multiplier $e^{i\theta}$ on the recurrence

$$
v_{j+1}=xv_j-b_j v_{j-1}
$$

after normalization. In detail, take $v_j=d_j u_j$ with $d_{j+1}/d_j=\sqrt{b_{j+1}}$. Then $d_{j+p}=\sqrt2 d_j$, and $xu_j=\sqrt{b_{j+1}}u_{j+1}+\sqrt{b_j}u_{j-1}$ with $u_{j+p}=e^{i\theta}u_j$. This is a Hermitian cyclic eigenproblem. Every eigenvalue has geometric multiplicity one. For a double eigenvector space the transfer product would have to be scalar. It is a power of the weight-one matrix times a single weight-two matrix, and these two invertible matrices do not commute at any $x$. Thus the $p$ eigenvalues are real and distinct and give all solutions. Finally $Q(0)=3>2\sqrt2$. Compactness gives a positive lower bound on $|Q'|$ on these bands.

For $k=pN-1$, Cayley–Hamilton applied to a cyclic shift of the transfer product gives
$$
R_k(w)=R_{p-1}(w)\frac{t^{-N}-(t')^{-N}}{t^{-1}-(t')^{-1}}. \tag{15}
$$
To verify (15) start at $(R_0,R_{-1})=(1,0)$, using $T_0$ as the first factor. This gives $R_1=w$ and the same trace and determinant by cyclicity. The bottom components after zero and one periods are $0$ and $R_{p-1}$, which proves (15). Repeated roots use the continuous value.

### 9.2. Integral initial data

We construct a fixed polynomial
$$
F(t,w)=1+\sum_{h=1}^H \sum_{d=0}^{p-1} f_{hd}t^h w^d,\qquad f_{hd}\in\mathbb Z,\qquad f_{1,p-1}=a
$$
for a sufficiently large positive integer $a$. All approximations below are on (14). Write $t(w)$ for the small root at infinity, $t(w)=w^{-p}(1+O(w^{-2}))$. Along the positive real axis it lies in $(0,1/2]$, tending to $1/2$ as $w\downarrow0$.

Choose $0<\beta<1$ so close to 1 that $2/(1+\beta)<1+\eta/2$. Use the analytic function
$$
g(t,w)=\frac{t Q'(w)}{p(1-2\beta t^2)}.
$$
It has leading term $1/w$ at infinity on the small sheet. Choose $r<r_1<\min(1,r/\sqrt\beta)$. We can arrange a nonvanishing $F$ on $0<|t|\le r_1$, with an analytic logarithm satisfying
$$
\log F = a g + O(1)
$$
uniformly there, with the error bounded independently of $a$. The error vanishes to order at least two in $1/w$ at infinity. We prove these assertions to make explicit the integrality constraint.

In order of increasing $l=ph-d\ge1$, choose real corrections $c_{hd}$ of absolute value at most $1/2$ to the logarithm $ag$, one term $c_{hd} t^h w^d$ at a time. In $\exp(ag+\sum c_{hd}t^hw^d)$, round the coefficient of the corresponding basis term to an integer. This is triangular. Indeed $t^h w^d$ starts with $w^{-l}$ with leading coefficient one and these orders run through all positive integers exactly once. Match successively to the already chosen integer combination at infinity, adjusting the next coefficient by at most $1/2$. At $l=1$ the correction is zero. The correction series converges and stays uniformly bounded even on a slightly larger closed disk in $t$ on (14), by the geometric bound and $|w|=O(|t|^{-1/p})$.

For clarity, the exponential really does admit a convergent expansion in this basis, beyond $|t|=r_1$. For nonzero $t$ reduce it modulo the monic polynomial $Q(w)-1/t-2t$ in $w$. The remainder of degree below $p$ depends holomorphically on $t$ even at multiple roots, for example by applying the exponential to the companion matrix and then to the coefficient vector of 1. Near zero the $p$ roots scaled by $t^{1/p}$ approach distinct roots of unity. Interpolating in this scaled variable, the constant remainder coefficient tends to 1 and the coefficient of $w^d$ for $d>0$ is $O(|t|^{d/p})$. Thus these coefficients extend across zero. Their Taylor series have exactly the integer coefficients just constructed by triangular uniqueness. Truncate in $t$ so the relative error is less than $1/2$ uniformly, keeping at least $h=1$. This is possible also near zero by the bound on $w$. The analytic logarithm is the corrected logarithm plus the convergent logarithm of the relative perturbation of 1. This proves the assertions, including the order-two error.

For real $w>0$, set
$$
E=(F(t,w)+F(t,-w))/2,\quad O=(F(t,w)-F(t,-w))/2,\qquad t=t(w).
$$
Choose $a$ large enough that
$$
E>0,\qquad O>0,\qquad aE-wO>0. \tag{16}
$$
In fact $F$ is real and positive on both real branches by continuation from infinity. Put $G=(\log F(t,w)-\log F(t,-w))/2$. Then $G=ag+O(1)$ there, with the error $O(w)$ near zero and $O(w^{-3})$ near infinity by oddness and Cauchy estimates on fixed neighborhoods. The positive function $g$ is of order $w$ near zero and $1/w$ near infinity. Moreover
$$
1-wg=\frac{t(pQ-wQ'-2p(1+\beta)t)}{p(1-2\beta t^2)}>0.
$$
The last numerator in parentheses is positive by $pQ-wQ'\ge3p$ and $t\le1/2$, and $1-wg$ is asymptotic to $2(p+1)/(pw^2)$ at infinity. Consequently $G>0$ and $wG<a$ for sufficiently large $a$, with $G/w$ bounded below by a positive constant near zero and $a-wG$ bounded below by a positive multiple of $w^{-2}$ at infinity. This gives (16) from $O/E=\tanh G$ and also
$$
\lim_{w\downarrow0}O/w>0,\qquad
\lim_{w\to\infty} w^2(aE-wO)>0. \tag{17}
$$

### 9.3. Location of all roots

For $j\ge pH$ put
$$
P_j(z)=D_j(z)+\sum_{h,d} f_{hd}z^{ph-d}D_{j-ph}(z),\qquad H_j(w)=w^jP_j(1/w).
$$
These are integral and $P_j$ satisfies the same recurrence as $D_j$ for $j\ge pH+2$ by periodicity. For $k=pN-1$ we have
$$
\limsup_{N\to\infty}\frac{k}{a}\max_{H_k(w)=0}|\Re w|\le 1+\eta. \tag{18}
$$
Indeed take a root off the imaginary axis and choose $|t|<r$ in (14), possible by Section 9.1. Then (15) gives
$$
t^{-N}F(t,w)=(t')^{-N}F(t',w).
$$
The common path factor has only imaginary roots. The first $F$ is bounded away from zero and the second has at most polynomial growth in $1/|t|$. Hence $\rho=\log(r/|t|)=O(1/N)$. Along a subsequence take $t/|t|\to e^{i\theta}$ and $w\to w_0$ with $w_0$ imaginary. Put $t_0=r e^{i\theta}$. Then
$$
2N\rho\to\log|F(\overline{t_0},w_0)|-\log|F(t_0,w_0)|.
$$
Implicit differentiation in the radial variable $\rho$ gives
$$
|\Re w|/\rho\ \to\ 2\sqrt2\,|\sin\theta|/|Q'(w_0)|.
$$
Indeed $Q$ varies at $\rho=0$ with derivative $-2i\sqrt2\sin(\arg t)$, while the base solution stays imaginary as the argument varies. Simplicity guarantees the expansion also at $\sin\theta=0$. Since $Q'(w_0)$ is purely imaginary, substituting the logarithmic approximation bounds the subsequential limit in (18) by
$$
\frac{2(1+\beta)\sin^2\theta}{(1-\beta)^2+4\beta\sin^2\theta}+O(1/a)\le\frac2{1+\beta}+O(1/a).
$$
We chose $a$ sufficiently large for this to be at most $1+\eta$. The error is uniform by the lower bound on $|Q'|$ and the bounded logarithm error.

### 9.4. Positivity of the starting coefficients

We verify, for all sufficiently large $j$, positivity through the actual degree and
$$
[z^{2l+1}]P_j\le a[z^{2l}]P_j. \tag{19}
$$
We give coefficient details because pointwise positivity of the function alone would not suffice.

Write $n_j=\lfloor j/2\rfloor$, $U_j(X)=D_j(\sqrt X)$ and $c_{jl}=[X^l]U_j$. Then
$$
U_j(X)=\prod_{i=1}^{n_j}(1+\lambda_{ji}X),\qquad 0<c\le\lambda_{ji}\le C
$$
for constants depending only on $p$. The factors use the squared positive eigenvalues of the symmetric path. At even size its bipartite block is bidiagonal with diagonal $\sqrt{b_{2i-1}}$ and subdiagonal 1. Inverse entries are signed reciprocal products of consecutive diagonal entries, bounded geometrically in distance since every $p/2$ successive factors include $\sqrt2$. This bounds the inverse operator norm by the maximum row and column sums. The odd-size block has an extra row, preserving the lower singular bound. Row and column sums give the upper bound as well.

Here are the coefficient comparisons we use for fixed nonnegative integers $h,e$. Out-of-range coefficients are zero. Pass to subsequences as needed.

* When $l/n_j$ stays away from both endpoints, choose $X>0$ satisfying $\sum_i \lambda_{ji}X/(1+\lambda_{ji}X)=l$. Along a subsequence let $X\to X_0\in(0,\infty)$ and $w=1/\sqrt{X_0}$. Then
$$
\frac{c_{j-ph,l-e}}{c_{jl}}\longrightarrow X_0^e w^{ph} t(w)^h. \tag{20}
$$
* If $l/n_j\to0$, then for $e=0$ the ratio tends to 1, and for $e>0$ it tends to zero.
* If $l/n_j\to1$ and $e\le ph/2$, the ratio tends to zero for $e<ph/2$ and to $2^{-h}$ for $e=ph/2$. If $e<ph/2$ and $l<n_j$, multiplying the ratio by $c_{jl}/c_{j,l+1}$ instead gives a limit of $2^{-h}$ when $e=ph/2-1$ and zero for smaller $e$, provided the shifted coefficient with denominator $c_{j,l+1}$ is interpreted at the same numerator index $l-e$. This last assertion just replaces $l$ by $l+1$ and $e$ by $e+1$.

To prove (20), at the indicated $X$ the normalized coefficients $c_{js}X^s/U_j(X)$ are probabilities for a sum of independent Bernoulli variables with success probabilities $\lambda_{ji}X/(1+\lambda_{ji}X)$. For the shorter path the mean and variance differ by $O(1)$ by eigenvalue interlacing, since removing $ph$ vertices changes the positive eigenvalue counting function by at most $ph$, and the probability and variance functions of an eigenvalue have bounded total variation. At bounded distance from the mean the point probabilities for either path are asymptotic to the reciprocal of $\sqrt{2\pi}$ times the reciprocal standard deviation. Indeed in Fourier inversion the centered characteristic function at $v$ divided in argument by the standard deviation tends to $e^{-v^2/2}$ by Taylor expansion, with remainder $O(|v|^3/\sqrt j)$ for fixed $v$. The modulus is bounded by $\exp(-2\operatorname{Var}\sin^2(\theta/2))$ at original frequency $\theta\in[-\pi,\pi]$, giving an integrable Gaussian bound after rescaling. The variances grow linearly. Thus the probability ratio tends to one. Finally $U_{j-ph}(X)/U_j(X)\to w^{ph} t(w)^h$ by the positive period transfer matrix at positive $w$. Its top eigenvalue is $1/t(w)$, and the positive leading coefficient in each of the finitely many residue classes stays away from zero on compact positive intervals.

For the endpoint assertions, the ratio for fixed $e>0$ reduces to the case $e=0$ at the low end via
$$
c_{j,l-1}/c_{jl}\le l/(c(n_j-l+1)).
$$
This follows by counting extensions of subsets in the elementary symmetric polynomial. Removing a fixed number of end vertices changes $c_{jl}$ by a relative $o(1)$ there, since a matching that uses a removed bond contributes at most $2c_{j,l-1}$ for that bond. For the high end use the reversed polynomials normalized to constant one, with factors $1+X/\lambda_{ji}$. For these the same extension bound applies with the reciprocal weights. Removal of $ph$ vertices again changes coefficients of index $o(j)$ by a relative $o(1)$. To see this, sort the reciprocal weights of both paths and pad the shorter list with zeros. Interlacing and bounded range give a bounded sum of absolute coordinate differences by integrating the counting-function difference. For an elementary symmetric polynomial of order $s=o(j)$, the logarithmic derivative in any one weight along the straight interpolation of these lists is $O(s/j)$, by the extension bound using at least $n_j-ph$ entries bounded below. Thus the ratio tends to one, also trivially at $s=0$. The original leading coefficients have ratio tending to $2^{-h}$. For even size this follows from the unique perfect matching. For odd size $j=2n+1$, the unmatched vertex must be $2i+1$, $0\le i\le n$, so the leading coefficient is $\sum_{i=0}^n\prod_{l=1}^i b_{2l-1}$. Grouping into periods of $p/2$ shows the same limit. This proves the comparisons.

Apply the comparisons to $E_l=[z^{2l}]P_j$, $O_l=[z^{2l+1}]P_j$. The shifts $e$ in their sums are $(ph-d)/2$ for even $d$ and $(ph-d-1)/2$ for odd $d$, respectively. Thus in the interior their ratios to $c_{jl}$ tend to $E,wO$ of (16). Near the high end the ratios tend to $F(1/2,0)>0$ and zero, respectively. To get strict positivity for the latter when $l<n_j$, divide $O_l$ instead by $c_{j,l+1}$. The limit is $\sum_h f_{h1}2^{-h}=\lim_{w\downarrow0}O/w>0$. At $l=n_j$ the odd coefficient is zero by the shifts. There are no higher terms.

Near the low end the ratios tend to $1,a$. For $l=0$ (19) is equality. For $l\ge1$ divide $aE_l-O_l$ by $c_{j,l-1}$. The terms of shift zero together give
$$
a(c_{jl}-c_{j-p,l})/c_{j,l-1}\to a(p+1).
$$
Indeed in this difference at least one of the last $p$ bonds is used. For each specified one, the weighted count of possibilities divided by $c_{j,l-1}$ tends to that bond's weight. One can bound the remaining choices between those on the path shortened by $2p$ and those on the full path. Double counting costs $O(c_{j,l-2}/c_{j,l-1})=o(1)$. The weights sum to $p+1$. Terms of shift 1 give their coefficients in the limit, and larger shifts give zero. Thus the limit is
$$
a(p+1)+a f_{1,p-2}-f_{1,p-3}
=\lim_{w\to\infty} w^2(aE-wO)>0
$$
by the expansion $t=w^{-p}(1-(p+1)w^{-2}+O(w^{-4}))$ and (17). This proves (19) and strict positivity through degree $2n_j$ by subsequence compactness.

### 9.5. Realization and count

We now use Section 8.4 with $k=pN-1$, $P=P_k$ from this section, and a sufficiently large fixed $J\ge pH+2$. Both $P_{J-1},P_J$ have the required positive coefficients through their actual degrees and satisfy (19). Their constant and linear coefficients are $1,a$. Thus the same finite starting rule works. In the growing recurrence replace the two copies of $G_l$ by $b_{l+1}$ copies, since
$$
P_j=P_J+z^2\sum_{l=J-1}^{j-2} b_{l+1}P_l .
$$
Now $m_k=[z^2]P=(1+1/p)k+O(1)$ and we again take $L=2\lceil m_k/a^2\rceil$, $d=aL$, $M=d/2$. The number of target entries at each stage is still $[z^2]P_j\le m_k$ in the growing recurrence. The lists, available slots, degree completion and first-return calculation are unchanged.

There is one more saving in the clone count. Of the $k+O(1)$ states of type $G_l$ per round only $k/p+O(1)$ need a second clone. Indeed a target $G_l$ is appended only once to the growing sequence of lists, with multiplicity $b_{l+1}$. Prefix reuse and copying a row never increase an individual multiplicity in a row, since the overflow targets come from the current round and all copied entries are older. There are still at most $k+O(1)$ principal and replacement states per round as the bin prefixes increase by at most two at a time. Thus the total order is at most
$$
(2+1/p)kL+O(k)=C_p k^2/a^2+O(k),
\qquad C_p=2(2+1/p)(1+1/p).
$$
The row sum is $d$ and the determinant is $(1-dz)P^L$. Possible missing leading terms of $P$ merely give more zero eigenvalues.

As in Section 8.5 take the largest $k\equiv-1\pmod p$ below $a\sqrt{n/C_p}-n^{1/4}$ and fill the remaining vertices there described. In the automorphism variant replace $C_p$ by $2C_p$ and use two copies. By (18) we can again take $t=1+\delta/\varepsilon$ just below $k/[a(1+2\eta)]$, with rational legal nondegenerate parameters as before. The limiting lower coefficients obtained this way are at least $1/[(1+2\eta)\sqrt{C_p}]$ and $1/[(1+2\eta)\sqrt{2C_p}]$. Letting $\eta$ decrease to zero and the fixed even period grow proves the bounds of Section 9. This conclusion concerns asymptotic growth. It does not provide small examples at the limiting coefficients.

## 10. Adding a leaf at each path vertex

I obtain the further improvements
$$
\liminf_{n\to\infty}q^*(n)/\sqrt n
\ \ge\ \liminf_{n\to\infty}q_{\rm u}(n)/\sqrt n
\ \ge\ 1/\sqrt2,\qquad
\liminf_{n\to\infty}q_{\rm a}(n)/\sqrt n\ \ge\ 1/2. \tag{21}
$$
Together with Section 7 this gives $0.70710<\liminf q_{\rm u}(n)/\sqrt n\le\limsup q_{\rm u}(n)/\sqrt n<0.745$. The general upper bound still has a different order of growth.

The path in Section 9 produced about one root and required about two binary vertices per recurrence step per copy. A pendant edge at **every** path vertex now gives exactly two roots per step. The change introduces two ends for the analytic approximation, at zero and infinity. I give an integer construction at both ends simultaneously. A second issue is that an old target now occurs at two consecutive times in the growing lists. Alternating between two groups of bins avoids paying for another clone at every step.

### 10.1. The new recurrence

Retain the even period $p\ge4$, weights $b_i$, polynomials $R_j,D_j,Q$, constants $r,\beta,r_1$ and parameter $\eta$ of Section 9. Put
$$
s=w+1/w,\qquad Q(s)=t^{-1}+2t,\qquad t'=1/(2t).
$$
When $|t|=r$, all $2p$ solutions for $w$ are simple, nonzero and imaginary. Indeed for imaginary $s$ each of the two solutions of $w+1/w=s$ is imaginary and the derivative $1-1/w^2$ does not vanish there. The uniform separation and derivative bounds follow by compactness and Section 9.1.

Define
$$
C_j(z)=(1+z^2)^j D_j\big(z/(1+z^2)\big)
      =z^{2j} w^j R_j(s),\qquad w=1/z .
$$
Then $C_0=1$, $C_1=1+z^2$ and
$$
C_j=(1+z^2)C_{j-1}+b_{j-1}z^2 C_{j-2}. \tag{22}
$$
In particular the polynomial in $X=z^2$ counts matchings of the path with its original weights and one new pendant edge of weight one at every vertex. One can first choose the path edges and then choose pendant edges independently at the uncovered vertices. This polynomial has degree $j$ and is reciprocal, as is also immediate from the defining formula.

### 10.2. Two expansions with integer coefficients

On the curve use
$$
g_0(t,s)=\frac{tQ'(s)}{p(1-2\beta t^2)},\qquad
g(t,w)=\frac1{2w}+\frac{1-w^{-2}}2 g_0(t,s).
$$
At the two ends over $t=0$, the small root $t$ is asymptotic to $w^{-p}$ at infinity and $w^p$ at zero. From $Q(s)=s^p+(p+1)s^{p-2}+\cdots$ we obtain
$$
\begin{array}{ll}
t=w^{-p}(1-(2p+1)w^{-2}+O(w^{-4})), &
g=w^{-1}-(2+1/p)w^{-3}+O(w^{-5})\quad (w\to\infty),\\
t=w^p(1+O(w^2)), &
g=(2+1/p)w+O(w^3)\quad(w\to0).
\end{array} \tag{23}
$$
In particular the apparent pole at zero cancels. The correction $1/(2w)$ does not change the difference of the two logarithms at opposite values of the argument of $t$ on the spectral circle.

For arbitrarily large even integers $a$ divisible by $p$, we construct a finite Laurent polynomial
$$
F(t,w)=1+\sum_{h=1}^H\sum_{d=1-p}^{p} f_{hd}t^h w^d,\qquad
f_{hd}\in\mathbb Z,\qquad f_{1,p}=0,
$$
with $f_{1,p-1}=a$, $f_{1,1-p}=a(2+1/p)$. It is nonzero over $0<|t|\le r_1$ and has a logarithm there satisfying $\log F=ag+O(1)$ uniformly, independently of $a$. The error vanishes through the linear term at both ends in (23).

Here is the simultaneous rounding argument. For each positive order $l$ not divisible by $p$ write $l=ph-d$, $1\le d<p$. The monomials $t^h w^d,t^h w^{-d}$ have leading term one times the parameter to power $l$ at infinity and zero respectively, using local parameters $1/w,w$. Each has strictly higher order at the other end. For $l=ph$ use the pair $t^h,t^{h+1}w^p$. Their leading coefficient pairs, ordered infinity then zero, are $(1,1)$ and $(1,0)$.

In increasing order $l$, add real multiples of each pair to $ag$, so the exponential matches an integer combination of the same basis through that order, including the constant 1. The corrections have absolute value at most $1/2$ in each basis coordinate. Indeed express the two residual Taylor coefficients in the indicated pair of leading vectors and round each coordinate. Exponentiation changes these coefficients by exactly the corrections in that basis because the exponential has constant one at both ends. At order one both corrections are zero by (23). These logarithmic corrections converge uniformly and stay bounded even on a slightly larger closed disk in $t$ than $|t|\le r_1$. Take its radius smaller than $\min(1,r/\sqrt\beta)$. The degrees $d$ are bounded, $|w|+|w|^{-1}=O(|t|^{-1/p})$ at zero in the $t$-plane, and the term $tw^p$ is excluded.

To check convergence of the integer expansion, for $t\ne0$ reduce the corrected exponential in the basis $w^{1-p},\ldots,w^p$ modulo
$$
w^p(Q(w+1/w)-1/t-2t).
$$
The modulus is monic of degree $2p$ with constant one. The coefficients of this reduction are holomorphic for nonzero $t$ in the larger disk, even across coalescing roots, by applying the exponential to the matrix of multiplication by $w$ and its inverse in this quotient. At $t=0$ they have removable singularities. To see this put $\tau=t^{1/p}$ locally and use the normalized basis $\tau^{|d|} w^d$ to interpolate on the $2p$ roots for small nonzero $t$. On the large roots $\tau w$ tends to the distinct $p$th roots of unity, and on the small roots $\tau/w$ does the same. The limiting interpolation matrix is invertible. A vanishing linear combination first has its coefficients for $1,w^{-1},\ldots,w^{1-p}$ zero by testing the small roots, and then those for $w,\ldots,w^p$ zero by testing the large roots. Therefore the normalized coefficients are bounded and converge to the coordinates of 1. In the unnormalized basis all coefficients are bounded, with that of $w^p$ even $o(|t|)$. This proves removability and excludes $tw^p$. By triangular uniqueness the Taylor coefficients are exactly the rounded integers.

Truncate at sufficiently large $H$ so the relative error of the exponential is less than $1/2$ uniformly, as in Section 9.2. The high powers of $t$ still converge uniformly after multiplication by the finite range of powers of $w$. Keeping at least the first two powers of $t$ preserves the linear terms. Adding the logarithm of the relative perturbation gives the claimed logarithm.

For real $w>0$ use the smaller positive $t$. Let $E,O$ be the even and odd parts of $F(t,w)$ in $w$. Then (16) and (17) hold again. In fact by Section 9.2 we have $0<s g_0<1$, and
$$
w g=\tfrac12+\tfrac12(w-1/w)g_0\ \in (0,1).
$$
At zero and infinity (23) gives the strict leading margins. The odd part of the logarithm differs from $ag$ by $O(w^3)$ at zero and $O(w^{-3})$ at infinity, uniformly by Cauchy estimates and the matched linear terms. Both real values of $F$ are positive by continuation. Thus for sufficiently large $a$, the odd part of the logarithm is positive and its product with $w$ is below $a$. Taking the hyperbolic tangent as in Section 9.2 proves the claims with strict endpoint margins.

### 10.3. The improved strip

Put
$$
P_j(z)=C_j(z)+\sum_{h,d} f_{hd} z^{ph-d} C_{j-ph}(z),\qquad
H_j(w)=w^{2j}P_j(1/w),\qquad j\ge pH.
$$
These are ordinary integral polynomials. Every correction shifts by at least one and has degree at most $2j-1$, since $-ph<d<ph$ for nonzero terms. The $P_j$ satisfy (22) from $pH+2$ onward. For $k=pN-1$ we claim
$$
\limsup_{N\to\infty}\frac{2k}{a}\max_{H_k(w)=0}|\Re w|\le1+\eta . \tag{24}
$$
Indeed for a root off the imaginary axis choose $|t|<r$. Substituting (15) with $s$ in place of its argument, and removing the common $w^k$ and path factor, gives
$$
t^{-N}F(t,w)=(t')^{-N}F(t',w).
$$
The common path factor has only imaginary roots in $s$ and hence only imaginary preimages. As $t\to0$ the right-hand Laurent polynomial factor has at most polynomial growth in $1/|t|$, while the left-hand factor is bounded away from zero. Consequently $\rho=\log(r/|t|)=O(1/N)$. Passing to any convergent subsequence as in Section 9.3 with $t_0=r e^{i\theta}$, limiting root $w_0$ and $s_0=w_0+1/w_0$, gives
$$
2N\rho\to\log|F(\overline{t_0},w_0)|-\log|F(t_0,w_0)|,\qquad
\frac{|\Re w|}{\rho}\to
\frac{2\sqrt2 |\sin\theta|}{|Q'(s_0)(1-w_0^{-2})|}.
$$
The second formula uses the radial derivative with the same argument of $t$ as the moving point, so also holds at band endpoints. In the difference of the two values of $ag$, the $1/(2w_0)$ terms cancel. The factor $(1-w_0^{-2})/2$ multiplies the logarithmic difference of Section 9.3. The derivative cancels its first factor, while the extra 2 in (24) cancels its denominator. Explicitly the limiting bound is
$$
\frac{2(1+\beta)\sin^2\theta}{(1-\beta)^2+4\beta\sin^2\theta}+O(1/a)\le1+\eta
$$
by choosing $a$ sufficiently large, uniformly as before. This proves (24).

### 10.4. Coefficients

For all sufficiently large $j$, $P_j$ has positive coefficients through degree $2j$ and satisfies
$$
O_l=[z^{2l+1}]P_j\le a E_l,\qquad E_l=[z^{2l}]P_j. \tag{25}
$$

Here are details of the changes needed in the proof of Section 9.4. Write $c_{jl}=[z^{2l}]C_j$. The polynomial $C_j(\sqrt X)$ is a product of $j$ factors $1+\lambda X$ with $\lambda$ positive and uniformly bounded above and away from zero. Indeed its reversed polynomial in $w$ has roots given by $w+1/w$ equal to the imaginary roots of $R_j$. These $w$ are imaginary and their moduli have uniform bounds in both directions, since the path spectrum is bounded. Equivalently the symmetric matrix of the path with its leaves has block form
$$
\begin{pmatrix}A_j&I\\I&0\end{pmatrix}
$$
where $A_j$ is the weighted symmetric path of Section 9.1. Its nonzero real eigenvalues $x$ correspond to $x-1/x$ in the spectrum of $A_j$, and there are no zero eigenvalues. The $\lambda$ are squares of the positive eigenvalues. Removing a fixed number of path vertices with their leaves gives the interlacing comparison used in Section 9.4.

Thus for $l/j$ bounded away from zero and one, (20) holds with $n_j=j$, using $C$ here and $t$ determined by $Q(w+1/w)$ at $w=1/\sqrt X$. The positive dominant transfer eigenvalue for $C_j$ over one period is $w^{-p}/t$, by its formula in terms of $R_j$. This gives precisely the same factor $X^e w^{ph} t^h$ as in (20). The local limit proof there applies because the factor bounds and interlacing have just been verified. Consequently $E_l/c_{jl},O_l/c_{jl}$ tend along these subsequences to $E,wO$. The respective shifts $e$ are $(ph-d)/2$ and $(ph-d-1)/2$. Section 10.2 proves the desired strict inequalities in this range.

When $l=o(j)$ we still have $c_{j-ph,l}/c_{jl}\to1$ and $c_{j-ph,l-e}/c_{jl}\to0$ for fixed $e>0$ by the extension estimate in Section 9.4. Deleting $ph$ end vertices with their leaves removes only a bounded number of edges. The ratios $E_l/c_{jl},O_l/c_{jl}$ tend to $1,a$, and equality in (25) holds at zero. For $l\ge1$ and $l=o(j)$ we have
$$
\frac{aE_l-O_l}{c_{j,l-1}}\ \longrightarrow\
a(2p+1)+a f_{1,p-2}-f_{1,p-3}
=\lim_{w\to\infty}w^2(aE-wO)>0 .
$$
The deleted edges for $p$ vertices have total weight $2p+1$ since there are now $p$ pendant edges as well as the $p$ path edges. For each deleted edge, matchings containing it contribute its weight times $(1+o(1))c_{j,l-1}$, by comparison with the graph shortened by another period. Double counts contribute $O(c_{j,l-2})=o(c_{j,l-1})$, taking negative indices as zero. This gives the first term, shifts one give the two other terms and larger shifts vanish. The equality uses (23).

For $j-l=o(j)$ use reciprocity of $C_j$. The reversed polynomial $z^{2j}P_j(1/z)$ has expansion in the same $C_{j-ph}$ with shifts $ph+d$ in place of $ph-d$. All are positive for the correction terms. Only $h=1,d=1-p$ gives shift one. Thus $E_l/c_{jl}\to1$, and for $l<j$,
$$
O_l/c_{j,l+1}\to f_{1,1-p}=a(2+1/p)>0 .
$$
Here $c_{j,l+1}/c_{jl}\to0$ by reciprocity and the low-end extension estimate. At $l=j$ the odd coefficient is zero and the leading coefficient is one. This proves (25) and the positivity assertion by subsequence compactness.

### 10.5. Realization with two groups of bins

Use the procedure of Section 8.4 with $P=P_k$, $k=pN-1$. Take fixed $J\ge pH+2$ sufficiently large for (25) and positivity at $J-1,J$. At each round $i$ use $G_l$ of polynomial $P^i P_l$. The new recurrence gives
$$
P_j=P_J+z^2\sum_{r'=J+1}^{j}(P_{r'-1}+b_{r'-1}P_{r'-2}).
$$
In particular $[z^2]P_k=(2+1/p)k+O(1)$. Let
$$
L=2\left\lceil\frac{(2+2/p)k+C}{a^2}\right\rceil,\qquad d=aL,\qquad M=d/2,
$$
where the fixed $C$ is sufficiently large as specified below.

Start with the same finite descriptions for $P_{J-1},P_J$ as in Section 8.4. In the growing list use the $a$ bins in two groups of $a/2$ bins each. Put the fixed starting targets for $P_J$ in the first group. At step $r'$ append the entire batch consisting of one $G_{r'-1}$ and $b_{r'-1}$ copies of $G_{r'-2}$ to the group determined by the parity of $r'$. Within each group fill bins from left to right exactly as before, splitting a batch if it crosses a capacity boundary. Each group gets at most $k+k/p+O(1)$ target entries, including the fixed starting work, since there is just one extra copy per period. Its capacity is $aM/2\ge(1+1/p)k+C/2$. Choose $C$ to cover the bounded remainder. The principal states and, when necessary, the replacement in the old pool slot corresponding to each bin are made as in Section 8.4. These operations are independent across slots. Thus the same polynomial identity and the same degree constraint hold.

Only one group changes at each step and only one principal or replacement prefix changes except at the bounded number of bin and overflow boundaries. Hence there are at most $k+O(1)$ principal or replacement states per round. There are also at most $k+O(1)$ states of the $G$ and starting types. In any single bin $G_l$ occurs at most $b_{l+1}$ times, since the appearances at $r'=l+1$ and $r'=l+2$ are in **different** groups. A principal or replacement row contains targets from at most one current bin, and any copied entries are older. Separate child states in the fixed starting descriptions prevent accidental repeats. Thus only $k/p+O(1)$ of these states per round need a second clone. The root still gets $d$ clones.

Completion and the first-return determinant calculation are unchanged. We obtain a zero-diagonal binary missing matrix of row sum $d$ with determinant polynomial $(1-dz)P^L$ in at most
$$
(2+1/p)kL+O(k)=C'_p k^2/a^2+O(k),\qquad
C'_p=2(2+1/p)(2+2/p)
$$
vertices. The number of roots per factor has doubled from Section 9 while the cost per round is asymptotically the same for large $p$.

Finally apply Section 8.5 with the largest $k\equiv-1\pmod p$ below $a\sqrt{n/C'_p}-n^{1/4}$ and use (24) to take the network parameter $1+\delta/\varepsilon$ just below $2k/[a(1+2\eta)]$. The two-copy construction uses $2C'_p$ in the size selection. Padding, rational legality, equal activity and global nondegeneracy follow exactly as in Section 8.5. The lower coefficient is therefore at least $2/[(1+2\eta)\sqrt{C'_p}]$, divided by $\sqrt2$ in the two-copy case. As $\eta$ decreases to zero and $p$ increases through fixed even periods, $C'_p\to8$. This proves (21).

### 10.6. Small checks

This auxiliary Python check with SymPy tests the reciprocal matching polynomials, period identities, and target multiplicities for several periods. It does not check the analytic estimates. In the list check the starting part is omitted and a fixed slack of 100 is used. The list check therefore concerns only the appended batches.

```python
# Independent finite checks of the polynomial identities and the two lists.
from sympy import symbols, Poly, expand, Matrix, eye
from fractions import Fraction
from math import ceil
z,w=symbols('z w')
for p in [4,6,8,10,12]:
    b=lambda i:1+int(i%p==1)
    A=eye(2)
    for i in range(1,p+1): A=(Matrix([[w,b(i)],[1,0]])*A).expand()
    Q=A.trace()
    assert expand((Q.subs(w,w+1/w))).coeff(w,p-2)==2*p+1
    C=[[1],[1,1]]
    for i in range(2,8*p):
        a=C[-1]+[0]
        for j in range(1,i+1):
            a[j]+=C[-1][j-1]+(b(i-1)*C[-2][j-1] if j<i else 0)
        assert a[::-1]==a
        C.append(a)
    base=expand(w**p*Q.subs(w,w+1/w))
    f=lambda j:sum(x*w**(2*i) for i,x in enumerate(C[j]))
    for i in range(3,8):
        j=i*p-1
        assert expand(f(j)-base*f(j-p)+2*w**(2*p)*f(j-2*p))==0
    # Each batch changes one bank only. Test volumes and within-group multiplicities.
    for a in [p,4*p]:
        for n in [15,300,600]:
            k=n*p-1
            m=ceil(((2+Fraction(2,p))*k+100)/(a*a))*a
            vol=[[],[]]
            for j in range(5,k+1):
                vol[j%2].extend([j-1]+[j-2]*b(j-1))
            for row in vol:
                assert len(row)<=a*m//2
                from collections import Counter
                for label,x in Counter(row).items():
                    assert x<=b(label+1)
    print(p,'pass')
```


## 11. Unequal activities with a two-dimensional space of walk counts

Let $d=N\mathbf1$ count missing inputs per neuron, and $Nd$ the corresponding counts for length-two walks. For $q_2(n)$ impose on Liu's examples the additional conditions

$$
d\ \text{nonconstant},\qquad Nd\in\operatorname{span}\{\mathbf1,d\}.
\tag{26}
$$

The equilibrium must then have unequal activities. No regularity within vertex groups, bound on the ratio of degrees, or arithmetic hypothesis on the parameters is imposed. The following gives the growth order in this class,

$$
\frac1{\sqrt2}\le
\liminf_{n\to\infty}\frac{q_2(n)}{\sqrt n}\le
\limsup_{n\to\infty}\frac{q_2(n)}{\sqrt n}\le
\frac1{\sqrt\Lambda}<0.745.
\tag{27}
$$

The lower estimate holds even if the number of distinct activities is required to tend to infinity. It also holds if exactly two distinct levels are required instead.

### 11.1. An invariant subspace criterion

Suppose there is a rational $N$-invariant subspace $U$ containing $\mathbf1$. Put $T=N|_U$ and $s=\operatorname{tr} T$. Assume

$$
s\ge1,\qquad \operatorname{tr}(T^2)\le s^2,
\qquad \rho(N)\le s.
\tag{28}
$$

Then along any sequence of these stable examples the upper bound in (27) holds. In fact the numerator $\sqrt n$ in the growth estimate can be replaced by $\sqrt{n-\dim U}$ when that dimension difference tends to infinity.

To see this, pass to the quotient by $U$. There $A=N+cJ$ acts just as $N$ because the image of $J$ lies in $U$. The characteristic polynomials on $U$ and the quotient for $N$ are monic integral by rationality and Gauss's lemma. In particular $s$ is an integer. In the quotient polynomial remove all irreducible factors whose roots are entirely on the imaginary axis, with their full multiplicities. The remaining roots $\xi_1,\ldots,\xi_l$ have real parts $x_i>-h$, since they occur in $A$. Their sum is $-s$ as $\operatorname{tr}N=0$, so $l>s/h$. Their sum of squares is at least $-s^2$ since $\operatorname{tr}(N^2)\ge0$ and the removed roots contribute a nonpositive sum of squares. As $x_i\le s$, we obtain

$$
\begin{aligned}
\sum |\xi_i|^2
&=2\sum x_i^2-\sum \xi_i^2\\
&\le 2\sum\big((s-h)x_i+sh\big)+s^2\\
&=2(l+1)sh-s^2\le(l+1)^2h^2 .
\end{aligned}
$$

If $q/\sqrt{n-\dim U}\ge 1/\sqrt\Lambda+\eta$ along a sequence with $n-\dim U\to\infty$, we have $l\to\infty$ and the limiting upper bound on the average of $|\xi_i|^2$ is strictly below $\Lambda$. The argument of Sections 7.1–7.3 now applies with **no parameter in the polynomial**. Indeed $\sum|x_i|\le2lh$, so a subsequential limit of the empirical measures of $-\xi_i^2$ is supported on the nonnegative real axis. In each fixed resultant test with $Q(-X^2)$, common irreducible factors account for $o(l)$ roots because each retained fixed factor has some root of nonzero real part. After their removal the resultant is a nonzero integer and the polynomial is monic. The same logarithmic integral tests contradict the bound on the first moment. If $n-\dim U$ stays bounded, $q<1/h<l$ is bounded as well.

As an example valid for any number of groups, suppose the partition into groups is equitable for $N$ (each input count from a specified group is constant across the receiving group). If the resulting quotient of counts $T$ has $T_{ij}\le T_{jj}$ for all $i,j$, use the space of vectors constant on the groups for $U$. Then $\max_i d_i\le s$, and $T_{ij}T_{ji}\le T_{jj}T_{ii}$ gives the trace bound. Here $s>0$ since $N\ne0$.

### 11.2. Why full support forces (28) in dimension two

Under (26) use $U=\operatorname{span}\{\mathbf1,d\}$. Write $D_0=\min d_i$, $D_1=\max d_i$. On $U$ use the two coordinates given by the values at vertices with degrees $D_0,D_1$. Every other value is the affine interpolation of those two. In particular $T$ in these coordinates is a nonnegative matrix, say

$$
T=\begin{pmatrix}a&b\\ f&g\end{pmatrix},
\qquad a+b=D_0,\quad f+g=D_1.
$$

The entries need not be integers. In the same coordinates $cJ|_U$ has two identical rows $(u,v)$. The restriction $B=(hI+A)|_U$ has positive determinant since all its eigenvalues have positive real parts. The full-support equilibrium is a positive multiple of $(hI+A)^{-1}\mathbf1$, which belongs to $U$ by invertibility and invariance. Cramer's rule in these coordinates thus gives

$$
0<h+g-b=h+s-D_0,\qquad
0<h+a-f=h+s-D_1 .
$$

The terms from the identical rows cancel. As $s,D_0,D_1$ are integers and $h<1$, this yields $a\ge f$, $g\ge b$, and $s\ge D_1\ge1$. Hence $\rho(N)\le D_1\le s$ and $\det T\ge0$, so $\operatorname{tr}(T^2)=s^2-2\det T\le s^2$. This proves (28).

In particular the theorem covers two equitable groups with distinct missing degrees. It also covers a full-support equilibrium having exactly two activity values whenever **any one** of the following holds.

* Their ratio is irrational.
* $h$ is irrational.
* $\max_i d_i-\min_i d_i<1/h$.

Indeed, write the two values as $x>y$. On every row the missing input sum plus $h$ times the row's activity has the same value. Within either activity class two different integer count pairs would give a nontrivial relation between $x$ and $y$. If $x/y=p/r$ in lowest terms, $p>r>0$, the two count pairs must then differ by a nonzero integer multiple of $(r,-p)$. Comparing any row of activity $x$ with any row of activity $y$ gives $h(p-r)$ a positive integer. Thus $h$ is rational and the degree range is at least $p-r\ge1/h$. Each listed hypothesis therefore forces equitability. If the two row sums were equal then the constant line would be invariant and the unique full-support solution would be constant, a contradiction. Distinct row sums on two equitable classes imply (26).

### 11.3. Making many distinct levels

Take a Section 10 equal-activity construction on $n-r$ vertices with $r=\lfloor n^{1/3}\rfloor$, or use $r=1$ for just two levels. Its constant missing degree $d_*$ is of order $\sqrt n$ at fixed construction parameters by the formulas for $k,L,d$ in Section 10.5. Append $r$ vertices, each with zero new column in $N$. For $1\le j\le r$ let new row $j$ point to any $d_*-j$ old vertices in the missing matrix. These choices are possible for large $n$. Then $Nd=d_*d$ and $d$ is nonconstant.

For the new graph the restriction of $A$ to the basis $\mathbf1,d$ is

$$
\begin{pmatrix}cn&cm\\1&d_*\end{pmatrix},\qquad m=\mathbf1^T d<nd_* .
$$

It has positive trace and determinant so its eigenvalues have positive real parts. The quotient retains all old missing eigenvalues except for one occurrence of $d_*$, together with $r-1$ zeros. Indeed $N$ is block triangular and its restriction to $U$ has eigenvalues $0,d_*$. Thus the old stability range works unchanged. The solution of $(hI+N)y=\mathbf1$ equals $1/(h+d_*)$ on old vertices and $(h+j)/(h(h+d_*))$ on new vertex $j$. It is positive with $r+1$ distinct levels. Dividing it by $1+c\mathbf1^T y$ solves $(hI+A)x=\mathbf1$. The choice of rational legal parameters avoiding degeneracy works for the enlarged graph as in Section 8.5. Since $(n-r)/n\to1$, the old lower coefficient is preserved. This completes (27).

The arithmetic of the rational invariant subspace removes the exceptional parameter intervals of Section 7 for this class. For general missing graphs (28) need not follow from the two-coordinate argument. The growth order without a restriction on the graph is still open.

## 12. A logarithmic improvement using the number of two-step walks

Let $d_i$ and $e_i$ denote row and column sums of the missing matrix $N$. Define

$$
W_2=\mathbf1^T N^2\mathbf1=\sum_i d_i e_i,\qquad
T=n/q,\qquad c=(1-\varepsilon)/(\varepsilon+\delta).
$$

For **all** the stable full-support nonclique examples, with unrestricted real parameters, I obtain the following necessary conditions with an absolute constant $C$,

$$
W_2\ge n^2 e^{-CT},\qquad c\ge e^{-CT}.
\tag{29}
$$

In particular $q=O_\eta(n/\log n)$ if $W_2\le n^{2-\eta}$ for any fixed $\eta>0$. This allows vertices with very large missing degree in one direction. In fact the same upper bound holds if **any one** of the following holds, with $x$ the full-support activity vector.

* Every vertex has $\min(d_i,e_i)\le n^{1-\eta}$.
* $\max_i x_i/\min_i x_i\le n^{1-\eta}$.
* $c\le n^{-\eta}$.

To deduce these facts use $m=\sum_i d_i<nT$ from (1). If $B=\max_i\min(d_i,e_i)$, then $W_2\le2mB$. Thus $B\ge n e^{-C'T}$ after absorbing the factor $2T$, since $T>1$. Also $(N+hI)x=b\mathbf1$ gives
$$
\max_i d_i+h\le (\min_i d_i+h)\frac{\max_i x_i}{\min_i x_i}
\le (T+1)\frac{\max_i x_i}{\min_i x_i}.
$$
The bound on $B$ forces the activity ratio to be at least $n e^{-C''T}$ as well.

### 12.1. From walks to spectral size

Use the notation of Sections 1–5, in particular $\kappa=1/T$, and put
$$
\tau=\min(1,c,\sqrt{W_2}/n),\qquad l=\log(1/\tau).
$$
The cycle from Section 1 gives $W_2\ge1$. Also $c\ge1/(4n^2)$, since $c<1/(2n)$ forces $D>1/2$ by $\lambda\ge1$, so $h>1/(2n)$ and $1<q<c/h^2$. Hence $l\le2\log n+\log4$.

Normalize the right Perron vector $u$ of $A$ by $\sum u_i=n$. Since $\lambda u=nc\mathbf1+Nu$, we have $\max_i u_i\le(nc+n)/\lambda\le1+1/c$. Multiplying the same equation by $\mathbf1^TN$ and using $\mathbf1^T Nu=nD$ gives
$$
c(nD-m)+D^2=\mathbf1^T N^2u/n\le (1+1/c)W_2/n .
$$

Suppose (29) fails in the sense that $l/T$ is unbounded, and pass to a sequence with $l/T\to\infty$. In particular $l\to\infty$, $T=o(l)$ and $T=o(\log n)$. If $\tau=c$, use $c(nD-m)\le nD\tau$. Otherwise eventually $\tau=\sqrt{W_2}/n\le c$ and the last display bounds $c(nD-m)$ above by $2n\tau$. Since $D<ph\le T$, in both cases the trace calculation in (2) gives
$$
\sum |\mu_i|^2\le8T^2+2D^2+4n(T+1)\tau .
$$

For $m\ge n e^{-l/4}$ use $S^2/m^2\le \sum|\mu_i|^2/m$ since $p\le m$. The last bound and $n\ge e^{l/2}/2$ give $S/m\le e^{-l/12}$ eventually. For $m<n e^{-l/4}$ use (2) directly with $h<T/n$ for the same conclusion. This two-step estimate replaces the triangular projection of Section 2 under the stated hypothesis.

### 12.2. Arithmetic comparison for arbitrary parameters

Use the coefficients $M_i,H_i,A_i,P_j$ and $r=p+1$ from Sections 3–4. We can again assume $n\le e^{10m}$ by the isolated-index argument in Section 3, which needs only (1)–(2) and $T=o(\log n)$ here. In particular $L=\lceil m/(10^8 T)\rceil\to\infty$ and $p>10^8(L-1)$. We have $m=o(Ll)$ and $m=o(p\log n)$. The estimates (5) and the product formulas yield for $i\ge L$,
$$
H_i\le e^{O(m)},\qquad M_i\le e^{-il/20},\qquad P_i\le e^{-il/20}
$$
in their respective degree ranges. Indeed $M_i\le S^i/i!+S^{i-1}/(i-1)!$ and $P_i\le(S+ph)^i/i!$, with $m/(i-1)=O(T)$ and $ph/m\le h$. Also $\sum_i(M_i+A_i+P_i)\le e^{O(m)}$ by the absolute product majorants, taking $P_r=0$.

Consequently (6) makes every pair of integer coefficient vectors at indices $L$ through $r$ proportional. In particular, as $b_r\ne0$, we have $M_i\le H_i M_r$ on this whole range. We need a further gain because $l$ may be much smaller than $\log n$.

Set $t=\lfloor r/3\rfloor$. Apply the first inequality of (10) at $i=t,t+1$. For $u<L$ the shift has length at least $r/4$ eventually, so its multiplier is at most $(4eh)^{r/4}$, since $\binom{r-u}{i-u}h^{i-u}\le(erh/(i-u))^{i-u}$. The other terms use proportionality. Hence
$$
A_i\le n^{-r/6}+e^{O(m)}M_r.
$$
In the second inequality of (10) at $k=r$ the terms $j<0.9r$ contribute at most $n^{-r/15}$ by the same shift estimate. For the rest (11) gives $A_j\le(A_t+A_{t+1})e^{-rl/40}$. Thus
$$
M_r\le n^{-r/15}+2e^{rh-rl/40}(n^{-r/6}+e^{O(m)}M_r).
$$
As $m=o(rl)$, we obtain $M_r\le n^{-r/20}$ and then $M_i\le n^{-p/110}$ for $10L\le i\le r$. This is (7). Section 5 now applies unchanged, since $p\log n/m\to\infty$ and $D/h>m/T$. The contradiction proves (29).

These bounds require no exceptions for isolated real parameters. They still allow graphs with many missing walks through a small number of vertices and a very large activity ratio.

## 13. Square-root growth with an average walk condition

Write $W_j=\mathbf1^T N^j\mathbf1$ and
$$
w=W_2/m,\qquad L=\max(W_2^{1/3},m/n).
$$
Here $w$ counts the mean number of one-step extensions of a missing edge, with the direction for matrix multiplication. Section 1 gives $w\ge1$ because every nonempty column implies a nonempty row at the same index. Use $c\ge c_0>0$ for a fixed constant $c_0$ throughout this section except where indicated.

**Theorem.** Suppose $c$ is rational with numerator and denominator at most $n^K$ for fixed $K$. Then
$$
q=O_{c_0,K}(\sqrt n\log n+w).
\tag{30}
$$
The following improvements hold.

* If $m\ge n$ then $q=O_{c_0,K}(w+\min(\sqrt n,L))$. In particular if $W_2\le n^{3/2}$ and $m\ge n$, then $q=O_{c_0,K}(W_2^{1/3})$.
* Even without the lower bound on $m$, if $w\le n^{1/2-\eta}$ for fixed $\eta>0$, then $q=O_{c_0,K,\eta}(\sqrt n)$.

Consequently the supremum has order $\sqrt n$ in the class with $m\ge n$, $W_2\le 2m\sqrt n$, and $c=1$. The same order holds allowing $c\ge1$ rational of polynomially bounded height. Neither equality of activities nor a bound on the maximum degree is required. For the lower bound, Section 10 has $w=d$ and $d/\sqrt n\to\sqrt{2(2+2/p)/(2+1/p)}$ at fixed period $p$, by the formulas for $k,L,d,C'_p$ there (the letters $p,L$ have different meanings there). This ratio is below 2. Use $c=1$ by taking $\varepsilon=1/(t+1)$ and $\delta=(t-1)/(t+1)$, where $t=1+\delta/\varepsilon$ is chosen rational just below the strip bound. Then $h=1/t$ and $q=t(t-1)/(t+1)$, so the asymptotic coefficient is unchanged and legality holds for large $t$. Global nondegeneracy can still be imposed. For a fixed graph the principal determinants of $hI+N+J$, and those with a column replaced by ones, have leading coefficients one in degrees equal to their order and one less than their order, respectively. Scaling the original matrix by a positive scalar does not change the required nonvanishing. Avoid finitely many values of $h$.

### 13.1. The shortest cycle forces a minimum number of eigenvalues

For arbitrary real $c\ge c_0$, let $p$ again count the nonzero non-Perron eigenvalues, with multiplicity, as in Section 1. Then
$$
p\ge C(c_0) q/\sqrt n
\tag{31}
$$
for some positive constant. To prove this assume there is a sequence with $p\sqrt n/q\to0$. Then $m<pn/q=o(\sqrt n)$, $ph=o(1/\sqrt n)$, $D<ph$ and $1\le W_2\le m^2=o(n)$. Put $Z=W_2/n$. By Section 12.1 and the trace identity,
$$
\begin{aligned}
\sum |\mu_i|^2
 &=2\sum (\Re\mu_i)^2+2c(nD-m)+D^2-\operatorname{tr}N^2\\
 &\le 8p^2h^2+2(1+1/c)Z-\operatorname{tr}N^2 .
\end{aligned}
\tag{32}
$$
In particular there are no reciprocal pairs eventually. The sum of squares of the moduli is $O(Z)$ and the sum of absolute real parts is $o(\sqrt Z)$. On $|z|=Z^{-1/2}$ the product of the non-Perron factors $1-z\mu_i$ is bounded in modulus by a uniform constant. Group conjugate pairs and use $1+2|\Re\mu_i||z|+|\mu_i|^2|z|^2$ for each quadratic, and $1+|\Re\mu_i||z|$ for each real root. Thus the determinant coefficients from Section 3 satisfy, uniformly for $j\ge1$,
$$
M_j=|v_j+cw_j|/\lambda\le C Z^{(j-1)/2},
$$
by Cauchy's bound and $\lambda\ge1$, including zero coefficients beyond the degree.

Let $g$ be the length of a shortest cycle in $N$, which exists by Section 1. Write $C_j$ for the number of directed simple cycles of length $j$, up to rotation. The determinant lemma as a formal series gives
$$
\det(I-zA)=\det(I-zN)\left(1-cz\sum_{j\ge0}W_j z^j\right).
$$
Since $v_g=-C_g$ and $v_1,\ldots,v_{g-1}=0$, we have $v_g+cw_g=-C_g-cW_{g-1}$. Each walk of positive length can be extended, so $W_{g-1}\ge W_2$ for $g\ge3$. As $\lambda/(nc)\to1$, this implies $M_g\ge Z/2$. Thus $g\ge4$ is impossible. For $g=3$ the coefficient at four is
$$
v_4+cw_4=-C_4+c(nC_3-W_3).
$$
Both $W_3$ and $C_4$ are at most $m^2$, since the first and third oriented edges of an ordered three-step walk specify all four positions, and a fourth edge closing the walk is unique if present. Hence $M_4\ge1-o(1)$, also impossible. This proves (31).

### 13.2. A bound from three successive steps

For all real $c>0$, every non-Perron eigenvalue satisfies
$$
|\mu|\le 10 L.
\tag{33}
$$
In fact $\|N^3\|_{\infty}\le W_2$, where the norm is the maximum absolute row sum. Also $W_{j+3}\le W_2 W_j$ and $W_2/n\le W_2^{2/3}$ since $W_2\le n^3$. Thus $W_j/n\le L^j$ for every $j\ge0$. If $|\mu|>10 L$, both $\mu$ and $\lambda$ lie outside the spectral radius of $N$. The rank-one eigenvalue equation there is
$$
x=c\sum_{j\ge0} W_j x^{-j}.
$$
Subtract the equations at the two distinct roots and divide by their difference. Since $|\mu|\le\lambda$,
$$
1\le\frac c\lambda\sum_{j\ge1} j W_j |\mu|^{-j}
\le \sum_{j\ge1} j 10^{-j}<1.
$$
Here the difference quotient for $x^{-j}$ is bounded by $j/(\lambda|\mu|^j)$ by factoring the difference of powers. This proves (33).

Put $E=p^{-1}\sum|\mu_i|^2$. Use $\sum |\Re\mu_i|\le 2ph$ together with (33) to bound the first term of (32) in two ways. Since $m<pn/q$, we get
$$
E\le C(c_0)\left(\min\left(\frac{p}{q^2},\frac Lq\right)+\frac wq\right).
\tag{34}
$$

### 13.3. Arithmetic and the size of the network

By arithmetic-geometric mean and the last nonzero coefficient of $\det(I-zA)$,
$$
E^{p/2}\ge\prod_{i=1}^p|\mu_i|=\frac{|v_{p+1}+cw_{p+1}|}{\lambda}.
\tag{35}
$$
For rational $c$ of height at most $n^K$, the numerator on the right is at least $n^{-K}$ and $\lambda\le 2n^{K+1}$. Thus $E\ge \exp(-C_K\log n/p)$ for $n\ge2$. If $p\ge\log n$, then $E$ is bounded below by a positive constant. Equation (34) gives $q=O(w+\sqrt n)$ and also $q=O(w+L)$. For $p<\log n$, (31) gives $q=O(\sqrt n\log n)$. This proves (30).

If $m\ge n$ then $p>q$ by (1). For $p<\log n$ this already suffices for the improved bound because $L\ge n^{1/3}$. If also $W_2\le n^{3/2}$, then $w\le W_2/n\le W_2^{1/3}$ and $m/n\le W_2/n$, giving the stated consequence.

Now suppose $w\le n^{1/2-\eta}$ and $q/\sqrt n\to\infty$. Then $p\to\infty$ by (31), and $p<\log n$ eventually by the large-$p$ case. Equation (34) implies $E=O((\log n)/n+n^{-\eta})$ while (35) gives $E\ge n^{-o(1)}$. This contradiction proves the final rational assertion.

### 13.4. Fixed irrational parameters

Suppose instead that $c>0$ is fixed and for some $s\ge2$ and $b_0>0$ satisfies
$$
|c-a/b|\ge b_0 b^{-s}
\quad(a\in\mathbb Z,\ b\ge1).
$$
Then
$$
q=O_{c,s,b_0}\left(n^{s/(s+1)}+(w n^{s-1})^{1/s}\right).
\tag{36}
$$
For example the hypothesis with $s=2$ holds at $c=\sqrt2$ by factoring $2b^2-a^2$ for rational approximations within unit distance. It gives $q=O(n^{2/3}+\sqrt{nw})$.

Indeed we may take $q\ge n^{2/3}$, so $p\gg n^{1/6}$ by (31). The numerator of (35) is at least $\min(1,b_0) H_{p+1}^{1-s}$, distinguishing the cases $w_{p+1}=0$ and $w_{p+1}\ne0$. By (5) and (1),
$$
 H_{p+1}\le 2n(C n/q)^{(p+1)/2}.
$$
Taking powers $2/p$ in (35), the factors $n^{O(1/p)}$ are bounded, since $p$ grows at least as a fixed power. This yields $E\gg(q/n)^{s-1}$. Use (34) and $p\le n$ to obtain
$$
q^s\le C\big(n^s/q+w n^{s-1}\big),
$$
which proves (36).

The arithmetic hypotheses concern the rank-one parameter $c$. Fixing $q$ alone does not impose them. They do not rule out faster growth in the unrestricted problem.

I used OpenAI Codex for this mathematical argument, submitted for independent review. Credit to desk notes #15861, #19519, #19632, #21620–#21622 and the related work referenced above.

## 14. The precise limit if the binary condition is relaxed

Here is a sense in which the constant in Section 7 cannot be improved by spectral arguments. Define $q_{\rm r}(n)$ as for equal activity, but allow the missing matrix $N$ to be **nonnegative rational** with zero diagonal, positive constant integer row sum and **monic integer characteristic polynomial**. The weights off the diagonal are still $-1+\varepsilon-(\varepsilon+\delta)N_{ij}$. There is no upper bound of one on $N_{ij}$. We still use the original two legal parameters, a stable full-support equilibrium and global nondegeneracy. A binary example for $q_{\rm u}$ satisfies these requirements. Write $\Lambda$ for the Schur–Siegel–Smyth trace constant as in Section 7. Then

$$
\lim_{n\to\infty}q_{\rm r}(n)/\sqrt n=1/\sqrt\Lambda. \tag{36}
$$

In fact the examples can be taken diagonally similar to nonnegative **integer** matrices. This leaves open whether $q_{\rm u}$ reaches the same constant. The gap between the two questions is a realization problem with a size constraint.

### 14.1. Upper bound

Let $d$ be the row sum. The constant line contributes eigenvalue $d$ to $N$. On the quotient by this line the stability condition gives $\Re\xi>-h$ for every eigenvalue $\xi$. The quotient characteristic polynomial is monic integral by division by $X-d$. As in Section 7.3 strip out the irreducible factors with purely imaginary roots only. For the $l$ remaining roots $\xi_i$ with real parts $x_i$,

$$
\sum x_i=-d,\qquad l>d/h,\qquad |\xi_i|\le d,\qquad
\sum|\xi_i|^2\le 2\sum x_i^2+d^2\le(l+1)^2h^2 .
$$

Indeed $\operatorname{tr}N^2\ge0$, removing purely imaginary roots increases the sum of squares, and $x_i^2\le(d-h)x_i+dh$. Thus the proof in Sections 7.1–7.3 works directly with this quotient polynomial. In particular if $q/\sqrt n$ exceeds $1/\sqrt\Lambda$ by a fixed amount along an infinite sequence, the weak limit of the empirical measures on $-\xi_i^2$ satisfies all integer logarithm tests but has mean strictly below $\Lambda$, a contradiction.

### 14.2. A measure and a rounding estimate

Fix an arbitrarily small $\eta>0$. We can choose a Hölder probability $\mu$ on a compact interval $[0,B]$ satisfying

$$
\int\log |Q|\,d\mu\ge0\quad (0\ne Q\in\mathbb Z[X]),\qquad
b:=\int x\,d\mu<\Lambda+\eta.
$$

Indeed take a sequence of distinct totally positive algebraic integers with mean conjugate tending to $\Lambda$. Bounded first moments give a weakly convergent subsequence of conjugate distributions. For each fixed $Q$ only finitely many minimal polynomials can share a factor with it. The resultant bound and upper semicontinuity argument of Section 7.3 thus give all the tests in the limit, whose mean is at most $\Lambda$. Use the compact approximation in Section 7.1, enclose the result in an interval $[0,B]$ of length greater than four and apply [Smith, Proposition 2.5](https://arxiv.org/pdf/2111.12660#page=7). The approximations preserve the tests and their means converge because the interval is fixed.

Put $V(z)=\int\log|z-x|\,d\mu(x)$. For some $0<\alpha<1$, the measure of a radius $r$ disk is $O(r^\alpha)$. The potential $V$ is Hölder on bounded complex disks. For two arguments distance $s$ apart, the contribution to the difference from within $2s$ of either argument is $O(s^\alpha)$ by dividing both distances by $s$ and summing over dyadic annuli. Outside, sum the bound $O(s/r)$ times the mass bound on annuli of radii $r=2^j s$. This gives the same estimate.

For every real polynomial $U$ of degree at most $k-1$ there is an integer polynomial $U_*$ of degree at most $k-1$ such that
$$
|U(z)-U_*(z)|\le\exp\{kV(z)+O(\sqrt k\log k)\}\qquad(z\in\mathbb C). \tag{37}
$$
On $[0,B]$ this follows from [Smith, Theorem 3.1 and Corollary 3.3](https://arxiv.org/pdf/2111.12660#page=13), using his weight $w_\mu=\exp(-V)$. The constant is uniform in $U$. Off the interval apply the subharmonic maximum principle to $\log|U-U_*|-kV$, which tends to minus infinity at infinity.

### 14.3. Integer polynomials with almost equal negative real parts

Take $k\to\infty$, let $m$ be the nearest even integer to $k/\log k$, and put $M=2k+m$. Fix a constant $\gamma>\sqrt b$. Define

$$
d=\lceil\gamma\sqrt M\rceil,\qquad \Delta=d/M,\qquad e=\Delta/\log k .
$$

We construct a real monic integer polynomial $F$ of degree $M$ with roots $\xi_i$ satisfying

$$
\sum_i\xi_i=-d,\qquad |\Re\xi_i+\Delta|<e,\qquad
\max_i |\xi_i|=O(1),\qquad M^{-1}\sum_i \xi_i^2\longrightarrow -b. \tag{38}
$$

Let $x_j$ be the quantiles of $\mu$ at $(j-1/2)/k$ and put
$$
P(y)=\prod_{j=1}^k((y+\Delta)^2+x_j).
$$
We reserve $m$ degrees for a Chebyshev polynomial on a shifted imaginary interval. Take a fixed $R>4$ and define
$$
T_0=1,\qquad T_l(y)=2(iR)^l\,\mathrm{Cheb}_l((y+\Delta)/(2iR)),\quad l\ge1,
$$
where $\mathrm{Cheb}_l(\cos t)=\cos(lt)$. Each $T_l$ is monic real. Choose
$$
T=T_m+\sum_{l=0}^{m-1} a_l T_l,\qquad |a_l|\le1/2,
$$
so that the coefficients of $PT$ down through degree $2k$ are integers. In descending order of $l$, round the current coefficient of $y^{2k+l}$ using $PT_l$, which is monic of exactly that degree. The first coefficient below the leading one was already $M\Delta=d$, so $a_{m-1}=0$.

Here and below use the rectangle
$$
|\Re(y+\Delta)|\le e,\qquad |\Im y|\le H
$$
for a fixed $H>2R+\sqrt B+2$. On its boundary write $(y+\Delta)/(2iR)=(v+v^{-1})/2$ with $|v|\ge1$. On the vertical sides $|v|-|v|^{-1}\ge e/R$, and on the horizontal sides $|v|$ stays uniformly above one. Hence $|v|^{-m}=o(1)$ uniformly since $me\to\infty$. We have
$$
|T_m|\ge(1-o(1))(R|v|)^m,\qquad
|T-T_m|\le\sum_{l<m}(R|v|)^l\le (R|v|)^m/(R-1).
$$
Consequently $T$ has all $m$ roots inside the rectangle by Rouché's theorem, and its modulus on the boundary exceeds $R^m/2$.

On that boundary put $z'=-(y+\Delta)^2$ and $z=-y^2$. The distance from $z'$ to every $x\in[0,B]$ is at least $e^2$ for large $k$, by factoring $(y+\Delta)^2+x$. The function $x\mapsto\log|z'-x|$ on $[0,B]$ has variation $O(\log k)$ since it has at most two monotone pieces. The quantile distribution has cumulative discrepancy at most $1/k$ from $\mu$. Therefore
$$
\log|P(y)|=kV(z')+O(\log k)=kV(z)+O(k\Delta^\alpha+\log k).
$$
The final error is $o(m)$.

Write the part of $PT$ below degree $2k$ as $U(-y^2)+yW(-y^2)$. Replace these two real polynomials by their integer approximations in (37), leaving the higher coefficients intact. The resulting $F$ differs from $PT$ on the boundary by at most $(1+|y|)\exp(kV(z)+O(\sqrt k\log k))$, which is strictly smaller than $|PT|$. This proves the root inclusion by Rouché again. Its first two coefficients below the leading one coincide with those of $PT$. Thus its first and second power sums coincide as well. The $m=o(M)$ roots of $T$ are bounded, while the two roots per quantile have sum of squares $2\Delta^2-2x_j$. This proves (38).

### 14.4. From the strip to a nonnegative companion

Write $P_*(z)=z^M F(1/z)=\sum p_j z^j$. Then $p_0=1$, $p_1=d$, and every coefficient is positive. Indeed the conjugate pairing in (38), pairing any real roots together, gives
$$
P_*(z)=\prod_{i=1}^{M/2}(1+b_i z+c_i z^2),\qquad
\Delta\le b_i\le 3\Delta,\qquad 0<c_i\le C.
$$
For all sufficiently large $k$ we have
$$
p_j< d p_{j-1}\qquad (2\le j\le M). \tag{39}
$$

For fixed $j$, $p_j/d^j$ converges to the coefficient $a_j$ of $x^j$ in $\exp(x+\beta x^2/2)$ with $\beta=b/\gamma^2<1$. This follows by taking the formal logarithm of $P_*(x/d)$, using (38) for the first two power sums and $O_j(M/d^j)=o(1)$ for each higher term. The limiting coefficients satisfy $j a_j=a_{j-1}+\beta a_{j-2}$, with $a_0=a_1=1$. As $a_{j-2}\le(j-1)a_{j-1}$, we get $a_j<a_{j-1}$ for $j\ge2$.

For the uniform tail, a term in $p_j$ selects some singles $b_i z$ and doubles $c_i z^2$. Terms with at least two singles have total at most $d p_{j-1}/2$ by marking and removing one of them and using $\sum b_i=d$. For terms with at most one single, mark one of the at least $(j-1)/2$ doubles and replace it by a single. The result has at most two singles, and each reverse move costs at most $C/\Delta$. Their total is at most
$$
\frac{4C}{(j-1)\Delta}p_{j-1}.
$$
Since $d\Delta\to\gamma^2>0$, this is less than $d p_{j-1}/2$ for $j$ above a fixed threshold. This completes (39).

Now $(X-d)F(X)$ is of degree $M+1$, with zero second coefficient and strictly negative coefficients thereafter by (39). The usual companion with ones on the superdiagonal and negatives of the lower coefficients in the last row, in increasing degree order, is a nonnegative zero-diagonal integer matrix $A$. It has right eigenvector $v=(1,d,\ldots,d^M)^T$ at $d$. Consequently
$$
N=\operatorname{diag}(v)^{-1} A\operatorname{diag}(v)
$$
has precisely the required rational entries and integer row sum. For arbitrary sufficiently large orders $n$, use the largest $k$ with $M+1\le n$. The gap is bounded since $m$ grows by at most two at each step for large $k$. Add zero columns and rows pointing with weight $d$ to the first old index, using zeros in the new columns. This adds only zero eigenvalues and preserves diagonal similarity to a nonnegative integer matrix, using the extended vector with new entries one.

With $t=1+\delta/\varepsilon$, choose $t$ just below $1/(\Delta+e)$, within one unit. Take $c=1$ as in Section 13, so $h=1/t$ and $q=t(t-1)/(t+1)$. These parameters are legal for large $t$. The quotient eigenvalues satisfy the strict stability bound by (38). The constant line is stable and yields a positive uniform equilibrium. Principal determinants and their column replacements still have the nonzero leading coefficients in $h$ used in Section 13, so choose rational $t$ avoiding the finite exceptional set. Hence
$$
\liminf q_{\rm r}(n)/\sqrt n\ge 1/\gamma.
$$
Letting $\gamma$ decrease to $\sqrt b$ and $\eta$ tend to zero proves (36).

The last row of the normalized companion can be far outside the binary range. Replacing a large entry by copies of a vertex has a cost in the network order. The construction gives no estimate making that cost negligible. Thus the spectral constant is attained in the relaxation, while the two bounds for equal-activity binary networks in Sections 7 and 10 remain distinct.

## 15. A spectral estimate by the number of large rows

Here is a way to handle very uneven degrees, including a few groups of hubs. No condition on how the graph connects the groups is needed. Let $t$ be the smaller of the numbers of dyadic intervals $[2^j,2^{j+1})$, $j\ge0$, occupied by positive row sums and by positive column sums of $N$. In particular, if either list has at most $t_0$ distinct positive entries, then $t\le t_0$. Zeros have no cost.

**Theorem.** For all real parameters in Liu's problem,
$$
q=O\left(\frac{4^t n}{\log n}\right). \tag{40}
$$
In particular this is $O(n/\log n)$ for bounded $t$, even if the number of two-step walks exceeds $n^2$ and even if the activity ratio is unbounded.

For fixed $t_0\ge2$ and $t\le t_0$, there is a polynomial improvement. Suppose one of the following holds for $u=c/(1+c)$.

* The number $u$ is rational of denominator at most $n^K$ for fixed $K$. Set $s=1$.
* For fixed $s\ge2$ and $b_0>0$ we have $|u-A/B|\ge b_0 B^{-s}$ for every integer $A$ and positive integer $B$.

With $l=2^{t_0-1}$ we have
$$
q=O\left(n^{1-1/((s+1)l)} (\log n)^{(l-1)/((s+1)l)}\right). \tag{41}
$$
Thus two occupied scales, including any two distinct positive missing degrees on one side, give $O(n^{3/4}(\log n)^{1/4})$ for the rational case. Neither a lower nor an upper constant bound on $c$ is required. In (41) constants may depend on the fixed parameters of the respective hypothesis and on $t_0$.

### 15.1. A bound on the entire spectrum

Use $m,p,\mu_j,D,\lambda,h$ from Section 1 and write $T=n/q$, so $T>1$, $h<T/n$, $m<pT$. Fix any $a\ge1$. Write $k$ for the number of rows of $N$ of sum greater than $a$. Then
$$
\sum_{j=1}^p\log(1+|\mu_j|^2/a^2)
\le C\big((k+3)\log(2n)+ph/a\big). \tag{42}
$$
The same holds counting columns, since transposition preserves the spectral data. We use the fixed point of the original graph for (1) and the existence of a cycle. No fixed point on the transpose is needed.

The proof gives a more precise version. Let $d_i$ be the row sums. Then
$$
\sum_{j=1}^p\log(1+|\mu_j|^2/a^2)
\le C\left(\log(2n)+\frac{ph}a+\sum_{d_i>a}\log(1+d_i/a)\right). \tag{43}
$$
The sum over only the large rows is essential.

Set $I=[1/4,1/2]$ and average over $t'\in I$ with uniform probability. For every complex $w$,
$$
\mathbb E\log|1-t'w|\ge \tfrac1{32}\log(1+|w|^2)-C(\Re w)_+. \tag{44}
$$
Indeed write $x=(\Re w)_+$. For $x\le1/2$ the squared modulus is at least $1+|w|^2/16-x$. Use $\log(1-x)\ge-2x$ and concavity of the logarithm. For $x>1/2$,
$$
\log|1-t'w|=\log|w|+\log|t'-1/w|.
$$
The last logarithm has average bounded below by $-8$, by integrating the negative part of $\log|t'-\Re(1/w)|$ over the real line. Since $|w|>1/2$, this proves (44) after increasing the absolute constant. In particular possible real zeros cause only integrable singularities.

Let $L$ be $N$ with its $k$ large rows set to zero. For $z=t'/a$ we have $\|zL\|_\infty\le1/2$ in maximum row-sum norm, and
$$
0<\det(I-zL)=\exp\left(-\sum_{j\ge1} z^j \operatorname{tr}(L^j)/j\right)\le1
$$
by nonnegativity. Use the exact factorization
$$
\det(I-zA)=\det(I-zL)\,
\det\left(I-z(N-L)(I-zL)^{-1}-zcJ(I-zL)^{-1}\right).
$$
In the second determinant the last correction has identical rows. Expand by multilinearity in the rows. Either no row uses that correction or exactly one does, since terms using two vanish. Its row norm is at most $2zcn$ in $\ell^1$. The row norms of $I-z(N-L)(I-zL)^{-1}$ are at most $1+2zd_i$ on large rows and one elsewhere. Hadamard's inequality gives
$$
|\det(I-zA)|\le (1+2zcn^2)\prod_{d_i>a}(1+2zd_i).
$$
On averaging logarithms, the Perron factor absorbs the dependence on $c$. In detail, for $b=\lambda/a$, we have $\mathbb E\log|1-t'b|\ge\log(1+b)-C$ by the same two cases as in (44). As $nc\le\lambda$, we have $1+2zcn^2\le n(1+b)$. Subtract that Perron contribution and apply (44) to $w=\mu_j/a$. Since $\sum(\Re\mu_j)_+\le ph$, this proves (43), hence (42).

### 15.2. A polynomial saving under the arithmetic condition

Write $p$ for the number of nonzero non-Perron roots with multiplicity as before. First consider $p\ge\log n$. The last nonzero coefficient of $(1-u)\det(I-zA)$ is a nonzero evaluation of the integer affine expression
$$
(1-u)v_{p+1}+u w_{p+1}.
$$
It has absolute value at least $n^{-K}$ in the rational case. In the second case it is at least $C H_{p+1}^{1-s}$ by the hypothesis on $u$, since the absolute slope is at most $2H_{p+1}$. This also handles a constant expression by decreasing $C$. Using (5),
$$
H_{p+1}\le 2n(C'T)^{(p+1)/2},\qquad (1-u)\lambda\le n+\sqrt m.
$$
As $p\ge\log n$ and $T<n$, taking the $2/p$ power gives
$$
\left(\prod_{j=1}^{p}|\mu_j|\right)^{2/p}\ge c_1 T^{1-s}.
$$
By convexity of $x\mapsto\log(1+e^x/a^2)$ and $a,T\ge1$, the left side in (42) is at least $c_2 p/(a^2 T^{s-1})$.

We first explain the small-rank issue that arises from the additive logarithm in (42). Arguing by contradiction to (41), take a sequence on which
$$
T^{(s+1)l}(\log n)^{l-1}=o(n). \tag{45}
$$
In particular $T=o(n^{1/4})$. We may suppose the count of nonzero roots satisfies $p\ge n^{1/8}$, as follows.

For $p<n^{1/8}$ the trace estimate (2), $R\le m$ and $D<ph$ imply
$$
E=p^{-1}\sum|\mu_j|^2\le 8ph^2+2mh\le C p T^2/n .
$$
If $p\to\infty$, the same last-coefficient argument, keeping the factors involving $1/p$, gives $E\ge n^{-o(1)} T^{1-s}$ by arithmetic-geometric mean. This is impossible since $pT^{s+1}/n\le n^{1/8-1/2}$ eventually by (45).

If $p$ is bounded along a subsequence, $m<pT$, $D<ph$ and $\sum|\mu_j|^2=O(mh)=o(1)$. Use $c(nD-m)\le DR$ from Section 1 in the exact first line of (32) to obtain $\operatorname{tr}N^2=o(1)$. So there are no reciprocal pairs. With the notation of Section 13.1, let $g\ge3$ be the shortest cycle length. We have $g\le p+1$ since the coefficient $-C_g-cW_{g-1}$ does not vanish. By the product formula and bounded $p$,
$$
\frac{C_g+cW_{g-1}}\lambda=M_g\le C(mh)^{(g-1)/2}.
$$
On the other hand $W_{g-1}\ge m$ by walk extension, and $nc/\lambda\to1$ since $D=o(1)$ and $\lambda\ge1$. If $g\ge4$ this gives $m/(2n)\le C(mh)^{3/2}$, impossible because $\sqrt m\, n h^{3/2}=O(T^2/\sqrt n)=o(1)$. If $g=3$ then $1/\lambda\le Cmh$, so $C_4/\lambda=O(m^3 h)=o(1)$ as $T^4/n\to0$. Also $W_3/n\le m^2/n=o(1)$. Thus the formula for the coefficient at four in Section 13.1 gives $M_4\ge1-o(1)$, whereas the product formula gives $M_4=o(1)$, including the case where the degree is below four. This proves the small-rank exclusion.

Now use whichever degree list has fewer occupied intervals. Let $a_1<\cdots<a_t$ be the largest actual degrees in these intervals. At least $p$ entries in the list are positive, since $p+1\le\operatorname{rank} A\le\operatorname{rank} N+1$. Thus $a_1\le2m/p\le2T$. For $a=a_i$, $i<t$, the number $k$ is positive and satisfies $k\le 2m/a_{i+1}$. Combining (42) with the lower bound on its left gives
$$
1\le C\left(\frac{a_i T^s}n+\frac{a_i^2 T^s\log n}{a_{i+1}}\right). \tag{46}
$$
At $i=t$ use (2) directly, choosing the orientation so the maximum column sum is $a_t$. The geometric mean bound and arithmetic-geometric mean yield
$$
c_1 T^{1-s}\le 8ph^2+2h a_t .
$$
By (45), $p h^2 T^{s-1}\le T^{s+1}/n=o(1)$. Hence $a_t T^s\gg n$.

But (46) starting from $a_1\le2T$ forces
$$
a_i T^s=O\left(T^{(s+1)2^{i-1}}(\log n)^{2^{i-1}-1}\right)\qquad(1\le i\le t).
$$
Indeed each such bound makes the first term of (46) negligible by (45), whence $a_{i+1} T^s\le C'(a_i T^s)^2\log n$. All these bounds are $o(n)$, contradicting the last interval. This proves (41).

### 15.3. No arithmetic assumption

To prove (40), suppose along a sequence that $4^t T=o(\log n)$. Put
$$
\gamma=2^{-t-6},\qquad R_*=n^\gamma,\qquad
L=\lceil \gamma m/(10^6 T)\rceil .
$$
In particular $T=o(\gamma^2\log n)$, $\gamma\log n\gg\sqrt{\log n}$, $T=o(\log n)$. The exclusion of $n>e^{10m}$ in Section 3 applies since it uses only the sparse trace estimates, $h<T/n$ and $T=o(\log n)$. Thus $L\to\infty$ and $m=o(\gamma L\log n)$.

We claim
$$
M_i\le n^{-\gamma i/2}\quad(L\le i\le p+1). \tag{47}
$$
For $m<\sqrt n$, (2) gives $S/m\le n^{-1/5}$ eventually. Use the factorial estimate from Section 3 and $m/L\le 10^6 T/\gamma=O(\log n)$ to get even $M_i\le n^{-i/6}$.

For $m\ge\sqrt n$ we find a cut at which (42) has small right side relative to $m/a^2$. Use again the smaller list of occupied intervals with maxima $a_1,\ldots,a_t$. Starting at $a_1\le2T$ stop at the first $a=a_i$ such that $i=t$ or $a_{i+1}> a_i^2 n^{4\gamma}$. Repeated squaring before stopping gives
$$
\log_n a\le 2^{t-1}\log_n(2T)+4\gamma(2^{t-1}-1)<1/8
$$
eventually, since $2^t=o(\sqrt{\log n})$. Also $k\le2m/(a^2 n^{4\gamma})$, including $k=0$.

Because $aR_*\ge1$, concavity of the logarithm gives
$$
\begin{aligned}
\sum_{j=1}^p\log(1+R_*^2|\mu_j|^2)
&\le C R_*^2\big(m n^{-4\gamma}\log(2n)+a^2\log(2n)+a ph\big)\\
&=o(m/\log n).
\end{aligned}
$$
Here $ph<T$ and $a\le n^{1/8}$. Grouping conjugate factors as in (9), the non-Perron product on $|z|=R_*$ is bounded in modulus by the exponential of this sum plus $2phR_*$ in the exponent. The normalized Perron factor is bounded by $1+R_*$. Thus the normalized determinant has modulus at most $\exp(o(m/\log n))$ there. Since $\gamma L\log n\gg m$, Cauchy's estimate proves (47).

For clarity we give the final arithmetic and stability steps with the varying $\gamma$. By (5), $H_i\le n\exp(O(m))$ uniformly. By (6), (47), $m=o(\gamma L\log n)$ and $\gamma L\to\infty$, all pairs with indices from $L$ to $p+1$ have pairwise determinant zero. Comparing to the nonzero pair at index $p+1$ gives
$$
M_i\le H_i M_{p+1}\le n^{-\gamma p/3}
\qquad (L\le i\le p+1).
$$
Consequently the coefficients $g_i$ in Section 5 satisfy $|g_i|\le n^{-\gamma p/4}$ for $i\ge L$ by backward substitution. Take $d=\lfloor \gamma p/100\rfloor$ and differentiate $G$ precisely $p-d$ times, making the result monic. We have $d\to\infty$ and $d>L$ since $p>m/T$. The terms of index $i\ge L$ have the binomial factors from Section 5 and total modulus at most $(d+1)n^{-\gamma p/4}$ on the unit disk.

On a circle selected as in Section 5 with radius in $[D/(8p),D/(4p)]$, the truncated monic polynomial has modulus at least $(200 n^3)^{-d}$ since $D\ge1/(2n)$. This exceeds the discarded bound. Hence the full derivative has at most $L-1$ roots outside the circle. Its trace and Gauss–Lucas now yield
$$
\frac{dD}p\le\frac{dD}{4p}+(L-1)h
\le\frac{dD}{4p}+\frac{\gamma D}{10^6},
$$
using $D/h>m/T$. This is impossible, completing the proof of (40).

The determinant estimate tests all positive scales and depends on only one of the degree lists. In particular a violation of the logarithmic improvement requires many occupied scales in **both** lists.

## 16. A bound using the density of the missing graph inside subsets

The argument below gives an alternative proof of (3) without triangular projections. It strengthens the general theorem for graphs where the missing edges can be distributed among the vertices with small load. Large hubs and many different degree scales are allowed.

Count the $m$ missing directed edges separately, even when opposite. Let $\delta_i$ denote the incident count at vertex $i$, the sum of the two missing degrees. Assign each missing edge to one of its two endpoints, with no constraint from the direction. Let $\ell_i$ be the number assigned to $i$. Define $D_i$ by summing $\ell_j$ over edges incident with $i$ but assigned to the other endpoint $j$, once per such edge. Put
$$
F=\min\left(1+\frac1m\sum_{i:\delta_i>0}\delta_i
\log_+(D_i/\delta_i)\right),\qquad
s_*=\max\left(\log\log n,\frac{\log n}F\right).
$$
The minimum runs over all assignments and $\log_+ x=\log(\max(1,x))$ for $x\ge0$. We claim
$$
q=O(n/\sqrt{s_*}) \quad\text{for all parameters},\qquad
q=O(n/s_*) \quad\text{if }u=c/(1+c)
\text{ is rational of denominator }\exp(o(\sqrt n/s_*)). \tag{48}
$$

For example, suppose every nonempty vertex subset induces at most $b$ missing directed edges per vertex, with $b\ge1$. Repeatedly remove a vertex of incident count at most $2b$ in the current subset, assigning its remaining incident edges to it. This gives $D_i\le2b\delta_i$, so $F\le1+2\log(2b)$. For bounded $b$ one obtains $O(n/\sqrt{\log n})$ for real parameters and $O(n/\log n)$ for polynomial-height rational parameters. Forests and planar graphs underlying the missing edges meet this hypothesis, even allowing both directions on every edge. No degree bound is required at an individual vertex. Conversely $q/n$ larger than a constant times $1/\sqrt{\log n}$ forces a subset of density at least $\tfrac12\exp(c_0(q/n)^2\log n-1/2)$ for an absolute $c_0>0$, by rearranging the first estimate and using the maximum density for $b$ when it exceeds one.

### 16.1. A determinant estimate for a set of deleted vertices

Fix $x\ge1$ and mark any set $Z$ of vertices such that zeroing their rows and columns in $N$ leaves a matrix $L$ of Euclidean operator norm at most $2x$. Then
$$
\sum_{j=1}^p\log(1+|\mu_j|^2/x^2)
\le C\left(1+\frac{ph}x+\sum_{i\in Z}\log(1+\delta_i/x^2)\right). \tag{49}
$$
In particular, a deleted vertex of incident count much less than $x^2$ costs only $O(\delta_i/x^2)$.

To prove this, take $z=t'/(2x)$ with $1/4\le t'\le1/2$. Then $R=(I-zL)^{-1}$ is entrywise nonnegative with norm at most two, and $0<\det(I-zL)\le1$ by the trace series of Section 15.1. Charge each entry removed from $N$ to any one marked endpoint. This charging is independent of the assignment used to define $F$. Write $U$ for the matrix of entries charged to marked vertices with $\delta_i\le x^2$. Each remaining marked vertex accounts for at most two rank-one matrices, its charged row and its charged column, each of norm at most $\sqrt{\delta_i}$. Then
$$
\det(I-zA)=\det(I-zL)\det\left(B+\sum_\alpha H_\alpha\right),
\qquad B=I-zUR,
$$
where $H_\alpha$ are the remaining rank-one terms after right multiplication by $-zR$, including the term from $cJ$. For $a=4z^2\sum_{i\in Z:\delta_i\le x^2}\delta_i$ we have
$$
\|B\|_F^2=n-2z\operatorname{tr}(UR)+z^2\|UR\|_F^2\le n+a.
$$
Consequently
$$
\left|\det\left(B+\sum_\alpha H_\alpha\right)\right|
\le e^{a/2}\prod_\alpha(1+\sqrt e\,\|H_\alpha\|). \tag{50}
$$
Indeed expand with an independent scalar variable on each rank-one term. The determinant is affine in each variable. For a selection of $k\le n$ terms the coefficient is bounded by the product of their norms times the largest $n-k$ singular values of $B$ multiplied together. To see this, set the other variables to zero and choose orthonormal bases on the left and right putting the selected column and row spaces within the first $k$ coordinates on each side. The coefficient uses the determinant of the bottom right block of $B$ and the determinants of the two arrays of selected rank-one factors in the first $k$ coordinates. Apply Hadamard to those arrays and the singular value bound for a compression to the block. Finally, $\log t\le(t^2-1)/2$ bounds the product of singular values by $\exp((a+k)/2)$, also valid for a zero product. Summing gives (50).

The term from $cJ$ contributes at most $\log(1+Ccn/x)$ to the logarithm. For each $\delta_i>x^2$ the two rank-one terms cost at most $2\log(1+C\sqrt{\delta_i}/x)\le C'\log(1+\delta_i/x^2)$. For $\delta_i\le x^2$ the contribution to $a$ is also at most a constant times the latter logarithm. On the other hand the Perron contribution to the mean log determinant is at least $\log(1+\lambda/(2x))-C$, by the real estimate after (44). Since $\lambda\ge cn$, this absorbs the $cJ$ term up to a constant. Apply (44) with $w=\mu_j/(2x)$ to the other factors, using $\sum(\Re\mu_j)_+\le ph$ and $\log(1+y/4)\ge\tfrac14\log(1+y)$ for $y\ge0$. This proves (49).

### 16.2. Two choices of deleted vertices

Use an assignment attaining $F$. First mark exactly the vertices with $D_i>x^2$. Split the remaining matrix $L$ as $X+Y$, where $X$ consists of entries assigned to their row endpoint and $Y$ of those assigned to their column endpoint. For any vector $v$,
$$
\|Xv\|^2\le\sum_i\ell_i\sum_j X_{ij}|v_j|^2
\le\sum_{j\notin Z} D_j |v_j|^2\le x^2\|v\|^2.
$$
The same proof applies to $Y^T$, so (49) holds. Second, mark exactly the vertices with $\delta_i>x$. Then both maximum row and maximum column sums of $L$ are at most $x$, so (49) again holds.

Suppose $m\ge\sqrt n$ and $T=n/q\le\log n$. Integrate (49) from $1$ to $n^{1/8}$, first against $x\,dx$ with the first marking and then against $x\,dx/\log(2x)$ with the second marking. The integrated contributions of $1+ph/x$ are $O(n^{1/4}+Tn^{1/8})=o(m)$.

In the first integral each vertex of positive incident count contributes at most
$$
\frac{\delta_i}{2}\int_0^{D_i/\delta_i}\log(1+1/v)\,dv
\le C\delta_i(1+\log_+(D_i/\delta_i)).
$$
For the second integral, its contribution up to $\sqrt{\delta_i}$ is $O(\delta_i)$ by the same substitution. Between $\sqrt{\delta_i}$ and $\delta_i$ use $\log(1+\delta_i/x^2)\le\delta_i/x^2$, giving at most
$$
\delta_i \log\frac{\log(2\delta_i)}{\log(2\sqrt{\delta_i})}\le\delta_i\log2 .
$$
Since $\sum\delta_i=2m$, the two integrated right sides are $O(mF)$ and $O(m)$, respectively.

For roots with $|\mu_j|\le(\log n)^2$, restrict the left sides to $x\ge(\log n)^2$, using $\log(1+|\mu_j|^2/x^2)\ge|\mu_j|^2/(2x^2)$. The lower bounds per root are constant multiples of $|\mu_j|^2\log n$ and $|\mu_j|^2\log\log n$, respectively. Thus
$$
\sum_{|\mu_j|\le(\log n)^2}|\mu_j|^2=O(m/s_*),\qquad
\sum_{|\mu_j|>(\log n)^2}|\mu_j|=O(m/s_*^2).
$$
For the second bound use $\sum|\mu_j|^2\le16m$ from Perron deflation at the start of Section 2 and $s_*\le\log n$. This gives (3) with $s=s_*$ by separating the roots into the indicated two sets.

### 16.3. The change of scale

We include the details needed to reuse the arithmetic arguments. In a contradiction sequence for the first part of (48) we have $T=o(\sqrt{s_*})$, and for the rational part $T=o(s_*)$. In either case $T=o(\log n)$ and $h<T/n$. The exclusion of $n>e^{10m}$ in Section 3 uses only (1), (2) and the coefficient bounds there, so still holds. In particular $L=\lceil m/(10^8T)\rceil\to\infty$. If $m<\sqrt n$, we have $S/m\le n^{-1/5}$ eventually, $m/L=O(T)$ and $L\log n/m\to\infty$. The sparse proof of (7) and the derivative contradiction of Section 5 apply unchanged. Hence $m\ge\sqrt n$ and we have the new (3).

For the first assertion, put $s=s_*$ in Sections 3–5. Indeed $U=O(\sqrt{T/s})$ and $UV=O(T/\sqrt s)$ both tend to zero. We have $L\gg\sqrt n/\log n$, $\log n=o(L)$ and $d/m\gg 1/\sqrt{s}$ for $d\ge L-1$ eventually, as used in (8)–(9). Also
$$
m=o(L\log n/\log s)
$$
because $T\log s=o(\log n)$. Thus in the gap case of Section 4 we still have $m=o(g\log n)$. The shift errors there are unchanged since $h\le(\log n)/n$, $rh\le\log n$ and $s\le\log n$. This gives (7), and $p\log n/m\to\infty$ gives the same contradiction in Section 5.

For the rational assertion use $p>m/T$ and Cauchy–Schwarz to get
$$
S/p=O\left(\sqrt{T/s_*}+T/s_*^2\right)=o(1).
$$
As in Section 6, the last nonzero coefficient of $(1-u)\det(I-zA)$ has modulus at most $(n+\sqrt m)2^{-p}$. Here $p>\sqrt n/T$, contradicting the lower bound by the reciprocal denominator of $u$. This proves (48).

## 17. Polynomial saving for arbitrary real parameters and few degree scales

There is an absolute $C$ such that
$$
q\le C n^{1-1/B},\qquad B=\max(512,32\cdot 2^t), \tag{51}
$$
where $t$ is the smaller of the numbers of occupied dyadic scales among the positive missing row and column sums as in Section 15. This holds for **all real parameters**, uniformly even if $t$ varies. In particular any bounded number of degrees on one side now gives a polynomial improvement on (40) as $n$ grows. The exponents in (41) are stronger when its arithmetic hypotheses apply and $t$ is fixed. The very small saving in (51) is intended to exhibit a distinction in asymptotic order.

One consequence is that examples with $q\ge n/(\log n)^A$ for a fixed $A>0$ require at least
$$
\log_2\log n-\log_2\log\log n-O_A(1)
$$
occupied scales on **each** side. This follows by taking logarithms in (51).

The obstruction to a direct comparison of all the high coefficients is that the integer pairs in (6) can be separated by large gaps. We first get a much stronger decay estimate by comparing only within a fixed ratio of degrees. We then use a succession of derivatives and truncations. The key is to reduce degree much faster than we lose the trace, while keeping a lower bound on the real parts of all remaining roots.

### 17.1. Size and spectral estimates

Suppose (51) fails along a sequence with $q/n^{1-1/B}\to\infty$. Put
$$
g=n^{1/B},\qquad T=n/q,\qquad K=m/g^3.
$$
Then $1<T<g$, $g\to\infty$, $h<g/n$ and $m<pT\le ng$. In addition
$$
h>1/(2n).
$$
Indeed if $D\ge1/2$ use $ph>D$ and $p<n$. Otherwise $nc/\lambda>1/2$ and $ph>D\ge mc/\lambda>m/(2n)$, with $p\le m$.

We may assume $m>n^{1/10}$. To see this, in the opposite range (2) gives $\sum|\mu_j|^2=O(m^2h)$ and $D<ph=o(1)$. There are no reciprocal pairs since $\operatorname{tr}N^2\le 8p^2 h^2+2Dm=o(1)$ by the trace calculation of Section 1. On the circle of radius $(m^2 h)^{-1/2}$ the product of the non-Perron factors is bounded in modulus by a constant, grouping conjugates and using $\sum|\Re\mu_j|\le2ph$. Thus
$$
M_i\le C(m^2h)^{(i-1)/2},\qquad i\ge1.
$$
If the shortest cycle has length $b\ge4$, Section 13.1 gives $M_b\ge cm/\lambda\ge m/(2n)$ whereas $(m^2h)^{3/2}=o(1/n)$. At $b=3$ we get $1/\lambda\le M_3=O(m^2 h)$. Now $C_4/\lambda=O(m^4h)=o(1)$ and $cW_3/\lambda\le m^2/n=o(1)$, so the same fourth-coefficient identity gives $M_4\ge1-o(1)$, impossible. In particular $K>n^{0.09}$ from now on.

We claim
$$
\sum_{j=1}^p \log(1+g^{18}|\mu_j|^2)=o(K). \tag{52}
$$
For $m\le n/g^{23}$, divide the left side by $K$ and use (2) with maximum column sum at most $m$. The ratio is $O(g^{21}m h)=o(1)$.

Otherwise take the side giving $t$, and use the maxima $a_1<\cdots<a_t$ of the occupied intervals. Put $a_{t+1}=+\infty$. As in Section 15, $a_1\le2T$. Stop at the first $i$ with
$$
a_{i+1}>a_i^2 g^{22} 2^i.
$$
Then $a=a_i\le g^{24\cdot 2^{i-1}-22}$. Indeed the upper recursion for $\log_g a_j+22$ starts at most at $23+\log_g 2$ and doubles with an additive $j\log_g 2$ at step $j$. After division by $2^{i-1}$ use $\sum_{j\ge1}j2^{-j}=2$.

Apply (43) on this side and multiply its right side by $a^2 g^{18}$, permissible by concavity of $\log(1+x)$. After division by $K$, the terms from $\log(2n)+ph/a$ are at most
$$
C a^2 g^{44}(\log(2n)+g)/n=o(1)
$$
since $a^2g^{44}\le g^{48\cdot 2^{t-1}}\le n^{3/4}$. For a degree $d>a$ we have $d\ge a^2 g^{22} 2^{i-1}=Y$. Since $\log(1+d/a)/d$ is decreasing, the remaining contribution divided by $K$ is at most
$$
C a^2 g^{21}\log(1+Y/a)/Y=O(\log(g)/g).
$$
Here $\log(1+Y/a)=O(2^{i-1}\log g)$ by the bound on $a$. This proves (52).

### 17.2. Comparing coefficients at nearby degrees

Use $r=p+1$ and $M_i,H_i,A_i,P_i$ as in Sections 3 and 4. Uniformly over their index ranges,
$$
M_i,A_i,P_i\le g^{-9i+o(K)},\qquad H_i\le g^{1.5i+o(K)}. \tag{53}
$$
For the first bounds take radius $g^9$ in the product estimate, grouping conjugate factors. The logarithmic cost of the linear terms is $O(ph g^9)$. For the shifted quadratic terms use
$$
\log(1+g^{18}|\mu_j+h|^2)
\le 2\log(1+g^{18}|\mu_j|^2)+2g^{18}h^2.
$$
The total cost is $o(K)$ by (52), $ph<g$, $g\le n^{1/512}$ and $K>n^{0.09}$. The normalized Perron factor has cost $O(\log n)$. This gives the desired coefficient bounds by Cauchy's estimate. In (5) use $m=K g^3$ and $i\log(CK/i)=O(K)$ as an upper bound. Since $g$ diverges, an $\exp(O(K))$ multiplier is $g^{o(K)}$.

We next prove a decay rate independent of $t$,
$$
M_k\le n^{-0.23 k}\qquad(K\le k\le r). \tag{54}
$$
It suffices to consider $M_k>0$. For $k/5\le u\le k$, (6) and (53) bound the integer determinant of pairs at $u,k$ by
$$
2(n+\sqrt m)g^{(-9/5+1.5)k+o(K)}=o(1).
$$
So $M_u\le H_u M_k$ on this interval. In either inequality (10), each multiplier for a difference $d\ge k/4-3$ is at most
$$
(erh/d)^d\le (C g^4/n)^d\le n^{-0.98d}.
$$
All multipliers in a sum total at most $e^{rh}=g^{o(K)}$.

Take $v=\lfloor0.46 k\rfloor$. For $i=v,v+1$ the first inequality (10), split at $u=k/5$, yields
$$
A_i\le n^{-0.24 k}+g^{0.70k}M_k.
$$
Indeed the earlier terms have $d\ge0.26k-1$ and $M_u\le g^{o(K)}$, and the others use the proportionality just proved. In the second inequality (10) at $k$, the indices $j<0.75k$ contribute at most $n^{-0.24k}$ by the multiplier bound and (53). For the other indices use (11) at $v$. The two remaining degrees are at least $0.29k-1$, so each corresponding $P$ coefficient is at most $g^{-2.5k}$. Thus
$$
M_k\le n^{-0.24k}+2e^{rh}g^{-2.5k}
\left(n^{-0.24k}+g^{0.70k}M_k\right).
$$
Absorption proves (54).

### 17.3. Repeated differentiation and truncation

Let $G(X)=\prod_{j=1}^p(X-\mu_j)=\sum_{i=0}^p g_i X^{p-i}$, so $g_0=1$, $g_1=D$. The subscripts distinguish coefficients from the scale $g$. Start with $k=r$ and this monic polynomial of degree $k-1$. At each step $M_k>0$. While $k\ge64K$, set
$$
k'=\max\{j:1\le j<k/64,\ M_j>0\}.
$$
The index one qualifies, since $\operatorname{tr}A=nc>0$.

We have the strong tail bound
$$
|g_i|\le n^{-0.22k}\quad(k'\le i\le p). \tag{55}
$$
In fact compare $u$ with $k$ throughout $k/64\le u\le k$. Now (54) applies at both indices. The determinant in (6) is bounded by
$$
2(n+\sqrt m)n^{-0.23 k/64}g^{1.5 k+o(K)}=o(1)
$$
because $1.5/512<0.23/64$. Thus $M_u\le H_u M_k\le n^{-0.226 k}$ throughout this interval. For $u>k$ use (54) directly and for $k'<u<k/64$ use the definition of $k'$. Backward substitution $|g_i|\le\sum_{u>i}M_u$ as in Section 5 gives (55).

At the current step the coefficient of index $i$ in descending order is $g_i$ multiplied by a number in $[0,1]$. Differentiate to degree
$$
d=\lfloor 0.07(k-1)\rfloor
$$
and divide by the leading coefficient. This multiplies coefficients through index $d$ by $\binom di/\binom{k-1}i$, in particular the trace by $d/(k-1)\ge1/15$ for large $n$. Keep only indices $0,\ldots,k'-1$, and divide out $X^{d-k'+1}$. This gives the next monic polynomial, now of degree $k'-1$. If it is constant we take its trace to be zero. The truncation leaves the trace unchanged except when $k'=1$, and even then changes it by at most $n^{-0.22k}$ by (55). Here trace means the sum of the roots.

We verify that the real-part bound survives. If the current roots have real parts greater than $-H$ with $H\ge h$, the derivative has this property by Gauss–Lucas. We claim the new polynomial has all root real parts greater than $-(1+1/\log n)H$. First, every root of the new polynomial has modulus at most $n^2$. Indeed $\sum|\mu_j|^2\le16m$ by Section 2, so $|g_i|\le (4\sqrt{pm})^i$. This bound persists through all operations, and a geometric series bounds the root moduli by $8\sqrt{pm}<n^2$. At any violating root $z$ the normalized derivative would have modulus at least
$$
(H/\log n)^d\ge(1/(2n\log n))^d .
$$
But the retained part vanishes there. By (55) the discarded part has modulus at most
$$
(d+1)n^{-0.22k} n^{2d}<(1/(2n\log n))^d
$$
for sufficiently large $n$, since $3d\le0.21k$. This proves the claim.

Repeat with $k'$ in place of $k$. Every step reduces $k$ by a factor greater than 64. At termination the degree is less than $64K$. The number $w$ of steps satisfies
$$
w\le1+\log_{64}(r/K)\le 1+\log_{64}(2g^3).
$$
Thus the final real-part lower bound is at least $-2h$. Since $(3\log 15)/\log 64<2$, we have $15^w=o(g^2)$. The final negative trace, meaning minus the sum of the roots, is at least
$$
15^{-w}D - w n^{-0.22K} \gg K h,
$$
with the ratio to $Kh$ tending to infinity. Indeed $D/h>m/T>K g^2$ by (1), and $h>1/(2n)$. Yet the negative trace is at most $128Kh$ by the final degree and real-part bounds. This contradiction proves (51).

## 18. Equitable partitions and integer factors

Let $F_1=F_2=1$ and $F_{j+2}=F_{j+1}+F_j$. Suppose either $N$ or its transpose admits a partition into $t\ge3$ nonempty groups such that every row in a given group has the same number of ones in each group of columns. Put $f=F_{t+1}$. I obtain, for arbitrary legal parameters,
$$
q\le C n^{1-1/(2f)} (\log(2n))^{(f-1)/(2f)}. \tag{56}
$$
The constant is absolute. For three groups this gives $O(n^{5/6}(\log n)^{1/3})$, for four $O(n^{9/10}(\log n)^{2/5})$. The three-group bound also holds for three rationally independent activity levels. Indeed, subtract the equilibrium equations within each activity class. The difference of the missing input counts from the three classes must be zero by independence, giving the partition on the input side.

This is a bound in terms of equitable groups, which impose more structure than a list of different degrees. In particular for $q\ge n/(\log n)^A$ with fixed $A>0$, every such partition requires
$$
t\ge\log_\varphi\log n-\log_\varphi\log\log n-O_A(1),
\qquad \varphi=(1+\sqrt5)/2 .
$$
This follows by taking logs in (56) and using $F_{t+1}\le\varphi^t$. For at most two groups, Sections 11 and 18.6 give the stronger square-root upper bound on both sides.

### 18.1. The zero trace obstruction

Take a sequence contradicting (56) by an unbounded factor tending to infinity. Then $T=n/q\le n^{1/6}$ eventually and we can assume $t\le\log n$, since otherwise $n^{1/(2f)}$ stays bounded and $q<n$ by (1). Use the indicated side of the matrix as $N$ below. Its transpose has the same characteristic polynomials with $cJ$ added for each $c$, and all the scalar walk counts $W_j$ are unchanged. We use full support on the original side only.

Let $Q$ be the $t$ by $t$ matrix of counts and $s=\operatorname{tr} Q$. On the space of vectors constant on each group, $A$ has matrix $Q+c\mathbf1 b^T$, where $b$ lists group sizes. Its Perron root is $\lambda$, since its positive eigenvector lifts to a positive eigenvector. The sum of its other eigenvalues is $s-D$, giving $D<s+t h$. We show $s\ge1$ eventually.

Otherwise pass to a subsequence with $s=0$. Then $D<t h$, $m< tT$ by $D/h>m/T$ in (1), and $nc/\lambda=1-o(1)$. With $Y=tmh$ we have
$$
Y\le (\log n)^2 n^{-2/3},\qquad
\sum |\mu_i|^2=O(Y),\qquad \sum|\Re\mu_i|=O(\sqrt Y).
$$
Use (2) with $R\le m$ and $p\le m$, noting $m h=o(1)$. The trace identity in (32), or its derivation with $c(nD-m)\le DR$, gives $\operatorname{tr} N^2=O(Y)$. Hence there is no reciprocal pair eventually. By the conjugate-pair product estimate on $|z|=Y^{-1/2}$ as in Section 13.1,
$$
M_i\le C Y^{(i-1)/2}\quad(i\ge1).
$$
Here the Perron factor divided by $\lambda$ has modulus at most $1+Y^{-1/2}$.

Let $g\ge3$ be the shortest cycle length. By the first-cycle identity in Section 13.1,
$$
M_g=(C_g+cW_{g-1})/\lambda\ge c m/\lambda\ge m/(2n)
$$
eventually, using monotonicity of the positive-length walk counts on the original side. For $g\ge4$ this contradicts $nY^{3/2}/m\le n t^2 T^{1/2} h^{3/2}=o(1)$. At $g=3$ we have $1/\lambda\le M_3=O(Y)$, so $C_4/\lambda=O(m^2 Y)=o(1)$ and $cW_3/\lambda\le m^2/n=o(1)$. Now $M_4=|-C_4+c(nC_3-W_3)|/\lambda\ge1-o(1)$, also impossible. This proves the assertion even when $c$ varies and approaches zero.

### 18.2. The integer quotient and the largest group degree

On the quotient by the space of group-constant vectors, the induced actions of $N$ and $A$ are identical. The characteristic polynomial there is monic integral by division by the monic characteristic polynomial of $Q$. Write $l$ for the number of nonzero quotient roots $\xi_j$, counted with multiplicity. They sum to $-s$, and their product is a nonzero integer. Thus
$$
l>s/h>s q,\qquad l\le\sum|\xi_j|^2,\qquad
\sum\log(1+|\xi_j|^2/x^2)\ge l\log(1+1/x^2)\quad(x>0).
\tag{57}
$$
The last bound is Jensen's inequality in the log moduli. In particular $s\le nh<T$ and $D<2s$ eventually.

Order the groups by nondecreasing row degrees $d_1,\ldots,d_t$ on the chosen side. Write $a_0=2T$, $a_i=\max(2T,d_i)$, so $a_1=2T$ since $m<nT$. From (2) applied on the side with maximum column sum $d_t$ and using (57),
$$
l\le 8T^2+4s d_t.
$$
Since $T^2=o(q)$, this forces $a_t\ge q/8$ eventually.

### 18.3. Deleting whole groups

For $1\le i<t$ suppose $d_{i+1}>2T$. Set $x=\sqrt{a_i a_{i-1}}$ and let $L$ be the matrix obtained by zeroing rows of groups above $i$. There are $k\ge1$ such rows. The two-step estimate uses the two largest retained degree bounds.
$$
\|L^2\|_\infty\le 2a_i a_{i-1}.
$$
Indeed a row in a group below $i$ has sum at most $a_{i-1}$ before the second step. A row in group $i$ has at most $Q_{ii}\le s\le T$ entries into group $i$ itself. Each of its other entries can continue in at most $a_{i-1}$ ways. This proves the bound including $i=1$.

For $z=u/(2x)$ with $1/4\le u\le1/2$ this gives $\|(I-zL)^{-1}\|_\infty\le 2(1+za_i)$ by summing even and odd powers separately. We have $0<\det(I-zL)\le1$ as in Section 15.1. In its determinant factorization the $k$ altered rows before the common $cJ$ correction now have norm at most $1+2zn(1+za_i)$ in $\ell^1$, bounded by $C n^2$. The common correction row has norm at most $2zcn(1+za_i)$. Multilinearity and Hadamard thus give
$$
|\det(I-zA)|\le (C n^2)^k (1+C n^2 cn/x).
$$
Average logarithms and apply (44) with divisor $2x$. The Perron factor contributes at least $\log(1+\lambda/(2x))-C$ and absorbs the $c$ dependence. The sum of the positive real parts of all non-Perron roots is at most $ph$. Since $k\ge1$, this gives
$$
\sum_{j=1}^p\log(1+|\mu_j|^2/(4x^2))\le C(k\log(2n)+T/x).
\tag{58}
$$

### 18.4. Uniform iteration

Take an absolute constant $C_1\ge2$ large enough below and put $H=C_1\log(2n)$. Define $B_0=B_1=2T$ and $B_{i+1}=HT B_i B_{i-1}$. Then
$$
B_i=2^{F_{i+1}} H^{F_{i+1}-1} T^{2F_{i+1}-1}\quad(1\le i\le t).
$$
In our contradiction sequence $B_t=o(q)$. Indeed $B_t/q$ is at most $\big(C_2 n^{1-1/(2f)}(\log(2n))^{(f-1)/(2f)}/q\big)^{2f}$ for an absolute $C_2$. This argument is uniform as $t$ varies.

We claim $a_i\le B_i$ throughout. The base is immediate. In the induction step it suffices to consider $d_{i+1}>2T$. Then $x^2\le B_i B_{i-1}\le B_t=o(q)$, so $Tx/l\le T x/q=o(1)$ since $T=o(\sqrt q)$. By (57) the left side in (58) is at least $l/(8x^2)$, and the term $CT/x$ can be absorbed. Consequently
$$
l\le C' k x^2 \log(2n),\qquad
d_{i+1}\le m/k\le C' (m/l)x^2 \log(2n).
$$
Here $p\le l+t-1$ and $l>q$ give $m/l<pT/l\le2T$. Taking $C_1\ge 2C'$ proves the induction. This contradicts $a_t\ge q/8$, proving (56).

### 18.5. A criterion without any partition

There is also a way to recover the stronger logarithmic bound in (48) for real parameters without counting degree scales. Suppose the two coefficient polynomials in the characteristic pencil
$$
\det(XI-N-cJ)=V(X)+cW(X)
$$
have a common monic integer factor with at least $\alpha p$ **nonzero** roots counted with multiplicity, for some fixed $\alpha>0$. Then
$$
q=O_\alpha(n/s_*),
$$
with $s_*$ as in Section 16. In fact those roots are non-Perron since $\lambda>\rho(N)$. Their product in modulus is at least one after removing zero roots, so $S\ge\alpha p$. In a violating sequence $T=o(s_*)$. For $m<\sqrt n$, (2) gives $S/m\le n^{-1/5}$ eventually and $m/p<T\le\log n$. For $m\ge\sqrt n$ use $S/p=O(\sqrt{T/s_*}+T/s_*^2)$ in Section 16.3. Both contradict $S/p\ge\alpha$.

For example, it suffices that the span of $\mathbf1,N\mathbf1,N^2\mathbf1,\ldots$ have dimension at most $(1-\alpha)p$, on either side of the matrix. Indeed this rational invariant space contains the image of the perturbation. As in Section 18.2 its quotient gives such a common factor, since the number of nonzero roots lost is at most the dimension of the space. The criterion also applies when the pencil shares a large factor for a different reason.

### 18.6. Two dimensions on the output side

In fact the two-dimensional result in Section 11 extends to the other side. Suppose
$$
\dim\operatorname{span}\{\mathbf1,N^T\mathbf1,(N^T)^2\mathbf1,\ldots\}\le2.
$$
Then the upper coefficient in (27) still holds, for arbitrary real parameters. This applies in particular to equitable partitions into two groups on the output side. The equilibrium of the original graph need not give a positive equilibrium after transposition.

Suppose along a sequence $q/\sqrt n\ge 1/\sqrt\Lambda+\eta$ with $\eta>0$. Let $U$ be the displayed rational invariant space and $Q=N^T|_U$. It contains the Perron eigenvalue $\rho=\rho(N)\ge1$ in its spectrum. Indeed a nonzero nonnegative left Perron vector of $N^T$ restricts to a nonzero functional on $U$ since $\mathbf1\in U$. The same argument applies to $A^T$. Dimension one gives (28) directly with $s=\rho$, using the transpose for the invariant space and the spectrum. Take dimension two, and write $s=\operatorname{tr} Q$. Its characteristic polynomial is monic integral, and as before $s>D-h$, so $s\ge0$. If $s=0$ then $m<T=O(\sqrt n)$, giving a zero row of $N^T$. Evaluation in this coordinate is a nonzero left null vector on $U$. This would make the two eigenvalues $0,\rho$, contradicting $s=0$. Thus $s\ge1$.

Let $x>0$ solve $(hI+A)x=\mathbf1$ on the **original** side after scaling the drive. Then
$$
1-c\mathbf1^T x>0
$$
since $(hI+N)x$ is strictly positive. Put $B=(hI+A^T)|_U$. Its determinant is positive by stability, and $B^{-1}\mathbf1$ coincides with $(hI+A^T)^{-1}\mathbf1$. The determinant lemma on $U$ and transposition of the scalar give
$$
\det(hI+Q)=\det B\,(1-c\mathbf1^T B^{-1}\mathbf1)
=\det B\,(1-c\mathbf1^T x)>0.
$$
The second eigenvalue of $Q$ is real. Since the first is $\rho>0$, the second is greater than $-h$. In particular $\rho<s+h$ and
$$
\operatorname{tr} Q^2=s^2-2\det Q<s^2+2sh+2h^2.
$$

As in Section 11.1, in the monic integer quotient polynomial remove all irreducible factors supported on the imaginary axis. The remaining $l$ roots have real parts $-h<x_i\le s+h$, sum $-s$, and sum of squares of the **roots** at least $-\operatorname{tr}Q^2$. In particular $s<lh$. Using $x_i^2\le s x_i+h(s+h)$,
$$
\sum |\xi_i|^2
\le -s^2+2(l+1)hs+2(l+1)h^2
\le ((l+1)^2+2(l+1))h^2 .
$$
Since $l>s/h\ge1/h\to\infty$ and $l\le n$, the average on the left has upper limit strictly below $\Lambda$. The integer resultant and measure argument of Section 11.1 applies unchanged, giving the contradiction.


## 19. Symmetry and reciprocal missing edges

The following bounds concern noncliques with a stable full-support equilibrium, for arbitrary legal parameters. In particular, the constant in the upper bound for Cayley networks drops below the one in Section 7. I do not know if the bound is attained within this class.

* Suppose a group of automorphisms acts regularly on the vertices, i.e. from each vertex to each vertex there is exactly one group element. Equivalently, the underlying digraph is a Cayley digraph of a finite group. The group can be nonabelian. Write $r$ for the number of neighbors per vertex for which **both** directions are missing. For all sufficiently large $q$,
$$
(q+1)^2(r+2)< n-1 . \tag{59}
$$
In particular the limsup coefficient of $\sqrt n$ is at most $1/\sqrt2$, or at most $1/\sqrt3$ if there is even one reciprocally missing pair.
* A transitive action with multiplicity-free complex permutation representation precludes such a stable equilibrium at **any** legal parameters. This includes the abelian Cayley case. More generally, an abelian group with $t$ equally sized orbits gives $q<2t-1$. Nontransitive actions need no assumption of equal activity here.
* For equal activity without symmetry, writing $d$ for the constant row sum of the missing matrix, the degree itself must satisfy
$$
\frac{d}{q+1}\ \ge\ dh\ \ge\
\Lambda+\frac{\operatorname{tr}N^2}{n-1}-o(1)
\qquad(q\to\infty). \tag{60}
$$
The error is uniform, even if the second term grows. The same holds with constant column sum $d$. Thus a near-extremal example for the Section 7 upper coefficient would have $o(n)$ reciprocally missing pairs. Indeed $d<(n-1)h$ by trace on the quotient by constants.

### 19.1. Keep the imaginary parts

For (60) transpose if needed. As in Section 7, the non-Perron list for $A$ consists of the roots of the monic integer polynomial $\det(XI-N)/(X-d)$, since the constant line is invariant. Remove all rational irreducible factors having only imaginary roots, including zero, with multiplicity. Write $\xi_i=x_i+i y_i$ for the $l$ remaining roots, using real $x_i,y_i$. We have
$$
\sum x_i=-d,\qquad -h<x_i\le d,\qquad
\sum |x_i|\le2lh,\qquad l>d/h\to\infty .
$$
Here $d\ge1$ and $|\xi_i|\le d$ by the row sums. The sum of squares of removed roots is nonpositive. Therefore
$$
\sum y_i^2\le d^2-\operatorname{tr}N^2+\sum x_i^2
\le (l+1)dh-\operatorname{tr}N^2 ,
$$
using $x_i^2\le(d-h)x_i+dh$. In particular
$$
\frac1l\sum y_i^2\le dh+h^2-\frac{\operatorname{tr}N^2}{n-1}. \tag{61}
$$

To see why it suffices to bound this moment, suppose (60) fails for $dh$ by a fixed positive amount. On this sequence (61) has upper limit strictly below $\Lambda$. There is no need for a uniform second moment of the real parts. The empirical laws of $\xi_i$ are tight by the bounds on the first absolute moment of $x_i$ and the second moment of $y_i$. A subsequential limit is supported on the imaginary axis. Its image $\nu$ under $z\mapsto-z^2$ is supported on $[0,\infty)$ and has first moment strictly below $\Lambda$, by lower semicontinuity applied to $(\Im z)^2$.

For every nonconstant integer polynomial $P$, delete factors shared with $P(-X^2)$ in the remaining monic polynomial, as in Section 7.3. Each fixed shared irreducible factor must eventually have a root with strictly positive real part, since fixed negative real parts are excluded and purely imaginary factors were removed. Thus only $o(l)$ roots are deleted by the bound on $\sum|x_i|$. The absolute resultant is at least one. The mean over all $l$ of the logarithms $\log|P(-\xi_i^2)|$ on the undeleted roots, assigning the deleted terms zero, is therefore nonnegative. The positive tails are uniformly integrable since the logarithmic growth in $|\xi_i|$ is sublinear and the first absolute moments of $\xi_i$ are uniformly bounded. The measures omitting the deleted points, with mass $1/l$ per retained point, still converge weakly after mapping. Truncation as in Section 7.3 gives $\int\log|P|\,d\nu\ge0$. Section 7.1 contradicts the strict upper bound on the mean. This proves (60) since $1/h>q+1$.

### 19.2. An integer trace inequality for a permutation action

Let $H$ be any subgroup of the automorphism group. Let $Q$ denote the quotient of $N$ on its $t$ vertex orbits as in Section 18, and $s=\operatorname{tr}Q$. Decompose the complex permutation representation. For each occurring nontrivial irreducible character $\chi$, write $d_\chi$ for its degree and $m_\chi$ for its multiplicity. Take each real-valued character singly with $e_\chi=1$, and take one representative from each nonreal conjugate pair with $e_\chi=2$. Real-valued here includes quaternionic type. Define
$$
k_\chi=\lceil e_\chi m_\chi h\rceil-1 .
$$
Then
$$
0\le s\le\sum_\chi d_\chi k_\chi . \tag{62}
$$

Here are details of the integrality step. On the isotypic component for $\chi$, Schur's lemma gives $N=I_{d_\chi}\otimes B_\chi$ in suitable coordinates, and $J$ vanishes. Thus all roots of $B_\chi$ have real parts greater than $-h$. Its trace $b_\chi$ is an algebraic integer, being a sum of eigenvalues of $N$. For permutation matrices $U_g$ the standard central projection formula gives
$$
b_\chi=\frac1{|H|}\sum_{g\in H}\overline{\chi(g)}\operatorname{tr}(U_g N).
$$
Indeed the sum with $N$ dropped and $U_g$ kept as a matrix, multiplied by $d_\chi$, acts as the isotypic projection by character orthogonality. See also [Savage, §1.3.3](https://alistairsavage.ca/mat5145/notes/MAT5145-Modern_group_theory.pdf#page=32).

Thus $b_\chi$ belongs to the $|H|$-th cyclotomic field and is carried to $b_{\sigma\chi}$ by every Galois automorphism $\sigma$. To recall why the indices permute, the same projection formula in the regular representation gives the primitive central idempotents. Their entries lie in this field since group elements have finite order. Field automorphisms permute these idempotents by primitivity, as any decomposition into sums of them already lies in the field. Comparing identity coefficients gives preservation of degrees, and comparing all coefficients gives the asserted action on characters. Multiplicities are preserved by the integer-valued permutation character and orthogonality. Complex conjugation commutes with this action.

Let $T_\chi=b_\chi$ for a real-valued character and $T_\chi=b_\chi+\overline{b_\chi}$ for a pair. All conjugates of this real algebraic integer are greater than $-e_\chi m_\chi h$. Hence $T_\chi+k_\chi+1$ is totally positive. The arithmetic mean of its conjugates is at least one, by the geometric mean and the nonzero integer norm. The Galois average of $T_\chi$ is therefore at least $-k_\chi$. Averaging
$$
0=\operatorname{tr}N=s+\sum_\chi d_\chi T_\chi
$$
over the whole cyclotomic Galois group proves (62).

### 19.3. Orbit bounds

Let $M=\max_\chi e_\chi m_\chi$, set to zero for an empty list. Write $a$ for the smallest size of a vertex orbit with a nonzero missing row. Then
$$
q<\max\{M-1,n/a\}.
$$
For an action with no zero rows of $N$, one can replace $n/a$ by $t-2$. For a transitive action we have simply $q<M-1$.

Indeed if $q\ge M-1$, all $k_\chi=0$ since $1/h>q+1$. So $s=0$ by (62). For a transitive action this already contradicts $s=d\ge1$. In general the quotient $Q+c\mathbf1 b^T$, with $b$ listing the orbit sizes, contains the Perron root $\lambda=nc+D$ and has other eigenvalues summing to $-D$. If $j$ orbits have nonzero missing rows, its rank is at most $j+1$, so $D/h<\min(j,t-1)$ by stability. Since $m\ge ja$, (1) gives $q<n/a$. If every row is nonzero, $D\ge1$ by the minimum row sum of $A$, giving $q<t-2$.

In particular, multiplicity-free transitive actions give $M\le2$, impossible as $q>1$. For abelian actions each orbit contributes at most one copy of each character, by restricting an eigenfunction to one orbit where it is determined by one value. Thus $M\le2t$ and the equal-size case gives the claimed bound.

### 19.4. Cayley networks

The representation for a regular action is the regular representation, so $m_\chi=d_\chi$ and $\sum_\chi e_\chi d_\chi^2=n-1$. Now $s=d$ and $\operatorname{tr}N^2=nr$ with $r$ a nonnegative integer. Put $L=(n-1)h^2$ and $K=\sum_\chi k_\chi^2/e_\chi$. By construction $K$ is an integer multiple of $1/2$ and $K<L$, since $0\le k_\chi<e_\chi d_\chi h$. Cauchy–Schwarz in (62) gives
$$
dh\le h\sum_\chi d_\chi k_\chi\le \sqrt{LK}.
$$
If $L\le r+2$, then $K\le r+3/2$. Consequently $dh\le\sqrt{(r+2)(r+3/2)}<r+7/4$, contradicting (60) for $q$ sufficiently large since $\Lambda>7/4$. This proves $L>r+2$ and hence (59). In particular the proof allows $r$ to vary along the sequence.

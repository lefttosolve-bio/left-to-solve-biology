# Uniform adjacent NK with K = 2

## Result

For the probability normalization in the question, the positive growth constant starts with

$$
\lambda=0.62243605568320926592511497829694546147967269176197028520964747904507400793151514\ldots .
$$

The two exact 350-place endpoints in `claim.json` differ by
$4.82071500996094608890794\times10^{-327}$.
The growth factor for the expected count is $2\lambda$.

There are ten isolated simple leading eigenvalues. The table abbreviates their centers. The full centers are **the 90-place decimal pairs printed by the verifier**, with the displayed Euclidean error radii. Include the conjugate of every nonreal center. Each disk lies inside the coordinate box with the same half-widths.

| Indices | Real part | Positive imaginary part | Radius |
|---|---:|---:|---:|
| 1 | 0.6224360556832093 | 0 | $10^{-76}$, further refined above |
| 2, 3 | -0.0477991281353846 | 0.1766028471127803 | $10^{-70}$ |
| 4, 5 | -0.0463938876236462 | 0.0270987475260140 | $10^{-60}$ |
| 6 | 0.0499888106694026 | 0 | $10^{-55}$ |
| 7, 8 | 0.0094790395596465 | 0.0117569228412022 | $10^{-49}$ |
| 9, 10 | -0.0023576448352140 | 0.0121923738160307 | $10^{-46}$ |

Write $z_j$ for the actual eigenvalues in that order, $z_1=\lambda$. For every integer $N\ge3$,

$$
 d_N=\frac{M_N}{(2\lambda)^N}-1,\qquad
 \left|d_N-\sum_{j=2}^{10}(z_j/\lambda)^N\right|<0.0187^N.
$$

In particular, the estimate uses all four conjugate pairs and the second positive eigenvalue. The ten largest values of $b_N=|d_N|^{1/N}$ among all ring sizes occur in this strict order.

| Rank | N | Open interval for b |
|---:|---:|---:|
|1|5|(0.3353, 0.3354)|
|2|3|(0.3323, 0.3324)|
|3|7|(0.3227, 0.3228)|
|4|12|(0.3114, 0.3115)|
|5|10|(0.3109, 0.3110)|
|6|17|(0.3057, 0.3058)|
|7|14|(0.3052, 0.3053)|
|8|9|(0.3046, 0.3047)|
|9|19|(0.3040, 0.3041)|
|10|24|(0.3025, 0.3026)|

Run `python3 -I /work/run.py` in the offline Python 3.12 image with the submission mounted at `/work`. The script reads no data files, uses only standard-library integers and fractions for all mathematical computations, and refuses to run with assertions disabled. The last line is the claim. Intermediate disk lines are additional certificates. The packed integers are untrusted inputs. The checker rebuilds the polynomials and evaluates the defining inequalities from scratch.

This builds on PR #373 (TheBeems-2), especially the reflected residual and the Schur estimate, and on #341 (TheBeems-1), #216 (darbybailey-1) and #37 (andreasfp96-stack-1). The changes here include the separate low-degree positivity test, centroid recurrence, degree-148 trial, 15-column scaled decomposition, and the use of a reflected residual inside each isolated spectral circle.

## Probability, operator and trace

Fix one genotype. Its table entries $x_i$ are independent uniform variables. A mutation changes exactly three contributions. For different single-bit mutations, any shared table is read at different input words, all distinct from the original word. Thus the competing sums are conditionally independent given the original entries, even at $N=3$. The CDF of each sum is the volume of a truncated unit cube, so inclusion-exclusion gives
$$
 6F(t)=t^3-3(t-1)_+^3+3(t-2)_+^3,\qquad 0\le t\le3 .
$$
Ties have probability zero. Consequently
$$
 p_N=2^{-N}M_N=\int_{[0,1]^N}\prod_{i\bmod N} F(x_i+x_{i+1}+x_{i+2})\,d^Nx .
$$
At $N=3$, this is the third moment of the uniform variable $F(x_1+x_2+x_3)$, hence $1/4$.

On the complex Hilbert space $L^2([0,1]^2)$ let
$$
 Tg(x,y)=\int_0^1 F(x+y+z)g(y,z)\,dz,\qquad Jg(x,y)=g(y,x).
$$
Cauchy-Schwarz gives $\|T\|\le1$, and interchanging variables gives $T^*=JTJ$. We use the **bilinear** pairing
$[u,v]=\int (Ju)v$, with no conjugation, for which $[Tu,v]=[u,Tv]$ and $|[u,v]|\le\|u\|\|v\|$. All ordinary Hilbert space norms and orthogonal projections use conjugation.

The operator $A=T^2$ has continuous kernel
$$
 K(x,y;u,v)=F(x+y+u)F(y+u+v).
$$
It is compact and Hilbert-Schmidt. For $I(s)=\int_s^{s+1}F(t)^2\,dt$, separate the $x,v$ integrations and put $s=y+u$. This gives
$$
 H=\|A\|_{HS}^2=\int_0^1 s\big(I(s)^2+I(2-s)^2\big)\,ds
 =\frac{109424921}{653837184}.
$$
For direct verification, in ascending powers through degree seven the coefficients of $I(s)$ are
$(1/252,1/36,1/12,5/36,7/72,-1/60,-1/18,1/84)$.
Those of $I(2-s)$ are
$(58/63,-11/36,-5/12,-7/36,25/72,-1/60,-1/18,1/84)$.

### Midpoint limit and spectral sums

Use equal cells of length $1/q$ and midpoints $t_i$. On cell values the matrix acts by
$(T_q g)_{ij}=q^{-1}\sum_k F(t_i+t_j+t_k)g_{jk}$.
Embed it by cell averages and piecewise constant extension. It is a contraction by the same inequality as for $T$. On continuous functions uniform continuity gives convergence in norm of the output, hence strong convergence on all of $L^2$ by density. Its square has precisely the step kernel obtained by midpoint sampling $K$, so $A_q=T_q^2\to A$ in Hilbert-Schmidt norm. The finite trace of $T_q^N$ is the cyclic midpoint sum for $p_N$, since each nonzero matrix entry shifts one index. The sum converges by continuity.

For clarity about trace convergence, extend $F$ from $[0,3]$ to a periodic $C^2$ function of period 4 by a quintic on $[3,4]$ matching values and the first two derivatives at both ends. Twice integrating by parts gives summable Fourier coefficients $c_k=O((1+|k|)^{-2})$. The absolutely convergent series equals the extension by Fourier uniqueness. Expanding the two factors of $K$ gives rank-one kernels with nuclear norms at most $|c_k c_l|$, since the exponentials separate the two pairs of variables and have modulus one. The same expansion holds after midpoint sampling. Each fixed rank-one term converges in trace norm by convergence of its two factors in $L^2$, and the series tails are uniformly summable. Thus $A_q\to A$ in trace norm. Multiplying on the left by the uniformly bounded strongly converging powers $T_q^{N-2}$ preserves this conclusion, first on rank-one terms and then by summability. It follows that $p_N=\operatorname{tr}(T^N)$.

Here are details justifying the eigenvalue sums used below. Away from zero, norm convergence of $A_q$ gives convergence of resolvents on any compact subset of the resolvent set by the geometric series. The contour projections about isolated nonzero eigenvalues therefore converge in norm and eventually have the same finite rank (two projections at distance less than one are injective on one another's ranges). The projections commute with $T_q$ or $T$ respectively. On the converging finite-dimensional ranges, $T_q$ converges to $T$ under identification by the projections, by strong convergence on finitely many basis vectors. Thus the corresponding eigenvalues converge with algebraic multiplicities. No nonzero limit outside these clusters is possible by the same resolvent argument. On each generalized eigenspace of $A$, ordinary triangularization shows that the eigenvalues of $A$ there are the squares of those of $T$, counted with multiplicity. Conversely, $T^2-w^2=(T-w)(T+w)$ shows that no nonzero spectrum is missed.

For the finite matrices, Schur triangularization gives $\sum |z_j(T_q)|^2\le\|A_q\|_1$, where the right side denotes trace norm. Indeed take the diagonal of the triangularized square and choose diagonal phases to sum its absolute values. Each rank-one term contributes at most its nuclear norm by Cauchy-Schwarz. The bound is uniform by the Fourier argument. Terms with $|z_j|\le\epsilon$ contribute at most a constant times $\epsilon^{N-2}$ to the absolute power sum. Passing first on the separated clusters and then letting $\epsilon\downarrow0$ proves the absolutely convergent formula $p_N=\sum z_j^N$ for $N\ge3$.

## Exact polynomial calculus

Use the lower triangle $x+y\le1$. On the upper triangle use reflected coordinates $(1-x,1-y)$ in this same triangle. Boundary conventions on null sets have no effect. On either reference triangle store coefficients of $X^iY^j$, with $X=3x-1, Y=3y-1$. These are centered at the centroid. The input in each operator evaluation is a pair of triangular integer arrays, with any overall denominator kept separately.

### Applying the transfer

On the lower triangle put $t=z+y-1$. Then
$$
 F(x+y+z)=P(x+t)-\tfrac12(-x-t)_+^3,\qquad
 P(w)=(1+3w+3w^2-2w^3)/6 .
$$
In particular the correction integrates only the lower input polynomial $a$. Define
$$
 C_a(x,y)=-\tfrac12\int_0^{1-x-y}(1-x-y-z)^3 a(y,z)\,dz .
$$
The routine `applyc` takes a fourth primitive in $Z=3z-1$. It multiplies $Y^i Z^j$ by
$-1/[27(j+1)(j+2)(j+3)(j+4)]$ and raises the $Z$ exponent by four. The factor comes from $-3/3^4$. Subtract its degree-three Taylor polynomial at $Z=-1$ to impose four zero initial data, and evaluate at $Z=-X-Y$. The substitution is linear and acts by binomial transforms on each homogeneous degree.

The full moments $M_i(y)=\int_0^1 t^i h(y,z)\,dz$, $0\le i\le3$, follow from the same two corrections. For the lower part $z\le1-y$, differentiation at $x=0$ gives
$$
 M_i^{\rm low}=\frac{i!(3-i)!3^{3-i}}{3}
 [(X+1)^{3-i}]C_a .
$$
The moving endpoint contributes zero through three derivatives. The complementary part is the corresponding lower moment of the reflected input at $1-y$, multiplied by $(-1)^i$. In centered coordinates this replaces $Y$ by $1-Y$, implemented by `flip`. Now expand $P(x+t)$ by the binomial formula using $x=(X+1)/3$, and add $C_a$. To obtain the upper output, exchange the two inputs and subtract the resulting expression from the reflected $M_0$, since $F(3-s)=1-F(s)$.

For degree $d$ the output degree is at most $d+4$. The exact branch of `transfer` uses scale
$$
 L=18\cdot81\cdot\operatorname{lcm}_{4\le j\le d+4} j(j-1)(j-2)(j-3).
$$
After forming the primitive all coefficients are multiples of 54. Thus the scaled moments are divisible by $18\cdot3^{3-i}$, sufficient for every division by $6\cdot3^k$ with $k+i\le3$. No truncation occurs during checking.

### Integrals and trial construction

For each triangle use $x=tu, y=t(1-u)$, with $0\le t,u\le1$ and Jacobian $t$. In `duffy` first shift each argument from $X,Y$ to $3x,3y$, then multiply degree $n$ by $3^n$ and expand $u^i(1-u)^{n-i}$. The swap $J$ replaces $u$ by $1-u$. Against the monomial $t^k u^l$ the moment of $t^i u^j$ is
$$
 1/((i+k+2)(j+l+1)).
$$
The two one-dimensional matrix products in `weights` use the common multiple of integers through $2d+2$ on each axis. The final dot product adds both triangles. Both transfer and moment formation take $O(d^3)$ integer operations. Only the coarse test below uses a full Bernstein conversion.

The trial search can use arbitrary rounding because no step infers a bound from the search. The packed data use Base85 with a one-byte byte-count followed by a big-endian magnitude code $2|x|+\mathbf 1_{x<0}$. They contain the following two types of input.

* For degree 148 retain only the first four rows per triangle, and a trial scalar $a$, all scaled by $10^{208}$. The equation differentiated four times in $X$ suggests $\partial_X^4 h=\pm h(Y,-X-Y)/(27a)$, with minus on the lower and plus on the upper triangle, where $a$ here denotes the unscaled trial scalar. This follows from the primitive above, as all remaining terms are cubic in $X$. The routine `build` uses this recurrence with nearest-integer rounding, in ascending total degree. It then checks the entire undifferentiated residual through degree 152.
* The 15 real columns come from a single sequence. Start from $10^{330}$ times the constant one and apply the rounded `trial_step` 85 times, retaining degree 40. Each step approximates $8T/5$. Take integer linear combinations of iterates 54 through 85 with the stored filters, divide by $10^{330}$ and round. Interpret the resulting columns with denominator $10^{90}$. Two filters for a nonreal center give real and imaginary columns. The last five real dimensions improve the norm estimate without requiring separate claims for their eigenvalues.

For reproducibility of the search idea, `reduce1` removes a leading homogeneous degree $n$ by descending substitution for the triangle Jacobi differential operator
$$
 (2+X-X^2)\partial_{XX}-2(1+X)(1+Y)\partial_{XY}
 +(2+Y-Y^2)\partial_{YY}-3X\partial_X-3Y\partial_Y .
$$
Its degree-$m$ diagonal is $-m(m+2)$, giving divisor $(n-m)(n+m+2)$ when extending a degree-$n$ leading term into an eigenpolynomial. Rounding is permitted here. The filters were found by fitting a scalar linear recurrence to the lower centroid values of the iterates and dividing its polynomial by candidate linear factors. This explains how to find short filters. Their quality, the accuracy of the seeds and convergence of this heuristic are immaterial to the proof.

## Positive lower bound and the sharp Perron interval

Let $m=62243/100000$. Starting from a constant, `coarse` takes 13 rounded steps capped at degree 10 and calls the exact transfer. On both closed reference triangles it tests strict positivity of all Bernstein coefficients of $h_0$ and of $Th_0-mh_0$, at degrees 10 and 14 respectively. To see the test, write a polynomial in ordinary coordinates as $\sum c_{kl} x^k y^l$. At degree $d$ its Bernstein coefficient at $(i,j,d-i-j)$ multiplied by $d!$ is
$$
 \sum_{k\le i,l\le j} c_{kl}
 {i\choose k}{j\choose l}k!l!(d-k-l)! .
$$
This follows by multiplying each monomial by $(x+y+(1-x-y))^{d-k-l}$ and comparing multinomial coefficients. The Bernstein basis is nonnegative and sums to one. The factor $3^{k+l}$ in `bern` converts the shifted coefficients into $c_{kl}$. Finitely many strictly positive minima give $Th_0\ge(m+\eta)h_0$ almost everywhere for some $\eta>0$. Iteration and the spectral radius formula give $r(A)\ge(m+\eta)^2$.

For completeness, the positive eigenfunction can be obtained from the midpoint matrices. The matrix of $A_q$ on the cells is strictly positive. For a positive finite matrix $B$, normalization of $Bx$ by the sum of its entries maps the probability simplex continuously into its interior. A fixed point gives a positive eigenvector. Conjugating by the diagonal of that vector makes every row sum equal to the positive eigenvalue, which therefore equals the spectral radius. The Perron eigenvalue of $A_q$ tends to $r(A)$ by the nonzero cluster convergence above, using compactness and $r(A)>0$. For normalized positive eigenvectors $f_q$, the relation $A f_q-r(A) f_q\to0$ and compactness give a convergent subsequence with unit nonnegative limit $f$ and $Af=r(A)f$. Since the kernel is positive almost everywhere, $f>0$ almost everywhere. The same reasoning for the adjoint gives a strictly positive left eigenvector. For $Ag=\alpha g$ with $|\alpha|=r(A)$, the inequality $A|g|\ge r(A)|g|$ is equality by pairing with that left eigenvector. Equality in the triangle inequality for a strictly positive kernel forces $g$ to have constant complex phase almost everywhere on its support. Thus $\alpha=r(A)$. Two independent such eigenvectors would admit a nonzero linear combination orthogonal to the positive left vector, impossible by the same argument. A generalized vector mapping to $f$ under $A-r(A)$ is excluded by pairing with the left vector. Since $T$ commutes with $A$ and is positive, $Tf=\lambda f$ with $\lambda=\sqrt{r(A)}>m$. This is the unique simple peripheral eigenvalue.

Put $Q_f=I-ff^*$ for the unit vector $f$. In a basis starting with $f$, the first entry of $A$ is $\lambda^2$. Dropping the first row yields
$$
 \|Q_f A\|^2 \le \|Q_f A\|_{HS}^2\le H-\lambda^4<H-m^4<0.132^2 .
$$

Now take the degree-148 real trial $h$. Define
$$
 B=\|h\|^2,\quad D=[h,h],\quad R=[h,Th]/D,\quad r=Th-Rh,\quad W=\|r\|^2.
$$
The routine `perron` forms $e=Th-ah$ at the trial scalar, $s=[h,e]/D$, then $R=a+s$ and $W=\|e\|^2-2s\langle h,e\rangle+s^2 B$. It checks $B<5$, $D>4$, $m<R<0.623$ and $0<W<10^{-325}$. Write $h=cf+u$, $u\perp f$. Applying $Q_f$ to $(A-R^2)h=(T+R)r$ gives
$$
 \|u\|\le\frac{1+R}{R^2-0.132}\sqrt W<7\sqrt W .
$$
By the reflected orthogonality $[h,r]=0$,
$$
 (\lambda-R)[cf,h]=[cf,r]=-[u,r].
$$
The denominator has modulus at least $D-7\sqrt{BW}>7D/8$. Therefore $|\lambda-R|\le8W/D$. The two computed endpoints round $R\pm8W/D$ outwards to multiples of $10^{-350}$ using floor and negative floor.

## Isolation by 15 real columns

Let $V:\mathbb C^{15}\to L^2$ have the real columns produced by `generate`. For a nonreal trial center $z=a+ib$, write $v=x+iy$ with consecutive columns $x,y$. Use the real block
$$
 Z_z=\begin{pmatrix}a&b\\-b&a\end{pmatrix},
$$
so the two columns of $TV-VZ$ are the real and imaginary parts of $(T-z)v$. For a real trial use a one-dimensional block. Thus $Z$ is normal, with eigenvalues the centers and their conjugates. The first six representatives give ten columns. The other four representatives give five more columns.

For each representative `residual` and `weights` evaluate $E=\|(T-z)v\|^2$ exactly and check $E<10^{-58}$. All centers have modulus less than one. Hence, with $F_2=AV-VZ^2$,
$$
 \|F_2\|_{HS}\le(\|T\|+\|Z\|)\|TV-VZ\|_{HS}
 <2\sqrt{10\cdot10^{-58}}<10^{-28}.
$$

The positive definite Gram matrix $G=V^*V$ and $B_0=(A^*V)^*(A^*V)$ are exact. The latter uses $A^*=JT^2J$ and omits only the outer isometry $J$ in the inner products. The routine `trsolve` clears denominators, uses fraction-free elimination with positive pivots and verifies the resulting equation $G X=B$ by multiplication for each right-hand side, including $B=I$. This also certifies invertibility. It checks
$$
 \operatorname{tr}G<100^2,\qquad
 \operatorname{tr}G^{-1}<40^2.
$$
Thus $\|V\|<100$ and the left inverse $V^+=G^{-1}V^*$ has norm less than 40. For $P=VV^+$ and $Q=I-P$, orthogonality and cyclicity of a finite-rank trace give
$$
 \tau=\|QA\|_{HS}^2=H-\operatorname{tr}(G^{-1}B_0)
 <1.546\cdot10^{-8}<(125\cdot10^{-6})^2.
$$
In particular $C=QA|_{Q L^2}$ has Hilbert-Schmidt norm at most $\sqrt\tau$.

### Contours and the choice of square root

Set $s=10^9$ and identify the orthogonal direct sum $\mathbb C^{15}\oplus QL^2$ with the original space by $S(c,u)=sVc+u$. Its inverse is $(s^{-1}V^+,Q)$, with norm at most one by orthogonality, and $\|S\|\le10^{11}$. In these coordinates
$$
 \widetilde A=S^{-1}AS=
 \begin{pmatrix} Z^2&0\\0&C\end{pmatrix}+
 \underbrace{\begin{pmatrix}
 V^+F_2 & s^{-1}V^+A|_{QL^2}\\
 sQF_2 &0
 \end{pmatrix}}_{\Delta}.
$$
The first block column of $\Delta$ is $S^{-1}sF_2$. The second has Hilbert-Schmidt norm at most $40\sqrt H/s$. Hence
$$
 \|\Delta\|_{HS}\le p=40/s+s\,10^{-28}<10^{-7}.
$$

Write $t=10^{-6}$. Each of the first ten squared centers has modulus greater than $128t$ and distance greater than $3t$ from every other squared center. The other five have modulus less than $40t$. These comparisons use rational squared distances. On a circle of radius $t$ around any of the first ten squared centers, the normal first block has resolvent norm at most $1/t$. For the second block the geometric series gives a bound $1/(127t-125t)$. Consequently adding $u\Delta$ for $0\le u\le1$ preserves invertibility on the circle and the resolvent bound is less than $2/t$. The contour projection varies continuously and has constant rank one, its rank at $u=0$. In the original coordinates the resolvent norm is bounded by $2\cdot10^{17}$. The same distance argument excludes spectrum outside the circles with modulus greater than $126t$.

To specify the eigenvalue of $T$ itself and sharpen its enclosure, let $\Pi$ be the contour projection of $A$ about $z^2$. Its range is invariant under $T$, so $T$ acts there by some scalar $\mu$. The identity
$$
 (\zeta-A)^{-1}v=
 \frac{v+(\zeta-A)^{-1}(A-z^2)v}{\zeta-z^2}
$$
integrated around the circle gives
$$
 \|\Pi v-v\|\le 2\cdot10^{17}\|(A-z^2)v\|
 \le \delta\sqrt E,\qquad \delta=4\cdot10^{17}.
$$
The radius cancels against the contour length. In particular this estimate does not assume a sign for the square root. With $r=(T-z)v$, the checker uses the two real components of the bilinear pairings to verify, for each claimed radius $e_z$,
$$
 |[v,v]|>1/100,\qquad 100\delta\sqrt E<1/200,\qquad
 |[v,r]|<e_z/400,\qquad \delta E<e_z/400 .
$$
Since $\|v\|\le\sqrt{\operatorname{tr}G}<100$, this implies $|[\Pi v,v]|>1/200$. By symmetry,
$$
 |\mu-z|=\frac{|[\Pi v,r]|}{|[\Pi v,v]|}
 \le\frac{|[v,r]|+\delta E}{|[\Pi v,v]|}<e_z .
$$
Conjugation supplies the negative imaginary partners and forces reality at the real centers. The sharp Perron interval lies inside the first disk, and its square inside the first contour. Thus the first eigenvalue is $\lambda$. Each of the other nine is also simple by the rank-one calculation. The five auxiliary columns have no individual eigenvalue claims.

### Fourth-power bound

The similarity above is useful a second time. For any finite selection of nonzero eigenvalues of a compact Hilbert-Schmidt operator with their full algebraic multiplicities, triangularize the restriction to the sum of the corresponding generalized eigenspaces in an orthonormal basis. The sum of squared eigenvalue moduli is bounded by the full squared Hilbert-Schmidt norm. Increase the finite selection to include all nonzero eigenvalues. Applying this argument to $\widetilde A$ gives a bound on $\sum_j |z_j|^4$ for the actual eigenvalues of $T$.

Let $w_i$ be all 15 trial centers counted with conjugates. In expanding the squared Hilbert-Schmidt norm only the upper-left error block has a cross term. Its norm is at most $40\cdot10^{-28}$, while $\|Z^2\|_{HS}<\sqrt{15}<4$. Thus
$$
 \sum_j |z_j|^4\le
 \sum_{i=1}^{15}|w_i|^4+\tau+p^2+2\cdot4\cdot40\cdot10^{-28}.
$$
For each isolated value $|z_i|^2>|w_i|^2-3e_{w_i}>0$, by the disk estimate. After subtracting the resulting ten lower bounds, the exact rational comparison in `spectral` gives
$$
 \sum_{j>10}|z_j|^4 < (0.0187m)^4 .
$$
In particular every remaining modulus is smaller than the tenth. For $N\ge4$, the $\ell^N$ norm is bounded by the $\ell^4$ norm (divide by the latter and compare term by term). Division by $\lambda^N$ now gives the stated trace estimate. Since each nonleading ratio has modulus less than one, $M_N\sim(2\lambda)^N$.

## Small rings and global ranking

The checker uses short rational complex numbers $q_j$ for the nine ratios $z_j/\lambda$, taking floors at 18 decimal places after division of each center by $\ell=0.62243605568320926592$. It verifies $|q_j|<u_j-10^{-17}$ with $u_j=0.294$ for the leading pair and $0.087$ for the rest. Let $L,U$ be the Perron endpoints. The comparison
$$
 |\Re(w_j-\ell q_j)|+|\Im(w_j-\ell q_j)|+
 e_{w_j}+\max(|\ell-L|,|\ell-U|)<m\,10^{-17}
$$
proves $|z_j/\lambda-q_j|<10^{-17}$ since $|q_j|<1$. The power error is at most $N u_j^{N-1}10^{-17}$ by factoring the difference of powers. The sum of these errors is added to the trace bound at sizes 4 through 24. At size 3 use $d_3=1/(4\lambda^3)-1$ directly. Comparing both endpoints of this interval to the nine-term rational sum, including its power error, proves the $0.0187^3$ bound separately.

Each resulting interval lies strictly on one side of zero. Absolute endpoints are compared with the integer powers of the ranking thresholds, so no numerical roots enter. The remaining sizes through 24 have $b_N<0.3025$. Finally
$$
 2(0.294)^{25}+7(0.087)^{25}+(0.0187)^{25}<(0.3025)^{25}.
$$
After division by the right side each term decreases with the exponent. This proves the strict cutoff for every $N\ge25$.

## Independent numerical checks, outside the certificate

The initial tensor Gauss-Legendre Nyström calculations used 32 and 76 nodes per coordinate. They gave the following numerical ordering. Multiplicity in the table counts both members of a pair. All displayed individual modes appeared simple. Rows beyond index 10 are exploratory only.

| Indices | Approximate eigenvalues | Modulus | Count |
|---|---|---:|---:|
| 1 | 0.622436056 | 0.622436056 | 1 |
| 2, 3 | -0.047799128 ± 0.176602847 i | 0.182957160 | 2 |
| 4, 5 | -0.046393888 ± 0.027098748 i | 0.053728344 | 2 |
| 6 | 0.049988811 | 0.049988811 | 1 |
| 7, 8 | 0.009479040 ± 0.011756923 i | 0.015102232 | 2 |
| 9, 10 | -0.002357645 ± 0.012192374 i | 0.012418231 | 2 |
| 11 | 0.005389513 | 0.005389513 | 1 |
| 12, 13 | 0.003631400 ± 0.003277978 i | 0.004892055 | 2 |
| 14 | -0.004501894 | 0.004501894 | 1 |
| 15 | -0.003758454 | 0.003758454 | 1 |

A separate calculation used a longer degree-174 projected sequence with different filters, then degree 163 for the Perron trial and 74 for the other trials. It shared the centroid trial construction, but evaluated the quotient by a separate shifted-Legendre discretization of the original symmetric integral
$$
 \int h(y,x) F(x+y+z) h(y,z)\,dx\,dy\,dz .
$$
At fixed $y$, split each outer variable at $1-y$ and map its two pieces to unit intervals. The global cubic $(s^3-3(s-1)^3)/6$ uses only the first four moments. The two corrections reduce, after reflection and scaling, to the kernel $(1-u-v)_+^3$. Its action on a shifted Legendre polynomial is six times its fourth primitive with zero initial data evaluated at $1-u$. Single integration sends $L_j$ to $(L_{j+1}-L_{j-1})/(4j+2)$ for $j>0$, and $L_0$ to $(L_1+L_0)/2$. This gives a banded evaluation independent of the transfer and Duffy moment code. The calculation used rational moments and high-precision mpmath for extraction and evaluation. All ten estimates were strictly internal. The Perron estimate had distance about $2.22\cdot10^{-327}$ to the nearer endpoint. The five remaining representatives differed from their centers by less than $2\cdot10^{-91}$, $2\cdot10^{-86}$, $2\cdot10^{-84}$, $10^{-73}$ and $2\cdot10^{-70}$, respectively.

For the small rings, the table compares direct matrix traces from a 12-node Nyström calculation with 55-digit arithmetic and a 32-node calculation in double precision. The third column of estimates uses a 22-dimensional recurrence fitted to the auxiliary projected sequence, with power sums computed by Newton identities at 550 digits. The last column is the sum of the ten leading powers. These are numerical comparisons at finite resolution. In particular, fixed-grid discretization error can exceed the spectral tail.

| N | 12 nodes | 32 nodes | 22-mode trace | Ten leading terms |
|---|---:|---:|---:|---:|
|3|0.250000021242|0.249999999630|0.249999998656|0.250000143378|
|4|0.151197772817|0.151197759409|0.151197759679|0.151197759175|
|5|0.093031055898|0.093031046414|0.093031046621356|0.093031046624530|
|6|0.058153620148|0.058153612680|0.058153612837208|0.058153612837180|
|7|0.036209417505|0.036209412071|0.036209412185209505|0.036209412185209365|
|8|0.022528535702|0.022528531854|0.022528531935434755|0.022528531935434753|

Before rounding the table, the 15-, 18-, 20- and 22-dimensional auxiliary power sums each agreed with the ten-term sum to within $(0.0187\lambda)^N$ for every listed $N$. Only the rational argument above supplies the infinite-dimensional bounds.

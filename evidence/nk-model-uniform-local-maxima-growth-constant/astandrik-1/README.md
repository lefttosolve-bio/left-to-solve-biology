# How rare are landscapes with at least the mean number of peaks?

This computation treats the binary adjacent NK ring with independent, identically distributed entries in every table. A peak beats every one-bit neighbor. All logarithms are natural. The window size is $K+1$.

**Normalization.** All interval widths refer to $\lambda=\lim_N\Pr(G_N)^{1/N}$ for the event $G_N$ that a specified word is a peak. The growth constant for the mean number of peaks is $2\lambda$. The distinction matters for the uniform case because doubling the endpoints also doubles the width.

**Machine claim.** The last line of `python -I run.py` gives the Gaussian $K=1$ probability constant $\lambda$ in a rational interval of width $10^{-399}$. The program reconstructs the two endpoints. It never reads `claim.json`. This interval reproduces the one in [PR 488](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/488) and [PR 1194](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1194). We use the scaled Hermite factorization from [mrcoven94, revision a955c10](https://github.com/mrcoven94/left-to-solve-biology/blob/a955c10ef309a54bc2a6bf489cbdafe5f93bbace/evidence/nk-model-uniform-local-maxima-growth-constant/mrcoven94-2/README.md). We claim no precision improvement over those submissions.

**Additional results.** The first line gives the uniform $K=2$ interval $[0.622435878617,0.622436484079]$ of width $0.000000605462$, and the quantities below. These extra fields are checked in the program and need mathematical review. The site comparator reads only the last line. Both main probability constants meet the requested numerical tolerance. The displayed uniform width is checked again after rounding both endpoints outwards to twelve decimal places. No warm-up is claimed here.

Let $M_N$ count all peaks, $\alpha=\log(2\lambda)=\lim N^{-1}\log\mathbb E M_N$, and $\Lambda(s)=\lim N^{-1}\log\mathbb E M_N^s$. With $A_N=\{M_N\ge\mathbb E M_N\}$ put

$$
 O_N=\mathbb E\min(1,M_N/\mathbb E M_N)
 =\Pr(A_N)+\frac{\mathbb E[M_N\mathbf1_{A_N^c}]}{\mathbb E M_N}.
$$

The [accompanying analytic note](../../../notes/nk-model-uniform-local-maxima-growth-constant/astandrik-1.md) proves existence, analyticity, strict convexity, the local limit and the two asymptotic prefactors for fixed $K\ge1$ and arbitrary atomless entries. In particular $I=\max_{0\le s\le1}(s\alpha-\Lambda(s))$ is the common exponential rate of the two terms of $O_N$. The finite upper bounds below hold independently of that asymptotic argument.

| Model | Result |
|---|---|
| Gaussian $K=1$ | $\Lambda'(0)\in[0.1134587588,0.1134587631]$, $\alpha\in[0.132359285806603,0.132359285806604]$, $\Lambda'(1)\in[0.150565,0.150567]$ |
| Gaussian $K=1$ | $I\in[0.0046521057,0.0046521090]$, $O_N\le1.55e^{-0.004652105773N}$ for $N\ge3$ |
| Uniform $K=2$ | $\alpha-\Lambda'(0)>0.002020$, $O_N\le1.32625e^{-0.0003545708929N}$ for $N\ge14$ |

Here $\Lambda'(0)$ is the ordinary logarithmic count per site. The count law under the weight $M_N/\mathbb E M_N$ is also its law conditional on one specified genotype being a peak, by bitwise translation symmetry. Its logarithmic count per site is $\Lambda'(1)$. See [Durrett and Limic (2003), p. 1716 and section 7](https://sites.math.duke.edu/~rtd/reprints/paper127.pdf#page=4) for the size bias and the original central limit theorem. The finite inequalities and rates address the difference between the two laws.

**Reading the output.** The two JSON lines retain the earlier format and the original, looser diagnostic prefactors. The improved finite bounds are additional assertions in `two_end_bound` and `short_tilt_bound`. Both run on every successful invocation. They use the actual integer test vectors and rational transfer bounds. The Gaussian shooting lengths are 358 and 23 per parity.

## 1. Gaussian probability constant

Write spins as $u,v=\pm1$ and expand

$$
 2\phi_i(u,v)=C_i+a_i u+b_i v+J_i uv .
$$

By orthogonality the four coefficients are independent standard normals. The fields $H_i=a_i+b_{i-1}$ have variance two. The fields and bonds $J_i$ are all independent. At a peak the middle spin is the sign of $H_i+J_{i-1}u_{i-1}+J_iu_{i+1}$. Ties have probability zero. Set $h_i=H_i/\sqrt2$. A fixed genotype can be made all plus by deterministic sign changes of fields and incident bonds. This includes the closing bond.

For $t=0$ or $0.03$ tilt by $\exp(tS_N)(1-4t^2)^{N/2}$ where $S_N=\sum(h_i^2-J_i^2)$. This is normalized by the Gaussian integral and preserves the sign symmetry. The tilted field and bond variances for $h_i,J_i$ are $1/(1-2t),1/(1+2t)$ respectively. Integrating fields for the all-plus genotype gives the kernel $\Phi(b(x+y)/\sqrt2)$ on standard Gaussian measure, $b^2=(1-2t)/(1+2t)$. Its cyclic $N$-fold integral is the operator trace for $N\ge2$ by the Hilbert–Schmidt pairing with the $(N-1)$st power. The expectation of the count is $2^N$ times this trace.

### Scaled Hermite compression

Set $w(x)=(2\pi)^{-1/4}e^{-x^2/4}$. Carry the operator to Lebesgue measure by multiplying its kernel by $w(x)w(y)$ and call the result $T$. For $L=\partial_x+x/2$,

$$
 LT(x,y)=\frac b{2\sqrt\pi\sqrt{2\pi}}
 e^{-(1+b^2)(x^2+y^2)/4-b^2xy/2}.
$$

Put $\omega=\sqrt{1+2b^2}/2$, $r=(2\omega-1)/(2\omega+1)$, $z=r^2$. In the orthonormal oscillator basis $h_j$ of frequency $\omega$, $LT$ has eigenvalues $\sqrt{r/(2\pi)}(-r)^j$. To verify the normalization integrate the displayed kernel against the Hermite generating function $\exp(-\omega y^2/2+2\sqrt\omega yu-u^2)$. Completing the square gives $\sqrt{r/(2\pi)}$ times the same generating function at $(x,-ru)$. All differentiations have Gaussian domination on bounded parameter sets. The ladder identity is

$$
 Lh_j=(\sqrt j h_{j-1}-r\sqrt{j+1}h_{j+1})/\sqrt{1-z}.
$$

Thus $Lw=0$ and normalization give $u_i=\langle w,h_{2i}\rangle$ with $u_0^2=\sqrt{1-z}$ and $u_{i+1}/u_i=r\sqrt{(2i+1)/(2i+2)}$. Reflection of both arguments gives the complementary distribution function, hence the diagonal parity blocks are $uu^\top/2$ and zero. The cross block $B_{ij}=\langle h_{2i},Th_{2j+1}\rangle$ satisfies

$$
 \sqrt{2j+1}B_{ij}-r\sqrt{2j}B_{i,j-1}
 =\sqrt{1-z}\sqrt{r/(2\pi)}\, z^i\mathbf1_{\{i=j\}}.
$$

Use the coefficient of $h_{2j}$ in $LT h_{2i}$ and $B_{i,-1}=0$. Induction gives $B_{ij}=u_i v_j\mathbf1_{\{i\le j\}}$. Thus `gaussian_weights` encloses $A_i=u_i^2,\ C_i=v_i^2$ by the following recurrence.

$$
 A_0=\sqrt{1-z},\quad C_0=A_0r/(2\pi),\quad
 A_{i+1}=A_i z(2i+1)/(2i+2),\quad C_{i+1}=C_i z(2i+2)/(2i+3).
$$

Compress to the first $m$ coordinates of each parity. For a nonzero eigenvalue $q$ and components $e_i,o_i$ set $x_i=\sum_{k<i}u_k e_k$ and $y_i=x_m/2+\sum_{j=i}^{m-1}v_j o_j$. Then $q e_i=u_i y_i$ and $q o_i=v_i x_{i+1}$. This is equivalent to

$$
 x_0=0,\quad y_0=1,\quad x_{i+1}=x_i+A_i y_i/q,\quad
 y_{i+1}=y_i-C_i x_{i+1}/q,\quad 2y_m=x_m .
$$

Indeed $y_0=0$ would give the zero vector. Conversely the last equality recovers the defining sums. Newton iteration supplies only trial points. `shoot` verifies opposite strict signs of $2y_m-x_m$ for two rational $q>1/2$ by directed integer arithmetic and guards the signs of factors. There is an eigenvalue between the trials by continuity.

Let $P$ keep the first $m$ functions of each parity, $q_m$ be the largest eigenvalue of $PTP$, and $\lambda_t$ that of $T$. The sign tests put $q_m>1/2$. The Hilbert-Schmidt norm squared of $T$ is at most $1/2$ since $\Phi^2\le\Phi$ and the mean of this cdf is $1/2$. At $t=0$ the value is $1/3$ by the probability integral transform. Compression cannot increase this norm, so the isolated eigenvalue in the shooting bracket is the largest one.

**Quadratic truncation bound.** Put $\delta=\|T-PTP\|_{\rm HS}$. For any unit vector $f$ let $a=\|Pf\|^2$. The difference operator is orthogonal in Hilbert-Schmidt inner product to $(Pf)\otimes(Pf)$. Since $\|f\otimes f-(Pf)\otimes(Pf)\|_{\rm HS}^2=1-a^2$,

$$
\langle Tf,f\rangle\le q_m a+\delta\sqrt{1-a^2}\le \sqrt{q_m^2+\delta^2}.
$$

Rayleigh monotonicity gives $q_m\le\lambda_t$, so
$0\le\lambda_t-q_m\le\delta^2/(\lambda_t+q_m)\le\delta^2$.
In particular only the upper endpoint needs inflation. With $a_m=\sum_{i\ge m} A_i$, the parity blocks give

$$
 \delta^2=\frac{1-(1-a_m)^2}{4}
 +2\sum_{j\ge m}C_j\sum_{i\le j} A_i
 \le \frac{a_m}2+2\sum_{j\ge m} C_j.
$$

Both consecutive weight ratios are at most $z\sqrt{(i+1)/(i+2)}$, since
$(2i+2)^2/(2i+3)^2\le (i+1)/(i+2)$ and the other ratio is smaller after removing $z$. Hence $A_i\le A_0 z^i/\sqrt{i+1}$ and likewise for $C_i$. Summing the tails gives

$$
 \delta^2\le \frac{(1/2+r/\pi)r^{2m}}{\sqrt{1-r^2}\sqrt{m+1}}
 <\frac{59\,\bar r^{2m}}{96\sqrt{m+1}}.
$$

Here $r<\bar r<0.27$, $\sqrt{1-r^2}>0.96$ and $\pi>3$. The two strict comparisons with $\bar r$ and the tail allowances are made by squaring positive quantities in `spectral_tail`.

| Tilt $t$ | $\bar r$ | $m$ per parity | Decimal scale exponent | Half-width of shooting bracket and upper tail allowance |
|---|---:|---:|---:|---:|
| 0 | $26795/100000$ | 358 | 440 | $10^{-411}$ |
| $3/100$ | $1/4$ | 23 | 52 | $10^{-28}$ |

The Machin identity and alternating sums enclose $\pi$, and integer square roots are rounded outwards. We enclose the compressed eigenvalue by $[L,R]$ and return $[L,R+\text{allowance}]$ before outward decimal rounding. The final width is checked independently of Newton's accuracy.

Let $\lambda_t$ denote the top eigenvalue. The sum of absolute $N$th powers of the other eigenvalues is bounded by the $N/2$ power of the sum of their squares. The checked bounds on that sum are $(0.16\lambda_0)^2$ at zero tilt and $(0.75\lambda_t)^2$ at $t=0.03$. This identifies the growth constant and yields $\mathbb E M_N\ge e^{N\alpha}(1-0.16^N)$.

For an auxiliary event measurable without counting peaks, take $B=\{S_N\le-0.114N\}$. Markov's inequality on $e^{-u S_N}$ for $u=0.028$ and the lower bound on the tilted density outside $B$ give

$$
 \Pr(B)\le e^{-r_0 N},\qquad
 \mathbb E[M_N\mathbf1_{B^c}]/\mathbb E M_N\le2 e^{-r_1 N},
$$

where $r_0=0.114u+\frac12\log(1-4u^2)$ and $r_1=\log(\lambda_0/\lambda_t)+\frac12\log(1-4t^2)-0.114t$ both exceed $0.0016$. Here $(1+0.75^N)/(1-0.16^N)<2$ for $N\ge3$.

## 2. Gaussian count moments

### Comparing an open path with the ring

Take $n+1$ tables on bits $0,\ldots,n+1$, testing only bits $1,\ldots,n$. Let $W_n$ count assignments including endpoints. For $s>0,n\ge2$,

$$
 \mathbb E M_{n+1}^s\le\mathbb E W_n^s\le12\cdot16^{\max(1,s)}\mathbb E M_{n+2}^s .
$$

The first inequality identifies the endpoints and drops one comparison. For the second group by the four bits $0,1,n,n+1$. Given all middle tables, a group size increases with the active endpoint values and decreases with the competitors. Requiring each endpoint table to prefer its outer bit at its specified inner neighbor has probability $1/4$ and is positively correlated with the powered group count, by the product covariance inequality after reversing the competitors. An independent closing table prefers the prescribed pair against both flips with probability $1/3$. Every assignment of that group is then a ring peak. For the 16 groups use $(\sum t_i)^s\le16^{(s-1)_+}\sum t_i^s$. Hence their common exponential rate is $\Lambda(s)$.

On the path, flip spin signs successively to make all bonds positive. Given the original signs the changed fields retain their independent symmetric laws. A ring can retain a minus sign at the seam. There the rules act on neighbors multiplied by their respective bond signs.

Use $x,y$ for successive magnitudes of bonds, each with density $w(x)=\sqrt{2/\pi}e^{-x^2/2}$ on $x\ge0$. Set $E(x)=\operatorname{erf}(x/2)$. Splitting the independent field at $\pm(x+y),\pm|x-y|$ gives six rules. For state $i=(a,b,c,d)$ count partial assignments by the pair (previous spin, current spin) in row order with minus first. Write $X=a+c$, $Y=b+d$, $Z=a+d$. Summing the previous spin gives the transitions below.

| Rule | Probability conditional on $x,y$ | New state |
|---|---|---|
| Copy left | $E((x-y)_+)$ | $(a,a,d,d)$ |
| Copy right | $E((y-x)_+)$ | $(X,0,0,Y)$ |
| AND | $(E(x+y)-E(\lvert x-y\rvert))/2$ | $(X,a,0,d)$ |
| OR | Same as AND | $(a,0,d,Y)$ |
| Forced minus | $(1-E(x+y))/2$ | $(X,X,0,0)$ |
| Forced plus | Same as forced minus | $(0,0,Y,Y)$ |

From either initial state $f_-=(1,1,0,0), f_+=(0,0,1,1)$ the three sums stay positive and $b\le a,c\le d$. Starting with $f_-+f_+$ gives $Z_n\le W_n\le2 Z_n$ for the terminal diagonal sum. The two initial counts enter linearly before taking powers. Here $Z_n$ refers only to a terminal path sum. The notation $Z_N(z)$ in the analytic note denotes a moment of the ring count.

### A finite comparison of directions

`construct` closes from $f_\pm$ under updates divided by their gcd, retaining entries at most 20. All 1798 directions and all six transitions per direction are handled. A transition from $i$ to an unscaled image $v$ has base log reward $\log(Z(v)/Z(i))$. Any exact remaining suffix followed by $Z$ is a nonnegative linear functional $H$, positive on reachable states.

For a deterministic replacement $x$ of the same support, the correction is between the logs of the extreme coordinate ratios of $v/Z(v)$ to $x/Z(x)$. This is exact for a retained direction. For a split into two directions of the same support we have

$$
 v/Z(v)=p x/Z(x)+(1-p)y/Z(y).
$$

With $X=H(x)/Z(x),Y=H(y)/Z(y)$ we must compare the function at the mean with the mean of functions.

* For the ordinary log, let $R$ be the maximum of $x_i/y_i$ divided by the minimum on the support. The ratio of the larger of $X,Y$ to the smaller is at most $R$. Divide by the smaller. The Jensen loss is between zero and $(R-1)^2/8$ by the second derivative bound one for log on $[1,\infty)$ and the variance bound $(R-1)^2/4$.
* For a power $s$ let $d$ be the maximum absolute log coordinate ratio of the normalized vectors. Write $F(t)=\log(pX^t+(1-p)Y^t)$. Then $F(0)=0$, $0\le F''(t)\le d^2/4$. The required log correction $sF(1)-F(s)$ is between zero and $s(1-s)d^2/8$ by interpolation with remainder. The order reverses above one, with absolute bound $s(s-1)d^2/8$. Scale the base log reward by $s$ in both cases for the powered calculation.

In detail, for each fixed exact suffix and rule $c$, with $g^\pm_{ijc}$ the multipliers including the routing probabilities,

$$
 \sum_j g^-_{ijc}(H(j)/Z(j))^s \le (H(v)/Z(i))^s
 \le \sum_j g^+_{ijc}(H(j)/Z(j))^s.
$$

Apply this to the first step. Each child term has a shorter exact suffix to which the same comparison applies. All preceding coefficients are positive, and at the last step $H=Z$ leaves a terminal value of one. The log corrections add in expectation, and the powered expectations compare by positive multiplication. The projection coins are independent of the table inputs. No independence is assumed between the incoming magnitude and the state.

### The ordinary rate

A forced site has probability $1/3$. For one specified sign the two one-bit differences from one adjacent table must both exceed the two negated differences from the other. All four are iid continuous and symmetric, so the probability is $1/6$. Events at alternate sites are independent on a path. At each force the direction is reset, and the new diagonal sum counts completed segments multiplicatively. Between forced vertices at least one assignment exists by maximizing with fixed ends. Coupling with a line of tables, the end fragments and the segment across the seam have bounded expected lengths by the alternate-site geometric bound. Their expected logarithmic cost is bounded. The same argument applies to rewards up to the first reset. Thus the stationary reward brackets the limit of $\mathbb E\log M_N/N$, equal to $\Lambda'(0)$ by analyticity as proved in the note.

For the stationary conditional distribution $f_i(x)$ of direction before the next step, use forward images

$$
 (B_c h)(y)=\int_0^\infty w(x)h(x)K_c(x,y)\,dx ,
$$

where $K_c$ is the conditional probability in the table. Route them with the specified probabilities. Forced images use the constant input one since $\sum_i f_i(x)=1$. This gives $f=b+Af$ with four nonforced rules in $A$. In $\int w(x)\sum_i |f_i(x)|\,dx$ the norm of $A$ is at most one and that of $A^2$ at most $2/3$. Ignoring the first rule leaves the second site with fresh iid magnitudes and survival requires no force there. Discarding paths leaving $[0,8]$ preserves both bounds. Hence the inverse norm for $I-A$ is at most six.

### The backward comparison and the finite probability bound

For `pressure_at`, `moment_costs` first constructs the scaled log bounds, then `moment_edges` produces outward weights including routing probabilities. The operator is

$$
 (\mathcal B_s h)(i,x)=\sum_{j,c}g_{ijc}\int_0^\infty w(y)K_c(x,y)h(j,y)\,dy .
$$

Exchanging variables interchanges the two copy kernels. Positive lower and upper tests may differ. Verify $\mathcal B_s^-h\ge l h$ for the lower projection and $\mathcal B_s^+h\le U h$ for the upper. On $[0,8]$ all trial coefficients are positive and at most one. Outside, extend by zero below and eight above. Iteration against terminal value one, integrating the initial law and using the open path comparison proves $\log l\le\Lambda(s)\le\log U$. The lower test has positive initial integral. The upper test is bounded away from zero.

At $0<s<1$ splitting the initial state and using the terminal factor two gives

$$
 \mathbb E M_N^s\le
 2^{s+1}U^{N-1}\frac{h_{\max}+8\tau}{h_{\min}} ,
$$

where $\tau=2\cdot10^{-15}$ bounds the half-normal tail at eight, and extrema are of coefficients on the compact cells. Since $\min(1,v)\le v^s$ and $U\ge1$, the lower bound on $\mathbb E M_N$ in Section 1 gives

$$
 O_N\le\frac{4(h_{\max}+8\tau)}{h_{\min}(1-0.16^3)}
  e^{-N(s\alpha-\log U)}\qquad(N\ge3).
$$

At $s=0.495272$ the prefactor is below 7 and the rate above $0.0046521057$. The first line includes `central_upper_test`. Divide `minimum` and `maximum` by `scale` for the two extrema. `upper_multiplier` gives the exact rational $U$.

For $f(s)=s\alpha-\Lambda(s)$, `crossover` encloses $f$ at this center and at offsets $\pm1/4000$. It verifies that the middle lower endpoint exceeds both outer upper endpoints. Concavity places the maximizer inside, and the maximum is at most twice the middle upper endpoint minus the smaller outer lower endpoint by extending the opposite secant. The upper pressure bounds at $1\pm h$, $h=11/10^6$, give the interval for $\Lambda'(1)$ between $(\alpha_- -\Lambda^+(1-h))/h$ and $(\Lambda^+(1+h)-\alpha_-)/h$. Every exponent is an exact rational. An input guard rejects floats since even exactly representable dyadic inputs can lose low bits on multiplication by scaled logs.

### A two-end bound for the Gaussian ring

The preceding factor below 7 stays in the diagnostic output for comparison. The following estimate uses the same test at $s=0.495272$.

Keep spin 0 unchanged. Transform the others successively to make the first $N-1$ bonds positive. The remaining sign $\eta$ is the product of all bond signs. Replace spin 0 at the right end by a new spin $u_N$. With positive bonds, test only sites $1,\ldots,N-1$, leaving both endpoints free. Write $x=|J_0|$, $y=|J_{N-1}|$ and $\mathcal D$ for all magnitudes and transformed interior fields. These fields have the same iid law for every choice of the original signs. Hence $\eta$ is fair and independent of $\mathcal D$ and the omitted field $H_0\sim N(0,2)$.

Of the $W$ admissible paths let $Z_L$ count those with $u_0=u_1$, and $Z_R$ those with $u_{N-1}=u_N$. Changing a disagreeing endpoint to agree helps its sole interior comparison. This gives an injection, so $W/2\le Z_L,Z_R\le W$. In particular both counts are positive. Put

$$
 A=\Phi((x+y)/\sqrt2),\quad B=\Phi((x-y)/\sqrt2),\quad
 d_L=A+B-1,\qquad d_R=A-B .
$$

For each path, $u_N=\eta u_0$ has probability $1/2$. Conditional on this equality the probability for the omitted field is $\Phi((xu_0u_1+yu_Nu_{N-1})/\sqrt2)$. The four values for double disagreement, left agreement only, right agreement only and double agreement are $1-A,B,1-B,A$. Summing gives

$$
 V=2\mathbb E[M_N\mid\mathcal D]=(1-A)W+d_L Z_L+d_R Z_R .
$$

Suppose $Z_L\ge Z_R$ and write $t=Z_L/Z_R\in[1,2]$. Then $V\le Z_R[1+d_L(t-1)]$. For $0\le d\le1$ the maximum of
$[1+d(t-1)]^s-(1+t^s)/2$ over $1\le t\le2$ occurs at an endpoint. Its derivative has the sign of $d[t/(1+d(t-1))]^{1-s}-1/2$, a nondecreasing expression. Write $g(d)=((1+d)^s-(1+2^s)/2)_+$. Including the reversed case and using conditional concavity,

$$
 2^s\mathbb E[M_N^s\mid\mathcal D]\le V^s
 \le (1/2+g(d_L)) Z_R^s+(1/2+g(d_R)) Z_L^s .
$$

The opposite ends in this formula matter. Conditional on every interior datum except $y$, $Z_R$ is nondecreasing in $y$ since the last test on an agreeing word gains $+y$. In contrast $d_L$ is nonincreasing in $y$ by the even, unimodal normal density. Thus the conditional covariance of $g(d_L)$ with $Z_R^s$ is nonpositive, by differencing two independent copies of $y$. Reverse the path for the other term. With $G(x)=\mathbb E_y g(d_L)$ we get

$$
 2^s\mathbb E M_N^s\le\mathbb E_x[(1+2G(x))\mathbb E(Z_R^s\mid x)].
$$

For independent standard normals $X,Y$, the cdf values at $(X+Y)/\sqrt2,(X-Y)/\sqrt2$ are independent uniforms. Their sum minus one is even in $Y$ and odd in $X$, and is nonnegative for $X\ge0$. Thus $d_L$ has the law of the absolute value of the sum of two independent uniforms minus one. In particular $\Pr(1+d_L>z)=(2-z)^2$ on $[1,2]$.

Set $a=291/200$. The inequalities $2^{99}>(1409/1000)^{200}$ and $a^{62}<(2409/2000)^{125}$, with $99/200<s<62/125$, imply $a^s<(1+2^s)/2$. The convex function $s z^{s-1}$ on $[a,2]$ lies below the secant with endpoint heights $0.411,0.351$, since $s z^{s-1}\le s/\sqrt z$. Integrating this linear upper bound,

$$
 \mathbb E g(d_L)\le \int_a^2 s z^{s-1}(2-z)^2\,dz
 \le \frac{(3\cdot0.411+0.351)(2-a)^3}{12}=\gamma=0.0213679785 .
$$

The direction $v=(1,1,1,1)$ occurs by copying right and then left from $f_-$. Its initial diagonal sum is two. The backward bound above gives
$\mathbb E(Z_R^s\mid x)\le 2^s U^{N-1}h(v,x)/h_{\min}$.
Since $1+2G(x)\le2^s<2$, the tail outside $[0,8]$ contributes at most $16\tau$. For $N\ge6$,

$$
 O_N\le \frac{h_{\max}(1+2\gamma)+16\tau}{U h_{\min}(1-0.16^6)}
 e^{-N(s\alpha-\log U)} .
$$

`two_end_bound` checks the coefficient below $1.55$ and the rate above $c=0.004652105773$ by directed arithmetic using the actual witness. The comparison uses the unrounded rational upper multiplier and a directed lower bound for the Gaussian log mean. For the supplied single-core ARM64 witness the margin over the stated rate is only about $4.96\cdot10^{-15}$. The printed pressure alone does not have enough digits to justify the strict comparison. For $3\le N\le5$, $1.55(1-5c)>1$ suffices. Thus $O_N\le 1.55e^{-cN}$ for every $N\ge3$.

### Numerical error budget for both Gaussian count comparisons

* The tail bound is $e^{-32}/8<\tau$ by integration of the Gaussian density, with a lower Taylor sum for $e^{32}$ checked in the program.
* Use degree 12 trial functions on 16 cells of width $1/2$. Approximate $w$ and $E$ by Taylor polynomials of degrees 15 and 18 on each relevant cell or sum/difference range. Both errors are below $\epsilon=10^{-15}$. Indeed derivatives of $\exp(-x^2/(2v))$ are bounded by absolute moments of a centered normal of variance $1/v$ via the Fourier representation. Use the order 16 and 18 even moments for $w$ and $E'$ respectively. The remainders are at most $4^{-16}/(2^8 8!)$ and $2^{-19}/(4^9 9!\,19)$. The exponential at a center and its integral use 331 terms with arguments at most 64 and omitted term below $10^{-80}$. At scale $10^{48}$ initial errors are below 40 units. Gaussian coefficient recursion grows the error by a factor below ten per step including flooring for at most 18 steps, leaving less than $10^{-25}$ error over the normalized interval.
* Integrate polynomial products exactly. Split diagonal cells at $x=y$. The moving limit gives degree at most $12+15+18+1=46$ and uses $\int_0^u t^i(u-t)^j\,dt=i!j!u^{i+j+1}/(i+j+1)!$. Output Bernstein coefficients bound values by the convex hull property. Round down at $S=2^{54}$. The signed integer matrix products use 27-bit limbs, inner dimension at most 208 and intermediate sums at most $417S<2^{63}$. Forward weights have denominator at most 100. The program checks column sums of absolute values with a Python integer guard.
* Forward. Let $n=1798$ and $r$ be the stored residual after dividing by $S$ in the maximum over columns of the sum over states of absolute values. Trial and image column bounds are two and three. A single image costs $T=20\epsilon+(416+n)/S$ since the kernel error is at most $2\epsilon$, the density error at most $\epsilon$ over length eight and $2\cdot208$ units cover matrix rounding. One dot floor per state remains. The stationary error is at most $6(r+6T+(9n+416)/S+\tau)$, allowing up to two projection floors for each of four rules and elevation. For joint masses add $2\tau+6(T+24\epsilon+2256/S)$ for the endpoint tails and last integration against 752 weights. Use both extrema for every signed approximate mass and inflate each final endpoint by eight times the total error. The program checks the bound eight on absolute rewards.
* Backward. Each integral image costs $12\epsilon+209/S$ for a trial bounded by one. The rounded weights sum to at most four per rule. With integer coefficient defect $D$ the absolute pointwise error is bounded by $(D+41)/S+24(12\epsilon+209/S)+32\tau$. The 41 units pay for 12 weighted products, one rate product and twice 14 elevation units. The absolute intermediate sum including subtraction is below $50S$. Divide by the smallest trial coefficient to perturb the proposed eigenvalue. Outside the compact interval the upper inequality follows from $4(1+8\tau)<8U$ and the lower from positivity.
* Elementary functions. For log, use power-of-two reduction and the odd atanh series through degree 45. Each reduced tail is bounded by $3/(47\cdot3^{47})$. For the powered edge weights enclose the exponential of a rational in $[-8,8]$ through degree 64. Its omitted tail is below $2\cdot8^{65}/65!<1/S$. All exponentials are rounded outwards. Floating point is used to propose trial vectors and rates, with no rounding assumption on that stage.

## 3. Uniform probability constant and a finite rare event

For a table put $z_a=1-2\phi(a)$ and $S_i=\sum_{\mathrm{dist}=2}z_a z_b-\sum_{\mathrm{dist}=1}z_a z_b$, over unordered Hamming pairs. Put $\theta=1/28$, $L=\prod_i(1-\theta S_i)$, $dQ=L\,dP$. Each statistic has mean zero and magnitude at most 24. The density is strictly positive and translation invariant in genotype labels. Denote the fixed-peak probabilities by $P_N,Q_N$.

After integrating four unused addresses the active value $x$ and three centered competitors $a,b,c$ retain density

$$
 D(x,a,b,c)=1-\theta[ab+ac+bc-g(x)(a+b+c)],\qquad g(x)=1-2x.
$$

The bracket is a sum of six pair products on $(-g(x),a,b,c)$, hence between $-2$ and $6$. Before comparing site $i+2$, use active entries $x,y$ of tables $i,i+1$, the two earlier marks $a,b$ in table $i$ and one mark $c$ in table $i+1$. Introduce the next active value $z$ and three raw competitors $u,v,w$ for this comparison. The transfer is

$$
 (\mathcal A_\theta h)(x,y,a,b,c)=
 \int_{[0,1]^4}\mathbf1_{u+v+w<x+y+z}
 D(x,a,b,g(u))h(y,z,c,g(v),g(w))\,du\,dv\,dw\,dz .
$$

Write $q_{\theta,m}$ for the integral of $\mathcal A_\theta^m 1$ against independent uniform active entries and three uniform marks on $[-1,1]$. Each comparison finishes one density. In the original model integration of the competitors leaves a product of increasing functions of three successive active values. Identifying $X_N=X_0$ and then $X_{N+1}=X_1$ in $N$ open comparisons increases the integral by positive covariance at each step. No factor contains both variables being identified. Thus $P_N\ge q_{0,N}$.

Dropping comparisons 0 and 1 leaves $N-2$ steps. The final tables $N-2,N-1$ are unfinished. Integration of the omitted marks gives the terminal factor

$$
 [1-\theta ab+\theta g(x)(a+b)]\, [1+\theta g(y)c]\le(1+2\theta)^2 .
$$

Consequently $Q_N\le(1+2\theta)^2 q_{\theta,N-2}$, and $P_N\le q_{0,N-2}$ by the same argument at zero.

### Exact polynomial bounds

Write $F_j(s)$ for the integral over $u+v+w<s$ in the unit cube with the first $j$ factors marked by $g$. For $0\le s\le2$ translation of the three unit faces gives

$$
 F_j(s)=\sum_{h=0}^j\binom jh\frac{(-2)^h}{(3+h)!}
 [s^{3+h}-(3-2j+2h)(s-1)_+^{3+h}].
$$

Of the three translated coordinates, $j-h$ are marked positions where the constant changes sign. This gives $3-2j+2h$. Reflection gives $F_j(3-s)=\mathbf1_{j=0}-(-1)^jF_j(s)$. Keep eight multi-affine coefficients in the marks. On $x+y\le1$ put $R=1-x-y$ and split the $z$ integral at $R$ and $1-y$. Reflect both coordinates on the other triangle. For total degree $d$ the basis is $R^i y^k/(i!k!(d-i-k)!)$. The new degree is at most $d+8$ including integration and multiplication by the linear factor. The common scale multiplies by $720$ times the denominator of $\theta$.

Each basis term integrates to $\binom{d+2}{i+k+2}/(d+2)!$. The mark average retains the constant component. This computes the two open integrals at step 12. Elevate steps 12 and 13 to common Bernstein degree 104 on each triangle, check positive coefficients and take the extreme ratios. Multi-affinity extends the comparison from the mark corners, and the first two marks are symmetric. This proves pointwise ratio bounds for $\mathcal A_\theta^{13}1/\mathcal A_\theta^{12}1$. Write $\ell_0,u_0$ for the bounds at zero and $u$ for the upper bound at $1/28$. Positivity and the closure inequalities give, for $N\ge14$,

$$
 q_{0,12}\ell_0^{N-12}\le P_N\le q_{0,12}u_0^{N-14},
 \qquad Q_N\le(1+2\theta)^2 q_{\theta,12}u^{N-14}.
$$

This proves $\ell_0\le\lambda\le u_0$ without assuming a symmetric transfer on the square. The code checks the ratio prefactor $(1+2\theta)^2 q_{\theta,12}\ell_0^{12}/(q_{0,12}u^{14})<3$.

### Cost and overlap

Pair the four even-parity cube vertices with their opposites. Their four differences $V_i$ of centered values are independent, with triangular law. The statistic equals $\sum_{i<j}V_iV_j$. For even $k$, $\mathbb E V_i^k=2^{k+1}/((k+1)(k+2))$, and odd moments vanish. `clique_moments` expands powers of the sum and pair products after adding a vertex.

Put $C=-\mathbb E\log(1-\theta S_i)$. The log series through degree 20 plus $\theta^{20}\mathbb E S_i^{20}\cdot 24\theta/[21(1-24\theta)]$ gives $C<0.0018391845$. From $\mathbb E\log M_N\le \log\mathbb E_Q M_N+NC$, the gap is at least $\log(\ell_0/u)-C>0.002020$.

For $B=\{L\le e^{-aN}\}$ with $a=0.003505$ and $s=0.42$, let $\psi=\log\mathbb E(1-\theta S_i)^{-s}$. Bound the series for this negative moment through degree 20. The coefficients $(s)_j/j!$ decrease, so the omitted absolute tail is bounded by the degree-20 term times $24\theta/(1-24\theta)$. The program checks $sa-\psi>0.000354$ and $\log(\ell_0/u)-a>0.000354$. Thus

$$
 P(B)\le e^{-N(sa-\psi)},\quad
 \frac{\mathbb E[M_N\mathbf1_{B^c}]}{\mathbb E M_N}\le e^{aN}Q_N/P_N .
$$

Their sum bounds $O_N$ by the smaller-density rule, giving $4e^{-0.000354 N}$.

### A shorter change of measure

Let $L_i=1-\theta S_i$, $L_*=\prod_{i=0}^{N-3}L_i$, $T=M_N/\mathbb E M_N$. With $G$ the event that a specified word is a peak, translation symmetry gives $\mathbb E[L_*T]=\mathbb E[L_*\mathbf1_G]/P_N$. The numerator increases when comparisons 0 and 1 are omitted. The remaining $N-2$ comparisons finish the densities of precisely tables $0,\ldots,N-3$. Omitted marks at the start are integrated under the original product law. The two unfinished tables now have density one, so the resulting integral is $q_{\theta,N-2}$. Thus

$$
 \mathbb E[L_*T]\le C_*(u/\ell_0)^N,\qquad
 C_*=\frac{q_{\theta,12}\ell_0^{12}}{q_{0,12}u^{14}}
 =C_{\rm full}(14/15)^2
$$

where $C_{\rm full}$ denotes the full-density ratio prefactor of the preceding calculation. Let $r=21/50$, $s=r/(1+r)=21/71$, $m=\mathbb E L_i^{-r}$. By Hölder applied to $(L_*T)^s L_*^{-s}$,

$$
 O_N\le\mathbb E T^s\le C_*^s(u/\ell_0)^{Ns} m^{(N-2)(1-s)}.
$$

Write $r_0,r_1$ for the computed lower bounds on $ra-\log m$ and $\log(\ell_0/u)-a$ at $a=0.003505$. The positive exponent $N-2$ allows $\log m\le k=ra-r_0$ to be applied to the entire power. Since $s=(1-s)r$, the threshold cancels and

$$
 O_N\le C_*^{21/71} e^{-100k/71}
 \exp[-N(50r_0+21r_1)/71]
 \le 1.32625 e^{-0.0003545708929N}
 \qquad(N\ge14).
$$

`short_tilt_bound` raises the prefactor comparison to power 71 and lower bounds $\exp(100k)$ by its degree-eight Taylor polynomial at zero. All summands are nonnegative.

### Computational invariants

The public arithmetic uses four signed limb products, with the two integer floors after the entire inner product is accumulated. Tiling by 256 rows leaves this sum intact. In the forward comparison each of four distinct images is held in turn and weights are rounded separately before accumulation by edge. The two equal kernels share the same image. All direction pools preserve the original enumeration and supports.

In the backward comparison the floating-point trial uses the full matrix dimensions. Within a source the first, second and subsequent edges are processed in their original order. Across different sources each pass writes distinct locations. For the exact products only the destination rows read by the group are needed. Repeated destinations use an inverse index. A nonnegative integer trial of maximum entry $H$ and a matrix with maximum absolute column sum $D$ satisfy $|\sum_k t_{ik}a_{kj}|\le HD$. If $HD\le S^2$, every omitted result after division by $S$ and flooring is in $[-S,S]$. Otherwise the program computes and checks all the original rows. The forced group reads only the two reset states.

These changes address runtime and peak allocation. The bounds follow from the checked integer witnesses. No bitwise reproducibility of floating-point trial generation is assumed across different processors or BLAS implementations.

## Reproduction and scope

Use Python 3.12 with NumPy 2.2.6 as in the site image. In a direct invocation the program defaults to one OpenBLAS thread when no thread count has been set. Assertions must be active. The file takes no arguments, uses no network, and reads no data. Different floating-point trial vectors may yield slightly different residuals. The asserted outer enclosures are fixed. The diagnostic JSON summarizes the Gaussian count witnesses. Checking the componentwise inequalities requires either regenerating the integer trial arrays or reading them from a separate archive. The main program regenerates them. Both probability constants admit independent checks without these count arrays. The two growth bounds, the fluctuation estimates and the analytic local limit have different verification requirements. The calculation uses both a mathematical proof and executable arithmetic. No Lean verification or human review is implied.

An independent AI review suggested a strict dual gap in the analytic note. This AI-assisted work used Codex and separate OpenResearch sessions for derivation, implementation and review. The companion [preprint on growing interaction ranges](https://doi.org/10.83249/14g9-5p56) concerns a different scaling question. None of its results is needed to run this certificate. Specific antecedents include [Durrett and Limic](https://doi.org/10.1214/aop/1068646364), [Hwang et al.](https://doi.org/10.1007/s10955-018-1979-z) and the public Gaussian certificate linked above. For existing high-precision work on the uniform constant see [PR 842](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/842) and [PR 1211](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1211).

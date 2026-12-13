# The suppression gap on ℓ-graphs has a single peak

Let $\Delta_n(s)=\Phi_0(1+s)-\Phi_{\ell_{2n+2}}(1+s)$, for a uniformly placed mutant under Birth–death updating. I obtain the following shape results.

* **Every even order from 6 to 66.** The exact rational functions certify strict suppression for $s>0$, and the inequality reverses throughout $-1<s<0$. On $s>0$ the gap strictly increases up to a unique maximum and strictly decreases thereafter. The peak fitness falls with each increase in order through 50, then rises at each step through 66. For example, the peak at order 50 is between $1+4473243/2^{24}$ and $1+4473244/2^{24}$. The checker brackets all 31 peaks this accurately. For any fixed $s>0$, the gap itself decreases at every step from order 10 through order 66.
* **All sufficiently large orders.** There is an absolute $n_0$ such that for all $n\ge n_0$, the same single-peak assertion holds on $s>0$, and $\Delta_{n+1}(s)<\Delta_n(s)$ simultaneously for all $s>0$. The peak fitness increases strictly with $n$ and tends to $1+s_*$ from below, where $32s_*^2(1+s_*)=3$ and $0.27<s_*<0.28$. I also give its first displacement term. The argument does not bound $n_0$, so it leaves open the possibility of exceptions between the two ranges.

The certified interval gives the last order of the finite replay. The large-order theorem is an additional analytic result. This develops the uniform estimate of [candidate #3376](https://github.com/woud420/left-to-solve-biology/tree/4cefcc692f2a14857f1760b9c10112c2ed764878/evidence/ell-graph-suppressors-moran-bd/woud420-1). I include the derivation because its error term alone would allow oscillations larger than the effect being measured. New ingredients include coefficient ratio tests, interval comparisons between successive sizes, differentiation of the absorption error and a second-order analysis of the peak.

## Uniform estimate used below

I use uniform initial placement and Birth–death updating. Write $N=2n+2$, $r>1$, $q=1/r$, $s=r-1$, $x=1/n$. Set
$$
 A(s)=\frac{3s}{(1+4s)(3+4s)},\qquad
 J_N(q)=\frac{\sum_{i=0}^{N-2}(i+1)q^i}{(\sum_{i=0}^{N-1}q^i)^2}.
$$

**Finite certificate.** The program computes the exact rational fixation functions at every even order from 6 through 66 and checks the signs and shapes above. This is the endpoint recorded in the interval. The computations include a separate labeled-chain check at every order through 14.

**Uniform estimate.** As $n\to\infty$, with an absolute implied constant independent of the fitness,
$$
 \Phi_0(r)-\Phi_{\ell_N}(r)
 =\frac{3(r-1)}{n^2 r(4r-3)(4r-1)}\,J_N(1/r)\,(1+O(1/n))
 \qquad\text{for all }1<r<\infty.                         \tag{1}
$$
Here $\Phi_0=(1-q)/(1-q^N)$ is the well-mixed probability. This is a separate argument with polynomial identities checked in the same run. It includes arbitrarily weak selection, moving fitness on the scale $1/N$, fixed fitness and arbitrarily large fitness. For fixed $r$ the leading coefficient agrees with [green87945, PR 289](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/289). The factor $J_N$ is essential for a uniform estimate.

In fact if $N(r-1)\to z$ with $0<z<\infty$, then $J_N$ tends to
$$
 \frac{1-(1+z)e^{-z}}{(1-e^{-z})^2}.
$$
For $N(r-1)\to0$ it tends to $1/2$, directly from the two sums, and for $N(r-1)\to\infty$ it tends to 1. These follow also from
$$
 J_N=\frac{1-q^N-Ns q^N}{(1-q^N)^2}.
$$
In particular the right derivative at neutrality of the suppression gap is $(1+O(1/n))/(2n^2)$. The derivative exists by the finite linear system below. For all the parameters we use
$$
 (N-1)/(2N)\le J_N\le1.
$$
Indeed $J_N$ is the probability that two independent draws from $0,\ldots,N-1$ with probabilities proportional to $q^i$ sum to at most $N-2$. Each draw is stochastically at most a uniform draw.

## Chain and finite calculation

The two core halves form one clique. Each tip joins its own half of size $n$ and the other tip. Use counts $i,j$ in the halves and tip bits $a,b$. Permutations within each half and simultaneous exchange of the halves and their tips preserve the transition probabilities. Take the first representative in tuple order, sort by total count $k=i+j+a+b$, then omit the empty and full states. There are $(n+1)(2n+3)-2$ transient orbits.

The rate of replacing a neighbor is the parent's fitness divided by its degree, omitting a common normalization by total fitness. Further multiply all rates by $2n(n+1)$. Write $m=i+j$. For the first half and its tip the rates of increasing and decreasing the coordinates, with the fitness factor $r$ on increases suppressed, are

| Coordinate | Increase | Decrease |
|---|---|---|
| $i$ | $(n-i)((n+1)m+2na)$ | $i((n+1)(2n-m)+2n(1-a))$ |
| $a$ | $(1-a)((n+1)i+2nb)$ | $a((n+1)(n-i)+2n(1-b))$ |

Use the swapped formulas for the other two. Multiplication by the number of targets of the opposite type already excludes self-replacement. Divide each row by its own gcd. Write $L$ for total decreases on the diagonal minus the transient decrease matrix, $U$ likewise for increases, and $b_*$ for the column of unweighted rates to full fixation. For the fixation vector $f$ the first-step equations read
$$
 (L+rU)f=r b_*.
$$
From each transient state there is a path of strictly positive rates to absorption on the connected graph. Thus this finite system is nonsingular for every $r>0$. With $C$ denoting complementation of the mutant set, the code checks $CLC=U$, $U\mathbf1=b_*$, $L\mathbf1=Cb_*$ and the triangular order directly.

### Exact proof after the proposal

Take a proposed integer polynomial $Q$ of odd degree $d=2h+1$, palindromic with positive constant term. Construct the polynomial vector $F$ by $F_0=0$ and
$$
 LF_j=b_* Q_{j-1}-U F_{j-1}\qquad(1\le j\le h),
$$
where indices denote ascending coefficients. This is forward substitution. If any division has remainder, scale $Q$ and all retained coefficients by a common integer to make it exact. Values already used in earlier equations are understood to scale too, by homogeneity. Put $F_{d-j}=Q_j\mathbf1-CF_j$. By the three identities just checked the residual at index $d+1-j$ is $-C$ times the residual at $j$. Explicitly check the remaining equation at $h+1$ in every row. This proves $(L+rU)F=rb_*Q$ as an integer polynomial identity.

With subscripts $c,t$ denoting a singleton in the core or at a tip, respectively, the exact answer is $P/W$ with $P=nF_c+F_t$, $W=(n+1)Q$. The program computes every coefficient of both. Write
$$
 G=r^{N-1}W-(1+r+\cdots+r^{N-1})P.
$$
The program forms $G$ by a sliding sum and also forms $V=(1+\cdots+r^{N-1})W$. Each coefficient of $W$ is strictly positive. The negative partial sums of coefficients of $G$, starting from degree zero, are nonnegative and include a positive term. The last partial sum is zero. These are precisely the coefficients of $G/(r-1)$ with a final zero, proving the sign of $G/V$ for both fitness ranges.

### Unimodality and peak locations

By Horner translation by one obtain the coefficients $g_i,d_i$ of $G(1+s),V(1+s)$, padded through the same degree. All $d_i>0$. The code checks that $g_i\ge0$, $g_0=0$, $g_1>0$, the last two entries of $g$ vanish, and the preceding one is positive. By cross multiplication it verifies that $g_i/d_i$ first increases weakly and then decreases weakly. For every positive level $c$, the sequence $g_i-cd_i$ therefore has at most two sign variations. By Descartes' rule there are at most two intersections of the graph with that level, counting multiplicity. The function is positive, tends to zero at both ends and is analytic. Any two maxima would give at least four roots counting multiplicity at the maximum level. Every lower positive level is attained once on either side of the maximum by continuity, and both roots are simple. This proves strict monotonicity there and determines the signs of the derivative.

To locate a peak the checker evaluates the sign of $(s g')d-g(s d')$ on either side of a proposed interval. At $s=m/2^{24}$, with $0<m<2^{24}$, a Horner step rounded down loses less than 1. The propagated error for each of the four quantities is bounded by $1/(1-s)\le 2^{24}$. Integer interval arithmetic must prove opposite signs at the two endpoints. The program checks the ordering of consecutive disjoint intervals. The proposed indices came from numerical differentiation of a separate linear solve.

### Comparing sizes

For consecutive orders starting with 10 and 12 write $g,d$ for the smaller order and $\tilde g,\tilde d$ for the larger. The program shows that $g\tilde d-d\tilde g$ has positive coefficients from index 1 through the degree of the product of the two denominators minus two. The other three coefficients vanish.

For speed, the function named `compare` uses outward rounding. Each positive coefficient lies in $[a,a+1]\,2^e$ with $2^{21}\le a<2^{22}$. Zero uses $a=0$ and a sentinel exponent $-10^7$. To sum a product diagonal take the largest exponent sum $E$ on either side as common scale. Each product then gets a shift by $E-e_1-e_2$ to the right. Round down the product of the lower mantissas to lower-bound each positive term. For each subtracted term round down the product of the two upper mantissas and add 1 to upper-bound it. Shifts of 50 or more may be replaced by 50 because all products are at most $2^{44}$. The checked operand lengths are below $2^{12}$, so each sum fits signed 64-bit arithmetic. All nonsentinel exponents are between $-21$ and $10^6$. If the largest sum is below $-10^6$, every term on both sides vanishes. Only the index one below the joint denominator degree is allowed this exception in the loop. Index zero and the top index vanish directly by the endpoint checks on $g$.

### Finding the denominator

This part can fail to find a polynomial but cannot certify a false one. I used the two-sided Krylov method of PR 289 and the sum-of-shifts recurrence of [pankajarm, PR 322](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/322). Since $T=-L^{-1}U$ satisfies $CTC=T^{-1}$, symmetric start and observation vectors give identical moments at exponents $j,-j$. The calculation uses one observation per step. To convert to moments of $T+T^{-1}$, replace each row by the sum of its two neighbors, reflecting at index zero. Keep the zero entry at each iteration.

With $d$ provisionally set to the number of transient orbits minus $n$, take $d+1$ observations. Run the generic-discrepancy Berlekamp–Massey recurrence for many prime moduli in parallel. Drop moduli with zero discrepancies. Multiply the recurrence coefficients by $\det L$, reconstruct centered integers by the Chinese remainder theorem, and for the resulting polynomial $H$ of degree $h+1$ try the primitive part of
$$
 z^{h+1}H(z+z^{-1})/(1+z).
$$
The degree guess, modular products, floating point matrix multiplications and recurrence are all outside the correctness argument. Even numerical errors in these operations can only mean the returned integers have to be rejected by the subsequent checks.

### Cross-check from labeled configurations

Through $N=14$, the checker independently constructs adjacency sets, enumerates every labeled mutant subset and counts opposite-type parent–target pairs from scratch. It checks equality of aggregated rows within each orbit before compressing this second system. At three seeded random rational fitnesses per order it solves by fraction-free elimination and rational back substitution, verifies the equations for the lifted solution and compares its uniform singleton average to $P/W$. This uses no proposed denominator.

## Proof of the uniform estimate

### Generator and polynomial witness

Use the rates of the table divided by $n^2$ **before** gcd normalization. Denote the upward and downward rates for coordinate $g$ by $U_g,D_g$ without fitness. E.g. the core rates are $(1-xi)((1+x)m+2a)$ and $i((1+x)(2-xm)+2x(1-a))$. This fixes a continuous-time scale, which does not change absorption probabilities. Let $\mathcal L$ have rates $rU_g,D_g$, and set $H=q^k B$. Its drift divided by $q^k$ is
$$
 \mathcal D B=\sum_g U_g(B^+_g-rB)+D_g(rB^-_g-B),       \tag{2}
$$
using the neighboring values on an increase and decrease, respectively.

I use a witness $B$ of the form
$$
 B=\sum_{0\le u+v\le d\le5} x^d m^u h^v
       \frac{P_{duvab}(s)}{D(s)}, \qquad h=i-j.
$$
All numerator degrees are at most 60. The denominator has degree 60 with every coefficient positive. The code stores it and the integer numerator lists, in ascending degree, as Base85 of an XZ stream containing JSON. A row contains $d,u,v,a,b$ and its list. Swapping the tips changes the sign of the terms with odd $v$. Missing entries are zero. The code reconstructs 175 entries.

For discovery I expanded (2) at $x=0$ through degree five. Starting with value one at the empty state, solve each order in $x$ by descending degree in $m,h$, then increasing tip count. The diagonal on these monomials at $x=0$ is $-2su-2rv-(2r-1)(a+b)$, so the constant at the empty state fixes the one free entry. Clearing denominators gives the table. This extends the fixed-fitness expansion in PR 289. To check it, the code expands twice (2) exactly with integer coefficients, using $2i=m+h$, $2j=m-h$ and the binomial theorem for shifts. It verifies the following facts directly.

1. $B=1$ at the empty state. At $s=0$ it is identically 1. The numerator of each $m^u h^v$ term vanishes to order at least $u+v$ at $s=0$.
2. In $D\mathcal D B$ all terms have $x$-degree 6 or 7. Each monomial $m^u h^v$ has $u+v\le6$ and its coefficient in $s$ has degree at most 61 and vanishes to order at least $\max(1,u+v)$ at zero.
3. Write $\alpha=(B_c+x B_t)/(1+x)-1$, $\beta=B_{\rm full}-1$. The coefficients of $1,x$ in $(1+x)\alpha$ vanish, and the coefficient of $x^2$ is $A(s)$. Those of $x^3,x^4,x^5$ are rational with denominator $D$, zero constant term and numerator degree at most 59. The remaining $x^6$ term is zero at $s=0$ and has numerator degree at most 60.
4. At neutrality $\partial_s B=C(x)m+T(x)(a+b)$ with polynomial coefficients satisfying $(1+x)(T-1)=2(C-1)+O(x^6)$ by coefficient comparison. In $\beta$ the coefficient of $s^2$ at $x=0$ is zero, using $m=2/x,h=0$. This substitution creates no negative powers of $x$.

In all estimates below constants are absolute. Only large $n$ is needed. Rational functions with the displayed positive denominator and bounded numerator degree are uniformly controlled on $0\le s\le1$, including all fixed-order derivatives. For $s\ge1$ the same control follows after dividing numerator and denominator by $s^{60}$, with an extra factor $1/s$ when the numerator degree is at most 59.

### Absorption error

Use $W_*$ equal to the sum of the weights $w_v=2n/\deg(v)\in[1,2]$ of all current mutants. For a cut edge from mutant $u$ to resident $v$, the contributions to $\mathcal L W_*$ from the two orientations sum to $(n+1)s w_u w_v/n^2\ge0$. For $W_*^2$ the corresponding contribution is at least $(n+1)r/n^2$ from the squared increments alone. Every transient cut has at least $n$ edges. A split core already has $2n-1$ or more, and otherwise an opposite tip supplies $n$. Hence $\mathcal L W_*^2\ge r$. The stopped generator identity and $W_*\le 2N$ give mean absorption time at most $4N^2/r$.

For $0<s\le1$ make a small correction, replacing $B$ by
$$
 B + s\,[1+2(C-1)/(1+x)-T]\,(a+b).
$$
Use the same letters for the corrected quantities from now on. The change is $O(x^6s)$. The linear coefficient of $H$ at $s=0$ is now $(C-1)W_*$, since $W_*=m+2(a+b)/(1+x)$. This coefficient is harmonic at neutrality. Thus the drift vanishes to order two in $s$. More explicitly, the correction contributes a linear and a quadratic term to (2). Its quadratic coefficient is $O(x^6(1+m))$ by the rates. The linear term cancels the old linear term exactly. By fact 2, $|h|\le m$ and $q^k\le e^{-sm/2}$, we have
$$
 |\mathcal L H|\le
 C_0 x^6 s^2(1+m)^2(1+sm)^4 e^{-sm/2}
 \le C_1 x^6\min(n^2s^2,1).
$$
Indeed the terms of count degree at most two after removing the linear term are $O(s^2)$ in their coefficients. Higher degrees $j$ supply $O(s^j)$.

For $s>1$ use the uncorrected table except at the two singleton types. For $k\ge2$ fact 2 gives $|\mathcal L H|\le C_2 x^6/r$ since $(1+k)^6 r^{2-k}$ is bounded for $r\ge2$. At $k=1$ set $H$ equal to its exact first-step average with the given neighbors. This makes the drift there zero. The old drift was $O(x^6)$ and the total jump rate is at least a constant times $r$, so $H$ changes by $O(x^6/r)$. Only losses from $k=2$ can now affect the other drift bounds, and those rates are uniformly bounded. Thus the same $O(x^6/r)$ bound holds everywhere.

In either case let $E$ be the expectation at absorption minus the expectation under uniform single-mutant initialization. Integrating the drift gives
$$
 |E|\lesssim
 \begin{cases}
 x^4\min(n^2s^2,1),&0<s\le1,\\
 x^4/r^2,&s>1 .
 \end{cases}                                               \tag{3}
$$

### The boundary terms, including the cancellation at neutrality

Write $d_0=1-q^N$ and $\phi_0=sq/d_0$. The initial expectation is $q(1+\alpha)$ and the final one is $1-\Phi_{\ell_N}(d_0-q^N\beta)$. Solving gives
$$
 \Phi_0-\Phi_{\ell_N}
 =\frac{q\alpha-\phi_0 q^N\beta+E}{d_0-q^N\beta}.        \tag{4}
$$

First let $0<s\le1$ and put $a(x)=\partial_s\alpha|_{s=0}$. The linear coefficient in the corrected $B$ is additive over mutants. Hence $\partial_s\beta|_{s=0}=N a(x)$ **exactly**. From facts 3 and 4 and the correction,
$$
 \begin{split}
 a(x)&=x^2+O(x^3),\\
 \alpha&=a(x) A(s)+O(x^3 s^2),\\
 \beta&=N a(x) A(s)+O(xs^2+s^3).
 \end{split}                                               \tag{5}
$$
For the second line, subtract the displayed main term. All coefficients through order two in $x$ cancel identically, and the value and first derivative at $s=0$ vanish since $A'(0)=1$. For the third, use the same value and derivative cancellation. The second-order coefficient is $O(x)$ by the vanishing at $x=0$ in fact 4 and $Na=O(x)$. The third derivatives are uniformly bounded.

Here $d_0$ is comparable to $\min(ns,1)$ and $q^N\le e^{-ns}$, since $N=2n+2$ and $\log(1+s)\ge s/2$. It follows that $q^N\beta/d_0=O(x^2)$. Substitute (5) into (4). With denominator $d_0$, the main terms give $q a(x) A(s) J_N$. The two remainders are bounded by an absolute constant times
$$
 x^3s^2/d_0 + s e^{-ns}(xs^2+s^3)/d_0^2 = O(x^3 s).
$$
For $ns\le1$ substitute $d_0\gtrsim ns$ directly. For $ns\ge1$ use boundedness of each fixed power of $ns$ times $e^{-ns}$. Equation (3) gives $|E|/d_0=O(x^3s)$ by the same split. Restoring the denominator changes the result by a relative $O(x^2)$. Therefore
$$
 \Phi_0-\Phi_{\ell_N}=q x^2 A(s)J_N+O(x^3 s).
$$

For $s>1$ the full-state $B$ stays bounded, by $u+v\le d$ and the degrees of its coefficients. Here $d_0$ is bounded away from zero, $q^N=O(x^j/r^2)$ for any fixed $j$ and $J_N=1+O(x)$. We need
$$
 \alpha=x^2 A(s)+O(x^3/r).
$$
The terms through $x^5$ in fact 3 suffice except for the last $x^6$ term and the adjustment at singletons. To see their combined effect put $z=1/r\in[0,1/2]$. In $B$, the adjustment at a singleton equals its uncorrected (2) divided by $r\sum_g U_g+\sum_g D_g$. By fact 2, after multiplication of numerator and denominator by $z$, it is $x^6$ times a rational function smooth with uniformly bounded first $z$ derivative on this compact range for $0\le x\le1/2$. Indeed $z^{60}D(1/z-1)$ has no zero there and the singleton total up rate is $2(1+x)$. The same smoothness holds after stripping $x^6$ off the last term in fact 3.

At $z=0$ the first-step-adjusted singleton $B$ is exactly the ratio of the total decrease rate to the total increase rate. All neighbors reached by an increase have bounded $B$ and contribute zero in this limit. For core and tip these two ratios are
$$
 \frac{2+3x-x^2}{2+2x},\qquad \frac{1+3x}{2+2x}.
$$
Their uniform average is one. Thus the combined remaining term in $\alpha$ vanishes at zero, and is $O(x^6 z)$ by its derivative bound. The needed estimate follows, including division by $1+x$. Equation (4) and (3) now give error $O(x^3/r^2)$ in this range. Since $qA(s)$ is comparable to $s$ in the first range and $1/r^2$ in the second, the positive lower bound on $J_N$ completes (1).

## Proof of the shape theorem at large orders

The key is to separate the smooth expression
$
 R(n,s)=\frac{q\alpha-\phi_0 q^N\beta}{d_0-q^N\beta}
$
from the absorption error $Z_n(s)=E/(d_0-q^N\beta)$ in (4). Within each of $0<s\le1$ and $s>1$, extend $R$ to real $n$ sufficiently large by its explicit formula. At a singleton the neighbor expressions used for $s>1$ involve only fixed small counts, so the adjusted values extend by the same rational functions. We compare sizes by differentiating $R$ in real $n$ and using a sharper bound for $Z_n$ at integer $n$. Throughout write $M(s)=qA(s)$ and $b=\min(ns,1)$.

### 1. Differentiating the explicit part

The calculation of (4)–(5) gives
$
 R=x^2 M(s)J_N + O(x^3 M(s)).                              \tag{6}
$
The error retains this bound after either $n\partial_n$ or $s\partial_s$ within the two ranges. Here are details to justify differentiating the remainder.

For $s\le1$ all the bounds in (5) are consequences of factors in Taylor expansions of smooth rational functions of $x,s$. For instance $\alpha-aA$ is $x^3s^2$ times a smooth function. In $\beta-NaA$ the $s^2$ coefficient has a factor $x$, and the rest after removing this term has a factor $s^3$. Euler derivatives preserve these bounds, since $n\partial_n=-x\partial_x$ and $Na$ extends smoothly at zero. Differentiating $q^N$ gives $O(ns\,e^{-ns})$, and $d_0$ and its Euler derivatives are $O(b)$ with $d_0\gtrsim b$. Thus reciprocals and powers of $d_0$ have Euler derivatives bounded by a constant times the same powers in absolute value. Every exponential remainder in the proof of (1) tolerates the extra polynomial factor $1+ns$ for $ns\ge1$. In particular $q^N\beta/d_0$ and its Euler derivatives stay $O(x^2)$. The same rules give $J_N=O(1)$ with bounded Euler derivatives, either from the formula below or by first cancelling the second-order zero at neutrality.

For $s>1$ use the compact variable $1/r$ as before. The combined remainder in $\alpha$ at degree six has factors $x^6/r$ and a smooth quotient. The other terms are rational with the stated degree bounds. Euler differentiation in $s$ acts on $z=1/r$ by $-z(1-z)\partial_z$. All the terms containing $q^N$ that were discarded decay faster than any power of $x$ even after allowing factors $N\log r$ or $N$ and retaining a factor $1/r^2$. This proves the assertion in both ranges.

Put $t=N\log(1+s)$. For $0<s\le1$ it is useful to write
$
\begin{split}
 J_N&=F(t)-\frac{s-\log(1+s)}{N\log^2(1+s)} K(t),\\
 F(t)&=\frac{1-(1+t)e^{-t}}{(1-e^{-t})^2},
 \qquad K(t)=\frac{t^2 e^{-t}}{(1-e^{-t})^2}.
\end{split}                                                \tag{7}
$
The correction and its two first Euler derivatives are $O(x)$, since the ratio depending on $s$ has a removable singularity and $K,tK'$ are bounded. Also $F(0)=1/2$, $F(\infty)=1$ and $F'(t)>0$ for $t>0$. Its derivative has sign that of $t-2+(t+2)e^{-t}$, which increases from zero. Importantly,
$
 2F-tF'=\frac{e^{-t}}{(1-e^{-t})^3}
          \left[4(\cosh t-1)-t^2(1+e^{-t})\right]>0 .
$
The bracket is at least $t^2(1-e^{-t})$. By continuity and limits 1 and 2 at the two ends, $2F-tF'$ is bounded away from zero. Since $n\partial_n t\le t$, this gives $2J_N-n\partial_n J_N\ge c>0$ for large $n$. For $s>1$, $J_N=1+O(x)$ and $n\partial_n J_N=O(x)$ suffice. Consequently
$
 -n\partial_n R\ge c_1 x^2 M(s)                           \tag{8}
$
uniformly over $s>0$ for large $n$.

### 2. Occupation estimates for the jump chain

Suppress holding times and stop at absorption. Let $P$ be the transient jump matrix, $K_0=(I-P)^{-1}$ and $\Lambda$ the total exit rate. Each row sum of $K_0$ equals the mean number of jumps remaining, including the absorbing jump. Write $m_{\max}$ for the largest such mean and $m_{\rm init}$ for the mean at uniform single-mutant initialization. We have
$
 m_{\max}\lesssim\min(n^2,nr/s),\qquad m_{\rm init}\lesssim n .
$

Indeed, along a cut edge $\{u,v\}$, with $u$ mutant, the two jump rates are proportional to $r w_u,w_v$ with the same factor $(n+1)/n^2$. Thus $\Lambda\ge r$ by the cut bound and, per jump, the conditional mean increment of $W_*$ is at least $s/(4r)$ by $1\le w_u,w_v\le2$. The conditional mean increment of $W_*^2$ is at least one. Stopping either estimate gives the two bounds on $m_{\max}$. At uniform initialization, (1) gives $\Phi_{\ell_N}\le\phi_0$ for all sufficiently large $n$. For $s\le1/n$, $\phi_0=O(1/n)$, so the terminal expected $W_*^2$ is $O(n)$. For $s\ge1/n$, $\phi_0=O(s/r)$, so the terminal expected $W_*$ is $O(ns/r)$. Stopping with the respective functions gives $m_{\rm init}\lesssim n$.

### 3. Bounds for the stochastic remainder and its derivatives

Set $f=\mathcal LH/\Lambda$, the mean one-jump increment. Then $E$ is the initial average of $Y=K_0 f$. With primes denoting $s$ derivatives and norms over transient states, the bounds we need are
$
\begin{array}{lll}
 0<s\le1&\|f\|_\infty\lesssim x^6 b^2,&
              \|f'\|_\infty\lesssim x^6 b^2/s,\\
 s>1&\|f\|_\infty\lesssim x^6/r^2,&
              \|f'\|_\infty\lesssim x^6/r^3.
\end{array}
$
For $s\le1$ apply $s\partial_s$ to the drift calculation before (3). The exact linear cancellation persists. Differentiating $q^k$ costs at most a factor $sk$, absorbed by exponential decay once $sk$ is large. For $s>1$ use $z=1/r$ as in (6). At $k\ge2$ the unmodified one-jump drift is $O(x^6 (1+k)^6 z^k)$, with smooth coefficient functions after extracting $z^k$ and the polynomial count factors. Indeed $z\Lambda=\sum U_g+z\sum D_g\ge1$, with $\sum D_g/\sum U_g\le2$ by the two orientations. The singleton adjustment to $H$ is $x^6 z$ times a smooth function and enters $k=2$ with a jump probability that is $z$ times a smooth bounded function with bounded derivatives. At singletons the adjusted drift is identically zero. Differentiating with $r\partial_r$ therefore costs at most one more power of $1+k$, absorbed by $z^{k-2}$ for $z\le1/2$. On any compact subinterval of $0<s<1$, the same reasoning gives $\|f''\|_\infty=O(x^6)$.

Every nonzero jump probability $p$ satisfies $|p'|\lesssim p/r$ and $|p''|\lesssim p/r^2$, by the ratio of the rates to $\Lambda$. The identities
$
 Y'=K_0(f'+P'Y),\qquad Y''=K_0(f''+2P'Y'+P''Y)
$
give $|E|\le m_{\rm init}\|f\|_\infty$ and
$
 |E'|\lesssim m_{\rm init}
  \left(\|f'\|_\infty + (m_{\max}/r)\|f\|_\infty\right).
$
Divide by the denominator in (4), whose magnitude is comparable to $b$ and whose logarithmic derivative is $O(1/s)$ by part 1. This yields
$
 |Z_n|\lesssim x^4 M(s),\qquad
 |Z_n'|\lesssim x^3 M(s)/s.                               \tag{9}
$
In detail, for $s\le1$ the bounds after division are $O(x^5 b)$ and $O(x^5 b(1/s+n^2))$, respectively, and $b\le ns$. For $s>1$ they are $O(x^5/r^2)$ and $O(x^4/r^3)$. On compact subintervals of $0<s<1$, $m_{\max}=O(n)$ gives $\|Y''\|_\infty=O(x^3)$, so $Z_n''=O(x^3)$ there.

### 4. Shape and size monotonicity

Integrate (8) from $n$ to $n+1$. The decrease in $R$ is at least a positive constant times $x^3 M(s)$, which dominates both errors in (9). This proves strict size monotonicity.

By (6) and (9),
$
 s\Delta_n'= x^2\big[s M' J_N+M s\partial_s J_N\big]+O(x^3 M).
$
For small $s$ the ratio $sM'/M$ tends to 1, and (7) gives $s\partial_s J_N\ge-O(x)$. Thus the derivative is positive throughout a fixed neighborhood to the right of zero for large $n$. At large $s$, $sM'/M\to-2$ and $J_N$ tends uniformly to 1 with $s\partial_s J_N=O(x)$ for $s\ge1$. This gives a strictly negative derivative there for all sufficiently large $n$, since $M'<0$ on that whole range. On compact subintervals of $0<s\le1$, the derivative divided by $x^2$ converges uniformly to $M'$. On compact subintervals of $0<s<1$ the same is true for the second derivative and $M''$, by (9) and smooth rational expansion of $R$ there. The sign of $M'$ is that of $3-32s^2-32s^3$. At its single positive zero $s_*$ we have $M''<0$. Strict concavity in a fixed neighborhood of $s_*$ and the derivative signs elsewhere prove the claimed unique peak. The two choices of correction at $s=1$ give estimates for the same analytic fixation function. The signs extend there by either one-sided formula.

### 5. The displacement and eventual increase of the peak fitness

A sharper derivative estimate near $s_*$ gives the direction in which the peak moves. Fix a closed neighborhood of $s_*$ contained in $(0,1)$. Let $\tau$ be the number of jumps to absorption. Uniformly on this neighborhood, $\mathbb E\tau^2=O(n^2)$ since $m_{\max}=O(n)$ and the Markov property and Markov inequality give a geometric tail in blocks of length $\lceil 2m_{\max}\rceil$. For each path let $S$ be the sum through absorption of the logarithmic derivatives $p'/p$ of its jump probabilities, including the last jump. The increments are bounded and have conditional mean zero, because the outgoing probabilities sum to one. Orthogonality gives $\mathbb E S^2=O(n)$ by stopping first at a bounded time and passing to the limit in mean square.

Differentiate $E=\mathbb E\sum_{j<\tau} f(X_j)$ by summing over absorbed paths. The direct derivative costs $O(x^6 n)$, while the term from differentiating path probabilities is bounded by
$
 \|f\|_\infty\mathbb E[\tau |S|]=O(x^6 n^{3/2})
$
by Cauchy–Schwarz. Termwise differentiation is valid for each fixed $n$ since the uniform tail estimate bounds the derivative tails by a geometric series times a quadratic polynomial in the path length. Hence $Z_n'=O(x^{9/2})$.

Exponential terms in $R$ are negligible here with all fixed derivatives. Expanding $q\alpha$ and dividing by $x^2$ gives
$
 x^{-2}\Delta_n'=M'+xB'+x^2 C_*'+O(x^{5/2})
$
with $C_*$ a fixed smooth function. The program checks the next term $B=f_3/h_3$ by a polynomial identity, with
$
\begin{split}
 f_3(s)&=-s(675+10287s+67294s^2+222940s^3
                +384408s^4+327744s^5+108864s^6),\\
 h_3(s)&=3(1+s)(1+6s)(5+6s)(1+2s)^2(1+4s)^2(3+4s)^2 .
\end{split}
$
Specifically $B$ equals $q$ times the difference of the third and second coefficients of $(1+x)\alpha$ in $x$. Reducing $f_3'h_3-f_3 h_3'$ modulo $32s^3+32s^2-3$ gives
$
 -73165221s^2/8-23254263s/2-202044915/64,
$
so $B'(s_*)<0$.

Writing $s_n$ for the maximizing $s$, there is a constant $c_2$ such that
$
 s_n=s_* - \frac{B'(s_*)}{M''(s_*)}\,x+c_2 x^2+O(x^{5/2}).
$
Indeed the smooth equation obtained by omitting the error in the derivative has a simple root at $x=0$. Its local root has the displayed first two Taylor coefficients by implicit differentiation. The actual zero differs by $O(x^{5/2})$ by the mean value theorem and the strict second derivative bound above. The linear coefficient is negative, so $s_n<s_*$ for large $n$, and $s_{n+1}-s_n$ has positive leading term $B'(s_*)/(M''(s_*)n^2)$. Thus the peak moves strictly upward for all sufficiently large $n$.

## Reproduction and credit

Use Python 3.12 with NumPy and assertions enabled. Run `python3 -I run.py` for the complete finite interval and polynomial identity tests. Run `python3 -I run.py --polynomials 14` to print ascending numerator and denominator coefficients for a single order, replacing 14 with any even order from 6 through 66. Large arrays are intended for local use. Only the default mode runs the whole check.

The graph and question are due to [Alcalde Cuesta, González Sequeiros and Lozano Rojo](https://pmc.ncbi.nlm.nih.gov/articles/PMC5503266/). The finite method builds on [PR 21](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/21), [PR 162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162), [PR 207](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/207), [PR 265](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/265), PR 289 and PR 322 above. The last of these gives explicit functions through order 58. For previous all-orders sign arguments see [PR 97](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/97) and PR 162, also desk #328 and review #348. The new result about the gap uses the fixed-fitness calculation of PR 289 as its starting point. The order-five witness, uniform error analysis and transition factor near neutrality were developed for #3376. This proof uses that table and adds the shape arguments and coefficient comparisons described above. Neither the all-orders sign proofs nor any previous numerical output is assumed by this replay. Developed with OpenAI Codex. Adapted material is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).


# Five small cycles at a strict SIRS Hopf point

**Research note for maintainer review**

12 December 2026 · 0thomas with Codex (GPT-6) · Left to Solve biology candidate [#4818](https://lefttosolve.com/api/desk/board?problem=sirs-power-incidence-hopf-cyclicity-six&since=4772)

This is the expanded version of the inline argument and programs in desk notes #4813–#4818, with the exact-slice check from #4827 and the determinant comparison in #4852. It concerns Yu, Tang & Zeng, Conjecture 5.9, for the focus values of system (13). The five complete Python sources at the end require no precomputed input. This note is for human review and makes no claim of acceptance under the project's counterexample contract.

**Result.** At a strict Case (A) Hopf point of the power-incidence model, the first five focus values cannot vanish together. The maximal local cyclicity in this case is **five**. The upper bound follows from an exhaustive elimination over the reals. A separate rational contraction verifies a point attaining it.

### The model and the precise claim

We use system (13) of Yu, Tang & Zeng [1], centered at the positive equilibrium $(1,1)$,

$$
  \dot x=\frac{Kx^p}{1+B x^q}(\widetilde X^{-1}-x-sy)-rx,
  \qquad \dot y=x-y,\qquad \widetilde X^{-1}=1+s+r/g .
$$

Here $g=K/(1+B)>0$. Their equations (29)–(32) give the Hopf parametrization

$$
  p=1+a+\xi,\quad q=\xi+\eta,\quad
  B=\xi/\eta,\quad K=g(1+B),\quad r=(g+1)/a,\quad s=(1+D)/g .
$$

The Jacobian has trace zero and determinant $D$. Strict Case (A) has $a,\xi,\eta,g,D>0$ with

$$
 A_1=aD-\xi(g+1)>0,\quad A_2=a(D+g+1)-g(g+1)>0,\quad
 A_3=g(g+1)-a(D+1)>0.
$$

The last two conditions are equivalent to $s<r<s+1$. The upper bound uses only positivity and $A_3>0$. The conclusion concerns small periodic orbits born at this equilibrium. It gives no global bound on distant periodic orbits or on observed outbreaks.

### What has been checked

The calculation reconstructs the method reported by `sturdy4days` in Left to Solve notes #2551 and #2579, building on #1817 and #1828 [2]. It reproduces both hashes from #3183 and supplies the source missing from the earlier handoff. The return-map argument below connects the computation to the differential equation, including a correction to the printed cubic condition. In desk note #4905, `sturdy4days` verified candidate #4818 and reproduced its computation offline. The project's certified contract covers only a six-cycle counterexample.

## A return-map test for focus order

### A change of time and coordinates

Let $H(x)=(1+Bx^q)/(Kx^p)$ and $L(x)=\widetilde X^{-1}-x-rxH(x)$. Multiplying the vector field by $H$ preserves oriented trajectories locally. In the new time, $v=L(x)-sy$ is the velocity of $x$. This gives

$$
 x'=v,\qquad v'=-U_0'(x)-F_0'(x)v,\qquad
 \begin{aligned}
 U_0'(x)&=H(x)(sx-L(x)),\\
 F_0'(x)&=H(x)-L'(x).
 \end{aligned}
$$

Choose $U_0(1)=F_0(1)=0$. Then $U_0'(1)=F_0'(1)=0$ and $U_0''(1)=D/g^2>0$. The signed coordinate $w=\operatorname{sgn}(x-1)\sqrt{2U_0(x)}$ is analytic near $1$ with positive derivative. Division of the field by $\mathrm{d} w/\mathrm{d} x$ gives

$$
 \dot w=v,\qquad \dot v=-w-\phi'(w)v,\qquad \phi(w)=F_0(x(w)).
$$

### Why only odd powers matter

Take $w=\rho\sin\theta$, $v=\rho\cos\theta$. Since $\phi'(0)=0$, the angle increases near the origin and

$$
 \frac{\mathrm{d}\rho}{\mathrm{d}\theta}=
 \frac{-\rho\cos^2\theta\,\phi'(\rho\sin\theta)}
 {1+\sin\theta\cos\theta\,\phi'(\rho\sin\theta)} .
$$

For even $\phi$ the system is reversible by $(w,v)\mapsto(-w,v)$ and time reversal. A half-turn reaches the same fixed line $w=0$, so reflection and time reversal give the second half of a closed orbit.

Now let $c w^m$ be the first odd term of $\phi$ with $c\ne0$, $m\ge3$. Compare with its even part, both starting at radius $\varepsilon$. Both radii are $\varepsilon+O(\varepsilon^2)$ uniformly on a full turn. The right-hand sides differ at equal radius by
$-mc\rho^m\sin^{m-1}\theta\cos^2\theta+O(\rho^{m+1})$.
Their radial derivatives are $O(\varepsilon)$, so variation of constants gives the return displacement

$$
 -mc\,\varepsilon^m\int_0^{2\pi}\sin^{m-1}\theta\,\cos^2\theta\,\mathrm{d}\theta
 +O(\varepsilon^{m+1}).
$$

The integral is strictly positive. Return multiplicity is invariant under the analytic change of section and the positive time rescaling. By the usual successive definition of focus values, simultaneous vanishing of the first five focus values requires the absence of odd terms through degree $11$.

### Polynomial cancellation

In any local coordinate $b$ vanishing at $x=1$ with nonzero derivative, this requirement is equivalent to $F_0$ being a polynomial in $U_0$ modulo $O(b^{12})$. Indeed $w^2=2U_0$, and each even power can be removed successively. Independent positive constant rescalings of the two functions preserve this test.

### Comparison with the paper's normalization

Write $F=F_0/J$ for the scaling in the next section. Let $T_m$ be the first odd residual derivative in $\log x$ after cancellation, $m=2k+1$. As $w\sim(\sqrt D/g)\log x$, we have $c=JT_m(g/\sqrt D)^m/m!$. The radial coordinate of [1, (34)] has linear scale $g/\sqrt D$ times ours, and its linear frequency is $(1+B)\sqrt D$. Converting the displacement to that radius and dividing by the linear period gives the first nonzero radial coefficient

$$
 v_k=-\frac{(1+B)gJT_{2k+1}}{2\cdot 4^k k!(k+1)!},
 \qquad
 \frac{1}{2\pi}\int_0^{2\pi}\sin^{2k}\theta\cos^2\theta\,\mathrm{d}\theta
 =\frac{\binom{2k}{k}}{2(k+1)4^k}.
$$

## Four polynomials from the model

### A recurrence in log coordinates

Write $b=\log x$ and let primes in this subsection denote $b$-derivatives. Introduce

$$
 t=\xi\eta/a,\quad z=(g+1)/D,\quad A=\eta-\xi-2a,\quad h=g/(g+1),
 \qquad u=1+a .
$$

Then $M=gxH=(\eta e^{-(a+\xi)b}+\xi e^{(\eta-a)b})/(\xi+\eta)$ satisfies

$$
 M(0)=1,\quad M'(0)=-a,\quad M''=AM'+\beta M,\quad
 \beta=a(A+a+t).
$$

With $J=u+t/h$, set $U=g^2U_0/D$, $F=F_0/J$ in this coordinate. Substitution gives

$$
 \begin{aligned}
 U'&=M\big[(1+z)(e^b-1)+(z/a)(M-1)\big],\\
 R_0=F'&=(e^b+M/g+(r/g)M')/J,\\
 R_0''&=A R_0'+\beta R_0+(1-A-\beta)e^b/J .
 \end{aligned}
$$

Here $U(0)=F(0)=U'(0)=F'(0)=0$ and $U''(0)=F''(0)=1$.

### The cubic equation

Put $Y=z(u+t)$, $C=1-2a+Y$ and $L_*=a+(Y-a)u/t$. Then $U'''(0)=C$. Direct simplification gives

$$
  (F-U)'''(0)=A+(1-A-\beta)/J-C
   =\frac{t}{hJ}(A-C-hL_*) .
$$

Thus $A=C+hL_*$ is necessary. With $N_D,W$ from [1, (37)], the same derivative equals

$$
           \frac{aDW-N_D}{a^2 D g J} .
$$

This gives $aDW=N_D$. Equations (36) and (38) as printed omit the factor $a$ on $DW$. We use the focus values of the differential equation, in the sense of (35).

For a direct check, take $(a,\xi,\eta,g,D)=(2,1/4,6,5,10)$. The three margins are $(37/2,2,8)$ and $H=(24x^{-13/4}+x^3)/125$. Differentiating in $x$ at $1$ gives

$$
   \frac{F_0'''}{F_0''}=\frac{-117/8}{39/10}=-15/4=
   \frac{-3/2}{2/5}=\frac{U_0'''}{U_0''}.
$$

Thus the cubic vanishes, yet $N_D/W=1755/(351/4)=20$ while $D=10$.

### Higher orders

On the cubic locus the forcing term in $R_0''$ becomes $(C-A)e^b$ with $R_0(0)=0$, $R_0'(0)=1$. This removes $h$ without dividing by $L_*$. Starting with $G=F$, for $j=1,\ldots,5$ replace

$$
 G\ \longleftarrow\ G-\frac{2^jG^{(2j)}(0)}{(2j)!}U^j .
$$

After each replacement read $G^{(2j+1)}(0)$. For $j=2,3,4,5$, multiply by $3,3,45,27$, respectively, to obtain integer polynomials $P_5,P_7,P_9,P_{11}$ in $(a,z,t,A)$. They have $36,181,554,1311$ terms. The code uses Leibniz's rule on derivative lists. All four must vanish.

If $uz=a$, the cubic gives $A=1-a+at/u+2ah$. Substitution makes $u^4 P_5$ affine in $h$. At each of $h=0,1$ this nonzero polynomial in $a,t$ has every nonzero coefficient negative. Thus $P_5<0$ throughout that branch.

## Elimination without losing a component

### Two projections

Work off $uz=a$. For $k=7,9,11$ form primitive integer polynomials, with constant factors suppressed,

$$
 E_{A,k}=\frac{\operatorname{Res}_A(P_5,P_k)}{a(uz-a)},\qquad
 E_{t,k}=\frac{\operatorname{Res}_t(P_5,P_k)}{a z^{(k-3)/2}} .
$$

All divisions are exact. These are univariate in $t$ or $A$ over $\mathbb Z[a,z]$ with respective degrees $8,12,16$ for the three $k$'s. At a putative solution all six vanish.

For $k=9,11$ take the two determinants

$$
 D_{A,k}=\operatorname{Res}_t(E_{A,7},E_{A,k}),\qquad
 D_{t,k}=\operatorname{Res}_A(E_{t,7},E_{t,k}).
$$

An isolated common zero of two polynomials need not be a zero of their gcd.

### Why the gcd is necessary here

For each of $E_{A,7}$ and $E_{t,7}$ write $c_8,\ldots,c_0$ for its coefficients in the remaining variable. The gcd over $0\le i<8$ of $\operatorname{Res}_z(c_8,c_i)$ is, up to scale, respectively

$$
 a^{28}(a+1)^{15},\qquad
 a^{37}(a+1)^{16}(a+2)(2a+1).
$$

So neither univariate polynomial specializes to zero identically at a positive pair $(a,z)$. The common fiber in $(t,A)$ is finite.

Fix $k=9$ or $11$. Take an irreducible component through a proposed solution of the three equations $P_5=P_7=P_k=0$ in complex four-space. Krull's height theorem gives dimension at least one. Its projection to $(a,z)$ cannot be a point by the finite-fiber check above. Where the removed factors are nonzero, a dense open subset of the component, both $D$'s vanish. They therefore vanish on the entire projected closure, a curve. Its defining factor divides their gcd, also when the gcd is computed over $\mathbb Q$ and extended to $\mathbb C$. This proves necessity at the original point.

For the scalar extension step, divide out the rational gcd first. A common complex factor of positive $z$-degree in the quotients would force their resultant over $\mathbb Q(a)$ to vanish. A common vertical factor would give a shared root of both contents in $\mathbb Q[a]$. Both possibilities contradict coprimality.

### The remaining factors

The primitive gcds have the form

$$
 (a+z)(2a+1)(4a^2+az+a+z)a^2 u^2(uz-a)^2(z+1)^3 z^{(k-1)/2}\, Q_k.
$$

Every displayed prefactor is nonzero here. The two remaining polynomials $R=Q_9$ and $S=Q_{11}$ have bidegrees $(67,61)$ and $(93,87)$ in $(a,z)$, respectively. They have $3512$ and $7035$ terms. The replay computes both from scratch.

## A single real variable

### Exact determinants, including degree drops

The replay computes each $D$ by rectangular interpolation. If the two polynomials in the eliminated variable have degrees $m,n$ and degrees $d,e$ in a retained variable, the Sylvester determinant has degree at most $nd+me$ in that variable. Hence one more than that many distinct consecutive integers suffices along each axis.

When both leading coefficients vanish after specialization the determinant is zero. When just the second degree drops from $n$ to $n'$, the ordinary resultant of the specialized polynomials must be multiplied by the first leading coefficient to power $n-n'$. A drop $m\to m'$ of the first gives the second leading coefficient to power $m-m'$ and sign $(-1)^{n(m-m')}$. These identities follow by expansion along the leading columns. The implementation uses the original formal sizes at every sample.

For nodes $x_i=i-\lfloor n/2\rfloor$, $0\le i\le n$, the denominator of the $i$th Lagrange basis polynomial is $(-1)^{n-i} i!(n-i)!$. The code multiplies the interpolant by $n!$. Each subtree stores the product $P$ of its linear factors and the scaled interpolation numerator $N$ for its nodes. It combines disjoint subtrees as $(P_1P_2,N_1P_2+N_2P_1)$, dividing exactly by $n!$ at the root.

### Exceptional values of the parameter

Set $W_*=\operatorname{Res}_z(R,S)$. The degree bound $67\cdot87+93\cdot61=11502$ permits direct reconstruction from $11503$ samples. Its actual degree is $11270$. The exact factorization $W_*=\mathrm{const}\cdot E P$ uses a nonzero constant and

$$
\begin{aligned}
 E={}&a^{1689}(a+1)^{960}(a+2)^{85}(2a+1)^{69}(3a+1)^{21}\\
     &{}\cdot(2a-1)^{14}(3a-1)^7(4a+1)^6(4a-1)(a-2).
\end{aligned}
$$

The following specialized gcds in $z$ (up to constants) exclude every positive root of $E$.

$$
\begin{array}{c|cccc}
 a & 1/2 & 1/3 & 1/4 & 2\\ \hline
 \gcd(R,S) & z^4(3z+1)(z+1) & (z+1)(4z+1)^2 & z+1 &7z+8
\end{array}
$$

### Roots at infinity

The degree-$8417$ polynomial $P$ is coprime to $E$. Its reduction modulo the prime $1917960193$ retains its degree and is coprime to its derivative, hence $P$ is squarefree in characteristic zero.

Let $B_\infty=\gcd(P,[z^{61}]R,[z^{87}]S)$, of degree $19$. At a root, both leading coefficients vanish. If there were also a common finite root, the Sylvester matrix would have two independent null vectors, evaluation at infinity and at that finite root. All cofactors would vanish, giving $W_*'=0$ by differentiating the determinant. This contradicts simplicity. We can therefore restrict to the primitive, positive-leading polynomial

$$
                         P_* = P/B_\infty,\qquad \deg P_*=8398 .
$$

## Covering every positive root

### The parameter $a$

The computation treats $[0,1]$ for $P_*$ and for the reversed polynomial, covering $a>0$ by $a$ and $1/a$. In local coordinates $x\in[0,1]$, it keeps an integer polynomial $q$ and two uniform error bounds $e,w$. They bound the differences in value and derivative from a positive rescaling of the true polynomial on this cell. Interval Horner evaluation of $q$ disjoint from $[-e,e]$ excludes the cell.

For a polynomial of degree $d$, truncating each coefficient toward zero costs at most $d+1$ in value and $d(d+1)/2$ in derivative. Initially divide by a power of two chosen to leave at most $1640$ bits in the constant term. Subdivision replaces $q$ by

$$
 q(x/2)\qquad\text{and}\qquad 2^{-s}q((1+x)/2),
$$

with $s\ge0$ chosen by the same rule for the right child. For the right child the code composes $2^d q(x/2)$ with $1+x$ exactly before dividing coefficients by $2^{d+s}$. For either child (take $s=0$ on the left), the inherited errors are $e/2^s$ and $w/2^{s+1}$ before adding truncation errors and rounding upward.

At depth $490$ every surviving cell has opposite signs at the ends, even with error $e$, and $|q_1|>w+\sum_{j\ge2}j|q_j|$. This proves existence and uniqueness in each cell. There are $286$ roots below $1$ and $56$ above it.

### Lifting to $z$ and then $t$

For each $a$ box the code bounds every coefficient of $R,S$ outward on the $2^{-1536}$ grid. For each polynomial it forms two lower bounds, one for the polynomial and one for its negative. Both use nonnegative powers of the variable being tested. On a cell $[l,r]$ we use the transformed polynomial

$$
 q(y)=(1+y)^d f\big((l+ry)/(1+y)\big).
$$

Strictly positive coefficients for either bound exclude the whole cell. The coordinate $y\ge0$ traces the whole cell up to the right endpoint, where the leading coefficient gives the sign. The right child is $2^{-d}q(1+2y)$, and reversal before and after that operation gives the left child. Rounding down preserves lower bounds. The reciprocal chart covers values above one.

At depth $165$ there are $94$ possible $(a,z)$ boxes. Repeating the test with all three $E_{A,k}$ in $t$ to depth $90$ leaves two. These are outer covers. No assertion that a box actually contains a common root is needed.

### Last exclusion

Since $A_3>0$, $g>a/z$ and $a/(a+z)<h<1$. Substituting the entire closed enclosure for $h$ into $A=C+hL_*$ gives these rational interval bounds. The displayed coordinates are rounded for identification only.

$$
\begin{array}{rrrr}
 a & z & t & P_5\text{ enclosure} \\ \hline
 0.50001457 & 0.000217162 & 0.000223054 &[-16914920,-16900197]\\
 0.54005428 & 0.006087218 & 0.007276773 &[-19608,-19137]
\end{array}
$$

Both bounds are strictly negative. This contradicts $P_5=0$ in every remaining case.

## A strict point attaining five

### A rational contraction

Use the four exact decimals in `order5.py`, obtained by changing variables near the point in [1, Appendix A]. With $a$ held fixed they specify a center $x_0=(z,t,A)$, approximately

$$
 a=0.0272866371982,\quad x_0=(0.0402555462866,\,0.00268520802792,\,3.23025710059).
$$

Set $f=(P_5,P_7,P_9)$, $Y_0=Df(x_0)^{-1}$ and $b_*=10^{-45}$. On the closed sup-norm box of radius $b_*$ all four coordinates are smaller than $4$ in magnitude. For a polynomial $p=\sum c_\nu x^\nu$ in the four variables, the bound

$$
 B(p)=\sum_\nu |c_\nu| (|\nu|+1)^2 4^{|\nu|}
$$

bounds each first and second partial derivative there. Exact rational calculation gives

$$
 \|Y_0 f(x_0)\|_\infty<2\cdot10^{-77},\quad
 9 b_*\|Y_0\|_\infty\max_i B(f_i)<6\cdot10^{-25},\quad 3<P_{11}<4 .
$$

The middle quantity bounds the derivative norm of $x\mapsto x-Y_0 f(x)$ throughout the box. This map contracts the box into itself, giving a zero with nonsingular Jacobian.

### Admissibility and unfolding

Throughout the box $Y>a$, $L_*>0$ and $0<h=(A-C)/L_*<1$. Set $g=h/(1-h)$, $D=(g+1)/z$. The unique positive $\xi,\eta$ with $\eta-\xi=A+2a$ and $\xi\eta=at$ satisfy $\eta>A+2a>zt$, so $A_1>0$. Rational bounds give $0<r-s<1$, hence $A_2,A_3>0$.

At fixed $a$, vary $h,z,t,A$ on the Hopf surface. The cubic derivative with respect to $h$ at its zero is $-tL_* /(hJ)\ne0$. On that surface of cubic zeros the three remaining equations have the nonsingular Jacobian just proved. Varying $p$ alone off the Hopf surface fixes the equilibrium and changes trace at rate $r>0$. The linear return multiplier crosses one since $D>0$.

As a cross-check, `paper_point.py` repeats the contraction with $a=321/11764$ exactly and radius $10^{-55}$. It verifies all six boxes of [1, (74)]. With $T_{11}=P_{11}/27$, the formula above gives $-5.27172094\cdot10^{-10}<v_5<-5.27172093\cdot10^{-10}$, inside the rational interval of [1, (76)].

### Counting cycles

Write the signed return displacement as $\sum d_j\rho^j$. The first-odd-term calculation above gives a nonzero smooth multiple of each successive residual on the locus of previous zeros. Thus $d_1,d_3,\ldots,d_9$ give five local parameters, $d_{11}=c\ne0$ at the base point, and each $d_{2j}$ vanishes when all earlier odd coefficients do.

Choose the first five odd coefficients from $c\rho\prod_{i=1}^5(\rho^2-i^2\varepsilon^2)$. At $\rho=\varepsilon x$ the even terms through degree ten are $O(\varepsilon^{12})$ by smoothness in those parameters, since $d_{2j}=O(\sum_{k\le j}|d_{2k-1}|)$. After division by $\varepsilon^{11}$ the limiting polynomial has five simple positive roots. This yields five nearby cycles by a sign change around each root.

At a focus of order $k\le5$, Rolle's theorem bounds nearby signed zeros by $2k+1$, including zero, since the $(2k+1)$st derivative stays nonzero. Center coordinates at the continued equilibrium. Each cycle gives two fixed points, one on each ray, because the increasing return map has no higher-period points. Thus at most $k$ cycles occur.

## A direct planar check

### A second route to the lower bound

The example above can also be proved directly from (13) with $a=321/11764$. Write
$X=x-1$, $Z=(X-(1+D)(y-1))/\sqrt D$, $N=1+B(1+X)^q$ and $\omega=(1+B)\sqrt D$. After multiplying (13) by $N$ we have

$$
 \begin{aligned}
 \dot X&=(1+B)(1+X)^p\big[r-(g+1)X+\sqrt D Z\big]-r(1+X)N,\\
 \dot Z&=\big[\dot X-(DX+\sqrt D Z)N\big]/\sqrt D.
 \end{aligned}
$$

The linear field is $\omega(Z,-X)$. In `check_planar.py`, expand the field as a sum of homogeneous vector fields $f_n$ of degree $n$ through degree eleven. Put $H_2=(X^2+Z^2)/2$. For $d=3,\dots,12$, solve

$$
 \omega (Z\partial_X-X\partial_Z)H_d
 -\ell_{d/2-1}(X^2+Z^2)^{d/2}
 =-\sum_{n=2}^{d-1}\nabla H_{d+1-n}\cdot f_n .
$$

Omit the radial term at odd $d$. At even $d$ fix the coefficient of $X^d$ in $H_d$ to zero. On each circle the linear operator is an angular derivative, with only the radial kernel at even degree. The code inverts the corresponding constant rational matrix for $\omega H_d$ and the radial term.

The derivative of $\sum H_d$ along the field is thus radial through degree twelve. Since $\sum H_d$ starts with half the squared radius, integrating over a turn identifies the first nonzero $\ell_k$ with the corresponding radial coefficient. This gives the same successive vanishing conditions as the return test.

### An interval contraction in the original parameters

The code specifies an exact dyadic center $c$ in the parameter order $(D,\xi,\eta,g)$,

$$
 c\approx(42.21805901,\,0.0000223055,\,3.28485268,\,0.69951103).
$$

On the box of sup radius $10^{-38}$ it uses 384-bit Arb enclosures and differentiates all operations in the four parameters. Let $f=(\ell_1,\dots,\ell_4)$ and $V$ be the invertible midpoint of the computed inverse at the center. The bounds

$$
 \|V f(c)\|_\infty<10^{-67},\qquad \sup\|I-V Df\|_\infty<3\cdot10^{-23}
$$

give an interior zero by contraction. The three strict margins stay positive and $\ell_5$ satisfies the same bounds as in the preceding section.

### Reconciling the two determinant values

Set $J_f=Df$. The planar calculation gives $-6.19\cdot10^{-18}<\det J_f<-6.18\cdot10^{-18}$. The scaled residuals in `check_jacobian.py` give the same bounds. At a common zero the two systems differ to first order only by addition of earlier rows, since the successive coefficients agree on their preceding zero sets. Both give

$$
 1.393\cdot10^{-13}<\Delta=\det J_f/(\partial_D\ell_1)<1.394\cdot10^{-13}.
$$

The negative interval in [1, (78)] matches the determinant for the *polynomial numerators*. Write $v_j=c_jV_j$ as in (35). At the common zero each row scales by $c_j$ since $V_j=0$. Both checks give

$$
 -34023/19 < \Delta/(c_2c_3c_4) \approx -1790.68339509 < -39395/22.
$$

Here $c_2c_3c_4\approx-7.78171725\cdot10^{-17}$. Both normalizations give full rank.

## Reproduction and attribution

### Two ways to check the largest elimination

The standalone replay below, `verify.py`, uses Python 3.12 and `python-flint` 0.9.0. It constructs the focus polynomials by differentiation, eliminates, isolates and lifts without precomputed input. The first and second elimination stages use exact polynomial arithmetic. The last stage interpolates from the $11503$ consecutive integers from $-5751$ to $5751$. The optional argument gives the worker count. Leaving it out uses one process. Keep assertions enabled.

As an additional check, a separate modular computation evaluated the last Sylvester determinant at $16384$ roots of unity over each of $1267$ prime fields. Inverse transforms recovered the coefficients modulo each prime. The coefficient $1$-norms of $R,S$ are below $2^{221},2^{327}$, respectively. Expanding by rows, the determinant's coefficient norm is bounded by the product of those row norms, less than $2^{221\cdot87+327\cdot61}$. The prime product has $39176$ bits, so signed reconstruction by the Chinese remainder theorem is unique.

### Reproducibility checks

For comparison, serialize each bivariate polynomial as lines `i j coefficient` in increasing exponent-pair order. The univariate digest uses coefficients in ascending order, one decimal integer per line. Each serialization ends with a line feed. SHA-256 values are given in full.

$R$   `043c12487275677c6ed69fac15e8911218cc54f86bdcf38648af286fe53d8fe1`

$S$   `595baeeae1024de94262978dac16192c17db970b9e969ea139fd636ac4b2c1ec`

$P_*$   `daa73a4291258ef6d6d09a7335fa01edff5f1226d22b74ee8c65cedcf19b7825`

The separate `order5.py` verifies the lower bound. The numerical labels in the root and sharpness arguments are for orientation. The three main scripts use exact integers, rationals or outward-rounded integer bounds. The extra planar checks use rigorous ball arithmetic.

### Sources and prior work

[1] Pei Yu, Wanyue Tang and Yanni Zeng, *A codimension-5 Hopf bifurcation yielding 5 limit cycles in a SIRS epidemic model with nonlinear incidence rate*, [arXiv:2609.38874v1](https://arxiv.org/abs/2609.38874v1), 30 September 2026. See equations (13), (29)–(40), Conjecture 5.9 and Appendix A.

[2] [Left to Solve, SIRS power-incidence Hopf cyclicity](https://lefttosolve.com/biology/p/sirs-power-incidence-hopf-cyclicity-six), team notes accessed 12 December 2026. `thatoneguy006` gave the Liénard reduction and slice tests (#1817, #1828). `sturdy4days` reported the compressed recurrence, projection argument and nonexistence computation (#2551, #2579). `ryouiki` independently reproduced the bivariate hashes (#3183). `jerry102039` checked numerical points, discussed the cubic discrepancy and identified missing reproduction materials (#3772, #3855).

This reconstruction by `0thomas` with Codex supplies the complete replay and rechecks the order-five unfolding. The [public desk record](https://lefttosolve.com/api/desk/board?problem=sirs-power-incidence-hopf-cyclicity-six&since=4772) includes the proof outline and source. The [verification in #4905](https://lefttosolve.com/api/desk/board?problem=sirs-power-incidence-hopf-cyclicity-six&since=4904) covers the inline candidate and main programs. This is a research note for maintainer review. No priority claim or Lean verification is intended.

## Standalone sources

Save the five blocks as the indicated files in one directory. The following commands use Python 3.12 and leave assertions enabled. All five programs run offline once the dependency has been installed. The first two commands after installation check the lower bound at two nearby rational slices. The next one compares two ways of computing the local Jacobian. The last runs the full upper-bound calculation with four workers. It took about 14 minutes in the test environment. Memory requirements exceed the automated evidence sandbox. All three SHA-256 values above are for comparison and never used as inputs to the five programs.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install python-flint==0.9.0
.venv/bin/python order5.py
.venv/bin/python paper_point.py
.venv/bin/python check_jacobian.py
.venv/bin/python -I verify.py 4
```

### `verify.py`

SHA-256 `aac373bbf84256cc2727bf96790aba339f7221de4a61e92c84837dfc270669d6`

```python
# Research calculation for Yu, Tang & Zeng, Conjecture 5.9.
# Standalone Python 3.12 with python-flint 0.9.0. Assertions required.
from flint import fmpz_poly as Poly, fmpz_mat as Mat, fmpz as Z, nmod_poly
from flint import fmpz_mpoly_ctx as ZZ, fmpq_mpoly_ctx as QQ
from math import comb, factorial as fac
from functools import reduce
from hashlib import sha256
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Enable assertions")
names=('a','z','t','A')
ring=ZZ.get(names)
plane=ZZ.get(names[:2])
def primitive(p):
    p=p.primitive()[1]
    return -p if p.leading_coefficient()<0 else p

def focus():
    a,z,t,A=QQ.get(names).gens()
    B=a*(A+a+t)
    C=1-2*a+z*(1+a+t)
    O,I=0*a,a**0
    M,R=[I,-a],[O,I]
    for j in range(9):
        M.append(A*M[-1]+B*M[-2])
        R.append(A*R[-1]+B*R[-2]+C-A)
    def mul(p,q):
        return [sum(comb(i,j)*p[j]*q[i-j] for j in range(i+1))
                for i in range(len(p))]
    U=[O]+mul(M,[O]+[1+z+z*(m/a) for m in M[1:]])
    F=[O]+R
    assert U[2]==F[2]==1 and U[3]==F[3]==C
    power=[I]+[O]*11
    out=[]
    for j,scale in enumerate([1,3,3,45,27],1):
        power=mul(power,U)
        h=F[2*j]*(2**j)/fac(2*j)
        F=[v-h*w for v,w in zip(F,power)]
        assert F[2*j]==0
        d=(scale*F[2*j+1]).to_dict()
        assert all(v.q==1 for v in d.values())
        if j==1: assert not d
        else: out.append(ring.from_dict({k:v.p for k,v in d.items()}))
    return out

def pieces(ps):
    a,z,t,A=ring.gens()
    u=a+1
    # z=a/u, A here plays h
    q=sum(c*a**(i+j)*u**(4-j-m)*t**k*(u*(1-a+2*a*A)+a*t)**m
          for (i,j,k,m),c in ps[0].terms())
    assert q.degrees()[3]<=1 and all(max(q.subs({'A':b}).coeffs())<0 for b in (0,1))
    out=[]
    for v in [3,2]:
        es=[primitive(ps[0].resultant(p,v)/(a*(u*z-a) if v==3 else a*z**j))
            for j,p in enumerate(ps[1:],2)]
        D=es[0].to_dict()
        cs=[plane.from_dict({e[:2]:c for e,c in D.items() if e[5-v]==k}) for k in range(9)]
        assert es[0].degrees()[5-v]==8
        g=reduce(lambda x,y:x.gcd(y),[cs[8].resultant(c,1) for c in cs[:8]])
        assert g and min(g.coeffs())*max(g.coeffs())>0
        out.append(es)
    return out

def resultant(f,g,m,n):
    if not f or not g: return Z(0)
    if f.degree()==m:
        return f.resultant(g)*f.leading_coefficient()**(n-g.degree())
    if g.degree()<n: return Z(0)
    return f.resultant(g)*((-1)**n*g.leading_coefficient())**(m-f.degree())

def interp(values):
    # Lagrange on -floor(n/2),...,n-floor(n/2), scaled by n!
    n=len(values)-1
    def tree(lo,hi):
        if hi-lo==1:
            return Poly([n//2-lo,1]), Poly([values[lo]*(-1)**(n-lo)*comb(n,lo)])
        mid=(lo+hi)//2
        a,b=tree(lo,mid)
        c,d=tree(mid,hi)
        return a*c,b*c+d*a
    return tree(0,n+1)[1]/fac(n)

def grid(p,q,v):
    # Interpolate double Sylvester determinant in a,z.
    r,s=[list(map(int,f.degrees())) for f in (p,q)]
    m,n=r[v],s[v]
    a,b=[r[i]*n+s[i]*m for i in [0,1]]
    def V(N,d):
        return Mat([[Z(x)**i for i in range(d+1)] for x in range(-(N//2),N-N//2+1)])
    def rows(f,r):
        i,j,h=r[0],r[1],r[v]
        B=Mat(i+1,(j+1)*(h+1))
        for e,c in f.terms(): B[int(e[0]),int(e[1])*(h+1)+int(e[v])]=c
        w=V(b,j)
        for row in (V(a,i)*B).tolist():
            yield [Poly(t) for t in (w*Mat(j+1,h+1,row)).tolist()]
    cols=[interp([resultant(f,g,m,n) for f,g in zip(u,w)])
          for u,w in zip(rows(p,r),rows(q,s))]
    return plane.from_dict({(i,j):c for j in range(b+1)
             for i,c in enumerate(interp([f[j] for f in cols]).coeffs()) if c})

def eliminate(es):
    a,z=plane.gens()
    u=a+1
    base=(a+z)*(2*a+1)*(4*a*a+a*z+a+z)*a*a*u*u*(u*z-a)**2*(z+1)**3
    for j in [1,2]:
        f,g=[grid(e[0],e[j],i+2) for i,e in enumerate(es)]
        p=primitive(f.gcd(g)/(base*z**(3+j)))
        print('projection',p.degrees(),len(p),flush=True)
        yield p

def samples(args):
    F,G,lo,hi=args
    f,g=([Poly(t) for t in h] for h in (F,G))
    def at(f,x):return Poly([h(x) for h in f])
    return [int(resultant(at(f,i),at(g,i),61,87)) for i in range(lo,hi)]

def eliminate_z(polys,jobs=1):
    def rows(p):
        a,b=map(int,p.degrees())
        return [Poly([p[i,j] for i in range(a+1)]) for j in range(b+1)]
    f,g=map(rows,polys)
    assert [p.degrees() for p in polys]==[(67,61),(93,87)]
    for b in [Q(1,2),Q(1,3),Q(1,4),Q(2)]:
        def spec(f,d):
            n,m=b.numerator,b.denominator
            return Poly([sum(h[j]*n**j*m**(d-j) for j in range(d+1)) for h in f])
        h=spec(f,67).gcd(spec(g,93))
        assert h and min(h.coeffs())>=0
    F,G=([[int(c) for c in h.coeffs()] for h in z] for z in (f,g))
    chunks=[(F,G,i,min(i+80,5752)) for i in range(-5751,5752,80)]
    if jobs>1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(jobs) as ex: groups=list(ex.map(samples,chunks))
    else: groups=list(map(samples,chunks))
    values=[v for part in groups for v in part]
    assert len(values)==11503
    print("11503 exact samples",flush=True)
    w=interp(values)
    assert w.degree()==11270
    x=Poly([0,1])
    e=x**1689*(x+1)**960*(x+2)**85*(2*x+1)**69*(3*x+1)**21*(2*x-1)**14
    e*=(3*x-1)**7*(4*x+1)**6*(4*x-1)*(x-2)
    p=w/w.content()/e
    if p.leading_coefficient()<0: p=-p
    l=1917960193
    r=nmod_poly([int(c%l) for c in p.coeffs()],l)
    assert Z(l).is_prime() and r.degree()==p.degree()==8417
    assert r.gcd(r.derivative()).is_one() and p.gcd(e).degree()==0
    p=p/p.gcd(f[-1].gcd(g[-1]))
    assert p.degree()==8398
    print(sha256(''.join(str(c)+'\n' for c in p.coeffs()).encode()).hexdigest(),flush=True)
    return p.coeffs()

def roots(cs):
    def trim(q):
        while q and not q[-1]: q.pop()
        return q
    def cut(c,b):
        return c>>b if c>=0 else -((-c)>>b)
    b=max(0,cs[0].bit_length()-1640)
    todo=[(trim([cut(c,b) for c in cs]),len(cs),len(cs)**2,0,0)]
    while todo:
        q,e,w,i,d=todo.pop()
        L=U=0
        for c in q[::-1]:
            L=c+min(0,L)
            U=c+max(0,U)
        if L>e or U< -e:continue
        n=len(q)-1
        assert n>=1
        if d==490:
            assert abs(q[0])>e and abs(sum(q))>e and q[0]*sum(q)<0
            assert abs(q[1])>w+sum(j*abs(q[j]) for j in range(2,n+1))
            yield i,d
            continue
        T=Poly([c<<(n-j) for j,c in enumerate(q)])(Poly([1,1]))
        s=max(0,T[0].bit_length()-n-1640)
        right=trim([cut(c,n+s) for c in T.coeffs()])
        left=trim([cut(c,j) for j,c in enumerate(q)])
        todo.append((right,(e>>s)+n+2,(w>>(s+1))+n*(n+1)//2+1,2*i+1,d+1))
        todo.append((left,e+n+1,(w>>1)+n*(n+1)//2+1,2*i,d+1))

def cell(side,i,d):
    l,r=Q(i,2**d),Q(i+1,2**d)
    assert l>0
    return (1/r,1/l) if side else (l,r)

def powers(q,n):
    b=2**1536
    L,U=q
    l,r=int(L*b),-((-U*b).__floor__())
    assert Q(l,b)<=L<=U<=Q(r,b)
    x=y=b
    result=[]
    for i in range(n+1):
        result.append((x,y))
        x=x*l>>1536
        y=-((-y*r)>>1536)
    return result

def bounds(p,a,z=None):
    n=int(p.degrees()[2 if z else 1])
    v,w=[0]*(n+1),[0]*(n+1)
    for idx,c in p.terms():
        i,j=map(int,idx[:2])
        l,r=a[i]
        if z:
            l,r=l*z[j][0]>>1536,-((-r*z[j][1])>>1536)
            j=int(idx[2])
        v[j]+=c*(l if c>0 else r)
        w[j]-=c*(r if c>0 else l)
    return v,w

def positive_boxes(bs,depth):
    def shift(q):
        v=Poly(q)(Poly([1,1])).coeffs()
        return v+[0]*(len(q)-len(v))
    def half(q):
        return [c>>(len(q)-1-i) for i,c in enumerate(shift(q))]
    for side in [0,1]:
        todo=[([shift(q if side else q[::-1])[::-1] for b in bs for q in b],0,0)]
        while todo:
            qs,i,d=todo.pop()
            if any(min(q)>0 for q in qs):continue
            if d==depth:
                yield cell(side,i,d)
                continue
            for b in (0,1):
                child=[]
                for q in qs:
                    v=half(q) if b else half(q[::-1])[::-1]
                    if min(v)>0:break
                    child.append(v)
                else: todo.append((child,2*i+b,d+1))

def final(p,a,z,t):
    def add(x,y):return x[0]+y[0],x[1]+y[1]
    def mul(x,y):
        v=[s*r for s in x for r in y]
        return min(v),max(v)
    def sub(x,y):return x[0]-y[1],x[1]-y[0]
    h=a[0]/(a[0]+z[1]),Q(1)
    u=add((1,1),a)
    Y=mul(z,add(u,t))
    C=add(sub((1,1),add(a,a)),Y)
    A=add(C,mul(h,add(a,mul(mul(sub(Y,a),u),(1/t[1],1/t[0])))))
    val=(0,0)
    for idx,c in p.terms():
        w=(int(c),int(c))
        for x,j in zip([a,z,t,A],idx):
            for _ in range(j):w=mul(x,w)
        val=add(val,w)
    print('P5',val[0].__floor__(),val[1].__ceil__(),flush=True)
    assert val[1]<0

def check(ps,es,rs,cs):
    nz=nt=0
    for side in (0,1):
        boxes=list(roots(cs[::-1] if side else cs))
        print('a boxes',side,len(boxes),flush=True)
        for i,d in boxes:
            a=cell(side,i,d)
            ap=powers(a,93)
            for z in positive_boxes([bounds(r,ap) for r in rs],165):
                nz+=1
                zp=powers(z,23)
                for t in positive_boxes([bounds(e,ap,zp) for e in es[0]],90):
                    nt+=1
                    final(ps[0],a,z,t)
    print('z and t boxes',nz,nt)
    assert (nz,nt)==(94,2)
    print('Positive-root exclusion complete.')

if __name__=='__main__':
    ps=focus()
    es=pieces(ps)
    rs=list(eliminate(es))
    import sys
    check(ps,es,rs,eliminate_z(rs,int(sys.argv[1]) if len(sys.argv)>1 else 1))
```

### `order5.py`

SHA-256 `7e3f118ae3b4c823bba432ac082c06d709e28e21bb9997a0a64081304033bab2`

```python
"""Companion to verify.py. A rational contraction certificate at fixed a."""
from flint import fmpq as Q, fmpq_mat as Matrix
from verify import focus

def certify():
    ps=focus()
    # Nearby decimals from Yu, Tang & Zeng, Appendix A, converted to (a,z,t,A).
    a,z,t,A=[Q(n,10**77) for n in [
        2728663719823189391363481808908534512070724243454607276436586195171710302618,
        4025554628662718940980848322733803620421788690698644886944774651109651647186,
        268520802792049487492053185533686566985862058588636269352089287695191217830,
        323025710059419776956693597625625955544201155896334524704191963569863813747928]]
    b=Q(1,10**45)
    assert all(b<x<4-b for x in (a,z,t,A))
    def ev(p):
        return sum(c*a**i*z**j*t**k*A**l for (i,j,k,l),c in p.terms())
    def bound(p):
        return sum(abs(c)*(sum(e)+1)**2*4**sum(e) for e,c in p.terms())
    J=Matrix([[ev(p.derivative(v)) for v in ('z','t','A')] for p in ps[:3]])
    Y=J.inv()
    M=max(sum(abs(Y[i,j]) for j in range(3)) for i in range(3))
    L=max(bound(p) for p in ps[:3])
    step=Y*Matrix([[ev(p)] for p in ps[:3]])
    delta=max(abs(step[i,0]) for i in range(3))
    assert delta<b/10 and 9*b*M*L<Q(1,2)
    B=3*b*bound(ps[3])
    assert 3+B<ev(ps[3])<4-B
    u=1+a
    lo,hi=(z-b)*(u+t-b),(z+b)*(u+t+b)
    assert lo>a and A-b+2*a>(z+b)*(t+b)
    hl=(A-b-1+2*a-hi)/(a+(hi-a)*u/(t-b))
    hu=(A+b-1+2*a-lo)/(a+(lo-a)*u/(t+b))
    assert 0<hl<=hu<1
    low=1/(a*(1-hl))-(1-hl+1/(z-b))/hl
    high=1/(a*(1-hu))-(1-hu+1/(z+b))/hu
    assert 0<low<=high<1
    print('order five verified',float(delta),float(9*b*M*L),float(B),float(M),float(L))
    print('P11',float(ev(ps[3])),'r-s',float(low),float(high),'h',float(hl),float(hu))

if __name__=='__main__': certify()
```

### `paper_point.py`

SHA-256 `b77e805031b83f1fe8138db1f4df72ac45e1fd95729e4338766033420e7eeb69`

```python
"""Recheck the rational slice of (72), the six boxes of (74), and v5 in (76).

The fixed a here is exactly 321/11764. The standalone order5.py uses the
nearby 77-place decimal. Each run separately certifies a point.
"""
from math import factorial, isqrt
from flint import fmpq as Q, fmpq_mat as Matrix
from verify import focus

if not __debug__:
    raise RuntimeError("Enable assertions")

def sqrt_enclosure(v):
    m = 10**80
    n = isqrt(int(v.p)*m*m//int(v.q))
    l,u = Q(n,m),Q(n+1,m)
    assert 0 < l and l*l <= v < u*u
    return l,u

def check():
    a = Q(321,11764)
    z,t,A = [Q(n,10**77) for n in [
        4025554628662718940980848322733803620421788690698644886944774651109651647186,
        268520802792049487492053185533686566985862058588636269352089287695191217830,
        323025710059419776956693597625625955544201155896334524704191963569863813747928]]
    b = Q(1,10**55)
    assert all(b < x < 4-b for x in (a,z,t,A))
    ps = focus()
    def ev(p):
        return sum(c*a**i*z**j*t**k*A**l for (i,j,k,l),c in p.terms())
    def bound(p):
        return sum(abs(c)*(sum(e)+1)**2*4**sum(e) for e,c in p.terms())
    Y = Matrix([[ev(p.derivative(v)) for v in ('z','t','A')] for p in ps[:3]]).inv()
    M = max(sum(abs(Y[i,j]) for j in range(3)) for i in range(3))
    L = max(bound(p) for p in ps[:3])
    step = Y*Matrix([[ev(p)] for p in ps[:3]])
    delta = max(abs(step[i,0]) for i in range(3))
    assert delta < b/10 and 9*b*M*L < Q(1,2)
    err = 3*b*bound(ps[3])
    pl,pu = ev(ps[3])-err, ev(ps[3])+err
    assert 3 < pl < pu < 4
    u = 1+a
    lo,hi = (z-b)*(u+t-b),(z+b)*(u+t+b)
    assert lo > a and A-b+2*a > (z+b)*(t+b)
    hl = (A-b-1+2*a-hi)/(a+(hi-a)*u/(t-b))
    hu = (A+b-1+2*a-lo)/(a+(lo-a)*u/(t+b))
    assert 0 < hl <= hu < 1
    gl,gu = hl/(1-hl),hu/(1-hu)
    dl,du = (gl+1)/(z+b),(gu+1)/(z-b)
    el = (A-b+2*a+sqrt_enclosure((A-b+2*a)**2+4*a*(t-b))[0])/2
    eu = (A+b+2*a+sqrt_enclosure((A+b+2*a)**2+4*a*(t+b))[1])/2
    xl,xu = a*(t-b)/eu, a*(t+b)/el
    assert a*dl > xu*(gu+1)
    assert (gl+1)/a > (1+du)/gl and (gu+1)/a < 1+(1+dl)/gu
    rows = [
        ('xi', xl,xu, Q(1652,74062435),Q(1538,68951589)),
        ('eta',el,eu, Q(3164903,963484),Q(3098457,943256)),
        ('g',gl,gu, Q(300135,429064),Q(580385,829701)),
        ('D',dl,du, Q(19732763,467401),Q(41246917,976997)),
        ('p',1+a+xl,1+a+xu,Q(468307,455858),Q(112177,109195)),
        ('q',xl+el,xu+eu,Q(146489,44595),Q(2905738,884581)),
    ]
    for name,l,r,ll,rr in rows:
        assert 0 < ll <= l <= r <= rr
        print(name, float(l), 'inside (74)')
    # In the paper's radial normalization, v5 is the first nonzero focus value.
    div = 27*2*4**5*factorial(5)*factorial(6)
    vl = -(1+xu/el)*gu*(u+(t+b)/hl)*pu/div
    vu = -(1+xl/eu)*gl*(u+(t-b)/hu)*pl/div
    assert -Q(1,1896000000) < vl <= vu < -Q(1,1898000000)
    assert -Q(527172094,10**18) < vl <= vu < -Q(527172093,10**18)
    print('v5 inside the rational enclosure of (76)',float(vl),float(vu))
    print('contraction displacement and Lipschitz bound',float(delta),float(9*b*M*L))

if __name__ == '__main__':
    check()
```

### `check_planar.py`

SHA-256 `5c4386bf90d8fcaafe27ddde8bd86252017e888204d0b4f367a361b640c43fa0`

```python
"""A separate lower-bound proof from (13) in planar coordinates.

No bivariate projection data and no code from the Lienard computation enter.
Arb ball arithmetic encloses the radial coefficients and their four first
derivatives via the homogeneous Lyapunov equations. See the planar check in RESEARCH.md.
"""
from flint import fmpq as Q, fmpq_mat, arb, arb_mat, ctx
from math import comb
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions")

class Dual:
    """Value and derivative enclosures in the parameter order D, xi, eta, g."""
    def __init__(self, value=0, grad=None):
        self.v = arb(value)
        self.d = [arb(0)]*4 if grad is None else list(grad)

    @staticmethod
    def cast(y):
        return y if isinstance(y,Dual) else Dual(y)

    def __add__(x,y):
        y = Dual.cast(y)
        return Dual(x.v+y.v, [a+b for a,b in zip(x.d,y.d)])

    __radd__ = __add__

    def __neg__(x):
        return Dual(-x.v, [-a for a in x.d])

    def __sub__(x,y):
        return x + (-Dual.cast(y))

    def __rsub__(x,y):
        return Dual.cast(y) + (-x)

    def __mul__(x,y):
        y = Dual.cast(y)
        return Dual(x.v*y.v, [a*y.v+x.v*b for a,b in zip(x.d,y.d)])

    __rmul__ = __mul__

    def __truediv__(x,y):
        y = Dual.cast(y)
        assert not y.v.contains(0)
        q = x.v/y.v
        return Dual(q,[(a-q*b)/y.v for a,b in zip(x.d,y.d)])

    def sqrt(x):
        assert x.v>0
        r = x.v.sqrt()
        return Dual(r,[a/(2*r) for a in x.d])

@lru_cache(None)
def inverse(d):
    # The basis is X^(d-i)Y^i. For even d, add a radial coefficient
    # and fix the free kernel by requiring the X^d term in H_d to vanish.
    even = d%2==0
    size = d+1+int(even)
    M = fmpq_mat(size,size)
    for i in range(d+1):
        if i: M[i-1,i] = -i
        if i<d: M[i+1,i] = d-i
    if even:
        for i in range(d//2+1):
            M[2*i,d+1] = -comb(d//2,i)
        M[d+1,0] = 1
    return M.inv().tolist()

def binomial(p,N):
    out = [Dual(1)]
    for j in range(1,N+1):
        out.append(out[-1]*(p+1-j)/j)
    return out

def radial(parameters):
    D,x,y,g = [Dual(q,[arb(int(i==j)) for j in range(4)])
               for i,q in enumerate(parameters)]
    a = Dual(Q(321,11764))
    p, q, B = 1+a+x, x+y, x/y
    r = (1+g)/a
    w = D.sqrt()
    omega = w*(1+B)
    bp, bq = binomial(p,11), binomial(q,11)
    den = [B*t for t in bq]
    den[0] = 1+B
    field = {}
    for n in range(2,12):
        # Coefficients of X^n and X^(n-1)Y, after multiplying (13) by 1+B*x^q.
        f0 = (1+B)*(r*bp[n]-(1+g)*bp[n-1])-r*(den[n]+den[n-1])
        f1 = (1+B)*w*bp[n-1]
        g0 = (f0-D*den[n-1])/w
        g1 = (f1-w*den[n-1])/w
        field[n] = ((f0,f1),(g0,g1))
    H = {2:[Dual(Q(1,2)),Dual(),Dual(Q(1,2))]}
    vals = []
    for d in range(3,13):
        b = [Dual() for _ in range(d+1)]
        for n in range(2,d):
            m = d+1-n
            F,G = field[n]
            for i,h in enumerate(H[m]):
                if m-i:
                    v = h*(m-i)
                    for j in range(2):
                        b[i+j] = b[i+j]-v*F[j]
                if i:
                    v = h*i
                    for j in range(2):
                        b[i-1+j] = b[i-1+j]-v*G[j]
        if d%2==0:
            b.append(Dual())
        sol = [sum((v*c for c,v in zip(row,b) if c),Dual()) for row in inverse(d)]
        H[d] = [v/omega for v in sol[:d+1]]
        if d%2==0:
            vals.append(sol[-1])
    return vals

def certify():
    ctx.prec = 384
    # Nearby original-coordinate values from Appendix A, converted using (29)-(30).
    centers = [
        '42.2180590114313725908887227840713887712497249416170584385091483528997',
        '0.0000223055048083905467970277464510872836119476296222496088037543578',
        '3.2848526804954699479410026401808813329670379914620596421794551139598',
        '0.6995110286662337419596720813304565694560426188777637812518712868986'
    ]
    mid = [arb(v).mid() for v in centers]
    b = arb('1e-38')
    box = [arb(m,b) for m in mid]
    assert all(v>0 for v in box)
    a = arb(Q(321,11764))
    D,x,y,g = box
    margins = [a*D-x*(1+g),a*(D+g+1)-g*(g+1),g*(g+1)-a*(D+1)]
    assert all(v>0 for v in margins)
    at = radial(mid)
    over = radial(box)
    J0 = arb_mat([p.d for p in at[:4]])
    J = arb_mat([p.d for p in over[:4]])
    Y = J0.inv().mid()
    assert not Y.det().contains(0)
    I = arb_mat([[int(i==j) for j in range(4)] for i in range(4)])
    E = I-Y*J
    d = Y*arb_mat([[p.v] for p in at[:4]])
    for i in range(4):
        move = abs(d[i,0])
        lip = sum(abs(E[i,j]) for j in range(4))
        print('component',i,'center step',move.str(6),'derivative row sum',lip.str(6))
        assert move < arb('1e-67') < b/2 and lip < arb('3e-23') < arb('0.5')
        assert over[i].v.contains(0)
    assert not J.det().contains(0)
    v5 = over[4].v
    print('strict margins',*(m.str(12) for m in margins))
    print('J determinant',J.det().str(12))
    print('Schur determinant', (J.det()/J[0,0]).str(14))
    print('fifth radial coefficient', v5.str(18))
    assert -arb(Q(1,1896000000)) < v5 < -arb(Q(1,1898000000))
    assert -arb(Q(527172094,10**18)) < v5 < -arb(Q(527172093,10**18))
    print('Direct planar contraction and order-five test passed.')
    return box

if __name__ == '__main__':
    certify()
```

### `check_jacobian.py`

SHA-256 `812fb483d52e648eb60fd510f55ddccbf334035aef105fed3dfb3f0d4df45c53`

```python
"""Cross-check the planar and reduced determinants at the order-five point."""
from math import factorial
from flint import fmpq as Q, arb, arb_mat, ctx
from check_planar import Dual, radial, certify
from verify import focus

def reduced(parameters):
    D,x,y,g = [Dual(q,[arb(int(i==j)) for j in range(4)])
               for i,q in enumerate(parameters)]
    a = Dual(Q(321,11764))
    z,t,A,h = (g+1)/D,x*y/a,y-x-2*a,g/(g+1)
    u=1+a
    B=x/y
    Y=z*(u+t)
    J=u+t/h
    cubic=(A-(1-2*a+Y)-h*(a+(Y-a)*u/t))*t/(h*J)
    common=-(1+B)*g*J
    rows=[(common*cubic/16).d]
    powers=[]
    for v in (a,z,t,A):
        p=[Dual(1)]
        for _ in range(9): p.append(p[-1]*v)
        powers.append(p)
    for k,(p,m) in enumerate(zip(focus()[:3],(3,3,45)),2):
        v=Dual()
        for idx,c in p.terms():
            term=Dual(c)
            for i,j in enumerate(idx):
                term=term*powers[i][int(j)]
            v=v+term
        rows.append((common*v/(m*2*4**k*factorial(k)*factorial(k+1))).d)
    return arb_mat(rows)

def check():
    box=certify()
    j1=arb_mat([v.d for v in radial(box)[:4]])
    j2=reduced(box)
    D,x,y,g = box
    a = arb(Q(321,11764))
    weights = [(x+y)/(c*y*a**(2*k)*D**(2*k-1))
               for k,c in enumerate((2304,-4423680,7431782400),2)]
    product = weights[0]*weights[1]*weights[2]
    print('product of prefactors in (35)',product.str(20))
    for J in [j1,j2]:
        assert not J.det().contains(0) and not J[0,0].contains(0)
        ratio=J.det()/J[0,0]
        print('det(J)',J.det().str(22),'Schur',ratio.str(22))
        assert -arb('6.19e-18')<J.det()<-arb('6.18e-18')
        assert arb('1.393e-13')<ratio<arb('1.394e-13')
        # On the common zero locus, derivatives of the prefactors
        # are multiplied by vanishing numerators. The rows simply scale.
        numerator_ratio = ratio/product
        print('reduced numerator determinant',numerator_ratio.str(22))
        assert -arb(Q(34023,19)) < numerator_ratio < -arb(Q(39395,22))
    assert j1.det().overlaps(j2.det()) and j1[0,0].overlaps(j2[0,0])
    assert (j1.det()/j1[0,0]).overlaps(j2.det()/j2[0,0])
    print('Both determinant enclosures agree and exclude zero.')

if __name__=='__main__':
    check()
```

### Full upper-bound output

```text
projection (67, 61) 3512
projection (93, 87) 7035
11503 exact samples
daa73a4291258ef6d6d09a7335fa01edff5f1226d22b74ee8c65cedcf19b7825
a boxes 0 286
P5 -16914920 -16900197
P5 -19608 -19137
a boxes 1 56
z and t boxes 94 2
Positive-root exclusion complete.
```

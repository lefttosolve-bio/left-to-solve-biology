# SAIRS stability from an infection growth rate and a kinetic correction

Candidate `mrcoven94-2` for [Ottaviano, Sensi and Sottile, Conjecture 15](https://arxiv.org/abs/2109.05122). All eight rates are positive and constant. Write
$$
p=\beta_A,\quad q=\beta_I,\quad g=\gamma,\quad
a=\alpha+\delta_A+\mu,\quad b=\delta_I+\mu,\quad
h=b+\alpha q/p,\quad m=\mu+\nu+g.
$$

**Theorem.** On the unit simplex with $A+I>0$, the unique endemic equilibrium is globally asymptotically stable if
$$
R_0>1,\qquad a<h,\qquad 8g\le\min(a,b).
$$

This criterion is invariant under common changes of time units. It puts no further restriction on $\nu$, the two recovery rates, $q/p$ or the size of $R_0-1$. In particular one can let $\mu,\nu,g$ tend to zero independently whenever the displayed hypotheses persist. The proof uses a scalar tangent inequality at the instantaneous growth rate $I'/I$. The kinetic term has denominator $I'+\ell I$, which allows a uniform bound even when transmission is very strong.

The scalar claim is the exact eight-dimensional volume of 14 closed rational boxes strictly inside this region with $p>\delta_I$. **Every point in every box strictly fails all three sufficient tests of [mrcoven94-1, #442](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/442).** The new test complements #442. Its condition on $g$ does not encompass every case of that work. The general conjecture remains outside this result.

## Model and domain

Set $\lambda=pA+qI$. The equations are
$$
\begin{aligned}
S'&=\mu+gR-(\mu+\nu+\lambda)S, & A'&=\lambda S-aA,\\
I'&=\alpha A-bI, & R'&=\delta_A A+\delta_I I+\nu S-(\mu+g)R.
\end{aligned}
$$
Their sum is $\mu(1-S-A-I-R)$. The vector field has nonnegative inward components on zero faces, so the compact simplex is forward invariant and solutions exist for all forward time. By variation of constants $S>0$ for positive times thanks to $\mu>0$. An initially positive $I$ feeds $A$ via $qSI$, and an initially positive $A$ feeds $I$. Recovery and vaccination give $R>0$ too. We exclude the invariant face $A=I=0$.

Eliminate $R$ to get $S'=\mu+g-mS-\lambda S-g(A+I)$. Put
$$
S_0=(\mu+g)/m,\quad P=ph=pb+\alpha q,\quad k=b+\alpha,\quad
C=a+b+g,\quad D=ab+gk.
$$
Solving $I'=0$, $A'=0$ with $A>0$, then $S'=0$ gives
$$
S_*=\frac{ab}{P},\quad A_*=\frac{\mu+g-mS_*}{a+g(1+\alpha/b)},\quad
I_*=\frac{\alpha A_*}{b},\quad
R_*=\frac{\delta_A A_*+\delta_I I_*+\nu S_*}{\mu+g}.
$$
The last formula agrees with conservation since the other derivatives vanish. Every divisor is positive and $R_0=S_0/S_*>1$ gives strict positivity and uniqueness.

## No endemic Hopf bifurcation for any positive rates with $R_0>1$

Let $\Lambda=\lambda_*$, $\kappa=qS_*/b$, $t=pS_*=a-\alpha\kappa$ and
$\ell=b+\alpha\kappa=a+b-ab/h$. In coordinates $(S,A,I)$ the endemic Jacobian is
$$
\begin{pmatrix}
-m-\Lambda &-t-g &-\kappa b-g\\
\Lambda &-\alpha\kappa &\kappa b\\
0&\alpha&-b
\end{pmatrix}.
$$
Expanding its characteristic polynomial down the first column gives
$$
T(T+m)(T+\ell)+\Lambda(T^2+CT+D)=T^3+c_1T^2+c_2T+c_3.
$$
All three coefficients are positive. In addition
$$
c_1c_2-c_3=(m+\ell)m\ell+C\Lambda^2+
\Lambda\big[m\ell+(\mu+\nu+\alpha\kappa)C+b^2+g(\delta_A+\mu+b+g)\big]>0 .
$$
The cubic Routh–Hurwitz test gives local exponential stability. Equivalently, a real root must be negative, say $-d$. For a conjugate pair $x\pm iy$, the determinant would equal $-2x((d-x)^2+y^2)$, forcing $x<0$. This also rules out a purely imaginary pair. This calculation alone gives no global exclusion of cycles.

## Variables for the global argument

From here on assume the theorem's hypotheses. Define
$$
n=\min(a,b),\quad M=\max(a,b),\quad E=2ab,\quad L=P(S_0-S_*)>0,
\quad X=P(S-S_*),\quad w=1+X/E.
$$
Thus $X\ge-ab$ and $w\ge1/2$. Let
$$
v=I',\quad r=v/I,\quad H=H(r)=1+r/h,\quad J=g(1-k/h),\quad B=1-D/E.
$$
We have $h>M$, $\ell=M+n(1-M/h)>M$ and $1-\ell/h=(1-M/h)(1-n/h)>0$. Because $\alpha<a$, $k<a+b\le 2M$. In particular
$$
|J|\le g,\qquad B=\tfrac12-gk/E\ge\tfrac12-g/n\ge\tfrac38 .
$$

Since $\alpha\lambda=pv+PI=PIH$, differentiation gives
$$
\begin{aligned}
v'&=IHX-\ell v, & (v+\ell I)'&=IHX,\\
r'&=HX-r(r+\ell)=(X+ab)H-(r+a)(r+b),\\
\alpha S'&=\alpha m(L-X)/P-I[DH+Jr+XH].
\end{aligned}
$$
For the last line use $\alpha(A+I)=v+kI$ and $(X+ab)H+g(r+k)=DH+Jr+XH$.

**Entry and bounds.** At positive times $r>-b$. Also $S'\ge\mu-(\mu+\nu+\max(p,q))S$, hence $S$ eventually has a positive lower bound. If $a<b$ and $-b<r\le-a$, then $r'\ge PS(1-b/h)$, eventually bounded below by a positive constant. Thus $r\ge-n$ after finite time, and the vector field points inward at $-n$. For $r\ge0$, $r'\le P(1+r/h)-r^2$, so $r$ has a finite upper bound along the remaining trajectory. We may now work on $r\ge-n$, where $H>0$, $r+\ell>0$ and $v+\ell I=I(r+\ell)>0$.

## Tangent inequality and storage

Define
$$
T(r)=\frac{r(r+\ell)}{H(r)},\qquad
f(x)=\frac{x(1-x/L)}{1+x/E},\qquad
G(r)=\int_0^r \frac{f'(T(u))}{H(u)}\,du.
$$
Here $T(r)+ab=(r+a)(r+b)/H(r)\ge0$. The integrand is smooth on a neighborhood of every compact interval used below. We have $G'=f'(T)/H$ as a derivative with respect to $r$, hence $dG(r)/dt=f'(T)(X-T)$.

For $T=T(r)$ the exact tangent remainder is
$$
f(T)+f'(T)(X-T)-f(X)=
\frac{(1/L+1/E)(X-T)^2}{(1+T/E)^2(1+X/E)}.
$$
The value at the point of tangency satisfies
$$
(1+T/E)H^2(\ell r-f(T))
=r^2\left[H\left(\frac{\ell(r+\ell)}E-(1-\ell/h)\right)+\frac{(r+\ell)^2}L\right].
$$
Indeed the bracket is positive even at the lower endpoint, since
$$
\ell(\ell-n)-E(1-\ell/h)=(1-n/h)M(M-n+nM/h)>0.
$$
Consequently $f(X)-\ell r-f'(T)(X-T)\le0$, with equality only for $r=X=0$.

Put $c=g/2$ and use the following function on the entered domain.
$$
\begin{aligned}
V={}&\alpha\int_{S_*}^{S}\frac{u-S_*}{1+P(u-S_*)/E}\,du
+\frac D P(v+\ell I)
+\frac{c\ell}{P}\frac{v^2}{v+\ell I}\\
&-\frac{\alpha m L}{P^2}\left[\ell\log(I/I_*)+G(r)\right].
\end{aligned}
$$
For the first two terms, multiplying their combined derivative by $P^2 w$ gives
$$
\alpha m(L-X)X-PI[BHX^2+JrX].
$$
For the quotient,
$$
\frac d{dt}\frac{v^2}{v+\ell I}
=I\left[\frac{H r(r+2\ell)}{(r+\ell)^2}X-\frac{2\ell r^2}{r+\ell}\right].
$$
Combining all terms gives
$$
V'=\frac{\alpha mL}{P^2}\big[f(X)-\ell r-f'(T)(X-T)\big]+\frac I{P w}Q,
$$
where
$$
Q=-BHX^2-JrX+c w\ell H\frac{r(r+2\ell)}{(r+\ell)^2}X
-2cw\frac{\ell^2r^2}{r+\ell}.
$$

## Uniform sign of the kinetic remainder

Use the nonnegative variables and ratio
$$
U=\sqrt H\,|X|,\qquad Y=\frac{\ell|r|}{\sqrt{r+\ell}},\qquad Z=\frac{r+\ell}{H}.
$$
Then $|rX|=\sqrt Z\,UY/\ell$, and $\ell H|rX|/(r+\ell)=UY/\sqrt Z$.
The bounds $M\le Z<h$ follow from $r+\ell-MH=(r+n)(1-M/h)$ and $\ell<h$. Also $Z\le\ell$ for $r\le0$ since $r+\ell-\ell H=r(1-\ell/h)$.

**Case 1.** Suppose $X\ge0$, so $w\ge1$. The feedback term $-JrX$ is at most $gUY/\sqrt M$. For $r\le0$ this follows from $Z\le\ell$. For $r>0$ only $J<0$ needs attention. In that event $h<k\le 2M$, and
$$
|J|\sqrt Z/\ell\le g(k-h)/(\sqrt h\,\ell)\le g/\sqrt M.
$$
For $r\le0$ the kinetic cross term is nonpositive. For $r\ge0$ use
$$
0\le \frac{r(r+2\ell)}{(r+\ell)^2}
=1-\frac{\ell^2}{(r+\ell)^2}\le \min\left(1,\frac{2r}{r+\ell}\right).
$$
Splitting $w=1+X/E$ bounds that cross term by $2cUY/\sqrt M+(c\ell/E)U^2$. As $\ell\le 2M$, $c\ell/E\le g/(2n)\le1/16$. Thus
$$
Q\le-\tfrac5{16}U^2+\frac{2g}{\sqrt M}UY-gY^2.
$$

**Case 2.** Suppose $X<0$, $r\ge0$. Here $1/2\le w<1$, the kinetic cross term is nonpositive, and only $J>0$ can hurt. Split $r=\ell r/(r+\ell)+r^2/(r+\ell)$. The first part of $Jr|X|$ is at most $gUY/\sqrt M$, by $H\ge1$ and $r+\ell\ge M$. For the second part, $|X|\le ab$ and
$$
Jab\le g(1-b/h)ab\le g\ell^2/4,
\qquad \ell=b+a(1-b/h).
$$
This costs at most $gY^2/4$. Consequently
$$
Q\le-\tfrac38 U^2+\frac g{\sqrt M}UY-\tfrac g4 Y^2.
$$

**Case 3.** Suppose $X<0$, $r<0$. Again $1/2\le w<1$ and $-JrX\le gUY/\sqrt M$. Write
$$
\frac{r(r+2\ell)}{(r+\ell)^2}=\frac{2r}{r+\ell}-\frac{r^2}{(r+\ell)^2}.
$$
After multiplication by $cw\ell HX$, the first contribution is bounded by $2cwUY/\sqrt M$. The second equals $cw|X|Y^2/(\ell Z)\le cwY^2$, since $|X|\le ab\le\ell M$. This leaves
$$
Q\le-\tfrac38 U^2+\frac{g(1+w)}{\sqrt M}UY-\tfrac{gw}2Y^2.
$$

For each bound $-A_1U^2+B_1UY-C_1Y^2$ the coefficients satisfy $A_1,C_1>0$ and $B_1^2<4A_1C_1$. In order, after division by $g,g,gw$ respectively, the left sides are at most $4/8,1/8,9/16$ and the right sides are $5/4,3/8,3/4$. This uses $g/M\le1/8$ and $9w-2(1+w)^2=(2w-1)(2-w)\ge0$ in Case 3. Completing the square proves $Q<0$ unless $U=Y=0$.

## Convergence

On the trajectory tail above, $r$ is in a compact interval and $G$ is bounded there. The first integral in $V$ is nonnegative, and so are the linear and kinetic terms. Since $V$ is nonincreasing and the coefficient of $-\log(I/I_*)$ is strictly positive, $I$ stays bounded away from zero. The closure of the tail is therefore compact, positively invariant by continuity of the flow, and contained in an open set where $V$ is continuously differentiable. In particular no assumption of uniform persistence or cutoff at small infection was used.

Apply LaSalle's invariance principle ([H. K. Khalil, Nonlinear Systems, 3rd ed., Theorem 4.4](https://lewisgroup.uta.edu/Lectures/hassan%20Khalil%20Nonlinear%20Systems%20%283rd%20Edition%29.pdf#page=145)). Equivalently, $V$ has a finite limit on the tail, takes that value throughout the omega limit set and stays constant on each forward trajectory there. Equality requires $X=r=0$. Then $S=S_*$, $v=0$, and maintaining $S'=0$ forces $I=\alpha mL/(PD)=I_*$. Hence $A=A_*$ and $R=R_*$. The only limit point is the endemic equilibrium. This proves attraction. Local stability follows from the Jacobian calculation, so positivity of a Hessian of $V$ is unnecessary.

## Exact regions

Each pair below gives the two inclusive endpoints in the original rate coordinates. Each volume is the product of the eight differences.

|Box|μ|ν|γ|α|δA|δI|βA|βI|Volume|
|---|---|---|---|---|---|---|---|---|---|
|Harbor|70, 140|31, 49|30, 50|340, 850|1, 30|350, 550|551, 720|800, 950|1889629560000000|
|Broad|1, 12|1, 20|32, 45|360, 1000|1, 55|500, 600|610, 850|830, 1000|383110041600000|
|Upper|1, 20|2, 25|46, 60|500, 1000|5, 100|500, 700|710, 940|900, 1000|1336783000000000|
|Unequal|1, 5|1, 25|30, 40|320, 1000|1, 60|400, 510|520, 1000|1010, 1700|1403185766400000|
|Large|5, 70|5, 130|185, 300|2500, 5000|5, 600|2900, 3800|3900, 5000|4700, 6500|2476771171875000000000|
|UpperDA|1, 2|1, 6|22, 24|500, 2000|2300, 3000|200, 250|260, 500|4500, 5500|126000000000000|
|HighQ|1, 20|100, 180|10, 40|600, 1000|1, 15|450, 650|660, 1000|16000, 200000|3195064320000000000|
|LowQ|1, 5|1, 3|10, 20|50, 120|140, 200|370, 490|500, 700|1, 10|72576000000|
|Core100|1, 2|1, 2|4, 6|50, 100|1, 9|50, 65|66, 90|92, 100|2304000|
|FastA|1, 4|1, 6|18, 25|2000, 5000|1, 30|200, 300|310, 750|850, 1500|261261000000000|
|Near|1/10000000000000, 101/1000000000000000|1/1000000, 10000001/10000000000000|1/1000000, 10000001/10000000000000|1, 10000001/10000000|1/20, 500001/10000000|2, 20000001/10000000|2050001/1000000, 20500011/10000000|1/10, 1000001/10000000|1/10000000000000000000000000000000000000000000000000000000000000000000000000000|
|Deep|1/1000000000000, 1/10000000000|1/1000000000000, 1/10000000000|1/1000000000, 1/10000000|10, 100|1/10000000000, 1/100|1, 2|3, 6|8, 11|7859421821405781/1000000000000000000000000000000000000000000|
|Witness|1/10000000, 1/100000|1/10000000, 1/100000|1/200, 1/50|9/10, 6/5|1/10000, 1/100|9/10, 6/5|3/2, 3|7, 10|235782657/40000000000000000000000|
|Vaccination|1, 60|270, 450|10, 120|1800, 5000|1, 40|1200, 2600|2800, 5600|160000, 500000|194310724608000000000000|

The following volumes use exact intersection with each cube, including partial boxes.

**All rates at most 100**

`23040000000000000000058945664250078594218214057810000000000000000000000000000000001/10000000000000000000000000000000000000000000000000000000000000000000000000000`

**All rates at most 1000**

`36095951799040000000000000000058945664250078594218214057810000000000000000000000000000000001/10000000000000000000000000000000000000000000000000000000000000000000000000000`

**Total claimed**

`1967906962442369463040000000000000000058945664250078594218214057810000000000000000000000000000000001/10000000000000000000000000000000000000000000000000000000000000000000000000000`

## Comparison with #442

Changing the time unit rescales volume by the eighth power. For a fixed comparison, clipping the 12 original #442 boxes to the same two cubes gives volumes below 346 and 119,000,000 respectively. The new volumes exceed 2,304,000 and $3.609\times10^{15}$. The total exceeds $10^{12}$ times the #442 total. Vaccination contributes most of the raw volume. Large alone contributes $2,476,771,171,875,000,000,000$ with no rate above 6500.

There is also a comparison independent of time units. The theorem covers all five earlier recovery boxes Gap, Deep, Wide, SmallDA and Slow, checked separately and given zero weight in this claim. Every new box instead lies outside all three tests, which are homogeneous under common rate scaling. LowQ reaches $q/p=1/700$, HighQ reaches $10000/33$, and UpperDA has $\delta_A/\delta_I\ge46/5$. The new Deep box allows $\delta_A/\delta_I$ as low as $1/20000000000$ with $\mu,\nu,g\le10^{-7}$. Throughout Near, $1<R_0<1000001/1000000$. Witness contains the uncovered example at the end of #442 in its interior, with coordinates $(10^{-6},10^{-6},1/100,1,1/1000,1,2,8)$.

### Strict exclusion of all three tests

Here subscripts $-$ and $+$ on parameters denote lower and upper endpoints. The program reports positive margins in the direction of failure. These estimates concern the analytic sufficient tests themselves.

1. **Kinetic.** The old test requires $mC-D>0$. Expand
$$
mC-D=\mu^2+\nu(\delta_I+2\mu+g)+g(g+2\mu)+g\delta_A+
(\alpha+\delta_A)(\nu-\delta_I).
$$
It increases in $\mu,\nu,g$ and is separately affine in the remaining coordinates when these three are fixed. Its maximum at the indicated endpoints and corners is strictly negative in every row.

2. **Single recovery square.** Use local notation $c_0=g/(\mu+gR_*)$, $K=\mu+g+\min(\delta_A,\delta_I)$, $M_0=\max(\delta_A,\delta_I)-\nu$. The old test requires $\nu\le\min(\delta_A,\delta_I)$ and
$$
3K^2>4c_0^2(M_0 S_*^{1/4}+H_0)^2
$$
with $H_0\ge0$ (an absolute recovery difference times $\max(A_*,I_*)$ divided by a positive square root). Harbor, HighQ and Vaccination have $\nu_->\min(\delta_{A,+},\delta_{I,+})$. For every other box, let $s_-$ be the lower bound on $S_*$. Use
$$
c_0\ge c_-=\frac{g_-}{\mu_++g_-(1-s_-)},\qquad
M_0\ge M_-=\max(\delta_{A,-},\delta_{I,-})-\nu_+>0,\qquad
K\le K_+=\mu_++g_++\min(\delta_{A,+},\delta_{I,+}).
$$
The first bound uses $R_*\le1-S_*$ and monotonicity in $g$. The code verifies $16c_-^4 M_-^4s_->9K_+^4$, a strict reversal even with $H_0$ dropped.

3. **Two-variable recovery storage.** Necessary conditions for applying that test include $S_*\le1/4$, $50c_0^2\sqrt{S_*}<13$ and $m+2(\delta_A-\nu)\ge0$. Harbor has $s_->1/4$. HighQ and Vaccination have $\mu_++g_++2\delta_{A,+}-\nu_-<0$. All remaining boxes have $2500c_-^4s_->169$. Each comparison uses only positive quantities when squaring.

## Reproduction and error analysis

Run `python3 -I run.py` with Python 3.12 and optimization off. The standalone verifier uses only integer and rational arithmetic. It rejects `-O` and `-OO`. It compares coefficients of sparse polynomials after clearing positive denominators. It checks the equilibrium pivots, characteristic polynomial, growth equations, derivative identities, tangent slack, sign decompositions and rational discriminant bounds. The proof above supplies the calculus and invariance argument. No numerical integration, approximation of logarithms, sampling of the simplex or tolerance enters the certificate.

For each row, the code checks eight strictly positive lower endpoints and widths, $p_->\delta_{I,+}$, $\mu_-+\min(\alpha_-+\delta_{A,-},\delta_{I,-})>8g_+$ and
$$
\min(h-a)=\delta_{I,-}-\delta_{A,+}+
\min_{x\in\{\alpha_-,\alpha_+\}}x(q_-/p_+-1)>0.
$$
The extrema $s_-,s_+$ of $S_*$ occur at corners. Its derivative in $\mu$ has positive numerator $pb^2+q\alpha(a+b)$, and for fixed $\mu$ it is separately fractional linear with positive denominator. We enclose $S_0$ using monotonicity in $\mu,g$ and antitonicity in $\nu$, then divide by the positive enclosure for $S_*$ to bound $R_0$. The lower bound is strictly above one.

For $A_*$ enclose the numerator as $(\mu+g)(1-S_*)-\nu S_*$ and use positive interval division. Bound $I_*$ by interval multiplication and also from above by $(\mu+g)/\delta_I$ using $R'=0$. The formula for $R_*$ gives its lower bound. Each of $A_*,I_*,R_*$ is at most $1-s_-$. The program checks and prints strictly interior enclosures and positive lower bounds for the divisors $b,P,a+g(1+\alpha/b),\mu+g$.

For each pair of boxes, at least one coordinate has disjoint interiors. Under a cap $T$ each interval $[l,u]$ contributes length $\max(0,\min(u,T)-l)$. The code sums products of lengths exactly, allowing shared faces of zero volume. The last JSON line gives the unrounded total twice, as in `claim.json`.

## Credit

[Ottaviano, Sensi and Sottile (2022), Global stability of SAIRS epidemic models](https://arxiv.org/abs/2109.05122), Nonlinear Analysis: Real World Applications 65, 103501, posed Conjecture 15 and proved the $\beta_A<\delta_I$ result. Earlier candidate contributions include the compound matrix bounds of [andreasfp96-stack-1, #33](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/33), compartment entropy of [bigdegenenergy-1, #200](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/200), and weighted infected variables of [LostBee-1, #201](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/201) and [Sy-Zhang-1, #218](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/218).

The scalar reduction of [dhirabhishek-1, #389](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/389) treats the complementary $a\ge h$ side. [mrcoven94-1, #442](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/442) supplied the velocity viewpoint, old recovery and kinetic tests, comparison boxes and example. The polynomial checker, model identities and equilibrium enclosures adapt #442 and its credited predecessor ryouiki-1 (#3288). The weighted susceptible integral, growth-rate tangent construction and modified kinetic bound above are the contribution of this candidate. Prepared with Codex.

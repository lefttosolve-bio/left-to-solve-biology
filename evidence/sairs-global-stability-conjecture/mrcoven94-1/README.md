# SAIRS endemic stability on the strict a < h side

This is a certified region for [Ottaviano, Sensi and Sottile, Conjecture 15](https://arxiv.org/abs/2109.05122). The claim is the eight-dimensional volume of 12 closed rational boxes in the original rate coordinates. Every box lies strictly in $a<h$, $\beta_A>\delta_I$, $R_0>1$. The general conjecture remains open.

The main sufficient conditions below use a kinetic energy for $I'$ or a compartment entropy with a quadratic correction for recovery. The kinetic condition is particularly simple,

$$
(\mu+\nu+\gamma)(a+b+\gamma)>b(a+\gamma)+\alpha\gamma.
$$

It imposes no upper bound on $\beta_I/\beta_A$. The other two certificates address slow demography, including boxes where the displayed inequality goes the other way. On Gap, Deep and Wide we also prove an obstruction for a specified family of three infected entropies and a quadratic. No numerical trajectory or optimization enters the proof.

Run `python3 -I run.py` with Python 3.12. The exact total is

`176494936182655082843903657658713769917139993686908009996234119999/1000000000000000000000000000000000000000000000000000000`

The coordinate order below is also the order in the program. Each cell gives the two inclusive endpoints. Here `z` means $10^{-10}$.

|Box|μ|ν|γ|α|δA|δI|βA|βI|
|---|---|---|---|---|---|---|---|---|
|Core|z, 12|z, 12|2, 30|z, 1/4|z, 1/4|1/2, 1|100, 12000|z, 8192|
|Turnover|10, 12|z, 12|2, 20|z, 1/25|z, 1/25|1/10, 1/5|50, 100|z, 8192|
|Fast|z, 1|z, 1|24, 60|110, 120|z, 50|1/10, 3|512, 1024|2048, 8192|
|Middle|1/100, 2|1/100, 2|5, 12|1, 6|z, 3|1/2, 3|4, 16|128, 512|
|Edge|z, 1/1000|z, 1/1000|2, 8|1/2, 2|z, 1|1/2, 1|101/100, 2|16, 1000|
|Threshold|1, 1000001/1000000|z, 1/1000000|z, 1/1000000|1/4, 250001/1000000|1/4, 250001/1000000|1, 11/10|150001/100000, 75001/50000|z, 1/100000|
|Vaccination|1/1000, 1/100|2, 12|1/100, 1/10|1/2, 6|1/100, 2|1/10, 1|2, 10|16384, 65536|
|Gap|z, 1/100000|z, 1/100000|1/1000000, 1/100000|1/2, 1|9/10, 6/5|9/10, 6/5|13/10, 4|128, 512|
|Deep|z, 1/100000000|z, 1/100000000|z, 1/100000000|1/2, 1|9/10, 6/5|9/10, 6/5|13/10, 4|1024, 65536|
|Wide|z, 1/10000|z, 1/10000|1/100000, 1/500|1/2, 1|9/10, 6/5|9/10, 6/5|13/10, 4|512, 65536|
|SmallDA|z, 1/200|z, 1/200|1/200, 1/20|1/2, 10|z, 4/5|4/5, 6/5|121/100, 10|256, 65536|
|Slow|z, 1/200|z, 1/200|1/500, 1/20|1/2, 10|4/5, 6/5|4/5, 6/5|121/100, 10|256, 65536|

Core through Vaccination use the kinetic certificate. Gap, Deep, Wide and Slow each pass both recovery certificates. SmallDA uses the two-variable recovery certificate. The Middle box alone has volume above 4,790,000 with both transmission rates at most 512. Vaccination has volume above 31,000 and $\theta\ge8192/5$. Deep reaches $\theta=655360/13$ with $\mu,\nu,\gamma\le10^{-8}$. The narrow Threshold box tests a small positive reproduction margin.

## Domain and equilibrium

Write $p=\beta_A$, $q=\beta_I$, $g=\gamma$, $\theta=q/p$, $a=\alpha+\delta_A+\mu$, $b=\delta_I+\mu$, $m=\mu+\nu+g$, $h=b+\alpha\theta$, and $\lambda=pA+qI$. The equations are

$$
S'=\mu+gR-(\mu+\nu+\lambda)S,\quad A'=\lambda S-aA,\quad
I'=\alpha A-bI,\quad R'=\delta_A A+\delta_I I+\nu S-(\mu+g)R.
$$

Their sum is $\mu(1-S-A-I-R)$. All zero faces have nonnegative inward flux, so the simplex is compact and invariant. Starting with $A+I>0$, all four coordinates are positive at every positive time by variation of constants. In particular $S$ has source at least $\mu$, an initial $I>0$ feeds $A$ through $qSI$, and $A$ feeds $I$. Solutions exist globally. We exclude the invariant disease-free face.

Eliminating $R$ gives $S'=\mu+g-mS-\lambda S-g(A+I)$. Put $S_0=(\mu+g)/m$. Successive solution of the stationary equations gives

$$
I_*=\alpha A_*/b,\quad S_*=ab/(pb+q\alpha),\quad
A_*=\frac{\mu+g-mS_*}{a+g(1+\alpha/b)},\quad
R_*=\frac{\delta_A A_*+\delta_I I_*+\nu S_*}{\mu+g}.
$$

The eliminated coordinate agrees with the last formula by conservation. All divisors are strictly positive, and $R_0=S_0/S_*>1$ makes all entries positive. This proves uniqueness. Write $s=S-S_*$, $y=A-A_*$, $z=I-I_*$, $r=R-R_*$. Then

$$
(s+y)'=-ms-(a+g)y-gz,\qquad v=I'=\alpha y-bz.
$$

With $\kappa=qS_*/b=\theta a/h$, $l=b+\alpha\kappa$, we have $a=pS_*+\alpha\kappa$, $A'=\lambda s-\kappa v$ and $v'=\alpha\lambda s-lv$.

## 1. Kinetic energy

Suppose $a<h$. Define

$$
C=a+b+g,\quad D=b(a+g)+\alpha g,\quad j=C-m,\quad
\ell=D-mj,\quad B=2m^2-\ell.
$$

Require $mC>D$, so $B>m^2$. Define $U=-\alpha s-v$, $F=U-Dz/m$, $P=m/B$. Direct substitution gives

$$
U'=-mF+jv,\qquad F'=-mF-\ell v/m,\qquad
v'=-\lambda U-(\lambda+l)v.
$$

Use
$$
V=\frac{v^2}{2\lambda}+\frac{D}{2m}z^2+\frac P2F^2+\epsilon Uv.
$$

The key bound is $\lambda'+b\lambda=pS\lambda+p(h-a)A\ge0$. Differentiation gives

$$
-(V-\epsilon Uv)'=
\frac{B-m^2}{B}v^2+\frac{m^2}{B}(F+v)^2+
\left(l+\frac{\lambda'}{2\lambda}\right)\frac{v^2}{\lambda}.
$$

The last parenthesis exceeds $b/2$. The small cross term makes the inequality strict also at $v=F=0$ away from equilibrium. Indeed
$$
2(Uv)'\le -\lambda U^2 +m(F+v)^2+
\left(2C+m+\frac{(\lambda+l)^2}{\lambda}\right)v^2 .
$$
The slack is $(\lambda U+(\lambda+l)v)^2/\lambda+m(F+2v)^2$.

For $L=\max(p,q)$, $0<\lambda\le L$. Take
$$
\epsilon^{-1}=1+2/P+2D/m+L+B/m+\frac{(2C+m)L+(L+l)^2}{b}.
$$
The bound $2|Uv|\le 2F^2+2(Dz/m)^2+v^2$ proves positive definiteness in $(F,z,v)$. The derivative bounds leave strictly positive coefficients on $v^2/\lambda,(F+v)^2,\lambda U^2$ in $-V'$. Their simultaneous vanishing forces $U=F=v=z=s=y=0$.

There is no singular limit problem at $\lambda=0$. Since $|v|\le\max(\alpha/p,b/q)\lambda$, the kinetic term extends continuously by zero. Along any infected trajectory the three nonnegative losses are integrable and uniformly continuous, by compactness and this extension. Each tends to zero, since otherwise disjoint time intervals of uniformly positive integral would exist. Every limit point has $v=F=0$. A disease-free limit point would thus have $z=-I_*$ and $s=DI_*/(m\alpha)>0$, and would be the only possible disease-free point. In fact it is the disease-free equilibrium. An interior-infection limit point must be the endemic equilibrium. The omega limit set is connected as an intersection of nested compact connected closures of trajectory tails, hence is a singleton. Convergence to the disease-free point is impossible because $W=A+\kappa I>0$ satisfies $W'=\lambda s>0$ eventually in that case. This proves attraction, and the strict local Lyapunov inequality proves stability.

## 2. Entropy estimate with an input from recovery

Write $H(T)=T-T_*-T_*\log(T/T_*)$. Set
$$
U_*=\mu+gR_*=(\mu+\nu+\lambda_*)S_*,\quad
c=g/U_*,\quad e=qI_*S_*/U_*\in(0,1),\quad
x=S/S_*,\quad t=(I/I_*)/(A/A_*),\quad w=1+cr.
$$

Differentiating $V_0=H(S)+H(A)+\kappa H(I)$ gives
$$
V_0'/U_* = f(w)=(1-e)(1+w-w/x-x)+e(2+w-w/x-xt-1/t).
$$
In particular $f(w)=-D_0+(w-1)(1-1/x)$ where
$$
D_0=(1-e)(x-1)^2/x+e(1/x+xt+1/t-3).
$$
Here and below the estimates hold at every positive state. AM-GM on $(w/x,x,1)$ and $(w/x,xt,1/t)$ gives, for all $w\ge0$,
$$
f(w)\le 2+w-3w^{1/3}\le 2(w-1)^2 .
$$
For $a_0=w^{1/3}$ the slack in the last bound is $(a_0-1)^2a_0(2a_0^3+4a_0^2+6a_0+3)$. In particular, by affinity, for $0<d<1$ and $w\ge d$,
$$
f(w)=d f(1)+(1-d) f((w-d)/(1-d))
\le -d D_0+2(w-1)^2/(1-d).
$$

For either $u=x$ or $u=t$, the three-term loss in $D_0$ is at least $1/u+2\sqrt u-3$ by pairing two terms. The direct loss $(x-1)^2/x$ dominates the same bound for $u=x$. With $a_0=\sqrt u$,
$$
1/u+2\sqrt u-3=\frac{(a_0-1)^2(2a_0+1)}{a_0^2}
\ge \frac{3(u-1)^2}{4\max(1,u)^{3/2}}.
$$
After cancellation the two remainders factor as $(1-a_0)(3a_0^3+9a_0^2+12a_0+4)$ below one and $(a_0-1)(5a_0+3)$ above one. Thus
$$
D_0\ge\tfrac34 Z^2,\qquad
Z=\max\left( |s|/S_*^{1/4},\sqrt e\, |t-1|/(t+1)\right).
$$
Indeed $x\le 1/S_*$, and $(t+1)^2\ge\max(1,t)^{3/2}$.

### 2a. A single recovery square

Assume $\nu\le\min(\delta_A,\delta_I)$. Put
$$
K=\mu+g+\min(\delta_A,\delta_I),\quad M=\max(\delta_A,\delta_I)-\nu,\quad
J=|\delta_I-\delta_A|\max(A_*,I_*),\quad H_0=J/\sqrt e .
$$
The two sufficient inequalities are
$$
K^2>16 c^2 H_0^2,\qquad 3K^2>4c^2(M S_*^{1/4}+H_0)^2.
$$
Take $V=V_0/U_*+2c^2r^2/K$. For $d_t=(\delta_A A_*+\delta_I I_* t)/(A_*+I_*t)$, conservation gives
$$
r'=-(\mu+g+d_t)r+(\nu-d_t)s+
\frac{(\delta_I-\delta_A)A_*I_*(t-1)}{A_*+I_*t}.
$$
The final term has magnitude at most $H_0 Z$.

If $rs\ge0$, then $f(w)\le3c^2r^2-Z^2/4$. For $w\ge1/3$ use the affine bound with $d=1/3$. For $w<1/3$, $x\le1$, hence $Z\le1$ and $(w-1)^2>4/9$ suffices by the AM-GM bound. The term $(\nu-d_t)rs$ is nonpositive. If $rs<0$, use $f(w)\le-D_0$ and $|s|\le S_*^{1/4}Z$. Thus, writing $u=c|r|$, we have
$$
-V'\ge i u^2+j Z^2-4cN uZ/K
$$
with $(i,j,N)=(1,1/4,H_0)$ or $(4,3/4,M S_*^{1/4}+H_0)$ respectively. Completing the square gives positive definiteness by the two tests. When $r=Z=0$, we have $s=0$, $t=1$ and $A+I=A_*+I_*$, hence equilibrium.

### 2b. Two-variable recovery storage

This version allows a very small $\delta_A$. Suppose
$$
S_*\le1/4,\qquad 50c^2\sqrt{S_*}<13.
$$
First,
$$
f(w)\le \tfrac52 c^2r^2-\tfrac{13}{20}s^2/\sqrt{S_*}.
$$
For $x\ge1$, use $(w-1)(1-1/x)\le(5/2)(w-1)^2+(1-1/x)^2/10$ and the bound $D_0\ge3(x-1)^2/(4x^{3/2})$. For $x<1$ use the affine split with $d=1/5$ when $w\ge1/5$. This retains a loss of $3(x-1)^2/20$. When $w<1/5$ the same loss fits within $(w-1)^2/2$ by $|x-1|\le1$. Finally $13 S_*^{3/2}\le3$.

In this subsection only, use
$$
u=\delta_A-\nu,\quad d=m+u,\quad k=\alpha+b,\quad f_1=\delta_I-\delta_A,\quad
C=d+k,\quad D=dk+\alpha f_1,\quad V_1=uk+\alpha f_1.
$$
Require $V_1\ge0$ and $m+2u\ge0$. Then $D-V_1=mk>0$ and
$$
C^2-2D-u^2=m(m+2u)+\alpha^2+b^2+2\alpha(\mu+\delta_A)>0.
$$

We construct a positive definite quadratic $Q$ with $s^2-r^2-Q'$ positive definite in $(s,r,z)$. For $Y=z/\alpha$, $X=r-uY$, $E=V_1-um$, the equations are
$$
r'=-dr+\alpha f_1 Y-us,\qquad Y'=-r-kY-s,\qquad X'=-mX+EY.
$$

If $E\ne0$ set $w_1=-X/E$. Then $Y=-w_1'-mw_1$, $r=-uw_1'-V_1w_1$, $s=w_1''+Cw_1'+Dw_1$. Put
$$
Q=C(w_1')^2+2Dw_1w_1'+(CD-uV_1)w_1^2.
$$
Twice its matrix determinant is bounded below by
$$
D(C^2-2D-u^2)+D(C-|u|)^2+2C|u|(D-V_1)>0 .
$$
Multiplication gives
$$
s^2-r^2-Q'=(w_1'')^2+(C^2-2D-u^2)(w_1')^2+(D^2-V_1^2)w_1^2 .
$$
If $w_1,w_1',w_1''$ all vanish, reconstruction gives $s=r=z=0$.

If $E=0$, $X'=-mX$, $L=u+k=D/m>0$ and $T=L^2-u^2>0$ since $D>|V_1|=m|u|$. Use $P=(2T+k^2)/(2mT)$ and $Q=PX^2+LY^2$. Then
$$
s^2-r^2-Q'=(s+LY)^2+(TY+kX)^2/T+X^2 .
$$
The cases exhaust the parameter domain. Taking $V=V_0/U_*+(5/2)c^2Q$ now gives strict decay.

Both entropy certificates are positive definite near equilibrium. At any positive starting time the finite sublevel is compact in the simplex and avoids $S A I=0$ by the logarithms. Neither certificate divides by $R$, and the estimates apply unchanged at $R=0$. Lyapunov stability and convergence follow from the strict derivative on the invariant sublevel. Together with positive-time entry this covers every allowed initial face.

## 3. What fails for earlier tests

All boxes miss the $a\ge h$ sufficient condition. On Gap, Deep, Wide and Slow, $\mu/\delta_I<1/150$ excludes the finite regions of #201 even after changing time units. For the second test in #3288, write $t_0=pS_*=ba/h$, $k=\kappa$, $\xi=t_0+g$, $\eta=kb+g$,
$$
D_z=k\eta+b(\eta+k\xi)/\alpha,\quad J=\eta-k\xi,\quad E_0=(m+\xi)(1-a/h)/(1+a/h).
$$
Its test requires $E_0^2/(4\xi)+(|J|+k E_0)^2/(4D_z)<m$.
On Vaccination the first term alone exceeds $m$ using $m((1-a/h)/(1+a/h))^2>4\xi$. On the four slow boxes above, $k\ge1$ and $J/(kb)\ge1-a/h-g/b>0$. Also
$$
D_z/(kb)^2\le(1+g/b)/b+(1+2g/b+a/h)/(a-t_0).
$$
The code bounds the square of that lower bound for $J/(kb)$ strictly above $4m$ times this upper bound. This excludes the stated test.

### A limitation of mixed infected entropies

For precision, here is the exact family considered, motivated by djinyus #3953 and #4486. Let $X=A+\theta I$, $W=A+\kappa I$, $U=s+y$, and allow arbitrary real $Q,P$ and nonnegative constant $c_1,c_2,c_3$ for fixed rates. Consider
$$
\mathcal V=(U^2+2QUz+Pz^2)/2+c_1 H(X)+c_2 H(I)+c_3 H(W).
$$
Shifting $U$ by a multiple of $z$ gives the same family. On Gap, Deep and Wide even $\mathcal V'\le0$ throughout the positive simplex is impossible. The argument concerns this family only. It does not address different state-dependent weights or extra susceptible or recovery terms.

Put $r_0=\alpha/b$, $N=a+g(1+r_0)$, $L=1+Qr_0$, $C_i=p(1+\theta r_0)c_i$ for $i=1,3$ and $C=C_1+C_3$. We have $X'=\lambda s+(\theta-\kappa)I'$ and $W'=\lambda s$. At $s=z=0$, the $X$ entropy derivative is nonnegative and the quadratic derivative is $(-a-g+Q\alpha)y^2$. Thus $L\le1+(a+g)/b$. On $z=r_0 y$,
$$
-\mathcal V'=ms^2+(N+mL-C)sy+NL y^2 .
$$
Setting $s=0$ gives $L\ge0$, and setting $s=40y$ near equilibrium gives $C/N\le 1+L/40+(40+L)m/N$.

Approach $A=I=0$ at $s=0$ first along $A=0$, $I\downarrow0$. This is legitimate by continuity for $I>0$ since the three log arguments stay positive there. The quadratic derivative tends to $-NL A_*^2$. The other terms give
$$
B_1+B_2\le NL A_*^2,\qquad
B_1=c_1(\theta-\kappa)X_* b/\theta,\qquad B_2=c_2 b I_* .
$$
In particular $C_1/N\le pA_* L/((1-a/h)b)$.

Next take $s=d A_*$ with $d=100$, and let $A\downarrow0$, $I=r_0 t A$, $t=1/8$. The program checks $S_*+d A_*<1$. The negative derivative of the quadratic tends to $A_*^2(md^2-(N+mL)d+NL)$. In the negative derivative of the entropy terms the part proportional to $s$ tends to $d A_*^2(C_1+f C_3)$ with
$$
f=\frac{1+\theta r_0 t}{1+\theta r_0}\frac{1+\kappa r_0}{1+\kappa r_0 t}.
$$
The remaining limit is
$$
B_1\frac{\theta r_0(1-t)}{1+\theta r_0t}+ B_2\frac{1-t}{t}
\le (1/t-1)NL A_*^2.
$$
This follows by inserting $I'=\alpha A(1-t)$ before taking limits. Dividing by $Nd A_*^2$ and discarding $-mL/N$ gives the necessary inequality
$$
1\le L/(dt)+md/N+C_1/N+f C/N.
$$
For $H=b/h$, $\kappa r_0=(a/b)(1-H)$, so $f\le(H+t)(1+a/b)/(1+t(a/b)(1-H))$. This expression increases with $H$ and $a/b$. Using upper bounds for both, the program bounds the entire right side strictly below one on each of the three boxes.

## 4. Reproduction and error analysis

The program checks identities coefficient by coefficient in sparse polynomials over the rationals. It differentiates polynomials along the displayed flows and clears denominators using their proved signs. The entropy estimates use the elementary square and cube factorizations checked there. The verifier uses integers and `Fraction` only. Each original box already passes as a single interval cell. In particular there is no sampling of the state simplex or replacement of an open boundary by a numerical cutoff.

For the equilibrium enclosure, $S_*$ is increasing in $\mu$ since the numerator of its derivative is $pb^2+q\alpha(a+b)$. In each other coordinate it is separately fractional linear with positive denominator. Its extrema occur at corners. For $A_*$ use $(\mu+g)(1-S_*)-\nu S_*$ in the numerator and positive interval division. The upper bound $I_*\le(\mu+g)/\delta_I$ follows also from $R'=0$. The code outputs enclosures, lower bounds on the uniqueness pivots, and a lower bound for $S_0/S_*$. The minimum of $h-a$ cancels $\mu$ and uses both endpoints of $\alpha$.

For the kinetic test use
$$
mC-D=\mu^2+\nu(\delta_I+2\mu+g)+g(g+2\mu)+g\delta_A+(\alpha+\delta_A)(\nu-\delta_I).
$$
The last two terms are minimized together at endpoints. For the recovery tests use $R_{\min}=1-S_{\max}-A_{\max}-I_{\max}>0$ from the equilibrium intervals. Then $c\le 1/R_{\min}$ and
$$
e=\left(1-\frac{(\mu+\nu)S_*}{U_*}\right)\frac{q\alpha}{pb+q\alpha}
\ge \left(1-\frac{(1+\nu/(\mu+g))S_*}{R_{\min}}\right)\frac{1}{1+pb/(q\alpha)}.
$$
Positive square and fourth roots are bounded above by dyadic rationals verified by powering back. To bound $1/\sqrt e$, use an upper root of the positive lower bound divided by that lower bound. The two-variable test uses $V_1=\alpha(\delta_I-\nu)+(\delta_A-\nu)b$ and $m+2u=\mu+g+2\delta_A-\nu$. No sign assumption on $E$ is needed. All disjointness checks allow touching faces. The last JSON line sums the products of widths without rounding.

### Dimensionless comparison

Raw volume changes with the eighth power of a common time scaling. Here $1/10\le\delta_I\le3$. Divide the other rates by $\delta_I$ and take base-two logs, in the same order with $\delta_I$ omitted. Compare the images of the **finite boxes**, without counting overlaps twice. Analytic sufficient conditions and unbounded extensions are outside this volume comparison.

|Ratio numerator|New minimum|New maximum|Earlier finite sets enclosed in|
|---|---|---|---|
|μ|1/30000000000|120|[1/1000000,100]|
|ν|1/30000000000|120|[1/1000000,10]|
|γ|1/12000000000|600|[1/100000000,300]|
|α|1/10000000000|1200|[1/1000,1000]|
|δA|1/30000000000|500|[1/10,300]|
|βA|121/120|24000|[8/7,10000]|
|βI|1/11000000000|655360|[1/100000000,3200]|

The Core slice $\delta_I=1$ alone contains a log rectangle with side lengths at least $(36,36,3,31,31,6,46)$, so the new projected volume is at least **1,031,237,568**. For comparison the following outward integer log rectangles cover all the indicated prior sets. To check the input data from the prior tables use $[l_i/u_{\delta_I},u_i/l_{\delta_I}]$ for each ratio, then compare endpoints with powers of two.

|Prior group|Lower log endpoints|Upper log endpoints|
|---|---|---|
|#33, #200, #201, #218, #389 Figure5, #3288 except D|(-14,-10,-26,-10,-4,0,-26)|(2,2,5,3,3,9,7)|
|#3288 D|(-10,-10,-7,-7,0,5,-10)|(7,0,9,10,9,13,12)|
|#389 Slow|(-17,-17,-7,-4,0,6,-7)|(-3,-3,7,8,7,14,10)|
|#389 Fast|(-20,-20,0,-7,1,4,5)|(4,4,6,4,6,9,9)|

Summing these four upper volumes gives **269,257,920** even allowing multiple counting. The program checks all these enclosures against the transcribed rational boxes in `REFERENCE`, including the macro-regions of #201 and outer boxes of #218. It also compares the new raw volume with the sum of their volumes and computes the new extrema directly. No external file is read.

## Credit and limits

Uses [#33](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/33) for context on compound matrices and [#200](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/200) for the compartment entropy calculation. Sy-Zhang-1 [#218](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/218) and LostBee-1 [#201](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/201) developed the weighted infected population approach. The scalar second-order construction in [#389, dhirabhishek-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/389) and candidate #3288, ryouiki-1 (verification note #5216), motivated the recovery storage. Both prove the complementary $a\ge h$ branch. The sparse polynomial checker and equilibrium enclosures adapt code from #3288. The mixed-family question comes from djinyus, desk notes #3953 and #4486. Prepared with Codex.

The three sufficient tests here leave parameters uncovered. For example with $\mu=\nu=10^{-6}$, $g=1/100$, $\alpha=\delta_I=1$, $\delta_A=1/1000$, $p=2$, $q=8$, we have $S_*>1/10$, $R_0>1$, $a<h$ and $mC<D$ in the kinetic test. Here $R_*<9/10$ implies $c>1$. The scalar recovery inequality with $M$ fails since $K<1/50$, $M>9/10$ and $S_*^{1/4}>1/2$. The two-variable test fails since $50\sqrt{S_*}>13$. The claim concerns only the stated region. It gives no evidence of an orbit contradicting the conjecture.

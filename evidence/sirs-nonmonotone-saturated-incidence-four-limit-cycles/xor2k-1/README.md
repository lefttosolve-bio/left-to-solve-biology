# Three is the sharp weak-focus bound

At every admissible endemic Hopf point, vanishing of the first two
focus values forces a nonzero third focus value. The proof uses the
odd coefficients of a single rational function in a local coordinate
defined by the restoring force. A rational example attains order three
and unfolds to three small cycles.

## Reduction at an arbitrary endemic equilibrium

Write $J=I_*>0$, $D(I)=1+\beta I+\alpha I^2$ and $D_*=D(J)$.
The stipulated inequality on $\beta$ gives $D(I)>0$ for $I>0$.
The total population satisfies $\dot N=b-dN$. All periodic solutions
lie on $N=b/d$, an invariant plane containing the equilibrium. The
transverse eigenvalue is $-d$.

Use these constants and coordinates on the plane.
$$
 r=\frac{\mu}{d+\delta},\quad \lambda=\frac{d+\mu}{d+\delta},\quad
 h=\frac{(d+\delta)D_*}{kJ},\qquad
 x=\frac I J-1,\qquad y=\frac R J-r .
$$
Then $R_*=rJ$, $S_*=\lambda hJ$. Define
$$
 a=\frac{\alpha J^2}{D_*},\quad
 p=-\frac{\beta J+2\alpha J^2}{D_*},\quad
 c=\frac{1}{D_*}=1+p+a.
$$
Thus $D(I)/D_*=1-px+ax^2$. Change time by
$d\tau/dt_{\rm phys}=kI/D(I)>0$. In this time the equations are
$$
 x'=-y-F(x),\qquad y'=q(x)(rx-y),
$$
$$
 F(x)=Ax+Bx^2,\qquad A=1-\lambda hp,\quad B=\lambda ha,\qquad
 q(x)=h\frac{1-px+ax^2}{1+x}.
$$
Indeed $S/J=\lambda h-x-y$, and the incidence term in $x'$ becomes
$S/J$. With $z=x'$ this yields
$$
 x'=z,\qquad z'=-g(x)-f(x)z,\qquad
 g(x)=q(x)x(r+A+Bx),\qquad f(x)=F'(x)+q(x).
$$
The conditions for nonzero purely imaginary eigenvalues are $A+h=0$ and
$m=r-h>0$, since the trace is $-A-h$ and the determinant is $h(r+A)$.
A zero determinant cannot yield a monodromic singularity here. In
that case $g=Bq(x)x^2$ and $z+\int_0^x f(s)\,ds$ decreases along
nonstationary trajectories, so successive crossings of $x=0$ cannot
alternate indefinitely in the sign of $z$.

From now on impose $A+h=0$ and $m>0$. Set
$$
 t=B/m,\quad P=(1+2\lambda)a,\quad n=P-c,\qquad
 u=t-p,\quad v=a-tp,\quad w=ta .
$$
In particular $P,c,w>0$. It follows that
$$
 f(x)=hx\frac{n+Px}{1+x},\qquad
 g(x)=hm\,x\frac{D_3(x)}{1+x},\qquad
 D_3(x)=(1+tx)(1-px+ax^2)=1+ux+vx^2+wx^3 .
$$

## Why the odd coefficients determine the order

Define
$$
 G(x)=2\int_0^x\frac{sD_3(s)}{1+s}\,ds,\qquad
 X=x\sqrt{G(x)/x^2},\qquad Y=\frac z{\sqrt{hm}},\qquad
 \mathcal R(x)=\frac{n+Px}{D_3(x)}.
$$
The square root is analytic with value one at zero. Thus $X_x(0)=1$
and $X X_x=g/(hm)$. With $ds/d\tau=\sqrt{hm}\,X_x$ the equations become
$$
 \frac{dX}{ds}=Y,\qquad \frac{dY}{ds}=-X-H(X)Y,\qquad
 H(X)=\sqrt{h/m}\,X\mathcal R(x(X)).
$$

Suppose the first odd term of $\mathcal R(x(X))$ is $eX^{2j-1}$.
Then the first even term of $H$ is $d_j X^{2j}$ with
$d_j=\sqrt{h/m}\,e$. Replacing $H$ by its odd part gives a center.
Indeed this system is reversible by $(X,Y)\mapsto(-X,Y)$ with time
reversed. Small trajectories starting on the fixed line reach it
again after a half turn by angular monotonicity. Reflection and time
reversal close the orbits.

For the full system put $X=\rho\cos\theta$, $Y=-\rho\sin\theta$. Then
$$
 \frac{d\rho}{d\theta}=
 \frac{-\rho H(\rho\cos\theta)\sin^2\theta}
 {1-H(\rho\cos\theta)\cos\theta\sin\theta}.
$$
At the same radius the right side differs from the center equation by
$-d_j\rho^{2j+1}\cos^{2j}\theta\sin^2\theta+O(\rho^{2j+2})$.
Both solutions with initial radius $\epsilon$ stay
$\epsilon+O(\epsilon^2)$ over one turn. The radial derivative of the
center right side is $O(\epsilon)$, so variation of constants for the
difference contributes a factor $1+O(\epsilon)$ to the leading
integrand. The return displacement is therefore
$$
 -d_j\epsilon^{2j+1}\int_0^{2\pi}\cos^{2j}\theta\sin^2\theta\,d\theta
 +O(\epsilon^{2j+2}).
$$
The integral is positive. Thus $j$ is precisely the weak-focus order,
independently of focus-value normalization.

## Exact elimination

Through degree five in $x$, subtract the even powers of $X$ by writing
$$
 \mathcal R(x)=n+K_2G(x)+K_4G(x)^2+
 E_1 x+E_3 x^3+E_5 x^5+O(x^6).
$$
This triangular decomposition is unique since $G=x^2+O(x^3)$.
The first nonzero $E_i$ equals the first nonzero odd coefficient in $X$,
as $x=X+O(X^2)$. The needed expansion is
$$
 G=x^2+\frac{2(u-1)}3x^3+\frac{v-u+1}2x^4+
 \frac{2(w-v+u-1)}5x^5+O(x^6).
$$

First $E_1=P-un$. If it vanishes then $P=nu$ and $c=n(u-1)$.
Consequently $n\ne0$ and
$$
 u(u-1)=Pc/n^2>0 .
$$
When $P=nu$ the quadratic coefficient is $K_2=-nv$ and
$K_4=n(-u^2v+uw+v^2)+nv(v-u+1)/2$. Comparing odd coefficients gives
$$
 E_3=n\left(\frac{5u-2}{3}v-w\right),
$$
$$
 E_5-\frac{35u^2-20u-36v}{15}E_3
 =-\frac{2}{45}nv(u-1)\bigl(35u(u-1)+6\bigr).
$$
If $E_3=0$, then $v\ne0$ because $w=ta>0$. All factors on the right
are now nonzero, with the last factor strictly greater than six.
Hence $E_5\ne0$. This excludes simultaneous vanishing of the first
three focus values throughout the admissible region.

## Sharpness and unfolding

Take
$$
 (b,d,k,\delta,\mu,\alpha,\beta)=
 \left(\frac{36654}{845},\frac{41}{65},\frac{4693}{26010},
 \frac{24}{65},\frac{140}{13},\frac5{1734},-\frac{262}{2601}\right).
$$
Here $4\alpha>\beta^2$ and the equilibrium is $(57,1,140/13)$.
The reduced parameters are
$$
 (h,\lambda,p,t,a)=\left(5,\frac{57}5,\frac2{19},\frac3{95},
 \frac{15}{4693}\right).
$$
The trace vanishes, $m>0$, $E_1=E_3=0$ and
$E_5=54891504/993844236125$.

For a local family fix $J=d+\delta=1$ and fix $p,t$ at these values.
Vary $h,\lambda,a$ independently. To realize the parameters use
$$
 c=1+p+a,\quad r=h+\lambda ha/t,\quad
 d=\lambda-r,\quad \delta=1-d,\quad \mu=r,\quad
 k=1/(hc),\quad \alpha=a/c,\quad\beta=-(p+2a)/c,\quad
 b=d(1+r+\lambda h).
$$
This keeps the equilibrium at $(\lambda h,1,r)$ and all strict
inequalities persist locally. The trace condition and the two successive
vanishing conditions can be written
$$
 T=1+h(1-\lambda p),\qquad
 U=(1-u)P+uc,\qquad V=(5u-2)v/3-w .
$$
Here $U=E_1$ on $T=0$, and $V=E_3/n$ on $T=U=0$.
Their Jacobian in $(h,\lambda,a)$ is upper triangular with nonzero
diagonal $1-\lambda p,\ 2a(1-u),\ (5u-2)/3-t$.
They are local coordinates.

To see the three cycles directly, start with the sign of the
displacement at a sufficiently small positive radius at the example.
Change $V$ slightly with $T=U=0$, keeping that sign at the chosen
radius and choosing the opposite sign near zero through the quintic
coefficient. Select a smaller radius with this new sign. Next change
$U$ with $T=0$ to reverse the innermost sign through the cubic term,
preserving both earlier signs. Select a still smaller radius there.
Finally change $T$ to reverse the innermost sign through the linear
term, preserving all three earlier signs. Indeed the linear return
multiplier is $\exp(-\pi T/\omega)$ for imaginary part $\omega>0$
of the planar eigenvalues in $\tau$ time. The three sign changes give three isolated
cycles, arbitrarily close to the equilibrium.

For the matching local upper bound, the return displacement extends
analytically to signed radii for nearby parameters, using polar
coordinates centered at the continuing equilibrium with angular speed
bounded away from zero. At an order $j$ focus its derivative of order
$2j+1$ at the origin is nonzero and stays nonzero locally. Rolle's
theorem gives at most $2j+1$ distinct zeros there. The origin supplies
one, and each cycle gives two, one on each half of the section line.
Indeed angular monotonicity and the winding number of a simple closed
orbit give a single turn per period. Thus at most $j$ cycles shrink
to such a focus. The bound concerns local weak-focus cyclicity, with
no assertion about distant cycles.

## Reproduction

Run `python3 -I run.py` with the Python standard library. The checker
performs both series divisions, integration and even-term elimination
over sparse polynomials with exact rational coefficients. It checks
the identities above, then recomputes the example and the three
Jacobian pivots with fractions. The two endpoints are the attained
order and the universal upper bound. The output is a single JSON
line matching `claim.json`. The exclusion branch needs no interval
root search because the polynomial identities rule out every candidate.

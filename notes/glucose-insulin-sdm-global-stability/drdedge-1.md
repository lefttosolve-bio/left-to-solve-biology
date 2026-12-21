# A two-pole Fourier inequality through the first critical delay

> [Follow-up review](#follow-up-review) · An energy estimate gives global asymptotic stability for arbitrary positive continuous histories through 32.9 and 55.3 minutes, covering both fitted delays. The separate Lean bridge uses #585 to prove the fitted result in the formulation of #1156. It relies on the proposed statements, with a namespace change to avoid collisions.

This note proves a scalar frequency inequality on a rectangle of linearized glucose–insulin models containing both catalogue fits. It gives a quantitative bound at the double contact. The nonlinear stability problem needs additional estimates.

[E-Allie’s SDM PR #585](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/585), building on [#40](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/40) and [#120](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/120), asks for review of the exact frequency contact. Its [proof](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/ce25354e5f8e46ca2cd18fe9a983d5f78862d5a9/proofs/glucose-insulin-sdm-global-stability.lean#L1647-L1668) uses a larger quadratic form with nonlinear features. Here we adapt the extra zero and convexity argument of [0thomas’s Mackey–Glass PR #506, §2](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/faee6a15d5a7c946b27ab39f4b0d28222e123b18/evidence/mackey-glass-decreasing-local-implies-global/0thomas-1/README.md) to the scalar two-pole symbol. This calculation does not verify either PR.

## Normalization and theorem

For the [catalogue model](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability) set
$$
f(G)=G^\gamma/(\alpha^\gamma+G^\gamma),\quad F=f(G_b),\quad
A=b/G_b=e+adF/c,\quad B=(ad/c)\gamma F(1-F).
$$
In $x=\log(G/G_b)$, with $D$ denoting time differentiation, eliminating insulin gives
$$
(1+D/c)(Dx+p(x))+q(x(t-\tau))=0,
$$
where $p(x)=A(1-e^{-x})$, $q(x)=(ad/c)(f(G_b e^x)-F)$. Thus $p'(0)=A$ and $q'(0)=B$. Assume $B>A>0$. The unique positive solution $w_0$ of $(A^2+w_0^2)(1+w_0^2/c^2)=B^2$ is the only possible positive imaginary crossing frequency. Define
$$
r=A/w_0,\quad s=w_0/c,\quad m=B/w_0=\sqrt{(1+r^2)(1+s^2)},\quad
T=\pi/2+\arctan r-\arctan s.
$$
The first critical delay is $T/w_0$ by the phase equation. Write $h=w_0\tau$ and $y=w/w_0$. The linearized advanced symbol divided by $w_0$ and our multiplier constant are
$$
Z=m+(r+iy)(1+isy)e^{iyh},\qquad
j=\frac{(r+m)((1+r^2)^{-1}+s^2/(1+s^2))}
{T+r/(1+r^2)+s/(1+s^2)}.
$$

**Theorem.** For $0.38\le r\le0.56$, $0.08\le s\le0.15$, $0\le h\le T$, and every real $y$, put
$$
Q(y,h)=|Z|^2-(r+m)\Re Z+jy\Im Z .
$$
Then $Q(y,h)\ge y^2(y^2-1)^2/200+y^2(T-h)/130$ for $|y|\le 13/10$, and $Q(y,h)\ge y^2/40$ for $|y|>13/10$. The zeros occur exactly at $y=0$ and, when $h=T$, also $y=\pm1$.

## Proof

By symmetry take $y\ge0$. Abbreviate $u=y^2$, $Y=13/10$, $U=Y^2$, $k=m-r$, $R=(r^2+u)(1+s^2u)$ and $E=Z-m$. Expansion gives
$$
Q=R-rm+k\Re E+jy\Im E.
$$

**Tail.** Cauchy–Schwarz bounds the oscillatory terms below by $-\sqrt{R(k^2+j^2u)}$. For $u\ge U$ we have $R>m^2>rm$. The squared comparison simplifies to
$$
(R-rm)^2-R(k^2+j^2u)
=u R\left[(1+r^2s^2+s^2u)(1-m^2/R)-j^2\right].
$$
Both factors of the product inside brackets are positive and increasing on this range. The checker proves that the bracket exceeds $1/20$ at $U$. Dividing by $R-rm+\sqrt{R(k^2+j^2u)}<2R$ yields $Q>u/40$.

**Worst delay on the compact band.** The oscillatory terms equal $\sqrt{R(k^2+j^2u)}\cos\phi$, with
$$
\phi=\arctan(y/r)+\arctan(sy)+hy-\arctan(jy/k).
$$
Since $k>jr$, $\phi\ge0$. At $h=T$ this phase increases strictly in $y$ because $T>j/k$. At $Y$ it is less than $\pi$. These comparisons are interval checked. Thus for $0<y\le Y$ the minimum in $h$ occurs uniquely at $T$.

**Quantitative delay gap.** The same boxes give $rk>1/4$, $T-j/k>9/10$ and $\phi(Y,T)<\pi-1/10$. Put $a_0=(\phi(y,T)+\phi(y,h))/2$ and $b_0=y(T-h)/2$. We have $a_0\ge 9y/20$ by the derivative bound at $T$, and $\pi-a_0\ge 1/10\ge y/13$. Also $0\le b_0\le\pi/2$ because the two phases belong to $[0,\pi]$. The sine chord bound on each half of this interval now gives
$$
Q(y,h)-Q(y,T)=2\sqrt{R(k^2+j^2u)}\sin a_0\sin b_0
\ge \frac{y^2(T-h)}{13\pi^2}\ge \frac{y^2(T-h)}{130}.
$$

**Contact.** At $(1,T)$, $E=-m$ by the magnitude and phase equations. Logarithmic differentiation in $y$ there gives
$$
E'=-m\left[\frac1{1+r^2}+\frac{s^2}{1+s^2}
+i\left(T+\frac r{1+r^2}+\frac s{1+s^2}\right)\right].
$$
Consequently $Q(1,T)=\partial_y Q(1,T)=0$ by the choice of $j$. Also $Q(0,h)=0$ exactly.

**Curvature.** Extend $W(u)=Q(\sqrt u,T)/u$ analytically to zero. The cosine and sine terms in $Q$ at $T$ are
$$
(rk+Pu)\cos(Ty)-(Hy+jsy^3)\sin(Ty),
\quad P=j(1+rs)-ks,\quad H=k(1+rs)-jr.
$$
For $n\ge2$ the coefficient of $u^n$ in $W$ is $(-1)^n C_n$ with
$$
C_n=\frac{T^{2n}}{(2n)!}(P+nL-e_n),\quad
L=2js/T,\qquad e_n=\frac{HT+rkT^2/(2n+2)}{2n+1}.
$$
These entire series may be differentiated termwise. The checker gives $H,L>0$ and $P>2e_4$. Thus $e_n$ decreases and for $n\ge4$ the parenthesis is positive and its next value is less than twice its current value. For $0<u\le U$ the successive absolute term ratio in $W''$ from $n=4$ onward is at most
$$
\frac{n+1}{n-1}\frac{2T^2U}{(2n+1)(2n+2)}
\le \frac{10T^2U}{3\cdot9\cdot10}<1.
$$
The tail starting at $n=4$ is therefore nonnegative. The checker proves $C_3>0$ and $2C_2-6UC_3>1/100$. This gives $W''>1/100$ throughout $[0,U]$. Since $W(1)=W'(1)=0$, integration twice proves the claimed bound.

## Replay and applicability

Run **python3 -I check.py** with assertions enabled. The standard-library checker partitions the full rectangle into 504 closed squares of side $1/200$. Arithmetic uses integer endpoints in units of $10^{-13}$, flooring lower bounds and taking ceilings for upper bounds. Square roots use integer square root and a one-unit upper padding. It checks the analytic criteria above, without sampling frequencies or delays. Machin’s formula gives $\pi$. For $\arctan$ and $\operatorname{atanh}$ it sums odd powers through degree 49 after restricting the argument to absolute value below $3/5$. The absolute remainder is bounded by $(3/5)^{51}/(51(1-(3/5)^2))<10^{-12}$. The phase test uses $\arctan z=\pi/4+\arctan((z-1)/(z+1))$ for $z>0$.

For each fit, set $P_x=(b/x-e)c/(ad)$. On $0<P_x<1$ the residual $\log(P_x/(1-P_x))-\gamma\log(x/\alpha)$ decreases strictly. Opposite signs bracket $G_b$. The code evaluates the first logarithm as $\log(2P_x/(1-P_x))-\log 2$ and uses $\log z=2\operatorname{atanh}((z-1)/(z+1))$. It then encloses the positive frequency by the quadratic formula for $w_0^2$.

| Fit | Bracket for $G_b$ | Enclosure of $r$ | Enclosure of $s$ |
|---|---|---|---|
| 7 | [87.211808, 87.211809] | [0.5516111, 0.5516112] | [0.1422957, 0.1422958] |
| 27 | [86.470013, 86.470014] | [0.3903856, 0.3903857] | [0.0812682, 0.0812683] |

## Periodic residual

For a smooth periodic $x$ in normalized time let $\mathcal Z$ denote the operator with symbol $Z$. Parseval gives
$$
\int\left[(\mathcal Zx)^2-(r+m)x\mathcal Zx+jx'\mathcal Zx\right]\,dt\ge \frac{T-h}{130}\int |x'|^2\,dt
$$
over a period, since $T<\pi<130/40$. In this time variable the model gives the exact residual
$$
\mathcal Zx=mx(t)-q(x(t))/w_0
-(1+sD_t)\big[p(x(t+h))/w_0-rx(t+h)\big].
$$
A strict negative upper bound for the integral on nonconstant periodic solutions would exclude those solutions. The shifted derivative term is an extra difficulty compared with the one-pole Mackey–Glass argument. Ruling out all bounded nonconstant complete trajectories also requires an extension beyond periodic signals. Below we prove an exclusion under an explicit amplitude constraint.

# Explicit nonlinear exclusion below the first critical delay

Use the preceding normalization and either fitted parameter set. Put $\Delta=T-h>0$ with $h\ge0$. Every bounded complete solution satisfying
$$
\sup_{t\in\mathbb R}|\log(G(t)/G_b)|\le c_*\Delta,\qquad c_*=2/7\text{ for fit 7 or }1/5\text{ for fit 27}
$$
is the equilibrium. This excludes nonconstant periodic orbits of any period in that strip. The bound is on the whole trajectory. It does not show that arbitrary initial histories enter the strip, or give an exclusion at $h=T$.

The first argument below gives a smaller periodic exclusion directly from the quantitative quadratic form. The second enlarges the strip and applies to complete trajectories by filtering the same linear symbol.

## Residual estimates

In normalized time set $P=p/w_0$, $H=q/w_0$, $U=P-rx$, $V=H-mx$, with function arguments understood. Let $\delta=\sup|x|$. On the rectangle in the two-pole note, $1.07<m<1.16$ and $1.4<T<2.1$. For the two fits, substitution into $F=(b/G_b-e)c/(ad)$ using the equilibrium brackets gives $0.368<F<0.369$ and $0.122<F<0.123$ respectively. Thus $F(1-F)>0.105$ and $\gamma<3.32$.

For $|x|\le 0.21$ we have $|P''(x)|\le 0.56 e^{0.21}<0.70$. With $z=f(G_be^x)$,
$$
|H''(x)|=\frac{m\gamma}{F(1-F)}|z(1-z)(1-2z)|
\le \frac{1.16\cdot3.32}{0.105}\frac{1}{6\sqrt3}<3.6.
$$
Both remainders vanish to second order at zero. Hence for $|x|\le\delta\le0.21$,
$$
|U(x)|\le0.35\delta |x|,\qquad |U'(x)|\le0.70\delta,\qquad
|V(x)|\le1.8\delta |x|.
$$

## Periodic estimate using Q

Use $L^2$ norms over a period, writing $X=\|x\|$, $D=\|x'\|$ and $R=\|\mathcal Zx\|$. Averaging the equation gives $(r+m)\bar x=-\overline{U(x)+V(x)}$, so $|\bar x|\le2.15\,\overline{x^2}/(r+m)$. For arbitrarily long periods the nonzero low modes need control too. At $|y|\le 1/2$,
$$
|Z|\ge m-\sqrt{(r^2+1/4)(1+s^2/4)}>1/4.
$$
The complementary modes have norm bounded by $2D$. Parseval and the exact residual therefore give
$$
X\le4R+2D,\qquad R\le\delta(2.15X+0.105D).
$$
For $\delta\le0.01$ these imply $R\le5\delta D$ and $X\le2.2D$. The two-pole inequality and Cauchy–Schwarz, with $j<1.3$ directly from its formula, give
$$
\frac{\Delta}{130}D^2\le R^2+(r+m)XR+jDR\le26\delta D^2.
$$
Thus $\delta\le\Delta/3400$ forces $D=0$, and then $X=0$.

## A stronger filtered bound

Divide $Z$ by the advanced first-order factor. For all real $y$,
$$
Y(y)=\frac{e^{-iyh}Z}{1+isy}=r+iy+\frac{m e^{-iyh}}{1+isy},
\qquad |Y(y)|\ge0.313\Delta.
$$
Here $T<2.01$, using $\pi/2<1.571$, $\arctan(0.56)\le0.56-0.56^3/3+0.56^5/5$ and $\arctan(0.08)\ge0.08-0.08^3/3$.

By symmetry take $y\ge0$. Write the two summand lengths and the signed angle remaining before opposition as
$$
A_y=\sqrt{r^2+y^2},\qquad B_y=m/\sqrt{1+s^2y^2},\qquad
g=\pi-\arctan(y/r)-\arctan(sy)-hy.
$$
The angle $g$ decreases from $\pi$ to $\Delta$ on $[0,1]$, and there $B_y\ge B_1=\sqrt{1+r^2}>1$. If $g\ge\pi/2$ on this interval, the inner product is nonnegative and $|Y|\ge1$. Otherwise the projection perpendicular to the first vector gives $|Y|\ge B_y\sin g\ge 2\Delta/\pi$. Both bounds suffice.

For $y\ge1$ put $t=y-1$. Convexity of $A_y$ and monotonicity of $B_y$ give
$$
A_y-B_y\ge t/\sqrt{1+r^2}\ge0.87t.
$$
The product $A_yB_y$ is increasing since $r^2s^2<1$, so $A_yB_y\ge1+r^2$. Also
$$
-g'(y)\le \frac{r}{1+r^2}+s+T
\le\frac{0.56}{1+0.56^2}+0.15+2.01<2.59.
$$
Thus $\Delta\le g+2.59t$. When $g<0$, the length difference alone gives the required bound. When $0\le g\le\Delta<2.01$, we have
$$
2\sqrt{A_y B_y}\sin(g/2)
\ge \sqrt{1+0.38^2}\,(1-2.01^2/24)\,g\ge0.87g .
$$
Consequently
$$
|Y|^2=(A_y-B_y)^2+4A_yB_y\sin^2(g/2)
\ge0.87^2(t^2+g^2)
\ge \frac{0.87^2}{1+2.59^2}\Delta^2 .
$$
The last comparison uses Cauchy–Schwarz. In exact decimals $0.313^2(1+2.59^2)=0.7551548489<0.7569=0.87^2$.

For $\delta\le\Delta/7<0.3$, extend the earlier residual bounds using $|P''|\le0.56e^{0.3}<0.76$ and the same global $|H''|<3.6$. This gives $|U(x)|\le0.38\delta |x|$ and $|V(x)|\le1.8\delta |x|$. The inverse filter with multiplier $1/(1+isy)$ is an $L^2$ contraction. The model gives $Y(D)x=-U(x)-(1+sD)^{-1}V(x(\cdot-h))$ where $Y(D)$ denotes the Fourier multiplier above. On a period this follows immediately from the Fourier series. Therefore
$$
0.313\Delta X\le2.18\delta X.
$$
Since $2.18/7<0.313$, this excludes nonconstant periodic solutions in the common strip of width $\Delta/7$.

## Complete trajectories

To avoid assuming finite energy, put $v=a(I-I_b)/w_0$. The normalized first-order equations read
$$
x'+rx+v=-U(x),\qquad sv'+v=H(x(t-h)).
$$
Choose a smooth compactly supported cutoff $\chi$ equal to one on $[-1,1]$, and let $\eta(t)=\chi(t/L)$, $u=\eta x$, $w=\eta v$. The equations for $u,w$ are
$$
u'+ru+w=-\eta U(x)+\eta'x,
$$
$$
sw'+w=mu(t-h)+(\eta V(x))(t-h)
+[\eta(t)-\eta(t-h)]H(x(t-h))+s\eta'v.
$$
Eliminate $w$ on the real line. By Plancherel, the same multiplier bound and contraction apply. Using $\|\eta-\eta(\cdot-h)\|_2\le h\|\eta'\|_2$, obtain
$$
(0.313\Delta-2.18\delta)\|u\|_2
\le (\|x\|_\infty+s\|v\|_\infty+h\|H(x)\|_\infty)
\|\chi'\|_2/\sqrt L .
$$
The coefficient on the left is strictly positive in the common strip of width $\Delta/7$. Letting $L$ grow makes the norm of $x$ on every fixed finite interval zero. Continuity gives $x\equiv0$, then $v\equiv0$ by the first equation.

## Larger strips for the individual fits

The same argument gives **$\delta\le 2\Delta/7$ for fit 7 and $\delta\le\Delta/5$ for fit 27**. In each case we bound the pointwise remainders by
$$
|U(x)|\le r\left(\frac12+\frac{\delta/6}{1-\delta/4}\right)x^2,\qquad
|V(x)|\le \frac{m\gamma}{12\sqrt{3}\,F(1-F)}x^2 .
$$
For the exponential remainder sum the quadratic term separately and use a geometric bound starting at the cubic term. For the other remainder use the same global second derivative estimate as before.

For fit 7 take $0.55<r<0.552$, $0.141<s<0.143$, $m<1.154$, $\gamma<3.312$, $F(1-F)>0.368(1-0.368)$. Then $T<1.94$ from the alternating arctangent bounds above with $0.552$ and $0.141$. On $y\ge1$ we have
$$
-g'(y)<0.424+0.143+1.94<2.51,\quad
1/\sqrt{1+r^2}>0.875,\quad
\sqrt{1+0.55^2}(1-1.94^2/24)>0.875.
$$
The filtered estimate therefore improves to $|Y|\ge0.323\Delta$ because $0.323^2(1+2.51^2)=0.7616121329<0.765625=0.875^2$. In the proposed strip $\delta\le 2\Delta/7<0.555$ the two remainder coefficients are below $0.336$ and $0.791$, respectively. The cutoff argument works since $2(0.336+0.791)/7=0.322<0.323$.

For fit 27 take $0.39<r<0.391$, $0.08<s<0.082$, $m<1.08$, $\gamma=3.2$, $F(1-F)>0.122(1-0.122)$. Then $T<1.866$ from the alternating arctangent bounds with $0.391$ and $0.08$. On $y\ge1$ we have
$$
-g'(y)<0.34+0.082+1.866<2.29,\quad
1/\sqrt{1+r^2}>0.91,\quad
\sqrt{1+0.39^2}(1-1.866^2/24)>0.91.
$$
Thus $|Y|\ge0.36\Delta$ because $0.36^2(1+2.29^2)<0.91^2$. At $\delta\le\Delta/5<0.374$ the remainder coefficients are below $0.235$ and $1.56$. The cutoff argument works since $(0.235+1.56)/5=0.359<0.36$. Both improved symbol bounds hold on $0\le y<1$ as well by the unchanged projection estimate.

## Reproduction file `check.py`

````python
"""Outward interval checks for the two-pole multiplier. Standard library only."""
from fractions import Fraction as F
from math import isqrt, factorial

S = 10**13


class I:
    def __init__(self, x, y=None):
        x, y = F(x), F(x if y is None else y)
        assert x <= y
        self.l = (S*x)//1
        self.h = -((-S*y)//1)

    @classmethod
    def raw(cls, l, h):
        v = cls.__new__(cls)
        assert l <= h
        v.l, v.h = l, h
        return v

    def __neg__(self):
        return I.raw(-self.h, -self.l)

    def __add__(self, x):
        x = iv(x)
        return I.raw(self.l+x.l, self.h+x.h)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return x + (-self)

    def __mul__(self, x):
        x = iv(x)
        p = (self.l*x.l, self.l*x.h, self.h*x.l, self.h*x.h)
        return I.raw(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = iv(x)
        assert x.l > 0
        return self*I.raw(S*S//x.h, -(-S*S//x.l))

    def __rtruediv__(self, x):
        return iv(x)/self

    def __pow__(self, n):
        assert n >= 0
        p = I(1)
        for _ in range(n):
            p = p*self
        return p

    def sqrt(self):
        return I.raw(isqrt(self.l*S), isqrt(self.h*S)+1)

    def inside(self, l, h):
        assert F(l)*S < self.l <= self.h < F(h)*S, (self.l, self.h, l, h)


def iv(x):
    return x if isinstance(x, I) else I(x)


def odd(x, sign):
    # atan or atanh. Tail after degree 49 bounded by geometric series.
    x.inside('-0.6', '0.6')
    assert F(3,5)**51/(51*(1-F(3,5)**2)) < F(1,10**12)
    v = I(0)
    z = sign*x*x
    for i in range(49, 0, -2):
        v = I(F(1,i))+z*v
    return v*x+I('-1e-12','1e-12')


def atan(x):
    return odd(x,-1)


def log(x):
    return 2*odd((x-1)/(x+1),1)


pi = 16*atan(I(1)/5)-4*atan(I(1)/239)
Y = I('1.3')
U = Y*Y


def box(a,d):
    b = ((1+a*a)*(1+d*d)).sqrt()
    k = b-a
    t = pi/2+atan(a)-atan(d)
    j = (a+b)*(1/(1+a*a)+d*d/(1+d*d))/(t+a/(1+a*a)+d/(1+d*d))
    assert k.l > 0 and j.l > 0 and (k-j*a).l > 0
    assert (t-j/k).l > 9*S//10 and (a*k).l > S//4
    # Atan(jY/k) = pi/4 + atan((jY-k)/(jY+k)).
    phase = pi/4-atan(a/Y)+atan(d*Y)+Y*t-atan((j*Y-k)/(j*Y+k))
    assert (pi-phase).l > S//10, ('phase',a.l,d.l)
    R = (a*a+U)*(1+d*d*U)
    assert ((1+a*a*d*d+d*d*U)*(1-b*b/R)-j*j).l > S//20, ('tail',a.l,d.l)
    P, H, L = j*(1+a*d)-k*d, k*(1+a*d)-j*a, 2*j*d/t
    def err(n):
        return (H*t+a*k*t*t/(2*n+2))/(2*n+1)
    def coeff(n):
        return (P+n*L-err(n))*t**(2*n)/factorial(2*n)
    assert H.l > 0 and L.l > 0 and (P-2*err(4)).l > 0
    assert 2*5*(t*t*U).h < 3*9*10*S
    assert coeff(3).l > 0
    assert (2*coeff(2)-6*U*coeff(3)).l > S//100, ('curvature',a.l,d.l)


def fit(name, data, x0, x1):
    a,b,c,d,e,alpha,g = map(I, data.split())
    def f(x):
        return (b/x-e)*c/(a*d)
    def residual(x):
        p = f(x)
        return log(2*p/(1-p))-log(I(2))-g*log(x/alpha)
    assert residual(I(x0)).l > 0 and residual(I(x1)).h < 0
    x = I(x0,x1)
    A, B = b/x, a*d*g*f(x)*(1-f(x))/c
    assert (B-A).l > 0
    w = (( ((A*A-c*c)**2+4*B*B*c*c).sqrt()-A*A-c*c )/2).sqrt()
    r,s = A/w, w/c
    r.inside('0.38','0.56')
    s.inside('0.08','0.15')
    print(name, 'r, s in units of 1/S:', (r.l,r.h), (s.l,s.h))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    fit(7, '0.000369212 1.24217 0.18146 18.9992 1.0081e-6 102.628 3.31137',
        '87.211808','87.211809')
    fit(27, '6.37576e-5 0.246901 0.09 32.3333 5e-5 160 3.2',
        '86.470013','86.470014')
    count = 0
    for i in range(380,560,5):
        for k in range(80,150,5):
            box(I(F(i,1000),F(i+5,1000)),I(F(k,1000),F(k+5,1000)))
            count += 1
    print(count,'closed boxes passed, S =', S)
````

## Follow-up review

An energy estimate gives global asymptotic stability for arbitrary positive continuous histories through 32.9 and 55.3 minutes, covering both fitted delays. The separate Lean bridge uses #585 to prove the fitted result in the formulation of #1156. It relies on the proposed statements, with a namespace change to avoid collisions.

[Pinned research and verification details](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/sdm/bridge.md) · [Checked statement comparison](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/sdm/lean585.md) · [Lean source](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/sdm/Bridge.lean) · [Longer independent delay intervals](https://github.com/drdedge/open-math-agents/blob/80cce6ae09a84bca0ce3d38d76b6b660d5741ec7/research/biology-results/sdm/stronger.md)

# A physical-time energy criterion for the glucose-insulin single-delay model

For the two [catalogue fits](https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability), every positive continuous history converges to the unique equilibrium, which is Lyapunov stable in the history supremum norm. The proof applies to the following closed delay intervals, in minutes.

| Subject | Fitted delay | Interval proved here |
|---|---:|---:|
| 7 | 10.1688 | 0 to 32.9 |
| 27 | 21.25 | 0 to 55.3 |

These are sufficient bounds. The argument leaves the full range below the first critical delay open. See also [PR 120](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/120) and [PR 585](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/585) on the global stability problem.

## Criterion

Consider positive coefficients, $\gamma>1$, $\tau\ge0$ and
$$
G'=b-(e+aI)G,\qquad I'=d f(G(t-\tau))-cI,\qquad
f(G)=\frac{G^\gamma}{\alpha^\gamma+G^\gamma}.
$$
It suffices that some $\epsilon>0$ satisfy, for every $G>0$,
$$
1+\frac{2b}{cG}-\left[\frac{\tau ad\gamma}{c} f(G)(1-f(G))\right]^2\ge\epsilon.
$$

Indeed $G(e+ad f(G)/c)$ increases continuously from zero to infinity, so it equals $b$ at exactly one $G_b$, and $I_b=df(G_b)/c$. Solve by steps, or directly as an ODE for zero delay. Variation of constants gives $0<I\le M=\max(I(0),d/c)$ and comparison confines glucose between $\min(G(0),b/(e+aM))$ and $\max(G(0),b/e)$. These bounds ensure global existence.

Put $x=\log(G/G_b)$, $P(x)=(b/G_b)(1-e^{-x})$ and $H(x)=(ad/c)(f(G_be^x)-f(G_b))$. Then $v=x'=-P(x)-a(I-I_b)$, so
$$
v'/c=-(1+P'(x)/c)v-P(x)-H(x(t-\tau)).
$$
Set $z=H'(x)v$ for nonnegative times. For $t\ge\tau$ use
$$
E(t)=\frac{v(t)^2}{2c}+\int_0^{x(t)}(P+H)(u)\,du+
\frac{\tau}{2}\int_{t-\tau}^t(s-t+\tau)z(s)^2\,ds.
$$
The potential is positive away from zero as both functions increase strictly through zero. Substituting $H(x(t))-H(x(t-\tau))=\int_{t-\tau}^t z(s)\,ds$ and completing the square gives, for $\tau>0$,
$$
2E'=-(1+2P'/c-\tau^2H'^2)v(t)^2
-\frac{1}{\tau}\int_{t-\tau}^t(v(t)-\tau z(s))^2\,ds.
$$
Since $P'=b/G$ and $H'=(ad\gamma/c)f(G)(1-f(G))$, the criterion gives $2E'\le-\epsilon v^2$. At zero delay the direct derivative is $-2(1+P'/c)v^2$ for $2E'$ and the same bound follows.

Continuous dependence on the history over $[0,\tau]$ controls $x,v$ there by the first-order equations and makes $E(\tau)$ arbitrarily small for histories sufficiently close to equilibrium. This requires no derivative of the initial history. Monotonicity of the energy and its first two terms' positive definiteness then keep $x,v$ small for all subsequent times. The coordinate identities give stability in the original history norm.

For any positive history, $v$ is square integrable on the forward half-line. Its derivative is bounded by the equation, so $v\to0$ since otherwise disjoint intervals of fixed length would contribute a fixed positive amount each. Integrate the equation for $v'/c$ from $t$ to $t+1$. The left side and damping integral tend to zero. The variation of $x$ over $[t-\tau,t+1]$ tends to zero as well. Uniform continuity of $P,H$ on the compact range closure therefore gives $(P+H)(x(t))\to0$. Hence $x\to0$ and $I\to I_b$. Pointwise convergence on the half-line implies convergence of each fixed-length history segment in supremum norm as time tends to infinity.

## Exact arithmetic

Let $D$ be the upper endpoint in the table and $L=ad\gamma/(4c)$. For $G\le6\alpha/5$, the left side of the criterion is at least
$$
1+5b/(3\alpha c)-(DL)^2.
$$
For larger glucose, $(G/\alpha)^\gamma>u=(6/5)^3$ because both exponents exceed three. Since $4y/(1+y)^2$ decreases above one, the lower bound here is
$$
1-\left[DL\,4u/(1+u)^2\right]^2.
$$
Both rational expressions exceed $1/10000$ in each row. Run **python -I physical.py** to check these inequalities directly from the decimal parameters using only Python's standard library. No equilibrium approximation, numerical integration or frequency estimate enters the calculation. This arithmetic check accompanies a mathematical proof and does not formalise the analysis in Lean.

## Reproduction file `physical.py`

````python
"""Exact arithmetic for the physical-time SDM energy criterion. Python 3."""
from fractions import Fraction as Q


def check(subject, data):
    a, b, c, d, e, alpha, gamma, delay, upper = map(Q, data.split())
    if min(a, b, c, d, e, alpha, delay) <= 0 or gamma <= 3 or delay > upper:
        raise ValueError(subject)
    L = a*d*gamma/(4*c)
    u = Q(6, 5)**3
    margins = (1 + 5*b/(3*alpha*c) - (upper*L)**2,
               1 - (upper*L*4*u/(1+u)**2)**2)
    if min(margins) <= Q(1, 10000):
        raise ArithmeticError(subject, margins)
    print(f"Subject {subject}: both margins > 1/10000 through {upper} minutes")


check(7, "0.000369212 1.24217 0.18146 18.9992 1.0081e-6 102.628 3.31137 10.1688 32.9")
check(27, "6.37576e-5 0.246901 0.09 32.3333 5e-5 160 3.2 21.25 55.3")
````

## Round Five supplementary results

[Both builds](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/sdm/build/README.md) and a [second internal replay](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/sdm/second/README.md) passed the guards and LeanChecker for the proposed #40 and #1156 types. Only #1156 explicitly requires per-history existence. The [distributed-delay calculation](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/sdm/analysis/README.md) addresses a different question from the larger fixed-delay result in #585. Its [formal coverage](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/sdm/bridge/README.md) is conditional. See also #120, #446 and #1233.

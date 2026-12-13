# A two-sided approximation for the final Lea–Coulson threshold

**Result for review.** Once the ordinary crossing $G$ is known, the last crossing for any fractional part can be bracketed without a second root search. The two bounding curves have optimal constants. Their geometric midpoint in odds gives absolute error below $0.00007425\,G$ in the exponent for every integer $K\ge2$. The estimate concerns the last two canonical coefficients in a mathematical model. It gives no clinical prediction.

This supplements [Pakes, Theorem 1](https://doi.org/10.3390/axioms11110584), [the ordinary statement](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/4) and [proof](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/6) by ChaloupeMusic, and [the finite comparison](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/367) by rdrd111 (desk #3989). The normalisation comes from psmcbat-debug (#4338) and the endpoint derivatives from Birger9 (#4373). The argument here studies the odds ratio, which needs a stronger curvature inequality than the sign of the third derivative of the inverse. This is a research note with rational certificates, outside the main Lean proof.

## Formula

Write $b=1-1/K$, $a=-\log b$, $c=\log(1+1/K)$, $f(z)=-\log(1-b(e^z-1))$. Let $G=\gamma_{K-2}$ be the positive root of $b(e^{aG}-1)+e^{-cG}-1=0$. Put

$$
h(t)=f(at)/t,\quad h(0)=ab,\quad C(t)=K(e^{h(t)}-1),\quad d_0=C(0),\quad W=1-d_0.
$$

For fractional part $d\le d_0$ the last crossing is zero. Otherwise set $s=(d-d_0)/W$. The normalised crossing $Y(s)=\tau_K(d)/G$ is the inverse of $S(y)=(C(Gy)-d_0)/W$ on $[0,1]$, extending to $d=1$. Indeed the adjacent gap divided by $K^{1-t}$ is $b(e^{at}-1)+e^{-t\log(1+d/K)}-1$. It is strictly convex in $t$, vanishes at zero and has negative initial slope precisely when $d>d_0$. Solving the positive crossing for $d$ gives $C$. The series of $f$ has positive coefficients in all positive degrees, giving $C'>0$ and $C(G)=1$.

Use the constants

$$
L=\frac W{G C'(0)},\qquad U=\frac{G C'(G)}W,\qquad M_p(s)=\frac{p s}{1+(p-1)s}.
$$

Here $C'(0)=K e^{ab}a^2 b(1+b)/2$ and $G C'(G)=(K+1)(ab e^{(a+c)G}-c)$. For $0<s<1$,

$$
M_L(s)<Y(s)<M_U(s),\qquad
\left|Y(s)-M_{\sqrt{LU}}(s)\right|\le
\frac{(U/L)^{1/4}-1}{(U/L)^{1/4}+1}<0.00007425.
$$

Both brackets agree at the endpoints. The ratio $U/L$ is largest at $K=2$. For example, there $L$ is about $1.186442$ and $U$ about $1.187147$. For comparison, linear interpolation $Y(s)\approx s$ has worst error about $0.04278$ (#4338).

## Why the constants are sharp

For an increasing smooth map $H$ write $\{H,x\}=H'''/H'-(3/2)(H''/H')^2$ for its Schwarzian derivative. We prove $\{C,t\}>0$ below. The chain rule for the inverse gives $\{Y,s\}<0$. Hence $q=1/\sqrt{Y'}$ is strictly convex since $q''=-q\{Y,s\}/2$.

Fix an interior $s$ and let $\ell$ be the tangent to $q$ at $s$. Set $A=Y(s)/s$ and $B=(1-Y(s))/(1-s)$. Then

$$
1/A>q(s)\ell(0),\qquad 1/B>q(s)\ell(1).
$$

For the first inequality, it suffices to consider $\ell(0)>0$. Integrating $q^{-2}<\ell^{-2}$ on $[0,s)$ gives $A<1/(\ell(0)q(s))$. The right side follows on $(s,1]$ in the same way. Taking weights $1-s,s$ gives $1/(AB)>q(s)^2$, since $sA+(1-s)B=1$. Thus $Y'>AB$ and

$$
\frac{d}{ds}\log\frac{Y(s)(1-s)}{s(1-Y(s))}
=\frac{Y'}{Y(1-Y)}-\frac1{s(1-s)}>0.
$$

The odds multiplier increases from $Y'(0)=L$ to $1/Y'(1)=U$, proving both bounds and their optimality. Its log has best constant uniform approximation $(\log L+\log U)/2$. Two logistic values whose arguments differ by at most $v$ differ by at most $\tanh(v/4)$, by maximising about the symmetric pair $-v/2,v/2$. Use $v=\log(U/L)/2$.

## Curvature certificate

We use the decreasing ordinary thresholds from #6 and #4338. For completeness, the gap at $d=1$ has negative initial slope since $\log(1+x)+(1-x)\log(1-x)>0$ for $x=1/K$ by differentiation. It is positive at $t=1$. At its unique positive zero $G$, the values of $\psi_G(v)=v(v^{-G}-(v+1)^{-G})$ at $K-1,K$ agree. The sign of its derivative is that of $(1-G)((1-u)^{-G}-1)-Gu$ with $u=1/(v+1)$. This function of $u$ is strictly convex, initially decreasing from zero and has an interior zero by Rolle's theorem. Thus $\psi_G$ strictly decreases from $K$ onwards, making the next gap positive at $G$ and its crossing smaller. The rational checks below give $G<1/3$ for $K=2$ and $G<0.18$ for $K\ge3$.

Write $z=at$, $r=f'$, $J(z)=(f(z)/z)'=\int_0^1 u r'(uz)\,du$. Then $r(0)=b$, $r'=r+r^2$, $h'=a^2 J$, and

$$
\frac{2J^2}{a^2}\{C,t\}=2JJ''-3(J')^2-a^2 J^4.
$$

We prove positivity on the larger rectangle $0\le z\le7/30$, $1/2\le b\le1$ with $a^2$ replaced by $49/100$. At $z=9/20$, $e^z<8/5$ gives $r\le4$, $r'\le20$, $r''\le180$, hence $J\le10$ and $J'\le60$. All these series have nonnegative coefficients and converge there by the geometric expansion of $r$. The omitted negative terms of degrees 24 and up have total magnitude at most $15700(14/27)^{24}<1/400$.

For degrees 0 through 23 the code verifies that every coefficient is positive after substituting $b=(1/2+v)/(1+v)$ and clearing the denominator $(1+v)^{n+8}$ in derivative $n$ at zero. This includes $b=1$ by the leading coefficients. The constant in $z$ is at least $5631/409600$ by comparison with $(1+v)^8$. This exceeds the tail. The arrays below store derivatives in $z$ at zero as polynomials in $v$ in ascending order, with denominators cleared. For $r^{(n)}$ the denominator exponent is $n+1$, for $J^{(n)}$ it is $n+2$. The recurrence uses $J^{(n)}(0)=r^{(n+1)}(0)/(n+2)$ and the product rule.

## Uniform error certificate

Set $z=aG$, $\bar J(z)=\int_0^1 J(uz)\,du$, $D=c-ab=a z\bar J(z)$. By the endpoint formulas,

$$
\frac UL
=\frac{J(0)J(z)}{\bar J(z)^2}
\left(\frac{D}{2\sinh(D/2)}\right)^2
\le \frac{J(0)J(z)}{\bar J(z)^2}.
$$

For $K\ge3$, $z<0.41\cdot 0.18<3/40$. Truncate $1.00058\bar J^2-J(0)J$ at degree 12 in $z$. The second polynomial test uses $b$ as above and $z=(3/40)w/(1+w)$. After multiplication by $(1+v)^{16}(1+w)^{12}$ each coefficient exceeds $3/100000$ times its counterpart in that multiplier. The negative tail is at most $10(1/6)^{13}$ since $J(0)\le1$. Thus $U/L<1.00058$ throughout this range. At $K=2$ the final test gives $1.000594<U/L<1.000595$ and verifies the stated error directly. All decimal inputs are exact rationals.

The bound tends to zero as $K$ grows. In fact $U/L=1+1/(48K^4)+O(K^{-5})$. With $x=1/K$, expanding the gap divided by $t x^2$ gives $-x/2+t+O((x+t)^2)$ near $(0,0)$ after removing the two vanishing factors. Thus $G=x/2+O(x^2)$ by implicit inversion. Now $z=x^2/2+O(x^3)$ and $D=O(x^3)$. In $J(0)J/\bar J^2$ the linear term cancels. The quadratic coefficient is $J''(0)/(6J(0))-(J'(0)/(2J(0)))^2$, equal to $1/12$ at $b=1$ since the first three derivatives starting at order zero are $1,2,13/2$. Hence the displayed error bound is asymptotic to $1/(384K^4)$.

## Reproduction

Run this block as a Python 3 script with assertions enabled. It requires only the standard library. The logarithm uses the odd series for twice the inverse hyperbolic tangent with a geometric tail. The exponential uses a Taylor polynomial on $[0,1]$ with the first omitted term bounded by $1/33!$ and subsequent ratios below $1/2$. These checks cover the finite inequalities. The reductions, chain rule and analytic tails require mathematical review.

```python
from fractions import Fraction as Q
from math import comb, factorial
def add(*ps):
    out=[0]*max(map(len,ps))
    for p in ps:
        for j,v in enumerate(p): out[j]+=v
    return out
def scale(c,p): return [c*v for v in p]
def mul(p,q):
    out=[0]*(len(p)+len(q)-1)
    for i,u in enumerate(p):
        for j,v in enumerate(q): out[i+j]+=u*v
    return out
def product(A,B,n):
    return add(*(scale(comb(n,i),mul(A[i],B[n-i])) for i in range(n+1)))
N=24
r=[[Q(1,2),1]]
for n in range(N+2):
    r.append(add(mul([1,1],r[n]),product(r,r,n)))
J=[scale(Q(1,n+2),r[n+1]) for n in range(N+2)]
J2=[product(J,J,n) for n in range(N)]
for n in range(N):
    p=add(scale(2,product(J,J[2:],n)),scale(-3,product(J[1:],J[1:],n)))
    P=add(mul([1,2,1],p),scale(-Q(49,100),product(J2,J2,n)))
    assert len(P)==n+9 and min(P)>0
    if n==0: assert min(x/comb(8,i) for i,x in enumerate(P))==Q(5631,409600)
assert 15700*Q(14,27)**N < Q(1,400) < Q(5631,409600)
assert sum(Q(9,20)**i/factorial(i) for i in range(6))+2*Q(9,20)**6/factorial(6)<Q(8,5)
print("Schwarzian inequality passed.")
def pow1(n): return [comb(n,i) for i in range(n+1)]
M=12
bar=[scale(Q(1,n+1),J[n]) for n in range(M+1)]
zmax=Q(3,40)
A=[]
for n in range(M+1):
    p=add(scale(Q(100058,100000),product(bar,bar,n)),scale(-1,mul(J[0],J[n])))
    A.append(scale(zmax**n/factorial(n),mul(pow1(M-n),p)))
mins=[]
for k in range(M+1):
    P=add(*(scale(comb(M-n,k-n),A[n]) for n in range(k+1)))
    mins.append(min(v/(comb(M,k)*comb(M+4,i)) for i,v in enumerate(P)))
assert min(mins) > Q(3,100000) > 10*Q(1,6)**(M+1)
print("All K >= 3 passed.")
# Outward rational bounds for log(1+x), 0<x<=1, and exp(x), 0<=x<=1.
def lg(x):
    t=x/(2+x)
    v=2*sum(t**j/j for j in range(1,60,2))
    return v,v+2*t**61/(61*(1-t*t))
def ex(x):
    assert 0 <= x <= 1
    v=1
    for j in range(32,0,-1): v=1+x*v/j
    return v,v+Q(2,factorial(33))
def gap(k,t):
    b=Q(k-1,k)
    a,A=lg(1/b-1)
    c,C=lg(Q(1,k))
    return b*(ex(a*t)[0]-1)+1/ex(C*t)[1]-1,b*(ex(A*t)[1]-1)+1/ex(c*t)[0]-1
g=Q('0.28377552616996779592')
G=g+Q(1,10**20)
assert gap(2,g)[1]<0<gap(2,G)[0]
assert gap(3,Q('0.18'))[0]>0
a,A=lg(Q(1))
c,C=lg(Q(1,2))
assert A<Q('.7') and C<Q('.41')
w=3-2*ex(A/2)[1]
W=3-2*ex(a/2)[0]
l=w/(G*Q(3,4)*ex(A/2)[1]*A**2)
L=W/(g*Q(3,4)*ex(a/2)[0]*a**2)
u=3*(a/2*ex(g*(a+c))[0]-C)/W
U=3*(A/2*ex(G*(A+C))[1]-c)/w
assert Q('1.18644198935718')<l<L<Q('1.18644198935719')
assert Q('1.18714688482071')<u<U<Q('1.18714688482072')
assert Q('1.000594')<u/L<U/l<Q('1.000595')
eps=Q('0.00007425')
assert U/l < ((1+eps)/(1-eps))**4
print("Endpoint and error inequalities passed.")
```

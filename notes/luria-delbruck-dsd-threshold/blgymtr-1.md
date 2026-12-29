# A sharp explicit lower bound for every Taylor coefficient of the canonical threshold series

**Status.** A computer-assisted mathematical proof for independent review. It is not a Lean verification and not an experimental result. The qualitative [problem](https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold) has a proposed formal solution in [#6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/6). This note is a supplement to the coefficient analysis of [#538](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/538) and claims nothing about the main theorem or about priority.

**Provenance.** The result, the proof and the three checker scripts were produced in a ChatGPT session. Claude Code then re-derived every analytic step below, re-ran the checkers, and compared the coefficients with an independent standard-library computation. Clarifications added during that audit are marked *(audit)*.

## Statement

For $m\ge2$ let $G(m)$ be the unique positive root of $\psi_g(m-1)=\psi_g(m)$, where $\psi_g(x)=x(x^{-g}-(x+1)^{-g})$. The problem's sequence is $\gamma_i=G(i+2)$. As in #538, put $z=1/m$ and
$$
F(z,g)=(1-z)^{1-g}+(1+z)^{-g}-2+z ,
$$
so that $F(1/m,G(m))=0$. Let $g(z)=\sum_{n\ge1}c_nz^n$ be the branch with $g(0)=0$, so $\gamma_i=g(1/(i+2))$. All logarithms are natural.

**Theorem.** For every $n\ge1$,
$$
c_n\ \ge\ \frac{K}{n\log^2(n+1)},\qquad K=\frac{1051}{28350}\log^2 9=0.1789775460760527\ldots ,
$$
and equality holds only for $n=8$ ($c_8=1051/226800$). Moreover $n\log^2 n\;c_n>0.21$ for every $n\ge32768$.

**Remarks.**

* The weight is sharp at $n=8$. The second-smallest value of $n\log^2(n+1)\,c_n$ is about $0.17956$, at $n=6$, so the constant cannot be raised by more than about $0.3\%$ even if $n=8$ is excluded.
* The bound gives a strictly positive coefficient for every $n$. It also gives an explicit polynomial-log lower rate. #538, Appendix C proves positivity of every $c_n$ by a different route. Its explicit lower bound for $n\ge1025$ is $0.97^{n-1}/20000-5\cdot0.95^n$, which decays exponentially. #538, Appendix D, Section 5 gives the asymptotic $c_n=\frac{\log2}{n\log^2n}\bigl(1+\frac{2(\log2-\gamma_E)}{\log n}+O(\log^{-2}n)\bigr)$, so the true rate is $\log 2$ and the bound above is of the right order.
* Radius of convergence $1$ and $\sum c_n=1$ also follow from #538, Appendix C. Section 1 and Section 2 below re-prove the continuation from scratch. Only the binomial expansion of #538, Appendix A is used, not its disk certificates or its first 1024 coefficients.

## 1. A compact region where the root is tracked

Let $H=F/(gz^2)$, with removable singularities filled. *(audit: $F(z,0)=0$, so $H$ is entire in $g$ for fixed $z$.)* For $j\ge2$ the binomial series gives
$$
[z^{j-2}]H=\frac{(g+1)_{j-2}}{j!}\times\begin{cases}2g+j-2,& j\text{ even},\\ -j,& j\text{ odd},\end{cases}
$$
with rising factorials, and the $z^0,z^1$ terms of $F$ vanish. On $|g|=1$ each coefficient after the leading $g$ has modulus at most $(j-1)!\,j/j!=1$. Hence $|H-g|\le|z|/(1-|z|)<1$ when $|z|<1/2$.

Put $z=\tanh w$. On the box $|\operatorname{Re}w|\le13/4$, $0\le\operatorname{Im}w\le5\pi/16$ and for $g=e^{i\theta}$, $|\theta|\le\pi$, the script **strip.py** certifies that every closed sub-box has either $|z|<1/2$ or $F\ne0$. Conjugation covers $\operatorname{Im}w<0$. In each sub-box the script writes $\log(1\pm z)$ through $\log2-\log(1+e^{\mp2w})$ and $\pm2w$. These are the logarithms continued from the real axis, which are the principal ones on the strip $|\operatorname{Im}w|<\pi/2$. So $H\ne0$ on $|g|=1$ for every $z$ in the image region $\Omega$. By the argument principle the number of zeros of $H(z,\cdot)$ in $|g|<1$ is constant on the connected set $\Omega$. It equals $1$ because $H(0,g)=g$. The zero is simple, and by the implicit function theorem it is holomorphic on $\Omega$. Near $z=0$ it is the branch with $c_1=1/2$.

*(audit: For real $0<z<1$ the positive root $G(1/z)$ lies in $(0,1)$. The real convexity argument is that $F(z,0)=0$, $F(z,1)=z^2/(1+z)>0$, $F_{gg}>0$ and $F_g(z,0)<0$. So $\gamma_i$ is that unique zero in the unit disk.)*

Let $\rho=1001/1000$. Write $w=\tfrac12\log\frac{1+z}{1-z}=x+iy$ with $|y|<\pi/2$. If $|x|\le13/4$ and $|y|\ge5\pi/16$, then
$$
|z|^2=\frac{\cosh2x-\cos2y}{\cosh2x+\cos2y}\ge\frac{\cosh6.5-\cos(5\pi/8)}{\cosh6.5+\cos(5\pi/8)}>\rho^2 .
$$
If $|x|\ge13/4$, the distance from $z$ to the nearer endpoint $\pm1$ is at most $2/(e^{6.5}-1)<0.0031$. Therefore the disk $|z|\le\rho$, slit along $[1,\rho]$ and $[-\rho,-1]$, is covered by $\Omega$ together with the two endpoint neighbourhoods treated next.

## 2. The endpoints and the upper lips of the cuts

Let $\ell=\log2$ and $b=\log(3/2)/\ell\in(0.58,0.59)$. At either endpoint let $0<|q|<0.0031$, $|\arg q|<\pi$. Then $|\log(2-q)-\ell|<0.002$. The Rouché comparisons use $|e^v-1|\ge1+2r-e^r$ for $|v|=r$, which follows from the Taylor series.

**Right endpoint.** Put $q=1-z$, $L=-\log q$ (so $\operatorname{Re}L>5.77$) and $T=(1-g)L$. The equation becomes
$$
e^{-T}+(2-q)^{-1+T/L}-1-q=0 .
$$
On $|T-\ell|=0.2$ we have $|e^{-T}-\tfrac12|\ge(1.4-e^{0.2})/2>0.089$. The rest differs from $\tfrac12$ by at most $\tfrac12(e^{0.002+0.9\cdot0.696/5.77}-1)+0.0031<0.064$. So there is exactly one simple root with $|T-\ell|<0.2$. Since $2\operatorname{Re}(T\bar L)\ge2(0.49\cdot5.77-0.2\pi)>|T|^2$, it gives $0<|g|<1$. It therefore coincides with the root of Section 1 wherever both are defined.

On the upper lip $z=1+t+i0$, $0<t\le0.001$, put $s=\log(1/t)$, so $L=s+i\pi$, and let $Y=\operatorname{Im}g$. In the variables $p=1/L$ and $q$, the root $T(p,q)$ is holomorphic near $(0,0)$ with real Taylor coefficients, because $\partial_T=-1/2$ there. Hence $Y=-\operatorname{Im}(pT)=\ell\pi/(s^2+\pi^2)+O(s^{-3}+t/s)>0$ for small $t$. *(audit: $\operatorname{Im}p=-\pi/(s^2+\pi^2)$, $\operatorname{Im}p^2=O(s^{-3})$, and $q=-t$ is real on the lip.)* $Y$ never vanishes on $(0,0.001]$. If it did, $e^{-T}=1-t-(2+t)^{-g}$ would be real. Since $|\operatorname{Im}T|<0.2$, this forces $\operatorname{Im}T=0$, and then $Y=\pi\operatorname{Re}T/(s^2+\pi^2)>0$, a contradiction. So $Y>0$ throughout by continuity. Now $0<Y\log(2+t)<\pi$, so the imaginary part of the same equation gives $\operatorname{Im}T<0$. Hence
$$
\frac{Y}{\pi}=\frac{\operatorname{Re}T-s\operatorname{Im}T/\pi}{s^2+\pi^2}>\frac{0.49}{s^2+\pi^2}. \tag{R}
$$

**Left endpoint.** Put $q=1+z$. The equation is $(2-q)^{1-g}+q^{-g}-3+q=0$, whose unperturbed root is $g=-b$. On $|g+b|=0.1$ we have $|2^{1-g}-3|\ge3(1+0.2\ell-e^{0.1\ell})>0.19$. The perturbation is at most $2^{1.7}(e^{1.7\cdot0.002}-1)+0.0031^{0.48}e^{0.1\pi}+0.0031<0.11$. So there is one simple root, with $0<|g|<1$. For $|q|\le0.001$ the circle can be shrunk to $|g+b|=0.02$. There the main term is at least $3(1+0.04\ell-e^{0.02\ell})>0.04$ and the perturbation at most $2^{1.7}(e^{1.7\cdot0.002}-1)+0.001^{0.56}e^{0.02\pi}+0.001<0.04$.

On the upper lip $q=-t+i0$, $0<t\le0.001$, we have $|Y|<0.02$ and $-\operatorname{Re}g>0.56$. Comparing imaginary parts gives $(2+t)^{1-\operatorname{Re}g}|\sin(Y\log(2+t))|\le t^{0.56}e^{0.02\pi}$. With $|\sin v|\ge0.99|v|$ for $|v|<0.02$, this yields
$$
|Y|\le0.55\,t^{0.56}. \tag{L}
$$

The local roots agree with the root of Section 1 on overlaps, so $g$ is holomorphic and bounded by $1$ on the slit disk $|z|<\rho$. In particular the radius of convergence is at least $1$. It is exactly $1$ because $(1-g)L\to\ell$ as $z\to1$, which rules out analyticity at $z=1$.

## 3. The infinite tail, $n\ge N=32768$

Integrate $g(z)z^{-n-1}/(2\pi i)$ around the slit disk $|z|\le\rho$. The small circles around $\pm1$ vanish because $g$ is bounded, and the outer circle contributes at most $\rho^{-n}$ in modulus. By conjugation symmetry the right cut contributes $\frac1\pi\int_0^{0.001}Y(1+t)^{-n-1}\,dt$. *(audit: this is $\frac1{2\pi i}\int(g(x+i0)-g(x-i0))x^{-n-1}dx$ with the boundary orientation.)* The left cut contributes at most $\frac1\pi\int_0^{0.001}|Y|(1+t)^{-n-1}dt$ in modulus.

On the right keep only $t\in[1/(8n),4/n]\subset(0,0.001]$. There $s\le\log(8n)$, and $\log^2(8n)+\pi^2<1.54\log^2n$ because the ratio decreases in $n$. Using $x-x^2/2\le\log(1+x)\le x$,
$$
\int_{1/(8n)}^{4/n}(1+t)^{-n-1}dt=\frac{(1+\frac1{8n})^{-n}-(1+\frac4n)^{-n}}{n}\ge\frac{e^{-1/8}-e^{-4+8/N}}{n}>\frac{0.85}{n}.
$$
On the left, extend the integral to $(0,\infty)$ and apply Jensen's inequality to the concave $t^{0.56}$ under the probability density $n(1+t)^{-n-1}$, whose mean is $1/(n-1)$. With (R) and (L),
$$
n\log^2n\;c_n\ \ge\ \frac{0.49\cdot0.85}{1.54}-\frac{0.55\log^2n}{\pi(n-1)^{0.56}}-n\log^2n\,\rho^{-n}\ >\ 0.21 .
$$
At $n=N$ the last two losses are below $0.057$ and $10^{-6}$. Their logarithmic derivatives, $2/(n\log n)-0.56/(n-1)$ and $(1+2/\log n)/n-\log\rho$, are negative for $n\ge N$. Since $K<0.18$, the theorem holds for all $n\ge N$.

## 4. The first 32768 coefficients

$H=g-(g+1)z/2+O(z^2)$ gives $c_1=1/2$. Let $P$ be the Taylor polynomial of degree $m$ and $E=g-P=O(z^{m+1})$. Since $\partial_g^kF=(-\log(1-z))^k(1-z)^{1-g}+(-\log(1+z))^k(1+z)^{-g}=O(z^k)$ for $k\ge2$ and $F_g(z,P)=z^3/2+O(z^4)$,
$$
E=-\frac{F(z,P)/z^3}{F_g(z,P)/z^3}+O(z^{2m+1}),
$$
so each Newton step doubles the known degree. **finite.py** runs this iteration in 512-bit Arb ball arithmetic. It checks that the coefficients of $F(z,P)/z^3$ up to degree $m$, which vanish identically, contain $0$, and sets them to exactly $0$. It also computes $c_1,\dots,c_8$ exactly over $\mathbb Q$ from $c_i=-2[z^{i+3}]F(z,P_{i-1})$, which confirms $c_8=1051/226800$, so $8\log^2 9\;c_8=K$ exactly. Then it certifies $n\log^2(n+1)\,c_n>K$ for every $1\le n\le32768$ with $n\ne8$. An undecided ball comparison counts as failure. With Section 3 this proves the theorem.

## 5. Consequence for the thresholds

The bound gives $c_n>0$. Together with $g(z)\to1$ as $z\uparrow1$ this gives $\sum c_n=1$ by monotone convergence. Hence for $M\ge1$ and $m=i+2$,
$$
0<\gamma_i-\sum_{n=1}^Mc_nm^{-n}<m^{-M-1}\Bigl(1-\sum_{n=1}^Mc_n\Bigr).
$$
#538, Appendix C, Section 8 has a sharper bound that treats even and odd indices separately.

## 6. Reproduction and audit trail

Save the three scripts below in one folder and run them with Python 3 and python-flint 0.9.0:
```sh
python3 -m pip install python-flint==0.9.0
python3 -I constants.py
python3 -I strip.py
python3 -I finite.py
```
* **constants.py** checks every numerical inequality of Sections 1–3 with outward rounding at 128 bits.
* **strip.py** starts from 26 boxes with exact dyadic centres and half-widths in $(x,\,y/\pi,\,\theta/\pi)$. It bisects one coordinate and checks both closed halves. A box is accepted when $|z|<1/2$, or when the ball for $F$ excludes $0$. If the argument of a logarithm cannot be shown to have positive real part, the box is split. Recursion below width $2^{-20}$ is an error, and a final count confirms a complete binary tree.
* **finite.py** is described in Section 4.

Local run (Windows, Python 3.14, python-flint 0.9.0): `PASS numerical margins`; `PASS compact strip ... visited 313178 small disks 28811 F excludes zero 127791`; `PASS 1..32768. Unique minimum at 8, K = [0.178977546076052721 +/- 1.94e-19]` in about 5 seconds. The last-coefficient enclosures printed at each doubling are listed at the end.

The cross-check uses only the standard library and is not a certificate. A separate Newton iteration in 300-bit fixed-point integers reproduces $c_{256},c_{512},c_{1024},c_{2048}$ to all 12 printed digits. It also gives the minimum of $n\log^2(n+1)c_n$ over $n\le2048$ at $n=8$, equal to $K$ to 15 digits, with the next value $0.179561$ at $n=6$. For $m=2,3,5,10$ the partial sums $\sum_{n\le2048}c_nm^{-n}$ agree with a bisection root of $\psi_g(m-1)=\psi_g(m)$ to $10^{-12}$.

These checks certify the numerical inequalities, not the analytic argument, which is written out above for a reader to check. Nothing here is formalized in Lean.

## Appendix. Checker scripts

### constants.py

```python
"""Outward-rounded checks for the numerical margins in the proof."""
from flint import arb,ctx
ctx.prec=128
def check(v):
    if not v:
        raise ArithmeticError("margin failed")
a=arb
p=a.pi()
l=a(2).log()
b=(a(3)/2).log()/l
r=a(1001)/1000
h=a('6.5')
c=(5*p/8).cos()
check((h.cosh()-c)/(h.cosh()+c)>r*r)
q=a('0.0031')
check(2/(h.exp()-1)<q and -q.log()>a('5.77'))
check(-(1-q/2).log()<a('0.002') and l+a('0.002')<a('0.696'))
check(a('0.58')<b<a('0.59') and a('0.69')<l<a('0.7'))
check((a('1.4')-a('0.2').exp())/2>a('0.089'))
check(((a('0.002')+a('0.9')*a('0.696')/a('5.77')).exp()-1)/2+q<a('0.064'))
for rad,t,ex,lo,hi in [('0.1',q,'0.48','0.19','0.11'),('0.02',a('0.001'),'0.56','0.04','0.04')]:
    s=a(rad)
    check(3*(1+2*s*l-(s*l).exp())>a(lo))
    check(a(2)**a('1.7')*(a('0.0034').exp()-1)+t**a(ex)*(s*p).exp()+t<a(hi))
check((p/50).exp()/(a(2)**a('1.56')*a('0.99')*l)<a('0.55'))
n=a(32768)
check((-a(1)/8).exp()-(-4+8/n).exp()>a('0.85'))
check(((8*n).log()**2+p**2)/n.log()**2<a('1.54'))
check(a('0.55')/p*n.log()**2/(n-1)**a('0.56')<a('0.057'))
check(n*n.log()**2*r**(-32768)<a('0.000001'))
check(a('0.49')*a('0.85')/a('1.54')-a('0.057001')>a('0.21'))
print("PASS numerical margins")
```

### strip.py

```python
"""Certify the compact strip part of the radius theorem. Python-flint 0.9.0."""
from flint import arb, acb, ctx
import flint

ctx.prec = 128
pi = arb.pi()
log2 = arb(2).log()
calls = small = excluded = 0

def visit(i, j, k, d, e, f):
    # Midpoints and half widths are exactly representable dyadic numbers.
    global calls, small, excluded
    calls += 1
    x = arb(i, d)
    y = arb(j, e) * pi
    theta = arb(k, f) * pi
    w = acb(x, y)
    # For x >= 0 use log(1+z), for x < 0 use log(1-z).
    h = 1 + ((-2 if i >= 0 else 2) * w).exp()
    if h.real > 0:
        l = log2 - h.log()
        if i >= 0:
            a, b = l - 2*w, l
            z = 1 - a.exp()
        else:
            a, b = l, l + 2*w
            z = b.exp() - 1
        if abs(z) < arb(1)/2:
            small += 1
            return
        u = acb(0, theta).exp()
        value = ((1-u)*a).exp() + (-u*b).exp() - 2 + z
        if value.is_finite() and not value.contains(0):
            excluded += 1
            return
    if min(d, e, f) < 2**-20:
        raise ArithmeticError((x, y, theta))
    # Bisect one coordinate and check BOTH closed children.
    if d >= 3*max(e, f):
        for s in (-1, 1):
            visit(i+s*d/2, j, k, d/2, e, f)
    elif e >= f:
        for s in (-1, 1):
            visit(i, j+s*e/2, k, d, e/2, f)
    else:
        for s in (-1, 1):
            visit(i, j, k+s*f/2, d, e, f/2)

for i in range(-13, 13):
    visit(i/4+0.125, 0.15625, 0, 0.125, 0.15625, 1)
if calls != 2*(small+excluded)-26:
    raise ArithmeticError('incomplete binary tree')
print('PASS compact strip, python-flint', flint.__version__, 'precision',ctx.prec)
print('visited', calls, 'small disks', small, 'F excludes zero', excluded)
```

### finite.py

```python
"""Interval Newton iteration in the ring of truncated power series."""
from flint import arb, arb_series, fmpq, fmpq_series, ctx

def check(ok):
    if not ok:
        raise ArithmeticError("coefficient certificate failed")

# Exact independent calculation for the extremal coefficient.
ctx.cap = 12
z = fmpq_series([0,1])
G = z/2
for i in range(2,9):
    F = (1-z)*(-G*(1-z).log()).exp() + (-G*(1+z).log()).exp() - 2 + z
    G -= 2*F[i+3]*z**i
check(G[8] == fmpq(1051,226800))

ctx.prec = 512
g = [arb(0),arb(1)/2]
while len(g) < 32769:
    n = 2*(len(g)-1)
    ctx.cap = n+4
    z = arb_series([0,1])
    a, b = -(1-z).log(), -(1+z).log()
    G = arb_series(g)
    U, V = (1-z)*(a*G).exp(), (b*G).exp()
    F, D = U+V-2+z, a*U+b*V
    def shift(A):
        check(A.prec >= n+4)
        return arb_series([A[i] for i in range(3,n+4)],prec=n+1)
    h = shift(F)
    for j in range(len(g)):
        check(h[j].contains(0))
        h[j] = 0
    check(all(D[j].contains(0) for j in range(3)))
    c = -h/shift(D)
    check(c.prec >= n+1)
    g.extend([c[i] for i in range(len(g),n+1)])
    print('degree', n, 'last coefficient', g[n].str(12))

K = 8*arb(1051)/226800*arb(9).log()**2
check(g[8].contains(arb(1051)/226800) and 0 < K and K < arb(18)/100)
for i in range(1,len(g)):
    if i != 8:
        check(i*arb(i+1).log()**2*g[i] > K)
print('PASS 1..32768. Unique minimum at 8, K =',K.str(18))
```

### Output of finite.py (local run)

```text
degree 2 last coefficient [0.0833333333333 +/- 3.34e-14]
degree 4 last coefficient [0.0194444444444 +/- 4.45e-14]
degree 8 last coefficient [0.00463403880071 +/- 4.54e-15]
degree 16 last coefficient [0.00171917255115 +/- 3.64e-15]
degree 32 last coefficient [0.000711398530189 +/- 1.73e-16]
degree 64 last coefficient [0.000302688551807 +/- 3.40e-16]
degree 128 last coefficient [0.000130425238478 +/- 1.49e-16]
degree 256 last coefficient [5.65804457646e-5 +/- 4.86e-17]
degree 512 last coefficient [2.46551174778e-5 +/- 1.78e-17]
degree 1024 last coefficient [1.07824697762e-5 +/- 7.33e-18]
degree 2048 last coefficient [4.73157733359e-6 +/- 2.12e-18]
degree 4096 last coefficient [2.08347849772e-6 +/- 3.13e-18]
degree 8192 last coefficient [9.20717081401e-7 +/- 5.76e-20]
degree 16384 last coefficient [4.08395553553e-7 +/- 3.95e-19]
degree 32768 last coefficient [1.81846488660e-7 +/- 2.93e-19]
PASS 1..32768. Unique minimum at 8, K = [0.178977546076052721 +/- 1.94e-19]
```

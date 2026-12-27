# Locating the peak of the Lea–Coulson canonical sequence with one comparison

For $g>0$ set $\psi_g(n)=n(n^{-g}-(n+1)^{-g})$ on positive integers. Put

$$
u=\frac{1}{2g}+\frac16,\qquad a=\max(1,\lfloor u\rfloor).
$$

**Peak rule.** Every maximizing index is either $a$ or $a+1$. Only $a$ maximizes if $u\le a+13/14$. In the remaining cases a single comparison between those two terms suffices. For rational $g$ the maximizer is unique, and the code below finds it using only rational arithmetic.

For example, the two exact inputs $0.2837755261699677$ and $0.2837755261699678$ give peaks at 2 and 1 respectively. The latter decimal is also the commonly quoted rounded first threshold. For $g=1/(2\cdot10^{60})$ the rule gives index $10^{60}$ without scanning the sequence.

This note concerns the full canonical sequence in the [problem](https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold). The probability mass function and the truncated final coefficient in a finite model are separate questions.

## A uniform bound and a spacing law

For $m\ge2$ write $G_m=\gamma_{m-2}$ for the positive solution of $\psi_g(m-1)=\psi_g(m)$. Set $t=1/m$ and $D_m=2m-1/G_m$. Define

$$
d_c(t)=\frac13+\frac5{18}t-\frac{13}{540}t^2+c t^3,
\qquad L=\frac9{125},\quad U=\frac{159}{2000}.
$$

The following strict inequalities hold at **every** index.

$$
d_L(t)<D_m<d_U(t).
$$

Thus the reciprocal threshold has a rational enclosure of width $3/(400m^3)$. Its successive gaps $1/G_{m+1}-1/G_m$ decrease strictly to 2 from above. In particular the thresholds decrease strictly to zero and are strictly log-convex.

### Proof of the enclosure

Divide $\psi_g(m-1)-\psi_g(m)$ by $m^{1-g}$ to get

$$
F(g,t)=(1-t)^{1-g}+(1+t)^{-g}-2+t.
$$

For fixed $0<t\le1/2$ this is strictly convex in $g$, vanishes at zero and has at most one positive zero. We will exhibit a negative and a positive value in that order. It follows that the positive zero exists, with $F<0$ below it for $g>0$ and $F>0$ above it.

Let $H=2F/(g t^2)$. Pair powers $2k$ and $2k+1$ in the absolutely convergent binomial series. The constant and linear terms cancel, giving

$$
H=\sum_{k\ge1}p_k t^{2k-2} B_k,\qquad
p_k=\frac{2\prod_{j=1}^{2k-2}(g+j)}{(2k)!},\qquad
B_k=2g+2k-2-(g+2k-1)t.
$$

Indeed, for $i\ge2$ the coefficient of $t^i$ in $F$ is $g(g+1)\cdots(g+i-2)[g-1+(-1)^i(g+i-1)]/i!$. For $0<g<1$, $p_k\le1/k$. For $k\ge2$ we have $0<B_k<2k$ since $t\le1/2$ and $B_k\ge (2k-3)/2$. Thus the sum $H_N$ of the first $N\ge1$ pairs satisfies

$$
0<H-H_N<\frac{2t^{2N}}{1-t^2}.
$$

For each $c=L,U$ take $R_c=2-t d_c(t)$ and $g_c=t/R_c$. The elementary bounds $1/3<d_c(t)<1/3+1/7$ follow by evaluating the increasing cubics at the endpoints, with equality at $1/3$ only at the excluded endpoint $t=0$. Hence $0<g_L<g_U<1$.

The two polynomials below are strictly positive on $0<t\le1/2$.

$$
P_L=R_L^{15}\big[-(1-t^2)H_8(g_L,t)-2t^{16}\big],\qquad
P_U=R_U^{15}H_8(g_U,t).
$$

Here is a finite certificate. Each summand indexed by $k$ has denominator dividing $R_c^{2k-1}$ up to rational constants. For $P(t)=\sum a_jt^j$ of degree $d$, form

$$
(1+2x)^d P\left(\frac{x}{1+2x}\right)=\sum_i z_i x^i,
\qquad z_i=\sum_{j=0}^i a_j\binom{d-j}{i-j}2^{i-j}.
$$

The code below verifies $z_0=\cdots=z_4=0$ and $z_i>0$ for $5\le i\le d$. The triples of degree, number of positive coefficients and first positive coefficient are

| Polynomial | Degree | Positive coefficients | First positive coefficient |
|---|---:|---:|---:|
| $P_L$ | 77 | 73 | $88064/10125$ |
| $P_U$ | 75 | 71 | $1156096/10125$ |

Positive $x$ covers $0<t<1/2$, and $P(1/2)=z_d/2^d>0$. The tail bound now proves $H(g_L,t)<0<H(g_U,t)$. Thus $g_L<G_m<g_U$, which is the claimed bound on $D_m$.

### Why the gaps shrink

Write $D_m=1/3+A/m-B/m^2+c_m/m^3$, where $A=5/18$, $B=13/540$ and $L<c_m<U$. For $j\ge3$, discard the two positive outer cubic terms in the centered second difference. This gives

$$
D_{j-1}-2D_j+D_{j+1}>
\frac{2}{j(j^2-1)}
\left(A-B\frac{3j^2-1}{j(j^2-1)}-U\frac{j^2-1}{j^2}\right)>0,
$$

since the first ratio is below 2 and $A-2B-U>0$. The successive differences of $D_m$ therefore increase strictly. As $D_m\to1/3$, those differences must be negative and tend to zero. Subtracting them from 2 gives the gap law. Strict concavity and positivity of $1/G_m$ imply strict log-convexity of $G_m$ by the arithmetic–geometric mean inequality.

### Why one comparison suffices

The step from $m-1$ to $m$ rises exactly when $g<G_m$, equivalently when

$$
m<u+(D_m-1/3)/2.
$$

The correction is strictly between 0 and $1/14$. All steps through $a$ rise and all steps to $a+2$ or beyond fall. The step to $m=a+1$ also falls if $u\le a+13/14$. Otherwise compare $2m-1/g$ with the bounds for $D_m$. Only a value strictly between those bounds needs the series test. In that case $g_L<g<g_U$, so the tail bound applies.

### Why rational inputs never tie

Suppose $G_m=p/q$ in lowest terms. The enclosure gives $0<p<q$. Put $X=(1-t)^{1-p/q}$ and $Y=(1+t)^{-p/q}$. Both $q$th powers are rational and $X+Y=2-t$ is rational. Every complex embedding of $\mathbb Q(X,Y)$ preserves the moduli of both terms and their sum. Equality in the triangle inequality forces both images to be positive real, hence unchanged. Thus $X$ is rational. Since $q-p$ and $q$ are coprime, Bézout's identity applied to $X$ and $1-t$ makes $(1-t)^{1/q}$ rational. The coprime integers $m-1,m$ would then both be perfect $q$th powers, impossible for consecutive positive integers with $q\ge2$. This proves irrationality and guarantees termination of the series comparison at every positive rational input.

## Reproduction

Save the block as `verify.py` and run `python3 -I verify.py` with assertions enabled. It uses only the standard library. Polynomial lists are in ascending degree. At the end of iteration $k$, `p` represents $R_c^{2k-2}p_k$, `h` represents $R_c^{2k-1}H_k$ and `power` represents $R_c^{2k-2}$.

```python
from fractions import Fraction as Q
from itertools import zip_longest
from math import comb

lo, hi = Q(9, 125), Q(159, 2000)

def add(a, b):
    return [x+y for x, y in zip_longest(a, b, fillvalue=0)]

def scale(a, s):
    return [x*s for x in a]

def mul(a, b):
    z = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i+j] += x*y
    return z

def shift(a, n):
    return [0]*n + a

def certificate(c):
    r = [2, -Q(1, 3), -Q(5, 18), Q(13, 540), -c]
    def linear(j):                    # t + j R
        return add([0, 1], scale(r, j))
    h, p, power = [0], [1], [1]
    for k in range(1, 9):
        if k > 1:
            for j in (2*k-3, 2*k-2):
                p = scale(mul(p, linear(j)), Q(1, j+2))
                h = mul(h, r)
                power = mul(power, r)
        b = add(add([0, 1], linear(2*k-2)),
                scale(shift(linear(2*k-1), 1), -1))
        h = add(h, shift(mul(p, b), 2*k-2))
    if c == hi:
        return h
    return add(mul(h, [-1, 0, 1]), scale(shift(mul(power, r), 16), -2))

def verify(c, degree, first):
    a = certificate(c)
    assert len(a) == degree+1
    z = [sum(a[j]*comb(degree-j, i-j)*2**(i-j) for j in range(i+1))
         for i in range(degree+1)]
    assert z[:5] == [0]*5 and z[5] == first
    assert all(v > 0 for v in z[5:])
    print(degree, len(z)-5, z[5])

verify(lo, 77, Q(88064, 10125))
verify(hi, 75, Q(1156096, 10125))

def peak(g):
    # g is a strictly positive Fraction. All arithmetic is exact.
    assert isinstance(g, Q) and g > 0
    m = max(1, (1/g + Q(1, 3)) // 2) + 1
    t = Q(1, m)
    w = 2*m - 1/g - (Q(1, 3) + Q(5, 18)*t - Q(13, 540)*t*t)
    if w <= lo*t**3:
        return m
    if w >= hi*t**3:
        return m-1
    assert 0 < g < 1
    h, p, k = 0, 1, 1
    while True:
        h += p*(2*g + 2*k-2 - (g + 2*k-1)*t)
        if h > 0:
            return m-1
        if h + 2*t**(2*k)/(1-t*t) <= 0:
            return m
        p *= t*t*(g+2*k-1)*(g+2*k)/((2*k+1)*(2*k+2))
        k += 1

assert peak(Q(2837755261699677, 10**16)) == 2
assert peak(Q(2837755261699678, 10**16)) == 1
assert peak(Q(1, 2*10**60)) == 10**60
```

## Scope and prior work

[Pakes (2022), §3.1](https://doi.org/10.3390/axioms11110584) gives the underlying sequence. [#4](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/4) and [#6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/6) address the formal statement and proof. The leading asymptotic in the discussion of #6 and the finite-endpoint analysis in [#367](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/367) motivated the uniform bounds here. This argument uses a paired binomial series and exact coefficient checks. It is a supplementary mathematical note for review. The Python checks do not constitute Lean verification.

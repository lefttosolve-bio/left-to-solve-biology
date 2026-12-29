# An upper bound for the maximum tangle crossing number on unrestricted trees

Let $\gamma(n)$ be the maximum over tanglegrams with $n$ matched leaf pairs of the least possible number of crossings. In the [Left to Solve problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), both trees are rooted binary and all child orders may be chosen independently. Write $D(n)=\tfrac12\binom n2-\gamma(n)$.

**Theorem.** For every $n\ge7$,

$$
D(n)\ \ge\ \frac c2 n-\frac{2+\sqrt2}{2\sqrt\pi}\sqrt n,
\qquad
c=\frac38+\frac12\sum_{j=0}^\infty \frac{w(2^j)}{2^j},
$$

where $w(q)$ is the expected absolute sum of $q$ independent uniform signs. In particular

$$
\liminf_{n\to\infty} D(n)/n\ \ge\ c/2>0.893671.
$$

For comparison, [mv2sa, PR #1206, Section 3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1206) gives the coefficient $0.8145$ with a smaller square-root error. The bounds can be used together. The present note gives an inequality for all pairs of trees. Exact extrema and the optimal asymptotic coefficient remain open here.

The key is to keep track of left sibling pairs that have **both** endpoints inside the current right subtree. With $k$ such pairs on $m$ leaves, the induction allows a loss proportional to $k/\sqrt m$. We can therefore count a whole extra point per right sibling pair in the directional calculation and still lose only $O(\sqrt n)$ at the root.

## 1. The directional score

Fix reference orders of the children. Index rows by left splits and columns by right splits. Color the two children of one right split red and blue and ignore all other leaves. If a left split has child color counts $(r_1,b_1)$ and $(r_2,b_2)$, put $r_1b_2-r_2b_1$ in this column. This gives a matrix $M$. Each pair of matches contributes once, at its two lowest common ancestors. Swapping children reverses the associated comparisons. Thus the maximum signed agreement is

$$
B=\max_{x,y} x^T M y=\binom n2-2\operatorname{crt}(T)
$$

over sign vectors at the splits of the two trees. Here $\operatorname{crt}(T)$ denotes the minimum crossings of this particular tanglegram.

A cherry is a parent of two leaves. A left cherry row has just one entry of magnitude one and all its other entries vanish. Choose independent uniform signs on left noncherry rows, set the right signs to maximize the contribution from those rows, then choose each left cherry sign for one further point. Write $E_v$ for the expected absolute signed sum over the left **noncherry** rows at right split $v$. For any right clade $U$ let

$$
J(U)=\#\{\text{right cherries in }U\}+\sum_{v\text{ in }U} E_v.
$$

Orient the tanglegram so that the number $l$ of left cherries is at least the number $r$ of right cherries. For the entire right tree $R$ we have $B\ge J(R)+l-r\ge J(R)$. Restricting to a clade never changes which original left rows are excluded.

## 2. Column estimates with contracted cherries

Suppose a right split has child sizes $a\le b$, total $m=a+b$, and $h=m-\gcd(a,b)$. Let $i,j$ be the respective counts of whole left cherries inside the children, and $z$ the number of left cherries crossing the split. Thus $k=i+j+z$ and $0\le z\le\min(a-2i,b-2j)$. Contract every original left cherry. Suppress the uncolored leaves and unary nodes. The remaining leaves have color vectors

|Vector|Multiplicity|
|---|---:|
|$(1,0)$|$a-2i-z$|
|$(0,1)$|$b-2j-z$|
|$(2,0)$|$i$|
|$(0,2)$|$j$|
|$(1,1)$|$z$|

This preserves all nonzero determinants from noncherry rows, including the independent signs attached to them. Write $d_s$ for the remaining determinants. We claim

$$
\sum_s |d_s|\ge M_1=h-z+\mathbf 1_{a=b}(i+j),\qquad
\sum_s d_s^2\ge M_2=h-z+2(i+j).
$$

For a potential $f$ on the nonzero color vectors, it suffices to show
$|\det(u,v)|^p\ge f(u)+f(v)-f(u+v)$ at each merge. Summing gives the leaf potentials less the root potential.

* For $p=1$ take the gcd of the coordinates. Parallel vectors give equality. In the other cases the determinant magnitude is at least the product of the two gcds, hence at least their sum minus one. This proves the bound without the extra balanced term.
* For $p=1$ and $a=b$ use the maximum coordinate on mixed vectors and $s+\lfloor s/2\rfloor$ on a pure vector of size $s$. Two pure vectors of the same color satisfy the inequality by superadditivity. At opposite pure colors with $s\le t$, we need $s+\lfloor s/2\rfloor+\lfloor t/2\rfloor\le st$. This holds for $s=1$ directly, and otherwise the left side is at most $2t$. A pure vector of size $s$ against a mixed one costs a determinant of at least $s$. If the mixed vector favors the other color strictly, this is at least $2s$ and pays the entire potential of the pure vector. Otherwise the maximum coordinate increases by $s$, leaving only $\lfloor s/2\rfloor$ to pay. Two mixed vectors with a shared maximizing coordinate have zero potential loss. For opposite strict maxima the loss is the smaller of their coordinate differences in magnitude, bounded by the determinant magnitude by expansion. At the balanced root the maximum coordinate equals the gcd. The extra leaf potential is $i+j$.
* For $p=2$ use the gcd on mixed vectors and $s^2$ on pure vectors. Two mixed vectors satisfy the original gcd inequality, and pure vectors of one color satisfy superadditivity. Opposite pure colors work since $s^2t^2\ge s^2+t^2-1$. For a pure vector of size $s$ and a mixed vector with opposite coordinate $t$, the squared determinant $s^2t^2$ is at least $s^2+t-1$, which suffices since the mixed gcd is at most $t$.

Consequently the following two estimates hold simultaneously.

$$
E_v\ge \max\{w(M_1),\sqrt{M_2/2}\}. \tag{1}
$$

For the first, splitting an integer coefficient into independent unit signs cannot increase the expectation of an absolute sum. Condition on the other signs and bound the convex absolute value on the interval by the chord between its endpoints. Extra independent unit signs cannot lower the expectation. For the second, let $f(\epsilon)=|\sum_s d_s\epsilon_s|$. In the orthonormal basis of products of signs, reversal of all signs eliminates terms of odd degree. Every nonconstant term has degree at least two. The sum over $s$ of the mean squares of $(f(\epsilon)-f(\epsilon^{(s)}))/2$, where just sign $s$ is flipped, therefore counts every nonconstant squared coefficient at least twice. It is at most $\sum_s d_s^2$ by the triangle inequality. Hence $2\operatorname{Var} f\le \mathbb E f^2=\sum_s d_s^2$, giving the asserted bound.

## 3. The dyadic comparison function

Put $\beta=1/\sqrt\pi$ and $\alpha=\sqrt2\,\beta$. Define $H(1)=3/8$ and $H(2m)=2H(m)+w(m)$ at dyadic $m$, and interpolate linearly between the dyadic points. This function is convex, since the slopes on $[m,2m]$ and $[2m,4m]$ increase by $(w(2m)-w(m))/(2m)$. Its slopes tend to $c$ by the recurrence. The function $W(x)=H(2x)-2H(x)$ is the dyadic interpolant of $w$.

We use the even-index interpolant $V$ through $w(0),w(2),w(4),\ldots$. Conditioning on the next sign gives $w(2j-1)=w(2j)$ and $w(2j+2)-w(2j)=\binom{2j}j/4^j$. Thus $V$ is concave, $w(q)\ge V(q)$ at integers, and $V(x)\ge W(x)$ when $x\ge2$.

For even $q\ge 2$ put $P_q=w(q)/q=2^{-q}\binom q{q/2}$. We record

$$
\frac{\alpha}{\sqrt{q+2/3}}\le P_q\le\frac{\alpha}{\sqrt q}.
$$

Indeed $P_{q+2}/P_q=(q+1)/(q+2)$, so $P_q\sqrt q$ increases and $P_q\sqrt{q+2/3}$ decreases by squaring. Both tend to $\alpha$ by the Wallis product. In particular $V(x)\le\alpha\sqrt x$ by concavity of the square root. Also $e(q)=\alpha\sqrt q-w(q)$ decreases on positive even integers, since

$$
P_q\ge\frac{2\alpha}{\sqrt{q+2}+\sqrt q}
   =\alpha(\sqrt{q+2}-\sqrt q).
$$

The inequality follows by squaring the average of the two roots and comparing with $q+2/3$. At odd $m\ge3$, $\alpha\sqrt m-V(m)$ is at least the mean of $e(m-1),e(m+1)$ by concavity. Both terms are at least $e(2m)$. This proves, for every integer $m\ge2$,

$$
w(2m)-V(m)\ge\alpha(\sqrt2-1)\sqrt m. \tag{2}
$$

## 4. Induction over right clades

For every right clade of size $m\ge7$ containing $k$ whole left cherries we show

$$
J(U)\ge H(m)-2\beta k/\sqrt m. \tag{3}
$$

For $m\le6$ we allow a further loss of $3/8$. The exact finite check in Section 5 handles all sizes below 64.

Assume $m\ge64$. The child estimates imply (3) provided the parent pays

$$
H(m)-H(a)-H(b)+
2\beta\left(\frac{i}{\sqrt a}+\frac{j}{\sqrt b}-\frac{i+j+z}{\sqrt m}\right)
$$

plus $3/8$ if $a\le6$. There is no extra right cherry at this split.

**Small child.** For $a\le6$ the slope bound gives $H(m)-H(b)\le ca$. Using $i\le a/2,j\le b/2$, the term in parentheses is at most $(\sqrt a+\sqrt b-\sqrt m)/2\le\sqrt a/2$. From $c<1.8$, $H(a)=(3/8,7/4,25/8,9/2,6,15/2)_a$ and $\beta<0.565$, the cost is at most $3.3+0.565\sqrt6+3/8<\sqrt{26}$. Equation (1) supplies at least $\sqrt{(m-2a)/2}\ge\sqrt{26}$.

**Balanced split.** Write $a=b=t$ and $r'=i+j$. The cost is

$$
W(t)+\frac{\alpha(\sqrt2-1)r'-\alpha z}{\sqrt t}.
$$

The first estimate of (1) gives at least $V(t+r'-z)$. If $r'\le z$, the chord from $0$ to $t$ and $V(t)\le\alpha\sqrt t$ give at least $V(t)-\alpha(z-r')/\sqrt t$. If $r'\ge z$, use the chord from $t$ to $2t$ and (2) to give at least $V(t)+\alpha(\sqrt2-1)(r'-z)/\sqrt t$. Both suffice since $V(t)\ge W(t)$.

**Unequal split with $a\ge7$.** Put $t=a/m$, $u=i/m$, $v=j/m$, $s=z/m$ and $h'=h/m$. Here $0<t<1/2$ and $h'\ge\max(1-t,2/3)$ since the smaller child bounds the gcd and unequal positive multiples of it sum to at least three times it. Convexity gives $H(m)-H(a)-H(b)\le W(m/2)\le\beta\sqrt m$. By the second estimate of (1), after dividing by $\sqrt m$, it suffices that

$$
\sqrt{(h'-s+2u+2v)/2}\ \ge\
\beta\left[1+2u(t^{-1/2}-1)+2v((1-t)^{-1/2}-1)-2s\right]. \tag{4}
$$

The difference is concave in $s,u,v$. The feasible polytope has $0\le s\le t$, $0\le 2u\le t-s$, $0\le 2v\le 1-t-s$. Each intermediate rectangle is interpolated between the endpoint rectangles, so it suffices to check their corners.

* At $s=0$ and $u=v=0$ the left side is at least $1/\sqrt3>\beta$.
* At $s=0$ with just one of $u,v$ maximal and the other zero, the left side is at least $1/\sqrt2$. The right side is at most $5\beta/4<1/\sqrt2$ because $\sqrt x-x\le1/4$.
* With both maximal at $s=0$ the left side is at least $\sqrt{5/6}$ and the right is $\beta(\sqrt t+\sqrt{1-t})\le\alpha$.
* At $s=t$, we have $u=0$. If $v=0$ compare $\sqrt{(1-2t)/2}$ with $\beta(1-2t)$. If $2v=1-2t$ compare $\sqrt{1-2t}$ with $\beta(1-2t)/\sqrt{1-t}$. In each case the former lower bound on the left is at least the latter right side.

This completes the induction. At the root $k=l\le n/2$, so $B\ge H(n)-\beta\sqrt n$. At a dyadic $m$ the series tail gives

$$
cm-H(m)=\sum_{j\ge0}\frac{w(2^jm)}{2^{j+1}}\le (1+\sqrt2)\beta\sqrt m \qquad (m\ge2).
$$

The same upper estimate for $cm-H(m)$ extends by linear interpolation and concavity of the square root. Thus the theorem follows by dividing the signed agreement by two.

## 5. Reproducible finite calculation

For each $m,k$ store a lower bound for $J$ on $m$ leaves with $k$ whole left cherries. A leaf costs zero. Try every unordered pair of child sizes, every feasible count $i,j$ and every $z$ satisfying the endpoint limits in Section 2. Add the two child bounds and (1), plus one exactly at a right cherry. Every actual matching yields one such transition. Permitting incompatible choices at different columns only lowers the resulting minimum.

The following Python 3 program uses integers scaled by $2^{64}$. In the finite recursion $M_1\le 62$ and $M_2\le124$. Each $w(M_1)$ has denominator dividing $2^{61}$. In the dyadic interpolation the largest walk index is 32 and the largest interval width is 32, so those divisions are exact as well. All square roots are rounded down, including the lower estimate for $2\beta/\sqrt m$ used on the left of $J+2\beta k/\sqrt m\ge H(m)$. The output counts transitions and states and lists sizes with zero unrelaxed margin in the scaled test. The final check bounds the series by summing through $2^{13}$ and using the geometric tail from $2^{14}$, with $\alpha(1-1/(3q))\sqrt q\le w(q)\le\alpha\sqrt q$ at even $q$ from Section 3.

```python
from fractions import Fraction as F
from functools import cache
from math import comb, gcd, isqrt

S = 1 << 64

@cache
def walk(k):
    return 0 if not k else k * comb(k-1, (k-1)//2) * S // (1 << (k-1))

# G(n) is S times the dyadic interpolant H.
def G(n):
    size, y = 1, 3*S//8
    while size*2 <= n:
        y, size = 2*y + walk(size), 2*size
    return y + (n-size)*(y+walk(size))//size

roots = [isqrt(j*S*S//2) for j in range(127)]
D = [[], [0]]
checked = 0
for n in range(2, 64):
    value = [n*n*S]*(n//2+1)
    for a in range(1, n//2+1):
        b = n-a
        h = n-gcd(a, b)
        for i, A in enumerate(D[a]):
            for j, B in enumerate(D[b]):
                for z in range(1+min(a-2*i, b-2*j)):
                    k = i+j+z
                    M = h-z+(i+j if a == b else 0)
                    Q = h-z+2*(i+j)
                    price = max(walk(M), roots[Q])
                    value[k] = min(value[k], A+B+price+(n == 2)*S)
                    checked += 1
    D.append(value)

tight = []
for n in range(1, 64):
    # pi < 22/7, so this is rounded in the safe direction.
    rate = isqrt(14*S*S//(11*n))
    margin = min(x+k*rate for k,x in enumerate(D[n]))-G(n)
    if margin < (-3*S//8 if n <= 6 else 0):
        raise ArithmeticError(n, margin)
    if not margin:
        tight.append(n)
print(checked, sum(map(len, D)), tight)

q = F(3,8)+sum(F(comb((1<<j)-1,((1<<j)-1)//2),1<<(1<<j)) for j in range(14))
# Bounds on alpha=sqrt(2/pi) and r=1/sqrt(2) from pi in (3.14159,3.14160).
lo, hi = F(797883,10**6),F(797886,10**6)
r, s = F(707106,10**6),F(707107,10**6)
if not (lo**2*F(31416,10000) < 2 < hi**2*F(314159,100000)
        and r*r < F(1,2) < s*s):
    raise ArithmeticError("constants")
x = q + lo*(1-F(1,3*2**14))/(2*128*(1-r))
y = q + hi/(2*128*(1-s))
if not F(893671,10**6) < x/2 < y/2 < F(893672,10**6):
    raise ArithmeticError("limit")
print("0.893671 < c/2 < 0.893672")
```

Expected output

```text
739872 1055 [4, 5, 8, 16, 32]
0.893671 < c/2 < 0.893672
```

## Sources and scope

The signed comparison viewpoint is from [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The gcd and cherry estimates are developed in [#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128) and [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129). I use the projected cherry counts of [#305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305) and [#313](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/313) and the dyadic mean comparison of [#1206](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1206). The series also occurs on the construction side in [#294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). The additions here are the two charged determinant inequalities, the scale-dependent cherry count correction and the resulting unrestricted bound.

This is a mathematical note for human review. The computation covers the finite starting cases and numerical constants. The general result depends on the proof above. No individual witness interval or change to the results ledger is proposed.

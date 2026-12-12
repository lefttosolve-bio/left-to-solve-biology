# Equal weighted degrees can hide opposite fixation effects

**Yes.** For Birth–death updating with one uniformly placed mutant, the four-site graph with weights $(16,1,4,10)$ below strictly reduces fixation at every $r>0$ other than 1. The first section gives a stand-alone certificate on the full labelled chain. The reported interval $[1,1]$ means existence, as in [PR #17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17).

The main result here is a classification for four-site graphs invariant under a fixed-point-free involution. **Two complete graphs with exactly the same weighted degree at every vertex can give opposite strict inequalities on both sides of neutrality.** A third regime gives exact Moran fixation for all fitnesses despite unequal degrees. The last section proves by descent that this third regime requires irrational weight ratios within this family.

### Scope and prior work

[PR #17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17) already answers existence. [PR #164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) gives minimality and a classification when the four cross edges are equal. [Desk candidate #1649](https://github.com/thatoneguy006/left-to-solve-biology/tree/18d4aee68046ccbeae8cfded6d1a2a180676dd98/evidence/bd-reducers-of-fixation-exist/thatoneguy006-1) covers reflection-symmetric cycles. The classification below includes both cases and allows an arbitrary split of the cross weights. I use their determinant approach. PRs #188, #224 and #225 and desk candidate #2226 explore larger populations. All statements here concern uniform initialization and the specified graph process.

## Labelled witness

Name the sites $A_0,A_1,B_0,B_1$ in this order. A tuple $(a,b,c,e)$ gives weight $a$ to the A pair, $b$ to the B pair, $c$ to each $A_i B_i$ and $e$ to each $A_i B_{1-i}$. Edges are undirected and a zero weight means an absent edge.

For $(16,1,4,10)$ the degrees are $30,30,15,15$. Put

$$
P=6600r^6+21065r^5+38234r^4+41116r^3+38234r^2+21065r+6600.
$$

The exact answer and gap are

$$
\Phi=\frac{r^3(6600r^4+21065r^3+31062r^2+21195r+6535)}{(r+1)P},
\qquad
\Phi_0-\Phi=\frac{13r^3(r-1)^2(44r^2+5)}{(r+1)(r^2+1)P}.
$$

All denominator coefficients are positive. For $u=r/(1+r)$ the degree-two Bernstein coefficients of $(1-u)^2(44r^2+5)$ are $(5,0,44)$, proving strict positivity for $0<u<1$. Hence the only positive zero of the gap is at neutrality.

For a mutant set $S$ the rate of a type change along $i\to j$ is parental fitness times $w_{ij}/\deg(i)$ when the endpoints differ. The common total fitness cancels from the first-step equations. Place the sum of change rates on the diagonal of $M$, subtract each rate in the column of the new transient state, and add rates to full fixation to the right-hand side $b_*$, giving $Mf=b_*$. In all uses of this matrix at physical parameters, connectivity gives a positive probability of absorption within a bounded number of steps from every transient state. Factoring out the positive exit rates leaves $I-L$ for a transient jump matrix with spectral radius less than one. Its determinant is positive by continuity from $I$ along $I-zL$, $0\le z\le1$.

Write $D=\det M$. If $l$ selects all singleton rows, the negative determinant of the bordered matrix with top block $[M,b_*]$ and last row $[l^T,0]$ equals $F=Dl^Tf$ by elimination. On the full 14-state chain $\Phi=F/(4D)$. Scaling the rows by the common degree multiple 30 makes all coefficients integral. Both determinants have degree at most 14 in $r$. The checker verifies the stated rational function after cross multiplication at 22 distinct integers, sufficient for degree at most 21. It checks the gap identity on the same grid, where its degree is at most 10. Thus the identities hold for all positive real fitnesses. There is no numerical root test.

## General classification

Consider all connected graphs of the above form, i.e. invariant under simultaneously swapping both pairs. Put

$$
x=\frac{c+e}{a+c+e},\quad y=\frac{c+e}{b+c+e},\quad
t=\frac{c}{c+e},\quad \alpha=t(1-t),\quad s=x+y,\quad d=x-y.
$$

Here $x,y$ are total cross-pair replacement probabilities. Connectivity implies $c+e>0$ and $0<x,y\le1$. Define

$$
g=x^2+y^2-\alpha xy-1,\qquad
Q=s^4-2s^3+(10s+4)d^2+3d^4.
$$

* If $d=0$, the transition weights are symmetric. Across every mixed cut the total gain and loss rates are in ratio $r:1$, giving the Moran value.
* If $d\ne0$ and $g\ne0$, the gap changes sign at neutrality.
* If $d\ne0$ and $g=0$, the sign of $\Phi_0-\Phi$ for **every** $r>0$ with $r\ne1$ is the sign of $Q$. Positive means strict reduction, negative means strict increase, and zero means exact equality at every fitness.

Indeed, simultaneous swapping preserves every replacement rate. The 14 transient states consist of two fixed states (one whole pair) and six two-element orbits. The quotient uses one representative per orbit, summing rates to each orbit. The two singleton orbits have equal initial mass, so now $\Phi=F/(2D)$ for the eight-row determinant construction, without rescaling. Define

$$
H=2r^3D-(r+1)(r^2+1)F.
$$

As $D>0$, this has the sign of the gap. The program verifies the following polynomial identities, with $U=H|_{t=0}$ and $V=(U-H|_{t=2})/2$.

$$
H(1)=0,\qquad H'(1)=64d^2(4-s)(d^2-s-2)g,\qquad H=U+\alpha V,
$$

$$
xyU+(x^2+y^2-1)V
=r^3(r-1)^2(r+1)^2 d^2(s-1)
\left[r^2(1-d^2)+x^2+y^2-1\right] Q.
$$

The first two evaluations are in $r$. The derivative is nonzero in the second case above since $s\le2$ and $|d|<1$. On $g=0$ we have $s^2=1+(2+\alpha)xy>1$ and the square bracket becomes $xy[(2-\alpha)r^2+\alpha]$. The left side is $xyH$. Cancel $xy>0$ to obtain the third case.

Each row is separately affine in each of $x,y,t,r$. The determinants thus have degree at most eight per variable, and $H$ has degree at most eleven in $r$. For the displayed identities the largest possible degrees in $x,y,t,r$ are bounded respectively by $10,10,8,11$. The checker uses an $11\times11\times9\times12$ integer grid. At each fixed triple the derivative at 1 is the sum of the forward differences of orders $k=1,\ldots,11$ at 1 times $(-1)^{k-1}/k$, by differentiating the Newton interpolation formula. Repeated univariate interpolation proves the identities. Unphysical nodes, including singular ones, are used only for polynomial evaluations. All divisions in Bareiss elimination are checked for exactness.

## Holding the degrees fixed

Both complete graphs below have weighted degrees $(150060,150060,97539,97539)$ at the same labelled vertices. Both satisfy $g=0$. Their exact $Q$ values have common denominator $1056376012770027$.

| $(a,b,c,e)$ | Numerator of $Q$ | Compared to Moran for all $r>0$, $r\ne1$ |
|---|---:|---|
| $(67900,15379,1690,80470)$ | $-63138132776768$ | Higher |
| $(63220,10699,39130,47710)$ | $168807554359600$ | Lower |

There is a unique crossover between them along the tangent family with these degrees. To see this, let the two degrees be $A,B$ and vary $t$ between the two values in the table, both below $1/2$. The total cross weight is forced to be

$$
C=(A^{-2}+B^{-2}-\alpha/(AB))^{-1/2}.
$$

Take $a=A-C,b=B-C,c=tC,e=(1-t)C$. The total $C$ increases, so it stays below both degrees as it does at the endpoints. Thus $s=C(1/A+1/B)$ increases while $\delta=d/s$ is constant. Since

$$
Q/s^2=(1+3\delta^4)s^2+(10\delta^2-2)s+4\delta^2
$$

is strictly increasing for $s>1$, it vanishes exactly once. At this point the weighted degrees still differ but fixation coincides with Moran for every $r$.

## An arithmetic consequence

On the tangent locus, substitute $d^2=(4-(2-\alpha)s^2)/(2+\alpha)$ into $Q$ to obtain

$$
 Q=\frac{4(s+1)^2}{(\alpha+2)^2}J,\qquad
 J=(\alpha^2-2\alpha+4)s^2+2(\alpha-10)s+4\alpha+20 .
$$

This final argument is a separate mathematical consequence of the checked identities. The labelled existence certificate does not depend on it.

For every fixed $t$ the three signs actually occur with unequal degrees. Put

$$
 z=1+k^2+\alpha k,\qquad x=(1-k^2)/z,\qquad y=(2k+\alpha)/z.
$$

As $k$ runs from $1/8$ to $3/10$, we have $g=0$ and $0<y<x<1$ since $1-k^2-2k-\alpha\ge 0.06$. Set the cross weight to one in total and choose internal weights $1/x-1,1/y-1$. At the two endpoints $J$ respectively equals

$$
 \frac{4096\alpha^4+3200\alpha^3+7185\alpha^2-19904\alpha+6764}{(8\alpha+65)^2}>0,
$$

$$
 \frac{10000\alpha^4+19800\alpha^3+17421\alpha^2-22160\alpha-356}{(30\alpha+109)^2}<0 .
$$

The first sign follows from $\alpha\le1/4$. In the second numerator all positive terms together are at most $(10000/64+19800/16+17421/4)\alpha$. Continuity gives equality somewhere between. For rational $t$, both strict signs hold on intervals containing infinitely many rational choices of $k$.

### Exact equality with unequal degrees requires irrational ratios

Suppose $x,y,t$ are rational, $d\ne0$, and fixation is identically Moran. We have $g=J=0$. The discriminant of $J$ as a quadratic in $s$ is $4(\alpha+2)^2(5-4\alpha)$, so $h=\sqrt{5-4\alpha}$ is rational. Since $J(2)=4\alpha^2-4<0$ and $s\le2$, we need the smaller root. Substitution gives

$$
 s=\frac{4(h+5)}{h^2+4h+7},\qquad
 d^2=\frac{32(h-1)}{(h^2+4h+7)^2}.
$$

Thus $2(h-1)$ is a rational square. As $h^2-(2t-1)^2=4$, the positive rational $q=(h+2t-1)/2$ satisfies $q+1/q=h$. Then $X=2q$ would make $X(X^2-2X+4)=4q^2\cdot 2(h-1)$ a rational square.

### Elementary descent

Call such a positive rational $X$ admissible. Two nonzero rationals are in the same square class if their ratio is a rational square. For a monic integral quadratic $f$ with nonzero constant term, if $Zf(Z)$ is a nonzero rational square, the class of $Z$ is represented by a signed square-free divisor of $f(0)$. Indeed, at a prime with negative valuation of $Z$ the valuation of the product is three times that of $Z$. At a prime with positive valuation of $Z$ not dividing $f(0)$, it equals that of $Z$.

An admissible $X$ has class 1 or 2. In class 2 write $X=2m^2/n^2$ in coprime positive integers. Then $2(m^4-m^2n^2+n^4)$ is a square integer, impossible modulo 4 since the bracket is odd. Thus $\sqrt X$ is rational. Among all admissible $X$ choose one minimizing the larger of the numerator and denominator of $\sqrt X$ in lowest terms.

Let $R=\sqrt{X^2-2X+4}$, rational by admissibility, and $Z=2(X-1+R)>2$. We have

$$
 L(Z)=\frac{(Z-2)(Z+6)}{4Z}=X .
$$

Hence $Z(Z-2)(Z+6)$ is a square. We can make $Z$ itself a square while retaining $Z>2$ and $L(Z)\in\{X,4/X\}$. Its possible positive classes are $1,2,3,6$. For any nonzero $Z$ with this cubic a nonzero square, class $-1$ is impossible. Substitution of $Z=-m^2/n^2$ in lowest terms would make $-m^4+4m^2n^2+12n^4$ a square integer, which is impossible modulo 4 for odd $m$ and modulo 16 otherwise. Replacing $Z$ by $-12/Z$ leaves $L$ unchanged, excluding class 3 since it would become class $-1$. The substitution $Z\mapsto 2(Z+6)/(Z-2)$ preserves $Z>2$, replaces $L$ by $4/L$, and multiplies the class by 2 since the ratio of new to old is $8L/(Z-2)^2$. This excludes class 6 and converts class 2 to 1.

With $Z$ now square, $(Z-2)(Z+6)=4ZL(Z)$ is a square. The quadratic $w^2-(Z+2)w+4=0$ therefore has positive rational roots. Either satisfies $w(w^2-2w+4)=Zw^2$, making it admissible. Write $w=m^2/n^2$ in lowest terms. Then $c_0=\sqrt{m^4-2m^2n^2+4n^4}$ is an integer and $Z=w-2+4/w$ gives

$$
 \sqrt{L(Z)}=\frac{|m^4-4n^4|}{2mnc_0}.
$$

Thus $\sqrt X$ is this fraction or twice its reciprocal. Either form, reduced, has a numerator or denominator at least $mnc_0/2$. Indeed $m^4-4n^4$ contains at most two factors of 2 and shares no odd prime with $mnc_0$. Such a prime could not divide $mn$, and subtraction of the two quartics forces $m^2\equiv4n^2$ modulo that prime. It must then divide 12. But 3 cannot divide $c_0$, since $c_0^2=(m^2-n^2)^2+3n^4$ would be 3 modulo 9 by coprimality. Finally $c_0>2$ from the same expression for $n\ge2$, and for $n=1$ the case $m=1$ is impossible while $m\ge2$ suffices. This gives $mnc_0/2>\max(m,n)$, contradicting minimality. So no admissible $X$ exists.

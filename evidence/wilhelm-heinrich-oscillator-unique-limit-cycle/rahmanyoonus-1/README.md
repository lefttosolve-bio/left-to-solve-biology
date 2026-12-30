# An explicit uniqueness region along the entire positive Hopf line

## Result and scope

Put $k=\kappa_1-\kappa_4$, $S=\kappa_3+\kappa_5$, $b=\kappa_3/S$, $c=\kappa_5/S$. Assume all five rates are positive. The claim is **exactly one nonconstant periodic orbit in the positive orthant**, counted up to time translation, whenever

$$
0<\frac{k}{S}-1\le \frac{bc}{100}.
$$

This is partial progress. The interval $[1,1]$ counts cycles only in this region. Every positive ratio $\kappa_3/\kappa_5$ is allowed, with a narrower region as $bc$ decreases. When $\kappa_3=\kappa_5$ the upper endpoint is $k/S=401/400$. The global question for larger gains remains open.

In the coordinates $(u_1,u_2)=(\kappa_3/k,\kappa_5/k)$ used by [PR #378](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/378), write $t=u_1+u_2$. The region is $t<1$, $100t(1-t)\le u_1u_2$, $u_i>0$. For example the closed rational square $[499/1000,4999/10000]^2$ qualifies since $100t(1-t)\le1/5<(499/1000)^2$. The region and the square in #378 are disjoint.

For scale, the change $(b,t)\mapsto(bt,(1-b)t)$ has absolute Jacobian $t$. With $h=b(1-b)/100$ the area is
$\int_0^1 (1-(1+h)^{-2})/2\,db \ge (400/401)^2/600$,
over 41,000 times the area $(1/5000)^2$ of the square in #378. This compares planar area only.

## What the computation verifies

We argue by contradiction for an **arbitrary** positive cycle with at least one transverse multiplier of modulus at least one. A positive linear system on two-dimensional minors gives an upper bound on the amplitude of such a cycle. The nonlinear oscillator equation forces a larger amplitude. The program checks that these bounds are incompatible uniformly, including arbitrarily close to the Hopf line. Strict attraction of every cycle then gives uniqueness by connectedness. This is the equivalent-argument route in the verification contract.

Run `python3 -I run.py`. The proof needs the analytic steps below and the rational inequalities in the program. A second implementation can use the numbered recurrences directly.

## Coordinates and global input

Use time $\tau=S t_{\rm original}$ and divide the original $x,y,z$ respectively by
$\kappa_3 S/(\kappa_4\kappa_2), S/\kappa_2,\kappa_3 S/(\kappa_5\kappa_2)$.
Writing $m=k/S=1+\delta$ gives

$$
X'=X(m-Y),\qquad Y'=b(Z-Y),\qquad Z'=c(X-Z),\qquad b+c=1.
$$

We can take $b\le c$. Indeed $Y''+Y'+bcY=bcX$. Keep $X,Y$ and replace $Z$ by $Y+Y'/c$ to exchange the rates. This variable solves the stable filter equation with input $X$ and rate $b$, hence is positive on a periodic solution by taking its minimum. The inverse uses $Y+Y'/b$. This gives a bijection on cycles.

[H. L. Smith, Theorem 1.1(c)](https://arxiv.org/pdf/1109.5204) applies to this equation with his $k=m>1$, $k_3=b$, $k_5=c$. Every positive initial point outside the one-dimensional stable manifold of $(m,m,m)$ converges to a nonconstant periodic orbit. The complement of this manifold in the open orthant is path connected. Indeed, for a point $a_0$ in the complement, all points $q$ whose segment from $a_0$ hits the manifold lie in the union of rays $a_0+\tau(w-a_0)$ for manifold points $w$ and $\tau\ge1$. This set has volume zero by covering the manifold by countably many compact smooth arcs and taking bounded ranges of $\tau$ (Lipschitz images of rectangles in three dimensions). Given two endpoints choose a common intermediate point outside both null sets. The two segments stay in the orthant by convexity.

If both transverse multipliers of every cycle have modulus below one, each cycle attracts an open neighborhood by the local Poincaré map. Its basin is open by continuity of the flow. The disjoint basins cover that connected complement, which is nonempty. Thus there is exactly one cycle.

## Notation and identities

Let $T$ be the least period. Write angle brackets for the period mean and $\|g\|=\sqrt{\langle g^2\rangle}$ for the RMS norm. Set

$$
p=bc,\quad \omega=\sqrt p,\quad H=1+4p,\quad
\varepsilon=\delta/p\in(0,1/100],\quad x=X-m,\quad z=Z-m,\quad v=m-Y.
$$

All three deviations have zero mean, first by integrating $(\log X)'=v$ and then by the filter equations. Put $A=\langle v^2\rangle>0$ and $R=v''+pv$. We have

$$
R=-v'-p x,\qquad R'+R=-p(X-1)v=vv'+vR-p\delta v.
$$

Pair the first equation with $v$, using $\langle Xv\rangle=0$, to get $\|v'\|^2=pA$ and $\langle Rv\rangle=0$. Also $\langle Rv'\rangle=0$ by periodicity. Pairing with $v'$ therefore yields $\langle Xv^2\rangle=A$ by parts, and pairing with $v^2$ gives $\langle Rv^2\rangle=p\delta A$.

We use $L=\sqrt{A/\delta}$, $a=\sqrt{A/p}=L\sqrt\varepsilon$, $\Theta=\omega T$, and

$$
J^2=p\|(X-1)v\|^2/A,\qquad f=\|R\|/(p\sqrt A).
$$

As $\|R'\|^2+\|R\|^2=p J^2 A$, we have $\omega f\le J$. Orthogonality of $R$ and $v'$ gives $\|x\|\le a\sqrt{1+J^2}$.

## 1. A necessary amplitude bound for failure of attraction

In $(\log X,Y,Z)$ the variational matrix has rows $(0,-1,0),(0,-b,b),(cX,0,-c)$. The minors in rows $12,13,23$ of any two variational solutions, with the third minor negated, satisfy the linear system

$$
w_1'=-bw_1+bw_2,\qquad w_2'=-cw_2+w_3,\qquad w_3'=cXw_1-w_3.
$$

The time-$T$ matrix is strictly positive by variation of constants around the directed cycle. Its eigenvalues are the pairwise products of those of the original monodromy (triangularize over the complex numbers and take exterior squares). One original multiplier is one. Thus if either transverse multiplier has modulus at least one, the positive system has spectral radius $\rho\ge1$. Its positive Perron vector gives a positive solution with $w(t+T)=\rho w(t)$.

Eliminating $w_2,w_3$ gives $(D+1)(D+c)(D+b)w_1=pXw_1$, where $D$ denotes differentiation. Then $r=w_1'/w_1>-b$ is periodic with $\langle r\rangle=\log(\rho)/T\ge0$, and

$$
r''+2r'+(1+p)r+\tfrac32(r^2)' +(2+r)r^2=p(X-1).
$$

Let $K$ be a lower bound on $2+r$, initially $3/2$. Averaging gives
$K\|r\|^2\le\langle(2+r)r^2\rangle\le p\delta$.

Test the last differential equation against $v'$. The right side averages to $-p A$. The linear terms on the left give $\langle r F\rangle$ with
$F=v'''-2v''+(1+p)v'=v'+2pv+R'-2R$.
The squared norm of $F$ is
$pHA+2\|R\|^2+\|R'\|^2\le pA(H+2J^2)$.
Here $\langle v'R'\rangle=-\|R\|^2$ and $\langle vR'\rangle=0$. The remaining terms give
$\langle (2+r)r^2 v' -\tfrac32 r^2 v''\rangle$, bounded in absolute value by $p\delta B$ whenever
$B\ge \|v'\|_\infty+3\|v''\|_\infty/(2K)$.
Cauchy–Schwarz and division by $p\delta$ yield

$$
L^2\le \ell L+B,\qquad
\ell=\sqrt{(H+2J^2)/K},\qquad
L\le(\ell+\sqrt{\ell^2+4B})/2.
$$

To initialize, $X,Y,Z\le M=m(p+m(m+1))/p$. Indeed at minima of $Z/X$ and $Y/X$, using $X'/X\le m$ gives $Z/X\ge c/(c+m)$ and $Y/X\ge p/((b+m)(c+m))$. At the maximum of $X$ we have $Y=m$, then the other two maxima are bounded by the filter equations. Since $\langle Xv^2\rangle=A$,
$J^2\le p(M-1)=p\delta+m^2(m+1)$.
Also $v'=b(Y-Z)$ and $v''=bZ-b^2Y-pX$ have absolute values at most $bM$. So $B=4m(p+m(m+1))$ suffices since $c\ge1/2$.

## 2. Bounding the period and improving the dissipation estimate

Consider
$W=x+v+i\omega(z/c-v/b)$.
It traces a simple closed curve avoiding zero. To see this, take the differences $(\Delta X,-\Delta Z,\Delta Y)$ between two distinct translates of the cycle or between the cycle and the equilibrium. These three quantities cannot be simultaneously nonnegative or simultaneously nonpositive. In reverse time they obey a linear system with strictly positive coupling around the loop and nonnegative off-diagonal entries. In fact the reversed derivatives are

$$
(Y_1-m)\Delta X+X_2\Delta Y,\quad
c(\Delta X-\Delta Z),\quad b(\Delta Y-\Delta Z).
$$

A nonzero nonnegative triple would remain nonnegative backwards, with all components strictly positive after a positive time by variation of constants. This contradicts periodicity and zero means. Negating the triple gives the other case. The kernel of the projection to $W$ has $\Delta X=-\Delta v$, $\Delta Z=(c/b)\Delta v$, so lies in these forbidden cones. Distinct phases are distinct states by the least period property.

Also $|v|\le |W|$. For $xv\ge0$ use the real part. Otherwise $zv\le0$ by the same sign restriction relative to equilibrium and the imaginary part works since $\omega/b\ge1$.
Direct differentiation gives $W'=i\omega W+(X-1)v$. For a continuous argument $\phi$,

$$
|\phi'-\omega|
\le\delta+|v|(1+|\cos\phi|)|\sin\phi|
\le\delta+\tfrac{13}{10}|v|.
$$

Here $x=\Re W-v$ and the maximum of $(1+|\cos\phi|)|\sin\phi|$ is $3\sqrt3/4$. The absolute winding number is at most one by the Jordan curve theorem. Integration gives

$$
\Theta\le \frac{44/7}{1-\omega\varepsilon-(13/10)a}
$$

when the denominator is positive, as checked. We used $2\pi<44/7$ and $\langle |v|\rangle\le\sqrt A$.

For any smooth periodic $y$, $\|y-\langle y\rangle\|_\infty\le(T/\sqrt{12})\|y'\|$, by integrating $y'(t+u)$ against $(u/T-1/2)$ over $0\le u\le T$ and applying Cauchy–Schwarz. Define $C=\Theta/\sqrt{12}$. Testing the equation for $r$ against $r'$ gives

$$
(3K-4)\|r'\|^2\le\langle(2+3r)(r')^2\rangle=p\langle x r'\rangle .
$$

Since $\langle r\rangle\ge0$, another valid lower bound for $2+r$ is $2-C\omega\|x\|/(3K-4)$. Keep the larger lower bound.

## 3. Improving the oscillator estimates

Write $d,e,h$ for upper bounds on $\|v\|_\infty/\omega$, $\|v'\|_\infty/p$, $\|v''\|_\infty/(p\omega)$, respectively. The preceding periodic inequality gives $d=Ca$. By splitting $X-1=\delta+x$,

$$
f\le J/\omega\le \delta+d\sqrt{1+J^2}.
$$

This also updates $J^2$ after the next improvement to $d$. To do so, set $E=v^2+(v')^2/p$ with mean $2A$. Since $E'=2v'R/p$, the range of $E$ is at most half its total variation, hence at most $\Theta f A$. Therefore $Q=2+\Theta f$ bounds $\max E/A$, so both $d$ and $e$ can use $\sqrt Q\,a$.

Let $P$ bound $\langle E v^2\rangle/A^2$ and $V$ bound $\langle v^4\rangle/A^2$. Both can start at $Q$. The following improvements hold with any already valid bounds on the right.

$$
P\ \leftarrow\ \min(P,2+\tfrac12\Theta f\sqrt{V-1}),\qquad
V\ \leftarrow\ (3P+f Q)/4 .
$$

The first follows from covariance since the standard deviation of $E$ is at most half its range (compare to the midpoint), and that of $v^2$ is at most $A\sqrt{V-1}$. For the second, integration by parts gives

$$
4\langle v^4\rangle=3\langle E v^2\rangle+\langle Rv^3\rangle/p,\qquad
4\langle v^2(v')^2\rangle=p\langle E v^2\rangle-\langle Rv^3\rangle .
$$

Cauchy–Schwarz gives $|\langle Rv^3\rangle|/(pA^2)\le f\sqrt{QV}$, initially at most $fQ$. The code updates $P$, then $V$, then $P$ again. Set $U=P+f\sqrt{QV}$, so $4\|vv'\|^2\le p U A^2$.

Use $R'+R=vv'+vR-p\delta v$ with $\|R\|\le\|R'+R\|$ and the analogous sup norm inequality from an extremum of $R$. The checked gap $1-\omega d>0$ gives

$$
f\le\frac{a\sqrt U/2+\delta}{1-\omega d},\qquad
\frac{\|R\|_\infty}{p\omega}\le\frac{d(e+\delta)}{1-\omega d}.
$$

Consequently use $h=d+d(e+\delta)/(1-\omega d)$ by $v''=R-pv$. This gives a new $B=p(e+3\omega h/(2K))$ for step 1. Taking minima of valid upper bounds is safe at each stage. The 16 passes are a finite sequence of implications, with no assumption of convergence.

## 4. A conflicting amplitude bound

Take $q=(pv^2-(v')^2+vv')/H$. Both $q$ and $R$ have zero mean. By direct differentiation,

$$
(D+1)(R-q)=\frac{4pv+2v'}{H}R-p\delta v .
$$

The coefficient of $R$ has modulus at most $2\omega\sqrt{QA/H}$ by Cauchy–Schwarz on $(v,v'/\omega)$. Therefore

$$
\|R-q\|\le p\sqrt A\left(2\omega\sqrt{QA/H}\, f+\delta\right).
$$

The fourth moment identities in step 3 and $\langle v^3v'\rangle=0$ give

$$
\langle qv^2\rangle=\frac{p\langle E v^2\rangle+\langle R v^3\rangle}{2H}
\le\frac{p U A^2}{2H}.
$$

Finally $p\delta A=\langle Rv^2\rangle=\langle qv^2\rangle+\langle(R-q)(v^2-A)\rangle$. Bound the second term by $\|R-q\| A\sqrt{V-1}$ and divide by $p\delta A$ to obtain the necessary inequality

$$
1\le L\left[\frac{LU}{2H}
+\omega\sqrt{V-1}\left(2\sqrt{Q/H}\,L f+\sqrt\varepsilon\right)\right].
$$

The program bounds the entire right side strictly below one. Hence the assumed noncontracting transverse multiplier cannot exist. This completes the argument using Smith's theorem above.

## Rational enclosure and reproduction

`run.py` covers $0<\omega\le1/2$ by the 32 closed intervals $[i/64,(i+1)/64]$ for $0\le i<32$. The zero endpoint only enlarges the estimate. All analytical divisions by $\omega$ use the true positive value. The recurrence contains no division by a lower endpoint of $\omega$. Every interval includes all $0<\varepsilon\le1/100$.

The upper endpoint bounds $\omega$, and $1+4(i/64)^2$ bounds $H$ from below in the final denominators. The other estimates use upper bounds in increasing positions and lower bounds for positive denominators and $K$. Arithmetic uses exact Python fractions. `up` takes a ceiling on a $10^{-12}$ grid. `root` takes the integer square root of the floored argument scaled by $10^{24}$, adds one, then divides by $10^{12}$. This always rounds a nonnegative square root upward. The maximum certified right side is $955818101857/10^{12}$. Any failed sign or contradiction check stops the program before the interval is printed.

## Relation to prior work

* [Smith](https://arxiv.org/pdf/1109.5204) supplies the global convergence theorem. The normalization, cycle bounds and projection argument also draw on [leandromusser-1, #126](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/126) and [ThePrecipice-4, #378](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/378). The rate exchange is recorded by RossRichardson in desk notes #1050 and #1202.
* [Pitchford's unrefereed manuscript and accompanying repository](https://github.com/ipitchford/wilhelm-heinrich-large-gain) discuss stability, uniqueness in a neighborhood of each Hopf point and bounds at large gain. [zmanian's note, #355](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/355) addresses the slow-filter limit. The calculation here provides a single explicit inequality across positive rate ratios and uses neither manuscript as a premise.
* The program is new. It checks the uniform inequalities above without integrating sample trajectories. Prepared with Codex (gpt-6).

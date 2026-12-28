# A certified region of uniqueness for the Wilhelm–Heinrich oscillator

The interval in claim.json counts geometrically distinct nonconstant periodic
orbits for each parameter vector in the region below. This is a partial result.
Put
\[
 t=\frac{\sqrt{\kappa_3\kappa_5}}{\kappa_3+\kappa_5},\qquad
 \eta=\frac{\kappa_1-\kappa_4}{\kappa_3+\kappa_5}-1,\qquad H=7/100.
\]
I prove uniqueness for all positive rates satisfying
\[
             0<\eta\le H^2t^5 .
\]
For instance, take \(p=6/100000\) and the closed rational box
\[
 [3+4p,3+5p]\times[1,2]\times[1,1+p]^3
\]
in the stated order of the five rates. Here \(p/(2+2p)\le\eta\le5p/2\)
and \(t\ge1/(2+2p)\). The function check_box verifies inclusion.

Run `python3 run.py` with the standard library. The computer checks the uniform
inequalities in this proof. The argument bounds the multipliers of **every**
possible cycle and uses connectedness of the union of the basins. It requires
no numerical approximation to a particular orbit or its section.

## Normalization and the uniqueness criterion

Divide rates by \(\nu=\sqrt{\kappa_3\kappa_5}\) using time \(\tau=\nu\,\mathrm{time}\).
Set \(b=(\kappa_1-\kappa_4)/\nu,\ c=\kappa_3/\nu,\ d=\kappa_5/\nu,\)
\(a=c+d=1/t,\ k=1+\eta,\ \delta=b-a=a\eta\). Thus \(cd=1,\ b=ak\).
Scale species to
\(X=\kappa_2\kappa_4 x/(\kappa_3\nu),\
Y=\kappa_2 y/\nu,\ Z=\kappa_2\kappa_5 z/(\kappa_3\nu)\).
With primes denoting time derivatives the equations become
\[
 X'=X(b-Y),\qquad Y'=c(Z-Y),\qquad Z'=d(X-Z).
\]
We may arrange \(c\le1\le d\) for the cycle analysis. Indeed for any periodic
\(X\) the periodic output \(Y\) solves
\((\partial+c)(\partial+d)Y=X\), where \(\partial=d/d\tau\).
Interchanging the filters preserves \(Y\) and gives a positive periodic
intermediate output by convolution. Explicitly the new intermediate species
is \(Y+Y'/d=Y+(c/d)(Z-Y)\). This invertible linear change conjugates the
equations locally along each cycle, preserving the multipliers too.
We prove uniqueness for the ordered system and use the bijection for the rest.
Boundary periodic solutions give no nonconstant cycles, by positivity of the
filters for positive input and linear decay for zero input.

We use [H. Smith, Theorem 1.1(c)](https://arxiv.org/pdf/1109.5204) for this
normalized system. When \(b>a\), all positive initial states outside the
one-dimensional stable manifold of the equilibrium approach periodic orbits.
This complement is path connected. Indeed the manifold is covered by countably
many smooth curve pieces. For each of two given points off it, the rays through
these pieces sweep out sets of three-dimensional measure zero by smooth
parametrization in two variables. A third positive point avoiding both sets
joins the two by segments in the complement. Consequently if every cycle is
hyperbolically attracting, their disjoint open basins cover a nonempty connected
set and exactly one cycle exists.

## A necessary inequality for a weakly attracting or unstable cycle

Consider any cycle of least period \(T\). Write \(u=\log(X/b)\),
\(C_0=Y-b,\ B_0=Z-b\), so \(u'=-C_0\). Period means, denoted by angle
brackets, satisfy \(\langle X\rangle=\langle Y\rangle=\langle Z\rangle=b\).
The variational matrix in coordinates \((u,Y,Z)\) is
\[
 \begin{pmatrix}0&-1&0\\0&-c&c\\dX&0&-d\end{pmatrix}.
\]
For two variational solutions let \(M_{ij}\) denote their minor on rows
\(i,j\). Writing \((p_1,p_2,p_3)=(M_{12},M_{13},-M_{23}/d)\), we get
\[
 p_1'=c(p_2-p_1),\quad p_2'=d(p_3-p_2),\quad p_3'=X p_1-a p_3.
\]
The period matrix here is strictly positive by the positive couplings around
the loop (use integrating factors starting with each basis vector).
Perron–Frobenius gives a positive solution multiplied by \(e^{\lambda T}\)
after one period, the spectral radius of the exterior square. Its eigenvalues
are the pairwise products of the original multipliers. Since one multiplier is
1, both transverse moduli are at most \(e^{\lambda T}\).

We will contradict
\[
                 \lambda\ge-\eta t/100.                         \tag{1}
\]
Set \(q=p_1'/p_1\), periodic with mean \(\lambda\) and \(q>-c\ge-1\).
Eliminating \(p_2,p_3\) gives
\((\partial+a)(\partial+c)(\partial+d)p_1=X p_1\).
Division by \(p_1\) yields
\[
 X-b=q''+2a q'+(1+a^2)q+\tfrac32(q^2)' + F-\delta,\qquad
 F=(2a+q)q^2.                                                    \tag{2}
\]
In particular, under (1),
\[
 0\le\langle F\rangle=\delta-(1+a^2)\lambda\le W\delta,\qquad
 \sigma^2:=\langle q^2\rangle\le S\eta,\qquad
 W=1+(1+t^2)/100,\quad S=W/(2-t).
\]

## Controlling a whole revolution

No two distinct points from the union of the cycle and the equilibrium
can be ordered in \((u,-Z,Y)\). In backward time
the differences of an ordered pair obey a cooperative linear equation with
strictly positive cyclic couplings by the mean value theorem. They become
strictly positive, after which the second difference grows at least
exponentially at rate \(d\), contradicting boundedness. This proves at once
that the projection onto \((u,C_0)\) is simple and avoids zero. At \(u=0\),
\(u'=-C_0\ne0\). Both signs of \(u\) occur by the mean of \(X\).
The crossings of the ray \(u=0,C_0>0\) all have the same orientation.
A simple closed curve has winding number of absolute value at most one,
so there is just one such crossing. In particular \(u<0\) is one arc.

A second simple projection avoiding zero is
\[
 P=a u-C_0,\qquad Q=-c B_0-d C_0.
\]
Its kernel has strictly ordered direction. We have
\(P'=Q,\ Q'=-P+a u-(X-b)\). Write \(\theta=\arg(P+iQ)\). With \(\beta=5/4\),
\[
 |P u|\le \beta t(P^2+Q^2).
\]
Indeed, if \(u C_0\le0\) then \(|u|\le t|P|\). Otherwise \(B_0\)
must have the same sign as \(C_0\) by nonordering, so
\(|C_0|\le c|Q|\le|Q|\) and \(|u|\le t(|P|+|Q|)\).
Use \(|PQ|\le P^2/4+Q^2\). The secant slope
\((e^u-1)/u\) lies between 1 and \(e^u\), including the continuous
interpretation at zero. Therefore
\[
 |\theta'+1|\le \beta t(\delta+|X-b|).
\]

To bound \(\int_0^T |X-b|\), take the negative arc of length \(L_0\).
For \(L_0>1\), shorten it by \(1/2\) at each end and convolve its indicator
on the real line with the unit-mass tent \(2(1-2|s|)_+\), then periodize.
The resulting \(g\) is supported on the original arc, lies in \([0,1]\)
and has integral \(L_0-1\). Its derivative is a difference of two shifted
tents, so \(|g'|\le2,\ |g''|\le8\) almost everywhere with \(g'\) continuous.
For \(L_0\le1\) take \(g=0\). In either case
\[
 \tfrac12\int_0^T |X-b|=\int_{u<0}(b-X)\le b+\int_0^T g(b-X).
\]
Integrate (2) against \(g\) by parts. The last integral is at most
\(T[(9+4a+a^2)\sigma+3\sigma^2+(W+1)\delta]\).
As \(|\int\theta'|\le2\pi\), this proves
\[
 (1-\mathrm{loss})T\le 44/7+2\beta k,\qquad
 \mathrm{loss}=\beta[\eta+2H\sqrt S\,t^{3/2}(9t^2+4t+1)
                  +6S\eta t+2(W+1)\eta].
\]

Next \(X-b=-(\partial+c)(\partial+d)u'\).
Let \(K=(\partial+c)^{-1}(\partial+d)^{-1}\) on periodic inputs,
using causal convolution from the infinite past. Its kernel is nonnegative
of mass one. The kernel of
\((\partial+a)K=(\partial+d)^{-1}+dK\) is nonnegative of mass \(a\),
and \(\partial K=(\partial+d)^{-1}-cK\) has kernel of absolute integral at
most \(2c\le2\). Apply \(K\) to (2), using
\(K(\partial^2+2a\partial+1+a^2)=I+a(\partial+a)K\).
Convolution bounds on period averages give
\[
 \langle |u'|\rangle\le(1+a^2)\sigma+3\sigma^2+(W+1)\delta
 \le \sqrt t\, L,\qquad
 L=(1+t^2)H\sqrt S+3SH^2 t^{9/2}+(W+1)H^2 t^{7/2}.
\]
Thus \(\|u\|_\infty\le m=T\sqrt t\,L/2\) by total variation and the
presence of both signs. With \(\mathcal N(u)=e^u-1-u\) we now have
\[
 |\theta'+1|\le \beta(\eta+k e^m m/2)=:\mathrm{angle}.
\]
The computation checks this is below one. The simple projection consequently
winds once clockwise, and \(|\omega-1|\le\mathrm{angle}\) for
\(\omega=2\pi/T\). In particular this period bound concerns the fundamental
frequency, even if a trajectory were initially suspected to make many turns.

## Bounding the Fourier series

Use Fourier coefficients at frequencies \(n\omega\), with norm
\(\|v\|=\sum_{n\in\mathbb Z}|\widehat v_n|\), finite by smoothness.
This norm is submultiplicative by convolution. For real \(v\) write
\([v]_n=2\widehat v_n\) for \(n>0\), so \(|[v]_n|\le\|v\|\)
and \(|[v]_n|\le 2\langle|v|\rangle\). After translation write
\(u=x_1+v,\ x_1=R\cos(\omega\tau),\ R=|[u]_1|\), with \(v\) off the
first harmonic. Put \(w=1-\mathrm{angle},\ z=1+\mathrm{angle},\
D=4w^2-1\). These are bounds, with \(w>0,\ D-\eta>k\) checked.

By Parseval, \(|[q]_1|\le\sqrt{2}\sigma\). Apply this and the mean
bounds on \(q^2,F\) to the first harmonic in (2) to get
\[
 t|[X]_1|\le \sqrt{2S\eta}\,\mathcal T/t + (2W+3\omega t S)\eta,
 \quad
 \mathcal T^2=(1+(1-\omega^2)t^2)^2+4\omega^2 t^2.              \tag{3}
\]
On the other hand \(t[X]_1=(\omega^2-i\omega t(1-\omega^2))R\)
by the filter equation. Thus \(R\le r t^{3/2}\) with
\[
 r=\frac{\sqrt{2S}H\sqrt{(1+(z^2-1)t^2)^2+4z^2t^2}
                   +(2W+3zt S)H^2t^{7/2}}{w^2}.
\]

The oscillator equation is
\[
 ((1+t\partial)(1+\partial^2)+\eta)u=-k\mathcal N(u).          \tag{4}
\]
Define \(\mathcal B\) to be the multiplier which is zero at \(n=\pm1\)
and otherwise equals
\[
 \frac{-k}{(1+i n\omega t)(1-n^2\omega^2)+\eta}.
\]
It has norm at most one. At zero its value is \(-1\), and for \(n\ge2\)
the denominator has modulus at least
\(n^2 w^2-1-\eta\ge (n^2-1)(D-\eta)/3\).
Using \(\sum_{n=2}^\infty 1/(n^2-1)=3/4\), and the sup bound for
each Fourier coefficient of \(\mathcal N(u)\), we obtain
\[
 \|u\|\le A=R+\left(1+\frac{9}{2(D-\eta)}\right) k e^m m^2/2.
\]
Here and below the program uses upper bounds for positive quantities
such as \(R\) on right hand sides. Since \(v=\mathcal B\mathcal N(u)\),
we may replace \(A\) five times by \(\min(A,R+e^A A^2/2)\).
With \(e_*=1/(1-A)\ge e^A,\ \alpha=e_*A/2<1\), we have
\[
 \|u\|\le R+\alpha\|u\|,\qquad
 \|u\|\le JR,\quad J=(1-\alpha)^{-1},\qquad
 \|v\|\le\|\mathcal N(u)\|\le VR^2,\quad V=e_*J^2/2.
\]
In particular \(R>0\). By (4) at the first harmonic,
\(|\omega-1|\le|1-\omega^2|\le\eta+kVR\).
The program uses this to tighten angle and repeats the bounds twice.

## A fifth-order error estimate

Set \(v_2=\mathcal B(x_1^2/2)\) and
\(v_3=\mathcal B(x_1v_2+x_1^3/6)\). Direct norm estimates give
\[
\begin{aligned}
 \|v_2\| &\le B R^2,& B&=1/4+k/(4(D-\eta)),\\
 \|v-v_2\| &\le C R^3,& C&=(J+1)V/2+e_*J^3/6,\\
 \|v-v_2-v_3\| &\le G R^4,&
 G&=C+V^2/2+V(J^2+J+1)/6+e_*J^4/24.
\end{aligned}
\]
For \(B\) use the constant and second harmonics. For \(C\) subtract
\(x_1^2/2\) inside the multiplier, factor the difference of squares,
and bound the exponential tail. For \(G\) the quadratic terms left
are \(x_1(v-v_2)+v^2/2\), and the difference of cubes factors with
a factor \(v\). In general the tail from degree \(j\) has norm at
most \(e_*\|u\|^j/j!\).

In \(\mathcal N(u)\) keep the terms
\[
 x_1^2/2+x_1v_2+x_1^3/6+
 x_1v_3+v_2^2/2+x_1^2v_2/2+x_1^4/24 .
\]
The discarded norm is at most \(E R^5\), where
\[
 E=G+C(V+B)/2+C/2+V^2/2+V^3 R/6+VJ^3/6+e_*J^5/120 .
\]
Indeed the quadratic remainder is
\(x_1(v-v_2-v_3)+(v^2-v_2^2)/2\), the cubic remainder is
\(x_1^2(v-v_2)/2+x_1v^2/2+v^3/6\), and for the fourth powers use
\(\|u^4-x_1^4\|\le4\|v\|(JR)^3\).

Only \(x_1v_2+x_1^3/6\) among the retained terms has first harmonic,
since \(v_2\) has even modes and \(v_3\) odd modes. Put \(D_*=4\omega^2-1\).
The mean of \(v_2\) is \(-R^2/4\) and its second harmonic is \(2Z_*R^2\)
where
\[
 Z_*=\frac{k}{8(D_*-\eta+2i\omega t D_*)}.
\]
Hence with \(n_*=[\mathcal N(u)]_1/R^3\),
\[
 |n_*+1/8-Z_*|\le ER^2,\qquad
 |n_*|\le N=1/8+k/(8(D-\eta))+E R^2.
\]

## Contradiction and numerical verification

Equation (4) gives
\[
 (1+i\omega t)(1-\omega^2)+\eta=-kR^2 n_*,
 \qquad |1-\omega^2|\le f t^2,\quad f=H^2 t^3+k N r^2 t.
\]
Eliminate \(1-\omega^2\) by subtracting the imaginary part divided by
\(\omega t\) from the real part. This gives
\[
 \frac{\eta}{kR^2}=-\Re n_*+\frac{\Im n_*}{\omega t}
 \le \frac18-\frac{k(3D_*-\eta)}
 {8((D_*-\eta)^2+4\omega^2t^2D_*^2)}
       +E R^2(1+1/(\omega t)).
\]
In the subtracted fraction the numerator is at least \(3D_*\) since
\(3D_*>1+\eta\). The denominator is at most \(8D_*^2(1+4\omega^2t^2)\).
Thus the first two terms together are bounded above by
\[
 \frac{(\omega^2-1)/D_*+\omega^2 t^2}{2(1+4\omega^2t^2)}.
\]
With \(s=1+f t^2\), this proves
\[
 \eta\le U t^2 R^2,\qquad
 U=k\left(\frac{f/D+s}{2(1+4(1-f t^2)t^2)}
                         +E r^2(t+1/w)\right).
\]
Finally \(t[X]_1=k(R+R^3 n_*)\). Its modulus is at least
\(R(1-NR^2)\) when the parenthesis is positive. Compare with (3),
substitute the upper bound for \(\eta\) and divide by \(R\).
A necessary inequality for (1) is
\[
 1-NR^2\ \le\
 \sqrt{2S U((1+f t^4)^2+4s t^2)}
       +(2W+3\sqrt{s}\,t S)U t^2 R .
\]
The computation verifies that the left side exceeds the right by
more than \(7/100\) throughout the region.

All interval checks are one-sided rational bounds. The code covers
\(0<t\le1/2\) by 64 closed intervals of width \(1/128\) including the
limiting endpoint zero in the estimates after powers of \(t\) cancel.
On each interval \([l,h]\) it replaces positive factors by upper bounds
using \(h\) and \(\eta\le H^2h^5\). It uses \(l^2\) for the positive
factor \(t^2\) in the lower bound for \(1+4\omega^2t^2\), and subtracts
upper bounds to get lower bounds such as \(w\).
The functions up and root round toward larger rationals on a grid of
spacing \(10^{-15}\), using integer floor division and integer square
root. For \(0\le x<1\), exp_bound uses \(e^x\le1/(1-x)\).
All required sign checks and the final strict comparison run before output.
In particular the test includes arbitrarily small nonzero amplitudes.

This excludes (1) and proves strict transverse attraction for every cycle.
For an explicit uniform multiplier bound on the rational box, the same
angle estimate for (1) alone need not apply to attracting cycles.
Instead, multiplying \(u'''+a u''+u'+X-b=0\) by \(u'\) and integrating
gives \(\int (u'')^2=\int (u')^2\). By the zero mean of \(u'\) and
Parseval, \(T\ge2\pi>6\). Hence both transverse moduli are at most
\(1-\epsilon\) with
\[
 v_*=\frac{6p}{100(2+2p)^2},\qquad \epsilon=\frac{v_*}{1+v_*},
\]
using \(e^{-v_*}\le1/(1+v_*)\). The basin argument above completes
the proof. The claim does not address the maximum outside this strip.

## Limits of this method

The global projection and identity (2) hold for arbitrary excess above
Hopf. The current proof needs the period and variation estimates to make
the second harmonic safely invertible with a small norm. For example,
in a separate trial with \(H=8/100\) on \([63/128,1/2]\), the initial
lower frequency bound was about \(0.6234\), giving \(D-\eta\) about
\(0.5541\) against \(k=1.0002\) in the interval estimates. This loses the
unit norm bound before the frequency refinements even start. Farther away,
the period estimate itself can lose positivity of \(1-\mathrm{loss}\).
These are limitations of the estimates and supply no evidence for a
second orbit.

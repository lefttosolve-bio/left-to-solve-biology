# Extending the global basin below the Abernathy threshold

**Part (b), partial computer-assisted result for independent review.** Submitted by @yizhizhangxiu. The finite checks use Python integer and rational arithmetic. The analytic argument below requires mathematical review. There is no Lean claim.

For the exact constants in the [problem](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture) write $d=3.22581$, $e=1.12903$, $h=7.41935$, $c=13579.6$, $\beta=30.1451d$, $n=N/h$, $B=\beta/h$, $C=c/e$. We study
$$
 U'=U(1-U-I-E-V),\quad I'=UV-(d+E)I,\quad
 E'=cI-eE,\quad V'=hn+\beta I-hV.
$$

**Theorem proposed for review.** For every real $0.000814158938\le N<N_0$ there is exactly one positive nonconstant periodic orbit up to phase. It is hyperbolically attracting. Every nonnegative solution with $U(0)>0$ outside the global stable manifold of the positive equilibrium tends in distance to that orbit.

**Scope and provenance.** Compare [@rdrd111, desk 7774](https://github.com/rdrd111/left-to-solve-biology/blob/daa09f1b5532da2d0e1fa3f45fd511a248f623a3/notes/oncolytic-virotherapy-abernathy-conjecture/rdrd111-5.md), which states the same basin conclusion from 0.0008164. The additional interval relative to that candidate is $[0.000814158938,0.0008164)$. No priority claim is made for the overlapping range, the underlying strategy, or local continuation. See also [part (a), PR 502](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/502), [PR 353](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/353), [PR 497](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/497), desk 6288 and the [original paper](https://doi.org/10.3934/math.2020265). This note adapts the submitter-supplied research archive (rounds 53–57 and subsequent refinements). Codex assisted with audit, English exposition, additional inequalities and replay. The argument uses the archive's SOS data, four separate history-dependent face corrections and a seventh-degree scalar energy. The conclusion below the displayed interval remains open in this work.

## 1. Parameter and spectrum

Set $s=I_*/U_*$, $D=(1+s)(1+Cs)$ and $K=d(1+C)+C+Bd$. Direct substitution gives
$$
 u=(1-ds)/D,\quad i=su,\quad E_*=Ci,\quad V_*=n+Bi,\quad n=s(Ks-B+d)/D.
$$
On $((B-d)/K,1/d)$ this last function increases from zero to one (differentiate the quotient, using $Ks>B-d$). For the monic characteristic polynomial with successive coefficients $p,q,f,g$, put $H=pqf-f^2-p^2g$. The substitution from the positive half-line to the physical interval in roots53.py clears the denominators with positive factors. Degrees are at most ten by the displayed formulas in values(). Forward differences at eleven integers recover all coefficients exactly. The four coefficients are positive and the last polynomial has negative constant and otherwise nonnegative coefficients with a positive higher term. Hence there is exactly one simple zero. The independent characteristic recurrence in verify53.py brackets it by opposite signs. At this point $s_0$ the quadratic factors are $\lambda^2+f/p$ and $\lambda^2+p\lambda+q-f/p$. The second has distinct negative roots. Below it there are no imaginary roots since those would force $H=0$ or $g=0$.

Use $\tau=s_0-s$ and $t=2.10\,10^{-7}$. The outward endpoint tests in verify_new.py give $N(s_0-t)<0.000814158938$ and $0.000819194611143281390411<N_0<0.000819194611143281390412$ from the refined interval. We prove the assertion on $0<\tau\le t$. All decimals in inequalities denote rationals.

## 2. Compact interior dynamics

The vector field points inward or tangent at the coordinate faces. Positivity of U follows by integration. The sum $U+I$ has derivative at most $U(1-U-I)-dI$. Thus its limsup is at most one (strict negative bound on each compact strip above one). Linear filtering bounds E and V and gives global existence. Every omega set is compact, invariant, and supports complete bounded trajectories. On them V minus n and E are convolutions of I with $\beta e^{-hv}$ and $ce^{-ev}$ on $v\ge0$.

At an I maximum $m>0$ on this set, divide the I equation by m and use $0\le I(-v)\le m$. A necessary condition is
$$
 d\le M n_H/m+\int_0^\infty (M\beta e^{-hv}-mc e^{-ev})_+\,dv
$$
for any upper bound M on U, with $n_H=.000111$. The right side decreases with m. With $M=1$ verify57.py excludes $m\ge.0031$ by upper rectangles and alternating exponential bounds, cutting off once the integrand stays zero. Then $V<.041$. For $J=I+E^2/(2c)$ we have $J'\le M V_{\max}-2eJ$, so $E<22.3$. On sufficiently late tails these strict bounds hold. For $L=\log U-kI-E/e-lV$,
$$
 L'=1-U-lhn+(kd-1-C-l\beta)I+kEI+(lh-1-kU)V.
$$
With $(k,l)=(4000,6)$ it is uniformly increasing while $U\le.01$. Entry through that level bounds the possible loss of log U by 33 and an initial sojourn below must end. Hence U stays away from zero. The positive input and filters then imply strict interiority on the omega set. The same reasoning covers positive periodic orbits.

Let X be any such omega set. For $x=U/M$, $S=I/U$, $w=V-n$ one has
$S'=n+w-(d+1-n)S+US+US^2+wS$.
The recurrence upper in bounds53.py constructs nonnegative polynomials below $S,E,w$ and G below $U+I+E+w$. Put $\eta=1-.00010970$. Start with $S_0\le(1-\eta)/(d+\eta)$. If $Y'+bY\ge F(x)$ and $bP+x(\eta-G)P'\le F$ with $P'\ge0$, integration from the infinite past gives $Y\ge P$. At degree j take the coefficient of F plus $\sum_{k=1}^{j-1}G_k(j-k)P_{j-k}$ divided by $b+j\eta$, rounded down. First apply to E and w using $I=MxS$, then update G, then S with $b=d+\eta$ using previous S and updated w. Omitted higher terms have favorable sign for every nonnegative x. The sum of G coefficients exceeds $\eta$ for $M=.435$, contradicting a U maximum with $x\ge1$. Repeating the integral and J tests gives
$$
 I<.000575,\quad E<6.34,\quad V\le n_H+B(.000575).
$$
Minimize L on X with $(k,l)=(4580,28)$. At the minimum $U>.044$, giving $U>.044\exp(-8.55)>.000008$ throughout X.

## 3. Additional physical constraints

At the maximum of S its equation implies $S\le.00204$ using the preceding box. At the minimum of $V/I$ the derivative is at least $\beta+(d-h)V/I-M(V/I)^2$, positive up to 10.6. Also $E\ge c w/\beta$. The tangent bounds for J follow from $(E-a)^2\ge0$. The remaining linear cuts in global_new.py integrate
$$
 I(-v)\ge I(0)-Mn_Hv-Mw(0)(e^{hv}-1)/h,\qquad
 I(-v)\le I(0)e^{(d+6.34)v}
$$
against the E and w kernels respectively, bounding the latter tail by its box. The first follows from $I'\le MV$ and $w(-v)\le e^{hv}w(0)$. For a small current U also $U(-v)\le U(0)e^{5.79v}$. Use $I\le.00204U$ in the w filter for all past times and in the E filter up to 1.6, then use the E box. This gives slice_box. Exact four-facet intersections suffice for the bounded polytope because a convex quadratic attains a maximum at a vertex.

## 4. A global energy and its stationary points

Write deviations as $\operatorname{diag}(.2,.0001,1,.001)Ty$ with $y=(a,b)$, two coordinates per block, $r=|a|$, $z=|b|$. The columns of T are the real and imaginary parts of the critical eigenvector and the two real stable vectors. Fixing the last component and solving the last three rows suffices by singularity and the invertible minors in transform(). Thus
$$
 y'=J_0y+Q(y)+\tau L_1 y,
$$
where the center rotates clockwise at $\omega\in(1.18,1.19)$, the stable rates exceed 11 and 1.73, Q is homogeneous quadratic, and slope() encloses the exact divided difference at every parameter. Write $D_F p=\nabla p\cdot F$. For each source f of degree k, hom solves $D_{J_0}p+f=m r^k$. On each fixed stable monomial the rotation generator shifts by a strictly negative scalar unless the monomial is constant. Only even pure center degree has a kernel, spanned by the radial power. Set its first pure coefficient in p to zero and solve also for m. All inversions use interval elimination with pivots excluding zero.

Put $X_1=(Ty)_1$, $\delta=.2X_1/u$, and
$$
 A=p(y)+H(u/.2)(\delta-\log(1+\delta))+\tau(b_2+b_3).
$$
Here H is the entropy coefficient, unrelated to the earlier determinant. verify_global reads the polynomial and Gram factors from the single JSON file. At criticality fix() makes the total quadratic center part radial and removes quadratic cross terms. It then cancels the pure center cubic derivative by solving the four cubic equations including the entropy Taylor term. These are exact cancellations by construction. The entropy derivative is $X_1(-.2X_1-.0001(Ty)_2-(Ty)_3-.001(Ty)_4)$ at every parameter. Thus only p contributes to the parameter correction. With $g=D_{L_1}p$, use hom on $g_2$ and $g_3+D_Qb_2$ to get $b_2,b_3$ with resonances $c_2,0$. The extra derivative is exactly
$$
 \tau(c_2r^2+g_4+D_Qb_3)+\tau^2 D_{L_1}(b_2+b_3).
$$

The critical negative derivative equals $50z^2+r^4+b_1^4+b_1^2b_2^2+b_2^4$ plus nine sums of squares times the constant one and the eight box slacks, plus a residual (here the two subscripted b entries in the quartic denote stable coordinates). The Gram matrices are products of supplied factors with their transposes. Their monomial list omits linear center terms. The residual has no quadratic term involving a center variable and no pure center cubic, by the preceding cancellation. Every remaining monomial through degree four is bounded by $z^2+r^4+b_1^4+b_1^2b_2^2+b_2^4$ in stable-coordinate notation. For example use $r^2 z\le(r^4+z^2)/2$ and the maximum absolute coordinate for quartics. Degree five costs at most 210 times that bound by the box and inverse matrix. The weighted coefficient error is below .001. Hence the retained dissipation is at least
$$
 49.999z^2+.999(r^4+.75z^4)
$$
before face losses and parameter corrections.

Only the lower U slack can fail. Its negative part is at most $5[u(s)-u(s_0-2\,10^{-9})-U]_+$. On the four U slices with endpoints $(8,46,86,126,179)10^{-6}$ its bounds are $(847,657,457,257)10^{-6}\tau/t$ respectively, by the divided difference bound and negative intercept. Above these slices it vanishes. Multiply this cost by the nonnegative SOS multiplier. For a cubic cost $j r^2 z$ spend $z^2+j^2r^4/4$. Charge the other cubic costs to $z^2$ with the individual slice radii. The four remaining stable coefficients all exceed 10, checked separately even when a common upper bound is used for the quartic loss. This distinction matters because combining the worst loss with the widest box is insufficient.

Here are the finite sign tests and how they imply localization.

* Write $m=\max(r,z)$. The quadratic parameter terms and the second-order cubic term together cost at most $.463m^2+.046m^4$ by the norm tests and $m^3\le m^2+m^4$. For $z\ge.20r$ divide the remaining lower bound for $-A'$ by $m^2$. It has a stable contribution minus .463 and a quartic coefficient times $m^2$. ray_certificate uses both ratios ($z/r$ or $r/z$) on their respective domains. It bounds this coefficient below by Bernstein coefficients. A positive facet projection bounds m above by slack divided by projection. On a deficient slice the displacement of U also gives a lower bound. Use the upper radius for negative quartic coefficients and the lower for positive ones. Its quick test instead transfers a multiple of $z^4$ to the stable budget using the known z cap. Both ray orientations are tested. For a deficient face the upper polynomial for the derivative interpolates between zero and t since the deficit is bounded linearly, the squared completion cost scales at most linearly, and the other unsigned costs can be retained at both endpoints. All these tests exclude stationary points away from the origin.
* On a deficient face with $z\le.20r$, the first row of T forces $r>2.37$. The joint quartic check axis_prove retains at least $.083r^4$, exceeding $.463r^2$. It uses the largest deficit on the nonnegative full multiplier, the largest completion loss and the positive slice-specific stable coefficients.
* Otherwise for $\eta=z/r\le.20$, stationarity requires
$$
 (.999-tG(\eta))r^2-t^2D_3(\eta)r+49.999\eta^2
 \le t c_2+t^2D_2(\eta).
$$
Here G bounds $(g_4+D_Qb_3)/r^4$ from above and $D_j$ bound $D_{L_1}b_j/r^j$, grouped by stable degree with negative upper coefficients replaced by zero. The coarse quadratic first gives $r<1.15$ and then $\eta<.095$. The code takes 120 ratio intervals and 256 center arcs. On each it solves the relaxed quadratic for an upper radius and uses the same arc to bound A. For the entropy use $\delta^2\int_0^1 v/(1+v\delta)\,dv$. Bound linear stable terms by Euclidean support. For a radial upper polynomial $c_2 x^2+c_3 x^3+c_4 x^4$ scaled to the unit interval the Bernstein upper bound is the maximum of $0,c_2/6,c_2/2+c_3/4,c_2+c_3+c_4$. The results are $r<.606$, $z<.025$, $A<130.099$.

The two faces of $r\le.838,z\le.145$ have $A\ge130.11$. For this test $|\delta|\le.35$, so retain the entropy lower polynomial $\delta^2/2-\delta^3/3+\delta^4/(4(1+.35))$ by the same integral. faces_prove checks it at both parameter correction endpoints with interval coefficients throughout. In these tests each quadrant is parametrized by rotations of $((1-v^2)/(1+v^2),2v/(1+v^2))$. The optional midpoint enclosure uses angular speed $2/(1+v^2)$. Nonnegative Bernstein coefficients certify the sign by the partition of unity, with recursive subdivision when needed.

A maximum of A on X is stationary along its complete trajectory. Therefore the entire set has energy below the face value and intersects the interior. Connectedness of an omega set (nested closures of continuous tails) puts all of X inside. This also applies to a periodic orbit taken as its own omega set.

## 5. Two cones and a smaller cylinder

Use the norm $\max(r,|b_1|/e_1,|b_2|/e_2)$ with positive weights. In anisotropic.py the quadratic block Jacobian is linear in the input. Its center contribution in Frobenius norm is bounded by the square root of the largest two-column Gram eigenvalue times the center radius. The stable contribution is maximized at rectangle corners by convexity. For comparison with zero halve the quadratic bound by homogeneity. Denote the resulting block gains by $k_c,k_1,k_2$ and the stable decay lower bounds by $\lambda_i$. For $B=\max_i |b_i|/e_i\ge r$,
$$
 D^+B\le-\min_i(\lambda_i-k_i/e_i)B,\qquad r'\ge-k_c B
$$
at positive r, with the norm comparison understood one-sidedly. The first decay rate exceeds $k_c$. Thus $B>r$ would persist backwards with unbounded growth. Use first $(.05,.255)$ and then $(.046,.237)$ with the preceding rectangle to bound all complete trajectories in X.

Define
$$
 W=r^2+p_3+p_4+p_5+p_6+p_7+\tau(p_2+p_{31}).
$$
Use hom successively on $D_Qr^2,D_Qp_3,\ldots,D_Qp_6$ for degrees 3 through 7, then on $D_{L_1}r^2$ and $D_{L_1}p_3+D_Qp_2$ for the last two corrections. Consequently
$$
 W'=m_4r^4+k_6r^6+f_8+\tau(m_2r^2+\sum_{j=4}^7 F_j)+\tau^2(G_2+G_3),
$$
where $f_8=D_Qp_7$, $F_4=D_{L_1}p_4+D_Qp_{31}$, $F_j=D_{L_1}p_j$ for higher j, and $G_2,G_3$ are the two parameter corrections differentiated along $L_1$. Here $-.0407<m_4<-.0406$ and $5360<m_2<5375$.

On X, restricted_certificate checks $W'<0$ for $.178\le r\le.838$ in 360 bins. Divide by $r^4$, keep common stable monomials in $b/r$ together and enclose $\tau(m_2+\tau(G_2+G_3)/r^2)/r^2$ above by a linear bound using the lower bin radius. Where the first bound fails, bisect stable rectangles and exclude only those outside the stable disk or above the proven energy ceiling using the entropy lower polynomial. Both endpoint comparisons use the same enclosing coefficients. Thus a maximum of W on X lies at $r<.178$, with $W<.03874$. The sharper comparison at $r=.220$ exceeds the computed upper gate. Connectedness again yields $r<.220$ and hence $z<.065$.

## 6. Invariant graph, entry and contraction

Clip the input of $Q+\tau L_1$ by metric projection onto the center disk of radius .220 and each stable interval $[-.065,.065]$ separately. These projections are nonexpansive in the weighted block norm. Use $(e_1,e_2)=(.045,.166)$ and the full derivative bounds. For prescribed $a(0)$ solve the variation-of-constants equations on negative time, integrating the center from zero and each stable coordinate from minus infinity. In the supremum norm weighted by $\exp(.44s)$ at time $s\le0$, the Lipschitz constant is bounded by
$$
 \max\{k_c/.44,\ k_i/[e_i(\lambda_i-.44)] : i=1,2\}<1.
$$
This gives a graph $b=g(a)$ through zero by uniqueness and time translation. Every bounded complete trajectory of the clipped equation belongs to it. The cone argument applied to differences gives $|\Delta g_i|\le e_i|\Delta a|$, since backward growth outside the cone exceeds .44. Comparing for an infinitesimal forward step with the graph solution at the same a gives
$$
 D^+\max_i |b_i-g_i(a)|/e_i\le
 -(\min_i(\lambda_i-k_i/e_i)-k_c)\max_i |b_i-g_i(a)|/e_i.
$$
The rate exceeds .1. On the graph inside the center disk there is no clipping.

Put $u_W=W/r^2$, $D_r=r\partial_r$. For a monomial of center degree j and stable degree l divided by $r^2$, its absolute majorant along a ray is its coefficient modulus times the stable weights with their respective powers times $r^{j+l-2}$. Multiply this bound by $|j-2|+l$ for its logarithmic radial derivative, by the Lipschitz estimate almost everywhere. The alternative bound $\min(j+l+2,j+l-2+2l)$ used for the remainders is also valid by differentiating either before dividing or after writing $b/r$. The revised wbound explicitly includes the stable dependence. We verify $2|u_W-1|+|D_ru_W|<2$ throughout, so W increases strictly on every ray.

Take $L=110000$, $H=170000$. The disk rim has $W>H\tau$. Each ray therefore crosses both levels exactly once. For $W\le L\tau$ iteratively bound r from above by the square root of $Lt/(1-\sup(1-u_W))$. This is the same cap as at the inner gate. Then $0\le r^2/\tau\le L/(1-\sup(1-u_W))$. For $W\ge H\tau$ use $0\le\tau/r^2\le(1+\sup(u_W-1))/H$ on each of 24 radial bins. The additional exterior() tests bound $W'/(\tau r^2)$ strictly above zero in the first region for positive r and $W'/r^4$ strictly below zero throughout the second. These are uniform strict bounds for fixed positive parameter. Consequently every nonzero forward graph trajectory remaining in the disk reaches the closed annulus in finite time, by exponential growth of W below it and strict decay bounded away from zero above it. The annulus is forward invariant and lies in the positive physical region by the row tests on T.

Use clockwise angle $\theta$, speed v, and $F=W'/r^2$. The angular estimates follow by projecting the center perturbation onto the angular unit vector and dividing by r. In the annulus $v>0$ and
$$
 \frac{d\log W}{d\theta}=\frac F{u_W v},\qquad
 D_r\frac F{u_W v}=
 \frac{D_r F-F(D_r u_W/u_W+D_r v/v)}{u_W v}.
$$
The last 80 bins cover $r^2/\tau$ using the two level bounds. In each bin fmax bounds $|F|/\tau$, D_F bounds $-D_r F/\tau$ from below, and dv bounds $|D_r v|$ by $3 V_q r+2V_l t$. Dividing by the upper bound for $D_r\log W=2+D_r u_W/u_W$ gives a one-sided slope at most $-200\tau$ as a function of log W. Absolute continuity on each radial segment allows integration of the almost-everywhere estimate. The closed section maps into itself with contraction factor at most $\exp(-400\pi\tau)$. Its unique fixed point gives the cycle. No higher period is possible by contraction.

On a local section use coordinates $(\log W(a,g(a)),b-g(a))$. They are locally bi-Lipschitz by the positive radial lower bound. The original smooth return map is defined near the fixed point because the orbit lies strictly inside the unclipped region. Its transverse error shrinks by a factor $q<1$ since return time has a positive lower bound. The first-coordinate error is at most $p$ times its previous value plus C times the transverse error for some $p<1$, by graph contraction and local Lipschitz continuity. Weight the latter error by any constant above $C/(1-q)$. The resulting distance to the fixed point decreases geometrically. Taking difference quotients of each iterate in smooth coordinates gives the same exponential bound up to a fixed factor on powers of the return derivative. All nontrivial Floquet multipliers are strictly inside the unit circle.

Finally, if X contains a nonequilibrium point, its forward trajectory lies on the graph, enters the annulus and accumulates on the cycle. Local attraction then brings the original trajectory to that cycle. Otherwise X consists solely of the hyperbolic equilibrium, exactly the stable-manifold exception. Applying this to any positive periodic solution proves uniqueness.

## 7. Replay and limits

The following files are the complete finite certificate. Save each fenced block under the indicated basename in one empty directory. With Python 3.10 or newer, standard library only, run

    python -E -B -S verify57.py
    python -E -B -S period_new.py

Both must exit zero with assertions enabled. The second run includes the root refinement, SOS identity and geometric tests. R uses integer endpoints in units of $10^{-38}$ with outward rounding. Other bounds use Fraction, integer square roots and rational Taylor bounds. Printed floating values are diagnostic only. The negative pair printed as “faces” is an unused coarse lower estimate. The decisive tests are the two “signed corrected faces” checks. Look for “PASS: signs on entire complement of annulus” and the final 80-bin PASS with scaled lower bound approximately 348.12. Only the inequalities encoded by the checker are machine-checked. In particular the passage from compactness to attraction above is analytic. The scope excludes the endpoint and smaller parameters below the stated lower bound.

## Certificate files

### anisotropic.py

SHA-256 (original bytes) 07e0b258b662e5af49c28d431759a7a73bbb2d589785a4ede5eb8cb365fae7be

```python
"""Three blocks: center, fast scalar, slow scalar, with separate clipping bounds."""
from verify_new import Q,Q2,J0,L1,r,S,dot,norm,add,units,product,R
q=Q
def sq(x):
 vals=[x.a*x.a,x.b*x.b]
 if x.a<=0<=x.b:vals.append(0)
 return R(min(vals)//S,-((-max(vals))//S))
def hi(x):return q(x.b,S)
def sqrtp(x):
 assert x.b>=0
 return R(max(0,x.a),x.b).sqrt()
def block(J,K,k):
 out=[]
 for i in J:
  for j in K:
   out.append(Q2[i].get(add(units[j],units[k]),r(0))*(2 if j==k else 1))
 return out
def block_derivative(J,K,R0,Z0,old=None):
 mats=[block(J,K,i) for i in range(4)]
 gp=[dot(a,a) for a in mats[:2]]
 off=dot(mats[0],mats[1])
 eig=(gp[0]+gp[1]+sqrtp(sq(gp[0]-gp[1])+4*sq(off)))/2
 sta=max(hi(sqrtp(sum((sq(s*a+t*b) for a,b in zip(mats[2],mats[3])),r(0))))
          for s,t in product((-1,1),repeat=2))
 ub=sta*Z0
 if old is not None:
  a0,b0=(r(min(Z0,w*R0)) for w in old)
  rect=max(hi(sqrtp(sum((sq(s*a*a0+t*b*b0) for a,b in zip(mats[2],mats[3])),r(0))))
           for s,t in product((-1,1),repeat=2))
  ub=min(ub,rect)
 return hi(sqrtp(eig))*R0+ub
def graph(R0,Z0,t,w1,w2,qfactor=q(1),old=None):
 widths=(q(1),w1,w2); ix=((0,1),(2,),(3,))
 G=[[block_derivative(J,K,R0,Z0,old) for K in ix] for J in ix]
 linear=[sqrtp(sum((sq(r(q(norm(L1[i]),S))) for i in J),r(0))) for J in ix]
 gains=[qfactor*sum(x*y for x,y in zip(row,widths))+t*hi(lin) for row,lin in zip(G,linear)]
 assert all(J0[i][j].a<=0<=J0[i][j].b for i in range(4) for j in range(4)
            if i!=j and (i>=2 or j>=2))
 assert J0[2][2].b < -11*S and J0[3][3].b < r('-1.73').a
 lam=[q('11'),q('1.73')]
 return gains,lam

```

### bounds53.py

SHA-256 (original bytes) 0bae0cdbf7d9465947970cdb25133cf4e489828ea6ac44d3c441cf0581fd534e

```python
from fractions import Fraction as Q
if not __debug__: raise RuntimeError('assertions required')
def upper(M,n='0.0001104',N=1500):
 T=10**32
 def q(v):
  x=Q(v)*T;assert x.denominator==1;return int(x)
 m=q(M);eta=T-q(n);d,e,h,c,b=map(q,['3.22581','1.12903','7.41935','13579.6','97.242365031'])
 s=[T*q(n)//(d+eta)];g=[0];a=[0];w=[0];tot=0
 for j in range(1,N+1):
  def D(y):return sum(g[k]*(j-k)*y[j-k] for k in range(1,j))
  a.append((c*m*s[-1]//T+D(a))//(e+eta*j));w.append((b*m*s[-1]//T+D(w))//(h+eta*j))
  g.append((m if j==1 else 0)+m*s[-1]//T+a[-1]+w[-1]);tot+=g[-1]
  if tot>eta:return j,tot/T
  s.append((w[-1]*T+m*s[-1]+m*sum(s[k]*s[j-1-k] for k in range(j))//T+sum(w[k]*s[j-k] for k in range(1,j+1))+D(s))//(d+eta+eta*j))
 return 'failed',tot/T
def check():
 d,e,h,c,b=map(Q,['3.22581','1.12903','7.41935','13579.6','97.242365031']);C=c/e;B=b/h;L=1+B+C;cap=Q('.0015')
 assert cap*C<Q('18.1')
 left=Q('.0001104')
 for a,b1,M in [('.0001104','.0008','.435'),('.0008','.002','.23'),('.002','.005','.17'),('.005','.01','.10'),('.01','.02','.06')]:
  a,b1,M=map(Q,(a,b1,M));assert a==left<b1 and M<=Q('.435');left=b1
  j,_=upper(M,a,150);assert j!='failed';gap=d-M*b1/cap-max(0,M*B-cap*c/h);assert gap>0
  print('low',float(a),float(b1),'degree',j,'gap',float(gap))
 assert left==Q('.02');left=Q('.019')
 for a,b1,M,P in [('.019','.04','.0195','.60'),('.04','.1','.016','.55'),('.1','1','.00555','.25')]:
  a,b1,M,P=map(Q,(a,b1,M,P));assert a==left<b1;left=b1
  j,_=upper(M,a,150);assert j!='failed' and d>B*M
  im=M*b1/(d-B*M);s=(b1+B/L)/d;D0=d+1-b1-(1+s)*M-(1+B)*im
  gap=P*D0-(B+s)*(P*(1+s)+M)**2/4-C*M*M/4;assert gap>0
  print('high',float(a),float(b1),'degree',j,'gap',float(gap))
 assert left==1
 print('PASS: absorbing bounds and entropy dissipation')
if __name__=='__main__':check()

```

### check53.py

SHA-256 (original bytes) 7f03c48253538b17e93bcae2faa37247494f43641dba342e5d734d3cf3b2589c

```python
"""Run all finite checks, optionally repeating with tighter root isolation."""
import roots53,bounds53,verify53 as v
if not __debug__:raise RuntimeError('assertions required')
roots53.check();bounds53.check()
lo,hi=v.lo,v.hi
for _ in range(29):
 mid=v.R((lo.a+hi.b)//2);det=v.char(mid)[-1]
 if det.a>0:hi=mid
 elif det.b<0:lo=mid
 else:break
assert hi.b-lo.a<10**12
v.s0=v.R(lo.a,hi.b);v.T,v.w,v.la,v.lb=v.transform()
print('Refined N0 interval, units of 1e-38:',(v.h*v.par(v.s0)).a,(v.h*v.par(v.s0)).b)

```

### global_new.py

SHA-256 (original bytes) e91d4412bb5a83d4911847f83583ad8090cc32e177d5920f5abebd89e6b4b2f5

```python
from verify_new import *
def verify_global(file,zeta):
 data=json.loads(Path(__file__).with_name(file).read_text(),parse_float=r,parse_int=r);row,G=data;assert len(G)==9 and len(row)==len(vm)+1
 H,p=fix((row[0],dict(zip(vm,row[1:]))),P,F[0]);a=s0-r('2e-9');b=s0;u=U(a);l=U(b);i=u*b;j=l*a
 env=[u*5,(M-l)*5,i*10000,(cap-j)*10000,C*i,r('18.1')-C*j,B*i*1000,B*(cap-j)*1000];box=[{Z:r(1)}]
 for k,c0 in enumerate(env):box.append({Z:c0+r('1e-7'),**lin([P[k//2]],[(-1)**k])})
 assert max(v.mag() for v in env)<21*S and max(sum(x.mag() for x in row) for row in inv)<5*S
 m=m2[2:];target={add(t,t):r(zeta if j<2 else 1) for j,t in enumerate(m)};target[(2,2,0,0)]=r(2)
 fac=D(b)/D(a);H=H*fac;p=lin([p],[fac]);rem=lin([diss((H,p),F),target]+[mul(g,sos(m,H1)) for g,H1 in zip(box,G)],[1,-1]+[-1]*9);err=0
 for t,v in rem.items():
  assert 2<=sum(t)<=5
  if (sum(t)==2 and t[0]+t[1]) or (sum(t)==3 and not t[2]+t[3]):assert v.a<=0<=v.b;continue
  err+=v.mag()*(210 if sum(t)==5 else 1)
 print(file,'residual',err/S,'H',H)
 return H,p,err

def group(g,k,j):return sum(v.mag() for t,v in g.items() if sum(t)==k and sum(t[2:])==j)
H,p,err=verify_global('trial56_2e-09_50.json',50)
assert err*1000<S and 0<H.a<=H.b<118*S
def deg(g,k):return {t:v for t,v in g.items() if sum(t)==k}
g=diff(p,L1);b2,c2=hom(2,deg(g,2));b3,_=hom(3,lin([deg(g,3),diff(b2,Q2)],[1,1]));g4=lin([deg(g,4),diff(b3,Q2)],[1,1])
assert 0<c2.a<=c2.b<1445000*S
for f,cap0 in [(b2,94400000),(b3,67600000),(g4,333000000),(diff(b2,L1),2560000000000),(diff(b3,L1),1030000000000)]:assert norm(f)<cap0*S
assert group(g4,4,0)<10100000*S
for k,limits in [(3,[210,6000,11500,6700]),(4,[250,1400,4000,3000,4200])]:
 for j,bound in enumerate(limits):assert group(p,k,j)<bound*S
assert group(p,2,1)<30*S
for j,lower,upper in [(0,259,266),(1,259,266),(2,9800,12500),(3,9800,12500)]:
 x=p[add(units[j],units[j])];assert x.a>lower*S and x.b<upper*S
assert p[add(units[0],units[1])].mag()<7*S and p[add(units[2],units[3])].mag()<1100*S
assert (U(ss)-r('.265')).a>0 and sum(x.mag() for x in T[0])<12*S//10
assert max(sum(x.mag() for x in row) for row in T)<3*S
assert min(x.a for x in (5*U(ss),10000*ss*U(ss),C*ss*U(ss),1000*(par(ss)+B*ss*U(ss))))>S//2
assert 118*S<100*w.a and 100*w.b<119*S and 100*lb.b<-173*S

q=Q;t=tau_max
from signed_bounds import bounds_groups
eps=q('.000847')
# Keep the archived SOS certificate literally unchanged; prove its box contains
# the larger parameter family by sharper bounds on complete core trajectories.
from bounds53 import upper
nL=q('.00010970'); nH=q('.000111'); MAX=q('.435'); im=q('.000575')
assert upper(MAX,nL,500)[0]!='failed'
assert (par(s0)+R(0,width.b)*n1-r(nL)).a>0 and par(s0).b<r(nH).a
# Rounded exact rectangular kernel majorant at a maximum of I.
dQ,eQ,hQ,cQ,bQ=map(q,('3.22581','1.12903','7.41935','13579.6','97.242365031'))
CQ=cQ/eQ;BQ=bQ/hQ
def em(x,k):
 out=q(1)
 for j in range(k,0,-1):out=1-x*out/j
 return out
K=10**32;dt=q(1,50000);nt=20000
uu=int(em(hQ*dt,10)*K)+1; ll=int(em(eQ*dt,9)*K)
x=y=K;peak=MAX*nH/im
for _ in range(nt):
 y=y*ll//K
 peak+=dt*max(0,MAX*bQ*x-im*cQ*y)/K
 x=(x*uu+K-1)//K
assert MAX*bQ*x<im*cQ*y and peak<dQ
Vmax=nH+BQ*im; Emax=q('6.34')
assert dQ>2*eQ and CQ*MAX*Vmax<Emax**2
# log U-kI-E/e-lV increases whenever U<=amin, hence use its minimum on K.
a0=q('.044'); k=4580; l=28
assert k*dQ-1-CQ-l*bQ>0 and l*hQ-1-k*a0>0 and 1-a0-l*hQ*nH>0
assert k*im+Emax/eQ+l*Vmax<q('8.55')
# The nominal equilibrium shift in I has a fixed sign. Use actual bounds,
# not the natural interval for sU(s), to compare same-direction left faces.
D1=1+C+C*(ss+s0); u1=(d+U(s0)*D1)/D(ss); i1=ss*u1-U(s0)
assert u1.a>0 and u1.b<850*S and i1.b<0
a=s0-r('2e-9'); b0=s0
uc=U(b0); zc=b0*uc
imin=zc+R(0,width.b)*i1
ij=U(a)*b0; jj=uc*a
# Original bounding envelope for x=(X-P*)/diag(.2,.0001,1,.001).
# No need for the +1e-7 enlargement in comparison.
print('required debit upper',float((-5*((U(a)-uc)+r('8e-6')-R(0,width.b)*u1)).b/S),flush=True)
assert (5*((U(a)-uc)+r('8e-6')-R(0,width.b)*u1)+r(eps)).a>0
assert (ij-zc).a>0
assert (cap-jj-r(im)+imin).a>0
assert (r('18.1')-C*jj-r(Emax)+C*imin).a>0
# Last pair uses V-n (n cancels from centered displacement).
assert (B*(cap-jj-r(im)+imin)).a>0
# End of physical-box inclusion.

# Rational upper Taylor bound for exp(8.55), with geometric tail.
from math import factorial,isqrt
sExp=q('8.55')
eu=sum((sExp**j/q(factorial(j)) for j in range(51)),q(0))+sExp**51/q(factorial(51))/(1-sExp/52)
assert a0/eu>q('8e-6')

# Left U face can miss by eps, all others nonnegative. Restore the *original*
# polynomial identity by charging at most eps times its nonnegative multiplier.
source=json.loads(Path(__file__).with_name('trial56_2e-09_50.json').read_text(),parse_float=r,parse_int=r)
Mult=sos(m2[2:],source[1][1])
assert all(sum(j) in (2,3,4) for j in Mult)
assert all(v.a==v.b==0 for j,v in Mult.items() if sum(j)==2 and sum(j[2:])<2)
assert all(v.a==v.b==0 for j,v in Mult.items() if sum(j)==3 and sum(j[2:])==0)
R2=eps*q(group(Mult,2,2),S)
R3=[eps*q(group(Mult,3,k),S) for k in range(4)]
# Full centered physical box and rigorous Euclidean maxima for each block.
Ubox=U(ss); Ibox=ss*Ubox
xr=[(R(r('8e-6').a,r(MAX).b)-Ubox)*5,
    (R(0,r(im).b)-Ibox)*10000,
    R(0,r(Emax).b)-C*Ibox,
    (R(0,r(BQ*im).b)-B*Ibox)*1000]
def norm2(rows):
 return max(sum(q(dot(row,[R(v.b if b else v.a) for v,b in zip(xr,e)]).mag(),S)**2
              for row in rows) for e in product((0,1),repeat=4))
rmax=q('16'); zmax=q('6.73')
assert norm2(inv[:2])<rmax*rmax and norm2(inv[2:])<zmax*zmax
# Cubic r^2*z penalty completed against z^2: a r^2 z <= z^2 + a^2*r^4/4.
stab=q('49.999')-R2-R3[2]*rmax-R3[3]*zmax-1
a4=R3[1]**2/4

# Condition the feasible state on the one old SOS face that can actually fail.
# When it fails, U is small, and the positive filter history bounds I,V,E sharply.
ucap=q('.000179'); kap=q('5.79'); smax=q('.00204')
assert ((Ubox-U(a))-r(ucap)).b<0 # original face fails only for U<u_star-U(a)
assert 1+dQ-MAX-im-Vmax>Vmax/smax
assert Emax+MAX+im+Vmax-1<kap< hQ
ih=smax*ucap
vh=bQ*smax*ucap/(hQ-kap)
def exp_bounds(x,N=50):
 assert x>=0 and x<N+2
 val=sum((x**i/q(factorial(i)) for i in range(N+1)),q(0))
 return val,val+x**(N+1)/q(factorial(N+1))/(1-x/(N+2))
dt0=q('1.6')
elo,ehi=exp_bounds((kap-eQ)*dt0)
tlo,thi=exp_bounds(eQ*dt0)
eh=q('2.90')
assert cQ*smax*ucap*(ehi-1)/(kap-eQ)+Emax/tlo<eh
xs=[(R(r('8e-6').a,r(ucap).b)-Ubox)*5,(R(0,r(ih).b)-Ibox)*10000,
    R(0,r(eh).b)-C*Ibox,(R(0,r(vh).b)-B*Ibox)*1000]
def caps(xr0,rows):
 return max(sum(q(dot(row,[R(v.b if b else v.a) for v,b in zip(xr0,e)]).mag(),S)**2
               for row in rows) for e in product((0,1),repeat=4))
# Tighter nondebit polytope in physically scaled coordinates:
# w=(U,10000 I,E,1000 (V-n)). All cuts hold on complete core trajectories.
from physical_polytope import vertices
def rational_row(row,b):return tuple(map(q,row)),q(b)
ineq=[]
for j,lohi in enumerate(((q('8e-6'),MAX),(q(0),10000*im),(q(0),Emax),(q(0),1000*BQ*im))):
 l0,h0=lohi
 for sg,v in [(-1,-l0),(1,h0)]:
  ineq.append(rational_row([sg*(i==j) for i in range(4)],v))
ineq.append(rational_row([-10000*smax,1,0,0],0))
# Lower bound for V/I by the minimum-point equation; R>10.6.
RV=q('10.6')
assert bQ+(dQ-hQ)*RV-MAX*RV**2>0
ineq.append(rational_row([0,RV/10,0,-1],1000*nH))
ineq.append(rational_row([0,0,-1,cQ/(1000*bQ)],0)) # E >= (c/beta)(V-n)
for cutoff in map(q,('2','3','4','5','6')):
 ineq.append(rational_row([0,q(1,10000),cutoff/cQ,0],MAX*Vmax/(2*eQ)+cutoff*cutoff/(2*cQ)))
# Historical I(t-u)>=I(t)-M*n*u-M*(V-n)*(exp(h*u)-1)/h;
# integrate against c*exp(-e*u) on each indicated recent window.
for delta in map(q,('.065','.12','.20','.28')):
 exp_elo,exp_ehi=exp_bounds(eQ*delta)
 EL,EH=1/exp_ehi,1/exp_elo
 A0=(1-EH)/eQ
 Au=(1-(1+eQ*delta)*EL)/(eQ*eQ)
 llo,lhi=exp_bounds((hQ-eQ)*delta)
 AV=((lhi-1)/(hQ-eQ)-A0)/hQ
 ineq.append(rational_row([0,cQ*A0/10000,-1,-cQ*MAX*AV/1000],cQ*MAX*Au*nH))
# Upper bound for V-n from I' >= -(d+Emax)I backwards.
kapI=dQ+Emax
for delta in map(q,('.1','.2','.35')):
 llo,lhi=exp_bounds((kapI-hQ)*delta)
 hlo,hhi=exp_bounds(hQ*delta)
 iFac=bQ*(lhi-1)/(kapI-hQ)
 ineq.append(rational_row([0,-iFac/10,0,1],1000*BQ*im/hlo))
verts=vertices(ineq)
eqshift=[Ubox*r(5),Ibox*r(10000),C*Ibox,B*Ibox*r(1000)]
def zsq_vertex(w):
 Y=[r(5*w[0])-eqshift[0]]+[r(w[j])-eqshift[j] for j in range(1,4)]
 return sum(q(dot(row,Y).mag(),S)**2 for row in inv[2:])
poly_z2=max(map(zsq_vertex,verts))
print('physical clipped polytope vertices',len(verts),'z^2 upper',float(poly_z2),flush=True)
zmax=q('5.16')
assert poly_z2<zmax*zmax
rsm=q('5.40');zsm=q('1.42')
print('face conditional caps squared',float(caps(xs,inv[:2])),float(caps(xs,inv[2:])),flush=True)
assert caps(xs,inv[:2])<rsm*rsm and caps(xs,inv[2:])<zsm*zsm

q2=q('.463'); q4=q('.046'); zeta=q('.20')
assert t*1445000+t*t*(2560000000000+1030000000000)<q2
assert 1030000000000*t*t<q4
gp3=deg(p,3);gp4=deg(p,4)
A=bounds_groups([('g4',g4),('M4',deg(Mult,4)),('p4',gp4),('M2',deg(Mult,2)),('A2',diff(b2,L1))],24,True)
A.update(bounds_groups([('p3',gp3),('M3',deg(Mult,3)),('A3',diff(b3,L1))],24,False))
from joint_bounds import quartic_prove
G4g=[t*max(q(0),x[1]) for x in A['g4']]
M4g=[eps*y[1] for y in A['M4']]
R3=[eps*y[1] for y in A['M3']]
R2=eps*A['M2'][2][1]
assert all(x>=0 for x in G4g+M4g+R3)
a4=R3[1]**2/4
# Use the individual slice coefficients below even on the axis.
stab_good=q('49.999')

# Convert all physical facets to interval spectral linear functionals.
# For x=m*d, any facet k*x<=slack with k*d interval-positive bounds m.
F=[]
for row,cap0 in ineq:
 slack=r(cap0)-dot([r(row[0]/5),*map(r,row[1:])],eqshift)
 if slack.b<0: raise AssertionError('equilibrium not in polytope')
 ca=[r(row[0]/5),*map(r,row[1:])]
 fr=[dot(ca,col) for col in zip(*T)]
 F.append((fr,q(slack.b,S)))
from ray_bounds import ray_certificate
def sqcap(x,y):
 D=10**8
 return q(isqrt((x.numerator*D*D)//x.denominator)+1,D)
def slice_box(lo,hi):
 # History condition holds with the upper endpoint of the U slice.
 ii=smax*hi; vv=bQ*smax*hi/(hQ-kap)
 ee=cQ*smax*hi*(ehi-1)/(kap-eQ)+Emax/tlo
 return [(R(r(lo).a,r(hi).b)-Ubox)*5,(R(0,r(ii).b)-Ibox)*10000,
         R(0,r(ee).b)-C*Ibox,(R(0,r(vv).b)-B*Ibox)*1000]
cuts=list(map(q,('8e-6','.000046','.000086','.000126')))+[ucap]
# Base no-debit certificate and each aligned slice at τ=t. On this slice
# the deficit <= (τ/t)*pp: the affine upper bound in τ at fixed U has
# a strictly negative intercept. The τ² terms and the square-completion
# loss likewise obey their τ=t bound multiplied by τ/t.
assert (U(s0)-U(s0-r('2e-9'))-r(cuts[0])).b<0
for tt in (q(0),t):
 print('face branch False direction-qualified boxes',
       ray_certificate(lin([g4],[r(tt)]),20,q('.999')-q4,q('.999')*q('.75')-q4,F,
                       q2,stab_good,zeta,zmax,rmax,(q('1.45'),q('1.8'))),flush=True)
for lo,hi0 in zip(cuts,cuts[1:]):
 pp=max(q(0),eps-5*(lo-cuts[0]))
 xr0=slice_box(lo,hi0)
 rr=sqcap(caps(xr0,inv[:2]),0);zz=sqcap(caps(xr0,inv[2:]),0)
 fees=[pp*y[1] for y in A['M3']]
 aa=fees[1]**2/4
 ss0=q('49.999')-pp*A['M2'][2][1]-fees[2]*rr-fees[3]*zz-1
 assert ss0>10 and aa<=a4 and 0<=pp<=eps
 # The upper face of this shifted slice imposes a positive minimum
 # displacement in the direction -T[0]; the lower face stays in Fbox.
 Fbox=[]
 for j,xx0 in enumerate(xr0):
  Fbox.append((T[j],max(q(0),q(xx0.b,S))))
  Fbox.append(([-v for v in T[j]],max(q(0),q(-xx0.a,S))))
 dist=q(-xr0[0].b,S)
 assert dist>q('1.32')
 print('slice',lo,hi0,'deficit',float(pp),'stable loss bound',float(ss0),'caps',float(rr),float(zz),flush=True)
 print('direction-qualified slice boxes',
       ray_certificate(lin([g4,deg(Mult,4)],[r(t),r(pp)]),17,
        q('.999')-aa-q4,q('.999')*q('.75')-q4,Fbox+F,q2,ss0,zeta,zz,rr,
        (q('5'),q('6')),lower_facet=(dist,[-v for v in T[0]])),flush=True)
coef=q('.999'); gq=G4g
# Close to the center axis, the depleted face requires r>2, so it contributes
# no stationary points (even its less favorable quartic bound is dissipative).
from joint_bounds import axis_prove
for tt in (q(0),t):
 print('joint bad-axis boxes',axis_prove(lin([g4,deg(Mult,4)],[r(tt),r(eps)]),32,
             zeta,coef-a4-q4-q('.083')),flush=True)
assert (q('.443')+q('.561')*zeta)*q('2.37') < q('1.32')
assert 5*(q('.265')-ucap)>q('1.32')
assert q('.083')*q('2.37')**2>q2

stab=stab_good
R0=q('.838'); Z0=q('.145'); barrier=q('130.11')
a=q('1.15'); z=q('.095')
assert a*z<Z0
assert sum(t0.mag()**2 for t0 in T[0][:2])<q('.443')**2*S*S
assert sum(t0.mag()**2 for t0 in T[0][2:])<q('.561')**2*S*S
assert 0<H.a<=H.b<118*S and (U(ss)-r('.265')).a>0
bcorr=q('32');assert t*(94400000+67600000*R0)<bcorr
def sqrt_up(y):
 assert y>=0
 T=10**12
 return q(isqrt((y.numerator*T*T)//y.denominator)+1,T)
assert all(up>=0 for key in ('p3','p4') for _,up in A[key])
def upper_group(key,x):return sum(max(q(0),up)*x**j for j,(_,up) in enumerate(A[key]))
# At a stationary point near the center axis on the no-debit branch:
# c(eta) r^2 - t^2 A3(eta) r <= t*c2+t^2*A2(eta)-49.999 eta^2.
def K(eta):return t*q(c2.b,S)+t*t*upper_group('A2',eta)
Bcoarse=coef-sum(gq[j]*zeta**j for j in range(5))
Dcoarse=t*t*upper_group('A3',zeta)
assert Bcoarse>0 and 2*Bcoarse*a>Dcoarse
assert Bcoarse*a*a-Dcoarse*a>K(zeta)
assert stab*z*z>K(zeta)+Dcoarse*a
# Retain the same center-angle cell in the stationarity inequality and
# the energy estimate; stable-angle terms retain their independent bounds.
from signed_bounds import pieces,ipow,unit_cells,unit_poly
def pure(poly,cell,k):
 return unit_poly([((k-i,i),poly.get((k-i,i,0,0),r(0))) for i in range(k+1)],cell)
def stable_norm_cell(poly,k,j,cell):
 # Freeze the same center arc; bound the remaining homogeneous polynomial
 # over the stable unit circle. For j=1 use its exact Euclidean support.
 nn=k-j
 coeff=[unit_poly([((nn-i,i),poly.get((nn-i,i,j-l,l),r(0))) for i in range(nn+1)],cell)
        for l in range(j+1)]
 if j==1:
  return sqrt_up(sum(q(v.mag(),S)**2 for v in coeff))
 terms=[]
 for l,v in enumerate(coeff):
  m=j-l
  bound=q(1) if m==0 or l==0 else sqrt_up(q(m,j)**m*q(l,j)**l)
  terms.append(q(v.mag(),S)*bound)
 return sum(terms)
def group_cell(name,k,poly,cell,signed=False):
 hi=q(pure(poly,cell,k).b,S)
 return [hi if signed else max(q(0),hi)]+[min(max(q(0),v),stable_norm_cell(poly,k,j,cell))
         for j,(_,v) in enumerate(A[name][1:],1)]
def eval_eta(row,x):return sum(v*x**j for j,v in enumerate(row))
maxstation=q(0); maxr=q(0); maxz=q(0)
def corr_row(p0,xy,k):
 return [max(q(0),q(pure(p0,xy,k).b,S))]+[min(q(group(p0,k,j),S),stable_norm_cell(p0,k,j,xy)) for j in range(1,k+1)]
for xy in unit_cells(64):
 gg=group_cell('g4',4,g4,xy)
 hh=group_cell('A2',2,diff(b2,L1),xy)
 ii0=group_cell('A3',3,diff(b3,L1),xy)
 en3=group_cell('p3',3,gp3,xy,True)
 en4=group_cell('p4',4,gp4,xy,True)
 en2=min(q(270),q(pure(deg(p,2),xy,2).b,S))
 pmix=min(q(30),stable_norm_cell(deg(p,2),2,1,xy))
 urow=unit_poly([((1,0),T[0][0]),((0,1),T[0][1])],xy)
 corr2=corr_row(b2,xy,2);corr3=corr_row(b3,xy,3)
 for jj0 in range(120):
  eta_l=z*jj0/120; x=z*(jj0+1)/120
  cc0=coef-t*eval_eta(gg,x)
  dd0=t*t*eval_eta(ii0,x)
  rhs=max(q(0),t*q(c2.b,S)+t*t*eval_eta(hh,x)-stab*eta_l*eta_l)
  assert cc0>0
  rr=(dd0+sqrt_up(dd0*dd0+4*cc0*rhs))/(2*cc0)
  maxr=max(maxr,rr); maxz=max(maxz,x*rr)
  erow=min(q('.443'),q(urow.mag(),S))+q('.561')*x
  negrow=min(q('.443'),max(q(0),q(-urow.a,S)))+q('.561')*x
  urel=1-q('.2')*negrow*rr/q('.265')
  assert urel>0
  # delta-log(1+delta) = delta² times the integral of u/(1+u delta).
  # Bound the denominator to first power, uniformly along this ray.
  entropy=q(118)*q('.2')*erow**2/(2*q('.265')*urel)
  # Evaluate the signed radial polynomial over [0,rr]. The pure center
  # cubic/quartic coefficients need not be clipped to zero. Entropy is
  # upper bounded by the same quadratic for any radius in this interval.
  c2u=(en2+13050*x*x+pmix*x+entropy+t*eval_eta(corr2,x))*rr**2
  c3u=(eval_eta(en3,x)+t*eval_eta(corr3,x))*rr**3
  c4u=eval_eta(en4,x)*rr**4
  val=max(q(0),c2u/6,c2u/2+c3u/4,c2u+c3u+c4u)
  maxstation=max(maxstation,val)
print('station upper',float(maxstation),'radius',float(maxr),float(maxz),'stable quadratic',float(stab),flush=True)
assert maxr<R0 and maxz<Z0
assert maxstation<barrier
def lower_face(r_l,r_h,z_l,z_h):
 out=(255-bcorr)*r_l*r_l+(9250-bcorr)*z_l*z_l-30*r_h*z_h
 for name,k in [('p3',3),('p4',4)]:
  for j,(low,high) in enumerate(A[name]):
   out+=low*((r_h**(k-j)*z_h**j) if low<0 else (r_l**(k-j)*z_l**j))
 return out
faceR=min(lower_face(R0,R0,Z0*j/1000,Z0*(j+1)/1000) for j in range(1000))
faceZ=min(lower_face(R0*j/1000,R0*(j+1)/1000,Z0,Z0) for j in range(1000))
print('faces',float(faceR),float(faceZ),flush=True)
from joint_bounds import faces_prove
ure=q('.35')
assert q('.2')*(q('.443')*R0+q('.561')*Z0)/q('.265')<ure
assert Ubox.b<r('.268').a and H.a>117*S
# Enclose the entropy from below by the cubic Taylor polynomial plus
# a nonnegative quartic: δ²/2−δ³/3+δ⁴/[4(1+ure)].
us_lo=r('.265');us_hi=r('.268')
us=R(us_lo.a,us_hi.b)
kc0=scale[0]/Ubox
Epoly=mul(P[0],P[0]);E3=mul(Epoly,P[0]);E4=mul(Epoly,Epoly)
PL=lin([p,Epoly,E3,E4],[1,H*kc0/2,-H*kc0*kc0/3,H*kc0*kc0*kc0/(4*r(1+ure))])
for tt in (q(0),t):
 corrected=lin([PL,b2,b3],[1,r(tt),r(tt)])
 print('signed corrected faces',tt,faces_prove(corrected,52,R0,Z0,q(0),barrier,use_floor=False),flush=True)

print('PASS: signed quartic and nonnegative multiplier deficit for enlarged global cylinder')

```

### joint_bounds.py

SHA-256 (original bytes) 245366509e7d147e9ddaa0d75772d2e516744d15121e8d6b6e8fc9062730a16e

```python
"""Signed quartic joint-angle ratio verification by directed intervals and Bernstein subdivision."""
from signed_bounds import pieces,ipow
from verify_new import Q,R,r,S
from math import comb
ZZ=r(0); OO=r(1)
def bern(c):
 # Scaled lower Bernstein coefficients; common factor 12, no division.
 return [sum(v*comb(i,j)*(12//comb(4,j)) for j,v in enumerate(c[:i+1])) for i in range(5)]
def pos(B,depth=0):
 if min(B)>=0:return True
 if B[0]<0 or B[-1]<0 or depth==10:return False
 g=[B]
 for i in range(4):g.append([a+b for a,b in zip(g[-1],g[-1][1:])])
 return pos([g[i][0]*(2**(4-i)) for i in range(5)],depth+1) and pos([g[4-i][-1]*(2**i) for i in range(5)],depth+1)
def quartic_prove(P,n,left,right,right2=None):
 # Prove homogeneous quartic left*r^4+right*z^4 - P(a,b)>=0.
 # Each endpoint uses the same coefficient intervals for all parameter values.
 A=[[[ipow(x,k-i)*ipow(y,i) for i in range(k+1)] for k in range(5)]
    for j,(x,y) in enumerate(pieces(n)) if j%4<2]
 B=[[[ipow(x,k-i)*ipow(y,i) for i in range(k+1)] for k in range(5)]
    for x,y in pieces(n)]
 rows=[]
 for j in range(5):
  a0=4-j
  rows.append([[P.get((a0-i,i,j-l,l),ZZ) for i in range(a0+1)] for l in range(j+1)])
 for ang,u in enumerate(A):
  combo=[[sum((x*y for x,y in zip(u[4-j],line)),ZZ) for line in row]
             for j,row in enumerate(rows)]
  for bg,w in enumerate(B):
   h=[sum((x*y for x,y in zip(w[j],line)),ZZ).b for j,line in enumerate(combo)]
   c=[-v for v in h];c[0]+=r(left).a;c[4]+=r(right).a
   assert pos(bern(c)),(ang,bg,[v/S for v in c],"r>=z")
   cc=c[:]
   if right2 is not None:cc[4]+=(r(right2)-r(right)).a
   assert pos(bern(cc[::-1])),(ang,bg,[v/S for v in cc],"z>=r")
 return len(A)*len(B)
def faces_prove(P,n,R0,Z0,penalty,barrier,mixed_lower=-30,use_floor=True):
 """Bound P(y)-penalty*(r^2+z^2) on both faces in block polar coordinates."""
 a=r(R0); b=r(Z0)
 U=pieces(n)
 A=[[[ipow(x,k-i)*ipow(y,i) for i in range(k+1)] for k in range(5)] for x,y in U]
 # Odd degree terms exist, hence no half-circle reduction here.
 aux=[]
 for k in (2,3,4):
  for j in range(k+1):
   ds=k-j
   rows=[[P.get((ds-i,i,j-l,l),ZZ) for i in range(ds+1)] for l in range(j+1)]
   aux.append((k,j,ds,rows,ipow(a,ds)*ipow(b,j)))
 def ccombo(u):
  return [(k,j,d,[sum((x*y for x,y in zip(u[d],line)),ZZ) for line in cells],w)
          for k,j,d,cells,w in aux]
 def verify_pair(combo,v):
   Co=[[-r(barrier).b,0,0,0,0],[-r(barrier).b,0,0,0,0]]
   for k,j,d,line,w in combo:
    T=sum((x*y for x,y in zip(line,v[j])),ZZ)
    if k==2 and use_floor:
     known=(255,mixed_lower,9250)[j]
     low=max(T.a,r(known).a)
     T=R(low,max(T.b,low)) # Use lower bound only.
    if k==2 and j in (0,2):T=T-r(penalty)
    vl=(T*w).a
    Co[0][j]+=vl; Co[1][d]+=vl
   return all(pos(bern(c)) for c in Co),Co
 from ray_bounds import arc
 def tile(i):
  return i%4,Q(i//4,n),Q(i//4+1,n)
 def halves(tile):
  k,l,h=tile;m=(l+h)/2
  return ((k,l,m),(k,m,h))
 refinements=0
 for ai,u in enumerate(A):
  combo=ccombo(u)
  for bi,v in enumerate(A):
   pass0,_=verify_pair(combo,v)
   if pass0:continue
   stack=[(tile(ai),tile(bi),0)]
   while stack:
    ua,va,depth=stack.pop()
    refinements+=1
    ok,Co=verify_pair(ccombo(arc(*ua)[2]),arc(*va)[2])
    if ok:continue
    assert depth<10,(ai,bi,ua,va,[[v/S for v in row] for row in Co])
    if depth%2==0:stack.extend((c,va,depth+1) for c in halves(ua))
    else:stack.extend((ua,c,depth+1) for c in halves(va))
 return len(A)**2,refinements

def axis_prove(P,n,eta,cap):
 """On z<=eta*r, prove P/r^4 <= cap, preserving joint-angle signs."""
 U=pieces(n)
 A=[[[ipow(x,k-i)*ipow(y,i) for i in range(k+1)] for k in range(5)] for a,(x,y) in enumerate(U)]
 rows=[[[P.get((4-j-i,i,j-l,l),ZZ) for i in range(5-j)] for l in range(j+1)] for j in range(5)]
 EE=[r(eta**j) for j in range(5)]
 for i,u in enumerate(A):
  if i%4>=2: continue  # even homogeneous polynomial only; no physical facets here
  combo=[[sum((p*q for p,q in zip(row,u[4-j])),ZZ) for row in block] for j,block in enumerate(rows)]
  for k,v in enumerate(A):
   co=[-(sum((p*q for p,q in zip(block,v[j])),ZZ)*EE[j]).b for j,block in enumerate(combo)]
   co[0]+=r(cap).a
   assert pos(bern(co)),(i,k,[v/S for v in co])
 return len(A)**2//2

```

### period_new.py

SHA-256 (original bytes) 15c575a4acf721ced71aa5dcb892cf3395d88a1dd8056c4f6eadbb1a6f87c6c4

```python
"""Two separately weighted stable coordinates and certified radial energy gates."""
from global_new import *
from anisotropic import graph,sqrtp,hi,sq
# Pointwise cone on the actual bounded complete core, without a graph.
# ∫_0^1 DQ(σ y)y dσ = 1/2 DQ(y)y.
e1=q('.05');e2=q('.255')
def weighted(f):return sum(q(x.mag(),S)*e1**k[2]*e2**k[3] for k,x in f.items())
(kc,kf,ks),(la,lb)=graph(R0,Z0,t,e1,e2,q(1,2))
print('pointwise cone gains',*(float(v) for v in (kc,kf,ks)),flush=True)
assert la*e1>kf+e1*kc and lb*e2>ks+e2*kc
assert min(la-kf/e1,lb-ks/e2)>0
# Reapply the pointwise cone on the true core using the first cone
# to tighten the admissible rectangle for DQ(y)'s stable coordinates.
old=(e1,e2)
e1=q('.046');e2=q('.237')
(kc,kf,ks),(la,lb)=graph(R0,Z0,t,e1,e2,q(1,2),old)
assert la*e1>kf+e1*kc and lb*e2>ks+e2*kc
assert min(la-kf/e1,lb-ks/e2)>0
print('second pointwise cone gains',*(float(v) for v in (kc,kf,ks)),flush=True)
p6,k6=hom(6,f6);p7,_=hom(7,diff(p6,Q2));f8=diff(p7,Q2)
assert m4.a>r('-.0407').a and m4.b<r('-.0406').b
assert 5360*S<m2c.a<=m2c.b<5375*S
Amin=q(m2c.a,S);Amax=q(m2c.b,S)
F6=q(k6.mag(),S)
P=[p3,p4,p5,p6,p7,p2,p31]; degrees=[3,4,5,6,7,2,3]
F0=[f41,f51,diff(p6,L1),diff(p7,L1)]; F2=[f2,f32]
w=[weighted(f) for f in P]
g=[weighted(f) for f in F0]
g2=[weighted(f) for f in F2]
print('weights',F6,*(float(v) for v in [*w,weighted(f8),*g,*g2]),flush=True)
Vq=hi(sqrtp(sum((sq(r(weighted(q0))) for q0 in Q2[:2]),r(0))))
Vl=hi(sqrtp(sum((sq(r(q(norm(q0),S))) for q0 in L1[:2]),r(0))))
def terms(x):
 return [(w[i]*x**(i+1),i+1) for i in range(5)]+[(t*w[5],0),(t*w[6]*x,1)]
def wbound(x):
 def radial(f):
  return sum(q(c.mag(),S)*e1**k[2]*e2**k[3]*(abs(k[0]+k[1]-2)+k[2]+k[3]) for k,c in f.items())
 return sum(v for v,i in terms(x)),sum(radial(f)*x**(j-2)*(t if i>=5 else 1) for i,(j,f) in enumerate(zip(degrees,P)))
def E4(x):return F6*x*x+weighted(f8)*x**4+t*sum(a*x**i for i,a in enumerate(g))
def E2(x):return t*(g2[0]+g2[1]*x)
def Avals(x):return Amin-E2(x),Amax+E2(x)
Bn=q(-m4.b,S);Bx=q(-m4.a,S)
def Bvals(x):return Bn-E4(x),Bx+E4(x)
u0,du0=wbound(R0)
print('outer',float(R0),float(u0),float(du0),'Bmin',float(Bvals(R0)[0]),flush=True)
# For x>=a and r<=b, use own graph Lipschitz weights and the actual
# essential bound |b_i|<=Z0. This is a bound on values, not radial derivatives.
def bounded(f,lower_r):
 c1=min(e1,Z0/lower_r);c2=min(e2,Z0/lower_r)
 return sum(q(x.mag(),S)*c1**k[2]*c2**k[3] for k,x in f.items())
from signed_bounds import pieces,ipow,unit_cells,unit_poly
NA=64; ANG=pieces(NA); CELLS=list(unit_cells(NA))
def signedj(f):
 groups={}
 for k,v in f.items(): groups.setdefault(k[2:],[]).append((k[:2],v))
 A=[]
 for x,y in ANG:
  bb={pair:sum((v*ipow(x,aa[0])*ipow(y,aa[1]) for aa,v in row),r(0))
      for pair,row in groups.items()}
  A.append([v.mag() if (i%2 or j%2) else max(0,v.b) for (i,j),v in bb.items()])
 return tuple(groups),A
prepared=[signedj(f) for f in [f8,*F0]]
def upper_signed(A,lower_r):
 c1=min(e1,Z0/lower_r);c2=min(e2,Z0/lower_r)
 keys,rows=A
 scales=[r(c1**i*c2**j).b for i,j in keys]
 val=max(sum(x*y for x,y in zip(row,scales)) for row in rows)
 return q(val,S*S)
def stable_scales(keys,a):
 c1=min(e1,Z0/a);c2=min(e2,Z0/a)
 out=[]
 for i,j in keys:
  v=c1**i*c2**j
  if i and j:
   k=i+j
   norm_up=hi(sqrtp(r(q(i,k)**i*q(j,k)**j)))
   v=min(v,norm_up*(Z0/a)**k)
  out.append(r(v).b)
 return out
# Keep signs until the common angular/radial/parameter box is assembled.
fset=[f8,*F0]
keys_common=sorted(set(k[2:] for f in fset for k in f))
def angle_rows():
 src=[{} for _ in fset]
 for j,f in enumerate(fset):
  for k,v in f.items():src[j].setdefault(k[2:],[]).append((k[:2],v))
 out=[]
 for cell in CELLS:
  entries=[]
  for key in keys_common:
   entries.append(tuple((v.a,v.b) for v in [unit_poly(rec.get(key,[]),cell) for rec in src]))
  out.append(entries)
 return out
fullrows=angle_rows()
def restricted_B(a,b):
 scales=stable_scales(keys_common,a)
 rs=[(r(a**k).a,r(b**k).b) for k in [4,0,1,2,3]]
 tt=r(t).b
 def times_bounds(ll,hh,al,ah):
  return (ll*(ah if ll<0 else al), hh*(ah if hh>=0 else al))
 best=None
 for line in fullrows:
  bound=0
  for (i,j),scale,block in zip(keys_common,scales,line):
   fl,fh=times_bounds(*block[0],*rs[0])
   tl=th=0
   for (ll,hh),(al,ah) in zip(block[1:],rs[1:]):
    l1,h1=times_bounds(ll,hh,al,ah)
    tl+=l1;th+=h1
   lo=fl*S+min(0,tl*tt);hi1=fh*S+max(0,th*tt)
   upper=hi1 if i+j==0 else max(-lo,hi1) if i%2 or j%2 else max(0,hi1)
   bound+=upper*scale
  best=bound if best is None else max(best,bound)
 return Bn-F6*b*b-q(best,S**4)
# Preserve the coarse absorbing energy on the actual complete core.
# Stable rectangles lying above its certified ceiling are unreachable.
energy_set=[deg(PL,2),deg(PL,3),deg(PL,4),b2,b3]
energy_keys=sorted(set(k[2:] for f in energy_set for k in f))
def energy_rows_make():
 src=[{} for _ in energy_set]
 for j,f in enumerate(energy_set):
  for k,v in f.items():src[j].setdefault(k[2:],[]).append((k[:2],v))
 return [[tuple(unit_poly(rec.get(key,[]),cell) for rec in src) for key in energy_keys] for cell in CELLS]
energy_rows=energy_rows_make()
def restricted_certificate(a,b):
 # Fast mixed-monomial bound first; if it cannot decide, preserve the
 # stable signs on recursively bisected rectangles of the same disk.
 limit=Bn-F6*b*b-Avals(b)[1]*t/(a*a)
 if restricted_B(a,b)*a*a>Avals(b)[1]*t:return 0
 rho=Z0/a
 w0=min(e1,rho);w1=min(e2,rho)
 ss=R(r(a).a,r(b).b);tt=r(t)
 pp=[ipow(ss,k) for k in (4,0,1,2,3)]
 lim=(r(Bn-F6*b*b).a,r(limit).a)
 from functools import lru_cache
 @lru_cache(maxsize=None)
 def design(x,y,u,v,depth):
  ar=R(r(x).a,r(y).b);br=R(r(u).a,r(v).b)
  al=min(abs(x),abs(y)) if x*y>0 else q(0)
  bl=min(abs(u),abs(v)) if u*v>0 else q(0)
  if al*al+bl*bl>rho*rho:return (),(),None
  sc=[ipow(ar,i)*ipow(br,j) for i,j in keys_common]
  ec=[ipow(ar,i)*ipow(br,j) for i,j in energy_keys]
  if depth%2==0:
   m=(x+y)/2
   children=((x,m,u,v,depth+1),(m,y,u,v,depth+1))
  else:
   m=(u+v)/2
   children=((x,y,u,m,depth+1),(x,y,m,v,depth+1))
  return sc,ec,children
 root=(-w0,w0,-w1,w1,0)
 checks=0
 energy_pp=[ipow(ss,k) for k in (2,3,4,2,3)]
 for line,eline in zip(fullrows,energy_rows):
  poly=[]
  for row in line:
   vals=[R(*pair)*v for pair,v in zip(row,pp)]
   poly.append((vals[0],vals[0]+tt*sum(vals[1:],r(0))))
  epoly=[]
  for row in eline:
   vals=[v*scale for v,scale in zip(row,energy_pp)]
   base=sum(vals[:3],r(0))
   epoly.append((base,base+tt*sum(vals[3:],r(0))))
  stack=[root]
  while stack:
   x0=stack.pop(); sc,ec,children=design(*x0)
   if children is None:continue
   checks+=1
   upper=[sum((v[j]*w for v,w in zip(poly,sc)),r(0)).b for j in (0,1)]
   if all(v<l for v,l in zip(upper,lim)):continue
   bmin=[sum((v[j]*w for v,w in zip(epoly,ec)),r(0)).a for j in (0,1)]
   if min(bmin)>r(barrier).b:continue
   assert x0[-1]<14,(float(a),float(b),[v/S for v in upper],[l/S for l in lim])
   stack.extend(children)
 return checks
# If W >= level, r^2 >= level/(1+u) on core, so alpha<=r<=R0.
# Test only where the current energy level is actually possible, then use
# binwise lower W rather than replace it by the worst comparison at R0.
# Localize the true core before seeking a graph of trajectory differences.
# Only a separating W level on one radial face is needed, not a
# positive comparison for W over the entire large cylinder.
rstat=q('.178');xlim=q('.220')
rect_count=0
for i in range(360):
 a=rstat+(R0-rstat)*q(i,360); b=rstat+(R0-rstat)*q(i+1,360)
 rect_count+=restricted_certificate(a,b)
print('outer stable rectangular refinements',rect_count,flush=True)
negW=[signedj(lin([p0],[-1])) for p0 in P]
ub=sum(upper_signed(f,xlim)*xlim**(i+1) for i,f in enumerate(negW[:5]))+t*(upper_signed(negW[5],xlim)+upper_signed(negW[6],xlim)*xlim)
gate=rstat*rstat*(1+wbound(rstat)[0])
assert xlim*xlim*(1-ub)>gate
assert (e1*e1+e2*e2)*xlim*xlim<q('.065')**2
print('PASS: pointwise cone and W separating face on true core',float(gate),'r<',float(xlim),flush=True)
# Build the graph only in this smaller cylinder.
e1=q('.045');e2=q('.166'); Zsmall=q('.065'); hist=q('.44')
(kc,kf,ks),(la,lb)=graph(xlim,Zsmall,t,e1,e2)
print('small graph gains',*(float(v) for v in (kc,kf,ks)),flush=True)
assert max(kc/hist,(kf/e1)/(la-hist),(ks/e2)/(lb-hist))<1
assert la*e1>kf+e1*kc and lb*e2>ks+e2*kc
assert min(la-kf/e1,lb-ks/e2)>hist
assert min(la-kf/e1,lb-ks/e2)-kc>q('.1')
w=[weighted(f) for f in P]
g=[weighted(f) for f in F0]
g2=[weighted(f) for f in F2]
Vq=hi(sqrtp(sum((sq(r(weighted(q0))) for q0 in Q2[:2]),r(0))))
Vl=hi(sqrtp(sum((sq(r(q(norm(q0),S))) for q0 in L1[:2]),r(0))))
x=xlim
assert 2*wbound(x)[0]+wbound(x)[1]<2
WL=q(110000);WH=q(170000)
# On a prescribed energy boundary, recursively improve the admissible radius
# before estimating its actual inward-pointing derivative.
from math import isqrt
def root_up(y):
 assert y>=0
 T=10**12
 return q(isqrt((y.numerator*T*T)//y.denominator)+1,T)
# Use separate signs for energy and radial velocity at fixed levels.
small_pos=[signedj(f0) for f0 in P]
small_neg=[signedj(lin([f0],[-1])) for f0 in P]
def mono_signed(data,x):
 # On r<=x, retain its angular sign; normalized stable components
 # stay in the new (e1,e2) cone. 0 is only an input to the clipping,
 # so no ratio 0/0 arises.
 return sum(upper_signed(f,x)*x**(i+1) for i,f in enumerate(data[:5]))+t*(upper_signed(data[5],x)+upper_signed(data[6],x)*x)
def cap_at_level(level,rad):
 for _ in range(5):
  c=root_up(level*t/(1-mono_signed(small_neg,rad)))
  rad=min(rad,c)
 return rad
xl=cap_at_level(WL,xlim);xh=cap_at_level(WH,xlim)
def angular_signed_group(f):
 groups={}
 for k,v in f.items():
  groups.setdefault(k[2:],[]).append((k[:2],v))
 powers=[(i,j,ipow(R(-r(e1).b,r(e1).b),i)*ipow(R(-r(e2).b,r(e2).b),j)) for i,j in groups]
 return [sum((sum((v*ipow(x,m)*ipow(y,n) for (m,n),v in groups[i,j]),r(0))*z
              for i,j,z in powers),r(0)) for x,y in ANG]
def mono_upper(z):return R(0,r(z).b)
rem_rows=list(zip(*map(angular_signed_group,[f8,*F0,*F2])))
def gate_range(level,cap0):
 rho=R(r(level/(1+mono_signed(small_pos,cap0))).a,
       r(level/(1-mono_signed(small_neg,cap0))).b)
 rad=[mono_upper(cap0**j) for j in range(1,7)]
 tau=mono_upper(t)
 base=m2c+m4*rho+k6*rho*rad[1]
 result=[]
 for row in rem_rows:
  val=base+row[0]*rho*rad[3]
  val+=sum((x*rr for x,rr in zip(row[1:5],rad[1:5])),r(0))
  val+=tau*(row[5]+row[6]*rad[0])
  result.append(val)
 return min(q(v.a,S) for v in result),max(q(v.b,S) for v in result)
gates=gate_range(WL,xl)[0],gate_range(WH,xh)[1]
print('signed normalized gate derivative bounds',*(float(g) for g in gates),flush=True)
# Below inner level: rho=r^2/tau may go all the way down to zero.
# Above outer level: normalize by r^4, with tau/r^2 <= (1+u_max)/WH.
def exterior():
 rho=WL/(1-mono_signed(small_neg,xl))
 for row in rem_rows:
  a=mono_upper(xl)
  lo=m2c+(m4+k6*ipow(a,2)+row[0]*ipow(a,4))*mono_upper(rho)
  lo+=sum(v*ipow(a,j) for j,v in enumerate(row[1:5],2))+mono_upper(t)*(row[5]+row[6]*a)
  assert lo.a>0,lo
 for i in range(24):
  b=xlim*q(i+1,24); a=R(r(xlim*q(i,24)).a,r(b).b)
  lam=mono_upper((1+mono_signed(small_pos,b))/WH)
  for row in rem_rows:
   hi0=m4+k6*ipow(a,2)+row[0]*ipow(a,4)
   hi0+=lam*(m2c+sum(v*ipow(a,j) for j,v in enumerate(row[1:5],2))+mono_upper(t)*(row[5]+row[6]*a))
   assert hi0.b<0,(i,hi0)
 print('PASS: signs on entire complement of annulus')
exterior()
assert gates[0]>0,('inner',float(xl))
assert gates[1]<0,('outer',float(xh))
assert WH*t<(1-mono_signed(small_neg,xlim))*xlim*xlim and (e1*e1+e2*e2)*xlim*xlim<Zsmall*Zsmall
x=xh
ex=5*U(ss); ei=ss*U(ss); center=(ex,10000*ei,C*ei,1000*(par(ss)+B*ei))
for j,row in enumerate(T):
 Arow=hi(sqrtp(sq(row[0])+sq(row[1])))
 assert (Arow+e1*q(row[2].mag(),S)+e2*q(row[3].mag(),S))*x<q(center[j].a,S)
assert e2*x<Z0 and e1*x<Z0
u,du=wbound(x)
r2m=WL/(1+mono_signed(small_pos,x));r2M=WH/(1-mono_signed(small_neg,x))
print('ring',float(xl),float(xh),float(r2m),float(r2M),flush=True)
def weighted_D(f):
 return sum(q(x.mag(),S)*e1**k[2]*e2**k[3]*min(sum(k)+2,sum(k)-2+2*sum(k[2:])) for k,x in f.items())
coeffD=[weighted_D(f) for f in F0]
f8D=weighted_D(f8);p2D=weighted_D(f2);p3D=weighted_D(f32)
def root_up(y):
 from math import isqrt
 T=10**12
 return q(isqrt((y.numerator*T*T)//y.denominator)+1,T)
best=None
for jo in range(80):
 ll=r2m+(r2M-r2m)*q(jo,80);rr=r2m+(r2M-r2m)*q(jo+1,80)
 x=root_up(rr*t)
 u,du=wbound(x)
 termsE=(F6*rr**2*t,weighted(f8)*rr**3*t*t,*[g[i]*x**(i+2) for i in range(4)],t*g2[0],t*g2[1]*x)
 e=sum(termsE)
 fmax=max(abs(Amin-Bx*rr-e),abs(Amax-Bn*ll+e))
 E_D=4*termsE[0]+f8D*rr**3*t*t+sum(d*x**(i+2) for i,d in enumerate(coeffD))+t*(p2D+p3D*x)
 D_F=2*Bn*ll-E_D
 dv=3*Vq*x+2*Vl*t
 vlow=q('1.18')-Vq*x-Vl*t;vhi=q('1.19')+Vq*x+Vl*t
 assert vlow>0
 contr=(D_F-fmax*(du/(1-u)+dv/vlow))/((1+u)*vhi)
 slope=contr/(2+du/(1-u))
 assert slope>q(200),(float(ll),float(slope))
 best=slope if best is None else min(best,slope)
print('PASS: joint stationary constraints, constrained-radius gates, contraction on 80 radial bins',
      'slope',float(best),'left N bracket',h*par(endpoint))

```

### physical_polytope.py

SHA-256 (original bytes) aa948e8ad3cc094830d497ebb5a17e7680a14e5f80e31636919269c0bab5ada4

```python
"""Exact vertices of a bounded physical polytope in four dimensions."""
from fractions import Fraction as Q
from itertools import combinations
def dotq(a,b):return sum(x*y for x,y in zip(a,b))
def solve(rows):
 A=[list(map(Q,a))+[Q(b)] for a,b in rows]
 for i in range(4):
  try:j=next(j for j in range(i,4) if A[j][i])
  except StopIteration:return None
  A[i],A[j]=A[j],A[i]
  v=A[i][i]; A[i]=[x/v for x in A[i]]
  for j in range(4):
   if j==i:continue
   v=A[j][i]
   A[j]=[x-v*y for x,y in zip(A[j],A[i])]
 return tuple(row[4] for row in A)
def vertices(ineq):
 S=set()
 for subset in combinations(ineq,4):
  x=solve(subset)
  if x is not None and all(dotq(a,x)<=b for a,b in ineq):S.add(x)
 assert S
 return sorted(S)

```

### ray_bounds.py

SHA-256 (original bytes) c7694db06a72eae23efd16612429c77960547d653b952348b2fa79fdc13509d7

```python
"""Angular/ratio refinement of reachable physical rays, exact rational."""
from signed_bounds import ipow,outer
from joint_bounds import bern,pos
from verify_new import Q,R,r,S,dot
from math import comb
ZZ=r(0)
def arc(k,a,b):
 def xy(t):return (1-t*t)/(1+t*t),2*t/(1+t*t)
 aa,bb=xy(a),xy(b)
 x,y=outer(bb[0],aa[0]),outer(aa[1],bb[1])
 u,v=((x,y),(-y,x),(-x,-y),(y,-x))[k]
 return u,v,[[ipow(u,d-i)*ipow(v,i) for i in range(d+1)] for d in range(5)]
def bern_min(c,a,b):
 h=b-a
 d=[sum(Q(c[j],S)*comb(j,i)*a**(j-i)*h**i for j in range(i,5)) for i in range(5)]
 return min(sum(d[j]*Q(comb(i,j),comb(4,j)) for j in range(i+1)) for i in range(5))
def ray_certificate(P,n,left,right,facets,q2,stab,zeta,zmax,rmax,limits,depthmax=8,angmax=5,lower_facet=None):
 rows=[]
 for j in range(5):
  a0=4-j
  rows.append([[P.get((a0-i,i,j-l,l),ZZ) for i in range(a0+1)] for l in range(j+1)])
 base=8*n*n
 a_splits=0;subdiv=0;directional=0;leaf=0
 def test(A,B,orientation,d):
  nonlocal a_splits,subdiv,directional,leaf
  x,y,u=arc(*A);z,w,bp=arc(*B)
  combos=[[sum((v*w0 for v,w0 in zip(u[4-j],line)),ZZ) for line in row]
            for j,row in enumerate(rows)]
  h=[sum((v*k for v,k in zip(bp[j],line)),ZZ).b for j,line in enumerate(combos)]
  cc=[-v for v in h]; cc[0]+=r(left).a;cc[4]+=r(right).a
  sw=orientation;coeff=cc[::-1] if sw else cc
  gp=limits[int(sw)]
  cf=coeff[:];cf[0 if sw else 4]+=r(gp).a
  if stab-gp*zmax*zmax>(q2 if sw else q2/(zeta*zeta)) and pos(bern(cf)):
   leaf+=1;return
  F=[(dot(row[:2],(x,y)),dot(row[2:],(z,w)),slack) for row,slack in facets]
  if lower_facet is not None:
   dist,row=lower_facet
   da=dot(row[:2],(x,y));db=dot(row[2:],(z,w))
  stack=[(Q(0) if sw else zeta,Q(1),0)]
  while stack:
   a,b,depth=stack.pop()
   p=bern_min(coeff,a,b)
   stable=stab*(1 if sw else a*a)-q2
   # On a deficient face the physical first coordinate must have moved
   # at least the given distance from equilibrium. This gives a lower
   # (not just an upper) feasible radius on the same ratio interval.
   xi=R(r(a).a,r(b).b)
   L=Q(0)
   if lower_facet is not None:
    vmax=(da*xi+db if sw else da+db*xi).b
    if vmax<=0:continue
    L=dist*Q(S,vmax)
   if p>=0 and stable+p*L*L>0:continue
   M=zmax if sw else min(rmax,zmax/a)
   if M<L or (p<0 and stable+p*M*M>0):continue
   for aa,bb,slack in F:
    value=(aa*xi+bb) if sw else (aa+bb*xi)
    if value.a>0:M=min(M,slack*Q(S,value.a))
   if M<L or (p<0 and stable+p*M*M>0):
    directional+=1;continue
   if depth<depthmax:
    mid=(a+b)/2
    stack.extend([(a,mid,depth+1),(mid,b,depth+1)])
    subdiv+=1;continue
   # Entire direction tile is replaced by its four angular children.
   assert d<angmax,(A,B,sw,float(a),float(b),float(M),float(stable+p*M*M))
   a_splits+=1
   ka,al,ah=A;kb,bl,bh=B
   am=(al+ah)/2;bm=(bl+bh)/2
   for x in ((ka,al,am),(ka,am,ah)):
    for y in ((kb,bl,bm),(kb,bm,bh)):
     test(x,y,sw,d+1)
   return
  leaf+=1
 # The polynomial is homogeneous even, as are lambda penalties, but physical
 # facets are NOT centrally symmetric. Verify both oriented rays separately.
 for ka in range(4):
  for kb in range(4):
   for i in range(n):
    for j in range(n):
     for sw in (False,True):test((ka,Q(i,n),Q(i+1,n)),(kb,Q(j,n),Q(j+1,n)),sw,0)
 return 2*base,leaf,directional,subdiv,a_splits

```

### roots53.py

SHA-256 (original bytes) dcd24eb86602d0ab5e73367c23384f1ae9f4c12bdc8d700c5edfb818e3b623c1

```python
"""Exact Descartes test via interpolation at nonnegative integer nodes."""
from fractions import Fraction as Q
from math import factorial
if not __debug__: raise RuntimeError('assertions required')
d,e,h,c,alpha=map(Q,['3.22581','1.12903','7.41935','13579.6','30.1451']);beta=d*alpha;B=beta/h;C=c/e;K=d*(1+C)+C+B*d
left=(B-d)/K;right=1/d
assert 0<left<Q('.00022978608102225194')<Q('.00022978608102225196')<Q('.005')<right

def values(t):
 s=(left+right*t)/(1+t);D=(1+s)*(1+C*s);u=(1-d*s)/D;i=s*u;v=s*(K*s-B+d)/D+B*i
 # Characteristic polynomial from expansion in first row
 m=d+C*i
 a=m+e+h; b=m*(e+h)+e*h+c*i-beta*u; k=m*e*h+c*i*h-beta*u*e
 p=a+u; q=b+u*a+u*v; f=k+u*b+u*v*(e+h+c+beta); g=u*k+u*v*(e*h+c*h+beta*e)
 den=D*(1+t)**2
 return [p*den,q*den**2,f*den**2,g*den**2,(p*q*f-f*f-p*p*g)*den**5]
def check():
 rows=[values(Q(j)) for j in range(11)]
 for k,col in enumerate(zip(*rows)):
  z=list(col);out=[Q(0)]*11;basis=[Q(1)]
  for j in range(11):
   for i,b in enumerate(basis):out[i]+=b*z[0]/factorial(j)
   z=[b-a for a,b in zip(z,z[1:])];basis=[a-j*b for a,b in zip([0]+basis,basis+[0])]
  assert (out[0]<0 if k==4 else out[0]>0) and all(v>=0 for v in out[1:]) and any(v>0 for v in out[1:])
  print(''.join('+' if v>0 else '-' if v<0 else '0' for v in out))
 print('PASS: unique simple physical Hurwitz zero')
if __name__=='__main__':check()

```

### signed_bounds.py

SHA-256 (original bytes) f462d813c4322406849c92caaf5ab69b974b632e3711e1fba46e4a1798eba9b2

```python
"""Signed homogeneous block-polynomial bounds on rational charts of S^1 x S^1."""
from verify_new import Q,R,r,S
Z=r(0);O=r(1)
def outer(x,y):
 a=x*S; b=y*S
 return R(a.numerator//a.denominator,-((-b.numerator)//b.denominator))
def ipow(x,k):
 if k==0:return O
 z=[x.a**k,x.b**k]
 if k%2==0 and x.a<=0<=x.b:z.append(0)
 d=S**(k-1)
 return R(min(z)//d,-((-max(z))//d))
def pieces(n):
 def xy(w):return (1-w*w)/(1+w*w),2*w/(1+w*w)
 U=[]
 for i in range(n):
  a,b=xy(Q(i,n)),xy(Q(i+1,n))
  x,y=outer(b[0],a[0]),outer(a[1],b[1])
  U.extend([(x,y),(-y,x),(-x,-y),(y,-x)])
 return U
def bounds_groups(items,n=24,half_a=False):
 # Everything here is homogeneous of fixed total degree (one dictionary per k).
 # For even k=4 and k=2, simultaneous reversal of the two blocks preserves sign.
 U=pieces(n)
 AA=U if not half_a else [u for j,u in enumerate(U) if j%4 in (0,1)]
 B=[[ [ipow(x,k-i)*ipow(y,i) for i in range(k+1)] for k in range(5)] for x,y in U]
 A=[[ [ipow(x,k-i)*ipow(y,i) for i in range(k+1)] for k in range(5)] for x,y in AA]
 result={}
 for name,P in items:
  k=next(iter(map(sum,P)))
  assert k<=4 and (not half_a or k%2==0) and all(sum(x)==k for x in P)
  ans=[]
  for j in range(k+1):
   a0=k-j
   cc=[[P.get((a0-i,i,j-l,l),Z) for i in range(a0+1)] for l in range(j+1)]
   if all(v.a==v.b==0 for row in cc for v in row):ans.append((Q(0),Q(0)));continue
   lo=None;hi=None
   for u in A:
    q=[sum((x*y for x,y in zip(u[a0],row)),Z) for row in cc]
    for w in B:
     v=sum((x*y for x,y in zip(q,w[j])),Z)
     lo=v.a if lo is None else min(lo,v.a)
     hi=v.b if hi is None else max(hi,v.b)
   ans.append((Q(lo,S),Q(hi,S)))
  result[name]=ans
 return result

def unit_cells(n,kmax=8):
 """Midpoints and outward Taylor data for u -> ((1-u²)/(1+u²),2u/(1+u²))."""
 def pm(w):return (1-w*w)/(1+w*w),2*w/(1+w*w)
 def orbit(x,y):return ((x,y),(-y,x),(-x,-y),(y,-x))
 U=pieces(n)
 for i in range(n):
  a,b=Q(i,n),Q(i+1,n); mid=(a+b)/2
  radius=r((b-a)/(1+a*a))
  for (x,y),(c,d) in zip(U[4*i:4*i+4],orbit(*map(r,pm(mid)))):
   yield ([ipow(x,j) for j in range(kmax+1)],[ipow(y,j) for j in range(kmax+1)],
          [ipow(c,j) for j in range(kmax+1)],[ipow(d,j) for j in range(kmax+1)],radius)
def unit_poly(coeffs,cell):
 """Intersect naive box with a mean-value enclosure on its unit-circle arc."""
 X,Y,A,B,rad=cell
 v0=plain=der=Z
 for (i,j),c in coeffs:
  plain+=c*X[i]*Y[j]
  v0+=c*A[i]*B[j]
  if i:der-=i*c*X[i-1]*Y[j+1]
  if j:der+=j*c*X[i+1]*Y[j-1]
 radius=(R(der.mag())*rad).b
 return R(max(plain.a,v0.a-radius),min(plain.b,v0.b+radius))

```

### trial56_2e-09_50.json

SHA-256 (original bytes) 6388d5cc4dd526ffc1eb1fde949348c66baada02fb0f3abcd69b2889a3aac21e

```json
[[117.75992212102973, 70.21912683304531, 69.81911341061274, -50.67837355133477, -515.1202625990358, -26.420014025587456, -70.63024255967964, -324.6635870168608, 53.84535042501047, 33.7913955290003, 1071.92537903514, -67.81353902735701, -25.034829487953143, 215.59755638164927, 476.84410807278994, 90.37872752747421, 321.72366256741765, -34.287956336570055, -240.11824724721234, 894.6305959511677, -406.59808181209644, 14.242518789693204, -50.06794768289047, 124.42914281076884, 768.4162613179216, 819.764026792305, 350.94154690007736, -37.994299920404636, -888.8982663116453, 330.5579706295785, -138.237233675362, 476.2297869478572, 1065.3579947499256, 1123.4237888851217, -1047.017564141968, 453.1878160269089, -114.41510766946747, 34.56060513240824, 427.55082442980483, -1418.694144763675, -48.1071501925771, 1362.6787383557305, -1292.0767441253938, 397.44183820042724, -592.8020680636529, 7387.62952833321, 12.32204356236017, -51.089963094287604, 1348.5806133165167, 658.3894913671074, 278.8453456731508, 2067.6691338672003, -2308.5318286513602, -1576.1571209571036, 619.6035756019356, -2110.5207689127087, 265.1085541999733, -6.590341277160494, -0.0983439451670678, 9.19462609828737, 259.4710888078779, -0.21354070934810196, 19.964899475397537, 9874.146058901293, -1025.04384344377, 12404.418127244418], [[[0.0, -0.0, -3.53970565122991e-06, -2.2992626938723517e-05, 1.3239375991803582e-05, -0.0001672242453400706, -0.00022788280276055865, 0.00030591937841069106, -0.0009245870931655634, 0.0008557957160398603, 0.004397102096631124, 0.012575151694638423], [-0.0, 0.0, 3.0952686857473004e-06, 0.0001988855818915007, 0.0002050776398069096, 0.00010458486169497675, 0.0006328274168964363, 0.0007814756009901439, 0.002061027106175595, -0.00810378128084992, 0.006009596443211928, -0.0006947755388184148], [-0.0, 0.0, 2.566138689274699e-06, 3.759473992049982e-05, 3.732804377373507e-05, -4.7156927248917816e-06, -2.3257383330977666e-05, -0.00021263459814350162, -0.00012861901849711536, 0.0005404330680080339, -0.0003285837464732344, 0.00021787340893570203], [0.0, 0.0, 7.344189549925987e-05, 2.067170462073185e-05, 4.1418026212423225e-06, 9.52864014446669e-05, -9.621789392212449e-05, -3.668960887130164e-05, -0.0001810612774928339, 0.0004909734909686192, -0.0001502238774446157, 0.0006953640689350279], [0.0, -0.0, -4.808128816876817e-06, 0.00020596114184915872, 0.00011145852985749843, 0.00199106503274108, -0.0004333210647884719, 0.0007552114253571094, -0.0002747752862332476, 0.0011733226439372543, -0.001462282232698785, 0.0010160917258707867], [-0.0, 0.0, 2.1819992561874584e-06, -0.0004398773123694355, -0.0005517113358550812, 0.0006028578807454109, -6.256154983535818e-05, 0.001593378129202645, 0.0005030762628969929, -0.0026079465723455792, 0.0014759007856288986, -0.0005443692491669903], [-0.0, -0.0, 5.099698261369619e-06, -2.1323448871942228e-07, -2.0945673315492632e-05, 3.0089875691955367e-06, 2.2335074915942098e-05, 6.28545047455654e-05, 9.528940004142097e-05, -0.0004202139772669475, 0.00027867242205732213, -9.069110790195537e-05], [0.0, 0.0, 1.5671548789844197e-07, 0.00010627158399549667, -0.0005102183154677423, 0.0004538155013626404, 0.0016728997867651845, -0.001752924651068769, 0.00012439619059506375, 0.0014488872177467864, 0.00017616464150813828, 0.0016501998446966626], [-0.0, -0.0, 1.176150275874644e-06, -0.0003736114610331043, 0.0007008375769288611, 0.000522375771318918, 0.0008675579585157297, -0.0009518483978265961, -4.426251167744502e-05, 0.00043102928260141366, 3.1379038896899304e-05, 0.0005504938329242752], [-0.0, -0.0, 1.949106148310248e-07, 2.623227439833714e-06, 2.716357507308605e-05, 1.733463642350827e-05, -7.633525135305914e-06, 0.0005628937058061074, 0.00502515769796042, 0.00662034678317353, 0.0075065647345511684, -0.0027603280961329565], [0.0, -0.0, -4.4372375269965034e-07, -9.231455019471326e-06, -3.875702326497154e-05, 0.00020073768413800283, -0.0003066473815011079, -0.000978761803570371, -0.006727722546348466, 0.0005709028142724239, 0.007652062844532727, -0.003777699895138825], [-0.0, 0.0, 8.132299385592269e-07, 7.096944570543062e-05, 0.00011295274538041867, -0.00031830829692421016, 0.0010854422737639397, 0.0031827040025204545, -0.003518829709172897, 0.0029164109924808826, -0.001187330973294194, -0.0005823678443990069]], [[-0.0, -0.0, -1.8802321572313144e-06, 1.6622818679039953e-05, -4.122996567516456e-06, 1.0071754237835446e-06, 0.0004170261003685124, 0.003044644504717236, -0.0017668380665294204, 36.62485439562541, 5.27857948339046, 43.463309979366564], [0.0, 0.0, 1.4349364121739771e-06, -0.00018197014712559886, -0.00025309293812340595, -6.0418624996388156e-05, -0.001295261845605504, 0.001103359906769634, -0.0005651201038391495, 4.25947895407973, 63.17535836436027, -66.7639529901771], [0.0, 0.0, -1.7897670573699785e-06, -6.0779239028012886e-05, -2.0617966794514633e-05, -4.400118643568478e-05, 6.774925634043708e-05, -0.0001986069488874091, 2.3983497622720012e-05, 0.8777303124145516, -3.4848278313217276, 5.271741092239689], [0.0, 0.0, 4.2262478876796835e-05, -5.5112882863799344e-05, 4.1352757468938206e-05, 0.00010499088445521115, 2.9139158837516904e-05, 9.604571389269985e-06, -2.7125377799536974e-05, 1.8375062602964254, -2.562431143133102, 6.902106941347234], [-0.0, -0.0, -3.21033124130753e-06, -0.0003108479216314333, -5.779215773765325e-05, 0.0020371699180795713, -0.0004717971158328681, -0.0005699559488325067, 0.0003970614143843256, 1.060706995147245, -2.6917891993768532, 29.655909605442496], [0.0, 0.0, 1.4640402437141897e-06, 0.0005818812729435525, 0.0004233612067854747, 0.0010046266332898674, -0.0002728260981029943, 0.0011495937713390013, -0.0002106280568201164, -4.224016849804421, 17.582112842893675, -20.94000307188215], [0.0, -0.0, -2.5736630159943834e-07, 5.590781841938755e-06, 1.2170088964866314e-05, 7.206026984727404e-06, -9.12413340898791e-05, 3.998680890313996e-05, -1.0620634189119861e-05, 0.03777646477750531, 3.325049900231476, -3.426478767471156], [-0.0, 0.0, -9.535215676862894e-07, 2.161949801783692e-05, 0.0005154931446877771, -0.00042618954975900004, -0.0016983608457371117, -0.0030606570586316066, 0.0011468033038287888, 18.121979866661203, 7.617285156346854, 30.35046810042914], [0.0, -0.0, 1.89496600073804e-06, 0.00035336572992306363, -0.0008862608908491661, 0.00018703935635111022, -0.00040272733663331413, -0.0021127821248372557, 1.2820342138241464e-05, 10.06022011281213, -3.1191082183496106, 13.019517510171404], [0.0, -0.0, 1.1948032241012902e-07, 1.0834347277315295e-05, -5.6900619433754494e-05, 3.4965165736804063e-05, 0.0003136886383746196, 0.0010221314497699584, 0.008214215739061363, 8.587787112040486, -1.5652545339292747, -17.31456808017707], [-0.0, -0.0, -2.3720565530255213e-07, -3.917195821302816e-05, 9.616869757040285e-05, 0.0003002683854520784, 6.966673963432299e-05, -0.0008475388756156594, -0.00128190303752368, 18.60067911132341, -48.89668306132226, -99.6237218662487], [0.0, 0.0, 2.253294260671548e-07, 2.1415368631051263e-05, -0.00013664707650627408, -0.00022221572340871675, -0.0021453738865092067, 0.0028384598093081823, 0.00018721586550180807, -9.472251695695656, -46.30734748793949, 13.066837296655986]], [[-0.0, -0.0, 7.573551360023009e-06, 5.826937823960088e-06, 1.5873950958496006e-05, 8.062566469921763e-05, 0.00033841936809446893, -0.0006269791481288998, 0.002228665453843037, -0.882850653862094, 0.6833990817802318, 223.67881872724843], [0.0, 0.0, -1.010619246711628e-05, -0.0002162856252371969, -0.00019390970114664267, -1.79332216584715e-05, 0.0006702437654316764, 0.0007889510726469864, -0.002299755279629721, -5.59704388703344, 80.93188286039802, 11.434434216800533], [-0.0, 0.0, -2.931255467961951e-05, 1.4410668200359889e-05, -0.00010195517284912558, 1.7208437560060804e-05, 5.0599136767126054e-05, 0.000216626653385475, 9.801260744357669e-05, 0.3458640622660334, -6.732010564096577, 3.1249954005833254], [0.0, -0.0, -0.00011715664595398064, 7.286826645776985e-05, -0.00016077803051978493, -8.923262943310231e-05, -0.00016031142499757132, 0.00021227987665018377, 0.00018565852943263104, 0.3507816622226039, -5.538819536393216, 15.490819508221586], [-0.0, -0.0, 1.441100300370708e-06, -0.000162491011058897, -0.00023748794273919092, -0.0020818581245724073, 0.00041343631071510105, -0.0019109860181047024, 0.0012718164409519879, 2.709677987481522, -4.55498012884594, -7.640696330944005], [-0.0, 0.0, 1.3233333042290866e-06, 0.0004863044834514232, 0.0005226769152086641, -0.0005992276009782888, -0.0004840452419446038, -0.00145613768749141, -0.00016040269897098295, -1.4898757512981313, 37.77541344387347, -3.9005476877881233], [-0.0, -0.0, -2.5201078706624976e-05, 3.567927970348157e-06, 3.516386714336326e-05, 1.1973216747969738e-05, -7.354016591003925e-05, 4.730552066062778e-05, -0.00012330464728775033, -0.21909773328018134, 3.9237196310383995, 1.0671494776339696], [0.0, 0.0, -1.2983679134818634e-05, -2.050119841338339e-05, 0.0005121219723039188, 0.0002985885185303129, 0.00338200525153613, -0.001236825377042023, 0.0009695534310357435, -0.26206164448463304, -7.029651138059096, -28.914326728898814], [-0.0, -0.0, 1.7394402066368754e-05, 0.00032058635564160263, -0.0010430943492500191, 0.00013530591770598055, 0.0014069646820685858, 7.390846910291675e-05, -0.000115962032234267, -0.4699293901471148, -0.2815310814096488, -8.293589047892839], [-0.0, 0.0, -4.866165166860392e-07, -1.2516940794165536e-05, -3.0468434617395164e-05, -9.195610329922406e-05, -0.0002381008645896753, -0.0005874728271389592, 0.0016643486631088937, -25.771822073312112, -16.460570643359194, -17.010691976773582], [0.0, -0.0, 2.025571226814465e-06, 2.305668372103308e-05, 3.5999113603077864e-05, -0.00013591990047419973, 5.2294400073811846e-05, 0.003080890425220672, 0.008195816866034796, 1.9742021005576318, 19.142385639061985, -33.506017361342884], [-0.0, 0.0, -5.60025463985998e-06, -9.189155906258689e-05, -0.00023883340709767895, 0.000873704781689511, -0.000771294824319984, -0.00463266128657601, 0.00382310483629008, 3.190391596788015, 19.857267353825737, -35.61882708311317]], [[-0.0, -0.0, 1.669738083501328e-06, -1.7927486881658962e-05, 4.786629548156984e-06, 4.592026769284574e-05, 0.0003002231524344044, -0.00037441733639938474, 0.00445699418369353, -0.007286457661494434, -0.011583881111687967, -14.758093883401267], [0.0, 0.0, -8.651021393197876e-07, 0.00012890231857342962, 9.910360732146706e-05, 2.801489634728932e-05, -0.00024474081034570066, 0.0012838212471124044, 0.00317634610945881, 0.007532306939214967, -0.006721024120803903, -28.259090758306083], [0.0, 0.0, 7.548410626450562e-07, 8.440168086778471e-05, 3.750122176101776e-06, -2.7397256095333767e-05, -6.452355987436949e-05, 1.4114609031952937e-06, -0.00015367378969243862, -0.0005227495315842432, 0.00012288060292956791, 1.4106167573236672], [-0.0, 0.0, -3.779960277534076e-05, 7.090600541820244e-05, -5.787839570347296e-05, 0.00010786259175360898, -9.726276021811259e-05, -5.2725166036689715e-05, -2.9616183678508535e-05, -0.0006878105476874831, -0.0003490398011629318, -0.41620964130816307], [-0.0, -0.0, 3.792665883321692e-06, 0.0002475492113129402, -0.00016049665302746984, 0.0014124630757423927, -0.0011800444468465319, -0.0006856005460441457, -0.001814014789860912, -0.0008475941486839976, -1.434835596002097e-05, -13.374877952869067], [0.0, 0.0, -1.9114974920471336e-06, -0.0007598513700750367, -0.00019381068138579898, 0.00045525386906318727, 0.0003313387813557173, -0.0009517062204382312, 0.00013218013232953098, 0.0020386528106150614, -0.0004004990498030876, -10.962158473248232], [0.0, -0.0, -3.247804192661291e-06, -2.9006337813270327e-05, -3.5362220510940594e-05, -1.1081995486813788e-05, -2.851260911523683e-05, 5.743351002392024e-05, 8.737108801594924e-05, 0.0004051072383688735, -0.00031212643092011223, -1.4766505431969887], [-0.0, 0.0, 5.937072035466271e-07, -0.00012832554802091496, -0.00038574289570147513, -0.000781430220052313, -0.002164493079137681, 0.00048747756145322424, -0.0026330764373119924, -0.0011519240062815863, -0.0054172555054343135, -9.169529798905623], [0.0, -0.0, -1.8690538567267718e-06, -0.000144756094136058, 0.0008988361068134724, -7.754050658115325e-05, -0.0011412230927759066, -0.001011996265015113, -0.0011949336132764726, -0.00044067949308591246, -0.0011095031591759853, -5.688192893207313], [0.0, -0.0, -1.1425895480182134e-07, -8.798921065921963e-06, 8.566420494025437e-05, 0.00025129031781292527, 0.0009706247670711391, 0.0006438590448437709, -0.004715080037586512, 0.0011368202251339872, -0.015699939378607607, 15.908246380560898], [-0.0, -0.0, 2.9824885415091876e-07, 4.259333569843977e-05, -0.00011378047472690557, 5.333599718105147e-05, -0.0009967173370178464, -0.0018478444678436499, 0.00354702984588939, 0.0033710999267638534, -0.005613409527425575, 37.389379835420186], [0.0, 0.0, -2.751216892751004e-07, -0.00023388421027587653, 0.0001336229818588698, 0.0005290505495631242, -0.0008566964677224954, 0.003078085678321016, 0.001991875511013761, -0.0017819941112752805, 0.0016742745635734853, 22.342727912105108]], [[-0.0, 0.0, -0.0, -5.854146013190416e-06, -3.466997406339298e-06, 6.023685974053695e-05, 4.949452521280658e-05, -0.00011118527161988057, -0.0002718967559085053, -0.0008261324777482645, -0.008729862869156366, 38.04021862072345], [0.0, -0.0, 0.0, 5.163442816407107e-05, -5.7388750594456354e-05, -6.211297632269228e-05, -0.00015195750319312373, -0.00031573799758010084, 0.00125978976685838, 0.0035717661868678477, -0.007730214072671479, -10.138787340120574], [0.0, -0.0, 0.0, 8.972058152861044e-06, -9.561344791669598e-06, 1.1328580654039384e-06, 5.374991459992268e-06, 8.157258283025124e-05, -6.584207405225846e-05, -0.00024172454470603182, 0.0004049436305520426, 1.2564041833225918], [-0.0, -0.0, 0.0, 4.079747454069628e-06, -1.3969602477463991e-06, -1.8406103919562564e-05, 3.131150506893947e-05, 1.3860072620170929e-05, -9.517079500016001e-05, -0.0002381695452831479, 2.249256707013974e-05, 2.604654389068797], [-0.0, 0.0, -0.0, 5.15651490127702e-05, -3.358797960491651e-05, -0.0004950027683793148, 0.0002494333696299558, -0.00033588362717127063, -0.000305455479202149, -0.0005603073561036476, 0.0013386805724876852, 4.695642310701803], [0.0, -0.0, 0.0, -0.00011171775070924203, 0.0001462061672167249, -0.00014709637632597753, 5.509584313463512e-05, -0.0006438045370299279, 0.00019519361851177202, 0.001159454366039022, -0.002115218075915757, -4.546275468017841], [0.0, 0.0, 0.0, -4.056215670377225e-08, 5.056937993852577e-06, -1.6260130508625854e-06, -4.909562367373401e-06, -2.5077444384398898e-05, 5.7585436934710064e-05, 0.0001888551544651805, -0.0003524913263738112, -0.6846669389383961], [-0.0, 0.0, 0.0, 2.845449982145646e-05, 0.00013557464337375693, -0.00023342528856247838, -0.0004256303567387096, 0.0005882879899522744, 8.140646207785245e-05, -0.0006955673504776923, -0.00025577828592530336, 6.156659161608449], [0.0, 0.0, 0.0, -9.643093623409115e-05, -0.0001864874438145535, -0.00018896931993090595, -0.0002052459223684759, 0.00032497581371731133, 1.9629163540702307e-05, -0.00020243941531924655, -2.668254049023062e-05, 2.205268960754306], [0.0, 0.0, 0.0, 8.369479965504246e-07, -6.413592172448379e-06, -3.4551655288779758e-06, 2.616262178589165e-06, -0.00019228662095542817, 0.0018477525458657895, -0.004279353164941203, -0.005546763745723587, -17.72006733242159], [-0.0, 0.0, -0.0, -2.8885505408078186e-06, 1.0081426755984262e-05, -3.335648703728738e-05, 9.040995835716876e-05, 0.0005101521976598425, -0.002856926782692583, -0.00019511073375910783, -0.007347625782070854, -19.35992907392968], [0.0, -0.0, 0.0, 2.043636861876677e-05, -3.454416464832509e-05, 5.100378337062008e-05, -0.0003018666748218622, -0.0011503545840292283, -0.0018752755516664543, -0.0011940346586821616, 0.0013254198202032439, -1.437348529940971]], [[-0.0, 0.0, -2.9587109098082242e-06, 2.129363707264905e-05, -2.7356148943682885e-05, 7.201685439209853e-05, 0.00025436849076410144, 0.0008749727118223702, 0.0127099660118814, -0.002897479953155179, -0.026600529586448207, -22.75737352130692], [0.0, -0.0, 1.3770421153775045e-06, -7.808690868227203e-05, 0.00022355903988703385, -0.0003511513108807707, -8.10212228886428e-05, 0.0007672839257287449, -0.0029515095290831702, -0.00029377438774497286, 1.1609691044986545, -89.33211499638688], [0.0, -0.0, 3.7384584301676563e-06, -5.541025478477283e-06, 7.544916175475358e-05, -6.0618042744075716e-05, -1.7388590143756234e-05, 3.6647755157248396e-05, 0.0003514156954267755, -2.922361284669697e-05, -0.19110287365905368, 5.728495990120215], [-0.0, -0.0, 6.237522777295162e-05, -2.4802772010907473e-05, 8.001423841868221e-05, 8.63785545027991e-05, -5.347710996873448e-05, 4.245399114662249e-05, 0.0008040428641672906, -0.00016515653689249093, -0.3187353585918992, 3.1427123695366728], [-0.0, 0.0, -5.654510260868104e-06, -0.0001858972922453783, 0.00038819491367111285, 0.0011923122403055522, -0.0013468219229051384, -5.080418068351022e-05, 0.0008453343420235976, 0.0006532781044858372, -2.747068787999349, -0.8500950352452304], [0.0, -0.0, 3.804454889670809e-06, 1.5870788611579277e-05, -0.0007744385537864182, 0.000890697877925464, -0.00019438625492694563, 0.0001409128120753629, -0.001233849318890431, 0.001006106321970668, 0.16878892546465868, -26.921281324834638], [0.0, 0.0, 1.393613174244792e-05, -3.516512330542451e-05, -2.5727879556868483e-05, 7.811989873726268e-08, 1.6596820388815273e-05, 3.531624211573158e-05, -0.00019239569763030586, 2.4876777377999883e-05, 0.05990203799989058, -3.9771781538339943], [-0.0, -0.0, 6.458707557031336e-07, -0.0003416830606242135, -0.0002836213452113651, -0.001046461724616919, -0.0014671192890283952, 0.00035830547199549527, 0.0016343067619168077, 0.0007427971583977239, 0.19362903640856166, 7.78966804434237], [0.0, 0.0, 1.759406536039149e-06, 0.0007427072592058915, 7.218481171416047e-06, -0.00023879575042429031, -0.0010119063161391519, 0.0006199443209262744, 0.00019915106227179425, 0.00015864522661758826, -1.1422153482399888, -4.169192936804371], [0.0, 0.0, 8.674462396179576e-08, 1.6981416090608693e-05, 5.8434414869794765e-05, 0.00020556341646369903, -0.0002077335698076388, 0.0014528558765115548, 9.329195105847487e-05, 0.00039119011211007657, 17.87300572531549, 8.130902397456401], [-0.0, -0.0, -3.7476011704979654e-07, -3.98603753102185e-05, -3.480782173813619e-05, 6.877192147365783e-05, -4.449185016038307e-05, 0.0037561335127054307, -0.002461617542792899, -0.014622686257144437, -1.9138692449748325, 9.961020403873302], [0.0, -0.0, 4.557669874705956e-07, 3.159516997561915e-05, -2.078744598531535e-05, -1.8527647838937217e-05, -0.0002485572498535027, -0.005724300002317775, 4.857430313516162e-05, -0.009896609847734923, 3.345713386329805, -7.4364164113771]], [[-0.0, 0.0, -0.0, 5.236657319444234e-06, -3.4762693549064333e-06, -5.260908047360576e-05, -4.376017308257273e-05, -8.682403093171981e-05, -0.000272903573831723, -0.0007154273204243116, 0.026592600744642717, -16.040595977256764], [0.0, -0.0, 0.0, -4.6002644910964574e-05, -5.17242001746697e-05, 6.667749611415032e-05, 0.000147834846797684, -0.00020157572819078497, 0.0007661618454301321, 0.0033319923322758225, -0.004597571538967093, -19.668415712381893], [0.0, -0.0, 0.0, -8.612530744478323e-06, -8.61226852807488e-06, -2.5106045901060312e-06, -7.201919372672021e-06, 5.4607672711227124e-05, -4.241576429617611e-05, -0.0002299863546117546, 0.0006710191454808878, 1.0561062588409968], [-0.0, -0.0, 0.0, -4.497607757542398e-06, -3.0108353395249707e-07, 1.6534189715035485e-05, -2.8981076950220063e-05, 7.81960860348048e-06, -6.245983395434019e-05, -0.00022018806575865884, 0.0016576272963971558, 0.3771541532960966], [-0.0, 0.0, -0.0, -4.657203189519566e-05, -2.6179403710683442e-05, 0.0004472803421861524, -0.00022381317464522323, -0.00021465754045447207, -0.0001336425482414931, -0.0005025982802337796, 0.0028644296706617474, 4.185645104896464], [0.0, -0.0, 0.0, 0.00010259616765544532, 0.00013161758535444343, 0.0001404900118075776, -3.682079140833622e-05, -0.0004182859691489569, 0.0001441212212700286, 0.0011196825901379154, -0.0021053250265170493, -5.040950523629533], [0.0, 0.0, 0.0, 4.452377287706984e-07, 4.542543613484114e-06, 2.658716731577298e-06, 5.910009347822799e-06, -1.680582019415193e-05, 3.5868878477826394e-05, 0.00017667476040483766, -0.0003502292581997983, -0.9173912372767599], [-0.0, 0.0, 0.0, -2.4057937961263756e-05, 0.00012373566626461898, 0.00020173176119469037, 0.00036295688785652387, 0.0004841852032651849, 4.700145540579793e-05, -0.0007135392021704081, 0.003868951668433826, -0.43909731628616505], [0.0, 0.0, 0.0, 8.483856652674036e-05, -0.0001732094200912507, 0.00016886714583559702, 0.0001665649500895588, 0.0002690050379915646, -8.903706160677721e-07, -0.0002494612185033684, 0.0013320735195239538, 0.03040444152015063], [0.0, 0.0, 0.0, -3.137644096442272e-07, -5.774661075532872e-06, 7.662749182155999e-07, 4.6289795138719135e-06, -0.00017096611181402203, 0.001456829577684558, -0.00404552056237551, -0.008109328245325424, -13.324392111308319], [-0.0, 0.0, -0.0, 1.925011141097874e-06, 8.90075345891794e-06, 2.8131459680378657e-05, -9.573647168098327e-05, 0.0002737732396922513, -0.0020022531319204046, -0.0007339763498835368, -0.011202483873933874, -18.622089553931332], [0.0, -0.0, 0.0, -1.6749507342303604e-05, -2.9328265828345208e-05, -1.697381305398568e-05, 0.00029996141833514556, -0.0007676613357044359, -0.001225101314097052, -0.0011842866641703599, -0.0006640521136886786, 4.714143214531394]], [[0.0, -0.0, 0.0, -1.6949422732142192e-05, 5.062478588036125e-06, 1.8889983271885698e-05, 0.0004429062433106817, -0.00015271578326368372, 0.0009184273979562708, 0.008673011292288896, 0.05222768580923017, -80.80336558003027], [-0.0, 0.0, -0.0, 0.00011095598668930399, 5.785862640507086e-05, -2.723258351626581e-05, -5.037439029739151e-05, -0.0011927008910149564, 0.0012806128671795684, -0.0057618993150155605, 0.5813048053034271, -112.21238022065224], [-0.0, 0.0, 0.0, 7.013344072905251e-05, 4.7723321147270315e-06, -1.4310632830110282e-05, -8.512688867332046e-05, 1.477508240446526e-05, -9.645635044356653e-05, 0.0004226194016241782, -0.02725653740568892, 4.4873017453358495], [0.0, 0.0, -0.0, 5.8380833976041614e-05, -3.199527690131086e-05, 9.770361464012151e-05, -9.147936382384575e-05, 6.094757069526286e-05, -4.807328342421852e-05, 0.0006317945649213378, -0.07195688186742882, -0.8437787907049347], [0.0, -0.0, 0.0, 0.00016962739463863993, -5.925107300623832e-05, 0.0011134418844414423, -0.001053270882903146, 0.0011480788649212742, -0.000220504896053589, 7.527941199198936e-05, -0.8300726298245265, -13.074486240977832], [-0.0, 0.0, -0.0, -0.0006456993050459619, -0.0001349145624805692, 0.0003107196902843244, 0.0005049442316290917, 0.0009734535600221175, 0.000693591156409533, -0.0016038943715455292, -0.10543584816129745, -19.101773006523395], [-0.0, -0.0, -0.0, -2.423348313756219e-05, -3.5563965066342546e-05, -5.7677485755221615e-06, -1.8722346891932993e-05, -3.9301853528828766e-05, 3.080215771980983e-05, -0.00032878840221640444, 0.024665274613192546, -5.2906708732249506], [0.0, 0.0, 0.0, -0.00011093435400917428, -0.00032163264532131784, -0.0004813954075559589, -0.002317109050158636, 0.0006644300058370621, -0.001351235397036676, 0.0006830532706825352, 0.21540709894356713, -27.00983879069838], [-0.0, -0.0, -0.0, -0.00012441887153444482, 0.0007288293884772824, -0.00011629945739062583, -0.0009783793788871447, 0.00134585932831826, 0.000458770919968989, 0.00026667736218064615, 0.01753316623922971, -5.456951995400206], [-0.0, -0.0, -0.0, -2.9434776361870995e-07, 6.326190453074844e-05, 0.0001392292912982692, 0.00047468275523077986, 0.000533911181374611, -0.004036483404789899, -2.2658958625680964e-05, 5.08829899629659, -17.280321460923503], [0.0, -0.0, 0.0, 2.825482092738559e-05, -9.26876915551511e-05, 5.4510121281151874e-05, -0.0005223905332230092, 0.00013766183601182525, 0.004477266347903179, 0.0005062318065067827, 4.520210906889409, 31.38356896497979], [-0.0, 0.0, -0.0, -0.00019616825609061026, 0.00012789378825631137, 0.000301320057934201, -0.0008400093783183095, -0.00405488979405563, -0.0007571908667716332, 0.0012332866763175112, 0.42985093638868116, 20.36974172330929]], [[0.0, 0.0, -0.0, -5.1244857905776326e-06, -3.235747291560032e-06, 5.704253645898897e-05, 3.8117837379820806e-05, -8.10701684713362e-05, -0.00033493380178592995, -0.0010524826470864473, -0.006873498312793977, 86.21094819007017], [-0.0, -0.0, 0.0, 4.417965432445966e-05, -5.2119615373119656e-05, -6.713113463027353e-05, -0.000125976783713162, -0.00028715555497034484, 0.0011813961724307727, 0.0027421272672367423, -0.014219310515751532, -8.911319040186791], [-0.0, -0.0, 0.0, 7.623159290685699e-06, -8.626896795098724e-06, 9.384812833327579e-07, 5.256884608381031e-06, 6.86928957655661e-05, -5.4591835312956235e-05, -0.00019129593971826942, 0.0008684630534411779, 1.8629283294891321], [0.0, -0.0, 0.0, 2.6076840316303948e-06, -8.333328208093357e-07, -1.3131312449978586e-05, 2.9213267822686432e-05, 1.2478286590339442e-05, -9.350106318755076e-05, -0.00020109272531767272, 0.0004994768277019003, 4.996088467541388], [0.0, 0.0, -0.0, 4.432128419193622e-05, -2.8959799095242208e-05, -0.00040866776432649916, 0.00026719220233876046, -0.00030266179442495916, -0.0003496924208497971, -0.00038018954787328717, 0.002805597676107061, 6.959359640425504], [-0.0, -0.0, 0.0, -9.5731291095898e-05, 0.00013030603758467364, -0.00011915611275637833, 5.911870156389439e-05, -0.0005443018572499071, 0.00010935591908093324, 0.0009285232937299972, -0.004249752473662873, -5.932742439079002], [-0.0, 0.0, 0.0, -3.3343882550299405e-08, 4.319046845358221e-06, -1.7521044577572484e-06, -4.364712524916709e-06, -2.203451423207619e-05, 5.283784358541514e-05, 0.00014821064780011397, -0.0006963100561366872, -0.849376934536134], [0.0, -0.0, 0.0, 2.6035092571615264e-05, 0.00011893921657889218, -0.00024338870187356112, -0.00034990952469267687, 0.0004781902227575498, 0.0001534018289690506, -0.000635638475246117, 0.0009094996199715387, 12.686151492345004], [-0.0, 0.0, 0.0, -8.407135749464953e-05, -0.00016152642296397696, -0.00018814384807878988, -0.0001605259246984507, 0.00026789964092113934, 6.364634699975176e-05, -0.00019292678348613613, 0.0004273806293981398, 4.369168550556098], [-0.0, 0.0, 0.0, 5.137511235126176e-07, -5.557752161298992e-06, 9.81083337882816e-07, -6.031644999246087e-07, -0.0002294230389390148, 0.001910542860288694, -0.004931448490709073, -0.004494988297952552, -17.6200598998953], [0.0, 0.0, -0.0, -2.3375421688534396e-06, 8.923305069505106e-06, -2.692441874414623e-05, 8.446334646122106e-05, 0.000463640376584794, -0.0023664870948604463, -0.0014965357694330563, -0.012194372378163622, -27.506769682447917], [-0.0, -0.0, 0.0, 1.7224223427967106e-05, -3.138592696407419e-05, 2.5927611367546165e-05, -0.00027439288938697415, -0.0009117215623440735, -0.001883219601368025, -0.0011291205777640557, 0.002317026185013389, -5.01492118338465]]]]
```

### verify53.py

SHA-256 (original bytes) a3f9c1dd96c04e792daaa3539feef8d99c4ab1d28cf044c674139f0106cc4ed0

```python
"""Standalone interval verifier for (a). Python >=3.10, stdlib only."""
from fractions import Fraction as Q
from math import isqrt
from itertools import product
from pathlib import Path
import json
if not __debug__: raise RuntimeError('Do not disable assertions')
S=10**38
class R:
 __slots__=('a','b')
 def __init__(self,a,b=None):self.a=a;self.b=a if b is None else b;assert self.a<=self.b
 def __add__(x,y):
  y=r(y);return R(x.a+y.a,x.b+y.b)
 __radd__=__add__
 def __neg__(x):return R(-x.b,-x.a)
 def __sub__(x,y):return x+(-r(y))
 def __rsub__(x,y):return -x+y
 def __mul__(x,y):
  if isinstance(y,int):return R(x.a*y,x.b*y) if y>=0 else R(x.b*y,x.a*y)
  y=r(y);v=(x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b);return R(min(v)//S,-((-max(v))//S))
 __rmul__=__mul__
 def __truediv__(x,y):
  y=r(y);assert y.a*y.b>0;return x*R(S*S//y.b,-((-S*S)//y.a))
 def __rtruediv__(x,y):return r(y)/x
 def sqrt(x):return R(isqrt(x.a*S),isqrt(x.b*S)+1)
 def mag(x):return max(abs(x.a),abs(x.b))
 def __repr__(x):return f'[{x.a/S:.12g},{x.b/S:.12g}]'
def r(x):
 if isinstance(x,R):return x
 if isinstance(x,int):return R(x*S)
 assert isinstance(x,(str,Q));v=Q(x)*S;return R(v.numerator//v.denominator,-((-v.numerator)//v.denominator))
def matinv(A):
 n=len(A);M=[row[:]+[r(int(i==j)) for j in range(n)] for i,row in enumerate(A)]
 for i in range(n):
  k=max(range(i,n),key=lambda j:M[j][i].mag());M[i],M[k]=M[k],M[i];p=M[i][i];M[i]=[v/p for v in M[i]]
  for j in range(n):
   if i!=j:M[j]=[v-M[j][i]*w for v,w in zip(M[j],M[i])]
 return [row[n:] for row in M]
e,h,c,d,beta=map(r,['1.12903','7.41935','13579.6','3.22581','97.242365031']);assert (r('30.1451')*d-beta).mag()==0
C=c/e;B=beta/h;L=1+C+B;K=d*(1+C)+C+B*d
scale=list(map(r,['.2','.0001',1,'.001']));M=r('.435');cap=r('.0015')
def D(s):return (1+s)*(1+C*s)
def par(s):return s*(K*s-B+d)/D(s)
def U(s):return (1-d*s)/D(s)
def jac(s):
 u=U(s);i=u*s;v=par(s)+B*i;a,b,f,g=scale
 return [[-u,-u*b/a,-u*f/a,-u*g/a],[v*a/b,-d-C*i,-i*f/b,u*g/b],[r(0),c*b/f,-e,r(0)],[r(0),beta*b/g,r(0),-h]]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mm(A,B):return [[dot(row,col) for col in zip(*B)] for row in A]
def eye(n):return [[r(int(i==j)) for j in range(n)] for i in range(n)]
def char(s):
 A=jac(s);V=eye(4);p=[]
 for k in range(1,5):
  V=mm(A,V);v=-sum(V[i][i] for i in range(4))/k;p.append(v)
  for i in range(4):V[i][i]+=v
 a,b,f,g=p;return a,b,f,g,a*b*f-f*f-a*a*g
lo=r('.00022978608102225194');hi=r('.00022978608102225196');assert char(lo)[-1].b<0<char(hi)[-1].a
s0=R(lo.a,hi.b);assert (par(s0)-r('.0001104')).a>0
# Exact complex eigenvector at iw selected with fourth scaled coordinate fixed.
def transform():
 a,b,f,g,_=char(s0);w=(f/a).sqrt();q=(a*a-4*(b-w*w)).sqrt();la=(-a-q)/2;lb=(-a+q)/2
 assert w.a>0 and la.b<lb.a and lb.b<0
 A=jac(s0);I=eye(4);t=r('.6331794330978981');H=[row[:3]+[-w*x for x in u[:3]] for row,u in zip(A[1:],I[1:])]+[[w*x for x in u[:3]]+row[:3] for row,u in zip(A[1:],I[1:])]
 # A Re = -w Im, A Im = w Re; solve for Re and minus Im, negate last three after.
 v=[dot(row,[-t*row1[3] for row1 in A[1:]]+[r(0),r(0),-w*t]) for row in matinv(H)]
 cols=[v[:3]+[t],[-x for x in v[3:]]+[r(0)]]
 for lam,t in [(la,r('.9361051511648961')),(lb,r('.4734671773963876'))]:
  H=[[x-lam*y for x,y in zip(row[:3],u[:3])] for row,u in zip(A[1:],I[1:])];cols.append([dot(row,[-t*(row1[3]-lam*unit[3]) for row1,unit in zip(A[1:],I[1:])]) for row in matinv(H)]+[t])
 T=list(map(list,zip(*cols)));return T,w,la,lb
T,w,la,lb=transform()
Z=(0,0,0,0);units=[tuple(int(i==j) for j in range(4)) for i in range(4)]
def add(a,b):return tuple(x+y for x,y in zip(a,b))
m2=units+[add(a,b) for j,a in enumerate(units) for b in units[j:]]
vm=sorted([t for t in product(range(5),repeat=4) if 2<=sum(t)<=4],key=lambda t:(sum(t),t),reverse=True)
def mul(p,q):
 out={}
 for a,x in p.items():
  for b,y in q.items():
   t=add(a,b);out[t]=out.get(t,0)+x*y
 return out
def lin(ps,coeff):
 assert len(ps)==len(coeff);out={}
 for p,x in zip(ps,coeff):
  for t,v in p.items():out[t]=out.get(t,0)+v*x
 return out
def diff(p,F):
 out={}
 for t,x in p.items():
  for j in range(4):
   if t[j]:
    m=list(t);m[j]-=1
    for l,v in F[j].items():
     k=add(m,l);out[k]=out.get(k,0)+x*t[j]*v
 return out
def vector(s,P,inv,critical=False):
 a,b,f,g=scale;x,y,z,v=P;q=lin(P,[-t for t in scale]);F=[mul(x,q),lin([mul(x,v),mul(y,z)],[a*g/b,-f]),{},{}];F=[lin(F,row) for row in inv];J=mm(mm(inv,jac(s)),[list(p.values()) for p in P]);
 if critical:J=[[r(0),w,r(0),r(0)],[-w,r(0),r(0),r(0)],[r(0),r(0),la,r(0)],[r(0),r(0),r(0),lb]]
 for p,row in zip(F,J):p.update(dict(zip(units,row)))
 return F,mul(x,q)
def fix(V,P,F):
 # Taylor terms of entropy coefficient times (U-U*-U*log(U/U*))/scale[0].
 H,p=V;x=P[0];k=scale[0]/U(s0);E2=lin([mul(x,x)],[H*k/2]);E3=lin([mul(mul(x,x),x)],[-H*k*k/3]);V2=lin([{t:v for t,v in p.items() if sum(t)==2},E2],[1,1]);xx,yy=add(units[0],units[0]),add(units[1],units[1]);mean=(V2[xx]+V2[yy])/2
 assert mean.a>0
 for t in V2:
  if t[0]+t[1]:
   V2[t]=mean if t in (xx,yy) else r(0);p[t]=V2[t]-E2[t]
 # Homological equation on the four pure centre cubics.
 terms=[(3-j,j,0,0) for j in range(4)];rhs=diff(V2,F);A=[[diff({t:r(1)},F).get(l,r(0)) for t in terms] for l in terms]
 for t,row in zip(terms,matinv(A)):p[t]=dot(row,[-rhs.get(l,r(0)) for l in terms])-E3[t]
 return H,p
def diss(V,F):return lin([diff(V[1],F[0]),F[1]],[-1,-V[0]])
def sos(m,G):
 assert len(G)==len(m) and all(len(row)==len(m) for row in G);out={}
 for i,t in enumerate(m):
  for j in range(i+1):
   k=add(t,m[j]);out[k]=out.get(k,0)+dot(G[i],G[j])*(1 if i==j else 2)
 return out
def verify(a,b,file,crit):
 data=json.loads(Path(__file__).with_name(file).read_text(),parse_float=r,parse_int=r);assert len(data)==6
 A=T if crit else eye(4);inv=matinv(A);P=[dict(zip(units,row)) for row in A];F0=vector(a,P,inv,crit);F2=vector(b,P,inv);Fm=vector((a+b)/2,P,inv)
 V=[]
 for row in data[:2]:
  assert len(row)==len(vm)+1 and row[0].a>0;V.append((row[0],dict(zip(vm,row[1:]))))
 if crit:V[0]=fix(V[0],P,F0[0])
 def bern(v):
  v0=diss(v,F0);v2=lin([diss(v,F2)],[D(b)/D(a)]);v1=lin([diss(v,Fm),v0,v2],[2*D((a+b)/2)/D(a),r('-.5'),r('-.5')]);return v0,v1,v2
 l0,l1,l2=bern(V[0]);r0,r1,r2=bern(V[1]);polys=[l0,lin([l1,r0],[r(2)/3,r(1)/3]),lin([l2,r1],[r(1)/3,r(2)/3]),r2]
 u=U(a);l=U(b);i=u*b;j=l*a;env=[u*5,(M-l)*5,i*10000,(cap-j)*10000,C*i,r('18.1')-C*j,B*i*1000,B*(cap-j)*1000];box=[{Z:r(1)}]
 for k,c0 in enumerate(env):box.append({Z:c0+r('1e-7'),**lin([P[k//2]],[(-1)**k])})
 bound=max(sum(x.mag() for x in row) for row in inv);assert max(v.mag() for v in env)<21*S and bound<10*S
 errs=[]
 for j,(p,G) in enumerate(zip(polys,data[2:])):
  special=crit and j==0;m=m2[2:] if special else m2;assert len(G)==9
  target={add(t,t):r(1) for t in m};rem=lin([p,target]+[mul(g,sos(m,H)) for g,H in zip(box,G)],[1,-1]+[-1]*9);err=0
  for t,v in rem.items():
   assert 2<=sum(t)<=5
   if special and ((sum(t)==2 and t[0]+t[1]) or (sum(t)==3 and not t[2]+t[3])):
    # Exact zeros by the analytic projection in fix(), not a numerical tolerance.
    assert v.a<=0<=v.b;continue
   err+=v.mag()*(210 if sum(t)==5 else 1)
  errs.append(err/S);assert err<S//2,(file,j,err/S)
  if special:assert err<S//10
 print(file,'relative residual bounds',errs,flush=True)
if __name__=='__main__':
 a=s0
 for j,t in enumerate(['0.00024','0.00028','0.0004','0.0008','0.002','0.005']):
  b=r(t);assert a.b<b.a;verify(a,b,t+'.json',j==0);a=b
 assert (par(a)-r('.019')).a>0 and (par(a)-r('.02')).b<0
 print('PASS: six SOS segments including critical endpoint')

```

### verify57.py

SHA-256 (original bytes) 44a60e746eebec4c57752b8085917ff9c3eadfa969cda8d2b2278a0b346b8c00

```python
"""Uniform persistence checks for the closed low-parameter interval. Standard library."""
from fractions import Fraction as F
from math import factorial
from roots53 import check,d,e,h,c,beta,B,C
if not __debug__:raise RuntimeError('assertions required')
check()
nmax=F('.000111');m=F('.0031');v=F('.041');Z=F('22.3')
# exp(-x) brackets via alternating Taylor inequalities (Lagrange remainder).
def em(x,k):
 assert x>=0
 y=F(1)
 for j in range(k,0,-1):y=1-y*x/j
 return y
step=F(1,1000);end=150
assert beta*em((h-e)*end*step,14)<m*c
bound=nmax/m+step*sum(max(0,beta*em(h*j*step,14)-m*c*em(e*(j+1)*step,13)) for j in range(end))
assert bound<F('3.092')<d and nmax+B*m<v and d>2*e and C*v<Z*Z
print('upper kernel bound',float(bound),'I,V,E limits',m,v,Z)
# Relaxed bounds along sufficiently late tails: T<=1.01, I<=m,V<=v,E<=Z.
a=F('.01');k=F(4000);l=F(6)
assert k*d-1-C-l*beta>0 and l*h-1-k*a>0 and 1-a-l*h*nmax>F('.98')
loss=k*m+Z/e+l*v
assert loss<33
# exp(1)<11/4 from the geometric remainder after degree four
assert sum(F(1,factorial(i)) for i in range(5))+F(1,120)/(1-F(1,6))<F(11,4)
Umin=F('1e-17');assert a*F(4,11)**33>Umin
# Auxiliary variable P=U^8 W exp(-9E/e), W=I+V/8
small=F('1e-6');Tmax=F('1.01');Wmin=F('1e-151')
assert beta/8-d>=8*Tmax-h and 8-h-(64+9*C)*small>F('.47')
k2=F(4500);l2=F(7);j=F(9,8)
assert k2*d-1-j*C-l2*beta>0 and l2*h-1-k2*a>0 and 1-a-l2*h*nmax>F('.98')
loss2=k2*m+j*Z/e+l2*v
assert loss2<F('36.458') and 8*loss2<293 and a**8*small*F(4,11)**293>Tmax**8*Wmin
print('log barrier losses',float(loss),float(loss2),'lower exponents U=-17, W=-151')
# I' >= 8 Umin Wmin -(8 Umin+d+Z) I ; E,V by filtering.
Imin=F('1e-169');Emin=F('1e-165');Vmin=F('1e-168')
assert 8*Umin*Wmin>(8*Umin+d+Z)*Imin
assert C*Imin>Emin and B*Imin>Vmin
print('PASS: eventual lower exponents (U,I,E,V) = (-17,-169,-165,-168)')

```

### verify_new.py

SHA-256 (original bytes) 913b29d7b0236aa605ab373ed0bce7157a93706a075bda147c32dd38c8649961

```python
import check53
from verify53 import *
# check53 already refines the root in verify53 and resets its spectral basis.
P=[dict(zip(units,row)) for row in T];inv=matinv(T);F=vector(s0,P,inv,True)
J0=[[f[t] for t in units] for f in F[0]];Q2=[{t:v for t,v in f.items() if sum(t)==2} for f in F[0]]
tau_max=Q('2.10e-7');width=r(tau_max);endpoint=s0-width;ss=R(endpoint.a,s0.b)
Nmin=r('.000814158938')
# J(s0-t)=J0+t J1(t)
def slope(s):
 D1=1+C+C*(s+s0);u1=(d+U(s0)*D1)/D(s);i1=s*u1-U(s0);n1=(B-d-K*(s+s0)+par(s0)*D1)/D(s);v1=n1+B*i1;a,b,f,g=scale
 return mm(mm(inv,[[-u1,-u1*b/a,-u1*f/a,-u1*g/a],[v1*a/b,-C*i1,-i1*f/b,u1*g/b],[r(0)]*4,[r(0)]*4]),T),n1
J1,n1=slope(R(ss.a,s0.b))
assert max(x.mag() for row in J1 for x in row)<10100*S
assert n1.a>r('-3.30').a and n1.b<r('-3.16').b
# Scalar homological equations, all 4 variables. Even degree: remove radial term.
L0=[dict(zip(units,row)) for row in J0];L1=[dict(zip(units,row)) for row in J1]
r2={add(t,t):r(1) for t in units[:2]};r4=mul(r2,r2)
def hom(k,src):
 out={};q=r(0)
 for j in range(k+1):
  for l in range(k-j+1):
   m=k-j-l;ts=[(m-i,i,j,l) for i in range(m+1)];cols=[diff({t:r(1)},L0) for t in ts];res=(j+l==0 and k%2==0)
   if res:cols.append(lin([r2 if k==2 else r4 if k==4 else mul(r4,r2)],[-1]))
   A=[[p1.get(t,r(0)) for p1 in cols] for t in ts];b0=[-src.get(t,r(0)) for t in ts]
   if res:A.append([r(1)]+[r(0)]*len(ts));b0.append(r(0))
   sol=[dot(row,b0) for row in matinv(A)];out.update(dict(zip(ts,sol)))
   if res:q=sol[-1]
 return out,q
p3,_=hom(3,diff(r2,Q2));p4,m4=hom(4,diff(p3,Q2));p2,m2c=hom(2,diff(r2,L1))
f5=diff(p4,Q2);f3=lin([diff(p3,L1),diff(p2,Q2)],[1,1]);f4=diff(p4,L1);f2=diff(p2,L1)
def norm(poly):return sum(x.mag() for x in poly.values())
print('coeff',m2c,m4)
assert (par(s0)+R(0,width.b)*n1-r('.00010970')).a>0 and (par(s0)+R(0,width.b)*n1-r('.0008')).b<0
assert (h*par(endpoint)-Nmin).b<0 and (h*par(s0)-Nmin).a>0
print('left',h*par(endpoint),'slack',(Nmin-h*par(endpoint)).a/S)
p5,_=hom(5,f5);p31,_=hom(3,f3);f6=diff(p5,Q2);f41=lin([f4,diff(p31,Q2)],[1,1]);f51=diff(p5,L1);f32=diff(p31,L1)

```

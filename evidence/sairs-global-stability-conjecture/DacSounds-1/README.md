# SAIRS stability by infected composition and relative entropy

For the SAIRS equations in Ottaviano, Sensi and Sottile (2022),
Conjecture 15, we prove convergence and Lyapunov stability relative to
the population simplex with A+I>0 for every fixed rate vector in

    mu in [10,14], nu,gamma,alpha in [1,3],
    deltaA,deltaI in [1,2], betaA,betaI in [28,36].

The scalar claim is the exact volume 2048 in these coordinates. The
box is specified separately in the output. Common positive scaling of
all rates just changes time, so the theorem also covers the cone over
this box. No rescaled copies are counted. This is partial progress.

## Equilibrium

Write b=betaA, j=betaI, g=gamma, a=alpha, m=mu+g, d=m+nu,
k=mu+a+deltaA and l=mu+deltaI. Set

    S0=k/(b+a*j/l),  E=m-d*S0,
    A0=E/(k+g*(1+a/l)), I0=a*A0/l,
    R0eq=(deltaA*A0+deltaI*I0+nu*S0)/m.

Indeed I'=0 forces that ratio, A'=0 fixes S0 for positive infection,
and S'=0 after eliminating R gives A0. With R=1-S0-A0-I0 the
fourth equation then vanishes by conservation, giving R0eq as above.
The checker proves E>0 (equivalently the reproduction number
m/(d*S0)>1) and b>deltaI on every leaf. Thus this equilibrium is
positive and unique among infected states.

## Certificate

Let c=j*S0/l, T=A+c*I, p=c*I/T, h=l+a*c, and use subscript 0
for endemic values. Put

    f(p)=b+D*p, D=j/c-b, L(p)=1+(1/c-1)*p,
    f0=f(p0), L0=L(p0), C0=S0+g*L0/f0,
    s=S-S0, u=p-p0, w=1/10.

The simplex is invariant by inward pointing boundary fluxes and
conservation. Since k-a*c=b*S0 and c*l=j*S0, the exact equations are

    T'=s*T*f(p),                 p'= -h*u - p*s*f(p),
    s'=-(d+T*f(p))*s -(S0*f0+g*L0)*(T-T0) -(S0*D+g*L')*T*u.

Here p0=a*c/h. In particular T stays positive for positive initial T.
Use the positive definite function

    V=s^2/2+C0*(T-T0-T0*log(T/T0))+w*u^2/2.

The entropy term has derivative C0*(T-T0)*s*f(p). Cancelling the
terms in s*(T-T0) and using L0*D-L'*f0=(j-b)/c gives

    V'=-(d+T*f(p))*s^2-w*h*u^2 + B*s*u,
    B=g*(j-b)*T/(c*f0)-C0*D*T0-w*p*f(p).

## Rational bounds and convergence

run.py bisects parameters until every closed leaf passes, rejecting
unresolved leaves. Lowercase and uppercase endpoint pairs in check()
denote lower and upper bounds (local m,M there bound mu). All
arithmetic uses integers and fractions. The following bounds cover the
entire simplex with infection, so no transient estimate is required.

* D=[b*(deltaI-deltaA)+a*(j-b)]/k. The code variable D bounds its
  absolute value. The endpoints of f are b and l/S0. Use their
  interval hull, tightening the upper bound by betaA_upper+absD_bound.
* T/c <= max(1,1/c), L0 <= max(1,1/c), and
  T0 <= m*(1-S0)/(S0*f0) by E=(S0*f0+g*L0)*T0. Also T0=A0+c*I0. Use the leaf upper bound S on S0 in bounding C0.
* Thus cross in the code bounds |B| by the triangle inequality for
  0<=p<=1. The returned margin bounds 4*d*w*h-cross^2 from below.
  Its strict positivity gives a positive definite quadratic lower
  bound on -V' in (s,u), by the two by two determinant criterion.

Each trajectory stays in a compact sublevel set separated from T=0
by the logarithmic divergence. In s=u=0, remaining there requires
s'=-(S0*f0+g*L0)*(T-T0)=0, hence T=T0. The coordinates recover
A=T*(1-p), I=T*p/c and R by conservation. LaSalle's invariance
principle therefore gives convergence, and positive definiteness of V
gives stability. The infection-free face is excluded.

Run with Python 3.12, no dependencies. The first JSON line reports
enclosures and the certificate. The last reports the volume interval.
The calculation uses no floating point or numerical integration.

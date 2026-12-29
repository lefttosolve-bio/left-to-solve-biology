# Global attractivity up to the strict local threshold for the specified scalar delay equation

Consider only the dimensionless mathematical equation

    x'(t) = -x(t) + 2/(1+x(t-tau)^20)

with arbitrary continuous nonnegative history. We prove x(t) → 1
for every 0 < tau < tau0 = arccos(-1/10)/sqrt(99). We make no claim
at tau=tau0, about a larger family, or about biological systems.
The zero-delay scalar ODE also converges by the strict sign of its velocity
on either side of 1. The machine-readable rational aspect is global attractivity for
tau <= 0.16793817546235016; the symbolic strict endpoint follows below.
This is a computer-assisted mathematical proof, not a Lean file.

## 1. Dynamics reduce to excluding periodic orbits

We use the Poincaré–Bendixson theorem for monotone cyclic feedback with delay
(Mallet-Paret–Sell, [JDE 125 (1996), 441–489](https://doi.org/10.1006/jdeq.1996.0037));
only its scalar case that an omega-limit set without equilibria is a periodic
orbit is needed. See also the application to this scalar equation class in
[Liz–Röst (2010), §2.2 and Example 2](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf).
Here the delayed argument is strictly decreasing on positive values and the
undelayed term is -x. Positivity and the upper bound 2 on the forcing give
global existence, eventual x<=3, and an eventual positive lower bound
from the forcing 2/(1+3^20) once the delayed values are <=3.
The late orbit is bounded with bounded derivative, hence its segment orbit
is precompact and has a nonempty compact omega-limit set. Its segments are
uniformly bounded away from zero, so the zero derivative of the feedback
at zero is irrelevant; one can smoothly extend the restriction of the
feedback to that compact range to all real arguments with strictly negative
derivative. A negative derivative on the range is the strict monotonicity
hypothesis, and the constant delay is retained.

The only possible equilibrium in the range is 1. The linearized
characteristic equation is s+1=-10 exp(-s*tau). If Re(s)>=0, the modulus
implies |Im(s)|<=sqrt(99); there is no nonnegative real root. By conjugation
take b=Im(s)>0, a=Re(s)>=0. Arguments imply
b*tau >= pi-arctan(b/(1+a)) >= pi-arctan(sqrt(99)), so tau>=tau0.
Thus on the strict interval, the linearized stability principle for retarded
equations gives a locally attracting equilibrium. The roots have a strict
negative spectral bound: in any strip Re(s)>=-epsilon the modulus bounds
|s|, and the analytic characteristic equation has isolated zeros.
If the omega-limit set contains the equilibrium segment, the orbit enters
the local basin and converges. In particular no nonconverging orbit can
have an omega-limit set with an equilibrium and connecting trajectories.
If it lacks the equilibrium, Poincaré–Bendixson produces a nonconstant
periodic solution. We exclude the latter next.

## 2. Periodic amplitudes are at most 0.048

Put y=x-1, g(y)=2/(1+(1+y)^20)-1. On any nonconstant periodic solution,
y'=-y+g(y(t-tau)); extrema and decreasing feedback give -1<=m<0<M<=1.
For example if y>=0 then the derivative condition at its positive maximum
contradicts g<=0; the other sign is analogous. Let A=-m and shift the last
zero before a positive maximum to time 0. The positive maximum requires
a negative delayed value, so this maximum occurs at some 0<u<=tau.
For s>=0, integrating (exp(t)y(t))'<=exp(t)g(-A) from -s to zero gives

    y(-s) >= -min(A,g(-A)(exp(s)-1)).

Hence for 0<=v<=u,

    y'(v)+y(v) <= g(-min(A,g(-A)(exp(tau-v)-1))).

The same argument bounds the negative amplitude after y maps to -y,
using the reflected feedback -g(-y) instead of assuming oddness.

The checker substitutes rational T=0.167938176>tau0 for tau on the
right. This enlarges the nonnegative forcing, which decreases on [0,T].
It evaluates a left-endpoint upper bound on each of 4096 cells and
solves the constant-forcing equation there with outward-rounded
exponentials. The upper solution is monotone on each cell because it
moves toward its constant forcing, so checking endpoints bounds all
intermediate values. The two extrema constraints, iterated from A=M=1,
give |y|<=0.048. Exponential enclosures are rational Taylor bounds with
geometric remainder. All nonlinear checks use the entire closed interval.

## 3. Exact multiplier is nonnegative

Define R(y)=g(y)+10y, w0=sqrt(99), B=10+E, E=exp(i*w*tau)(1+i*w),
and j=3/(1+100*tau0). We claim

    Q = |B|^2 + j*w*Im(B) - 3*Re(B)
      = 71+w^2 + 17*Re(E) + j*w*Im(E) >= 0.

It is even in w. For w>=10.25, positivity is phase-independent: square
the positive leading term 71+w^2 against sqrt((1+w^2)(289+j^2*w^2)).
The resulting polynomial in v=w^2 and its increasing derivative
are positive starting at v=10.25^2, as checked exactly.

For 0<=w<=10.25 its phase-dependent term is a positive amplitude
times cos(theta), theta=arctan(w)+w*tau-arctan(j*w/17).
The angle is nonnegative, and at tau0 it increases in w since its
derivative exceeds tau0-j/17>0.
At w=10.25,tau=tau0, the program verifies 17*Im(E)-j*w*Re(E)>0.
This is the positive sine sign for theta; the angle is below 2*pi
because w*tau0<2 and arctan(w)<pi/2. Hence theta<pi at the cutoff
and Q is worst at tau0 throughout the low-frequency interval.

At tau0,w0, exactly E=-10; also E'=-w0/10-i(1/10+10*tau0) with
derivative in w, so Q=Q'=0 at w0. Rational interval arithmetic includes
all frequencies in [0,9.5] at tau0 and proves Q>0; on [9.5,10.25]
it proves Q''>0, completing the check around the exact double zero.
It brackets w0 by an integer square root and brackets tau0 using
monotonicity of cosine around the checked crossing at -1/10.
Trig evaluations use Taylor remainders and the unit Lipschitz bound
over the interval about its center.

## 4. Flat-top projection and the periodic energy contradiction

Use normalized integration over the period and Fourier convention
exp(i*w*t). The equation, shifted forward by tau, gives
B*hat(y)=hat(R(y)). The checker verifies, on |y|<=0.048,

    |R(y)| <= 19*y^2,          y*R(y) >= 5*y^3 + 280*y^4.

It cancels the displayed powers of y algebraically and applies interval
Horner arithmetic to the remaining polynomials; the denominator is
1+(1+y)^20>0. There is no singular division at zero.

Let a=0.1, r=3.3, T_b(z)=max(1-|z|/b,0), and use a flat-top
multiplier with two disjoint bands, one around each of ±w0. In either
band its value at signed distance z from its center is
(r*T_r(z)-a*T_a(z))/(r-a). Call this operator P and put p=Py, q=y-p.
The support radii satisfy 3*r<w0; three frequencies in the two bands
cannot sum to zero, since the sum of their three band centers has
magnitude at least w0. Thus the integral of p^3 vanishes.

A triangle on the line is the Fourier transform of a nonnegative
sinc-squared integrable kernel of mass one. Modulating shifts its
center without changing the L1 norm, and periodizing the modulated
kernel only decreases that norm by the triangle inequality
(convolution with ordinary dt, or multiply the kernel by the period
for normalized integration). The periodic multipliers sample the
continuous multiplier; w0 need not lie on a discrete Fourier grid.
Hence ||P||_infinity <= 2(r+a)/(r-a)<9/4, while ||P||_2<=1.
Interpolation gives ||p||_4 <= (3/2)||y||_4.

For all delays, |B| >= |sqrt(1+w^2)-10|. On the positive band the
derivative of sqrt(1+w^2) is at least .98, since the band starts above 6.
Thus the radius difference is at least .98*|w-w0|, and outside that
band the same monotonicity bounds it below by .98*r for w>=0.
Reflection handles w<=0. In the taper the complement multiplier is
at most |w-w0|/(r-a), and the flat part has complement zero.
This proves |1-P(w)| <= .32*|B| globally, including exact zero.
Parseval thus gives ||q||_2<=.32*||R(y)||_2. Therefore,

    |int y^3| = |int q(y^2+yp+p^2)|
               <= (1+3/2+9/4)*(.32)*(19)*int y^4.

It follows that int y*R(y) >= kappa*int y^4, where
kappa=280-5*(1+3/2+9/4)*(.32)*(19)=678/5.

Finally multiply Q>=0 by each squared Fourier coefficient of y
and sum. The first term gives ||R(y)||_2^2. The mixed term equals
j*int R(y)*y'=0 by the integral of a primitive's derivative over a
period. The sign is Re(B*conj(i*w))=w*Im(B). The last term gives
-3*int y*R(y). Thus

    0 <= ||R(y)||_2^2 - 3*int y*R(y)
       <= (19^2 - 3*kappa)*int y^4
        = -(229/5)*int y^4.

Therefore y=0, contradicting the nonconstant periodic orbit.
All Fourier terms converge by regularity of the periodic solutions,
with C1 sufficient for the cross term. Section 1 now yields the
claimed convergence for every strict delay.

## Replay

Run python3 run.py; standard library only, no external inputs.
It regenerates all numerical inequalities with rational arithmetic.
The full proof uses the analytic reductions above; numeric claim.json
is strictly below tau0. No statement at equality is used or claimed.

AI assistance: OpenAI Codex. No public submission by this lane.

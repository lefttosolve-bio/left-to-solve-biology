# A validated local minimum of the firing current

Review draft. Run with plain Python 3, assertions enabled, from this folder using
`python3 -I run.py`. No inputs, network, compiled extensions or external data.
Only the final line gives the claimed interval. Decimal interval diagnostics
round endpoints outward. The progress and norm displays are approximate.

## Equations and coordinates

Voltage u is depolarization relative to rest. Time is in ms, current density J
in microamperes per square centimetre. Use capacitance 1, conductances 120,
36, 3/10 and reversal potentials 115, -12, 10613/1000, respectively for
sodium, potassium and leak. The voltage component of f is

    J + 120 m³ h (115-u) - 36 n⁴ (12+u) + (3/10)(10613/1000-u).

Each gate has derivative a(1-x)-bx. With R(z)=z/(exp(z)-1) extended by
R(0)=1 the pairs (a,b) in m,h,n order are

    R((25-u)/10),       4 exp(-u/18)
    7 exp(-u/20)/100,   1/(1+exp((30-u)/10))
    R((10-u)/10)/10,    exp(-u/80)/8.

The code evaluates the field, its Jacobian A and the upper triangles of its
symmetric Hessians H explicitly. The J column is the constant first unit
vector. All second derivatives involving J vanish.

## Reduction to a finite system

Let x=(50,y) with y=(m,h,n). Write X for the four-state flow at time T
and L for its derivative in (x,J), augmented with the identity output J.
Let d=(0,v,0) where v has three components. Use eight variables (y,J,T,v)
and eight equations

    F = X - x = 0
    G = (L d)[:4] + f(X,J) - (0,v) = 0.

Thus G is the directional derivative of F with y'=v, J'=0 and T'=1.
For Q = D L[d], the first five columns of the derivative of G in (x,J)
are Q[:4] + A L[:4] + e₁ e_Jᵀ. Its T column is A((L d)[:4]+f).
Its v columns are F_y. Delete the initial voltage column in forming the
square matrix. All terminal field quantities use the actual endpoint,
even off the periodicity locus.

For a cube of radius r around the supplied seed, the code bounds the
infinity norm q of I-RM, M ranging over the enclosed Jacobians and R a
fixed rounded inverse of their midpoint. It checks

    ||R (F,G)(center)||∞ + q r < r.

This proves a unique root there by contraction of the preconditioned
fixed-point map. Both R and all Jacobians are invertible by q<1.
For K=F_(y,J) it separately checks e=||I-BK||∞<1, B another fixed
preconditioner. Hence the implicit function theorem gives a smooth local
family (y(T),J(T)) containing all nearby solutions of F=0. At the root
(y',J')=(v,0). The second derivative is obtained from

    K (y'',J'') = - D_(y,J,T) G [v,0,1].

If k is B times this right side, the solution lies within
e ||k||∞/(1-e) of k. The checked strictly positive last component
establishes a nondegenerate minimum.

## Validated continuation through the minimum

There is also a uniform test for fixed T throughout [T₀-r,T₀+r]. Allow a
fourth slope b=J' with center zero and radius r, so d=(0,v,b) and the
last four equations become F_y v + F_J b + F_T = 0. In this version
the T column of their derivative has the extra term b e₁. The larger
direction enclosure includes the b=0 case throughout the fold test.
The derivative D in (y,J,v,b) has K on both diagonal blocks, zero
upper right and the first four columns of the lower block of M at
lower left. At the center of the eight unknowns, varying T shifts the
residual by the integrated T column. Thus for a fixed rounded inverse
R of the midpoint of D it suffices to check

    max_i ( |(R residual₀)_i| + r |(R M_T)_i| )
          + r ||I-RD||∞ < r.

This proves an interior root in the same cube for every T. Local
implicit functions agree by uniqueness and their slopes are (v,b) by
the equations and invertibility of K. The same second derivative
calculation with right side −D_(y,J,T) G [v,b,1] bounds J'' above
1/11 uniformly. The separate fold test even puts the critical period
within r/8 of T₀. Both endpoints therefore have currents exceeding
the critical value by at least (7r/8)²/22. This is a small explicit
neighborhood. The qualitative stability argument below is local.

## From shooting to stability

The upward initial section is transverse. The test through half a period
excludes a shorter period. Any earlier recurrence giving a proper divisor
would give an upward crossing at or before half a period, whereas a step
possibly touching 50 either has strictly negative voltage derivative or
belongs to the initial consecutive run of strictly increasing steps.
A nonconstant periodic solution has all its periods in integer multiples
of the least positive one (the periods form a proper closed subgroup).
Thus the local return near T represents one circuit.

Eliminating T by the voltage equation gives the section map P. Its state
derivative U is the gate block of L corrected by subtracting the terminal
gate velocities times the voltage row divided by the terminal voltage
velocity. The equation G=0 yields (U-I)v=0 and v cannot vanish since the
voltage velocity is positive. The two remaining eigenvalues have sum
s=tr(U)-1 and product p=(s²+1-tr(U²))/2. The check |s|+|p|<1 excludes
any root of z²-sz+p with |z|≥1, proving simplicity of the section unit
multiplier. The autonomous phase multiplier is separate.

K invertible implies [U-I, P_J] has full row rank by projection along the
flow, so any nonzero left unit eigenvector l satisfies l P_J ≠ 0. Normalize
l v=1, possible by simplicity. Differentiating P(y(T),J(T))=y(T) twice
and applying l gives l P_yy[v,v] = -l P_J J'' ≠ 0. Half this is the
quadratic coefficient in the section center coordinate. The simple real
unit eigenvalue has derivative l P_yy[v,v] along the branch since J'=0.
It crosses 1 while the other two remain inside the unit disk. Thus for
nearby J above the minimum one orbit attracts and one has an unstable
direction. There is no local cycle on this family below the minimum.
This is a local result and imposes no exclusion on distant cycles.

## Arithmetic and residual bounds

Let S=2^BITS. Each P object represents a polynomial with integer
coefficients divided by S plus an arbitrary pointwise error of modulus at
most r/S on the normalized time interval [0,1]. A constant P is a real
ball. The sum of absolute coefficients divided by S bounds the polynomial.
For multiplication the nominal coefficients are convolved exactly,
charging discarded high coefficients in absolute value to the error.
For polynomials a,b with errors u,v the additional error is bounded by
||a|| v + u (||b|| + v). Each retained coefficient floored after scaling
costs at most one integer unit. Integer division by positive constants
uses the same rule.

An approximate reciprocal b of a is certified by bounding (1-ab)/a,
using the absolute constant coefficient less all other magnitudes and
the error as denominator lower bound. For exp of a constant the degree
44 expansion at one sixty-fourth of the argument has error at most
2(1/4)^45 / 45! before squaring. For z=p+error, the polynomial b for
exp(p) is checked by b'-p'b, with initial error included. The growth
factor is at most 3 since ||p'||+error < 1. Perturbing p costs at most
3 exp(p(0)) times the argument error. For constant p this factor can be
reduced to 2 under the checked half-unit restriction. At small arguments
use R=1/I₀ where I_j(z)=∫₀¹ s^j exp(sz) ds. The degree 80 expansion has
coefficients 1/(i!(i+j+1)) and error at most 8·2^81/81! for |z|≤2.
Differentiating I_j gives I_(j+1). Away from zero direct division works.

For a uniform derivative bound take a real point with |u|≤150 and gate
moduli ≤2, and a complex polydisc of radius 1/2 in each state variable.
For each trap argument |Re z|≤18 and |Im z|≤0.05, so Re I₀ is at least
0.99 times the integral of exp(-18s), exceeding 1/20. The logistic
denominator has real part ≥1. The other rate exponentials have modulus
below exp(9)<10⁴. Substituting |u|≤151, gate moduli ≤2.5 and |J|≤10
bounds every field component by 10⁷. Cauchy's estimate gives each
third state derivative at most 6·2³·10⁷ < 10⁹. Identically absent
Hessian entries remain zero. This bounds the change of each stored
Hessian entry by 4·10⁹ times a state tube radius. The Jacobian change
then follows by summing the enclosed absolute Hessian entries times
the radius. In detail, each entry satisfies
|ΔAᵢⱼ| ≤ r Σₖ sup |Hᵢⱼₖ|. The argument to mixed in pert consists of
zero-centered balls of radius r. A constant positive point would permit
unjustified cancellation of opposite signs. A second test checks every
entry against the absolute sum directly, counting off-diagonal entries
in both appropriate columns. The code scales these derivatives by the physical step dt.

## Validating the integrations

On one normalized step let p be the approximate state path, a polynomial
of degree N. The routine path only predicts coefficients. No accuracy of
that algorithm, or of mesh selection, is assumed. Set A=dt f_x(p), and
let D be the nonnegative componentwise bound on its change in the tube.
Write E for a componentwise upper bound on exp(|A|+D), where absolute
values here denote uniform majorants. The routine bound_exp scales
the matrix until the infinity norm is at most 1/2, takes 18 Taylor terms
beyond identity and adds 2·2^(-19)/19! to every entry before squaring
back, rounding upward throughout. Iterating the integral inequality for
a perturbed linear ODE gives the componentwise error bound

    E (initial absolute error + uniform absolute defect).

Indeed the homogeneous evolution over any subinterval is majorized by
the nonnegative exponential series, and the integration length is ≤1.
Apply this first to x-p via the mean Jacobian on segments. Include dt
times the current uncertainty in the voltage defect. Strict inclusion
inside the proposed tube proves existence on the whole step by first
exit and continuation. Use two concentric tubes, one for the center
and one for the whole input cube. Each covers intermediate starting
points as well. This verification can be done after computing the
provisional bounds because all bounds are conditional only on staying
in the proposed tube.

The top four rows Y of the local transition solve Y'=A_actual Y+C
with initial [I,0] and only C[0,4]=dt nonzero. For the approximate
polynomial Y₀ use the same E times the sum of the absolute residual
against A and D|Y₀|. This encloses Y throughout the step, including
for the narrower center tube using its own D. If w is the incoming
five-vector tangent then Yw is its state part along this step. The
directional derivative Z of the local transition starts at zero and
solves

    Z' = A_actual Z + dt H_actual[Yw, Y].

The forcing is evaluated with the enclosed Y, w and Hessian. The same
linear defect test bounds Z. Only nominal polynomials are differentiated.
For consecutive maps the first variations multiply and the second
variations obey the product rule, implemented by compose. Grouping
products in balanced blocks limits interval wrapping without losing
any dependencies required for validity.

The center error at each mesh node is carried as an extra affine
column. Its new value is the local transition on an intermediate
segment times the old error plus the defect allowance from an exact
start at p(0). This follows from the mean value integral and the small
tube. The full-box deviation from the true center at any node is bounded
separately by the global transition times the component radii in y,J.
Finally advance_time encloses both signs of the small terminal time
shift by strict first-exit inequalities for X,L,Q together.

## Orientation and rest

Take l from the cross product of the first two columns of U-I and
divide by its pairing with v. Successful division checks this choice.
The code bounds β=l P_J and α=-β J''/2. It verifies β<0 and α>0.
Thus the shorter-period orbit attracts. The numerical values depend on
this choice of section and scaling.

For every current in [6.259321,6.261321] the gate steady states a/(a+b)
give opposite voltage residual signs at u=3.881 and u=3.885. Continuity
gives an equilibrium between them. Over that interval the Jacobian has
an arrowhead structure. Expand det(sI-A) as the diagonal product minus
the three products of paired off-diagonal entries times the remaining
two diagonal factors. For coefficients 1,a,b,g,d in descending powers
the Hurwitz determinants are a, h=ab-g, hg-a²d and d times the third.
All are positive. Hence an attracting rest state coexists with the
attracting cycle just above the fold. No global continuation to the
first Hopf point is claimed.

## Local reproduction

The supplied center is a numerical predictor. Its coordinates are
converted to integer units by truncation toward zero. The inclusion
uses radius floor(S/10^29)/S, the smaller and larger path tube radii
floor(S/10^36)/S and floor(S/10^23)/S respectively. The output rounds
the J projection outward to multiples of 10^(-28). The local
Python 3.12.16 test used 486 steps. The
contraction norm was below 0.000008. Rounded diagnostic values were
J'' ≈ 0.09532856, α ≈ 0.890946 and β ≈ −18.692114. Only integer
or rational comparisons enter the proof. This is a computer-assisted
argument subject to review, with no claim of formal kernel verification.

Model references: A. L. Hodgkin and A. F. Huxley (1952),
https://doi.org/10.1113/jphysiol.1952.sp004764 and the problem brief
https://lefttosolve.com/biology/p/hodgkin-huxley-fold-of-cycles/agent.txt .
The brief supplied approximate current and period. The integration,
enclosures and reductions here were developed independently.

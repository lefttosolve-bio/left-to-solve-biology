# Nine positive nondegenerate steady states for the 5-site phosphorylation network (2n-1 with n = 5)

**Claim.** For the sequential distributive 5-site network

    S_i + E <-> ES_i -> S_{i+1} + E,     S_{i+1} + F <-> FS_{i+1} -> S_i + F,     i = 0..4,

with the 30 positive rational mass-action rate constants and the positive rational totals (Etot, Ftot, Stot) listed
in `run.py`, the stoichiometric compatibility class contains 9 distinct nondegenerate positive steady states. This
equals the Wang-Sontag upper bound 2n-1, so N = 9 exactly for these parameters. Numerically the totals are about
Etot = 0.0109385, Ftot = 0.0485151, Stot = 0.0696621; the exact values are the fractions in `run.py`.

**Reduction used (all checked exactly by the program).** Write K_i = (koff_i + kcat_i)/kon_i,
L_i = (loff_i + lcat_i)/lon_i, lambda_i = (kcat_i/K_i)/(lcat_i/L_i), a_0 = 1, a_{i+1} = a_i lambda_i, and u = [E]/[F].
At a steady state the complexes are [ES_i] = [E][S_i]/K_i and [FS_{i+1}] = [F][S_{i+1}]/L_i, and flux balance at each
site gives [S_{i+1}] = lambda_i u [S_i], so [S_i] = s0 a_i u^i. Conversely every (u, s0, f) > 0 gives a steady state:
`run.py` asserts that the full mass-action right-hand side, built from the reaction list, is exactly zero at three
rational sample points of this parametrisation (the right-hand side is polynomial in (u, s0, f) of low degree in s0
and f and is identically zero by the algebra above; the samples guard against a coding error).
With phi0 = sum a_i u^i, A = sum a_i u^{i+1}/K_i, B = sum a_{i+1} u^{i+1}/L_i, r = Etot/Ftot, x = r - u, y = A - rB,
z = A - uB, the kinase and phosphatase totals are linear in s0 and 1/f and force s0 = x/y and f = Ftot y/z. The
substrate total then satisfies Stot - (total substrate) = P(u)/(y z) with

    P = Stot y z - x phi0 z - Ftot x (A + B) y.

`run.py` asserts these three total identities exactly at five rational values of u. Hence a root u > 0 of P with
x/y > 0 and y/z > 0 is a positive steady state in the class with the prescribed totals, and distinct roots give
distinct states because u = [E]/[F].

**Certification steps.** (1) P (after removing the factor u) is checked squarefree, and its positive roots are
counted and isolated by a Sturm sequence over Q: 10 positive roots. (2) Each isolating interval is bisected to width
below 1e-60. On it x, y, z are enclosed with rational interval arithmetic (outward rounding to denominator 1e90); if
all are bounded away from zero the signs of s0 and f are decided, and then all 18 concentrations are enclosed and
shown positive. One root has s0 < 0 and is rejected; nine pass. (3) Nondegeneracy: the 18 x 18 matrix whose rows
are the derivatives of the 15 ODE components of the species other than E, F, S_0 and the three conservation laws is
enclosed entrywise on the interval, and interval Gaussian elimination with pivots bounded away from zero shows every
matrix in the enclosure is nonsingular. Since the three omitted components are determined by the conservation laws,
this is the usual nondegeneracy condition on the compatibility class. All arithmetic is exact or outward-rounded
rational arithmetic; no floating point enters a decision (floats are used only to print approximate roots).

**Error analysis.** There is none beyond the above: root counts are exact (Sturm), sign decisions are made on
rational enclosures that exclude zero, and the program reports "undecided" or "not certified" instead of counting a
state if any enclosure fails. Runtime is about one second with the standard library only.

**How the parameters were found.** In the reduced form P is linear in (Stot, Ftot, a_1..a_n) once A, B, r are
fixed. Sampling A, B, r and n+2 = 7 prescribed roots at random and solving the 7 x 7 linear system gives, when the
solution is positive, a network with at least 7 steady states; about 1 in 100 such samples had two further admissible
roots. One of them was rounded to 6 significant digits, converted to rate constants (lcat = loff = 1, koff = kcat,
kon and lon fixed by K_i and L_i), and re-certified from scratch by this program. The same sampling gives 5 and 7 for
n = 3 and n = 4, matching Flockerzi-Holstein-Conradi.

**Related work the reviewer should know about.** The problem statement cites n <= 4 as the established cases. A
public repository, github.com/mmislan/palomar-p080-phosphorylation-attainment, claims a Lean proof that 2n-1 is
attained for every n. I have not checked it, and as far as I can see it does not list explicit n = 5 parameters. If
it holds, this submission is an independent explicit instance, not the first proof of attainment.

Credit: found by Claude (Anthropic) working for @chambersmason.

# Five limit cycles in a two-species trimolecular mass-action network: M(3) >= 5

**Claim.** There is a two-species reaction network in which every reactant and product complex has at most three
molecules, and positive rate constants for it, whose mass-action system has at least five limit cycles in the open
positive quadrant. This gives M(3) >= 5; the problem lists M(3) >= 3 and asks for 4. The rate constants form an open
set, so rational ones exist. The cycles are small-amplitude cycles around the equilibrium (1, 1). Weak reversibility
is not claimed.

**The field.** With u = x - 1, v = y - 1,

    dx/dt = a u + b v + P2(u,v) + P3(u,v),     dy/dt = c u - a v + Q2(u,v) + Q3(u,v),

with the rational coefficients `BASE` in `run.py`, except four cubic coefficients (`UNKNOWNS`: P21, P03, Q30, P12)
that range over a box of radius 1e-30 around a 45-digit rational `CENTER`. The equilibrium (1, 1) has trace zero and
determinant -a^2 - bc > 0, so it is a weak focus or a centre.

**What `run.py` proves (exact rational arithmetic, or rational intervals with outward rounding).**

1. *Focal values.* With V2 the quadratic form annihilated by the linear part (positive definite, checked), it solves
   dV/dt = sum_k eta_k V2^(k+1) degree by degree for V = V2 + V3 + ... + V12 (Lyapunov's method), carrying the four
   unknowns as polynomial variables. This gives eta_1, ..., eta_5 exactly as polynomials with rational coefficients.
   (Normalisation: the u^m coefficient of V_m is 0 in even degrees. A different normalisation changes eta_k only by
   multiples of eta_1..eta_{k-1} and positive factors, which does not affect anything below.)
2. *Exact zero.* Krawczyk's test for (eta_1, ..., eta_4) on the box succeeds: K(X) lies strictly inside X. Hence
   there is a unique point p* in the box with eta_1 = eta_2 = eta_3 = eta_4 = 0, and the 4x4 Jacobian of
   (eta_1, ..., eta_4) with respect to the four unknowns is nonsingular at p*. The preconditioner Y is any rational
   matrix; the test is rigorous whatever Y is.
3. *Order exactly 5.* An interval enclosure of eta_5 over the whole box is [-1.63437, -1.63437], so eta_5(p*) != 0.
   (A separate sympy computation of the focal values at the centre gives eta_1..eta_4 of order 1e-44 and
   eta_5 = -1.6343722.)
4. *The network.* On the whole box the coefficients in x, y satisfy: every monomial of dx/dt without x and of dy/dt
   without y has a positive coefficient, and for each cubic monomial the two coefficients sum to a negative number.
   `run.py` lists, for each of the 10 monomials x^i y^j (i + j <= 3), between two and three reactions with source
   i X + j Y and at most three molecules in the product, with rate constants affine in the monomial's coefficients.
   It checks exactly that these reactions reproduce the field, and that every rate constant is positive on the
   whole box. For example, 3X -> 2X and 3X -> 2X + Y carry the x^3 term, and X + Y -> 2X + Y, X + Y -> X + 2Y and
   X + Y -> 0 carry the xy term. There are 27 reactions in all.

**From a weak focus of order 5 to five limit cycles.** Add lambda (x - 1) to dx/dt. This changes the trace by
lambda and does not move the equilibrium. In the reaction list it only changes the rates of 0 -> X and X -> 2X,
which stay positive for small lambda; perturbing the four unknowns likewise keeps every rate constant
positive. In these five parameters (lambda and the four unknowns), the map to (L_0, L_1, ..., L_4) has rank 5 at
(0, p*): L_0 is a positive multiple of the trace and does not depend on the cubic coefficients, and the 4x4 block is
nonsingular by step 2. With L_1 = ... = L_4 = 0 and L_5 != 0 at (0, p*), the standard Bautin argument (see e.g.
C. Christopher, "Estimating limit cycle bifurcations from centers", 2005; R. Roussarie, "Bifurcations of planar
vector fields and Hilbert's sixteenth problem", 1998) gives parameters arbitrarily close to (0, p*) with five
hyperbolic limit cycles in any given neighbourhood of (1, 1). That neighbourhood can be taken inside the open
quadrant. At those parameters all rate constants are positive, and since the parameters can be taken rational, so
can the rate constants.

**Error analysis.** There is none to do beyond the above. Focal values are exact polynomials over Q. Every inequality
is decided on rational intervals with outward rounding to denominator 1e60. Floats are used only to choose the
Krawczyk preconditioner. Run time is about one second, standard library only.

**How it was found.** A least-squares search over trimolecular fields parametrised to satisfy the class conditions
(equilibrium at (1, 1), trace zero) found weak foci of order 4 within seconds and one of order 5 within minutes.
Rounding all but four cubic coefficients to 6 significant digits and running Newton's method on the exact polynomials
to 80 digits gave the centre. An exact order-4 point in a quadratic number field was also found, but this order-5
certificate supersedes it.

Credit: found by Claude (Anthropic) working for @chambersmason.

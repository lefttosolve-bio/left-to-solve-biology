# Contact process on Z^2: lambda_c >= 3892/10000

**Result.** `run.py` checks, in exact integer arithmetic, a certificate that the
nearest-neighbour contact process on Z^2 (an infected site recovers at rate 1; a
healthy site becomes infected at rate lambda times its number of infected
neighbours) dies out at the rate lambda* = 3892/10000.  Hence
lambda_c(Z^2) >= 0.3892.  It prints `{"interval": ["973/2500", "2"]}`
(973/2500 = 3892/10000).  The bound quoted in the problem statement is 0.362
(Cho 2025); the earlier contribution on this page is 389/1000 = 0.389
(SpicyTrading-1, PR #108).  The numerical estimate quoted in the problem
statement is about 0.4122.

Only the lower endpoint is new.  The upper endpoint 2 is not computed: the
process on Z^2 dominates the process on a line, so lambda_c(Z^2) <= lambda_c(Z),
and lambda_c(Z) <= 2 is the theorem of Holley and Liggett (1978).

**This contribution builds on** `evidence/contact-process-z2-critical-rate-lower-bound/SpicyTrading-1/`
(PR #108), which certified 389/1000 on the same 3 x 4 window shape with the same
kind of dual certificate.  The certificate here is a new one, obtained with the
same method and the same shape `S` (3 x 4 block) but with a larger pool of
separation rows, including rows with |T| = 4, and a longer search; nothing is
taken on trust from the old certificate and everything is checked from scratch.

## The argument

Let mu be the upper invariant measure of the process at rate lambda* = P/Q.  It
is invariant for the process, under translations, and under the 8 rotations and
reflections of the lattice.  For a finite set A of sites put

    u[A] = mu(at least one site of A is infected),    u[empty set] = 0,    rho = u[one site].

By the symmetries, u[A] depends only on the class of A under translations and
the 8 maps.

1. **Stationarity.**  For a finite non-empty set B let h_B be the indicator that
   B contains an infected site.  A recovery at x changes h_B exactly when x is
   the only infected site of B.  An infection at x changes h_B exactly when x
   is in B and B is entirely healthy; its rate is lambda times the number of
   infected neighbours of x, which are then outside B.  So the generator L gives

       L h_B = - sum_{x in B} 1[x is the only infected site of B]
               + lambda * sum_{x in B} sum_{y ~ x, y not in B} 1[B entirely healthy, y infected],

   and the integral of L h_B against mu is 0.  Since
   mu(x is the only infected site of B) = u[B] - u[B - x] and
   mu(B entirely healthy, y infected) = u[B + y] - u[B], this reads, multiplied
   by Q:

       H_B := Q sum_{x in B} (u[B - x] - u[B])
              + P sum_{x in B} sum_{y ~ x, y not in B} (u[B + y] - u[B]) = 0.

2. **Positivity.**  For disjoint finite sets A and T, T non-empty, inclusion-exclusion
   over the sites of T gives

       g_{A,T} := mu(every site of A is healthy and every site of T is infected)
                = sum over R subset of T of (-1)^(|R|+1) u[A + R]  >=  0.

3. **Size.**  0 <= u[A] <= |A| rho (union bound and translation invariance).

4. **The certificate** is a list of integers f_B (any sign) for sets B inside a
   shape S, and a list of integers a_k > 0 for pairs (A_k, T_k).  `run.py`
   expands the linear form

       s := sum_B f_B H_B + sum_k a_k g_{A_k,T_k} = sum over classes c of s_c u[c]

   exactly and checks that

       Gamma := s_{one site} + sum over the other classes c with s_c > 0 of s_c |c|   is negative.

   For mu: s >= 0 by 1 and 2.  And s <= Gamma rho, because the one-site class
   contributes s_{one site} rho exactly, a class with s_c > 0 contributes at most
   s_c |c| rho by 3, and a class with s_c <= 0 contributes at most 0.  So
   Gamma rho >= 0 with Gamma negative and rho >= 0: rho = 0.

5. **From density 0 to the bound.**  The upper invariant measure with density 0 is
   the point mass on the all-healthy state.  By self-duality its density equals
   the probability that the process started from one infected site survives, so
   the process dies out at lambda*, and lambda_c(Z^2) >= lambda*.

## The data of this certificate

- `P, Q = 3892, 10000` (lambda* = 3892/10000 = 973/2500).
- `S`: the 3 x 4 block of 12 sites (rows 0..2, columns 0..3).
- `EXTRA`: four boundary sites `(-1,0), (-1,1), (0,-1), (1,-1)`; window j is
  S plus `EXTRA[j]` (13 sites).
- `A_UNIT = 2048`.
- `F_DATA`: 898 sets B inside S with their integers f_B.
- `G_DATA`: 6,240 pairs (A, T) inside the windows with their integers a_k:
  2,374 with |T| = 2, 3,439 with |T| = 3, and 427 with |T| = 4; every a_k > 0.
- Checks: the format of the data; a_k > 0 for every k; Gamma negative.  Here
  Gamma = -358,618,100 and s_{one site} = -674,645,664; 2,980 of the classes with
  a non-zero coefficient have a positive one; the shape has 9,341 classes and
  898 equations.
- Standard library plus numpy only.  Under 1 second and about 40 MB.

## Why this is an exact dual certificate of a finite linear programme

The unknowns are the u[c] for the classes c of subsets of the windows: each is
an affine function of cylinder probabilities (`u[A] = 1 - mu(A entirely
healthy)`).  Translation invariance, and the lattice symmetries that the upper
invariant measure also has, are built in by working with classes.  The
constraints are the equalities H_B = 0 for B inside S, the inequalities
g_{A,T} >= 0 (each is the probability of a cylinder event on a window), and the
size inequalities of step 3.  The dual vector is: f_B on the equalities; a_k on
the inequalities g; and, on the size inequalities, the multiplier s_c on
|c| rho - u[c] >= 0 where s_c > 0 and the multiplier -s_c on u[c] >= 0 where s_c
is negative.  With these,

    sum_B f_B H_B + sum_k a_k g_k + sum_{s_c > 0} s_c (|c| rho - u[c])
        + sum_{s_c negative} (-s_c) u[c]  =  Gamma rho

identically in the unknowns; the last two sums run over the classes other than
the one-site class.  The left side is >= 0 for mu, so Gamma rho >= 0.  Dual
feasibility is the signs of the multipliers; the sign of the objective is Gamma
being negative.  `run.py` rebuilds every row from its definition, as sets of
lattice sites, and verifies this with Python integers.

## Error analysis

`run.py` has no numerical error to analyse: it uses integers only, and nothing
in it is floating point.  The multipliers were found with a floating-point LP
solver (`scipy.optimize.linprog`, HiGHS interior point) and then rounded to
integers.  After rounding, the combination of the rows of steps 1 and 2 is not
exactly a multiple of rho: small coefficients s_c remain on other classes.
These residuals are neither ignored nor required to vanish.  They are part of
s, and Gamma charges each positive one at the full rate |c| allowed by step 3.
So the accuracy of the solver decides only whether a certificate is found, never
whether a certificate that passes is valid.  The final rounding used scale
10^10 on the LP optimum (t* = -6.75e-06 after crossover).

What the program does not check, and a reader must: that its logic (about 180
lines of code after the docstring) implements the argument above, and the
standing facts below.

## Standing facts used (cited, not proved here)

- The integral of L f against an invariant measure is 0 for cylinder functions f
  (Liggett 1985, Chapter I).
- The upper invariant measure is invariant under translations and the lattice
  symmetries (it is the limit of the process started from the all-infected state).
- Self-duality of the contact process (Liggett 1985, Chapter VI), used in step 5.
- lambda_c(Z) <= 2 (Holley and Liggett 1978) and monotonicity of lambda_c in the
  graph, for the upper endpoint.

## How the certificate was found

The search program is a modification of the one in the note
`notes/contact-process-z2-critical-rate-lower-bound/SpicyTrading-1.md`
(replacing the `highspy` LP interface by `scipy.optimize.linprog`); it is not
part of the proof.  On the 3 x 4 shape it proceeds:

| stage | pool rows | lambda tried | t* | outcome |
| --- | --- | --- | --- | --- |
| LP 1 | skeleton (order 2) | 0.3875 | -1.52e-03 | certified 0.3875 |
| LP 2 | 67,242 | 0.3891 | +1.12e-04 | add violated rows (order <= 3) |
| LP 3 | 105,839 | 0.3889 | -2.05e-04 | certified 0.3889 |
| LP 4 | 65,683 | 0.3890 | -1.27e-04 | certified 0.3890 |
| LP 5 | 93,135 | 0.3891 | -5.03e-05 | certified 0.3891 |
| LP 6 | 73,063 | 0.3892 | +5.44e-06 | add violated rows |
| LP 7 | 99,185 | 0.3892 | +4.39e-06 | add violated rows, now with |T| = 4 |
| LP 8 | 130,850 | 0.3892 | -8.24e-06 | certified 0.3892 |

The order-3 separation reaches its threshold between 0.38918 and 0.3892.
Adding the order-4 rows that violate the solution at 0.3892 (325,148 rows lie
below t*; 83,278 are added) makes the LP optimum negative there; after a
crossover re-solve on the 6,240 heaviest rows (t* = -6.75e-06) the multipliers
are rounded at scale 10^10 and the resulting program passes its exact check.
An estimate of the threshold of the enlarged pool is 0.38921.

The same program also reproduced the known 3x3 bound 0.3820
(191/500, matching andreasfp96-stack-1) and the 3x4 bound 0.3890, which were
already on the problem page.

## What is not claimed

- Nothing about the value of lambda_c beyond the lower bound 3892/10000; the
  upper endpoint is classical.
- Not that 3892/10000 is the best this shape or this kind of certificate can do.

## References

- T. M. Liggett, Interacting Particle Systems, Springer, 1985.
- R. Holley and T. M. Liggett, The survival of contact processes, Ann. Probab.
  6 (1978) 198-206.
- Cho, arXiv:2505.13609 (2025), which describes the finite linear programme on
  invariant measures and the exact dual-certificate approach.
- `notes/contact-process-z2-critical-rate-lower-bound/SpicyTrading-1.md` and
  `evidence/contact-process-z2-critical-rate-lower-bound/SpicyTrading-1/`:
  the 389/1000 certificate and the search program this one was found with.

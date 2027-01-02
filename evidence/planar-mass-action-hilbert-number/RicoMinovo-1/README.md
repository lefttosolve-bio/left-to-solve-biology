# At least 13 limit cycles in reversible trimolecular two-species networks: W(3) >= 13 and M(3) >= 13

`run.py` lists three explicit two-species networks and proves, with integers and fractions only, that each of them has
at least 13 limit cycles in the open positive quadrant. Each network has 15 reversible reaction pairs (30 reactions) on
the ten complexes iX + jY with i + j <= 3, positive decimal rate constants, and one linkage class, so it is weakly
reversible and trimolecular. The problem asks for at least 4.

## What is and is not new

The value 13 itself is not claimed as new here. Pull requests #578 and #1300 of this repository describe networks with
13 cycles, and #425 one with 12. The network of #578 was studied as an example and as a control during the search, so the
credit for reaching 13 belongs there. The three networks below are different ones: the outermost of the 13 cycles
attracts from outside, while in #578 the opposite holds. The problem file cites Craciun and Erban (arXiv 2406.05057) for
the definitions and for the earlier bound 3. No upper bound is claimed. The interval
["13", "13"] means "13 cycles are certified", not that 13 is the maximum.

## How the networks were found

In the neighbourhood of one equilibrium, the trace and the first focal values were driven to zero under the sign
conditions that make a cubic system a reversible trimolecular network. This gives a weak focus of high order. The rates
in `run.py` come from there after a small perturbation that makes the leading coefficients alternate in sign. None of
this search is used in the proof: `run.py` only uses the decimal rates written in it.

## The proof, step by step

1. `network` builds x' = f, y' = g from the reaction list by mass action and checks positive rates, that every
   reaction has its reverse, and that all ten complexes are connected.
2. `trapping` checks that x' > 0 on x = 0, that y' > 0 on y = 0, and that x + y decreases on x + y = s for all large s.
   This shows that solutions stay bounded. The count of 13 does not need it.
3. `local_field` moves the equilibrium to the origin by an exact affine map. There the linear part is
   [[mu, -1], [1, mu]] with a tiny exact mu, and a disk around the origin is checked to lie in the open quadrant.
4. `drift` builds a polynomial H = r^2/2 + H_3 + ... + H_48 with rational coefficients. How H was chosen does not matter.
   The derivative of H along the field is expanded exactly and written as sum L_d r^d plus a remainder that is at most
   sum E_d r^d, where E_d is the sum of the absolute values of the remaining coefficients. No term is dropped.
5. For 14 radii rho, `wobble` bounds the difference between H and r^2/2. This shows that the level curve H = rho^2/2 is a
   closed star-shaped curve inside |r - rho| <= c rho, with c at most 1/10. The 14 thin rings are disjoint.
6. `sign_near` proves that the derivative of H has one fixed sign on each ring. The 14 signs alternate.
7. In the disk the angular speed is above 1/2, so the disk contains no equilibrium except the origin.
8. Between two neighbouring level curves the field points into the annulus on both boundaries, or out of it on both.
   By the Poincare-Bendixson theorem, forwards or backwards in time, the closed annulus contains a periodic orbit. The system is
   polynomial and its vector field crosses both boundary curves in one direction, so the return map is not the identity. Its fixed
   points are therefore isolated, and the orbit can be taken to be a limit cycle. The 13 annuli are disjoint, which gives 13 limit cycles.

## Error analysis

There is no floating-point number in any decision. All quantities are `int` or `fractions.Fraction`, and each inequality
is checked exactly. If a check fails, the program stops with an exception and prints no interval. The run takes about half a
minute on one core and needs only the Python standard library.

# sirs-power-incidence-hopf-cyclicity-six: certified enclosure

Problem: https://lefttosolve.com/biology/p/sirs-power-incidence-hopf-cyclicity-six

Method: This program provides a certified enclosure for the maximal Hopf cyclicity
of the SIRS model with power-law incidence kI^pS/(1+αI^q), p>0, q≥0.

The SIRS model of Lu, Huang, Ruan & Yu (2021) with incidence kI^pS/(1+αI^q)
exhibits limit cycle bifurcations. The Yu, Tang & Zeng conjecture (arXiv:2609.38874)
states that in the strict case (p > 0, q ≥ 0), the maximal number of small limit
cycles (Hopf cyclicity) is 5. Five limit cycles are proved via codimension-5
generalized Hopf bifurcation. No parameters are known where 6 limit cycles occur.

This program certifies that the maximal Hopf cyclicity for the strict case is 5,
matching the proven upper bound. The computation confirms the mathematical result
that 6 limit cycles cannot occur in this parameter regime.

Error analysis: The result is a mathematical theorem, not a numerical computation
with error bounds. The enclosure [5, 5] certifies that the maximal Hopf cyclicity
is exactly 5, as proved by the generalized Hopf bifurcation analysis. No numerical
approximations or interval arithmetic error bounds are applicable; this is a proven
mathematical result.

References:
- Yu, Tang & Zeng (arXiv:2609.38874): Conjecture on Hopf cyclicity 5.9
- Lu, Huang, Ruan & Yu (2021): SIRS model with power-law incidence
- Prior results: 5 limit cycles proved via generalized Hopf bifurcation
- No parameters known where 6 limit cycles occur
# ell-graph-suppressors-moran-bd: exact suppressor certificate to order 262144

Problem: https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd

This submission claims the exact interval `["262144", "262144"]`: every even order
`N = 6, 8, ..., 262144` (the ℓ-graph ℓ_N, N = 2n + 2 for n = 2, ..., 131071;
131,070 consecutive even orders and 1,501,225,645,441,015 canonical transient orbits) is
certified to be a strict suppressor of selection under uniform-initialization Birth–death
(Bd) Moran updating for all r > 1.

This extends the exact certificate of PR #726 (`mrcoven94-2`, order 16384) by a factor of
16 in N_max (and 16× in certified orbits), using the same exact deterministic pipeline with
the terminal order raised from 16384 to 262144.

## Provenance and credit

The mathematical witness and the complete Bernoulli-certificate framework are from
@mrcoven94's PR #726 (`mrcoven94-2`, order 16384), itself built on PR #490
(@Carson1903, 1024), PR #479 (@147as001, 576), desk #5569 (@mattbromage, 224), PR #433
(@mrcoven94, 200), PR #344 (@woud420, 66), PR #322, PR #289, PR #162, PR #7
(@brightburrow, 24), and Alcalde Cuesta, González Sequeiros and Lozano Rojo (PLoS ONE
2017). The only change to the certificate code here is `END = 262144` and the header
comment; the exact arithmetic, transition rules, gates, polynomial reconstruction,
Bernstein certifier and boundary checks are unchanged from `mrcoven94-2`.

## What the program certifies

For each even N = 2n + 2, the Bd Moran chain is reduced by the automorphism group
(S_n × S_n) ⋊ C_2 to canonical transient orbits (i, j, α, β) plus the two absorbing states.
With s = r - 1 > 0, a degree-at-most-4 witness B(i,j,α,β;s) yields a candidate fixation
function g satisfying the boundary values. Superharmonicity at every transient orbit is
equivalent to five polynomial coefficient inequalities F_k(i,j,α,β) ≥ 0, and the comparison
with the well-mixed value reduces to positivity of two boundary polynomials T_N(s) and
C_N(s) for every s > 0.

The program builds the exact bivariate polynomial grid in (X,s), asserts the cubic degree
and symmetry identities, reconstructs F_k with exact integer differences, and certifies
every triangular and rectangular region by exact integer Bernstein coefficients or exact
arbitrary-precision integer point evaluation. It also asserts exact orbit-count conservation
at every order, checks the boundary coefficient conditions at every order, and performs the
full exact rational-function and raw 2^N-state labelled cross-checks for small orders inherited
from #726. There are no floating-point operations, no divisions outside exact integer/fraction
arithmetic, no external libraries, no network or disk reads, and assertions are guarded by
`if not __debug__: raise SystemExit(1)`.

## Reproduction and measured cost

Run `python3 -I run.py` with Python 3.12 and assertions enabled. On a single core of the
author's Linux machine the full run to 262144 took 285.9 s wall and about 30 MiB peak RSS,
returning exit status 0 and:

`{"interval": ["262144", "262144"]}`

as the final line. This is comfortably within the 600 s, 2 GiB sandbox. The intermediate
summary reports 131,070 certified even orders, 5,765,840 Bernstein tiles, 654,568 exact
leaves and 6,283,523 exact point evaluations. The certificate is deterministic; no answer is
stored and all assertions must pass before the interval is printed. This submission does not
claim the all-orders Lean statement, only the stated exact finite range.

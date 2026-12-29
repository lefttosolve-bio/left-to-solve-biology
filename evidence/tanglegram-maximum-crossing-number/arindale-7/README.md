# Explicit 31-leaf tanglegram with exact crossing number 196

## Scope and claim

This submission certifies that the explicit 31-leaf rooted binary trees `L` and `R`
below, with leaves `0..30` and the identity matching, have minimum tanglegram
crossing number `crt(T) = 196` over all layouts. The certified interval is
`[196, 196]`, giving `gamma(31) >= 196` for this witness. It makes no claim that
196 is the exact value of `gamma(31)`.

The witness is new: starting from the 30-leaf witness in PR #1418 (which extends back to the 25-leaf witness of PR #256), graft leaf 30 as a matched cherry at leaf 28 of L and leaf 7 of R. There is no published
explicit baseline for `n = 31` among the open PRs at submission time.

## Witness

- `n = 31`, identity matching between leaves `0..30`.
- `L = ((((0,3),((1,2),4)),(((5,7),9),(6,8))),(((((10,29),27),(14,(28,30))),(((11,25),(12,26)),13)),((((15,18),17),(16,19)),(((20,22),24),(21,23)))))`
- `R = (((((0,26),15),((5,10),20)),(((1,11),21),((6,28),16))),((((2,29),22),(((7,30),12),17)),(((((3,27),18),13),(8,23)),(((4,14),24),((9,25),19)))))`

## Method and exactness

The program uses exact Python arbitrary-precision integer arithmetic only; there
are no floating-point operations, sampling, or randomness.

1. Both trees are parsed and validated as full rooted binary trees containing each
   leaf label exactly once.
2. For every unordered pair of leaves, the lowest common ancestor and left/right
   sign in `L` and in `R` are computed, forming the signed-agreement matrix over
   integer coefficients.
3. The maximum signed agreement over all binary child orientations is computed
   exactly by variable elimination on the factor graph. For each eliminated
   variable, all combinations of its remaining boundary variables are evaluated
   and the better of the two orientations is retained; the elimination width is
   tracked and checked. The crossing number is `(C(31,2) - best) / 2`.
4. The computation is run in both orientations `(L, R)` and `(R, L)` and also
   reproduces the published `n = 8` control value `crt = 9`. Both orientations
   return `196`.

All arithmetic is exact integer arithmetic over a complete finite calculation, so
the numerical error is identically zero.

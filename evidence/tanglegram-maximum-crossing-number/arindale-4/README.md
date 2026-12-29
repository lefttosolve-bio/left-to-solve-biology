# Explicit 27-leaf tanglegram with exact crossing number 145

## Scope and claim

This submission certifies that the explicit 27-leaf rooted binary trees `L` and `R`
below, with leaves `0..26` and the identity matching, have minimum tanglegram
crossing number `crt(T) = 145` over all layouts. The certified interval is
`[145, 145]`, giving `gamma(27) >= 145` for this witness. It makes no claim that
145 is the exact value of `gamma(27)`.

The witness is new: it is obtained by grafting a new matched leaf `26` as a cherry
with leaf 12 in the L tree and with leaf 0 in the R tree of
the 26-leaf witness in PR #1414, which extends the 25-leaf witness of PR #256. There is no published
explicit baseline for `n = 27` among the open PRs at submission time.

## Witness

- `n = 27`, identity matching between leaves `0..26`.
- `L = ((((0,3),((1,2),4)),(((5,7),9),(6,8))),(((10,14),(((11,25),(12,26)),13)),((((15,18),17),(16,19)),(((20,22),24),(21,23)))))`
- `R = (((((0,26),15),((5,10),20)),(((1,11),21),(6,16))),(((2,22),((7,12),17)),((((3,18),13),(8,23)),(((4,14),24),((9,25),19)))))`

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
   tracked and checked. The crossing number is `(C(27,2) - best) / 2`.
4. The computation is run in both orientations `(L, R)` and `(R, L)` and also
   reproduces the published `n = 8` control value `crt = 9`. Both orientations
   return `145`.

All arithmetic is exact integer arithmetic over a complete finite calculation, so
the numerical error is identically zero.

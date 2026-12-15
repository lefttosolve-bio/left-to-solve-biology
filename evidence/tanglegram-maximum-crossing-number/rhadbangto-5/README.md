# Certified crt of a size-23 tanglegram (gamma(23) >= 62)

This submission certifies the crossing number of one explicit size-23 tanglegram with
crossing number 62, giving `gamma(23) >= 62`.

## Construction

`run.py` performs a deterministic search: with seed `999`, it draws 3 random pairs of rooted
binary trees on leaves `0..22`, applies a random relabelling of the right tree's leaves (a random
perfect matching), computes `crt` exactly for each trial, and keeps the best trial. The winning
tanglegram is recomputed by the same code in the file.

## Computation of crt

`crt` is computed exactly by enumerating all `2^22` layouts of the left tree. For each internal
vertex `v` of the right tree with child-subtree leaf sizes `a_v`, `b_v`, the code counts `x_v`,
the number of pairs (one leaf from the left child subtree, one from the right child subtree) in
left-to-right order on the left side, and adds `min(x_v, a_v*b_v - x_v)`; the sum is minimised
over all left layouts.

## Error analysis

Every operation is exact integer arithmetic: no floating point, no rounding, no approximation.
The printed value `62` is the exact minimum, so `gamma(23) >= 62`. Runtime is about five minutes
on one core, within the ten-minute sandbox budget.

No published value for `n = 23` exists. Within this repository an earlier submission already
records a higher value: #135 reports an explicit size-23 tanglegram with crt 100. This
submission is a valid explicit lower bound, but it does not improve the best recorded bound for
`n = 23`, and it makes no claim of a maximum over all pairs.

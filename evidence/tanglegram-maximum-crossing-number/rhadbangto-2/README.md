# Certified crt of a size-17 tanglegram (gamma(17) >= 39)

This submission improves the certified baseline for `n = 17`: an explicit size-17 tanglegram with
crossing number 39.

## Construction

`run.py` performs a deterministic search: with seed `999`, it draws 60 random pairs of rooted
binary trees on leaves `0..16`, applies a random relabelling of the right tree's leaves (a random
perfect matching), computes `crt` exactly for each trial, and keeps the best trial. The winning
tanglegram (left tree, right tree with its matching) is recomputed by the same code in the file.

## Computation of crt

`crt` is computed exactly by enumerating all `2^15` layouts of the left tree. For each internal
vertex `v` of the right tree with child-subtree leaf sizes `a_v`, `b_v`, the code counts `x_v`,
the number of pairs (one leaf from the left child subtree, one from the right child subtree) in
left-to-right order on the left side, and adds `min(x_v, a_v*b_v - x_v)`; the sum is minimised
over all left layouts.

## Error analysis

All operations are exact integer arithmetic: no floating point, no rounding, no approximation.
The printed value `39` is the exact minimum, so `gamma(17) >= 39`. Runtime is about one minute,
within the sandbox budget.

This improves on the first certified baseline for `n = 17` (32).

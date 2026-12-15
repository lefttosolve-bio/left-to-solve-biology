# Certified crt of a size-17 tanglegram

The submission certifies `gamma(17) >= 32` by an explicit size-17 tanglegram.

## Construction

`run.py` draws two rooted binary trees on leaves `0..16` deterministically from the fixed seed
`12345` (the generator and the order of draws are in the file). The matching is the identity on
leaf labels, so matching edges are `i -- i` for `i = 0..16`.

## Computation of crt

`crt` is computed exactly by enumerating all `2^15` layouts of the left tree (the flip at the root
is irrelevant, and the minimum is unchanged by it). For each layout the leaves receive their
left-to-right positions. For each internal vertex `v` of the right tree with child-subtree leaf
sets of sizes `a_v` and `b_v`, the code counts `x_v`, the number of pairs (one leaf from the left
child subtree, one from the right child subtree) that appear in left-to-right order on the left
side, and adds `min(x_v, a_v*b_v - x_v)`. The sum over all internal vertices of the right tree is
minimised over the left layouts.

## Error analysis

Every operation is exact integer arithmetic: no floating point, no rounding, no approximation.
The value printed, `32`, is the exact minimum, so the tanglegram has crossing number exactly 32
and `gamma(17) >= 32`. Runtime is about one second, well within the sandbox budget.

No published value for `n = 17` exists. An earlier submission (#119) already records an explicit
size-17 tanglegram with crt 51; this submission is a valid explicit lower bound but does not
improve the best recorded bound for `n = 17`.

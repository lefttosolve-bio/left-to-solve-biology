# Explicit 19-leaf tanglegram with exact crossing number 62

## Scope and claim

This submission certifies that the explicit 19-leaf rooted binary trees `L` and `R`
below, with leaves `0..18` and the identity matching between the leaves of `L` and
`R`, have minimum tanglegram crossing number `crt(T) = 62` over all layouts. The
certified interval is `[62, 62]`, giving the certified lower bound
`gamma(19) >= 62` for this witness. It makes no claim that `62` is the exact value
of `gamma(19)`.

No published explicit baseline for `n = 19` was found; this is a new size-19
witness. The witness was found by randomized hill-climbing over leaf-label
permutations of a balanced binary tree shape; it is not copied from an existing
PR or evidence folder.

## Witness

- `n = 19`, identity matching:
- `L = ((((0,1),(2,3)),((4,5),(6,(7,8)))),(((9,10),(11,(12,13))),((14,15),(16,(17,18)))))`
- `R = ((((13,1),(5,16)),((18,7),(10,(15,3)))),(((8,12),(0,(14,6))),((17,2),(11,(4,9)))))`

## Method and exactness

All arithmetic in `run.py` is exact Python integer arithmetic; there is no
floating point, sampling, randomness, or external package.

1. Both trees are parsed and validated as full rooted binary trees with leaves
   `{0, ..., 18}`, and all `C(19,2) = 171` unordered leaf pairs are checked to
   appear at a unique pair of lowest common ancestors.
2. Method 1 uses the signed-agreement identity. For each pair of leaves, record
   `(i, s_L)` at its lowest common ancestor in `L` and `(j, s_R)` in `R`, with
   `s = +1` if the smaller leaf is in the left subtree and `-1` otherwise.
   The integer matrix `A[i][j] = sum s_L s_R` gives maximum signed agreement
   over all `2^(19-1)` sign patterns. Fixing the root sign to `+1` by symmetry,
   Gray-code enumeration visits all `2^(19-2) = 131,072` non-root flip patterns
   of `L`, computes `best = max sum_j |sum_i sign_i A[i][j]|`, and returns
   `(C(19,2) - best) / 2`. It is run in both orientations `(L, R)` and `(R, L)`.
3. Method 2 is independent: it enumerates all non-root layouts of `L`, and for
   each layout minimizes over the independent flips of every internal vertex of
   `R` by summing `min(x_v, a_v*b_v - x_v)`, where `x_v` counts pairs across the
   two children of `v` in left-to-right order on the `L` side and `a_v, b_v`
   are the child leaf counts. It is also run in both orientations.
4. All four computations return `62`. Both methods also reproduce the published
   `n = 8` control value `crt = 9` from Czabarka, Liu and Szekely.

Since every claimed bound is obtained by finite exhaustive enumeration with
exact integer arithmetic, the numerical error is identically zero.

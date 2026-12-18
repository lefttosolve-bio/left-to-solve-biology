# Certified tanglegram crossing number for n = 21: crt(T) = 83

## Scope and Claim

This certified computation verifies in pure integer arithmetic that the explicit 21-leaf rooted binary tanglegram below (with the identity matching between leaves `0..20` of `L` and `R`) has exact tanglegram crossing number:

- `crt(T) = 83`, giving the exact interval `["83", "83"]` for this witness.
- Consequently, `gamma(21) >= 83`. This submission does **not** claim that `gamma(21) = 83` is the exact maximum over all size-21 tanglegrams.

## Witness

- `n = 21`, identity leaf matching (`i` in `L` matched to `i` in `R`):
- `L = ((((6,2),(15,9)),(((18,(7,20)),(17,16)),((5,4),(13,0)))),(((3,14),(1,19)),((12,11),(8,10))))`
- `R = (((((2,19),7),(12,13)),((3,5),(16,(9,10)))),(((1,18),(6,(4,8))),(((14,20),15),(0,(11,17)))))`

Attribution: This witness is the explicit 21-leaf tanglegram reported in `left-to-solve-biology` PR #130 (`notes/tanglegram-maximum-crossing-number/t-choudhury-3.md`), built there by grafting leaf `20` onto PR #52's 20-leaf witness (`jaykobdetar`) and applying one rooted nearest-neighbour interchange. No prior certified `evidence/` submission for `n = 21` existed when this PR was prepared. A quick local search (single-leaf regrafts and randomized NNI/swap hill-climbing from this witness) did not find `crt >= 84`.

## Method and Exactness / Error Analysis

All arithmetic is exact Python arbitrary-precision integers (no floating point, no sampling, no external packages).

1. **Input validation**: Both tree strings are parsed with `ast.literal_eval`, verified to be full rooted binary trees with exactly `21` distinct integer leaves `{0, ..., 20}` and `20` internal vertices, and checked to cover all `C(21, 2) = 210` unordered leaf pairs.
2. **Signed-agreement identity**: For each pair `{x, y}` with `x < y`, record `(i, s_L)` for its lowest common ancestor `i` in `L` (`s_L = +1` if `x` is in the left subtree, `-1` otherwise) and `(j, s_R)` for its lowest common ancestor `j` in `R`. Form the integer matrix `A[i][j] = sum s_L * s_R`. Flipping internal vertex `i` of `L` multiplies row `i` by `-1`, and flipping internal vertex `j` of `R` independently maximizes the column agreement to `|sum_i sign_i * A[i][j]|`. Thus:
   `crt(L, R) = (C(n, 2) - max_{sign in {+1,-1}^{n-1}} sum_j |sum_i sign_i * A[i][j]|) / 2`.
   Global negation of all signs leaves every column absolute value unchanged, so the root sign is fixed to `+1`.
3. **Two independent exact checks in both orientations**:
   - `crt_full_gray` exhaustively enumerates all `2^(21-2) = 524,288` non-root flip patterns of `L` via Gray code for both `(L, R)` and `(R, L)`.
   - `crt_cherry_reduced` independently checks the same value by exploiting that every cherry row of `L` has a single nonzero entry of magnitude `1`, so optimizing its sign adds exactly `+1` to its column's absolute value (`max_{s in {+1,-1}} |b + s| = |b| + 1`), and exhaustively enumerates all remaining non-root, non-cherry flips.
   - Parity `(C(n, 2) - best) % 2 == 0` and exact agreement across all four runs (`(L, R)` and `(R, L)` under both methods) are asserted.
4. **Control check**: Both methods in both orientations also verify the published `n = 8` control (`crt = 9`) from Czabarka, Liu, and Szekely (2024, Fig. 3; arXiv:2307.04309).

Because all computations are exact integer operations over finite exhaustive enumerations, the numerical error is identically zero.

# Certified tanglegram crossing number for n = 26: crt(T) = 123

## Scope and Claim

This certified computation establishes in pure Python integer arithmetic that the explicit 26-leaf rooted binary tanglegram below (with the identity leaf matching between `0..25`) has exact tanglegram crossing number:

- `crt(T) = 123`, giving the exact interval `["123", "123"]` for this witness.
- Consequently, `gamma(26) >= 123`. This submission establishes a certified baseline lower bound for `n = 26`; it does **not** claim that `gamma(26) = 123` is the exact maximum over all size-26 tanglegrams.

No prior PR for `gamma(26)` existed on `lefttosolve-bio/left-to-solve-biology` when this submission was prepared.

## Witness

- `n = 26`, identity leaf matching (`i` in `L` matched to `i` in `R`):
- `L = (((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15)))),((((16,17),(18,19)),((20,21),(22,23))),(24,25)))`
- `R = (((((2,18),(14,3)),((10,24),(5,21))),(((17,1),(23,11)),((12,7),(9,22)))),((((4,20),(6,15)),((8,25),(16,0))),(19,13)))`

Both `L` and `R` are isomorphic rooted binary trees with `25` internal vertices and `13` cherries, constructed bottom-up by pairing adjacent nodes. The matching `R` was discovered from scratch by randomized 2-swap local search maximizing the exact crossing number.

## Method and Exactness / Error Analysis

All arithmetic is exact Python arbitrary-precision integers (no floating point, no sampling, no external packages).

1. **Input validation**: Both tree strings are parsed with `ast.literal_eval`, verified to be full rooted binary trees with exactly `26` distinct integer leaves `{0, ..., 25}` and `25` internal vertices, and checked to cover all `C(26, 2) = 325` unordered leaf pairs.
2. **Signed-agreement identity**: Following Czabarka, Liu, and Szekely (2024, arXiv:2307.04309), form the integer matrix `A[i][j] = sum s_L * s_R` over unordered leaf pairs `{x, y}` with LCA `i` in `L` and LCA `j` in `R`. Then:
   `crt(L, R) = (C(n, 2) - max_{s in {+1,-1}^{n-1}} sum_j |sum_i s_i * A[i][j]|) / 2`.
3. **Exact cherry reduction**:
   - Global negation fixes the root sign `s_root = +1`.
   - Every cherry row `i` of `L` covers exactly one leaf pair, so it has a single nonzero entry `A[i][j_i] in {+1, -1}` (asserted explicitly in `run.py`). For any fixed signs on all other rows, letting `b` be the partial sum in column `j_i`, we have `max_{s_i in {+1,-1}} |b + s_i * A[i][j_i]| = |b| + 1`. Thus each cherry row contributes exactly `+1` independently to the optimal column sum.
   - With `13` cherries in `L` (and `13` in `R`), only `25 - 1 - 13 = 11` non-root, non-cherry internal vertices remain. `crt_cherry_reduced` enumerates all `2^11 = 2,048` flip patterns via Gray code in both orientations `(L, R)` and `(R, L)`.
4. **Independent direct layout check**: For each orientation, `run.py` reconstructs an attaining optimal pair of sign vectors `(sl, sr)`, builds the explicit leaf orderings of `L` and `R`, and counts edge inversions directly (`direct_layout_crossings`), confirming `123` in both orientations.
5. **Controls**: Both `crt_full_gray` (unreduced `2^(n-2)` enumeration) and `crt_cherry_reduced` are cross-checked on the published `n = 8` control (`crt = 9`, Czabarka–Liu–Szekely 2024, Fig. 3) and on an `n = 10` test pair.

Because all computations are exact integer operations over finite exhaustive enumerations, the numerical error is identically zero.

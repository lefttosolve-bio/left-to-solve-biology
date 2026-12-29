# Certified exact minimum crossing number for a 44-leaf tanglegram: `crt(T) = 391`

This contribution exhibits an explicit size-44 rooted binary tanglegram `T = (L, R, M)`
and certifies its exact minimum crossing number **`crt(T) = 391`** (exact interval
`["391", "391"]`), establishing a certified lower-bound baseline **`gamma(44) >= 391`**.
The general upper bound from Czabarka–Liu–Székely (2024) is
`(1/2) * C(44, 2) - 44 / 4 = 473 - 11 = 462`.

No prior baseline for `n = 44` was present among the published power-of-two bounds
or the problem's existing results; per the problem statement ("for any other `n` the
first certified value recorded here is the baseline, and later submissions must exceed
it"), this establishes a certified baseline for `n = 44`. It is **not** a claim that
`gamma(44) = 391`.

## Construction

Both rooted binary trees `L` and `R` are identical 44-leaf bottom-up pair-first
balanced trees (22 cherries, 21 non-cherry internal nodes):

```text
((((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15)))),((((16,17),(18,19)),((20,21),(22,23))),(((24,25),(26,27)),((28,29),(30,31))))),((((32,33),(34,35)),((36,37),(38,39))),((40,41),(42,43))))
```

The matching maps leaf `i` of `L` to leaf `M[i]` of `R`:

```text
M = [38, 17, 18, 3, 0, 42, 14, 25, 32, 7, 41, 28, 37, 11, 13, 23, 39, 20, 5, 19, 8, 9,
     27, 34, 35, 4, 2, 30, 24, 40, 15, 21, 26, 43, 22, 6, 1, 29, 10, 36, 33, 16, 31, 12]
```

## Exact certification method and error analysis

For any layout assigning flip signs `x_u in {+1, -1}` to the 43 internal nodes of `L`
and `y_v in {+1, -1}` to the 43 internal nodes of `R`, each pair of leaves `{i, j}`
contributes `-1` to the sign-product iff the matching edges cross. Writing
`W_{u,v} = sum_{lca_L(i,j)=u, lca_R(M[i],M[j])=v} s_L(i,j) * s_R(M[i],M[j])`, we have:

```text
cr(x, y) = (C(44, 2) - x^T W y) / 2,
```

so maximizing over `y in {+1, -1}^43` yields

```text
crt(T) = (946 - max_{x in {+1, -1}^43} ||W^T x||_1) / 2.
```

Exact reduction and exhaustive check performed by `run.py`:

1. **Symmetry:** Simultaneous reflection of both trees (`x -> -x`, `y -> -y`) leaves
   all crossings unchanged, so we fix `x_root = +1` without loss of generality.
2. **Exact cherry elimination:** Each of the 22 cherry nodes `u` of `L` contains a
   single pair of leaves, so row `W[u]` has exactly one nonzero entry `w in {+1, -1}`
   at column `v = lca_R(M[a], M[b])` (checked explicitly by assertion in `run.py`).
   For any fixed assignment of the 21 non-cherry signs `x_nc`, choosing each cherry
   sign `x_u` so that `x_u * w` matches the sign of column `v`'s partial sum (with
   arbitrary choice on zero) strictly maximizes `|col[v]|` independently across all
   columns, adding exactly `+1` per cherry (`+22` in total) to `||W^T x||_1`.
3. **Exhaustive Gray-code enumeration:** `run.py` iterates over all
   `2^20 = 1,048,576` non-cherry sign vectors `x_nc` (with `x_root = +1`) using exact
   integer Gray-code updates, finding `max ||W^T x||_1 = 164` and thus
   `crt(T) = (946 - 164) / 2 = 391`.
4. **Independent direct witness check:** `run.py` reconstructs the attaining leaf
   orderings `ordL` and `ordR` and directly counts crossings over all 946 edge pairs,
   confirming `direct_cr = 391`.

All computations use exact arbitrary-precision Python integers and `fractions.Fraction`,
with standard-library modules only (`json`, `fractions`), zero floating-point arithmetic,
zero external dependencies, zero randomness, and zero network access. Runtime is ~1.2 s
on one CPU.

## Search method & references

The matching `M` was found by multi-threaded simulated annealing in C optimizing the
exact cherry-eliminated crossing number directly.

- E. Czabarka, K. Liu, and L. A. Székely, *The maximum tanglegram crossing number*,
  Electron. J. Combin. 31(1) (2024), P1.57 (arXiv:2307.04309).
- J. Anderson et al., *Maximum crossing number of tanglegrams*, arXiv:1709.08119 (2017).

# Explicit 34-Leaf Tanglegram with Exact Minimum Crossing Number `crt(T) = 243`

## Scope and Result

This submission exhibits an explicit 34-leaf rooted binary tanglegram $T = (L, R, \mathrm{id})$ (identity matching on leaves `0..33`) and certifies in pure exact integer arithmetic that its exact minimum tanglegram crossing number over all $2^{32} \times 2^{32}$ layouts is

$$\mathrm{crt}(T) = 243,$$

establishing $\gamma(34) \ge 243$. This strictly improves upon open PR `#1421` (`arindale-9`, $n = 34$, $\mathrm{crt} = 237$) by **`+6` crossings**. It makes no claim that `243` is the exact value of $\gamma(34)$.

## Provenance and Credits

`Builds-on: #1235, markdaviswork-code-1, #1421, arindale-9, #256, darbybailey-1`

- The underlying 32-leaf balanced Walsh tanglegram ($\mathrm{crt} = 220$) comes from PR `#1235` (`markdaviswork-code-1`), using the switch formulation of Czabarka, Liu & Székely (*Electron. J. Combin.* 31, 2024, arXiv:2307.04309).
- The exact factor-graph variable-elimination method is adapted from `darbybailey-1` (PR `#256`) and `arindale-9` (PR `#1421`).

## Witness ($n = 34$, Identity Matching)

Grafting leaves `32` and `33` onto the 32-leaf witness of PR `#1235` (`[3, 32]` and `[2, 33]` in $L$; `[20, 32]` and `[25, 33]` in $R$):

- `L = [[[[[0, 1], [[2, 33], [3, 32]]], [[4, 5], [6, 7]]], [[[8, 9], [10, 11]], [[12, 13], [14, 15]]]], [[[[16, 17], [18, 19]], [[20, 21], [22, 23]]], [[[24, 25], [26, 27]], [[28, 29], [30, 31]]]]]`
- `R = [[[[[0, 16], [8, 24]], [[4, 28], [12, [20, 32]]]], [[[2, 18], [14, 30]], [[6, 26], [10, 22]]]], [[[[1, 23], [9, 31]], [[7, [25, 33]], [15, 17]]], [[[3, 21], [13, 27]], [[5, 29], [11, 19]]]]]`

## Exact Verification (`run.py`)

Pure Python 3.12 standard library (`itertools`, `json`, `math`), zero floating-point operations, `< 1 s`, all checks via `require()` (active even under `python -O` / `-OO`):

1. Validates `L` and `R` as full rooted binary trees over `0..33` with `33` internal vertices each.
2. Computes exact $\mathrm{crt}(T) = (\binom{34}{2} - \max s^\top M t) / 2 = (561 - 75)/2 = 243$ via factor-graph variable elimination (elimination width `6`) in **both orientations** `(L, R)` and `(R, L)`.
3. Backtracks an explicit optimal binary flip assignment, validates the resulting leaf permutations `(order_L, order_R)` as true tree layouts, and directly counts their $O(n^2)$ edge inversions to confirm `243`.
4. Reproduces the published $n = 8$ control (`crt = 9`, Czabarka–Liu–Székely 2024 Fig. 3) in both orientations and the embedded $n = 32$ base (`crt = 220`, PR `#1235`).

Output:
```json
{"interval": ["243", "243"]}
```

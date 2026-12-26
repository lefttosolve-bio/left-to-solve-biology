# Tanglegram Maximum Crossing Number: Certified `n = 22` Witness (`crt(T) = 94`)

## Result
We construct an explicit size-`22` rooted binary tanglegram `T = (L, R, \pi)` and certify in exact integer arithmetic that its minimum crossing number is **`crt(T) = 94`**, establishing:
$$\gamma(22) \ge 94.$$
This strictly improves the previous best certified `n = 22` lower bound of `93` (PR `#135`, where `93 \le \gamma(22) \le 99` with the upper bound from PR `#307`).

## Construction
- **Left tree `L` (`n = 22`)**: `11` leaf cherries `(2k, 2k+1)` for `k = 0..10` attached under a `7 + 4` rooted binary top tree (`14 + 8` leaves).
- **Right tree `R` (`n = 22`)**: balanced rooted binary tree (`11 + 11` root split, recursive `ceil(m/2) + floor(m/2)`).
- **Matching `\pi`**: `pi[r]` maps leaf `r` of `R` to leaf `pi[r]` of `L`:
  `[14, 11, 7, 20, 12, 1, 8, 17, 3, 19, 4, 13, 6, 15, 9, 18, 2, 21, 10, 5, 16, 0]`.

## Exact Verification Method
1. **Cherry-LCA decoupling and concavity**: Because each cherry `(2k, 2k+1)` of `L` has only two leaves, its images `\pi^{-1}(2k), \pi^{-1}(2k+1)` in `R` are separated at a **unique** internal vertex `v^* = \mathrm{LCA}_R(\pi^{-1}(2k), \pi^{-1}(2k+1))` (verified explicitly by assertion for all `11` cherries). Consequently, the `2^{11}` cherry flips decouple completely across the `21` internal vertices of `R`. For a fixed outer cherry ordering (one of `2^9 = 512` non-root outer orientations of `L`), if `m_v` cherries have LCA `v` and `bx_v` pairs from distinct cherries cross in `(A_v, B_v)`, then flipping those `m_v` cherries can shift `x_v` anywhere in `[bx_v, bx_v + m_v]`. By concavity of `x \mapsto \min(x, \mathrm{tot}_v - x)`, the minimum over all `2^{m_v}` cherry flips at `v` is attained at one of the two endpoints `bx_v` or `bx_v + m_v`.
2. **Independent cross-checks**:
   - `run.py` verifies the cherry-LCA formula against full `2^{n-2}` brute-force enumeration on `30` random `n = 10` permutations.
   - `run.py` reconstructs an explicit layout `(order_L, order_R)` attaining the minimum and directly counts its `O(n^2)` edge inversions, confirming `94` crossings in pure Python 3.12 stdlib integer arithmetic (zero floats).

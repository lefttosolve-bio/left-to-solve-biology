# Certified Lower Bound for 20 Strategies: U_20 >= 2,868

## Result

We exhibit an explicit `20 x 20` symmetric integer payoff matrix `A` and **2,868** distinct supports of evolutionarily stable strategies (ESSs) of the symmetric partnership game `x^T A x` on the probability simplex `Delta_20`. This establishes:

$$2{,}868 \le U_{20} \le \binom{20}{10} = 184{,}756$$

for the secondary per-dimension target of [max-number-of-ess](https://lefttosolve.com/biology/p/max-number-of-ess), strictly beating the published Bomze-Schachinger-Ullrich (2016/2018) record of **2,560** by **+308** (+12.03%). No claim is made about the asymptotic growth rate `gamma`, nor is optimality claimed for `n = 20`.

## Construction and Credits

The `20 x 20` matrix `A` is constructed by cloning strategy `0` of the `19 x 19` symmetric integer game (`1,986` ESSs) from [`woud420-5`](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5) into a new strategy `19` with off-diagonal penalty `A[0][19] = A[19][0] = A[0][0] - 10^15`. Because strategy `0` participates in `882` of the `1,986` ESSs of the 19-strategy game, replacing `0` by `19` in each of those `882` supports yields `882` additional distinct ESS supports (for `1,986 + 882 = 2,868` in total), while the large penalty strictly forbids co-existence of `0` and `19` in any local maximum.

## Exact Verification

`run.py` uses Python standard library only (`json`, `sys`, `fractions`, `math`) with zero floating-point arithmetic:
1. Checks that `A` is `20 x 20`, symmetric, and purely integer, and that all `2,868` support bitmasks are distinct and non-empty subsets of `{0, ..., 19}`.
2. For every one of the `2,868` supports `I`, verifies all three sufficient ESS conditions in exact integer Bareiss arithmetic (cross-checked on every 100th support by independent `fractions.Fraction` Gaussian elimination):
   - The projected negative Hessian on `{u : sum u = 0}` has strictly positive leading principal minors (so `A_II` is strictly negative definite on the tangent hyperplane).
   - The unique stationary point `x_I` satisfies `x_i > 0` for all `i in I` and `sum x_I = 1`.
   - Strict complementarity holds: `(Ax)_j < v` for every `j not in I`.
3. The upper endpoint `184756 = C(20, 10)` is the Sperner antichain upper bound on ESS supports.

## References

- I. M. Bomze, W. Schachinger, R. Ullrich, "The maximum number of evolutionarily stable strategies", *Math. Oper. Res.* 43 (2018), preprint `optimization-online.org/wp-content/uploads/2016/05/5452.pdf` (`U_20 >= 2560`).
- `woud420-5` (19-strategy base game with `1,986` ESSs), `evidence/max-number-of-ess/woud420-5/`.

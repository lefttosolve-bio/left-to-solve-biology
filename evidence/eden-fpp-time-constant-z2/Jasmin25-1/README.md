# Two-sided certified enclosure for the axial Eden / Exp(1) FPP time constant on $\mathbb{Z}^2$

Let each undirected nearest-neighbor edge of $\mathbb{Z}^2$ carry an independent $\mathrm{Exp}(1)$ passage time, and let $\mu(e_1)$ be the asymptotic passage time per unit distance along the first coordinate axis ([`eden-fpp-time-constant-z2`](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2)).

This self-contained certificate proves the exact two-sided rational enclosure:

$$
\frac{4016946774694233}{10000000000000000} \le \mu(e_1) \le \frac{100000000000000000}{244727154024962799},
$$

i.e., approximately

$$
0.4016946774694233 \le \mu(e_1) \le 0.408618325981921.
$$

## Comparison against open PRs and baselines

| Submission | Lower bound | Upper bound (rounded up) |
|---|---:|---:|
| PR `#1523` (`mahdip72-3`) | `0.4016917944760300` | `0.408647921175564` |
| PR `#1565` (`CipEna-1`) | `0.4016946764721700` | `0.408623950718829` |
| PR `#1567` (`dave38R-1`) | `0.3000000000000000` | `0.408618826889344` |
| PR `#1589` (`mcmorrod-web-6`) | `0.4016946774694233` | `0.408623950639349` |
| **This PR (`Jasmin25-1`)** | **`0.4016946774694233`** | **`0.408618325981921`** |

- Strictly beats **PR `#1589`** (`mcmorrod-web-6`) on the upper bound by **`-5.6247e-6`** while matching its lower bound (`4016946774694233/10000000000000000`).
- Strictly beats **PR `#1567`** (`dave38R-1`) on **both** endpoints: **`+0.1016946775`** on the lower bound and **`-5.0091e-7`** on the upper bound (`speed = 244,727,154,024,962,799` vs `244,726,854,024,962,799`, `+3.00e11`).
- Strictly beats **PR `#1565`** (`CipEna-1`) on **both** endpoints: **`+9.9725e-10`** on the lower bound and **`-5.6247e-6`** on the upper bound.

## What is new

1. **New upper-bound coefficient fit (`+3.00e11` speed numerator over PR `#1567`):** Holding the exact verifier logic, eleven-mask model, `auxLevels = [2, 3]`, `sites`, `steps`, `bias`, `rawSupport`, `rim_raw`, `rim_pp`, and height-`5` `bond` records (`216` entries) from PR `#1567` (`dave38R-1`) completely unchanged, we compute exact analytic sensitivities of all `6,806` affine variables (`8` `shifts`, `11 x 345 = 3,795` `flux`, `11 x 153 = 1,683` `rawFlux`, and `11 x 120 = 1,320` upper-triangular `skew` entries) on failing `(d, u, v, pos, act)` pairs and solve minimum-norm dual quadratic programs via Spectral Projected Gradient (BB1/BB2) with warm-started dual multipliers and bidirectional Hildreth polishing in two continuation stages (`+1.0e11`, then `+2.0e11`, total **`+3.00e11`**). All integer entries remain verified by `upper_verified()` with zero failures across all `2,486` sheets (`2,601` rectangles, `3,900,739,005,715` admissible pairs, `covered = 11,728,151,113,536`).
2. **Combined verified lower and upper enclosure:** Pairs the exact `lower_verified()` certificate from PR `#1589` (`mcmorrod-web-6`, tightening `LENGTH`, lag schedule `sum_ppb = 353,646`, `xi`, `(A1, B1, A2, B2)`, `CUT`, `DIVISOR = 150753/100000`, and `10^16` readout grid on top of PR `#1565`) with our tightened `UPPER_TABLES` and `upper_verified()`. All assertions and rounding guards remain enabled and unchanged (the single constant edit inside `upper_verified()` is the claimed speed numerator `244727154024962799`).
3. **Compact single-file size:** `run.py` is `352,804` bytes (well under the `500,000`-byte limit), pickle-free, pure Python 3.12 + NumPy.

## Verification & Credits

- Every assertion in `lower_verified()` and `upper_verified()` runs with `python3 -I run.py` (assertions enabled, single-threaded BLAS, zero network/multiprocessing).
- Lower verification visits all `257` rectangles (`122,851` right groups, `1,532,809,552` pairs, `drift bound = 2.48945295042019`).
- Upper verification visits all `2,486` sheets (`2,601` rectangles, `3,900,739,005,715` eligible pairs, `covered = 11,728,151,113,536`, `screens = [0, 5131215, 9540]`).
- **Credits / Lineage:** Builds on PR `#1589` (`mcmorrod-web-6`), PR `#1567` (`dave38R-1`), PR `#1565` (`CipEna-1`), PR `#1523` (`mahdip72-3` / desk `#23509`), `Jerry1-cell-1` (`#23398`), `mcmorrod-web-5` (`#1557`), `C3lly91-1` (`#1502`), `winsid96-1` (`#1517`), `mcmorrod-web-4` (`#1457`), `Alex-Bouchet-1` (`#1361`), `justinehler-2` (`#1329`), `justinehler-3` (`#1339`), `astandrik-16` (`#22239`), `tanaeem-moosa`, `0thomas`, `s-d-h`, `lettuceclashroyale-dev`, `mrcoven94`, and earlier authors.

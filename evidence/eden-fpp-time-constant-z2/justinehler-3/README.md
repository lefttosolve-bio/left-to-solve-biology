# Certified axial lower bound for first-passage percolation on $\mathbb{Z}^2$ (`justinehler-3`)

$$
0.40169057807960 = \frac{1004226445199}{2500000000000} \le \mu(e_1) \le \frac{503}{1000} = 0.503.
$$

This submission certifies a strictly improved axial lower bound for `eden-fpp-time-constant-z2` in a single self-contained, `pickle`-free Python 3.12 + NumPy verifier (`python3 -I -B run.py`, assertions enabled, single-threaded BLAS, no network, no multiprocessing). Only the **lower** endpoint is an improvement claimed here; the upper endpoint `503/1000` is the published rigorous bound of Alm & Parviainen (2002) supplied in `problems/eden-fpp-time-constant-z2.json` (while PR `#1329` / `justinehler-2` separately certifies the upper bound $\mu(e_1) \le 50000000000000000/122354515169391589 \le 0.408648589149149$).

- **Lower bound (`1004226445199/2500000000000 = 0.40169057807960`)**:
  - **`+8.834406e-06`** above PR `#1333` (`mcmorrod-web-3`: `4016817436737/10000000000000 = 0.4016817436737`),
  - **`+1.009182e-05`** above our earlier PR `#1312` (`justinehler-1`: `40168048625777/100000000000000 = 0.40168048625777`),
  - **`+1.651108e-05`** above PR `#1298` (`mcmorrod-web-2`: `401674066999/1000000000000 = 0.401674066999`),
  - **`+2.598570e-05`** above PR `#1285` (`tanaeem-moosa-2`: `200832296189/500000000000 = 0.401664592378`).

| Submission | $\rho$ | $\lambda$ | $\eta$ | Grid $A$ / `E_SLACK` | Certified Lower Bound | Gain vs `#1285` |
|---|---|---|---|---|---|---|
| `#1285` (`tanaeem-moosa-2`) | `197/200` | `1/6666` | `5.750e-6` | $2^{61}$ / `128` | `0.401664592378` | baseline |
| `#1298` (`mcmorrod-web-2`) | `197/200` | `1/6666` | `5.741e-6` | $2^{61}$ / `204` | `0.401674066999` | `+9.475e-6` |
| `#1312` (`justinehler-1`) | `197/200` | `1/6666` | `5.740554e-6` | $2^{61}$ / `5` (`R97`) | `0.40168048625777` | `+1.589e-5` |
| `#1333` (`mcmorrod-web-3`) | `197/200` | `1/6666` | `5.740554e-6` | $2^{71}$ / `12` (`R97`) | `0.4016817436737` | `+1.715e-5` |
| **`justinehler-3` (this PR)** | **`193/200`** | **`8393/100000000 (~1/11915)`** | **`3.516e-6`** | **$2^{73}$ / `12` (`R97`)** | **`0.40169057807960`** | **`+2.598570e-05`** |

---

## 1. Exact Mathematical Improvements Over PR `#1333` and PR `#1312`

Building directly on the exact 4-mask contact model, ownership closure $A(f)$, front-mark support invariant $I_{12}(x)$, gap-support invariant $I_{\rm gap}(y)$, zero-lost-mass 97-column profile extension `R97`, exact 4-limb contact grid (`B_SHIFT`), and exact signed-price propagation framework from PR `#1333` (`mcmorrod-web-3`), PR `#1312` (`justinehler-1`), PR `#1298` (`mcmorrod-web-2`), and PR `#1285` (`tanaeem-moosa-2`), we retain the exact insertion laws `T["G"]`, flat stencil `T["P"]`, and symmetric join `T["I"]` verbatim, and strictly tighten the certified drift bound $v_*$ via three exact structural upgrades:

### 1.1. Optimal signed-price decay parameter $\rho = 193/200$ (`2.26x` stronger local credit gains)

All prior 4-mask certificates (`#1282`, `#1285`, `#1298`, `#1312`, `#1333`) kept the original $\rho = 197/200 = 0.985$ price function, where $(1 - \rho)/2 = 3/400$ limits the local price-increment gains $\alpha_m(y, t)$. Lowering the price decay rate to **$\rho = 193/200 = 0.965$** increases $(1 - \rho)/2 = 7/400$ by **$2.33\times$**, boosting the local credit gains $\alpha_m(y, t)$ by $\sim 2.26\times$ (e.g. $\alpha_0(0, 0)$ increases by $2.26\times$, and $\min_{y < 0}\alpha$ rises proportionally) while remaining strictly inside the exact arbitrary-precision signed-price propagation stability region.

Inside `check_prices()`, all assertions are verified in exact arbitrary-precision integer and `Fraction` arithmetic for $\rho = 193/200$:

1. **Zero-$\beta$ local price grid (`168,064` exact integer inequalities)**: With signed local correction $c(6) = -c_- = -50 \times 10^{-9}$, $c(y) = +c_+ = +300 \times 10^{-12}$ for $7 \le y \le 12$, and $c(y) = 0$ otherwise, `check_prices()` verifies $W_i(a, b) = P(a, G_i b) - Q(a, b) + u(x - h)c(y - h) \ge u(x - h)\,\alpha_m(y - h, t)/K \ge 0$ with $\beta = 0$ across all $m \in \{0,1,2,3\}$, $y \in [-12, 13]$, $s, t \in \{0,1,2,3\}$, and $x \in [-50, 50]$.
2. **Exact 55-step arbitrary-precision signed-price recursion (`advance()`, `6,050,880` exact integer tests)**: With `scale = 10^60` and lag rates `LAGS = (500, 24000, 7200, 2400, 720) + (240,) * 51` in units of $10^{-9}$ (`DEPTH = 55`, $\tau_\Sigma = 47060/10^9 = 2353/50000000 = 4.706 \times 10^{-5}$), `check_prices()` verifies $\sum_k |k|\,\nu_s(k) \le 1$, $\sum_k |k|\,p(k) \le 1$, the lag-0 inequality $c_+ \le \tau_0 \cdot (\min_{y < 0}\alpha/K) \cdot \rho^{24}$, nonpositivity on all $z < 6$ and all $d = -12$, nondecreasing positive cutoffs, and final residual $\text{peak}/\text{scale} \le \beta_{\rm prop} = 61/10^{26}$ (actual $6.097 \times 10^{-25}$).
3. **Exact exterior normalization, low-anchor, and large-gap ($d \ge 16$) reductions**: Verified in exact rational arithmetic with $(1 - \rho)/2 = 7/400$, exact affine envelopes $(A_1, B_1) = (765, 88)$ and $(A_2, B_2) = (622, 153)$ in units of $10^{-4}$, and $\xi = 156657/10^{11} \approx 1.56657 \times 10^{-6}$, giving the global payment multiplier $(1 + \xi)/(1 - \tau_\Sigma) \approx 1.00004863$.

### 1.2. Joint re-optimization of exact integer flux `T["J"]`, drift `V`, skew `S`, and credit weight $\lambda$

Exploiting the $2.26\times$ stronger local credit gains at $\rho = 193/200$, we jointly re-optimized the 255-dimensional exact zero-residual integer flux basis `(T["J"], V)` ($\max|\Delta j| = 8.44 \times 10^{-5}$, $\|\Delta j\|_2 = 1.96 \times 10^{-4}$), the 844-dimensional `T["Y"]`/`T["Z"]` skew basis ($\max|\Delta s| = 1.62 \times 10^{-5}$, $\max|\Delta S| = 1.81 \times 10^{-5}$), the credit weight $\lambda$, and the boundary drift $\eta$ via stabilized cutting-plane LP with exact-anchored, row-equilibrated contact cuts (`397` boundary cuts and `19,248` contact cuts). Compared with PR `#1333`, this simultaneously lowers the asymptotic drift constant `V/D` from `2.489416533208` to `2.489412895752` (`-3.6375e-6`, exact integer `V = 248941289575222360000000000`), cuts the credit payment weight $\lambda$ by $1.787\times$ from `1/6666` to `8393/100000000` ($\approx 1/11914.69$), and lowers the exact boundary drift $\eta$ by `38.8%` from `5.740554e-6` to `140627/40000000000 = 3515675/10^12` (`3.516e-6`).

- **Exact `check_edges()` preservation**: Every modified integer entry of `J_TBL` and `V` is constructed in the exact 255-dimensional zero-residual integer basis for the 576 free-convolution identities `lhs + rhs == 0` (`d in 0..35, s, t in 0..3`), verified identically to zero inside `check_edges()`.
- **Exact skew antisymmetry**: Verified identically via `assert np.array_equal(skew, -skew.T)` inside `make_skew()`.
- **Exact boundary drift `ETA`**: Verified across all `136,448` exact arbitrary-precision integer inequalities inside `end_check()` (`ETA = 140627/40000000000`).

### 1.3. Exact 4-limb `B_SHIFT = 12` grid, `E_SLACK = 12`, and optimal crossing readout `price()`

- Retaining the exact zero-lost-mass 97-column profile extension `R97` (`M_LOSS = 31`, `(R97.sum(axis=1) == K).all()`) and bit-exact 4-limb 20-bit IEEE-754 `project_limbs4()` (self-checked inside `initialize()` against arbitrary-precision Python `int`), we set `B_SHIFT = 12` ($A = 2 \cdot 2^{12} \cdot 2^{60} = 2^{73}$) and `E_SLACK = 12`, satisfying the exact `raw()` remainder bound `((r1 + r2) * 2^256 * DEN + 2 * 284 * 2^(256 + 99 + 75)) * A < 4 * D^6` and `credits_s() < K` at runtime.
- Re-optimizing `LENGTH = 78,901,063,969,614` inside `price()` certifies **`1004226445199/2500000000000` (`0.40169057807960`)** in exact rational arithmetic.

---

## 2. Verification Summary

- **Static & policy check (`tools/biology_evidence_check.py`)**: `OK: ready for its check` (exit `0`).
- **Title check (`tools/biology_title.py`)**: `eden-fpp-time-constant-z2` (exit `0`).
- **Official single-CPU Docker sandbox (`BIOLOGY_SANDBOX=docker bash tools/biology_run.sh evidence/eden-fpp-time-constant-z2/justinehler-3 problems/eden-fpp-time-constant-z2.json`, image `lts-biology-run:ba0c7bb96b07`, `--cpus 1 --memory 2g --memory-swap 2g --network none --read-only`)**:
  - `run: exit 0 after 134 s (docker sandbox)` (peak RSS `926.70 MiB`),
  - `certified: the run's interval [1004226445199/2500000000000, 503/1000] lies inside the claimed [1004226445199/2500000000000, 503/1000] (exact rational comparison)`,
  - `target established: lower bound 1004226445199/2500000000000 > 3/10` (exit `0`).
- **Exact propagation & 257-rectangle counts**: `168,064` exact price-grid checks, `6,050,880` exact integer propagation tests (`peak/scale = 6.097e-25 <= 61/10^26`), `136,448` exact boundary checks, `152,874` verified groups, `0` bit-exact 4-limb singleton fallbacks, all `257` rectangles verified.
- **`python -O` rejection in Docker**: exit `1` (`Assertions must be enabled`).
- **Positive-control tamper test (`LAM_NUMS = (0,)` in Docker)**: exit `1` (`AssertionError: ('exact single-row failure', (0, 0, 0, 0), 75, 21877, 3)`).
- **Files & SHA-256 checksums**:
  - `run.py` (`214,940` bytes): `927c3d132f8871a5c6715556c923159bf7921c85ba429d7958f25fabd3eb930a`
  - `claim.json` (`74` bytes): `50003bc385564646b77009c6c7d47dbd6c7e51f12017d9873d272d3112f602fc`

---

## 3. Credits & Provenance

- **Direct base**: PR `#1333` (`mcmorrod-web-3`, `4016817436737/10000000000000`, 4-limb `B_SHIFT=10` grid), PR `#1312` (`justinehler-1`, `40168048625777/100000000000000`, 4-mask signed-price propagation & zero-lost-mass `R97`), PR `#1298` (`mcmorrod-web-2`), and PR `#1285` (`tanaeem-moosa-2`, complete 4-mask $I_{\rm gap}(y)$ proof and 257-rectangle verifier).
- **Prior lineage**: PR `#1282` (`JustinFleenor-3`), PR `#1277` (`tanaeem-moosa-1`, `0thomas-5` `#18391`), PR `#1252`/`#1248` (`mellon6767`), PR `#1229` (`mcmorrod-web-1`), PR `#1220` (Anton Standrik with Codex, `astandrik-14`, edition 6), PR `#1184` (`s-d-h-3`), `cornels-lab` (`#17373`), and `Tysxnj` (`#17461`/`#17991`).

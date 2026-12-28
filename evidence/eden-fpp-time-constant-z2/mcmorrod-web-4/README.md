# `eden-fpp-time-constant-z2`: Certified Two-Sided Enclosure 0.40169171769928 <= mu(e_1) <= 0.408648589149149 (`mcmorrod-web-4`)

Problem: https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2

## Summary of Result

We certify that the axial time constant $\mu(e_1) = \lim_{n \to \infty} T(0, n e_1)/n$ of i.i.d. $\operatorname{Exp}(1)$ first-passage percolation on $\mathbb{Z}^2$ (equivalently $1/\mu(e_1)$ is the axial asymptotic speed of the 2D Eden / Richardson growth model) lies in the exact rational enclosure:

$$\frac{5021146471241}{12500000000000} \;\le\; \mu(e_1) \;\le\; \frac{50000000000000000}{122354515169391589}$$

In decimal form:

`0.40169171769928 <= mu(e_1) <= 0.408648589149149`

(where `5021146471241/12500000000000 = 40169171769928/100000000000000` in reduced form).

- **New best lower bound (strictly beats every prior published and open submission):**
  - Strictly beats the classical bound `0.30` (Alm & Parviainen 2002), merged baseline `0.3358`, `#1333` (`mcmorrod-web-3`), `#1339` (`justinehler-3`, `0.40169057807960`), and `#1361` (`Alex-Bouchet-1`, `40169086171631/100000000000000 = 0.40169086171631`) by **`+85598297/10^14` (`+8.560e-07`)**.
- **Combined with strongest open upper bound (from `#1329`, `justinehler-2`, carried verbatim):**
  - Certified upper bound `50000000000000000/122354515169391589` (`10^17 / 244709030338783178 ≈ 0.408648589149149`), strictly beating `0.503` (Alm & Parviainen 2002) and `#1333` (`10^17 / 244708886786418781 ≈ 0.408648828872650`) by **`-2.397e-07`**.

## Lineage & What Changes

This self-contained verifier combines and strictly strengthens two open lines of work:

1. **Lower bound (adapted from `Alex-Bouchet-1` PR `#1361`, which added fixed padded exterior rows to `justinehler-3` PR `#1339`, building on `justinehler-1` `#1312`, `tanaeem-moosa-2` `#1285`, `tanaeem-moosa-1` `#1277`, `mcmorrod-web-2` `#1298`, and PR `#1220`):**
   - Retains the exact 4-mask comparison dynamics, row probability tables `T["G"]`, symmetric join `T["I"]`, smoothing stencil `T["P"]`, padded exterior row proof (`check_padded_ends`, zero endpoint terms with `EXTRA_CONTACTS = 2`), all 257 contact rectangles, and exact 4-limb integer fallback verification.
   - Replaces the `#1361` `rho = 193/200` signed price schedule (`cm=50, cp=300, xi=156657/10^11, ded=47060/10^9, bp=61/10^26`) with a **single verified nonnegative signed price schedule**: `rho = 192/200` (`v_r192`, `cm_num = 56`, `cp_num = 445`, `depth = 60`, `ded = 47830/10^9 ≈ 4.783e-05`, `xi = 180917/100000000000 ≈ 1.809e-06`, `bp ≈ 9.87e-23`, exact penalty factor `≈ 1.0000500`, `min(alpha) >= 0`) — re-verified from scratch by `check_prices()` (168,064 exact grid inequalities plus `advance()`).
   - Jointly re-optimizes the exact current `(V, T["J"])` over the exact 255-dimensional rational nullspace of all 576 `check_edges()` equations together with the 844 `T["Y"]/T["Z"]` local skew variables (`S_SCALE = 0`, no extra skew blob) via split-sign L1-regularized cutting-plane LP (all discovery outside `run.py`). Exact integer rounding of `(V, T["J"])` uses the closed-form decomposition from the symmetry of `rows[388..391]` (`nu_0 + nu_1` symmetric, equal `t = 0, 1` weights): 18 odd-function integers `(f_1..f_17, V)` plus 237 unconstrained integer entries, yielding zero residual across all 576 exact integer equations:
     - `V = 248941785199703160000000000` (`V / D = 2.489417851997` vs `#1361`'s `2.489412895752224`)
     - `LAM_NUMS = (7062,)`, `LAM_DENOM = 100000000` (`pay / 4 = 5.296765e-05` vs `#1361`'s `6.295056e-5`)
   - Uses raw quantization shift **`B_SHIFT = 14`** (vs `#1361`'s `12`, verified against both the exact `raw()` remainder bound on all 254 `CASES` and `0 <= credits_s < 2^60` across all unique rectangle pairs, keeping `E_SLACK = 12` and `M_LOSS = 31`) and optimal exact-`Fraction` crossing length **`LENGTH = 198834835471150`**.
   - Omits the unused `S_SCALE > 0` dead code branch and the unused historical `end_check` regression test (while retaining `check_padded_ends`, which supplies the exact zero-endpoint-cost bound).

2. **Upper bound (carried verbatim from `justinehler-2` PR `#1329`, building on `0thomas-5` `#18391`, `astandrik` edition 6, `s-d-h-3` `#1184`, and `s-d-h-2` `#735`):**
   - Exact 11-mask / 3-label retained-site drift certificate (`UPPER_TABLES`, zero floating-point literals, `auxLevels = [2, 3]`, 345 `FY` flux pairs, 153 `FZ` raw-flux pairs, 16-bin `CUTS`, `HIGH = 9`).
   - Exhaustively verifies all 2,601 disjoint rectangles (`3,900,739,005,715` eligible pairs) under one-sided IEEE-754 Higham error bounds (`EPS_SHEET = 2^-42`, `EPS_AVG = 2^-44`), proving `speed = 244709030338783178 / 10^17` and `mu(e_1) <= 50000000000000000/122354515169391589`.

## Soundness & Arithmetic Safeguards

- Both `LOWER_CERT_B64` and `UPPER_TABLES` are decoded with `json.loads(..., parse_float=reject_real, parse_constant=reject_real)`, rejecting any non-integer JSON literal.
- All 5 single-thread BLAS environment variables (`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS`, `NUMEXPR_NUM_THREADS`) are set to `"1"` before importing `numpy`, with `np.seterr(all="raise")`.
- Assertions are mandatory: module top, `lower_verified()`, and `upper_verified()` all abort if `not __debug__` (e.g., `python -O`).
- Every entry of `ALPHAS` is strictly nonnegative (`min(alpha) >= 0`), and lower-bound exact integer scaling, 5-limb `raw()` remainder bounds, binary32/binary64 one-sided group screening, and 4-limb `verify_singleton_exact` fallbacks match `#1361` verbatim; upper-bound Higham bounds match `#1329` verbatim.
- `run.py` is standalone and pickle-free (Python 3.12 + NumPy only, no network, no multiprocessing, no forbidden imports).
- Runs in a single process, releasing all lower-bound arrays when `lower_verified()` returns before `upper_verified()` runs.
- Note: These bounds apply strictly to the mathematical rate-one exponential square-lattice FPP / Eden model and make no clinical claims.

## Verification

- `python3 -I tools/biology_evidence_check.py --author mcmorrod-web --problem eden-fpp-time-constant-z2 evidence/eden-fpp-time-constant-z2/mcmorrod-web-4/*`: `OK: ready for its check`
- Gate 2 Docker (`lts-biology-run:ba0c7bb96b07`, 1 CPU, 2 GB RAM, no network): exit `0`, `certified`, `target established` in `327` s.
- Gate 3 Docker (`python -O -I run.py`): exit `1` (`RuntimeError: run.py must run with assertions enabled (do not pass -O)`)
- Gate 4a Docker (lower claim tampered `+1` unit): exit `1` (`AssertionError: lower mismatch: 5021146471241/12500000000000` when claim changed to `5021146471242/12500000000000`)
- Gate 4b Docker (upper speed assertion tampered `+1`): exit `1` (`AssertionError: speed mismatch: 244709030338783178` when expected speed changed to `244709030338783179`)
- Checksums:
  - `run.py` (`323128` bytes): SHA-256 `93868221ba17aed28f9791de80b14546ba5ec4032ce26788967e3154b801f551`
  - `claim.json`: SHA-256 `accf74513e0b352c8ddc962085f16fa1a2639a8e9eb9240fa695429726efbd2a`

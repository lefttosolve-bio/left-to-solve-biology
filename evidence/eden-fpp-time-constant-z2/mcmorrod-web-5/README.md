# `eden-fpp-time-constant-z2`: Certified Two-Sided Enclosure 0.4016919973053012 <= mu(e_1) <= 0.408648589149149 (`mcmorrod-web-5`)

Problem: https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2

## Summary of Result

We certify that the axial time constant $\mu(e_1) = \lim_{n \to \infty} T(0, n e_1)/n$ of i.i.d. $\operatorname{Exp}(1)$ first-passage percolation on $\mathbb{Z}^2$ (equivalently $1/\mu(e_1)$ is the axial asymptotic speed of the 2D Eden / Richardson growth model) lies in the exact rational enclosure:

$$\frac{1004229993263253}{2500000000000000} \;\le\; \mu(e_1) \;\le\; \frac{50000000000000000}{122354515169391589}$$

In decimal form:

`0.4016919973053012 <= mu(e_1) <= 0.408648589149149`

(Total interval width `0.006956591843848` — **14.56x tighter** than the one-sided lower submissions carrying `503/1000`.)

- **New best lower bound (`1004229993263253/2500000000000000`):**
  - Strictly beats PR `#1502` (`C3lly91-1`, `10042299932539/25000000000000 = 0.4016919973015600`) by **`+3.7412e-12`**.
  - Strictly beats PR `#1517` (`winsid96-1`, `20084599698273/50000000000000 = 0.40169199396546`) by **`+3.3398e-9`**.
  - Strictly beats PR `#1457` (`mcmorrod-web-4`, `5021146471241/12500000000000 = 0.40169171769928`) by **`+2.7961e-7`**.
  - Strictly beats PR `#1423` (`leoderuelle`, `0.401690967043`), PR `#1361` (`Alex-Bouchet-1`, `0.40169086171631`), PR `#1339` (`justinehler-3`), and Alm & Parviainen (2002) `0.30`.
- **Upper bound (`50000000000000000/122354515169391589`):**
  - Retained verbatim from `mcmorrod-web-4` (`#1457`) / `justinehler-2` (`#1329`), strictly beating `0.503` (Alm & Parviainen 2002) by **`-0.0943514`**.

## What changes

1. **Lower bound (adapting `C3lly91-1` PR `#1502` and `winsid96-1` PR `#1517` on our verbatim `mcmorrod-web-4` `LOWER_CERT_B64` tables):**
   - Retains the exact 4-mask dynamics, `LOWER_CERT_B64` (`159,632` base64 chars, identical to `#1457` and `#1502`), padded exterior row proof (`check_padded_ends`, `EXTRA_CONTACTS = 2`), bit-packed `check_prices()` (`PRICE_DEN = 2^104`), `B_SHIFT = 14`, `E_SLACK = 12`, `M_LOSS = 31`, `LENGTH = 42 * 10^21`, and exact per-input nonfree credit test in `check_tails()`.
   - Reuses the `#1502` / `#1517` Section 6 two-insertion separation argument: writing $U = E + N + F$ with $H = \rho^{\max(|z|+2, |x|)}$, `check_three_inputs()` verifies $\mathbb{E} u(V') \ge g H$ across all 44,928 `(m, d, t, z)` tuples, Jensen + `100 * sum(w*|y - max(x,0)|) <= 97 * DEN` gives $\mathbb{E} u(Y) \ge 1.04 H$, `check_prices()` verifies the sharper factor $g$ for relative first height $x \le -2$ and second height $y \le 5$, the reserve satisfies `(ENVELOPE - 1) * HIGH_GAIN <= RESERVE * LOW_GAIN * rho^66`, and `check_tails()` checks `cr[ok & nonfree] >= ceil(E_SLACK / (sigma * rho^66))` on every admissible nonfree input across all 257 rectangles.
   - Tightens the exact Section 6 constants against the verified table extrema:
     - `ENVELOPE`: `1024482/10^6` to `1024482337/10^9` (exact min `1.024482337795`)
     - `LOW_GAIN`: `358/10^4` to `3588483/10^8` (exact min `0.0358848359`)
     - `HIGH_GAIN`: `23/10^8` to `22971479/10^14` (exact max `2.297147857e-7`)
     - `RESERVE`: `24/10^7` to `231862/10^11` (exact min required `2.318619535e-6`)
     - `REBATE`: `10243094/10^7` to `102430985/10^8` (`need = 1068643 <= min_nonfree = 1068695`)
     - `lags[0]`: `70` to `61` ppb (`sum(lags) = 8128` vs `8137`; min required `60.18` ppb)
     - `xi`: `180917/10^11` to `180916258/10^14` (exact actual `1.809162576e-6`)
     - `price()` readout floor: `10^14` to `10^16`

2. **Upper bound (carried verbatim from `mcmorrod-web-4` `#1457` / `justinehler-2` `#1329`):**
   - Exact 11-mask / 3-label retained-site drift certificate (`UPPER_TABLES`, zero floating-point literals), exhaustively checking all 2,601 disjoint rectangles (`3,900,739,005,715` eligible pairs) under one-sided IEEE-754 Higham error bounds (`EPS_SHEET = 2^-42`, `EPS_AVG = 2^-44`).

## Verification

- `run.py`: `337,891` bytes, SHA-256 `f7220cf7885967ba1d6907cff397bb6707ae36d0c0c616bc686a8e76b60f95a6`
- `claim.json`: SHA-256 `9068c65f11110a465110667e47aada9aa6a252728acf048d4b891c37283b7033`
- Gate 1 (`tools/biology_evidence_check.py`): `OK: ready for its check`
- Gate 2 (`tools/biology_run.sh` in Docker `lts-biology-run:ba0c7bb96b07`, 1 CPU, 2 GB RAM, no network): `exit 0 after 284 s`; `certified: the run's interval [1004229993263253/2500000000000000, 50000000000000000/122354515169391589] lies inside the claimed [1004229993263253/2500000000000000, 50000000000000000/122354515169391589] (exact rational comparison)`; `target established: lower bound 1004229993263253/2500000000000000 > 3/10; upper bound 50000000000000000/122354515169391589 < 503/1000`.
- Gate 3 (`python3 -O -I /work/run.py` in Docker): `exit 1` (`RuntimeError: run.py must run with assertions enabled (do not pass -O)`).
- Gate 4 (tamper tests in Docker):
  - Lower (`ENVELOPE = 1024482338/10^9`, `+1e-9` above exact min `1.024482337795`): rejected with `AssertionError` inside `check_three_inputs()`.
  - Lower claim guard (`1004229993263254/2500000000000000`): rejected (`AssertionError: lower mismatch`).
  - Upper claim guard (`50000000000000000/122354515169391590`) and verbatim `upper_verified()` speed assertion (`_req(speed == 244709030338783178)`): rejected (`AssertionError: upper mismatch`).

## Credits and references

- `Builds-on: #1502, C3lly91-1, #1517, winsid96-1, mahdip72-1, #1457, mcmorrod-web-4, #1423, leoderuelle-1, #1361, Alex-Bouchet-1, #1339, justinehler-3, #1329, justinehler-2, #1285, tanaeem-moosa-2, #1277, tanaeem-moosa-1, #1298, mcmorrod-web-2, #1220, 0thomas-5, astandrik, s-d-h`
- Alm & Parviainen (2002), *Combin. Probab. Comput.* 11 (`[0.30, 0.503]`).
- Mathematical model only: rate-one exponential first-passage percolation / 2D Eden growth on `Z^2`.

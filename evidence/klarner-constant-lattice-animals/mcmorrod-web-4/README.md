# klarner-constant-lattice-animals: certified enclosure [4.0025326103763, 1112299/250000]

Problem: https://lefttosolve.com/biology/p/klarner-constant-lattice-animals

## Result

This submission certifies in exact integer and rational arithmetic (zero floating-point literals, names, or operations anywhere in `run.py`) that Klarner's growth constant $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ of fixed square-lattice polyominoes satisfies

$$\lambda \in \left[4.0025326103763,\; \frac{1112299}{250000}\right] = [4.0025326103763,\; 4.449196],$$

strictly improving **both** endpoints over every prior published and open submission:
- **Lower bound `4.0025326103763`:** strictly beats PR `#1442` (`leoderuelle-1`, `4.002532610376`) by `+3e-13`, PR `#1405` (`mcmorrod-web-3`, `4.002532610371`) by `+5.3e-12`, PR `#1345` (`mcmorrod-web-2`, `4.002532523961`) by `+8.64153e-8`, PR `#1351` (`brownjasonlee-1`, `4.0025325217`) by `+8.86763e-8`, and catalog lower bound `4.00253`.
- **Upper bound `1112299/250000 = 4.449196`:** strictly beats PR `#1494` (`Faisven22-1`, `1119/250 = 4.476`) by `-0.026804`, Bui (2026) `452349923/100000000` (`4.52349923`) by `-0.07430323`, and Barequet-Shalah (2022) `4.5252` by `-0.076004`.
- **Total enclosure width:** `0.4466633896237` (vs `0.47347` in `#1494` and `0.520967` in `#1442`).

## Changes vs `mcmorrod-web-3` (`#1405`) and `Faisven22-1` (`#1494`)

1. **Lower bound (`SEG_RELAX = 400`, `G_DEN = 10000`, `G_NUM = 416813`, `L_TEXT = "4.0025326103763"`):**
   - Inherits the disjoint 3-tree `W14_5x3` gated observable forest, dual-endpoint filling mode (`'2'`), exact fractional-capacity `CertTree` replay, and `R = 98/25`, `SEG_SCALE = 10^8` segment-bound framework of `mcmorrod-web-3` (`#1405`).
   - Uses `SEG_RELAX = 400` (`Me_ceil = 1,961,396`, `Ml_ceil = 360,644`, `h_sum = 15,570,821`, `N = 196,184,602`, matching `#1442`) with `G_DEN = 10000`, `G_NUM = 416813` (`R**10000 * A0**416813 < C**10000`), and the 14-digit rational `L_TEXT = "4.0025326103763"`, verified by exact pure-integer cross-power multiplication:
     `(L.numerator * N * C.denominator)**G_DEN * N**(G_NUM - G_DEN) < (N + 1)**G_NUM * (L.denominator * C.numerator)**G_DEN`.

2. **Upper bound: Radius-5 local FIFO-BFS spanning-tree supersolution (`1112299/250000 = 4.449196`):**
   - Generalizes `Faisven22-1` (`#1494`)'s radius-4 (527-type) canonical FIFO-BFS spanning-tree invariant to the Manhattan ball `B_5(0) = {(x, y) in Z^2 : |x| + |y| <= 5}`, giving a closed system of **16,196** reachable `(S, Q)` local context types (including `(0, 0)` and queued cells `w in Q` in `base_seen`).
   - Computes an untrusted candidate integer vector `y_list` at scale `S_UP = 10^7` via zero-float NumPy `int64` ceiling fixed-point iteration (overflow margins > 10^4x below `2^63`).
   - Verifies in **exact unrounded pure-Python `int` arithmetic** (zero NumPy trust) that `y_list[tid] > 0` and
     `U_DEN * rhs_s3 <= U_NUM * S_UP^2 * y_list[tid]`
     for all 16,196 types at `U_NUM = 1112299`, `U_DEN = 250000` (proving `(U_DEN / U_NUM) * F_tid(y / S_UP) <= y_tid / S_UP`, hence `Y_tid(U_DEN / U_NUM) <= y_tid / S_UP < inf` by induction and monotonicity).
   - Also checks formal power-series domination of exact counts `A(1..6)` by the radius-5 system and adds **Self-Check 7** verifying brute-force fixed square-lattice polyomino enumeration for `n = 1..7` (`[1, 2, 6, 19, 63, 216, 760]`) against the radius-4 BFS power series.

## Verification

- `run.py`: `172,803` bytes, SHA-256 `7f1656e16fa8ae3086a21c1053987ff38d976ad50721d11f2ac1cecc51804ad3` (AST audit: zero float/complex literals or names, zero new `/` ops).
- `claim.json`: SHA-256 `bacf76bde56e7d125b445cb4e3da619447c796d9bb68a5d6598494f1fb2207a4`
- Gate 1 (`tools/biology_evidence_check.py`): `OK: ready for its check`
- Gate 2 (`tools/biology_run.sh` in Docker `lts-biology-run:ba0c7bb96b07`, 1 CPU, 2 GB RAM, no network): `exit 0 after 488 s`; `certified: the run's interval [40025326103763/10000000000000, 1112299/250000] lies inside the claimed [40025326103763/10000000000000, 1112299/250000] (exact rational comparison)`; `target established: lower bound 40025326103763/10000000000000 > 400253/100000; upper bound 1112299/250000 < 22619/5000` (radius-5 BFS upper step: `81,320 KiB`, ~2.6 s).
- Gate 3 (`python3 -O -I /work/run.py` in Docker): `exit 1`.
- Gate 4 (tamper tests in Docker):
  - Upper (`U_NUM = 1110000`, `4.44 < lambda*`): rejected (`RuntimeError: Verification failed: BFS upper fixed-point diverged or overflowed`).
  - Lower (`L_TEXT = "4.0025326103764"` at `N = 196184602`): `4.0025326103763=True`, `4.0025326103764=False`.

## Credits and references

- `Builds-on: #1494, Faisven22-1, #1442, leoderuelle-1, #1405, mcmorrod-web-3, #1381, andreasfp96-stack-1, #1351, brownjasonlee-1, #1345, mcmorrod-web-2, #1334, #1331, justinehler-3, #1323, #1318, #1311, #971, #503, #478, #400, #165, #70`
- Barequet, Rote, and Shalah (ESA 2015 / *Commun. ACM* 2016; Shalah PhD thesis Sec. 3.2.4, `C = 4.00253176`).
- Vuong Bui (arXiv:2511.00461v2, Sec. 4, 2026) — prior upper-bound milestone `4.52349923`.

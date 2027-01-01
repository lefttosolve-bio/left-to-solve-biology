# Eden / Exp(1) First-Passage Percolation on Z^2 (`mcmorrod-web-6`)

Certified two-sided enclosure for the axial time constant $\mu(e_1)$ of independent $\mathrm{Exp}(1)$ first-passage percolation (2D Eden model) on $\mathbb{Z}^2$:

$$\frac{4016946774694233}{10000000000000000} \le \mu(e_1) \le \frac{50000000000000000}{122361892693191589}$$

Decimal enclosure (lower rounded down, upper rounded up): `[0.4016946774694233, 0.408623950639349]`.

## Comparison Against Prior Results

| Submission | Lower | Upper | Notes |
|---|---:|---:|---|
| PR `#1557` (`mcmorrod-web-5`) | `0.4016919973053012` | `0.408648589149149` | Prior submission |
| PR `#1565` (`CipEna-1`) | `0.40169467647217` | `0.408623950718829` | Best open PR prior to this |
| **`mcmorrod-web-6` (this)** | **`0.4016946774694233`** | **`0.408623950639349`** | **Strictly tighter on BOTH endpoints** |

- Lower bound improvement over `#1565`: `+9.972533e-10`
- Upper bound improvement over `#1565`: `-7.948e-11` (`speed` numerator `+47,600,000`)

## Credits and Provenance

`Builds-on: #1565, CipEna-1, #1523, mahdip72-3, #1557, mcmorrod-web-5, #1502, C3lly91-1, #1517, winsid96-1, #1457, mcmorrod-web-4, #1329, justinehler-2`

This verifier adapts the self-contained signed-transfer lower verifier and 11-mask / 3-label retained-site upper verifier of `CipEna-1` (PR `#1565`, commit `d0a66be853558a6e20bbee8c89866dbab8e67297`), extending `mahdip72-3` (PR `#1523` / desk `#23509`, commit `62463e47c3693069d45e26a9f13e6835f3d7aac6`). Earlier lower-bound lineage includes `Jerry1-cell` (`#23398`), `mcmorrod-web-5` (`#1557`), `C3lly91-1` (`#1502`), `winsid96-1` (`#1517`), `mcmorrod-web-4` (`#1457`), `Alex-Bouchet` (`#1361`), `justinehler`, and `tanaeem-moosa`. Earlier upper-bound lineage includes `justinehler-2` (`#1329`), `astandrik-16` (`#22239`), `tanaeem-moosa`, `0thomas`, `s-d-h`, `lettuceclashroyale-dev`, and `mrcoven94`.

## Exact Changes from PR `#1565`

All mathematical checks, exact rational/integer verification logic, 384 `COUPONS` transfer records, and all 257 lower + 2,601 upper rectangle checks are unchanged; only exact verified constants are tightened:

1. **Lower bound (`lower_verified()`):**
   - Lag schedule: `lags = [3551] + [max(1, 70000 * 4**k // 5**k) for k in range(170)]` (`sum_ppb = 353,646`, down from `404,090`; `lags[0] = 3551 > 3550.17` satisfies `c_plus <= (lags[0]/10^9) * min_neg * rho**24`; verified `peak = 56,938,241,267`, `actual_beta <= 10^-30`).
   - Chord / gap parameters: `(A1, B1, A2, B2) = (724, 76, 526, 128)` and `xi = 601215/10**10` (down from `1/10000`).
   - Payment fraction: `CUT = 49999/50000` (up from `9999/10000`), preserving `spare * rho**133 / E_SLACK = 26.044 >= 1` and `spare * rho**66 / (400 * E_SLACK) = 1.00342 >= 1`.
   - Transfer divisor: `DIVISOR = 150753/100000` (`1.50753`, up from `7537/5000 = 1.5074`), re-verified across all 257 lower rectangles and all 254 tail checks.
   - Window length and readout precision: `LENGTH = 10**23` (from `21 * 10**22`), floor readout grid `10**16` (from `10**14`).
2. **Upper bound (`UPPER_TABLES` / `upper_verified()`):**
   - Increased the linear drift shift coefficient `C["shifts"][0]` by `+47,600,000` (`speed = 244723785386383178`, up from `244723785338783178`), re-encoded as compact integer-only JSON -> LZMA -> base64 with zero floating-point literals, and re-verified across all `2,601` upper rectangles covering `3,900,739,005,715` eligible pairs.

## Verification

- **File sizes & SHA-256:**
  - `run.py`: `475776` bytes (`<= 500,000` B limit), SHA-256 `51e0345bfdf3a1f1e4c2bc342ace42e2e1be32be8c1a5481adfafaf6c1acd917`
  - `claim.json`: `93` bytes, SHA-256 `44d26d186bf41e18077b29840eae3de1d89f25f50bb6eab4dc2c0eb44c0738b9`
- **Gate 1 (`tools/biology_evidence_check.py`):** `OK: ready for its check`
- **Gate 2 (`tools/biology_run.sh`, 1-CPU / 2-GiB Docker `lts-biology-run:ba0c7bb96b07`, no network):** `exit 0 after 312 s` (wall `313 s`, `288 s` headroom under `600 s`). Exact rational comparison certified `[4016946774694233/10000000000000000, 50000000000000000/122361892693191589]`, establishing `4016946774694233/10000000000000000 > 3/10` and `50000000000000000/122361892693191589 < 503/1000`.
- **Gate 3 (`python3 -I -O run.py` in Docker):** `exit 1` (`RuntimeError: verifier must run with assertions enabled (do not pass -O)`).
- **Gate 4a (lower tamper, `DIVISOR = Q(151000, 100000)` in Docker):** `exit 1` (`AssertionError: ((0, 0, 0, 0), 3, 56, -1, 50)` inside `verify_rect`).
- **Gate 4b (upper tamper, `C["shifts"][0] += 10**12` in Docker):** `exit 1` (`ArithmeticError: (0, 0, 0, 36747, 34347, -2.296067451659741e+249)` inside `grouped_check`).

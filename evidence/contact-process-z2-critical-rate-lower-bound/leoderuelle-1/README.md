# Contact Process on $\mathbb{Z}^2$: Exact Certified Lower Bound `19949/50000` (`0.398980`)

This contribution certifies a new rigorous lower bound for the critical infection rate of the nearest-neighbor contact process on $\mathbb{Z}^2$ (unit recovery rate, infection rate $\lambda$ per occupied nearest neighbor):

$$\lambda_c(\mathbb{Z}^2) \ge \frac{19949}{50000} = \frac{398980}{1000000} = 0.398980$$

This strictly improves upon:
- Open PR `#1314` (`justinehler-1`, `398979/1000000 = 0.398979`) by **`+1/1000000` (`+0.000001`)** (with a 20× smaller denominator)
- Open PR `#1297` (`mcmorrod-web-4`, `19937/50000 = 0.398740`) by **`+3/12500` (`+0.000240`)**
- Open PR `#1287` (`tanaeem-moosa-2`, `199369/500000 = 0.398738`) by **`+121/500000` (`+0.000242`)**
- Open PR `#1330` (`vmancier-1`, `3621/10000 = 0.3621`) by **`+1844/50000` (`+0.036880`)**
- Published literature baseline `0.362` (Cho 2025, arXiv:2505.13609) by **`+1849/50000` (`+0.036980`)**

The upper endpoint `"1"` is conservative ($\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z})/2 \le 1$); the target of `problems/contact-process-z2-critical-rate-lower-bound.json` is the lower bound (`beat.lower = 0.362`).

## Provenance and Credits

`Builds-on: #1314, justinehler-1, #1297, mcmorrod-web-4, #1287, tanaeem-moosa-2, #20482, jbasdekis7-3`

This certificate is a minimal 3-line mathematical strengthening of `justinehler-1` (PR `#1314`), inheriting verbatim its `3,214,445`-shape `[-1, 12]^2` family, hinge-quadratic vacancy drift test, unified coupled-tail comparison $(u, v)$, third-difference Jensen pair-vacancy gain, two-site-group ($h=1$) and triple/quadruple ($r=3,4$) backward recursions, `PAIR423` bound, compressed hint encoding, and exact two-limb integer verifier (`DEN = 2^18`, `H_SHIFT = 47`, `BASE_ADJ = 2^20`), built on Cho (2025, §2.4, arXiv:2505.13609) and earlier lineage (`mcmorrod-web-3` `#1260`, `tanaeem-moosa-1` `#1236`, `mcmorrod-web-2` `#1230`, `mcmorrod-web-1` `#1227`, `CaseyRDolan-1` `#1176`, `Smart-turtle` `#1093`, `mrcoven94` `#639/#603/#577/#474`, `SpicyTrading-1` / `andreasfp96-stack-1`).

No previous lower bound is assumed as a premise: `run.py` constructs and checks every inequality from scratch in exact integer and `fractions.Fraction` arithmetic.

## Exact Change vs `justinehler-1` (PR `#1314`)

Only 3 mathematical lines (plus the docstring credit line) differ from `justinehler-1/run.py`:
1. **`CLAIM`**: `Fraction("398979/1000000")` → `Fraction("19949/50000")` (`0.398980`).
2. **`BACKWARD_H1` recursion depth** (`|I|=1, |J|=2`, $h=1$): `dep1 = 4` → `dep1 = 7`. In isolated comparison at `398979/1000000`, this lowers the 348 coupled-tail/backward upper bounds $K$ by a mean of **`-1.58%`** (best **`-4.67%`**) across `295/348` entries.
3. **`BACKWARD_R` recursion depth** (all-singleton $r \in \{3, 4\}$): `dep_r = min(depth-1, 5)` → `dep_r = 7`. In isolated comparison at `398979/1000000`, this lowers the 736 upper bounds $K$ by a mean of **`-0.81%`** (best **`-2.82%`**) across `553/736` entries.

The two-singleton depth `dep` remains `6..8` (`FLOW_DEPTH = 8`, `FLOW_LIMIT = 56`), so all conditioned sites remain within distance 9 of `[0, 11]^2` (window `[-9, 20]^2`), and zero new proof logic or unverified lemmas are introduced. Every existing assertion, monotonicity check, convexity check, supporting-line check, `PAIR423` check, and two-limb exact integer overflow guard runs unchanged with `assert` enabled (`if not __debug__: raise SystemExit(1)`).

## Exact Certification Summary

- **Finite LP window:** `[-9, 20]^2`
- **Certified rate:** `19949/50000` (`0.398980`)
- **Nonempty cylinder rows:** `3,214,445` (`3,214,446` including the empty row)
- **Available cuts / exterior group breakdown:** `25,491,750` / `296` (1-group), `17,516,597` (2-group), `233,032` (3-group), `32,030` (4-group)
- **Exact two-limb integer verifier (`DEN = 2^18`, `H_SHIFT = 47`, `BASE_ADJ = 2^20`):**
  - `max bound`: `55,421,804,694,125,094` (`< 2^63`, overflow-free)
  - `mass`: `903,864,036,276,664`
  - `sign charge`: `2,931,357,777`
  - `charge with two specified hits`: `2,819,919,142` (after `PAIR423` 577/1000 discount: `1,304,264,433`)
  - `upper`: `-2,050,708,373,465,766,442` (`< 0`, exact Python `int` assertion passed)
  - `U_norm`: `-1.111691e-06` (`est_lam_23 = 0.39898005`)
  - Hint SHA-256 (`<i8`, `/2^47`): `14eea2f7dc05485be243464c31d5fd47577f3be9f3c3f3e9522cc37a6ba6c431`
  - Final output JSON: `{"interval": ["19949/50000", "1"]}`

## Verification Receipt

- **Local host (`uv run --no-project --python 3.12 --with numpy==2.2.6 python -I -B run.py`, WSL2 Linux aarch64, exact CI Python 3.12 + NumPy 2.2.6):**
  - Exit `0` in **`305.8 s` (`5m06s`)** (only `+3.6 s` over `justinehler-1` baseline `302.2 s` on the same host, well inside `600 s` Docker budget)
  - Peak RSS: **`2009.0 MiB`** (`rss_after_build_mb = 2009.0`, `rss_after_search_mb = 2009.0`, `rss_after_verify_mb = 2009.0`, strictly `< 2 GiB`)
- **Assertion checks:** `python -O -I -B run.py` and `python -OO -I -B run.py` rejected immediately with exit `1`.
- **Format check:** `tools/biology_evidence_check.py --author leoderuelle --problem contact-process-z2-critical-rate-lower-bound --root . ...` → `OK: ready for its check`.
- **Docker sandbox note:** Docker is not installed on this WSL2 host; the full `python -I -B` run used the exact CI Python 3.12 + NumPy 2.2.6 stack.

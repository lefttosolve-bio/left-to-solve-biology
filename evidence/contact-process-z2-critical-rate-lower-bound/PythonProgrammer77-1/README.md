# Contact Process on $\mathbb{Z}^2$: Exact Certified Lower Bound `199491/500000` (`0.398982`)

This contribution certifies a new rigorous lower bound for the critical infection rate of the nearest-neighbor contact process on $\mathbb{Z}^2$ (unit recovery rate, infection rate $\lambda$ per occupied nearest neighbor):

$$\lambda_c(\mathbb{Z}^2) \ge \frac{199491}{500000} = 0.398982$$

This strictly improves upon:
- Open PR `#1427` (`leoderuelle-1`, `19949/50000 = 0.398980`) by **`+2/1000000` (`+0.000002`)** (double `#1427`'s gain over `#1314`)
- Open PR `#1314` (`justinehler-1`, `398979/1000000 = 0.398979`) by **`+3/1000000` (`+0.000003`)**
- Open PR `#1297` (`mcmorrod-web-4`, `19937/50000 = 0.398740`) by **`+121/500000` (`+0.000242`)**
- Open PR `#1287` (`tanaeem-moosa-2`, `199369/500000 = 0.398738`) by **`+61/250000` (`+0.000244`)**
- Published literature baseline `0.362` (Cho 2025, arXiv:2505.13609) by **`+18491/500000` (`+0.036982`)**

The upper endpoint `"1"` is conservative ($\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z})/2 \le 1$); the target of `problems/contact-process-z2-critical-rate-lower-bound.json` is the lower bound (`beat.lower = 0.362`).

## Provenance and Credits

`Builds-on: #1427, leoderuelle-1, #1314, justinehler-1, #1297, mcmorrod-web-4, #1287, tanaeem-moosa-2, #20482, jbasdekis7-3`

This certificate extends the `3,214,445`-shape `[-1, 12]^2` vacancy-weighted cylinder LP framework developed across Cho (2025, §2.4, arXiv:2505.13609) and the repository lineage (`leoderuelle-1` `#1427`, `justinehler-1` `#1314`, `mcmorrod-web-4` `#1297`, `tanaeem-moosa-2` `#1287`, `jbasdekis7-3` `#20482`, and earlier contributions `mcmorrod-web-3` `#1260`, `tanaeem-moosa-1` `#1236`, `mcmorrod-web-2` `#1230`, `mcmorrod-web-1` `#1227`, `CaseyRDolan-1` `#1176`, `Smart-turtle` `#1093`, `mrcoven94` `#639/#603/#577/#474`, `SpicyTrading-1` / `andreasfp96-stack-1`).

No previous lower bound is assumed as a premise: `run.py` constructs and certifies every comparison inequality, monotonicity/convexity check, supporting-line bound, `PAIR423` discount, and exact two-limb integer LP inequality from scratch in exact integer and `fractions.Fraction` arithmetic. All floating-point computations (`_mtier` predictor, `fast_ct_solve` predictor, and degree-52 polynomial preconditioner `search()`) serve strictly as untrusted hint generators whose outputs are verified identically in exact integer/`Fraction` arithmetic.

## Mathematical Strengthenings (V5)

All new bounds are proved directly in exact integer / `Fraction` arithmetic inside `run.py` with active `assert` guards (`if not __debug__: raise SystemExit(1)`):

1. **Exact Integer Multi-Tier Resolvent Comparison (`_mtier`)**:
   - **4-tier second-stage potential (`SECOND_POT` & `SECOND_D12`, `t0 = 1, T = 4`)**: Replaces the single-tier resolvent on the second stage $J_w = \{W \cup \{w\}, \text{extra } w \text{ occupied}\}$ by a 4-tier coupled differential inequality over extra-occupation counts $t \in \{1, 2, 3, 4\}$ with verified tail multiplier $F_T \ge 4(q + 4p)$ (`assert _Lint(...) <= F_T * GT[j]` and `assert F_T >= F_min`). Simultaneously certifies the exact positive increasing convex difference `d12[j] = g_1[j] - g_2[j]` (`SECOND_D12`), tightening the exit-savings term $1 - \lambda S_{\text{save}}$ without losing convexity.
   - **3-tier coupled vacancy resolvent (`cvac`, `t0 = 0, T = 3`)**: Tightens single-site and pair-site vacancy lower bounds (`a0c, b0c, a1c, b1c, ic0c, ic1c`) via exact integer verification of the 3-tier system and conservative boundary-contact deductions: `zc0 = 3` (`a0` on $E$), `zc0 = 4` (`b0` on $E$, and `a1, b1` on $J_w$), `zc0 = 5` (`ic0` on $E$), and `zc0 = 6` (`ic1` on $J_w$, covering the adversarial $a = w$ case where $z$ may have 0 neighbors in $W \setminus \{w\}$). Floor rounding is strictly conservative: for `y_s <= y_true * 2^28 < y_s + 2`, `cvac2_f` returns `y_s/(2^28 + 2 y_s) <= y_true/(1 + 2 y_true)` and `2^28/(2^28 + 2(y_s + 2)) <= 1/(1 + 2 y_true)`. Uncoupled `vac_i`/`vac_f` remain untouched wherever uncoupled vacancy is required (`A0, H0, R0, E0` in `cross_scalar`, and `a0, b0` in `entry_shift`/`eta_R`), while `eval_kf_modes` takes the exact Pareto frontier over uncoupled, `ic0`-coupled, and fully coupled modes.

2. **Tightened Second-Stage Pair-Vacancy Gain Threshold (`kappa1`)**:
   - On $J_w = W \cup \{w\}$ with $r + 1$ groups ($h$ two-site groups), `SECOND_POT` tracks all $m$ vacancy-incidences of $W$, including neighbors $z$ of $a = w$ (where the $+1\lambda$ infection rate from $w = 1$ is compensated by the $(2t - v_{\text{vac}}) \ge v_{\text{vac}}$ degree slack between $d+4$ and $d+4-2t$). Each of the $r + h$ original exterior groups plus $\{w\}$ removes at most 4 boundary pairs from $2m + d$, plus 8 pairs for $z$ and $y$, giving the exact threshold $12 + 4(r + h)$ (`20` for `row=0`, `24` for `row=2` and `(r=3, h=0)`, `28` for `row=3`, `(r=3, h=1)`, and `(r=4, h=0)`). Combined with the conservative `zc0 = 4` (`a1`) and `zc0 = 6` (`ic1`) coupled vacancy bounds and `MUZY1_REC` third-difference Jensen evaluation, this strengthens `kappa1` by 4 pairs everywhere.

3. **Recursive Vacancy Flows in `predecessors()` and `qtest()`**:
   - Inside `predecessors()` (`j >= 2, r <= 4`), adding an occupied neighbor $w$ with $v$ vacancies in $W$ lower-bounds the conditional vacancy of those $v$ sites using the exact 2-step recursive bound `mean(j-2, r+2, h, D, mv-vs, U+vs)` inside `cvac_fast_i(..., zc0=4, k=1)`, with bit-exact branch-and-bound pruning (`v` descending, skipping recursion when `z + av0 >= rec[t]`).
   - Inside `qtest()` (`j >= 2, r <= 3, h == 0`), computes recursive `mu_a0, mu_b0` (and for `j >= 5`, recursive `ic0`, `mu_zy`, pointwise `rev_y` across $y \in \{0, \dots, m\}$, and four hinge curvatures `((1,2), (1,1), (2,1), (4,1))`).

4. **Exact Gap-Constrained Recursive Bounds & Extended Backward Families**:
   - `compute_mu_zy_q`, `compute_mu_ic0_q`, `compute_mu_zy1_f`, `rec_vac_gen` (with exact edge-overlap guard `ewz - vwz <= kz - vz`), and fixed-`(t, vw, kz' in 0..3)` `mu_ic1`.
   - Adds `BACKWARD_H2` (`h = 2`, 449 entries) and `BACKWARD_R3H1` (`r = 3, h = 1` for `popcount == 4` triples, 430 entries), and extends two-singleton flow depth up to `10` for `d >= 44` (`FLOW_LIMIT = 56`, finite LP window `[-11, 22]^2`).

5. **Exact Global-LP-Optimal `CoupledTail` (`fast_ct_solve`)**:
   - Replaces coarse grid search with a fast exact square-system predictor for the coupled $(u, v)$ tail comparison for all `m >= 2`, followed by exact integer verification of $F_h \ge 2(q + 4p)$, `_Lint(V) <= Fh * V`, convexity of `V` and `u`, $V \le u$, and exact convex-hull supporting-line certification `Fraction(c_int[j], D_c) >= alpha + beta * (j - muR_f)` for every $j \in \{0, \dots, m\}$.

6. **2-Pass Repacked Hints, `H_SHIFT = 50`, and Degree-52 Grid-Leja `FACTORS`**:
   - Re-optimizes the `PACKED` cut policy across all `3,214,445` shapes (`319,544 B` raw / `391,000 B` base85), increases hint precision to `H_SHIFT = 50` ($2^{50} = 1,125,899,906,842,624$), and fits matching degree-52 grid-Leja polynomial factors reaching `L1_norm = 3.895e-9` directly in 52 matvecs with zero BiCGSTAB iterations.

## Independent Red-Team Audits

Before finalizing `run.py`, every new analytic inequality and combinatorial counting lemma was independently stress-tested:
- **Combinatorial $\mathbb{Z}^2$ shape audits**: Tested across `12,000` + `15,000` random finite $\mathbb{Z}^2$ configurations AND the adversarial cross-cavity configuration ($w=(0,0)$ isolated with 4 neighbors $z_1, \dots, z_4$, each having 3 other neighbors in $W \setminus \{w\}$), verifying `add_v`, `compute_mu_zy_q`, `compute_mu_ic0_q`, `compute_mu_ic1`, `rec_vac_gen`, `BACKWARD_H2`, `BACKWARD_R3H1`, the `12 + 4*(r + h)` `kappa1` count (adversarial cavity: `87 >= 82`), and the $J_w$ `zc0 = 4, 6` vacancy bounds (`0` failures across all checks).
- **Independent exact `Fraction` audit of `_mtier`**: Independently re-verified the 4-tier `SECOND_POT` / `d12` inequalities, 3-tier `cvac` inequalities, and floor-rounding denominator shift `S28 / (S28 + 2*(y_s + 2))` in pure `fractions.Fraction` arithmetic at `199491/500000` (`0` failures).

## Exact Certification Summary

- **Finite LP window:** `[-11, 22]^2`
- **Certified rate:** `199491/500000` (`0.398982`)
- **Nonempty cylinder rows:** `3,214,445` (`3,214,446` including the empty row)
- **Backward table sizes:** `234` (`row=0`), `348` (`h=1`), `449` (`h=2`), `736` (`r=3,4`), `430` (`r=3,h=1`)
- **Available cuts / exterior group breakdown:** `25,484,545` / `299` (1-group), `17,513,734` (2-group), `235,892` (3-group), `32,030` (4-group)
- **Polynomial solver:** `52` fixed grid-Leja matvecs, `0` BiCGSTAB iterations, residual `L1_norm = 3.894704904918121e-09`
- **Exact two-limb integer verifier (`DEN = 2^18`, `H_SHIFT = 50`, `BASE_ADJ = 2^20`):**
  - `max bound`: `443,878,236,540,257,819` (`< 2^63`, overflow-free with >20× headroom)
  - `mass`: `7,238,327,283,375,126`
  - `sign charge`: `30,368` (all `30,368` with two specified hits; after `PAIR423` 577/1000 discount: `12,846`)
  - `upper`: `-50,633,327,824,319,042,107` (`< 0`, exact Python `int` assertion passed)
  - `U_norm`: `-3.431048e-07` (`est_lam_23 = 0.39898202`)
  - Hint SHA-256 (`<i8`, `/2^50`): `8d27263ff1815c087bfa2f7fd8eced9ebd3b8aa332dfb6d95beffb7c102ff65e`
  - Final output JSON: `{"interval": ["199491/500000", "1"]}`

## Verification Receipt

- **File sizes & SHA-256:**
  - `run.py`: `498,931` bytes (`< 500,000` B limit), SHA-256 `28f56599242a79049df709c453a6d97fc0f2a8ea4695184444dbd8bc77264c4c`
  - `claim.json`: `{"interval": ["199491/500000", "1"]}`, SHA-256 `f64f3fe816781f985ce6a685253cda4f772d4e2d3ab9934a7ab9ef95fcd1319a`
- **Standalone timed run (`/usr/bin/time -v python3 -B run.py`, Linux x86_64, `OPENBLAS_NUM_THREADS=1`):**
  - Exit status: `0`
  - Wall clock time: **`3:35.01` (`215.0 s`; User `212.75 s`, Sys `2.21 s`)** (only `+28 s` over `leoderuelle-1` `#1427` baseline `187 s` on the same host, well inside the `600 s` CI budget)
  - Peak RSS: **`1991.2 MiB`** (`rss_after_build_mb = 1961.7`, `rss_after_search_mb = 1991.2`, `rss_after_verify_mb = 1991.2`, Max RSS `2,038,948 KiB` — **`31.6 MiB` lower** than `#1427`'s `2022.8 MiB` on the same host, strictly `< 2048 MiB`)
- **Assertion & import checks:** `python3 -O -I -B run.py` and `python3 -OO -I -B run.py` both rejected immediately with exit `1`; AST imports strictly limited to Python stdlib + `numpy`.
- **Format check:** `python3 -I tools/biology_evidence_check.py --author PythonProgrammer77 --problem contact-process-z2-critical-rate-lower-bound --root .oma/biology-repo ...` → `OK`.

# Certified Two-Sided Enclosure for Uniform Random RNA Maximum Base Pairs (`[71/200, 43339/100000]`)

For independent uniform letters $X_n \in \{A, C, G, U\}^n$, let $N(X_n)$ be the maximum number of non-crossing base pairs in a secondary structure with allowed pairs $\{A,U\}, \{C,G\}, \{G,U\}$ and minimum hairpin loop length $3$ ($j - i \ge 4$). This standalone exact-arithmetic submission certifies:

$$
\frac{71}{200} = 0.355 \le \beta = \lim_{n \to \infty} \frac{\mathbb{E}[N(X_n)]}{n} \le \frac{43339}{100000} = 0.43339.
$$

Enclosure width: `43339/100000 - 71/200 = 7839/100000 = 0.07839 < 0.1` (meeting the problem's `< 0.1` width milestone and establishing both `L > 0.30` and `U < 0.49` targets in a single self-contained 1-CPU / 2 GB Docker run under 500 seconds).

## Comparison with Existing Submissions

- Strictly improves the self-contained two-sided enclosure of `#1460` (`Faisven22`, `[841/2500, 2167/5000] = [0.3364, 0.4334]`) on **both** endpoints: `+0.0186` on the lower bound and `-1e-5` on the upper bound (`0.07839` vs `0.0970`, `19.2%` narrower).
- Improves the lower endpoint over `#1350`/`#1424`/`#1433`/`#1463` (`43/125 = 0.344`) by `+11/1000 = +0.011`.
- Improves the upper endpoint over the lower-bound-track submissions `#1084` (`893/2500`), `#1117` (`447/1250`), `#1121` (`179/500`), `#1288` (`224/625`), `#1438` (`1792/4999`, `1309.6 s` CPU), and `#1453` (`1649/4601`, `1095.95 s` CPU) — all of which leave the upper bound at `1/2 = 0.5` — by `-0.06661`.
- Note: Our separate upper-bound submission `mcmorrod-web-3` (PR `#1463`) proves the tighter standalone upper bound `6491/16126 = 0.40251767...` using `~505 s` on its own; this submission (`mcmorrod-web-4`) prioritizes a fast self-contained `< 500 s` two-sided enclosure with zero floats and zero `/` divisions.

## Method & Soundness

All arithmetic in `run.py` uses exact signed integers (`int8`/`int16`/`int32`) and `fractions.Fraction` with zero floating-point literals/operations, zero `/` division operators, zero `pickle`/`eval`/`exec`, and zero forbidden imports.

### 1. Lower Bound: `beta >= 71/200 = 0.355` (`mu = 1775, D = 5000`)

Inherits the exact `K=14` XOR-half multiloop local stopped-fold engine (`closed_gap_half_k14`, `extend_j14_vec8_gs`) and zero-mmap two-shape `{(7, 7), (8, 6)}` Bellman operator (`sweep_2shape_zm`) from `#1438` (`arindale-2`) / `#1288` (`tanaeem-moosa-2`) / `#1121` (`mrcoven94-25`):

- **Exact local base & audits:** Builds exact Nussinov scores `N[0..13]` and XOR-half `N[14]_h` (cross-checked by brute-force recursive folding on random words in `controls()`), runs `audit_closed_gap_engine()` bit-for-bit, and runs `scalar_audit_2shape()` bit-for-bit on all 8,192 states at `A=3` plus random states at `A=5, 6` with the active `CERT_CFG`.
- **Speedups keeping 100% soundness (only search/schedule parameters change, never the certified operator):**
  - Restores `#1121`'s compact `W17_PAIRS = ((14, 2), (13, 2), (12, 2))` and `C_MAX_17 = 10` while keeping `#1288`'s `ML2`, outer `ML3` (`J_skip`), and unlocked `CERT_CFG`.
  - Enables `hoist_u75=True`, `rc7_req=4096`, `rc6_req=4096`, and `row_chunk=4096` on `A=7` 1-shape warm-up sweeps.
  - Uses a 3-pass local schedule `[(15, 13, 64), (16, 14, 64), (16, 14, 64)]` (reaching `J4_sum = -756,228, max6 = 833` in `168.3 s`), full `A=5, 6, 7` 1-shape warm-up (`6, 7, 4+8+1` sweeps), and two built-in `neg_mult=1` preconditioning sweeps followed by one plain GS sweep before the read-only certification sweep.
  - Sets `NUMEXPR_NUM_THREADS="1"` alongside the other four BLAS thread env vars before `import numpy`.
- **Certificate:** Read-only simultaneous two-shape Jacobi sweep 4 (`H0.flags.writeable = False`, `H1.flags.writeable = False`, `verify=True`, full `CERT_CFG`) verifies entrywise `T(H) - H >= 0`:
  - `vm0 = 0`, `vs0 = 3,186,666,291`, `range0 = (-18452, 11684)`
  - `vm1 = 0`, `vs1 = 5,871,573,768`, `range1 = (-18465, 11603)`
  - By induction and subadditivity/superadditivity, every finite length satisfies the lower bound, yielding `beta >= 1775/5000 = 71/200 = 0.355`.

### 2. Upper Bound: `beta <= 43339/100000 = 0.43339`

Implemented in `certify_upper_bivariate(U_NUM, U_DEN)` and executed upfront right after `controls()`:

- Let $\mathcal{S}_n$ be the set of all non-crossing matchings on $\{0, \dots, n-1\}$ with $j - i \ge 4$. For any legal matching $S \in \mathcal{S}_n$, its $|S|$ pairs involve $2|S|$ distinct positions of the uniform i.i.d. string $X_n$, and each pair is legal (`AU, UA, CG, GC, UG, GU`) with probability $6/16 = 3/8$.
- For any $y > 1$, pointwise $y^{N(X_n)} \le \sum_{S \in \mathcal{S}_n} \mathbf{1}_{S \text{ legal on } X_n} y^{|S|}$. Taking expectations and writing $q = \frac{3}{8} y$ gives $\mathbb{E}[y^{N(X_n)}] \le c_n := \sum_{S \in \mathcal{S}_n} q^{|S|}$, where $c_0 = c_1 = c_2 = 1$ and $c_n = c_{n-1} + q \sum_{m=3}^{n-2} c_m c_{n-2-m}$ for $n \ge 3$ (brute-force verified against explicit enumeration of all non-crossing matchings for $n = 0..7$).
- With exact rationals $x = 982/10000$, $y = 21166/100$, and $g = 1143019/1000000$, the code verifies $g > 1 + x + x^2$, partial sum $\sum_{k=0}^{15} c_k x^k \le g$, and the quadratic fixed-point dominance:
  $$1 + x g + q x^2 (g - 1 - x - x^2) g \le g.$$
  By induction on truncation degree $N \ge 2$, $G_{\le N}(x, y) := \sum_{n=0}^N c_n x^n \le g$ for all $N$, so $c_n \le g x^{-n}$ for every $n \ge 0$.
- By Jensen's inequality, $y^{\mathbb{E}[N(X_n)]} \le \mathbb{E}[y^{N(X_n)}] \le g x^{-n}$, so $\beta = \lim_n \mathbb{E}[N(X_n)]/n \le \log(1/x)/\log(y) < 43339/100000$, verified in exact pure-integer arithmetic via:
  $$982^{100000} \cdot 21166^{43339} > 10000^{100000} \cdot 100^{43339}.$$

## Verification & Checksums

Tested on Linux x86-64 (`Intel(R) Xeon(R) CPU @ 2.00GHz`) inside Docker `lts-biology-run:ba0c7bb96b07` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`):

- **AST audit:** passed (zero float/complex literals or names, zero `/` operators, zero forbidden imports/chars).
- **Gate 1 (`tools/biology_evidence_check.py`):** `OK: ready for its check`.
- **Gate 2 (Docker sandbox + `tools/biology_claim.py`):** exit `0` in **`500 s` wall / `487.162 s` CPU**, peak RSS **`1,148,804 KiB` (`1.096 GiB`)**:
  - stdout: `{"interval": ["71/200", "43339/100000"]}`
  - `certified: the run's interval [71/200, 43339/100000] lies inside the claimed [71/200, 43339/100000] (exact rational comparison)`
  - `target established: lower bound 71/200 > 3/10; upper bound 43339/100000 < 49/100`
- **Gate 3 (`python -O -I run.py` in Docker):** exit `1`.
- **Gate 4a (lower tamper `mu = np.int32(2345)` in Docker):** exit `1` (`AssertionError` on `5 * d_i <= 32767 and K * m_i <= 32767`).
- **Gate 4b (upper tamper `U_NUM = 43338` in Docker):** exit `1` (`AssertionError` on cross-power check in `certify_upper_bivariate`).

File sizes and SHA-256 digests:
- `run.py` (`178,891 B`): `533cd34950ce873479d0946e84efc538d1752bfe938e3b27026efe5103982c93`
- `claim.json` (`41 B`): `9e5183bc0e7b52172edff65caee831737660ccf552c70f9f8d5df287f127ffec`

## Reproduction

```bash
python3 -I tools/biology_evidence_check.py evidence/random-rna-max-base-pairs-constant/mcmorrod-web-4
bash tools/biology_run.sh evidence/random-rna-max-base-pairs-constant/mcmorrod-web-4 problems/random-rna-max-base-pairs-constant.json
```

## Credits & Lineage

- Lower-bound lineage: `#1438` (`arindale-2`), `#1453` (`arindale-3`), `#1288` (`tanaeem-moosa-2`), `#1121` (`mrcoven94-25`), `#1117` (`mrcoven94-24`), `#1084` (`mrcoven94-23`), `#1004` (`mrcoven94-22`), `#966` (`mrcoven94-21`), `#863` (`mrcoven94-14`), `#798` (`mrcoven94-13`), `#752` (`mrcoven94-12`), `#691`, `#685`, `#673`, `#655`, `#645` (`AlfredMelson`), `#638` (`mrcoven94-7`), `#628` (`mrcoven94-6`), `#604` (`mrcoven94-5`), `#580` (`mrcoven94-4`), `#565` (`mrcoven94-3`), `#471` (`mrcoven94-2`), `#333` (`mrcoven94-1`), `#512` (`147as001`), `#243` (`dr-jun`), and `#139` (`kernl`).
- Literature: Clote, Kranakis, Krizanc & Stacho (2007), *Discrete Applied Math.* 155, "Asymptotic expected number of base pairs in optimal secondary structure for random RNA using the Nussinov-Jacobson energy model".
- Standalone two-sided comparison: `#1460` (`Faisven22`) and `#1463` (`mcmorrod-web-3`).

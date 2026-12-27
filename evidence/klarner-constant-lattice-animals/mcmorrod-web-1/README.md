# Certified Lower Bound for Klarner's Constant via Height-11 `bridges_general` and `y = 5` Canonical Lenses

## Result

Let $A(n)$ be the number of fixed polyominoes (edge-connected sets of $n$ unit squares in $\mathbb{Z}^2$, up to translation), and let $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ be Klarner's constant. Using pure exact integer and rational arithmetic (`int`, `fractions.Fraction`, and exact `int64`/`uint64` NumPy integer kernels, with zero floating-point operations anywhere in the certificate), `run.py` certifies the strict lower bound

$$\lambda \ge L = 4.002531824191 = \frac{4002531824191}{1000000000000},$$

paired with the published upper bound $U = 4.5238$ (Vuong Bui, arXiv:2511.00461, 2026). The certified enclosure in `claim.json` is

$$\lambda \in \left[4.002531824191,\; 4.5238\right].$$

Compared against the width-27 twisted-cylinder baseline $C = 4.00253176$ (Barequet–Rote–Shalah 2016; Shalah thesis, Sec. 3.2.4), this increases the certified positive gap $L - C$ from $6.0075 \times 10^{-8}$ in PR `#1311` (`justinehler-1`, $L = 4.002531820075$) to **$6.4191 \times 10^{-8}$** — a **$+6.85\%$ improvement** (`+4.116e-9`) over the tightest open lower-bound PR and a strict improvement over the catalog baseline (`4.00253`).

## Dependencies and Attribution

- **PR `#1311` (`justinehler-1`, $L = 4.002531820075$)**: direct base — two-sided sparse row-transfer segment bound (`M_e`, `M_l`), canonical half-plane $H^+$ conflict normalization, `bridges_general` DP, per-gap offset propagation `offsets_by_d[v][d]`, and exact all-span last-27-bit window filtering.
- **PR `#971` (`mrcoven94-17`), PR `#503` (`Nyovelt-1`), PR `#478` (`mrcoven94-2`)** (and predecessors `#961`, `#959`, `#951`, `#950`, `#947`, `#938`, `#920`): lifted-cylinder short-change segment transfer, lens descent, connected bridge fillings, and independent-set conflict framework.
- **PR `#400` (`TheBeems-2`)**: packed 4-bit frontier geometry representation used in `geometry(H)`.
- **Barequet, Rote, and Shalah (2015/2016)** and **Mira Shalah's PhD thesis (Sec. 3.2.4, pp. 29–30)**: external width-27 twisted-cylinder lower bound $\limsup_{n \to \infty} c_n^{1/n} \ge C = 4.00253176$.
- **Vuong Bui (2026, arXiv:2511.00461)**: published upper endpoint $U = 4.5238$.

## Improvements Over PR `#1311`

1. **Height $H = 11$ connected-filling DP with `y = 5` canonical lenses (65 table rows / 112 reached canonical types vs 56 / 95 in `#1311`):**
   - `bridges_general` is upgraded from $H = 9$ to $H = 11$ (`19,357` frontier states, still strictly within `int64` range/mass guards `max(a) < 2^53` and `len(a) + sum(a >> 16) < 2^44`, and `L_CAP_DEN / L_CAP_NUM = 2001266 / 500000 = 4.002532 >= L`).
   - Vertical displacements $y = 5$ (`(0, 5, 14)`, `(1, 5, 14)`, `(2, 5, 13)`, `(3, 5, 13)`, `(4, 5, 11)`, `(5, 5, 9)`, `(6, 5, 7)`) plus `(8, 4, 6)` and `(10, 3, 3)` are added while keeping the witness radius tightly bounded (`rad = 345` vs `339` in `#1311`, `conf = 277` vs `224`), slashing $Z_B = \sum_v 1 / B_v$ from `30,082.7` down to `26,197.3` (`-12.9%`).
   - All `65` table rows are strictly sorted in canonical topological order `(-cap, x + y, y, x)` (in `#1311`, `(1, 4, 17)` and `(2, 4, 17)` preceded `(3, 3, 18)` and `(4, 1, 18)`, blocking valid DAG cells).
   - Width-27 cylinder invariant `w = 14, K = 13` ($2w = 28 > 27$) is preserved unchanged.
2. **Refined exact transfer & cost quantization parameters:**
   - `R = 3.92 = 98/25` (re-tuned for the `380x` tighter two-sided segment bound), giving `M_e <= 1,960,754` and `M_l <= 360,505` with `fee = 10^7` (100x finer rounding-up drift than `fee = 10^5` in `#1311`).
   - Finer cost base `a0 = 1001/1000` (`scale0 = 10^25`, `195,000` precomputed integer power lower bounds, `G_num = 20845` satisfying $R^{1000} a_0^{20845} < C^{1000}$), reducing discrete rounding loss in `assign_cost`.
   - Exact parameters emitted: `costs in [21161, 179997]`, `T_ceil = 1,297,332,934`, `rate = 2,106`, `budget = 2,216,499`, `K_indep = 584` (`budget * 584 < T_star`), `N = 1,299,738,203`, `C_last_ceil = 16`, verifying `(L / C)^1000 < (1 + 1 / N)^20845` in exact rational arithmetic.

## Independent Self-Checks and Verification

Before certifying the main bound, `run.py` runs four independent exact finite checks (`python3 -O` exits with code `1` at startup):
1. Brute-force verification of `bridges_general(H=11)` against exhaustive connected-subset enumeration on four grids covering negative-$x$, overshoot-$x$, $x = 0$, and full `y = 5` height span.
2. Brute-force verification of `exact_filtered_tail_scaled` over all $2^{m-1}$ bitstrings on multiple $(m, E, O)$ instances.
3. Brute-force verification of the two-sided sparse `row_graph` bound (`M_e`, `M_l`, `left_pos` early ends) against all connected width-5 cylinder animals through $n = 7$.
4. Explicit canonical $H^+$ conflict equivalence and doubled-projection reconstruction checks on wrapped width-27 cylinder animals (`x8`).

### Reproducing

```bash
python3 -I tools/biology_evidence_check.py --author mcmorrod-web --problem klarner-constant-lattice-animals \
  evidence/klarner-constant-lattice-animals/mcmorrod-web-1/run.py \
  evidence/klarner-constant-lattice-animals/mcmorrod-web-1/claim.json \
  evidence/klarner-constant-lattice-animals/mcmorrod-web-1/README.md

bash tools/biology_run.sh evidence/klarner-constant-lattice-animals/mcmorrod-web-1 \
  problems/klarner-constant-lattice-animals.json
```

## Verification Summary

- **Static & policy check (`tools/biology_evidence_check.py`)**: `OK: ready for its check` (exit `0`).
- **Single-CPU Docker sandbox (`bash tools/biology_run.sh evidence/klarner-constant-lattice-animals/mcmorrod-web-1 problems/klarner-constant-lattice-animals.json`, image `lts-biology-run:ba0c7bb96b07`, `--cpus 1 --memory 2g --network none --read-only`)**:
  - `run: exit 0 after 17 s (docker sandbox)` (peak RSS `~132 MiB`)
  - `certified: the run's interval [4002531824191/1000000000000, 22619/5000] lies inside the claimed [4002531824191/1000000000000, 22619/5000] (exact rational comparison)`
  - `target established: lower bound 4002531824191/1000000000000 > 400253/100000`
- **`python -O` rejection in Docker**: exit `1`.
- **Positive-control tamper test (`L_TEXT = "4.002531824192"` in Docker)**: exit `1` (`RuntimeError: Verification failed: final lower-bound inequality failed`).
- **Files & SHA-256 checksums**:
  - `run.py` (`46,750` bytes): `92321fe8724e28a4e61d9a57c946c2c1de2734ff396e8a012be14e95255f27d7`
  - `claim.json` (`43` bytes): `0f9e30522e96633259fe608949d9c275ce33fdd06551b4b0fdc4a5a128e17c8d`

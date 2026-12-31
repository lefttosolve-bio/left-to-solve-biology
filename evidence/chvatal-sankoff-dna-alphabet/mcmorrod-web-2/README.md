# Certified Sub-0.05 Two-Sided Enclosure for the Four-Letter Chvatal-Sankoff Constant (`gamma_4`)

This self-contained single-file submission (`mcmorrod-web-2`) certifies the first sub-`0.05` two-sided rigorous enclosure on `chvatal-sankoff-dna-alphabet` inside the 1-CPU / 2-GiB / 600-second sandbox:

$$\frac{50076773}{80000000} \le \gamma_4 \le \frac{67499505780697}{100000000000000}$$

Numerically:

- **Lower bound:** `50076773/80000000 = 0.6259596625`
- **Upper bound:** `67499505780697/100000000000000 = 0.67499505780697`
- **Width:** `0.04903539530697` (`< 1/20 = 0.05`)

It establishes **both** problem targets simultaneously (`lower > 0.625620068` by `+0.0003395945` and `upper < 0.678861544257` by `-0.00386648645003`), strictly beats `#1045` (`mrcoven94-19`) on **both** endpoints (`+0.0000407375` lower, `-0.00213231766303` upper), beats `#1291` (`semyonfox-1`) on upper (`-0.00213231766303`) and total width (`-0.00171798016303`), and beats every upper-track PR (`#1332`, `#1338`, `#1349`, `#1439`, `#1469`, `#1503`) on lower bound (`+0.0209596625` over `121/200 = 0.605`) and total width (`0.049035` vs `0.066915`).

## Two-Stage Architecture

`run.py` isolates two sequential, independently verified stages in separate function scopes (`run_lower_stage()` and `run_upper_stage()`) with explicit table release and `gc.collect()` between stages so peak RSS never overlaps (`1,400,488 KiB` = `1.336 GiB`, well under `2 GiB`):

1. **Stage 1 (`run_lower_stage`, `H = 8, K = 2`, zero floating-point, zero `/`):**
   - Adaptive-reading two-arm corner automaton adapted from `#1316` (`justinehler-2`), `#1294` (`tanaeem-moosa-3`), `#1291` (`semyonfox-1`), and `#1045` (`mrcoven94-19`).
   - Dictionary `lower_keys(10_400_000, 21, 27_400_000, 4_650_000)` produces `55,114,818` canonical states (`10,588,183` balanced, `65,703,001` actions before freezing).
   - Uses `Compact(div=2)` to halve average hash-bucket width while keeping `ptr` freed before allocating `wide`, original fast `key()` with `y`-arm precomputed canonical terms inside `options_one()` (full 8 nibbles at `level == 0`, top 4 nibbles at `level == 1`), lossless 4-bit gain packing in the top 4 bits of `last` (`uint16`, 14 B/row total), and `32K`/`64K` plain Gauss-Seidel batches.
   - Widens potentials from `int16` (`unit = 5,000`) to `int32` (`unit = 20,000,000`, `4000x` finer) at sweep `5` before resolving `13,500,000` stored alternatives at sweeps `8` and `11`, freezes at sweep `13` (`800,551` zero-gain ignored outcomes), and performs one early zero-gain `re_ignore` polish at sweep `18` (`808,948` cumulative skips) using the upper nibble retained in `g_cnt`, followed by `20` uninterrupted plain Gauss-Seidel sweeps (`19..38`) with midpoint charge adjustments at sweeps `(17, 21, 25, 29, 33, 35, 36, 37)`.
   - Verifies the exact frozen-policy drift `Q(s) - 4 V(s)` over all `55,114,818` states in signed `int64` arithmetic: `50,076,773 .. 50,082,596` over `80,000,000`, certifying `lo = 50076773/80000000`.

2. **Stage 2 (`run_upper_stage`, `H = 10, K = 2`, exact integer/rational certification):**
   - `Q2` two-arm upper cover adapted from `#1503` (`PythonProgrammer77-1`), `#1469` (`mkahugu-6`), `#1439` (`mkahugu-5`), `#1349` (`brownjasonlee-1`), `#1338` (`justinehler-3`), and `#1332` (`mcmorrod-web-1`).
   - Omits the auxiliary `buffer_bound()` (`121/200 = 0.605`) because Stage 1 already certifies `lo = 50076773/80000000 >> 121/200`.
   - Builds a `638,469`-state base cover (`2` sparse projection rounds at thresholds `0.975, 1.00`, `14` float32 + `8` int64 proposal sweeps), exhaustively validates all `5,718,626` projected edges (`996,866` non-prefix arms) and the `Q2` 187-shape / 672-dead-word deterministic tie rule, expands `1,293,462` reachable states (`9,832,844` live edges in `20` compact slabs), and checks exact integer row-cap contraction (`995647499743454067/1000000000` and `497823743760182573/500000000`) plus exact `Fraction` logarithm enclosure `upper_scalar()`, certifying `hi = 67499505780697/100000000000000`.

## Soundness

All heuristics (dictionary pruning penalties, deletion rankings, floating-point proposal potentials, and sweep schedules) affect only candidate construction, never soundness:

- **Stage 1:** Every transition in `options_one()` omits a position strictly inside an arm's oldest zero-drop run, preserving the adaptive-reading two-arm corner invariant (`S_0 <= F(i, j)`, `S_{r+1} <= F(t_r - 1, j)`). Ignoring a zero-gain outcome retains the current state with reward `0`, also preserving the invariant. The AST audit confirms zero floating-point names/literals and zero `/` operators anywhere in `run_lower_stage()`. The final pass evaluates `Q(s) - 4 V(s)` in exact signed `int64` with fixed `V` and one legal action per state; taking expectations and applying Fekete's lemma yields `gamma_4 >= low / (4 * unit)`.
- **Stage 2:** `check_q2_backward_walk()` exhaustively verifies consistency and dead-word exclusion of the 2-context deterministic tie rule `Q2` (`Q_S == Q_M`) over all `4,096` six-letter words and `60` DP backward walks. `validate_cover()` reverses recorded alphabet permutations and arm swaps on every edge, confirming the two newest letters and a valid subsequence embedding with cumulative drops at least the required drops. `certify_q0()` verifies positive `int32` potentials with arm sum at most `2^31 - 1`, exact ceiling prices against `Fraction`, overflow safety (`8 * pmax * cap < 2^63`), and strict rational row caps `r0, r1` at scale `10^9`. `upper_scalar()` converts `R = max(r0, r1)` into a strict rational upper bound on `gamma_4` using interval-bounded series evaluation of `log(x) = sum 2 z^(2j+1)/(2j+1)` for `j < 24` with exact tail bound `2 z^49 / (49 (1 - z^2))`.
- **Guards:** Exits `1` immediately under `python -O` / `-OO`, sets all 5 BLAS thread variables to `"1"` before importing `numpy`, uses zero forbidden imports, and enforces `lo > 25036757/40000000`, `lo >= CLAIM_LO`, `hi < 67712737547/100000000000`, `hi <= CLAIM_HI`, and `hi - lo < 1/20`.

## Comparison with Open Submissions

| Submission | Lower Bound | Upper Bound | Width | Beats Both `target.beat`? |
| --- | ---: | ---: | ---: | :---: |
| `#1045` (`mrcoven94-19`) | `25036757/40000000` (`0.6259189250`) | `67712737547/100000000000` (`0.6771273755`) | `0.05120845` | Yes |
| `#1291` (`semyonfox-1`) | `313187/500000` (`0.6263740000`) | `67712737547/100000000000` (`0.6771273755`) | `0.05075338` | Yes |
| `#1316` (`justinehler-2`) | `783219/1250000` (`0.6265752000`) | `1` (`1.0000000000`) | `0.37342480` | Lower only |
| `#1332` (`mcmorrod-web-1`) | `1/4` (`0.2500000000`) | `67245827429573/100000000000000` (`0.6724582743`) | `0.42245827` | Upper only |
| `#1469` (`mkahugu-6`) | `121/200` (`0.6050000000`) | `84/125` (`0.6720000000`) | `0.06700000` | Upper only |
| `#1503` (`PythonProgrammer77-1`) | `121/200` (`0.6050000000`) | `134383/200000` (`0.6719150000`) | `0.06691500` | Upper only |
| **This run (`mcmorrod-web-2`)** | **`50076773/80000000` (`0.6259596625`)** | **`67499505780697/100000000000000` (`0.6749950578`)** | **`0.04903540`** | **Yes (first `< 0.05`)** |

## Verification & Reproduction

Verified on a 1-CPU / 2-GiB Docker sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none`, `Intel(R) Xeon(R) CPU @ 2.00GHz`):

- **Gate 1 (`tools/biology_evidence_check.py`):** `OK: ready for its check` (exit `0`).
- **Gate 2 (`tools/biology_run.sh`):** `exit 0 after 517 s (docker sandbox)` — `certified: the run's interval [50076773/80000000, 67499505780697/100000000000000] lies inside the claimed [50076773/80000000, 67499505780697/100000000000000] (exact rational comparison)` and `target established: lower bound 50076773/80000000 > 156405017/250000000; upper bound 67499505780697/100000000000000 < 678861544257/1000000000000`. Peak RSS measured in diagnostic Docker runs: `1,400,488 KiB` (`1.336 GiB`, `calib_6`: `527.67 s` wall / `522.27 s` CPU, Stage 1 `494.01 s`, Stage 2 `33.66 s`) and `1,400,512 KiB` (`gate4a`).
- **Gate 3 (`python -O -I /work/run.py`):** `exit 1` immediately.
- **Gate 4a (lower 1-ULP tamper `CLAIM_LO = Fraction(50076774, 80000000)`):** `exit 1` (`ValueError: certificate error` on `check(lo >= CLAIM_LO)`).
- **Gate 4b (upper 1-ULP tamper `CLAIM_HI = Fraction(67499505780696, 100000000000000)`):** `exit 1` (`ValueError: certificate error` on `check(CLAIM_LO < value <= hi)`).

Artifact checksums:

- `run.py`: `131,665` bytes, SHA-256 `11c6dafc58d66971c77d48746628001658e5980ea8555556b1e0da527ea1c0ba`
- `claim.json`: `70` bytes, SHA-256 `3ae48500e6a646adb0d0afe579c45862ab4363ad86ffd31138b4c4b1703b0fd6`

```bash
python3 -I tools/biology_evidence_check.py --author mcmorrod-web --problem chvatal-sankoff-dna-alphabet \
  evidence/chvatal-sankoff-dna-alphabet/mcmorrod-web-2/run.py \
  evidence/chvatal-sankoff-dna-alphabet/mcmorrod-web-2/claim.json \
  evidence/chvatal-sankoff-dna-alphabet/mcmorrod-web-2/README.md

bash tools/biology_run.sh evidence/chvatal-sankoff-dna-alphabet/mcmorrod-web-2 problems/chvatal-sankoff-dna-alphabet.json
```

## Credits (Apache-2.0)

- **Stage 1 (lower bound):** Adapted from `#1316` (`justinehler-2`), building on `#1294` (`tanaeem-moosa-3`), `#1291` (`semyonfox-1`), and `#1045` (`mrcoven94-19`).
- **Stage 2 (upper bound):** Adapted from `#1503` (`PythonProgrammer77-1`), building on `#1469` (`mkahugu-6`), `#1439` (`mkahugu-5`), `#1349` (`brownjasonlee-1`), `#1338` (`justinehler-3`), and `#1332` (`mcmorrod-web-1`).
- Earlier upstream contributions credited in those submissions include `justinehler` `#1309`, `alejossn` `#1301`, `tanaeem-moosa` `#1286`/`#1238`, `dndieje` `#1264`, `nvgo555` `#1262`, `mkahugu` `#1171`/`#516`, `Smart-turtle` `#1083`, `mrcoven94` `#634`/`#602`/`#412`, and desk notes by `Pirat91` and `darbybailey`.
